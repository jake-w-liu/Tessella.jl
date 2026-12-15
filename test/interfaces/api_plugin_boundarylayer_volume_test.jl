module PluginBoundaryLayerVolumeChecks

using Test, Tessella
const A = Tessella.API

include("api_plugin_boundarylayer_volume_cases.jl")

# Each exposed cell face must match one surface element; interior faces
# occur exactly twice. Check this independently of the CAD classification.
function conforming()
    surfaces = Set{Tuple}()
    faces = Dict{Tuple,Int}()
    types, _, connectivity = A.mesh.get_elements()
    for (msh, flat) in zip(types, connectivity)
        msh in (2, 3, 4, 5, 6, 7) || continue
        size = Tessella.Elements.msh_num_nodes(msh)
        for cell in eachcol(reshape(flat, size, :))
            if msh in (2, 3)
                push!(surfaces, Tuple(sort(cell)))
            else
                for face in A._cut_mesh_faces(msh, cell)
                    key = Tuple(sort(cell[collect(face)]))
                    faces[key] = get(faces, key, 0) + 1
                end
            end
        end
    end
    return all(c -> c in (1, 2), values(faces)) &&
        Set(k for (k, c) in faces if c == 1) == surfaces
end

@testset "Triangular wall inserts prism layers with matching side quads and curves" begin
    with_mesh(TET) do
        nodes, cells = A.mesh.get_nodes(), A.mesh.get_elements()
        layers("31"; volumes="999")
        @test A.mesh.get_nodes() == nodes
        @test A.mesh.get_elements() == cells
        layers("31"; volumes="71")
        @test length(A.mesh.get_nodes()[1]) == 10
        @test only(A.mesh.get_elements(2, 31)[3]) == [11, 13, 12]
        @test sort(A.mesh.get_elements(3, 71)[1]) == [4, 6]
        @test [sum(length, A.mesh.get_elements(2, t)[2]) for t in 31:34] == [1, 3, 3, 3]
        @test [sum(length, A.mesh.get_elements(1, t)[2]) for t in 41:43] == [3, 3, 3]
        @test conforming()
        volumes = measures()
        @test length(volumes) == 3
        @test volumes[901] ≈ 0.85^3 / 6 atol=1e-13
        @test sum(values(volumes)) ≈ 1 / 6 atol=1e-13
        @test A.model.get_entities_for_physical_group(3, 9) == [71]
        tags, xyz, _ = A.mesh.get_nodes(1, 41)
        @test sort([xyz[3i] for (i, tag) in enumerate(tags) if tag > 14]) ≈ [0.05, 0.15]
    end
end

@testset "Quadrilateral walls share corner columns and conserve volume" begin
    for (faces, wall_count, points, core) in (("31", 1, 4, 0.85),
            ("31,33", 2, 6, 0.85^2), ("31,32,33,34,35,36", 6, 8, 0.70^3))
        with_mesh(HEX) do
            layers(faces)
            @test length(A.mesh.get_nodes()[1]) == 8 + 2points
            @test A.mesh.get_elements(3, 71)[1] == [5]
            @test conforming()
            volumes = measures()
            @test length(volumes) == 1 + 2wall_count
            @test volumes[21] ≈ core atol=1e-13
            @test sum(values(volumes)) ≈ 1 atol=1e-13
        end
    end
end

@testset "Layers retain a pyramid core and a closed tetrahedral core" begin
    pyramid = raw"""
    $MeshFormat
    2.2 0 8
    $EndMeshFormat
    $Nodes
    5
    1 0 0 0
    2 1 0 0
    3 1 1 0
    4 0 1 0
    5 0.5 0.5 1
    $EndNodes
    $Elements
    6
    11 3 2 7 31 1 2 3 4
    12 2 2 7 32 1 2 5
    13 2 2 7 33 2 3 5
    14 2 2 7 34 3 4 5
    15 2 2 7 35 4 1 5
    21 7 2 9 71 1 2 3 4 5
    $EndElements
    """
    for (mesh, faces, types, total) in ((pyramid, "31", [5, 7], 1 / 3),
            (TET, "31,32,33,34", [4, 6], 1 / 6))
        with_mesh(mesh) do
            layers(faces)
            @test A.mesh.get_elements(3, 71)[1] == types
            @test conforming()
            @test sum(values(measures())) ≈ total atol=1e-13
        end
    end
end

@testset "Volume layers reject inversion before publication" begin
    with_mesh(HEX) do
        nodes = A.mesh.get_nodes()
        cells = A.mesh.get_elements()
        @test_throws ArgumentError layers("31,32"; thickness=0.6, size=0.6)
        @test A.mesh.get_nodes() == nodes
        @test A.mesh.get_elements() == cells
    end
end

@testset "Rescaled and repeated prism layers" begin
    for scale in (1e-7, 1e5)
        scaled = replace(TET, "12 1 0 0" => "12 $scale 0 0",
                        "13 0 1 0" => "13 0 $scale 0", "14 0 0 1" => "14 0 0 $scale")
        with_mesh(scaled) do
            layers("31"; thickness=0.15scale, size=0.05scale)
            layers("31"; thickness=0.01scale, size=0.01scale)
            @test conforming()
            @test sum(values(measures())) / scale^3 ≈ 1 / 6 rtol=1e-12
        end
    end
end

@testset "A selected side of a shared wall leaves the other volume intact" begin
    pair = replace(TET,
        "\$Nodes\n4" => "\$Nodes\n5",
        "14 0 0 1" => "14 0 0 1\n15 0 0 -1",
        "\$Elements\n8" => "\$Elements\n12",
        "\$EndElements" => raw"""
        705 2 2 8 35 11 13 15
        706 2 2 8 36 13 12 15
        707 2 2 8 37 12 11 15
        902 4 2 10 72 11 13 12 15
        $EndElements""")
    with_mesh(pair) do
        below = A.mesh.get_elements(3, 72)
        @test_throws ArgumentError layers("31")
        layers("31"; volumes="71")
        @test A.mesh.get_elements(3, 72) == below
        @test sum(values(measures())) ≈ 1 / 6 atol=1e-13
        @test only(A.mesh.get_elements(2, 31)[3]) == [11, 13, 12]
    end
end

@testset "Volume layers on a generated tetrahedral box" begin
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.model.occ.add_box(0, 0, 0, 1, 1, 1)
        A.model.occ.synchronize()
        A.option("Mesh.MeshSizeMin", 0.6)
        A.option("Mesh.MeshSizeMax", 0.6)
        A.option("Mesh.Optimize", 0)
        A.mesh.generate(3)
        old = only(A.mesh.get_elements(3, 1)[2])
        wall = only(A.mesh.get_elements(2, 5)[2])
        layers("5"; thickness=0.03, size=0.01, ratio=1.0)
        types, ids, _ = A.mesh.get_elements(3, 1)
        @test types == [4, 6]
        @test ids[1] == old
        @test length(ids[2]) == 3length(wall)
        @test conforming()
        @test minimum(A.mesh.get_element_qualities(vcat(ids...), "minDetJac")) > 0
        @test sum(A.mesh.get_element_qualities(vcat(ids...), "volume")) ≈ 1 atol=1e-12
    finally
        A.finalize()
    end
end

end
