module APIPartitionGmshTest
# Partitions compared with Gmsh 4.15.2, entity by entity. Both programs are given the
# same part of every element. The brick has two hexahedra, two prisms and a pyramid of
# order 2, the cube 100 tetrahedra in the parts that METIS gives in Gmsh.
using Test, Tessella
include("api_partition_common.jl")

fixture(name) = joinpath(@__DIR__, "..", "fixtures", "gmsh_4152_api_partition_$name")
const CUBE = [parse(Int, c) for c in "112322321311231321133233133121123123221312312131332111133122311232233131222233121132333112222332123231133222311113333222222333121232331111331113113311332232322311112222121111113322221213213333332233333333222222222222"]

const MODELS = Dict{String,Tuple{Shape,Vector{Tuple{Int,Int,Vector{Int}}},Vector{Int}}}(
    "skin" => (skin(), [(2, 310, [30]), (3, 111, [11])], [1, 2]),
    "six" => (open_skin(), [(2, 310, 31:36), (3, 111, [11])], [1, 2]),
    "two" => (regions(), [(3, 101, [11]), (3, 202, [22])], [1, 2]),
    "square" => ((at((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0.5, 0.5, 0)),
        [[entity(0, p, [], (15, [p])) for p in 1:4]; [entity(1, 10 + c, [c, mod1(c + 1, 4)], (1, [c, mod1(c + 1, 4)])) for c in 1:4];
         entity(2, 20, 11:14, [(2, [c, mod1(c + 1, 4), 5]) for c in 1:4]...)]), [(2, 100, [20])], [1, 1, 2, 2]))

function start(name)
    A.clear()
    if haskey(MODELS, name)
        shape, groups, parts = MODELS[name]
        # The tetrahedra keep their nodes even where a Surface uses them, as in Gmsh's run.
        build(shape; groups, loose=name in ("skin", "six"))
        name == "two" && @test G.get_element(501)[3:4] == (3, 11)
        return split_elements(parts)
    end
    A.open(fixture("$name.msh"))
    return name == "cube" ? (1:216, CUBE) : (16:24, [2, 3, 1, 2, 1, 2, 2, 3, 3])
end

function tables()
    all = Pair{Vector{String},Vector{String}}[]
    for line in eachline(fixture("tables.txt"))
        startswith(line, "#") ? continue : startswith(line, "== ") ? push!(all, String.(split(line)[2:4]) => String[]) : push!(all[end][2], line)
    end
    return all
end

@testset "tags, nodes, elements, boundaries and ghosts of every entity" begin
    session() do
        for ((name, topology, ghost), expected) in tables()
            tags, parts = start(name)
            before = (state(), A.model.get_entities(), [bounds(e...) for e in A.model.get_entities()], [owned(e...) for e in A.model.get_entities()])
            A.option("Mesh.PartitionCreateTopology", parse(Int, topology)); A.option("Mesh.PartitionCreateGhostCells", parse(Int, ghost))
            G.partition(maximum(parts), collect(Int, tags), parts)
            @testset "$name, topology $topology, ghosts $ghost" begin
                @test setdiff(rows(), expected) == [] && length(rows()) == length(expected)
                @test A.model.get_number_of_partitions() == maximum(parts)
                # Gmsh gives some Surfaces of a Volume a minus sign only because their
                # triangles start at another node. The sign here is the orientation.
                if topology == "1" && name in ("skin", "six", "cube")
                    @test all(t -> kind((3, t)) != "Partition" || closed(3, t), entities(3))
                end
                # A Surface knows the Volumes that it bounds.
                volumes = Dict(v => abs.(bounds(3, v)) for v in entities(3))
                @test all(s -> sort(A.model.get_adjacencies(2, s)[1]) == sort([v for (v, faces) in volumes if s in faces]), entities(2))
                G.unpartition()
                @test A.model.get_number_of_partitions() == 0
                @test A.model.get_entities() == before[2] && [bounds(e...) for e in before[2]] == before[3]
                @test [owned(e...) for e in before[2]] == before[4] && sort(nodes()) == sort(before[1][1][1])
            end
        end
    end
end

@testset "an interface in two pieces bounds both of its Volumes" begin
    # Three hexahedra in a ring; the last one is a part of its own.
    session(("Mesh.PartitionCreateTopology", 1)) do
        A.model.add("ring"); A.model.add_discrete_entity(3, 1)
        G.add_nodes(3, 1, 1:12, Float64[c for (x, y) in ((1, 0), (-1, 1), (-1, -1)) for (r, z) in ((1, 0), (2, 0), (2, 1), (1, 1)) for c in (r * x, r * y, z)])
        G.add_elements_by_type(1, 5, 1:3, [mod1(n + 4k, 12) for k in 0:2 for n in 1:8]); G.partition(2, 1:3, [1, 1, 2])
        @test [Int.(A.model.get_partitions(3, v)) => sort(abs.(bounds(3, v))) for v in 2:3] == [[1] => [2, 3], [2] => [2, 3]]
        @test [sort(A.model.get_adjacencies(2, s)[1]) => sort(only(G.get_elements(2, s)[3])) for s in 2:3] == [[2, 3] => 1:4, [2, 3] => 9:12]
    end
end

@testset "elements are found where they were until the element cache is rebuilt" begin
    session(("Mesh.PartitionCreateGhostCells", 1)) do
        G.partition(2, start("two")...)
        @test G.get_elements_by_type(4)[1] == [501, 502, 502, 501]
        @test G.get_element(501)[3:4] == (3, 11)
        G.rebuild_element_cache(false)
        @test G.get_element(501)[3:4] == (3, 26) && G.get_element(502)[3:4] == (3, 25)
        mesh = G.get(); before = state(); mesh.coords[1, 1] = 99
        @test state() == before
    end
end

element_data(m=A.LAST_MESH[]) = (tags = reduce(vcat, m.entity_data.external_element_tags);
    Dict(Int(tags[r]) => v for s in m.data_sections if s.name == "ElementData" for (r, v) in zip(s.elements, s.values)))

@testset "parts, ghosts and data in files" begin
    session(("Mesh.SaveAll", 1)) do
        mktempdir() do dir
            path = joinpath(dir, "given.msh"); start("skin"); A.write(path)
            open(io -> print(io, "\$ElementData\n1\n\"cells\"\n1\n0\n3\n0\n1\n2\n507 10\n508 20\n\$EndElementData\n"), path, "a")
            A.model.add("data"); open_with_data(path)
            A.option("Mesh.PartitionCreateGhostCells", 1); partition([1, 2])
            parted = described(); model = A.model.get_current()
            @test element_data() == Dict(507 => 10.0, 508 => 20.0)
            path = joinpath(dir, "written.msh"); view = A.view.add("node numbers"); all = nodes()
            A.view.add_model_data(view, 0, model, "NodeData", all, [[Float64(n)] for n in all])
            for binary in (0, 1), writer in (A.write, p -> A.view.write(view, p))
                A.option("Mesh.Binary", binary); A.option("PostProcessing.Binary", binary); writer(path)
                @test split(readuntil(path, "\$EndMeshFormat"))[3] == string(binary)
                A.model.add("again")
                if binary == 1
                    A.open(path)
                else
                    write(joinpath(dir, "parts.geo"), "Merge \"written.msh\";\n"); A.open_geo!(joinpath(dir, "parts.geo"))
                end
                @test described() == parted
                writer === A.write && @test element_data(Tessella.read_mixed_msh(path)) == Dict(507 => 10.0, 508 => 20.0)
                A.model.set_current(model)
            end
            # The old format has no parts: the file that is there stays.
            A.option("Mesh.MshFileVersion", 2.2); write(path, "kept")
            @test_throws ArgumentError A.view.write(view, path)
            @test read(path, String) == "kept"
        end
    end
end

end
