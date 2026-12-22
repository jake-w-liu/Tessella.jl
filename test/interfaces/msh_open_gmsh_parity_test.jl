module MshOpenGmshParityTest

using Test, Tessella

# Gmsh 4.15.2 opens every file below; each expectation was taken from Gmsh itself
# (gmsh.open + the matching gmsh.model query on the same text).
const API = Tessella.API

const NEGATIVE_TET = """
\$MeshFormat
4.1 0 8
\$EndMeshFormat
\$Entities
0 0 0 1
1 0 0 0 1 1 1 1 1 0
\$EndEntities
\$Nodes
1 4 1 4
3 1 0 4
1
2
3
4
0 0 0
1 0 0
0 1 0
0 0 1
\$EndNodes
\$Elements
1 1 1 1
3 1 4 1
1 1 3 2 4
\$EndElements
"""

# A two-part line whose parent and partition entity both carry group zero.
const PARTITION_ZERO = raw"""
$MeshFormat
4.1 0 8
$EndMeshFormat
$Entities
2 1 0 0
1 0 0 0 0
2 1 0 0 0
11 0 0 0 1 0 0 1 0 2 1 -2
$EndEntities
$PartitionedEntities
2
0
2 1 0 0
21 0 1 1 1 0 0 0 0
22 0 2 1 2 1 0 0 0
21 1 11 2 1 2 0 0 0 1 0 0 1 0 2 21 -22
$EndPartitionedEntities
$Nodes
3 3 10 30
0 21 0 1
10
0 0 0
0 22 0 1
20
1 0 0
1 21 0 1
30
0.5 0 0
$EndNodes
$Elements
1 2 101 102
1 21 1 2
101 10 30
102 30 20
$EndElements
"""

# Two tetrahedra, the second with its own nodes lying on the first one's face
# (a hanging node) and one inverted element.
const HANGING = """
\$MeshFormat
4.1 0 8
\$EndMeshFormat
\$Entities
0 0 0 1
1 0 0 -1 1 1 1 1 1 0
\$EndEntities
\$Nodes
1 7 1 7
3 1 0 7
1
2
3
4
5
6
7
0 0 0
1 0 0
0 1 0
0 0 1
1 1 1
0.25 0.25 0
0.3 0.2 -1
\$EndNodes
\$Elements
1 2 1 2
3 1 4 2
1 1 2 3 4
2 1 5 6 7
\$EndElements
"""

# A surface whose boundary lists its two curves twice (seam style), with a
# Curve that carries no element.
const SEAM = """
\$MeshFormat
4.1 0 8
\$EndMeshFormat
\$Entities
3 2 1 0
1 0 0 0 0
2 1 0 0 0
3 0 1 0 0
1 0 0 0 1 0 0 0 2 -1 2
2 0 0 0 0 1 0 0 2 -3 1
1 0 0 0 1 1 0 0 4 1 2 -1 -2
\$EndEntities
\$Nodes
4 3 1 3
0 1 0 1
1
0 0 0
0 2 0 1
2
1 0 0
0 3 0 1
3
0 1 0
2 1 0 0
\$EndNodes
\$Elements
1 1 1 1
2 1 2 1
1 1 2 3
\$EndElements
"""

const PERIODIC = """
\$MeshFormat
4.1 0 8
\$EndMeshFormat
\$Entities
4 2 0 0
1 0 0 0 0
2 0 1 0 0
3 1 0 0 0
4 1 1 0 0
1 0 0 0 0 1 0 0 2 -1 2
2 1 0 0 1 1 0 0 2 -3 4
\$EndEntities
\$Nodes
2 4 1 4
1 1 0 2
1
2
0 0 0
0 1 0
1 2 0 2
3
4
1 0 0
1 1 0
\$EndNodes
\$Elements
2 2 1 2
1 1 1 1
1 1 2
1 2 1 1
2 3 4
\$EndElements
\$Periodic
3
0 3 1
0
1
3 1
0 4 2
0
1
4 2
1 2 1
0
2
3 1
4 2
\$EndPeriodic
"""

# MSH 4.0 ASCII (version printed as "4" by Gmsh): entity-tag-first block
# headers, node and element records interleaved, a six-value box for Points.
const MSH40 = """
\$MeshFormat
4 0 8
\$EndMeshFormat
\$PhysicalNames
1
3 1 "all"
\$EndPhysicalNames
\$Entities
1 0 0 1
1 0 0 0 0 0 0 0
1 0 0 0 1 1 1 1 1 0
\$EndEntities
\$Nodes
2 4
1 0 0 1
1 0 0 0
1 3 0 3
2 1 0 0
3 0 1 0
4 0 0 1
\$EndNodes
\$Elements
1 1
1 3 4 1
1 1 3 2 4
\$EndElements
"""

# Old-style partitioned MSH 2.2: tags are physical, elementary, #partitions, partition.
partitioned(version, tags) = """
\$MeshFormat
$version 0 8
\$EndMeshFormat
\$Nodes
4
1 0 0 0
2 1 0 0
3 1 1 0
4 0 1 0
\$EndNodes
\$Elements
2
1 2 $(length(tags[1])) $(join(tags[1], ' ')) 1 2 3
2 2 $(length(tags[2])) $(join(tags[2], ' ')) 1 3 4
\$EndElements
"""

function with_file(f, text)
    path = tempname() * ".msh"
    write(path, text)
    try
        return f(path)
    finally
        rm(path; force = true)
    end
end

function opened(f, text)
    with_file(text) do path
        API.initialize()
        try
            API.open(path)
            return f()
        finally
            API.finalize()
        end
    end
end

@testset "A.open accepts what Gmsh opens" begin
    @testset "MSH 4.1 explicitly counted physical group zero" begin
        # In Gmsh 4.15.2, 3 7 0 4 is a list of three memberships, in
        # declaration order. A name with tag 0 receives an automatic number.
        source = replace(NEGATIVE_TET,
            "1 0 0 0 1 1 1 1 1 0" => "1 0 0 0 1 1 1 3 7 0 4 0",
            "\$Entities" => "\$PhysicalNames\n1\n3 0 \"body\"\n\$EndPhysicalNames\n\$Entities")
        opened(source) do
            groups = [(3,0),(3,4),(3,7)]
            @test API.model.get_physical_groups() == groups
            @test API.model.get_physical_groups_for_entity(3,1) == [7,0,4]
            @test API.model.get_physical_name(3,0) == ""
            @test API.model.get_physical_name(3,1) == "body"
            mktempdir() do dir
                for binary in (0,1)
                    path = joinpath(dir,"explicit.msh")
                    API.option("Mesh.Binary",binary)
                    API.write(path)
                    if binary == 0
                        @test occursin(" 3 7 0 4 0\n",read(path,String))
                    end
                    # Low-level MixedMesh keeps its positive-only contract.
                    @test_throws ArgumentError Tessella.Elements.read_mixed_msh(path)
                    API.open(path)
                    @test API.model.get_physical_groups() == groups
                    @test API.model.get_physical_groups_for_entity(3,1) == [7,0,4]
                    @test API.model.get_entities_for_physical_group(3,0) == [1]
                    @test API.mesh.get_elements(3)[3] == [[1,3,2,4]]
                    API.clear()
                    API.model.add_discrete_entity(2,99)
                    API.merge(path)
                    @test API.model.get_physical_groups() == groups
                    @test (2,99) in API.model.get_entities()
                end
            end
        end
        # Only membership in physical group 0. MSH 2.2 uses its single
        # zero-valued material field for an unassigned element.
        plain = replace(NEGATIVE_TET,"1 0 0 0 1 1 1 1 1 0" => "1 0 0 0 1 1 1 1 0 0")
        opened(plain) do
            @test API.model.get_physical_groups() == [(3,0)]
            mktempdir() do dir
                path = joinpath(dir,"legacy.msh")
                API.option("Mesh.MshFileVersion",2.2)
                API.write(path)
                API.open(path)
                @test isempty(API.model.get_physical_groups())
                @test length(only(API.mesh.get_elements(3)[2])) == 1
            end
        end
        opened(PARTITION_ZERO) do
            mktempdir() do dir
                for binary in (0,1)
                    path = joinpath(dir,"partitioned.msh")
                    API.option("Mesh.Binary",binary)
                    API.write(path)
                    API.open(path)
                    @test API.model.get_physical_groups() == [(1,0)]
                    @test API.model.get_entities_for_physical_group(1,0) == [11,21]
                    @test API.mesh.get_elements(1)[2] == [[101,102]]
                end
            end
        end
    end

    @testset "inverted and hanging tetrahedra" begin
        opened(NEGATIVE_TET) do
            types, tags, nodes = API.mesh.get_elements(3)
            @test types == [4] && nodes == [[1, 3, 2, 4]]
        end
        opened(HANGING) do
            _, tags, nodes = API.mesh.get_elements(3)
            @test length(tags[1]) == 2 && length(API.mesh.get_nodes()[1]) == 7
            out = tempname() * ".msh"
            API.option("Mesh.MshFileVersion", 4.1)
            API.write(out)
            API.initialize()
            API.open(out)
            @test API.mesh.get_elements(3)[3] == nodes
            rm(out)
        end
    end

    @testset "format versions 2.0, 2.1 and 4.2" begin
        for version in ("2.0", "2.1", "2.2")
            # Before 2.2 the third tag is the partition number itself.
            tags = version == "2.2" ? ([1, 1, 1, 1], [1, 1, 1, 2]) : ([1, 1, 1], [1, 1, 2])
            opened(partitioned(version, tags)) do
                @test API.model.get_number_of_partitions() == 2
            end
        end
        opened(replace(NEGATIVE_TET, "4.1 0 8" => "4.2 0 8")) do
            @test length(API.mesh.get_nodes()[1]) == 4
        end
    end

    @testset "MSH 4.0 ASCII" begin
        opened(MSH40) do
            @test API.mesh.get_nodes()[1] == UInt64[1, 2, 3, 4]
            @test API.mesh.get_elements(3)[3] == [UInt64[1, 3, 2, 4]]
            @test API.model.get_physical_name(3, 1) == "all"
        end
    end

    @testset "old-style MSH 2 partitions become partition entities" begin
        opened(partitioned("2.2", ([1, 1, 1, 1], [1, 1, 1, 2]))) do
            @test API.model.get_number_of_partitions() == 2
            @test API.model.get_partitions(2, 2) == [1]
            @test API.model.get_partitions(2, 3) == [2]
            @test API.model.get_parent(2, 2) == (2, 1)
            @test API.mesh.get_elements(2, 2)[2] == [UInt64[1]]
            @test API.mesh.get_elements(2, 3)[2] == [UInt64[2]]
        end
    end

    @testset "old-style partition merge includes the current mesh and publishes atomically" begin
        base = """
            \$MeshFormat
            2.2 0 8
            \$EndMeshFormat
            \$Nodes
            3
            11 2 0 0
            12 3 0 0
            13 2 1 0
            \$EndNodes
            \$Elements
            1
            11 2 2 0 1 11 12 13
            \$EndElements
            """
        # A Hex8 of two partitions without a cell of partition 1 itself.
        shared = """
            \$MeshFormat
            2.2 0 8
            \$EndMeshFormat
            \$Nodes
            8
            1 0 0 0
            2 1 0 0
            3 1 1 0
            4 0 1 0
            5 0 0 1
            6 1 0 1
            7 1 1 1
            8 0 1 1
            \$EndNodes
            \$Elements
            1
            1 5 4 0 2 1 2 1 2 3 4 5 6 7 8
            \$EndElements
            """
        # Gmsh 4.15.2: the cell belongs to partition 2 alone.
        cell = [((3, 2), (-1, -1), []), ((3, 3), (3, 2), [2])]
        parts() = [(e, API.model.get_parent(e...), API.model.get_partitions(e...)) for e in API.model.get_entities()]
        opened(() -> @test(parts() == cell), shared)
        opened(base) do
            with_file(API.merge, shared)
            @test parts() == [((2, 1), (-1, -1), []); ((2, 2), (2, 1), [1]); cell]
            @test length(API.mesh.get_nodes()[1]) == 11
        end
        opened(base) do
            state() = (API.model.list(), API.model.get_entities(), API.mesh.get_nodes(),
                       API.mesh.get_elements(), API.option("Mesh.PartitionCreateTopology"))
            before = deepcopy(state())
            # the last node of the cell is not in the file
            with_file(replace(shared, "\n8\n1 0 0 0" => "\n7\n1 0 0 0", "8 0 1 1\n" => "")) do path
                for operation in (API.open, API.merge)
                    @test_throws ArgumentError operation(path)
                    @test state() == before
                end
            end
            # Gmsh 4.15.2 puts the original triangle in partition 1.
            with_file(partitioned("2.2", ([0,2,1,1], [0,2,1,2]))) do path
                @test API.merge(path) === nothing
            end
            @test length(API.mesh.get_nodes()[1]) == 7
            @test API.model.get_number_of_partitions() == 2
            @test API.model.get_partitions(1, 1) == [1,2]
            @test [API.model.get_partitions(2, t) for t in 3:5] == [[1],[1],[2]]
            @test API.mesh.get_elements(2, 3)[2] == [UInt64[11]]
            @test API.option("Mesh.PartitionCreateTopology") == last(before)
        end
    end

    @testset "boundary entities are listed once" begin
        opened(SEAM) do
            @test [b[2] for b in API.model.get_boundary([(2, 1)], false, false, false)] == [1, 2]
        end
    end

    @testset "bounding boxes of loaded entities" begin
        opened(SEAM) do
            @test API.model.get_bounding_box(0, 3) == (0.0, 1.0, 0.0, 0.0, 1.0, 0.0)
            @test API.model.get_bounding_box(2, 1) == (0.0, 0.0, 0.0, 1.0, 1.0, 0.0)
            # Gmsh: a Curve without elements has an empty box.
            err = try API.model.get_bounding_box(1, 1); nothing catch e; e end
            @test err isa ArgumentError && occursin("Empty bounding box", err.msg)
            @test API.model.get_bounding_box(-1, -1) == (0.0, 0.0, 0.0, 1.0, 1.0, 0.0)
            @test API.model.get_entities_in_bounding_box(-1, -1, -1, 2, 2, 2, 1) == [(1, 1), (1, 2)]
            @test API.model.get_entities_in_bounding_box(-1, -1, -1, 2, 2, 2, 0) ==
                  [(0, 1), (0, 2), (0, 3)]
        end
    end

    @testset "periodic Points and Curves of a loaded file" begin
        opened(PERIODIC) do
            master, slaves, masters, affine = API.mesh.get_periodic_nodes(0, 3, false)
            @test master == 1 && slaves == [3] && masters == [1] && isempty(affine)
            master, slaves, masters, _ = API.mesh.get_periodic_nodes(1, 2, false)
            @test master == 1
            @test sort(collect(zip(slaves, masters))) == [(3, 1), (4, 2)]
            @test API.mesh.get_periodic_nodes(1, 1, false)[1] == 1
        end
    end

    @testset "Gmsh-shaped model data" begin
        API.initialize()
        try
            API.model.add("m")
            API.model.geo.add_point(0, 0, 0; meshSize = 1.0)
            API.model.geo.add_point(1, 0, 0; meshSize = 1.0)
            API.model.geo.add_line(1, 2)
            API.model.geo.synchronize()
            API.mesh.generate(1)
            nodes = API.mesh.get_nodes()[1]
            view = API.view.add("v")
            API.view.add_model_data(view, 0, "m", "NodeData", nodes,
                [[Float64(i), 2.0i] for i in eachindex(nodes)], 0.5, 2)
            kind, tags, data, time, components = API.view.get_model_data_full(view, 0)
            @test kind == "NodeData" && tags == nodes && time == 0.5 && components == 2
            @test data == [[Float64(i), 2.0i] for i in eachindex(nodes)]
            @test API.view.get_model_data(view, 0)[3] == reduce(vcat, data)
        finally
            API.finalize()
        end
    end
end

end # module
