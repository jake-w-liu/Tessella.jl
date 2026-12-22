module APIPartitionRegenerateTest

using Test, Tessella

const API = Tessella.API

# Generating again after PartitionMesh (tutorials/t21.geo through open +
# generate): Gmsh 4.15.2 meshes the original entities again, deletes the
# partition surfaces' cells in generate(1) and never remeshes them, and keeps
# the partition curves and points. The counts are Gmsh's for this model, with
# Surface 1 and its own Curves and Points in partition 1, the rest in 2.
function counts()
    surfaces = [(t, length(API.mesh.get_nodes(2, t)[1]),
                 sum(length, API.mesh.get_elements(2, t)[2]; init=0))
                for (_, t) in API.model.get_entities(2)]
    cells = [sum(length, API.mesh.get_elements(k)[2]; init=0) for k in 0:2]
    return length(API.mesh.get_nodes()[1]), cells, surfaces
end

@testset "generate after partitioning keeps Gmsh's partition semantics" begin
    API.initialize()
    try
        API.option("General.Terminal", 0)
        g = API.model.geo
        for (i, (x, y)) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1), (2, 0), (2, 1)))
            g.add_point(x, y, 0, 0.25, i)
        end
        for (i, (a, b)) in enumerate(((1, 2), (2, 3), (3, 4), (4, 1), (2, 5), (5, 6), (6, 3)))
            g.add_line(a, b, i)
        end
        g.add_curve_loop([1, 2, 3, 4], 1); g.add_plane_surface([1], 1)
        g.add_curve_loop([5, 6, 7, -2], 2); g.add_plane_surface([2], 2)
        g.synchronize()
        API.mesh.generate(2)
        API.option("Mesh.PartitionCreateTopology", 1)
        tags = Int[]; parts = Int[]
        for (d, t) in API.model.get_entities()
            first = (d == 2 && t == 1) || (d == 1 && t in (1, 3, 4)) || (d == 0 && t in (1, 4))
            for block in API.mesh.get_elements(d, t)[2], x in block
                push!(tags, Int(x)); push!(parts, first ? 1 : 2)
            end
        end
        API.mesh.partition(2, tags, parts)
        @test counts()[3] == [(1, 0, 0), (2, 0, 0), (3, 14, 42), (4, 15, 44)]
        API.mesh.generate(1)
        @test counts()[3] == [(1, 0, 0), (2, 0, 0), (3, 0, 0), (4, 0, 0)]
        API.mesh.generate(2)
        @test counts()[3] == [(1, 14, 42), (2, 15, 44), (3, 0, 0), (4, 0, 0)]
        @test counts()[2][3] == 86
        # Gmsh's partition topology adds 4 interface lines over Curve 2 and
        # the partition points; they survive the new generates.
        @test counts()[1:2] == (85, [17, 60, 86])
    finally
        API.finalize()
    end
end

# A mesh given node by node on the CAD square: four triangles around a node.
function added_square()
    gmsh = Tessella.gmsh
    gmsh.clear(); gmsh.model.add("r")
    gmsh.model.occ.addRectangle(0, 0, 0, 1, 1); gmsh.model.occ.synchronize()
    mesh = gmsh.model.mesh
    for (tag, x) in ((10, [0, 0, 0]), (20, [1, 0, 0]), (30, [1, 1, 0]), (40, [0, 1, 0]))
        mesh.addNodes(0, tag ÷ 10, [tag], x)
    end
    mesh.addNodes(2, 1, [50], [0.7, 0.6, 0], [0.7, 0.6])
    for t in 1:4
        mesh.addElements(0, t, [15], [[100 + t]], [[10t]])
        mesh.addElements(1, t, [1], [[200 + t]], [[10t, 10mod1(t + 1, 4)]])
    end
    mesh.addElements(2, 1, [2], [[311, 312, 313, 314]],
                     [[10, 20, 50, 20, 30, 50, 30, 40, 50, 40, 10, 50]])
    return mesh
end

# A discrete triangle beside it, given after the mesh of the square.
function added_triangle(mesh, surface=9)
    Tessella.gmsh.model.addDiscreteEntity(2, surface)
    mesh.addNodes(2, surface, [1001, 1002, 1003], [2, 0, 0, 3, 0, 0, 2, 1, 0])
    mesh.addElements(2, surface, [2], [[4001]], [[1001, 1002, 1003]])
end

# Parts, entities, partition and ghost entities, nodes and elements.
function partition_state()
    model = Tessella.gmsh.model
    entities = model.getEntities()
    kinds = [first(split(model.getType(e...))) for e in entities]
    return (model.getNumberOfPartitions(), length(entities), count(==("Partition"), kinds),
            count(==("Ghost"), kinds), length(model.mesh.getNodes()[1]),
            sum(length, model.mesh.getElements()[2]; init=0))
end

@testset "a mesh with added elements is partitioned, and partitioned again" begin
    gmsh = Tessella.gmsh
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("Mesh.PartitionCreateGhostCells", 1)
        # The counts are Gmsh 4.15.2's.
        mesh = added_square()
        mesh.partition(2)
        @test partition_state() == (2, 24, 13, 2, 5, 20)
        mesh.partition(3)
        @test partition_state() == (3, 30, 18, 3, 5, 27)
        mesh.unpartition()
        @test partition_state() == (0, 9, 0, 0, 5, 12)
        mesh = added_square(); added_triangle(mesh)
        mesh.partition(3)
        @test partition_state() == (3, 27, 14, 3, 8, 21)
        # Elements added to a generated mesh get a part too; every tag stays.
        mesh = added_square(); mesh.clear()
        mesh.setSize(gmsh.model.getEntities(0), 0.25); mesh.generate(2)
        added_triangle(mesh)
        cells() = (tags = mesh.getElements(2)[2]; sort(reduce(vcat, tags)))
        before = (sort(mesh.getNodes()[1]), cells())
        for parts in (3, 2)
            mesh.partition(parts)
            @test gmsh.model.getNumberOfPartitions() == parts
            @test sort(mesh.getNodes()[1]) == before[1]
            owned = [e for e in gmsh.model.getEntities(2) if startswith(gmsh.model.getType(e...), "Partition")]
            tags = reduce(vcat, [reduce(vcat, mesh.getElements(e...)[2]) for e in owned])
            @test sort(tags) == before[2]
            @test count(e -> gmsh.model.getParent(e...) == (2, 9), owned) == 1
        end
        mesh.unpartition()
        @test (sort(mesh.getNodes()[1]), cells()) == before
        @test mesh.getElements(2, 9)[2] == [[4001]]
    finally
        gmsh.finalize()
    end
end

# All a call could change: the entities with their mesh, parts and ghosts, the
# whole mesh in its order, the largest tags, and the elements shown.
function session_state()
    model = Tessella.gmsh.model; mesh = model.mesh
    entities = model.getEntities(); tags = mesh.getElements()[2]
    stored = try typeof(API.mesh.get()) catch err typeof(err) end
    return (entities, [(model.getType(e...), model.getPartitions(e...), mesh.getNodes(e...),
                        mesh.getElements(e...), mesh.getGhostElements(e...)) for e in entities],
            mesh.getNodes(), mesh.getElements(), mesh.getMaxNodeTag(), mesh.getMaxElementTag(),
            mesh.getVisibility(reduce(vcat, tags)), model.getNumberOfPartitions(), stored)
end

@testset "a rejected call leaves the mesh and its parts as they were" begin
    gmsh = Tessella.gmsh
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("Mesh.PartitionCreateGhostCells", 1)
        cells = [101:104; 201:204; 311:314; 4001]
        parts = [isodd(i) ? 1 : 2 for i in eachindex(cells)]
        for parted in (false, true)
            mesh = added_square()
            parted && mesh.partition(3)
            added_triangle(mesh); mesh.setVisibility([311, 4001], 0)
            before = session_state()
            for (count, tags, owners) in ((2, [99], [1]), (2, cells[2:end], parts[2:end]),
                    (2, [cells; 101], [parts; 1]), (2, cells, [0; parts[2:end]]),
                    (2, cells, [3; parts[2:end]]), (0, Int[], Int[]))
                @test_throws ArgumentError mesh.partition(count, tags, owners)
                @test isequal(session_state(), before)
            end
            for method in ("Laplace2D", "Relocate2D")
                @test_throws ArgumentError mesh.optimize(method, false, 1, [(2, 55)])
                @test isequal(session_state(), before)
            end
            mesh.partition(2, cells, parts)
            @test partition_state() == (2, 31, 19, 2, 8, 25)   # as Gmsh 4.15.2
            @test mesh.getVisibility([311, 312, 4001]) == [0, 1, 0]
        end
        mesh = added_square(); mesh.setOrder(2); added_triangle(mesh)
        before = session_state()
        @test_throws ArgumentError mesh.optimize("Laplace2D")
        @test isequal(session_state(), before)
    finally
        gmsh.finalize()
    end
end

# A box of 4 x 4 x 4 nodes in three parts, and a discrete triangle beside it.
function parted_box()
    gmsh = Tessella.gmsh
    gmsh.clear(); gmsh.model.add("b")
    gmsh.model.occ.addBox(0, 0, 0, 1, 1, 1); gmsh.model.occ.synchronize()
    mesh = gmsh.model.mesh
    foreach(e -> mesh.setTransfiniteCurve(e[2], 4), gmsh.model.getEntities(1))
    foreach(e -> mesh.setTransfiniteSurface(e[2]), gmsh.model.getEntities(2))
    mesh.setTransfiniteVolume(1); mesh.generate(3)
    mesh.partition(3); added_triangle(mesh, 99)
    return mesh
end

# Cells of an entity, or of all of a dimension, and their volume or area.
function measure(mesh, dim, tag=-1)
    tags = reduce(vcat, mesh.getElements(dim, tag)[2]; init=UInt64[])
    return length(tags), sum(mesh.getElementQualities(tags, "volume"))
end

@testset "a partitioned mesh is optimized and recombined part by part" begin
    gmsh = Tessella.gmsh
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        # Nodes, triangles and tetrahedra are Gmsh 4.15.2's.
        for (method, nodes, tetrahedra) in (("", 67, 162), ("Relocate3D", 67, 162),
                ("Netgen", 89, 289), ("Laplace2D", 67, 162), ("HighOrder", 67, 162))
            mesh = parted_box(); mesh.optimize(method)
            @test length(mesh.getNodes()[1]) == nodes
            @test measure(mesh, 2)[1] == 141
            @test measure(mesh, 3)[1] == tetrahedra && measure(mesh, 3)[2] ≈ 1
            @test partition_state()[1:4] == (3, 97, 69, 0)
        end
        # Every part of a side keeps its area; Gmsh moves the nodes of the parts.
        mesh = parted_box()
        parts = [t for (_, t) in gmsh.model.getEntities(2)
                 if startswith(gmsh.model.getType(2, t), "Partition") && gmsh.model.getParent(2, t)[1] == 2]
        areas = [measure(mesh, 2, t)[2] for t in parts]
        mesh.recombine()
        @test [measure(mesh, 2, t)[2] for t in parts] ≈ areas
        @test 3 in mesh.getElementTypes(2) && measure(mesh, 2)[1] < 141
        @test partition_state()[1:4] == (3, 97, 69, 0)
    finally
        gmsh.finalize()
    end
end

# Ghost entities with their elements and the parts these belong to.
function ghost_entities()
    model = Tessella.gmsh.model
    return Dict(e => Dict(zip(model.mesh.getGhostElements(e...)...)) for e in model.getEntities()
                if startswith(model.getType(e...), "Ghost"))
end

@testset "ghost cells of a $(dim)-D mesh are kept in a file" for dim in (2, 3)
    gmsh = Tessella.gmsh
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("b"); gmsh.model.occ.addBox(0, 0, 0, 1, 1, 1); gmsh.model.occ.synchronize()
        foreach(e -> gmsh.model.mesh.setTransfiniteCurve(e[2], 4), gmsh.model.getEntities(1))
        foreach(e -> gmsh.model.mesh.setTransfiniteSurface(e[2]), gmsh.model.getEntities(2))
        gmsh.model.mesh.setTransfiniteVolume(1); gmsh.model.mesh.generate(dim)
        gmsh.option.setNumber("Mesh.PartitionCreateGhostCells", 1); gmsh.model.mesh.partition(3)
        ghosts = ghost_entities()
        @test length(ghosts) == 3 && all(e -> e[1] == dim, keys(ghosts))
        @test all(!isempty, values(ghosts))
        mktempdir() do dir
            for binary in (0, 1)
                path = joinpath(dir, "ghosts$binary.msh")
                gmsh.option.setNumber("Mesh.Binary", binary); gmsh.write(path)
                counts = open(path) do io
                    readuntil(io, "\$Entities\n")
                    binary == 1 ? [read(io, UInt64) for _ in 1:4] : parse.(Int, split(readline(io)))
                end
                @test counts == [8, 12, 6, 1]    # as in Gmsh's file: no part and no ghost entity
                gmsh.open(path)
                @test ghost_entities() == ghosts
            end
        end
    finally
        gmsh.finalize()
    end
end

# Data rows and ghost cells of a written file: name => (tags, values), and
# (element, its part, parts where it is a ghost).
function file_rows(path)
    file = Tessella.Elements.read_mixed_msh(path)
    nodes = file.entity_data.external_node_tags
    elements = reduce(vcat, file.entity_data.external_element_tags)
    tetrahedra = elements[[Tessella.Elements.msh_dimension(b.msh) == 3 for b in file.blocks for _ in b.tags]]
    rows = Dict(s.name => (s.name == "NodeData" ? nodes[s.nodes] : elements[s.elements], s.values)
                for s in file.data_sections)
    ghosts = Set((elements[g.element], g.partition, g.ghost_partitions) for g in file.partition_data.ghost_elements)
    return nodes, tetrahedra, rows, ghosts
end

@testset "data and ghost cells of a file follow their elements" begin
    gmsh = Tessella.gmsh
    gmsh.initialize()
    mktempdir() do dir
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("Mesh.PartitionCreateGhostCells", 1)
        mesh = parted_box()
        path = joinpath(dir, "box.msh"); gmsh.write(path)
        nodes = mesh.getNodes()[1]; tetrahedra = unique(mesh.getElementsByType(4)[1])
        # Every value is the tag of its node or element.
        open(path, "a") do io
            for (name, tags, width) in (("NodeData", nodes, 1), ("ElementData", tetrahedra, 1),
                                        ("ElementNodeData", tetrahedra, 4))
                println(io, "\$$name\n1\n\"$name\"\n1\n0\n3\n0\n1\n", length(tags))
                foreach(t -> println(io, t, name == "ElementNodeData" ? " 4" : "", " $t"^width), tags)
                println(io, "\$End$name")
            end
        end
        ghosts = file_rows(path)[4]
        element = first(first(ghosts))
        part = minimum(t for (_, t) in gmsh.model.getEntities(3) if gmsh.model.getType(3, t) == "Partition volume")
        surface = minimum(t for (_, t) in gmsh.model.getEntities(2) if startswith(gmsh.model.getType(2, t), "Partition"))
        for (change, left) in ((() -> nothing, 162),
                (() -> mesh.removeElements(mesh.getElement(element)[3:4]..., [element]), 161),
                (() -> mesh.removeElements(2, surface), 162),
                (() -> mesh.removeElements(3, part), 108),
                (() -> mesh.clear([(3, part)]), 108),
                (() -> mesh.reorderElements(4, part, 53:-1:0), 162))
            gmsh.open(path); change()
            written = joinpath(dir, "written.msh"); gmsh.write(written)
            points, cells, rows, kept = file_rows(written)
            @test length(cells) == left
            for (name, tags, width) in (("NodeData", points, 1), ("ElementData", cells, 1),
                                        ("ElementNodeData", cells, 4))
                @test rows[name][2] == repeat(rows[name][1]; inner=width)
                @test Set(rows[name][1]) == intersect(Set(tags), Set(name == "NodeData" ? nodes : tetrahedra))
            end
            @test !isempty(kept) && kept == filter(g -> g[1] in cells, ghosts)
        end
    end
    gmsh.finalize()
end

# Type, parent, partitions, elements and their nodes of every part.
function part_table()
    model = Tessella.gmsh.model
    return Dict(e => (model.getType(e...), model.getParent(e...), model.getPartitions(e...),
                      (reduce(vcat, rows; init=UInt64[]) for rows in model.mesh.getElements(e...)[2:3])...)
                for e in model.getEntities() if startswith(model.getType(e...), "Partition"))
end

# Ghost cells by the sum of their corners, with the part each one belongs to.
function ghost_places()
    mesh = Tessella.gmsh.model.mesh
    tags, x, _ = mesh.getNodes()
    node = Dict(t => x[3i-2:3i] for (i, t) in enumerate(tags))
    return Dict(e => Dict(round.(sum(node[n] for n in mesh.getElement(t)[2][1:4]); digits=6) => p for (t, p) in cells)
                for (e, cells) in ghost_entities())
end

@testset "a changed mesh keeps its parts, in memory and in a file" begin
    gmsh = Tessella.gmsh
    gmsh.initialize()
    mktempdir() do dir
        gmsh.option.setNumber("General.Terminal", 0)
        path = joinpath(dir, "parts.msh"); mesh = gmsh.model.mesh
        part() = minimum(e for e in gmsh.model.getEntities(3) if gmsh.model.getType(e...) == "Partition volume")
        # Nodes, and cells of the parts by dimension, are Gmsh 4.15.2's.
        for (change, nodes, cells) in ((() -> mesh.setOrder(2), 343, [17, 60, 140, 162]),
                (() -> mesh.setOrder(4), 2197, [17, 60, 140, 162]),
                (() -> mesh.refine(), 343, [17, 120, 560, 1296]),
                (() -> mesh.generate(1), 46, [17, 60, 0, 0]),
                (() -> mesh.reclassifyNodes(), 64, [17, 60, 140, 162]),
                (() -> gmsh.model.removeEntities([part()]), 64, [17, 60, 140, 108]))
            parted_box(); change()
            table = part_table()
            @test [sum(length(r[4]) for ((d, _), r) in table if d == dim) for dim in 0:3] == cells
            @test length(union((r[5] for r in values(table))...)) == nodes
            gmsh.write(path); gmsh.open(path)
            @test part_table() == table
        end
        # A cell of another order is the same ghost.
        gmsh.option.setNumber("Mesh.PartitionCreateGhostCells", 1)
        parted_box(); ghosts = ghost_places()
        for order in (2, 3, 1)
            mesh.setOrder(order)
            @test ghost_places() == ghosts
        end
        gmsh.write(path); gmsh.open(path)
        @test ghost_places() == ghosts
    end
    gmsh.finalize()
end

end
