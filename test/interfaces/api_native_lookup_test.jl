module APINativeLookupTest
# Elements and nodes by tag, compared with Gmsh 4.15.2: the catalogue of the elements is
# made once and made anew only by some calls, and an unknown tag is an error whose
# effect the option General.AbortOnError sets.
using Test, Tessella
include("api_mesh_common.jl")

const LOST = (Int32(-1), UInt64[], -1, -1)
child(tag) = G.get_element(tag)
last_error() = A.logger.get_last_error()

# A square (element 7001 on Surface 49) and a triangle (9001 on Surface 50).
function two_surfaces()
    A.clear(); A.model.add("A")
    foreach(t -> A.model.add_discrete_entity(2, t), (49, 50))
    G.add_nodes(2, 49, 1001:1004, [0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0]); G.add_elements_by_type(49, 3, [7001], 1001:1004)
    G.add_nodes(2, 50, 2001:2003, [3, 0, 0, 4, 0, 0, 3, 1, 0]); G.add_elements_by_type(50, 2, [9001], 2001:2003)
end
# The triangles 9004 and 9005 of the square are not in the catalogue made before the split.
function split_square()
    two_surfaces(); G.set_visibility([7001], 1); G.split_quadrangles(1.0, 49)
end
found(tags=(9004, 9005)) = [Int.(child(t)[2]) for t in tags]
const CHILDREN = [[1002, 1003, 1004], [1004, 1001, 1002]]
const NONE = [Int[], Int[]]

const MOVE = [1.0, 0, 0, 0.125, 0, 1, 0, 0, 0, 0, 1, 0]
const STAY = [1.0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0]

@testset "unsigned coordinate and connectivity ranges" begin
    session() do
        A.model.add_discrete_entity(1, 1)
        G.add_nodes(1, 1, UInt64[], UInt64(1):UInt64(6))
        @test G.get_node(2)[1] == [4, 5, 6]
        G.add_nodes(1, 1, UInt64[], UInt64(7):UInt64(9))
        @test G.get_node(3)[1] == [7, 8, 9]
        G.add_elements_by_type(1, 1, UInt64[], UInt64(2):UInt64(3))
        @test G.get_element(1)[2] == [2, 3]
    end
end

@testset "new elements are found after the catalogue is made anew" begin
    session(("General.AbortOnError", 0)) do
        # Name, call, and the triangles found then.
        for (name, change, expected) in [
                ("nothing", () -> nothing, NONE),
                ("rebuild if necessary", () -> G.rebuild_element_cache(true), NONE),
                ("nodes with a coordinate missing", () -> (A.option("General.AbortOnError", 2); @test_throws("coordinates", G.add_nodes(2, 50, [4001], [5.0, 0])); A.option("General.AbortOnError", 0)), NONE),
                ("a node moved", () -> G.set_node(2001, [3.125, 0, 0], Float64[]), NONE),
                ("the new elements hidden", () -> G.set_visibility([9004, 9005], 0), NONE),
                ("another Surface moved", () -> G.affine_transform(MOVE, [(2, 50)]), NONE),
                ("the Surface moved nowhere", () -> G.affine_transform(STAY, [(2, 49)]), NONE),
                ("elements in another order", () -> G.reorder_elements(2, 49, [1, 0]), NONE),
                ("another tag for the Surface", () -> A.model.set_tag(2, 49, 149), NONE),
                ("another tag for the other Surface", () -> A.model.set_tag(2, 50, 150), NONE),
                ("nodes classified again", () -> G.reclassify_nodes(), NONE),
                ("the CAD kernel read twice", () -> (A.model.geo.synchronize(); A.model.geo.synchronize()), NONE),
                ("another model", () -> (A.model.add("B"); A.model.set_current("A")), NONE),
                ("another model removed", () -> (A.model.add("B"); A.model.remove(); A.model.set_current("A")), NONE),
                ("rebuild", () -> G.rebuild_element_cache(false), CHILDREN),
                ("a node added", () -> G.add_nodes(2, 50, [4001], [5.0, 0, 0]), CHILDREN),
                ("no node added", () -> G.add_nodes(2, 50, [], []), CHILDREN),
                ("an element added", () -> G.add_elements_by_type(50, 2, [10001], 2001:2003), CHILDREN),
                ("no element added", () -> G.add_elements_by_type(50, 2, [], []), CHILDREN),
                ("no type added", () -> G.add_elements(2, 50, [], [], []), CHILDREN),
                ("the other Surface turned", () -> G.reverse([(2, 50)]), CHILDREN),
                ("all turned", () -> G.reverse([]), [[1002, 1004, 1003], [1004, 1002, 1001]]),
                ("another element turned", () -> G.reverse_elements([9001]), CHILDREN),
                ("no element turned", () -> G.reverse_elements([]), CHILDREN),
                ("the same element tags", () -> G.renumber_elements([9004, 9005, 9001], [9004, 9005, 9001]), CHILDREN),
                ("the same node tags", () -> (n = nodes(); G.renumber_nodes(n, n)), CHILDREN),
                ("other node tags", () -> (n = nodes(); G.renumber_nodes(n, n .+ 10000)), [c .+ 10000 for c in CHILDREN]),
                ("the other element removed", () -> G.remove_elements(2, 50, [9001]), CHILDREN)]
            split_square()
            @testset "$name" begin
                @test found() == NONE && G.get_visibility([9004, 9005]) == [0, 0]
                change()
                @test found() == expected
            end
        end
        split_square(); G.renumber_elements([9004, 9005, 9001], [29004, 29005, 29001])
        @test found((29004, 29005)) == CHILDREN && found() == NONE
        # The rows keep their owner in the catalogue until it is made anew.
        for (old, new, tag) in ((49, 149, 9004), (50, 150, 9001))
            split_square(); G.rebuild_element_cache(false); A.model.set_tag(2, old, new)
            @test child(tag)[4] == old
            G.rebuild_element_cache(false)
            @test child(tag)[4] == new
        end
        # Other tags after the order is set, with Mesh.Renumber.
        for (renumber, tags, expected) in ((0, (9006, 9007), CHILDREN), (1, (1, 2), [[2, 3, 4], [4, 1, 2]]))
            split_square(); A.option("Mesh.Renumber", renumber); G.set_order(1)
            @test found(tags) == expected
        end
    end
end

@testset "generated elements stay found after the CAD kernel is read" begin
    session(("General.AbortOnError", 0)) do
        for change in (() -> nothing, () -> A.model.geo.synchronize(), () -> (A.model.geo.add_point(5, 5, 0); A.model.geo.synchronize()),
                       () -> (p = A.model.geo.add_point(5, 5, 0); A.model.geo.add_line(p, A.model.geo.add_point(6, 5, 0)); A.model.geo.synchronize()))
            A.clear(); A.option("Mesh.Renumber", 0)
            square(n=3); G.set_recombine(2, 1); G.generate(2)
            G.set_visibility(G.get_elements(2, 1)[2][1], 1); G.split_quadrangles(1.0, 1)
            new = G.get_elements(2, 1)[2][1]
            @test length(new) == 8 && all(t -> child(t) == LOST, new)
            change()
            @test all(t -> child(t) == LOST, new)
            G.rebuild_element_cache(false)
            @test all(t -> child(t)[3:4] == (2, 1), new)
        end
    end
end

@testset "calls that make the catalogue" begin
    session(("General.AbortOnError", 0)) do
        p = [0.2, 0.2, 0]
        for (f, args) in ((G.get_element, (9001,)), (G.get_jacobian, (9001, p)), (G.get_local_coordinates_in_element, (9001, 3.2, 0.2, 0)),
                (G.get_element_qualities, ([9001], "minSICN")), (G.get_keys_for_element, (9001, "Lagrange", true)), (G.get_visibility, ([9001],)),
                (G.get_visibility, ([12345678],)), (G.set_visibility, ([12345678], 0)), (G.rebuild_element_cache, (true,)), (G.get_element, (12345678,)))
            two_surfaces(); f(args...); G.split_quadrangles(1.0, 49)
            @test (f, args, found()) == (f, args, NONE)
        end
        for (f, args) in ((Returns(nothing), ()), (G.get_element_qualities, (Int[], "minSICN")), (G.get_node, (2001,)), (G.set_node, (2001, [3.0, 0, 0], Float64[])),
                (G.get_nodes, ()), (G.get_nodes_by_element_type, (2, 50, false)), (G.get_elements, ()), (G.get_elements_by_type, (2, 50)),
                (G.get_jacobians, (2, p, 50)), (G.get_keys, (2, "Lagrange", 50, true)), (G.get_element_by_coordinates, (3.2, 0.2, 0, 2, false)),
                (G.get_elements_by_coordinates, (3.2, 0.2, 0, 2, false)), (G.rebuild_node_cache, (true,)), (G.get_node, (12345678,)))
            two_surfaces(); f(args...); G.split_quadrangles(1.0, 49)
            @test (f, args, found()) == (f, args, CHILDREN)
        end
    end
end

# ------------------------------------------------------------- unknown tags
function triangle()
    A.clear(); A.model.add_discrete_entity(2, 50)
    G.add_nodes(2, 50, [101, 103, 107], [0, 0, 0, 1, 0, 0, 0, 1, 0]); G.add_elements_by_type(50, 2, [9001], [101, 103, 107])
end
const UNKNOWN = 12345678
const EMPTY = (Float64[], Float64[], Float64[])

@testset "an unknown tag gives an empty answer or an exception" begin
    # Values between the integers are cut.
    for (option, kept) in ((0, 0), (0.5, 0), (1, 1), (1.5, 1), (2, 2), (2.5, 2))
        session(("General.AbortOnError", option), ("Mesh.Renumber", 0)) do
            triangle(); before = state()
            @test A.option("General.AbortOnError") == kept
            for (f, args, value, what) in ((G.get_node, (UNKNOWN,), (Float64[], Float64[], -1, -1), "node"), (G.get_element, (UNKNOWN,), LOST, "element"),
                    (G.get_local_coordinates_in_element, (UNKNOWN, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0), "element"), (G.get_jacobian, (UNKNOWN, zeros(3)), EMPTY, "element"),
                    (G.get_keys_for_element, (UNKNOWN, "Lagrange", true), (Int32[], UInt64[], Float64[]), "element"),
                    (G.get_element_qualities, ([UNKNOWN], "minSICN"), [0.0], "element"), (G.set_node, (UNKNOWN, zeros(3), Float64[]), nothing, "node")), _ in 1:2
                G.generate(0)
                @test last_error() == ""
                if kept == 2
                    @test_throws ErrorException("Unknown $what $UNKNOWN") f(args...)
                else
                    @test wrong([(f, args, value)]) == []
                end
                @test last_error() == "Unknown $what $UNKNOWN"
            end
            @test state() == before
            # The order is not raised while an error is counted, unless errors do not matter.
            G.set_order(2)
            @test (G.get_max_node_tag(), only(keys(types()))) == (kept == 0 ? (110, 9) : (107, 2))
            G.generate(0); G.set_order(2)
            @test types() == Dict(9 => 1) && G.get_max_node_tag() == 110 && G.get_max_element_tag() == 9002
            # The numbers of the nodes and elements are made dense all the same.
            triangle(); (try G.get_node(UNKNOWN) catch end); A.option("Mesh.Renumber", 1); G.set_order(2)
            @test (sort(nodes()), elements(), types()) == (kept == 0 ? (1:6, [1], Dict(9 => 1)) : (1:3, [1], Dict(2 => 1)))
        end
    end
end

@testset "how an error is kept" begin
    session(("General.AbortOnError", 0)) do
        # Gmsh prints the tag of a node as a 32 bit integer and that of an element in full.
        triangle()
        for (tag, printed) in ((2^31, -2147483648), (1099511627789, 13), (typemax(UInt64), -1))
            G.get_node(tag); @test last_error() == "Unknown node $printed"
            G.get_element(tag); @test last_error() == "Unknown element $tag"
        end
        # It outlives the session and ends with the next mesh.
        A.finalize(); A.initialize()
        @test last_error() == "Unknown element $(typemax(UInt64))"
        G.generate(0); @test last_error() == ""
        A.logger.start(); A.logger.start()
        lines = A.logger.get()
        @test count(==("Warning: Logger already started - ignoring"), lines) == 1
        n = length(lines); push!(lines, "mine"); @test length(A.logger.get()) == n
        A.logger.stop()
    end
end

# ------------------------------------------------------------- large tags, values
@testset "tags above the signed integers" begin
    session(("General.AbortOnError", 0)) do
        mktempdir() do dir
            for tag in (UInt64(2)^63, typemax(UInt64) - 1)
                path = joinpath(dir, "large.msh")
                write(path, "\$MeshFormat\n4.1 0 8\n\$EndMeshFormat\n\$Entities\n0 0 1 0\n50 0 0 0 1 1 0 0 0\n\$EndEntities\n" *
                    "\$Nodes\n1 3 1 3\n2 50 0 3\n1\n2\n3\n0 0 0\n1 0 0\n0 1 0\n\$EndNodes\n\$Elements\n1 1 $tag $tag\n2 50 2 1\n$tag 1 2 3\n\$EndElements\n")
                A.clear(); A.open(path)
                @test G.get_elements_by_type(2) == ([tag], [1, 2, 3]) && G.get_max_element_tag() == tag
                @test child(tag) == (2, [1, 2, 3], 2, 50)
                @test G.get_element_qualities([tag, tag + 1], "volume") == [0.5, 0] && G.get_element_qualities([tag], "minDetJac") == [1]
                @test G.get_element_qualities([tag - 2^32], "volume") == [0]
            end
        end
    end
end

# Exact values of Gmsh, which adds the products in the order of the nodes.
@testset "mapped points of a triangle" begin
    uvw = [0.2, 0.2, 0, 0.1, 0.3, 0, 0.5, 0.25, 0, 0, 0, 0, 1, 0, 0, 0.9, -0.2, 0]
    session() do
        for (corners, jacobian, determinant, points) in (
                ([3, 0, 0, 4, 0, 0, 3, 1, 0], [1, 0, 0, 0, 1, 0, 0, 0, 1], 1, [3.2000000000000006, 0.2, 0, 3.1, 0.3, 0, 3.5, 0.25, 0, 3, 0, 0, 4, 0, 0, 3.9, -0.2, 0]),
                ([10, 3, -2, 10, 5, -2, 7, 3, -2], [0, 2, 0, -3, 0, 0, 0, 0, 1], 6, [9.4, 3.4000000000000004, -2, 9.100000000000001, 3.2, -2, 9.25, 4, -2, 10, 3, -2, 10, 5, -2, 10.6, 4.800000000000001, -2]),
                ([1e16, 0, 0, 1.0000000000000004e16, 0, 0, 1e16, 4, 0], [4, 0, 0, 0, 4, 0, 0, 0, 1], 16,
                 [1.0000000000000002e16, 0.8, 0, 1.0000000000000002e16, 1.2, 0, 1.0000000000000002e16, 1, 0, 1e16, 0, 0, 1.0000000000000004e16, 0, 0, 1.0000000000000004e16, -0.8, 0]),
                ([-3, -5, 0, -1, -5, 0, -3, -2, 0], [2, 0, 0, 0, 3, 0, 0, 0, 1], 6, [-2.6000000000000005, -4.4, 0, -2.8000000000000003, -4.1000000000000005, 0, -2, -4.25, 0, -3, -5, 0, -1, -5, 0, -1.1999999999999997, -5.6, 0]),
                ([3, 0, 0, 4, 1, 0, 2, 1, 0], [1, 1, 0, -1, 1, 0, 0, 0, 1], 2, [3.0000000000000004, 0.4, 0, 2.8000000000000003, 0.4, 0, 3.25, 0.75, 0, 3, 0, 0, 4, 1, 0, 4.1, 0.7, 0]))
            A.clear(); A.model.add_discrete_entity(2, 50)
            G.add_nodes(2, 50, 1:3, corners); G.add_elements_by_type(50, 2, [9001], 1:3)
            one = G.get_jacobian(9001, uvw)
            @test one == G.get_jacobians(2, uvw, 50) == (repeat(Float64.(jacobian), 6), fill(Float64(determinant), 6), points)
        end
        @test G.get_basis_functions(2, uvw[1:9], "Lagrange") == (1, [0.6000000000000001, 0.2, 0.2, 0.6000000000000001, 0.1, 0.3, 0.25, 0.5, 0.25], 1)
    end
end

# Points or lines with tags from 2^63 on, in the old format.
function import_large(path, n, points)
    base = UInt64(2)^63; nodes = base .+ (1:n); cells = points ? n : n ÷ 2
    row(k) = points ? "$(base + k) 15 2 0 $k $(base + k)" : "$(base + k) 1 2 0 7 $(base + 2k - 1) $(base + 2k)"
    write(path, "\$MeshFormat\n2.2 0 8\n\$EndMeshFormat\n\$Nodes\n$n\n", join(("$(base + k) $k 0 0" for k in 1:n), "\n"),
        "\n\$EndNodes\n\$Elements\n$cells\n", join(row.(1:cells), "\n"), "\n\$EndElements\n")
    A.clear(); A.merge(path)
    return nodes, base .+ (1:cells)
end

again(path) = (A.clear(); A.merge(path))
@testset "a file with many large tags" begin
    session() do
        mktempdir() do dir
            path = joinpath(dir, "large.msh")
            for points in (true, false)
                bytes = map((128, 256, 512)) do n
                    tags, cells = import_large(path, n, points)
                    @test nodes() == tags && G.get_elements() == ([points ? 15 : 1], [cells], [tags])
                    @test (G.get_max_node_tag(), G.get_max_element_tag()) == (last(tags), last(cells))
                    @test child(cells[end]) == (points ? (15, tags[end:end], 0, n) : (1, tags[end-1:end], 1, 7))
                    rebuilt = bytes_of(G.rebuild_element_cache, false)
                    A.clear(); [rebuilt, bytes_of(again, path)]
                end
                @test all(bytes[2] .<= 3.1bytes[1] .+ 262144) && all(bytes[3] .<= 3.1bytes[2] .+ 262144)
            end
        end
    end
    entity = Tessella.Elements.MixedEntity(1, 7, (0.0, 0, 0, 1, 0, 0))
    data(tag) = Tessella.Elements.MixedEntityData(Dict((1, 7) => entity); node_entities=[(1, 7)], node_parametric=[nothing], external_node_tags=[tag])
    @test accepted(ArgumentError, [(data, (tag,)) for tag in (true, -1, big(2)^64, 1.0)]; kept=() -> 0) == []
end

# The first order mesh in a file of higher order: the corners of every element.
@testset "corners of elements of higher order" begin
    for (type, part, width) in ((8, :segs, 2), (9, :tris, 3), (11, :tets, 4))
        p = Tessella.lagrange_nodes(type); n = size(p, 2)
        mesh = MixedMesh([p p .+ [3, 0, 0]], [ElementBlock(type, cells(n, 1:2n...))])
        @test getproperty(Tessella.GeoExec._geo_mixed_simplex_mesh(mesh, "test"), part) == [1:width n+1:n+width]
    end
    for type in (84, 85, 87)     # elements of order 0
        mesh = Tessella.GeoExec._geo_mixed_simplex_mesh(MixedMesh(zeros(3, 1), [ElementBlock(type, cells(1, 1))]), "test")
        @test isempty(mesh.segs) && isempty(mesh.tris) && isempty(mesh.tets)
    end
end

end
