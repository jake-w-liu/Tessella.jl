# Queries of nodes, elements, qualities, Jacobians and points of the current mesh,
# with and without entities. Values of generated meshes are Gmsh 4.15.2's.
module MeshQueryTests
using Test, Tessella
include("api_mesh_common.jl")

const N = UInt64
const AFFINE = [1.0 0 0 2; 0 1 0 3; 0 0 1 4; 0 0 0 1]
fill_arrays(x) = x isa AbstractArray{<:Number} ? fill!(x, 99) : x isa Union{Tuple,AbstractArray} ? foreach(fill_arrays, x) : nothing
# The parts of a query for tasks 0:n-1 one after the other.
parts(x) = x isa Tuple ? x : (x,)
joined(f, args, n) = reduce((a, b) -> vcat.(a, b), [parts(f(args..., t, n)) for t in 0:n-1])

const LISTS = Any[(G.get_nodes, (), NO_NODES), (G.get_elements, (), NO_ELEMENTS), (G.get_element_types, (), Int32[]),
    (G.get_elements_by_type, (4,), (N[], N[])), (G.get_nodes_by_element_type, (4,), NO_NODES),
    (G.get_barycenters, (4, -1, false, false), Float64[]), (G.get_element_edge_nodes, (4,), N[]),
    (G.get_element_face_nodes, (4, 3), N[])]
const POINTS = Any[(G.get_element_by_coordinates, (0, 0, 0)), (G.get_elements_by_coordinates, (0, 0, 0))]

@testset "without a mesh" begin
    A.finalize()
    tags = Any[(G.get_node, (1,)), (G.get_max_node_tag, ()), (G.get_max_element_tag, ()), (G.get_element_qualities, ([1],)),
        (G.get_jacobians, (4, [0, 0, 0])), (G.get_jacobian, (1, [0, 0, 0])), (G.get_local_coordinates_in_element, (1, 0, 0, 0))]
    @test accepted(ArgumentError, [LISTS; POINTS; tags]; kept=Returns(0)) == []
    function empty_mesh()
        @test wrong(LISTS) == [] && accepted(ArgumentError, POINTS) == []
        @test accepted(ErrorException("Unknown element 1"), tags[7:7]) == []
    end
    session() do
        empty_mesh()
        @test (G.get_max_node_tag(), G.get_max_element_tag()) == (0, 0)
        @test accepted(ErrorException, tags[1:1]) == [] && accepted(ArgumentError, tags[4:5]) == []
        @test accepted(ErrorException("Unknown element 1"), tags[6:6]) == []
        install(tetrahedron()); G.clear()
        empty_mesh()
        @test accepted(ArgumentError, tags[4:5]) == [] && accepted(ErrorException("Unknown element 1"), tags[6:6]) == []
        @test (G.get_max_node_tag(), G.get_max_element_tag()) == (4, 3)     # tags in use are not given out again
        install(Tessella.Mesh(zeros(3, 0)))
        empty_mesh()
        @test (G.get_max_node_tag(), G.get_max_element_tag()) == (4, 3)
    end
end

@testset "a mesh without entities" begin
    session() do
        install(tetrahedron())
        X = Float64[0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1]
        four = (N[1, 2, 3, 4], X, Float64[])
        element = Dict(0 => NO_ELEMENTS, 1 => (Int32[1], [N[1]], [N[1, 2]]), 2 => (Int32[2], [N[2]], [N[1, 2, 3]]),
            3 => (Int32[4], [N[3]], [N[1, 2, 3, 4]]))
        table = Any[
            (G.get_nodes, (), four), (G.get_nodes, (-1, -2, true, false), four), (G.get_nodes, (-1, 1), four),
            (G.get_elements, (), (Int32[1, 2, 4], [N[1], N[2], N[3]], [N[1, 2], N[1, 2, 3], N[1, 2, 3, 4]])),
            (G.get_elements, (0, -1), element[0]), (G.get_elements, (1, -2), element[1]),
            (G.get_elements, (2, -1), element[2]), (G.get_elements, (3, -1), element[3]),
            (G.get_element_types, (), Int32[1, 2, 4]), (G.get_element_types, (0,), Int32[]),
            (G.get_element_types, (1,), Int32[1]), (G.get_element_types, (2,), Int32[2]), (G.get_element_types, (3,), Int32[4]),
            (G.get_elements_by_type, (1,), (N[1], N[1, 2])), (G.get_elements_by_type, (2,), (N[2], N[1, 2, 3])),
            (G.get_elements_by_type, (4,), (N[3], N[1, 2, 3, 4])), (G.get_elements_by_type, (3,), (N[], N[])),
            (G.get_elements_by_type, (15,), (N[], N[])),
            (G.get_nodes_by_element_type, (1,), (N[1, 2], X[1:6], Float64[])),
            (G.get_nodes_by_element_type, (2,), (N[1, 2, 3], X[1:9], Float64[])),
            (G.get_nodes_by_element_type, (4,), four), (G.get_nodes_by_element_type, (4, -2, false), four),
            (G.get_nodes_by_element_type, (3,), NO_NODES),
            (G.get_barycenters, (1, -1, false, false), [0.5, 0, 0]), (G.get_barycenters, (2, -1, false, true), [1 / 3, 1 / 3, 0]),
            (G.get_barycenters, (4, -1, false, false), [0.25, 0.25, 0.25]), (G.get_barycenters, (1, -1, true, true), [1.0, 0, 0]),
            (G.get_barycenters, (2, -1, true, false), [1.0, 1, 0]), (G.get_barycenters, (4, -1, true, true), [1.0, 1, 1]),
            (G.get_barycenters, (3, -1, false, false), Float64[]),
            (G.get_element_edge_nodes, (1,), N[1, 2]), (G.get_element_edge_nodes, (2, -2, true), N[1, 2, 2, 3, 3, 1]),
            (G.get_element_edge_nodes, (4,), N[1, 2, 2, 3, 3, 1, 4, 1, 4, 3, 4, 2]), (G.get_element_edge_nodes, (3,), N[]),
            (G.get_element_face_nodes, (2, 3), N[1, 2, 3]), (G.get_element_face_nodes, (1, 3), N[]),
            (G.get_element_face_nodes, (4, 3, -2, true), N[1, 3, 2, 1, 2, 4, 1, 4, 3, 4, 2, 3]),
            (G.get_element_face_nodes, (4, 4), N[]), (G.get_max_node_tag, (), N(4)), (G.get_max_element_tag, (), N(3)),
            # strict: only elements that hold the point, the highest dimension first
            (G.get_elements_by_coordinates, (0.25, 0.0, 0.0, -1, true), N[3, 2, 1]),
            (G.get_elements_by_coordinates, (0.2, 0.3, 0.0, -1, true), N[3, 2]),
            (G.get_elements_by_coordinates, (0.1, 0.2, 0.3, -1, true), N[3]),
            (G.get_elements_by_coordinates, (-5.0e-6, 0.2, 0.2, 3, false), N[3]),
            (G.get_element_by_coordinates, (0.25, 0.0, 0.0, -1, true), (N(3), Int32(4), N[1, 2, 3, 4], 0.25, 0.0, 0.0)),
            (G.get_element_by_coordinates, (0.25, 0.0, 0.0, 2, true), (N(2), Int32(2), N[1, 2, 3], 0.25, 0.0, 0.0)),
            (G.get_element_by_coordinates, (0.25, 0.0, 0.0, 1, true), (N(1), Int32(1), N[1, 2], -0.5, 0.0, 0.0)),
            # Off a line, Gmsh's Newton steps go along the frame it completes the line to.
            (G.get_local_coordinates_in_element, (1, 0.25, 2.0, 3.0), (-0.5, -38.0, -57.0)),
            (G.get_local_coordinates_in_element, (1, 0.25, 0.0, 0.0), (-0.5, 0.0, 0.0)),
            (G.get_local_coordinates_in_element, (2, 0.2, 0.3, 5.0), (0.2, 0.3, 0.0)),
            (G.get_local_coordinates_in_element, (3, -0.25, 0.5, 1.25), (-0.25, 0.5, 1.25))]
        @test wrong(table) == []
        for (f, args, _) in table          # what a caller does with an answer does not reach the mesh
            fill_arrays(f(args...))
        end
        @test wrong(table) == []
        @test accepted(Exception, Any[(G.get_node, (1,))]) == []       # a node of no entity
        @test accepted(ArgumentError, Any[
            [(G.get_nodes, a) for a in ((false,), (-1, false), (-2,), (4,), (3, -1), (-1, -1, 1.5), (-1, -1, false, missing), (big(typemax(Int)) + 1,))];
            [(G.get_elements, a) for a in ((false,), (-2,), (4,), (3, 1))]; (G.get_element_types, (3, 1));
            [(G.get_elements_by_type, a) for a in ((true,), (34,), (999,), (4, 1), (4, -1, -1, 1), (4, -1, 0, 0), (4, -1, 0, -1), (4, -1, 1, 0), (4, -1, true, 1), (4, -1, 0, false))];
            [(G.get_nodes_by_element_type, a) for a in ((true,), (34,), (999,), (4, 1), (4, -1, 1.5))];
            [(G.get_barycenters, a) for a in ((4, 1, false, false), (4, -1, 1.5, false), (4, -1, false, 1.5), (4, -1, false, false, -1, 1), (4, -1, false, false, 0, 0))];
            [(G.get_element_edge_nodes, a) for a in ((4, 1), (4, -1, 1.5), (4, -1, false, -1, 1), (4, -1, false, 0, 0))];
            [(G.get_element_face_nodes, a) for a in ((4, true), (4, 2), (4, 5), (4, 3, 1), (4, 3, -1, 1.5), (4, 3, -1, false, -1, 1), (4, 3, -1, false, 0, 0))];
            [(G.get_element_by_coordinates, a) for a in ((NaN, 0, 0), (0, Inf, 0), (false, 0, 0), (0, 0, 0, false), (0, 0, 0, 4), (0, 0, 0, -1, missing))];
            [(G.get_elements_by_coordinates, a) for a in ((0, 0, 0, big(typemax(Int)) + 1), (-5.0e-6, 0.2, 0.2, 3, true), (-1.1, 0.1, 0.1, 3, false), (0.25, 0.0, 0.0, 0, true))];
            [(G.get_local_coordinates_in_element, a) for a in ((true, 0, 0, 0), (1, missing, 0, 0))]]) == []
        for t in (0, 4)
            @test accepted(ErrorException("Unknown element $t"), Any[(G.get_local_coordinates_in_element, (t, 0, 0, 0))]) == []
        end
        # Points are found where a changed mesh now is.
        moved = G.affine_transform(AFFINE)
        @test reshape(G.get_nodes()[2], 3, :) == moved.coords == reshape(X, 3, :) .+ [2, 3, 4]
        @test accepted(ArgumentError, Any[(G.get_elements_by_coordinates, (0.25, 0.0, 0.0, -1, true))]) == []
        @test G.get_elements_by_coordinates(2.25, 3.0, 4.0, -1, true) == [3, 2, 1]
        G.refine()
        types, tags, ends = G.get_elements()
        @test types == [1, 2, 4] && tags == [1:2, 3:6, 7:14] && length.(ends) == [4, 12, 32] && nodes() == 1:10
        @test Set(eachcol(reshape(G.get_nodes()[2], 3, :))) == Set((p + q) / 2 for p in eachcol(moved.coords) for q in eachcol(moved.coords))
        for (dim, size) in ((1, 1), (2, 1 / 2), (3, 1 / 6))
            @test measure(dim) ≈ size atol = 1e-15
        end
        @test Set(G.get_elements_by_coordinates(2.25, 3.0, 4.0, -1, true)) ⊆ Set(1:14)
        A.model.add_point(9, 9, 9; tag=1)       # new geometry removes the mesh
        @test G.get_nodes() == NO_NODES
        install(tetrahedron())                  # entities of the CAD do not own its nodes
        @test wrong(Any[(G.get_nodes, a, four) for a in ((), (-1, -2, true, false), (-1, 1, true, true))]) == []
        # The precise barycenter does not overflow, the fast sum does.
        far = floatmax(Float64)
        install(Tessella.Mesh([far far; 0 0; 0 0]; segs=cells(2, 1, 2)))
        @test G.get_barycenters(1, -1, false, false) == [far, 0, 0]
        @test accepted(ArgumentError, Any[(G.get_barycenters, (1, -1, true, false))]) == []
        # Gmsh finds a line of no length too.
        install(Tessella.Mesh(zeros(3, 2); segs=cells(2, 1, 2)))
        @test G.get_element_by_coordinates(0, 0, 0) == (1, 1, [1, 2], 0, 0, 0)
        @test G.get_local_coordinates_in_element(1, 0, 0, 0) == (0, 0, 0)
    end
end

@testset "qualities and Jacobians" begin
    session() do
        # the tetrahedron 0, 2e1, 3e2, 4e3 and one that is turned over
        install(Tessella.Mesh(Float64[0 2 0 0 1 0 0 0; 0 0 3 0 0 0 1 0; 0 0 0 4 0 1 0 4];
            segs=cells(2, 1, 2), tris=cells(3, 1, 2, 3), tets=cells(4, 1:8...)))
        quality(a...) = G.get_element_qualities(a...)
        @test quality([3, 2, 3], "volume") == [4, 3, 4] && quality([1], "innerRadius") == [1] && quality(N[], "minIsotropy") == []
        @test [quality([2], "minSICN"); quality([3])] ≈ [0.7994080650317894, 0.6988644589181429] atol = 16eps() rtol = 0
        request = [3, 2, 3, 1]
        @test [quality(request, "volume", t...) for t in ((0, 2), (1, 2), (1, 3), (2, 2), (4, 3))] == [[4, 3], [4, 2], [3], [], []]
        @test quality((N(3), N(2), N(1)), "volume", 1, 2) == [3, 2] && quality(N[], "minIsotropy", 1, 2) == []
        # only the elements of the task are looked up, as in Gmsh
        @test quality([99, 3], "volume", 1, 2) == [4]
        @test accepted(ErrorException("Unknown element 99"), Any[(quality, ([99, 3], "volume", 0, 2)), (quality, ([99, 3], "volume"))]) == []

        J, K = [2.0, 0, 0, 0, 3, 0, 0, 0, 4], [-1.0, 0, 1, -1, 1, 0, -1, 0, 4]      # one row for each direction
        o, p = [0, 0, 0], [0.2, 0.3, 0.1]
        jacobians, determinants, points = G.get_jacobians(4, [o; p])
        @test jacobians == [J; J; K; K] && determinants == [24, 24, -3, -3]
        @test points ≈ [0, 0, 0, 0.4, 0.9, 0.4, 1, 0, 0, 0.4, 0.3, 0.6] atol = 4eps()
        for (tag, j, d, x) in ((3, J, 24, [0.4, 0.9, 0.4]), (4, K, -3, [0.4, 0.3, 0.6]))
            one = G.get_jacobian(tag, p)
            @test one[1:2] == (j, [d])
            @test one[3] ≈ x atol = 4eps()
        end
        @test wrong(Any[(G.get_jacobians, (4, []), (Float64[], Float64[], Float64[])),
            (G.get_jacobians, (4, o, -1, 0, 2), (J, [24.0], [0.0, 0, 0])), (G.get_jacobians, (4, o, -1, 1, 2), (K, [-3.0], [1.0, 0, 0])),
            (G.get_jacobians, (4, o, -1, 2, 2), (Float64[], Float64[], Float64[])),
            (G.get_jacobians, (3, o, -1, 1, 2), (Float64[], Float64[], Float64[]))]) == []
        for n in 1:5
            @test joined(quality, (request, "volume"), n) == (quality(request, "volume"),)
            @test joined(G.get_jacobians, (4, [o; p], -1), n) == G.get_jacobians(4, [o; p])
        end
        fill_arrays(G.get_jacobians(4, o)); fill_arrays(quality([3], "volume"))
        @test G.get_jacobian(3, o) == (J, [24], [0, 0, 0]) && quality([3], "volume") == [4]
        @test accepted(ArgumentError, Any[
            [(quality, a) for a in ((1,), ([true],), ([1.5],), ([2, 1], "minIsotropy"), ([2], "unknown"), ([2], "volume", true, 1), ([2], "volume", 0, true), ([2], "volume", -1, 1), ([2], "volume", 0, 0))];
            [(G.get_jacobians, a) for a in ((true, o), (999, o), (4, [0, 0]), (4, [NaN, 0, 0]), (4, Any[true, 0, 0]), (4, o, 0), (4, [0, 0], -1, 1, 2), (4, o, -1, -1, 1), (4, o, -1, 0, 0), (4, o, -1, true, 1))];
            [(G.get_jacobian, a) for a in ((true, o), (1, [Inf, 0, 0]))]]) == []
        for t in (0, 5)
            @test accepted(ErrorException("Unknown element $t"), Any[(quality, ([t],)), (G.get_jacobian, (t, o))]) == []
        end
        install(tetrahedron(2, 3, 4))
        G.affine_transform([1.0 0 0 10; 0 1 0 20; 0 0 1 30; 0 0 0 1])
        @test quality([3, 2, 1], "volume") == [4, 3, 2] && G.get_jacobian(3, p) == (J, [24], [10.4, 20.9, 30.4])
    end
end

@testset "contiguous parts for tasks" begin
    session() do
        # five lines 1:5 along x and four triangles 6:9 on the first two
        install(Tessella.Mesh([0.0 1 2 3 4 5 0 1 2; 0 0 0 0 0 0 1 1 1; zeros(1, 9)];
            segs=Int32[(1:5)'; (2:6)'], tris=cells(3, 1, 2, 7, 2, 8, 7, 2, 3, 8, 3, 9, 8)))
        # Part t of n takes elements t*m÷n+1 to (t+1)*m÷n, not every n-th one.
        @test wrong(Any[
            [(G.get_elements_by_type, (1, -1, t, n), (N.(r), N[v for i in r for v in (i, i + 1)])) for (t, n, r) in ((0, 2, 1:2), (1, 2, 3:5), (0, 3, 1:1),
                (1, 3, 2:3), (2, 3, 4:5), (typemax(Int) - 1, typemax(Int), 5:5), (2, 2, 1:0), (3, 3, 1:0), (5, 5, 1:0), (0, 7, 1:0), (7, 3, 1:0))];
            (G.get_elements_by_type, (3, -1, 1, 2), (N[], N[])); (G.get_elements_by_type, (2, -1, 2, 3), (N[8, 9], N[2, 3, 8, 3, 9, 8]));
            (G.get_barycenters, (1, -1, false, false, 1, 2), [2.5, 0, 0, 3.5, 0, 0, 4.5, 0, 0]);
            (G.get_barycenters, (1, -1, true, false, 2, 3), [7.0, 0, 0, 9, 0, 0]);
            (G.get_barycenters, (2, -1, false, false, 1, 3), [2 / 3, 2 / 3, 0]); (G.get_barycenters, (1, -1, false, false, 2, 2), Float64[]);
            (G.get_element_edge_nodes, (1, -1, false, 1, 3), N[2, 3, 3, 4]); (G.get_element_edge_nodes, (1, -1, false, 2, 2), N[]);
            (G.get_element_edge_nodes, (2, -1, false, 2, 3), N[2, 3, 3, 8, 8, 2, 3, 9, 9, 8, 8, 3]);
            (G.get_element_face_nodes, (1, 3, -1, false, 1, 2), N[]); (G.get_element_face_nodes, (2, 3, -1, false, 0, 3), N[1, 2, 7]);
            (G.get_element_face_nodes, (2, 3, -1, false, 2, 3), N[2, 3, 8, 3, 9, 8]); (G.get_element_face_nodes, (2, 3, -1, false, 7, 3), N[])]) == []
        for (f, args) in Any[(G.get_elements_by_type, (1, -1)), (G.get_elements_by_type, (2, -1)), (G.get_barycenters, (1, -1, false, false)),
                (G.get_element_edge_nodes, (1, -1, false)), (G.get_element_face_nodes, (2, 3, -1, false))]
            @test all(joined(f, args, n) == parts(f(args...)) for n in (1, 2, 3, 5, 6))
        end
    end
end

@testset "memory follows the size of the answer" begin
    session() do
        install(chain(5_000))
        few = [bytes_of(G.get_element_types), bytes_of(G.get_element_by_coordinates, 0.5, 0.0, 0.0, 1, true)]
        many = [bytes_of(G.get_elements), bytes_of(G.get_nodes_by_element_type, 1)]
        install(chain(10_000))
        @test all([bytes_of(G.get_element_types), bytes_of(G.get_element_by_coordinates, 0.5, 0.0, 0.0, 1, true)] .<= few .+ [1024, 4096])
        @test all([bytes_of(G.get_elements), bytes_of(G.get_nodes_by_element_type, 1)] .<= 2.2 .* many .+ 65_536)
        # A task does not compute the whole answer first.
        for (f, args) in Any[(G.get_elements_by_type, (1, -1)), (G.get_barycenters, (1, -1, false, false)),
                (G.get_element_edge_nodes, (1, -1, false)), (G.get_element_qualities, (N.(1:10_000), "volume"))]
            @test 0 < 4 * bytes_of(f, args..., 1, 2) <= 3 * bytes_of(f, args..., 0, 1)
        end
    end
end

@testset "the mesh of one entity" begin
    session() do
        square(n=3); G.generate(2)
        @test (nodes(), sort(elements())) == (1:9, 1:20)
        # The nodes of an entity, then those of its boundary; parameters are the
        # entity's own also on its boundary, those of this plane y and x.
        xy = [0 0; 1 0; 1 1; 0 1; 0.5 0; 1 0.5; 0.5 1; 0 0.5; 0.5 0.5]
        closed = [9, 5, 6, 7, 8, 1, 2, 3, 4]
        for (dim, tag, own, all, uv) in Any[[(0, t, [t], [t], Float64[]) for t in 1:4];
                [(1, t, [t + 4], [t + 4, t, mod1(t + 1, 4)], [0.5, 0, 1]) for t in 1:4]; (2, 1, [9], closed, vec(xy[closed, [2, 1]]'))]
            @test G.get_nodes(dim, tag)[1] == own && isempty(G.get_nodes(dim, tag, true, false)[3])
            tags, xyz, parameters = G.get_nodes(dim, tag, true, true)
            @test tags == all
            @test reshape(xyz, 3, :)' ≈ [xy[all, :] zeros(length(all))] atol = 2e-11
            @test parameters ≈ uv atol = 2e-11
            @test isempty(uv) || isapprox(A.model.get_value(dim, tag, parameters), xyz; atol=2e-11)
        end
        @test [G.get_nodes(d, -1, true)[1] for d in 0:2] == [1:4, [5, 1, 2, 6, 2, 3, 7, 3, 4, 8, 4, 1], closed]
        @test G.get_nodes(-1, -1, true)[1] == [1:4; 5; 1; 2; 6; 2; 3; 7; 3; 4; 8; 4; 1; closed] && isempty(G.get_nodes(-1, -1, false, true)[3])
        owner = [[(0, t) for t in 1:4]; [(1, t) for t in 1:4]; (2, 1)]
        for n in 1:9
            p, uv, dim, tag = G.get_node(n)
            @test (dim, tag) == owner[n] && length(uv) == dim && (dim == 0 || A.model.get_value(dim, tag, uv) == p)
        end
        # Points and Curves carry elements 1:4 and 5:12.
        triangles = [1, 5, 8, 8, 5, 9, 8, 9, 4, 4, 9, 7, 5, 2, 9, 9, 2, 6, 9, 6, 7, 7, 6, 3]
        three = collect(Iterators.partition(triangles, 3))
        @test [G.get_element(e) for e in (1, 6, 13, 20)] == [(15, [1], 0, 1), (1, [5, 2], 1, 1), (2, [1, 5, 8], 2, 1), (2, [7, 6, 3], 2, 1)]
        @test [G.get_elements(d, 1) for d in 0:2] == [([15], [[1]], [[1]]), ([1], [[5, 6]], [[1, 5, 5, 2]]), ([2], [13:20], [triangles])]
        @test G.get_elements(2, -1) == G.get_elements(2, 1) && [G.get_element_types(d, 1) for d in 0:2] == [[15], [1], [2]]
        @test G.get_elements_by_type(2, 1) == (13:20, triangles)
        @test [G.get_elements_by_type(2, 1, t, 3)[1] for t in 0:3] == [13:14, 15:17, 18:20, []]
        tags, _, uv = G.get_nodes_by_element_type(2, 1, true)
        @test tags == triangles && length(uv) == 24        # each node's on its own entity: none for a Point
        @test uv ≈ fill(0.5, 24) atol = 2e-11
        @test G.get_barycenters(2, 1, false, false) ≈ [c for t in three for c in ((sum(xy[t, :]; dims=1) ./ 3)..., 0)] atol = 2e-11
        @test G.get_element_edge_nodes(2, 1) == [n for (a, b, c) in three for n in (a, b, b, c, c, a)] && G.get_element_face_nodes(2, 3, 1) == triangles
        jacobians, determinants, _ = G.get_jacobians(2, [0.25, 0.25, 0.0], 1)
        @test length(jacobians) == 72
        @test determinants ≈ fill(0.25, 8) atol = 2e-11
        @test G.get_basis_functions_orientation(2, "Lagrange", 1) == zeros(8) && G.get_keys(2, "Lagrange", 1)[2] == triangles
        @test accepted(ArgumentError, Any[(G.get_nodes, (2, 77)), (G.get_nodes, (1, 77)), (G.get_nodes, (3, 1)), (G.get_nodes, (2, 3)), (G.get_elements, (2, 77)),
            (G.get_element_types, (2, 77)), (G.get_elements_by_type, (2, 77)), (G.get_elements_by_type, (2, 3)), (G.get_nodes_by_element_type, (2, 77)),
            (G.get_barycenters, (2, 77, false, false)), (G.get_element_edge_nodes, (2, 77)), (G.get_element_face_nodes, (2, 3, 77)),
            (G.get_jacobians, (2, [0.25, 0.25, 0.0], 77)), (G.get_basis_functions_orientation, (2, "Lagrange", 77)), (G.get_keys, (2, "Lagrange", 77)),
            (G.get_element, (1.5,)), (G.get_node, (1.5,)), (G.get_node, (true,))]) == []
        for (f, name, beyond) in ((G.get_element, "element", 21), (G.get_node, "node", 10)), t in (0, beyond)
            @test accepted(ErrorException("Unknown $name $t"), Any[(f, (t,))]) == []
        end
        # Entities keep their part of a changed mesh.
        G.refine()
        own = G.get_nodes(2, 1)[1]
        @test length(own) == 9 && length(G.get_elements(2, 1)[2][1]) == 32
        G.affine_transform([1.0 0 0 1.5; 0 1 0 0; 0 0 1 0; 0 0 0 1])
        @test G.get_nodes(2, 1)[1] == own && all(>(1.5), G.get_nodes(2, 1)[2][1:3:end])
        G.clear()
        @test G.get_nodes(2, 1) == NO_NODES
    end
end

# The values are those of Gmsh 4.15.2.
@testset "the box of a discrete entity is that of its elements" begin
    box(e...) = (b = A.model.get_bounding_box(e...); [b...])
    for generated in (false, true)
        session() do
            A.model.add_discrete_entity(1, 1); A.model.add_discrete_entity(2, 1, [1]); empty(e...) = accepted("mpty bounding box", Any[(box, e)]) == []
            G.add_nodes(1, 1, [1, 2], [0, 0, 0, 1, 0, 0]); @test empty(1, 1) && empty(2, 1) && box(-1, -1) == [0, 0, 0, 1, 0, 0]
            G.add_elements_by_type(1, 1, [1], [1, 2]); G.add_nodes(2, 1, [3], [0, 1, 0]); G.add_elements_by_type(1, 2, [2], [1, 2, 3])
            generated && G.generate(2)
            @test box(1, 1) == [0, 0, 0, 1, 0, 0] && box(2, 1) == box(-1, -1) == [0, 0, 0, 1, 1, 0]
            G.add_nodes(2, 1, [4], [3, 1, 0]); @test box(2, 1) == [0, 0, 0, 1, 1, 0] && box(-1, -1) == [0, 0, 0, 3, 1, 0]
            G.add_elements_by_type(1, 2, [5], [2, 4, 3]); @test box(2, 1) == [0, 0, 0, 3, 1, 0]
            G.add_nodes(1, 1, [7], [2, 0, 0]); G.add_elements_by_type(1, 1, [6], [2, 7]); @test box(1, 1) == [0, 0, 0, 2, 0, 0]
            G.set_node(4, [5, 1, 0], Float64[]); @test box(2, 1) == box(-1, -1) == [0, 0, 0, 5, 1, 0]
            A.model.add_discrete_entity(0, 9); @test box(0, 9) == zeros(6)
            G.add_nodes(0, 9, [20], [7, 7, 7]); @test box(0, 9) == fill(7, 6) && box(-1, -1) == [0, 0, 0, 7, 7, 7]
            A.model.add_discrete_entity(1, 5); G.add_nodes(1, 5, 21:23, [0, 0, 0, 1, 0, 0, .5, 9, 0]); G.add_elements_by_type(5, 8, [31], 21:23); @test box(1, 5) == [0, 0, 0, 1, 9, 0]
            G.remove_elements(2, 1, [5]); @test box(2, 1) == [0, 0, 0, 1, 1, 0]
            G.remove_elements(2, 1); @test empty(2, 1) && box(-1, -1) == [0, 0, 0, 7, 9, 7]
            G.affine_transform([2, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0]); @test box(1, 1) == [0, 0, 0, 4, 0, 0] && box(-1, -1) == [0, 0, 0, 14, 9, 7]
        end
    end
end

@testset "Physical groups, embedded entities and sizes" begin
    session() do
        square(size=1.0)
        A.model.add_point(0.5, 0.5, 0; tag=5, meshSize=0.7)
        A.model.embed(0, [5], 2, 1)
        A.model.add_physical_group(2, [1]; tag=10)
        A.model.add_physical_group(1, [3, 1]; tag=11)
        G.generate(2)
        X = Float64[0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0.5, 0.5, 0]
        none, pairs = (N[], Float64[]), Tuple{Int32,Int32}
        @test wrong(Any[(G.get_nodes_for_physical_group, (2, 10), (N.(1:5), X)), (G.get_nodes_for_physical_group, (1, 11), (N.(1:4), X[1:12])),
            (G.get_nodes_for_physical_group, (2, 99), none), (G.get_nodes_for_physical_group, (3, 10), none),
            (G.get_embedded, (2, 1), pairs[(0, 5)]), (G.get_embedded, (1, 1), pairs[]), (G.get_embedded, (0, 1), pairs[]),
            # no size for anything but a Point of the model
            (G.get_sizes, ([(0, 1), (0, 5), (1, 1), (2, 1), (9, 9), (0, big(typemax(Int32)) + 1)],), [1, 0.7, 0, 0, 0, 0]), (G.get_sizes, ([],), Float64[])]) == []
        @test accepted(ArgumentError, Any[[(G.get_nodes_for_physical_group, a) for a in ((-1, 10), (4, 10), (2, true), (2, 1.5))];
            [(G.get_embedded, a) for a in ((2, 99), (-1, 1), (2, 1.5))]; [(G.get_sizes, ([a],)) for a in ((0,), (0, true), (true, 1), (0, 1.5))]]) == []
        # remove_embedded leaves the mesh, as in Gmsh.
        A.model.add_point(0.25, 0.5, 0; tag=6); A.model.embed(0, [5, 6], 2, 1)
        G.generate(2)
        mesh = state()
        @test accepted(ArgumentError, Any[(G.remove_embedded, a) for a in (([(1, 1)],), ([(2, 99)],), ([(2, 1)], 3))]; kept=() -> G.get_embedded(2, 1)) == []
        G.remove_embedded([(2, 1)], 1)
        @test G.get_embedded(2, 1) == [(0, 5), (0, 6)]
        G.remove_embedded([(2, 1)], 0)
        @test isempty(G.get_embedded(2, 1)) && state() == mesh
        A.model.embed(0, [5, 6], 2, 1); G.remove_embedded([(2, 1)])
        @test isempty(G.get_embedded(2, 1))
    end
end
end
