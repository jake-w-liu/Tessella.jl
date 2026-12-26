# Integration points, basis functions, orientations and keys, and the numbered
# edges and faces that keys are built on.
module MeshFunctionSpaceTests
using Test, Tessella
using Tessella.MeshTypes: unique_edges, unique_faces
include("api_mesh_common.jl")

const N = UInt64
const I = Int32
const NONE = (N[], N[])
const PAIRS = Tuple{I,I}
topology() = (G.get_all_edges(), G.get_all_faces(3), G.get_all_faces(4), state())

@testset "integration points" begin
    A.finalize()                                    # needs no session
    for (type, rule, count, size, tol) in ((2, "Gauss2", 3, 1 / 2, 2e-15), (3, "Gauss2", 7, 4, 2e-14), (2, "Gauss20", 79, 1 / 2, 5e-13),
            (11, "CompositeGauss8", 216, 1 / 6, 2e-15), (14, "CompositeGauss8", 125, 4 / 3, 2e-14), (15, "Gauss99", 1, 1, 0))
        points, weights = G.get_integration_points(type, rule)
        @test (length(points), length(weights)) == (3count, count)
        @test sum(weights) ≈ size atol = tol rtol = 0
        before = copy(points); fill!(points, 99); fill!(weights, 99)
        @test G.get_integration_points(type, rule)[1] == before
    end
    @test accepted(ArgumentError, Any[(G.get_integration_points, (2, "Gauss255"))]; kept=Returns(0)) == []
    @test accepted(r"API.mesh.get_integration_points.*no integration rules"s, Any[(G.get_integration_points, (140, "Gauss2"))]; kept=Returns(0)) == []
end

@testset "basis functions" begin
    A.finalize()
    basis(a...) = G.get_basis_functions(a...)
    @test wrong(Any[(basis, (2, [0.2, 0.3, 0.1], "Lagrange"), (I(1), [0.5, 0.2, 0.3], I(1)));
        (basis, (14, [0, 0, 1], "Lagrange1"), (I(1), [0.0, 0, 0, 0, 1], I(1)));
        [(G.get_number_of_orientations, (t, s), I(n)) for (t, s, n) in ((4, "HcurlLegendre0", 24), (14, "Lagrange1", 1), (3, "H1Legendre1", 24),
            (5, "H1Legendre1", 40320), (6, "GradH1Legendre1", 720), (15, "H1Legendre1", 1))];
        [(G.get_number_of_keys, (t, s), I(n)) for (t, s, n) in ((4, "HcurlLegendre0", 6), (12, "GradLagrange1", 8), (20, "Lagrange", 9),
            (5, "H1Legendre1", 8), (6, "GradH1Legendre1", 6))]]) == []
    p = [0.1, 0.2, 0.0]
    bilinear = basis(3, p, "Lagrange")
    @test bilinear[[1, 3]] == (1, 1)
    @test bilinear[2] ≈ [0.18, 0.22, 0.33, 0.27] atol = eps() rtol = 0
    @test basis(3, p, "H1Legendre1", I[0]) == (1, bilinear[2], 24)
    @test basis(3, p, "GradH1Legendre1", I[0])[2] == basis(3, p, "GradLagrange1", I[0])[2]
    quadratic = basis(10, p, "Lagrange")
    @test quadratic[[1, 3]] == (1, 1) && length(quadratic[2]) == 9 && basis(3, p, "Lagrange2") == quadratic
    @test sum(quadratic[2]) ≈ 1 atol = 8eps() rtol = 0
    @test basis(12, [0.1, 0.2, 0.3], "GradLagrange1")[[1, 3]] == (3, 1)
    curl = basis(4, [0.2, 0.3, 0.1], "HcurlLegendre0", I[20])
    @test curl[[1, 3]] == (3, 24) && length(curl[2]) == 18
    before = copy(curl[2]); fill!(curl[2], 99)
    @test basis(4, [0.2, 0.3, 0.1], "HcurlLegendre0", I[20])[2] == before
    unknown = Any[(G.get_basis_functions_orientation, (2, "Lagrange")), (G.get_keys, (2, "Lagrange"))]
    @test accepted(ArgumentError, Any[(basis, (7, p, "H1Legendre1")); (basis, (10, p, "Lagrange11")); (basis, (140, p, "Lagrange1")); unknown]; kept=Returns(0)) == []
    session(() -> @test accepted(ArgumentError, unknown) == [])
end

# Corners 2, 3, 4 of the tetrahedron are at 2 on x, 3 on y and 4 on z; the
# elements do not list them in ascending order.
turned() = Tessella.Mesh([0.0 2 0 0; 0 0 3 0; 0 0 0 4]; segs=cells(2, 2, 1), tris=cells(3, 3, 1, 2), tets=cells(4, 4, 2, 1, 3))

@testset "orientations and keys" begin
    session() do
        install(turned())
        nodal = (I[0, 0, 0], N[3, 1, 2], [0.0, 3, 0, 0, 0, 0, 2, 0, 0])
        absent = (I[], N[], Float64[])
        # Nodal spaces and absent types number no edges.
        @test wrong(Any[[(G.get_keys, (2, s), nodal) for s in ("Lagrange", "Lagrange2", "Lagrange3", "GradLagrange2")];
            [(G.get_keys_for_element, (2, s), nodal) for s in ("Lagrange", "Lagrange2", "Lagrange3", "GradLagrange2", "H1Legendre1")];
            (G.get_keys, (2, "GradLagrange1", -1, false), (nodal[1:2]..., Float64[]));
            [(G.get_keys, a, absent) for a in ((12, "Lagrange1"), (5, "H1Legendre1"))];
            [(G.get_basis_functions_orientation, a, I[]) for a in ((12, "Lagrange1"), (3, "H1Legendre1"), (12, "Lagrange1", -1, 1, 2))];
            [(G.get_basis_functions_orientation, (t, s), I[n]) for (t, s, n) in ((1, "HcurlLegendre0", 1), (2, "H1Legendre1", 4), (4, "CurlHcurlLegendre0", 20))];
            [(G.get_basis_functions_orientation_for_element, (e, s), I(n)) for (e, s, n) in ((1, "HcurlLegendre0", 1), (2, "GradLagrange", 0), (3, "HcurlLegendre0", 20))];
            # one element: the second of two tasks has it
            [(G.get_basis_functions_orientation, (4, "CurlHcurlLegendre0", -1, t, n), I[20][1:k]) for (t, n, k) in ((0, 1, 1), (0, 2, 0), (1, 2, 1), (2, 2, 0))]]) == []
        @test topology()[1] == NONE
        # Curl spaces number the edges they meet, each at its middle.
        @test wrong(Any[(G.get_keys, (1, "HcurlLegendre0"), (I[1], N[1], [1.0, 0, 0])), (G.get_all_edges, (), (N[1], N[2, 1])),
            (G.get_keys, (2, "CurlHcurlLegendre0"), (I[1, 1, 1], N[2, 1, 3], [0, 1.5, 0, 1, 0, 0, 1, 1.5, 0])),
            (G.get_keys, (4, "HcurlLegendre0"), (fill(I(1), 6), N[4, 1, 5, 6, 2, 3], [1.0, 0, 2, 1, 0, 0, 0, 0, 2, 0, 1.5, 2, 0, 1.5, 0, 1, 1.5, 0])),
            (G.get_all_edges, (), (N.(1:6), N[2, 1, 3, 1, 2, 3, 4, 2, 1, 4, 3, 4]))]) == []
        @test accepted(ArgumentError, Any[(G.get_keys, (4, "HcurlLegendre0", -1, 1.5)); (G.get_keys, (4, "HcurlLegendre0", 0)); (G.get_keys_for_element, (3, "HcurlLegendre0", 1.5));
            [(G.get_basis_functions_orientation, (4, "HcurlLegendre0", a...)) for a in ((0,), (-1, -1, 1), (-1, 0, 0), (-1, true, 1))]]; kept=topology) == []
        @test accepted(ErrorException("Unknown element 0"), Any[(G.get_keys_for_element, (0, "HcurlLegendre0"))]; kept=topology) == []
        # One element numbers its own edges; later queries use the same numbers.
        install(turned())
        @test G.get_keys_for_element(3, "HcurlLegendre0")[2] == 1:6
        @test G.get_all_edges() == (1:6, [4, 2, 2, 1, 1, 4, 3, 4, 3, 1, 3, 2])
        @test G.get_keys_for_element(3, "HcurlLegendre0", false) == (ones(6), 1:6, []) && G.get_keys(2, "HcurlLegendre0")[2] == [5, 2, 6]
        # Spaces of order three number the faces too.
        install(turned())
        @test G.get_keys(4, "H1Legendre3")[1:2] == ([0, 0, 0, 0, repeat([1, 2], 6)..., 3, 3, 3, 3], [4, 2, 1, 3, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 1, 2, 3, 4])
        @test G.get_all_faces(3) == (1:4, [4, 2, 1, 4, 2, 3, 4, 1, 3, 2, 1, 3])
        # The caller's edge numbers are kept.
        install(turned())
        G.add_edges([99], [4, 2])
        @test G.get_keys_for_element(3, "HcurlLegendre0", false) == (ones(6), [99, 2, 3, 4, 5, 6], []) && G.get_edges([4, 2]) == ([99], [-1])
        install(Tessella.Mesh(turned().coords; tris=turned().tris))
        @test G.get_keys(4, "HcurlLegendre0") == absent && G.get_basis_functions_orientation(4, "HcurlLegendre0") == [] && topology()[1] == NONE
        # Two lines of five go one way, three the other.
        install(Tessella.Mesh([(0:5)'; zeros(2, 6)]; segs=Int32[1 2 4 5 6; 2 3 3 4 5]))
        orientation(a...) = G.get_basis_functions_orientation(1, "HcurlLegendre0", -1, a...)
        @test [orientation(), orientation(0, 2), orientation(1, 2), orientation(1, 3)] == [[0, 0, 1, 1, 1], [0, 0], [1, 1, 1], [0, 1]]
        @test vcat(orientation(0, 3), orientation(1, 3), orientation(2, 3)) == orientation()
    end
end

@testset "orders of keys" begin
    session() do
        install(turned())
        G.get_keys(4, "HcurlLegendre0")
        before = topology()
        info(types, count, a...) = G.get_keys_information(fill(I(types), count), N.(1000 .+ 3 .* (1:count)), a...)
        vertices(n) = fill((0, 1), n); edges(n) = fill((1, 2), n); curl(n) = repeat([(1, 0), (1, 1)], n)
        # A list that is no multiple of the element's keys ends with (0, 0).
        for (type, spaces, pattern) in ((2, ("H1Legendre2", "GradH1Legendre2"), [vertices(3); edges(3)]), (4, ("H1Legendre2", "GradH1Legendre2"), [vertices(4); edges(6)]),
                (2, ("HcurlLegendre1", "CurlHcurlLegendre1"), curl(3)), (4, ("HcurlLegendre1", "CurlHcurlLegendre1"), curl(6))), space in spaces
            n = length(pattern)
            @test [info(17, k, type, space) for k in (1, n, n + 1, 2n + 2)] == [[(0, 0)], pattern, [pattern; (0, 0)], [pattern; pattern; (0, 0); (0, 0)]]
        end
        # Lagrange2 answers whole elements only.
        @test [info(0, k, 2, s) for s in ("Lagrange2", "GradLagrange2") for k in (1, 3, 7, 14)] == repeat([fill((0, 2), k) for k in (0, 0, 6, 12)], 2)
        @test wrong(Any[(info, (0, 4, 3, "H1Legendre1"), PAIRS[(0, 1) for _ in 1:4]), (info, (0, 5, 14, "Lagrange1"), PAIRS[(0, 1) for _ in 1:5]),
            (info, (1, 3, 2, "HcurlLegendre0"), PAIRS[(1, 0) for _ in 1:3]), (info, (0, 3, 2, "Lagrange"), PAIRS[(0, -1) for _ in 1:3]),
            (info, (1, 1, 4, "HcurlLegendre0"), PAIRS[(0, 0)])]) == []
        @test accepted(ArgumentError, Any[(G.get_keys_information, (I[k], tags, t, s)) for (k, t, s) in ((17, 2, "H1Legendre2"), (17, 4, "CurlHcurlLegendre1"), (0, 2, "Lagrange2"))
            for tags in (N[], N[0])]) == []
        @test topology() == before
    end
end

@testset "numbered edges and faces" begin
    calls = Any[(G.create_edges, ()), (G.create_faces, ()), (G.get_all_edges, ()), (G.get_all_faces, (3,)), (G.add_edges, (N[], N[])),
        (G.add_faces, (3, N[], N[])), (G.get_edges, (N[],)), (G.get_faces, (3, N[]))]
    A.finalize()
    @test accepted(ArgumentError, calls; kept=Returns(0)) == []
    session() do
        @test accepted(ArgumentError, calls) == []
        install(tetrahedron())
        @test topology()[1:3] == (NONE, NONE, NONE) && G.get_edges(N[]) == G.get_faces(3, N[]) == (N[], I[])
        @test accepted(ArgumentError, Any[(G.get_edges, ([1, 2],)), (G.get_faces, (3, [1, 2, 3])), (G.create_edges, (1,)), (G.create_edges, ([(3, 1)],)),
            (G.create_faces, (missing,)), (G.create_faces, (((2, 1),),))]; kept=topology) == []
        ends, corners = N[1, 2, 2, 3, 3, 1, 4, 1, 4, 3, 4, 2], N[1, 2, 3, 1, 2, 4, 1, 4, 3, 4, 2, 3]
        for list in ((), ((),), ([],))
            G.create_edges(list...); G.create_faces(list...)
            @test topology()[1:3] == ((1:6, ends), (1:4, corners), NONE)
        end
        found = Any[(G.get_all_edges, (), (N.(1:6), ends)), (G.get_all_faces, (3,), (N.(1:4), corners)),
            (G.get_edges, ([1, 2, 2, 1, 1, 3, 3, 1, 1, 4, 4, 1],), (N[1, 1, 3, 3, 4, 4], I[1, -1, 1, -1, 1, -1])),
            (G.get_faces, (3, [1, 2, 3, 3, 2, 1, 1, 2, 4]), (N[1, 1, 2], I[0, 0, 0]))]
        @test wrong(found) == []
        foreach(((f, a),) -> foreach(v -> fill!(v, 99), f(a...)), found)
        @test wrong(found) == []
        @test accepted(ArgumentError, Any[[(G.get_edges, (a,)) for a in (1, [1], Any[true, 2], [0, 1], [1, 1])];
            [(G.get_faces, a) for a in ((true, N[]), (5, N[]), (3, [1, 2]), (3, [1, 1, 2]), (4, [1, 2, 3, 4]))]; (G.get_all_faces, (false,))]; kept=topology) == []
        # A changed mesh has no numbers until they are made again.
        G.affine_transform([1.0 0 0 10; 0 1 0 20; 0 0 1 30; 0 0 0 1])
        @test topology()[1:3] == (NONE, NONE, NONE)
        G.create_edges(); G.create_faces()
        @test wrong(found) == []
        refined = G.refine()
        @test topology()[1:3] == (NONE, NONE, NONE)
        G.create_edges(); G.create_faces()
        @test length(G.get_all_edges()[1]) == length(unique_edges(refined.tris, refined.tets))
        @test length(G.get_all_faces(3)[1]) == length(unique_faces(refined.tris, refined.tets))
        G.clear()
        @test accepted(ArgumentError, calls[1:4]) == []

        # The caller's numbers stay; new ones do not repeat them.
        install(Tessella.Mesh([0.0 1 0 0 2; 0 0 1 0 1; 0 0 0 1 0]; segs=cells(2, 1, 2), tris=cells(3, 1, 2, 3), tets=cells(4, 1, 2, 3, 4)))
        for (edge, triangle, quadrangle) in (([4, 5], [1, 2, 3], [1, 2, 4, 5]), ([5, 4], [3, 2, 1], [5, 4, 2, 1]))      # twice is once
            G.add_edges([100], edge); G.add_faces(3, [101], triangle); G.add_faces(4, [200], quadrangle)
            @test topology()[1:3] == (([100], [4, 5]), ([101], [1, 2, 3]), ([200], [1, 2, 4, 5]))
        end
        @test accepted(ArgumentError, Any[[(G.add_edges, a) for a in (([201], [4, 5]), ([100], [2, 5]), ([201, 100], [1, 5, 2, 5]), (Any[0], [1, 5]), ([201], [5, 5]))];
            [(G.add_faces, a) for a in ((3, [201], [1, 2, 3]), (3, [200], [1, 3, 5]), (3, [201, 101], [1, 3, 5, 2, 3, 5]), (4, Any[0], [1, 3, 4, 5]), (4, [201], [1, 1, 4, 5]))]]; kept=topology) == []
        numbered = (([2:7; 100], [ends; 4; 5]), ([3, 4, 5, 101], [corners[4:12]; 1; 2; 3]), ([200], [1, 2, 4, 5]))
        for _ in 1:2
            G.create_edges(); G.create_faces()
            @test topology()[1:3] == numbered
        end
        G.add_edges([300], [2, 5]); G.add_faces(3, [301], [1, 3, 5]); G.add_faces(4, [400], [1, 3, 4, 5])
        @test G.get_edges([2, 5, 5, 2]) == ([300, 300], [1, -1]) && G.get_faces(3, [1, 3, 5, 5, 3, 1]) == ([301, 301], [0, 0])
        @test G.get_faces(4, [1, 3, 4, 5, 5, 4, 3, 1, 1, 2, 4, 5]) == ([400, 400, 200], [0, 0, 0])
    end
end

@testset "edges and faces of entities" begin
    session() do
        square(n=3); G.generate(2)
        G.create_edges([(2, 1)]); G.create_faces([(2, 1)])
        edges, faces = G.get_all_edges(), G.get_all_faces(3)
        @test length(edges[1]) == 16 && length(faces[1]) == 8 && G.get_all_faces(4) == NONE
        G.create_edges([(1, t) for t in 1:4]); G.create_faces([(1, 1), (0, 1)]); G.create_edges()        # nothing new
        @test topology()[1:3] == (edges, faces, NONE)
        @test accepted(ArgumentError, Any[(G.create_edges, ([(1, 99)],)), (G.create_edges, ([(2, 99)],)), (G.create_faces, ([(2, 99)],))]; kept=topology) == []
    end
    session() do                                        # numbers stay when elements change places
        square(n=3); G.set_recombine(2, 1); G.generate(2); G.create_edges(); G.create_faces(); before = topology()[1:3]
        G.reorder_elements(3, 1, 3:-1:0)
        @test topology()[1:3] == before && length(before[1][1]) == 12 && length(before[3][1]) == 4
    end
end
end
