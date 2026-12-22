module APIMixedQueriesTest
# Location, maps and nodes of the elements of a mixed mesh. The elements are affine
# images of the reference ones, so that every map is known; the rest is Gmsh 4.15.2's.
using Test, LinearAlgebra, Tessella
using Tessella.Elements: MixedMesh, ElementBlock, lagrange_nodes, msh_dimension, msh_num_nodes
include("api_mesh_common.jl")

const MAP = [2.0 0.25 0.5; 0.5 3.0 0.25; 0.25 0.5 4.0]
const ORIGIN = [10.0, -5.0, 3.0]
# One element for each column of nodes.
single(type, places, n...) = install(MixedMesh(places, [ElementBlock(type, cells(msh_num_nodes(type), n...))]))
single(type, places) = single(type, places, 1:size(places, 2)...)
const OUTSIDE = Dict(1 => ([1.1, 0, 0], [-1.1, 0, 0]), 2 => ([-0.1, 0.5, 0], [0.5, -0.1, 0], [0.6, 0.6, 0]), 3 => ([1.1, 0, 0], [-1.1, 0, 0], [0, 1.1, 0], [0, -1.1, 0]),
    4 => ([-0.1, 0.3, 0.3], [0.3, -0.1, 0.3], [0.3, 0.3, -0.1], [0.4, 0.4, 0.4]), 5 => ([1.1, 0, 0], [-1.1, 0, 0], [0, 1.1, 0], [0, -1.1, 0], [0, 0, 1.1], [0, 0, -1.1]),
    6 => ([-0.1, 0.5, 0], [0.5, -0.1, 0], [0.6, 0.6, 0], [0.3, 0.3, 1.05], [0.3, 0.3, -1.05]), 7 => ([0.6, 0, 0.5], [-0.6, 0, 0.5], [0, 0.6, 0.5], [0, -0.6, 0.5], [0, 0, -0.05]))
local_place(p, tag=1) = collect(G.get_local_coordinates_in_element(tag, p...))
found(p, dim=-1) = G.get_element_by_coordinates(p..., dim, true)

@testset "every family, order 1 and 2" begin
    session() do
        # Type, a place in the reference element, its measure, and the edges.
        for (type, uvw, measure, edges) in ((1, [-0.25, 0, 0], 2, 1), (2, [0.2, 0.3, 0], 1/2, 3), (3, [-0.2, 0.3, 0], 4, 4),
                (4, [0.1, 0.2, 0.3], 1/6, 6), (5, [-0.2, 0.3, -0.4], 8, 12), (6, [0.2, 0.3, -0.4], 1, 9), (7, [-0.2, 0.3, 0.4], 4/3, 8),
                (8, [-0.25, 0, 0], 2, 1), (9, [0.2, 0.3, 0], 1/2, 3), (10, [-0.2, 0.3, 0], 4, 4), (11, [0.1, 0.2, 0.3], 1/6, 6),
                (12, [-0.2, 0.3, -0.4], 8, 12), (13, [0.2, 0.3, -0.4], 1, 9), (14, [-0.2, 0.3, 0.4], 4/3, 8))
            reference = lagrange_nodes(type); places = MAP * reference .+ ORIGIN; n = size(places, 2)
            dim = msh_dimension(type); J = MAP[:, 1:dim]; scale = sqrt(det(J'J)); p = MAP * uvw + ORIGIN
            tolerance = type < 8 ? 2e-14 : 2e-13
            single(type, places)
            @testset "type $type" begin
                # Beyond each side of the element, but inside its box.
                type < 8 && @test accepted(ArgumentError, [(found, (MAP * q + ORIGIN,)) for q in OUTSIDE[type]]) == []
                hit = found(p)
                @test hit[1:3] == (1, type, 1:n)
                @test collect(hit[4:6]) ≈ uvw atol=tolerance
                hit[3][1] = 999
                @test found(p)[3][1] == 1 && G.get_elements_by_coordinates(p..., -1, true) == [1]
                @test local_place(p) ≈ uvw atol=tolerance
                jacobian, determinant, image = G.get_jacobian(1, uvw)
                @test reshape(jacobian, 3, 3)[:, 1:dim] ≈ J atol=tolerance
                @test determinant ≈ [scale] atol=2e-12
                @test image ≈ p atol=tolerance
                @test G.get_jacobians(type, uvw) == G.get_jacobians(type, uvw, -1, 1, 2) == (jacobian, determinant, image)
                @test G.get_jacobians(type, uvw, -1, 0, 2) == NO_NODES
                @test G.get_element_qualities([1], "volume") ≈ [measure * scale] atol=2e-12
                shortest, longest = extrema(norm(places[:, a] - places[:, b]) for (a, b) in eachcol(reshape(Int.(G.get_element_edge_nodes(type, -1, true)), 2, :)))
                @test G.get_element_qualities([1], "minEdge") ≈ [shortest] && G.get_element_qualities([1], "maxEdge") ≈ [longest]
                ends = reshape(G.get_element_edge_nodes(type), type < 8 ? 2 : 3, :)
                @test size(ends, 2) == edges
                @test type < 8 || all(places[:, m] ≈ (places[:, a] + places[:, b]) / 2 for (a, b, m) in eachcol(ends))
                keys = G.get_keys(type, "Lagrange")
                @test keys == G.get_keys_for_element(1, "Lagrange") == (zeros(Int32, n), 1:n, vec(places))
                @test isempty(G.get_keys(type, "Lagrange", -1, false)[3])
                @test G.get_basis_functions_orientation(type, "Lagrange") == [0] && G.get_basis_functions_orientation_for_element(1, "Lagrange") == 0
                if dim == 3 && type in (7, 14)
                    @test_throws ArgumentError G.get_keys(type, "H1Legendre1")
                else
                    @test G.get_basis_functions_orientation(type, "H1Legendre2") == [0] && G.get_basis_functions_orientation_for_element(1, "H1Legendre2") == 0
                    keys = G.get_keys(type, "H1Legendre2")
                    @test keys == G.get_keys_for_element(1, "H1Legendre2") && length(keys[1]) == G.get_number_of_keys(type, "H1Legendre2")
                end
                # Mean or sum of the corners, or of all nodes.
                for primary in (false, true)
                    used = places[:, 1:(primary ? msh_num_nodes(type < 8 ? type : type - 7) : n)]
                    @test G.get_barycenters(type, -1, false, primary) ≈ vec(sum(used; dims=2)) / size(used, 2) atol=2e-13
                    @test G.get_barycenters(type, -1, true, primary) ≈ vec(sum(used; dims=2)) atol=5e-13
                end
            end
        end
        single(11, lagrange_nodes(11)); @test G.get_element_face_nodes(11, 3)[1:6] == [1, 3, 2, 7, 6, 5]
        single(12, lagrange_nodes(12)); @test G.get_element_face_nodes(12, 4)[1:9] == [1, 4, 3, 2, 10, 14, 12, 9, 21]
        # The tip of a pyramid, where its map has no inverse.
        single(7, MAP * lagrange_nodes(7) .+ ORIGIN); tip = G.get_nodes()[2][13:15]
        @test local_place(tip) ≈ [0, 0, 1] atol=1e-15
        @test found(tip)[2] == 7
        @test accepted(ArgumentError, [(G.get_jacobian, (1, [NaN, 0, 0])), (G.get_element_by_coordinates, (Inf, 0, 0)),
            (G.get_element_by_coordinates, (1000, 1000, 1000, -1, true))]) == []
        @test accepted(ErrorException("Unknown element 0"), [(G.get_jacobian, (0, [0, 0, 0]))]) == []
    end
end

@testset "elements that are not affine" begin
    session() do
        for (type, uvw) in ((3, [-0.3, 0.4, 0]), (5, [-0.3, 0.4, 0.2]), (6, [0.2, 0.3, 0.4]), (7, [-0.2, 0.1, 0.4]))
            places = MAP * lagrange_nodes(type) .+ ORIGIN; places[3, end] += 0.7
            single(type, places); p = G.get_jacobian(1, uvw)[3]
            # The quadrangle is not plane: its map leaves an offset, and nothing is found.
            type == 3 && (uvw = [-0.3, 0.4, 0.02047731491072692])
            @test local_place(p) ≈ uvw atol=(type == 3 ? 1e-12 : 2e-13)
            type == 3 ? (@test_throws ArgumentError found(p)) : @test found(p)[2] == type
        end
        # A line of order 2 is inverted along its chord, and its length is that chord.
        single(8, [-1.0 1 0; 0 1 1; 0 0 0])
        @test local_place([0.5, 1.125, 0]) ≈ [0.5, 0.11305184124198266, 0] atol=1e-12
        @test_throws ArgumentError found([0.5, 1.125, 0], 1)
        @test G.get_element_qualities([1], "volume") ≈ [sqrt(5)] atol=2e-14
        # The triangle (u, v, uv).
        places = lagrange_nodes(9); places[3, :] = places[1, :] .* places[2, :]; single(9, places)
        @test local_place([0.2, 0.3, 0.06]) ≈ [0.2, 0.3, 0.06] atol=2e-13
        @test_throws ArgumentError found([0.2, 0.3, 0.06], 2)
        jacobian, determinant, p = G.get_jacobian(1, [0.2, 0.3, 0])
        @test reshape(jacobian, 3, 3)[:, 1:2] ≈ [1 0; 0 1; 0.3 0.2] atol=2e-13
        @test [determinant; p] ≈ [sqrt(1.13), 0.2, 0.3, 0.06] atol=2e-13
        # A hexahedron turned inside out, and a quadrangle with nearly parallel sides.
        single(12, [-1, 1, 1] .* lagrange_nodes(12)); @test G.get_jacobian(1, [0.1, 0.2, 0.3])[2][1] ≈ -1
        single(3, [0.0 1 2 1; 0 0 1e-10 1e-10; 0 0 0 0])
        @test local_place([0.9, 4e-11, 0]) ≈ [0, -0.2, 0] atol=1e-12
        @test found([0.9, 4e-11, 0], 2)[2] == 3
        # Two curved hexahedra: the search in one must not stop at the other, whose map
        # cannot be inverted there. Another model in between changes nothing.
        x = lagrange_nodes(12); far = copy(x); far[1, :] .+= 100 .+ 0.3 .* x[1, :] .^ 2
        single(12, [x far], 1:54...); name = A.model.get_current()
        A.model.add("other"); A.model.set_current(name)
        @test [found([a, 0, 0], 3)[1] for a in (0, 100, 0)] == [1, 2, 1]
        jacobians, determinants, p = G.get_jacobians(12, [0, 0, 0])
        @test determinants ≈ [1, 1] atol=2e-13
        @test p ≈ [0, 0, 0, 100, 0, 0] atol=2e-13
        @test jacobians[1:9] ≈ jacobians[10:18] atol=2e-13
    end
end

@testset "Points and trihedra" begin
    session() do
        install(MixedMesh([0.0 1 0; 0 0 1; 0 0 0], [ElementBlock(15, cells(1, 1)), ElementBlock(1, cells(2, 1, 2)), ElementBlock(2, cells(3, 1, 2, 3))]))
        # Gmsh never finds a point element by its place.
        locate(dim, p=0.0) = G.get_elements_by_coordinates(p, p, p, dim, true)
        @test wrong([(locate, (-1,), UInt64[3, 2]), (locate, (1,), UInt64[2]), (locate, (2,), UInt64[3])]) == []
        @test accepted(ArgumentError, [(locate, (0,)), (locate, (-1, 4.0)), (G.get_element_by_coordinates, (0.0, 0.0, 0.0, 0, true))]) == []
        unit = ([1.0, 0, 0, 0, 1, 0, 0, 0, 1], [1.0], [0.0, 0, 0])
        @test G.get_jacobian(1, [0.0, 0, 0]) == G.get_jacobians(15, [0.0, 0, 0]) == unit
        @test G.get_keys(15, "Lagrange") == ([0], [1], [0, 0, 0])
        # A trihedron has four nodes, which alone give its orientation.
        A.model.add("trihedra"); A.model.add_discrete_entity(3, 1)
        G.add_nodes(3, 1, 1:6, [0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 2, 0, 0, 2, 1, 0])
        G.add_elements_by_type(1, 140, [7, 8], [3, 1, 2, 4, 2, 5, 6, 3])
        @test G.get_basis_functions_orientation(140, "H1Legendre1") == [12, 3] && G.get_basis_functions_orientation(140, "Lagrange") == [0, 0]
        @test [G.get_basis_functions_orientation_for_element(t, "H1Legendre1") for t in (7, 8)] == [12, 3]
    end
end

end
