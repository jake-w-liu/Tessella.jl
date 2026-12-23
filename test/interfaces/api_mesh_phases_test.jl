# What each phase of generate leaves on Points, Curves, Surfaces and Volumes: tags,
# owners and counts, for orders 1 and 2, with and without Mesh.Renumber and
# Mesh.MeshOnlyEmpty. Tags and counts are Gmsh 4.15.2's.
module MeshPhaseTests
using Test, Tessella
include("api_mesh_common.jl")
include("api_box_mesh_checks.jl")

settings(order, renumber, only_empty) = (("Mesh.ElementOrder", order), ("Mesh.Renumber", renumber), ("Mesh.MeshOnlyEmpty", only_empty))
connection(type, tag=-1) = G.get_elements_by_type(type, tag)
lower() = [record(d, t) for d in 0:1 for t in entities(d)]

@testset "two triangles, order $order, renumber $renumber, only empty $empty" for order in 1:2, renumber in 0:1, empty in 0:1
    session(settings(order, renumber, empty)...) do
        square(n=2)
        mesh = G.generate(2)
        empty == 0 && @test mesh isa Tessella.Mesh && G.get().coords == mesh.coords && G.get().tris == mesh.tris
        # Without renumbering, order 2 gives its lines and triangles new tags.
        first = order == 2 && renumber == 0 ? 11 : 5
        ends(t) = [t, mod1(t + 1, 4)]
        middle(t) = (sum(place, ends(t)) ./ 2, [0.5])
        for t in 1:4
            @test record(0, t) == (([t], [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]][t], []), ([15], [[t]], [[t]]))
            @test G.get_elements(1, t) == (order == 1 ? ([1], [[first + t - 1]], [ends(t)]) : ([8], [[first + t - 1]], [[ends(t); 4 + t]]))
            tags, xyz, u = G.get_nodes(1, t)
            @test tags == (order == 1 ? [] : [4 + t])
            order == 2 && @test all(isapprox.((xyz, u), middle(t); atol=2e-11, rtol=0))
        end
        @test G.get_elements(2, 1) == (order == 1 ? ([2], [[9, 10]], [[1, 2, 4, 4, 2, 3]]) :
            ([9], [first .+ [4, 5]], [[1, 2, 4, 5, 9, 8, 4, 2, 3, 9, 6, 7]]))
        order == 2 && @test all(isapprox.(G.get_nodes(2, 1)[2:3], ([0.5, 0.5, 0], [0.5, 0.5]); atol=2e-11, rtol=0))
        @test nodes() == 1:(order == 1 ? 4 : 9) && length(elements()) == 10 && consistent()
        @test (G.get_max_node_tag(), G.get_max_element_tag()) == (order == 1 ? (4, 10) : (9, 16))
    end
end

@testset "recombine after generate" begin
    # An angle limit of 1 degree keeps both triangles, 2 degrees do not.
    for (angle, surface, last) in ((1.0, ([2], [[9, 10]], [[1, 2, 4, 4, 2, 3]]), 11), (2.0, ([3], [[12]], [[2, 3, 4, 1]]), 12))
        session(settings(1, 0, 0)..., ("Mesh.RecombinationAlgorithm", 0)) do
            square(n=2)
            first, before = G.generate(2), lower()
            G.set_recombine(2, 1, angle); G.recombine()
            @test lower() == before && G.get_elements(2, 1) == surface
            @test (G.get_max_node_tag(), G.get_max_element_tag()) == (4, last)
            angle == 1 && @test G.get().coords == first.coords && G.get().tris == first.tris
        end
    end
end

@testset "generate(2) after generate(1), order $order, only empty $empty" for order in 1:2, empty in 0:1
    session(settings(1, 0, empty)...) do
        square(n=3); G.generate(1)
        points = [G.get_nodes(0, t) for t in 1:4]
        @test [only(G.get_nodes(1, t)[1]) for t in 1:4] == 5:8 && connection(1)[1] == 5:12
        A.option("Mesh.ElementOrder", order); G.generate(2)
        # The nodes of the Curves stay, their lines are made again.
        first = order == 1 ? 13 : 29
        @test [G.get_nodes(0, t) for t in 1:4] == points
        for t in 1:4
            a, b = t, mod1(t + 1, 4)
            @test connection(order == 1 ? 1 : 8, t) == ([first + 2t - 2, first + 2t - 1],
                order == 1 ? [a, t + 4, t + 4, b] : [a, t + 4, 8 + 2t, t + 4, b, 9 + 2t])
        end
        @test connection(order == 1 ? 2 : 9, 1)[1] == first .+ (8:15) && length(nodes()) == (order == 1 ? 9 : 25)
        @test measure(2) ≈ 1 atol = 2e-11
    end
end

@testset "set order reaches discrete Curves too" begin
    session(("Mesh.Renumber", 0)) do
        square(n=3)
        A.model.add_physical_group(2, [1]; tag=99)
        G.generate(2); G.set_order(2)
        # A type stands for its family: both give the six nodes of the eight triangles.
        @test G.get_nodes_by_element_type(2) == G.get_nodes_by_element_type(9) && length(G.get_nodes_by_element_type(2)[1]) == 48
        G.renumber_elements(elements(), elements() .+ 1000)
        A.option("Mesh.ElementOrder", 2)
        A.model.add_discrete_entity(1, 90)
        G.add_nodes(1, 90, [6001, 6002], [10.0, 0, 0, 11, 0, 0]); G.add_elements_by_type(90, 1, [901], [6001, 6002])
        @test [G.get_nodes(1, t)[1][1] for t in 1:4] == 5:8 && G.get_element(901) == (1, [6001, 6002], 1, 90)
        last = G.get_max_element_tag()
        @test G.get_max_node_tag() == 6002
        G.generate(2)
        # The Curves keep their first node, all others come after the largest tag.
        @test [G.get_nodes(0, t)[1] for t in 1:4] == [[t] for t in 1:4]
        @test [sort(G.get_nodes(1, t)[1]) for t in 1:4] == [[4 + t, 6002 + 2t, 6003 + 2t] for t in 1:4]
        @test sort(G.get_nodes(2, 1)[1]) == [6003; 6013:6020] && types(2, 1) == Dict(9 => 8)
        tag, line = connection(8, 90)
        @test line == [6001, 6002, 6012] == sort(G.get_nodes(1, 90)[1]) && [place(n)[1] for n in line] == [10, 11, 10.5]
        @test all(>(last), [tag; connection(9, 1)[1]]) && G.get_element(only(tag)) == (8, line, 1, 90)
        @test consistent()
        @test measure(2) ≈ 1 atol = 2e-11
    end
end

@testset "a curved order-two triangle is kept with its area" begin
    # x = (u, v - 4d u (1-u-v)) has the determinant 1 + 4d u and the area 1/2 + 2d/3.
    for d in (0.0, 3 / 16)
        session(("Mesh.Renumber", 0), ("Mesh.MeshOnlyEmpty", 1)) do
            A.model.add_discrete_entity(2, 91)
            X = [0.0 1 0 0.5 0.5 0; 0 0 1 -d 0.5 0.5; zeros(1, 6)]
            G.add_nodes(2, 91, 1:6, vec(X)); G.add_elements_by_type(91, 9, [101], 1:6)
            G.generate(2)
            @test G.get_element(101) == (9, 1:6, 2, 91)
            overlay = Tessella.HighOrder.P2TriMesh(X, reshape(Int32.(1:6), 6, 1))
            @test [only(G.get_element_qualities([101], "volume")), A._legacy_p2_quality(overlay, 1, "volume", "area")] ≈ fill(1 / 2 + 2d / 3, 2) atol = 2e-14
        end
    end
end

# (order, renumber, own Point elements) => nodes of Point 1, its elements and their
# nodes, nodes of the lines of Curve 1.
@testset "nodes given to a Point before generate" begin
    for ((order, renumber, supplied), points, cells, ends, lines) in (((1, 0, false), 101:103, [1], [103], [101, 107, 107, 104]),
            ((1, 0, true), 101:103, [777, 778], [101, 102], [101, 107, 107, 104]), ((1, 1, false), 1:3, [1], [3], [1, 7, 7, 4]),
            ((1, 1, true), 1:3, [1, 2], [1, 2], [1, 7, 7, 4]), ((2, 0, false), [103], [1], [103], [101, 107, 112, 107, 104, 113]),
            ((2, 0, true), 101:102, [777, 778], [101, 102], [101, 107, 112, 107, 104, 113]), ((2, 1, false), [1], [1], [1], [5, 6, 7, 6, 2, 8]),
            ((2, 1, true), 1:2, [1, 2], [1, 2], [1, 6, 7, 6, 3, 8])), empty in 0:1
        session(settings(order, renumber, empty)...) do
            square(n=3)
            G.add_nodes(0, 1, 101:103, zeros(9))
            supplied && G.add_elements_by_type(1, 15, [777, 778], [101, 102])
            G.generate(2)
            @test G.get_nodes(0, 1) == (points, zeros(3length(points)), []) && connection(15, 1) == (cells, ends)
            @test G.get_elements(1, 1)[[1, 3]] == ([order == 1 ? 1 : 8], [lines]) && consistent()
            @test measure(2) ≈ 1 atol = 2e-11
        end
    end
    session(settings(1, 0, 1)...) do        # two elements on one node, two Points in one place
        square(n=3)
        G.add_nodes(0, 1, 101:103, zeros(9)); G.add_elements_by_type(1, 15, [777, 778], [101, 101])
        A.model.add_point(0, 0, 0; tag=5)
        G.add_nodes(0, 5, [501], zeros(3)); G.add_elements_by_type(5, 15, [503], [501])
        G.generate(2)
        @test (connection(15, 1), connection(15, 5)) == (([777, 778], [101, 101]), ([503], [501]))
        @test (G.get_nodes(0, 1)[1], G.get_nodes(0, 5)[1]) == (101:103, [501]) && place(101) == place(501) == zeros(3)
        @test G.get_elements(1, 1)[3][1][1] == 101
    end
end

@testset "only empty: a recombined Surface keeps its quadrangles" begin
    for (nx, ny) in ((7, 1), (2, 2))
        session(("Mesh.Renumber", 0)) do
            square(n=2)
            foreach(c -> G.set_transfinite_curve(c, (isodd(c) ? nx : ny) + 1), 1:4)
            G.set_recombine(2, 1); G.generate(2)
            G.renumber_nodes(nodes(), 10003 .+ 7 .* reverse(0:length(nodes())-1))
            G.renumber_elements(connection(3, 1)[1], 20003 .+ 11 .* (0:nx*ny-1))
            G.reorder_elements(3, 1, reverse(0:nx*ny-1))
            quads, points, last = connection(3, 1)[2], Dict(n => G.get_node(n) for n in nodes()), G.get_max_element_tag()
            A.option("Mesh.MeshOnlyEmpty", 1)
            for _ in 1:2        # the same quadrangles, each time with new tags
                G.generate(2)
                tags, again = connection(3, 1)
                @test again == quads && length(tags) == nx * ny && minimum(tags) > last
                @test Dict(n => G.get_node(n) for n in nodes()) == points
                last = maximum(tags)
            end
            @test measure(2) ≈ 1 atol = 1e-14
        end
    end
    session(("Mesh.Renumber", 0), ("Mesh.MeshOnlyEmpty", 1)) do
        square(n=3); G.set_recombine(2, 1)
        G.generate(2)
        @test types() == Dict(15 => 4, 1 => 8, 3 => 4)
        @test measure(2) ≈ 1 atol = 1e-14
        A.option("Mesh.ElementOrder", 2); G.generate(2)
        @test types() == Dict(15 => 4, 8 => 8, 10 => 4)
        @test measure(2) ≈ 1 atol = 1e-14
    end
    phases(a...) = Tuple(M._model_mesh_generation_phases(a...))
    @test (phases(2, 2), phases(3, 2), phases(3, 0)) == ((false, true, false), (false, false, true), (true, true, true))
end

@testset "a Point of no Curve in a box" begin
    session() do
        A.model.add_box(0, 0, 0, 1, 1, 1; tag=1)
        A.model.add_point(0.25, 0.25, 0.25; tag=101); A.model.add_point(0.75, 0.75, 0.75; tag=102)
        mesh = G.generate(3)
        ApiBoxMeshChecks.check(mesh, :extra_points)
        @test types(0, 101) == types(0, 102) == Dict(15 => 1)
        # One added later stays without a node: the Points are done.
        A.model.add_point(0.5, 0.5, 0.5; tag=103)
        again = G.generate(3)
        @test again.coords == mesh.coords && again.tets == mesh.tets && record(0, 103) == (NO_NODES, NO_ELEMENTS)
    end
end

@testset "sphere, cylinder and cone" begin
    # Gmsh's tetrahedra fill 96.45 %, 98.66 % and 97.76 % of them; half a percent
    # is left for another triangulation of the boundary.
    lid(x, y, z, r) = abs(z * (z - 2)) < 1e-12 && hypot(x, y) < r + 1e-12
    for (add, args, exact, fraction, lines, on) in ((A.model.add_sphere, (0, 0, 0, 1), 4π / 3, 0.964544, 10, (x, y, z) -> abs(hypot(x, y, z) - 1) < 1e-12),
            (A.model.add_cylinder, (0, 0, 0, 0, 0, 2, 1), 2π, 0.986582, 44, (x, y, z) -> abs(hypot(x, y) - 1) < 1e-12 || lid(x, y, z, 1)),
            (A.model.add_cone, (0, 0, 0, 0, 0, 2, 1, 0.5), 7π / 6, 0.977649, 35, (x, y, z) -> abs(hypot(x, y) - 1 + z / 4) < 1e-12 || lid(x, y, z, 1 - z / 4)))
        session() do
            add(args...; tag=1)
            G.generate(3)
            mesh, count = G.get(), types()
            @test keys(count) == Set((15, 1, 2, 4)) && count[1] == lines && consistent()
            @test measure(3) / exact ≈ fraction atol = 0.005
            @test all(q -> 0.2 < q <= 1 + 8eps(), G.get_element_qualities(G.get_elements_by_type(4)[1], "minSICN"))
            # The triangles are the faces of one tetrahedron only, on the primitive.
            faces, most = Tessella.MeshTypes.boundary_faces(mesh.tets)
            @test most == 2 && length(faces) == count[2]
            @test all(n -> on(mesh.coords[:, n]...), Iterators.flatten(faces))
            G.clear()
            again = G.generate(3)
            @test again.coords == mesh.coords && again.tets == mesh.tets
        end
    end
end
end
