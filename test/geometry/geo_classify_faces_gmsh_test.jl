module GeoClassifyFacesGmshTest

using Test, Tessella

const API = Tessella.API

# `classifySurfaces` follows Gmsh 4.15.2's classifyFaces step by step: the
# surfaces, curves and points get Gmsh's tags (curves above the temporary
# ones the classification builds and drops), the points and curves get
# MPoint/MLine elements numbered after every temporary line Gmsh builds, and
# each entity lists its nodes by number and its elements in Gmsh's order;
# a surface's curves form Gmsh's curve loop (GEdgeLoop), signs included.
# Every expected value below was read from the Gmsh 4.15.2 Python wheel.

function entities()
    result = Any[]
    for (d, t) in API.model.get_entities()
        _, et, en = API.mesh.get_elements(d, t)
        bnd = d > 0 ? [b[2] for b in API.model.get_boundary([(d, t)], false, true)] : Int[]
        push!(result, (d, t, Int.(API.mesh.get_nodes(d, t)[1]), Int[x for e in et for x in e],
                       Int[x for e in en for x in e], Int.(bnd)))
    end
    return result
end

@testset "a cube's faces, edges and corners are Gmsh's" begin
    P = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    tags = [3, 7, 11, 2, 20, 5, 13, 9]
    conn = Int[]
    for (a, b, c, d) in ((1, 4, 3, 2), (5, 6, 7, 8), (1, 2, 6, 5), (2, 3, 7, 6), (3, 4, 8, 7), (4, 1, 5, 8))
        append!(conn, (tags[a], tags[b], tags[c], tags[a], tags[c], tags[d]))
    end
    API.initialize()
    try
        API.option("General.Terminal", 0)
        API.model.add_discrete_entity(2, 1)
        API.mesh.add_nodes(2, 1, tags, Float64[c for p in P for c in p])
        API.mesh.add_elements(2, 1, [2], [collect(10:21)], [conn])
        API.mesh.classify_surfaces(40 * pi / 180, true, false, pi)
        @test entities() == [
            (0, 1, [2], [88], [2], Int[]), (0, 2, [3], [89], [3], Int[]),
            (0, 3, [9], [91], [9], Int[]), (0, 4, [11], [93], [11], Int[]),
            (0, 5, [7], [95], [7], Int[]), (0, 6, [20], [97], [20], Int[]),
            (0, 7, [5], [99], [5], Int[]), (0, 8, [13], [101], [13], Int[]),
            (1, 14, Int[], [90], [2, 3], [1, 2]), (1, 15, Int[], [92], [2, 9], [1, 3]),
            (1, 16, Int[], [94], [2, 11], [1, 4]), (1, 17, Int[], [96], [3, 7], [2, 5]),
            (1, 18, Int[], [98], [3, 20], [2, 6]), (1, 19, Int[], [100], [5, 7], [7, 5]),
            (1, 20, Int[], [102], [5, 13], [7, 8]), (1, 21, Int[], [103], [5, 20], [7, 6]),
            (1, 22, Int[], [104], [7, 11], [5, 4]), (1, 23, Int[], [105], [9, 13], [3, 8]),
            (1, 24, Int[], [106], [9, 20], [3, 6]), (1, 25, Int[], [107], [11, 13], [4, 8]),
            (2, 2, Int[], [10, 11], [3, 2, 11, 3, 11, 7], [14, 17, 22, -16]),
            (2, 3, Int[], [12, 13], [20, 5, 13, 20, 13, 9], [20, -23, 24, -21]),
            (2, 4, Int[], [14, 15], [3, 7, 5, 3, 5, 20], [17, -19, 21, -18]),
            (2, 5, Int[], [16, 17], [7, 11, 13, 7, 13, 5], [19, 22, 25, -20]),
            (2, 6, Int[], [18, 19], [11, 2, 9, 11, 9, 13], [15, 23, -25, -16]),
            (2, 7, Int[], [20, 21], [2, 3, 20, 2, 20, 9], [14, 18, -24, -15])]
    finally
        API.finalize()
    end
end

@testset "a split loop and a bent strip classify as Gmsh's" begin
    API.initialize()
    try
        API.option("General.Terminal", 0)
        API.model.add_discrete_entity(2, 1)
        API.mesh.add_nodes(2, 1, [1, 2, 3, 4], [0.0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0])
        API.mesh.add_elements(2, 1, [2], [[1, 2]], [[1, 2, 3, 1, 3, 4]])
        API.mesh.classify_surfaces(pi / 4, true, false, pi / 4)
        # Gmsh closes the last piece of the split loop with its first node
        # again: curve 6 holds the lines 4-1 and 1-1.
        @test [(e[1], e[2], e[4], e[5]) for e in entities()] == [
            (0, 1, [22], [1]), (0, 2, [23], [2]), (0, 3, [25], [3]), (0, 4, [27], [4]),
            (1, 3, [24], [1, 2]), (1, 4, [26], [2, 3]), (1, 5, [28], [3, 4]),
            (1, 6, [29, 30], [4, 1, 1, 1]), (2, 2, [1, 2], [1, 2, 3, 1, 3, 4])]
    finally
        API.finalize()
    end
    API.initialize()
    try
        API.option("General.Terminal", 0)
        API.model.add_discrete_entity(2, 1)
        h = [0.0, 0.0, tand(10.0), tand(10.0) + tand(20.0)]
        API.mesh.add_nodes(2, 1, collect(1:8), Float64[c for x in 0:3 for y in (0.0, 1.0) for c in (x, y, h[x+1])])
        conn = Int[]
        for k in 1:3
            a = 2k - 1
            append!(conn, (a, a + 2, a + 3, a, a + 3, a + 1))
        end
        API.mesh.add_elements(2, 1, [2], [collect(1:6)], [conn])
        API.mesh.classify_surfaces(15pi / 180, false, false, pi)
        # Boundary edges still bound the patch (computeNonManifoldEdges adds
        # them whatever includeBoundary says); the triangles are collected
        # depth first from the lowest-numbered one.
        @test [(e[1], e[2], e[4]) for e in entities()] ==
              [(0, 1, [46]), (1, 3, collect(47:54)), (2, 2, [1, 2, 4, 3, 6, 5])]
    finally
        API.finalize()
    end
end

@testset "closed components get separate charts even without sharp edges" begin
    # Two disconnected tetrahedra. Every edge meets the angle tolerance, so
    # the only curves are the two closed seams needed for parametrization.
    xyz = [0.0 0 0; 1 0 0; 0 1 0; 0 0 1]
    tri = [1 3 2; 1 2 4; 1 4 3; 2 3 4]
    API.initialize()
    try
        API.model.add_discrete_entity(2, 1)
        API.mesh.add_nodes(2, 1, collect(1:8), vec(permutedims(vcat(xyz, xyz .+ 2))))
        API.mesh.add_elements(2, 1, [2], [collect(1:8)], [vec(permutedims(vcat(tri, tri .+ 4)))])
        API.mesh.classify_surfaces(pi, true, true, pi)
        @test length(API.model.get_entities(1)) == 2
        faces = API.model.get_entities(2)
        @test length(faces) == 4
        seams = [only(API.model.get_boundary([face], false, false)) for face in faces]
        @test seams[1] == seams[2] != seams[3] == seams[4]
        API.mesh.create_geometry()
        for (i, face) in enumerate(faces)
            p = API.model.get_value(face..., [0.0, 0.0])
            lo = i <= 2 ? 0.0 : 2.0
            @test all(x -> lo - 1e-12 <= x <= lo + 1 + 1e-12, p)
        end
    finally
        API.finalize()
    end
end

@testset "open cylinder keeps both boundary loops on the same chart" begin
    xyz = Float64[c for z in (0, 1) for (x, y) in ((0, 0), (1, 0), (1, 1), (0, 1)) for c in (x, y, z)]
    conn = Int[]
    for i in 1:4
        j = mod1(i + 1, 4)
        append!(conn, (i, j, j + 4, i, j + 4, i + 4))
    end
    API.initialize()
    try
        API.model.add_discrete_entity(2, 1)
        API.mesh.add_nodes(2, 1, collect(1:8), xyz)
        API.mesh.add_elements(2, 1, [2], [collect(1:8)], [conn])
        API.mesh.classify_surfaces(pi, true, true, pi)
        face = only(API.model.get_entities(2))
        @test length(API.model.get_boundary([face], false, false)) == 2
        @test sort(only(API.mesh.get_elements(face...)[2])) == 1:8
    finally
        API.finalize()
    end
end

# After CreateGeometry a discrete curve is remeshed along its geometry with
# no old polyline vertex kept: a unit-square plate of 4x4 cells, classified
# with its corners split and meshed at MeshSizeMax 0.4, gives 10 lines per
# side in Gmsh 4.15.2 (keeping the old vertices gave 12).
@testset "created curves are remeshed as Gmsh's discreteEdge" begin
    API.initialize()
    try
        API.option("General.Terminal", 0)
        API.model.add_discrete_entity(2, 1)
        n = 5
        API.mesh.add_nodes(2, 1, [1 + i + n * j for j in 0:n-1 for i in 0:n-1],
            Float64[c for j in 0:n-1 for i in 0:n-1 for c in (i / (n - 1), j / (n - 1), 0.0)])
        conn = Int[]
        for j in 0:n-2, i in 0:n-2
            a = 1 + i + n * j
            append!(conn, (a, a + 1, a + n + 1, a, a + n + 1, a + n))
        end
        API.mesh.add_elements(2, 1, [2], [collect(1:length(conn) ÷ 3)], [conn])
        API.mesh.classify_surfaces(pi / 4, true, false, pi / 4)
        API.mesh.create_geometry()
        API.option("Mesh.MeshSizeMax", 0.4)
        API.mesh.generate(1)
        lines(c) = length(API.mesh.get_elements(1, c)[2][1])
        @test [lines(c) for c in 3:5] == [10, 10, 10]
        # Curve 6 carries Gmsh's degenerate 1-1 line: its zero-length
        # segment adds nothing to meshGEdge's integral, so 10 lines.
        @test lines(6) == 10
    finally
        API.finalize()
    end
end

# A mesh with no triangle takes the element-record classifier: an n x n quad
# grid gives one surface (its interior nodes), one closed boundary curve and
# its seam point, with fresh element tags following the n^2 quads.
@testset "quadrangle-only classification keeps every node and numbers its new cells" begin
    M = Tessella.Model
    n = 12
    model = M.GeoModel()
    M.add_discrete_entity!(model, 2, 1)
    position(tag) = ((tag - 1) % (n + 1) / n, (tag - 1) ÷ (n + 1) / n, 0.0)
    tags = collect(1:(n + 1)^2)
    M.add_discrete_nodes!(model, 2, 1, tags, Float64[c for tag in tags for c in position(tag)])
    conn = Int[]
    for j in 0:n-1, i in 0:n-1
        a = j * (n + 1) + i + 1
        append!(conn, (a, a + 1, a + n + 2, a + n + 1))
    end
    M.add_discrete_elements!(model, 2, 1, [3], [collect(1:n^2)], [conn])
    M.classify_surfaces!(model; angle = pi / 4)
    records(dim) = [record for (key, record) in model.discrete if key[1] == dim]
    surface = only(records(2)); curve = only(records(1)); point = only(records(0))
    @test sort(surface.element_tags) == 1:n^2
    @test curve.element_types == fill(Int32(1), 4n)
    @test curve.element_tags == UInt64(n^2) .+ (1:4n)
    @test point.element_tags == [UInt64(n^2 + 4n + 1)]
    @test length(point.node_tags) == 1
    @test length(curve.node_tags) == 4n - 1
    @test length(surface.node_tags) == (n - 1)^2
    @test sort!(vcat(point.node_tags, curve.node_tags, surface.node_tags)) == tags
    for record in (point, curve, surface), (column, tag) in enumerate(record.node_tags)
        @test Tuple(record.node_coords[:, column]) == position(Int(tag))
    end
end

# The folded-patch fallback places free vertices at the barycentre of their
# distinct neighbours (a Tutte map): on a short open cylinder every interior
# vertex stays between the two boundary circles, so the remesh uses all of
# them and has as many triangles as the retained patch.
@testset "polygon-domain remesh of a folded patch keeps every vertex" begin
    M = Tessella.Model
    nt, nz = 24, 4
    ring(k) = [(cos(2pi * i / nt), sin(2pi * i / nt), k / nz) for i in 0:nt-1]
    boundary = vcat(ring(0), ring(nz))
    interior = reduce(vcat, [ring(k) for k in 1:nz-1])
    index(k, i) = Int32(k == 0 ? i + 1 : k == nz ? nt + i + 1 : 2nt + (k - 1) * nt + i + 1)
    points = vcat(boundary, interior)
    retained = NTuple{3,Int32}[]
    for k in 0:nz-1, i in 0:nt-1
        a = index(k, i); b = index(k, mod(i + 1, nt)); c = index(k + 1, mod(i + 1, nt)); d = index(k + 1, i)
        push!(retained, (a, b, c), (a, c, d))
    end
    edges = NTuple{2,Int32}[]
    for t in retained
        push!(edges, (t[1], t[2]), (t[2], t[3]), (t[3], t[1]))
    end
    reference = [(points[t[1]], points[t[2]], points[t[3]]) for t in retained]
    loops = [Int32.(1:nt), Int32.(nt+1:2nt)]
    triangles = M._model_polygon_domain_remesh(boundary, loops, interior, edges,
                                               p -> (p[1], p[2]), reference)
    @test triangles !== nothing
    @test length(triangles) == length(retained)
    @test sort!(unique!(Int32[v for t in triangles for v in t])) == 1:length(points)
    @test M._model_remesh_component_count(triangles) == 1
    @test !M._model_remesh_self_intersects(triangles, points)
end

# The least-squares-plane parametrization stores each node's coordinates in
# the patch's principal frame (here the x and y extents of a 2:1 grid).
@testset "least-squares plane parameters of a discrete patch" begin
    M = Tessella.Model
    model = M.GeoModel()
    M.add_discrete_entity!(model, 2, 1)
    nx, ny = 8, 4
    coordinates = Float64[c for j in 0:ny for i in 0:nx for c in (2i / nx, j / ny, 0.0)]
    M.add_discrete_nodes!(model, 2, 1, collect(1:(nx + 1) * (ny + 1)), coordinates)
    conn = Int[]
    for j in 0:ny-1, i in 0:nx-1
        a = j * (nx + 1) + i + 1
        append!(conn, (a, a + 1, a + nx + 2, a, a + nx + 2, a + nx + 1))
    end
    M.add_discrete_elements!(model, 2, 1, [2], [collect(1:length(conn) ÷ 3)], [conn])
    record = model.discrete[(2, 1)]
    M._parametrize_discrete_surface!(model, record, M._model_record_node_coords(model), "test")
    @test size(record.node_params) == (2, length(record.node_tags))
    for (column, tag) in enumerate(record.node_tags)
        x, y = coordinates[3tag - 2], coordinates[3tag - 1]
        @test abs(record.node_params[1, column]) ≈ abs(x - 1.0) atol = 1e-12
        @test abs(record.node_params[2, column]) ≈ abs(y - 0.5) atol = 1e-12
    end
    @test record.geometry_parametrized
end

# Gmsh rejects a chart with a triangle flattened to nothing, as the inner half
# of a torus has around its hole, and splits the patch again. The torus was
# left in 2 patches on which no mesh could be made.
function add_torus(n, m, r)
    nodes = Float64[]
    for i in 0:n-1, j in 0:m-1
        s = 1 + r * cos(2pi * j / m)
        append!(nodes, (s * cos(2pi * i / n), s * sin(2pi * i / n), r * sin(2pi * j / m)))
    end
    at(i, j) = mod(i, n) * m + mod(j, m) + 1
    conn = Int[]
    for i in 0:n-1, j in 0:m-1
        append!(conn, (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j), at(i + 1, j + 1), at(i, j + 1)))
    end
    API.model.add_discrete_entity(2, 1)
    API.mesh.add_nodes(2, 1, collect(1:n*m), nodes)
    API.mesh.add_elements(2, 1, [2], [collect(1:2n*m)], [conn])
end

@testset "a torus splits in Gmsh's patches" begin
    n, m = 16, 6
    API.initialize()
    try
        API.option("General.Terminal", 0)
        # METIS cuts along short edges: triangles of each patch, segments of
        # each curve between them.
        for (shape, patches, seams) in (((24, 8, 0.3), [98, 96, 93, 97], [9, 9, 10, 9]),
                ((16, 6, 0.25), fill(48, 4), fill(6, 4)), ((9, 5, 0.5), [45, 45], [6, 5]))
            API.clear(); add_torus(shape...)
            API.mesh.classify_surfaces(pi, true, true, pi)
            cells(d) = [length(only(API.mesh.get_elements(d, t)[2])) for (_, t) in API.model.get_entities(d)]
            @test cells(2) == patches && cells(1) == seams
        end
        API.clear(); add_torus(n, m, 0.3)
        API.mesh.classify_surfaces(40 * pi / 180, true, true, pi)
        surfaces = [t for (_, t) in API.model.get_entities(2)]
        @test length(surfaces) == 12
        @test length(API.model.get_entities(1)) == 24
        @test sum(t -> length(only(API.mesh.get_elements(2, t)[2])), surfaces) == 2n * m
        API.mesh.create_geometry()
        # Every patch has a chart that keeps the side of its triangles.
        @test all(surfaces) do t
            first(API.model.get_parametrization_bounds(2, t)) isa Vector{Float64}
        end
    finally
        API.finalize()
    end
end

# A merged STL sets the default size, 0.1 of the model's diagonal. Each curve
# made from it has at least MinimumCurveNodes segments and takes a transfinite
# constraint. Segments of the edges of an open cone of n facets, from Gmsh 4.15.2
# (a closed one is cut in two along another line than Gmsh's).
@testset "curves of a merged STL take Gmsh's sizes: $n, $min_size, $transfinite" for (n, min_size, transfinite, segments) in (
        (12, 0, 0, [18]), (12, 100, 0, [3]), (12, 0, 7, [6]), (8, 100, 0, fill(3, 16)),
        (8, 0, 0, [fill(3, 8); fill(7, 8)]), (6, 0, 0, [fill(4, 6); fill(7, 6)]))
    path = joinpath(mktempdir(), "cone.stl")
    base(i) = (cospi(2mod(i, n) / n), sinpi(2mod(i, n) / n), 0.0)
    open(path, "w") do io
        println(io, "solid cone")
        for i in 1:n
            println(io, "facet normal 0 0 0\nouter loop")
            foreach(p -> println(io, "vertex ", join(p, " ")), (base(i), base(i + 1), (0.0, 0.0, 2.0)))
            println(io, "endloop\nendfacet")
        end
        println(io, "endsolid cone")
    end
    API.initialize()
    try
        API.option("General.Terminal", 0)
        API.merge(path)
        API.mesh.classify_surfaces(40 * pi / 180, true, true, pi)
        API.mesh.create_geometry()
        API.option("Mesh.MeshSizeMin", min_size)
        curves = [t for (_, t) in API.model.get_entities(1)]
        transfinite > 0 && foreach(t -> API.mesh.set_transfinite_curve(t, transfinite), curves)
        API.mesh.generate(2)
        @test sort([length(only(API.mesh.get_elements(1, t)[2])) for t in curves]) == segments
        # The triangles leave only the base open.
        edges = Dict{NTuple{2,UInt},Int}()
        for (a, b, c) in eachcol(reshape(only(API.mesh.get_elements(2)[3]), 3, :)), e in ((a, b), (b, c), (c, a))
            edges[minmax(e...)] = get(edges, minmax(e...), 0) + 1
        end
        @test count(==(1), values(edges)) == (length(segments) == 1 ? only(segments) : n * minimum(segments))
        @test maximum(values(edges)) <= 2
    finally
        API.finalize()
    end
end

end
