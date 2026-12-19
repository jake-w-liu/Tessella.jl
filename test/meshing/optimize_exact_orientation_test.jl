module OptimizeExactOrientationTest
# The volume optimizer orients its output cells by the exact sign of their
# volume. Gmsh's `examples/simple_geo/cone.geo` left, in Volume 2, a cell on
# four almost coplanar boundary vertices (below) whose Float64 determinant
# has the opposite sign of its exact one; orienting by the Float64 value
# inverted it and `generate(3)` stopped with "1 negatively-oriented tets".
using Test, Tessella
import Tessella.Mesh3D as M3

const POINTS = [(1.1480684567129222e-17, 0.18750000000072575, 2.4374999999978226),
                (-0.2500000000009678, 3.0615158845677945e-17, 2.2499999999970965),
                (-0.18750000000072575, 2.2961369134258444e-17, 2.4374999999978226),
                (1.5307579422838973e-17, 0.2500000000009678, 2.2499999999970965)]

@testset "optimizer output orientation is exact" begin
    coords = reduce(hcat, [collect(p) for p in POINTS])
    a, b, c, d = POINTS
    # The Float64 determinant and the exact sign disagree on this cell.
    @test Tessella.MeshTypes.tet_signed_volume(a, b, c, d) < 0
    u = b .- a; v = c .- a; w = d .- a
    @test u[1] * (v[2] * w[3] - w[2] * v[3]) - v[1] * (u[2] * w[3] - w[2] * u[3]) +
          w[1] * (u[2] * v[3] - v[2] * u[3]) > 0
    for order in ([1, 2, 3, 4], [2, 1, 3, 4])
        mesh = Tessella.Mesh(coords; tets=reshape(Int32.(order), 4, 1))
        result = M3._gmsh_optimize_tetrahedra(mesh; threshold=0.0)
        @test result.mesh.tets[:, 1] == Int32[2, 1, 3, 4]
        @test Tessella.validate(result.mesh).ok
        result = M3._netgen_optimize_tetrahedra(mesh)
        @test result.mesh.tets[:, 1] == Int32[2, 1, 3, 4]
        @test Tessella.validate(result.mesh).ok
    end
    # Native optimizers also correct the orientation of a skipped discrete
    # region when finishing the tagged assembly.
    A = Tessella.API
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.option("Mesh.Renumber", 0)
        A.model.add_discrete_entity(3, 1)
        A.mesh.add_nodes(3, 1, 1:4, vec(coords))
        A.mesh.add_elements_by_type(1, 4, [11], 1:4)
        A.mesh.optimize("Netgen")
        @test only(A.mesh.get_elements(3, 1)[3]) == [2, 1, 3, 4]
    finally
        A.finalize()
    end
end

# optimize_flips! asks for the cells around an edge, the cells on a face and
# whether a ghost cell touches an edge. Each query scanned every cell, so a
# pass was quadratic in the mesh (11,655 cells: 3.6 s for four passes); they
# now walk the vertex star and must return what the scan did, in its order.
@testset "the flip optimizer's local cell queries agree with a scan" begin
    state = Ref(UInt64(5))
    draw() = (state[] = state[] * 6364136223846793005 + 1442695040888963407; (state[] >> 11) / 2.0^53)
    xs = [draw() for _ in 1:300]; ys = [draw() for _ in 1:300]; zs = [draw() for _ in 1:300]
    T = M3.delaunay3d(xs, ys, zs; perturb=false)
    @test M3.optimize_flips!(T; passes=2) > 0
    holds(t, w) = any(k -> M3._vert(T, t, k) == w, 1:4)
    solid(t) = T.alive[t] && !M3._is_ghost_tet(T, t)
    scan(ws...) = Int32[t for t in eachindex(T.alive) if solid(t) && all(w -> holds(t, w), ws)]
    ghost(u, v) = any(t -> T.alive[t] && M3._is_ghost_tet(T, t) && holds(t, u) && holds(t, v),
                      eachindex(T.alive))
    edges = Set{NTuple{2,Int32}}(); faces = Set{NTuple{3,Int32}}()
    for t in eachindex(T.alive)
        solid(t) || continue
        vs = sort!([M3._vert(T, t, k) for k in 1:4])
        for (i, j) in ((1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)); push!(edges, (vs[i], vs[j])); end
        for skip in 1:4; push!(faces, Tuple(vs[k] for k in 1:4 if k != skip)); end
    end
    @test all(((u, v),) -> M3.tets_around_edge(T, u, v) == scan(u, v), edges)
    @test all(((u, v),) -> M3._ghost_touches_edge(T, u, v) == ghost(u, v), edges)
    @test any(((u, v),) -> ghost(u, v), edges)       # hull edges are among them
    @test all(((a, b, c),) -> M3._face_tets(T, a, b, c) == scan(a, b, c), faces)
end
end
