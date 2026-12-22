module Mesh3DKernelTest
# The Delaunay kernels in Float64 and in rational coordinates, flips, and the
# insertion of single points.
include("mesh3d_common.jl")

const Q = Rational{BigInt}
rational(points) = [Q.(p) for p in points]
exact_mesh(points, cells) = Mesh(stack(Float64.(collect(p)) for p in points); tets=Int32.(stack(collect.(cells))))
cells(m) = Set(Set(Tuple(m.coords[:, v]) for v in t) for t in eachcol(m.tets))
const TET = Float64[0 1 0 0; 0 0 1 0; 0 0 0 1]
tetrahedron(scale=1.0; tags...) = Mesh(TET .* scale; tets=reshape(Int32[1, 2, 3, 4], 4, 1), tags...)

@testset "random points" begin
    next = uniform(0x9E3779B97F4A7C16)
    for n in (8, 13, 19, 60)
        x, y, z = cloud(next, n)
        T = delaunay3d(x, y, z; rng_seed=1)
        @test check_consistency3(T)[1]
        @test is_delaunay3(T) == (true, 0)
        m = to_mesh3(T)
        @test validate(m).ok
        @test euler_characteristic(m) == 1      # a ball
        @test boundary_euler(m) == 2            # and its sphere
        @test mesh_crc(m).sha == mesh_crc(to_mesh3(delaunay3d(x, y, z; rng_seed=99))).sha
        # The other kernel finds the same tetrahedra: they are unique here.
        points = rational(zip(x, y, z))
        tets = delaunay3d_exact(points)
        @test is_delaunay_exact(points, tets) == (true, 0)
        @test cells(exact_mesh(points, tets)) == cells(to_mesh3(delaunay3d(x, y, z)))
    end
end

@testset "points on common spheres and planes" begin
    grid(xs, ys, zs) = vec([(x, y, z) for x in xs, y in ys, z in zs])
    # Coordinates that differ by rounding, layers of many points in one plane, and a
    # lattice, at sizes where the products of the coordinates over- or underflow.
    next = uniform(0x2545F4914F6CDD1D)
    layers = [(next(), next(), k % 4 / 3) for k in 1:300]
    for (points, expected) in ((grid(0:1, 0:1, 0:1), 1), (grid(0:2/3:2, 0:3/4:3, 0:1/2:1), 6),
            (grid(0:4, 0:4, 0:4), 64), (layers, nothing)), size in (1.0, 2.0^-200, 2.0^300)
        x, y, z = (size .* Float64.(getindex.(points, k)) for k in 1:3)
        T = delaunay3d(x, y, z)
        @test check_consistency3(T)[1]
        @test is_delaunay3(T)[1]
        m = to_mesh3(T)
        @test nnodes(m) == length(points)
        # The rule that decides ties leaves one answer, whatever the order.
        @test cells(m) == cells(to_mesh3(delaunay3d(x, y, z; rng_seed=7)))
        size == 1 && expected !== nothing && check(m, expected)
    end
    points = rational(grid(0:2, 0:2, 0:2))
    tets = delaunay3d_exact(points)
    @test is_delaunay_exact(points, tets) == (true, 0)
    check(exact_mesh(points, tets), 8)
    # Points on a line, on a plane, or one point: no tetrahedron.
    for points in ([(0.0, 0.0, 0.0), (1.0, 1.0, 1.0), (2.0, 2.0, 2.0)], [(0.0, 0.0, 0.0)],
            [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (1.0, 1.0, 0.0)])
        @test ntets(to_mesh3(delaunay3d((getindex.(points, k) for k in 1:3)...))) == 0
    end
end

@testset "flat tetrahedra and points far from the origin" begin
    for aspect in (20, 1_000, 1_000_000)
        points = rational([(0, 0, 0), (aspect, 0, 0), (0, aspect, 0), (aspect // 2, aspect // 2, 1)])
        tets = delaunay3d_exact(points)
        @test Set.(tets) == [Set(1:4)]
        @test is_delaunay_exact(points, tets) == (true, 0)
    end
    next = uniform(20260813)
    points = [ntuple(_ -> Q(next()) + 56 * big(10)^13, 3) for _ in 1:40]
    @test is_delaunay_exact(points, delaunay3d_exact(points)) == (true, 0)
end

@testset "location on a fine cylinder stays fast" begin
    # Walks across the whole mesh once made this quadratic: 300 s.
    pin = cylinder_surface((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), 0.8, 159.0; nθ=12, nz=16)
    clock() = ccall(:clock, Clong, ()) / (Sys.iswindows() ? 1e3 : 1e6)      # processor time
    start = clock()
    T = delaunay3d(collect.(eachrow(pin.coords))...)
    @test clock() - start < 60
    @test ntets_live(T) > nnodes(pin)
end

@testset "is_delaunay_exact finds what is wrong" begin
    points = rational(eachcol(TET) .|> Tuple)
    @test is_delaunay_exact(points, [(1, 3, 4, 2)]) == (true, 0)
    for tets in (NTuple{4,Int}[], [(1, 2, 3, 4), (1, 2, 3, 4)], [(1, 1, 3, 4)], [(1, 2, 3, 5)], [(1, 2, true, 4)])
        @test is_delaunay_exact(points, tets) == (false, 1)
    end
    pinched = [points; rational([(-1, 0, 0), (0, -1, 0), (0, 0, -1)])]
    @test is_delaunay_exact(pinched, [(1, 2, 3, 4), (1, 5, 7, 6)]) == (false, 1)
end

@testset "flips" begin
    next = uniform(0x999)
    T = delaunay3d(cloud(next, 40)...; rng_seed=1)
    before = to_mesh3(T)
    count, size = ntets_live(T), volume(before)
    # The first face that can be flipped, and back.
    found = false
    for t in eachindex(T.alive), k in 1:4
        T.alive[t] && !Mesh3D._is_ghost_tet(T, t) || continue
        other = Mesh3D._nbr(T, t, k)
        other != 0 && !Mesh3D._is_ghost_tet(T, other) || continue
        ends = Mesh3D._vert(T, t, k), Mesh3D._vert(T, other, Mesh3D._nslot(T, other, t))
        flip23!(T, t, k) || continue
        found = true
        @test check_consistency3(T)[1]
        @test ntets_live(T) == count + 1
        @test volume(to_mesh3(T)) ≈ size rtol=1e-9
        ring = tets_around_edge(T, ends...)
        @test length(ring) == 3
        @test flip32!(T, ends..., ring)
        break
    end
    @test found
    @test check_consistency3(T)[1]
    @test cells(to_mesh3(T)) == cells(before)

    T = delaunay3d(cloud(uniform(0xABCDEF), 300)...; rng_seed=1)
    before = to_mesh3(T)
    @test optimize_flips!(T; passes=6) > 0
    @test check_consistency3(T)[1]
    after = to_mesh3(T)
    @test validate(after).ok
    @test volume(after) ≈ volume(before) rtol=1e-9
    old, new = mesh_quality(before), mesh_quality(after)
    @test new.min_dihedral_deg >= old.min_dihedral_deg - 1e-9
    @test new.n_slivers < old.n_slivers
    @test new.mean_dihedral_deg > old.mean_dihedral_deg
end

@testset "insert_steiner3 at scale $scale" for scale in (1.0, 1e-9, 1e-15)
    source = tetrahedron(scale; tet_tag=Int32[7])
    for d in (0.2scale, 1e-13scale), (point, count) in (((d, d, d), 4), ((d, d, 0.0), 3), ((d, 0.0, 0.0), 2))
        m, id = insert_steiner3(source, point)
        @test (id, ntets(m)) == (5, count)
        @test Tuple(m.coords[:, 5]) == point
        @test all(==(7), m.tet_tag)
        @test validate(m).ok
        @test volume(m) ≈ volume(source) rtol=1e-12
    end
    @test insert_steiner3(source, (0.0, 0.0, 0.0)) === (source, 1)
    @test source.coords == TET .* scale
    for point in ((2scale, 2scale, 2scale), (-1e-13scale, 1e-13scale, 1e-13scale), (0.1, 0.2), (true, 0.0, 0.0), (0.0, 0.0, Inf))
        @test_throws ArgumentError insert_steiner3(source, point)
    end
end

@testset "refused input" begin
    x, y, z = eachrow(TET) .|> collect
    T = delaunay3d(x, y, z)
    @test ntets(to_mesh3(T)) == 1
    points = rational(eachcol(TET) .|> Tuple)
    @test delaunay3d_exact(view(points, :)) == delaunay3d_exact([Rational{Int}.(p) for p in points]) == [(1, 3, 4, 2)]
    for refused in (
            () -> Triangulation3([0.0], [0.0, 1.0], [0.0]),
            () -> delaunay3d(x, y, [0.0, 0.0, 0.0, NaN]),
            () -> delaunay3d(x, y, z; rng_seed=-1),
            () -> delaunay3d(x, y, z; rng_seed=true),
            () -> to_mesh3(T; keep=Bool[]),
            () -> optimize_flips!(T; passes=-1),
            () -> optimize_flips!(T; passes=big(typemax(Int)) + 1),
            () -> tets_around_edge(T, 1, 1),
            () -> insert_steiner3(Mesh(TET .* [1, 1, 0]; tets=reshape(Int32[1, 2, 3, 4], 4, 1)), (0.1, 0.1, 0.0)),
            () -> delaunay3d_exact(Tuple(points)),
            () -> delaunay3d_exact(eachcol(TET) .|> Tuple),
            () -> delaunay3d_exact(Any[(false, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]),
            () -> delaunay3d_exact(points; max_points=true),
            () -> delaunay3d_exact(points; max_points=3),
            () -> delaunay3d_exact(points; max_tets=0),
            () -> delaunay3d_exact(points; max_work_tets=1),
            () -> delaunay3d_exact(points; max_predicate_tests=1),
            () -> is_delaunay_exact(points, [(1, 3, 4, 2)]; max_points=3),
            () -> is_delaunay_exact(points, [(1, 3, 4, 2)]; max_tets=0))
        @test_throws ArgumentError refused()
    end
end

end
