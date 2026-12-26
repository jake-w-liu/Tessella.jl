# `model.occ.add_surface_loop` (with `sewing`), `add_volume` and `heal_shapes`
# against Gmsh 4.15.2 (`ShapeFix_Shell`, `ShapeFix_Solid`).
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
counts() = (occ.synchronize(); [length(A.model.get_entities(d)) for d in 0:3])
mass(d, t) = occ.get_mass(d, t)
signed(v) = last.(A.model.get_boundary([(3, v)], false, true))
model() = A._with_model(identity)
# six faces of a unit cube at x, wound outwards, that share nothing
function loose_cube(x=0)
    quads = (((0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)), ((0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)),
             ((0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)), ((0, 1, 0), (0, 1, 1), (1, 1, 1), (1, 1, 0)),
             ((0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 0)), ((1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)))
    return map(collect(quads)) do Q
        p = [occ.add_point(a + x, b, c) for (a, b, c) in Q]
        occ.add_plane_surface([occ.add_wire([occ.add_line(p[i], p[mod1(i + 1, 4)]) for i in 1:4])])
    end
end

@testset "shells and volumes: tags and errors" begin
    fresh()
    f = [occ.add_rectangle(0, 0, z, 1, 1) for z in 0:1]
    @test occ.add_surface_loop(f) == 1                      # faces need not touch
    for _ in 1:2                                            # synchronizing twice adds nothing
        occ.synchronize()
        @test model().surface_loops == Dict(1 => f)
    end
    @test occ.add_surface_loop(Int[]) == 2 && occ.add_surface_loop(Int[]; sewing=true) == 3
    @test occ.add_surface_loop([1]; tag=5) == 5
    occ.add_box(3, 0, 0, 4, 4, 4; tag=1); occ.add_box(4, 1, 1, 2, 2, 2; tag=2)
    @test occ.add_volume([6, 7]) == 3 && occ.add_volume([7, 6]) == 4
    @test occ.add_volume(Int[]) == 5 && occ.add_volume([6]; tag=8) == 8
    occ.synchronize()
    @test [occ.get_surface_loops(v)[1] for v in 3:5] == [[6, 7], [7, 6], []]        # the outer shell first
    @test isempty(model().volumes[5])
    state() = (occ.get_entities(), [occ.get_max_tag(d) for d in -2:3])
    before = state()
    for (message, call) in (
            ("unknown OCC Surface[-1]", () -> occ.add_surface_loop([-1])), ("unknown OCC Surface[77]", () -> occ.add_surface_loop([1, 77])),
            ("unknown OCC Surface[77]", () -> occ.add_surface_loop([1, 77]; sewing=true)),
            ("sewing must be true or false", () -> occ.add_surface_loop([1]; sewing="yes")),
            ("OCC Surface Loop[5] already exists", () -> occ.add_surface_loop([1]; tag=5)),
            ("unknown OCC Surface Loop[42]", () -> occ.add_volume([6, 42])),
            ("OCC Volume[8] already exists", () -> occ.add_volume([6]; tag=8)))
        @test_throws message call()
        @test state() == before
    end
end

# ShapeFix_Shell joins the faces in shell order, each new one the first listed
# that shares an edge with those placed; ShapeFix_Solid turns the outer shell
# outwards and cavities inwards. Rebuilt from [6..1] a box measured -2.
@testset "orientation of the shells $loops" for (build, loops, boundary, volume, inertia) in (
        (() -> occ.add_box(0, 0, 0, 1, 2, 3), [[1, 2, 3, 4, 5, 6]], [-1, -3, 2, 4, -5, 6], 6, [6.5, 5, 2.5]),
        (() -> occ.add_box(0, 0, 0, 1, 2, 3), [[6, 5, 4, 3, 2, 1]], [6, 4, -5, -3, 2, -1], 6, [6.5, 5, 2.5]),
        (() -> occ.add_box(0, 0, 0, 1, 2, 3), [[3, 5, 1, 6, 2, 4]], [-3, -5, -1, 6, 2, 4], 6, [6.5, 5, 2.5]),
        (() -> occ.add_cylinder(0, 0, 0, 0, 0, 2, 1), [[3, 2, 1]], [-3, 1, 2], 2π, [7π / 6, 7π / 6, π]),
        (() -> occ.add_cylinder(0, 0, 5, 0, 0, 2, 1), [[1, 2, 3]], [1, 2, -3], 2π, [7π / 6, 7π / 6, π]),
        (() -> (occ.add_box(0, 0, 0, 4, 4, 4); occ.add_sphere(2, 2, 2, 1)), [[6, 5, 4, 3, 2, 1], [7]],
            [6, 4, -5, -3, 2, -1, -7], 64 - 4π / 3, fill(512 / 3 - 8π / 15, 3)),
        # Gmsh binds faces 3 and 5 again as 8 and 9
        (() -> occ.cut([(3, occ.add_box(0, 0, 0, 4, 4, 2))], [(3, occ.add_cylinder(2, 2, -1, 0, 0, 4, 0.8))]),
            [[7, 6, 5, 4, 3, 2, 1]], [-7, -5, 6, 4, 3, -2, -1], 32 - 1.28π, nothing))
    fresh()
    build(); occ.synchronize()
    shells = [occ.add_surface_loop(l) for l in loops]
    occ.synchronize()                        # a loop keeps its tag when the volume turns it
    v = occ.add_volume(shells); occ.synchronize()
    @test signed(v) == boundary && model().volumes[v] == shells
    @test mass(3, v) ≈ volume rtol = 1e-12
    inertia === nothing || @test occ.get_matrix_of_inertia(3, v)[[1, 5, 9]] ≈ inertia rtol = 1e-8
    inertia === nothing || continue
    A.model.remove_entities([(3, 1)])
    A.option("Mesh.MeshSizeMax", 1.5); A.mesh.generate(3)
    @test A.mesh.get_elements(3, v)[1] == [4]
end

# Faces, edges and vertices of a shell that lost them take fresh tags in
# explorer order, synchronized in between or not.
@testset "a volume on a detached shell" begin
    for sync in (false, true)
        fresh()
        occ.add_box(0, 0, 0, 1, 1, 1)
        occ.remove([(2, 1)])                 # a face in use stays
        @test (2, 1) in occ.get_entities()
        occ.synchronize()
        occ.remove([(3, 1)]); occ.remove([(2, 1), (2, 3), (2, 5)], true)
        sync && occ.synchronize()
        occ.add_volume([1]); occ.synchronize()
        @test signed(1) == [-7, 2, -8, 4, -9, 6]
        @test A.model.get_value(0, 9, Float64[]) == [0, 0, 0]
        @test [last.(A.model.get_boundary([(1, c)], false, true)) for c in 13:15] == [[9, 1], [9, 4], [9, 6]]
        @test mass(3, 1) ≈ 1 rtol = 1e-12
        occ.remove([(3, 1)], true); occ.synchronize()
        @test isempty(model().volumes) && isempty(model().surface_loops)
    end
    fresh()
    occ.add_cylinder(0, 0, 0, 0, 0, 2, 1); occ.synchronize()
    occ.remove([(3, 1)]); occ.remove([(2, 1), (2, 2)], true)
    occ.add_volume([1]); occ.synchronize()
    @test signed(1) == [4, 5, -3]
    @test mass(3, 1) ≈ 2π rtol = 1e-12
    # running out of curve tags half-way leaves the shell as it was
    occ.remove([(3, 1)]); occ.remove([(2, 4), (2, 5)], true)
    occ.set_max_tag(1, typemax(Int32) - 1)
    before = occ.get_entities()
    @test_throws ArgumentError occ.add_volume([1])
    @test occ.get_entities() == before
end

@testset "sewing" begin
    fresh()
    faces = loose_cube(); before = counts()
    shell = occ.add_surface_loop(faces; sewing=true)
    @test counts() - before == [8, 12, 6, 0]              # welded copies
    v = occ.add_volume([shell]); occ.synchronize()
    @test mass(3, v) ≈ 1 atol = 1e-12
    @test collect(occ.get_center_of_mass(3, v)) ≈ [0.5, 0.5, 0.5] atol = 1e-12
    edges = [c for f in signed(v) for c in A.model.get_adjacencies(2, abs(f))[2]]
    @test length(edges) == 24 && all(count(==(c), edges) == 2 for c in edges)
    A.option("Mesh.MeshSizeMax", 1); A.mesh.generate(3)
    @test A.mesh.get_elements(3, v)[1] == [4]
    # a sphere's face already shares its seam: only the shell is new
    fresh()
    occ.add_sphere(0, 0, 0, 1); before = occ.get_entities()
    shell = occ.add_surface_loop([1]; sewing=true); occ.synchronize()
    @test occ.get_entities() == before && model().surface_loops[shell] == [1]
    # along a closed edge; the mirrored cylinder's frame is left-handed
    fresh()
    occ.add_cylinder(0, 0, 0, 0, 0, 1, 0.5); occ.synchronize()
    lateral = only(t for (_, t) in occ.get_entities(2) if A.model.get_type(2, t) == "Cylinder")
    twin = occ.copy([(2, lateral)]); occ.mirror(twin, 0, 0, 1, 0)
    shell = occ.add_surface_loop([lateral, twin[1][2]]; sewing=true); occ.synchronize()
    sewn = model().surface_loops[shell]
    @test sign.(sewn) == [1, -1]
    @test length(intersect((A.model.get_adjacencies(2, abs(f))[2] for f in sewn)...)) == 1
    for f in abs.(sewn), c in A.model.get_adjacencies(2, f)[2], x in (0, 0.37, 1), side in (0, 1)
        lo, hi = only.(A.model.get_parametrization_bounds(1, c)); t = [lo + x * (hi - lo)]
        @test A.model.get_value(2, f, A.model.reparametrize_on_surface(1, c, t, f, side)) ≈ A.model.get_value(1, c, t) atol = 1e-6
    end
end

@testset "heal_shapes" begin
    fresh()
    faces = loose_cube()
    @test_throws "unknown" occ.heal_shapes([(2, 99999)])
    bound() = [length(occ.get_entities(d)) for d in 0:3]
    @test bound() == [24, 24, 6, 0]
    @test occ.heal_shapes([(2, f) for f in faces]; fixSmallEdges=false, sewFaces=false)[1:6] == [(2, f) for f in 1:6]
    @test bound() == [8, 24, 6, 0]                        # welding vertices joins no edges
    @test occ.heal_shapes([(2, f) for f in faces]; makeSolids=false)[1] == (2, 1)
    @test counts() == [8, 12, 6, 0]
    healed = occ.heal_shapes()                            # the closed shell becomes a Volume
    @test counts() == [8, 12, 6, 1] && healed[1] == (3, 1) && length(healed) == 27
    v = 1
    @test mass(3, v) ≈ 1 atol = 1e-12
    @test occ.heal_shapes() == healed                     # nothing is left to heal
    @test collect(occ.get_center_of_mass(3, v)) ≈ [0.5, 0.5, 0.5] atol = 1e-12
end

@testset "heal_shapes joins curved borders" begin
    # examples/api/bspline_bezier_patches.py: two patches with one border, which the
    # second one runs along or against, or with other parameters. The control points go.
    patch(side, rows) = occ.add_bezier_surface([occ.add_point(side * x, y, 0.3y * (x == 0) + 0.5(x == 2 && y == 2))
        for y in rows for x in 0:4], 5)
    for rows in (0:3, 3:-1:0), stretched in (false, true)
        fresh()
        patch(1, 0:3)
        other = patch(-1, rows)
        stretched && occ.convert_to_nurbs([(2, other)])
        healed = occ.heal_shapes()
        @test counts() == [6, 7, 2, 0] && length(healed) == 15
        shared = only(e for (_, e) in A.model.get_entities(1) if length(A.model.get_adjacencies(1, e)[1]) == 2)
        @test mass(1, shared) ≈ sqrt(9 + 0.81) rtol = 1e-9
        @test [mass(2, 1), mass(2, other)] ≈ [12.2586202, 12.2586202] rtol = 1e-7
        for f in (1, other), t in (0.1, 0.8)
            lo, hi = only.(A.model.get_parametrization_bounds(1, shared)); s = [lo + t * (hi - lo)]
            @test A.model.get_value(2, f, A.model.reparametrize_on_surface(1, shared, s, f)) ≈ A.model.get_value(1, shared, s) atol = 1e-9
        end
        A.option("Mesh.MeshSizeMax", 0.4); A.mesh.generate(2)
        nodes = [Set(reduce(vcat, A.mesh.get_elements(2, f)[3])) for f in (1, other)]
        @test Set(A.mesh.get_nodes(1, shared, true)[1]) == intersect(nodes...)
    end
end
