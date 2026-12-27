# Booleans of crossing cylinders, and of a cylinder and a ball at its wall:
# equal, nearly equal and different radii, from micrometres to metres, near
# and far from the origin. Volumes are closed forms or integrals to 1e-15,
# counts and tags Gmsh 4.15.2's.
const A = Tessella.API
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
counts() = [length(A.model.get_entities(d)) for d in 0:3]
mass(d, t) = occ.get_mass(d, t)
masses(out) = [mass(e...) for e in out]
V(t...) = [(3, x) for x in t]
cylinder(x...) = (3, occ.add_cylinder(x...))
function boolean(op, objects, tools=[]; o...)
    result = getproperty(occ, op)(objects, tools; o...); occ.synchronize()
    return result
end
# but for the point at a pole
function closed(solid)
    open = A.model.get_boundary(A.model.get_boundary([solid], false, true, false), true, true, false)
    return all(e -> mass(1, abs(e[2])) < 1e-12, open)
end
simpson(f, a, b, n=4000) = (h = (b - a) / n; h / 3 * sum((i in (0, n) ? 1 : isodd(i) ? 4 : 2) * f(a + i * h) for i in 0:n))
# the common part of two crossing cylinders of radii R ≥ r; 16r³/3 when equal
common(R, r) = 8 * simpson(t -> sqrt(R^2 - r^2 * sin(t)^2) * r^2 * cos(t)^2, 0, π / 2)

# boolean.geo: the section is two ellipses which cross where the cylinders
# touch, each with a vertex at its own origin.
@testset "equal radii" begin
    r, L = 0.98, 5.6
    rod, two, three = π * r^2 * L, 16r^3 / 3, 8 * (2 - sqrt(2)) * r^3
    rods() = (fresh(); occ.add_cylinder(-L / 2, 0, 0, L, 0, 0, r; tag=4); occ.add_cylinder(0, -L / 2, 0, 0, L, 0, r; tag=5); occ.add_cylinder(0, 0, -L / 2, 0, 0, L, r; tag=6))
    rods()
    @test boolean(:fuse, V(4), V(5); tag=7)[1] == V(7)
    @test mass(3, 7) ≈ 2rod - two rtol = 1e-8
    occ.remove(V(6), true); occ.synchronize()
    @test counts() == [8, 14, 8, 1]
    rods(); occ.remove(V(6), true)
    out, images = boolean(:fragment, V(4), V(5))
    @test images == [V(1, 2, 3), V(4, 2, 5)] && counts() == [8, 14, 12, 5]
    @test masses(out) ≈ [t == 2 ? two : (rod - two) / 2 for (_, t) in out] rtol = 1e-8
    rods()
    boolean(:fuse, V(4), V(5, 6); tag=7)
    @test mass(3, 7) ≈ 3rod - 3two + three rtol = 1e-8
    # minus this cross, a box face around a cylinder is an annulus; Gmsh's volume
    occ.add_box(-1.4, -1.4, -1.4, 2.8, 2.8, 2.8; tag=1); occ.add_sphere(0, 0, 0, 1.75; tag=2)
    boolean(:intersect, V(1), V(2); tag=3)
    @test boolean(:cut, V(3), V(7); tag=8)[1] == V(8)
    @test mass(3, 8) ≈ 3.98182885452 rtol = 1e-6
end

@testset "different radii" begin
    for (op, volume, n) in ((:fuse, π / 2 + 0.18π - common(0.5, 0.3), [7, 11, 7, 1]), (:cut, π / 2 - common(0.5, 0.3), [5, 8, 4, 1]), (:intersect, common(0.5, 0.3), [3, 5, 4, 1]))
        fresh()
        out, _ = boolean(op, [cylinder(0, 0, 0, 0, 0, 2, 0.5)], [cylinder(-1, 0, 1, 2, 0, 0, 0.3)])
        @test length(out) == 1 && closed(out[1])
        @test counts() == n
        @test masses(out) ≈ [volume] atol = 2e-6
    end
    # each face has one pcurve per side of its seam; Gmsh's measures
    fresh()
    occ.add_cylinder(0, 0, 0, 0, 0, 1, 0.3); occ.add_cylinder(0.2, 0, 0, 0, 1, 0, 0.3)
    @test boolean(:fuse, V(1), V(2); tag=3) == (V(3), [[], []])
    @test counts() == [7, 11, 6, 1] && closed((3, 3))
    @test mass(3, 3) ≈ 0.5411659937831585 rtol = 2e-7
    @test collect(occ.get_center_of_mass(3, 3)) ≈ [0.0999999868, 0.2553812701, 0.2553813159] atol = 2e-7
    xy, yz = 0.01418794, 0.03569996
    @test occ.get_matrix_of_inertia(3, 3) ≈ [0.12948927, -xy, xy, -xy, 0.08288800, yz, xy, yz, 0.08288801] atol = 2e-7
    for (_, f) in A.model.get_entities(2), c in A.model.get_adjacencies(2, f)[2], side in (0, 1)
        lo, hi = only.(A.model.get_parametrization_bounds(1, c))
        t = collect(range(lo, hi; length=5))
        uv = A.model.reparametrize_on_surface(1, c, t, f, side)
        @test A.model.get_value(2, f, uv) ≈ A.model.get_value(1, c, t) atol = 1e-7
    end
end

# A rod of radius R and length 6r along y with a branch of radius r and length
# 3r from its axis. Tolerances once grew with the distance from the origin.
function tee(R, r, o; reversed=false)
    fresh()
    body, branch = cylinder(o, o - 3r, o, 0, 6r, 0, R), cylinder(o, o, o, 0, 0, 3r, r)
    return reversed ? boolean(:fuse, [branch], [body]) : boolean(:fuse, [body], [branch])
end
tee_volume(R, r) = 6r * π * R^2 + 3r * π * r^2 - common(R, r) / 2
@testset "a tee of equal radii $r at $o" for (r, o, reversed) in
        ((0.3, 0, false), (0.3, 100, true), (3e-4, 1, true), (3e-5, 13.37, false), (3e-6, 0, true), (3e-6, 100, false))
    out, images = tee(r, r, o; reversed)
    @test out == V(1) && images == (reversed ? [[], V(1)] : [V(1), []]) && counts() == [7, 10, 5, 1]
    @test mass(3, 1) ≈ (9π - 8 / 3) * r^3 rtol = 5e-7
    # the first moment of the branch above the rod is ∫(r²-x²)^(3/2)dx = 3πr⁴/8 less
    c = o + (4.5π - 3π / 8) * r / (9π - 8 / 3)
    @test collect(occ.get_center_of_mass(3, 1)) ≈ [o, o, c] atol = max(1e-9r, 16eps(Float64(o)))
end
@testset "a tee of radii $R and $r at $o" for (R, r, o, tol) in ((3e-4 * 1.5, 3e-4, 0, 1e-8), (3e-6 * 1.01, 3e-6, 0, 1e-8),
        (3e-6 * (1 + 1e-7), 3e-6, 0, 1e-8), (3e-6 * (1 + 1e-7), 3e-6, 100, 5e-7), (3e-6 * 1.001, 3e-6, 100, 1e-7), (3e-6 * 1.01, 3e-6, 100, 1e-7), (3e-6 * 1.1, 3e-6, 100, 1e-7), (3e-6 * 1.5, 3e-6, 100, 1e-7),
        (3e-3 * (1 + 1e-12), 3e-3, 0, 1e-9), (3e-3 * (1 + 1e-7), 3e-3, 0, 1e-8), (3e-3 * (1 + 1e-7), 3e-3, 100, 1e-8),
        (3e-3 * (1 + 1e-4), 3e-3, 0, 1e-8), (3e-3 * (1 + 1e-4), 3e-3, 100, 1e-8))
    out, _ = tee(R, r, o)
    @test length(out) == 1 && closed(out[1])
    @test masses(out) ≈ [tee_volume(R, r)] rtol = tol
end
@testset "nearly touching sections are refused" for (R, r, o) in ((3e-3 * (1 + 1e-8), 3e-3, 0), (3e-6 * (1 + 1e-8), 3e-6, 0), (3e-6 * (1 + 1e-8), 3e-6, 1))
    fresh()
    body, branch = cylinder(o, o - 3r, o, 0, 6r, 0, R), cylinder(o, o, o, 0, 0, 3r, r)
    before = deepcopy(A._with_model(m -> m.occ_kernel))
    @test_throws ["radii $R and $r cross", "nearly touch"] occ.fuse([body], [branch])
    @test A._with_model(m -> m.occ_kernel) == before
end

# The second leg imprints the elbow's two quarter ellipses on a new cylinder;
# level roots along them gave 18 points. Gmsh has 8 points and 4 quarters; a
# turned pair of legs has the branch's seam inside one of them.
@testset "an elbow (r = $r, at $o, turned by $angle) made a tee" for (r, o, angle, reversed) in
        ((0.002, 0, 0, false), (3e-6, 100, 0, true), (3e-6, 0, 5, true), (3e-6, 100, 5, false), (3e-6, 0, 15, false), (3e-6, 100, 15, true))
    fresh()
    d = 3r .* (sind(angle), cosd(angle))
    elbow, _ = boolean(:fuse, [cylinder(o, o, o, -d[1], -d[2], 0, r)], [cylinder(o, o, o, 0, 0, 3r, r)])
    @test masses(elbow) ≈ [6π * r^3 - common(r, r) / 4] rtol = 5e-7
    leg = [cylinder(o, o, o, d..., 0, r)]
    out, _ = reversed ? boolean(:fuse, leg, elbow) : boolean(:fuse, elbow, leg)
    @test counts()[1] == 8 && closed(only(out))
    @test masses(out) ≈ [(9π - 8 / 3) * r^3] rtol = 5e-8
    @test all(>(0), masses(A.model.get_entities(1)))
    arcs = sort(masses(filter(c -> A.model.get_type(c...) == "Ellipse", A.model.get_entities(1))))
    quarter = 1.91009889451875r                        # of semi-axes √2r and r
    angle == 0 || (arcs = [arcs[1] + arcs[2]; arcs[3:end]])
    @test arcs ≈ fill(quarter, 4) rtol = 1e-8
end

@testset "a tee inside a tee" begin
    fresh()
    junctions = map(((0.001, 0.006), (0.0003, 0.005))) do (r, h)
        only(boolean(:fuse, [cylinder(0, -0.003, 0, 0, h, 0, r)], [cylinder(0, 0, 0, 0, 0, 0.003, r)])[1])
    end
    out, _ = boolean(:fragment, collect(junctions))
    total, pin = π * 0.001^2 * 0.009 - 8 * 0.001^3 / 3, π * 0.0003^2 * 0.008 - 8 * 0.0003^3 / 3
    @test sort(masses(out)) ≈ [pin, total - pin] rtol = 5e-7
    annulus = π * (0.001^2 - 0.0003^2)                 # at the two common ends
    @test count(f -> isapprox(mass(f...), annulus; rtol=1e-7), occ.get_entities(2)) == 2
    # a right-angled trace of 15 × 2 µm
    fresh(); w, t = 15e-6, 2e-6
    out, _ = boolean(:fuse, [(3, occ.add_box(-w / 2, 0, -t / 2, w, 5w, t))], [(3, occ.add_box(0, -w / 2, -t / 2, 10w, w, t))])
    @test masses(out) ≈ [(15 - 1 / 4) * t * w^2] rtol = 1e-8
end

# `cylinder` and `ball` scaled by s and moved by o along each axis
function rod_and_ball(op, rod, ball, s, o)
    fresh()
    move(x) = o .+ s .* x
    return boolean(op, [cylinder(move(rod[1:3])..., (s .* rod[4:7])...)], [(3, occ.add_sphere(move(ball[1:3])..., s * ball[4]))])[1]
end
const ROD = (0, 0, 0, 0, 0, 1, 0.3)
const cap, slab, short = 2π * 0.1^3 / 3, π * 0.1^3 * 11 / 24, π * 0.1^2
# The ball's part outside the wall is ∫(πs² - lens(0.3, s, d))dz to 30 digits.
@testset "$op: a ball at a cylinder's wall (scale $s, at $o)" for (op, ball, s, o, volume, n, tol) in (
        (:fuse, (0.25, 0, 0.5, 0.1), 1, 0, 0.28348235080967839, [5, 7, 4, 1], 3e-8), (:fuse, (0.25, 0, 0.5, 0.1), 1, 1000, 0.28348235080967839, [5, 7, 4, 1], 3e-8),
        (:fuse, (0.25, 0, 0.5, 0.1), 1e-3, 100, 0.28348235080967839, [5, 7, 4, 1], 3e-8), (:fuse, (0.25, 0, 0.5, 0.1), 1e-3, 1000, 0.28348235080967839, [5, 7, 4, 1], 3e-8),
        # through both poles, where the longitude jumps by π; Gmsh splits them
        # once more on the rebuilt face
        (:fuse, (0.3, 0, 0.5, 0.1), 1, 0, 0.284968939022972755, [4, 10, 4, 1], 3e-7), (:fuse, (0.3, 0, 0.5, 0.1), 1, 100, 0.284968939022972755, [4, 10, 4, 1], 3e-7),
        (:cut, (0.3, 0, 0.5, 0.1), 1, 0, 0.280780148818186364, [4, 8, 4, 1], 3e-7), (:cut, (0.3, 0, 0.5, 0.1), 1, 100, 0.280780148818186364, [4, 8, 4, 1], 3e-7),
        (:intersect, (0.3, 0, 0.5, 0.1), 1, 0, 0.00196319000489502734, [2, 5, 3, 1], 3e-7), (:intersect, (0.3, 0, 0.5, 0.1), 1, 100, 0.00196319000489502734, [2, 5, 3, 1], 3e-7))
    out = rod_and_ball(op, ROD, ball, s, o)
    @test out == V(1) && counts() == n && closed(out[1])
    @test masses(out) ≈ [volume * s^3] rtol = tol
end
# The wall of a rod starting at the equator contains just one pole.
# Its infinite extension contains the other one. In polar coordinates
# the overlap spans 0 ≤ ρ ≤ 2r cos(θ) and 0 ≤ |z| ≤ sqrt(1 - ρ²).
@testset "a rod through one pole, height $h" for h in (2, -2)
    fresh()
    r = 0.3
    overlap = simpson(θ -> (1 - (1 - (2r * cos(θ))^2)^(3/2)) / 3, -π/2, π/2)
    out, _ = boolean(:fuse, [(3, occ.add_sphere(0, 0, 0, 1))], [cylinder(r, 0, 0, 0, 0, h, r)])
    @test masses(out) ≈ [4π / 3 + π * r^2 * abs(h) - overlap] atol = 1e-9
    @test closed(only(out))
    crossing = [e for (_, e) in occ.get_entities(1) if A.model.get_type(1, e) == "BSpline"]
    made = occ.fillet([last(only(out))], crossing, [0.06])
    occ.synchronize()
    @test masses(made) ≈ [4.492450573] atol = 1e-6  # Gmsh
    @test closed(only(made))
end

# A ball of the cylinder's radius on its axis touches the wall in a circle.
@testset "a ball centred on the axis of $rod, at $o" for (rod, z, volumes, n) in (
        ((0, 0, 0, 0, 0, 1, 0.1), (0, 0, 1), (cap, short - cap, short + cap), ([2, 3, 2, 1], [3, 5, 3, 1], [3, 5, 3, 1])),
        ((0, 0, 0, 0, 0, 1, 0.1), (0, 0, 0), (cap, short - cap, short + cap), ([2, 3, 2, 1], [3, 5, 3, 1], [3, 5, 3, 1])),
        ((0, 0, 0, 1, 0, 0, 0.1), (1, 0, 0), (cap, short - cap, short + cap), ([2, 4, 2, 1], [3, 6, 3, 1], nothing)),
        ((0, 0, 0, 0, 0, 0.05, 0.1), (0, 0, 0.05), (slab, 0.05short - slab, 0.05short + 2cap - slab), ([2, 3, 3, 1], [3, 5, 3, 1], [5, 8, 4, 1]))), o in (0, 100)
    for (op, volume, k) in zip((:intersect, :cut, :fuse), volumes, n)
        out = rod_and_ball(op, rod, (z..., 0.1), 1, o)
        @test length(out) == 1
        @test masses(out) ≈ [volume] rtol = 1e-9
        k === nothing || @test counts() == k
    end
end

# A closed section starts where OpenCASCADE's walk over the angle of one
# surface starts: on its seam, or where that angle turns. Gmsh's points; the
# marching start would leave a needle triangle there.
@testset "first point of a section: $name" for (name, a, b, n, starts) in (
    ("drill through both sides", () -> cylinder(0, 0, 0, 0, 0, 2, 0.7), () -> cylinder(-2, 0, 1, 4, 0, 0, 0.4), [5, 8, 4, 1], [(-0.7, 0, 1.4)]),
    ("ball in a cylinder", () -> cylinder(0, 0, 0, 0, 0, 2, 0.5), () -> (3, occ.add_sphere(-0.35, 0.05, 1, 0.3)), [5, 7, 4, 1], [(-0.357155, 0.349915, 1)]),
    ("ball in a cone", () -> (3, occ.add_cone(0, 0, 0, 0, 0, 1, 0.6, 0.2)), () -> (3, occ.add_sphere(-0.3, 0.05, 0.4, 0.2)), [5, 7, 4, 1], [(-0.401848, -0.112499, 0.456754)]),
    ("grazing cylinder", () -> cylinder(0, 0, 0, 0, 0, 2, 0.5), () -> cylinder(-0.6, -1, 1, 0, 2, 0, 0.3), [3, 4, 4, 1], [(-0.5, 0, 0.717157)]),
    ("grazing wide cylinder", () -> cylinder(0, 0, 0, 0, 0, 2, 0.3), () -> cylinder(-0.6, -1, 1, 0, 2, 0, 0.5), [3, 4, 4, 1], [(-0.1, -0.282843, 1)]))
    fresh()
    boolean(:cut, [a()], [b()])
    @test counts() == n
    points = [A.model.get_value(0, t, Float64[]) for (_, t) in A.model.get_entities(0)]
    @test all(q -> any(p -> isapprox(p, collect(q); atol=2e-6), points), starts)
end
