# Internals of the solid Booleans: section curves of two surfaces, contacts
# within rounding, trimming and wiring in a face's chart, and measures of
# faces that cover part of their surface. These states are hard or slow to
# reach through a Boolean.
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ

const X, Y, Z, O = (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0), (0.0, 0.0, 0.0)
plane(center, axis, u, v) = (occ=:plane, center=center, axis=axis, X=u, Y=v)
single(pcurve) = pcurve isa AbstractVector ? only(pcurve) : pcurve
at(section, t) = M._brep_curve_eval(section.curve, t)
lift(surface, pcurve, t) = M._brep_surface_eval(surface, M._brep_pc_eval(single(pcurve), t)...)
# Largest distances of a section from `surface` along its pcurve there, and
# from `flat`, a plane.
function gaps(section, flat, surface, pcurve; lo=0.0, hi=2π)
    ts = range(lo, hi; length=41)
    return maximum(M._b3dist(lift(surface, pcurve, t), at(section, t)) for t in ts),
        flat === nothing ? 0.0 : maximum(abs(M._b3dot(M._b3(at(section, t), flat.center), flat.axis)) for t in ts)
end

# Traced sections left plane faces without a mesh.
@testset "sections that are exact circles and ellipses" begin
    ball = (occ=:sphere, center=O, radius=1.0, axis=Z, X=X, Y=Y)
    wall = plane((0.4, 0.0, 0.0), X, Y, Z)
    section = only(M._brep_sec_plane_sphere(wall, ball, true, "test"))
    @test section.closed && section.curve.kind === :circle
    @test section.curve.r ≈ sqrt(0.84) rtol = 1e-14
    @test haskey(single(section.pcA), :circ2d) && haskey(single(section.pcB), :per2d)
    @test maximum(gaps(section, wall, ball, section.pcB)) < 2e-9
    other = merge(ball, (center=(1.2, 0.0, 0.0),))
    section = only(M._brep_sec_sphere_sphere(ball, other, "test"))
    @test section.curve.kind === :circle
    @test section.curve.r ≈ 0.8 rtol = 1e-14
    @test collect(section.curve.c) ≈ [0.6, 0, 0] atol = 1e-14
    @test gaps(section, nothing, other, section.pcB)[1] < 2e-9
    rod = (occ=:cylinder, center=(0.0, 0.0, -1.0), axis=Z, X=X, Y=Y, radius=0.5, height=2.0)
    s, c = sincos(0.5)
    tilted = plane(O, (s, 0.0, c), (c, 0.0, -s), Y)
    section = only(M._brep_sec_plane_cylinder(tilted, rod, true, "test"))
    @test section.curve.kind === :ellipse
    @test sort([section.curve.rx, section.curve.ry]) ≈ [0.5, 0.5 / c] rtol = 1e-14
    @test maximum(gaps(section, tilted, rod, section.pcB)) < 2e-9
    # a torus cut across its axis, and through it
    ring = (occ=:torus, center=O, axis=Z, X=X, Y=Y, r1=2.0, r2=0.5)
    parallels = M._brep_sec_plane_torus(plane((0.0, 0.0, 0.3), Z, X, Y), ring, true, "test")
    @test sort([p.curve.r for p in parallels]) ≈ [1.6, 2.4] rtol = 1e-14
    @test all(p -> p.curve.kind === :circle && haskey(p.pcB, :lin2d), parallels)
    meridians = M._brep_sec_plane_torus(plane(O, Y, X, Z), ring, true, "test")
    @test [m.curve.r for m in meridians] == [0.5, 0.5]
    @test sort([m.curve.c[1] for m in meridians]) ≈ [-2, 2] atol = 1e-14
end

section_bytes(curve, t) = @allocated M._model_occ_curve_d2(curve, t)
@testset "conic and spiric sections" begin
    cone = (occ=:cone, center=(0.8, 0.55, -0.25), axis=Z, X=X, Y=Y, r1=0.6, r2=0.24, height=1.2)
    ring = (occ=:torus, center=(0.8, 0.55, 0.35), axis=Z, X=X, Y=Y, r1=0.39, r2=0.21)
    wall = plane(X, X, Y, Z)
    tilted = plane((0.8, 0.55, 0.3), (sin(0.2), 0.0, cos(0.2)), (cos(0.2), 0.0, -sin(0.2)), Y)
    near = plane((0.9, 0.0, 0.0), X, Y, Z)
    # two arms of a hyperbola; an ellipse; an oval between the equators; two
    # loops around the tube
    for (make, flat, surface, n, closed) in ((M._brep_sec_cone_conic, wall, cone, 2, false), (M._brep_sec_cone_conic, tilted, cone, 1, true),
            (M._brep_sec_spiric, wall, ring, 1, true), (M._brep_sec_spiric, near, ring, 2, true))
        sections = make(flat, surface, true, "test")
        @test length(sections) == n && all(s -> s.closed == closed, sections)
        for s in sections
            lo, hi = M._brep_pc_domain(s.pcA)
            apart, off = gaps(s, flat, surface, s.pcB; lo, hi)
            @test off < 1e-14 && apart < 1e-9
            @test gaps(s, nothing, flat, s.pcA; lo, hi)[1] < 1e-9
        end
    end
    # each arm runs from rim to rim; a point of it is computed without boxing
    arm = first(M._brep_sec_cone_conic(wall, cone, true, "test"))
    lo, hi = M._brep_pc_domain(arm.pcB)
    @test sort([M._brep_pc_eval(arm.pcB, t)[2] for t in (lo, hi)]) ≈ [0, hypot(1.2, 0.36)] atol = 1e-9
    section_bytes(arm.curve.curve, (lo + hi) / 2)
    @test section_bytes(arm.curve.curve, (lo + hi) / 2) <= 256
end

@testset "lines and circles that touch" begin
    circle = (O[1:2], X[1:2], 1.0)
    ptol = M._brep_position_tol(nothing, circle)
    # rounding decides the sign of the discriminant
    for δ in (4e-16, 0.0, -4e-16)
        line = ((-2.0, 1 + δ), (1.0, 0.0))
        @test length(M._brep_ix_circ_lin(circle, line, 0.0, 4.0, 1e-9; ptol)) == 2
        @test M._brep_ix_lin_circ(line, circle, -3.0, 3.0, 1e-9; ptol) ≈ [2, 2]
    end
    @test isempty(M._brep_ix_circ_lin(circle, ((-2.0, 1 + 1e-9), (1.0, 0.0)), 0.0, 4.0, 1e-9; ptol))
    # At an offset of 100 a contact is known to one rounding of 100.3 - 100,
    # but a chord 1e-11 deep keeps both ends.
    o, r = 100.0, 0.3
    rim = (O[1:2], X[1:2], r)
    ptol = M._brep_position_tol((c=(o, o, o),), rim)
    chord(x) = M._brep_ix_lin_circ(((x, -1.0), (0.0, 1.0)), rim, 0.0, 2π, 1e-9; ptol)
    touch, cross = chord(prevfloat(o + r) - o), chord(r - 1e-11)
    @test length(touch) == 2 && touch[1] == touch[2]
    @test length(cross) == 2 && cross[2] < cross[1]
    # a tiny disk far from the line's origin: B² - 4AC cancels
    small, line = ((o, o), (1.0, 0.0), 3e-6), ((o, 0.0), (0.0, 1.0))
    @test sort(M._brep_ix_lin_circ(line, small, 0.0, 2π, 1e-9)) ≈ [o - 3e-6, o + 3e-6] atol = 2eps(o)
    @test sort(M._brep_ix_circ_lin(small, line, 0.0, 2o, 1e-9)) ≈ [π / 2, 3π / 2]
    # a line touching a cylinder
    body = (occ=:cylinder, center=(o, o - 3r, o), axis=Y, radius=r)
    hits(x) = M._brep_line_surface(body, (kind=:line, o=(x, o, o), d=Z))
    ts = hits(prevfloat(o + r))
    @test length(ts) == 2 && ts[1] == ts[2] && abs(ts[1]) <= 1e-12
    ts = hits(o + r - 1e-6)
    @test length(ts) == 2 && ts[1] ≈ -ts[2] && ts[1] > 1e-4
end

# The two section ellipses of a tee cross where its cylinders touch, not
# wherever rounding changes the sign of a level field.
@testset "two ellipses of a tee" begin
    o, r = 100.0, 0.3
    function ellipse(sign; axis=Y, radius=r)
        major, normal = M._b3unit(M._b3add(axis, M._b3mul(Z, sign))), M._b3unit(M._b3(axis, M._b3mul(Z, sign)))
        g = (center=(o, o, o), X=major, Y=M._b3cross(normal, major), rx=radius * sqrt(2), ry=radius)
        return (kind=:ellipse, c=g.center, n=normal, x=major, y=g.Y, rx=g.rx, ry=g.ry, g=g)
    end
    e, f = ellipse(1.0), ellipse(-1.0)
    ts = M._brep_ellipse_plane_params(e, f)
    points = [collect(M._b3add(e.c, M._b3add(M._b3mul(e.x, e.rx * cos(t)), M._b3mul(e.y, e.ry * sin(t))))) for t in ts]
    @test sort(points) ≈ [[o - r, o, o], [o + r, o, o]] atol = 1e-13
    # a plane that touches the ellipse meets it once
    top = merge(e, (c=M._b3add(e.c, M._b3mul(e.y, e.ry)), n=e.y))
    @test length(M._brep_ellipse_plane_params(e, top)) == 1
    imprint(section, edge, lo) = (cuts = Dict{Int,Vector{Float64}}(); splits = Dict{Int,Vector{Float64}}();
        @test M._brep_imprint_ellipses!(cuts, 1, (curve=section, spans=[(0.0, 1.0π)]), splits, 2, edge, lo, 0.0, 1e-9); (cuts, splits))
    # one crossing inside both arcs cuts both; one at the edge's end only the
    # section (5° and 15° round it to either side of the end)
    cuts, splits = imprint(e, f, -1.0π)
    @test only(cuts[1]) ≈ π / 2 rtol = 1e-12
    @test only(splits[2]) ≈ -π / 2 rtol = 1e-12
    for angle in (5.0, 15.0)
        axis = (sind(angle), cosd(angle), 0.0)
        cuts, splits = imprint(ellipse(1.0; axis, radius=3e-6), ellipse(-1.0; axis, radius=3e-6), -π / 2)
        @test isempty(splits)
        @test only(cuts[1]) ≈ π / 2 rtol = 1e-12
    end
end

line(a, b) = (lin2d=(a, b .- a),)
@testset "trimming in a chart" begin
    # a side along the ray
    corners = [(1.0, 0.75), (0.0, 0.75), (0.5, 1.5)]
    side(i) = line(corners[i], corners[mod1(i + 1, 3)])
    @test [isodd(M._brep_chain_crossings(side, _ -> (0.0, 1.0), 3, u, v, 0.0)) for (u, v) in ((1.375, 0.75), (-1.0, 0.75), (0.5, 1.0), (0.5, 0.5))] == [false, false, true, false]
    # A quadratic dip touches v = 0.75: two crossings of a ray or none.
    dip = (spl2d=([0.0, 0, 0, 1, 1, 1], 2, [(4.0, 1.75), (3.5, -0.25), (3.0, 1.75)]),)
    sides = (line((0.0, 0.0), (4.0, 0.0)), line((4.0, 0.0), (4.0, 1.75)), dip, line((3.0, 1.75), (0.0, 1.75)), line((0.0, 1.75), (0.0, 0.0)))
    wire = [(i, 1, pc) for (i, pc) in enumerate(sides)]
    S = (edges=fill((t0=0.0, t1=1.0), 5),)
    spans = M._brep_trim_wire(S, wire)
    @test [M._brep_trim_overlaps(spans, (u, 0.5, u + 0.5, 1.0), 0.75) for u in (0.75, 3.25, -2.0, 5.0)] == [true, true, false, false]
    @test M._brep_trim_wire(S, wire[1:4]) === nothing          # open
    # twice the signed area, also far from the origin and reversed
    rectangle = [(0.0, 0.0, 0.0), (2.0, 0.0, 0.0), (2.0, 3.0, 0.0), (0.0, 3.0, 0.0)]
    @test Tessella.BRep._newell_normal(rectangle) == (0, 0, 12)
    @test Tessella.BRep._newell_normal([p .+ 1e9 for p in reverse(rectangle)]) == (0, 0, -12)
end

# At a tangent point the corner continues along the circle, which was taken
# for running straight back.
@testset "wiring around a circle tangent to its square" begin
    corners = [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)]
    circle = (circ2d=((1.0, 1.0), (1.0, 0.0), 1.0),)
    half(k, d) = (a = corners[k]; b = corners[mod1(k + 1, 4)]; (pc=(lin2d=(a, (b .- a) ./ 2),), t0=d, t1=d + 1, key=(:e, k, d, d + 1)))
    raw = Any[half(k, d) for k in 1:4 for d in (0.0, 1.0)]
    append!(raw, [(pc=circle, t0=(k - 2) * π / 2, t1=(k - 1) * π / 2, key=(:s, k)) for k in 1:4])
    nodes, index = M._brep_uv_nodes([M._brep_pc_eval(a.pc, t) for a in raw for t in (a.t0, a.t1)], 1e-9)
    arcs = [merge(a, (a=index[2i-1], b=index[2i])) for (i, a) in enumerate(raw)]
    cycles = M._brep_uv_arrange(arcs, length(nodes), 1e-9, "test")
    @test sort([M._brep_cycle_area(arcs, c) for c in cycles]) ≈ [-4; fill(1 - π / 4, 4); π] rtol = 1e-12
end

@testset "a circular rim on a plane keeps its own frame" begin
    flat = plane((0.0, 0.0, 0.3), Z, X, Y)
    edge = (occ=:circle, center=(0.25, -0.5, 0.3), X=Y, Y=X, r=0.07)
    for rim in (edge, merge(edge, (Y=.-X,)))
        pc = M._model_occ_boolean_rim_trace(flat, rim)
        @test all(M._b3dist(lift(flat, pc, t), M._occ_circle_point(rim, t)) < 1e-14 for t in (0.0, 0.32, 2.75, 5.7))
    end
    for change in ((X=2 .* Y,), (Y=Z,), (center=O,))
        @test M._model_occ_boolean_rim_trace(flat, merge(edge, change)) === nothing
    end
end

# Fitted sections snap their ends within a part of the operands' size, which
# the distance from the origin must not widen.
@testset "the anchoring scale" begin
    m = GeoModel()
    add_cylinder!(m, 0, 0, 0, 0, 0, 1e-3, 3e-4; tag=1); add_cylinder!(m, 1000, 1000, 1000, 0, 0, 1e-3, 3e-4; tag=2)
    near, far = (M._brep_anchor_scale((M._brep_extract(m, t, "test"),)) for t in (1, 2))
    @test 3e-4 <= near <= 1e-3
    @test near <= far <= max(near, 6.4e10 * eps(1000.0))       # coordinate rounding only
end

function kernel(build)
    A.initialize(); A.option("General.Terminal", 0); build()
    return A._with_model(m -> m.occ_kernel)
end
faces(k, kind) = [(t, id) for ((d, t), id) in k.bindings if d == 2 && get(k.shapes[id].geometry.geometry, :occ, nothing) === kind]

@testset "faces that fill their surface's chart" begin
    k = kernel(() -> (occ.add_sphere(0, 0, 0, 1.5); occ.add_cylinder(3, 0, 0, 0, 0, 2, 0.5); occ.add_cone(6, 0, 0, 0, 0, 1, 0.5, 0.2)))
    for (kind, area) in (:sphere => 9π, :cylinder => 2π, :cone => 0.7π * hypot(1, 0.3))
        tag, id = only(faces(k, kind))
        shape = k.shapes[id]; surface = shape.geometry.geometry
        u0, u1, v0, v1 = M._occ_quadric_window(surface)
        @test occ.get_mass(2, tag) ≈ area rtol = 1e-14
        @test M._occ_quadric_window_wire(k, shape, surface, u0, u1, v0, v1)
        @test !M._occ_quadric_window_wire(k, shape, surface, u0, u1, v0, (v0 + v1) / 2)       # trimmed
    end
    # `intersect(box, torus)` leaves a half-turn wire on a full torus
    R, r = 1.0, 0.3
    k = kernel(() -> occ.add_torus(0, 0, 0, R, r; angle=π))
    id = only(faces(k, :torus))[2]
    face = k.shapes[id]; full = merge(face.geometry.geometry, (angle=2π,))
    k.shapes[id] = M._ModelOCCShape(2, merge(face.geometry, (geometry=full,)), face.children)
    @test collect(M._occ_torus_sector_window(k, id, full)) ≈ [0, π] atol = 1e-12
    area, centroid = M._model_occ_face_measure(k, id)
    @test area ≈ 2π^2 * R * r rtol = 1e-12
    @test centroid[2] ≈ (2R^2 + r^2) / (π * R)
    @test collect(M._model_occ_shape_bbox(k, id)) ≈ [-R - r, 0, -r, R + r, R + r, r] atol = 1e-12
end
