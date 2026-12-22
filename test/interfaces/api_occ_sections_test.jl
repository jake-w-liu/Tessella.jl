# Sections and measures behind the solid Booleans, called without running a
# Boolean: exact conics where two surfaces meet, and faces that cover only
# part of their surface's chart.
module OCCSectionTests
using Test, Tessella
const A = Tessella.API
const M = Tessella.Model

const X, Y, Z = (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)
plane(center, axis, u, v) = (occ=:plane, center=center, axis=axis, X=u, Y=v)
pieces(pcurve) = pcurve isa AbstractVector ? pcurve : [pcurve]
# Largest distance between a chart curve lifted to its surface and the section.
gap(surface, pcurve, curve) = maximum(range(0.1, 6.2; length=23)) do t
    uv = M._brep_pc_eval(only(pieces(pcurve)), t)
    M._b3dist(M._brep_surface_eval(surface, uv[1], uv[2]), M._brep_curve_eval(curve, t))
end

# These sections were traced to 1e-7 and stored as splines, which left plane
# faces that could not be meshed.
@testset "sections that are exact conics" begin
    ball = (occ=:sphere, center=(0.0, 0.0, 0.0), radius=1.0, axis=Z, X=X, Y=Y)
    section = only(M._brep_sec_plane_sphere(plane((0.4, 0.0, 0.0), X, Y, Z), ball, true, "test"))
    @test section.closed && section.curve.kind === :circle
    @test section.curve.r ≈ sqrt(0.84) rtol=1e-14
    @test all(p -> haskey(p, :circ2d), pieces(section.pcA)) && haskey(only(pieces(section.pcB)), :per2d)
    @test gap(ball, section.pcB, section.curve) < 2e-9

    other = merge(ball, (center=(1.2, 0.0, 0.0),))
    section = only(M._brep_sec_sphere_sphere(ball, other, "test"))
    @test section.curve.kind === :circle
    @test section.curve.r ≈ 0.8 rtol=1e-14
    @test collect(section.curve.c) ≈ [0.6, 0, 0] atol=1e-14
    @test gap(other, section.pcB, section.curve) < 2e-9

    rod = (occ=:cylinder, center=(0.0, 0.0, -1.0), axis=Z, X=X, Y=Y, radius=0.5, height=2.0)
    s, c = sincos(0.5)
    section = only(M._brep_sec_plane_cylinder(plane((0.0, 0.0, 0.0), (s, 0.0, c), (c, 0.0, -s), Y), rod, true, "test"))
    @test section.curve.kind === :ellipse
    @test sort([section.curve.rx, section.curve.ry]) ≈ [0.5, 0.5 / c] rtol=1e-14
    @test gap(rod, section.pcB, section.curve) < 2e-9

    # A torus cut across its axis (two parallels) and through it (two meridians)
    ring = (occ=:torus, center=(0.0, 0.0, 0.0), axis=Z, X=X, Y=Y, r1=2.0, r2=0.5)
    parallels = M._brep_sec_plane_torus(plane((0.0, 0.0, 0.3), Z, X, Y), ring, true, "test")
    @test sort([p.curve.r for p in parallels]) ≈ [1.6, 2.4] rtol=1e-14
    @test all(p -> p.curve.kind === :circle && haskey(p.pcB, :lin2d), parallels)
    meridians = M._brep_sec_plane_torus(plane((0.0, 0.0, 0.0), Y, X, Z), ring, true, "test")
    @test [m.curve.r for m in meridians] == [0.5, 0.5]
    @test sort([m.curve.c[1] for m in meridians]) ≈ [-2, 2] atol=1e-14
end

function with_kernel(f, build)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        build(A.model.occ)
        f(A.model.occ, A.CURRENT[].occ_kernel)
    finally
        A.finalize()
    end
end
kind(kernel, id) = get(kernel.shapes[id].geometry.geometry, :occ, nothing)

@testset "whole primitives keep closed-form areas" begin
    with_kernel(occ -> (occ.add_sphere(0, 0, 0, 1.5); occ.add_cylinder(3, 0, 0, 0, 0, 2, 0.5);
                        occ.add_cone(6, 0, 0, 0, 0, 1, 0.5, 0.2))) do occ, kernel
        for (name, area) in (:sphere => 4π * 1.5^2, :cylinder => 2π * 0.5 * 2, :cone => π * 0.7 * hypot(1, 0.3))
            tag, id = only((t, id) for ((d, t), id) in kernel.bindings if d == 2 && kind(kernel, id) === name)
            shape = kernel.shapes[id]; surface = shape.geometry.geometry
            u0, u1, v0, v1 = M._occ_quadric_window(surface)
            @test occ.get_mass(2, tag) ≈ area rtol=1e-14
            @test M._occ_quadric_window_wire(kernel, shape, surface, u0, u1, v0, v1)
            # half the window is not the wire's: such a face counts as trimmed
            @test !M._occ_quadric_window_wire(kernel, shape, surface, u0, u1, v0, (v0 + v1) / 2)
        end
    end
end

# The state `intersect(box, torus)` leaves: a half-turn wire on a surface
# record of 2π. Area and box were the whole torus's.
@testset "a torus sector narrower than its surface record" begin
    R, r = 1.0, 0.3
    with_kernel(occ -> occ.add_torus(0, 0, 0, R, r; angle=π)) do occ, kernel
        id = only(id for ((d, _), id) in kernel.bindings if d == 2 && kind(kernel, id) === :torus)
        face = kernel.shapes[id]
        full = merge(face.geometry.geometry, (angle=2π,))
        kernel.shapes[id] = M._ModelOCCShape(2, merge(face.geometry, (geometry=full,)), face.children)
        @test collect(M._occ_torus_sector_window(kernel, id, full)) ≈ [0, π] atol=1e-12
        area, centroid = M._model_occ_face_measure(kernel, id)
        @test area ≈ 2π^2 * R * r rtol=1e-12
        @test centroid[2] > 0.5
        @test collect(M._model_occ_shape_bbox(kernel, id)) ≈ [-R - r, 0, -r, R + r, R + r, r] atol=1e-12
    end
end

# `cut(box, torus inside it)`: one torus face and planes were always measured
# as a sector, which gave the cavity's volume.
@testset "a box with a toroidal cavity" begin
    cavity = 2π^2 * 0.26 * 0.14^2
    with_kernel(occ -> (occ.add_box(-1, -1, -1, 2, 2, 2); occ.add_torus(0.26, 0, 0, 0.26, 0.14))) do occ, kernel
        @test occ.get_mass(3, 2) ≈ cavity rtol=1e-12
        box, torus = (kernel.shapes[kernel.bindings[(3, t)]] for t in 1:2)
        shell = kernel.shapes[only(torus.children)]
        inner = kernel.next_shape
        kernel.shapes[inner] = M._ModelOCCShape(-2, (uses=[(f, !rev) for (f, rev) in shell.geometry.uses],), copy(shell.children))
        kernel.shapes[inner+1] = M._ModelOCCShape(3, (kind=:solid,), vcat(box.children, [inner]))
        @test M._model_occ_solid_measure(kernel, inner + 1; want_centroid=false)[1] ≈ 8 - cavity rtol=1e-6
    end
end
end
