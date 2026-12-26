# Bodies that touch without crossing: along a line, along a circle, in a point, from
# outside and from inside. The counts are Gmsh 4.15.2's (a sphere's contact with a
# cylinder is a vertex here, which Gmsh misses), the volumes exact. The tags of more
# contacts are in fixtures/occ_boolean_tags.toml.
const A = Tessella.API
const occ = A.model.occ
const M = Tessella.Model

function solid(shape)
    kind, x = shape[1], shape[2:end]
    return (3, kind === :box ? occ.add_box(x...) : kind === :cyl ? occ.add_cylinder(x...) :
        kind === :ball ? occ.add_sphere(x...) : occ.add_torus(x...))
end
counts() = [length(A.model.get_entities(d)) for d in 0:3]
volumes() = sort!([occ.get_mass(3, t) for (_, t) in A.model.get_entities(3)])

const CYL = (:cyl, 0, 0, 0, 0, 0, 1, 1)
const TUBE = (:torus, 0, 0, 0, 1.5, 0.5)
const RING = 2pi^2 * 1.5 * 0.25
@testset "$(first(a)) and $(first(b)), $n" for (a, b, n, v) in (
        (CYL, (:cyl, 0.5, 0, 0, 0, 0, 1, 0.5), [2, 5, 6, 2], [pi / 4, 3pi / 4]),
        (CYL, (:cyl, 0.5, 0, -0.3, 0, 0, 1, 0.5), [4, 8, 8, 3], [0.3pi / 4, 0.7pi / 4, pi - 0.7pi / 4]),
        ((:cyl, 0, 0, -1, 0, 0, 2, 1), (:cyl, 1.5, -1, 0, 0, 2, 0, 0.5), [5, 7, 6, 2], [pi / 2, 2pi]),
        ((:cyl, 0, 0, -1, 0, 0, 2, 1), (:ball, 0, 0.5, 0, 0.5), [5, 6, 4, 2], [pi / 6, 2pi - pi / 6]),
        ((:cyl, 0, 0, -1, 0, 0, 2, 2), TUBE, [3, 6, 5, 2], [RING, 8pi - RING]),
        ((:cyl, 0, 0, -1, 0, 0, 2, 1), TUBE, [4, 8, 6, 2], [2pi, RING]),
        ((:box, -2, -2, -0.5, 4, 4, 1), TUBE, [14, 21, 11, 3], nothing),
        ((:box, -3, 1, -1, 6, 3, 2), TUBE, [12, 20, 12, 3], nothing))
    A.initialize(); A.option("General.Terminal", 0)
    occ.fragment([solid(a)], [solid(b)]); occ.synchronize()
    @test counts() == n
    v === nothing || @test isapprox(volumes(), v; rtol=1e-9)
end

@testset "the section of two cylinders is on both" begin
    cylinder(c, a, x, r, h) = (occ=:cylinder, center=c, axis=a, X=x, Y=M._b3cross(a, x), radius=r, height=h)
    one = cylinder((-3.0, 1.0, 3.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), 0.5, 2.0)
    two = cylinder((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), 2.0, 6.0)
    section = only(M._brep_sec_msq(one, two, true, "test"))
    place(S, pc, t) = M._brep_surface_eval(S, M._brep_pc_eval(pc, t)...)
    spans = range(M._brep_pc_domain(section.pcA)...; length=2001)
    @test maximum(t -> M._b3dist(place(one, section.pcA, t), place(two, section.pcB, t)), spans) < 2e-9
    @test length(section.pcA.spl2d[3]) < 350
end

@testset "a face that ends at the section of two walls" begin
    A.initialize(); A.option("General.Terminal", 0)
    occ.intersect([solid((:cyl, 0, 0, 0, 0, 0, 6, 2))], [solid((:cyl, -3, 1, 3, 2, 0, 0, 0.5))]); occ.synchronize()
    wall = only(t for (_, t) in A.model.get_entities(2) if A.model.get_type(2, t) == "Cylinder" &&
        length(A.model.get_boundary([(2, t)], false)) == 1)
    out = occ.extrude([(2, wall)], 3, 0, 0); occ.synchronize()
    @test isapprox(occ.get_mass(3, only(t for (d, t) in out if d == 3)), 3pi / 4; rtol=1e-7)
end
