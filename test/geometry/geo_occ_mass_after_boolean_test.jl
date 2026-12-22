module GeoOCCMassAfterBooleanChecks
using Test,Tessella
box(occ, s, o) = occ.addBox(o, o, o, s, s, s, 1)

# `Mass Volume{…}` after a `.geo` Boolean threw
# `MethodError: no method matching haskey(::Nothing, ::Symbol)`
# (examples/boolean/number_of_tets.geo): the result faces keep their pcurves
# per use, so an edge used only reversed has an empty forward slot, and the
# faces were bound into the OCC registry without the normalization the API
# path applies. A planar Boolean shows it; the value is exact.
@testset "geo Mass after an OCC Boolean" begin
    dir=mktempdir()
    path=joinpath(dir,"mass_after_boolean.geo")
    write(path,"""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0,2,2,2};
        Box(2) = {1,1,1,2,2,2};
        BooleanDifference(3) = { Volume{1}; Delete; }{ Volume{2}; Delete; };
        v = Mass Volume{3};
        c() = CenterOfMass Volume{3};
        """)
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test ex.values["v"]≈7.0 rtol=1e-12
    @test ex.lists["c"]≈fill((8-1.5)/7,3) rtol=1e-12
end

# The same body s times as large and o away from the origin along every axis is
# cut alike. Entity counts and volumes are those of Gmsh 4.15.2, which gives them
# at 1 and 2^30 too, but its 1e-7 tolerance is a tenth of a body of size 2^-20.
# At 2^30 the drilled box asked for 16 GB: one quadrature panel per π/2 of length
# along the cylinder's seam.
@testset "$name, size 2^$e, at $k sizes" for (name, build, counts, volumes) in (
        ("drilled box", (occ, s, o) -> (box(occ, s, o); occ.addCylinder(o + s / 2, o + s / 2, o - s, 0, 0, 3s, 0.3s, 2);
            occ.cut([(3, 1)], [(3, 2)])), [10, 15, 7, 1], [1 - 0.09pi]),
        ("two boxes", (occ, s, o) -> (box(occ, s, o); occ.addBox(o + s / 2, o + s / 2, o + s / 2, s, s, s, 2);
            occ.fuse([(3, 1)], [(3, 2)])), [20, 30, 12, 1], [1.875]),
        ("box and ball", (occ, s, o) -> (box(occ, s, o); occ.addSphere(o + s, o + s, o + s, s / 2, 2);
            occ.fragment([(3, 1)], [(3, 2)])), [12, 23, 11, 3], [1 - pi / 48, pi / 48, 7pi / 48]),
        # A dilation leaves its factor in the axes of planes and lines.
        ("dilated box, drilled", (occ, s, o) -> (occ.addBox(o, o, o, s / 2, s / 2, s / 2, 1); occ.dilate([(3, 1)], o, o, o, 2, 2, 2);
            occ.addCylinder(o + s / 2, o + s / 2, o - s, 0, 0, 3s, 0.3s, 2);
            occ.cut([(3, 1)], [(3, 2)])), [10, 15, 7, 1], [1 - 0.09pi])),
        (e, k) in ((0, 0), (30, 0), (-20, 0), (30, 1000), (0, 1000))
    g = Tessella.gmsh
    g.initialize(); g.clear()
    g.option.setNumber("General.Terminal", 0)
    s = 2.0^e
    build(g.model.occ, s, k * s)
    g.model.occ.synchronize()
    @test [length(g.model.getEntities(d)) for d in 0:3] == counts
    @test sort([g.model.occ.getMass(t...) / s^3 for t in g.model.getEntities(3)]) ≈ sort(volumes)
    # curves far away too: the quadrature stops at the rounding of their points
    @test all(t -> 0 < g.model.occ.getMass(t...) / s < 5, g.model.getEntities(1))
    g.finalize()
end

# Gmsh's own 1e-7 around a body of size 2^-20 makes its default element size a
# tenth larger; a cone of a .geo file lacked it (22 lines). Counts of Gmsh 4.15.2.
@testset "lines of $name, size 2^$e" for (name, body, whole, small) in (
        ("a cone", "Cone(1) = {0,0,0,0,0,s,.5*s,.2*s};", 34, 27),
        ("a cylinder", "Cylinder(1) = {0,0,0,0,0,s,.3*s};", 38, 17),
        ("a sphere", "Sphere(1) = {0,0,0,s};", 10, 9)),
        (e, lines) in ((0, whole), (-20, small))
    path = joinpath(mktempdir(), "body.geo")
    write(path, "SetFactory(\"OpenCASCADE\");\ns = 2^($e);\n$body\nMesh 1;\n")
    g = Tessella.gmsh
    g.initialize(); g.clear()
    g.option.setNumber("General.Terminal", 0)
    g.open(path)
    @test length(only(g.model.mesh.getElements(1)[2])) == lines
    g.finalize()
end
end
