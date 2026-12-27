# Corner blends of `occ.fillet` on a unit box, radius 0.2: two filleted edges
# meeting at a vertex (the cylinders end on their quarter-ellipse
# intersection) and three (a sphere octant whose pivot is the first edge of
# the list). Counts, every entity's tag and type, face boundaries and masses
# are Gmsh 4.15.2's (OpenCASCADE 7.x).
module OCCFilletCornerTest

using Test, Tessella
const A = Tessella.API

function _fillet_box(edges)
    A.initialize(); A.option("General.Terminal", 0)
    A.model.occ.add_box(0, 0, 0, 1, 1, 1)
    A.model.occ.fillet([1], edges, [0.2])
    A.model.occ.synchronize()
end

# `chamfer` with each edge's distance on the lowest face of the edge
function _chamfer_box(edges)
    A.initialize(); A.option("General.Terminal", 0)
    occ = A.model.occ
    occ.add_box(0, 0, 0, 1, 1, 1); occ.synchronize()
    fs = Int[]
    for e in edges
        f = typemax(Int)
        for (_, s) in A.model.get_entities(2), (_, c) in
                A.model.get_boundary([(2, s)], false, false)
            abs(c) == e && (f = min(f, s))
        end
        push!(fs, f)
    end
    occ.chamfer([1], edges, fs, [0.2])
    occ.synchronize()
end

function _check(edges, counts, ctypes, stypes, fbnd, cmass, smass, vmass;
                approx_faces = Int[], approx_volume = false, chamfer = false)
    chamfer ? _chamfer_box(edges) : _fillet_box(edges)
    m = A.model; occ = m.occ
    try
        @test [length(m.get_entities(d)) for d in 0:3] == counts
        for (t, ty) in enumerate(ctypes)
            @test m.get_type(1, t) == ty
            mass = occ.get_mass(1, t)
            if ty == "Unknown"
                # a sphere's pole edge: r·|cos(π/2)|·span. Gmsh's Windows
                # build has the x87 fcos (6.12303e-17); without the native
                # x87 path (interpreted, other platforms) cos(π/2) rounds to
                # 6.12323e-17, 3.3e-5 off
                @test isapprox(mass, cmass[t]; rtol = 1e-4)
            else
                # (Gmsh's GProp of the ellipse is 2.5e-12 off its length)
                @test isapprox(mass, cmass[t]; rtol = 1e-11)
            end
        end
        for (t, ty) in enumerate(stypes)
            @test m.get_type(2, t) == ty
            b = Int[]
            for (_, c) in m.get_boundary([(2, t)], false, false)
                push!(b, abs(c))
            end
            @test sort(b) == fbnd[t]
            mass = occ.get_mass(2, t)
            if t in approx_faces
                # The exact axial span is 1 - r + r*cos(u) for 0 ≤ u ≤ π/2.
                # Gmsh's fitted ellipse pcurve adds 2.903e-9 to each area.
                r = 0.2
                @test mass ≈ r * ((1 - r) * π/2 + r) rtol=1e-12
                @test smass[t] - mass ≈ 2.902705e-9 atol=2e-13
            else
                @test isapprox(mass, smass[t]; rtol = 1e-12)
            end
        end
        V = occ.get_mass(3, 1)
        if approx_volume
            # Subtract two rounded strips, adding back their overlap once.
            # Gmsh's fitted trims increase the reported volume by 1.004e-9.
            r = 0.2
            @test V ≈ 1 - 2r^2 * (1 - π/4) + r^3 * (5/3 - π/2) rtol=1e-12
            @test vmass - V ≈ 1.004190e-9 atol=2e-13
        else
            @test isapprox(V, vmass; rtol = 1e-12)
        end
    finally
        A.finalize()
    end
end

_b(s) = [parse.(Int, split(strip(x))) for x in split(s, ";")]

@testset "two-blend corner" begin
    _check([1, 2], [11, 17, 8, 1],
        ["Line", "Line", "Line", "Line", "Line", "TrimmedCurve", "Line", "Line",
         "TrimmedCurve", "Line", "TrimmedCurve", "Line", "Line", "Line", "Line",
         "Line", "Line"],
        ["Plane", "Plane", "Cylinder", "Plane", "Cylinder", "Plane", "Plane", "Plane"],
        _b("1 2 3 4; 1 5 6 7 8; 2 6 9 10; 3 8 11 12 13; 4 9 11 14; 5 10 15 16; " *
           "7 13 15 17; 12 14 16 17"),
        [0.8, 0.8, 0.8, 0.8, 0.8, 0.31415926535897937, 1.0, 1.0,
         0.38201977890372707, 1.0, 0.31415926535897937, 0.8, 1.0, 1.0, 1.0, 0.8, 1.0],
        [0.6400000000000001, 0.9914159265358979, 0.2913274151898893,
         0.9914159265358979, 0.2913274151898883, 0.8, 1.0, 0.8],
        0.98359881679496; approx_faces = [3, 5], approx_volume = true)
end

@testset "three-blend corner" begin
    _check([5, 8, 9], [13, 22, 10, 1],
        ["Line", "TrimmedCurve", "Line", "Line", "Line", "Line", "Line", "Line",
         "Line", "Circle", "Line", "TrimmedCurve", "Line", "Line", "Line",
         "TrimmedCurve", "Line", "Line", "Circle", "Circle", "Unknown", "Line"],
        ["Plane", "Plane", "Cylinder", "Plane", "Plane", "Plane", "Cylinder",
         "Sphere", "Plane", "Cylinder"],
        _b("1 2 3 4 5; 1 6 7 8; 2 8 9 10; 3 6 11 12 13; 4 9 14 15; " *
           "5 13 14 16 17; 7 12 18 19; 10 19 20 21; 11 17 18 22; 15 16 20 22"),
        [0.8, 0.31415926535897937, 1.0, 0.8, 1.0, 0.8, 0.8, 0.8, 0.8,
         0.31415926535897937, 0.8, 0.31415926535897937, 1.0, 0.8, 0.8,
         0.31415926535897937, 0.8, 0.8, 0.31415926535897937, 0.31415926535897937,
         1.9236071623538813e-17, 0.8],
        [0.9914159265358979, 0.6400000000000001, 0.25132741228718347,
         0.9914159265358979, 0.6400000000000001, 0.9914159265358979,
         0.25132741228718347, 0.06283185307179587, 0.6400000000000001,
         0.25132741228718347],
        0.9755870138909415)
end

@testset "three-chamfer corner" begin
    # the corner triangle; the chamfer of edge 5, pivot of the corner, is
    # walked from its first face
    T = "TrimmedCurve"
    _check([5, 8, 9], [13, 21, 10, 1],
        ["Line", T, "Line", "Line", "Line", "Line", "Line", "Line", "Line", T,
         "Line", T, "Line", "Line", "Line", T, "Line", "Line", T, T, "Line"],
        fill("Plane", 10),
        _b("1 2 3 4 5; 1 6 7 8; 2 8 9 10; 3 6 11 12 13; 4 9 14 15; " *
           "5 13 14 16 17; 7 12 18 19; 10 19 20; 11 17 18 21; 15 16 20 21"),
        [0.8, 0.28284271247461906, 1.0, 0.8, 1.0, 0.8, 0.8, 0.8, 0.8,
         0.2828427124746191, 0.8, 0.282842712474619, 1.0, 0.8, 0.8,
         0.282842712474619, 0.8, 0.8, 0.28284271247461895, 0.282842712474619, 0.8],
        [0.98, 0.6400000000000001, 0.2262741699796953, 0.9800000000000001,
         0.6400000000000001, 0.98, 0.2262741699796952, 0.03464101615137757,
         0.6400000000000001, 0.22627416997969518],
        0.9453333333333335; chamfer = true)
end

@testset "every edge (fillet.geo)" begin
    L = 0.6000000000000001; Q = 0.31415926535897937; D = 1.9236071623538813e-17
    _check(collect(1:12), [24, 56, 26, 1],
        ["Line", "Line", "Line", "Line", "Circle", "Circle", "Line", "Circle",
         "Line", "Circle", "Circle", "Line", "Circle", "Circle", "Circle", "Line",
         "Unknown", "Circle", "Unknown", "Circle", "Line", "Line", "Line", "Line",
         "Line", "Line", "Unknown", "Circle", "Line", "Line", "Line", "Unknown",
         "Circle", "Line", "Line", "Line", "Circle", "Circle", "Line", "Circle",
         "Circle", "Circle", "Circle", "Line", "Circle", "Circle", "Circle", "Line",
         "Circle", "Line", "Circle", "Circle", "Unknown", "Unknown", "Unknown",
         "Unknown"],
        ["Plane", "Cylinder", "Cylinder", "Cylinder", "Cylinder", "Sphere", "Sphere",
         "Plane", "Plane", "Sphere", "Plane", "Sphere", "Plane", "Cylinder",
         "Cylinder", "Cylinder", "Cylinder", "Cylinder", "Cylinder", "Cylinder",
         "Cylinder", "Sphere", "Sphere", "Plane", "Sphere", "Sphere"],
        _b("1 2 3 4; 1 5 6 7; 2 8 9 10; 3 11 12 13; 4 14 15 16; 5 8 17 18; " *
           "6 11 19 20; 7 21 22 23; 9 24 25 26; 10 14 27 28; 12 29 30 31; " *
           "13 15 32 33; 16 34 35 36; 18 21 24 37; 20 22 29 38; 23 39 40 41; " *
           "25 28 34 42; 26 43 44 45; 30 33 35 46; 31 47 48 49; 36 50 51 52; " *
           "37 40 43 53; 38 41 47 54; 39 44 48 50; 42 45 51 55; 46 49 52 56"),
        [L, L, L, L, Q, Q, L, Q, L, Q, Q, L, Q, Q, Q, L, D, Q, D, Q, L, L, L, L,
         L, L, D, Q, L, L, L, D, Q, L, L, L, Q, Q, L, Q, Q, Q, Q, L, Q, Q, Q, L,
         Q, L, Q, Q, D, D, D, D],
        [x == 'P' ? 0.3600000000000001 : x == 'C' ? 0.1884955592153876 :
         0.06283185307179587 for x in
         "PCCCCSSPPSPSPCCCCCCCCSSPSS"],
        0.9077049926967564)
end

@testset "blend ending on a chamfer face" begin
    # box edge 1 chamfered (0.2 on Surface 3), then the y edge at x=0, z=1
    # filleted: the cylinder ends on the oblique chamfer plane (a quarter
    # ellipse) and the chamfer's top edge is cut back to nothing
    A.initialize(); A.option("General.Terminal", 0)
    m = A.model; occ = m.occ
    try
        occ.add_box(0, 0, 0, 1, 1, 1); occ.synchronize()
        occ.chamfer([1], [1], [3], [0.2]); occ.synchronize()
        @test last.(m.get_boundary([(2, 3)], false, true)) == [-9, 10, 5, -2]
        e = 0
        for (_, t) in m.get_entities(1)
            b = m.get_bounding_box(1, t)
            abs(b[1]) < 1e-6 && abs(b[4]) < 1e-6 && abs(b[3] - 1) < 1e-6 &&
                abs(b[6] - 1) < 1e-6 && b[5] - b[2] > 0.5 && (e = t)
        end
        occ.fillet([1], [e], [0.2]); occ.synchronize()
        @test [length(m.get_entities(d)) for d in 0:3] == [11, 17, 8, 1]
        nl = 0; ntr = 0
        for (_, t) in m.get_entities(1)
            ty = m.get_type(1, t)
            nl += ty == "Line"; ntr += ty == "TrimmedCurve"
        end
        @test (nl, ntr) == (14, 3)
        ns = 0
        for (_, t) in m.get_entities(2)
            ns += m.get_type(2, t) == "Cylinder"
        end
        @test ns == 1
        # The chamfer removes 0.02 and overlaps the fillet by r³/6.
        # Gmsh 4.15.2's fitted pcurve underestimates this volume.
        r = 0.2
        V = occ.get_mass(3, 1)
        @test isapprox(V, 1 - 0.02 - (r^2 * (1 - π / 4) - r^3 / 6); rtol = 1e-12)
        @test V - 0.9727492402144347 ≈ 1.965480e-8 atol=2e-13
        # A second operation traverses the rebuilt wires in connected order.
        @test last.(m.get_boundary([(1, 10)], false, true)) == [6, 8]
        @test last.(m.get_boundary([(2, 3)], false, true)) == [5, 8, -9, -2]
        @test last.(m.get_boundary([(2, 4)], false, true)) == [-3, -6, 10, 11, -12]
        lo, hi = m.get_parametrization_bounds(2, 3)
        @test lo ≈ [0.0, -r] atol=1e-13
        @test hi ≈ [π/2, 1-r] atol=1e-13
        @test m.get_value(2, 3, [π/2, -r]) ≈ [r, 0, 1] atol=1e-13
    finally
        A.finalize()
    end
end

@testset "fillet at the lower end of a chamfer" begin
    A.initialize()
    try
        A.option("General.Terminal", 0)
        m = A.model
        occ = m.occ
        r = 0.2
        occ.add_box(0, 0, 0, 1, 1, 1)
        initial = occ.get_entities()
        @test_throws ArgumentError occ.fillet([1], collect(1:12), [0.5])
        @test occ.get_entities() == initial
        occ.chamfer([1], [1], [3], [r])
        occ.synchronize()
        # The bottom plane's origin lies outside the chamfered face. Using
        # it to choose a side put an end vertex at x=-r instead of x=r.
        result = occ.fillet([1], [4], [r]; removeVolume=false)
        occ.synchronize()
        @test result == [(3, 2)]
        @test occ.get_mass(3, 1) ≈ 0.98 rtol=1e-12
        volume = 0.98 - (r^2 * (1 - π/4) - r^3/6)
        @test occ.get_mass(3, 2) ≈ volume rtol=1e-12
        f = only(t for (_, t) in m.get_entities(2) if m.get_type(2, t) == "Cylinder")
        @test m.get_value(2, f, [0, 0.3]) ≈ [0, 0.5, r] atol=1e-13
        @test m.get_normal(f, [0, 0.3]) ≈ [-1, 0, 0] atol=1e-13
        @test (2, -f) in m.get_boundary(result, false, true)

        # The elliptical end extends below v=0. The trim and its spline
        # trace scale together, and the conversion keeps this full range.
        # (The two solids share faces, so those of the scaled one get other tags.)
        place = 2 .* occ.get_center_of_mass(2, f)
        occ.dilate(result, 0, 0, 0, 2, 2, 2)
        occ.synchronize()
        @test occ.get_mass(3, 2) ≈ 8volume rtol=1e-12
        f = only(t for (_, t) in m.get_entities(2) if maximum(abs, occ.get_center_of_mass(2, t) .- place) < 1e-9)
        occ.convert_to_nurbs([(2, f)])
        occ.synchronize()
        lo, hi = m.get_parametrization_bounds(2, f)
        @test lo ≈ [0, -2r] atol=1e-13
        @test hi ≈ [π/2, 2 - 2r] atol=1e-13
        @test m.get_value(2, f, [π/2, -2r]) ≈ [2r, 0, 0] atol=1e-13
    finally
        A.finalize()
    end
end

# The new faces, edges and points take the tags that the box leaves free. Points
# and Curves that the kernel does not hold yet keep theirs: Point 1 and 2 used to
# become corners of the fillet. Tags of Gmsh 4.15.2.
@testset "$name beside a free Line" for (name, arguments) in (("Fillet", "{0.1}"), ("Chamfer", "{1}{0.1}"))
    path = joinpath(mktempdir(), "blend.geo")
    write(path, "SetFactory(\"OpenCASCADE\");\nPoint(1)={0,0,5};\nPoint(2)={1,0,5};\nLine(50)={1,2};\n" *
        "Box(2)={0,0,0,1,1,1};\n$name{2}{51}$arguments\n")
    ex = execute_geo(path)
    @test isempty(ex.errors)
    @test ex.model.points[1] == (0, 0, 5) && ex.model.points[2] == (1, 0, 5)
    @test sort!(collect(keys(ex.model.curves))) == 50:65
    @test sort!(collect(keys(ex.model.points))) == 1:12
end

end
