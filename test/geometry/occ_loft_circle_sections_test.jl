# A smooth loft through three circles (t19.geo's ThruSections(1)).
# OpenCASCADE skins non-rational polynomial approximations of the circles
# (value and tangent kept at the seam, the rest the L² projection, the
# lowest degree within 9e-8: 13, 12, 12 here, elevated to 13) and measures
# the section parameters on their poles (0.51625826 for the middle one).
# Counts, types and masses are Gmsh 4.15.2's.
module OCCLoftCircleSectionsTest

using Test, Tessella
const A = Tessella.API

@testset "loft through three circles" begin
    A.initialize(); A.option("General.Terminal", 0)
    m = A.model; o = m.occ
    try
        o.add_circle(0, 0, 0, 0.5; tag=1); o.add_curve_loop([1]; tag=1)
        o.add_circle(0.1, 0.05, 1, 0.1; tag=2); o.add_curve_loop([2]; tag=2)
        o.add_circle(-0.1, -0.1, 2, 0.3; tag=3); o.add_curve_loop([3]; tag=3)
        o.add_thru_sections([1, 2, 3]; tag=1)
        o.synchronize()
        @test [length(m.get_entities(d)) for d in 0:3] == [3, 6, 3, 1]
        ctypes = ["Circle", "Circle", "Circle", "BSpline", "BSpline", "BSpline"]
        for t in 1:6
            @test m.get_type(1, t) == ctypes[t]
        end
        @test m.get_type(2, 1) == "BSpline surface"
        @test m.get_type(2, 2) == "Plane" && m.get_type(2, 3) == "Plane"
        # the end sections are the polynomial curves, 1.2e-9 shorter than
        # the circles
        @test isapprox(o.get_mass(1, 4), 3.141592649804398; rtol=1e-12)
        @test isapprox(o.get_mass(1, 6), 1.884955587352743; rtol=1e-12)
        # the seam (Gmsh's curve length quadrature is 7e-10 off)
        @test isapprox(o.get_mass(1, 5), 2.06659636155319; rtol=2e-9)
        @test isapprox(o.get_mass(2, 1), 2.774081721132511; rtol=1e-12)
        @test isapprox(o.get_mass(2, 2), 0.7853981615047467; rtol=1e-12)
        @test isapprox(o.get_mass(2, 3), 0.2827433373827044; rtol=1e-12)
        # Gmsh 4.15.2's getMass differs from the integral of its own loft.
        # Integrate the signed section area times dz/dv, using getValue
        # and getDerivative on surface 1. With z independent of u, the
        # integrand (x*y_u - y*x_u)*z_v/2 has degree at most (25, 5).
        # Both 13×3 and 32×12 Gauss-Legendre rules give the value below.
        V = o.get_mass(3, 1)
        @test V ≈ 0.3188357184210003 rtol=3e-11
        @test V ≈ 0.31883571699987967 rtol=4.5e-9

        # Fillet uses the section's reference circle to seed the sweep.
        # A transformed polynomial keeps its parameter, even when mirrored.
        copy_edge = o.copy([(1, 4)])
        _, edge = only(copy_edge)
        o.translate(copy_edge, 5, 0, 1)
        o.mirror(copy_edge, 1, 0, 0, 0)
        o.dilate(copy_edge, 0, 0, 0, 2, 2, 3)
        o.synchronize()
        kernel = A.CURRENT[].occ_kernel
        rim = kernel.shapes[kernel.bindings[(1, edge)]].geometry.geometry
        @test rim.approx_of.center == (-10.0, 0.0, 3.0)
        for t in (0.0, 0.7, 3.2, 5.1)
            reference = Tessella.Model._occ_circle_point(rim.approx_of, t)
            @test m.get_value(1, edge, [t / 2π]) ≈ collect(reference) atol=2e-7
        end
        # Stretching just one radius invalidates the circular sweep seed.
        o.dilate(copy_edge, 0, 0, 0, 2, 1, 1)
        o.synchronize()
        stretched = kernel.shapes[kernel.bindings[(1, edge)]].geometry.geometry
        @test !hasproperty(stretched, :approx_of)
        @test m.get_value(1, edge, [0.0]) ≈ [-22.0, 0.0, 3.0]
    finally
        A.finalize()
    end
end

end
