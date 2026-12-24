module OCCLoftKnotElevationTest

using Test, Tessella
const A = Tessella.API

@testset "degree elevation keeps every section span" begin
    A.initialize()
    try
        A.option("General.Terminal", 0)
        m = A.model
        o = m.occ
        top = o.add_bezier([o.add_point(x, y, 1) for (x, y) in
                            ((0, 0), (1, 0), (2, 1), (3, 0))])
        upper = o.add_wire([top])
        for degree in (1, 2)
            # A linear section has two simple interior knots and a quadratic
            # one has just one. Both need their breaks after elevation to 3.
            points = [o.add_point(x, y, 0) for (x, y) in
                      ((0, 0), (1, 1), (2, -1), (3, 0))]
            edge = o.add_bspline(points; degree, weights=[1.0, 0.8, 1.2, 1.0])
            lower = o.add_wire([edge])
            _, face = only(o.add_thru_sections([lower, upper]; makeSolid=false))
            o.synchronize()
            # the wall runs over the longer parameter range of its two sections
            lo, hi = m.get_parametrization_bounds(1, edge)
            first_u, last_u = first.(m.get_parametrization_bounds(2, face))
            @test last_u - first_u ≈ max(hi[1] - lo[1], 1)
            for u in (0.0, 0.2, 1/3, 0.5, 2/3, 0.8, 1.0)
                t = lo[1] + u * (hi[1] - lo[1])
                x = first_u + u * (last_u - first_u)
                @test m.get_value(2, face, [x, 0.0]) ≈ m.get_value(1, edge, [t]) atol=2e-13
                @test m.get_value(2, face, [x, 1.0]) ≈ m.get_value(1, top, [u]) atol=2e-13
            end
        end
    finally
        A.finalize()
    end
end

end
