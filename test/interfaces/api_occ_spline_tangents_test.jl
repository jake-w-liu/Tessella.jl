module APIOCCSplineTangentsTest
using Test
using Tessella: gmsh

# Values and end derivatives of the same curves in Gmsh 4.15.2.
@testset "splines with prescribed tangents" begin
    gmsh.initialize()
    try
        occ=gmsh.model.occ
        points=[occ.addPoint(i,sin(2π*i/9),0.1i) for i in 1:5]
        function check(curve,values,slopes)
            occ.synchronize()
            lower,upper=only.(gmsh.model.getParametrizationBounds(1,curve))
            places=lower.+[0,0.3,0.8,1].*(upper-lower)
            @test gmsh.model.getValue(1,curve,places) ≈ values atol=2e-9
            @test gmsh.model.getDerivative(1,curve,[lower,upper]) ≈ slopes atol=2e-8
        end
        # At both ends
        check(occ.addSpline(points,-1,[0,1,0, 0,1,1]),
            [1,0.64278761,0.1, 2.306009445,0.941393209,0.223239852,
             4.36899968,-0.049316051,0.295254775, 5,-0.342020143,0.5],
            [0,1.557385068,0, 0,1.277329184,1.277329184])
        # One for each point, zero where it is free
        check(occ.addSpline(points,tangents=[0,1,0, 0,0,0, 1,0,0, 0,0,0, 1,-1,0]),
            [1,0.64278761,0.1, 2.251807104,0.930770527,0.237921832,
             4.243323842,0.180900673,0.44066297, 5,-0.342020143,0.5],
            [0,1.557385068,0, 0.906289135,-0.906289135,0])
        # A closed spline: at its first and its last different point
        check(occ.addSpline([points;points[1]],-1,[0,1,0, 1,0,0]),
            [1,0.64278761,0.1, 3.512499343,0.70840378,0.340602332,
             3.548451843,-0.640045605,0.248743507, 1,0.64278761,0.1],
            [0,1.557385068,0, 0,1.557385068,0])
        # Two points
        check(occ.addSpline(points[1:2],-1,[0,1,0, 1,0,0]),
            [1,0.64278761,0.1, 1.125152731,0.928640922,0.1216,
             1.711421422,0.995382303,0.1896, 2,0.984807753,0.2],
            [0,1.358356141,0, 1.358356141,0,0])
        @test_throws ArgumentError occ.addSpline(points,-1,[0,0,0, 1,0,0])
        @test_throws ArgumentError occ.addSpline([points;points[1]],-1,ones(18))
    finally
        gmsh.finalize()
    end
end

end
