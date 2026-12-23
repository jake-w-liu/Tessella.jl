# The area of a trimmed tensor face: Green's theorem on the edges' own 3-D
# points taken back onto the patch, not a triangulation of the sampled
# pcurve polygon. A flat quadratic patch trimmed by a circle of radius 0.4
# measured 0.50206 (the projected pcurve's samples) where pi * 0.16 is
# 0.502654824574367; the faces of examples/boolean/component8.step moved to
# within 1e-7 of Gmsh 4.15.2's (face 6: 531.12126653614 vs 531.121317265642).
module OccTrimmedFaceGreenTest
using Test, Tessella
const M=Tessella.Model

# A flat patch, and the paraboloid z=x^2+y^2 up to a circle on it.
@testset "trimmed tensor face area by Green's theorem, bend $k, size 2^$e" for
        (k,area) in ((0,π*0.16),(1,π/6*(1.64^1.5-1))), e in (0,30,-20,-24)
    s=2.0^e
    m=M.GeoModel()
    pts=Int[]
    # x^2 on [-1.5,1.5] has the control values 2.25, -2.25, 2.25
    for (y,b) in ((-1.5,2.25),(0.0,-2.25),(1.5,2.25)), (x,a) in ((-1.5,2.25),(0.0,-2.25),(1.5,2.25))
        push!(pts,M._model_occ_add_point!(m,s*x,s*y,s*k*(a+b)))
    end
    c=M._model_occ_add_circle!(m,0.0,0.0,0.16*k*s,0.4s)
    w=M._model_occ_add_wire!(m,[c])
    f=M._model_occ_add_bspline_surface!(m,pts,3;wire_tags=[w])
    @test M._model_occ_get_mass(m,2,f)≈area*s^2 rtol=1e-10
end

# The outline turns sharply near its ends. An absolute stopping error left the
# area 2.8e-4 off at 2^-20; what remains there is the edge, fitted to 1e-10.
@testset "area within a rational curve of weight 100, size 2^$e" for e in (0,-20)
    s=2.0^e
    m=M.GeoModel()
    pts=[M._model_occ_add_point!(m,s*x,s*y,0.0) for y in (-1.5,0.0,1.5) for x in (-1.5,0.0,1.5)]
    a,b,c=(M._model_occ_add_point!(m,p...,0.0) for p in ((0.0,0.0),(0.5,1.0),(1.0,0.0)))   # in the parameter plane
    outline=[M._model_occ_add_curve!(m,[a,b,c],:bspline;degree=2,weights=[1.0,100.0,1.0]),M._model_occ_add_line!(m,c,a)]
    f=M._model_occ_add_bspline_surface!(m,pts,3;degree_u=2,degree_v=2,wire_tags=[M._model_occ_add_wire!(m,outline)],wire_3d=false)
    @test M._model_occ_get_mass(m,2,f)≈9*0.499785050640059055*s^2 rtol=1e-6
end
end
