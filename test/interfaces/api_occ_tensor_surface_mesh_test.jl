module APIOCCTensorSurfaceMeshChecks
using Test, Tessella
const A=Tessella.API
const M=Tessella.Model

@testset "Rational patch across repeated knots" begin
    U=[0.,0.,0.,0.,0.25,0.5,0.5,0.8,1.,1.,1.,1.]
    V=[0.,0.,0.,0.4,1.,1.,1.]
    points=[(i/8,j/4,sin(i+j)) for i in 1:8,j in 1:4]
    weights=[1+i*j/32 for i in 1:8,j in 1:4]
    surface=Tessella.NURBS.NURBSSurface(3,2,U,V,points,weights)
    patch=M._ModelNURBSSurface(:bspline,surface)
    geometry=(patch=patch,)
    scratch=M._model_nurbs_scratch(patch)
    @test length(scratch[1])==surface.degree_u+1
    for (u,v) in ((0.,0.),(0.25,0.2),(prevfloat(0.5),0.4),(0.5,0.4),
                  (nextfloat(0.5),0.7),(0.92,0.83),(1.,1.))
        expected=Tessella.NURBS.nurbs_eval(surface,u,v)
        d2=M._model_nurbs_patch_d2(patch,u,v)
        @test all(isapprox.(d2[1],expected;atol=1e-14))
        @test M._occ_quadrature_d1(geometry,u,v,scratch)===d2[1:3]
        # Compare each derivative net to evaluation of every row, including
        # the rows outside the active knot span.
        for (slot,(a,b)) in enumerate(((0,0),(1,0),(0,1),(2,0),(0,2),(1,1)))
            rows=[M._model_nurbs_deboor_h(row,2-b,V[1+b:end-b],v)
                  for row in eachrow(patch.nets[slot])]
            @test M._model_nurbs_homogeneous(patch,slot,u,v)===
                M._model_nurbs_deboor_h(rows,3-a,U[1+a:end-a],u)
        end
    end
    if Base.JLOptions().compile_enabled==1
        @test (@allocated M._occ_quadrature_d1(geometry,0.63,0.47,scratch))<=128
    end
end

# `occ.add_bspline_surface` and `occ.add_bezier_surface` build an untrimmed
# patch whose four edges are iso-parameter lines. The face record carried no
# pcurves for them, so the mesher did not recognise a curved OCC face, sent it
# to the plane mesher and `generate(2)` threw "plane geometry requires a
# Plane surface; Surface[1] is a BSpline surface". With the pcurves on the
# record the patch is meshed in its own (u,v) square like every other curved
# face (B-spline at size 0.25: 177 triangles, Gmsh 4.15.2: 177).
#
# Meshing a NURBS patch costs over a minute under the suite's interpreted
# flags whatever the size, so this checks what the mesher needs from the
# record instead: the face is admitted as a curved OCC face, and every
# boundary Curve is the lift of its pcurve.
@testset "untrimmed B-spline and Bezier surfaces carry their pcurves" begin
    # A 4x4 control grid over [0,2]^2 with height `height(x,y)`.
    function patch(add,height)
        tags=Int[]
        for j in 0:3,i in 0:3
            x=2i/3;y=2j/3
            push!(tags,A.model.occ.add_point(x,y,height(x,y)))
        end
        return add(tags,4)
    end
    for (add,height) in (
            (A.model.occ.add_bspline_surface,(x,y)->0.4*sin(2x)*cos(1.5y)),
            (A.model.occ.add_bezier_surface,(x,y)->0.5*(x-1)^2-0.3*(y-1)^2))
        A.initialize()
        try
            surface=patch(add,height);A.model.occ.synchronize()
            m=A.CURRENT[]
            geometry=m.surface_geometry[surface]
            @test M._model_occ_curved_surface(m,surface)
            @test sort!(collect(keys(geometry.pcurves)))==sort(geometry.boundary_curves)
            for curve in geometry.boundary_curves
                origin,direction=geometry.pcurves[curve].fwd.lin2d
                edge=m.curve_geometry[curve]
                for t in (edge.t0,0.3*edge.t0+0.7*edge.t1,edge.t1)
                    uv=origin.+t.*direction
                    lifted=M._occ_surface_point(geometry,uv[1],uv[2])
                    @test maximum(abs,lifted.-M._model_curve_point(m,curve,
                        Float64(t),"tensor pcurve"))<=1e-13
                end
                # The pcurve ends on the parameters of the edge's own vertices.
                first_vertex,last_vertex=m.curves[curve]
                @test origin.+edge.t0.*direction==geometry.vertex_uv[first_vertex]
                @test origin.+edge.t1.*direction==geometry.vertex_uv[last_vertex]
            end
            # The mesher asks for the point, or the point and first
            # derivatives, far more often than for second derivatives. Those
            # entries read one and three of the six nets; they must return
            # the very numbers of the full evaluation. (Meshing a filling
            # surface took 7 to 10 times Gmsh's time while every point paid
            # for all six nets through boxed intermediates.)
            nurbs=geometry.patch
            for (u,v) in ((0.0,0.0),(0.3,0.7),(1.0,0.45),(0.999,1.0))
                full=M._model_nurbs_surface_d2(geometry,u,v)
                @test M._occ_surface_point(geometry,u,v)===full[1]
                @test M._occ_surface_d1(geometry,u,v)===(full[1],full[2],full[3])
                @test M._occ_surface_d2(geometry,u,v)===full
                @test M._model_nurbs_homogeneous(nurbs,1,u,v)[4]==1.0
            end
            # Compiled, an evaluation owns two small buffers (the suite runs
            # interpreted, where every call allocates).
            if Base.JLOptions().compile_enabled==1
                M._model_nurbs_patch_point(nurbs,0.3,0.7)
                M._model_nurbs_patch_d2(nurbs,0.3,0.7)
                @test (@allocated M._model_nurbs_patch_point(nurbs,0.3,0.7))<=512
                @test (@allocated M._model_nurbs_patch_d2(nurbs,0.3,0.7))<=512
            end
        finally
            A.finalize()
        end
    end
end
end
