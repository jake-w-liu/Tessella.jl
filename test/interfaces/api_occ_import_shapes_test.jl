# `model.occ.import_shapes` — ISO-10303-21 STEP solids bound as native
# OCC records. Planar fixtures only: shared vertices/edges dedupe so the
# shell's two-surfaces-per-curve rule holds by construction.
using Test
using Tessella
const A=Tessella.API
const FIX=joinpath(@__DIR__,"..","fixtures")

function _errtext(f)
    try
        f()
    catch err
        return sprint(showerror,err)
    end
    return ""
end

@testset "occ.import_shapes" begin
    A.initialize(); occ=A.model.occ
    try
        # ── OCC-authored unit cube STEP ─────────────────────────────
        out=occ.import_shapes(joinpath(FIX,"brep_occ_box.step"))
        @test length(out)==1
        d,t=out[1]
        @test d==3
        @test occ.get_mass(3,t)>0.0
        bb=collect(occ.get_bounding_box(3,t))
        @test all(isfinite,bb)

        # ── planar through-hole (BREP_WITH_VOIDS-style fixture) ─────
        out2=occ.import_shapes(joinpath(FIX,"brep_occ_planar_through_hole.step"))
        @test !isempty(out2)
        for (d2,t2) in out2
            @test occ.get_mass(d2,t2)>0.0
        end

        # ── imported volume is a real OCC solid: it booleans ────────
        d1,t1=out[1]
        clip=occ.add_box(bb[1]+(bb[4]-bb[1])/2,bb[2],bb[3],
                         bb[4]-bb[1],bb[5]-bb[2],bb[6]-bb[3])
        cut_out,_=occ.cut([(3,t1)],[(3,clip)])
        @test !isempty(cut_out)

        # ── errors ──────────────────────────────────────────────────
        @test occursin("missing file",
                       _errtext(()->occ.import_shapes("no_such_file_xyz.step")))
        @test occursin("ISO-10303-21",
                       _errtext(()->occ.import_shapes(joinpath(FIX,"..","..","Project.toml"))))
        # a curved STEP (cylinder) imports through the structural path —
        # native cylinder face + rim circles + projected pcurves
        out3=occ.import_shapes(joinpath(FIX,"brep_occ_cylinder.step"))
        @test length(out3)==1
        d3,t3=out3[1]
        @test d3==3
        @test occ.get_mass(3,t3)>0.0
        @test all(isfinite,collect(occ.get_bounding_box(3,t3)))
    finally
        A.finalize()
    end
end

@testset "occ.import_shapes — STEP surface models bind dim-2 faces" begin
    A.initialize(); occ=A.model.occ
    try
        # `brep_occ_surface_sheet.step`: one ADVANCED_FACE under an
        # OPEN_SHELL/SHELL_BASED_SURFACE_MODEL — a 0.5×0.5 plane sheet at
        # z=0.5 over x,y∈[0.25,0.75]. Upstream `_multiBind` reaches the
        # surface tier when no transferable solid is present: each member
        # face binds as its own dim-2 entity.
        out=occ.import_shapes(joinpath(FIX,"brep_occ_surface_sheet.step"))
        @test length(out)==1 && out[1][1]==2
        stag=out[1][2]
        @test occ.get_mass(2,stag)≈0.25
        bb=collect(occ.get_bounding_box(2,stag))
        @test bb[1]≈0.25 && bb[4]≈0.75 && bb[3]≈bb[6]≈0.5

        # An interior sheet stays bound at its import tag and becomes
        # embedded in the rebuilt box, like a native rectangle.
        btag=occ.add_box(0,0,0,1,1,1)
        occ.synchronize()
        fout,fmap=occ.fragment([(3,btag)],[(2,stag)])
        # Gmsh 4.15.2 visits the embedded sheet as a surface operand and
        # again with the box faces. The repeated visit binds no new face.
        @test fout==[(3,btag),(2,stag),(2,2),(2,3),(2,4),(2,5),(2,6),(2,7),(2,stag)]
        @test occ.get_entities(2)==[(2,t) for t in 1:7]
        @test fmap==[[(3,btag)],[(2,stag)]]
        occ.synchronize()
        @test A.mesh.get_embedded(3,btag)==[(2,stag)]
        @test occ.get_mass(3,btag)≈1.0
        @test occ.get_mass(2,stag)≈0.25
        # intersect volume∩surface: the whole sheet lies inside the box —
        # the object produces no image and the sheet maps onto its own
        # rebound tag, like the native-sheet direction.
        cout,cmap=occ.intersect([(3,btag)],[(2,stag)])
        @test cmap==[Tuple{Int,Int}[],[(2,stag)]]
        @test cout==[(2,stag)]
        @test occ.get_mass(2,stag)≈0.25
    finally
        A.finalize()
    end
end

@testset "Imported B-spline edges keep their curve domain and exact plane pcurves" begin
    # An unclamped (periodic) knot vector extends past the curve's domain
    # [u_(p+1), u_(m-p)]; the edge spanned the whole vector, so the closed
    # IGES 126 curve measured 4.422 on [-3,15] (Gmsh 4.15.2: 2.709 on
    # [0,12]) and a STEP plate with that hole 5.014. On the plane the hole's
    # exact pcurve is the B-spline of the projected poles: area
    # 6 - 0.5733247420398 (Green's theorem), Gmsh 5.426692.
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        occ.import_shapes(joinpath(FIX,"occ_iges_closed_unclamped_bspline.igs"))
        occ.synchronize()
        c=only(t for (d,t) in A.model.get_entities(1))
        lo,hi=A.model.get_parametrization_bounds(1,c)
        @test (lo,hi)==([0.0],[12.0])
        @test occ.get_mass(1,c)≈2.709207965 rtol=1e-9
        A.model.add("plate")
        @test occ.import_shapes(joinpath(FIX,"occ_step_plate_periodic_bspline_hole.step"))==[(2,1)]
        occ.synchronize()
        spline=only(t for (d,t) in A.model.get_entities(1) if A.model.get_type(1,t)=="BSpline")
        @test A.model.get_parametrization_bounds(1,spline)==([0.0],[12.0])
        @test occ.get_mass(1,spline)≈2.70920796495993 rtol=1e-12
        @test occ.get_mass(2,1)≈6-0.5733247420398125 rtol=1e-12
    finally
        A.finalize()
    end
end
