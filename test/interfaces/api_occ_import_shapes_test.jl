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

@testset "STEP BREP_WITH_VOIDS cavity shells (Gmsh 4.15.2)" begin
    # Gmsh 4.15.2 writes a box with a spherical cavity (`cut(box, sphere)`)
    # as BREP_WITH_VOIDS whose void is ORIENTED_CLOSED_SHELL(.F.) over a
    # one-face CLOSED_SHELL: a whole SPHERICAL_SURFACE bounded by a single
    # VERTEX_LOOP at a pole. The import rejected the oriented shell outright.
    # Gmsh reads it back as [(3,1)] with 10 points, 15 curves (meridian 13,
    # degenerate poles 14 and 15), 7 surfaces, the sphere used reversed,
    # volume 8-π/6 = 7.476401224402, centre (1,1,1), inertia diag
    # 5.2809734558 (= 8·8/12 - (2/5)(π/6)(1/4)).
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        out=occ.import_shapes(joinpath(FIX,"occ_step_box_spherical_void.step"))
        @test out==[(3,1)]
        occ.synchronize()
        @test [length(A.model.get_entities(d)) for d in 0:3]==[10,15,7,1]
        @test occ.get_mass(3,1)≈8-π/6 rtol=1e-12
        @test all(isapprox.(occ.get_center_of_mass(3,1),(1.0,1.0,1.0);atol=1e-12))
        # the same tensor as the native `cut(box, sphere)` (Gmsh
        # 5.280973455774 for both)
        I=occ.get_matrix_of_inertia(3,1)
        Iexact=64/12-0.4*(π/6)*0.25
        @test I[1]≈Iexact rtol=1e-8
        @test I[5]≈Iexact rtol=1e-8
        @test I[9]≈Iexact rtol=1e-8
        @test maximum(abs,I[[2,3,4,6,7,8]])<=1e-8
        @test occ.get_mass(2,7)≈π rtol=1e-12
        @test all(isapprox.(occ.get_center_of_mass(2,7),(1.0,1.0,1.0);atol=1e-12))
        @test A.model.get_type(2,7)=="Sphere"
        loops,faces=occ.get_surface_loops(1)
        @test length(loops)==2
        @test [sort(collect(f)) for f in faces]==[[1,2,3,4,5,6],[7]]
        # the cavity face is used reversed, as in Gmsh's (2,-7)
        @test last(A.model.get_boundary([(3,1)],false,true))==(2,-7)
        @test sort(A.model.get_boundary([(2,7)],false,false))==
            [(1,13),(1,13),(1,14),(1,15)]
        poles=sort([collect(A.model.get_value(0,t,Float64[])) for t in (9,10)])
        @test isapprox(poles[1],[1.0,1.0,0.5];atol=1e-12)
        @test isapprox(poles[2],[1.0,1.0,1.5];atol=1e-12)
        @test occ.get_mass(1,13)≈π/2 rtol=1e-12
        @test A.model.get_parametrization_bounds(1,13)==([-π/2],[π/2])
        # meshes like Gmsh (514 nodes at MeshSizeMax 0.3 there)
        A.option("Mesh.MeshSizeMax",0.3)
        A.mesh.generate(3)
        @test length(A.mesh.get_nodes()[1])>100
        # highestDimOnly=false returns the cavity's sub-entities as well
        A.model.add("all")
        all_out=occ.import_shapes(joinpath(FIX,"occ_step_box_spherical_void.step");
                                  highestDimOnly=false)
        @test all_out[1]==(3,1)
        @test count(x->x[1]==2,all_out)==7
        occ.synchronize()
        @test [length(A.model.get_entities(d)) for d in 0:3]==[10,15,7,1]
        # malformed cavity shells fail cleanly and leave the model untouched
        src=read(joinpath(FIX,"occ_step_box_spherical_void.step"),String)
        dir=mktempdir()
        A.model.add("bad")
        occ.add_box(0,0,0,1,1,1)
        before=occ.get_entities()
        for (label,from,to,msg) in (
                ("missing","#345 = ORIENTED_CLOSED_SHELL('',*,#346,.F.);",
                 "#345 = ORIENTED_CLOSED_SHELL('',*,#999,.F.);",
                 "references a missing shell"),
                ("noflag","#345 = ORIENTED_CLOSED_SHELL('',*,#346,.F.);",
                 "#345 = ORIENTED_CLOSED_SHELL('',*,#346,\$);",
                 "has no orientation flag"),
                ("open","#346 = CLOSED_SHELL('',(#347));",
                 "#346 = OPEN_SHELL('',(#347));","references OPEN_SHELL"),
                ("offpole","#351 = CARTESIAN_POINT('',(1.,1.,0.5));",
                 "#351 = CARTESIAN_POINT('',(1.5,1.,1.));",
                 "is not at a sphere pole"))
            @test occursin(from,src)
            path=joinpath(dir,label*".step")
            write(path,replace(src,from=>to))
            @test occursin(msg,_errtext(()->occ.import_shapes(path)))
            @test occ.get_entities()==before
        end
        @test occ.add_point(5,5,5)==9
        # the same pole-vertex sphere as a free surface (a sphere whose volume
        # Gmsh removed): [(2,1)], 2 points, 3 curves, area 4π·0.7², centre
        # (1,2,3) in Gmsh 4.15.2; it was refused as a non-EDGE_LOOP bound
        A.model.add("free")
        @test occ.import_shapes(joinpath(FIX,"occ_step_sphere_surface.step"))==[(2,1)]
        occ.synchronize()
        @test [length(A.model.get_entities(d)) for d in 0:3]==[2,3,1,0]
        @test occ.get_mass(2,1)≈4π*0.49 rtol=1e-12
        @test all(isapprox.(occ.get_center_of_mass(2,1),(1.0,2.0,3.0);atol=1e-12))
    finally
        A.finalize()
    end
end

@testset "STEP highestDimOnly binds no lower-dimensional roots (Gmsh 4.15.2)" begin
    # Gmsh 4.15.2's `_multiBind` stops after the solids when highestDimOnly
    # is set: a box written next to a free rectangle imports as the box alone
    # (8 points, 12 curves, 6 surfaces); the rectangle was still bound as a
    # seventh surface. With highestDimOnly=false both come back (12, 16, 7, 1).
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        path=joinpath(FIX,"occ_step_box_free_face.step")
        @test occ.import_shapes(path)==[(3,1)]
        occ.synchronize()
        @test [length(A.model.get_entities(d)) for d in 0:3]==[8,12,6,1]
        @test occ.get_entities(2)==[(2,t) for t in 1:6]
        # later entities number like Gmsh: no hidden tags were consumed
        @test occ.add_point(9,9,9)==9
        A.model.add("all")
        out=occ.import_shapes(path;highestDimOnly=false)
        @test out[1:8]==[(3,1),(2,1),(2,2),(2,3),(2,4),(2,5),(2,6),(2,7)]
        @test length(out)==92
        occ.synchronize()
        @test [length(A.model.get_entities(d)) for d in 0:3]==[12,16,7,1]
        @test occ.get_mass(2,7)≈2.0 rtol=1e-12
    finally
        A.finalize()
    end
end

@testset "Plane faces take the exact pcurve of a hole circle wound against them" begin
    # Gmsh 4.15.2 writes cut(box 2x2x1, cylinder r=0.4) to IGES with every
    # hole circle's normal opposite to its face's plane axis. Only circles
    # agreeing with the axis got the exact 2-D circle; the others got a
    # 17-sample fitted projection and the holed faces measured 3.4979419
    # instead of 4-0.16π = 3.4973452 (Gmsh 3.4973452). Wound against the
    # plane, the trace is the clockwise circle neg2d(circ2d).
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        occ.import_shapes(joinpath(FIX,"occ_iges_gmsh_holed_box.igs"))
        occ.synchronize()
        holed=[t for (_,t) in A.model.get_entities(2)
               if A.model.get_type(2,t)=="Plane" && 3<occ.get_mass(2,t)<3.9]
        @test length(holed)==2
        for t in holed
            @test occ.get_mass(2,t)≈4-0.16π rtol=1e-12
            c=occ.get_center_of_mass(2,t)
            @test c[1]≈1 && c[2]≈1
        end
    finally
        A.finalize()
    end
end

@testset "IGES highestDimOnly binds no lower-dimensional roots (Gmsh 4.15.2)" begin
    # iges_occ_curves.igs holds three curves and a free 116 point. Gmsh
    # 4.15.2 returns the curves for highestDimOnly=true and binds 4 points
    # (the free point is not transferred); with false it returns the curves,
    # their points and the free point, entities [5,3,0,0]. The STEP/IGES
    # dispatch always imported IGES with highestDimOnly=false and filtered the
    # result, leaving the free point bound.
    # The file declares metres: Gmsh's points are (0,0,0), (3000,1000,0),
    # (-500,500,0), (1500,500,0) and, for false only, the free (5000,5000,5000)
    # mm; its all-tiers box is [-1000,0,0,5000,5000,5000]. (How many curve end
    # points the reader shares is the IGES reader's business; here the free
    # point must be bound only with false.)
    A.initialize()
    try
        A.option("General.Terminal",0); occ=A.model.occ
        path=joinpath(FIX,"iges_occ_curves.igs")
        free(p)=isapprox(collect(p),[5000.0,5000.0,5000.0];atol=1e-9)
        points()=[A.model.get_value(0,t,Float64[]) for (_,t) in A.model.get_entities(0)]
        @test occ.import_shapes(path)==[(1,1),(1,2),(1,3)]
        occ.synchronize()
        @test length(A.model.get_entities(1))==3
        top=points()
        @test !any(free,top)
        A.model.add("all")
        out=occ.import_shapes(path;highestDimOnly=false)
        @test out[1:3]==[(1,1),(1,2),(1,3)]
        @test count(x->x[1]==0,out)==7
        occ.synchronize()
        @test length(A.model.get_entities(1))==3
        all_points=points()
        @test count(free,all_points)==1
        @test length(all_points)==length(top)+1
        @test collect(A.model.get_bounding_box(-1,-1))≈[-1000,0,0,5000,5000,5000] atol=1e-6
    finally
        A.finalize()
    end
end

@testset "STEP free curves and points (GEOMETRIC_CURVE_SET, Gmsh 4.15.2)" begin
    # Gmsh 4.15.2 writes free curves and points as wireframe products: each
    # curve a TRIMMED_CURVE (here over a LINE, a CIRCLE and a B-spline) in a
    # GEOMETRIC_CURVE_SET, the points one more set. They were never imported:
    # a box with them read back as [8,12,6,1] for highestDimOnly=false and a
    # file of curves alone was refused. Gmsh reads the box file as the box
    # for true and as 92 dimtags with entities [18,15,6,1] for false (free
    # curves and points unnamed), the curves-only file as [3,2,0,0] (true)
    # and [4,2,0,0] (false).
    A.initialize()
    try
        A.option("General.Terminal",0); occ=A.model.occ
        value(d,t,u=Float64[])=collect(A.model.get_value(d,t,u))
        path=joinpath(FIX,"occ_step_box_free_curves.step")
        @test occ.import_shapes(path)==[(3,1)]
        occ.synchronize()
        @test [length(A.model.get_entities(d)) for d in 0:3]==[8,12,6,1]
        A.model.add("all")
        out=occ.import_shapes(path;highestDimOnly=false)
        @test length(out)==92 && out[1]==(3,1) && out[32:34]==[(1,13),(1,14),(1,15)]
        @test out[end-9:end]==[(0,t) for t in 9:18]
        occ.synchronize()
        @test [length(A.model.get_entities(d)) for d in 0:3]==[18,15,6,1]
        @test [A.model.get_type(1,t) for t in 13:15]==["Line","Circle","BSpline"]
        @test all(isempty(A.model.get_entity_name(1,t)) for t in 13:15)
        @test occ.get_mass(1,13)≈sqrt(2) rtol=1e-11
        @test occ.get_mass(1,14)≈0.85 rtol=1e-11
        # the cubic (8,0,0),(9,1,0),(10,0,0.5),(11,1,1): 3.44744717067020
        # by 30-digit quadrature (Gmsh 4.15.2 3.44745078, 1e-6 off)
        @test occ.get_mass(1,15)≈3.4474471706702025 rtol=1e-12
        lo,hi=A.model.get_parametrization_bounds(1,14)
        @test lo[1]≈0.3 && hi[1]≈2.0
        @test value(0,9)≈[3,0,0] && value(0,10)≈[4,1,0]
        @test value(0,11)≈[6.477668245,0.147760103,0] atol=1e-9
        @test value(0,13)≈[8,0,0] && value(0,14)≈[11,1,1]
        @test value(0,15)≈[6,0,0] && value(0,18)≈[13,2,3]
        A.model.add("wires")
        wires=joinpath(FIX,"occ_step_free_curves_only.step")
        @test occ.import_shapes(wires)==[(1,1),(1,2)]
        occ.synchronize()
        @test [length(A.model.get_entities(d)) for d in 0:3]==[3,2,0,0]
        @test occ.get_mass(1,1)≈sqrt(5) rtol=1e-11
        @test occ.get_mass(1,2)≈2π rtol=1e-11
        A.model.add("wires_all")
        @test occ.import_shapes(wires;highestDimOnly=false)==
            [(1,1),(1,2),(0,1),(0,2),(0,3),(0,3),(0,4)]
        occ.synchronize()
        @test [length(A.model.get_entities(d)) for d in 0:3]==[4,2,0,0]
    finally
        A.finalize()
    end
    # Trims as OpenCASCADE's Geom_TrimmedCurve reads them: a line or a
    # B-spline runs from the first trim to the second whatever the sense
    # flag; a circle or an ellipse runs from the first to the second along
    # (.T.) or against (.F.) its parametrization, the start brought into
    # [0, 2π). Variants of the curves-only file: (curve, bounds, start, end,
    # length) from Gmsh 4.15.2 (ellipse lengths by 25-digit quadrature;
    # Gmsh's are 1.3e-3 and 1.4e-4 off).
    # (a checkout may give the fixture CRLF line ends)
    source=replace(read(joinpath(FIX,"occ_step_free_curves_only.step"),String),"\r\n"=>"\n")
    line="#42 = TRIMMED_CURVE('',#43,(#47,PARAMETER_VALUE(0.)),(#48,\n    PARAMETER_VALUE(2.2360679775)),.T.,.PARAMETER.);"
    circle="#69 = TRIMMED_CURVE('',#70,(#75,PARAMETER_VALUE(0.)),(#76,\n    PARAMETER_VALUE(6.28318530718)),.T.,.PARAMETER.);"
    trim(t,a,b,s)="#$t = TRIMMED_CURVE('',#$(t+1),(PARAMETER_VALUE($a)),(PARAMETER_VALUE($b)),.$s.,.PARAMETER.);"
    p05=[0.5,1.0,0.0]/sqrt(5)
    cases=(
        ([line=>trim(42,2.2360679775,0.5,"F")],
         (1,(-2.2360679775,-0.5),[1,2,0],p05,1.7360679775)),
        ([line=>trim(42,0.5,2.2360679775,"F")],
         (1,(0.5,2.2360679775),p05,[1,2,0],1.7360679775)),
        ([line=>trim(42,2.2360679775,0.5,"T")],
         (1,(-2.2360679775,-0.5),[1,2,0],p05,1.7360679775)),
        ([line=>"#42 = TRIMMED_CURVE('',#43,(#48),(#47),.F.,.CARTESIAN.);"],
         (1,(-sqrt(5),0.0),[1,2,0],[0,0,0],sqrt(5))),
        ([circle=>trim(69,0.0,1.5707963267949,"F")],
         (2,(0.0,1.5π),[6,0,0],[5,1,0],1.5π)),
        ([circle=>trim(69,1.5707963267949,0.0,"F")],
         (2,(1.5π,2π),[5,1,0],[6,0,0],0.5π)),
        ([circle=>trim(69,1.5707963267949,0.0,"T")],
         (2,(0.5π,2π),[5,1,0],[6,0,0],1.5π)),
        ([circle=>trim(69,-1.0,8.0,"T")],
         (2,(2π-1,8.0),[5+cos(1),-sin(1),0],[5+cos(8),sin(8),0],9-2π)),
        (["#70 = CIRCLE('',#71,1.);"=>"#70 = ELLIPSE('',#71,2.,1.);",
          circle=>trim(69,5.5,1.0,"F")],
         (2,(2π-5.5,2π-1),[5+2cos(5.5),sin(5.5),0],[5+2cos(1),sin(1),0],
          7.400617787887468907)),
        (["#70 = CIRCLE('',#71,1.);"=>"#70 = ELLIPSE('',#71,2.,1.);"],
         (2,(0.0,2π),[7,0,0],[7,0,0],9.688448220547676198)),
        ([line=>"#42 = POLYLINE('',(#47,#48,#200,#201));",
          "ENDSEC;\nEND-ISO"=>"#200 = CARTESIAN_POINT('',(3.,1.,0.));\n" *
              "#201 = CARTESIAN_POINT('',(1.,3.,0.5));\nENDSEC;\nEND-ISO"],
         (1,(0.0,3.0),[0,0,0],[1,3,0.5],sqrt(5)+sqrt(5)+sqrt(8.25))),
        (["SI_UNIT(.MILLI.,.METRE.)"=>"SI_UNIT(\$,.METRE.)"],
         (2,(0.0,2π),[6000,0,0],[6000,0,0],2000π)),
        (["GEOMETRIC_CURVE_SET"=>"GEOMETRIC_SET"],
         (1,(0.0,sqrt(5)),[0,0,0],[1,2,0],sqrt(5))))
    mktempdir() do dir
        for (edits,(c,(lo,hi),a,b,len)) in cases
            text=source
            for (old,new) in edits
                @test occursin(old,text)
                text=replace(text,old=>new)
            end
            file=joinpath(dir,"variant.step"); write(file,text)
            A.initialize()
            try
                A.option("General.Terminal",0); occ=A.model.occ
                @test length(occ.import_shapes(file))==2
                occ.synchronize()
                l,h=A.model.get_parametrization_bounds(1,c)
                @test l[1]≈lo atol=1e-9
                @test h[1]≈hi atol=1e-9
                @test collect(A.model.get_value(1,c,[l[1]]))≈a atol=1e-9
                @test collect(A.model.get_value(1,c,[h[1]]))≈b atol=1e-9
                @test occ.get_mass(1,c)≈len rtol=1e-12
            finally
                A.finalize()
            end
        end
    end
end
