# `model.occ.addThickSolid` — `BRepOffsetAPI_MakeThickSolid` on planar
# solids: the offset body is the half-space intersection of shifted
# kept-face planes + unshifted excluded-face planes; the shell wall is a
# boolean difference. Curved solids reject loudly.
using Test
using Tessella
const A=Tessella.API

function _occ_setup()
    A.initialize()
    return A.model.occ
end

function _errtext(f)
    try
        f()
    catch err
        return sprint(showerror,err)
    end
    return ""
end

@testset "occ.add_thick_solid" begin
    occ=_occ_setup()
    try
        # ── no face excluded: MakeThickSolidByJoin offsets the solid ─
        # Box [0,2]³, offset −0.2: the offset solid [0.2,1.8]³ (Gmsh
        # 4.15.2 4.096; the hollow box 8 − 1.6³ was Tessella's reading).
        b=occ.add_box(0.,0.,0.,2.,2.,2.)
        t=occ.add_thick_solid(b,Int[],-0.2)
        @test t>0
        @test occ.get_mass(3,t)≈1.6^3 rtol=1e-12
        xmin,ymin,zmin,xmax,ymax,zmax=occ.get_bounding_box(3,t)
        @test xmin≈0.2 atol=1e-6
        @test xmax≈1.8 atol=1e-6

        # ── open-top box: exclude the +z face ───────────────────────
        gmsh_faces=[t for (d,t) in occ.get_entities(2)]
        # identify the top face: its centroid z == 2
        top=-1
        for f in gmsh_faces
            _,_,z=occ.get_center_of_mass(2,f)
            z≈2.0 && (top=f)
        end
        @test top>0
        t2=occ.add_thick_solid(b,[top],-0.2)
        @test t2>0
        # inner body: sides shrink to [0.2,1.8]² but the open top keeps
        # the cavity running to z=2 → inner volume = 1.6·1.6·1.8 = 4.608
        @test occ.get_mass(3,t2)≈8.0-1.6*1.6*1.8 atol=1e-6

        # ── outward offsets round every convex edge and corner ──────
        # (GeomAbs_Arc joins: cylinders and spheres). Gmsh 4.15.2: open top
        # +0.2 4.51941 (Tessella's sharp walls 4.672); no face excluded,
        # its rounded solid comes out inside-out (−13.5875). Both refuse.
        @test occursin("outward",_errtext(()->occ.add_thick_solid(b,[top],0.2)))
        @test occursin("outward",_errtext(()->occ.add_thick_solid(b,Int[],0.2)))

        # ── non-box planar solid: triangular prism wedge ────────────
        # Wedge: right triangle base (legs 3 along x, 2 along y),
        # height 1. Faces: bottom/top triangles + 3 side quads.
        p1=occ.add_point(0.,0.,0.); p2=occ.add_point(3.,0.,0.)
        p3=occ.add_point(0.,2.,0.)
        p4=occ.add_point(0.,0.,1.); p5=occ.add_point(3.,0.,1.)
        p6=occ.add_point(0.,2.,1.)
        l1=occ.add_line(p1,p2); l2=occ.add_line(p2,p3); l3=occ.add_line(p3,p1)
        l4=occ.add_line(p4,p5); l5=occ.add_line(p5,p6); l6=occ.add_line(p6,p4)
        l7=occ.add_line(p1,p4); l8=occ.add_line(p2,p5); l9=occ.add_line(p3,p6)
        # Wires wound so every face normal is outward (negative first
        # tag binds w.Reversed()).
        wb=occ.add_wire([-l2,l3,l1])      # bottom: −z
        wt=occ.add_wire([l4,l5,l6])       # top: +z
        ws1=occ.add_wire([l1,l8,l4,l7])   # y=0 face: −y
        ws2=occ.add_wire([l2,l9,l5,l8])   # hypotenuse: +(2,3,0)/√13
        ws3=occ.add_wire([-l9,l6,l7,l3])  # x=0 face: −x
        fb=occ.add_plane_surface([wb]); ft=occ.add_plane_surface([wt])
        fs1=occ.add_plane_surface([ws1]); fs2=occ.add_plane_surface([ws2])
        fs3=occ.add_plane_surface([ws3])
        sl=occ.add_surface_loop([fb,ft,fs1,fs2,fs3])
        wv=occ.add_volume([sl])
        @test occ.get_mass(3,wv)≈3.0 atol=1e-6     # V = ½·3·2·1
        wt2=occ.add_thick_solid(wv,Int[],-0.2)
        @test wt2>0
        # the prism shrunk by 0.2 on every face: the triangle scales about
        # its incentre by 1 − 0.2/r (inradius r = (3+2−√13)/2), the height
        # loses 0.4 (Gmsh 4.15.2 0.9154448725)
        r=(5-sqrt(13))/2
        @test occ.get_mass(3,wt2)≈3*(1-0.2/r)^2*0.6 rtol=1e-12

        # ── curved solid rejects loudly ─────────────────────────────
        cyl=occ.add_cylinder(0.,0.,0.,0.,0.,2.,1.)
        @test occursin("planar",_errtext(()->occ.add_thick_solid(cyl,Int[],-0.1)))

        # ── atomicity ───────────────────────────────────────────────
        nvol=length(occ.get_entities(3))
        @test occursin("unknown",_errtext(()->occ.add_thick_solid(99999,Int[],-0.1)))
        @test_throws ArgumentError occ.add_thick_solid(b,Int[],0.0)
        @test occursin("not a face",_errtext(()->
            occ.add_thick_solid(b,[99999],-0.1)))
        @test length(occ.get_entities(3))==nvol
    finally
        A.finalize()
    end
end

@testset "addThickSolid onto a taken tag leaves the kernel unchanged" begin
    # Gmsh rejects the tag before building anything; the offset solid's
    # points, faces and shells must not survive the refusal either.
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        b=occ.add_box(0,0,0,2,2,2); occ.synchronize()
        m=A.CURRENT[]; k0=deepcopy(m.occ_kernel); e0=occ.get_entities()
        @test_throws ArgumentError occ.add_thick_solid(b,[6],-0.2;tag=b)
        @test m.occ_kernel==k0
        @test occ.get_entities()==e0
        occ.synchronize()
        @test [length(A.model.get_entities(d)) for d in 0:3]==[8,12,6,1]
    finally
        A.finalize()
    end
end

@testset "addThickSolid reads tag 0 as unset, like _multiBind" begin
    # Gmsh 4.15.2: next to box 1, tag=0 gives (3,2) and tag=7 (3,7); a bound
    # Volume[0] refuses tag 0 ("OpenCASCADE volume with tag 0 already
    # exists"). Tessella bound Volume[0].
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        b=occ.add_box(5,0,0,1,1,1)
        @test occ.add_thick_solid(b,Int[],-0.1;tag=0)==2
        @test occ.add_thick_solid(b,Int[],-0.1;tag=7)==7
        A.model.add("taken")
        @test occ.add_box(0,0,0,1,1,1;tag=0)==0
        b=occ.add_box(5,0,0,1,1,1)
        k0=deepcopy(A.CURRENT[].occ_kernel)
        @test occursin("already exists",_errtext(()->
            occ.add_thick_solid(b,Int[],-0.1;tag=0)))
        @test A.CURRENT[].occ_kernel==k0
    finally
        A.finalize()
    end
end

@testset "addThickSolid follows MakeThickSolidByJoin (Gmsh 4.15.2)" begin
    # No face excluded: the offset solid itself, 4.096 for a 2-box offset by
    # -0.2 (Tessella built the hollow box, 3.904, two shells); one face
    # excluded: the open shell, 3.392. Both leave [16,24,12,2] entities.
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        for (excluded,mass,nshell) in ((false,4.096,1),(true,3.392,1))
            A.model.add("thick$excluded")
            b=occ.add_box(0,0,0,2,2,2); occ.synchronize()
            top=[t for (d,t) in A.model.get_entities(2)
                 if abs(occ.get_center_of_mass(2,t)[3]-2)<1e-9]
            v=occ.add_thick_solid(b,excluded ? top : Int[],-0.2)
            occ.synchronize()
            @test v==2
            @test occ.get_mass(3,v)≈mass rtol=1e-12
            @test [length(A.model.get_entities(d)) for d in 0:3]==[16,24,12,2]
            @test length(A.CURRENT[].occ_kernel.shapes[
                A.CURRENT[].occ_kernel.bindings[(3,v)]].children)==nshell
        end
    finally
        A.finalize()
    end
end

@testset "An open thick solid orients its rim like the excluded face" begin
    # The rim on the excluded face's plane reuses that face's outer wire and
    # always entered the shell unreversed: excluding a box face whose own
    # use is reversed (face 1, x = min) turned the rim inwards and measured
    # 4.35417 instead of Gmsh 4.15.2's 8.6875 (2x3x4 box, offset -0.25),
    # rotated and moved or not. The top face (6) was right: 9.9375.
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        for (moved,face,mass) in ((false,1,8.6875),(true,1,8.6875),
                                  (false,6,9.9375),(true,6,9.9375))
            A.model.add("rim$moved$face")
            org=moved ? (1000.0,-500.0,200.0) : (0.0,0.0,0.0)
            b=occ.add_box(org...,2,3,4)
            moved && occ.rotate([(3,b)],org...,1,1,0,0.7)
            occ.synchronize()
            v=occ.add_thick_solid(b,[face],-0.25)
            @test occ.get_mass(3,v)≈mass rtol=1e-11
        end
    finally
        A.finalize()
    end
end
