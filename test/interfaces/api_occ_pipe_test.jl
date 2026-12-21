# `model.occ.addPipe` — `BRepOffsetAPI_MakePipe` semantics via sampled
# parallel-transport section lofting: the profile transports rigidly
# along spine stations (conic densify at π/16, free-form 16 spans) and
# the transported wires feed `addThruSections`. A straight spine with a
# circle profile yields an exact rational cylinder; an arc spine
# approximates the torus segment.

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

@testset "occ.add_pipe" begin
    occ=_occ_setup()
    try
        # ── straight spine, circle profile → exact cylinder ──────────
        # Circle r=0.5 in the xy-plane at the spine start (0,0,0);
        # spine = line z:0→1. Two-station loft = exact rational
        # cylinder, lateral area 2πr·h = π.
        wc=occ.add_wire([occ.add_circle(0.0,0.0,0.0,0.5)])
        pa=occ.add_point(0.0,0.0,0.0); pb=occ.add_point(0.0,0.0,1.0)
        ws=occ.add_wire([occ.add_line(pa,pb)])
        out=occ.add_pipe(wc,ws)
        @test !isempty(out)
        f=first(dt for dt in out if dt[1]==2)[2]
        @test occ.get_mass(2,f)≈π atol=1e-8
        # The circular sections attain all extrema of the ruled patch.
        # The rational control polygon reaches twice the radius.
        padded(z)=[-0.5-1e-7,-0.5-1e-7,z-1e-7,0.5+1e-7,0.5+1e-7,z+1+1e-7]
        @test collect(occ.get_bounding_box(2,f))≈padded(0.0) atol=1e-12

        # ── face profile → solid pipe (exact cylinder volume) ────────
        dk=occ.add_disk(0.0,0.0,2.0,0.5,0.5)
        wsp=occ.add_wire([occ.add_line(occ.add_point(0.0,0.0,2.0),
                                       occ.add_point(0.0,0.0,3.0))])
        v=occ.add_pipe((2,dk),wsp)
        vt=v isa Integer ? v : first(dt for dt in v if dt[1]==3)[2]
        @test vt>0
        @test occ.get_mass(3,vt)≈π*0.25 atol=1e-8
        c=occ.get_center_of_mass(3,vt)
        @test c[1]≈0.0 atol=1e-9
        @test c[2]≈0.0 atol=1e-9
        @test c[3]≈2.5 atol=1e-9
        @test collect(occ.get_bounding_box(3,vt))≈padded(2.0) atol=1e-12
        occ.synchronize()
        @test collect(A.model.get_bounding_box(2,f))≈padded(0.0) atol=1e-12
        @test collect(A.model.get_bounding_box(3,vt))≈padded(2.0) atol=1e-12

        # ── arc spine → quarter-torus tube ───────────────────────────
        # Spine: 90° circle arc r=1 in the xy plane from (1,0,0) to
        # (0,1,0); profile circle r=0.3 centered at (1,0,0) in the
        # xz-plane (normal +y, matching the start tangent).
        sc=occ.add_point(0.0,0.0,0.0)
        sp1=occ.add_point(1.0,0.0,0.0); sp2=occ.add_point(0.0,1.0,0.0)
        wsa=occ.add_wire([occ.add_circle_arc(sp1,sc,sp2)])
        prc=occ.add_wire([occ.add_circle(1.0,0.0,0.0,0.3;
                                         zAxis=[0.0,1.0,0.0])])
        tout=occ.add_pipe(prc,wsa)
        @test !isempty(tout)
        # Quarter-torus lateral area: (2πr)(arc len) = 2π·0.3·(π/2) =
        # 0.3π² ≈ 2.96; the lofted patch is a dense-section
        # approximation (within a few percent).
        At=sum(dt[1]==2 ? occ.get_mass(2,dt[2]) : 0.0 for dt in tout)
        @test At≈0.3*π*π rtol=3e-2
        occ.synchronize()

        # ── atomicity ────────────────────────────────────────────────
        @test occursin("unknown",_errtext(()->occ.add_pipe(99999,ws)))
        @test occursin("unknown",_errtext(()->occ.add_pipe(wc,99999)))
        @test occursin("unknown",_errtext(()->occ.add_pipe((2,99999),ws)))
    finally
        A.finalize()
    end
end

@testset "addPipe refuses holes and leaves no debris on failure" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        # an annulus 1/0.5 swept by 1 is 3π/4 (Gmsh 4.15.2 2.35619); the
        # loft of the outer wire alone filled the hole and measured π
        co=occ.add_curve_loop([occ.add_circle(0,0,0,1)])
        ci=occ.add_curve_loop([occ.add_circle(0,0,0,0.5)])
        f=occ.add_plane_surface([co,ci])
        w=occ.add_wire([occ.add_line(occ.add_point(0,0,0),occ.add_point(0,0,1))])
        m=A.CURRENT[]; k0=deepcopy(m.occ_kernel)
        @test_throws ArgumentError occ.add_pipe((2,f),w)
        @test m.occ_kernel==k0
        # a cylinder's lateral face has no planar section: the loft fails
        # after the transported sections were bound
        A.model.add("lateral")
        occ.add_cylinder(0,0,0,0,0,1,0.5); occ.synchronize()
        lat=only(t for (d,t) in A.model.get_entities(2)
                 if A.model.get_type(2,t)=="Cylinder")
        w=occ.add_wire([occ.add_line(occ.add_point(0,0,0),occ.add_point(2,0,0))])
        m=A.CURRENT[]; k0=deepcopy(m.occ_kernel); e0=occ.get_entities()
        threw=try
            occ.add_pipe((2,lat),w); false
        catch err
            err isa ArgumentError || rethrow(); true
        end
        if threw
            @test m.occ_kernel==k0
            @test occ.get_entities()==e0
        end
    finally
        A.finalize()
    end
end

@testset "addPipe binds the pipe and nothing else (Gmsh 4.15.2)" begin
    # BRepOffsetAPI_MakePipe binds the swept solid or shell only. Tessella
    # left every transported station section bound: a disk swept along a
    # quarter circle gave 13 points and 14 curves where Gmsh has 6 and 5.
    # New wires and shells follow the old maxima without gaps.
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        arc()=begin
            c0=occ.add_point(0,0,0); s1=occ.add_point(1,0,0); s2=occ.add_point(0,1,0)
            occ.add_wire([occ.add_circle_arc(s1,c0,s2)])
        end
        line(z0,z1)=occ.add_wire([occ.add_line(occ.add_point(0,0,z0),
                                               occ.add_point(0,0,z1))])
        # (profile, spine, Gmsh counts, result dimension, mass, rtol,
        #  new wires, new shells)
        cases=[
            (()->((2,occ.add_disk(1,0,0,0.2,0.2;zAxis=[0,1,0])),arc()),
             [6,5,4,1],3,π*0.04*π/2,1e-5,3,1),
            (()->(occ.add_wire([occ.add_circle(1,0,0,0.3;zAxis=[0,1,0])]),arc()),
             [6,5,1,0],2,2.96088132,3e-2,1,0),
            (()->(occ.add_wire([occ.add_circle(0,0,0,0.5)]),line(0,1)),
             [5,5,1,0],2,π,1e-12,1,0),
            (()->((2,occ.add_disk(0,0,2,0.5,0.5)),line(2,3)),
             [5,5,4,1],3,π*0.25,1e-12,3,1)]
        for (i,(build,counts,dim,mass,rtol,nw,ns)) in enumerate(cases)
            A.model.add("pipe$i")
            profile,spine=build()
            w0=occ.get_max_tag(-1); s0=occ.get_max_tag(-2)
            out=occ.add_pipe(profile,spine)
            occ.synchronize()
            @test [length(A.model.get_entities(d)) for d in 0:3]==counts
            @test [d for (d,_) in out]==[dim]
            @test occ.get_mass(dim,out[1][2])≈mass rtol=rtol
            @test (occ.get_max_tag(-1),occ.get_max_tag(-2))==(w0+nw,s0+ns)
        end
    finally
        A.finalize()
    end
end

@testset "addPipe sweeps a curve given as (1, tag), as Gmsh does" begin
    # Gmsh's addPipe dimTags name entities: (1,t) is curve t. Tessella read
    # t as a wire tag. Gmsh 4.15.2: circle r=0.5 along z from 0 to 1 is one
    # face of area π, [5,5,1,0] entities, one new wire.
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        c=occ.add_circle(0,0,0,0.5)
        w=occ.add_wire([occ.add_line(occ.add_point(0,0,0),occ.add_point(0,0,1))])
        w0=occ.get_max_tag(-1)
        out=occ.add_pipe((1,c),w)
        occ.synchronize()
        @test [d for (d,_) in out]==[2]
        @test occ.get_mass(2,out[1][2])≈π rtol=1e-12
        @test [length(A.model.get_entities(d)) for d in 0:3]==[5,5,1,0]
        @test occ.get_max_tag(-1)==w0+1
        @test occursin("unknown",_errtext(()->occ.add_pipe((1,999),w)))
        @test occursin("dimension",_errtext(()->occ.add_pipe((0,1),w)))
    finally
        A.finalize()
    end
end
