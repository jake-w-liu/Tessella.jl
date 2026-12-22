# `model.occ.revolve` — `OCC_Internals::revolve` rotational sweeps
# (`BRepPrimAPI_MakeRevol`) on the pending-shape kernel. Bounded
# coverage: at angle 2·Pi, points sweep rim circles, line edges sweep
# cylinder/cone lateral records or annulus/disk plane faces, a
# single-wire all-line plane face in an axial plane sweeps a revolved
# solid (compact cylinder/cone encodings when the boundary matches a
# primitive layout, the `:revolved` Pappus encoding otherwise), and a
# full-circle disk pierced by an in-plane axis reuses the torus
# publication. Output ordering follows upstream's `getReturnedShapes`
# reorder — `[top (dim-1), body (dim), laterals …]` per input, grouped
# by ascending dimension; at the closed angle the rotated top
# coincides with the profile so the source entity answers as top.
# Rim circles/meridian faces deduplicate across shared profile
# sub-entities; swept rim circles bind to the source vertices.
# `numElements`/`heights`/`recombine` transport onto the Julia-native
# Layers machinery (the upstream `ExtrudeMesh` attachment). Partial
# angles sweep sector topology: rim arcs, rotated "top" copies and the
# two meridian caps bound the wedge. An axial circle sweeps a torus.
# A full turn drops the layer specification.

using Test
using Tessella
const A=Tessella.API
const M=Tessella.Model

function _occ_setup()
    A.initialize()
    return A.model.occ
end

_current_model()=A._with_model(identity)
_kernel()=A._with_model(m->m.occ_kernel)
_errtext(f)=(try;f();catch err;return sprint(showerror,err);end;"")

function _occ_counts()
    d=Dict{Int,Int}()
    for (dim,tag) in A.model.occ.get_entities()
        d[dim]=get(d,dim,0)+1
    end
    return d
end

# A rectangle in the xz meridian plane spanning rho_lo..rho_hi,
# h_lo..h_hi (all four corner radii >= 0).
function _meridian_rect(occ,rho_lo,rho_hi,h_lo,h_hi)
    ps=[occ.add_point(rho_lo,0.0,h_lo),occ.add_point(rho_hi,0.0,h_lo),
        occ.add_point(rho_hi,0.0,h_hi),occ.add_point(rho_lo,0.0,h_hi)]
    es=[occ.add_line(ps[1],ps[2]),occ.add_line(ps[2],ps[3]),
        occ.add_line(ps[3],ps[4]),occ.add_line(ps[4],ps[1])]
    return ps,es,occ.add_plane_surface([occ.add_wire(es)])
end

# A closed profile swept through a full turn has two seams. Each seam
# is one 3D edge with two distinct traces on the parameter rectangle.
function _check_revolved_seams(out)
    face=out[2][2]
    @test out[3]==out[4]
    lo,hi=A.model.get_parametrization_bounds(2,face)
    for (axis,edge) in ((1,out[1][2]),(2,out[3][2]))
        t=[0.1]
        fwd=A.model.reparametrize_on_surface(1,edge,t,face,1)
        rev=A.model.reparametrize_on_surface(1,edge,t,face,0)
        @test fwd[axis]≈(axis==1 ? hi[axis] : lo[axis]) atol=1e-12
        @test rev[axis]≈(axis==1 ? lo[axis] : hi[axis]) atol=1e-12
        xyz=A.model.get_value(1,edge,t)
        @test A.model.get_value(2,face,fwd)≈xyz atol=1e-10
        @test A.model.get_value(2,face,rev)≈xyz atol=1e-10
    end
end

@testset "occ.revolve point and line inputs" begin
    occ=_occ_setup()
    p=occ.add_point(3.0,0.0,1.0)
    out=occ.revolve([(0,p)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
    @test length(out)==2
    @test out[1]==(0,p)
    @test out[2][1]==1
    kernel=_kernel()
    eid=kernel.bindings[1,out[2][2]]
    eg=kernel.shapes[eid].geometry.geometry
    @test eg.occ===:circle
    @test eg.r≈3.0
    @test collect(eg.center)≈[0.0,0.0,1.0]
    @test collect(eg.n)≈[0.0,0.0,1.0]
    @test eg.t1-eg.t0==2pi
    # The rim circle binds both ends to the source vertex.
    a_id,b_id=kernel.shapes[eid].children
    @test a_id==b_id==kernel.bindings[0,p]

    # Axial line at rho=2, h in [0,3]: cylinder lateral + two rims.
    pa=occ.add_point(2.0,0.0,0.0)
    pb=occ.add_point(2.0,0.0,3.0)
    l=occ.add_line(pa,pb)
    out=occ.revolve([(1,l)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
    @test length(out)==4
    @test out[1]==(1,l)
    @test out[2][1]==2
    @test out[3][1]==1 && out[4][1]==1
    fid=kernel.bindings[2,out[2][2]]
    fg=kernel.shapes[fid].geometry
    @test fg.kind===:cylinder
    @test fg.geometry.radius≈2.0
    @test fg.geometry.height≈3.0
    @test collect(fg.geometry.center)≈[0.0,0.0,0.0]
    # The seam is the source edge; the wire has the canonical
    # [rim_hi, seam, rim_lo, seam] shape.
    uses=kernel.shapes[only(kernel.shapes[fid].children)].geometry.uses
    @test length(uses)==4
    @test uses[2][1]==kernel.bindings[1,l]
    @test uses[4][1]==kernel.bindings[1,l]
    occ.synchronize()
    @test occ.get_mass(out[2]...)≈2pi*2*3
    # Rim circles bind to the source vertices.
    for lat in out[3:4]
        rid=kernel.bindings[1,lat[2]]
        ra_id,rb_id=kernel.shapes[rid].children
        @test ra_id==rb_id
        @test kernel.shapes[rid].geometry.geometry.r≈2.0
    end

    # Radial line rho 1..4 at h=0: annulus face + two rims.
    pa=occ.add_point(1.0,0.0,0.0)
    pb=occ.add_point(4.0,0.0,0.0)
    l=occ.add_line(pa,pb)
    out=occ.revolve([(1,l)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
    @test length(out)==4
    fid=kernel.bindings[2,out[2][2]]
    fg=kernel.shapes[fid].geometry
    @test fg.kind===:plane
    @test length(kernel.shapes[fid].children)==2  # outer + hole wires
    @test occ.get_mass(out[2]...)≈pi*15

    # Slanted line (rho 1->3, h 0->2): cone lateral.
    pa=occ.add_point(1.0,0.0,0.0)
    pb=occ.add_point(3.0,0.0,2.0)
    l=occ.add_line(pa,pb)
    out=occ.revolve([(1,l)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
    fid=kernel.bindings[2,out[2][2]]
    fg=kernel.shapes[fid].geometry
    @test fg.kind===:cone
    @test fg.geometry.r1≈1.0 && fg.geometry.r2≈3.0
    @test occ.get_mass(out[2]...)≈pi*4*sqrt(8.0)

    # Descending child order (a=hi, b=lo): the seam's `lin2d` pcurve
    # maps the edge's own parameter to v: slant->0 on the u=2π leg.
    ld=occ.add_line(pb,pa)
    out=occ.revolve([(1,ld)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
    fid=kernel.bindings[2,out[2][2]]
    fg=kernel.shapes[fid].geometry
    @test fg.kind===:cone
    seid=kernel.bindings[1,ld]
    sg=kernel.shapes[seid].geometry.geometry
    pc=fg.geometry.pcurves[ld]
    @test M._occ_pcurve_d0(pc.fwd,sg.t0)[2]≈sqrt(8.0)
    @test M._occ_pcurve_d0(pc.fwd,sg.t1)[2]≈0.0 atol=1e-12
    @test M._occ_pcurve_d0(pc.rev,sg.t0)[2]≈sqrt(8.0)
    @test M._occ_pcurve_d0(pc.rev,sg.t1)[2]≈0.0 atol=1e-12

    # On-axis line and cross-meridian line reject.
    a=occ.add_point(0.0,0.0,0.0)
    b=occ.add_point(0.0,0.0,1.0)
    laxis=occ.add_line(a,b)
    @test_throws ArgumentError occ.revolve(
        [(1,laxis)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
    a=occ.add_point(1.0,0.0,0.0)
    b=occ.add_point(0.0,1.0,0.0)
    lcross=occ.add_line(a,b)
    @test_throws ArgumentError occ.revolve(
        [(1,lcross)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
end

@testset "occ.revolve planar profiles to solids" begin
    occ=_occ_setup()
    # Rectangle on the axis -> compact cylinder encoding.
    _,_,f=_meridian_rect(occ,0.0,2.0,0.0,5.0)
    out=occ.revolve([(2,f)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
    @test out[1]==(2,f)
    @test out[2][1]==3
    @test length(out)==5  # top, solid, 3 laterals (axis edge skips)
    kernel=_kernel()
    sid=kernel.bindings[3,out[2][2]]
    prim=kernel.shapes[sid].geometry.primitive
    @test prim.occ===:cylinder
    @test prim.record.radius≈2.0
    @test prim.record.height≈5.0
    @test occ.get_mass(out[2]...)≈pi*4*5
    @test collect(occ.get_center_of_mass(out[2]...))≈[0.0,0.0,2.5]
    # Shell: two disk caps + one cylinder, axis edge contributes none.
    shell=kernel.shapes[only(kernel.shapes[sid].children)]
    kinds=sort!([kernel.shapes[fid].geometry.kind
                 for (fid,_) in shell.geometry.uses])
    @test kinds==[:cylinder,:plane,:plane]

    # Triangle on the axis -> compact cone encoding.
    p0=occ.add_point(0.0,0.0,0.0)
    pa=occ.add_point(3.0,0.0,0.0)
    pb=occ.add_point(0.0,0.0,4.0)
    es=[occ.add_line(p0,pa),occ.add_line(pa,pb),occ.add_line(pb,p0)]
    f2=occ.add_plane_surface([occ.add_wire(es)])
    out=occ.revolve([(2,f2)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
    sid=kernel.bindings[3,out[2][2]]
    prim=kernel.shapes[sid].geometry.primitive
    @test prim.occ===:cone
    @test prim.record.r1≈3.0 && prim.record.r2≈0.0
    @test occ.get_mass(out[2]...)≈pi*9*4/3

    # Offset rectangle -> revolved annular solid, Pappus encoding.
    _,_,f=_meridian_rect(occ,1.0,2.0,0.0,1.0)
    n1=count(e->e[1]==1,occ.get_entities())
    out=occ.revolve([(2,f)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
    n2=count(e->e[1]==1,occ.get_entities())
    @test n2-n1==4  # four deduplicated rim circles
    sid=kernel.bindings[3,out[2][2]]
    prim=kernel.shapes[sid].geometry.primitive
    @test prim.occ===:revolved
    @test prim.record.V≈2pi*1.5*1
    @test prim.record.h_c≈0.5
    @test occ.get_mass(out[2]...)≈2pi*1.5*1
    @test collect(occ.get_center_of_mass(out[2]...))≈[0.0,0.0,0.5]
    @test collect(occ.get_bounding_box(3,out[2][2]))≈
        [-2.0,-2.0,0.0,2.0,2.0,1.0]
    shell=kernel.shapes[only(kernel.shapes[sid].children)]
    kinds=sort!([kernel.shapes[fid].geometry.kind
                 for (fid,_) in shell.geometry.uses])
    @test kinds==[:cylinder,:cylinder,:plane,:plane]
    # Every face's `σ·axis` (or implied normal for the quadrics)
    # points away from the material: the bottom cap reads -z at h=0,
    # the top +z, and exactly one of the two cylinders is reversed.
    for (fid,rev) in shell.geometry.uses
        g=kernel.shapes[fid].geometry
        g.kind===:plane || continue
        n=rev ? M._occ3_scale(g.geometry.axis,-1.0) : g.geometry.axis
        if g.geometry.center[3]≈0.0
            @test n[3]<0
        else
            @test n[3]>0
        end
    end
    @test Set([rev for (fid,rev) in shell.geometry.uses
               if kernel.shapes[fid].geometry.kind===:cylinder])==
        Set([true,false])

    # Disk in an axial plane -> compact torus publication.
    d=occ.add_disk(5.0,0.0,0.0,1.0,1.0;zAxis=[0.0,1.0,0.0])
    out=occ.revolve([(2,d)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
    @test length(out)==3
    @test out[1]==(2,d)
    @test out[2][1]==3
    @test out[3][1]==2
    @test occ.get_mass(out[2]...)≈2*pi*pi*5
    @test collect(occ.get_center_of_mass(out[2]...))≈[0.0,0.0,0.0] atol=1e-12
end

@testset "occ.revolve partial angles" begin
    occ=_occ_setup()
    kernel=_kernel()
    a=pi/2

    # Point -> rim arc over [0,a]; the rotated copy is the top.
    p=occ.add_point(2.0,0.0,0.0)
    out=occ.revolve([(0,p)],0.0,0.0,0.0,0.0,0.0,1.0,a)
    @test length(out)==2
    @test out[1][1]==0 && out[1][2]!=p
    @test out[2][1]==1
    eid=kernel.bindings[1,out[2][2]]
    eg=kernel.shapes[eid].geometry.geometry
    @test eg.occ===:circle
    @test eg.r≈2.0
    @test eg.t0==0.0 && eg.t1==a
    a_id,b_id=kernel.shapes[eid].children
    @test a_id==kernel.bindings[0,p]
    @test b_id==kernel.bindings[0,out[1][2]]
    @test collect(kernel.shapes[b_id].geometry.point)≈[0.0,2.0,0.0] atol=1e-14

    # Axial line -> cylinder-sector lateral; rim arcs are the laterals.
    pa=occ.add_point(2.0,0.0,0.0)
    pb=occ.add_point(2.0,0.0,3.0)
    l=occ.add_line(pa,pb)
    out=occ.revolve([(1,l)],0.0,0.0,0.0,0.0,0.0,1.0,a)
    @test length(out)==4
    @test out[1][1]==1 && out[1][2]!=l   # rotated copy
    @test out[2][1]==2
    fid=kernel.bindings[2,out[2][2]]
    fg=kernel.shapes[fid].geometry
    @test fg.kind===:cylinder
    @test fg.geometry.angle≈a
    @test fg.geometry.radius≈2.0
    @test fg.geometry.height≈3.0
    occ.synchronize()
    @test occ.get_mass(out[2]...)≈a*2*3
    for lat in out[3:4]
        rg=kernel.shapes[kernel.bindings[1,lat[2]]].geometry.geometry
        @test rg.occ===:circle && rg.t1≈a
    end

    # Radial line -> annular-sector plane face.
    pa=occ.add_point(1.0,0.0,0.0)
    pb=occ.add_point(4.0,0.0,0.0)
    l=occ.add_line(pa,pb)
    out=occ.revolve([(1,l)],0.0,0.0,0.0,0.0,0.0,1.0,a)
    fid=kernel.bindings[2,out[2][2]]
    @test kernel.shapes[fid].geometry.kind===:plane
    @test occ.get_mass(out[2]...)≈(a/2)*(4*4-1*1)

    # Meridian rectangle -> solid sector: walls + two meridian caps;
    # the rotated copy answers as top.
    _,_,f=_meridian_rect(occ,1.0,2.0,0.0,1.0)
    out=occ.revolve([(2,f)],0.0,0.0,0.0,0.0,0.0,1.0,a)
    @test out[1][1]==2 && out[1][2]!=f
    @test out[2][1]==3
    @test length(out)==6
    sid=kernel.bindings[3,out[2][2]]
    prim=kernel.shapes[sid].geometry.primitive
    @test prim.occ===:revolved
    @test prim.record.V≈a*1.5*1
    @test prim.record.angle≈a
    @test occ.get_mass(out[2]...)≈a*1.5*1
    com=occ.get_center_of_mass(out[2]...)
    # Bisector direction at a/2; arm = J2-based radial offset.
    arm=prim.record.arm
    @test collect(com)≈[arm*sqrt(0.5),arm*sqrt(0.5),0.5] atol=1e-12
    shell=kernel.shapes[only(kernel.shapes[sid].children)]
    @test length(shell.geometry.uses)==6  # 4 walls + 2 caps

    # Axis-touching rectangle -> compact cylinder sector record.
    _,_,f=_meridian_rect(occ,0.0,2.0,0.0,5.0)
    out=occ.revolve([(2,f)],0.0,0.0,0.0,0.0,0.0,1.0,a)
    sid=kernel.bindings[3,out[2][2]]
    sec=kernel.shapes[sid].geometry.sector
    @test sec.occ===:cylinder
    @test sec.radius≈2.0 && sec.height≈5.0 && sec.angle≈a
    @test occ.get_mass(out[2]...)≈a*2*2*5/2
    @test collect(occ.get_bounding_box(3,out[2][2]))≈
        [0.0,0.0,0.0,2.0,2.0,5.0]

    # Triangle on the axis -> cone sector.
    p0=occ.add_point(0.0,0.0,0.0)
    pa=occ.add_point(3.0,0.0,0.0)
    pb=occ.add_point(0.0,0.0,4.0)
    es=[occ.add_line(p0,pa),occ.add_line(pa,pb),occ.add_line(pb,p0)]
    f2=occ.add_plane_surface([occ.add_wire(es)])
    out=occ.revolve([(2,f2)],0.0,0.0,0.0,0.0,0.0,1.0,a)
    sid=kernel.bindings[3,out[2][2]]
    sec=kernel.shapes[sid].geometry.sector
    @test sec.occ===:cone
    @test occ.get_mass(out[2]...)≈a*3*4/2*1.0  # a·A·rho_bar
        atol=1e-12

    # Disk -> torus segment; the rotated disk copy is the top.
    d=occ.add_disk(5.0,0.0,0.0,1.0,1.0;zAxis=[0.0,1.0,0.0])
    out=occ.revolve([(2,d)],0.0,0.0,0.0,0.0,0.0,1.0,a)
    @test out[1][1]==2 && out[1][2]!=d
    @test out[2][1]==3 && out[3][1]==2
    @test occ.get_mass(out[2]...)≈(a/(2pi))*2*pi*pi*5
    bb=occ.get_bounding_box(3,out[2][2])
    @test bb[1]>=-1e-12 && bb[2]>=-1e-12 && bb[4]≈6.0

    # Negative partial angle is the flipped-axis positive turn.
    p=occ.add_point(2.0,0.0,0.0)
    o1=occ.revolve([(0,p)],0.0,0.0,0.0,0.0,0.0,-1.0,-a)
    e1=kernel.shapes[kernel.bindings[1,o1[2][2]]].geometry.geometry
    @test collect(e1.n)≈[0.0,0.0,1.0]
    @test e1.t1≈a
    # The endpoint lands as a +z/+a rotation would place it.
    b_id=kernel.shapes[kernel.bindings[1,o1[2][2]]].children[2]
    @test collect(kernel.shapes[b_id].geometry.point)≈[0.0,2.0,0.0] atol=1e-14
end

@testset "occ.revolve axes, angles and ordering" begin
    occ=_occ_setup()
    # Negative angle is the flipped-axis full turn.
    p=occ.add_point(2.0,0.0,0.0)
    o1=occ.revolve([(0,p)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
    o2=occ.revolve([(0,p)],0.0,0.0,0.0,0.0,0.0,-1.0,-2pi)
    kernel=_kernel()
    e1=kernel.shapes[kernel.bindings[1,o1[2][2]]].geometry.geometry
    e2=kernel.shapes[kernel.bindings[1,o2[2][2]]].geometry.geometry
    # (axis -z, angle -2pi) is the same turn as (axis +z, angle +2pi):
    # the swept circles are identical.
    @test collect(e1.center)≈collect(e2.center)
    @test e1.r≈e2.r≈2.0
    @test collect(e1.n)≈collect(e2.n)

    # Translated axis point: line at (2,2,*) about (1,2,*) -> r=1 cyl.
    pa=occ.add_point(2.0,2.0,0.0)
    pb=occ.add_point(2.0,2.0,4.0)
    l=occ.add_line(pa,pb)
    out=occ.revolve([(1,l)],1.0,2.0,0.0,0.0,0.0,1.0,2pi)
    occ.synchronize()
    @test occ.get_mass(out[2]...)≈2pi*1*4

    # Tilted axis: an x-directed line at rho=3 about the x-axis.
    pa=occ.add_point(0.0,3.0,0.0)
    pb=occ.add_point(2.0,3.0,0.0)
    l=occ.add_line(pa,pb)
    out=occ.revolve([(1,l)],0.0,0.0,0.0,1.0,0.0,0.0,2pi)
    fid=_kernel().bindings[2,out[2][2]]
    fg=_kernel().shapes[fid].geometry.geometry
    @test fg.occ===:cylinder
    @test collect(fg.axis)≈[1.0,0.0,0.0]

    # Ordering: dims group 0,1,2 regardless of input order; per input
    # [top, body, laterals].
    _,_,f=_meridian_rect(occ,1.0,2.0,0.0,1.0)
    p=occ.add_point(3.0,0.0,0.0)
    q1=occ.add_point(4.0,0.0,0.0)
    q2=occ.add_point(4.0,0.0,1.0)
    ln=occ.add_line(q1,q2)
    out=occ.revolve([(2,f),(0,p),(1,ln)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
    @test out[1]==(0,p)
    @test out[2][1]==1
    @test out[3]==(1,ln)
    @test out[4][1]==2
    @test out[7]==(2,f)
    @test out[8][1]==3
    @test all(o[1]==2 for o in out[9:end])
end

@testset "occ.revolve full circle in an axial plane" begin
    occ=_occ_setup()
    c=occ.add_circle(2.0,0.0,0.0,0.5;zAxis=[0.0,1.0,0.0])
    out=occ.revolve([(1,c)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
    # Gmsh 4.15.2 reports the same parallel for both ends of the
    # closed profile. Its swept area is (2πr)(2πR) with r=1/2, R=2.
    @test out==[(1,c),(2,1),(1,2),(1,2)]
    @test _occ_counts()==Dict(0=>1,1=>2,2=>1)
    @test occ.get_mass(2,1)≈4π^2 rtol=1e-8
    occ.synchronize()
    _check_revolved_seams(out)
end

@testset "occ.revolve closed spline in an axial plane" begin
    occ=_occ_setup()
    pts=[occ.add_point(x,0.0,z) for (x,z) in
         ((2.5,0.0),(2.0,0.5),(1.5,0.0),(2.0,-0.5))]
    c=occ.add_spline([pts;first(pts)])
    out=occ.revolve([(1,c)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
    occ.synchronize()
    _check_revolved_seams(out)
end

@testset "occ.revolve rejections are atomic" begin
    occ=_occ_setup()
    function check(f)
        before=_occ_counts()
        @test_throws ArgumentError f()
        @test _occ_counts()==before
    end
    p_on=occ.add_point(0.0,0.0,1.0)
    p_off=occ.add_point(1.0,0.0,0.0)
    check(()->occ.revolve([(0,p_on)],0.0,0.0,0.0,0.0,0.0,1.0,2pi))
    check(()->occ.revolve([(0,p_off)],0.0,0.0,0.0,0.0,0.0,0.0,2pi))
    check(()->occ.revolve([(0,p_off)],0.0,0.0,0.0,0.0,0.0,1.0,0.0))
    check(()->occ.revolve([(0,p_off)],0.0,0.0,0.0,0.0,0.0,1.0,3pi))
    check(()->occ.revolve([(0,p_off)],0.0,0.0,0.0,0.0,0.0,NaN,2pi))
    check(()->occ.revolve([(0,999)],0.0,0.0,0.0,0.0,0.0,1.0,2pi))
    check(()->occ.revolve([(4,1)],0.0,0.0,0.0,0.0,0.0,1.0,2pi))
    # A full turn drops its Layers (OCC_Internals: "Extruded meshes by
    # revolution only for angle < 2*Pi"), so subdivision counts that a
    # layered full turn could not tile are accepted, as in Gmsh 4.15.2.
    @test !isempty(occ.revolve([(0,p_off)],0.0,0.0,0.0,0.0,0.0,1.0,2pi;
        numElements=[1]))
    check(()->occ.revolve([(0,p_off)],0.0,0.0,0.0,0.0,0.0,1.0,2pi;
        heights=[0.5]))
    # This circle lies in the xy plane, perpendicular to the axis.
    c=occ.add_circle(2.0,0.0,0.0,0.5)
    check(()->occ.revolve([(1,c)],0.0,0.0,0.0,0.0,0.0,1.0,2pi))
    _,_,f=_meridian_rect(occ,1.0,2.0,0.0,1.0)
    # A face in the xy plane does not contain the z axis.
    pf=[occ.add_point(1.0,0.0,0.0),occ.add_point(2.0,0.0,0.0),
        occ.add_point(2.0,1.0,0.0),occ.add_point(1.0,1.0,0.0)]
    ef=[occ.add_line(pf[1],pf[2]),occ.add_line(pf[2],pf[3]),
        occ.add_line(pf[3],pf[4]),occ.add_line(pf[4],pf[1])]
    fnp=occ.add_plane_surface([occ.add_wire(ef)])
    check(()->occ.revolve([(2,fnp)],0.0,0.0,0.0,0.0,0.0,1.0,2pi))
    # Hole-bounded face rejects.
    po=[occ.add_point(1.0,0.0,0.0),occ.add_point(2.0,0.0,0.0),
        occ.add_point(2.0,0.0,1.0),occ.add_point(1.0,0.0,1.0)]
    eo=[occ.add_line(po[1],po[2]),occ.add_line(po[2],po[3]),
        occ.add_line(po[3],po[4]),occ.add_line(po[4],po[1])]
    pi_=[occ.add_point(1.2,0.0,0.2),occ.add_point(1.8,0.0,0.2),
         occ.add_point(1.8,0.0,0.8),occ.add_point(1.2,0.0,0.8)]
    ei=[occ.add_line(pi_[1],pi_[2]),occ.add_line(pi_[2],pi_[3]),
        occ.add_line(pi_[3],pi_[4]),occ.add_line(pi_[4],pi_[1])]
    fh2=occ.add_plane_surface([occ.add_wire(eo),occ.add_wire(ei)])
    check(()->occ.revolve([(2,fh2)],0.0,0.0,0.0,0.0,0.0,1.0,2pi))
    # Spindle disk and axis-parallel disk reject.
    dbad=occ.add_disk(0.5,0.0,0.0,1.0,1.0;zAxis=[0.0,1.0,0.0])
    check(()->occ.revolve([(2,dbad)],0.0,0.0,0.0,0.0,0.0,1.0,2pi))
    dpar=occ.add_disk(5.0,0.0,0.0,1.0,1.0;zAxis=[0.0,0.0,1.0])
    check(()->occ.revolve([(2,dpar)],0.0,0.0,0.0,0.0,0.0,1.0,2pi))
    bx=occ.add_box(0.0,0.0,0.0,1.0,1.0,1.0)
    check(()->occ.revolve([(3,bx)],0.0,0.0,0.0,0.0,0.0,1.0,2pi))
    # A mixed valid+invalid call still rolls back entirely.
    lcross=occ.add_line(occ.add_point(1.0,0.0,0.0),
                        occ.add_point(0.0,1.0,0.0))
    check(()->occ.revolve([(0,p_off),(1,lcross)],
        0.0,0.0,0.0,0.0,0.0,1.0,2pi))
end

@testset "occ.revolve cylinder solid meshes" begin
    occ=_occ_setup()
    _,_,f=_meridian_rect(occ,0.0,1.5,0.0,2.0)
    out=occ.revolve([(2,f)],0.0,0.0,0.0,0.0,0.0,1.0,2pi)
    occ.synchronize()
    solid_tag=out[2][2]
    m=_current_model()
    @test haskey(m.volumes,solid_tag)
    @test haskey(m.cylinders,solid_tag)
    A.mesh.generate(3)
    node_tags,coords=A.mesh.get_nodes(3,solid_tag,true)
    @test length(node_tags)>0
    ok=true
    for i in 1:3:3length(node_tags)
        x,y,z=coords[i],coords[i+1],coords[i+2]
        ok &= sqrt(x*x+y*y)<=1.5+1e-6 &&
              -1e-6<=z<=2.0+1e-6
    end
    @test ok
    element_types,element_tags,_=A.mesh.get_elements(3,solid_tag)
    @test element_types==Int32[4]
end

@testset "occ.revolve Layers transport" begin
    # A point generatrix under Layers sweeps a graded rim circle; two
    # subdivisions tile it as a two-arc ring.
    occ=_occ_setup()
    p=occ.add_point(3.0,0.0,1.0)
    out=occ.revolve([(0,p)],0.0,0.0,0.0,0.0,0.0,1.0,2pi;
                    numElements=[2])
    rim_tag=out[2][2]
    occ.synchronize()
    A.mesh.generate(1)
    _,coords=A.mesh.get_nodes(1,rim_tag,true)
    @test length(coords)>=2*3
    element_types,_,_=A.mesh.get_elements(1,rim_tag)
    @test element_types==Int32[1]

    # Annular profile -> revolved solid over a partial turn: the swept
    # volume grades at the normalized heights; recombination emits prisms.
    occ=_occ_setup()
    _,_,f=_meridian_rect(occ,1.0,2.0,0.0,1.0)
    out=occ.revolve([(2,f)],0.0,0.0,0.0,0.0,0.0,1.0,1.5pi;
                    numElements=[2,2],heights=[0.4,1.0],recombine=true)
    solid_tag=out[2][2]
    occ.synchronize()
    A.mesh.generate(3)
    _,coords=A.mesh.get_nodes(3,solid_tag,true)
    phis=sort!(unique!(round.(
        [mod(atan(coords[i+1],coords[i]),2pi)
         for i in 1:3:length(coords)],digits=9)))
    @test phis≈[0.0,0.3pi,0.6pi,1.05pi,1.5pi] atol=1e-9   # Gmsh 4.15.2
    element_types,_,_=A.mesh.get_elements(3,solid_tag)
    @test 6 in element_types
    @test !(4 in element_types)

    # A full turn keeps no Layers (OCC_Internals drops the attributes for
    # angle >= 2*Pi): the annulus meshes with tetrahedra, as in Gmsh 4.15.2.
    occ=_occ_setup()
    _,_,f=_meridian_rect(occ,1.0,2.0,0.0,1.0)
    out=occ.revolve([(2,f)],0.0,0.0,0.0,0.0,0.0,1.0,2pi;
                    numElements=[4],recombine=true)
    solid_tag=out[2][2]
    occ.synchronize()
    A.mesh.generate(3)
    element_types,_,_=A.mesh.get_elements(3,solid_tag)
    @test element_types==Int32[4]

    # Partial turn: the same transport grades the open sector — the
    # closing column lands on the rotated copy, not the source row, so
    # a single subdivision already tiles the strip.
    occ=_occ_setup()
    _,_,f=_meridian_rect(occ,1.0,2.0,0.0,1.0)
    out=occ.revolve([(2,f)],0.0,0.0,0.0,0.0,0.0,1.0,pi/2;
                    numElements=[3],recombine=true)
    solid_tag=out[2][2]
    occ.synchronize()
    A.mesh.generate(3)
    _,coords=A.mesh.get_nodes(3,solid_tag,true)
    phis=sort!(unique!(round.(
        [mod(atan(coords[i+1],coords[i]),2pi)
         for i in 1:3:length(coords)],digits=9)))
    @test phis≈collect(range(0.0,pi/2,length=4)) atol=1e-9
    element_types,_,_=A.mesh.get_elements(3,solid_tag)
    @test 6 in element_types
    @test !(4 in element_types)
end

# A Point on the axis stays where it is: the cells beside it lose an edge or
# a face. Cells by type and nodes of Gmsh 4.15.2, and the volume or area of
# the turned profile with flat layers.
@testset "Layers of a $name on the axis, recombined $recombine" for
        (name,corners,lc,angle,layers,recombine,cells,nodes,size) in (
        ("square with a side",[(0,0),(1,0),(1,1),(0,1)],0.25,pi/2,6,false,Dict(4=>708),187,3sin(pi/12)),
        ("square with a side",[(0,0),(1,0),(1,1),(0,1)],0.25,pi/2,6,true,Dict(4=>24,6=>204,7=>36),187,3sin(pi/12)),
        ("triangle with a side",[(0,0),(1,0),(0,1)],0.3,pi/2,5,false,Dict(4=>285),89,5sin(pi/10)/6),
        ("triangle with a side",[(0,0),(1,0),(0,1)],0.3,pi/2,5,true,Dict(4=>20,6=>75,7=>20),89,5sin(pi/10)/6),
        ("triangle with a corner",[(0,0),(1,-0.5),(1,0.5)],0.3,pi/3,3,true,Dict(6=>45,7=>3),57,sin(pi/9)),
        ("radius with an end",[(0,0),(1,0)],0.2,pi/2,4,false,Dict(2=>36),26,2sin(pi/8)),
        ("radius with an end",[(0,0),(1,0)],0.2,pi/2,4,true,Dict(2=>4,3=>16),26,2sin(pi/8)),
        ("slanted line with an end",[(0,0),(1,1)],0.2,pi/2,4,false,Dict(2=>60),41,
            2hypot(sin(pi/8),sin(pi/8),1-cos(pi/8))))
    occ=_occ_setup()
    try
        A.option("General.Terminal",0)
        points=[occ.add_point(x,y,0;meshSize=lc) for (x,y) in corners]
        dim=length(points)==2 ? 1 : 2
        curves=[occ.add_line(points[k],points[mod1(k+1,end)]) for k in 1:(dim==1 ? 1 : length(points))]
        profile=dim==2 ? occ.add_plane_surface([occ.add_curve_loop(curves)]) : only(curves)
        occ.revolve([(dim,profile)],0,0,0,0,1,0,angle;numElements=[layers],recombine)
        occ.synchronize()
        A.mesh.generate(dim+1)
        types,tags,_=A.mesh.get_elements(dim+1)
        @test Dict(type=>length(list) for (type,list) in zip(types,tags))==cells
        @test length(A.mesh.get_nodes()[1])==nodes
        qualities=A.mesh.get_element_qualities(reduce(vcat,tags),"volume")
        @test all(>(0),qualities)
        @test sum(qualities)≈size rtol=1e-9
    finally
        A.finalize()
    end
end

@testset "A center-form arc revolved by a partial turn rotates its native record" begin
    # add_circle_arc arcs evaluate their native OCC record first. The
    # rotated end copy kept the source's native record, so it traced the
    # source arc: the face revolve threw "Could not create surface" and the
    # dim-1 revolve left a curve inconsistent with its endpoints. Gmsh
    # 4.15.2: volume 2.99099987587, torus face area 6.50559852734.
    function quarter_arc(o)
        c=o.add_point(2,0,0); b=o.add_point(3,0,0); t=o.add_point(2,0,1)
        return o.add_circle_arc(b,c,t),b,c,t
    end
    A.initialize()
    try
        A.option("General.Terminal",0)
        o=A.model.occ
        a,b,c,t=quarter_arc(o)
        f=o.add_plane_surface([o.add_curve_loop([a,o.add_line(t,c),o.add_line(c,b)])])
        out=o.revolve([(2,f)],0,0,0,0,0,1,π/2)
        o.synchronize()
        @test o.get_mass(3,out[2][2])≈2.99099987587064 rtol=1e-10
        A.model.add("arc")
        a,=quarter_arc(o)
        out=o.revolve([(1,a)],0,0,0,0,0,1,π/2)
        o.synchronize()
        face=only(t for (d,t) in out if d==2)
        @test o.get_mass(2,face)≈6.5055985273395756 rtol=1e-10
        top=out[1][2]
        lo,hi=A.model.get_parametrization_bounds(1,top)
        # the rotated copy lies in the plane y-z ... x=0 after the quarter turn
        for s in (lo[1],(lo[1]+hi[1])/2,hi[1])
            @test abs(A.model.get_value(1,top,[s])[1])<1e-12
        end
    finally
        A.finalize()
    end
end

@testset "Revolve angles within Precision::Angular of a turn are full turns" begin
    # Gmsh 4.15.2 revolves prevfloat(2π), 2π-1e-13, nextfloat(2π) and
    # 25*(2π/25) fully (counts 4/8/5/1); one ulp short built a partial
    # turn with coincident duplicate faces, one ulp over was rejected.
    # recombine is read as an int (2 recombines; it raised InexactError).
    for angle in (2π,prevfloat(2π),2π-1e-13,nextfloat(2π),25*(2π/25))
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            p=[occ.add_point(r,0,h) for (r,h) in [(1,0),(2,0),(2,1),(1,1)]]
            f=occ.add_plane_surface([occ.add_curve_loop(
                [occ.add_line(p[i],p[mod1(i+1,4)]) for i in 1:4])])
            out=occ.revolve([(2,f)],0,0,0,0,0,1,angle;
                            numElements=[4],recombine=2)
            occ.synchronize()
            @test [length(A.model.get_entities(d)) for d in 0:3]==[4,8,5,1]
            @test occ.get_mass(3,out[2][2])≈3π rtol=1e-12
        finally
            A.finalize()
        end
    end
end

@testset "Small revolve profiles keep their swept volume; a refused revolve leaves the kernel as it was" begin
    # The zero-volume guard held the Pappus volume (a cube of the profile
    # size) against the length tolerance 1e-7, so a (s..2s)x(0..s) rectangle
    # revolved by 2pi was refused from s=1e-3 on. Gmsh 4.15.2: 9.42477796e-9
    # (s=1e-3) and 9.42477796e-18 (s=1e-6), a quarter of it by pi/2; the
    # double cone of the triangle (0,0),(s,s/2),(0,s): 1.0471975512e-9/-18.
    function rect(o,r0,r1,h0,h1)
        p=[o.add_point(r,0,h) for (r,h) in ((r0,h0),(r1,h0),(r1,h1),(r0,h1))]
        return o.add_plane_surface([o.add_curve_loop(
            [o.add_line(p[i],p[mod1(i+1,4)]) for i in 1:4])])
    end
    function triangle(o,s)
        p=[o.add_point(r,0,h) for (r,h) in ((0,0),(s,s/2),(0,s))]
        return o.add_plane_surface([o.add_curve_loop(
            [o.add_line(p[i],p[mod1(i+1,3)]) for i in 1:3])])
    end
    for (s,full,quarter,double_cone) in (
            (1e-3,9.424777960769382e-9,2.3561944901923454e-9,1.0471975511965977e-9),
            (1e-6,9.42477796076938e-18,2.356194490192344e-18,1.0471975511965976e-18))
        A.initialize()
        try
            A.option("General.Terminal",0)
            o=A.model.occ
            out=o.revolve([(2,rect(o,s,2s,0,s))],0,0,0,0,0,1,2π)
            o.synchronize()
            @test o.get_mass(3,out[2][2])≈full rtol=1e-12
            @test collect(o.get_center_of_mass(3,out[2][2]))≈[0,0,s/2] atol=1e-12*s
            A.model.add("quarter")
            out=o.revolve([(2,rect(o,s,2s,0,s))],0,0,0,0,0,1,π/2)
            o.synchronize()
            @test o.get_mass(3,out[2][2])≈quarter rtol=1e-12
            # Gmsh 4.15.2: (0.99029742368e-3, 0.99029742368e-3, 0.5e-3)*s/1e-3
            @test collect(o.get_center_of_mass(3,out[2][2]))≈
                [0.9902974236829045,0.9902974236829045,0.5].*s atol=1e-12*s
            A.model.add("double cone")
            out=o.revolve([(2,triangle(o,s))],0,0,0,0,0,1,2π)
            o.synchronize()
            @test o.get_mass(3,out[2][2])≈double_cone rtol=1e-12
        finally
            A.finalize()
        end
    end
    # The needle triangle (0,0),(w,1/2),(0,1) has its centroid at w/3: at
    # w=1e-6 it sweeps the double cone pi*w^2/3 (Gmsh 4.15.2 measures
    # 1.5628e-12, 49% over); at w=1.5e-7 its centroid lies within
    # Precision::Confusion of the axis, which refuses (Gmsh: 3.01e-14 for
    # 2.36e-14, no laterals listed).
    A.initialize()
    try
        A.option("General.Terminal",0)
        o=A.model.occ
        for (w,expected) in ((1e-6,π*1e-12/3),(1.5e-7,nothing))
            p=[o.add_point(r,0,h) for (r,h) in ((0,0),(w,0.5),(0,1))]
            f=o.add_plane_surface([o.add_curve_loop(
                [o.add_line(p[i],p[mod1(i+1,3)]) for i in 1:3])])
            if expected===nothing
                before=_occ_counts()
                @test occursin("zero swept volume",_errtext(
                    ()->o.revolve([(2,f)],0,0,0,0,0,1,2π)))
                @test _occ_counts()==before
            else
                out=o.revolve([(2,f)],0,0,0,0,0,1,2π)
                @test o.get_mass(3,out[2][2])≈expected rtol=1e-12
            end
        end
    finally
        A.finalize()
    end
    # A refusal while sweeping a later input (here the solid tag would
    # pass Int32) left the explorer order recorded for an earlier full-turn
    # line's face: the kernel had changed, and the next new line took that
    # face's shape id, so copying it threw KeyError.
    A.initialize()
    try
        A.option("General.Terminal",0)
        o=A.model.occ
        l=o.add_line(o.add_point(2,0,0),o.add_point(2,0,1))
        f=rect(o,1,2,0,1)
        o.add_box(10,10,10,1,1,1;tag=typemax(Int32))
        kernel=_kernel()
        before=deepcopy(kernel)
        @test occursin("exceeds Int32",
            _errtext(()->o.revolve([(1,l),(2,f)],0,0,0,0,0,1,2π)))
        @test kernel==before
        q=[o.add_point(10+i,0,0) for i in 1:3]
        e=o.add_line(q[1],q[2])
        @test only(o.copy([(1,e)]))[1]==1
        o.translate([(1,e)],0,0,1)
        o.synchronize()
        @test A.model.get_value(1,e,[0.0])≈[11.0,0.0,1.0] atol=1e-14
    finally
        A.finalize()
    end
end

@testset "Profiles crossing the revolution axis refuse; profiles touching it revolve" begin
    # The face check compared only edges with both ends off the axis, so a
    # quad crossing it through on-axis vertices revolved to pi/4, a self-
    # intersecting solid (Gmsh 4.15.2 also measures pi/4 but drops the volume
    # from its list; its lens of two arcs measures 2.8e-17), and arcs that
    # cross it as line profiles revolved too (Gmsh: "Could not revolve").
    function poly(o,pts)
        p=[o.add_point(q...) for q in pts]
        return o.add_plane_surface([o.add_curve_loop(
            [o.add_line(p[i],p[mod1(i+1,length(p))]) for i in eachindex(p)])])
    end
    function half_disk(o,sx)
        c=o.add_point(0,0,0); b=o.add_point(0,0,-1); t=o.add_point(0,0,1)
        m=o.add_point(sx,0,0)
        return o.add_plane_surface([o.add_curve_loop([o.add_circle_arc(b,c,m),
            o.add_circle_arc(m,c,t),o.add_line(t,b)])])
    end
    function quarter_disk(o)
        c=o.add_point(0,0,0); b=o.add_point(1,0,0); t=o.add_point(0,0,1)
        return o.add_plane_surface([o.add_curve_loop([o.add_circle_arc(b,c,t),
            o.add_line(t,c),o.add_line(c,b)])])
    end
    # two arcs between (0,0,0) and (0,0,1) bulging to +x, the second one
    # to -x (a lens) or to +x (a crescent) for c2x=0.3 or -0.6
    function lens(o,c2x)
        c1=o.add_point(-0.3,0,0.5); c2=o.add_point(c2x,0,0.5)
        b=o.add_point(0,0,0); t=o.add_point(0,0,1)
        return o.add_plane_surface([o.add_curve_loop(
            [o.add_circle_arc(b,c1,t),o.add_circle_arc(t,c2,b)])])
    end
    A.initialize()
    try
        A.option("General.Terminal",0)
        o=A.model.occ
        for (label,make) in (
                ("quad",o->poly(o,[(0,0,0),(1,0,0),(0,0,1),(-0.5,0,0.5)])),
                ("lens",o->lens(o,0.3)))
            f=make(o)
            for angle in (2π,π/2)
                before=_occ_counts()
                @test occursin("crosses the revolution axis",
                    _errtext(()->o.revolve([(2,f)],0,0,0,0,0,1,angle)))
                @test _occ_counts()==before
            end
        end
        for make in (o->o.add_circle_arc(o.add_point(1,0,0),o.add_point(0,0,0),
                                         o.add_point(-0.6,0,0.8)),
                     o->o.add_ellipse_arc(o.add_point(2,0,0),o.add_point(0,0,0),
                                          o.add_point(2,0,0),o.add_point(-1.2,0,0.48)))
            e=make(o)
            before=_occ_counts()
            @test occursin("meets the revolution axis between its ends",
                _errtext(()->o.revolve([(1,e)],0,0,0,0,0,1,2π)))
            @test _occ_counts()==before
        end
    finally
        A.finalize()
    end
    # Profiles on either side that only touch the axis: Gmsh 4.15.2 volumes
    # for the full and the quarter turn (the crescent's vertices all lie on
    # the axis: its arcs give the side; analytic 0.0890690072650066).
    for (make,full,quarter) in (
            (o->lens(o,-0.6),0.08906900726500505,0.022267251816251242),
            (o->poly(o,[(0,0,0.5),(0.5,0,0),(1,0,0.5),(0.5,0,1)]),
             1.5707963267948968,0.3926990816987242),
            (o->poly(o,[(0,0,0),(-1,0,0.5),(0,0,1)]),
             1.0471975511965979,0.2617993877991494),
            (o->half_disk(o,1),4.188790204786391,1.0471975511965979),
            (o->half_disk(o,-1),4.188790204786391,1.0471975511965979),
            (quarter_disk,2.0943951023931957,0.5235987755982989))
        for (angle,expected) in ((2π,full),(π/2,quarter))
            A.initialize()
            try
                A.option("General.Terminal",0)
                o=A.model.occ
                out=o.revolve([(2,make(o))],0,0,0,0,0,1,angle)
                o.synchronize()
                @test o.get_mass(3,only(t for (d,t) in out if d==3))≈expected rtol=1e-12
            finally
                A.finalize()
            end
        end
    end
    A.initialize()
    try
        A.option("General.Terminal",0)
        o=A.model.occ
        a=o.add_circle_arc(o.add_point(1,0,0),o.add_point(0,0,0),o.add_point(0,0,1))
        out=o.revolve([(1,a)],0,0,0,0,0,1,2π)
        o.synchronize()
        @test o.get_mass(2,out[2][2])≈6.283185307179588 rtol=1e-12
    finally
        A.finalize()
    end
end

@testset "A line revolved with an end on the axis lists its degenerate edge" begin
    # Gmsh 4.15.2 lists the collapsed parallel of the on-axis vertex among
    # the laterals of a cone's line profile, in vertex order; it was listed
    # for spline and conic profiles only. A radial line's plane face has no
    # degenerate edge, so a disk lists its rim alone.
    for (p0,p1,angle,expected,types) in (
            ((0,0,1),(1,0,0),2π,[(1,1),(2,1),(1,2),(1,3)],["Line","Unknown","Circle"]),
            ((0,0,1),(1,0,0),π/3,[(1,4),(2,1),(1,2),(1,3)],["Line","Unknown","Circle","Line"]),
            ((1,0,0),(0,0,1),2π,[(1,1),(2,1),(1,2),(1,3)],["Line","Circle","Unknown"]),
            ((1,0,0),(0,0,1),π/3,[(1,4),(2,1),(1,2),(1,3)],["Line","Circle","Unknown","Line"]),
            ((0,0,2),(1,0,1),2π,[(1,1),(2,1),(1,2),(1,3)],["Line","Unknown","Circle"]),
            ((0,0,0),(1,0,0),2π,[(1,1),(2,1),(1,2)],["Line","Circle"]),
            ((0,0,0),(1,0,0),π/3,[(1,3),(2,1),(1,2)],["Line","Circle","Line"]),
            ((1,0,0),(0,0,0),2π,[(1,1),(2,1),(1,2)],["Line","Circle"]),
            ((1,0,0),(0,0,0),π/3,[(1,3),(2,1),(1,2)],["Line","Circle","Line"]))
        A.initialize()
        try
            A.option("General.Terminal",0)
            o=A.model.occ
            l=o.add_line(o.add_point(p0...),o.add_point(p1...))
            @test o.revolve([(1,l)],0,0,0,0,0,1,angle)==expected
            o.synchronize()
            @test [A.model.get_type(1,t) for (_,t) in A.model.get_entities(1)]==types
        finally
            A.finalize()
        end
    end
    # A disk sharing the apex of a cone lists the cone's degenerate edge
    # (Gmsh 4.15.2 as well), its own face having none.
    A.initialize()
    try
        A.option("General.Terminal",0)
        o=A.model.occ
        apex=o.add_point(0,0,1)
        cone=o.add_line(apex,o.add_point(1,0,0)); disk=o.add_line(apex,o.add_point(2,0,1))
        @test o.revolve([(1,cone),(1,disk)],0,0,0,0,0,1,2π)==
            [(1,1),(2,1),(1,3),(1,4),(1,2),(2,2),(1,3),(1,5)]
        o.synchronize()
        @test [A.model.get_type(1,t) for (_,t) in A.model.get_entities(1)]==
            ["Line","Line","Unknown","Circle","Circle"]
    finally
        A.finalize()
    end
end

@testset "Revolved faces take Gmsh's normals and mesh orientation" begin
    # OpenCASCADE gives the face a profile edge sweeps the natural normal
    # dtheta x dE of the edge as stored, and Gmsh binds the faces of a
    # revolved solid outward, through the solid. Full-turn annulus and disk
    # faces always faced +n (the plane fit's conic flip undid the requested
    # side): the radial line r 1->4 swept an annulus facing +z (Gmsh -z), a
    # rectangle on the axis a bottom disk facing +z used with sign -2 and
    # meshed inward (Gmsh -z, +2, summed (u x v)_z -24.9). Expected normals at
    # the parameter middle, and signs, are Gmsh 4.15.2's; a canonical
    # cylinder or cone record keeps its normal away from the axis, so where
    # OpenCASCADE's points inward (edge stored descending) the face is bound
    # reversed and only its sign in the solid differs (not checked).
    mid(f)=(b=A.model.get_parametrization_bounds(2,f); (b[1].+b[2])./2)
    function meshsum(f)
        _,_,enodes=A.mesh.get_elements(2,f)
        s=[0.0,0.0,0.0]
        nodes=first(enodes)
        for k in 1:3:length(nodes)
            P=[A.mesh.get_node(Int(t))[1] for t in nodes[k:k+2]]
            u=P[2].-P[1]; v=P[3].-P[1]
            s.+=[u[2]*v[3]-u[3]*v[2],u[3]*v[1]-u[1]*v[3],u[1]*v[2]-u[2]*v[1]]
        end
        return s
    end
    line(p0,p1)=o->(1,o.add_line(o.add_point(p0...),o.add_point(p1...)))
    function poly(pts)
        return o->begin
            p=[o.add_point(q...) for q in pts]
            (2,o.add_plane_surface([o.add_curve_loop(
                [o.add_line(p[i],p[mod1(i+1,length(p))]) for i in eachindex(p)])]))
        end
    end
    function quarter_disk(cw)
        return o->begin
            c=o.add_point(0,0,0); b=o.add_point(1,0,0); t=o.add_point(0,0,1)
            (2,o.add_plane_surface([o.add_curve_loop(cw ?
                [o.add_line(b,c),o.add_line(c,t),o.add_circle_arc(t,c,b)] :
                [o.add_circle_arc(b,c,t),o.add_line(t,c),o.add_line(c,b)])]))
        end
    end
    function arc_ring_cw(o)
        c=o.add_point(2,0,0); b=o.add_point(3,0,0); t=o.add_point(2,0,1)
        return (2,o.add_plane_surface([o.add_curve_loop(
            [o.add_line(b,c),o.add_line(c,t),o.add_circle_arc(t,c,b)])]))
    end
    s=sqrt(0.5); c=0.5; h=sqrt(0.5)
    # (profile, angle, [(face, normal, sign or nothing)], [(face, mesh direction)])
    cases=(
        (line((1,0,0),(4,0,0)),2π,[(1,(0,0,-1),nothing)],[(1,(0,0,-1))]),
        (line((1,0,0),(4,0,0)),π/2,[(1,(0,0,-1),nothing)],[(1,(0,0,-1))]),
        (line((4,0,0),(1,0,0)),2π,[(1,(0,0,1),nothing)],[]),
        (line((0,0,0),(1,0,0)),2π,[(1,(0,0,-1),nothing)],[(1,(0,0,-1))]),
        (line((2,0,0),(2,0,3)),2π,[(1,(-1,0,0),nothing)],[]),
        (line((2,0,3),(2,0,0)),2π,[(1,(1,0,0),nothing)],[]),
        (line((2,0,3),(2,0,0)),π/2,[(1,(-s,-s,0),nothing)],[(1,(-s,-s,0))]),
        (line((3,0,2),(1,0,0)),2π,[(1,(s,0,s),nothing)],[]),
        (line((0,0,1),(1,0,0)),π/2,[(1,(-c,-c,-h),nothing)],[]),
        (poly([(0,0,0),(2,0,0),(2,0,5),(0,0,5)]),2π,
         [(2,(0,0,-1),1),(3,(-1,0,0),1),(4,(0,0,1),1)],[(2,(0,0,-1)),(4,(0,0,1))]),
        (poly([(0,0,0),(2,0,0),(2,0,5),(0,0,5)]),π/2,
         [(2,(0,0,-1),1),(3,(s,s,0),1),(4,(0,0,1),1),(5,(-1,0,0),-1)],[(5,(-1,0,0))]),
        (poly([(0,0,0),(0,0,5),(2,0,5),(2,0,0)]),2π,
         [(2,(0,0,1),-1),(3,(-1,0,0),nothing),(4,(0,0,-1),-1)],[(2,(0,0,1)),(4,(0,0,-1))]),
        (poly([(1,0,0),(2,0,0),(2,0,1),(1,0,1)]),2π,
         [(2,(0,0,-1),1),(3,(-1,0,0),1),(4,(0,0,1),1),(5,(1,0,0),nothing)],[]),
        (poly([(1,0,0),(1,0,1),(2,0,1),(2,0,0)]),π/2,
         [(2,(-s,-s,0),-1),(3,(0,0,1),-1),(4,(s,s,0),nothing),(5,(0,0,-1),-1),
          (6,(-1,0,0),1)],[(2,(-s,-s,0)),(6,(-1,0,0))]),
        (quarter_disk(false),π/2,[(2,(c,c,h),1),(3,(0,0,-1),1),(4,(-1,0,0),-1)],[]),
        (quarter_disk(true),2π,[(2,(0,0,-1),-1),(3,(-h,0,h),-1)],[(2,(0,0,-1))]),
        (arc_ring_cw,π/2,[(2,(0,0,-1),-1),(3,(-s,-s,0),-1),(4,(c,c,h),-1),
                          (5,(-1,0,0),1)],[(4,(c,c,h))]))
    for (make,angle,normals,meshes) in cases
        A.initialize()
        try
            A.option("General.Terminal",0)
            o=A.model.occ
            out=o.revolve([make(o)],0,0,0,0,0,1,angle)
            o.synchronize()
            volumes=[t for (d,t) in out if d==3]
            signs=Dict{Int,Int}()
            for v in volumes, (_,t) in A.model.get_boundary([(3,v)],false,true)
                signs[abs(t)]=sign(t)
            end
            for (f,normal,sgn) in normals
                @test A.model.get_normal(f,mid(f))≈collect(Float64.(normal)) atol=1e-12
                sgn===nothing || @test signs[f]==sgn
            end
            for v in volumes
                @test o.get_mass(3,v)>0
            end
            if !isempty(meshes)
                A.option("Mesh.MeshSizeMax",0.5)
                A.mesh.generate(2)
                for (f,direction) in meshes
                    total=meshsum(f)
                    @test total'*collect(Float64.(direction))>0.9*sqrt(total'*total)
                end
            end
        finally
            A.finalize()
        end
    end
end

@testset "Revolved and extruded conics report Gmsh's surface types" begin
    # OpenCASCADE canonizes the face a circle sweeps: a circle coplanar with
    # the axis revolves to a Sphere (centre on the axis line within
    # Precision::Confusion) or a Torus (centre farther from it than the
    # radius), else a Surface of Revolution, as an ellipse always does;
    # addDisk bounds its disk by an ellipse. Gmsh 4.15.2 types; Tessella
    # reported Surface of Revolution for every arc and Torus for addDisk.
    types(dim)=[A.model.get_type(dim,t) for (_,t) in A.model.get_entities(dim)]
    arc(o,a,c,b)=o.add_circle_arc(o.add_point(a...),o.add_point(c...),o.add_point(b...))
    for (a,c,b,expected) in (((1,0,0),(0,0,0),(0,0,1),"Sphere"),
                             ((1,0,5),(0,0,5),(0,0,6),"Sphere"),
                             ((0.6,0,5.8),(0,0,5),(1,0,5),"Sphere"),
                             ((1+5e-8,0,0),(5e-8,0,0),(5e-8,0,1),"Sphere"),
                             ((1+2e-7,0,0),(2e-7,0,0),(2e-7,0,1),"Surface of Revolution"),
                             ((3,0,0),(2,0,0),(2,0,1),"Torus"),
                             ((2+1e-9,0,0),(1+1e-9,0,0),(1+1e-9,0,1),"Torus"),
                             ((2,0,0),(1,0,0),(1,0,1),"Surface of Revolution"),
                             ((1.5,0,0),(0.5,0,0),(0.5,0,1),"Surface of Revolution"),
                             ((3,1,0),(2,1,0),(2,1,1),"Surface of Revolution"))
        # (an end 5e-8 off the axis is on it for the sweep; its rotated copy
        # misses the unmoved vertex by more than the 1e-9 endpoint check, so
        # that arc is revolved fully only)
        for angle in (c[1]==5e-8 ? (2π,) : (2π,π/3))
            A.initialize()
            try
                A.option("General.Terminal",0)
                o=A.model.occ
                o.revolve([(1,arc(o,a,c,b))],0,0,0,0,0,1,angle)
                o.synchronize()
                @test types(2)==[expected]
            finally
                A.finalize()
            end
        end
    end
    for (make,surfaces,curves) in (
            (o->o.revolve([(1,o.add_ellipse_arc(o.add_point(3,0,0),o.add_point(2,0,0),
                o.add_point(3,0,0),o.add_point(2,0,0.5)))],0,0,0,0,0,1,2π),
             ["Surface of Revolution"],["Ellipse","Circle","Circle"]),
            (o->o.revolve([(2,o.add_disk(5,0,0,1,1;zAxis=[0,1,0]))],0,0,0,0,0,1,2π),
             ["Plane","Surface of Revolution"],["Ellipse","Circle"]),
            (o->o.revolve([(2,o.add_disk(5,0,0,1,1;zAxis=[0,1,0]))],0,0,0,0,0,1,π/2),
             ["Plane","Surface of Revolution","Plane"],["Ellipse","Circle","Ellipse"]),
            (o->o.revolve([(2,o.add_plane_surface([o.add_curve_loop(
                [o.add_circle(5,0,0,1;zAxis=[0,1,0])])]))],0,0,0,0,0,1,2π),
             ["Plane","Torus"],["Circle","Circle"]),
            (o->begin
                 c=o.add_point(0,0,0); b=o.add_point(0,0,-1); t=o.add_point(0,0,1)
                 m=o.add_point(1,0,0)
                 o.revolve([(2,o.add_plane_surface([o.add_curve_loop([o.add_circle_arc(b,c,m),
                     o.add_circle_arc(m,c,t),o.add_line(t,b)])]))],0,0,0,0,0,1,2π)
             end,["Plane","Sphere","Sphere"],nothing),
            (o->begin
                 c=o.add_point(2,0,0); b=o.add_point(3,0,0); t=o.add_point(2,0,1)
                 o.revolve([(2,o.add_plane_surface([o.add_curve_loop([o.add_circle_arc(b,c,t),
                     o.add_line(t,c),o.add_line(c,b)])]))],0,0,0,0,0,1,2π)
             end,["Plane","Torus","Cylinder","Plane"],nothing),
            (o->o.extrude([(2,o.add_rectangle(0,0,0,3,2;roundedRadius=0.5))],0,0,1),
             ["Plane","Plane","Cylinder","Plane","Cylinder","Plane","Cylinder","Plane",
              "Cylinder","Plane"],nothing),
            (o->o.extrude([(2,o.add_rectangle(0,0,0,3,2;roundedRadius=0.5))],1,0,1),
             ["Plane","Plane","Unknown","Plane","Unknown","Plane","Unknown","Plane",
              "Unknown","Plane"],nothing),
            (o->o.extrude([(2,o.add_disk(0,0,0,2,2))],0,0,1),
             ["Plane","Unknown","Plane"],["Ellipse","Line","Ellipse"]),
            (o->o.extrude([(2,o.add_disk(0,0,0,2,2))],1,0,1),
             ["Plane","Unknown","Plane"],["Ellipse","Line","Ellipse"]),
            (o->o.extrude([(2,o.add_plane_surface([o.add_curve_loop(
                [o.add_circle(0,0,0,2)])]))],0,0,1),
             ["Plane","Cylinder","Plane"],["Circle","Line","Circle"]),
            (o->o.extrude([(2,o.add_disk(0,0,0,2,1))],0,0,1),
             ["Plane","Unknown","Plane"],["Ellipse","Line","Ellipse"]))
        A.initialize()
        try
            A.option("General.Terminal",0)
            o=A.model.occ
            make(o)
            o.synchronize()
            @test types(2)==surfaces
            curves===nothing || @test types(1)==curves
        finally
            A.finalize()
        end
    end
end

@testset "A profile end within Precision::Confusion of the axis is on it" begin
    # OpenCASCADE takes a vertex within Precision::Confusion of the axis for
    # one on it: no rim, a degenerate edge, and the rotated copy of a partial
    # turn ends at the same vertex. The rotated copy was the exact rotation
    # of the edge, which missed that vertex by up to 2e-7, so synchronize
    # then refused the model ("geometry is inconsistent with its endpoints").
    # Gmsh 4.15.2 lists, types, point counts and areas for the line
    # (rho,0,1)->(1,0,0); curved edges ending so close, off the axis, refuse a
    # partial turn (their rotated copy cannot end at the vertex exactly).
    gmsh_line=Dict(0.0=>(0.7404804896930611,4.442882938158366),
                   1e-9=>(0.7404804900633015,4.442882940379808),
                   5e-8=>(0.7404805082050725,4.442883049230435),
                   1e-7=>(0.7404805267170826,4.442883160302498),
                   2e-7=>(0.7404805637410987,4.4428833824465945))
    for (r,(partial,full)) in gmsh_line, (angle,area) in ((π/3,partial),(2π,full))
        A.initialize()
        try
            A.option("General.Terminal",0)
            o=A.model.occ
            l=o.add_line(o.add_point(r,0,1),o.add_point(1,0,0))
            out=o.revolve([(1,l)],0,0,0,0,0,1,angle)
            o.synchronize()
            @test out==(angle<2π ? [(1,4),(2,1),(1,2),(1,3)] : [(1,1),(2,1),(1,2),(1,3)])
            degenerate=r<=1e-7 ? "Unknown" : "Circle"
            @test [A.model.get_type(1,t) for (_,t) in A.model.get_entities(1)]==
                (angle<2π ? ["Line",degenerate,"Circle","Line"] : ["Line",degenerate,"Circle"])
            @test length(A.model.get_entities(0))==(angle<2π ? (r<=1e-7 ? 3 : 4) : 2)
            @test o.get_mass(2,out[2][2])≈area rtol=1e-12
        finally
            A.finalize()
        end
    end
    # Curved profiles. Gmsh 4.15.2 revolves them all (areas below; it types
    # the near-axis arcs Sphere, hence rtol 1e-6). A spline ends at the shared
    # vertex; an arc's exactly rotated copy misses it by 2·rho·sin(a/2), so a
    # partial turn of an arc ending 0 < rho <= 1e-7 off the axis is refused
    # with the model unchanged (the revolve went through and synchronize then
    # refused the model: "geometry is inconsistent with its endpoints").
    gmsh_curved=Dict((:arc,2π)=>Dict(0.0=>6.283185307179588,1e-9=>6.283185307179588,
                         5e-8=>6.2831853071795845,1e-7=>6.283185307179588,
                         2e-7=>6.2831872811004645),
                     (:spline,2π)=>Dict(0.0=>5.625367963714117,1e-9=>5.625367963803539,
                         5e-8=>5.625367968185224,1e-7=>5.625367972656315,
                         2e-7=>5.625367981598454),
                     (:arc,π/3)=>Dict(0.0=>1.0471975511965976,2e-7=>1.0471978801834108),
                     (:spline,π/3)=>Dict(0.0=>0.9375613272856858,
                         5e-8=>0.9375613280308708,1e-7=>0.9375613287760524,
                         2e-7=>0.9375613302664089))
    for r in (0.0,1e-9,5e-8,1e-7,2e-7), curved in (:arc,:spline), angle in (π/3,2π)
        A.initialize()
        try
            A.option("General.Terminal",0)
            o=A.model.occ
            e=curved===:arc ?
                o.add_circle_arc(o.add_point(1+r,0,0),o.add_point(r,0,0),o.add_point(r,0,1)) :
                o.add_spline([o.add_point(1,0,0),o.add_point(0.6,0,0.7),o.add_point(r,0,1)])
            if curved===:arc && angle<2π && 0<r<=1e-7
                before=_occ_counts()
                @test occursin("within Precision::Confusion of the revolution axis",
                    _errtext(()->o.revolve([(1,e)],0,0,0,0,0,1,angle)))
                @test _occ_counts()==before
                o.synchronize()
            else
                out=o.revolve([(1,e)],0,0,0,0,0,1,angle)
                o.synchronize()
                expected=get(gmsh_curved[(curved,angle)],r,nothing)
                expected===nothing || @test o.get_mass(2,out[2][2])≈expected rtol=1e-6
            end
        finally
            A.finalize()
        end
    end
end
