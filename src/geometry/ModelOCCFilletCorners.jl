# ── Corner blends of `occ.fillet` (`ChFi3d_Builder` corners) ─────────────────
#
# Two or three straight filleted edges of a solid meeting at a vertex. Only
# the orthogonal equal-radius corner of a box-like solid is built, as
# OpenCASCADE builds it:
#
# - two blends (`PerformTwoCorner`): the cylinders meet along the quarter
#   ellipse of their intersection (`IntAna_QuadQuadGeo`), from the corner
#   point on their common face to the point on the unblended edge; the
#   tangent lines on the other faces run to that point;
# - three blends (`PerformThreeCorner`, `ChFiKPart` sphere): a sphere octant
#   of the blend radius centred where the three cylinder axes meet. The
#   pivot is the first of the three edges in the fillet's edge list
#   (`ChFi3d_SearchPivot` takes the first stripe on a symmetric corner); the
#   pivot's end arc is the equator, the other two end arcs are meridians and
#   the pole, on the face of the other two edges, carries a degenerate edge.

# One end of a filleted straight edge.
struct _OCCFilletEnd
    v::UInt64                    # the edge's vertex at this end
    tA::NTuple{3,Float64}        # tangent point on the edge's first face
    tB::NTuple{3,Float64}        # tangent point on its second face
    s::NTuple{3,Float64}         # the blend axis at the vertex
    cen::NTuple{3,Float64}       # centre of the end arc or corner ellipse
    kind::Symbol                 # :free, :pair or :triple
    fC::UInt64                   # the end face
    sA::UInt64                   # the other edge of the vertex on face A
    sB::UInt64                   # the other edge of the vertex on face B
end

# A vertex where several blends meet.
struct _OCCFilletCorner
    v::UInt64
    cen::NTuple{3,Float64}
    edges::Vector{UInt64}
    dirs::Vector{NTuple{3,Float64}}   # each edge's direction away from v
end

# The end of a straight fillet on oblique end faces (a chamfer face, a face
# not orthogonal to the edge): the tangent points on the edge's two faces,
# the end faces from the first face's side to the second's, the points where
# the cylinder crosses the edges between consecutive end faces, and the
# plane sections (end face, from, to) that close the blend there.
struct _OCCFilletPlaneEnd
    tA::NTuple{3,Float64}
    tB::NTuple{3,Float64}
    faces::Vector{UInt64}
    cuts::Vector{Tuple{UInt64,NTuple{3,Float64}}}
    segs::Vector{Tuple{UInt64,NTuple{3,Float64},NTuple{3,Float64}}}
end

function _occ_fillet_plane_end(kernel,vv,pv,eid,fA,fB,sA,sB,ue,s,r,leg,uA,
                               uB,edge_faces,vert_edges,fnormals,isplane,
                               line_req,et,caller)
    other(x,f)=only(g for g in edge_faces[x] if g!=f)
    for x in vert_edges[vv]
        x!=eid && haskey(line_req,x) && throw(ArgumentError(
            "$caller: a blend meeting other blends on oblique end faces " *
            "(Curve[$et]) is unsupported"))
    end
    faces=UInt64[other(sA,fA)]
    cuts=Tuple{UInt64,NTuple{3,Float64}}[]
    prev=sA
    for _ in 1:length(vert_edges[vv])
        cur=faces[end]
        sB in vert_edges[vv] && cur in edge_faces[sB] && break
        nxt=nothing
        for x in vert_edges[vv]
            (x==prev || x==eid || x==sA) && continue
            cur in edge_faces[x] && (nxt=x; break)
        end
        nxt===nothing && throw(ArgumentError(
            "$caller: broken corner topology on Curve[$et]"))
        push!(cuts,(nxt,pv)); push!(faces,other(nxt,cur)); prev=nxt
    end
    faces[end] in edge_faces[sB] || throw(ArgumentError(
        "$caller: broken corner topology on Curve[$et]"))
    for f in faces
        isplane[f] || throw(ArgumentError(
            "$caller: Curve[$et] ends on a non-planar face — surface blends " *
            "are unsupported"))
    end
    hit(p0,f)=(n=fnormals[f];
        _occ3_add(p0,_occ3_scale(ue,(_dot3(n,pv)-_dot3(n,p0))/_dot3(n,ue))))
    tA=hit(_occ3_add(pv,_occ3_scale(uA,leg)),faces[1])
    tB=hit(_occ3_add(pv,_occ3_scale(uB,leg)),faces[end])
    # where the cylinder (axis s + λ·ue, radius r) crosses each edge between
    # two end faces, nearest the vertex
    w=_occ3_sub(pv,s)
    wp=_occ3_sub(w,_occ3_scale(ue,_dot3(w,ue)))
    for k in eachindex(cuts)
        x=cuts[k][1]
        o=only(c for c in kernel.shapes[x].children if c!=vv)
        d=_occ3_sub(kernel.shapes[o].geometry.point,pv)
        L=_occ_modulus(d); d=_occ3_scale(d,1.0/L)
        dp=_occ3_sub(d,_occ3_scale(ue,_dot3(d,ue)))
        a=_dot3(dp,dp); b=2*_dot3(wp,dp); c=_dot3(wp,wp)-r*r
        disc=b*b-4a*c
        (a>0 && disc>=0) || throw(ArgumentError(
            "$caller: fillet on Curve[$et] misses an end edge"))
        sq=sqrt(disc)
        μ=(-b-sq)/(2a); μ<=1e-12 && (μ=(-b+sq)/(2a))
        (1e-12<μ<L-1e-9) || throw(ArgumentError(
            "$caller: fillet on Curve[$et] overruns an end edge"))
        cuts[k]=(x,_occ3_add(pv,_occ3_scale(d,μ)))
    end
    segs=Tuple{UInt64,NTuple{3,Float64},NTuple{3,Float64}}[]
    prevp=tA
    for k in eachindex(faces)
        q=k<=length(cuts) ? cuts[k][2] : tB
        push!(segs,(faces[k],prevp,q)); prevp=q
    end
    return _OCCFilletPlaneEnd(tA,tB,faces,cuts,segs)
end

# The arc from P to Q of the ellipse in which the plane of normal `n` cuts
# the cylinder of axis s + λ·t and radius r; bound under a fresh curve tag.
function _occ_fillet_plane_ellipse!(kernel,P,Q,iP,iQ,s,t,r,n,caller)
    ct=_dot3(n,t)
    c=_occ3_add(s,_occ3_scale(t,_dot3(n,_occ3_sub(P,s))/ct))
    m=_occ_dir(_occ_cross(n,t))
    X=_occ_dir(_occ_cross(m,n))
    rx=r/abs(ct); ry=r
    Y=m
    par(p,Y)=(d=_occ3_sub(p,c); atan(_dot3(d,Y)/ry,_dot3(d,X)/rx))
    τP=par(P,Y); τQ=par(Q,Y)
    span=mod(τQ-τP,_OCC_TWO_PI)
    if span>π
        Y=_occ3_scale(Y,-1.0)
        τP=par(P,Y); τQ=par(Q,Y)
        span=mod(τQ-τP,_OCC_TWO_PI)
    end
    g=(occ=:ellipse,center=c,n=_occ_cross(X,Y),X=X,Y=Y,rx=rx,ry=ry,
       t0=τP,t1=τP+span,native_type="TrimmedCurve")
    tag=_model_occ_next_tag(kernel,1,-1,caller)
    id=only(_model_occ_reserve_shapes(kernel,1,caller))
    _model_occ_bind_shape!(kernel,1,tag,id,
        _ModelOCCShape(1,(kind=:ellipse,geometry=g),UInt64[iP,iQ]))
    kernel.next_shape=id+UInt64(1)
    return id
end

# The point at distance r from both edges `d` and `e` of the vertex `p` on
# their common face; symmetric in the two directions.
_occ_fillet_corner_point(p,d,e,r)=_occ3_add(p,_occ3_scale(_occ3_add(d,e),r))

# (p − s)/r without its component along the unit axis `t`; exactly
# (p − s)/r when p lies in the plane through s normal to t.
function _occ_fillet_radial(p,s,t,r)
    d=_occ3_sub(p,s)
    a=_dot3(d,t)
    a==0.0 || (d=_occ3_sub(d,_occ3_scale(t,a)))
    return _occ3_scale(d,1.0/r)
end

# The point where the planes n·x = b of three (unit) normals meet; nothing
# when they are nearly parallel.
function _occ_planes_meet(n1,b1,n2,b2,n3,b3)
    c23=_occ_cross(n2,n3)
    det=_dot3(n1,c23)
    abs(det)<1e-12 && return nothing
    return _occ3_scale(_occ3_add(_occ3_add(_occ3_scale(c23,b1),
        _occ3_scale(_occ_cross(n3,n1),b2)),_occ3_scale(_occ_cross(n1,n2),b3)),
        1.0/det)
end

# `occ.chamfer` at a vertex where three chamfered edges meet
# (`ChFi3d_ChBuilder::PerformThreeCorner`). `list` holds, per chamfer in
# request order, (edge, its plane's index in `nplanes`, its two faces). Two
# chamfers meet on their common face where their lines cross (Q). The pivot
# is the first chamfer the other two (deb, fin) meet farther from the vertex
# than they meet each other (`ChFi3d_SearchPivot`; the first when none
# does). On the face of deb and fin, A and B are the points of their lines
# across from where they meet the pivot (same spine parameter). The corner
# is the triangle of the three crossings when |A−B| < 0.3·max(|B−Q_pd|,
# |A−Q_pf|), else the quadrilateral A, B, Q_pf, Q_pd: a plane through A,
# Q_pf, Q_pd when B lies on it, otherwise the bilinear patch on its four
# straight sides (OpenCASCADE fills them with `GeomFill_ConstrainedFilling`,
# whose surface is that patch: Gmsh 4.15.2's volumes agree to 1e-15). The
# coplanarity tests are relative to the corner; OpenCASCADE's absolute
# 1e-7 makes corners below about 0.015 planar (wedge, d=0.01: 0.49983417
# instead of a patch) and depends on the scale and the offset of the part.
# Planar corners add their half-space to `nplanes`/`nbs`; the patches are
# returned for the rebuild.
function _occ_chamfer_corners!(kernel,vchamfers,face_plane,vert_degree,
                               nplanes,nbs,caller)
    patches=NamedTuple[]
    for v in sort!(collect(keys(vchamfers)))
        list=vchamfers[v]
        length(list)==3 || continue
        get(vert_degree,v,0)==3 || throw(ArgumentError(
            "$caller: three chamfers meeting at a vertex of more than " *
            "three edges are unsupported"))
        pv=kernel.shapes[v].geometry.point
        us=NTuple{3,Float64}[]
        for (eid,_,_,_) in list
            o=only(c for c in kernel.shapes[eid].children if c!=v)
            push!(us,_occ_dir(_occ3_sub(kernel.shapes[o].geometry.point,pv)))
        end
        common=Dict{Tuple{Int,Int},UInt64}()
        Q=Dict{Tuple{Int,Int},NTuple{3,Float64}}()
        for a in 1:3, b in a+1:3
            fs=UInt64[f for f in (list[a][3],list[a][4])
                      if f in (list[b][3],list[b][4])]
            length(fs)==1 || throw(ArgumentError(
                "$caller: the chamfers at a corner do not meet pairwise " *
                "on common faces — unsupported"))
            ia,ib,iF=list[a][2],list[b][2],face_plane[fs[1]]
            q=_occ_planes_meet(nplanes[ia],nbs[ia],nplanes[ib],nbs[ib],
                               nplanes[iF],nbs[iF])
            q===nothing && throw(ArgumentError(
                "$caller: degenerate chamfer corner"))
            common[(a,b)]=common[(b,a)]=fs[1]
            Q[(a,b)]=Q[(b,a)]=q
        end
        λ(a,x)=_dot3(_occ3_sub(x,pv),us[a])
        ext=0.0
        for q in values(Q)
            ext=max(ext,_occ_modulus(_occ3_sub(q,pv)))
        end
        p=1
        for i in 1:3
            d=mod1(i+1,3); f=mod1(i+2,3)
            if λ(d,Q[(d,i)])-λ(d,Q[(d,f)])>=-1e-9*ext &&
               λ(f,Q[(f,i)])-λ(f,Q[(f,d)])>=-1e-9*ext
                p=i; break
            end
        end
        d=mod1(p+1,3); f=mod1(p+2,3)
        Qpd=Q[(p,d)]; Qpf=Q[(p,f)]
        ic_d,ic_f,ic_p=list[d][2],list[f][2],list[p][2]
        iFp=face_plane[common[(d,f)]]
        A=_occ_planes_meet(nplanes[ic_d],nbs[ic_d],nplanes[iFp],nbs[iFp],
                           us[d],_dot3(us[d],Qpd))
        B=_occ_planes_meet(nplanes[ic_f],nbs[ic_f],nplanes[iFp],nbs[iFp],
                           us[f],_dot3(us[f],Qpf))
        (A===nothing || B===nothing) && throw(ArgumentError(
            "$caller: degenerate chamfer corner"))
        dmin=max(_occ_modulus(_occ3_sub(B,Qpd)),_occ_modulus(_occ3_sub(A,Qpf)))
        P1,P2,P3=Q[(d,f)],Qpf,Qpd
        if !(_occ_modulus(_occ3_sub(A,B))<0.3*dmin)
            nrm=_occ_cross(_occ3_sub(Qpf,A),_occ3_sub(Qpd,A))
            nl=_occ_modulus(nrm)
            if nl>1e-7*dmin*dmin &&
               abs(_dot3(_occ3_sub(B,A),nrm))>1e-7*dmin*nl
                push!(patches,(pv=pv,A=A,B=B,C=Qpf,D=Qpd,fp=iFp,cf=ic_f,
                               cp=ic_p,cd=ic_d))
                continue
            end
            P1=A
        end
        n=_occ_dir(_occ_cross(_occ3_sub(P2,P1),_occ3_sub(P3,P1)))
        b=_dot3(n,P1)
        _dot3(n,pv)>b || (n=_occ3_scale(n,-1.0); b=-b)
        push!(nplanes,n); push!(nbs,b)
    end
    return patches
end

# The quarter ellipse from P (minor-axis end) to Q (major-axis end) about
# `cen`, parameter in [-π/2,0]; bound under a fresh curve tag.
function _occ_fillet_add_ellipse!(kernel,P,Q,cen,iP,iQ,caller)
    q=_occ3_sub(Q,cen); p=_occ3_sub(P,cen)
    rx=_occ_modulus(q); ry=_occ_modulus(p)
    X=_occ3_scale(q,1.0/rx); Y=_occ3_scale(p,-1.0/ry)
    g=(occ=:ellipse,center=cen,n=_occ_cross(X,Y),X=X,Y=Y,rx=rx,ry=ry,
       t0=-π/2,t1=0.0,native_type="TrimmedCurve")
    tag=_model_occ_next_tag(kernel,1,-1,caller)
    id=only(_model_occ_reserve_shapes(kernel,1,caller))
    _model_occ_bind_shape!(kernel,1,tag,id,
        _ModelOCCShape(1,(kind=:ellipse,geometry=g),UInt64[iP,iQ]))
    kernel.next_shape=id+UInt64(1)
    return id
end

# The line of contact uses the source edge's axial parameter. An oblique
# end can cut it before v=0 or beyond v=L.
function _occ_fillet_tangent!(kernel, id, center, axis)
    shape = kernel.shapes[id]
    p = kernel.shapes[shape.children[1]].geometry.point
    q = kernel.shapes[shape.children[2]].geometry.point
    t0 = _dot3(_occ3_sub(p, center), axis)
    t1 = _dot3(_occ3_sub(q, center), axis)
    origin = _occ3_sub(p, _occ3_scale(axis, t0))
    line = (occ=:line, origin=origin, dir=axis, t0=t0, t1=t1)
    kernel.shapes[id] = _ModelOCCShape(1, (kind=:line, geometry=line), shape.children)
    return nothing
end

# The axial extrema of a trimmed cylinder occur on its ends. A plane
# section can have an interior extremum where d(a cos t + b sin t)/dt = 0.
function _occ_fillet_axial_bounds(kernel, ends, center, axis)
    project(p) = _dot3(_occ3_sub(p, center), axis)
    lo, hi = Inf, -Inf
    for arcs in ends, (edge, _) in arcs
        shape = kernel.shapes[edge]
        for vertex in shape.children
            v = project(kernel.shapes[vertex].geometry.point)
            lo, hi = min(lo, v), max(hi, v)
        end
        g = shape.geometry.geometry
        g.occ === :ellipse || continue
        phase = atan(g.ry * _dot3(g.Y, axis), g.rx * _dot3(g.X, axis))
        t = g.t0 + mod(phase - g.t0, π)
        while t < g.t1
            v = project(_occ_ellipse_point(g, t))
            lo, hi = min(lo, v), max(hi, v)
            t += π
        end
    end
    return (lo, hi)
end

# The trace of the ellipse record `eg` on the cylinder (axis point `s0`,
# frame X, Y, axis `Z`), as a clamped degree-7 B-spline interpolating the
# exact (u,v) at the Greville abscissae of eight uniform spans (u is linear
# in the ellipse parameter and reproduced exactly, v to about 1e-12 r).
function _occ_fillet_cyl_trace(eg,s0,X,Y,Z)
    p=7; nspan=8
    t0,t1=eg.t0,eg.t1
    knots=Float64[]
    for _ in 1:p+1
        push!(knots,t0)
    end
    for k in 1:nspan-1
        push!(knots,t0+(t1-t0)*k/nspan)
    end
    for _ in 1:p+1
        push!(knots,t1)
    end
    n=nspan+p
    A=zeros(n,n); bu=zeros(n); bv=zeros(n)
    uprev=nothing
    for i in 1:n
        g=0.0
        for j in i+1:i+p
            g+=knots[j]
        end
        g/=p
        pt=_occ_ellipse_point(eg,g)
        d=_occ3_sub(pt,s0)
        u=atan(_dot3(d,Y),_dot3(d,X))
        uprev===nothing || (u+=_OCC_TWO_PI*round((uprev-u)/_OCC_TWO_PI))
        uprev=u
        s=clamp(searchsortedlast(knots,g),p+1,n)
        row=_loft_basis_row(knots,p,s,g,n)
        for j in 1:n
            A[i,j]=row[j]
        end
        bu[i]=u; bv[i]=_dot3(d,Z)
    end
    cu=A\bu; cv=A\bv
    cps=NTuple{2,Float64}[]
    for i in 1:n
        push!(cps,(cu[i],cv[i]))
    end
    return (spl2d=(knots,p,cps),)
end

# Parameter of the point `q` on the circle record `ag`, in its own range.
function _occ_fillet_arc_param(ag,q)
    d=_occ3_sub(q,ag.center)
    t=atan(_dot3(d,_occ_circle_y(ag)),_dot3(d,ag.X))
    t+=_OCC_TWO_PI*round((0.5*(ag.t0+ag.t1)-t)/_OCC_TWO_PI)
    return t
end

# The lin2d trace (u,v)(t) of the arc `ag` on the sphere (center C, frame
# X, Y, Z) when it is a parallel (`meridian=false`) or a meridian.
function _occ_fillet_sphere_arc_pc(ag,C,X,Y,Z,meridian)
    t=ag.t0
    p=_occ3_sub(_occ_circle_point(ag,t),C)
    x=_dot3(p,X); y=_dot3(p,Y); z=_dot3(p,Z)
    u=atan(y,x); v=atan(z,sqrt(x*x+y*y))
    u<-1e-9 && (u+=_OCC_TWO_PI)
    # the parameter's turning sense against the chart direction
    q=_occ3_sub(_occ_circle_point(ag,t+1e-3),C)
    if meridian
        dv=atan(_dot3(q,Z),sqrt(_dot3(q,X)^2+_dot3(q,Y)^2))-v
        s=dv>0 ? 1.0 : -1.0
        # the longitude away from the pole the arc may start at
        pm=_occ3_sub(_occ_circle_point(ag,0.5*(ag.t0+ag.t1)),C)
        um=atan(_dot3(pm,Y),_dot3(pm,X))
        u=abs(um)<abs(um-π/2) ? 0.0 : π/2
        return (lin2d=((u,v-s*t),(0.0,s)),)
    end
    du=atan(_dot3(q,Y),_dot3(q,X))-atan(y,x)
    du=du-_OCC_TWO_PI*round(du/_OCC_TWO_PI)
    s=du>0 ? 1.0 : -1.0
    return (lin2d=((u-s*t,v),(s,0.0)),)
end

# The sphere octant at a three-blend corner `c`.
function _occ_fillet_sphere_corner!(m,kernel,c::_OCCFilletCorner,line_rank,
                                    line_req,end_edge,ptfun,shell_uses,caller)
    ord=sortperm(c.edges,by=e->line_rank[e])
    ep,es,et=c.edges[ord[1]],c.edges[ord[2]],c.edges[ord[3]]
    up,us,ut=c.dirs[ord[1]],c.dirs[ord[2]],c.dirs[ord[3]]
    r=line_req[ep]; C=c.cen
    Z=up; X=_occ3_scale(ut,-1.0); Y=_occ3_scale(us,-1.0)
    pole=_occ3_add(C,_occ3_scale(up,-r))
    q0=_occ3_add(C,_occ3_scale(ut,-r))   # (u,v)=(0,0)
    q1=_occ3_add(C,_occ3_scale(us,-r))   # (π/2,0)
    ipole=kernel.bindings[(0,ptfun(pole))]
    i0=kernel.bindings[(0,ptfun(q0))]
    i1=kernel.bindings[(0,ptfun(q1))]
    aeq=end_edge[(ep,c.v)]; am0=end_edge[(es,c.v)]; am1=end_edge[(et,c.v)]
    pc=Dict{Int,NamedTuple}()
    face=(occ=:sphere,center=C,radius=r,axis=Z,X=X,Y=Y,pcurves=pc)
    dtag=_model_occ_next_tag(kernel,1,-1,caller)
    did=only(_model_occ_reserve_shapes(kernel,1,caller))
    _model_occ_bind_shape!(kernel,1,dtag,did,
        _ModelOCCShape(1,(kind=:degenerate,
            geometry=(occ=:degenerate,t0=0.0,t1=π/2,face=face)),
            UInt64[ipole,ipole]))
    kernel.next_shape=did+UInt64(1)
    pc[dtag]=(fwd=(lin2d=((0.0,-π/2),(1.0,0.0)),),rev=nothing)
    for (aid,mer) in ((aeq,false),(am0,true),(am1,true))
        ag=kernel.shapes[aid].geometry.geometry
        pc[_model_occ_shape_tag(kernel,aid,caller)]=
            (fwd=_occ_fillet_sphere_arc_pc(ag,C,X,Y,Z,mer),rev=nothing)
    end
    # uv loop (0,0)→(0,-π/2)→(π/2,-π/2)→(π/2,0)→(0,0)
    uses=Tuple{UInt64,Bool}[
        (am0,kernel.shapes[am0].children[1]!=i0),
        (did,false),
        (am1,kernel.shapes[am1].children[1]!=ipole),
        (aeq,kernel.shapes[aeq].children[1]!=i1)]
    wt=_occ_wire_from_uses!(m,uses,caller)
    wid=kernel.bindings[(-1,wt)]
    ftag=_model_occ_next_tag(kernel,2,-1,caller)
    fid=only(_model_occ_reserve_shapes(kernel,1,caller))
    _model_occ_bind_shape!(kernel,2,ftag,fid,
        _ModelOCCShape(2,(kind=:sphere,geometry=face),UInt64[wid]))
    kernel.next_shape=fid+UInt64(1)
    # the natural normal of a left-handed frame points into the sphere,
    # toward the solid
    h=_dot3(_occ_cross(X,Y),Z)
    push!(shell_uses,(fid,h<0))
    return fid
end
