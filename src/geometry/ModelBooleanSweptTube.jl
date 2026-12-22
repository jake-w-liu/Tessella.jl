# The sphere at each end of a segment is tangent to its lateral face
# along the whole rim. A generic transverse intersection cannot recover
# this multiple root.
function _brep_swept_tube(solids)
    cylinders=Int[]
    balls=Int[]
    for (i,s) in enumerate(solids)
        if length(s.faces)==1 && only(s.faces).sg.occ===:sphere
            push!(balls,i)
        elseif length(s.faces)==3 && count(f->f.sg.occ===:cylinder,s.faces)==1
            push!(cylinders,i)
        else
            return nothing
        end
    end
    length(balls)==length(cylinders)+1 || return nothing
    return _brep_tube_chain(solids,cylinders,balls)
end

function _brep_tube_chain(solids,cylinders,balls)
    # Only intact, full primitives. A trimmed sphere or cylinder can have the
    # same supporting surface, but its complement must not be filled here.
    centres=NTuple{3,Float64}[]
    r=only(solids[first(balls)].faces).sg.radius
    for i in balls
        s=solids[i]
        f=only(s.faces)
        f.sg.radius==r && length(f.wires)==1 && length(s.edges)==3 &&
            count(e->e.curve.kind===:degenerate,s.edges)==2 &&
            any(e->e.curve.kind===:circle && abs(e.t1-e.t0-π)<1e-12,s.edges) ||
            return nothing
        push!(centres,f.sg.center)
    end
    adjacency=[Tuple{Int,Int}[] for _ in balls]
    tol=128*_brep_position_eps(max(r,maximum(_b3norm,centres)))
    isfinite(tol) && tol<r*1e-6 || return nothing
    for i in cylinders
        s=solids[i]
        f=only(f for f in s.faces if f.sg.occ===:cylinder)
        f.sg.radius==r && length(s.edges)==3 && length(f.wires)==1 &&
            count(f->f.sg.occ===:plane,s.faces)==2 || return nothing
        ends=Int[]
        for e in s.edges
            e.curve.kind===:circle || continue
            e.curve.r==r && abs(e.t1-e.t0-_OCC_TWO_PI)<1e-12 || return nothing
            idx=findfirst(c->_b3dist(c,e.curve.c)<=tol,centres)
            idx===nothing && return nothing
            push!(ends,idx)
        end
        length(ends)==2 && ends[1]!=ends[2] || return nothing
        a,b=ends
        push!(adjacency[a],(b,i))
        push!(adjacency[b],(a,i))
    end
    j=findfirst(e->length(e)==1,adjacency)
    j===nothing && return nothing
    ids=Int[j]
    segments=Int[]
    while true
        next=filter(p->length(ids)==1 || p[1]!=ids[end-1],adjacency[j])
        isempty(next) && break
        length(next)==1 || return nothing
        j,i=only(next)
        j in ids && return nothing
        push!(ids,j)
        push!(segments,i)
    end
    length(ids)==length(balls) || return nothing
    return _brep_tube_faces(centres[ids],r,segments,balls[ids])
end

# Before discarding the hidden parts, certify that only incident pieces
# of the open chain can intersect. Treat each segment as a full cylinder
# and each vertex as the exposed spherical wedge. Nonlocal balls may
# overlap on a sampled bend, even though their exposed wedges cannot.
# A separating plane for these larger sets also separates the trimmed
# pieces. Failure to find one leaves the operands to the general kernel.
function _tube_separated(P,T,r)
    n=length(T)
    # Odd indices denote vertices and even indices denote segments.
    function support(k,d)
        i=(k+1)÷2
        if iseven(k)
            return max(_b3dot(d,P[i]),_b3dot(d,P[i+1]))+r*_b3norm(_b3cross(T[i],d))
        end
        # For a unit vector w on an exposed wedge, w⋅Tprev ≥ 0 and
        # w⋅Tnext ≤ 0. Either hemisphere yields an upper bound.
        w=1.0
        i>1 && _b3dot(d,T[i-1])<0 && (w=min(w,_b3norm(_b3cross(T[i-1],d))))
        i<=n && _b3dot(d,T[i])>0 && (w=min(w,_b3norm(_b3cross(T[i],d))))
        return _b3dot(d,P[i])+r*w
    end
    clear(a,b,d)=support(a,d)+support(b,_b3mul(d,-1.0)) < -_BREP_TOL
    for a in 1:2n-1, b in a+2:2n+1
        b==a+2 && iseven(a) && continue # two cylinders sharing a miter
        ia=a÷2+1
        ib=(b+1)÷2
        any(k->clear(a,b,T[k]),ia:ib-1) && continue
        # A chord, an endpoint-to-axis perpendicular, or (for skew
        # cylinders) the common normal can separate nonlocal pieces.
        d=_b3(P[ib],P[ia])
        _b3norm(d)>0 && clear(a,b,_b3unit(d)) && continue
        if iseven(a)
            u=_b3(d,_b3mul(T[ia-1],_b3dot(d,T[ia-1])))
            _b3norm(u)>0 && clear(a,b,_b3unit(u)) && continue
        end
        if iseven(b)
            u=_b3(d,_b3mul(T[ib],_b3dot(d,T[ib])))
            _b3norm(u)>0 && clear(a,b,_b3unit(u)) && continue
        end
        if iseven(a) && iseven(b)
            u=_b3cross(T[ia-1],T[ib])
            _b3norm(u)>0 && clear(a,b,_b3mul(_b3unit(u),copysign(1.0,_b3dot(d,u)))) && continue
        end
        return false
    end
    return true
end

_tube_uv(u,v,du,dv)=(lin2d=((u,v),(du,dv)),)
_tube_circle(c,x,y,r)=(kind=:circle,c=c,n=_b3cross(x,y),x=x,y=y,r=r)
_tube_edge(key,crv,t0,t1,pc,fwd=true)=
    (;key,crv,t0,t1,vt0=t0,vt1=t1,pc,fwd,neg=false)
_tube_face(sg,wire,i)=(;sg,stag=0,sgn=1,oi=i,wires=[wire],uses=[(_brep_bit(i),1)])

function _tube_cap(c,r,T,B,Y,i,first)
    # The equator and the axial seam use the same angular origin as the
    # adjacent cylinder. The latitude row at the pole is a collapsed edge.
    sg=(occ=:sphere,center=c,axis=T,X=B,Y=Y,radius=r)
    lat=first ? -π/2 : π/2
    eq=_tube_circle(c,B,Y,r)
    mer=_tube_circle(c,B,T,r)
    pole=(kind=:degenerate,xyz=_b3add(c,_b3mul(T,first ? -r : r)))
    rim=_tube_edge((:rim,i),eq,0.0,_OCC_TWO_PI,_tube_uv(0.0,0.0,1.0,0.0),!first)
    base=_tube_edge((:pole,i),pole,0.0,_OCC_TWO_PI,_tube_uv(0.0,lat,1.0,0.0),first)
    seam(u,fwd)=_tube_edge((:meridian,i),mer,min(0.0,lat),max(0.0,lat),
                           _tube_uv(u,0.0,0.0,1.0),fwd)
    return _tube_face(sg,NamedTuple[first ? base : rim,seam(_OCC_TWO_PI,true),
                                    first ? rim : base,seam(0.0,false)],i)
end

function _tube_elbow(c,r,B,Y,T,Z,U,i,σ,angle)
    # Outer half rims are meridians of a spherical lune. Its north pole
    # is the signed bend normal. The latitude decreases along either rim.
    N=_b3mul(B,σ)
    sg=(occ=:sphere,center=c,axis=N,X=_b3mul(Y,σ),Y=T,radius=r)
    t=σ>0 ? 0.0 : Float64(π)
    pole(s)=_tube_edge((:pole,i,s),(kind=:degenerate,xyz=_b3add(c,_b3mul(N,r*s))),
        0.0,angle,_tube_uv(0.0,s*π/2,1.0,0.0),s<0)
    a=_tube_edge((:arc,i,1),_tube_circle(c,B,Y,r),t,t+π,
                 _tube_uv(0.0,π/2+t,0.0,-1.0))
    b=_tube_edge((:arc,i,2),_tube_circle(c,B,Z,r),t,t+π,
                 _tube_uv(angle,π/2+t,0.0,-1.0),false)
    face=_tube_face(sg,NamedTuple[a,pole(-1),b,pole(1)],i)

    # The inner wall intersection lies in the plane with normal T+U.
    # Its projection on either normal disk is exactly half a circle.
    n=_b3unit(_b3add(T,U))
    x=_b3unit(_b3add(Y,Z))
    y=_b3mul(B,-1.0)
    rx=r/cos(angle/2)
    g=(occ=:ellipse,center=c,n=n,X=x,Y=y,rx=rx,ry=r,t0=0.0,t1=_OCC_TWO_PI)
    ellipse=(kind=:ellipse,c=c,n=n,x=x,y=y,rx=rx,ry=r,g=g)
    return (;face,a,b,ellipse,σ,offset=σ*r*tan(angle/2))
end

function _tube_section(c,r,B,Y,h,i,bend,first)
    if bend===nothing
        return NamedTuple[_tube_edge((:rim,i),_tube_circle(c,B,Y,r),0.0,_OCC_TWO_PI,
                                     _tube_uv(0.0,h,1.0,0.0),first)]
    end
    a=first ? bend.b : bend.a
    outer=merge(a,(pc=_tube_uv(0.0,h,1.0,0.0),fwd=first))
    lo=bend.σ>0 ? π/2 : -π/2
    # On the cylinder the inner half ellipse is (u,v)=(q+π/2,h+d cos q).
    # Use the same cubic Hermite pcurve format as all fitted sections;
    # the cosine interpolation error is bounded by |d| * step^4 / 384.
    # Hold it to 1e-10 of the radius: an absolute 1e-10 cost a 30 μm
    # elbow 1e-7 of its volume.
    d=first ? -bend.offset : bend.offset
    n=clamp(ceil(Int,π*(abs(d)/(384e-10*r))^0.25),4,2048)
    ts=collect(range(lo,lo+π;length=n+1))
    pc=(spl2d=_hermite_bspline_2d(ts,[(q+π/2,h+d*cos(q)) for q in ts],
                                    [(1.0,-d*sin(q)) for q in ts]),)
    inner=_tube_edge((:miter,i),bend.ellipse,lo,lo+π,pc,first)
    return (bend.σ>0)==first ? NamedTuple[outer,inner] : NamedTuple[inner,outer]
end

function _tube_cylinder!(kept,c,r,t,x,lo,hi,bottom,top,owner,piece)
    sg=(occ=:cylinder,center=c,axis=t,X=x,Y=_b3cross(t,x),radius=r,height=hi)
    line=(kind=:line,o=_b3add(c,_b3mul(x,r)),d=t)
    seam(u,fwd)=_tube_edge((:seam,owner,piece),line,lo,hi,_tube_uv(u,0.0,0.0,1.0),fwd)
    wire=NamedTuple[bottom...,seam(_OCC_TWO_PI,true),top...,seam(0.0,false)]
    push!(kept,_tube_face(sg,wire,owner))
end

function _brep_tube_faces(P,r,segments,balls)
    n=length(segments)
    H=[_b3dist(P[i+1],P[i]) for i in 1:n]
    all(h->isfinite(h) && h>_BREP_TOL,H) || return nothing
    T=[_b3unit(_b3(P[i+1],P[i])) for i in 1:n]
    _tube_separated(P,T,r) || return nothing
    B=first(_occ_ax2_frame(T[1]))
    for i in 2:n
        b=_b3cross(T[i-1],T[i])
        if _b3norm(b)>1e-12
            B=_b3unit(b)
            break
        end
    end
    frames=fill(B,n+1)
    kept=NamedTuple[]
    bends=Union{Nothing,NamedTuple}[nothing for _ in balls]
    # The angle bisectors partition this tube into slabs. Each cylinder
    # must reach its whole miter and stay clear of remote turns.
    for i in 2:n
        t,u=T[i-1],T[i]
        b=_b3cross(t,u)
        angle=atan(_b3norm(b),_b3dot(t,u))
        frames[i]=frames[i-1]
        angle<1e-12 && continue
        angle<π-1e-12 || return nothing
        σ=copysign(1.0,_b3dot(frames[i],b))
        B=_b3mul(_b3unit(b),σ)
        # Bends in one plane keep one frame. Coordinates given to ten
        # digits tilt the bend normals of a planar wire by 1e-9 (6e-10
        # rejected such a wire), too little for a ring of arcs between
        # the two frames. Holding the frame changes the rims by that
        # relative amount.
        if _b3dist(B,frames[i])<1e-8
            B=frames[i]
        end
        frames[i]=B
        bends[i]=_tube_elbow(P[i],r,B,_b3cross(t,B),t,_b3cross(u,B),u,balls[i],σ,angle)
        push!(kept,bends[i].face)
    end
    frames[end]=frames[n]
    reach(i)=bends[i]===nothing ? 0.0 : abs(bends[i].offset)
    all(i->reach(i)+reach(i+1)+_BREP_TOL<H[i],1:n) || return nothing
    push!(kept,_tube_cap(P[1],r,T[1],frames[1],_b3cross(T[1],frames[1]),balls[1],true))
    for i in 1:n
        h=H[i]
        t=T[i]
        x,z=frames[i],frames[i+1]
        y=_b3cross(t,x)
        bottom=_tube_section(P[i],r,x,y,0.0,balls[i],bends[i],true)
        top=_tube_section(P[i+1],r,z,_b3cross(t,z),h,balls[i+1],bends[i+1],false)
        mid=0.0
        if x!=z
            # The two bends use different meridian planes. Split the
            # carrier between their trimmed regions and sew both charts
            # to the same circular arcs. No twisted or faceted seam.
            mid=(h+reach(i)-reach(i+1))/2
            δ=mod2pi(atan(_b3dot(y,z),_b3dot(x,z)))
            min(δ,_OCC_TWO_PI-δ)*r>_BREP_TOL || return nothing
            circle=_tube_circle(_b3add(P[i],_b3mul(t,mid)),x,y,r)
            arc(k,a,b,offset,fwd)=_tube_edge((:ring,i,k),circle,a,b,
                _tube_uv(offset,mid,1.0,0.0),fwd)
            high=NamedTuple[arc(2,δ,_OCC_TWO_PI,0.0,false),arc(1,0.0,δ,0.0,false)]
            _tube_cylinder!(kept,P[i],r,t,x,0.0,mid,bottom,high,segments[i],1)
            bottom=NamedTuple[arc(2,δ,_OCC_TWO_PI,-δ,true),arc(1,0.0,δ,_OCC_TWO_PI-δ,true)]
        end
        _tube_cylinder!(kept,P[i],r,t,z,mid,h,bottom,top,segments[i],2)
        if i>1 && bends[i]===nothing
            # A redundant ball at a straight join has no unique face,
            # but contributes to the fused volume's operand image.
            push!(kept[end].uses,(_brep_bit(balls[i]),1))
        end
    end
    push!(kept,_tube_cap(P[end],r,T[end],frames[end],_b3cross(T[end],frames[end]),balls[end],false))
    return kept
end
