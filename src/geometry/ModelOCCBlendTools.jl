# Chamfers and fillets made with tools.
#
# The exact builders in ModelOCCLoft.jl rewrite the faces around a blended edge. They
# take convex edges between planes and convex rims that are full circles. This file
# blends the other straight and circular edges: concave ones, arcs, edges beside
# cylinders, and edges that go on in one another. For every edge it builds the sliver
# between the edge and its blend as a solid. The slivers at convex edges are cut off,
# those at concave edges are added.

# Thrown by an exact builder for a blend that it does not make.
struct _OCCBlendRefusal <: Exception
    msg::String
end
Base.showerror(io::IO,e::_OCCBlendRefusal)=print(io,e.msg)

# The faces of a solid (with their sense in the shell), the faces around each edge, the
# edges at each vertex and the sense of an edge in a face's wire.
struct _OCCBlendBody
    faces::Dict{UInt64,Bool}
    around::Dict{UInt64,Vector{UInt64}}
    at::Dict{UInt64,Vector{UInt64}}
    sense::Dict{Tuple{UInt64,UInt64},Bool}
end
function _occ_blend_body(kernel,vid)
    B=_OCCBlendBody(Dict{UInt64,Bool}(),Dict{UInt64,Vector{UInt64}}(),
        Dict{UInt64,Vector{UInt64}}(),Dict{Tuple{UInt64,UInt64},Bool}())
    for shell in kernel.shapes[vid].children,(f,rev) in kernel.shapes[shell].geometry.uses
        B.faces[f]=rev
        for w in kernel.shapes[f].children,(e,back) in kernel.shapes[w].geometry.uses
            push!(get!(Vector{UInt64},B.around,e),f)
            B.sense[(f,e)]=back
            for v in unique(kernel.shapes[e].children)
                es=get!(Vector{UInt64},B.at,v)
                e in es || push!(es,e)
            end
        end
    end
    return B
end

# An edge to blend. Its section plane has coordinates in which the edge is the point
# `rim`, and each face a line or a circle (`sides`, with the direction `d` into the face
# and the outward normal `out`). `range` is that of the edge's parameter, from the
# vertex `ends[1]` to `ends[2]`: the length along a line, the angle of a circle.
struct _OCCBlendEdge
    id::UInt64
    tag::Int
    round::Bool
    origin::NTuple{3,Float64}
    axis::NTuple{3,Float64}
    x::NTuple{3,Float64}
    y::NTuple{3,Float64}
    rim::NTuple{2,Float64}
    range::NTuple{2,Float64}
    ends::NTuple{2,UInt64}
    faces::NTuple{2,UInt64}
    sides::NTuple{2,NamedTuple}
    convex::Bool
end
_occ_blend_closed(e::_OCCBlendEdge)=e.ends[1]==e.ends[2]

_occ_blend_radial(e,s)=_occ3_add(_occ3_scale(e.x,cos(s)),_occ3_scale(e.y,sin(s)))
function _occ_blend_place(e,q,s)
    p=e.round ? _occ3_add(_occ3_scale(_occ_blend_radial(e,s),q[1]),_occ3_scale(e.axis,q[2])) :
        _occ3_add(_occ3_add(_occ3_scale(e.x,q[1]),_occ3_scale(e.y,q[2])),_occ3_scale(e.axis,s))
    return _occ3_add(e.origin,p)
end
# the direction of growing s, and how fast the section point q moves along it
_occ_blend_along(e,s)=e.round ? _occ3_add(_occ3_scale(e.y,cos(s)),_occ3_scale(e.x,-sin(s))) : e.axis
_occ_blend_speed(e,q)=e.round ? q[1] : 1.0
# section coordinates of a point, and its parameter
function _occ_blend_coords(e,p)
    d=_occ3_sub(p,e.origin);h=_dot3(d,e.axis)
    e.round || return (_dot3(d,e.x),_dot3(d,e.y)),h
    a,b=_dot3(d,e.x),_dot3(d,e.y);mid=(e.range[1]+e.range[2])/2
    s=atan(b,a)
    return (hypot(a,b),h),s+_OCC_TWO_PI*round((mid-s)/_OCC_TWO_PI)
end

# The outward normal of the face `f` at the parameter t of its edge `e`.
function _occ_blend_normal(kernel,B,f,e,t,caller)
    g=kernel.shapes[f].geometry.geometry;turn=B.faces[f] ? -1.0 : 1.0
    get(g,:occ,nothing)===:plane && return _occ3_scale(_occ_dir(g.axis),turn)
    entry=hasproperty(g,:pcurves) ? get(g.pcurves,_model_occ_shape_tag(kernel,e,caller),nothing) : nothing
    entry===nothing && return nothing
    u,v=_occ_pcurve_d0(entry.fwd===nothing ? entry.rev : entry.fwd,t)
    _,du,dv=_occ_surface_d1(g,Float64(u),Float64(v))
    n=_occ_cross(du,dv);l=_occ_modulus(n)
    return l>1e-12*_occ_modulus(du)*_occ_modulus(dv) ? _occ3_scale(n,turn/l) : nothing
end

# The unit direction in which the edge `e` leaves its vertex v, and its parameter there.
function _occ_blend_leave(kernel,e,v)
    g=kernel.shapes[e].geometry.geometry;first_end=kernel.shapes[e].children[1]==v
    t=first_end ? g.t0 : g.t1
    d=if g.occ===:line
        g.dir
    elseif g.occ===:circle
        _occ3_add(_occ3_scale(g.X,-sin(t)),_occ3_scale(_occ_circle_y(g),cos(t)))
    elseif haskey(g,:curve)
        _model_occ_curve_d2(g.curve,t)[2]
    else
        return nothing,t
    end
    l=_occ_modulus(d);l>0 || return nothing,t
    return _occ3_scale(d,(first_end ? 1.0 : -1.0)/l),t
end

# The edges at the vertex v where the solid is not smooth. (Seams and poles do not count.)
function _occ_blend_sharp(kernel,B,v,caller)
    return filter(B.at[v]) do e
        fs=B.around[e]
        length(fs)==2 && fs[1]!=fs[2] || return false
        get(kernel.shapes[e].geometry.geometry,:occ,nothing)===:degenerate && return false
        _,t=_occ_blend_leave(kernel,e,v)
        a=_occ_blend_normal(kernel,B,fs[1],e,t,caller)
        b=_occ_blend_normal(kernel,B,fs[2],e,t,caller)
        return a===nothing || b===nothing || _dot3(a,b)<0 || _occ_modulus(_occ_cross(a,b))>1e-6
    end
end

# The blended edge `id` between the faces f1 and f2.
function _occ_blend_edge(kernel,B,id,f1,f2,caller)
    g=kernel.shapes[id].geometry.geometry;tag=_model_occ_shape_tag(kernel,id,caller)
    a,b=kernel.shapes[id].children[1],kernel.shapes[id].children[end]
    occ=get(g,:occ,nothing)
    occ in (:line,:circle) || throw(_OCCBlendRefusal(
        "$caller: Curve[$tag] is neither straight nor an arc of a circle"))
    if occ===:line
        p=kernel.shapes[a].geometry.point;d=_occ3_sub(kernel.shapes[b].geometry.point,p)
        l=_occ_modulus(d);axis=_occ3_scale(d,1/l)
        k=argmin(abs.(axis));x=_occ_crossed(axis,ntuple(i->Float64(i==k),3))
        frame=(origin=p,axis=axis,x=x,y=_occ_cross(axis,x),rim=(0.0,0.0),range=(0.0,l))
    else
        x,y=_occ_dir(g.X),_occ_dir(_occ_circle_y(g))
        full=abs(g.t1-g.t0-_OCC_TWO_PI)<1e-9
        frame=(origin=g.center,axis=_occ_crossed(x,y),x=x,y=y,rim=(g.r,0.0),
               range=(g.t0,full ? g.t0+_OCC_TWO_PI : g.t1))
    end
    round=occ===:circle;at=frame.range[1]
    probe=(;frame...,round)
    across=round ? (_occ_blend_radial(probe,at),frame.axis) : (frame.x,frame.y)
    along=_occ_blend_along(probe,at);R=max(frame.rim[1],1e-300)
    sides=map((f1,f2)) do f
        s=kernel.shapes[f].geometry.geometry;kind=get(s,:occ,nothing)
        n=_occ_blend_normal(kernel,B,f,id,g.t0,caller)
        surface=_model_occ_shape_tag(kernel,f,caller)
        n===nothing && throw(ArgumentError(
            "$caller: Surface[$surface] has no normal at Curve[$tag]; such edges are not blended"))
        out=(_dot3(n,across[1]),_dot3(n,across[2]))
        # the face lies to the left of its wire, seen against its own normal
        walk=_occ3_scale(along,(B.faces[f] ? -1.0 : 1.0)*(B.sense[(f,id)] ? -1.0 : 1.0))
        into=_occ_cross(n,walk);d=(_dot3(into,across[1]),_dot3(into,across[2]))
        center,rad=(0.0,0.0),0.0
        c=kind===:plane ? nothing : _occ3_sub(s.center,frame.origin)
        beside=c===nothing ? 0.0 : _occ_modulus(_occ_cross(c,frame.axis))
        parallel=kind===:plane || _occ_modulus(_occ_cross(_occ_dir(s.axis),frame.axis))<1e-9
        constant=if !round
            kind===:cylinder && parallel &&
                (center=(_dot3(c,frame.x),_dot3(c,frame.y));rad=s.radius;true) || kind===:plane
        elseif kind===:sphere
            center=(0.0,_dot3(c,frame.axis));rad=s.radius;beside<1e-7*R
        elseif kind===:torus
            center=(s.r1,_dot3(c,frame.axis));rad=s.r2;parallel && beside<1e-7*R
        else
            kind===:plane || kind in (:cylinder,:cone) && parallel && beside<1e-7*R
        end
        constant && abs(_dot3(n,along))<1e-7 || throw(_OCCBlendRefusal(
            "$caller: the section of Surface[$surface] changes along Curve[$tag]"))
        rad==0.0 ? (kind=:line,P=frame.rim,d=d,out=out) :
            (kind=:circ,P=frame.rim,d=d,out=out,O=center,rad=rad)
    end
    s1,s2=_fillet_dot2(sides[1].d,sides[2].out),_fillet_dot2(sides[2].d,sides[1].out)
    abs(s1)>1e-6 && s1*s2>0 || throw(ArgumentError(
        "$caller: the faces of Curve[$tag] go on in one another; there is no edge to blend"))
    return _OCCBlendEdge(id,tag,round,frame.origin,frame.axis,frame.x,frame.y,frame.rim,
        frame.range,(a,b),(f1,f2),sides,s1<0)
end

# The place on a side at the distance d from the edge, as `BlendFunc_Chamfer` measures it.
function _occ_blend_step(e,side,d,caller)
    side.kind===:line && return _fillet_add2(side.P,_fillet_sc2(side.d,d))
    d<2side.rad || throw(ArgumentError("$caller: the distance $d does not fit a face of Curve[$(e.tag)]"))
    r=_fillet_sub2(side.P,side.O);a=2asin(d/2side.rad)
    a*=sign(_fillet_dot2(_fillet_perp(r),side.d))
    c,s=cos(a),sin(a)
    return _fillet_add2(side.O,(c*r[1]-s*r[2],s*r[1]+c*r[2]))
end

# The section of an edge's sliver: the feet of the blend on the two sides, and the centre
# of the arc between them (nothing for a chamfer).
function _occ_blend_section(e,amount,caller)
    _occ_blend_varies(amount) && return _occ_blend_section(e,(max(amount[1],amount[2]),),caller)
    size=max(e.rim[1],amount...)
    feet,center=if length(amount)==2
        (_occ_blend_step(e,e.sides[1],amount[1],caller),
         _occ_blend_step(e,e.sides[2],amount[2],caller)),nothing
    else
        turned=map(s->merge(s,(nin=_fillet_sc2(s.out,e.convex ? -1.0 : 1.0),)),e.sides)
        C,A,B,_,_=_occ_fillet_meridian(turned...,e.rim[1],amount[1],e.tag,caller)
        (A,B),C
    end
    e.round && minimum(first,feet)<=1e-7size && throw(ArgumentError(
        "$caller: the blend of Curve[$(e.tag)] reaches the axis of the edge"))
    return (;feet,center,radius=center===nothing ? 0.0 : amount[1])
end

# Points of the section that show how far it reaches.
function _occ_blend_outline(e,sec)
    q=[e.rim,sec.feet...]
    sec.center===nothing || push!(q,_fillet_add2(sec.center,_fillet_sc2(
        _occ_blend_unit(_fillet_sub2(_fillet_sc2(_fillet_add2(sec.feet...),0.5),sec.center)),sec.radius)))
    return q
end
_occ_blend_unit(v)=_fillet_sc2(v,1/_fillet_norm2(v))

# Refuse a blend that runs over another edge of its two faces. `parts` holds the blends
# of the solid; those that meet `e` at a vertex are treated there. `share(s)` is the part of
# its width that the blend has at the parameter s.
function _occ_blend_check(kernel,B,e,sec,parts,caller;share=s->1.0)
    lo,hi=e.range;gap=1e-7*(hi-lo)
    notch=e.convex ? -1.0 : 1.0
    sides=map(s->merge(s,(nin=_fillet_sc2(s.out,notch),)),e.sides)
    beside(id)=!isdisjoint(kernel.shapes[id].children,e.ends)
    for k in 1:2
        f,p,other=e.faces[k],sides[k],sides[3-k]
        reach,_=_occ_fillet_strip_coords(p,e.rim,other.nin,sec.feet[k]);tol=1e-7*reach
        function covered(x)
            q,s=_occ_blend_coords(e,x)
            a,h=_occ_fillet_strip_coords(p,e.rim,other.nin,q)
            return tol<a<reach*share(s)+tol && abs(h)<=1e-6*max(reach,abs(a)) &&
                (_occ_blend_closed(e) || lo+gap<s<hi-gap)
        end
        for w in kernel.shapes[f].children,(u,_) in kernel.shapes[w].geometry.uses
            g=kernel.shapes[u].geometry.geometry
            (u==e.id || count(==(f),B.around[u])>1) && continue
            xs=if get(g,:occ,nothing)===:degenerate || beside(u)
                [kernel.shapes[v].geometry.point for v in kernel.shapes[u].children if !(v in e.ends)]
            else
                [_occ_fillet_edge_point(g,g.t0+(g.t1-g.t0)*i/16) for i in 0:16]
            end
            any(covered,xs) && throw(ArgumentError(
                "$caller: the blend of Curve[$(e.tag)] runs over Curve[$(_model_occ_shape_tag(kernel,u,caller))]"))
        end
        for (h,hsec) in parts
            (h.id==e.id || !(f in h.faces) || beside(h.id)) && continue
            j=findfirst(==(f),h.faces);a,b=h.range
            any(i->covered(_occ_blend_place(h,hsec.feet[j],a+(b-a)*i/16)),0:16) && throw(ArgumentError(
                "$caller: the blends of Curve[$(e.tag)] and Curve[$(h.tag)] run over each other"))
        end
    end
    return nothing
end

# The edges to blend with what `wanted` asks for (edge => its faces and distances), and
# those that go on smoothly from them, as `ChFi3d_Builder` gathers a contour.
function _occ_blend_edges(kernel,B,wanted,caller)
    parts=Tuple{_OCCBlendEdge,Any}[];done=Set{UInt64}()
    queue=collect(wanted)
    while !isempty(queue)
        id,(f1,f2),amount=popfirst!(queue)
        id in done && continue
        push!(done,id)
        e=_occ_blend_edge(kernel,B,id,f1,f2,caller)
        push!(parts,(e,amount))
        for v in (_occ_blend_closed(e) ? () : e.ends)
            next=_occ_blend_next(kernel,B,id,v,caller)
            (next===nothing || next in done) && continue
            # its faces in the order of those of `e` they go on from
            _,t=_occ_blend_leave(kernel,id,v);_,u=_occ_blend_leave(kernel,next,v)
            n=_occ_blend_normal(kernel,B,f1,id,t,caller)
            g1,g2=B.around[next]
            m=_occ_blend_normal(kernel,B,g1,next,u,caller)
            same=n!==nothing && m!==nothing && _dot3(n,m)>1-1e-9
            # beyond the end of an edge with two radii the last one stays
            amount_next=_occ_blend_varies(amount) ? (amount[v==e.ends[1] ? 1 : 2],) : amount
            given=findfirst(x->x[1]==next,wanted)
            if given!==nothing
                asked=wanted[given][3];there=kernel.shapes[next].children[1]==v ? 1 : 2
                length(amount)!=2 && (_occ_blend_varies(asked) ? asked[there] : asked[1])!=amount_next[1] &&
                    throw(ArgumentError("$caller: Curve[$(e.tag)] goes on in Curve[$(_model_occ_shape_tag(kernel,next,caller))], " *
                        "and their radii differ where they meet"))
                _occ_blend_varies(asked) && (amount_next=asked)
            end
            pushfirst!(queue,(next,same ? (g1,g2) : (g2,g1),amount_next))
        end
    end
    return parts
end

# The same edges with one radius where two of them go on in one another: that of the later
# one, as OpenCASCADE sets the radii of a contour vertex by vertex.
function _occ_blend_joint_radii(kernel,B,wanted,caller)
    any(x->length(x[3])==2,wanted) && return wanted                  # chamfers
    at(k,v)=(ends=kernel.shapes[wanted[k][1]].children;ends[1]==ends[end] ? 0 : v==ends[1] ? 1 : 2)
    radii=[_occ_blend_varies(a) ? [a[1],a[2]] : [a[1],a[1]] for (_,_,a) in wanted]
    for k in eachindex(wanted), v in unique(kernel.shapes[wanted[k][1]].children)
        at(k,v)==0 && continue
        next=_occ_blend_next(kernel,B,wanted[k][1],v,caller)
        j=next===nothing ? nothing : findfirst(x->x[1]==next,wanted)
        j===nothing || j<k || at(j,v)==0 || (radii[k][at(k,v)]=radii[j][at(j,v)])
    end
    # (a radius that a later edge has taken from one after it is passed on)
    for k in reverse(eachindex(wanted)), v in unique(kernel.shapes[wanted[k][1]].children)
        at(k,v)==0 && continue
        next=_occ_blend_next(kernel,B,wanted[k][1],v,caller)
        j=next===nothing ? nothing : findfirst(x->x[1]==next,wanted)
        j===nothing || j>k || at(j,v)==0 || (radii[j][at(j,v)]=radii[k][at(k,v)])
    end
    return eltype(wanted)[(id,faces,a==b ? (a,) : (a,b,0.0)) for ((id,faces,_),(a,b)) in zip(wanted,radii)]
end

# The edge that goes on from `id` at its vertex v: the only other sharp edge there, in
# the same direction.
function _occ_blend_next(kernel,B,id,v,caller)
    others=filter(!=(id),_occ_blend_sharp(kernel,B,v,caller))
    length(others)==1 || return nothing
    a,_=_occ_blend_leave(kernel,id,v);b,_=_occ_blend_leave(kernel,others[1],v)
    return a!==nothing && b!==nothing && _dot3(a,b)< -1+1e-9 ? others[1] : nothing
end

# The parameter where the section point q of `e` crosses the plane through P with the
# normal n, from the parameter s on.
function _occ_blend_cross(e,q,s,P,n)
    for _ in 1:30
        f=_dot3(_occ3_sub(_occ_blend_place(e,q,s),P),n)
        slope=_occ_blend_speed(e,q)*_dot3(_occ_blend_along(e,s),n)
        abs(slope)<1e-9 && break
        s-=f/slope
        abs(f)<=1e-15*abs(slope)*max(1.0,abs(s)) && break
    end
    return s
end

# Where the sliver of the part `i` ends at its vertex `k` (1 or 2): the parameter, and the
# plane that cuts it there (a point and a normal that points away from the edge) or
# nothing where the section plane does.
function _occ_blend_end(kernel,B,parts,secs,i,k,caller)
    e,_=parts[i];v=e.ends[k];s=e.range[k]
    V=kernel.shapes[v].geometry.point
    w=_occ3_scale(_occ_blend_along(e,s),k==1 ? -1.0 : 1.0)
    refuse(why)=throw(ArgumentError("$caller: the blend of Curve[$(e.tag)] $why"))
    sharp=_occ_blend_sharp(kernel,B,v,caller)
    others=filter(!=(e.id),sharp)
    blended=Int[j for (j,(h,_)) in enumerate(parts) if h.id in others]
    next=_occ_blend_next(kernel,B,e.id,v,caller)
    next!==nothing && length(blended)==1 && return (s,nothing)
    faces=unique(f for u in sharp for f in B.around[u])
    length(others)==2 && length(faces)==3 || refuse(
        "ends at Point[$(_model_occ_shape_tag(kernel,v,caller))], where $(length(sharp)) edges meet; only corners of three are blended")
    C=only(f for f in faces if !(f in e.faces))
    for j in blended
        parts[j][1].convex==e.convex || refuse(
            "meets that of Curve[$(parts[j][1].tag)], and one of the two edges is concave")
    end
    size=maximum(q->_fillet_norm2(_fillet_sub2(q,e.rim)),_occ_blend_outline(e,secs[i]))
    # cut by the plane through V with the normal n
    function cut(n)
        a=_dot3(n,w);a<0 && (n=_occ3_scale(n,-1.0);a=-a)
        a>1-1e-12 && return (s,nothing)
        a>1e-3 || refuse("ends along a face")
        far=maximum(q->(_occ_blend_cross(e,q,s,V,n)-s)*(k==1 ? -1 : 1),_occ_blend_outline(e,secs[i]))
        step=max(far,0.0)+size/(e.round ? e.rim[1] : 1.0)/4
        return (s+(k==1 ? -step : step),(V,n))
    end
    if length(blended)==1
        h,_=parts[blended[1]];third=only(u for u in others if u!=h.id)
        g1,g2=B.around[third]
        _,t=_occ_blend_leave(kernel,third,v)
        corner=_occ_blend_turn(kernel,B,third,v,caller)
        corner===nothing && refuse("meets that of Curve[$(h.tag)] in a corner that is not blended")
        if corner!=e.convex
            # the two slivers meet in the plane through the crossings of their feet
            n=_occ_blend_miter(kernel,e,secs[i],h,secs[blended[1]],V,C)
            n===nothing && refuse("meets that of Curve[$(h.tag)] in a curve that is not plane")
            return cut(n)
        end
    end
    g=kernel.shapes[C].geometry.geometry
    get(g,:occ,nothing)===:plane && return cut(_occ_dir(g.axis))
    # a curved face: a sliver to cut off may run out of the solid through it
    _,t=_occ_blend_leave(kernel,others[1],v)
    n=C in B.around[others[1]] ? _occ_blend_normal(kernel,B,C,others[1],t,caller) : nothing
    a=n===nothing ? 0.0 : _dot3(n,w)
    e.convex && a>0.1 || refuse("ends on a curved face")
    step=1.5size*(1+sqrt(max(0.0,1-a*a))/a)/(e.round ? e.rim[1] : 1.0)
    return (s+(k==1 ? -step : step),:open)
end

# Is the edge `id` convex at its vertex v? Nothing where its faces go on in one another.
function _occ_blend_turn(kernel,B,id,v,caller)
    d,t=_occ_blend_leave(kernel,id,v);d===nothing && return nothing
    f,h=B.around[id]
    a=_occ_blend_normal(kernel,B,f,id,t,caller);b=_occ_blend_normal(kernel,B,h,id,t,caller)
    (a===nothing || b===nothing) && return nothing
    along=kernel.shapes[id].children[1]==v ? d : _occ3_scale(d,-1.0)
    walk=_occ3_scale(along,(B.faces[f] ? -1.0 : 1.0)*(B.sense[(f,id)] ? -1.0 : 1.0))
    s=_dot3(_occ_cross(a,walk),b)
    return abs(s)<=1e-6 ? nothing : s<0
end

# The normal of the plane in which the slivers of two straight edges meet at V, around a
# corner that turns the other way. `C` is the face of `h` that `e` does not have.
function _occ_blend_miter(kernel,e,sec,h,hsec,V,C)
    e.round || h.round ? (return nothing) : nothing
    i=findfirst(in(h.faces),e.faces);j=findfirst(==(e.faces[i]),h.faces)
    all(f->get(kernel.shapes[f].geometry.geometry,:occ,nothing)===:plane,(e.faces...,h.faces...)) ||
        return nothing
    foot(x,xs,k)=_occ_blend_place(x,xs.feet[k],0.0)
    n(f)=_occ_dir(kernel.shapes[f].geometry.geometry.axis)
    # the feet of `e` where they cross the foot of `h` and the third edge
    side=_occ_cross(h.axis,n(e.faces[i]))
    on(x,k,P,m)=(p=foot(x[1],x[2],k);_occ3_add(p,_occ3_scale(x[1].axis,
        _dot3(_occ3_sub(P,p),m)/_dot3(x[1].axis,m))))
    M=on((e,sec),i,foot(h,hsec,j),side)
    N=on((e,sec),3-i,V,n(C));N2=on((h,hsec),3-j,V,n(e.faces[3-i]))
    size=max(_occ_modulus(_occ3_sub(M,V)),_occ_modulus(_occ3_sub(N,V)))
    _occ_modulus(_occ3_sub(N,N2))<=1e-7size || return nothing
    if sec.center!==nothing
        # equal cylinders cross in a plane where the two edges are alike
        abs(_fillet_dot2(e.sides[1].out,e.sides[2].out)-
            _fillet_dot2(h.sides[1].out,h.sides[2].out))<1e-9 || return nothing
    end
    return _occ_crossed(_occ3_sub(M,V),_occ3_sub(N,V))
end

# The sliver of `e` between the parameters lo and hi as a solid. Returns its tag.
function _occ_blend_sliver!(m,e,sec,lo,hi,caller)
    point(q)=_model_occ_add_point!(m,_occ_blend_place(e,q,lo)...)
    p=point(e.rim);feet=map(point,sec.feet)
    line(a,b)=_model_occ_add_line!(m,a,b)
    side(k)=e.sides[k].kind===:line ? line(p,feet[k]) :
        _model_occ_add_circle_arc!(m,p,point(e.sides[k].O),feet[k])
    first_side,last_side=side(1),side(2)
    blend=sec.center===nothing ? line(feet...) :
        _model_occ_add_circle_arc!(m,feet[1],point(sec.center),feet[2])
    wire=_model_occ_add_wire!(m,[first_side,blend,last_side];check_closed=true)
    face=_model_occ_add_plane_surface!(m,[wire])
    made=e.round ? _model_occ_revolve(m,[(2,face)],e.origin...,e.axis...,hi-lo) :
        _model_occ_extrude(m,[(2,face)],_occ3_scale(e.axis,hi-lo)...)
    return only(t for (d,t) in made if d==3)
end

# A block of the given size on the far side of the plane through P with the normal n.
function _occ_blend_block!(m,P,n,size)
    k=argmin(abs.(n));x=_occ_crossed(n,ntuple(i->Float64(i==k),3));y=_occ_cross(n,x)
    at(a,b)=_model_occ_add_point!(m,_occ3_add(P,_occ3_add(_occ3_scale(x,a*size),_occ3_scale(y,b*size)))...)
    c=[at(-1.0,-1.0),at(1.0,-1.0),at(1.0,1.0),at(-1.0,1.0)]
    wire=_model_occ_add_wire!(m,[_model_occ_add_line!(m,c[i],c[mod1(i+1,4)]) for i in 1:4];check_closed=true)
    face=_model_occ_add_plane_surface!(m,[wire])
    return only(t for (d,t) in _model_occ_extrude(m,[(2,face)],_occ3_scale(n,size)...) if d==3)
end

# The law of the radius of an edge with two radii (`_occ_blend_law`).
function _occ_blend_ramp_law(kernel,B,e,amount,caller)
    !e.round && all(s->s.kind===:line,e.sides) || throw(ArgumentError(
        "$caller: two radii are taken for straight edges between planes, not for Curve[$(e.tag)]"))
    free=map(v->_occ_blend_next(kernel,B,e.id,v,caller)===nothing,e.ends)
    return _occ_blend_law(amount,free...)
end

# What three blends leave at their corner V: OpenCASCADE closes it with the triangle
# through the crossings of the feet, or with the ball that touches the three faces.
function _occ_blend_corner!(m,kernel,B,parts,secs,js,V,caller)
    es=[parts[j][1] for j in js];refuse(why)=throw(ArgumentError(
        "$caller: the corner of Curve[$(es[1].tag)], Curve[$(es[2].tag)] and Curve[$(es[3].tag)] $why"))
    any(e->e.round,es) && refuse("has a curved edge")
    faces=unique(f for e in es for f in e.faces)
    length(faces)==3 && all(f->get(kernel.shapes[f].geometry.geometry,:occ,nothing)===:plane,faces) ||
        refuse("has a curved face")
    away(e)=e.range[1]==_occ_blend_coords(e,V)[2] || abs(_occ_blend_coords(e,V)[2])<e.range[2]/2 ?
        e.axis : _occ3_scale(e.axis,-1.0)
    if secs[js[1]].center!==nothing
        r=secs[js[1]].radius;d=map(away,es)
        all(j->secs[j].radius==r,js) &&
            all(i->abs(_dot3(d[i],d[mod1(i+1,3)]))<1e-9,1:3) ||
            refuse("needs one radius and edges at right angles")
        corner(a,b,c)=_model_occ_add_point!(m,_occ3_add(V,_occ3_add(_occ3_scale(d[1],a*r),
            _occ3_add(_occ3_scale(d[2],b*r),_occ3_scale(d[3],c*r))))...)
        c=[corner(0,0,0),corner(1,0,0),corner(1,1,0),corner(0,1,0)]
        wire=_model_occ_add_wire!(m,[_model_occ_add_line!(m,c[i],c[mod1(i+1,4)]) for i in 1:4];check_closed=true)
        block=only(t for (k,t) in _model_occ_extrude(m,[(2,_model_occ_add_plane_surface!(m,[wire]))],
            _occ3_scale(d[3],r)...) if k==3)
        center=_occ3_add(V,_occ3_scale(_occ3_add(d[1],_occ3_add(d[2],d[3])),r))
        ball=_model_occ_add_sphere!(m,center...,r)
        out,_=_model_occ_boolean(m,:difference,[(3,block)],[(3,ball)],-1,true,true,caller;join=false)
        length(out)==1 || refuse("cannot be closed with a ball")
        return last(only(out))
    end
    # the crossing of the feet on each face, and the last of them along each edge
    foot(j,f)=(e=parts[j][1];(_occ_blend_place(e,secs[j].feet[findfirst(==(f),e.faces)],0.0),e.axis))
    crossing=Dict(f=>begin
        a,b=[foot(j,f) for j in js if f in parts[j][1].faces]
        side=_occ_cross(b[2],_occ_dir(kernel.shapes[f].geometry.geometry.axis))
        _occ3_add(a[1],_occ3_scale(a[2],_dot3(_occ3_sub(b[1],a[1]),side)/_dot3(a[2],side)))
    end for f in faces)
    add(p)=_model_occ_add_point!(m,p...)
    tip=add(V);on_face=Dict(f=>add(p) for (f,p) in crossing);lines=Dict{NTuple{2,Int},Int}()
    on_edge=map(es) do e
        d=away(e);l=maximum(f->_dot3(_occ3_sub(crossing[f],V),d),e.faces)
        add(_occ3_add(V,_occ3_scale(d,l)))
    end
    function face(ps...)
        curves=[(q=ps[mod1(i+1,length(ps))];get!(()->_model_occ_add_line!(m,p,q),lines,minmax(p,q)))
                for (i,p) in enumerate(ps)]
        return _model_occ_add_plane_surface!(m,[_model_occ_add_wire!(m,curves;check_closed=true)])
    end
    hull=Int[]
    for f in faces
        a,b=[on_edge[i] for i in 1:3 if f in es[i].faces]
        push!(hull,face(tip,a,on_face[f],b))
    end
    for i in 1:3
        push!(hull,face(on_edge[i],(on_face[f] for f in es[i].faces)...))
    end
    push!(hull,face((on_face[f] for f in faces)...))
    return _model_occ_add_volume!(m,[_model_occ_add_surface_loop!(m,hull)])
end

# The slivers of the blends of the volume `vid` (tag vt) as volumes: those to cut off and
# those to add.
function _occ_blend_slivers!(m::GeoModel,kernel,vid,vt,wanted,caller)
    B=_occ_blend_body(kernel,vid)
    parts=_occ_blend_edges(kernel,B,_occ_blend_joint_radii(kernel,B,wanted,caller),caller)
    secs=[_occ_blend_section(e,amount,caller) for (e,amount) in parts]
    laws=[_occ_blend_varies(amount) ? _occ_blend_ramp_law(kernel,B,e,amount,caller) : nothing for (e,amount) in parts]
    for i in eachindex(parts), j in 1:i-1
        (laws[i]===nothing && laws[j]===nothing) && continue
        e,h=parts[i][1],parts[j][1]
        for v in intersect(e.ends,h.ends)
            _occ_blend_next(kernel,B,e.id,v,caller)==h.id || throw(ArgumentError("$caller: the blends of Curve[$(e.tag)] " *
                "and Curve[$(h.tag)] meet in a corner, where both need one constant radius"))
        end
    end
    for (i,(e,_)) in enumerate(parts)
        _occ_blend_check(kernel,B,e,secs[i],[(parts[j][1],secs[j]) for j in eachindex(parts)],caller;
            share=laws[i]===nothing ? s->1.0 : s->_occ_blend_radius(laws[i],s/e.range[2])/secs[i].radius)
    end
    stops=[_occ_blend_closed(e) ? nothing :
        ntuple(k->_occ_blend_end(kernel,B,parts,secs,i,k,caller),2) for (i,(e,_)) in enumerate(parts)]
    slivers=(Int[],Int[])
    for (i,(e,_)) in enumerate(parts)
        lo,hi=stops[i]===nothing ? e.range : (stops[i][1][1],stops[i][2][1])
        t=laws[i]===nothing ? _occ_blend_sliver!(m,e,secs[i],lo,hi,caller) : _occ_blend_ramp!(m,e,laws[i],lo,hi,caller)
        if stops[i]!==nothing
            reach=2maximum(q->_fillet_norm2(_fillet_sub2(q,e.rim)),_occ_blend_outline(e,secs[i]))+
                (e.round ? e.rim[1] : 1.0)*max(e.range[1]-lo,hi-e.range[2],0.0)
            blocks=[_occ_blend_block!(m,p[2]...,2reach) for p in stops[i] if p[2] isa Tuple]
            isempty(blocks) || (t=_occ_blend_one(_model_occ_boolean(m,:difference,[(3,t)],
                [(3,b) for b in blocks],-1,true,true,caller;join=false),e.tag,caller))
            # a sliver that runs out of the solid may not meet another part of it
            any(p->p[2]===:open,stops[i]) && _occ_blend_one(_model_occ_boolean(m,:intersection,
                [(3,t)],[(3,vt)],-1,false,false,caller;join=false),e.tag,caller)
        end
        push!(slivers[e.convex ? 1 : 2],t)
    end
    for v in unique(v for (e,_) in parts for v in e.ends)
        js=findall(p->v in p[1].ends && !_occ_blend_closed(p[1]),parts)
        length(js)==3 || continue
        any(j->laws[j]!==nothing,js) && throw(ArgumentError(
            "$caller: the corner of Curve[$(parts[js[1]][1].tag)], where three blends meet, needs one constant radius"))
        push!(slivers[parts[js[1]][1].convex ? 1 : 2],
              _occ_blend_corner!(m,kernel,B,parts,secs,js,kernel.shapes[v].geometry.point,caller))
    end
    return slivers
end

# Blend the volume `vid` (tag vt) with tools. `wanted` lists the edges with their two
# faces and the distances on them, or a radius.
function _occ_blend_with_tools!(m::GeoModel,kernel,vid,vt,wanted,caller)
    before=Set(values(kernel.bindings));old=_model_occ_closure(kernel,UInt64[vid])
    edge=_model_occ_shape_tag(kernel,wanted[1][1],caller);now=vt
    for (op,tools) in zip((:difference,:union),_occ_blend_slivers!(m,kernel,vid,vt,wanted,caller))
        isempty(tools) && continue
        now=_occ_blend_one(_model_occ_boolean(m,op,[(3,now)],[(3,t) for t in tools],-1,false,true,
            caller;join=:added),edge,caller)
    end
    return _occ_blend_replace!(m,kernel,vid,vt,now,before,old)
end

# The volume `vid` (tag vt) becomes what the volume `now` is. What was made on the way, and
# what the blend replaced, loses its tags: `before` holds the shapes that had one, `old` those
# of the volume.
function _occ_blend_replace!(m::GeoModel,kernel,vid,vt,now,before,old)
    result=kernel.bindings[(3,now)]
    kernel.shapes[vid]=_ModelOCCShape(3,(kind=:solid,),copy(kernel.shapes[result].children))
    kept=Set(_model_occ_closure(kernel,UInt64[vid]))
    made=setdiff(Set(values(kernel.bindings)),before)
    for id in setdiff(made,kept)
        haskey(kernel.shapes,id) && kernel.shapes[id].dimension==3 &&
            (kernel.shapes[id]=_ModelOCCShape(3,(kind=:solid,),UInt64[]))
    end
    _occ_unbind_orphans!(kernel,setdiff(union(made,old),kept))
    _occ_invalidate_volume_tables!(m,vt)
    kernel.changed=true
    return nothing
end
function _occ_blend_one((out,_),edge,caller)
    length(out)==1 || throw(ArgumentError(
        "$caller: the blend of Curve[$edge] does not fit the solid"))
    return last(only(out))
end

# What to blend on a volume: its edges, each with its two faces and the distances on
# them, or a radius.
struct _OCCBlendWanted
    vid::UInt64
    vt::Int
    edges::Vector{Tuple{UInt64,NTuple{2,UInt64},Tuple{Float64,Vararg{Float64}}}}
end
function _occ_blend_wanted(kernel,vid,vt,curve_tags,surface_tags,amounts,caller)
    B=_occ_blend_body(kernel,vid);W=_OCCBlendWanted(vid,vt,[])
    for (ct,st,amount) in zip(curve_tags,surface_tags,amounts)
        tag=abs(_model_occ_requested_tag(ct,caller));id=kernel.bindings[(1,tag)]
        fs=B.around[id]
        # the pole of a sphere is no edge to blend, as a seam is none
        get(kernel.shapes[id].geometry.geometry,:occ,nothing)===:degenerate && continue
        length(fs)==2 || throw(ArgumentError(
            "$caller: Curve[$tag] is not an edge shared by two faces of Volume[$vt]"))
        fs[1]==fs[2] && continue                       # a seam
        f1,f2=fs
        if st!=0
            f=get(kernel.bindings,(2,abs(Int(st))),nothing)
            f===nothing || !(f in fs) ? throw(ArgumentError(
                "$caller: Surface[$(abs(Int(st)))] is not a face of Curve[$tag]")) :
                f==f2 && ((f1,f2)=(f2,f1))
        end
        all(>(0),_occ_blend_varies(amount) ? amount[1:2] : amount) ||
            throw(ArgumentError("$caller: the distances must be positive"))
        push!(W.edges,(id,(f1,f2),amount))
    end
    isempty(W.edges) && throw(ArgumentError("$caller: no valid edges to blend"))
    return W
end
