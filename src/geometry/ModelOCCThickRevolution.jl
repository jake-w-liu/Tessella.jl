# A full turn of a meridian offsets in its axial plane. A line sweeps a
# plane, cone or cylinder and a circle sweeps a sphere or torus. Arcs about
# corners in the meridian give the round joins on the solid. Working in this
# plane also handles reentrant corners and the inner wall of a tube.

_occ_mer_start(g)=_occ_2df_eval(g,g.t0)
_occ_mer_stop(g)=_occ_2df_eval(g,g.t1)
_occ_mer_reverse(g)=_occ_off_directed(g,true)
function _occ_mer_line(a,b)
    d=_arc_sub(b,a)
    return (occ=:line,origin=a,dir=_occ_dir(d),t0=0.0,t1=_occ_modulus(d))
end

# A circular arc in the axial plane. The third point selects the side of
# the circle, even at a pole where the endpoints span a diameter.
function _occ_mer_arc(a,b,center,through,normal)
    x=_occ_dir(_arc_sub(a,center));y=_occ_cross(normal,x)
    angle(p)=mod(atan(_dot3(_arc_sub(p,center),y),_dot3(_arc_sub(p,center),x)),_OCC_TWO_PI)
    span=angle(b)
    if angle(through)>span
        normal=.-normal;y=.-y;span=_OCC_TWO_PI-span
    end
    return (occ=:circle,center=center,n=normal,X=x,Y=y,r=_occ_modulus(_arc_sub(a,center)),t0=0.0,t1=span)
end

# Each full parallel is one point of the section. A disk ends on the
# axis, a face between two parallels gives one directed line or arc.
function _occ_meridian(kernel,faces,frame,caller)
    p,n,x=frame;normal=_occ_cross(x,n)
    geom(id)=kernel.shapes[id].geometry.geometry
    project(q)=begin
        r,h,_=_model_occ_revol_rh(q,p,n)
        _occ3_add(_occ3_add(p,_occ3_scale(n,h)),_occ3_scale(x,r))
    end
    fail()=throw(ArgumentError("$caller: curved faces must form a full solid of revolution about one axis"))
    pieces=NamedTuple[]
    for (tag,fid) in faces
        g=geom(fid)
        g.occ in (:plane,:cylinder,:cone,:sphere,:torus) || fail()
        _occ_modulus(_occ_cross(g.axis,n))<1e-9 || fail()
        g.occ===:plane || first(_model_occ_revol_rh(g.center,p,n))<=_OCC_CONFUSION || fail()
        edges=UInt64[e for w in kernel.shapes[fid].children for (e,_) in kernel.shapes[w].geometry.uses]
        seams=unique(e for e in edges if count(==(e),edges)==2)
        rims=filter(e->!(e in seams),edges)
        ends=map(rims) do e
            c=geom(e)
            if c.occ===:degenerate
                return project(kernel.shapes[first(kernel.shapes[e].children)].geometry.point)
            end
            c.occ===:circle && abs(c.t1-c.t0-_OCC_TWO_PI)<1e-9 &&
                _occ_modulus(_occ_cross(c.n,n))<1e-9 &&
                first(_model_occ_revol_rh(c.center,p,n))<=_OCC_CONFUSION || fail()
            return project(_occ_circle_point(c,c.t0))
        end
        if g.occ===:plane && length(ends)==1
            push!(ends,_occ3_add(p,_occ3_scale(n,_dot3(_arc_sub(ends[1],p),n))))
        end
        length(ends)==2 && !_model_occ_vertices_coincide(ends...) || fail()
        a,b=ends
        curve=if g.occ in (:sphere,:torus)
            length(seams)==1 && geom(only(seams)).occ===:circle || fail()
            seam=geom(only(seams))
            mid=project(_occ_circle_point(seam,(seam.t0+seam.t1)/2))
            center=g.occ===:sphere ? g.center : _occ3_add(g.center,_occ3_scale(x,g.r1))
            _occ_mer_arc(a,b,center,mid,normal)
        else
            _occ_mer_line(a,b)
        end
        push!(pieces,(tag=tag,curve=curve))
    end
    # Start on the axis if possible. A ring has no such end.
    onaxis(q)=first(_model_occ_revol_rh(q,p,n))<=_OCC_CONFUSION
    tip=findfirst(t->onaxis(_occ_mer_start(t.curve)) || onaxis(_occ_mer_stop(t.curve)),pieces)
    firstpiece=splice!(pieces,something(tip,1))
    curves=NamedTuple[firstpiece.curve];tags=Int[firstpiece.tag]
    tip===nothing || onaxis(_occ_mer_start(curves[1])) || (curves[1]=_occ_mer_reverse(curves[1]))
    while !isempty(pieces)
        last=_occ_mer_stop(curves[end])
        matches(q)=_model_occ_vertices_coincide(last,q)
        k=findfirst(t->matches(_occ_mer_start(t.curve)) || matches(_occ_mer_stop(t.curve)),pieces)
        k===nothing && fail()
        t=splice!(pieces,k);push!(tags,t.tag)
        push!(curves,matches(_occ_mer_start(t.curve)) ? t.curve : _occ_mer_reverse(t.curve))
    end
    a,b=_occ_mer_start(curves[1]),_occ_mer_stop(curves[end])
    (tip===nothing ? _model_occ_vertices_coincide(a,b) : onaxis(b)) || fail()
    # Twice the signed area, including the circular segments. The segment
    # on the axis has zero moment about p.
    area=0.0
    for g in curves
        area+=_dot3(normal,_occ_cross(_arc_sub(_occ_mer_start(g),p),_arc_sub(_occ_mer_stop(g),p)))
        if g.occ===:circle
            d=g.t1-g.t0
            area+=_dot3(normal,g.n)*g.r^2*(d-sin(d))
        end
    end
    abs(area)>_OCC_CONFUSION^2 || fail()
    return curves,tags,tip===nothing,area<0 ? .-normal : normal
end

# Where a moved member ends on the extension of an excluded one. Use the
# intersection nearest the original rim, on the same turn of each arc.
function _occ_mer_cut(a,b,q,normal,caller)
    hits=_occ_off_intersections(a,b,normal)
    isempty(hits) && throw(ArgumentError("$caller: the offset does not reach the opening"))
    # For a disk tangent to an arc both intersections can be equally
    # close to the rim. Use the one that cuts the arc inside its span.
    _,s,t=argmin(hit->(!(a.t0<=hit[2]<=a.t1),_sqdist(q,hit[1])),hits)
    near(g,u)=g.occ===:circle ? u+_OCC_TWO_PI*round((_occ_2df_param(g,q)-u)/_OCC_TWO_PI) : u
    return near(a,s),near(b,t)
end

# The ends of a run of kept faces lie either on the axis or on an
# excluded face. Connect each to its old end when making an open wall.
function _occ_mer_end(g,moved,across,start,frame,normal,d,caller)
    p,n,x=frame;at=start ? _occ_mer_start : _occ_mer_stop
    q=at(g);s=at(moved);cap=nothing
    if across!==nothing
        t,_=_occ_mer_cut(moved,across,q,normal,caller)
        moved=merge(moved,start ? (t0=t,) : (t1=t,))
    elseif abs(_dot3(_arc_sub(s,p),x))>_OCC_CONFUSION
        # An inward offset shortens a cone. Its outward join at the tip
        # is part of the sphere centred there, up to the pole.
        if d<0
            t,_=_occ_mer_cut(moved,_occ_mer_line(p,_occ3_add(p,n)),q,normal,caller)
            moved=merge(moved,start ? (t0=t,) : (t1=t,))
        else
            pole=_occ3_add(q,_occ3_scale(n,copysign(d,_dot3(_arc_sub(s,q),n))))
            cap=_occ_mer_arc(s,pole,q,_occ3_scale(_occ3_add(s,pole),0.5),normal)
            start && (cap=_occ_mer_reverse(cap))
        end
    end
    return moved,cap
end

# The profile of the offset body or, where there is an opening, of its wall.
function _occ_mer_wall(curves,tags,ring,normal,frame,excl,d,caller)
    open=!isempty(excl)
    across1=across2=nothing
    if open
        kept=map(t->!(t in excl),tags)
        any(kept) || throw(ArgumentError("$caller: all faces are excluded"))
        if ring
            k=findfirst(i->kept[i] && !kept[mod1(i-1,end)],eachindex(kept))
            k===nothing && throw(ArgumentError("$caller: no opening in this shell"))
            curves=circshift(curves,1-k);kept=circshift(kept,1-k)
        end
        i,j=findfirst(kept),findlast(kept)
        all(kept[i:j]) || throw(ArgumentError("$caller: the walls do not hold together as one solid"))
        across1=i>1 ? curves[i-1] : ring ? curves[end] : nothing
        across2=j<length(curves) ? curves[j+1] : nothing
        curves=curves[i:j]
    end
    close=ring && !open
    moved=NamedTuple[_occ_off_shift(g,-d,normal,caller) for g in curves]
    count=length(moved);arcs=Dict{Int,NamedTuple}();cap1=cap2=nothing
    if !close
        moved[1],cap1=_occ_mer_end(curves[1],moved[1],across1,true,frame,normal,d,caller)
        moved[end],cap2=_occ_mer_end(curves[end],moved[end],across2,false,frame,normal,d,caller)
    end
    for i in 1:(close ? count : count-1)
        j=mod1(i+1,count);q=_occ_mer_stop(curves[i])
        a,b=moved[i],moved[j]
        join=_occ_off_join(a,b,q,normal,-d,_OCC_CONFUSION,caller)
        moved[i]=merge(a,(t1=join.tA,));moved[j]=merge(b,(t0=join.tB,))
        join.arc===nothing || (arcs[i]=join.arc)
    end
    out=NamedTuple[]
    cap1===nothing || push!(out,cap1)
    for (i,g) in enumerate(moved)
        g.t1>g.t0 || throw(ArgumentError("$caller: offset consumes a face"))
        push!(out,g)
        haskey(arcs,i) && push!(out,arcs[i])
    end
    cap2===nothing || push!(out,cap2)
    function connect(a,b,across)
        if across===nothing || across.occ===:line
            return _occ_mer_line(a,b)
        end
        return _occ_mer_arc(a,b,across.center,_occ3_scale(_occ3_add(a,b),0.5),normal)
    end
    if open
        push!(out,connect(_occ_mer_stop(out[end]),_occ_mer_stop(curves[end]),across2))
        append!(out,(_occ_mer_reverse(g) for g in reverse(curves)))
    end
    close || push!(out,connect(_occ_mer_stop(out[end]),_occ_mer_start(out[1]),across1))
    return out
end

# Bind the profile on the staging model. Only the solid and its boundary
# will be published. Keep the analytic circles, including the spherical
# caps whose two ends may lie on the axis.
function _occ_mer_sweep!(m,items,frame,normal,caller)
    p,n,x=frame;kernel=m.occ_kernel
    fail()=throw(ArgumentError("$caller: the offset consumes a face or intersects itself"))
    for (i,g) in enumerate(items)
        a,b=_occ_mer_start(g),_occ_mer_stop(g)
        _model_occ_vertices_coincide(b,_occ_mer_start(items[mod1(i+1,end)])) || fail()
        _model_occ_vertices_coincide(a,b) && fail()
        min(_dot3(_arc_sub(a,p),x),_dot3(_arc_sub(b,p),x))>=-_OCC_CONFUSION || fail()
        for j in 1:i-2
            j==1 && i==length(items) && continue
            h=items[j]
            for (_,s,t) in _occ_off_intersections(g,h,normal)
                g.t0<=s<=g.t1 && h.t0<=t<=h.t1 && fail()
            end
        end
    end
    verts=[kernel.bindings[(0,_model_occ_add_point!(m,_occ_mer_start(g)...))] for g in items]
    edges=Int[]
    for (i,g) in enumerate(items)
        id=only(_model_occ_reserve_shapes(kernel,1,caller))
        tag=_model_occ_next_tag(kernel,1,-1,caller)
        shape=_ModelOCCShape(1,(kind=g.occ,geometry=g),UInt64[verts[i],verts[mod1(i+1,end)]])
        _model_occ_bind_shape!(kernel,1,tag,id,shape);kernel.next_shape=id+UInt64(1)
        push!(edges,tag)
    end
    face=_model_occ_add_plane_surface!(m,[_model_occ_add_curve_loop!(m,edges)])
    return only(t for (dim,t) in _model_occ_revolve(m,[(2,face)],p...,n...,_OCC_TWO_PI) if dim==3)
end

function _occ_thick_revolution!(m,vid,faces,excl,d,caller)
    kernel=m.occ_kernel
    length(kernel.shapes[vid].children)==1 || throw(ArgumentError("$caller: the volume needs a single shell"))
    geo(id)=kernel.shapes[id].geometry.geometry
    g=first(geo(f) for (_,f) in faces if geo(f).occ!==:plane)
    g.occ in (:cylinder,:cone,:sphere,:torus) || throw(ArgumentError(
        "$caller: cannot offset a $(g.occ) face"))
    if length(faces)==1 && g.occ===:torus
        isempty(excl) || throw(ArgumentError("$caller: all faces are excluded"))
        _OCC_CONFUSION<g.r2+d<g.r1 || throw(ArgumentError(
            "$caller: offset collapses the tube or the hole of the torus"))
        return _model_occ_add_torus!(m,g.center...,g.r1,g.r2+d;zAxis=collect(g.axis))
    end
    frame=(g.center,g.axis,g.X)
    curves,tags,ring,normal=_occ_meridian(kernel,faces,frame,caller)
    items=_occ_mer_wall(curves,tags,ring,normal,frame,excl,d,caller)
    return _occ_mer_sweep!(m,items,frame,normal,caller)
end
