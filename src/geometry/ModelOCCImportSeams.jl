# Faces of STEP files whose loops leave out the edges that close the parameters of their
# surface. OpenCASCADE adds them on reading (ShapeFix_Face), and so does this file:
#
# - a face between two loops around the surface (a tube, an elbow) gets a seam,
# - a cap, with one loop around the surface, gets a seam and an edge at the pole,
# - a closed surface without loops, or with holes only, gets its natural bounds.
#
# The edges, their directions and their numbers are those of Gmsh 4.15.2: a seam runs along
# the increasing parameter, starts where loops have a point near the start of the surface,
# and parts a loop that has no point there.

# The surfaces that OpenCASCADE bounds by themselves when a file gives a point only.
const _OCC_IMPORT_CLOSED_SURFACES=("SPHERICAL_SURFACE","TOROIDAL_SURFACE","SURFACE_OF_REVOLUTION",
    "B_SPLINE_SURFACE","B_SPLINE_SURFACE_WITH_KNOTS","BEZIER_SURFACE","QUASI_UNIFORM_SURFACE",
    "UNIFORM_SURFACE","RATIONAL_B_SPLINE_SURFACE","COMPLEX")

# The point into which the line `value` of the parameter `axis` runs together, or nothing.
function _occ_import_pole_point(g,axis,value)
    if !_model_nurbs_surface(g)
        axis==2 && (g.occ===:sphere || g.occ===:cone) || return nothing
        point=_occ_surface_point(g,0.0,value)
        return _occ_pole_side(g,point)==0 ? nothing : point
    end
    reparam=get(g,:reparam,nothing)
    map=reparam===nothing ? nothing : axis==1 ? reparam.u : reparam.v
    parameter=map===nothing ? value : first(_occ_conic_reparam(map,value))
    line=_occ_iges_iso_curve(g.patch.surface,axis==1 ? :u : :v,parameter).controls
    return all(p->_model_occ_vertices_coincide(p,line[1]),line) ? line[1] : nothing
end

# The edge along the line `value` of the parameter `axis`, from `from` to `to` in the other
# parameter, and its trace on the surface.
function _occ_import_iso_edge(g,axis,value,from,to,caller)
    trace=(lin2d=(axis==1 ? (value,0.0) : (0.0,value),axis==1 ? (0.0,1.0) : (1.0,0.0)),)
    if _model_nurbs_surface(g)
        reparam=get(g,:reparam,nothing)
        maps=reparam===nothing ? (nothing,nothing) : (reparam.u,reparam.v)
        parameter=maps[axis]===nothing ? value : first(_occ_conic_reparam(maps[axis],value))
        line=_occ_iges_iso_curve(g.patch.surface,axis==1 ? :u : :v,parameter)
        across=maps[3-axis]
        across===nothing && return (kind=:copied_curve,geometry=(occ=:copied_curve,
            curve=_ModelOCCNURBSCurve(:bspline,line),t0=from,t1=to)),trace
        # the angle of a conic is not the parameter of its spline
        t0,t1=(first(_occ_conic_reparam(across,t)) for t in (from,to))
        steps=17
        points=map(0:steps-1) do k
            s=_occ_conic_reparam_inv(across,t0+(t1-t0)*k/(steps-1))
            axis==1 ? (value,s) : (s,value)
        end
        points[1]=axis==1 ? (value,from) : (from,value)
        points[end]=axis==1 ? (value,to) : (to,value)
        return (kind=:copied_curve,geometry=(occ=:copied_curve,curve=_ModelOCCNURBSCurve(:bspline,line),t0,t1)),
            (spl2d=_pchip_bspline_2d(Float64[t0+(t1-t0)*k/(steps-1) for k in 0:steps-1],points),)
    end
    s,c=_gm_sincos(value)
    if axis==1 && (g.occ===:cylinder || g.occ===:cone)
        a,b=_occ_surface_point(g,value,from),_occ_surface_point(g,value,to)
        dir=BRep._brep_vunit(BRep._brep_vsub(b,a),caller)
        return (kind=:line,geometry=(occ=:line,origin=a,dir,t0=0.0,t1=to-from)),(lin2d=((value,from),(0.0,1.0)),)
    elseif axis==1
        # a meridian of a sphere, or the circle around the tube of a torus
        X=ntuple(i->c*g.X[i]+s*g.Y[i],3)
        center=g.occ===:torus ? _occ3_add(g.center,_occ3_scale(X,g.r1)) : g.center
        return (kind=:circle,geometry=(occ=:circle,center,n=_occ_cross(X,g.axis),X,Y=g.axis,
            r=g.occ===:torus ? g.r2 : g.radius,t0=from,t1=to)),trace
    end
    g.occ===:torus || throw(ArgumentError("$caller: a $(g.occ) has no seam along its first parameter"))
    return (kind=:circle,geometry=(occ=:circle,center=_occ3_add(g.center,_occ3_scale(g.axis,g.r2*s)),
        n=g.axis,X=g.X,Y=g.Y,r=g.r1+g.r2*c,t0=from,t1=to)),trace
end

function _occ_import_new_edge!(kernel,record,ends,caller)
    tag=_model_occ_next_tag(kernel,1,-1,caller)
    id=only(_model_occ_reserve_shapes(kernel,1,caller))
    _model_occ_bind_shape!(kernel,1,tag,id,_ModelOCCShape(1,record,UInt64[ends...]))
    kernel.next_shape=id+UInt64(1)
    return id
end

# The edges of the file into which the edge `id` was parted, along it.
_occ_import_pieces(st,id)=get(st.pieces,id,UInt64[id])

# Part the edge `id` at its parameter `t`: it ends there, and a new edge goes on. Faces that
# have the edge already get both, with the trace that they had.
function _occ_import_part_edge!(m,d,st,kernel,id,t,caller)
    shape=kernel.shapes[id];record=shape.geometry.geometry
    tag=_model_occ_shape_tag(kernel,id,caller)
    middle=_occ_import_bound_vertex!(m,_occ_import_point!(m,d,_model_occ_edge_point(m,record,tag,t,caller)),caller)
    part(t0,t1)=merge(shape.geometry,(geometry=merge(record,(t0=t0,t1=t1)),))
    rest=_occ_import_new_edge!(kernel,part(t,record.t1),(middle,shape.children[2]),caller)
    kernel.shapes[id]=_ModelOCCShape(1,part(record.t0,t),UInt64[shape.children[1],middle])
    whole=findfirst(pieces->id in pieces,st.pieces)
    whole===nothing && (st.pieces[id]=UInt64[id];whole=id)
    insert!(st.pieces[whole],findfirst(==(id),st.pieces[whole])+1,rest)
    rest_tag=_model_occ_shape_tag(kernel,rest,caller);middle_tag=_model_occ_shape_tag(kernel,middle,caller)
    for (wire,s) in collect(kernel.shapes)
        s.dimension==-1 && any(use->use[1]==id,s.geometry.uses) || continue
        uses=Tuple{UInt64,Bool}[]
        for use in s.geometry.uses
            use[1]==id ? append!(uses,use[2] ? [(rest,true),use] : [use,(rest,false)]) : push!(uses,use)
        end
        kernel.shapes[wire]=_ModelOCCShape(-1,merge(s.geometry,(uses=uses,)),UInt64[e for (e,_) in uses])
    end
    for s in values(kernel.shapes)
        s.dimension==2 || continue
        g=s.geometry.geometry
        entry=haskey(g,:pcurves) ? get(g.pcurves,tag,nothing) : nothing
        entry===nothing && continue
        g.pcurves[rest_tag]=entry
        haskey(g,:vertex_uv) && (g.vertex_uv[middle_tag]=_occ_pcurve_d0(entry.fwd,t))
    end
    return rest
end

# A spline patch that is closed along `axis`, with its start moved to `start`.
function _occ_import_turned_patch(surface::NURBS.NURBSSurface,axis,start,caller)
    p,U=axis==1 ? (surface.degree_u,surface.knots_u) : (surface.degree_v,surface.knots_v)
    lo,hi=U[p+1],U[end-p]
    lines=map(axes(surface.controls,3-axis)) do k
        poles,weights=axis==1 ? (surface.controls[:,k],surface.weights[:,k]) : (surface.controls[k,:],surface.weights[k,:])
        line=NURBS.NURBSCurve(p,U,poles,weights)
        for u in (lo,start,hi), _ in count(==(u),line.knots)+1:p
            line=_loft_nc_insert(line,u)
        end
        line
    end
    V=lines[1].knots
    at(u)=findlast(==(u),V)-p            # the pole at a knot of multiplicity p
    first_pole,cut,last_pole=findfirst(==(lo),V)+count(==(lo),V)-p,at(start),at(hi)
    knots=Float64[fill(start,p+1);V[(V.>start).&(V.<hi)];fill(hi,p);V[(V.>lo).&(V.<start)].+(hi-lo);fill(start+hi-lo,p+1)]
    ratio=lines[1].weights[last_pole]/lines[1].weights[first_pole]
    turned=map(lines) do line
        abs(line.weights[last_pole]-ratio*line.weights[first_pole])<=1e-9*line.weights[last_pole] ||
            throw(ArgumentError("$caller: the ends of a closed spline surface have different weights"))
        order=[cut:last_pole;first_pole+1:cut];before=last_pole-cut+1
        line.controls[order],[line.weights[i]*(k>before ? ratio : 1.0) for (k,i) in enumerate(order)]
    end
    controls=[turned[k][1][i] for i in eachindex(turned[1][1]),k in eachindex(turned)]
    weights=[turned[k][2][i] for i in eachindex(turned[1][2]),k in eachindex(turned)]
    axis==1 && return NURBS.NURBSSurface(p,surface.degree_v,knots,surface.knots_v,controls,weights)
    return NURBS.NURBSSurface(surface.degree_u,p,surface.knots_u,knots,permutedims(controls),permutedims(weights))
end

# Lay the loops of a face out in the parameter plane of its surface and add the edges that
# are missing. Returns the surface, the loops around it (the outer one first) and the traces
# of their edges, or nothing for a face that has all edges. `traces` has those of an analytic
# surface, `maxima` the highest tags before the face.
function _occ_import_lay_out!(m,d,st,kernel,g,wire_uses,sense,traces,maxima,caller)
    P=(_brep_uperiod(g),_brep_vperiod(g))
    isempty(wire_uses) || any(>(0.0),P) || return nothing
    edges=UInt64[id for uses in wire_uses for (id,_) in uses]
    allunique(edges) && all(id->kernel.shapes[id].geometry.geometry.occ!==:degenerate,edges) || return nothing
    _model_nurbs_surface(g) && (traces=Dict{UInt64,NamedTuple}(
        id=>_occ_import_project_pcurve(m,kernel,g,id,nothing,false,caller;periods=P) for id in edges))
    turned(uses)=Tuple{UInt64,Bool}[(id,!rev) for (id,rev) in Iterators.reverse(uses)]
    ends(id,rev)=(e=kernel.shapes[id].geometry.geometry;rev ? (e.t1,e.t0) : (e.t0,e.t1))
    # The traces of a loop one after the other, its first point and its last.
    function chain(uses)
        placed=NamedTuple[];start=at=nothing
        for (id,rev) in uses
            from,to=ends(id,rev)
            a=_occ_pcurve_d0(traces[id],from)
            shift=at===nothing ? (0.0,0.0) : ntuple(i->P[i]>0 ? P[i]*round((at[i]-a[i])/P[i]) : 0.0,2)
            push!(placed,_occ_import_pc_shift(traces[id],shift...))
            start===nothing && (start=a)
            at=_occ_pcurve_d0(placed[end],to)
        end
        return (;uses,placed,start,turns=ntuple(i->P[i]>0 ? round(Int,(at[i]-start[i])/P[i]) : 0,2))
    end
    samples(loop)=(_occ_pcurve_d0(pc,from+(to-from)*k/16) for ((id,rev),pc) in zip(loop.uses,loop.placed)
        for (from,to) in (ends(id,rev),) for k in 0:16)
    function area(loop)
        sum=0.0;last=nothing
        for q in samples(loop)
            last===nothing || (sum+=((last[1]-loop.start[1])*(q[2]-loop.start[2])-(last[2]-loop.start[2])*(q[1]-loop.start[1]))/2)
            last=q
        end
        return sum
    end
    # The surface is on the left of its loops.
    loops=[chain(sense ? uses : turned(uses)) for uses in wire_uses]
    around=findall(loop->loop.turns!=(0,0),loops);holes=setdiff(eachindex(loops),around)
    lo,hi=Tuple.(_occ_surface_bounds(g))
    pole(axis,value)=_occ_import_pole_point(g,axis,value)
    near(a,b)=_occ_modulus(_occ3_sub(a,b))<=_OCC_CONFUSION*10
    vertex(id,rev)=kernel.shapes[id].children[rev ? 2 : 1]
    vertex_at(point)=_occ_import_bound_vertex!(m,_occ_import_point!(m,d,point),caller)
    wire=Tuple{UInt64,Bool}[];slot=Dict{Tuple{UInt64,Bool},NamedTuple}()
    use!(id,rev,pc)=(push!(wire,(id,rev));slot[(id,rev)]=pc)
    function pole_edge!(point,axis,across,from,to)
        v=vertex_at(point)
        id=_occ_import_new_edge!(kernel,(kind=:degenerate,geometry=(occ=:degenerate,t0=0.0,t1=abs(to-from))),(v,v),caller)
        step=sign(to-from)
        return id,(lin2d=axis==1 ? ((from,across),(step,0.0)) : ((across,from),(0.0,step)),)
    end
    if isempty(around)
        # Holes alone do not bound a face: the surface does, when it is closed.
        closed(i)=P[i]>0 || all(value->pole(i,value)!==nothing,(lo[i],hi[i]))
        isempty(loops) || (closed(1) && closed(2) && all(loop->area(loop)<0,loops)) || return nothing
        start=ntuple(2) do i
            (P[i]>0 && !isempty(holes)) || return lo[i]
            # the middle of the widest strip without a hole
            spans=[extrema(q->q[i],samples(loops[k])) for k in holes]
            spans=sort!([(a,b).-P[i]*floor((a-lo[i])/P[i]) for (a,b) in spans])
            reach=maximum(last,spans)-P[i];widest=0.0;middle=lo[i]
            for (a,b) in spans
                a-reach>widest && (widest=a-reach;middle=(a+reach)/2)
                reach=max(reach,b)
            end
            widest>0 || throw(ArgumentError("$caller: the holes of a face leave no place for the seam of its surface"))
            middle<lo[i] ? middle+P[i] : middle
        end
        stop=ntuple(i->P[i]>0 ? start[i]+P[i] : hi[i],2)
        if start!=lo
            _model_nurbs_surface(g) && (g=_occ_import_start_patch(g,start,P,caller))
        end
        corner(u,v)=_occ_surface_point(g,_model_nurbs_surface(g) ? clamp(u,start[1],stop[1]) : u,v)
        # left, bottom, right and top side; the opposite sides of a closed surface are one edge
        function side(axis,value)
            across=3-axis
            point=pole(axis,value)
            point===nothing || return pole_edge!(point,across,value,start[across],stop[across])
            record,trace=_occ_import_iso_edge(g,axis,value,start[across],stop[across],caller)
            from,to=axis==1 ? (corner(value,start[2]),corner(value,stop[2])) : (corner(start[1],value),corner(stop[1],value))
            return _occ_import_new_edge!(kernel,record,(vertex_at(from),vertex_at(to)),caller),trace
        end
        left=side(1,start[1]);bottom=side(2,start[2])
        opposite(one,axis)=P[axis]>0 ? (one[1],_occ_import_pc_shift(one[2],axis==1 ? P[1] : 0.0,axis==2 ? P[2] : 0.0)) :
            side(axis,stop[axis])
        right=opposite(left,1);top=opposite(bottom,2)
        use!(left[1],true,left[2]);use!(bottom[1],false,bottom[2]);use!(right[1],false,right[2]);use!(top[1],true,top[2])
    else
        length(around)<=2 || throw(ArgumentError("$caller: $(length(around)) loops of a face go around its surface"))
        axis=loops[around[1]].turns[1]!=0 ? 1 : 2;across=3-axis
        all(k->loops[k].turns[across]==0 && abs(loops[k].turns[axis])==1,around) || throw(ArgumentError(
            "$caller: a loop goes around a surface in both directions or more than once"))
        # On which side of a loop the face lies: 1 where the other parameter grows.
        up(loop)=axis==1 ? loop.turns[1] : -loop.turns[2]
        height(loop)=(e=extrema(q->q[across],samples(loop));(e[1]+e[2])/2)
        rims=[loops[k] for k in around]
        turn_all!()=(loops.=[chain(turned(loop.uses)) for loop in loops];rims=[loops[k] for k in around])
        point=nothing
        if length(rims)==1
            P[across]>0 && return nothing
            top,bottom_pole=pole(across,hi[across]),pole(across,lo[across])
            point=up(rims[1])>0 ? top : bottom_pole
            if point===nothing
                # a file can run the only loop the wrong way
                point=something(top,bottom_pole,Some(nothing))
                point===nothing && return nothing
                turn_all!()
            end
        else
            up(rims[1])==up(rims[2]) && (loops[around[2]]=chain(turned(rims[2].uses));rims[2]=loops[around[2]])
            P[across]>0 || (height(rims[2])-height(rims[1]))*up(rims[1])>0 || turn_all!()
        end
        # The seam starts at a point of the loops near the start of the surface: one of both
        # loops if there is any. A pole counts as a point there, except the tip of a cone.
        fixed=_model_nurbs_surface(g) && get(g,:reparam,nothing)!==nothing && (axis==1 ? g.reparam.u : g.reparam.v)!==nothing
        offset(a)=a-lo[axis]-P[axis]*round((a-lo[axis])/P[axis])
        places(loop)=[(offset(_occ_pcurve_d0(pc,first(ends(id,rev)))[axis]),k) for (k,((id,rev),pc)) in enumerate(zip(loop.uses,loop.placed))]
        function place_at(loop,a)         # the use of a loop that starts at `a`
            for (at,k) in places(loop)
                id,rev=loop.uses[k];q=collect(_occ_pcurve_d0(loop.placed[k],first(ends(id,rev))));q[axis]=lo[axis]+a
                u,v=_model_nurbs_surface(g) ? _occ_import_into(q,lo,hi,P) : q
                near(_occ_surface_point(g,u,v),_occ_import_vertex_pos(kernel,vertex(id,rev))) && return k
            end
            return 0
        end
        candidates=sort!([a for rim in rims for (a,_) in places(rim)];by=abs)
        common=[a for a in candidates if all(rim->place_at(rim,a)>0,rims)]
        a0=fixed || (point!==nothing && g.occ!==:cone) ? 0.0 : first(isempty(common) ? candidates : common)
        a0<-1e-9P[axis] && (a0+=P[axis])
        # Each loop starts at the seam, at the same place of the plane.
        function started(loop,goal)
            k=place_at(loop,a0)
            if k==0
                for (i,((id,rev),pc)) in enumerate(zip(loop.uses,loop.placed))
                    t=_occ_import_crossing(pc,ends(id,false)...,axis,lo[axis]+a0,P[axis])
                    t===nothing && continue
                    rest=_occ_import_part_edge!(m,d,st,kernel,id,t,caller);traces[rest]=traces[id]
                    loop=chain(vcat(loop.uses[1:i-1],rev ? [(rest,true),(id,true)] : [(id,false),(rest,false)],loop.uses[i+1:end]))
                    k=i+1
                    break
                end
                k==0 && throw(ArgumentError("$caller: a loop does not meet the seam of its surface"))
            end
            loop=chain(circshift(loop.uses,1-k))
            shift=ntuple(i->P[i]>0 ? goal(i,loop) : 0.0,2)
            return (;loop.uses,placed=[_occ_import_pc_shift(pc,shift...) for pc in loop.placed],start=loop.start.+shift,loop.turns)
        end
        whole(x,period)=period*round(x/period)
        # The face covers one period from `lo+a0`.
        begins=rims[1].uses[1]
        first_rim=started(rims[1],(i,loop)->i==axis ?
            whole(lo[axis]+a0+(loop.turns[axis]<0 ? P[axis] : 0.0)-loop.start[axis],P[axis]) : 0.0)
        far=first_rim.start[axis]+first_rim.turns[axis]*P[axis]
        foreach(((use,pc),)->use!(use...,pc),zip(first_rim.uses,first_rim.placed))
        rise=up(first_rim)
        v1=vertex(first_rim.uses[1]...)
        if point!==nothing
            level=rise>0 ? hi[across] : lo[across]
            v2=vertex_at(point);bottom=first_rim.start[across]
        else
            second=started(rims[2],(i,loop)->i==axis ? whole(far-loop.start[axis],P[axis]) :
                # beside the first loop, on the side of the face
                (gap=mod(rise*(loop.start[i]-first_rim.start[i]),P[i]);gap<1e-9P[i] && (gap=P[i]);first_rim.start[i]+rise*gap-loop.start[i]))
            v2=vertex(second.uses[1]...);bottom,level=first_rim.start[across],second.start[across]
        end
        window=ntuple(i->i==axis ? min(first_rim.start[axis],far) : P[i]>0 ? min(bottom,level) : lo[i],2)
        if _model_nurbs_surface(g)
            turned_g=_occ_import_start_patch(g,window,P,caller)
        else
            turned_g=g
        end
        from,to=minmax(bottom,level)
        record,trace=_occ_import_iso_edge(turned_g,axis,far,from,to,caller)
        seam=_occ_import_new_edge!(kernel,record,rise>0 ? (v1,v2) : (v2,v1),caller)
        back=_occ_import_pc_shift(trace,axis==1 ? first_rim.start[1]-far : 0.0,axis==2 ? first_rim.start[2]-far : 0.0)
        use!(seam,rise<0,trace)
        if point!==nothing
            id,pc=pole_edge!(point,axis,level,far,first_rim.start[axis]);use!(id,false,pc)
        else
            foreach(((use,pc),)->use!(use...,pc),zip(second.uses,second.placed))
        end
        use!(seam,rise>0,back)
        # the loop begins where the file began it
        pieces=_occ_import_pieces(st,begins[1])
        circshift!(wire,1-findfirst(==((begins[2] ? last(pieces) : first(pieces),begins[2])),wire))
        g=turned_g
        start=window
    end
    wires=[wire];slots=[slot]
    for k in holes
        loop=loops[k]
        shift=ntuple(2) do i
            P[i]>0 || return 0.0
            a,b=extrema(q->q[i],samples(loop));-P[i]*floor(((a+b)/2-start[i])/P[i])
        end
        push!(wires,loop.uses)
        push!(slots,Dict{Tuple{UInt64,Bool},NamedTuple}(use=>_occ_import_pc_shift(pc,shift...) for (use,pc) in zip(loop.uses,loop.placed)))
    end
    isempty(around) || _occ_import_number_face!(kernel,d,wires,maxima)
    return (;g,wires,slots)
end

# A closed spline patch over one period from `start`; other patches stay as they are.
function _occ_import_start_patch(g,start,P,caller)
    lo,_=_model_nurbs_patch_bounds(g)
    for axis in 1:2
        P[axis]>0 && abs(start[axis]-lo[axis])>1e-12*max(P[axis],abs(lo[axis])) || continue
        reparam=get(g,:reparam,nothing)
        reparam===nothing || (axis==1 ? reparam.u : reparam.v)===nothing || throw(ArgumentError(
            "$caller: a face crosses the start of its swept surface"))
        surface=g.patch.surface
        turns=floor((start[axis]-lo[axis])/P[axis]+1e-12)
        inside=start[axis]-P[axis]*turns
        inside-lo[axis]>1e-12P[axis] && (surface=_occ_import_turned_patch(surface,axis,inside,caller))
        if turns!=0
            knots=(axis==1 ? surface.knots_u : surface.knots_v).+P[axis]*turns
            surface=axis==1 ? NURBS.NURBSSurface(surface.degree_u,surface.degree_v,knots,surface.knots_v,surface.controls,surface.weights) :
                NURBS.NURBSSurface(surface.degree_u,surface.degree_v,surface.knots_u,knots,surface.controls,surface.weights)
        end
        g=merge(g,(patch=_ModelNURBSSurface(g.patch.family,surface),))
    end
    return g
end

# A place of the parameter plane moved by whole periods into the domain of the surface.
_occ_import_into(q,lo,hi,P)=ntuple(i->clamp(P[i]>0 ? q[i]-P[i]*floor((q[i]-lo[i])/P[i]) : q[i],lo[i],hi[i]),2)

# The parameter in (t0,t1) at which a trace meets the line `value` of the parameter `axis`,
# or that line moved by whole periods.
function _occ_import_crossing(pc,t0,t1,axis,value,period)
    at(t)=(_occ_pcurve_d0(pc,t)[axis]-value)/period
    steps=64;a=at(t0)
    for k in 1:steps
        s0,s1=t0+(t1-t0)*(k-1)/steps,t0+(t1-t0)*k/steps
        b=at(s1);n=round(Int,(a+b)/2)
        if (a-n)*(b-n)<0
            below=a<n
            while true
                s=(s0+s1)/2
                s0<s<s1 || return s
                (at(s)<n)==below ? (s0=s) : (s1=s)
            end
        end
        b==n && k<steps && return s1
        a=b
    end
    return nothing
end

# Number the curves and points that a face brought in the order of its loops, as Gmsh does.
function _occ_import_number_face!(kernel,d,wires,maxima)
    curves=unique!(UInt64[id for uses in wires for (id,_) in uses])
    points=unique!(UInt64[v for id in curves for v in kernel.shapes[id].children])
    for (dimension,ids) in ((0,points),(1,curves))
        filter!(id->kernel.shape_tags[id][2]>maxima[dimension+3],ids)
        old=[kernel.shape_tags[id][2] for id in ids];new=sort(old)
        old==new && continue
        for (id,tag) in zip(ids,new)
            kernel.shape_tags[id]=(dimension,tag);kernel.bindings[(dimension,tag)]=id
        end
        dimension==0 || continue
        moved=Dict(zip(old,new));place(tag)=get(moved,tag,tag)
        d.ptag.=place.(d.ptag)
        lines=[minmax(place(a),place(b))=>(id,place(stop)) for ((a,b),(id,stop)) in d.edge]
        empty!(d.edge);foreach(line->push!(d.edge,line),lines)
    end
    return nothing
end
