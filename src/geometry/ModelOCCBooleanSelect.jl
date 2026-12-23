# Union, intersection and difference of curves and points, with each other and
# with faces and solids, and the fragments of curves and points alone:
# OpenCASCADE selects them from the pieces of the general fuse
# (BOPAlgo_BOP::BuildRC).

# Edges of `result` that run on in one another on one line, circle, ellipse or
# spline are one edge, unless a third edge ends there
# (BRepAlgoAPI_BuilderAlgo::SimplifyResult, `Geometry.OCCBooleanSimplify`).
# Returns the edges and, for each old one, the edge that holds it.
function _ld_unify!(sm::GeoModel,result::Vector{Int})
    at=Dict{Int,Vector{Int}}()
    for e in result, x in sm.curves[e]
        push!(get!(Vector{Int},at,x),e)
    end
    carrier=Dict(e=>_brep_edge_curve(sm,e)[1] for e in result)
    whole=Dict{Int,Int}()
    for e in result
        haskey(whole,e) && continue
        a,b=sm.curves[e];t0,t1=_brep_edge_curve(sm,e)[2:3]
        chain=Int[e]
        # the neighbour that runs on from the end `x`, and its other end
        function beyond(x)
            edges=at[x]
            length(edges)==2 || return nothing
            n=edges[1] in chain ? edges[2] : edges[1]
            (n in chain || !_brep_same_curve3d(carrier[e],carrier[n],_BREP_TOL)) && return nothing
            u,v=sm.curves[n]
            u==v && return nothing
            push!(chain,n)
            return n,u==x ? v : u
        end
        length_of(n)=abs(-(_brep_edge_curve(sm,n)[2:3]...))
        while a!=b
            next=beyond(b)
            next===nothing && break
            n,b=next;t1+=length_of(n)
        end
        while a!=b
            next=beyond(a)
            next===nothing && break
            n,a=next;t0-=length_of(n)
        end
        if length(chain)>1
            c=_ld_new_curve_tag(sm)
            sm.curves[c]=(a,b)
            haskey(sm.curve_types,e) && (sm.curve_types[c]=sm.curve_types[e])
            g=sm.curve_geometry[e]
            sm.curve_geometry[c]=g.occ===:line ?
                _ld_line_record(sm.points[a],sm.points[b]) : merge(g,(t0=t0,t1=t1))
            for n in chain
                whole[n]=c
            end
        else
            whole[e]=e
        end
    end
    # a joined edge comes where the last of its parts was
    return reverse!(unique!([whole[e] for e in Iterators.reverse(result)])),whole
end

# `st` are the operands cut at each other by `_model_occ_lowdim_embed!`.
# Returns what `_occ_finish_boolean!` needs.
function _ld_select!(m::GeoModel,op::Symbol,st,in_dt::Vector{Tuple{Int,Int}},objects,tools,caller;
                     join::Bool=op===:union)
    (;sm,matmap,curves,lomerge,renewed,hostE,touchedE,made,vcache,lc,tol)=st
    kernel=m.occ_kernel
    curve_at=Dict(c.tag=>c for c in curves)
    images=map(in_dt) do (d,t)        # the operand's own pieces
        d==1 ? (haskey(curve_at,t) ? curve_at[t].pieces : Int[t]) :
        d==0 ? Int[get(lomerge,t,t)] : Int[]
    end
    # whether operand `i` holds the point `q`, an end of the edges `near` too
    function holds(i,q)
        d,t=in_dt[i]
        d==0 && return _ld_dist(sm.points[images[i][1]],q)<=tol
        d==1 && return any(e->_ld_curve_param(sm,e,q,caller)[2]<=tol,images[i])
        d==2 && return _ld_face_hit(sm,t,q,lc,tol)!==:off
        return any(f->_ld_face_hit(sm,abs(f),q,lc,tol)!==:off,
                   (f for l in sm.volumes[t] for f in sm.surface_loops[l])) ||
            _ld_in_volume(vcache,sm,t,q,caller)
    end
    middle(e)=((t0,t1)=_ld_curve_range(sm,e);_ld_curve_point(sm,e,(t0+t1)/2,caller))
    owns(i,e)=e in images[i] || in_dt[i][1]>=2 && holds(i,middle(e))
    # The parts that OpenCASCADE takes over
    function kept(i,has)
        op===:difference && return i in objects && !any(has,tools)
        op===:intersection && return i in objects && any(has,tools) ||
            i in tools && any(has,objects)
        return true
    end
    edges=Int[];points=Int[]
    for i in eachindex(in_dt)
        d,_=in_dt[i]
        for x in images[i]
            d==1 && !(x in edges) && kept(i,j->owns(j,x)) && push!(edges,x)
            d==0 && !(x in points) && kept(i,j->holds(j,sm.points[x])) && push!(points,x)
        end
    end
    whole=Dict{Int,Int}(e=>e for e in edges)
    join && ((edges,whole)=_ld_unify!(sm,edges))
    ends=Set{Int}(x for e in edges for x in sm.curves[e])
    # shapes: what no operand changed is the shape it was
    ids=Dict{Tuple{Int,Int},UInt64}()
    next=kernel.next_shape;fresh=Dict{UInt64,_ModelOCCShape}()
    function make!(key,shape)
        ids[key]=next;fresh[next]=shape;next+=UInt64(1)
    end
    for x in union(ends,points)
        id=get(matmap,(0,x),UInt64(0))
        if id!=0 && !(x in renewed)
            ids[(0,x)]=id
        else
            make!((0,x),_ModelOCCShape(0,(point=sm.points[x],mesh_size=0.0),UInt64[]))
        end
    end
    intact(e)=haskey(curve_at,e) ? curve_at[e].status===:kept :
        e in hostE && haskey(matmap,(1,e)) && !(e in touchedE)
    for e in edges
        if intact(e)
            ids[(1,e)]=matmap[(1,e)]
            for (x,child) in zip(sm.curves[e],kernel.shapes[matmap[(1,e)]].children)
                ids[(0,x)]=child
            end
            continue
        end
        g=sm.curve_geometry[e]
        a,b=sm.curves[e]
        make!((1,e),_ModelOCCShape(1,(kind=get(sm.curve_types,e,:line),geometry=g),
            UInt64[ids[(0,a)],ids[(0,b)]]))
    end
    # each operand's history: its image in the result, and whether it is gone. An
    # operand that made a vertex of the result by crossing another counts as
    # neither modified nor deleted (a tool crossing the object of a difference
    # stays in the model, Gmsh 4.15.2).
    history=map(eachindex(in_dt)) do i
        d,t=in_dt[i]
        if d>=2
            return UInt64[],!(d==2 && any(x->x in ends && i in get(made,x,()),keys(made)))
        elseif d==1
            c=get(curve_at,t,nothing)
            mine=unique!(UInt64[ids[(1,whole[e])] for e in images[i] if haskey(whole,e)])
            id=kernel.bindings[(1,t)]
            mine==UInt64[id] && return UInt64[],false
            return mine,isempty(mine) && !any(x->x in ends && i in get(made,x,()),keys(made))
        end
        x=images[i][1];id=get(ids,(0,x),UInt64(0))
        id==kernel.bindings[(0,t)] && return UInt64[],false
        return id==0 ? UInt64[] : UInt64[id],id==0
    end
    whole_still(i)=isempty(first(history[i])) && !last(history[i])
    return (shapes=fresh,tags=Dict{UInt64,Tuple{Int,Int}}(),explorer=Dict{UInt64,Vector{UInt64}}(),
        tops=UInt64[(ids[(0,x)] for x in points)...,(ids[(1,e)] for e in edges)...],
        images=Vector{UInt64}[first(h) for h in history],
        stays=Int[i for i in eachindex(history) if whole_still(i)],
        itself=Int[i for (i,(d,t)) in enumerate(in_dt) if d==1 && haskey(curve_at,t) && !intact(t)])
end
