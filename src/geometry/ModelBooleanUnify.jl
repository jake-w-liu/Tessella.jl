# The simplification of a Boolean (`Geometry.OCCBooleanSimplify`): faces that go on
# in one another become one, and so do edges in line. What is joined, and in which
# order the result stores it, follows ShapeUpgrade_UnifySameDomain of OpenCASCADE
# 7.8.1.
#
# Faces come first, shell by shell. Each face in turn gathers the edges around it
# in a list and looks, edge by edge, for a neighbour on the same surface. The
# neighbour's edges go to the end of the list and those they share leave it. (They
# leave an indexed map, in which the last entry takes the place of one that goes.)
# The joined face stands where its first face stood, and its wires start at the
# first edges left in the list.
#
# Then runs of edges in line, with no third edge at their vertices, become one edge.
# It runs as the faces met first run along it from outside, and stands where the
# run's first edge stood. A face with such an edge has its wires strung together
# again, each from its first edge.

# Add the edges `(edge,along)` that the explorer meets around a face to the list.
# Returns the place in the list from which the first shared edge went.
function _brep_gather_edges!(list::Vector{Tuple{Int,Bool}},met)
    map=Tuple{Int,Bool}[];at=Dict{Int,Int}()
    function drop!(e)
        k=pop!(at,e);x=pop!(map)
        k<=length(map) && (map[k]=x;at[x[1]]=k)
    end
    for x in met                         # an edge met twice is a seam
        haskey(at,x[1]) ? drop!(x[1]) : (push!(map,x);at[x[1]]=length(map))
    end
    from=0;i=1
    while i<=length(list)
        haskey(at,list[i][1]) || (i+=1;continue)
        drop!(list[i][1]);deleteat!(list,i)
        from==0 && (from=i)
    end
    append!(list,map)
    return from
end

# The edges of kept faces: a number for each key, its curve, range and vertices.
struct _BrepEdgeTable
    number::Dict{Any,Int}
    keys::Vector{Any}
    curves::Vector{Any}
    ranges::Vector{NTuple{2,Float64}}
    ends::Vector{NTuple{2,Int}}
    points::Vector{NTuple{3,Float64}}
    degenerate::BitVector
end
function _brep_edge_table(faces)
    T=_BrepEdgeTable(Dict{Any,Int}(),Any[],Any[],NTuple{2,Float64}[],NTuple{2,Int}[],
        NTuple{3,Float64}[],BitVector())
    scale=1.0
    for s in faces, w in s.wires, ar in w, t in (ar.vt0,ar.vt1)
        scale=max(scale,maximum(abs,_brep_piece_vertex(s,ar,t)))
    end
    reach=1e-9*scale;near=_PointIndex{Int}(_point_index_cell(scale))
    function vertex(p)
        k=Ref(0)
        _point_index_near((_,i)->(k[]==0 || i<k[]) && (k[]=i),near,p,reach)
        k[]==0 || return k[]
        push!(T.points,p);_point_index_add!(near,p,length(T.points))
        return length(T.points)
    end
    for s in faces, w in s.wires, ar in w
        haskey(T.number,ar.key) && continue
        push!(T.keys,ar.key);T.number[ar.key]=length(T.keys)
        lo,hi=minmax(ar.vt0,ar.vt1)
        push!(T.curves,ar.crv);push!(T.ranges,(lo,hi))
        push!(T.ends,(vertex(_brep_piece_vertex(s,ar,lo)),vertex(_brep_piece_vertex(s,ar,hi))))
        push!(T.degenerate,ar.crv.kind===:degenerate)
    end
    return T
end

# The edges of a face as its wires store them, in the face's own sense, each with
# whether it is run along its parameter.
function _brep_stored_edges(T::_BrepEdgeTable,spec)
    against=get(spec,:against,false)
    return map(enumerate(spec.wires)) do (k,w)
        places=haskey(spec,:stored) ? spec.stored[k] :
            collect(Iterators.flatten((1:min(1,length(w)),length(w):-1:2)))
        Tuple{Int,Bool}[(T.number[w[p].key],w[p].fwd⊻w[p].neg⊻against) for p in places]
    end
end

# The places of a wire's arcs from the arc `first_place` on, as the face runs.
_brep_from_place(w,first_place,against)=
    Int[mod1(first_place+(against ? -k : k),length(w)) for k in 0:length(w)-1]

# Join the faces of a union whose `group` is the same (`_brep_face_groups`). `shells`
# are the faces of its shells in OpenCASCADE's order, and `place` tells where the
# joined faces come in them.
function _brep_unify_shells(kept,group,shells,tol,caller)
    T=_brep_edge_table(kept)
    own=[_brep_stored_edges(T,s) for s in kept]
    beside=[Int[] for _ in T.keys]
    for (f,wires) in enumerate(own), w in wires, (e,_) in w
        push!(beside[e],f)
    end
    turn=Dict{Int,Int}(f=>k for (k,f) in enumerate(Iterators.flatten(shells)))
    size=Dict{Int,Int}()
    foreach(g->size[g]=get(size,g,0)+1,group)
    out=NamedTuple[]
    for shell in shells
        inside=Set(shell);done=Set{Int}()
        met(f)=((e,along⊻(kept[f].sgn<0)) for w in own[f] for (e,along) in w)
        for f in shell
            f in done && continue
            list=Tuple{Int,Bool}[];members=Int[f];_brep_gather_edges!(list,met(f))
            i=1
            while i<=length(list)
                e=list[i][1];i+=1
                (T.degenerate[e] || length(beside[e])!=2) && continue
                for g in sort(beside[e];by=g->get(turn,g,0))
                    (g==f || g in done || !(g in inside) || group[g]!=group[f]) && continue
                    from=_brep_gather_edges!(list,met(g))
                    from==0 || (i=from)
                    push!(members,g);push!(done,g);break
                end
            end
            if size[group[f]]==1
                push!(out,merge(kept[f],(place=turn[f],)))
                continue
            end
            # pieces that meet along the cut of a chart only are found by geometry
            length(members)<size[group[f]] && (members=union(members,findall(==(group[f]),group));
                                               union!(done,members))
            rank=Dict{Int,Int}(e=>k for (k,(e,_)) in enumerate(list))
            for s in _brep_merge_union_faces(kept,members,tol,caller)
                against=get(kept[f],:against,false)
                stored=map(s.wires) do w
                    k=argmin([T.degenerate[T.number[ar.key]] ? typemax(Int) :
                              get(rank,T.number[ar.key],typemax(Int)-1) for ar in w])
                    _brep_from_place(w,k,against)
                end
                push!(out,merge(s,(place=turn[f],stored=stored,against=against)))
            end
        end
    end
    return out
end

# The runs of edges in line, each as `(edge,along)` from its start. `faces` come in the
# order in which the explorer meets them.
function _brep_edge_runs(T::_BrepEdgeTable,faces,tol)
    met=Tuple{Int,Bool}[];known=falses(length(T.keys))
    around=[Int[] for _ in T.points]
    for s in faces, w in _brep_stored_edges(T,s), (e,along) in w
        known[e] && continue
        known[e]=true;push!(met,(e,along⊻(s.sgn<0)))
        foreach(v->push!(around[v],length(met)),unique(T.ends[e]))
    end
    start((e,along))=T.ends[e][along ? 1 : 2]
    stop((e,along))=T.ends[e][along ? 2 : 1]
    velocity((e,along),at_end)=(d=last(_brep_curve_d1(T.curves[e],T.ranges[e][along==at_end ? 2 : 1]));
                                along ? d : _b3mul(d,-1.0))
    function goes_on(x,y)                              # x ends where y starts
        a,b=T.curves[x[1]],T.curves[y[1]]
        length(around[stop(x)])==2 && a.kind in (:line,:circle,:bspline) && !_brep_is_disk_rim(a) &&
            _brep_same_curve3d(a,b,tol) || return false
        if a.kind===:bspline
            # its own start and end stay a vertex
            lo,hi=_model_occ_curve_bounds(a.curve)
            t=T.ranges[x[1]][x[2] ? 2 : 1];u=T.ranges[y[1]][y[2] ? 1 : 2]
            abs(t-u)>1e-9*max(1.0,hi-lo) && return false
        end
        p,q=velocity(x,true),velocity(y,false)
        return _b3dot(p,q)>0 && _b3norm(_b3cross(p,q))<=1e-6*_b3norm(p)*_b3norm(q)
    end
    used=falses(length(met));runs=Vector{Tuple{Int,Bool}}[]
    for k0 in eachindex(met)
        used[k0] && continue
        used[k0]=true
        T.degenerate[met[k0][1]] && continue
        chain=[met[k0]]
        for back in (true,false)
            while true
                v=back ? start(chain[1]) : stop(chain[end])
                k=findfirst(k->!used[k] && !T.degenerate[met[k][1]] &&
                    (back ? stop(met[k])==v : start(met[k])==v),around[v])
                k===nothing && break
                k=around[v][k];used[k]=true
                back ? pushfirst!(chain,met[k]) : push!(chain,met[k])
            end
        end
        length(chain)<2 && continue
        parts=[[chain[1]]]
        for k in 2:length(chain)
            goes_on(chain[k-1],chain[k]) ? push!(parts[end],chain[k]) : push!(parts,[chain[k]])
        end
        if length(parts)>1 && start(chain[1])==stop(chain[end]) && goes_on(chain[end],chain[1])
            append!(parts[end],popfirst!(parts))
        end
        append!(runs,filter(p->length(p)>1,parts))
    end
    return runs
end

# The curve of a joined edge from the start of its run on, and for each edge of the
# run the map (α,β) from its parameter to the new one: u = α·t+β.
function _brep_run_curve(T::_BrepEdgeTable,run,tol)
    e0,along0=run[1];c=T.curves[e0]
    p=T.points[T.ends[e0][along0 ? 1 : 2]]
    curve=if c.kind===:line
        el,al=run[end]
        d=_b3unit(_b3(T.points[T.ends[el][al ? 2 : 1]],p))
        merge(c,(o=p,d=d))
    elseif c.kind===:circle && !along0
        merge(c,(n=_b3mul(c.n,-1.0),y=_b3mul(c.y,-1.0)))
    else
        c
    end
    maps=Dict{Int,NTuple{2,Float64}}();last_u=0.0
    for (k,(e,along)) in enumerate(run)
        ab=_brep_canonical_map(T.curves[e],curve,T.ranges[e][1],tol)
        ab===nothing && return nothing
        α,β=ab;lo,hi=minmax(α*T.ranges[e][1]+β,α*T.ranges[e][2]+β)
        forward=α>0 ? along : !along                   # along the new curve
        from,to=forward ? (lo,hi) : (hi,lo)
        if curve.kind===:circle && k>1
            turns=_OCC_TWO_PI*round((last_u-from)/_OCC_TWO_PI)
            β+=turns;from+=turns;to+=turns
        end
        k>1 && abs(from-last_u)>1e-6*max(1.0,abs(last_u)) && return nothing
        maps[e]=(α,β);last_u=to
    end
    return curve,maps
end

# Join the edges of the runs in `faces`.
function _brep_join_runs(faces,T::_BrepEdgeTable,runs,tol,caller)
    joined=Dict{Int,NamedTuple}()                      # edge => its run
    for (n,run) in enumerate(runs)
        made=_brep_run_curve(T,run,tol)
        made===nothing && continue
        curve,maps=made
        record=(key=(:j,T.keys[run[1][1]]),curve=curve,first=run[1][1],n=n,maps=maps)
        foreach(((e,_),)->joined[e]=record,run)
    end
    isempty(joined) && return faces
    return map(faces) do s
        edge(ar)=T.number[ar.key]
        any(ar->haskey(joined,edge(ar)),Iterators.flatten(s.wires)) || return s
        against=get(s,:against,false);wires=Vector{NamedTuple}[];stored=Vector{Int}[]
        for (k,w) in enumerate(s.wires)
            order=haskey(s,:stored) ? s.stored[k] :
                collect(Iterators.flatten((1:min(1,length(w)),length(w):-1:2)))
            # the first edge stored that stays: a run stands where its first edge stood
            lead=order[something(findfirst(p->(r=get(joined,edge(w[p]),nothing);
                r===nothing || r.first==edge(w[p])),order),1)]
            new=NamedTuple[];from=Int[]
            for (p,ar) in enumerate(w)
                rec=_brep_in_run(s,ar,get(joined,edge(ar),nothing),edge(ar),tol,caller)
                if !isempty(new) && _brep_joins(new[end],rec,tol)
                    new[end]=_brep_joined_arc(new[end],rec);push!(from,length(new))
                else
                    push!(new,rec);push!(from,length(new))
                end
            end
            if length(new)>1 && _brep_joins(new[end],new[1],tol)      # around the end of the list
                new[1]=_brep_joined_arc(new[end],new[1]);n=length(new)
                replace!(from,n=>1);pop!(new)
            end
            push!(wires,new);push!(stored,_brep_from_place(new,from[lead],against))
        end
        return merge(s,(wires=wires,stored=stored,against=against))
    end
end

# The arc of an edge as an arc of the edge it became. Its end points are kept: a fitted
# section can miss the edge it ends on by more than the weld tolerance.
function _brep_in_run(spec,ar,run,e,tol,caller)
    p0=_brep_piece_vertex(spec,ar,ar.vt0);p1=_brep_piece_vertex(spec,ar,ar.vt1)
    run===nothing && return merge(ar,(v0=p0,v1=p1))
    # u = α·t+β, so a pcurve in u is the old one at t = (u-β)/α; one that runs
    # against its edge takes -t
    α,β=run.maps[e]
    γ,δ=ar.neg ? (-1/α,β/α) : (1/α,-β/α)
    lo,hi=minmax(α*ar.vt0+β,α*ar.vt1+β)
    pc,neg=_brep_pc_reparam(ar.pc,γ,δ,tol,caller)
    α<0 && ((p0,p1)=(p1,p0))
    return (key=run.key,fwd=xor(ar.fwd,α<0,ar.neg,neg),pc=pc,t0=neg ? -hi : lo,t1=neg ? -lo : hi,
            crv=run.curve,vt0=lo,vt1=hi,neg=neg,v0=p0,v1=p1)
end

# Whether the arc `b` goes on where the arc `a` of the same edge ends.
function _brep_joins(a,b,tol)
    a.key==b.key && a.neg==b.neg && a.fwd==b.fwd && _brep_pc_same_carrier(a.pc,b.pc,tol) || return false
    return abs((a.fwd ? a.t1 : a.t0)-(b.fwd ? b.t0 : b.t1))<tol ||
        # pieces lifted off a seam meet end to start whichever way they run
        abs(a.t1-b.t0)<tol || abs(b.t1-a.t0)<tol
end
_brep_joined_arc(a,b)=(key=a.key,fwd=a.fwd,pc=a.pc,t0=min(a.t0,b.t0),t1=max(a.t1,b.t1),crv=a.crv,
    vt0=min(a.vt0,b.vt0),vt1=max(a.vt1,b.vt1),neg=a.neg,
    v0=a.vt0<=b.vt0 ? a.v0 : b.v0,v1=a.vt1>=b.vt1 ? a.v1 : b.v1)
