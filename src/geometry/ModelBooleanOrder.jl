# The orders OpenCASCADE's builders give the pieces of a Boolean. Gmsh numbers
# the result as its explorer meets it, so the order in which a face stores its
# edges and a solid its faces decides the tags.

# The curves of an operand's face as the explorer meets them. `S.listing` holds
# them for operands of the OpenCASCADE kernel. Without it a solid's face lists
# its wire's first edge and then the rest backwards, a sheet its chain.
function _brep_listed_curves(S,f)
    known=S.listing
    known!==nothing && haskey(known.listed,f.stag) && return known.listed[f.stag]
    out=Int[]
    for w in f.wires
        n=length(w)
        for q in (S.sheet ? (1:n) : Iterators.flatten((1:min(1,n),n:-1:2)))
            push!(out,S.ctags[w[q][1]])
        end
    end
    return unique!(out)
end

# The pieces of a face in OpenCASCADE's order, and for every cycle of theirs its
# directed arcs in the order the wire stores them.
#
# A face on which only its own edges were cut keeps their order, each edge's
# pieces in its place. Otherwise the face builder (BOPAlgo_BuilderFace) makes it
# anew. BOPAlgo_Builder::BuildSplitFaces hands it the face's edges in stored
# order, each one's pieces along it, then the edges of other operands that lie
# in the face (`rank` orders them) and the sections, each in both directions.
# The wire splitter collects them into blocks, level by level from the first
# vertex (BOPAlgo_WireSplitter::MakeConnexityBlocks; the edges of a box list
# their end first). A block that is one plain
# loop is stored as collected. In any other a path walk starts at each vertex in
# the block's vertex order, along each of its unused outgoing edges in turn. A
# loop closes on the cycle that edge starts, and is stored backwards from the
# edge that closes it. The pieces come in the order their outer loops close.
#
# `sections` are the sections on the face, `joined` curves that connect two of
# its loops, and `inner` tells whether other curves lie in it that bound nothing.
# `renewed(p)` tells whether two operands have a vertex at `p`: it is a new one,
# and so are the edges that end there. A new edge lists its start first, one that
# is whole (`span` gives the range of other operands' curves) as it did.
#
# Returns the pieces, `cycle => directed arcs` in the face's own orientation,
# whether the cycles run against it, and whether the face builder made them.
function _brep_face_orders(S,f,regions,arcs,cycles,tol;sections=(),joined=(),
                           inner::Bool=false,rank=curve->(0,0),renewed=p->false,
                           span=curve->nothing)
    bounding=length(arcs)
    arcs=isempty(joined) ? arcs : vcat(arcs,collect(joined))
    na=length(arcs)
    listed=_brep_listed_curves(S,f)
    place=Dict{Int,Int}(c=>k for (k,c) in enumerate(listed))
    edge_of=Dict{Int,Int}(S.ctags[e]=>e for w in f.wires for (e,_,_) in w)
    named(ar)=ar.key isa Tuple && ar.key[1]===:e && haskey(edge_of,ar.key[2])
    # the face's edge an arc is a piece of, and where; a piece shared with
    # another operand can have that one's name
    function home(ar)
        named(ar) && return edge_of[ar.key[2]],min(ar.key[3],ar.key[4])
        middle=_brep_pc_eval(ar.pc,(ar.t0+ar.t1)/2)
        for w in f.wires, (e,_,pc) in w
            ed=S.edges[e]
            _brep_pc_along(ar.pc,ar.t0,ar.t1,pc,ed.t0,ed.t1,tol) || continue
            t=_brep_pc_param(pc,middle,minmax(ed.t0,ed.t1)...,tol)
            t===nothing || return e,t
        end
        return 0,0.0
    end
    homes=home.(arcs)
    # The walk runs in the face's own orientation, which the cycles may oppose.
    winding=0.0
    isempty(f.wires) || for (e,sgn,pc) in f.wires[1]
        ed=S.edges[e]
        winding+=_brep_pc_arc_area(pc,sgn>0 ? ed.t0 : ed.t1,sgn>0 ? ed.t1 : ed.t0)
    end
    traced=0.0
    for r in regions
        a=_brep_cycle_area(arcs,cycles[r[1]])
        abs(a)>abs(traced) && (traced=a)
    end
    flip=winding!=0.0 && traced!=0.0 && (winding>0)!=(traced>0)
    natural=map(cycles) do cy
        flip ? [(k,!fwd) for (k,fwd) in Iterators.reverse(cy)] : [(k,fwd) for (k,fwd) in cy]
    end
    used=Dict{Tuple{Int,Bool},Int}(d=>c for r in regions for c in r for d in natural[c])
    # The input order. Contacts of edges split an edge before its crossings with
    # faces do; a piece split again leaves its place and its parts go to the end
    # (BOPDS_DS::UpdatePaveBlocks).
    early=Dict{Int,Vector{Float64}}()
    for s in sections, anchor in (s.anc0,s.anc1)
        (anchor===nothing || anchor.A===nothing || anchor.B===nothing) && continue
        hit=s.myside==1 ? anchor.A : anchor.B
        push!(get!(()->Float64[S.edges[hit[2]].t0,S.edges[hit[2]].t1],early,hit[2]),hit[3])
    end
    function entry(k)
        ar=arcs[k];e,t=homes[k]
        if e==0
            ar.key isa Tuple && ar.key[1]===:e || return (2,0,0,false,Float64(k))
            return (1,rank(ar.key[2])...,false,Float64(min(ar.key[3],ar.key[4])))
        end
        cuts=get(early,e,nothing)
        late=cuts!==nothing && length(cuts)>2 && named(ar) &&
            !all(t->any(u->abs(t-u)<=tol,cuts),(ar.key[3],ar.key[4]))
        return (0,get(place,S.ctags[e],0),0,late,Float64(t))
    end
    input=sort!(collect(1:na);by=entry)
    if !inner && all(h->h[1]!=0,homes)
        at=Dict{Int,Int}(k=>i for (i,k) in enumerate(input))
        stored=Dict{Int,Vector{Tuple{Int,Bool}}}(
            c=>sort(natural[c];by=d->at[d[1]]) for r in regions for c in r)
        return regions,stored,flip,false
    end
    # vertices, and each arc's two in the order its edge lists them. Ends are one
    # vertex at one place, and at one node of the wiring: a fitted section ends
    # its residual off the edge that it meets there.
    points=NTuple{3,Float64}[];same=Int[]
    scale=maximum(ar->maximum(abs,_brep_vertex_eval(ar.crv,ar.vt0)),arcs;init=1.0)
    found=_PointIndex{Int}(_point_index_cell(scale))
    first_of_all(i)=(while same[i]!=i;i=same[i];end;i)
    at_node=Dict{Int,Int}()
    function vertex(node,p)
        k=Ref(0)
        _point_index_near((_,i)->(k[]==0 || i<k[]) && (k[]=i),found,p,1e-7*max(1.0,maximum(abs,p)))
        if k[]==0
            push!(points,p);k[]=length(points);push!(same,k[]);_point_index_add!(found,p,k[])
        end
        i,j=minmax(first_of_all(get!(at_node,node,k[])),first_of_all(k[]))
        same[j]=i
        return k[]
    end
    own_ends=map(arcs) do ar
        lo,hi=minmax(ar.vt0,ar.vt1);a,b=ar.neg ? (ar.b,ar.a) : (ar.a,ar.b)
        vertex(a,_brep_vertex_eval(ar.crv,lo)),vertex(b,_brep_vertex_eval(ar.crv,hi))
    end
    ends=[first_of_all.(pair) for pair in own_ends]
    function lists_end_first(k)
        ar=arcs[k]
        ar.key isa Tuple && ar.key[1]===:e || return false
        curve=ar.key[2]
        range=named(ar) ? (ed=S.edges[edge_of[curve]];(ed.t0,ed.t1)) : span(curve)
        range===nothing && return false
        (S.listing!==nothing ? curve in S.listing.end_first :
            named(ar) && f.sg.occ===:plane && !S.sheet) || return false
        lo,hi=minmax(range...);a,b=minmax(ar.key[3],ar.key[4])
        reach=1e-9*max(1.0,abs(lo),abs(hi))
        return abs(a-lo)<=reach && abs(b-hi)<=reach &&
            !any(v->renewed(points[v]),ends[k])
    end
    edges=Tuple{Int,Bool}[];pairs=NTuple{2,Int}[]
    for k in input
        pair=lists_end_first(k) ? reverse(ends[k]) : ends[k]
        for d in ((k,!arcs[k].neg),(k,arcs[k].neg))
            haskey(used,d) || k>bounding || continue
            push!(edges,d);push!(pairs,pair)
        end
    end
    # blocks, level by level from each vertex not reached yet
    at_vertex=[Int[] for _ in points];vertices=Int[]
    for (j,pair) in enumerate(pairs), v in pair
        isempty(at_vertex[v]) && push!(vertices,v)
        j in at_vertex[v] || push!(at_vertex[v],j)
    end
    block=zeros(Int,length(edges));collected=Int[];blocks=0
    reached=falses(length(points))
    for v0 in vertices
        reached[v0] && continue
        reached[v0]=true;blocks+=1;level=Int[v0]
        while !isempty(level)
            following=Int[]
            for v in level, j in at_vertex[v]
                block[j]==0 || continue
                block[j]=blocks;push!(collected,j)
                for u in pairs[j]
                    reached[u] || (reached[u]=true;push!(following,u))
                end
            end
            level=following
        end
    end
    degree=zeros(Int,length(points))
    for pair in pairs, v in pair;degree[v]+=1;end
    plain=trues(blocks)
    for (j,pair) in enumerate(pairs)
        all(v->degree[v]==2,pair) || (plain[block[j]]=false)
    end
    # each block's vertices, and the edges at each of them, in level order
    order_of=zeros(Int,length(points));turn=Dict{NTuple{2,Int},Int}()
    met=0;count=zeros(Int,length(points))
    for j in collected, v in pairs[j]
        order_of[v]==0 && (order_of[v]=(met+=1))
        turn[(j,v)]=(count[v]+=1)
    end
    leaves((k,fwd))=(arcs[k].vt0<=arcs[k].vt1)==fwd ? ends[k][1] : ends[k][2]
    first_of=Dict{Int,NTuple{4,Int}}()      # cycle => (block, vertex, turn, entry)
    for (j,d) in enumerate(edges)
        c=get(used,d,0)
        c==0 && continue
        v=leaves(d);key=(block[j],order_of[v],turn[(j,v)],j)
        first_of[c]=min(key,get(first_of,c,key))
    end
    stored=Dict{Int,Vector{Tuple{Int,Bool}}}()
    for r in regions, c in r
        haskey(first_of,c) || (stored[c]=natural[c];continue)
        b,_,_,j=first_of[c]
        stored[c]=if plain[b]
            [edges[i] for i in collected if block[i]==b && get(used,edges[i],0)==c]
        else
            n=length(natural[c]);q=findfirst(==(edges[j]),natural[c])
            [natural[c][mod1(q-i,n)] for i in 1:n]
        end
    end
    nowhere=(typemax(Int),0,0,0)
    return sort(regions;by=r->get(first_of,r[1],nowhere)),stored,flip,true
end

# The arcs of a result face in the order its wires store them. `stored` holds
# their places; a face without them stores its first edge and then the rest
# backwards.
function _brep_stored_arcs(spec)
    return (w[p] for (k,w) in enumerate(spec.wires) for p in (haskey(spec,:stored) ?
        spec.stored[k] : Iterators.flatten((1:min(1,length(w)),length(w):-1:2))))
end

# For each of `n` operands the order in which OpenCASCADE meets the faces that
# build its split solids, as face => place: its own faces (each one's pieces in
# turn), then the faces of other operands inside it, walked breadth-first from the
# first one over shared edges, each face's edges in stored order. A split solid's
# shell starts at its first face in this order: the common piece of two
# overlapping boxes starts at the first box's z=1 piece, reached from its x=0 face
# through the z=1 face. `also` holds the place of an operand's face for which
# another operand's stands.
function _brep_block_ranks(faces,n::Int)
    own=[Tuple{Float64,Int}[] for _ in 1:n];inside=[Int[] for _ in 1:n]
    members=Dict{_BrepMask,Vector{Int}}()
    for (f,spec) in enumerate(faces)
        placed=Int[]
        get(spec,:oi,0)>0 && (push!(own[spec.oi],(Float64(f),f));push!(placed,spec.oi))
        for (i,place) in get(spec,:also,())
            i in placed || (push!(own[i],(Float64(place),f));push!(placed,i))
        end
        for (mask,_) in spec.uses, i in get!(()->findall(i->mask&_brep_bit(i)!=0,1:n),members,mask)
            i in placed || (push!(inside[i],f);push!(placed,i))
        end
    end
    beside=Dict{Any,Vector{Int}}()
    for (f,spec) in enumerate(faces), w in spec.wires, ar in w
        at=get!(Vector{Int},beside,ar.key)
        f in at || push!(at,f)
    end
    return map(1:n) do i
        faces_of=vcat(last.(sort!(own[i])),inside[i])
        turn=Dict{Int,Int}(f=>k for (k,f) in enumerate(faces_of))
        rank=Dict{Int,Int}();queue=Int[];next=Int[]
        for start in faces_of
            haskey(rank,start) && continue
            rank[start]=length(rank)+1;push!(queue,start)
            while !isempty(queue)
                for ar in _brep_stored_arcs(faces[popfirst!(queue)])
                    empty!(next)
                    for f in beside[ar.key]
                        haskey(turn,f) && !haskey(rank,f) && push!(next,f)
                    end
                    for f in sort!(next;by=f->turn[f])
                        rank[f]=length(rank)+1;push!(queue,f)
                    end
                end
            end
        end
        rank
    end
end

# The face order of a shell OpenCASCADE builds anew. Its shell splitter
# (BOPAlgo_ShellSplitter) grows a shell breadth-first from its first face,
# taking each face's neighbours in the stored order of its edges (the
# chain's first edge, then the rest backwards). Measured against Gmsh 4.15.2
# (`getBoundary(combined=false)` of fragmented slabs, cut, fused and
# fragmented boxes). Faces the walk does not reach keep their order after it.
function _brep_shell_bfs(cf::Vector{Int},kept)
    edges(fi)=(ar.key for ar in _brep_stored_arcs(kept[fi]))
    n=length(cf)
    n<=2 && return cf
    at=Dict{Any,Vector{Int}}()
    for (k,fi) in enumerate(cf), name in edges(fi)
        v=get!(Vector{Int},at,name)
        k in v || push!(v,k)
    end
    seen=falses(n)
    order=Int[]
    sizehint!(order,n)
    for s in 1:n
        seen[s] && continue
        seen[s]=true;push!(order,s)
        i=length(order)
        while i<=length(order)
            k=order[i];i+=1
            for name in edges(cf[k]), q in at[name]
                seen[q] && continue
                seen[q]=true;push!(order,q)
            end
        end
    end
    return cf[order]
end

# The faces of one result shell in OpenCASCADE's order. A solid the
# operation splits (or that holds another operand's faces) is rebuilt by
# its shell splitter: breadth-first from its first face in its owner's
# block order (`_brep_block_ranks`). A solid whose faces were only split or
# replaced keeps its source face order, each face's pieces in turn and a
# coincident wall owned by a lower operand where its own face was (Gmsh
# 4.15.2's compsolid.geo: two boxes touching on part of a face).
function _brep_shell_faces(cf::Vector{Int},kept,own::Int,draft::Bool,rank)
    if draft
        key(fi)=begin
            s=kept[fi]
            get(s,:oi,0)==own && return Float64(fi)
            for (i,p) in get(s,:also,())
                i==own && return Float64(p)
            end
            return Inf
        end
        return sort(cf;by=key)
    end
    k=argmin([get(rank,fi,typemax(Int)) for fi in cf])
    k==1 || (cf=vcat(cf[k:k],cf[1:k-1],cf[k+1:end]))
    return _brep_shell_bfs(cf,kept)
end

# Whether a piece of operand `own` is that operand's draft solid: its only
# piece, with no face of another operand inside it (only coincident walls
# that stand in for its own faces).
function _brep_piece_draft(comps,kept,own::Int,npieces_of_own::Int)
    npieces_of_own==1 || return false
    for cf in comps, fi in cf
        s=kept[fi]
        get(s,:oi,0)==own && continue
        any(t->t[1]==own,get(s,:also,())) || return false
    end
    return true
end

# A result face with its wires in the orientation of the face it comes from,
# each from the arc it stores first. Returns whether the uses of the face in
# shells turn with it: the normal of a plane is that of its wire, but a curved
# face keeps its own.
function _brep_in_own_sense(spec)
    haskey(spec,:stored) || return spec,false
    turned=spec.against;stored=Vector{Int}[]
    wires=map(zip(spec.wires,spec.stored)) do (w,places)
        n=length(w)
        turned && (w=[merge(ar,(fwd=!ar.fwd,)) for ar in Iterators.reverse(w)];places=n+1 .-places)
        start=places[1]
        push!(stored,mod1.(places.-start.+1,n))
        return circshift(w,1-start)
    end
    return merge(spec,(wires=wires,stored=stored,against=false)),
        turned && spec.sg.occ===:plane && !hasproperty(spec.sg,:patched)
end
