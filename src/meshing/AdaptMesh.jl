# ════════════════════════════════════════════════════════════════════════════════
# Native adaptive remeshing — AdaptMesh (`.geo`) and CLI batch mode `-4`.
#
# Bounded Coupez-style loop over the *current* simplex carrier:
#   per iteration  1. collapse short interior metric edges
#                  2. swap tetrahedra whose quality is below the threshold
#                  3. split over-long metric edges via `refine_to_size`
# Entity ownership travels on `seg_tag`/`tri_tag`/`tet_tag` (per-family entity
# tags). Boundary triangles and segments are embedded in the swap pass, so
# boundary topology, interfaces and entity ownership cannot change; refinement
# splits coincident lower-dimensional supports so the boundary stays conforming.
# Vertex relocation is disabled: every surviving node keeps its coordinates, so
# callers can recover provenance (and thereby entity/node bindings) exactly.
# ════════════════════════════════════════════════════════════════════════════════

@inline _adapt_ek(a::Int32,b::Int32)=a<=b ? (a,b) : (b,a)
@inline _adapt_ek(a,b)=_adapt_ek(Int32(a),Int32(b))

@inline function _adapt_gamma(coords,q)
    a=(coords[1,q[1]],coords[2,q[1]],coords[3,q[1]])
    b=(coords[1,q[2]],coords[2,q[2]],coords[3,q[2]])
    c=(coords[1,q[3]],coords[2,q[3]],coords[3,q[3]])
    d=(coords[1,q[4]],coords[2,q[4]],coords[3,q[4]])
    value,_=_gopt_gamma(a,b,c,d)
    return value
end

@inline function _adapt_signed_volume(coords,q)
    a=(coords[1,q[1]],coords[2,q[1]],coords[3,q[1]])
    b=(coords[1,q[2]],coords[2,q[2]],coords[3,q[2]])
    c=(coords[1,q[3]],coords[2,q[3]],coords[3,q[3]])
    d=(coords[1,q[4]],coords[2,q[4]],coords[3,q[4]])
    return tet_signed_volume(a,b,c,d)
end

# Unique edges of the live tetrahedra, in deterministic node order.
function _adapt_tet_edges(tets::Vector{NTuple{4,Int32}},dead)
    seen=Set{Tuple{Int32,Int32}}()
    @inbounds for t in eachindex(tets)
        dead[t] && continue
        q=tets[t]
        for (a,b) in ((q[1],q[2]),(q[1],q[3]),(q[1],q[4]),(q[2],q[3]),(q[2],q[4]),(q[3],q[4]))
            push!(seen,_adapt_ek(a,b))
        end
    end
    return seen
end

# On a validated tetrahedral complex a vertex is interior precisely when
# its link has no boundary edges. Each link edge represents a face through
# the vertex, incident to one or two tetrahedra. Check just the stars of
# short-edge candidates, reusing one set instead of indexing every face.
function _adapt_open_link!(link,tets,incident,v)
    empty!(link)
    for t in incident
        q=tets[t]
        for j in 2:4, i in 1:j-1
            (q[i]==v || q[j]==v) && continue
            e=_adapt_ek(q[i],q[j])
            e in link ? delete!(link,e) : push!(link,e)
        end
    end
    return !isempty(link)
end

"""
Interior edge collapse. Both endpoints must be referenced by tetrahedra only —
never by a boundary/interface segment or triangle — so boundary topology cannot
change. Every live tetrahedron incident to the removed endpoint must share one
region tag (upstream requires both endpoints to sit on volume entities of the
same region); the absorbed vertex keeps its position, cavity tets containing the
collapsed edge die, and all other cavity tets are re-pointed while keeping their
own tag. A collapse commits only when every re-pointed tetrahedron stays
strictly positively oriented and the post-collapse worst cavity quality is at
least `min(previous_worst, qmin)`. Returns the number of committed collapses.
"""
function _adapt_collapse_pass(m::Mesh,field,entities,vertices,ratio,qmin)
    tets=NTuple{4,Int32}[ntuple(k->m.tets[k,t],4) for t in axes(m.tets,2)]
    ttag=m.tet_tag
    dead=falses(length(tets))
    boundary=Set{Int32}()
    @inbounds for s in axes(m.segs,2)
        push!(boundary,m.segs[1,s]);push!(boundary,m.segs[2,s])
    end
    @inbounds for f in axes(m.tris,2), k in 1:3
        push!(boundary,m.tris[k,f])
    end
    # A nodal point constraint also survives in the interior of a region.
    if vertices!==nothing
        for v in eachindex(vertices)
            vertices[v]===nothing || push!(boundary,Int32(v))
        end
    end
    incidence=Dict{Int32,Vector{Int32}}()
    @inbounds for t in eachindex(tets), k in 1:4
        v=tets[t][k]
        incident=get!(() -> Int32[],incidence,v)
        if !isempty(incident) && ttag[first(incident)]!=ttag[t]
            push!(boundary,v)
        end
        push!(incident,Int32(t))
    end
    length(boundary)==size(m.coords,2) && return m,0
    # Deterministic candidate order: ascending metric length, then edge key.
    candidates=Tuple{Float64,Int32,Int32}[]
    checked=falses(size(m.coords,2))
    link=Set{Tuple{Int32,Int32}}()
    for (a,b) in _adapt_tet_edges(tets,dead)
        (a in boundary || b in boundary) && continue
        p=(m.coords[1,a],m.coords[2,a],m.coords[3,a])
        q=(m.coords[1,b],m.coords[2,b],m.coords[3,b])
        # Both endpoint stars now have the same single region tag. Evaluate
        # the field once per unique edge, regardless of the star's valence.
        context=entities===nothing ? nothing : entities[ttag[first(incidence[b])]]
        best=metric_edge_length(field,p,q;entity=context)
        best<ratio || continue
        for v in (a,b)
            checked[v] && continue
            _adapt_open_link!(link,tets,incidence[v],v) && push!(boundary,v)
            checked[v]=true
        end
        (a in boundary || b in boundary) && continue
        push!(candidates,(best,a,b))
    end
    sort!(candidates)
    collapsed=0
    for (_,left,right) in candidates
        # `b` folds into `a`. Survivor choice is deterministic (smaller index
        # absorbs) so repeated runs reproduce.
        a,b=minmax(left,right)
        haskey(incidence,a) || continue            # `a` was itself collapsed away
        ts=[t for t in get(incidence,b,Int32[]) if !dead[t] && b in tets[t]]
        isempty(ts) && continue
        tag=ttag[ts[1]]
        all(t->ttag[t]==tag,ts) || continue
        worst_old=minimum(t->_adapt_gamma(m.coords,tets[t]),ts)
        survive=NTuple{4,Int32}[];dies=Int32[]
        ok=true
        for t in ts
            q=tets[t]
            if a in q
                push!(dies,t)                     # degenerates to a face — dies
            else
                nq=ntuple(k->q[k]==b ? a : q[k],4)
                _adapt_signed_volume(m.coords,nq)>0 || (ok=false;break)
                worst=_adapt_gamma(m.coords,nq)
                worst+1e-12<min(worst_old,qmin) && (ok=false;break)
                push!(survive,nq)
            end
        end
        ok || continue
        0<length(dies)<length(ts) || continue    # stale edge or entire star
        si=1
        for t in ts
            if t in dies || (a in tets[t] && b in tets[t])
                dead[t]=true
            else
                tets[t]=survive[si];si+=1
                push!(incidence[a],t)
            end
        end
        delete!(incidence,b)
        collapsed+=1
    end
    collapsed==0 && return m,0
    keep=[t for t in eachindex(tets) if !dead[t]]
    M=Matrix{Int32}(undef,4,length(keep));tags=Vector{Int32}(undef,length(keep))
    @inbounds for (j,t) in enumerate(keep)
        q=tets[t];M[1,j],M[2,j],M[3,j],M[4,j]=q[1],q[2],q[3],q[4];tags[j]=ttag[t]
    end
    out=Mesh(m.coords;segs=m.segs,tris=m.tris,tets=M,
        seg_tag=m.seg_tag,tri_tag=m.tri_tag,tet_tag=tags)
    diag=validate(out)
    diag.ok || return m,0                      # stay safe: never emit an invalid mesh
    return out,collapsed
end

# Remove nodes that no cell references (collapse orphans). Segments/triangles
# cannot reference collapsed interior nodes, but dead cells of any family are
# dropped and node indices compacted for a clean downstream bind.
function _adapt_compact(m::Mesh,vertices)
    used=falses(size(m.coords,2))
    @inbounds for t in axes(m.tets,2), k in 1:4;used[m.tets[k,t]]=true;end
    @inbounds for f in axes(m.tris,2), k in 1:3;used[m.tris[k,f]]=true;end
    @inbounds for s in axes(m.segs,2), k in 1:2;used[m.segs[k,s]]=true;end
    if vertices!==nothing
        for i in eachindex(vertices)
            vertices[i]===nothing || (used[i]=true)
        end
    end
    all(used) && return m
    vertices===nothing || keepat!(vertices,used)
    nid=zeros(Int32,length(used));nv=0
    @inbounds for i in eachindex(used);used[i] && (nid[i]=(nv+=1));end
    coords=Matrix{Float64}(undef,3,nv)
    @inbounds for i in eachindex(used)
        used[i] || continue
        coords[1,nid[i]]=m.coords[1,i];coords[2,nid[i]]=m.coords[2,i];coords[3,nid[i]]=m.coords[3,i]
    end
    remap(cells)=map(v->nid[v],cells)
    Mesh(coords;segs=remap(m.segs),tris=remap(m.tris),tets=remap(m.tets),
        seg_tag=m.seg_tag,tri_tag=m.tri_tag,tet_tag=m.tet_tag)
end

@inline _adapt_face_key(a,b,c)=_sorted_face3(a,b,c)

# The optimizer gives new cells the first cavity's tag. An interface can
# be represented solely by differing tet tags, without stored triangles.
function _adapt_protect_interfaces!(edges,m)
    allequal(m.tet_tag) && return
    owner=Dict{Tuple{Int32,Int32},Int32}()
    for t in axes(m.tets,2), j in 2:4, i in 1:j-1
        e=_adapt_ek(m.tets[i,t],m.tets[j,t])
        get!(owner,e,m.tet_tag[t])==m.tet_tag[t] || push!(edges,e)
    end
end

include("AdaptTriangles.jl")

"""
`adapt_mesh(mesh, field; ...) -> (mesh, stats)`

Coupez-style adaptive remeshing of the current simplex mesh against a size /
metric field. The mesh's `seg_tag`/`tri_tag`/`tet_tag` carry per-dimension
entity tags: they are propagated through splits, retained by swaps and collapse,
and select per-entity field contexts when `entity_resolver` is supplied (same
resolver contract as [`refine_to_size`](@ref)). The loop is bounded by `niter`
and terminates early once a full pass makes no change.

On a planar triangle mesh, short interior edges can collapse without moving
boundary or interface vertices. Conforming metric refinement then splits
shared edges and their segments. Nonplanar triangles receive refinement only.

Guarantees: boundary segments/triangles stay conforming (refinement splits the
coincident supports, collapse never touches a boundary-referenced vertex, and
all boundary cells are embedded in the swap pass); every emitted tetrahedron is
positively oriented (`validate`d); tags are conservative (children inherit the
parent tag). With `strict=false` (default) edges that cannot be split to
Float64 resolution remain unsplit and are counted in `stats.unresolved_edges`
rather than throwing; `strict=true` propagates the `refine_to_size` diagnostic.

`collapse_ratio` collapses interior edges whose metric length is below it;
`quality_threshold` drives the swap pass (upstream `qMin`-style gamma);
`collapse_quality_floor` bounds how much a collapse may degrade the local worst
quality (`sliverLimit`-style).
"""
adapt_mesh(m::Mesh,field::AbstractSizeField;kwargs...)=
    _adapt_mesh(m,opaque_field(field);kwargs...)

function _adapt_mesh(m::Mesh,field::AbstractSizeField;
        entity_resolver=nothing,vertex_entities=nothing,
        niter::Integer=10,collapse_ratio::Real=0.4,
        quality_threshold::Real=0.3,collapse_quality_floor::Real=0.2,
        strict::Bool=false,max_nodes=PIPELINE_DEFAULT_MAX_NODES,
        max_tets=PIPELINE_DEFAULT_MAX_TETS,
        max_triangles=_DEFAULT_REFINE_MAX_TRIANGLES,
        caller::AbstractString="adapt_mesh")
    isempty(m.tets) && isempty(m.tris) && throw(ArgumentError(
        "$caller: adaptive remeshing requires triangles or tetrahedra"))
    0<collapse_ratio<1 || throw(ArgumentError(
        "$caller: collapse_ratio must lie in (0,1), got $collapse_ratio"))
    !(niter isa Bool) && 0<=niter<=typemax(Int) ||
        throw(ArgumentError("$caller: niter must be a non-negative integer"))
    0<=quality_threshold<=1 && 0<=collapse_quality_floor<=1 || throw(ArgumentError(
        "$caller: quality thresholds must be in [0,1]"))
    max_nodes=_refine_limit3(max_nodes,"max_nodes";minimum=1)
    max_tets=_refine_limit3(max_tets,"max_tets")
    max_triangles=_refine_limit3(max_triangles,"max_triangles")
    # Reject oversize inputs before allocating for validation or collapse.
    # A zero-iteration pass never reaches the refinement checks.
    size(m.coords,2)<=max_nodes || throw(ArgumentError("$caller: input mesh exceeds max_nodes=$max_nodes"))
    size(m.tris,2)<=max_triangles || throw(ArgumentError("$caller: input mesh exceeds max_triangles=$max_triangles"))
    size(m.tets,2)<=max_tets || throw(ArgumentError("$caller: input mesh exceeds max_tets=$max_tets"))
    diag=validate(m)
    diag.ok || throw(ArgumentError(
        "$caller: input mesh is invalid — "*join(diag.messages,"; ")))
    vertices=_mesh3_vertex_entities(m,vertex_entities,caller)
    entities=(_mesh3_tag_entities(m.seg_tag,entity_resolver,1,caller;required=false),
              _mesh3_tag_entities(m.tri_tag,entity_resolver,2,caller;required=isempty(m.tets)),
              _mesh3_tag_entities(m.tet_tag,entity_resolver,3,caller;required=true))
    if isempty(m.tets)
        return _adapt_triangles(m,field,entities,vertices,niter,
            Float64(collapse_ratio),Float64(collapse_quality_floor),
            max_nodes,max_triangles,strict,caller)
    end
    embedded_faces=Set{NTuple{3,Int32}}()
    embedded_edges=Set{Tuple{Int32,Int32}}()
    mesh=m;splits=0;collapses=0;swaps=0;iterations=0;refined_stable=false
    for iteration in 1:Int(niter)
        changed=false;iterations=iteration
        # 1. collapse short interior metric edges
        mesh,ncollapse=_adapt_collapse_pass(mesh,field,entities[3],vertices,
            Float64(collapse_ratio),Float64(collapse_quality_floor))
        collapses+=ncollapse;changed|=ncollapse>0
        ncollapse==0 || (mesh=_adapt_compact(mesh,vertices))
        # 2. quality-driven edge swaps (boundary cells embedded/frozen)
        # Both compaction and refinement can change the protected node indices.
        empty!(embedded_faces);empty!(embedded_edges)
        for f in axes(mesh.tris,2)
            push!(embedded_faces,_adapt_face_key(mesh.tris[1,f],mesh.tris[2,f],mesh.tris[3,f]))
        end
        for s in axes(mesh.segs,2)
            push!(embedded_edges,_adapt_ek(mesh.segs[1,s],mesh.segs[2,s]))
        end
        _adapt_protect_interfaces!(embedded_edges,mesh)
        result=_gmsh_optimize_tetrahedra(mesh;
            embedded_faces=embedded_faces,embedded_edges=embedded_edges,
            relocate=false,threshold=Float64(quality_threshold),positive=true)
        nswap=result.edge_swaps
        nswap>0 && (mesh=result.mesh;swaps+=nswap;changed=true)
        # 3. split over-long metric edges. The field-evaluation pass is the
        # expensive step; when the previous refine was already a no-op and this
        # round's collapse/swap changed nothing, the mesh is unchanged since
        # that refine — another one cannot move anything either.
        if refined_stable && !changed
            break
        end
        refined=refine_to_size(mesh,field;
            entity_resolver=entity_resolver,vertex_entities=vertices,
            max_nodes,max_tets,max_triangles,best_effort=!strict)
        if vertices!==nothing
            append!(vertices,Iterators.repeated(nothing,size(refined.coords,2)-length(vertices)))
        end
        moved=(size(refined.coords,2)!=size(mesh.coords,2) ||
               size(refined.tets,2)!=size(mesh.tets,2))
        moved && (splits+=1;changed=true)
        refined_stable=!moved
        mesh=refined
        changed || break
    end
    # Certify the metric postcondition on the emitted mesh. `refine_to_size`
    # guarantees it under `strict`; in best-effort mode residual violators are
    # counted and reported.
    unresolved=0
    if !strict || niter==0
        scores=_adapt_scores(mesh,field,entities,vertices)
        unresolved=count(>(1+1e-9),values(scores))
    end
    diag=validate(mesh)
    diag.ok || throw(ErrorException(
        "$caller: adaptive remeshing produced an invalid mesh — " *
        join(diag.messages,"; ")))
    return mesh,(iterations=iterations,splits=splits,collapses=collapses,
        swaps=swaps,unresolved_edges=unresolved)
end
