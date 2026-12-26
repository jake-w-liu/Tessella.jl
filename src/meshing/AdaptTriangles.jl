# Shared metric certification and conforming refinement for triangle meshes.
# For each top-dimensional edge, take the maximum over incident entities
# and classified lower-dimensional supports, as in refine_to_size.
@inline _adapt_point(m,v)=(m.coords[1,v],m.coords[2,v],m.coords[3,v])
const _AdaptEdge=Tuple{Int32,Int32}

function _adapt_scores(m,field,entities,vertices)
    scores=Dict{_AdaptEdge,Float64}()
    seen=Set{Tuple{Int32,Int32,Int32}}()
    dim=isempty(m.tets) ? 2 : 3
    sizehint!(scores,dim==2 ? size(m.tris,2) : size(m.tets,2))
    for d in dim:-1:1
        cells,tags=d==3 ? (m.tets,m.tet_tag) :
                   d==2 ? (m.tris,m.tri_tag) : (m.segs,m.seg_tag)
        contexts=entities[d]
        d<dim && contexts===nothing && vertices===nothing && continue
        empty!(seen)
        for t in axes(cells,2)
            tag=contexts===nothing ? Int32(0) : tags[t]
            context=contexts===nothing ? nothing : contexts[tag]
            for j in 2:d+1, i in 1:j-1
                a,b=e=_adapt_ek(cells[i,t],cells[j,t])
                d<dim && !haskey(scores,e) && continue
                if d==dim && contexts===nothing
                    # Without an entity resolver, each top-dimensional
                    # edge has just one score. Its presence in scores
                    # already records that we evaluated it.
                    haskey(scores,e) && continue
                else
                    key=(a,b,tag)
                    key in seen && continue
                    push!(seen,key)
                end
                p=_adapt_point(m,a);q=_adapt_point(m,b)
                score=get(scores,e,0.0)
                if d==dim || context!==nothing
                    score=max(score,metric_edge_length(field,p,q;entity=context))
                end
                if d<3 && vertices!==nothing
                    for (v,x,y) in ((a,p,q),(b,q,p))
                        owner=vertices[v]
                        owner===nothing && continue
                        dir=y.-x
                        score=max(score,hypot(dir...)/directional_size(field,x,dir;entity=owner))
                    end
                end
                scores[e]=score
            end
        end
    end
    return scores
end

# Check each parent in its own projection, even on a folded surface. A
# rounded midpoint can lie across the opposite edge of a thin triangle.
# The floating normal only selects a projection. Exact signs decide whether
# the child preserves the winding, with other axes as a cancellation fallback.
@inline function _adapt_tri_projection(a,b,c)
    u=b.-a;v=c.-a
    w=(u[2]*v[3]-u[3]*v[2],u[3]*v[1]-u[1]*v[3],u[1]*v[2]-u[2]*v[1])
    k=argmax(abs.(w))
    for _ in 1:3
        i=k==3 ? 1 : k+1
        j=i==3 ? 1 : i+1
        s=orient2((a[i],a[j]),(b[i],b[j]),(c[i],c[j]))
        s!=0 && return (i,j,s)
        k=i
    end
    throw(ArgumentError("adapt_mesh: degenerate parent triangle"))
end

@inline function _adapt_tri_winding(coords,tris,t,projection)
    i,j,s=projection
    p(k)=(coords[i,tris[k,t]],coords[j,tris[k,t]])
    return orient2(p(1),p(2),p(3))==s
end

function _adapt_split_tris(m,marks,max_nodes,max_triangles,caller,strict=true)
    rejected=Set{_AdaptEdge}()
    while !isempty(marks)
        mesh=_adapt_try_split_tris(m,marks,max_nodes,max_triangles,caller,strict,rejected)
        isempty(rejected) && return mesh
        # Withdraw a rejected split on both sides and on every coincident
        # segment. The reduced pattern may choose a different diagonal, so
        # check it again. Each retry removes at least one marked edge.
        for e in rejected
            delete!(marks,e)
        end
        for (i,e) in enumerate(sort!(collect(keys(marks))))
            marks[e]=size(m.coords,2)+i
        end
        empty!(rejected)
    end
    return m
end

# Bisect every marked edge once across the whole mesh. For a two-edge
# split choose the shorter diagonal of the remaining quadrilateral.
function _adapt_try_split_tris(m,marks,max_nodes,max_triangles,caller,strict,rejected)
    nv=size(m.coords,2)
    nv+length(marks)<=max_nodes || throw(ArgumentError(
        "$caller: refinement would exceed max_nodes=$max_nodes"))
    count=size(m.tris,2)
    for t in eachcol(m.tris)
        count+=haskey(marks,_adapt_ek(t[1],t[2]))+
               haskey(marks,_adapt_ek(t[2],t[3]))+
               haskey(marks,_adapt_ek(t[3],t[1]))
    end
    count<=max_triangles || throw(ArgumentError(
        "$caller: refinement would exceed max_triangles=$max_triangles"))
    coords=Matrix{Float64}(undef,3,nv+length(marks))
    copyto!(coords,m.coords)
    for ((a,b),mid) in marks
        for k in 1:3
            coords[k,mid]=m.coords[k,a]*0.5+m.coords[k,b]*0.5
        end
    end
    tris=Matrix{Int32}(undef,3,count);tags=Vector{Int32}(undef,count)
    function emit(i,a,b,c,tag)
        tris[1,i]=a;tris[2,i]=b;tris[3,i]=c
        tags[i]=tag
        return i+1
    end
    len(a,b)=hypot(coords[1,a]-coords[1,b],coords[2,a]-coords[2,b],coords[3,a]-coords[3,b])
    i=1
    for t in axes(m.tris,2)
        a,b,c=m.tris[1,t],m.tris[2,t],m.tris[3,t]
        x=get(marks,_adapt_ek(a,b),Int32(0))
        y=get(marks,_adapt_ek(b,c),Int32(0))
        z=get(marks,_adapt_ek(c,a),Int32(0))
        tag=m.tri_tag[t]
        if x==0 && y==0 && z==0
            i=emit(i,a,b,c,tag)
            continue
        end
        start=i
        if x!=0 && y!=0 && z!=0
            i=emit(i,a,x,z,tag)
            i=emit(i,b,y,x,tag)
            i=emit(i,c,z,y,tag)
            i=emit(i,x,y,z,tag)
        else
            # Rotate the marked edge after an unmarked one to slot x.
            if y!=0 && x==0
                a,b,c=b,c,a;x,y,z=y,z,x
            elseif z!=0 && y==0
                a,b,c=c,a,b;x,y,z=z,x,y
            end
            if y==0
                i=emit(i,a,x,c,tag)
                i=emit(i,x,b,c,tag)
            else
                i=emit(i,b,y,x,tag)
                if len(a,y)<=len(c,x)
                    i=emit(i,a,x,y,tag)
                    i=emit(i,a,y,c,tag)
                else
                    i=emit(i,a,x,c,tag)
                    i=emit(i,x,y,c,tag)
                end
            end
        end
        projection=_adapt_tri_projection(_adapt_point(m,a),_adapt_point(m,b),_adapt_point(m,c))
        for child in start:i-1
            _adapt_tri_winding(coords,tris,child,projection) && continue
            strict && throw(ArgumentError(
                "$caller: rounded midpoint would flatten or invert triangle $t"))
            x!=0 && push!(rejected,_adapt_ek(a,b))
            y!=0 && push!(rejected,_adapt_ek(b,c))
            z!=0 && push!(rejected,_adapt_ek(c,a))
            break
        end
    end
    isempty(rejected) || return nothing
    ns=size(m.segs,2)+sum(s->haskey(marks,_adapt_ek(m.segs[1,s],m.segs[2,s])),
                            axes(m.segs,2);init=0)
    segs=Matrix{Int32}(undef,2,ns);st=Vector{Int32}(undef,ns)
    j=1
    for s in axes(m.segs,2)
        a,b=m.segs[1,s],m.segs[2,s]
        mid=get(marks,_adapt_ek(a,b),Int32(0))
        if mid!=0
            segs[1,j]=a;segs[2,j]=mid;st[j]=m.seg_tag[s];j+=1
            a=mid
        end
        segs[1,j]=a;segs[2,j]=b;st[j]=m.seg_tag[s];j+=1
    end
    return Mesh(coords;segs,tris,seg_tag=st,tri_tag=tags)
end

using ..MeshElementQuality: _triangle_quality

# Collapse is a planar operation. Refinement still works on faceted surfaces
# but removing a vertex on a fold would change the represented geometry.
# The normal spans the mesh: the vertex farthest from the first one, then the
# vertex farthest from that line. A normal of one small triangle tilts by the
# coordinate rounding over its edge length, which a tilted plane far from the
# origin or a tiny first triangle turned into a reported fold. The tolerance
# bounds that rounding, of the normal and of every coordinate.
function _adapt_plane_axes(m)
    a=_adapt_point(m,m.tris[1,1])
    b=a;far=0.0;scale=maximum(abs,a)
    for node in m.tris
        x=_adapt_point(m,node)
        scale=max(scale,maximum(abs,x))
        d=hypot((x.-a)...)
        d>far && (far=d;b=x)
    end
    u=b.-a;w=(0.0,0.0,0.0);mag=0.0
    for node in m.tris
        v=_adapt_point(m,node).-a
        z=(u[2]*v[3]-u[3]*v[2],u[3]*v[1]-u[1]*v[3],u[1]*v[2]-u[2]*v[1])
        s=hypot(z...)
        s>mag && (mag=s;w=z)
    end
    0<mag<Inf || return nothing
    n=w./mag
    width=mag/far                       # distance of the third vertex from the line
    slope=128*(eps(scale)+eps(far))/width
    for node in m.tris
        p=_adapt_point(m,node).-a
        abs(n[1]*p[1]+n[2]*p[2]+n[3]*p[3])<=128eps(scale)+slope*hypot(p...) ||
            return nothing
    end
    k=argmax(abs.(n))
    return mod1(k+1,3),mod1(k+2,3)
end

@inline function _adapt_tri_sign(m,q,axes)
    p(i)=(m.coords[axes[1],i],m.coords[axes[2],i])
    return orient2(p(q[1]),p(q[2]),p(q[3]))
end

@inline _adapt_tri_gamma(m,q)=_triangle_quality("gamma",
    _adapt_point(m,q[1]),_adapt_point(m,q[2]),_adapt_point(m,q[3]))

# A legal contraction merges two interior vertex links along exactly two
# common neighbors. Protect the worst local quality and test orientations in
# the dominant coordinate plane with the exact sign predicate.
function _adapt_tri_can_collapse(m,stars,src,dst,plane,qmin,neighbors,guard=nothing)
    empty!(neighbors)
    for t in stars[dst], k in 1:3
        v=m.tris[k,t]
        (v==src || v==dst) || push!(neighbors,v)
    end
    shared=0
    for t in stars[src]
        tri=ntuple(i->m.tris[i,t],3)
        dst in tri || continue
        shared+=1
        for v in tri
            delete!(neighbors,v)
        end
    end
    shared==2 || return false
    rate(tri,t)=guard===nothing ? _adapt_tri_gamma(m,tri) : guard.quality(dst,tri,m.tri_tag[t])
    old=1.0;new=1.0
    for t in stars[src]
        tri=ntuple(i->m.tris[i,t],3)
        old=min(old,rate(tri,t))
        dst in tri && continue
        for v in tri
            v in neighbors && return false
        end
        replacement=ntuple(i->tri[i]==src ? dst : tri[i],3)
        s=_adapt_tri_sign(m,tri,plane)
        s!=0 && _adapt_tri_sign(m,replacement,plane)==s || return false
        if guard!==nothing
            for v in tri
                v==src || guard.length(dst,v,m.tri_tag[t]) || return false
            end
        end
        new=min(new,rate(replacement,t))
    end
    return new+1e-12>=min(qmin,old)
end

# After refinement, a collapse must not create an edge above the target,
# and it rates the star in the metric at the surviving vertex: a stretched
# target makes the Euclidean quality of a sound anisotropic star small.
function _adapt_length_guard(m,field,entities,vertices)
    contexts=entities[2]
    function length(a,b,tag)
        p=_adapt_point(m,a);q=_adapt_point(m,b)
        context=contexts===nothing ? nothing : contexts[tag]
        metric_edge_length(field,p,q;entity=context)<=1 || return false
        vertices===nothing && return true
        for (v,x,y) in ((a,p,q),(b,q,p))
            owner=vertices[v]
            owner===nothing && continue
            dir=y.-x
            hypot(dir...)<=directional_size(field,x,dir;entity=owner) || return false
        end
        return true
    end
    function quality(at,tri,tag)
        x=_adapt_point(m,at)
        context=contexts===nothing ? nothing : contexts[tag]
        len(u,v)=(d=_adapt_point(m,v).-_adapt_point(m,u);
                  hypot(d...)/directional_size(field,x,d;entity=context))
        return _adapt_metric_quality(len(tri[1],tri[2]),len(tri[2],tri[3]),len(tri[3],tri[1]))
    end
    return (;length,quality)
end

function _adapt_tri_collapse(m,scores,vertices,ratio,qmin;guard=nothing)
    short=sort!([(score,e) for (e,score) in scores if score<ratio])
    isempty(short) && return m,0
    plane=_adapt_plane_axes(m)
    plane===nothing && return m,0
    nv=size(m.coords,2)
    locked=falses(nv)
    for v in m.segs
        locked[v]=true
    end
    for (a,b) in first(boundary_edges(m.tris))
        locked[a]=locked[b]=true
    end
    if vertices!==nothing
        for v in eachindex(vertices)
            vertices[v]===nothing || (locked[v]=true)
        end
    end
    stars=[Int32[] for _ in 1:nv]
    for t in axes(m.tris,2), k in 1:3
        v=m.tris[k,t]
        ts=stars[v]
        !isempty(ts) && m.tri_tag[first(ts)]!=m.tri_tag[t] && (locked[v]=true)
        push!(ts,Int32(t))
    end
    target=collect(Int32,1:nv)
    keep=trues(size(m.tris,2))
    neighbors=Set{Int32}()
    collapsed=0
    for (_,edge) in short
        a,b=edge
        (locked[a] || locked[b]) && continue
        for (src,dst) in ((b,a),(a,b))
            _adapt_tri_can_collapse(m,stars,src,dst,plane,qmin,neighbors,
                guard===nothing ? nothing : guard(m)) || continue
            target[src]=dst
            # Batch disjoint stars. All decisions refer to the original
            # connectivity, even when neighboring candidates share a vertex.
            for v in (src,dst), t in stars[v], k in 1:3
                locked[m.tris[k,t]]=true
            end
            for t in stars[src]
                dst in view(m.tris,:,t) && (keep[t]=false)
            end
            collapsed+=1
            break
        end
    end
    collapsed==0 && return m,0
    result=Mesh(m.coords;segs=m.segs,seg_tag=m.seg_tag,
        tris=target[m.tris[:,keep]],tri_tag=m.tri_tag[keep])
    validate(result).ok || return m,0
    return _adapt_compact(result,vertices),collapsed
end

# Triangle quality from three edge lengths (Heron); zero when degenerate.
@inline function _adapt_metric_quality(a,b,c)
    s=(a+b+c)*(-a+b+c)*(a-b+c)*(a+b-c)
    s>0 || return 0.0
    return sqrt(3*s)/(a*a+b*b+c*c)
end

# Edge flips in the metric. Bisection alone refines a stretched target by
# cascading needles across the transition. Swap the diagonal of two
# triangles when it raises their worst quality. Measure all four candidate
# triangles in one metric, sampled at the quadrilateral centroid: lengths
# integrated edge by edge may violate the triangle inequality on a graded
# field and rate a sound triangle as degenerate, inviting a sliver.
# Segments, the outer boundary and interfaces between owners stay fixed;
# the exact orientation predicate in the mesh plane rejects nonconvex
# quadrilaterals.
function _adapt_tri_flip(m,field,entities,sweeps::Int=8)
    plane=_adapt_plane_axes(m)
    plane===nothing && return m,0
    tris=copy(m.tris)
    fixed=Set{_AdaptEdge}(_adapt_ek(m.segs[1,s],m.segs[2,s]) for s in axes(m.segs,2))
    contexts=entities[2]
    orient(a,b,c)=_adapt_tri_sign(m,(a,b,c),plane)
    function quality(at,a,b,c,context)
        len(u,v)=(d=_adapt_point(m,v).-_adapt_point(m,u);
                  hypot(d...)/directional_size(field,at,d;entity=context))
        return _adapt_metric_quality(len(a,b),len(b,c),len(c,a))
    end
    flips=0
    for _ in 1:sweeps
        # Edge → incident (triangle, local opposite vertex) for this sweep.
        incident=Dict{_AdaptEdge,Vector{Tuple{Int32,Int}}}()
        for t in axes(tris,2), k in 1:3
            e=_adapt_ek(tris[mod1(k+1,3),t],tris[mod1(k+2,3),t])
            push!(get!(Vector{Tuple{Int32,Int}},incident,e),(Int32(t),k))
        end
        touched=falses(size(tris,2))
        done=0
        for e in sort!(collect(keys(incident)))
            hits=incident[e]
            length(hits)==2 && !(e in fixed) || continue
            (t1,k1),(t2,k2)=hits
            (touched[t1] || touched[t2]) && continue
            tag=m.tri_tag[t1]
            tag==m.tri_tag[t2] || continue
            # t1 = (c, a, b) and t2 = (d, b, a) share the edge a-b.
            c=tris[k1,t1];a=tris[mod1(k1+1,3),t1];b=tris[mod1(k1+2,3),t1]
            d=tris[k2,t2]
            tris[mod1(k2+1,3),t2]==b && tris[mod1(k2+2,3),t2]==a || continue
            s=orient(c,a,b)
            s!=0 && orient(c,a,d)==s && orient(d,b,c)==s || continue
            context=contexts===nothing ? nothing : contexts[tag]
            at=(_adapt_point(m,a).+_adapt_point(m,b).+_adapt_point(m,c).+_adapt_point(m,d))./4
            old=min(quality(at,c,a,b,context),quality(at,d,b,a,context))
            new=min(quality(at,c,a,d,context),quality(at,d,b,c,context))
            new>old*(1+1e-3)+1e-12 || continue
            tris[1,t1],tris[2,t1],tris[3,t1]=c,a,d
            tris[1,t2],tris[2,t2],tris[3,t2]=d,b,c
            touched[t1]=touched[t2]=true
            done+=1
        end
        flips+=done
        done==0 && break
    end
    flips==0 && return m,0
    result=Mesh(m.coords;segs=m.segs,seg_tag=m.seg_tag,tris,tri_tag=m.tri_tag)
    validate(result).ok || return m,0
    return result,flips
end

const _ADAPT_TRI_MAX_PASSES=200
const _ADAPT_TRI_MAX_COARSEN=32

# Bisect every edge above the target, then flip. Each pass at least
# halves the marked edges; a bounded number of passes keeps a target
# below Float64 resolution from growing the mesh without end. Returns the
# mesh, its scores and the numbers of passes and flips.
function _adapt_tri_refine(mesh,scores,field,entities,vertices,
                           max_nodes,max_triangles,strict,caller)
    splits=0;flips=0
    for _ in 1:_ADAPT_TRI_MAX_PASSES
        marks=Dict{_AdaptEdge,Int32}()
        nv=size(mesh.coords,2)
        for e in sort!([edge for (edge,score) in scores if score>1+1e-9])
            p=_adapt_point(mesh,e[1]);q=_adapt_point(mesh,e[2])
            mid=p.*0.5.+q.*0.5
            if mid==p || mid==q
                strict && throw(ArgumentError("$caller: no representable midpoint for edge $e"))
                continue
            end
            nv+length(marks)<max_nodes || throw(ArgumentError(
                "$caller: refinement would exceed max_nodes=$max_nodes"))
            marks[e]=Int32(nv+length(marks)+1)
        end
        isempty(marks) && break
        mesh=_adapt_split_tris(mesh,marks,max_nodes,max_triangles,caller,strict)
        isempty(marks) && break
        if vertices!==nothing
            append!(vertices,Iterators.repeated(nothing,length(marks)))
        end
        splits+=1
        mesh,swapped=_adapt_tri_flip(mesh,field,entities)
        flips+=swapped
        scores=_adapt_scores(mesh,field,entities,vertices)
    end
    return mesh,scores,splits,flips
end

function _adapt_triangles(m,field,entities,vertices,niter,ratio,qmin,
                          max_nodes,max_triangles,strict,caller)
    mesh=m;splits=0;collapses=0;iterations=0;flips=0
    scores=_adapt_scores(mesh,field,entities,vertices)
    # Coarsen before refining to avoid repeatedly contracting and bisecting
    # the same star in an anisotropic region. The final conforming pass,
    # like refine_to_size in 3-D, handles newly introduced long edges.
    for iteration in 1:Int(niter)
        iterations=iteration
        mesh,done=_adapt_tri_collapse(mesh,scores,vertices,ratio,qmin)
        done==0 && break
        collapses+=done
        mesh,swapped=_adapt_tri_flip(mesh,field,entities)
        flips+=swapped
        scores=_adapt_scores(mesh,field,entities,vertices)
    end
    if niter>0
        mesh,scores,added,swapped=_adapt_tri_refine(mesh,scores,field,entities,vertices,
            max_nodes,max_triangles,strict,caller)
        splits+=added;flips+=swapped
    end
    # Bisection halves edges and overshoots: most refined edges end far below
    # unit metric length. Coarsen again where every new edge stays within the
    # target, then flip; refine whatever a flip left above it. Each round
    # contracts disjoint stars only, so run until none remains (bounded).
    for _ in 1:(niter>0 ? _ADAPT_TRI_MAX_COARSEN : 0)
        mesh,done=_adapt_tri_collapse(mesh,scores,vertices,max(ratio,inv(sqrt(2))),qmin;
            guard=current->_adapt_length_guard(current,field,entities,vertices))
        done==0 && break
        collapses+=done
        mesh,swapped=_adapt_tri_flip(mesh,field,entities)
        flips+=swapped
        scores=_adapt_scores(mesh,field,entities,vertices)
        any(>(1+1e-9),values(scores)) || continue
        mesh,scores,added,swapped=_adapt_tri_refine(mesh,scores,field,entities,vertices,
            max_nodes,max_triangles,strict,caller)
        splits+=added;flips+=swapped
    end
    diag=validate(mesh)
    diag.ok || throw(ArgumentError(
        "$caller: adaptive refinement produced an invalid surface: "*join(diag.messages,"; ")))
    return mesh,(iterations=iterations,splits=splits,collapses=collapses,swaps=flips,
                 unresolved_edges=count(>(1+1e-9),values(scores)))
end
