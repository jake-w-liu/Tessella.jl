# Shared metric certification and conforming refinement for triangle meshes.
# For each top-dimensional edge, take the maximum over incident entities
# and classified lower-dimensional supports, as in refine_to_size.
@inline _adapt_point(m,v)=(m.coords[1,v],m.coords[2,v],m.coords[3,v])
const _AdaptEdge=Tuple{Int32,Int32}

function _adapt_scores(m,field,entities,vertices)
    scores=Dict{_AdaptEdge,Float64}()
    seen=Set{Tuple{Int32,Int32,Int32}}()
    dim=isempty(m.tets) ? 2 : 3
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
                key=(a,b,tag)
                key in seen && continue
                push!(seen,key)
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

# Bisect every marked edge once across the whole mesh. Cyclic permutations
# preserve the parent's winding. For a two-edge split choose the shorter
# diagonal of the remaining quadrilateral.
function _adapt_split_tris(m,marks,max_nodes,max_triangles,caller)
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
        elseif x!=0 && y!=0 && z!=0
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
    end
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

function _adapt_triangles(m,field,entities,vertices,niter,max_nodes,max_triangles,strict,caller)
    size(m.coords,2)<=max_nodes && size(m.tris,2)<=max_triangles ||
        throw(ArgumentError("$caller: input mesh exceeds the node or triangle limit"))
    mesh=m;splits=0
    scores=_adapt_scores(mesh,field,entities,vertices)
    # A refinement pass, like refine_to_size in 3-D, continues until every
    # representable edge has met the target. No subsequent pass can change it.
    while niter>0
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
        mesh=_adapt_split_tris(mesh,marks,max_nodes,max_triangles,caller)
        if vertices!==nothing
            append!(vertices,Iterators.repeated(nothing,length(marks)))
        end
        splits+=1
        scores=_adapt_scores(mesh,field,entities,vertices)
    end
    diag=validate(mesh)
    diag.ok || throw(ArgumentError(
        "$caller: adaptive refinement produced an invalid surface: "*join(diag.messages,"; ")))
    return mesh,(iterations=Int(niter>0),splits=splits,collapses=0,swaps=0,
                 unresolved_edges=count(>(1+1e-9),values(scores)))
end
