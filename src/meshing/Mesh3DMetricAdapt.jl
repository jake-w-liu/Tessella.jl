# Fixed-surface metric adaptation for Algorithm3D=7. A sweep samples the
# metric at mesh vertices, splits long interior edges, collapses short
# interior edges, swaps poor cells and relocates free vertices. Every
# input row stays fixed, including embedded points and material interfaces.

using ..SizeField: AbstractAnisoField, Metric3, isotropic_metric,
    intersection_conserve_mostaniso, _metric_endpoint_displacement
import ..SizeField: metric_at

# The size that the fixed surface sets around it. A surface vertex carries the
# mean longest edge of its triangles, and the size grows with the distance from
# it by at most log(1.3), the gradation of MMG3D. The size at a point is the
# least of these cones, so a fine corner refines its own neighbourhood only.
const _ADAPT_GROWTH=log(1.3)

struct _AdaptSurfaceSize
    points::Vector{NTuple{3,Float64}}
    sizes::Vector{Float64}
    tree::BoxTree
    smallest::Vector{Float64}   # least size below each node of the tree
end

function _AdaptSurfaceSize(points::Vector{NTuple{3,Float64}},sizes::Vector{Float64})
    tree=BoxTree(points,points)
    smallest=fill(Inf,length(tree.count))
    # A node is built before its children.
    for node in reverse(eachindex(smallest))
        count=tree.count[node]
        smallest[node]=count==0 ? min(smallest[tree.left[node]],smallest[tree.right[node]]) :
            minimum(i->sizes[tree.order[i]],tree.first[node]:tree.first[node]+count-1)
    end
    return _AdaptSurfaceSize(points,sizes,tree,smallest)
end

@inline function _adapt_surface_bound(s::_AdaptSurfaceSize,node::Int,p::NTuple{3,Float64})
    lo=s.tree.lower[node];hi=s.tree.upper[node]
    outside(k)=max(lo[k]-p[k],0.,p[k]-hi[k])
    return s.smallest[node]+_ADAPT_GROWTH*hypot(outside(1),outside(2),outside(3))
end

function _adapt_surface_size(s::_AdaptSurfaceSize,p::NTuple{3,Float64},node::Int,best::Float64)
    count=s.tree.count[node]
    if count>0
        for i in s.tree.first[node]:s.tree.first[node]+count-1
            item=s.tree.order[i];q=s.points[item]
            best=min(best,s.sizes[item]+_ADAPT_GROWTH*hypot(p[1]-q[1],p[2]-q[2],p[3]-q[3]))
        end
        return best
    end
    near=s.tree.left[node];far=s.tree.right[node]
    a=_adapt_surface_bound(s,near,p);b=_adapt_surface_bound(s,far,p)
    b<a && ((near,far,a,b)=(far,near,b,a))
    a<best && (best=_adapt_surface_size(s,p,near,best))
    b<best && (best=_adapt_surface_size(s,p,far,best))
    return best
end

struct _AdaptVolumeMetric{F<:AbstractSizeField,E} <: AbstractAnisoField
    field::F
    entity::E
    bound::Union{Nothing,_AdaptSurfaceSize}
end

@inline function _adapt_volume_bound(m::Metric3,bound::Metric3)
    # The common isotropic case needs no eigensystem.
    if m.m12==0 && m.m13==0 && m.m23==0
        return Metric3(max(m.m11,bound.m11),max(m.m22,bound.m22),
            max(m.m33,bound.m33),0.,0.,0.)
    end
    return intersection_conserve_mostaniso(m,bound)
end

function metric_at(f::_AdaptVolumeMetric,x,y,z)
    m=metric_at(f.field,x,y,z,f.entity)
    m isa Metric3 || throw(ArgumentError("3-D metric adaptation: metric_at must return Metric3"))
    bound=f.bound
    bound===nothing && return m
    # Only a size below the field's own matters; the search skips the others.
    isotropic=m.m11==m.m22==m.m33 && m.m12==0 && m.m13==0 && m.m23==0
    own=isotropic ? 1/sqrt(m.m11) : Inf
    size=_adapt_surface_size(bound,(x,y,z),1,own)
    return size<own ? _adapt_volume_bound(m,isotropic_metric(size)) : m
end

function _adapt_volume_boundary(T,tags,exterior,m,protected_faces,protected_edges)
    faces=Set{NTuple{3,Int32}}(_sort3t(f...) for f in protected_faces)
    edges=Set{Tuple{Int32,Int32}}(_adapt_ek(e...) for e in protected_edges)
    for face in eachcol(m.tris);push!(faces,_sort3t(face...));end
    for edge in eachcol(m.segs);push!(edges,_adapt_ek(edge...));end
    # The two materials may have different local fields. Their interface
    # is an immutable sheet for both cavity growth and edge swaps.
    for t in eachindex(tags), k in 1:4
        n=_nbr(T,t,k)
        if n>t && tags[n]!=tags[t]
            push!(faces,_sort3t(_face(T,t,k)...))
        end
    end
    for (a,b,c) in faces
        push!(edges,_adapt_ek(a,b));push!(edges,_adapt_ek(b,c));push!(edges,_adapt_ek(c,a))
    end
    # At each surface vertex use the mean of the incident triangles'
    # longest edges. This preserves local changes in surface resolution.
    lengths=zeros(Float64,T.nreal)
    counts=zeros(Int,T.nreal)
    for (a,b,c) in exterior
        longest=0.
        for (i,j) in ((a,b),(b,c),(c,a))
            push!(edges,_adapt_ek(i,j))
            longest=max(longest,hypot(_gmsh3_sub(_pt(T,i),_pt(T,j))...))
        end
        for i in (a,b,c)
            lengths[i]+=longest
            counts[i]+=1
        end
    end
    for i in eachindex(lengths)
        counts[i]==0 || (lengths[i]/=counts[i])
    end
    return faces,edges,lengths
end

@inline function _adapt_volume_length(m,p,q)
    # Diagonal metrics are common, and every relocation trial repeatedly
    # contracts the same metric along all six edges of each incident cell.
    if m.m12==0 && m.m13==0 && m.m23==0
        length=hypot(sqrt(m.m11)*(q[1]-p[1]),sqrt(m.m22)*(q[2]-p[2]),
                     sqrt(m.m33)*(q[3]-p[3]))
        isfinite(length) && length>0 && return length
    end
    return _metric_endpoint_displacement(m,p,q,"3-D metric adaptation")
end

function _adapt_volume_split(T,tags,m,field,lengths,faces,edges,max_nodes,max_tets)
    metrics=Vector{Metric3}(undef,T.nreal)
    for i in eachindex(metrics)
        value=metric_at(field,_pt(T,i)...)
        if i<=length(lengths) && lengths[i]>0
            value=_adapt_volume_bound(value,isotropic_metric(lengths[i]))
        end
        metrics[i]=value
    end
    # One incident cell locates an edge. Whenever the cell is replaced,
    # surviving edges are rebound to the new cells on the cavity shell.
    # Newly created edges wait for the next metric sweep.
    incident=Dict{Tuple{Int32,Int32},Int32}()
    for t in eachindex(T.alive), k in 2:4, j in 1:k-1
        a,b=_adapt_ek(_vert(T,t,j),_vert(T,t,k))
        incident[(a,b)]=Int32(t)
    end
    queue=Tuple{Float64,Int32,Int32}[]
    for ((a,b),_) in incident
        (a,b) in edges && continue
        p=_pt(T,a); q=_pt(T,b)
        len=(_adapt_volume_length(metrics[a],p,q)+_adapt_volume_length(metrics[b],p,q))/2
        len>1.45 && push!(queue,(-len,a,b))
    end
    sort!(queue)
    live=length(T.alive)
    newtets=Int32[]
    scratch=_GmshShellScratch()
    guarded=_gmsh3_protected_nodes(edges,T.nreal)
    added=0
    for (_,a,b) in queue
        seed=incident[(a,b)]
        T.alive[seed] || continue
        vertices=ntuple(k->_vert(T,seed,k),4)
        a in vertices && b in vertices || continue
        p=_pt(T,a); q=_pt(T,b)
        # Approximate half metric length on a graded edge. Clamp the
        # fraction to keep the children away from either endpoint.
        la=_adapt_volume_length(metrics[a],p,q); lb=_adapt_volume_length(metrics[b],p,q)
        fraction=clamp(lb/(la+lb),0.35,0.65)
        x=ntuple(k->p[k]+fraction*(q[k]-p[k]),3)
        all(isfinite,x) && x!=p && x!=q || continue
        mx=metric_at(field,x...)
        _gmsh3_begin_cavity!(T,seed,x,tags,faces)
        _gmsh3_star!(T,x,tags,faces) || continue
        # The entire shell sees the new point. Keep a separation in
        # metric space even when two long edges meet in a thin layer.
        clear=true
        for f in T.boundary
            for k in 1:3
                if _adapt_volume_length(mx,x,_pt(T,f[k]))<0.55
                    clear=false;break
                end
            end
            clear || break
        end
        clear || continue
        _gmsh3_compatible(T,x,0.,faces,edges,scratch,guarded) || continue
        T.nreal<max_nodes || throw(ArgumentError("3-D metric adaptation: node limit reached"))
        live+=length(T.boundary)-length(T.cavity)
        live<=max_tets || throw(ArgumentError("3-D metric adaptation: tetrahedron limit reached"))
        region=tags[seed]
        push!(T.x,x[1]);push!(T.y,x[2]);push!(T.z,x[3])
        push!(T.vtet,Int32(0));T.nreal+=1
        for t in T.cavity;_killtet!(T,t);end
        empty!(newtets)
        _retriangulate3!(T,T.boundary,Int32(T.nreal),newtets)
        resize!(tags,length(T.alive))
        for t in newtets
            tags[t]=region
            for k in 2:3, j in 1:k-1
                e=_adapt_ek(_vert(T,t,j),_vert(T,t,k))
                haskey(incident,e) && (incident[e]=t)
            end
        end
        added+=1
    end
    added==0 && return m,0
    coords=Matrix{Float64}(undef,3,T.nreal)
    for i in 1:T.nreal
        coords[1,i]=T.x[i];coords[2,i]=T.y[i];coords[3,i]=T.z[i]
    end
    tets=Matrix{Int32}(undef,4,live)
    col=0
    for t in eachindex(T.alive)
        T.alive[t] || continue
        col+=1
        for k in 1:4;tets[k,col]=_vert(T,t,(1,2,4,3)[k]);end
    end
    return Mesh(coords;tets,tet_tag=tags[T.alive],segs=m.segs,tris=m.tris,
        seg_tag=m.seg_tag,tri_tag=m.tri_tag),added
end

# Mean ratio in a fixed vertex metric, up to a positive factor common to
# both placements. Freezing the metric for the comparison prevents a move
# from improving its score merely by entering a coarser part of the field.
function _adapt_volume_star_score(m,star,v,point,metric)
    worst=Inf
    for t in star
        p=ntuple(k->m.tets[k,t]==v ? point : _pt3(m,m.tets[k,t]),4)
        det=-_orient3_value(p...)
        det>0 && isfinite(det) || return 0.
        sumsq=0.
        for k in 2:4,j in 1:k-1
            sumsq+=_adapt_volume_length(metric,p[j],p[k])^2
        end
        worst=min(worst,cbrt(det)^2/sumsq)
    end
    return worst
end

function _adapt_volume_relocate!(m,field,fixed)
    stars=[Int32[] for _ in fixed+1:size(m.coords,2)]
    for t in axes(m.tets,2), k in 1:4
        i=m.tets[k,t]
        i>fixed && push!(stars[i-fixed],Int32(t))
    end
    moved=0
    for (index,star) in enumerate(stars)
        v=fixed+index
        p=_pt3(m,v)
        metric=metric_at(field,p...)
        total=0.; delta=(0.,0.,0.)
        for t in star, k in 1:4
            n=m.tets[k,t]
            n==v && continue
            q=_pt3(m,n)
            weight=_adapt_volume_length(metric,p,q)
            total+=weight
            delta=(delta[1]+weight*(q[1]-p[1]),delta[2]+weight*(q[2]-p[2]),
                   delta[3]+weight*(q[3]-p[3]))
        end
        total>0 || continue
        baseline=_adapt_volume_star_score(m,star,v,p,metric)
        for factor in (1.,0.5,0.25)
            trial=(p[1]+factor*delta[1]/total,p[2]+factor*delta[2]/total,
                   p[3]+factor*delta[3]/total)
            all(isfinite,trial) || continue
            _adapt_volume_star_score(m,star,v,trial,metric)>baseline*(1+1e-6) || continue
            for j in 1:3;m.coords[j,v]=trial[j];end
            moved+=1
            break
        end
    end
    return moved
end

function _refine_metric3(input::Mesh,raw::AbstractSizeField;
        entity=nothing,extend_boundary=true,protected_faces=(),protected_edges=(),
        max_nodes=PIPELINE_DEFAULT_MAX_NODES,max_tets=PIPELINE_DEFAULT_MAX_TETS)
    caller="3-D metric adaptation"
    max_nodes=_refine_limit3(max_nodes,"max_nodes";minimum=1)
    max_tets=_refine_limit3(max_tets,"max_tets";minimum=1)
    fixed=size(input.coords,2)
    0<fixed<=max_nodes && 0<size(input.tets,2)<=max_tets || throw(ArgumentError(
        "$caller: expected a nonempty tetrahedral mesh within the construction limits"))
    diagnostic=validate(input)
    diagnostic.ok || throw(ArgumentError("$caller: invalid input — "*join(diagnostic.messages,"; ")))
    T,tags,exterior=_gmsh3_triangulation(input)
    faces,edges,lengths=_adapt_volume_boundary(T,tags,exterior,input,protected_faces,protected_edges)
    # The extended boundary sizes also grade the interior of models sized
    # exclusively on curves. Keep tensor directions in the interior.
    bound=if extend_boundary && !(raw isa AbstractAnisoField)
        sized=findall(>(0.),lengths)
        _AdaptSurfaceSize(NTuple{3,Float64}[_pt(T,i) for i in sized],lengths[sized])
    end
    field=_AdaptVolumeMetric(raw,entity,bound)
    mesh=input
    splits=collapses=swaps=moves=iterations=0
    vertices=Union{Nothing,Tuple{Int,Int}}[(0,i) for i in 1:fixed]
    for pass in 1:10
        iterations=pass
        previous=size(mesh.tets,2)
        previous_nodes=size(mesh.coords,2)
        if pass>1
            T,tags,_=_gmsh3_triangulation(mesh)
        end
        mesh,added=_adapt_volume_split(T,tags,mesh,field,lengths,faces,edges,max_nodes,max_tets)
        splits+=added
        if size(mesh.coords,2)>fixed
            append!(vertices,Iterators.repeated(nothing,added))
            mesh,removed=_adapt_collapse_pass(mesh,field,nothing,vertices,0.65,0.2)
            removed==0 || (mesh=_adapt_compact(mesh,vertices))
            collapses+=removed
        end
        result=_gmsh_optimize_tetrahedra(mesh;embedded_faces=faces,embedded_edges=edges,
            relocate=false,threshold=0.35)
        swaps+=result.edge_swaps
        mesh=result.mesh
        size(mesh.tets,2)<=max_tets || throw(ArgumentError("$caller: tetrahedron limit reached"))
        moves+=_adapt_volume_relocate!(mesh,field,fixed)
        # On coarse scaffolds, splits and swaps may nearly cancel in
        # the cell count while many vertices are still being inserted.
        abs(size(mesh.tets,2)-previous)<0.05previous && added<0.05previous_nodes && break
    end
    diagnostic=validate(mesh)
    diagnostic.ok || error("$caller: invalid output — "*join(diagnostic.messages,"; "))
    table=_sorted_tet_faces(mesh.tets)
    _single_tet_faces(table)==exterior || error("$caller: exterior changed")
    all(f->_tet_face_count(table,f)>0,faces) || throw(ArgumentError(
        "$caller: a required sheet triangle is absent"))
    if !isempty(protected_edges) || !isempty(mesh.segs)
        final_edges=_tet_edge_set(mesh)
        all(e->e in final_edges,edges) || throw(ArgumentError(
            "$caller: a required edge is absent"))
    end
    view(mesh.coords,:,1:fixed)==input.coords || error("$caller: constrained vertex moved")
    return mesh,(;iterations,splits,collapses,swaps,moves)
end
