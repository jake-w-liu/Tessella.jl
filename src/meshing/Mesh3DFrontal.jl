# Advancing front on a conforming tetrahedral scaffold. The open side of
# each front triangle has an incident scaffold cell, so even where fronts
# collide there is a conforming closure. A successful advance makes a new
# apex on the triangle's inward normal, remeshes the open cavity around
# that apex and commits the tetrahedron over the triangle. Closed cells
# never participate in another replacement.

# An oriented face is the slot opposite a vertex of the open tetrahedron.
# Keep both directions of this mapping. The cavity may change the incident
# cell of a queued face, but that face keeps its position in the wave.
struct _Front3
    queue::Vector{Int32}
    position::Vector{Int32}
    shell::Vector{Int32}
    # Cavity growth crosses equal labels only. Actual tags are Int32, so
    # the closed label is disjoint even when a mesh has negative tags.
    label::Vector{Int64}
end
const _FRONT3_CLOSED=typemax(Int64)

@inline _front3_slot(t,k)=Int32(4*(t-1)+k)

function _front3_expose!(front,t,k)
    slot=_front3_slot(t,k)
    front.position[slot]==0 || return
    push!(front.queue,slot)
    front.position[slot]=Int32(length(front.queue))
    return
end

function _front3_start(T,tags,protected_faces)
    front=_Front3(Int32[],zeros(Int32,length(T.tv)),Int32[],Int64.(tags))
    # Interior sheets and region interfaces each start two fronts.
    for t in eachindex(T.alive), k in 1:4
        n=_nbr(T,t,k)
        if n==0 || tags[n]!=tags[t] || _sort3t(_face(T,t,k)...) in protected_faces
            _front3_expose!(front,t,k)
        end
    end
    return front
end

function _front3_commit!(front,T,t)
    front.label[t]=_FRONT3_CLOSED
    for k in 1:4
        slot=_front3_slot(t,k)
        pos=front.position[slot]
        if pos!=0
            # A meeting of fronts consumes several queued faces at once.
            front.queue[pos]=0
            front.position[slot]=0
        else
            n=_nbr(T,t,k)
            n!=0 && front.label[n]!=_FRONT3_CLOSED ||
                error("3-D front lost an exposed face")
            j=_nslot_by_face(T,n,_face(T,t,k)...)
            j!=0 || error("3-D front found a nonreciprocal neighbor")
            _front3_expose!(front,n,j)
        end
    end
    return
end

function _front3_replace!(front,T,newtets,base)
    # _gmsh3_shell! emitted these same boundary faces in cavity/slot
    # order. Each is the face opposite vertex 4 after retriangulation.
    empty!(front.shell)
    for t in T.cavity
        for k in 1:4
            n=_nbr(T,t,k)
            n!=0 && T.mark[n]==T.epoch && continue
            slot=_front3_slot(t,k)
            push!(front.shell,front.position[slot])
            front.position[slot]=0
        end
        _killtet!(T,t)
    end
    empty!(newtets)
    _retriangulate3!(T,T.boundary,Int32(T.nreal),newtets)
    resize!(front.position,length(T.tv))
    resize!(front.label,length(T.alive))
    for (i,t) in enumerate(newtets)
        slot=_front3_slot(t,4)
        front.position[slot-3]=front.position[slot-2]=front.position[slot-1]=0
        pos=front.shell[i]
        front.position[slot]=pos
        pos==0 || (front.queue[pos]=slot)
    end
    slot=front.queue[base]
    slot!=0 && slot%4==0 || error("3-D front lost its base during insertion")
    return slot÷4
end

@inline function _front3_size(field,p)
    h=Float64(field(p[1],p[2],p[3]))::Float64
    isfinite(h) && h>0 || throw(ArgumentError(
        "3-D frontal insertion: size must be finite and positive"))
    return h
end

function _front3_candidate(T,t,k,sizes,extend,field::F) where F
    i,j,l=_face(T,t,k)
    a=_pt(T,i); b=_pt(T,j); c=_pt(T,l)
    u=_gmsh3_sub(b,a); v=_gmsh3_sub(c,a)
    center=ntuple(d->a[d]+(u[d]+v[d])/3,3)
    propagated=(sizes[i]+sizes[j]+sizes[l])/3
    h=_front3_size(field,center)
    extend && (h=min(h,propagated))
    # The height of a regular tetrahedron. Scaling the tangent vectors
    # before taking the cross product keeps the direction scale-free.
    scale=max(maximum(abs,u),maximum(abs,v))
    normal=_gmsh3_cross(ntuple(d->u[d]/scale,3),ntuple(d->v[d]/scale,3))
    norm=hypot(normal...)
    isfinite(norm) && norm>0 || return nothing
    height=sqrt(2/3)*h
    point=ntuple(d->center[d]+height*(normal[d]/norm),3)
    all(isfinite,point) || throw(ArgumentError("3-D frontal insertion: apex overflows Float64"))
    # A nearby fourth vertex closes the front without a new point.
    opposite=_pt(T,_vert(T,t,k))
    hypot(_gmsh3_sub(opposite,point)...)>=0.78h || return nothing
    orient3(a,b,c,point)<0 || return nothing
    return point,h,propagated,center
end

# A collision closes the front with the existing fourth vertex. A flat
# shell cone is different: a nearby point on the same normal may avoid it.
function _front3_accept!(T,front,t,p,h,faces,edges,scratch,guarded)
    _gmsh3_begin_cavity!(T,t,p,front.label,faces)
    _gmsh3_containing_weights(T,p)===nothing && return :close
    _gmsh3_star!(T,p,front.label,faces) || return :close
    for (i,j,k,_) in T.boundary
        a=_pt(T,i); b=_pt(T,j); c=_pt(T,k)
        # Leave room for an opposing front. The volume floor is relative
        # to the target size, separate from the exact orientation test.
        for q in (a,b,c)
            hypot(_gmsh3_sub(q,p)...)>=0.78h || return :close
        end
        abs(_gmsh3_det(a,b,c,p))>0.005*h^3 || return :retry
    end
    return _gmsh3_compatible(T,p,h,faces,edges,scratch,guarded) ? :insert : :close
end

function _front3_apex!(T,front,t,p,h,center,faces,edges,scratch,guarded)
    status=_front3_accept!(T,front,t,p,h,faces,edges,scratch,guarded)
    status===:insert && return p
    status===:close && return nothing
    # Two bounded height changes break near-coplanar layers on regular
    # grids. Rebuild and recheck the entire cavity for each trial.
    delta=_gmsh3_sub(p,center)
    for factor in (1.07,0.93)
        trial=ntuple(d->center[d]+factor*delta[d],3)
        all(isfinite,trial) || continue
        _front3_accept!(T,front,t,trial,h,faces,edges,scratch,guarded)===:insert && return trial
    end
    return nothing
end

function _refine_frontal3(mesh::Mesh,background_size::F;
        extend_boundary::Bool=true,minimize_boundary::Bool=false,
        embedded_sizes=Dict{Int32,Float64}(),
        protected_faces=Set{NTuple{3,Int32}}(),
        protected_edges=Set{NTuple{2,Int32}}(),
        element_numbers=nothing,element_high_water=nothing,
        node_numbers=nothing,node_high_water=nothing,
        return_numbers::Bool=false,audit::Bool=true,validated::Bool=false,
        model_face_sizes=nothing,fill_large::Bool=false,
        smoothing::Int=1,max_iter_delaunay3d::Int=0,
        max_nodes::Int=PIPELINE_DEFAULT_MAX_NODES,
        max_tets::Int=PIPELINE_DEFAULT_MAX_TETS) where F
    caller="3-D frontal insertion"
    max_nodes=_refine_limit3(max_nodes,"max_nodes";minimum=1)
    max_tets=_refine_limit3(max_tets,"max_tets";minimum=1,maximum=typemax(Int32)÷4)
    nn=size(mesh.coords,2); nt=size(mesh.tets,2)
    0<nn<=max_nodes && 0<nt<=max_tets || throw(ArgumentError(
        "$caller: expected a nonempty tetrahedral scaffold within the construction limits"))
    if !validated
        diagnostic=validate(mesh)
        diagnostic.ok || throw(ArgumentError("$caller: invalid input — "*join(diagnostic.messages,"; ")))
    end
    T,tags,exterior=_gmsh3_triangulation(mesh)
    sizes,targets=_gmsh3_initial_sizes(T,mesh,exterior,minimize_boundary,embedded_sizes;
        sheet_faces=protected_faces,model_face_sizes)
    numbers=_gmsh3_birth_numbers(element_numbers,nt,caller,"element")
    number=_gmsh3_birth_maximum(element_high_water,numbers,caller,"element")
    vertices=_gmsh3_birth_numbers(node_numbers,nn,caller,"node")
    vertex=_gmsh3_birth_maximum(node_high_water,vertices,caller,"node")
    front=_front3_start(T,tags,protected_faces)
    scratch=_GmshShellScratch()
    guarded=_gmsh3_protected_nodes(protected_edges,nn)
    newtets=Int32[]
    live=nt; closed=0; cursor=0
    while cursor<length(front.queue)
        cursor+=1
        slot=front.queue[cursor]
        slot==0 && continue
        t=Int32((slot-1)÷4+1)
        k=mod1(slot,4)
        candidate=_front3_candidate(T,t,k,sizes,extend_boundary,background_size)
        if candidate!==nothing
            p,h,propagated,center=candidate
            point=_front3_apex!(T,front,t,p,h,center,protected_faces,protected_edges,scratch,guarded)
            if point!==nothing
                T.nreal<max_nodes || throw(ArgumentError("$caller: node limit reached"))
                live+=length(T.boundary)-length(T.cavity)
                live<=max_tets || throw(ArgumentError("$caller: tetrahedron limit reached"))
                region=tags[t]
                vertex=Base.checked_add(vertex,UInt64(1))
                push!(vertices,vertex)
                push!(sizes,propagated);push!(targets,h)
                push!(T.x,point[1]);push!(T.y,point[2]);push!(T.z,point[3])
                push!(T.vtet,Int32(0));T.nreal+=1
                t=_front3_replace!(front,T,newtets,cursor)
                resize!(tags,length(T.alive))
                resize!(numbers,length(T.alive))
                for new in newtets
                    number=Base.checked_add(number,UInt64(1))
                    numbers[new]=number
                    tags[new]=region
                    front.label[new]=region
                end
            end
        end
        _front3_commit!(front,T,t)
        closed+=1
    end
    closed==live || error("$caller: front terminated before closing all cells")
    coords=Matrix{Float64}(undef,3,T.nreal)
    copyto!(view(coords,1,:),T.x);copyto!(view(coords,2,:),T.y);copyto!(view(coords,3,:),T.z)
    tets=Matrix{Int32}(undef,4,live)
    column=0
    for t in eachindex(T.alive)
        T.alive[t] || continue
        column+=1
        for k in 1:4
            tets[k,column]=_vert(T,t,(1,2,4,3)[k])
        end
    end
    output=Mesh(coords;segs=copy(mesh.segs),tris=copy(mesh.tris),tets=tets,
        seg_tag=copy(mesh.seg_tag),tri_tag=copy(mesh.tri_tag),
        tet_tag=isempty(mesh.tet_tag) ? Int32[] : tags[T.alive])
    _single_tet_faces(output.tets)==exterior || error("$caller: exterior boundary changed")
    if !fill_large
        audit && !validate(output;touching=true).ok && error("$caller: invalid replacement mesh")
        return return_numbers ? _GmshDelaunay3Product(output,numbers[T.alive],number,vertices,vertex) : output
    end
    # Where fronts meet they close with cells of the scaffold, which can be much larger
    # than the size asks. Those get points at their circumcenters, as with Algorithm3D=1.
    return _refine_gmsh_delaunay3(output,background_size;extend_boundary,minimize_boundary,
        embedded_sizes,protected_faces,protected_edges,vertex_sizes=(sizes,targets),
        element_numbers=numbers[T.alive],element_high_water=number,
        node_numbers=vertices,node_high_water=vertex,
        return_numbers,native_storage_order=return_numbers,audit,validated=true,
        smoothing,max_iter_delaunay3d,max_nodes,max_tets)
end
