module ModelNativeInitialTet
using ...Predicates: orient3,insphere
include("ModelNativeHilbertIntervals.jl")

const FACE=((1,2,3),(2,4,3),(3,4,1),(2,1,4))
# Immutable, so `Kernel.cells` stores the records inline rather than one heap
# object per cell; the setters replace a record in place.
struct Cell
    vertices::NTuple{4,Int32}
    neighbors::NTuple{4,Int32}
    marked::Bool
end
@inline function set_neighbor!(k,t,s,value)
    c=k.cells[t];k.cells[t]=Cell(c.vertices,Base.setindex(c.neighbors,Int32(value),s),c.marked)
    return nothing
end
@inline function set_marked!(k,t,value)
    c=k.cells[t];k.cells[t]=Cell(c.vertices,c.neighbors,value)
    return nothing
end
mutable struct Kernel
    points::Vector{NTuple{3,Float64}}
    cells::Vector{Cell}
    count::Int
    random_state::UInt32
    touched::Vector{Int32}
    # The working lists of one insertion. Each is emptied and refilled by the
    # next insertion instead of being allocated for it.
    investigated::Set{Int32}
    queue::Vector{Int32}
    cavity_cells::Vector{Int32}
    cavity_boundary::Vector{Tuple{NTuple{3,Int32},Int32,Int32}}
    cavity_stack::Vector{NTuple{3,Int32}}
end
@inline face(k,t,s)=ntuple(i->k.cells[t].vertices[FACE[s][i]],3)
@inline function key(f)
    a,b,c=f
    a>b && ((a,b)=(b,a));b>c && ((b,c)=(c,b));a>b && ((a,b)=(b,a))
    return (a,b,c)
end
@inline orientation(k,f,p)=orient3(k.points[f[1]],k.points[f[2]],k.points[f[3]],p)
@inline function determinant(a,b,c,d)
    ax=a[1]-d[1];bx=b[1]-d[1];cx=c[1]-d[1]
    ay=a[2]-d[2];by=b[2]-d[2];cy=c[2]-d[2]
    az=a[3]-d[3];bz=b[3]-d[3];cz=c[3]-d[3]
    return ax*(by*cz-bz*cy)+bx*(cy*az-cz*ay)+cx*(ay*bz-az*by)
end
function value(k,f,p)
    a=k.points[f[1]];b=k.points[f[2]];c=k.points[f[3]]
    v=determinant(a,b,c,p);sign=orient3(a,b,c,p)
    sign==0 && return 0.0
    signbit(v)==(sign<0) && !iszero(v) && return v
    R=Rational{BigInt}
    exact=determinant(ntuple(i->R(a[i]),3),ntuple(i->R(b[i]),3),
                      ntuple(i->R(c[i]),3),ntuple(i->R(p[i]),3))
    return Float64(exact)
end
function inside(k,t,node)
    f=k.cells[t].vertices;p=k.points
    sign=insphere(p[f[1]],p[f[2]],p[f[3]],p[f[4]],p[node])
    sign!=0 && return sign>0
    rows=(f...,Int32(node));swaps=0
    for last in 4:-1:1
        for i in 1:last
            if rows[i]>rows[i+1]
                a=rows[i];b=rows[i+1]
                rows=Base.setindex(Base.setindex(rows,b,i),a,i+1);swaps+=1
            end
        end
    end
    sign=orient3(p[rows[2]],p[rows[3]],p[rows[4]],p[rows[5]])
    if sign==0
        sign=-orient3(p[rows[1]],p[rows[3]],p[rows[4]],p[rows[5]])
        sign==0 && throw(ArgumentError("native initial tetrahedralization: unresolved symbolic orientation"))
    end
    return (isodd(swaps) ? -sign : sign)>0
end
@inline function rand!(k)
    k.random_state=k.random_state*UInt32(214013)+UInt32(2531011)
    return (k.random_state>>16)&UInt32(32767)
end
function bounds(points,scale)
    lo=ntuple(k->minimum(p->p[k],points),3)
    hi=ntuple(k->maximum(p->p[k],points),3)
    center=ntuple(k->(lo[k]+hi[k])*.5,3)
    return ntuple(k->(lo[k]-center[k])*scale+center[k],3),
           ntuple(k->(hi[k]-center[k])*scale+center[k],3)
end
function hilbert(points,count)
    order=collect(Int32,1:count)
    lo,hi=bounds(@view(points[1:count]),1.01)
    return HilbertIntervals.order!(order,points,lo,hi)
end
function connect!(k,t,s,pending)
    f=key(face(k,t,s));index=findfirst(c->c[1]==f,pending)
    if index===nothing
        push!(pending,(f,Int32(t),Int32(s)))
    else
        _,other,os=pending[index];deleteat!(pending,index)
        set_neighbor!(k,t,s,other)
        set_neighbor!(k,other,os,t)
    end
    return nothing
end
function Kernel(original;seed=1,factor=1e-12)
    points=NTuple{3,Float64}[Tuple(p) for p in original];count=length(points)
    4<=count<=typemax(Int32)-8 || throw(ArgumentError("native initial tetrahedralization: invalid point count"))
    all(p->all(isfinite,p),points) || throw(ArgumentError("native initial tetrahedralization: nonfinite input"))
    k=Kernel(points,Cell[],count,UInt32(seed),Int32[],Set{Int32}(),Int32[],Int32[],
        Tuple{NTuple{3,Int32},Int32,Int32}[],NTuple{3,Int32}[]);sizehint!(k.cells,10count)
    magnitude=ntuple(i->maximum(p->abs(p[i]),points),3)
    distance=sqrt(magnitude[1]^2+magnitude[2]^2+magnitude[3]^2)
    for i in eachindex(points)
        p=points[i]
        points[i]=ntuple(axis->p[axis]+distance*factor*Float64(rand!(k))/32767.,3)
    end
    lo,hi=bounds(points,1.3)
    corners=((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))
    append!(points,[ntuple(axis->corner[axis]==1 ? hi[axis] : lo[axis],3) for corner in corners])
    for row in ((8,3,4,2),(8,1,2,4),(2,7,8,3),(2,1,8,5),(5,2,6,8),(8,2,6,7))
        v=ntuple(i->Int32(count+row[i]),4)
        s=orient3(points[v[1]],points[v[2]],points[v[3]],points[v[4]])
        s<0 && (v=(v[2],v[1],v[3],v[4]))
        s==0 && throw(ArgumentError("native initial tetrahedralization: degenerate enclosing cube"))
        push!(k.cells,Cell(v,(0,0,0,0),false))
    end
    pending=Tuple{NTuple{3,Int32},Int32,Int32}[]
    for s in 1:4,t in 1:6
        connect!(k,t,s,pending)
    end
    return k
end
function walk(k,t,node)
    investigated=empty!(k.investigated);push!(investigated,t)
    queue=empty!(k.queue);position=1
    for _ in 1:100length(k.cells)
        t==0 && return Int32(0)
        minimum=0.;neighbor=0;count=0
        for s in 1:4
            v=value(k,face(k,t,s),k.points[node]);count+=v>=0
            if v<minimum
                other=k.cells[t].neighbors[s]
                if !(other in investigated)
                    neighbor=s;minimum=v
                else
                    push!(queue,other)
                end
            end
        end
        count==4 && inside(k,t,node) && return Int32(t)
        if neighbor!=0
            t=k.cells[t].neighbors[neighbor];push!(investigated,t)
        elseif position<=length(queue)
            t=queue[position];position+=1
        else
            return Int32(0)
        end
    end
    throw(ArgumentError("native initial tetrahedralization: walk did not terminate"))
end
@inline function mark!(k,t)
    if !k.cells[t].marked
        set_marked!(k,t,true);push!(k.touched,Int32(t))
    end
    return nothing
end
# The returned lists are the kernel's own and hold until the next call.
function cavity(k,start,node)
    cells=empty!(k.cavity_cells);boundary=empty!(k.cavity_boundary)
    stack=empty!(k.cavity_stack);push!(stack,(0,start,1))
    for t in k.touched
        set_marked!(k,t,false)
    end
    empty!(k.touched)
    while !isempty(stack)
        previous,t,first=pop!(stack)
        if first==1
            mark!(k,t);push!(cells,t)
        end
        for s in first:4
            other=k.cells[t].neighbors[s]
            if other==0
                push!(boundary,(face(k,t,s),Int32(s),other))
            elseif other==previous
                continue
            elseif !inside(k,other,node)
                push!(boundary,(face(k,t,s),Int32(s),other));mark!(k,other)
            elseif !k.cells[other].marked
                push!(stack,(previous,t,Int32(s+1)));push!(stack,(t,other,1));break
            end
        end
    end
    return cells,boundary
end
function repair!(k,cells,boundary,node)
    # Nearly every cavity is star-shaped: look before listing.
    sound=true
    for i in eachindex(boundary)
        orientation(k,boundary[i][1],k.points[node])<=0 && (sound=false;break)
    end
    sound && return true
    negatives=[i for i in eachindex(boundary) if orientation(k,boundary[i][1],k.points[node])<=0]
    containing=findfirst(t->all(s->orientation(k,face(k,t,s),k.points[node])>=0,1:4),cells)
    containing===nothing && return false
    root=cells[containing]
    while !isempty(negatives)
        for i in negatives
            bad_key=key(boundary[i][1]);index=findfirst(t->any(s->key(face(k,t,s))==bad_key,1:4),cells)
            index===nothing || deleteat!(cells,index)
        end
        root in cells || return false
        connected=Int32[root];stack=Int32[root]
        while !isempty(stack)
            t=pop!(stack)
            for other in k.cells[t].neighbors
                if other!=0 && other in cells && !(other in connected)
                    push!(connected,other);push!(stack,other)
                end
            end
        end
        if length(connected)!=length(cells)
            empty!(cells);append!(cells,connected)
        end
        empty!(boundary)
        for t in cells,s in 1:4
            f=face(k,t,s);index=findfirst(c->key(c[1])==key(f),boundary)
            if index===nothing
                push!(boundary,(f,Int32(s),k.cells[t].neighbors[s]))
            else
                deleteat!(boundary,index)
            end
        end
        negatives=[i for i in eachindex(boundary) if orientation(k,boundary[i][1],k.points[node])<=0]
    end
    return true
end
function random_cell!(k)
    while true
        t=Int(rand!(k)%UInt32(length(k.cells)))+1
        k.cells[t].vertices[1]!=0 && return Int32(t)
    end
end
function run!(k)
    choice=random_cell!(k)
    pending=Tuple{NTuple{3,Int32},Int32,Int32}[]
    for node in hilbert(k.points,k.count)
        k.cells[choice].vertices[1]==0 && (choice=random_cell!(k))
        seed=walk(k,choice,node)
        while seed==0
            choice=random_cell!(k);seed=walk(k,choice,node)
        end
        cells,boundary=cavity(k,seed,node)
        repair!(k,cells,boundary,node) || throw(ArgumentError("native initial tetrahedralization: invalid cavity"))
        choice=cells[1];empty!(pending)
        for i in eachindex(boundary)
            f,_,other=boundary[i]
            t=i<=length(cells) ? cells[i] : Int32(length(k.cells)+1)
            if t>length(k.cells)
                push!(k.cells,Cell((0,0,0,0),(0,0,0,0),false))
            end
            k.cells[t]=Cell((f...,node),(other,0,0,0),k.cells[t].marked)
            if other!=0
                os=findfirst(s->key(face(k,other,s))==key(f),1:4)
                os===nothing && throw(ArgumentError("native initial tetrahedralization: inconsistent cavity incidence"))
                set_neighbor!(k,other,os,t)
            end
            for s in 2:4
                connect!(k,t,s,pending)
            end
        end
        for i in length(boundary)+1:length(cells)
            c=k.cells[cells[i]];k.cells[cells[i]]=Cell((0,0,0,0),c.neighbors,c.marked)
        end
    end
    output=NTuple{4,Int32}[c.vertices for c in k.cells if c.vertices[1]!=0 && all(i->i<=k.count,c.vertices)]
    result=Matrix{Int32}(undef,4,length(output))
    for (column,cell) in enumerate(output),axis in 1:4
        result[axis,column]=cell[axis]
    end
    return result
end
end

import ..RecoverCDT
import ..Recombine3D

# Receipt of the volume-boundary subdivision write-back — see
# `_model_native_volume_boundary_writeback!` below. `constraints` is the
# literal-certificate-ready subdivided triple list; `nodes`/`node_params`
# assign each recovery-born mesh row its owning entity and parameter;
# `surfaces`/`curves` carry each product's complete post-write-back cell list
# as `(msh, connectivity, label)`; `replaced` lists the dropped source cell
# connectivity per owner so the dim-01 assembly can remove them atomically.
struct _ModelVolumeBoundaryWriteback
    constraints
    nodes::Dict{Int32,Tuple{Int,Int32}}
    node_params::Dict{Int32,Vector{Float64}}
    surfaces::Dict{Int,Vector{Tuple{Int,Vector{Int32},UInt64}}}
    curves::Dict{Int,Vector{Tuple{Int,Vector{Int32},UInt64}}}
    replaced::Dict{Tuple{Int,Int32},Set{Tuple}}
    added::Dict{Tuple{Int,Int32},Vector{Tuple{Int,Vector{Int32},UInt64,Int32}}}
end

# Input rows follow the actual MVertex number ordering. Perturbed working
# coordinates stay inside the kernel; emitted vertices retain their births.
mutable struct _ModelNativeVolumeBirths
    source::Union{Nothing,Mesh}
    node_tags::Vector{UInt64}
    node_high_water::UInt64
    temporary_elements::UInt64
    element_tags::Vector{UInt64}
    element_high_water::UInt64
    cell_source::Union{Nothing,Mesh}
    boundary_writeback::Union{Nothing,_ModelVolumeBoundaryWriteback}
    # Recombine3D receipt: when the tet fill is combined into hex-dominant
    # output this holds the `Combine3DResult`; `element_tags` is then the
    # per-column label vector in `_cache_native_blocks` order and
    # `boundary_writeback` (possibly synthesized) carries the surface
    # tri->quad substitution.
    recombine3d::Union{Nothing,Recombine3D.Combine3DResult}
    # The producer certified the face topology of its tetrahedra (a fill
    # changed only by certified cavity insertions and swaps, or HXT's
    # adjacency): the assembly does not prove it again.
    topology_certified::Bool
    # The producer audited its boundary faces against the consumed Surface
    # cells (`_model_certify_native_volume_constraints` on the final complex,
    # or HXT, whose kernel fails unless every triangle is a facet).
    boundary_certified::Bool
end
_ModelNativeVolumeBirths(node_max::UInt64=UInt64(0),element_max::UInt64=UInt64(0))=
    _ModelNativeVolumeBirths(nothing,UInt64[],node_max,0,UInt64[],element_max,
        nothing,nothing,nothing,false,false)

function _model_native_volume_cell_births!(births,mesh)
    births===nothing && return mesh
    count=UInt64(ntets(mesh))
    last=Base.checked_add(births.element_high_water,count)
    first=births.element_high_water+UInt64(1)
    births.element_tags=collect(first:last)
    births.element_high_water=last
    births.cell_source=mesh
    return mesh
end

# A graft/recovery pass splices a new tetrahedron complex in place of the
# initial fill — the same vertex rows stay bound but the recorded cell source
# no longer names the mesh, which would silently deactivate the refinement
# receipt and leave refinement-born nodes without UIDs. Re-bind the receipt:
# fresh node UIDs for any appended Steiner rows and fresh cell numbers for
# the rebuilt complex.
function _model_native_volume_rebind!(births,mesh)
    births===nothing && return mesh
    births.source===nothing && return mesh
    births.cell_source===mesh && return mesh
    extra=nnodes(mesh)-length(births.node_tags)
    if extra>0
        first_uid=births.node_high_water+UInt64(1)
        births.node_high_water=Base.checked_add(births.node_high_water,
            UInt64(extra))
        append!(births.node_tags,first_uid:births.node_high_water)
    end
    _model_native_volume_cell_births!(births,mesh)
    return mesh
end

struct _ModelVolumeGeometryProduction
    mesh::Union{Mesh,MixedMesh}
    boundary_node_tags::Vector{UInt64}
    node_high_water::UInt64
    temporary_elements::UInt64
    element_tags::Vector{UInt64}
    element_high_water::UInt64
    boundary_writeback::Union{Nothing,_ModelVolumeBoundaryWriteback}
    topology_certified::Bool
    boundary_certified::Bool
end
_ModelVolumeGeometryProduction(mesh,labels,node_high_water,temporary,cells,element_high_water,
    writeback)=_ModelVolumeGeometryProduction(mesh,labels,node_high_water,temporary,cells,
    element_high_water,writeback,false,false)

function _model_volume_geometry_production(mesh,births,caller)
    labels=zeros(UInt64,nnodes(mesh))
    if births.source!==nothing
        source=births.source
        nnodes(mesh)>=nnodes(source) &&
            @view(mesh.coords[:,1:nnodes(source)])==source.coords || throw(ArgumentError(
                "$caller: volume recovery lost its explicit boundary row bindings"))
        length(births.node_tags) in (nnodes(source),nnodes(mesh)) || throw(ArgumentError(
            "$caller: born volume vertex bindings do not cover producer rows"))
        labels[1:length(births.node_tags)].=births.node_tags
    end
    cells=if births.recombine3d!==nothing
        # `element_tags` was remapped to the combined block order when the
        # receipt was adopted; it must cover every emitted dim-3 column.
        total=_volume_cell_count(mesh)
        length(births.element_tags)==total && allunique(births.element_tags) &&
            all(tag->0<tag<=births.element_high_water,births.element_tags) || throw(ArgumentError(
            "$caller: born recombined volume cell bindings do not cover producer cells"))
        copy(births.element_tags)
    elseif births.cell_source!==nothing && births.cell_source.tets==mesh.tets
        length(births.element_tags)==ntets(mesh) && allunique(births.element_tags) &&
            all(tag->0<tag<=births.element_high_water,births.element_tags) || throw(ArgumentError(
            "$caller: born volume cell bindings do not cover producer cells"))
        copy(births.element_tags)
    else
        UInt64[]
    end
    return _ModelVolumeGeometryProduction(mesh,labels,births.node_high_water,
        births.temporary_elements,cells,births.element_high_water,
        births.boundary_writeback,births.topology_certified && mesh isa Mesh,
        births.boundary_certified && mesh isa Mesh)
end

function _model_native_initial_delaunay_fill(surface::Mesh,order,options,caller;
                                             births=nothing,kernel_output=nothing,
                                             build_mesh::Bool=true)
    length(order)==nnodes(surface) && sort(collect(order))==collect(1:nnodes(surface)) ||
        throw(ArgumentError("$caller: native initial boundary order is not a complete row permutation"))
    points=NTuple{3,Float64}[_model_mesh_coordinate(surface,row) for row in order]
    state=options===nothing ? Ref(UInt32(1)) : options.random_state
    factor=options===nothing ? 1e-12 : options.random_factor3d
    kernel=ModelNativeInitialTet.Kernel(points;seed=state[],factor)
    cells=try
        ModelNativeInitialTet.run!(kernel)
    finally
        state[]=kernel.random_state
    end
    if births!==nothing
        # removeBox=false creates eight explicitly numbered temporary MVertices
        # and one MTetrahedron for each live allocator row, including the cube.
        births.node_high_water=max(births.node_high_water,UInt64(kernel.count+8))
        temporary=UInt64(count(cell->cell.vertices[1]!=0,kernel.cells))
        births.temporary_elements=Base.checked_add(births.temporary_elements,temporary)
        births.element_high_water=Base.checked_add(births.element_high_water,temporary)
    end
    kernel_output===nothing || (kernel_output[]=kernel)
    build_mesh || return nothing
    return _model_native_kernel_mesh(surface,order,cells)
end

# The kernel's real cells as a Mesh on the surface rows, each cell oriented
# positively. Only needed when the TetGen pass refuses the Region.
function _model_native_kernel_mesh(surface::Mesh,order,cells::AbstractMatrix)
    mapped=Matrix{Int32}(undef,4,size(cells,2))
    for column in axes(cells,2)
        vertices=ntuple(slot->Int32(order[cells[slot,column]]),4)
        sign=ModelNativeInitialTet.orient3(
            (_model_mesh_coordinate(surface,row) for row in vertices)...)
        sign>0 && (vertices=(vertices[2],vertices[1],vertices[3],vertices[4]))
        for slot in 1:4
            mapped[slot,column]=vertices[slot]
        end
    end
    return Mesh(surface.coords;tets=mapped)
end

# Gmsh's initial set includes actual embedded GVertex/GEdge/GFace products.
# Append by born UID, preserving the boundary prefix and the producer rows.
function _model_native_initial_embedded_input(m,volume,geometry,authority,caller)
    labels=geometry.native_node_tags
    labels===nothing && return geometry
    embeds=get(m.embeds,(3,volume),NTuple{2,Int}[])
    isempty(embeds) && return geometry
    authority isa _ModelMeshAuthority || throw(ArgumentError(
        "$caller: native embedded inputs require actual mesh authority"))
    coordinates=NTuple{3,Float64}[
        _model_mesh_coordinate(geometry.surface,row) for row in 1:nnodes(geometry.surface)]
    tags=copy(labels);rows=Dict(tag=>Int32(row) for (row,tag) in enumerate(tags))
    for (dimension,tag) in embeds
        product=_model_mesh_product(authority,dimension,tag;caller,producer_order=true,shared=true)
        product isa MixedMesh && product.entity_data!==nothing || throw(ArgumentError(
            "$caller: embedded entity ($dimension, $tag) has no actual generated product"))
        for row in 1:nnodes(product)
            uid=product.entity_data.external_node_tags[row]
            uid>0 || throw(ArgumentError("$caller: embedded vertex has no positive born UID"))
            point=_model_mesh_coordinate(product,row)
            previous=get(rows,uid,Int32(0))
            if previous==0
                length(coordinates)<typemax(Int32) || throw(ArgumentError(
                    "$caller: native initial inputs exceed the Int32 node limit"))
                push!(coordinates,point);push!(tags,uid);rows[uid]=Int32(length(tags))
            else
                coordinates[previous]==point || throw(ArgumentError(
                    "$caller: actual embedded vertex $uid has conflicting coordinates"))
            end
        end
    end
    points=Matrix{Float64}(undef,3,length(coordinates))
    for (row,point) in enumerate(coordinates),axis in 1:3
        points[axis,row]=point[axis]
    end
    input=Mesh(points;tris=geometry.surface.tris)
    return merge(geometry,(surface=input,native_node_tags=tags,native_order=sortperm(tags)))
end


# Generator.cpp orients every surface mesh (orientMeshGFace, which also
# applies a Reverse constraint) after Mesh3D, so a Volume meshed in the same
# generate() call hands TetGen each face as the 2-D mesher left it. The
# surface producer records here, per model being meshed, the faces whose
# mesh that orientation reverses (an odd number of reversals); a later call
# meshes a fresh working model and finds none.
const _MODEL_ORIENTATION_FLIPS=WeakKeyDict{Any,Set{Int}}()
const _MODEL_ORIENTATION_FLIPS_LOCK=ReentrantLock()
function _model_record_orientation_flip!(m,tag::Integer)
    lock(_MODEL_ORIENTATION_FLIPS_LOCK) do
        flips=get!(Set{Int},_MODEL_ORIENTATION_FLIPS,m)
        Int(tag) in flips ? delete!(flips,Int(tag)) : push!(flips,Int(tag))
    end
    return nothing
end
function _model_clear_orientation_flip!(m,tag::Integer)
    lock(_MODEL_ORIENTATION_FLIPS_LOCK) do
        flips=get(_MODEL_ORIENTATION_FLIPS,m,nothing)
        flips===nothing || delete!(flips,Int(tag))
    end
    return nothing
end
function _model_orientation_flipped(m,tag::Integer)
    lock(_MODEL_ORIENTATION_FLIPS_LOCK) do
        flips=get(_MODEL_ORIENTATION_FLIPS,m,nothing)
        flips!==nothing && Int(tag) in flips
    end
end

# The record is keyed by model object, outside every field a transaction copy
# carries. A detached producer working on a copy starts from the live record
# and hands back each face whose state it changed, so the merge can replay it
# on the live model before that model's Volumes read it.
function _model_copy_orientation_flips!(target,source)
    lock(_MODEL_ORIENTATION_FLIPS_LOCK) do
        flips=get(_MODEL_ORIENTATION_FLIPS,source,nothing)
        flips===nothing ? delete!(_MODEL_ORIENTATION_FLIPS,target) :
            (_MODEL_ORIENTATION_FLIPS[target]=copy(flips))
    end
    return nothing
end
function _model_orientation_flip_set(m)
    lock(_MODEL_ORIENTATION_FLIPS_LOCK) do
        flips=get(_MODEL_ORIENTATION_FLIPS,m,nothing)
        flips===nothing ? Set{Int}() : copy(flips)
    end
end
function _model_orientation_flip_changes(before::Set{Int},m)
    after=_model_orientation_flip_set(m)
    return sort!([(tag,tag in after) for tag in symdiff(before,after)])
end
function _model_apply_orientation_flips!(m,changes)
    isempty(changes) && return nothing
    lock(_MODEL_ORIENTATION_FLIPS_LOCK) do
        flips=get!(Set{Int},_MODEL_ORIENTATION_FLIPS,m)
        for (tag,flipped) in changes
            flipped ? push!(flips,tag) : delete!(flips,tag)
        end
    end
    return nothing
end

# Gmsh's TetGen/BR region pass (reconstruct, recover, carve, recoverdelaunay,
# optimizemesh) on the native Delaunay kernel. The switch exists for
# comparisons against the earlier fill; the pass is Gmsh's and is on.
const _MODEL_NATIVE_TETGEN_BR=Ref(true)
_model_native_tetgen_br_region(kernel,facets;kwargs...)=ModelNativeTetgenArena.BR.region(kernel,facets;kwargs...)

# The pass on the kernel's own rows; `nothing` when the switch is off, when the
# Region has extra interior points, or when an input needs flips or Steiner
# points to be recovered. `cover` are the embedded segments and facets.
# Steiner points are appended after the surface rows in TetGen's point order.
function _model_native_tetgen_br_fill(surface,order,kernel,caller;cover=nothing,
                                      interior_points=nothing,tetgen_flip=nothing,
                                      tetgen_surface=nothing)
    _MODEL_NATIVE_TETGEN_BR[] || return nothing
    interior_points===nothing || isempty(interior_points) || return nothing
    inverse=Vector{Int32}(undef,length(order))
    for (native,row) in enumerate(order);inverse[row]=Int32(native);end
    flip=tetgen_flip!==nothing && length(tetgen_flip)==size(surface.tris,2)
    # A face oriented after this generate's volume pass reaches TetGen with
    # its second and third vertices exchanged (MTriangle::reverse).
    facets=NTuple{3,Int32}[flip && tetgen_flip[column] ?
        (inverse[surface.tris[1,column]],inverse[surface.tris[3,column]],inverse[surface.tris[2,column]]) :
        (inverse[surface.tris[1,column]],inverse[surface.tris[2,column]],inverse[surface.tris[3,column]])
        for column in axes(surface.tris,2)]
    # MeshDelaunayVolume hands TetGen the Region's faces sorted by tag
    # (`gr->set(allFaces)` from a GEntityPtrLessThan set), each with its
    # triangles in order; a Surface Loop may list them otherwise.
    if tetgen_surface!==nothing && length(tetgen_surface)==length(facets) && !issorted(tetgen_surface)
        facets=facets[sortperm(tetgen_surface;alg=Base.Sort.DEFAULT_STABLE)]
    end
    native(rows)=map(row->inverse[row],rows)
    result=try
        cover===nothing ? _model_native_tetgen_br_region(kernel,facets) :
            _model_native_tetgen_br_region(kernel,facets;
                embedded=NTuple{3,Int32}[native(f) for part in cover.facets for f in part],
                segments=NTuple{2,Int32}[native(s) for part in cover.segments for s in part])
    catch error
        error isa ModelNativeTetgenArena.Unsupported || rethrow()
        return nothing
    end
    count=length(order)
    rows=Vector{Int32}(undef,length(result.mesh.xyz))
    fill!(rows,0)
    for native in 1:count;rows[native]=Int32(order[native]);end
    coords=surface.coords
    if !isempty(result.steiner)
        coords=hcat(surface.coords,Matrix{Float64}(undef,3,length(result.steiner)))
        for (k,(p,x)) in enumerate(result.steiner)
            rows[p]=Int32(nnodes(surface)+k)
            for axis in 1:3;coords[axis,nnodes(surface)+k]=x[axis];end
        end
    end
    cells=Matrix{Int32}(undef,4,length(result.cells))
    for (column,cell) in enumerate(result.cells),slot in 1:4
        row=rows[cell[slot]]
        row==0 && return nothing
        cells[slot,column]=row
    end
    return Mesh(coords;tets=cells)
end

# MeshDelaunayVolume (meshGRegion.cpp) on the Regions connected to `t`
# through shared Surfaces (FindConnectedRegions): one Delaunay of all their
# vertices, one TetGen/BR pass over all their bounding and embedded faces in
# Surface-tag order, and the classification of insertVerticesInRegion. The
# result is kept for the group's other Regions in this generate. Returns the
# initial fill of `t` on its own input rows, or `nothing` for a lone Region
# without embedded faces (its own pass is the same) and for inputs the group
# pass does not model (Steiner points, a Region its components do not match).
# The switch exists for comparisons against
# the per-Region pass.
const _MODEL_NATIVE_GROUP_FILL=Ref(true)

# One group's cells per Region (vertex UIDs, TetGen's pool order), or
# `nothing` when the group pass does not apply; `pending` are the Regions
# that have not taken theirs yet.
struct _ModelNativeGroupRun
    cells::Union{Nothing,Dict{Int,Vector{NTuple{4,UInt64}}}}
    pending::Set{Int}
end

# FindConnectedRegions on the whole model (`_model_region_groups`): the sorted
# boundary Surfaces of each Region, the meshed Regions connected to it, and
# the Surfaces that bound any Region.
struct _ModelRegionGroups
    faces::Dict{Int,Vector{Int}}
    groups::Dict{Int,Vector{Int}}
    bounding::Set{Int}
end

# The longest (or shortest) edge at each vertex of each model face
# (`_model_face_sizes`). Entries of one vertex are linked: `first[uid]` is
# the last one added, `next[i]` the one before entry `i`, 0 ends the list.
struct _ModelFaceSizes
    minimize::Bool
    first::Dict{UInt64,Int32}
    next::Vector{Int32}
    faces::Vector{Int}
    edges::Vector{Float64}
end

# What the Regions of one volume pass share. Each part reads the whole model,
# so a pass over many Regions must build it once, not once per Region. The
# pass is known by its mesh input and lives in the task's
# `:tessella_native_group_fills`, which generate opens and drops.
mutable struct _ModelVolumePass
    const input::_ModelMeshAuthority
    const runs::Dict{Vector{Int},_ModelNativeGroupRun}
    regions::Union{Nothing,_ModelRegionGroups}
    face_sizes::Union{Nothing,_ModelFaceSizes}
end

function _model_volume_pass(input::_ModelMeshAuthority)
    pass=get(task_local_storage(),:tessella_native_group_fills,nothing)
    pass isa _ModelVolumePass && pass.input===input && return pass
    pass=_ModelVolumePass(input,Dict{Vector{Int},_ModelNativeGroupRun}(),nothing,nothing)
    task_local_storage(:tessella_native_group_fills,pass)
    return pass
end

function _model_volume_embeds_a_face(m,r::Int)
    for (d,_) in get(m.embeds,(3,r),NTuple{2,Int}[])
        d==2 && return true
    end
    return false
end

function _model_native_group_fill(m,t,caller;_mesh_input,options,births,initial_geometry)
    _MODEL_NATIVE_GROUP_FILL[] || return nothing
    initial_geometry.native_node_tags===nothing && return nothing
    _mesh_input isa _ModelMeshAuthority || return nothing
    group=_model_hxt_group(m,t,caller;_mesh_input)
    length(group)==1 && !_model_volume_embeds_a_face(m,t) && return nothing
    runs=_model_volume_pass(_mesh_input).runs
    run=get(runs,group,nothing)
    if run===nothing
        cells=try
            _model_native_group_cells(m,group,caller;_mesh_input,options,births)
        catch error
            error isa ModelNativeTetgenArena.Unsupported || rethrow()
            nothing
        end
        run=_ModelNativeGroupRun(cells,Set(group))
        runs[group]=run
    end
    delete!(run.pending,t)
    isempty(run.pending) && delete!(runs,group)
    run.cells===nothing && return nothing
    mine=get(run.cells,t,nothing)
    mine===nothing && return nothing
    return _model_native_group_region_mesh(initial_geometry.surface,
        initial_geometry.native_node_tags,mine)
end

# A Region's cells of the group pass on the Region's own input rows.
function _model_native_group_region_mesh(surface::Mesh,tags::Vector{UInt64},
                                         mine::Vector{NTuple{4,UInt64}})
    rows=Dict{UInt64,Int32}()
    sizehint!(rows,length(tags))
    for (row,uid) in enumerate(tags);rows[uid]=Int32(row);end
    tets=Matrix{Int32}(undef,4,length(mine))
    for (column,cell) in enumerate(mine),slot in 1:4
        row=get(rows,cell[slot],Int32(0))
        row==0 && return nothing
        tets[slot,column]=row
    end
    return Mesh(surface.coords;tets)
end

# The group's cells per Region, as tuples of vertex UIDs, in TetGen's pool
# order; `nothing` when a component is not a Region or recovery added points.
# meshGRegionBoundaryRecovery numbers TetGen's input points in MVertex
# order (the UIDs) and hands it the faces as a GEntityPtrLessThan set.
function _model_native_group_cells(m,group::Vector{Int},caller;_mesh_input,options,births)
    regions=_model_region_groups(m,caller;_mesh_input)
    region_faces=regions.faces
    surfaces=Int[]
    for r in group
        append!(surfaces,region_faces[r])
        for (d,e) in get(m.embeds,(3,r),NTuple{2,Int}[])
            d==2 && push!(surfaces,e)
        end
    end
    sort!(unique!(surfaces))
    # buildFaceSearchStructure: the faces of every Region of the model stop
    # the classification; embedded faces do not.
    barrier=regions.bounding
    coordinate=Dict{UInt64,NTuple{3,Float64}}()
    faces=NTuple{3,UInt64}[]
    marks=Int[]
    for s in surfaces
        product=_model_mesh_product(_mesh_input,2,s;caller,producer_order=true,shared=true)
        product isa MixedMesh && product.entity_data!==nothing || return nothing
        uid=product.entity_data.external_node_tags
        for row in 1:nnodes(product)
            coordinate[uid[row]]=_model_mesh_coordinate(product,row)
        end
        flipped=_model_orientation_flipped(m,s)
        for face in _volume_boundary_faces(product)
            a,b,c=uid[face[1]],uid[face[2]],uid[face[3]]
            push!(faces,flipped ? (a,c,b) : (a,b,c));push!(marks,s)
        end
    end
    # The embedded Points and the cells of the embedded Curves.
    lines=NTuple{2,UInt64}[]
    for r in group, (d,e) in get(m.embeds,(3,r),NTuple{2,Int}[])
        d==2 && continue
        product=_model_mesh_product(_mesh_input,d,e;caller,producer_order=true,shared=true)
        product isa MixedMesh && product.entity_data!==nothing || return nothing
        uid=product.entity_data.external_node_tags
        for row in 1:nnodes(product)
            coordinate[uid[row]]=_model_mesh_coordinate(product,row)
        end
        for block in product.blocks
            block.msh==1 || continue
            append!(lines,(uid[a],uid[b]) for (a,b) in eachcol(block.nodes))
        end
    end
    uids=sort!(collect(keys(coordinate)))
    native=Dict{UInt64,Int32}()
    sizehint!(native,length(uids))
    coords=Matrix{Float64}(undef,3,length(uids))
    for (k,u) in enumerate(uids)
        native[u]=Int32(k)
        p=coordinate[u]
        coords[1,k]=p[1];coords[2,k]=p[2];coords[3,k]=p[3]
    end
    kernel_ref=Ref{ModelNativeInitialTet.Kernel}()
    _model_native_initial_delaunay_fill(Mesh(coords),collect(1:length(uids)),options,caller;
        births,kernel_output=kernel_ref,build_mesh=false)
    facets=Vector{NTuple{3,Int32}}(undef,length(faces))
    for (i,f) in enumerate(faces)
        facets[i]=(native[f[1]],native[f[2]],native[f[3]])
    end
    points=NTuple{3,Float64}[Tuple(x) for x in eachcol(coords)]
    segments=NTuple{2,Int32}[s for (a,b) in unique!(lines)
                             for s in _split_at_points(points,(native[a],native[b]))]
    result=ModelNativeTetgenArena.BR.region_group(kernel_ref[],facets,marks,barrier;segments)
    isempty(result.steiner) || return nothing
    # getRegionFromBoundingFaces: a component is the Region whose faces are
    # exactly the bounding faces it touches; any other is void.
    owner=zeros(Int,length(result.faces))
    for (c,touched) in enumerate(result.faces)
        for r in group
            region_faces[r]==touched && (owner[c]=r;break)
        end
    end
    cells=Dict{Int,Vector{NTuple{4,UInt64}}}()
    for r in group;cells[r]=NTuple{4,UInt64}[];end
    count=length(uids)
    for (cell,c) in zip(result.cells,result.component)
        r=owner[c]
        r==0 && continue
        (1<=cell[1]<=count && 1<=cell[2]<=count && 1<=cell[3]<=count &&
         1<=cell[4]<=count) || return nothing
        push!(cells[r],(uids[cell[1]],uids[cell[2]],uids[cell[3]],uids[cell[4]]))
    end
    return cells
end

function _model_native_recovered_volume_fill(surface,order,kernel,caller)
    inverse=Vector{Int32}(undef,length(order))
    for (native,row) in enumerate(order);inverse[row]=Int32(native);end
    facets=NTuple{3,Int32}[(inverse[surface.tris[1,column]],
        inverse[surface.tris[2,column]],inverse[surface.tris[3,column]])
        for column in axes(surface.tris,2)]
    recovered=ModelNativeTetgenArena.recover_convex(kernel,facets)
    ModelNativeTetgenArena.improve_quality32!(recovered.arena)
    ModelNativeTetgenArena.consistency(recovered.arena) || throw(ArgumentError(
        "$caller: native recovered quality flips lost reciprocal face bonds"))
    ordered_cells,_=ModelNativeTetgenArena.real_cells(recovered.arena)
    cells=Matrix{Int32}(undef,4,length(ordered_cells))
    for (column,cell) in enumerate(ordered_cells)
        vertices=ntuple(slot->Int32(order[cell[slot]]),4)
        sign=ModelNativeInitialTet.orient3(
            (_model_mesh_coordinate(surface,row) for row in vertices)...)
        sign>0 && (vertices=(vertices[2],vertices[1],vertices[3],vertices[4]))
        for slot in 1:4;cells[slot,column]=vertices[slot];end
    end
    return Mesh(surface.coords;tets=cells)
end

# Actual lower cell labels bind their vertices through UID, independently of
# CAD proximity, public renumbering, producer order, and geometric coverage.
function _model_native_volume_input_constraints(m,volume,geometry,authority,caller)
    tags=geometry.native_node_tags
    tags!==nothing && allunique(tags) && length(tags)==nnodes(geometry.surface) ||
        throw(ArgumentError("$caller: actual Volume[$volume] lacks unique initial row bindings"))
    rows=Dict(uid=>Int32(row) for (row,uid) in enumerate(tags))
    _,curves,surfaces,sheet_points,sheet_curves,boundaries=
        _model_volume_embedding_inventory(m,volume,caller)
    boundary_set=Set(abs.(boundaries))
    outer=Tuple{Int,UInt64,NTuple{3,Int32}}[]
    embedded=Tuple{Int,UInt64,NTuple{3,Int32}}[]
    edges=Tuple{Int,UInt64,Tuple{Int32,Int32}}[]
    function actual_row(product,row)
        uid=product.entity_data.external_node_tags[row]
        target=get(rows,uid,Int32(0))
        target>0 || throw(ArgumentError(
            "$caller: actual Volume[$volume] input omits lower vertex $uid"))
        all(axis->isequal(product.coords[axis,row],geometry.surface.coords[axis,target]),1:3) ||
            throw(ArgumentError("$caller: actual lower vertex $uid changed coordinates"))
        return target
    end
    for surface in surfaces
        product=_model_mesh_product(authority,2,surface;caller,shared=true)
        product isa MixedMesh && product.entity_data!==nothing || throw(ArgumentError(
            "$caller: actual Surface[$surface] lacks its generated cell product"))
        destination=surface in boundary_set ? outer : embedded
        _model_native_constraint_faces!(destination,surface,product::MixedMesh,actual_row,caller)
    end
    for curve in curves
        product=_model_mesh_product(authority,1,curve;caller,shared=true)
        product===nothing && continue
        _model_native_constraint_edges!(edges,curve,product::MixedMesh,actual_row,caller)
    end
    for surface in surfaces
        points=sheet_points[surface]
        lines=sheet_curves[surface]
        (isempty(points) || isempty(lines)) && continue
        # The face producer preserves independently embedded Line cells.
        # A Point carried by the same sheet can split a Line's realization
        # in the tetrahedra. Bind that Point by its actual UID, then certify
        # all subedges against the sheet and the final tetrahedra.
        faces=surface in boundary_set ? outer : embedded
        rows_on_sheet,sheet_edges=_model_projection_face_topology(
            face for (tag,_,face) in faces if tag==surface)
        candidates=Int32[]
        for point in points
            product=_model_mesh_product(authority,0,point;caller,shared=true)
            product===nothing && continue
            for block in product.blocks, node in block.nodes
                row=actual_row(product,node)
                row in rows_on_sheet && push!(candidates,row)
            end
        end
        isempty(candidates) && continue
        unique!(candidates)
        for index in eachindex(edges)
            curve,label,edge=edges[index]
            curve in lines && !(minmax(edge...) in sheet_edges) || continue
            chain=_model_sheet_line_chain(geometry.surface,edge,candidates,sheet_edges)
            chain===nothing && throw(ArgumentError(
                "$caller: Surface[$surface] lost actual embedded Curve[$curve] Line cell $label"))
            edges[index]=(curve,label,(chain[1],chain[2]))
            for i in 2:length(chain)-1
                push!(edges,(curve,label,(chain[i],chain[i+1])))
            end
        end
    end
    return (outer_faces=outer,embedded_faces=embedded,edges=edges)
end

# Only exact collinearity and a strictly ordered, gap-free chain of actual
# sheet edges justify replacing a Line chord in the volume certificate.
function _model_sheet_line_chain(mesh,edge,candidates,sheet_edges)
    u,v=edge
    p,q=_pt3(mesh,u),_pt3(mesh,v)
    axis=argmax(abs.(q.-p))
    lo,hi=minmax(p[axis],q[axis])
    chain=Int32[u]
    for row in candidates
        x=_pt3(mesh,row)
        lo<x[axis]<hi || continue
        all(i->i==axis || orient2((p[axis],p[i]),(q[axis],q[i]),
                                   (x[axis],x[i]))==0,1:3) || continue
        push!(chain,row)
    end
    length(chain)>1 || return nothing
    push!(chain,v)
    sort!(chain;by=row->mesh.coords[axis,row],rev=p[axis]>q[axis])
    for i in 1:length(chain)-1
        a,b=chain[i],chain[i+1]
        mesh.coords[axis,a]!=mesh.coords[axis,b] || return nothing
        minmax(a,b) in sheet_edges || return nothing
    end
    return chain
end

# The bodies of the two loops above, behind a typed product: the product
# lookup is not inferred, and each row binding was a dynamic call.
function _model_native_constraint_faces!(destination,surface,product::MixedMesh,actual_row,caller)
    folded_faces=_volume_boundary_faces(product)
    cursor=1
    for (block,labels) in zip(product.blocks,product.entity_data.external_element_tags)
        block.msh in (2,3) || isempty(block.nodes) || throw(ArgumentError(
            "$caller: actual Surface[$surface] requires linear Triangle or Quad cells"))
        for (column,label) in enumerate(labels)
            # Use the same Triangle/Quad diagonal policy as the PLC builder.
            count=block.msh==2 ? 1 : 2
            for index in cursor:(cursor+count-1)
                face=folded_faces[index]
                push!(destination,(surface,label,(actual_row(product,face[1]),
                    actual_row(product,face[2]),actual_row(product,face[3]))))
            end
            cursor+=count
        end
    end
    return destination
end

function _model_native_constraint_edges!(edges,curve,product::MixedMesh,actual_row,caller)
    for (block,labels) in zip(product.blocks,product.entity_data.external_element_tags)
        block.msh==1 || isempty(block.nodes) || throw(ArgumentError(
            "$caller: actual Curve[$curve] requires linear Line cells"))
        for (column,label) in enumerate(labels)
            edge=(actual_row(product,block.nodes[1,column]),actual_row(product,block.nodes[2,column]))
            push!(edges,(curve,label,edge))
        end
    end
    return edges
end

# Certify the exact FEM incidences that generation promises to retain. A
# positive, closed, unit-volume tet mesh can still fail every published PLC cell.
function _model_certify_native_volume_constraints(mesh,constraints,volume,caller)
    mesh isa Mesh || throw(ArgumentError("$caller: actual Volume constraints require a tetrahedral mesh"))
    faces=_sorted_tet_faces(mesh.tets)
    for (surface,label,face) in constraints.outer_faces
        _tet_face_count(faces,_sorted_face3(face...))==1 || throw(ArgumentError(
            "$caller: Volume[$volume] lost actual boundary Surface[$surface] cell $label"))
    end
    # Every listed cell is a single-incidence face; the boundary is exactly
    # those cells when it has no other face and no cell is listed twice.
    expected=Set(_sorted_face3(face...) for (_,_,face) in constraints.outer_faces)
    single=0;position=1;total=length(faces)
    @inbounds while position<=total
        next=position+1
        while next<=total && faces[next]==faces[position]
            next+=1
        end
        next-position==1 && (single+=1)
        position=next
    end
    single==length(expected) || throw(ArgumentError(
        "$caller: Volume[$volume] tetrahedron boundary differs from its actual Surface cells"))
    for (surface,label,face) in constraints.embedded_faces
        _tet_face_count(faces,_sorted_face3(face...))==2 || throw(ArgumentError(
            "$caller: Volume[$volume] lost actual embedded Surface[$surface] cell $label"))
    end
    if !isempty(constraints.edges)
        required=Set(minmax(edge...) for (_,_,edge) in constraints.edges)
        # Only an edge between two curve rows can be a required cell.
        marked=falses(size(mesh.coords,2))
        for edge in required
            marked[edge[1]]=true;marked[edge[2]]=true
        end
        found=Set{Tuple{Int32,Int32}}()
        sizehint!(found,length(required))
        tets=mesh.tets
        @inbounds for column in axes(tets,2),first in 1:3
            head=tets[first,column]
            marked[head] || continue
            for last in first+1:4
                tail=tets[last,column]
                marked[tail] || continue
                edge=minmax(head,tail)
                edge in required && push!(found,edge)
            end
        end
        for (curve,label,edge) in constraints.edges
            minmax(edge...) in found || throw(ArgumentError(
                "$caller: Volume[$volume] lost actual Curve[$curve] Line cell $label"))
        end
    end
    return nothing
end

# The dim-3 face incidence over a combined hex-dominant complex: every odd-
# incidence triangle is a boundary face, every odd-incidence quadrangle is a
# boundary face whose two realized triangle halves cover the consumed lower
# cells upstream's recombined output still certifies against the faces.
function _model_mixed_volume_faces(mesh::MixedMesh)
    tris=Dict{NTuple{3,Int32},Int}()
    quads=Dict{NTuple{4,Int32},Int}()
    for block in mesh.blocks
        block isa ElementBlock || continue
        faces=get(_VOLUME_CELL_FACES,Int(block.msh),nothing)
        faces===nothing && continue
        for cell in axes(block.nodes,2),face in faces
            if length(face)==3
                key=_sorted_face3(block.nodes[face[1],cell],
                                  block.nodes[face[2],cell],
                                  block.nodes[face[3],cell])
                tris[key]=get(tris,key,0)+1
            else
                key=Tuple(sort!(Int32[block.nodes[face[slot],cell]
                                      for slot in 1:4]))
                quads[key]=get(quads,key,0)+1
            end
        end
    end
    return tris,quads
end

# The 6 triangulation halves of a quadrilateral face set (both diagonals of
# the (a,b,c,d) cyclic set): (a,b,c),(a,c,d),(a,b,d),(b,c,d) — every sorted
# 3-subset of the four corners.
@inline function _quad_face_halves(q::NTuple{4,Int32})
    a,b,c,d=q
    return (_sorted_face3(a,b,c),_sorted_face3(a,c,d),
            _sorted_face3(a,b,d),_sorted_face3(b,c,d))
end

function _model_certify_native_volume_constraints(mesh::MixedMesh,constraints,
                                                  volume,caller)
    tris,quads=_model_mixed_volume_faces(mesh)
    btri=Set(face for (face,count) in tris if count==1)
    bquad=Set(face for (face,count) in quads if count==1)
    # A boundary quadrangle covers the two triangles of whichever diagonal
    # the consumed lower product emitted; every constraint triangle that is
    # not itself a boundary face must be a half of a boundary quadrangle
    # whose complementary half is also declared.
    expected=Set(_sorted_face3(face...) for (_,_,face) in constraints.outer_faces)
    realized=Set{NTuple{3,Int32}}(btri)
    # A boundary quadrangle covers whichever two declared triangles actually
    # triangulated its region — the cyclic order (and so the diagonal) is
    # recoverable only from the declared halves themselves, so every declared
    # 3-subset of the quad corners counts as realized.
    quad_halves=Set{NTuple{3,Int32}}()
    for q in bquad,h in _quad_face_halves(q)
        push!(quad_halves,h)
    end
    for f in expected
        f in quad_halves && push!(realized,f)
    end
    half_quad=Dict{NTuple{3,Int32},NTuple{4,Int32}}()
    for q in bquad,h in _quad_face_halves(q)
        half_quad[h]=q
    end
    for (surface,label,face) in constraints.outer_faces
        f=_sorted_face3(face...)
        f in realized || throw(ArgumentError(
            "$caller: Volume[$volume] lost actual boundary Surface[$surface] " *
            "cell $label face=$f"))
    end
    expected==realized || throw(ArgumentError(
        "$caller: Volume[$volume] combined boundary differs from its actual Surface cells"))
    for (surface,label,face) in constraints.embedded_faces
        f=_sorted_face3(face...)
        get(tris,f,0)==2 || get(half_quad,f,nothing)!==nothing ||
            throw(ArgumentError(
                "$caller: Volume[$volume] lost actual embedded Surface[$surface] cell $label"))
    end
    if !isempty(constraints.edges)
        required=Set(minmax(edge...) for (_,_,edge) in constraints.edges)
        found=Set{Tuple{Int32,Int32}}()
        for block in mesh.blocks
            block isa ElementBlock || continue
            edges=get(_VOLUME_CELL_EDGES,Int(block.msh),nothing)
            edges===nothing && continue
            for cell in axes(block.nodes,2),e in edges
                edge=minmax(block.nodes[e[1],cell],block.nodes[e[2],cell])
                edge in required && push!(found,edge)
            end
        end
        for (curve,label,edge) in constraints.edges
            minmax(edge...) in found || throw(ArgumentError(
                "$caller: Volume[$volume] lost actual Curve[$curve] Line cell $label"))
        end
    end
    return nothing
end


# ---------------------------------------------------------------------------
# Volume-boundary subdivision write-back
#
# Constrained recovery (the float Steiner fill, the exact conforming-Delaunay
# backend, gmsh-delaunay refinement) may place Steiner vertices on the PLC: a
# declared Surface cell (a,b,c) arrives on the tetrahedron boundary as the
# children (a,b,s), (b,c,s), (c,a,s) — a conforming triangulation of the same
# coplanar region, never a moved boundary. `_model_certify_native_volume_
# constraints` keeps its literal incidence audit (the same check meshGRegion
# runs against recovered MFace objects); what must change is the product the
# audit sees. Upstream recovers the boundary and writes the recovered children
# back onto each GFace/GEdge — new MVertex owners, fresh MFace/MEdge labels,
# stored curve discretizations — which is the dimension-2 analogue of
# `_model_surface_boundary_writeback!` (ModelMesh1D.jl). This routine derives
# that write-back from the recovered mesh:
#
#   * every tetrahedron boundary face is attributed to exactly one declared
#     Surface's exact coplanar regions (`RecoverCDT.build_regions` +
#     `in_region_closed` on the rational centroid — plane membership uses a
#     Float64 tolerance only where an exact-rational Steiner preimage was
#     rounded ~1 ulp off its supporting plane);
#   * every lost Curve cell is recovered as a chain of tet edges over the
#     same segment;
#   * the pieces of embedded cells are known from the fill (`cover`, one entry
#     per embedded face and per edge of `constraints`), not searched for;
#   * each recovery-born boundary vertex is assigned its owning entity —
#     (1, Curve) on a realized crease chain, else the single Surface whose
#     region contains it (the smallest tag when coplanar siblings share an
#     edge, mirroring the ambiguous-vertex convention);
#   * children inherit fresh cell labels minted through the births element
#     high-water so publication keeps UID uniqueness;
#   * the receipt carries the complete subdivided cell lists, the dropped
#     source connectivity, node owners and parameters so the dim-01 assembly
#     can replace the written-back products atomically.
#
# It returns `(constraints, receipt)`; `constraints` is the literal-
# certificate-ready triple list (kept cells plus children) that
# `_model_certify_native_volume_constraints` audits unchanged. `receipt` is
# `nothing` when the recovered boundary already matched the declared cells.
# `persist=false` derives the subdivided constraints without consuming
# allocator labels or stored curve discretizations (used by the mid-pipeline
# audit before refinement can subdivide the boundary again).
# ---------------------------------------------------------------------------

# Exact plane membership first; the Float64 distance only admits the ~1 ulp
# rounding between an exact-rational Steiner preimage and its output image.
@inline function _model_volume_wb_on_plane(plane,pt,tol::Float64)
    RecoverCDT.side(plane,pt)==0 && return true
    n=plane.N;a0=plane.A0
    nx=Float64(n[1]);ny=Float64(n[2]);nz=Float64(n[3])
    norm=sqrt(nx*nx+ny*ny+nz*nz)
    norm==0.0 && return false
    dist=abs(nx*(Float64(pt[1])-Float64(a0[1]))+
             ny*(Float64(pt[2])-Float64(a0[2]))+
             nz*(Float64(pt[3])-Float64(a0[3])))/norm
    return dist<=tol
end

# 2D barycentric weights of `p` on triangle (a,b,c) projected on the dominant
# axis. `nothing` for a degenerate triangle; weights are Float64.
function _model_volume_wb_barycentric(p,a,b,c)
    ax,ay,az=a;bx,by,bz=b;cx,cy,cz=c
    nx=(by-ay)*(cz-az)-(bz-az)*(cy-ay)
    ny=(bz-az)*(cx-ax)-(bx-ax)*(cz-az)
    nz=(bx-ax)*(cy-ay)-(by-ay)*(cx-ax)
    drop=abs(nx)>=abs(ny) ? (abs(nx)>=abs(nz) ? 1 : 3) :
                            (abs(ny)>=abs(nz) ? 2 : 3)
    proj(q)=drop==1 ? (q[2],q[3]) : (drop==2 ? (q[1],q[3]) : (q[1],q[2]))
    a2,b2,c2,p2=proj(a),proj(b),proj(c),proj(p)
    d=(b2[1]-a2[1])*(c2[2]-a2[2])-(b2[2]-a2[2])*(c2[1]-a2[1])
    isfinite(d) && d!=0.0 || return nothing
    w1=((b2[1]-p2[1])*(c2[2]-p2[2])-(b2[2]-p2[2])*(c2[1]-p2[1]))/d
    w2=((c2[1]-p2[1])*(a2[2]-p2[2])-(c2[2]-p2[2])*(a2[1]-p2[1]))/d
    return (w1,w2,1.0-w1-w2)
end

# The declared Surface/Curve cell list the constraint triples came from.
# With the mesh authority this replays the producer fold used by
# `_model_native_volume_input_constraints`, carrying the product rows (for
# parameter interpolation) and physical tags. Without it (bare-constraint
# unit tests) every entry is treated as its own linear cell.
function _model_volume_wb_constraint_cells(volume,constraints,geometry,authority,caller;
                                           embedded::Bool=false)
    declared=embedded ? vcat(constraints.outer_faces,constraints.embedded_faces) :
        constraints.outer_faces
    surfaces=Dict{Int,Vector{NamedTuple}}()
    curves=Dict{Int,Vector{NamedTuple}}()
    surface_order=Int[];curve_order=Int[]
    if authority===nothing
        for (surface,label,face) in declared
            haskey(surfaces,surface) || push!(surface_order,surface)
            push!(get!(surfaces,surface,NamedTuple[]),
                (label=label,msh=2,conn=Int32[face...],faces=[face],
                 rows=Int32[],face_rows=NTuple{3,Int32}[],physical=Int32(0)))
        end
        for (curve,label,edge) in constraints.edges
            haskey(curves,curve) || push!(curve_order,curve)
            push!(get!(curves,curve,NamedTuple[]),
                (label=label,msh=1,conn=Int32[edge[1],edge[2]],
                 rows=Int32[],physical=Int32(0)))
        end
        return surfaces,curves,surface_order,curve_order
    end
    tags=geometry.native_node_tags
    tags!==nothing && length(tags)==nnodes(geometry.surface) ||
        throw(ArgumentError("$caller: actual Volume[$volume] lacks unique initial row bindings"))
    rows=Dict(uid=>Int32(row) for (row,uid) in enumerate(tags))
    slabels=Dict{Int,Set{UInt64}}();clabels=Dict{Int,Set{UInt64}}()
    for (surface,label,_) in declared
        push!(get!(slabels,surface,Set{UInt64}()),label)
    end
    for (curve,label,_) in constraints.edges
        push!(get!(clabels,curve,Set{UInt64}()),label)
    end
    function actual_row(product,prow)
        uid=product.entity_data.external_node_tags[prow]
        target=get(rows,uid,Int32(0))
        target>0 || throw(ArgumentError(
            "$caller: actual Volume[$volume] input omits lower vertex $uid"))
        return target
    end
    for surface in sort!(collect(keys(slabels)))
        product=_model_mesh_product(authority,2,surface;caller,shared=true)
        product isa MixedMesh && product.entity_data!==nothing || throw(ArgumentError(
            "$caller: actual Surface[$surface] lacks its generated cell product"))
        folded=_volume_boundary_faces(product)
        cells=NamedTuple[];cursor=1
        for (block,labels) in zip(product.blocks,product.entity_data.external_element_tags)
            block.msh in (2,3) || isempty(block.nodes) || throw(ArgumentError(
                "$caller: actual Surface[$surface] requires linear Triangle or Quad cells"))
            for (column,label) in enumerate(labels)
                count=block.msh==2 ? 1 : 2
                conn=Int32[actual_row(product,block.nodes[i,column])
                           for i in 1:size(block.nodes,1)]
                prows=Int32[block.nodes[i,column] for i in 1:size(block.nodes,1)]
                faces=NTuple{3,Int32}[];frows=NTuple{3,Int32}[]
                for index in cursor:(cursor+count-1)
                    face=folded[index]
                    push!(faces,ntuple(i->Int32(actual_row(product,face[i])),3))
                    push!(frows,ntuple(i->Int32(face[i]),3))
                end
                cursor+=count
                push!(cells,(label=label,msh=Int(block.msh),conn=conn,faces=faces,
                             rows=prows,face_rows=frows,
                             physical=Int32(block.tags[column])))
            end
        end
        surfaces[surface]=cells;push!(surface_order,surface)
    end
    for curve in sort!(collect(keys(clabels)))
        product=_model_mesh_product(authority,1,curve;caller,shared=true)
        product===nothing && continue
        cells=NamedTuple[]
        for (block,labels) in zip(product.blocks,product.entity_data.external_element_tags)
            block.msh==1 || continue
            for (column,label) in enumerate(labels)
                prows=Int32[block.nodes[1,column],block.nodes[2,column]]
                conn=Int32[actual_row(product,prows[1]),actual_row(product,prows[2])]
                push!(cells,(label=label,msh=1,conn=conn,rows=prows,
                             physical=Int32(block.tags[column])))
            end
        end
        curves[curve]=cells;push!(curve_order,curve)
    end
    return surfaces,curves,surface_order,curve_order
end

# A child face's emitted winding follows its parent region's declared
# orientation: identical signed projected orient2 in exact arithmetic.
function _model_volume_wb_orient(face,region,pts)
    drop=region.plane.drop
    sign=RecoverCDT.orient2(RecoverCDT.proj2(pts[Int(face[1])],drop),
                            RecoverCDT.proj2(pts[Int(face[2])],drop),
                            RecoverCDT.proj2(pts[Int(face[3])],drop))
    sign==0 && return face
    a,b,c=region.tris[1]
    reference=RecoverCDT.orient2(RecoverCDT.proj2(pts[a],drop),
                                 RecoverCDT.proj2(pts[b],drop),
                                 RecoverCDT.proj2(pts[c],drop))
    sign==reference && return face
    return (face[1],face[3],face[2])
end

# Physical tag a child face inherits: the first dropped cell whose folded
# face contains its centroid in 2D barycentric coordinates, else the first
# dropped cell's tag (a straddling child keeps the region's physical).
function _model_volume_wb_parent_physical(mesh,face,dropped_cells)
    isempty(dropped_cells) && return Int32(0)
    center=((mesh.coords[1,face[1]]+mesh.coords[1,face[2]]+mesh.coords[1,face[3]])/3,
            (mesh.coords[2,face[1]]+mesh.coords[2,face[2]]+mesh.coords[2,face[3]])/3,
            (mesh.coords[3,face[1]]+mesh.coords[3,face[2]]+mesh.coords[3,face[3]])/3)
    for cell in dropped_cells
        for folded in cell.faces
            w=_model_volume_wb_barycentric(center,_pt3(mesh,folded[1]),
                _pt3(mesh,folded[2]),_pt3(mesh,folded[3]))
            w===nothing && continue
            all(x->x>=-1e-9,w) && return cell.physical
        end
    end
    return dropped_cells[1].physical
end

# Parameter for a recovery-born vertex: the declared parametrization first,
# then barycentric interpolation inside a containing declared cell (Surface)
# or along the lost cell's segment (Curve) when the authority supplies
# product parameters.
function _model_volume_wb_param(m,volume,owner,row,mesh,authority,
                                surface_cells,curve_cells,caller)
    owner[1] in (1,2) || return nothing
    point=collect(_pt3(mesh,row))
    value=try
        model_parametrization(m,owner[1],Int(owner[2]),point)
    catch err
        err isa InterruptException && rethrow()
        nothing
    end
    value!==nothing && all(isfinite,value) && return Float64.(value)
    authority===nothing && return nothing
    if owner[1]==2
        surface=Int(owner[2])
        product=_model_mesh_product(authority,2,surface;caller,shared=true)
        product isa MixedMesh && product.entity_data!==nothing || return nothing
        params=product.entity_data.node_parametric
        params===nothing && return nothing
        for cell in get(surface_cells,surface,NamedTuple[])
            isempty(cell.rows) && continue
            for (fi,face) in enumerate(cell.faces)
                w=_model_volume_wb_barycentric(
                    _pt3(mesh,row),_pt3(mesh,face[1]),_pt3(mesh,face[2]),
                    _pt3(mesh,face[3]))
                w===nothing && continue
                all(x->x>=-1e-9,w) || continue
                prows=cell.face_rows[fi]
                p1=params[prows[1]];p2=params[prows[2]];p3=params[prows[3]]
                (p1===nothing || p2===nothing || p3===nothing) && continue
                interpolated=[w[1]*p1[k]+w[2]*p2[k]+w[3]*p3[k]
                              for k in eachindex(p1)]
                all(isfinite,interpolated) || continue
                return interpolated
            end
        end
        return nothing
    end
    curve=Int(owner[2])
    product=_model_mesh_product(authority,1,curve;caller,shared=true)
    product isa MixedMesh && product.entity_data!==nothing || return nothing
    params=product.entity_data.node_parametric
    params===nothing && return nothing
    p=_pt3(mesh,row)
    for cell in get(curve_cells,curve,NamedTuple[])
        isempty(cell.rows) && continue
        u,v=cell.conn
        pu,pv=_pt3(mesh,u),_pt3(mesh,v)
        seg=(pv[1]-pu[1],pv[2]-pu[2],pv[3]-pu[3])
        len2=seg[1]*seg[1]+seg[2]*seg[2]+seg[3]*seg[3]
        len2==0.0 && continue
        alpha=((p[1]-pu[1])*seg[1]+(p[2]-pu[2])*seg[2]+(p[3]-pu[3])*seg[3])/len2
        (alpha<-1e-9 || alpha>1+1e-9) && continue
        tu=params[cell.rows[1]];tv=params[cell.rows[2]]
        (tu===nothing || tv===nothing || isempty(tu) || isempty(tv)) && continue
        interpolated=[tu[k]+alpha*(tv[k]-tu[k]) for k in eachindex(tu)]
        all(isfinite,interpolated) || continue
        return interpolated
    end
    return nothing
end

function _model_native_volume_boundary_writeback!(m,volume,mesh::Mesh,constraints,
                                                 geometry,authority,births,
                                                 caller;persist::Bool=true,cover=nothing)
    single=_single_tet_faces(mesh.tets)
    declared=Set(_sorted_face3(face...) for (_,_,face) in constraints.outer_faces)
    # The usual case: the boundary is the declared cells, nothing to write back.
    divided_faces=cover!==nothing && any(part->length(part)!=1,cover.facets)
    divided_edges=cover!==nothing && any(part->length(part)!=1,cover.segments)
    length(single)==length(declared) && all(in(declared),single) &&
        !divided_faces && !divided_edges && return constraints,nothing
    boundary=Set(single)
    # The faces of the divided embedded faces, with the triangle each is part of.
    inner=Dict{NTuple{3,Int32},Tuple{Int,NTuple{3,Int32}}}()
    divided_faces && for ((surface,_,parent),part) in zip(constraints.embedded_faces,cover.facets)
        for face in part;inner[_sorted_face3(face...)]=(surface,parent);end
    end
    inner_surfaces=Set(first(owner) for owner in values(inner))
    input_rows=nnodes(geometry.surface)
    RB=Rational{BigInt}
    pts=RecoverCDT.RBv[(RB(mesh.coords[1,row]),RB(mesh.coords[2,row]),
                        RB(mesh.coords[3,row])) for row in 1:nnodes(mesh)]
    plane_tol=_rounding_tolerance(mesh)
    budget=RecoverCDT._RecoveryBudget(typemax(Int)÷4,typemax(Int)÷4,String(caller))
    surface_cells,curve_cells,surface_order,curve_order=
        _model_volume_wb_constraint_cells(volume,constraints,geometry,authority,caller;
                                          embedded=divided_faces)
    # Kept cells contribute their folded faces literally; dropped cells leave
    # their region to the recovered children.
    kept_faces=Set{NTuple{3,Int32}}()
    kept_cell=Dict{Tuple{Int,Int},Bool}()     # (surface, cell index) => kept
    for (surface,cells) in surface_cells
        for (index,cell) in enumerate(cells)
            kept=all(cell.faces) do face
                key=_sorted_face3(face...)
                surface in inner_surfaces ? haskey(inner,key) : key in boundary
            end
            kept_cell[(surface,index)]=kept
            kept && foreach(face->push!(kept_faces,_sorted_face3(face...)),cell.faces)
        end
    end
    extra=setdiff(boundary,kept_faces)
    divided=setdiff(keys(inner),kept_faces)
    isempty(extra) && isempty(divided) && !divided_edges && return constraints,nothing
    # Exact coplanar regions per declared surface (folded-facet input).
    regions=Dict{Int,Vector{RecoverCDT.Region}}()
    for surface in surface_order
        facets=NTuple{3,Int}[Int.(face) for cell in surface_cells[surface]
                             for face in cell.faces]
        regions[surface]=RecoverCDT.build_regions(pts,facets)
    end
    face_owner=Dict{NTuple{3,Int32},Int}()
    face_region=Dict{NTuple{3,Int32},RecoverCDT.Region}()
    for face in divided
        surface,parent=inner[face]
        face_owner[face]=surface
        face_region[face]=only(RecoverCDT.build_regions(pts,[Int.(parent)]))
    end
    for face in sort!(collect(extra))
        center=((pts[Int(face[1])][1]+pts[Int(face[2])][1]+pts[Int(face[3])][1])//3,
                (pts[Int(face[1])][2]+pts[Int(face[2])][2]+pts[Int(face[3])][2])//3,
                (pts[Int(face[1])][3]+pts[Int(face[2])][3]+pts[Int(face[3])][3])//3)
        found=0
        for surface in surface_order
            surface in inner_surfaces && continue
            for region in regions[surface]
                all(v->_model_volume_wb_on_plane(region.plane,pts[Int(v)],plane_tol),
                    face) || continue
                RecoverCDT.in_region_closed(region,pts,center,budget) || continue
                if found!=0 && found!=surface
                    throw(ArgumentError("$caller: Volume[$volume] recovered " *
                        "boundary face is claimed by both Surface[$found] and " *
                        "Surface[$surface]"))
                end
                found=surface;face_region[face]=region
            end
        end
        found==0 && throw(ArgumentError(
            "$caller: Volume[$volume] tetrahedron boundary face $face is not " *
            "covered by any actual Surface region"))
        face_owner[face]=found
    end
    # Lost Curve cells recover as tet-edge chains over their declared segment.
    tet_edges=_tet_edge_set(mesh)
    chain_children=Dict{Tuple{Int,UInt64},Vector{Tuple{Int32,Int32}}}()
    chain_nodes=Dict{Int32,Int}()
    known=Dict{Tuple{Int,UInt64},Vector{Tuple{Int32,Int32}}}()
    cover===nothing || for ((curve,label,_),part) in zip(constraints.edges,cover.segments)
        append!(get!(known,(curve,label),Tuple{Int32,Int32}[]),part)
    end
    tolerance=_rounding_tolerance(mesh)
    for curve in curve_order
        for cell in curve_cells[curve]
            u,v=cell.conn
            minmax(u,v) in tet_edges && continue
            links=get(known,(curve,cell.label),nothing)
            if links===nothing
                p,q=_pt3(mesh,u),_pt3(mesh,v)
                chain=Int32[row for row in 1:nnodes(mesh) if row!=u && row!=v &&
                            _on_segment3(_pt3(mesh,row),p,q;atol=tolerance)]
                sort!(chain;by=row->sum((_pt3(mesh,row).-p).*(q.-p)))
                chain=Int32[u;chain;v]
            else
                chain=push!(Int32[first(link) for link in links],last(last(links)))
            end
            for i in 1:(length(chain)-1)
                minmax(chain[i],chain[i+1]) in tet_edges || throw(ArgumentError(
                    "$caller: Volume[$volume] Curve[$curve] Line cell " *
                    "$(cell.label) has no covering tetrahedron-edge chain"))
            end
            chain_children[(curve,cell.label)]=
                [(chain[i],chain[i+1]) for i in 1:(length(chain)-1)]
            for i in 2:(length(chain)-1)
                row=chain[i]
                owner=get(chain_nodes,row,0)
                (owner==0 || owner==curve) || throw(ArgumentError(
                    "$caller: Volume[$volume] chain vertex lies on both " *
                    "Curve[$owner] and Curve[$curve]"))
                chain_nodes[row]=curve
            end
        end
    end
    # Recovery-born boundary vertex ownership: crease chains first, then the
    # unique containing Surface (smallest tag on a shared coplanar edge).
    nodes=Dict{Int32,Tuple{Int,Int32}}()
    for (row,curve) in chain_nodes
        row>input_rows && (nodes[row]=(1,Int32(curve)))
    end
    for (face,surface) in face_owner
        for row in face
            (row>input_rows && !haskey(nodes,row)) || continue
            candidates=Int[]
            for other in surface_order
                for region in regions[other]
                    _model_volume_wb_on_plane(region.plane,pts[Int(row)],plane_tol) &&
                    RecoverCDT.in_region_closed(region,pts,pts[Int(row)],budget) &&
                        push!(candidates,other)
                end
            end
            nodes[row]=(2,Int32(isempty(candidates) ? surface : minimum(candidates)))
        end
    end
    node_params=Dict{Int32,Vector{Float64}}()
    m===nothing || for (row,owner) in nodes
        param=_model_volume_wb_param(m,volume,owner,row,mesh,authority,
                                     surface_cells,curve_cells,caller)
        param===nothing || (node_params[row]=param)
    end
    # Mint child labels through the births high-water (or a throwaway counter
    # for the mid-pipeline audit), then build the new constraint triples.
    next_label=Ref(births===nothing ? UInt64(0) : births.element_high_water)
    mint!()=(next_label[]+=UInt64(1);next_label[])
    children=Dict{Int,Vector{NTuple{3,Int32}}}()
    for (face,surface) in face_owner
        oriented=_model_volume_wb_orient(face,face_region[face],pts)
        push!(get!(children,surface,NTuple{3,Int32}[]),oriented)
    end
    new_outer=Tuple{Int,UInt64,NTuple{3,Int32}}[]
    new_embedded=divided_faces ? similar(new_outer,0) : constraints.embedded_faces
    surfaces_out=Dict{Int,Vector{Tuple{Int,Vector{Int32},UInt64}}}()
    replaced=Dict{Tuple{Int,Int32},Set{Tuple}}()
    added=Dict{Tuple{Int,Int32},Vector{Tuple{Int,Vector{Int32},UInt64,Int32}}}()
    for surface in surface_order
        cells=surface_cells[surface];out=Tuple{Int,Vector{Int32},UInt64}[]
        dropped_cells=NamedTuple[]
        listed=surface in inner_surfaces ? new_embedded : new_outer
        for (index,cell) in enumerate(cells)
            if kept_cell[(surface,index)]
                push!(out,(cell.msh,cell.conn,cell.label))
                for face in cell.faces
                    push!(listed,(surface,cell.label,face))
                end
            else
                push!(dropped_cells,cell)
                push!(get!(replaced,(2,Int32(surface)),Set{Tuple}()),
                      Tuple(sort!(copy(cell.conn))))
            end
        end
        for face in sort!(collect(get(children,surface,NTuple{3,Int32}[])))
            label=mint!()
            physical=_model_volume_wb_parent_physical(mesh,face,dropped_cells)
            push!(out,(2,Int32[face[1],face[2],face[3]],label))
            push!(listed,(surface,label,face))
            push!(get!(added,(2,Int32(surface)),
                       Tuple{Int,Vector{Int32},UInt64,Int32}[]),
                  (2,Int32[face[1],face[2],face[3]],label,physical))
        end
        surfaces_out[surface]=out
    end
    new_edges=Tuple{Int,UInt64,Tuple{Int32,Int32}}[]
    curves_out=Dict{Int,Vector{Tuple{Int,Vector{Int32},UInt64}}}()
    for curve in curve_order
        out=Tuple{Int,Vector{Int32},UInt64}[]
        for cell in curve_cells[curve]
            u,v=cell.conn
            if minmax(u,v) in tet_edges
                push!(out,(1,Int32[u,v],cell.label))
                push!(new_edges,(curve,cell.label,(u,v)))
            else
                push!(get!(replaced,(1,Int32(curve)),Set{Tuple}()),
                      Tuple(sort!(Int32[u,v])))
                for (a,b) in chain_children[(curve,cell.label)]
                    label=mint!()
                    push!(out,(1,Int32[a,b],label))
                    push!(new_edges,(curve,label,(a,b)))
                    push!(get!(added,(1,Int32(curve)),
                           Tuple{Int,Vector{Int32},UInt64,Int32}[]),
                          (1,Int32[a,b],label,cell.physical))
                end
            end
        end
        curves_out[curve]=out
    end
    # A curve without an actual product keeps its declared edges verbatim —
    # the literal certificate then audits them honestly. Curves already
    # emitted (kept or chain-subdivided) are not re-declared: a split cell's
    # source label must not resurrect its unrecovered chord.
    processed=Set(curve_order)
    for (curve,label,edge) in constraints.edges
        curve in processed || push!(new_edges,(curve,label,edge))
    end
    new_constraints=(outer_faces=new_outer,embedded_faces=new_embedded,
                     edges=new_edges)
    receipt=_ModelVolumeBoundaryWriteback(new_constraints,nodes,node_params,
                                          surfaces_out,curves_out,replaced,added)
    persist || return new_constraints,receipt
    births!==nothing && (births.element_high_water=next_label[])
    births!==nothing && (births.boundary_writeback=receipt)
    # Upstream `meshGRegion` stores the recovered chain discretization back on
    # each GEdge (`GEdge::mesh_vertices`); mirror that on `m.curve_params` so a
    # later Curve produce reuses the realized chain.
    if m!==nothing
        for curve in curve_order
            stored=get(m.curve_params,curve,nothing)
            stored===nothing && continue
            additions=Float64[]
            for cell in curve_cells[curve]
                u,v=cell.conn
                minmax(u,v) in tet_edges && continue
                haskey(chain_children,(curve,cell.label)) || continue
                for (a,b) in chain_children[(curve,cell.label)]
                    for row in (a,b)
                        row>input_rows || continue
                        param=get(node_params,row,nothing)
                        if param===nothing && m!==nothing
                            param=_model_volume_wb_param(m,volume,(1,Int32(curve)),
                                row,mesh,authority,surface_cells,curve_cells,caller)
                        end
                        param===nothing || isempty(param) || push!(additions,param[1])
                    end
                end
            end
            isempty(additions) && continue
            tolerance=1e-12*max(1.0,maximum(abs,stored;init=0.0))
            ordered=issorted(stored) && all(isfinite,stored)
            for value in additions
                isfinite(value) || continue
                _model_surface_curve_parameter_match(stored,value,tolerance,
                                                     ordered)>0 && continue
                if ordered
                    index=searchsortedfirst(stored,value)
                    insert!(stored,index,value)
                else
                    push!(stored,value)
                end
            end
        end
    end
    return new_constraints,receipt
end


# The first owned Point vertex supplies Curve endpoints. Additional Point
# records keep their separate identities without becoming endpoint aliases.
# Bind that first source by UID; coordinates verify a bound row only.
function _model_native_volume_point_bindings(authority,geometry,point_tags,caller)
    native_rows=Dict(uid=>Int32(row) for (row,uid) in enumerate(geometry.native_node_tags))
    bindings=Dict{Int,Tuple{UInt64,Int32,NTuple{3,Float64}}}()
    actual=authority.mesh;data=actual.entity_data
    for point in point_tags
        owner=(0,Int32(point))
        product=get(authority.products,owner,nothing)
        product!==nothing && !isempty(product.rows) ||
            throw(ArgumentError("$caller: actual Point[$point] lacks its owned source vertex"))
        source_rows=get(authority.producer_rows,owner,product.rows)
        isempty(source_rows) && throw(ArgumentError("$caller: actual Point[$point] lacks its first source row"))
        source=first(source_rows)
        uid=data.external_node_tags[source]
        row=get(native_rows,uid,Int32(0))
        row>0 || throw(ArgumentError("$caller: actual Point[$point] UID $uid is absent from native input"))
        coordinate=_model_mesh_coordinate(actual,source)
        isequal(coordinate,_model_mesh_coordinate(geometry.surface,row)) ||
            throw(ArgumentError("$caller: actual Point[$point] UID $uid changed input coordinates"))
        bindings[point]=(uid,row,coordinate)
    end
    return bindings
end

function _model_native_volume_point_nodes(mesh,bindings,births,caller)
    # One UID index per stage avoids scanning every mesh row for each Point.
    native_rows=births!==nothing && length(births.node_tags)==nnodes(mesh) ?
        Dict(uid=>row for (row,uid) in enumerate(births.node_tags)) : nothing
    nodes=Dict{Int,Int}()
    for (point,(uid,initial_row,coordinate)) in bindings
        row=native_rows===nothing ? Int(initial_row) : get(native_rows,uid,0)
        row>0 || throw(ArgumentError("$caller: actual Point[$point] UID $uid lost its native row"))
        # Without native storage ordering, refinement retains the input prefix.
        # Never recover an identity by geometric proximity or CAD coincidence.
        row<=nnodes(mesh) && isequal(coordinate,_model_mesh_coordinate(mesh,row)) ||
            throw(ArgumentError("$caller: actual Point[$point] UID $uid changed its bound coordinates"))
        nodes[point]=row
    end
    return nodes
end

# ---------------------------------------------------------------------------
# Recombine3D adoption: combine the tetrahedral fill into a hex-dominant
# `MixedMesh`, remap the births/write-back receipts into the combined row
# space, and splice the emitted surface quadrangles into the products the
# write-back machinery republishes.
# ---------------------------------------------------------------------------

# Every mesh-row reference inside a write-back receipt is rebuilt through
# `old2new` (old volume row -> combined volume row). The combiner only culls
# rows no emitted cell uses, and boundary vertices are always used.
function _model_volume_recombine3d_remap_constraints(constraints,old2new)
    constraints===nothing && return nothing
    return (outer_faces=Tuple{Int,UInt64,NTuple{3,Int32}}[
                (s,l,ntuple(i->old2new[f[i]],3)) for (s,l,f) in constraints.outer_faces],
            embedded_faces=Tuple{Int,UInt64,NTuple{3,Int32}}[
                (s,l,ntuple(i->old2new[f[i]],3)) for (s,l,f) in constraints.embedded_faces],
            edges=Tuple{Int,UInt64,Tuple{Int32,Int32}}[
                (c,l,(old2new[e[1]],old2new[e[2]])) for (c,l,e) in constraints.edges])
end

function _model_volume_recombine3d_remap_wb(wb,old2new)
    remap(conn)=Int32[old2new[row] for row in conn]
    surfaces=Dict{Int,Vector{Tuple{Int,Vector{Int32},UInt64}}}(
        tag=>Tuple{Int,Vector{Int32},UInt64}[
            (msh,remap(conn),label) for (msh,conn,label) in list]
        for (tag,list) in wb.surfaces)
    curves=Dict{Int,Vector{Tuple{Int,Vector{Int32},UInt64}}}(
        tag=>Tuple{Int,Vector{Int32},UInt64}[
            (msh,remap(conn),label) for (msh,conn,label) in list]
        for (tag,list) in wb.curves)
    replaced=Dict{Tuple{Int,Int32},Set{Tuple}}(
        owner=>Set{Tuple}(Tuple(sort!(remap(conn))) for conn in conns)
        for (owner,conns) in wb.replaced)
    added=Dict{Tuple{Int,Int32},Vector{Tuple{Int,Vector{Int32},UInt64,Int32}}}(
        owner=>Tuple{Int,Vector{Int32},UInt64,Int32}[
            (msh,remap(conn),label,physical) for (msh,conn,label,physical) in list]
        for (owner,list) in wb.added)
    nodes=Dict{Int32,Tuple{Int,Int32}}(old2new[row]=>owner for (row,owner) in wb.nodes)
    params=Dict{Int32,Vector{Float64}}(old2new[row]=>copy(p) for (row,p) in wb.node_params)
    return _ModelVolumeBoundaryWriteback(
        _model_volume_recombine3d_remap_constraints(wb.constraints,old2new),
        nodes,params,surfaces,curves,replaced,added)
end

_recombine3d_surface_physical(m::GeoModel,s::Int32)=
    _model_projection_legacy_tag(_model_projection_physical_tags(m,2,Int(s)))

# Which diagonal split of a published Quadrangle cell is consumed by the
# recombiner's boundary halves? Try both diagonals; a quad is consumed only
# when both half triangles of one split appear in `halves_set`. Returns the
# matched half pair, `nothing` when the quad survives.
function _recombine3d_quad_halves_pair(conn::NTuple{4,Int32},halves_set)
    for pair in (((conn[1],conn[2],conn[3]),(conn[3],conn[4],conn[1])),
                 ((conn[1],conn[2],conn[4]),(conn[4],conn[2],conn[3])))
        h1=_sorted_face3(pair[1]...);h2=_sorted_face3(pair[2]...)
        h1 in halves_set || h2 in halves_set || continue
        (h1 in halves_set && h2 in halves_set) || throw(ArgumentError(
            "recombined volume partially covers an actual Quadrangle cell"))
        return (h1,h2)
    end
    return nothing
end

# The emitted boundary quadrangle substitution: every emitted quad replaces
# the two covering boundary cells (fold triangles of one surface cell) in the
# write-back's complete per-Surface cell lists, drops the consumed children
# from `added`, deletes the consumed published cells via `replaced`, and
# joins as a fresh labelled Quad child.
function _model_volume_recombine3d_splice!(m,volume,res,wb,births,caller)
    consumed=Dict{Int32,Vector{NTuple{3,Int32}}}()
    for i in eachindex(res.quads)
        s=res.quad_surfaces[i];h=res.halves[i]
        push!(get!(consumed,s,NTuple{3,Int32}[]),h[1],h[2])
    end
    # Child physicals the write-back already assigned to consumed cells.
    child_phys=Dict{NTuple{3,Int32},Int32}()
    for list in values(wb.added),(msh,conn,_,physical) in list
        msh==2 && length(conn)==3 || continue
        child_phys[_sorted_face3(conn[1],conn[2],conn[3])]=physical
    end
    for (s,halves) in consumed
        halves_set=Set(halves)
        list=get(wb.surfaces,Int(s),nothing)
        list===nothing && throw(ArgumentError(
            "$caller: recombined Volume[$volume] lost the actual Surface[$s] cell list"))
        kept=Tuple{Int,Vector{Int32},UInt64}[]
        dead=Tuple[]          # consumed published cells (their sorted node keys)
        dead_halves=0         # boundary triangles they cover
        for (msh,conn,label) in list
            if msh==2 && length(conn)==3 &&
               _sorted_face3(conn[1],conn[2],conn[3]) in halves_set
                push!(dead,Tuple(sort!(copy(conn))));dead_halves+=1;continue
            elseif msh==3 && length(conn)==4
                _recombine3d_quad_halves_pair(ntuple(i->conn[i],4),halves_set)===nothing ||
                    (push!(dead,Tuple(sort!(copy(conn))));dead_halves+=2;continue)
            end
            push!(kept,(msh,conn,label))
        end
        dead_halves==2*count(==(s),res.quad_surfaces) || throw(ArgumentError(
            "$caller: recombined Volume[$volume] could not pair the Surface[$s] " *
            "boundary triangles its quadrangles consume"))
        added=get(wb.added,(2,Int32(s)),nothing)
        # Consumed cells that were themselves not-yet-published `added`
        # children are filtered out rather than pushed to `replaced`.
        pre_added=added===nothing ? Set{Tuple}() : Set{Tuple}(
            Tuple(sort!(copy(e[2])))
            for e in added if
                (e[1]==2 && length(e[2])==3 &&
                 _sorted_face3(e[2][1],e[2][2],e[2][3]) in halves_set) ||
                (e[1]==3 && length(e[2])==4 &&
                 _recombine3d_quad_halves_pair(ntuple(i->e[2][i],4),halves_set)!==nothing))
        added===nothing || filter!(e->!(Tuple(sort!(copy(e[2]))) in pre_added),
            added)
        repl=get!(wb.replaced,(2,Int32(s)),Set{Tuple}())
        for d in dead
            d in pre_added && continue
            push!(repl,d)
        end
        for i in eachindex(res.quads)
            res.quad_surfaces[i]==s || continue
            q=res.quads[i];conn=Int32[q[1],q[2],q[3],q[4]]
            label=(births.element_high_water+=UInt64(1))
            push!(kept,(3,conn,label))
            physical=get(child_phys,res.halves[i][1],
                _recombine3d_surface_physical(m,s))
            push!(get!(wb.added,(2,Int32(s)),
                Tuple{Int,Vector{Int32},UInt64,Int32}[]),
                (3,conn,label,physical))
        end
        wb.surfaces[Int(s)]=kept
    end
    return nothing
end

# Run `Recombine3D.combine_volume_to_hexes` on the final tetrahedral fill and
# fold the receipts into `births`. `constraints` is the declared lower-cell
# audit triple list, `effective` its (possibly subdivided) current-row form,
# `authority` the mesh authority whose products the write-back republishes.
# Returns the combined `MixedMesh`, or the input `Mesh` when no hexahedron is
# selected.
function _model_volume_combine3d!(m,volume,mesh::Mesh,constraints,effective,
                                  geometry,authority,births,caller)
    boundary_owner=effective===nothing ? nothing :
        Dict{NTuple{3,Int32},Int32}(
            _sorted_face3(face...)=>Int32(s) for (s,_,face) in effective.outer_faces)
    forbidden=effective===nothing ? nothing :
        Set{NTuple{3,Int32}}(_sorted_face3(face...) for (_,_,face) in effective.embedded_faces)
    res=Recombine3D.combine_volume_to_hexes(mesh,boundary_owner;
        forbidden_tris=forbidden)
    res===nothing && return mesh
    old2new=Dict{Int32,Int32}(old=>Int32(new) for (new,old) in enumerate(res.kept_rows))
    births===nothing && return res.mesh
    births.recombine3d=res
    if !isempty(births.node_tags)
        births.node_tags=births.node_tags[res.kept_rows]
    end
    if !isempty(births.element_tags)
        labels=births.element_tags[res.tet_source]
        extra=_volume_cell_count(res.mesh)-length(res.tet_source)
        first=births.element_high_water+UInt64(1)
        births.element_high_water=Base.checked_add(births.element_high_water,
            UInt64(extra))
        births.element_tags=UInt64[labels;collect(first:births.element_high_water)]
    else
        births.temporary_elements=max(births.temporary_elements,
            UInt64(_volume_cell_count(res.mesh)))
    end
    isempty(res.quads) && return res.mesh
    wb=births.boundary_writeback
    if wb===nothing
        # The declared boundary already matched: synthesize the write-back
        # receipt from the constraint cell lists so the emitted quadrangles
        # still replace the consumed surface triangles atomically.
        if constraints!==nothing && authority!==nothing
            surface_cells,_,surface_order,_=_model_volume_wb_constraint_cells(
                volume,constraints,geometry,authority,caller)
            surfaces=Dict{Int,Vector{Tuple{Int,Vector{Int32},UInt64}}}()
            consumed_surfaces=Set{Int}(Int.(res.quad_surfaces))
            for surface in surface_order
                surface in consumed_surfaces || continue
                entries=Tuple{Int,Vector{Int32},UInt64}[]
                for cell in surface_cells[surface]
                    push!(entries,(cell.msh,Int32[old2new[row] for row in cell.conn],
                                   cell.label))
                end
                surfaces[surface]=entries
            end
            wb=_ModelVolumeBoundaryWriteback(
                _model_volume_recombine3d_remap_constraints(constraints,old2new),
                Dict{Int32,Tuple{Int,Int32}}(),Dict{Int32,Vector{Float64}}(),
                surfaces,Dict{Int,Vector{Tuple{Int,Vector{Int32},UInt64}}}(),
                Dict{Tuple{Int,Int32},Set{Tuple}}(),
                Dict{Tuple{Int,Int32},Vector{Tuple{Int,Vector{Int32},UInt64,Int32}}}())
            births.boundary_writeback=wb
        end
    else
        births.boundary_writeback=_model_volume_recombine3d_remap_wb(wb,old2new)
        wb=births.boundary_writeback
    end
    wb===nothing || _model_volume_recombine3d_splice!(m,volume,res,wb,births,caller)
    return res.mesh
end
