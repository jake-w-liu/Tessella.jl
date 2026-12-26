# OCC shapes and GModel entities have separate identities and lifetimes.
# A public Point mutation does not change an OCC control pole. Shape IDs are
# operation-owned references, including separate IDs for coincident vertices.
struct _ModelOCCShape
    dimension::Int
    geometry::NamedTuple
    children::Vector{UInt64}
end

Base.:(==)(a::_ModelOCCShape,b::_ModelOCCShape)=
    a.dimension==b.dimension && _model_occ_geometry_equal(a.geometry,b.geometry) &&
    a.children==b.children

const _MODEL_OCC_NO_PARTS=UInt64[]

# `geometry` has a type of its own for each kind of shape. These two read it without
# a dynamic call: they run for every shape and every vertex of the model.
_model_occ_inner(shape)=isdefined(shape.geometry,:internal) ?
    convert(Vector{UInt64},shape.geometry.internal)::Vector{UInt64} : _MODEL_OCC_NO_PARTS

const _ModelOCCVertexRecord=@NamedTuple{point::NTuple{3,Float64},mesh_size::Float64}

function _model_occ_place(vertex)
    record=vertex.geometry
    record isa _ModelOCCVertexRecord && return record.point
    return convert(NTuple{3,Float64},record.point)::NTuple{3,Float64}
end

# What a shape is made of: its children, and what a face or a solid holds inside.
# Both lists may be the shape's own: they are for reading.
function _model_occ_parts(shape)
    inner=_model_occ_inner(shape)
    return isempty(inner) ? shape.children : vcat(shape.children,inner)
end
# The parts that take a tag with it and lose theirs with it. Gmsh's `_bind` and
# `_unbind` pass wires and shells, in which the curves inside a face and the faces
# inside a solid lie, but not points in a face, nor curves and points in a solid:
# those get their tags in `synchronize`, and stay when the solid is removed.
function _model_occ_tagged_parts(shapes,shape)
    inner=_model_occ_inner(shape)
    isempty(inner) && return shape.children
    return vcat(shape.children,filter(x->shapes[x].dimension==shape.dimension-1,inner))
end

# The shapes of a kernel by id. `users` lists the shapes that have a shape as a
# part, once for each use; it is made when first asked for and kept since.
mutable struct _ModelOCCShapeTable <: AbstractDict{UInt64,_ModelOCCShape}
    const shapes::Dict{UInt64,_ModelOCCShape}
    users::Union{Nothing,Dict{UInt64,Vector{UInt64}}}
end
_ModelOCCShapeTable()=_ModelOCCShapeTable(Dict{UInt64,_ModelOCCShape}(),nothing)

Base.length(table::_ModelOCCShapeTable)=length(table.shapes)
Base.iterate(table::_ModelOCCShapeTable,state...)=iterate(table.shapes,state...)
Base.haskey(table::_ModelOCCShapeTable,id)=haskey(table.shapes,id)
Base.get(table::_ModelOCCShapeTable,id,default)=get(table.shapes,id,default)
Base.getindex(table::_ModelOCCShapeTable,id)=table.shapes[id]
Base.keys(table::_ModelOCCShapeTable)=keys(table.shapes)
Base.values(table::_ModelOCCShapeTable)=values(table.shapes)
Base.copy(table::_ModelOCCShapeTable)=_ModelOCCShapeTable(copy(table.shapes),nothing)
Base.empty!(table::_ModelOCCShapeTable)=(empty!(table.shapes);table.users=nothing;table)
Base.deepcopy_internal(table::_ModelOCCShapeTable,memory::IdDict)=
    get!(()->_ModelOCCShapeTable(Base.deepcopy_internal(table.shapes,memory),nothing),memory,table)

function Base.setindex!(table::_ModelOCCShapeTable,shape::_ModelOCCShape,id)
    id=UInt64(id)
    if table.users!==nothing
        old=get(table.shapes,id,nothing)
        if old===nothing || old.children!=shape.children ||
                get(old.geometry,:internal,())!=get(shape.geometry,:internal,())
            old===nothing || _model_occ_users_drop!(table.users,old,id)
            _model_occ_users_add!(table.users,shape,id)
        end
    end
    table.shapes[id]=shape
    return table
end
function Base.delete!(table::_ModelOCCShapeTable,id)
    if table.users!==nothing
        old=get(table.shapes,id,nothing)
        old===nothing || _model_occ_users_drop!(table.users,old,UInt64(id))
    end
    delete!(table.shapes,id)
    return table
end
function Base.filter!(keep,table::_ModelOCCShapeTable)
    foreach(id->delete!(table,id),UInt64[id for (id,shape) in table.shapes if !keep(id=>shape)])
    return table
end

_model_occ_users_add!(users,shape,id)=foreach(part->push!(get!(()->UInt64[],users,part),id),_model_occ_parts(shape))
function _model_occ_users_drop!(users,shape,id)
    for part in _model_occ_parts(shape)
        list=users[part]
        deleteat!(list,findfirst(==(id),list))
        isempty(list) && delete!(users,part)
    end
    return nothing
end

const _MODEL_OCC_NO_USERS=UInt64[]
function _model_occ_users(table::_ModelOCCShapeTable,id::UInt64)
    if table.users===nothing
        users=Dict{UInt64,Vector{UInt64}}()
        foreach(entry->_model_occ_users_add!(users,last(entry),first(entry)),table.shapes)
        table.users=users
    end
    return get(table.users,id,_MODEL_OCC_NO_USERS)
end

# A name or a color from a CAD file (ModelOCCLabels.jl).
struct _ModelOCCLabel
    dimension::Int
    box::NTuple{6,Float64}
    name::String
    color::Union{Nothing,NTuple{4,Int}}
    boundary::Int       # dimension of the parts of the boundary that take the color, or -1
end

mutable struct _ModelNativeOCCKernel
    bindings::Dict{Tuple{Int,Int},UInt64}
    shape_tags::Dict{UInt64,Tuple{Int,Int}}
    shapes::_ModelOCCShapeTable
    entity_maps::NTuple{6,_ModelOCCEntityMap}
    maxima::Vector{Int}
    next_shape::UInt64
    removed::Set{Tuple{Int,Int}}
    changed::Bool
    # Synchronize is idempotent: a bound shell maps to one GModel surface
    # loop for its whole lifetime, so repeated syncs reuse the slot.
    shell_loops::Dict{UInt64,Int}
    # tag => the kernel point value last imported into `m.points` by
    # synchronize. Lets the dim-0 arm distinguish a kernel-side rewrite
    # (OCC transform — push to public) from a public `set_coordinates`
    # move (kernel record untouched — the public value wins), mirroring
    # upstream where both names land on the same vertex object.
    mirrored_points::Dict{Int,NTuple{3,Float64}}
    # Public Point edits since the last box reconciliation. A face move
    # can take several edits before all eight corners form a box again.
    moved_points::Set{Int}
    # A detached shell may keep the geometry of a removed edge or vertex.
    # Its face's UV tables still use the old tags until the shell is rebound.
    former_tags::Dict{UInt64,Int}
    # OpenCASCADE's `TopExp_Explorer` order where it differs from the stored
    # one: a face id => its edge ids, an edge id => its vertex ids. A box
    # lists a face's edges against its wire and an edge's end vertex first;
    # a fillet or chamfer rebuilds faces in the order its builder walks
    # them. Absent ids explore as stored (wire order, start vertex first).
    explorer::Dict{UInt64,Vector{UInt64}}
    # Curve Loops `synchronize` published for faces, as each face holds its
    # wires: a hole already runs against the outer wire, so a boundary query
    # does not reverse it as it does a hole a user declared.
    face_loops::Set{Int}
    # Entities that a script made with this kernel and that are not bound yet.
    unbound::Set{Tuple{Int,Int}}
    # Mesh sizes by place, each with the vertex it was set for
    # (`_model_occ_vertex_size`).
    sizes::_PointIndex{Tuple{UInt64,Float64}}
    # `Geometry.OCCFastUnbind`: a transformation (from 1 on) and a Boolean (at 2)
    # take the tags of all parts of what they replace, also of those that
    # something else still uses.
    fast_unbind::Int
    # Whether it has left such parts. They get new tags in `synchronize`.
    parts_left::Bool
    labels::Vector{_ModelOCCLabel}
end

_ModelNativeOCCKernel()=_ModelNativeOCCKernel(
    Dict{Tuple{Int,Int},UInt64}(),Dict{UInt64,Tuple{Int,Int}}(),
    _ModelOCCShapeTable(),ntuple(_->_ModelOCCEntityMap(),6),zeros(Int,6),UInt64(1),
    Set{Tuple{Int,Int}}(),false,Dict{UInt64,Int}(),
    Dict{Int,NTuple{3,Float64}}(),Set{Int}(),Dict{UInt64,Int}(),Dict{UInt64,Vector{UInt64}}(),
    Set{Int}(),Set{Tuple{Int,Int}}(),_PointIndex{Tuple{UInt64,Float64}}(1e-6),1,false,_ModelOCCLabel[])

Base.:(==)(a::_ModelNativeOCCKernel,b::_ModelNativeOCCKernel)=
    all(name->getfield(a,name)==getfield(b,name),fieldnames(_ModelNativeOCCKernel))
