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

mutable struct _ModelNativeOCCKernel
    bindings::Dict{Tuple{Int,Int},UInt64}
    shape_tags::Dict{UInt64,Tuple{Int,Int}}
    shapes::Dict{UInt64,_ModelOCCShape}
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
    # Parts that a moved shape left behind in other shapes. `loose` ones get their
    # tags at the next synchronization; the model knows them by the dimension and
    # tag given here. `kept` ones have their old tags.
    loose::Dict{UInt64,Tuple{Int,Int}}
    kept::Set{UInt64}
    # What the last synchronization has seen: the shapes before `settled`, the
    # entities that a script had drawn up to `settled_tags`, and the shapes
    # `settled_ids` that the kernel made of these later.
    settled::UInt64
    settled_ids::Set{UInt64}
    settled_tags::Vector{Int}
end

_ModelNativeOCCKernel()=_ModelNativeOCCKernel(
    Dict{Tuple{Int,Int},UInt64}(),Dict{UInt64,Tuple{Int,Int}}(),
    Dict{UInt64,_ModelOCCShape}(),ntuple(_->_ModelOCCEntityMap(),6),zeros(Int,6),UInt64(1),
    Set{Tuple{Int,Int}}(),false,Dict{UInt64,Int}(),
    Dict{Int,NTuple{3,Float64}}(),Dict{UInt64,Int}(),Dict{UInt64,Vector{UInt64}}(),
    Set{Int}(),Set{Tuple{Int,Int}}(),Dict{UInt64,Tuple{Int,Int}}(),Set{UInt64}(),
    UInt64(1),Set{UInt64}(),zeros(Int,4))

Base.:(==)(a::_ModelNativeOCCKernel,b::_ModelNativeOCCKernel)=
    all(name->getfield(a,name)==getfield(b,name),fieldnames(_ModelNativeOCCKernel))
