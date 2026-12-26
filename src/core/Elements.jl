# SPDX-FileCopyrightText: 1997-2025 C. Geuzaine, J.-F. Remacle
# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT AND GPL-2.0-or-later
# Contains Gmsh 4.15.2 adaptations: numeric/pointsGenerators.cpp; local-node lattices.
# Julia adaptation/changes: Tessella contributors, 2026; notices corrected 2026-11-14.
# Licenses apply to their respective portions; see LICENSES/README.md and NOTICES.md#gmsh.

"""
    Elements

Gmsh 4.15.2 fixed-node element families, orders, type lookup, and detached
property metadata in memory, plus a mixed-element mesh container with MSH
v2.2/v4.1 round-trip. Simplex
[`Mesh`](@ref) remains the certified volume kernel. Cut/sub-element records
with ownership links and simplex-decomposed polygon/polyhedron connectivity
use a separate block type instead of pretending to be ordinary nodal elements.
Standard MSH2/MSH4 periodic entity transforms and node correspondences are
retained as owned metadata.
"""
module Elements
import ..FilePublish

using ..MeshTypes: Mesh, MeshDiagnostic, nsegs, ntris, ntets
import ..MeshTypes: validate, nnodes
using ..Transform: _periodic_affine_input
using LinearAlgebra: I
using SHA
using Printf: @printf
import Printf
using ..GmshLibm: _gm_scanf_double

export ElementSpec, MSH_CATALOG, msh_spec, msh_num_nodes, msh_dimension, msh_order,
       msh_family, msh_type, msh_properties
export ElementBlock, ElementRef, SpecialElementBlock, MixedEntity, MixedEntityData,
       MshAncillarySection, MshDataSection,
       MixedPeriodicLink, MixedMesh
export mixed_crc, simplex_to_mixed, mixed_to_simplex, barycentric_refine
export write_mixed_msh, read_mixed_msh, write_partitioned_topology
export lagrange_nodes, add_block!, validate

@inline function _elements_reject_bool(value,context::AbstractString)
    value isa Bool && throw(ArgumentError("$context must not be Bool"))
    return value
end

function _elements_reject_bool_values(values,context::AbstractString)
    (eltype(values)<:Bool || any(value->value isa Bool,values)) &&
        throw(ArgumentError("$context must not contain Bool values"))
    return values
end

"""One Gmsh `.msh` element type."""
struct ElementSpec
    msh::Int
    family::Symbol
    dim::Int
    order::Int
    nnodes::Int
    serendipity::Bool
end

# Authority: Gmsh 4.15.2 `GmshDefines.h`, `ElementType.cpp`, and
# `pointsGenerators.cpp`. Only element types with a fixed connectivity and a
# well-defined local-node layout are admitted here.
const _MSH_CATALOG_BUILD = Dict{Int,ElementSpec}()

function _expected_num_nodes(family::Symbol, order::Int, serendipity::Bool)
    order >= 0 || return -1
    family === :pnt && return order == 0 && !serendipity ? 1 : -1
    family === :lin && return !serendipity ? order + 1 : -1
    family === :tri && return serendipity ? (order == 0 ? 1 : 3order) :
        (order + 1) * (order + 2) ÷ 2
    family === :qua && return serendipity ? (order == 0 ? 1 : 4order) :
        (order + 1)^2
    family === :tet && return serendipity ? (order == 0 ? 1 : 4 + 6(order - 1)) :
        (order + 1) * (order + 2) * (order + 3) ÷ 6
    family === :hex && return serendipity ? (order == 0 ? 1 : 8 + 12(order - 1)) :
        (order + 1)^3
    family === :pri && return serendipity ? (order == 0 ? 1 : 6 + 9(order - 1)) :
        (order + 1)^2 * (order + 2) ÷ 2
    family === :pyr && return serendipity ? (order == 0 ? 1 : 5 + 8(order - 1)) :
        (order + 1) * (order + 2) * (2order + 3) ÷ 6
    family === :trih && return order == 1 && !serendipity ? 4 : -1
    return -1
end

function _reg(s::ElementSpec)
    1 <= s.msh <= 140 || throw(ErrorException("invalid MSH type $(s.msh)"))
    0 <= s.dim <= 3 || throw(ErrorException("invalid dimension $(s.dim) for MSH type $(s.msh)"))
    expected = _expected_num_nodes(s.family, s.order, s.serendipity)
    expected == s.nnodes || throw(ErrorException(
        "MSH type $(s.msh) has $(s.nnodes) nodes, expected $expected for " *
        "$(s.family) P$(s.order)"))
    haskey(_MSH_CATALOG_BUILD, s.msh) && throw(ErrorException("duplicate MSH type $(s.msh)"))
    _MSH_CATALOG_BUILD[s.msh] = s
    return s
end
for s in (
    ElementSpec(15,:pnt,0,0,1,false),
    ElementSpec(84,:lin,1,0,1,false),
    ElementSpec(1,:lin,1,1,2,false), ElementSpec(8,:lin,1,2,3,false),
    ElementSpec(26,:lin,1,3,4,false), ElementSpec(27,:lin,1,4,5,false),
    ElementSpec(28,:lin,1,5,6,false), ElementSpec(62,:lin,1,6,7,false),
    ElementSpec(63,:lin,1,7,8,false), ElementSpec(64,:lin,1,8,9,false),
    ElementSpec(65,:lin,1,9,10,false), ElementSpec(66,:lin,1,10,11,false),
    ElementSpec(85,:tri,2,0,1,false),
    ElementSpec(2,:tri,2,1,3,false), ElementSpec(9,:tri,2,2,6,false),
    ElementSpec(21,:tri,2,3,10,false), ElementSpec(23,:tri,2,4,15,false),
    ElementSpec(25,:tri,2,5,21,false), ElementSpec(42,:tri,2,6,28,false),
    ElementSpec(43,:tri,2,7,36,false), ElementSpec(44,:tri,2,8,45,false),
    ElementSpec(45,:tri,2,9,55,false), ElementSpec(46,:tri,2,10,66,false),
    ElementSpec(20,:tri,2,3,9,true), ElementSpec(22,:tri,2,4,12,true),
    ElementSpec(24,:tri,2,5,15,true), ElementSpec(52,:tri,2,6,18,true),
    ElementSpec(53,:tri,2,7,21,true), ElementSpec(54,:tri,2,8,24,true),
    ElementSpec(55,:tri,2,9,27,true), ElementSpec(56,:tri,2,10,30,true),
    ElementSpec(86,:qua,2,0,1,false),
    ElementSpec(3,:qua,2,1,4,false), ElementSpec(10,:qua,2,2,9,false),
    ElementSpec(36,:qua,2,3,16,false), ElementSpec(37,:qua,2,4,25,false),
    ElementSpec(38,:qua,2,5,36,false), ElementSpec(47,:qua,2,6,49,false),
    ElementSpec(48,:qua,2,7,64,false), ElementSpec(49,:qua,2,8,81,false),
    ElementSpec(50,:qua,2,9,100,false), ElementSpec(51,:qua,2,10,121,false),
    ElementSpec(16,:qua,2,2,8,true), ElementSpec(39,:qua,2,3,12,true),
    ElementSpec(40,:qua,2,4,16,true), ElementSpec(41,:qua,2,5,20,true),
    ElementSpec(57,:qua,2,6,24,true), ElementSpec(58,:qua,2,7,28,true),
    ElementSpec(59,:qua,2,8,32,true), ElementSpec(60,:qua,2,9,36,true),
    ElementSpec(61,:qua,2,10,40,true),
    ElementSpec(87,:tet,3,0,1,false),
    ElementSpec(4,:tet,3,1,4,false), ElementSpec(11,:tet,3,2,10,false),
    ElementSpec(29,:tet,3,3,20,false), ElementSpec(30,:tet,3,4,35,false),
    ElementSpec(31,:tet,3,5,56,false), ElementSpec(71,:tet,3,6,84,false),
    ElementSpec(72,:tet,3,7,120,false), ElementSpec(73,:tet,3,8,165,false),
    ElementSpec(74,:tet,3,9,220,false), ElementSpec(75,:tet,3,10,286,false),
    ElementSpec(32,:tet,3,4,22,true), ElementSpec(33,:tet,3,5,28,true),
    ElementSpec(79,:tet,3,6,34,true), ElementSpec(80,:tet,3,7,40,true),
    ElementSpec(81,:tet,3,8,46,true), ElementSpec(82,:tet,3,9,52,true),
    ElementSpec(83,:tet,3,10,58,true), ElementSpec(137,:tet,3,3,16,true),
    ElementSpec(88,:hex,3,0,1,false),
    ElementSpec(5,:hex,3,1,8,false), ElementSpec(12,:hex,3,2,27,false),
    ElementSpec(92,:hex,3,3,64,false), ElementSpec(93,:hex,3,4,125,false),
    ElementSpec(94,:hex,3,5,216,false), ElementSpec(95,:hex,3,6,343,false),
    ElementSpec(96,:hex,3,7,512,false), ElementSpec(97,:hex,3,8,729,false),
    ElementSpec(98,:hex,3,9,1000,false),
    ElementSpec(17,:hex,3,2,20,true), ElementSpec(99,:hex,3,3,32,true),
    ElementSpec(100,:hex,3,4,44,true), ElementSpec(101,:hex,3,5,56,true),
    ElementSpec(102,:hex,3,6,68,true), ElementSpec(103,:hex,3,7,80,true),
    ElementSpec(104,:hex,3,8,92,true), ElementSpec(105,:hex,3,9,104,true),
    ElementSpec(89,:pri,3,0,1,false),
    ElementSpec(6,:pri,3,1,6,false), ElementSpec(13,:pri,3,2,18,false),
    ElementSpec(18,:pri,3,2,15,true),
    ElementSpec(90,:pri,3,3,40,false), ElementSpec(91,:pri,3,4,75,false),
    ElementSpec(106,:pri,3,5,126,false), ElementSpec(107,:pri,3,6,196,false),
    ElementSpec(108,:pri,3,7,288,false), ElementSpec(109,:pri,3,8,405,false),
    ElementSpec(110,:pri,3,9,550,false),
    ElementSpec(111,:pri,3,3,24,true), ElementSpec(112,:pri,3,4,33,true),
    ElementSpec(113,:pri,3,5,42,true), ElementSpec(114,:pri,3,6,51,true),
    ElementSpec(115,:pri,3,7,60,true), ElementSpec(116,:pri,3,8,69,true),
    ElementSpec(117,:pri,3,9,78,true),
    ElementSpec(132,:pyr,3,0,1,false),
    ElementSpec(7,:pyr,3,1,5,false), ElementSpec(14,:pyr,3,2,14,false),
    ElementSpec(19,:pyr,3,2,13,true),
    ElementSpec(118,:pyr,3,3,30,false), ElementSpec(119,:pyr,3,4,55,false),
    ElementSpec(120,:pyr,3,5,91,false), ElementSpec(121,:pyr,3,6,140,false),
    ElementSpec(122,:pyr,3,7,204,false), ElementSpec(123,:pyr,3,8,285,false),
    ElementSpec(124,:pyr,3,9,385,false),
    ElementSpec(125,:pyr,3,3,21,true), ElementSpec(126,:pyr,3,4,29,true),
    ElementSpec(127,:pyr,3,5,37,true), ElementSpec(128,:pyr,3,6,45,true),
    ElementSpec(129,:pyr,3,7,53,true), ElementSpec(130,:pyr,3,8,61,true),
    ElementSpec(131,:pyr,3,9,69,true),
    ElementSpec(140,:trih,3,1,4,false),
)
    _reg(s)
end

"""
Fixed-node element specifications keyed by Gmsh 4.15.2 numeric type.

The catalog is immutable so callers cannot corrupt the process-wide element
registry. Individual [`ElementSpec`](@ref) records are immutable as well.
"""
const MSH_CATALOG = Base.ImmutableDict(
    sort!(collect(_MSH_CATALOG_BUILD);by=first)...)
const _MSH_CATALOG_LOOKUP = copy(_MSH_CATALOG_BUILD)
empty!(_MSH_CATALOG_BUILD)

# These are real Gmsh numeric tags, but not ordinary fixed-connectivity nodal
# elements. In Gmsh 4.15.2, MSH 34/35/69 records contain packed triangle/tet
# decompositions, 67/68/69 carry two domain-element links, and 34/35/70/133:136
# can carry a parent-element link. Tags 138/139 only select MINI bases in the
# pinned release: `MElement::getInfoMSH()` and `MElementFactory::create()` have
# no mesh-record cases for them, so Gmsh cannot consume such records (verified:
# `Unknown type of element 138`). Tessella still defines a fixed-width link-free
# record for them — emitted only under `gmsh_compatible=false` — so
# Tessella-to-Tessella serialization of MINI-annotated meshes is lossless.
# Keeping the classification here makes every rejection deliberate instead of
# conflating these tags with unknown/reserved IDs.
const MSH_SPECIAL_TYPES = Dict{Int,NamedTuple}(
    34 => (family=:polygon, dim=2, order=1, nnodes=nothing, kind=:decomposed),
    35 => (family=:polyhedron, dim=3, order=1, nnodes=nothing, kind=:decomposed),
    67 => (family=:line_border, dim=1, order=1, nnodes=2, kind=:border),
    68 => (family=:triangle_border, dim=2, order=1, nnodes=3, kind=:border),
    69 => (family=:polygon_border, dim=2, order=1, nnodes=nothing, kind=:border),
    70 => (family=:line_child, dim=1, order=1, nnodes=2, kind=:child),
    133 => (family=:point_xfem, dim=0, order=1, nnodes=1, kind=:subelement),
    134 => (family=:line_xfem, dim=1, order=1, nnodes=2, kind=:subelement),
    135 => (family=:triangle_xfem, dim=2, order=1, nnodes=3, kind=:subelement),
    136 => (family=:tetrahedron_xfem, dim=3, order=1, nnodes=4, kind=:subelement),
    138 => (family=:triangle_mini, dim=2, order=3, nnodes=4, kind=:basis_record),
    139 => (family=:tetrahedron_mini, dim=3, order=3, nnodes=5, kind=:basis_record),
)

# Record widths and link semantics are from `MElementCut.h`, `MSubElement.h`
# and the MSH2 reader/writer in pinned Gmsh 4.15.2. A `unit` greater than zero
# is both the fixed arity and, for decomposed records, the child-simplex width.
const MSH_SPECIAL_RECORDS = Dict{Int,NamedTuple}(
    34 => (unit=3, variable=true, links=:parent),
    35 => (unit=4, variable=true, links=:parent),
    67 => (unit=2, variable=false, links=:domains),
    68 => (unit=3, variable=false, links=:domains),
    69 => (unit=3, variable=true, links=:domains),
    70 => (unit=2, variable=false, links=:parent),
    133 => (unit=1, variable=false, links=:parent),
    134 => (unit=2, variable=false, links=:parent),
    135 => (unit=3, variable=false, links=:parent),
    136 => (unit=4, variable=false, links=:parent),
    # MINI basis selectors are serializable mesh records in Tessella only:
    # pinned Gmsh has no mesh-record case for them (verified above), so the
    # fixed-width link-free encoding is rejected for gmsh_compatible output.
    138 => (unit=4, variable=false, links=:none),
    139 => (unit=5, variable=false, links=:none),
)

function _msh_tag(msh::Integer,caller::AbstractString)
    _elements_reject_bool(msh,"$caller: Gmsh element type")
    return try
        Int(msh)
    catch err
        err isa InexactError || rethrow()
        throw(ArgumentError("$caller: Gmsh element type is outside Int bounds"))
    end
end

"""Return the fixed-node [`ElementSpec`](@ref) for a Gmsh numeric type."""
function msh_spec(msh::Integer)
    tag=_msh_tag(msh,"msh_spec")
    s=get(_MSH_CATALOG_LOOKUP, tag, nothing)
    if s === nothing
        haskey(MSH_SPECIAL_TYPES, tag) && throw(ArgumentError(
            "Elements: Gmsh element type $tag is special and is not an ordinary fixed-node element"))
        throw(ArgumentError("Elements: unknown Gmsh element type $msh"))
    end
    return s
end
# The spec, or `nothing` for a type without a fixed number of nodes or an unknown one.
_msh_spec_or_nothing(msh::Integer)=get(_MSH_CATALOG_LOOKUP,_msh_tag(msh,"msh_spec"),nothing)
"""Return the fixed number of local nodes for a Gmsh numeric type."""
msh_num_nodes(msh::Integer)=msh_spec(msh).nnodes
"""Return the topological dimension for a Gmsh numeric type."""
msh_dimension(msh::Integer)=msh_spec(msh).dim
"""Return the polynomial order for a Gmsh numeric type."""
msh_order(msh::Integer)=msh_spec(msh).order
"""Return the element-family symbol for a Gmsh numeric type."""
msh_family(msh::Integer)=msh_spec(msh).family

# Linear dim-3 element edges/faces shared by the mixed volume attribute
# passes and the classified volume projection — the MSH vertex orders of
# `MElement.h` (tet 4, hex 5, prism 6). Faces are listed in cyclic order.
const _VOLUME_CELL_EDGES = Dict{Int,Vector{NTuple{2,Int}}}(
    4=>[(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)],
    5=>[(1,2),(2,3),(3,4),(4,1),(5,6),(6,7),(7,8),(8,5),
        (1,5),(2,6),(3,7),(4,8)],
    6=>[(1,2),(2,3),(1,3),(4,5),(5,6),(4,6),(1,4),(2,5),(3,6)],
    7=>[(1,2),(2,3),(3,4),(4,1),(1,5),(2,5),(3,5),(4,5)],
    # type-140 trihedron: quad (1,2,3,4) collapsed along the (2,4) diagonal —
    # quad perimeter plus that diagonal.
    140=>[(1,2),(2,3),(3,4),(4,1),(2,4)])
const _VOLUME_CELL_FACES = Dict{Int,Vector{NTuple{N,Int} where N}}(
    4=>[(1,2,3),(1,2,4),(1,3,4),(2,3,4)],
    5=>[(1,2,3,4),(5,6,7,8),(1,2,6,5),(2,3,7,6),(3,4,8,7),(4,1,5,8)],
    6=>[(1,2,3),(4,5,6),(1,2,5,4),(2,3,6,5),(3,1,4,6)],
    7=>[(1,2,5),(4,1,5),(2,3,5),(3,4,5),(1,4,3,2)],
    # type-140 trihedron: quad face (1,2,3,4) + the two triangular faces
    # (1,2,4) and (2,3,4) sharing the (2,4) diagonal.
    140=>[(1,2,3,4),(1,2,4),(2,3,4)])

abstract type AbstractElementBlock end

# Marks storage whose producer certifies every invariant the public
# constructors check. Used by the incremental mesh authority, which appends to
# storage it validated row by row and must not copy or rescan it per append.
struct _TrustedMixedStorage end
const _TRUSTED_MIXED_STORAGE=_TrustedMixedStorage()

"""One homogeneous block: `nodes` is `nnodes × ncells` (1-based indices)."""
struct ElementBlock <: AbstractElementBlock
    msh::Int
    nodes::Matrix{Int32}
    tags::Vector{Int32}
    function ElementBlock(msh::Integer, nodes::AbstractMatrix{<:Integer},
                          tags::AbstractVector{<:Integer}=zeros(Int32,size(nodes,2)))
        _elements_reject_bool(msh,"ElementBlock: Gmsh type")
        _elements_reject_bool_values(nodes,"ElementBlock: node indices")
        _elements_reject_bool_values(tags,"ElementBlock: physical tags")
        spec=msh_spec(msh)
        size(nodes,1)==spec.nnodes || throw(ArgumentError(
            "ElementBlock: type $msh expects $(spec.nnodes) nodes per cell, got $(size(nodes,1))"))
        length(tags)==size(nodes,2) || throw(ArgumentError("ElementBlock: tag length mismatch"))
        size(nodes,2) <= typemax(Int32) || throw(ArgumentError(
            "ElementBlock: cell count exceeds the Int32 MSH limit"))
        N = try
            Matrix{Int32}(nodes)
        catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("ElementBlock: node indices must fit Int32: " *
                                sprint(showerror, err)))
        end
        T = try
            Vector{Int32}(tags)
        catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("ElementBlock: physical tags must fit Int32: " *
                                sprint(showerror, err)))
        end
        @inbounds for j in axes(N,2), i in axes(N,1)
            N[i,j]>=1 || throw(ArgumentError("ElementBlock: node index must be positive"))
        end
        @inbounds for t in T
            t>=0 || throw(ArgumentError("ElementBlock: negative physical tag"))
        end
        return new(Int(msh),N,T)
    end
    # A producer that has already validated its own storage hands it over
    # without the copy and the per-cell checks above.
    ElementBlock(::_TrustedMixedStorage,msh::Int,nodes::Matrix{Int32},tags::Vector{Int32})=
        new(msh,nodes,tags)
end

"""A 1-based reference to a cell in a [`MixedMesh`](@ref); `(0,0)` means absent."""
struct ElementRef
    block::Int32
    cell::Int32
    function ElementRef(block::Integer,cell::Integer)
        _elements_reject_bool(block,"ElementRef: block index")
        _elements_reject_bool(cell,"ElementRef: cell index")
        b=try Int(block) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("ElementRef: block index is outside Int bounds"))
        end
        c=try Int(cell) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("ElementRef: cell index is outside Int bounds"))
        end
        0<=b<=typemax(Int32) || throw(ArgumentError(
            "ElementRef: block index must be non-negative and fit Int32"))
        0<=c<=typemax(Int32) || throw(ArgumentError(
            "ElementRef: cell index must be non-negative and fit Int32"))
        (b==0)==(c==0) || throw(ArgumentError(
            "ElementRef: block and cell must either both be zero or both be positive"))
        return new(Int32(b),Int32(c))
    end
end
ElementRef()=ElementRef(0,0)

function _element_ref(value,context::AbstractString)
    value isa ElementRef && return value
    value isa Tuple && length(value)==2 || throw(ArgumentError(
        "$context must be an ElementRef or a (block, cell) tuple"))
    return try
        ElementRef(value[1],value[2])
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$context is invalid: "*sprint(showerror,err)))
    end
end

function _special_refs(values,ncells::Int,context::AbstractString)
    values===nothing && return fill(ElementRef(),ncells)
    values isa AbstractVector || throw(ArgumentError("$context must be a vector"))
    length(values)==ncells || throw(ArgumentError("$context length mismatch"))
    out=Vector{ElementRef}(undef,ncells)
    @inbounds for i in 1:ncells
        out[i]=_element_ref(values[i],"$context entry $i")
    end
    return out
end

function _special_domain_refs(values,ncells::Int,context::AbstractString)
    values===nothing && return fill(ElementRef(),2,ncells)
    values isa AbstractMatrix || throw(ArgumentError("$context must be a 2×ncells matrix"))
    size(values)==(2,ncells) || throw(ArgumentError("$context must be a 2×ncells matrix"))
    out=Matrix{ElementRef}(undef,2,ncells)
    @inbounds for j in 1:ncells, i in 1:2
        out[i,j]=_element_ref(values[i,j],"$context entry ($i,$j)")
    end
    return out
end

function _serializable_special_record(msh::Integer)
    _elements_reject_bool(msh,"SpecialElementBlock: Gmsh type")
    tag=try Int(msh) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("SpecialElementBlock: Gmsh type is outside Int bounds"))
    end
    record=get(MSH_SPECIAL_RECORDS,tag,nothing)
    record===nothing && throw(ArgumentError(
        haskey(MSH_SPECIAL_TYPES,tag) ?
        "SpecialElementBlock: Gmsh type $tag is not a serializable mesh record" :
        "SpecialElementBlock: unsupported Gmsh type $tag"))
    return tag,record
end

"""
    SpecialElementBlock(msh, cells, tags=zeros(...);
                        parent_refs=nothing, domain_refs=nothing)

A homogeneous block for Gmsh cut/sub-element records. `cells` contains one
connectivity vector per cell. Types 34, 35 and 69 store packed triangle or
tetrahedron decompositions, so their connectivity lengths must be positive
multiples of 3, 4 and 3 respectively. `parent_refs` and `domain_refs` retain
the MSH2 ownership links as mesh-cell references; an [`ElementRef`](@ref) of
`(0,0)` denotes a missing link.

MINI basis selectors 138/139 construct link-free fixed-width records (4 nodes
for the triangle, 5 for the tetrahedron). Pinned Gmsh 4.15.2 has no mesh-record
case for them, so writers reject them under `gmsh_compatible=true`; they are
for Tessella-to-Tessella serialization only.
"""
struct SpecialElementBlock <: AbstractElementBlock
    msh::Int
    connectivity::Vector{Int32}
    offsets::Vector{Int32}
    tags::Vector{Int32}
    parent_refs::Vector{ElementRef}
    domain_refs::Matrix{ElementRef}
    function SpecialElementBlock(msh::Integer,
                                 connectivity::AbstractVector{<:Integer},
                                 offsets::AbstractVector{<:Integer},
                                 tags::AbstractVector{<:Integer};
                                 parent_refs=nothing,domain_refs=nothing)
        _elements_reject_bool_values(
            connectivity,"SpecialElementBlock: node indices")
        _elements_reject_bool_values(offsets,"SpecialElementBlock: offsets")
        _elements_reject_bool_values(tags,"SpecialElementBlock: physical tags")
        tag,record=_serializable_special_record(msh)
        length(tags)<=typemax(Int32) || throw(ArgumentError(
            "SpecialElementBlock: cell count exceeds the Int32 MSH limit"))
        length(connectivity)<typemax(Int32) || throw(ArgumentError(
            "SpecialElementBlock: connectivity count exceeds the Int32 CSR limit"))
        ncells=length(tags)
        length(offsets)==ncells+1 || throw(ArgumentError(
            "SpecialElementBlock: offset length mismatch"))
        offsets[1]==1 || throw(ArgumentError(
            "SpecialElementBlock: offsets must start at 1"))
        offsets[end]==length(connectivity)+1 || throw(ArgumentError(
            "SpecialElementBlock: final offset does not match connectivity length"))
        C=try Vector{Int32}(connectivity) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("SpecialElementBlock: node indices must fit Int32: "*
                                sprint(showerror,err)))
        end
        O=try Vector{Int32}(offsets) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("SpecialElementBlock: offsets must fit Int32: "*
                                sprint(showerror,err)))
        end
        T=try Vector{Int32}(tags) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("SpecialElementBlock: physical tags must fit Int32: "*
                                sprint(showerror,err)))
        end
        parents=_special_refs(parent_refs,ncells,"SpecialElementBlock: parent_refs")
        domains=_special_domain_refs(domain_refs,ncells,"SpecialElementBlock: domain_refs")
        @inbounds for j in 1:ncells
            O[j]<=O[j+1] || throw(ArgumentError(
                "SpecialElementBlock: offsets must be nondecreasing"))
            width=Int(O[j+1])-Int(O[j])
            if record.variable
                width>0 && width%record.unit==0 || throw(ArgumentError(
                    "SpecialElementBlock: type $tag cell $j connectivity must be a positive multiple of $(record.unit)"))
            else
                width==record.unit || throw(ArgumentError(
                    "SpecialElementBlock: type $tag cell $j expects $(record.unit) nodes, got $width"))
            end
            T[j]>=0 || throw(ArgumentError(
                "SpecialElementBlock: negative physical tag"))
            if record.links===:parent
                (domains[1,j]==ElementRef()&&domains[2,j]==ElementRef()) ||
                    throw(ArgumentError(
                        "SpecialElementBlock: type $tag does not carry domain_refs"))
            elseif record.links===:domains
                parents[j]==ElementRef() || throw(ArgumentError(
                    "SpecialElementBlock: type $tag does not carry parent_refs"))
                domains[1,j]==ElementRef() && domains[2,j]!=ElementRef() &&
                    throw(ArgumentError(
                        "SpecialElementBlock: a second domain requires a first domain"))
            else
                (parents[j]==ElementRef() && domains[1,j]==ElementRef() &&
                 domains[2,j]==ElementRef()) || throw(ArgumentError(
                    "SpecialElementBlock: type $tag does not carry links"))
            end
        end
        @inbounds for node in C
            node>=1 || throw(ArgumentError(
                "SpecialElementBlock: node index must be positive"))
        end
        return new(tag,C,O,T,parents,domains)
    end
end

function SpecialElementBlock(msh::Integer,cells::AbstractVector,
                             tags::AbstractVector{<:Integer}=zeros(Int32,length(cells));
                             parent_refs=nothing,domain_refs=nothing)
    tag,_=_serializable_special_record(msh)
    length(cells)<=typemax(Int32) || throw(ArgumentError(
        "SpecialElementBlock: cell count exceeds the Int32 MSH limit"))
    length(tags)==length(cells) || throw(ArgumentError(
        "SpecialElementBlock: tag length mismatch"))
    offsets=Vector{Int32}(undef,length(cells)+1); offsets[1]=1
    total=0
    for (j,cell) in pairs(cells)
        cell isa AbstractVector || throw(ArgumentError(
            "SpecialElementBlock: cell $j connectivity must be a vector"))
        total=try Base.checked_add(total,length(cell)) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("SpecialElementBlock: connectivity count overflows Int"))
        end
        total<typemax(Int32) || throw(ArgumentError(
            "SpecialElementBlock: connectivity count exceeds the Int32 CSR limit"))
        offsets[j+1]=Int32(total+1)
    end
    connectivity=Vector{Int32}(undef,total); position=1
    for (j,cell) in pairs(cells)
        @inbounds for value in cell
            value isa Integer || throw(ArgumentError(
                "SpecialElementBlock: cell $j node indices must be integers"))
            _elements_reject_bool(
                value,"SpecialElementBlock: cell $j node index")
            connectivity[position]=try Int32(value) catch err
                err isa InterruptException && rethrow()
                throw(ArgumentError(
                    "SpecialElementBlock: cell $j node index must fit Int32"))
            end
            position+=1
        end
    end
    return SpecialElementBlock(tag,connectivity,offsets,tags;
        parent_refs=parent_refs,domain_refs=domain_refs)
end

function SpecialElementBlock(msh::Integer,nodes::AbstractMatrix{<:Integer},
                             tags::AbstractVector{<:Integer}=zeros(Int32,size(nodes,2));
                             parent_refs=nothing,domain_refs=nothing)
    tag,_=_serializable_special_record(msh)
    length(tags)==size(nodes,2) || throw(ArgumentError(
        "SpecialElementBlock: tag length mismatch"))
    cells=[@view nodes[:,j] for j in axes(nodes,2)]
    return SpecialElementBlock(tag,cells,tags;
        parent_refs=parent_refs,domain_refs=domain_refs)
end

const MixedElementBlock=Union{ElementBlock,SpecialElementBlock}

@inline _block_ncells(block::ElementBlock)=size(block.nodes,2)
@inline _block_ncells(block::SpecialElementBlock)=length(block.tags)
@inline _block_dim(block::ElementBlock)=msh_spec(block.msh).dim
@inline _block_dim(block::SpecialElementBlock)=MSH_SPECIAL_TYPES[block.msh].dim
@inline _block_order(block::ElementBlock)=msh_spec(block.msh).order
@inline _block_order(block::SpecialElementBlock)=MSH_SPECIAL_TYPES[block.msh].order
@inline _cell_arity(block::ElementBlock,cell::Int)=size(block.nodes,1)
@inline _cell_arity(block::SpecialElementBlock,cell::Int)=
    Int(block.offsets[cell+1])-Int(block.offsets[cell])
@inline _cell_node(block::ElementBlock,cell::Int,slot::Int)=block.nodes[slot,cell]
@inline _cell_node(block::SpecialElementBlock,cell::Int,slot::Int)=
    block.connectivity[Int(block.offsets[cell])+slot-1]

@inline _copy_mixed_block(block::ElementBlock)=
    ElementBlock(block.msh,block.nodes,block.tags)
@inline _copy_mixed_block(block::SpecialElementBlock)=
    SpecialElementBlock(block.msh,block.connectivity,block.offsets,block.tags;
                        parent_refs=block.parent_refs,
                        domain_refs=block.domain_refs)

function _mixed_positive_int32(value,context::AbstractString)
    value isa Integer || throw(ArgumentError("$context must be an integer"))
    _elements_reject_bool(value,context)
    converted=try Int(value) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$context is outside Int bounds"))
    end
    1<=converted<=typemax(Int32) || throw(ArgumentError(
        "$context must be positive and fit Int32"))
    return Int32(converted)
end

function _mixed_int32_vector(values,context::AbstractString;
                             positive=false,nonzero=false,absolute_fits=false,
                             unique_values=false)
    (values isa AbstractVector || values isa Tuple) || throw(ArgumentError(
        "$context values must be a vector or tuple"))
    # The values seen so far are kept only when repeats are refused.
    out=Int32[]; seen=unique_values ? Set{Int32}() : nothing
    for value in values
        value isa Integer || throw(ArgumentError("$context must be an integer"))
        _elements_reject_bool(value,context)
        converted=try Int(value) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("$context is outside Int bounds"))
        end
        if absolute_fits
            -typemax(Int32)<=converted<=typemax(Int32) || throw(ArgumentError(
                "$context magnitude must fit Int32"))
        else
            typemin(Int32)<=converted<=typemax(Int32) || throw(ArgumentError(
                "$context must fit Int32"))
        end
        positive && converted<=0 && throw(ArgumentError("$context must be positive"))
        nonzero && converted==0 && throw(ArgumentError("$context cannot be zero"))
        item=Int32(converted)
        if seen!==nothing
            item in seen && throw(ArgumentError("$context values must be unique"))
            push!(seen,item)
        end
        push!(out,item)
    end
    return out
end

# The same checks, in the same order, and the same fresh copy for values that
# are `Int32` already: nothing can fail to convert, so there is no element
# test, no `try` and, for a short list, no set. Entity records are built and
# copied through here four lists at a time.
function _mixed_int32_vector(values::Vector{Int32},context::AbstractString;
                             positive=false,nonzero=false,absolute_fits=false,
                             unique_values=false)
    count=length(values)
    out=Vector{Int32}(undef,count)
    seen=unique_values && count>32 ? Set{Int32}() : nothing
    for index in 1:count
        item=values[index]
        absolute_fits && item==typemin(Int32) && throw(ArgumentError(
            "$context magnitude must fit Int32"))
        positive && item<=0 && throw(ArgumentError("$context must be positive"))
        nonzero && item==0 && throw(ArgumentError("$context cannot be zero"))
        if seen!==nothing
            item in seen && throw(ArgumentError("$context values must be unique"))
            push!(seen,item)
        elseif unique_values
            for earlier in 1:index-1
                out[earlier]==item && throw(ArgumentError("$context values must be unique"))
            end
        end
        out[index]=item
    end
    return out
end

function _mixed_positive_tag_vector(values,context::AbstractString;unique_values=false)
    (values isa AbstractVector || values isa Tuple) || throw(ArgumentError(
        "$context values must be a vector or tuple"))
    out=UInt64[]; seen=Set{UInt64}()
    capacity=length(values)
    sizehint!(out,capacity);sizehint!(seen,capacity)
    for value in values
        value isa Integer || throw(ArgumentError("$context must be an integer"))
        _elements_reject_bool(value,context)
        value>0 || throw(ArgumentError("$context must be positive"))
        converted=try UInt64(value) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("$context must fit an unsigned 64-bit MSH tag"))
        end
        unique_values && converted in seen && throw(ArgumentError(
            "$context values must be unique"))
        push!(seen,converted); push!(out,converted)
    end
    return out
end

struct _OwnedMixedPeriodicLink end
const _OWNED_MIXED_PERIODIC_LINK=_OwnedMixedPeriodicLink()

"""
    MixedPeriodicLink(dim, slave_entity, master_entity, slave_nodes, master_nodes;
                      affine=nothing)

Owned periodic-entity metadata for a mixed mesh. `slave_nodes[i]` corresponds to
`master_nodes[i]`; both arrays contain Tessella's compact internal node indices.
`affine` is `nothing` or a finite nonsingular 4×4 affine transform supplied as a
matrix or as 16 entries in Gmsh row-major order. Dimensions 0 through 3 match the
entity dimensions the MSH periodic grammar carries. Gmsh 4.15.2 itself only emits
dimensions 0, 1, and 2 — volume links read from other writers round trip
structurally.
"""
struct MixedPeriodicLink
    dim::Int
    slave_entity::Int32
    master_entity::Int32
    affine::Union{Nothing,NTuple{16,Float64}}
    slave_nodes::Vector{Int32}
    master_nodes::Vector{Int32}
    function MixedPeriodicLink(::_OwnedMixedPeriodicLink,dim::Int,
                               slave_entity::Int32,master_entity::Int32,
                               affine::Union{Nothing,NTuple{16,Float64}},
                               slave_nodes::Vector{Int32},
                               master_nodes::Vector{Int32})
        return new(dim,slave_entity,master_entity,affine,slave_nodes,master_nodes)
    end
end

function MixedPeriodicLink(dim::Integer,slave_entity::Integer,
                           master_entity::Integer,slave_nodes,master_nodes;
                           affine=nothing)
    _elements_reject_bool(dim,"MixedPeriodicLink: dimension")
    dimension=try Int(dim) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("MixedPeriodicLink: dimension is outside Int bounds"))
    end
    0<=dimension<=3 || throw(ArgumentError(
        "MixedPeriodicLink: dimension $dimension is outside 0:3"))
    slave=_mixed_positive_int32(
        slave_entity,"MixedPeriodicLink: slave entity tag")
    master=_mixed_positive_int32(
        master_entity,"MixedPeriodicLink: master entity tag")
    slave!=master || throw(ArgumentError(
        "MixedPeriodicLink: slave and master entity tags must differ"))
    slaves=_mixed_int32_vector(
        slave_nodes,"MixedPeriodicLink: slave node";
        positive=true,unique_values=true)
    masters=_mixed_int32_vector(
        master_nodes,"MixedPeriodicLink: master node";
        positive=true,unique_values=true)
    length(slaves)==length(masters) || throw(ArgumentError(
        "MixedPeriodicLink: slave and master node counts differ"))
    transform=if affine===nothing
        nothing
    else
        _,_,stored=_periodic_affine_input(
            affine,"MixedPeriodicLink";name="affine transform")
        stored
    end
    return MixedPeriodicLink(
        _OWNED_MIXED_PERIODIC_LINK,dimension,slave,master,transform,slaves,masters)
end

@inline _copy_mixed_periodic_link(link::MixedPeriodicLink)=MixedPeriodicLink(
    link.dim,link.slave_entity,link.master_entity,
    link.slave_nodes,link.master_nodes;affine=link.affine)


# Native entity identity is admitted only by bound model/file producers. The
# public constructor retains its positive-tag contract.
struct _NativeMixedEntity end
const _NATIVE_MIXED_ENTITY=_NativeMixedEntity()

function _mixed_native_entity_tag(value,context::AbstractString)
    value isa Integer || throw(ArgumentError("$context must be an integer"))
    _elements_reject_bool(value,context)
    converted=try Int(value) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$context is outside Int bounds"))
    end
    0<=converted<=typemax(Int32) || throw(ArgumentError(
        "$context must be non-negative and fit Int32"))
    return Int32(converted)
end

# Bounds given in any other admitted form: a tuple or vector of six reals, or
# of three for a point.
function _mixed_entity_bounds(bounds,d::Int)
    (bounds isa Tuple || bounds isa AbstractVector) || throw(ArgumentError(
        "MixedEntity: bounds must be a tuple or vector"))
    given=collect(bounds)
    _elements_reject_bool_values(given,"MixedEntity: bounds")
    raw=d==0 && length(given)==3 ? vcat(given,given) : given
    length(raw)==6 || throw(ArgumentError(
        "MixedEntity: bounds must contain six values (or three for a point)"))
    return ntuple(6) do i
        value=try Float64(raw[i]) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("MixedEntity: bounds must be Float64-representable"))
        end
        isfinite(value) || throw(ArgumentError("MixedEntity: non-finite bound"))
        value
    end
end

"""
One MSH v4 geometric entity, including all physical memberships, signed boundary
tags, and any embedded curves owned by a surface. `physical_tags` can be given
with a minus for a group that holds the entity reversed, as in the file. They
are read back as numbers of groups; `signed_physical_tags` has them with their
signs. `embedded_curves` records the
Gmsh 4.15.2 codimension-one surface embedding extension; it is valid only for
dimension-two entities. `partitions` and `parent` carry `\$PartitionedEntities`
memberships and the parent link — both are empty/`(-1,-1)` for an ordinary
entity and both are required together for a partitioned entity.
"""
struct MixedEntity
    dim::Int
    tag::Int32
    bbox::NTuple{6,Float64}
    signed_physical_tags::Vector{Int32}
    boundaries::Vector{Int32}
    embedded_curves::Vector{Int32}
    partitions::Vector{Int32}
    parent::Tuple{Int,Int32}
    function MixedEntity(native::Union{Nothing,_NativeMixedEntity},
                         dim::Integer,tag::Integer,bounds;
                         physical_tags=Int32[],boundaries=Int32[],
                         embedded_curves=Int32[],partitions=Int32[],
                         parent=(-1,-1))
        _elements_reject_bool(dim,"MixedEntity: dimension")
        d=try Int(dim) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("MixedEntity: dimension is outside Int bounds"))
        end
        0<=d<=3 || throw(ArgumentError("MixedEntity: dimension $d is outside 0:3"))
        t=native===nothing ? _mixed_positive_int32(tag,"MixedEntity: entity tag") :
                             _mixed_native_entity_tag(tag,"MixedEntity: entity tag")
        # Six `Float64` bounds, what every producer and every copy passes,
        # need no collection and no conversion: only the finiteness test of
        # the general route applies to them.
        converted=if bounds isa NTuple{6,Float64}
            all(isfinite,bounds) || throw(ArgumentError("MixedEntity: non-finite bound"))
            bounds
        else
            _mixed_entity_bounds(bounds,d)
        end
        all(converted[i]<=converted[i+3] for i in 1:3) || throw(ArgumentError(
            "MixedEntity: reversed bounding box"))
        if d==0
            all(isequal(converted[i],converted[i+3]) for i in 1:3) || throw(ArgumentError(
                "MixedEntity: point bounds must be degenerate"))
        end
        physical=_mixed_int32_vector(physical_tags,"MixedEntity: physical tag";
                                     nonzero=true,absolute_fits=true)
        boundary=_mixed_int32_vector(boundaries,"MixedEntity: boundary tag";
                                     nonzero=native===nothing || d!=1,absolute_fits=true)
        embedded=_mixed_int32_vector(
            embedded_curves,"MixedEntity: embedded curve tag";
            positive=true,unique_values=true)
        d==0 && !isempty(boundary) && throw(ArgumentError(
            "MixedEntity: point entities cannot have boundaries"))
        d==2 || isempty(embedded) || throw(ArgumentError(
            "MixedEntity: embedded curves are valid only on surface entities"))
        # Without embedded curves none can also be a bounding curve.
        if !isempty(embedded)
            boundary_curves=Set(abs.(boundary))
            any(curve->curve in boundary_curves,embedded) && throw(ArgumentError(
                "MixedEntity: a curve cannot be both bounding and embedded"))
            sort!(embedded)
        end
        parts=_mixed_int32_vector(partitions,"MixedEntity: partition tag";
                                  positive=true)
        parent isa Tuple && length(parent)==2 || throw(ArgumentError(
            "MixedEntity: parent must be a (dimension, tag) tuple"))
        (parent[1] isa Integer && parent[2] isa Integer) || throw(
            ArgumentError("MixedEntity: parent must contain integers"))
        _elements_reject_bool(parent[1],"MixedEntity: parent dimension")
        _elements_reject_bool(parent[2],"MixedEntity: parent tag")
        pdim=try Int(parent[1]) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("MixedEntity: parent dimension is outside Int bounds"))
        end
        -1<=pdim<=3 || throw(ArgumentError(
            "MixedEntity: parent dimension $pdim is outside -1:3"))
        ptag=pdim<0 ? -1 :
             _mixed_positive_int32(parent[2],"MixedEntity: parent entity tag")
        pdim<0 && parent[2]!=-1 && throw(ArgumentError(
            "MixedEntity: an absent parent must be (-1,-1)"))
        isempty(parts)!=(pdim<0) && throw(ArgumentError(
            "MixedEntity: partition memberships and a parent link must be " *
            "present together"))
        return new(d,t,converted,physical,boundary,embedded,parts,
                   (pdim,Int32(ptag)))
    end
    # Fields taken from a record that passed the checks above.
    MixedEntity(::_TrustedMixedStorage,dim::Int,tag::Int32,bbox::NTuple{6,Float64},
                physical_tags::Vector{Int32},boundaries::Vector{Int32},
                embedded_curves::Vector{Int32},partitions::Vector{Int32},
                parent::Tuple{Int,Int32})=
        new(dim,tag,bbox,physical_tags,boundaries,embedded_curves,partitions,parent)
end

function Base.getproperty(entity::MixedEntity,name::Symbol)
    name===:physical_tags || return getfield(entity,name)
    tags=getfield(entity,:signed_physical_tags)
    return any(<(0),tags) ? abs.(tags) : tags
end
Base.propertynames(::MixedEntity)=(fieldnames(MixedEntity)...,:physical_tags)

function MixedEntity(dim::Integer,tag::Integer,bounds;
                     physical_tags=Int32[],boundaries=Int32[],
                     embedded_curves=Int32[],partitions=Int32[],parent=(-1,-1))
    return MixedEntity(nothing,dim,tag,bounds;physical_tags,boundaries,
                       embedded_curves,partitions,parent)
end

function _native_mixed_entity(dim::Integer,tag::Integer,bounds;
                              physical_tags=Int32[],boundaries=Int32[],
                              embedded_curves=Int32[],partitions=Int32[],parent=(-1,-1))
    return MixedEntity(_NATIVE_MIXED_ENTITY,dim,tag,bounds;physical_tags,boundaries,
                       embedded_curves,partitions,parent)
end

function _copy_mixed_entity(entity::MixedEntity)
    return MixedEntity(entity.tag==0 || any(iszero,entity.boundaries) ? _NATIVE_MIXED_ENTITY : nothing,
        entity.dim,entity.tag,entity.bbox;physical_tags=entity.signed_physical_tags,
        boundaries=entity.boundaries,embedded_curves=entity.embedded_curves,
        partitions=entity.partitions,parent=entity.parent)
end

function _mixed_declared_entity_tag(value,dim::Int,entities,context::AbstractString)
    if value isa Integer && !isa(value,Bool) && value==0 && haskey(entities,(dim,0))
        return Int32(0)
    end
    return _mixed_positive_int32(value,context)
end

# Duplicate detection over external tags, in encounter order. The tags of a
# generated or imported mesh are dense, so a bitmap over their span replaces a
# hash set; widely scattered tags keep the set.
struct _SeenTags
    low::UInt64
    bits::BitVector
    set::Set{UInt64}
end

function _SeenTags(groups)
    low=typemax(UInt64);high=UInt64(0);count=0
    for group in groups
        count+=length(group)
        for tag in group
            low=min(low,tag);high=max(high,tag)
        end
    end
    if count>0 && high-low<UInt64(16)*UInt64(count)+UInt64(4096)
        return _SeenTags(low,falses(Int(high-low)+1),Set{UInt64}())
    end
    seen=Set{UInt64}();sizehint!(seen,count)
    return _SeenTags(low,falses(0),seen)
end

# Record `tag`; true when it had been recorded before.
@inline function _seen_tag!(seen::_SeenTags,tag::UInt64)
    if !isempty(seen.bits)
        index=Int(tag-seen.low)+1
        @inbounds seen.bits[index] && return true
        @inbounds seen.bits[index]=true
        return false
    end
    tag in seen.set && return true
    push!(seen.set,tag)
    return false
end

# Suppress the autogenerated positional constructor: all public metadata
# construction must pass through the copying and validation path below.
# Zero is admitted only for operation-owned native forceNum metadata.
function _mixed_mesh_tag_vector(values,context;unique_values=false,allow_zero=false)
    allow_zero || return _mixed_positive_tag_vector(values,context;unique_values)
    (values isa AbstractVector || values isa Tuple) || throw(ArgumentError(
        "$context: tags must be vectors or tuples"))
    tags=UInt64[];sizehint!(tags,length(values))
    for value in values
        value isa Integer && !(value isa Bool) && value>=0 || throw(ArgumentError(
            "$context: tags must be nonnegative integers"))
        tag=try UInt64(value) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("$context: tag is outside UInt64 bounds"))
        end
        push!(tags,tag)
    end
    unique_values && !allunique(tags) && throw(ArgumentError("$context: duplicate tag"))
    return tags
end

"""
    NodeParameter

The parametric coordinates of one mesh node on its entity: none (a Point), `u`
(a Curve), `(u, v)` (a Surface) or `(u, v, w)`. It reads as an
`AbstractVector{Float64}` and is a plain value, not a heap object, so a vector
of them (`Vector{Union{Nothing,NodeParameter}}`, as in `MixedEntityData`)
holds every node's coordinates inline. `copy` and `collect` give a `Vector{Float64}`.
"""
struct NodeParameter <: AbstractVector{Float64}
    values::NTuple{3,Float64}
    count::Int8
    global _node_parameter(values::NTuple{3,Float64},count::Int)=new(values,Int8(count))
end

function NodeParameter(values::AbstractVector{<:Real})
    values isa NodeParameter && return values
    count=length(values)
    count<=3 || throw(ArgumentError("a node has at most three parametric coordinates, not $count"))
    first=firstindex(values)
    return _node_parameter((count>=1 ? Float64(values[first]) : 0.0,
                            count>=2 ? Float64(values[first+1]) : 0.0,
                            count>=3 ? Float64(values[first+2]) : 0.0),count)
end
NodeParameter(values::Tuple{Vararg{Real}})=NodeParameter(collect(Float64,values))
NodeParameter(value::Real)=_node_parameter((Float64(value),0.0,0.0),1)
NodeParameter(u::Real,v::Real)=_node_parameter((Float64(u),Float64(v),0.0),2)
NodeParameter()=_node_parameter((0.0,0.0,0.0),0)

Base.size(p::NodeParameter)=(Int(getfield(p,:count)),)
Base.length(p::NodeParameter)=Int(getfield(p,:count))
Base.IndexStyle(::Type{NodeParameter})=IndexLinear()
Base.@propagate_inbounds function Base.getindex(p::NodeParameter,i::Int)
    @boundscheck 1<=i<=getfield(p,:count) || throw(BoundsError(p,i))
    return getfield(p,:values)[i]
end
Base.convert(::Type{NodeParameter},values::AbstractVector{<:Real})=NodeParameter(values)
Base.:(==)(a::NodeParameter,b::NodeParameter)=
    getfield(a,:count)==getfield(b,:count) && all(i->a[i]==b[i],1:length(a))
Base.isequal(a::NodeParameter,b::NodeParameter)=
    getfield(a,:count)==getfield(b,:count) && all(i->isequal(a[i],b[i]),1:length(a))

# One node's parametric coordinates or `nothing`, per node row.
const NodeParameterColumn=Vector{Union{Nothing,NodeParameter}}

struct _OwnedMixedEntityData end
const _OWNED_MIXED_ENTITY_DATA = _OwnedMixedEntityData()

"""
    MixedEntityData(entities; ...)

Optional lossless MSH v4 metadata. Node arrays align with mesh coordinates;
`block_entities` and `external_element_tags` align with every block and cell.
`node_parametric` holds one `NodeParameter` or `nothing` per node:
`nothing` denotes a non-parametric node block, while an empty parameter
preserves a parametric dimension-zero block. The constructor accepts any
vector of real values (at most three) or `nothing` per node. External node and
element tags use the format's full unsigned 64-bit `size_t` range.
"""
struct MixedEntityData
    entities::Dict{Tuple{Int,Int},MixedEntity}
    node_entities::Vector{Tuple{Int,Int32}}
    node_parametric::NodeParameterColumn
    external_node_tags::Vector{UInt64}
    block_entities::Vector{Vector{Int32}}
    external_element_tags::Vector{Vector{UInt64}}
    native_mesh_tags::Bool
    function MixedEntityData(::_OwnedMixedEntityData,
                             entities::Dict{Tuple{Int,Int},MixedEntity},
                             node_entities::Vector{Tuple{Int,Int32}},
                             node_parametric::NodeParameterColumn,
                             external_node_tags::Vector{UInt64},
                             block_entities::Vector{Vector{Int32}},
                             external_element_tags::Vector{Vector{UInt64}},native_mesh_tags::Bool=false)
        return new(entities,node_entities,node_parametric,external_node_tags,
                   block_entities,external_element_tags,native_mesh_tags)
    end
end

function MixedEntityData(entities::AbstractDict=Dict{Tuple{Int,Int},MixedEntity}();
                         node_entities=Tuple{Int,Int32}[],
                         node_parametric=NodeParameterColumn(),
                         external_node_tags=UInt64[],
                         block_entities=Vector{Int32}[],
                         external_element_tags=Vector{UInt64}[],_native_mesh_tags::Bool=false)
    copied_entities=Dict{Tuple{Int,Int},MixedEntity}()
    for (key,entity) in pairs(entities)
        entity isa MixedEntity || throw(ArgumentError(
            "MixedEntityData: entity values must be MixedEntity objects"))
        key isa Tuple && length(key)==2 || throw(ArgumentError(
            "MixedEntityData: entity keys must be (dimension, tag) tuples"))
        (key[1] isa Integer && key[2] isa Integer) || throw(ArgumentError(
            "MixedEntityData: entity keys must contain integers"))
        _elements_reject_bool(key[1],"MixedEntityData: entity-key dimension")
        _elements_reject_bool(key[2],"MixedEntityData: entity-key tag")
        key_dim=try Int(key[1]) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("MixedEntityData: entity-key dimension is outside Int bounds"))
        end
        key_tag=try Int(key[2]) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("MixedEntityData: entity-key tag is outside Int bounds"))
        end
        (key_dim,key_tag)==(entity.dim,Int(entity.tag)) || throw(ArgumentError(
            "MixedEntityData: entity key does not match its record"))
        copied_entities[(key_dim,key_tag)]=_copy_mixed_entity(entity)
    end
    copied_node_entities=Tuple{Int,Int32}[]
    for key in node_entities
        key isa Tuple && length(key)==2 || throw(ArgumentError(
            "MixedEntityData: node classification must be a (dimension, tag) tuple"))
        (key[1] isa Integer && key[2] isa Integer) || throw(ArgumentError(
            "MixedEntityData: node classification must contain integers"))
        _elements_reject_bool(key[1],"MixedEntityData: node dimension")
        dim=try Int(key[1]) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("MixedEntityData: node dimension is outside Int bounds"))
        end
        0<=dim<=3 || throw(ArgumentError(
            "MixedEntityData: node dimension $dim is outside 0:3"))
        tag=_mixed_declared_entity_tag(key[2],dim,copied_entities,
            "MixedEntityData: node entity tag")
        push!(copied_node_entities,(dim,tag))
    end
    copied_parametric=NodeParameterColumn();sizehint!(copied_parametric,length(node_parametric))
    for parameters in node_parametric
        if parameters===nothing
            push!(copied_parametric,nothing)
        elseif parameters isa NodeParameter
            all(isfinite,parameters) || throw(ArgumentError(
                "MixedEntityData: non-finite node parameter"))
            push!(copied_parametric,parameters)
        else
            parameters isa AbstractVector{<:Real} || throw(ArgumentError(
                "MixedEntityData: node parameters must be vectors or nothing"))
            _elements_reject_bool_values(
                parameters,"MixedEntityData: node parameters")
            values=try Vector{Float64}(parameters) catch err
                err isa InterruptException && rethrow()
                throw(ArgumentError("MixedEntityData: node parameters must be Float64-representable"))
            end
            all(isfinite,values) || throw(ArgumentError(
                "MixedEntityData: non-finite node parameter"))
            length(values)<=3 || throw(ArgumentError(
                "MixedEntityData: node $(length(copied_parametric)+1) parametric-coordinate length mismatch"))
            push!(copied_parametric,NodeParameter(values))
        end
    end
    node_tags=_mixed_mesh_tag_vector(
        external_node_tags,"MixedEntityData: external node tag";unique_values=true,
        allow_zero=_native_mesh_tags)
    length(copied_node_entities)==length(copied_parametric)==length(node_tags) ||
        throw(ArgumentError(
            "MixedEntityData: node metadata arrays must have equal lengths"))
    for i in eachindex(copied_node_entities)
        parameters=copied_parametric[i]
        parameters===nothing || length(parameters)==copied_node_entities[i][1] ||
            throw(ArgumentError(
                "MixedEntityData: node $i parametric-coordinate length mismatch"))
    end
    copied_block_entities=Vector{Vector{Int32}}()
    declared_zero=any(entity->entity.tag==0,values(copied_entities))
    for entities_in_block in block_entities
        owned=_mixed_int32_vector(entities_in_block,
            "MixedEntityData: cell entity tag";positive=!declared_zero)
        declared_zero && any(<(0),owned) && throw(ArgumentError(
            "MixedEntityData: cell entity tag must be positive"))
        push!(copied_block_entities,owned)
    end
    copied_element_tags=Vector{Vector{UInt64}}()
    for tags_in_block in external_element_tags
        push!(copied_element_tags,_mixed_mesh_tag_vector(
            tags_in_block,"MixedEntityData: external element tag";allow_zero=_native_mesh_tags))
    end
    seen_element_tags=_SeenTags(copied_element_tags)
    for tags in copied_element_tags,tag in tags
        _seen_tag!(seen_element_tags,tag) && throw(ArgumentError(
            "MixedEntityData: duplicate external element tag $tag"))
    end
    length(copied_block_entities)==length(copied_element_tags) || throw(ArgumentError(
        "MixedEntityData: cell metadata block arrays must have equal lengths"))
    for i in eachindex(copied_block_entities)
        length(copied_block_entities[i])==length(copied_element_tags[i]) ||
            throw(ArgumentError(
                "MixedEntityData: cell metadata length mismatch in block $i"))
    end
    return MixedEntityData(
        _OWNED_MIXED_ENTITY_DATA,copied_entities,copied_node_entities,
        copied_parametric,node_tags,copied_block_entities,copied_element_tags,_native_mesh_tags)
end

"""
    MixedGhostElement

One `\$GhostElements` record: `element` is the flat internal element index
(1:N in `blocks` order, matching `MshDataSection.elements`), `partition` is
the partition the record's element is a ghost of, and `ghost_partitions`
lists the partitions that own a copy.
"""
struct MixedGhostElement
    element::Int32
    partition::Int32
    ghost_partitions::Vector{Int32}
    function MixedGhostElement(element::Integer,partition::Integer,
                               ghost_partitions)
        _elements_reject_bool(element,"MixedGhostElement: element index")
        _elements_reject_bool(partition,"MixedGhostElement: partition tag")
        index=try Int32(element) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "MixedGhostElement: element index is outside Int32 bounds"))
        end
        index>=1 || throw(ArgumentError(
            "MixedGhostElement: element index must be positive"))
        part=_mixed_positive_int32(partition,"MixedGhostElement: partition tag")
        ghosts=_mixed_int32_vector(
            ghost_partitions,"MixedGhostElement: ghost partition tag";
            positive=true)
        return new(index,part,ghosts)
    end
end

@inline _copy_mixed_ghost_element(record::MixedGhostElement)=MixedGhostElement(
    record.element,record.partition,record.ghost_partitions)

# Suppress the autogenerated positional constructor: all public metadata
# construction must pass through the copying and validation path below.
struct _OwnedMixedPartitionData end
const _OWNED_MIXED_PARTITION_DATA = _OwnedMixedPartitionData()

"""
    MixedPartitionData(num_partitions; entities, ghost_entities, ghost_elements)

Optional MSH 4.1 partition metadata parsed from `\$PartitionedEntities` and
`\$GhostElements`. `entities` holds the partitioned entity records keyed by
`(dimension, tag)` — each carries its `partitions` memberships and `parent`
link into the global entities. `ghost_entities` holds the `(tag, partition)`
pairs of ghost entities, which live at the model dimension. `ghost_elements`
holds the per-element ghost records. Construction detaches every mutable
array supplied by the caller.
"""
struct MixedPartitionData
    num_partitions::Int32
    entities::Dict{Tuple{Int,Int},MixedEntity}
    ghost_entities::Vector{Tuple{Int32,Int32}}
    ghost_elements::Vector{MixedGhostElement}
    function MixedPartitionData(::_OwnedMixedPartitionData,
                                num_partitions::Int32,
                                entities::Dict{Tuple{Int,Int},MixedEntity},
                                ghost_entities::Vector{Tuple{Int32,Int32}},
                                ghost_elements::Vector{MixedGhostElement})
        return new(num_partitions,entities,ghost_entities,ghost_elements)
    end
end

function MixedPartitionData(num_partitions::Integer;
                            entities::AbstractDict=Dict{Tuple{Int,Int},MixedEntity}(),
                            ghost_entities=Tuple{Int32,Int32}[],
                            ghost_elements=MixedGhostElement[])
    _elements_reject_bool(num_partitions,"MixedPartitionData: partition count")
    count=try Int32(num_partitions) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError(
            "MixedPartitionData: partition count is outside Int32 bounds"))
    end
    count>=0 || throw(ArgumentError(
        "MixedPartitionData: partition count must be non-negative"))
    copied_entities=Dict{Tuple{Int,Int},MixedEntity}()
    for (key,entity) in pairs(entities)
        entity isa MixedEntity || throw(ArgumentError(
            "MixedPartitionData: entity values must be MixedEntity objects"))
        key isa Tuple && length(key)==2 || throw(ArgumentError(
            "MixedPartitionData: entity keys must be (dimension, tag) tuples"))
        (key[1] isa Integer && key[2] isa Integer) || throw(ArgumentError(
            "MixedPartitionData: entity keys must contain integers"))
        _elements_reject_bool(key[1],"MixedPartitionData: entity-key dimension")
        _elements_reject_bool(key[2],"MixedPartitionData: entity-key tag")
        key_dim=try Int(key[1]) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "MixedPartitionData: entity-key dimension is outside Int bounds"))
        end
        key_tag=try Int(key[2]) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "MixedPartitionData: entity-key tag is outside Int bounds"))
        end
        (key_dim,key_tag)==(entity.dim,Int(entity.tag)) || throw(ArgumentError(
            "MixedPartitionData: entity key does not match its record"))
        isempty(entity.partitions) && throw(ArgumentError(
            "MixedPartitionData: entity $key carries no partition memberships"))
        entity.parent[1]<0 && throw(ArgumentError(
            "MixedPartitionData: entity $key carries no parent link"))
        copied_entities[(key_dim,key_tag)]=_copy_mixed_entity(entity)
    end
    ghost_entities isa AbstractVector || throw(ArgumentError(
        "MixedPartitionData: ghost_entities must be a vector"))
    copied_ghost_entities=Tuple{Int32,Int32}[]
    for (index,record) in pairs(ghost_entities)
        record isa Tuple && length(record)==2 || throw(ArgumentError(
            "MixedPartitionData: ghost entity $index must be a " *
            "(tag, partition) tuple"))
        (record[1] isa Integer && record[2] isa Integer) || throw(ArgumentError(
            "MixedPartitionData: ghost entity $index must contain integers"))
        _elements_reject_bool(record[1],"MixedPartitionData: ghost entity tag")
        _elements_reject_bool(record[2],"MixedPartitionData: ghost partition")
        tag=_mixed_positive_int32(record[1],"MixedPartitionData: ghost entity tag")
        partition=_mixed_positive_int32(
            record[2],"MixedPartitionData: ghost partition")
        push!(copied_ghost_entities,(tag,partition))
    end
    ghost_elements isa AbstractVector || throw(ArgumentError(
        "MixedPartitionData: ghost_elements must be a vector"))
    copied_ghost_elements=MixedGhostElement[]
    for (index,record) in pairs(ghost_elements)
        record isa MixedGhostElement || throw(ArgumentError(
            "MixedPartitionData: ghost element $index must be a " *
            "MixedGhostElement"))
        push!(copied_ghost_elements,_copy_mixed_ghost_element(record))
    end
    return MixedPartitionData(
        _OWNED_MIXED_PARTITION_DATA,count,copied_entities,
        copied_ghost_entities,copied_ghost_elements)
end

@inline _copy_mixed_partition_data(data::MixedPartitionData)=MixedPartitionData(
    data.num_partitions;entities=data.entities,
    ghost_entities=data.ghost_entities,ghost_elements=data.ghost_elements)

# Internal readers may transfer freshly allocated storage without a second
# full copy; public construction always takes the detached path.
struct _OwnedMixedMesh end
# UID-decoded preserved view-data sections carry their logical storage extent
# so later writer passes can renumber rows without losing insertion history.
struct _MshUIDContext
    logical_extent::UInt64
    _MshUIDContext(extent::UInt64)=new(extent)
end

"""
    MshAncillarySection

A verbatim MSH section `read_mixed_msh` does not structurally model
(`\$Comments`, `\$InterpolationScheme`, or any
unrecognized section).
`payload` holds the raw bytes between the `\$Name` and `\$EndName` lines;
`binary` records whether the payload came from a binary-mode section.
`anchor` is the index of the canonical section it followed on input
(0=`MeshFormat`, 1=`PhysicalNames`, 2=`Entities`, 3=`Nodes`, 4=`Elements`,
5=`Periodic`); `write_mixed_msh` re-emits preserved sections after the
corresponding emitted section, or at the end when the anchor section is not
written.
"""
struct MshAncillarySection
    name::String
    binary::Bool
    payload::Vector{UInt8}
    anchor::Int32
    uid_context::Union{Nothing,_MshUIDContext}
end

MshAncillarySection(name,binary,payload,anchor)=
    MshAncillarySection(name,binary,payload,anchor,nothing)

"""
    MshDataSection

A parsed MSH view-data section (`\$NodeData`, `\$ElementData`, or
`\$ElementNodeData`). Header strings, reals, and integers are kept verbatim;
tag columns are stored as internal indices — `nodes` holds one internal node
index per `\$NodeData` row or the flattened per-row node lists of an
explicit-tag `\$ElementNodeData`, `elements` holds the flat internal element
index per `\$ElementData`/`\$ElementNodeData` row (cells numbered 1:N in
`blocks` order), `row_nodes` holds each `\$ElementNodeData` row's node count,
and `values` holds the flattened row values. `implicit_nodes` records Gmsh's
model-data `\$ElementNodeData` dialect, where rows carry `numNodes` values per
node without a node-tag column (the tags are the element's own connectivity);
`nodes` is empty in that dialect and `implicit_nodes` is `false` for every
other section. `write_mixed_msh` re-externalizes the indices into whichever
tag space the output format emits.
"""
struct MshDataSection
    name::String
    strings::Vector{String}
    reals::Vector{Float64}
    header::Vector{Int64}
    elements::Vector{Int32}
    nodes::Vector{Int32}
    row_nodes::Vector{Int32}
    implicit_nodes::Bool
    values::Vector{Float64}
    anchor::Int32
end

const _OWNED_MIXED_MESH = _OwnedMixedMesh()

"""
Mixed-element mesh with owned coordinates, homogeneous MSH blocks, names,
optional MSH4 entity metadata, optional per-cell MSH2 elementary-entity tags,
and optional periodic links. Construction detaches every mutable array supplied
by the caller. When present, `elementary_entities` aligns one vector with every
block and one non-negative tag with every cell.
"""
struct MixedMesh
    coords::Matrix{Float64}
    blocks::Vector{MixedElementBlock}
    physical_names::Dict{Tuple{Int,Int},String}
    entity_data::Union{Nothing,MixedEntityData}
    elementary_entities::Union{Nothing,Vector{Vector{Int32}}}
    periodic_links::Vector{MixedPeriodicLink}
    ancillary_sections::Vector{MshAncillarySection}
    data_sections::Vector{MshDataSection}
    partition_data::Union{Nothing,MixedPartitionData}
    function MixedMesh(::_OwnedMixedMesh,C::Matrix{Float64},
                       B::Vector{MixedElementBlock},
                       names::Dict{Tuple{Int,Int},String},
                       data::Union{Nothing,MixedEntityData},
                       elementary_entities::Union{Nothing,Vector{Vector{Int32}}},
                       periodic_links::Vector{MixedPeriodicLink},
                       ancillary_sections::Vector{MshAncillarySection},
                       data_sections::Vector{MshDataSection},
                       partition_data::Union{Nothing,MixedPartitionData})
        mesh=new(C,B,names,data,elementary_entities,periodic_links,
                 ancillary_sections,data_sections,partition_data)
        _assert_mixed_structure(mesh,"MixedMesh")
        return mesh
    end
    # Storage certified by its producer: no copy and no structural rescan.
    MixedMesh(::_TrustedMixedStorage,C::Matrix{Float64},
              B::Vector{MixedElementBlock},
              names::Dict{Tuple{Int,Int},String},
              data::Union{Nothing,MixedEntityData},
              elementary_entities::Union{Nothing,Vector{Vector{Int32}}},
              periodic_links::Vector{MixedPeriodicLink},
              ancillary_sections::Vector{MshAncillarySection},
              data_sections::Vector{MshDataSection},
              partition_data::Union{Nothing,MixedPartitionData})=
        new(C,B,names,data,elementary_entities,periodic_links,
            ancillary_sections,data_sections,partition_data)
    function MixedMesh(coords::AbstractMatrix{<:Real}, blocks::AbstractVector;
                       physical_names=Dict{Tuple{Int,Int},String}(),entity_data=nothing,
                       elementary_entities=nothing,
                       periodic_links=MixedPeriodicLink[],
                       ancillary_sections=MshAncillarySection[],
                       data_sections=MshDataSection[],partition_data=nothing)
        size(coords,1)==3 || throw(ArgumentError("MixedMesh: coords must be 3×n"))
        _elements_reject_bool_values(coords,"MixedMesh: coordinates")
        size(coords,2) <= typemax(Int32) || throw(ArgumentError(
            "MixedMesh: node count exceeds Int32 indexing"))
        C = try
            Matrix{Float64}(coords)
        catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("MixedMesh: coordinates must be Float64-representable: " *
                                sprint(showerror, err)))
        end
        @inbounds for i in axes(C,2), d in 1:3
            isfinite(C[d,i]) || throw(ArgumentError("MixedMesh: non-finite coordinate"))
        end
        B=MixedElementBlock[]
        for (i,block) in pairs(blocks)
            block isa MixedElementBlock || throw(ArgumentError(
                "MixedMesh: block $i must be an ElementBlock or SpecialElementBlock"))
            push!(B,_copy_mixed_block(block))
        end
        names=_copy_physical_names(physical_names,"MixedMesh")
        data=entity_data===nothing ? nothing :
             entity_data isa MixedEntityData ? _copy_mixed_entity_data(entity_data) :
             throw(ArgumentError("MixedMesh: entity_data must be MixedEntityData or nothing"))
        elementary=elementary_entities===nothing ? nothing :
                   _copy_mixed_elementary_entities(
                       elementary_entities,"MixedMesh: elementary_entities")
        periodic_links isa AbstractVector || throw(ArgumentError(
            "MixedMesh: periodic_links must be a vector"))
        links=MixedPeriodicLink[]
        for (i,link) in pairs(periodic_links)
            link isa MixedPeriodicLink || throw(ArgumentError(
                "MixedMesh: periodic link $i must be a MixedPeriodicLink"))
            push!(links,_copy_mixed_periodic_link(link))
        end
        ancillary_sections isa AbstractVector || throw(ArgumentError(
            "MixedMesh: ancillary_sections must be a vector"))
        ancillary=MshAncillarySection[]
        for (i,section) in pairs(ancillary_sections)
            section isa MshAncillarySection || throw(ArgumentError(
                "MixedMesh: ancillary section $i must be an MshAncillarySection"))
            push!(ancillary,MshAncillarySection(
                section.name,section.binary,copy(section.payload),section.anchor,section.uid_context))
        end
        data_sections isa AbstractVector || throw(ArgumentError(
            "MixedMesh: data_sections must be a vector"))
        sections=MshDataSection[]
        for (i,section) in pairs(data_sections)
            section isa MshDataSection || throw(ArgumentError(
                "MixedMesh: data section $i must be an MshDataSection"))
            push!(sections,MshDataSection(
                section.name,copy(section.strings),copy(section.reals),
                copy(section.header),copy(section.elements),copy(section.nodes),
                copy(section.row_nodes),section.implicit_nodes,
                copy(section.values),section.anchor))
        end
        partition=partition_data===nothing ? nothing :
             partition_data isa MixedPartitionData ?
             _copy_mixed_partition_data(partition_data) :
             throw(ArgumentError(
                 "MixedMesh: partition_data must be MixedPartitionData or nothing"))
        return MixedMesh(_OWNED_MIXED_MESH,C,B,names,data,elementary,links,
                         ancillary,sections,partition)
    end
end

include("ElementsUIDData.jl")
include("ElementsParametrizations.jl")

function _copy_physical_names(names, context::AbstractString)
    names isa AbstractDict || throw(ArgumentError(
        "$context: physical_names must be a dictionary"))
    out=Dict{Tuple{Int,Int},String}()
    for (key,value) in pairs(names)
        key isa Tuple && length(key)==2 || throw(ArgumentError(
            "$context: physical-name keys must be (dimension, tag) tuples"))
        dim,tag=key
        (dim isa Integer && tag isa Integer) || throw(ArgumentError(
            "$context: physical-name keys must contain integers"))
        _elements_reject_bool(dim,"$context: physical-name dimension")
        _elements_reject_bool(tag,"$context: physical-name tag")
        d = try Int(dim) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("$context: physical-name dimension is outside Int bounds"))
        end
        t = try Int(tag) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("$context: physical-name tag is outside Int bounds"))
        end
        0<=d<=3 || throw(ArgumentError(
            "$context: physical-name dimension $d is outside 0:3"))
        1<=t<=typemax(Int32) || throw(ArgumentError(
            "$context: physical-name tag $t must be positive and fit Int32"))
        value isa AbstractString || throw(ArgumentError(
            "$context: physical name for ($d,$t) must be a string"))
        s=String(value)
        isvalid(s) || throw(ArgumentError(
            "$context: physical name for ($d,$t) is not valid UTF-8"))
        occursin('\0',s) && throw(ArgumentError(
            "$context: physical name for ($d,$t) contains a NUL byte"))
        haskey(out,(d,t)) && throw(ArgumentError(
            "$context: duplicate physical name for ($d,$t)"))
        out[(d,t)]=s
    end
    return out
end

# Node accessor parity with the simplex `Mesh` container — mixed-element
# consumers share node-level algorithms (periodic snaps, coordinate audits).
@inline nnodes(m::MixedMesh) = size(m.coords, 2)

function _copy_mixed_entity_data(data::MixedEntityData)
    return MixedEntityData(data.entities;
        node_entities=data.node_entities,
        node_parametric=data.node_parametric,
        external_node_tags=data.external_node_tags,
        block_entities=data.block_entities,
        external_element_tags=data.external_element_tags,_native_mesh_tags=data.native_mesh_tags)
end

# A detached copy of a record that exists, and so passed its constructor.
_detached_mixed_entity(entity::MixedEntity)=MixedEntity(_TRUSTED_MIXED_STORAGE,
    entity.dim,entity.tag,entity.bbox,copy(entity.signed_physical_tags),copy(entity.boundaries),
    copy(entity.embedded_curves),copy(entity.partitions),entity.parent)

# A column of node parameters that shares nothing with `values`. Parameters
# are values, so this is a copy of the column.
_detached_mixed_parameters(values::NodeParameterColumn)=copy(values)
_detached_mixed_parameters(values)=convert(NodeParameterColumn,collect(values))

# The mesh that
#     MixedMesh(coords,blocks;physical_names,elementary_entities,
#         entity_data=MixedEntityData(entities;...,_native_mesh_tags))
# builds, for parts cut from a mesh that passed those constructors already.
# The public route copies every part three times and checks it twice; a pass
# that cuts one such mesh per entity spends most of its time there. Here the
# arrays are handed over as they are, each record is copied once, and the
# structure is checked once, by the same `_assert_mixed_structure`.
# `entities` and `physical_names` are still the source's own tables.
function _detached_mixed_mesh(coords::Matrix{Float64},blocks::Vector{MixedElementBlock},
        physical_names,entities,node_entities::Vector{Tuple{Int,Int32}},
        node_parametric::NodeParameterColumn,
        external_node_tags::Vector{UInt64},block_entities::Vector{Vector{Int32}},
        external_element_tags::Vector{Vector{UInt64}},
        elementary_entities::Vector{Vector{Int32}},native_mesh_tags::Bool)
    # Two insertion passes, like the two copies the public route makes, so
    # the table keeps the iteration order it would have had.
    inserted=Dict{Tuple{Int,Int},MixedEntity}()
    for (key,entity) in entities
        inserted[(Int(key[1]),Int(key[2]))]=entity
    end
    copied=Dict{Tuple{Int,Int},MixedEntity}()
    for (key,entity) in inserted
        copied[key]=_detached_mixed_entity(entity)
    end
    data=MixedEntityData(_OWNED_MIXED_ENTITY_DATA,copied,node_entities,node_parametric,
        external_node_tags,block_entities,external_element_tags,native_mesh_tags)
    return MixedMesh(_OWNED_MIXED_MESH,coords,blocks,
        _copy_physical_names(physical_names,"MixedMesh"),data,elementary_entities,
        MixedPeriodicLink[],MshAncillarySection[],MshDataSection[],nothing)
end

# `mesh` with other node and element labels: every other array and record is
# the source's own, shared rather than copied. For a caller that changes only
# the labels of a mesh it does not own (a relabelled constructor receipt);
# copying the rest cost a parameter vector per node.
function _relabeled_mixed_mesh(mesh::MixedMesh,external_node_tags::Vector{UInt64},
        external_element_tags::Vector{Vector{UInt64}})
    data=mesh.entity_data::MixedEntityData
    relabeled=MixedEntityData(_OWNED_MIXED_ENTITY_DATA,data.entities,data.node_entities,
        data.node_parametric,external_node_tags,data.block_entities,external_element_tags,
        data.native_mesh_tags)
    return MixedMesh(_OWNED_MIXED_MESH,mesh.coords,mesh.blocks,mesh.physical_names,relabeled,
        mesh.elementary_entities,mesh.periodic_links,mesh.ancillary_sections,mesh.data_sections,
        mesh.partition_data)
end

function _copy_mixed_elementary_entities(values,context::AbstractString)
    values isa AbstractVector || throw(ArgumentError(
        "$context must be a vector of per-block vectors"))
    out=Vector{Vector{Int32}}()
    for (block_index,entities) in pairs(values)
        tags=_mixed_int32_vector(
            entities,"$context block $block_index entity tag")
        any(<(0),tags) && throw(ArgumentError(
            "$context block $block_index entity tags must be non-negative"))
        push!(out,tags)
    end
    return out
end

function _assert_mixed_elementary_entities(m::MixedMesh,context::AbstractString)
    elementary=m.elementary_entities
    elementary===nothing && return nothing
    length(elementary)==length(m.blocks) || throw(ArgumentError(
        "$context: elementary-entity block count mismatch"))
    data=m.entity_data
    for (block_index,block) in pairs(m.blocks)
        entities=elementary[block_index]
        length(entities)==_block_ncells(block) || throw(ArgumentError(
            "$context: elementary-entity length mismatch in block $block_index"))
        all(>=(0),entities) || throw(ArgumentError(
            "$context: block $block_index has a negative elementary-entity tag"))
        if data!==nothing
            entities==data.block_entities[block_index] || throw(ArgumentError(
                "$context: MSH2 and MSH4 cell entity tags differ in block $block_index"))
        end
    end
    return nothing
end

function _assert_mixed_entity_data(m::MixedMesh,context::AbstractString)
    data=m.entity_data
    data===nothing && return nothing
    for (key,entity) in data.entities
        key==(entity.dim,Int(entity.tag)) || throw(ArgumentError(
            "$context: entity key $key does not match its record"))
        0<=entity.dim<=3 || throw(ArgumentError(
            "$context: entity $key has an invalid dimension"))
        entity.tag>=0 || throw(ArgumentError(
            "$context: entity $key has a non-positive tag"))
        all(isfinite,entity.bbox) || throw(ArgumentError(
            "$context: entity $key has non-finite bounds"))
        all(entity.bbox[i]<=entity.bbox[i+3] for i in 1:3) || throw(ArgumentError(
            "$context: entity $key has reversed bounds"))
        if entity.dim==0
            isempty(entity.boundaries) || throw(ArgumentError(
                "$context: point entity $key has boundaries"))
            all(isequal(entity.bbox[i],entity.bbox[i+3]) for i in 1:3) || throw(ArgumentError(
                "$context: point entity $key has non-degenerate bounds"))
        end
        entity.dim==2 || isempty(entity.embedded_curves) || throw(ArgumentError(
            "$context: non-surface entity $key has embedded curves"))
        for physical in entity.physical_tags
            physical>0 || throw(ArgumentError(
                "$context: entity $key has a non-positive physical tag"))
        end
        for boundary in entity.boundaries
            (boundary!=0 || (entity.dim==1 && haskey(data.entities,(0,0)))) ||
                throw(ArgumentError("$context: entity $key has an undeclared zero boundary tag"))
            boundary!=typemin(Int32) || throw(ArgumentError(
                "$context: entity $key has a boundary magnitude outside Int32"))
            boundary_key=(entity.dim-1,abs(Int(boundary)))
            haskey(data.entities,boundary_key) || throw(ArgumentError(
                "$context: entity $key references missing boundary entity $boundary_key"))
        end
        issorted(entity.embedded_curves) || throw(ArgumentError(
            "$context: entity $key has unsorted embedded curve tags"))
        seen_embedded=Set{Int32}()
        boundary_curves=entity.dim==2 ? Set(abs.(entity.boundaries)) : Set{Int32}()
        for curve in entity.embedded_curves
            curve>0 || throw(ArgumentError(
                "$context: entity $key has a non-positive embedded curve tag"))
            curve in seen_embedded && throw(ArgumentError(
                "$context: entity $key repeats embedded Curve[$curve]"))
            curve in boundary_curves && throw(ArgumentError(
                "$context: entity $key uses Curve[$curve] as both boundary and embedding"))
            haskey(data.entities,(1,Int(curve))) || throw(ArgumentError(
                "$context: entity $key references missing embedded Curve[$curve]"))
            push!(seen_embedded,curve)
        end
    end
    nn=size(m.coords,2)
    length(data.node_entities)==nn || throw(ArgumentError(
        "$context: node entity-classification length mismatch"))
    length(data.node_parametric)==nn || throw(ArgumentError(
        "$context: node parametric-data length mismatch"))
    length(data.external_node_tags)==nn || throw(ArgumentError(
        "$context: external node-tag length mismatch"))
    seen_nodes=_SeenTags((data.external_node_tags,))
    classified_entities=Set{Tuple{Int,Int}}()
    # Nodes arrive entity by entity, so a classification is validated and
    # recorded once per run of equal keys.
    previous_node_entity=(-1,Int32(-1))
    for i in 1:nn
        dim,tag=data.node_entities[i]
        if (dim,tag)!=previous_node_entity
            0<=dim<=3 || throw(ArgumentError(
                "$context: node $i has invalid entity dimension $dim"))
            (tag>0 || (tag==0 && haskey(data.entities,(dim,0)))) || throw(ArgumentError(
                "$context: node $i has a non-positive entity tag"))
            push!(classified_entities,(dim,Int(tag)))
            previous_node_entity=(dim,tag)
        end
        parameters=data.node_parametric[i]
        if parameters!==nothing
            length(parameters)==dim || throw(ArgumentError(
                "$context: node $i has $(length(parameters)) parametric coordinates; expected $dim"))
            all(isfinite,parameters) || throw(ArgumentError(
                "$context: node $i has non-finite parametric coordinates"))
        end
        external=data.external_node_tags[i]
        (external>0 || data.native_mesh_tags) || throw(ArgumentError(
            "$context: node $i has a non-positive external tag"))
        _seen_tag!(seen_nodes,external) && throw(ArgumentError(
            "$context: duplicate external node tag $external"))
    end
    length(data.block_entities)==length(m.blocks) || throw(ArgumentError(
        "$context: block entity-classification length mismatch"))
    length(data.external_element_tags)==length(m.blocks) || throw(ArgumentError(
        "$context: external element-tag block count mismatch"))
    seen_elements=_SeenTags(data.external_element_tags)
    for (bi,block) in pairs(m.blocks)
        entities=data.block_entities[bi]
        external_tags=data.external_element_tags[bi]
        ncells=_block_ncells(block)
        length(entities)==ncells || throw(ArgumentError(
            "$context: block $bi entity-classification length mismatch"))
        length(external_tags)==ncells || throw(ArgumentError(
            "$context: block $bi external element-tag length mismatch"))
        dim=_block_dim(block)
        # Cells arrive entity by entity: the entity record is resolved once
        # per run of equal tags rather than once per cell.
        resolved=false;resolved_tag=Int32(0);projected=Int32(0)
        for j in 1:ncells
            entity_tag=entities[j]
            if !resolved || entity_tag!=resolved_tag
                (entity_tag>0 || (entity_tag==0 && haskey(data.entities,(dim,0)))) ||
                    throw(ArgumentError(
                        "$context: block $bi cell $j has a non-positive entity tag"))
                key=(dim,Int(entity_tag))
                entity=get(data.entities,key,nothing)
                if entity===nothing && m.partition_data!==nothing
                    entity=get(m.partition_data.entities,key,nothing)
                end
                entity===nothing && !(key in classified_entities) && throw(ArgumentError(
                    "$context: block $bi cell $j references an entity not declared or created by nodes: $key"))
                projected=entity===nothing || isempty(entity.physical_tags) ? Int32(0) :
                          first(entity.physical_tags)
                resolved=true;resolved_tag=entity_tag
            end
            block.tags[j]==projected || throw(ArgumentError(
                "$context: block $bi cell $j legacy physical tag $(block.tags[j]) " *
                "does not match entity $((dim,Int(entity_tag))) projection $projected"))
            external=external_tags[j]
            (external>0 || data.native_mesh_tags) || throw(ArgumentError(
                "$context: block $bi cell $j has a non-positive external element tag"))
            _seen_tag!(seen_elements,external) && throw(ArgumentError(
                "$context: duplicate external element tag $external"))
        end
    end
    return nothing
end

"""Append a nonempty, in-range element block to `m` and return `m`."""
function add_block!(m::MixedMesh, block::AbstractElementBlock)
    block isa MixedElementBlock || throw(ArgumentError(
        "add_block!: unsupported element block type"))
    m.entity_data===nothing || throw(ArgumentError(
        "add_block!: cannot append without synchronized MSH4 entity metadata"))
    m.elementary_entities===nothing || throw(ArgumentError(
        "add_block!: cannot append without synchronized MSH2 elementary-entity metadata"))
    owned=_copy_mixed_block(block)
    push!(m.blocks,owned)
    try
        _assert_mixed_structure(m,"add_block!")
    catch
        pop!(m.blocks)
        rethrow()
    end
    return m
end

"""Convert a simplex [`Mesh`](@ref) to linear Gmsh element blocks."""
function simplex_to_mixed(m::Mesh; physical_names=Dict{Tuple{Int,Int},String}())
    blocks=ElementBlock[]
    nsegs(m)>0 && push!(blocks,ElementBlock(1,m.segs,m.seg_tag))
    ntris(m)>0 && push!(blocks,ElementBlock(2,m.tris,m.tri_tag))
    ntets(m)>0 && push!(blocks,ElementBlock(4,m.tets,m.tet_tag))
    return MixedMesh(m.coords,blocks; physical_names=physical_names)
end

"""
    mixed_to_simplex(m) -> Mesh

Fold point/linear-line/linear-triangle/linear-tetrahedron blocks into a simplex
[`Mesh`](@ref). Any nonempty higher-order or non-simplex block is an explicit
blocker. Persistent elementary-entity and periodic metadata are also blocked
because the compact simplex container has no fields that can retain them.
"""
function mixed_to_simplex(m::MixedMesh)
    _assert_mixed_structure(m,"mixed_to_simplex")
    m.elementary_entities===nothing || throw(ArgumentError(
        "mixed_to_simplex: cannot preserve MSH2 elementary-entity metadata in Mesh"))
    isempty(m.periodic_links) || throw(ArgumentError(
        "mixed_to_simplex: cannot preserve periodic entity metadata in Mesh"))
    m.partition_data===nothing || throw(ArgumentError(
        "mixed_to_simplex: cannot preserve partition metadata in Mesh"))
    ns=0; nf=0; nt=0
    for b in m.blocks
        isempty(b.tags) && continue
        b isa SpecialElementBlock && throw(ArgumentError(
            "mixed_to_simplex: cannot fold special type $(b.msh) into Mesh"))
        spec=msh_spec(b.msh)
        if spec.family===:lin && spec.order==1
            ns=Base.checked_add(ns,_block_ncells(b))
        elseif spec.family===:tri && spec.order==1
            nf=Base.checked_add(nf,_block_ncells(b))
        elseif spec.family===:tet && spec.order==1
            nt=Base.checked_add(nt,_block_ncells(b))
        elseif spec.family===:pnt
            continue
        else
            throw(ArgumentError(
                "mixed_to_simplex: cannot fold type $(b.msh) ($(spec.family) P$(spec.order)) into Mesh"))
        end
    end
    segs=Matrix{Int32}(undef,2,ns); st=Vector{Int32}(undef,ns)
    tris=Matrix{Int32}(undef,3,nf); tt=Vector{Int32}(undef,nf)
    tets=Matrix{Int32}(undef,4,nt); qt=Vector{Int32}(undef,nt)
    js=0; jf=0; jt=0
    @inbounds for b in m.blocks
        b isa SpecialElementBlock && continue
        spec=msh_spec(b.msh); n=_block_ncells(b); n==0 && continue
        if spec.family===:lin && spec.order==1
            copyto!(segs,2js+1,b.nodes,1,2n); copyto!(st,js+1,b.tags,1,n); js+=n
        elseif spec.family===:tri && spec.order==1
            copyto!(tris,3jf+1,b.nodes,1,3n); copyto!(tt,jf+1,b.tags,1,n); jf+=n
        elseif spec.family===:tet && spec.order==1
            copyto!(tets,4jt+1,b.nodes,1,4n); copyto!(qt,jt+1,b.tags,1,n); jt+=n
        end
    end
    return Mesh(m.coords; segs=segs, tris=tris, tets=tets, seg_tag=st, tri_tag=tt, tet_tag=qt)
end

# `Mesh.ScalingFactor` analogue for the direct-write paths (CLI `.geo`
# output and in-file `Save`): upstream passes the factor to every mesh
# writer, which multiplies the serialized vertex coordinates. Returning a
# scaled *copy* keeps the live mesh untouched; factor 1.0 returns the
# input unmodified.
function _scaled_mesh_copy(m::Mesh,sf::Float64)
    sf==1.0 && return m
    return Mesh(m.coords.*sf;segs=m.segs,tris=m.tris,tets=m.tets,
                seg_tag=m.seg_tag,tri_tag=m.tri_tag,tet_tag=m.tet_tag)
end
function _scaled_mesh_copy(m::MixedMesh,sf::Float64)
    sf==1.0 && return m
    return MixedMesh(m.coords.*sf,m.blocks;
        physical_names=m.physical_names,entity_data=m.entity_data,
        elementary_entities=m.elementary_entities,
        periodic_links=m.periodic_links,
        ancillary_sections=m.ancillary_sections,
        data_sections=m.data_sections,partition_data=m.partition_data)
end
_scaled_mesh_copy(m,sf)=throw(ArgumentError(
    "_scaled_mesh_copy: unsupported mesh type $(typeof(m))"))

@noinline function _barycentric_mean_exact(values)
    R=Rational{BigInt}
    return Float64(sum(R,values)/length(values))
end

@inline function _barycentric_mean(total::Float64,values)
    isfinite(total) && return total/length(values)
    return _barycentric_mean_exact(values)
end

"""
    barycentric_refine(m::MixedMesh) -> MixedMesh

Gmsh 4.15.2 `-barycentric_refine` semantics: entities at the model dimension
subdivide their linear simplex cells around the element barycenter `c` — a
triangle (v1,v2,v3) emits the centroid-connected children
(v1,v2,c),(v2,v3,c),(v3,v1,c); a tetrahedron (v1,v2,v3,v4) emits
(v1,v2,v3,c),(v2,v3,v4,c),(v3,v4,v1,c),(v4,v1,v2,c). Each parent contributes its own
centroid node (appended in block/cell order) and its physical tag is
inherited by every child; element file tags are renumbered sequentially in
emission order, as upstream writes them. Lower-dimensional entities,
non-simplex cells, and empty blocks pass through unchanged — on a volume
model the boundary triangles are not subdivided, on a curve model nothing
changes, and quads are inert at every dimension, matching the oracle.
"""
function barycentric_refine(m::MixedMesh)
    _assert_mixed_structure(m,"barycentric_refine")
    data=m.entity_data
    model_dim=data===nothing || isempty(data.entities) ?
        maximum((Int(_block_dim(b)) for b in m.blocks);init=0) :
        maximum(key->key[1],keys(data.entities))
    ncoords=size(m.coords,2)
    appends=Vector{NTuple{3,Float64}}()
    append_entities=Tuple{Int,Int32}[]
    append_parametric=NodeParameterColumn()
    next_node_tag=data===nothing || isempty(data.external_node_tags) ?
                  UInt64(ncoords) : maximum(data.external_node_tags)
    append_tags=UInt64[]
    new_blocks=MixedElementBlock[]
    new_element_tags=Vector{UInt64}[]
    new_block_entities=Vector{Int32}[]
    # MSH2 elementary-entity tags align with the cells like the blocks do:
    # every child keeps its parent's tag.
    elementary=m.elementary_entities
    new_elementary=elementary===nothing ? nothing : Vector{Int32}[]
    element_tag=UInt64(0)
    changed=false
    for (bi,block) in pairs(m.blocks)
        ncell=_block_ncells(block)
        ncell==0 && (push!(new_blocks,block);
                     data===nothing ||
                         (push!(new_element_tags,UInt64[]);
                          push!(new_block_entities,Int32[]));
                     new_elementary===nothing || push!(new_elementary,Int32[]);
                     continue)
        if !(block isa ElementBlock) ||
           !((model_dim==2 && block.msh==2) || (model_dim==3 && block.msh==4))
            push!(new_blocks,block)
            new_elementary===nothing || push!(new_elementary,copy(elementary[bi]))
            if data!==nothing
                tags=data.external_element_tags[bi]
                length(tags)==ncell || throw(ArgumentError(
                    "barycentric_refine: block $bi external element tags desynchronized"))
                pass_tags=Vector{UInt64}(undef,ncell)
                for k in 1:ncell
                    pass_tags[k]=(element_tag+=UInt64(1))
                end
                push!(new_element_tags,pass_tags)
                push!(new_block_entities,copy(data.block_entities[bi]))
            end
            continue
        end
        changed=true
        degree=Int(msh_spec(block.msh).nnodes)
        children=block.msh==2 ? 3 : 4
        child_nodes=Matrix{Int32}(undef,degree,ncell*children)
        child_phys=Vector{Int32}(undef,ncell*children)
        child_tags=Vector{UInt64}(undef,ncell*children)
        child_entities=Vector{Int32}(undef,ncell*children)
        column=0
        for j in 1:ncell
            v=block.nodes[:,j]
            center=ntuple(d->begin
                coordinate_three=(m.coords[d,v[1]],m.coords[d,v[2]],m.coords[d,v[3]])
                coordinate_values=degree==4 ?
                    (coordinate_three...,m.coords[d,v[4]]) : coordinate_three
                acc=coordinate_values[1]+coordinate_values[2]+coordinate_values[3]
                degree==4 && (acc+=coordinate_values[4])
                _barycentric_mean(acc,coordinate_values)
            end,3)
            push!(appends,center)
            cindex=Int32(ncoords+length(appends))
            parent_entity=data===nothing ? Int32(0) : data.block_entities[bi][j]
            if data!==nothing
                push!(append_entities,(model_dim,parent_entity))
                # The centroid inherits a parametric record only when every
                # parent vertex is owned by the same entity — a curve-u and a
                # surface-(u,v) are different parameter spaces, and the record
                # length must equal the owning entity's dimension.
                param=nothing
                if all(k->data.node_entities[v[k]]==(model_dim,parent_entity),
                       1:degree)
                    first_three=(data.node_parametric[v[1]],
                                 data.node_parametric[v[2]],
                                 data.node_parametric[v[3]])
                    parents=degree==4 ? (first_three...,data.node_parametric[v[4]]) : first_three
                    if all(p->p!==nothing && length(p)==model_dim,parents)
                        param=map(1:model_dim) do i
                            values=map(p->(p::NodeParameter)[i],parents)
                            _barycentric_mean(sum(values),values)
                        end
                    end
                end
                push!(append_parametric,param)
                push!(append_tags,next_node_tag+=UInt64(1))
            end
            phys=block.tags[j]
            # `BarycentricRefineMesh` (meshRefine.cpp) creates the children
            # (v1,v2,c), (v2,v3,c), (v3,v1,c) and (v1,v2,v3,c), (v2,v3,v4,c),
            # (v3,v4,v1,c), (v4,v1,v2,c) in this order.
            if block.msh==2
                child_nodes[:,column+1]=[v[1],v[2],cindex]
                child_nodes[:,column+2]=[v[2],v[3],cindex]
                child_nodes[:,column+3]=[v[3],v[1],cindex]
            else
                child_nodes[:,column+1]=[v[1],v[2],v[3],cindex]
                child_nodes[:,column+2]=[v[2],v[3],v[4],cindex]
                child_nodes[:,column+3]=[v[3],v[4],v[1],cindex]
                child_nodes[:,column+4]=[v[4],v[1],v[2],cindex]
            end
            for k in 1:children
                child_phys[column+k]=phys
                child_tags[column+k]=(element_tag+=UInt64(1))
                child_entities[column+k]=parent_entity
            end
            column+=children
        end
        push!(new_blocks,ElementBlock(block.msh,child_nodes,child_phys))
        data===nothing || (push!(new_element_tags,child_tags);
                           push!(new_block_entities,child_entities))
        new_elementary===nothing ||
            push!(new_elementary,repeat(elementary[bi];inner=children))
    end
    changed || return m
    coords=hcat(m.coords,reshape(reinterpret(Float64,appends),3,:))
    new_data=data===nothing ? nothing : MixedEntityData(data.entities;
        node_entities=vcat(data.node_entities,append_entities),
        node_parametric=vcat(data.node_parametric,append_parametric),
        external_node_tags=vcat(data.external_node_tags,append_tags),
        block_entities=new_block_entities,
        external_element_tags=new_element_tags,
        _native_mesh_tags=data.native_mesh_tags)
    return MixedMesh(coords,new_blocks;
        physical_names=m.physical_names,entity_data=new_data,
        elementary_entities=new_elementary,
        periodic_links=m.periodic_links,
        ancillary_sections=m.ancillary_sections,
        data_sections=m.data_sections,
        partition_data=m.partition_data)
end

"""
    barycentric_refine(m::Mesh) -> Mesh

Flat-mesh [`barycentric_refine`](@ref): the highest populated cell dimension
plays the model-dimension role — a tetrahedral input subdivides only its
tetrahedra (boundary triangles are inert, as in upstream), a triangulated
input subdivides its triangles, and a segment-only input is a no-op.
Physical tags are inherited by every child and centroid nodes append in
cell order.
"""
function barycentric_refine(m::Mesh)
    appends=Vector{NTuple{3,Float64}}()
    function split_simplex(nodes::AbstractMatrix{Int32},tags::Vector{Int32},
                           degree::Int,children::Int)
        ncell=size(nodes,2)
        out_nodes=Matrix{Int32}(undef,degree,ncell*children)
        out_tags=Vector{Int32}(undef,ncell*children)
        column=0
        for j in 1:ncell
            v=nodes[:,j]
            center=ntuple(d->begin
                coordinate_three=(m.coords[d,v[1]],m.coords[d,v[2]],m.coords[d,v[3]])
                coordinate_values=degree==4 ?
                    (coordinate_three...,m.coords[d,v[4]]) : coordinate_three
                acc=coordinate_values[1]+coordinate_values[2]+coordinate_values[3]
                degree==4 && (acc+=coordinate_values[4])
                _barycentric_mean(acc,coordinate_values)
            end,3)
            push!(appends,center)
            cindex=Int32(size(m.coords,2)+length(appends))
            if degree==3
                out_nodes[:,column+1]=[v[1],v[2],cindex]
                out_nodes[:,column+2]=[v[2],v[3],cindex]
                out_nodes[:,column+3]=[v[3],v[1],cindex]
            else
                out_nodes[:,column+1]=[v[1],v[2],v[3],cindex]
                out_nodes[:,column+2]=[v[2],v[3],v[4],cindex]
                out_nodes[:,column+3]=[v[3],v[4],v[1],cindex]
                out_nodes[:,column+4]=[v[4],v[1],v[2],cindex]
            end
            for k in 1:children; out_tags[column+k]=tags[j]; end
            column+=children
        end
        return out_nodes,out_tags
    end
    if ntets(m)>0
        tets,tet_tag=split_simplex(m.tets,m.tet_tag,4,4)
        coords=hcat(m.coords,reshape(reinterpret(Float64,appends),3,:))
        return Mesh(coords;segs=m.segs,tris=m.tris,tets=tets,
                    seg_tag=m.seg_tag,tri_tag=m.tri_tag,tet_tag=tet_tag)
    elseif ntris(m)>0
        tris,tri_tag=split_simplex(m.tris,m.tri_tag,3,3)
        coords=hcat(m.coords,reshape(reinterpret(Float64,appends),3,:))
        return Mesh(coords;segs=m.segs,tris=tris,tets=m.tets,
                    seg_tag=m.seg_tag,tri_tag=tri_tag,tet_tag=m.tet_tag)
    end
    return m
end

struct _MixedCellRef
    block::Int
    cell::Int
end

@inline _missing_ref(ref::ElementRef)=ref.block==0

function _assert_element_ref(m::MixedMesh,ref::ElementRef,context::AbstractString)
    _missing_ref(ref) && return nothing
    block=Int(ref.block); cell=Int(ref.cell)
    1<=block<=length(m.blocks) || throw(ArgumentError(
        "$context references block $block outside 1:$(length(m.blocks))"))
    1<=cell<=_block_ncells(m.blocks[block]) || throw(ArgumentError(
        "$context references cell $cell outside block $block"))
    return nothing
end

@inline function _special_link(block::SpecialElementBlock,cell::Int,slot::Int)
    record=MSH_SPECIAL_RECORDS[block.msh]
    if record.links===:parent
        return slot==1 ? block.parent_refs[cell] : nothing
    elseif record.links===:domains
        return slot==1 ? block.domain_refs[1,cell] :
               slot==2 ? block.domain_refs[2,cell] : nothing
    end
    return nothing
end

function _assert_acyclic_element_links(m::MixedMesh,context::AbstractString)
    states=[zeros(UInt8,_block_ncells(block)) for block in m.blocks]
    stack_blocks=Int[]; stack_cells=Int[]; stack_slots=Int[]
    for (start_block,block) in pairs(m.blocks), start_cell in 1:_block_ncells(block)
        states[start_block][start_cell]==0 || continue
        push!(stack_blocks,start_block); push!(stack_cells,start_cell); push!(stack_slots,1)
        states[start_block][start_cell]=1
        while !isempty(stack_blocks)
            bi=stack_blocks[end]; cell=stack_cells[end]; slot=stack_slots[end]
            current=m.blocks[bi]
            ref=current isa SpecialElementBlock ? _special_link(current,cell,slot) : nothing
            if ref===nothing
                states[bi][cell]=2
                pop!(stack_blocks); pop!(stack_cells); pop!(stack_slots)
                continue
            end
            stack_slots[end]=slot+1
            _missing_ref(ref) && continue
            target_block=Int(ref.block); target_cell=Int(ref.cell)
            state=states[target_block][target_cell]
            state==1 && throw(ArgumentError(
                "$context: element parent/domain links contain a cycle"))
            state==2 && continue
            states[target_block][target_cell]=1
            push!(stack_blocks,target_block); push!(stack_cells,target_cell)
            push!(stack_slots,1)
        end
    end
    return nothing
end

function _assert_mixed_periodic_links(m::MixedMesh,context::AbstractString)
    isempty(m.periodic_links) && return nothing
    nn=size(m.coords,2)
    known_entities=Set{Tuple{Int,Int}}()
    data=m.entity_data
    if data!==nothing
        union!(known_entities,keys(data.entities))
        for (dim,tag) in data.node_entities
            push!(known_entities,(dim,Int(tag)))
        end
        for (bi,block) in pairs(m.blocks),entity in data.block_entities[bi]
            push!(known_entities,(_block_dim(block),Int(entity)))
        end
    end
    elementary=m.elementary_entities
    if elementary!==nothing
        for (block_index,block) in pairs(m.blocks),entity in elementary[block_index]
            entity==0 || push!(known_entities,(_block_dim(block),Int(entity)))
        end
    end
    seen_slaves=Set{Tuple{Int,Int}}()
    total_pairs=0
    for (index,link) in pairs(m.periodic_links)
        0<=link.dim<=3 || throw(ArgumentError(
            "$context: periodic link $index dimension $(link.dim) is outside 0:3"))
        link.slave_entity>0 || throw(ArgumentError(
            "$context: periodic link $index has a non-positive slave entity"))
        link.master_entity>0 || throw(ArgumentError(
            "$context: periodic link $index has a non-positive master entity"))
        link.slave_entity!=link.master_entity || throw(ArgumentError(
            "$context: periodic link $index has identical slave and master entities"))
        slave_key=(link.dim,Int(link.slave_entity))
        master_key=(link.dim,Int(link.master_entity))
        slave_key in seen_slaves && throw(ArgumentError(
            "$context: duplicate periodic slave entity $slave_key"))
        push!(seen_slaves,slave_key)
        if data!==nothing || elementary!==nothing
            slave_key in known_entities || throw(ArgumentError(
                "$context: periodic link $index references missing slave entity $slave_key"))
            master_key in known_entities || throw(ArgumentError(
                "$context: periodic link $index references missing master entity $master_key"))
        end
        length(link.slave_nodes)==length(link.master_nodes) || throw(ArgumentError(
            "$context: periodic link $index node counts differ"))
        length(Set(link.slave_nodes))==length(link.slave_nodes) || throw(ArgumentError(
            "$context: periodic link $index repeats a slave node"))
        length(Set(link.master_nodes))==length(link.master_nodes) || throw(ArgumentError(
            "$context: periodic link $index repeats a master node"))
        for (side,nodes) in (("slave",link.slave_nodes),("master",link.master_nodes))
            for node in nodes
                1<=node<=nn || throw(ArgumentError(
                    "$context: periodic link $index $side node $node is outside 1:$nn"))
            end
        end
        if link.affine!==nothing
            _periodic_affine_input(
                link.affine,context;
                name="periodic link $index affine transform")
        end
        total_pairs=try Base.checked_add(total_pairs,length(link.slave_nodes)) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("$context: periodic node-pair count overflows Int"))
        end
        total_pairs<=typemax(Int32) || throw(ArgumentError(
            "$context: periodic node-pair count exceeds the Int32 limit"))
    end
    return nothing
end

function _assert_mixed_ancillary(m::MixedMesh,nel::Int,nn::Int,
                                 context::AbstractString)
    for (index,section) in pairs(m.ancillary_sections)
        section isa MshAncillarySection || throw(ArgumentError(
            "$context: ancillary section $index is not an MshAncillarySection"))
        _assert_ancillary_name(section.name,"$context: ancillary section $index")
        section.binary isa Bool || throw(ArgumentError(
            "$context: ancillary section $index binary flag must be Bool"))
        section.payload isa Vector{UInt8} || throw(ArgumentError(
            "$context: ancillary section $index payload must be UInt8 bytes"))
        0<=section.anchor<=5 || throw(ArgumentError(
            "$context: ancillary section $index anchor $(section.anchor) is outside 0:5"))
        section.uid_context===nothing || _msh_uid_decode(section)
    end
    for (index,section) in pairs(m.data_sections)
        section isa MshDataSection || throw(ArgumentError(
            "$context: data section $index is not an MshDataSection"))
        section.name in ("NodeData","ElementData","ElementNodeData") ||
            throw(ArgumentError(
                "$context: data section $index has unsupported name $(section.name)"))
        0<=section.anchor<=5 || throw(ArgumentError(
            "$context: data section $index anchor $(section.anchor) is outside 0:5"))
        for (i,value) in pairs(section.reals)
            isfinite(value) || throw(ArgumentError(
                "$context: data section $index real header $i is non-finite"))
        end
        for (i,value) in pairs(section.values)
            isfinite(value) || throw(ArgumentError(
                "$context: data section $index value $i is non-finite"))
        end
        section.implicit_nodes isa Bool || throw(ArgumentError(
            "$context: data section $index implicit_nodes must be Bool"))
        section.implicit_nodes && section.name!="ElementNodeData" && throw(
            ArgumentError(
                "$context: data section $index sets implicit_nodes on " *
                "$(section.name)"))
        nentries=length(section.name=="NodeData" ? section.nodes :
                        section.elements)
        if section.name=="NodeData"
            isempty(section.elements) && isempty(section.row_nodes) ||
                throw(ArgumentError(
                    "$context: NodeData section $index carries element fields"))
        elseif section.name=="ElementData"
            isempty(section.nodes) && isempty(section.row_nodes) ||
                throw(ArgumentError(
                    "$context: ElementData section $index carries node fields"))
        else
            length(section.elements)==length(section.row_nodes) || throw(
                ArgumentError(
                    "$context: ElementNodeData section $index row count mismatch"))
            all(k->k>=1,section.row_nodes) || throw(ArgumentError(
                "$context: ElementNodeData section $index has a row with no " *
                "nodes"))
            if section.implicit_nodes
                isempty(section.nodes) || throw(ArgumentError(
                    "$context: implicit ElementNodeData section $index carries " *
                    "a node-tag column"))
            else
                sum(section.row_nodes;init=0)==length(section.nodes) || throw(
                    ArgumentError(
                        "$context: ElementNodeData section $index node count mismatch"))
            end
        end
        for (i,line) in pairs(section.strings)
            !occursin('\n',line) && !occursin('\r',line) || throw(ArgumentError(
                "$context: data section $index string $i contains a line break"))
        end
        for tag in section.nodes
            1<=tag<=nn || throw(ArgumentError(
                "$context: data section $index references node $tag outside 1:$nn"))
        end
        for tag in section.elements
            1<=tag<=nel || throw(ArgumentError(
                "$context: data section $index references element $tag outside 1:$nel"))
        end
        length(section.header)>=3 || throw(ArgumentError(
            "$context: data section $index has fewer than 3 header integers"))
        # Gmsh's integer-tag layout is [time step, components, entries,
        # partition...]; components and entries are at fixed positions.
        section.header[3]==nentries || throw(ArgumentError(
            "$context: data section $index entry count does not match its header"))
        ncomp=section.header[2]
        ncomp>=1 || throw(ArgumentError(
            "$context: data section $index has a non-positive component count"))
        denominator=section.name=="ElementNodeData" ?
            sum(section.row_nodes;init=0) : nentries
        (denominator==0 ? isempty(section.values) :
         ncomp<=length(section.values)÷denominator &&
         length(section.values)==denominator*ncomp) || throw(ArgumentError(
            "$context: data section $index value count does not match its " *
            "component count"))
    end
    return nothing
end

function _assert_ancillary_name(name::AbstractString,context::AbstractString)
    isempty(name) && throw(ArgumentError("$context: empty section name"))
    startswith(name,"End") && throw(ArgumentError(
        "$context: reserved section name $name"))
    any(iscntrl,name) && throw(ArgumentError(
        "$context: invalid section name $(repr(name))"))
    return nothing
end

# The sections that the MSH format defines. Any other one is an attribute of
# the model: its name and its lines (GModelIO_MSH4.cpp, GModelIO_MSH2.cpp).
const _MSH_SECTION_NAMES=("MeshFormat","PhysicalNames","Entities","PartitionedEntities",
    "Nodes","ParametricNodes","Elements","Periodic","GhostElements","Parametrizations",
    "InterpolationScheme","NodeData","ElementData","ElementNodeData")

# The lines of a section that is an attribute, or `nothing` for any other one.
# Bytes that are no text stay a section of the mesh.
function _attribute_lines(section::MshAncillarySection)
    (section.name in _MSH_SECTION_NAMES || section.uid_context!==nothing) && return nothing
    text=String(copy(section.payload))
    isvalid(text) && !occursin('\0',text) || return nothing
    lines=split(text,'\n')
    # an ASCII section keeps the end of its last line
    section.binary || (isempty(last(lines)) && pop!(lines))
    section.binary && isempty(text) && pop!(lines)
    return String[chopsuffix(line,"\r") for line in lines]
end

function _attribute_section(name::String,values::Vector{String},context)
    _assert_ancillary_name(name,context)
    name in _MSH_SECTION_NAMES && throw(ArgumentError(
        "$context: attribute $(repr(name)) has the name of a section of the MSH format"))
    any(value->any(startswith("\$End"*name),eachsplit(value,'\n')),values) &&
        throw(ArgumentError("$context: a value of attribute $(repr(name)) ends its section"))
    return MshAncillarySection(name,false,codeunits(join(string.(values,'\n'))),Int32(5))
end

function _assert_mixed_structure(m::MixedMesh, context::AbstractString)
    size(m.coords,1)==3 || throw(ArgumentError("$context: coords must be 3×n"))
    nn=size(m.coords,2)
    nn<=typemax(Int32) || throw(ArgumentError("$context: node count exceeds Int32 indexing"))
    @inbounds for i in axes(m.coords,2),d in 1:3
        isfinite(m.coords[d,i]) || throw(ArgumentError(
            "$context: node $i has a non-finite coordinate"))
    end
    total=0
    for (bi,b) in pairs(m.blocks)
        ncells=_block_ncells(b)
        ncells>0 || throw(ArgumentError("$context: block $bi is empty"))
        length(b.tags)==ncells || throw(ArgumentError(
            "$context: block $bi tag length mismatch"))
        if b isa ElementBlock
            spec=msh_spec(b.msh)
            size(b.nodes,1)==spec.nnodes || throw(ArgumentError(
                "$context: block $bi type $(b.msh) has the wrong node arity"))
        else
            record=get(MSH_SPECIAL_RECORDS,b.msh,nothing)
            record===nothing && throw(ArgumentError(
                "$context: block $bi type $(b.msh) is not a serializable special record"))
            length(b.offsets)==ncells+1 || throw(ArgumentError(
                "$context: block $bi offset length mismatch"))
            b.offsets[1]==1 && b.offsets[end]==length(b.connectivity)+1 ||
                throw(ArgumentError("$context: block $bi has invalid CSR endpoints"))
            length(b.parent_refs)==ncells || throw(ArgumentError(
                "$context: block $bi parent-reference length mismatch"))
            size(b.domain_refs)==(2,ncells) || throw(ArgumentError(
                "$context: block $bi domain-reference shape mismatch"))
            @inbounds for j in 1:ncells
                b.offsets[j]<=b.offsets[j+1] || throw(ArgumentError(
                    "$context: block $bi offsets are not nondecreasing"))
                width=_cell_arity(b,j)
                if record.variable
                    width>0 && width%record.unit==0 || throw(ArgumentError(
                        "$context: block $bi type $(b.msh) cell $j has invalid decomposed connectivity"))
                else
                    width==record.unit || throw(ArgumentError(
                        "$context: block $bi type $(b.msh) cell $j has the wrong node arity"))
                end
                if record.links===:parent
                    _missing_ref(b.domain_refs[1,j]) &&
                        _missing_ref(b.domain_refs[2,j]) || throw(ArgumentError(
                            "$context: block $bi type $(b.msh) cannot carry domain links"))
                elseif record.links===:domains
                    _missing_ref(b.parent_refs[j]) || throw(ArgumentError(
                        "$context: block $bi type $(b.msh) cannot carry a parent link"))
                    _missing_ref(b.domain_refs[1,j]) &&
                        !_missing_ref(b.domain_refs[2,j]) && throw(ArgumentError(
                            "$context: block $bi cell $j has a second domain without a first"))
                else
                    (_missing_ref(b.parent_refs[j]) &&
                     _missing_ref(b.domain_refs[1,j]) &&
                     _missing_ref(b.domain_refs[2,j])) || throw(ArgumentError(
                        "$context: block $bi type $(b.msh) cannot carry links"))
                end
            end
        end
        total=try Base.checked_add(total,ncells) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("$context: element count overflows Int"))
        end
        total<=typemax(Int32) || throw(ArgumentError(
            "$context: element count exceeds the Int32 MSH limit"))
        @inbounds for j in 1:ncells
            b.tags[j]>=0 || throw(ArgumentError(
                "$context: block $bi cell $j has negative physical tag $(b.tags[j])"))
            for i in 1:_cell_arity(b,j)
                n=_cell_node(b,j,i)
                1<=n<=nn || throw(ArgumentError(
                    "$context: block $bi cell $j references node $n outside 1:$nn"))
            end
            if b isa SpecialElementBlock
                _assert_element_ref(m,b.parent_refs[j],
                    "$context: block $bi cell $j parent")
                _assert_element_ref(m,b.domain_refs[1,j],
                    "$context: block $bi cell $j first domain")
                _assert_element_ref(m,b.domain_refs[2,j],
                    "$context: block $bi cell $j second domain")
            end
        end
    end
    _assert_acyclic_element_links(m,context)
    _copy_physical_names(m.physical_names,context)
    _assert_mixed_entity_data(m,context)
    _assert_mixed_elementary_entities(m,context)
    _assert_mixed_periodic_links(m,context)
    _assert_mixed_ancillary(m,total,nn,context)
    _assert_mixed_partition_data(m,total,context)
    return total
end

function _assert_mixed_partition_data(m::MixedMesh,nel::Int,
                                      context::AbstractString)
    data=m.partition_data
    data===nothing && return nothing
    data.num_partitions>=0 || throw(ArgumentError(
        "$context: negative partition count"))
    global_entities=m.entity_data===nothing ?
        Dict{Tuple{Int,Int},MixedEntity}() : m.entity_data.entities
    for (key,entity) in data.entities
        key==(entity.dim,Int(entity.tag)) || throw(ArgumentError(
            "$context: partitioned entity key $key does not match its record"))
        haskey(global_entities,key) && throw(ArgumentError(
            "$context: partitioned entity $key duplicates a global entity"))
        isempty(entity.partitions) && throw(ArgumentError(
            "$context: partitioned entity $key carries no partition memberships"))
        entity.parent[1]<0 && throw(ArgumentError(
            "$context: partitioned entity $key carries no parent link"))
        for partition in entity.partitions
            1<=partition<=data.num_partitions || throw(ArgumentError(
                "$context: partitioned entity $key partition $partition is " *
                "outside 1:$(data.num_partitions)"))
        end
        for boundary in entity.boundaries
            boundary_key=(entity.dim-1,abs(Int(boundary)))
            haskey(data.entities,boundary_key) ||
                haskey(global_entities,boundary_key) || throw(ArgumentError(
                    "$context: partitioned entity $key references missing " *
                    "boundary entity $boundary_key"))
        end
        for curve in entity.embedded_curves
            haskey(data.entities,(1,Int(curve))) ||
                haskey(global_entities,(1,Int(curve))) || throw(ArgumentError(
                    "$context: partitioned entity $key references missing " *
                    "embedded Curve[$curve]"))
        end
        isempty(global_entities) ||
            haskey(global_entities,entity.parent) || throw(ArgumentError(
                "$context: partitioned entity $key references missing parent " *
                "entity $(entity.parent)"))
    end
    for (index,(tag,partition)) in pairs(data.ghost_entities)
        tag>=1 || throw(ArgumentError(
            "$context: ghost entity $index has a non-positive tag"))
        1<=partition<=data.num_partitions || throw(ArgumentError(
            "$context: ghost entity $index partition $partition is outside " *
            "1:$(data.num_partitions)"))
    end
    for (index,record) in pairs(data.ghost_elements)
        1<=record.element<=nel || throw(ArgumentError(
            "$context: ghost element $index references element " *
            "$(record.element) outside 1:$nel"))
        1<=record.partition<=data.num_partitions || throw(ArgumentError(
            "$context: ghost element $index partition $(record.partition) " *
            "is outside 1:$(data.num_partitions)"))
        isempty(record.ghost_partitions) && throw(ArgumentError(
            "$context: ghost element $index lists no owner partitions"))
        for owner in record.ghost_partitions
            1<=owner<=data.num_partitions || throw(ArgumentError(
                "$context: ghost element $index owner partition $owner is " *
                "outside 1:$(data.num_partitions)"))
        end
    end
    return nothing
end

# Curved high-order cells carry no topology defect: their Jacobian validity is
# a whole-domain polynomial question the structural pass cannot answer. The
# interfaces layer owns the determinant-space certificate (it needs the public
# nodal evaluator and the Bézier extrema engine); like the parallel-worker
# source above it registers a callback returning
# `(status=..., detail=...)` per cell for `certify_jacobians`.
const _MIXED_JACOBIAN_CERTIFIER=Ref{Any}(nothing)
_set_mixed_jacobian_certifier!(certifier)=(_MIXED_JACOBIAN_CERTIFIER[]=certifier;nothing)

"""
    validate(m::MixedMesh; reject_duplicate_cells=true,
             reject_duplicate_point_cells=true,
             certify_jacobians=false) -> MeshDiagnostic

Validate finite coordinates and connectivity. The check rejects repeated
indices within each ordinary cell or constituent simplex and, by default,
duplicate cells independent of their local orientation. Operations preserving
distinct Point-cell identities can set `reject_duplicate_point_cells=false`;
duplicate non-Point cells still reject. The interface between the parts of a
partitioned mesh has cells of its own, so a cell of a model Surface or Curve on
the interface is no duplicate of them. Lossless MSH4 metadata
is checked for aligned arrays, valid entity references and topology, legacy-tag
consistency, finite parametrics, globally unique positive external tags,
aligned non-negative MSH2 elementary-entity tags, and structurally valid
periodic entity/node links. With `certify_jacobians=true`, every dim-2 and
dim-3 cell of order two or higher also requires a whole-domain Jacobian
determinant certificate: the registered certificate must prove the
determinant keeps one strictly nonzero sign matching the cell's own primary
orientation. Cells whose family/order has no determinant space report
explicitly rather than passing silently; dim-1 and dim-0 cells keep the
structural checks only.
"""
# One block of fixed-connectivity cells: a repeated node inside a cell and
# (when `seen` is given) a cell repeating an earlier one of the same type, in
# cell order. The keys hold no reference, so no cell allocates.
function _validate_fixed_block!(messages::Vector{String},
        seen::Union{Nothing,Set{Tuple{Int32,NTuple{N,Int32}}}},b::ElementBlock,bi::Int,
        interface::Vector{Int32},::Val{N}) where N
    nodes=b.nodes; scratch=Vector{Int32}(undef,N)
    @inbounds for j in 1:size(nodes,2)
        for i in 1:N
            scratch[i]=nodes[i,j]
        end
        if N<=16
            for i in 2:N
                value=scratch[i]; k=i-1
                while k>=1 && scratch[k]>value
                    scratch[k+1]=scratch[k]; k-=1
                end
                scratch[k+1]=value
            end
        else
            sort!(scratch)
        end
        repeated=false
        for i in 2:N
            if scratch[i]==scratch[i-1]
                repeated=true; break
            end
        end
        repeated && push!(messages,
            "block $bi type $(b.msh) cell $j repeats a node index within a constituent simplex")
        if seen!==nothing
            key=(isempty(interface) ? Int32(0) : interface[j],ntuple(i->scratch[i],Val(N)))
            before=length(seen); push!(seen,key)
            length(seen)==before && push!(messages,
                "duplicate type $(b.msh) cell at block $bi cell $j")
        end
    end
    return nothing
end

# The interface of a partition that each cell of block `bi` belongs to, 0 for a
# cell of a model entity. Empty for a mesh without interfaces.
function _mixed_block_interfaces(m::MixedMesh,bi::Int)
    data=m.entity_data; partition=m.partition_data
    (data===nothing || partition===nothing) && return Int32[]
    dim=_block_dim(m.blocks[bi])
    return map(data.block_entities[bi]) do owner
        entity=get(partition.entities,(dim,Int(owner)),nothing)
        entity!==nothing && entity.parent[1]>dim ? owner : Int32(0)
    end
end

# Whether two cells of `blocks` (fixed blocks of one MSH type, rows already
# checked to lie in 1:nn) hold the same node set. Each cell's sorted rows are
# written once and the cells are bucketed by their least row (a counting
# sort): two equal cells share that row, so only cells within one bucket are
# compared, and a bucket is sorted only when it is large.
function _fixed_blocks_repeat_a_cell(blocks::Vector{ElementBlock},nn::Int)
    isempty(blocks) && return false
    width=size(first(blocks).nodes,1)
    return _fixed_blocks_repeat_a_cell(blocks,nn,Val(width))
end

function _fixed_blocks_repeat_a_cell(blocks::Vector{ElementBlock},nn::Int,::Val{N}) where N
    total=0
    for b in blocks
        total+=size(b.nodes,2)
    end
    total<=1 && return false
    sorted=Matrix{Int32}(undef,N,total)
    starts=zeros(Int,nn+2)
    column=0
    @inbounds for b in blocks
        nodes=b.nodes
        for j in axes(nodes,2)
            column+=1
            for i in 1:N
                value=nodes[i,j]; k=i-1
                while k>=1 && sorted[k,column]>value
                    sorted[k+1,column]=sorted[k,column]; k-=1
                end
                sorted[k+1,column]=value
            end
            starts[sorted[1,column]+2]+=1
        end
    end
    @inbounds for v in 2:nn+2
        starts[v]+=starts[v-1]
    end
    order=Vector{Int32}(undef,total)
    @inbounds for c in 1:total
        v=sorted[1,c]+1
        starts[v]+=1
        order[starts[v]]=Int32(c)
    end
    # The cells whose least row is r now occupy order[starts[r]+1:starts[r+1]].
    lower=0
    @inbounds for v in 2:nn+1
        upper=starts[v]
        if upper-lower>=2
            bucket=view(order,lower+1:upper)
            if length(bucket)>16
                sort!(bucket;lt=(a,b)->_fixed_column_lt(sorted,a,b,Val(N)))
                for k in 2:length(bucket)
                    _fixed_column_eq(sorted,bucket[k-1],bucket[k],Val(N)) && return true
                end
            else
                for a in 1:length(bucket)-1,b in a+1:length(bucket)
                    _fixed_column_eq(sorted,bucket[a],bucket[b],Val(N)) && return true
                end
            end
        end
        lower=upper
    end
    return false
end

@inline function _fixed_column_eq(sorted::Matrix{Int32},a::Integer,b::Integer,::Val{N}) where N
    @inbounds for i in 1:N
        sorted[i,a]==sorted[i,b] || return false
    end
    return true
end

@inline function _fixed_column_lt(sorted::Matrix{Int32},a::Integer,b::Integer,::Val{N}) where N
    @inbounds for i in 1:N
        x=sorted[i,a];y=sorted[i,b]
        x==y || return x<y
    end
    return false
end

function validate(m::MixedMesh; reject_duplicate_cells=true,
                  reject_duplicate_point_cells=true,
                  certify_jacobians=false)
    reject_duplicate_cells isa Bool || throw(ArgumentError(
        "validate(MixedMesh): reject_duplicate_cells must be Bool"))
    reject_duplicate_point_cells isa Bool || throw(ArgumentError(
        "validate(MixedMesh): reject_duplicate_point_cells must be Bool"))
    certify_jacobians isa Bool || throw(ArgumentError(
        "validate(MixedMesh): certify_jacobians must be Bool"))
    certifier=nothing
    if certify_jacobians
        certifier=_MIXED_JACOBIAN_CERTIFIER[]
        certifier===nothing && throw(ArgumentError(
            "validate(MixedMesh): certify_jacobians requires the interfaces " *
            "Jacobian certificate, which is unavailable"))
    end
    messages=String[]
    try
        _assert_mixed_structure(m,"validate(MixedMesh)")
    catch err
        err isa InterruptException && rethrow()
        push!(messages,sprint(showerror,err))
        return MeshDiagnostic(false,messages)
    end
    seen=reject_duplicate_cells ? Set{Any}() : nothing
    if reject_duplicate_cells
        cell_capacity=0
        for block in m.blocks
            block isa ElementBlock && continue
            !reject_duplicate_point_cells && block.msh==15 && continue
            cell_capacity=Base.checked_add(cell_capacity,_block_ncells(block))
        end
        sizehint!(seen,cell_capacity)
    end
    fixed_seen=Dict{Int,Any}()
    fixed_count=Dict{Int,Int}()
    for b in m.blocks
        b isa ElementBlock && (fixed_count[b.msh]=get(fixed_count,b.msh,0)+size(b.nodes,2))
    end
    # Duplicate fixed cells are found by bucketing each cell under its least
    # node, with no hashing; only a type that does repeat a cell is rescanned
    # with the table below, so its messages keep their cell order.
    repeating=Set{Int}()
    if reject_duplicate_cells
        for msh in keys(fixed_count)
            !reject_duplicate_point_cells && msh==15 && continue
            same=ElementBlock[]
            for b in m.blocks
                b isa ElementBlock && b.msh==msh && push!(same,b)
            end
            _fixed_blocks_repeat_a_cell(same,size(m.coords,2)) && push!(repeating,msh)
        end
    end
    for (bi,b) in pairs(m.blocks)
        if b isa ElementBlock
            width=size(b.nodes,1)
            check=reject_duplicate_cells && (reject_duplicate_point_cells || b.msh!=15) &&
                b.msh in repeating
            seen_fixed=nothing
            if check
                seen_fixed=get!(fixed_seen,b.msh) do
                    set=Set{Tuple{Int32,NTuple{width,Int32}}}()
                    sizehint!(set,fixed_count[b.msh])
                    set
                end
            end
            _validate_fixed_block!(messages,seen_fixed,b,bi,
                check ? _mixed_block_interfaces(m,bi) : Int32[],Val(width))
            continue
        end
        interface=reject_duplicate_cells ? _mixed_block_interfaces(m,bi) : Int32[]
        @inbounds for j in 1:_block_ncells(b)
            k=_cell_arity(b,j)
            duplicate_part=false
            if b isa SpecialElementBlock && MSH_SPECIAL_RECORDS[b.msh].variable
                unit=MSH_SPECIAL_RECORDS[b.msh].unit
                parts=Any[]; sizehint!(parts,k÷unit); repeated=false
                for first_slot in 1:unit:k
                    scratch=Vector{Int32}(undef,unit)
                    for i in 1:unit
                        scratch[i]=_cell_node(b,j,first_slot+i-1)
                    end
                    sort!(scratch)
                    for i in 2:unit
                        scratch[i]==scratch[i-1] && (repeated=true)
                    end
                    push!(parts,Tuple(scratch))
                end
                sort!(parts)
                for i in 2:length(parts)
                    if parts[i]==parts[i-1]
                        duplicate_part=true; break
                    end
                end
                key=(b.msh,Tuple(parts))
            else
                scratch=Vector{Int32}(undef,k)
                for i in 1:k
                    scratch[i]=_cell_node(b,j,i)
                end
                sort!(scratch); repeated=false
                for i in 2:k
                    if scratch[i]==scratch[i-1]
                        repeated=true; break
                    end
                end
                key=(b.msh,Tuple(scratch))
            end
            repeated && push!(messages,
                "block $bi type $(b.msh) cell $j repeats a node index within a constituent simplex")
            duplicate_part && push!(messages,
                "block $bi type $(b.msh) cell $j duplicates a constituent simplex")
            if reject_duplicate_cells && (reject_duplicate_point_cells || b.msh!=15)
                isempty(interface) || (key=(interface[j],key))
                if key in seen
                    push!(messages,
                        "duplicate type $(b.msh) cell at block $bi cell $j")
                else
                    push!(seen,key)
                end
            end
        end
    end
    if certifier!==nothing
        unsupported=Set{Int}()
        for (bi,b) in pairs(m.blocks)
            spec=get(_MSH_CATALOG_LOOKUP,b.msh,nothing)
            (spec===nothing || spec.order<2 || spec.dim<2) && continue
            for j in 1:_block_ncells(b)
                k=_cell_arity(b,j)
                nodes=Int32[_cell_node(b,j,i) for i in 1:k]
                verdict=certifier(m.coords,b.msh,nodes)
                if verdict.status===:unsupported
                    b.msh in unsupported ||
                        (push!(unsupported,b.msh);push!(messages,
                        "block $bi type $(b.msh) lacks a Jacobian determinant " *
                        "space for certification"))
                    continue
                end
                verdict.status===:certified || push!(messages,
                    "block $bi type $(b.msh) cell $j $(verdict.detail)")
            end
        end
    end
    return MeshDiagnostic(isempty(messages),messages)
end

@inline function _mixed_cell_lt(m::MixedMesh,a::_MixedCellRef,b::_MixedCellRef)
    ba=m.blocks[a.block]; bb=m.blocks[b.block]
    ba.msh!=bb.msh && return ba.msh<bb.msh
    na=_cell_arity(ba,a.cell); nb=_cell_arity(bb,b.cell)
    na!=nb && return na<nb
    @inbounds for i in 1:na
        va=_cell_node(ba,a.cell,i); vb=_cell_node(bb,b.cell,i)
        va!=vb && return va<vb
    end
    ta=ba.tags[a.cell]; tb=bb.tags[b.cell]
    ta!=tb && return ta<tb
    data=m.entity_data
    elementary=m.elementary_entities
    if elementary!==nothing && data===nothing
        ea=elementary[a.block][a.cell]
        eb=elementary[b.block][b.cell]
        ea!=eb && return ea<eb
    end
    if data!==nothing
        ea=data.block_entities[a.block][a.cell]
        eb=data.block_entities[b.block][b.cell]
        ea!=eb && return ea<eb
        xa=data.external_element_tags[a.block][a.cell]
        xb=data.external_element_tags[b.block][b.cell]
        xa!=xb && return xa<xb
    end
    return false
end

"""
    mixed_crc(m) -> NamedTuple

Return a deterministic SHA-256 regression record. The digest includes every
coordinate bit pattern, Gmsh type/dimension/order, oriented local connectivity,
special parent/domain link, physical tag, and physical name. When present,
lossless MSH4 entity records, MSH2 elementary-entity tags, classification,
parametric coordinates, external tags, surface-embedded curve relations, and
periodic entity/node relations are also included. An `elementary_entities` copy
equal to MSH4 cell classification is redundant and does not change the digest.
Cell and block iteration order do not affect the digest; reversing a cell does.
Empty meshes have a finite zero bounding box.
"""
function mixed_crc(m::MixedMesh)
    ncells=_assert_mixed_structure(m,"mixed_crc")
    nn=size(m.coords,2)
    if nn==0
        lo=(0.0,0.0,0.0); hi=lo
    else
        l1=l2=l3=Inf; h1=h2=h3=-Inf
        @inbounds for i in axes(m.coords,2)
            x=m.coords[1,i]; y=m.coords[2,i]; z=m.coords[3,i]
            l1=min(l1,x); l2=min(l2,y); l3=min(l3,z)
            h1=max(h1,x); h2=max(h2,y); h3=max(h3,z)
        end
        lo=(l1,l2,l3); hi=(h1,h2,h3)
    end
    refs=Vector{_MixedCellRef}(undef,ncells); q=0
    @inbounds for (bi,b) in pairs(m.blocks),j in 1:_block_ncells(b)
        q+=1; refs[q]=_MixedCellRef(bi,j)
    end
    sort!(refs;lt=(a,b)->_mixed_cell_lt(m,a,b),alg=MergeSort)
    canonical=Dict{Tuple{Int,Int},Int}()
    sizehint!(canonical,ncells)
    @inbounds for (rank,ref) in pairs(refs)
        canonical[(ref.block,ref.cell)]=rank
    end
    ctx=SHA.SHA2_256_CTX()
    data=m.entity_data
    elementary=m.elementary_entities
    has_elementary=elementary!==nothing && data===nothing
    has_special=any(block->block isa SpecialElementBlock,m.blocks)
    has_periodic=!isempty(m.periodic_links)
    has_embedded=data!==nothing &&
        any(entity->!isempty(entity.embedded_curves),values(data.entities))
    partition=m.partition_data
    crc_version=1+(data===nothing ? 0 : 1)+(has_special ? 2 : 0)+
                  (has_periodic ? 4 : 0)+(has_elementary ? 8 : 0)+
                  (has_embedded ? 16 : 0)+(partition===nothing ? 0 : 32)
    prefix="Tessella.MixedMesh.CRC.v$crc_version\0"
    SHA.update!(ctx,codeunits(prefix))
    buf8=Vector{UInt8}(undef,8); buf4=Vector{UInt8}(undef,4)
    _sha_u64!(ctx,buf8,UInt64(nn))
    @inbounds for i in axes(m.coords,2),d in 1:3
        _sha_u64!(ctx,buf8,reinterpret(UInt64,m.coords[d,i]))
    end
    names=sort!(collect(m.physical_names);by=first)
    _sha_u64!(ctx,buf8,UInt64(length(names)))
    for ((dim,tag),name) in names
        _sha_i32!(ctx,buf4,Int32(dim)); _sha_i32!(ctx,buf4,Int32(tag))
        bytes=codeunits(name); _sha_u64!(ctx,buf8,UInt64(length(bytes)))
        SHA.update!(ctx,bytes)
    end
    if data!==nothing
        entities=sort!(collect(values(data.entities));by=e->(e.dim,e.tag))
        _sha_u64!(ctx,buf8,UInt64(length(entities)))
        for entity in entities
            _sha_i32!(ctx,buf4,Int32(entity.dim))
            _sha_i32!(ctx,buf4,entity.tag)
            for value in entity.bbox
                _sha_u64!(ctx,buf8,reinterpret(UInt64,value))
            end
            _sha_u64!(ctx,buf8,UInt64(length(entity.physical_tags)))
            for physical in entity.physical_tags
                _sha_i32!(ctx,buf4,physical)
            end
            _sha_u64!(ctx,buf8,UInt64(length(entity.boundaries)))
            for boundary in entity.boundaries
                _sha_i32!(ctx,buf4,boundary)
            end
            if has_embedded
                _sha_u64!(ctx,buf8,UInt64(length(entity.embedded_curves)))
                for curve in entity.embedded_curves
                    _sha_i32!(ctx,buf4,curve)
                end
            end
        end
        @inbounds for i in 1:nn
            dim,entity=data.node_entities[i]
            _sha_u64!(ctx,buf8,UInt64(data.external_node_tags[i]))
            _sha_i32!(ctx,buf4,Int32(dim)); _sha_i32!(ctx,buf4,entity)
            parameters=data.node_parametric[i]
            _sha_i32!(ctx,buf4,Int32(parameters===nothing ? 0 : 1))
            if parameters!==nothing
                _sha_u64!(ctx,buf8,UInt64(length(parameters)))
                for value in parameters
                    _sha_u64!(ctx,buf8,reinterpret(UInt64,value))
                end
            end
        end
    end
    if has_periodic
        links=sort!(collect(m.periodic_links);
                    by=link->(link.dim,link.slave_entity,link.master_entity))
        _sha_u64!(ctx,buf8,UInt64(length(links)))
        for link in links
            _sha_i32!(ctx,buf4,Int32(link.dim))
            _sha_i32!(ctx,buf4,link.slave_entity)
            _sha_i32!(ctx,buf4,link.master_entity)
            _sha_i32!(ctx,buf4,Int32(link.affine===nothing ? 0 : 1))
            if link.affine!==nothing
                for value in link.affine
                    _sha_u64!(ctx,buf8,reinterpret(UInt64,value))
                end
            end
            pairs=sort!(collect(zip(link.slave_nodes,link.master_nodes));
                        by=identity)
            _sha_u64!(ctx,buf8,UInt64(length(pairs)))
            for (slave,master) in pairs
                _sha_i32!(ctx,buf4,slave);_sha_i32!(ctx,buf4,master)
            end
        end
    end
    if partition!==nothing
        starts=_block_cell_starts(m)
        rank_of_flat=Vector{Int}(undef,ncells)
        @inbounds for ref in refs
            rank_of_flat[starts[ref.block]+ref.cell-1]=
                canonical[(ref.block,ref.cell)]
        end
        _sha_i32!(ctx,buf4,partition.num_partitions)
        entities=sort!(collect(values(partition.entities));
                       by=e->(e.dim,e.tag))
        _sha_u64!(ctx,buf8,UInt64(length(entities)))
        for entity in entities
            _sha_i32!(ctx,buf4,Int32(entity.dim))
            _sha_i32!(ctx,buf4,entity.tag)
            _sha_i32!(ctx,buf4,Int32(entity.parent[1]))
            _sha_i32!(ctx,buf4,entity.parent[2])
            _sha_u64!(ctx,buf8,UInt64(length(entity.partitions)))
            for part in entity.partitions
                _sha_i32!(ctx,buf4,part)
            end
            for value in entity.bbox
                _sha_u64!(ctx,buf8,reinterpret(UInt64,value))
            end
            _sha_u64!(ctx,buf8,UInt64(length(entity.physical_tags)))
            for physical in entity.physical_tags
                _sha_i32!(ctx,buf4,physical)
            end
            _sha_u64!(ctx,buf8,UInt64(length(entity.boundaries)))
            for boundary in entity.boundaries
                _sha_i32!(ctx,buf4,boundary)
            end
            _sha_u64!(ctx,buf8,UInt64(length(entity.embedded_curves)))
            for curve in entity.embedded_curves
                _sha_i32!(ctx,buf4,curve)
            end
        end
        ghost_entities=sort!(collect(partition.ghost_entities))
        _sha_u64!(ctx,buf8,UInt64(length(ghost_entities)))
        for (tag,part) in ghost_entities
            _sha_i32!(ctx,buf4,tag); _sha_i32!(ctx,buf4,part)
        end
        ghosts=sort!(copy(partition.ghost_elements);
                     by=g->(rank_of_flat[g.element],g.partition,
                            Tuple(g.ghost_partitions)))
        _sha_u64!(ctx,buf8,UInt64(length(ghosts)))
        for record in ghosts
            _sha_u64!(ctx,buf8,UInt64(rank_of_flat[record.element]))
            _sha_i32!(ctx,buf4,record.partition)
            _sha_u64!(ctx,buf8,UInt64(length(record.ghost_partitions)))
            for owner in record.ghost_partitions
                _sha_i32!(ctx,buf4,owner)
            end
        end
    end
    _sha_u64!(ctx,buf8,UInt64(ncells))
    @inbounds for ref in refs
        b=m.blocks[ref.block]
        _sha_i32!(ctx,buf4,Int32(b.msh)); _sha_i32!(ctx,buf4,Int32(_block_dim(b)))
        _sha_i32!(ctx,buf4,Int32(_block_order(b)))
        _sha_i32!(ctx,buf4,Int32(b isa ElementBlock ?
            msh_spec(b.msh).serendipity : -1))
        _sha_i32!(ctx,buf4,b.tags[ref.cell])
        arity=_cell_arity(b,ref.cell)
        _sha_i32!(ctx,buf4,Int32(arity))
        for i in 1:arity
            _sha_i32!(ctx,buf4,_cell_node(b,ref.cell,i))
        end
        if b isa SpecialElementBlock
            record=MSH_SPECIAL_RECORDS[b.msh]
            _sha_i32!(ctx,buf4,Int32(record.variable ? 1 : 0))
            _sha_i32!(ctx,buf4,Int32(record.unit))
            _sha_i32!(ctx,buf4,Int32(record.links===:parent ? 1 :
                                       record.links===:domains ? 2 : 0))
            parent=b.parent_refs[ref.cell]
            first_domain=b.domain_refs[1,ref.cell]
            second_domain=b.domain_refs[2,ref.cell]
            for link in (parent,first_domain,second_domain)
                rank=_missing_ref(link) ? 0 : canonical[(Int(link.block),Int(link.cell))]
                _sha_u64!(ctx,buf8,UInt64(rank))
            end
        end
        if data!==nothing
            _sha_i32!(ctx,buf4,data.block_entities[ref.block][ref.cell])
            _sha_u64!(ctx,buf8,
                UInt64(data.external_element_tags[ref.block][ref.cell]))
        end
        has_elementary && _sha_i32!(
            ctx,buf4,elementary[ref.block][ref.cell])
    end
    return (n_nodes=nn,n_blocks=length(m.blocks),n_cells=ncells,
            bbox=(lo,hi),sha=bytes2hex(SHA.digest!(ctx)))
end

@inline function _put_i32!(buf,off,v::Int32)
    u=reinterpret(UInt32,v)
    @inbounds buf[off]=u%UInt8
    @inbounds buf[off+1]=(u>>8)%UInt8
    @inbounds buf[off+2]=(u>>16)%UInt8
    @inbounds buf[off+3]=(u>>24)%UInt8
    return nothing
end
@inline function _put_u64!(buf,off,u::UInt64)
    @inbounds for shift in 0:8:56
        buf[off+(shift>>3)]=(u>>shift)%UInt8
    end
    return nothing
end
@inline function _sha_i32!(ctx,buf,v::Int32)
    _put_i32!(buf,1,v); SHA.update!(ctx,buf); return nothing
end
@inline function _sha_u64!(ctx,buf,v::UInt64)
    _put_u64!(buf,1,v); SHA.update!(ctx,buf); return nothing
end

# ── Gmsh local nodes ────────────────────────────────────────────────────────

# Gmsh's local-node order is topological: vertices, oriented edges, oriented
# face interiors, then volume interiors. These integral monomial lattices are a
# direct translation of `numeric/pointsGenerators.cpp`; scaling happens once at
# the end to avoid accumulated floating-point drift.
const _TRI_EDGES = ((0,1), (1,2), (2,0))
const _QUA_EDGES = ((0,1), (1,2), (2,3), (3,0))
const _TET_EDGES = ((0,1), (1,2), (2,0), (3,0), (3,2), (3,1))
const _TET_FACES = ((0,2,1), (0,1,3), (0,3,2), (3,1,2))
const _PRI_EDGES = ((0,1), (0,2), (0,3), (1,2), (1,4), (2,5),
                    (3,4), (3,5), (4,5))
const _PRI_FACES = ((0,2,1,-1), (3,4,5,-1), (0,1,4,3),
                    (0,3,5,2), (1,2,5,4))
const _HEX_EDGES = ((0,1), (0,3), (0,4), (1,2), (1,5), (2,3),
                    (2,6), (3,7), (4,5), (4,7), (5,6), (6,7))
const _HEX_FACES = ((0,3,2,1), (0,1,5,4), (0,4,7,3),
                    (1,2,6,5), (2,3,7,6), (4,5,6,7))
const _PYR_EDGES = ((0,1), (0,3), (0,4), (1,2),
                    (1,4), (2,3), (2,4), (3,4))
const _PYR_FACES = ((0,1,4,-1), (3,0,4,-1), (1,2,4,-1),
                    (2,3,4,-1), (0,3,2,1))

function _append_edges!(points::Vector{NTuple{D,Int}},
                        vertices::Vector{NTuple{D,Int}}, edges, p::Int) where {D}
    p > 1 || return points
    for (a, b) in edges
        v0, v1 = vertices[a + 1], vertices[b + 1]
        step = ntuple(d -> (v1[d] - v0[d]) ÷ p, D)
        for i in 1:p-1
            push!(points, ntuple(d -> v0[d] + i * step[d], D))
        end
    end
    return points
end

function _append_face!(points::Vector{NTuple{D,Int}},
                       vertices::Vector{NTuple{D,Int}},
                       face, local_points, p::Int) where {D}
    i0, i1 = face[1] + 1, face[2] + 1
    # For quadrilateral faces Gmsh uses vertex 3 as the second axis.
    i2 = (length(face) == 4 && face[4] != -1 ? face[4] : face[3]) + 1
    v0, v1, v2 = vertices[i0], vertices[i1], vertices[i2]
    u = ntuple(d -> (v1[d] - v0[d]) ÷ p, D)
    v = ntuple(d -> (v2[d] - v0[d]) ÷ p, D)
    for q in local_points
        push!(points, ntuple(d -> v0[d] + u[d] * q[1] + v[d] * q[2], D))
    end
    return points
end

function _line_monomials(p::Int)
    points = NTuple{1,Int}[(0,)]
    p == 0 && return points
    push!(points, (p,))
    append!(points, ((i,) for i in 1:p-1))
    return points
end

function _tri_monomials(p::Int, serendipity::Bool=false)
    p == 0 && return NTuple{2,Int}[(0,0)]
    vertices = NTuple{2,Int}[(0,0), (p,0), (0,p)]
    points = copy(vertices)
    _append_edges!(points, vertices, _TRI_EDGES, p)
    if !serendipity && p > 2
        append!(points, ((q[1] + 1, q[2] + 1) for q in _tri_monomials(p - 3)))
    end
    return points
end

function _qua_monomials(p::Int, serendipity::Bool=false)
    p == 0 && return NTuple{2,Int}[(0,0)]
    vertices = NTuple{2,Int}[(0,0), (p,0), (p,p), (0,p)]
    points = copy(vertices)
    _append_edges!(points, vertices, _QUA_EDGES, p)
    if !serendipity && p > 1
        append!(points, ((q[1] + 1, q[2] + 1) for q in _qua_monomials(p - 2)))
    end
    return points
end

function _tet_monomials(p::Int, serendipity::Bool=false)
    p == 0 && return NTuple{3,Int}[(0,0,0)]
    vertices = NTuple{3,Int}[(0,0,0), (p,0,0), (0,p,0), (0,0,p)]
    points = copy(vertices)
    _append_edges!(points, vertices, _TET_EDGES, p)
    if !serendipity && p > 2
        face_points = [(q[1] + 1, q[2] + 1) for q in _tri_monomials(p - 3)]
        for face in _TET_FACES
            _append_face!(points, vertices, face, face_points, p)
        end
        if p > 3
            append!(points, ((q[1] + 1, q[2] + 1, q[3] + 1)
                             for q in _tet_monomials(p - 4)))
        end
    end
    return points
end

function _pri_monomials(p::Int, serendipity::Bool=false)
    p == 0 && return NTuple{3,Int}[(0,0,0)]
    vertices = NTuple{3,Int}[(0,0,0), (p,0,0), (0,p,0),
                             (0,0,p), (p,0,p), (0,p,p)]
    points = copy(vertices)
    _append_edges!(points, vertices, _PRI_EDGES, p)
    if !serendipity && p > 1
        quad_points = [(q[1] + 1, q[2] + 1) for q in _qua_monomials(p - 2)]
        tri_points = p > 2 ?
            [(q[1] + 1, q[2] + 1) for q in _tri_monomials(p - 3)] :
            NTuple{2,Int}[]
        for face in _PRI_FACES
            local_points = face[4] == -1 ? tri_points : quad_points
            isempty(local_points) || _append_face!(points, vertices, face, local_points, p)
        end
        if p > 2
            for q in _tri_monomials(p - 3), r in _line_monomials(p - 2)
                push!(points, (q[1] + 1, q[2] + 1, r[1] + 1))
            end
        end
    end
    return points
end

function _hex_monomials(p::Int, serendipity::Bool=false)
    p == 0 && return NTuple{3,Int}[(0,0,0)]
    vertices = NTuple{3,Int}[(0,0,0), (p,0,0), (p,p,0), (0,p,0),
                             (0,0,p), (p,0,p), (p,p,p), (0,p,p)]
    points = copy(vertices)
    _append_edges!(points, vertices, _HEX_EDGES, p)
    if !serendipity && p > 1
        face_points = [(q[1] + 1, q[2] + 1) for q in _qua_monomials(p - 2)]
        for face in _HEX_FACES
            _append_face!(points, vertices, face, face_points, p)
        end
        append!(points, ((q[1] + 1, q[2] + 1, q[3] + 1)
                         for q in _hex_monomials(p - 2)))
    end
    return points
end

function _pyr_monomials(p::Int, serendipity::Bool=false)
    p == 0 && return NTuple{3,Int}[(0,0,0)]
    vertices = NTuple{3,Int}[(0,0,p), (p,0,p), (p,p,p), (0,p,p), (0,0,0)]
    points = copy(vertices)
    _append_edges!(points, vertices, _PYR_EDGES, p)
    if !serendipity && p > 1
        quad_points = [(q[1] + 1, q[2] + 1) for q in _qua_monomials(p - 2)]
        tri_points = p > 2 ?
            [(q[1] + 1, q[2] + 1) for q in _tri_monomials(p - 3)] :
            NTuple{2,Int}[]
        for face in _PYR_FACES
            local_points = face[4] == -1 ? tri_points : quad_points
            isempty(local_points) || _append_face!(points, vertices, face, local_points, p)
        end
        if p > 2
            append!(points, ((q[1] + 1, q[2] + 1, q[3] + 2)
                             for q in _pyr_monomials(p - 3)))
        end
    end
    return points
end

# The lattice, edges and faces of each family of cells. Look a family up here and
# not by a name built from it, which hides the use of a function.
const _CELL_MONOMIALS = (tri=_tri_monomials, qua=_qua_monomials, tet=_tet_monomials,
                         hex=_hex_monomials, pri=_pri_monomials, pyr=_pyr_monomials)
const _CELL_EDGES = map(collect,
    (lin=((0,1),), tri=_TRI_EDGES, qua=_QUA_EDGES, tet=_TET_EDGES,
     hex=_HEX_EDGES, pri=_PRI_EDGES, pyr=_PYR_EDGES))
const _CELL_FACES = map(collect,
    (tri=((0,1,2,-1),), qua=((0,1,2,3),), tet=_TET_FACES,
     hex=_HEX_FACES, pri=_PRI_FACES, pyr=_PYR_FACES))

const _MSH_BY_SHAPE = let by_shape = Dict{Tuple{Symbol,Int,Bool},Int}()
    for (tag, spec) in MSH_CATALOG
        key = (spec.family, spec.order, spec.serendipity)
        haskey(by_shape, key) && throw(ErrorException("duplicate Gmsh element shape $key"))
        by_shape[key] = tag
    end
    by_shape
end

function _msh_shape_order(order::Integer,caller::AbstractString)
    _elements_reject_bool(order,"$caller: order")
    value=try
        Int(order)
    catch err
        err isa InexactError || rethrow()
        throw(ArgumentError("$caller: order is outside Int bounds"))
    end
    typemin(Int32)<=value<=typemax(Int32) || throw(ArgumentError(
        "$caller: order must fit the Gmsh Int32 range"))
    return value
end

function _msh_type_exact(family::Symbol,order::Int,serendipity::Bool,
                         caller::AbstractString)
    tag=get(_MSH_BY_SHAPE,(family,order,serendipity),nothing)
    tag===nothing && throw(ArgumentError(
        "$caller: no Gmsh 4.15.2 element for family $family, order $order, " *
        "serendipity=$serendipity"))
    return tag
end

"""
    msh_type(family, order; serendipity=false) -> Int

Return the Gmsh 4.15.2 numeric type for a catalog family and order. A requested
serendipity type falls back to the complete type when Gmsh defines no distinct
incomplete element at that order. Point and trihedron lookups follow Gmsh and
ignore the order and serendipity selector.
"""
function msh_type(family::Symbol,order::Integer;serendipity=false)
    caller="msh_type"
    serendipity isa Bool || throw(ArgumentError(
        "$caller: serendipity must be Bool"))
    p=_msh_shape_order(order,caller)
    family===:pnt && return 15
    family===:trih && return 140
    tag=get(_MSH_BY_SHAPE,(family,p,serendipity),nothing)
    tag===nothing && serendipity &&
        (tag=get(_MSH_BY_SHAPE,(family,p,false),nothing))
    tag===nothing && throw(ArgumentError(
        "$caller: no Gmsh 4.15.2 element for family $family, order $p, " *
        "serendipity=$serendipity"))
    return tag
end

const _MSH_PROPERTY_NAMES=(
    pnt="Point",lin="Line",tri="Triangle",qua="Quadrilateral",
    tet="Tetrahedron",hex="Hexahedron",pri="Prism",pyr="Pyramid",
    trih="Trihedron")

function _msh_property_name(spec::ElementSpec)
    prefix=getproperty(_MSH_PROPERTY_NAMES,spec.family)
    spec.family in (:pnt,:trih) && return prefix
    ambiguous_incomplete_name=spec.serendipity && any(
        candidate.family===spec.family && !candidate.serendipity &&
        candidate.nnodes==spec.nnodes for candidate in values(MSH_CATALOG))
    return string(prefix,' ',spec.nnodes,ambiguous_incomplete_name ? "I" : "")
end

function _msh_primary_nodes(family::Symbol)
    family===:pnt && return 1
    family===:lin && return 2
    family===:tri && return 3
    family===:qua && return 4
    family===:tet && return 4
    family===:hex && return 8
    family===:pri && return 6
    family===:pyr && return 5
    family===:trih && return 4
    throw(ErrorException("msh_properties: unsupported catalog family $family"))
end

const _MSH_SPECIAL_API_PROPERTIES=Base.ImmutableDict(
    34=>(name="Polygon",dim=2),
    35=>(name="Polyhedron",dim=3),
    69=>(name="Polygon Border",dim=2),
    133=>(name="Point Xfem",dim=0),
    134=>(name="Line Xfem",dim=1),
    135=>(name="Triangle Xfem",dim=2),
    136=>(name="Tetrahedron Xfem",dim=3))

"""
    msh_properties(msh) -> NamedTuple

Return the Gmsh-shaped name, dimension, order, node count, detached local-node
coordinates and primary-node count for a fixed catalog type. Tessella also returns
its verified layouts for high-order prisms and trihedra where Gmsh 4.15.2's
property call fails. Gmsh-compatible zero-node metadata is returned for the special
types whose upstream property call succeeds; other special types fail explicitly.
"""
function msh_properties(msh::Integer)
    tag=_msh_tag(msh,"msh_properties")
    special=get(_MSH_SPECIAL_API_PROPERTIES,tag,nothing)
    special===nothing || return (
        name=special.name,dim=special.dim,order=1,num_nodes=0,
        local_node_coordinates=Float64[],num_primary_nodes=0)
    if haskey(MSH_SPECIAL_TYPES,tag)
        throw(ArgumentError(
            "msh_properties: Gmsh 4.15.2 exposes no nodal properties for " *
            "special element type $tag"))
    end
    spec=msh_spec(tag)
    coordinates=lagrange_nodes(tag)
    coordinate_dimension=max(spec.dim,1)
    return (
        name=_msh_property_name(spec),dim=spec.dim,order=spec.order,
        num_nodes=spec.nnodes,
        local_node_coordinates=vec(copy(
            coordinates[1:coordinate_dimension,:])),
        num_primary_nodes=_msh_primary_nodes(spec.family))
end

function _scaled_nodes(spec::ElementSpec)
    p, family = spec.order, spec.family
    family === :trih && return Float64[-1 1 1 -1; -1 -1 1 1; 0 0 0 0]

    monomials = if family === :pnt
        NTuple{1,Int}[(0,)]
    elseif family === :lin
        _line_monomials(p)
    elseif family === :tri
        _tri_monomials(p, spec.serendipity)
    elseif family === :qua
        _qua_monomials(p, spec.serendipity)
    elseif family === :tet
        _tet_monomials(p, spec.serendipity)
    elseif family === :hex
        _hex_monomials(p, spec.serendipity)
    elseif family === :pri
        _pri_monomials(p, spec.serendipity)
    elseif family === :pyr
        _pyr_monomials(p, spec.serendipity)
    else
        throw(ErrorException("unsupported catalog family $family"))
    end

    length(monomials) == spec.nnodes || throw(ErrorException(
        "local-node generator produced $(length(monomials)) nodes for Gmsh type " *
        "$(spec.msh), expected $(spec.nnodes)"))
    coordinates = zeros(Float64, 3, length(monomials))
    p == 0 && return coordinates
    @inbounds for (column, q) in enumerate(monomials)
        if family === :lin
            coordinates[1,column] = 2q[1] / p - 1
        elseif family === :tri
            coordinates[1,column] = q[1] / p
            coordinates[2,column] = q[2] / p
        elseif family === :qua
            coordinates[1,column] = 2q[1] / p - 1
            coordinates[2,column] = 2q[2] / p - 1
        elseif family === :tet
            coordinates[1,column] = q[1] / p
            coordinates[2,column] = q[2] / p
            coordinates[3,column] = q[3] / p
        elseif family === :hex
            coordinates[1,column] = 2q[1] / p - 1
            coordinates[2,column] = 2q[2] / p - 1
            coordinates[3,column] = 2q[3] / p - 1
        elseif family === :pri
            coordinates[1,column] = q[1] / p
            coordinates[2,column] = q[2] / p
            coordinates[3,column] = 2q[3] / p - 1
        elseif family === :pyr
            coordinates[3,column] = 1 - q[3] / p
            coordinates[1,column] = (2q[1] - q[3]) / p
            coordinates[2,column] = (2q[2] - q[3]) / p
        end
    end
    return coordinates
end

"""Return Gmsh-ordered local coordinates as a `3 × nnodes` matrix."""
lagrange_nodes(msh::Integer) = _scaled_nodes(msh_spec(msh))

"""
    lagrange_nodes(family, order; serendipity=false)

Return local nodes for the unique catalogued Gmsh type with this shape. The
lookup bounds accepted orders to those defined by Gmsh 4.15.2.
"""
function lagrange_nodes(family::Symbol, order::Integer; serendipity=false)
    serendipity isa Bool || throw(ArgumentError(
        "lagrange_nodes: serendipity must be Bool"))
    p=_msh_shape_order(order,"lagrange_nodes")
    p >= 0 || throw(ArgumentError("lagrange_nodes: order must be non-negative"))
    tag=_msh_type_exact(family,p,serendipity,"lagrange_nodes")
    return lagrange_nodes(tag)
end

# The corners that span a reference cell together with the first one, and the
# corners of a cell after `MElement::reverse`. Tetrahedra, prisms and hexahedra
# above order 2 and pyramids above order 1 exchange u and v; the other cells
# exchange the corners of the first table.
const _SPANNING_CORNERS=(lin=(2,),tri=(2,3),qua=(2,4),tet=(2,3,4),pyr=(2,4,5),
                         pri=(2,3,4),hex=(2,4,5))
const _REVERSED_CORNERS=(lin=(2,1),tri=(1,3,2),qua=(1,4,3,2),tet=(2,1,3,4),
                         pyr=(3,2,1,4,5),pri=(2,1,3,5,4,6),hex=(3,2,1,4,7,6,5,8),
                         trih=(1,4,3,2))
const _TRANSPOSED_CORNERS=(tet=(1,3,2,4),pyr=(1,4,3,2,5),pri=(1,3,2,4,6,5),
                           hex=(1,4,3,2,5,8,7,6))

# The nodes of a cell of type `msh` in the order of `MElement::reverse`. All
# nodes follow the reflection of the reference cell that moves its corners, so
# a curved cell keeps its geometry. Each type's list is worked out once and
# shared: callers read it.
const _REVERSE_PERMUTATIONS=Dict{Int,Vector{Int}}()
const _REVERSE_PERMUTATIONS_LOCK=ReentrantLock()
_mixed_reverse_permutation(msh)::Vector{Int}=lock(_REVERSE_PERMUTATIONS_LOCK) do
    get!(()->_reverse_permutation(Int(msh)),_REVERSE_PERMUTATIONS,Int(msh))
end
function _reverse_permutation(msh::Int)::Vector{Int}
    spec=msh_spec(msh);family=spec.family
    spec.nnodes==1 && return [1]
    spec.order==1 && return collect(_REVERSED_CORNERS[family])
    transposed=haskey(_TRANSPOSED_CORNERS,family) && spec.order>(family===:pyr ? 1 : 2)
    corners=transposed ? _TRANSPOSED_CORNERS[family] : _REVERSED_CORNERS[family]
    nodes=lagrange_nodes(msh);ends=lagrange_nodes(msh_type(family,1))
    span=Matrix{Float64}(I,3,3);image=copy(span)
    for (axis,corner) in enumerate(_SPANNING_CORNERS[family])
        span[:,axis]=ends[:,corner]-ends[:,1]
        image[:,axis]=ends[:,corners[corner]]-ends[:,corners[1]]
    end
    reflected=(image/span)*(nodes.-ends[:,1]).+ends[:,corners[1]]
    return map(axes(nodes,2)) do node
        something(findfirst(other->all(axis->abs(nodes[axis,other]-reflected[axis,node])<1e-9,1:3),
                            axes(nodes,2)))
    end
end

# ── MSH I/O for MixedMesh ─────────────────────────────────────────────────────

# Binary layout authority: Gmsh tag `gmsh_4_15_2`,
# `doc/texinfo/gmsh.texi`, `src/geo/GModelIO_MSH2.cpp`,
# `src/geo/GModelIO_MSH4.cpp`, `src/geo/MElementCut.h` and
# `src/geo/MSubElement.h`. MSH2 uses interleaved Int32/Float64 records; MSH4
# separates Int32 headers, UInt64 `size_t` values and Float64 payloads.
const DEFAULT_MAX_MIXED_NAME_BYTES = 1 << 20
const MSH_PHYSICAL_NAME_MAX_BYTES = 128

# `MElementFactory::create()` in pinned Gmsh 4.15.2 has no constructor for most
# of these otherwise-catalogued fixed-node tags. Type 69 parses, but Gmsh 4.15.2
# crashes while destroying the resulting polygon-border element. Keep Tessella
# round-trip support, but make unsafe output an explicit opt-in instead of
# silently producing a file Gmsh cannot consume through its normal lifecycle.
const GMSH_4_15_2_MSH_READER_GAPS_V4 = (
    84,85,86,87,88,89,          # P0 line/triangle/quad/tet/hex/prism (an
                                # MSH4 P0 prism opens, then crashes Gmsh on
                                # getElements and on a resave)
    100,101,102,103,104,105,    # incomplete hex P4:P9
    125,126,127,128,129,130,131,# incomplete pyramid P3:P9
    132,                         # P0 pyramid
    138,139,                     # MINI basis selectors: no Gmsh mesh-record case
)
const GMSH_4_15_2_MSH_READER_GAPS_V2 = (
    GMSH_4_15_2_MSH_READER_GAPS_V4...,
    69,140) # v2 also crashes on polygon-border and rejects trihedron

struct _MixedReadLimits
    max_nodes::Int
    max_elements::Int
    max_connectivity::Int
    max_blocks::Int
    max_entities::Int
    max_physical_names::Int
    max_name_bytes::Int
    max_periodic_links::Int
    max_periodic_pairs::Int
    max_file_bytes::Int
end

mutable struct _MixedReadBucket
    nodes::Vector{Int32}
    tags::Vector{Int32}
    entities::Vector{Int32}
    external_tags::Vector{UInt64}
    offsets::Vector{Int32}
    parent_tags::Vector{UInt64}
    domain_tags::Vector{NTuple{2,UInt64}}
    # MSH 2.2 old-style partition number of every cell (0 when the record has
    # no partition tags); MSH 4.1 carries partitions in its entity blocks.
    partitions::Vector{Int32}
    # an MSH 2.2 record has the number of the record before it
    repeated::Bool
end

function _MixedReadBucket(etype::Int)
    record=get(MSH_SPECIAL_RECORDS,etype,nothing)
    offsets=record!==nothing && record.variable ? Int32[1] : Int32[]
    return _MixedReadBucket(Int32[],Int32[],Int32[],UInt64[],offsets,
                            UInt64[],NTuple{2,UInt64}[],Int32[],false)
end

# A view-data section deferred until the mesh is fully parsed: `lines` holds
# the ASCII section content (binary sources keep only the ASCII header here),
# `rows` the raw binary row payload when the source file is binary, and
# `binary`/`swap` the source file's mode for verbatim fallback and decoding.
struct _PendingDataSection
    name::String
    lines::Vector{String}
    rows::Union{Nothing,Vector{UInt8}}
    swap::Bool
    binary::Bool
    anchor::Int32
end

include("ElementsMshFactory.jl")

# Set of the element tags read so far. Tags are almost always a compact range,
# so those live in a bitmap (no hashing, no per-tag object); anything sparse or
# huge goes to a Set. Only `in`, `push!`, `length` and `sizehint!` are used.
mutable struct _TagSet
    words::Vector{UInt64}
    sparse::Set{UInt64}
    count::Int
end
_TagSet()=_TagSet(UInt64[],Set{UInt64}(),0)
Base.length(set::_TagSet)=set.count
Base.sizehint!(set::_TagSet,n::Integer)=set
const _TAGSET_DENSE_LIMIT=UInt64(1)<<26
@inline _tagset_dense(set::_TagSet,tag::UInt64)=
    tag<_TAGSET_DENSE_LIMIT && tag<=UInt64(8)*UInt64(set.count)+UInt64(1024)
@inline function Base.in(tag::UInt64,set::_TagSet)
    word=Int(tag>>6)+1
    if word<=length(set.words)
        @inbounds (set.words[word]>>(tag&63))&UInt64(1)==UInt64(1) && return true
    end
    return !isempty(set.sparse) && tag in set.sparse
end
@inline function Base.push!(set::_TagSet,tag::UInt64)
    if _tagset_dense(set,tag)
        word=Int(tag>>6)+1
        old=length(set.words)
        if word>old
            resize!(set.words,max(word,2old))
            @inbounds for i in old+1:length(set.words);set.words[i]=UInt64(0);end
        end
        @inbounds set.words[word]|=UInt64(1)<<(tag&63)
    else
        push!(set.sparse,tag)
    end
    set.count+=1
    return set
end

# MSH 4.1 counts memberships, so a list containing 0 differs from an empty
# list. Only the model API can express that distinction. Keep the insertion
# index and any literal name outside the positive-only MixedMesh projection.
struct _Msh4ZeroGroups
    positions::Dict{Tuple{Int,Int},Int}
    names::Dict{Tuple{Int,Int},String}
end
_Msh4ZeroGroups()=_Msh4ZeroGroups(Dict{Tuple{Int,Int},Int}(),Dict{Tuple{Int,Int},String}())

mutable struct _MixedReadAccum
    x::Vector{Float64}
    y::Vector{Float64}
    z::Vector{Float64}
    node_map::Dict{UInt64,Int32}
    buckets::Dict{Int,_MixedReadBucket}
    physical_names::Dict{Tuple{Int,Int},String}
    entity_physical::Dict{Tuple{Int,Int},Int32}
    entities::Dict{Tuple{Int,Int},MixedEntity}
    implicit_entities::Set{Tuple{Int,Int}}
    elementary_entity_keys::Set{Tuple{Int,Int}}
    external_node_tags::Vector{UInt64}
    node_entities::Vector{Tuple{Int,Int32}}
    node_parametric::NodeParameterColumn
    element_tags::_TagSet
    connectivity_entries::Int
    physical_name_records::Int
    node_blocks::Int
    element_blocks::Int
    periodic_links::Vector{MixedPeriodicLink}
    periodic_pairs::Int
    # Ancillary captures and deferred view-data sections in source order, so a
    # section that fails to parse keeps its position among the preserved
    # sections that share its anchor.
    preserved::Vector{Union{MshAncillarySection,_PendingDataSection}}
    # `num_partitions` is -1 until a $PartitionedEntities section is read.
    num_partitions::Int
    partitioned_entities::Dict{Tuple{Int,Int},MixedEntity}
    ghost_entities::Vector{Tuple{Int32,Int32}}
    ghost_elements::Vector{Tuple{UInt64,Int32,Vector{Int32}}}
    seen_ghost_elements::Bool
    track_source_events::Bool
    source_cell_events::Vector{Tuple{Int,Int32,UInt64}}
    factory::Union{Nothing,_MixedMshFactoryState}
    session_groups::Bool
    zero_groups::Union{Nothing,_Msh4ZeroGroups}
end

_MixedReadAccum(track_source_events::Bool=false,factory=nothing) = _MixedReadAccum(
    Float64[],Float64[],Float64[],Dict{UInt64,Int32}(),
    Dict{Int,_MixedReadBucket}(),Dict{Tuple{Int,Int},String}(),
    Dict{Tuple{Int,Int},Int32}(),Dict{Tuple{Int,Int},MixedEntity}(),
    Set{Tuple{Int,Int}}(),Set{Tuple{Int,Int}}(),UInt64[],Tuple{Int,Int32}[],
    NodeParameterColumn(),_TagSet(),0,0,0,0,
    MixedPeriodicLink[],0,
    Union{MshAncillarySection,_PendingDataSection}[],-1,
    Dict{Tuple{Int,Int},MixedEntity}(),Tuple{Int32,Int32}[],
    Tuple{UInt64,Int32,Vector{Int32}}[],false,track_source_events,
    Tuple{Int,Int32,UInt64}[],_mixed_msh_factory_state(factory),false,nothing)

function _msh4_zero_groups!(acc)
    acc.zero_groups===nothing && (acc.zero_groups=_Msh4ZeroGroups())
    return acc.zero_groups
end

# A session keeps the orientation of the members of a group on its model.
# Returns the signed groups of the entities that have a reversed one, and
# leaves plain numbers on the entities of the mesh.
function _msh4_take_group_signs!(acc)
    signed=Dict{Tuple{Int,Int},Vector{Int32}}()
    for entities in (acc.entities,acc.partitioned_entities),(key,entity) in entities
        groups=entity.signed_physical_tags
        any(<(0),groups) || continue
        signed[key]=copy(groups)
        groups.=abs.(groups)
    end
    return signed
end

@inline function _msh4_binary_physicals!(acc,key,tags)
    has_zero=false
    for (i,value) in pairs(tags)
        value!=0 && value!=typemin(Int32) && continue
        value==0 && acc.session_groups || throw(ArgumentError(
            "read_mixed_msh: entity physical tag must be nonzero and fit Int32"))
        get!(_msh4_zero_groups!(acc).positions,key,i)
        has_zero=true
    end
    has_zero && filter!(!iszero,tags)
    return tags
end

function _read_limit(value,name::AbstractString;ceiling=typemax(Int))
    value isa Integer || throw(ArgumentError("read_mixed_msh: $name must be an integer"))
    _elements_reject_bool(value,"read_mixed_msh: $name")
    ceiling isa Integer || throw(ArgumentError("read_mixed_msh: invalid internal limit ceiling"))
    upper=Int(ceiling)
    out = try
        Int(value)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: $name is outside Int bounds"))
    end
    0<=out<=upper || throw(ArgumentError(
        "read_mixed_msh: $name must be in 0:$upper"))
    return out
end

"""
    read_mixed_msh(path; tessella_extensions=false, resource limits...) -> MixedMesh

Read an ASCII or binary Gmsh MSH v2.2 or v4.1 file. Arbitrary positive node tags are
compacted to `1:N`; oriented connectivity, all fixed-node element types,
serializable cut/sub-element types, physical names, and complete v4 entity
metadata are preserved. Variable-connectivity types 34, 35 and 69 are defined
only by MSH2 ASCII records; MSH2 binary and MSH4 have no per-record width for
them and are rejected explicitly. MSH2 parent/domain element tags become
[`ElementRef`](@ref)s. MSH4 has no such link fields, so linked special records
cannot originate in that format.
[`ElementBlock`](@ref) `tags` remains the legacy projection to the first entity
physical membership (or zero), while [`MixedEntityData`](@ref) retains every
membership, signed boundary, Gmsh-encoded surface/embedded-curve relation,
classification, parametric coordinate, and external node/element tag.
[`MixedMesh`](@ref) `elementary_entities` retains per-cell MSH2 elementary tags
whenever the file declares a positive entity (and retains all tags needed by
periodic relations), while
`periodic_links` retains standard MSH2/MSH4 entity transforms and node pairs.
For MSH2, consecutive copies of a cell for different physical groups are
merged when all cells of each elementary entity agree on their memberships
and the file can represent those entities without losing view rows. The
merged mesh retains all memberships in `entity_data`. Session imports keep
the individual records, as Gmsh does.
`data_sections` retains parsed `\$NodeData`/`\$ElementData`/`\$ElementNodeData`
views with tag columns resolved to internal indices (both Gmsh
`\$ElementNodeData` dialects — the explicit node-tag column and the
connectivity-implied model-data form),
`partition_data` retains MSH4 `\$PartitionedEntities` records and
`\$GhostElements` ownership lists — partitioned entities carry their
memberships and parent links, and ghost element tags resolve to flat internal
element indices — and
`ancillary_sections` retains every other unrecognized section verbatim —
payload bytes, binary flag, and the position at which it appeared — so
`write_mixed_msh` re-emits them losslessly.
Gmsh 4.15.2 does not serialize Point-In-Surface or Point/Line/Surface-In-Volume
relations; their classified nodes and elements remain readable. Node, element,
connectivity, block, entity, periodic-link/pair, physical-name, and file-size
limits are checked before bulk allocation. In MSH2, `max_entities` counts
distinct positive elementary tags by dimension, `max_blocks` counts binary
element blocks, and `max_connectivity` includes every copy. Repeated physical-name, entity,
pre-element node, element, and disjoint periodic sections are merged, with
cumulative resource limits and global external-tag uniqueness. Gmsh treats
backslashes in physical names literally. Set
`tessella_extensions=true` only when reading Tessella's escaped name extension
produced by `write_mixed_msh(...; gmsh_compatible=false)`.

Binary files are byte-swapped when their 32-bit endianness marker requires it.
MSH 2.2 binary payloads use 32-bit integer tags and 64-bit coordinates; MSH
4.1 binary payloads use 32-bit entity/type values, `size_t` values at the
declared 4- or 8-byte data size, and 64-bit coordinates, including the
standard 0-or-16-entry periodic affine payload. The MSH2 periodic section remains ASCII in both file modes and accepts
the standard optional 16-entry `Affine` record. Unknown sections in a binary
file are preserved by scanning their payload for the ASCII `\$End` terminator;
a section whose terminator never appears is rejected explicitly.
"""
function read_mixed_msh(path::AbstractString;
                        tessella_extensions=false,
                        switch_tags=false,
                        ignore_periodicity_msh2=false,
                        max_nodes=typemax(Int32),
                        max_elements=typemax(Int32),
                        max_connectivity=typemax(Int32)-1,
                        max_blocks=typemax(Int32),
                        max_entities=typemax(Int32),
                        max_physical_names=typemax(Int32),
                        max_name_bytes=DEFAULT_MAX_MIXED_NAME_BYTES,
                        max_periodic_links=typemax(Int32),
                        max_periodic_pairs=typemax(Int32),
                        max_file_bytes=typemax(Int),
                        _source_identities=nothing,_factory_context=nothing)
    isfile(path) || throw(ArgumentError("read_mixed_msh: missing regular file $path"))
    tessella_extensions isa Bool || throw(ArgumentError(
        "read_mixed_msh: tessella_extensions must be Bool"))
    switch_tags isa Bool || throw(ArgumentError(
        "read_mixed_msh: switch_tags must be Bool"))
    ignore_periodicity_msh2 isa Bool || throw(ArgumentError(
        "read_mixed_msh: ignore_periodicity_msh2 must be Bool"))
    limits=_MixedReadLimits(
        _read_limit(max_nodes,"max_nodes";ceiling=typemax(Int32)),
        _read_limit(max_elements,"max_elements";ceiling=typemax(Int32)),
        _read_limit(max_connectivity,"max_connectivity";ceiling=typemax(Int32)-1),
        _read_limit(max_blocks,"max_blocks";ceiling=typemax(Int32)),
        _read_limit(max_entities,"max_entities";ceiling=typemax(Int32)),
        _read_limit(max_physical_names,"max_physical_names";ceiling=typemax(Int32)),
        _read_limit(max_name_bytes,"max_name_bytes"),
        _read_limit(max_periodic_links,"max_periodic_links";ceiling=typemax(Int32)),
        _read_limit(max_periodic_pairs,"max_periodic_pairs";ceiling=typemax(Int32)),
        _read_limit(max_file_bytes,"max_file_bytes"))
    filesize(path)<=limits.max_file_bytes || throw(ArgumentError(
        "read_mixed_msh: file exceeds max_file_bytes=$(limits.max_file_bytes)"))
    open(path,"r") do io
        try
            if _msh40_ascii_header(io)
                # MSH 4.0 ASCII differs from 4.1 only in record layout; it is
                # rewritten as 4.1 text and read by the one validating parser.
                text=_msh40_to_41(io)
                return _read_mixed_stream(IOBuffer(text),limits,tessella_extensions,
                                          _source_identities,_factory_context;switch_tags)
            end
            return _read_mixed_stream(io,limits,tessella_extensions,_source_identities,_factory_context;
                                      switch_tags,ignore_periodicity_msh2)
        catch err
            err isa InterruptException && rethrow()
            err isa EOFError && throw(ArgumentError("read_mixed_msh: truncated MSH file"))
            rethrow()
        end
    end
end

# True when the stream starts with an ASCII `$MeshFormat` of version 4.0; the
# stream position is restored either way.
function _msh40_ascii_header(io)
    mark=position(io)
    try
        first=strip(readline(io))
        first=="\$MeshFormat" || return false
        fields=split(strip(readline(io)))
        return length(fields)==3 && fields[2]=="0" && tryparse(Float64,fields[1])==4.0
    catch err
        err isa InterruptException && rethrow()
        return false
    finally
        seek(io,mark)
    end
end

function _msh40_to_41(io)
    try
        lines=String[strip(line) for line in eachline(io)]
        out=IOBuffer()
        i=1
        n=length(lines)
        take_line()=(i<=n || throw(ArgumentError(
            "read_mixed_msh: truncated MSH 4.0 file")); line=lines[i]; i+=1; line)
        while i<=n
            header=take_line()
            if header=="\$MeshFormat"
                take_line()
                println(out,"\$MeshFormat
4.1 0 8")
            elseif header=="\$Entities"
                println(out,header)
                counts=parse.(Int,split(take_line()))
                length(counts)==4 || throw(ArgumentError(
                    "read_mixed_msh: malformed MSH 4.0 Entities header"))
                println(out,join(counts,' '))
                for dim in 0:3,_ in 1:counts[dim+1]
                    fields=split(take_line())
                    # 4.0 lists a six-value box for Points too.
                    dim==0 && length(fields)>=7 && deleteat!(fields,5:7)
                    println(out,join(fields,' '))
                end
            elseif header=="\$Nodes"
                counts=parse.(Int,split(take_line()))
                length(counts)==2 || throw(ArgumentError(
                    "read_mixed_msh: malformed MSH 4.0 Nodes header"))
                body=IOBuffer();low=typemax(UInt64);high=zero(UInt64)
                for _ in 1:counts[1]
                    block=split(take_line())
                    length(block)==4 || throw(ArgumentError(
                        "read_mixed_msh: malformed MSH 4.0 node-block header"))
                    declared=parse(Int,block[4])
                    declared>=0 || throw(ArgumentError(
                        "read_mixed_msh: negative MSH 4.0 node-block count"))
                    nodes=Vector{SubString{String}}[]
                    sizehint!(nodes,min(declared,4096))
                    for _ in 1:declared
                        push!(nodes,split(take_line()))
                    end
                    println(body,block[2]," ",block[1]," ",block[3]," ",block[4])
                    for node in nodes
                        tag=parse(UInt64,node[1])
                        low=min(low,tag);high=max(high,tag)
                        println(body,node[1])
                    end
                    for node in nodes
                        println(body,join(node[2:end],' '))
                    end
                end
                counts[2]==0 && (low=zero(UInt64))
                println(out,"\$Nodes
",counts[1]," ",counts[2]," ",low," ",high)
                write(out,take!(body))
            elseif header=="\$Elements"
                counts=parse.(Int,split(take_line()))
                length(counts)==2 || throw(ArgumentError(
                    "read_mixed_msh: malformed MSH 4.0 Elements header"))
                body=IOBuffer();low=typemax(UInt64);high=zero(UInt64)
                for _ in 1:counts[1]
                    block=split(take_line())
                    length(block)==4 || throw(ArgumentError(
                        "read_mixed_msh: malformed MSH 4.0 element-block header"))
                    println(body,block[2]," ",block[1]," ",block[3]," ",block[4])
                    for _ in 1:parse(Int,block[4])
                        element=take_line()
                        tag=parse(UInt64,first(split(element)))
                        low=min(low,tag);high=max(high,tag)
                        println(body,element)
                    end
                end
                counts[2]==0 && (low=zero(UInt64))
                println(out,"\$Elements
",counts[1]," ",counts[2]," ",low," ",high)
                write(out,take!(body))
            elseif header=="\$Periodic"
                println(out,header)
                links=parse(Int,take_line())
                println(out,links)
                for _ in 1:links
                    println(out,take_line())
                    next=take_line()
                    if startswith(next,"Affine")
                        values=split(next)[2:end]
                        println(out,length(values)," ",join(values,' '))
                        next=take_line()
                    else
                        println(out,0)
                    end
                    println(out,next)
                    for _ in 1:parse(Int,next)
                        println(out,take_line())
                    end
                end
            else
                println(out,header)
            end
        end
        return String(take!(out))
    catch err
        err isa InterruptException && rethrow()
        err isa ArgumentError && rethrow()
        throw(ArgumentError("read_mixed_msh: malformed MSH 4.0 file"))
    end
end

@inline function _msh_line(io,context::AbstractString)
    eof(io) && throw(ArgumentError("read_mixed_msh: unexpected end of file in $context"))
    return readline(io)
end

function _msh_int(token::AbstractString,context::AbstractString)
    try
        return parse(Int,token)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: invalid integer in $context"))
    end
end

function _msh_size_t(token::AbstractString,context::AbstractString)
    try
        return parse(UInt64,token)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: invalid unsigned 64-bit value in $context"))
    end
end

function _msh_float(token::AbstractString,context::AbstractString)
    value = try
        _gm_scanf_double(token)   # %lf as Gmsh's Windows build reads it
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: invalid floating-point value in $context"))
    end
    isfinite(value) || throw(ArgumentError(
        "read_mixed_msh: non-finite floating-point value in $context"))
    return value
end

@inline function _binary_available(io,bytes::Int,context::AbstractString)
    bytes>=0 || throw(ArgumentError(
        "read_mixed_msh: binary byte count overflows Int in $context"))
    # Bytes already buffered need no `fstat`; a file with thousands of small
    # blocks otherwise pays one system call per block.
    io isa IOStream && bytes<=bytesavailable(io) && return nothing
    remaining=try
        Base.checked_sub(filesize(io),position(io))
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError(
            "read_mixed_msh: cannot determine remaining bytes in $context"))
    end
    bytes<=remaining || throw(ArgumentError(
        "read_mixed_msh: truncated binary payload in $context"))
    return nothing
end

function _binary_bytes(count::Int,width::Int,context::AbstractString)
    (count>=0&&width>=0) || throw(ArgumentError(
        "read_mixed_msh: negative binary extent in $context"))
    return try
        Base.checked_mul(count,width)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError(
            "read_mixed_msh: binary payload size overflows Int in $context"))
    end
end

function _binary_count(value::UInt64,maximum::Int,context::AbstractString)
    value<=UInt64(maximum) || throw(ArgumentError(
        "read_mixed_msh: $context count $value exceeds allowed range 0:$maximum"))
    return Int(value)
end

# Fixed-width scalar reads detect truncation from the short read itself:
# querying `filesize`/`position` per scalar costs two system calls each.
@noinline _binary_truncated(context::AbstractString)=throw(ArgumentError(
    "read_mixed_msh: truncated binary payload in $context"))

@inline function _binary_u32(io,swap::Bool,context::AbstractString)
    value=try
        read(io,UInt32)
    catch err
        err isa EOFError && _binary_truncated(context)
        rethrow()
    end
    return swap ? bswap(value) : value
end

@inline function _binary_u32_unchecked(io,swap::Bool)
    value=read(io,UInt32)
    return swap ? bswap(value) : value
end

@inline function _binary_i32(io,swap::Bool,context::AbstractString)
    return reinterpret(Int32,_binary_u32(io,swap,context))
end

@inline function _binary_i32_unchecked(io,swap::Bool)
    return reinterpret(Int32,_binary_u32_unchecked(io,swap))
end

@inline function _binary_u64(io,swap::Bool,context::AbstractString)
    value=try
        read(io,UInt64)
    catch err
        err isa EOFError && _binary_truncated(context)
        rethrow()
    end
    return swap ? bswap(value) : value
end

# MSH binary `size_t` fields follow the MeshFormat data-size word: 8 bytes on
# 64-bit writers, 4 bytes on 32-bit writers. `wide` selects the width.
@inline function _binary_size_t(io,swap::Bool,wide::Bool,context::AbstractString)
    wide && return _binary_u64(io,swap,context)
    return UInt64(_binary_u32(io,swap,context))
end

# Binary `size_t` emission mirrors `_binary_size_t`: `wide` selects the field
# width declared by the MeshFormat data-size word. Narrow output bounds-checks
# every value instead of silently truncating tags or counts.
@inline function _write_size_t(io,value::Integer,wide::Bool,context::AbstractString)
    wide && return write(io,UInt64(value))
    0<=value<=typemax(UInt32) || throw(ArgumentError(
        "write_mixed_msh: $context $value exceeds the 4-byte size_t range"))
    return write(io,UInt32(value))
end

@inline function _binary_f64_unchecked(io,swap::Bool,context::AbstractString)
    bits=read(io,UInt64); swap && (bits=bswap(bits))
    value=reinterpret(Float64,bits)
    isfinite(value) || throw(ArgumentError(
        "read_mixed_msh: non-finite floating-point value in $context"))
    return value
end

function _binary_i32_vector(io,count::Int,swap::Bool,context::AbstractString)
    bytes=_binary_bytes(count,sizeof(Int32),context)
    _binary_available(io,bytes,context)
    values=Vector{Int32}(undef,count)
    read!(io,values)
    if swap
        @inbounds for i in eachindex(values)
            values[i]=bswap(values[i])
        end
    end
    return values
end

function _binary_u64_vector(io,count::Int,swap::Bool,context::AbstractString)
    bytes=_binary_bytes(count,sizeof(UInt64),context)
    _binary_available(io,bytes,context)
    values=Vector{UInt64}(undef,count)
    read!(io,values)
    if swap
        @inbounds for i in eachindex(values)
            values[i]=bswap(values[i])
        end
    end
    return values
end

function _binary_size_t_vector(io,count::Int,swap::Bool,wide::Bool,
                               context::AbstractString)
    wide && return _binary_u64_vector(io,count,swap,context)
    bytes=_binary_bytes(count,sizeof(UInt32),context)
    _binary_available(io,bytes,context)
    raw=Vector{UInt32}(undef,count)
    read!(io,raw)
    values=Vector{UInt64}(undef,count)
    if swap
        @inbounds for i in eachindex(raw)
            values[i]=UInt64(bswap(raw[i]))
        end
    else
        @inbounds for i in eachindex(raw)
            values[i]=UInt64(raw[i])
        end
    end
    return values
end

function _binary_f64_vector(io,count::Int,swap::Bool,context::AbstractString)
    bytes=_binary_bytes(count,sizeof(Float64),context)
    _binary_available(io,bytes,context)
    values=Vector{Float64}(undef,count)
    read!(io,values)
    if swap
        bits=reinterpret(UInt64,values)
        @inbounds for i in eachindex(bits)
            bits[i]=bswap(bits[i])
        end
    end
    all(isfinite,values) || throw(ArgumentError(
        "read_mixed_msh: non-finite floating-point value in $context"))
    return values
end

function _consume_binary_newline(io,context::AbstractString)
    _binary_available(io,1,context)
    byte=read(io,UInt8)
    if byte==UInt8('\r')
        _binary_available(io,1,context)
        read(io,UInt8)==UInt8('\n') || throw(ArgumentError(
            "read_mixed_msh: expected newline after binary $context"))
    elseif byte!=UInt8('\n')
        throw(ArgumentError(
            "read_mixed_msh: expected newline after binary $context"))
    end
    return nothing
end

_msh_fields(io,context::AbstractString)=split(strip(_msh_line(io,context)))

const _MSH_NUMERIC_TOKEN_MAX_BYTES = 64

mutable struct _MshRecordReader{T<:IO}
    io::T
    ended::Bool
end

_MshRecordReader(io::T) where {T<:IO}=_MshRecordReader{T}(io,false)

@inline function _msh_record_magnitude!(
    reader::_MshRecordReader,context::AbstractString,
    positive_limit::UInt64,negative_limit::UInt64,allow_negative::Bool)
    reader.ended && throw(ArgumentError(
        "read_mixed_msh: missing token in $context"))
    started=false
    signed=false
    negative=false
    digits=0
    token_bytes=0
    value=UInt64(0)
    while true
        if eof(reader.io)
            reader.ended=true
            started || throw(ArgumentError(
                "read_mixed_msh: unexpected end of file in $context"))
            break
        end
        byte=read(reader.io,UInt8)
        if byte==UInt8('\n')
            reader.ended=true
            started || throw(ArgumentError(
                "read_mixed_msh: missing token in $context"))
            break
        elseif byte==UInt8('\r')
            eof(reader.io) && throw(ArgumentError(
                "read_mixed_msh: truncated CRLF in $context"))
            read(reader.io,UInt8)==UInt8('\n') || throw(ArgumentError(
                "read_mixed_msh: expected LF after CR in $context"))
            reader.ended=true
            started || throw(ArgumentError(
                "read_mixed_msh: missing token in $context"))
            break
        elseif byte==UInt8(' ') || byte==UInt8('\t')
            started && break
        else
            started=true
            token_bytes+=1
            token_bytes<=_MSH_NUMERIC_TOKEN_MAX_BYTES || throw(ArgumentError(
                "read_mixed_msh: numeric token in $context exceeds " *
                "$_MSH_NUMERIC_TOKEN_MAX_BYTES bytes"))
            if digits==0 && !signed && (byte==UInt8('+') || byte==UInt8('-'))
                signed=true
                negative=byte==UInt8('-')
                negative && !allow_negative && throw(ArgumentError(
                    "read_mixed_msh: invalid unsigned 64-bit value in $context"))
                continue
            end
            UInt8('0')<=byte<=UInt8('9') || throw(ArgumentError(
                "read_mixed_msh: invalid integer in $context"))
            digits+=1
            digit=UInt64(byte-UInt8('0'))
            limit=negative ? negative_limit : positive_limit
            value<=(limit-digit)÷UInt64(10) || throw(ArgumentError(
                "read_mixed_msh: integer outside supported range in $context"))
            value=UInt64(10)*value+digit
        end
    end
    digits>0 || throw(ArgumentError(
        "read_mixed_msh: invalid integer in $context"))
    return negative,value
end

@inline function _msh_record_int!(reader::_MshRecordReader,
                                  context::AbstractString)
    positive=UInt64(typemax(Int))
    negative=positive+UInt64(1)
    isnegative,magnitude=_msh_record_magnitude!(
        reader,context,positive,negative,true)
    isnegative || return Int(magnitude)
    magnitude==negative && return typemin(Int)
    return -Int(magnitude)
end

@inline function _msh_record_size_t!(reader::_MshRecordReader,
                                     context::AbstractString)
    _,value=_msh_record_magnitude!(
        reader,context,typemax(UInt64),UInt64(0),false)
    return value
end

function _expect_msh_record_end!(reader::_MshRecordReader,context::AbstractString)
    reader.ended && return nothing
    while !eof(reader.io)
        byte=read(reader.io,UInt8)
        if byte==UInt8(' ') || byte==UInt8('\t')
            continue
        elseif byte==UInt8('\n')
            reader.ended=true
            return nothing
        elseif byte==UInt8('\r')
            eof(reader.io) && throw(ArgumentError(
                "read_mixed_msh: truncated CRLF after $context"))
            read(reader.io,UInt8)==UInt8('\n') || throw(ArgumentError(
                "read_mixed_msh: expected LF after CR in $context"))
            reader.ended=true
            return nothing
        end
        throw(ArgumentError(
            "read_mixed_msh: unexpected content after $context"))
    end
    reader.ended=true
    return nothing
end

mutable struct _MshTokenReader
    io::IO
    tokens::Vector{SubString{String}}
    next::Int
end

_MshTokenReader(io::IO)=_MshTokenReader(io,SubString{String}[],1)

function _msh_token!(reader::_MshTokenReader,context::AbstractString)
    while reader.next>length(reader.tokens)
        line=_msh_line(reader.io,context)
        reader.tokens=split(line)
        reader.next=1
    end
    token=reader.tokens[reader.next]
    reader.next+=1
    return token
end

function _expect_msh_token_end!(reader::_MshTokenReader,token::AbstractString)
    actual=_msh_token!(reader,token)
    actual==token || throw(ArgumentError(
        "read_mixed_msh: expected $token, got '$actual'"))
    reader.next>length(reader.tokens) || throw(ArgumentError(
        "read_mixed_msh: unexpected content after $token"))
    return nothing
end

function _expect_msh_end(io,token::AbstractString)
    line=strip(_msh_line(io,token))
    line==token || throw(ArgumentError(
        "read_mixed_msh: expected $token, got '$line'"))
    return nothing
end

function _skip_msh_section(io,endtoken::AbstractString)
    while !eof(io)
        strip(readline(io))==endtoken && return nothing
    end
    throw(ArgumentError("read_mixed_msh: unterminated section; missing $endtoken"))
end

# Capture the content lines of an ASCII section, excluding its "$End" marker.
function _capture_ascii_section(io,name::AbstractString)
    endtoken="\$End"*name
    lines=String[]
    while !eof(io)
        line=readline(io)
        strip(line)==endtoken && return lines
        push!(lines,line)
    end
    throw(ArgumentError(
        "read_mixed_msh: unterminated section; missing $endtoken"))
end

function _capture_ascii_section_bytes(io,name::AbstractString)
    lines=_capture_ascii_section(io,name)
    out=IOBuffer()
    for line in lines
        print(out,line,'\n')
    end
    return take!(out)
end

# Capture a binary-mode unknown section's raw payload: the bytes between the
# header line's newline and the newline that precedes "$End<name>". Gmsh binary
# sections are delimited by the same ASCII markers, so scanning for the
# terminator at a line boundary is unambiguous. The terminator also counts at
# the very start of the payload, where the header line's newline was already
# consumed.
function _capture_binary_section(io,name::AbstractString)
    needle=codeunits("\$End"*name)
    n=length(needle); buffer=UInt8[]
    # The marker must sit at a line start: either the payload is empty (the
    # header newline was consumed) or a newline precedes it. So the payload is
    # read a line at a time (one bulk read each; the byte-by-byte scan with a
    # slice per byte took 1.4 s and 2.6 GiB for a 32 MB section) and only the
    # start of each line is compared with the marker.
    while !eof(io)
        chunk=readuntil(io,UInt8('\n');keep=true)
        if length(chunk)>=n && _bytes_start_with(chunk,needle)
            rest=length(chunk)-n
            terminated=rest==0 ||
                (rest==1 && (chunk[n+1]==UInt8('\n') ||
                             (chunk[n+1]==UInt8('\r') && eof(io)))) ||
                (rest==2 && chunk[n+1]==UInt8('\r') && chunk[n+2]==UInt8('\n'))
            terminated || throw(ArgumentError(
                "read_mixed_msh: malformed binary terminator for \$End$name"))
            isempty(buffer) || pop!(buffer)   # the newline before the marker
            return buffer
        end
        append!(buffer,chunk)
    end
    throw(ArgumentError(
        "read_mixed_msh: unterminated section; missing \$End$name"))
end

@inline function _bytes_start_with(bytes::AbstractVector{UInt8},prefix)
    @inbounds for i in eachindex(prefix)
        bytes[i]==prefix[i] || return false
    end
    return true
end

# Parse the ASCII header of a view-data section inside a binary file, pushing
# every consumed line into `lines`. Returns (components, entries) or nothing.
function _binary_data_header(io,name::AbstractString,lines::Vector{String})
    try
        push!(lines,_msh_line(io,"$name string-tag count"))
        nstr=_msh_int(strip(lines[end]),"$name string-tag count")
        nstr>=0 || return nothing
        for _ in 1:nstr
            push!(lines,_msh_line(io,"$name string tag"))
        end
        push!(lines,_msh_line(io,"$name real-tag count"))
        nreal=_msh_int(strip(lines[end]),"$name real-tag count")
        nreal>=0 || return nothing
        for _ in 1:nreal
            push!(lines,_msh_line(io,"$name real tag"))
            _msh_float(strip(lines[end]),"$name real tag")
        end
        push!(lines,_msh_line(io,"$name integer-tag count"))
        nint=_msh_int(strip(lines[end]),"$name integer-tag count")
        nint>=3 || return nothing
        ncomp=0; nentries=0
        for i in 1:nint
            push!(lines,_msh_line(io,"$name integer tag"))
            value=_msh_int(strip(lines[end]),"$name integer tag")
            i==2 && (ncomp=value)
            i==3 && (nentries=value)
        end
        (ncomp>=1 && nentries>=0) || return nothing
        return (ncomp,nentries)
    catch err
        err isa InterruptException && rethrow()
        return nothing
    end
end

# A binary view section whose rows do not fit their header (text rows in a
# binary file, a wrong count) can read past its own `$End<name>`: the marker
# then starts inside the bytes already consumed, or the consumed bytes end in
# a marker prefix that the stream completes. Scanning on from there for a
# terminator found the next same-name section's and silently swallowed it.
function _binary_terminator_overrun(io,buffer::Vector{UInt8},name::AbstractString)
    marker=codeunits("\$End"*name); n=length(marker); len=length(buffer)
    linestart(p)=p==1 || buffer[p-1]==UInt8('\n')
    @inbounds for p in 1:len-n+1
        linestart(p) && all(i->buffer[p+i-1]==marker[i],1:n) && return true
    end
    # The consumed bytes end inside a marker that the stream completes.
    @inbounds for k in min(n-1,len):-1:1
        (linestart(len-k+1) && all(i->buffer[len-k+i]==marker[i],1:k)) || continue
        start=position(io)
        rest=read(io,n-k)
        seek(io,start)
        rest==marker[k+1:n] && return true
    end
    return false
end

# Rebuild a verbatim payload for a view-data section whose binary framing did
# not hold: the consumed ASCII header lines, the bytes captured so far, and
# the remainder scanned up to the terminator.
function _verbatim_binary_rest(io,name::AbstractString,lines::Vector{String},
                               buffer::Vector{UInt8})
    _binary_terminator_overrun(io,buffer,name) && throw(ArgumentError(
        "read_mixed_msh: the binary \$$name rows do not match their header " *
        "and run into \$End$name (text rows in a binary file?); the section " *
        "cannot be delimited"))
    rest=_capture_binary_section(io,name)
    out=IOBuffer()
    for line in lines
        print(out,line,'\n')
    end
    write(out,buffer); write(out,rest)
    return take!(out)
end

function _binary_remaining(io)
    return try
        Base.checked_sub(filesize(io),position(io))
    catch err
        err isa InterruptException && rethrow()
        -1
    end
end

# Capture the binary row payload of a view-data section into `buffer`. Row
# payloads use 32-bit integer tags/counts and 64-bit values regardless of the
# file's `size_t` width. Returns false when the framing is implausible, leaving
# every consumed byte in `buffer` so the caller can finish verbatim.
function _capture_binary_data_rows!(io,buffer::Vector{UInt8},
                                    name::AbstractString,swap::Bool,
                                    ncomp::Int64,nentries::Int64)
    if name=="ElementNodeData"
        for _ in 1:nentries
            remaining=_binary_remaining(io)
            remaining<8 && return false
            entry=read(io,8); append!(buffer,entry)
            k=reinterpret(Int32,
                swap ? bswap(reinterpret(UInt32,entry[5:8])[1]) :
                       reinterpret(UInt32,entry[5:8])[1])
            k<0 && return false
            rowbytes=try
                Base.checked_mul(Int64(k),Base.checked_mul(ncomp,Int64(8)))
            catch err
                err isa InterruptException && rethrow()
                return false
            end
            _binary_remaining(io)<rowbytes && return false
            append!(buffer,read(io,rowbytes))
        end
        return true
    end
    rowbytes=try
        Base.checked_mul(Int64(nentries),
            Base.checked_add(Int64(4),Base.checked_mul(ncomp,Int64(8))))
    catch err
        err isa InterruptException && rethrow()
        return false
    end
    _binary_remaining(io)<rowbytes && return false
    append!(buffer,read(io,rowbytes))
    return true
end

# Verify the "\n$End<name>" terminator after a binary row payload, appending
# the consumed bytes to `buffer` so a failed check still permits verbatim
# rebuild. On success the terminator bytes are dropped from `buffer` and the
# stream is positioned after the terminator's newline.
function _verify_binary_terminator(io,buffer::Vector{UInt8},name::AbstractString)
    needle=codeunits("\$End"*name); mark=length(buffer)
    _binary_remaining(io)<1 && return false
    push!(buffer,read(io,UInt8))
    buffer[end]!=UInt8('\n') && return false
    for i in 1:length(needle)
        _binary_remaining(io)<1 && return false
        push!(buffer,read(io,UInt8))
        buffer[end]!=needle[i] && return false
    end
    if _binary_remaining(io)>=1
        push!(buffer,read(io,UInt8))
        buffer[end]==UInt8('\r') && _binary_remaining(io)>=1 &&
            push!(buffer,read(io,UInt8))
        buffer[end]!=UInt8('\n') && return false
    end
    resize!(buffer,mark)
    return true
end

# Capture a view-data section inside a binary file. Gmsh keeps the header
# lines ASCII and stores rows as binary records, so a well-framed section is
# parsed later once node/element tag maps exist; anything else degrades to
# verbatim preservation.
function _capture_binary_data_section(io,name::AbstractString,swap::Bool,
                                      anchor::Int32)
    lines=String[]
    header=_binary_data_header(io,name,lines)
    header===nothing && return MshAncillarySection(
        name,true,_verbatim_binary_rest(io,name,lines,UInt8[]),anchor)
    ncomp,nentries=header
    buffer=UInt8[]
    framed=_capture_binary_data_rows!(io,buffer,name,swap,ncomp,nentries) &&
           _verify_binary_terminator(io,buffer,name)
    framed || return MshAncillarySection(
        name,true,_verbatim_binary_rest(io,name,lines,buffer),anchor)
    return _PendingDataSection(name,lines,buffer,swap,true,anchor)
end

function _section_count(io,context::AbstractString,maximum::Int)
    fields=_msh_fields(io,context)
    length(fields)==1 || throw(ArgumentError(
        "read_mixed_msh: malformed $context count"))
    n=_msh_int(fields[1],context)
    0<=n<=maximum || throw(ArgumentError(
        "read_mixed_msh: $context count $n exceeds allowed range 0:$maximum"))
    return n
end

function _read_mixed_stream(io,limits::_MixedReadLimits,tessella_extensions::Bool,
                            source_identities=nothing,factory_context=nothing;
                            options...)
    part(begun)=_read_mixed_part(io,limits,tessella_extensions,source_identities,
                                 factory_context;begun,options...)
    acc,version,seen_nodes,seen_elements,more=part(false)
    (seen_nodes||version==4.1) || throw(ArgumentError(
        "read_mixed_msh: missing \$Nodes section"))
    # Each appended view starts with its own format header. Its optional
    # copy of the mesh must describe the same tags, cells and geometry:
    # all view rows below are resolved against the first mesh.
    while more
        next,layout,mesh_again,_,more=part(true)
        any(s->s.name in ("NodeData","ElementData","ElementNodeData"),next.preserved) ||
            throw(ArgumentError("read_mixed_msh: duplicate \$MeshFormat without view data"))
        if mesh_again || !isempty(next.entities) || !isempty(next.physical_names) ||
           !isempty(next.periodic_links) || next.num_partitions>=0
            layout==version && _same_msh_content(acc,next) || throw(ArgumentError(
                "read_mixed_msh: appended view uses a different mesh"))
        end
        append!(acc.preserved,next.preserved)
    end
    return _finish_mixed_read(acc,version==4.1,source_identities;
        element_lookup_primed=version==4.1 && seen_elements,
        node_lookup_primed=version==4.1 && seen_nodes)
end

# Compare the original records before merging MSH 2 copies or renumbering.
# The mutable containers in these fields have identity-based equality.
_same_msh_content(a,b)=isequal(a,b)
_same_msh_content(a::T,b::T) where T<:Union{_MixedReadBucket,MixedEntity,MixedPeriodicLink,_Msh4ZeroGroups}=
    all(field->isequal(getfield(a,field),getfield(b,field)),fieldnames(T))
_same_msh_content(a::Dict{K,V},b::Dict{K,V}) where {K,V<:Union{_MixedReadBucket,MixedEntity}}=
    keys(a)==keys(b) && all(key->_same_msh_content(a[key],b[key]),keys(a))
_same_msh_content(a::Vector{MixedPeriodicLink},b::Vector{MixedPeriodicLink})=
    length(a)==length(b) && all(i->_same_msh_content(a[i],b[i]),eachindex(a))
_same_msh_content(a::_MixedReadAccum,b::_MixedReadAccum)=
    all(field->_same_msh_content(getfield(a,field),getfield(b,field)),
        (:x,:y,:z,:node_map,:buckets,:physical_names,:entity_physical,:entities,
         :external_node_tags,:node_entities,:node_parametric,:periodic_links,:zero_groups,
         :num_partitions,:partitioned_entities,:ghost_entities,:ghost_elements))

function _read_mixed_part(io,limits::_MixedReadLimits,tessella_extensions::Bool,
                          source_identities,factory_context;begun::Bool,
                          switch_tags::Bool=false,ignore_periodicity_msh2::Bool=false)
    # Per-cell source events only feed the native-factory certificate.
    acc=_MixedReadAccum(factory_context!==nothing,factory_context)
    version=0.0
    binary=false; swap=false; wide=true; old_partition=false
    seen_format=false; seen_names=false; seen_entities=false
    seen_nodes=false; seen_elements=false
    phase=Int32(0)  # canonical-section anchor for preserved sections
    more=false
    while begun || !eof(io)
        header=begun ? "\$MeshFormat" : strip(readline(io))
        begun=false
        isempty(header) && continue
        if header=="\$MeshFormat"
            seen_format && (more=true;break)
            (seen_names||seen_entities||seen_nodes||seen_elements) && throw(ArgumentError(
                "read_mixed_msh: \$MeshFormat must be the first MSH section"))
            seen_format=true
            fields=_msh_fields(io,"MeshFormat header")
            length(fields)==3 || throw(ArgumentError(
                "read_mixed_msh: malformed MeshFormat header"))
            version=_msh_float(fields[1],"MeshFormat version")
            # Like Gmsh, every 2.x file uses the MSH 2 record layout (2.0 and 2.1
            # keep a bare partition tag where 2.2 has a count) and every file
            # from 4.1 on the MSH 4.1 layout. MSH 4.0 has a different layout.
            if 2.0<=version<3.0
                old_partition=version<2.2
                version=2.2
            elseif 4.0<version<5.0
                version=4.1
            else
                throw(ArgumentError(
                    "read_mixed_msh: unsupported MSH version $version " *
                    "(supported: 2.0-2.2 and 4.1)"))
            end
            file_type=_msh_int(fields[2],"MeshFormat file type")
            file_type in (0,1) || throw(ArgumentError(
                "read_mixed_msh: MeshFormat file type must be 0 or 1"))
            data_size=_msh_int(fields[3],"MeshFormat data size")
            binary=file_type==1
            if binary
                data_size in (4,8) || throw(ArgumentError(
                    "read_mixed_msh: binary MeshFormat data size must be 4 or 8"))
            else
                data_size==8 || throw(ArgumentError(
                    "read_mixed_msh: only an 8-byte MeshFormat data size is supported"))
            end
            acc.session_groups=version==4.1 && source_identities!==nothing && factory_context===nothing
            factory_context===nothing || (version==4.1 && !binary) || throw(ArgumentError(
                "read_mixed_msh: native factory input requires ASCII MSH4.1"))
            wide=data_size==8
            if binary
                raw_marker=_binary_u32(io,false,"MeshFormat endianness marker")
                if raw_marker==UInt32(1)
                    swap=false
                elseif bswap(raw_marker)==UInt32(1)
                    swap=true
                else
                    throw(ArgumentError(
                        "read_mixed_msh: invalid binary endianness marker"))
                end
                _consume_binary_newline(io,"MeshFormat endianness marker")
            end
            _expect_msh_end(io,"\$EndMeshFormat")
            phase=Int32(0)
        elseif header=="\$PhysicalNames"
            seen_format || throw(ArgumentError(
                "read_mixed_msh: \$PhysicalNames appeared before \$MeshFormat"))
            seen_names=true
            _read_mixed_physical_names!(acc,io,limits,tessella_extensions)
            phase=Int32(1)
        elseif header=="\$Entities" && version==2.2
            # `Mesh.SaveTopology`. Gmsh's MSH 2.2 reader skips the section too:
            # the elements name their entities and groups.
            _skip_msh_section(io,"\$EndEntities")
        elseif header=="\$Entities"
            seen_format || throw(ArgumentError(
                "read_mixed_msh: \$Entities appeared before \$MeshFormat"))
            (seen_nodes||seen_elements) && throw(ArgumentError(
                "read_mixed_msh: \$Entities must precede nodes and elements"))
            seen_entities=true
            binary ? _read_mixed_entities_v4_binary!(acc,io,limits,swap,wide) :
                     _read_mixed_entities_v4!(acc,io,limits)
            phase=Int32(2)
        elseif header=="\$PartitionedEntities"
            factory_context===nothing || throw(ArgumentError(
                "read_mixed_msh: native factory partition history requires its own receipt"))
            version==4.1 || throw(ArgumentError(
                "read_mixed_msh: \$PartitionedEntities requires MSH v4.1"))
            seen_entities || throw(ArgumentError(
                "read_mixed_msh: \$PartitionedEntities must follow \$Entities"))
            seen_nodes && throw(ArgumentError(
                "read_mixed_msh: \$PartitionedEntities must precede \$Nodes"))
            acc.num_partitions>=0 && throw(ArgumentError(
                "read_mixed_msh: duplicate \$PartitionedEntities section"))
            binary ? _read_mixed_partitioned_entities_v4_binary!(
                         acc,io,limits,swap,wide) :
                     _read_mixed_partitioned_entities_v4!(acc,io,limits)
        elseif header=="\$Nodes" || header=="\$ParametricNodes" && version==2.2
            seen_format || throw(ArgumentError(
                "read_mixed_msh: \$Nodes appeared before \$MeshFormat"))
            seen_elements && throw(ArgumentError(
                "read_mixed_msh: \$Nodes must precede \$Elements"))
            seen_nodes=true
            if version==2.2
                parametric=header=="\$ParametricNodes"
                binary ? _read_mixed_nodes_v2_binary!(acc,io,limits,swap,parametric) :
                         _read_mixed_nodes_v2!(acc,io,limits,parametric)
            else
                binary ? _read_mixed_nodes_v4_binary!(acc,io,limits,swap,wide) :
                         _read_mixed_nodes_v4!(acc,io,limits)
            end
            phase=Int32(3)
        elseif header=="\$Elements"
            seen_nodes || throw(ArgumentError(
                "read_mixed_msh: \$Elements appeared before \$Nodes"))
            seen_elements=true
            if version==2.2
                binary ? _read_mixed_elements_v2_binary!(acc,io,limits,swap;switch_tags,old_partition) :
                         _read_mixed_elements_v2!(acc,io,limits;switch_tags,old_partition)
            else
                binary ? _read_mixed_elements_v4_binary!(acc,io,limits,swap,wide) :
                         _read_mixed_elements_v4!(acc,io,limits)
            end
            phase=Int32(4)
        elseif header=="\$Periodic"
            factory_context===nothing || throw(ArgumentError(
                "read_mixed_msh: native factory periodic history requires its own receipt"))
            seen_format || throw(ArgumentError(
                "read_mixed_msh: \$Periodic appeared before \$MeshFormat"))
            if version==2.2
                seen_elements || throw(ArgumentError(
                    "read_mixed_msh: MSH 2.2 \$Periodic must follow \$Elements"))
                # Gmsh's MSH2 reader skips the section unless
                # `Mesh.IgnorePeriodicity` (default 1) is cleared
                # (`GModel::_readMSH2`): MSH2 does not store the topology the
                # relations would need.
                ignore_periodicity_msh2 ? _skip_msh_section(io,"\$EndPeriodic") :
                    _read_mixed_periodic_v2!(acc,io,limits)
            else
                binary ? _read_mixed_periodic_v4_binary!(acc,io,limits,swap,wide) :
                         _read_mixed_periodic_v4!(acc,io,limits)
            end
            phase=Int32(5)
        elseif header=="\$GhostElements"
            factory_context===nothing || throw(ArgumentError(
                "read_mixed_msh: native factory ghost history requires its own receipt"))
            version==4.1 || throw(ArgumentError(
                "read_mixed_msh: \$GhostElements requires MSH v4.1"))
            seen_elements || throw(ArgumentError(
                "read_mixed_msh: \$GhostElements must follow \$Elements"))
            acc.seen_ghost_elements && throw(ArgumentError(
                "read_mixed_msh: duplicate \$GhostElements section"))
            acc.seen_ghost_elements=true
            binary ? _read_mixed_ghost_elements_v4_binary!(
                         acc,io,limits,swap,wide) :
                     _read_mixed_ghost_elements_v4!(acc,io,limits)
        elseif startswith(header,"\$End")
            throw(ArgumentError("read_mixed_msh: unexpected section terminator $header"))
        elseif startswith(header,"\$")
            seen_format || throw(ArgumentError(
                "read_mixed_msh: section $header appeared before \$MeshFormat"))
            factory_context===nothing || throw(ArgumentError(
                "read_mixed_msh: native factory ancillary history requires its own receipt"))
            name=header[2:end]
            _assert_ancillary_name(name,"read_mixed_msh")
            if name in ("NodeData","ElementData","ElementNodeData")
                if binary
                    # View-data sections keep an ASCII header inside binary
                    # files but store their rows in binary.
                    push!(acc.preserved,
                          _capture_binary_data_section(io,name,swap,phase))
                else
                    push!(acc.preserved,_PendingDataSection(
                        name,_capture_ascii_section(io,name),nothing,
                        false,false,phase))
                end
            elseif binary
                section=MshAncillarySection(name,true,_capture_binary_section(io,name),phase)
                # Kept in this machine's byte order and count width.
                _is_parametrizations(section) && (swap || !wide) && (section=
                    _parametrizations_section(_decode_parametrizations(section;swap,wide),
                        true,phase))
                push!(acc.preserved,section)
            else
                push!(acc.preserved,MshAncillarySection(
                    name,false,_capture_ascii_section_bytes(io,name),phase))
            end
        else
            throw(ArgumentError("read_mixed_msh: unexpected content outside a section"))
        end
    end
    seen_format || throw(ArgumentError("read_mixed_msh: missing \$MeshFormat section"))
    return acc,version,seen_nodes,seen_elements,more
end

function _unescape_mixed_name(encoded::AbstractString)
    out=IOBuffer(); i=firstindex(encoded)
    while i<=lastindex(encoded)
        c=encoded[i]
        if c=='\\'
            i=nextind(encoded,i)
            i<=lastindex(encoded) || throw(ArgumentError(
                "read_mixed_msh: trailing escape in physical name"))
            e=encoded[i]
            if e=='\\' || e=='\"'
                write(out,e)
            elseif e=='n'
                write(out,'\n')
            elseif e=='r'
                write(out,'\r')
            elseif e=='t'
                write(out,'\t')
            else
                # Gmsh itself treats backslashes literally. Preserve unknown
                # pairs so paths and names from non-Tessella writers survive.
                write(out,'\\'); write(out,e)
            end
        else
            c=='\"' && throw(ArgumentError(
                "read_mixed_msh: unescaped quote in physical name"))
            write(out,c)
        end
        i=nextind(encoded,i)
    end
    return String(take!(out))
end

function _read_mixed_physical_names!(acc,io,limits,tessella_extensions::Bool)
    n=_section_count(io,"physical-name",limits.max_physical_names)
    acc.physical_name_records=try
        Base.checked_add(acc.physical_name_records,n)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: physical-name record count overflows Int"))
    end
    acc.physical_name_records<=limits.max_physical_names || throw(ArgumentError(
        "read_mixed_msh: cumulative physical-name count exceeds max_physical_names"))
    pattern=r"^([+-]?\d+)\s+([+-]?\d+)\s+(.*)$"
    for _ in 1:n
        line=_msh_line(io,"PhysicalNames record")
        isvalid(line) || throw(ArgumentError(
            "read_mixed_msh: physical-name record is not valid UTF-8"))
        line_limit=limits.max_name_bytes>typemax(Int)-128 ? typemax(Int) :
                   limits.max_name_bytes+128
        ncodeunits(line)<=line_limit || throw(ArgumentError(
            "read_mixed_msh: physical-name record exceeds max_name_bytes"))
        record=match(pattern,line)
        record===nothing && throw(ArgumentError(
            "read_mixed_msh: malformed physical-name record"))
        dim=_msh_int(record.captures[1],"physical-name dimension")
        tag=_msh_int(record.captures[2],"physical-name tag")
        0<=dim<=3 || throw(ArgumentError(
            "read_mixed_msh: physical-name dimension $dim is outside 0:3"))
        (1<=tag<=typemax(Int32) || (tag==0 && acc.session_groups)) || throw(ArgumentError(
            "read_mixed_msh: physical-name tag must be positive and fit Int32"))
        key=(dim,tag)
        quoted=strip(record.captures[3])
        ncodeunits(quoted)>=2 && first(quoted)=='\"' && last(quoted)=='\"' ||
            throw(ArgumentError("read_mixed_msh: malformed quoted physical name"))
        encoded=ncodeunits(quoted)==2 ? "" :
            SubString(quoted,nextind(quoted,firstindex(quoted)),
                      prevind(quoted,lastindex(quoted)))
        name=tessella_extensions ? _unescape_mixed_name(encoded) : String(encoded)
        !tessella_extensions && occursin('\"',name) && throw(ArgumentError(
            "read_mixed_msh: unescaped quote in physical name"))
        ncodeunits(name)<=limits.max_name_bytes || throw(ArgumentError(
            "read_mixed_msh: physical name exceeds max_name_bytes"))
        occursin('\0',name) && throw(ArgumentError(
            "read_mixed_msh: physical name contains a NUL byte"))
        names=tag==0 ? _msh4_zero_groups!(acc).names : acc.physical_names
        if haskey(names,key)
            names[key]==name || throw(ArgumentError(
                "read_mixed_msh: conflicting physical names for ($dim,$tag)"))
        else
            names[key]=name
        end
    end
    _expect_msh_end(io,"\$EndPhysicalNames")
end

function _mixed_v4_entity_link!(boundaries,embedded_curves,entities,
                                dim::Int,entity_tag::Int,raw_tag::Int,
                                max_curve_tag::Int)
    if raw_tag==0
        dim==1 && haskey(entities,(0,0)) || throw(ArgumentError(
            "read_mixed_msh: zero boundary requires an explicitly declared Point0"))
        push!(boundaries,Int32(0))
        return nothing
    end
    magnitude=try
        abs(raw_tag)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError(
            "read_mixed_msh: entity boundary tag overflows Int"))
    end
    magnitude<=typemax(Int32) || throw(ArgumentError(
        "read_mixed_msh: entity boundary tag does not fit Int32"))

    # Gmsh 4.15.2 appends `maxCurveTag + embeddedCurveTag` to a surface's
    # signed boundary list. Its ASCII reader decodes this temporary extension;
    # Tessella also decodes the identical record emitted in binary files.
    if dim==2 && max_curve_tag>0 && magnitude>max_curve_tag
        embedded_tag=magnitude-max_curve_tag
        haskey(entities,(1,embedded_tag)) || throw(ArgumentError(
            "read_mixed_msh: Surface[$entity_tag] references undeclared " *
            "Gmsh-encoded embedded Curve[$embedded_tag]"))
        embedded=Int32(embedded_tag)
        embedded in embedded_curves && throw(ArgumentError(
            "read_mixed_msh: Surface[$entity_tag] repeats embedded Curve[$embedded]"))
        push!(embedded_curves,embedded)
    else
        haskey(entities,(dim-1,magnitude)) || throw(ArgumentError(
            "read_mixed_msh: entity ($dim,$entity_tag) references undeclared boundary entity"))
        push!(boundaries,Int32(raw_tag))
    end
    return nothing
end

# Largest curve tag among `entities`: the offset Gmsh's MSH4 writer adds to an
# embedded curve listed among a surface's boundaries. Curves precede surfaces
# in every entity section, so it is taken once per section, not per surface
# (that made reading 16000 surfaces quadratic: 3.2 s).
_msh4_max_curve_tag(entities)=maximum((key[2] for key in keys(entities) if key[1]==1);init=0)

function _read_mixed_entities_v4!(acc,io,limits)
    reader=_MshTokenReader(io)
    counts=ntuple(4) do _
        _msh_int(_msh_token!(reader,"Entities header"),"Entities header")
    end
    all(>=(0),counts) || throw(ArgumentError(
        "read_mixed_msh: negative v4 entity count"))
    total=0
    for count in counts
        total=try Base.checked_add(total,count) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("read_mixed_msh: v4 entity count overflows Int"))
        end
    end
    existing=try Base.checked_add(length(acc.entities),length(acc.implicit_entities)) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: cumulative v4 entity count overflows Int"))
    end
    cumulative=try Base.checked_add(existing,total) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: cumulative v4 entity count overflows Int"))
    end
    cumulative<=limits.max_entities || throw(ArgumentError(
        "read_mixed_msh: cumulative v4 entity count $cumulative exceeds " *
        "max_entities=$(limits.max_entities)"))
    for dim in 0:3
        max_curve_tag=dim==2 ? _msh4_max_curve_tag(acc.entities) : 0
        for _ in 1:counts[dim+1]
            tag=_msh_int(_msh_token!(reader,"dimension-$dim entity"),"entity tag")
            0<=tag<=typemax(Int32) || throw(ArgumentError(
                "read_mixed_msh: entity tags must be non-negative and fit Int32"))
            key=(dim,tag); haskey(acc.entities,key) && throw(ArgumentError(
                "read_mixed_msh: duplicate entity ($dim,$tag)"))
            ncoordinates=dim==0 ? 3 : 6
            box=ntuple(ncoordinates) do _
                _msh_float(_msh_token!(reader,"entity bounds"),"entity bounds")
            end
            if dim>0
                all(box[i]<=box[i+3] for i in 1:3) || throw(ArgumentError(
                    "read_mixed_msh: entity ($dim,$tag) has reversed bounds"))
            end
            nphysical=_msh_int(
                _msh_token!(reader,"entity physical-tag count"),
                "entity physical-tag count")
            nphysical>=0 || throw(ArgumentError(
                "read_mixed_msh: negative physical-tag count on entity ($dim,$tag)"))
            physical_tags=Int32[]
            for i in 1:nphysical
                value=_msh_int(
                    _msh_token!(reader,"entity physical tag"),"entity physical tag")
                if value==0 && acc.session_groups
                    get!(_msh4_zero_groups!(acc).positions,key,i)
                    continue
                end
                1<=abs(value)<=typemax(Int32) || throw(ArgumentError(
                    "read_mixed_msh: entity physical tag must be nonzero and fit Int32"))
                push!(physical_tags,Int32(value))
            end
            boundaries=Int32[]
            embedded_curves=Int32[]
            if dim>0
                nboundary=_msh_int(
                    _msh_token!(reader,"entity boundary count"),
                    "entity boundary count")
                nboundary>=0 || throw(ArgumentError(
                    "read_mixed_msh: negative boundary count on entity ($dim,$tag)"))
                for _ in 1:nboundary
                    boundary=_msh_int(
                        _msh_token!(reader,"entity boundary tag"),"entity boundary tag")
                    _mixed_v4_entity_link!(
                        boundaries,embedded_curves,acc.entities,
                        dim,tag,boundary,max_curve_tag)
                end
            end
            record=MixedEntity(tag==0 || any(iszero,boundaries) ? _NATIVE_MIXED_ENTITY : nothing,dim,tag,box;
                               physical_tags=physical_tags,boundaries=boundaries,
                               embedded_curves=embedded_curves)
            acc.entities[key]=record
            acc.entity_physical[key]=isempty(physical_tags) ? Int32(0) : abs(first(physical_tags))
        end
    end
    _expect_msh_token_end!(reader,"\$EndEntities")
end

function _read_mixed_entities_v4_binary!(acc,io,limits,swap::Bool,wide::Bool)
    counts=ntuple(4) do dim
        raw=_binary_size_t(io,swap,wide,"v4 binary Entities header")
        _binary_count(raw,limits.max_entities,"dimension-$(dim-1) entity")
    end
    total=0
    for count in counts
        total=try Base.checked_add(total,count) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("read_mixed_msh: v4 entity count overflows Int"))
        end
    end
    existing=try Base.checked_add(length(acc.entities),length(acc.implicit_entities)) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: cumulative v4 entity count overflows Int"))
    end
    cumulative=try Base.checked_add(existing,total) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: cumulative v4 entity count overflows Int"))
    end
    cumulative<=limits.max_entities || throw(ArgumentError(
        "read_mixed_msh: cumulative v4 entity count $cumulative exceeds " *
        "max_entities=$(limits.max_entities)"))

    for dim in 0:3
        max_curve_tag=dim==2 ? _msh4_max_curve_tag(acc.entities) : 0
        for _ in 1:counts[dim+1]
            tag=Int(_binary_i32(io,swap,"dimension-$dim entity tag"))
            0<=tag<=typemax(Int32) || throw(ArgumentError(
                "read_mixed_msh: entity tags must be non-negative and fit Int32"))
            key=(dim,tag)
            haskey(acc.entities,key) && throw(ArgumentError(
                "read_mixed_msh: duplicate entity ($dim,$tag)"))
            ncoordinates=dim==0 ? 3 : 6
            coordinates=_binary_f64_vector(
                io,ncoordinates,swap,"dimension-$dim entity bounds")
            box=Tuple(coordinates)
            if dim>0
                all(box[i]<=box[i+3] for i in 1:3) || throw(ArgumentError(
                    "read_mixed_msh: entity ($dim,$tag) has reversed bounds"))
            end
            nphysical=_binary_count(
                _binary_size_t(io,swap,wide,"entity physical-tag count"),
                typemax(Int),"entity physical-tag")
            physical_tags=_binary_i32_vector(
                io,nphysical,swap,"entity physical tags")
            _msh4_binary_physicals!(acc,key,physical_tags)
            boundaries=Int32[]
            embedded_curves=Int32[]
            if dim>0
                nboundary=_binary_count(
                    _binary_size_t(io,swap,wide,"entity boundary count"),
                    typemax(Int),"entity boundary")
                boundaries=_binary_i32_vector(
                    io,nboundary,swap,"entity boundary tags")
                encoded_boundaries=boundaries
                boundaries=Int32[]
                @inbounds for boundary in encoded_boundaries
                    _mixed_v4_entity_link!(
                        boundaries,embedded_curves,acc.entities,
                        dim,tag,Int(boundary),max_curve_tag)
                end
            end
            record=MixedEntity(tag==0 || any(iszero,boundaries) ? _NATIVE_MIXED_ENTITY : nothing,dim,tag,box;
                               physical_tags=physical_tags,boundaries=boundaries,
                               embedded_curves=embedded_curves)
            acc.entities[key]=record
            acc.entity_physical[key]=isempty(physical_tags) ? Int32(0) :
                                     abs(first(physical_tags))
        end
    end
    _consume_binary_newline(io,"Entities section")
    _expect_msh_end(io,"\$EndEntities")
    return nothing
end

# $PartitionedEntities entity records carry the same fields as $Entities
# records plus a (parentDim, parentTag) link and a partition-membership list
# between the tag and the coordinates.
function _read_mixed_partitioned_entities_v4!(acc,io,limits)
    reader=_MshTokenReader(io)
    num_partitions=_msh_int(
        _msh_token!(reader,"PartitionedEntities header"),
        "partitioned-entities partition count")
    num_partitions>=0 || throw(ArgumentError(
        "read_mixed_msh: negative partition count"))
    num_partitions<=typemax(Int32) || throw(ArgumentError(
        "read_mixed_msh: partition count exceeds Int32"))
    acc.num_partitions=Int(num_partitions)
    nghost=_msh_int(_msh_token!(reader,"ghost-entity count"),
                    "ghost-entity count")
    nghost>=0 || throw(ArgumentError(
        "read_mixed_msh: negative ghost-entity count"))
    nghost<=limits.max_entities || throw(ArgumentError(
        "read_mixed_msh: ghost-entity count exceeds max_entities"))
    for _ in 1:nghost
        tag=_msh_int(_msh_token!(reader,"ghost entity"),"ghost entity tag")
        partition=_msh_int(_msh_token!(reader,"ghost entity"),
                           "ghost entity partition")
        1<=tag<=typemax(Int32) || throw(ArgumentError(
            "read_mixed_msh: ghost entity tags must be positive and fit Int32"))
        1<=partition<=num_partitions || throw(ArgumentError(
            "read_mixed_msh: ghost entity partition $partition is outside " *
            "1:$num_partitions"))
        push!(acc.ghost_entities,(Int32(tag),Int32(partition)))
    end
    counts=ntuple(4) do _
        _msh_int(_msh_token!(reader,"PartitionedEntities header"),
                 "partitioned-entity count")
    end
    all(>=(0),counts) || throw(ArgumentError(
        "read_mixed_msh: negative partitioned-entity count"))
    total=0
    for count in counts
        total=try Base.checked_add(total,count) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "read_mixed_msh: partitioned-entity count overflows Int"))
        end
    end
    existing=try Base.checked_add(
        length(acc.entities),length(acc.partitioned_entities)) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: cumulative v4 entity count overflows Int"))
    end
    cumulative=try Base.checked_add(existing,total) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: cumulative v4 entity count overflows Int"))
    end
    cumulative<=limits.max_entities || throw(ArgumentError(
        "read_mixed_msh: cumulative v4 entity count $cumulative exceeds " *
        "max_entities=$(limits.max_entities)"))
    for dim in 0:3
        max_curve_tag=dim==2 ? _msh4_max_curve_tag(acc.partitioned_entities) : 0
        for _ in 1:counts[dim+1]
            _read_partitioned_entity_ascii!(acc,reader,dim,num_partitions,max_curve_tag)
        end
    end
    _expect_msh_token_end!(reader,"\$EndPartitionedEntities")
    return nothing
end

# Room for `count` values announced by an ASCII header. The values are read
# one token at a time, so storage grows with what the file really holds; a
# header that only claims billions of values fails at the end of the file
# without reserving gigabytes first.
@inline _ascii_reserve(::Type{T},count::Int) where {T}=sizehint!(T[],min(count,4096))

function _read_partitioned_entity_ascii!(acc,reader,dim::Int,num_partitions::Int,
                                         max_curve_tag::Int)
    tag=_msh_int(_msh_token!(reader,"dimension-$dim partitioned entity"),
                 "partitioned entity tag")
    1<=tag<=typemax(Int32) || throw(ArgumentError(
        "read_mixed_msh: partitioned entity tags must be positive and fit Int32"))
    key=(dim,tag)
    (haskey(acc.partitioned_entities,key) || haskey(acc.entities,key)) &&
        throw(ArgumentError(
            "read_mixed_msh: duplicate partitioned entity ($dim,$tag)"))
    parent_dim=_msh_int(_msh_token!(reader,"partitioned entity parent"),
                        "partitioned entity parent dimension")
    0<=parent_dim<=3 || throw(ArgumentError(
        "read_mixed_msh: partitioned entity ($dim,$tag) has parent " *
        "dimension $parent_dim outside 0:3"))
    parent_tag=_msh_int(_msh_token!(reader,"partitioned entity parent"),
                        "partitioned entity parent tag")
    1<=parent_tag<=typemax(Int32) || throw(ArgumentError(
        "read_mixed_msh: partitioned entity parent tags must be positive " *
        "and fit Int32"))
    npartitions=_msh_int(
        _msh_token!(reader,"partitioned entity partition count"),
        "partitioned entity partition count")
    1<=npartitions<=num_partitions || throw(ArgumentError(
        "read_mixed_msh: partitioned entity ($dim,$tag) partition count " *
        "$npartitions is outside 1:$num_partitions"))
    partitions=_ascii_reserve(Int32,npartitions)
    for i in 1:npartitions
        partition=_msh_int(_msh_token!(reader,"partitioned entity partition"),
                           "partitioned entity partition")
        1<=partition<=num_partitions || throw(ArgumentError(
            "read_mixed_msh: partitioned entity ($dim,$tag) partition " *
            "$partition is outside 1:$num_partitions"))
        push!(partitions,Int32(partition))
    end
    ncoordinates=dim==0 ? 3 : 6
    box=ntuple(ncoordinates) do _
        _msh_float(_msh_token!(reader,"partitioned entity bounds"),
                   "partitioned entity bounds")
    end
    if dim>0
        all(box[i]<=box[i+3] for i in 1:3) || throw(ArgumentError(
            "read_mixed_msh: partitioned entity ($dim,$tag) has reversed bounds"))
    end
    nphysical=_msh_int(
        _msh_token!(reader,"partitioned entity physical-tag count"),
        "partitioned entity physical-tag count")
    nphysical>=0 || throw(ArgumentError(
        "read_mixed_msh: negative physical-tag count on partitioned entity " *
        "($dim,$tag)"))
    physical_tags=Int32[]
    for i in 1:nphysical
        value=_msh_int(_msh_token!(reader,"partitioned entity physical tag"),
                       "partitioned entity physical tag")
        if value==0 && acc.session_groups
            get!(_msh4_zero_groups!(acc).positions,key,i)
            continue
        end
        1<=abs(value)<=typemax(Int32) || throw(ArgumentError(
            "read_mixed_msh: partitioned entity physical tags must be " *
            "nonzero and fit Int32"))
        push!(physical_tags,Int32(value))
    end
    boundaries=Int32[]
    embedded_curves=Int32[]
    if dim>0
        nboundary=_msh_int(
            _msh_token!(reader,"partitioned entity boundary count"),
            "partitioned entity boundary count")
        nboundary>=0 || throw(ArgumentError(
            "read_mixed_msh: negative boundary count on partitioned entity " *
            "($dim,$tag)"))
        for _ in 1:nboundary
            boundary=_msh_int(
                _msh_token!(reader,"partitioned entity boundary tag"),
                "partitioned entity boundary tag")
            _mixed_v4_entity_link!(
                boundaries,embedded_curves,acc.partitioned_entities,
                dim,tag,boundary,max_curve_tag)
        end
    end
    acc.partitioned_entities[key]=MixedEntity(
        dim,tag,box;physical_tags=physical_tags,boundaries=boundaries,
        embedded_curves=embedded_curves,partitions=partitions,
        parent=(parent_dim,parent_tag))
    acc.entity_physical[key]=isempty(physical_tags) ? Int32(0) :
                             abs(first(physical_tags))
    return nothing
end

function _read_mixed_partitioned_entities_v4_binary!(acc,io,limits,
                                                   swap::Bool,wide::Bool)
    num_partitions=_binary_count(
        _binary_size_t(io,swap,wide,"binary PartitionedEntities header"),
        Int(typemax(Int32)),"partitioned-entities partition count")
    acc.num_partitions=num_partitions
    nghost=_binary_count(
        _binary_size_t(io,swap,wide,"binary ghost-entity count"),
        limits.max_entities,"ghost entity")
    for _ in 1:nghost
        tag=Int(_binary_i32(io,swap,"ghost entity tag"))
        partition=Int(_binary_i32(io,swap,"ghost entity partition"))
        tag>=1 || throw(ArgumentError(
            "read_mixed_msh: ghost entity tags must be positive"))
        1<=partition<=num_partitions || throw(ArgumentError(
            "read_mixed_msh: ghost entity partition $partition is outside " *
            "1:$num_partitions"))
        push!(acc.ghost_entities,(Int32(tag),Int32(partition)))
    end
    counts=ntuple(4) do dim
        _binary_count(
            _binary_size_t(io,swap,wide,"binary PartitionedEntities header"),
            limits.max_entities,"dimension-$(dim-1) partitioned entity")
    end
    total=0
    for count in counts
        total=try Base.checked_add(total,count) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "read_mixed_msh: partitioned-entity count overflows Int"))
        end
    end
    existing=try Base.checked_add(
        length(acc.entities),length(acc.partitioned_entities)) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: cumulative v4 entity count overflows Int"))
    end
    cumulative=try Base.checked_add(existing,total) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: cumulative v4 entity count overflows Int"))
    end
    cumulative<=limits.max_entities || throw(ArgumentError(
        "read_mixed_msh: cumulative v4 entity count $cumulative exceeds " *
        "max_entities=$(limits.max_entities)"))
    for dim in 0:3
        max_curve_tag=dim==2 ? _msh4_max_curve_tag(acc.partitioned_entities) : 0
        for _ in 1:counts[dim+1]
            _read_partitioned_entity_binary!(acc,io,dim,num_partitions,swap,wide,
                                             max_curve_tag)
        end
    end
    _consume_binary_newline(io,"PartitionedEntities section")
    _expect_msh_end(io,"\$EndPartitionedEntities")
    return nothing
end

function _read_partitioned_entity_binary!(acc,io,dim::Int,num_partitions::Int,
                                          swap::Bool,wide::Bool,max_curve_tag::Int)
    tag=Int(_binary_i32(io,swap,"dimension-$dim partitioned entity tag"))
    tag>=1 || throw(ArgumentError(
        "read_mixed_msh: partitioned entity tags must be positive"))
    key=(dim,tag)
    (haskey(acc.partitioned_entities,key) || haskey(acc.entities,key)) &&
        throw(ArgumentError(
            "read_mixed_msh: duplicate partitioned entity ($dim,$tag)"))
    parent_dim=Int(_binary_i32(io,swap,"partitioned entity parent dimension"))
    0<=parent_dim<=3 || throw(ArgumentError(
        "read_mixed_msh: partitioned entity ($dim,$tag) has parent " *
        "dimension $parent_dim outside 0:3"))
    parent_tag=Int(_binary_i32(io,swap,"partitioned entity parent tag"))
    parent_tag>=1 || throw(ArgumentError(
        "read_mixed_msh: partitioned entity parent tags must be positive"))
    npartitions=_binary_count(
        _binary_size_t(io,swap,wide,"partitioned entity partition count"),
        num_partitions,"partitioned entity partition")
    npartitions>=1 || throw(ArgumentError(
        "read_mixed_msh: partitioned entity ($dim,$tag) carries no " *
        "partition memberships"))
    partitions=_binary_i32_vector(io,npartitions,swap,
                                  "partitioned entity partitions")
    @inbounds for partition in partitions
        1<=partition<=num_partitions || throw(ArgumentError(
            "read_mixed_msh: partitioned entity ($dim,$tag) partition " *
            "$partition is outside 1:$num_partitions"))
    end
    ncoordinates=dim==0 ? 3 : 6
    coordinates=_binary_f64_vector(
        io,ncoordinates,swap,"dimension-$dim partitioned entity bounds")
    box=Tuple(coordinates)
    if dim>0
        all(box[i]<=box[i+3] for i in 1:3) || throw(ArgumentError(
            "read_mixed_msh: partitioned entity ($dim,$tag) has reversed bounds"))
    end
    nphysical=_binary_count(
        _binary_size_t(io,swap,wide,"partitioned entity physical-tag count"),
        typemax(Int),"partitioned entity physical-tag")
    physical_tags=_binary_i32_vector(
        io,nphysical,swap,"partitioned entity physical tags")
    _msh4_binary_physicals!(acc,key,physical_tags)
    boundaries=Int32[]
    embedded_curves=Int32[]
    if dim>0
        nboundary=_binary_count(
            _binary_size_t(io,swap,wide,"partitioned entity boundary count"),
            typemax(Int),"partitioned entity boundary")
        encoded=_binary_i32_vector(
            io,nboundary,swap,"partitioned entity boundary tags")
        @inbounds for boundary in encoded
            _mixed_v4_entity_link!(
                boundaries,embedded_curves,acc.partitioned_entities,
                dim,tag,Int(boundary),max_curve_tag)
        end
    end
    acc.partitioned_entities[key]=MixedEntity(
        dim,tag,box;physical_tags=physical_tags,boundaries=boundaries,
        embedded_curves=embedded_curves,partitions=partitions,
        parent=(parent_dim,parent_tag))
    acc.entity_physical[key]=isempty(physical_tags) ? Int32(0) :
                             abs(first(physical_tags))
    return nothing
end

# $GhostElements rows carry the element's external tag, the partition where it
# is a ghost, and the partitions that own it; the external tag resolves to a
# flat internal element index in _finish_mixed_read.
function _read_mixed_ghost_elements_v4!(acc,io,limits)
    reader=_MshTokenReader(io)
    count=_msh_int(_msh_token!(reader,"GhostElements header"),
                   "ghost-element count")
    count>=0 || throw(ArgumentError(
        "read_mixed_msh: negative ghost-element count"))
    count<=limits.max_elements || throw(ArgumentError(
        "read_mixed_msh: ghost-element count exceeds max_elements"))
    for _ in 1:count
        tag=_msh_size_t(_msh_token!(reader,"ghost element"),
                        "ghost element tag")
        tag>0 || throw(ArgumentError(
            "read_mixed_msh: ghost element tags must be positive"))
        partition=_msh_int(_msh_token!(reader,"ghost element"),
                           "ghost element partition")
        1<=partition<=typemax(Int32) || throw(ArgumentError(
            "read_mixed_msh: ghost element partitions must be positive and " *
            "fit Int32"))
        nghost=_msh_int(_msh_token!(reader,"ghost element owner count"),
                        "ghost element owner count")
        1<=nghost<=typemax(Int32) || throw(ArgumentError(
            "read_mixed_msh: ghost element owner count is outside " *
            "1:$(typemax(Int32))"))
        owners=_ascii_reserve(Int32,nghost)
        for i in 1:nghost
            owner=_msh_int(_msh_token!(reader,"ghost element owner"),
                           "ghost element owner partition")
            1<=owner<=typemax(Int32) || throw(ArgumentError(
                "read_mixed_msh: ghost element owner partitions must be " *
                "positive and fit Int32"))
            push!(owners,Int32(owner))
        end
        push!(acc.ghost_elements,(tag,Int32(partition),owners))
    end
    _expect_msh_token_end!(reader,"\$EndGhostElements")
    return nothing
end

function _read_mixed_ghost_elements_v4_binary!(acc,io,limits,
                                             swap::Bool,wide::Bool)
    count=_binary_count(
        _binary_size_t(io,swap,wide,"binary GhostElements header"),
        limits.max_elements,"ghost element")
    for _ in 1:count
        tag=_binary_size_t(io,swap,wide,"ghost element tag")
        tag>0 || throw(ArgumentError(
            "read_mixed_msh: ghost element tags must be positive"))
        partition=_binary_i32(io,swap,"ghost element partition")
        partition>=1 || throw(ArgumentError(
            "read_mixed_msh: ghost element partitions must be positive"))
        nghost=_binary_count(
            _binary_size_t(io,swap,wide,"ghost element owner count"),
            Int(typemax(Int32)),"ghost element owner")
        nghost>=1 || throw(ArgumentError(
            "read_mixed_msh: ghost element owner count must be positive"))
        owners=_binary_i32_vector(io,nghost,swap,"ghost element owners")
        @inbounds for owner in owners
            owner>=1 || throw(ArgumentError(
                "read_mixed_msh: ghost element owner partitions must be positive"))
        end
        push!(acc.ghost_elements,(tag,partition,owners))
    end
    _consume_binary_newline(io,"GhostElements section")
    _expect_msh_end(io,"\$EndGhostElements")
    return nothing
end

# Under `Mesh.SaveParametric` the section is `$ParametricNodes`, and a record goes
# on with the entity of its node and the parameters the node has there.
function _msh2_node_parameter!(acc,dim::Integer,entity::Integer,read_value)
    0<=dim<=3 || throw(ArgumentError(
        "read_mixed_msh: v2 node entity dimension must be in 0:3"))
    typemin(Int32)<=entity<=typemax(Int32) || throw(ArgumentError(
        "read_mixed_msh: v2 node entity tag exceeds Int32"))
    push!(acc.node_entities,(Int(dim),Int32(entity)))
    push!(acc.node_parametric,dim==1 ? NodeParameter(read_value(1)) :
        dim==2 ? NodeParameter(read_value(1),read_value(2)) : nothing)
    return nothing
end

function _read_mixed_nodes_v2!(acc,io,limits,parametric::Bool)
    remaining=limits.max_nodes-length(acc.x)
    count=_section_count(io,"v2 node",remaining)
    for _ in 1:count
        fields=_msh_fields(io,"v2 node record")
        if parametric
            length(fields)>=6 || throw(ArgumentError(
                "read_mixed_msh: v2 parametric node records require at least 6 fields"))
            dim=_msh_int(fields[5],"v2 node entity dimension")
            length(fields)==6+(dim in (1,2) ? dim : 0) || throw(ArgumentError(
                "read_mixed_msh: v2 parametric node record has the wrong number of parameters"))
            _msh2_node_parameter!(acc,dim,_msh_int(fields[6],"v2 node entity"),
                k->_msh_float(fields[6+k],"node parameter"))
        else
            length(fields)==4 || throw(ArgumentError(
                "read_mixed_msh: v2 node records require exactly 4 fields"))
        end
        tag=_msh_size_t(fields[1],"v2 node tag")
        tag>0 || throw(ArgumentError("read_mixed_msh: node tags must be positive"))
        haskey(acc.node_map,tag) && throw(ArgumentError(
            "read_mixed_msh: duplicate node tag $tag"))
        push!(acc.x,_msh_float(fields[2],"node coordinate"))
        push!(acc.y,_msh_float(fields[3],"node coordinate"))
        push!(acc.z,_msh_float(fields[4],"node coordinate"))
        acc.node_map[tag]=Int32(length(acc.x))
    end
    _expect_msh_end(io,parametric ? "\$EndParametricNodes" : "\$EndNodes")
end

function _read_mixed_nodes_v2_binary!(acc,io,limits,swap::Bool,parametric::Bool)
    remaining=limits.max_nodes-length(acc.x)
    count=_section_count(io,"v2 node",remaining)
    record_bytes=(parametric ? 3 : 1)*sizeof(Int32)+3sizeof(Float64)
    _binary_available(io,_binary_bytes(count,record_bytes,"v2 binary Nodes"),
                      "v2 binary Nodes")
    target=try Base.checked_add(length(acc.x),count) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: cumulative v2 node count overflows Int"))
    end
    sizehint!(acc.x,target); sizehint!(acc.y,target); sizehint!(acc.z,target)
    sizehint!(acc.node_map,target)
    for _ in 1:count
        signed_tag=_binary_i32_unchecked(io,swap)
        signed_tag>0 || throw(ArgumentError(
            "read_mixed_msh: node tags must be positive"))
        tag=UInt64(signed_tag)
        haskey(acc.node_map,tag) && throw(ArgumentError(
            "read_mixed_msh: duplicate node tag $tag"))
        push!(acc.x,_binary_f64_unchecked(io,swap,"node coordinate"))
        push!(acc.y,_binary_f64_unchecked(io,swap,"node coordinate"))
        push!(acc.z,_binary_f64_unchecked(io,swap,"node coordinate"))
        acc.node_map[tag]=Int32(length(acc.x))
        if parametric
            dim=_binary_i32_unchecked(io,swap);entity=_binary_i32_unchecked(io,swap)
            dim in (1,2) && _binary_available(io,dim*sizeof(Float64),"v2 binary Nodes")
            _msh2_node_parameter!(acc,dim,entity,
                _->_binary_f64_unchecked(io,swap,"node parameter"))
        end
    end
    _consume_binary_newline(io,"Nodes section")
    _expect_msh_end(io,parametric ? "\$EndParametricNodes" : "\$EndNodes")
    return nothing
end

# Ghost entities have the dimension of the parts. An entity of another dimension
# can carry the same tag.
_mixed_ghost_dimension(entities,parts)=
    maximum(first,keys(isempty(parts) ? entities : parts);init=0)

# A file of one part (`Mesh.PartitionSplitMeshFiles`) keeps its ghost elements in
# the blocks of a ghost entity, which only `$PartitionedEntities` declares.
function _mixed_ghost_entity!(acc,dim::Int,tag::Int,limits)
    any(ghost->Int(first(ghost))==tag,acc.ghost_entities) || return false
    dim==_mixed_ghost_dimension(acc.entities,acc.partitioned_entities) || return false
    _ensure_mixed_implicit_entity!(acc,dim,tag,limits)
    return true
end

function _declare_mixed_ghost_entities!(acc,coords,blocks,block_entities)
    isempty(acc.ghost_entities) && return nothing
    ghosts=Set{Int32}(tag for (tag,_) in acc.ghost_entities)
    dimension=_mixed_ghost_dimension(acc.entities,acc.partitioned_entities)
    boxes=Dict{Tuple{Int,Int},NTuple{6,Float64}}()
    for (block,owners) in zip(blocks,block_entities)
        dim=_block_dim(block)
        dim==dimension || continue
        for (cell,tag) in enumerate(owners)
            tag in ghosts || continue
            key=(dim,Int(tag))
            (haskey(acc.entities,key) || haskey(acc.partitioned_entities,key)) && continue
            box=get(boxes,key,(Inf,Inf,Inf,-Inf,-Inf,-Inf))
            for position in 1:_cell_arity(block,cell)
                node=_cell_node(block,cell,position)
                x,y,z=coords[1,node],coords[2,node],coords[3,node]
                box=(min(box[1],x),min(box[2],y),min(box[3],z),
                     max(box[4],x),max(box[5],y),max(box[6],z))
            end
            boxes[key]=box
        end
    end
    for (key,box) in boxes
        acc.entities[key]=MixedEntity(key[1],key[2],box)
    end
    return nothing
end

function _ensure_mixed_implicit_entity!(acc,dim::Int,tag::Int,limits)
    key=(dim,tag)
    (haskey(acc.entities,key) || haskey(acc.partitioned_entities,key) ||
     key in acc.implicit_entities) && return nothing
    length(acc.entities)+length(acc.implicit_entities)<limits.max_entities || throw(ArgumentError(
        "read_mixed_msh: implicit entity count exceeds max_entities=$(limits.max_entities)"))
    acc.entity_physical[key]=Int32(0)
    push!(acc.implicit_entities,key)
    return nothing
end

function _read_mixed_nodes_v4!(acc,io,limits)
    reader=_MshTokenReader(io)
    nblocks=_msh_int(
        _msh_token!(reader,"v4 Nodes header"),"v4 node-block count")
    count=_msh_int(
        _msh_token!(reader,"v4 Nodes header"),"v4 node count")
    declared_min=_msh_size_t(
        _msh_token!(reader,"v4 Nodes header"),"v4 node tag range")
    declared_max=_msh_size_t(
        _msh_token!(reader,"v4 Nodes header"),"v4 node tag range")
    nblocks>=0 || throw(ArgumentError(
        "read_mixed_msh: negative v4 node-block count"))
    count>=0 || throw(ArgumentError("read_mixed_msh: negative v4 node count"))
    cumulative_blocks=try Base.checked_add(acc.node_blocks,nblocks) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: cumulative v4 node-block count overflows Int"))
    end
    cumulative_blocks<=limits.max_blocks || throw(ArgumentError(
        "read_mixed_msh: cumulative v4 node-block count exceeds max_blocks"))
    count<=limits.max_nodes-length(acc.x) || throw(ArgumentError(
        "read_mixed_msh: cumulative v4 node count exceeds max_nodes"))
    if count==0
        (declared_min==0&&declared_max==0) || throw(ArgumentError(
            "read_mixed_msh: empty v4 Nodes must declare range 0 0"))
    else
        (declared_min<=declared_max && (acc.factory!==nothing || declared_min>0)) || throw(ArgumentError(
            "read_mixed_msh: invalid v4 node-tag range"))
    end
    actual_min=typemax(UInt64); actual_max=zero(UInt64); nread=0
    for _ in 1:nblocks
        dim=_msh_int(_msh_token!(reader,"v4 node-block header"),
                     "node-block dimension")
        entity=_msh_int(_msh_token!(reader,"v4 node-block header"),
                        "node-block entity")
        parametric=_msh_int(_msh_token!(reader,"v4 node-block header"),
                            "node-block parametric flag")
        nlocal=_msh_int(_msh_token!(reader,"v4 node-block header"),
                        "node-block count")
        0<=dim<=3 || throw(ArgumentError(
            "read_mixed_msh: node-block dimension $dim is outside 0:3"))
        (1<=entity<=typemax(Int32) ||
         (entity==0 && haskey(acc.entities,(dim,0)))) || throw(ArgumentError(
            "read_mixed_msh: node-block entity tags must be positive or explicitly declared zero and fit Int32"))
        # Gmsh creates a discrete entity when a node block refers to one that
        # was not declared in an optional $Entities section.
        _ensure_mixed_implicit_entity!(acc,dim,entity,limits)
        parametric in (0,1) || throw(ArgumentError(
            "read_mixed_msh: node-block parametric flag must be 0 or 1"))
        0<=nlocal<=count-nread || throw(ArgumentError(
            "read_mixed_msh: invalid or excessive v4 node-block size"))
        tags=UInt64[]
        for i in 1:nlocal
            tag=_msh_size_t(_msh_token!(reader,"v4 node tag"),"v4 node tag")
            (tag>0 || acc.factory!==nothing) || throw(ArgumentError("read_mixed_msh: node tags must be positive"))
            haskey(acc.node_map,tag) && throw(ArgumentError(
                "read_mixed_msh: duplicate node tag $tag"))
            push!(tags,tag); acc.node_map[tag]=Int32(0)
            actual_min=min(actual_min,tag); actual_max=max(actual_max,tag)
        end
        for i in 1:nlocal
            x=_msh_float(_msh_token!(reader,"v4 node coordinates"),"node coordinate")
            y=_msh_float(_msh_token!(reader,"v4 node coordinates"),"node coordinate")
            z=_msh_float(_msh_token!(reader,"v4 node coordinates"),"node coordinate")
            parameters=nothing
            if parametric==1
                read_values=(0.0,0.0,0.0)
                for slot in 1:dim
                    value=_msh_float(_msh_token!(reader,"parametric node coordinate"),
                        "parametric node coordinate")
                    read_values=Base.setindex(read_values,value,slot)
                end
                parameters=_node_parameter(read_values,dim)
            end
            push!(acc.x,x); push!(acc.y,y); push!(acc.z,z)
            final_tag=_mixed_msh_factory_tag!(acc.factory,:node,(dim,entity),tags[i])
            push!(acc.external_node_tags,final_tag)
            push!(acc.node_entities,(dim,Int32(entity)))
            push!(acc.node_parametric,parameters)
            acc.node_map[tags[i]]=Int32(length(acc.x)); nread+=1
        end
    end
    # Gmsh 4.15.2 writes a total above the blocks' sum when Mesh.SaveAll is
    # off and entities are left out (t14's mesh without its homology groups:
    # 2223 declared, 2051 written); its reader only sizes an array with it.
    # Fewer nodes than declared are accepted, more are not.
    nread<=count || throw(ArgumentError(
        "read_mixed_msh: v4 Nodes declared $count nodes but contained $nread"))
    count==0 || (actual_min==declared_min&&actual_max==declared_max) || throw(ArgumentError(
        "read_mixed_msh: v4 node-tag range does not match records"))
    _expect_msh_token_end!(reader,"\$EndNodes")
    acc.node_blocks=cumulative_blocks
end

function _read_mixed_nodes_v4_binary!(acc,io,limits,swap::Bool,wide::Bool)
    nblocks=_binary_count(
        _binary_size_t(io,swap,wide,"v4 binary Nodes header"),
        limits.max_blocks,"v4 node-block")
    remaining_nodes=limits.max_nodes-length(acc.x)
    count=_binary_count(
        _binary_size_t(io,swap,wide,"v4 binary Nodes header"),
        remaining_nodes,"v4 node")
    declared_min=_binary_size_t(io,swap,wide,"v4 binary node tag range")
    declared_max=_binary_size_t(io,swap,wide,"v4 binary node tag range")
    cumulative_blocks=try Base.checked_add(acc.node_blocks,nblocks) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError(
            "read_mixed_msh: cumulative v4 node-block count overflows Int"))
    end
    cumulative_blocks<=limits.max_blocks || throw(ArgumentError(
        "read_mixed_msh: cumulative v4 node-block count exceeds max_blocks"))
    if count==0
        (declared_min==0&&declared_max==0) || throw(ArgumentError(
            "read_mixed_msh: empty v4 Nodes must declare range 0 0"))
    else
        0<declared_min<=declared_max || throw(ArgumentError(
            "read_mixed_msh: invalid v4 node-tag range"))
    end
    target=try Base.checked_add(length(acc.x),count) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("read_mixed_msh: cumulative v4 node count overflows Int"))
    end
    # Every node needs a tag and three coordinates, even before block headers
    # or optional parametric coordinates. Reject impossible declarations before
    # reserving the accumulator storage from the untrusted count.
    tag_width=wide ? sizeof(UInt64) : sizeof(UInt32)
    _binary_available(io,_binary_bytes(count,tag_width+3sizeof(Float64),
                                      "v4 binary Nodes"),"v4 binary Nodes")
    for values in (acc.x,acc.y,acc.z,acc.external_node_tags,
                   acc.node_entities,acc.node_parametric)
        sizehint!(values,target)
    end
    sizehint!(acc.node_map,target)

    actual_min=typemax(UInt64); actual_max=zero(UInt64); nread=0
    for _ in 1:nblocks
        dim=Int(_binary_i32(io,swap,"v4 binary node-block dimension"))
        entity=Int(_binary_i32(io,swap,"v4 binary node-block entity"))
        parametric=Int(_binary_i32(io,swap,"v4 binary node-block parametric flag"))
        nlocal=_binary_count(
            _binary_size_t(io,swap,wide,"v4 binary node-block count"),
            count-nread,"v4 node-block")
        0<=dim<=3 || throw(ArgumentError(
            "read_mixed_msh: node-block dimension $dim is outside 0:3"))
        (1<=entity<=typemax(Int32) ||
         (entity==0 && haskey(acc.entities,(dim,0)))) || throw(ArgumentError(
            "read_mixed_msh: node-block entity tags must be positive or explicitly declared zero and fit Int32"))
        _ensure_mixed_implicit_entity!(acc,dim,entity,limits)
        parametric in (0,1) || throw(ArgumentError(
            "read_mixed_msh: node-block parametric flag must be 0 or 1"))
        stride=3+(parametric==1 ? dim : 0)
        coordinate_count=try Base.checked_mul(nlocal,stride) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "read_mixed_msh: v4 node coordinate count overflows Int"))
        end
        # Check the complete block payload before allocating either vector.
        tag_bytes=_binary_bytes(nlocal,tag_width,"v4 node tags")
        coordinate_bytes=_binary_bytes(
            coordinate_count,sizeof(Float64),"v4 node coordinates")
        block_bytes=try Base.checked_add(tag_bytes,coordinate_bytes) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "read_mixed_msh: v4 node-block byte count overflows Int"))
        end
        _binary_available(io,block_bytes,"v4 node block")
        tags=_binary_size_t_vector(io,nlocal,swap,wide,"v4 node tags")
        @inbounds for tag in tags
            tag>0 || throw(ArgumentError(
                "read_mixed_msh: node tags must be positive"))
            haskey(acc.node_map,tag) && throw(ArgumentError(
                "read_mixed_msh: duplicate node tag $tag"))
            acc.node_map[tag]=Int32(0)
            actual_min=min(actual_min,tag); actual_max=max(actual_max,tag)
        end
        coordinates=_binary_f64_vector(
            io,coordinate_count,swap,"v4 node coordinates")
        offset=1
        @inbounds for i in 1:nlocal
            push!(acc.x,coordinates[offset]);
            push!(acc.y,coordinates[offset+1]);
            push!(acc.z,coordinates[offset+2]);
            offset+=3
            parameters=nothing
            if parametric==1
                read_values=(0.0,0.0,0.0)
                for slot in 1:dim
                    read_values=Base.setindex(read_values,coordinates[offset],slot); offset+=1
                end
                parameters=_node_parameter(read_values,dim)
            end
            push!(acc.external_node_tags,tags[i])
            push!(acc.node_entities,(dim,Int32(entity)))
            push!(acc.node_parametric,parameters)
            acc.node_map[tags[i]]=Int32(length(acc.x)); nread+=1
        end
    end
    # Gmsh 4.15.2 writes a total above the blocks' sum when Mesh.SaveAll is
    # off and entities are left out (t14's mesh without its homology groups:
    # 2223 declared, 2051 written); its reader only sizes an array with it.
    # Fewer nodes than declared are accepted, more are not.
    nread<=count || throw(ArgumentError(
        "read_mixed_msh: v4 Nodes declared $count nodes but contained $nread"))
    count==0 || (actual_min==declared_min&&actual_max==declared_max) || throw(ArgumentError(
        "read_mixed_msh: v4 node-tag range does not match records"))
    _consume_binary_newline(io,"Nodes section")
    _expect_msh_end(io,"\$EndNodes")
    acc.node_blocks=cumulative_blocks
    return nothing
end

# Element sections translate every connectivity entry through the node-tag map.
# Real meshes use compact tags, so a dense vector replaces the Dict probe; sparse
# or huge tags keep the Dict (the vector is never larger than ~4x the node count).
function _mixed_node_index_vector(acc)
    map=acc.node_map; n=length(map)
    n==0 && return nothing
    hi=maximum(keys(map))
    hi<=UInt64(4)*UInt64(n)+UInt64(1024) || return nothing
    index=zeros(Int32,Int(hi)+1)
    for (tag,row) in map
        @inbounds index[Int(tag)+1]=row
    end
    return index
end

@inline function _mixed_node_internal(index,map,external::UInt64)
    index===nothing && return get(map,external,Int32(0))
    return external<UInt64(length(index)) ? (@inbounds index[Int(external)+1]) : Int32(0)
end

function _mixed_physical_tag(value::Int,context::AbstractString)
    0<=value<=typemax(Int32) || throw(ArgumentError(
        "read_mixed_msh: $context must be non-negative and fit Int32"))
    return Int32(value)
end

function _record_mixed_element_tag!(acc,tag::UInt64)
    (tag>0 || acc.factory!==nothing) || throw(ArgumentError("read_mixed_msh: element tags must be positive"))
    tag in acc.element_tags && throw(ArgumentError(
        "read_mixed_msh: duplicate element tag $tag"))
    push!(acc.element_tags,tag); return nothing
end

function _msh_element_layout(etype::Int,context::AbstractString)
    # One concrete tuple type for every branch: a Union here made every
    # per-cell reader loop box its counters. `nnodes` is 0 for the
    # variable-connectivity records, which every caller rejects first.
    fixed=get(MSH_CATALOG,etype,nothing)
    fixed!==nothing && return (
        dim=Int(fixed.dim),nnodes=Int(fixed.nnodes),variable=false,special=false,
        unit=Int(fixed.nnodes),links=:none)
    record=get(MSH_SPECIAL_RECORDS,etype,nothing)
    if record!==nothing
        special=MSH_SPECIAL_TYPES[etype]
        return (dim=Int(special.dim),
                nnodes=record.variable ? 0 : Int(record.unit),
                variable=Bool(record.variable),special=true,
                unit=Int(record.unit),links=Symbol(record.links))
    end
    if haskey(MSH_SPECIAL_TYPES,etype)
        throw(ArgumentError(
            "read_mixed_msh: Gmsh element type $etype is an internal MINI basis selector, not a serializable $context record"))
    end
    throw(ArgumentError("read_mixed_msh: unknown Gmsh element type $etype"))
end

function _reserve_mixed_connectivity!(acc,limits,count::Int,context::AbstractString)
    count>=0 || throw(ArgumentError(
        "read_mixed_msh: negative connectivity count in $context"))
    total=try Base.checked_add(acc.connectivity_entries,count) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError(
            "read_mixed_msh: cumulative connectivity count overflows Int"))
    end
    total<=limits.max_connectivity || throw(ArgumentError(
        "read_mixed_msh: cumulative connectivity count exceeds max_connectivity=$(limits.max_connectivity)"))
    acc.connectivity_entries=total
    return nothing
end

function _append_mixed_cell_metadata!(acc,etype::Int,bucket::_MixedReadBucket,layout,
                                      physical::Int32,entity::Int32,
                                      element_tag::UInt64,parent_tag::UInt64,
                                      domain_tags::NTuple{2,UInt64};source_element_tag=element_tag,
                                      partition::Int32=Int32(0))
    push!(bucket.partitions,partition)
    push!(bucket.tags,physical)
    push!(bucket.entities,entity)
    push!(bucket.external_tags,element_tag)
    acc.track_source_events && push!(acc.source_cell_events,(etype,entity,source_element_tag))
    if layout.special
        layout.links===:parent ? push!(bucket.parent_tags,parent_tag) :
            layout.links===:domains ? push!(bucket.domain_tags,domain_tags) :
                                      nothing
        layout.variable && push!(bucket.offsets,Int32(length(bucket.nodes)+1))
    end
    return nothing
end

function _push_mixed_cell_binary!(acc,etype::Int,physical::Int32,entity::Int32,
                                  element_tag::UInt64,external_nodes,limits;
                                  parent_tag::UInt64=UInt64(0),
                                  reserve_connectivity::Bool=true,nodevec=nothing,
                                  partition::Int32=Int32(0))
    layout=_msh_element_layout(etype,"binary element")
    layout.variable && throw(ArgumentError(
        "read_mixed_msh: binary MSH 2.2 has no record width for variable-connectivity type $etype"))
    length(external_nodes)==layout.nnodes || throw(ArgumentError(
        "read_mixed_msh: type $etype expects $(layout.nnodes) node tags"))
    reserve_connectivity && _reserve_mixed_connectivity!(
        acc,limits,length(external_nodes),"binary element record")
    bucket=get!(acc.buckets,etype) do
        _MixedReadBucket(etype)
    end
    @inbounds for raw in external_nodes
        raw>0 || throw(ArgumentError(
            "read_mixed_msh: element node tags must be positive"))
        external=UInt64(raw)
        internal=_mixed_node_internal(nodevec,acc.node_map,external)
        internal!=0 || throw(ArgumentError(
            "read_mixed_msh: element references unknown node tag $external"))
        push!(bucket.nodes,internal)
    end
    _append_mixed_cell_metadata!(acc,etype,bucket,layout,physical,entity,element_tag,
                                 parent_tag,(UInt64(0),UInt64(0));partition)
    return nothing
end

# Old-style MSH 2.2 partition tag (negative values mark ghost cells).
@inline _mixed_v2_partition(value::Integer)=
    Int32(clamp(abs(value),0,typemax(Int32)))

# MSH2 declares elementary entities through its cells. Charge each positive
# (dimension, tag) once, including across repeated sections and group copies.
@inline function _record_mixed_elementary_key!(keys,key,max_entities)
    length(keys)<max_entities || key in keys || throw(ArgumentError(
        "read_mixed_msh: elementary entity count exceeds max_entities=$max_entities"))
    push!(keys,key)
end

function _mixed_elementary_entity!(acc,value::Int,dim::Int,context::AbstractString,limits)
    0<=value<=typemax(Int32) || throw(ArgumentError(
        "read_mixed_msh: $context must be non-negative and fit Int32"))
    entity=Int32(value)
    entity==0 || _record_mixed_elementary_key!(acc.elementary_entity_keys,(dim,value),
                                              limits.max_entities)
    return entity
end

# ASCII element records are read a line at a time into a byte buffer and
# scanned without a `split`: a line that holds exactly the tokens a record
# needs, each a plain run of at most 19 decimal digits, is translated in place;
# any other line (a sign, a stray character, a record spread over several lines,
# a blank line, a line longer than the buffer) is left unread in the stream for
# the caller's general tokenizer, which keeps every diagnostic. Lines are never
# materialized past `_ASCII_LINE_LIMIT` bytes, so a huge record costs nothing
# here.
const _ASCII_LINE_LIMIT=65536

# The next line of `io`, terminator included, in `buf` (at least
# `_ASCII_LINE_LIMIT` long): its length, 0 at end of file, or -1 when it is
# longer than the limit (the stream is then left at the start of the line).
function _ascii_line!(io::IO,buf::Vector{UInt8})
    cap=1024
    while true
        n=readbytes!(io,buf,cap)
        n==0 && return 0
        hit=GC.@preserve buf ccall(:memchr,Ptr{UInt8},(Ptr{UInt8},Cint,Csize_t),
                                    pointer(buf),0x0a,n)
        if hit!=C_NULL
            i=Int(hit-pointer(buf))+1
            i<n && skip(io,i-n)
            return i
        end
        n<cap && return n
        skip(io,-n)
        cap>=_ASCII_LINE_LIMIT && return -1
        cap=min(8cap,_ASCII_LINE_LIMIT)
    end
end

@inline function _scan_uint(bytes::Vector{UInt8},pos::Int,n::Int)
    start=pos; value=UInt64(0)
    @inbounds while pos<=n
        c=bytes[pos]-0x30
        c<=0x09 || break
        value=value*UInt64(10)+UInt64(c); pos+=1
    end
    len=pos-start
    (len==0 || len>19) && return (value,0)
    @inbounds pos<=n && bytes[pos]!=0x20 && bytes[pos]!=0x09 && return (value,0)
    return (value,pos)
end

# The unsigned tokens of the line in `bytes[1:n]` into `scratch`; their count,
# or -1 when the line is not made of plain unsigned tokens (or has more than
# fit).
function _scan_uint_line!(scratch::Vector{UInt64},bytes::Vector{UInt8},n::Int)
    if n>0 && @inbounds(bytes[n])==0x0a
        n-=1
        n>0 && @inbounds(bytes[n])==0x0d && (n-=1)
    end
    pos=1; count=0
    @inbounds while true
        while pos<=n && (bytes[pos]==0x20 || bytes[pos]==0x09)
            pos+=1
        end
        pos>n && return count
        value,next=_scan_uint(bytes,pos,n)
        next==0 && return -1
        count+=1
        count>length(scratch) && return -1
        scratch[count]=value; pos=next
    end
end

# MSH 4.1 ASCII element block: up to `want` lines of `tag node...`. Returns the
# cells read and the range of their tags.
function _mixed_ascii_cells_v4!(io::IO,buf::Vector{UInt8},bucket::_MixedReadBucket,
        scratch::Vector{UInt64},want::Int,nn::Int,physical::Int32,entity::Int32,
        nodevec::Union{Nothing,Vector{Int32}},nodemap::Dict{UInt64,Int32},
        seen::_TagSet,allow_zero::Bool,
        events::Union{Nothing,Vector{Tuple{Int,Int32,UInt64}}},etype::Int)
    lo=typemax(UInt64); hi=zero(UInt64); done=0
    while done<want
        n=_ascii_line!(io,buf)
        n<=0 && return (done,lo,hi)
        if _scan_uint_line!(scratch,buf,n)!=nn+1
            skip(io,-n)
            return (done,lo,hi)
        end
        @inbounds tag=scratch[1]
        (tag>0 || allow_zero) || throw(ArgumentError(
            "read_mixed_msh: element tags must be positive"))
        tag in seen && throw(ArgumentError(
            "read_mixed_msh: duplicate element tag $tag"))
        push!(seen,tag)
        lo=min(lo,tag); hi=max(hi,tag)
        @inbounds for i in 1:nn
            external=scratch[i+1]
            internal=_mixed_node_internal(nodevec,nodemap,external)
            internal!=0 || throw(ArgumentError(
                "read_mixed_msh: element references unknown node tag $external"))
            push!(bucket.nodes,internal)
        end
        push!(bucket.partitions,Int32(0)); push!(bucket.tags,physical)
        push!(bucket.entities,entity); push!(bucket.external_tags,tag)
        events===nothing || push!(events,(etype,entity,tag))
        done+=1
    end
    return (done,lo,hi)
end

# `Mesh.PreserveNumberingMsh2` gives the records of an element for its several
# groups one number, and the file has them one after the other: `last` is the
# record before this one. `_msh2_join_repeated!` joins them after the read.
function _msh2_repeat!(bucket::_MixedReadBucket,tag::UInt64,last::Int)
    last>0 && @inbounds(bucket.external_tags[last])==tag || throw(ArgumentError(
        "read_mixed_msh: duplicate element tag $tag"))
    bucket.repeated=true
    return nothing
end

# MSH 2.2 ASCII records `tag type ntags tag... node...` of fixed-connectivity
# types. Returns the cells read and the number of connectivity entries added.
function _mixed_ascii_cells_v2!(io::IO,buf::Vector{UInt8},
        buckets::Dict{Int,_MixedReadBucket},
        scratch::Vector{UInt64},want::Int,switch_tags::Bool,old_partition::Bool,
        nodevec::Union{Nothing,Vector{Int32}},nodemap::Dict{UInt64,Int32},
        seen::_TagSet,keys::Set{Tuple{Int,Int}},limits::_MixedReadLimits,used::Int,
        events::Union{Nothing,Vector{Tuple{Int,Int32,UInt64}}})
    done=0; connectivity=0
    remaining=limits.max_connectivity-used
    last_etype=typemin(Int); nn=0; dim=0
    bucket=_MixedReadBucket(15); last_elementary=0
    while done<want
        n=_ascii_line!(io,buf)
        n<=0 && return (done,connectivity)
        count=_scan_uint_line!(scratch,buf,n)
        if count<3
            skip(io,-n); return (done,connectivity)
        end
        @inbounds etype_raw=scratch[2]; @inbounds ntags_raw=scratch[3]
        if etype_raw>UInt64(typemax(Int32)) || ntags_raw>UInt64(typemax(Int32))
            skip(io,-n); return (done,connectivity)
        end
        etype=Int(etype_raw); ntags=Int(ntags_raw)
        if etype!=last_etype
            fixed=get(MSH_CATALOG,etype,nothing)
            if fixed===nothing
                skip(io,-n); return (done,connectivity)
            end
            nn=Int(fixed.nnodes); dim=Int(fixed.dim); last_etype=etype
            # Elementary tags are local to a dimension. A triangle and the
            # following line can both be entity 1 on opposite sides of a
            # type change, and both must enter the periodic lookup.
            last_elementary=0
            bucket=get!(buckets,etype) do
                _MixedReadBucket(etype)
            end
        end
        if count!=3+ntags+nn || (ntags>3 && !old_partition)
            skip(io,-n); return (done,connectivity)
        end
        physical_value=0; elementary_value=0; partition_value=0
        @inbounds begin
            if ntags>0
                if scratch[4]>UInt64(typemax(Int32))
                    skip(io,-n); return (done,connectivity)
                end
                physical_value=Int(scratch[4])
            end
            if ntags>1
                if scratch[5]>UInt64(typemax(Int32))
                    skip(io,-n); return (done,connectivity)
                end
                elementary_value=Int(scratch[5])
            end
            if old_partition && ntags>=3
                partition_value=Int(min(scratch[6],UInt64(typemax(Int32))))
            end
        end
        switch_tags && ((physical_value,elementary_value)=
                        (elementary_value,physical_value))
        @inbounds tag=scratch[1]
        tag>0 || throw(ArgumentError("read_mixed_msh: element tags must be positive"))
        repeated=tag in seen
        repeated ? _msh2_repeat!(bucket,tag,length(bucket.external_tags)) : push!(seen,tag)
        if elementary_value!=0 && elementary_value!=last_elementary
            _record_mixed_elementary_key!(keys,(dim,elementary_value),limits.max_entities)
            last_elementary=elementary_value
        end
        # The caller commits the batch count on return. Do not build the
        # entire connectivity array before detecting a breached budget.
        nn<=remaining-connectivity || throw(ArgumentError(
            "read_mixed_msh: cumulative connectivity count exceeds max_connectivity=$(limits.max_connectivity)"))
        first_node=4+ntags
        @inbounds for i in 1:nn
            external=scratch[first_node+i-1]
            internal=_mixed_node_internal(nodevec,nodemap,external)
            internal!=0 || throw(ArgumentError(
                "read_mixed_msh: element references unknown node tag $external"))
            push!(bucket.nodes,internal)
        end
        push!(bucket.partitions,Int32(partition_value)); push!(bucket.tags,Int32(physical_value))
        push!(bucket.entities,Int32(elementary_value)); push!(bucket.external_tags,tag)
        events===nothing || repeated || push!(events,(etype,Int32(elementary_value),tag))
        connectivity+=nn; done+=1
    end
    return (done,connectivity)
end

function _read_mixed_elements_v2!(acc,io,limits;switch_tags::Bool=false,
                                  old_partition::Bool=false)
    remaining=limits.max_elements-length(acc.element_tags)
    count=_section_count(io,"v2 element",remaining)
    nodevec=_mixed_node_index_vector(acc)
    scratch=Vector{UInt64}(undef,256)
    buf=Vector{UInt8}(undef,_ASCII_LINE_LIMIT)
    cell=0
    while cell<count
        if acc.factory===nothing
            done,connectivity=_mixed_ascii_cells_v2!(io,buf,acc.buckets,scratch,
                count-cell,switch_tags,old_partition,nodevec,acc.node_map,
                acc.element_tags,acc.elementary_entity_keys,
                limits,acc.connectivity_entries,
                acc.track_source_events ? acc.source_cell_events : nothing)
            connectivity>0 && _reserve_mixed_connectivity!(acc,limits,connectivity,
                                                          "v2 element record")
            cell+=done
            cell>=count && break
        end
        cell+=1
        reader=_MshRecordReader(io)
        element_tag=_msh_record_size_t!(reader,"v2 element tag")
        etype=_msh_record_int!(reader,"v2 element type")
        layout=_msh_element_layout(etype,"MSH 2.2")
        if acc.factory===nothing && element_tag in acc.element_tags && haskey(acc.buckets,etype)
            bucket=acc.buckets[etype]
            _msh2_repeat!(bucket,element_tag,length(bucket.external_tags))
        else
            _record_mixed_element_tag!(acc,element_tag)
        end
        ntags=_msh_record_int!(reader,"v2 element tag count")
        ntags>=0 || throw(ArgumentError(
            "read_mixed_msh: negative v2 element tag count"))
        physical_value=0
        elementary_value=0
        partition_value=0
        npart=0
        base_tags=ntags
        first_link=0
        second_link=0
        for i in 1:ntags
            value=_msh_record_int!(reader,"v2 element metadata tag")
            i==1 && (physical_value=value)
            i==2 && (elementary_value=value)
            old_partition ? (i==3 && (partition_value=value)) :
                (i==4 && (partition_value=value))
            if i==3 && ntags>3 && !old_partition
                npart=value
                npart>0 || throw(ArgumentError(
                    "read_mixed_msh: v2 partition count must be positive when present"))
                base_tags=try Base.checked_add(3,npart) catch err
                    err isa InterruptException && rethrow()
                    throw(ArgumentError(
                        "read_mixed_msh: v2 partition metadata count overflows Int"))
                end
                base_tags<=ntags || throw(ArgumentError(
                    "read_mixed_msh: v2 partition metadata is truncated"))
            end
            i==base_tags+1 && (first_link=value)
            i==base_tags+2 && (second_link=value)
        end
        # `Mesh.SwitchElementTags` swaps the file's physical and elementary
        # fields before validation, exactly like upstream's
        # `_storeElementInEntity` `reg`/`physical` exchange.
        switch_tags && ((physical_value,elementary_value)=
                        (elementary_value,physical_value))
        physical=_mixed_physical_tag(physical_value,"physical tag")
        elementary=_mixed_elementary_entity!(
            acc,elementary_value,layout.dim,"elementary entity tag",limits)
        parent_tag=UInt64(0); domain_tags=(UInt64(0),UInt64(0))
        if layout.special
            ntags==3 && throw(ArgumentError(
                "read_mixed_msh: ambiguous third metadata tag on special type $etype"))
            extra_tags=ntags-base_tags
            allowed=layout.links===:parent ? (extra_tags in (0,1)) :
                    layout.links===:domains ? (extra_tags in (0,2)) :
                                              (extra_tags==0)
            allowed || throw(ArgumentError(
                "read_mixed_msh: unsupported special-element metadata layout for type $etype"))
            if layout.links===:parent && extra_tags==1
                first_link>0 || throw(ArgumentError(
                    "read_mixed_msh: special-element parent tag must be positive"))
                parent_tag=UInt64(first_link)
            elseif layout.links===:domains && extra_tags==2
                first_link>0 || throw(ArgumentError(
                    "read_mixed_msh: first special-element domain tag must be positive"))
                second_link>=0 || throw(ArgumentError(
                    "read_mixed_msh: second special-element domain tag must be non-negative"))
                domain_tags=(UInt64(first_link),UInt64(second_link))
            end
        end
        if layout.variable
            arity=_msh_record_int!(reader,"v2 variable-connectivity count")
            arity>0 && arity%layout.unit==0 || throw(ArgumentError(
                "read_mixed_msh: type $etype connectivity count must be a positive multiple of $(layout.unit)"))
        else
            arity=layout.nnodes
        end
        _reserve_mixed_connectivity!(acc,limits,arity,"v2 element record")
        bucket=get!(acc.buckets,etype) do
            _MixedReadBucket(etype)
        end
        for _ in 1:arity
            external=_msh_record_size_t!(reader,"v2 element node tag")
            internal=_mixed_node_internal(nodevec,acc.node_map,external)
            internal!=0 || throw(ArgumentError(
                "read_mixed_msh: element references unknown node tag $external"))
            push!(bucket.nodes,internal)
        end
        _expect_msh_record_end!(reader,"v2 element record")
        _append_mixed_cell_metadata!(acc,etype,bucket,layout,physical,elementary,element_tag,
                                     parent_tag,domain_tags;
                                     partition=_mixed_v2_partition(partition_value))
    end
    _expect_msh_end(io,"\$EndElements")
end

# Translate one binary MSH 2.2 block of ordinary (non-special) cells in place.
# A function barrier with concrete argument types: the per-cell loop must not
# allocate. Checks and their order per cell match the general loop below.
function _mixed_fill_block_v2!(bucket::_MixedReadBucket,data::Vector{Int32},
        nlocal::Int,ntags::Int,nn::Int,width::Int,dim::Int,switch_tags::Bool,
        old_partition::Bool,nodevec::Union{Nothing,Vector{Int32}},
        nodemap::Dict{UInt64,Int32},seen::_TagSet,
        keys::Set{Tuple{Int,Int}},max_entities::Int)
    n0=length(bucket.nodes); c0=length(bucket.tags)
    resize!(bucket.nodes,n0+nlocal*nn); resize!(bucket.tags,c0+nlocal)
    resize!(bucket.entities,c0+nlocal); resize!(bucket.external_tags,c0+nlocal)
    resize!(bucket.partitions,c0+nlocal)
    nodes=bucket.nodes; ptags=bucket.tags; entities=bucket.entities
    externals=bucket.external_tags; partitions=bucket.partitions
    last_elementary=0
    @inbounds for k in 1:nlocal
        offset=(k-1)*width+1
        signed_tag=data[offset]
        signed_tag>0 || throw(ArgumentError(
            "read_mixed_msh: element tags must be positive"))
        tag=UInt64(signed_tag)
        tag in seen ? _msh2_repeat!(bucket,tag,c0+k-1) : push!(seen,tag)
        physical_value=ntags>0 ? Int(data[offset+1]) : 0
        elementary_value=ntags>1 ? Int(data[offset+2]) : 0
        switch_tags && ((physical_value,elementary_value)=
                        (elementary_value,physical_value))
        physical_value>=0 || throw(ArgumentError(
            "read_mixed_msh: physical tag must be non-negative and fit Int32"))
        elementary_value>=0 || throw(ArgumentError(
            "read_mixed_msh: elementary entity tag must be non-negative and fit Int32"))
        if elementary_value!=0 && elementary_value!=last_elementary
            _record_mixed_elementary_key!(keys,(dim,elementary_value),max_entities)
            last_elementary=elementary_value
        end
        base=n0+(k-1)*nn
        first_node=offset+1+ntags
        for i in 1:nn
            raw=data[first_node+i-1]
            raw>0 || throw(ArgumentError(
                "read_mixed_msh: element node tags must be positive"))
            external=UInt64(raw)
            internal=_mixed_node_internal(nodevec,nodemap,external)
            internal!=0 || throw(ArgumentError(
                "read_mixed_msh: element references unknown node tag $external"))
            nodes[base+i]=internal
        end
        c=c0+k
        ptags[c]=Int32(physical_value); entities[c]=Int32(elementary_value)
        externals[c]=tag
        partitions[c]=old_partition ?
            (ntags>=3 ? _mixed_v2_partition(data[offset+3]) : Int32(0)) :
            (ntags>3 ? _mixed_v2_partition(data[offset+4]) : Int32(0))
    end
    return nothing
end

function _read_mixed_elements_v2_binary!(acc,io,limits,swap::Bool;
                                         switch_tags::Bool=false,old_partition::Bool=false)
    remaining=limits.max_elements-length(acc.element_tags)
    count=_section_count(io,"v2 element",remaining)
    # Point elements have the smallest record: an element tag and one node tag.
    _binary_available(io,_binary_bytes(count,2sizeof(Int32),"v2 binary Elements"),
                      "v2 binary Elements")
    sizehint!(acc.element_tags,length(acc.element_tags)+count)
    nodevec=_mixed_node_index_vector(acc)
    nread=0
    last_etype=typemin(Int); layout=_msh_element_layout(15,"binary MSH 2.2")
    while nread<count
        acc.element_blocks<limits.max_blocks || throw(ArgumentError(
            "read_mixed_msh: cumulative v2 binary element-block count exceeds max_blocks"))
        acc.element_blocks+=1
        etype=Int(_binary_i32(io,swap,"v2 binary element-block type"))
        nlocal=Int(_binary_i32(io,swap,"v2 binary element-block count"))
        ntags=Int(_binary_i32(io,swap,"v2 binary element tag count"))
        etype==last_etype || (layout=_msh_element_layout(etype,"binary MSH 2.2");last_etype=etype)
        layout.variable && throw(ArgumentError(
            "read_mixed_msh: binary MSH 2.2 has no record width for variable-connectivity type $etype"))
        0<nlocal<=count-nread || throw(ArgumentError(
            "read_mixed_msh: invalid or excessive v2 binary element-block size"))
        ntags>=0 || throw(ArgumentError(
            "read_mixed_msh: negative v2 element tag count"))
        width=try
            Base.checked_add(1,Base.checked_add(ntags,layout.nnodes))
        catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "read_mixed_msh: v2 binary element record width overflows Int"))
        end
        words=try Base.checked_mul(nlocal,width) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "read_mixed_msh: v2 binary element-block size overflows Int"))
        end
        connectivity_count=try Base.checked_mul(nlocal,layout.nnodes) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "read_mixed_msh: v2 binary connectivity count overflows Int"))
        end
        _reserve_mixed_connectivity!(acc,limits,connectivity_count,
                                     "v2 binary element block")
        data=_binary_i32_vector(io,words,swap,"v2 binary element block")
        if !layout.special && acc.factory===nothing
            bucket=get!(acc.buckets,etype) do
                _MixedReadBucket(etype)
            end
            c0=length(bucket.tags)
            _mixed_fill_block_v2!(bucket,data,nlocal,ntags,layout.nnodes,width,
                layout.dim,switch_tags,old_partition,nodevec,acc.node_map,
                acc.element_tags,acc.elementary_entity_keys,limits.max_entities)
            if acc.track_source_events
                @inbounds for k in 1:nlocal
                    push!(acc.source_cell_events,(etype,bucket.entities[c0+k],
                        bucket.external_tags[c0+k]))
                end
            end
            nread+=nlocal
            continue
        end
        offset=1
        @inbounds for _ in 1:nlocal
            signed_element_tag=data[offset]
            signed_element_tag>0 || throw(ArgumentError(
                "read_mixed_msh: element tags must be positive"))
            element_tag=UInt64(signed_element_tag)
            _record_mixed_element_tag!(acc,element_tag)
            physical_value=ntags>0 ? Int(data[offset+1]) : 0
            elementary_value=ntags>1 ? Int(data[offset+2]) : 0
            # `Mesh.SwitchElementTags` exchanges the physical and elementary
            # fields like the ASCII reader.
            switch_tags && ((physical_value,elementary_value)=
                            (elementary_value,physical_value))
            physical=_mixed_physical_tag(physical_value,"physical tag")
            elementary=_mixed_elementary_entity!(
                acc,elementary_value,layout.dim,"elementary entity tag",limits)
            parent_tag=UInt64(0)
            if layout.special
                npart=0; base_tags=min(ntags,2)
                if ntags>3
                    npart=Int(data[offset+3])
                    npart>0 || throw(ArgumentError(
                        "read_mixed_msh: v2 partition count must be positive when present"))
                    base_tags=try Base.checked_add(3,npart) catch err
                        err isa InterruptException && rethrow()
                        throw(ArgumentError(
                            "read_mixed_msh: v2 partition metadata count overflows Int"))
                    end
                    base_tags<=ntags || throw(ArgumentError(
                        "read_mixed_msh: v2 partition metadata is truncated"))
                end
                extra_tags=ntags-base_tags
                allowed=layout.links===:parent ? (extra_tags in (0,1)) :
                                                extra_tags==0
                allowed || throw(ArgumentError(
                    "read_mixed_msh: unsupported binary special-element metadata layout for type $etype"))
                if layout.links===:parent && extra_tags==1
                    raw=data[offset+ntags]
                    raw>0 || throw(ArgumentError(
                        "read_mixed_msh: special-element parent tag must be positive"))
                    parent_tag=UInt64(raw)
                end
            end
            first_node=offset+1+ntags
            last_node=first_node+layout.nnodes-1
            _push_mixed_cell_binary!(
                acc,etype,physical,elementary,element_tag,
                @view(data[first_node:last_node]),limits;
                parent_tag=parent_tag,reserve_connectivity=false,nodevec=nodevec,
                partition=old_partition ? (ntags>=3 ? _mixed_v2_partition(data[offset+3]) : Int32(0)) :
                    ntags>3 ? _mixed_v2_partition(data[offset+4]) : Int32(0))
            offset+=width; nread+=1
        end
    end
    nread==count || throw(ArgumentError(
        "read_mixed_msh: v2 Elements declared $count elements but contained $nread"))
    _consume_binary_newline(io,"Elements section")
    _expect_msh_end(io,"\$EndElements")
    return nothing
end

function _read_mixed_elements_v4!(acc,io,limits)
    reader=_MshTokenReader(io)
    nodevec=_mixed_node_index_vector(acc)
    buf=Vector{UInt8}(undef,_ASCII_LINE_LIMIT)
    nblocks=_msh_int(
        _msh_token!(reader,"v4 Elements header"),"v4 element-block count")
    count=_msh_int(
        _msh_token!(reader,"v4 Elements header"),"v4 element count")
    declared_min=_msh_size_t(
        _msh_token!(reader,"v4 Elements header"),"v4 element tag range")
    declared_max=_msh_size_t(
        _msh_token!(reader,"v4 Elements header"),"v4 element tag range")
    nblocks>=0 || throw(ArgumentError(
        "read_mixed_msh: negative v4 element-block count"))
    count>=0 || throw(ArgumentError("read_mixed_msh: negative v4 element count"))
    cumulative_blocks=try Base.checked_add(acc.element_blocks,nblocks) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError(
            "read_mixed_msh: cumulative v4 element-block count overflows Int"))
    end
    cumulative_blocks<=limits.max_blocks || throw(ArgumentError(
        "read_mixed_msh: cumulative v4 element-block count exceeds max_blocks"))
    count<=limits.max_elements-length(acc.element_tags) || throw(ArgumentError(
        "read_mixed_msh: cumulative v4 element count exceeds max_elements"))
    if count==0
        (declared_min==0&&declared_max==0) || throw(ArgumentError(
            "read_mixed_msh: empty v4 Elements must declare range 0 0"))
    else
        (declared_min<=declared_max && (acc.factory!==nothing || declared_min>0)) || throw(ArgumentError(
            "read_mixed_msh: invalid v4 element-tag range"))
    end
    actual_min=typemax(UInt64); actual_max=zero(UInt64); nread=0
    for _ in 1:nblocks
        dim=_msh_int(
            _msh_token!(reader,"v4 element-block header"),
            "element-block dimension")
        entity=_msh_int(
            _msh_token!(reader,"v4 element-block header"),
            "element-block entity")
        etype=_msh_int(
            _msh_token!(reader,"v4 element-block header"),
            "element-block type")
        nlocal=_msh_int(
            _msh_token!(reader,"v4 element-block header"),
            "element-block count")
        0<=dim<=3 || throw(ArgumentError(
            "read_mixed_msh: element-block dimension $dim is outside 0:3"))
        (1<=entity<=typemax(Int32) ||
         (entity==0 && haskey(acc.entities,(dim,0)))) || throw(ArgumentError(
            "read_mixed_msh: element-block entity tags must be positive or explicitly declared zero and fit Int32"))
        haskey(acc.entity_physical,(dim,entity)) ||
            _mixed_ghost_entity!(acc,dim,entity,limits) || throw(ArgumentError(
            "read_mixed_msh: element block references undeclared entity ($dim,$entity)"))
        acc.factory===nothing || etype in (15,1,2,3) || throw(ArgumentError(
            "read_mixed_msh: native factory type $etype requires its own constructor receipt"))
        layout=_msh_element_layout(etype,"MSH 4.1")
        layout.variable && throw(ArgumentError(
            "read_mixed_msh: MSH 4.1 has no per-element connectivity count for variable-connectivity type $etype"))
        layout.dim==dim || throw(ArgumentError(
            "read_mixed_msh: type $etype is incompatible with entity dimension $dim"))
        0<=nlocal<=count-nread || throw(ArgumentError(
            "read_mixed_msh: invalid or excessive v4 element-block size"))
        physical=acc.entity_physical[(dim,entity)]
        scratch=Vector{UInt64}(undef,layout.nnodes+1)
        cell=0
        while cell<nlocal
            if reader.next>length(reader.tokens) && acc.factory===nothing && !layout.special
                fast_bucket=get!(acc.buckets,etype) do
                    _MixedReadBucket(etype)
                end
                done,lo,hi=_mixed_ascii_cells_v4!(io,buf,fast_bucket,scratch,
                    nlocal-cell,layout.nnodes,physical,Int32(entity),nodevec,
                    acc.node_map,acc.element_tags,false,
                    acc.track_source_events ? acc.source_cell_events : nothing,etype)
                if done>0
                    _reserve_mixed_connectivity!(acc,limits,done*layout.nnodes,
                                                 "v4 element record")
                    actual_min=min(actual_min,lo); actual_max=max(actual_max,hi)
                    nread+=done; cell+=done
                end
                cell>=nlocal && break
            end
            cell+=1
            tag=_msh_size_t(
                _msh_token!(reader,"v4 element tag"),"v4 element tag")
            _record_mixed_element_tag!(acc,tag)
            actual_min=min(actual_min,tag); actual_max=max(actual_max,tag)
            bucket=get!(acc.buckets,etype) do
                _MixedReadBucket(etype)
            end
            _reserve_mixed_connectivity!(acc,limits,layout.nnodes,
                                         "v4 element record")
            for _ in 1:layout.nnodes
                external=_msh_size_t(
                    _msh_token!(reader,"v4 element node tag"),
                    "v4 element node tag")
                internal=_mixed_node_internal(nodevec,acc.node_map,external)
                internal!=0 || throw(ArgumentError(
                    "read_mixed_msh: element references unknown node tag $external"))
                push!(bucket.nodes,internal)
            end
            final_tag=_mixed_msh_factory_tag!(acc.factory,:cell,(etype,entity),tag)
            _append_mixed_cell_metadata!(acc,etype,bucket,layout,physical,Int32(entity),
                final_tag,UInt64(0),(UInt64(0),UInt64(0));source_element_tag=tag)
            nread+=1
        end
    end
    nread==count || throw(ArgumentError(
        "read_mixed_msh: v4 Elements declared $count elements but contained $nread"))
    count==0 || (actual_min==declared_min&&actual_max==declared_max) || throw(ArgumentError(
        "read_mixed_msh: v4 element-tag range does not match records"))
    _expect_msh_token_end!(reader,"\$EndElements")
    acc.element_blocks=cumulative_blocks
end

# Translate one binary block of ordinary cells (`width` words per cell: the
# element tag, then `nn` node tags) into compact node rows. A function barrier
# with concrete argument types: the per-cell loop must not allocate.
function _mixed_fill_block_v4!(nodes::Vector{Int32},tags::Vector{UInt64},
        data::Vector{UInt64},nlocal::Int,nn::Int,width::Int,n0::Int,c0::Int,
        nodevec::Union{Nothing,Vector{Int32}},nodemap::Dict{UInt64,Int32},
        seen::_TagSet,allow_zero::Bool)
    lo=typemax(UInt64); hi=zero(UInt64)
    @inbounds for k in 1:nlocal
        offset=(k-1)*width+1
        tag=data[offset]
        (tag>0 || allow_zero) || throw(ArgumentError(
            "read_mixed_msh: element tags must be positive"))
        tag in seen && throw(ArgumentError(
            "read_mixed_msh: duplicate element tag $tag"))
        push!(seen,tag)
        lo=min(lo,tag); hi=max(hi,tag)
        base=n0+(k-1)*nn
        for i in 1:nn
            external=data[offset+i]
            external>0 || throw(ArgumentError(
                "read_mixed_msh: element node tags must be positive"))
            internal=_mixed_node_internal(nodevec,nodemap,external)
            internal!=0 || throw(ArgumentError(
                "read_mixed_msh: element references unknown node tag $external"))
            nodes[base+i]=internal
        end
        tags[c0+k]=tag
    end
    return lo,hi
end

function _read_mixed_elements_v4_binary!(acc,io,limits,swap::Bool,wide::Bool)
    nblocks=_binary_count(
        _binary_size_t(io,swap,wide,"v4 binary Elements header"),
        limits.max_blocks,"v4 element-block")
    remaining_elements=limits.max_elements-length(acc.element_tags)
    nodevec=_mixed_node_index_vector(acc)
    count=_binary_count(
        _binary_size_t(io,swap,wide,"v4 binary Elements header"),
        remaining_elements,"v4 element")
    declared_min=_binary_size_t(io,swap,wide,"v4 binary element tag range")
    declared_max=_binary_size_t(io,swap,wide,"v4 binary element tag range")
    cumulative_blocks=try Base.checked_add(acc.element_blocks,nblocks) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError(
            "read_mixed_msh: cumulative v4 element-block count overflows Int"))
    end
    cumulative_blocks<=limits.max_blocks || throw(ArgumentError(
        "read_mixed_msh: cumulative v4 element-block count exceeds max_blocks"))
    if count==0
        (declared_min==0&&declared_max==0) || throw(ArgumentError(
            "read_mixed_msh: empty v4 Elements must declare range 0 0"))
    else
        0<declared_min<=declared_max || throw(ArgumentError(
            "read_mixed_msh: invalid v4 element-tag range"))
    end
    # Point elements have the smallest record: an element tag and one node tag.
    tag_width=wide ? sizeof(UInt64) : sizeof(UInt32)
    _binary_available(io,_binary_bytes(count,2tag_width,"v4 binary Elements"),
                      "v4 binary Elements")
    sizehint!(acc.element_tags,length(acc.element_tags)+count)
    actual_min=typemax(UInt64); actual_max=zero(UInt64); nread=0
    for _ in 1:nblocks
        dim=Int(_binary_i32(io,swap,"v4 binary element-block dimension"))
        entity=Int(_binary_i32(io,swap,"v4 binary element-block entity"))
        etype=Int(_binary_i32(io,swap,"v4 binary element-block type"))
        nlocal=_binary_count(
            _binary_size_t(io,swap,wide,"v4 binary element-block count"),
            count-nread,"v4 element-block")
        0<=dim<=3 || throw(ArgumentError(
            "read_mixed_msh: element-block dimension $dim is outside 0:3"))
        (1<=entity<=typemax(Int32) ||
         (entity==0 && haskey(acc.entities,(dim,0)))) || throw(ArgumentError(
            "read_mixed_msh: element-block entity tags must be positive or explicitly declared zero and fit Int32"))
        haskey(acc.entity_physical,(dim,entity)) ||
            _mixed_ghost_entity!(acc,dim,entity,limits) || throw(ArgumentError(
            "read_mixed_msh: element block references undeclared entity ($dim,$entity)"))
        layout=_msh_element_layout(etype,"binary MSH 4.1")
        layout.variable && throw(ArgumentError(
            "read_mixed_msh: binary MSH 4.1 has no record width for variable-connectivity type $etype"))
        layout.dim==dim || throw(ArgumentError(
            "read_mixed_msh: type $etype is incompatible with entity dimension $dim"))
        nlocal==0 && continue
        width=1+layout.nnodes
        words=try Base.checked_mul(nlocal,width) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "read_mixed_msh: v4 element-block size overflows Int"))
        end
        connectivity_count=try Base.checked_mul(nlocal,layout.nnodes) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "read_mixed_msh: v4 connectivity count overflows Int"))
        end
        _reserve_mixed_connectivity!(acc,limits,connectivity_count,
                                     "v4 binary element block")
        data=_binary_size_t_vector(io,words,swap,wide,"v4 element block")
        physical=acc.entity_physical[(dim,entity)]
        bucket=get!(acc.buckets,etype) do
            _MixedReadBucket(etype)
        end
        cell_target=try Base.checked_add(length(bucket.tags),nlocal) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "read_mixed_msh: v4 element bucket count overflows Int"))
        end
        node_target=try Base.checked_mul(cell_target,layout.nnodes) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "read_mixed_msh: v4 connectivity count overflows Int"))
        end
        if !layout.special
            # Ordinary cells: translate the whole block in place instead of
            # pushing five values per cell.
            nn=layout.nnodes
            n0=length(bucket.nodes); c0=length(bucket.tags)
            resize!(bucket.nodes,node_target); resize!(bucket.tags,cell_target)
            resize!(bucket.entities,cell_target); resize!(bucket.external_tags,cell_target)
            resize!(bucket.partitions,cell_target)
            lo,hi=_mixed_fill_block_v4!(bucket.nodes,bucket.external_tags,data,
                nlocal,nn,width,n0,c0,nodevec,acc.node_map,acc.element_tags,
                acc.factory!==nothing)
            actual_min=min(actual_min,lo); actual_max=max(actual_max,hi)
            fill!(view(bucket.tags,c0+1:cell_target),physical)
            fill!(view(bucket.entities,c0+1:cell_target),Int32(entity))
            fill!(view(bucket.partitions,c0+1:cell_target),Int32(0))
            if acc.track_source_events
                @inbounds for k in 1:nlocal
                    push!(acc.source_cell_events,(etype,Int32(entity),bucket.external_tags[c0+k]))
                end
            end
            nread+=nlocal
            continue
        end
        sizehint!(bucket.nodes,node_target); sizehint!(bucket.tags,cell_target)
        sizehint!(bucket.entities,cell_target); sizehint!(bucket.external_tags,cell_target)
        offset=1
        @inbounds for _ in 1:nlocal
            tag=data[offset]
            _record_mixed_element_tag!(acc,tag)
            actual_min=min(actual_min,tag); actual_max=max(actual_max,tag)
            for i in 1:layout.nnodes
                external=data[offset+i]
                external>0 || throw(ArgumentError(
                    "read_mixed_msh: element node tags must be positive"))
                internal=_mixed_node_internal(nodevec,acc.node_map,external)
                internal!=0 || throw(ArgumentError(
                    "read_mixed_msh: element references unknown node tag $external"))
                push!(bucket.nodes,internal)
            end
            _append_mixed_cell_metadata!(acc,etype,bucket,layout,physical,Int32(entity),
                                         tag,UInt64(0),(UInt64(0),UInt64(0)))
            offset+=width; nread+=1
        end
    end
    nread==count || throw(ArgumentError(
        "read_mixed_msh: v4 Elements declared $count elements but contained $nread"))
    count==0 || (actual_min==declared_min&&actual_max==declared_max) || throw(ArgumentError(
        "read_mixed_msh: v4 element-tag range does not match records"))
    _consume_binary_newline(io,"Elements section")
    _expect_msh_end(io,"\$EndElements")
    acc.element_blocks=cumulative_blocks
    return nothing
end

function _append_mixed_periodic_link!(acc,limits,dim::Int,slave::Int,
                                      master::Int,affine,slave_tags,master_tags,
                                      is_v4::Bool)
    0<=dim<=3 || throw(ArgumentError(
        "read_mixed_msh: periodic entity dimension $dim is outside 0:3"))
    1<=slave<=typemax(Int32) || throw(ArgumentError(
        "read_mixed_msh: periodic slave entity tag must be positive and fit Int32"))
    1<=master<=typemax(Int32) || throw(ArgumentError(
        "read_mixed_msh: periodic master entity tag must be positive and fit Int32"))
    slave!=master || throw(ArgumentError(
        "read_mixed_msh: periodic slave and master entity tags must differ"))
    for (name,tag) in (("slave",slave),("master",master))
        declared=is_v4 ? haskey(acc.entity_physical,(dim,tag)) :
                         (dim,tag) in acc.elementary_entity_keys
        declared || throw(ArgumentError(
            "read_mixed_msh: periodic $name entity ($dim,$tag) is undeclared"))
    end
    any(link->link.dim==dim && link.slave_entity==slave,acc.periodic_links) &&
        throw(ArgumentError(
            "read_mixed_msh: duplicate periodic slave entity ($dim,$slave)"))
    length(slave_tags)==length(master_tags) || throw(ErrorException(
        "read_mixed_msh: internal periodic node-pair length mismatch"))
    pair_count=length(slave_tags)
    pair_count<=limits.max_periodic_pairs-acc.periodic_pairs || throw(ArgumentError(
        "read_mixed_msh: cumulative periodic node-pair count exceeds max_periodic_pairs"))
    slave_nodes=Vector{Int32}(undef,pair_count)
    master_nodes=Vector{Int32}(undef,pair_count)
    for i in 1:pair_count
        for (name,tags,out) in (("slave",slave_tags,slave_nodes),
                                ("master",master_tags,master_nodes))
            external=tags[i]
            external>0 || throw(ArgumentError(
                "read_mixed_msh: periodic $name node tags must be positive"))
            internal=get(acc.node_map,external,Int32(0))
            internal!=0 || throw(ArgumentError(
                "read_mixed_msh: periodic $name node tag $external is unknown"))
            out[i]=internal
        end
    end
    link=try
        MixedPeriodicLink(dim,slave,master,slave_nodes,master_nodes;affine=affine)
    catch err
        err isa InterruptException && rethrow()
        err isa ArgumentError || rethrow()
        throw(ArgumentError(
            "read_mixed_msh: invalid periodic link ($dim,$slave)->($dim,$master): "*
            sprint(showerror,err)))
    end
    push!(acc.periodic_links,link)
    acc.periodic_pairs=Base.checked_add(acc.periodic_pairs,pair_count)
    return nothing
end

function _read_mixed_periodic_v2!(acc,io,limits)
    reader=_MshTokenReader(io)
    remaining=limits.max_periodic_links-length(acc.periodic_links)
    count=_msh_int(
        _msh_token!(reader,"Periodic header"),"periodic-link count")
    0<=count<=remaining || throw(ArgumentError(
        "read_mixed_msh: cumulative periodic-link count exceeds max_periodic_links"))
    for _ in 1:count
        dim=_msh_int(_msh_token!(reader,"periodic entity"),
                     "periodic entity dimension")
        slave=_msh_int(_msh_token!(reader,"periodic entity"),
                       "periodic slave entity tag")
        master=_msh_int(_msh_token!(reader,"periodic entity"),
                        "periodic master entity tag")

        payload=_msh_token!(reader,"periodic affine or node-pair count")
        affine=nothing
        if payload=="Affine"
            affine=ntuple(16) do _
                _msh_float(
                    _msh_token!(reader,"periodic affine transform"),
                    "periodic affine transform")
            end
            payload=_msh_token!(reader,"periodic node-pair count")
        end
        npairs=_msh_int(payload,"periodic node-pair count")
        remaining_pairs=limits.max_periodic_pairs-acc.periodic_pairs
        0<=npairs<=remaining_pairs || throw(ArgumentError(
            "read_mixed_msh: cumulative periodic node-pair count exceeds max_periodic_pairs"))
        slaves=_ascii_reserve(UInt64,npairs)
        masters=_ascii_reserve(UInt64,npairs)
        for index in 1:npairs
            push!(slaves,_msh_size_t(
                _msh_token!(reader,"periodic slave node tag"),
                "periodic slave node tag"))
            push!(masters,_msh_size_t(
                _msh_token!(reader,"periodic master node tag"),
                "periodic master node tag"))
        end
        _append_mixed_periodic_link!(
            acc,limits,dim,slave,master,affine,slaves,masters,false)
    end
    _expect_msh_token_end!(reader,"\$EndPeriodic")
    return nothing
end

function _read_mixed_periodic_v4!(acc,io,limits)
    reader=_MshTokenReader(io)
    remaining=limits.max_periodic_links-length(acc.periodic_links)
    count=_msh_int(
        _msh_token!(reader,"Periodic header"),"periodic-link count")
    0<=count<=remaining || throw(ArgumentError(
        "read_mixed_msh: cumulative periodic-link count exceeds max_periodic_links"))
    for _ in 1:count
        dim=_msh_int(_msh_token!(reader,"periodic entity"),
                     "periodic entity dimension")
        slave=_msh_int(_msh_token!(reader,"periodic entity"),
                       "periodic slave entity tag")
        master=_msh_int(_msh_token!(reader,"periodic entity"),
                        "periodic master entity tag")
        naffine=_msh_int(_msh_token!(reader,"periodic affine count"),
                         "periodic affine count")
        naffine in (0,16) || throw(ArgumentError(
            "read_mixed_msh: periodic affine count must be 0 or 16"))
        affine=naffine==0 ? nothing : ntuple(16) do _
            _msh_float(_msh_token!(reader,"periodic affine transform"),
                       "periodic affine transform")
        end
        remaining_pairs=limits.max_periodic_pairs-acc.periodic_pairs
        npairs=_msh_int(_msh_token!(reader,"periodic node-pair count"),
                        "periodic node-pair count")
        0<=npairs<=remaining_pairs || throw(ArgumentError(
            "read_mixed_msh: cumulative periodic node-pair count exceeds max_periodic_pairs"))
        slaves=_ascii_reserve(UInt64,npairs);masters=_ascii_reserve(UInt64,npairs)
        for i in 1:npairs
            push!(slaves,_msh_size_t(
                _msh_token!(reader,"periodic slave node tag"),
                "periodic slave node tag"))
            push!(masters,_msh_size_t(
                _msh_token!(reader,"periodic master node tag"),
                "periodic master node tag"))
        end
        _append_mixed_periodic_link!(
            acc,limits,dim,slave,master,affine,slaves,masters,true)
    end
    _expect_msh_token_end!(reader,"\$EndPeriodic")
    return nothing
end

function _read_mixed_periodic_v4_binary!(acc,io,limits,swap::Bool,wide::Bool)
    remaining=limits.max_periodic_links-length(acc.periodic_links)
    count=_binary_count(
        _binary_size_t(io,swap,wide,"v4 binary Periodic header"),remaining,
        "periodic link")
    for _ in 1:count
        dim=Int(_binary_i32(io,swap,"periodic entity dimension"))
        slave=Int(_binary_i32(io,swap,"periodic slave entity tag"))
        master=Int(_binary_i32(io,swap,"periodic master entity tag"))
        naffine=_binary_count(
            _binary_size_t(io,swap,wide,"periodic affine count"),16,
            "periodic affine coefficient")
        naffine in (0,16) || throw(ArgumentError(
            "read_mixed_msh: periodic affine count must be 0 or 16"))
        affine=naffine==0 ? nothing : Tuple(_binary_f64_vector(
            io,16,swap,"periodic affine transform"))
        remaining_pairs=limits.max_periodic_pairs-acc.periodic_pairs
        npairs=_binary_count(
            _binary_size_t(io,swap,wide,"periodic node-pair count"),remaining_pairs,
            "periodic node pair")
        words=try Base.checked_mul(2,npairs) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "read_mixed_msh: periodic node-pair payload size overflows Int"))
        end
        tags=_binary_size_t_vector(io,words,swap,wide,"periodic node pairs")
        slaves=Vector{UInt64}(undef,npairs);masters=similar(slaves)
        for i in 1:npairs
            slaves[i]=tags[2i-1];masters[i]=tags[2i]
        end
        _append_mixed_periodic_link!(
            acc,limits,dim,slave,master,affine,slaves,masters,true)
    end
    _consume_binary_newline(io,"Periodic section")
    _expect_msh_end(io,"\$EndPeriodic")
    return nothing
end

# The public mixed reader keeps its legacy dense MSH2 contract. Importers
# request a private receipt from the same parser to retain the file UID space.
function _read_mixed_msh_with_identities(path::AbstractString;kwargs...)
    receipt=Ref{Any}(nothing)
    mesh=read_mixed_msh(path;kwargs...,_source_identities=receipt)
    receipt[]===nothing && throw(ArgumentError("read_mixed_msh: missing source identity receipt"))
    return mesh,receipt[]
end

# Gmsh's MSH 2.2 writer emits a cell once per physical group of its entity,
# as consecutive records with the same type, nodes and elementary tag
# (`writeElementMSH`); Tessella's writer does the same. Reading them back as
# separate cells duplicated every such cell. A run of such copies is
# merged into its first record, which then carries the run's physical tags as
# the entity's membership list, the representation MSH 4.1 uses. A copy with
# the nodes of the reversed cell stands for a group that holds the entity
# reversed relative to the first record, and gets a minus. The
# memberships must then be a property of the entity: every cell of an
# elementary entity carries the same set, point entities sit on one node, every
# cell has a positive elementary tag and every node belongs to a cell (Gmsh
# drops unused nodes). Otherwise nothing is merged and the copies stay
# separate cells, which `validate` reports.
#
# Returns `nothing`, or the per-entity membership lists and, when a view
# section may name a copy, the (copy tag => first-copy tag) aliases, after
# compacting the buckets.
function _msh2_merge_group_copies!(acc,ordered,coords::Matrix{Float64},joined=nothing)
    isempty(ordered) && return nothing
    # Pass 1: mark the copies. A file without them costs a few comparisons
    # per record and allocates nothing per cell.
    marks=Vector{Union{Nothing,Vector{Int8}}}(nothing,length(ordered))
    run=Int32[]
    any_copy=false
    for (bi,(etype,bucket)) in pairs(ordered)
        haskey(_MSH_CATALOG_LOOKUP,etype) || return nothing
        ok,mark=_msh2_mark_copies(bucket,Int(etype),run)
        ok || return nothing
        marks[bi]=mark;any_copy|=mark!==nothing
    end
    if joined!==nothing
        return (;memberships=_msh2_joined_memberships!(ordered,joined,size(coords,2)),
                aliases=Tuple{UInt64,UInt64}[])
    end
    any_copy || return nothing
    viewed=any(entry->entry isa _PendingDataSection && entry.name!="NodeData",acc.preserved)
    # A view section with rows on two copies of one cell tells the copies
    # apart, and the merged cell could keep only one of them: such a file
    # keeps its copies. So does a file whose rows have values at the nodes of
    # a reversed copy, in the order of those nodes. Gmsh's own MSH 2.2 output
    # has one row per cell, on its last copy.
    if viewed
        head_of=Dict{UInt64,UInt64}();reversed=Set{UInt64}()
        for (bi,(_,bucket)) in pairs(ordered)
            mark=marks[bi];mark===nothing && continue
            head_tag=UInt64(0)
            for j in eachindex(mark)
                mark[j]==0 && (head_tag=bucket.external_tags[j];continue)
                head_of[bucket.external_tags[j]]=head_tag
                mark[j]<0 && push!(reversed,bucket.external_tags[j])
            end
        end
        heads=Set{UInt64}(values(head_of))
        for entry in acc.preserved
            (entry isa _PendingDataSection && entry.name!="NodeData") || continue
            uid=try
                _msh_uid_decode(_pending_ancillary(entry);swap=entry.swap)
            catch error
                error isa InterruptException && rethrow()
                return nothing
            end
            named=Set{UInt64}()
            for tag in uid.tags
                entry.name=="ElementNodeData" && tag in reversed && return nothing
                cell=get(head_of,tag,tag)
                cell in heads || continue
                cell in named && return nothing
                push!(named,cell)
            end
        end
    end
    # Pass 2: the groups must be the entity's: one set per elementary entity,
    # point entities on one node, every node in a cell.
    memberships=Dict{Tuple{Int,Int},Vector{Int32}}()
    referenced=falses(size(coords,2))
    point_node=Dict{Int,Int32}()
    for (bi,(etype,bucket)) in pairs(ordered)
        spec=msh_spec(etype)
        _msh2_check_memberships!(memberships,referenced,point_node,coords,bucket,
            marks[bi],Int(spec.dim),Int(spec.nnodes)) || return nothing
    end
    all(referenced) || return nothing
    # Apply: compact each bucket to its first copies; every cell's legacy tag
    # is its entity's first group, as for an MSH 4.1 read.
    aliases=Tuple{UInt64,UInt64}[]
    for (bi,(etype,bucket)) in pairs(ordered)
        spec=msh_spec(etype)
        mark=marks[bi]
        mark===nothing ||
            _msh2_compact_copies!(bucket,mark,Int(spec.nnodes),viewed ? aliases : nothing)
        _msh2_entity_tags!(bucket,memberships,Int(spec.dim))
    end
    return (;memberships,aliases)
end

# The copies in one bucket: records after a run's first one with its type,
# nodes in the same order (1) or in that of the reversed cell (-1), elementary
# entity and partition and a physical tag the run does not have yet; 0 marks
# the other records. `(false, nothing)` when a cell has no elementary entity
# (nothing can be merged then).
function _msh2_mark_copies(bucket::_MixedReadBucket,etype::Int,run::Vector{Int32})
    tags=bucket.tags;entities=bucket.entities;partitions=bucket.partitions
    nodes=bucket.nodes;count=length(tags);width=Int(msh_spec(etype).nnodes)
    marks=nothing;reversal=nothing;head=0
    empty!(run)
    @inbounds for j in 1:count
        entities[j]>0 || return false,marks
        tag=tags[j]
        if head>0 && entities[j]==entities[head] && partitions[j]==partitions[head] &&
           !(tag in run)
            mark=Int8(1)
            for i in 1:width
                nodes[(j-1)*width+i]==nodes[(head-1)*width+i] || (mark=Int8(0);break)
            end
            if mark==0
                reversal===nothing && (reversal=_mixed_reverse_permutation(etype))
                mark=Int8(-1)
                for i in 1:width
                    nodes[(j-1)*width+i]==nodes[(head-1)*width+reversal[i]] ||
                        (mark=Int8(0);break)
                end
            end
            if mark!=0
                marks===nothing && (marks=zeros(Int8,count))
                marks[j]=mark;push!(run,tag)
                continue
            end
        end
        head=j;empty!(run);push!(run,tag)
    end
    return true,marks
end

function _msh2_check_memberships!(memberships,referenced::BitVector,point_node,
                                  coords::Matrix{Float64},bucket::_MixedReadBucket,
                                  marks::Union{Nothing,Vector{Int8}},dim::Int,width::Int)
    tags=bucket.tags;entities=bucket.entities;nodes=bucket.nodes;count=length(tags)
    signed(r)=marks!==nothing && marks[r]<0 ? -tags[r] : tags[r]
    current=Int32(-1);list=Int32[]
    j=1
    @inbounds while j<=count
        stop=j
        if marks!==nothing
            while stop<count && marks[stop+1]!=0
                stop+=1
            end
        end
        entity=entities[j]
        if entity!=current
            key=(dim,Int(entity))
            known=get(memberships,key,nothing)
            known===nothing &&
                (known=memberships[key]=Int32[signed(r) for r in j:stop if tags[r]>0])
            list=known;current=entity
        end
        # The run's tags are distinct. Tag 0 stands for no group.
        members=0
        for r in j:stop
            tags[r]>0 || continue
            members+=1
            signed(r) in list || return false
        end
        members==length(list) || return false
        for i in 1:width
            referenced[nodes[(j-1)*width+i]]=true
        end
        if dim==0
            node=nodes[(j-1)*width+1]
            previous=get(point_node,Int(entity),node)
            (coords[1,previous]==coords[1,node] && coords[2,previous]==coords[2,node] &&
             coords[3,previous]==coords[3,node]) || return false
            point_node[Int(entity)]=node
        end
        j=stop+1
    end
    return true
end

function _msh2_compact_copies!(bucket::_MixedReadBucket,marks::Vector{Int8},width::Int,
                               aliases::Union{Nothing,Vector{Tuple{UInt64,UInt64}}})
    nodes=bucket.nodes;tags=bucket.tags;entities=bucket.entities
    external=bucket.external_tags;partitions=bucket.partitions
    head_tag=UInt64(0);out=0
    @inbounds for j in eachindex(marks)
        if marks[j]!=0
            aliases===nothing || push!(aliases,(external[j],head_tag))
            continue
        end
        head_tag=external[j];out+=1
        for i in 1:width
            nodes[(out-1)*width+i]=nodes[(j-1)*width+i]
        end
        tags[out]=tags[j];entities[out]=entities[j]
        external[out]=external[j];partitions[out]=partitions[j]
    end
    resize!(nodes,out*width);resize!(tags,out);resize!(entities,out)
    resize!(external,out);resize!(partitions,out)
    return bucket
end

function _msh2_entity_tags!(bucket::_MixedReadBucket,memberships,dim::Int)
    tags=bucket.tags;entities=bucket.entities
    current=Int32(-1);first_tag=Int32(0)
    @inbounds for j in eachindex(tags)
        if entities[j]!=current
            list=memberships[(dim,Int(entities[j]))]
            first_tag=isempty(list) ? Int32(0) : abs(first(list));current=entities[j]
        end
        tags[j]=first_tag
    end
    return bucket
end

# Joins the records of one number (`_msh2_repeat!`): the element stays once, and
# its entity is in the groups of all records of its elements, as Gmsh reads such
# a file. Returns the groups of the entities with joined records, a minus for a
# reversed one, or `nothing` when the file has no such records.
function _msh2_join_repeated!(ordered)
    any(((_,bucket),)->bucket.repeated,ordered) || return nothing
    joined=Dict{Tuple{Int,Int},Vector{Int32}}();run=Int32[]
    for (etype,bucket) in ordered
        bucket.repeated || continue
        dim=msh_dimension(etype);tags=bucket.external_tags
        ok,copies=_msh2_mark_copies(bucket,Int(etype),run)
        marks=zeros(Int8,length(tags))
        for j in 2:length(tags)
            tags[j]==tags[j-1] || continue
            ok && copies!==nothing && copies[j]!=0 || throw(ArgumentError(
                "read_mixed_msh: duplicate element tag $(tags[j])"))
            marks[j]=copies[j]
            groups=get!(()->Int32[],joined,(dim,Int(bucket.entities[j])))
            group=marks[j]<0 ? -bucket.tags[j] : bucket.tags[j]
            for value in (marks[j-1]==0 ? bucket.tags[j-1] : Int32(0),group)
                value==0 || value in groups || push!(groups,value)
            end
        end
        _msh2_compact_copies!(bucket,marks,Int(msh_spec(etype).nnodes),nothing)
    end
    for (etype,bucket) in ordered, (entity,tag) in zip(bucket.entities,bucket.tags)
        groups=get(joined,(msh_dimension(etype),Int(entity)),nothing)
        groups===nothing || tag==0 || tag in groups || -tag in groups || push!(groups,tag)
    end
    return joined
end

# The groups of every entity of a file with joined records.
function _msh2_joined_memberships!(ordered,joined,node_count::Int)
    memberships=copy(joined);referenced=falses(node_count)
    for (etype,bucket) in ordered
        dim=msh_dimension(etype)
        for (entity,tag) in zip(bucket.entities,bucket.tags)
            groups=get!(()->Int32[],memberships,(dim,Int(entity)))
            haskey(joined,(dim,Int(entity))) || tag==0 || tag in groups || push!(groups,tag)
        end
        referenced[bucket.nodes].=true
    end
    all(((_,bucket),)->all(>(0),bucket.entities),ordered) && all(referenced) ||
        throw(ArgumentError("read_mixed_msh: elements with several records of one number need " *
            "an elementary entity for each element and an element for each node"))
    for (etype,bucket) in ordered
        _msh2_entity_tags!(bucket,memberships,msh_dimension(etype))
    end
    return memberships
end

# Entity metadata for an MSH 2.2 read whose group copies were merged: the
# entities with their membership lists and the nodes' bounding boxes, and each
# node on the referencing entity of lowest (dimension, tag), as Gmsh and the
# model import classify MSH 2.2 nodes.
function _msh2_merged_entity_data(acc,coords::Matrix{Float64},blocks,block_entities,
                                  external_element_tags,memberships)
    nn=size(coords,2)
    owners=fill((typemax(Int),Int32(0)),nn)
    boxes=Dict{Tuple{Int,Int},Vector{Float64}}()
    for (block,entities) in zip(blocks,block_entities)
        _msh2_entity_boxes!(boxes,owners,coords,block.nodes,entities,Int(msh_spec(block.msh).dim))
    end
    entities=Dict{Tuple{Int,Int},MixedEntity}()
    for (key,box) in boxes
        entities[key]=MixedEntity(key[1],key[2],Tuple(box);
                                  physical_tags=memberships[key])
    end
    node_tags=Vector{UInt64}(undef,nn)
    for (tag,row) in acc.node_map
        node_tags[row]=tag
    end
    # Parameters belong to the entity that the file gives them for.
    parameters=NodeParameterColumn(fill(nothing,nn))
    for row in eachindex(acc.node_parametric)
        owners[row]==acc.node_entities[row] && (parameters[row]=acc.node_parametric[row])
    end
    return MixedEntityData(entities;node_entities=owners,node_parametric=parameters,
        external_node_tags=node_tags,block_entities=block_entities,
        external_element_tags=external_element_tags)
end

function _msh2_entity_boxes!(boxes,owners::Vector{Tuple{Int,Int32}},coords::Matrix{Float64},
                             nodes::AbstractMatrix{Int32},entities::Vector{Int32},dim::Int)
    current=Int32(-1);box=Float64[]
    @inbounds for j in axes(nodes,2)
        entity=entities[j]
        if entity!=current
            box=get!(()->Float64[Inf,Inf,Inf,-Inf,-Inf,-Inf],boxes,(dim,Int(entity)))
            current=entity
        end
        for i in axes(nodes,1)
            row=nodes[i,j]
            for axis in 1:3
                value=coords[axis,row]
                box[axis]=min(box[axis],value);box[axis+3]=max(box[axis+3],value)
            end
            owner=owners[row]
            (dim<owner[1] || (dim==owner[1] && entity<owner[2])) && (owners[row]=(dim,entity))
        end
    end
    return boxes
end

function _finish_mixed_read(acc,is_v4::Bool,source_identities=nothing;
                            element_lookup_primed::Bool=false,node_lookup_primed::Bool=false)
    nn=length(acc.x); coords=Matrix{Float64}(undef,3,nn)
    @inbounds for i in 1:nn
        coords[1,i]=acc.x[i]; coords[2,i]=acc.y[i]; coords[3,i]=acc.z[i]
    end
    blocks=MixedElementBlock[]
    block_entities=Vector{Int32}[]
    external_element_tags=Vector{UInt64}[]
    ordered=sort!(collect(acc.buckets);by=first)
    # The model import (`API.open`, `API.merge`) keeps the copies: Gmsh's
    # reader does, and GridapGmsh's model construction in ASCENT sees every
    # record as an element (test/interfaces/ascent_gmsh_parity_test.jl).
    joined=is_v4 ? nothing : _msh2_join_repeated!(ordered)
    merged=(!is_v4 && acc.factory===nothing && !acc.track_source_events &&
            source_identities===nothing) ?
        _msh2_merge_group_copies!(acc,ordered,coords,joined) : nothing
    tag_to_ref=Dict{UInt64,ElementRef}()
    sizehint!(tag_to_ref,length(acc.element_tags))
    for (bi,(_,bucket)) in pairs(ordered)
        for (cell,tag) in pairs(bucket.external_tags)
            tag_to_ref[tag]=ElementRef(bi,cell)
        end
    end
    # A data row or link naming a later copy refers to its merged cell.
    if merged!==nothing
        for (copy_tag,first_tag) in merged.aliases
            tag_to_ref[copy_tag]=tag_to_ref[first_tag]
        end
    end
    resolve_ref(tag::UInt64,context::AbstractString)=begin
        tag==0 && return ElementRef()
        ref=get(tag_to_ref,tag,nothing)
        ref===nothing && throw(ArgumentError(
            "read_mixed_msh: $context references unknown element tag $tag"))
        return ref
    end
    for (etype,bucket) in ordered
        layout=_msh_element_layout(etype,"element"); count=length(bucket.tags)
        if layout.special
            if layout.variable
                length(bucket.offsets)==count+1 || throw(ErrorException(
                    "read_mixed_msh: internal variable-connectivity offset mismatch"))
                offsets=bucket.offsets
            else
                expected=try Base.checked_mul(layout.nnodes,count) catch err
                    err isa InterruptException && rethrow()
                    throw(ErrorException(
                        "read_mixed_msh: internal connectivity count overflows Int"))
                end
                length(bucket.nodes)==expected || throw(ErrorException(
                    "read_mixed_msh: internal connectivity accumulation mismatch"))
                offsets=Vector{Int32}(undef,count+1)
                @inbounds for i in 0:count
                    offsets[i+1]=Int32(i*layout.nnodes+1)
                end
            end
            parents=fill(ElementRef(),count)
            domains=fill(ElementRef(),2,count)
            if layout.links===:parent
                length(bucket.parent_tags)==count || throw(ErrorException(
                    "read_mixed_msh: internal parent-link accumulation mismatch"))
                @inbounds for j in 1:count
                    parents[j]=resolve_ref(bucket.parent_tags[j],
                                           "special-element parent")
                end
            elseif layout.links===:domains
                length(bucket.domain_tags)==count || throw(ErrorException(
                    "read_mixed_msh: internal domain-link accumulation mismatch"))
                @inbounds for j in 1:count
                    domains[1,j]=resolve_ref(bucket.domain_tags[j][1],
                                             "special-element first domain")
                    domains[2,j]=resolve_ref(bucket.domain_tags[j][2],
                                             "special-element second domain")
                end
            else
                isempty(bucket.parent_tags) && isempty(bucket.domain_tags) ||
                    throw(ErrorException(
                        "read_mixed_msh: internal link accumulation mismatch"))
            end
            push!(blocks,SpecialElementBlock(
                etype,bucket.nodes,offsets,bucket.tags;
                parent_refs=parents,domain_refs=domains))
        else
            expected=try Base.checked_mul(layout.nnodes,count) catch err
                err isa InterruptException && rethrow()
                throw(ErrorException(
                    "read_mixed_msh: internal connectivity count overflows Int"))
            end
            length(bucket.nodes)==expected || throw(ErrorException(
                "read_mixed_msh: internal connectivity accumulation mismatch"))
            push!(blocks,ElementBlock(
                etype,reshape(bucket.nodes,layout.nnodes,count),bucket.tags))
        end
        push!(block_entities,copy(bucket.entities))
        push!(external_element_tags,copy(bucket.external_tags))
    end
    if source_identities!==nothing
        node_tags=Vector{UInt64}(undef,nn)
        for (tag,row) in acc.node_map
            node_tags[row]=acc.factory===nothing ? tag : acc.external_node_tags[row]
        end
        # Old-style MSH 2.2 partition numbers (element UID, partition). Like
        # Gmsh's conversion to partition entities, a file with any partitioned
        # element assigns the unpartitioned ones to partition 1.
        element_partitions=Tuple{UInt64,Int32}[]
        if any(bucket->any(!iszero,bucket.partitions),values(acc.buckets))
            for (_,bucket) in ordered
                for (tag,partition) in zip(bucket.external_tags,bucket.partitions)
                    push!(element_partitions,(tag,iszero(partition) ? Int32(1) : partition))
                end
            end
        end
        source_identities[]=(node_tags=node_tags,element_partitions=element_partitions,
            element_tags=deepcopy(external_element_tags),is_v4=is_v4,
            zero_groups=acc.zero_groups,
            signed_groups=joined===nothing ? _msh4_take_group_signs!(acc) : joined,
            element_lookup_primed=element_lookup_primed,node_lookup_primed=node_lookup_primed,
            cell_events=joined===nothing ? copy(acc.source_cell_events) : unique(acc.source_cell_events),
            factory_events=acc.factory===nothing ? nothing :
            (initial_node_max=acc.factory.initial.node_max,
             initial_element_max=acc.factory.initial.element_max,
             final_node_max=acc.factory.node_max,final_element_max=acc.factory.element_max,
             node_events=copy(acc.factory.node_events),cell_events=copy(acc.factory.cell_events)))
    end
    is_v4 && _declare_mixed_ghost_entities!(acc,coords,blocks,block_entities)
    data=is_v4 ? MixedEntityData(acc.entities;
        node_entities=acc.node_entities,
        node_parametric=acc.node_parametric,
        external_node_tags=acc.external_node_tags,
        block_entities=block_entities,
        external_element_tags=external_element_tags) :
        merged===nothing ? nothing :
        _msh2_merged_entity_data(acc,coords,blocks,block_entities,
                                 external_element_tags,merged.memberships)
    declared_elementary=!is_v4 && !isempty(acc.elementary_entity_keys)
    elementary=!is_v4 &&
        (!isempty(acc.periodic_links) || declared_elementary || merged!==nothing) ?
        block_entities : nothing
    # The model import gives the mesh entity metadata with the file's tags,
    # so its rows keep those tags.
    data_sections,ancillary=_resolve_pending_data_sections(
        acc,tag_to_ref,ordered;internal_numbering=data===nothing && source_identities===nothing,
        aliases=merged===nothing ? Dict{UInt64,UInt64}() :
            Dict{UInt64,UInt64}(merged.aliases))
    !isempty(acc.ghost_elements) && acc.num_partitions<0 && throw(ArgumentError(
        "read_mixed_msh: \$GhostElements requires a \$PartitionedEntities " *
        "section"))
    partition_data=nothing
    if acc.num_partitions>=0
        ghosts=MixedGhostElement[]
        if !isempty(acc.ghost_elements)
            starts=Vector{Int}(undef,length(ordered)+1); starts[1]=1
            for (bi,(_,bucket)) in pairs(ordered)
                starts[bi+1]=starts[bi]+length(bucket.external_tags)
            end
            for (tag,partition,owners) in acc.ghost_elements
                ref=resolve_ref(tag,"ghost element")
                flat=starts[ref.block]+ref.cell-1
                push!(ghosts,MixedGhostElement(flat,partition,owners))
            end
        end
        partition_data=MixedPartitionData(
            _OWNED_MIXED_PARTITION_DATA,Int32(acc.num_partitions),
            acc.partitioned_entities,acc.ghost_entities,ghosts)
    end
    return MixedMesh(
        _OWNED_MIXED_MESH,coords,blocks,acc.physical_names,data,
        elementary,acc.periodic_links,ancillary,data_sections,partition_data)
end

# The ASCII header lines and raw rows of a deferred section, as written.
function _pending_ancillary(entry::_PendingDataSection)
    out=IOBuffer()
    for line in entry.lines
        print(out,line,'\n')
    end
    entry.rows===nothing || write(out,entry.rows)
    return MshAncillarySection(entry.name,entry.binary,take!(out),entry.anchor)
end

# View-data sections carry node/element tags in the source file's external tag
# space. Resolve them to internal indices so write_mixed_msh can re-emit them
# in whichever tag space the output format uses; anything that fails to parse
# or resolve is preserved verbatim instead.
# `internal_numbering`: the mesh being read keeps no file tags (MSH 2.2 without
# entity metadata), so its writers number nodes and cells by their storage
# position. Rows kept as model data then hold those positions rather than the
# file's tags, or a permuted or sparse source would bind every value to
# another node on output. `aliases` maps the tag of a merged MSH 2.2 group
# copy to its first copy's.
function _resolve_pending_data_sections(acc,tag_to_ref,ordered;
                                        internal_numbering::Bool=false,
                                        aliases::AbstractDict{UInt64,UInt64}=
                                            Dict{UInt64,UInt64}())
    sections=MshDataSection[]
    fallback=MshAncillarySection[]
    isempty(acc.preserved) && return sections,fallback
    starts=Vector{Int}(undef,length(ordered)+1); starts[1]=1
    for (bi,(_,bucket)) in pairs(ordered)
        starts[bi+1]=starts[bi]+length(bucket.external_tags)
    end
    # Whether the file's tags already are those positions; then a section the
    # dense parser could not bind stays verbatim as before.
    positional=!internal_numbering || (
        all(pair->pair.first==UInt64(pair.second),acc.node_map) &&
        all(bi->all(cell->ordered[bi][2].external_tags[cell]==UInt64(starts[bi]+cell-1),
                     eachindex(ordered[bi][2].external_tags)),eachindex(ordered)))
    for entry in acc.preserved
        entry isa _PendingDataSection ||
            (push!(fallback,entry); continue)
        section=_parse_data_section(entry,acc.node_map,tag_to_ref,starts)
        insertion_history=false
        if section!==nothing
            rows=section.name=="NodeData" ? section.nodes : section.elements
            # Repeated file UIDs denote row insertion history, not a dense
            # simultaneous data table. Decode that history through owned UID
            # rows while keeping the generic dense constructor unchanged.
            allunique(rows) || (section=nothing; insertion_history=true)
        end
        if section===nothing
            preserved=_pending_ancillary(entry)
            # The duplicate-UID history is re-encoded. Rows the dense parser
            # could not bind to a live node or cell stay opaque, so their
            # payload is emitted verbatim and a later renumbering pass cannot
            # silently drop them, unless the file's tags are not the storage
            # positions the output will use: verbatim rows would then name
            # other nodes, so they follow their nodes and orphans go, as in
            # Gmsh's renumbering of model data. A row on a later MSH 2.2 copy
            # names its merged cell by the first copy's tag; the merge left
            # at most one row per cell.
            (insertion_history || !positional || !isempty(aliases)) && try
                initial=entry.name=="NodeData" ? length(acc.node_map) : starts[end]-1
                uid=_msh_uid_decode(preserved;initial,swap=entry.swap)
                internal_numbering && (uid=_msh_uid_positional(
                    uid,acc.node_map,tag_to_ref,starts))
                named_copy=entry.name!="NodeData" && any(tag->haskey(aliases,tag),uid.tags)
                named_copy && (uid=_msh_uid_first_copies(uid,aliases))
                (insertion_history || !positional || named_copy) &&
                    (preserved=_msh_uid_ancillary(uid;binary=entry.binary))
            catch error
                error isa InterruptException && rethrow()
                # Unparsed data stays opaque; it does not acquire a UID certificate.
            end
            push!(fallback,preserved)
        else
            push!(sections,section)
        end
    end
    return sections,fallback
end

function _parse_data_section(pending::_PendingDataSection,node_map,tag_to_ref,
                             starts)
    function fail()
        return nothing
    end
    name=pending.name; lines=pending.lines
    try
        nlines=length(lines)
        pos=1
        pos<=nlines || return fail()
        nstr=_msh_int(strip(lines[pos]),"$name string-tag count")
        nstr>=0 && pos+nstr<=nlines || return fail()
        pos+=1
        strings=lines[pos:pos+nstr-1]; pos+=nstr
        pos<=nlines || return fail()
        nreal=_msh_int(strip(lines[pos]),"$name real-tag count")
        nreal>=0 && pos+nreal<=nlines || return fail()
        pos+=1
        reals=Float64[]
        for _ in 1:nreal
            push!(reals,_msh_float(strip(lines[pos]),"$name real tag"))
            pos+=1
        end
        pos<=nlines || return fail()
        nint=_msh_int(strip(lines[pos]),"$name integer-tag count")
        nint>=3 && pos+nint<=nlines || return fail()
        pos+=1
        header=Int64[]
        for _ in 1:nint
            push!(header,Int64(_msh_int(
                strip(lines[pos]),"$name integer tag")))
            pos+=1
        end
        # Gmsh's integer-tag layout is [time step, components, entries,
        # partition...]; components and entries are at fixed positions.
        ncomp=header[2]
        ncomp>=1 || return fail()
        elements=Int32[]; nodes=Int32[]; row_nodes=Int32[]; values=Float64[]
        implicit_nodes=false
        if pending.rows===nothing
            rows=lines[pos:end]
            nrows=length(rows)
            header[3]==nrows || return fail()
            dialect_seen=false
            for row in rows
                tokens=split(strip(row))
                isempty(tokens) && return fail()
                if name=="NodeData"
                    tag=_msh_size_t(tokens[1],"NodeData node tag")
                    internal=get(node_map,tag,nothing)
                    internal===nothing && return fail()
                    push!(nodes,internal)
                    length(tokens)-1==ncomp || return fail()
                    first_value=2
                elseif name=="ElementData"
                    tag=_msh_size_t(tokens[1],"ElementData element tag")
                    ref=get(tag_to_ref,tag,nothing)
                    ref===nothing && return fail()
                    push!(elements,Int32(starts[ref.block]+ref.cell-1))
                    length(tokens)-1==ncomp || return fail()
                    first_value=2
                else
                    length(tokens)>=2 || return fail()
                    tag=_msh_size_t(tokens[1],"ElementNodeData element tag")
                    ref=get(tag_to_ref,tag,nothing)
                    ref===nothing && return fail()
                    push!(elements,Int32(starts[ref.block]+ref.cell-1))
                    k=_msh_int(tokens[2],"ElementNodeData nodes per element")
                    k>=1 || return fail()
                    rest=length(tokens)-2
                    rest%k==0 || return fail()
                    columns=rest÷k
                    if columns==ncomp
                        # Gmsh's model-data dialect: the node tags are the
                        # element's own connectivity, so rows carry values only.
                        (!dialect_seen || implicit_nodes) || return fail()
                        dialect_seen=true; implicit_nodes=true
                        first_value=3
                    elseif columns>0 && columns-1==ncomp
                        (!dialect_seen || !implicit_nodes) || return fail()
                        dialect_seen=true
                        for i in 1:k
                            ntag=_msh_size_t(
                                tokens[2+i],"ElementNodeData node tag")
                            internal=get(node_map,ntag,nothing)
                            internal===nothing && return fail()
                            push!(nodes,internal)
                        end
                        first_value=k+3
                    else
                        return fail()
                    end
                    push!(row_nodes,Int32(k))
                end
                for i in first_value:length(tokens)
                    push!(values,_msh_float(tokens[i],"$name value"))
                end
            end
        else
            _parse_binary_data_rows!(pending.rows,pending.swap,name,ncomp,
                header[3],elements,nodes,row_nodes,values,
                node_map,tag_to_ref,starts) || return fail()
            implicit_nodes=name=="ElementNodeData"
        end
        return MshDataSection(name,strings,reals,header,
                              elements,nodes,row_nodes,implicit_nodes,
                              values,pending.anchor)
    catch err
        err isa InterruptException && rethrow()
        return fail()
    end
end

# Decode the binary row payload of a view-data section: int32 tags/counts and
# float64 values. Gmsh writes ElementNodeData rows in binary files in the
# connectivity-implied dialect (element tag, node count, values).
function _parse_binary_data_rows!(rows::Vector{UInt8},swap::Bool,
                                  name::AbstractString,ncomp::Int64,
                                  nentries::Int64,elements,nodes,row_nodes,
                                  values,node_map,tag_to_ref,starts)
    io=IOBuffer(rows)
    sizehint!(values,name=="ElementNodeData" ? 0 : nentries*ncomp)
    for _ in 1:nentries
        bytesavailable(io)<4 && return false
        bits=read(io,UInt32)
        swap && (bits=bswap(bits))
        raw=reinterpret(Int32,bits)
        raw<0 && return false
        tag=UInt64(raw)
        if name=="NodeData"
            internal=get(node_map,tag,nothing)
            internal===nothing && return false
            push!(nodes,internal)
            nvalues=ncomp
        else
            ref=get(tag_to_ref,tag,nothing)
            ref===nothing && return false
            push!(elements,Int32(starts[ref.block]+ref.cell-1))
            if name=="ElementNodeData"
                bytesavailable(io)<4 && return false
                kbits=read(io,UInt32)
                swap && (kbits=bswap(kbits))
                raw=reinterpret(Int32,kbits)
                1<=raw || return false
                push!(row_nodes,Int32(raw))
                nvalues=Int64(raw)*ncomp
            else
                nvalues=ncomp
            end
        end
        bytesavailable(io)<8nvalues && return false
        for _ in 1:nvalues
            bits=read(io,UInt64); swap && (bits=bswap(bits))
            value=reinterpret(Float64,bits)
            isfinite(value) || return false
            push!(values,value)
        end
    end
    return eof(io)
end

function _escape_mixed_name(name::AbstractString)
    out=IOBuffer()
    for c in name
        c=='\\' ? write(out,"\\\\") :
        c=='\"' ? write(out,"\\\"") :
        c=='\n' ? write(out,"\\n") :
        c=='\r' ? write(out,"\\r") :
        c=='\t' ? write(out,"\\t") : write(out,c)
    end
    return String(take!(out))
end

# Preserved-section emission state. `sections`/`data` are sorted by anchor in
# input order; `node_tags[i]` is the tag the writer will emit for internal node
# i and `element_tags[k]` the tag emitted for the cell whose flat index is k
# (cells numbered 1:N over `m.blocks` in order).
mutable struct _PreservedEmit
    sections::Vector{MshAncillarySection}
    data::Vector{MshDataSection}
    node_tags::Vector{UInt64}
    element_tags::Vector{UInt64}
    index::Int
    didx::Int
    binary::Bool
    gmsh_compatible::Bool
    mesh::MixedMesh
    starts::Vector{Int}
    version::Float64
    row_orders::Dict{UInt64,Vector{Int}}   # see `_v2_row_orders`
end

function _block_cell_starts(m::MixedMesh)
    starts=Vector{Int}(undef,length(m.blocks)+1); starts[1]=1
    for (bi,block) in pairs(m.blocks)
        starts[bi+1]=starts[bi]+_block_ncells(block)
    end
    return starts
end

# Map each flat cell index to the tag used by the element writer. Only
# MSH4 without entity metadata needs to synthesize its own numbering here.
function _external_element_tags(m::MixedMesh,starts::Vector{Int},v2=nothing)
    nel=starts[end]-1
    element_tags=Vector{UInt64}(undef,nel)
    if v2!==nothing || m.entity_data!==nothing
        rows=v2===nothing ? m.entity_data.external_element_tags : v2.write_tags
        k=0
        @inbounds for tags in rows, tag in tags
            k+=1; element_tags[k]=tag
        end
    else
        _,groups,_=m.elementary_entities===nothing ?
            _mixed_v4_layout(m) : _mixed_v4_elementary_layout(m)
        k=0
        @inbounds for group in groups, ref in group.cells
            k+=1; element_tags[starts[ref.block]+ref.cell-1]=UInt64(k)
        end
        k==nel || throw(ErrorException(
            "write_mixed_msh: internal preserved-element tag count mismatch"))
    end
    return element_tags
end

function _preserved_emit(m::MixedMesh,version::Float64,binary::Bool,
                         gmsh_compatible::Bool,v2;views::Bool=true)
    sections=views ? copy(m.ancillary_sections) :
        filter(section->section.uid_context===nothing,m.ancillary_sections)
    # Only MSH 4.1 has the geometry of discrete entities, in the file's mode.
    version==4.1 || filter!(!_is_parametrizations,sections)
    map!(sections,sections) do section
        _is_parametrizations(section) && section.binary!=binary ?
            _parametrizations_section(_decode_parametrizations(section),binary,section.anchor) : section
    end
    datasections=views ? copy(m.data_sections) : MshDataSection[]
    isempty(sections) && isempty(datasections) && return nothing
    nn=size(m.coords,2); starts=_block_cell_starts(m)
    data=m.entity_data
    node_tags=Vector{UInt64}(undef,nn)
    if version==4.1 && data!==nothing
        copyto!(node_tags,data.external_node_tags)
    else
        @inbounds for i in 1:nn; node_tags[i]=UInt64(v2===nothing ? i : v2.node_tags[i]); end
    end
    element_tags=_external_element_tags(m,starts,v2)
    sort!(sections;by=s->s.anchor,alg=MergeSort)
    sort!(datasections;by=s->s.anchor,alg=MergeSort)
    if !binary
        for section in sections
            section.binary || continue
            section.uid_context===nothing || continue
            _binary_payload_ascii_safe(section) || throw(ArgumentError(
                "write_mixed_msh: binary-captured section \$$(section.name) " *
                "holds non-text payload bytes and cannot be emitted into an " *
                "ASCII output file"))
        end
    else
        # The rows of a view-data section in a binary file are binary records:
        # a reader of that file (Gmsh or this one) decodes ASCII rows emitted
        # verbatim as garbage and overruns the section's terminator.
        for section in sections
            section.binary && continue
            section.uid_context===nothing || continue
            section.name in ("NodeData","ElementData","ElementNodeData") &&
                throw(ArgumentError(
                    "write_mixed_msh: the \$$(section.name) section kept " *
                    "verbatim from an ASCII source cannot be emitted into a " *
                    "binary output file; write ASCII output instead"))
        end
    end
    row_orders=v2===nothing ? Dict{UInt64,Vector{Int}}() : _v2_row_orders(m,v2)
    pw=_PreservedEmit(sections,datasections,node_tags,element_tags,
                      1,1,binary,gmsh_compatible,m,starts,version,row_orders)
    if binary || gmsh_compatible
        for section in datasections
            (section.name=="ElementNodeData" && !section.implicit_nodes) ||
                continue
            _data_nodes_match_connectivity(section,pw) || throw(ArgumentError(
                "write_mixed_msh: \$ElementNodeData section binds values to " *
                "non-connectivity nodes, which Gmsh's record cannot express"))
        end
    end
    if !isempty(row_orders)
        cells=reduce(vcat,m.entity_data.external_element_tags;init=UInt64[])
        map!(pw.data,pw.data) do section
            section.name=="ElementNodeData" && (section.implicit_nodes || binary ||
                gmsh_compatible) || return section
            MshDataSection(section.name,section.strings,section.reals,section.header,
                section.elements,section.nodes,section.row_nodes,section.implicit_nodes,
                _v2_ordered_values(cells[section.elements],section.row_nodes,
                    section.values,Int(section.header[2]),row_orders),section.anchor)
        end
    end
    return pw
end

# A binary-captured payload may be re-emitted into ASCII output only when it
# is text: valid UTF-8 without control characters other than tab/newline/
# carriage return, and without a line that would read as the section's own
# terminator. Gmsh itself keeps sections such as \$InterpolationScheme textual
# inside binary files.
function _binary_payload_ascii_safe(section::MshAncillarySection)
    payload=section.payload
    all(b->b==0x09 || b==0x0A || b==0x0D || b>=0x20,payload) || return false
    # String(::Vector{UInt8}) takes ownership of the vector, so validate a
    # copy — the payload itself must stay intact for the emit pass.
    text=String(copy(payload))
    isvalid(text) || return false
    endtoken="\$End"*section.name
    for line in eachsplit(text,'\n')
        strip(line)==endtoken && return false
    end
    return true
end

# Emit preserved sections anchored at or before `anchor`, in input order.
function _emit_preserved!(io,pw::_PreservedEmit,anchor::Int)
    while pw.index<=length(pw.sections) &&
          pw.sections[pw.index].anchor<=anchor
        section=pw.sections[pw.index]; pw.index+=1
        if section.uid_context!==nothing
            section=_msh_uid_writer_section(section,pw)
        end
        println(io,"\$"*section.name)
        write(io,section.payload)
        # Binary captures exclude the newline that separates the payload from
        # "$End<name>"; ASCII captures carry their line endings, so only an
        # unterminated ASCII payload needs the separator emitted.
        (section.binary ||
         (!isempty(section.payload) &&
          section.payload[end]!=UInt8('\n'))) && write(io,UInt8('\n'))
        println(io,"\$End"*section.name)
    end
    while pw.didx<=length(pw.data) && pw.data[pw.didx].anchor<=anchor
        _write_mixed_data_section(io,pw.data[pw.didx],pw)
        pw.didx+=1
    end
    return nothing
end
_emit_preserved!(io,::Nothing,anchor::Int)=nothing

# Gmsh's ElementNodeData record carries no node-tag column — the values bind
# to the element's own connectivity — so an explicit-tag section can only be
# emitted in that dialect when its stored nodes coincide with the
# connectivity. `gmsh_compatible=false` ASCII output keeps the explicit
# dialect for Tessella-to-Tessella round trips.
function _data_nodes_match_connectivity(section::MshDataSection,
                                        pw::_PreservedEmit)
    npos=1
    @inbounds for row in eachindex(section.elements)
        flat=Int(section.elements[row])
        bi=searchsortedlast(pw.starts,flat)
        (1<=bi<=length(pw.mesh.blocks) &&
         pw.starts[bi]<=flat<pw.starts[bi+1]) || return false
        block=pw.mesh.blocks[bi]; cell=flat-pw.starts[bi]+1
        k=Int(section.row_nodes[row])
        _cell_arity(block,cell)==k || return false
        for slot in 1:k
            section.nodes[npos]==_cell_node(block,cell,slot) || return false
            npos+=1
        end
    end
    return true
end

function _binary_data_tag(value::UInt64,context::AbstractString)
    value<=UInt64(typemax(Int32)) || throw(ArgumentError(
        "write_mixed_msh: $context tag $value exceeds the 32-bit binary " *
        "data-section tag width"))
    return Int32(value)
end

function _write_mixed_data_section(io,section::MshDataSection,pw::_PreservedEmit)
    println(io,"\$"*section.name)
    println(io,length(section.strings))
    for line in section.strings
        println(io,line)
    end
    println(io,length(section.reals))
    for value in section.reals
        @printf(io,"%.17g\n",value)
    end
    println(io,length(section.header))
    for value in section.header
        println(io,value)
    end
    ncomp=section.header[2]
    # _preserved_emit already verified that an explicit-tag section coincides
    # with connectivity whenever the output needs Gmsh's implicit dialect.
    implicit=section.implicit_nodes || pw.binary || pw.gmsh_compatible
    if pw.binary
        # Binary data sections keep the ASCII header but store rows as
        # int32 tags/counts followed by float64 values.
        if section.name=="NodeData"
            position=1
            @inbounds for node in section.nodes
                write(io,_binary_data_tag(pw.node_tags[node],"node"))
                for _ in 1:ncomp
                    write(io,section.values[position]); position+=1
                end
            end
        elseif section.name=="ElementData"
            position=1
            @inbounds for element in section.elements
                write(io,_binary_data_tag(
                    pw.element_tags[element],"element"))
                for _ in 1:ncomp
                    write(io,section.values[position]); position+=1
                end
            end
        else
            position=1
            @inbounds for row in eachindex(section.elements)
                write(io,_binary_data_tag(
                    pw.element_tags[section.elements[row]],"element"))
                write(io,section.row_nodes[row])
                for _ in 1:Int(section.row_nodes[row])*ncomp
                    write(io,section.values[position]); position+=1
                end
            end
        end
        write(io,UInt8('\n'))
    elseif section.name=="NodeData"
        position=1
        @inbounds for node in section.nodes
            print(io,pw.node_tags[node])
            for _ in 1:ncomp
                @printf(io," %.17g",section.values[position]); position+=1
            end
            println(io)
        end
    elseif section.name=="ElementData"
        position=1
        @inbounds for element in section.elements
            print(io,pw.element_tags[element])
            for _ in 1:ncomp
                @printf(io," %.17g",section.values[position]); position+=1
            end
            println(io)
        end
    else
        position=1; nposition=1
        @inbounds for row in eachindex(section.elements)
            k=section.row_nodes[row]
            print(io,pw.element_tags[section.elements[row]]," ",k)
            if !implicit
                for _ in 1:k
                    print(io," ",pw.node_tags[section.nodes[nposition]])
                    nposition+=1
                end
            end
            for _ in 1:k*ncomp
                @printf(io," %.17g",section.values[position]); position+=1
            end
            println(io)
        end
    end
    println(io,"\$End"*section.name)
    return nothing
end

function _write_mixed_physical_names(io,names,gmsh_compatible::Bool)
    isempty(names) && return nothing
    println(io,"\$PhysicalNames"); println(io,length(names))
    for ((dim,tag),name) in sort!(collect(names);by=first)
        encoded=gmsh_compatible ? name : _escape_mixed_name(name)
        ncodeunits(encoded)<=MSH_PHYSICAL_NAME_MAX_BYTES || throw(ArgumentError(
            "write_mixed_msh: serialized physical name for ($dim,$tag) exceeds " *
            "$MSH_PHYSICAL_NAME_MAX_BYTES bytes"))
        println(io,dim," ",tag," \"",encoded,"\"")
    end
    println(io,"\$EndPhysicalNames")
    return nothing
end

"""
    write_mixed_msh(path, mesh; version=4.1, binary=false,
                    gmsh_compatible=true, size_t_bytes=8,
                    preserve_numbering=false) -> path

Validate and atomically write a mixed mesh as ASCII or binary MSH v2.2 or v4.1.
`size_t_bytes` selects the `size_t` field width for binary MSH 4.1 output:
8 (the default, matching 64-bit Gmsh) or 4 (matching 32-bit writers).
`size_t_bytes=4` requires `version=4.1`, `binary=true`, and
`gmsh_compatible=false` — Gmsh 4.15.2 rejects a 4-byte `size_t` data size on
64-bit builds, so narrow output is Tessella-only serialization — and MSH 2.2
binary records carry no `size_t` fields. Every emitted `size_t` value is
bounds-checked against `typemax(UInt32)`, and a binary-captured ancillary
section is an explicit blocker since an opaque verbatim payload cannot be
re-encoded into the narrower width.
MSH4 entity metadata, Gmsh's surface/embedded-curve encoding, and MSH2/MSH4
periodic links are preserved when present;
legacy meshes receive a deterministic discrete-entity layout with
coordinate-derived bounds. MSH2 elementary ownership becomes discrete MSH4
entities when every tag is positive and every entity has one legacy physical
membership. MSH v2.2
ASCII retains supported parent/domain links and variable decompositions; its
binary form retains parent links but has neither variable record widths nor
domain-link fields. MSH4 supports only fixed-width, unlinked special records.
MSH4 periodic links require explicit entity metadata. MSH2 periodic links
require aligned elementary-entity tags or compatible MSH4 cell classification.
MSH2 only represents entities with exported elements, so only links with
both entities present are written. The section is ASCII in both file modes.
Preserved [`MshAncillarySection`](@ref) and [`MshDataSection`](@ref) records
are re-emitted at their captured anchor positions; view-data tag columns are
re-externalized into the output's node/element tag space. Binary output emits
view-data rows in Gmsh's binary record layout (int32 tags/counts, float64
values); binary-captured sections with non-text payload bytes are an explicit
blocker for ASCII output, and an `\$ElementNodeData` section whose explicit
node column disagrees with the element connectivity is an explicit blocker for
Gmsh-compatible and binary output.
Unsupported combinations are rejected before the destination is replaced.
MSH v2.2 stores one physical tag per element record. With entity metadata,
ordinary meshes emit one copy per group of the entity, in the order of its
groups, and the copy for a group that holds the entity reversed has the nodes
of the reversed cell. Each element data row refers to its cell's first copy.
Set `preserve_numbering=true` to keep stored external element and node tags
when available. This option and meshes with special element blocks both use a
single record per cell with its first group. The format has no partition
entities: each cell of a partitioned mesh names the entity that was
partitioned, its partition and the partitions with a ghost copy of it, and the
cells between partitions are left out. By default,
element tags that pinned Gmsh 4.15.2 cannot safely consume through its normal
lifecycle, and quoted or line-breaking names that Gmsh cannot preserve, are
explicit blockers. Backslashes and tabs are standard literal characters. Set
`gmsh_compatible=false` only for Tessella-to-Tessella serialization of those
records. Legacy MSH4 synthesis is likewise blocked for nonzero-physical special
records: Gmsh 4.15.2 can parse such a file, but rewrites an invalid node section
unless compatible node/entity classification metadata is supplied. Read escaped
names with `read_mixed_msh(...; tessella_extensions=true)`.

Gmsh 4.15.2 reconstructs embedded curves from its temporary `\$Entities`
extension in ASCII MSH4. Its own binary reader discards that relation with a
warning; Tessella decodes the same binary record losslessly. The format does not
write volume-embedding relations, so only their classified entities and elements
are serialized.
"""
function write_mixed_msh(path::AbstractString,m::MixedMesh;version=4.1,
                         binary=false,gmsh_compatible=true,size_t_bytes=8,
                         preserve_numbering=false)
    return _write_mixed_msh(path,m,nothing;version,binary,gmsh_compatible,
                            size_t_bytes,preserve_numbering)
end

# The groups of a model (`group_lists`) and what else Gmsh's options change in
# an MSH 2.2 file: `parametric` nodes (`Mesh.SaveParametric`), the `topology`
# of the entities (`Mesh.SaveTopology`), `ungrouped` cells (`Mesh.SaveAll`) and
# with `parts` one file `<name>_<part>.msh` for each part
# (`Mesh.PartitionSplitMeshFiles`). The rows of kept views are not divided
# among these files. `first_tags` are the numbers of the first node and of the
# first element where the file has new ones.
function _write_mixed_msh(path::AbstractString,m::MixedMesh,group_lists;
                          version=4.1,binary=false,gmsh_compatible=true,
                          size_t_bytes=8,preserve_numbering=false,
                          parametric::Bool=false,topology::Bool=false,
                          ungrouped::Bool=false,parts::Int=0,partitions=nothing,
                          first_tags=(1,1))
    version isa Real || throw(ArgumentError(
        "write_mixed_msh: version must be real"))
    _elements_reject_bool(version,"write_mixed_msh: version")
    value = try
        Float64(version)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("write_mixed_msh: version must be representable as Float64"))
    end
    value in (2.2,4.1) || throw(ArgumentError(
        "write_mixed_msh: version must be 2.2 or 4.1"))
    gmsh_compatible isa Bool || throw(ArgumentError(
        "write_mixed_msh: gmsh_compatible must be Bool"))
    binary isa Bool || throw(ArgumentError(
        "write_mixed_msh: binary must be Bool"))
    preserve_numbering isa Bool || throw(ArgumentError(
        "write_mixed_msh: preserve_numbering must be Bool"))
    _elements_reject_bool(size_t_bytes,"write_mixed_msh: size_t_bytes")
    size_t_bytes isa Integer || throw(ArgumentError(
        "write_mixed_msh: size_t_bytes must be 4 or 8"))
    size_t_bytes in (4,8) || throw(ArgumentError(
        "write_mixed_msh: size_t_bytes must be 4 or 8"))
    wide=size_t_bytes==8
    if !wide
        (binary && value==4.1) || throw(ArgumentError(
            "write_mixed_msh: size_t_bytes=4 requires binary MSH 4.1 output"))
        gmsh_compatible && throw(ArgumentError(
            "write_mixed_msh: Gmsh 4.15.2 rejects a 4-byte size_t data size " *
            "on 64-bit builds; use gmsh_compatible=false only for " *
            "Tessella-only serialization"))
        any(section->section.binary,m.ancillary_sections) && throw(ArgumentError(
            "write_mixed_msh: size_t_bytes=4 cannot re-encode a " *
            "binary-captured ancillary section into the narrower size_t width"))
    end
    if gmsh_compatible
        reader_gaps=value==2.2 ? GMSH_4_15_2_MSH_READER_GAPS_V2 :
                                GMSH_4_15_2_MSH_READER_GAPS_V4
        gaps=sort!(unique!(Int[b.msh for b in m.blocks
                              if b.msh in reader_gaps]))
        isempty(gaps) || throw(ArgumentError(
            "write_mixed_msh: Gmsh 4.15.2 cannot safely consume element type(s) " *
            join(gaps,",") * "; use gmsh_compatible=false only for a " *
            "Tessella-only round trip"))
        bad_names=Tuple{Int,Int}[]
        for (key,name) in m.physical_names
            any(c->c in ('\"','\n','\r'),name) && push!(bad_names,key)
        end
        isempty(bad_names) || throw(ArgumentError(
            "write_mixed_msh: Gmsh 4.15.2 cannot preserve quoted or " *
            "line-breaking physical " *
            "name(s) " * join(sort!(bad_names),",") *
            "; use gmsh_compatible=false only for a Tessella-only round trip"))
    end
    # Distinct Point elements can share a vertex in every supported MSH format.
    # Keep duplicate rejection for non-Point cells and all metadata checks.
    diagnostic=validate(m;reject_duplicate_point_cells=false)
    diagnostic.ok || throw(ArgumentError(
        "write_mixed_msh: invalid mixed mesh: "*join(diagnostic.messages,"; ")))
    if gmsh_compatible && value==4.1
        data=m.entity_data
        for (bi,block) in pairs(m.blocks)
            block isa SpecialElementBlock || continue
            @inbounds for cell in 1:_block_ncells(block)
                block.tags[cell]==0 && continue
                data===nothing && throw(ArgumentError(
                    "write_mixed_msh: Gmsh 4.15.2 cannot safely rewrite a " *
                    "nonzero-physical special MSH 4.1 record synthesized " *
                    "without node/entity classification metadata; supply " *
                    "compatible MixedEntityData or use gmsh_compatible=false " *
                    "only for a Tessella-only round trip"))
                owner=(_block_dim(block),data.block_entities[bi][cell])
                for slot in 1:_cell_arity(block,cell)
                    node=_cell_node(block,cell,slot)
                    data.node_entities[node]==owner || throw(ArgumentError(
                        "write_mixed_msh: Gmsh 4.15.2 rewrite safety for a " *
                        "nonzero-physical special MSH 4.1 record requires each " *
                        "record node to be classified on its owning entity; " *
                        "supply compatible MixedEntityData or use " *
                        "gmsh_compatible=false only for a Tessella-only round trip"))
                end
            end
        end
    end
    _assert_mixed_msh_format(m,value,binary)
    names=_copy_physical_names(m.physical_names,"write_mixed_msh")
    if group_lists!==nothing
        m.entity_data!==nothing || throw(ArgumentError(
            "write_mixed_msh: the groups of a model require entity metadata"))
        for (key,name) in group_lists.names
            isvalid(name) && !any(c->c in ('\0','\"','\n','\r'),name) || throw(ArgumentError(
                "write_mixed_msh: invalid physical name for $key"))
            names[key]=name
        end
    end
    v2=value==2.2 ? _mixed_v2_layout(m,preserve_numbering,group_lists;
        partitions=partitions===nothing ? _msh2_partitions(m) : partitions,
        split=parts>0,ungrouped,first_tags) : nothing
    if parts>0
        value==2.2 && v2.partitions!==nothing || throw(ArgumentError(
            "write_mixed_msh: a split MSH 2.2 file needs a partitioned mesh"))
        stamp=zeros(Int32,size(m.coords,2))
        for part in 1:parts
            layout=_v2_part_layout(m,v2,part,stamp)
            kept=_preserved_emit(m,value,binary,gmsh_compatible,layout;views=false)
            _publish_mixed_msh(splitext(path)[1]*"_$part.msh") do io
                _write_mixed_v2(io,m,names,gmsh_compatible,kept,layout,binary;
                                parametric,topology,group_lists)
            end
        end
        return path
    end
    preserved=_preserved_emit(m,value,binary,gmsh_compatible,v2)
    _publish_mixed_msh(path) do io
        if value==2.2
            _write_mixed_v2(io,m,names,gmsh_compatible,preserved,v2,binary;
                            parametric,topology,group_lists)
            return nothing
        end
        binary ? _write_mixed_v4_binary(io,m,names,gmsh_compatible,
                                        preserved,wide,group_lists) :
                 _write_mixed_v4(io,m,names,gmsh_compatible,preserved,group_lists)
        isempty(m.periodic_links) || _write_mixed_periodic_v4(io,m,binary,wide)
        if m.partition_data!==nothing && !isempty(m.partition_data.ghost_elements)
            _write_mixed_ghost_elements(
                io,m.partition_data,
                _external_element_tags(m,_block_cell_starts(m)),binary,wide)
        end
        _emit_preserved!(io,preserved,5)
    end
    return path
end

# Writes a file beside its destination and then renames it. The rename in one
# directory replaces the file atomically; a forced mv may remove the
# destination and retry after a failed rename.
function _publish_mixed_msh(content,path::AbstractString)
    target=abspath(path); parent=dirname(target)
    isdir(parent) || throw(ArgumentError(
        "write_mixed_msh: parent directory does not exist: $parent"))
    isdir(target) && throw(ArgumentError(
        "write_mixed_msh: destination is a directory: $target"))
    FilePublish.writer_mktemp(parent) do temporary,io
        content(io)
        flush(io); close(io)
        Base.rename(temporary,target)
    end
    return nothing
end

function _assert_mixed_msh_format(m::MixedMesh,version::Float64,binary::Bool)
    if m.partition_data!==nothing
        m.entity_data!==nothing || throw(ArgumentError(
            "write_mixed_msh: partition metadata requires explicit " *
            "MixedEntityData so partitioned-entity parent links and ghost " *
            "element tags remain stable"))
    end
    if !isempty(m.periodic_links)
        if version==4.1
            m.entity_data!==nothing || throw(ArgumentError(
                "write_mixed_msh: MSH 4.1 periodic metadata requires explicit " *
                "MixedEntityData so entity and external node tags remain stable"))
        else
            _v2_explicit_entities(m)!==nothing || throw(ArgumentError(
                "write_mixed_msh: MSH 2.2 periodic metadata requires per-cell " *
                "elementary-entity tags or compatible MixedEntityData"))
        end
    end
    for (bi,block) in pairs(m.blocks)
        block isa SpecialElementBlock || continue
        record=MSH_SPECIAL_RECORDS[block.msh]
        if version==2.2
            binary && record.variable && throw(ArgumentError(
                "write_mixed_msh: binary MSH 2.2 has no record width for variable-connectivity type $(block.msh)"))
            if binary && record.links===:domains
                for j in 1:_block_ncells(block)
                    if !_missing_ref(block.domain_refs[1,j]) ||
                       !_missing_ref(block.domain_refs[2,j])
                        throw(ArgumentError(
                            "write_mixed_msh: binary MSH 2.2 cannot encode domain links for special type $(block.msh) in block $bi"))
                    end
                end
            end
        else
            record.variable && throw(ArgumentError(
                "write_mixed_msh: MSH 4.1 has no sound variable-connectivity record for type $(block.msh) in Gmsh 4.15.2"))
            for j in 1:_block_ncells(block)
                linked=!_missing_ref(block.parent_refs[j]) ||
                       !_missing_ref(block.domain_refs[1,j]) ||
                       !_missing_ref(block.domain_refs[2,j])
                linked && throw(ArgumentError(
                    "write_mixed_msh: MSH 4.1 cannot encode parent/domain links for special type $(block.msh) in block $bi"))
            end
        end
    end
    return nothing
end

function _write_mixed_periodic_v2(io,m::MixedMesh,layout)
    # Physical selection can retain a periodic surface and its nodes but
    # omit the line and point elements on its boundary. MSH2 has no entity
    # table, so it cannot declare those lower-dimensional relations.
    emitted=Set{Tuple{Int,Int32}}();previous=(-1,Int32(0))
    for ref in layout.order
        entity=(_block_dim(m.blocks[ref.block]),layout.elementary[ref.block][ref.cell])
        entity==previous || (push!(emitted,entity);previous=entity)
    end
    # A file of one part can have a part of the node pairs of a link.
    whole=length(layout.nodes)==size(m.coords,2)
    written=whole ? axes(m.coords,2) : Set(layout.nodes)
    links=[(link,sort!([(Int(layout.node_tags[slave]),Int(layout.node_tags[master]))
                for (slave,master) in zip(link.slave_nodes,link.master_nodes)
                if slave in written && master in written]))
           for link in m.periodic_links if (link.dim,link.slave_entity) in emitted &&
                                           (link.dim,link.master_entity) in emitted]
    whole || filter!(entry->!isempty(entry[2]),links)
    isempty(links) && return nothing
    sort!(links;by=((link,_),)->(link.dim,link.slave_entity,link.master_entity))
    println(io,"\$Periodic")
    println(io,length(links))
    for (link,pairs) in links
        println(io,link.dim," ",link.slave_entity," ",link.master_entity)
        if link.affine!==nothing
            print(io,"Affine")
            for value in link.affine
                @printf(io," %.17g",value)
            end
            println(io)
        end
        println(io,length(pairs))
        for (slave,master) in pairs
            println(io,slave," ",master)
        end
    end
    println(io,"\$EndPeriodic")
    return nothing
end

function _write_mixed_periodic_v4(io,m::MixedMesh,binary::Bool,wide::Bool)
    data=m.entity_data
    data===nothing && throw(ErrorException(
        "write_mixed_msh: internal periodic metadata preflight mismatch"))
    links=sort!(collect(m.periodic_links);
                by=link->(link.dim,link.slave_entity,link.master_entity))
    println(io,"\$Periodic")
    binary ? _write_size_t(io,length(links),wide,"periodic link count") :
             println(io,length(links))
    for link in links
        if binary
            write(io,Int32(link.dim));write(io,link.slave_entity)
            write(io,link.master_entity)
            if link.affine===nothing
                _write_size_t(io,0,wide,"periodic affine count")
            else
                _write_size_t(io,16,wide,"periodic affine count")
                for value in link.affine
                    write(io,value)
                end
            end
        else
            println(io,link.dim," ",link.slave_entity," ",link.master_entity)
            if link.affine===nothing
                println(io,"0")
            else
                print(io,"16")
                for value in link.affine
                    @printf(io," %.17g",value)
                end
                println(io)
            end
        end
        pairs=Vector{NTuple{2,UInt64}}(undef,length(link.slave_nodes))
        for i in eachindex(link.slave_nodes)
            pairs[i]=(data.external_node_tags[link.slave_nodes[i]],
                      data.external_node_tags[link.master_nodes[i]])
        end
        sort!(pairs)
        if binary
            _write_size_t(io,length(pairs),wide,"periodic node-pair count")
            for (slave,master) in pairs
                _write_size_t(io,slave,wide,"periodic node tag")
                _write_size_t(io,master,wide,"periodic node tag")
            end
        else
            println(io,length(pairs))
            for (slave,master) in pairs
                println(io,slave," ",master)
            end
        end
    end
    binary && write(io,UInt8('\n'))
    println(io,"\$EndPeriodic")
    return nothing
end

# Element records are written through a byte buffer: `print(io,a," ",b,...)`
# takes the stream lock and makes a call per token. The bytes are the same.
mutable struct _AsciiOut{T<:IO}
    io::T
    buf::Vector{UInt8}
    n::Int
end

_AsciiOut(io::IO)=_AsciiOut(io,Vector{UInt8}(undef,1<<16),0)

function _aflush!(out::_AsciiOut)
    if out.n>0
        GC.@preserve out unsafe_write(out.io,pointer(out.buf),UInt(out.n))
        out.n=0
    end
    return nothing
end

@inline function _aput!(out::_AsciiOut,c::Char)
    out.n+1>length(out.buf) && _aflush!(out)
    @inbounds out.buf[out.n+1]=UInt8(c); out.n+=1
    return nothing
end

function _aint!(out::_AsciiOut,x::Integer)
    out.n+24>length(out.buf) && _aflush!(out)
    neg=x<0
    u=neg ? UInt64(0)-reinterpret(UInt64,Int64(x)) : UInt64(x)
    digits=1; t=u
    while t>=UInt64(10)
        t=div(t,UInt64(10)); digits+=1
    end
    buf=out.buf; n=out.n
    neg && (n+=1; @inbounds buf[n]=UInt8('-'))
    k=n+digits; t=u
    @inbounds while true
        q=div(t,UInt64(10))
        buf[k]=UInt8('0')+UInt8(t-q*UInt64(10))
        t=q; k-=1
        t==0 && break
    end
    out.n=n+digits
    return nothing
end

# `%.17g` into the buffer: Printf's own formatter, so the text is what
# `@printf(io,"%.17g",x)` writes, without the String that call allocates
# for every number (three or more per node).
const _AFLOAT_FORMAT=Printf.Format("%.17g")
function _afloat!(out::_AsciiOut,x::Float64)
    out.n+32>length(out.buf) && _aflush!(out)
    out.n=Printf.format(out.buf,out.n+1,_AFLOAT_FORMAT,x)-1
    return nothing
end

function _mixed_v2_order(m::MixedMesh)
    starts=Vector{Int}(undef,length(m.blocks)+1); starts[1]=1
    for (bi,block) in pairs(m.blocks)
        starts[bi+1]=try Base.checked_add(starts[bi],_block_ncells(block)) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("write_mixed_msh: element count overflows Int"))
        end
    end
    total=starts[end]-1
    refs=Vector{_MixedCellRef}(undef,total)
    if !any(block->block isa SpecialElementBlock,m.blocks)
        # No links: the order is the storage order.
        for (bi,block) in pairs(m.blocks), cell in 1:_block_ncells(block)
            refs[starts[bi]+cell-1]=_MixedCellRef(bi,cell)
        end
        output_tags=[zeros(Int32,_block_ncells(block)) for block in m.blocks]
        @inbounds for (bi,block) in pairs(m.blocks), cell in 1:_block_ncells(block)
            output_tags[bi][cell]=Int32(starts[bi]+cell-1)
        end
        return refs,output_tags
    end
    indegree=zeros(Int,total)
    dependents=[Int[] for _ in 1:total]
    for (bi,block) in pairs(m.blocks), cell in 1:_block_ncells(block)
        source=starts[bi]+cell-1
        refs[source]=_MixedCellRef(bi,cell)
        block isa SpecialElementBlock || continue
        slot=1
        while true
            link=_special_link(block,cell,slot); link===nothing && break
            slot+=1; _missing_ref(link) && continue
            target=starts[Int(link.block)]+Int(link.cell)-1
            indegree[source]+=1
            push!(dependents[target],source)
        end
    end
    queue=Vector{Int}(undef,total); tail=0
    for i in 1:total
        indegree[i]==0 || continue
        tail+=1; queue[tail]=i
    end
    order=Vector{_MixedCellRef}(undef,total); head=1; written=0
    while head<=tail
        item=queue[head]; head+=1; written+=1; order[written]=refs[item]
        for dependent in dependents[item]
            indegree[dependent]-=1
            if indegree[dependent]==0
                tail+=1; queue[tail]=dependent
            end
        end
    end
    written==total || throw(ArgumentError(
        "write_mixed_msh: element parent/domain links contain a cycle"))
    output_tags=[zeros(Int32,_block_ncells(block)) for block in m.blocks]
    @inbounds for (tag,ref) in pairs(order)
        output_tags[ref.block][ref.cell]=Int32(tag)
    end
    return order,output_tags
end

@inline function _v2_link_tag(output_tags,ref::ElementRef)
    _missing_ref(ref) && return Int32(0)
    return output_tags[Int(ref.block)][Int(ref.cell)]
end

# `Mesh.PreserveNumberingMsh2`: MSH 2.2 emission uses the stored external
# element tags instead of the sequential order positions, so a
# read-modify-write round trip keeps the file's element numbers. Parent and
# domain link fields translate through the same array, staying consistent
# with the emitted tags. A mesh without `entity_data` carries no stored
# numbering — the sequential order positions are its own numbering already.
function _v2_write_tags(m::MixedMesh,output_tags,preserve_numbering::Bool,
                        context::AbstractString)
    preserve_numbering || return output_tags
    data=m.entity_data
    data===nothing && return output_tags
    tags=Vector{Int32}[Vector{Int32}(undef,length(row)) for row in output_tags]
    for (bi,row) in pairs(tags)
        external=data.external_element_tags[bi]
        length(external)==length(row) || throw(ArgumentError(
            "$context: external element tag row $bi length mismatch"))
        @inbounds for j in eachindex(row)
            tag=external[j]
            1<=tag<=typemax(Int32) || throw(ArgumentError(
                "$context: preserved element tag $tag is outside " *
                "1:$(typemax(Int32))"))
            row[j]=Int32(tag)
        end
    end
    return tags
end

function _v2_entity_ids(m::MixedMesh)
    keys=Set{Tuple{Int,Int32}}()
    @inbounds for b in m.blocks
        dim=_block_dim(b); previous=Int32(-1)
        for tag in b.tags
            tag==previous && continue
            previous=tag; push!(keys,(dim,tag))
        end
    end
    counters=zeros(Int,4); ids=Dict{Tuple{Int,Int32},Int}()
    for key in sort!(collect(keys))
        dim=key[1]; counters[dim+1]+=1; ids[key]=counters[dim+1]
    end
    return ids
end

function _v2_explicit_entities(m::MixedMesh)
    m.elementary_entities!==nothing && return m.elementary_entities
    # MSH4, MED and CGNS imports can carry ownership only in the entity
    # table. Its physical memberships apply even without periodic links.
    return m.entity_data===nothing ? nothing : m.entity_data.block_entities
end

# What MSH 2.2 records of the partitions of a mesh. The format has no
# partition entities: a cell names the entity that was partitioned, its
# partition and, with a minus, the partitions that hold a copy of it. Cells
# between two partitions exist in the partitioned mesh only and are left out
# (`writeElementsMSH` in GModelIO_MSH2.cpp).
struct _Msh2Partitions
    elementary::Vector{Vector{Int32}}   # the entity each cell of a block names
    owners::Vector{Vector{Int32}}       # its partition; 0: none, -1: left out
    ghosts::Dict{UInt64,Vector{Int32}}  # partitions with a copy, by element tag
end

function _msh2_partitions(m::MixedMesh)
    partition=m.partition_data
    partition===nothing && return nothing
    data=m.entity_data
    # Placed copies of ghost cells are on the ghost entities, which have the
    # dimension of the mesh.
    ghost_entities=Set(first.(partition.ghost_entities))
    top=maximum(_block_dim,m.blocks;init=0)
    elementary=Vector{Int32}[];owners=Vector{Int32}[]
    for (block,entities) in zip(m.blocks,data.block_entities)
        dim=_block_dim(block)
        named=Vector{Int32}(undef,length(entities));parts=similar(named)
        name=part=Int32(0)
        for j in eachindex(entities)
            if j==1 || entities[j]!=entities[j-1]
                entity=get(partition.entities,(dim,Int(entities[j])),nothing)
                if entity===nothing
                    name=entities[j]
                    part=dim==top && name in ghost_entities ? Int32(-1) : Int32(0)
                else
                    name=entity.parent[2]
                    part=entity.parent[1]==dim ? only(entity.partitions) : Int32(-1)
                end
            end
            named[j]=name;parts[j]=part
        end
        push!(elementary,named);push!(owners,parts)
    end
    ghosts=Dict{UInt64,Vector{Int32}}();starts=_block_cell_starts(m)
    for record in partition.ghost_elements
        block=searchsortedlast(starts,Int(record.element))
        ghosts[data.external_element_tags[block][record.element-starts[block]+1]]=
            record.ghost_partitions
    end
    return _Msh2Partitions(elementary,owners,ghosts)
end

# Gmsh's MSH2 writer emits a cell once for each group of its entity, in the
# order of the entity's list and numbered consecutively, and lists the nodes of
# the reversed cell for a group that holds the entity reversed
# (`writeElementMSH` in GModelIO_MSH2.cpp). Returns the groups of the entities
# whose cells need more than one record with their own tag, or `nothing` when
# there is none. With linked special records a cell has one record, which names
# its first group.
function _v2_groups(m::MixedMesh,explicit,group_lists)
    data=m.entity_data
    (explicit===nothing || data===nothing) && return nothing
    single=any(block->block isa SpecialElementBlock,m.blocks)
    lists=Dict{Tuple{Int,Int32},Vector{Int32}}()
    for entities in (data.entities,m.partition_data===nothing ? nothing : m.partition_data.entities)
        entities===nothing && continue
        for entity in values(entities)
            groups=_msh4_write_physicals(entity,group_lists)
            (isempty(groups) || (length(groups)==1 && groups[1]>=0)) && continue
            groups=unique(groups)
            if single
                filter!(!iszero,groups);isempty(groups) || resize!(groups,1)
            end
            (isempty(groups) || (length(groups)==1 && groups[1]>=0)) && continue
            lists[(entity.dim,entity.tag)]=groups
        end
    end
    return isempty(lists) ? nothing : lists
end

# The contents of the `$Elements` section and the numbers it uses. `order` has
# the cells that are written, `write_tags` the number of the first record of
# each cell (0 for a cell left out), `nodes` the nodes that are written, by
# number, and `node_tags` the number of each node. `ungrouped` cells have one
# record without a group (`Mesh.SaveAll`). The cells of a `split` mesh are in the
# order of its parts, and the nodes keep their numbers in all files. Other
# numbers start at `first_tags`, of nodes and of elements.
function _mixed_v2_layout(m::MixedMesh,preserve_numbering::Bool,group_lists=nothing;
                          partitions=_msh2_partitions(m),split::Bool=false,
                          ungrouped::Bool=false,first_tags=(1,1))
    _assert_mixed_structure(m,"write_mixed_msh")
    explicit=_v2_explicit_entities(m)
    lists=ungrouped ? nothing : _v2_groups(m,explicit,group_lists)
    order,output_tags=_mixed_v2_order(m)
    if partitions!==nothing
        owner(ref)=partitions.owners[ref.block][ref.cell]
        filter!(ref->owner(ref)>=split,order)
        split && sort!(order;by=owner)
    end
    write_tags=_v2_write_tags(m,output_tags,preserve_numbering,"write_mixed_msh")
    nel=length(order);kept_numbers=write_tags!==output_tags
    if lists!==nothing || partitions!==nothing
        nel=0
        @inbounds for ref in order
            records=_v2_records(m,explicit,lists,ref)
            nel<typemax(Int32)-records || throw(ArgumentError(
                "write_mixed_msh: MSH 2.2 element count exceeds the 32-bit tag range"))
            kept_numbers || (write_tags[ref.block][ref.cell]=Int32(nel+1))
            nel+=records
        end
    end
    if partitions!==nothing
        for (tags,owners) in zip(write_tags,partitions.owners), j in eachindex(tags)
            owners[j]>=split || (tags[j]=0)
        end
        split || _v2_assert_rows_written(m,write_tags)
    end
    max(nel+first_tags[2],size(m.coords,2)+first_tags[1])<=Int64(typemax(Int32))+1 ||
        throw(ArgumentError("write_mixed_msh: the numbers from $first_tags exceed the " *
                            "32-bit tag range of MSH 2.2"))
    if !kept_numbers && first_tags[2]>1
        for tags in write_tags, j in eachindex(tags)
            iszero(tags[j]) || (tags[j]+=Int32(first_tags[2]-1))
        end
    end
    elementary=partitions!==nothing ? partitions.elementary :
        explicit!==nothing ? explicit : _v2_legacy_entities(m)
    reversed=Dict{Int,Vector{Int}}()
    lists===nothing || for ((dim,_),groups) in lists
        any(<(0),groups) || continue
        for block in m.blocks
            block isa ElementBlock && _block_dim(block)==dim &&
                get!(()->_mixed_reverse_permutation(block.msh),reversed,block.msh)
        end
    end
    nodes=axes(m.coords,2)
    node_tags=(preserve_numbering || split) && m.entity_data!==nothing ? _v2_node_tags(m) :
        nodes.+(first_tags[1]-1)
    issorted(node_tags) || (nodes=sortperm(node_tags))
    return (;nel,explicit,elementary,lists,partitions,order,write_tags,kept_numbers,nodes,node_tags,
            reversed,ungrouped)
end

# The number of records of a cell.
@inline function _v2_records(m::MixedMesh,explicit,lists,ref::_MixedCellRef)
    lists===nothing && return 1
    groups=get(lists,(_block_dim(m.blocks[ref.block]),explicit[ref.block][ref.cell]),nothing)
    return groups===nothing ? 1 : length(groups)
end

# The layout of one file of a split mesh (`Mesh.PartitionSplitMeshFiles`): the
# cells of a part and their nodes. `stamp` has the last part of each node.
function _v2_part_layout(m::MixedMesh,layout,part::Int,stamp::Vector{Int32})
    owner(ref::_MixedCellRef)=layout.partitions.owners[ref.block][ref.cell]
    owner(number::Int)=number
    cells=layout.order[searchsorted(layout.order,part;by=owner)]
    nel=0;nodes=Int[]
    for ref in cells
        nel+=_v2_records(m,layout.explicit,layout.lists,ref)
        _v2_stamp_nodes!(nodes,stamp,m.blocks[ref.block],ref.cell,Int32(part))
    end
    return merge(layout,(;nel,order=cells,nodes=sort!(nodes;by=node->layout.node_tags[node])))
end

function _v2_stamp_nodes!(nodes,stamp,block,cell::Int,part::Int32)
    for i in 1:_cell_arity(block,cell)
        node=Int(_cell_node(block,cell,i))
        stamp[node]==part || (stamp[node]=part;push!(nodes,node))
    end
    return nothing
end

# The entities of a mesh without a record of them: one for each physical tag.
function _v2_legacy_entities(m::MixedMesh)
    ids=_v2_entity_ids(m)
    return map(m.blocks) do block
        dim=_block_dim(block);tags=block.tags
        named=Vector{Int32}(undef,length(tags));id=Int32(0)
        for j in eachindex(tags)
            (j==1 || tags[j]!=tags[j-1]) && (id=Int32(ids[(dim,tags[j])]))
            named[j]=id
        end
        named
    end
end

function _v2_node_tags(m::MixedMesh)
    tags=m.entity_data.external_node_tags
    all(tag->1<=tag<=typemax(Int32),tags) || throw(ArgumentError(
        "write_mixed_msh: a preserved node tag is outside 1:$(typemax(Int32))"))
    return Int32.(tags)
end

# A kept view section must not have a row for a cell that is left out.
function _v2_assert_rows_written(m::MixedMesh,write_tags)
    isempty(m.data_sections) && isempty(m.ancillary_sections) && return nothing
    left=Set{UInt64}();starts=_block_cell_starts(m)
    for (tags,numbers) in zip(m.entity_data.external_element_tags,write_tags), j in eachindex(tags)
        numbers[j]==0 && push!(left,tags[j])
    end
    isempty(left) && return nothing
    refuse()=throw(ArgumentError(
        "write_mixed_msh: MSH 2.2 leaves out the cells between partitions, but " *
        "a view section has rows for them; write MSH 4.1"))
    for section in m.data_sections, element in section.elements
        block=searchsortedlast(starts,Int(element))
        write_tags[block][element-starts[block]+1]==0 && refuse()
    end
    for section in m.ancillary_sections
        section.uid_context!==nothing && section.name in ("ElementData","ElementNodeData") || continue
        any(in(left),_msh_uid_decode(section).tags) && refuse()
    end
    return nothing
end

# A row with values at the nodes of a cell names the first record of the cell,
# which lists the reversed cell when its first group holds the entity
# reversed. Returns the node order of that record for these cells, by element
# tag.
function _v2_row_orders(m::MixedMesh,layout)
    orders=Dict{UInt64,Vector{Int}}()
    isempty(layout.reversed) && return orders
    for ref in layout.order
        block=m.blocks[ref.block]
        groups=get(layout.lists,(_block_dim(block),layout.explicit[ref.block][ref.cell]),nothing)
        groups===nothing || groups[1]>=0 || (orders[
            m.entity_data.external_element_tags[ref.block][ref.cell]]=layout.reversed[block.msh])
    end
    return orders
end

# The values of rows that hold `components` numbers at each of the first nodes
# of a cell (its corners or all nodes), in the order of the records.
function _v2_ordered_values(tags,row_nodes,values,components::Int,orders)
    isempty(orders) && return values
    result=copy(values);offset=0
    for (row,tag) in pairs(tags)
        count=Int(row_nodes[row]);order=get(orders,tag,nothing)
        order===nothing || for i in 1:count, component in 1:components
            result[offset+(i-1)*components+component]=
                values[offset+(order[i]-1)*components+component]
        end
        offset+=count*components
    end
    return result
end

# The links of a special record to its parent or to the two cells whose
# boundary it is.
function _v2_links(block::SpecialElementBlock,cell::Int,write_tags)
    links=MSH_SPECIAL_RECORDS[block.msh].links
    links===:parent && !_missing_ref(block.parent_refs[cell]) &&
        return (_v2_link_tag(write_tags,block.parent_refs[cell]),)
    links===:domains && !_missing_ref(block.domain_refs[1,cell]) &&
        return (_v2_link_tag(write_tags,block.domain_refs[1,cell]),
                _v2_link_tag(write_tags,block.domain_refs[2,cell]))
    return ()
end
_v2_links(::ElementBlock,::Int,write_tags)=()

@inline function _v2_ghosts(m::MixedMesh,partitions::_Msh2Partitions,ref::_MixedCellRef)
    isempty(partitions.ghosts) && return nothing
    return get(partitions.ghosts,m.entity_data.external_element_tags[ref.block][ref.cell],nothing)
end

# The number of tags of a record: the group and the entity, then the count of
# partitions, the owner and the ghosts, then the links. An ASCII record with
# links names its partitions in any case; the binary form of Tessella and Gmsh
# has the parent directly after the entity.
@inline function _v2_tag_count(m::MixedMesh,layout,ref::_MixedCellRef,links,binary::Bool)
    partitions=layout.partitions
    owner=partitions===nothing ? Int32(0) : partitions.owners[ref.block][ref.cell]
    if owner==0
        return 2+(links===() || binary ? 0 : 2)+length(links)
    end
    ghosts=_v2_ghosts(m,partitions,ref)
    return 4+(ghosts===nothing ? 0 : length(ghosts))+length(links)
end

# Appends the numbers of one record to `out`: the number of the cell, in ASCII
# files its type and the count of its tags, the tags and the nodes.
@inline function _v2_record!(out::Vector{Int32},m::MixedMesh,layout,block,ref::_MixedCellRef,
                             group::Int32,copy::Int,binary::Bool)
    j=ref.cell;links=_v2_links(block,j,layout.write_tags)
    # the records of a cell that keeps its number (Mesh.PreserveNumberingMsh2) share it
    push!(out,layout.write_tags[ref.block][j]+(layout.kept_numbers ? Int32(0) : Int32(copy-1)))
    if !binary
        push!(out,Int32(block.msh))
        push!(out,Int32(_v2_tag_count(m,layout,ref,links,false)))
    end
    push!(out,abs(group));push!(out,layout.elementary[ref.block][j])
    partitions=layout.partitions
    owner=partitions===nothing ? Int32(0) : partitions.owners[ref.block][j]
    if owner!=0
        ghosts=_v2_ghosts(m,partitions,ref)
        push!(out,Int32(1+(ghosts===nothing ? 0 : length(ghosts))));push!(out,owner)
        ghosts===nothing || for part in ghosts
            push!(out,-part)
        end
    elseif links!==() && !binary
        push!(out,Int32(1));push!(out,Int32(0))
    end
    for link in links
        push!(out,link)
    end
    arity=_cell_arity(block,j);node_tags=layout.node_tags
    block isa SpecialElementBlock && MSH_SPECIAL_RECORDS[block.msh].variable && push!(out,Int32(arity))
    if group<0
        block isa ElementBlock || throw(ArgumentError(
            "write_mixed_msh: MSH 2.2 cannot list the nodes of a reversed cell of type $(block.msh)"))
        for i in layout.reversed[block.msh]
            push!(out,Int32(node_tags[_cell_node(block,j,i)]))
        end
    else
        for i in 1:arity
            push!(out,Int32(node_tags[_cell_node(block,j,i)]))
        end
    end
    return nothing
end

# Writes the records of the cells `order[position:last]` that are in the block
# of the first one. Returns the position after them.
function _v2_block_records!(sink,buffer::Vector{Int32},m::MixedMesh,layout,block,
                            position::Int,last::Int,binary::Bool)
    order=layout.order;index=order[position].block;dim=_block_dim(block)
    lists=layout.lists;groups=nothing;entity=Int32(0);listed=false
    @inbounds while position<=last && order[position].block==index
        ref=order[position];position+=1
        if lists!==nothing
            current=layout.explicit[index][ref.cell]
            if !listed || current!=entity
                entity=current;listed=true
                groups=get(lists,(dim,entity),nothing)
            end
        end
        if groups===nothing
            group=layout.ungrouped ? Int32(0) : block.tags[ref.cell]
            _v2_record!(buffer,m,layout,block,ref,group,1,binary)
            _v2_flush!(sink,buffer,false)
        else
            for copy in eachindex(groups)
                _v2_record!(buffer,m,layout,block,ref,groups[copy],copy,binary)
                _v2_flush!(sink,buffer,false)
            end
        end
    end
    return position
end

# ASCII records go out one by one, binary ones in large pieces.
@inline function _v2_flush!(out::_AsciiOut,buffer::Vector{Int32},last::Bool)
    isempty(buffer) && return nothing
    for (i,value) in pairs(buffer)
        i==1 || _aput!(out,' ')
        _aint!(out,value)
    end
    _aput!(out,'\n');empty!(buffer)
    return nothing
end
@inline function _v2_flush!(io::IO,buffer::Vector{Int32},last::Bool)
    (last || length(buffer)>=1<<14) || return nothing
    write(io,buffer);empty!(buffer)
    return nothing
end

# A binary file states the type and the number of tags once for a run of
# records. Returns the last cell of the run and its number of records.
function _v2_binary_run(m::MixedMesh,layout,position::Int)
    order=layout.order
    shape(ref)=(m.blocks[ref.block].msh,_v2_tag_count(m,layout,ref,
        _v2_links(m.blocks[ref.block],ref.cell,layout.write_tags),true))
    head=shape(order[position]);last=position;records=0
    while true
        ref=order[last]
        records+=_v2_records(m,layout.explicit,layout.lists,ref)
        (last<length(order) && shape(order[last+1])==head) || break
        last+=1
    end
    return last,records,head
end

function _write_v2_elements(io,m::MixedMesh,layout,binary::Bool)
    println(io,"\$Elements"); println(io,layout.nel)
    order=layout.order;buffer=Int32[]
    sink=binary ? io : _AsciiOut(io)
    position=1
    while position<=length(order)
        last=length(order)
        if binary
            last,records,(type,ntags)=_v2_binary_run(m,layout,position)
            write(io,Int32(type)); write(io,Int32(records)); write(io,Int32(ntags))
        end
        while position<=last
            position=_v2_block_records!(sink,buffer,m,layout,
                m.blocks[order[position].block],position,last,binary)
        end
        _v2_flush!(sink,buffer,true)
    end
    binary ? write(io,UInt8('\n')) : _aflush!(sink)
    println(io,"\$EndElements")
    return nothing
end

# The `$Nodes` section, or with `Mesh.SaveParametric` `$ParametricNodes`: the
# entity of each node and its parameters. A node of a Curve has one and a node
# of a Surface two; like Gmsh, the file has 0 where the mesh has none.
function _write_v2_nodes(io,m::MixedMesh,layout,binary::Bool,parametric::Bool)
    data=m.entity_data
    parametric && data===nothing && throw(ArgumentError(
        "write_mixed_msh: parametric nodes require the entities of the nodes " *
        "(MixedMesh.entity_data)"))
    section=parametric ? "ParametricNodes" : "Nodes"
    println(io,"\$",section); println(io,length(layout.nodes))
    out=_AsciiOut(io)
    for i in layout.nodes
        x,y,z=m.coords[1,i],m.coords[2,i],m.coords[3,i]
        tag=Int32(layout.node_tags[i])
        if binary
            write(io,tag,x,y,z)
        else
            _aint!(out,tag)
            for value in (x,y,z)
                _aput!(out,' '); _afloat!(out,value)
            end
        end
        if parametric
            dim,entity=data.node_entities[i];values=data.node_parametric[i]
            values===nothing || length(values)==dim || throw(ArgumentError(
                "write_mixed_msh: node $tag of dimension-$dim entity $entity " *
                "has $(length(values)) parameters"))
            if binary
                write(io,Int32(dim),Int32(entity))
            else
                _aput!(out,' '); _aint!(out,dim); _aput!(out,' '); _aint!(out,entity)
            end
            for k in 1:(dim in (1,2) ? dim : 0)
                value=values===nothing ? 0.0 : Float64(values[k])
                binary ? write(io,value) : (_aput!(out,' '); _afloat!(out,value))
            end
        end
        binary || _aput!(out,'\n')
    end
    binary ? write(io,UInt8('\n')) : _aflush!(out)
    println(io,"\$End",section)
    return nothing
end

# The `$Entities` section of MSH 2.2 (`Mesh.SaveTopology`): the boundary of
# each entity with its orientation, and the groups. A mesh without a record of
# its entities lists the ones that its elements name.
function _write_v2_topology(io,m::MixedMesh,layout,group_lists)
    rows=[Dict{Int32,Tuple{Vector{Int32},Vector{Int32}}}() for _ in 0:3]
    data=m.entity_data
    if data===nothing
        for (block,named) in zip(m.blocks,layout.elementary), j in eachindex(named)
            named[j]>0 || continue
            groups=get!(()->(Int32[],Int32[]),rows[_block_dim(block)+1],named[j])[2]
            block.tags[j]==0 || block.tags[j] in groups || push!(groups,block.tags[j])
        end
    else
        partition=m.partition_data
        for entities in (data.entities,partition===nothing ? nothing : partition.entities)
            entities===nothing || for entity in values(entities)
                bounds=filter(!iszero,entity.boundaries)
                rows[entity.dim+1][entity.tag]=(entity.dim==1 ? abs.(bounds) : bounds,
                    _msh4_write_physicals(entity,group_lists))
            end
        end
        # Ghost entities have neither a boundary nor a group.
        partition===nothing || for (tag,_) in partition.ghost_entities
            rows[maximum(_block_dim,m.blocks)+1][tag]=(Int32[],Int32[])
        end
    end
    println(io,"\$Entities"); println(io,join(length.(rows)," "))
    for dim in 0:3, tag in sort!(collect(keys(rows[dim+1])))
        bounds,groups=rows[dim+1][tag]
        print(io,tag," ")
        dim==0 || (print(io,length(bounds)," "); foreach(bound->print(io,bound," "),bounds))
        print(io,length(groups)," "); foreach(group->print(io,group," "),groups)
        println(io)
    end
    println(io,"\$EndEntities")
    return nothing
end

function _write_mixed_binary_format(io,version::AbstractString,data_size::Int)
    println(io,"\$MeshFormat")
    println(io,version," 1 ",data_size)
    write(io,Int32(1)); write(io,UInt8('\n'))
    println(io,"\$EndMeshFormat")
    return nothing
end

function _write_mixed_v2(io,m::MixedMesh,names,gmsh_compatible::Bool,preserved,layout,
                         binary::Bool;parametric::Bool=false,topology::Bool=false,
                         group_lists=nothing)
    if binary
        _write_mixed_binary_format(io,"2.2",8)
    else
        println(io,"\$MeshFormat"); println(io,"2.2 0 8"); println(io,"\$EndMeshFormat")
    end
    _emit_preserved!(io,preserved,0)
    _write_mixed_physical_names(io,names,gmsh_compatible)
    _emit_preserved!(io,preserved,1)
    topology && _write_v2_topology(io,m,layout,group_lists)
    _write_v2_nodes(io,m,layout,binary,parametric)
    _emit_preserved!(io,preserved,3)
    _write_v2_elements(io,m,layout,binary)
    _emit_preserved!(io,preserved,4)
    isempty(m.periodic_links) || _write_mixed_periodic_v2(io,m,layout)
    _emit_preserved!(io,preserved,5)
    return nothing
end

struct _MixedWriteGroup
    dim::Int
    entity::Int
    msh::Int
    cells::Vector{_MixedCellRef}
end

struct _MixedWriteEntity
    dim::Int
    tag::Int
    physical::Int32
    bounds::NTuple{6,Float64}
end

@inline function _grow_bounds!(bounds::Vector{Float64},m::MixedMesh,
                               b::MixedElementBlock,j::Int)
    @inbounds for i in 1:_cell_arity(b,j)
        n=_cell_node(b,j,i); x=m.coords[1,n]; y=m.coords[2,n]; z=m.coords[3,n]
        bounds[1]=min(bounds[1],x); bounds[2]=min(bounds[2],y); bounds[3]=min(bounds[3],z)
        bounds[4]=max(bounds[4],x); bounds[5]=max(bounds[5],y); bounds[6]=max(bounds[6],z)
    end
    return nothing
end

function _all_mixed_bounds(m::MixedMesh)
    size(m.coords,2)==0 && return (0.0,0.0,0.0,0.0,0.0,0.0)
    bounds=Float64[Inf,Inf,Inf,-Inf,-Inf,-Inf]
    @inbounds for i in axes(m.coords,2)
        x=m.coords[1,i]; y=m.coords[2,i]; z=m.coords[3,i]
        bounds[1]=min(bounds[1],x); bounds[2]=min(bounds[2],y); bounds[3]=min(bounds[3],z)
        bounds[4]=max(bounds[4],x); bounds[5]=max(bounds[5],y); bounds[6]=max(bounds[6],z)
    end
    return Tuple(bounds)
end

function _mixed_v4_layout(m::MixedMesh)
    raw_groups=Dict{Tuple{Int,Int32,Int},Vector{_MixedCellRef}}()
    entity_bounds=Dict{Tuple{Int,Int32},Vector{Float64}}()
    point_cells=_MixedCellRef[]
    @inbounds for (bi,b) in pairs(m.blocks)
        dim=_block_dim(b)
        for j in 1:_block_ncells(b)
            ref=_MixedCellRef(bi,j)
            if dim==0
                push!(point_cells,ref)
            else
                key=(dim,b.tags[j],b.msh)
                cells=get!(raw_groups,key) do
                    _MixedCellRef[]
                end
                push!(cells,ref)
                entity_key=(dim,b.tags[j])
                bounds=get!(entity_bounds,entity_key) do
                    Float64[Inf,Inf,Inf,-Inf,-Inf,-Inf]
                end
                _grow_bounds!(bounds,m,b,j)
            end
        end
    end
    sort!(point_cells;lt=(a,b)->_mixed_cell_lt(m,a,b),alg=MergeSort)
    entity_ids=Dict{Tuple{Int,Int32},Int}(); counters=zeros(Int,4)
    for key in sort!(collect(keys(entity_bounds)))
        dim=key[1]; counters[dim+1]+=1; entity_ids[key]=counters[dim+1]
    end
    entities=_MixedWriteEntity[]; groups=_MixedWriteGroup[]
    for ref in point_cells
        counters[1]+=1; entity=counters[1]
        b=m.blocks[ref.block]; n=_cell_node(b,ref.cell,1)
        x=m.coords[1,n]; y=m.coords[2,n]; z=m.coords[3,n]
        push!(entities,_MixedWriteEntity(0,entity,b.tags[ref.cell],(x,y,z,x,y,z)))
        push!(groups,_MixedWriteGroup(0,entity,b.msh,_MixedCellRef[ref]))
    end
    for key in sort!(collect(keys(entity_bounds)))
        dim,physical=key; entity=entity_ids[key]
        push!(entities,_MixedWriteEntity(dim,entity,physical,Tuple(entity_bounds[key])))
    end
    for (key,cells) in sort!(collect(raw_groups);by=first)
        dim,physical,msh=key
        sort!(cells;lt=(a,b)->_mixed_cell_lt(m,a,b),alg=MergeSort)
        push!(groups,_MixedWriteGroup(dim,entity_ids[(dim,physical)],msh,cells))
    end
    node_owner=(3,0)
    if size(m.coords,2)>0
        if isempty(groups)
            counters[4]+=1
            node_owner=(3,counters[4])
            push!(entities,_MixedWriteEntity(
                3,node_owner[2],Int32(0),_all_mixed_bounds(m)))
        else
            highest=maximum(group.dim for group in groups)
            candidates=filter(group->group.dim==highest,groups)
            sort!(candidates;by=group->(group.entity,group.msh))
            owner=first(candidates)
            node_owner=(owner.dim,owner.entity)
        end
    end
    sort!(entities;by=e->(e.dim,e.tag))
    sort!(groups;by=g->(g.dim,g.entity,g.msh))
    return entities,groups,node_owner
end

function _mixed_v4_elementary_layout(m::MixedMesh)
    elementary=m.elementary_entities
    elementary===nothing && throw(ErrorException(
        "write_mixed_msh: internal elementary layout requested without metadata"))
    raw_groups=Dict{Tuple{Int,Int32,Int},Vector{_MixedCellRef}}()
    entity_bounds=Dict{Tuple{Int,Int32},Vector{Float64}}()
    entity_physical=Dict{Tuple{Int,Int32},Int32}()
    @inbounds for (block_index,block) in pairs(m.blocks)
        dim=_block_dim(block)
        for cell in 1:_block_ncells(block)
            entity=elementary[block_index][cell]
            entity>0 || throw(ArgumentError(
                "write_mixed_msh: MSH 4.1 conversion requires positive " *
                "elementary-entity tags; block $block_index cell $cell has $entity"))
            entity_key=(dim,entity)
            physical=block.tags[cell]
            previous=get(entity_physical,entity_key,nothing)
            (previous===nothing || previous==physical) || throw(ArgumentError(
                "write_mixed_msh: MSH2 entity ($dim,$entity) has conflicting " *
                "legacy physical tags $previous and $physical; MSH4 entity-level " *
                "membership cannot preserve that per-cell difference"))
            entity_physical[entity_key]=physical
            bounds=get!(entity_bounds,entity_key) do
                Float64[Inf,Inf,Inf,-Inf,-Inf,-Inf]
            end
            _grow_bounds!(bounds,m,block,cell)
            cells=get!(raw_groups,(dim,entity,block.msh)) do
                _MixedCellRef[]
            end
            push!(cells,_MixedCellRef(block_index,cell))
        end
    end

    entities=_MixedWriteEntity[]
    for key in sort!(collect(keys(entity_bounds)))
        dim,entity=key;bounds=entity_bounds[key]
        if dim==0
            all(isequal(bounds[index],bounds[index+3]) for index in 1:3) ||
                throw(ArgumentError(
                    "write_mixed_msh: MSH2 point entity $entity spans multiple coordinates"))
        end
        push!(entities,_MixedWriteEntity(
            dim,Int(entity),entity_physical[key],Tuple(bounds)))
    end
    groups=_MixedWriteGroup[]
    for (key,cells) in sort!(collect(raw_groups);by=first)
        dim,entity,msh=key
        sort!(cells;lt=(a,b)->_mixed_cell_lt(m,a,b),alg=MergeSort)
        push!(groups,_MixedWriteGroup(dim,Int(entity),msh,cells))
    end

    node_owner=(3,0)
    if size(m.coords,2)>0
        if isempty(groups)
            node_owner=(3,1)
            push!(entities,_MixedWriteEntity(
                3,1,Int32(0),_all_mixed_bounds(m)))
        else
            highest=maximum(group.dim for group in groups)
            candidates=filter(group->group.dim==highest,groups)
            sort!(candidates;by=group->(group.entity,group.msh))
            owner=first(candidates)
            node_owner=(owner.dim,owner.entity)
        end
    end
    sort!(entities;by=entity->(entity.dim,entity.tag))
    sort!(groups;by=group->(group.dim,group.entity,group.msh))
    return entities,groups,node_owner
end

function _write_mixed_entity(io,entity::_MixedWriteEntity)
    if entity.dim==0
        @printf(io,"%d %.17g %.17g %.17g %d",entity.tag,
                entity.bounds[1],entity.bounds[2],entity.bounds[3],
                entity.physical==0 ? 0 : 1)
        entity.physical==0 || print(io," ",entity.physical)
        println(io)
    else
        @printf(io,"%d %.17g %.17g %.17g %.17g %.17g %.17g %d",
                entity.tag,entity.bounds...,entity.physical==0 ? 0 : 1)
        entity.physical==0 || print(io," ",entity.physical)
        println(io," 0")
    end
    return nothing
end

function _mixed_entity_encoded_boundaries(entity::MixedEntity,max_curve_tag::Int)
    encoded=copy(entity.boundaries)
    isempty(entity.embedded_curves) && return encoded
    entity.dim==2 || throw(ArgumentError(
        "write_mixed_msh: only surface entities can encode embedded curves"))
    max_curve_tag>0 || throw(ArgumentError(
        "write_mixed_msh: embedded curves require declared curve entities"))
    for curve in entity.embedded_curves
        fake=Int64(max_curve_tag)+Int64(curve)
        fake<=typemax(Int32) || throw(ArgumentError(
            "write_mixed_msh: Gmsh's embedded Curve[$curve] encoding for " *
            "Surface[$(entity.tag)] exceeds the signed 32-bit entity-tag limit"))
        push!(encoded,Int32(fake))
    end
    return encoded
end

# The groups of an entity as a file lists them: those that the model holds in
# another order, with a sign or with group zero (`group_lists`), or its own.
@inline function _msh4_write_physicals(entity,group_lists)
    group_lists===nothing && return entity.signed_physical_tags
    return get(group_lists.memberships,(entity.dim,Int(entity.tag)),entity.signed_physical_tags)
end

function _write_mixed_entity(io,entity::MixedEntity,max_curve_tag::Int,group_lists=nothing)
    tags=_msh4_write_physicals(entity,group_lists)
    nphysical=length(tags)
    if entity.dim==0
        @printf(io,"%d %.17g %.17g %.17g %d",entity.tag,
                entity.bbox[1],entity.bbox[2],entity.bbox[3],nphysical)
        for physical in tags
            print(io," ",physical)
        end
        println(io)
    else
        encoded_boundaries=_mixed_entity_encoded_boundaries(entity,max_curve_tag)
        @printf(io,"%d %.17g %.17g %.17g %.17g %.17g %.17g %d",
                entity.tag,entity.bbox...,nphysical)
        for physical in tags
            print(io," ",physical)
        end
        print(io," ",length(encoded_boundaries))
        for boundary in encoded_boundaries
            print(io," ",boundary)
        end
        println(io)
    end
    return nothing
end

function _write_mixed_entity_binary(io,entity::_MixedWriteEntity,wide::Bool)
    write(io,Int32(entity.tag))
    ncoordinates=entity.dim==0 ? 3 : 6
    @inbounds for i in 1:ncoordinates
        write(io,entity.bounds[i])
    end
    nphysical=entity.physical==0 ? 0 : 1
    _write_size_t(io,nphysical,wide,"entity physical-tag count")
    nphysical==0 || write(io,entity.physical)
    entity.dim==0 || _write_size_t(io,0,wide,"entity boundary count")
    return nothing
end

function _write_mixed_entity_binary(io,entity::MixedEntity,max_curve_tag::Int,
                                    wide::Bool,group_lists=nothing)
    write(io,Int32(entity.tag))
    ncoordinates=entity.dim==0 ? 3 : 6
    @inbounds for i in 1:ncoordinates
        write(io,entity.bbox[i])
    end
    tags=_msh4_write_physicals(entity,group_lists)
    _write_size_t(io,length(tags),wide,
                  "entity physical-tag count")
    for physical in tags
        write(io,physical)
    end
    if entity.dim>0
        encoded_boundaries=_mixed_entity_encoded_boundaries(entity,max_curve_tag)
        _write_size_t(io,length(encoded_boundaries),wide,"entity boundary count")
        for boundary in encoded_boundaries
            write(io,boundary)
        end
    end
    return nothing
end

function _write_mixed_partitioned_entity(io,entity::MixedEntity,
                                         max_curve_tag::Int,group_lists=nothing)
    print(io,entity.tag," ",entity.parent[1]," ",entity.parent[2]," ",
          length(entity.partitions))
    for partition in entity.partitions
        print(io," ",partition)
    end
    ncoordinates=entity.dim==0 ? 3 : 6
    @inbounds for i in 1:ncoordinates
        @printf(io," %.17g",entity.bbox[i])
    end
    tags=_msh4_write_physicals(entity,group_lists)
    print(io," ",length(tags))
    for physical in tags
        print(io," ",physical)
    end
    if entity.dim>0
        encoded_boundaries=_mixed_entity_encoded_boundaries(
            entity,max_curve_tag)
        print(io," ",length(encoded_boundaries))
        for boundary in encoded_boundaries
            print(io," ",boundary)
        end
    end
    println(io)
    return nothing
end

function _write_mixed_partitioned_entity_binary(io,entity::MixedEntity,
                                                max_curve_tag::Int,wide::Bool,group_lists=nothing)
    write(io,entity.tag)
    write(io,Int32(entity.parent[1])); write(io,entity.parent[2])
    _write_size_t(io,length(entity.partitions),wide,
                  "partitioned-entity partition count")
    for partition in entity.partitions
        write(io,partition)
    end
    ncoordinates=entity.dim==0 ? 3 : 6
    @inbounds for i in 1:ncoordinates
        write(io,entity.bbox[i])
    end
    tags=_msh4_write_physicals(entity,group_lists)
    _write_size_t(io,length(tags),wide,
                  "partitioned-entity physical-tag count")
    for physical in tags
        write(io,physical)
    end
    if entity.dim>0
        encoded_boundaries=_mixed_entity_encoded_boundaries(
            entity,max_curve_tag)
        _write_size_t(io,length(encoded_boundaries),wide,
                      "partitioned-entity boundary count")
        for boundary in encoded_boundaries
            write(io,boundary)
        end
    end
    return nothing
end

function _write_mixed_partitioned_entities(io,pdata::MixedPartitionData,
                                           binary::Bool,wide::Bool,group_lists=nothing)
    entities=sort!(collect(values(pdata.entities));by=e->(e.dim,e.tag))
    counts=zeros(Int,4)
    for entity in entities
        counts[entity.dim+1]+=1
    end
    max_curve_tag=maximum(
        (Int(entity.tag) for entity in entities if entity.dim==1);init=0)
    println(io,"\$PartitionedEntities")
    if binary
        _write_size_t(io,pdata.num_partitions,wide,"partition count")
        _write_size_t(io,length(pdata.ghost_entities),wide,"ghost-entity count")
        for (tag,partition) in pdata.ghost_entities
            write(io,tag); write(io,partition)
        end
        for count in counts
            _write_size_t(io,count,wide,"partitioned-entity count")
        end
        for entity in entities
            _write_mixed_partitioned_entity_binary(io,entity,max_curve_tag,wide,group_lists)
        end
        write(io,UInt8('\n'))
    else
        println(io,pdata.num_partitions)
        println(io,length(pdata.ghost_entities))
        for (tag,partition) in pdata.ghost_entities
            println(io,tag," ",partition)
        end
        println(io,join(counts," "))
        for entity in entities
            _write_mixed_partitioned_entity(io,entity,max_curve_tag,group_lists)
        end
    end
    println(io,"\$EndPartitionedEntities")
    return nothing
end

function _write_mixed_ghost_elements(io,pdata::MixedPartitionData,
                                     element_tags::Vector{UInt64},
                                     binary::Bool,wide::Bool)
    isempty(pdata.ghost_elements) && return nothing
    println(io,"\$GhostElements")
    if binary
        _write_size_t(io,length(pdata.ghost_elements),wide,"ghost-element count")
        for record in pdata.ghost_elements
            _write_size_t(io,element_tags[record.element],wide,
                          "ghost-element tag")
            write(io,record.partition)
            _write_size_t(io,length(record.ghost_partitions),wide,
                          "ghost-element owner count")
            for owner in record.ghost_partitions
                write(io,owner)
            end
        end
        write(io,UInt8('\n'))
    else
        println(io,length(pdata.ghost_elements))
        for record in pdata.ghost_elements
            print(io,element_tags[record.element]," ",record.partition," ",
                  length(record.ghost_partitions))
            for owner in record.ghost_partitions
                print(io," ",owner)
            end
            println(io)
        end
    end
    println(io,"\$EndGhostElements")
    return nothing
end

function _mixed_metadata_node_runs(data::MixedEntityData)
    runs=UnitRange{Int}[]
    n=length(data.external_node_tags); first_node=1
    while first_node<=n
        dim,entity=data.node_entities[first_node]
        parametric=data.node_parametric[first_node]!==nothing
        last_node=first_node
        while last_node<n
            next_dim,next_entity=data.node_entities[last_node+1]
            next_parametric=data.node_parametric[last_node+1]!==nothing
            (next_dim==dim && next_entity==entity &&
             next_parametric==parametric) || break
            last_node+=1
        end
        push!(runs,first_node:last_node); first_node=last_node+1
    end
    return runs
end

# The cells of one entity and type: ranges of cells in blocks of the mesh.
struct _MixedMetadataElementGroup
    dim::Int
    entity::Int32
    msh::Int
    parts::Vector{Tuple{Int,UnitRange{Int}}}
end

_group_ncells(group::_MixedMetadataElementGroup)=sum(part->length(part[2]),group.parts)

# One group for each `$Elements` block of a 4.1 file. As in Gmsh, there is one
# for each entity and type, by dimension, entity tag and number of the type.
function _mixed_metadata_element_groups(m::MixedMesh,data::MixedEntityData)
    groups=Dict{Tuple{Int,Int32,Int},_MixedMetadataElementGroup}()
    for (bi,block) in pairs(m.blocks)
        entities=data.block_entities[bi]; first_cell=1; ncells=_block_ncells(block)
        while first_cell<=ncells
            entity=entities[first_cell]; last_cell=first_cell
            while last_cell<ncells && entities[last_cell+1]==entity
                last_cell+=1
            end
            key=(Int(_block_dim(block)),Int32(entity),Int(block.msh))
            group=get!(()->_MixedMetadataElementGroup(key...,[]),groups,key)
            push!(group.parts,(bi,first_cell:last_cell))
            first_cell=last_cell+1
        end
    end
    return sort!(collect(values(groups));by=group->(group.dim,group.entity,group.msh))
end

# `values[lo:hi]` as binary `size_t` fields in one write; the bytes equal one
# `_write_size_t` call per value.
function _write_size_t_range(io,values::Vector{UInt64},lo::Int,hi::Int,
                             wide::Bool,context::AbstractString)
    n=hi-lo+1
    n<=0 && return nothing
    if wide
        GC.@preserve values unsafe_write(io,pointer(values,lo),UInt(8n))
    else
        packed=Vector{UInt32}(undef,n)
        @inbounds for k in 1:n
            value=values[lo+k-1]
            value<=typemax(UInt32) || throw(ArgumentError(
                "write_mixed_msh: $context $value exceeds the 4-byte size_t range"))
            packed[k]=UInt32(value)
        end
        write(io,packed)
    end
    return nothing
end

# One run of fixed-connectivity cells of a binary MSH 4.1 element block:
# `tag node...` per cell, packed and written at once.
function _write_binary_element_run!(io,block::ElementBlock,tags::Vector{UInt64},
                                    node_tags::Vector{UInt64},cells::UnitRange{Int},
                                    wide::Bool)
    arity=size(block.nodes,1); width=1+arity; count=length(cells)
    nodes=block.nodes
    if wide
        packed=Vector{UInt64}(undef,count*width)
        @inbounds for (k,j) in enumerate(cells)
            base=(k-1)*width
            packed[base+1]=tags[j]
            for i in 1:arity
                packed[base+1+i]=node_tags[nodes[i,j]]
            end
        end
        write(io,packed)
    else
        packed=Vector{UInt32}(undef,count*width)
        @inbounds for (k,j) in enumerate(cells)
            base=(k-1)*width
            value=tags[j]
            value<=typemax(UInt32) || throw(ArgumentError(
                "write_mixed_msh: element tag $value exceeds the 4-byte size_t range"))
            packed[base+1]=UInt32(value)
            for i in 1:arity
                value=node_tags[nodes[i,j]]
                value<=typemax(UInt32) || throw(ArgumentError(
                    "write_mixed_msh: node tag $value exceeds the 4-byte size_t range"))
                packed[base+1+i]=UInt32(value)
            end
        end
        write(io,packed)
    end
    return nothing
end

function _write_mixed_v4_binary_metadata(
    io,m::MixedMesh,names,data::MixedEntityData,gmsh_compatible::Bool,preserved,
    wide::Bool,group_lists=nothing)
    _write_mixed_binary_format(io,"4.1",wide ? 8 : 4)
    _emit_preserved!(io,preserved,0)
    _write_mixed_physical_names(io,names,gmsh_compatible)
    _emit_preserved!(io,preserved,1)
    entities=_mixed_v4_declared_entities(m,data)
    counts=zeros(Int,4)
    for entity in entities
        counts[entity.dim+1]+=1
    end
    max_curve_tag=maximum(
        (Int(entity.tag) for entity in entities if entity.dim==1);init=0)
    println(io,"\$Entities")
    for count in counts
        _write_size_t(io,count,wide,"entity count")
    end
    for entity in entities
        _write_mixed_entity_binary(io,entity,max_curve_tag,wide,group_lists)
    end
    write(io,UInt8('\n')); println(io,"\$EndEntities")
    m.partition_data===nothing || _write_mixed_partitioned_entities(
        io,m.partition_data,true,wide,group_lists)
    _emit_preserved!(io,preserved,2)

    nn=size(m.coords,2); node_runs=_mixed_metadata_node_runs(data)
    minimum_node=nn==0 ? UInt64(0) : minimum(data.external_node_tags)
    maximum_node=nn==0 ? UInt64(0) : maximum(data.external_node_tags)
    println(io,"\$Nodes")
    _write_size_t(io,length(node_runs),wide,"node block count")
    _write_size_t(io,nn,wide,"node count")
    _write_size_t(io,minimum_node,wide,"minimum node tag")
    _write_size_t(io,maximum_node,wide,"maximum node tag")
    @inbounds for run in node_runs
        first_node=first(run); dim,entity=data.node_entities[first_node]
        parametric=data.node_parametric[first_node]!==nothing
        write(io,Int32(dim)); write(io,entity); write(io,Int32(parametric ? 1 : 0))
        _write_size_t(io,length(run),wide,"node block size")
        _write_size_t_range(io,data.external_node_tags,first(run),last(run),wide,"node tag")
        if parametric
            for i in run
                write(io,m.coords[1,i]); write(io,m.coords[2,i]); write(io,m.coords[3,i])
                parameters=data.node_parametric[i]
                if parameters!==nothing
                    for value in parameters
                        write(io,value)
                    end
                end
            end
        else
            # Columns of one run are adjacent: x, y, z per node, native order.
            GC.@preserve m unsafe_write(io,pointer(m.coords,3*(first(run)-1)+1),
                                        UInt(24*length(run)))
        end
    end
    write(io,UInt8('\n')); println(io,"\$EndNodes")
    _emit_preserved!(io,preserved,3)

    nel=_assert_mixed_structure(m,"write_mixed_msh")
    element_groups=_mixed_metadata_element_groups(m,data)
    all_element_tags=Iterators.flatten(data.external_element_tags)
    minimum_element=nel==0 ? UInt64(0) : minimum(all_element_tags)
    maximum_element=nel==0 ? UInt64(0) :
                    maximum(Iterators.flatten(data.external_element_tags))
    println(io,"\$Elements")
    _write_size_t(io,length(element_groups),wide,"element block count")
    _write_size_t(io,nel,wide,"element count")
    _write_size_t(io,minimum_element,wide,"minimum element tag")
    _write_size_t(io,maximum_element,wide,"maximum element tag")
    @inbounds for group in element_groups
        write(io,Int32(group.dim)); write(io,group.entity); write(io,Int32(group.msh))
        _write_size_t(io,_group_ncells(group),wide,"element block size")
        for (bi,cells) in group.parts
            block=m.blocks[bi]
            if block isa ElementBlock
                _write_binary_element_run!(io,block,data.external_element_tags[bi],
                                           data.external_node_tags,cells,wide)
                continue
            end
            for j in cells
                _write_size_t(io,data.external_element_tags[bi][j],wide,
                              "element tag")
                for i in 1:_cell_arity(block,j)
                    internal=_cell_node(block,j,i)
                    _write_size_t(io,data.external_node_tags[internal],wide,
                                  "node tag")
                end
            end
        end
    end
    write(io,UInt8('\n')); println(io,"\$EndElements")
    _emit_preserved!(io,preserved,4)
    return nothing
end

function _write_mixed_v4_binary(
    io,m::MixedMesh,names,gmsh_compatible::Bool,preserved,wide::Bool,group_lists=nothing)
    m.entity_data===nothing || return _write_mixed_v4_binary_metadata(
        io,m,names,m.entity_data,gmsh_compatible,preserved,wide,group_lists)
    _write_mixed_binary_format(io,"4.1",wide ? 8 : 4)
    _emit_preserved!(io,preserved,0)
    _write_mixed_physical_names(io,names,gmsh_compatible)
    _emit_preserved!(io,preserved,1)
    entities,groups,node_owner=m.elementary_entities===nothing ?
        _mixed_v4_layout(m) : _mixed_v4_elementary_layout(m)
    counts=zeros(Int,4)
    for entity in entities
        counts[entity.dim+1]+=1
    end
    println(io,"\$Entities")
    for count in counts
        _write_size_t(io,count,wide,"entity count")
    end
    for entity in entities
        _write_mixed_entity_binary(io,entity,wide)
    end
    write(io,UInt8('\n')); println(io,"\$EndEntities")
    m.partition_data===nothing || _write_mixed_partitioned_entities(
        io,m.partition_data,true,wide)
    _emit_preserved!(io,preserved,2)

    nn=size(m.coords,2)
    println(io,"\$Nodes")
    _write_size_t(io,nn==0 ? 0 : 1,wide,"node block count")
    _write_size_t(io,nn,wide,"node count")
    _write_size_t(io,nn==0 ? 0 : 1,wide,"minimum node tag")
    _write_size_t(io,nn,wide,"maximum node tag")
    if nn>0
        write(io,Int32(node_owner[1])); write(io,Int32(node_owner[2]))
        write(io,Int32(0))
        _write_size_t(io,nn,wide,"node block size")
        for i in 1:nn
            _write_size_t(io,i,wide,"node tag")
        end
        @inbounds for i in 1:nn
            write(io,m.coords[1,i]); write(io,m.coords[2,i]); write(io,m.coords[3,i])
        end
    end
    write(io,UInt8('\n')); println(io,"\$EndNodes")
    _emit_preserved!(io,preserved,3)

    nel=_assert_mixed_structure(m,"write_mixed_msh")
    println(io,"\$Elements")
    _write_size_t(io,length(groups),wide,"element block count")
    _write_size_t(io,nel,wide,"element count")
    _write_size_t(io,nel==0 ? 0 : 1,wide,"minimum element tag")
    _write_size_t(io,nel,wide,"maximum element tag")
    eid=0
    @inbounds for group in groups
        write(io,Int32(group.dim)); write(io,Int32(group.entity))
        write(io,Int32(group.msh))
        _write_size_t(io,length(group.cells),wide,"element block size")
        for ref in group.cells
            block=m.blocks[ref.block]; eid+=1
            _write_size_t(io,eid,wide,"element tag")
            for i in 1:_cell_arity(block,ref.cell)
                _write_size_t(io,_cell_node(block,ref.cell,i),wide,"node tag")
            end
        end
    end
    eid==nel || throw(ErrorException(
        "write_mixed_msh: internal v4 binary element count mismatch"))
    write(io,UInt8('\n')); println(io,"\$EndElements")
    _emit_preserved!(io,preserved,4)
    return nothing
end

# Entities of the `$Entities` section, by dimension and tag. Ghost entities are
# declared in `$PartitionedEntities` only: Gmsh loses the ghost elements of one
# that `$Entities` lists as well.
function _mixed_v4_declared_entities(m::MixedMesh,data::MixedEntityData)
    entities=sort!(collect(values(data.entities));by=e->(e.dim,e.tag))
    partition=m.partition_data
    (partition===nothing || isempty(partition.ghost_entities)) && return entities
    dimension=_mixed_ghost_dimension(data.entities,partition.entities)
    ghosts=Set{Int}(Int(tag) for (tag,_) in partition.ghost_entities)
    return filter!(e->!(e.dim==dimension && Int(e.tag) in ghosts),entities)
end

function _write_mixed_v4_metadata(
    io,m::MixedMesh,names,data::MixedEntityData,gmsh_compatible::Bool,preserved,
    group_lists=nothing)
    println(io,"\$MeshFormat"); println(io,"4.1 0 8"); println(io,"\$EndMeshFormat")
    _emit_preserved!(io,preserved,0)
    _write_mixed_physical_names(io,names,gmsh_compatible)
    _emit_preserved!(io,preserved,1)
    entities=_mixed_v4_declared_entities(m,data)
    counts=zeros(Int,4)
    for entity in entities
        counts[entity.dim+1]+=1
    end
    max_curve_tag=maximum(
        (Int(entity.tag) for entity in entities if entity.dim==1);init=0)
    println(io,"\$Entities")
    println(io,counts[1]," ",counts[2]," ",counts[3]," ",counts[4])
    for entity in entities
        _write_mixed_entity(io,entity,max_curve_tag,group_lists)
    end
    println(io,"\$EndEntities")
    m.partition_data===nothing || _write_mixed_partitioned_entities(
        io,m.partition_data,false,true,group_lists)
    _emit_preserved!(io,preserved,2)

    nn=size(m.coords,2); node_runs=_mixed_metadata_node_runs(data)
    minimum_node=nn==0 ? 0 : minimum(data.external_node_tags)
    maximum_node=nn==0 ? 0 : maximum(data.external_node_tags)
    println(io,"\$Nodes")
    println(io,length(node_runs)," ",nn," ",minimum_node," ",maximum_node)
    out=_AsciiOut(io)
    @inbounds for run in node_runs
        first_node=first(run); dim,entity=data.node_entities[first_node]
        parametric=data.node_parametric[first_node]!==nothing
        _aint!(out,dim); _aput!(out,' '); _aint!(out,entity); _aput!(out,' ')
        _aput!(out,parametric ? '1' : '0'); _aput!(out,' ')
        _aint!(out,length(run)); _aput!(out,'\n')
        for i in run
            _aint!(out,data.external_node_tags[i]); _aput!(out,'\n')
        end
        for i in run
            _afloat!(out,Float64(m.coords[1,i])); _aput!(out,' ')
            _afloat!(out,Float64(m.coords[2,i])); _aput!(out,' ')
            _afloat!(out,Float64(m.coords[3,i]))
            parameters=data.node_parametric[i]
            if parameters!==nothing
                for value in parameters
                    _aput!(out,' '); _afloat!(out,value)
                end
            end
            _aput!(out,'\n')
        end
    end
    _aflush!(out)
    println(io,"\$EndNodes")
    _emit_preserved!(io,preserved,3)

    nel=_assert_mixed_structure(m,"write_mixed_msh")
    element_groups=_mixed_metadata_element_groups(m,data)
    all_element_tags=Iterators.flatten(data.external_element_tags)
    minimum_element=nel==0 ? 0 : minimum(all_element_tags)
    maximum_element=nel==0 ? 0 : maximum(Iterators.flatten(data.external_element_tags))
    println(io,"\$Elements")
    println(io,length(element_groups)," ",nel," ",minimum_element," ",maximum_element)
    out=_AsciiOut(io)
    @inbounds for group in element_groups
        _aint!(out,group.dim); _aput!(out,' '); _aint!(out,group.entity); _aput!(out,' ')
        _aint!(out,group.msh); _aput!(out,' '); _aint!(out,_group_ncells(group)); _aput!(out,'\n')
        for (bi,cells) in group.parts
            block=m.blocks[bi]; element_tags=data.external_element_tags[bi]
            for j in cells
                _aint!(out,element_tags[j])
                for i in 1:_cell_arity(block,j)
                    internal=_cell_node(block,j,i)
                    _aput!(out,' '); _aint!(out,data.external_node_tags[internal])
                end
                _aput!(out,'\n')
            end
        end
    end
    _aflush!(out)
    println(io,"\$EndElements")
    _emit_preserved!(io,preserved,4)
    return nothing
end

function _write_mixed_v4(io,m::MixedMesh,names,gmsh_compatible::Bool,preserved,
                         group_lists=nothing)
    m.entity_data===nothing || return _write_mixed_v4_metadata(
        io,m,names,m.entity_data,gmsh_compatible,preserved,group_lists)
    println(io,"\$MeshFormat"); println(io,"4.1 0 8"); println(io,"\$EndMeshFormat")
    _emit_preserved!(io,preserved,0)
    _write_mixed_physical_names(io,names,gmsh_compatible)
    _emit_preserved!(io,preserved,1)
    entities,groups,node_owner=m.elementary_entities===nothing ?
        _mixed_v4_layout(m) : _mixed_v4_elementary_layout(m)
    counts=zeros(Int,4)
    for entity in entities
        counts[entity.dim+1]+=1
    end
    println(io,"\$Entities")
    println(io,counts[1]," ",counts[2]," ",counts[3]," ",counts[4])
    for entity in entities
        _write_mixed_entity(io,entity)
    end
    println(io,"\$EndEntities")
    m.partition_data===nothing || _write_mixed_partitioned_entities(
        io,m.partition_data,false,true)
    _emit_preserved!(io,preserved,2)
    nn=size(m.coords,2)
    println(io,"\$Nodes")
    println(io,nn==0 ? 0 : 1," ",nn," ",nn==0 ? 0 : 1," ",nn)
    if nn>0
        println(io,node_owner[1]," ",node_owner[2]," 0 ",nn)
        out=_AsciiOut(io)
        for i in 1:nn
            _aint!(out,i); _aput!(out,'\n')
        end
        @inbounds for i in 1:nn
            _afloat!(out,Float64(m.coords[1,i])); _aput!(out,' ')
            _afloat!(out,Float64(m.coords[2,i])); _aput!(out,' ')
            _afloat!(out,Float64(m.coords[3,i])); _aput!(out,'\n')
        end
        _aflush!(out)
    end
    println(io,"\$EndNodes")
    _emit_preserved!(io,preserved,3)
    nel=_assert_mixed_structure(m,"write_mixed_msh")
    println(io,"\$Elements")
    println(io,length(groups)," ",nel," ",nel==0 ? 0 : 1," ",nel)
    eid=0
    out=_AsciiOut(io)
    @inbounds for group in groups
        _aint!(out,group.dim); _aput!(out,' '); _aint!(out,group.entity); _aput!(out,' ')
        _aint!(out,group.msh); _aput!(out,' '); _aint!(out,length(group.cells)); _aput!(out,'\n')
        for ref in group.cells
            b=m.blocks[ref.block]; eid+=1; _aint!(out,eid)
            for i in 1:_cell_arity(b,ref.cell)
                _aput!(out,' '); _aint!(out,_cell_node(b,ref.cell,i))
            end
            _aput!(out,'\n')
        end
    end
    _aflush!(out)
    println(io,"\$EndElements")
    _emit_preserved!(io,preserved,4)
    return nothing
end


"""
    write_partitioned_topology(path, m::MixedMesh)

Write the `PartitionSaveTopologyFile` GetDP-style `.pro` group file for a
partitioned mesh. Mirrors `GModel::writePartitionedTopology` +
`getPhyscialNameInfo`: only physical groups whose name carries the
upstream partition encoding (`_part{p1,p2,...}_physical{X}_dim{d}`) populate the
`Part~{dim}~{parentPhysical}~{parts...} = Region[{phys}]`, `Omega`,
`Sigma` and `D~{i}` sections; `D()` always lists the partition count.
"""
function _partition_physical_info(name::AbstractString)
    (isempty(name) || name[1]!='_') && return nothing
    pstart=findfirst("_part{",name); pstart===nothing && return nothing
    phstart=findfirst("_physical{",name); phstart===nothing && return nothing
    f=pstart[end]+1; l=findnext('}',name,f); l===nothing && return nothing
    parts=[parse(Int,piece) for piece in split(name[f:l-1],',';keepempty=false)]
    f2=phstart[end]+1; l2=findnext('}',name,f2); l2===nothing && return nothing
    parent=parse(Int,name[f2:l2-1])
    return (parent,parts)
end

"""
    write_partitioned_topology(path, m::MixedMesh) -> path

Write Gmsh's `<name>_topology.pro` partition-topology file for a partitioned
`MixedMesh` (one carrying `partition_data` with `num_partitions > 0`). The
`Group{...}` record maps each `Part~{dim}~{parentPhysicalTag}~{partitions...}`
name to its physical region tag, emits the per-partition `Omega~{i}` volume
groups, the `Sigma~{i}~{j}` interface groups and `Sigma~{i}` unions for
dim>0 models, the partition list `D() = {1,…,N}`, and each partition's
neighbor list `D~{i}()`. Partition memberships are decoded from physical
names of the form `<parent>_{p1,p2,…}`; unlabeled entities contribute only
the parent layer. Throws `ArgumentError` for an unpartitioned mesh.
"""
function write_partitioned_topology(path::AbstractString,m::MixedMesh)
    data=m.partition_data
    data===nothing && throw(ArgumentError(
        "write_partitioned_topology: mesh carries no partition data"))
    num=Int(data.num_partitions)
    num>0 || throw(ArgumentError(
        "write_partitioned_topology: mesh is not partitioned"))
    # allParts[dim][physical_tag] = (parent_physical_tag, partitions).
    # Upstream iterates every model entity's physicals; the parent entries
    # carry plain names the parser skips, so partition children plus the
    # regular entity layer give the same coverage.
    allParts=[Dict{Int,Tuple{Int,Vector{Int}}}() for _ in 0:3]
    entities=m.entity_data===nothing ? data.entities :
        merge(m.entity_data.entities,data.entities)
    for ((dim,tag),entity) in entities
        1<=dim+1<=4 || continue
        for phys in entity.physical_tags
            name=get(m.physical_names,(dim,Int(phys)),"")
            info=_partition_physical_info(name)
            info===nothing && continue
            parent,parts=info
            entry=get(allParts[dim+1],Int(phys),nothing)
            merged=entry===nothing ? Int[] : copy(entry[2])
            for p in parts
                p in merged || push!(merged,p)
            end
            sort!(merged)
            allParts[dim+1][Int(phys)]=(parent,merged)
        end
    end
    tagToString=[Dict{Int,String}() for _ in 0:3]
    open(path,"w") do io
        println(io,"Group{")
        println(io,"  // Part~{dim}~{parentPhysicalTag}~{part1}~{part2}~...\n")
        for i in 4:-1:1
            println(io,"  // Dim ",i-1)
            for phys in sort!(collect(keys(allParts[i])))
                parent,parts=allParts[i][phys]
                partName="Part~{$(i-1)}~{$parent}"
                print(io,"  Part~{$(i-1)}~{$parent}")
                for p in parts
                    partName*="~{$p}"
                    print(io,"~{$p}")
                end
                tagToString[i][phys]=partName
                println(io," = Region[{$phys}];")
            end
            println(io)
        end
        println(io,"  // Global names\n")
        omegas=Dict{Int,Vector{Int}}()
        sigmasij=Dict{Tuple{Int,Int},Vector{Int}}()
        sigmas=Dict{Int,Vector{Int}}()
        neighbors=Dict{Int,Set{Int}}()
        omegaDim=0
        for i in 4:-1:1
            if !isempty(allParts[i]); omegaDim=i-1; break end
        end
        for (phys,(parent,parts)) in sort!(collect(pairs(allParts[omegaDim+1])),by=first)
            length(parts)==1 && (push!(get!(omegas,parts[1],Int[]),phys))
        end
        println(io,"  // Omega")
        for part in sort!(collect(keys(omegas)))
            println(io,"  Omega~{$part} = Region[{",
                join((tagToString[omegaDim+1][p] for p in omegas[part]),", "),"}];")
        end
        println(io)
        if omegaDim>0
            for (phys,(parent,parts)) in sort!(collect(pairs(allParts[omegaDim])),by=first)
                length(parts)==2 || continue
                push!(get!(sigmasij,(parts[1],parts[2]),Int[]),phys)
                push!(get!(sigmasij,(parts[2],parts[1]),Int[]),phys)
                push!(get!(sigmas,parts[1],Int[]),phys)
                push!(get!(sigmas,parts[2],Int[]),phys)
            end
            println(io,"  // Sigma")
            for key in sort!(collect(keys(sigmasij)))
                println(io,"  Sigma~{$(key[1])}~{$(key[2])} = Region[{",
                    join((tagToString[omegaDim][p] for p in sigmasij[key]),", "),"}];")
            end
            println(io)
            for part in sort!(collect(keys(sigmas)))
                println(io,"  Sigma~{$part} = Region[{",
                    join((tagToString[omegaDim][p] for p in sigmas[part]),", "),"}];")
            end
            println(io)
        end
        print(io,"  D() = {")
        for i in 1:num
            i!=1 && print(io,", ")
            print(io,i)
        end
        println(io,"};")
        if omegaDim>0
            for (phys,(parent,parts)) in sort!(collect(pairs(allParts[omegaDim])),by=first)
                length(parts)==2 || continue
                push!(get!(neighbors,parts[1],Set{Int}()),parts[2])
                push!(get!(neighbors,parts[2],Set{Int}()),parts[1])
            end
            for i in 1:num
                println(io,"  D~{$i}() = {",
                    join(sort!(collect(get(neighbors,i,Set{Int}()))),", "),"};")
            end
        end
        println(io,"}\n")
    end
    return path
end

_native_mixed_entity_data(args...;kwargs...)=MixedEntityData(args...;kwargs...,_native_mesh_tags=true)

# Retag/renumber changes labels on an already validated detached payload.
function _native_mixed_mesh_tags(mesh::MixedMesh)
    data=mesh.entity_data
    data===nothing && return mesh
    native=MixedEntityData(_OWNED_MIXED_ENTITY_DATA,data.entities,data.node_entities,
        data.node_parametric,data.external_node_tags,data.block_entities,
        data.external_element_tags,true)
    return MixedMesh(_OWNED_MIXED_MESH,mesh.coords,mesh.blocks,mesh.physical_names,
        native,mesh.elementary_entities,mesh.periodic_links,mesh.ancillary_sections,
        mesh.data_sections,mesh.partition_data)
end

end # module
