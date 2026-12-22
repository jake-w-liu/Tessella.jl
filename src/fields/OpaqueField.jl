# Fields without their type.
#
# The mesh kernels are specialized on the type of their size field, and the type
# of a field built from `Field[]` definitions spells out its whole graph. Every
# new graph would therefore compile the mesher again, about 35 s for the first
# 3-D mesh. The types below hold any field behind a function pointer: the kernels
# compile for them once, in the package image, and a query costs a few
# nanoseconds more than an inlined one.

# One compiled entry per field type; a negative `dim` stands for "no entity".
_opaque_entity(dim::Int,tag::Int)=dim<0 ? nothing : (dim,tag)
_opaque_scalar(field::F,x::Float64,y::Float64,z::Float64,dim::Int,tag::Int) where {F}=
    _opaque_number(field_value(field,x,y,z,_opaque_entity(dim,tag)),x,y,z)
_opaque_number(value::Float64,x,y,z)=value      # the caller checks it
_opaque_number(value,x,y,z)=_checked_field_result(value,"field_value",x,y,z)
function _opaque_metric(field::F,x::Float64,y::Float64,z::Float64,dim::Int,tag::Int) where {F}
    metric=metric_at(field,x,y,z,_opaque_entity(dim,tag))
    metric isa Metric3 || throw(ArgumentError(
        "metric_at returned $(typeof(metric)), not Metric3"))
    return metric
end

@generated _opaque_scalar_pointer(::Type{F}) where {F}=
    :(@cfunction(_opaque_scalar,Float64,(Ref{$F},Float64,Float64,Float64,Int,Int)))
@generated _opaque_metric_pointer(::Type{F}) where {F}=
    :(@cfunction(_opaque_metric,Metric3,(Ref{$F},Float64,Float64,Float64,Int,Int)))

# `root` keeps the field alive; `data` is its address, which is stable because
# Julia's collector does not move objects.
struct _OpaqueCall
    root::Any
    data::Ptr{Cvoid}
    scalar::Ptr{Cvoid}
    metric::Ptr{Cvoid}
end
function _OpaqueCall(field::F,metric::Ptr{Cvoid}) where {F<:AbstractField}
    root=Base.cconvert(Ref{F},field)
    data=Ptr{Cvoid}(Base.unsafe_convert(Ref{F},root))
    return _OpaqueCall((root,field),data,_opaque_scalar_pointer(F),metric)
end

"""A scalar field that is not a mesh size, without its type."""
struct OpaqueField <: AbstractField
    call::_OpaqueCall
end
"""A mesh-size field without its type."""
struct OpaqueSize <: AbstractSizeField
    call::_OpaqueCall
end
"""A metric field without its type."""
struct OpaqueAniso <: AbstractAnisoField
    call::_OpaqueCall
end

const _AnyOpaque=Union{OpaqueField,OpaqueSize,OpaqueAniso}

@inline function _opaque_value(call::_OpaqueCall,x,y,z,dim::Int,tag::Int)
    root=call.root
    GC.@preserve root ccall(call.scalar,Float64,
        (Ptr{Cvoid},Float64,Float64,Float64,Int,Int),call.data,x,y,z,dim,tag)
end
@inline function _opaque_tensor(call::_OpaqueCall,x,y,z,dim::Int,tag::Int)
    root=call.root
    GC.@preserve root ccall(call.metric,Metric3,
        (Ptr{Cvoid},Float64,Float64,Float64,Int,Int),call.data,x,y,z,dim,tag)
end

@inline field_value(field::_AnyOpaque,x,y,z)=_opaque_value(field.call,x,y,z,-1,0)
@inline field_value(field::_AnyOpaque,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=
    _opaque_value(field.call,x,y,z,Int(entity[1]),Int(entity[2]))
@inline metric_at(field::OpaqueAniso,x,y,z)=_opaque_tensor(field.call,x,y,z,-1,0)
@inline metric_at(field::OpaqueAniso,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=
    _opaque_tensor(field.call,x,y,z,Int(entity[1]),Int(entity[2]))

"""
    opaque_field(field)

Hide the type of `field` from the code that evaluates it. A metric field stays a
metric field and a size field a size field. `nothing` and fields that are
already opaque are returned as they are.
"""
opaque_field(::Nothing)=nothing
opaque_field(field::_AnyOpaque)=field
opaque_field(field::F) where {F<:AbstractAnisoField}=
    OpaqueAniso(_OpaqueCall(field,_opaque_metric_pointer(F)))
opaque_field(field::AbstractSizeField)=OpaqueSize(_OpaqueCall(field,C_NULL))
opaque_field(field::AbstractField)=OpaqueField(_OpaqueCall(field,C_NULL))
