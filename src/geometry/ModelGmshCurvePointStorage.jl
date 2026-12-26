# Native RecursiveIntegration has depth <= 26 and emits two points per leaf.
# Keep small operations in memory and spill larger tables to a temporary mapped
# file. Sampling, insertion order and every Float64 word remain unchanged.
const _GMSH_CURVE_INTEGRATION_CAPACITY=(1<<26)+1

mutable struct _GmshCurveIntegrationPoints <: AbstractVector{_IntegrationPoint}
    memory::Vector{_IntegrationPoint}
    mapping::Vector{_IntegrationPoint}
    stream::Union{Nothing,IOStream}
    path::String
    count::Int
    memory_limit::Int
    closed::Bool
end

# A Curve is integrated, read and closed before the next one begins, so one
# in-memory table per task serves every Curve of a pass. Closing a store hands
# its table back; opening one takes it. A store opened while another is still
# open finds nothing to take and allocates its own.
const _GMSH_CURVE_POINT_TABLE_KEY=:tessella_gmsh_curve_point_table
const _GMSH_CURVE_POINT_TABLE_KEEP=1<<16
const _GMSH_CURVE_NO_POINTS=_IntegrationPoint[]

function _gmsh_curve_point_store(memory_limit::Int=_DEFAULT_MAX_INTEGRATION_POINTS)
    2<=memory_limit<=_GMSH_CURVE_INTEGRATION_CAPACITY || throw(ArgumentError(
        "native Curve integration memory capacity is out of range"))
    storage=task_local_storage()
    kept=get(storage,_GMSH_CURVE_POINT_TABLE_KEY,nothing)
    memory=if kept isa Vector{_IntegrationPoint}
        delete!(storage,_GMSH_CURVE_POINT_TABLE_KEY)
        empty!(kept)
    else
        sizehint!(_IntegrationPoint[],min(memory_limit,257))
    end
    return _GmshCurveIntegrationPoints(memory,_GMSH_CURVE_NO_POINTS,nothing,"",0,memory_limit,false)
end

Base.IndexStyle(::Type{_GmshCurveIntegrationPoints})=IndexLinear()
Base.size(points::_GmshCurveIntegrationPoints)=(points.count,)
Base.length(points::_GmshCurveIntegrationPoints)=points.count

@inline function Base.getindex(points::_GmshCurveIntegrationPoints,index::Int)
    @boundscheck checkbounds(points,index)
    points.closed && throw(ArgumentError("native Curve integration storage is closed"))
    return isempty(points.mapping) ? points.memory[index] : points.mapping[index]
end

@inline function Base.setindex!(points::_GmshCurveIntegrationPoints,value::_IntegrationPoint,index::Int)
    @boundscheck checkbounds(points,index)
    points.closed && throw(ArgumentError("native Curve integration storage is closed"))
    if isempty(points.mapping)
        points.memory[index]=value
    else
        points.mapping[index]=value
    end
    return value
end

function _gmsh_curve_spill_points!(points::_GmshCurveIntegrationPoints)
    points.closed && throw(ArgumentError("native Curve integration storage is closed"))
    isempty(points.mapping) || return nothing
    path,stream=mktemp(;cleanup=true)
    points.path=path
    points.stream=stream
    try
        write(stream,reinterpret(UInt8,points.memory))
        flush(stream)
        _gmsh_curve_map_points!(points,4points.count)
        points.memory=_IntegrationPoint[]
    catch
        _gmsh_curve_close_points!(points)
        rethrow()
    end
    return nothing
end

# Map the file for `capacity` points, which extends it. The file grows with the points:
# at its full capacity, 2.7 GB, some file systems write every byte of it.
function _gmsh_curve_map_points!(points::_GmshCurveIntegrationPoints,capacity::Int)
    mapping=points.mapping
    points.mapping=_GMSH_CURVE_NO_POINTS
    isempty(mapping) || Base.finalize(mapping.ref.mem)
    points.mapping=Mmap.mmap(points.stream,Vector{_IntegrationPoint},
        min(capacity,_GMSH_CURVE_INTEGRATION_CAPACITY),0;grow=true)
    return nothing
end

function Base.push!(points::_GmshCurveIntegrationPoints,value::_IntegrationPoint)
    points.closed && throw(ArgumentError("native Curve integration storage is closed"))
    points.count<_GMSH_CURVE_INTEGRATION_CAPACITY || throw(ArgumentError(
        "native Curve integration exceeded its recursion bound"))
    if isempty(points.mapping)
        points.count==points.memory_limit && _gmsh_curve_spill_points!(points)
    elseif points.count==length(points.mapping)
        try
            _gmsh_curve_map_points!(points,4points.count)
        catch
            _gmsh_curve_close_points!(points)
            rethrow()
        end
    end
    next=points.count+1
    if isempty(points.mapping)
        push!(points.memory,value)
    else
        points.mapping[next]=value
    end
    points.count=next
    return points
end

# Explicit, idempotent close. No finalizer is registered: GC finalizers must not
# run I/O, locks, or explicit Memory finalization, and the creator is always the
# owner that closes in a finally. The spill file is mktemp(cleanup=true), so an
# abnormal exit still deletes it.
function _gmsh_curve_close_points!(points::_GmshCurveIntegrationPoints)
    points.closed && return nothing
    points.closed=true
    if !isempty(points.mapping)
        # Mmap attaches the unmap/handle finalizer to Array's Memory on both
        # supported Julia versions. Run it before closing/deleting on Windows.
        Base.finalize(points.mapping.ref.mem)
        points.mapping=_GMSH_CURVE_NO_POINTS
    end
    if points.stream!==nothing
        close(points.stream)
        points.stream=nothing
    end
    if !isempty(points.path)
        rm(points.path;force=true)
        points.path=""
    end
    memory=points.memory
    points.memory=_GMSH_CURVE_NO_POINTS
    points.count=0
    # A table that grew far beyond an ordinary Curve is not worth pinning.
    memory===_GMSH_CURVE_NO_POINTS || length(memory)>_GMSH_CURVE_POINT_TABLE_KEEP ||
        (task_local_storage()[_GMSH_CURVE_POINT_TABLE_KEY]=memory)
    return nothing
end

_gmsh_curve_point_capacity(points::_GmshCurveIntegrationPoints)=_GMSH_CURVE_INTEGRATION_CAPACITY
_gmsh_curve_point_capacity(points::AbstractVector)=_DEFAULT_MAX_INTEGRATION_POINTS
