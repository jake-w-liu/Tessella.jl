# SPDX-FileCopyrightText: 1997-2025 C. Geuzaine, J.-F. Remacle
# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT AND GPL-2.0-or-later
# Contains Gmsh 4.15.2 adaptations: geo/GModelIO_MSH4.cpp
# (readMSH4Parametrizations, writeMSH4Parametrizations), geo/discreteFace.cpp
# and geo/discreteEdge.cpp (readParametrization, writeParametrization).
# Julia adaptation/changes: Tessella contributors, 2026.
# Licenses apply to their respective portions; see LICENSES/README.md and NOTICES.md#gmsh.

# The `$Parametrizations` section of an MSH 4.1 file: the geometry that
# `createGeometry` gave the discrete entities.
#   curves:   tag => 4×N, a column per point: x y z t
#   surfaces: tag => (11×N, 3×T): x y z u v and the two principal curvature
#             vectors of every point, then the triangles (rows from 0)
const _MshParametrizations=@NamedTuple{
    curves::Vector{Pair{Int32,Matrix{Float64}}},
    surfaces::Vector{Pair{Int32,Tuple{Matrix{Float64},Matrix{Int32}}}}}

const _PARAMETRIZATIONS_NAME="Parametrizations"

_is_parametrizations(section::MshAncillarySection)=section.name==_PARAMETRIZATIONS_NAME

_parametrizations_error(what)=throw(ArgumentError(
    "read_mixed_msh: malformed \$Parametrizations section ($what)"))

# Reads `count` numbers of one type after the other from the text of the section.
mutable struct _ParametrizationText
    text::String
    position::Int
end
_parametrizations_left(source::_ParametrizationText)=
    (ncodeunits(source.text)-source.position+2)÷2
function _parametrizations_read!(source::_ParametrizationText,::Type{T},count::Int) where T
    count<=_parametrizations_left(source) || _parametrizations_error("it ends early")
    bytes=codeunits(source.text);last=length(bytes)
    values=Vector{T}(undef,count);position=source.position
    for i in 1:count
        while position<=last && bytes[position]<=0x20;position+=1;end
        first=position
        while position<=last && bytes[position]>0x20;position+=1;end
        first<position || _parametrizations_error("it ends early")
        value=isvalid(source.text,first) ? tryparse(T==UInt64 ? Int64 : T,
            SubString(source.text,first,prevind(source.text,position))) : nothing
        value===nothing && _parametrizations_error("a value is not a number")
        T==UInt64 && value<0 && _parametrizations_error("a count is negative")
        values[i]=T(value)
    end
    source.position=position
    return values
end

struct _ParametrizationBytes
    io::IOBuffer
    swap::Bool
    wide::Bool
end
_parametrizations_left(source::_ParametrizationBytes)=bytesavailable(source.io)
function _parametrizations_read!(source::_ParametrizationBytes,::Type{T},count::Int) where T
    S=T==UInt64 && !source.wide ? UInt32 : T
    count<=bytesavailable(source.io)÷sizeof(S) || _parametrizations_error("it ends early")
    values=read!(source.io,Vector{S}(undef,count))
    source.swap && map!(bswap,values,values)
    return T==S ? values : T.(values)
end

function _parametrizations_count!(source)
    value=only(_parametrizations_read!(source,UInt64,1))
    # A number of points or triangles, each of which takes several bytes.
    value<=max(_parametrizations_left(source),0) || _parametrizations_error("it ends early")
    return Int(value)
end

function _decode_parametrizations(section::MshAncillarySection;swap::Bool=false,wide::Bool=true)
    source=section.binary ? _ParametrizationBytes(IOBuffer(section.payload),swap,wide) :
        _ParametrizationText(String(copy(section.payload)),1)
    counts=_parametrizations_read!(source,UInt64,2)
    all(count->count<=typemax(Int32),counts) || _parametrizations_error("too many entities")
    curves=Pair{Int32,Matrix{Float64}}[]
    surfaces=Pair{Int32,Tuple{Matrix{Float64},Matrix{Int32}}}[]
    for _ in 1:counts[1]
        tag=only(_parametrizations_read!(source,Int32,1))
        points=_parametrizations_count!(source)
        push!(curves,tag=>reshape(_parametrizations_read!(source,Float64,4points),4,points))
    end
    for _ in 1:counts[2]
        tag=only(_parametrizations_read!(source,Int32,1))
        points=_parametrizations_count!(source);cells=_parametrizations_count!(source)
        values=reshape(_parametrizations_read!(source,Float64,11points),11,points)
        triangles=reshape(_parametrizations_read!(source,Int32,3cells),3,cells)
        all(row->0<=row<points,triangles) ||
            _parametrizations_error("a triangle names an unknown point")
        push!(surfaces,tag=>(values,triangles))
    end
    return _MshParametrizations((curves,surfaces))
end

function _write_parametrization_rows(io,values::AbstractMatrix{Float64})
    for column in axes(values,2)
        for row in axes(values,1)
            row==1 || print(io,' ')
            @printf(io,"%.16g",values[row,column])
        end
        println(io)
    end
end

# The section as a file of the given mode holds it.
function _parametrizations_section(data::_MshParametrizations,binary::Bool,anchor=Int32(5))
    io=IOBuffer()
    if binary
        write(io,UInt64(length(data.curves)),UInt64(length(data.surfaces)))
        for (tag,values) in data.curves
            write(io,tag,UInt64(size(values,2)),values)
        end
        for (tag,(values,triangles)) in data.surfaces
            write(io,tag,UInt64(size(values,2)),UInt64(size(triangles,2)),values,triangles)
        end
    else
        println(io,length(data.curves),' ',length(data.surfaces))
        for (tag,values) in data.curves
            println(io,tag);println(io,size(values,2))
            _write_parametrization_rows(io,values)
        end
        for (tag,(values,triangles)) in data.surfaces
            println(io,tag);println(io,size(values,2),' ',size(triangles,2))
            _write_parametrization_rows(io,values)
            for column in axes(triangles,2)
                println(io,triangles[1,column],' ',triangles[2,column],' ',triangles[3,column])
            end
        end
    end
    return MshAncillarySection(_PARAMETRIZATIONS_NAME,binary,take!(io),anchor)
end
