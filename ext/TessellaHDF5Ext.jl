module TessellaHDF5Ext

using Tessella
using HDF5
import Tessella.Elements as E
import Tessella.IO as TIO

# All file indices are one-based. Retain entity and physical tags separately:
# the latter identify materials and boundaries and need not be unique per cell.
const Owner = Tuple{Int,Int32}
const Names = Dict{Tuple{Int,Int},String}
const GroupMap = Dict{Owner,Vector{Int32}}
const INDEX_MAX = typemax(Int32)

invalid(msg) = throw(ArgumentError(msg))

# MED and CGNS store fixed-width ASCII attributes. A UTF-8 HDF5
# datatype, even for ASCII text, cannot be read by several MED readers.
function ascii_attr(g,key,value,width=ncodeunits(value)+1)
    isascii(value) && ncodeunits(value)<width || invalid("Invalid $key attribute")
    text = value*"\0"^(width-ncodeunits(value))
    dtype = datatype(text)
    space = dataspace(text)
    try
        HDF5.API.h5t_set_cset(dtype,HDF5.API.H5T_CSET_ASCII)
        a = create_attribute(g,key,dtype,space)
        try
            write_attribute(a,dtype,text)
        finally
            close(a)
        end
    finally
        close(space)
        close(dtype)
    end
end

function read_mesh(path, format; node_groups=false)
    isfile(path) || invalid("Missing mesh file $path")
    try
        h5open(path,"r") do f
            format === :med ? read_med(f,node_groups) : read_cgns(f)
        end
    catch err
        err isa InterruptException && rethrow()
        err isa OutOfMemoryError && rethrow()
        err isa ArgumentError && rethrow()
        invalid("Invalid $(uppercase(string(format))) mesh $path: $(sprint(showerror,err))")
    end
end

function write_mesh(path, input, format)
    target,parent = TIO._foreign_target(path,"write_$format")
    m = input isa Mesh ? E.simplex_to_mixed(input) : input
    m isa MixedMesh || invalid("Expected Mesh or MixedMesh")
    E._assert_mixed_structure(m,"write_$format") > 0 || invalid("Cannot export an empty mesh")
    m.partition_data === nothing && isempty(m.periodic_links) &&
        isempty(m.data_sections) && isempty(m.ancillary_sections) ||
        invalid("Use MSH for partitions, periodic pairs or attached data sections")
    all(b->b isa ElementBlock,m.blocks) || invalid("Expected fixed-size element blocks")
    referenced = falses(size(m.coords,2))
    for b in m.blocks, row in b.nodes
        referenced[row] = true
    end
    all(referenced) || invalid("Mesh contains unreferenced vertices")
    owners,groups = classify(m)
    for (key,tags) in groups
        key[2]>=0 && all(>(0),tags) || invalid("Invalid entity or group tags on $key")
    end
    mktempdir(parent) do staging
        tmp = joinpath(staging,"mesh")
        h5open(tmp,"w") do f
            if format === :med
                write_med(f,m,owners,groups)
            else
                write_cgns(f,m,owners,groups)
            end
        end
        Base.rename(tmp,target)
    end
    return path
end

# Prefer the existing classifications. A plain Mesh only has physical tags,
# so derive stable entity numbers by dimension and group, as for MSH2.
function classify(m)
    data = m.entity_data
    groups = GroupMap()
    if data !== nothing
        for k in eachindex(m.blocks)
            dim = E.msh_dimension(m.blocks[k].msh)
            for tag in unique(data.block_entities[k])
                entity = get(data.entities,(dim,Int(tag)),nothing)
                groups[(dim,tag)] = entity === nothing ? Int32[] : entity.physical_tags
            end
        end
        return data.block_entities,groups
    end
    owners = m.elementary_entities
    if owners === nothing
        ids = E._v2_entity_ids(m)
        owners = [Int32[ids[(E.msh_dimension(b.msh),p)] for p in b.tags] for b in m.blocks]
    end
    for (b,ids) in zip(m.blocks,owners)
        dim = E.msh_dimension(b.msh)
        for (tag,p) in zip(ids,b.tags)
            key = (dim,tag)
            if !haskey(groups,key)
                groups[key] = iszero(p) ? Int32[] : Int32[p]
            elseif p != firstgroup(groups[key])
                invalid("Conflicting group tags on entity $key")
            end
        end
    end
    return owners,groups
end

firstgroup(tags) = isempty(tags) ? Int32(0) : first(tags)
attr(g,name,default) = haskey(attributes(g),name) ? read_attribute(g,name) : default

function numbers(g,name,::Type{T},n=nothing) where T
    a = g[name]
    try
        a isa HDF5.Dataset || invalid("Expected a dataset for $name")
        eltype(a) <: T || invalid("Expected $T values in $name")
        count = foldl(Base.checked_mul,size(a);init=1)
        0 < count <= INDEX_MAX || invalid("Invalid size of $name")
        n === nothing || count == n || invalid("Incorrect length of $name, expected $n")
        return vec(read(a))
    finally
        close(a)
    end
end

# HDF5 infers the stored datatype at run time. Keep that dynamic lookup
# out of the coordinate and connectivity loops, including 64-bit input.
function coordinates!(xyz,values,dim)
    n = size(xyz,2)
    for i in 1:dim, j in 1:n
        xyz[i,j] = values[(i-1)*n+j]
    end
end

function connectivity(raw,order,count,component_major)
    conn = Matrix{Int32}(undef,length(order),count)
    for (k,r) in enumerate(order), j in 1:count
        conn[r,j] = raw[component_major ? (k-1)*count+j : (j-1)*length(order)+k]
    end
    return conn
end

function group_names(m,key,tags)
    names = [get(m.physical_names,(key[1],Int(p)),"Physical_$p") for p in tags]
    all(name->isvalid(name) && !isempty(name) && strip(name)==name &&
        !occursin('\0',name),names) || invalid("Invalid physical group name on $key")
    allunique(names) || invalid("Duplicate physical group name on $key")
    return names
end

mutable struct Builder
    coords::Matrix{Float64}
    node_ids::Vector{UInt64}
    blocks::Vector{E.MixedElementBlock}
    entities::Vector{Vector{Int32}}
    element_ids::Vector{Vector{UInt64}}
    groups::GroupMap
    names::Names
    numbers::Dict{Tuple{Int,String},Int32}
    next_group::Vector{Int32}
end

function Builder(coords,ids)
    all(isfinite,coords) || invalid("Non-finite mesh coordinates")
    Builder(coords,ids,E.MixedElementBlock[],Vector{Int32}[],Vector{UInt64}[],
            GroupMap(),Names(),Dict{Tuple{Int,String},Int32}(),ones(Int32,4))
end

function setgroups!(b,key,names,tags)
    dim = key[1]
    tags === nothing || length(tags)==length(names) || invalid("Group tag count mismatch")
    assigned = Int32[]
    for (i,name) in enumerate(names)
        isvalid(name) && !isempty(name) && !occursin('\0',name) ||
            invalid("Invalid group name")
        tag = if tags !== nothing
            Int32(tags[i])
        else
            get!(b.numbers,(dim,name)) do
                while haskey(b.names,(dim,b.next_group[dim+1]))
                    b.next_group[dim+1] += 1
                end
                b.next_group[dim+1]
            end
        end
        tag > 0 || invalid("Non-positive physical tag")
        get!(b.names,(dim,Int(tag)),name)==name || invalid("Conflicting names for group $tag")
        push!(assigned,tag)
    end
    allunique(assigned) || invalid("Duplicate group assignment on $key")
    get!(b.groups,key,assigned)==assigned || invalid("Inconsistent memberships on $key")
    return assigned
end

function addblock!(b,msh,nodes,owners,ids)
    length(ids)==length(owners)==size(nodes,2) || invalid("Element number count mismatch")
    dim = E.msh_dimension(msh)
    # A family may contain several isolated points. Each location must
    # have its own zero-dimensional entity and a degenerate bounding box.
    if dim==0 && !allunique(owners)
        seen = Set{Int32}()
        tag = Int32(0)
        for j in eachindex(owners)
            owner = owners[j]
            if owner in seen
                while true
                    tag = Base.checked_add(tag,Int32(1))
                    haskey(b.groups,(0,tag)) || break
                end
                owners[j] = tag
                b.groups[(0,tag)] = copy(b.groups[(0,owner)])
            else
                push!(seen,owner)
            end
        end
    end
    tags = Int32[firstgroup(b.groups[(dim,t)]) for t in owners]
    push!(b.blocks,ElementBlock(msh,nodes,tags))
    push!(b.entities,owners)
    push!(b.element_ids,ids)
end

function finish(b)
    isempty(b.blocks) && invalid("No elements in mesh")
    # Associate each shared vertex with its lowest-dimensional incident
    # entity. Bounds depend on all incident nodes, including shared ones.
    owners = fill((4,Int32(0)),size(b.coords,2))
    bounds = Dict{Owner,Vector{Float64}}()
    for (block,tags) in zip(b.blocks,b.entities)
        dim = E.msh_dimension(block.msh)
        for j in eachindex(tags)
            key = (dim,tags[j])
            box = get!(bounds,key) do
                [Inf,Inf,Inf,-Inf,-Inf,-Inf]
            end
            for k in axes(block.nodes,1)
                row = block.nodes[k,j]
                1<=row<=length(owners) || invalid("Out-of-range node index $row")
                owners[row] = min(owners[row],key)
                for axis in 1:3
                    x = b.coords[axis,row]
                    box[axis] = min(box[axis],x)
                    box[axis+3] = max(box[axis+3],x)
                end
            end
        end
    end
    all(o->o[1]<=3,owners) || invalid("Mesh contains unreferenced vertices")
    entities = Dict{Tuple{Int,Int},E.MixedEntity}()
    for (key,box) in bounds
        entities[key] = E._native_mixed_entity(key...,Tuple(box);physical_tags=b.groups[key])
    end
    # The builder is never exposed. Transfer its buffers to the validating
    # constructor, which checks IDs and connectivity before returning the mesh.
    data = E.MixedEntityData(E._OWNED_MIXED_ENTITY_DATA,entities,owners,
        E.NodeParameterColumn(nothing,length(owners)),b.node_ids,b.entities,b.element_ids)
    return MixedMesh(E._OWNED_MIXED_MESH,b.coords,b.blocks,b.names,data,nothing,
        E.MixedPeriodicLink[],E.MshAncillarySection[],E.MshDataSection[],nothing)
end

include("MED.jl")
include("CGNS.jl")

end
