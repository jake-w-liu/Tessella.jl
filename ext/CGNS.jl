# Single unstructured CGNS zone following the SIDS-to-HDF5 mapping.
# The order vector maps a CGNS local slot to its Gmsh slot.
const CGNS_TYPES = Dict(
    15=>(2,[1]), 1=>(3,[1,2]), 8=>(4,[1,2,3]), 26=>(24,collect(1:4)),
    2=>(5,collect(1:3)), 9=>(6,collect(1:6)), 21=>(26,collect(1:10)),
    3=>(7,collect(1:4)), 16=>(8,collect(1:8)), 10=>(9,collect(1:9)),
    36=>(28,collect(1:16)), 4=>(10,collect(1:4)),
    11=>(11,[1,2,3,4,5,6,7,8,10,9]),
    29=>(30,[1,2,3,4,5,6,7,8,9,10,12,11,16,15,14,13,17,18,20,19]),
    7=>(12,collect(1:5)), 14=>(13,[1,2,3,4,5,6,9,11,7,8,10,12,13,14]),
    6=>(14,collect(1:6)), 18=>(15,[1,2,3,4,5,6,7,10,8,9,11,12,13,15,14]),
    13=>(16,[1,2,3,4,5,6,7,10,8,9,11,12,13,15,14,16,18,17]),
    5=>(17,collect(1:8)),
    17=>(18,[1,2,3,4,5,6,7,8,9,12,14,10,11,13,15,16,17,19,20,18]),
    12=>(19,[1,2,3,4,5,6,7,8,9,12,14,10,11,13,15,16,17,19,20,18,
             21,22,24,25,23,26,27]))
const CGNS_MSH = Dict(code=>k for (k,(code,_)) in CGNS_TYPES)
const CGNS_AXES = ("CoordinateX","CoordinateY","CoordinateZ")
const CGNS_OWNER = ("P","L","S","V")

cbytes(s) = collect(reinterpret(Int8,codeunits(s)))
padded(s,n) = s*"\0"^(n-ncodeunits(s))

function cnode(parent,name,label,value=nothing)
    ncodeunits(name)<=32 && !occursin('/',name) && !startswith(name," ") &&
        name ∉ (".","..","") || invalid("Invalid CGNS name $(repr(name))")
    g = create_group(parent,name)
    kind = value===nothing ? "MT" : value isa AbstractString ? "C1" :
           eltype(value)===Float64 ? "R8" : eltype(value)===Float32 ? "R4" : "I4"
    ascii_attr(g,"name",name,33)
    ascii_attr(g,"label",label,33)
    ascii_attr(g,"type",kind,3)
    write_attribute(g,"flags",Int32[1])
    value===nothing || (g[" data"] = kind=="C1" ? cbytes(value) : value)
    return g
end

function write_cgns(f,m,owners,groups)
    dim = maximum(first,keys(groups))
    dim>0 || invalid("CGNS requires at least one positive-dimensional cell")
    n = size(m.coords,2)
    count = sum(b->E.msh_dimension(b.msh)==dim ? size(b.nodes,2) : 0,m.blocks)
    sum(b->size(b.nodes,2),m.blocks) <= INDEX_MAX || invalid("Too many CGNS elements")
    ascii_attr(f,"label","Root Node of HDF5 File",33)
    ascii_attr(f,"name","HDF5 MotherNode",33)
    ascii_attr(f,"type","MT",3)
    f[" format"] = cbytes("IEEE_LITTLE_32\0")
    f[" hdf5version"] = cbytes(padded("HDF5 Version $(HDF5.API.h5_get_libversion())",33))
    cnode(f,"CGNSLibraryVersion","CGNSLibraryVersion_t",Float32[3.4])
    base = cnode(f,"Base","CGNSBase_t",Int32[dim,3])
    zone = cnode(base,"Mesh","Zone_t",reshape(Int32[n,count,0],1,3))
    cnode(zone,"ZoneType","ZoneType_t","Unstructured")
    grid = cnode(zone,"GridCoordinates","GridCoordinates_t")
    for axis in 1:3
        cnode(grid,CGNS_AXES[axis],"DataArray_t",m.coords[axis,:])
    end
    bcs = cnode(zone,"ZoneBC","ZoneBC_t")
    # One section per family and element type, with all volume cells first.
    # Keep family ranges contiguous even when input blocks are interleaved.
    byowner = Dict{Owner,Dict{Int,Vector{Tuple{Int32,Int32}}}}()
    for (i,b) in enumerate(m.blocks)
        haskey(CGNS_TYPES,b.msh) || invalid("CGNS cannot encode MSH type $(b.msh)")
        for j in eachindex(owners[i])
            key = (E.msh_dimension(b.msh),owners[i][j])
            kinds = get!(() -> Dict{Int,Vector{Tuple{Int32,Int32}}}(),byowner,key)
            push!(get!(() -> Tuple{Int32,Int32}[],kinds,b.msh),(i,j))
        end
    end
    cursor = 0
    for key in sort!(collect(keys(byowner));by=k->(-k[1],k[2]))
        start = cursor+1
        family = "$(CGNS_OWNER[key[1]+1])_$(key[2])"
        fg = cnode(base,family,"Family_t")
        tags = groups[key]
        if !isempty(tags)
            names = group_names(m,key,tags)
            for name in names
                cnode(fg,name,"FamilyName_t",name)
            end
            # HDF5 group iteration may use creation order or lexical order.
            perm = sortperm(names)
            write_attribute(fg,"TessellaPhysicalTags",tags[perm])
            write_attribute(fg,"TessellaGroupOrder",Int32.(invperm(perm)))
        end
        for k in sort!(collect(keys(byowner[key])))
            refs = byowner[key][k]
            code,order = CGNS_TYPES[k]
            section = cnode(zone,"$(k)_$family","Elements_t",Int32[code,0])
            cnode(section,"ElementRange","IndexRange_t",Int32[cursor+1,cursor+length(refs)])
            nodes = Matrix{Int32}(undef,length(order),length(refs))
            for (col,(i,j)) in enumerate(refs)
                b = m.blocks[i]::ElementBlock
                for (slot,row) in enumerate(order)
                    nodes[slot,col] = b.nodes[row,j]
                end
            end
            cnode(section,"ElementConnectivity","DataArray_t",vec(nodes))
            cursor += length(refs)
        end
        bc = cnode(bcs,family,"BC_t","FamilySpecified")
        cnode(bc,"GridLocation","GridLocation_t","CellCenter")
        cnode(bc,"PointRange","IndexRange_t",reshape(Int32[start,cursor],1,2))
        cnode(bc,"FamilyName","FamilyName_t",family)
    end
end

function children(g,label)
    result = String[]
    for key in keys(g)
        startswith(key," ") && continue
        obj = g[key]
        try
            obj isa HDF5.Group && attr(obj,"label","")==label && push!(result,key)
        finally
            close(obj)
        end
    end
    return result
end

function child(g,label)
    names = children(g,label)
    length(names)==1 || invalid("Expected one $label, found $(length(names))")
    return g[only(names)]
end

function chars(g)
    bytes = numbers(g," data",Integer)
    eltype(bytes) <: Union{Int8,UInt8} || invalid("CGNS expected C1 text")
    return rstrip(String(reinterpret(UInt8,bytes)),'\0')
end

function cgns_groups(base,zone,total)
    families = Dict{String,Tuple{Vector{String},Union{Nothing,Vector{Int32}}}}()
    for key in children(base,"Family_t")
        fg = base[key]
        names = [chars(fg[name]) for name in sort!(children(fg,"FamilyName_t"))]
        tags = attr(fg,"TessellaPhysicalTags",nothing)
        order = attr(fg,"TessellaGroupOrder",nothing)
        if order!==nothing
            tags!==nothing && length(order)==length(names)==length(tags) && isperm(order) ||
                invalid("Invalid CGNS group order")
            names = names[order]
            tags = tags[order]
        end
        families[key] = (names,tags)
    end
    ranges = Tuple{Int,Int,String}[]
    for key in children(zone,"ZoneBC_t")
        bcs = zone[key]
        for name in children(bcs,"BC_t")
            bc = bcs[name]
            # A data set without BCData only restates the boundary type.
            any(set -> !isempty(children(bc[set],"BCData_t")),children(bc,"BCDataSet_t")) &&
                invalid("CGNS boundary data sets are unsupported")
            haskey(bc,"GridLocation") && chars(bc["GridLocation"]) in
                ("CellCenter","FaceCenter","EdgeCenter") ||
                invalid("CGNS supports element-centered boundary groups only")
            family = haskey(bc,"FamilyName") ? chars(bc["FamilyName"]) : name
            names,tags = get!(families,family,([family],nothing))
            if isempty(names) && tags===nothing && !occursin(r"^[PLSV]_\d+$",family)
                families[family] = ([family],nothing)
            end
            haskey(bc,"PointRange") ⊻ haskey(bc,"PointList") ||
                invalid("CGNS boundary requires one PointRange or PointList")
            if haskey(bc,"PointRange")
                lo,hi = numbers(bc["PointRange"]," data",Integer,2)
                1<=lo<=hi<=total || invalid("CGNS boundary range outside connectivity")
                push!(ranges,(lo,hi,family))
            else
                for id in numbers(bc["PointList"]," data",Integer)
                    1<=id<=total || invalid("CGNS boundary element outside connectivity")
                    push!(ranges,(id,id,family))
                end
            end
        end
    end
    sort!(ranges)
    for i in 2:length(ranges)
        ranges[i][1]>ranges[i-1][2] || invalid("Overlapping CGNS boundary ranges")
    end
    return families,ranges
end

function read_cgns(f)
    base = child(f,"CGNSBase_t")
    dim,space = numbers(base," data",Integer,2)
    1<=dim<=space<=3 || invalid("Invalid CGNS dimensions")
    zone = child(base,"Zone_t")
    chars(child(zone,"ZoneType_t"))=="Unstructured" || invalid("Expected unstructured CGNS")
    isempty(children(zone,"ZoneGridConnectivity_t")) || invalid("CGNS zone links are unsupported")
    isempty(children(zone,"FlowSolution_t")) || invalid("CGNS flow solutions are unsupported")
    # Fields, named subregions and grid motion would be lost on import.
    for label in ("DiscreteData_t","ZoneSubRegion_t","ArbitraryGridMotion_t","RigidGridMotion_t")
        isempty(children(zone,label)) || invalid("CGNS $(chop(label;tail=2)) is unsupported")
    end
    n,count,bnd = numbers(zone," data",Integer,3)
    0<n<=INDEX_MAX && 0<count<=INDEX_MAX && 0<=bnd<=n || invalid("Invalid CGNS zone size")
    grid = child(zone,"GridCoordinates_t")
    Set(children(grid,"DataArray_t"))==Set(CGNS_AXES[1:space]) ||
        invalid("Expected Cartesian CGNS coordinates matching the space dimension")
    xyz = Matrix{Float64}(undef,3,0)
    for k in 1:space
        v = numbers(grid[CGNS_AXES[k]]," data",AbstractFloat,n)
        k==1 && (xyz=zeros(3,n))
        xyz[k,:] .= v
    end
    b = Builder(xyz,collect(UInt64(1):UInt64(n)))
    sections = Tuple{Int,Int,Int,String}[]
    for name in children(zone,"Elements_t")
        section = zone[name]
        code,_ = numbers(section," data",Integer,2)
        haskey(CGNS_MSH,code) || invalid("Unsupported CGNS element type $code")
        lo,hi = numbers(section["ElementRange"]," data",Integer,2)
        1<=lo<=hi<=INDEX_MAX || invalid("Invalid CGNS element range")
        push!(sections,(lo,hi,CGNS_MSH[code],name))
    end
    isempty(sections) && invalid("No CGNS sections")
    sort!(sections)
    families,ranges = cgns_groups(base,zone,last(sections)[2])
    cursor = top = 0
    r = 1
    owner_map = Dict{Tuple{Int,Bool,String},Int32}()
    for (lo,hi,msh,name) in sections
        lo==cursor+1 || invalid("CGNS section ranges must be contiguous and disjoint")
        cursor = hi
        d = E.msh_dimension(msh)
        d <= dim || invalid("Cell dimension exceeds the CGNS base dimension")
        d==dim && (top += hi-lo+1)
        order = CGNS_TYPES[msh][2]
        raw = numbers(zone[name]["ElementConnectivity"]," data",Integer,length(order)*(hi-lo+1))
        conn = connectivity(raw,order,hi-lo+1,false)
        owners = Vector{Int32}(undef,hi-lo+1)
        for j in eachindex(owners)
            id = lo+j-1
            while r<=length(ranges) && ranges[r][2]<id
                r += 1
            end
            grouped = r<=length(ranges) && ranges[r][1]<=id
            label = grouped ? ranges[r][3] : name
            owners[j] = get!(owner_map,(d,grouped,label)) do
                m = match(r"^[PLSV]_(\d+)$",label)
                owner = m===nothing ? Int32(length(owner_map)+1) : parse(Int32,m[1])
                while haskey(b.groups,(d,owner))
                    owner = Base.checked_add(owner,Int32(1))
                end
                names,tags = grouped ? families[label] : (String[],nothing)
                setgroups!(b,(d,owner),names,tags)
                owner
            end
        end
        addblock!(b,msh,conn,owners,collect(UInt64(lo):UInt64(hi)))
    end
    count==top || invalid("CGNS zone cell count disagrees with its sections")
    return finish(b)
end
