# MED fixed-size nodal elements. Each permutation lists the local Gmsh
# indices in MED order. Volume orientations differ even for linear cells.
const MED_TYPES = Dict(
    15=>("PO1",1,[1]), 1=>("SE2",102,[1,2]), 8=>("SE3",103,[1,2,3]),
    2=>("TR3",203,collect(1:3)), 9=>("TR6",206,collect(1:6)),
    3=>("QU4",204,collect(1:4)), 16=>("QU8",208,collect(1:8)),
    10=>("QU9",209,collect(1:9)),
    4=>("TE4",304,[1,3,2,4]), 11=>("T10",310,[1,3,2,4,7,6,5,8,9,10]),
    5=>("HE8",308,[1,4,3,2,5,8,7,6]),
    17=>("H20",320,[1,4,3,2,5,8,7,6,10,14,12,9,18,20,19,17,11,16,15,13]),
    12=>("H27",327,[1,4,3,2,5,8,7,6,10,14,12,9,18,20,19,17,11,16,15,13,
                    21,23,25,24,22,26,27]),
    6=>("PE6",306,[1,3,2,4,6,5]),
    18=>("P15",315,[1,3,2,4,6,5,8,10,7,14,15,13,9,12,11]),
    13=>("P18",318,[1,3,2,4,6,5,8,10,7,14,15,13,9,12,11,17,18,16]),
    7=>("PY5",305,[1,4,3,2,5]),
    19=>("P13",313,[1,4,3,2,5,7,11,9,6,8,13,12,10]))
const MED_MSH = Dict(name=>k for (k,(name,_,_)) in MED_TYPES)
const MED_STEP = "-0000000000000000001-0000000000000000001"

function med_attrs(g;kw...)
    for (k,value) in kw
        if value isa String
            ascii_attr(g,string(k),value)
        else
            write_attribute(g,string(k),value isa Integer ? Int32(value) : value)
        end
    end
    return g
end

function med_array(g,name,values,n)
    g[name] = values
    ds = g[name]
    try
        med_attrs(ds;NBR=n,CGT=1)
    finally
        close(ds)
    end
end

function med_family_names(g,names)
    # MED stores one HDF5 array of 80 signed bytes per name, including padding.
    bytes = fill(UInt8(' '),80,length(names))
    for (k,name) in enumerate(names)
        n = ncodeunits(name)
        n <= 80 || invalid("MED group names must fit in 80 bytes")
        copyto!(bytes,80*(k-1)+1,codeunits(name),1,n)
    end
    api = HDF5.API
    dtype = HDF5.Datatype(api.h5t_array_create(api.H5T_NATIVE_INT8,1,api.hsize_t[80]))
    try
        ds = create_dataset(g,"NOM",dtype,(length(names),))
        try
            api.h5d_write(ds,dtype,api.H5S_ALL,api.H5S_ALL,api.H5P_DEFAULT,bytes)
        finally
            close(ds)
        end
    finally
        close(dtype)
    end
end

function med_ids(ids)
    all(i->0<i<=INDEX_MAX,ids) || invalid("MED numbers must be positive signed 32-bit values")
    return Int32.(ids)
end

function write_med(f,m,owners,groups)
    med_attrs(create_group(f,"INFOS_GENERALES");MAJ=4,MIN=1,REL=0)
    dim = maximum(first,keys(groups))
    mesh = med_attrs(create_group(f,"ENS_MAA/Mesh");DIM=dim,ESP=3,TYP=0,SRT=0,
                     REP=0,DES="Tessella",NOM="",UNI="",UNT="",NXI=-1,NXT=-1)
    step = med_attrs(create_group(mesh,MED_STEP);NDT=-1,NOR=-1,CGT=1,PDT=0.0,
                     NXI=-1,NXT=-1,PVI=-1,PVT=-1)
    nodes = med_attrs(create_group(step,"NOE");CGS=1,CGT=1,PFL="MED_NO_PROFILE_INTERNAL")
    n = size(m.coords,2)
    med_array(nodes,"COO",vec(permutedims(m.coords)),n)
    med_array(nodes,"NUM",m.entity_data===nothing ? collect(Int32(1):Int32(n)) :
              med_ids(m.entity_data.external_node_tags),n)
    med_array(nodes,"FAM",zeros(Int32,n),n)
    families = create_group(f,"FAS/Mesh")
    med_attrs(create_group(families,"FAMILLE_ZERO";track_order=true);NUM=0)
    element_families = create_group(families,"ELEME";track_order=true)
    ids = Dict{Owner,Int32}()
    for (i,key) in enumerate(sort!(collect(keys(groups))))
        tags = groups[key]
        ids[key] = -i
        name = "F_$(key[1])D_$(key[2])"
        family = med_attrs(create_group(element_families,name);NUM=-i)
        if !isempty(tags)
            gro = med_attrs(create_group(family,"GRO");NBR=length(tags))
            med_family_names(gro,group_names(m,key,tags))
            # MED only provides group names. Keep numeric tags for a round trip.
            write_attribute(gro,"TessellaPhysicalTags",tags)
        end
    end
    cells = med_attrs(create_group(step,"MAI");CGT=1)
    offsets = cumsum([0; [size(b.nodes,2) for b in m.blocks]])
    offsets[end] <= INDEX_MAX || invalid("Too many cells for MED")
    for msh in unique(b.msh for b in m.blocks)
        haskey(MED_TYPES,msh) || invalid("MED cannot encode MSH type $msh")
        name,code,order = MED_TYPES[msh]
        indices = findall(b->b.msh==msh,m.blocks)
        count = sum(i->size(m.blocks[i].nodes,2),indices)
        mat = Matrix{Int32}(undef,count,length(order))
        fam = Vector{Int32}(undef,count)
        num = similar(fam)
        firstrow = 0
        for i in indices
            b = m.blocks[i]
            cols = axes(b.nodes,2)
            for (k,r) in enumerate(order), j in cols
                mat[firstrow+j,k] = b.nodes[r,j]
            end
            for j in cols
                fam[firstrow+j] = ids[(E.msh_dimension(msh),owners[i][j])]
            end
            rows = firstrow .+ cols
            if m.entity_data===nothing
                num[rows] .= offsets[i] .+ cols
            else
                num[rows] .= med_ids(m.entity_data.external_element_tags[i])
            end
            firstrow += length(cols)
        end
        g = med_attrs(create_group(cells,name);GEO=code,CGS=1,CGT=1,PFL="MED_NO_PROFILE_INTERNAL")
        med_array(g,"NOD",vec(mat),count)
        med_array(g,"NUM",num,count)
        med_array(g,"FAM",fam,count)
    end
end

# A profile selects a subset of the stored nodes or cells. Reading the
# arrays without it would silently misplace coordinates and connectivity.
function med_unprofiled(g)
    pfl = attr(g,"PFL","")
    pfl isa AbstractString && rstrip(pfl,['\0',' ']) in ("","MED_NO_PROFILE_INTERNAL") ||
        invalid("MED profiles are unsupported")
    return g
end

function med_count(g,name)
    ds = g[name]
    try
        n = attr(ds,"NBR",0)
        n isa Integer && 0<n<=INDEX_MAX || invalid("Invalid MED $name count")
        return Int(n)
    finally
        close(ds)
    end
end

function med_families(f,meshname,kind)
    families = Dict{Int,Tuple{String,Vector{String},Union{Nothing,Vector{Int32}}}}()
    path = "FAS/$meshname/$kind"
    haskey(f,path) || return families
    parent = f[path]
    for key in keys(parent)
        family = parent[key]
        num = Int(read_attribute(family,"NUM"))
        (kind=="ELEME" ? num<0 : num>0) || invalid("Invalid MED $kind family number $num")
        haskey(families,num) && invalid("Repeated MED family number $num")
        names = String[]
        tags = nothing
        if haskey(family,"GRO")
            gro = family["GRO"]
            n = Int(read_attribute(gro,"NBR"))
            n>0 || invalid("Invalid MED group count")
            ds = gro["NOM"]
            size(ds)==(n,) || invalid("MED family/group count mismatch")
            for row in read(ds)
                row isa Vector{<:Union{Int8,UInt8}} && length(row)==80 ||
                    invalid("Invalid MED family name width")
                push!(names,rstrip(String(reinterpret(UInt8,row)),[' ','\0']))
            end
            tags = attr(gro,"TessellaPhysicalTags",nothing)
        end
        families[num] = (key,names,tags)
    end
    return families
end

function read_med(f,node_groups)
    haskey(f,"CHA") && !isempty(keys(f["CHA"])) &&
        invalid("MED solution fields are unsupported")
    attr(f["INFOS_GENERALES"],"MAJ",0) in (3,4) || invalid("Expected MED 3 or 4")
    root = f["ENS_MAA"]
    length(root)==1 || invalid("Expected a single MED mesh")
    name = only(keys(root))
    mesh = root[name]
    dim = Int(read_attribute(mesh,"ESP"))
    attr(mesh,"TYP",0)==0 && attr(mesh,"REP",0)==0 && 1<=dim<=3 ||
        invalid("Expected an unstructured Cartesian MED mesh")
    mesh_dim = Int(read_attribute(mesh,"DIM"))
    0<=mesh_dim<=dim || invalid("Invalid MED dimensions")
    length(mesh)==1 && haskey(mesh,MED_STEP) || invalid("Expected a static MED mesh")
    step = mesh[MED_STEP]
    nodes = med_unprofiled(step["NOE"])
    n = med_count(nodes,"COO")
    coords = numbers(nodes,"COO",AbstractFloat,dim*n)
    xyz = zeros(3,n)
    coordinates!(xyz,coords,dim)
    node_ids = haskey(nodes,"NUM") ? numbers(nodes,"NUM",Integer,n) : 1:n
    b = Builder(xyz,UInt64.(node_ids))
    families = med_families(f,name,"ELEME")
    haskey(step,"MAI") || invalid("No elements in MED mesh")
    cells = step["MAI"]
    owner_map = Dict{Tuple{Int,Int},Int32}()
    offset = 0
    numbered = Bool[]
    for kind in keys(cells)
        haskey(MED_MSH,kind) || invalid("Unsupported MED element $kind")
        msh = MED_MSH[kind]
        _,code,order = MED_TYPES[msh]
        dim = E.msh_dimension(msh)
        dim<=mesh_dim || invalid("Element dimension exceeds MED mesh dimension")
        g = med_unprofiled(cells[kind])
        attr(g,"GEO",code)==code || invalid("Conflicting MED type and geometry")
        haskey(g,"NOD") || invalid("MED $kind requires nodal connectivity")
        count = med_count(g,"NOD")
        raw = numbers(g,"NOD",Integer,count*length(order))
        conn = connectivity(raw,order,count,true)
        fam = haskey(g,"FAM") ? numbers(g,"FAM",Integer,count) : zeros(Int32,count)
        push!(numbered,haskey(g,"NUM"))
        ids = numbered[end] ? numbers(g,"NUM",Integer,count) : (offset+1:offset+count)
        owners = med_owners!(b,dim,owner_map,families,fam)
        addblock!(b,msh,conn,owners,UInt64.(ids))
        offset += count
    end
    if any(numbered) && !all(numbered)
        # NUM is optional per geometry. Keep explicit numbers, even in
        # later blocks, and replace only conflicting positional defaults.
        used = falses(offset)
        for ids in b.element_ids[numbered], id in ids
            1<=id<=offset && (used[id]=true)
        end
        next = 1
        for ids in b.element_ids[.!numbered], j in eachindex(ids)
            if used[ids[j]]
                while used[next]
                    next += 1
                end
                ids[j] = next
            end
            used[ids[j]] = true
        end
    end
    if haskey(nodes,"FAM")
        fam = numbers(nodes,"FAM",Integer,n)
        node_groups && med_node_groups!(b,med_families(f,name,"NOEUD"),fam)
    end
    return finish(b)
end

# Mesh.MedImportGroupsOfNodes converts each grouped node to a point
# element. Allocate fresh point owners and element numbers after all
# explicit records so file ordering cannot affect their identities.
function med_node_groups!(b,families,fam)
    rows = Int32[]
    owners = Int32[]
    tag = Int32(0)
    for (i,family) in enumerate(fam)
        iszero(family) && continue
        haskey(families,family) || invalid("Unknown MED node family $family")
        _,names,tags = families[family]
        isempty(names) && continue
        while true
            tag = Base.checked_add(tag,Int32(1))
            haskey(b.groups,(0,tag)) || break
        end
        setgroups!(b,(0,tag),names,tags)
        push!(rows,i)
        push!(owners,tag)
    end
    isempty(rows) && return
    start = maximum(maximum,b.element_ids;init=UInt64(0))
    stop = Base.checked_add(start,UInt64(length(rows)))
    addblock!(b,15,reshape(rows,1,:),owners,collect(start+1:stop))
end

function med_owners!(b,dim,owner_map,families,fam)
    owners = Vector{Int32}(undef,length(fam))
    for j in eachindex(fam)
        family = Int(fam[j])
        owners[j] = get!(owner_map,(dim,family)) do
            family==0 || haskey(families,family) || invalid("Unknown MED family $family")
            label,names,tags = get(families,family,("",String[],nothing))
            m = match(r"^F_([0-3])D_(\d+)$",label)
            owner = m===nothing ? Int32(length(owner_map)+1) : parse(Int32,m[2])
            m===nothing || parse(Int,m[1])==dim || invalid("MED family dimension mismatch")
            while haskey(b.groups,(dim,owner))
                owner = Base.checked_add(owner,Int32(1))
            end
            setgroups!(b,(dim,owner),names,tags)
            owner
        end
    end
    return owners
end
