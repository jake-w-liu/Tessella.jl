# Gmsh 4.15.2's mesh writers for the foreign formats, ported line by line
# (GModel::writeSU2, writeBDF, writeUNV, writeMESH, writeINP, writeVTK,
# writeSTL and the MVertex/MElement write* methods they call), so that
# `API.write` produces the bytes Gmsh writes for the same model. They read the
# export projection `_model_export_mesh` builds, which already holds only the
# saved cells (physical selection or Mesh.SaveAll) and carries the entity
# records, node owners and the actual node and element tags, and the model's
# own physical memberships.
#
# Entities are visited in GModel::getEntities order (points, curves, surfaces,
# volumes; by tag), each entity's nodes in their stored order (mesh_vertices)
# and its elements in GEntity::getMeshElement order (per element type: lines;
# triangles, quadrangles; tetrahedra, hexahedra, prisms, pyramids). Each format
# takes the cell types of its table below, linear and quadratic; the
# format-specific writers of `IO` take (or refuse) the others.
using Printf: Format, format

const _GW_RANK=Dict(:pnt=>1,:lin=>1,:tri=>1,:qua=>2,:tet=>1,:hex=>2,:pri=>3,:pyr=>4)

# What a format calls a cell of an MSH type (`getStringForBDF`, `getTypeForVTK`
# and their siblings) and the order in which it lists the vertices
# (`getVertexBDF`...). An empty order is MSH's own, an empty name a type the
# format leaves out.
const _GWCell=Tuple{String,Vector{Int}}
_gw_cell(name,order::Int...)=(name,Int[order...])
const _GW_TET10=(1,2,3,4,5,6,7,8,10,9)
const _GW_SU2=Dict{Int,_GWCell}(1=>_gw_cell("3"),2=>_gw_cell("5"),3=>_gw_cell("9"),
    4=>_gw_cell("10"),5=>_gw_cell("12"),6=>_gw_cell("13",1,3,2,4,6,5),7=>_gw_cell("14"),
    15=>_gw_cell("1"))
const _GW_BDF=Dict{Int,_GWCell}(15=>_gw_cell(""),
    1=>_gw_cell("CBAR"),8=>_gw_cell("CBAR"),2=>_gw_cell("CTRIA3"),9=>_gw_cell("CTRIA6"),
    3=>_gw_cell("CQUAD4"),16=>_gw_cell("CQUAD8"),10=>_gw_cell("CQUAD9"),
    4=>_gw_cell("CTETRA"),11=>_gw_cell("CTETRA",_GW_TET10...),5=>_gw_cell("CHEXA"),
    17=>_gw_cell("CHEXA",1,2,3,4,5,6,7,8,9,12,14,10,11,13,15,16,17,19,20,18),
    6=>_gw_cell("CPENTA"),18=>_gw_cell("CPENTA",1,2,3,4,5,6,7,10,8,9,11,12,13,15,14),
    7=>_gw_cell("CPYRAM"),19=>_gw_cell("CPYRAM"),14=>_gw_cell("CPYRAM"))
const _GW_INP=Dict{Int,_GWCell}(15=>_gw_cell(""),
    1=>_gw_cell("T3D2"),8=>_gw_cell("T3D3",1,3,2),2=>_gw_cell("CPS3"),9=>_gw_cell("CPS6"),
    3=>_gw_cell("CPS4"),16=>_gw_cell("CPS8"),10=>_gw_cell("M3D9"),
    4=>_gw_cell("C3D4"),11=>_gw_cell("C3D10",_GW_TET10...),5=>_gw_cell("C3D8"),
    17=>_gw_cell("C3D20",1,2,3,4,5,6,7,8,9,12,14,10,17,19,20,18,11,13,15,16),
    12=>_gw_cell("C3D27",1,2,3,4,5,6,7,8,9,12,14,10,17,19,20,18,11,13,15,16,27,21,26,22,24,25,23),
    6=>_gw_cell("C3D6"),18=>_gw_cell("C3D15",1,2,3,4,5,6,7,10,8,13,15,14,9,11,12),
    7=>_gw_cell("C3D5"),19=>_gw_cell("C3D13",1,2,3,4,5,6,9,11,7,8,10,12,13))
# The section title of the cells MEDIT takes; Gmsh leaves out the others.
const _GW_MESH=Dict{Int,_GWCell}(15=>_gw_cell(""),6=>_gw_cell(""),7=>_gw_cell(""),
    1=>_gw_cell(" Edges"),8=>_gw_cell(" EdgesP2"),26=>_gw_cell(" EdgesP3"),27=>_gw_cell(" EdgesP4"),
    2=>_gw_cell(" Triangles"),9=>_gw_cell(" TrianglesP2"),21=>_gw_cell(" TrianglesP3"),
    23=>_gw_cell(" TrianglesP4"),3=>_gw_cell(" Quadrilaterals"),
    4=>_gw_cell(" Tetrahedra"),11=>_gw_cell(" TetrahedraP2",_GW_TET10...),
    29=>_gw_cell(" TetrahedraP3"),30=>_gw_cell(" TetrahedraP4"),5=>_gw_cell(" Hexahedra"))
const _GW_MESH_SECTIONS=(1,8,26,27,2,9,21,23,3,4,11,29,30,5)

# Vertex order of `MElement::reverse`, a reflection of the reference cell. It
# swaps corners 1-2 of a line, a tetrahedron and both ends of a prism, 2-3 of a
# triangle, 2-4 of a quadrangle and 1-3 of a pyramid base and both ends of a
# hexahedron. Gmsh's general high-order tetrahedron and pyramid exchange the
# first two reference coordinates instead.
function _gw_reversed(msh)
    spec=msh_spec(msh);p=spec.order;family=spec.family
    family===:pnt && return [1]
    family===:lin && return Int[2;1;p+1:-1:3]
    exchange=family in (:tri,:qua) || family===:tet && p>2 || family===:pyr && p>1
    mirror(x)=exchange ? (x[2],x[1],x[3:end]...) :
        family===:tet ? (p-x[1]-x[2]-x[3],x[2],x[3]) : family===:pri ? (p-x[1]-x[2],x[2],x[3]) :
        family===:hex ? (p-x[2],p-x[1],x[3]) : (x[3]-x[2],x[3]-x[1],x[3])
    points=getfield(Elements,Symbol("_",family,"_monomials"))(p,spec.serendipity)
    row=Dict(Tuple(point)=>i for (i,point) in enumerate(points))
    return Int[row[mirror(Tuple(point))] for point in points]
end

struct _GmshWriterView
    mesh::MixedMesh
    types::Vector{Int}                           # MSH type per block
    connect::Vector{Matrix{Int32}}               # nodes per block
    entities::Vector{Tuple{Int,Int}}
    nodes::Vector{Vector{Int32}}                 # rows per entity
    cells::Vector{Vector{Tuple{Int32,Int32}}}    # (block, column) per entity
    physicals::Vector{Vector{Int32}}             # `GEntity::physicals`: signed, in order
    referenced::BitVector                        # node rows used by a saved cell
    node_tags::Vector{UInt64}
end

# Whether the ported writer of `extension` takes every cell of `m`.
function _gmsh_writer_supported(m,extension)
    m isa MixedMesh && m.entity_data!==nothing || return false
    return all(b->b isa ElementBlock && _gw_writes(b.msh,extension),m.blocks)
end
function _gw_writes(msh,extension)
    extension==".unv" && return haskey(IO._UNV_WRITE_TABLE,msh)
    extension==".vtk" && return true
    extension==".stl" && return haskey(_GW_RANK,msh_family(msh))
    table=extension==".su2" ? _GW_SU2 : extension==".inp" ? _GW_INP :
        extension==".mesh" ? _GW_MESH : _GW_BDF
    return haskey(table,msh)
end

# The groups an entity belongs to as `GEntity::physicals` keeps them. The mesh
# has the positive tags in ascending order; the model's `memberships` have the
# order in which the entity joined, group zero and the sign of a member given
# as `-tag`, whose elements are written reversed.
function _gw_memberships(tags,signed)
    ordered=Int32[tag for tag in signed if iszero(tag) || abs(tag) in tags]
    for tag in tags
        any(t->abs(t)==tag,ordered) || push!(ordered,tag)
    end
    return ordered
end

function _gmsh_writer_view(m::MixedMesh,memberships=Dict{Tuple{Int,Int},Vector{Int}}())
    data=m.entity_data
    declared=Set{Tuple{Int,Int}}(keys(data.entities))
    m.partition_data===nothing || union!(declared,keys(m.partition_data.entities))
    for owner in data.node_entities;push!(declared,(owner[1],Int(owner[2])));end
    types=Int[block.msh for block in m.blocks]
    connect=Matrix{Int32}[block.nodes for block in m.blocks]
    for (bi,msh) in enumerate(types),owner in data.block_entities[bi]
        push!(declared,(msh_dimension(msh),Int(owner)))
    end
    entities=sort!(collect(declared))
    index=Dict(e=>i for (i,e) in enumerate(entities))
    nodes=[Int32[] for _ in entities]
    for (row,owner) in enumerate(data.node_entities)
        push!(nodes[index[(owner[1],Int(owner[2]))]],Int32(row))
    end
    cells=[Tuple{Int32,Int32}[] for _ in entities]
    referenced=falses(size(m.coords,2))
    for (bi,msh) in enumerate(types)
        dim=msh_dimension(msh);owners=data.block_entities[bi]
        for j in axes(connect[bi],2)
            push!(cells[index[(dim,Int(owners[j]))]],(Int32(bi),Int32(j)))
        end
        for node in connect[bi];referenced[node]=true;end
    end
    rank=Int[_GW_RANK[msh_family(msh)] for msh in types]
    for list in cells
        issorted(list;by=c->rank[c[1]]) || sort!(list;by=c->rank[c[1]],alg=Base.Sort.MergeSort)
    end
    physicals=Vector{Vector{Int32}}(undef,length(entities))
    for (i,e) in enumerate(entities)
        record=get(data.entities,e,nothing)
        record===nothing && m.partition_data!==nothing &&
            (record=get(m.partition_data.entities,e,nothing))
        tags=record===nothing ? Int32[] : record.physical_tags
        physicals[i]=_gw_memberships(tags,get(memberships,e,()))
    end
    return _GmshWriterView(m,types,connect,entities,nodes,cells,physicals,referenced,
        data.external_node_tags)
end

_gw_type(v::_GmshWriterView,c)=v.types[c[1]]
_gw_family(v::_GmshWriterView,c)=msh_family(v.types[c[1]])
_gw_vertex(v::_GmshWriterView,c,k)=v.connect[c[1]][k,c[2]]
_gw_nvertices(v::_GmshWriterView,c)=size(v.connect[c[1]],1)
_gw_elem_tag(m::MixedMesh,c)=m.entity_data.external_element_tags[c[1]][c[2]]

# The first physical tag of an entity, 0 without one.
_gw_physical(v::_GmshWriterView,i)=isempty(v.physicals[i]) ? 0 : Int(v.physicals[i][1])

# What a format calls the cells of each block, and the vertex positions in the
# order it lists them: of a cell as stored, and of a reversed one
# (`getVertexBDF(i)` after `reverse()`), which only a negative group needs.
function _gw_blocks(v::_GmshWriterView,cell)
    negative=any(i->_gw_physical(v,i)<0,eachindex(v.physicals))
    return map(v.types) do msh
        name,order=cell(msh)
        isempty(order) && (order=collect(1:msh_spec(msh).nnodes))
        (;name,order,reversed=negative ? _gw_reversed(msh)[order] : order)
    end
end

# The reference number of an entity's elements under Mesh.SaveElementTagType:
# 1 elementary, 2 physical, 3 partition. An element's partition is the single
# partition of its partition entity, else 0, as Gmsh sets `_partition`.
function _gw_element_tag(v::_GmshWriterView,i,element_tag_type::Int)
    element_tag_type==2 && return abs(_gw_physical(v,i))
    element_tag_type==3 || return v.entities[i][2]
    data=v.mesh.partition_data
    record=data===nothing ? nothing : get(data.entities,v.entities[i],nothing)
    return record!==nothing && length(record.partitions)==1 ? Int(only(record.partitions)) : 0
end

# indexMeshVertices(all, 0, renumber): rows of saved cells get an index, in
# entity order; the node tag itself unless `renumber`.
function _gw_index(v::_GmshWriterView;renumber::Bool)
    index=fill(-1,length(v.node_tags));count=0
    for rows in v.nodes,row in rows
        v.referenced[row] || continue
        count+=1;index[row]=renumber ? count : Int(v.node_tags[row])
    end
    return index,count
end

# ── text output ─────────────────────────────────────────────────────────────
# A file under construction with the scratch space of its number formatters.
# The scratch belongs to the file, because separate models may be exported by
# concurrent tasks.
struct _GwIO <: Base.IO
    io::IOBuffer
    digits::Vector{UInt8}
    text::Vector{UInt8}
end
_GwIO()=_GwIO(IOBuffer(;sizehint=1<<20),Vector{UInt8}(undef,64),Vector{UInt8}(undef,400))
Base.write(o::_GwIO,byte::UInt8)=Base.write(o.io,byte)
Base.unsafe_write(o::_GwIO,p::Ptr{UInt8},n::UInt)=unsafe_write(o.io,p,n)

function _gw_open(f,path::AbstractString,caller)
    target=abspath(path);parent=dirname(target)
    isdir(parent) || throw(ArgumentError("$caller: parent directory does not exist: $parent"))
    io=_GwIO()
    f(io)
    Base.write(target,take!(io.io))
    return nothing
end

const _GW_G16=Format("%.16g")
const _GW_GN=Format("%g")

# Bytes `from:to` of the scratch text, padded with blanks to `width` columns.
function _gw_put(o::_GwIO,from::Int,to::Int,width::Int=0;left::Bool=false)
    pad=width-(to-from+1)
    left || for _ in 1:pad;Base.write(o.io,UInt8(' '));end
    text=o.text
    GC.@preserve text unsafe_write(o.io,pointer(text,from),UInt(to-from+1))
    left && for _ in 1:pad;Base.write(o.io,UInt8(' '));end
    return nothing
end

# `%<width>d`, or `%-<width>d` with `left`.
function _gw_int(o::_GwIO,n::Integer,width::Int=0;left::Bool=false)
    text=o.text;k=32;u=UInt64(abs(n))
    while true
        q,r=divrem(u,UInt64(10));text[k]=UInt8('0')+(r%UInt8)
        u=q;u==0 && break
        k-=1
    end
    n<0 && (k-=1;text[k]=UInt8('-'))
    return _gw_put(o,k,32,width;left)
end
_gw_lpad_int(o::_GwIO,n::Integer,width::Int)=_gw_int(o,n,width)
_gw_rpad_int(o::_GwIO,n::Integer,width::Int)=_gw_int(o,n,width;left=true)

# C's printf("%<width>.<p>g", x) for finite x (`%G` with `upper`): p significant
# digits (p >= 2) without trailing zeros, exponent style below 1e-4 and from
# 10^p on.
function _gw_g(o::_GwIO,x::Float64,p::Int=16,width::Int=0;upper::Bool=false)
    text=o.text;k=0
    signbit(x) && (k+=1;text[k]=UInt8('-'))
    if x==0
        k+=1;text[k]=UInt8('0')
        return _gw_put(o,1,k,width)
    end
    b=o.digits;stop=Base.Ryu.writeexp(b,1,abs(x),p-1)-1
    # d.ddde±XX: digit i of the significand is byte 1 or i+1.
    epos=p+2;X=0
    for i in epos+2:stop;X=10X+Int(b[i]-UInt8('0'));end
    b[epos+1]==UInt8('-') && (X=-X)
    digit(i)=i==1 ? b[1] : b[i+1]
    nd=p
    while nd>1 && digit(nd)==UInt8('0');nd-=1;end
    if X< -4 || X>=p
        k+=1;text[k]=digit(1)
        nd>1 && (k+=1;text[k]=UInt8('.'))
        for i in 2:nd;k+=1;text[k]=digit(i);end
        k+=1;text[k]=upper ? UInt8('E') : UInt8('e')
        for i in epos+1:stop;k+=1;text[k]=b[i];end
    elseif X>=0
        for i in 1:X+1;k+=1;text[k]=i<=nd ? digit(i) : UInt8('0');end
        nd>X+1 && (k+=1;text[k]=UInt8('.'))
        for i in X+2:nd;k+=1;text[k]=digit(i);end
    else
        k+=1;text[k]=UInt8('0');k+=1;text[k]=UInt8('.')
        for _ in 1:-X-1;k+=1;text[k]=UInt8('0');end
        for i in 1:nd;k+=1;text[k]=digit(i);end
    end
    return _gw_put(o,1,k,width)
end
_gw_g16(o::_GwIO,x::Float64)=_gw_g(o,x)

# C's printf("%<width>.<p>E", x) with `exponent` as the exponent character.
function _gw_e(o::_GwIO,x::Float64,p::Int,width::Int=0;exponent::Char='E')
    stop=Base.Ryu.writeexp(o.text,1,x,p,false,false,false,UInt8(exponent))-1
    return _gw_put(o,1,stop,width)
end

function _gw_xyz(o::_GwIO,m::MixedMesh,row)
    _gw_g(o,m.coords[1,row]);Base.write(o,UInt8(' '))
    _gw_g(o,m.coords[2,row]);Base.write(o,UInt8(' '))
    _gw_g(o,m.coords[3,row])
    return nothing
end

# ── SU2 ──────────────────────────────────────────────────────────────────────
function _gmsh_write_su2(path,m::MixedMesh,physical_names,memberships)
    v=_gmsh_writer_view(m,memberships)
    ndime=maximum((msh_dimension(msh) for msh in v.types);init=0)
    ndime in (2,3) || throw(ArgumentError("API.write: SU2 mesh output valid only for 2D or 3D models (not $(ndime)D)"))
    # Elements of the top-dimension entities, ordered by element number;
    # nodes they use, ordered by node number, indexed from 0.
    elems=Tuple{Int32,Int32}[]
    for (i,e) in enumerate(v.entities)
        e[1]==ndime || continue
        append!(elems,v.cells[i])
    end
    sort!(elems;by=c->_gw_elem_tag(m,c))
    index=zeros(Int,size(m.coords,2))
    for c in elems,k in 1:_gw_nvertices(v,c);index[_gw_vertex(v,c,k)]=1;end
    used=findall(!iszero,index)
    sort!(used;by=row->v.node_tags[row])
    for (i,row) in enumerate(used);index[row]=i;end
    blocks=_gw_blocks(v,msh->_GW_SU2[msh])
    cell(io,c)=begin
        block=blocks[c[1]];print(io,block.name);Base.write(io,UInt8(' '))
        for k in block.order
            _gw_int(io,index[_gw_vertex(v,c,k)]-1);Base.write(io,UInt8(' '))
        end
    end
    _gw_open(path,"API.write") do io
        println(io,"NDIME= ",ndime)
        println(io,"NELEM= ",length(elems))
        for (num,c) in enumerate(elems)
            cell(io,c);_gw_int(io,num-1);Base.write(io,UInt8('\n'))
        end
        println(io,"NPOIN= ",length(used))
        for (i,row) in enumerate(used)
            _gw_g(io,m.coords[1,row]);Base.write(io,UInt8(' '));_gw_g(io,m.coords[2,row])
            ndime==3 && (Base.write(io,UInt8(' '));_gw_g(io,m.coords[3,row]))
            Base.write(io,UInt8(' '));_gw_int(io,i-1);Base.write(io,UInt8('\n'))
        end
        groups=_gw_physical_groups(v,ndime-1)
        if !isempty(groups)
            println(io,"NMARK= ",length(groups))
            for (tag,members) in groups
                n=sum(length(v.cells[i]) for i in members;init=0)
                n==0 && continue
                println(io,"MARKER_TAG= ",_gw_physical_name(physical_names,ndime-1,tag))
                println(io,"MARKER_ELEMS= ",n)
                for i in members,c in v.cells[i]
                    cell(io,c);Base.write(io,UInt8('\n'))
                end
            end
        end
    end
end

# GModel::getPhysicalGroups(dim): physical tag => member entities by tag.
function _gw_physical_groups(v::_GmshWriterView,dim::Int)
    groups=Dict{Int32,Vector{Int}}()
    for (i,e) in enumerate(v.entities)
        e[1]==dim || continue
        for p in v.physicals[i]
            members=get!(()->Int[],groups,abs(p))
            i in members || push!(members,i)
        end
    end
    return sort!(collect(groups);by=first)
end

const _GW_UNNAMED=("PhysicalPoint","PhysicalLine","PhysicalSurface","PhysicalVolume")
function _gw_physical_name(physical_names,dim,tag;unnamed=_GW_UNNAMED)
    name=get(physical_names,(dim,Int(tag)),"")
    isempty(name) && (name=unnamed[dim+1]*string(tag))
    return replace(name,' '=>'_')
end

# ── Nastran BDF (Mesh.BdfFieldFormat 0 free, 1 small and 2 large fields) ─────
# double_to_char8: the first 8 characters of a value.
function _gw_char8(o::_GwIO,x::Float64;pad::Bool)
    text=o.text
    stop=if 1e-3<=x<1e6 || -1e6<=x< -1e-3
        Base.Ryu.writefixed(text,1,x,6)
    else
        Base.Ryu.writeexp(text,1,x,x>=0 ? 2 : 1,false,false,false,UInt8('E'))
    end-1
    return _gw_put(o,1,min(stop,8),pad ? 8 : 0;left=true)
end
const _GW_BDF_LARGE=Format("%-#16.9G")

function _gmsh_write_bdf(path,m::MixedMesh,memberships;field_format::Int=1,element_tag_type::Int=1)
    v=_gmsh_writer_view(m,memberships)
    index,_=_gw_index(v;renumber=false)
    blocks=_gw_blocks(v,msh->_GW_BDF[msh])
    _gw_open(path,"API.write") do io
        println(io,"\$ Created by Gmsh")
        for rows in v.nodes,row in rows
            index[row]<0 && continue
            if field_format==0
                print(io,"GRID,");_gw_int(io,index[row]);print(io,",0")
                for axis in 1:3;Base.write(io,UInt8(','));_gw_char8(io,m.coords[axis,row];pad=false);end
            elseif field_format==1
                print(io,"GRID    ");_gw_rpad_int(io,index[row],8);print(io,"0       ")
                for axis in 1:3;_gw_char8(io,m.coords[axis,row];pad=true);end
            else
                print(io,"GRID*   ");_gw_rpad_int(io,index[row],16);_gw_rpad_int(io,0,16)
                format(io,_GW_BDF_LARGE,m.coords[1,row]);format(io,_GW_BDF_LARGE,m.coords[2,row])
                print(io,"\n*       ");format(io,_GW_BDF_LARGE,m.coords[3,row])
            end
            Base.write(io,UInt8('\n'))
        end
        for i in eachindex(v.entities)
            reversed=_gw_physical(v,i)<0
            tag=_gw_element_tag(v,i,element_tag_type)
            for c in v.cells[i]
                block=blocks[c[1]];isempty(block.name) && continue
                num=_gw_elem_tag(m,c);n=_gw_nvertices(v,c);ncont=0
                print(io,block.name)
                if field_format==0
                    Base.write(io,UInt8(','));_gw_int(io,num);Base.write(io,UInt8(','));_gw_int(io,tag)
                else
                    for _ in ncodeunits(block.name)+1:8;Base.write(io,UInt8(' '));end
                    _gw_rpad_int(io,num,8);_gw_rpad_int(io,tag,8)
                end
                for (position,k) in enumerate(reversed ? block.reversed : block.order)
                    node=index[_gw_vertex(v,c,k)]
                    if field_format==0
                        Base.write(io,UInt8(','));_gw_int(io,node)
                    else
                        _gw_rpad_int(io,node,8)
                    end
                    position!=n && (position+2)%8==0 || continue
                    ncont+=1;mark="EFGH"[ncont]
                    if field_format==0
                        print(io,",+",mark);_gw_int(io,num);print(io,"\n+",mark);_gw_int(io,num)
                    elseif field_format==1
                        print(io,'+',mark);_gw_rpad_int(io,num,6)
                        print(io,"\n+",mark);_gw_rpad_int(io,num,6)
                    else
                        print(io,"\n        ")
                    end
                end
                n==2 && print(io,field_format==0 ? ",0.,0.,0." : "0.      0.      0.      ")
                Base.write(io,UInt8('\n'))
            end
        end
        println(io,"ENDDATA")
    end
end

# ── I-DEAS UNV (Mesh.UnvStrictFormat, Mesh.SaveGroupsOfElements/Nodes) ──────
# A negative Mesh.SaveGroupsOf* selects dimensions by its decimal digits.
_gw_digit(option::Int,dim::Int)=(-option÷10^dim)%10
_gw_saves_groups(option::Int,dim::Int)=option>0 || (option<0 && _gw_digit(option,dim)==1)

# Rows of the nodes the elements of some entities use, by node tag.
function _gw_group_nodes(v::_GmshWriterView,members)
    nodes=Int32[]
    for i in members,c in v.cells[i],k in 1:_gw_nvertices(v,c);push!(nodes,_gw_vertex(v,c,k));end
    return sort!(unique!(sort!(nodes));by=row->v.node_tags[row])
end

function _gmsh_write_unv(path,m::MixedMesh,physical_names,memberships;groups_of_elements::Int=0,
                         groups_of_nodes::Int=0,strict_format::Bool=true)
    v=_gmsh_writer_view(m,memberships)
    index,_=_gw_index(v;renumber=false)
    exponent=strict_format ? 'D' : 'E'
    # Gmsh's UNV writer calls an unnamed point group `PhysicalLine`.
    unnamed=("PhysicalLine",_GW_UNNAMED[2:4]...)
    _gw_open(path,"API.write") do io
        print(io,"    -1\n  2411\n")
        for rows in v.nodes,row in rows
            index[row]<0 && continue
            _gw_lpad_int(io,index[row],10);print(io,"         1         1        11\n")
            for axis in 1:3;_gw_e(io,m.coords[axis,row],16,25;exponent);end
            Base.write(io,UInt8('\n'))
        end
        print(io,"    -1\n    -1\n  2412\n")
        # Gmsh passes no physical tag here, so reversed members stay as stored.
        # It skips points and pyramids. A quadratic UNV record visits its edge
        # nodes between corners.
        blocks=map(v.types) do msh
            type,order=IO._UNV_WRITE_TABLE[msh]
            (;type=msh_family(msh) in (:pnt,:pyr) ? 0 : type,
              order=order===nothing ? collect(1:msh_spec(msh).nnodes) : Int[order...])
        end
        for (i,e) in enumerate(v.entities),c in v.cells[i]
            block=blocks[c[1]];type=block.type;n=_gw_nvertices(v,c)
            type==0 && continue
            _gw_lpad_int(io,_gw_elem_tag(m,c),10);_gw_lpad_int(io,type,10)
            _gw_lpad_int(io,e[2],10);print(io,"         0         7")
            _gw_lpad_int(io,n,10);Base.write(io,UInt8('\n'))
            (type==21 || type==24) && print(io,"         0         0         0\n")
            for (position,k) in enumerate(block.order)
                _gw_lpad_int(io,index[_gw_vertex(v,c,k)],10)
                position%8==0 && Base.write(io,UInt8('\n'))
            end
            # `if(n - 1 % 8 != 7)`, that is n - 1 != 7.
            n==8 || Base.write(io,UInt8('\n'))
        end
        print(io,"    -1\n")
        if groups_of_nodes!=0 || groups_of_elements!=0
            print(io,"    -1\n  2477\n")
            for dim in 0:3
                save_nodes=_gw_saves_groups(groups_of_nodes,dim)
                save_elems=_gw_saves_groups(groups_of_elements,dim)
                for (tag,members) in _gw_physical_groups(v,dim)
                    nodes=save_nodes ? _gw_group_nodes(v,members) : Int32[]
                    nele=save_elems ? sum(length(v.cells[i]) for i in members;init=0) : 0
                    _gw_lpad_int(io,tag,10)
                    for _ in 1:6;_gw_lpad_int(io,0,10);end
                    _gw_lpad_int(io,length(nodes)+nele,10);Base.write(io,UInt8('\n'))
                    print(io,_gw_physical_name(physical_names,dim,tag;unnamed),'\n')
                    row=0
                    for node in nodes
                        row==2 && (Base.write(io,UInt8('\n'));row=0)
                        _gw_lpad_int(io,7,10);_gw_lpad_int(io,index[node],10)
                        print(io,"         0         0");row+=1
                    end
                    row==2 && (Base.write(io,UInt8('\n'));row=0)
                    if save_elems
                        for i in members,c in v.cells[i]
                            row==2 && (Base.write(io,UInt8('\n'));row=0)
                            _gw_lpad_int(io,8,10);_gw_lpad_int(io,_gw_elem_tag(m,c),10)
                            print(io,"         0         0");row+=1
                        end
                        Base.write(io,UInt8('\n'))
                    else
                        row==1 && Base.write(io,UInt8('\n'))
                    end
                end
            end
            print(io,"    -1\n")
        end
    end
end

# ── INRIA MEDIT .mesh ───────────────────────────────────────────────────────
function _gmsh_write_mesh(path,m::MixedMesh,memberships;element_tag_type::Int=1)
    v=_gmsh_writer_view(m,memberships)
    index,nvertices=_gw_index(v;renumber=true)
    blocks=_gw_blocks(v,msh->_GW_MESH[msh])
    _gw_open(path,"API.write") do io
        print(io," MeshVersionFormatted 2\n Dimension\n 3\n Vertices\n ",nvertices,'\n')
        for (i,e) in enumerate(v.entities),row in v.nodes[i]
            index[row]<0 && continue
            Base.write(io,UInt8(' '))
            for axis in 1:3;_gw_g(io,m.coords[axis,row],14,20;upper=true);print(io,"      ");end
            _gw_int(io,e[2]);Base.write(io,UInt8('\n'))
        end
        for msh in _GW_MESH_SECTIONS
            n=sum(size(nodes,2) for (type,nodes) in zip(v.types,v.connect) if type==msh;init=0)
            n==0 && continue
            print(io,_GW_MESH[msh][1],"\n ",n,'\n')
            for i in eachindex(v.entities)
                v.entities[i][1]==msh_dimension(msh) || continue
                reversed=_gw_physical(v,i)<0
                tag=_gw_element_tag(v,i,element_tag_type)
                for c in v.cells[i]
                    _gw_type(v,c)==msh || continue
                    block=blocks[c[1]]
                    for k in (reversed ? block.reversed : block.order)
                        Base.write(io,UInt8(' '));_gw_int(io,index[_gw_vertex(v,c,k)])
                    end
                    Base.write(io,UInt8(' '));_gw_int(io,tag);Base.write(io,UInt8('\n'))
                end
            end
        end
        print(io," End\n")
    end
end

# ── legacy VTK (ASCII) ──────────────────────────────────────────────────────
# The cell types and vertex orders come from the table of the view writer,
# which covers high-order cells that Gmsh lists in an order VTK does not use.
function _gmsh_write_vtk(path,m::MixedMesh,model_name::AbstractString,memberships)
    v=_gmsh_writer_view(m,memberships)
    index,nvertices=_gw_index(v;renumber=true)
    layouts=[msh==6 ? (type=13,order=[1,3,2,4,6,5]) :
             _native_model_view_vtk_cell(msh,"API.write") for msh in v.types]
    _gw_open(path,"API.write") do io
        print(io,"# vtk DataFile Version 2.0\n",model_name,", Created by Gmsh 4.15.2 \nASCII\n",
            "DATASET UNSTRUCTURED_GRID\nPOINTS ",nvertices," double\n")
        for rows in v.nodes,row in rows
            index[row]<0 && continue
            _gw_xyz(io,m,row);Base.write(io,UInt8('\n'))
        end
        ncells=sum(length,v.cells;init=0)
        nint=sum(length,v.connect;init=0)+ncells
        print(io,"\nCELLS ",ncells," ",nint,'\n')
        for list in v.cells,c in list
            _gw_int(io,_gw_nvertices(v,c))
            for k in layouts[c[1]].order
                Base.write(io,UInt8(' '));_gw_int(io,index[_gw_vertex(v,c,k)]-1)
            end
            Base.write(io,UInt8('\n'))
        end
        print(io,"\nCELL_TYPES ",ncells,'\n')
        for list in v.cells,c in list
            _gw_int(io,layouts[c[1]].type);Base.write(io,UInt8('\n'))
        end
        if any(i->!isempty(v.cells[i]) && !isempty(v.physicals[i]),eachindex(v.cells))
            print(io,"\nCELL_DATA ",ncells,"\nSCALARS CellEntityIds int 1\nLOOKUP_TABLE default\n")
            for (i,list) in enumerate(v.cells)
                tag=isempty(v.physicals[i]) ? -1 : Int(v.physicals[i][1])
                for _ in list;_gw_int(io,tag);Base.write(io,UInt8('\n'));end
            end
        end
    end
end

# ── STL ─────────────────────────────────────────────────────────────────────
# Quadratic cells give the facets of their corners.
function _gw_normal(v::_GmshWriterView,c)
    a=_gw_vertex(v,c,1);b=_gw_vertex(v,c,2);d=_gw_vertex(v,c,3);x=v.mesh.coords
    t1=(x[1,b]-x[1,a],x[2,b]-x[2,a],x[3,b]-x[3,a]);t2=(x[1,d]-x[1,a],x[2,d]-x[2,a],x[3,d]-x[3,a])
    n2=t1[1]*t2[2]-t1[2]*t2[1];n1=-t1[1]*t2[3]+t1[3]*t2[1];n0=t1[2]*t2[3]-t1[3]*t2[2]
    mod=sqrt(n0*n0+n1*n1+n2*n2)
    if mod!=0.0
        inv=1.0/mod;n0*=inv;n1*=inv;n2*=inv
    end
    return (n0,n1,n2)
end

function _gw_stl_solid(io,v,faces,name,binary)
    m=v.mesh
    if binary
        header=zeros(UInt8,80)
        copyto!(header,1,codeunits(name),1,min(79,ncodeunits(name)))
        Base.write(io,header)
        facets=0
        for i in faces,c in v.cells[i]
            facets+=_gw_family(v,c)===:qua ? 2 : 1
        end
        Base.write(io,UInt32(facets))
    else
        print(io,"solid ",name,'\n')
    end
    for i in faces,c in v.cells[i]
        n=_gw_normal(v,c)
        for sub in 1:(_gw_family(v,c)===:qua ? 2 : 1)
            corners=sub==1 ? (1,2,3) : (1,3,4)
            if binary
                Base.write(io,Float32(n[1]),Float32(n[2]),Float32(n[3]))
                for k in corners,a in 1:3;Base.write(io,Float32(m.coords[a,_gw_vertex(v,c,k)]));end
                Base.write(io,UInt16(0))
            else
                print(io,"facet normal ");_gw_g(io,n[1],6);Base.write(io,UInt8(' '))
                _gw_g(io,n[2],6);Base.write(io,UInt8(' '));_gw_g(io,n[3],6)
                print(io,"\n  outer loop\n")
                for k in corners
                    print(io,"    vertex ");_gw_xyz(io,m,_gw_vertex(v,c,k))
                    Base.write(io,UInt8('\n'))
                end
                print(io,"  endloop\nendfacet\n")
            end
        end
    end
    binary || print(io,"endsolid ",name,'\n')
end

function _gmsh_write_stl(path,m::MixedMesh,model;mode=0,save_all=false,binary::Bool=false)
    v=_gmsh_writer_view(m,model.entity_physicals)
    faces=[i for (i,e) in enumerate(v.entities) if e[1]==2]
    _gw_open(path,"API.write") do io
        if mode==1
            all_faces=save_all || isempty(model_physical_groups(model))
            for i in faces
                owner=v.entities[i]
                all_faces || !isempty(v.physicals[i]) || continue
                name=get(model.entity_names,owner,"")
                isempty(name) && (name="Gmsh Surface $(owner[2])")
                _gw_stl_solid(io,v,(i,),name,binary)
            end
        elseif mode==2
            # A face in several groups is emitted once for each membership.
            by_tag=Dict(v.entities[i][2]=>i for i in faces)
            for key in model_physical_groups(model,2)
                members=Model.model_entities_for_physical_group(model,key...)
                indices=[by_tag[tag] for tag in members if haskey(by_tag,tag)]
                name=get(model.physical_names,key,"")
                isempty(name) && (name="Gmsh Physical Surface $(key[2])")
                _gw_stl_solid(io,v,indices,name,binary)
            end
        else
            _gw_stl_solid(io,v,faces,"Created by Gmsh",binary)
        end
    end
end

# ── Abaqus INP ──────────────────────────────────────────────────────────────
# `complete` gives the unselected mesh for the per-entity node sets of digit 2
# in a negative Mesh.SaveGroupsOfNodes, which Gmsh writes for every entity.
function _gmsh_write_inp(path,m::MixedMesh,physical_names,memberships;groups_of_elements::Int=1,
                         groups_of_nodes::Int=0,complete=()->m)
    v=_gmsh_writer_view(m,memberships)
    index,_=_gw_index(v;renumber=false)
    blocks=_gw_blocks(v,msh->_GW_INP[msh])
    kinds=("Point","Line","Surface","Volume")
    function list(io,title,numbers)
        print(io,title,'\n')
        for (n,number) in enumerate(numbers)
            n>1 && (n-1)%10==0 && Base.write(io,UInt8('\n'))
            _gw_int(io,number);print(io,", ")
        end
        Base.write(io,UInt8('\n'))
    end
    _gw_open(path,"API.write") do io
        print(io,"*Heading\n ",path,"\n*NODE\n")
        for rows in v.nodes,row in rows
            index[row]<0 && continue
            _gw_int(io,index[row])
            for axis in 1:3;print(io,", ");_gw_g(io,m.coords[axis,row],14);end
            Base.write(io,UInt8('\n'))
        end
        print(io,"******* E L E M E N T S *************\n")
        for (i,e) in enumerate(v.entities)
            groups_of_elements>=0 || _gw_digit(groups_of_elements,e[1])!=0 || continue
            previous=0
            for c in v.cells[i]
                msh=_gw_type(v,c);block=blocks[c[1]];isempty(block.name) && continue
                msh==previous ||
                    print(io,"*ELEMENT, type=",block.name,", ELSET=",kinds[e[1]+1],e[2],'\n')
                previous=msh
                _gw_int(io,_gw_elem_tag(m,c));print(io,", ");n=_gw_nvertices(v,c)
                for (position,k) in enumerate(block.order)
                    _gw_int(io,index[_gw_vertex(v,c,k)])
                    position==n && continue
                    print(io,", ")
                    position>1 && (position+1)%16==0 && Base.write(io,UInt8('\n'))
                end
                Base.write(io,UInt8('\n'))
            end
        end
        for dim in 1:3
            _gw_saves_groups(groups_of_elements,dim) || continue
            for (tag,members) in _gw_physical_groups(v,dim)
                list(io,"*ELSET,ELSET="*_gw_physical_name(physical_names,dim,tag),
                    (_gw_elem_tag(m,c) for i in members for c in v.cells[i]))
            end
        end
        whole=groups_of_nodes<0 && any(dim->_gw_digit(groups_of_nodes,dim)==2,0:3) ?
            _gmsh_writer_view(complete(),memberships) : v
        saved=whole===v ? nothing : Dict(v.node_tags[row]=>index[row] for row in eachindex(index))
        for dim in 0:3
            if _gw_saves_groups(groups_of_nodes,dim)
                for (tag,members) in _gw_physical_groups(v,dim)
                    list(io,"*NSET,NSET="*_gw_physical_name(physical_names,dim,tag),
                        (index[row] for row in _gw_group_nodes(v,members)))
                end
            elseif groups_of_nodes<0 && _gw_digit(groups_of_nodes,dim)==2
                for (i,e) in enumerate(whole.entities)
                    e[1]==dim && !isempty(whole.cells[i]) || continue
                    # -1 stands for a node the file does not hold.
                    list(io,"*NSET,NSET="*kinds[dim+1]*string(e[2]),
                        (get(saved,whole.node_tags[row],-1) for row in _gw_group_nodes(whole,(i,))))
                end
            end
        end
    end
end
