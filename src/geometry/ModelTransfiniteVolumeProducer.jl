# A transfinite fill consumes already-emitted Surface vectors. Boundary rows
# retain their public identity; only the higher assembly allocates interiors.
# The native initial-Delaunay birth ledger remains a separate producer.
# A transfinite quadrilateral grid has a logical cell before either Surface
# or Volume chooses a diagonal. Certify each complete cell partition through
# its UID incidence, independently of coordinates and diagonal selection.
include("ModelTransfiniteGridAlias.jl")

# The node identities of a grid cell in increasing order, with their count:
# the key its UID incidence is looked up by. A cell of more than four nodes
# has count -1 (no grid cell has that support).
struct _ModelGridKey
    count::Int8
    ids::NTuple{4,UInt64}
end

function _model_grid_key(cell)
    ids=(UInt64(0),UInt64(0),UInt64(0),UInt64(0));count=0
    for value in cell
        count+=1
        count<=4 || return _ModelGridKey(Int8(-1),ids)
        id=UInt64(value)
        slot=count
        while slot>1 && ids[slot-1]>id
            ids=Base.setindex(ids,ids[slot-1],slot);slot-=1
        end
        ids=Base.setindex(ids,id,slot)
    end
    return _ModelGridKey(Int8(count),ids)
end

# Whether the key's identities are distinct (they are sorted).
function _model_grid_key_distinct(key::_ModelGridKey)
    for slot in 2:key.count
        key.ids[slot]==key.ids[slot-1] && return false
    end
    return true
end

# The key of `vertices` (a support of `count` distinct identities) without
# its slot `missing`.
function _model_grid_key_without(vertices::NTuple{4,UInt64},count::Int,missing::Int)
    return _model_grid_key(ntuple(slot->vertices[slot<missing ? slot : slot+1],3))
end

# Whether `key` (sorted) holds `id`.
function _model_grid_key_holds(key::_ModelGridKey,id::UInt64)
    for slot in 1:key.count
        key.ids[slot]==id && return true
    end
    return false
end

# The distinct identities of a panel in first-occurrence order and their
# number (`unique` of the panel).
function _model_grid_support(panel)
    vertices=(UInt64(0),UInt64(0),UInt64(0),UInt64(0));count=0
    for value in panel
        id=UInt64(value);seen=false
        for slot in 1:count
            vertices[slot]==id && (seen=true;break)
        end
        seen && continue
        count+=1
        count<=4 || return vertices,count
        vertices=Base.setindex(vertices,id,count)
    end
    return vertices,count
end

function _model_transfinite_grid_partition(panels,cells,caller)
    possible=Dict{_ModelGridKey,Int}()
    sizehint!(possible,5*length(panels))
    supports=Vector{NTuple{4,UInt64}}(undef,length(panels))
    counts=Vector{Int}(undef,length(panels))
    for (index,panel) in enumerate(panels)
        vertices,count=_model_grid_support(panel)
        count in (3,4) || throw(ArgumentError(
            "$caller: transfinite grid cell has no triangle or quadrilateral support"))
        supports[index]=vertices;counts[index]=count
        for missing in 0:(count==4 ? 4 : 0)
            key=missing==0 ? _model_grid_key(ntuple(slot->vertices[slot],count)) :
                _model_grid_key_without(vertices,count,missing)
            haskey(possible,key) && throw(ArgumentError(
                "$caller: transfinite grid cells have ambiguous UID incidence"))
            possible[key]=index
        end
    end
    # The cells each panel receives: their number and the first two.
    received=zeros(Int,length(panels))
    first_faces=Vector{_ModelGridKey}(undef,length(panels))
    second_faces=Vector{_ModelGridKey}(undef,length(panels))
    mapping=Dict{_ModelGridKey,Int}()
    sizehint!(mapping,length(cells))
    for cell in cells
        face=_model_grid_key(cell)
        face.count in (3,4) && _model_grid_key_distinct(face) || throw(ArgumentError(
            "$caller: transfinite boundary cell has invalid UID incidence"))
        index=get(possible,face,0)
        index>0 || throw(ArgumentError(
            "$caller: transfinite boundary cell crosses its recorded grid cells"))
        haskey(mapping,face) && throw(ArgumentError(
            "$caller: transfinite boundary cell repeats UID incidence"))
        mapping[face]=index
        received[index]+=1
        received[index]==1 && (first_faces[index]=face)
        received[index]==2 && (second_faces[index]=face)
    end
    for index in eachindex(supports)
        vertices=supports[index];count=counts[index]
        whole=_model_grid_key(ntuple(slot->vertices[slot],count))
        received[index]==1 && first_faces[index]==whole && continue
        count==4 && received[index]==2 && first_faces[index].count==3 &&
            second_faces[index].count==3 ||
            throw(ArgumentError("$caller: transfinite grid cell lacks complete boundary coverage"))
        first,second=first_faces[index],second_faces[index]
        # Two triangles of distinct identities: they cover the four
        # vertices and share two of them exactly when their union has four.
        shared=0;covered=true
        for slot in 1:4
            id=vertices[slot]
            in_first=_model_grid_key_holds(first,id);in_second=_model_grid_key_holds(second,id)
            covered&=in_first || in_second
            shared+=in_first && in_second
        end
        diagonal=(_model_grid_key_holds(first,vertices[1]) && _model_grid_key_holds(second,vertices[1]) &&
                  _model_grid_key_holds(first,vertices[3]) && _model_grid_key_holds(second,vertices[3])) ||
                 (_model_grid_key_holds(first,vertices[2]) && _model_grid_key_holds(second,vertices[2]) &&
                  _model_grid_key_holds(first,vertices[4]) && _model_grid_key_holds(second,vertices[4]))
        covered && shared==2 && diagonal ||
            throw(ArgumentError("$caller: transfinite grid triangle pair has an invalid diagonal"))
    end
    return mapping
end

# A compact triangle producer can join atoms on adjacent logical panels.
# Retain its original triangles, rather than assuming every emitted Quad is
# contained in one panel. The ordinary panel certificate still certifies the
# retained atoms themselves and the final Volume exterior.
function _model_transfinite_grid_compact_atoms(ids,triangles,panels,caller)
    triangles isa AbstractMatrix && size(triangles,1)==3 &&
        eltype(triangles)<:Integer && !(eltype(triangles)<:Bool) ||
        throw(ArgumentError("$caller: compact Surface lacks its triangle constructor rows"))
    atoms=NTuple{3,UInt64}[]
    sizehint!(atoms,size(triangles,2))
    for column in axes(triangles,2)
        rows=triangles[:,column]
        all(row->1<=row<=length(ids),rows) || throw(ArgumentError(
            "$caller: compact triangle constructor references an absent grid row"))
        push!(atoms,ntuple(slot->UInt64(ids[rows[slot]]),3))
    end
    _model_transfinite_grid_partition(panels,atoms,caller)
    return atoms
end

function _model_transfinite_grid_edge_chain(cells)
    chain=Dict{Tuple{UInt64,UInt64},Int}()
    for cell in cells,slot in eachindex(cell)
        first=UInt64(cell[slot]);second=UInt64(cell[mod1(slot+1,length(cell))])
        edge=minmax(first,second)
        value=get(chain,edge,0)+(first<second ? 1 : -1)
        value==0 ? delete!(chain,edge) : (chain[edge]=value)
    end
    return chain
end

function _model_transfinite_grid_atomic_partition(atoms,cells,caller)
    lookup=Dict{Tuple,Int}()
    incidence=Dict{Tuple{UInt64,UInt64},Tuple{Int,Int}}()
    for (index,atom) in enumerate(atoms)
        length(atom)==3 && allunique(atom) || throw(ArgumentError(
            "$caller: compact constructor atom has invalid UID incidence"))
        key=Tuple(sort(UInt64.(collect(atom))))
        haskey(lookup,key) && throw(ArgumentError(
            "$caller: compact constructor repeats an atomic triangle"))
        lookup[key]=index
        for slot in 1:3
            first=UInt64(atom[slot]);second=UInt64(atom[mod1(slot+1,3)])
            edge=minmax(first,second)
            count,direction=get(incidence,edge,(0,0))
            count+=1;direction+=first<second ? 1 : -1
            count<=2 && (count==1 || direction==0) || throw(ArgumentError(
                "$caller: compact constructor atoms are not an oriented conforming sheet"))
            incidence[edge]=(count,direction)
        end
    end
    consumed=falses(length(atoms))
    orientation=0
    for cell in cells
        count=length(cell)
        count in (3,4) && allunique(cell) || throw(ArgumentError(
            "$caller: compact Surface cell has invalid UID incidence"))
        covered=Int[]
        if count==3
            key=Tuple(sort(UInt64.(collect(cell))))
            index=get(lookup,key,0)
            index>0 && push!(covered,index)
        else
            for missing in 1:4
                key=Tuple(sort(UInt64[cell[slot] for slot in 1:4 if slot!=missing]))
                index=get(lookup,key,0)
                index>0 && push!(covered,index)
            end
        end
        length(covered)==count-2 || throw(ArgumentError(
            "$caller: compact Surface cell crosses its recorded atomic triangles"))
        # An oriented boundary comparison requires the two triangles to
        # share the actual Quad diagonal. It rejects bow-ties and mismatched
        # cyclic corner orders without consulting mesh coordinates.
        atom_chain=_model_transfinite_grid_edge_chain(atoms[covered])
        cell_chain=_model_transfinite_grid_edge_chain((cell,))
        current=atom_chain==cell_chain ? 1 :
            (length(atom_chain)==length(cell_chain) &&
             all(get(cell_chain,edge,0)==-value for (edge,value) in atom_chain) ? -1 : 0)
        current!=0 || throw(ArgumentError(
            "$caller: compact Surface cell changes its constructor edge orientation"))
        orientation==0 && (orientation=current)
        current==orientation || throw(ArgumentError(
            "$caller: compact Surface cells have inconsistent constructor orientation"))
        for index in covered
            !consumed[index] || throw(ArgumentError(
                "$caller: compact Surface cells overlap a recorded atomic triangle"))
            consumed[index]=true
        end
    end
    all(consumed) || throw(ArgumentError(
        "$caller: compact Surface cells leave recorded atomic triangles uncovered"))
    return nothing
end

function _model_transfinite_grid_panels(ids,extents,caller)
    width,height=extents
    width>0 && height>0 && length(ids)==(width+1)*(height+1) || throw(ArgumentError(
        "$caller: transfinite boundary grid extent does not align with its UID rows"))
    panels=NTuple{4,UInt64}[]
    sizehint!(panels,width*height)
    stride=width+1
    for j in 0:height-1,i in 0:width-1
        first=i+1+j*stride
        panel=(UInt64(ids[first]),UInt64(ids[first+1]),UInt64(ids[first+1+stride]),UInt64(ids[first+stride]))
        _model_grid_support(panel)[2]>=3 || continue # Collapsed/compact aliased slots are not cells.
        push!(panels,panel)
    end
    return panels
end

# The source UIDs of one linear Surface cell, in its order.
const _ModelGridCell=Union{NTuple{3,UInt64},NTuple{4,UInt64}}
# A cell type and its source UIDs. Written as a union of tuples, the vector
# holds them inline (a tuple with a union field would be boxed).
const _ModelGridSourceCell=Union{Tuple{Int,NTuple{3,UInt64}},Tuple{Int,NTuple{4,UInt64}}}

# Keep the actual input and its ordered Surface products with the logical grids.
# The grid cells precede the independent Surface and Region diagonal choices.
struct _ModelTransfiniteGridFace
    owner::Int32
    ids::Vector{UInt64}
    extents::NTuple{2,Int}
    cells::Vector{_ModelGridSourceCell}
    element_tags::Vector{Vector{UInt64}}
    atomic_cells::Union{Nothing,Vector{NTuple{3,UInt64}}}
end

_ModelTransfiniteGridFace(owner,ids,extents,cells,element_tags)=
    _ModelTransfiniteGridFace(owner,ids,extents,cells,element_tags,nothing)

struct _ModelTransfiniteGridReceipt
    input::_ModelMeshAuthority
    faces::Vector{_ModelTransfiniteGridFace}
    aliases::Union{Nothing,_ModelTransfiniteGridAliasReceipt}
end

_ModelTransfiniteGridReceipt(input,faces)=_ModelTransfiniteGridReceipt(input,faces,nothing)

function _model_transfinite_grid_source_cells(input,product,caller)
    data=input.mesh.entity_data
    cells=_ModelGridSourceCell[]
    length(product.blocks)==length(product.element_tags) || throw(ArgumentError(
        "$caller: transfinite Surface product lacks its element bindings"))
    for (block,tags) in zip(product.blocks,product.element_tags)
        isempty(block.nodes) && continue
        block.msh in (2,3) && length(tags)==size(block.nodes,2) || throw(ArgumentError(
            "$caller: transfinite grid requires bound linear Surface cells"))
        sizehint!(cells,length(cells)+size(block.nodes,2))
        _model_transfinite_grid_source_cells!(cells,Int(block.msh),block.nodes,product.rows,
            data.external_node_tags,caller)
    end
    isempty(cells) && throw(ArgumentError("$caller: transfinite Surface grid has no cells"))
    return cells
end

function _model_transfinite_grid_source_cells!(cells::Vector{_ModelGridSourceCell},msh::Int,
        nodes::Matrix{Int32},rows::AbstractVector{<:Integer},labels::Vector{UInt64},caller)
    for column in axes(nodes,2)
        a=labels[rows[nodes[1,column]]];b=labels[rows[nodes[2,column]]];c=labels[rows[nodes[3,column]]]
        if msh==2
            a!=b && a!=c && b!=c || throw(ArgumentError(
                "$caller: transfinite Surface cell repeats a source UID"))
            push!(cells,(msh,(a,b,c)))
        else
            d=labels[rows[nodes[4,column]]]
            a!=b && a!=c && a!=d && b!=c && b!=d && c!=d || throw(ArgumentError(
                "$caller: transfinite Surface cell repeats a source UID"))
            push!(cells,(msh,(a,b,c,d)))
        end
    end
    return cells
end

function _model_transfinite_grid_receipt(input,face_ids,face_tags,counts,caller;
                                       mesh=nothing,compact=false,compact_triangles=nothing)
    input isa _ModelMeshAuthority && input.mesh!==nothing && input.mesh.entity_data!==nothing ||
        throw(ArgumentError("$caller: transfinite grid lacks actual input authority"))
    nu,nv,nw=counts
    extents=((nu,nw),(nv,nw),(nu,nw),(nv,nw),(nu,nv),(nu,nv))
    length(face_ids)==length(face_tags)==6 || throw(ArgumentError(
        "$caller: transfinite grid lacks its six canonical slots"))
    faces=_ModelTransfiniteGridFace[]
    owners=Set{Int32}()
    for slot in 1:6
        ids=face_ids[slot]
        ids===nothing && continue
        owner=Int32(face_tags[slot])
        owner>0 && !(owner in owners) || throw(ArgumentError(
            "$caller: transfinite grid repeats or omits a Surface owner"))
        push!(owners,owner)
        product=get(input.products,(2,owner),nothing)
        product!==nothing && product.owner==(2,owner) || throw(ArgumentError(
            "$caller: transfinite grid lacks its owned Surface product"))
        actual_ids=input.mesh.entity_data.external_node_tags[product.rows]
        Set(ids)==Set(actual_ids) && allunique(actual_ids) || throw(ArgumentError(
            "$caller: transfinite grid does not cover its actual Surface rows"))
        panels=_model_transfinite_grid_panels(ids,extents[slot],caller)
        cells=_model_transfinite_grid_source_cells(input,product,caller)
        atoms=if compact && slot in (5,6)
            if compact_triangles===nothing
                # Existing unrecombined receipts already carry their actual
                # triangles. A recombined receipt needs the producer trace.
                all(cell->first(cell)==2,cells) || throw(ArgumentError(
                    "$caller: recombined compact Surface lacks its atomic constructor trace"))
                captured=NTuple{3,UInt64}[Tuple(UInt64.(last(cell))) for cell in cells]
                _model_transfinite_grid_partition(panels,captured,caller)
                captured
            else
                length(compact_triangles)==6 || throw(ArgumentError(
                    "$caller: compact triangle constructor slots are incomplete"))
                _model_transfinite_grid_compact_atoms(ids,compact_triangles[slot],panels,caller)
            end
        else
            nothing
        end
        push!(faces,_ModelTransfiniteGridFace(owner,copy(ids),extents[slot],cells,
                                             deepcopy(product.element_tags),atoms))
    end
    length(faces) in (5,6) || throw(ArgumentError(
        "$caller: transfinite grid does not cover its Volume slots"))
    aliases=if compact
        mesh!==nothing && face_ids[4]===nothing && length(faces)==5 || throw(ArgumentError(
            "$caller: compact diagonal aliases require their recorded five-face constructor"))
        _model_transfinite_compact_alias_events(mesh,face_ids[3],counts,face_tags[3],caller)
    else
        nothing
    end
    return _ModelTransfiniteGridReceipt(input,faces,aliases)
end

function _model_transfinite_grid_boundary(receipt,input,source_tags,actual_faces,caller;mesh=nothing)
    receipt isa _ModelTransfiniteGridReceipt && receipt.input===input || throw(ArgumentError(
        "$caller: transfinite boundary lacks its current grid receipt"))
    panels=NTuple{4,UInt64}[]
    owners=Int32[]
    surface_cells=_ModelGridCell[]
    for face in receipt.faces
        product=get(input.products,(2,face.owner),nothing)
        product!==nothing && product.owner==(2,face.owner) || throw(ArgumentError(
            "$caller: transfinite grid Surface owner changed after emission"))
        cells=_model_transfinite_grid_source_cells(input,product,caller)
        isequal(cells,face.cells) && isequal(product.element_tags,face.element_tags) &&
            Set(input.mesh.entity_data.external_node_tags[product.rows])==Set(face.ids) ||
            throw(ArgumentError("$caller: transfinite Surface product changed after grid emission"))
        local_panels=_model_transfinite_grid_panels(face.ids,face.extents,caller)
        evidence=if face.atomic_cells===nothing
            _model_transfinite_grid_partition(local_panels,last.(cells),caller)
            last.(cells)
        else
            receipt.aliases!==nothing || throw(ArgumentError(
                "$caller: atomic Surface coverage lacks its compact grid constructor"))
            _model_transfinite_grid_partition(local_panels,face.atomic_cells,caller)
            _model_transfinite_grid_atomic_partition(face.atomic_cells,last.(cells),caller)
            face.atomic_cells
        end
        append!(panels,local_panels)
        append!(owners,fill(face.owner,length(local_panels)))
        append!(surface_cells,evidence)
    end
    # Global incidence also excludes overlapping cells on distinct owners.
    _model_transfinite_grid_partition(panels,surface_cells,caller)
    aliases=_model_transfinite_compact_alias_binding(receipt.aliases,receipt.faces,mesh,source_tags,caller)
    volume_cells=Tuple[]
    row_faces=Tuple[]
    for face in actual_faces
        ids=Tuple(iszero(source_tags[row]) ? get(aliases,row,UInt64(0)) : source_tags[row] for row in face)
        all(!iszero,ids) || throw(ArgumentError(
            "$caller: transfinite exterior face contains an unbound interior event"))
        push!(volume_cells,ids);push!(row_faces,face)
    end
    mapping=_model_transfinite_grid_partition(panels,volume_cells,caller)
    result=Dict{Tuple,Tuple{Int,Int32}}()
    for (face,ids) in zip(row_faces,volume_cells)
        result[face]=(2,owners[mapping[_model_grid_key(ids)]])
    end
    return result
end

struct _ModelTransfiniteVolumeEmission
    block::Int
    nodes::Matrix{Int32}
    columns::Vector{Int}
    rows::Vector{Int32}
    grid::Union{Nothing,_ModelTransfiniteGridReceipt}
end

_ModelTransfiniteVolumeEmission(block,nodes,columns,rows)=
    _ModelTransfiniteVolumeEmission(block,nodes,columns,rows,nothing)

struct _ModelTransfiniteVolumeProduction
    mesh::Union{Mesh,MixedMesh}
    boundary_node_tags::Vector{UInt64}
    boundary_node_retained::BitVector
    geometry::Union{Nothing,Mesh,MixedMesh}
    emission::_ModelTransfiniteVolumeEmission
    node_high_water::UInt64
    temporary_elements::UInt64
    element_tags::Vector{UInt64}
    element_high_water::UInt64
    # The volume driver validated `mesh` and the kernel certified every cell
    # by the exact orientation of its shadow tetrahedra (the simplex path by
    # the tetrahedra themselves); nothing moved or reversed the cells after
    # that. The API classification then has nothing left to prove.
    certified::Bool
end

function _model_transfinite_face_source(input,surf,count,caller)
    input===nothing && return nothing
    haskey(input.producer_rows,(2,Int32(surf))) || throw(ArgumentError(
        "$caller: transfinite Surface[$surf] lacks its emitted grid row binding"))
    source=_model_mesh_product(input,2,surf;caller,producer_order=true)
    source!==nothing && nnodes(source)==count || throw(ArgumentError(
        "$caller: transfinite Surface[$surf] actual grid differs from its declared layout"))
    all(block->msh_spec(block.msh).order==1,source.blocks) || throw(ArgumentError(
        "$caller: transfinite Surface[$surf] boundary grid must be first order"))
    return source
end

function _model_transfinite_source_point(source,row,geometry_points)
    tag=source.entity_data.external_node_tags[row]
    actual=ntuple(axis->source.coords[axis,row],3)
    return geometry_points===nothing ? actual : get(geometry_points,tag,actual)
end

function _model_transfinite_face_slot(ordered,junctions,caller)
    found=0;slot=0
    for p in 1:8,f in 1:6
        perm=_VOLUME_FACE_PERMS[p];corners=_VOLUME_FACE_SLOTS[f]
        all(k->ordered[corners[k]]==junctions[perm[k]],1:4) || continue
        found==0 || throw(ArgumentError("$caller: actual face grid has ambiguous canonical orientation"))
        found=p;slot=f
    end
    found>0 || throw(ArgumentError("$caller: actual face grid lacks a canonical volume slot"))
    return found,slot
end

# The copied Surface keeps the actual master's lattice frame. Declared slave
# loop order can differ by a rotation or reflection; Point counterparts give
# the frame relation without inspecting or matching mesh coordinates.
function _model_transfinite_quad_producer_frame(m,surf,input,caller,visited=Set{Int}())
    surf in visited && throw(ArgumentError("$caller: periodic Surface grid has a cyclic master chain"))
    push!(visited,surf)
    spec,signed_curves,curve_points,nside,_,junctions,_,_,_=
        _transfinite_surface_sides(m,surf,caller;_mesh_input=input)
    nside==4 || throw(ArgumentError("$caller: actual transfinite Surface[$surf] is not a four-sided grid"))
    constraint=get(m.periodic,(2,surf),nothing)
    if constraint===nothing
        haskey(input.producer_rows,(2,Int32(surf))) || throw(ArgumentError(
            "$caller: periodic master Surface[$surf] lacks its actual grid row binding"))
        corners,sides=isempty(spec.corners) ?
            _transfinite_chained_tri(m,signed_curves,curve_points,surf,caller) :
            (junctions,curve_points)
        return corners,length(sides[1])-1,length(sides[2])-1
    end
    master=Int(constraint.master_entity)
    corners,L,H=_model_transfinite_quad_producer_frame(m,master,input,caller,visited)
    point_map,_,_=_model_periodic_surface_edge_map(
        m,surf,master,constraint.affine,constraint.atol,caller)
    all(corner->haskey(point_map,corner),corners) || throw(ArgumentError(
        "$caller: periodic Surface[$surf] grid loses a master corner counterpart"))
    mapped=Int[point_map[corner] for corner in corners]
    length(mapped)==4 && allunique(mapped) && Set(mapped)==Set(junctions) ||
        throw(ArgumentError("$caller: periodic Surface[$surf] grid changes its four corner identities"))
    return mapped,L,H
end

function _model_transfinite_quad_face_source!(points,m,surf,ordered,spec,
    signed_curves,curve_points,junctions,input,geometry_points,slot,caller)
    input===nothing && return nothing
    producer_junctions,producer_sides=isempty(spec.corners) ?
        _transfinite_chained_tri(m,signed_curves,curve_points,surf,caller) :
        (junctions,curve_points)
    L=length(producer_sides[1])-1;H=length(producer_sides[2])-1
    if haskey(m.periodic,(2,surf))
        producer_junctions,L,H=_model_transfinite_quad_producer_frame(m,surf,input,caller)
    end
    source=_model_transfinite_face_source(input,surf,(L+1)*(H+1),caller)
    found,producer_slot=_model_transfinite_face_slot(ordered,producer_junctions,caller)
    producer_slot==slot || throw(ArgumentError("$caller: actual Surface[$surf] changes canonical slot"))
    M=iseven(found) ? H+1 : L+1
    size(points,2)==(L+1)*(H+1) || throw(ArgumentError("$caller: actual face grid extent differs"))
    ids=zeros(UInt64,size(points,2));written=falses(size(points,2))
    for row in axes(source.coords,2)
        index=row-1;i=index%(L+1);j=index÷(L+1)
        a,b=_volume_face_canonical_coords(found,i,j,L,H);target=a+1+b*M
        written[target] && throw(ArgumentError("$caller: actual face row is emitted twice"))
        point=_model_transfinite_source_point(source,row,geometry_points)
        points[:,target].=point;ids[target]=source.entity_data.external_node_tags[row]
        written[target]=true
    end
    all(written) || throw(ArgumentError("$caller: actual face grid row binding is incomplete"))
    return ids
end

function _model_transfinite_prism_face_source(input,surf,kernel,caller)
    return _model_transfinite_face_source(input,surf,nnodes(kernel),caller)
end

# Compact face expansions repeat actual lattice identities. Number them in
# the existing kernel's first-emission order; coordinates never select an ID.
function _model_transfinite_compact_ids(ids,n,caller)
    rows=Vector{Int32}(undef,length(ids));seen=Dict{UInt64,Int32}()
    for (i,id) in enumerate(ids)
        rows[i]=get!(seen,id) do
            Int32(length(seen)+1)
        end
    end
    length(seen)==(n+1)*(n+2)÷2 || throw(ArgumentError(
        "$caller: compact face identities do not cover its lattice"))
    return rows
end

struct _ModelTransfiniteCubeIndex
    npu::Int
    npv::Int
end
struct _ModelTransfinitePrismIndex
    npv::Int
    layer::Int
end
struct _ModelTransfiniteCompactIndex
    npv::Int
    nw::Int
    lattice::Int
    block::Int
    base5::Int
    lower::Vector{Int32}
    upper::Vector{Int32}
end

@inline _model_transfinite_volume_row(index::_ModelTransfiniteCubeIndex,i,j,k)=
    Int32(i+1+index.npu*(j+index.npv*k))
@inline _model_transfinite_volume_row(index::_ModelTransfinitePrismIndex,i,j,k)=
    Int32(k*index.layer+(i==0 ? 1 : 2+(i-1)*index.npv+j))
@inline function _model_transfinite_volume_row(index::_ModelTransfiniteCompactIndex,i,j,k)
    k==0 && return index.lower[i+1+j*index.npv]
    k==index.nw && return Int32(index.base5)+index.upper[i+1+j*index.npv]
    return Int32(index.lattice+(k-1)*index.block+(i==0 ? 1 : 2+(i-1)*index.npv+j))
end

function _model_transfinite_volume_bindings(mesh,face_ids,counts,caller;
    prism=false,compact=false)
    nu,nv,nw=counts
    tags=zeros(UInt64,nnodes(mesh));retained=falses(nnodes(mesh))
    index=if compact
        nu==nv || throw(ArgumentError("$caller: compact prism grid extents differ"))
        lower=_model_transfinite_compact_ids(face_ids[5],nu,caller)
        upper=_model_transfinite_compact_ids(face_ids[6],nu,caller)
        lattice=(nu+1)*(nu+2)÷2;block=1+nu*(nv+1)
        base5=lattice+(nw-1)*block
        _ModelTransfiniteCompactIndex(nv+1,nw,lattice,block,base5,lower,upper)
    elseif prism
        _ModelTransfinitePrismIndex(nv+1,1+nu*(nv+1))
    else
        _ModelTransfiniteCubeIndex(nu+1,nv+1)
    end
    function bind(slot,column,i,j,k)
        ids=face_ids[slot];ids===nothing && throw(ArgumentError(
            "$caller: actual volume face has no source identity grid"))
        row=_model_transfinite_volume_row(index,i,j,k);0<row<=nnodes(mesh) || throw(ArgumentError(
            "$caller: canonical volume event has no emitted row"))
        id=ids[column]
        !retained[row] || tags[row]==id || throw(ArgumentError(
            "$caller: volume junction receives distinct actual boundary identities"))
        tags[row]=id;retained[row]=true
        return nothing
    end
    for k in 0:nw,i in 0:nu
        bind(1,i+1+k*(nu+1),i,0,k)
        bind(3,i+1+k*(nu+1),i,nv,k)
    end
    for k in 0:nw,j in 0:nv
        bind(2,j+1+k*(nv+1),nu,j,k)
        prism || bind(4,j+1+k*(nv+1),0,j,k)
    end
    for j in 0:nv,i in 0:nu
        bind(5,i+1+j*(nu+1),i,j,0)
        bind(6,i+1+j*(nu+1),i,j,nw)
    end
    allunique(tags[retained]) || throw(ArgumentError(
        "$caller: distinct volume rows repeat an actual boundary identity"))
    return tags,retained
end

function _model_transfinite_volume_production(m,t,mesh,bindings,input,geometry_points,
    node_high_water,element_high_water,caller)
    tags,retained,layout=bindings[1],bindings[2],bindings[3]
    actual_faces=length(bindings)>=4 ? bindings[4] : nothing
    positions=Dict(tag=>row for (row,tag) in enumerate(input.mesh.entity_data.external_node_tags))
    for row in eachindex(tags)
        retained[row] || continue
        source=get(positions,tags[row],nothing)
        source!==nothing && all(axis->isequal(mesh.coords[axis,row],input.mesh.coords[axis,source]),1:3) ||
            throw(ArgumentError("$caller: actual volume boundary loses its emitted source value"))
    end
    geometry=nothing
    if geometry_points!==nothing && !isempty(geometry_points)
        # Preserve the standalone geometry kernel's arithmetic and cell order.
        # That kernel is a function of the face grids and the model, so when
        # the model's own face grids equal the actual ones it would repeat
        # this mesh bit for bit: copy it instead of meshing the block twice.
        geometry=_model_transfinite_geometry_repeat(m,t,mesh,actual_faces,caller)
        geometry===nothing && (geometry=_mesh_model_volume(m,t;_mesh_input=nothing,
            _geometry_points=nothing,_boundary_regrade=false))
        nnodes(geometry)==nnodes(mesh) &&
            _model_transfinite_volume_cells(geometry)==_model_transfinite_volume_cells(mesh) ||
            throw(ArgumentError("$caller: geometry volume does not share actual emitter events"))
        # `geometry` is this production's own (a repeat or a fresh rerun).
        coordinates=geometry isa Mesh ? copy(geometry.coords) : geometry.coords
        for row in eachindex(tags)
            retained[row] || continue
            point=get(geometry_points,tags[row],nothing)
            point===nothing || (coordinates[:,row].=point)
        end
        if geometry isa Mesh
            geometry=Mesh(coordinates;tets=geometry.tets,tet_tag=geometry.tet_tag)
        else
            @inbounds for row in axes(coordinates,2),axis in 1:3
                isfinite(coordinates[axis,row]) || throw(ArgumentError(
                    "$caller: geometry volume has a non-finite coordinate"))
            end
        end
    end
    emission=_model_transfinite_volume_emission(mesh,layout,caller;
        reverse=get(m.meshing.reverse,(3,t),false))
    certified=!get(m.meshing.reverse,(3,t),false) &&
        get(m.meshing.smoothing,(3,t),0)==0 && !(t in m.meshing.quad_tri)
    return _ModelTransfiniteVolumeProduction(mesh,tags,retained,geometry,emission,
        UInt64(node_high_water),UInt64(0),UInt64[],UInt64(element_high_water),certified)
end

# The standalone geometry rerun differs from the actual block only through
# its face grids (the model's own, which may differ in the last bit from the
# actual lower products): its cells are the actual cells, so only the
# coordinate fill is repeated. Volume smoothing moves the interior after the
# fill, so a smoothed Region keeps the full rerun.
function _model_transfinite_geometry_repeat(m,t,mesh,actual_faces,caller)
    actual_faces===nothing && return nothing
    get(m.meshing.smoothing,(3,t),0)>0 && return nothing
    # The standalone run starts with this check; keep its failure.
    _model_require_point_mesh_geometry(m,caller)
    boundaries=_model_volume_boundary_surfaces(m,t,caller)
    length(boundaries)==6 || return nothing
    s,_,us,vs,ws=_transfinite_volume_frame(m,t,boundaries,caller)
    faces,_=_transfinite_volume_faces(m,t,boundaries,s,caller)
    # The fill reads the face grids' points only: when the model's grids are
    # the actual ones bit for bit, so is the fill.
    same=length(actual_faces)==6
    for slot in 1:6
        same || break
        same=isequal(faces[slot][1],actual_faces[slot][1])
    end
    coords=same ? copy(mesh.coords) :
        _transfinite_volume_coords(NTuple{3,Float64}[m.points[p] for p in s],
            (us[1],vs[1],ws[1]),Tuple(faces))
    size(coords)==size(mesh.coords) || return nothing
    mesh isa Mesh && return Mesh(coords;tets=copy(mesh.tets),tet_tag=copy(mesh.tet_tag))
    # One detached copy of the cells (the public constructor would copy the
    # deep copy again); the coordinates are this function's own.
    blocks=Elements.MixedElementBlock[]
    for block in mesh.blocks
        block isa ElementBlock || return MixedMesh(coords,deepcopy(mesh.blocks))
        push!(blocks,ElementBlock(Elements._TRUSTED_MIXED_STORAGE,block.msh,
            copy(block.nodes),copy(block.tags)))
    end
    return _model_transfinite_owned_mixed(coords,blocks)
end

# A MixedMesh over storage its caller owns and whose structure it certified
# (cells and coordinates of a mesh that was itself validated).
_model_transfinite_owned_mixed(coords::Matrix{Float64},blocks::Vector{Elements.MixedElementBlock})=
    MixedMesh(Elements._TRUSTED_MIXED_STORAGE,coords,blocks,Dict{Tuple{Int,Int},String}(),
        nothing,nothing,Elements.MixedPeriodicLink[],Elements.MshAncillarySection[],
        Elements.MshDataSection[],nothing)

_model_transfinite_volume_cells(mesh::Mesh)=[(4,mesh.tets)]
_model_transfinite_volume_cells(mesh::MixedMesh)=[(Int(block.msh),block.nodes) for block in mesh.blocks]

# The standalone kernels keep their original geometric row/cell storage.
# This receipt translates those exact events to Gmsh's public emission order.
struct _ModelTransfiniteVolumeLayout{I}
    index::I
    counts::NTuple{3,Int}
    prism::Bool
    compact::Bool
    grid::Union{Nothing,_ModelTransfiniteGridReceipt}
    # Gmsh's (i,j) tab axes are the kernel's (v,u) axes: the kernel grid is
    # the right-handed relabelling of a left-handed upstream corner frame.
    mirror::Bool
end

_ModelTransfiniteVolumeLayout(index,counts,prism,compact)=
    _ModelTransfiniteVolumeLayout(index,counts,prism,compact,nothing,false)
_ModelTransfiniteVolumeLayout(index,counts,prism,compact,grid)=
    _ModelTransfiniteVolumeLayout(index,counts,prism,compact,grid,false)

function _model_transfinite_volume_index(face_ids,counts,caller;prism=false,compact=false)
    nu,nv,nw=counts
    if compact
        nu==nv || throw(ArgumentError("$caller: compact prism grid extents differ"))
        lower=_model_transfinite_compact_ids(face_ids[5],nu,caller)
        upper=_model_transfinite_compact_ids(face_ids[6],nu,caller)
        lattice=(nu+1)*(nu+2)÷2;block=1+nu*(nv+1)
        return _ModelTransfiniteCompactIndex(nv+1,nw,lattice,block,
            lattice+(nw-1)*block,lower,upper)
    elseif prism
        return _ModelTransfinitePrismIndex(nv+1,1+nu*(nv+1))
    end
    return _ModelTransfiniteCubeIndex(nu+1,nv+1)
end

function _model_transfinite_volume_boundary(mesh,face_ids,counts,caller;
    prism=false,compact=false,input=nothing,face_tags=nothing,compact_triangles=nothing,
    mirror=false)
    tags,retained=_model_transfinite_volume_bindings(mesh,face_ids,counts,caller;prism,compact)
    index=_model_transfinite_volume_index(face_ids,counts,caller;prism,compact)
    grid=input===nothing ? nothing :
        _model_transfinite_grid_receipt(input,face_ids,face_tags,counts,caller;
                                       mesh,compact,compact_triangles)
    return tags,retained,_ModelTransfiniteVolumeLayout(index,counts,prism,compact,grid,mirror)
end

function _model_transfinite_tet_emission!(nodes,columns,source,mesh,vertices,reverse,caller)
    key=Tuple(sort!(collect(vertices)))
    column=get(source,key,0)
    column>0 || throw(ArgumentError("$caller: native TF tetrahedron loses its geometric parent"))
    push!(columns,column)
    a,b,c,d=vertices
    sign=orient3(ntuple(axis->mesh.coords[axis,a],3),ntuple(axis->mesh.coords[axis,b],3),
        ntuple(axis->mesh.coords[axis,c],3),ntuple(axis->mesh.coords[axis,d],3))
    sign!=0 || throw(ArgumentError("$caller: native TF tetrahedron has zero volume"))
    # MTetrahedron::reverse swaps the first two vertices. The geometric
    # kernel's positive-orientation permutation stays in its own carrier.
    cell=(sign>0) ⊻ reverse ? (b,a,c,d) : vertices
    nodes[:,length(columns)].=cell
    return nothing
end

function _model_transfinite_six_emissions!(nodes,columns,source,mesh,index,i,j,k,reverse,caller;
                                          mirror=false)
    # `(i,j,k)` is the upstream tab cell; a mirrored layout stores it at the
    # kernel's `(j,i,k)`.
    row(x,y,z)=mirror ? _model_transfinite_volume_row(index,y,x,z) :
        _model_transfinite_volume_row(index,x,y,z)
    a=row(i,j,k)
    b=row(i+1,j,k)
    c=row(i,j+1,k)
    d=row(i,j,k+1)
    e=row(i+1,j,k+1)
    f=row(i,j+1,k+1)
    g=row(i+1,j+1,k)
    h=row(i+1,j+1,k+1)
    for vertices in ((a,b,c,d),(b,c,d,e),(d,e,c,f),(b,c,e,g),(c,f,e,g),(e,f,h,g))
        _model_transfinite_tet_emission!(nodes,columns,source,mesh,vertices,reverse,caller)
    end
    return nothing
end

function _model_transfinite_volume_emission(mesh,layout,caller;reverse=false)
    index=layout.index;nu,nv,nw=layout.counts
    rows=Int32[];seen=falses(nnodes(mesh))
    # meshGRegionTransfinite.cpp emits fresh interiors in i,j,k order;
    # repeated collapsed/compact boundary slots name existing logical rows.
    mirror=layout.mirror
    gnu,gnv=mirror ? (nv,nu) : (nu,nv)
    for i in 0:gnu,j in 0:gnv,k in 0:nw
        row=mirror ? _model_transfinite_volume_row(index,j,i,k) :
            _model_transfinite_volume_row(index,i,j,k)
        0<row<=nnodes(mesh) || throw(ArgumentError("$caller: native TF event has no carrier row"))
        seen[row] && continue
        seen[row]=true;push!(rows,row)
    end
    if !all(seen)
        # TransfQuadTri divides cells around centroid births appended after
        # the base lattice rows; emit them after the lattice in carrier
        # (creation) order. A plain Mesh carrier is all-lattice, and an
        # uncovered row at or before the last lattice row is an actual
        # coverage defect, not a centroid.
        lattice_end=findlast(seen)
        (mesh isa MixedMesh && lattice_end!==nothing &&
            all(row->row>lattice_end,findall(!,seen))) ||
            throw(ArgumentError("$caller: native TF rows do not cover the geometric carrier"))
        for row in eachindex(seen)
            seen[row] || (seen[row]=true;push!(rows,row))
        end
    end
    # Recombined block connectivity already has a separate Higher receipt.
    # Forward node births here without claiming a new mixed-cell contract.
    mesh isa Mesh || return _ModelTransfiniteVolumeEmission(0,zeros(Int32,0,0),Int[],rows,layout.grid)
    nodes=Matrix{Int32}(undef,4,size(mesh.tets,2));columns=Int[]
    source=Dict{NTuple{4,Int32},Int}()
    for column in axes(mesh.tets,2)
        key=Tuple(sort!(collect(mesh.tets[:,column])))
        haskey(source,key) && throw(ArgumentError("$caller: TF geometric tetrahedron is repeated"))
        source[key]=column
    end
    if !layout.prism
        for i in 0:gnu-1,j in 0:gnv-1,k in 0:nw-1
            _model_transfinite_six_emissions!(nodes,columns,source,mesh,index,i,j,k,reverse,caller;
                mirror)
        end
    elseif !layout.compact
        for j in 0:nv-1,k in 0:nw-1
            a=_model_transfinite_volume_row(index,0,0,k)
            b=_model_transfinite_volume_row(index,1,j,k)
            c=_model_transfinite_volume_row(index,1,j+1,k)
            d=_model_transfinite_volume_row(index,0,0,k+1)
            e=_model_transfinite_volume_row(index,1,j,k+1)
            f=_model_transfinite_volume_row(index,1,j+1,k+1)
            for vertices in ((a,b,c,d),(b,c,d,e),(d,f,e,c))
                _model_transfinite_tet_emission!(nodes,columns,source,mesh,vertices,reverse,caller)
            end
        end
        for i in 1:nu-1,j in 0:nv-1,k in 0:nw-1
            _model_transfinite_six_emissions!(nodes,columns,source,mesh,index,i,j,k,reverse,caller)
        end
    else
        for i in 0:nu-1,k in 0:nw-1
            a=_model_transfinite_volume_row(index,i,i,k)
            b=_model_transfinite_volume_row(index,i+1,i,k)
            d=_model_transfinite_volume_row(index,i,i,k+1)
            e=_model_transfinite_volume_row(index,i+1,i,k+1)
            g=_model_transfinite_volume_row(index,i+1,i+1,k)
            h=_model_transfinite_volume_row(index,i+1,i+1,k+1)
            for vertices in ((a,b,g,d),(b,g,d,e),(d,e,g,h))
                _model_transfinite_tet_emission!(nodes,columns,source,mesh,vertices,reverse,caller)
            end
        end
        for i in 1:nu-1,j in 0:i-1,k in 0:nw-1
            a=_model_transfinite_volume_row(index,i,j,k)
            b=_model_transfinite_volume_row(index,i+1,j,k)
            c=_model_transfinite_volume_row(index,i,j+1,k)
            d=_model_transfinite_volume_row(index,i,j,k+1)
            e=_model_transfinite_volume_row(index,i+1,j,k+1)
            f=_model_transfinite_volume_row(index,i,j+1,k+1)
            g=_model_transfinite_volume_row(index,i+1,j+1,k)
            h=_model_transfinite_volume_row(index,i+1,j+1,k+1)
            for vertices in ((a,c,d,g),(c,f,d,g),(d,f,h,g),(a,b,g,d),(b,g,d,e),(d,e,g,h))
                _model_transfinite_tet_emission!(nodes,columns,source,mesh,vertices,reverse,caller)
            end
        end
    end
    length(columns)==size(mesh.tets,2) && allunique(columns) || throw(ArgumentError(
        "$caller: native TF tetrahedron events are not bijective with the carrier"))
    return _ModelTransfiniteVolumeEmission(3,nodes,columns,rows,layout.grid)
end
