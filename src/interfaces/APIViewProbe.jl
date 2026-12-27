# View queries retain the complete value and geometry bases. The shared
# safeguarded scheme inverse supplies intrinsic coordinates and certifies the
# actual physical map; derivatives are pulled back with the geometry Jacobian.
# A spatial index of the elements limits this to the few near the point.
using LinearAlgebra: svd, SingularException

const _VIEW_PROBE_MSH=(point=15,line=1,triangle=2,quadrangle=3,
    tetrahedron=4,hexahedron=5,prism=6,pyramid=7)

_view_probe_exponents(matrix)=NTuple{3,Float64}[
    ntuple(axis->axis<=size(matrix,2) ? Float64(matrix[row,axis]) : 0.0,3)
    for row in axes(matrix,1)]

function _view_probe_record(kind,coordinates,values,basis,token,caller;identity=nothing)
    kind===:point && return (;kind,dim=0,coords=coordinates,values,cell=nothing,
        partition=true,canonical=true,token,identity)
    basis.simplex && return (;kind,dim=_PLUGIN_KIND_DIM[kind],coords=coordinates,values,
        cell=nothing,partition=true,canonical=true,token,identity)
    cell=SizeField._PVSchemeCell(SizeField._POSTVIEW_SCHEME_KIND[kind],
        isempty(basis.coefgeo),kind===:pyramid,basis.coefval,basis.expval,
        basis.coefgeo,basis.expgeo,coordinates,values;native_geometry=basis.geometry_partition,
        native_pyramid_geometry=get(basis,:native_pyramid_geometry,false),
        native_pyramid_values=get(basis,:native_pyramid_values,false))
    SizeField._pv_scheme_validate(cell,1,caller)
    return (;kind,dim=SizeField._pv_scheme_dim(cell.kind),coords=coordinates,
        values,cell,partition=basis.partition,canonical=basis.canonical,token,identity)
end

function _view_probe_basis(msh,constant,bases)
    return get!(bases,(msh,constant)) do
        native=_native_view_writer_basis(msh)
        family=Elements.msh_family(msh);pyramid=family===:pyr
        (simplex=msh_spec(msh).order==1 && family in (:lin,:tri,:tet),canonical=true,
         partition=true,geometry_partition=true,native_pyramid_geometry=pyramid,
         native_pyramid_values=pyramid,coefval=constant ? ones(1,1) : native.coefficients,
         expval=constant ? [(0.0,0.0,0.0)] : _view_probe_exponents(native.exponents),
         coefgeo=native.coefficients,expgeo=_view_probe_exponents(native.exponents))
    end
end

# ---- Spatial index -----------------------------------------------------------

# One block of list data: `count` records of `width` numbers from element
# `first+1` on.
struct _ViewProbeBlock
    kind::Symbol
    ngeo::Int
    nval::Int
    ncomp::Int
    steps::Int
    first::Int
    width::Int
    data::Vector{Float64}
    curved::Bool
    basis::Any
end

# The elements of a view with a bounding volume hierarchy. Making the records
# of every element at each probe is linear in the size of the view, so the
# index is built once per geometry and a probe makes records only for the few
# elements whose box holds the point. It refers to the values, which may
# change; `source` tells whether the geometry is still the same. Mutable only
# to be the target of a `WeakRef`.
mutable struct _ViewProbeIndex
    source::Vector{Any}
    mesh::Union{Nothing,MixedMesh}      # writer mesh of a model view
    cells::Vector{Elements._MixedCellRef}   # and its cells
    blocks::Vector{_ViewProbeBlock}     # or the blocks of list data
    kinds::Vector{Symbol}
    boxes::Vector{NTuple{2,NTuple{3,Float64}}}
    order::Vector{Int}
    lower::Vector{NTuple{3,Float64}}
    upper::Vector{NTuple{3,Float64}}
    left::Vector{Int}
    right::Vector{Int}
    first::Vector{Int}
    count::Vector{Int}
    bases::Dict{Any,Any}
end

# What the probes of one view keep: the index probed last, the counters when
# its source was compared, and the rows of its steps by tag. Plugins keep the
# mesh they used last.
mutable struct _ViewProbeCache
    index::Union{Nothing,_ViewProbeIndex}
    accesses::NTuple{2,Int}
    tables::Dict{Int,NamedTuple}
    mesh::Union{Nothing,_PluginMeshContext}
end

function _view_probe_cache(view)
    view.probe_cache isa _ViewProbeCache || (view.probe_cache=
        _ViewProbeCache(nothing,(-1,-1),Dict{Int,NamedTuple}(),nothing))
    return view.probe_cache::_ViewProbeCache
end

# Plugins edit the coordinates of list data in place; every run counts here.
const VIEW_LIST_REVISION=Ref(0)

function _view_probe_list_source(view)
    source=Any[VIEW_LIST_REVISION[]]
    for type in view.list_types
        push!(source,type,view.list_counts[type],view.list_data[type])
    end
    for family in sort!(collect(keys(view.interp)));append!(source,(family,view.interp[family]...));end
    return source
end

# Checksum of the memory of an array of 4- or 8-byte numbers, in four lanes.
@inline _view_probe_mix(h::UInt64,word::UInt64)=(product=(h⊻word)*0x9fb21c651e98df25;
    product⊻(product>>>32))
function _view_probe_checksum(seed::UInt64,data::Array)
    a=seed;b=seed⊻0x9e3779b97f4a7c15;c=seed⊻0xc2b2ae3d27d4eb4f;d=seed⊻0x165667b19e3779f9
    words=sizeof(data)÷8;rest=UInt64(sizeof(data))
    GC.@preserve data begin
        p=Ptr{UInt64}(pointer(data));i=1
        while i+3<=words
            a=_view_probe_mix(a,unsafe_load(p,i));b=_view_probe_mix(b,unsafe_load(p,i+1))
            c=_view_probe_mix(c,unsafe_load(p,i+2));d=_view_probe_mix(d,unsafe_load(p,i+3))
            i+=4
        end
        while i<=words;rest=_view_probe_mix(rest,unsafe_load(p,i));i+=1;end
        sizeof(data)%8==0 || (rest=_view_probe_mix(rest,
            UInt64(unsafe_load(Ptr{UInt32}(pointer(data)),2words+1))))
    end
    return _view_probe_mix(_view_probe_mix(_view_probe_mix(_view_probe_mix(rest,a),b),c),d)
end

# What the writer mesh of a model is made of. Meshes are replaced, not edited;
# the records of discrete entities and the nodes of a quadratic overlay can
# also change in place.
function _view_probe_model_source(slot)
    source=Any[slot.model,slot.mesh,slot.class]
    overlay=slot.mesh isa Mesh ? _high_order_overlay(slot.mesh) : nothing
    checksum=UInt64(0)
    overlay===nothing || (checksum=_view_probe_checksum(checksum,overlay.coords))
    push!(source,overlay)
    for ((dim,tag),record) in Model._discrete_mesh_records_model(slot.model)
        push!(source,(dim,tag))
        for data in (record.node_tags,record.node_coords,record.element_types,record.element_tags,
                record.element_nodes.start,record.element_nodes.width,record.element_nodes.data)
            checksum=_view_probe_checksum(checksum,data)
        end
    end
    push!(source,checksum)
    return source
end

_view_probe_same_source(a,b)=length(a)==length(b) && all(i->a[i]===b[i],eachindex(a))

@inline function _view_probe_block(index,element)
    blocks=index.blocks;block=length(blocks)
    while blocks[block].first>=element;block-=1;end
    return blocks[block],(element-blocks[block].first-1)*blocks[block].width
end

# Gmsh type of an element of a model view.
_view_probe_msh(index,element)=index.mesh.blocks[index.cells[element].block].msh

# Whether an element is a first-order line, triangle or tetrahedron.
function _view_probe_is_simplex(index,element)
    index.kinds[element]===:point && return false
    index.mesh===nothing && return _view_probe_block(index,element)[1].basis.simplex
    return _view_probe_msh(index,element) in (_VIEW_PROBE_MSH.line,_VIEW_PROBE_MSH.triangle,
        _VIEW_PROBE_MSH.tetrahedron)
end

_view_probe_node_count(index,element)=index.mesh===nothing ?
    _view_probe_block(index,element)[1].ngeo :
    size(index.mesh.blocks[index.cells[element].block].nodes,1)

function _view_probe_node(index,element,node)
    if index.mesh===nothing
        block,offset=_view_probe_block(index,element);n=block.ngeo
        return (block.data[offset+node],block.data[offset+n+node],block.data[offset+2n+node])
    end
    ref=index.cells[element];coords=index.mesh.coords
    position=Int(index.mesh.blocks[ref.block].nodes[node,ref.cell])
    return (coords[1,position],coords[2,position],coords[3,position])
end

function _view_probe_coords(index,element)
    if index.mesh===nothing
        block,offset=_view_probe_block(index,element);n=block.ngeo
        return Float64[block.data[offset+(axis-1)*n+node] for axis in 1:3,node in 1:n]
    end
    ref=index.cells[element]
    return _view_probe_cell_coords(index.mesh.coords,index.mesh.blocks[ref.block].nodes,ref.cell)
end
_view_probe_cell_coords(coords,nodes,cell)=
    Float64[coords[axis,nodes[node,cell]] for axis in 1:3,node in axes(nodes,1)]

# The box of the nodes, and of the image of the reference cell with its
# tolerance when the geometry is not first order.
function _view_probe_box(index,element)
    lower=(Inf,Inf,Inf);upper=(-Inf,-Inf,-Inf)
    for node in 1:_view_probe_node_count(index,element)
        point=_view_probe_node(index,element,node)
        lower=min.(lower,point);upper=max.(upper,point)
    end
    kind=index.kinds[element]
    kind===:point && return lower,upper
    list=index.mesh===nothing
    if list ? _view_probe_block(index,element)[1].curved : msh_spec(_view_probe_msh(index,element)).order>1
        basis=list ? _view_probe_block(index,element)[1].basis :
            _view_probe_basis(_view_probe_msh(index,element),false,index.bases)
        cell=_view_probe_record(kind,_view_probe_coords(index,element),
            zeros(1,size(basis.coefval,1)),basis,element,"view probe index").cell
        bounds=SizeField._pv_scheme_certificate_bounds(cell,MeshPointLocation.STRICT_REFERENCE_TOLERANCE)
        lower=min.(lower,bounds[1]);upper=max.(upper,bounds[2])
    end
    pad=0.01*hypot((upper.-lower)...)
    isfinite(pad) || (pad=floatmax(Float64))
    clamped(x)=clamp(x,-floatmax(Float64),floatmax(Float64))
    return clamped.(lower.-pad),clamped.(upper.+pad)
end

function _view_probe_build(source,mesh,cells,blocks,kinds)
    total=length(kinds);bases=Dict{Any,Any}()
    boxes=Vector{NTuple{2,NTuple{3,Float64}}}(undef,total);order=collect(1:total)
    lower=NTuple{3,Float64}[];upper=NTuple{3,Float64}[];left=Int[];right=Int[];first=Int[];count=Int[]
    index=_ViewProbeIndex(source,mesh,cells,blocks,kinds,boxes,order,lower,upper,left,right,first,count,bases)
    total==0 && return index
    for element in 1:total;boxes[element]=_view_probe_box(index,element);end
    center(box)=box[1]./2 .+box[2]./2
    MeshPointLocation._locator_build!(MeshPointLocation._LocatorBuilder(order,lower,upper,left,right,
        first,count,NTuple{3,Float64}[box[1] for box in boxes],NTuple{3,Float64}[box[2] for box in boxes],
        NTuple{3,Float64}[center(box) for box in boxes]),1,total)
    return index
end

function _view_probe_list_basis(kind,scheme,bases)
    kind===:point && return nothing
    scheme===nothing && return _view_probe_basis(_VIEW_PROBE_MSH[kind],false,bases)
    geometry=isempty(scheme.coefgeo) ? _view_probe_basis(_VIEW_PROBE_MSH[kind],false,bases) : nothing
    return (simplex=false,canonical=false,partition=false,
        geometry_partition=geometry!==nothing || scheme===Post._pos_order2_scheme(kind),
        native_pyramid_geometry=geometry!==nothing && kind===:pyramid,
        native_pyramid_values=false,coefval=scheme.coefval,expval=_view_probe_exponents(scheme.expval),
        coefgeo=geometry===nothing ? scheme.coefgeo : geometry.coefgeo,
        expgeo=geometry===nothing ? _view_probe_exponents(scheme.expgeo) : geometry.expgeo)
end

function _view_probe_list_index(view,source,caller)
    blocks=_ViewProbeBlock[];kinds=Symbol[];bases=Dict{Any,Any}()
    for type in view.list_types
        layout=Post._pos_list_record_layout(view.interp,type)
        layout===nothing && throw(ArgumentError("$caller: unsupported list data type $type"))
        count=view.list_counts[type];data=view.list_data[type]
        count==0 && (isempty(data) || throw(ArgumentError(
            "$caller: zero list element count has data"));continue)
        length(data)%count==0 || throw(ArgumentError("$caller: list data do not align with numEle"))
        width=length(data)÷count;values=width-3layout.ngeo;row=layout.nval*layout.ncomp
        values>0 && values%row==0 || throw(ArgumentError(
            "$caller: list data do not contain complete time-step values"))
        push!(blocks,_ViewProbeBlock(layout.kind,layout.ngeo,layout.nval,layout.ncomp,values÷row,
            length(kinds),width,data,layout.scheme!==nothing && !isempty(layout.scheme.coefgeo),
            _view_probe_list_basis(layout.kind,layout.scheme,bases)))
        append!(kinds,fill(layout.kind,count))
    end
    return _view_probe_build(source,nothing,Elements._MixedCellRef[],blocks,kinds)
end

function _view_probe_model_index(view,slot,source,caller)
    mesh=_plugin_view_mesh_context(view,slot,caller).mesh
    shapes=map(mesh.blocks) do block
        family=Elements.msh_family(block.msh);shape=get(_PLUGIN_FAMILY_KIND,family,nothing)
        shape===nothing && throw(ArgumentError(
            "$caller: element family $family has no supported reference map"))
        shape
    end
    cells=_native_view_cell_order(mesh)
    return _view_probe_build(source,mesh,cells,_ViewProbeBlock[],Symbol[shapes[cell.block] for cell in cells])
end

# Views of one mesh share the index of the mesh probed last, which lives as
# long as one of them.
const LAST_VIEW_PROBE_INDEX=Ref(WeakRef(nothing))

# The index of a list view, or of the mesh that carries `step` of a model
# view; `nothing` for a step without a mesh.
function _view_probe_index(view,step,caller)
    cache=_view_probe_cache(view);accesses=(MODEL_ACCESSES[],VIEW_LIST_REVISION[])
    current(index,source)=index!==nothing && _view_probe_same_source(index.source,source)
    if view.model_kind===nothing
        source=_view_probe_list_source(view)
        current(cache.index,source) || (cache.index=_view_probe_list_index(view,source,caller))
        return cache.index
    end
    range=_native_view_step_range(view.model_step_ranges,step)
    range===nothing && return nothing
    context=get(view.model_contexts,(step,view.model_kind),nothing)
    slot=context===nothing ? range.model_slot : context.model_slot
    # The checksum of a large mesh costs more than a probe: it is formed again
    # only after other calls.
    cache.index!==nothing && cache.accesses==accesses &&
        _view_probe_same_source(@view(cache.index.source[1:3]),(slot.model,slot.mesh,slot.class)) &&
        return cache.index
    source=_view_probe_model_source(slot)
    if !current(cache.index,source)
        shared=LAST_VIEW_PROBE_INDEX[].value
        current(shared,source) || (shared=_view_probe_model_index(view,slot,source,caller);
            LAST_VIEW_PROBE_INDEX[]=WeakRef(shared))
        cache.index=shared
    end
    cache.accesses=accesses
    return cache.index
end

# Elements whose box holds `point`, in the search order of upstream's octrees
# (tetrahedra, hexahedra, prisms, pyramids, triangles, ...; the last element of
# a kind first) or in the order of the view.
function _view_probe_candidates(index,point;search_order=true)
    found=Int[];stack=isempty(index.order) ? Int[] : [1]
    inside(lower,upper)=all(axis->lower[axis]<=point[axis]<=upper[axis],1:3)
    while !isempty(stack)
        tree=pop!(stack)
        inside(index.lower[tree],index.upper[tree]) || continue
        if index.count[tree]>0
            for position in index.first[tree]:index.first[tree]+index.count[tree]-1
                element=index.order[position]
                inside(index.boxes[element]...) && push!(found,element)
            end
        else
            push!(stack,index.left[tree],index.right[tree])
        end
    end
    return search_order ? sort!(found;by=element->(-_PLUGIN_SEARCH_RANK[index.kinds[element]],-element)) :
        sort!(found)
end

# Nearest node of the view and its distance; the first one in search order
# among equally near nodes.
function _view_probe_nearest(index,point)
    isempty(index.order) && return nothing,Inf
    outside(box)=hypot(ntuple(axis->max(box[1][axis]-point[axis],0.0,point[axis]-box[2][axis]),3)...)
    rank(element)=(-_PLUGIN_SEARCH_RANK[index.kinds[element]],-element)
    distance=Inf;nearest=(0.0,0.0,0.0);winner=0
    stack=[(outside((index.lower[1],index.upper[1])),1)]
    while !isempty(stack)
        bound,tree=pop!(stack)
        bound<=distance || continue
        if index.count[tree]>0
            for position in index.first[tree]:index.first[tree]+index.count[tree]-1
                element=index.order[position]
                outside(index.boxes[element])<=distance || continue
                for node in 1:_view_probe_node_count(index,element)
                    candidate=_view_probe_node(index,element,node)
                    trial=hypot((point.-candidate)...)
                    if winner==0 || trial<distance ||
                            (trial==distance && element!=winner && rank(element)<rank(winner))
                        distance=trial;nearest=candidate;winner=element
                    end
                end
            end
        else
            children=map((index.left[tree],index.right[tree])) do child
                (outside((index.lower[child],index.upper[child])),child)
            end
            append!(stack,children[1][1]<=children[2][1] ? reverse(children) : children)
        end
    end
    isinf(distance) && (nearest=_view_probe_far_nearest(index,point,rank))
    return nearest,distance
end

# Distances beyond the Float64 range are compared exactly.
function _view_probe_far_nearest(index,point,rank)
    R=Rational{BigInt};best=nothing;nearest=(0.0,0.0,0.0)
    for element in sort(eachindex(index.kinds);by=rank),node in 1:_view_probe_node_count(index,element)
        candidate=_view_probe_node(index,element,node)
        trial=sum(axis->(R(point[axis])-R(candidate[axis]))^2,1:3)
        best===nothing || trial<best || continue
        best=trial;nearest=candidate
    end
    return nearest
end

# ---- Records -----------------------------------------------------------------

function _view_probe_list_record(index,element,step,caller)
    block,offset=_view_probe_block(index,element)
    step<block.steps || return nothing
    row=block.nval*block.ncomp;start=offset+3block.ngeo+step*row
    return _view_probe_record(block.kind,_view_probe_coords(index,element),
        reshape(block.data[start+1:start+row],block.ncomp,block.nval),block.basis,element,caller)
end

# Rows of one populated step by node or element tag. The table refers to the
# values of the view and is kept with it.
function _view_probe_table(view,step)
    key=(step,view.model_kind)
    haskey(view.model_contexts,key) || return nothing
    tags,values,components=view.model_data[key];counts=view.model_contexts[key].counts
    tables=_view_probe_cache(view).tables
    table=get(tables,step,nothing)
    if table===nothing || table.tags!==tags || table.values!==values || table.counts!==counts
        section=_native_view_writer_section(view,key;scheme=false)
        Elements._msh_uid_validate(section)
        offsets=Vector{Int}(undef,length(tags));offset=0
        for row in eachindex(tags);offsets[row]=offset;offset+=Int(counts[row]);end
        table=tables[step]=(;tags,values,counts,components=Int(components),offsets,
            rows=Dict{UInt64,Int}(tag=>row for (row,tag) in enumerate(tags)))
    end
    return table
end

function _view_probe_row(table,tag)
    row=get(table.rows,tag,0)
    row==0 && return nothing
    return @view table.values[table.offsets[row]+1:table.offsets[row]+Int(table.counts[row])]
end

function _view_probe_model_record(index,view,element,step,components,caller;
        geometry_only=false,include_missing=false)
    kind=view.model_kind;ref=index.cells[element];shape=index.kinds[element]
    block=index.mesh.blocks[ref.block];data=index.mesh.entity_data
    uid=data.external_element_tags[ref.block][ref.cell]
    node_uids=data.external_node_tags[@view block.nodes[:,ref.cell]]
    table=_view_probe_table(view,step)
    nc=components===nothing ? (table===nothing ? _native_view_step_range(
        view.model_step_ranges,step).components : table.components) : components
    nc>0 || throw(ArgumentError("$caller: invalid model-view component count"))
    constant=kind=="ElementData"
    count=constant ? 1 : length(node_uids)
    values=zeros(nc,count)
    present=table===nothing || kind=="NodeData"
    if table!==nothing
        width=min(nc,table.components)
        if kind=="NodeData"
            for node in eachindex(node_uids)
                row=_view_probe_row(table,node_uids[node])
                row===nothing && continue
                values[1:width,node].=@view row[1:width];present=true
            end
        else
            row=_view_probe_row(table,uid)
            if row!==nothing
                length(row)%table.components==0 || throw(ArgumentError(
                    "$caller: incomplete ElementNodeData component row"))
                rows=constant ? 1 : min(count,length(row)÷table.components)
                for node in 1:rows
                    values[1:width,node].=@view row[(table.components*(node-1)+1):(table.components*(node-1)+width)]
                end
                present=true
            end
        end
    end
    present || geometry_only || include_missing || return nothing
    basis=shape===:point ? nothing : _view_probe_basis(block.msh,constant,index.bases)
    return _view_probe_record(shape,_view_probe_coords(index,element),values,basis,element,caller;
        identity=(element=uid,nodes=node_uids))
end

# All-step model queries retain the first frame's material nodes and basis.
# Missing rows in a populated later frame retain the preceding material row;
# an allocated empty time step emits zeros without erasing that row history.
function _view_probe_material_values!(values,record,view,step)
    table=_view_probe_table(view,step)
    table===nothing && return false
    width=min(size(values,1),table.components)
    if view.model_kind=="NodeData"
        for (node,uid) in enumerate(record.identity.nodes)
            row=_view_probe_row(table,uid)
            row===nothing || (values[1:width,node].=@view row[1:width])
        end
    else
        row=_view_probe_row(table,record.identity.element)
        if row!==nothing
            count=min(size(values,2),length(row)÷table.components)
            for node in 1:count
                values[1:width,node].=@view row[table.components*(node-1)+1:table.components*(node-1)+width]
            end
        end
    end
    return true
end

function _view_probe_material_record(record,values)
    cell=record.cell
    if cell!==nothing
        cell=SizeField._pv_scheme_with_values(cell,values)
    end
    return merge(record,(;values,cell))
end

function _view_probe_component_count(view,caller)
    if view.model_kind!==nothing
        context=get(view.model_data,(0,view.model_kind),nothing)
        return context===nothing ? (isempty(view.model_step_ranges) ? 0 :
            first(view.model_step_ranges).components) : context[3]
    end
    components=Int[]
    for type in view.list_types
        get(view.list_counts,type,0)>0 || continue
        layout=Post._pos_list_record_layout(view.interp,type)
        layout===nothing && throw(ArgumentError("$caller: unsupported list record $type"))
        push!(components,layout.ncomp)
    end
    return 1 in components ? 1 : 3 in components ? 3 : 9 in components ? 9 : 0
end

# ---- First-order simplices -----------------------------------------------------

# Lines, triangles and tetrahedra are most of what is probed. Their shape
# functions are ratios of polynomials in the coordinates: numerators and
# denominator are formed in double-double arithmetic, and in integers when
# they cancel or the data span too many orders of magnitude.

# The unevaluated sum of two Float64, with relative errors of a few 2^-104 of
# the operands.
struct _ProbeDouble
    hi::Float64
    lo::Float64
end
@inline function _probe_two_sum(a::Float64,b::Float64)
    sum=a+b;part=sum-a
    return sum,(a-(sum-part))+(b-part)
end
@inline function _probe_double(hi,lo)
    sum=hi+lo
    return _ProbeDouble(sum,lo-(sum-hi))
end
@inline function Base.:+(a::_ProbeDouble,b::_ProbeDouble)
    hi,error=_probe_two_sum(a.hi,b.hi);lo,rest=_probe_two_sum(a.lo,b.lo)
    first=_probe_double(hi,error+lo)
    return _probe_double(first.hi,first.lo+rest)
end
@inline Base.:-(a::_ProbeDouble)=_ProbeDouble(-a.hi,-a.lo)
@inline Base.:-(a::_ProbeDouble,b::_ProbeDouble)=a+(-b)
@inline function Base.:*(a::_ProbeDouble,b::_ProbeDouble)
    product=a.hi*b.hi
    return _probe_double(product,fma(a.hi,b.hi,-product)+(a.hi*b.lo+a.lo*b.hi))
end
Base.zero(::Type{_ProbeDouble})=_ProbeDouble(0.0,0.0)
_probe_float(x::_ProbeDouble)=x.hi
_probe_float(x::BigInt)=Float64(x)

# `part >= bound*denominator` for a positive denominator.
@inline _probe_at_least(part::_ProbeDouble,denominator,bound)=
    (part-denominator*_ProbeDouble(bound,0.0)).hi>=0
function _probe_at_least(part::BigInt,denominator,bound)
    ratio=Rational{BigInt}(bound)
    return part*ratio.den>=ratio.num*denominator
end

@inline _probe_cross(a,b)=(a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],a[1]*b[2]-a[2]*b[1])
@inline _probe_dot(a,b)=a[1]*b[1]+a[2]*b[2]+a[3]*b[3]

# A point in a first-order simplex. The value of the shape function of node
# `k+1` is `parts[k]/denominator`, its gradient `duals[k]/denominator` in units
# of `2^-shift`; that of the first node follows from their sum.
struct _ViewProbeSimplex{T}
    parts::NTuple{3,T}
    denominator::T
    duals::NTuple{3,NTuple{3,T}}
    shift::Int
    coords::Matrix{Float64}
    point::NTuple{3,Float64}
end

# `edges` run from the first node to the others, `offset` to the point. The
# point belongs to the simplex under the tolerance of the general inverse: a
# line or triangle is completed by the normals of its reference map, whose
# length follows from its largest edge component `span`.
_probe_within(part,denominator,slack)=_probe_at_least(part,denominator,-slack)
_probe_near(part,denominator,tolerance)=_probe_within(part,denominator,tolerance) &&
    _probe_within(-part,denominator,tolerance)
function _probe_simplex((a,)::NTuple{1,NTuple{3,T}},offset::NTuple{3,T},span::T,tolerance) where {T}
    none=zero(T);void=(none,none,none)
    denominator=_probe_dot(a,a);magnitude=map(component->abs(_probe_float(component)),a)
    side=magnitude[3]<=max(magnitude[1],magnitude[2]) ? (a[2],-a[1],none) : (none,a[3],-a[2])
    normal=_probe_cross(a,side);part=_probe_dot(offset,a);twice(x)=x+x
    _probe_float(denominator)>0 && _probe_within(part,denominator,tolerance/2) &&
        _probe_within(denominator-part,denominator,tolerance/2) &&
        _probe_near(twice(_probe_dot(offset,side)),_probe_dot(side,side),tolerance) &&
        _probe_near(twice(twice(span*_probe_dot(offset,normal))),_probe_dot(normal,normal),tolerance) ||
        return nothing
    return (part,none,none),denominator,(a,void,void)
end
function _probe_simplex((a,b)::NTuple{2,NTuple{3,T}},offset::NTuple{3,T},span::T,tolerance) where {T}
    none=zero(T);normal=_probe_cross(a,b);denominator=_probe_dot(normal,normal)
    duals=(_probe_cross(b,normal),_probe_cross(normal,a))
    parts=map(dual->_probe_dot(offset,dual),duals)
    _probe_float(denominator)>0 && all(part->_probe_within(part,denominator,tolerance),parts) &&
        _probe_within(denominator-parts[1]-parts[2],denominator,tolerance) &&
        _probe_near(span*_probe_dot(offset,normal),denominator,tolerance) || return nothing
    return (parts...,none),denominator,(duals...,(none,none,none))
end
function _probe_simplex((a,b,c)::NTuple{3,NTuple{3,T}},offset::NTuple{3,T},span::T,tolerance) where {T}
    normals=(_probe_cross(b,c),_probe_cross(c,a),_probe_cross(a,b));signed=_probe_dot(a,normals[1])
    # an inverted cell counts by its mirror image
    inverted=_probe_float(signed)<0;denominator=inverted ? -signed : signed
    duals=inverted ? map(normal->map(-,normal),normals) : normals
    parts=map(dual->_probe_dot(offset,dual),duals)
    _probe_float(denominator)>0 && all(part->_probe_within(part,denominator,tolerance),parts) &&
        _probe_within(denominator-parts[1]-parts[2]-parts[3],denominator,tolerance) || return nothing
    return parts,denominator,duals
end

# Offsets of the other nodes and of the point from the first node in units of
# a power of two near the largest; `nothing` when they span too many orders of
# magnitude for double-double products.
function _probe_double_offsets(coords,point)
    nodes=size(coords,2);largest=0.0;smallest=Inf;span=0.0
    offset(value,axis)=(high=value-coords[axis,1];part=high-value;
        (high,(value-(high-part))+(-coords[axis,1]-part)))
    for node in 2:nodes+1,axis in 1:3
        high=abs(offset(node<=nodes ? coords[axis,node] : point[axis],axis)[1])
        largest=max(largest,high);iszero(high) || (smallest=min(smallest,high))
        node<=nodes && (span=max(span,high))
    end
    0x1p-800<largest<0x1p800 && largest<=0x1p200*smallest || return nothing
    shift=exponent(largest);unit=ldexp(1.0,-shift)
    vector(values)=ntuple(axis->(pair=offset(values(axis),axis);
        _ProbeDouble(pair[1]*unit,pair[2]*unit)),3)
    return ntuple(k->k<nodes ? vector(axis->coords[axis,k+1]) : vector(axis->0.0),3),
        vector(axis->point[axis]),_ProbeDouble(span*unit,0.0),shift
end

# The integers `x*2^shift` of finite numbers.
_probe_integer(x,shift)=((mantissa,power,sign)=Base.decompose(x);
    sign*(BigInt(mantissa)<<(power+shift)))
_probe_integer_shift(values)=maximum(x->iszero(x) ? 0 : -Base.decompose(x)[2],values;init=0)

function _probe_integer_offsets(coords,point)
    shift=max(_probe_integer_shift(coords),_probe_integer_shift(point))
    vector(values)=ntuple(axis->_probe_integer(values(axis),shift)-_probe_integer(coords[axis,1],shift),3)
    edges=ntuple(k->k<size(coords,2) ? vector(axis->coords[axis,k+1]) :
        (BigInt(0),BigInt(0),BigInt(0)),3)
    return edges,vector(axis->point[axis]),maximum(edge->maximum(abs,edge),edges),-shift
end

function _view_probe_simplex(coords,point)
    offsets=_probe_double_offsets(coords,point);tolerance=MeshPointLocation.STRICT_REFERENCE_TOLERANCE
    offsets===nothing && (offsets=_probe_integer_offsets(coords,point))
    return _view_probe_simplex(offsets...,coords,point,tolerance)
end

function _view_probe_simplex(edges::NTuple{3,NTuple{3,T}},offset,span,shift,coords,point,tolerance) where T
    nodes=size(coords,2)
    found=nodes==2 ? _probe_simplex((edges[1],),offset,span,tolerance) :
        nodes==3 ? _probe_simplex((edges[1],edges[2]),offset,span,tolerance) :
        _probe_simplex(edges,offset,span,tolerance)
    return found===nothing ? nothing : _ViewProbeSimplex{T}(found...,shift,coords,point)
end

# The interpolant of `values` (components by nodes), or its gradient, in a
# simplex. A sum that keeps less than 2^-36 of its terms is formed exactly.
function _view_probe_simplex_evaluate(simplex::_ViewProbeSimplex{T},values,gradient,caller) where T
    components,nodes=size(values);rows=gradient ? 3 : 1
    result=zeros(rows*components)
    for component in 1:components
        first=values[component,1];constant=true;largest=abs(first)
        for node in 2:nodes
            value=values[component,node]
            constant&=value==first;largest=max(largest,abs(value))
        end
        if constant
            gradient || (result[component]=first)
            continue
        end
        for row in 1:rows
            value=T===_ProbeDouble && 0x1p-800<largest<0x1p800 ?
                _probe_double_ratio(simplex,values,component,gradient ? row : 0,exponent(largest)) : nothing
            result[(component-1)*rows+row]=value===nothing ?
                _probe_exact_ratio(simplex,values,component,gradient ? row : 0) : value
        end
    end
    all(isfinite,result) || throw(ArgumentError("$caller: interpolated result is not finite"))
    return result
end

function _probe_double_ratio(simplex,values,component,axis,shift)
    unit=ldexp(1.0,-shift);first=values[component,1]
    sum=axis==0 ? simplex.denominator*_ProbeDouble(first*unit,0.0) : zero(_ProbeDouble)
    mass=abs(sum.hi)
    for node in 2:size(values,2)
        difference=_probe_two_sum(values[component,node],-first)
        term=(axis==0 ? simplex.parts[node-1] : simplex.duals[node-1][axis])*
            _ProbeDouble(difference[1]*unit,difference[2]*unit)
        sum+=term;mass+=abs(term.hi)
    end
    mass==0 && return 0.0
    abs(sum.hi)>=0x1p-36*mass || return nothing
    denominator=simplex.denominator;quotient=sum.hi/denominator.hi
    rest=sum-denominator*_ProbeDouble(quotient,0.0)
    return ldexp(quotient+rest.hi/denominator.hi,axis==0 ? shift : shift-simplex.shift)
end

function _probe_exact_ratio(simplex::_ViewProbeSimplex{T},values,component,axis) where T
    # The point is known to be inside; any tolerance above the strict one keeps it.
    exact=T===BigInt ? simplex : _view_probe_simplex(_probe_integer_offsets(simplex.coords,
        simplex.point)...,simplex.coords,simplex.point,1.0)
    row=@view values[component,:];shift=_probe_integer_shift(row);first=_probe_integer(row[1],shift)
    sum=axis==0 ? exact.denominator*first : BigInt(0)
    for node in 2:length(row)
        sum+=(axis==0 ? exact.parts[node-1] : exact.duals[node-1][axis])*
            (_probe_integer(row[node],shift)-first)
    end
    return _view_probe_recovery(256) do
        Float64(ldexp(BigFloat(sum)/BigFloat(exact.denominator),
            axis==0 ? -shift : -shift-exact.shift))
    end
end

# ---- Other elements --------------------------------------------------------------

# Bits of the recovery arithmetic. The larger precision keeps sums of terms
# from anywhere in the Float64 range exact; for ordinary data, whose nonzero
# magnitudes lie within `2^80` of each other, the smaller one leaves more than
# a hundred good bits after any cancellation of Float64 data.
const _VIEW_PROBE_RECOVERY_PRECISION=16384
const _VIEW_PROBE_ORDINARY_PRECISION=256

mutable struct _ViewProbeLocation
    reference::NTuple{3,Float64}
    point::NTuple{3,Float64}
    precise::Union{Nothing,NTuple{3,BigFloat}}
end

_view_probe_cell_base(cell)=SizeField._pv_scheme_base(cell)

# A bounded mantissa keeps extreme integer powers from constructing enormous
# rational denominators. The do-blocks use Julia's task-local precision and
# rounding scopes; they do not change the caller's arithmetic environment.
function _view_probe_recovery(f,bits=_VIEW_PROBE_RECOVERY_PRECISION)
    return setprecision(BigFloat,bits) do
        setrounding(BigFloat,RoundNearest) do
            f()
        end
    end
end

# The precision for a record with a canonical geometry basis.
function _view_probe_precision(record,point)
    record.canonical || return _VIEW_PROBE_RECOVERY_PRECISION
    coords=record.coords;smallest=Inf;largest=0.0
    for axis in 1:3,node in axes(coords,2)
        offset=abs((node==1 ? point[axis] : coords[axis,node])-coords[axis,1])
        iszero(offset) || (smallest=min(smallest,offset))
        largest=max(largest,offset)
    end
    return largest<=0x1p80*smallest ? _VIEW_PROBE_ORDINARY_PRECISION : _VIEW_PROBE_RECOVERY_PRECISION
end

# Newton's method with step halving in the current BigFloat precision.
function _view_probe_newton(cell,dim,point,seed,tolerance)
    scale=SizeField._pv_scheme_scale(cell);base=map(BigFloat,_view_probe_cell_base(cell))
    query=ntuple(axis->(BigFloat(point[axis])-base[axis])/scale,3)
    coordinates=map(BigFloat,seed);accuracy=64eps(BigFloat)
    remainder(at)=query.-SizeField._pv_scheme_map(cell,at...,base,scale)
    residual=remainder(coordinates)
    for _ in 1:64
        derivatives=SizeField._pv_scheme_jacobian(cell,coordinates...,base,scale)
        jacobian=BigFloat[derivatives[column][axis] for axis in 1:3,column in 1:dim]
        all(isfinite,residual) && all(isfinite,jacobian) || return nothing
        step=try
            (transpose(jacobian)*jacobian)\(transpose(jacobian)*collect(residual))
        catch error
            error isa SingularException || rethrow()
            return nothing
        end
        all(isfinite,step) || return nothing
        all(axis->abs(step[axis])<=accuracy*max(1,abs(coordinates[axis])),1:dim) &&
            return SizeField._pv_scheme_precise_certificate(cell,coordinates,query,base,scale,
                tolerance,step;relative_accuracy=accuracy,absolute_accuracy=accuracy)
        advanced=false
        for halving in 0:23
            trial=ntuple(axis->axis<=dim ? coordinates[axis]+step[axis]/2^halving : coordinates[axis],3)
            left=remainder(trial)
            all(isfinite,left) && sum(abs2,left)<=sum(abs2,residual) || continue
            coordinates=trial;residual=left;advanced=true
            break
        end
        advanced || return nothing
    end
    return nothing
end

# Reference coordinates to `bits`, kept with the location. A point within the
# tolerance of a curved surface but not on it converges only linearly and may
# not reach them.
function _view_probe_precise_coordinates!(location,geometry,bits)
    location.precise!==nothing && precision(location.precise[1])>=bits && return location.precise
    tolerance=MeshPointLocation.STRICT_REFERENCE_TOLERANCE
    certified=bits==_VIEW_PROBE_RECOVERY_PRECISION ?
        SizeField._pv_scheme_precise_inverse(geometry.cell,location.point,location.reference,
            tolerance;full_precision=true) :
        _view_probe_recovery(()->_view_probe_newton(geometry.cell,geometry.dim,location.point,
            location.reference,tolerance),bits)
    certified===nothing || (location.precise=certified)
    return certified
end

function _view_probe_coordinates(record,point)
    record.kind===:point && return point==Tuple(record.coords[:,1]) ? (0.0,0.0,0.0) : nothing
    record.cell===nothing && return _view_probe_simplex(record.coords,point)
    cell=record.cell;scale=SizeField._pv_scheme_scale(cell)
    scale>0 || return nothing
    base=_view_probe_cell_base(cell)
    query=SizeField._postview_scaled_query(point,base,scale)
    all(isfinite,query) || return nothing
    # The derivative of a pyramid's map is not defined at the apex, its fifth
    # node, where the inverse may not settle.
    record.kind===:pyramid && (cell.native_pyramid_geometry ? point==Tuple(record.coords[:,5]) :
        SizeField._pv_scheme_map(cell,0.0,0.0,1.0,base,scale)==query) &&
        return _ViewProbeLocation((0.0,0.0,1.0),point,
            _view_probe_recovery(()->map(BigFloat,(0.0,0.0,1.0))))
    coordinates=SizeField._pv_scheme_inverse(cell,query,base,scale)
    if coordinates===nothing
        location=_ViewProbeLocation((0.,0.,0.),point,nothing)
        _view_probe_precise_coordinates!(location,record,_view_probe_precision(record,point))===nothing &&
            return nothing
        return location
    end
    location=_ViewProbeLocation(coordinates,point,nothing)
    # Rounded reconstruction can equal the original point while hiding an
    # error amplified by a thin map. Share the field's exact-tail residual and
    # intrinsic accuracy budget before filtering the rounded reference point.
    if SizeField._pv_query_roundtrip_differs(point,query,base,scale)
        derivatives=SizeField._pv_scheme_jacobian(cell,coordinates...,base,scale)
        if SizeField._pv_normalization_needs_precision(coordinates,point,query,
                base,scale,derivatives,record.dim)
            _view_probe_precise_coordinates!(location,record,_view_probe_precision(record,point))===nothing &&
                return nothing
            return location
        end
    end
    SizeField._pv_scheme_inside(cell.kind,coordinates...,
        MeshPointLocation.STRICT_REFERENCE_TOLERANCE) || return nothing
    return location
end

function _view_probe_raw_monomials(exponents,coordinates,pyramid,gradient,
                                  native_pyramid=false)
    a,b,c=map(BigFloat,exponents);u,v,w=coordinates
    if pyramid && native_pyramid && w==1
        return gradient ? (a==1 && b==0 ? one(w) : zero(w),
            a==0 && b==1 ? one(w) : zero(w),
            a==0 && b==0 ? c : zero(w)) :
            (a==0 && b==0 ? one(w) : zero(w),)
    end
    value=u^a*v^b*w^c
    ee=pyramid ? -min(a,b) : BigFloat(0)
    t=pyramid ? (native_pyramid ? 1-w : max(BigFloat(1e-14),1-w)) : BigFloat(1)
    power=t^ee
    gradient || return (value*power,)
    du=iszero(a) ? BigFloat(0) : a*u^(a-1)*v^b*w^c*power
    dv=iszero(b) ? BigFloat(0) : b*u^a*v^(b-1)*w^c*power
    dw=u^a*v^b*((iszero(c) ? BigFloat(0) : c*w^(c-1))*power+
        (iszero(ee) ? BigFloat(0) : -ee*w^c*t^(ee-1)))
    return du,dv,dw
end

@noinline function _view_probe_raw_evaluate(record,location,gradient,caller,geometry)
    magnitudes=Iterators.filter(!iszero,Iterators.map(abs,record.values))
    smallest,largest=extrema(magnitudes;init=(Inf,0.0))
    bits=record.canonical && largest<=0x1p80*smallest ?
        _view_probe_precision(geometry,location.point) : _VIEW_PROBE_RECOVERY_PRECISION
    # The coordinates that admitted the point serve when better ones cannot
    # be had.
    _view_probe_precise_coordinates!(location,geometry,bits)
    return _view_probe_recovery(bits) do
        coordinates=location.precise===nothing ? map(BigFloat,location.reference) :
            map(BigFloat,location.precise)
        cell=record.cell;nc=size(record.values,1)
        # Products and sums of the stored binary coefficients/data are formed
        # before powers. Duplicate monomials can cancel without evaluating an
        # otherwise overflowing or underflowing power first.
        groups=Dict{NTuple{3,Float64},Vector{BigFloat}}()
        order=NTuple{3,Float64}[]
        for term in eachindex(cell.expval)
            exponent=map(x->iszero(x) ? 0.0 : x,cell.expval[term])
            if !haskey(groups,exponent)
                groups[exponent]=zeros(BigFloat,nc);push!(order,exponent)
            end
            coefficient=groups[exponent]
            for component in 1:nc
                anchor=record.partition ? BigFloat(record.values[component,1]) : BigFloat(0)
                for node in axes(record.values,2)
                    coefficient[component]+=BigFloat(cell.coefval[node,term])*
                        (BigFloat(record.values[component,node])-anchor)
                end
            end
        end
        reference=zeros(BigFloat,gradient ? record.dim : 1,nc)
        if !gradient && record.partition
            reference[1,:].=BigFloat.(record.values[:,1])
        end
        for exponent in order
            coefficient=groups[exponent]
            all(iszero,coefficient) && continue
            monomials=_view_probe_raw_monomials(exponent,coordinates,cell.pyramid,gradient,
                cell.native_pyramid_values)
            for component in 1:nc,axis in axes(reference,1)
                iszero(coefficient[component]) && continue
                reference[axis,component]+=coefficient[component]*monomials[axis]
            end
        end
        result=if gradient
            gc=geometry.cell;scale=SizeField._pv_scheme_scale(gc)
            base=map(BigFloat,_view_probe_cell_base(gc))
            derivatives=SizeField._pv_scheme_jacobian(gc,coordinates...,base,scale)
            jacobian=BigFloat[derivatives[column][axis] for axis in 1:3,column in 1:geometry.dim]
            jacobian*((transpose(jacobian)*jacobian)\reference)/BigFloat(scale)
        else
            reference
        end
        values=vec(Float64.(result))
        all(isfinite,values) || throw(ArgumentError("$caller: interpolated result is not finite"))
        return values
    end
end

@inline function _view_probe_nonzero_monomial(exponents,coordinates,axis,pyramid)
    axis==0 && return all(i->coordinates[i]!=0 || exponents[i]==0,1:3)
    if axis<=2 || !pyramid
        exponents[axis]!=0 || return false
        return all(i->coordinates[i]!=0 || exponents[i]-(i==axis)==0,1:3)
    end
    # The two w-derivative terms can cancel. A conservative uncertainty flag
    # is enough; the recovery evaluates their actual signed sum.
    a,b,c=exponents;u,v,w=coordinates
    (u!=0 || a==0) && (v!=0 || b==0) || return false
    return (c!=0 && (w!=0 || c==1)) || (min(a,b)!=0 && (w!=0 || c==0))
end

@inline function _view_probe_product_lost(a,b,product)
    return !isfinite(product) || (0<abs(product)<floatmin(Float64)) ||
        (product==0 && a!=0 && b!=0)
end

# A finite remainder can lose useful digits well before its error enclosure
# crosses zero. Recover when the conservative arithmetic budget exceeds
# 1e-12 of the result. Division avoids overflowing gamma*mass or underflowing
# 1e-12*abs(value) while classifying large or tiny finite values.
@inline function _view_probe_roundoff_excess(value,mass,gamma)
    return !isfinite(value) || !isfinite(mass) ||
        (mass>0 && abs(value)/mass<=gamma/1e-12)
end

@inline function _view_probe_rescale(value,numerator,denominator)
    iszero(value) && return value
    a,ae=frexp(value);b,be=frexp(numerator);c,ce=frexp(denominator)
    return ldexp((a*b)/c,ae+be-ce)
end

function _view_probe_evaluate(record,coordinates,gradient,caller;geometry=record)
    nc=size(record.values,1)
    coordinates isa _ViewProbeSimplex && return _view_probe_simplex_evaluate(
        coordinates,record.values,gradient,caller)
    record.cell===nothing && return gradient ? zeros(3nc) : vec(copy(record.values[:,1]))
    if record.partition && all(component->all(==(record.values[component,1]),
            @view(record.values[component,:])),1:nc)
        return gradient ? zeros(3nc) : vec(copy(record.values[:,1]))
    end
    cell=record.cell;u,v,w=coordinates.reference
    weights=zeros(gradient ? record.dim : 1,size(record.values,2))
    masses=zeros(size(weights))
    recover=coordinates.precise!==nothing || any(record.values) do value
        magnitude=abs(value)
        magnitude>sqrt(floatmax(Float64)) || 0<magnitude<sqrt(floatmin(Float64))
    end
    operations=32.0+8.0*length(cell.expval)
    for exponent in cell.expval,degree in exponent
        operations+=16abs(degree)
    end
    mu=operations*eps(Float64)
    gamma=mu<0.5 ? mu/(1-mu) : Inf
    recover |= mu>1e-12
    for term in eachindex(cell.expval)
        monomials=gradient ? SizeField._pv_monomial_gradient(cell.expval[term],u,v,w,
            cell.pyramid,cell.native_pyramid_values) :
            (SizeField._pv_monomial(cell.expval[term],u,v,w,cell.pyramid,
                cell.native_pyramid_values),)
        for node in axes(record.values,2),axis in axes(weights,1)
            monomial=monomials[axis];coefficient=cell.coefval[node,term]
            recover |= !isfinite(monomial) || (0<abs(monomial)<floatmin(Float64)) ||
                (monomial==0 && _view_probe_nonzero_monomial(cell.expval[term],
                    coordinates.reference,gradient ? axis : 0,cell.pyramid))
            product=coefficient*monomial
            recover |= _view_probe_product_lost(coefficient,monomial,product)
            weights[axis,node]=muladd(coefficient,monomial,weights[axis,node])
            masses[axis,node]+=abs(product)
        end
    end
    reference=zeros(size(weights,1),nc)
    for component in 1:nc,axis in axes(weights,1)
        anchor=record.partition ? record.values[component,1] : 0.0
        value=record.partition && !gradient ? anchor : 0.0
        mass=abs(value)
        for node in axes(weights,2)
            delta=record.values[component,node]-anchor
            product=weights[axis,node]*delta
            recover |= !isfinite(delta) || _view_probe_product_lost(weights[axis,node],delta,product)
            value=muladd(weights[axis,node],delta,value)
            # Carry the basis-product mass through the data fold: a small
            # rounded weight can hide a large error amplified by its datum.
            mass+=masses[axis,node]*abs(delta)
        end
        recover |= _view_probe_roundoff_excess(value,mass,gamma)
        reference[axis,component]=value
    end
    recover && return _view_probe_raw_evaluate(record,coordinates,gradient,caller,geometry)
    if gradient
        all(iszero,reference) && return zeros(3nc)
        gc=geometry.cell;scale=SizeField._pv_scheme_scale(gc)
        derivatives=SizeField._pv_scheme_jacobian(gc,u,v,w,_view_probe_cell_base(gc),scale)
        jacobian=[derivatives[column][axis] for axis in 1:3,column in 1:geometry.dim]
        decomposition=svd(jacobian;full=false)
        # J' g = dV/dξ; the thin SVD gives the minimum-norm tangential
        # derivative for curves/surfaces and the full derivative in 3D.
        result=if all(s->isfinite(s) && s>0,decomposition.S) &&
                minimum(decomposition.S)>sqrt(eps(Float64))*maximum(decomposition.S)
            normalized=decomposition.U*((decomposition.Vt*reference)./decomposition.S)
            physical=[_view_probe_rescale(normalized[axis,component],1.0,scale)
                for axis in 1:3,component in 1:nc]
            all(isfinite,physical) ? vec(physical) : _view_probe_raw_evaluate(record,coordinates,true,caller,geometry)
        else
            _view_probe_raw_evaluate(record,coordinates,true,caller,geometry)
        end
    else
        result=vec(reference)
    end
    all(isfinite,result) || throw(ArgumentError("$caller: interpolated result is not finite"))
    return result
end

# The first element in search order that holds `point`, as `(record,
# coordinates)`, among the elements with 1, 3 or 9 components in the order of
# `classes`; `components` is the row width of a model view.
function _view_probe_match(index,view,step,point,classes,components,caller;
        dimension=-1,element_coords=nothing)
    candidates=_view_probe_candidates(index,point);list=index.mesh===nothing
    for class in classes,element in candidates
        dimension>=0 && _PLUGIN_KIND_DIM[index.kinds[element]]!=dimension && continue
        (list ? _view_probe_block(index,element)[1].ncomp : components)==class || continue
        # Most candidates do not hold the point: their values are not needed.
        coordinates=nothing
        if _view_probe_is_simplex(index,element)
            coordinates=_view_probe_simplex(_view_probe_coords(index,element),point)
            coordinates===nothing && continue
        end
        record=list ? _view_probe_list_record(index,element,step,caller) :
            _view_probe_model_record(index,view,element,step,components,caller;include_missing=true)
        record===nothing && continue
        element_coords===nothing || record.coords==element_coords || continue
        coordinates===nothing && (coordinates=_view_probe_coordinates(record,point))
        coordinates===nothing || return record,coordinates
    end
    return nothing
end

# The interpolant of a match at every step. Model views keep the element and
# the nodes of the matched step; steps without data give zeros.
function _view_probe_steps(index,view,match,steps,gradient,caller)
    record,coordinates=match;width=size(record.values,1)*(gradient ? 3 : 1)
    output=Vector{Float64}(undef,Base.checked_mul(steps,width))
    carried=index.mesh===nothing ? nothing : copy(record.values)
    for step in 0:steps-1
        current=if step==0
            record
        elseif carried===nothing
            _view_probe_list_record(index,record.token,step,caller)
        else
            _view_probe_material_values!(carried,record,view,step) ?
                _view_probe_material_record(record,carried) : nothing
        end
        output[step*width+1:(step+1)*width].=current===nothing ? 0.0 :
            _view_probe_evaluate(current,coordinates,gradient,caller;geometry=record)
    end
    return output
end

function _view_probe(model_name,tag,x,y,z)
    caller="API.view.probe"
    model_name isa AbstractString || throw(ArgumentError("$caller: modelName must be a string"))
    point=ntuple(i->_mesh_query_coordinate((x,y,z)[i],caller,"coordinate"),3)
    return lock(STATE_LOCK) do
        _slot_capture_locked!();view=_session_view_data(tag,caller)
        slot=_native_view_model_slot(String(model_name))
        slot===nothing && throw(ArgumentError("$caller: Unknown model '$model_name'"))
        context=get(view.model_contexts,(0,view.model_kind),nothing)
        if context!==nothing && context.model_slot===slot
            slot.mesh===nothing && throw(ArgumentError("$caller: probe requires a mesh"))
            index=_view_probe_index(view,0,caller);covered=false
            for element in _view_probe_candidates(index,point;search_order=false)
                record=_view_probe_model_record(index,view,element,0,nothing,caller)
                populated=record!==nothing
                populated || (record=_view_probe_model_record(index,view,element,0,nothing,caller;
                    geometry_only=true))
                coordinates=_view_probe_coordinates(record,point)
                coordinates===nothing && continue
                populated && return _view_probe_evaluate(record,coordinates,false,caller)
                covered=true
            end
            covered || throw(ArgumentError("$caller: no element contains ($x, $y, $z)"))
        end
        message="$caller: view $tag holds no probe-able model data (step 0 ElementData/ElementNodeData/NodeData)"
        NATIVE_LOOKUP_QUERY_ERRORS[]+=1;NATIVE_MSG_LAST_ERROR[]=message
        _native_diagnostic_emit_locked(:error,message)
        throw(ArgumentError(message))
    end
end

function _view_probe_native(tag,x,y,z,step=-1,num_comp=-1,gradient=false,
        distance_max=0.0,x_element=Float64[],y_element=Float64[],z_element=Float64[],dimension=-1)
    caller="API.view.probe"
    point=ntuple(i->_mesh_query_coordinate((x,y,z)[i],caller,"coordinate"),3)
    requested=Int(_mesh_query_integer(step,caller,"step"))
    wanted=Int(_mesh_query_integer(num_comp,caller,"numComp"))
    dim=Int(_mesh_query_integer(dimension,caller,"dim"))
    dim<=3 || throw(ArgumentError("$caller: dim must be negative or in 0:3"))
    grad=_flag(gradient,caller,"gradient")
    radius=_mesh_query_coordinate(distance_max,caller,"distanceMax")
    vectors=(Model._model_evaluation_values(x_element,1,caller,"xElemCoord"),
        Model._model_evaluation_values(y_element,1,caller,"yElemCoord"),
        Model._model_evaluation_values(z_element,1,caller,"zElemCoord"))
    all(length(v)==length(vectors[1]) for v in vectors) || throw(ArgumentError(
        "$caller: element coordinate arrays must have equal lengths"))
    element_coords=isempty(vectors[1]) ? nothing : permutedims(hcat(vectors...))
    return lock(STATE_LOCK) do
        _slot_capture_locked!();view=_session_view_data(tag,caller)
        steps=_view_data_steps(view)
        steps==0 && return Float64[],-1.0
        requested<steps || throw(ArgumentError("$caller: step $requested is outside 0:$(steps-1)"))
        wanted<=0 || wanted in (1,3,9) || return Float64[],-1.0
        classes=wanted>0 ? (wanted,) : (1,3,9)
        components=_view_probe_component_count(view,caller)
        initial=max(requested,0)
        index=_view_probe_index(view,initial,caller)
        index===nothing && return Float64[],-1.0
        find(query)=_view_probe_match(index,view,initial,query,classes,components,caller;
            dimension=dim,element_coords)
        match=find(point);distance=0.0
        if match===nothing
            # Explicit class-only searches do not request a nearest distance
            # until a nonzero radius enables the common nearest-node search.
            wanted>0 && radius==0 && return Float64[],-1.0
            # The nearest distance belongs to the whole view. Apply the
            # requested dimension and element filter only when sampling at
            # that node, just as for the original exact query above.
            nearest,distance=_view_probe_nearest(index,point)
            nearest===nothing && return Float64[],-1.0
            (radius<0 || (radius>0 && distance<=radius)) || return Float64[],distance
            match=find(nearest)
            match===nothing && return Float64[],distance
        end
        return requested>=0 ? _view_probe_evaluate(match...,grad,caller) :
            _view_probe_steps(index,view,match,steps,grad,caller),distance
    end
end
