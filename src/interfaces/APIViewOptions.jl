# Options of a view. `API.view` keeps values under any name. The names of
# Gmsh's `View` options also have its defaults and value conversions
# (`GeoOptionTables.jl`), and the options that describe the data are computed
# on each read.
const _VIEW_EXTENT_OPTIONS=("MinX","MinY","MinZ","MaxX","MaxY","MaxZ")
const _VIEW_RANGE_OPTIONS=("Min","Max","MinVisible","MaxVisible")

# The colors of a new view that are not opaque black. Colors are stored as
# "Color.<name>", because `Axes` is a number option as well.
const _VIEW_COLOR_DEFAULTS=Dict("Background2D"=>(255,255,255,200),
    "Normals"=>(255,0,0,255),"Tangents"=>(255,255,0,255))
_view_color_name(name)=String(chopprefix(name,"Color."))
# Upstream's packed word on little-endian machines.
_view_packed_color(r,g,b,a)=Float64(UInt32(a)<<24|UInt32(b)<<16|UInt32(g)<<8|UInt32(r))

function _view_option_number(view,name,caller)
    name=="NbTimeStep" && return Float64(_view_data_steps(view))
    name=="Time" && return get(view.numbers,name,0.0)
    name in _VIEW_RANGE_OPTIONS && return _view_extremum(view,name,caller)
    extent=findfirst(==(name),_VIEW_EXTENT_OPTIONS)
    extent===nothing || return _view_extents(_view_data_owner(view),caller)[extent]
    stored=get(view.numbers,name,nothing)
    return stored===nothing ? get(IO._GEO_NUMBER_OPTION_TABLE["View"],name,0.0) : stored
end

function _view_set_option_number!(view,name,value,caller)
    (name in _VIEW_RANGE_OPTIONS || name in _VIEW_EXTENT_OPTIONS) && return nothing
    name in ("TimeStep","Time","NbTimeStep") &&
        return _view_set_time_option!(view,name,value,caller)
    view.numbers[name]=IO._geo_option_store_value("View",name,value,caller)
    return nothing
end

function _view_option_string(view,name)
    name=="Name" && return view.name
    name=="FileName" && view.model_kind!==nothing && !haskey(view.strings,name) &&
        return view.name*".msh"
    stored=get(view.strings,name,nothing)
    return stored===nothing ? get(IO._GEO_STRING_OPTION_TABLE["View"],name,"") : stored
end

function _view_option_color(view,name)
    color=_view_color_name(name)
    stored=get(view.numbers,"Color."*color,nothing)
    if stored===nothing
        color in IO._GEO_COLOR_OPTION_NAMES["View"] || return (0,0,0,0)
        return get(_VIEW_COLOR_DEFAULTS,color,(0,0,0,255))
    end
    packed=UInt32(stored)
    return ntuple(i->Int((packed>>(8(i-1))) & 0xff),4)
end

# `gmsh.view.option` knows only the names that Gmsh has.
function _view_require_option(kind,action,tag,name)
    known=kind===:number ? keys(IO._GEO_NUMBER_OPTION_TABLE["View"]) :
        kind===:string ? keys(IO._GEO_STRING_OPTION_TABLE["View"]) :
        IO._GEO_COLOR_OPTION_NAMES["View"]
    name in known || throw(ArgumentError(
        "gmsh.view.option: Could not $action option '$name' in view with tag $tag"))
    return nothing
end

# `Min` and `Max` cover every value at every step. `MinVisible` and
# `MaxVisible` cover the visible elements at the selected step and follow
# `ForceNumComponents`, `ComponentMap0`…`8` and `TensorType`. A vector counts
# with its norm, a tensor with its von Mises value or, for the other tensor
# types, with an eigenvalue (upstream `PViewData::getMin`, `ComputeScalarRep`).
function _view_extremum(view,name,caller,
                        option=key->_view_option_number(view,key,caller))
    lowest=startswith(name,"Min");step=-1;tensor=:mises;components=Int[]
    if endswith(name,"Visible")
        step=Int(option("TimeStep"));type=Int(option("TensorType"))
        tensor=type==1 ? :mises : type==2 ? :largest : type==3 ? :smallest :
            lowest ? :smallest : :largest
        components=Int[option("ComponentMap$i") for i in 0:min(Int(option("ForceNumComponents")),9)-1]
    end
    data=_view_data_owner(view)
    range=(1e200,-1e200)
    if data.model_kind===nothing
        range=_view_list_range(range,data,step,components,tensor,caller)
    else
        _slot_capture_locked!()
        for key in _plugin_model_keys(data)
            step in (-1,key[1]) || continue
            range=_view_model_range(range,data,key,step>=0,components,tensor,caller)
        end
    end
    return lowest ? range[1] : range[2]
end

function _view_list_range(range,view,step,components,tensor,caller)
    step<_view_data_steps(view) || (step=-1)
    for type in view.list_types
        count=view.list_counts[type];count==0 && continue
        layout=Post._pos_list_record_layout(view.interp,type)
        layout===nothing && throw(ArgumentError("$caller: unknown layout of list data type $type"))
        values=view.list_data[type];width=length(values)÷count
        start=3layout.ngeo;stop=width
        if step>=0
            start+=step*layout.nval*layout.ncomp;stop=start+layout.nval*layout.ncomp
        end
        for record in 0:width:(count-1)*width
            range=_view_extend_range(range,values,record+start:layout.ncomp:record+stop-1,
                                     layout.ncomp,components,tensor)
        end
    end
    return range
end

function _view_model_range(range,view,key,visible,components,tensor,caller)
    context=view.model_contexts[key]
    tags,values,nc=view.model_data[key]
    counts=get(context,:counts,Int32[])
    offsets=Vector{Int}(undef,length(tags));total=0
    for row in eachindex(tags)
        offsets[row]=total
        total+=row<=length(counts) ? Int(counts[row]) : length(values)÷length(tags)
    end
    if visible || view.model_kind=="ElementNodeData"
        offsets=_view_element_offsets(offsets,view.model_kind,tags,counts,nc,
                                      context.model_slot,visible,caller)
    end
    return _view_extend_range(range,values,offsets,nc,components,tensor)
end

# Offsets of the values on the corner nodes of the (visible) elements.
# Elements with a corner without node data are not drawn.
function _view_element_offsets(offsets,kind,tags,counts,nc,slot,visible,caller)
    mesh=_plugin_model_mesh(slot,caller);public=_cache_public_tags(mesh;caller)
    nodal=kind=="NodeData"
    rows=Dict{UInt64,Int}(UInt64(tag)=>row for (row,tag) in enumerate(tags))
    node_rows=nodal ? Int[get(rows,UInt64(tag),0) for tag in public.node_tags] : Int[]
    used=falses(length(tags));selected=Int[]
    shown=Dict{Tuple{Int,Int},Bool}()
    for (bi,(msh,dim,first_element,cells,_)) in enumerate(_cache_catalog(mesh))
        corners=Elements._msh_primary_nodes(msh_spec(Int(msh)).family)
        for column in axes(cells,2)
            element=UInt64(public.element_tags[first_element+column])
            if visible
                iszero(get(slot.visibility,element,Int32(1))) && continue
                owner=(dim,Int(mesh.entity_data.block_entities[bi][column]))
                get!(()->!iszero(model_entity_visibility(slot.model,owner...)),shown,owner) || continue
            end
            if nodal
                all(slot->node_rows[cells[slot,column]]!=0,1:corners) || continue
                for slot in 1:corners;used[node_rows[cells[slot,column]]]=true;end
                continue
            end
            row=get(rows,element,0)
            row==0 && continue
            if kind=="ElementData"
                used[row]=true
            else
                nodes=row<=length(counts) ? Int(counts[row])÷nc : corners
                append!(selected,offsets[row]+nc*(node-1) for node in 1:min(corners,nodes))
            end
        end
    end
    return kind=="ElementNodeData" ? selected : offsets[used]
end

# Extend `range` by the scalar values of the rows that start after `offsets`.
function _view_extend_range(range,values::Vector{Float64},offsets,nc,components,tensor)
    lowest,largest=range
    mapped=zeros(length(components))
    for offset in offsets
        if isempty(components)
            value=_view_scalar(values,offset,nc,tensor)
        else
            for (i,component) in enumerate(components)
                mapped[i]=0<=component<nc ? values[offset+component+1] : 0.0
            end
            value=_view_scalar(mapped,0,length(mapped),tensor)
        end
        isnan(value) && continue
        lowest=min(lowest,value);largest=max(largest,value)
    end
    return lowest,largest
end

function _view_scalar(values,offset,nc,tensor)
    (nc!=9 || tensor===:mises) && return _plugin_scalar_rep(values,offset,nc)
    eigenvalues=LinearAlgebra.eigvals([values[offset+3(i-1)+j] for i in 1:3,j in 1:3])
    return (tensor===:largest ? maximum : minimum)(real,eigenvalues)
end

# Whether a model has neither geometry nor elements, and so no bounds.
function _view_model_is_empty(model)
    boxes=isempty(model.discrete) ? nothing : Model._model_discrete_boxes(model)
    return all(model_entities(model)) do (dim,tag)
        haskey(model.discrete,(dim,tag)) && !haskey(boxes,(dim,tag)) &&
            !haskey(Model._model_entity_dictionary(model,dim),tag)
    end
end

# Bounds of the list elements and 3D texts, or of the models of a model view.
# Gmsh gives an empty view the reversed largest numbers.
function _view_extents(view,caller)
    low=fill(floatmax(),3);high=fill(-floatmax(),3)
    function extend!(point)
        for axis in 1:3
            low[axis]=min(low[axis],point[axis]);high[axis]=max(high[axis],point[axis])
        end
    end
    if view.model_kind===nothing
        for type in view.list_types
            count=view.list_counts[type];count==0 && continue
            layout=Post._pos_list_record_layout(view.interp,type)
            layout===nothing && throw(ArgumentError("$caller: unknown layout of list data type $type"))
            values=view.list_data[type];width=length(values)÷count
            for record in 0:width:(count-1)*width,node in 1:layout.ngeo
                extend!(ntuple(axis->values[record+(axis-1)*layout.ngeo+node],3))
            end
        end
        texts=get(view.list_string_counts,"T3",0)
        for text in 0:texts-1
            coords=view.list_string_coords["T3"]
            extend!(@view coords[text*(length(coords)÷texts)+1:end])
        end
    else
        _slot_capture_locked!()
        for slot in unique(context.model_slot for context in values(view.model_contexts))
            _view_model_is_empty(slot.model) && continue
            box=model_bounding_box(slot.model,-1,-1)
            extend!(box[1:3]);extend!(box[4:6])
        end
    end
    return (low...,high...)
end

# The option table of a script holds the options that its statements set. The
# name of a view and the options that describe its data are read from the view
# itself, because any statement may have changed it.
const _GEO_VIEW_DATA_OPTIONS=("NbTimeStep",_VIEW_RANGE_OPTIONS...,_VIEW_EXTENT_OPTIONS...)

# A view of a script as session data, and the values computed from it so far.
# They hold until the view is replaced or its data are edited.
struct _GeoViewValues
    source::Any
    accesses::NTuple{2,Int}
    view::_SessionView
    numbers::Dict{Any,Float64}
end
const _GEO_VIEW_VALUES=WeakKeyDict()

function _geo_script_view(context,index)
    views=get(GeoExec._GEO_EXEC_VIEWS,context,())
    return 0<=index<length(views) ? views[index+1] : nothing
end

function _geo_view_values(context,index,source,caller)
    kept=get!(()->Dict{Int,_GeoViewValues}(),_GEO_VIEW_VALUES,context)
    accesses=(MODEL_ACCESSES[],VIEW_LIST_REVISION[])
    values=get(kept,index,nothing)
    values!==nothing && values.source===source && values.accesses==accesses && return values
    return kept[index]=_GeoViewValues(source,accesses,_geo_session_view(source,caller),
        Dict{Any,Float64}())
end

function _geo_view_data_number(context,index,source,member)
    caller="execute_geo: View[$index].$member"
    values=_geo_view_values(context,index,source,caller)
    option(name)=something(IO._geo_option_number(context,"View",index,name),0.0)
    key=endswith(member,"Visible") ? (member,option("TimeStep"),option("TensorType"),
        (option("ComponentMap$i") for i in 0:min(Int(option("ForceNumComponents")),9)-1)...) : member
    return get!(values.numbers,key) do
        member in _VIEW_RANGE_OPTIONS ?
            _view_extremum(values.view,member,caller,option) :
            _view_option_number(values.view,member,caller)
    end
end

# The value of an option that a script reads, or nothing where its option
# table or the default holds.
function _geo_view_number(context,family,index,member)
    family=="PostProcessing" &&
        return Float64(length(get(GeoExec._GEO_EXEC_VIEWS,context,())))
    source=_geo_script_view(context,index)
    source===nothing && return nothing
    member in _GEO_VIEW_DATA_OPTIONS && return lock(STATE_LOCK) do
        _geo_view_data_number(context,index,source,member)
    end
    haskey(context.option_numbers,("View",index,member)) && return nothing
    value=source isa GeoExec._GeoSessionView ? get(source.data.numbers,member,nothing) : nothing
    return value===nothing && member=="Time" ? 0.0 : value
end

function _geo_view_string(context,index,member)
    source=_geo_script_view(context,index)
    source===nothing && return nothing
    member=="Name" && return String(source.name)
    haskey(context.option_strings,("View",index,member)) && return nothing
    return source isa GeoExec._GeoSessionView ? get(source.data.strings,member,nothing) : nothing
end

# Handles a write to an option that the table does not take as it is given,
# and returns false for the others. The step and the time select each other,
# and the options that describe the data cannot be written.
function _geo_store_view_number!(context,index,member,value,caller)
    source=_geo_script_view(context,index)
    source===nothing && return false
    member in _GEO_VIEW_DATA_OPTIONS && return true
    member in ("TimeStep","Time") || return false
    lock(STATE_LOCK) do
        view=_geo_view_values(context,index,source,caller).view
        for name in ("TimeStep","Time")
            view.numbers[name]=something(IO._geo_option_number(context,"View",index,name),0.0)
        end
        _view_set_time_option!(view,member,value,caller)
        for name in ("TimeStep","Time")
            context.option_numbers[("View",index,name)]=view.numbers[name]
        end
    end
    return true
end

function _geo_rename_view!(context,index,name)
    source=_geo_script_view(context,index)
    source===nothing && return false
    if source isa GeoExec._GeoSessionView
        source.data.name=name
    else
        GeoExec._GEO_EXEC_VIEWS[context][index+1]=
            GeoExec._geo_retag_view(source,source.tag;name)
    end
    return true
end
