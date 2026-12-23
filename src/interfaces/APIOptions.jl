# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT

import ..IO

# The options of the session have the names of Gmsh's tables
# (`GeoOptionTables.jl`). `OPTIONS` has every number that is not computed on
# each read. Strings and colors are kept once they are set, and so are the
# options that new views start with. A script of the session works on copies,
# which replace these when the script has run.
const DEFAULT_OPTIONS=Dict{String,Float64}("$family.$member"=>value
    for (family,members) in IO._GEO_NUMBER_OPTION_TABLE for (member,value) in members
    if family!="View" && IO._geo_option_name(family,member)==member &&
        !("$family.$member" in IO._GEO_COMPUTED_OPTIONS))
# A session prints its messages and throws its errors.
DEFAULT_OPTIONS["General.Terminal"]=1.0
DEFAULT_OPTIONS["General.AbortOnError"]=2.0
const OPTIONS=copy(DEFAULT_OPTIONS)

struct _SessionOptions
    strings::Dict{Tuple{String,Int,String},String}
    colors::Dict{Tuple{String,Int,String},NTuple{4,Int}}
    view::IO._GeoViewOptions
end
_SessionOptions()=_SessionOptions(Dict{Tuple{String,Int,String},String}(),
    Dict{Tuple{String,Int,String},NTuple{4,Int}}(),IO._GeoViewOptions())
Base.copy(options::_SessionOptions)=
    _SessionOptions(copy(options.strings),copy(options.colors),copy(options.view))
const SESSION_OPTIONS=Ref(_SessionOptions())
# The options without effect that have had their warning in this session.
const OPTION_WARNINGS=Set{String}()

function _reset_options_locked!()
    merge!(empty!(OPTIONS),DEFAULT_OPTIONS)
    SESSION_OPTIONS[]=_SessionOptions()
    empty!(OPTION_WARNINGS)
    IO.MESH_CPU_TIME[]=0.0
    return nothing
end

# A script of the session reads and sets the session's options.
function _seed_script_options!(context,options::_SessionOptions)
    context.option_strings=options.strings
    context.option_colors=options.colors
    context.view_reference=options.view
    context.option_warnings=OPTION_WARNINGS
    return context
end

# The family, the index and the stored name of an option of `table`.
function _option_name(table,action,name,text=name)
    parts=match(r"^(\w+)(?:\[(-?\d+)\])?\.(\w+)$",text)
    if parts!==nothing && haskey(table,parts[1]) && haskey(table[parts[1]],parts[3])
        family=String(parts[1])
        index=parts[2]===nothing ? 0 : something(tryparse(Int,parts[2]),-1)
        return family,index,IO._geo_option_name(family,String(parts[3]))
    end
    throw(ArgumentError("API.option: Could not $action option '$name'"))
end

# The options of `View[index]`. Without a view these are the options that new
# views start with.
function _option_view_locked(index,action,name)
    isempty(SESSION_VIEWS) && return SESSION_OPTIONS[].view
    0<=index<length(SESSION_VIEWS) && return SESSION_VIEWS[SESSION_VIEWS.order[index+1]]
    throw(ArgumentError(
        "API.option: Could not $action option '$name': View[$index] does not exist"))
end

# The numbers of `IO._GEO_COMPUTED_OPTIONS`.
function _computed_option_locked(family,member)
    member=="NbViews" && return Float64(length(SESSION_VIEWS))
    member=="BoundingBoxSize" && return NATIVE_CONTEXT_LC[]
    if family=="General"
        model=CURRENT[]
        _view_model_is_empty(model) && return 0.0
        box=Model._model_mesh_bbox(model,"API.option")
        return Float64(box[2findfirst(==(member[4]),"XYZ")-startswith(member,"Min")])
    end
    member=="CpuTime" && return IO.MESH_CPU_TIME[]
    member=="NbNodes" && return Float64(length(first(_get_nodes())))
    if member in ("MinQuality","AvgQuality")
        dimension=_get_dimension()
        tags=dimension<2 ? UInt64[] : reduce(vcat,_get_elements(dimension)[2];init=UInt64[])
        return IO._mesh_quality(member,
            isempty(tags) ? Float64[] : _get_element_qualities(tags,"minSICN"))
    end
    family=IO._GEO_MESH_STAT_OPTIONS[member]
    types,tags=_get_elements()
    return Float64(sum((length(tags[i]) for i in eachindex(types)
        if msh_family(Int(types[i]))===family);init=0))
end

# The qualities of the cells of the highest dimension in the mesh of a script.
function _geo_mesh_qualities(context)
    mesh=context.mesh
    mesh===nothing && return Float64[]
    blocks=_cache_catalog(mesh)
    dimension=maximum(block->isempty(block[4]) ? 0 : block[2],blocks;init=0)
    dimension<2 && return Float64[]
    cells=reduce(vcat,(collect(block[3]+1:block[3]+size(block[4],2))
        for block in blocks if block[2]==dimension);init=Int[])
    return mesh_element_qualities(mesh,cells,"minSICN")
end

const _POSITIVE_OPTIONS=("Geometry.MatchMeshScaleFactor","Geometry.MatchMeshTolerance",
    "Geometry.Tolerance","Mesh.AnisoMax","Mesh.LcIntegrationPrecision","Mesh.MeshSizeFactor",
    "Mesh.MshFileVersion","Mesh.OptimizeThreshold","Mesh.ScalingFactor")

# Values that Gmsh takes and that no mesh can follow. `given` is the name that
# the caller used.
function _check_option_value_locked(name,value,given)
    if name in _POSITIVE_OPTIONS
        value>0 || throw(ArgumentError("API.option: $given must be positive"))
    elseif name=="Mesh.MeshSizeMin"
        value>=0 || throw(ArgumentError("API.option: MeshSizeMin must be nonnegative"))
        value<=OPTIONS["Mesh.MeshSizeMax"] || throw(ArgumentError(
            "API.option: MeshSizeMin must not exceed MeshSizeMax"))
    elseif name=="Mesh.MeshSizeMax"
        value>0 || throw(ArgumentError("API.option: MeshSizeMax must be positive"))
        value>=OPTIONS["Mesh.MeshSizeMin"] || throw(ArgumentError(
            "API.option: MeshSizeMax must not be below MeshSizeMin"))
    elseif name=="Mesh.TransfiniteTri"
        value in (0.0,1.0) || throw(ArgumentError("API.option: TransfiniteTri must be 0 or 1"))
    elseif name=="Mesh.ToleranceEdgeLength"
        value>=0 || throw(ArgumentError(
            "API.option: ToleranceEdgeLength must be nonnegative"))
    end
    return nothing
end

function _warn_option_locked(family,member,value)
    warning=IO._option_warning!(OPTION_WARNINGS,family,member,value)
    warning===nothing || _native_diagnostic_emit_locked(:warning,warning)
    return nothing
end

"""
    option(name) -> Float64
    option(name, value) -> Float64

Get or set a number option of the session. Every number option of Gmsh 4.15.2
is known under its name (`"Mesh.MeshSizeMax"`), also under a deprecated name
(`"Mesh.CharacteristicLengthMax"`) and for a view (`"View[0].NbIso"`); without
a view, `View` options are those that new views start with. An unknown name is
an error. The options of a session hold for its scripts, and the options that
a script sets stay in the session.

Values are stored as Gmsh stores them, for example truncated to an integer or
limited to a range, and the stored value is returned. Boolean and nonfinite
values are errors. `MeshSizeMin` is nonnegative and not above `MeshSizeMax`;
`MeshSizeMax`, `MeshSizeFactor` and the tolerances are positive;
`Mesh.TransfiniteTri` is 0 or 1. A failed update leaves all options unchanged.
Options that describe the model, its mesh or a view, such as `Mesh.NbNodes`,
are computed on each read and cannot be set.

A few options change meshes, geometry or files in Gmsh and have no effect
here. The first value other than the default prints a warning that names the
reason.
"""
function option(name::AbstractString)
    return lock(STATE_LOCK) do
        _model_locked()
        family,index,member=_option_name(IO._GEO_NUMBER_OPTION_TABLE,"get",name)
        family=="View" && return Float64(_view_option_number(
            _option_view_locked(index,"get",name),member,"API.option"))
        return get(()->_computed_option_locked(family,member),OPTIONS,"$family.$member")
    end
end
function option(name::AbstractString, value::Real)
    caller="API.option"
    return lock(STATE_LOCK) do
        _model_locked()
        family,index,member=_option_name(IO._GEO_NUMBER_OPTION_TABLE,"set",name)
        value isa Bool && throw(ArgumentError("$caller: value must not be Bool"))
        v=try
            Float64(value)
        catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("$caller: value must be Float64-representable"))
        end
        isfinite(v) || throw(ArgumentError("$caller: value must be finite"))
        if family=="View"
            view=_option_view_locked(index,"set",name)
            _view_set_option_number!(view,member,v,caller)
            return Float64(_view_option_number(view,member,caller))
        end
        key="$family.$member"
        haskey(OPTIONS,key) || return _computed_option_locked(family,member)
        _check_option_value_locked(key,v,name)
        v=IO._geo_option_store_value(family,member,v,caller)
        OPTIONS[key]=v
        key=="Mesh.TransfiniteTri" && (CURRENT[].meshing.transfinite_tri=Int(v))
        _warn_option_locked(family,member,v)
        return v
    end
end

"""
    option_string(name) -> String
    option_string(name, value) -> String

Get or set a string option, such as `"General.DefaultFileName"` or
`"View[0].Name"`, by the rules of [`option`](@ref).
"""
function option_string(name::AbstractString)
    return lock(STATE_LOCK) do
        _model_locked()
        family,index,member=_option_name(IO._GEO_STRING_OPTION_TABLE,"get",name)
        family=="View" &&
            return _view_option_string(_option_view_locked(index,"get",name),member)
        "$family.$member" in IO._GEO_COMPUTED_OPTIONS &&
            return IO._geo_program_string(member,MODEL_FILE_NAME[])
        return get(SESSION_OPTIONS[].strings,(family,0,member),
            IO._GEO_STRING_OPTION_TABLE[family][member])
    end
end
function option_string(name::AbstractString,value::AbstractString)
    return lock(STATE_LOCK) do
        _model_locked()
        family,index,member=_option_name(IO._GEO_STRING_OPTION_TABLE,"set",name)
        if family=="View"
            _view_set_option_string!(_option_view_locked(index,"set",name),member,String(value))
        elseif !("$family.$member" in IO._GEO_COMPUTED_OPTIONS)
            SESSION_OPTIONS[].strings[(family,0,member)]=String(value)
            _warn_option_locked(family,member,String(value))
        end
        return option_string(name)
    end
end

"""
    option_color(name) -> (r, g, b, a)
    option_color(name, r, g, b, a=255) -> (r, g, b, a)

Get or set a color option, such as `"Mesh.Triangles"`, by the rules of
[`option`](@ref). The parts are integers from 0 to 255. Scripts write the name
as `Mesh.Color.Triangles`, which is accepted here too.
"""
function option_color(name::AbstractString)
    return lock(STATE_LOCK) do
        _model_locked()
        family,index,member=_option_name(IO._GEO_COLOR_OPTION_TABLE,"get",name,
            replace(name,"Color."=>""))
        family=="View" &&
            return _view_option_color(_option_view_locked(index,"get",name),member)
        return get(SESSION_OPTIONS[].colors,(family,0,member),
            IO._GEO_COLOR_OPTION_TABLE[family][member])
    end
end
function option_color(name::AbstractString,r,g,b,a=255)
    return lock(STATE_LOCK) do
        _model_locked()
        family,index,member=_option_name(IO._GEO_COLOR_OPTION_TABLE,"set",name,
            replace(name,"Color."=>""))
        color=_checked_color(r,g,b,a,"API.option_color")
        if family=="View"
            _option_view_locked(index,"set",name).numbers["Color."*member]=
                _view_packed_color(color...)
        else
            SESSION_OPTIONS[].colors[(family,0,member)]=color
        end
        return color
    end
end

"""
    restore_default_options()

Give all options of the session and of its views the values they had after
[`initialize`](@ref).
"""
function restore_default_options()
    return lock(STATE_LOCK) do
        model=_model_locked()
        merge!(OPTIONS,DEFAULT_OPTIONS)
        SESSION_OPTIONS[]=_SessionOptions()
        for tag in SESSION_VIEWS.order
            _view_reset_options!(SESSION_VIEWS[tag])
        end
        model.meshing.transfinite_tri=Int(OPTIONS["Mesh.TransfiniteTri"])
        return nothing
    end
end
