# File execution/import prepares detached state before touching model slots,
# options, lookup catalogues, or session views.
import ..IO
include("APIGeoViewTransport.jl")
include("APIModelXAOImport.jl")

function _model_import_option!(options,family,member,value)
    name=string(family,'.',member)
    key=name=="Mesh.MinimumCirclePoints" ? "Mesh.MinCircleNodes" :
        name=="Mesh.MinimumCurvePoints" ? "Mesh.MinCurveNodes" :
        get(_OPTION_ALIASES,name,name)
    haskey(options,key) || return nothing
    options[key]=value
    if key in ("Mesh.MeshSizeFactor","Mesh.CharacteristicLengthFactor")
        options[key=="Mesh.MeshSizeFactor" ? "Mesh.CharacteristicLengthFactor" :
            "Mesh.MeshSizeFactor"]=value
    end
    return nothing
end

function _model_import_diagnostics(options)
    errors=Ref(NATIVE_LOOKUP_QUERY_ERRORS[]);last_error=Ref(NATIVE_MSG_LAST_ERROR[])
    events=Tuple{Symbol,String,Dict{String,Float64}}[]
    emit=(kind,message,values)->(push!(events,(kind,String(message),copy(values)));nothing)
    reject=(message,values)->begin
        errors[]+=1;last_error[]=String(message);emit(:error,message,values)
        abort=get(values,"General.AbortOnError",2.0)
        (abort==2 || abort==3) && throw(ErrorException(message))
        abort==4 && exit(1)
        nothing
    end
    begin_mesh=()->(errors[]=0;last_error[]="";nothing)
    done=(wall,cpu,values;empty=false)->begin
        elapsed=empty ? 0.0 : max(0.0,Float64(time_ns()-wall)/1.e9)
        consumed=empty ? 0.0 : max(0.0,_native_diagnostic_cpu_time()-cpu)
        emit(:info,@sprintf("Done recombining 2D mesh (Wall %gs, CPU %gs)",elapsed,consumed),values)
    end
    hooks=(emit=emit,error=reject,errors=()->errors[],cpu=_native_diagnostic_cpu_time,done=done)
    input_error=function (message,abort=get(options,"General.AbortOnError",2.0))
        values=copy(options)
        values["General.AbortOnError"]=Float64(abort)
        return reject(message,values)
    end
    return (;errors,last_error,events,hooks,begin_mesh,input_error)
end

function _model_import_execute_geo(path,dimension,options,diagnostics;legacy=false,
        abort_on_error=false,
        initial_model=nothing,initial_mesh_context=nothing,initial_fields=nothing,
        view_receipt=nothing)
    # Socket clients and GEO scalar exchanges share a detached full store.
    # Its vectors, metadata, consumers and command registry publish only after
    # the model/UID/view preparation succeeds.
    onelab=_onelab_geo_runner(;session=true)
    namespace=Ref{Any}(nothing)
    views=_geo_import_view_seed()
    view_receipt===nothing || (view_receipt[]=views)
    fields=initial_fields===nothing && legacy ? _model_merge_fields() : initial_fields
    result=_model_import_run_geo(path,legacy ? "API.merge" : "API.open",diagnostics.last_error;
        mesh_dim=dimension,_abort_on_error=abort_on_error,
        _initial_mesh_algorithms=(algorithm_2d=Int(options["Mesh.Algorithm"]),
            algorithm_3d=Int(options["Mesh.Algorithm3D"]),
            recombine_topology_passes=Int(options["Mesh.RecombineOptimizeTopology"]),
            recombine_node_repositioning=Int(options["Mesh.RecombineNodeRepositioning"]),
            recombine_minimum_quality=options["Mesh.RecombineMinimumQuality"],
            native_smoothing=Int(options["Mesh.Smoothing"]),
            native_max_iter_delaunay3d=Int(options["Mesh.MaxIterDelaunay3D"]),
            second_order_linear=!iszero(options["Mesh.SecondOrderLinear"])),
        _initial_context_lc=NATIVE_CONTEXT_LC[],
        _initial_context_forced_bbox=NATIVE_CONTEXT_FORCED_BBOX[],
        _initial_abort_on_error=options["General.AbortOnError"],
        _initial_mesh_error_callback=diagnostics.input_error,
        _initial_mesh_begin_callback=diagnostics.begin_mesh,
        _initial_abort_option_callback=value->(options["General.AbortOnError"]=value;nothing),
        _initial_numeric_options=options,
        _initial_numeric_option_callback=(family,member,value)->
            _model_import_option!(options,family,member,value),
        _initial_recombine_diagnostics=diagnostics.hooks,
        _initial_model_name=legacy ? nothing : splitext(basename(path))[1],
        _initial_model=initial_model,_initial_mesh_context=initial_mesh_context,
        _initial_fields=fields,
        _initial_views=views.views,_initial_view_tag_max=views.maximum,
        _initial_view_tag_callback=tag->(views.next[]=max(views.next[],tag);nothing),
        _initial_onelab_numbers=onelab.numbers,_initial_onelab_strings=onelab.strings,
        _initial_onelab_runner=onelab,
        _initial_onelab_action=onelab.remote===nothing ? "" : onelab.remote.action,
        _initial_parser_context_callback=initial_model===nothing ?
            _onelab_geo_seed_views! : _onelab_geo_seed_namespace!,
        _execution_context_callback=(context,allocator)->
            (namespace[]=_onelab_geo_namespace_stage(context,allocator);
             _geo_import_view_options!(views,context)))
    _onelab_geo_sync!(onelab)
    _onelab_geo_status!(onelab,result.exit_code===nothing ? :run : :exit,
        something(result.exit_code,0))
    return merge(NamedTuple{propertynames(result)}(Tuple(getproperty(result,name)
        for name in propertynames(result))),(;onelab_stage=onelab,geo_execution=result,
            geo_namespace_stage=namespace[]))
end

function _model_import_lookup(receipt,model,caller)
    catalogue=_NativeLookupCatalogue()
    receipt===nothing && return catalogue
    if hasproperty(receipt,:factory_owner)
        authority=model.meshing.mesh_authority
        authority!==nothing && authority.mesh!==nothing || throw(ArgumentError(
            "$caller: imported lookup lacks its actual mesh authority"))
        Model._model_mesh_factory_lookup_binding(receipt,authority.mesh,caller)
    end
    bindings=receipt.vector_max===nothing ? receipt.map : receipt.vector
    sizehint!(catalogue.elements,length(bindings))
    for (uid,(family,dimension,owner)) in bindings
        catalogue.elements[uid]=_NativeElementLookupBinding(family,dimension,owner)
    end
    catalogue.element_dense_max=receipt.vector_max
    catalogue.elements_primed=receipt.vector_max!==nothing || !isempty(bindings)
    nodes=receipt.node_vector_max===nothing ? receipt.node_map : receipt.node_vector
    merge!(catalogue.nodes,nodes)
    catalogue.node_dense_max=receipt.node_vector_max
    catalogue.nodes_primed=receipt.node_vector_max!==nothing || !isempty(nodes)
    hasproperty(receipt,:node_targets) && merge!(catalogue.node_targets,receipt.node_targets)
    hasproperty(receipt,:element_targets) && merge!(catalogue.element_targets,receipt.element_targets)
    return catalogue
end

function _model_import_view_name(section,caller)
    isempty(section.strings) && return section.name
    literal=strip(first(section.strings))
    length(literal)>=2 && first(literal)=='"' && last(literal)=='"' ||
        throw(ArgumentError("$caller: data-section name must be quoted"))
    encoded=length(literal)==2 ? "" :
        SubString(literal,nextind(literal,firstindex(literal)),prevind(literal,lastindex(literal)))
    return Elements._unescape_mixed_name(encoded)
end

function _model_import_views(slot,caller;sections=nothing)
    mesh=slot.mesh
    mesh isa MixedMesh || return _SessionView[]
    views=_SessionView[];positions=Dict{Tuple{String,String},Int}()
    # No data section, no view: skip the per-cell tables (a vector per cell).
    isempty(sections===nothing ? mesh.data_sections : sections) && return views
    element_tags=reduce(vcat,mesh.entity_data.external_element_tags;init=UInt64[])
    # The same for all steps of the mesh.
    model_counts=Dict{String,Int}();interpolation=nothing
    cell_nodes=[copy(block.nodes[:,column]) for block in mesh.blocks for column in axes(block.nodes,2)]
    for section in (sections===nothing ? mesh.data_sections : sections)
        name=_model_import_view_name(section,caller);kind=section.name
        key=(name,kind)
        position=get(positions,key,0)
        if position==0
            push!(views,_SessionView(name));position=length(views);positions[key]=position
        end
        view=views[position]
        step=Int(section.header[1]);components=Int(section.header[2])
        kind=="NodeData" ? (tags=mesh.entity_data.external_node_tags[section.nodes]) :
            (tags=element_tags[section.elements])
        counts=kind=="ElementNodeData" ? Int32[Base.checked_mul(components,Int(count)) for count in section.row_nodes] :
            fill(Int32(components),length(tags))
        if kind=="ElementNodeData" && !section.implicit_nodes
            offset=0
            for (element,count) in zip(section.elements,section.row_nodes)
                nodes=section.nodes[offset+1:offset+count];offset+=count
                nodes==cell_nodes[element] || throw(ArgumentError(
                    "$caller: explicit ElementNodeData nodes must follow literal cell connectivity"))
            end
        end
        storage=_native_view_storage(view,kind,slot,step,components)
        context_key=(step,kind);previous=get(storage.contexts,context_key,nothing)
        old_tags,old_values=previous===nothing ? (UInt64[],Float64[]) : storage.data[context_key][1:2]
        old_counts=previous===nothing ? Int32[] : previous.counts
        rows=_native_view_merge_rows(old_tags,old_counts,old_values,tags,counts,section.values)
        storage.data[context_key]=(rows.tags,rows.values,components)
        partition=length(section.header)>=4 ? Int(section.header[4]) : 0
        partitions=_native_view_partition_plan(previous===nothing ? Set{Int}() : previous.partitions,
            partition;reset=false)
        extent=_native_model_view_extent(tags,
            get!(()->_native_view_model_count(slot,kind),model_counts,kind);
            previous=previous===nothing ? UInt64(0) : previous.extent)
        interpolation===nothing && (interpolation=_native_view_interpolation_types(view,slot))
        storage.contexts[context_key]=(model_slot=slot,
            time=isempty(section.reals) ? 0.0 : first(section.reals),counts=rows.counts,
            extent=extent,partitions=partitions,interpolation_msh=interpolation)
        view.model_data=storage.data;view.model_contexts=storage.contexts
        view.model_step_ranges=storage.ranges;view.model_kind=kind
    end
    return views
end

function _model_import_stage_cad_file(path,options;model=nothing,seed=nothing,
                                      caller="API.open")
    staged=model===nothing ? GeoModel() : model
    model===nothing && (staged.name=splitext(basename(path))[1])
    context=GeoExec._GeoNumericContext()
    seed===nothing || GeoExec._geo_seed_mesh_context!(context,seed)
    context.file_name=String(path)
    context.native_context_lc=NATIVE_CONTEXT_LC[]
    context.native_context_forced_bbox=NATIVE_CONTEXT_FORCED_BBOX[]
    context.option_numbers[("Geometry",0,"Tolerance")]=options["Geometry.Tolerance"]
    # Use the same native CAD import/synchronization as GEO Merge. Keep the
    # CAD kernel outside inference of the ordinary file dispatcher, and load
    # the filename directly without constructing an executable GEO wrapper.
    if lowercase(splitext(path)[2])==".xao"
        Base.invokelatest(_model_import_xao_geometry!,staged,path,caller)
    else
        Base.invokelatest(Model._model_occ_import_shapes,staged,path;caller)
    end
    Base.invokelatest(Model._model_occ_synchronize!,staged)
    Base.invokelatest(GeoExec._geo_sync_native_context!,staged,context)
    return (model=staged,mesh=context.mesh,params=nothing,transfinite_tri=nothing,
        mesh_node_max=context.mesh_node_max,mesh_element_max=context.mesh_element_max,
        native_context_lc=context.native_context_lc,
        native_context_forced_bbox=context.native_context_forced_bbox,
        native_element_lookup_receipt=context.native_element_lookup_receipt)
end

# The reader a file goes to. A known extension decides it; any other name is
# recognized by its first line as Gmsh's MergeFile does: an MSH header
# (`$MeshFormat`, `$Comments`, MSH 1 `$NOD`/`$PTS`/`$PARA`/`$ELM`), a
# post-processing view (`$PostFormat`, `$View`), and a `.geo` script otherwise.
function _model_import_kind(path)
    extension=lowercase(splitext(path)[2])
    extension in _MODEL_IMPORT_EXTENSIONS && return extension
    header=try
        Base.open(io->String(Base.read(io,256)),path)
    catch err
        err isa InterruptException && rethrow()
        ""
    end
    any(prefix->startswith(header,prefix),("\$PTS","\$NO","\$PARA","\$ELM","\$MeshFormat","\$Comments")) &&
        return ".msh"
    any(prefix->startswith(header,prefix),("\$PostFormat","\$View")) && return ".pos"
    return ".geo"
end

function _model_import_prepare(path,dimension;legacy=false,abort_on_error=false)
    caller=legacy ? "API.open_geo!" : "API.open"
    options=copy(OPTIONS);diagnostics=_model_import_diagnostics(options)
    extension=_model_import_kind(path)
    extension==".pos" && return _list_model_open_prepare(path,caller)
    view_receipt=Ref{Any}(nothing)
    result=if extension==".msh" || extension in IO._HDF_MESH_EXTENSIONS
        GeoExec._geo_stage_mesh_file(path;
            context_lc=NATIVE_CONTEXT_LC[],forced_bbox=NATIVE_CONTEXT_FORCED_BBOX[],
            med_node_groups=!iszero(get(options,"Mesh.MedImportGroupsOfNodes",0.0)),
            switch_tags=!iszero(get(options,"Mesh.SwitchElementTags",0.0)),
            ignore_periodicity=!iszero(get(options,"Mesh.IgnorePeriodicity",1.0)))
    elseif extension in (".unv",".mesh",".meshb",".su2",".bdf",".nas",".inp",".neu",".p3d",".mail",".ir3",".diff",".vtk",".wrl",".off",".obj",".ply",".ply2")
        IO._stage_foreign_mesh_file(path;
            read_unv_groups=!iszero(get(options,"Mesh.ReadGroupsOfElements",1.0)),
            context_lc=NATIVE_CONTEXT_LC[],forced_bbox=NATIVE_CONTEXT_FORCED_BBOX[])
    elseif extension==".stl"
        IO._stage_stl_mesh_file(path;
            context_lc=NATIVE_CONTEXT_LC[],forced_bbox=NATIVE_CONTEXT_FORCED_BBOX[])
    elseif extension in (".step",".stp",".igs",".iges",".brep",".xao")
        _model_import_stage_cad_file(path,options;caller)
    else
        # A filename selects this parser at runtime. Keep GEO's meshing/plugin
        # graph out of inference when opening an unrelated mesh or CAD file.
        Base.invokelatest(_model_import_execute_geo,path,dimension,options,diagnostics;
            legacy,view_receipt,abort_on_error)
    end
    # A staged `.msh`, foreign-mesh or STL model is built fresh by
    # `_geo_stage_mesh_file` (the foreign readers stage through it too) and
    # aliased nowhere else, so the plan can adopt it without a deep copy of
    # its mesh (a third of opening a 500k-tetrahedron .mesh file).
    detached=extension==".msh" || extension==".stl" ||
        extension in IO._HDF_MESH_EXTENSIONS || extension in
        (".unv",".mesh",".meshb",".su2",".bdf",".nas",".inp",".neu",".p3d",".mail",
         ".ir3",".diff",".vtk",".wrl",".off",".obj",".ply",".ply2")
    return _model_import_prepare_result(result,path,options,diagnostics;legacy,caller,
        geo_views=view_receipt[],detached_result=detached)
end

function _model_import_prepare_result(result,path,options,diagnostics;legacy=false,
        caller="API.open",detached_result=false,view_sections=nothing,geo_views=nothing)
    extension=_model_import_kind(path)
    model=detached_result ? result.model : deepcopy(result.model)
    authority=model.meshing.mesh_authority
    mesh=authority!==nothing && authority.mesh!==nothing ? authority.mesh :
        result.mesh===nothing ? nothing : _copy_mesh(result.mesh)
    class=if authority!==nothing && authority.mesh!==nothing
        _import_classification(mesh,Model._model_mesh_runtime_parameters(model,mesh),caller)
    else
        nothing
    end
    # Apply the ordinary cache publisher's record-mirror refresh while the
    # model is detached, so covered records follow the final literal cache.
    if class!==nothing && class.public_tags!==nothing && !isempty(class.public_tags.authority)
        identity=Dict(uid=>uid for uid in class.public_tags.node_tags)
        _dim01_reconcile_records!(model,collect(class.public_tags.authority),mesh,identity;
            runtime_parameters=class.node_parametric)
    end
    if result.transfinite_tri!==nothing
        options["Mesh.TransfiniteTri"]=Float64(result.transfinite_tri)
    end
    model.meshing.transfinite_tri=Int(options["Mesh.TransfiniteTri"])
    if extension==".geo"
        for (name,field) in (("Mesh.Algorithm",:algorithm_2d),("Mesh.Algorithm3D",:algorithm_3d),
                ("Mesh.AlgorithmSwitchOnFailure",:algorithm_switch_on_failure),
                ("Mesh.RefineSteps",:refine_steps),
                ("Mesh.CheckSurfaceNormalValidity",:check_surface_normal_validity),
                ("Mesh.CrossFieldClosestPoint",:cross_field_closest_point),
                ("Mesh.Recombine3DAll",:recombine_3d_all),
                ("Mesh.Recombine3DLevel",:recombine_3d_level),
                ("Mesh.Recombine3DConformity",:recombine_3d_conformity),
                ("Mesh.RecombineOptimizeTopology",:recombine_topology_passes),
                ("Mesh.RecombineNodeRepositioning",:recombine_node_repositioning),
                ("Mesh.RecombineMinimumQuality",:recombine_minimum_quality),
                ("Mesh.Smoothing",:native_smoothing),
                ("Mesh.MaxIterDelaunay3D",:native_max_iter_delaunay3d),
                ("Mesh.SecondOrderLinear",:second_order_linear))
            options[name]=Float64(getproperty(model.meshing,field))
        end
    end
    name=legacy ? MODEL_NAME[] : model.name
    slot=_new_slot(name);slot.file_name=String(path);slot.model=model;slot.mesh=mesh;slot.class=class
    slot.node_tag_max=max(result.mesh_node_max,mesh===nothing ? UInt64(0) :
        class===nothing || class.public_tags===nothing ? UInt64(nnodes(mesh)) :
        maximum(class.public_tags.node_tags;init=UInt64(0)))
    slot.element_tag_max=max(result.mesh_element_max,mesh===nothing ? UInt64(0) :
        class===nothing || class.public_tags===nothing ? UInt64(last(_mesh_element_offsets(mesh))) :
        maximum(class.public_tags.element_tags;init=UInt64(0)))
    if legacy
        slot.fields=FIELD_SPECS[];slot.field_tag_max=FIELD_TAG_MAX[]
        slot.background_field=BACKGROUND_FIELD[];slot.boundary_layer_fields=BOUNDARY_LAYER_FIELDS[]
        slot.node_tag_max=max(slot.node_tag_max,NODE_TAG_MAX[])
        slot.element_tag_max=max(slot.element_tag_max,ELEMENT_TAG_MAX[])
        slot.node_counter_wrapped=NODE_COUNTER_WRAPPED[];slot.element_counter_wrapped=ELEMENT_COUNTER_WRAPPED[]
        index=_current_slot_index_locked()
        index==0 || (slot.window_visibility=MODEL_SLOTS[index].window_visibility)
    end
    if result.params!==nothing
        slot.fields=Dict(tag=>_ApiField(spec.kind,copy(spec.options),copy(spec.option_order))
            for (tag,spec) in result.params.fields)
        slot.field_tag_max=maximum(keys(slot.fields);init=0)
        slot.background_field=result.params.background_field
        slot.boundary_layer_fields=copy(result.params.boundary_layer_fields)
    end
    lookup=_model_import_lookup(result.native_element_lookup_receipt,model,caller)
    views=legacy ? _SessionView[] : _model_import_views(slot,caller;sections=view_sections)
    geo_plan=geo_views===nothing ? nothing : _geo_import_view_plan(result.views,geo_views,caller)
    if geo_plan!==nothing
        for (_,view) in geo_plan.added
            for context in values(_view_data_owner(view).model_contexts)
                source=context.model_slot
                source.model===result.model && _model_import_rebind_views!([view],source,slot)
            end
        end
    end
    view_tags=Int[];next_tag=geo_plan===nothing ? VIEW_TAG_MAX[] : geo_plan.maximum
    for _ in views
        next_tag=Base.checked_add(next_tag,1)
        while haskey(SESSION_VIEWS,next_tag);next_tag=Base.checked_add(next_tag,1);end
        push!(view_tags,next_tag)
    end
    return (;result,slot,options,diagnostics,lookup,views,view_tags,next_tag,geo_plan)
end

function _model_import_rebind_views!(views,source,target)
    source===target && return nothing
    for source_view in views
        view=_view_data_owner(source_view)
        view.model_step_ranges=[_NativeViewStepRange(range.first,range.last,
            range.model_slot===source ? target : range.model_slot,range.components)
            for range in view.model_step_ranges]
        for (key,context) in view.model_contexts
            context.model_slot===source && (view.model_contexts[key]=merge(context,(model_slot=target,)))
        end
    end
    return nothing
end

function _model_import_publish!(plan;legacy=false,preserve_namespace=legacy)
    if hasproperty(plan.result,:onelab_stage)
        plan.result.onelab_stage.epoch==_ONELAB_SESSION_EPOCH[] || throw(ArgumentError(
            "ONELAB: session was reset during file preparation"))
    end
    current=_model_locked();index=_current_slot_index_locked()
    reuse=legacy || isempty(Model.model_entities(current)) &&
        isempty(_native_lookup_node_tags_locked()) && isempty(first(_native_lookup_element_bindings_locked()))
    slot=reuse && index!=0 ? MODEL_SLOTS[index] : plan.slot
    _model_import_rebind_views!(plan.views,plan.slot,slot)
    plan.geo_plan===nothing || _model_import_rebind_views!(
        (view for (_,view) in plan.geo_plan.added),plan.slot,slot)
    # All parsing, row transport, lookup validation and allocation plans are
    # complete. Existing held view slots retain their identities.
    _slot_capture_locked!()
    if slot===plan.slot
        push!(MODEL_SLOTS,slot)
    else
        for field in fieldnames(_ModelSlot);setfield!(slot,field,getfield(plan.slot,field));end
    end
    _slot_load_locked!(slot)
    NATIVE_LOOKUP_CATALOGUES[slot]=plan.lookup
    merge!(OPTIONS,plan.options)
    NATIVE_CONTEXT_LC[]=plan.result.native_context_lc
    NATIVE_CONTEXT_FORCED_BBOX[]=plan.result.native_context_forced_bbox
    plan.geo_plan===nothing || _geo_import_publish_views!(plan.geo_plan)
    for (tag,view) in zip(plan.view_tags,plan.views);SESSION_VIEWS[tag]=view;end
    VIEW_TAG_MAX[]=plan.next_tag
    NATIVE_LOOKUP_QUERY_ERRORS[]=plan.diagnostics.errors[]
    NATIVE_MSG_LAST_ERROR[]=plan.diagnostics.last_error[]
    for (kind,message,options) in plan.diagnostics.events
        _native_diagnostic_emit_locked(kind,message;options)
    end
    # `.geo` inputs record recoverable `Error   :` diagnostics on the
    # execution result instead of failing — upstream's process-global error
    # flag for file inputs accumulates them into `SESSION_INPUT_ERRORS` so
    # the CLI batch driver can report the run's true exit status. An
    # explicit `Exit 0` force-exits cleanly (upstream `Msg::Exit(n)` takes
    # `n` regardless of the flag), suppressing that file's channel.
    if hasproperty(plan.result,:exit_code) && plan.result.exit_code!==0
        append!(SESSION_INPUT_ERRORS[],plan.result.errors)
    end
    hasproperty(plan.result,:onelab_stage) && _onelab_geo_adopt_runner!(plan.result.onelab_stage)
    if hasproperty(plan.result,:geo_namespace_stage)
        _onelab_geo_adopt_namespace!(plan.result.geo_namespace_stage)
    elseif !preserve_namespace
        _parser_reset_session!()
        _ONELAB_LIVE_GEO[]=nothing
    end
    return nothing
end

const _MODEL_IMPORT_EXTENSIONS=(".geo",".msh",".pos",".unv",".mesh",".meshb",
    ".stl",".su2",".bdf",".nas",".inp",".neu",".p3d",".mail",".ir3",".diff",
    ".vtk",".wrl",".off",".obj",".ply",".ply2",".step",".stp",".igs",".iges",
    ".xao",".brep",IO._HDF_MESH_EXTENSIONS...)

function _model_import_filename(filename,caller;geo_only=false)
    filename isa AbstractString && !isempty(filename) && !occursin('\0',filename) ||
        throw(ArgumentError("$caller: filename must be a nonempty NUL-free string"))
    extension=lowercase(splitext(filename)[2])
    # Gmsh's MergeFile reads a file of any other name by its content.
    !geo_only || extension==".geo" || throw(ArgumentError(
        "$caller: supported file extensions are .geo"))
    isfile(filename) || throw(ArgumentError("$caller: missing file $filename"))
    return String(filename)
end

# Gmsh's convertOldPartitioningToNewOne applies PartitionUsingThisSplit
# to the whole model. On merge, pre-existing unpartitioned cells belong
# to partition 1, just like unmarked cells in the incoming file.
function _model_import_with_partitions(prepare)
    parts=Tuple{UInt64,Int32}[]
    plan=Base.ScopedValues.with(prepare,GeoExec._IMPORT_MSH2_PARTITIONS=>parts)
    isempty(parts) || Base.invokelatest(_model_import_msh2_partitions!,plan,parts)
    return plan
end

function _model_import_msh2_partitions!(plan,parts)
    slot=plan.slot
    class=slot.class
    class===nothing && return nothing  # a later GEO statement cleared the mesh
    tags=class.public_tags
    tags===nothing && throw(ArgumentError("MSH 2 partition import requires public element tags"))
    assignment=ones(Int32,length(tags.element_tags))
    matched=false
    for (uid,part) in parts
        row=get(tags.element_indices,uid,nothing)
        row===nothing && continue
        assignment[row]=part
        matched=true
    end
    matched || return nothing
    # Partition production reads session counters and options. Run it on
    # the detached slot under STATE_LOCK so any error precedes publication
    # of the model, views, GEO namespace, options and diagnostic state.
    previous=MODEL_SLOTS[_current_slot_index_locked()]
    _slot_capture_locked!()
    saved=copy(OPTIONS)
    split=LAST_PARTITION_SPLIT[]
    locator=LAST_MIXED_MESH_LOCATOR[]
    push!(MODEL_SLOTS,slot)
    try
        _slot_load_locked!(slot)
        NATIVE_LOOKUP_CATALOGUES[slot]=plan.lookup
        merge!(OPTIONS,plan.options)
        OPTIONS["Mesh.PartitionCreateTopology"]=1.0
        _partition(Int(maximum(assignment)),tags.element_tags,assignment)
        _slot_capture_locked!()
    finally
        delete!(NATIVE_LOOKUP_CATALOGUES,slot)
        pop!(MODEL_SLOTS)
        _slot_load_locked!(previous)
        LAST_PARTITION_SPLIT[]=split
        LAST_MIXED_MESH_LOCATOR[]=locator
        merge!(OPTIONS,saved)
    end
    return nothing
end

"""
    open(filename) -> nothing

Load a file into a new current model, reusing an empty current model.
Earlier nonempty models and their views remain available. The filename
stem supplies the model name unless GEO `SetName` overrides it. Opening
starts a new GEO namespace. Use `API.merge` to extend the current model.

Supported input extensions are case insensitive.

- GEO scripts (`.geo`) and parsed POS list views (`.pos`). POS opens an
  empty model and imports names, times, text and supported interpolation
  schemes and higher-order records.
- Native CAD geometry (`.step`, `.stp`, `.igs`, `.iges`, `.brep`, `.xao`).
  XAO associates names and physical groups with embedded or external BREP.
- Gmsh mesh (`.msh`) with public tags, entity ownership and supported
  metadata. Mesh data sections create views bound to the imported model.
  Set `Mesh.IgnorePeriodicity = 0` to read MSH 2.2 periodic links and
  `Mesh.SwitchElementTags = 1` to swap MSH 2.x physical and elementary tags.
- MED (`.med`, `.mmed`, `.omm`) and CGNS (`.cgns`) with HDF5.jl loaded.
  `Mesh.MedImportGroupsOfNodes` enables MED node groups as point elements.
- Other meshes (`.unv`, `.mesh`, `.meshb`, `.stl`, `.su2`, `.bdf`, `.nas`,
  `.inp`, `.neu`, `.p3d`, `.mail`, `.ir3`, `.diff`, `.vtk`, `.wrl`, `.off`,
  `.obj`, `.ply`, `.ply2`). UNV reads element groups, including group zero,
  unless `Mesh.ReadGroupsOfElements = 0`.

For unknown extensions, MSH and POS headers select the corresponding
readers. Other files execute as GEO scripts. With existing entities and
`Geometry.MatchGeomAndMesh = 1`, MSH input replaces the mesh on matched
entities in the current model and keeps its filename.

Failed preparation leaves models, options and views unchanged. GEO stops
at the first error for which `General.AbortOnError` is at least 2 (the default).
Earlier external actions such as `Save` and `System` cannot be rolled back.
"""
function open(filename)
    _open_with_exit(filename;abort_on_error=true)
    return nothing
end

# Convert the interpreter's stop to the public error only after unwinding
# the script. Its final options cannot tell us which errors were fatal.
function _model_import_run_geo(path,caller,last_error;kwargs...)
    try
        return _native_logged_run(()->execute_geo(path;kwargs...),last_error)
    catch err
        err isa IO._GeoImportAbort || rethrow()
        throw(ArgumentError("$caller: $(err.message)"))
    end
end

# Forward each script's own termination status to the batch driver without
# retaining a stale exit request in a caller's API session.
function _open_with_exit(filename;abort_on_error::Bool=false)
    path=_model_import_filename(filename,"API.open")
    return lock(STATE_LOCK) do
        current=_model_locked()
        # `OpenProject` begins with `Msg::ResetErrorCounter()`: errors of the
        # session so far do not make a later `set_order`, `optimize` or
        # `recombine` on the opened file return early (General.AbortOnError).
        # `merge` keeps the count, as `MergeFile` does.
        NATIVE_LOOKUP_QUERY_ERRORS[]=0;NATIVE_MSG_LAST_ERROR[]=""
        # `Geometry.MatchGeomAndMesh` — an opened `.msh` grafts onto the
        # current model's entities through the merge stage (upstream
        # `GeomMeshMatcher::match` keeps the current model, so the publish is
        # slot-reusing like `API.merge`).
        if _model_import_kind(path)==".msh" &&
                !iszero(get(OPTIONS,"Geometry.MatchGeomAndMesh",0.0)) &&
                _current_slot_index_locked()!=0 &&
                !isempty(Model.model_entities(current))
            plan=_model_merge_prepare(path)
            # The mesh match reuses the current slot, while opening a new
            # input still clears the previous GEO language namespace.
            _model_import_publish!(plan;legacy=true,preserve_namespace=false)
            return nothing
        end
        plan=_model_import_with_partitions() do
            _model_import_prepare(path,0;abort_on_error)
        end
        _model_import_publish!(plan)
        return hasproperty(plan.result,:exit_code) ? plan.result.exit_code : nothing
    end
end
