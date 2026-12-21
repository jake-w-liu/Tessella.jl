# Mesh export consumes the actual cache/record union. It never creates
# a post-processing view or changes the live model, cache, tags, or filename.
import ..IO
import ..StepExport
using ..GeoUnrolled: write_geo_unrolled

# Every option an export reads, with Gmsh 4.15.2's default. `API.write` reads
# the session table and GEO `Save`/`Print` the script's own values, both
# through `_model_export_option`, so the same model gives the same file.
const _MODEL_EXPORT_OPTIONS=Dict{String,Float64}(
    "Mesh.SaveAll"=>0.0,"Mesh.MshFileVersion"=>4.1,"Mesh.Binary"=>0.0,
    "Mesh.ScalingFactor"=>1.0,"Mesh.PreserveNumberingMsh2"=>0.0,
    "Mesh.SaveParametric"=>0.0,"Mesh.SaveTopology"=>0.0,"Mesh.UnvStrictFormat"=>1.0,
    "Mesh.PartitionTopologyFile"=>0.0,"Mesh.StlOneSolidPerSurface"=>0.0,
    "Mesh.SaveElementTagType"=>1.0,"Mesh.SaveGroupsOfElements"=>1.0,
    "Mesh.SaveGroupsOfNodes"=>0.0,"Print.X3dSurfaces"=>1.0,
    "Print.X3dEdges"=>0.0,"Print.X3dVertices"=>0.0,
    "Print.PostElementary"=>1.0,"Print.PostElement"=>0.0,"Print.PostSICN"=>0.0,
    "Print.PostSIGE"=>0.0,"Print.PostGamma"=>0.0,"Print.PostDisto"=>0.0)

# What one export serializes: the model, its actual mesh with the matching
# classification, and the options and model name of the caller (the live
# session or a running script).
struct _ModelExportState
    model::GeoModel
    mesh::Union{Nothing,Mesh,MixedMesh}
    class::Union{Nothing,_MeshClassification}
    options::Dict{String,Float64}
    name::String
    fields::Any                 # () -> (;fields,background) for `.geo_unrolled`
    option_lines::Any           # () -> changed-option statements for `.opt`
end

_model_export_option(state::_ModelExportState,key)=
    get(state.options,key,_MODEL_EXPORT_OPTIONS[key])
_model_export_flag(state::_ModelExportState,key)=!iszero(_model_export_option(state,key))
_model_export_int(state::_ModelExportState,key)=trunc(Int,_model_export_option(state,key))

function _model_export_source_tags(source,class,caller)
    source===nothing && return nothing
    if source isa MixedMesh && source.entity_data!==nothing
        data=source.entity_data
        return (nodes=data.external_node_tags,cells=reduce(vcat,data.external_element_tags;init=UInt64[]))
    end
    class!==nothing && class.public_tags!==nothing || throw(ArgumentError(
        "$caller: retained mesh metadata requires actual public UID authority"))
    return (nodes=class.public_tags.node_tags,cells=class.public_tags.element_tags)
end

function _model_export_data_sections(source,node_map,cell_map,caller)
    sections=Elements.MshDataSection[]
    source isa MixedMesh || return sections
    for section in source.data_sections
        all(index->node_map[index]>0,section.nodes) &&
        all(index->cell_map[index]>0,section.elements) || throw(ArgumentError(
            "$caller: physical selection would omit retained view-data records; use Mesh.SaveAll=1"))
        push!(sections,Elements.MshDataSection(section.name,section.strings,
            section.reals,section.header,cell_map[section.elements],
            node_map[section.nodes],section.row_nodes,section.implicit_nodes,
            section.values,section.anchor))
    end
    return sections
end

function _model_export_periodic(source,node_map,caller)
    links=Elements.MixedPeriodicLink[]
    source isa MixedMesh || return links
    for link in source.periodic_links
        all(index->node_map[index]>0,link.slave_nodes) &&
        all(index->node_map[index]>0,link.master_nodes) || throw(ArgumentError(
            "$caller: physical selection would omit periodic nodes; use Mesh.SaveAll=1"))
        push!(links,Elements.MixedPeriodicLink(link.dim,link.slave_entity,link.master_entity,
            node_map[link.slave_nodes],node_map[link.master_nodes];affine=link.affine))
    end
    return links
end

# `setPeriodic` between discrete Surfaces leaves only its node-pair history
# (no CAD relation in `model.periodic`); Gmsh writes it as a `$Periodic` link.
function _model_export_discrete_periodic!(links,model,node_tags)
    histories=model.meshing.periodic_uid_history
    isempty(histories) && return links
    positions=nothing
    for key in sort!(collect(keys(histories)))
        history=histories[key]
        key[1]==2 && history.affine!==nothing && !haskey(model.periodic,key) &&
            !haskey(model.surfaces,key[2]) && haskey(model.discrete,key) || continue
        any(link->Int(link.dim)==2 && Int(link.slave_entity)==key[2],links) && continue
        positions===nothing &&
            (positions=Dict(UInt64(uid)=>Int32(row) for (row,uid) in enumerate(node_tags)))
        slaves=Int32[];masters=Int32[]
        for pair in history.primary
            pair.slave_live && pair.master_live || continue
            s=get(positions,pair.slave,Int32(0));t=get(positions,pair.master,Int32(0))
            s>0 && t>0 || continue
            push!(slaves,s);push!(masters,t)
        end
        isempty(slaves) && continue
        push!(links,Elements.MixedPeriodicLink(2,key[2],history.master,slaves,masters;
            affine=history.affine))
    end
    return links
end

# Whether a physical selection still covers every cell and node of `complete`
# (every cell owner is selected, and each node is referenced by a cell or has a
# selected owner), so the MSH 4.1 projection is the mesh itself.
function _model_export_selects_all(complete,physical,version,all_cells)
    data=complete.entity_data
    all_cells || for (bi,block) in enumerate(complete.blocks)
        dimension=msh_dimension(block.msh);previous=Int32(-1);selected=false
        for owner in data.block_entities[bi]
            owner==previous || (previous=owner;selected=(dimension,Int(owner)) in physical)
            selected || return false
        end
    end
    referenced=falses(nnodes(complete))
    for block in complete.blocks
        for index in block.nodes
            referenced[index]=true
        end
    end
    previous=(-1,Int32(-1));selected=false
    for row in eachindex(referenced)
        referenced[row] && continue
        # MSH 2.2 keeps only referenced nodes; MSH 4.1 also the selected owners.
        version==2.2 && return false
        all_cells && continue
        owner=data.node_entities[row]
        owner==previous || (previous=owner;selected=(owner[1],Int(owner[2])) in physical)
        selected || return false
    end
    return true
end

# `writeMSH4EntityNodes` stores the parameters of nodes on curves and
# surfaces, never of points or volumes, and only with `Mesh.SaveParametric`.
function _model_export_parameters(data,save::Bool)
    parameters=Elements.NodeParameterColumn(nothing,length(data.node_parametric))
    save || return parameters
    for (row,owner) in enumerate(data.node_entities)
        owner[1] in (1,2) && (parameters[row]=data.node_parametric[row])
    end
    return parameters
end

function _model_export_mesh(state::_ModelExportState,version,save_all,caller)
    model=state.model
    source,class=_dim01_actual_cache(state.mesh,state.class;
        physical_names=Model._model_projection_physical_names(model))
    if source isa MixedMesh && !isempty(model.meshing.periodic_uid_history)
        source,class=_periodic_uid_history_source(model,source,class,caller)
    end
    complete=_native_view_writer_mesh((model=model,mesh=source,class=class),caller)
    complete.partition_data===nothing || version==4.1 || throw(ArgumentError(
        "$caller: retained partition and ghost metadata requires MSH 4.1"))
    data=complete.entity_data
    parameters=_model_export_parameters(data,_model_export_flag(state,"Mesh.SaveParametric"))
    declarations=complete.partition_data===nothing ? data.entities :
        merge(data.entities,complete.partition_data.entities)
    physical=Set(key for (key,entity) in declarations if !isempty(entity.physical_tags))
    for dim in 0:3,tag in get(model.physical,(dim,0),())
        haskey(declarations,(dim,tag)) && push!(physical,(dim,tag))
    end
    all_cells=save_all || isempty(physical)
    # Exporting every cell and node of an MSH 4.1 projection that has nothing
    # to renumber: the projection is the complete mesh itself, shared rather
    # than rebuilt (the writers only read it).
    sf=Float64(_model_export_option(state,"Mesh.ScalingFactor"))
    fast=complete.partition_data===nothing && !(version==2.2 && save_all) && sf==1.0 &&
        all(block->block isa ElementBlock && size(block.nodes,2)>0,complete.blocks) &&
        _model_export_selects_all(complete,physical,version,all_cells)
    if fast
        rows=1:nnodes(complete);blocks=complete.blocks;owners=data.block_entities
        uids=data.external_element_tags;partition=nothing
        metadata=Elements.MixedEntityData(Elements._OWNED_MIXED_ENTITY_DATA,data.entities,
            data.node_entities,parameters,data.external_node_tags,data.block_entities,
            data.external_element_tags,data.native_mesh_tags)
    else
    selections=[findall(column->all_cells ||
        (msh_dimension(block.msh),Int(data.block_entities[bi][column])) in physical,
        axes(block.nodes,2)) for (bi,block) in enumerate(complete.blocks)]
    referenced=falses(nnodes(complete))
    for (block,columns) in zip(complete.blocks,selections)
        referenced[block.nodes[:,columns]].=true
    end
    rows=version==2.2 ? findall(referenced) : findall(row->all_cells || referenced[row] ||
        (data.node_entities[row][1],Int(data.node_entities[row][2])) in physical,
        axes(complete.coords,2))
    inverse=zeros(Int32,nnodes(complete));inverse[rows]=Int32.(eachindex(rows))
    blocks=ElementBlock[];owners=Vector{Int32}[];uids=Vector{UInt64}[]
    complete_cell_uids=reduce(vcat,data.external_element_tags;init=UInt64[])
    complete_cell_map=zeros(Int32,length(complete_cell_uids));offset=0;emitted=0
    for (bi,block) in enumerate(complete.blocks)
        columns=selections[bi]
        for column in columns;emitted+=1;complete_cell_map[offset+column]=Int32(emitted);end
        offset+=size(block.nodes,2)
        isempty(columns) && continue
        weights=version==2.2 && save_all ? zeros(Int32,length(columns)) : block.tags[columns]
        push!(blocks,ElementBlock(block.msh,inverse[block.nodes[:,columns]],weights))
        push!(owners,data.block_entities[bi][columns]);push!(uids,data.external_element_tags[bi][columns])
    end
    # Native MSH2 SaveAll clears element physical associations. The detached
    # entity projection must agree with those cells while names remain present.
    export_entities=version==2.2 && save_all ? Dict(key=>Elements._native_mixed_entity(
        entity.dim,entity.tag,entity.bbox;boundaries=entity.boundaries,
        embedded_curves=entity.embedded_curves,partitions=entity.partitions,parent=entity.parent)
        for (key,entity) in data.entities) : data.entities
    metadata=Elements._native_mixed_entity_data(export_entities;
        node_entities=data.node_entities[rows],node_parametric=parameters[rows],
        external_node_tags=data.external_node_tags[rows],block_entities=owners,external_element_tags=uids)
    partition=complete.partition_data
    if partition!==nothing
        ghosts=Elements.MixedGhostElement[Elements.MixedGhostElement(
            complete_cell_map[record.element],record.partition,record.ghost_partitions)
            for record in partition.ghost_elements if complete_cell_map[record.element]>0]
        partition=Elements.MixedPartitionData(partition.num_partitions;entities=partition.entities,
            ghost_entities=partition.ghost_entities,ghost_elements=ghosts)
    end
    end
    source_tags=_model_export_source_tags(source,class,caller)
    node_map=Int32[];cell_map=Int32[]
    # The UID maps only translate retained periodic links and data sections;
    # skip building them (two Dicts over every node and cell) when none exist.
    retained=source isa MixedMesh && (!isempty(source.periodic_links) || !isempty(source.data_sections))
    if source_tags!==nothing && retained
        positions=Dict(uid=>Int32(row) for (row,uid) in enumerate(data.external_node_tags[rows]))
        cell_positions=Dict(uid=>Int32(index) for (index,uid) in enumerate(reduce(vcat,uids;init=UInt64[])))
        node_map=Int32[get(positions,uid,0) for uid in source_tags.nodes]
        cell_map=Int32[get(cell_positions,uid,0) for uid in source_tags.cells]
    end
    links=_model_export_periodic(source,node_map,caller)
    _model_export_discrete_periodic!(links,model,metadata.external_node_tags)
    declared=Set((Int(link.dim),Int(link.slave_entity)) for link in links)
    for ((dim,slave),_) in model.periodic
        dim==3 && continue
        (dim,slave) in declared || throw(ArgumentError(
            "$caller: declared periodic entity lacks an actual retained mesh link"))
    end
    sections=_model_export_data_sections(source,node_map,cell_map,caller)
    ancillary=source isa MixedMesh ? source.ancillary_sections : Elements.MshAncillarySection[]
    # `Mesh.ScalingFactor` — upstream passes it to every mesh writer, which
    # scales the serialized vertex coordinates only (CreateFile.cpp). Doing
    # it here at the shared projection reaches all formats uniformly.
    if fast
        return MixedMesh(Elements._TRUSTED_MIXED_STORAGE,complete.coords,blocks,
            complete.physical_names,metadata,owners,links,ancillary,sections,partition)
    end
    coords=complete.coords[:,rows]
    sf!=1.0 && (coords=coords.*sf)
    return MixedMesh(coords,blocks;entity_data=metadata,
        elementary_entities=owners,physical_names=complete.physical_names,
        periodic_links=links,partition_data=partition,ancillary_sections=ancillary,
        data_sections=sections)
end

# Versioned MSH filename aliases. `.msh` stays `Mesh.MshFileVersion`-driven;
# `.msh2`/`.msh22` force MSH 2.2 and `.msh4`/`.msh41` force MSH 4.1. MSH 1.x
# and 3.x never shipped writable support and MSH 4.0 is not a stable public
# dialect, so those aliases reject loudly rather than guessing a version.
const _MSH_EXTENSION_VERSIONS=Dict{String,Union{Nothing,Float64}}(
    ".msh"=>nothing,".msh2"=>2.2,".msh22"=>2.2,".msh4"=>4.1,".msh41"=>4.1)

# MixedMesh carries positive memberships only. Restore the full declaration
# order for entities in group zero just at the MSH 4.1 serialization boundary.
function _model_export_zero_groups(model)
    any(d->haskey(model.physical,(d,0)) || haskey(model.physical_names,(d,0)),0:3) ||
        return nothing
    memberships=Dict{Tuple{Int,Int},Vector{Int32}}()
    names=Dict{Tuple{Int,Int},String}()
    for dim in 0:3
        key=(dim,0)
        haskey(model.physical_names,key) && (names[key]=model.physical_names[key])
        for tag in get(model.physical,key,())
            entity=(dim,tag)
            tags=Int32[abs(g) for g in get(model.entity_physicals,entity,())]
            0 in tags || push!(tags,0)
            memberships[entity]=tags
        end
    end
    return (;memberships,names)
end

# Extensions `_model_export_file` writes besides MSH, HDF5 and STEP: the
# foreign mesh writers, Gmsh's mesh statistics view (`.pos`), the unrolled
# script and the changed options.
const _MODEL_EXPORT_EXTENSIONS=(".unv",".mesh",".meshb",".stl",".su2",".bdf",".nas",
    ".inp",".neu",".p3d",".mail",".ir3",".diff",".vtk",".off",".obj",".ply2",".dat",
    ".m",".wrl",".vrml",".key",".rad",".x3d",".celum",".pos",".geo_unrolled",".opt")

_model_export_known(extension)=haskey(_MSH_EXTENSION_VERSIONS,extension) ||
    extension in IO._HDF_MESH_EXTENSIONS || extension in StepExport.EXTENSIONS ||
    extension in _MODEL_EXPORT_EXTENSIONS

function _model_export_write(filename)
    caller="API.write"
    filename isa AbstractString && !isempty(filename) && !occursin('\0',filename) ||
        throw(ArgumentError("$caller: filename must be a nonempty NUL-free string"))
    extension=lowercase(splitext(filename)[2])
    _model_export_reject_msh(extension,caller)
    _model_export_known(extension) || throw(ArgumentError(
        "$caller: current-model export supports .msh, .msh2/.msh22, " *
        ".msh4/.msh41, .unv, .mesh, .meshb, .stl, .su2, .bdf, .nas, .inp, " *
        ".neu, .p3d, .mail, .ir3, .diff, .vtk, .off, .obj, .ply2, .dat, .m, " *
        ".wrl/.vrml, .key, .rad, .x3d, .celum, .med, .cgns, .pos, " *
        ".geo_unrolled, .opt and .step/.stp"))
    return lock(STATE_LOCK) do
        model=_model_locked()
        _model_export_file(filename,_ModelExportState(model,LAST_MESH[],LAST_MESH_CLASS[],
            OPTIONS,MODEL_NAME[],_session_unrolled_fields,_session_option_lines),caller)
    end
end

function _model_export_reject_msh(extension,caller)
    extension in (".msh1",".msh3",".msh40") && throw(ArgumentError(
        "$caller: unsupported MSH extension `$extension` (supported " *
        "aliases: .msh, .msh2/.msh22 for MSH 2.2, .msh4/.msh41 for MSH 4.1)"))
    return nothing
end

# The session's size fields as the unrolled script declares them.
_session_unrolled_fields()=(;fields=FIELD_SPECS[],background=BACKGROUND_FIELD[])

# The session options that differ from Gmsh's compiled-in defaults, as the
# statements `PrintOptions` writes into a `.opt` file.
function _session_option_lines()
    lines=String[]
    for key in sort!(collect(keys(OPTIONS)))
        family,member=split(key,'.';limit=2)
        default=get(get(IO._GEO_NUMBER_OPTION_TABLE,family,Dict{String,Float64}()),
            member,get(DEFAULT_OPTIONS,key,NaN))
        OPTIONS[key]==default || push!(lines,"$key = $(sprint(format,_GW_G16,OPTIONS[key]));")
    end
    return lines
end

# Gmsh's `GModel::writePOS` (GModelIO_POS.cpp): the `Statistics` view with one
# record per saved element, visited entity by entity, whose value columns the
# `Print.Post*` options select.
const _GW_POS_KINDS=Dict(15=>"SP",8=>"SL2",9=>"ST2",10=>"SQ2",11=>"SS2",12=>"SH2",13=>"SI2")
const _GW_POS_FAMILIES=Dict(:pnt=>"SP",:lin=>"SL",:tri=>"ST",:qua=>"SQ",:tet=>"SS",
    :hex=>"SH",:pri=>"SI",:pyr=>"SY")
function _gw_pos_kind(msh)
    kind=get(_GW_POS_KINDS,msh,nothing);kind===nothing || return kind
    spec=msh_spec(msh)
    # `MPrismN` names its order; the other high-order classes inherit the
    # linear name and list every vertex under it.
    spec.family===:pri && spec.order>2 && return "SI$(spec.order)"
    return get(_GW_POS_FAMILIES,spec.family,nothing)
end

# One quality value per element: `minSICN`, `minSIGE`, `gamma` and `minSJ`
# (`distoShapeMeasure`). Points and lines keep the values Gmsh starts from: it
# has no Jacobian basis for a point (its distortion there is uninitialized
# memory, 0 or 1) and no condition number for a line.
function _gw_pos_quality(m,index,msh,name)
    family=msh_family(msh)
    if family in (:pnt,:lin)
        name=="minSIGE" && return floatmax(Float64)
        name=="minSICN" && return family===:pnt ? 1.0 : 0.0
        name=="gamma" && return 0.0
        msh_spec(msh).order<=1 && return 1.0
    end
    return only(mesh_element_qualities(m,(index,),name))
end

function _model_export_pos(path,state::_ModelExportState,caller)
    names=String[];qualities=String[]
    elementary=_model_export_flag(state,"Print.PostElementary")
    number=_model_export_flag(state,"Print.PostElement")
    elementary && push!(names,"\"Elementary Entity\"")
    number && push!(names,"\"Element Number\"")
    for (key,title,name) in (("Print.PostSICN","SICN","minSICN"),
            ("Print.PostSIGE","SIGE","minSIGE"),("Print.PostGamma","Gamma","gamma"),
            ("Print.PostDisto","Disto","minSJ"))
        _model_export_flag(state,key) || continue
        push!(names,"\"$title\"");push!(qualities,name)
    end
    # Without a column Gmsh leaves the file it opened empty.
    isempty(names) && return _gw_open(io->nothing,path,caller)
    m=_model_export_mesh(state,4.1,_model_export_flag(state,"Mesh.SaveAll"),caller)
    m.entity_data!==nothing || throw(ArgumentError("$caller: statistics view needs classified elements"))
    v=_gmsh_writer_view(m)
    offsets=cumsum([0;[size(block.nodes,2) for block in m.blocks]])
    return _gw_open(path,caller) do io
        print(io,"View \"Statistics\" {\nT2(1.e5,30,",(1<<16)|(4<<8),"){",join(names,","),"};\n")
        for (i,entity) in enumerate(v.entities),c in v.cells[i]
            block=m.blocks[c[1]];kind=_gw_pos_kind(block.msh)
            kind===nothing && continue
            n=size(block.nodes,1);print(io,kind,'(')
            for k in 1:n,axis in 1:3
                k==1 && axis==1 || Base.write(io,UInt8(','))
                format(io,_GW_GN,m.coords[axis,block.nodes[k,c[2]]])
            end
            print(io,"){");first=true
            column(emit)=for _ in 1:n
                first || Base.write(io,UInt8(','));first=false;emit()
            end
            elementary && column(()->_gw_int(io,entity[2]))
            number && column(()->_gw_int(io,_gw_elem_tag(m,c)))
            for name in qualities
                value=_gw_pos_quality(m,offsets[c[1]]+c[2],block.msh,name)
                column(()->format(io,_GW_GN,value))
            end
            print(io,"};\n")
        end
        print(io,"};\n")
    end
end

# `Mesh.UnvStrictFormat = 0` writes the node coordinates (dataset 2411, the
# file's first) with `E` exponents instead of Fortran's `D`.
function _model_export_unv(filename,target,model;strict_format,kwargs...)
    _gmsh_write_unv(filename,target,model.physical_names;
        physical_groups=model.physical,kwargs...)
    strict_format && return nothing
    text=read(filename,String)
    stop=first(findnext("\n    -1\n",text,2))
    return _gw_open(io->print(io,replace(SubString(text,1,stop),'D'=>'E'),
        SubString(text,nextind(text,stop))),filename,"API.write")
end

# Writes one file in the format `extension` names, from the state alone:
# `API.write` and GEO `Save`/`Print` differ only in the state they pass.
function _model_export_file(filename,state::_ModelExportState,caller;
                            extension=lowercase(splitext(filename)[2]))
    model=state.model
    extension in StepExport.EXTENSIONS && return StepExport.write_step(filename,model)
    save_all=_model_export_flag(state,"Mesh.SaveAll")
    binary=_model_export_flag(state,"Mesh.Binary")
    if haskey(_MSH_EXTENSION_VERSIONS,extension)
        version=something(_MSH_EXTENSION_VERSIONS[extension],
            _model_export_option(state,"Mesh.MshFileVersion"))
        version in (2.2,4.1) || throw(ArgumentError(
            "$caller: MSH version must be 2.2 or 4.1"))
        target=_model_export_mesh(state,version,save_all,caller)
        # `Mesh.PreserveNumberingMsh2` keeps the stored element
        # numbering on MSH 2.2 output (upstream's writeMSH arm).
        preserve_numbering=_model_export_flag(state,"Mesh.PreserveNumberingMsh2")
        save_parametric=_model_export_flag(state,"Mesh.SaveParametric")
        save_topology=_model_export_flag(state,"Mesh.SaveTopology")
        if version==2.2 && (save_parametric || save_topology)
            # `$ParametricNodes` and the topology-only `$Entities` of MSH 2.2.
            IO.write_msh(filename,target;version,binary,save_parametric,save_topology,
                preserve_numbering)
        else
            Elements._write_mixed_msh(filename,target,version==4.1 ?
                _model_export_zero_groups(model) : nothing;version,binary,preserve_numbering)
        end
        # `Mesh.PartitionTopologyFile` (`-savePartTopology`): upstream
        # writes `<name>_topology.pro` beside the MSH when the model is
        # partitioned (CreateFile.cpp FORMAT_MSH branch).
        if target.partition_data!==nothing &&
                Int(target.partition_data.num_partitions)>0 &&
                _model_export_flag(state,"Mesh.PartitionTopologyFile")
            Elements.write_partitioned_topology(
                joinpath(dirname(filename),
                    splitext(basename(filename))[1]*"_topology.pro"),target)
        end
    elseif extension in IO._HDF_MESH_EXTENSIONS
        IO._write_hdf_mesh(filename,_model_export_mesh(state,4.1,save_all,caller))
    elseif extension==".pos"
        _model_export_pos(filename,state,caller)
    elseif extension==".geo_unrolled"
        fields=state.fields()
        write_geo_unrolled(filename,model;fields=fields.fields,background=fields.background)
    elseif extension==".opt"
        lines=state.option_lines()
        _gw_open(io->foreach(line->println(io,line),lines),filename,caller)
    elseif extension==".stl"
        # Gmsh's writeSTL saves the surfaces of physical groups (all of
        # them with Mesh.SaveAll or when there is no group).
        selected=_model_export_mesh(state,4.1,save_all,caller)
        mode=_model_export_int(state,"Mesh.StlOneSolidPerSurface")
        if _gmsh_writer_supported(selected) || (mode in (1,2) &&
                selected.entity_data!==nothing && all(b->haskey(_GW_RANK,msh_family(b.msh)),
                                                       selected.blocks))
            _gmsh_write_stl(filename,selected,model;mode,save_all,binary)
        elseif mode in (1,2)
            throw(ArgumentError("$caller: grouped STL needs classified triangle or quadrangle faces"))
        else
            IO.write_stl(filename,_model_export_mesh(state,4.1,true,caller);binary)
        end
    else
        # The foreign writers use the complete MSH4-style projection:
        # actual UIDs, per-cell physical tags, and block entity ownership.
        # UNV exports group datasets, while MEDIT drops group names.
        # SU2 maps physical groups to MARKER sections with
        # names; BDF carries the physical tag in each card's PID field;
        # INP emits *ELSET/*NSET sections and NEU ELEMENT GROUP/BOUNDARY
        # CONDITIONS sections carrying tags plus physical names. P3D
        # exports only structured transfinite grids upstream, which the
        # projection cannot represent, so it always rejects; MAIL emits
        # the face triangles with trailing ` 0 0 0` edge placeholders;
        # MESHB writes the same Medit records in binary keyword-coded
        # form; IR3 emits self-describing vertex-count element records
        # whose tag field follows the Mesh.SaveElementTagType semantics; DIFF
        # emits the GridFE deck (boundary-indicator node rows, top-dim
        # `Elm*` records on the physical-or-entity subdomain column); VTK
        # emits a legacy ASCII UNSTRUCTURED_GRID with a CELL_DATA
        # CellEntityIds scalar section when physicals are present.
        target=_model_export_mesh(state,4.1,save_all,caller)
        # `trunc` reproduces the `(int)` cast for a raw table write.
        tag_type=_model_export_int(state,"Mesh.SaveElementTagType")
        groups_of_elements=_model_export_int(state,"Mesh.SaveGroupsOfElements")
        groups_of_nodes=_model_export_int(state,"Mesh.SaveGroupsOfNodes")
        strict_format=_model_export_flag(state,"Mesh.UnvStrictFormat")
        if _gmsh_writer_supported(target;unv=extension==".unv") &&
                (extension in (".su2",".bdf",".nas",".unv",".mesh",".inp") ||
                 (extension==".vtk" && !binary))
            extension==".su2" ? _gmsh_write_su2(filename,target,model.physical_names) :
            extension==".unv" ? _model_export_unv(filename,target,model;
                groups_of_elements,groups_of_nodes,strict_format) :
            extension==".mesh" ? _gmsh_write_mesh(filename,target;element_tag_type=tag_type) :
            extension==".vtk" ? _gmsh_write_vtk(filename,target,state.name) :
            extension==".inp" ? _gmsh_write_inp(filename,target,model.physical_names;
                groups_of_elements,groups_of_nodes) :
                _gmsh_write_bdf(filename,target)
            return nothing
        end
        extension==".unv" ? IO.write_unv(filename,target;strict_format) :
            extension==".mesh" ? IO.write_mesh(filename,target) :
            extension==".meshb" ? IO.write_meshb(filename,target) :
            extension==".su2" ? IO.write_su2(filename,target) :
            extension==".inp" ? IO.write_inp(filename,target) :
            extension==".neu" ? IO.write_neu(filename,target) :
            extension==".p3d" ? IO.write_p3d(filename,target) :
            extension==".mail" ? IO.write_mail(filename,target) :
            extension==".ir3" ? IO.write_ir3(filename,target;
                element_tag_type=tag_type) :
            extension==".diff" ? IO.write_diff(filename,target) :
            extension==".vtk" ? IO.write_vtk(filename,target) :
            extension==".off" ? IO.write_off(filename,target) :
            extension==".obj" ? IO.write_obj(filename,target) :
            extension==".ply2" ? IO.write_ply2(filename,target) :
            extension==".dat" ? IO.write_dat(filename,target) :
            extension==".m" ? IO.write_m(filename,target;
                model_name=model.name) :
            extension in (".wrl",".vrml") ? IO.write_wrl(filename,target) :
            extension==".key" ? IO.write_key(filename,target) :
            extension==".rad" ? IO.write_rad(filename,target) :
            extension==".x3d" ? IO.write_x3d(filename,target;
                surfaces=_model_export_flag(state,"Print.X3dSurfaces"),
                edges=_model_export_flag(state,"Print.X3dEdges"),
                vertices=_model_export_flag(state,"Print.X3dVertices")) :
            extension==".celum" ? IO.write_celum(filename,target) :
                IO.write_bdf(filename,target)
    end
    return nothing
end

"""
    write(filename) -> nothing

Export the current mesh or solid geometry without changing the model, associated filename,
tags or views. Use `API.view.write(tag, filename)` to save a selected view.

`.step` and `.stp` write synchronized solids as faceted STEP geometry in
millimetres. Each solid needs one closed shell of planar faces bounded by
straight edges. Face holes are supported. Free entities and physical groups
are not exported. Mesh generation and mesh output options are unnecessary.

The extension is case insensitive. `.msh` uses `Mesh.MshFileVersion` (default
4.1). Use `.msh2` or `.msh22` to force 2.2, and `.msh4` or `.msh41` to force
4.1. `Mesh.Binary` selects binary output for MSH and STL.

Physical groups select mesh elements unless there are no memberships or
`Mesh.SaveAll` is enabled. `Mesh.ScalingFactor` scales mesh coordinates.
MSH 4.1 preserves public tags, group zero, unused nodes on selected entities
and supported periodic, partition, ghost and mesh data records. Like Gmsh, it
leaves out the parametric coordinates of the nodes; `Mesh.SaveParametric = 1`
in a GEO file and the command-line flag `-save_parametric` add them. MSH 2.2
writes referenced nodes only and clears element memberships with
`Mesh.SaveAll = 1`. It rejects partition metadata. To keep stored element
tags in place of dense numbering, set `Mesh.PreserveNumberingMsh2 = 1`.
If selection drops a retained periodic or data reference, try MSH 4.1
with `Mesh.SaveAll = 1`.

Other writers can omit element families or metadata. The following groups
of extensions select additional formats.

- `.unv`, `.mesh`, `.meshb`, `.su2`, `.bdf`, `.nas`, `.inp`, `.neu`, `.ir3`,
  `.diff`, `.dat`, `.m`, `.key`, `.rad` and legacy ASCII `.vtk`.
- `.stl`, `.mail`, `.off`, `.obj`, `.ply2`, `.wrl`, `.vrml` and `.x3d`.
  STL needs explicit surface elements to produce facets.
- MED (`.med`, `.mmed`, `.omm`) and CGNS (`.cgns`) with HDF5.jl loaded.
- `.pos` for Gmsh's mesh statistics view, `.geo_unrolled` for the model as an
  unrolled script, and `.opt` for the options that differ from their defaults.

GEO `Save` and `Print` and the command line use the same writers.

PLOT3D (`.p3d`), CELUM (`.celum`) and unsupported extensions such as
`.msh1`, `.msh3` and `.msh40` fail before writing.
"""
write(filename)=_model_export_write(filename)
