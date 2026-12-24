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
    "Mesh.PartitionTopologyFile"=>0.0,"Mesh.PartitionSplitMeshFiles"=>0.0,
    "Mesh.StlOneSolidPerSurface"=>0.0,
    "Mesh.SaveElementTagType"=>1.0,"Mesh.SaveGroupsOfElements"=>1.0,
    "Mesh.SaveGroupsOfNodes"=>0.0,"Mesh.BdfFieldFormat"=>1.0,
    "Geometry.OldRuledSurface"=>0.0,"Geometry.OCCBrepFormatVersion"=>1.0,
    "Geometry.OCCExportOnlyVisible"=>0.0,"Print.X3dSurfaces"=>1.0,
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
    fields::Any                 # () -> the keywords of `write_geo_unrolled`
    option_lines::Any           # () -> changed-option statements for `.opt`
    text::Any                   # (family,member) -> the value of a string option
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

# `Mesh.HighOrderSavePeriodic` = 0 leaves out the pairs of middle nodes. A relation
# that came with a file keeps all pairs.
function _model_export_corner_pairs!(links,model,blocks,count)
    isempty(links) && return links
    iszero(OPTIONS["Mesh.HighOrderSavePeriodic"]) || return links
    corner=_mesh_primary_node_mask(blocks,count)
    all(corner) && return links
    return map!(links,links) do link
        haskey(model.periodic,(Int(link.dim),Int(link.slave_entity))) || return link
        keep=corner[link.slave_nodes]
        Elements.MixedPeriodicLink(link.dim,link.slave_entity,link.master_entity,
            link.slave_nodes[keep],link.master_nodes[keep];affine=link.affine)
    end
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

# `geometry`: with the geometry of the discrete entities and the attributes of
# the model, for an MSH file.
function _model_export_mesh(state::_ModelExportState,version,save_all,caller;geometry=false)
    model=state.model
    source,class=_dim01_actual_cache(state.mesh,state.class;
        physical_names=Model._model_projection_physical_names(model))
    if source isa MixedMesh && !isempty(model.meshing.periodic_uid_history)
        source,class=_periodic_uid_history_source(model,source,class,caller)
    end
    complete=_native_view_writer_mesh((model=model,mesh=source,class=class),caller)
    data=complete.entity_data
    parameters=_model_export_parameters(data,_model_export_flag(state,"Mesh.SaveParametric"))
    declarations=complete.partition_data===nothing ? data.entities :
        merge(data.entities,complete.partition_data.entities)
    physical=Set(key for (key,entity) in declarations if !isempty(entity.physical_tags))
    for dim in 0:3,tag in get(model.physical,(dim,0),())
        haskey(declarations,(dim,tag)) && push!(physical,(dim,tag))
    end
    all_cells=save_all || isempty(physical)
    # Exporting every cell and node of a projection that has nothing to
    # renumber: the projection is the complete mesh itself, shared rather
    # than rebuilt (the writers only read it).
    sf=Float64(_model_export_option(state,"Mesh.ScalingFactor"))
    fast=complete.partition_data===nothing && sf==1.0 &&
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
        push!(blocks,ElementBlock(block.msh,inverse[block.nodes[:,columns]],block.tags[columns]))
        push!(owners,data.block_entities[bi][columns]);push!(uids,data.external_element_tags[bi][columns])
    end
    metadata=Elements._native_mixed_entity_data(data.entities;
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
    _model_export_corner_pairs!(links,model,blocks,length(rows))
    _model_export_discrete_periodic!(links,model,metadata.external_node_tags)
    declared=Set((Int(link.dim),Int(link.slave_entity)) for link in links)
    for ((dim,slave),_) in model.periodic
        dim==3 && continue
        (dim,slave) in declared || throw(ArgumentError(
            "$caller: declared periodic entity lacks an actual retained mesh link"))
    end
    sections=_model_export_data_sections(source,node_map,cell_map,caller)
    ancillary=source isa MixedMesh ? source.ancillary_sections : Elements.MshAncillarySection[]
    parametrizations=geometry && version==4.1 ? Model._model_parametrizations(model) : nothing
    parametrizations===nothing || (ancillary=vcat(ancillary,
        Elements._parametrizations_section(parametrizations,false)))
    geometry && (ancillary=vcat(ancillary,Elements.MshAncillarySection[
        Elements._attribute_section(name,model_attribute(model,name),caller)
        for name in model_attribute_names(model)]))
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

# Whether a group of the model holds an entity reversed.
_model_has_reversed_member(model)=
    any(groups->any(<(0),groups),values(model.entity_physicals))

# The meshes of a session carry positive groups in increasing order. Where the
# model holds an entity reversed, MSH files have the groups as the model has
# them: in the order of their declaration and with a minus for a reversed
# entity. Group zero is listed in any case.
function _model_export_group_lists(model)
    memberships=Dict{Tuple{Int,Int},Vector{Int32}}()
    names=Dict{Tuple{Int,Int},String}()
    if _model_has_reversed_member(model)
        for (entity,groups) in model.entity_physicals
            isempty(groups) || (first(groups)>0 && issorted(groups)) ||
                (memberships[entity]=groups)
        end
    end
    for dim in 0:3
        key=(dim,0)
        haskey(model.physical_names,key) && (names[key]=model.physical_names[key])
        for tag in get(model.physical,key,())
            entity=(dim,tag)
            tags=Int32.(get(model.entity_physicals,entity,Int[]))
            0 in tags || push!(tags,0)
            memberships[entity]=tags
        end
    end
    isempty(memberships) && isempty(names) && return nothing
    return (;memberships,names)
end

# Extensions `_model_export_file` writes besides MSH, HDF5 and CAD files: the
# foreign mesh writers, Gmsh's mesh statistics view (`.pos`), the unrolled
# script and the changed options.
const _MODEL_EXPORT_EXTENSIONS=(".unv",".mesh",".meshb",".stl",".su2",".bdf",".nas",
    ".inp",".neu",".p3d",".mail",".ir3",".diff",".vtk",".off",".obj",".ply2",".dat",
    ".m",".wrl",".vrml",".key",".rad",".x3d",".celum",".pos",".geo_unrolled",".opt")

_model_export_known(extension)=haskey(_MSH_EXTENSION_VERSIONS,extension) ||
    extension in IO._HDF_MESH_EXTENSIONS || extension in StepExport.EXTENSIONS ||
    extension in _MODEL_EXPORT_EXTENSIONS

function _model_export_write(filename;extension=nothing)
    caller="API.write"
    filename isa AbstractString && !isempty(filename) && !occursin('\0',filename) ||
        throw(ArgumentError("$caller: filename must be a nonempty NUL-free string"))
    extension===nothing && (extension=lowercase(splitext(filename)[2]))
    _model_export_reject_msh(extension,caller)
    _model_export_known(extension) || throw(ArgumentError(
        "$caller: current-model export supports .msh, .msh2/.msh22, " *
        ".msh4/.msh41, .unv, .mesh, .meshb, .stl, .su2, .bdf, .nas, .inp, " *
        ".neu, .p3d, .mail, .ir3, .diff, .vtk, .off, .obj, .ply2, .dat, .m, " *
        ".wrl/.vrml, .key, .rad, .x3d, .celum, .med, .cgns, .pos, " *
        ".geo_unrolled, .opt, .brep, .xao and .step/.stp"))
    return _session_call() do
        model=_model_locked()
        _model_export_file(filename,_ModelExportState(model,LAST_MESH[],LAST_MESH_CLASS[],
            OPTIONS,MODEL_NAME[],_session_unrolled_options,_session_option_lines,
            _session_text_option),caller;extension)
    end
end

function _model_export_reject_msh(extension,caller)
    extension in (".msh1",".msh3",".msh40") && throw(ArgumentError(
        "$caller: unsupported MSH extension `$extension` (supported " *
        "aliases: .msh, .msh2/.msh22 for MSH 2.2, .msh4/.msh41 for MSH 4.1)"))
    return nothing
end

# The session's size fields and options for an unrolled script.
_session_unrolled_options()=(;fields=FIELD_SPECS[],background=BACKGROUND_FIELD[],
    labels=!iszero(OPTIONS["Print.GeoLabels"]),
    only_physicals=!iszero(OPTIONS["Print.GeoOnlyPhysicals"]))
_session_text_option(family,member)=option_string(family*"."*member)

_session_option_lines()=GeoExec._changed_option_lines(length(SESSION_VIEWS)) do kind,family,index,member
    name=family=="View" ? "View[$index].$member" : "$family.$member"
    return kind===:string ? option_string(name) : kind===:number ? option(name) : option_color(name)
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

# Writes one file in the format `extension` names, from the state alone:
# `API.write` and GEO `Save`/`Print` differ only in the state they pass.
function _model_export_file(filename,state::_ModelExportState,caller;
                            extension=lowercase(splitext(filename)[2]))
    model=state.model
    extension in StepExport.EXTENSIONS && return StepExport.write_shapes(filename,model,extension;
        name=state.name,header=member->state.text("Geometry",member),
        version=_model_export_int(state,"Geometry.OCCBrepFormatVersion"),
        only_visible=_model_export_flag(state,"Geometry.OCCExportOnlyVisible"))
    save_all=_model_export_flag(state,"Mesh.SaveAll")
    binary=_model_export_flag(state,"Mesh.Binary")
    if haskey(_MSH_EXTENSION_VERSIONS,extension)
        version=something(_MSH_EXTENSION_VERSIONS[extension],
            _model_export_option(state,"Mesh.MshFileVersion"))
        version in (2.2,4.1) || throw(ArgumentError(
            "$caller: MSH version must be 2.2 or 4.1"))
        target=_model_export_mesh(state,version,save_all,caller;geometry=true)
        # `Mesh.PreserveNumberingMsh2`, `Mesh.SaveParametric` and
        # `Mesh.SaveTopology` change MSH 2.2 files only: an MSH 4.1 file always
        # has the tags and the entities, and `target` the parameters it writes.
        _write_model_msh(filename,target,model,_model_export_group_lists(model);
            version,binary,split=_model_export_flag(state,"Mesh.PartitionSplitMeshFiles"),
            labels=_model_export_labels(state,target),ungrouped=save_all,
            preserve_numbering=_model_export_flag(state,"Mesh.PreserveNumberingMsh2"),
            parametric=_model_export_flag(state,"Mesh.SaveParametric"),
            topology=_model_export_flag(state,"Mesh.SaveTopology"))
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
        write_geo_unrolled(filename,model;state.fields()...)
    elseif extension==".opt"
        lines=state.option_lines()
        _gw_open(io->foreach(line->println(io,line),lines),filename,caller)
    elseif extension==".stl"
        # Gmsh's writeSTL saves the surfaces of physical groups (all of
        # them with Mesh.SaveAll or when there is no group).
        selected=_model_export_mesh(state,4.1,save_all,caller)
        mode=_model_export_int(state,"Mesh.StlOneSolidPerSurface")
        if _gmsh_writer_supported(selected,extension)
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
        # CONDITIONS sections carrying tags plus physical names. MAIL emits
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
        group_lists=_model_export_group_lists(model)
        if extension in (".su2",".bdf",".nas",".unv",".mesh",".inp",".vtk",".wrl",".vrml",
                ".dat",".celum",".p3d") && _gmsh_writer_supported(target,extension)
            names=model.physical_names;memberships=model.entity_physicals
            extension==".su2" ? _gmsh_write_su2(filename,target,names,memberships) :
            extension==".unv" ? _gmsh_write_unv(filename,target,names,memberships;
                groups_of_elements,groups_of_nodes,strict_format) :
            extension==".mesh" ? _gmsh_write_mesh(filename,target,memberships;
                element_tag_type=tag_type) :
            extension==".vtk" ? _gmsh_write_vtk(filename,target,state.name,memberships) :
            extension in (".wrl",".vrml") ? _gmsh_write_wrl(filename,target,memberships;save_all) :
            extension==".dat" ? _gmsh_write_dat(filename,target,names,memberships;groups_of_nodes) :
            extension==".p3d" ? _gmsh_write_p3d(filename,save_all ? target :
                _model_export_mesh(state,4.1,true,caller),model,memberships;save_all) :
            extension==".celum" ? _gmsh_write_celum(filename,target,model;
                old_ruled_surface=_model_export_flag(state,"Geometry.OldRuledSurface")) :
            extension==".inp" ? _gmsh_write_inp(filename,target,names,memberships;
                groups_of_elements,groups_of_nodes,
                complete=()->_model_export_mesh(state,4.1,true,caller)) :
                _gmsh_write_bdf(filename,target,memberships;element_tag_type=tag_type,
                    field_format=_model_export_int(state,"Mesh.BdfFieldFormat"))
            return nothing
        end
        extension==".unv" ? IO.write_unv(filename,target;strict_format) :
            extension==".mesh" ? IO.write_mesh(filename,target) :
            extension==".meshb" ? IO.write_meshb(filename,target) :
            extension==".su2" ? IO.write_su2(filename,target) :
            extension==".inp" ? IO.write_inp(filename,target) :
            extension==".neu" ? IO.write_neu(filename,target;group_lists) :
            extension==".p3d" ? IO.write_p3d(filename,target) :
            extension==".mail" ? IO.write_mail(filename,target) :
            extension==".ir3" ? IO.write_ir3(filename,target;
                element_tag_type=tag_type,group_lists) :
            extension==".diff" ? IO.write_diff(filename,target;group_lists) :
            extension==".vtk" ? IO.write_vtk(filename,target) :
            extension==".off" ? IO.write_off(filename,target) :
            extension==".obj" ? IO.write_obj(filename,target) :
            extension==".ply2" ? IO.write_ply2(filename,target) :
            extension==".dat" ? IO.write_dat(filename,target) :
            extension==".m" ? IO.write_m(filename,target;
                model_name=model.name,group_lists,save_all) :
            extension in (".wrl",".vrml") ? IO.write_wrl(filename,target) :
            extension==".key" ? IO.write_key(filename,target;groups_of_nodes,group_lists,
                ungrouped_lines=false) :
            extension==".rad" ? IO.write_rad(filename,target;groups_of_nodes,group_lists,
                ungrouped_lines=false) :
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

`.brep`, `.xao`, `.step` and `.stp` write the OpenCASCADE shapes of the model
with their exact curves and surfaces: the volumes, and the faces, curves and
points that belong to nothing else. `Geometry.OCCBrepFormatVersion` selects
the BREP format 1, 2 or 3, and an XAO file also has the names, mesh sizes and
physical groups of the entities. With `Geometry.OCCExportOnlyVisible = 1`
hidden entities stay out. STEP files are in millimetres. A model of the
built-in kernel can be written as STEP if its volumes have planar faces and
straight edges.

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
`Mesh.SaveAll = 1`. Otherwise it repeats an element for each group of its
entity, with reversed nodes where the group holds the entity reversed. The
elements of a partitioned mesh name their partition and the partitions with a
ghost copy of them; elements between partitions are left out. To keep stored
element and node tags in place of dense numbering, set
`Mesh.PreserveNumberingMsh2 = 1`. With `Mesh.PartitionSplitMeshFiles = 1` a
partitioned mesh is written to one MSH file `<name>_<part>.msh` for each part.
If selection drops a retained periodic or data reference, try MSH 4.1
with `Mesh.SaveAll = 1`.

Other writers can omit element families or metadata. The following groups
of extensions select additional formats.

- `.unv`, `.mesh`, `.meshb`, `.su2`, `.bdf`, `.nas`, `.inp`, `.neu`, `.ir3`,
  `.diff`, `.dat`, `.m`, `.key`, `.rad` and legacy ASCII `.vtk`.
  `Mesh.SaveGroupsOfNodes` adds the physical groups to `.key` and `.rad`:
  2 their elements, 1 their nodes, 3 both.
- `.stl`, `.mail`, `.off`, `.obj`, `.ply2`, `.wrl`, `.vrml` and `.x3d`.
  STL needs explicit surface elements to produce facets.
- MED (`.med`, `.mmed`, `.omm`) and CGNS (`.cgns`) with HDF5.jl loaded.
- `.pos` for Gmsh's mesh statistics view, `.geo_unrolled` for the model as an
  unrolled script, and `.opt` for the options that differ from their defaults.
  The script of a model with OpenCASCADE shapes only loads them from an XAO
  file, `<filename>.xao`, that is written beside it.

GEO `Save` and `Print` and the command line use the same writers.

CELUM (`.celum`) writes the triangles to `<name>.celum_f` and their nodes with
normals and curvatures to `<name>.celum_s`. PLOT3D (`.p3d`) has the structured
grids of transfinite Surfaces and Volumes. Unsupported extensions such as
`.msh1`, `.msh3` and `.msh40` fail before writing.
"""
write(filename)=_model_export_write(filename)
