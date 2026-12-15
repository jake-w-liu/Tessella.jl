# Current-model export consumes the actual cache/record union. It never creates
# a post-processing view or changes the live model, cache, tags, or filename.
import ..IO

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

function _model_export_mesh(model,source,class,version,save_all,caller)
    source,class=_dim01_actual_cache(source,class;
        physical_names=Model._model_projection_physical_names(model))
    if source isa MixedMesh && !isempty(model.meshing.periodic_uid_history)
        source,class=_periodic_uid_history_source(model,source,class,caller)
    end
    complete=_native_view_writer_mesh((model=model,mesh=source,class=class),caller)
    complete.partition_data===nothing || version==4.1 || throw(ArgumentError(
        "$caller: retained partition and ghost metadata requires MSH 4.1"))
    data=complete.entity_data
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
    fast=complete.partition_data===nothing && !(version==2.2 && save_all) &&
        Float64(get(OPTIONS,"Mesh.ScalingFactor",1.0))==1.0 &&
        all(block->block isa ElementBlock && size(block.nodes,2)>0,complete.blocks) &&
        _model_export_selects_all(complete,physical,version,all_cells)
    if fast
        rows=1:nnodes(complete);blocks=complete.blocks;owners=data.block_entities
        uids=data.external_element_tags;metadata=data;partition=nothing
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
        node_entities=data.node_entities[rows],node_parametric=data.node_parametric[rows],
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
    sf=Float64(get(OPTIONS,"Mesh.ScalingFactor",1.0))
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

function _model_export_write(filename)
    caller="API.write"
    filename isa AbstractString && !isempty(filename) && !occursin('\0',filename) ||
        throw(ArgumentError("$caller: filename must be a nonempty NUL-free string"))
    extension=lowercase(splitext(filename)[2])
    if extension in (".msh1",".msh3",".msh40")
        throw(ArgumentError(
            "$caller: unsupported MSH extension `$extension` (supported " *
            "aliases: .msh, .msh2/.msh22 for MSH 2.2, .msh4/.msh41 for MSH 4.1)"))
    end
    (haskey(_MSH_EXTENSION_VERSIONS,extension) ||
        extension in (".unv",".mesh",".meshb",".stl",".su2",".bdf",".nas",
                      ".inp",".neu",".p3d",".mail",".ir3",".diff",".vtk",
                      ".off",".obj",".ply2",".dat",".m",".wrl",".vrml",".key",
                      ".rad",".x3d",".celum")) || throw(ArgumentError(
        "$caller: current-model export supports .msh, .msh2/.msh22, " *
        ".msh4/.msh41, .unv, .mesh, .meshb, .stl, .su2, .bdf, .nas, .inp, " *
        ".neu, .p3d, .mail, .ir3, .diff, .vtk, .off, .obj, .ply2, .dat, .m, " *
        ".wrl/.vrml, .key, .rad, .x3d and .celum"))
    return lock(STATE_LOCK) do
        model=_model_locked()
        save_all=!iszero(get(OPTIONS,"Mesh.SaveAll",0.0))
        if haskey(_MSH_EXTENSION_VERSIONS,extension)
            version=something(_MSH_EXTENSION_VERSIONS[extension],
                get(OPTIONS,"Mesh.MshFileVersion",4.1))
            version in (2.2,4.1) || throw(ArgumentError(
                "$caller: MSH version must be 2.2 or 4.1"))
            target=_model_export_mesh(model,LAST_MESH[],LAST_MESH_CLASS[],version,
                save_all,caller)
            zero_groups=version==4.1 ? _model_export_zero_groups(model) : nothing
            Elements._write_mixed_msh(filename,target,zero_groups;version,
                binary=!iszero(get(OPTIONS,"Mesh.Binary",0.0)),
                # `Mesh.PreserveNumberingMsh2` keeps the stored element
                # numbering on MSH 2.2 output (upstream's writeMSH arm).
                preserve_numbering=!iszero(get(OPTIONS,
                    "Mesh.PreserveNumberingMsh2",0.0)))
            # `Mesh.PartitionTopologyFile` (`-savePartTopology`): upstream
            # writes `<name>_topology.pro` beside the MSH when the model is
            # partitioned (CreateFile.cpp FORMAT_MSH branch).
            if target.partition_data!==nothing &&
                    Int(target.partition_data.num_partitions)>0 &&
                    !iszero(get(OPTIONS,"Mesh.PartitionTopologyFile",0.0))
                Elements.write_partitioned_topology(
                    joinpath(dirname(filename),
                        splitext(basename(filename))[1]*"_topology.pro"),target)
            end
        elseif extension==".stl"
            # Gmsh's writeSTL saves the surfaces of physical groups (all of
            # them with Mesh.SaveAll or when there is no group).
            selected=_model_export_mesh(model,LAST_MESH[],LAST_MESH_CLASS[],4.1,
                save_all,caller)
            if _gmsh_writer_supported(selected) && iszero(get(OPTIONS,"Mesh.StlOneSolidPerSurface",0.0))
                _gmsh_write_stl(filename,selected;binary=!iszero(get(OPTIONS,"Mesh.Binary",0.0)))
            else
                target=_model_export_mesh(model,LAST_MESH[],LAST_MESH_CLASS[],4.1,
                    true,caller)
                IO.write_stl(filename,target;binary=!iszero(get(OPTIONS,"Mesh.Binary",0.0)))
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
            target=_model_export_mesh(model,LAST_MESH[],LAST_MESH_CLASS[],4.1,
                save_all,caller)
            # `Mesh.SaveElementTagType` is not a session-tracked option, so
            # the upstream default (1: elementary tag) applies; read it
            # anyway in case the table grows the key. `trunc` reproduces
            # the `(int)` cast for a raw table write.
            tag_type=trunc(Int,get(OPTIONS,"Mesh.SaveElementTagType",1.0))
            if _gmsh_writer_supported(target;unv=extension==".unv") &&
                    (extension in (".su2",".bdf",".nas",".unv",".mesh",".inp") ||
                     (extension==".vtk" && iszero(get(OPTIONS,"Mesh.Binary",0.0))))
                extension==".su2" ? _gmsh_write_su2(filename,target,model.physical_names) :
                extension==".unv" ? _gmsh_write_unv(filename,target,model.physical_names;
                    physical_groups=model.physical,
                    groups_of_elements=trunc(Int,get(OPTIONS,"Mesh.SaveGroupsOfElements",1.0)),
                    groups_of_nodes=trunc(Int,get(OPTIONS,"Mesh.SaveGroupsOfNodes",0.0))) :
                extension==".mesh" ? _gmsh_write_mesh(filename,target;element_tag_type=tag_type) :
                extension==".vtk" ? _gmsh_write_vtk(filename,target,MODEL_NAME[]) :
                extension==".inp" ? _gmsh_write_inp(filename,target,model.physical_names;
                    groups_of_elements=trunc(Int,get(OPTIONS,"Mesh.SaveGroupsOfElements",1.0)),
                    groups_of_nodes=trunc(Int,get(OPTIONS,"Mesh.SaveGroupsOfNodes",0.0))) :
                    _gmsh_write_bdf(filename,target)
                return nothing
            end
            extension==".unv" ? IO.write_unv(filename,target) :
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
                    surfaces=!iszero(get(OPTIONS,"Print.X3dSurfaces",1.0)),
                    edges=!iszero(get(OPTIONS,"Print.X3dEdges",0.0)),
                    vertices=!iszero(get(OPTIONS,"Print.X3dVertices",0.0))) :
                extension==".celum" ? IO.write_celum(filename,target) :
                    IO.write_bdf(filename,target)
        end
        return nothing
    end
end

"""
    write(filename)

Write the current model's actual mesh to a `.msh`, `.msh2`, `.msh22`, `.msh4`,
`.msh41`, `.stl`, `.unv`, `.mesh`, `.meshb`, `.su2`, `.bdf`, `.nas`, `.inp`,
`.neu`, `.p3d`, `.mail`, `.ir3`, `.diff` or `.vtk` file. `.msh` uses `Mesh.MshFileVersion`
to select 2.2 or 4.1 while the versioned aliases force the corresponding
dialect; `.msh1`, `.msh3` and `.msh40` reject. `Mesh.Binary` selects the
encoding, and `Mesh.SaveAll`
controls physical selection for MSH and the foreign formats. `.stl` writes
ASCII or binary surface facets according to `Mesh.Binary`
(quads split on the first-third vertex diagonal) and
rejects volume elements; MSH4 preserves actual UIDs and retained periodic,
partition, ghost, and data metadata. MSH4 retains an explicit physical group
zero. MSH2 uses dense numbering and treats zero as unassigned.
`.unv` emits I-DEAS node and element datasets 2411 and 2412. By default
dataset 2477 records element membership in all physical groups, including
group zero. `Mesh.SaveGroupsOfElements` and `Mesh.SaveGroupsOfNodes` select
the element and node groups to write.
`.mesh` emits INRIA/Medit sections with `ref` carrying the physical tag (or
entity tag when no physical tag is set); `.meshb` emits the same sections in
the libMeshb binary (GMF keyword) encoding; `.su2` emits NDIME/NPOIN/NELEM with
physical groups as named MARKER sections; `.bdf`/`.nas` emit Nastran
GRID and element cards with the physical tag in the property-id field; `.inp`
emits Abaqus `*NODE`/`*ELEMENT` blocks plus `*ELSET`/`*NSET` physical
sections (entity sets use the `Volume|Surface|Line|Point<tag>` convention);
`.neu` emits a Gambit neutral deck with `ELEMENT GROUP` sections per top-dim
physical tag and `BOUNDARY CONDITIONS` sections resolved from dim-1 physical
cells; `.mail` emits the CEA triangulation deck (` nv nt` header,
`%19.10E` vertex rows, dense index triples and ` 0 0 0` edge placeholders)
keeping only triangle cells; `.ir3` emits the Iridium deck (`33` format
line, `numVertices num2D num3D` header, `%.16g` vertex rows and
self-describing `num tag numVert` records with per-dimension numbering)
whose tag field carries the elementary entity tag (the upstream
`Mesh.SaveElementTagType` default; `IO.write_ir3` also honors values 1–3);
`.diff` emits the Diffpack/GridFE deck (counted banner, `[k]`-tagged node
rows, top-dimension `Elm*` records whose subdomain column is each entity's
physical tag set — one record per membership — or the entity tag when no
physical groups exist);
`.vtk` emits a legacy ASCII unstructured grid
(`POINTS`/`CELLS`/`CELL_TYPES`, physical tags as a `CellEntityIds` scalar
section when present) with the lattice-verified VTK node orderings the
model-view writer uses; `.p3d` writes only
entities with structured transfinite grids upstream, so every export
rejects with "no structured grids to save". The foreign formats retain
neither partitions, periodic links nor data
sections. `.unv`, `.su2`, `.inp` and `.neu` retain physical names.
Unsupported metadata/format combinations reject before replacing the target.
The model, mesh cache, views, counters, and model filename remain unchanged.
"""
write(filename)=_model_export_write(filename)
