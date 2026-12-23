# GModel's default optimizer visits complete regions. niter and dimTags do
# not select work for these three method aliases; force admits discrete CAD.
function _native_optimize_selection(dim_tags,caller)
    (dim_tags isa AbstractVector || dim_tags isa Tuple) || throw(ArgumentError(
        "$caller: dim_tags must be a vector or tuple"))
    result=Tuple{Int,Int}[]
    for pair in dim_tags
        (pair isa Tuple || pair isa AbstractVector) && length(pair)==2 ||
            throw(ArgumentError("$caller: each dim_tags entry must contain two integers"))
        push!(result,(_mesh_query_integer(pair[1],caller,"dimension"),
                     _mesh_query_integer(pair[2],caller,"entity tag")))
    end
    return result
end

function _native_optimize_fully_discrete(m,region)
    # A part of a Volume is of the type "Partition volume" and is optimized.
    receipt=get(m.meshing.imported_entities,(3,region),nothing)
    receipt!==nothing && startswith(receipt.kind,"Partition ") && return false
    record=get(m.discrete,(3,region),nothing)
    record!==nothing && !record.geometry_parametrized || return false
    for (dimension,face) in record.boundary
        dimension==2 || continue
        surface=get(m.discrete,(2,abs(face)),nothing)
        surface!==nothing && !surface.geometry_parametrized || return false
        for (curve_dimension,curve) in surface.boundary
            curve_dimension==1 || continue
            edge=get(m.discrete,(1,abs(curve)),nothing)
            edge!==nothing && !Model._model_discrete_curve_parametrized(edge) || return false
        end
    end
    return true
end

function _native_optimize_region_skipped(m,region,force)
    !force && _native_optimize_fully_discrete(m,region) && return true
    haskey(m.meshing.transfinite_volumes,region) && return true
    sweep=get(m.meshing.extrude,(3,region),nothing)
    source=get(m.meshing.extrude_sources,(3,region),nothing)
    return sweep!==nothing && !isempty(sweep.layers) && source!==nothing && source[1]==2
end

function _native_optimize_volumes_positive!(assembly)
    for cell in assembly.cells
        cell.owner[1]==3 || continue
        family=msh_spec(cell.msh).family
        slots=family===:tet || family===:pri ? (1,2,3,4) :
              family===:hex || family===:pyr ? (1,2,4,5) : nothing
        slots===nothing && continue
        points=ntuple(i->assembly.nodes[cell.nodes[slots[i]]].point,4)
        # orient3 is the exact sign of the negative edge determinant.
        orient3(points...)>0 &&
            _record_reverse_connectivity!(Int32(cell.msh),cell.nodes)
    end
    return nothing
end

function _native_optimize_embedded(m,region,cells,positions)
    faces=Set{NTuple{3,Int32}}()
    edges=Set{Tuple{Int32,Int32}}()
    embedded=Set((dimension,Int32(tag))
        for (dimension,tag) in get(m.embeds,(3,region),NTuple{2,Int}[]))
    isempty(embedded) && return faces,edges
    for cell in cells
        cell.owner in embedded || continue
        family=msh_spec(cell.msh).family
        if family===:lin
            first=get(positions,cell.nodes[1],Int32(0))
            last=get(positions,cell.nodes[2],Int32(0))
            first!=0 && last!=0 && push!(edges,first<last ? (first,last) : (last,first))
        elseif family===:tri
            nodes=ntuple(i->get(positions,cell.nodes[i],Int32(0)),3)
            all(!iszero,nodes) && push!(faces,Tuple(sort(collect(nodes))))
        end
    end
    return faces,edges
end

# Retired vertices of a Region NETGEN re-meshed: this owner is passed to the
# finish as discarded, so the rows vanish without renumbering the others.
const _NATIVE_NETGEN_RETIRED=(-1,Int32(0))

# optimizeMeshGRegionNetgen: buildNetgenStructure (boundary vertices of the
# Region's faces sorted by number, then the Region's vertices, boundary
# triangles face by face, the tetrahedra), NETGEN, deMeshGRegion and
# TransferVolumeMesh (new vertices and tetrahedra with new numbers).
function _native_netgen_region!(assembly,m,region,cells;keep_old=false)
    owner=(3,Int32(region))
    # a discrete Volume, such as a part of a partitioned one, may store no topology
    faces=isempty(get(m.volumes,region,())) ? Int[] :
        Int[abs(face) for (_,face) in Model.model_boundary(m,[(3,region)],false,false)]
    if isempty(faces)
        # No stored topology: the Surfaces that carry a boundary face of the
        # Region's tetrahedra, in tag order.
        bounding=Set{NTuple{3,Int32}}()
        for cell in cells,face in ((1,2,3),(1,2,4),(1,3,4),(2,3,4))
            key=Tuple(sort!(Int32[cell.nodes[face[1]],cell.nodes[face[2]],cell.nodes[face[3]]]))
            key in bounding ? delete!(bounding,key) : push!(bounding,key)
        end
        found=Set{Int}()
        for cell in assembly.cells
            cell.owner[1]==2 && msh_spec(cell.msh).family===:tri || continue
            key=Tuple(sort!(Int32[cell.nodes[1],cell.nodes[2],cell.nodes[3]]))
            key in bounding && push!(found,Int(cell.owner[2]))
        end
        append!(faces,sort!(collect(found)))
    end
    index=zeros(Int32,length(assembly.nodes))
    triangles_by_face=Dict{Int,Vector{NTuple{3,Int32}}}()
    for face in faces
        triangles_by_face[face]=NTuple{3,Int32}[]
    end
    for cell in assembly.cells
        cell.owner[1]==2 || continue
        list=get(triangles_by_face,Int(cell.owner[2]),nothing)
        list===nothing && continue
        msh_spec(cell.msh).family===:tri || continue
        push!(list,(cell.nodes[1],cell.nodes[2],cell.nodes[3]))
    end
    boundary=Int32[]
    for face in faces,t in triangles_by_face[face],q in t
        if index[q]==0
            index[q]=Int32(-1);push!(boundary,q)
        end
    end
    sort!(boundary;by=q->assembly.nodes[q].tag)
    points=NTuple{3,Float64}[]
    for q in boundary
        push!(points,assembly.nodes[q].point);index[q]=Int32(length(points))
    end
    nb=length(points)
    volume=Int32[]
    for q in eachindex(assembly.nodes)
        assembly.nodes[q].owner==owner || continue
        index[q]==0 || continue
        push!(volume,Int32(q))
        push!(points,assembly.nodes[q].point);index[q]=Int32(length(points))
    end
    triangles=NTuple{3,Int32}[]
    for face in faces,t in triangles_by_face[face]
        push!(triangles,(index[t[1]],index[t[2]],index[t[3]]))
    end
    tets=NTuple{4,Int32}[]
    for cell in cells
        t=(index[cell.nodes[1]],index[cell.nodes[2]],index[cell.nodes[3]],index[cell.nodes[4]])
        # A vertex embedded in the Region is not given to NETGEN; Gmsh's result
        # is then undefined, so the Region is left as it is.
        all(>(0),t) || return cells
        push!(tets,t)
    end
    new_points,out=Model._netgen_optimize_region(points,nb,triangles,tets)
    # deMeshGRegion leaves a fully discrete Region's mesh in place (a forced
    # pass): the old vertices and tetrahedra stay and NETGEN's are added.
    keep_old && (volume=Int32[])
    for q in volume
        node=assembly.nodes[q]
        assembly.nodes[q]=_Dim01Node(node.tag,node.point,_NATIVE_NETGEN_RETIRED,node.parameter)
    end
    first=length(assembly.nodes)
    for p in new_points
        assembly.node_max+=UInt64(1)
        push!(assembly.nodes,_Dim01Node(assembly.node_max,p,owner,nothing))
        assembly.node_positions[assembly.node_max]=Int32(length(assembly.nodes))
    end
    physical=cells[1].physical
    replacement=Vector{_Dim01Cell}(undef,length(out))
    for (i,t) in enumerate(out)
        nodes=Vector{Int32}(undef,4)
        for s in 1:4
            nodes[s]=t[s]<=nb ? boundary[t[s]] : Int32(first+t[s]-nb)
        end
        assembly.cell_max+=UInt64(1)
        replacement[i]=_dim01_new_cell(assembly,4,owner,nodes,assembly.cell_max,assembly.cell_max,physical)
    end
    return keep_old ? vcat(cells,replacement) : replacement
end

function _native_optimize_region!(assembly,m,region,cells;netgen=false,relocate=true,threshold)
    netgen && return _native_netgen_region!(assembly,m,region,cells;
        keep_old=_native_optimize_fully_discrete(m,region))
    rows=Int32[];positions=Dict{Int32,Int32}()
    for cell in cells,slot in 1:4
        node=cell.nodes[slot]
        if !haskey(positions,node)
            push!(rows,node);positions[node]=Int32(length(rows))
        end
    end
    coords=Matrix{Float64}(undef,3,length(rows))
    movement=falses(length(rows))
    for (row,node) in enumerate(rows)
        coords[:,row].=assembly.nodes[node].point
        movement[row]=assembly.nodes[node].owner[1]==3
    end
    connectivity=Matrix{Int32}(undef,4,length(cells))
    numbers=Vector{UInt64}(undef,length(cells))
    physical=Vector{Int32}(undef,length(cells))
    original=Dict{UInt64,_Dim01Cell}()
    for (column,cell) in enumerate(cells)
        connectivity[:,column]=Int32[positions[cell.nodes[slot]] for slot in 1:4]
        numbers[column]=cell.tag;physical[column]=cell.physical
        original[cell.tag]=cell
    end
    faces,edges=_native_optimize_embedded(m,region,assembly.cells,positions)
    product=Model._gmsh_optimize_tetrahedra(Mesh(coords;tets=connectivity,tet_tag=physical);
        element_numbers=numbers,element_high_water=assembly.cell_max,movable=movement,
        threshold,embedded_faces=faces,
        embedded_edges=edges,positive=false,relocate=relocate)
    assembly.cell_max=product.element_high_water
    for (row,node) in enumerate(rows)
        previous=assembly.nodes[node]
        assembly.nodes[node]=_Dim01Node(previous.tag,
            ntuple(i->product.mesh.coords[i,row],3),previous.owner,previous.parameter)
    end
    replacement=_Dim01Cell[]
    for column in axes(product.mesh.tets,2)
        tag=product.element_numbers[column]
        nodes=Int32[rows[product.mesh.tets[slot,column]] for slot in 1:4]
        survivor=get(original,tag,nothing)
        if survivor===nothing
            push!(replacement,_dim01_new_cell(assembly,4,(3,Int32(region)),nodes,tag,tag,
                                        product.mesh.tet_tag[column]))
        else
            # Existing curved interpolation vertices belong to the surviving
            # MElement. Newly allocated optimizer tetrahedra are linear.
            survivor.nodes[1:4]==nodes || throw(ArgumentError(
                "$(assembly.caller): optimizer changed a surviving tetrahedron's primary slots"))
            push!(replacement,survivor)
        end
    end
    return replacement
end

function _native_default_optimize_locked!(force,pairs,caller;netgen=false)
    model=_model_locked();cached=LAST_MESH[]
    class=cached===nothing ? nothing : _cached_classification_locked(cached)
    # The legacy simplex carrier stores its actual quadratic cells and edited
    # interpolation vertices in an overlay. Native optimization preserves
    # surviving MElements and still renumbers after a surface-only no-op.
    actual,actual_class=_dim01_actual_cache(cached,class;physical_names=model.physical_names)
    isempty(pairs) || @warn "Entity selection in the default mesh optimizer is ignored"
    source=Model._model_mesh_transaction_copy(model)
    # OptimizeMesh checks Msg errors before work. GModel's final renumbering
    # still executes when that error guard skips the optimizer.
    admitted=iszero(OPTIONS["General.AbortOnError"]) || NATIVE_LOOKUP_QUERY_ERRORS[]==0
    renumber=!iszero(OPTIONS["Mesh.Renumber"])
    plan=_native_volume_optimize_plan(source,actual,actual_class,caller;
        cached,force,netgen,admitted,renumber,save_all=!iszero(OPTIONS["Mesh.SaveAll"]),
        threshold=OPTIONS["Mesh.OptimizeThreshold"],node_max=NODE_TAG_MAX[],
        element_max=ELEMENT_TAG_MAX[],diagnostic=_native_diagnostic_emit_locked)
    plan===nothing && return nothing
    _commit_tagged_plan_locked!(plan;preserve_visibility=true,
        element_tag_map=plan.visibility_tag_map,reconcile_records=!_dim01_plan_records_reconciled(plan))
    # With renumbering disabled native lookup memo retains misses for births.
    renumber && _native_lookup_invalidate_locked!()
    return nothing
end

# Nodes and elements added through the API stay in the records of their
# entities. An operation on the whole mesh first joins them with the generated
# mesh; tags, coordinates, owners and visibility stay the same.
function _merge_mesh_records_locked!(caller)
    model=_model_locked();cached=LAST_MESH[]
    added=_discrete_mesh_records(model)
    all(((_,_,record),)->isempty(record.node_tags) && isempty(record.element_tags),added) && return cached
    class=cached===nothing ? nothing : _cached_classification_locked(cached)
    actual,actual_class=_dim01_actual_cache(cached,class;physical_names=model.physical_names)
    plan=_native_volume_optimize_plan(Model._model_mesh_transaction_copy(model),actual,actual_class,caller;
        cached,admitted=false,renumber=false,save_all=!iszero(OPTIONS["Mesh.SaveAll"]),
        node_max=NODE_TAG_MAX[],element_max=ELEMENT_TAG_MAX[])
    plan===nothing && return cached
    _commit_tagged_plan_locked!(plan;preserve_visibility=true,element_tag_map=plan.visibility_tag_map,
        reconcile_records=!_dim01_plan_records_reconciled(plan))
    return LAST_MESH[]
end

# A change of the whole mesh, with the elements added to it. If the change fails,
# the mesh and the added elements are as before. A mesh without entities cannot
# take them. With `need_cache`, a mesh that only consists of added elements is
# left to the change itself.
function _joined_mesh_change(change::F,caller;need_cache::Bool=false) where {F}
    return lock(STATE_LOCK) do
        cached=LAST_MESH[]
        (cached===nothing ? need_cache : _cached_classification_locked(cached)===nothing) && return change()
        return _mesh_change_locked() do
            _merge_mesh_records_locked!(caller)
            change()
        end
    end
end

# The same edges or faces on other rows; one that loses a node goes, and its
# number stays taken. `identity` keeps the tables, which nobody edits in place.
_mesh_topology_with_nodes(::Nothing,row,count)=nothing
_mesh_topology_with_nodes(edges::MeshEdgeTopology,::typeof(identity),count)=edges.node_count==count ? edges :
    MeshEdgeTopology(count,edges.nodes,edges.identifiers,edges.tags,edges.used_tags)
_mesh_topology_with_nodes(faces::MeshFaceTopology,::typeof(identity),count)=faces.node_count==count ? faces :
    MeshFaceTopology(count,faces.triangle_nodes,faces.triangle_identifiers,faces.triangle_tags,
        faces.quadrangle_nodes,faces.quadrangle_identifiers,faces.quadrangle_tags,faces.used_tags)
function _mesh_topology_with_nodes(edges::MeshEdgeTopology,row,count)
    nodes,identifiers,tags=_topology_rows(edges.nodes,edges.identifiers,MeshEntityTopology._edge_key,row)
    return MeshEdgeTopology(count,nodes,identifiers,tags,edges.used_tags)
end
function _mesh_topology_with_nodes(faces::MeshFaceTopology,row,count)
    triangles=_topology_rows(faces.triangle_nodes,faces.triangle_identifiers,MeshEntityTopology._triangle_key,row)
    quadrangles=_topology_rows(faces.quadrangle_nodes,faces.quadrangle_identifiers,MeshEntityTopology._quadrangle_key,row)
    return MeshFaceTopology(count,triangles...,quadrangles...,faces.used_tags)
end
function _topology_rows(nodes::Vector{NTuple{N,Int32}},identifiers,key,row) where {N}
    moved=NTuple{N,Int32}[];numbers=UInt64[];tags=Dict{NTuple{N,Int32},UInt64}()
    foreach(list->sizehint!(list,length(nodes)),(moved,numbers,tags))
    for (item,number) in zip(nodes,identifiers)
        target=map(node->Int32(row(node)),item)
        all(>(0),target) || continue
        push!(moved,target);push!(numbers,number);tags[key(target...)]=number
    end
    return moved,numbers,tags
end

# Detached so a .geo OptimizeMesh can use its own model, options and tag
# counters without publishing anything to the live API session.
function _native_volume_optimize_plan(source,actual,actual_class,caller;
        cached=actual,force=false,netgen=false,admitted,renumber,save_all,threshold=0.3,
        node_max,element_max,diagnostic=nothing,relocation_iterations=nothing)
    assembly=_Dim01Assembly(_Dim01Node[],_Dim01Cell[],Dict{UInt64,Int32}(),
        node_max,element_max,typemax(Int32),typemax(Int32),caller)
    mapping=_dim01_ingest!(assembly,source,actual,actual_class;preserve_source_order=true)
    if admitted && relocation_iterations!==nothing
        _native_relocate3d_vertices!(assembly,source,relocation_iterations,caller)
    elseif admitted
        regions=Dict{Int,Vector{_Dim01Cell}}()
        # Upstream's hybrid gates inspect only hexahedra, prisms and pyramids:
        # optimizeMeshGRegion still swaps hybrid edges but skips its relocate
        # pass, while optimizeMeshGRegionNetgen skips the region outright.
        hybrid=Set{Int}()
        for cell in assembly.cells
            cell.owner[1]==3 || continue
            family=msh_spec(cell.msh).family
            if family===:tet
                push!(get!(()->_Dim01Cell[],regions,Int(cell.owner[2])),cell)
            elseif family in (:hex,:pri,:pyr)
                push!(hybrid,Int(cell.owner[2]))
            end
        end
        replacements=Dict{Int,Vector{_Dim01Cell}}()
        for (_,region) in model_entities(source,3)
            _native_optimize_region_skipped(source,region,force) && continue
            if netgen
                if region in hybrid
                    diagnostic===nothing || diagnostic(:info,
                        "Skipping Netgen optimizer for hybrid mesh")
                    continue
                end
                diagnostic===nothing || diagnostic(:info,"Optimizing volume $region")
            end
            cells=get(regions,region,nothing)
            cells===nothing || (replacements[region]=
                _native_optimize_region!(assembly,source,region,cells;
                    netgen,threshold,relocate=!(region in hybrid)))
        end
        result=_Dim01Cell[];emitted=Set{Int}()
        for cell in assembly.cells
            region=Int(cell.owner[2])
            if cell.owner[1]==3 && msh_spec(cell.msh).family===:tet && haskey(replacements,region)
                if !(region in emitted)
                    append!(result,replacements[region]);push!(emitted,region)
                end
            else
                push!(result,cell)
            end
        end
        assembly.cells=result
        _native_optimize_volumes_positive!(assembly)
    end
    isempty(assembly.nodes) && isempty(assembly.cells) && return nothing
    plan=_dim01_finish!(assembly,source,model_entities(source),Set([_NATIVE_NETGEN_RETIRED]),
        falses(length(assembly.nodes)),renumber,false;
        save_all,source_mesh=actual,
        source_node_positions=mapping)
    if cached isa MixedMesh && (!isempty(cached.ancillary_sections) ||
        !isempty(cached.data_sections) || cached.partition_data!==nothing)
        cached.entity_data!==nothing ||
            (isempty(cached.data_sections) && cached.partition_data===nothing) ||
            throw(ArgumentError("$caller: retained file rows require explicit public-ID metadata"))
        sections=_reclassify_data_sections(cached,plan.mesh,plan,caller)
        partition=_reclassify_partition_data(cached,plan.mesh,plan,caller)
        data=plan.mesh.entity_data
        entity_data=Elements._native_mixed_entity_data(
            _reclassify_global_entities(data.entities,partition);
            node_entities=data.node_entities,node_parametric=data.node_parametric,
            external_node_tags=data.external_node_tags,block_entities=data.block_entities,
            external_element_tags=data.external_element_tags)
        preserved=MixedMesh(plan.mesh.coords,plan.mesh.blocks;
            physical_names=plan.mesh.physical_names,entity_data,
            elementary_entities=plan.mesh.elementary_entities,periodic_links=plan.mesh.periodic_links,
            ancillary_sections=cached.ancillary_sections,data_sections=sections,partition_data=partition)
        plan=merge(plan,(mesh=preserved,class=_mixed_rebind_class(plan.class,preserved),))
    end
    return plan
end
