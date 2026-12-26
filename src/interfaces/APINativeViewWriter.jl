# Model data retains actual UIDs independently of its exported mesh numbering.
# All rows and headers are validated before any file publication; a live-object
# lookup failure has its own literal header/row prefix, separate from validation.
using LinearAlgebra: I
using Printf: @printf

function _native_view_writer_groups(view,path::AbstractString)
    slots=Any[]
    for range in view.model_step_ranges
        any(slot->slot===range.model_slot,slots) || push!(slots,range.model_slot)
    end
    root,extension=splitext(path)
    return [(slot=slot,path=length(slots)==1 ? String(path) : root*"_"*string(i-1)*extension,
        keys=sort!([key for key in keys(view.model_contexts)
            if view.model_contexts[key].model_slot===slot])) for (i,slot) in enumerate(slots)]
end

function _native_view_writer_mesh(slot,caller)
    m=slot.model;cached=slot.mesh;class=slot.class
    physical_names=Model._model_projection_physical_names(m)
    cached,class=_dim01_actual_cache(cached,class;physical_names)
    assembly=_Dim01Assembly(_Dim01Node[],_Dim01Cell[],Dict{UInt64,Int32}(),
        UInt64(0),UInt64(0),Int(typemax(Int32)),Int(typemax(Int32)),String(caller))
    _dim01_ingest!(assembly,m,cached,class;preserve_source_order=true)
    _dim01_sort_cells!(assembly.cells)
    rows=sort!(collect(eachindex(assembly.nodes));by=i->assembly.nodes[i].owner,
        alg=Base.Sort.MergeSort)
    inverse=zeros(Int32,length(rows))
    for (i,row) in enumerate(rows);inverse[row]=Int32(i);end
    coordinates=Matrix{Float64}(undef,3,length(rows))
    for (i,row) in enumerate(rows),axis in 1:3;coordinates[axis,i]=assembly.nodes[row].point[axis];end
    node_tags=UInt64[assembly.nodes[row].tag for row in rows]
    owners=[assembly.nodes[row].owner for row in rows]
    parameters=Elements.NodeParameterColumn(undef,length(rows))
    for (i,row) in enumerate(rows)
        node=assembly.nodes[row]
        parameters[i]=Model._model_mesh_projected_parameter(node.owner,node.parameter)
    end
    # Gmsh numbers MSH2 elements type by type (points, lines, triangles,
    # quadrangles, tetrahedra, hexahedra, prisms, pyramids) across all entities,
    # not entity by entity, so the block order follows the type rank. Each
    # type's columns are sized from a count and filled in cell order.
    counts=Dict{Int,Int}()
    for cell in assembly.cells
        msh=cell.msh;counts[msh]=get(counts,msh,0)+1
    end
    families=sort!(collect(keys(counts));by=msh->(_dim01_family_rank(msh),msh))
    position=Dict(msh=>index for (index,msh) in enumerate(families))
    block_nodes=Matrix{Int32}[Matrix{Int32}(undef,Elements.msh_num_nodes(msh),counts[msh]) for msh in families]
    block_physical=Vector{Int32}[Vector{Int32}(undef,counts[msh]) for msh in families]
    block_owners=Vector{Int32}[Vector{Int32}(undef,counts[msh]) for msh in families]
    element_tags=Vector{UInt64}[Vector{UInt64}(undef,counts[msh]) for msh in families]
    filled=zeros(Int,length(families))
    for cell in assembly.cells
        index=position[cell.msh];column=filled[index]+=1
        nodes=block_nodes[index];connectivity=cell.nodes
        for row in axes(nodes,1)
            nodes[row,column]=inverse[connectivity[row]]
        end
        block_physical[index][column]=cell.physical
        block_owners[index][column]=cell.owner[2]
        element_tags[index][column]=cell.tag
    end
    blocks=ElementBlock[ElementBlock(msh,block_nodes[index],block_physical[index])
                        for (index,msh) in enumerate(families)]
    entities,_=_dim01_entities(m,model_entities(m),assembly,rows)
    partition=nothing
    source=_model_part_records(m)
    if source===nothing && cached isa MixedMesh && cached.partition_data!==nothing
        source=_mesh_part_records(cached,caller)
    end
    if source!==nothing
        partition_entities=Dict{Tuple{Int,Int},Elements.MixedEntity}()
        # Bound every partition in one pass over the classified nodes and
        # cells. A boundary node can contribute to several partition boxes.
        boxes=Dict{Tuple{Int,Int},NTuple{6,Float64}}()
        for (row,owner) in enumerate(owners)
            key=(owner[1],Int(owner[2]))
            haskey(source.entities,key) || continue
            boxes[key]=Model._model_bounds_include(get(boxes,key,Model._MODEL_EMPTY_BOUNDS),
                                                   _node_xyz(coordinates,row))
        end
        for (bi,block) in enumerate(blocks)
            dim=Elements.msh_dimension(block.msh)
            for column in axes(block.nodes,2)
                key=(dim,Int(block_owners[bi][column]))
                haskey(source.entities,key) || continue
                bounds=get(boxes,key,Model._MODEL_EMPTY_BOUNDS)
                for slot in axes(block.nodes,1)
                    bounds=Model._model_bounds_include(bounds,
                        _node_xyz(coordinates,block.nodes[slot,column]))
                end
                boxes[key]=bounds
            end
        end
        for (key,previous) in source.entities
            current=get(entities,key,nothing)
            current!==nothing || throw(ArgumentError("$caller: partition entity $key is no longer present"))
            bounds=get(boxes,key,current.bbox)
            partition_entities[key]=Elements.MixedEntity(key[1],key[2],bounds;
                physical_tags=current.physical_tags,boundaries=current.boundaries,
                embedded_curves=current.embedded_curves,
                partitions=previous.partitions,parent=previous.parent)
            delete!(entities,key)
        end
        ghost_records=Elements.MixedGhostElement[]
        if !isempty(source.ghosts)
            offset=0
            for tags in element_tags
                for (column,uid) in enumerate(tags)
                    ghost=get(source.ghosts,uid,nothing)
                    ghost===nothing || push!(ghost_records,
                        Elements.MixedGhostElement(offset+column,ghost[1],ghost[2]))
                end
                offset+=length(tags)
            end
        end
        partition=Elements.MixedPartitionData(source.num_partitions;
            entities=partition_entities,ghost_entities=source.ghost_entities,ghost_elements=ghost_records)
    end
    metadata=Elements._native_mixed_entity_data(entities;node_entities=owners,
        node_parametric=parameters,external_node_tags=node_tags,block_entities=block_owners,
        external_element_tags=element_tags)
    return MixedMesh(coordinates,blocks;entity_data=metadata,elementary_entities=block_owners,
        physical_names,partition_data=partition)
end

function _native_view_writer_section(view,key;scheme::Bool,name=view.name)
    tags,values,components=view.model_data[key];context=view.model_contexts[key]
    counts=context.counts
    components>0 && length(tags)==length(counts) || throw(ArgumentError(
        "model view writer: incomplete row metadata"))
    all(count->count>0 && count%components==0,counts) || throw(ArgumentError(
        "model view writer: values do not form complete component rows"))
    kind=key[2];nodal=kind=="ElementNodeData"
    row_nodes=nodal ? Int32.(counts.÷components) : fill(Int32(1),length(tags))
    nodal || all(==(components),counts) || throw(ArgumentError(
        "model view writer: non-nodal row widths differ from the component count"))
    strings=String["\""*name*"\""]
    scheme && kind!="NodeData" && push!(strings,"\"INTERPOLATION_SCHEME\"")
    header=_native_view_partition_header(key[1],components,length(tags),
        get(context,:partitions,Set{Int}()))
    return Elements.MshUIDDataSection(kind,strings,[context.time],header,tags,
        row_nodes,UInt64[],nodal,values,4;logical_extent=context.extent)
end

function _native_view_writer_rows(section,node_map,element_map,row_orders;binary::Bool)
    Elements._msh_uid_validate(section)
    mapping=section.name=="NodeData" ? node_map : element_map
    io=IOBuffer()
    println(io,'$',section.name)
    println(io,length(section.strings));foreach(value->println(io,value),section.strings)
    println(io,length(section.reals));foreach(value->@printf(io,"%.16g\n",value),section.reals)
    println(io,length(section.header));foreach(value->println(io,value),section.header)
    offset=1;components=Int(section.header[2])
    values=section.name=="ElementNodeData" ? Elements._v2_ordered_values(section.tags,
        section.row_nodes,section.values,components,row_orders) : section.values
    for row in eachindex(section.tags)
        uid=section.tags[row]
        if !haskey(mapping,uid)
            what=section.name=="NodeData" ? "node" : "element"
            return (bytes=take!(io),error="Unknown $what $uid in data")
        end
        emitted=mapping[uid];nodes=Int(section.row_nodes[row]);width=nodes*components
        if binary
            emitted<=typemax(Int32) || throw(ArgumentError(
                "model view writer: binary data UID exceeds Int32"))
            write(io,Int32(emitted))
            section.name=="ElementNodeData" && write(io,Int32(nodes))
            write(io,@view(values[offset:offset+width-1]))
        else
            print(io,emitted)
            section.name=="ElementNodeData" && print(io,' ',nodes)
            for value in @view(values[offset:offset+width-1]);@printf(io," %.16g",value);end
            println(io)
        end
        offset+=width
    end
    binary && println(io)
    println(io,"\$End",section.name)
    return (bytes=take!(io),error=nothing)
end

# The ordered polynomial lattice defines V*C=I. A fixed LU solve preserves
# floating arithmetic, including the signed zeros in interpolation coefficients.
function _native_view_writer_basis(msh::Int)
    spec=msh_spec(msh);family=spec.family;p=spec.order
    lattice=family===:pnt ? [(0,)] : family===:lin ? Elements._line_monomials(p) :
        family===:tri ? Elements._tri_monomials(p,spec.serendipity) :
        family===:qua ? Elements._qua_monomials(p,spec.serendipity) :
        family===:tet ? Elements._tet_monomials(p,spec.serendipity) :
        family===:hex ? Elements._hex_monomials(p,spec.serendipity) :
        family===:pri ? Elements._pri_monomials(p,spec.serendipity) : nothing
    spec.serendipity && family in (:qua,:hex,:pri) &&
        (lattice=MeshFunctionSpaces._serendipity_exponents(family,p))
    if family===:pyr && p==1
        # A collapsed pyramid uses (1,w,v,u,uv/(1-w)); the family code supplies
        # the collapse denominator in its interpretation of the exponent table.
        return (family=6,coefficients=[.25 -.25 -.25 -.25 .25;
            .25 -.25 -.25 .25 -.25;.25 -.25 .25 .25 .25;
            .25 -.25 .25 -.25 -.25;0. 1. 0. 0. 0.],
            exponents=[0 0 0;0 0 1;0 1 0;1 0 0;1 1 0])
    end
    family===:pyr && p>=2 && return _native_view_writer_pyramid_basis(msh)
    lattice===nothing && throw(ArgumentError(
        "model view writer: interpolation matrices for this family are not implemented"))
    length(lattice)==spec.nnodes || throw(ArgumentError(
        "model view writer: reference lattice does not cover the element"))
    dimension=max(1,Elements.msh_dimension(msh));nodes=Elements.lagrange_nodes(msh)
    exponents=Matrix{Int}(undef,length(lattice),dimension)
    for row in eachindex(lattice),axis in 1:dimension
        exponents[row,axis]=axis<=length(lattice[row]) ? lattice[row][axis] : 0
    end
    matrix=Matrix{Float64}(undef,length(lattice),length(lattice))
    for row in axes(matrix,1),column in axes(matrix,2)
        matrix[row,column]=prod(nodes[axis,column]^exponents[row,axis]
            for axis in 1:dimension)
    end
    coefficients=matrix\Matrix{Float64}(I,length(lattice),length(lattice))
    code=family===:pnt ? 1 : family===:lin ? 2 : family===:tri ? 3 :
        family===:qua ? 4 : family===:tet ? 5 : family===:pri ? 7 : 8
    return (family=code,coefficients,exponents)
end

function _native_view_writer_scheme(mesh;types=nothing,kind=nothing)
    selected=Dict{Int,NamedTuple}()
    current=types===nothing ? (Int(block.msh) for block in mesh.blocks if !isempty(block.nodes)) : types
    for msh in current
        spec=msh_spec(msh)
        basis=if kind=="ElementData" && spec.order>1
            family=spec.family
            code=family===:pnt ? 1 : family===:lin ? 2 : family===:tri ? 3 :
                family===:qua ? 4 : family===:tet ? 5 : family===:pyr ? 6 : family===:pri ? 7 : 8
            (family=code,coefficients=ones(1,1),exponents=zeros(Int,1,3))
        else
            _native_view_writer_basis(Int(msh))
        end
        selected[basis.family]=basis
    end
    isempty(selected) && return UInt8[]
    io=IOBuffer();println(io,"\$InterpolationScheme\n\"INTERPOLATION_SCHEME\"")
    println(io,length(selected))
    for code in sort!(collect(keys(selected)))
        basis=selected[code];println(io,code);println(io,2)
        for matrix in (basis.coefficients,basis.exponents)
            println(io,size(matrix,1),' ',size(matrix,2))
            for row in axes(matrix,1)
                for column in axes(matrix,2);@printf(io,"%.16g ",matrix[row,column]);end
                println(io)
            end
        end
    end
    println(io,"\$EndInterpolationScheme")
    return take!(io)
end

function _native_view_writer_ascii_mesh(io,mesh,version,names,group_lists,v2)
    println(io,"\$MeshFormat");println(io,version," 0 8");println(io,"\$EndMeshFormat")
    Elements._write_mixed_physical_names(io,names,true)
    data=mesh.entity_data
    if version==4.1
        entities=sort!(collect(values(data.entities));by=e->(e.dim,e.tag))
        println(io,"\$Entities")
        println(io,join([count(e->e.dim==dim,entities) for dim in 0:3],' '))
        max_curve=maximum((Int(e.tag) for e in entities if e.dim==1);init=0)
        for entity in entities
            print(io,entity.tag,' ')
            for value in entity.bbox[1:(entity.dim==0 ? 3 : 6)];@printf(io,"%.16g ",value);end
            groups=Elements._msh4_write_physicals(entity,group_lists)
            print(io,length(groups),' ')
            for tag in groups;print(io,tag,' ');end
            if entity.dim>0
                boundaries=Elements._mixed_entity_encoded_boundaries(entity,max_curve)
                print(io,length(boundaries),' ')
                for tag in boundaries;print(io,tag,' ');end
            end
            println(io)
        end
        println(io,"\$EndEntities")
        mesh.partition_data===nothing || Elements._write_mixed_partitioned_entities(
            io,mesh.partition_data,false,true,group_lists)
    end
    println(io,"\$Nodes")
    if version==2.2
        println(io,length(v2.nodes))
        for row in v2.nodes
            @printf(io,"%d %.16g %.16g %.16g\n",v2.node_tags[row],mesh.coords[1,row],mesh.coords[2,row],mesh.coords[3,row])
        end
    else
        runs=Elements._mixed_metadata_node_runs(data)
        tags=data.external_node_tags
        println(io,length(runs),' ',length(tags),' ',minimum(tags;init=typemax(UInt64)),' ',maximum(tags;init=UInt64(0)))
        for run in runs
            row=first(run);dim,owner=data.node_entities[row]
            parametric=data.node_parametric[row]!==nothing
            println(io,dim,' ',owner,' ',Int(parametric),' ',length(run))
            for row in run;println(io,tags[row]);end
            for row in run
                @printf(io,"%.16g %.16g %.16g",mesh.coords[1,row],mesh.coords[2,row],mesh.coords[3,row])
                if parametric
                    for value in data.node_parametric[row];@printf(io," %.16g",value);end
                end
                println(io)
            end
        end
    end
    println(io,"\$EndNodes")
    if version==2.2
        Elements._write_v2_elements(io,mesh,v2,false)
    else
        println(io,"\$Elements")
        groups=Elements._mixed_metadata_element_groups(mesh,data)
        tags=UInt64[uid for block in data.external_element_tags for uid in block]
        println(io,length(groups),' ',length(tags),' ',minimum(tags;init=typemax(UInt64)),' ',maximum(tags;init=UInt64(0)))
        for group in groups
            println(io,group.dim,' ',group.entity,' ',group.msh,' ',Elements._group_ncells(group))
            for (bi,cells) in group.parts,column in cells
                block=mesh.blocks[bi]
                print(io,data.external_element_tags[bi][column],' ')
                for node in block.nodes[:,column];print(io,data.external_node_tags[node],' ');end
                println(io)
            end
        end
        println(io,"\$EndElements")
    end
    (version==4.1 && mesh.partition_data!==nothing) && Elements._write_mixed_ghost_elements(io,
        mesh.partition_data,reduce(vcat,data.external_element_tags;init=UInt64[]),false,true)
    return nothing
end

function _native_view_writer_payload(view,group,mesh;version,binary::Bool,save_mesh::Bool,scheme::Bool,
        lookup=nothing,name=view.name,preserve_numbering::Bool=false)
    interpolation=scheme ? _native_view_writer_scheme(mesh;
        types=_native_view_interpolation_history(view.model_contexts),kind=view.model_kind) : UInt8[]
    sections=[_native_view_writer_section(view,key;scheme=!isempty(interpolation),name)
              for key in group.keys]
    data=mesh.entity_data
    data!==nothing || throw(ArgumentError("model view writer: actual mesh identity is absent"))
    source_nodes=data.external_node_tags
    source_cells=UInt64[uid for tags in data.external_element_tags for uid in tags]
    node_map=Dict(uid=>uid for uid in source_nodes);element_map=Dict(uid=>uid for uid in source_cells)
    group_lists=save_mesh && (version==2.2 || _model_has_reversed_member(group.slot.model)) ?
        _model_export_group_lists(group.slot.model) : nothing
    # An MSH 2.2 mesh numbers its records anew: one for each group of a cell.
    # A cell between partitions has none. Kept numbers are also those of the
    # rows of ElementData, which Gmsh 4.15.2 numbers anew.
    v2=save_mesh && version==2.2 ? Elements._mixed_v2_layout(mesh,preserve_numbering,group_lists) : nothing
    row_orders=v2===nothing ? Dict{UInt64,Vector{Int}}() : Elements._v2_row_orders(mesh,v2)
    if v2!==nothing
        node_map=Dict(uid=>UInt64(v2.node_tags[row]) for (row,uid) in enumerate(source_nodes))
        element_map=Dict(uid=>v2.write_tags[bi][column] for (bi,tags) in
            enumerate(data.external_element_tags) for (column,uid) in enumerate(tags)
            if v2.write_tags[bi][column]!=0)
    end
    if lookup!==nothing
        if view.model_kind=="NodeData"
            filter!(pair->get(lookup.nodes,first(pair),false),node_map)
        else
            filter!(pair->get(lookup.elements,first(pair),nothing)!==nothing,element_map)
        end
    end
    io=IOBuffer()
    if save_mesh
        names=Elements._copy_physical_names(mesh.physical_names,"model view writer")
        group_lists===nothing || merge!(names,group_lists.names)
        Elements._assert_mixed_msh_format(mesh,version,binary)
        if !binary
            _native_view_writer_ascii_mesh(io,mesh,version,names,group_lists,v2)
        elseif version==2.2
            Elements._write_mixed_v2(io,mesh,names,true,nothing,v2,true)
        else
            Elements._write_mixed_v4_binary(io,mesh,names,true,nothing,true,group_lists)
            mesh.partition_data===nothing || Elements._write_mixed_ghost_elements(io,
                mesh.partition_data,source_cells,true,true)
        end
    else
        println(io,"\$MeshFormat");println(io,version,' ',Int(binary)," 8")
        binary && (write(io,Int32(1));println(io))
        println(io,"\$EndMeshFormat")
    end
    write(io,interpolation)
    for section in sections
        result=_native_view_writer_rows(section,node_map,element_map,row_orders;binary)
        write(io,result.bytes)
        result.error===nothing || return (bytes=take!(io),error=result.error)
    end
    return (bytes=take!(io),error=nothing)
end

function _native_view_writer_lookup!(slot,mesh,kind)
    catalogue=get!(_NativeLookupCatalogue,NATIVE_LOOKUP_CATALOGUES,slot)
    data=mesh.entity_data
    if kind=="NodeData" && !catalogue.nodes_primed
        _native_diagnostic_emit_locked(:debug,"Rebuilding mesh node cache")
        catalogue.nodes=Dict(uid=>true for uid in data.external_node_tags)
        # The constructor high-water mark survives node retirement and renumbering.
        # It determines the native cache representation independently of live labels.
        maximum_tag=max(slot.node_tag_max,maximum(data.external_node_tags;init=UInt64(0)))
        count=length(data.external_node_tags)
        dense=maximum_tag==count || maximum_tag<10*UInt64(count)
        if maximum_tag==count
            _native_diagnostic_emit_locked(:debug,"We have a dense node numbering in the cache")
        elseif dense
            _native_diagnostic_emit_locked(:debug,"We have a fairly dense node numbering - still using cache vector")
        end
        catalogue.node_dense_max=dense ? maximum_tag : nothing
        catalogue.nodes_primed=dense || !isempty(catalogue.nodes)
    elseif kind!="NodeData" && !catalogue.elements_primed
        _native_diagnostic_emit_locked(:debug,"Rebuilding mesh element cache")
        for (bi,block) in enumerate(mesh.blocks),(column,uid) in enumerate(data.external_element_tags[bi])
            catalogue.elements[uid]=_NativeElementLookupBinding(Int32(block.msh),
                Elements.msh_dimension(block.msh),Int(data.block_entities[bi][column]))
        end
        catalogue.elements_primed=!isempty(catalogue.elements)
    end
    return catalogue
end

# Independent primary-corner serialization from owned current mesh identities
# and populated model-view rows. Allocated empty steps do not emit records.
function _native_view_text_table(view,key;name=view.name)
    section=_native_view_writer_section(view,key;scheme=false,name)
    Elements._msh_uid_validate(section)
    rows=Dict{UInt64,Vector{Float64}}();offset=1
    for (uid,count) in zip(section.tags,view.model_contexts[key].counts)
        width=Int(count);rows[uid]=copy(@view section.values[offset:offset+width-1])
        offset+=width
    end
    return (step=key[1],kind=key[2],components=Int(section.header[2]),
        time=section.reals[1],rows)
end

# Block and column of every cell of a writer mesh in upstream's entity order.
function _native_view_cell_order(mesh)
    data=mesh.entity_data
    data!==nothing || throw(ArgumentError("model view writer: actual mesh identity is absent"))
    refs,_=Elements._mixed_v2_order(mesh)
    # Entity order precedes family vectors. Preserve their current column
    # order; numeric element UIDs do not define constructor chronology.
    function order(ref)
        block=mesh.blocks[ref.block];family=msh_spec(block.msh).family
        rank=family===:pnt ? 0 : family===:lin ? 1 : family===:tri ? 2 :
            family===:qua ? 3 : family===:tet ? 4 : family===:hex ? 5 :
            family===:pri ? 6 : family===:pyr ? 7 : 8
        return ((Elements.msh_dimension(block.msh),data.block_entities[ref.block][ref.cell]),rank)
    end
    return sort!(refs;by=order,alg=Base.Sort.MergeSort)
end

# The cells of a writer mesh in that order: block, column, ordinal of the
# owning entity and of the cell in it.
function _native_view_text_order(mesh)
    refs=_native_view_cell_order(mesh);data=mesh.entity_data
    ordinals=Dict{Tuple{Int,Int32},Int32}(owner=>index-1 for (index,owner) in
        enumerate(sort!(collect(keys(data.entities)))))
    order=Vector{NTuple{4,Int32}}(undef,length(refs));previous=(-1,Int32(0));count=0
    for (i,ref) in enumerate(refs)
        owner=(Int(Elements.msh_dimension(mesh.blocks[ref.block].msh)),
               data.block_entities[ref.block][ref.cell])
        owner==previous || haskey(ordinals,owner) ||
            throw(ArgumentError("model view writer: cell owner is absent"))
        count=owner==previous ? count+1 : 0;previous=owner
        order[i]=(ref.block,ref.cell,ordinals[owner],count)
    end
    return order
end

function _native_view_text_cells(mesh)
    data=mesh.entity_data
    return map(_native_view_text_order(mesh)) do (bi,column,entity,element)
        block=mesh.blocks[bi];nodes=block.nodes[:,column]
        (uid=data.external_element_tags[bi][column],family=msh_spec(block.msh).family,
            msh=Int(block.msh),
            owner=(Elements.msh_dimension(block.msh),data.block_entities[bi][column]),
            physical=block.tags[column],nodes,node_uids=data.external_node_tags[nodes],
            entity=Int(entity),element=Int(element))
    end
end

# The values of one step of a view for the cells of `mesh`: the rows of the
# mesh nodes (nodal data) or of the cells of each block, zero without data, and
# the place before the first value of each row.
function _native_view_text_step(view,key,mesh,slot;name)
    section=_native_view_writer_section(view,key;scheme=false,name)
    Elements._msh_uid_validate(section)
    counts=view.model_contexts[key].counts;offsets=Vector{Int}(undef,length(counts));last=0
    for (row,count) in enumerate(counts);offsets[row]=last;last+=Int(count);end
    rows=Dict{UInt64,Int}(uid=>row for (row,uid) in enumerate(section.tags))
    find(uids)=Int[get(rows,uid,0) for uid in uids]
    data=mesh.entity_data;nodal=key[2]=="NodeData"
    return (;step=key[1],time=Float64(section.reals[1]),components=Int(section.header[2]),
        nodal,nodewise=key[2]=="ElementNodeData",values=section.values,counts,offsets,
        node_rows=nodal ? find(data.external_node_tags) : Int[],
        cell_rows=nodal ? Vector{Int}[] : map(find,data.external_element_tags),mesh,slot)
end

# Place before the first value at node `slot` of the `primary` nodes of a cell,
# or -1 if the step has none there.
function _native_view_text_place(step,block,column,node,slot,primary)
    row=step.nodal ? step.node_rows[node] : step.cell_rows[block][column]
    row==0 && return -1
    step.nodewise || return step.offsets[row]
    return step.counts[row]>=primary*step.components ? step.offsets[row]+(slot-1)*step.components : -1
end

function _native_view_text_values!(io,step,place,separator,first_value)
    for component in 1:step.components
        first_value || Base.write(io,separator)
        _gw_number(io,step.values[place+component]);first_value=false
    end
    return first_value
end

const _NATIVE_VIEW_POS_SHAPES=(pnt='P',lin='L',tri='T',qua='Q',tet='S',hex='H',pri='I',pyr='Y')

# One record of each cell that has values in every step.
function _native_view_pos_records!(io,mesh,order,steps)
    components=first(steps).components
    head=components==3 ? 'V' : components==9 ? 'T' : 'S'
    for (bi,column,_,_) in order
        block=mesh.blocks[bi];family=msh_spec(block.msh).family
        primary=Elements._msh_primary_nodes(family)
        place(step,slot)=_native_view_text_place(step,bi,column,block.nodes[slot,column],slot,primary)
        all(step->all(slot->place(step,slot)>=0,1:primary),steps) || continue
        haskey(_NATIVE_VIEW_POS_SHAPES,family) || throw(ArgumentError(
            "model view writer: unknown POS cell family"))
        print(io,head,_NATIVE_VIEW_POS_SHAPES[family],'(')
        for slot in 1:primary,axis in 1:3
            slot==1 && axis==1 || Base.write(io,UInt8(','))
            _gw_number(io,mesh.coords[axis,block.nodes[slot,column]])
        end
        print(io,"){");first_value=true
        for step in steps,slot in 1:primary
            first_value=_native_view_text_values!(io,step,place(step,slot),UInt8(','),first_value)
        end
        print(io,"};\n")
    end
    return nothing
end

# One line for each cell with values: step, time, entity, element, point and
# values of each of its nodes.
function _native_view_text_records!(io,order,step)
    mesh=step.mesh;blank=UInt8(' ')
    for (bi,column,entity,element) in order
        block=mesh.blocks[bi];primary=Elements._msh_primary_nodes(msh_spec(block.msh).family)
        place(slot)=_native_view_text_place(step,bi,column,block.nodes[slot,column],slot,primary)
        all(slot->place(slot)>=0,1:primary) || continue
        for slot in 1:primary
            _gw_int(io,step.step);Base.write(io,blank);_gw_number(io,step.time);Base.write(io,blank)
            _gw_int(io,entity);Base.write(io,blank);_gw_int(io,element);Base.write(io,blank)
            for axis in 1:3
                _gw_number(io,mesh.coords[axis,block.nodes[slot,column]]);Base.write(io,blank)
            end
            _native_view_text_values!(io,step,place(slot),blank,true);Base.write(io,blank)
        end
        println(io)
    end
    return nothing
end

function _native_view_writer_text_payload(view,plans;extension::AbstractString,
        name=view.name)
    extension in (".pos",".txt",".csv",".vtk") || throw(ArgumentError(
        "model view writer: this text format is not implemented"))
    meshes=IdDict{Any,Any}(plan.group.slot=>plan.mesh for plan in plans)
    steps=map(sort!(collect(keys(view.model_contexts)))) do key
        slot=view.model_contexts[key].model_slot;mesh=get(meshes,slot,nothing)
        mesh===nothing && throw(ArgumentError("model view writer: owned model is absent"))
        _native_view_text_step(view,key,mesh,slot;name)
    end
    orders=IdDict{Any,Vector{NTuple{4,Int32}}}(plan.mesh=>_native_view_text_order(plan.mesh)
        for plan in plans)
    io=_GwIO()
    if extension==".pos"
        if !isempty(steps) && any(step->step.slot!==first(steps).slot,steps)
            return (bytes=UInt8[],error="Cannot export multi-mesh datasets in .pos format")
        end
        println(io,"View \"",name,"\" {")
        isempty(steps) || (mesh=first(steps).mesh;
            _native_view_pos_records!(io,mesh,orders[mesh],steps))
        println(io,"};")
    else
        for step in steps;_native_view_text_records!(io,orders[step.mesh],step);end
    end
    return (bytes=take!(io.io),error=nothing)
end

function _native_view_writer_text_payload(view,group,mesh;extension::AbstractString,
        name=view.name)
    return _native_view_writer_text_payload(view,[(group=group,mesh=mesh)];
        extension,name)
end

# addListData stores one element at a time: all x coordinates, then all y,
# all z, and component/node values for every time step (Gmsh tutorial x3).
# The bound family scheme — not the stored type name — defines each flat
# record's geometry/value widths, matching PViewDataList's `_stat` decode, and
# the element type with the fewest steps determines the steps of the view.
function _native_list_view_records(view,caller)
    view=_view_data_owner(view)
    elements=Post.PosElement[]
    common=_view_plain_list_steps(view.list_types,view.list_counts,view.list_data;interp=view.interp)
    for type_key in view.list_types
        layout=Post._pos_list_record_layout(view.interp,type_key)
        layout===nothing && throw(ArgumentError("$caller: unsupported list data type $type_key"))
        ngeo,nval=layout.ngeo,layout.nval
        count=view.list_counts[type_key];data=view.list_data[type_key]
        if count==0
            isempty(data) || throw(ArgumentError("$caller: zero list element count has data"))
            continue
        end
        length(data)%count==0 || throw(ArgumentError("$caller: list data do not align with numEle"))
        width=length(data)÷count;value_width=width-3ngeo
        value_width>0 && value_width%(nval*layout.ncomp)==0 || throw(ArgumentError(
            "$caller: list data do not contain complete time-step values"))
        steps=min(value_width÷(layout.nval*layout.ncomp),something(common,typemax(Int)))
        for element in 0:count-1
            offset=element*width
            coords=Matrix{Float64}(undef,3,ngeo)
            for axis in 1:3,node in 1:ngeo
                coords[axis,node]=data[offset+(axis-1)*ngeo+node]
            end
            values=reshape(data[offset+3ngeo+1:offset+3ngeo+layout.ncomp*nval*steps],layout.ncomp,nval,steps)
            push!(elements,Post.PosElement(layout.kind,coords,values;
                suffix=layout.suffix,scheme=layout.scheme))
        end
    end
    return elements
end

function _native_list_view_pos(view,caller;name=view.name)
    view=_view_data_owner(view)
    elements=_native_list_view_records(view,caller)
    # T2/T3 string blocks (POS text records and Annotate annotations) decode
    # back to PosText records: one list entry per record, '\0'-joined
    # per-step strings; 3 coords per record carry x/y/z with implicit style
    # zero, 4 carry x/y/z/style. Other dataType keys stay unexported.
    texts=Post.PosText[]
    for key in view.list_string_types
        key in ("T2","T3") || continue
        count=view.list_string_counts[key]
        coords=get(view.list_string_coords,key,Float64[])
        strings=get(view.list_strings,key,String[])
        length(strings)==count || throw(ArgumentError(
            "$caller: $key string entries do not align with the record count"))
        count==0 && (isempty(coords) || throw(ArgumentError(
            "$caller: $key record count is zero but coords are nonempty")))
        count==0 && continue
        length(coords)%count==0 || throw(ArgumentError(
            "$caller: $key coords do not align with the record count"))
        width=div(length(coords),count)
        width in (3,4) || throw(ArgumentError(
            "$caller: $key coords must hold 3 or 4 entries per record " *
            "(got $width)"))
        for record in 1:count
            base=width*(record-1)
            xyz=(coords[base+1],coords[base+2],coords[base+3])
            style=width==4 ? coords[base+4] : 0.0
            push!(texts,Post.PosText(key=="T2" ? 2 : 3,xyz,style,
                                     split(strings[record],'\0')))
        end
    end
    # An empty view keeps its TIME record; a single step without a time has none.
    steps=_view_data_steps(view)
    time=steps==0 || steps==1 && isempty(view.list_time) ? view.list_time :
        _native_list_view_times(view)
    return Post.PosView(name;elements,texts,time)
end

# The physical times of the exported steps, as the view reports them.
_native_list_view_times(view)=Float64[_view_time_at(view,step) for step in 0:_view_data_steps(view)-1]

# Raw TXT uses the model writer's numeric corner records. CSV separates the
# same fields with commas. A row is one element/time pair, with the step, time,
# list entity (0), element ordinal, XYZ and components repeated per corner.
function _native_list_view_text_payload(elements,times,separator::Char)
    io=_GwIO()
    for step in eachindex(times),(ordinal,element) in enumerate(elements)
        first_value=true
        # Rows pair each node coordinate with its node value; value-only
        # scheme nodes beyond the stored geometry are not representable.
        for node in 1:min(size(element.coords,2),size(element.values,2))
            for value in (step-1,times[step],0,ordinal-1)
                first_value || print(io,separator)
                _gw_number(io,value,17);first_value=false
            end
            for axis in 1:3
                print(io,separator);_gw_number(io,element.coords[axis,node],17)
            end
            for component in axes(element.values,1)
                print(io,separator);_gw_number(io,element.values[component,node,step],17)
            end
        end
        separator==' ' && print(io,' ')
        println(io)
    end
    return take!(io.io)
end

function _native_list_view_vtk_values(io,elements,step)
    for element in elements,node in axes(element.values,2)
        for component in axes(element.values,1)
            component==1 || print(io,' ')
            _gw_number(io,element.values[component,node,step],17)
        end
        println(io)
    end
end

function _native_list_view_vtk_payload(elements,times,caller)
    components=isempty(elements) ? 1 : size(first(elements).values,1)
    all(element->size(element.values,1)==components,elements) || throw(ArgumentError(
        "$caller: VTK list export requires a common scalar, vector or tensor component count"))
    cell_types=(point=1,line=3,triangle=5,quadrangle=9,tetrahedron=10,
        hexahedron=12,prism=13,pyramid=14)
    all(element->haskey(cell_types,element.kind) && element.scheme===nothing &&
        isempty(element.suffix),elements) || throw(ArgumentError(
        "$caller: VTK list export supports only linear point, line, triangle, quadrangle, "*
        "tetrahedron, hexahedron, prism and pyramid cells"))
    points=foldl((count,element)->Base.checked_add(count,size(element.coords,2)),elements;init=0)
    cell_size=Base.checked_add(points,length(elements))
    io=_GwIO()
    println(io,"# vtk DataFile Version 2.0\nTessella list view\nASCII\nDATASET UNSTRUCTURED_GRID")
    println(io,"POINTS ",points," double")
    # A list element owns its corner values. Coincident coordinates cannot
    # identify shared points: adjacent elements may carry discontinuous data.
    for element in elements,node in axes(element.coords,2)
        for axis in 1:3;_gw_number(io,element.coords[axis,node],17);print(io,axis==3 ? '\n' : ' ');end
    end
    println(io,"CELLS ",length(elements),' ',cell_size)
    offset=0
    for element in elements
        count=size(element.coords,2);print(io,count)
        for node in 0:count-1;print(io,' ',offset+node);end
        println(io);offset+=count
    end
    println(io,"CELL_TYPES ",length(elements))
    for element in elements;println(io,getproperty(cell_types,element.kind));end
    println(io,"FIELD FieldData 1\nTIME 1 ",length(times)," double")
    for (step,time) in enumerate(times)
        step==1 || print(io,' ');_gw_number(io,time,17)
    end
    println(io)
    println(io,"POINT_DATA ",points)
    if components==9
        # Legacy TENSORS are symmetric. A FIELD array retains all nine public
        # tensor components, including nonsymmetric input, for every time step.
        println(io,"FIELD ListData ",length(times))
        for step in eachindex(times)
            println(io,"step_",step-1," 9 ",points," double")
            _native_list_view_vtk_values(io,elements,step)
        end
    else
        for step in eachindex(times)
            if components==1
                println(io,"SCALARS step_",step-1," double 1\nLOOKUP_TABLE default")
            else
                println(io,"VECTORS step_",step-1," double")
            end
            _native_list_view_vtk_values(io,elements,step)
        end
    end
    return take!(io.io)
end

# Record family → MSH catalog family for list-view mesh export.
const _LIST_MSH_FAMILY=(point=:pnt,line=:lin,triangle=:tri,quadrangle=:qua,
    tetrahedron=:tet,hexahedron=:hex,prism=:pri,pyramid=:pyr)

# (family, node count) → Gmsh 4.15.2 type tag. Complete shapes win; the
# incomplete (serendipity) table then fills gaps like the 13-node quadratic
# pyramid (type 19). Higher-order incomplete pyramids have no upstream
# `MElement` class — Gmsh 4.15.2 itself rejects type 125 on import — so they
# are excluded from the table and fail as unsupported rather than emitting
# an unreadable file.
const _LIST_MSH_TYPE_TABLE=let table=Dict{Tuple{Symbol,Int},Int}()
    for serendipity in (false,true)
        for (tag,spec) in Elements.MSH_CATALOG
            spec.serendipity==serendipity || continue
            serendipity && spec.family===:pyr && spec.order>2 && continue
            key=(spec.family,spec.nnodes)
            haskey(table,key) || (table[key]=tag)
        end
    end
    table
end

# Mesh-based MSH 2.2 export of a list view, matching upstream's
# PViewDataList::writeMSH path: first-seen node table sharing, per-record
# element connectivity in stored node order (both left out under
# `PostProcessing.SaveMesh = 0`), an $InterpolationScheme section
# when the view binds family matrices, and one $ElementNodeData section per
# step (the section's component count comes from the first populated type in
# canonical order; rows emit the element's flat per-step value prefix).
#
# `PostProcessing.ForceNodeData` writes $NodeData instead, with the value that
# the last element at a node has there, and `ForceElementData` $ElementData,
# with the value at the first node of an element; neither has a scheme.
function _native_list_view_msh_payload(view,elements,times,caller;
        name=view.name,scheme::Bool=true,save_mesh::Bool=true,force::Symbol=:none)
    view=_view_data_owner(view)
    interp=scheme && force===:none ? view.interp : Dict{Int32,Vector{Matrix{Float64}}}()
    io=IOBuffer()
    println(io,"\$MeshFormat");println(io,"2.2 0 8");println(io,"\$EndMeshFormat")
    tags=Dict{NTuple{3,Float64},Int32}();nodes=NTuple{3,Float64}[]
    connectivity=Vector{Int32}[]
    for element in elements
        ids=Int32[]
        for column in axes(element.coords,2)
            key=(element.coords[1,column],element.coords[2,column],
                 element.coords[3,column])
            push!(ids,get!(tags,key) do
                push!(nodes,key);Int32(length(nodes))
            end)
        end
        push!(connectivity,ids)
    end
    save_mesh && println(io,"\$Nodes\n",length(nodes))
    for (tag,(x,y,z)) in enumerate(nodes)
        save_mesh && @printf(io,"%d %.16g %.16g %.16g\n",tag,x,y,z)
    end
    save_mesh && println(io,"\$EndNodes\n\$Elements\n",length(elements))
    for (tag,(element,ids)) in enumerate(zip(elements,connectivity))
        family=_LIST_MSH_FAMILY[element.kind]
        msh=get(_LIST_MSH_TYPE_TABLE,(family,size(element.coords,2)),0)
        msh==0 && throw(ArgumentError(
            "$caller: no supported MSH element type for a $(element.kind) " *
            "record with $(size(element.coords,2)) geometry nodes"))
        save_mesh || continue
        print(io,tag,' ',msh," 2 1 1")
        for node in ids;print(io,' ',node);end
        println(io)
    end
    save_mesh && println(io,"\$EndElements")
    if !isempty(interp)
        println(io,"\$InterpolationScheme\n\"INTERPOLATION_SCHEME\"")
        println(io,length(interp))
        for code in sort!(collect(keys(interp)))
            matrices=interp[code]
            length(matrices)>=2 || throw(ArgumentError(
                "$caller: malformed interpolation matrices for family $code"))
            # Upstream's MSH writer emits the two value matrices.
            println(io,code);println(io,2)
            for matrix in matrices[1:2]
                matrix isa AbstractMatrix && size(matrix,1)>=1 &&
                    size(matrix,2)>=1 || throw(ArgumentError(
                        "$caller: malformed interpolation matrices for family $code"))
                println(io,size(matrix,1),' ',size(matrix,2))
                for row in axes(matrix,1)
                    for column in axes(matrix,2)
                        @printf(io,"%.16g ",matrix[row,column])
                    end
                    println(io)
                end
            end
        end
        println(io,"\$EndInterpolationScheme")
    end
    # The shared section component count is the first populated canonical
    # type's; rows carry that many components per declared value node —
    # extra components of wider records keep upstream's flat-prefix
    # truncation, narrower records are zero-padded.
    components=0
    for type_key in view.list_types
        get(view.list_counts,type_key,0)>0 || continue
        layout=Post._pos_list_record_layout(view.interp,type_key)
        layout===nothing && throw(ArgumentError(
            "$caller: unsupported list data type $type_key"))
        components=layout.ncomp;break
    end
    section=force===:node ? "NodeData" : force===:element ? "ElementData" : "ElementNodeData"
    holder=Vector{Tuple{Int,Int}}(undef,force===:node ? length(nodes) : 0)
    force===:node && for (e,ids) in enumerate(connectivity),(slot,node) in enumerate(ids)
        holder[node]=(e,slot)
    end
    for (index,time) in enumerate(times)
        println(io,"\$",section)
        strings=String["\""*name*"\""]
        isempty(interp) || push!(strings,"\"INTERPOLATION_SCHEME\"")
        println(io,length(strings));foreach(line->println(io,line),strings)
        println(io,1);@printf(io,"%.16g\n",time)
        println(io,3);println(io,index-1);println(io,components)
        println(io,force===:node ? length(nodes) : length(elements))
        if force!==:none
            for row in 1:(force===:node ? length(nodes) : length(elements))
                e,slot=force===:node ? holder[row] : (row,1)
                print(io,row)
                values=elements[e].values
                first=components*size(values,2)*(index-1)+components*(slot-1)
                for j in 1:components
                    @printf(io," %.16g",get(values,first+j,0.0))
                end
                println(io)
            end
            println(io,"\$End",section)
            continue
        end
        for (tag,element) in enumerate(elements)
            nval=size(element.values,2)
            print(io,tag,' ',nval)
            width=nval*components
            flat=vec(@view element.values[:,:,index])
            for column in 1:width
                @printf(io," %.16g",column<=length(flat) ? flat[column] : 0.0)
            end
            println(io)
        end
        println(io,"\$EndElementNodeData")
    end
    return take!(io)
end

function _native_list_view_payload(view,extension,caller;name=view.name)
    if extension==".pos"
        parsed=_native_list_view_pos(view,caller;name)
        io=IOBuffer();Post.write_pos(io,parsed)
        return take!(io)
    end
    elements=_native_list_view_records(view,caller)
    times=isempty(elements) ? Float64[] : _native_list_view_times(view)
    extension==".txt" && return _native_list_view_text_payload(elements,times,' ')
    extension==".csv" && return _native_list_view_text_payload(elements,times,',')
    extension==".vtk" && return _native_list_view_vtk_payload(elements,times,caller)
    extension==".msh" || throw(ArgumentError("$caller: unsupported list export format"))
    scheme=!iszero(get(OPTIONS,"PostProcessing.SaveInterpolationMatrices",1.0))
    save_mesh=!iszero(get(OPTIONS,"PostProcessing.SaveMesh",1.0))
    return _native_list_view_msh_payload(view,elements,times,caller;name,scheme,save_mesh,
        force=!iszero(OPTIONS["PostProcessing.ForceNodeData"]) ? :node :
            !iszero(OPTIONS["PostProcessing.ForceElementData"]) ? :element : :none)
end

include("APINativeModelViewFormats.jl")

function _view_write(tag,filename,append=false)
    caller="API.view.write"
    filename isa AbstractString || throw(ArgumentError("$caller: fileName must be a string"))
    append_value=_mesh_query_bool(append,caller,"append")
    return lock(STATE_LOCK) do
        _slot_capture_locked!()
        # Aliases export the shared data under their own per-view name.
        name=_session_view(tag,caller).name
        view=_view_data_owner(_session_view(tag,caller))
        extension=lowercase(splitext(filename)[2])
        extension in (".msh",".pos",".txt",".csv",".vtk") || throw(ArgumentError(
            "$caller: this view export format is not implemented"))
        if isempty(view.model_step_ranges)
            extension in (".msh",".pos",".txt",".csv",".vtk") || throw(ArgumentError(
                "$caller: list-based views support .pos, .msh, .txt, .csv and .vtk export"))
            extension==".vtk" && append_value && throw(ArgumentError(
                "$caller: appending list data to a VTK file is not supported"))
            extension==".msh" && append_value && throw(ArgumentError(
                "$caller: appending list data to a MSH file is not supported"))
            if extension==".pos" && !isempty(view.interp)
                message="Cannot export datasets with interpolation matrices in "*
                    "old POS format: consider using the new mesh-based format "*
                    "instead, or select 'Adapt post-processing data' before exporting"
                NATIVE_LOOKUP_QUERY_ERRORS[]+=1
                NATIVE_MSG_LAST_ERROR[]=message
                _native_diagnostic_emit_locked(:error,message)
                throw(ArgumentError(message))
            end
            if extension==".msh"
                msh_version=get(OPTIONS,"Mesh.MshFileVersion",4.1)
                msh_version!=2.2 && _native_diagnostic_emit_locked(:warning,
                    "Mesh-based export of list-based datasets not available "*
                    "with MSH $(msh_version): using MSH 2.2")
            end
            bytes=_native_list_view_payload(view,extension,caller;name)
            # `Post.write_pos` already ends its lines with the platform's text-mode
            # terminator; converting them again wrote "\r\r\n" on Windows.
            Sys.iswindows() && extension!=".pos" &&
                (bytes=Vector{UInt8}(codeunits(replace(String(bytes),"\n"=>"\r\n"))))
            _native_diagnostic_emit_locked(:info,"Writing '$filename'...")
            if !iszero(get(OPTIONS,"PostProcessing.Binary",0.0))
                message=extension==".pos" ? "Only parsed .pos files can be exported for this view type" :
                    "Only ASCII list data can be exported in $extension format"
                _native_diagnostic_emit_locked(:warning,message)
            end
            Base.open(filename,append_value ? "a" : "w") do stream;write(stream,bytes);end
            _native_diagnostic_emit_locked(:info,"Done writing '$filename'")
            return nothing
        end
        isempty(view.list_types) || throw(ArgumentError(
            "$caller: exporting a view containing both list and model data is not implemented"))
        model_msh=extension==".msh"
        version=get(OPTIONS,"Mesh.MshFileVersion",4.1)
        binary=!iszero(get(OPTIONS,"PostProcessing.Binary",0.0))
        model_msh && (version=Elements._msh_format(Float64(version),binary))
        !model_msh || version in (2.2,4.1) || throw(ArgumentError(
            "$caller: views are saved in MSH 2.2 and 4.1 files only"))
        save_mesh=!iszero(get(OPTIONS,"PostProcessing.SaveMesh",1.0))
        scheme=!iszero(get(OPTIONS,"PostProcessing.SaveInterpolationMatrices",1.0))
        for kind in ("NodeData","ElementData")
            model_msh && !iszero(OPTIONS["PostProcessing.Force"*kind]) && view.model_kind!=kind &&
                _native_diagnostic_emit_locked(:warning,
                    "Cannot force $kind for this dataset: saving native data")
        end
        groups=_native_view_writer_groups(view,filename)
        # A generator asks Julia to infer its element type before iteration.
        # Inferring the full model-to-mesh assembly here makes even a tiny
        # first export compile the geometry query graph under --compile=min.
        plans=Vector{NamedTuple{(:group,:mesh),Tuple{eltype(groups),MixedMesh}}}()
        sizehint!(plans,length(groups))
        for group in groups
            push!(plans,(group=group,mesh=_native_view_writer_mesh(group.slot,caller)))
        end
        # Prevalidate all held rows, including mutable-vector revalidation,
        # before a target is opened. Live-object errors publish native prefixes.
        for plan in plans,key in plan.group.keys
            _native_view_writer_section(view,key;scheme=model_msh && scheme,name)
        end
        if extension in (".csv",".vtk")
            append_value && throw(ArgumentError("$caller: appending model data in $extension format is not supported"))
            publications=_native_model_view_publications(view,plans,filename,extension,caller)
            _native_diagnostic_emit_locked(:info,"Writing '$filename'...")
            length(publications)>1 && _native_diagnostic_emit_locked(:info,
                "Exporting multi-mesh view in separate files")
            binary && _native_diagnostic_emit_locked(:warning,
                "Only ASCII model data can be exported in $extension format")
            for publication in publications
                bytes=!Sys.iswindows() ? publication.bytes :
                    Vector{UInt8}(codeunits(replace(String(publication.bytes),"\n"=>"\r\n")))
                Base.open(publication.path,"w") do stream;write(stream,bytes);end
            end
            _native_diagnostic_emit_locked(:info,"Done writing '$filename'")
            return nothing
        end
        _native_diagnostic_emit_locked(:info,"Writing '$filename'...")
        if !model_msh
            result=_native_view_writer_text_payload(view,plans;extension,name)
            if result.error!==nothing
                NATIVE_LOOKUP_QUERY_ERRORS[]+=1;NATIVE_MSG_LAST_ERROR[]=result.error
                _native_diagnostic_emit_locked(:error,result.error)
                throw(ArgumentError(result.error))
            end
            if extension==".pos"
                interpolation=_native_view_interpolation_history(view.model_contexts)
                present=interpolation===nothing ?
                    any(plan->any(block->!isempty(block.nodes),plan.mesh.blocks),plans) : !isempty(interpolation)
                present && _native_diagnostic_emit_locked(:warning,
                    "Discarding interpolation matrices when saving in .pos format")
                binary && _native_diagnostic_emit_locked(:warning,
                    "Only parsed .pos files can be exported for this view type")
            end
            bytes=!Sys.iswindows() ? result.bytes :
                Vector{UInt8}(codeunits(replace(String(result.bytes),"\n"=>"\r\n")))
            Base.open(filename,append_value && extension==".pos" ? "a" : "w") do io;write(io,bytes);end
            _native_diagnostic_emit_locked(:info,"Done writing '$filename'")
            return nothing
        end
        length(plans)>1 && _native_diagnostic_emit_locked(:info,
            "Exporting multi-mesh view in separate files")
        for plan in plans
            lookup=_native_view_writer_lookup!(plan.group.slot,plan.mesh,view.model_kind)
            result=_native_view_writer_payload(view,plan.group,plan.mesh;
                version,binary,save_mesh,scheme,lookup,name,
                preserve_numbering=!iszero(get(OPTIONS,"Mesh.PreserveNumberingMsh2",0.0)))
            bytes=binary || !Sys.iswindows() ? result.bytes :
                Vector{UInt8}(codeunits(replace(String(result.bytes),"\n"=>"\r\n")))
            Base.open(plan.group.path,append_value ? "a" : "w") do io;write(io,bytes);end
            if result.error!==nothing
                NATIVE_LOOKUP_QUERY_ERRORS[]+=1;NATIVE_MSG_LAST_ERROR[]=result.error
                _native_diagnostic_emit_locked(:error,result.error)
                throw(ArgumentError(result.error))
            end
        end
        _native_diagnostic_emit_locked(:info,"Done writing '$filename'")
        return nothing
    end
end

# Model-view interpolation belongs to the first successful model-data storage
# creation, and is replaced when a type change recreates that storage.
function _native_view_interpolation_history(contexts)
    history=nothing
    for context in values(contexts)
        value=get(context,:interpolation_msh,nothing)
        value===nothing && continue
        value isa Tuple && all(msh->msh isa Integer && !(msh isa Bool) && msh>0,value) ||
            throw(ArgumentError("model view: malformed interpolation birth history"))
        foreach(msh_spec,value)
        history===nothing ? (history=value) : history==value || throw(ArgumentError(
            "model view: interpolation birth history differs across allocated steps"))
    end
    return history
end

function _native_view_interpolation_types(view,slot)
    slot===nothing && throw(ArgumentError("model view: interpolation birth has no current model"))
    context=_plugin_view_mesh_context(view,slot,"model view interpolation birth")
    return _plugin_mesh_msh_types(context.mesh)
end

# Rational pyramid space: u^i v^j w^k/(1-w)^min(i,j),
# max(i,j)+k <= p. See Bergot, Cohen and Durufle, Higher-order
# finite elements for hybrid meshes using new nodal pyramidal elements.
# The quadratic serendipity space omits the base interior bubble.
function _native_view_writer_pyramid_basis(msh::Int)
    spec=msh_spec(msh)
    spec.family===:pyr && spec.order>=2 || throw(ArgumentError(
        "model view writer: this rational pyramid order is not implemented"))
    # Higher incomplete orders use the native edge-trace extension rather
    # than the complete Bergot lattice with a single missing base bubble.
    spec.serendipity && spec.order>2 &&
        return _native_view_writer_edge_pyramid_basis(spec.order)
    p=spec.order
    lattice=NTuple{3,Int}[(i,j,k) for i in 0:p for j in 0:p
        for k in 0:p-max(i,j) if !(spec.serendipity && i==p && j==p)]
    length(lattice)==spec.nnodes || throw(ArgumentError(
        "model view writer: rational pyramid space does not cover its nodes"))
    nodes=Elements.lagrange_nodes(msh);n=length(lattice)
    matrix=Matrix{Float64}(undef,n,n);exponents=Matrix{Int}(undef,n,3)
    for row in 1:n
        i,j,k=lattice[row];exponents[row,:].=(i,j,k)
        for column in 1:n
            u,v,w=nodes[:,column]
            matrix[row,column]=w==1.0 && max(i,j)>0 ? 0.0 :
                u^i*v^j*w^k/(1.0-w)^min(i,j)
        end
    end
    coefficients=matrix\Matrix{Float64}(I,n,n)
    return (family=6,coefficients,exponents)
end

# Expand the native incomplete pyramid's exact edge traces into the rational
# monomials understood by PosScheme. A raw term is u^a*v^b*w^c/(1-w)^d.
# Keeping rational coefficients until the final conversion avoids a sampled
# Vandermonde fit and expands the native basis before Float64 conversion.
function _native_view_pyramid_product(first,second)
    result=Dict{NTuple{4,Int},Rational{BigInt}}()
    for (a,x) in first,(b,y) in second
        (iszero(x) || iszero(y)) && continue
        key=ntuple(axis->a[axis]+b[axis],4)
        value=get(result,key,0//BigInt(1))+x*y
        iszero(value) ? delete!(result,key) : (result[key]=value)
    end
    return result
end

function _native_view_pyramid_add!(target,source,scale)
    for (key,value) in source
        iszero(value) && continue
        updated=get(target,key,0//BigInt(1))+scale*value
        iszero(updated) ? delete!(target,key) : (target[key]=updated)
    end
    return target
end

const _NATIVE_VIEW_EDGE_PYRAMID_BASES=Dict{Int,
    NamedTuple{(:family,:coefficients,:exponents),
        Tuple{Int,Matrix{Float64},Matrix{Int}}}}()
const _NATIVE_VIEW_EDGE_PYRAMID_LOCK=ReentrantLock()

function _native_view_writer_edge_pyramid_basis(p::Int)
    3<=p<=9 || throw(ArgumentError("model view writer: invalid incomplete pyramid order"))
    # The seven catalog orders have immutable reference bases. Internal
    # consumers only read these matrices; PosScheme copies its inputs.
    return lock(_NATIVE_VIEW_EDGE_PYRAMID_LOCK) do
        get!(_NATIVE_VIEW_EDGE_PYRAMID_BASES,p) do
            _native_view_build_edge_pyramid_basis(p)
        end
    end
end

function _native_view_build_edge_pyramid_basis(p::Int)
    primary=Dict{NTuple{4,Int},Rational{BigInt}}[]
    for (su,sv) in ((-1,-1),(1,-1),(1,1),(-1,1))
        push!(primary,Dict((0,0,0,0)=>1//BigInt(4),
            (0,0,1,0)=>-1//BigInt(4),(1,0,0,0)=>su//BigInt(4),
            (0,1,0,0)=>sv//BigInt(4),(1,1,0,1)=>(su*sv)//BigInt(4)))
    end
    push!(primary,Dict((0,0,1,0)=>1//BigInt(1)))
    functions=copy.(primary)
    for (edge,(first,second)) in enumerate(Elements._PYR_EDGES)
        du,dv,dw,offset=MeshFunctionSpaces._PYRAMID_EDGE_PARAMETERS[edge]
        parameter=Dict((1,0,0,0)=>Rational{BigInt}(du),
            (0,1,0,0)=>Rational{BigInt}(dv),(0,0,1,0)=>Rational{BigInt}(dw),
            (0,0,0,0)=>Rational{BigInt}(offset))
        for internal in 1:p-1
            polynomial=Dict((0,0,0,0)=>1//BigInt(1))
            for other in 1:p-1
                other==internal && continue
                factor=Dict(key=>p*value/(internal-other) for (key,value) in parameter)
                factor[(0,0,0,0)]-=other//BigInt(internal-other)
                polynomial=_native_view_pyramid_product(polynomial,factor)
            end
            trace=_native_view_pyramid_product(
                _native_view_pyramid_product(primary[first+1],primary[second+1]),
                polynomial)
            scale=BigInt(p)^2//BigInt(internal*(p-internal))
            for key in keys(trace);trace[key]*=scale;end
            push!(functions,trace)
            _native_view_pyramid_add!(functions[first+1],trace,-(p-internal)//BigInt(p))
            _native_view_pyramid_add!(functions[second+1],trace,-internal//BigInt(p))
        end
    end
    canonical=Dict{NTuple{3,Int},Rational{BigInt}}[]
    for function_terms in functions
        terms=Dict{NTuple{3,Int},Rational{BigInt}}()
        for ((a,b,c,d),value) in function_terms
            iszero(value) && continue
            power=min(a,b)-d
            power>=0 || error("model view writer: invalid rational pyramid exponent")
            for k in 0:power
                key=(a,b,c+k)
                terms[key]=get(terms,key,0//BigInt(1))+
                    value*binomial(power,k)*(-1)^k
            end
        end
        filter!(entry->!iszero(last(entry)),terms)
        push!(canonical,terms)
    end
    lattice=sort!(unique([key for terms in canonical for key in keys(terms)]))
    exponents=Matrix{Int}(undef,length(lattice),3)
    coefficients=zeros(Float64,length(functions),length(lattice))
    for (column,key) in enumerate(lattice)
        exponents[column,:].=key
        for row in eachindex(canonical)
            coefficients[row,column]=Float64(get(canonical[row],key,0//BigInt(1)))
        end
    end
    return (family=6,coefficients,exponents)
end
