# SPDX-FileCopyrightText: 1997-2025 C. Geuzaine, J.-F. Remacle
# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT AND GPL-2.0-or-later
# Contains Gmsh 4.15.2 adaptations: geo/GEdge.cpp; geo/GFace.cpp; meshCompound.
# Julia adaptation/changes: Tessella contributors, 2026.
# Licenses apply to their respective portions; see LICENSES/README.md and NOTICES.md#gmsh.

# ---- compounds in a generation pass (`src/geometry/ModelCompounds.jl`) ---------

_higher_node(assembly,tag)=assembly.nodes[assembly.node_positions[tag]]

# After the Curves have their lines: those of the members of a compound become the
# geometry of its Curve, which is meshed with the ordinary sizes. A compound Curve
# of an earlier pass has its geometry and was meshed with the other Curves.
function _dim01_compound_curves!(assembly,m,options,first_nodes;done=nothing,
                                 geometry_birth=nothing,curve_births=nothing)
    compounds=Model._model_compounds(m,1)
    isempty(compounds) && return nothing
    caller=assembly.caller
    lines=Dict{Int,Vector{NTuple{2,UInt64}}}(member=>NTuple{2,UInt64}[]
        for members in compounds for member in members)
    for cell in assembly.cells
        cell.owner[1]==1 && haskey(lines,Int(cell.owner[2])) || continue
        a,b=cell.nodes
        push!(lines[Int(cell.owner[2])],(assembly.nodes[a].tag,assembly.nodes[b].tag))
    end
    for members in compounds
        tag=Model._model_compound_tag(members)
        Model._model_compound_groups!(m,1,members,tag)
        chain=NTuple{2,UInt64}[line for member in members for line in lines[member]]
        isempty(chain) && continue
        Model._model_discrete_curve_geometry(m,tag)===nothing || continue
        Model._model_compound_curve_geometry!(m,members,chain,
            node->_higher_node(assembly,node).point,node->_higher_node(assembly,node).owner,caller)
        result=Model._model_mesh_curve!(m,tag,options,caller;_native_producer=true)
        result isa Symbol && continue
        birth=result isa Model._ModelNativeCurveGrade ? result : nothing
        params=birth===nothing ? result : birth.parameters
        m.curve_params[tag]=params
        done===nothing || push!(done,(1,Int32(tag)))
        geometry_parameters=geometry_birth===nothing ? params :
            _dim01_geometry_curve_parameters!(geometry_birth,m,tag,params,options,caller)
        _dim01_emit_curve!(assembly,m,tag,params,first_nodes;geometry_birth,
            geometry_parameters,curve_births,endpoint_counts=_dim01_curve_endpoint_counts(m),birth)
    end
    _dim01_renew_physicals!(assembly,m,1,keys(lines))
    return nothing
end

# An edge between cells of two members of a compound lies on no Curve. It stays
# with the first of them.
function _higher_settle_compound_edges!(conflicts,edges,m)
    isempty(conflicts) || isempty(m.meshing.compounds) || filter!(conflicts) do edge
        dimension,tag=edges[edge]
        return !(dimension==2 && Model._model_compound_face(m,Int(tag))!==nothing)
    end
    return nothing
end

# The groups of these entities have changed.
function _dim01_renew_physicals!(assembly,m,dimension,tags)
    memo=_dim01_physical_memo()
    for cell in assembly.cells
        cell.owner[1]==dimension && Int(cell.owner[2]) in tags || continue
        cell.physical=_dim01_physical!(memo,m,cell.owner)
    end
    return nothing
end

# The product of one Surface with its own sizes. The Points and Curves embedded in
# a member of a compound are embedded in the compound only.
function _higher_single_surface_product(m,tag,options;arguments...)
    Model._in_compound(m,2,tag) || return Base.inferencebarrier(mesh_model_surface)(m,tag;
        _mesh1d_options=options,arguments...)
    embedded=pop!(m.embeds,(2,tag),nothing)
    try
        return Base.inferencebarrier(mesh_model_surface)(m,tag;
            _mesh1d_options=Model._model_compound_options(m,options),arguments...)
    finally
        embedded===nothing || (m.embeds[(2,tag)]=embedded)
    end
end

# The Surfaces of the pass that are meshed one by one, and the compounds. A
# compound needs all its members in the pass.
function _higher_surface_schedule(m,meshed)
    selected=Set(meshed)
    compounds=filter(members->all(in(selected),members),Model._model_compounds(m,2))
    whole=Set(Model._model_compound_tag(members) for members in compounds)
    return Vector{Int}[[tag] for tag in sort(meshed) if !(tag in whole)],compounds
end

# The triangles of each member as node tags, in the order of the members.
function _higher_compound_triangles(assembly,members)
    index=Dict{Int32,Int}(Int32(member)=>slot for (slot,member) in enumerate(members))
    parts=[NTuple{3,UInt64}[] for _ in members]
    for cell in assembly.cells
        cell.owner[1]==2 || continue
        slot=get(index,cell.owner[2],0)
        slot==0 && continue
        cell.msh==2 || throw(ArgumentError("$(assembly.caller): Surface[$(members[slot])] " *
            "of a compound has quadrangles; a compound is made of triangles"))
        a,b,c=cell.nodes
        push!(parts[slot],(assembly.nodes[a].tag,assembly.nodes[b].tag,assembly.nodes[c].tag))
    end
    return parts
end

# GFace.cpp: meshCompound for every compound, after the Surfaces have their
# meshes. `merge!` publishes the product of a discrete Surface.
function _higher_mesh_compounds!(merge!,assembly,m,compounds,options,input,scope;
        size_field,discarded,done,emitted,ranks,old_supports,geometry_parts,geometry_cells,
        constructor_inputs,live)
    caller=assembly.caller
    classify=m.meshing.compound_classify==1
    meshes=map(members->(members,_higher_compound_triangles(assembly,members)),compounds)
    # With Mesh.CompoundClassify the members lose the cells of their own mesh.
    if classify
        for members in compounds,member in members
            owner=(2,Int32(member))
            delete!(constructor_inputs,owner);delete!(done,owner);delete!(emitted,owner)
        end
        whole=Dict{Tuple{Int,Int32},Tuple{Int,Int32}}((2,Int32(member))=>
            (2,Int32(Model._model_compound_tag(members))) for members in compounds for member in members)
        geometry_parts===nothing || filter!(part->!haskey(whole,(2,Int32(part[1]))),geometry_parts)
        filter!(cell->!haskey(whole,cell.owner),assembly.cells)
        # Their nodes are on no cell from now on and must not count as nodes of
        # the members' new mesh.
        for (row,node) in enumerate(assembly.nodes)
            owner=get(whole,node.owner,nothing)
            owner===nothing || (assembly.nodes[row]=_Dim01Node(node.tag,node.point,owner,nothing))
        end
        assembly.edits+=1
    end
    finished=Any[]
    for (members,parts) in meshes
        tag=Model._model_compound_topology!(m,members,caller)
        triangles=reduce(vcat,parts)
        isempty(triangles) && continue
        param=Model._model_compound_face_geometry!(m,members,triangles,
            node->_higher_node(assembly,node).point,caller)
        push!(discarded,(2,Int32(tag)))
        ranks===nothing || _higher_complete_ranks!(ranks,assembly)
        input=_higher_assembly_authority(assembly,m,done;ranks,old_supports)
        live===nothing || (input=_higher_live_seed!(live,assembly,input))
        product=Base.inferencebarrier(mesh_model_surface)(m,tag;size_field,_mesh_input=input,
            _mesh1d_options=options,_mesh_node_high_water=assembly.node_max,
            _return_surface_production=true,_mesh_element_high_water=assembly.cell_max)
        input,scope=merge!(tag,product,input,scope)
        push!(finished,(members,tag,param,parts))
    end
    classify || return input,scope
    for (members,tag,param,parts) in finished
        _higher_classify_compound!(assembly,m,members,tag,param,parts)
        delete!(constructor_inputs,(2,Int32(tag)))
        geometry_parts===nothing || filter!(part->part[1]!=tag,geometry_parts)
        for member in members
            push!(done,(2,Int32(member)))
            Model._model_clear_orientation_flip!(m,member)
        end
    end
    # The nodes get parameters on the members, which they had on the compound.
    _higher_native_parameters!(assembly,m)
    ranks===nothing || _higher_complete_ranks!(ranks,assembly)
    input=_higher_assembly_authority(assembly,m,done;ranks,old_supports)
    if geometry_parts!==nothing
        cells=geometry_cells===nothing ? nothing : Dict(cell.tag=>cell for cell in assembly.cells)
        for (members,_,_,_) in finished,member in sort(members)
            part=_higher_retained_surface_part(input,assembly,(2,Int32(member)),cells,geometry_cells)
            part===nothing || push!(geometry_parts,part)
        end
        sort!(geometry_parts;by=first)
    end
    # The cells of a member are its constructor vector, as if it had made them.
    for (members,_,_,_) in finished,member in members
        product=Model._model_mesh_product(input,2,member;caller,producer_order=true)
        product isa MixedMesh && any(block->!isempty(block.nodes),product.blocks) || continue
        constructor_inputs[(2,Int32(member))]=product
    end
    live===nothing || (input=_higher_live_seed!(live,assembly,input))
    return input,scope
end

# Mesh.CompoundClassify=1: a node inside the compound goes to the member whose
# triangle holds its parameters, and a triangle to the member of its first such
# node, else to the first member. Each member keeps the orientation it had.
function _higher_classify_compound!(assembly,m,members,tag,param,parts)
    owner=(2,Int32(tag))
    slot_of=Int[slot for (slot,triangles) in enumerate(parts) for _ in triangles]
    triangles=reduce(vcat,parts)
    place(node)=_higher_node(assembly,node).point
    seat=Dict{Int32,Int}()
    used=Set{Int32}(row for cell in assembly.cells if cell.owner==owner for row in cell.nodes)
    for row in sort!(collect(used))
        node=assembly.nodes[row]
        node.owner==owner || continue
        parameter=node.parameter
        t=parameter===nothing || length(parameter)<2 ? 0 :
            Model._discrete_face_locate(param,Float64(parameter[1]),Float64(parameter[2]))
        t==0 || (seat[row]=t)
        member=members[t==0 ? 1 : slot_of[t]]
        assembly.nodes[row]=_Dim01Node(node.tag,node.point,(2,Int32(member)),nothing)
    end
    normal(a,b,c)=Model.Mesh2D._gmsh_cross3(Model.Mesh2D._gmsh_sub3(b,a),Model.Mesh2D._gmsh_sub3(c,a))
    agreement=Dict{Int32,Float64}()
    cells=Int[]
    memo=_dim01_physical_memo()
    for (index,cell) in enumerate(assembly.cells)
        cell.owner==owner || continue
        push!(cells,index)
        slot=findfirst(row->assembly.nodes[row].owner[1]==2,cell.nodes)
        member=slot===nothing ? (2,Int32(first(members))) : assembly.nodes[cell.nodes[slot]].owner
        cell.owner=member
        cell.physical=_dim01_physical!(memo,m,member)
        t=slot===nothing ? 0 : get(seat,cell.nodes[slot],0)
        t==0 && continue
        a,b,c=cell.nodes
        n=normal(assembly.nodes[a].point,assembly.nodes[b].point,assembly.nodes[c].point)
        old=normal(place(triangles[t][1]),place(triangles[t][2]),place(triangles[t][3]))
        value=Model.Mesh2D._gmsh_dot3(Model.Mesh2D._gmsh_normalize3(n),Model.Mesh2D._gmsh_normalize3(old))
        agreement[member[2]]=get(agreement,member[2],0.0)+value
    end
    for index in cells
        cell=assembly.cells[index]
        get(agreement,cell.owner[2],1.0)<0 || continue
        cell.nodes=cell.nodes[_mixed_reverse_permutation(cell.msh)]
    end
    assembly.edits+=1
    return nothing
end
