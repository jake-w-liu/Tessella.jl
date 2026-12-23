# Gmsh 4.15.2 src/mesh/meshRefine.cpp: complete order-two support nodes
# followed by family-preserving linear subdivision. The pyramid transition
# produces four pyramids and eight tetrahedra, with matching boundary faces.
const _MIXED_REFINE_TEMPLATES=Dict(
    1=>((1,((1,3),(3,2))),),
    2=>((2,((1,4,6),(4,5,6),(4,2,5),(6,5,3))),),
    3=>((3,((1,5,9,8),(5,2,6,9),(9,6,3,7),(8,9,7,4))),),
    4=>((4,((1,5,7,8),(5,2,6,10),(7,6,3,9),(8,10,9,4),
            (5,7,8,10),(5,10,6,7),(7,8,10,9),(7,9,10,6))),),
    5=>((5,((1,9,21,10,11,22,27,23),(11,22,27,23,5,17,26,18),
            (9,2,12,21,22,13,24,27),(22,13,24,27,17,6,19,26),
            (10,21,14,4,23,27,25,16),(23,27,25,16,18,26,20,8),
            (21,12,3,14,27,24,15,25),(27,24,15,25,26,19,7,20))),),
    6=>((6,((1,7,8,9,16,17),(9,16,17,4,13,14),
            (7,2,10,16,11,18),(16,11,18,13,5,15),
            (8,10,3,17,18,12),(17,18,12,14,15,6),
            (10,8,7,18,17,16),(18,17,16,15,14,13))),),
    7=>((7,((1,6,14,7,8),(6,2,9,14,10),(14,9,3,11,12),(7,14,11,4,13))),
        (4,((8,10,13,5),(10,12,13,5),(10,13,12,14),(8,13,10,14),
            (8,10,6,14),(10,12,9,14),(13,11,12,14),(8,7,13,14)))),
    15=>((15,((1,),)),))

include("APIMixedSubdivideTables.jl")

# Mesh.SubdivisionAlgorithm 1 (splitIntoQuads) and 2 (splitIntoHexas) of
# meshRefine.cpp: triangles become three quadrangles around a centre node;
# with 2, tetrahedra become four hexahedra (four face centres and a cell
# centre), prisms six (two triangle-face centres and a cell centre) and
# pyramids the 88 hexahedra of `subdivide_pyramid`. The added nodes are the
# extra stencils below (rows after the order-two nodes of each element type).
const _THIRD=1/3
_mixed_subdivide_face(a,b,c)=[(a,_THIRD),(b,_THIRD),(c,_THIRD)]

# Schneiders point i (0-based) as a pyramid14 row, or 0 for a point Gmsh adds.
const _SCHNEIDERS_ROWS=Dict(29=>1,27=>2,3=>3,5=>4,102=>5,28=>6,101=>7,26=>8,
    97=>9,24=>10,4=>11,0=>12,2=>13,104=>14,25=>15,95=>16,1=>17,99=>18)

function _mixed_subdivide_pyramid_points()
    rows=copy(_SCHNEIDERS_ROWS)
    stencils=Vector{Vector{Tuple{Int,Float64}}}()
    # Gmsh's pyramid map (u,v,w) = (z_i, x_i, y_i/1.414213) on its linear
    # pyramid, whose base is [-1,1]^2 at w = 0 and apex (0,0,1).
    for i in 0:104
        haskey(rows,i) && continue
        u=_SCHNEIDERS_Z[i+1];v=_SCHNEIDERS_X[i+1];w=_SCHNEIDERS_Y[i+1]/1.414213
        scale=4*(1-w)
        weights=((1-u-w)*(1-v-w)/scale,(1+u-w)*(1-v-w)/scale,
                 (1+u-w)*(1+v-w)/scale,(1-u-w)*(1+v-w)/scale,w)
        push!(stencils,[(row,weights[row]) for row in 1:5 if !iszero(weights[row])])
        rows[i]=18+length(stencils)
    end
    hexes=ntuple(88) do j
        ntuple(k->rows[_SCHNEIDERS_CONNECT[k][j]],8)
    end
    return stencils,hexes
end
const _MIXED_SUBDIVIDE_PYRAMID=_mixed_subdivide_pyramid_points()

function _mixed_subdivide_stencils(msh::Int,split::Int)
    split==0 && return ()
    family=msh_family(msh)
    family===:tri && return (_mixed_subdivide_face(1,2,3),)
    split==2 || return ()
    if family===:tet
        return (_mixed_subdivide_face(1,3,2),_mixed_subdivide_face(1,2,4),
            _mixed_subdivide_face(1,4,3),_mixed_subdivide_face(4,2,3),
            [(row,0.25) for row in 1:4])
    elseif family===:pri
        return (_mixed_subdivide_face(1,3,2),_mixed_subdivide_face(4,5,6),
            [(row,1/6) for row in 1:6])
    elseif family===:pyr
        return (_mixed_subdivide_face(1,2,5),_mixed_subdivide_face(2,3,5),
            _mixed_subdivide_face(3,4,5),_mixed_subdivide_face(4,1,5),
            _MIXED_SUBDIVIDE_PYRAMID[1]...)
    end
    return ()
end

function _mixed_refine_templates(split::Int)
    split==0 && return _MIXED_REFINE_TEMPLATES
    templates=copy(_MIXED_REFINE_TEMPLATES)
    templates[2]=((3,((1,4,7,6),(4,2,5,7),(6,7,5,3))),)
    split==2 || return templates
    templates[4]=((5,((1,5,11,7,8,12,15,13),(5,2,6,11,12,10,14,15),
                      (7,11,6,3,13,15,14,9),(4,10,12,8,9,14,15,13))),)
    templates[6]=((5,((1,7,19,8,9,16,21,17),(2,10,19,7,11,18,21,16),
                      (3,8,19,10,12,17,21,18),(9,16,21,17,4,13,20,14),
                      (11,18,21,16,5,15,20,13),(12,17,21,18,6,14,20,15))),)
    templates[7]=((5,_MIXED_SUBDIVIDE_PYRAMID[2]),)
    return templates
end

function _mixed_refine_limit(value,name)
    (value isa Integer && !(value isa Bool)) || throw(ArgumentError(
        "API.mesh.refine: $name must be an integer other than Bool"))
    0<=value<=typemax(Int32) || throw(ArgumentError(
        "API.mesh.refine: $name must lie in 0:$(typemax(Int32))"))
    return Int(value)
end

# Support identities of one size, as sorted (node, weight) terms. A support is
# an edge, a face or a cell centre of the elevated mesh; the tuples are plain
# values, so counting them allocates nothing per cell.
_mixed_refine_support_set(::Val{K}) where K=Set{NTuple{K,Tuple{Int32,Float64}}}()

@inline function _mixed_refine_sorted_terms(terms::NTuple{K,T}) where {K,T}
    for last in 2:K
        slot=last
        while slot>1 && isless(terms[slot],terms[slot-1])
            upper=terms[slot];lower=terms[slot-1]
            terms=Base.setindex(Base.setindex(terms,lower,slot),upper,slot-1)
            slot-=1
        end
    end
    return terms
end

function _mixed_refine_count_supports!(set::Set{NTuple{K,Tuple{Int32,Float64}}},
        cells::Matrix{Int32},rows::NTuple{K,Int},weights::NTuple{K,Float64},
        found::Int,primary::Int,node_limit,caller) where K
    for column in axes(cells,2)
        key=_mixed_refine_sorted_terms(ntuple(term->(cells[rows[term],column],weights[term]),Val(K)))
        before=length(set);push!(set,key)
        found+=length(set)-before
        primary+found<=node_limit || throw(ArgumentError(
            "$caller: output requires more than max_nodes=$node_limit"))
    end
    return found
end

# The usual support: an edge whose two ends weigh the same. Its identity is the
# unordered pair of rows, packed into one word.
function _mixed_refine_count_edges!(set::Set{UInt64},cells::Matrix{Int32},
        first_row::Int,second_row::Int,found::Int,primary::Int,node_limit,caller)
    for column in axes(cells,2)
        low,high=minmax(cells[first_row,column],cells[second_row,column])
        before=length(set);push!(set,(UInt64(low)<<32)|UInt64(high))
        found+=length(set)-before
        primary+found<=node_limit || throw(ArgumentError(
            "$caller: output requires more than max_nodes=$node_limit"))
    end
    return found
end

function _mixed_refine_plan(mesh,node_limit,cell_limit,caller;split::Int=0)
    counts=Dict{Int,Int}()
    total=0
    table=_mixed_refine_templates(split)
    for (msh,cells,_) in _cache_native_blocks(mesh)
        templates=get(table,msh,nothing)
        templates===nothing && throw(ArgumentError(
            "$caller: refinement is unavailable for element type $msh"))
        for (target,children) in templates
            count=Refine._checked_mul(length(children),size(cells,2),"output cell")
            counts[target]=Refine._checked_add(get(counts,target,0),count,"output cell")
            total=Refine._checked_add(total,count,"output cell")
        end
    end
    total<=typemax(Int32) || throw(ArgumentError("$caller: output cell count exceeds Int32 indexing"))
    total<=cell_limit || throw(ArgumentError(
        "$caller: output requires $total cells, exceeding max_cells=$cell_limit"))
    for (msh,count) in counts
        entries=Refine._checked_mul(Elements.msh_num_nodes(msh),count,"connectivity entry")
        Refine._checked_mul(entries,sizeof(Int32),"connectivity byte")
        Refine._checked_mul(count,sizeof(Int32),"cell tag byte")
    end
    nnodes(mesh)<=node_limit || throw(ArgumentError(
        "$caller: primary nodes exceed max_nodes=$node_limit"))
    # Count the exact same weighted support identities as quadratic elevation;
    # topology, rather than coordinate equality, shares all edge/face nodes.
    # Two supports are the same when they have the same sorted (node, weight)
    # terms, so they are counted per size, and equal-weight edges per weight.
    edges=Dict{Float64,Set{UInt64}}()
    supports=Dict{Int,Any}()
    found=0
    for (msh,cells,_) in _cache_native_blocks(mesh)
        msh==15 && continue
        family=msh_spec(msh).family
        reference=Elements.lagrange_nodes(msh_type(family,2))
        for slot in size(cells,1)+1:size(reference,2)
            weights=MeshFunctionSpaces._first_order_values(Val(family),
                reference[1,slot],reference[2,slot],reference[3,slot],caller,slot)
            nonzero=findall(!iszero,collect(weights))
            terms=Float64[weights[j] for j in nonzero]
            if length(nonzero)==2 && terms[1]==terms[2] && nnodes(mesh)<=typemax(Int32)
                found=_mixed_refine_count_edges!(get!(()->Set{UInt64}(),edges,terms[1]),
                    cells,nonzero[1],nonzero[2],found,nnodes(mesh),node_limit,caller)
            else
                size_class=Val(length(nonzero))
                set=get!(()->_mixed_refine_support_set(size_class),supports,length(nonzero))
                found=_mixed_refine_count_supports!(set,cells,Tuple(nonzero),Tuple(terms),
                    found,nnodes(mesh),node_limit,caller)
            end
        end
        for stencil in _mixed_subdivide_stencils(Int(msh),split)
            set=get!(()->_mixed_refine_support_set(Val(length(stencil))),supports,length(stencil))
            found=_mixed_refine_count_supports!(set,cells,Tuple(first.(stencil)),
                Tuple(last.(stencil)),found,nnodes(mesh),node_limit,caller)
        end
    end
    nodes=Refine._checked_add(nnodes(mesh),found,"output node")
    nodes<=typemax(Int32) || throw(ArgumentError("$caller: output node count exceeds Int32 indexing"))
    Refine._checked_mul(Refine._checked_mul(3,nodes,"coordinate entry"),sizeof(Float64),"coordinate byte")
    return counts,nodes
end

function _mixed_refine_certify(coords,cells,column,msh,orientation,caller)
    if msh in (4,5,6,7)
        for tet in Model._EXTRUDE_CELL_TETS[msh]
            p=ntuple(j->ntuple(axis->coords[axis,cells[tet[j],column]],3),4)
            exact=Model.orient3(p...)
            volume=Model.tet_signed_volume(p...)
            exact!=0 && isfinite(volume) && volume!=0 && sign(volume)==orientation ||
                throw(ArgumentError("$caller: refined volume cell is folded or degenerate"))
        end
    elseif msh in (2,3)
        for tri in (msh==2 ? ((1,2,3),) : ((1,2,3),(1,3,4)))
            pa,pb,pc=(ntuple(axis->coords[axis,cells[k,column]],3) for k in tri)
            u=ntuple(k->pb[k]-pa[k],3);v=ntuple(k->pc[k]-pa[k],3)
            normal=(u[2]*v[3]-u[3]*v[2],u[3]*v[1]-u[1]*v[3],u[1]*v[2]-u[2]*v[1])
            all(isfinite,normal) && any(!iszero,normal) || throw(ArgumentError(
                "$caller: refined surface cell is degenerate"))
        end
    elseif msh==1
        first_node,last_node=cells[1,column],cells[2,column]
        any(axis->coords[axis,first_node]!=coords[axis,last_node],1:3) || throw(ArgumentError(
            "$caller: refined segment is below Float64 coordinate resolution"))
    end
    return nothing
end

function _mixed_refine_unclassified(mesh)
    owners=Dict{Int,Vector{Int32}}()
    for (msh,cells,_) in _cache_native_blocks(mesh)
        append!(get!(()->Int32[],owners,msh),zeros(Int32,size(cells,2)))
    end
    return _mixed_classification(mesh,(0,Int32(0)),Tuple{Int,Int32}[],
        fill((0,Int32(0)),nnodes(mesh)),Dict{Tuple{Int,Int32},Vector{Int32}}(),owners)
end

# Refinement changes the primary support identities. Carry the actual parent
# Line/Triangle/Quadrangle associations into their children before a later
# order conversion; endpoint classification and model closure are insufficient
# after a caller merges nodes classified on different Point entities.
function _mixed_refine_check_support_conflicts!(edges,edge_conflicts,face_conflicts,
                                               quad_conflicts)
    # Raw surface/volume cells can share an edge without declaring a Curve.
    # Such a body tie has no certified lower carrier: leave it uncatalogued
    # and preserve the existing node associations and per-cell fallback.
    for key in edge_conflicts
        edges[key][1]>=2 && delete!(edges,key)
    end
    filter!(key->haskey(edges,key),edge_conflicts)
    _api_check_support_conflicts(edge_conflicts,face_conflicts,quad_conflicts)
    return nothing
end

function _mixed_refine_parent_supports(mesh,class)
    edges=copy(class.edge_entities);faces=copy(class.face_entities)
    quads=copy(class.quad_entities)
    edge_conflicts=Set{NTuple{2,Int32}}()
    face_conflicts=Set{NTuple{3,Int32}}()
    quad_conflicts=Set{NTuple{4,Int32}}()
    capacity=length(edges);face_capacity=length(faces);quad_capacity=length(quads)
    for (msh,cells,_) in _cache_native_blocks(mesh)
        family=msh_family(msh)
        capacity+=length(_api_support_edges(family))*size(cells,2)
        family===:tri && (face_capacity+=size(cells,2))
        family===:qua && (quad_capacity+=size(cells,2))
    end
    sizehint!(edges,capacity);sizehint!(faces,face_capacity);sizehint!(quads,quad_capacity)
    for (msh,_,_,cells,owners) in _cache_catalog(mesh,class)
        _api_support_cells!(edges,edge_conflicts,faces,face_conflicts,quads,quad_conflicts,
            Int(msh),cells,owners)
    end
    _mixed_refine_check_support_conflicts!(edges,edge_conflicts,face_conflicts,quad_conflicts)
    return edges,faces,quads
end

function _mixed_refine_support_nodes(linear,quadratic)
    mids=Dict{NTuple{2,Int32},Int32}()
    centers=Dict{NTuple{4,Int32},Int32}()
    edge_capacity=0;quad_capacity=0
    for block in linear.blocks
        family=msh_family(block.msh)
        edge_capacity+=length(_api_support_edges(family))*size(block.nodes,2)
        quad_capacity+=length(_api_support_quads(family))*size(block.nodes,2)
    end
    sizehint!(mids,edge_capacity);sizehint!(centers,quad_capacity)
    for (bi,block) in enumerate(linear.blocks)
        family=msh_family(block.msh)
        family===:pnt && continue
        support=quadratic.blocks[bi].nodes
        reference=Elements.lagrange_nodes(quadratic.blocks[bi].msh)
        for slot in size(block.nodes,1)+1:size(reference,2)
            weights=MeshFunctionSpaces._first_order_values(Val(family),
                reference[1,slot],reference[2,slot],reference[3,slot],
                "API.mesh.refine",slot)
            rows=findall(!iszero,collect(weights))
            if length(rows)==2
                i,j=rows
                for column in axes(block.nodes,2)
                    key=minmax(block.nodes[i,column],block.nodes[j,column])
                    mids[key]=support[slot,column]
                end
            elseif length(rows)==4
                i,j,k,l=rows
                for column in axes(block.nodes,2)
                    key=_api_support_quad(block.nodes[i,column],block.nodes[j,column],
                        block.nodes[k,column],block.nodes[l,column])
                    centers[key]=support[slot,column]
                end
            end
        end
    end
    return mids,centers
end

@inline function _mixed_refine_insert_face!(edges,edge_conflicts,faces,face_conflicts,
                                          a,b,c,owner)
    _api_support_insert!(faces,face_conflicts,_api_support_face(a,b,c),owner)
    _api_support_insert!(edges,edge_conflicts,minmax(a,b),owner)
    _api_support_insert!(edges,edge_conflicts,minmax(b,c),owner)
    _api_support_insert!(edges,edge_conflicts,minmax(c,a),owner)
    return nothing
end

@inline function _mixed_refine_insert_quad!(edges,edge_conflicts,quads,quad_conflicts,
                                          a,b,c,d,owner)
    _api_support_insert!(quads,quad_conflicts,_api_support_quad(a,b,c,d),owner)
    _api_support_insert!(edges,edge_conflicts,minmax(a,b),owner)
    _api_support_insert!(edges,edge_conflicts,minmax(b,c),owner)
    _api_support_insert!(edges,edge_conflicts,minmax(c,d),owner)
    _api_support_insert!(edges,edge_conflicts,minmax(d,a),owner)
    return nothing
end

function _mixed_refine_child_supports(linear,class,quadratic,blocks,owners;
                                      parent_supports=nothing,tri_centers=nothing)
    parent_edges,parent_faces,parent_quads=parent_supports===nothing ?
        _mixed_refine_parent_supports(linear,class) : parent_supports
    mids,centers=_mixed_refine_support_nodes(linear,quadratic)
    edges=Dict{NTuple{2,Int32},Tuple{Int,Int32}}()
    faces=Dict{NTuple{3,Int32},Tuple{Int,Int32}}()
    quads=Dict{NTuple{4,Int32},Tuple{Int,Int32}}()
    edge_conflicts=Set{NTuple{2,Int32}}()
    face_conflicts=Set{NTuple{3,Int32}}()
    quad_conflicts=Set{NTuple{4,Int32}}()
    capacity=2length(parent_edges)+9length(parent_faces)+12length(parent_quads)
    for block in blocks
        capacity+=length(_api_support_edges(msh_family(block.msh)))*size(block.nodes,2)
    end
    sizehint!(edges,capacity);sizehint!(faces,4length(parent_faces))
    sizehint!(quads,4length(parent_quads))
    for ((a,b),owner) in parent_edges
        middle=mids[(a,b)]
        _api_support_insert!(edges,edge_conflicts,minmax(a,middle),owner)
        _api_support_insert!(edges,edge_conflicts,minmax(middle,b),owner)
    end
    for ((a,b,c),owner) in parent_faces
        ab=mids[minmax(a,b)];bc=mids[minmax(b,c)];ca=mids[minmax(c,a)]
        if tri_centers!==nothing
            # Split into quadrangles around the triangle's centre node.
            center=tri_centers[_api_support_face(a,b,c)]
            _mixed_refine_insert_quad!(edges,edge_conflicts,quads,quad_conflicts,
                a,ab,center,ca,owner)
            _mixed_refine_insert_quad!(edges,edge_conflicts,quads,quad_conflicts,
                ab,b,bc,center,owner)
            _mixed_refine_insert_quad!(edges,edge_conflicts,quads,quad_conflicts,
                ca,center,bc,c,owner)
            continue
        end
        _mixed_refine_insert_face!(edges,edge_conflicts,faces,face_conflicts,a,ab,ca,owner)
        _mixed_refine_insert_face!(edges,edge_conflicts,faces,face_conflicts,ab,b,bc,owner)
        _mixed_refine_insert_face!(edges,edge_conflicts,faces,face_conflicts,ca,bc,c,owner)
        _mixed_refine_insert_face!(edges,edge_conflicts,faces,face_conflicts,ab,bc,ca,owner)
    end
    # A sorted quadrangle support does not retain its perimeter. Read the
    # actual parent cell's face cycle, never infer adjacency from node numbers.
    visited=Set{NTuple{4,Int32}}();sizehint!(visited,length(parent_quads))
    for block in linear.blocks,column in axes(block.nodes,2)
        for (i,j,k,l) in _api_support_quads(msh_family(block.msh))
            a=block.nodes[i,column];b=block.nodes[j,column]
            c=block.nodes[k,column];d=block.nodes[l,column]
            key=_api_support_quad(a,b,c,d)
            haskey(parent_quads,key) && !(key in visited) || continue
            push!(visited,key)
            owner=parent_quads[key]
            ab=mids[minmax(a,b)];bc=mids[minmax(b,c)]
            cd=mids[minmax(c,d)];da=mids[minmax(d,a)];center=centers[key]
            _mixed_refine_insert_quad!(edges,edge_conflicts,quads,quad_conflicts,
                a,ab,center,da,owner)
            _mixed_refine_insert_quad!(edges,edge_conflicts,quads,quad_conflicts,
                ab,b,bc,center,owner)
            _mixed_refine_insert_quad!(edges,edge_conflicts,quads,quad_conflicts,
                center,bc,c,cd,owner)
            _mixed_refine_insert_quad!(edges,edge_conflicts,quads,quad_conflicts,
                da,center,cd,d,owner)
        end
    end
    length(visited)==length(parent_quads) || throw(ArgumentError(
        "API.mesh.refine: an actual quadrangle support has no parent face cycle"))
    # Actual child lower-dimensional cells also certify their carriers;
    # remaining body edges inherit their actual parent cell's entity.
    for block in blocks
        _api_support_cells!(edges,edge_conflicts,faces,face_conflicts,quads,quad_conflicts,
            Int(block.msh),block.nodes,owners[Int(block.msh)])
    end
    _mixed_refine_check_support_conflicts!(edges,edge_conflicts,face_conflicts,quad_conflicts)
    return edges,faces,quads
end

function _mixed_refine_support_class(class,mesh,owners,edges,faces,quads;
                                    node_entities=class.node_entities)
    result=_mixed_classification(mesh,class.entity,class.entities,node_entities,
        class.boundaries,owners;edge_entities=edges,face_entities=faces,quad_entities=quads,
        node_parametric=class.node_parametric)
    class.public_tags===nothing && return result
    mesh===class.mesh && return _classification_with_public_tags(result,class.public_tags)
    return _classification_with_public_tags(result,
        _cache_public_tags(mesh;authority=class.public_tags.authority))
end

# Raw addNodes/addElements products are real meshes even before generate().
# Bind them in a detached plan and publish only after refinement succeeds.
function _mixed_refine_raw_locked!(m,max_nodes,max_cells;split::Int=_mixed_subdivision_split())
    caller="API.mesh.refine"
    # Bind raw products without changing endpoint associations before CAD placement.
    # Refinement performs its final association after the new supports exist.
    source=_reclassify_nodes_plan(m,nothing,nothing,caller;
        node_max=NODE_TAG_MAX[],element_max=ELEMENT_TAG_MAX[],preserve_mesh_owners=true)
    class=_classification_with_public_tags(source.class,
        _cache_public_tags(source.mesh;authority=source.authority))
    result=_mixed_refine_detached(source.model,source.mesh,class,max_nodes,max_cells;
        node_max=NODE_TAG_MAX[],element_max=ELEMENT_TAG_MAX[],split,
        renumber=!iszero(OPTIONS["Mesh.Renumber"]),
        save_all=!iszero(OPTIONS["Mesh.SaveAll"]),
        linear_nodes=!iszero(OPTIONS["Mesh.SecondOrderLinear"]))
    result.plan===nothing && error("$caller: raw refinement lost its tagged products")
    _commit_tagged_plan_locked!(result.plan;preserve_visibility=true)
    return _copy_mesh(result.plan.mesh)
end

# Gmsh's refine() splits by Mesh.SubdivisionAlgorithm: 1 into quadrangles,
# 2 into hexahedra (and quadrangles on the surfaces).
function _mixed_subdivision_split()
    algorithm=Int(get(OPTIONS,"Mesh.SubdivisionAlgorithm",0.0))
    return algorithm in (1,2) ? algorithm : 0
end

function _mixed_refine_locked!(m,cached::MixedMesh,max_nodes,max_cells;
                               split::Int=_mixed_subdivision_split())
    stored_class=_cached_classification_locked(cached)
    result=_mixed_refine_detached(m,cached,stored_class,max_nodes,max_cells;
        node_max=NODE_TAG_MAX[],element_max=ELEMENT_TAG_MAX[],split,
        renumber=!iszero(OPTIONS["Mesh.Renumber"]),
        save_all=!iszero(OPTIONS["Mesh.SaveAll"]),
        linear_nodes=!iszero(OPTIONS["Mesh.SecondOrderLinear"]))
    if result.plan!==nothing
        # The assembly already reconciled the records of every entity, so the
        # commit does not fill its subset of them a second time.
        _commit_tagged_plan_locked!(result.plan;authority=stored_class.public_tags.authority,
            reconcile_records=!_dim01_plan_records_reconciled(result.plan))
        authority=result.plan.model.meshing.mesh_authority
        # Present the refined simplex in the same public node order as
        # generate() and get(), independently of producer traversal order.
        authority===nothing || return _higher_returned_mesh(authority)
    else
        _validate_retained_cache_references(m,cached,result.class,"API.mesh.refine")
        _replace_mesh_cache_locked!(result.mesh,result.class)
    end
    return _copy_mesh(result.mesh)
end

function _mixed_refine_detached(m,cached::MixedMesh,stored_class,max_nodes,max_cells;
        node_max::UInt64,element_max::UInt64,renumber::Bool,save_all::Bool,linear_nodes::Bool=false,
        split::Int=0)
    caller="API.mesh.refine"
    node_limit=_mixed_refine_limit(max_nodes,"max_nodes")
    cell_limit=_mixed_refine_limit(max_cells,"max_cells")
    # Point cells are distinct elements even when they reference one vertex.
    # meshRefine.cpp preserves their identities; other duplicate cells remain
    # invalid under this operation's existing structural admission contract.
    diagnostic=validate(cached;reject_duplicate_point_cells=false)
    diagnostic.ok || throw(ArgumentError("$caller: input mesh is invalid — "*join(diagnostic.messages,"; ")))
    linear_nodes || _mixed_require_linear_cad(m,stored_class,caller)
    # The staged model shares the mesh authority with its source: nothing
    # edits an authority in place, and copying it was most of this copy.
    m=_dim01_transaction_copy(m)
    class=stored_class===nothing ? _mixed_refine_unclassified(cached) : stored_class
    if !isempty(m.meshing.periodic_uid_history)
        cached,class=_periodic_uid_history_source(m,cached,class,caller)
    end
    linear,linear_class=_mixed_linear_cache(cached,class)
    # SetOrderN calls pruneMeshVertexAssociations: unreferenced source nodes
    # disappear, while explicit point elements keep their primary vertices.
    used=falses(nnodes(linear))
    for b in linear.blocks
        used[b.nodes].=true
    end
    linear,linear_class=_mixed_select_columns(linear,linear_class,
        [collect(axes(b.nodes,2)) for b in linear.blocks];node_order=findall(used))
    native_labels=stored_class!==nothing && stored_class.public_tags!==nothing && cached.entity_data===nothing
    tagged=stored_class!==nothing && stored_class.public_tags!==nothing && !native_labels
    if tagged
        ordering_class=linear_class
        order=sortperm(linear_class.public_tags.node_tags;
            by=tag->(ordering_class.node_entities[ordering_class.public_tags.node_indices[tag]],tag),
            alg=Base.Sort.MergeSort)
        linear,linear_class=_mixed_select_columns(linear,linear_class,
            [collect(axes(b.nodes,2)) for b in linear.blocks];node_order=order)
    end
    counts,node_count=_mixed_refine_plan(linear,node_limit,cell_limit,caller;split)
    parent_supports=_mixed_refine_parent_supports(linear,linear_class)
    linear_class=_mixed_refine_support_class(linear_class,linear,linear_class.cell_entities,
        parent_supports...)
    elevated=_mixed_quadratic_cache(linear,linear_class,caller;node_max,model=m,
        linear=linear_nodes,cell_order=tagged,
        extra=split==0 ? nothing : msh->_mixed_subdivide_stencils(msh,split))
    quadratic,quadclass=elevated[1],elevated[2]
    extras=split==0 ? nothing : elevated[3]
    templates=_mixed_refine_templates(split)
    # The triangle centres the quadrangle split adds, by their face support.
    tri_centers=nothing
    if extras!==nothing
        tri_centers=Dict{NTuple{3,Int32},Int32}()
        for (bi,block) in enumerate(linear.blocks)
            msh_family(block.msh)===:tri || continue
            for column in axes(block.nodes,2)
                tri_centers[_api_support_face(block.nodes[1,column],block.nodes[2,column],
                    block.nodes[3,column])]=extras[bi][1,column]
            end
        end
    end
    nnodes(quadratic)==node_count || error("$caller: internal support-node count mismatch")
    if !isempty(m.meshing.periodic_uid_history)
        primary_tags=_dim01_periodic_public_tags(linear,linear_class)
        primary_tags===nothing && throw(ArgumentError(
            "$caller: periodic internal SetOrder2 requires actual primary UIDs"))
        _periodic_uid_history_order!(m,quadratic,quadclass,
            Dict{UInt64,UInt64}(uid=>uid for uid in primary_tags),caller)
    end
    connectivity=Dict(msh=>Matrix{Int32}(undef,Elements.msh_num_nodes(msh),n) for (msh,n) in counts)
    tags=Dict(msh=>Vector{Int32}(undef,n) for (msh,n) in counts)
    owners=Dict(msh=>Vector{Int32}(undef,n) for (msh,n) in counts)
    cursors=Dict(msh=>0 for msh in keys(counts))
    external=tagged ? Dict(msh=>Vector{UInt64}(undef,n) for (msh,n) in counts) : nothing
    element_max=tagged ? max(element_max,maximum(stored_class.public_tags.element_tags;
        init=UInt64(0))) : native_labels ? element_max : UInt64(0)
    if tagged
        converted=sum(length(block.tags) for block in linear.blocks if block.msh!=15;init=0)
        element_max<=typemax(Int32)-2converted || throw(ArgumentError(
            "$caller: refinement order-conversion tags exceed Int32"))
        element_max+=UInt64(2converted)
    end
    catalog=_cache_catalog(quadratic,quadclass)
    child_tags=tagged ? Dict{UInt64,Vector{UInt64}}() : nothing
    # Split into quadrangles or hexahedra, the cells of these types come first
    # (meshRefine.cpp appends the parts of the others to theirs).
    parents=split==0 ? collect(eachindex(catalog)) :
        sort!(collect(eachindex(catalog));by=bi->!(linear.blocks[bi].msh in (3,5)))
    for bi in parents
        _,_,_,support,parent_owners=catalog[bi]
        original=linear.blocks[bi]
        extras===nothing || isempty(extras[bi]) || (support=vcat(support,extras[bi]))
        for parent in axes(support,2)
            orientation=if original.msh in (4,5,6,7)
                volume=Model._extrude_cell_signed_volume(linear.coords,original.nodes,parent,original.msh)
                isfinite(volume) && volume!=0 || throw(ArgumentError("$caller: parent volume cell is degenerate"))
                sign(volume)
            else
                0.0
            end
            for (target,children) in templates[original.msh],child in children
                column=cursors[target]+1
                for row in eachindex(child)
                    connectivity[target][row,column]=support[child[row],parent]
                end
                # Gmsh's subdivision into hexahedra checks nothing but the sign
                # it normalizes below (minimum scaled Jacobian 0.04 on its own
                # pyramid split).
                split==0 && _mixed_refine_certify(quadratic.coords,connectivity[target],column,target,orientation,caller)
                tags[target][column]=original.tags[parent]
                owners[target][column]=parent_owners[parent]
                if tagged
                    if target==15
                        external[target][column]=linear_class.public_tags.element_tags[
                            catalog[bi][3]+parent]
                    else
                        element_max<typemax(Int32) || throw(ArgumentError(
                            "$caller: refined public element tags exceed Int32"))
                        element_max+=UInt64(1)
                        external[target][column]=element_max
                    end
                    parent_tag=linear_class.public_tags.element_tags[catalog[bi][3]+parent]
                    push!(get!(()->UInt64[],child_tags,parent_tag),external[target][column])
                end
                cursors[target]=column
            end
        end
    end
    for msh in keys(counts)
        msh in (4,5,6,7) || continue
        # RefineMesh's final setAllVolumesPositive normalizes every volume
        # child, including a mesh the caller explicitly reversed beforehand.
        Model._extrude_make_positive!(quadratic.coords,connectivity[msh],msh)
        split==0 || continue
        for column in axes(connectivity[msh],2)
            _mixed_refine_certify(quadratic.coords,connectivity[msh],column,msh,1.0,caller)
        end
    end
    blocks=[ElementBlock(msh,connectivity[msh],tags[msh]) for msh in sort!(collect(keys(counts))) if counts[msh]>0]
    edges,faces,quads=_mixed_refine_child_supports(linear,linear_class,quadratic,blocks,owners;
        parent_supports=parent_supports,tri_centers)
    if tagged
        assembly=_Dim01Assembly(_Dim01Node[],_Dim01Cell[],Dict{UInt64,Int32}(),
            node_max,element_max,node_limit,cell_limit,caller)
        data=quadratic.entity_data
        public=quadclass.public_tags
        for position in axes(quadratic.coords,2)
            _dim01_add_node!(assembly,public.node_tags[position],
                ntuple(axis->quadratic.coords[axis,position],3),
                quadclass.node_entities[position],quadclass.node_parametric[position])
        end
        # Whole blocks of children: no object and no node vector per cell.
        columns=_Dim01CellColumns()
        for block in blocks
            _dim01_add_cell_block!(columns,assembly,block.msh,block.nodes,owners[block.msh],
                external[block.msh],block.tags)
        end
        periodic_parent_receipt=any(link->link.dim==2,quadratic.periodic_links) ?
            _surface_periodic_refine_receipt(quadratic,quadclass,blocks,owners,external,caller) : nothing
        # `m` is already this call's own copy of the model and is not read
        # again below, so the assembly stages on it directly.
        entities=model_entities(m)
        plan=_dim01_finish!(assembly,m,entities,
            Set{Tuple{Int,Int32}}(),falses(length(assembly.nodes)),
            renumber,true;save_all,curve_parameter_order=true,
            source_mesh=quadratic,source_node_positions=Int32.(1:nnodes(quadratic)),
            periodic_parent_receipt,periodic_uid_operation=:refine,cells=columns)
        # The parent mesh was validated on entry and every child was certified
        # against its parent's orientation above: the result is not validated
        # a second time.
        positions=Dict{UInt64,Int32}();sizehint!(positions,nnodes(plan.mesh))
        for (position,tag) in enumerate(plan.mesh.entity_data.external_node_tags)
            positions[tag]=Int32(position)
        end
        mapping=Int32[positions[plan.node_tag_map[tag]] for tag in public.node_tags]
        intermediate=_mixed_classification(quadratic,quadclass.entity,quadclass.entities,
            quadclass.node_entities,quadclass.boundaries,owners;
            edge_entities=edges,face_entities=faces,quad_entities=quads)
        mapped_edges,mapped_faces,mapped_quads=_api_remap_support_entities(
            intermediate,plan.mesh,mapping)
        refined_class=_mixed_refine_support_class(plan.class,plan.mesh,plan.class.cell_entities,
            mapped_edges,mapped_faces,mapped_quads)
        support_nodes,_=_mixed_refine_support_nodes(linear,quadratic)
        old_tags=linear_class.public_tags.node_tags
        primary_rows=Dict(tag=>mapping[row] for (row,tag) in enumerate(old_tags))
        edge_rows=Dict(minmax(old_tags[a],old_tags[b])=>mapping[node]
            for ((a,b),node) in support_nodes)
        refined_element_tag_map=plan.element_tag_map
        refined_cells=Dict(parent=>UInt64[refined_element_tag_map[tag] for tag in children]
            for (parent,children) in child_tags)
        plan=merge(plan,(class=refined_class,refine_primary_rows=primary_rows,
                        refine_edge_rows=edge_rows,refine_cell_tags=refined_cells,
                        refine_split=split))
        return (;mesh=plan.mesh,class=plan.class,plan)
    end
    refined=MixedMesh(quadratic.coords,blocks;physical_names=cached.physical_names)
    diagnostic=validate(refined;reject_duplicate_point_cells=false)
    diagnostic.ok || throw(ArgumentError("$caller: refinement produced an invalid mesh — "*join(diagnostic.messages,"; ")))
    cache=_copy_mesh(refined)
    new_class=stored_class===nothing ? nothing : _mixed_refine_support_class(
        quadclass,cache,owners,edges,faces,quads;node_entities=copy(quadclass.node_entities))
    if native_labels
        public=quadclass.public_tags
        point_labels=UInt64[]
        for (msh,_,offset,cells,_) in _cache_catalog(quadratic,quadclass)
            msh==15 || continue
            for column in axes(cells,2)
                push!(point_labels,public.element_tags[offset+column])
            end
        end
        count=sum(length(block.tags) for block in cache.blocks if block.msh!=15;init=0)
        element_max<=typemax(Int32)-count || throw(ArgumentError(
            "$caller: refined public element tags exceed Int32"))
        labels=UInt64[]
        next=element_max
        point_index=0
        for block in cache.blocks,column in axes(block.nodes,2)
            if block.msh==15
                point_index+=1;push!(labels,point_labels[point_index])
            else
                next+=1;push!(labels,next)
            end
        end
        table=_cache_public_tags(cache;authority=stored_class.public_tags.authority,
            node_tags=public.node_tags,element_tags=labels,caller)
        new_class=_classification_with_public_tags(new_class,table)
    end
    return (;mesh=cache,class=new_class,plan=nothing)
end
