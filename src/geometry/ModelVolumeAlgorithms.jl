# The insertion background and the propagated boundary-node size are
# independent arrays in MTet4. Do not interpolate nearest boundary sizes
# into this background evaluator: the cavity handles their propagation.
function _model_algorithm_size_options(m::GeoModel,options,caller)
    options===nothing && return _model_default_mesh1d_options(m,caller)
    options isa _ModelMesh1DOptions || throw(ArgumentError(
        "$caller: native algorithm sizing requires a mesh option bundle"))
    return options
end

# Existing boundary/embedded vertices retain their actual owner dimension.
# Native public IDs bind these rows to the caller's generation input; new
# volume vertices default to the interior movement role.
function _model_native_volume_optimizer_movable(mesh,births,input)
    fixed=falses(nnodes(mesh))
    # Only the nodes are marked, so the order of the faces is immaterial:
    # take them from the sorted face table rather than a hash table.
    for face in _single_tet_faces(mesh.tets),node in face
        fixed[node]=true
    end
    if births!==nothing && input!==nothing && hasproperty(input,:mesh)
        actual=input.mesh
        data=actual isa MixedMesh ? actual.entity_data : nothing
        if data!==nothing
            # One Region reads a few of these rows; the table of all of them is
            # the authority's, not rebuilt for every Region.
            rows=input isa _ModelMeshAuthority ? _model_mesh_label_rows(input) :
                Dict(tag=>row for (row,tag) in enumerate(data.external_node_tags))
            for (row,tag) in enumerate(births.node_tags)
                row<=nnodes(mesh) || break
                binding=get(rows,tag,0)
                binding!=0 && data.node_entities[binding][1]<3 && (fixed[row]=true)
            end
        end
    end
    return .!fixed
end

function _model_native_optimize_volume(mesh,options,births,input,faces,edges,caller;
                                       protected_nodes=(),hybrid::Bool=false)
    if births!==nothing
        if births.cell_source===nothing
            # The inherited factory fill creates its cells before optimization.
            # Bind those actual births to the caller's current counter so that
            # removed cells and transient swaps still consume element numbers.
            _model_native_volume_cell_births!(births,mesh)
        elseif births.cell_source!==mesh && births.cell_source.tets==mesh.tets
            # Smoothing copies coordinates without replacing the MElements.
            births.cell_source=mesh
        end
    end
    # Generator.cpp's `for i in 0:max(optimize,optimizeNetgen)-1` interleave:
    # each arm fires while its own counter exceeds i. optimizeMesh returns
    # early when OptimizeThreshold <= 0 and only runs its relocate pass on
    # non-hybrid regions; optimizeMeshGRegionNetgen skips hybrid regions
    # outright ("Skipping Netgen optimizer for hybrid mesh").
    gmsh_passes=options.optimize>0 && options.optimize_threshold>0.0 ?
        options.optimize : 0
    netgen_passes=options.optimize_netgen>0 && !hybrid ?
        options.optimize_netgen : 0
    gmsh_passes>0 || netgen_passes>0 || return mesh
    receipt=births!==nothing && births.cell_source===mesh ? births : nothing
    movement=_model_native_volume_optimizer_movable(mesh,receipt,input)
    for node in protected_nodes
        movement[node]=false
    end
    for face in faces,node in face
        movement[node]=false
    end
    for edge in edges,node in edge
        movement[node]=false
    end
    for pass in 0:max(gmsh_passes,netgen_passes)-1
        if pass<gmsh_passes
            numbers=receipt===nothing ? collect(UInt64,1:ntets(mesh)) : receipt.element_tags
            high_water=receipt===nothing ? maximum(numbers;init=UInt64(0)) : receipt.element_high_water
            product=_gmsh_optimize_tetrahedra(mesh;movable=movement,
                element_numbers=numbers,element_high_water=high_water,
                threshold=options.optimize_threshold,embedded_faces=faces,
                embedded_edges=edges,relocate=!hybrid)
            mesh=product.mesh
            if receipt!==nothing
                receipt.cell_source=mesh
                receipt.element_tags=product.element_numbers
                receipt.element_high_water=product.element_high_water
            end
        end
        if pass<netgen_passes && ntets(mesh)>0
            numbers=receipt===nothing ? collect(UInt64,1:ntets(mesh)) : receipt.element_tags
            high_water=receipt===nothing ? maximum(numbers;init=UInt64(0)) : receipt.element_high_water
            product=_netgen_optimize_tetrahedra(mesh;movable=movement,
                element_numbers=numbers,element_high_water=high_water,
                embedded_faces=faces,embedded_edges=edges)
            # NETGEN replaces the Region's vertices: the rows that stay keep
            # their role and number, new rows are movable and take new numbers.
            rows=product.rows
            moved=falses(length(rows))
            for i in eachindex(rows)
                moved[i]=rows[i]==0 || movement[rows[i]]
            end
            movement=moved
            mesh=product.mesh
            if receipt!==nothing
                receipt.cell_source=mesh
                receipt.element_tags=product.element_numbers
                receipt.element_high_water=product.element_high_water
                old=receipt.node_tags
                if all(r->r<=length(old),rows)
                    tags=Vector{UInt64}(undef,length(rows))
                    for i in eachindex(rows)
                        if rows[i]==0
                            receipt.node_high_water+=UInt64(1)
                            tags[i]=receipt.node_high_water
                        else
                            tags[i]=old[rows[i]]
                        end
                    end
                    receipt.node_tags=tags
                end
            end
        end
    end
    return mesh
end

# `query` carries the untyped background field's arguments and result
# (`_model_field_value`): the dynamic call no longer boxes the point, the
# entity tuple and the size. Each functor owns its record; every functor is
# built by the Surface/Volume producer that uses it, on one task, and the
# field it evaluates never calls back into it.
struct _ModelAlgorithmBackgroundSize
    model::GeoModel
    dimension::Int
    tag::Int
    options::_ModelMesh1DOptions
    field::Union{Nothing,AbstractSizeField}
    caller::String
    query::_ModelFieldQuery
end

function _ModelAlgorithmBackgroundSize(m::GeoModel,dimension::Int,tag::Int,
                                       options,field,caller)
    return _ModelAlgorithmBackgroundSize(m,dimension,tag,options,field,String(caller),
        _ModelFieldQuery())
end

function _model_algorithm_callback(callback,dimension,tag,x,y,z,value,caller)
    return _apply_size_callback(callback,dimension,tag,x,y,z,value,caller)
end

# CTX::lc, Min/Max and the factor that `BGM_MeshSize` applies to a raw size.
function _model_algorithm_bounded_size(background::_ModelAlgorithmBackgroundSize,
                                       raw::Float64)
    options=background.options
    value=raw<options.ctx_lc ? raw : options.ctx_lc
    value=max(value,options.lc_min)
    value=min(value,options.lc_max)
    if value<=0
        _model_mesh_error(options,
            "Wrong mesh element size lc = $value on entity ($(background.dimension),$(background.tag))")
        value=options.ctx_lc
    end
    return value*options.lc_factor
end

# Declared Float64: the field and callback arms below are inferred `Any`, and
# without the declaration the constant fast path returned a boxed Float64 —
# one heap object per inserted surface point.
(background::_ModelAlgorithmBackgroundSize)(x,y,z)=
    _model_algorithm_size(background,x,y,z,-1.0)

# `curvature` is the largest principal curvature of the Surface at the point,
# negative when the caller does not have it.
function _model_algorithm_size(background::_ModelAlgorithmBackgroundSize,
                               x,y,z,curvature::Float64)::Float64
    m=background.model
    options=background.options
    dimension=background.dimension;tag=background.tag
    # Without a field, a callback or curvature sizing the raw size is the
    # constant maximum. The general path below reads the field and the
    # callback through untyped slots, so its running value is boxed at every
    # step: four heap objects per evaluated point for a constant.
    if options.inner_field===nothing && background.field===nothing &&
            options.callback===nothing &&
            !(dimension==2 && options.from_curvature>0)
        return _model_algorithm_bounded_size(background,GMSH_MAX_SIZE)
    end
    entity=(dimension,tag)
    # Raw background comes before the callback; CTX::lc, Min/Max and factors
    # are applied after it by BGM_MeshSize. A callback may enlarge the raw
    # minimum as well as tighten it.
    value::Float64=if options.inner_field!==nothing
        _model_field_value(background.query,options.inner_field,
            Float64(x),Float64(y),Float64(z),dimension,tag)
    elseif background.field!==nothing
        size_at(background.field,x,y,z,entity)
    else
        GMSH_MAX_SIZE
    end
    if dimension==2 && options.from_curvature>0
        if curvature<0
            parameters=model_parametrization(m,2,tag,[x,y,z])
            curvature=Float64(only(model_curvature(m,2,tag,parameters)))
        end
        curvature>0 &&
            (value=min(value,2π/curvature/options.from_curvature))
    end
    options.callback===nothing || (value=_model_algorithm_callback(
        options.callback,dimension,tag,x,y,z,value,background.caller))
    value=value<options.ctx_lc ? value : options.ctx_lc
    value=max(value,options.lc_min)
    value=min(value,options.lc_max)
    if value<=0
        _model_mesh_error(options,
            "Wrong mesh element size lc = $value on entity ($dimension,$tag)")
        value=options.ctx_lc
    end
    return value*options.lc_factor
end

struct _ModelSurfaceBackgroundSize
    frame::_SurfaceMetricFrame
    background::_ModelAlgorithmBackgroundSize
end

function (background::_ModelSurfaceBackgroundSize)(x,y)
    point=_surface_metric_lift(background.frame,x,y)
    return background.background(point...)
end

function _model_volume_embedded_sizes(m::GeoModel,tag::Int,mesh::Mesh,
                                      point_rows,edges,caller)
    result=Dict{Int32,Float64}()
    # insertVerticesInRegion seeds prescribed GVertex sizes and the smallest
    # incident actual GEdge link, then setLcs updates them from face/tet edges.
    # These propagated values are separate from BGM_MeshSize.
    for (dimension,entity) in get(m.embeds,(3,tag),NTuple{2,Int}[])
        dimension==0 || continue
        node=point_rows[entity]
        result[node]=min(get(result,node,Inf),_model_vertex_lc(m,entity))
    end
    for (first,second) in edges
        value=hypot((_pt3(mesh,first).-_pt3(mesh,second))...)
        result[first]=min(get(result,first,Inf),value)
        result[second]=min(get(result,second,Inf),value)
    end
    return result
end

# insertVerticesInRegion's setLcs folds the edges of every GFace of the model
# into its boundary vertices' sizes, faces bounding other Regions included.
# The Region's own faces (and embedded ones) are folded by the refinement
# itself; this is the fold of the others at the Region's rows (`node_tags`,
# born UIDs), or `nothing` when every model face is the Region's.
function _model_volume_model_face_sizes(m::GeoModel,t::Int,mesh,node_tags,authority,
                                        minimize::Bool,caller)
    _MODEL_NATIVE_GROUP_FILL[] || return nothing
    (authority isa _ModelMeshAuthority && node_tags!==nothing) || return nothing
    own=Set{Int}(abs.(_model_volume_boundary_surfaces(m,t,caller)))
    for (d,e) in get(m.embeds,(3,t),NTuple{2,Int}[])
        d==2 && push!(own,e)
    end
    (any(s->!(s in own),keys(m.surfaces)) ||
     any(((d,s),)->d==2 && !(s in own),keys(m.discrete))) || return nothing
    table=_model_face_sizes(m,authority,minimize)
    sizes=Dict{Int32,Float64}()
    for (row,uid) in enumerate(node_tags)
        uid==0 && continue
        value=minimize ? Inf : 0.0;found=false
        entry=get(table.first,UInt64(uid),Int32(0))
        while entry!=0
            if !(table.faces[entry] in own)
                edge=table.edges[entry];found=true
                value=minimize ? min(value,edge) : max(value,edge)
            end
            entry=table.next[entry]
        end
        found && (sizes[Int32(row)]=value)
    end
    return isempty(sizes) ? nothing : sizes
end

# The fold of every model face's edges at its own vertices, once per volume
# pass. A minimum or maximum cannot be taken back, so each face keeps its own
# entry and a Region skips those of its own faces.
function _model_face_sizes(m::GeoModel,authority::_ModelMeshAuthority,minimize::Bool)
    pass=_model_volume_pass(authority)
    kept=pass.face_sizes
    kept!==nothing && kept.minimize==minimize && return kept
    table=_ModelFaceSizes(minimize,Dict{UInt64,Int32}(),Int32[],Int[],Float64[])
    tags=collect(Int,keys(m.surfaces))
    for (d,s) in keys(m.discrete)
        d==2 && !haskey(m.surfaces,s) && push!(tags,s)
    end
    fold=Float64[]
    for s in sort!(tags)
        view=_model_mesh_product_rows(authority,2,s)
        view===nothing && continue
        data=view.mesh.entity_data
        data===nothing && continue
        fill!(resize!(fold,length(view.rows)),minimize ? Inf : -Inf)
        for block in view.blocks
            msh_dimension(block.msh)==2 || continue
            _model_face_size_fold!(fold,view.mesh.coords,view.rows,block.nodes,minimize)
        end
        for (i,row) in enumerate(view.rows)
            isfinite(fold[i]) || continue
            uid=data.external_node_tags[row]
            push!(table.next,get(table.first,uid,Int32(0)))
            push!(table.faces,s);push!(table.edges,fold[i])
            table.first[uid]=Int32(length(table.faces))
        end
    end
    pass.face_sizes=table
    return table
end

# The edges of a block's triangles, or of the halves (1,2,3) and (1,3,4) of
# its quadrangles, with `_gmsh3_length`'s native arithmetic.
function _model_face_size_fold!(fold::Vector{Float64},coords::Matrix{Float64},
                                rows::Vector{Int32},nodes::AbstractMatrix{Int32},
                                minimize::Bool)
    width=size(nodes,1)
    (width==3 || width==4) || return fold
    edges=width==3 ? ((1,2),(2,3),(3,1)) : ((1,2),(2,3),(3,1),(3,4),(4,1))
    for cell in axes(nodes,2),(i,j) in edges
        first=nodes[i,cell];last=nodes[j,cell]
        a=rows[first];b=rows[last]
        dx=coords[1,a]-coords[1,b];dy=coords[2,a]-coords[2,b];dz=coords[3,a]-coords[3,b]
        edge=sqrt(dx*dx+dy*dy+dz*dz)
        for node in (first,last)
            fold[node]=minimize ? min(fold[node],edge) : max(fold[node],edge)
        end
    end
    return fold
end

# Native boundary vertices are immutable. A numeric perturbation used by the
# initial tetrahedralizer must not leak into the emitted PLC or trigger a
# centroid fan before constrained boundary recovery has been attempted.
function _model_native_quality_volume_fill(surface,order,kernel,caller)
    work=ModelNativeTetgenArena.QualityWorkspace()
    ModelNativeTetgenArena.has_bad_quality(kernel,work) || return nothing
    inverse=Vector{Int32}(undef,length(order))
    for (native,row) in enumerate(order);inverse[row]=Int32(native);end
    facets=NTuple{3,Int32}[(inverse[surface.tris[1,column]],
        inverse[surface.tris[2,column]],inverse[surface.tris[3,column]])
        for column in axes(surface.tris,2)]
    segments=Set{Tuple{Int32,Int32}}()
    for face in facets,index in 1:3
        push!(segments,ModelNativeTetgenArena.edgekey(face[index],face[mod1(index+1,3)]))
    end
    arena=ModelNativeTetgenArena.Arena(kernel;facets,segments)
    ModelNativeTetgenArena.improve_quality32!(arena,work)>0 || return nothing
    ModelNativeTetgenArena.consistency(arena) || throw(ArgumentError(
        "$caller: native initial quality flips lost reciprocal face bonds"))
    cells,_=ModelNativeTetgenArena.real_cells(arena)
    mapped=Matrix{Int32}(undef,4,length(cells))
    for (column,cell) in enumerate(cells)
        vertices=ntuple(slot->Int32(order[cell[slot]]),4)
        sign=ModelNativeInitialTet.orient3(
            (_model_mesh_coordinate(surface,row) for row in vertices)...)
        sign>0 && (vertices=(vertices[2],vertices[1],vertices[3],vertices[4]))
        for slot in 1:4;mapped[slot,column]=vertices[slot];end
    end
    return Mesh(surface.coords;tets=mapped)
end

# Whether the first rows of `mesh` are the rows of `source`, coordinate for
# coordinate: a row index then names the same vertex in both.
function _model_mesh_rows_prefix(mesh,source)
    count=size(source.coords,2)
    size(mesh.coords,2)>=count || return false
    @inbounds for row in 1:count,axis in 1:3
        mesh.coords[axis,row]==source.coords[axis,row] || return false
    end
    return true
end

# A geometric fill can cover a planar Source sheet with the opposite
# diagonal. Actual lower constructor facets also need their exact row
# incidence before the fill can return ahead of constrained recovery.
function _model_native_boundary_facets_match(surface,mesh)
    size(surface.tris,1)==3 && size(mesh.tets,1)==4 || return false
    # Sorted tables, not hash sets: this runs on every fill that does not
    # already carry the surface rows, a refused initial fill included.
    ns=size(surface.coords,2);nf=size(surface.tris,2)
    nf>0 || return false
    wanted=Vector{NTuple{3,Int32}}(undef,nf)
    @inbounds for column in 1:nf
        a=surface.tris[1,column];b=surface.tris[2,column];c=surface.tris[3,column]
        (a!=b && b!=c && a!=c && 0<a<=ns && 0<b<=ns && 0<c<=ns) || return false
        wanted[column]=_sorted_face3(Int32(a),Int32(b),Int32(c))
    end
    sort!(wanted)
    @inbounds for i in 2:nf
        wanted[i]==wanted[i-1] && return false
    end
    nv=size(mesh.coords,2)
    @inbounds for column in axes(mesh.tets,2)
        a=mesh.tets[1,column];b=mesh.tets[2,column];c=mesh.tets[3,column];d=mesh.tets[4,column]
        (a!=b && a!=c && a!=d && b!=c && b!=d && c!=d &&
         0<a<=nv && 0<b<=nv && 0<c<=nv && 0<d<=nv) || return false
    end
    faces=_sorted_tet_faces(mesh.tets)
    found=0;position=1;total=length(faces)
    @inbounds while position<=total
        next=position+1
        while next<=total && faces[next]==faces[position]
            next+=1
        end
        run=next-position
        run>2 && return false
        if run==1
            found+=1
            (found<=nf && faces[position]==wanted[found]) || return false
        end
        position=next
    end
    return found==nf
end

# The embedded entities of a Volume as rows of its input vertices, which are the
# vertices of its surface and then the others.
struct _VolumeEmbedded
    points::Vector{Int32}
    segments::Vector{NTuple{2,Int32}}
    facets::Vector{NTuple{3,Int32}}
end
# The mesh edges of each segment and the mesh faces of each facet.
const _VolumeCover=@NamedTuple{segments::Vector{Vector{NTuple{2,Int32}}},
                               facets::Vector{Vector{NTuple{3,Int32}}}}

# The pieces of segment (a,b) between the points that are exactly on it.
function _split_at_points(points,(a,b))
    p,q=points[a],points[b]
    axis=argmax(abs.(q.-p))
    lo,hi=minmax(p[axis],q[axis])
    other=axis==1 ? (2,3) : axis==2 ? (1,3) : (1,2)
    chain=Int32[a,b]
    for (row,x) in enumerate(points)
        lo<x[axis]<hi || continue
        all(i->orient2((p[axis],p[i]),(q[axis],q[i]),(x[axis],x[i]))==0,other) &&
            push!(chain,Int32(row))
    end
    sort!(chain;by=row->points[row][axis],rev=p[axis]>q[axis])
    return [(chain[i],chain[i+1]) for i in 1:length(chain)-1]
end

# Whether every embedded point is a node of `mesh`, and every listed edge and face
# one of its edges and faces.
function _model_fill_has_embedded(mesh,points,cover::_VolumeCover)
    used=falses(nnodes(mesh))
    for row in mesh.tets;used[row]=true;end
    all(row->used[row],points) || return false
    if !isempty(cover.facets)
        faces=_sorted_tet_faces(mesh.tets)
        all(f->_tet_face_count(faces,_sorted_face3(f...))>0,Iterators.flatten(cover.facets)) ||
            return false
    end
    isempty(cover.segments) && return true
    edges=_tet_edge_set(mesh)
    return all(e->minmax(e...) in edges,Iterators.flatten(cover.segments))
end

# Tetrahedra of a Volume with embedded entities, on the rows of `input`, and which of
# their edges and faces are the entities. TetGen's recovery keeps every input cell as
# it is. Where it would need new points, the exact recovery adds them.
function _model_embedded_volume_fill(surface::Mesh,input::Mesh,embedded::_VolumeEmbedded,
                                     order,options,caller;group_fill=nothing,births=nothing,
                                     tetgen_flip=nothing,tetgen_surface=nothing)
    points=NTuple{3,Float64}[_model_mesh_coordinate(input,row) for row in 1:nnodes(input)]
    cover=_VolumeCover((map(s->_split_at_points(points,s),embedded.segments),
                        map(f->[f],embedded.facets)))
    fits(mesh)=_model_mesh_rows_prefix(mesh,input) &&
        _model_native_boundary_facets_match(surface,mesh) &&
        _model_fill_has_embedded(mesh,embedded.points,cover) &&
        first(_certify_surface_fill(surface,mesh))
    if group_fill!==nothing && fits(group_fill)
        births===nothing || _model_native_volume_cell_births!(births,group_fill)
        return group_fill,cover
    end
    kernel=Ref{ModelNativeInitialTet.Kernel}()
    _model_native_initial_delaunay_fill(input,order,options,caller;
        births,kernel_output=kernel,build_mesh=false)
    fill=_model_native_tetgen_br_fill(input,order,kernel[],caller;cover,tetgen_flip,tetgen_surface)
    if fill!==nothing && fits(fill)
        births===nothing || (nnodes(fill)>nnodes(input) ?
            _model_native_volume_rebind!(births,fill) :
            _model_native_volume_cell_births!(births,fill))
        return fill,cover
    end
    exact=_recover_constrained_exact(surface,points[nnodes(surface)+1:end],
        [(points[a],points[b]) for (a,b) in embedded.segments],
        [(points[a],points[b],points[c]) for (a,b,c) in embedded.facets])
    _model_mesh_rows_prefix(exact.mesh,input) || throw(ArgumentError(
        "$caller: two input vertices of the Volume have the same coordinates"))
    return exact.mesh,_VolumeCover((exact.segments,exact.facets))
end

function _model_native_initial_volume_fill(surface::Mesh,volume::Int,caller;
                                           interior_points=nothing,
                                           node_order=nothing,initial_surface=surface,options=nothing,births=nothing,
                                           tetgen_flip=nothing,validated=nothing,
                                           tetgen_surface=nothing,group_fill=nothing)
    # `validated[]` is set when the returned fill passed `validate` with its
    # default options (every return below except the exact-CDT fallback, which
    # carries its own certificate instead).
    validated===nothing || (validated[]=false)
    function certified(mesh)
        validated===nothing || (validated[]=true)
        return mesh
    end
    extra=interior_points===nothing ? NTuple{3,Float64}[] : interior_points
    failures=String[]
    function certify(mesh)
        # Actual constructor facets must be the boundary cell for cell. That
        # is a property of the incidence alone, so it is settled first: a
        # fill that fails it (the hull of a non-convex Region, say) is
        # refused without the geometric gate, whose cost grows with the
        # square of the surface size.
        if node_order!==nothing && !_fill_boundary_is_surface(surface,mesh) &&
                !_model_native_boundary_facets_match(surface,mesh)
            return false,"actual PLC constructor facet incidence differs"
        end
        return _certify_surface_fill(surface,mesh)
    end
    # General boundaries: recover the surface inside a tetrahedralization of
    # its own vertices. The result has exactly the surface triangles as its
    # boundary, so it is tried before the fallbacks below, which either rely
    # on the Delaunay tetrahedralization happening to conform or subdivide
    # the boundary.
    function recover()
        recovered,reason,_=recover_boundary_flips(initial_surface.coords,surface.tris)
        recovered===nothing && (push!(failures,reason);return nothing)
        valid,why=certify(recovered)
        valid || (push!(failures,why);return nothing)
        return certified(_finish_interior(recovered,extra))
    end
    # The Region's cells of its connected group's single TetGen/BR pass
    # (`_model_native_group_fill`); the Region's own pass is the fallback.
    if group_fill!==nothing
        valid,reason=certify(group_fill)
        if valid
            births===nothing || _model_native_volume_cell_births!(births,group_fill)
            return certified(group_fill)
        end
        push!(failures,reason)
    end
    if node_order!==nothing
        native_kernel=Ref{ModelNativeInitialTet.Kernel}()
        mesh=_model_native_initial_delaunay_fill(initial_surface,node_order,options,caller;
            births,kernel_output=native_kernel,build_mesh=!_MODEL_NATIVE_TETGEN_BR[])
        br=_model_native_tetgen_br_fill(initial_surface,node_order,native_kernel[],caller;
            interior_points,tetgen_flip,tetgen_surface)
        if br!==nothing
            valid,reason=certify(br)
            if valid
                births===nothing || (nnodes(br)>nnodes(initial_surface) ?
                    _model_native_volume_rebind!(births,br) :
                    _model_native_volume_cell_births!(births,br))
                return certified(br)
            end
            push!(failures,reason)
        end
        if mesh===nothing
            kernel=native_kernel[]
            live=[cell.vertices for cell in kernel.cells if cell.vertices[1]!=0 &&
                  all(v->v<=kernel.count,cell.vertices)]
            cells=Matrix{Int32}(undef,4,length(live))
            for (column,v) in enumerate(live),k in 1:4;cells[k,column]=v[k];end
            mesh=_model_native_kernel_mesh(initial_surface,node_order,cells)
        end
        valid,reason=certify(mesh)
        if valid
            # Tetgen's -Y reconstruction optimizer runs even when the later
            # Gmsh optimizer is disabled. These flips precede final cell births.
            quality=_model_native_quality_volume_fill(initial_surface,node_order,native_kernel[],caller)
            if quality!==nothing
                valid,reason=certify(quality)
                valid || throw(ArgumentError(
                    "$caller: native initial quality fill broke its PLC: $reason"))
                mesh=quality
            end
            finished=_finish_interior(mesh,extra)
            finished.tets==mesh.tets && finished.coords==mesh.coords &&
                _model_native_volume_cell_births!(births,finished)
            return certified(finished)
        end
        push!(failures,reason)
        try
            recovered=_model_native_recovered_volume_fill(initial_surface,node_order,native_kernel[],caller)
            valid,reason=certify(recovered)
            if valid
                finished=_finish_interior(recovered,extra)
                finished.tets==recovered.tets && finished.coords==recovered.coords &&
                    _model_native_volume_cell_births!(births,finished)
                return certified(finished)
            end
            push!(failures,reason)
        catch error
            error isa ModelNativeTetgenArena.Unsupported || rethrow()
            push!(failures,sprint(showerror,error))
        end
    end
    finished=recover()
    finished===nothing || return finished
    try
        # Constrained recovery must retain every actual initial vertex,
        # including embedded inputs already present before the cube births.
        T=delaunay3d(vec(copy(initial_surface.coords[1,:])),vec(copy(initial_surface.coords[2,:])),
                     vec(copy(initial_surface.coords[3,:]));perturb=false,
                     preserve_input_rows=node_order!==nothing)
        selected=_classify_by_centroid(T,surface)
        for drop_flat in (false,true)
            keep=drop_flat ? _rb_drop_flats(T,selected) : selected
            mesh=to_mesh3(T;keep,preserve_input_rows=node_order!==nothing)
            valid,reason=certify(mesh)
            valid && return certified(_finish_interior(mesh,extra))
            push!(failures,reason)
        end
    catch error
        error isa InterruptException && rethrow()
        (error isa ArgumentError || error isa ErrorException) || rethrow()
        push!(failures,sprint(showerror,error))
    end
    try
        # Float Steiner recovery is the cheaper general path and must run
        # before the exact-CDT fallback: the Rational{BigInt} kernel can burn
        # through its predicate budget (or the process heap) on benign
        # near-cospherical boundaries the float kernel certifies quickly.
        mesh=recover_boundary(surface;max_seeds=8,steiner=true)
        valid,reason=certify(mesh)
        valid && return certified(_finish_interior(mesh,extra))
        push!(failures,reason)
    catch error
        error isa InterruptException && rethrow()
        (error isa ArgumentError || error isa ErrorException) || rethrow()
        push!(failures,sprint(showerror,error))
    end
    if applicable(_recover_boundary_exact,surface)
        try
            # The exact-CDT backend only returns a mesh after its own
            # `certify_exact` — a Rational{BigInt} audit strictly stronger than
            # the Float64 `_certify_surface_fill` gate above: same crease-chain,
            # pierce, boundary-membership and per-region-area predicates, all in
            # exact arithmetic. Re-running the float gate here can only produce
            # false negatives on its output: exact Steiner vertices split crease
            # and facet chains at rational parameters whose Float64 images land
            # ~1 ulp off the supporting line, so `_rb_onseg`'s exact-zero
            # collinearity probe finds no covering chain and reports "crease
            # segment not recovered" for a segment the exact certificate proved
            # conforming. `_model_native_boundary_facets_match` is likewise
            # unsatisfiable by construction for any Steiner-subdivided boundary —
            # its literal-incidence check guards against `oriented_surface_
            # constructor` diagonal flips, and the exact backend never consumes
            # the constructor mesh. `tetrahedralize` already trusts this same
            # certificate; match it.
            return _finish_interior(_recover_boundary_exact(surface),extra)
        catch error
            error isa InterruptException && rethrow()
            (error isa ArgumentError || error isa ErrorException) || rethrow()
            push!(failures,sprint(showerror,error))
        end
    end
    throw(ArgumentError("$caller: native Volume[$volume] boundary recovery failed — "*
                        join(failures,"; ")))
end
