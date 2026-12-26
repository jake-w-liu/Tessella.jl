# Operation-owned native surface geometry and producer identities. The actual
# lower-dimensional products determine identity; coordinates only verify an
# existing identity and evaluate its Surface parametrization.
import ..Mesh2D
struct _GmshNativePlaneFrame
    origin::NTuple{3,Float64}
    first::NTuple{3,Float64}
    second::NTuple{3,Float64}
    normal::NTuple{3,Float64}
    occ::Bool
end
_GmshNativePlaneFrame(origin,first,second,normal)=
    _GmshNativePlaneFrame(origin,first,second,normal,false)
include("ModelPlaneSmallSVD.jl")

function _gmsh_native_plane_frame(samples,tolerance,characteristic_length)
    length(samples)>=3 || return nothing
    anchor=samples[1]
    edge=Mesh2D._gmsh_sub3(samples[2],anchor)
    threshold=sqrt(tolerance)*characteristic_length
    for position in 3:length(samples)
        other=Mesh2D._gmsh_sub3(samples[position],anchor)
        # SVector3::crossprod used by computeMeanPlane has this exact second
        # component expression. prodve below uses its separate literal body.
        normal=(edge[2]*other[3]-edge[3]*other[2],
            -(edge[1]*other[3]-other[1]*edge[3]),
            edge[1]*other[2]-edge[2]*other[1])
        Mesh2D._gmsh_norm3(normal)>threshold || continue
        reference=normal[1]==0.0 ? (1.0,0.0,0.0) :
                  normal[2]==0.0 ? (0.0,1.0,0.0) : (0.0,0.0,1.0)
        first=Mesh2D._gmsh_normalize3(Mesh2D._gmsh_cross3(normal,reference))
        second=Mesh2D._gmsh_normalize3(Mesh2D._gmsh_cross3(first,normal))
        rhs=Mesh2D._gmsh_dot3(anchor,normal)
        dominant=abs(normal[1])>=abs(normal[2]) && abs(normal[1])>=abs(normal[3]) ? 1 :
            abs(normal[2])>=abs(normal[1]) && abs(normal[2])>=abs(normal[3]) ? 2 : 3
        origin=ntuple(axis->axis==dominant ? rhs/normal[dominant] : 0.0,3)
        all(isfinite,(origin...,first...,second...,normal...)) || throw(ArgumentError(
            "native surface mesher: mean Plane frame is not finite"))
        return _GmshNativePlaneFrame(origin,first,second,normal)
    end
    return nothing
end

# The parametrization of a built-in ruled `Surface` (`gmshFace` with
# `MSH_SURF_REGL`/`MSH_SURF_TRIC`): `lift(u,v)` is `GFace::point`, boundary
# nodes take their parameters from `reparamOnFace`, and `form` is
# `buildMetric`'s first fundamental form. `occ` is always false; it answers the
# plane frame's question in the code both share.
struct _GmshRuledChart{L,F}
    lift::L
    form::F
    tag::Int
    lc::Float64
    occ::Bool
end

@inline _surface_metric_lift(chart::_GmshRuledChart,u,v)=chart.lift(Float64(u),Float64(v))
_native_frame_lift(chart::_GmshRuledChart)=chart.lift
_native_smoothing_metric(chart::_GmshRuledChart)=chart.form

# `buildMetric`: `firstDer` dot products, `(du.du, dv.du, dv.dv)`.
struct _GmshRuledFirstForm{L}
    lift::L
end
function (form::_GmshRuledFirstForm)(u,v)
    u=Float64(u);v=Float64(v)
    du,dv=_ruled_jacobian(form.lift,form.lift(u,v),u,v)
    return (Mesh2D._gmsh_dot3(du,du),Mesh2D._gmsh_dot3(dv,du),
            Mesh2D._gmsh_dot3(dv,dv))
end
_gmsh_chart_du(form::_GmshRuledFirstForm,u,v)=
    first(_ruled_jacobian(form.lift,form.lift(u,v),u,v))

# How `refine!` works for the values of Mesh.Algorithm that insert points.
# BAMG starts from a Delaunay mesh.
_gmsh_refine_mode(algorithm)=algorithm in (5,7) ? :delaunay : algorithm==8 ? :frontalquad : :frontal

# The cross field of Mesh.Algorithm 8 (`propagateCrossFieldByDistance`): the angle
# of each boundary line `(node, uv, point), (node, uv, point)` on the surface
# from the direction of u at its middle, `du(u,v)`, towards that of v. Gmsh leaves
# out the sign: lines at 30 and at -30 degrees count alike there, and the cells do
# not follow half of the sides of a turned rectangle.
function _gmsh_surface_cross_field(m::GeoModel,lines,du,caller)
    m.meshing.cross_field_closest_point || throw(ArgumentError(
        "$caller: Mesh.Algorithm=8 requires Mesh.CrossFieldClosestPoint=1"))
    return Mesh2D._gmsh_cross_field(map(lines) do ((a,uva,xa),(b,uvb,xb))
        along=Mesh2D._gmsh_normalize3(Mesh2D._gmsh_sub3(xb,xa))
        first=Mesh2D._gmsh_normalize3(du((uva[1]+uvb[1])*0.5,(uva[2]+uvb[2])*0.5))
        ((a,uva),(b,uvb),_gm87_atan2(copysign(Mesh2D._gmsh_norm3(Mesh2D._gmsh_cross3(first,along)),
            uvb[2]-uva[2]),Mesh2D._gmsh_dot3(first,along)))
    end)
end
_gmsh_source_cross_field(m,algorithm,source,du,caller)=algorithm!=8 ? nothing :
    _gmsh_surface_cross_field(m,[map(row->(source.tags[row],(source.x[row],source.y[row]),
        source.world[row]),line) for line in source.boundaries],du,caller)

function _gmsh_ruled_chart(m::GeoModel,tag::Int,caller)
    lift=_ruled_surface_evaluator(m,tag,caller)
    return _GmshRuledChart(lift,_GmshRuledFirstForm(lift),tag,_model_lc(m),false)
end

# `reparamMeshVertexOnFace` of a source node on the ruled chart.
function _gmsh_ruled_source_parameters(m::GeoModel,chart::_GmshRuledChart,
                                       owner,parameter,point,caller)
    silent=Returns(nothing)
    if owner[1]==0 && haskey(m.points,Int(owner[2]))
        return _ruled_vertex_parameters(m,chart.tag,Int(owner[2]),chart.lc,
            false,silent,silent,caller,false)
    elseif owner[1]==1 && haskey(m.curves,Int(owner[2]))
        value=parameter===nothing || isempty(parameter) ? 0.0 : parameter[1]
        return _ruled_curve_parameters(m,chart.tag,Int(owner[2]),value,chart.lc,
            false,silent,silent,caller,false)
    end
    throw(ArgumentError("$caller: Surface[$(chart.tag)] source node has no ruled parameters"))
end

@inline function _gmsh_native_surface_parameters(frame::_GmshNativePlaneFrame,point)
    offset=Mesh2D._gmsh_sub3(point,frame.origin)
    return (Mesh2D._gmsh_dot3(offset,frame.first),
            Mesh2D._gmsh_dot3(offset,frame.second))
end

@inline function _surface_metric_lift(frame::_GmshNativePlaneFrame,u,v)
    # `ElSLib::PlaneValue`, as `_occ_surface_point` evaluates it.
    frame.occ && return ntuple(axis->
        _occ_fma(u,frame.first[axis],v*frame.second[axis])+frame.origin[axis],3)
    return ntuple(axis->frame.origin[axis]+frame.first[axis]*u+frame.second[axis]*v,3)
end

# Boundary Curves in the order upstream's `gf->edges()` hands them to
# `getNodeCopies`: that order fills the `unordered_map` whose iteration is the
# insertion order of the initial triangulation, so it decides the mesh. A
# built-in face lists its Curve Loop as declared, an OpenCASCADE face its
# wire (a Box face's wire is OpenCASCADE's own: -1,4,3,-2 for face 1).
function _gmsh_native_surface_curves(m::GeoModel,tag::Int)
    haskey(m.surfaces,tag) || return _discrete_face_curves(m,tag)
    curves=Int[];seen=Set{Int}()
    for signed in _model_surface_boundary_curves(m,tag,"mesh_model_surface";orient_holes=true)
        curve=abs(signed)
        # A curve that is a point on the Surface has no Lines.
        (curve in seen || _curve_type(m,curve)===:degenerate) && continue
        push!(curves,curve);push!(seen,curve)
    end
    return curves
end

# `GEdge::point` as `computeMeanPlane` samples it. A built-in Circle, Ellipse
# or spline is evaluated like the API's `getValue` and the 1-D node emission
# (`_model_high_order_curve_point`): on Windows x86 that is MinGW's paired
# FSINCOS of Gmsh's build, one ulp away from `_model_curve_point` on some
# arguments. A unit quarter Circle at u=0.666 gave y=0.865501330253019 for
# 0.8655013302530189, tilting the mean Plane's first axis to
# (-0.0,0.9999999999999999,0.0) instead of (-0.0,1.0,0.0); the cocircular
# boundary of a disk then broke its Delaunay ties otherwise (an extruded GEO
# cylinder's base: 162 triangles, Gmsh 158). Elsewhere both are one formula.
function _gmsh_native_curve_sample(m::GeoModel,curve::Int,parameter,caller)
    if !haskey(m.discrete,(1,curve)) && _occ_geometry(m,curve)===nothing
        kind=_curve_type(m,curve)
        if kind===:line
            a,b=m.curves[curve];first=m.points[a];last=m.points[b]
            return ntuple(axis->first[axis]+parameter*(last[axis]-first[axis]),3)
        elseif kind in (:circle,:ellipse) || kind in _SPLINE_CURVE_TYPES
            adapter=_model_high_order_curve_geometry(m,curve,caller)
            adapter===nothing || adapter.kind in (:arc,:spline) &&
                return _model_high_order_curve_point(adapter,Float64(parameter),caller)
        end
    end
    return _model_curve_point(m,curve,parameter,caller)
end

function _gmsh_native_surface_frame(m::GeoModel,tag::Int,options,caller)
    geometry=get(m.surface_geometry,tag,nothing)
    if geometry!==nothing && hasproperty(geometry,:occ)
        geometry.occ===:plane || throw(ArgumentError(
            "$caller: native Surface[$tag] requires its actual Plane parametrization"))
        return _GmshNativePlaneFrame(geometry.center,geometry.X,geometry.Y,geometry.axis,true)
    end
    receipt=get(m.meshing.native_geo_kernel.plane_frames,tag,nothing)
    receipt===nothing || return _GmshNativePlaneFrame(
        receipt.origin,receipt.first,receipt.second,receipt.normal)
    # Models assembled through the direct Julia API have no native-GEO birth
    # receipt. Use the same constructor fit, including its singular-vector
    # fallback when a closed Curve supplies only two fast-path samples.
    return _gmsh_native_plane_birth_frame(m,tag,options.geometry_tolerance,options.ctx_lc)
end

# The world coordinates of each row of a planar product whose coordinates are
# still its (u,v): a source vertex keeps its own point, a new vertex is lifted
# from the frame, exactly as the final coordinates are published.
function _gmsh_native_surface_world_rows(product,source,frame)
    mesh=product.mesh
    physical=Matrix{Float64}(undef,3,nnodes(mesh))
    for row in axes(physical,2)
        original=get(source.positions,product.node_tags[row],0)
        physical[:,row].=original>0 ? source.world[original] :
            _surface_metric_lift(frame,mesh.coords[1,row],mesh.coords[2,row])
    end
    return physical
end

function _gmsh_native_surface_canonical_orientation(m,tag,mesh,physical,caller)
    geometry=get(m.surface_geometry,tag,nothing)
    geometry!==nothing && hasproperty(geometry,:occ) && geometry.occ===:plane || return mesh
    cells=if mesh isa Mesh
        mesh.tris
    else
        block=findfirst(block->msh_dimension(block.msh)==2 && !isempty(block.nodes),mesh.blocks)
        block===nothing && return mesh
        mesh.blocks[block].nodes
    end
    isempty(cells) && return mesh
    normal=_occ_surface_normal(geometry,0.0,0.0)
    a=ntuple(axis->physical[axis,cells[1,1]],3)
    b=ntuple(axis->physical[axis,cells[2,1]],3)
    c=ntuple(axis->physical[axis,cells[3,1]],3)
    product=_model_orientation_dot(_model_orientation_cross(
        _model_orientation_sub(b,a),_model_orientation_sub(c,a)),normal)
    product>0 && return mesh
    # orientMeshGFace runs at the end of generate(): a Volume meshed in the
    # same call sees this face before the reversal.
    _model_record_orientation_flip!(m,tag)
    return _reversed_surface_mesh(mesh,caller,tag)
end

# orientMeshGFace on a built-in Plane. Its producers emit the winding of the
# mean-plane frame, which `computeMeanPlane` fits to Curve samples taken in
# each Curve's own direction; `gmshFace::normal` instead orients the Plane by
# the winding of its signed Curve Loops. A negative exterior loop, or a loop of
# negated Curves ({-4,-3,-2,-1}), turns that normal over the same frame, and
# Gmsh 4.15.2 then reverses every cell. The first nondegenerate cell is
# compared with the normal `model_normal` (the API's `getNormal`) reports at
# its centroid; a Reverse constraint the producer has already applied flips
# the expected side. A periodic slave keeps its master's copied winding, as
# upstream leaves `getMeshMaster() != gf` alone. The flip is recorded like
# the OCC Plane's, so a Volume meshed in the same generate() still reads the
# cells as the producer left them.
function _gmsh_native_builtin_plane_orientation(m::GeoModel,tag::Int,production,caller)
    _surface_type(m,tag)===:plane || return production
    geometry=get(m.surface_geometry,tag,nothing)
    geometry!==nothing && hasproperty(geometry,:occ) && return production
    haskey(m.periodic,(2,tag)) && return production
    mesh=production isa _ModelSurfaceProduction ? production.mesh : production
    mesh isa Union{Mesh,MixedMesh} || return production
    opposed=_model_orientation_opposed(m,tag,mesh)
    if opposed!==nothing && opposed!=get(m.meshing.reverse,(2,tag),false)
        _model_record_orientation_flip!(m,tag)
        reversed=_reversed_surface_mesh(mesh,caller,tag)
        production isa _ModelSurfaceProduction || return reversed
        return _ModelSurfaceProduction(reversed,production.node_tags,
            production.node_owners,production.node_parameters,
            production.retained_nodes,production.node_high_water,
            production.element_tags,production.element_high_water,
            production.birth_rows,production.constructor_mesh,
            production.source_node_updates,production.native_recombine_events,
            production.curve_chains)
    end
    return production
end

struct _ModelSurfaceSource
    x::Vector{Float64}
    y::Vector{Float64}
    tags::Vector{UInt64}
    owners::Vector{Tuple{Int,Int32}}
    parameters::NodeParameterColumn
    world::Vector{NTuple{3,Float64}}
    positions::Dict{UInt64,Int}
    occurrence::Vector{UInt64}
    segments::Vector{NTuple{3,Int}}
    boundaries::Vector{Tuple{Int,Int}}
    internals::Vector{Tuple{Int,Int}}
    point_positions::Dict{Int,Int}
    # Source rows minted by forced periodic subdivision — actual nodes the
    # surface producer creates for a Curve, not retained lower products.
    forced_rows::Set{Int}
    # A coincident embedded endpoint can share the boundary's triangulation
    # vertex while its Line cells retain their original Point identity.
    endpoint_tags::Union{Nothing,Dict{Tuple{Int32,Int},UInt64}}
end

_ModelSurfaceSource(endpoint_tags=nothing)=_ModelSurfaceSource(Float64[],Float64[],UInt64[],
    Tuple{Int,Int32}[],Union{Nothing,NodeParameter}[],NTuple{3,Float64}[],
    Dict{UInt64,Int}(),UInt64[],NTuple{3,Int}[],Tuple{Int,Int}[],
    Tuple{Int,Int}[],Dict{Int,Int}(),Set{Int}(),endpoint_tags)

"""
    _CrossedCurves(surface, segments, folded)

Boundary segments of a Surface that cannot all be edges of its initial mesh,
because the polygon of its boundary crosses itself in the parameter plane: each
as its Curve and the nodes at its ends. With `folded` nothing crosses, but
MeshAdapt left triangles of a periodic face turned against its normal, and
the segments are those of the whole boundary. Generation halves the segments and
meshes the Surfaces again, as Gmsh's `remeshUnrecoveredEdges` does, at most
`Mesh.MaxRetries` times. To a caller that meshes one Surface it is an error.
"""
struct _CrossedCurves <: Exception
    surface::Int
    segments::Vector{Tuple{Int32,NTuple{2,UInt64}}}
    folded::Bool
end
_crossed_curve_names(crossed::_CrossedCurves)=
    join(sort!(unique(Int(curve) for (curve,_) in crossed.segments)),", ")
Base.showerror(io::IO,crossed::_CrossedCurves)=print(io,"the curve mesh of " *
    "Surface[$(crossed.surface)] crosses itself in the parameter plane (Curves " *
    "$(_crossed_curve_names(crossed))); use a smaller mesh size")

# Bring back the segments that the initial mesh of a Surface lost.
function _gmsh_native_recover_segments!(product,source::_ModelSurfaceSource,tag::Int)
    crossed=Mesh2D._gmsh_poly_recover_segments!(product,source.segments,
        length(source.boundaries),tag)
    isempty(crossed) && return nothing
    label(curve,v)=source.endpoint_tags===nothing ? source.tags[v] :
        get(source.endpoint_tags,(curve,v),source.tags[v])
    throw(_CrossedCurves(tag,[(curve=Int32(abs(owner));(curve,(label(curve,a),label(curve,b))))
        for (a,b,owner) in source.segments[crossed]],false))
end

function _gmsh_native_surface_add_source!(source,m,mesh,row,frame,caller;
                                         surface_tag,ctx_lc)
    data=mesh.entity_data
    tag=data.external_node_tags[row]
    point=ntuple(axis->mesh.coords[axis,row],3)
    owner=data.node_entities[row]
    previous=get(source.positions,tag,0)
    if previous!=0
        isequal(source.world[previous],point) && source.owners[previous]==owner ||
            throw(ArgumentError("$caller: actual lower node $tag has conflicting identity data"))
        return previous
    end
    all(isfinite,point) || throw(ArgumentError("$caller: actual lower node $tag is not finite"))
    parameter=data.node_parametric[row]
    # Native Curve vertices are reparametrized through their stored Curve U.
    # Their actual mesh coordinates can have been edited independently of U.
    # Native GEO Points on a Plane and discrete Curve vertices instead use
    # their actual coordinates (MVertex.cpp reparamMeshVertexOnFace).
    u,v=if frame isa _GmshRuledChart
        _gmsh_ruled_source_parameters(m,frame,owner,parameter,point,caller)
    elseif frame.occ && owner[1]==1 && haskey(m.curves,Int(owner[2]))
        value=parameter===nothing || isempty(parameter) ? 0.0 : parameter[1]
        _occ_edge_reparam_on_face(m,m.surface_geometry[surface_tag],
            Int(owner[2]),value,1,ctx_lc,caller)
    elseif frame.occ && owner[1]==0 && haskey(m.points,Int(owner[2]))
        _occ_vertex_reparam_on_face(m,surface_tag,m.surface_geometry[surface_tag],
            Int(owner[2]),1,ctx_lc)
    elseif owner[1]==1 && haskey(m.curves,Int(owner[2]))
        # Original MVertex instances can be associated with a Curve by P2
        # pruning. Their base getParameter writes zero and returns false;
        # native reparamOnFace consumes that scalar before its warning.
        value=parameter===nothing || isempty(parameter) ? 0.0 : parameter[1]
        _gmsh_native_surface_parameters(frame,
            _gmsh_native_curve_sample(m,Int(owner[2]),value,caller))
    else
        _gmsh_native_surface_parameters(frame,point)
    end
    isfinite(u) && isfinite(v) || throw(ArgumentError(
        "$caller: actual lower node $tag has non-finite Surface parameters"))
    push!(source.x,u);push!(source.y,v);push!(source.tags,tag)
    push!(source.owners,owner);push!(source.world,point)
    push!(source.parameters,parameter)
    position=length(source.tags);source.positions[tag]=position
    owner[1]==0 && (source.point_positions[Int(owner[2])]=position)
    return position
end

# The lower product of one boundary Curve, as the producer reads it: the mesh
# holding the rows, the row of each product node, and the Line blocks whose
# node indices are positions in `rows`. From an authority this is a view of
# its own storage (`_model_mesh_product_rows`); the detached, validated
# MixedMesh that `_model_mesh_product` cuts for the same Curve cost 46 KB and
# 440 heap objects per face to read a polyline of about six nodes.
function _gmsh_native_surface_curve_rows(input,curve,caller)
    if input isa _ModelMeshAuthority
        view=_model_mesh_product_rows(input,1,curve)
        view===nothing || return view.mesh,view.rows,view.blocks
    end
    mesh=_model_mesh_product(input,1,curve;caller)
    mesh!==nothing && mesh.entity_data!==nothing || throw(ArgumentError(
        "$caller: native Surface input lacks actual Curve[$curve] identities"))
    return mesh,Int32.(1:nnodes(mesh)),mesh.blocks
end

# The nodes meshGenerator starts from: those of the Lines on the boundary and
# embedded Curves, and of the embedded Points, counted up to three. A Surface
# with fewer cannot have a mesh. It may have two (a circle of two lines) or
# none, when its Curves are hidden or gave their cells to a partition.
function _gmsh_native_surface_boundary_count(m::GeoModel,tag::Int,input::_ModelMeshAuthority)
    found=Set{Int32}()
    points,curves=_model_surface_embedding_tags(m,tag,"mesh_model_surface")
    for (dim,tags) in ((1,_gmsh_native_surface_curves(m,tag)),(1,curves),(0,points)),entity in tags
        view=_model_mesh_product_rows(input,dim,entity)
        view===nothing && continue
        for block in view.blocks,node in block.nodes
            push!(found,view.rows[node])
            length(found)==3 && return 3
        end
    end
    return length(found)
end

function _gmsh_native_empty_surface(input::_ModelMeshAuthority,node_high_water,element_high_water)
    limit=node_high_water===nothing ?
        maximum(input.mesh.entity_data.external_node_tags;init=UInt64(0)) : UInt64(node_high_water)
    return _ModelSurfaceProduction(Mesh(zeros(3,0)),UInt64[],Tuple{Int,Int32}[],
        NodeParameterColumn(undef,0),falses(0),limit,UInt64[],UInt64(element_high_water))
end

function _gmsh_native_surface_curve!(source,m,input,curve,frame,internal,caller;
                                    surface_tag,ctx_lc,boundary_points=nothing)
    mesh,rows,blocks=_gmsh_native_surface_curve_rows(input,curve,caller)
    mesh.entity_data!==nothing || throw(ArgumentError(
        "$caller: native Surface input lacks actual Curve[$curve] identities"))
    labels=mesh.entity_data.external_node_tags
    visited=Int32[]
    for block in blocks
        block.msh==1 || throw(ArgumentError(
            "$caller: native Curve[$curve] source must have linear Line cells"))
        append!(visited,vec(block.nodes))
    end
    isempty(visited) && throw(ArgumentError("$caller: native Curve[$curve] source has no Line cells"))
    unique!(visited)
    sort!(visited;by=node->labels[rows[node]])
    mapping=zeros(Int,length(rows))
    for node in visited
        row=rows[node]
        if boundary_points!==nothing && mesh.entity_data.node_entities[row][1]==0 &&
                !haskey(source.positions,labels[row])
            point=ntuple(axis->mesh.coords[axis,row],3)
            position=get(boundary_points,point,0)
            if position!=0
                mapping[node]=position
                source.point_positions[Int(mesh.entity_data.node_entities[row][2])]=position
                source.endpoint_tags[(Int32(curve),position)]=labels[row]
                continue
            end
        end
        mapping[node]=_gmsh_native_surface_add_source!(source,m,mesh,row,frame,caller;
            surface_tag,ctx_lc)
        push!(source.occurrence,labels[row])
    end
    for block in blocks,column in axes(block.nodes,2)
        a=mapping[block.nodes[1,column]];b=mapping[block.nodes[2,column]]
        a!=b || throw(ArgumentError("$caller: actual Curve[$curve] has a repeated Line identity"))
        push!(source.segments,(a,b,curve))
        push!(internal ? source.internals : source.boundaries,(a,b))
    end
    return nothing
end

# A periodic relation can synchronize an interior parameter onto a curve
# whose actual lower product has no vertex there — a translated slave copy
# of a master's embedded split is the common producer. The source evaluates
# such parameters into vertices here, so the recovered cells carry matching
# slave/master chains. A forced parameter resolving onto a stored Point row
# reuses that vertex — the same coordinate dedup `_add_surface_curve_point!`
# performs against model points.
function _gmsh_native_surface_forced_vertex!(source::_ModelSurfaceSource,m,
        curve::Int,parameter::Float64,frame,next_tag,caller;
        surface_tag,ctx_lc,_periodic_positions=nothing)
    point=_periodic_forced_curve_point(m,curve,parameter,
        _periodic_positions,caller)
    matched=_matched_surface_vertex(m,
        Dict(tag=>row for (tag,row) in source.point_positions if haskey(m.points,tag)),
        point,curve,caller)
    matched!=0 && return matched
    u,v=if frame isa _GmshRuledChart
        _gmsh_ruled_source_parameters(m,frame,(1,Int32(curve)),[parameter],
            point,caller)
    elseif frame.occ && haskey(m.curves,curve)
        _occ_edge_reparam_on_face(m,m.surface_geometry[surface_tag],
            curve,parameter,1,ctx_lc,caller)
    else
        _gmsh_native_surface_parameters(frame,point)
    end
    isfinite(u) && isfinite(v) || throw(ArgumentError(
        "$caller: Curve[$curve] forced subdivision is not finite on the " *
        "Surface"))
    next_tag===nothing && throw(ArgumentError(
        "$caller: forced Curve subdivision needs a node label allocator"))
    next_tag[]==typemax(UInt64) && throw(ArgumentError(
        "$caller: forced Curve subdivision exhausts UInt64 labels"))
    label=next_tag[]+UInt64(1)
    next_tag[]=label
    push!(source.x,u);push!(source.y,v);push!(source.tags,label)
    push!(source.owners,(1,Int32(curve)));push!(source.world,point)
    push!(source.parameters,Float64[parameter])
    position=length(source.tags);source.positions[label]=position
    push!(source.occurrence,label)
    push!(source.forced_rows,position)
    return position
end

# Expand every constrained source segment whose owning Curve carries a
# forced parameter strictly inside the segment's parameter span. The forced
# lists live in the curve's native frame and already include both bounds, so
# interior values land in exactly one cell; each fragment keeps the
# segment's owner and its boundary/internal classification.
function _gmsh_native_surface_forced_subdivide!(source::_ModelSurfaceSource,m,
        forced,frame,next_tag,caller;surface_tag,ctx_lc,
        _periodic_positions=nothing)
    (forced===nothing || isempty(forced)) && return nothing
    # Almost every call has nothing to insert: the forced parameters are the
    # Curve's own nodes. Building a chain per segment and rewriting the three
    # segment lists to their own contents cost about twenty heap objects per
    # boundary segment, so look first, without allocating.
    _gmsh_native_surface_forced_needed(source,m,forced,caller) || return nothing
    function endpoint_parameter(position,curve,t0,t1,at_start)
        owner=source.owners[position]
        if owner[1]==1 && Int(owner[2])==curve
            parameter=source.parameters[position]
            parameter!==nothing && !isempty(parameter) && return parameter[1]
        end
        a,b=_model_curve_ends(m,curve)
        # A closed curve's wrap vertex is both endpoints: it leaves at t0 as a
        # segment's start and arrives at t1 as its end. Resolving both to t0
        # would re-insert every earlier interior vertex in the closing cell.
        position==get(source.point_positions,a,-1) &&
            return (a==b && !at_start) ? t1 : t0
        position==get(source.point_positions,b,-1) && return t1
        return nothing
    end
    chains=Dict{Tuple{Int,Int},Vector{Int}}()
    for (a,b,owner) in source.segments
        haskey(chains,(a,b)) && continue
        parameters=get(forced,owner,nothing)
        degenerated=owner in m.meshing.degenerated
        chain=Int[a]
        if parameters!==nothing && !degenerated
            t0,t1=_model_curve_param_bounds(m,owner,caller)
            pa=endpoint_parameter(a,owner,t0,t1,true)
            pb=endpoint_parameter(b,owner,t0,t1,false)
            if pa!==nothing && pb!==nothing
                tolerance=128eps(Float64)*max(abs(t0),abs(t1))
                lo,hi=minmax(pa,pb)
                interior=sort!([u for u in parameters if
                                lo+tolerance<u<hi-tolerance];rev=pa>pb)
                for parameter in interior
                    push!(chain,_gmsh_native_surface_forced_vertex!(
                        source,m,owner,parameter,frame,next_tag,caller;
                        surface_tag,ctx_lc,_periodic_positions))
                end
            end
        end
        push!(chain,b)
        chains[(a,b)]=chain
    end
    segments=NTuple{3,Int}[]
    for (a,b,owner) in source.segments
        chain=chains[(a,b)]
        for index in 1:(length(chain)-1)
            push!(segments,(chain[index],chain[index+1],owner))
        end
    end
    for records in (source.boundaries,source.internals)
        expanded=Tuple{Int,Int}[]
        for (a,b) in records
            chain=get(chains,(a,b),nothing)
            chain===nothing && (chain=Int[a,b])
            for index in 1:(length(chain)-1)
                push!(expanded,(chain[index],chain[index+1]))
            end
        end
        empty!(records);append!(records,expanded)
    end
    copy!(resize!(source.segments,length(segments)),segments)
    return nothing
end

# The parameter of source row `position` on `curve`, as the subdivision
# below reads it; `nothing` when the row is neither a node of the Curve nor
# one of its end Points.
function _gmsh_native_surface_forced_endpoint(source::_ModelSurfaceSource,m,
        position::Int,curve::Int,t0::Float64,t1::Float64,at_start::Bool)
    owner=source.owners[position]
    if owner[1]==1 && Int(owner[2])==curve
        parameter=source.parameters[position]
        parameter!==nothing && !isempty(parameter) && return parameter[1]
    end
    a,b=_model_curve_ends(m,curve)
    position==get(source.point_positions,a,-1) &&
        return (a==b && !at_start) ? t1 : t0
    position==get(source.point_positions,b,-1) && return t1
    return nothing
end

# Whether `_gmsh_native_surface_forced_subdivide!` would insert a vertex into
# any segment.
function _gmsh_native_surface_forced_needed(source::_ModelSurfaceSource,m,
                                            forced,caller)
    for (a,b,owner) in source.segments
        parameters=get(forced,owner,nothing)
        (parameters===nothing || owner in m.meshing.degenerated) && continue
        t0,t1=_model_curve_param_bounds(m,owner,caller)::Tuple{Float64,Float64}
        pa=_gmsh_native_surface_forced_endpoint(source,m,a,owner,t0,t1,true)
        pb=_gmsh_native_surface_forced_endpoint(source,m,b,owner,t0,t1,false)
        (pa===nothing || pb===nothing) && continue
        tolerance=128eps(Float64)*max(abs(t0),abs(t1))
        lo,hi=minmax(pa,pb)
        for u in parameters
            lo+tolerance<u<hi-tolerance && return true
        end
    end
    return false
end

function _gmsh_native_surface_source(m::GeoModel,tag::Int,input,frame,caller;
                                     ctx_lc=0.0,forced=nothing,
                                     next_tag=nothing,
                                     _periodic_positions=nothing)
    points,curves=_model_surface_embedding_tags(m,tag,caller)
    # A GEO Curve embedded in a plane can meet a corner at an independent
    # Point with exactly the same XYZ. Use the boundary row for face cells
    # while retaining each consumed Curve's original endpoint UID below.
    planar_embeds=!isempty(curves) && frame isa _GmshNativePlaneFrame && !frame.occ
    source=_ModelSurfaceSource(planar_embeds ? Dict{Tuple{Int32,Int},UInt64}() : nothing)
    boundaries=_gmsh_native_surface_curves(m,tag)
    for curve in boundaries
        _gmsh_native_surface_curve!(source,m,input,curve,frame,false,caller;
            surface_tag=tag,ctx_lc)
    end
    isempty(intersect(Set(boundaries),Set(curves))) || throw(ArgumentError(
        "$caller: a Surface boundary Curve cannot also be embedded"))
    boundary_points=planar_embeds ? Dict(source.world[position]=>position
        for position in values(source.point_positions)) : nothing
    first_internal=length(source.tags)+1
    for curve in curves
        _gmsh_native_surface_curve!(source,m,input,curve,frame,true,caller;
            surface_tag=tag,ctx_lc,boundary_points)
    end
    # A transfinite subdivision can land exactly on a face-embedded Point.
    # The initial triangulation needs a single vertex there, just as for a
    # forced split of the same embedded Curve. Match only real interior
    # Curve nodes at identical coordinates, never nearby recovery vertices.
    coincident=nothing
    if !isempty(points) && first_internal<=length(source.tags) &&
            frame isa _GmshNativePlaneFrame && !frame.occ
        coincident=Dict{NTuple{3,Float64},Int}()
        for position in first_internal:length(source.tags)
            source.owners[position][1]==1 || continue
            key=source.world[position]
            coincident[key]=haskey(coincident,key) ? 0 : position
        end
    end
    replacements=nothing
    for point in points
        mesh=_model_mesh_product(input,0,point;caller)
        mesh!==nothing && mesh.entity_data!==nothing || throw(ArgumentError(
            "$caller: embedded Point[$point] lacks actual source identities"))
        rows=unique(Int32[node for block in mesh.blocks for node in block.nodes])
        length(rows)==1 || throw(ArgumentError(
            "$caller: embedded Point[$point] needs an explicit unique actual producer node"))
        row=only(rows)
        if coincident!==nothing
            key=ntuple(axis->mesh.coords[axis,row],3)
            position=get(coincident,key,-1)
            position==0 && throw(ArgumentError(
                "$caller: embedded Point[$point] coincides with multiple source vertices"))
            if position>0 && _gmsh_native_surface_parameters(frame,key)==
                    (source.x[position],source.y[position])
                uid=mesh.entity_data.external_node_tags[row]
                haskey(source.positions,uid) && throw(ArgumentError(
                    "$caller: embedded Point[$point] conflicts with actual lower node $uid"))
                coincident[key]=0
                source.point_positions[point]=position
                replacements===nothing && (replacements=Dict{UInt64,Tuple{
                    UInt64,Tuple{Int,Int32},Union{Nothing,NodeParameter}}}())
                replacements[source.tags[position]]=(uid,mesh.entity_data.node_entities[row],
                    mesh.entity_data.node_parametric[row])
                continue
            end
        end
        position=_gmsh_native_surface_add_source!(source,m,mesh,row,frame,caller;
            surface_tag=tag,ctx_lc)
        source.point_positions[point]=position
        push!(source.occurrence,mesh.entity_data.external_node_tags[row])
    end
    _gmsh_native_surface_forced_subdivide!(source,m,forced,frame,next_tag,
        caller;surface_tag=tag,ctx_lc,_periodic_positions)
    # Keep the Curve parameter through the subdivision pass, then publish
    # the Point UID on the recovered chain in both incident segments.
    if replacements!==nothing
        for (old,(uid,owner,parameter)) in replacements
            position=pop!(source.positions,old)
            source.positions[uid]=position
            source.tags[position]=uid
            source.owners[position]=owner
            source.parameters[position]=parameter
        end
        for i in eachindex(source.occurrence)
            replacement=get(replacements,source.occurrence[i],nothing)
            replacement===nothing || (source.occurrence[i]=replacement[1])
        end
    end
    return source
end

# The source vertices bucketed on a uniform grid over their (u,v) box, about
# one vertex per cell and the cells as square as the box allows. A vertex on
# a segment lies in the segment's bounding box, hence in a cell that box
# covers: the cell of a coordinate is monotone in it. Testing every vertex
# against every segment made the two scans below quadratic in the boundary
# (a 200 x 1 rectangle at MeshSizeMax=0.01 has 40,200 source rows).
struct _GmshSourceGrid
    xmin::Float64
    ymin::Float64
    sx::Float64
    sy::Float64
    nx::Int
    ny::Int
    offsets::Vector{Int}
    items::Vector{Int}
end

@inline _gmsh_source_axis(value,low,scale,count)=
    1+Int(clamp(floor((value-low)*scale),0.0,Float64(count-1)))
@inline _gmsh_source_cell(grid::_GmshSourceGrid,x,y)=
    _gmsh_source_axis(x,grid.xmin,grid.sx,grid.nx)+
    grid.nx*(_gmsh_source_axis(y,grid.ymin,grid.sy,grid.ny)-1)

function _gmsh_source_grid(x::Vector{Float64},y::Vector{Float64})
    n=length(x)
    n==0 && return _GmshSourceGrid(0.0,0.0,0.0,0.0,1,1,[1,1],Int[])
    xmin,xmax=extrema(x);ymin,ymax=extrema(y)
    wx=xmax-xmin;wy=ymax-ymin
    nx,ny=if wx>0 && wy>0
        aspect=sqrt(n*wx/wy)
        clamp(round(Int,aspect),1,n),clamp(round(Int,n/aspect),1,n)
    else
        wx>0 ? (n,1) : wy>0 ? (1,n) : (1,1)
    end
    sx=wx>0 ? nx/wx : 0.0;sy=wy>0 ? ny/wy : 0.0
    grid=_GmshSourceGrid(xmin,ymin,sx,sy,nx,ny,zeros(Int,nx*ny+1),Vector{Int}(undef,n))
    offsets=grid.offsets
    for v in 1:n
        offsets[_gmsh_source_cell(grid,x[v],y[v])+1]+=1
    end
    offsets[1]=1
    for cell in 1:nx*ny
        offsets[cell+1]+=offsets[cell]
    end
    fill=copy(offsets)
    for v in 1:n
        cell=_gmsh_source_cell(grid,x[v],y[v])
        grid.items[fill[cell]]=v;fill[cell]+=1
    end
    return grid
end

# The grid cell range covering a box: x range, then y range.
@inline _gmsh_source_cells(grid::_GmshSourceGrid,lo_x,hi_x,lo_y,hi_y)=(
    _gmsh_source_axis(lo_x,grid.xmin,grid.sx,grid.nx):_gmsh_source_axis(hi_x,grid.xmin,grid.sx,grid.nx),
    _gmsh_source_axis(lo_y,grid.ymin,grid.sy,grid.ny):_gmsh_source_axis(hi_y,grid.ymin,grid.sy,grid.ny))

# A source this small is scanned row by row: that scan allocates nothing.
const _GMSH_SOURCE_GRID_ROWS=128
_gmsh_source_grid_for(source)=length(source.x)<=_GMSH_SOURCE_GRID_ROWS ? nothing :
    _gmsh_source_grid(source.x,source.y)

# Whether source row `v` lies exactly on the segment a-b it does not end.
@inline function _gmsh_source_on_segment(source,v,a,b,ax,ay,bx,by,lo_x,hi_x,lo_y,hi_y,scratch)
    (v==a || v==b) && return false
    vx,vy=source.x[v],source.y[v]
    (lo_x<=vx<=hi_x && lo_y<=vy<=hi_y) || return false
    return Mesh2D._gmsh_orient2_value((ax,ay),(bx,by),(vx,vy),scratch)==0.0
end

# Whether any source vertex lies exactly on a segment it does not end: the
# test `_gmsh_native_surface_split_constraints!` applies per segment.
function _gmsh_native_surface_split_needed(source::_ModelSurfaceSource,scratch,
                                           grid=_gmsh_source_grid_for(source))
    for (a,b,_) in source.segments
        ax,ay=source.x[a],source.y[a]
        bx,by=source.x[b],source.y[b]
        (bx-ax!=0.0 || by-ay!=0.0) || continue
        lo_x,hi_x=minmax(ax,bx);lo_y,hi_y=minmax(ay,by)
        if grid===nothing
            for v in eachindex(source.x)
                _gmsh_source_on_segment(source,v,a,b,ax,ay,bx,by,lo_x,hi_x,lo_y,hi_y,
                    scratch) && return true
            end
        else
            xs,ys=_gmsh_source_cells(grid,lo_x,hi_x,lo_y,hi_y)
            for cy in ys,cx in xs
                cell=cx+grid.nx*(cy-1)
                for slot in grid.offsets[cell]:grid.offsets[cell+1]-1
                    _gmsh_source_on_segment(source,grid.items[slot],a,b,ax,ay,bx,by,
                        lo_x,hi_x,lo_y,hi_y,scratch) && return true
                end
            end
        end
    end
    return false
end

# A source vertex can sit exactly on a supplied segment — an embedded Point
# on an embedded Curve chain is the common producer. Like
# `Mesh2D._insert_segment!`, the constraint then becomes the ordered chain of
# recovered sub-edges; every fragment keeps the segment's owner and its
# boundary/internal classification.
function _gmsh_native_surface_split_constraints!(source::_ModelSurfaceSource)
    scratch=Mesh2D._GmshOrientScratch()
    grid=_gmsh_source_grid_for(source)
    # No source vertex on any segment is the ordinary case, and then every
    # chain below is the segment itself: nothing to rewrite.
    _gmsh_native_surface_split_needed(source,scratch,grid) || return nothing
    chains=Dict{Tuple{Int,Int},Vector{Int}}()
    for (a,b,_) in source.segments
        haskey(chains,(a,b)) && continue
        ax,ay=source.x[a],source.y[a]
        bx,by=source.x[b],source.y[b]
        dx=bx-ax;dy=by-ay
        hits=Tuple{Float64,Int}[]
        if dx!=0.0 || dy!=0.0
            lo_x,hi_x=minmax(ax,bx);lo_y,hi_y=minmax(ay,by)
            denom=dx*dx+dy*dy
            hit!(v)=_gmsh_source_on_segment(source,v,a,b,ax,ay,bx,by,lo_x,hi_x,
                lo_y,hi_y,scratch) &&
                push!(hits,(((source.x[v]-ax)*dx+(source.y[v]-ay)*dy)/denom,v))
            if grid===nothing
                foreach(hit!,eachindex(source.x))
            else
                xs,ys=_gmsh_source_cells(grid,lo_x,hi_x,lo_y,hi_y)
                for cy in ys,cx in xs
                    cell=cx+grid.nx*(cy-1)
                    for slot in grid.offsets[cell]:grid.offsets[cell+1]-1
                        hit!(grid.items[slot])
                    end
                end
            end
            # The order of the former scan over every row: by position along
            # the segment, then by row.
            sort!(hits)
        end
        chain=Int[a]
        last_x,last_y=ax,ay
        for (_,v) in hits
            # A distinct source row sharing an endpoint's or an earlier hit's
            # coordinates splits nothing — a zero-length fragment is not a
            # legal constraint, and `b` stays the chain's real endpoint.
            (source.x[v]==bx && source.y[v]==by) && continue
            (source.x[v]==last_x && source.y[v]==last_y) && continue
            push!(chain,v)
            last_x,last_y=source.x[v],source.y[v]
        end
        push!(chain,b)
        chains[(a,b)]=chain
    end
    isempty(chains) && return nothing
    segments=NTuple{3,Int}[]
    for (a,b,owner) in source.segments
        chain=chains[(a,b)]
        for index in 1:(length(chain)-1)
            push!(segments,(chain[index],chain[index+1],owner))
        end
    end
    for (records,) in ((source.boundaries,),(source.internals,))
        expanded=Tuple{Int,Int}[]
        for (a,b) in records
            chain=get(chains,(a,b),nothing)
            if chain===nothing
                push!(expanded,(a,b))
            else
                for index in 1:(length(chain)-1)
                    push!(expanded,(chain[index],chain[index+1]))
                end
            end
        end
        empty!(records);append!(records,expanded)
    end
    copy!(resize!(source.segments,length(segments)),segments)
    return nothing
end

# The constrained segments surviving `_gmsh_native_surface_initial` are the
# recovered dim-1 chains: forced periodic subdivisions and on-segment vertex
# splits insert vertices between the consumed cells' endpoints. Emit each
# owning Curve's ordered actual UID chain so the merged dim-1 product can
# receive the subdivision upstream's meshGFace writes back onto each GEdge.
function _gmsh_native_surface_curve_chains(source::_ModelSurfaceSource)
    edges=Dict{Int32,Vector{Tuple{Int,Int}}}()
    order=Int32[]
    for (a,b,owner) in source.segments
        key=Int32(abs(owner))
        if !haskey(edges,key)
            edges[key]=Tuple{Int,Int}[]
            push!(order,key)
        end
        push!(edges[key],(a,b))
    end
    chains=Dict{Int32,Vector{UInt64}}()
    vertex_tag(key,vertex)=source.endpoint_tags===nothing ? source.tags[vertex] :
        get(source.endpoint_tags,(key,vertex),source.tags[vertex])
    for key in order
        adjacency=Dict{Int,Int}()
        incoming=Set{Int}()
        consistent=true
        for (a,b) in edges[key]
            haskey(adjacency,a) && (consistent=false)
            adjacency[a]=b
            push!(incoming,b)
        end
        consistent || continue
        heads=Int[a for (a,b) in edges[key] if !(a in incoming)]
        length(heads)>1 && continue
        vertex=isempty(heads) ? first(edges[key])[1] : only(heads)
        start=vertex
        chain=UInt64[vertex_tag(key,vertex)]
        for _ in eachindex(edges[key])
            vertex=get(adjacency,vertex,0)
            vertex==0 && break
            push!(chain,vertex_tag(key,vertex))
            vertex==start && break
        end
        length(chain)==length(edges[key])+1 || continue
        chains[key]=chain
    end
    return chains
end

function _gmsh_native_surface_initial(source::_ModelSurfaceSource,tag::Int;
                                     cleanup_faces=false)
    _gmsh_native_surface_split_constraints!(source)
    rows=Mesh2D._gmsh_initial_uid_order(source.occurrence)
    order=Int[source.positions[tag] for tag in source.occurrence[rows]]
    product=Mesh2D._gmsh_poly_initial(source.x,source.y,source.segments,order;
        # PolyMesh payload is an operation row. Actual UInt64 public labels
        # determine insertion order above and remain separate for MTri ties.
        vertex_labels=1:length(source.tags),surface_tag=tag)
    _gmsh_native_recover_segments!(product,source,tag)
    return Mesh2D._gmsh_poly_triangulation(product,source.boundaries,source.internals;
        cleanup_surface=cleanup_faces ? tag : nothing)
end

struct _ModelSurfaceProduction{M}
    mesh::M
    node_tags::Vector{UInt64}
    node_owners::Vector{Tuple{Int,Int32}}
    node_parameters::NodeParameterColumn
    retained_nodes::BitVector
    node_high_water::UInt64
    element_tags::Vector{UInt64}
    element_high_water::UInt64
    # Actual constructor traversal can differ from the tensor's row storage.
    birth_rows::Vector{Int32}
    constructor_mesh::Union{Nothing,Mesh,MixedMesh}
    source_node_updates::Dict{UInt64,NTuple{3,Float64}}
    native_recombine_events::Vector{Tuple{Symbol,String}}
    # Ordered actual node UIDs of each consumed Curve chain after forced
    # subdivisions and on-segment vertex splits — the meshGFace write-back
    # payload the merged dim-1 product receives when the recovered chain
    # grew past its consumed elements.
    curve_chains::Dict{Int32,Vector{UInt64}}
end
_ModelSurfaceProduction(mesh,tags,owners,parameters,retained,high_water,
    element_tags,element_high_water,birth_rows,constructor_mesh,source_node_updates,
    native_recombine_events)=_ModelSurfaceProduction(mesh,tags,owners,parameters,
        retained,high_water,element_tags,element_high_water,birth_rows,constructor_mesh,
        source_node_updates,native_recombine_events,Dict{Int32,Vector{UInt64}}())
_ModelSurfaceProduction(mesh,tags,owners,parameters,retained,high_water,
    element_tags,element_high_water,birth_rows,constructor_mesh,source_node_updates)=
    _ModelSurfaceProduction(mesh,tags,owners,parameters,retained,high_water,
        element_tags,element_high_water,birth_rows,constructor_mesh,source_node_updates,
        Tuple{Symbol,String}[])
_ModelSurfaceProduction(mesh,tags,owners,parameters,retained,high_water,
    element_tags,element_high_water,birth_rows,constructor_mesh)=_ModelSurfaceProduction(
        mesh,tags,owners,parameters,retained,high_water,element_tags,element_high_water,
        birth_rows,constructor_mesh,Dict{UInt64,NTuple{3,Float64}}())
_ModelSurfaceProduction(mesh,tags,owners,parameters,retained,high_water,
    element_tags,element_high_water,birth_rows)=_ModelSurfaceProduction(mesh,tags,owners,
        parameters,retained,high_water,element_tags,element_high_water,birth_rows,nothing)
_ModelSurfaceProduction(mesh,tags,owners,parameters,retained,high_water,
    element_tags,element_high_water)=_ModelSurfaceProduction(mesh,tags,owners,
        parameters,retained,high_water,element_tags,element_high_water,
        Int32.(eachindex(tags)))
_ModelSurfaceProduction(mesh,tags,owners,parameters,retained,high_water)=
    _ModelSurfaceProduction(mesh,tags,owners,parameters,retained,high_water,UInt64[],UInt64(0))

function _gmsh_native_surface_export(T,inside,numbers,source::_ModelSurfaceSource,
                                      frame,tag::Int,high_water;projected=false,trace=nothing,
                                      initial=nothing)
    length(numbers)==T.nreal || throw(ArgumentError(
        "native Surface producer labels do not align with actual vertices"))
    used=falses(T.nreal)
    cells=NTuple{3,Int32}[]
    order=Int[triangle for triangle in eachindex(T.alive) if inside[triangle]]
    if trace!==nothing && !isempty(order)
        # The comparison hashed two cell keys per call; read every cell's
        # radius and label triple once. Label triples are distinct, so the
        # order is total and the result does not depend on the sort used.
        radius=Vector{Float64}(undef,length(T.alive))
        priority=Vector{NTuple{3,eltype(numbers)}}(undef,length(T.alive))
        for triangle in order
            radius[triangle]=trace.radii[triangle]
            priority[triangle]=Mesh2D._gmsh_triangle_priority_numbers(numbers,T,triangle)
        end
        sort!(order;lt=(a,b)->begin
            first=radius[a];second=radius[b]
            first>second && return true
            first<second && return false
            return priority[a]<priority[b]
        end)
    end
    # Initial-only parametric faces publish the BDS order after the swaps,
    # before a Delaunay queue has reordered the recovered triangles.
    for (i,triangle) in enumerate(order)
        nodes=initial===nothing ? Mesh2D._gmsh_surface_triangle_nodes(T,triangle,trace) :
            initial[i][2]
        used[nodes[1]]=true;used[nodes[2]]=true;used[nodes[3]]=true
        push!(cells,nodes)
    end
    rows=Int32.(findall(used));mapping=zeros(Int32,T.nreal)
    mapping[rows]=Int32.(1:length(rows))
    coords=Matrix{Float64}(undef,3,length(rows))
    owners=Vector{Tuple{Int,Int32}}(undef,length(rows))
    parameters=NodeParameterColumn(undef,length(rows))
    retained=falses(length(rows))
    for (position,row) in enumerate(rows)
        if row<=length(source.tags)
            coords[:,position].=source.world[row]
            owners[position]=source.owners[row]
            parameters[position]=source.parameters[row]
            retained[position]=!(row in source.forced_rows)
        else
            coords[:,position].=_surface_metric_lift(frame,T.x[row],T.y[row])
            owners[position]=(2,Int32(tag));parameters[position]=[T.x[row],T.y[row]]
        end
        if projected
            coords[1,position]=T.x[row];coords[2,position]=T.y[row]
            coords[3,position]=0.0
        end
    end
    triangles=Matrix{Int32}(undef,3,length(cells))
    for (column,nodes) in enumerate(cells),slot in 1:3
        triangles[slot,column]=mapping[nodes[slot]]
    end
    labels=trace===nothing ? UInt64[] :
        UInt64[trace.elements[triangle] for triangle in order]
    element_max=trace===nothing ? UInt64(0) : trace.element_high_water
    return _ModelSurfaceProduction(Mesh(coords;tris=triangles),numbers[rows],owners,
        parameters,retained,UInt64(high_water),labels,element_max)
end

function _gmsh_native_surface_lower_input(m,options,input,high_water,caller)
    if input!==nothing
        input.mesh!==nothing || throw(ArgumentError(
            "$caller: native Surface input has no actual lower-dimensional products"))
        maximum_tag=input isa _ModelMeshAuthority ? _model_mesh_label_max(input) :
            maximum(input.mesh.entity_data.external_node_tags;init=UInt64(0))
        limit=high_water===nothing ? maximum_tag : UInt64(high_water)
        maximum_tag<=limit || throw(ArgumentError(
            "$caller: native Surface high water omits a consumed actual node label"))
        return input,limit
    end
    # Direct Model callers also use the real detached Point/Curve producer.
    # The registered allocator does not read or publish a live API session.
    # Like upstream `meshGFace`, the plan consumes each already-meshed Curve's
    # stored `mesh_vertices` (`m.curve_params`) verbatim — only a Curve still
    # missing its discretization is graded, and then stored once. Regrading
    # stored parameters would re-derive them from an `options.ctx_lc` whose
    # bounding box samples the stored nodes themselves, so every Surface call
    # would ratchet the shared-edge subdivision and crack the exact weld.
    plan=_model_mesh_generate_higher(m,nothing,Tuple{Int,Int,Mesh}[],
        Vector{Int32}[],Tuple{Int,Int32}[],1,options,caller;
        element_order=1,renumber=false,reuse_curve_params=true)
    merge!(m.curve_params,plan.model.curve_params)
    return plan.model.meshing.mesh_authority,plan.max_node_tag
end

struct _GmshNativeSurfaceBackground{B}
    frame::_GmshNativePlaneFrame
    background::B
end
struct _GmshNativeSurfaceLift
    frame::_GmshNativePlaneFrame
end
(lift::_GmshNativeSurfaceLift)(u,v)=_surface_metric_lift(lift.frame,u,v)
function (background::_GmshNativeSurfaceBackground)(u,v)
    return background.background(_surface_metric_lift(background.frame,u,v)...)
end

function _gmsh_native_surface_vertex_sizes(T,inside,source,m,embedded_points;
                                           floors=source.boundaries)
    sizes=fill(-1.0,T.nreal)
    for triangle in eachindex(T.alive)
        inside[triangle] || continue
        for (first,last) in ((1,2),(1,3),(2,3))
            a=Mesh2D._vert(T,triangle,first);b=Mesh2D._vert(T,triangle,last)
            difference=Mesh2D._gmsh_sub3(source.world[a],source.world[b])
            distance=Mesh2D._gmsh_norm3(difference)
            (sizes[a]<0 || sizes[a]>distance) && (sizes[a]=distance)
            (sizes[b]<0 || sizes[b]>distance) && (sizes[b]=distance)
        end
    end
    # buildMeshGenerationDataStructures caps embedded GVertex sizes before
    # applying the boundary-edge floor. The row comes from its actual Point
    # producer identity, rather than a coordinate lookup into the surface.
    for point in embedded_points
        row=source.point_positions[point]
        sizes[row]=min(sizes[row],_model_vertex_lc(m,point))
    end
    for (a,b) in floors
        half=0.5*Mesh2D._gmsh_norm3(Mesh2D._gmsh_sub3(source.world[a],source.world[b]))
        sizes[a]<half && (sizes[a]=half)
        sizes[b]<half && (sizes[b]=half)
    end
    return sizes
end

# Points embedded in a face can split a triangulation constraint without
# being vertices of the corresponding Line product. Record only free Point
# rows before the face walk. Forced subdivisions already belong to segments.
function _gmsh_free_surface_point_tags(source,m,tag,caller)
    isempty(source.internals) && return nothing
    points,_=_model_surface_embedding_tags(m,tag,caller)
    isempty(points) && return nothing
    free=Set(source.tags[source.point_positions[p]] for p in points)
    for (a,b,_) in source.segments
        delete!(free,source.tags[a])
        delete!(free,source.tags[b])
        isempty(free) && return nothing
    end
    return free
end

# A face can include a touching inner loop or a single loop that visits the
# same CAD Point twice. Recover the exact number of boundary fans from
# distinct incident Curves, never from the output triangles. A Curve that the
# loops use twice (a seam) has triangles on both sides and bounds no fan.
# Embedded curves and merely coincident coordinates cannot grant a waiver.
function _model_boundary_fan_counts(m::GeoModel,tag::Int)
    degree=Dict{Int,Int}()
    haskey(m.surfaces,tag) || return degree
    uses=Dict{Int,Int}()
    for signed in _model_surface_boundary_curves(m,tag,"mesh_model_surface";orient_holes=true)
        uses[abs(signed)]=get(uses,abs(signed),0)+1
    end
    for (curve,n) in uses
        n==1 && _curve_type(m,curve)!==:degenerate || continue
        for point in _model_curve_ends(m,curve)
            point==0 || (degree[point]=get(degree,point,0)+1)
        end
    end
    return Dict(point=>d÷2 for (point,d) in degree if d>=4 && iseven(d))
end

function _model_boundary_fans!(fans,m::GeoModel,tag::Int,owners,part=0,remap=nothing)
    counts=_model_boundary_fan_counts(m,tag)
    isempty(counts) && return fans
    for (row,(dim,point)) in enumerate(owners)
        dim==0 || continue
        count=get(counts,point,0)
        count==0 && continue
        v=remap===nothing ? row : remap[row]
        fans[(Int32(part),Int32(v))]=count
    end
    return fans
end

function _model_validate_surface(m,tag,mesh,owners)
    diagnostic=validate(mesh)
    (diagnostic.ok || !(mesh isa Mesh) || owners===nothing) && return diagnostic
    fans=_model_boundary_fans!(Dict{Tuple{Int32,Int32},Int}(),m,tag,owners)
    isempty(fans) && return diagnostic
    return validate(mesh;_tri_boundary_fans=fans)
end

# copyMesh runs before orientMeshGFace: the mesh of a periodic master as it is
# built, with its nodes in space and the winding of its cells; `nothing` for
# another face.
function _gmsh_constructor_mesh(m::GeoModel,tag::Int,mesh,physical)
    any(pair->first(pair)[1]==2 && abs(Int(last(pair).master_entity))==tag,m.periodic) ||
        return nothing
    mesh isa Mesh && return Mesh(copy(physical);tris=copy(mesh.tris))
    return MixedMesh(copy(physical),ElementBlock[ElementBlock(block.msh,
        copy(block.nodes),copy(block.tags)) for block in mesh.blocks])
end

function _gmsh_native_initial_surface(m::GeoModel,tag::Int,options,input,
                                       high_water,caller;algorithm=3,size_field=nothing,
                                       element_high_water=UInt64(0),
                                       forced=nothing,
                                       _periodic_positions=nothing,
                                       _allow_recombine::Bool=true,edge_bound=nothing)
    _surface_type(m,tag)===:plane || throw(ArgumentError(
        "$caller: native initial Surface[$tag] requires its actual Plane parametrization"))
    authority,limit=_gmsh_native_surface_lower_input(m,options,input,high_water,caller)
    fullquad=_allow_recombine && _model_surface_recombined(m,tag) &&
        m.meshing.recombine_algo in (2,3)
    quad_input=fullquad ? _gmsh_fullquad_input(m,tag,authority,
        element_high_water,options,caller) : nothing
    if quad_input!==nothing
        authority=quad_input.authority
        element_high_water=quad_input.element_high_water
        limit=max(limit,quad_input.node_high_water)
        if quad_input.admitted
            options=_gmsh_fullquad_size_options(options)
            # every edge is halved later
            edge_bound===nothing || (edge_bound=_BamgEdgeBound(edge_bound.field,
                2edge_bound.length,edge_bound.nodes,edge_bound.cells))
        end
    end
    # The temporary coarse view consumed each Curve's halved middles; their
    # stored parameters restore through `middles` instead of forcing a
    # fresh source vertex inside a paired segment (upstream's coarse stage
    # boundary is only the kept vertices).
    quad_input!==nothing && quad_input.admitted && forced!==nothing &&
        (forced=_gmsh_fullquad_forced(forced,quad_input))
    frame=_gmsh_native_surface_frame(m,tag,options,caller)
    # Forced periodic subdivisions mint fresh node labels above the consumed
    # lower-product high water; the raised limit feeds later refinements.
    next_tag=Ref{UInt64}(limit)
    source=_gmsh_native_surface_source(m,tag,authority,frame,caller;
        ctx_lc=options.ctx_lc,forced,next_tag,
        _periodic_positions)
    limit=next_tag[]
    # An OpenCASCADE plane is meshed as meshGenerator meshes any OCC face:
    # `delaunayizeBDS` swaps the initial mesh in the plane's first form, the
    # queue starts from BDS2GMSH's cells, and `optimalPointFrontalB` solves
    # its world circle against `OCCFace::point`.
    occ_chart=frame.occ && algorithm in (5,6,7,8) && length(source.tags)!=3 &&
        quad_input===nothing
    occ_geometry=occ_chart ? m.surface_geometry[tag] : nothing
    initial=nothing
    adapt=algorithm==1 && length(source.tags)!=3
    # Under algorithm 7 a Point on an embedded Curve divides its cell.
    free_points=algorithm==7 ? nothing :
        _gmsh_free_surface_point_tags(source,m,tag,caller)
    if occ_chart
        T,inside,initial=_gmsh_native_ruled_initial(source,tag,
            _GmshOCCFirstForm(occ_geometry))
    elseif adapt
        _gmsh_native_surface_split_constraints!(source)
    else
        T=_gmsh_native_surface_initial(source,tag;cleanup_faces=algorithm==3)
    end
    curve_chains=_gmsh_native_surface_curve_chains(source)
    if free_points!==nothing
        # A periodic relation needs every recovered vertex to synchronize
        # both sides. Ordinary embedded Lines retain their original cells.
        _,embedded_curves=_model_surface_embedding_tags(m,tag,caller)
        for curve in embedded_curves
            chain=get(curve_chains,Int32(curve),nothing)
            chain===nothing && continue
            any(c->c.dim==1 && (c.slave_entity==curve || c.master_entity==curve),
                values(m.periodic)) && continue
            filter!(uid->!(uid in free_points),chain)
        end
    end
    # The committed dim-1 write-back restores each consumed Curve's own
    # (pre-coarse) chain — the temporary paired Line constructors never
    # leave this producer. Genuinely grown chains splice their minted
    # vertices back at their Curve parameters.
    quad_input!==nothing && quad_input.admitted &&
        (curve_chains=_gmsh_fullquad_restored_chains(m,source,curve_chains,
            quad_input,caller))
    occ_chart || adapt || (inside=classify_interior(T))
    numbers=source.tags
    trace=nothing
    # The rows of the lines come first in the triangulation.
    edge_bound===nothing || length(source.tags)<=edge_bound.nodes || throw(ArgumentError(
        "$caller: the nodes on the lines of Surface[$tag] exceed max_nodes"))
    if algorithm in (5,6,7,8) && (length(source.tags)!=3 || edge_bound!==nothing)
        cross=_gmsh_source_cross_field(m,algorithm,source,Returns(frame.first),caller)
        embedded_points,_=_model_surface_embedding_tags(m,tag,caller)
        sizes=_gmsh_native_surface_vertex_sizes(T,inside,source,m,embedded_points)
        # BAMG starts from the sizes on the lines
        background=algorithm==7 ? Returns(GMSH_MAX_SIZE) : _GmshNativeSurfaceBackground(frame,
            _ModelAlgorithmBackgroundSize(m,2,tag,options,size_field,caller))
        background_sizes=copy(sizes)
        model_vertices=Int32[]
        for point in embedded_points
            row=source.point_positions[point]
            background_sizes[row]=background(source.x[row],source.y[row])
            push!(model_vertices,Int32(row))
        end
        extend=algorithm==7 ? 1 : _resolved_extend_from_boundary(m,2,tag)
        # Algorithms 5 and 6 use the field's scalar value for sizing.
        # The metric here describes only the face parametrization.
        trace=if occ_chart
            Mesh2D._gmsh_surface_trace(T,inside,source.world,
                _GmshOCCLift(occ_geometry),element_high_water,sizes,
                background_sizes,extend>0 || extend==-2;
                temporary_cells=count(inside),
                metric=Mesh2D._GmshFirstFundamental(_GmshOCCFirstForm(occ_geometry)),
                initial,cross)
        else
            metric=(Mesh2D._gmsh_dot3(frame.first,frame.first),
                    Mesh2D._gmsh_dot3(frame.first,frame.second),
                    Mesh2D._gmsh_dot3(frame.second,frame.second))
            Mesh2D._gmsh_surface_trace(T,inside,source.world,_GmshNativeSurfaceLift(frame),
                element_high_water,sizes,background_sizes,extend>0 || extend==-2;
                temporary_cells=count(inside),metric,initial,cross)
        end
        insertion=refine!(T;min_angle_deg=0,gmsh_insertion=true,
            gmsh_algorithm=_gmsh_refine_mode(algorithm),
            gmsh_extend_boundary=extend>0 || extend==-2,
            vertex_sizes=sizes,vertex_bgm=background_sizes,bgm_size=background,
            model_vertices=model_vertices,
            gmsh_vertex_numbers=source.tags,gmsh_vertex_high_water=limit,
            return_vertex_numbers=true,_gmsh_surface_trace=trace)
        algorithm==7 && ((T,insertion)=_gmsh_bamg_remesh!(m,tag,T,trace,source.tags,
            insertion.vertex_high_water,length(source.tags),frame,options,size_field,caller;
            bound=edge_bound))
        inside=insertion.interior;numbers=insertion.vertex_numbers
        limit=insertion.vertex_high_water
    end
    if adapt
        metric=(Mesh2D._gmsh_dot3(frame.first,frame.first),
                Mesh2D._gmsh_dot3(frame.second,frame.first),
                Mesh2D._gmsh_dot3(frame.second,frame.second))
        lift,form=frame.occ ? (_GmshOCCLift(m.surface_geometry[tag]),
            _GmshOCCFirstForm(m.surface_geometry[tag])) :
            (_GmshNativeSurfaceLift(frame),(u,v)->metric)
        product,physical=_gmsh_meshadapt_production(m,tag,source,limit,options,caller;
            lift,form,plane=true,size_field,element_high_water,
            normal=_gmsh_meshadapt_normal(frame),
            background=_GmshMeshAdaptBackground(
                _ModelAlgorithmBackgroundSize(m,2,tag,options,size_field,caller)),
            projection=_gmsh_meshadapt_projection(frame,m,tag,Float64(options.ctx_lc),caller))
    else
        product=_gmsh_native_surface_export(T,inside,numbers,source,frame,tag,limit;
            projected=true,trace)
    end
    if trace===nothing && !adapt
        # meshGenerator first constructs the recovered MTriangles, deletes
        # that temporary GFace mesh, then BDS2GMSH constructs the public cells.
        # Its three-vertex shortcut constructs only the public triangle.
        cells=ntris(product.mesh)
        temporary=length(source.tags)==3 ? 0 : cells
        reservation=UInt64(temporary)+UInt64(cells)
        reservation<=typemax(UInt64)-element_high_water || throw(ArgumentError(
            "$caller: initial Surface element births exhaust UInt64 labels"))
        birth_high_water=element_high_water+UInt64(temporary)
        births=UInt64[birth_high_water+UInt64(column) for column in 1:cells]
        product=_ModelSurfaceProduction(product.mesh,product.node_tags,
            product.node_owners,product.node_parameters,product.retained_nodes,
            product.node_high_water,births,birth_high_water+UInt64(cells),product.birth_rows)
    end
    mesh=product.mesh
    if length(source.tags)==3 && ntris(mesh)==1
        nodes=Tuple(mesh.tris[:,1])
        first_block_tags=product.node_tags
        first_slot=argmin(ntuple(slot->first_block_tags[nodes[slot]],3))
        for slot in 1:3
            mesh.tris[slot,1]=nodes[mod1(first_slot+slot-1,3)]
        end
    end
    adapt || (physical=_gmsh_native_surface_world_rows(product,source,frame))
    # Smoothing would turn the right angles of algorithm 8 into sixty degrees.
    if algorithm in (5,6) || algorithm==7 && edge_bound===nothing || algorithm==8 && !_model_surface_recombined(m,tag)
        product,physical=_gmsh_native_surface_smooth(m,tag,product,physical,frame,caller)
        mesh=product.mesh
    end
    # Initial PolyMesh storage is CCW in UV; meshGenerator's recovered
    # MTriangles are CW, and those are the cells `recombineIntoQuads` pairs:
    # the first endpoint of each shared edge and so every quad's corner order
    # follow their winding (unit square, Transfinite 4, Mesh.Algorithm=3,
    # simple recombination: Gmsh 4.15.2 forms the quad (10,12,6,8) and splits
    # its rejected pairs into (5,6,12),(12,1,5),...). Pair the CW cells.
    initial_cells=trace===nothing && !adapt
    pair_reversed=initial_cells && _allow_recombine &&
        _model_surface_recombined(m,tag) && quad_input===nothing &&
        m.meshing.recombine_algo in (0,1)
    if pair_reversed
        mesh=_reversed_surface_mesh(mesh,caller,tag)
        product=_ModelSurfaceProduction(mesh,product.node_tags,
            product.node_owners,product.node_parameters,product.retained_nodes,
            product.node_high_water,product.element_tags,product.element_high_water,
            product.birth_rows)
    end
    # Whether the published coordinates are `physical` rather than a lift of
    # each row's UV.
    world_rows=adapt || quad_input!==nothing && quad_input.admitted
    if _allow_recombine && _model_surface_recombined(m,tag)
        recombine_algorithm=m.meshing.recombine_algo
        recombine_algorithm in (0,1,2,3,4) || throw(ArgumentError(
            "$caller: native Surface[$tag] experimental recombination is not implemented"))
        protected=_embedded_protected_edges(mesh,source.x,source.y,source.internals)
        if recombine_algorithm==4
            product,physical=_gmsh_native_surface_bipartite(m,tag,product,physical,caller)
        elseif quad_input===nothing
            # Recombination deletes and relocates rows (two-quad and diamond
            # removal, RelocateVertices): the orientation, a periodic master's
            # constructor and the published coordinates below read the
            # recombined rows' own world positions.
            product,physical=_gmsh_native_surface_recombine(m,tag,product,physical,
                protected,frame,caller)
            world_rows=true
        elseif quad_input.admitted
            product,physical=_gmsh_native_surface_fullquad(m,tag,product,physical,protected,
                frame,quad_input,caller;reverse_initial=initial_cells)
        end
        mesh=product.mesh
    end
    # GFace's per-entity smoothing attribute applies to transfinite meshing.
    # The ordinary native producer uses CTX::mesh.nbSmoothing above.
    # Initial PolyMesh storage is CCW in UV; the native recovered triangles
    # are CW. OCC subsequently orients these cells against its CAD normal in
    # world coordinates, while the built-in mean Plane basis is opposite its
    # declared normal.
    initial_cells && !(quad_input!==nothing && quad_input.admitted) && !pair_reversed &&
        (mesh=_reversed_surface_mesh(mesh,caller,tag))
    constructor_mesh=_gmsh_constructor_mesh(m,tag,mesh,physical)
    _model_clear_orientation_flip!(m,tag)
    mesh=_gmsh_native_surface_canonical_orientation(m,tag,mesh,physical,caller)
    triangle_count=mesh isa Mesh ? ntris(mesh) :
        sum(size(block.nodes,2) for block in mesh.blocks if block.msh==2;init=0)
    if length(source.tags)==3 && triangle_count==1
        # meshGenerator's three-vertex shortcut iterates its MVertex UID set.
        # Surface orientation can exchange the last two slots, while the
        # smallest born UID remains its constructor's first vertex.
        triangles=mesh isa Mesh ? mesh.tris : only(block.nodes for block in mesh.blocks if block.msh==2)
        wound_nodes=Tuple(triangles[:,1])
        triangle_labels=product.node_tags
        first_slot=argmin(ntuple(slot->triangle_labels[wound_nodes[slot]],3))
        for slot in 1:3
            triangles[slot,1]=wound_nodes[mod1(first_slot+slot-1,3)]
        end
    end
    if get(m.meshing.reverse,(2,tag),false)
        mesh=_reversed_surface_mesh(mesh,caller,tag)
        _model_record_orientation_flip!(m,tag)
    end
    nnodes(mesh)==length(product.node_tags) || throw(ArgumentError(
        "$caller: Surface[$tag] postprocessing changed the actual producer node set"))
    for row in axes(mesh.coords,2)
        original=get(source.positions,product.node_tags[row],0)
        mesh.coords[:,row].=original>0 ? source.world[original] :
            world_rows ? physical[:,row] :
            _surface_metric_lift(frame,mesh.coords[1,row],mesh.coords[2,row])
    end
    diagnostic=_model_validate_surface(m,tag,mesh,product.node_owners)
    diagnostic.ok || throw(ErrorException(
        "$caller: invalid native initial Surface[$tag] — "*join(diagnostic.messages,"; ")))
    return _ModelSurfaceProduction(mesh,product.node_tags,product.node_owners,
        product.node_parameters,product.retained_nodes,product.node_high_water,
        product.element_tags,product.element_high_water,product.birth_rows,constructor_mesh,
        product.source_node_updates,product.native_recombine_events,curve_chains)
end

# A pure geometric certificate, independent of the fitted normal's sign.
# Keep candidate selection local so later readonly findfirst closures do not
# capture reassigned anchor/second bindings (Core.Box).
function _gmsh_native_plane_declared_triple(coordinates,projection)
    isempty(coordinates) && return false
    anchor=first(coordinates)
    for second in coordinates
        second==anchor && continue
        for third in coordinates
            orient2((anchor[projection[1]],anchor[projection[2]]),
                    (second[projection[1]],second[projection[2]]),
                    (third[projection[1]],third[projection[2]]))!=0 && return true
        end
        return false
    end
    return false
end

function _gmsh_native_surface_evaluation_frame(m::GeoModel,tag::Int,caller)
    _model_require_plane_surface(m,tag,caller,"Plane parametrization")
    curves=_gmsh_native_surface_curves(m,tag)
    samples=_gmsh_native_plane_samples(m,curves,caller)
    receipt=get(m.meshing.native_geo_kernel.plane_frames,tag,nothing)
    # The options (the model's bounding box: every curve sampled) only feed
    # a refit; a Plane with its constructor's frame needs none of them.
    frame=if receipt===nothing
        options=_model_default_mesh1d_options(m,caller)
        _gmsh_native_plane_fit(m,tag,samples,options.geometry_tolerance,options.ctx_lc)
    else
        _GmshNativePlaneFrame(receipt.origin,receipt.first,receipt.second,receipt.normal)
    end
    point_tags=unique!(_loop_points(m,first(m.surfaces[tag])))
    append!(point_tags,[point for point in _model_points_of(m,[(2,tag)],caller)
        if !(point in point_tags)])
    coordinates=NTuple{3,Float64}[m.points[point] for point in point_tags]
    normal=Mesh2D._gmsh_normalize3(frame.normal)
    dominant=argmax(abs.(frame.normal))
    projection=dominant==3 ? (1,2) : dominant==2 ? (1,3) : (2,3)
    # A curved wire can bound a valid Plane with collinear declared vertices.
    # Keep the already-computed native fit and basis; only its geometric
    # triple certificate needs the same on-curve samples used by the fit.
    if !_gmsh_native_plane_declared_triple(coordinates,projection)
        for (index,coordinate) in enumerate(samples)
            push!(coordinates,coordinate)
            push!(point_tags,_model_curve_ends(m,curves[(index+1)÷2])[1])
        end
        isempty(samples) && for curve in curves,coordinate in _gmsh_native_curve_nodes(m,curve)
            push!(coordinates,coordinate)
            push!(point_tags,_model_curve_ends(m,curve)[1])
        end
    end
    anchor=first(coordinates)
    second_index=findfirst(point->point!=anchor,coordinates)
    second_index===nothing && return nothing
    second=coordinates[second_index]
    third_index=findfirst(coordinates) do candidate
        orient2((anchor[projection[1]],anchor[projection[2]]),
                (second[projection[1]],second[projection[2]]),
                (candidate[projection[1]],candidate[projection[2]]))!=0
    end
    third_index===nothing && return nothing
    result=(point_tags=point_tags,coordinates=coordinates,anchor=anchor,
        second=second,third=coordinates[third_index],projection=projection,
        properties=(normal...,Mesh2D._gmsh_dot3(normal,frame.origin)),
        normal=normal,origin=frame.origin,first_direction=frame.first,
        second_direction=frame.second,native_frame=frame)
    return receipt===nothing ? result : merge(result,(native_bounds=receipt.bounds,))
end

function _gmsh_native_plane_birth_frame(m::GeoModel,tag,tolerance,context_lc)
    curves=_gmsh_native_surface_curves(m,tag)
    samples=_gmsh_native_plane_samples(m,curves,"native GEO Plane constructor")
    return _gmsh_native_plane_fit(m,tag,samples,tolerance,context_lc)
end

# `GEntity::haveParametrization`: a discrete Curve has one after createGeometry, the
# copy of a boundary layer never.
function _gmsh_native_curve_parametrized(m::GeoModel,curve::Int)
    record=get(m.discrete,(1,curve),nothing)
    record===nothing || return _model_discrete_curve_parametrized(record)
    return _curve_type(m,curve)!==:boundary_layer
end

# The places at 1/3 and 2/3 of each Curve. There are none when a Curve among them has
# no parametrization: the plane then goes through the end Points.
function _gmsh_native_plane_samples(m::GeoModel,curves,caller)
    samples=NTuple{3,Float64}[]
    all(curve->_gmsh_native_curve_parametrized(m,curve),curves) || return samples
    for curve in curves
        low,high=_model_curve_param_bounds(m,curve,caller)
        push!(samples,_gmsh_native_curve_sample(m,curve,low+0.333*(high-low),caller))
        push!(samples,_gmsh_native_curve_sample(m,curve,low+0.666*(high-low),caller))
    end
    return samples
end

# The nodes between the ends of a Curve that has no parametrization: those of a discrete
# one and, once it is meshed, those of a copy on a layer.
function _gmsh_native_curve_nodes(m::GeoModel,curve::Int)
    record=get(m.discrete,(1,curve),nothing)
    if record===nothing
        params=_curve_type(m,curve)===:boundary_layer ? get(m.curve_params,curve,nothing) : nothing
        return params===nothing ? NTuple{3,Float64}[] : NTuple{3,Float64}[
            _model_curve_part_point(m,curve,u,"native GEO Plane constructor") for u in params[2:end-1]]
    end
    return NTuple{3,Float64}[ntuple(axis->record.node_coords[axis,row],3)
        for row in axes(record.node_coords,2)]
end

function _gmsh_native_plane_fit(m::GeoModel,tag,samples,tolerance,context_lc)
    frame=_gmsh_native_plane_frame(samples,tolerance,context_lc)
    frame===nothing || return frame
    curves=_gmsh_native_surface_curves(m,tag)
    vertices=sort!(unique!(Int[point for curve in curves
        for point in _model_curve_ends(m,curve) if point!=0]))
    points=copy(samples);append!(points,[m.points[point] for point in vertices])
    # Points on one line do not give a plane. The Curves then add theirs.
    if length(points)<3 || Mesh2D._gmsh_norm3(Mesh2D._gmsh_cross3(
            Mesh2D._gmsh_sub3(points[2],points[1]),Mesh2D._gmsh_sub3(points[3],points[1])))<1e-12
        for curve in curves
            nodes=_gmsh_native_curve_nodes(m,curve)
            if length(nodes)>1
                append!(points,nodes)
            elseif _gmsh_native_curve_parametrized(m,curve)
                append!(points,_gmsh_native_plane_samples(m,(curve,),"native GEO Plane constructor"))
            elseif (point=_model_curve_ends(m,curve)[1])!=0
                push!(points,m.points[point])
            end
        end
    end
    return _gmsh_native_plane_small_svd_frame(points)
end

function _gmsh_native_plane_boundary_bounds(m::GeoModel,tag,frame)
    caller="native GEO Plane parameter bounds"
    lower=(Inf,Inf);upper=(-Inf,-Inf)
    # Discrete Curves and the copies of a layer do not count.
    curves=filter(curve->!haskey(m.discrete,(1,curve)) && _curve_type(m,curve)!==:boundary_layer,
        _gmsh_native_surface_curves(m,tag))
    isempty(curves) && return (0.0,0.0),(1.0,1.0)
    for curve in curves
        low,high=_model_curve_param_bounds(m,curve,caller)
        step=(high-low)/4.0
        for position in 0:4
            point=_gmsh_native_curve_sample(m,curve,low+step*position,caller)
            uv=_gmsh_native_surface_parameters(frame,point)
            lower=(uv[1]<lower[1] ? uv[1] : lower[1],
                   uv[2]<lower[2] ? uv[2] : lower[2])
            upper=(uv[1]>upper[1] ? uv[1] : upper[1],
                   uv[2]>upper[2] ? uv[2] : upper[2])
        end
    end
    all(isfinite,(lower...,upper...)) || throw(ArgumentError(
        "$caller: Surface[$tag] has no finite boundary samples"))
    return lower,upper
end

# Gmsh copyMesh consumes the actual master and its Point/Curve counterpart
# vectors. Coordinates verify a bound identity; they never select a vertex.
# Copying and link publication consume the same actual master row view.
# Tensor producers expose their lattice rows; other producers retain the
# native constructor or storage view already bound to their UID records.
function _model_periodic_surface_source(m,constraint,input,caller)
    master=Int(constraint.master_entity)
    actual=_model_mesh_product(input,2,master;caller,producer_order=true)
    source=get(input.surface_constructor_inputs,(2,Int32(master)),nothing)
    if source===nothing
        source=actual
    else
        actual!==nothing || throw(ArgumentError(
            "$caller: periodic constructor lacks its actual Surface[$master] product"))
        _model_surface_constructor_binding(actual,source,caller)
    end
    return source
end

function _model_periodic_surface_production(m::GeoModel,
        constraint::ModelPeriodicConstraint,input::_ModelMeshAuthority,
        node_high_water,element_high_water,caller::AbstractString)
    slave=Int(constraint.slave_entity);master=Int(constraint.master_entity)
    constraint.dim==2 || throw(ArgumentError(
        "$caller: actual periodic Surface producer requires dimension two"))
    source=_model_periodic_surface_source(m,constraint,input,caller)
    completed_empty=source!==nothing && source.entity_data!==nothing &&
        isempty(source.blocks) && (2,Int32(master)) in input.done &&
        haskey(input.products,(2,Int32(master))) &&
        isempty(input.products[(2,Int32(master))].blocks) &&
        all(owner->owner[1]<2,source.entity_data.node_entities)
    source!==nothing && source.entity_data!==nothing &&
        (_surface_cell_count(source)>0 || completed_empty) || throw(ArgumentError(
        "$caller: periodic Surface[$slave] lacks the actual Surface[$master] product"))
    maximum_tag=maximum(input.mesh.entity_data.external_node_tags;init=UInt64(0))
    limit=node_high_water===nothing ? maximum_tag : UInt64(node_high_water)
    limit>=maximum_tag || throw(ArgumentError(
        "$caller: periodic high water omits actual source nodes"))
    cell_limit=UInt64(element_high_water)
    maximum((tag for block in input.mesh.entity_data.external_element_tags
        for tag in block);init=UInt64(0))<=cell_limit || throw(ArgumentError(
        "$caller: periodic high water omits actual source cells"))
    point_map,curve_pairs,reversed=_model_periodic_surface_edge_map(
        m,slave,master,constraint.affine,constraint.atol,caller)
    counterparts=Dict{UInt64,Tuple{MixedMesh,Int}}()
    function bind!(master_product,master_row,slave_product,slave_row)
        master_tag=master_product.entity_data.external_node_tags[master_row]
        previous=get(counterparts,master_tag,nothing)
        if previous!==nothing
            previous_mesh,previous_row=previous
            previous_mesh.entity_data.external_node_tags[previous_row]==
                slave_product.entity_data.external_node_tags[slave_row] ||
                throw(ArgumentError("$caller: periodic source node $master_tag has conflicting counterparts"))
        end
        counterparts[master_tag]=(slave_product,Int(slave_row))
        return nothing
    end
    # Native principal vertices use the first actual Point-owned vertex.
    # A Point cell and an unrelated coincident vertex are separate objects.
    for master_point in sort!(collect(keys(point_map)))
        slave_point=point_map[master_point]
        master_product=_model_mesh_product(input,0,master_point;caller)
        slave_product=_model_mesh_product(input,0,slave_point;caller)
        master_product!==nothing && slave_product!==nothing || throw(ArgumentError(
            "$caller: periodic Point counterpart lacks actual source products"))
        master_rows=findall(==((0,Int32(master_point))),master_product.entity_data.node_entities)
        slave_rows=findall(==((0,Int32(slave_point))),slave_product.entity_data.node_entities)
        (isempty(master_rows) || isempty(slave_rows)) && throw(ArgumentError(
            "$caller: periodic Point counterpart lacks an owned actual vertex"))
        bind!(master_product,first(master_rows),slave_product,first(slave_rows))
    end
    # Private ranks retain native GEdge::mesh_vertices order independently
    # of public labels and Line-cell orientation. Endpoints are mapped above.
    for (index,(slave_curve,master_curve)) in enumerate(curve_pairs)
        master_product=_model_mesh_product(input,1,master_curve;caller)
        slave_product=_model_mesh_product(input,1,slave_curve;caller)
        master_product!==nothing && slave_product!==nothing || throw(ArgumentError(
            "$caller: periodic Curve counterpart lacks actual source products"))
        master_rows=findall(==((1,Int32(master_curve))),master_product.entity_data.node_entities)
        slave_rows=findall(==((1,Int32(slave_curve))),slave_product.entity_data.node_entities)
        length(master_rows)==length(slave_rows) || throw(ArgumentError(
            "$caller: periodic Curve[$slave_curve] owned vertex count differs from Curve[$master_curve]"))
        reversed[index] && reverse!(master_rows)
        for (master_row,slave_row) in zip(master_rows,slave_rows)
            bind!(master_product,master_row,slave_product,slave_row)
        end
    end
    count=nnodes(source);coords=Matrix{Float64}(undef,3,count)
    tags=Vector{UInt64}(undef,count);owners=Vector{Tuple{Int,Int32}}(undef,count)
    parameters=NodeParameterColumn(undef,count)
    retained=falses(count);data=source.entity_data
    for row in axes(source.coords,2)
        owner=data.node_entities[row]
        if owner==(2,Int32(master))
            # Literal copyMesh accumulation, then target->parFromPoint and
            # target->point. Raw affine XYZ is not the stored slave vertex.
            point=(source.coords[1,row],source.coords[2,row],source.coords[3,row],1.0)
            transformed=ntuple(3) do axis
                value=0.0
                for component in 1:4
                    value+=constraint.affine[4(axis-1)+component]*point[component]
                end
                value
            end
            parameter=model_parametrization(m,2,slave,collect(transformed))
            coordinate=model_value(m,2,slave,parameter)
            length(parameter)==2 && length(coordinate)==3 &&
                all(isfinite,parameter) && all(isfinite,coordinate) || throw(ArgumentError(
                "$caller: periodic Surface[$slave] produced a non-finite parametrized vertex"))
            limit<typemax(UInt64) || throw(ArgumentError(
                "$caller: periodic node allocation exhausts UInt64 public labels"))
            limit+=UInt64(1);tags[row]=limit;coords[:,row].=coordinate
            owners[row]=(2,Int32(slave));parameters[row]=parameter
        else
            counterpart=get(counterparts,data.external_node_tags[row],nothing)
            counterpart!==nothing || throw(ArgumentError(
                "$caller: actual periodic source node $(data.external_node_tags[row]) has no Point/Curve counterpart"))
            product,position=counterpart;target_data=product.entity_data
            tags[row]=target_data.external_node_tags[position]
            coords[:,row].=product.coords[:,position]
            owners[row]=target_data.node_entities[position]
            parameter=target_data.node_parametric[position]
            parameters[row]=parameter
            retained[row]=true
        end
    end
    allunique(tags) || throw(ArgumentError(
        "$caller: periodic emitted rows repeat an actual node identity"))
    blocks=ElementBlock[];cell_tags=UInt64[]
    # Native copyMesh creates triangles, then quadrangles, with source winding.
    for (msh,nodes) in sort!(_surface_dim2_blocks(source);by=first)
        msh in (2,3) || throw(ArgumentError(
            "$caller: actual periodic Surface copy requires linear Triangles or Quadrangles"))
        for column in axes(nodes,2)
            cell_limit<typemax(UInt64) || throw(ArgumentError(
                "$caller: periodic cell allocation exhausts UInt64 public labels"))
            cell_limit+=UInt64(1);push!(cell_tags,cell_limit)
        end
        push!(blocks,ElementBlock(msh,copy(nodes)))
    end
    mesh=length(blocks)==1 && only(blocks).msh==2 ?
        Mesh(coords;tris=only(blocks).nodes) : MixedMesh(coords,blocks)
    # orientMeshGFace leaves a periodic slave's copied winding alone but still
    # applies its Reverse constraint, after Mesh3D: record the flip so a Volume
    # meshed in the same generate() sees the copy as made.
    _model_clear_orientation_flip!(m,slave)
    if get(m.meshing.reverse,(2,slave),false)
        mesh=_reversed_surface_mesh(mesh,caller,slave)
        _model_record_orientation_flip!(m,slave)
    end
    diagnostic=_model_validate_surface(m,slave,mesh,owners)
    diagnostic.ok || throw(ArgumentError(
        "$caller: actual periodic Surface[$slave] mesh is invalid — " *
        join(diagnostic.messages,"; ")))
    return _ModelSurfaceProduction(mesh,tags,owners,parameters,retained,limit,
        cell_tags,cell_limit)
end

include("ModelGmshRuledProducer.jl")
include("ModelGmshPeriodicProducer.jl")
include("ModelGmshMeshAdaptProducer.jl")
