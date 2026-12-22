# ============================================================================
# Model-level 1-D mesh generation — Gmsh `Mesh0D` + `Mesh1D` over `GeoModel`
# curves. `_model_mesh_curves!` fills `m.curve_params` (each curve's stored
# parameter discretization, mirroring `GEdge::mesh_vertices`+`lines`);
# `_model_point_mesh_parts`/`_model_curve_mesh_parts` turn the stored
# parameters into per-entity `(dim, tag, Mesh)` triples for
# `_geo_merge_entity_meshes`. The size field reproduces `BGM_MeshSize` for
# dim 0/1 entities: `min(CTX::lc, l1 points, l2 curvature, l3 background
# field, l4 entity size, l5 parametric sizes, lc-callback)` clamped to
# `[MeshSizeMin, MeshSizeMax]` and scaled by `lcFactor` — with the `F_Lc`
# endpoint rule `min(BGM(vertex), BGM(curve))` delivered through the kernel's
# `endpoint_entities` channel.
# ============================================================================

import ..SizeField: field_value, metric_at
using ..SizeField: AbstractAnisoField, Metric3, isotropic_metric,
                   size_at, _gmsh_metric_intersection, _metric_scale

# Mesh-time option bundle — values mirrored from the `.geo`/API option store
# each time a model mesh runs, mirroring upstream's global `CTX::mesh` reads.
struct _ModelMesh1DOptions
    ctx_lc::Float64            # padded model-bounds diagonal (CTX::lc)
    lc_min::Float64            # MeshSizeMin / CharacteristicLengthMin
    lc_max::Float64            # MeshSizeMax / CharacteristicLengthMax
    lc_factor::Float64         # MeshSizeFactor / CharacteristicLengthFactor
    from_points::Bool          # MeshSizeFromPoints
    from_curvature::Float64    # MeshSizeFromCurvature (elements per 2π; 0 = off)
    integration_precision::Float64
    min_line_nodes::Int
    min_circle_nodes::Int
    min_curve_nodes::Int
    tolerance_edge_length::Float64
    geometry_tolerance::Float64
    mesh_only_empty::Bool
    mesh_only_visible::Bool
    max_retries::Int
    inner_field::Any           # background AbstractSizeField or nothing
    callback::Any              # m.meshing.size_callback or nothing
    warn::Any                  # Msg::Warning sink or nothing
    report_error::Any          # Msg::Error sink or nothing
    random_state::Base.RefValue{UInt32}
    random_factor3d::Float64
    optimize::Int
    optimize_threshold::Float64
    optimize_netgen::Int
    aniso_max::Float64            # Mesh.AnisoMax (1e33 = upstream unbounded)
end

# Older internal callers retain the native generation defaults. A single
# operation owns this state and shares it among its volume producers.
_ModelMesh1DOptions(args::Vararg{Any,19}) =
    _ModelMesh1DOptions(args...,Ref(UInt32(1)),1e-12)
_ModelMesh1DOptions(args::Vararg{Any,21}) =
    _ModelMesh1DOptions(args...,1,0.3,0)
_ModelMesh1DOptions(args::Vararg{Any,24}) =
    _ModelMesh1DOptions(args...,1e33)

# A copy of the bundle with only the background-field slot replaced — the
# metric surface producer binds its resolved certificate field so lazily
# graded lower curves see the metric they must satisfy.
function _mesh1d_options_with_inner_field(o::_ModelMesh1DOptions,field)
    return _ModelMesh1DOptions(o.ctx_lc,o.lc_min,o.lc_max,o.lc_factor,
        o.from_points,o.from_curvature,o.integration_precision,
        o.min_line_nodes,o.min_circle_nodes,o.min_curve_nodes,
        o.tolerance_edge_length,o.geometry_tolerance,o.mesh_only_empty,
        o.mesh_only_visible,o.max_retries,field,o.callback,o.warn,
        o.report_error,o.random_state,o.random_factor3d,o.optimize,
        o.optimize_threshold,o.optimize_netgen,o.aniso_max)
end

# meshGEdge's `F_Lc_aniso` dispatch: upstream reads the global
# `CTX::mesh.algo2d == ALGO_2D_BAMG`. Tessella's metric producer additionally
# requires every retained boundary edge of an algorithm-7 Surface to satisfy
# a strict metric certificate, so a Curve also grades anisotropically when an
# incident Surface resolves to algorithm 7 — the producer's requirement is
# transported into the grading instead of relaxing the certificate.
# Embedded Curves consume their host Surface's metric too. Keep this separate
# from `_model_curve_faces`: boundary-only rules such as recombination parity
# and minimum boundary counts must not gain synthetic topological adjacencies.
function _model_curve_metric_faces(m::GeoModel,curve::Integer)
    faces=_model_curve_faces(m,Int(curve))
    isempty(m.embeds) && return faces
    embedded_faces=Int[]
    for ((dim,tag),items) in m.embeds
        dim==2 && (1,Int(curve)) in items && push!(embedded_faces,tag)
    end
    isempty(embedded_faces) && return faces
    # `_model_curve_faces` hands out the index's own list.
    faces=copy(faces)
    for face in sort!(unique!(embedded_faces))
        face in faces || push!(faces,face)
    end
    return faces
end

function _model_curve_aniso_grading(m::GeoModel,curve::Integer)
    m.meshing.algorithm_2d==7 && return true
    return any(face->_model_curve_metric_algorithm(m,face) in (1,7),
               _model_curve_metric_faces(m,curve))
end

# A Surface meshed by the native MeshAdapt port (a built-in plane) takes
# Gmsh's own 1-D mesh: meshGEdge picks `F_Lc_aniso` only for a global
# `Mesh.Algorithm = 7`, never for a per-Surface MeshAdapt (t5.geo's
# `MeshAlgorithm Surface {31, 35} = 1` left Line 5 on the directional
# primitive, its first node at 0.1 instead of Gmsh's 0.10000000000041645),
# and no boundary certificate regrades it. It reports algorithm 0.
function _model_curve_metric_algorithm(m,face)
    algorithm=_surface_mesh_algorithm(m,face)
    algorithm=algorithm==2 ? (_surface_type(m,face)===:plane ? 5 : 1) : algorithm
    algorithm==1 && _gmsh_native_meshadapt_admitted(m,Int(face)) && return 0
    return algorithm
end

function _model_curve_certificate_fields(m,curve,options,caller)
    fields=Tuple{Int,Any}[]
    inner=options.inner_field
    inner isa _MetricScaledAniso && return fields
    for face in _model_curve_metric_faces(m,curve)
        algorithm=_model_curve_metric_algorithm(m,face)
        if algorithm==1
            field=_MetricIsotropicSize(_ModelAlgorithmBackgroundSize(m,2,
                Int(face),options,nothing,caller))
            push!(fields,(Int(face),field))
        elseif algorithm==7
            # A scalar background reaches the producer as its isotropic
            # metric, which certifies these cells just as a tensor does.
            push!(fields,(Int(face),
                _metric_surface_algorithm_field(m,face,options,nothing,caller)))
        end
    end
    return fields
end

_model_native_random_seed(seed::Integer) = UInt32(mod(seed,Int64(1)<<32))

# Preserve the installed callback and caller-owned captures during a meshing
# transaction. Other model data are detached normally; ordinary deepcopy
# remains available for independent user snapshots.

function _model_mesh_warn(options::_ModelMesh1DOptions, message::AbstractString)
    options.warn===nothing || options.warn(message)
    return nothing
end

function _model_mesh_error(options::_ModelMesh1DOptions,
                           message::AbstractString)
    options.report_error===nothing || options.report_error(message)
    return nothing
end

# ── CTX::lc at mesh time ─────────────────────────────────────────────────────
# `SetBoundingBox` = `GModel::bounds()` then `FinishUpBoundingBox`. The vertex
# cloud covers model points, generated curve nodes (stored `curve_params` —
# upstream bounds() includes generated mesh vertices), discrete record nodes
# the stored primitive extents and the own bounds of OpenCASCADE edges and
# faces; empty models use upstream's [-1,1]^3 placeholder box.
# Whether `_model_curve_part_point` evaluates the Curve's own geometry: not the
# copy of a relation's master or of an extrusion's source, nor a record.
function _model_curve_places_itself(m::GeoModel,curve::Int)
    haskey(m.meshing.extrude_sources,(1,curve)) && return false
    haskey(m.discrete,(1,curve)) && return false
    _curve_type(m,curve)===:boundary_layer && return false
    constraint=get(m.periodic,(1,curve),nothing)
    return constraint===nothing || constraint.affine===nothing
end

function _model_grow_curve_samples!(grow!::G,evaluate::F,params) where {G,F}
    for u in params
        grow!(evaluate(Float64(u)))
    end
    return nothing
end

function _model_mesh_bbox(m::GeoModel, caller::AbstractString)
    lo=fill(Inf,3); hi=fill(-Inf,3)
    function grow!(p)
        for axis in 1:3
            v=p[axis]
            isfinite(v) || throw(ArgumentError(
                "$caller: model bounds hit a non-finite coordinate"))
            v<lo[axis] && (lo[axis]=v)
            v>hi[axis] && (hi[axis]=v)
        end
        return nothing
    end
    for point in values(m.points)
        grow!(point)
    end
    for (curve,params) in m.curve_params
        haskey(m.curves,curve) || continue
        if _curve_type(m,curve)===:line && _occ_geometry(m,curve)===nothing
            begin_tag,end_tag=m.curves[curve]
            if haskey(m.points,begin_tag) && haskey(m.points,end_tag) &&
                    m.points[begin_tag]==m.points[end_tag]
                # A native collapsed Line retains its self-loop cell. Its
                # samples have no extent beyond the Point cloud above.
                continue
            end
        end
        # The emitting evaluator — `copyMesh` positions each extruded node's
        # vertex through the source record, so a boundary-layer chapeau's
        # extent is its displaced top row, not the copied curve record
        # (upstream's `GEdge::bounds` unions mesh vertices for
        # `BoundaryLayerCurve` the same way). Curves placed by their own
        # geometry read it once for all of their nodes.
        # A bounds scan must not infer every CAD evaluator when a model has no
        # sampled Curves: each one runs through its runtime dispatch only when
        # this loop consumes one.
        if _model_curve_places_itself(m,curve)
            if _curve_type(m,curve)===:line && _occ_geometry(m,curve)===nothing
                p,q=m.points[m.curves[curve][1]],m.points[m.curves[curve][2]]
                for u in params
                    grow!(_model_line_mesh_node(p,q,Float64(u),caller,curve))
                end
            else
                Base.inferencebarrier(_model_grow_curve_samples!)(grow!,
                    _model_curve_point_evaluator(m,curve,caller),params)
            end
            continue
        end
        for u in params
            grow!(Base.inferencebarrier(_model_curve_part_point)(m,curve,u,caller))
        end
    end
    for (_,record) in _discrete_mesh_records_model(m)
        for i in axes(record.node_coords,2)
            grow!((record.node_coords[1,i],record.node_coords[2,i],
                   record.node_coords[3,i]))
        end
    end
    # A .geo OpenCASCADE primitive has its face records before its first lazy
    # kernel binding, so the kernel edge pass below can miss the shape
    # tolerance; `padded!` adds it for a volume with such a record.
    function padded!(tag,lower,upper)
        gap=0.0
        for shell in get(m.volumes,tag,()),face in get(m.surface_loops,abs(shell),())
            geometry=get(m.surface_geometry,abs(face),nothing)
            if geometry!==nothing && (get(geometry,:primitive,nothing)===:box ||
                    get(geometry,:occ,nothing) in (:cylinder,:sphere,:cone))
                gap=1e-7
                break
            end
        end
        grow!(lower.-gap)
        grow!(upper.+gap)
    end
    # A Box stores its lower corner followed by spans.
    for (tag,(x,y,z,dx,dy,dz)) in m.box_extents
        padded!(tag,(x,y,z),(x+dx,y+dy,z+dz))
    end
    # Finite-primitive extents — the same vertex-cloud role OCC geometric
    # bounds play upstream (a free cylinder/sphere/cone must not shrink lc).
    # `center` is the centre of the base disc, the axis runs `height` from it.
    function round!(tag,center,axis,rings)
        n=hypot(axis[1],axis[2],axis[3])
        n>0 || return nothing
        u=(axis[1]/n,axis[2]/n,axis[3]/n)
        for (along,r) in rings
            c=center.+along.*u
            reach=ntuple(i->r*sqrt(max(0.0,1-u[i]^2)),3)
            padded!(tag,c.-reach,c.+reach)
        end
        return nothing
    end
    for (tag,g) in m.cylinders
        round!(tag,g.center,g.axis,((0.0,g.radius),(g.height,g.radius)))
    end
    for (tag,g) in m.spheres
        padded!(tag,g.center.-g.radius,g.center.+g.radius)
    end
    for (tag,g) in m.cones
        round!(tag,g.center,g.axis,((0.0,g.r1),(g.height,g.r2)))
    end
    for (tag,geometry) in m.surface_geometry
        hasproperty(geometry,:natural_bounds) || continue
        bounds=Base.inferencebarrier(_model_occ_get_bounding_box)(m,2,tag)
        grow!((bounds[1],bounds[2],bounds[3]))
        grow!((bounds[4],bounds[5],bounds[6]))
    end
    for cone in values(m.cones)
        c=cone.center; ax=cone.axis; n=hypot(ax[1],ax[2],ax[3])
        n>0 || continue
        u=(ax[1]/n,ax[2]/n,ax[3]/n)
        for (along,r) in ((0.0,cone.r1),(cone.height,cone.r2)), s in (-1,1)
            grow!(ntuple(i->c[i]+along*u[i]+s*r*sqrt(max(0.0,1-u[i]^2)),3))
        end
    end
    # An OpenCASCADE entity bounds itself: `GModel::bounds` unions
    # `GEntity::bounds()` for those, so a curved edge or face counts where no
    # vertex reaches its extent (a torus has one vertex, a cut cylinder none on
    # most of its rim). `BRepBndLib` enlarges each box by the shape tolerance.
    sections=false
    for ((dimension,tag),id) in m.occ_kernel.bindings
        box=dimension==1 ? _model_occ_curve_mesh_bounds(m,tag,caller) :
            dimension==2 ? _model_occ_surface_mesh_bounds(m,id,tag,caller) : nothing
        box===nothing && continue
        if dimension==1 && !sections
            sections=hasproperty(m.occ_kernel.shapes[id].geometry.geometry,:section_gap)
        end
        grow!((box[1],box[2],box[3]))
        grow!((box[4],box[5],box[6]))
    end
    if sections
        # BRepBndLib enlarges a whole face or solid by the greatest edge
        # tolerance in it, including internal cuts. A separate solid keeps
        # its own gap even when both are in the same model.
        kernel=m.occ_kernel
        gaps=Dict{UInt64,Float64}()
        for ((dimension,_),id) in kernel.bindings
            dimension>0 || continue
            gap=_model_occ_section_gap(kernel,id,gaps)
            gap>1e-7 || continue
            box=Base.inferencebarrier(_model_occ_shape_bbox)(kernel,id)
            grow!((box[1]-gap,box[2]-gap,box[3]-gap))
            grow!((box[4]+gap,box[5]+gap,box[6]+gap))
        end
    end
    isfinite(lo[1]) || return (-1.0,1.0,-1.0,1.0,-1.0,1.0)
    return (lo[1],hi[1],lo[2],hi[2],lo[3],hi[3])
end

function _model_occ_section_gap(kernel,id,gaps)::Float64
    haskey(gaps,id) && return gaps[id]
    shape=kernel.shapes[id]
    if shape.dimension==1
        gap=get(shape.geometry.geometry,:section_gap,0.0)
    else
        gap=0.0
        for child in shape.children
            gap=max(gap,_model_occ_section_gap(kernel,child,gaps))
        end
        for child in get(shape.geometry,:internal,())
            gap=max(gap,_model_occ_section_gap(kernel,child,gaps))
        end
    end
    return gaps[id]=gap
end

@inline _model_occ_bounds_gap(box)=(box[1]-1e-7,box[2]-1e-7,box[3]-1e-7,
                                    box[4]+1e-7,box[5]+1e-7,box[6]+1e-7)

# The box `BRepBndLib` gives an OpenCASCADE edge, tolerance gap included;
# `nothing` for a Curve the model no longer has. A Line is the box of its end
# Points. The control hulls the model reports for spline, iso and hyperbola
# curves carry the gap already; the exact boxes of the analytic curves and
# the sampled box of a section curve do not.
function _model_occ_curve_mesh_bounds(m::GeoModel,tag::Int,caller::AbstractString)
    ends=get(m.curves,tag,nothing)
    ends===nothing && return nothing
    occ=_occ_geometry(m,tag)
    if occ===nothing || occ.occ===:line
        a=get(m.points,ends[1],nothing); b=get(m.points,ends[2],nothing)
        (a===nothing || b===nothing) && return nothing
        return _model_occ_bounds_gap((min(a[1],b[1]),min(a[2],b[2]),min(a[3],b[3]),
                                      max(a[1],b[1]),max(a[2],b[2]),max(a[3],b[3])))
    end
    box=(Base.inferencebarrier(_model_curve_bounding_box)(m,tag,caller))::NTuple{6,Float64}
    kind=occ.occ
    exact=kind===:circle || kind===:ellipse || kind===:degenerate ||
          (kind===:copied_curve && occ.curve isa _ModelOCCSectionCurve)
    return exact ? _model_occ_bounds_gap(box) : box
end

# The same for a face. Plane, cylinder and cone faces are bounded through their
# edges (`CanUseEdges`), which the Curve pass already covers; a sphere is the
# exact box, a tensor patch its control hull (reported with the gap), and a
# torus the polygonal box of `BndLib::Add(gp_Torus)`.
function _model_occ_surface_mesh_bounds(m::GeoModel,id,tag::Int,caller::AbstractString)
    haskey(m.surfaces,tag) || return nothing
    geometry=get(m.surface_geometry,tag,nothing)
    geometry===nothing && return nothing
    return (Base.inferencebarrier(_model_occ_surface_mesh_bounds_selected)(
        m,id,tag,geometry,caller))::Union{Nothing,NTuple{6,Float64}}
end

function _model_occ_surface_mesh_bounds_selected(m::GeoModel,id,tag::Int,geometry,
                                                 caller::AbstractString)
    hasproperty(geometry,:occ) || return nothing
    if _model_nurbs_surface(geometry)
        return _model_entity_bounding_box(m,2,tag,caller)
    elseif geometry.occ===:torus && geometry.r1>=geometry.r2
        kernel=m.occ_kernel
        record=kernel.shapes[id].geometry.geometry
        window=hasproperty(record,:occ) && record.occ===:torus && haskey(record,:pcurves) ?
            _occ_torus_sector_window(kernel,id,record) : nothing
        return _model_occ_bounds_gap(_occ_torus_polygon_bounds(
            window===nothing ? geometry : _occ_torus_window_record(record,window)))
    elseif geometry.occ===:sphere || geometry.occ===:torus ||
            hasproperty(geometry,:natural_bounds)
        return _model_occ_bounds_gap(_model_entity_bounding_box(m,2,tag,caller))
    end
    return nothing
end

# `BndLib::Add(gp_Torus)` over the whole tube: eight parallels (the tube
# circle sampled every 45 degrees, the diagonal ones at 0.71 of the minor
# radius), each bounded as an arc by `_occ_arc_polygon_bounds`.
function _occ_torus_polygon_bounds(g)
    Y=_occ_frame_y(g)
    diagonal=0.71*g.r2
    bounds=_MODEL_EMPTY_BOUNDS
    for (radius,offset) in ((g.r1+g.r2,0.0),(g.r1+diagonal,diagonal),(g.r1,g.r2),
                            (g.r1-diagonal,diagonal),(g.r1-g.r2,0.0),
                            (g.r1-diagonal,-diagonal),(g.r1,-g.r2),
                            (g.r1+diagonal,-diagonal))
        origin=ntuple(i->g.center[i]+offset*g.axis[i],3)
        bounds=_occ_arc_polygon_bounds(bounds,origin,g.X,Y,radius,0.0,Float64(g.angle))
    end
    return bounds
end

# OpenCASCADE's `Compute` (BndLib.cxx) for a circle arc: both ends, the same
# ends on the circumscribed octagon (radius over cos(pi/8); over the half-angle
# cosine for an arc shorter than pi/8), and every octagon corner in between.
function _occ_arc_polygon_bounds(bounds,origin,X,Y,radius::Float64,p1::Float64,p2::Float64)
    first,last=minmax(p1,p2)
    delta=abs(last-first)
    if delta>2π
        first=0.0;last=2π
    else
        while first<0.0;first+=2π;end
        while first>2π;first-=2π;end
        last=first+delta
    end
    point(r,c,s)=ntuple(i->origin[i]+r*c*X[i]+r*s*Y[i],3)
    s1,c1=sincos(first);s2,c2=sincos(last)
    outer=delta>π/8 ? radius/0.92387953251128674 : radius/cos(delta/2)
    for p in (point(radius,c1,s1),point(radius,c2,s2),point(outer,c1,s1),point(outer,c2,s2))
        bounds=_model_bounds_include(bounds,p)
    end
    quarter=0.70710678118654746
    corners=((1.0,0.0),(quarter,quarter),(0.0,1.0),(-quarter,quarter),
             (-1.0,0.0),(-quarter,-quarter),(0.0,-1.0),(quarter,-quarter))
    for k in trunc(Int,first/(π/4))+1:min(trunc(Int,last/(π/4)),15)
        c,s=corners[mod(k,8)+1]
        bounds=_model_bounds_include(bounds,point(outer,c,s))
    end
    return bounds
end

# The box samples every curve, and each plane frame needs it: one meshing pass
# computes it once. The entity counts guard against a model that grows.
function _model_mesh_lc_scope(f)
    haskey(task_local_storage(),:_model_mesh_lc_cache) && return f()
    return task_local_storage(f,:_model_mesh_lc_cache,Dict{Any,Float64}())
end
function _model_mesh_lc(m::GeoModel, geometry_tolerance::Float64,
                      caller::AbstractString)
    cache=get(task_local_storage(),:_model_mesh_lc_cache,nothing)
    cache===nothing && return _model_mesh_lc_built(m,geometry_tolerance,caller)
    key=(objectid(m),geometry_tolerance,length(m.points),length(m.curve_params),length(m.surfaces))
    return get!(()->_model_mesh_lc_built(m,geometry_tolerance,caller),
                cache::Dict{Any,Float64},key)
end
function _model_mesh_lc_built(m::GeoModel, geometry_tolerance::Float64,
                      caller::AbstractString)
    bbox=_model_mesh_bbox(m,caller)
    # `FinishUpBoundingBox` padding + diagonal — shared with the field builder.
    return _gmsh_bbox_characteristic_length(bbox,geometry_tolerance)
end

# `_ModelMesh1DOptions` for the model-API path (`mesh_model_surface` and
# friends): upstream `CTX` defaults where the `.geo` context would supply
# option values — `MeshSizeMin` 0, `MeshSizeMax` 1e22, `MeshSizeFromPoints` 1,
# `MeshSizeFromCurvature` 0, `LcIntegrationPrecision` 1e-9, `MinLineNodes` 2,
# `MinCircleNodes` 7, `MinCurveNodes` 3, `ToleranceEdgeLength` 0,
# `Geometry.Tolerance` 1e-8, `MaxRetries` 10. There is no model-level field
# store (`inner_field`) and no Msg channel — warning/error sinks stay
# `nothing`, so upstream's print-and-continue paths continue silently.
function _model_default_mesh1d_options(m::GeoModel,caller::AbstractString)
    geometry_tolerance=1e-8
    return _ModelMesh1DOptions(
        _model_mesh_lc(m,geometry_tolerance,caller),
        0.0,1e22,m.meshing.lc_factor,
        true,0.0,1e-9,
        2,7,3,0.0,geometry_tolerance,
        false,false,10,
        nothing,m.meshing.size_callback,
        nothing,nothing,
        Ref(UInt32(1)),1e-12,1,0.3,0,m.meshing.aniso_max)
end

# Curves a `_model_mesh_curve!` `:pending` result may be waiting on — the
# periodic master and the dim-1 extrusion source (a point-generatrix source
# has no curve dependency).
function _model_curve_mesh_dependencies(m::GeoModel,curve::Integer)
    deps=Int[]
    constraint=get(m.periodic,(1,Int(curve)),nothing)
    constraint!==nothing && push!(deps,Int(abs(constraint.master_entity)))
    src=get(m.meshing.extrude_sources,(1,Int(curve)),nothing)
    src!==nothing && src[1]==1 && push!(deps,abs(src[2]))
    return deps
end

# Lazily run `meshGEdge` for boundary curves a `mesh_model_surface` call
# still lacks stored discretizations for — upstream `generate(2)` runs the
# whole `Mesh1D` pass first, so `meshGFace` always finds
# `GEdge::mesh_vertices` populated. Periodic masters and extrusion sources
# join the pending set (upstream's global pass reaches them too); curves
# that stay PENDING past `Mesh.MaxRetries` keep no stored parameters, like
# upstream's silently-starved status.
function _model_surface_mesh_curves!(m::GeoModel,curves,caller::AbstractString;
        _mesh1d_options::Union{Nothing,_ModelMesh1DOptions}=nothing,
        _native_producer::Bool=false)
    pending=Set{Int}()
    for curve in curves
        haskey(m.curve_params,Int(curve)) || push!(pending,Int(curve))
    end
    isempty(pending) && return nothing
    options=_mesh1d_options===nothing ? _model_default_mesh1d_options(m,caller) :
                                       _mesh1d_options
    for _ in 1:options.max_retries
        isempty(pending) && break
        progressed=false
        for curve in sort!(collect(pending))
            result=_model_mesh_curve!(m,curve,options,caller;_native_producer)
            if result===:pending
                for dep in _model_curve_mesh_dependencies(m,curve)
                    haskey(m.curve_params,dep) && continue
                    dep in pending && continue
                    push!(pending,dep); progressed=true
                end
                continue
            end
            result===:keep || (m.curve_params[curve]=_model_curve_grade_parameters(result))
            delete!(pending,curve); progressed=true
        end
        progressed || break
    end
    return nothing
end

# ── BGM_MeshSize for dim 0/1 entities ────────────────────────────────────────
# `prescribedMeshSizeAtVertex`: stored 0 means unsized → MAX_LC upstream
# (`addVertex` maps `!lc` to MAX_LC); negative values propagate like upstream,
# and so does an explicit zero (`MeshSize {..} = 0`), stored as -0.0: the size
# evaluation then reports the wrong size and takes the model size.
function _model_vertex_lc(m::GeoModel,point::Int)
    lc=get(m.point_size,point,0.0)
    return lc===0.0 ? GMSH_MAX_SIZE : Float64(lc)
end

# `LC_MVertex_PNTS` for a vertex: its prescribed size, or `CTX::lc/10` when
# unsized.
function _model_vertex_l1(m::GeoModel,point::Int,ctx_lc::Float64;
                          _native_producer::Bool=false)
    lc=_model_vertex_lc(m,point)
    return lc>=GMSH_MAX_SIZE ? (_native_producer ? ctx_lc*0.1 : ctx_lc/10) : lc
end

# `LC_MVertex_PNTS` for an edge: `CTX::lc/10` when both endpoints are unsized,
# else the linear interpolation `(1-a)lc1 + a*lc2` over the parameter range.
function _model_curve_l1(m::GeoModel,curve::Integer,u::Float64,t0::Float64,
                         t1::Float64,ctx_lc::Float64;_native_producer::Bool=false)
    a,b=m.curves[curve]
    lc1=_model_vertex_lc(m,a); lc2=_model_vertex_lc(m,b)
    (lc1>=GMSH_MAX_SIZE && lc2>=GMSH_MAX_SIZE) &&
        return _native_producer ? ctx_lc*0.1 : ctx_lc/10
    alpha=t1==t0 ? 0.0 : (u-t0)/(t1-t0)
    return (1-alpha)*lc1 + alpha*lc2
end

# Upstream `max_surf_curvature(ge,u)`: the largest `GFace::curvatureMax` of
# the faces bounded by the edge, each read at the edge's own trace on the
# face (`reparamOnFace`). Parametric OCC faces carry that trace as the edge
# pcurve, a built-in patch has the edge as one of its sides, and plane faces
# contribute zero. Without this term a straight seam or trim line of a
# cylinder, or a torus seam circle, ignores `Mesh.MeshSizeFromCurvature`
# although the face it bounds does not.
function _model_curve_max_surface_curvature(m::GeoModel,curve::Integer,u::Float64)
    value=0.0
    for face in _model_curve_faces(m,Int(curve))
        geometry=get(m.surface_geometry,face,nothing)
        if _surface_type(m,face) in (:ruled,:tric) &&
                !(geometry!==nothing && hasproperty(geometry,:occ))
            curvature=_model_ruled_side_curvature(m,face,Int(curve),u)
            curvature>value && (value=curvature)
            continue
        end
        (geometry===nothing || !hasproperty(geometry,:occ) ||
         geometry.occ===:plane || !hasproperty(geometry,:pcurves)) && continue
        entry=get(geometry.pcurves,Int(curve),nothing)
        entry===nothing && continue
        curvature=try
            su,sv=_occ_pcurve_d0(entry.fwd,u)
            defined,cmax,cmin,_,_=_occ_surface_curvatures(geometry,
                Float64(su),Float64(sv))
            # `OCCFace::curvatureMax`: 1e-12 where the curvature is undefined.
            defined ? max(abs(cmax),abs(cmin)) : 1e-12
        catch err
            err isa InterruptException && rethrow()
            0.0
        end
        (isfinite(curvature) && curvature>value) && (value=curvature)
    end
    return value
end

# The largest principal curvature of built-in patch `face` where its side
# `curve` has parameter `u`.
function _model_ruled_side_curvature(m::GeoModel,face::Int,curve::Int,u::Float64)
    caller="_model_curve_max_surface_curvature"
    silent=Returns(nothing)
    su,sv=_ruled_curve_parameters(m,face,curve,u,_model_lc(m),false,silent,silent,
                                  caller,false)
    _,curvature,_,_,_=_ruled_principal_curvatures(
        _ruled_surface_evaluator(m,face,caller),Float64(su),Float64(sv),
        _ruled_triangle_domain(m,face,caller))
    return curvature
end

# `LC_MVertex_CURV` for an edge: `2π/(κ·ne)` with `κ` the larger of the
# curve's own curvature and `max_surf_curvature` of its adjacent faces.
function _model_curve_l2(m::GeoModel,curve::Integer,u::Float64,ne::Float64;
                         _native_producer::Bool=false,_native_geometry=nothing)
    ne>0 || return GMSH_MAX_SIZE
    ne<1 && (ne=1.0)
    curvature=if _native_producer
        adapter=_native_geometry===nothing ?
            _model_high_order_curve_geometry(m,Int(curve),"_model_curve_l2") : _native_geometry
        adapter===nothing ? only(model_curvature(m,1,curve,[u])) :
            _model_native_curve_curvature(m,adapter,u,"_model_curve_l2")
    else
        only(model_curvature(m,1,curve,[u]))
    end
    curvature=max(curvature,_model_curve_max_surface_curvature(m,curve,u))
    return curvature>0 ? 2π/curvature/ne : GMSH_MAX_SIZE
end

# `LC_MVertex_CURV` for a vertex: max incident-edge curvature at the
# endpoint touching the vertex (`max_edge_curvature`), each edge joined by
# the `max_surf_curvature` of its faces at that endpoint.
function _model_vertex_l2(m::GeoModel,point::Int,ne::Float64;
                          _native_producer::Bool=false)
    ne>0 || return GMSH_MAX_SIZE
    ne<1 && (ne=1.0)
    curvature=0.0
    for curve in _model_point_curves(m,point)
        a,b=m.curves[curve]
        # Lines have no curvature — and a coincident-endpoint `Line` cannot
        # be evaluated at all.
        _curve_type(m,Int(curve))===:line &&
            !haskey(m.curve_geometry,curve) && continue
        lo,hi=_model_curve_param_bounds(m,curve,
                                        "_model_vertex_l2")
        # `max_edge_curvature` — a closed curve touches the vertex at both
        # ends, so both parameter extrema contribute.
        if _native_producer
            # Native max_edge_curvature selects the begin parameter when a
            # closed edge touches the same vertex at both ends.
            parameter=a==point ? lo : hi
            adapter=_model_high_order_curve_geometry(m,curve,"_model_vertex_l2")
            c=adapter===nothing ? only(model_curvature(m,1,curve,[parameter])) :
                _model_native_curve_curvature(m,adapter,parameter,"_model_vertex_l2")
            c>curvature && (curvature=c)
            c=_model_curve_max_surface_curvature(m,curve,parameter)
            c>curvature && (curvature=c)
        else
            a==point &&
                (c=max(only(model_curvature(m,1,curve,[lo])),
                       _model_curve_max_surface_curvature(m,curve,lo));
                 c>curvature && (curvature=c))
            b==point &&
                (c=max(only(model_curvature(m,1,curve,[hi])),
                       _model_curve_max_surface_curvature(m,curve,hi));
                 c>curvature && (curvature=c))
        end
    end
    return curvature>0 ? 2π/curvature/ne : GMSH_MAX_SIZE
end

# Native parameter bounds that tolerate degenerate curves: a `Line` is always
# [0,1]-parametrized, and `model_parametrization_bounds` throws on coincident
# endpoints (which are legal, meshable zero-length curves).
function _model_curve_param_bounds(m::GeoModel,curve::Integer,
                                   caller::AbstractString)
    occ=get(m.curve_geometry,curve,nothing)
    (occ!==nothing && hasproperty(occ,:t0)) &&
        return Float64(occ.t0),Float64(occ.t1)
    _curve_type(m,Int(curve))===:line && return 0.0,1.0
    lo,hi=model_parametrization_bounds(m,1,curve)
    return Float64(lo[1]),Float64(hi[1])
end

# `prescribedMeshSizeAtParam`: linear interpolation over the sorted stored
# (u, lc) pairs; clamps to the first entry below the range and linearly
# extrapolates past the last like upstream. The API stores normalized [0,1]
# positions, so the native `u` is mapped into the same frame first.
function _model_curve_l5(m::GeoModel,curve::Integer,u::Float64,
                        caller::AbstractString)
    entries=get(m.meshing.size_at_params,(1,curve),nothing)
    (entries===nothing || isempty(entries)) && return GMSH_MAX_SIZE
    pairs=sort!(Tuple{Float64,Float64}[(u,lc) for (plist,lc) in entries
                                       for u in plist]; by=first)
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    v=(u-t0)/(t1-t0)
    us=Float64[p[1] for p in pairs]
    n=length(us)
    it=searchsortedfirst(us,v)          # first index with us[it] >= v (n+1 past end)
    i1=min(it-1,n-1)                    # 0-based lower_bound position, capped
    i0=max(1,i1)-1
    u0,l0=pairs[i0+1]; u1,l1=pairs[i1+1]
    (i1==i0 || u0==u1) && return l0
    alpha=(v-u0)/(u1-u0)
    return l0*(1-alpha)+l1*alpha
end

# `BGM_MeshSize` for a dim-0 entity (the `F_Lc` endpoint term): l1 vertex
# size, l2 incident-edge curvature, l3 background field, callback, then the
# CTX::lc cap, lcMin/lcMax clamp and lcFactor scaling.
function _model_vertex_bgm(m::GeoModel,point::Int,xyz,
                           options::_ModelMesh1DOptions,caller::AbstractString;
                           _native_producer::Bool=false)
    l1::Float64=options.from_points ? _model_vertex_l1(m,point,options.ctx_lc;_native_producer) :
        GMSH_MAX_SIZE
    l2::Float64=_model_vertex_l2(m,point,options.from_curvature;_native_producer=_native_producer)
    l3::Float64=options.inner_field===nothing ? GMSH_MAX_SIZE :
        field_value(options.inner_field,xyz[1],xyz[2],xyz[3],(0,point))
    lc::Float64=min(l1,l2,l3,GMSH_MAX_SIZE)
    if options.callback!==nothing
        lc=_apply_size_callback(options.callback,0,point,xyz[1],xyz[2],
                                xyz[3],lc,caller)
    end
    lc=lc<options.ctx_lc ? lc : options.ctx_lc
    lc=max(lc,options.lc_min)
    lc=min(lc,options.lc_max)
    if lc<=0
        _model_mesh_error(options,
            "Wrong mesh element size lc = $lc on point $point")
        lc=options.ctx_lc
    end
    return lc*options.lc_factor
end

# `BGM_MeshSize` for a dim-1 entity at parameter `u` (the `F_Lc`/`F_LcB`
# curve term). `l4` (entity mesh size) is MAX_LC — `.geo` cannot set a
# per-curve size — and the per-entity `meshSizeFactor` is likewise unset.
function _model_curve_bgm(m::GeoModel,curve::Integer,u::Float64,xyz,t0::Float64,
                          t1::Float64,options::_ModelMesh1DOptions,
                          caller::AbstractString;_native_producer::Bool=false,
                          _native_geometry=nothing)
    return _model_curve_bgm(_model_curve_size_context(m,curve),m,curve,u,xyz,
        t0,t1,options,caller;_native_producer,_native_geometry)
end

# What `BGM_MeshSize` reads from the model's stores for one Curve and never
# from the sample: the prescribed sizes of its two vertices and whether it
# carries sizes at parametric points. The integration evaluates the size at
# 129 or more samples per Curve; resolving these once per Curve instead of
# once per sample leaves only arithmetic in the integrand. The arithmetic is
# that of `_model_curve_l1` and `_model_curve_l5`, in the same order.
#
# The background field is stored untyped, so its evaluation is a dynamic
# call. Called as `field_value(field,x,y,z,(1,curve))`, that call boxes the
# three coordinates, the entity tuple and the returned size: five heap
# objects per sample, 3.2 million for the 637k samples of a stripline's
# Curves. The query record carries the arguments and the result instead; the
# dynamic call then takes two existing heap references and returns nothing.
mutable struct _ModelFieldQuery
    x::Float64
    y::Float64
    z::Float64
    dim::Int
    tag::Int
    value::Float64
end
_ModelFieldQuery()=_ModelFieldQuery(0.0,0.0,0.0,0,0,0.0)

function _model_field_query!(query::_ModelFieldQuery,field)
    query.value=field_value(field,query.x,query.y,query.z,(query.dim,query.tag))
    return nothing
end

@inline function _model_field_value(query::_ModelFieldQuery,field,
                                    x::Float64,y::Float64,z::Float64,
                                    dim::Int,tag::Int)
    query.x=x;query.y=y;query.z=z;query.dim=dim;query.tag=tag
    _model_field_query!(query,field)
    return query.value
end

struct _ModelCurveSizeContext
    lc1::Float64
    lc2::Float64
    parametric_sizes::Bool
    query::_ModelFieldQuery
end

function _model_curve_size_context(m::GeoModel,curve::Integer)
    a,b=m.curves[curve]
    entries=get(m.meshing.size_at_params,(1,curve),nothing)
    return _ModelCurveSizeContext(_model_vertex_lc(m,a),_model_vertex_lc(m,b),
        entries!==nothing && !isempty(entries),_ModelFieldQuery())
end

function _model_curve_bgm(context::_ModelCurveSizeContext,m::GeoModel,
                          curve::Integer,u::Float64,xyz,t0::Float64,
                          t1::Float64,options::_ModelMesh1DOptions,
                          caller::AbstractString;_native_producer::Bool=false,
                          _native_geometry=nothing)
    # The field and the callback are stored untyped. Left untyped here, their
    # values make every later operation of this function, and of the
    # integrand that calls it at each sample, a dynamic call on boxed numbers.
    l1::Float64=if !options.from_points
        GMSH_MAX_SIZE
    elseif context.lc1>=GMSH_MAX_SIZE && context.lc2>=GMSH_MAX_SIZE
        _native_producer ? options.ctx_lc*0.1 : options.ctx_lc/10
    else
        alpha=t1==t0 ? 0.0 : (u-t0)/(t1-t0)
        (1-alpha)*context.lc1 + alpha*context.lc2
    end
    l2::Float64=options.from_curvature>0 ?
        _model_curve_l2(m,curve,u,options.from_curvature;
            _native_producer=_native_producer,_native_geometry=_native_geometry) :
        GMSH_MAX_SIZE
    l3::Float64=options.inner_field===nothing ? GMSH_MAX_SIZE :
        _model_field_value(context.query,options.inner_field,
            Float64(xyz[1]),Float64(xyz[2]),Float64(xyz[3]),1,Int(curve))
    l5::Float64=context.parametric_sizes ? _model_curve_l5(m,curve,u,caller) : GMSH_MAX_SIZE
    lc::Float64=min(l1,l2,l3,GMSH_MAX_SIZE,l5)
    if options.callback!==nothing
        lc=_apply_size_callback(options.callback,1,curve,xyz[1],xyz[2],
                                xyz[3],lc,caller)
    end
    lc=lc<options.ctx_lc ? lc : options.ctx_lc
    lc=max(lc,options.lc_min)
    lc=min(lc,options.lc_max)
    if lc<=0
        _model_mesh_error(options,
            "Wrong mesh element size lc = $lc on curve $curve")
        lc=options.ctx_lc
    end
    return lc*options.lc_factor
end

# `BGM_MeshMetric` for a dim-0 entity — the `F_Lc_aniso` endpoint metric:
# the scalar `lc` context (CTX::lc, `LC_MVertex_PNTS`, `getMeshSize` — a
# vertex's prescribed size, already inside `_model_vertex_l1` — and the
# lcMin/lcMax clamp) folded with the background field tensor by `intersection`,
# intersected with the vertex curvature metric, then `1/lcFactor²`. Upstream
# intersects `max_edge_curvature_metric` — a tangent metric per incident edge
# against a `1e-12` no-constraint start — of which only the tangent component
# is ever probed by the curve integrand, so the isotropic `l2` substitute is
# exact for this use (vertices between straight lines carry no constraint).
function _model_vertex_bgm_metric(m::GeoModel,point::Int,xyz,
                                  options::_ModelMesh1DOptions,
                                  caller::AbstractString;
                                  _native_producer::Bool=false)
    l1=options.from_points ?
        _model_vertex_l1(m,point,options.ctx_lc;_native_producer) : GMSH_MAX_SIZE
    lc=min(l1,GMSH_MAX_SIZE)
    lc=lc<options.ctx_lc ? lc : options.ctx_lc
    lc=max(lc,options.lc_min)
    lc=min(lc,options.lc_max)
    if lc<=0
        _model_mesh_error(options,
            "Wrong mesh element size lc = $lc on point $point")
        lc=options.ctx_lc
    end
    metric=isotropic_metric(lc)
    inner=options.inner_field
    if inner!==nothing
        l4=inner isa AbstractAnisoField ?
            metric_at(inner,xyz[1],xyz[2],xyz[3],(0,point)) :
            isotropic_metric(abs(field_value(inner,xyz[1],xyz[2],xyz[3],(0,point))))
        l4 isa Metric3 || throw(ArgumentError(
            "BGM_MeshMetric: metric_at returned $(typeof(l4)), not Metric3"))
        metric=_gmsh_metric_intersection(l4,metric)
    end
    if options.from_curvature>0
        l2=_model_vertex_l2(m,point,options.from_curvature;
            _native_producer=_native_producer)
        l2<GMSH_MAX_SIZE &&
            (metric=_gmsh_metric_intersection(metric,isotropic_metric(l2)))
    end
    factor=options.lc_factor
    (factor!=0 && factor!=1) &&
        (metric=_metric_scale(metric,inv(factor*factor)))
    # `Mesh.AnisoMax` is no BGM_MeshMetric term: only BAMG bounds a face's
    # metric with it (`_MetricTangentAnisoBound`). Gmsh 4.15.2 keeps the
    # 50/5/50/5 Lines of a 0.02 x 0.2 tensor square under AnisoMax=4.
    return metric
end

# `BGM_MeshMetric` for a dim-1 entity at parameter `u` — the `F_Lc_aniso`
# curve metric: isotropic base `I/lc²` from the scalar context (CTX::lc,
# `LC_MVertex_PNTS`, `getMeshSize` — always `MAX_LC` for a model curve — and
# the lcMin/lcMax clamp), `intersection` with the background field tensor (or
# `I/l3²` for a scalar field) and with the edge curvature metric, then the
# `1/lcFactor²` scale. Upstream samples the curvature term as the tangential
# `buildMetricTangentToCurve` metric; only its tangent component is ever
# probed along the curve, where it equals `I/l2²`, so the isotropic
# substitute is exact for this use. `prescribedMeshSizeAtParam` and the size
# callback are scalar `BGM_MeshSize` terms and do not enter the metric.
function _model_curve_bgm_metric(m::GeoModel,curve::Integer,u::Float64,xyz,
                                 t0::Float64,t1::Float64,
                                 options::_ModelMesh1DOptions,
                                 caller::AbstractString;
                                 _native_producer::Bool=false,
                                 _native_geometry=nothing)
    l1=options.from_points ?
        _model_curve_l1(m,curve,u,t0,t1,options.ctx_lc;_native_producer) :
        GMSH_MAX_SIZE
    lc=min(l1,GMSH_MAX_SIZE)
    lc=lc<options.ctx_lc ? lc : options.ctx_lc
    lc=max(lc,options.lc_min)
    lc=min(lc,options.lc_max)
    if lc<=0
        _model_mesh_error(options,
            "Wrong mesh element size lc = $lc on curve $curve")
        lc=options.ctx_lc
    end
    metric=isotropic_metric(lc)
    inner=options.inner_field
    if inner!==nothing
        l4=inner isa AbstractAnisoField ?
            metric_at(inner,xyz[1],xyz[2],xyz[3],(1,curve)) :
            isotropic_metric(abs(field_value(inner,xyz[1],xyz[2],xyz[3],(1,curve))))
        l4 isa Metric3 || throw(ArgumentError(
            "BGM_MeshMetric: metric_at returned $(typeof(l4)), not Metric3"))
        metric=_gmsh_metric_intersection(l4,metric)
    end
    if options.from_curvature>0
        l2=_model_curve_l2(m,curve,u,options.from_curvature;
            _native_producer=_native_producer,
            _native_geometry=_native_geometry)
        l2<GMSH_MAX_SIZE &&
            (metric=_gmsh_metric_intersection(metric,isotropic_metric(l2)))
    end
    factor=options.lc_factor
    (factor!=0 && factor!=1) &&
        (metric=_metric_scale(metric,inv(factor*factor)))
    return metric
end

# Entity-aware size-field adapter passed to `mesh_curve` as the `field`
# argument: dim-0 entities evaluate `BGM(vertex)` for the `F_Lc` endpoint
# rule; curve/unknown contexts fall back to the background field (the
# driver's `size_function` supplies the real curve evaluation).
struct _ModelCurveEntityField <: AbstractSizeField
    m::GeoModel
    options::_ModelMesh1DOptions
    caller::String
end

function field_value(f::_ModelCurveEntityField,x,y,z)
    f.options.inner_field===nothing && return GMSH_MAX_SIZE
    return field_value(f.options.inner_field,x,y,z)
end
field_value(f::_ModelCurveEntityField,x,y,z,::Nothing)=
    field_value(f,x,y,z)
function field_value(f::_ModelCurveEntityField,x,y,z,
                     entity::Tuple{T,U}) where {T<:Integer,U<:Integer}
    dim=Int(entity[1]); tag=Int(entity[2])
    dim==0 && return _model_vertex_bgm(f.m,tag,(x,y,z),f.options,f.caller)
    return field_value(f,x,y,z)
end

# Keep scalar integration from inferring the anisotropic vertex evaluator.
struct _ModelScalarCurveEntityField <: AbstractSizeField
    field::_ModelCurveEntityField
end

field_value(f::_ModelScalarCurveEntityField,x,y,z)=
    field_value(f.field,x,y,z)
field_value(f::_ModelScalarCurveEntityField,x,y,z,entity::Nothing)=
    field_value(f.field,x,y,z,entity)
field_value(f::_ModelScalarCurveEntityField,x,y,z,entity::Tuple{T,U}) where {T<:Integer,U<:Integer}=
    field_value(f.field,x,y,z,entity)
field_value(f::_ModelScalarCurveEntityField,x,y,z,entity)=
    field_value(f.field,x,y,z,entity)

# `metric_at` on the same adapter backs the `anisotropic_metric` path: dim-0
# entities evaluate `BGM_MeshMetric(vertex)` for the upstream endpoint rule.
# A curve-entity query carries no parameter — the `metric_function` channel
# supplies the full `BGM_MeshMetric(curve,u,…)` — so it returns the
# position-only part (the field tensor intersected with the scalar context
# bound falls out of `intersection`'s own reduction for a missing field).
function metric_at(f::_ModelCurveEntityField,x,y,z,
                   entity::Tuple{T,U}) where {T<:Integer,U<:Integer}
    dim=Int(entity[1]); tag=Int(entity[2])
    dim==0 && return _model_vertex_bgm_metric(
        f.m,tag,(x,y,z),f.options,f.caller)
    inner=f.options.inner_field
    inner===nothing && return isotropic_metric(GMSH_MAX_SIZE)
    inner isa AbstractAnisoField && return metric_at(inner,x,y,z,entity)
    return isotropic_metric(abs(field_value(inner,x,y,z,entity)))
end
metric_at(f::_ModelCurveEntityField,x,y,z)=metric_at(f,x,y,z,nothing)
function metric_at(f::_ModelCurveEntityField,x,y,z,::Nothing)
    inner=f.options.inner_field
    inner===nothing && return isotropic_metric(GMSH_MAX_SIZE)
    inner isa AbstractAnisoField && return metric_at(inner,x,y,z)
    return isotropic_metric(abs(field_value(inner,x,y,z,nothing)))
end

# ── Per-curve meshing ────────────────────────────────────────────────────────
# `.geo Degenerated` sets the record flag `degenerate(1)`: meshGEdge marks the
# curve DONE at entry and keeps any existing elements. OCC `:degenerate`
# records are the geometric pole/apex collapse and upstream skips them at the
# same gate — the 4.15.2 oracle emits no Line cells on a `Sphere` face's two
# pole edges at all (only the vertex's own Point product remains). Both kinds
# therefore grade to the same `:keep` result: emitting a single
# (vertex,vertex) self-edge — the earlier `degenerate(0)` reading — leaves a
# zero-length Line cell the compact validator rejects and diverges from the
# oracle.
function _model_curve_degenerate_kind(m::GeoModel,curve::Integer)
    curve in m.meshing.degenerated && return 1
    _curve_type(m,Int(curve))===:degenerate && return 1
    return -1
end

# `gmshEdge`/`OCCEdge::minimumMeshSegments` — the curve-specific segment
# floor: `MinLineNodes-1` for lines, arc-fraction of `MinCircleNodes` for
# circles/ellipses, `MinCurveNodes-1` otherwise; OCC closed edges force ≥4.
function _model_minimum_curve_segments(m::GeoModel,curve::Integer,
                                       options::_ModelMesh1DOptions,
                                       caller::AbstractString)
    # `discreteEdge::minimumMeshSegments` is `MinCurveNodes` itself, whatever
    # the polyline: a closed one still makes a triangle.
    haskey(m.discrete,(1,Int(curve))) && return options.min_curve_nodes
    kind=_curve_type(m,Int(curve))
    occ=get(m.curve_geometry,curve,nothing)
    is_occ=occ!==nothing && hasproperty(occ,:occ)
    # an OCC edge Gmsh types otherwise than its geometry (a fillet's or
    # chamfer's `TrimmedCurve`) takes that type's floor
    native=is_occ && hasproperty(occ,:native_type) ? occ.native_type : nothing
    if native!==nothing && !(native in ("Line","Circle","Ellipse"))
        np=options.min_curve_nodes-1
    elseif kind in (:line,:polyline) || (is_occ && occ.occ===:line)
        np=options.min_line_nodes-1
    elseif kind in (:circle,:ellipse) ||
           (is_occ && occ.occ in (:circle,:ellipse))
        a=if is_occ
            abs(occ.t1-occ.t0)
        else
            g=_arc_geometry(m,curve,caller)
            abs(g.t1-g.t2)
        end
        n=Float64(options.min_circle_nodes)
        np=a>6.28 ? trunc(Int,n) : trunc(Int,0.99+(n-1)*a/(2π))
    else
        np=options.min_curve_nodes-1
    end
    # `OCCEdge`: a closed edge generates at least 4 segments (one degenerate).
    if is_occ && haskey(m.curves,curve)
        a,b=m.curves[curve]
        a==b && (np=max(4,np))
    end
    # A closed native curve needs at least three segments upstream: its
    # repeated endpoint is omitted from the `N = minimumMeshSegments + 1`
    # target, leaving N−1 unique nodes and edges. Gmsh emits a three-edge loop on a coarse
    # closed spline (still four under `MinCurvePoints 5`, matching the
    # regular floor) — a two-segment digon only arises on degenerate input.
    if !is_occ && kind!==:line && haskey(m.curves,curve)
        a,b=m.curves[curve]
        a==b && (np=max(np,3))
    end
    # A curve bounding a two-generatrix surface needs at least 2 segments —
    # `gmshEdge::minimumMeshSegments`'s `Generatrices==2` rule (the
    # generatrices are the total boundary-curve count across the face's
    # loops).
    if np<2
        for face in _model_curve_faces(m,curve)
            sum(l->length(m.loops[l]),m.surfaces[face];init=0)==2 &&
                (np=2;break)
        end
    end
    return np
end

# A parametrized discrete curve re-meshes like `discreteEdge::mesh` (frames
# carry the created geometry); merely supplying mesh-vertex parameters does
# not populate discreteEdge's separate `_pars` geometry table.
function _model_discrete_curve_parametrized(record::DiscreteEntity)
    return record.geometry_parametrized
end

function _model_discrete_curve_params(m::GeoModel,curve::Integer,
                                      record::DiscreteEntity,
                                      caller::AbstractString)
    _model_discrete_curve_parametrized(record) ||
        return nothing
    us=size(record.node_params,1)>=1 ?
        sort!(unique(Float64.(vec(record.node_params[1,:])))) : Float64[]
    lo,hi=_model_curve_param_bounds(m,curve,caller)
    return Float64[lo;filter(u->lo<u<hi,us);hi]
end

# The `degenerate(0)`/zero-length single-edge result (upstream `N=1` → one
# MLine between the two endpoints).
function _model_curve_single_edge_params(m::GeoModel,curve::Integer,
                                         caller::AbstractString)
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    return Float64[t0,t1]
end

# Extruded-curve params (`ExtrudeMesh` is only set when `Layers` ran):
# point-extruded generatrices take the cumulative layer heights
# (`ep->u(j,k+1)` scaled into the parameter range); face/volume top copies
# take their source curve's interior parameters like `copyMesh`, mirrored
# into the copy's own parameter frame when the source record is signed.
function _model_curve_extrude_params(m::GeoModel,curve::Integer,
                                     params::_GeoExtrudeParams,
                                     options::_ModelMesh1DOptions,
                                     caller::AbstractString)
    src=get(m.meshing.extrude_sources,(1,curve),nothing)
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    if src===nothing
        # An attached extrusion record with no recorded source (hand-built
        # model): the point-generatrix convention — upstream `ExtrudePoint`
        # wires the source vertex as the curve's begin vertex.
        haskey(m.curves,curve) || throw(ArgumentError(
            "$caller: Curve[$curve] extrusion has no recorded source"))
        src=(0,first(m.curves[curve]))
    end
    if src[1]==0
        # A boundary-layer point connector resolved to a zero normal is
        # upstream's degenerate `MSH_SEGM_BND_LAYER`. `Mesh2DWithBoundary-
        # Layers` only sweeps connector columns while walls exist — with no
        # boundary-layer surface in the model the connector stores no
        # parameters and emits no line elements; otherwise it meshes all
        # its layers at coincident positions.
        spec=get(m.meshing.extrude_specs,(1,curve),nothing)
        if spec isa NamedTuple && get(spec,:type,nothing)===:bl_point
            _extrude_bl_prepare!(m,caller;_mesh1d_options=options)
            spec=get(m.meshing.extrude_specs,(1,curve),nothing)
        end
        if spec isa NamedTuple && get(spec,:type,nothing)===:translate &&
                haskey(spec,:T) && spec.T==(0.0,0.0,0.0)
            walls=false
            for ((d,t),s2) in m.meshing.extrude_specs
                if d==2 && s2 isa NamedTuple &&
                   get(s2,:type,nothing)===:boundary_layer
                    walls=true;break
                end
            end
            walls || return Float64[]
        end
        # `extrudeMesh`: interior nodes at `ep->u(j,k+1)`, skipping the last
        # element's last node (the end vertex owns it).
        heights=params.heights;layers=params.layers
        length(heights)==length(layers) || throw(ArgumentError(
            "$caller: Curve[$curve] extrusion layers/heights length mismatch"))
        values=Float64[t0]
        for j in eachindex(layers)
            h0=j==1 ? 0.0 : heights[j-1]
            h1=heights[j]
            for k in 1:layers[j]
                (j==length(layers) && k==layers[j]) && continue
                u=h0+k/layers[j]*(h1-h0)
                push!(values,t0+u*(t1-t0))
            end
        end
        push!(values,t1)
        return values
    end
    # `copyMesh` — `direction = geo.Source > 0 ? 1 : -1`; a pending source
    # retries the curve like upstream's PENDING status.
    source=abs(src[2])
    haskey(m.curves,source) || haskey(m.discrete,(1,source)) ||
        throw(ArgumentError(
            "$caller: Curve[$curve] extrusion source $source is missing"))
    src_params=get(m.curve_params,source,nothing)
    if src_params===nothing && haskey(m.discrete,(1,source))
        src_params=_model_discrete_curve_params(
            m,source,m.discrete[(1,source)],caller)
    end
    src_params===nothing && return :pending
    interior=length(src_params)>2 ? src_params[2:end-1] : Float64[]
    if src[2]>0
        return Float64[t0;interior;t1]
    end
    # Reversed source: upstream stores `newu = u_max - u + u_min`. Tessella's
    # reversed copies mirror the parameter interval itself, so the equivalent
    # stored value on the copy is `v = t1 - (u - u_min)` — identical for
    # [0,1] ranges, and consistent for OCC sign-flipped and NURBS
    # knot-mirrored bounds. Upstream pushes them ascending.
    u_min=_model_curve_param_bounds(m,source,caller)[1]
    mapped=reverse!(t1 .- interior .+ u_min)
    return Float64[t0;mapped;t1]
end

# Periodic slave copy — `copyMesh(gef, ge, masterOrientation)`: forward
# relations shift the master's parameters by the bound difference; reversed
# relations mirror them inside the master's bounds (upstream stores
# `newu = u_max - u + to_u_min`, pushed ascending).
function _model_curve_periodic_params(m::GeoModel,curve::Integer,
                                      master::Integer,master_params,
                                      reversed::Bool,
                                      caller::AbstractString)
    isempty(master_params) && return Float64[]
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    m0,m1=_model_curve_param_bounds(m,master,caller)
    if reversed
        # `newu = u_max - u + to_u_min` — descending for an ascending master
        # list, so push them back in upstream's ascending order.
        return reverse!(m1 .- master_params .+ t0)
    end
    return (master_params .- m0) .+ t0
end

# Ordinary (non-transfinite) grading: `F_Lc` integration through
# `mesh_curve`, the `minimumMeshSegments` floor and the recombination
# mass-gated odd-count adjustment; `filterPoints` runs inside the kernel
# with the BGM field and the `forceOdd` truncation rule.
function _model_curve_grade_params(m::GeoModel,curve::Integer,t0::Float64,
                                   t1::Float64,
                                   options::_ModelMesh1DOptions,
                                   caller::AbstractString;_native_producer::Bool=false,
                                   _point_store=nothing,_l1_bounds=nothing,
                                   _skip_filter::Bool=false)
    if _native_producer && _curve_type(m,curve)===:line &&
            get(m.curve_geometry,curve,nothing)===nothing &&
            t0==0.0 && t1==1.0 && first(m.curves[curve])!=last(m.curves[curve])
        return _model_native_line_grade_params(m,Int(curve),options,caller;
                                               _native_producer,_birth_rows=_native_producer)
    end
    occ=get(m.curve_geometry,curve,nothing)
    if occ isa NamedTuple && hasproperty(occ,:occ) && occ.occ===:line &&
            hasproperty(occ,:dir) && t0==occ.t0 && t1==occ.t1 && t1>t0 &&
            first(m.curves[curve])!=last(m.curves[curve]) &&
            _point_store===nothing && _l1_bounds===nothing && !_skip_filter &&
            !_model_curve_aniso_grading(m,curve)
        return _model_occ_line_grade_params(m,Int(curve),occ,options,caller;
            _native_producer,_birth_rows=_native_producer)
    end
    return (Base.inferencebarrier(_model_curve_grade_params_general)(m,curve,t0,t1,options,caller;
        _native_producer,_point_store,_l1_bounds,_skip_filter))::Vector{Float64}
end

function _model_curve_metric_grade_params(γ::G,runfield,m::GeoModel,curve::Integer,
        t0,t1,closed,endpoints,runopts,caller,vb0,vb1,precision,minimum,force_odd,
        odd_nodes,count_primitive::C,_point_store,_skip_filter;_native_producer) where {G,C}
    run_metric_function=(u,xyz,entity)->begin
        dim,tag=entity===nothing ? (1,curve) :
            (Int(entity[1]),Int(entity[2]))
        dim==0 ? _model_vertex_bgm_metric(
                     m,tag,xyz,runopts,caller;_native_producer) :
                 _model_curve_bgm_metric(
                     m,tag,u,xyz,vb0,vb1,runopts,caller;_native_producer)
    end
    _,parameters=mesh_curve(
        γ,runfield;t0=t0,t1=t1,closed=closed,
        entity=(1,curve),endpoint_entities=endpoints,
        anisotropic_metric=true,
        size_function=nothing,
        metric_function=run_metric_function,
        integration_precision=precision,
        minimum_segments=minimum,force_odd=force_odd,
        _recombine_odd_nodes=odd_nodes,
        _recombination_primitive=count_primitive,
        max_integration_points=_point_store===nothing ? _DEFAULT_MAX_INTEGRATION_POINTS :
            _GMSH_CURVE_INTEGRATION_CAPACITY,
        _point_store,_skip_filter)
    return parameters
end

function _model_curve_grade_params_general(m::GeoModel,curve::Integer,t0::Float64,t1::Float64,
        options::_ModelMesh1DOptions,caller::AbstractString;
        _native_producer,_point_store,_l1_bounds,_skip_filter)
    γ=_model_curve_point_evaluator(m,Int(curve),caller)
    a,b=m.curves[curve]
    closed=a==b
    # Upstream `meshGEdge` switches its integrand to `F_Lc_aniso` when
    # `CTX::mesh.algo2d == ALGO_2D_BAMG`: the directional curve metric
    # `BGM_MeshMetric(ge,u,x,y,z)` replaces the scalar size. The curve metric
    # carries the parameter `u` (vertex-size interpolation and curvature), so
    # it reaches the kernel through `metric_function` rather than
    # `metric_at` — and unlike the scalar `F_Lc`, no `size_function` applies.
    aniso=_model_curve_aniso_grading(m,curve)
    inner=options.inner_field
    # An incident Surface resolving to algorithm 7 certifies every retained
    # boundary edge by its world-chord `metric_edge_length` (<=1.0, the BAMG
    # unit bound). `mesh_curve` places nodes by metric integral, which can
    # leave a chord remnant over the bound on strongly varying tensor fields
    # — and once this phase has emitted the Curve products the certificate
    # cannot be repaired without desynchronizing them. So when a tensor
    # `inner_field` feeds an algorithm-7 face, measure the emitted
    # parameters against the producer's own certificate field and re-place
    # under a progressively tightened grading metric while a remnant
    # persists — the same tightening the standalone producer applies, moved
    # upstream of emission where regrading is still legal.
    cert_fields=_model_curve_certificate_fields(m,curve,options,caller)
    # Mesh.AnisoMax: grade under the bounded face metrics themselves.
    seeded=_model_curve_bounded_grading(cert_fields,options.lc_factor)
    seeded===nothing || (inner=seeded)
    # A `_MetricScaledAniso` inner_field is the standalone producer's own
    # regrade in flight — it owns the tightening, and measuring the emitted
    # parameters against a cert built from the scaled field would scale the
    # bound up with the grading and never converge.
    minimum=_model_minimum_curve_segments(m,curve,options,caller)
    endpoints=((0,a),(0,b))
    # Recombination odd-N forcing (upstream counts N = elements + 1):
    # `(method != TRANSFINITE || flexible) && algoRecombine != 0`, then
    # `N%2==0 && a>0.75 → N++` under RecombineAll or a recombined adjacent
    # face. Gmsh 4.15.2's `increaseN` is an identity for all algorithms.
    odd_nodes=m.meshing.recombine_algo!=0 &&
        (m.meshing.recombine_all ||
         any(face->haskey(m.meshing.recombine,(2,face)),
             _model_curve_faces(m,curve)))
    # `filterPoints` truncates its removal count to even only under
    # `recombineAll` — the face-recombine arm does not force it.
    force_odd=m.meshing.recombine_algo!=0 && m.meshing.recombine_all
    native_line=_curve_type(m,curve)===:line &&
        get(m.curve_geometry,curve,nothing)===nothing
    # Reuse the existing size samples/smoothing for the count-only native
    # Line stencil; a different differentiation residual can straddle 0.75.
    # Do not invoke field callbacks or rebuild the placement primitive.
    count_primitive=odd_nodes && native_line ?
        points->_model_native_line_recombination_mass(
            m.points[a],m.points[b],points) : nothing
    # `F_Lc`'s `Integration` takes `lcIntegrationPrecision` itself; only the
    # length pre-pass (`F_One`) scales it with the model size.
    precision=options.integration_precision
    size_context=_model_curve_size_context(m,curve)
    runopts=seeded===nothing ? options : _mesh1d_options_with_inner_field(options,seeded)
    scale=1.0
    local parameters
    for _attempt in 1:8
        _point_store===nothing || empty!(_point_store)
        runfield=_ModelCurveEntityField(m,runopts,String(caller))
        # `F_Lc`'s vertex-size interpolation reads `ge->parBounds` — the
        # *original* bounds — even when the integration window was reduced
        # by `addBoundaryLayerPoints`; `_l1_bounds` carries them through.
        vb0,vb1=_l1_bounds===nothing ? (t0,t1) : _l1_bounds
        parameters=if aniso
            (Base.inferencebarrier(_model_curve_metric_grade_params)(γ,runfield,m,curve,
                t0,t1,closed,endpoints,runopts,caller,vb0,vb1,precision,minimum,force_odd,
                odd_nodes,count_primitive,_point_store,_skip_filter;_native_producer))::Vector{Float64}
        else
            # `runopts` is reassigned below: capture this attempt's value, not
            # the variable, or every sample dispatches through a box.
            run_size_function=let current_runopts=runopts,lower=vb0,upper=vb1
                u->_model_curve_bgm(size_context,m,curve,u,γ(u),lower,upper,
                    current_runopts,caller)
            end
            _,result=mesh_curve(
                γ,_ModelScalarCurveEntityField(runfield);t0=t0,t1=t1,closed=closed,
                entity=(1,curve),endpoint_entities=endpoints,
                anisotropic_metric=false,
                size_function=run_size_function,
                metric_function=nothing,
                integration_precision=precision,
                minimum_segments=minimum,force_odd=force_odd,
                _recombine_odd_nodes=odd_nodes,
                _recombination_primitive=count_primitive,
                max_integration_points=_point_store===nothing ? _DEFAULT_MAX_INTEGRATION_POINTS :
                    _GMSH_CURVE_INTEGRATION_CAPACITY,
                _point_store,_skip_filter)
            result
        end
        # `mesh_curve(closed=true)` returns the nedge station list — the
        # closing `t1` stays implicit — while every `curve_params` consumer
        # holds the open-style `[t0,…,t1]` contract (`_dim01_emit_curve!`,
        # `_surface_curve_parameters`, write-back span certificates, the
        # stale-parameter audits). Restore the pinned endpoint so a stored
        # closed discretization re-emits its full cell set verbatim; the
        # certificate below then measures the closing edge along with the
        # rest of the emitted chain.
        closed && parameters[end]!=t1 && push!(parameters,t1)
        isempty(cert_fields) && return parameters
        worst=0.0
        for (face,cert) in cert_fields
            previous=γ(first(parameters))
            for u in Iterators.drop(parameters,1)
                point=γ(u)
                worst=max(worst,metric_edge_length(cert,previous,point;
                                                 entity=(2,face)))
                previous=point
            end
        end
        worst<=1.0 && return parameters
        scale*=max(worst*worst,1.05)
        runopts=_mesh1d_options_with_inner_field(options,
            _model_curve_tightened_grading(inner,cert_fields,scale,options.lc_factor))
    end
    return parameters
end

# ── Arc-length inversion ─────────────────────────────────────────────────────
#
# Upstream reparametrizes every built-in curve by geometric length: the
# transfinite law positions are length fractions, and `GEdge::point(par)`
# inverts them into the native parameter through the edge's discretization.
# `Line` and `Circle` parametrizations already advance at constant speed, so
# their fractions map linearly; the other kinds (`Ellipse`, `Spline`,
# `BSpline`, `Bezier`, `Nurbs`, OCC records) invert through an adaptively
# refined cumulative-length table — the same `_adaptive_points`/trapezoid
# primitive `mesh_curve` uses for its node placement.
function _model_curve_length_table(m::GeoModel,curve::Int,
                                   caller::AbstractString)
    kind=_curve_type(m,curve)
    # Uniform-speed parametrizations need no table.
    (kind===:line || kind===:circle) && return nothing
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    γ=function(u)
        point=_model_curve_point(m,curve,u,caller)
        all(isfinite,point) || throw(ArgumentError(
            "$caller: Curve[$curve] evaluation is not Float64-representable"))
        return point
    end
    evaluate(t,_,_)=_length_point(γ,nothing,t,t0,t1,caller)
    points=_adaptive_points(evaluate,t0,t1,_GMSH_INTEGRATION_PRECISION,
                            _DEFAULT_MAX_INTEGRATION_POINTS,
                            _GMSH_MIN_INTEGRATION_DEPTH,
                            _GMSH_MAX_INTEGRATION_DEPTH,caller)
    points[end].p>0 || throw(ArgumentError(
        "$caller: Curve[$curve] has zero geometric length"))
    return points
end

# Map the transfinite length fraction `t∈[0,1]` to the stored/native
# parameter. `table` comes from `_model_curve_length_table`; uniform-speed
# kinds take the linear map (bitwise identical to the legacy behavior).
function _model_curve_length_param(m::GeoModel,curve::Int,t::Float64,
                                   caller::AbstractString,
                                   table=_model_curve_length_table(
                                       m,curve,caller))
    if table===nothing
        t0,t1=_model_curve_param_bounds(m,curve,caller)
        return t0+t*(t1-t0)
    end
    u=_invert_primitive(table,t*table[end].p)
    isfinite(u) || throw(ArgumentError(
        "$caller: Curve[$curve] arc-length inversion is not Float64-representable"))
    return u
end

# ── Transfinite density (`F_Transfinite` + `Integration`) ────────────────────
#
# Gmsh does NOT reparametrize curved transfinite curves by arc length: the
# stored law defines a cell-size DENSITY in the normalized parameter —
# `F_Transfinite` evaluates `val(u) = ‖C′(u)‖/cellsize((u−t0)/(t1−t0))`, and
# `Integration`/`RecursiveIntegration` builds its primitive with the same
# adaptive trapezoid `F_Lc` uses. Nodes then sit at equal primitive marks,
# linearly inverted on (t, primitive) (`meshGEdge` NUMP walk). For
# native Lines the sampled density and primitive inversion can differ from
# the closed-form grading law, even with constant geometric speed. Circles
# without FlexibleTransfinite retain their established analytic positions;
# flexible Circles, nonuniform native Lines and
# non-uniform-speed curves dispatch through the same three `val` arms
# upstream takes:
#
#   * default arm — `coef <= 0`, `coef == 1`, or a beta coefficient < 1:
#     `val ∝ ‖C′‖` → the primitive is arc length → uniform LENGTH fractions,
#     recovered by the `_model_curve_length_param` inversion;
#   * unknown-type arm — types 8/9 (`Beta_Symmetrical*`), reversed HWall
#     records (the `type == 5..7` transforms match positive types only), and
#     the ±0 wildcard (`:uniform` → type 0): `val = 1` → uniform PARAMETER
#     fractions;
#   * law arm — progression/bump/beta, plus HWall coefficients solved through
#     the upstream bounded searches below: integrate `‖C′‖/cellsize` and
#     invert equal mass marks.
#
# `coeffTransfinite <= 0` can only reach the record through a verbatim `.geo
# Using` coefficient; upstream folds it into the default arm where the
# resulting mass is nonpositive — the existing closed-form paths already fall
# back to uniform there, and the curved path does the same through the
# `:length` arm.

# Stored kind → upstream `typeTransfinite`. `Power` aliases `Progression` at
# parse time; types 8/9 and the ±0 wildcard have no `val` case.
function _transfinite_law_type(kind::Symbol)
    kind===:progression && return 1
    kind===:bump && return 2
    kind===:beta && return 3
    kind===:progression_hwall && return 5
    kind===:bump_hwall && return 6
    kind===:beta_hwall && return 7
    kind===:beta_symmetrical && return 8
    kind===:beta_symmetrical_hwall && return 9
    return 0
end

# `dfbeta` (meshGEdge.cpp) — the beta-law density.
function _transfinite_dfbeta(t::Float64,beta::Float64)
    zlog=log((1.0+beta)/(beta-1.0))
    return 2.0beta/((1.0+beta-t)*(-1.0+beta+t)*zlog)
end

# `f_prog` + `newton_get_r` (a bounded bissection despite the name): solve
# `hw·(r^s − 1)/(r − 1) == length` for the progression ratio on [1,4] with
# `s = n − 1` segments; out-of-bracket inputs return 1.0 like upstream.
function _transfinite_hwall_ratio(hw::Float64,length::Float64,n::Int)
    segments=n-1
    function f(r)
        r==1.0 && return segments*hw/length
        return hw*(r^segments-1.0)/(r-1.0)/length
    end
    (f(1.0)<1.0 && f(4.0)>1.0) || return 1.0
    r1,r2=1.0,4.0
    while true
        r3=0.5*(r1+r2)
        f3=f(r3)
        abs(f3-1.0)<1e-12 && return r3
        f3<1.0 ? (r1=r3) : (r2=r3)
    end
end

# `f_bump` + `bissection_get_a`: solve the bump coefficient on [1e-8,100] so
# the first integrated unit lands at `hw/length`; out-of-bracket → 1.0.
function _transfinite_hwall_bump(hw::Float64,length::Float64,n::Int)
    t=hw/length
    function f(coef)
        if coef>1.0
            a=atan(1.0,sqrt(coef-1.0))/sqrt(coef-1.0)/n
            A=coef-1.0
            return (atan(sqrt(A))-atan(sqrt(A)*(1.0-2.0t)))/2.0/sqrt(A)/a
        end
        a=atanh(sqrt(1.0-coef))/sqrt(1.0-coef)/n
        A=1.0-coef
        return (atanh(sqrt(A))-atanh(sqrt(A)*(1.0-2.0t)))/2.0/sqrt(A)/a
    end
    (f(1e-8)>1.0 && f(100.0)<1.0) || return 1.0
    alpha1,alpha2=1e-8,100.0
    while true
        alpha3=0.5*(alpha1+alpha2)
        f3=f(alpha3)
        abs(f3-1.0)<1e-8 && return alpha3
        f3>1.0 ? (alpha1=alpha3) : (alpha2=alpha3)
    end
end

# `f_beta` + `bissection_get_beta`: solve beta on [1+1e-8,5] so the first
# integrated unit lands at `hw/length`; out-of-bracket → 100.0.
function _transfinite_hwall_beta(hw::Float64,length::Float64,n::Int)
    t=hw/length
    f(beta)=n*(1.0+atanh((t-1.0)/beta)/atanh(1.0/beta))
    (f(1.0+1e-8)>1.0 && f(5.0)<1.0) || return 100.0
    beta1,beta2=1.0+1e-8,5.0
    while true
        beta3=0.5*(beta1+beta2)
        f3=f(beta3)
        abs(f3-1.0)<1e-8 && return beta3
        f3>1.0 ? (beta1=beta3) : (beta2=beta3)
    end
end

# The `nbpt` `F_Transfinite` builds its cell partition from — the stored node
# count with the `FlexibleTransfinite` lcFactor truncation applied, WITHOUT
# the recombination odd bump (upstream applies that to N only, after the
# primitive is integrated).
function _transfinite_law_nodes(m::GeoModel,num_nodes::Int,
                                caller::AbstractString)
    m.meshing.flexible_transfinite || return num_nodes
    factor=m.meshing.lc_factor
    factor==0.0 && return num_nodes
    q=num_nodes/factor
    adjusted=isfinite(q) ?
        trunc(Int,clamp(q,-2.2e9,2.2e9)) :
        (q>0 ? Int64(2.2e9) : 0)
    return max(2,adjusted)
end

# The `(type, coef)` the `F_Transfinite` transforms leave behind: positive
# HWall types solve their wall height into an ordinary coefficient (type 5
# reciprocates a negative wall through the ratio; type 7 mirrors a negative
# wall through the signed type). Reversed HWall records (type −5..−7) do not
# transform and fall to the unknown-type arm — the same place grammar-only
# types 8/9 and the type-0 wildcard land.
function _transfinite_effective_law(spec,length::Float64,nbpt::Int)
    type=_transfinite_law_type(spec.kind)
    spec.reversed && (type=-type)
    coef=spec.coef
    if type==5
        coef=_transfinite_hwall_ratio(abs(coef),length,nbpt)
        spec.coef>0.0 || (coef=1.0/coef)
        type=1
    elseif type==6
        coef=_transfinite_hwall_bump(abs(coef),length,nbpt)
        type=2
    elseif type==7
        coef=_transfinite_hwall_beta(abs(coef),length,nbpt)
        type=3*(spec.coef>0.0 ? 1 : -1)
    end
    return type,coef
end

# Which `val` arm the effective law lands in.
function _transfinite_val_arm(type::Int,coef::Float64)
    (coef<=0.0 || coef==1.0 || (abs(type)==3 && coef<1.0)) &&
        return :length
    abs(type) in (1,2,3) && return :density
    return :param
end

# `F_Transfinite::operator()` — `val(t_normalized, speed)`. The progression
# cell index `i` partitions the normalized parameter scaled by the geometric
# length (upstream's `t * length / a`), and a reversed type reciprocates the
# ratio / mirrors the beta argument.
function _transfinite_val(type::Int,coef::Float64,length::Float64,nbpt::Int)
    atype=abs(type)
    if coef<=0.0 || coef==1.0 || (atype==3 && coef<1.0)
        return (t,d)->d*coef/length
    elseif atype==1
        r=type>=0 ? coef : 1.0/coef
        a=length*(r-1.0)/(r^(nbpt-1.0)-1.0)
        lgr=log(r)
        return function (t,d)
            argument=t*length/a*(r-1.0)+1.0
            # An extreme decreasing ratio can round the terminal logarithm
            # argument to zero. Native F_Transfinite contributes zero density
            # at that endpoint; make this explicit without converting Inf to
            # an integer. An unresolved interior partition is an error.
            if argument<=0.0 && t==1.0 && r<1.0
                return 0.0
            end
            (isfinite(argument) && argument>0.0) || throw(ArgumentError(
                "transfinite progression has an unrepresentable interior density partition"))
            index=log(argument)/lgr
            (isfinite(index) && typemin(Int)<=index<typemax(Int)) ||
                throw(ArgumentError(
                    "transfinite progression has an unrepresentable density partition index"))
            i=floor(Int,index)
            return d/(a*r^i)
        end
    elseif atype==2
        aa=if coef>1.0
            -4.0*sqrt(coef-1.0)*atan(1.0,sqrt(coef-1.0))/(nbpt*length)
        else
            2.0*sqrt(1.0-coef)*
                log(abs((1.0+1.0/sqrt(1.0-coef))/
                        (1.0-1.0/sqrt(1.0-coef))))/(nbpt*length)
        end
        b=-aa*length*length/(4.0*(coef-1.0))
        return (t,d)->d/(-aa*(t*length-length*0.5)^2+b)
    elseif atype==3
        return type<0 ? ((t,d)->_transfinite_dfbeta(1.0-t,coef)) :
                        ((t,d)->_transfinite_dfbeta(t,coef))
    else
        return (t,d)->1.0
    end
end

# Native GEO Line derivatives in `InterpolateCurve` use a bounded 1e-5
# difference, including the reciprocal multiplication shown here. The
# recombination threshold reads the numerically integrated density, so a
# coefficient near 0.75 cannot be compared directly to that threshold.
# Count decisions and native Line transfinite placement share this stencil;
# public Line value/derivative evaluation retains its exact arithmetic.
function _transfinite_native_line_speed(first::NTuple{3,Float64},
                                         last::NTuple{3,Float64},t::Float64)
    left_step=t<1e-5 ? 0.0 : 1e-5
    right_step=t>1.0-1e-5 ? 0.0 : 1e-5
    reciprocal=1.0/(left_step+right_step)
    squared=0.0
    @inbounds for axis in 1:3
        delta=last[axis]-first[axis]
        left=first[axis]+(t-left_step)*delta
        right=first[axis]+(t+right_step)*delta
        derivative=(right-left)*reciprocal
        squared+=derivative*derivative
    end
    return sqrt(squared)
end

# Preserve the existing robust placement evaluator when native squared-norm
# arithmetic overflows/underflows or its local stencil loses all information.
# This is separate from count-only mass, whose primary threshold arithmetic
# must remain unchanged.
@inline function _model_native_line_sampling_speed(first,last,t::Float64,
                                                   gamma,caller)
    speed=_transfinite_native_line_speed(first,last,t)
    isfinite(speed) && speed>0.0 && return speed
    return _length_point(gamma,nothing,t,0.0,1.0,caller).xp
end

function _model_native_line_sampling_length(m::GeoModel,curve::Int,caller,
                                            options=nothing;_native_producer::Bool=false)
    a,b=m.curves[curve]
    first,last=m.points[a],m.points[b]
    gamma=t->_native_producer ? _model_native_line_point(first,last,t) :
        _model_curve_point(m,curve,t,caller)
    evaluate=(t,_,_)->begin
        speed=_model_native_line_sampling_speed(first,last,t,gamma,caller)
        _IntegrationPoint(t,speed,0.0,speed,1.0)
    end
    points=if _native_producer
        policy=options===nothing ? _model_default_mesh1d_options(m,caller) : options
        _gmsh_curve_integration(evaluate,0.0,1.0,
            policy.integration_precision*policy.ctx_lc,caller)
    else
        _adaptive_points(evaluate,0.0,1.0,_GMSH_INTEGRATION_PRECISION,
            _DEFAULT_MAX_INTEGRATION_POINTS,
            _GMSH_MIN_INTEGRATION_DEPTH,_GMSH_MAX_INTEGRATION_DEPTH,caller)
    end
    try
        return points[end].p
    finally
        _native_producer && _gmsh_curve_close_points!(points)
    end
end

function _model_native_line_recombination_mass(first::NTuple{3,Float64},
                                               last::NTuple{3,Float64},points)
    previous=points[1]
    previous_density=_transfinite_native_line_speed(first,last,previous.t)/previous.h
    mass=0.0
    @inbounds for index in 2:length(points)
        current=points[index]
        density=_transfinite_native_line_speed(first,last,current.t)/current.h
        mass+=0.5*(previous_density+density)*(current.t-previous.t)
        previous=current
        previous_density=density
    end
    return mass
end

function _model_curve_transfinite_mass(m::GeoModel,curve::Int,spec,
                                       caller::AbstractString)
    # A caller with no stored law has the ordinary uniform transfinite
    # density. Nonpositive coefficients never satisfy the positive mass
    # threshold; the uniform coefficient's mass is safely above it.
    spec===nothing && return 1.0
    raw_type=_transfinite_law_type(spec.kind)*(spec.reversed ? -1 : 1)
    hwall=raw_type in (5,6,7)
    # Positive HWall types interpret a negative coefficient as the wall
    # side and transform it into a positive ordinary law first.
    (!hwall && spec.coef<=0.0) && return 0.0
    (!hwall && spec.coef==1.0) && return 1.0
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    _transfinite_val_arm(raw_type,spec.coef)===:param &&
        !hwall && return t1-t0

    native_line=_curve_type(m,curve)===:line &&
        get(m.curve_geometry,curve,nothing)===nothing
    endpoints=native_line ?
        (m.points[first(m.curves[curve])],m.points[last(m.curves[curve])]) :
        ((0.0,0.0,0.0),(0.0,0.0,0.0))
    gamma=_model_curve_point_evaluator(m,Int(curve),caller)
    # GEdge integrates both length and density using the CAD derivative.
    # Finite differences on a circle perturb the primitive enough to
    # change the odd-node decision at the recombination threshold.
    occ=_occ_geometry(m,curve)
    speed=t->native_line ?
        _transfinite_native_line_speed(endpoints[1],endpoints[2],t) :
        occ!==nothing && occ.occ===:circle ?
        _occ_modulus(_occ_circle_derivative(occ,t)) :
        _length_point(gamma,nothing,t,t0,t1,caller).xp
    length_evaluate=(t,_,_)->begin
        d=speed(t)
        _IntegrationPoint(t,d,0.0,d,1.0)
    end
    length_points=_adaptive_points(length_evaluate,t0,t1,
        _GMSH_INTEGRATION_PRECISION,_DEFAULT_MAX_INTEGRATION_POINTS,
        _GMSH_MIN_INTEGRATION_DEPTH,_GMSH_MAX_INTEGRATION_DEPTH,caller)
    geometric_length=length_points[end].p
    geometric_length==0.0 && return 0.0
    type,coef=_transfinite_effective_law(spec,geometric_length,spec.num_nodes)
    nbpt=_transfinite_law_nodes(m,spec.num_nodes,caller)
    val=_transfinite_val(type,coef,geometric_length,nbpt)
    density_evaluate=(t,_,_)->begin
        d=speed(t)
        density=val((t-t0)/(t1-t0),d)
        _IntegrationPoint(t,density,0.0,d,1.0)
    end
    density_points=_adaptive_points(density_evaluate,t0,t1,
        _GMSH_INTEGRATION_PRECISION,_DEFAULT_MAX_INTEGRATION_POINTS,
        _GMSH_MIN_INTEGRATION_DEPTH,_GMSH_MAX_INTEGRATION_DEPTH,caller)
    return density_points[end].p
end

# `Integration` + the `meshGEdge` node-mark walk: integrate the transfinite
# density over [t0,t1] with the shared adaptive trapezoid, then place `count`
# nodes at equal primitive marks (linear inversion on (t,p)). The speed `d`
# is the same bounded finite difference the length table uses — upstream's
# `ge->firstDer` norm.
function _model_curve_transfinite_density_params(m::GeoModel,curve::Int,
                                                 t0::Float64,t1::Float64,
                                                 val,count::Int,
                                                 caller::AbstractString,
                                                 options=nothing;_native_producer::Bool=false)
    γ=function(u)
        point=_model_curve_point(m,curve,u,caller)
        all(isfinite,point) || throw(ArgumentError(
            "$caller: Curve[$curve] evaluation is not Float64-representable"))
        return point
    end
    native_line=_curve_type(m,curve)===:line &&
        get(m.curve_geometry,curve,nothing)===nothing && t0==0.0 && t1==1.0
    endpoints=native_line ?
        (m.points[first(m.curves[curve])],m.points[last(m.curves[curve])]) :
        ((0.0,0.0,0.0),(0.0,0.0,0.0))
    evaluate=function (t,_,_)
        speed=native_line ?
            _model_native_line_sampling_speed(endpoints[1],endpoints[2],t,γ,caller) :
            _length_point(γ,nothing,t,t0,t1,caller).xp
        tn=(t-t0)/(t1-t0)
        return _IntegrationPoint(t,val(tn,speed),0.0,speed,1.0)
    end
    if _native_producer && native_line
        precision=options===nothing ? _GMSH_INTEGRATION_PRECISION : options.integration_precision
        points=_gmsh_curve_integration(evaluate,t0,t1,precision,caller)
        try
            return _gmsh_curve_parameters(points,count,caller)
        finally
            _gmsh_curve_close_points!(points)
        end
    end
    points=_adaptive_points(evaluate,t0,t1,_GMSH_INTEGRATION_PRECISION,
                            _DEFAULT_MAX_INTEGRATION_POINTS,
                            _GMSH_MIN_INTEGRATION_DEPTH,
                            _GMSH_MAX_INTEGRATION_DEPTH,caller)
    a=points[end].p
    (isfinite(a) && a>0.0) || throw(ArgumentError(
        "$caller: Curve[$curve] transfinite law integrates to a nonpositive " *
        "mass"))
    params=Vector{Float64}(undef,count)
    params[1]=t0
    params[end]=t1
    b=a/(count-1)
    @inbounds for k in 1:count-2
        u=_invert_primitive(points,k*b)
        isfinite(u) || throw(ArgumentError(
            "$caller: Curve[$curve] transfinite inversion is not " *
            "Float64-representable"))
        params[k+1]=u
    end
    return params
end

# The native-parameter node list for a transfinite curve — the single source
# both `curve_params` and the transfinite surface/volume side chains consume,
# so every part emits bitwise-identical boundary nodes. Native straight
# nonuniform laws use F_Transfinite's sampled density primitive as upstream
# does; a constant geometric speed does not make its stepwise progression
# density or numerical inversion equal to the analytic grading formula.
# The standalone analytic grading helper remains a separate contract.
function _model_curve_transfinite_native_params(m::GeoModel,curve::Int,
                                                t0::Float64,t1::Float64,spec,
                                                caller::AbstractString,
                                                options=nothing;_native_producer::Bool=false)
    kind=_curve_type(m,curve)
    if kind===:line || (kind===:circle && m.meshing.flexible_transfinite)
        count=_flexible_transfinite_nodes(m,spec.num_nodes,curve,caller)
        count==2 && return Float64[t0,t1]
        raw_type=_transfinite_law_type(spec.kind)*(spec.reversed ? -1 : 1)
        native_line=kind===:line &&
            get(m.curve_geometry,curve,nothing)===nothing && t0==0.0 && t1==1.0
        if _transfinite_val_arm(raw_type,spec.coef)===:density || raw_type in (5,6,7) ||
                (_native_producer && native_line && spec.coef>0.0 && _transfinite_val_arm(raw_type,spec.coef)===:length)
            a,b=m.curves[curve]
            native_line=kind===:line &&
                get(m.curve_geometry,curve,nothing)===nothing && t0==0.0 && t1==1.0
            length=native_line ? _model_native_line_sampling_length(m,curve,caller,options;_native_producer) :
                kind===:line ? _model_point_distance(m.points[a],m.points[b]) :
                              _model_curve_length(m,curve,caller)
            (isfinite(length) && length>0.0) || throw(ArgumentError(
                "$caller: Curve[$curve] has nonpositive or nonfinite geometric length"))
            type,coef=_transfinite_effective_law(spec,length,spec.num_nodes)
            if _transfinite_val_arm(type,coef)===:density ||
                    (_native_producer && native_line && coef>0.0 && _transfinite_val_arm(type,coef)===:length)
                n_law=_transfinite_law_nodes(m,spec.num_nodes,caller)
                val=_transfinite_val(type,coef,length,n_law)
                return _model_curve_transfinite_density_params(
                    m,curve,t0,t1,val,count,caller,options;_native_producer)
            elseif _transfinite_val_arm(type,coef)===:length
                # HWall's original declared count can put its transform
                # outside the solver bracket (ordinary coefficient 1).
                # Do not solve it again with the recombination output count.
                return Float64[_convex_coordinate(t0,t1,p)
                    for p in _transfinite_uniform_parameters(count)]
            end
        end
    end
    if kind===:line || kind===:circle
        params=_transfinite_parameters(m,spec.num_nodes,spec.kind,
                                       spec.coef,caller,curve;
                                       reversed=spec.reversed)
        return Float64[t0+p*(t1-t0) for p in params]
    end
    # One shared integration: the converged primitive IS `ge->length()`, and
    # the :length arm inverts the same table — a second `curve_length` call
    # would re-integrate the identical evaluator bitwise.
    table=_model_curve_length_table(m,curve,caller)
    length=table[end].p
    # The HWall transforms run on `nbPointsTransfinite` BEFORE `nbpt` absorbs
    # the `lcFactor` division — the divided count only enters the `val`
    # partition (`F_Transfinite` line order).
    type,coef=_transfinite_effective_law(spec,length,spec.num_nodes)
    n_law=_transfinite_law_nodes(m,spec.num_nodes,caller)
    arm=_transfinite_val_arm(type,coef)
    count=_flexible_transfinite_nodes(m,spec.num_nodes,curve,caller)
    if arm===:length
        # `val ∝ speed` → uniform geometric-length fractions.
        return Float64[_model_curve_length_param(m,curve,f,caller,table)
                       for f in _transfinite_uniform_parameters(count)]
    elseif arm===:param
        # `val = 1` → the primitive is the parameter itself.
        return Float64[_convex_coordinate(t0,t1,k/(count-1))
                       for k in 0:count-1]
    end
    val=_transfinite_val(type,coef,length,n_law)
    return _model_curve_transfinite_density_params(m,curve,t0,t1,val,
                                                   count,caller)
end

# Transfinite path — `F_Transfinite` positions on the stored law; flexible
# transfinite and the recombination odd-count rules are folded into the count
# (`_flexible_transfinite_nodes`). The node list is the shared
# `_model_curve_transfinite_native_params` so stored parameters and boundary
# side chains agree bitwise.
function _model_curve_transfinite_params(m::GeoModel,curve::Integer,t0::Float64,
                                         t1::Float64,spec,
                                         caller::AbstractString,
                                         options=nothing;_native_producer::Bool=false)
    return _model_curve_transfinite_native_params(m,curve,t0,t1,spec,caller,options;_native_producer)
end

# `BGM_MeshSize` for a dim-1 discrete entity — the same `meshGEdgeProcessing`
# composition as `_model_curve_bgm`. `l1` interpolates the boundary-vertex
# prescribed sizes (discrete vertices carry none → `CTX::lc/10`, like
# upstream's unsized `discreteVertex`), `l2` is MAX_LC (discrete curvature is
# not evaluated upstream either — `discreteEdge::curvature` returns 0), `l4`
# is unset; `l5` still applies through `setSizeAtParametricPoints`.
function _model_discrete_curve_bgm(m::GeoModel,curve::Integer,u::Float64,xyz,
                                   t0::Float64,t1::Float64,boundary,
                                   options::_ModelMesh1DOptions,
                                   caller::AbstractString)
    l1=GMSH_MAX_SIZE
    if options.from_points && length(boundary)>=2
        function lc_of(key)
            key[1]==0 || return GMSH_MAX_SIZE
            return _model_vertex_lc(m,key[2])
        end
        lc1=lc_of(boundary[1]); lc2=lc_of(boundary[2])
        l1=(lc1>=GMSH_MAX_SIZE && lc2>=GMSH_MAX_SIZE) ? options.ctx_lc/10 :
            begin
                alpha=t1==t0 ? 0.0 : (u-t0)/(t1-t0)
                (1-alpha)*lc1+alpha*lc2
            end
    end
    l3::Float64=options.inner_field===nothing ? GMSH_MAX_SIZE :
        field_value(options.inner_field,xyz[1],xyz[2],xyz[3],(1,curve))
    l5::Float64=_model_curve_l5(m,curve,u,caller)
    lc::Float64=min(l1,l3,GMSH_MAX_SIZE,l5)
    if options.callback!==nothing
        lc=_apply_size_callback(options.callback,1,curve,xyz[1],xyz[2],
                                xyz[3],lc,caller)
    end
    lc=lc<options.ctx_lc ? lc : options.ctx_lc
    lc=max(lc,options.lc_min)
    lc=min(lc,options.lc_max)
    if lc<=0
        _model_mesh_error(options,
            "Wrong mesh element size lc = $lc on curve $curve")
        lc=options.ctx_lc
    end
    return lc*options.lc_factor
end

# A transfinite discrete Curve: the positions its law gives a straight Line of
# the same length, measured along the polyline.
function _model_discrete_curve_transfinite_params(m::GeoModel,curve::Int,geometry,spec,
                                                  options,caller::AbstractString)
    points=geometry.points;parameters=geometry.parameters
    arc=zeros(length(points))
    for i in 2:length(points)
        arc[i]=arc[i-1]+_model_point_distance(points[i-1],points[i])
    end
    total=arc[end]
    (isfinite(total) && total>0.0) || throw(ArgumentError(
        "$caller: Curve[$curve] has nonpositive or nonfinite geometric length"))
    line=GeoModel()
    line.points[1]=(0.0,0.0,0.0);line.points[2]=(total,0.0,0.0)
    line.curves[curve]=(1,2);line.meshing=m.meshing
    fractions=_model_curve_transfinite_native_params(line,curve,0.0,1.0,spec,caller,options)
    segment=1
    result=map(fractions) do fraction
        s=fraction*total
        while segment<length(points)-1 && arc[segment+1]<s
            segment+=1
        end
        span=arc[segment+1]-arc[segment]
        along=span>0.0 ? clamp((s-arc[segment])/span,0.0,1.0) : 0.0
        parameters[segment]+along*(parameters[segment+1]-parameters[segment])
    end
    result[1]=geometry.t0;result[end]=geometry.t1
    return result
end

# Discrete-curve re-meshing (`discreteEdge::mesh` when `_discretization` is
# non-empty): grade through the stored frame parametrization. Closed
# discrete loops (a single boundary vertex) mesh `closed` like upstream.
function _model_discrete_curve_grade_params(m::GeoModel,curve::Integer,
                                            record::DiscreteEntity,
                                            options::_ModelMesh1DOptions,
                                            caller::AbstractString)
    spec=get(m.meshing.transfinite_curves,Int(curve),nothing)
    geometry=spec===nothing ? nothing : _model_discrete_curve_geometry(m,curve)
    geometry===nothing || return _model_discrete_curve_transfinite_params(
        m,Int(curve),geometry,spec,options,caller)
    _,frames=_discrete_eval_setup(m,1,curve,caller)
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    γ=u->_discrete_curve_point(frames,u,caller)
    field=_ModelCurveEntityField(m,options,String(caller))
    boundary=record.boundary
    size_function=u->_model_discrete_curve_bgm(
        m,curve,u,γ(u),t0,t1,boundary,options,caller)
    # meshGEdge on a discreteEdge, in Gmsh's arithmetic (the port the
    # built-in and OpenCASCADE lines use): F_Lc from discreteEdge::firstDer,
    # the segment vector, Integration's trapezoid recursion at
    # LcIntegrationPrecision, smoothPrimitive, N = int(a + 1.99) and the
    # NUMP inversion t = P1.t + dt/dp*(d - P1.p). The generic kernel took a
    # difference of points for the speed and a convex combination for the
    # inversion: a straight polyline's stations came 1e-6 off Gmsh's 0.1.
    # A closed curve keeps both ends on its one vertex, as meshGEdge does.
    minimum=_model_minimum_curve_segments(m,curve,options,caller)
    evaluate=function(t,at_begin,at_end)
        derivative=_discrete_curve_derivative(frames,t,caller)
        speed=sqrt(derivative[1]*derivative[1]+derivative[2]*derivative[2]+
                   derivative[3]*derivative[3])
        h=size_function(t)
        return _IntegrationPoint(t,speed/h,0.0,speed,h)
    end
    points=_gmsh_curve_integration(evaluate,t0,t1,options.integration_precision,caller)
    local parameters
    try
        mass=_gmsh_curve_smooth_primitive!(points,caller)
        nedge=_gmsh_edge_count(mass,minimum,10_000_000,caller)
        parameters=_gmsh_curve_parameters(points,nedge+1,caller)
    finally
        _gmsh_curve_close_points!(points)
    end
    coordinates=Vector{NTuple{3,Float64}}(undef,length(parameters))
    for index in eachindex(parameters)
        coordinates[index]=γ(parameters[index])
    end
    _filter_close_points!(coordinates,parameters,γ,field,(1,curve),minimum,
                          false,false,size_function,caller)
    return parameters
end

# One curve's `meshGEdge`, in `meshGEdge::operator()` order: the
# `discreteEdge::mesh` early return for non-parametrized records, the skip
# gates (`degenerate(1)`, `Mesh.OnlyVisible`, `Mesh.OnlyEmpty` — all keep the
# stored mesh, like upstream returning before `deMeshGEdge`), then
# `MeshExtrudedCurve`, the periodic master copy, and
# `meshGEdgeProcessing` (`degenerate(0)`/zero-length `N=1`, transfinite,
# ordinary grading). Returns the stored parameter vector, `:keep` when the
# existing discretization is preserved, or `:pending` when a source/master
# has not been meshed yet (upstream leaves the curve PENDING and retries).
# `meshGEdge`'s `F_One` prepass: the integral of |γ′| over the Curve.
function _model_curve_prepass_length(m::GeoModel,curve::Integer,t0::Float64,
        t1::Float64,options::_ModelMesh1DOptions,caller::AbstractString)
    γ=_model_curve_point_evaluator(m,Int(curve),caller)
    return curve_length(γ;t0=t0,t1=t1,
        integration_precision=options.integration_precision*options.ctx_lc)
end

# On a straight Line the prepass is read only for its zero test, and it is
# the costliest step of meshing one: at least 129 samples, each a central
# difference of two exactly evaluated points. That integrand is the
# difference of an affine map at `t ± h` with `h = cbrt(eps)·span`, so it
# equals `2h·chord` up to one rounding error of the coordinates. When the
# chord is at least a millionth of the coordinate magnitude every sample
# keeps five significant digits, every speed is positive and the integral
# cannot be zero — the answer the zero test needs. Shorter, non-finite or
# extreme Lines keep the integral.
function _model_line_surely_has_length(m::GeoModel,curve::Integer,a::Int,b::Int,
                                       t0::Float64,t1::Float64)
    occ=get(m.curve_geometry,curve,nothing)
    if occ===nothing
        (t0==0.0 && t1==1.0) || return false
        first,last=m.points[a],m.points[b]
        chord=_model_point_distance(first,last)
        scale=max(abs(first[1]),abs(first[2]),abs(first[3]),
                  abs(last[1]),abs(last[2]),abs(last[3]))
        return isfinite(chord) && scale<1e100 && chord>1e-100 && chord>=1e-6*scale
    end
    (hasproperty(occ,:occ) && occ.occ===:line && hasproperty(occ,:origin) &&
     hasproperty(occ,:dir)) || return false
    return _model_occ_line_surely_has_length(occ.origin,occ.dir,
        Float64(occ.t0),Float64(occ.t1),t0,t1)
end

function _model_occ_line_surely_has_length(origin::NTuple{3,Float64},
        dir::NTuple{3,Float64},lower::Float64,upper::Float64,t0::Float64,
        t1::Float64)
    (t0==lower && t1==upper && t1>t0) || return false
    reach=max(abs(t0),abs(t1))
    chord=hypot(dir[1],dir[2],dir[3])*(t1-t0)
    scale=max(abs(origin[1])+abs(dir[1])*reach,abs(origin[2])+abs(dir[2])*reach,
              abs(origin[3])+abs(dir[3])*reach)
    return isfinite(chord) && scale<1e100 && chord>1e-100 && chord>=1e-6*scale
end
_model_occ_line_surely_has_length(origin,dir,lower,upper,t0,t1)=false

function _model_mesh_curve!(m::GeoModel,curve::Integer,
                            options::_ModelMesh1DOptions,
                            caller::AbstractString;_native_producer::Bool=false,
                            _force_native::Bool=false)
    record=get(m.discrete,(1,curve),nothing)
    if record!==nothing && !_model_discrete_curve_parametrized(record)
        return :keep   # `_discretization.empty()` upstream — elements kept
    end
    _model_curve_degenerate_kind(m,curve)==1 && return :keep
    if options.mesh_only_visible
        model_entity_visibility(m,1,curve)==0 && return :keep
    end
    if options.mesh_only_empty
        params=get(m.curve_params,curve,nothing)
        params!==nothing && !isempty(params) && return :keep
        # Discrete/attached element tables are the entity's stored `lines`
        # upstream — a record that still carries elements stays untouched.
        record!==nothing && !isempty(record.element_types) && return :keep
    end
    # `deMeshGEdge` runs before meshing — dropping stale params here keeps a
    # failed grade from leaving an old discretization behind.
    delete!(m.curve_params,curve)
    # `MeshExtrudedCurve` runs before the periodic master copy upstream.
    extrude=get(m.meshing.extrude,(1,curve),nothing)
    if extrude!==nothing && !isempty(extrude.layers)
        return _model_curve_extrude_params(m,curve,extrude,options,caller)
    end
    # Periodic slave: copy the master's stored parameters once it is DONE.
    # `_force_native` skips the deferred copy — a dependency cycle has no
    # resolvable member to wait on, so the cycle's seed meshes its own
    # grading and the ordinary copy converges the remaining members.
    constraint=_force_native ? nothing : get(m.periodic,(1,curve),nothing)
    if constraint!==nothing
        master=abs(constraint.master_entity)
        haskey(m.curves,master) || haskey(m.discrete,(1,master)) ||
            throw(ArgumentError(
                "$caller: Curve[$curve] periodic master $master is missing"))
        master_params=get(m.curve_params,master,nothing)
        if master_params===nothing && haskey(m.discrete,(1,master))
            master_params=_model_discrete_curve_params(
                m,master,m.discrete[(1,master)],caller)
        end
        master_params===nothing && return :pending
        return _model_curve_periodic_params(
            m,curve,master,master_params,constraint.reversed,caller)
    end
    record!==nothing &&
        return (Base.inferencebarrier(_model_discrete_curve_grade_params)(
            m,curve,record,options,caller))::Vector{Float64}
    a,b=m.curves[curve]
    # Upstream warns "Skipping curve with no begin or end point" at the
    # vertex-creation stage and leaves the curve PENDING (retried, never
    # DONE) when a vertex is missing.
    if !(haskey(m.points,a) && haskey(m.points,b))
        _model_mesh_warn(options,
            "Skipping curve $curve with no begin or end point")
        return :pending
    end
    kind=_curve_type(m,Int(curve))
    if kind===:line && a==b
        # A Line with coincident endpoints has no parametrization — upstream's
        # closed-`Line` shortcut evaluates `position(0.5)` to the vertex, so
        # `length=0` unconditionally and bounds stay the [0,1] line frame.
        t0,t1=0.0,1.0
        if options.tolerance_edge_length==0.0
            return Float64[t0,t1]
        end
        minimum=_model_minimum_curve_segments(m,curve,options,caller)
        return collect(range(t0,t1,length=minimum+1))
    end
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    spec=get(m.meshing.transfinite_curves,curve,nothing)
    deferred=false
    length=if spec!==nothing && kind===:line
        # The F_One prepass integrates a constant derivative on a Line. Only
        # its zero-length gate is consumed by this transfinite branch; the
        # prescribed law computes its own line length where needed. Avoid
        # rebuilding exact line evaluators for every integration sample.
        chord=_model_point_distance(m.points[a],m.points[b])
        isfinite(chord) || throw(ArgumentError(
            "$caller: Curve[$curve] has non-finite geometric length"))
        chord
    elseif kind===:line && _model_line_surely_has_length(m,curve,a,b,t0,t1)
        # Only the zero test below reads the prepass on such a Line; a
        # boundary-layer end, the one consumer of its value, integrates.
        deferred=true
        Inf
    else
        _model_curve_prepass_length(m,curve,t0,t1,options,caller)
    end
    if length==0.0
        if options.tolerance_edge_length==0.0
            # `!length && !toleranceEdgeLength` → N=1 upstream.
            return _model_curve_single_edge_params(m,curve,caller)
        end
        # With a positive edge-length tolerance upstream still integrates the
        # zero-length metric: `a=0` → `N = minimumMeshSegments + 1` nodes at
        # the collapsed position.
        minimum=_model_minimum_curve_segments(m,curve,options,caller)
        return collect(range(t0,t1,length=minimum+1))
    end
    # `addBoundaryLayerPoints` — `PointsList` end nodes grow a layer point
    # schedule along the endpoint chord and the ordinary discretization
    # fills only the reduced middle interval. Upstream runs this before any
    # grading (transfinite included: `meshGEdgeProcessing` keeps
    # `N = nbPointsTransfinite` over the reduced window), and upstream's
    # own "straight line" gate applies.
    bl_ends=_model_curve_bl_end_nodes(m,curve,a,b,caller)
    if bl_ends!==nothing
        kind===:line || throw(ArgumentError(
            "$caller: Boundary layer end point should lie on a straight " *
            "line (curve $curve)"))
        deferred && (length=_model_curve_prepass_length(m,curve,t0,t1,options,caller))
        return (Base.inferencebarrier(_model_curve_bl_grade_params)(
            m,curve,bl_ends[1],bl_ends[2],t0,t1,length,options,caller;
            transfinite=spec,_native_producer=_native_producer))::Union{Vector{Float64},_ModelNativeCurveGrade}
    end
    if spec!==nothing
        if _native_producer && spec.coef!=0.0 &&
                ((kind in (:circle,:ellipse,:tensor_bezier,:tensor_bspline) || kind in _SPLINE_CURVE_TYPES) ||
                 (kind===:line && spec.coef<0.0 &&
                  get(m.curve_geometry,curve,nothing)===nothing))
            return _model_native_curve_transfinite_params(m,Int(curve),spec,options,caller)
        end
        return _model_curve_transfinite_params(m,curve,t0,t1,spec,caller,options;_native_producer)
    end
    if _native_producer &&
            (kind in (:circle,:ellipse,:tensor_bezier,:tensor_bspline) || kind in _SPLINE_CURVE_TYPES)
        return (Base.inferencebarrier(_model_native_curve_grade_params)(m,Int(curve),options,caller;_birth_rows=true))::_ModelNativeCurveGrade
    end
    return (Base.inferencebarrier(_model_curve_grade_params)(m,curve,t0,t1,options,caller;_native_producer))::Union{Vector{Float64},_ModelNativeCurveGrade}
end

# A native grader returns its parameters with their birth rows; the stored
# discretization is the parameters. (`_ModelNativeCurveGrade` is defined
# after this file, so it is tested in the body, not dispatched on.)
_model_curve_grade_parameters(result)=
    result isa _ModelNativeCurveGrade ? result.parameters : result

# `Mesh1D` — every curve starts PENDING; periodic slaves and curve-extruded
# tops wait for their source, mirroring upstream's retry loop bounded by
# `Mesh.MaxRetries`. Curves still pending after the cap (periodic cycles)
# keep no stored mesh, matching upstream's silently-starved status.
function _model_mesh_curves!(m::GeoModel,options::_ModelMesh1DOptions,
                           caller::AbstractString;_native_producer::Bool=false)
    _model_require_point_mesh_geometry(m,caller)
    pending=Set{Int}(keys(m.curves))
    for (dim,tag) in keys(m.discrete)
        dim==1 && push!(pending,tag)
    end
    iter=0
    while !isempty(pending)
        before=length(pending)
        for curve in sort!(collect(pending))
            result=_model_mesh_curve!(m,curve,options,caller;_native_producer)
            result===:pending && continue
            result===:keep || (m.curve_params[curve]=_model_curve_grade_parameters(result))
            delete!(pending,curve)
        end
        isempty(pending) && break
        if length(pending)==before
            # A stalled pass whose remainder contains a periodic dependency
            # cycle can never resolve by copying — upstream's retry starves
            # it. Mesh one seed member natively per cycle so the ordinary
            # deferred copy converges the rest; Tessella publishes real
            # node pairs for the converged cycle (documented superset).
            seeds=_model_periodic_cycle_seeds(m,pending)
            for seed in seeds
                result=_model_mesh_curve!(m,seed,options,caller;
                                          _force_native=true,_native_producer)
                result===:pending && continue
                result===:keep || (m.curve_params[seed]=_model_curve_grade_parameters(result))
                delete!(pending,seed)
            end
            length(pending)<before && continue
        end
        iter+=1
        iter>options.max_retries && break
    end
    return nothing
end

# The `old < 1` arm of `GModel::mesh(ask>1)`: re-run `Mesh1D` when the stored
# 1-D state is incomplete — any native curve without stored parameters that
# is not a DONE-at-entry degenerate keep (`.geo Degenerated` or an OCC
# geometric collapse), or any non-parametrized discrete curve (upstream
# leaves it PENDING forever, so `meshDone1D` never holds).
function _model_mesh_needs_dim1(m::GeoModel)
    for curve in keys(m.curves)
        haskey(m.curve_params,curve) && continue
        _model_curve_degenerate_kind(m,curve)==1 && continue
        return true
    end
    for ((dim,tag),record) in _discrete_mesh_records_model(m)
        dim==1 || continue
        haskey(m.curve_params,tag) && continue
        _model_discrete_curve_parametrized(record) || return true
    end
    return false
end

# ── Parts for `_geo_merge_entity_meshes` ─────────────────────────────────────
function _model_require_point_mesh_geometry(m::GeoModel,caller::AbstractString)
    displaced=Set{Int}()
    for ((dim,tag),record) in m.meshing.attached
        dim==0 && haskey(m.points,tag) && !isempty(record.node_tags) || continue
        point=ntuple(axis->record.node_coords[axis,1],3)
        point==m.points[tag] || _model_native_curve_endpoint_matches(m,tag,record) ||
            push!(displaced,tag)
    end
    isempty(displaced) && return nothing
    for curve in sort!(collect(keys(m.curves)))
        for point in m.curves[curve]
            point in displaced || continue
            throw(ArgumentError("$caller: native Point[$point] has an attached " *
                "mesh vertex off its geometry and is incident to Curve[$curve]; " *
                "boundary meshing from displaced native vertices is not implemented"))
        end
    end
    for ((dim,tag),record) in _discrete_mesh_records_model(m)
        dim==1 || continue
        for (boundary_dim,point) in record.boundary
            boundary_dim==0 && abs(point) in displaced || continue
            throw(ArgumentError("$caller: native Point[$(abs(point))] has an " *
                "attached mesh vertex off its geometry and is incident to " *
                "Curve[$tag]; boundary meshing from displaced native " *
                "vertices is not implemented"))
        end
    end
    for (entity,embedded) in m.embeds, (dim,point) in embedded
        dim==0 && point in displaced || continue
        throw(ArgumentError("$caller: native Point[$point] has an attached " *
            "mesh vertex off its geometry and is embedded in entity $entity; " *
            "embedding displaced native vertices is not implemented"))
    end
    return nothing
end

# The current entity-part merger identifies vertices by entity and exact
# coordinates. Raw records can contain distinct tags at the same position,
# even for disconnected components of one curve. Reject that unresolved
# identity case before emitting a part rather than silently welding its nodes.
function _model_assert_raw_node_identity(record::DiscreteEntity,dim::Int,
                                          tag::Int,caller::AbstractString)
    seen=Dict{NTuple{3,UInt64},Int32}()
    for (node,node_tag) in enumerate(record.node_tags)
        key=ntuple(3) do axis
            coordinate=record.node_coords[axis,node]
            reinterpret(UInt64,coordinate==0.0 ? 0.0 : coordinate)
        end
        previous=get(seen,key,Int32(0))
        if previous!=0 && previous!=node_tag
            entity=dim==0 ? "Point" : "Curve"
            throw(ArgumentError("$caller: raw $entity[$tag] has distinct node " *
                "tags $previous and $node_tag at identical coordinates; " *
                "preserving coincident nodes within one entity is not implemented"))
        end
        seen[key]=node_tag
    end
    return nothing
end

# One `(0, point, Mesh)` part per model point — upstream `Mesh0D` classifies
# a mesh vertex on every model vertex, positioned at the vertex's own
# coordinates (curve parts snap their endpoints to it, mirroring upstream's
# shared `MVertex`).
function _model_mesh_part_node_entities(m::GeoModel,dim::Int,tag::Int,mesh,
                                         caller::AbstractString)
    owners=fill((dim,Int32(tag)),nnodes(mesh))
    dim==0 && return owners
    if dim==1
        record=get(m.discrete,(1,tag),get(m.meshing.attached,(1,tag),nothing))
        if haskey(m.curves,tag) &&
           (record===nothing || haskey(m.curve_params,tag))
            a,b=m.curves[tag]
            if !isempty(owners)
                owners[1]=(0,Int32(a))
                a!=b && (owners[end]=(0,Int32(b)))
            end
            return owners
        end
        record===nothing && throw(ArgumentError("$caller: unknown discrete curve $tag"))
        # MeshOnlyEmpty keeps raw node classification verbatim. Coincident
        # record nodes are not the model vertex's own mesh vertex upstream.
        if !haskey(m.curve_params,tag)
            _model_assert_raw_node_identity(record,1,tag,caller)
            return owners
        end
        endpoints=if haskey(m.curves,tag)
            unique!(collect(m.curves[tag]))
        else
            Int[abs(point) for (boundary_dim,point) in record.boundary if boundary_dim==0]
        end
        # Remeshed discrete curves use their boundary vertices, while the
        # stored record need not enumerate those vertices in curve order.
        degree=zeros(Int,nnodes(mesh))
        for cell in axes(mesh.segs,2),node in @view mesh.segs[:,cell]
            degree[node]+=1
        end
        for point in endpoints
            coordinates=if haskey(m.points,point)
                (m.points[point],)
            else
                point_record=get(m.discrete,(0,point),get(m.meshing.attached,(0,point),nothing))
                point_record===nothing ? () : Tuple(
                    ntuple(axis->point_record.node_coords[axis,node],3)
                    for node in axes(point_record.node_coords,2))
            end
            for node in eachindex(owners)
                (degree[node]==1 || length(endpoints)==1 && degree[node]>0) || continue
                p=ntuple(axis->mesh.coords[axis,node],3)
                any(==(p),coordinates) || continue
                owners[node]=(0,Int32(point))
            end
        end
        return owners
    end
    dim in (2,3) || throw(ArgumentError("$caller: invalid mesh part dimension $dim"))
    projected=(Base.inferencebarrier(model_to_mixed)(m,mesh,dim,tag))::MixedMesh
    data=projected.entity_data
    data!==nothing && length(data.node_entities)==nnodes(mesh) ||
        throw(ErrorException("$caller: mesh part projection changed the node set"))
    return copy(data.node_entities)
end

function _model_point_mesh_parts(m::GeoModel,caller::AbstractString;
                                 _mesh1d_options=nothing)
    _model_require_point_mesh_geometry(m,caller)
    # Pending boundary-layer point copies displace inside the pass before
    # any point part publishes a coordinate; the caller's producer options
    # keep the boundary-layer seed grading bitwise on the curve phase's own.
    _extrude_bl_prepare!(m,caller;_mesh1d_options=_mesh1d_options)
    parts=Tuple{Int,Int,Mesh}[]
    for (tag,point) in m.points
        record=get(m.meshing.attached,(0,tag),nothing)
        record!==nothing && !isempty(record.node_tags) && continue
        coords=Matrix{Float64}(undef,3,1)
        coords[1,1],coords[2,1],coords[3,1]=point
        push!(parts,(0,tag,Mesh(coords)))
    end
    # Discrete point entities keep their stored nodes (type-15 elements
    # upstream); the point-element MSH representation lands with the writer.
    for ((dim,tag),record) in _discrete_mesh_records_model(m)
        dim==0 || continue
        n=size(record.node_coords,2)
        n==0 && continue
        _model_assert_raw_node_identity(record,dim,tag,caller)
        push!(parts,(0,tag,Mesh(Matrix{Float64}(record.node_coords[:,1:n]))))
    end
    return parts
end

# The generatrix parameter behind the parameter `u` of a reversed top copy.
# The copy stores `t1 - s + u_min` for each generatrix node `s`; inverting that
# in floating point can land an ulp off `s`, and `copyMesh` places the node at
# the generatrix vertex itself (Gmsh: x = 0.4999999999986921 exactly where the
# inverted parameter gave 0.49999999999869216). So a stored node maps back to
# its own `s`; any other `u` (an inverse probe) takes the formula.
function _extrude_reversed_source_parameter(params,t1::Float64,u_min::Float64,u::Float64)
    guess=t1+u_min-u
    params isa AbstractVector{Float64} || return guess
    i=searchsortedfirst(params,guess)
    for j in max(firstindex(params),i-2):min(lastindex(params),i+2)
        s=params[j]
        t1-s+u_min==u && return s
    end
    return guess
end

# Evaluate a stored curve parameter for element emission. Every kind goes
# through `_periodic_curve_point` — the same affine evaluator the surface
# PSLG uses — so curve-part nodes deduplicate bitwise against the boundary
# nodes surface meshing generates (the merge keys on `reinterpret`ed
# coordinates). A periodic slave's curved part must emit `affine(master)`
# nodes, not the slave's native evaluation: the two differ by ulps on arcs
# and splines, and emitting both would leave unpaired near-duplicate nodes.
#
# Extruded curves are the exception: upstream places their mesh nodes at
# `ep->Extrude` transform evaluations, not on the curve's own geometry —
# a point-generatrix connector emits `extrudeMesh(GVertex)` (the source
# vertex swept to each level's `u`) and a top-copy chapeau emits
# `copyMesh(GEdge)` (each generatrix node swept to `u_top`). Evaluating the
# recorded spec keeps the curve's nodes bitwise equal to the positions the
# lateral surface and volume sweeps compute; a connector whose spline end
# vertex sits off the eval path (a twist `{{T},{axis},{P},a}` connector)
# keeps that vertex only as the curve's own endpoint, like upstream.
function _model_curve_part_point(m::GeoModel,curve::Integer,u::Float64,
                                 caller::AbstractString;_native_producer::Bool=false,
                                 _parameter_source=m.curve_params)
    src=get(m.meshing.extrude_sources,(1,Int(curve)),nothing)
    if src!==nothing
        params=get(m.meshing.extrude,(1,Int(curve)),nothing)
        spec=get(m.meshing.extrude_specs,(1,Int(curve)),nothing)
        # A standalone boundary-layer point generatrix resolves its sweep
        # direction lazily against the smooth-normal field — the same arm
        # `Mesh2DWithBoundaryLayers` runs on BoundaryLayerPoint copies.
        spec isa NamedTuple &&
            get(spec,:type,nothing)===:bl_point &&
            (_extrude_bl_prepare!(m,caller);
             spec=get(m.meshing.extrude_specs,(1,Int(curve)),nothing))
        if params!==nothing && !isempty(params.layers) && spec!==nothing
            if src[1]==0 && haskey(m.points,src[2])
                t0,t1=_model_curve_param_bounds(m,curve,caller)
                level=t1==t0 ? 0.0 : (u-t0)/(t1-t0)
                return _extrude_at(spec,m.points[src[2]],level,caller)
            elseif src[1]==1 && (haskey(m.curves,abs(src[2])) ||
                                 haskey(m.discrete,(1,abs(src[2]))))
                gen=abs(src[2])
                usrc=u
                if src[2]<0
                    _,t1=_model_curve_param_bounds(m,curve,caller)
                    u_min=_model_curve_param_bounds(m,gen,caller)[1]
                    usrc=_extrude_reversed_source_parameter(
                        get(_parameter_source,gen,nothing),t1,u_min,u)
                end
                # Inverse-parametrization probes iterate past the copy's own
                # bounds; a boundary-layer copy has no extrapolatable source
                # eval (its tops table is discrete), so the source parameter
                # clamps to the generatrix domain. Rigid copies keep their
                # ordinary extrapolation.
                spec isa NamedTuple &&
                    get(spec,:type,nothing)===:boundary_layer &&
                    (usrc=clamp(usrc,_model_curve_param_bounds(m,gen,caller)...))
                if spec isa NamedTuple &&
                   get(spec,:type,nothing)===:boundary_layer
                    p=_periodic_curve_point(m,gen,usrc,caller;
                        _native_producer,_parameter_source)
                    return _extrude_bl_row_eval(spec,p,usrc,caller)
                end
                u_top=_extrude_level_us(params)[end]
                return _extrude_at(spec,
                    _periodic_curve_point(m,gen,usrc,caller;_native_producer,_parameter_source),u_top,caller)
            end
        end
        # A `BOUNDARY_LAYER` copy whose spec is not resolved yet — the
        # chapeau generatrices of a 3-D boundary layer — is coincident with
        # its generatrix until `Mesh2DWithBoundaryLayers` displaces it;
        # evaluate the source record position like upstream's un-displaced
        # `boundaryLayerVertices` miss.
        if spec===nothing && src[1]==1 &&
            _curve_type(m,Int(curve))===:boundary_layer &&
            haskey(m.curves,abs(src[2]))
            gen=abs(src[2]);usrc=u
            if src[2]<0
                _,t1=_model_curve_param_bounds(m,curve,caller)
                u_min=_model_curve_param_bounds(m,gen,caller)[1]
                usrc=t1+u_min-u
            end
            return _periodic_curve_point(m,gen,usrc,caller;
                _native_producer,_parameter_source)
        end
    end
    return _periodic_curve_point(m,curve,u,caller;_native_producer,_parameter_source)
end

# Segment parts from the stored `curve_params` plus any discrete (1,*)
# records' line elements. Open-curve endpoints snap to the model points —
# upstream shares the vertex `MVertex`, so endpoint nodes must deduplicate
# bitwise against the `(0, point)` parts. Closed curves (`a==b`) connect
# their last node back to the first, like upstream's shared end vertex.
function _model_curve_mesh_parts(m::GeoModel,caller::AbstractString)
    _model_require_point_mesh_geometry(m,caller)
    parts=Tuple{Int,Int,Mesh}[]
    for (curve,params) in sort!(collect(m.curve_params))
        haskey(m.curves,curve) || continue
        a,b=m.curves[curve]
        closed=a==b
        us=Float64.(params)
        # Stored parameters can carry the duplicated closed endpoint
        # (transfinite and periodic copies span [t0,t1] inclusive); the
        # shared vertex is only stored once upstream.
        if closed && length(us)>1
            _,hi=_model_curve_param_bounds(m,curve,caller)
            us[end]>=hi && (us=us[1:end-1])
        end
        length(us)<(closed ? 1 : 2) && continue
        γ=u->_model_curve_part_point(m,curve,u,caller)
        coords=Matrix{Float64}(undef,3,length(us))
        for (i,u) in enumerate(us)
            p=γ(u)
            coords[1,i],coords[2,i],coords[3,i]=p
        end
        if closed
            # The shared vertex is the model vertex upstream — snap the
            # first node so it deduplicates bitwise with the (0, tag) part.
            haskey(m.points,a) &&
                (coords[:,1]=collect(m.points[a]))
        else
            haskey(m.points,a) &&
                (coords[:,1]=collect(m.points[a]))
            haskey(m.points,b) &&
                (coords[:,end]=collect(m.points[b]))
        end
        nseg=closed ? length(us) : length(us)-1
        nseg<1 && continue
        segs=Matrix{Int32}(undef,2,nseg)
        reversed=get(m.meshing.reverse,(1,curve),false)
        for i in 1:nseg
            j=closed ? mod1(i+1,length(us)) : i+1
            if reversed
                segs[1,i]=Int32(j); segs[2,i]=Int32(i)
            else
                segs[1,i]=Int32(i); segs[2,i]=Int32(j)
            end
        end
        tag=_model_projection_legacy_tag(
            _model_projection_physical_tags(m,1,curve))
        push!(parts,(1,curve,Mesh(coords;segs=segs,
                                 seg_tag=fill(Int32(tag),size(segs,2)))))
    end
    # Discrete (1,*) records: a parametrized record re-meshed this pass emits
    # its freshly graded discretization through the stored frames
    # (`discreteEdge::mesh` replaces the elements); a record without stored
    # parameters keeps its element table verbatim, like upstream's
    # `_discretization.empty()` early return. Native curves whose parts the
    # loop above already emitted are skipped here — their attached records
    # only surface elements when the curve kept no stored mesh
    # (`degenerate(1)`/`MeshOnlyEmpty` keeps upstream).
    for ((dim,tag),record) in _discrete_mesh_records_model(m)
        dim==1 || continue
        params=get(m.curve_params,tag,nothing)
        physical=_model_projection_legacy_tag(
            _model_projection_physical_tags(m,1,tag))
        if params!==nothing && !haskey(m.curves,tag)
            _,frames=_discrete_eval_setup(m,1,tag,caller)
            γ=u->_discrete_curve_point(frames,u,caller)
            us=Float64.(params)
            closed=!isempty(record.boundary) &&
                first(record.boundary)[1]==last(record.boundary)[1] &&
                abs(first(record.boundary)[2])==abs(last(record.boundary)[2])
            if closed && length(us)>1
                _,hi=_model_curve_param_bounds(m,tag,caller)
                us[end]>=hi && (us=us[1:end-1])
            end
            length(us)<(closed ? 1 : 2) && continue
            coords=Matrix{Float64}(undef,3,length(us))
            for (i,u) in enumerate(us)
                p=γ(u)
                coords[1,i],coords[2,i],coords[3,i]=p
            end
            nseg=closed ? length(us) : length(us)-1
            nseg<1 && continue
            segs=Matrix{Int32}(undef,2,nseg)
            for i in 1:nseg
                j=closed ? mod1(i+1,length(us)) : i+1
                segs[1,i]=Int32(i); segs[2,i]=Int32(j)
            end
            push!(parts,(1,tag,Mesh(coords;segs=segs,
                                   seg_tag=fill(physical,nseg))))
            continue
        end
        haskey(m.curves,tag) && haskey(m.curve_params,tag) && continue
        isempty(record.element_types) && continue
        _model_assert_raw_node_identity(record,dim,tag,caller)
        local_index=Dict{Int32,Int}(nt=>i for (i,nt) in
                                    enumerate(record.node_tags))
        segs=Matrix{Int32}(undef,2,0);seg_tag=Int32[]
        for (i,msh_type) in enumerate(record.element_types)
            msh_dimension(Int(msh_type))==1 || continue
            conn=record.element_nodes[i]
            length(conn)==2 || continue
            all(n->haskey(local_index,n),conn) || continue
            segs=hcat(segs,Int32[local_index[conn[1]],
                                 local_index[conn[2]]])
            push!(seg_tag,physical)
        end
        size(segs,2)>0 || continue
        push!(parts,(1,tag,Mesh(record.node_coords;segs=segs,
                               seg_tag=seg_tag)))
    end
    return parts
end

# ── `GModel::mesh` dim-1 entry ───────────────────────────────────────────────
# `Mesh0D` classifies a mesh vertex on every model vertex and `Mesh1D` fills
# `m.curve_params` through `meshGEdge`. Returns the `(dim, tag, Mesh)` parts
# the merge step consumes — upstream `Mesh 1` also deletes face/volume
# meshes, which the caller mirrors by replacing the stored merged mesh.
# `Mesh 0` is an upstream no-op and never reaches here.
function _model_mesh_dim01!(m::GeoModel,options::_ModelMesh1DOptions,
                          caller::AbstractString)
    _model_mesh_curves!(m,options,caller)
    parts=_model_point_mesh_parts(m,caller;_mesh1d_options=options)
    append!(parts,_model_curve_mesh_parts(m,caller))
    return parts
end

# Dim-0/dim-1 parts without re-grading — `Mesh 2`/`Mesh 3` reuse the stored
# discretizations (`meshDone1D` upstream), re-running `Mesh1D` only when a
# curve's parameters are missing (the `old < 1` arm). Grading is split from
# part emission so `_geo_mesh_model` can interleave surface meshing between
# them: upstream `meshGFace` writes refined boundary subdivisions back onto
# each `GEdge`'s mesh, so the emitted line elements must come from the
# post-surface `curve_params`, not the pre-refinement ones.
function _model_mesh_dim01_grade!(m::GeoModel,
                                  options::_ModelMesh1DOptions,
                                  caller::AbstractString)
    _model_mesh_needs_dim1(m) && _model_mesh_curves!(m,options,caller)
    return nothing
end

function _model_mesh_dim01_parts!(m::GeoModel,
                                options::_ModelMesh1DOptions,
                                caller::AbstractString)
    _model_mesh_dim01_grade!(m,options,caller)
    parts=_model_point_mesh_parts(m,caller;_mesh1d_options=options)
    append!(parts,_model_curve_mesh_parts(m,caller))
    return parts
end

# Edges incident to exactly one triangle are the domain boundary; their
# endpoints are the only nodes a boundary curve's chain can visit. Restricting
# `_curve_parameter_nodes` to them keeps an interior node that happens to lie
# collinear with a curve from corrupting the classification.
function _mesh_boundary_classification(mesh::Mesh)
    counts=Dict{NTuple{2,Int32},Int}()
    @inbounds for cell in axes(mesh.tris,2),(u,v) in ((1,2),(2,3),(3,1))
        a=mesh.tris[u,cell]; b=mesh.tris[v,cell]
        key=a<b ? (a,b) : (b,a)
        counts[key]=get(counts,key,0)+1
    end
    return _mesh_boundary_from_counts(mesh,counts)
end

# Mixed variant: quadrangle perimeter edges pair identically under the
# degree-1 boundary rule — recombination never touches boundary edges.
function _mesh_boundary_classification(mesh::MixedMesh)
    counts=Dict{NTuple{2,Int32},Int}()
    for block in mesh.blocks
        block isa ElementBlock || continue
        msh_dimension(block.msh)==2 || continue
        slots=_surface_cell_edge_slots(msh_num_nodes(block.msh))
        slots===nothing && continue
        @inbounds for cell in axes(block.nodes,2),(u,v) in slots
            a=block.nodes[u,cell]; b=block.nodes[v,cell]
            key=a<b ? (a,b) : (b,a)
            counts[key]=get(counts,key,0)+1
        end
    end
    return _mesh_boundary_from_counts(mesh,counts)
end

function _mesh_boundary_from_counts(mesh,counts)
    eligible=falses(nnodes(mesh))
    edges=Set{NTuple{2,Int32}}()
    for (key,n) in counts
        n==1 || continue
        push!(edges,key)
        eligible[key[1]]=true; eligible[key[2]]=true
    end
    return eligible,edges
end

# Upstream `meshGFace` stores the refined boundary subdivision back on each
# `GEdge`'s mesh — the emitted line elements then share the face's vertices
# exactly. Mirror that: recover the final (parameter,node) chain on every
# boundary curve, record it in `m.curve_params`, and snap the boundary nodes
# onto the analytic curve point — every sibling part evaluates the same
# `_periodic_curve_point` expression, so the merge deduplicates them
# bitwise. `Degenerated` (tooSmall) curves emit no elements upstream and are
# skipped, as are zero-length `a==b` lines, which have no boundary chain.
# Embedded curves classify over all triangle edges — their recovered
# constraint chain is interior — and get the same writeback.
function _model_surface_boundary_writeback!(m::GeoModel,t::Int,mesh,
                                            caller::AbstractString)
    # A periodic slave surface is a verbatim mapped copy of its master — its
    # boundary nodes are owned by the mapping — and a periodic master's
    # boundary discretization is shared with the slave's copy. Upstream
    # keeps the edge meshes on both sides in lockstep, so the whole surface
    # skips the per-surface writeback.
    haskey(m.periodic,(2,t)) && return mesh
    for constraint in values(m.periodic)
        constraint.dim==2 && Int(constraint.master_entity)==t && return mesh
    end
    boundary_curves=Set{Int}()
    for loop in m.surfaces[t],signed in m.loops[loop]
        push!(boundary_curves,abs(signed))
    end
    embedded_curves=Int[]
    for (edim,etag) in get(m.embeds,(2,t),NTuple{2,Int}[])
        edim==1 && push!(embedded_curves,etag)
    end
    isempty(boundary_curves) && isempty(embedded_curves) && return mesh
    eligible_nodes,eligible_edges=_mesh_boundary_classification(mesh)
    all_edges=_model_projection_triangle_edges(mesh)
    # Nodes lying on a periodic-constrained curve — including vertices shared
    # with an unconstrained neighbour — keep the positions the periodic copy/
    # snap produced (`affine(master)`); snapping them to the analytic curve
    # point would break the bitwise slave↔master correspondence.
    protected_nodes=falses(nnodes(mesh))
    # Vertices a sibling curve owns outright are excluded per curve — at a
    # boundary pinch the two sides' subdivision vertices sit inside the
    # audit's projection tolerance without sharing an edge.
    owned=_curve_owned_coordinates(
        m,Iterators.flatten((boundary_curves,embedded_curves)),caller)
    boundary_eligible(curve)=_curve_chain_eligible(
        mesh,eligible_nodes,owned,curve)
    all_eligible=trues(nnodes(mesh))
    for curve in sort!(collect(boundary_curves))
        _model_curve_periodic_involved(m,curve) || continue
        haskey(m.curves,curve) || continue
        a,b=m.curves[curve]
        a==b && continue
        entries=_model_curve_chain_entries(
            m,mesh,curve,boundary_eligible(curve),eligible_edges,caller)
        entries===nothing && continue
        for (_,node) in entries
            protected_nodes[node]=true
        end
    end
    for curve in sort!(collect(boundary_curves))
        _model_surface_curve_writeback!(
            m,curve,mesh,boundary_eligible(curve),eligible_edges,
            protected_nodes,caller)
    end
    for curve in sort!(embedded_curves)
        _model_surface_curve_writeback!(
            m,curve,mesh,
            _curve_chain_eligible(mesh,all_eligible,owned,curve),all_edges,
            protected_nodes,caller)
    end
    return mesh
end

# A curve participates in a dim-1 periodic relation as slave or master —
# upstream keeps both sides' edge meshes in lockstep, so the stored
# parameters and node positions must not diverge per-surface.
function _model_curve_periodic_involved(m::GeoModel,curve::Int)
    haskey(m.periodic,(1,curve)) && return true
    for constraint in values(m.periodic)
        constraint.dim==1 && Int(constraint.master_entity)==curve &&
            return true
    end
    return false
end

# Soft variant of `_curve_parameter_nodes`: returns `nothing` instead of
# throwing when the curve has no usable mesh-edge chain.
function _model_curve_chain_entries(m::GeoModel,mesh,curve::Int,
                                    eligible_nodes,eligible_edges,
                                    caller::AbstractString)
    try
        entries,_=_curve_parameter_nodes(
            m,mesh,curve,eligible_nodes,eligible_edges,0.0,caller)
        return entries
    catch
        return nothing
    end
end

# Return the original first matching stored index. The lower-bound predicate
# uses the same rounded subtraction as the membership check; forming
# `parameter - tolerance` can change which value lies on the tolerance edge.
# Caller-supplied unordered or nonfinite lists retain their linear semantics.
function _model_surface_curve_parameter_match(existing::Vector{Float64},
                                              parameter::Float64,
                                              tolerance::Float64,
                                              ordered::Bool)
    if ordered
        lower=firstindex(existing)
        upper=lastindex(existing)
        @inbounds while lower<=upper
            middle=lower+((upper-lower)>>>1)
            value=existing[middle]
            if value<parameter && abs(value-parameter)>tolerance
                lower=middle+1
            else
                upper=middle-1
            end
        end
        @inbounds if lower<=lastindex(existing) &&
                     abs(existing[lower]-parameter)<=tolerance
            return lower
        end
    else
        @inbounds for index in eachindex(existing)
            abs(existing[index]-parameter)<=tolerance && return index
        end
    end
    return 0
end

function _model_surface_curve_writeback!(m::GeoModel,curve::Int,mesh,
                                         eligible_nodes,eligible_edges,
                                         protected_nodes,
                                         caller::AbstractString)
    curve in m.meshing.degenerated && return nothing
    haskey(m.curves,curve) || return nothing
    a,b=m.curves[curve]
    a==b && return nothing
    _model_curve_periodic_involved(m,curve) && return nothing
    entries,parameter_tolerance=_curve_parameter_nodes(
        m,mesh,curve,eligible_nodes,eligible_edges,0.0,caller)
    # Inverse projection drifts a few ulps from the parameter the node was
    # created at; each face's writeback would ratchet the stored value and the
    # next face would emit a bitwise-different node — cracking the shared
    # boundary in a volume PLC. Snap recomputed parameters onto the stored
    # values so shared nodes keep bitwise-stable parameters; only genuinely
    # new subdivisions contribute new entries.
    bounds=_model_curve_param_bounds(m,curve,caller)
    existing=get(m.curve_params,curve,nothing)
    if existing!==nothing
        ordered=issorted(existing) && all(isfinite,existing)
        snapped=similar(entries)
        @inbounds for index in eachindex(entries)
            entry=entries[index]
            parameter=entry[1]
            match=_model_surface_curve_parameter_match(
                existing,parameter,parameter_tolerance,ordered)
            match==0 || (parameter=existing[match])
            # A stored value within endpoint tolerance still denotes the
            # endpoint — mapping an exact bound entry back onto bound−eps
            # would evaluate one ulp off the shared corner and crack the
            # boundary.
            parameter-bounds[1]<=parameter_tolerance &&
                (parameter=bounds[1])
            bounds[2]-parameter<=parameter_tolerance &&
                (parameter=bounds[2])
            snapped[index]=(parameter,entry[2])
        end
        entries=snapped
    end
    m.curve_params[curve]=Float64[entry[1] for entry in entries]
    @inbounds for (parameter,node) in entries
        protected_nodes[node] && continue
        # Endpoints carry the model points bitwise — evaluating one ulp off
        # would crack the boundary shared with the adjacent face, which
        # emits the corner's stored coordinates.
        point=parameter==bounds[1] ? m.points[a] :
              parameter==bounds[2] ? m.points[b] :
              _periodic_curve_point(m,curve,parameter,caller)
        mesh.coords[1,node]=point[1]
        mesh.coords[2,node]=point[2]
        mesh.coords[3,node]=point[3]
    end
    return nothing
end

function _model_mesh_transaction_copy(m::GeoModel,
        memory::IdDict{Any,Any}=IdDict{Any,Any}())
    original=m.meshing
    detached=ModelMeshingAttributes()
    memory[original]=detached
    for name in fieldnames(ModelMeshingAttributes)
        value=getfield(original,name)
        setfield!(detached,name,name===:size_callback ? value :
            Base.deepcopy_internal(value,memory))
    end
    return Base.deepcopy_internal(m,memory)
end
