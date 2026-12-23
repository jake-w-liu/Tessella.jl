# Physical plane coordinates for the native algorithms. The normal's dropped
# component is the best-conditioned projection selected by Model. Cholesky
# factors of the induced metric convert kept world axes to Euclidean lengths.
struct _SurfaceMetricFrame{P}
    plane::P
    identity::Bool
    alpha::Float64
    beta::Float64
    gamma::Float64
end

function _surface_metric_frame(plane)
    axes=plane.axes
    du=-plane.normal[axes[1]]/plane.normal[plane.k]
    dv=-plane.normal[axes[2]]/plane.normal[plane.k]
    alpha=hypot(1.0,du)
    beta=du*(dv/alpha)
    gamma=hypot(1.0,dv/alpha)
    return _SurfaceMetricFrame(plane,iszero(du) && iszero(dv),alpha,beta,gamma)
end

@inline function _surface_metric_point(frame::_SurfaceMetricFrame,u,v)
    frame.identity && return (u,v)
    plane=frame.plane
    x=u-plane.anchor[plane.axes[1]]
    y=v-plane.anchor[plane.axes[2]]
    return (frame.alpha*x+frame.beta*y,frame.gamma*y)
end

@inline function _surface_metric_unproject(frame::_SurfaceMetricFrame,x,y)
    frame.identity && return (x,y)
    plane=frame.plane
    v=y/frame.gamma
    u=(x-frame.beta*v)/frame.alpha
    return (u+plane.anchor[plane.axes[1]],v+plane.anchor[plane.axes[2]])
end

@inline function _surface_metric_lift(frame::_SurfaceMetricFrame,x,y)
    plane=frame.plane
    u,v=_surface_metric_unproject(frame,x,y)
    dropped=_plane_dropped_coordinate(plane,u,v)
    return ntuple(axis->axis==plane.k ? dropped :
        axis==plane.axes[1] ? u : v,3)
end

function _surface_metric_pslg(frame,xs,ys,canonical,caller,t)
    frame.identity && return (xs,ys,canonical)
    px=Vector{Float64}(undef,length(xs))
    py=Vector{Float64}(undef,length(ys))
    original=Dict{NTuple{2,Float64},NTuple{2,Float64}}()
    for node in eachindex(xs)
        x,y=_surface_metric_point(frame,xs[node],ys[node])
        (isfinite(x) && isfinite(y)) || throw(ArgumentError(
            "$caller: physical plane coordinates of Surface[$t] overflow"))
        key=_surface_size_key(x,y)
        source=_surface_size_key(xs[node],ys[node])
        haskey(original,key) && original[key]!=source && throw(ArgumentError(
            "$caller: distinct Surface[$t] vertices coincide at physical " *
            "plane Float64 resolution"))
        original[key]=source
        px[node]=x;py[node]=y
    end
    lifted=Dict{NTuple{2,Float64},NTuple{3,Float64}}()
    for (uv,point) in canonical
        x,y=_surface_metric_point(frame,uv...)
        key=_surface_size_key(x,y)
        haskey(lifted,key) && lifted[key]!=point && throw(ArgumentError(
            "$caller: distinct canonical vertices of Surface[$t] coincide " *
            "at physical plane Float64 resolution"))
        lifted[key]=point
    end
    return px,py,lifted
end

# This admission runs only for the ordinary surface mesher. TF, extrusion
# and periodic slave copies have already selected their own construction.
# `Mesh.Algorithm=2` (Auto) is Delaunay on planes and MeshAdapt on every other
# face, as in Gmsh 4.15.2.
function _normal_surface_mesh_algorithm(m::GeoModel,t::Int,caller)
    algorithm=_surface_mesh_algorithm(m,t)
    algorithm==2 && (algorithm=_surface_type(m,t)===:plane ? 5 : 1)
    algorithm in (1,3,5,6,7,8) || throw(ArgumentError(
        "$caller: mesh algorithm $algorithm on Surface[$t] is not " *
        "implemented by the ordinary native surface mesher; supported: " *
        "1 (MeshAdapt), 2 (Auto), 3 (initial only), 5 (Delaunay), " *
        "6 (Frontal-Delaunay), 7 (BAMG), 8 (Frontal-Delaunay for Quads)"))
    return algorithm
end

# Planar Delaunay and Frontal-Delaunay consume the scalar background
# size, including the scalar operator of an anisotropic field.
function _surface_algorithm_refine!(m,T,xs,ys,segs,markers,embedded,index,
                                     bgm_size,algorithm,t,caller)
    interior=Vector{Bool}(collect(classify_interior(T)))
    algorithm==3 && return interior
    embedded_ids=_surface_embedded_vertex_ids(embedded,index)
    sizes=_surface_vertex_sizes(T,xs,ys,segs,markers,embedded_ids;interior)
    vbgm=copy(sizes)
    embedded_vids=Int32[]
    if !isempty(embedded_ids)
        map=_pslg_vertex_map(T,xs,ys)
        loose=_pslg_default_size(xs,ys,caller,t)
        for pid in embedded_ids
            vid=map[_surface_size_key(xs[pid],ys[pid])]
            vbgm[vid]=bgm_size===nothing ? loose : bgm_size(xs[pid],ys[pid])
            push!(embedded_vids,vid)
        end
    end
    extend=_resolved_extend_from_boundary(m,2,t)
    return refine!(T;min_angle_deg=0,gmsh_insertion=true,
        gmsh_algorithm=algorithm==5 ? :delaunay : :frontal,
        gmsh_extend_boundary=extend>0 || extend==-2,
        vertex_sizes=sizes,vertex_bgm=vbgm,bgm_size=bgm_size,
        model_vertices=embedded_vids)
end

# `BGM_MeshSize(GFace, u, v, x, y, z)` with the parameters already known —
# `_ModelAlgorithmBackgroundSize` step for step, except that the curvature
# term reads `(u,v)` directly instead of inverting the world point (which is
# both the dominant cost and ambiguous on a periodic seam).
struct _OCCSurfaceParamBackgroundSize{G}
    model::GeoModel
    tag::Int
    geometry::G
    options::_ModelMesh1DOptions
    field::Union{Nothing,AbstractSizeField}
    caller::String
end

# The size is read by the metric of every cavity test, so its type decides
# whether the insertion kernel runs on unboxed numbers. The general
# evaluation reads the field and the size callback through untyped slots and
# its running value is boxed at every step (and with it every metric, radius
# and in-circle result downstream: about 150 heap objects per triangle on a
# sphere). Without a field, a callback or curvature sizing the raw size is
# the constant maximum and needs neither the surface point nor a box.
function (background::_OCCSurfaceParamBackgroundSize)(u,v)
    options=background.options
    if options.inner_field===nothing && background.field===nothing &&
            options.callback===nothing && !(options.from_curvature>0)
        return _occ_surface_bounded_size(background,GMSH_MAX_SIZE)
    end
    return Float64(_occ_surface_param_size(background,u,v))::Float64
end

# CTX::lc, Min/Max and the factor `BGM_MeshSize` applies to a raw size.
function _occ_surface_bounded_size(background::_OCCSurfaceParamBackgroundSize,
                                   raw::Float64)
    options=background.options
    value=raw<options.ctx_lc ? raw : options.ctx_lc
    value=max(value,options.lc_min)
    value=min(value,options.lc_max)
    if value<=0
        _model_mesh_error(options,
            "Wrong mesh element size lc = $value on entity (2,$(background.tag))")
        value=options.ctx_lc
    end
    return value*options.lc_factor
end

function _occ_surface_param_size(background::_OCCSurfaceParamBackgroundSize,u,v)
    options=background.options
    tag=background.tag
    x,y,z=_occ_surface_point(background.geometry,Float64(u),Float64(v))
    entity=(2,tag)
    value=if options.inner_field!==nothing
        field_value(options.inner_field,x,y,z,entity)
    elseif background.field!==nothing
        size_at(background.field,x,y,z,entity)
    else
        GMSH_MAX_SIZE
    end
    if options.from_curvature>0
        defined,cmax,cmin,_,_=_occ_surface_curvatures(background.geometry,
            Float64(u),Float64(v))
        curvature=defined ? max(abs(cmax),abs(cmin)) : 1e-12
        curvature>0 &&
            (value=min(value,2π/curvature/options.from_curvature))
    end
    options.callback===nothing || (value=_apply_size_callback(
        options.callback,2,tag,x,y,z,value,background.caller))
    value=value<options.ctx_lc ? value : options.ctx_lc
    value=max(value,options.lc_min)
    value=min(value,options.lc_max)
    if value<=0
        _model_mesh_error(options,
            "Wrong mesh element size lc = $value on entity (2,$tag)")
        value=options.ctx_lc
    end
    return value*options.lc_factor
end

# The patch Jacobian of a resolved evaluator, given its point at `(u,v)`:
# the differences `_ruled_surface_d1` takes, without asking that point again.
@inline function _ruled_jacobian(lift::F,here,u::Float64,v::Float64) where {F}
    return (_ruled_fd_d1(lift,here,u,v,1),_ruled_fd_d1(lift,here,u,v,2))
end

# The patch Jacobian: `d1` finite-difference columns of `_ruled_surface_point`.
@inline function _ruled_jacobian(m::GeoModel,t::Int,u::Float64,v::Float64,
                                 caller)
    return (_ruled_surface_d1(m,t,u,v,1,caller),
            _ruled_surface_d1(m,t,u,v,2,caller))
end

@inline function _ruled_metric_pullback(mm,du,dv)
    return (mm.m11*du[1]*du[1]+mm.m22*du[2]*du[2]+mm.m33*du[3]*du[3]+
            2*(mm.m12*du[1]*du[2]+mm.m13*du[1]*du[3]+mm.m23*du[2]*du[3]),
            mm.m11*du[1]*dv[1]+mm.m22*du[2]*dv[2]+mm.m33*du[3]*dv[3]+
            mm.m12*(du[1]*dv[2]+du[2]*dv[1])+mm.m13*(du[1]*dv[3]+du[3]*dv[1])+
            mm.m23*(du[2]*dv[3]+du[3]*dv[2]),
            mm.m11*dv[1]*dv[1]+mm.m22*dv[2]*dv[2]+mm.m33*dv[3]*dv[3]+
            2*(mm.m12*dv[1]*dv[2]+mm.m13*dv[1]*dv[3]+mm.m23*dv[2]*dv[3]))
end
