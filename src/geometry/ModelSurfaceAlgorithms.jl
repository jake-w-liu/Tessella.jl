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
