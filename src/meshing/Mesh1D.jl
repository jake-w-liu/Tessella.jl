# SPDX-FileCopyrightText: 1997-2025 C. Geuzaine, J.-F. Remacle
# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT AND GPL-2.0-or-later
# Contains Gmsh 4.15.2 adaptations: mesh/meshGEdge.cpp; filterPoints.
# Julia adaptation/changes: Tessella contributors, 2026; notices corrected 2026-11-14.
# Licenses apply to their respective portions; see LICENSES/README.md and NOTICES.md#gmsh.

"""
    Mesh1D

One-dimensional curve meshing under a size field. The default integration,
grading, point-count and close-point filtering policy follows Gmsh 4.15.2
`meshGEdge`: adaptive trapezoidal integration, scalar size smoothing for the
standard 2-D algorithm, and equal increments of the resulting primitive. An
explicitly supplied `nsample` selects a uniform integration grid while keeping
the same grading and count policy.

The curve is a callable `γ(t) -> (x,y,z)`. A callable `derivative(t)` can be
supplied for exact tangent evaluation; otherwise a bounded second-order finite
difference is used. `mesh_segment` always uses its exact constant tangent.
"""
module Mesh1D

using ..SizeField: AbstractSizeField, Metric3, size_at, metric_at,
                   _metric_displacement, _metric_endpoint_displacement,
                   _coordinate_midpoint

export mesh_curve, mesh_segment, curve_length, metric_length

const _GMSH_INTEGRATION_PRECISION = 1.0e-9
const _GMSH_MIN_INTEGRATION_DEPTH = 7
const _GMSH_MAX_INTEGRATION_DEPTH = 26
const _GMSH_SMOOTH_RATIO = 1.8
const _GMSH_SMOOTH_ITERATIONS = 2001
const _DEFAULT_MAX_INTEGRATION_POINTS = 1_000_000
const _DEFAULT_MAX_EDGES = 10_000_000

@inline function _pt3(p, caller::AbstractString="Mesh1D")
    n = try
        length(p)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: a point must be an indexable coordinate collection"))
    end
    n >= 2 || throw(ArgumentError("$caller: a point needs at least two coordinates"))
    raw = try
        (p[1], p[2], n >= 3 ? p[3] : 0.0)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: coordinates must be indexable: $(sprint(showerror, err))"))
    end
    any(value -> value isa Bool, raw) && throw(ArgumentError(
        "$caller: coordinates must not be Bool"))
    q = try
        (Float64(raw[1]), Float64(raw[2]), Float64(raw[3]))
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: coordinates must be real and Float64-convertible: $(sprint(showerror, err))"))
    end
    (isfinite(q[1]) && isfinite(q[2]) && isfinite(q[3])) ||
        throw(ArgumentError("$caller: coordinates are not finite: $q"))
    return q
end

@inline _dist3(a, b) = hypot(a[1] - b[1], a[2] - b[2], a[3] - b[3])

function _optional_positive_int(value, caller::AbstractString, name::AbstractString)
    value === nothing && return nothing
    value isa Bool && throw(ArgumentError(
        "$caller: $name must not be Bool"))
    value isa Integer || throw(ArgumentError(
        "$caller: $name must be nothing or a positive integer"))
    value > 0 || throw(ArgumentError("$caller: $name must be positive (got $value)"))
    value <= typemax(Int) || throw(ArgumentError(
        "$caller: $name exceeds the platform Int limit (got $value)"))
    return Int(value)
end

function _positive_int(value, caller::AbstractString, name::AbstractString)
    result = _optional_positive_int(value, caller, name)
    result === nothing && throw(ArgumentError("$caller: $name must be a positive integer"))
    return result
end

function _finite_positive(value::Real, caller::AbstractString, name::AbstractString)
    value isa Bool && throw(ArgumentError("$caller: $name must not be Bool"))
    result = try
        Float64(value)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: $name must be representable as Float64"))
    end
    (isfinite(result) && result > 0) || throw(ArgumentError(
        "$caller: $name must be finite and positive (got $value)"))
    return result
end

function _curve_args(t0::Real, t1::Real, nsample, caller::AbstractString)
    (t0 isa Bool || t1 isa Bool) && throw(ArgumentError(
        "$caller: t0 and t1 must not be Bool"))
    a = try
        Float64(t0)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: t0 must be representable as Float64"))
    end
    b = try
        Float64(t1)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: t1 must be representable as Float64"))
    end
    (isfinite(a) && isfinite(b)) || throw(ArgumentError(
        "$caller: t0 and t1 must be finite (got $t0, $t1)"))
    a < b || throw(ArgumentError("$caller: require t0 < t1 (got $a, $b)"))
    isfinite(b - a) || throw(ArgumentError(
        "$caller: parameter span t1-t0 overflowed Float64"))
    return a, b, _optional_positive_int(nsample, caller, "nsample")
end

function _integration_args(integration_precision::Real, max_integration_points,
                           min_integration_depth, max_integration_depth,
                           caller::AbstractString)
    precision = _finite_positive(integration_precision, caller,
                                 "integration_precision")
    maxpoints = _positive_int(max_integration_points, caller,
                              "max_integration_points")
    mindepth = _positive_int(min_integration_depth, caller,
                             "min_integration_depth")
    maxdepth = _positive_int(max_integration_depth, caller,
                             "max_integration_depth")
    mindepth <= maxdepth || throw(ArgumentError(
        "$caller: min_integration_depth must not exceed max_integration_depth"))
    # At greater depths adjacent Float64 parameters can no longer be guaranteed
    # distinct even on an ordinary O(1) interval.
    maxdepth <= 52 || throw(ArgumentError(
        "$caller: max_integration_depth must be at most 52"))
    return precision, maxpoints, mindepth, maxdepth
end

function _endpoint_vertex_entity(value, caller::AbstractString, which::AbstractString)
    value === nothing && return nothing
    (value isa Tuple && length(value) == 2 &&
     value[1] isa Integer && value[2] isa Integer) || throw(ArgumentError(
        "$caller: $which endpoint entity must be nothing or a (0, tag) integer tuple"))
    (value[1] isa Bool || value[2] isa Bool) && throw(ArgumentError(
        "$caller: $which endpoint entity values must not be Bool"))
    dim = try
        Int(value[1])
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError(
            "$caller: $which endpoint entity dimension is outside the platform Int range"))
    end
    tag = try
        Int(value[2])
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError(
            "$caller: $which endpoint entity tag is outside the platform Int range"))
    end
    dim == 0 || throw(ArgumentError(
        "$caller: $which endpoint entity must have dimension 0 (got $dim)"))
    tag > 0 || throw(ArgumentError(
        "$caller: $which endpoint entity tag must be positive (got $tag)"))
    return (dim, tag)
end

function _curve_entity(value, caller::AbstractString)
    value === nothing && return nothing
    (value isa Tuple && length(value) == 2 &&
     value[1] isa Integer && value[2] isa Integer) || throw(ArgumentError(
        "$caller: entity must be nothing or a (dimension, tag) integer tuple"))
    (value[1] isa Bool || value[2] isa Bool) && throw(ArgumentError(
        "$caller: entity values must not be Bool"))
    dimension = try
        Int(value[1])
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: entity dimension is outside the platform Int range"))
    end
    tag = try
        Int(value[2])
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: entity tag is outside the platform Int range"))
    end
    dimension in 0:3 || throw(ArgumentError(
        "$caller: entity dimension must be in 0:3 (got $dimension)"))
    tag > 0 || throw(ArgumentError(
        "$caller: entity tag must be positive (got $tag)"))
    return (dimension, tag)
end

function _endpoint_vertex_entities(value, caller::AbstractString)
    value === nothing && return (nothing, nothing)
    (value isa Tuple && length(value) == 2) || throw(ArgumentError(
        "$caller: endpoint_entities must be nothing or a (begin, end) tuple"))
    return (_endpoint_vertex_entity(value[1], caller, "begin"),
            _endpoint_vertex_entity(value[2], caller, "end"))
end

@inline function _checked_distance(a, b, caller::AbstractString)
    d = _dist3(a, b)
    isfinite(d) || throw(ArgumentError("$caller: sampled segment length is not finite"))
    return d
end

# Finite convex combinations can overflow in `x + t*(y-x)`, while
# `(1-t)*x + t*y` can lose the endpoint or a near-cancelling result. The fallback
# evaluates the exact Float64 inputs at high precision before the final Float64
# conversion.
@inline function _convex_coordinate(x::Float64, y::Float64, t::Float64)
    t == 0.0 && return x
    t == 1.0 && return y
    first = (1.0 - t) * x
    second = t * y
    value = first + second
    permanent = abs(first) + abs(second)
    if isfinite(value) && isfinite(permanent) &&
       (permanent == 0 || abs(value) > 32eps(Float64) * permanent)
        return value
    end
    return setprecision(BigFloat, 128) do
        Float64((1 - BigFloat(t)) * BigFloat(x) + BigFloat(t) * BigFloat(y))
    end
end

@inline function _parameter_at(t0::Float64, t1::Float64, index::Int, count::Int)
    index == 0 && return t0
    index == count && return t1
    return _convex_coordinate(t0, t1, index / count)
end

@inline function _half_product(a::Float64, b::Float64, caller::AbstractString)
    (a >= 0 && b >= 0 && isfinite(a) && isfinite(b)) || throw(ArgumentError(
        "$caller: trapezoidal integrand is not finite and nonnegative"))
    value = a >= b ? (a / 2) * b : a * (b / 2)
    isfinite(value) || throw(ArgumentError("$caller: trapezoidal integral overflowed Float64"))
    return value
end

@inline function _trapezoidal(a, b, caller::AbstractString)
    dt = b.t - a.t
    dt > 0 || throw(ArgumentError("$caller: integration parameters are not increasing"))
    value = _half_product(dt, a.lc, caller) + _half_product(dt, b.lc, caller)
    isfinite(value) || throw(ArgumentError("$caller: trapezoidal integral overflowed Float64"))
    return value
end

function _numeric_tangent(γ, point, t::Float64, t0::Float64, t1::Float64,
                          caller::AbstractString)
    span = t1 - t0
    h = cbrt(eps(Float64)) * span
    if !(h > 0) || t + h == t || t - h == t
        left = _pt3(γ(t0), caller)
        right = _pt3(γ(t1), caller)
        return ((right[1] - left[1]) / span,
                (right[2] - left[2]) / span,
                (right[3] - left[3]) / span)
    end
    if t - h >= t0 && t + h <= t1
        left = _pt3(γ(t - h), caller)
        right = _pt3(γ(t + h), caller)
        width = 2h
        tangent = ((right[1] - left[1]) / width,
                   (right[2] - left[2]) / width,
                   (right[3] - left[3]) / width)
    elseif t + 2h <= t1
        p1 = _pt3(γ(t + h), caller)
        p2 = _pt3(γ(t + 2h), caller)
        width = 2h
        tangent = ((4 * (p1[1] - point[1]) - (p2[1] - point[1])) / width,
                   (4 * (p1[2] - point[2]) - (p2[2] - point[2])) / width,
                   (4 * (p1[3] - point[3]) - (p2[3] - point[3])) / width)
    elseif t - 2h >= t0
        p1 = _pt3(γ(t - h), caller)
        p2 = _pt3(γ(t - 2h), caller)
        width = 2h
        tangent = ((4 * (point[1] - p1[1]) - (point[1] - p2[1])) / width,
                   (4 * (point[2] - p1[2]) - (point[2] - p2[2])) / width,
                   (4 * (point[3] - p1[3]) - (point[3] - p2[3])) / width)
    else
        left_t = max(t0, t - h)
        right_t = min(t1, t + h)
        left_t < right_t || throw(ArgumentError(
            "$caller: cannot form distinct parameters for numerical differentiation"))
        left = _pt3(γ(left_t), caller)
        right = _pt3(γ(right_t), caller)
        width = right_t - left_t
        tangent = ((right[1] - left[1]) / width,
                   (right[2] - left[2]) / width,
                   (right[3] - left[3]) / width)
    end
    (isfinite(tangent[1]) && isfinite(tangent[2]) && isfinite(tangent[3])) ||
        throw(ArgumentError(
        "$caller: numerical curve derivative is not finite at parameter $t"))
    if tangent[1] == 0 && tangent[2] == 0 && tangent[3] == 0
        # Local coordinate differences can underflow even when the derivative
        # is representable (e.g. γ(t)=1e-320*t). Use the full secant only when
        # it contains information that the local stencil lost.
        first_point = _pt3(γ(t0), caller)
        last_point = _pt3(γ(t1), caller)
        if first_point != last_point
            tangent = ((last_point[1] - first_point[1]) / span,
                       (last_point[2] - first_point[2]) / span,
                       (last_point[3] - first_point[3]) / span)
            (isfinite(tangent[1]) && isfinite(tangent[2]) &&
             isfinite(tangent[3])) || throw(ArgumentError(
                "$caller: fallback curve derivative is not finite at parameter $t"))
        end
    end
    return tangent
end

function _curve_tangent(γ, derivative, point, t::Float64, t0::Float64,
                        t1::Float64, caller::AbstractString)
    tangent = derivative === nothing ?
        _numeric_tangent(γ, point, t, t0, t1, caller) :
        _pt3(derivative(t), caller)
    (isfinite(tangent[1]) && isfinite(tangent[2]) && isfinite(tangent[3])) ||
        throw(ArgumentError(
        "$caller: curve derivative is not finite at parameter $t"))
    return tangent
end

struct _IntegrationPoint
    t::Float64
    lc::Float64
    p::Float64
    xp::Float64
    h::Float64
end

@inline _with_primitive(point::_IntegrationPoint, primitive::Float64) =
    _IntegrationPoint(point.t, point.lc, primitive, point.xp, point.h)

@inline _with_size(point::_IntegrationPoint, size::Float64, lc::Float64) =
    _IntegrationPoint(point.t, lc, point.p, point.xp, size)

function _length_point(γ, derivative, t::Float64, t0::Float64, t1::Float64,
                       caller::AbstractString)
    point = _pt3(γ(t), caller)
    tangent = _curve_tangent(γ, derivative, point, t, t0, t1, caller)
    speed = hypot(tangent[1], tangent[2], tangent[3])
    isfinite(speed) || throw(ArgumentError("$caller: curve speed overflowed Float64"))
    return _IntegrationPoint(t, speed, 0.0, speed, 1.0)
end

# Evaluate a parametric size callback `u -> lc` (Gmsh's `F_Lc`-style curve
# term): the value must be a positive finite size for `speed/h` to stay
# representable.
function _size_function_at(size_function, t::Float64,
                           caller::AbstractString)
    value = size_function(t)
    (value isa Real && isfinite(value) && value > 0) || throw(ArgumentError(
        "$caller: size_function must return a positive finite size at " *
        "parameter $t (got $value)"))
    return Float64(value)
end

function _metric_point(γ, derivative, field::AbstractSizeField, t::Float64,
                       t0::Float64, t1::Float64, curve_entity, begin_entity,
                       end_entity, at_begin::Bool, at_end::Bool,
                       anisotropic_metric::Bool, size_function,
                       metric_function, caller::AbstractString)
    point = _pt3(γ(t), caller)
    tangent = _curve_tangent(γ, derivative, point, t, t0, t1, caller)
    speed = hypot(tangent[1], tangent[2], tangent[3])
    isfinite(speed) || throw(ArgumentError("$caller: curve speed overflowed Float64"))

    if anisotropic_metric
        context = at_begin && begin_entity !== nothing ? begin_entity :
                  at_end && end_entity !== nothing ? end_entity : curve_entity
        # `metric_function(t, point, context)` supplies a parameter-aware
        # metric (the model's `BGM_MeshMetric(ge,U,...)` needs `U`); the plain
        # `metric_at` channel covers fields whose metric is positional only.
        metric = metric_function === nothing ?
            metric_at(field, point[1], point[2], point[3], context) :
            metric_function(t, point, context)
        metric isa Metric3 || throw(ArgumentError(
            "$caller: metric_at must return Metric3"))
        lc = _metric_displacement(metric, tangent[1], tangent[2], tangent[3], caller)
        return _IntegrationPoint(t, lc, 0.0, speed, 1.0)
    end

    h = size_function === nothing ?
        size_at(field, point[1], point[2], point[3], curve_entity) :
        _size_function_at(size_function, t, caller)
    at_begin && begin_entity !== nothing &&
        (h = min(h, size_at(field, point[1], point[2], point[3], begin_entity)))
    at_end && end_entity !== nothing &&
        (h = min(h, size_at(field, point[1], point[2], point[3], end_entity)))
    lc = speed == 0 ? 0.0 : speed / h
    isfinite(lc) || throw(ArgumentError(
        "$caller: scalar metric integrand overflowed Float64 at parameter $t"))
    return _IntegrationPoint(t, lc, 0.0, speed, h)
end

function _push_point!(points::AbstractVector{_IntegrationPoint}, point::_IntegrationPoint,
                      maxpoints::Int, caller::AbstractString)
    length(points) < maxpoints || throw(ArgumentError(
        "$caller: adaptive integration exceeded max_integration_points=$maxpoints"))
    push!(points, point)
    return nothing
end

function _recursive_integration!(points::AbstractVector{_IntegrationPoint}, from,
                                 to, evaluate, precision::Float64,
                                 mindepth::Int, maxdepth::Int, maxpoints::Int,
                                 depth::Int, caller::AbstractString)
    midpoint_t = _convex_coordinate(from.t, to.t, 0.5)
    (from.t < midpoint_t < to.t) || throw(ArgumentError(
        "$caller: adaptive integration cannot refine the Float64 parameter interval further"))
    midpoint = evaluate(midpoint_t, false, false)
    coarse = _trapezoidal(from, to, caller)
    left = _trapezoidal(from, midpoint, caller)
    right = _trapezoidal(midpoint, to, caller)
    fine = left + right
    isfinite(fine) || throw(ArgumentError("$caller: adaptive integral overflowed Float64"))
    error_estimate = abs(coarse - fine)

    if (error_estimate < precision && depth >= mindepth) || depth >= maxdepth
        previous = points[end].p
        midpoint_primitive = previous + left
        isfinite(midpoint_primitive) || throw(ArgumentError(
            "$caller: accumulated integral overflowed Float64"))
        midpoint = _with_primitive(midpoint, midpoint_primitive)
        _push_point!(points, midpoint, maxpoints, caller)
        to_primitive = midpoint.p + right
        isfinite(to_primitive) || throw(ArgumentError(
            "$caller: accumulated integral overflowed Float64"))
        to = _with_primitive(to, to_primitive)
        _push_point!(points, to, maxpoints, caller)
        return nothing
    end

    _recursive_integration!(points, from, midpoint, evaluate, precision,
                            mindepth, maxdepth, maxpoints, depth + 1, caller)
    _recursive_integration!(points, midpoint, to, evaluate, precision,
                            mindepth, maxdepth, maxpoints, depth + 1, caller)
    return nothing
end

function _adaptive_points(evaluate, t0::Float64, t1::Float64,
                          precision::Float64, maxpoints::Int,
                          mindepth::Int, maxdepth::Int,
                          caller::AbstractString;_point_store=nothing)
    maxpoints >= 3 || throw(ArgumentError(
        "$caller: max_integration_points must be at least 3"))
    from = evaluate(t0, true, false)
    to = evaluate(t1, false, true)
    points = _point_store===nothing ? _IntegrationPoint[] : _point_store
    points isa AbstractVector{_IntegrationPoint} && isempty(points) || throw(ArgumentError(
        "$caller: adaptive point storage must be an empty IntegrationPoint vector"))
    _point_store===nothing && sizehint!(points, min(maxpoints, 257))
    push!(points, from)
    _recursive_integration!(points, from, to, evaluate, precision, mindepth,
                            maxdepth, maxpoints, 1, caller)
    return points
end

function _uniform_points(evaluate, t0::Float64, t1::Float64, nsample::Int,
                         caller::AbstractString)
    nsample <= typemax(Int) - 1 || throw(ArgumentError(
        "$caller: nsample exceeds the allocatable vector length"))
    points = Vector{_IntegrationPoint}(undef, nsample + 1)
    points[1] = evaluate(t0, true, false)
    @inbounds for i in 1:nsample
        t = _parameter_at(t0, t1, i, nsample)
        current = evaluate(t, false, i == nsample)
        increment = _trapezoidal(points[i], current, caller)
        primitive = points[i].p + increment
        isfinite(primitive) || throw(ArgumentError(
            "$caller: accumulated integral overflowed Float64"))
        points[i + 1] = _with_primitive(current, primitive)
    end
    return points
end

function _integration_points(evaluate, t0::Float64, t1::Float64, nsample,
                             precision::Float64, maxpoints::Int,
                             mindepth::Int, maxdepth::Int,
                             caller::AbstractString;_point_store=nothing)
    _check_integration_capacity(nsample, maxpoints, caller)
    nsample === nothing && return _adaptive_points(
        evaluate, t0, t1, precision, maxpoints, mindepth, maxdepth, caller;_point_store)
    return _uniform_points(evaluate, t0, t1, nsample, caller)
end

function _check_integration_capacity(nsample, maxpoints::Int,
                                     caller::AbstractString)
    if nsample === nothing
        maxpoints >= 3 || throw(ArgumentError(
            "$caller: max_integration_points must be at least 3"))
        return nothing
    end
    nsample <= typemax(Int) - 1 || throw(ArgumentError(
        "$caller: nsample exceeds the allocatable vector length"))
    required = nsample + 1
    required <= maxpoints || throw(ArgumentError(
        "$caller: nsample=$nsample requires $required integration points, exceeding max_integration_points=$maxpoints"))
    return nothing
end

@inline function _point_size(point::_IntegrationPoint)
    point.xp == 0 && return point.h
    value = point.xp / point.lc
    (isfinite(value) && value > 0) || return point.h
    return value
end

function _recompute_primitive!(points::AbstractVector{_IntegrationPoint},
                               caller::AbstractString)
    points[1] = _with_primitive(points[1], 0.0)
    @inbounds for i in 2:length(points)
        primitive = points[i - 1].p +
                    _trapezoidal(points[i - 1], points[i], caller)
        isfinite(primitive) || throw(ArgumentError(
            "$caller: accumulated smoothed integral overflowed Float64"))
        points[i] = _with_primitive(points[i], primitive)
    end
    return points[end].p
end

function _smooth_primitive!(points::AbstractVector{_IntegrationPoint}, ratio::Float64,
                            iterations::Int, caller::AbstractString)
    alpha_minus_one = sqrt(ratio) - 1

    for _ in 1:iterations
        changed = false
        @inbounds for i in 2:length(points)
            previous = points[i - 1]
            current = points[i]
            hprevious = _point_size(previous)
            hcurrent = _point_size(current)
            dt = current.t - previous.t
            limit = dt * alpha_minus_one * current.xp
            if hcurrent - hprevious > limit * 1.01
                hnew = hprevious + limit
                (isfinite(hnew) && hnew > 0) || throw(ArgumentError(
                    "$caller: scalar size smoothing produced an invalid size"))
                lcnew = current.xp == 0 ? 0.0 : current.xp / hnew
                isfinite(lcnew) || throw(ArgumentError(
                    "$caller: smoothed metric integrand overflowed Float64"))
                points[i] = _with_size(current, hnew, lcnew)
                changed = true
            end
        end

        # The backward sweep tests the slope at the earlier point but, as in
        # meshGEdge.cpp, grows the size from the later one by its own speed.
        @inbounds for i in length(points):-1:2
            previous = points[i - 1]
            current = points[i]
            hprevious = _point_size(previous)
            hcurrent = _point_size(current)
            dt = current.t - previous.t
            limit = dt * alpha_minus_one * previous.xp
            if hprevious - hcurrent > limit * 1.01
                hnew = hcurrent + dt * alpha_minus_one * current.xp
                (isfinite(hnew) && hnew > 0) || throw(ArgumentError(
                    "$caller: scalar size smoothing produced an invalid size"))
                lcnew = previous.xp == 0 ? 0.0 : previous.xp / hnew
                isfinite(lcnew) || throw(ArgumentError(
                    "$caller: smoothed metric integrand overflowed Float64"))
                points[i - 1] = _with_size(previous, hnew, lcnew)
                changed = true
            end
        end
        changed || break
    end
    return _recompute_primitive!(points, caller)
end

function _smoothing_args(smooth_ratio, max_iterations,
                         anisotropic_metric::Bool, caller::AbstractString)
    (anisotropic_metric || smooth_ratio === nothing) && return nothing, nothing
    smooth_ratio isa Real || throw(ArgumentError(
        "$caller: smooth_ratio must be nothing or a real number"))
    ratio = _finite_positive(smooth_ratio, caller, "smooth_ratio")
    ratio >= 1 || throw(ArgumentError(
        "$caller: smooth_ratio must be at least 1 (got $smooth_ratio)"))
    iterations = _positive_int(max_iterations, caller, "max_smoothing_iterations")
    return ratio, iterations
end

function _metric_points(γ, field::AbstractSizeField, derivative,
                        t0::Float64, t1::Float64, nsample, curve_entity,
                        begin_entity, end_entity, anisotropic_metric::Bool,
                        size_function, metric_function, precision::Float64,
                        maxpoints::Int, mindepth::Int, maxdepth::Int,
                        smooth_ratio, smoothing_iterations,
                        caller::AbstractString;_point_store=nothing)
    evaluate(t, at_begin, at_end) = _metric_point(
        γ, derivative, field, t, t0, t1, curve_entity, begin_entity,
        end_entity, at_begin, at_end, anisotropic_metric, size_function,
        metric_function, caller)
    points = _integration_points(evaluate, t0, t1, nsample, precision,
                                 maxpoints, mindepth, maxdepth, caller;_point_store)
    if smooth_ratio !== nothing
        _smooth_primitive!(points, smooth_ratio, smoothing_iterations, caller)
    end
    return points
end

"""
    curve_length(γ; t0=0, t1=1, nsample=nothing, derivative=nothing,
                 integration_precision=1e-9,
                 max_integration_points=1_000_000) -> Float64

Euclidean arc length of `γ`. By default the speed is integrated with Gmsh's
adaptive trapezoidal rule (minimum depth 7, maximum depth 26). Passing an integer
`nsample` uses that many uniform trapezoids, preserving the explicit fixed-grid
mode of earlier Tessella releases. Supply `derivative(t)` when exact tangents are
available; otherwise a bounded second-order finite difference is used.
"""
function curve_length(γ; t0::Real=0.0, t1::Real=1.0, nsample=nothing,
                      derivative=nothing,
                      integration_precision::Real=_GMSH_INTEGRATION_PRECISION,
                      max_integration_points=_DEFAULT_MAX_INTEGRATION_POINTS,
                      min_integration_depth=_GMSH_MIN_INTEGRATION_DEPTH,
                      max_integration_depth=_GMSH_MAX_INTEGRATION_DEPTH)
    t0, t1, nsample = _curve_args(t0, t1, nsample, "curve_length")
    precision, maxpoints, mindepth, maxdepth = _integration_args(
        integration_precision, max_integration_points, min_integration_depth,
        max_integration_depth, "curve_length")
    if nsample !== nothing
        nsample <= typemax(Int) - 1 || throw(ArgumentError(
            "curve_length: nsample exceeds the platform Int limit"))
        nsample + 1 <= maxpoints || throw(ArgumentError(
            "curve_length: nsample=$nsample exceeds the max_integration_points=$maxpoints work bound"))
        # Retain the exact polyline meaning of the public fixed-grid mode.
        previous = _pt3(γ(t0), "curve_length curve")
        total = 0.0
        @inbounds for i in 1:nsample
            t = _parameter_at(t0, t1, i, nsample)
            point = _pt3(γ(t), "curve_length curve")
            total += _checked_distance(previous, point, "curve_length")
            isfinite(total) || throw(ArgumentError(
                "curve_length: accumulated length overflowed Float64"))
            previous = point
        end
        return total
    end
    evaluate(t, _, _) = _length_point(
        γ, derivative, t, t0, t1, "curve_length")
    points = _adaptive_points(evaluate, t0, t1, precision, maxpoints,
                              mindepth, maxdepth, "curve_length")
    return points[end].p
end

"""
    metric_length(γ, field; t0=0, t1=1, nsample=nothing, entity=nothing,
                  endpoint_entities=nothing, anisotropic_metric=false,
                  derivative=nothing, smooth_ratio=1.8) -> Float64

Return Gmsh's integrated edge-count primitive. The scalar policy computes
`|γ′|/h` and applies `smoothPrimitive` with `smooth_ratio=1.8`. Set
`smooth_ratio=nothing` to inspect the unsmoothed integral. With
`anisotropic_metric=true`, the integrand is `√(γ′ᵀMγ′)` and smoothing is not
applied, matching Gmsh's BAMG (`Mesh.Algorithm=7`) edge policy.

`entity` classifies the curve. `endpoint_entities=(begin,end)` accepts point
contexts `(0,tag)` or `nothing`. Scalar endpoint sizes are intersected with the
curve size; anisotropic endpoints replace the curve metric, as in Gmsh 4.15.2.
"""
function metric_length(γ, field::AbstractSizeField; t0::Real=0.0,
                       t1::Real=1.0, nsample=nothing, entity=nothing,
                       endpoint_entities=nothing,
                       anisotropic_metric::Bool=false, derivative=nothing,
                       integration_precision::Real=_GMSH_INTEGRATION_PRECISION,
                       max_integration_points=_DEFAULT_MAX_INTEGRATION_POINTS,
                       min_integration_depth=_GMSH_MIN_INTEGRATION_DEPTH,
                       max_integration_depth=_GMSH_MAX_INTEGRATION_DEPTH,
                       smooth_ratio=_GMSH_SMOOTH_RATIO,
                       max_smoothing_iterations=_GMSH_SMOOTH_ITERATIONS)
    t0, t1, nsample = _curve_args(t0, t1, nsample, "metric_length")
    curve_entity = _curve_entity(entity, "metric_length")
    begin_entity, end_entity =
        _endpoint_vertex_entities(endpoint_entities, "metric_length")
    precision, maxpoints, mindepth, maxdepth = _integration_args(
        integration_precision, max_integration_points, min_integration_depth,
        max_integration_depth, "metric_length")
    _check_integration_capacity(nsample, maxpoints, "metric_length")
    ratio, smoothing_iterations = _smoothing_args(
        smooth_ratio, max_smoothing_iterations, anisotropic_metric,
        "metric_length")
    points = _metric_points(
        γ, field, derivative, t0, t1, nsample, curve_entity, begin_entity,
        end_entity, anisotropic_metric, nothing, nothing, precision,
        maxpoints, mindepth, maxdepth, ratio, smoothing_iterations,
        "metric_length")
    return points[end].p
end

function _edge_limits(minimum_segments, max_edges, closed::Bool,
                      caller::AbstractString)
    minimum = minimum_segments === nothing ? (closed ? 3 : 1) :
              _positive_int(minimum_segments, caller, "minimum_segments")
    maximum = _positive_int(max_edges, caller, "max_edges")
    minimum <= maximum || throw(ArgumentError(
        "$caller: minimum_segments=$minimum exceeds max_edges=$maximum"))
    return minimum, maximum
end

function _gmsh_edge_count(metric_total::Float64, minimum::Int,
                          maximum::Int, caller::AbstractString)
    metric_total >= 0 || throw(ArgumentError(
        "$caller: integrated metric length is negative"))
    count_value = metric_total + 1.99
    (isfinite(count_value) &&
     count_value <= prevfloat(Float64(typemax(Int)))) ||
        throw(ArgumentError(
            "$caller: requested edge count exceeds the platform Int limit; use a larger size field"))
    # meshGEdge uses N = int(a + 1.99), with N counting both endpoints. A curve much
    # shorter than its size, such as a tiny arc, is one segment.
    nedge = max(1, minimum, trunc(Int, count_value) - 1)
    nedge <= maximum || throw(ArgumentError(
        "$caller: requested $nedge edges exceeds max_edges=$maximum"))
    return nedge
end

@inline function _invert_primitive(points::AbstractVector{_IntegrationPoint},
                                   target::Float64)
    target <= points[1].p && return points[1].t
    target >= points[end].p && return points[end].t
    lo = 1
    hi = length(points)
    while hi - lo > 1
        mid = (lo + hi) >>> 1
        points[mid].p <= target ? (lo = mid) : (hi = mid)
    end
    p0 = points[lo].p
    p1 = points[hi].p
    weight = p1 == p0 ? 0.0 : clamp((target - p0) / (p1 - p0), 0.0, 1.0)
    return _convex_coordinate(points[lo].t, points[hi].t, weight)
end

function _check_closed_curve(γ, t0::Float64, t1::Float64)
    first_point = _pt3(γ(t0), "mesh_curve curve")
    last_point = _pt3(γ(t1), "mesh_curve curve")
    closure = _checked_distance(first_point, last_point, "mesh_curve")
    closure == 0 && return nothing
    scale = closure
    for fraction in (0.25, 0.5, 0.75)
        parameter = _convex_coordinate(t0, t1, fraction)
        sample = _pt3(γ(parameter), "mesh_curve curve")
        scale = max(scale, _checked_distance(first_point, sample, "mesh_curve"))
    end
    closure <= 64eps(Float64) * scale || throw(ArgumentError(
        "mesh_curve: closed=true requires γ(t0) == γ(t1) within floating-point tolerance (gap $closure)"))
    return nothing
end

# Port of meshGEdge.cpp filterPoints for the standard (non-BAMG) algorithm.
# Interior vertices closer than 0.3 times the curve size (evaluated at the
# midpoint of the retained-neighbor interval, like `F_LcB`) are collected as
# `(lc/d, index)` candidates, sorted ascending by ratio, and the first `last`
# are removed — under `force_odd` (recombination odd-node forcing) `last` is
# truncated to an even count, and the removal only proceeds when the geometry
# minimum is preserved.
function _filter_close_points!(points::Vector{NTuple{3,Float64}},
                               parameters::Vector{Float64}, γ,
                               field::AbstractSizeField, curve_entity,
                               minimum_segments::Int, closed::Bool,
                               force_odd::Bool, size_function,
                               caller::AbstractString;row_map=nothing)
    row_map===nothing || length(row_map)==length(parameters) ||
        throw(ArgumentError("$caller: internal producer-row length mismatch"))
    length(points) == length(parameters) || throw(ArgumentError(
        "$caller: internal point/parameter length mismatch"))
    last_interior = closed ? length(points) : length(points) - 1
    last_interior >= 2 || return nothing
    interior_count = last_interior - 1
    candidates = Tuple{Float64,Int}[]
    sizehint!(candidates, min(interior_count, 256))
    previous_retained = 1
    @inbounds for index in 2:last_interior
        distance = _checked_distance(points[index], points[previous_retained], caller)
        parameter = parameters[index]
        if index != 2
            parameter = _convex_coordinate(
                parameters[previous_retained], parameter, 0.5)
        end
        size = if size_function === nothing
            sample = _pt3(γ(parameter), caller)
            size_at(field, sample[1], sample[2], sample[3], curve_entity)
        else
            _size_function_at(size_function, parameter, caller)
        end
        if distance < size * 0.3
            push!(candidates, (size / distance, index))
        else
            previous_retained = index
        end
    end
    isempty(candidates) && return nothing

    # `std::sort(lengths)` — ascending `lc/d` (the least-constraining
    # candidates are removed first); index tie-break keeps it deterministic.
    sort!(candidates)
    last = force_odd ? length(candidates) - length(candidates) % 2 :
        length(candidates)
    interior_count - last >= minimum_segments - 1 || return nothing
    last == 0 && return nothing

    removed = Set{Int}(index for (_, index) in candidates[1:last])
    write_position = 0
    @inbounds for read_position in 1:length(points)
        read_position in removed && continue
        write_position += 1
        points[write_position] = points[read_position]
        parameters[write_position] = parameters[read_position]
        row_map===nothing || (row_map[write_position]=row_map[read_position])
    end
    resize!(points, write_position)
    resize!(parameters, write_position)
    row_map===nothing || resize!(row_map,write_position)
    return nothing
end

# `anisotropic_metric` placement contract: every retained edge must satisfy
# the same max-sampled `metric_edge_length` certificate the metric surface
# producer applies to boundary cells. Equal marks of the trapezoidal
# primitive invert to parameters a few ulps past their fair interval — a real
# ~1e-13 overshoot, not a tolerance mismatch — so each violating interior
# node is re-bisected to the largest parameter whose left-edge certificate
# stays within
#     max((1 - eps) * total / nedge, remaining_certificate / remaining_edges)
# The average term keeps the bound feasible when the certificate total
# exhausts the nominal interval count — uniform spacing is then the unique
# solution — while the `(1 - eps)` cap still biases placement a fixed
# fraction under the nominal interval whenever slack exists.
const _METRIC_EDGE_UNDERSHOOT = 1.0e-9

# `metric_edge_length(field, a, b)` with the metric supplied through
# `metric_of(u, xyz, entity)`: endpoint metrics at `ua`/`ub`, and the chord
# midpoint sampled at the edge's nominal parameter midpoint — the same three
# samples the surface producer's boundary certificate takes.
function _metric_edge_certificate(metric_of, ua, pa, ub, pb, entity,
                                  caller::AbstractString)
    midpoint = (_coordinate_midpoint(pa[1], pb[1]),
                _coordinate_midpoint(pa[2], pb[2]),
                _coordinate_midpoint(pa[3], pb[3]))
    m0 = metric_of(ua, pa, entity)
    m1 = metric_of(ub, pb, entity)
    mm = metric_of(_convex_coordinate(ua, ub, 0.5), midpoint, entity)
    (m0 isa Metric3 && m1 isa Metric3 && mm isa Metric3) ||
        throw(ArgumentError("$caller: metric_at must return Metric3"))
    return max(_metric_endpoint_displacement(m0, pa, pb, caller),
               _metric_endpoint_displacement(m1, pa, pb, caller),
               _metric_endpoint_displacement(mm, pa, pb, caller))
end

# Largest u ∈ (ua, u0] whose edge (ua → u) certificate meets `bound`;
# requires cert(ua → u0) > bound.
function _metric_edge_shrink(metric_of, ua, pa, u0, bound, entity, γ,
                             caller::AbstractString)
    lo = ua; hi = u0
    for _ in 1:64
        mid = _convex_coordinate(lo, hi, 0.5)
        (mid == lo || mid == hi) && break
        _metric_edge_certificate(metric_of, ua, pa, mid, _pt3(γ(mid), caller),
                                 entity, caller) <= bound ? (lo = mid) : (hi = mid)
    end
    return lo
end

# Largest u ∈ [u0, uhi] whose edge (ua → u) certificate meets `bound`.
function _metric_edge_grow(metric_of, ua, pa, u0, uhi, bound, entity, γ,
                           caller::AbstractString)
    _metric_edge_certificate(metric_of, ua, pa, u0, _pt3(γ(u0), caller),
                             entity, caller) > bound && return u0
    _metric_edge_certificate(metric_of, ua, pa, uhi, _pt3(γ(uhi), caller),
                             entity, caller) <= bound && return uhi
    lo = u0; hi = uhi
    for _ in 1:64
        mid = _convex_coordinate(lo, hi, 0.5)
        (mid == lo || mid == hi) && break
        _metric_edge_certificate(metric_of, ua, pa, mid, _pt3(γ(mid), caller),
                                 entity, caller) <= bound ? (lo = mid) : (hi = mid)
    end
    return lo
end

# Smallest u ∈ [u0, uhi] whose edge (u → ub) certificate meets `bound`;
# cert(u → ub) is locally decreasing and reaches zero at u == ub.
function _metric_edge_relieve(metric_of, u0, uhi, ub, pb, bound, entity, γ,
                              caller::AbstractString)
    lo = u0; hi = uhi
    for _ in 1:64
        mid = _convex_coordinate(lo, hi, 0.5)
        (mid == lo || mid == hi) && break
        _metric_edge_certificate(metric_of, mid, _pt3(γ(mid), caller), ub, pb,
                                 entity, caller) <= bound ? (hi = mid) : (lo = mid)
    end
    return hi
end

# Enforce the per-edge certificate bound on an `anisotropic_metric`
# placement. `parameters`/`points` hold the inversion placement (open curves
# already have the end node forced to `t1`); interior nodes are moved only.
function _undershoot_metric_edges!(γ, metric_of, parameters::Vector{Float64},
                                   points::Vector{NTuple{3,Float64}},
                                   t1::Float64, curve_entity, delta::Float64,
                                   closed::Bool, caller::AbstractString)
    n = length(parameters)
    nedge = closed ? n : n - 1
    nedge >= 2 || return nothing
    cap = (1 - _METRIC_EDGE_UNDERSHOOT) * delta
    isfinite(cap) || return nothing
    endpoint = _pt3(γ(t1), caller)
    # The fair bound for edge (u_i → u_{i+1}): the conservative cap, raised to
    # the remaining certificate average so the bound stays feasible when the
    # certificate total exhausts the nominal interval count.
    cert_end(i) = _metric_edge_certificate(metric_of, parameters[i], points[i],
                                           t1, endpoint, curve_entity, caller)
    bound(i) = max(cap, cert_end(i) / (nedge - i + 1))
    interior = closed ? n : n - 1
    for i in 1:interior - 1
        b = bound(i)
        _metric_edge_certificate(metric_of, parameters[i], points[i],
            parameters[i + 1], points[i + 1], curve_entity, caller) <= b &&
            continue
        u = _metric_edge_shrink(metric_of, parameters[i], points[i],
                                parameters[i + 1], b, curve_entity, γ, caller)
        u > parameters[i] || continue
        parameters[i + 1] = u
        points[i + 1] = _pt3(γ(u), caller)
    end
    # The forced end node is immovable: when the last edge still exceeds the
    # share the last interior node was placed under (e.g. the chord
    # certificate underestimates a curved tail's true edge sum), relax
    # interior nodes rightward within their own bounds. A residual excess is
    # the curve's honest under-resolution state — left for the surface
    # producer to report.
    for _ in 1:4
        cert_end(nedge) <= bound(nedge - 1) && return nothing
        progressed = false
        for j in nedge - 1:-1:1
            bnext = j + 1 == nedge ? bound(j) : bound(j + 1)
            uj1 = parameters[j + 1]
            next_u, next_p = j + 1 == nedge ? (t1, endpoint) :
                (parameters[j + 2], points[j + 2])
            _metric_edge_certificate(metric_of, uj1, points[j + 1], next_u,
                                     next_p, curve_entity, caller) <= bnext &&
                continue
            need = _metric_edge_relieve(metric_of, uj1, next_u, next_u,
                                        next_p, bnext, curve_entity, γ, caller)
            cap_u = _metric_edge_grow(metric_of, parameters[j], points[j],
                                      uj1, next_u, bound(j), curve_entity, γ,
                                      caller)
            u = min(need, cap_u)
            u >= next_u && (u = _convex_coordinate(uj1, next_u, 1 - 1e-6))
            u > uj1 || continue
            parameters[j + 1] = u
            points[j + 1] = _pt3(γ(u), caller)
            progressed = true
        end
        progressed || return nothing
    end
    return nothing
end

"""
    mesh_curve(γ, field; t0=0, t1=1, closed=false, nsample=nothing,
               entity=nothing, endpoint_entities=nothing,
               anisotropic_metric=false, derivative=nothing,
               smooth_ratio=1.8, minimum_segments=nothing,
               size_function=nothing, exact_edges=nothing,
               force_odd=false,
               max_edges=10_000_000) -> (points, parameters)

Mesh `γ` at equal increments of the Gmsh-style edge-count primitive. The initial
number of edges follows Gmsh 4.15.2's `int(a + 1.99) - 1` rule, subject to the
requested minimum — or `exact_edges` when an exact count is required (Gmsh's
recombination odd-node forcing adjusts `N` after the standard rule). Its
standard scalar policy then applies `filterPoints`, which can remove interior
points closer than `0.3h` while preserving that minimum; the BAMG policy does
not filter. The default minimum is one open edge or three closed edges; set
`minimum_segments` to reproduce a geometry kernel's larger curve-specific
minimum. Closed curves omit the duplicate endpoint.

`size_function(u)` supplies the curve size at parameter `u` directly (Gmsh's
`F_Lc`/`F_LcB` curve term — `BGM_MeshSize` evaluated on the curve), replacing
the field's scalar curve evaluation; endpoint sizes still come from the field
through `endpoint_entities`, matching Gmsh's `min(BGM(vertex), BGM(curve))`
endpoint rule. `metric_function(u, xyz, entity)` is the anisotropic analogue —
the parameter-aware `Metric3` evaluator Gmsh obtains from
`BGM_MeshMetric(ge, U, …)` — and is only valid with `anisotropic_metric=true`.
`force_odd` enables filterPoints' even-count truncation used
when recombination requires an odd node count.

Integration, smoothing, derivative and entity-context keywords have the same
meaning as in [`metric_length`](@ref). `max_integration_points` and `max_edges`
bound the two potentially large allocations and fail explicitly when exceeded.
"""
function mesh_curve(γ, field::AbstractSizeField; t0::Real=0.0,
                    t1::Real=1.0, closed::Bool=false, nsample=nothing,
                    entity=nothing, endpoint_entities=nothing,
                    anisotropic_metric::Bool=false, derivative=nothing,
                    integration_precision::Real=_GMSH_INTEGRATION_PRECISION,
                    max_integration_points=_DEFAULT_MAX_INTEGRATION_POINTS,
                    min_integration_depth=_GMSH_MIN_INTEGRATION_DEPTH,
                    max_integration_depth=_GMSH_MAX_INTEGRATION_DEPTH,
                    smooth_ratio=_GMSH_SMOOTH_RATIO,
                    max_smoothing_iterations=_GMSH_SMOOTH_ITERATIONS,
                    minimum_segments=nothing,
                    size_function=nothing, metric_function=nothing,
                    exact_edges=nothing,
                    force_odd::Bool=false,
                    _recombine_odd_nodes::Bool=false,
                    _recombination_primitive=nothing,
                    _point_store=nothing,
                    _skip_filter::Bool=false, _joined::Bool=false,
                    max_edges=_DEFAULT_MAX_EDGES)
    t0, t1, nsample = _curve_args(t0, t1, nsample, "mesh_curve")
    curve_entity = _curve_entity(entity, "mesh_curve")
    begin_entity, end_entity =
        _endpoint_vertex_entities(endpoint_entities, "mesh_curve")
    precision, maxpoints, mindepth, maxdepth = _integration_args(
        integration_precision, max_integration_points, min_integration_depth,
        max_integration_depth, "mesh_curve")
    _check_integration_capacity(nsample, maxpoints, "mesh_curve")
    ratio, smoothing_iterations = _smoothing_args(
        smooth_ratio, max_smoothing_iterations, anisotropic_metric,
        "mesh_curve")
    effective_minimum, maximum_edges = _edge_limits(
        minimum_segments, max_edges, closed, "mesh_curve")
    anisotropic_metric && size_function !== nothing && throw(ArgumentError(
        "mesh_curve: size_function is only supported with the scalar metric"))
    !anisotropic_metric && metric_function !== nothing && throw(ArgumentError(
        "mesh_curve: metric_function requires anisotropic_metric=true"))
    # The ends of a model's curve meet in a Point of the model, whatever their digits.
    closed && !_joined && _check_closed_curve(γ, t0, t1)
    integration = _metric_points(
        γ, field, derivative, t0, t1, nsample, curve_entity, begin_entity,
        end_entity, anisotropic_metric, size_function, metric_function,
        precision, maxpoints,
        mindepth, maxdepth, ratio, smoothing_iterations,
        "mesh_curve";_point_store)
    total = integration[end].p
    total > 0 || throw(ArgumentError(
        "mesh_curve: curve has zero sampled metric length"))
    nedge = if exact_edges === nothing
        candidate=_gmsh_edge_count(total, effective_minimum, maximum_edges,
                                   "mesh_curve")
        # Native meshGEdge's recombination policy adjusts N (edges + 1)
        # before placement, only for an integrated primitive above 0.75.
        # Keep this independent of filterPoints' even-removal policy and
        # leave the public exact-edge contract unchanged.
        if _recombine_odd_nodes && iseven(candidate+1)
            odd_total=_recombination_primitive===nothing ? total :
                _recombination_primitive(integration)
            (isfinite(odd_total) && odd_total>=0.0) || throw(ArgumentError(
                "mesh_curve: recombination primitive must be finite and nonnegative"))
            if odd_total>0.75
                candidate<maximum_edges || throw(ArgumentError(
                    "mesh_curve: recombination edge count exceeds max_edges=$maximum_edges"))
                candidate+=1
            end
        end
        candidate
    else
        count = _positive_int(exact_edges, "mesh_curve", "exact_edges")
        count <= maximum_edges || throw(ArgumentError(
            "mesh_curve: exact_edges=$count exceeds max_edges=$maximum_edges"))
        count
    end
    !closed && nedge == typemax(Int) && throw(ArgumentError(
        "mesh_curve: open-curve node count exceeds the platform Int limit"))
    nnode = closed ? nedge : nedge + 1
    points = Vector{NTuple{3,Float64}}(undef, nnode)
    parameters = Vector{Float64}(undef, nnode)
    @inbounds for k in 0:nnode - 1
        target = total * k / nedge
        parameter = _invert_primitive(integration, target)
        parameters[k + 1] = parameter
        points[k + 1] = _pt3(γ(parameter), "mesh_curve curve")
    end
    if !closed
        # The last node is the curve end by construction — `total * nedge /
        # nedge` can round below `total`, so inversion returns a parameter a
        # few ulps inside the bound and the evaluated point lands one ulp off
        # the endpoint, cracking boundaries shared with adjacent entities.
        parameters[end] = t1
        points[end] = _pt3(γ(t1), "mesh_curve curve")
    end
    if anisotropic_metric
        metric_of = metric_function === nothing ?
            (u, xyz, ent) -> metric_at(field, xyz[1], xyz[2], xyz[3], ent) :
            metric_function
        _undershoot_metric_edges!(γ, metric_of, parameters, points, t1,
                                  curve_entity, total / nedge, closed,
                                  "mesh_curve")
    end
    # `_skip_filter` is the `addBoundaryLayerPoints` gate — upstream skips
    # `filterPoints` outright once BL end points exist on the edge.
    if !anisotropic_metric && !_skip_filter
        _filter_close_points!(points, parameters, γ, field, curve_entity,
                              effective_minimum, closed, force_odd,
                              size_function, "mesh_curve")
    end
    return points, parameters
end

"""
    mesh_segment(a, b, field; kwargs...) -> (points, parameters)

Mesh the straight segment `a → b`. Its exact constant derivative is used, and
all remaining keywords are forwarded to [`mesh_curve`](@ref).
"""
function mesh_segment(a, b, field::AbstractSizeField; kwargs...)
    first_point = _pt3(a, "mesh_segment begin point")
    last_point = _pt3(b, "mesh_segment end point")
    tangent = (last_point[1] - first_point[1],
               last_point[2] - first_point[2],
               last_point[3] - first_point[3])
    all(isfinite, tangent) || throw(ArgumentError(
        "mesh_segment: segment displacement is not finite"))
    γ(t) = (_convex_coordinate(first_point[1], last_point[1], t),
            _convex_coordinate(first_point[2], last_point[2], t),
            _convex_coordinate(first_point[3], last_point[3], t))
    derivative(_) = tangent
    return mesh_curve(γ, field; t0=0.0, t1=1.0, derivative=derivative,
                      kwargs...)
end

end # module Mesh1D
