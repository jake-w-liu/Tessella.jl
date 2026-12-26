# SPDX-FileCopyrightText: 1997-2025 C. Geuzaine, J.-F. Remacle
# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT AND GPL-2.0-or-later
# Contains Gmsh 4.15.2 source adaptations: geo/gmshSurface.cpp, GeoInterpolation.cpp.
# Licenses apply to their respective portions; see LICENSES/README.md and NOTICES.md#gmsh.

# ── What lies on a geometry ───────────────────────────────────────────────────
#
# A curve on a geometry has the type `:on_geometry` and holds its control points'
# parameters: (geometry, uv, kind, closed), where `kind` is what it was declared as. A
# Surface on one is of the ruled family, whose point function its record replaces.

const _GEOMETRY_CURVE_KINDS=(:line,:spline,:bspline,:bezier)

# `EndCurve`: the record of a curve through `points`, or nothing unless all of them
# lie on the same geometry.
function _geometry_curve_record(kernel,points,kind::Symbol)
    (kind in _GEOMETRY_CURVE_KINDS && !isempty(kernel.point_geometry)) || return nothing
    place(point)=get(kernel.point_geometry,get(kernel.point_aliases,point,point),nothing)
    first_place=place(first(points))
    first_place===nothing && return nothing
    uv=NTuple{2,Float64}[]
    for point in points
        here=place(point)
        here===nothing || here.geometry!=first_place.geometry ? (return nothing) : push!(uv,here.uv)
    end
    return (geometry=first_place.geometry,uv=uv,kind=kind,closed=first(points)==last(points))
end

function _geometry_bind_curve!(m::GeoModel,tag::Int)
    kernel=m.meshing.native_geo_kernel
    before=_curve_type(m,tag)===:on_geometry
    before || !isempty(kernel.point_geometry) || return nothing
    kind=before ? m.curve_geometry[tag].kind : get(m.curve_types,tag,:line)
    kind in _GEOMETRY_CURVE_KINDS || return nothing
    points=get(m.curve_control_points,tag,Int[m.curves[tag]...])
    all(point->haskey(m.points,point),points) || return nothing
    record=_geometry_curve_record(kernel,points,kind)
    if record!==nothing
        m.curve_types[tag]=:on_geometry
        m.curve_geometry[tag]=record
        m.curve_control_points[tag]=points
    elseif before
        delete!(m.curve_geometry,tag)
        kind===:line ? delete!(m.curve_types,tag) : (m.curve_types[tag]=kind)
        kind===:line && length(points)==2 && delete!(m.curve_control_points,tag)
    end
    return nothing
end

function _surface_on_geometry(m::GeoModel,tag::Int)
    record=get(m.surface_geometry,tag,nothing)
    return record!==nothing && haskey(record,:geometry) ? record.geometry::_ModelGeometry : nothing
end

# `EndSurface`: a Surface whose curves all lie on one geometry lies on it as well.
function _geometry_bind_surface!(m::GeoModel,tag::Int)
    record=get(m.surface_geometry,tag,nothing)
    record!==nothing && haskey(record,:occ) && return nothing
    before=_surface_on_geometry(m,tag)
    found=nothing;same=true
    for loop in m.surfaces[tag],signed in get(m.loops,abs(loop),Int[])
        curve=abs(signed)
        here=haskey(m.curves,curve) && _curve_type(m,curve)===:on_geometry ?
            m.curve_geometry[curve].geometry::_ModelGeometry : nothing
        here===nothing && (same=false;break)
        found===nothing ? (found=here) : found==here || (same=false;break)
    end
    if same && found!==nothing
        declared=before===nothing ? _surface_type(m,tag) : record.declared
        m.surface_types[tag]=:ruled
        m.surface_geometry[tag]=(geometry=found,declared=declared)
    elseif before!==nothing
        delete!(m.surface_geometry,tag)
        record.declared===:plane ? delete!(m.surface_types,tag) : (m.surface_types[tag]=record.declared)
    end
    return nothing
end

# Points that move take what they lie on along. A curve with other points as well
# leaves the geometry, and so does a Surface with such a curve.
function _geometry_moved!(m::GeoModel,points,move)
    places=m.meshing.native_geo_kernel.point_geometry
    isempty(places) && return nothing
    moved=Set{Int}()
    for point in points
        place=get(places,point,nothing)
        place===nothing && continue
        places[point]=(geometry=_moved_geometry(place.geometry,move),uv=place.uv)
        push!(moved,point)
    end
    isempty(moved) || _geometry_rebind!(m,moved)
    return nothing
end

# A Point that was put somewhere else leaves its geometry. `origin` is its tag in the
# kernel.
function _geometry_left!(m::GeoModel,point::Int,origin::Int=point)
    places=m.meshing.native_geo_kernel.point_geometry
    place=places[origin]
    place.geometry(place.uv...)==m.points[point] && return nothing
    delete!(places,origin)
    _geometry_rebind!(m,Set(point))
    return nothing
end

function _geometry_rebind!(m::GeoModel,points)
    touched=Set{Int}()
    for (curve,ends) in m.curves
        any(in(points),get(m.curve_control_points,curve,ends)) || continue
        _geometry_bind_curve!(m,curve)
        push!(touched,curve)
    end
    for (surface,loops) in m.surfaces
        any(loop->any(c->abs(c) in touched,get(m.loops,abs(loop),Int[])),loops) &&
            _geometry_bind_surface!(m,surface)
    end
    return nothing
end

# ── Curves ────────────────────────────────────────────────────────────────────

# `InterpolateUBS` in parameters: a uniform cubic whose end points count three times.
function _geometry_bspline_parameters(uv,closed::Bool,t::Float64)
    n=length(uv);spans=n+(closed ? -1 : 1)
    i=clamp(floor(Int,t*spans),0,spans-1)
    corners=ntuple(j->uv[(closed ? mod(i-2+j,n-1) : clamp(i-3+j,0,n-1))+1],4)
    return _ubs_cubic(corners,t*spans-i,_UBS_MAT_INTERIOR)
end

# The parameters of a curve on a geometry, `g` being its `_spline_geometry`.
function _geometry_curve_parameters(g,t::Float64)
    p=g.base===:line ? _polyline_point(g.cps,t) :
        g.base===:spline ? _catmull_rom_point(g.cps,g.closed,t) :
        g.base===:bezier ? _bezier_point(g.cps,t) :
        _geometry_bspline_parameters(g.cps,g.closed,t)
    return p[1],p[2]
end

# Central differences for sizes and curvatures, where a step of 1e-8 leaves noise.
function _geometry_curve_d1(g,t::Float64)
    h=1e-5
    a,b=_spline_point(g,t-h),_spline_point(g,t+h)
    return ntuple(i->(b[i]-a[i])/(2h),3)
end
function _geometry_curve_d2(g,t::Float64)
    h=1e-3
    a,p,b=_spline_point(g,t-h),_spline_point(g,t),_spline_point(g,t+h)
    return ntuple(i->((b[i]-p[i])-(p[i]-a[i]))/(h*h),3)
end

# ── Surfaces ──────────────────────────────────────────────────────────────────

function _geometry_curve_uv(m::GeoModel,curve::Int,t::Float64,caller)
    return _geometry_curve_parameters(_spline_geometry(m,curve,caller),t)
end

_geometry_curve_samples(record)=record.kind===:line ?
    Float64[i/(length(record.uv)-1) for i in 0:length(record.uv)-1] :
    Float64[i/(8*length(record.uv)) for i in 0:8*length(record.uv)]

# Each boundary loop as a closed polygon in parameters.
function _geometry_boundary_polygons(m::GeoModel,tag::Int,caller)
    return map(m.surfaces[tag]) do loop
        polygon=NTuple{2,Float64}[]
        for signed in m.loops[abs(loop)]
            curve=abs(signed);g=_spline_geometry(m,curve,caller)
            samples=_geometry_curve_samples(m.curve_geometry[curve])
            signed<0 && reverse!(samples)
            append!(polygon,_geometry_curve_parameters(g,t) for t in @view samples[1:end-1])
        end
        polygon
    end
end

function _geometry_parameter_bounds(m::GeoModel,tag::Int,caller)
    low=(Inf,Inf);high=(-Inf,-Inf)
    for polygon in _geometry_boundary_polygons(m,tag,caller),p in polygon
        low=min.(low,p);high=max.(high,p)
    end
    return low,high
end

function _geometry_contains(polygons,u::Float64,v::Float64)
    inside=false
    for polygon in polygons,i in eachindex(polygon)
        a=polygon[i];b=polygon[mod1(i+1,length(polygon))]
        (a[2]>v)!=(b[2]>v) && u<a[1]+(v-a[2])/(b[2]-a[2])*(b[1]-a[1]) && (inside=!inside)
    end
    return inside
end

# The parameters of a point on the geometry, the branch of an angle next to the box.
# Spheres have a formula; everything else is searched for from inside the box.
function _geometry_parameters(g::_ModelGeometry,target,low,high,relax,lc,test_xyz,warn,info,tag;
                              on_surface::Bool=true)
    if isempty(g.moves) && g.kind!==:parametric
        d=(target.-g.center)./g.radius
        g.kind===:polar_sphere && return -d[1]/(1+d[3]),-d[2]/(1+d[3])
        u=atan(d[2],d[1]);v=asin(clamp(d[3]/hypot(d...),-1.0,1.0))
        return u+2pi*round(((low[1]+high[1])/2-u)/2pi),v
    end
    size=high.-low
    unit=(s,t)->g(low[1]+s*size[1],low[2]+t*size[2])
    s,t=_ruled_newton(unit,_RuledInverseWork(),tag,target,relax,lc,test_xyz,warn,info,on_surface)
    return low[1]+s*size[1],low[2]+t*size[2]
end

# The closest point of a Surface on a geometry, its parameters and how the search ended.
function _geometry_closest(m::GeoModel,tag::Int,g::_ModelGeometry,coordinate,caller,initial)
    low,high=_geometry_parameter_bounds(m,tag,caller);size=high.-low
    unit=(s,t)->g(low[1]+s*size[1],low[2]+t*size[2])
    guess=initial===nothing ? nothing : ((initial[1]-low[1])/size[1],(initial[2]-low[2])/size[2])
    point,(s,t),status=_model_closest_ruled_with(_ruled_closest_trials(unit)...,coordinate,caller,guess)
    return point,(low[1]+s*size[1],low[2]+t*size[2]),status
end
