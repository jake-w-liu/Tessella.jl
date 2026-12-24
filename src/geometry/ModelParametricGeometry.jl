# SPDX-FileCopyrightText: 1997-2025 C. Geuzaine, J.-F. Remacle
# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT AND GPL-2.0-or-later
# Contains Gmsh 4.15.2 source adaptations: geo/gmshSurface.cpp, GeoInterpolation.cpp.
# Licenses apply to their respective portions; see LICENSES/README.md and NOTICES.md#gmsh.

# Analytic surfaces that Points of the built-in kernel can lie on (`gmshSurface`): a
# sphere in longitude and latitude, a sphere in the stereographic coordinates seen from
# its south pole, or three expressions of u and v. A Line, Spline, BSpline or Bezier
# whose control points all lie on one of them is interpolated in (u,v) and so stays on
# it, and a Surface bounded by such curves is a part of it.
#
# Two geometries are the same if one definition made them and the same moves followed,
# not because their numbers agree. `id` counts the definitions.
struct _ModelGeometry
    id::Int
    kind::Symbol
    center::NTuple{3,Float64}
    radius::Float64
    text::NTuple{3,String}
    programs::Union{Nothing,NTuple{3,_MEProgram}}
    # What moved the points on it since: affine transformations and sweeps, in order.
    moves::Vector{Any}
end
Base.:(==)(a::_ModelGeometry,b::_ModelGeometry)=a.id==b.id && a.moves==b.moves
const _GEOMETRY_COUNT=Threads.Atomic{Int}(0)
_next_geometry()=Threads.atomic_add!(_GEOMETRY_COUNT,1)
_moved_geometry(g::_ModelGeometry,move)=_ModelGeometry(g.id,g.kind,g.center,g.radius,g.text,
    g.programs,Any[g.moves;move])

_geometry_sphere(center,radius)=
    _ModelGeometry(_next_geometry(),:sphere,center,radius,("","",""),nothing,Any[])
_geometry_polar_sphere(center,radius)=
    _ModelGeometry(_next_geometry(),:polar_sphere,center,radius,("","",""),nothing,Any[])
function _geometry_parametric(text,caller)
    programs=map(text) do expression
        program=try
            parse_matheval(expression;variables=("u","v",""))
        catch err
            err isa ArgumentError || rethrow()
            throw(ArgumentError("$caller: $(repr(expression)) is no expression of u and v: "*err.msg))
        end
        isempty(matheval_field_tags(program)) || throw(ArgumentError(
            "$caller: a parametric surface cannot use mesh size fields"))
        program
    end
    return _ModelGeometry(_next_geometry(),:parametric,(0.0,0.0,0.0),0.0,map(String,text),programs,Any[])
end

# A sweep is a NamedTuple, any other move an `_AffineTransform`.
_geometry_move(move,p)=move isa NamedTuple ? NTuple{3,Float64}(_extrude_move(move,p)) :
    _affine_apply_steps_w(move,p,1.0)[1]

function (g::_ModelGeometry)(u::Float64,v::Float64)
    c,r=g.center,g.radius
    p=if g.kind===:sphere
        # Gmsh's build takes both from one instruction, as for the nodes on arcs. The
        # differences of 1e-8 that give a metric show the last digit.
        su,cu=_model_high_order_curve_sincos(u)
        sw,cw=_model_high_order_curve_sincos(v+pi*0.5)
        (c[1]+r*sw*cu,c[2]+r*sw*su,c[3]-r*cw)
    elseif g.kind===:polar_sphere
        square=u*u+v*v;scale=1.0/(1+square)
        (-2*r*u*scale+c[1],-2*r*v*scale+c[2],r*(1-square)*scale+c[3])
    else
        x,y,z=g.programs::NTuple{3,_MEProgram}
        (eval_matheval(x,u,v,0.0,()),eval_matheval(y,u,v,0.0,()),eval_matheval(z,u,v,0.0,()))
    end
    for move in g.moves
        p=_geometry_move(move,p)::NTuple{3,Float64}
    end
    all(isfinite,p) || throw(ArgumentError("the geometry has no finite point at ($u, $v)"))
    return p
end

# The parameter domain of a Surface on a geometry is what its curves enclose, not the
# unit square of a ruled patch.
struct _OpenDomain end

const _ModelPointOnGeometry=@NamedTuple{geometry::_ModelGeometry,uv::NTuple{2,Float64}}
