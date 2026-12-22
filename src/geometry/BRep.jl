"""
    BRep

Native ISO-10303-21 STEP and IGES CAD import. Solids that classify as an
axis-aligned block, sphere, right circular cylinder, right circular cone, or
torus are converted to Tessella surfaces and filled. Closed-shell
`MANIFOLD_SOLID_BREP`/`FACETED_BREP`/`BREP_WITH_VOIDS` topology bounded by
planar faces over straight edges imports as the exact polygonal boundary; a
single unbounded `TOROIDAL_SURFACE` face imports as a parametric torus
boundary, a single `SPHERICAL_SURFACE` face with edge loops on both poles
or one pole `VERTEX_LOOP` imports as a full sphere, a three-face shell whose
`CYLINDRICAL_SURFACE` lateral face binds two certified rim circles with
matching `PLANE` caps imports as a full cylinder, a `CONICAL_SURFACE`
lateral face whose certified rim circles (and apex, for a full cone) are
closed by `PLANE` caps imports as a full cone or frustum, and a
`TOROIDAL_SURFACE` lateral face bounded by two meridian rim circles closed
by `PLANE` caps imports as a partial-angle torus segment whose cap face
orientations select the materialized sweep. IGES solids
bounded by
trimmed plane surfaces over line edges
(144→142/141→102/110 or the 186/514/510/508/504/502 MSBO chain) and IGES
160/198 tori take the same paths. NURBS curves and surfaces
(STEP `B_SPLINE_*` / IGES 126/128) import as [`NURBSCurve`](@ref) /
[`NURBSSurface`](@ref). Unrecognized topology is an explicit blocker, not a
silent empty mesh.
"""
module BRep
import ..FilePublish

using ..Geometry: box_surface, cylinder_surface, sphere_surface, cone_surface
using ..Mesh3D: tetrahedralize, tetrahedralize_conforming_exact
using ..MeshTypes: Mesh, validate, nnodes, ntris, ntets, tet_volume, node, bounding_box
using ..Elements: MixedMesh, ElementBlock, MixedEntity, MixedEntityData,
                  MSH_PHYSICAL_NAME_MAX_BYTES
using ..Predicates: orient2, orient3
import ..Mesh2D
using ..NURBS: NURBSCurve, NURBSSurface, nurbs_eval

export import_step, import_iges, parse_step_entities
export import_nurbs_step, import_nurbs_iges, export_iges_nurbs

# A compact CAD record cannot legitimately expand one numeric multiplicity into
# an unbounded allocation. One million knot values already permits models far
# beyond the degree/control counts exercised by the native meshing path.
const _MAX_BREP_KNOT_VALUES=1_000_000

# ── STEP (ISO-10303-21) ───────────────────────────────────────────────────────

struct StepEntity
    id::Int
    kind::String
    args::Vector{Any}
end

# Whitespace and ISO 10303-21 comments (`/* … */`, allowed wherever
# whitespace is; never inside a string, which the list parser reads whole).
@inline function _step_skipws(s, i, last)
    while i<=last
        if isspace(s[i])
            i=nextind(s,i)
        elseif s[i]=='/' && i<last && s[nextind(s,i)]=='*'
            close=findnext("*/",s,nextind(s,nextind(s,i)))
            (close===nothing || close[end]>last) &&
                throw(ArgumentError("import_step: unterminated comment"))
            i=nextind(s,close[end])
        else
            break
        end
    end
    return i
end

"""
    parse_step_entities(source) -> Dict{Int,StepEntity}

Parse the `DATA` section of an ISO-10303-21 STEP string into entities keyed by
their positive STEP identifier. The bounded native parser accepts the scalar,
reference, enum, string, nested-list, and complex-entity syntax needed by
Tessella's classified primitive and NURBS import paths. Duplicate identifiers,
nonfinite numbers, malformed syntax and parameter lists nested more than
128 levels deep raise `ArgumentError`.
"""
function parse_step_entities(source::AbstractString)
    matched=match(r"(?s)\bDATA\s*;(.*)ENDSEC\s*;"i, source)
    matched===nothing && throw(ArgumentError("import_step: missing DATA section"))
    data=matched.captures[1]
    entities=Dict{Int,StepEntity}()
    i=firstindex(data); last=lastindex(data)
    while i<=last
        i=_step_skipws(data,i,last)
        i>last && break
        data[i]=='#' || throw(ArgumentError("import_step: expected entity at $(repr(data[i]))"))
        j=nextind(data,i); idstart=j
        while j<=last && isdigit(data[j]); j=nextind(data,j); end
        j>idstart || throw(ArgumentError("import_step: entity is missing a numeric identifier"))
        id=tryparse(Int,data[idstart:prevind(data,j)])
        (id!==nothing && id>0) || throw(ArgumentError(
            "import_step: entity identifier is outside the positive platform Int range"))
        haskey(entities,id) && throw(ArgumentError("import_step: duplicate entity #$id"))
        j=_step_skipws(data,j,last)
        j<=last && data[j]=='=' || throw(ArgumentError("import_step: entity #$id missing '='"))
        j=_step_skipws(data,nextind(data,j),last)
        if j<=last && data[j]=='('
            args, k=_step_parse_complex(data,j,id)
            kind="COMPLEX"
        else
            k=j
            while k<=last && (isletter(data[k]) || isdigit(data[k]) || data[k]=='_')
                k=nextind(data,k)
            end
            k>j || throw(ArgumentError("import_step: entity #$id is missing a type"))
            kind=uppercase(data[j:prevind(data,k)])
            k=_step_skipws(data,k,last)
            k<=last && data[k]=='(' || throw(ArgumentError("import_step: entity #$id missing '('"))
            args, k=_step_parse_list(data,k)
        end
        k=_step_skipws(data,k,last)
        k<=last && data[k]==';' || throw(ArgumentError("import_step: entity #$id missing ';'"))
        entities[id]=StepEntity(id,kind,args)
        i=nextind(data,k)
    end
    isempty(entities) && throw(ArgumentError("import_step: DATA section is empty"))
    return entities
end

function _step_parse_complex(s, start, id)
    s[start]=='(' || throw(ArgumentError("import_step: expected complex entity"))
    i=nextind(s,start); parts=Any[]; last=lastindex(s)
    while i<=last
        i=_step_skipws(s,i,last)
        i<=last || throw(ArgumentError("import_step: unterminated complex entity #$id"))
        s[i]==')' && return parts, nextind(s,i)
        k=i
        while k<=last && (isletter(s[k]) || isdigit(s[k]) || s[k]=='_')
            k=nextind(s,k)
        end
        k>i || throw(ArgumentError("import_step: complex entity #$id missing type"))
        kind=uppercase(s[i:prevind(s,k)])
        k=_step_skipws(s,k,last)
        args=Any[]
        if k<=last && s[k]=='('
            args, k=_step_parse_list(s,k)
        end
        push!(parts, StepEntity(id,kind,args))
        i=k
    end
    throw(ArgumentError("import_step: unterminated complex entity #$id"))
end

function _step_parse_list(s, start, depth=1)
    depth<=128 || throw(ArgumentError("import_step: STEP parameter nesting exceeds 128"))
    s[start]=='(' || throw(ArgumentError("import_step: expected list"))
    i=nextind(s,start); items=Any[]
    last=lastindex(s)
    while i<=last
        i=_step_skipws(s,i,last)
        i<=last || throw(ArgumentError("import_step: unterminated list"))
        if s[i]==')'
            isempty(items) || throw(ArgumentError("import_step: missing list parameter"))
            return items, nextind(s,i)
        end
        if s[i]=='('
            sub,i=_step_parse_list(s,i,depth+1); push!(items,sub)
        elseif s[i]=='\''
            j=nextind(s,i)
            while j<=last
                if s[j]=='\''
                    following=nextind(s,j)
                    # STEP represents an embedded apostrophe with two
                    # consecutive apostrophes inside the same string.
                    following<=last && s[following]=='\'' || break
                    j=nextind(s,following)
                else
                    j=nextind(s,j)
                end
            end
            j<=last || throw(ArgumentError("import_step: unterminated string"))
            push!(items,replace(s[nextind(s,i):prevind(s,j)],"''"=>"'"))
            i=nextind(s,j)
        elseif s[i]=='$' || s[i]=='*'
            push!(items,nothing); i=nextind(s,i)
        elseif s[i]=='.'
            j=nextind(s,i)
            while j<=last && s[j]!='.'; j=nextind(s,j); end
            j<=last || throw(ArgumentError("import_step: unterminated enum"))
            push!(items,s[i:j]); i=nextind(s,j)
        elseif s[i]=='#'
            j=nextind(s,i); k=j
            while k<=last && isdigit(s[k]); k=nextind(s,k); end
            k>j || throw(ArgumentError("import_step: reference is missing an identifier"))
            ref=tryparse(Int,s[j:prevind(s,k)])
            (ref!==nothing && ref>0) || throw(ArgumentError(
                "import_step: reference identifier is outside the positive platform Int range"))
            push!(items,(:ref,ref)); i=k
        elseif isletter(s[i]) || s[i]=='_'
            # Typed parameter such as LENGTH_MEASURE(1.E-07): parse it as a
            # nested id-less entity so callers can pattern-match its kind.
            k=i
            while k<=last && (isletter(s[k]) || isdigit(s[k]) || s[k]=='_')
                k=nextind(s,k)
            end
            kind=uppercase(s[i:prevind(s,k)])
            k=_step_skipws(s,k,last)
            k<=last && s[k]=='(' || throw(ArgumentError(
                "import_step: expected '(' after typed parameter $kind"))
            subargs,k=_step_parse_list(s,k,depth+1)
            push!(items,StepEntity(0,kind,subargs)); i=k
        else
            j=i
            while j<=last && (isdigit(s[j]) || s[j] in ('.','e','E','+','-')); j=nextind(s,j); end
            raw=s[i:prevind(s,j)]
            v=tryparse(Float64,raw)
            v===nothing && throw(ArgumentError("import_step: bad number $raw"))
            isfinite(v) || throw(ArgumentError("import_step: non-finite number $raw"))
            push!(items,v); i=j
        end
        i=_step_skipws(s,i,last)
        i<=last || throw(ArgumentError("import_step: unterminated list"))
        s[i]==')' && return items, nextind(s,i)
        s[i]==',' || throw(ArgumentError("import_step: expected ',' between list parameters"))
        i=nextind(s,i)
    end
    throw(ArgumentError("import_step: unterminated list"))
end

function _step_points(entities)
    points=NTuple{3,Float64}[]
    for ent in values(entities)
        ent.kind=="CARTESIAN_POINT" || continue
        length(ent.args)>=2 || continue
        coords=ent.args[end]
        coords isa Vector && length(coords)>=3 || continue
        x,y,z=Float64(coords[1]),Float64(coords[2]),Float64(coords[3])
        all(isfinite,(x,y,z)) || throw(ArgumentError("import_step: non-finite CARTESIAN_POINT"))
        push!(points,(x,y,z))
    end
    return points
end

function _unique_sorted(values)
    u=sort!(unique(values))
    return u
end

function _as_box(points)
    isempty(points) && return nothing
    uniq=unique(points)
    xs=_unique_sorted([p[1] for p in uniq])
    ys=_unique_sorted([p[2] for p in uniq])
    zs=_unique_sorted([p[3] for p in uniq])
    (length(xs)>=2 && length(ys)>=2 && length(zs)>=2) || return nothing
    x0,x1=xs[1],xs[end]; y0,y1=ys[1],ys[end]; z0,z1=zs[1],zs[end]
    corners=Set((x,y,z) for x in (x0,x1), y in (y0,y1), z in (z0,z1))
    Set(uniq) >= corners || return nothing
    for p in uniq
        (x0<=p[1]<=x1 && y0<=p[2]<=y1 && z0<=p[3]<=z1) || return nothing
        (p[1]==x0 || p[1]==x1 || p[2]==y0 || p[2]==y1 || p[3]==z0 || p[3]==z1) ||
            return nothing
    end
    return (x0,x1,y0,y1,z0,z1)
end

function _first_ref(args)
    for arg in args
        arg isa Tuple && arg[1]===:ref && return arg
    end
    return nothing
end

function _deref_point(entities, arg)
    arg isa Tuple && arg[1]===:ref || return nothing
    ent=get(entities,arg[2],nothing)
    ent===nothing && return nothing
    if ent.kind=="AXIS2_PLACEMENT_3D"
        # A placement's location must be a point, never a chain of
        # placements. Resolving the slot once also bounds cyclic inputs.
        ent=_deref_entity(entities,_step_axis2_refs(ent)[1])
        ent!==nothing && ent.kind=="CARTESIAN_POINT" || throw(ArgumentError(
            "import_step: placement requires a CARTESIAN_POINT location"))
    end
    if ent.kind=="CARTESIAN_POINT" && !isempty(ent.args)
        c=ent.args[end]
        c isa Vector && length(c)>=3 || return nothing
        return (Float64(c[1]),Float64(c[2]),Float64(c[3]))
    end
    return nothing
end

function _deref_direction(entities, arg)
    arg isa Tuple && arg[1]===:ref || return nothing
    ent=get(entities,arg[2],nothing)
    ent===nothing && return nothing
    if ent.kind=="AXIS2_PLACEMENT_3D"
        ref=_step_axis2_refs(ent)[2]
        ref===nothing && return nothing
        ent=_deref_entity(entities,ref)
        ent!==nothing && ent.kind=="DIRECTION" || throw(ArgumentError(
            "import_step: placement axis requires a DIRECTION"))
    end
    if ent.kind=="DIRECTION" && !isempty(ent.args)
        d=ent.args[end]
        d isa Vector && length(d)>=3 || return nothing
        return (Float64(d[1]),Float64(d[2]),Float64(d[3]))
    end
    return nothing
end

# AXIS2_PLACEMENT_3D(name, location, axis, ref_direction) by position:
# [location, axis, ref_direction], `nothing` where an optional one is `$`.
# Filtering the references made the ref_direction the axis of a placement
# that leaves its axis to the default (0,0,1): a torus came in turned 90°.
function _step_axis2_refs(plc)
    i=_skip_name(plc.args)
    slot(k)=(j=i+k;j<=length(plc.args) && plc.args[j] isa Tuple &&
             plc.args[j][1]===:ref ? plc.args[j] : nothing)
    return Any[slot(0),slot(1),slot(2)]
end

function _as_sphere(entities)
    for ent in values(entities)
        ent.kind=="SPHERE" || continue
        length(ent.args)>=2 || continue
        r=Float64(ent.args[end])
        r>0 || throw(ArgumentError("import_step: SPHERE radius must be positive"))
        center=_deref_point(entities, _first_ref(ent.args))
        center===nothing && (center=(0.0,0.0,0.0))
        return (center,r)
    end
    return nothing
end

function _as_cylinder(entities)
    for ent in values(entities)
        ent.kind=="RIGHT_CIRCULAR_CYLINDER" || continue
        length(ent.args)>=3 || continue
        height=Float64(ent.args[end-1]); radius=Float64(ent.args[end])
        (height>0 && radius>0) || throw(ArgumentError(
            "import_step: cylinder height and radius must be positive"))
        place=_first_ref(ent.args)
        center=_deref_point(entities, place)
        center===nothing && (center=(0.0,0.0,0.0))
        axis=_deref_direction(entities, place)
        axis===nothing && (axis=(0.0,0.0,1.0))
        return (center,axis,radius,height)
    end
    return nothing
end

function _as_cone(entities)
    for ent in values(entities)
        ent.kind=="RIGHT_CIRCULAR_CONE" || continue
        length(ent.args)>=4 || continue
        height=Float64(ent.args[end-2]); r1=Float64(ent.args[end-1]); r2=Float64(ent.args[end])
        (height>0 && (r1>0 || r2>0) && r1>=0 && r2>=0) || throw(ArgumentError(
            "import_step: cone height must be positive and at least one radius must be positive"))
        place=_first_ref(ent.args)
        center=_deref_point(entities, place)
        center===nothing && (center=(0.0,0.0,0.0))
        axis=_deref_direction(entities, place)
        axis===nothing && (axis=(0.0,0.0,1.0))
        return (center,axis,r1,r2,height)
    end
    return nothing
end

"""
    import_step(path; fill=true) -> Mesh or MixedMesh

Import one classified STEP solid: a synthetic axis-aligned eight-corner point
block, `SPHERE`, `RIGHT_CIRCULAR_CYLINDER`, `RIGHT_CIRCULAR_CONE`,
`TOROIDAL_SURFACE`, or a `MANIFOLD_SOLID_BREP`/`FACETED_BREP`/`BREP_WITH_VOIDS`
closed shell bounded by planar faces over straight edges (a single unbounded
`TOROIDAL_SURFACE` face imports as a full torus, a single
`SPHERICAL_SURFACE` face with edge loops collapsed onto both poles or a
single pole `VERTEX_LOOP` imports as a full sphere, a three-face `CYLINDRICAL_SURFACE`-plus-caps
shell whose rim circles are certified closed imports as a full cylinder,
and a `CONICAL_SURFACE`-plus-caps shell whose rims (and apex) are
certified imports as a full cone or frustum; a `TOROIDAL_SURFACE`-plus-caps
shell whose meridian rim circles are certified imports as a partial-angle
torus segment).
By default the
classified boundary is tetrahedralized; `fill=false` returns its validated
closed triangle surface. Multiple explicitly rooted independent solids return a
classified `MixedMesh`, retaining one discrete closed-shell Surface and Region
per source solid in source-ID order. Strictly disjoint bounding boxes certify
separation; touching/overlapping boxes are an explicit unsupported context.
Explicit rigid mapped occurrences through one shape-definition root are supported;
see `docs/src/reference/step_mapped_occurrences.md` for placement and assembly restrictions.
Nested `NEXT_ASSEMBLY_USAGE_OCCURRENCE` product graphs are expanded along every
root-to-leaf path of an acyclic product-definition forest; each edge binds its
actual parent/child representations, frames and declared unit contexts, physical
rigid transforms compose in path order, leaf geometry scales once by its own
declared factor, and separate occurrence identities are emitted per path. Every
definition — root, intermediate or leaf — may also place its own closed solids
and `MAPPED_ITEM` occurrences; mapped sources carry their own declared unit
context and expand transitively under the same coordinate-change law.
Ordinary roots, assembly records and the mapped-occurrence producer convert
declared SI and `CONVERSION_BASED_UNIT` length units to millimetres; supported
SI prefixes also qualify angular units, and uncertainty measures alias any
equivalent unit declaration by resolved factor.
This mesh import does not reconstruct analytic CAD Face/Curve parametrization.
Nonplanar or nonlinear
face geometry, open shells, mixed point-cloud topology, and files without a
recognized solid are explicit blockers. Use [`import_nurbs_step`](@ref) for
STEP B-splines.
"""
function import_step(path::AbstractString; fill::Bool=true)
    isfile(path) || throw(ArgumentError("import_step: missing file $path"))
    source=read(path,String)
    occursin("ISO-10303-21",source) || throw(ArgumentError(
        "import_step: $path is not an ISO-10303-21 STEP file"))
    entities=parse_step_entities(source)
    relationships=_step_relationship_import(entities,fill)
    relationships===nothing || return relationships
    occurrences=_step_occurrence_import(entities,fill)
    occurrences===nothing || return occurrences
    roots=_step_solid_roots(entities)
    _step_reject_unsupported_solids(entities)
    length(roots)>1 && return _brep_assembly(_step_assembly_records(roots,entities),fill,"import_step")
    breps=[ent for ent in sort!(collect(values(entities)); by=e->e.id)
           if ent.kind in _STEP_BREP_SOLID_KINDS]
    if !isempty(breps)
        length(breps)>1 && throw(ArgumentError(
            "import_step: multiple recognized solids are not supported in one import"))
        factors=_step_member_unit_factors(entities)
        return _step_brep_solid(only(breps),entities,fill;
            factor=get(factors,only(breps).id,1.0))
    end
    points=_step_points(entities)
    primitive_count=count(ent->ent.kind in ("SPHERE","RIGHT_CIRCULAR_CYLINDER",
                                             "RIGHT_CIRCULAR_CONE","TOROIDAL_SURFACE"),
                          values(entities))
    primitive_count<=1 || throw(ArgumentError(
        "import_step: multiple recognized solids are not supported in one import"))
    factors=_step_member_unit_factors(entities);primitive_factor=1.0
    for ent in values(entities)
        if ent.kind in ("SPHERE","RIGHT_CIRCULAR_CYLINDER","RIGHT_CIRCULAR_CONE",
                        "TOROIDAL_SURFACE")
            primitive_factor=get(factors,ent.id,1.0);break
        end
    end
    sph=_as_sphere(entities)
    if sph!==nothing
        surface=_step_unit_scaled(sphere_surface(sph[1],sph[2]),primitive_factor)
        fill || return surface
        return _filled(surface,"import_step")
    end
    cyl=_as_cylinder(entities)
    if cyl!==nothing
        surface=_step_unit_scaled(cylinder_surface(cyl[1],cyl[2],cyl[3],cyl[4]),primitive_factor)
        fill || return surface
        return _filled(surface,"import_step")
    end
    cone=_as_cone(entities)
    if cone!==nothing
        surface=_step_unit_scaled(cone_surface(cone[1],cone[2],cone[3],cone[4],cone[5]),
            primitive_factor)
        fill || return surface
        return _filled(surface,"import_step")
    end
    # only an unbounded TOROIDAL_SURFACE is a torus solid; one carrying a
    # face is a trimmed face of a sheet (`_step_solid_roots`)
    tor=any(r->r.kind=="TOROIDAL_SURFACE",roots) ? _as_torus(entities) : nothing
    if tor!==nothing
        surface=_step_unit_scaled(
            _torus_surface(tor[1],tor[2],tor[3],tor[4],tor[5],"import_step"),primitive_factor)
        fill || return surface
        return _filled(surface,"import_step")
    end
    point_cloud_only=all(ent->ent.kind=="CARTESIAN_POINT",values(entities))
    box=point_cloud_only ? _as_box(points) : nothing
    if box!==nothing
        surface=box_surface(box...)
        fill || return surface
        return _filled(surface,"import_step")
    end
    kinds=sort!(unique(ent.kind for ent in values(entities)))
    throw(ArgumentError(
        "import_step: no supported solid (axis-aligned 8-corner block, SPHERE, " *
        "RIGHT_CIRCULAR_CYLINDER, RIGHT_CIRCULAR_CONE, TOROIDAL_SURFACE, or " *
        "closed-shell planar polyhedron); saw $(join(kinds, ", ")). " *
        "NURBS curves/surfaces use import_nurbs_step"))
end

# Uniform positive source-unit scaling keeps the emitted triangulation; the
# scaled surface equals what the producers would emit for scaled inputs since
# every source row contributes linearly.
function _step_unit_scaled(surface::Mesh,factor::Float64)
    factor==1.0 && return surface
    coordinates=factor .* surface.coords
    all(isfinite,coordinates) || throw(ArgumentError(
        "import_step: unit conversion produced nonfinite coordinates"))
    return Mesh(coordinates;segs=surface.segs,tris=surface.tris,tets=surface.tets,
        seg_tag=surface.seg_tag,tri_tag=surface.tri_tag,tet_tag=surface.tet_tag)
end

function _filled(surface::Mesh, caller)
    mesh=tetrahedralize(surface)
    diag=validate(mesh)
    diag.ok || throw(ErrorException("$caller: fill produced an invalid mesh — "*
                                    join(diag.messages,"; ")))
    ntets(mesh)>0 || throw(ErrorException("$caller: fill produced no tetrahedra"))
    return mesh
end

include("BRepAssembly.jl")
include("BRepStepOccurrences.jl")
include("BRepStepRelationships.jl")
include("BRepPlanarFaces.jl")
include("BRepPlanePcurves.jl")
include("BRepNurbsShells.jl")

# ── closed-shell BRep solids (planar polyhedra and full tori) ─────────────────

const _STEP_BREP_SOLID_KINDS=("MANIFOLD_SOLID_BREP","FACETED_BREP","BREP_WITH_VOIDS")
const _STEP_BREP_FACE_KINDS=("FACE","FACE_SURFACE","ADVANCED_FACE")
const _STEP_BREP_BOUND_KINDS=("FACE_BOUND","FACE_OUTER_BOUND")
const _STEP_BREP_WRAP_KINDS=("SURFACE_CURVE","SEAM_CURVE","TRIMMED_CURVE")

# A full torus boundary is sampled pole-free on a regular (u,v) grid; the two
# periodic directions are merged by construction, not by tolerance. The grid is
# sized for ~1% fill-volume error while keeping the boundary modest.
const _BREP_TORUS_NU=48
const _BREP_TORUS_NV=24
const _BREP_MAX_SURFACE_NODES=2_000_000
const _BREP_MAX_SURFACE_TRIS=8_000_000

function _deref_entity(entities,arg)
    arg isa Tuple && arg[1]===:ref || return nothing
    return get(entities,arg[2],nothing)
end

@inline _brep_enum(arg)=arg==".T." ? true : arg==".F." ? false : nothing
@inline _brep_vsub(a,b)=(a[1]-b[1],a[2]-b[2],a[3]-b[3])
@inline _brep_vdot(a,b)=a[1]*b[1]+a[2]*b[2]+a[3]*b[3]
@inline _brep_vcross(a,b)=(a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],a[1]*b[2]-a[2]*b[1])

function _brep_vunit(a,caller)
    n=_brep_vdot(a,a)
    (isfinite(n)&&n>0) || throw(ArgumentError(
        "$caller: direction has no positive length"))
    s=sqrt(n)
    return (a[1]/s,a[2]/s,a[3]/s)
end

function _brep_ortho(d,z,caller)
    t=_brep_vdot(d,z)
    w=(d[1]-t*z[1],d[2]-t*z[2],d[3]-t*z[3])
    return _brep_vunit(w,caller)
end

function _brep_default_x(z,caller)
    ax=abs(z[1]); ay=abs(z[2]); az=abs(z[3])
    ref=ax<=ay ? (ax<=az ? (1.0,0.0,0.0) : (0.0,0.0,1.0)) :
                 (ay<=az ? (0.0,1.0,0.0) : (0.0,0.0,1.0))
    return _brep_ortho(ref,z,caller)
end

function _step_vertex_point(entities,arg)
    ent=_deref_entity(entities,arg)
    ent===nothing && return nothing
    if ent.kind=="VERTEX_POINT"
        return _deref_point(entities,_first_ref(ent.args))
    elseif ent.kind=="CARTESIAN_POINT"
        return _deref_point(entities,arg)
    end
    return nothing
end

function _step_straight_edge(entities,ent,depth,curvekinds)
    ent===nothing && (push!(curvekinds,"(missing curve)"); return false)
    ent.kind=="LINE" && return true
    if depth<8 && ent.kind in _STEP_BREP_WRAP_KINDS
        return _step_straight_edge(entities,
            _deref_entity(entities,_first_ref(ent.args)),depth+1,curvekinds)
    end
    push!(curvekinds,ent.kind)
    return false
end

function _step_oriented_edge(entities,oe,curvekinds,caller)
    ecref=nothing; eflag=true
    for a in oe.args
        a isa Tuple && a[1]===:ref && (ecref=a)
        flag=_brep_enum(a)
        flag===nothing || (eflag=flag)
    end
    ec=_deref_entity(entities,ecref)
    (ec!==nothing && ec.kind=="EDGE_CURVE") || throw(ArgumentError(
        "$caller: ORIENTED_EDGE #$(oe.id) does not reference an EDGE_CURVE"))
    length(ec.args)>=4 || throw(ArgumentError(
        "$caller: EDGE_CURVE #$(ec.id) is truncated"))
    v1=_step_vertex_point(entities,ec.args[2])
    v2=_step_vertex_point(entities,ec.args[3])
    (v1===nothing || v2===nothing) && throw(ArgumentError(
        "$caller: EDGE_CURVE #$(ec.id) has unresolvable vertex geometry"))
    curve=_deref_entity(entities,ec.args[4])
    straight=_step_straight_edge(entities,curve,0,curvekinds)
    return (eflag ? (v1,v2) : (v2,v1)),straight,curve,eflag
end

function _chain_ring(edges,caller)
    if length(edges)<3
        # One or two self-loop edges (closed rim circles on a slit face) are
        # legal without chaining; a two-edge loop is legal when the pair
        # chains closed (a trimmed face's arc+chord bound). Anything else —
        # a single open edge, an unchained pair, or an empty loop — is not a
        # closed boundary.
        ok=!isempty(edges) &&
            (all(e->e[1]==e[2],edges) ||
             (length(edges)==2 &&
              edges[1][2]==edges[2][1] && edges[2][2]==edges[1][1]))
        ok || throw(ArgumentError(
            "$caller: face boundary loop has fewer than three edges"))
    end
    for i in 1:length(edges)-1
        edges[i][2]==edges[i+1][1] || throw(ArgumentError(
            "$caller: face boundary edges do not form an ordered closed chain"))
    end
    edges[end][2]==edges[1][1] || throw(ArgumentError(
        "$caller: face boundary loop does not close"))
    return NTuple{3,Float64}[e[1] for e in edges]
end

# Returns (ring, straight) or (nothing, false) for an unrecognized loop kind.
function _step_loop_ring(entities,loop,curvekinds,caller)
    if loop.kind=="POLY_LOOP"
        i=_skip_name(loop.args)
        length(loop.args)>=i || throw(ArgumentError(
            "$caller: POLY_LOOP #$(loop.id) is truncated"))
        refs=loop.args[i]
        refs isa Vector || throw(ArgumentError(
            "$caller: POLY_LOOP #$(loop.id) vertex list is malformed"))
        pts=NTuple{3,Float64}[]
        for r in refs
            p=_step_vertex_point(entities,r)
            p===nothing && throw(ArgumentError(
                "$caller: POLY_LOOP #$(loop.id) has unresolvable vertex geometry"))
            push!(pts,p)
        end
        length(pts)>1 && first(pts)==last(pts) && pop!(pts)
        length(pts)>=3 || throw(ArgumentError(
            "$caller: POLY_LOOP #$(loop.id) has fewer than three distinct vertices"))
        return pts,true
    elseif loop.kind=="EDGE_LOOP"
        i=_skip_name(loop.args)
        length(loop.args)>=i || throw(ArgumentError(
            "$caller: EDGE_LOOP #$(loop.id) is truncated"))
        refs=loop.args[i]
        refs isa Vector || throw(ArgumentError(
            "$caller: EDGE_LOOP #$(loop.id) member list is malformed"))
        edges=Tuple{NTuple{3,Float64},NTuple{3,Float64}}[]
        straight=true
        for r in refs
            oe=_deref_entity(entities,r)
            (oe!==nothing && oe.kind=="ORIENTED_EDGE") || throw(ArgumentError(
                "$caller: EDGE_LOOP #$(loop.id) member is not an ORIENTED_EDGE"))
            e,st,_=_step_oriented_edge(entities,oe,curvekinds,caller)
            straight &= st
            push!(edges,e)
        end
        return _chain_ring(edges,caller),straight
    end
    push!(curvekinds,loop.kind)
    return nothing,false
end

# Returns (rings or nothing, surface entity or nothing, sense, straight).
function _step_face_parts(entities,fe,curvekinds,caller)
    i=_skip_name(fe.args)
    length(fe.args)>=i || throw(ArgumentError(
        "$caller: $(fe.kind) #$(fe.id) has no boundary list"))
    bounds=fe.args[i]
    bounds isa Vector || throw(ArgumentError(
        "$caller: $(fe.kind) #$(fe.id) boundary list is malformed"))
    isempty(bounds) && throw(ArgumentError(
        "$caller: $(fe.kind) #$(fe.id) has no face boundaries"))
    surf=nothing; sense=true
    if fe.kind!="FACE"
        length(fe.args)>=i+2 || throw(ArgumentError(
            "$caller: $(fe.kind) #$(fe.id) is missing its surface or sense flag"))
        surf=_deref_entity(entities,fe.args[i+1])
        surf===nothing && throw(ArgumentError(
            "$caller: $(fe.kind) #$(fe.id) references a missing surface"))
        flag=_brep_enum(fe.args[i+2])
        flag===nothing || (sense=flag)
    end
    rings=Vector{NTuple{3,Float64}}[]
    outer=Int[]
    straight=true
    for bref in bounds
        be=_deref_entity(entities,bref)
        (be!==nothing && be.kind in _STEP_BREP_BOUND_KINDS) || throw(ArgumentError(
            "$caller: $(fe.kind) #$(fe.id) boundary is not a FACE_BOUND/FACE_OUTER_BOUND"))
        length(be.args)>=3 || throw(ArgumentError(
            "$caller: $(be.kind) #$(be.id) is truncated"))
        loop=_deref_entity(entities,be.args[2])
        loop===nothing && throw(ArgumentError(
            "$caller: $(be.kind) #$(be.id) references a missing loop"))
        ring,st=_step_loop_ring(entities,loop,curvekinds,caller)
        straight &= st
        ring===nothing && return nothing,surf,sense,straight
        flag=_brep_enum(be.args[3])
        flag===nothing || flag || reverse!(ring)
        push!(rings,ring)
        be.kind=="FACE_OUTER_BOUND" && push!(outer,length(rings))
    end
    if length(rings)>1
        length(outer)<=1 || throw(ArgumentError(
            "$caller: holed face #$(fe.id) declares multiple FACE_OUTER_BOUND wires"))
        if isempty(outer)
            # Closed-circle wires reduce to a single shared vertex and are
            # reordered by the curved-trim certificate instead.
            all(ring->length(ring)>=3,rings) &&
                (rings=_brep_face_outer_wire_order(rings,caller))
        else
            index=only(outer)
            rings=vcat(rings[index:index],rings[1:index-1],rings[index+1:end])
        end
    end
    return rings,surf,sense,straight
end

# The vector follows the traversal and has magnitude twice the projected
# area. Work near the wire to retain small features far from the origin.
function _newell_normal(ring::AbstractVector{<:NTuple{3}})
    nx=ny=nz=0.0; n=length(ring)
    n<3 && return (nx,ny,nz)
    origin=first(ring)
    p=_brep_vsub(ring[2],origin)
    for i in 3:n
        q=_brep_vsub(ring[i],origin)
        x,y,z=_brep_vcross(p,q)
        nx+=x; ny+=y; nz+=z
        p=q
    end
    return (nx,ny,nz)
end

function _ring_scale(ring::AbstractVector{<:NTuple{3}})
    p0=ring[1]; s=0.0
    for p in ring
        d=_brep_vsub(p,p0)
        s=max(s,_brep_vdot(d,d))
    end
    return sqrt(s)
end

function _check_coplanar(ring,nrm,p0,tol,fid,caller)
    for p in ring
        d=abs(_brep_vdot(_brep_vsub(p,p0),nrm))
        (isfinite(d) && d<=tol) || throw(ArgumentError(
            "$caller: face #$fid is not planar (vertex off its plane by $d)"))
    end
    return nothing
end

# Coplanarity check for a bare polygonal FACE (no surface record).
function _check_poly_face(ring,fid,caller)
    nv=_newell_normal(ring)
    nn=sqrt(_brep_vdot(nv,nv))
    scale=_ring_scale(ring)
    (isfinite(nn) && nn>1e-12*scale*scale) || throw(ArgumentError(
        "$caller: face #$fid boundary is degenerate (zero area)"))
    nrm=(nv[1]/nn,nv[2]/nn,nv[3]/nn)
    _check_coplanar(ring,nrm,ring[1],1e-9*max(scale,1.0),fid,caller)
    return nothing
end

function _check_plane_face(entities,surf,ring,sense,fid,caller)
    plcref=_first_ref(surf.args)
    plcref===nothing && throw(ArgumentError(
        "$caller: PLANE #$(surf.id) has no placement"))
    p0=_deref_point(entities,plcref)
    p0===nothing && throw(ArgumentError(
        "$caller: PLANE #$(surf.id) has no location point"))
    z=_deref_direction(entities,plcref)
    z===nothing && throw(ArgumentError(
        "$caller: PLANE #$(surf.id) has no axis direction"))
    nrm=_brep_vunit(z,caller)
    scale=_ring_scale(ring)
    _check_coplanar(ring,nrm,p0,1e-9*max(scale,1.0),fid,caller)
    nv=_newell_normal(ring)
    (isfinite(_brep_vdot(nv,nv)) && _brep_vdot(nv,nv)>0) || throw(ArgumentError(
        "$caller: face #$fid boundary is degenerate (zero area)"))
    _brep_vdot(nv,nrm)*(sense ? 1.0 : -1.0)>0 || throw(ArgumentError(
        "$caller: face #$fid boundary winding contradicts its PLANE normal/sense flag"))
    return nothing
end

_ring_degenerate(r)=all(p->p==first(r),r)
_rings_all_degenerate(rings)=isempty(rings) || all(_ring_degenerate,rings)

function _step_torus_params(entities,surf,caller)
    length(surf.args)>=3 || throw(ArgumentError(
        "$caller: TOROIDAL_SURFACE #$(surf.id) is truncated"))
    R=Float64(surf.args[end-1]); r=Float64(surf.args[end])
    (isfinite(R) && isfinite(r) && R>0 && r>0) || throw(ArgumentError(
        "$caller: TOROIDAL_SURFACE #$(surf.id) radii must be positive"))
    r<R || throw(ArgumentError(
        "$caller: TOROIDAL_SURFACE #$(surf.id) is not a ring torus (minor radius ≥ major radius)"))
    center=(0.0,0.0,0.0); z=(0.0,0.0,1.0); x=nothing
    plcref=_first_ref(surf.args)
    if plcref!==nothing
        plc=_deref_entity(entities,plcref)
        if plc!==nothing && plc.kind=="AXIS2_PLACEMENT_3D"
            p=_deref_point(entities,_first_ref(plc.args))
            p===nothing || (center=p)
            refs=_step_axis2_refs(plc)
            if length(refs)>=2
                d=_deref_direction(entities,refs[2]); d===nothing || (z=d)
            end
            if length(refs)>=3
                x=_deref_direction(entities,refs[3])
            end
        end
    end
    all(isfinite,center) || throw(ArgumentError(
        "$caller: TOROIDAL_SURFACE #$(surf.id) has a non-finite center"))
    return center,z,x,R,r
end

function _as_torus(entities)
    for ent in values(entities)
        ent.kind=="TOROIDAL_SURFACE" || continue
        return _step_torus_params(entities,ent,"import_step")
    end
    return nothing
end

function _step_torus_face(entities,surf,fill,caller)
    center,z,x,R,r=_step_torus_params(entities,surf,caller)
    surface=_torus_surface(center,z,x,R,r,caller)
    return fill ? _filled(surface,caller) : surface
end

function _step_sphere_params(entities,surf,caller)
    length(surf.args)>=3 || throw(ArgumentError(
        "$caller: SPHERICAL_SURFACE #$(surf.id) is truncated"))
    R=Float64(surf.args[end])
    (isfinite(R) && R>0) || throw(ArgumentError(
        "$caller: SPHERICAL_SURFACE #$(surf.id) radius must be positive"))
    center=(0.0,0.0,0.0); z=(0.0,0.0,1.0)
    plcref=_first_ref(surf.args)
    if plcref!==nothing
        plc=_deref_entity(entities,plcref)
        if plc!==nothing && plc.kind=="AXIS2_PLACEMENT_3D"
            p=_deref_point(entities,_first_ref(plc.args))
            p===nothing || (center=p)
            refs=_step_axis2_refs(plc)
            if length(refs)>=2
                d=_deref_direction(entities,refs[2]); d===nothing || (z=d)
            end
        end
    end
    all(isfinite,center) || throw(ArgumentError(
        "$caller: SPHERICAL_SURFACE #$(surf.id) has a non-finite center"))
    return center,_brep_vunit(z,caller),R
end

# OCC can serialize a whole sphere without any edge or seam. Its only
# boundary is a VERTEX_LOOP at one placement pole. This certificate applies
# only to the single-face solid, never to an EDGE_LOOP with missing edges.
function _step_vertex_loop_sphere(entities,brep,caller;radius_scale=1.0)
    brep.kind=="MANIFOLD_SOLID_BREP" && length(brep.args)==2 || return nothing
    shell=_deref_entity(entities,brep.args[2])
    shell!==nothing && shell.kind=="CLOSED_SHELL" && length(shell.args)==2 &&
        shell.args[2] isa Vector && length(shell.args[2])==1 || return nothing
    face=_deref_entity(entities,only(shell.args[2]))
    face!==nothing && face.kind=="ADVANCED_FACE" && length(face.args)==4 &&
        face.args[2] isa Vector && length(face.args[2])==1 || return nothing
    surf=_deref_entity(entities,face.args[3])
    surf!==nothing && surf.kind=="SPHERICAL_SURFACE" || return nothing
    bound=_deref_entity(entities,only(face.args[2]))
    bound!==nothing && bound.kind in _STEP_BREP_BOUND_KINDS &&
        length(bound.args)==3 || return nothing
    loop=_deref_entity(entities,bound.args[2])
    loop!==nothing && loop.kind=="VERTEX_LOOP" || return nothing
    _brep_enum(face.args[4])===true && _brep_enum(bound.args[3])!==nothing &&
        length(loop.args)==2 || throw(ArgumentError(
            "$caller: malformed spherical VERTEX_LOOP boundary on face #$(face.id)"))
    vertex=_step_occurrence_entity(entities,loop.args[2],"VERTEX_POINT")
    length(vertex.args)==2 || throw(ArgumentError(
        "$caller: malformed VERTEX_POINT #$(vertex.id)"))
    p=_step_occurrence_vector(
        _step_occurrence_entity(entities,vertex.args[2],"CARTESIAN_POINT"),"pole")
    length(surf.args)==3 && surf.args[3] isa Real && !(surf.args[3] isa Bool) ||
        throw(ArgumentError("$caller: malformed SPHERICAL_SURFACE #$(surf.id)"))
    r=Float64(surf.args[3])*radius_scale
    isfinite(r) && r>0 || throw(ArgumentError(
        "$caller: SPHERICAL_SURFACE #$(surf.id) radius must be finite and positive"))
    center,frame=_step_occurrence_frame(entities,surf.args[2])
    delta=_brep_vsub(p,center)
    any(sign->hypot(ntuple(i->delta[i]-sign*r*frame[3][i],3)...)<=1e-9*r,(-1,1)) ||
        throw(ArgumentError("$caller: VERTEX_LOOP #$(loop.id) is not at a sphere pole"))
    return center,frame,r
end

# A single SPHERICAL_SURFACE face with edge loops covers the sphere when every
# boundary vertex collapses onto the two poles and at least one ring traverses
# both — the seam-plus-degenerate-poles closed-face layout. Any non-pole
# vertex marks a genuine trim (cap, equator, wavy boundary) which stays
# unsupported rather than guessing at covered area.
function _step_sphere_cover(rings,center,z,R)
    isempty(rings) && return false
    south=ntuple(i->center[i]-R*z[i],3);north=ntuple(i->center[i]+R*z[i],3)
    tol=1e-9*max(R,1.0);seen_south=false;seen_north=false
    for ring in rings
        for point in ring
            on_south=sum((point[i]-south[i])^2 for i in 1:3)<=tol*tol
            on_north=sum((point[i]-north[i])^2 for i in 1:3)<=tol*tol
            (on_south || on_north) || return false
            seen_south |= on_south;seen_north |= on_north
        end
    end
    return seen_south && seen_north
end

function _step_cylinder_params(entities,surf,caller)
    length(surf.args)>=3 || throw(ArgumentError(
        "$caller: CYLINDRICAL_SURFACE #$(surf.id) is truncated"))
    R=Float64(surf.args[end])
    (isfinite(R) && R>0) || throw(ArgumentError(
        "$caller: CYLINDRICAL_SURFACE #$(surf.id) radius must be positive"))
    center=(0.0,0.0,0.0); z=(0.0,0.0,1.0)
    plcref=_first_ref(surf.args)
    if plcref!==nothing
        plc=_deref_entity(entities,plcref)
        if plc!==nothing && plc.kind=="AXIS2_PLACEMENT_3D"
            p=_deref_point(entities,_first_ref(plc.args))
            p===nothing || (center=p)
            refs=_step_axis2_refs(plc)
            if length(refs)>=2
                d=_deref_direction(entities,refs[2]); d===nothing || (z=d)
            end
        end
    end
    all(isfinite,center) || throw(ArgumentError(
        "$caller: CYLINDRICAL_SURFACE #$(surf.id) has a non-finite center"))
    return center,_brep_vunit(z,caller),R
end

function _step_plane_frame(entities,surf,caller)
    plcref=_first_ref(surf.args)
    plcref===nothing && throw(ArgumentError(
        "$caller: PLANE #$(surf.id) has no placement"))
    p0=_deref_point(entities,plcref)
    p0===nothing && throw(ArgumentError(
        "$caller: PLANE #$(surf.id) has no location point"))
    z=_deref_direction(entities,plcref)
    z===nothing && throw(ArgumentError(
        "$caller: PLANE #$(surf.id) has no axis direction"))
    all(isfinite,p0) || throw(ArgumentError(
        "$caller: PLANE #$(surf.id) has a non-finite location"))
    return p0,_brep_vunit(z,caller)
end

# Resolve an edge geometry record through SEAM_CURVE/SURFACE_CURVE-style
# wrappers to its innermost curve entity, mirroring _step_straight_edge.
function _step_curve_base(entities,ent,depth)
    ent===nothing && return nothing
    ent.kind=="LINE" && return ent
    if depth<8 && ent.kind in _STEP_BREP_WRAP_KINDS
        return _step_curve_base(entities,
            _deref_entity(entities,_first_ref(ent.args)),depth+1)
    end
    return ent
end

# Per-bound edge inventory for curved-face certificates: every bound must be
# an EDGE_LOOP over ORIENTED_EDGEs; each edge yields its oriented endpoint
# vertices and innermost curve record.
function _step_face_edge_bounds(entities,fe,curvekinds,caller)
    i=_skip_name(fe.args)
    bounds=fe.args[i]
    bounds isa Vector || throw(ArgumentError(
        "$caller: $(fe.kind) #$(fe.id) boundary list is malformed"))
    isempty(bounds) && throw(ArgumentError(
        "$caller: $(fe.kind) #$(fe.id) has no face boundaries"))
    out=Tuple{NTuple{3,Float64},NTuple{3,Float64},Union{Nothing,StepEntity}}[]
    for bref in bounds
        be=_deref_entity(entities,bref)
        (be!==nothing && be.kind in _STEP_BREP_BOUND_KINDS) || throw(ArgumentError(
            "$caller: $(fe.kind) #$(fe.id) boundary is not a FACE_BOUND/FACE_OUTER_BOUND"))
        loop=_deref_entity(entities,be.args[2])
        (loop!==nothing && loop.kind=="EDGE_LOOP") || throw(ArgumentError(
            "$caller: curved-face certificate requires EDGE_LOOP bounds; saw "*
            "$(loop===nothing ? "a missing loop" : loop.kind)"))
        j=_skip_name(loop.args)
        refs=loop.args[j]
        refs isa Vector || throw(ArgumentError(
            "$caller: EDGE_LOOP #$(loop.id) member list is malformed"))
        for r in refs
            oe=_deref_entity(entities,r)
            (oe!==nothing && oe.kind=="ORIENTED_EDGE") || throw(ArgumentError(
                "$caller: EDGE_LOOP #$(loop.id) member is not an ORIENTED_EDGE"))
            (v1,v2),_,curve=_step_oriented_edge(entities,oe,curvekinds,caller)
            base=_step_curve_base(entities,curve,0)
            base===nothing && throw(ArgumentError(
                "$caller: EDGE_CURVE geometry of ORIENTED_EDGE #$(oe.id) is unresolvable"))
            push!(out,(v1,v2,base))
        end
    end
    return out
end

function _step_circle_frame(entities,ent,caller)
    length(ent.args)>=3 || throw(ArgumentError(
        "$caller: CIRCLE #$(ent.id) is truncated"))
    r=Float64(ent.args[end])
    (isfinite(r) && r>0) || throw(ArgumentError(
        "$caller: CIRCLE #$(ent.id) radius must be positive"))
    center=(0.0,0.0,0.0); z=(0.0,0.0,1.0)
    plcref=_first_ref(ent.args)
    if plcref!==nothing
        plc=_deref_entity(entities,plcref)
        if plc!==nothing && plc.kind=="AXIS2_PLACEMENT_3D"
            p=_deref_point(entities,_first_ref(plc.args))
            p===nothing || (center=p)
            refs=_step_axis2_refs(plc)
            if length(refs)>=2
                d=_deref_direction(entities,refs[2]); d===nothing || (z=d)
            end
        end
    end
    all(isfinite,center) || throw(ArgumentError(
        "$caller: CIRCLE #$(ent.id) has a non-finite center"))
    return center,_brep_vunit(z,caller),r
end

function _brep_axis_dist(p,c,z)
    d=_brep_vsub(p,c);t=_brep_vdot(d,z)
    w=(d[1]-t*z[1],d[2]-t*z[2],d[3]-t*z[3])
    return sqrt(_brep_vdot(w,w))
end

# A 3-face closed shell — one CYLINDRICAL_SURFACE lateral face and two PLANE
# caps — covers a full finite cylinder only when the lateral bounds are rim
# circles (closed EDGE_CURVEs whose CIRCLE records sit on the cylinder axis
# with matching radius and perpendicular planes) joined by optional axial
# seam segments, and each cap bounds closed circles sharing one rim. Anything
# else is a genuine trim and stays unsupported. Returns nothing when the face
# inventory is not this shape; throws on certified mismatches.
function _step_cylinder_shell(entities,faces,curvekinds,caller)
    length(faces)==3 || return nothing
    cyl_index=0;plane_indices=Int[]
    for (i,face) in enumerate(faces)
        face.surf===nothing && return nothing
        if face.surf.kind=="CYLINDRICAL_SURFACE"
            cyl_index==0 || return nothing; cyl_index=i
        elseif face.surf.kind=="PLANE"
            push!(plane_indices,i)
        else
            return nothing
        end
    end
    (cyl_index!=0 && length(plane_indices)==2) || return nothing
    all(f->f.rings!==nothing,faces) || return nothing
    cyl_face=faces[cyl_index]
    c0,z,R=_step_cylinder_params(entities,cyl_face.surf,caller)
    tol=1e-9*max(R,1.0);atol=1e-9

    fe=_deref_entity(entities,(:ref,cyl_face.id))
    fe===nothing && throw(ArgumentError(
        "$caller: cylindrical face #$(cyl_face.id) record is missing"))
    edges=_step_face_edge_bounds(entities,fe,curvekinds,caller)

    # Rim circles: closed EDGE_CURVEs over CIRCLEs centred on the axis with
    # radius R and axial normal. Axial seams: open segments parallel to the
    # axis joining one rim point to the other.
    qc=NTuple{3,Float64}[]
    for (v1,v2,base) in edges
        if base.kind=="CIRCLE"
            v1==v2 || throw(ArgumentError(
                "$caller: CIRCLE boundary edge of cylindrical face #"*
                "$(cyl_face.id) is a partial arc — trimmed cylinders unsupported"))
            center,cn,cr=_step_circle_frame(entities,base,caller)
            abs(cr-R)<=tol || throw(ArgumentError(
                "$caller: rim CIRCLE #$(base.id) radius does not match the "*
                "cylindrical surface"))
            abs(_brep_vdot(cn,z))>=1.0-atol || throw(ArgumentError(
                "$caller: rim CIRCLE #$(base.id) is not perpendicular to the "*
                "cylinder axis"))
            _brep_axis_dist(center,c0,z)<=tol || throw(ArgumentError(
                "$caller: rim CIRCLE #$(base.id) center is off the cylinder axis"))
            abs(sqrt(_brep_vdot(_brep_vsub(v1,center),_brep_vsub(v1,center)))-cr)<=tol ||
                throw(ArgumentError(
                    "$caller: rim CIRCLE #$(base.id) vertex is off the circle"))
            all(q->sqrt(_brep_vdot(_brep_vsub(q,center),_brep_vsub(q,center)))>tol,qc) &&
                push!(qc,center)
        elseif base.kind=="LINE"
            if v1==v2
                throw(ArgumentError(
                    "$caller: seam LINE edge of cylindrical face #"*
                    "$(cyl_face.id) is closed — expected an axial connector"))
            end
            d=_brep_vsub(v2,v1)
            abs(_brep_vdot(_brep_vunit(d,caller),z))>=1.0-atol || throw(ArgumentError(
                "$caller: seam edge of cylindrical face #$(cyl_face.id) is "*
                "not parallel to the cylinder axis"))
        else
            push!(curvekinds,base.kind)
            return nothing
        end
    end
    length(qc)==2 || throw(ArgumentError(
        "$caller: cylindrical face #$(cyl_face.id) does not bound exactly two "*
        "rim circles — trimmed cylinders unsupported"))

    # Every lateral vertex lies on the surface on one of the two rims.
    vertices=NTuple{3,Float64}[]
    for ring in cyl_face.rings, p in ring
        all(q->q!=p,vertices) && push!(vertices,p)
    end
    for p in vertices
        abs(_brep_axis_dist(p,c0,z)-R)<=tol || throw(ArgumentError(
            "$caller: cylindrical face #$(cyl_face.id) boundary vertex is "*
            "off the cylindrical surface"))
        any(q->abs(_brep_vdot(_brep_vsub(p,q),z))<=tol,qc) || throw(ArgumentError(
            "$caller: cylindrical face #$(cyl_face.id) boundary vertex is off "*
            "both rim circles"))
    end

    # Caps: each bounds only closed circles sharing one rim, and its PLANE
    # contains that rim's centre with an axial normal.
    covered=falses(2)
    for pi in plane_indices
        cap=faces[pi]
        pfe=_deref_entity(entities,(:ref,cap.id))
        pfe===nothing && throw(ArgumentError(
            "$caller: cap face #$(cap.id) record is missing"))
        cedges=_step_face_edge_bounds(entities,pfe,curvekinds,caller)
        rim=0
        for (v1,v2,base) in cedges
            base.kind=="CIRCLE" || (push!(curvekinds,base.kind); return nothing)
            v1==v2 || throw(ArgumentError(
                "$caller: cap boundary of cylindrical shell face #$(cap.id) "*
                "is a partial arc"))
            center,cn,cr=_step_circle_frame(entities,base,caller)
            j=findfirst(q->_brep_axis_dist(q,center,z)<=tol &&
                        abs(_brep_vdot(_brep_vsub(q,center),z))<=tol,qc)
            j===nothing && throw(ArgumentError(
                "$caller: cap CIRCLE #$(base.id) does not close a cylinder rim"))
            rim==0 || rim==j || throw(ArgumentError(
                "$caller: cap of cylindrical shell face #$(cap.id) bounds "*
                "both rim planes"))
            rim=j
            abs(cr-R)<=tol || throw(ArgumentError(
                "$caller: cap CIRCLE #$(base.id) radius does not match the rim"))
            abs(_brep_vdot(cn,z))>=1.0-atol || throw(ArgumentError(
                "$caller: cap CIRCLE #$(base.id) is not perpendicular to the "*
                "cylinder axis"))
            abs(sqrt(_brep_vdot(_brep_vsub(v1,center),_brep_vsub(v1,center)))-cr)<=tol ||
                throw(ArgumentError(
                    "$caller: cap CIRCLE #$(base.id) vertex is off the circle"))
        end
        rim!=0 || throw(ArgumentError(
            "$caller: cap of cylindrical shell face #$(cap.id) bounds no rim"))
        p0,pn=_step_plane_frame(entities,cap.surf,caller)
        qc_i=qc[rim]
        abs(_brep_vdot(pn,z))>=1.0-atol || throw(ArgumentError(
            "$caller: cap PLANE #$(cap.surf.id) is not perpendicular to the "*
            "cylinder axis"))
        abs(_brep_vdot(_brep_vsub(qc_i,p0),pn))<=tol || throw(ArgumentError(
            "$caller: cap PLANE #$(cap.surf.id) does not contain its rim circle"))
        covered[rim]=true
    end
    all(covered) || throw(ArgumentError(
        "$caller: cylindrical shell caps do not close both rims"))

    t_lo=minimum(_brep_vdot(_brep_vsub(q,c0),z) for q in qc)
    t_hi=maximum(_brep_vdot(_brep_vsub(q,c0),z) for q in qc)
    base_center=(c0[1]+t_lo*z[1],c0[2]+t_lo*z[2],c0[3]+t_lo*z[3])
    return cylinder_surface(base_center,z,R,t_hi-t_lo)
end

# ── trimmed cylindrical sector ────────────────────────────────────────────────

# Cylinder placement including the reference X axis: the canonical rim grid of
# a trimmed sector is measured about (x,y) in the surface's own frame, so a
# rotated placement produces the correct angular window.
function _step_cylinder_frame(entities,surf,caller)
    length(surf.args)>=3 || throw(ArgumentError(
        "$caller: CYLINDRICAL_SURFACE #$(surf.id) is truncated"))
    R=Float64(surf.args[end])
    (isfinite(R) && R>0) || throw(ArgumentError(
        "$caller: CYLINDRICAL_SURFACE #$(surf.id) radius must be positive"))
    center=(0.0,0.0,0.0); z=(0.0,0.0,1.0); x=nothing
    plcref=_first_ref(surf.args)
    if plcref!==nothing
        plc=_deref_entity(entities,plcref)
        if plc!==nothing && plc.kind=="AXIS2_PLACEMENT_3D"
            p=_deref_point(entities,_first_ref(plc.args))
            p===nothing || (center=p)
            refs=_step_axis2_refs(plc)
            if length(refs)>=2
                d=_deref_direction(entities,refs[2]); d===nothing || (z=d)
            end
            if length(refs)>=3
                x=_deref_direction(entities,refs[3])
            end
        end
    end
    all(isfinite,center) || throw(ArgumentError(
        "$caller: CYLINDRICAL_SURFACE #$(surf.id) has a non-finite center"))
    z=_brep_vunit(z,caller)
    x=x===nothing ? _brep_default_x(z,caller) : _brep_ortho(x,z,caller)
    y=_brep_vcross(z,x)
    return center,z,x,y,R
end

# CIRCLE placement including its in-plane orthonormal axes; a missing ref dir
# falls back to the deterministic perpendicular, matching the frame rule used
# by the torus certificate.
function _step_circle_frame_full(entities,ent,caller)
    length(ent.args)>=3 || throw(ArgumentError(
        "$caller: CIRCLE #$(ent.id) is truncated"))
    r=Float64(ent.args[end])
    (isfinite(r) && r>0) || throw(ArgumentError(
        "$caller: CIRCLE #$(ent.id) radius must be positive"))
    center=(0.0,0.0,0.0); z=(0.0,0.0,1.0); x=nothing
    plcref=_first_ref(ent.args)
    if plcref!==nothing
        plc=_deref_entity(entities,plcref)
        if plc!==nothing && plc.kind=="AXIS2_PLACEMENT_3D"
            p=_deref_point(entities,_first_ref(plc.args))
            p===nothing || (center=p)
            refs=_step_axis2_refs(plc)
            if length(refs)>=2
                d=_deref_direction(entities,refs[2]); d===nothing || (z=d)
            end
            if length(refs)>=3
                x=_deref_direction(entities,refs[3])
            end
        end
    end
    all(isfinite,center) || throw(ArgumentError(
        "$caller: CIRCLE #$(ent.id) has a non-finite center"))
    z=_brep_vunit(z,caller)
    x=x===nothing ? _brep_default_x(z,caller) : _brep_ortho(x,z,caller)
    y=_brep_vcross(z,x)
    return center,z,x,y,r
end

# ELLIPSE placement: center, unit normal, in-plane orthonormal axes and the
# semi-radii (r1 along x, r2 along y, in the entity's authored axis order —
# STEP parameterizes p(theta)=center+r1*cos(theta)*x+r2*sin(theta)*y).
function _step_ellipse_frame_full(entities,ent,caller)
    length(ent.args)>=3 || throw(ArgumentError(
        "$caller: ELLIPSE #$(ent.id) is truncated"))
    r1=Float64(ent.args[end-1]); r2=Float64(ent.args[end])
    (isfinite(r1) && r1>0 && isfinite(r2) && r2>0) || throw(ArgumentError(
        "$caller: ELLIPSE #$(ent.id) semi-radii must be positive"))
    center=(0.0,0.0,0.0); z=(0.0,0.0,1.0); x=nothing
    plcref=_first_ref(ent.args)
    if plcref!==nothing
        plc=_deref_entity(entities,plcref)
        if plc!==nothing && plc.kind=="AXIS2_PLACEMENT_3D"
            p=_deref_point(entities,_first_ref(plc.args))
            p===nothing || (center=p)
            refs=_step_axis2_refs(plc)
            if length(refs)>=2
                d=_deref_direction(entities,refs[2]); d===nothing || (z=d)
            end
            if length(refs)>=3
                x=_deref_direction(entities,refs[3])
            end
        end
    end
    all(isfinite,center) || throw(ArgumentError(
        "$caller: ELLIPSE #$(ent.id) has a non-finite center"))
    z=_brep_vunit(z,caller)
    x=x===nothing ? _brep_default_x(z,caller) : _brep_ortho(x,z,caller)
    y=_brep_vcross(z,x)
    return (center=center,nr=z,x=x,y=y,r1=r1,r2=r2)
end

const _BREP_EDGE_USE=NamedTuple{(:ec,:v1,:v2,:base,:fwd),
    Tuple{StepEntity,NTuple{3,Float64},NTuple{3,Float64},StepEntity,Bool}}

# Per-bound ordered edge uses of one face: each bound must be an EDGE_LOOP over
# ORIENTED_EDGEs; a use carries its EDGE_CURVE entity, the traversal endpoints
# (ORIENTED_EDGE flag applied) and the innermost curve record. This mirrors
# _step_face_edge_bounds but keeps bound grouping and edge identity so the
# trimmed-sector certificate can reason about shared-edge incidence.
function _step_face_bound_uses(entities,fe,curvekinds,caller)
    i=_skip_name(fe.args)
    bounds=fe.args[i]
    bounds isa Vector || throw(ArgumentError(
        "$caller: $(fe.kind) #$(fe.id) boundary list is malformed"))
    isempty(bounds) && throw(ArgumentError(
        "$caller: $(fe.kind) #$(fe.id) has no face boundaries"))
    out=Vector{_BREP_EDGE_USE}[]
    for bref in bounds
        be=_deref_entity(entities,bref)
        (be!==nothing && be.kind in _STEP_BREP_BOUND_KINDS) || throw(ArgumentError(
            "$caller: $(fe.kind) #$(fe.id) boundary is not a FACE_BOUND/FACE_OUTER_BOUND"))
        loop=_deref_entity(entities,be.args[2])
        (loop!==nothing && loop.kind=="EDGE_LOOP") || throw(ArgumentError(
            "$caller: curved-face certificate requires EDGE_LOOP bounds; saw "*
            "$(loop===nothing ? "a missing loop" : loop.kind)"))
        j=_skip_name(loop.args)
        refs=loop.args[j]
        refs isa Vector || throw(ArgumentError(
            "$caller: EDGE_LOOP #$(loop.id) member list is malformed"))
        uses=_BREP_EDGE_USE[]
        for r in refs
            oe=_deref_entity(entities,r)
            (oe!==nothing && oe.kind=="ORIENTED_EDGE") || throw(ArgumentError(
                "$caller: EDGE_LOOP #$(loop.id) member is not an ORIENTED_EDGE"))
            ecref=nothing
            for a in oe.args
                a isa Tuple && a[1]===:ref && (ecref=a)
            end
            ec=_deref_entity(entities,ecref)
            (ec!==nothing && ec.kind=="EDGE_CURVE") || throw(ArgumentError(
                "$caller: ORIENTED_EDGE #$(oe.id) does not reference an EDGE_CURVE"))
            (v1,v2),_,curve,eflag=_step_oriented_edge(entities,oe,curvekinds,caller)
            base=_step_curve_base(entities,curve,0)
            base===nothing && throw(ArgumentError(
                "$caller: EDGE_CURVE geometry of ORIENTED_EDGE #$(oe.id) is unresolvable"))
            push!(uses,(ec=ec,v1=v1,v2=v2,base=base,fwd=eflag))
        end
        push!(out,uses)
    end
    return out
end

# Rim-arc certificate for the trimmed sector: an open EDGE_CURVE whose
# resolved CIRCLE is coaxial with the certified cylinder at radius R. Returns
# (rim, lo, span) — the arc's axial coordinate and the CCW angular window
# [lo, lo+span] it covers, measured in the cylinder's own (x,y) frame. The
# parametric span comes from the CIRCLE's own placement; the EDGE_CURVE
# same_sense flag selects which of the complementary arcs is covered — for
# same_sense the param-forward arc runs vs→ve, otherwise ve→vs — and the
# circle axis's sign relative to the cylinder axis converts it to the CCW
# window. The trailing consistency check pins the coverage endpoints to the
# actual vertices so a flipped frame cannot alias the complement.
function _step_cyl_rim_arc(entities,use,c0,z,x,y,R,tol,atol,caller)
    ec=use.ec; base=use.base
    length(ec.args)>=4 || throw(ArgumentError(
        "$caller: EDGE_CURVE #$(ec.id) is truncated"))
    vs=_step_vertex_point(entities,ec.args[2])
    ve=_step_vertex_point(entities,ec.args[3])
    (vs===nothing || ve===nothing) && throw(ArgumentError(
        "$caller: EDGE_CURVE #$(ec.id) has unresolvable vertex geometry"))
    vs!=ve || throw(ArgumentError(
        "$caller: closed CIRCLE rim edge #$(ec.id) — a full rim belongs to "*
        "the full-cylinder certificate"))
    sense=length(ec.args)>=5 ? _brep_enum(ec.args[5]) : nothing
    sense===nothing && (sense=true)
    center,nr,xr,yr,cr=_step_circle_frame_full(entities,base,caller)
    abs(cr-R)<=tol || throw(ArgumentError(
        "$caller: rim CIRCLE #$(base.id) radius does not match the "*
        "cylindrical surface"))
    nrz=_brep_vdot(nr,z)
    abs(nrz)>=1.0-atol || throw(ArgumentError(
        "$caller: rim CIRCLE #$(base.id) is not perpendicular to the "*
        "cylinder axis"))
    _brep_axis_dist(center,c0,z)<=tol || throw(ArgumentError(
        "$caller: rim CIRCLE #$(base.id) center is off the cylinder axis"))
    for v in (vs,ve)
        abs(_brep_axis_dist(v,c0,z)-R)<=tol || throw(ArgumentError(
            "$caller: rim arc EDGE_CURVE #$(ec.id) endpoint is off the "*
            "cylindrical surface"))
    end
    ta=atan(_brep_vdot(_brep_vsub(vs,center),yr),
            _brep_vdot(_brep_vsub(vs,center),xr))
    tb=atan(_brep_vdot(_brep_vsub(ve,center),yr),
            _brep_vdot(_brep_vsub(ve,center),xr))
    span=sense ? mod(tb-ta,2π) : mod(ta-tb,2π)
    (span>atol && span<2π-atol) || throw(ArgumentError(
        "$caller: rim arc EDGE_CURVE #$(ec.id) is degenerate"))
    th(p)=atan(_brep_vdot(_brep_vsub(p,c0),y),_brep_vdot(_brep_vsub(p,c0),x))
    sa,sb=th(vs),th(ve)
    forward=(nrz>0)==sense      # coverage CCW window starts at vs
    lo=forward ? sa : sb
    other=forward ? sb : sa
    err=mod(other-lo-span,2π); err>π && (err-=2π)
    abs(err)<=atol || throw(ArgumentError(
        "$caller: rim arc EDGE_CURVE #$(ec.id) frame does not span its "*
        "endpoints on the cylindrical surface"))
    return (rim=_brep_vdot(_brep_vsub(center,c0),z),lo=lo,span=span)
end

# Snap-deduplicate a flat position list: returns (nodes, canon) where canon[i]
# is the node index of pts[i]. Same sorted-cluster rule as _dedup_ring_nodes —
# only points within a relative 1e-9 tolerance merge.
function _dedup_positions(pts,caller)
    isempty(pts) && throw(ArgumentError("$caller: shell has no vertices"))
    tol=1e-9*max(_poly_scale(pts),1.0)
    order=sortperm(pts)
    canon=Vector{Int32}(undef,length(pts))
    nodes=NTuple{3,Float64}[]
    # Sorted-cluster merge: x is the primary sort key, so a cluster head can
    # only retire once p[1] outruns it — every head inside the x window stays
    # eligible on the remaining coordinates. Comparing only the latest head
    # splits a duplicated position whenever an (x,y,z±h) twin sorts between
    # two (x,y,z) copies, which is exactly the two-rim layout of a cylinder.
    heads=Int[]; lo=1
    for oi in order
        p=pts[oi]
        while lo<=length(heads) && nodes[heads[lo]][1]<p[1]-tol
            lo+=1
        end
        hit=0
        for k in lo:length(heads)
            q=nodes[heads[k]]
            if abs(p[1]-q[1])<=tol && abs(p[2]-q[2])<=tol && abs(p[3]-q[3])<=tol
                hit=heads[k]; break
            end
        end
        if hit==0
            push!(nodes,p); push!(heads,length(nodes)); hit=length(nodes)
        end
        canon[oi]=Int32(hit)
    end
    length(nodes)<=_BREP_MAX_SURFACE_NODES || throw(ArgumentError(
        "$caller: shell exceeds the surface node limit"))
    return nodes,canon
end

# A closed shell over exactly one CYLINDRICAL_SURFACE lateral face plus PLANE
# faces covers a trimmed cylindrical sector — the solid between two rim arcs,
# two cap half-disks/segments perpendicular to the axis and one or two
# vertical side walls — when:
#   * the lateral bounds are open rim arcs (certified coaxial CIRCLE edges of
#     radius R) tiled contiguously on exactly two rim heights plus axial seam
#     LINEs whose endpoints lie on the wall at the window ends;
#   * each PLANE face is a rim cap (⊥ axis at one rim height, bounded by rim
#     arcs of that rim and in-plane chords/radii) or a side wall (∥ axis,
#     bounded by lines whose vertices sit at the rim heights, with at least
#     one on-wall axial shared with the lateral face);
#   * every geometric edge is shared by exactly two faces — LINE edges by
#     canonical endpoint pair, rim arcs by angular coverage of the certified
#     window: every elementary interval between consecutive knots is covered
#     exactly twice (once by the lateral face, once by a cap).
# The emitted boundary welds one canonical rim grid — knot-aligned at every
# arc endpoint — so the wall rows and cap arc slices coincide bitwise; cap and
# wall polygons are ear-clipped and every triangle is oriented by a strict
# interior point. Returns nothing when the face inventory is not this shape;
# throws on certified mismatches.
function _step_partial_cylinder_shell(entities,faces,curvekinds,caller)
    cyl_index=0
    for (i,face) in enumerate(faces)
        face.surf===nothing && return nothing
        face.rings===nothing && return nothing
        if face.surf.kind=="CYLINDRICAL_SURFACE"
            cyl_index==0 || return nothing; cyl_index=i
        elseif face.surf.kind!="PLANE"
            return nothing
        end
    end
    (cyl_index!=0 && length(faces)>=4) || return nothing
    all(f->f.role==1,faces) || return nothing
    cyl_face=faces[cyl_index]
    c0,z,x,y,R=_step_cylinder_frame(entities,cyl_face.surf,caller)
    tol=1e-9*max(R,1.0); atol=1e-9
    # A trimmed sector's faces are simply connected; a second wire is a hole.
    all(f->length(f.rings)==1,faces) || throw(ArgumentError(
        "$caller: trimmed-cylinder shell face has multiple boundary wires — "*
        "holed faces unsupported"))

    fuses=Vector{_BREP_EDGE_USE}[]
    for face in faces
        fe=_deref_entity(entities,(:ref,face.id))
        fe===nothing && throw(ArgumentError(
            "$caller: face #$(face.id) record is missing"))
        push!(fuses,only(_step_face_bound_uses(entities,fe,curvekinds,caller)))
    end

    # ── lateral face: open rim arcs on two rim heights + axial seams ──────
    lat_arcs=NamedTuple{(:rim,:lo,:span),Tuple{Float64,Float64,Float64}}[]
    lat_axial=Tuple{NTuple{3,Float64},NTuple{3,Float64}}[]
    for u in fuses[cyl_index]
        if u.base.kind=="CIRCLE"
            a=_step_cyl_rim_arc(entities,u,c0,z,x,y,R,tol,atol,caller)
            push!(lat_arcs,(rim=a.rim,lo=a.lo,span=a.span))
        elseif u.base.kind=="LINE"
            u.v1!=u.v2 || throw(ArgumentError(
                "$caller: closed LINE edge #$(u.ec.id) of cylindrical face "*
                "#$(cyl_face.id) is not an axial seam"))
            d=_brep_vsub(u.v2,u.v1)
            abs(_brep_vdot(_brep_vunit(d,caller),z))>=1.0-atol ||
                throw(ArgumentError(
                    "$caller: seam edge #$(u.ec.id) of cylindrical face "*
                    "#$(cyl_face.id) is not parallel to the cylinder axis"))
            push!(lat_axial,(u.v1,u.v2))
        else
            push!(curvekinds,u.base.kind)
            return nothing
        end
    end
    isempty(lat_arcs) && throw(ArgumentError(
        "$caller: cylindrical face #$(cyl_face.id) bounds no rim arcs — "*
        "trimmed cylinders need arcs on both rims"))

    # Cluster the arc rim heights: exactly two distinct rims.
    ts=sort!([a.rim for a in lat_arcs])
    h0=first(ts); h1=last(ts)
    h1-h0>tol || throw(ArgumentError(
        "$caller: cylindrical face #$(cyl_face.id) rim arcs all share one "*
        "height — the lateral face cannot be a sector band"))
    for a in lat_arcs
        (abs(a.rim-h0)<=tol || abs(a.rim-h1)<=tol) || throw(ArgumentError(
            "$caller: cylindrical face #$(cyl_face.id) has rim arcs at more "*
            "than two heights"))
    end
    rim_h=(h0,h1)
    rim_c=( (c0[1]+h0*z[1],c0[2]+h0*z[2],c0[3]+h0*z[3]),
            (c0[1]+h1*z[1],c0[2]+h1*z[2],c0[3]+h1*z[3]) )
    rim_arcs=[eltype(lat_arcs)[],eltype(lat_arcs)[]]
    for a in lat_arcs
        push!(rim_arcs[abs(a.rim-h0)<=tol ? 1 : 2],a)
    end

    # Per rim the arcs must tile one contiguous angular window: sorted by
    # coverage start, every consecutive junction is zero-gap except exactly
    # one — the complement of the window. A rim tiled complete (split open
    # arcs spanning the full circle) is a full-cylinder layout variant —
    # flagged separately because its coincident slit faces cannot be emitted.
    windows=Tuple{Float64,Float64}[]
    for arcs in rim_arcs
        sort!(arcs,by=a->a.lo)
        W=sum(a.span for a in arcs)
        (W>atol && W<=2π+atol) || throw(ArgumentError(
            "$caller: cylindrical face #$(cyl_face.id) rim arcs do not bound "*
            "a proper window"))
        gaps=0; start=0.0
        for i in eachindex(arcs)
            nxt=i==length(arcs) ? arcs[1] : arcs[i+1]
            gap=mod(nxt.lo-(arcs[i].lo+arcs[i].span),2π)
            if gap>atol
                gaps+=1
                start=mod(nxt.lo,2π)
            end
        end
        gaps==1 || throw(ArgumentError(
            "$caller: cylindrical face #$(cyl_face.id) rim arcs overlap or "*
            "leave disjoint runs — not one trimmed window"))
        W<2π-atol || throw(ArgumentError(
            "$caller: cylindrical face #$(cyl_face.id) rim arcs tile the "*
            "complete circle — a split-rim full cylinder belongs to the "*
            "closed-rim layout"))
        push!(windows,(start,W))
    end
    th0,W=windows[1]
    dth=mod(windows[2][1]-th0,2π); dth>π && (dth-=2π)
    (abs(dth)<=atol && abs(windows[2][2]-W)<=atol) || throw(ArgumentError(
        "$caller: cylindrical face #$(cyl_face.id) rims do not bound the "*
        "same angular window"))
    th_of(p)=atan(_brep_vdot(_brep_vsub(p,c0),y),_brep_vdot(_brep_vsub(p,c0),x))
    # Angular offset into [0,W]: values just below the window start wrap past
    # 2π and snap to 0; values at the window end snap to W.
    offset(p)=(s=mod(th_of(p)-th0,2π);
               s>2π-atol ? 0.0 : (abs(s-W)<=atol ? W : s))
    for (v1,v2) in lat_axial
        for v in (v1,v2)
            abs(_brep_axis_dist(v,c0,z)-R)<=tol || throw(ArgumentError(
                "$caller: seam vertex of cylindrical face #$(cyl_face.id) "*
                "is off the cylindrical surface"))
            t=_brep_vdot(_brep_vsub(v,c0),z)
            (abs(t-h0)<=tol || abs(t-h1)<=tol) || throw(ArgumentError(
                "$caller: seam vertex of cylindrical face #$(cyl_face.id) "*
                "is off both rim planes"))
            s=offset(v)
            (s<=atol || abs(s-W)<=atol) || throw(ArgumentError(
                "$caller: seam edge of cylindrical face #$(cyl_face.id) "*
                "does not meet a trimmed window end"))
        end
        t1=_brep_vdot(_brep_vsub(v1,c0),z); t2=_brep_vdot(_brep_vsub(v2,c0),z)
        (abs(t1-h0)<=tol && abs(t2-h1)<=tol) ||
        (abs(t1-h1)<=tol && abs(t2-h0)<=tol) || throw(ArgumentError(
            "$caller: seam edge of cylindrical face #$(cyl_face.id) does "*
            "not join the two rims"))
        w1=_brep_vsub(v1,c0); w2=_brep_vsub(v2,c0)
        r1=(w1[1]-t1*z[1],w1[2]-t1*z[2],w1[3]-t1*z[3])
        r2=(w2[1]-t2*z[1],w2[2]-t2*z[2],w2[3]-t2*z[3])
        d=_brep_vsub(r1,r2)
        sqrt(_brep_vdot(d,d))<=tol || throw(ArgumentError(
            "$caller: seam edge of cylindrical face #$(cyl_face.id) is not "*
            "a straight generator of the wall"))
    end
    end_axial=[false,false]
    for (v1,v2) in lat_axial
        s=offset(v1)
        s<=atol && (end_axial[1]=true)
        abs(s-W)<=atol && (end_axial[2]=true)
    end
    all(end_axial) || throw(ArgumentError(
        "$caller: cylindrical face #$(cyl_face.id) does not close both "*
        "window ends with axial seams"))

    # ── planar faces: rim caps or axial side walls ────────────────────────
    cap_rim=Int[]; cap_i=Int[]; wall_i=Int[]
    cap_arcs=Vector{NamedTuple{(:rim,:lo,:span),Tuple{Float64,Float64,Float64}}}[]
    cap_lines=Vector{Tuple{NTuple{3,Float64},NTuple{3,Float64}}}[]
    for i in eachindex(faces)
        i==cyl_index && continue
        face=faces[i]
        p0,pn=_step_plane_frame(entities,face.surf,caller)
        pz=_brep_vdot(pn,z)
        if abs(pz)>=1.0-atol
            # Rim cap at whichever rim height its plane contains.
            t=_brep_vdot(_brep_vsub(p0,c0),z)
            rim=abs(t-h0)<=abs(t-h1) ? 1 : 2
            H=rim_h[rim]; C=rim_c[rim]
            abs(_brep_vdot(_brep_vsub(C,p0),pn))<=tol || throw(ArgumentError(
                "$caller: cap PLANE #$(face.surf.id) does not contain its "*
                "rim circle"))
            arcs=eltype(lat_arcs)[]; lines=Tuple{NTuple{3,Float64},NTuple{3,Float64}}[]
            for u in fuses[i]
                if u.base.kind=="CIRCLE"
                    a=_step_cyl_rim_arc(entities,u,c0,z,x,y,R,tol,atol,caller)
                    abs(a.rim-H)<=tol || throw(ArgumentError(
                        "$caller: cap face #$(face.id) rim arc #$(u.ec.id) "*
                        "does not lie in the cap's rim plane"))
                    slo=mod(a.lo-th0,2π); slo>2π-atol && (slo=0.0)
                    (slo>=-atol && slo+a.span<=W+atol) || throw(ArgumentError(
                        "$caller: cap arc #$(u.ec.id) extends past the "*
                        "trimmed window"))
                    push!(arcs,a)
                elseif u.base.kind=="LINE"
                    u.v1!=u.v2 || throw(ArgumentError(
                        "$caller: closed LINE edge #$(u.ec.id) of cap face "*
                        "#$(face.id)"))
                    for v in (u.v1,u.v2)
                        abs(_brep_vdot(_brep_vsub(v,c0),z)-H)<=tol ||
                            throw(ArgumentError(
                                "$caller: cap face #$(face.id) vertex is "*
                                "off its rim plane"))
                        _brep_axis_dist(v,c0,z)<=R+tol || throw(ArgumentError(
                            "$caller: cap face #$(face.id) vertex lies "*
                            "outside the rim disk"))
                        abs(_brep_vdot(_brep_vsub(v,p0),pn))<=tol ||
                            throw(ArgumentError(
                                "$caller: cap face #$(face.id) vertex is "*
                                "off its PLANE"))
                    end
                    d=_brep_vsub(u.v2,u.v1)
                    abs(_brep_vdot(_brep_vunit(d,caller),z))<=atol ||
                        throw(ArgumentError(
                            "$caller: cap edge #$(u.ec.id) of face "*
                            "#$(face.id) is not in the rim plane"))
                    push!(lines,(u.v1,u.v2))
                else
                    push!(curvekinds,u.base.kind)
                    return nothing
                end
            end
            isempty(arcs) && throw(ArgumentError(
                "$caller: cap face #$(face.id) bounds no rim arc"))
            isempty(lines) && throw(ArgumentError(
                "$caller: cap face #$(face.id) has no closing chord or "*
                "radius edge — a disk cap belongs to the full cylinder"))
            push!(cap_rim,rim); push!(cap_i,i)
            push!(cap_arcs,arcs); push!(cap_lines,lines)
        elseif abs(pz)<=atol
            # Vertical side wall: lines only, vertices at rim heights.
            onwall=false
            for u in fuses[i]
                u.base.kind=="LINE" || throw(ArgumentError(
                    "$caller: side wall face #$(face.id) carries a "*
                    "$(u.base.kind) edge — not a sector wall"))
                u.v1!=u.v2 || throw(ArgumentError(
                    "$caller: closed LINE edge #$(u.ec.id) of side wall "*
                    "face #$(face.id)"))
                d=_brep_vsub(u.v2,u.v1); ud=_brep_vunit(d,caller)
                dz=_brep_vdot(ud,z)
                (abs(dz)>=1.0-atol || abs(dz)<=atol) || throw(ArgumentError(
                    "$caller: side wall edge #$(u.ec.id) of face "*
                    "#$(face.id) is neither axial nor in a rim plane"))
                for v in (u.v1,u.v2)
                    t=_brep_vdot(_brep_vsub(v,c0),z)
                    (abs(t-h0)<=tol || abs(t-h1)<=tol) || throw(
                        ArgumentError(
                            "$caller: side wall face #$(face.id) vertex "*
                            "is off both rim planes"))
                    _brep_axis_dist(v,c0,z)<=R+tol || throw(ArgumentError(
                        "$caller: side wall face #$(face.id) vertex lies "*
                        "outside the cylinder"))
                    abs(_brep_vdot(_brep_vsub(v,p0),pn))<=tol || throw(
                        ArgumentError(
                            "$caller: side wall face #$(face.id) vertex "*
                            "is off its PLANE"))
                end
                if abs(dz)>=1.0-atol &&
                   abs(_brep_axis_dist(u.v1,c0,z)-R)<=tol
                    onwall=true
                end
            end
            onwall || throw(ArgumentError(
                "$caller: side wall face #$(face.id) is not bounded to the "*
                "cylindrical wall"))
            push!(wall_i,i)
        else
            throw(ArgumentError(
                "$caller: PLANE face #$(face.id) is neither a rim-plane cap "*
                "nor an axial side wall of the trimmed cylinder"))
        end
    end
    covered=[false,false]
    for rim in cap_rim; covered[rim]=true; end
    all(covered) || throw(ArgumentError(
        "$caller: trimmed-cylinder shell caps do not close both rims"))

    # ── shared-edge incidence ─────────────────────────────────────────────
    # Canonical vertices over every use endpoint; LINE edges pair by their
    # unordered endpoint key, rim arcs by angular coverage.
    vpos=NTuple{3,Float64}[]
    for us in fuses, u in us
        push!(vpos,u.v1); push!(vpos,u.v2)
    end
    vnodes,vcanon=_dedup_positions(vpos,caller)
    line_count=Dict{Tuple{Int32,Int32},Int}()
    k=0
    for (i,us) in enumerate(fuses), u in us
        if u.base.kind=="LINE"
            a=vcanon[2k+1]; b=vcanon[2k+2]
            key=a<b ? (a,b) : (b,a)
            line_count[key]=get(line_count,key,0)+1
        end
        k+=1
    end
    for (key,c) in line_count
        c==2 || throw(ArgumentError(
            "$caller: trimmed-cylinder shell edge $key is shared by $c "*
            "faces — the shell is not closed"))
    end
    # Angular knots: window ends plus every arc endpoint offset, snapped.
    knots=Float64[0.0,W]
    all_arcs=vcat(rim_arcs...,cap_arcs...)
    for a in all_arcs
        slo=mod(a.lo-th0,2π); slo>2π-atol && (slo=0.0)
        shi=slo+a.span
        push!(knots,slo<=atol ? 0.0 : (abs(slo-W)<=atol ? W : slo))
        push!(knots,abs(shi-W)<=atol ? W : shi)
    end
    sort!(knots)
    bk=Float64[knots[1]]
    for s in knots[2:end]
        s-bk[end]>atol && push!(bk,s)
    end
    (length(bk)>=2 && bk[1]==0.0 && abs(bk[end]-W)<=atol) || throw(ArgumentError(
        "$caller: trimmed-cylinder knot set is degenerate"))
    bk[end]=W
    K=length(bk)-1
    # Per rim, per elementary interval: exactly two covering arc uses.
    idxof(s)=(j=findfirst(b->abs(b-s)<=atol,bk);
              j===nothing && throw(ArgumentError(
                  "$caller: arc endpoint is not a window knot"));
              j)
    cov=[zeros(Int,K) for _ in 1:2]
    for rim in 1:2
        for a in rim_arcs[rim]
            slo=mod(a.lo-th0,2π); slo>2π-atol && (slo=0.0)
            i1=idxof(slo<=atol ? 0.0 : slo)
            i2=idxof(slo+a.span>=W-atol ? W : slo+a.span)
            i2>i1 || throw(ArgumentError(
                "$caller: rim arc coverage does not advance within the window"))
            for j in i1:i2-1; cov[rim][j]+=1; end
        end
    end
    for (ci,i) in enumerate(cap_i)
        for a in cap_arcs[ci]
            slo=mod(a.lo-th0,2π); slo>2π-atol && (slo=0.0)
            i1=idxof(slo<=atol ? 0.0 : slo)
            i2=idxof(slo+a.span>=W-atol ? W : slo+a.span)
            for j in i1:i2-1; cov[cap_rim[ci]][j]+=1; end
        end
    end
    for rim in 1:2, j in 1:K
        cov[rim][j]==2 || throw(ArgumentError(
            "$caller: rim $(rim) angular span $(bk[j])..$(bk[j+1]) is "*
            "covered by $(cov[rim][j]) faces — rim arcs are not shared "*
            "between the lateral face and its cap"))
    end

    # ── emission ──────────────────────────────────────────────────────────
    # Canonical rim grid: knots at every arc endpoint, subdivided uniformly.
    Nseg=[max(1,ceil(Int,_BREP_TORUS_NU*(bk[j+1]-bk[j])/(2π))) for j in 1:K]
    M=sum(Nseg)
    cum=Vector{Int}(undef,K+1); cum[1]=1
    for j in 1:K; cum[j+1]=cum[j]+Nseg[j]; end
    grid=Vector{Float64}(undef,M+1)
    k=1
    for j in 1:K
        for m in 0:Nseg[j]-1
            grid[k]=bk[j]+(bk[j+1]-bk[j])*m/Nseg[j]; k+=1
        end
    end
    grid[M+1]=W
    nn=_checked_brep_mul(2,M+1,caller,"trimmed cylinder node count")
    nn<=_BREP_MAX_SURFACE_NODES || throw(ArgumentError(
        "$caller: trimmed cylinder boundary exceeds the surface node limit"))

    pool=NTuple{3,Float64}[]
    row=Vector{Vector{Int}}(undef,2)
    for rim in 1:2
        idxs=Vector{Int}(undef,M+1)
        H=rim_h[rim]
        for kk in 1:M+1
            th=th0+grid[kk]; ct=cos(th); st=sin(th)
            push!(pool,(c0[1]+H*z[1]+R*(ct*x[1]+st*y[1]),
                        c0[2]+H*z[2]+R*(ct*x[2]+st*y[2]),
                        c0[3]+H*z[3]+R*(ct*x[3]+st*y[3])))
            idxs[kk]=length(pool)
        end
        row[rim]=idxs
    end
    nodeof(s)=(j=findfirst(b->abs(b-s)<=atol,bk);
               j===nothing && throw(ArgumentError(
                   "$caller: arc endpoint is not a window knot"));
               cum[j])
    # Cap polygons in traversal order: arc uses emit their canonical grid
    # slice (skipping the shared first node), line uses emit their end point.
    cap_rings=Vector{Int}[]
    for (ci,i) in enumerate(cap_i)
        rim=cap_rim[ci]; ring=Int[]
        for u in fuses[i]
            if u.base.kind=="CIRCLE"
                i1=nodeof(offset(u.v1)); i2=nodeof(offset(u.v2))
                if i2>i1
                    append!(ring,row[rim][i1+1:i2])
                else
                    append!(ring,row[rim][i2:i1-1][end:-1:1])
                end
            else
                push!(pool,u.v2); push!(ring,length(pool))
            end
        end
        push!(cap_rings,ring)
    end
    wall_rings=Vector{Int}[]
    for i in wall_i
        ring=Int[]
        for p in faces[i].rings[1]
            push!(pool,p); push!(ring,length(pool))
        end
        push!(wall_rings,ring)
    end
    nodes,canon=_dedup_positions(pool,caller)

    # Strict interior reference: midpoint of the mid-arc wall point and the
    # mean cap-chord point. Sector and segment cross-sections are both
    # star-shaped about it, so S lies strictly inside the solid.
    thmid=th0+W/2
    md=(R*cos(thmid),R*sin(thmid),0.0)
    koff=(0.0,0.0,0.0); kl=0
    for lines in cap_lines, (v1,v2) in lines, v in (v1,v2)
        t=_brep_vdot(_brep_vsub(v,c0),z)
        w=_brep_vsub(v,c0)
        o=(w[1]-t*z[1],w[2]-t*z[2],w[3]-t*z[3])
        koff=(koff[1]+o[1],koff[2]+o[2],koff[3]+o[3]); kl+=1
    end
    kl>0 || throw(ArgumentError(
        "$caller: trimmed cylinder has no cap chord — interior point undefined"))
    koff=(koff[1]/kl,koff[2]/kl,koff[3]/kl)
    hmid=(h0+h1)/2
    S=(c0[1]+hmid*z[1]+(md[1]+koff[1])/2,
       c0[2]+hmid*z[2]+(md[2]+koff[2])/2,
       c0[3]+hmid*z[3]+(md[3]+koff[3])/2)

    itris=NTuple{3,Int32}[]
    # Lateral wall: quad columns between the two rim rows.
    for kk in 1:M
        a=canon[row[1][kk]]; b=canon[row[1][kk+1]]
        c=canon[row[2][kk+1]]; d=canon[row[2][kk]]
        push!(itris,(a,b,c)); push!(itris,(a,c,d))
    end
    # Cap and side-wall polygons ear-clipped in their traversal order.
    for ring in cap_rings
        ir=Int32[]; prev=Int32(0)
        for pi in ring
            v=canon[pi]
            v!=prev && push!(ir,v); prev=v
        end
        length(ir)>1 && first(ir)==last(ir) && pop!(ir)
        _ear_clip!(itris,ir,nodes,caller)
    end
    for ring in wall_rings
        ir=Int32[]; prev=Int32(0)
        for pi in ring
            v=canon[pi]
            v!=prev && push!(ir,v); prev=v
        end
        length(ir)>1 && first(ir)==last(ir) && pop!(ir)
        _ear_clip!(itris,ir,nodes,caller)
    end
    length(itris)<=_BREP_MAX_SURFACE_TRIS || throw(ArgumentError(
        "$caller: trimmed cylinder boundary exceeds the surface triangle limit"))

    # Geometric outward orientation: a triangle's normal must agree with the
    # direction from the strict interior point to its centroid.
    tris=NTuple{3,Int32}[]
    for t in itris
        a,b,c=nodes[t[1]],nodes[t[2]],nodes[t[3]]
        n=_brep_vcross(_brep_vsub(b,a),_brep_vsub(c,a))
        cen=((a[1]+b[1]+c[1])/3,(a[2]+b[2]+c[2])/3,(a[3]+b[3]+c[3])/3)
        s=_brep_vdot(n,_brep_vsub(cen,S))
        abs(s)>1e-14 || throw(ArgumentError(
            "$caller: trimmed cylinder face normal is parallel to the "*
            "interior direction — degenerate orientation"))
        s>0 ? push!(tris,t) : push!(tris,(t[1],t[3],t[2]))
    end
    C=Matrix{Float64}(undef,3,length(nodes))
    for (i,p) in enumerate(nodes); C[:,i]=[p...]; end
    T=Matrix{Int32}(undef,3,length(tris))
    for (i,t) in enumerate(tris); T[:,i]=[t...]; end
    surface=Mesh(C;tris=T)
    diag=validate(surface)
    diag.ok || throw(ErrorException(
        "$caller: trimmed cylinder boundary mesh is invalid — "*
        join(diag.messages,"; ")))
    V,vtol=_brep_shell_volume(nodes,tris)
    V<-vtol && throw(ErrorException(
        "$caller: trimmed cylinder certificate produced an inverted shell"))
    return surface
end

function _step_cone_params(entities,surf,caller)
    length(surf.args)>=4 || throw(ArgumentError(
        "$caller: CONICAL_SURFACE #$(surf.id) is truncated"))
    R=Float64(surf.args[end-1])
    (isfinite(R) && R>0) || throw(ArgumentError(
        "$caller: CONICAL_SURFACE #$(surf.id) radius must be positive"))
    alpha=Float64(surf.args[end])
    (isfinite(alpha) && abs(sin(alpha))>1e-12 && abs(cos(alpha))>1e-12) ||
        throw(ArgumentError(
            "$caller: CONICAL_SURFACE #$(surf.id) semi-angle is degenerate"))
    center=(0.0,0.0,0.0); z=(0.0,0.0,1.0)
    plcref=_first_ref(surf.args)
    if plcref!==nothing
        plc=_deref_entity(entities,plcref)
        if plc!==nothing && plc.kind=="AXIS2_PLACEMENT_3D"
            p=_deref_point(entities,_first_ref(plc.args))
            p===nothing || (center=p)
            refs=_step_axis2_refs(plc)
            if length(refs)>=2
                d=_deref_direction(entities,refs[2]); d===nothing || (z=d)
            end
        end
    end
    all(isfinite,center) || throw(ArgumentError(
        "$caller: CONICAL_SURFACE #$(surf.id) has a non-finite center"))
    return center,_brep_vunit(z,caller),R,alpha
end

# A closed shell over one CONICAL_SURFACE lateral face covers a full finite
# cone or frustum only when the lateral bounds are rim circles plus an apex
# degenerate edge or a second rim, joined by optional generator seam
# segments, and each PLANE cap closes one rim. A rim's CIRCLE must be centred
# on the cone axis with an axial normal and the radius the surface's
# semi-angle predicts at that axial coordinate; a seam's carrier line must
# pass through the apex (every cone generator does). Anything else is a
# genuine trim and stays unsupported. Returns nothing when the face
# inventory is not this shape; throws on certified mismatches.
function _step_conical_shell(entities,faces,curvekinds,caller)
    length(faces) in (2,3) || return nothing
    cone_index=0; plane_indices=Int[]
    for (i,face) in enumerate(faces)
        face.surf===nothing && return nothing
        if face.surf.kind=="CONICAL_SURFACE"
            cone_index==0 || return nothing; cone_index=i
        elseif face.surf.kind=="PLANE"
            push!(plane_indices,i)
        else
            return nothing
        end
    end
    (cone_index!=0 && length(plane_indices)==length(faces)-1) || return nothing
    all(f->f.rings!==nothing,faces) || return nothing
    cone_face=faces[cone_index]
    c0,z,R,alpha=_step_cone_params(entities,cone_face.surf,caller)
    tan_a=tan(alpha); tol=1e-9*max(R,1.0); atol=1e-9
    t_apex=-R/tan_a
    apex=(c0[1]+t_apex*z[1],c0[2]+t_apex*z[2],c0[3]+t_apex*z[3])

    fe=_deref_entity(entities,(:ref,cone_face.id))
    fe===nothing && throw(ArgumentError(
        "$caller: conical face #$(cone_face.id) record is missing"))
    edges=_step_face_edge_bounds(entities,fe,curvekinds,caller)

    # Rim circles carry (centre, radius, axial coordinate); the apex is a
    # closed degenerate edge collapsing onto the apex point; seams are open
    # segments whose carrier line passes through the apex.
    qc=Tuple{NTuple{3,Float64},Float64,Float64}[]
    apex_seen=false
    for (v1,v2,base) in edges
        if v1==v2 && _brep_axis_dist(v1,apex,z)<=tol &&
           abs(_brep_vdot(_brep_vsub(v1,apex),z))<=tol
            apex_seen=true; continue
        end
        if base.kind=="CIRCLE"
            v1==v2 || throw(ArgumentError(
                "$caller: CIRCLE boundary edge of conical face #"*
                "$(cone_face.id) is a partial arc — trimmed cones unsupported"))
            center,cn,cr=_step_circle_frame(entities,base,caller)
            _brep_axis_dist(center,c0,z)<=tol || throw(ArgumentError(
                "$caller: rim CIRCLE #$(base.id) center is off the cone axis"))
            abs(_brep_vdot(cn,z))>=1.0-atol || throw(ArgumentError(
                "$caller: rim CIRCLE #$(base.id) is not perpendicular to the "*
                "cone axis"))
            t=_brep_vdot(_brep_vsub(center,c0),z)
            expect=R+t*tan_a
            expect>tol || throw(ArgumentError(
                "$caller: rim CIRCLE #$(base.id) lies at or beyond the cone "*
                "apex — trimmed cones unsupported"))
            abs(cr-expect)<=tol || throw(ArgumentError(
                "$caller: rim CIRCLE #$(base.id) radius does not match the "*
                "conical surface"))
            abs(sqrt(_brep_vdot(_brep_vsub(v1,center),_brep_vsub(v1,center)))-cr)<=tol ||
                throw(ArgumentError(
                    "$caller: rim CIRCLE #$(base.id) vertex is off the circle"))
            all(q->_brep_axis_dist(q[1],center,z)>tol ||
                 abs(_brep_vdot(_brep_vsub(q[1],center),z))>tol,qc) &&
                push!(qc,(center,cr,t))
        elseif base.kind=="LINE"
            v1!=v2 || throw(ArgumentError(
                "$caller: closed LINE edge of conical face #$(cone_face.id) "*
                "is not a cone generator"))
            d=_brep_vsub(v2,v1)
            _brep_axis_dist(apex,v1,_brep_vunit(d,caller))<=tol ||
                throw(ArgumentError(
                    "$caller: seam edge of conical face #$(cone_face.id) is "*
                    "not a cone generator"))
        else
            push!(curvekinds,base.kind)
            return nothing
        end
    end
    frustum=length(qc)==2 && !apex_seen
    pointed=length(qc)==1 && apex_seen
    (frustum || pointed) || throw(ArgumentError(
        "$caller: conical face #$(cone_face.id) bounds do not identify a "*
        "full cone or frustum — trimmed cones unsupported"))
    length(plane_indices)==length(qc) || throw(ArgumentError(
        "$caller: conical shell has $(length(qc)) rim(s) but "*
        "$(length(plane_indices)) cap(s)"))

    # Every lateral vertex satisfies the radius law r(t)=R+t·tan(alpha) and
    # lies on a rim or is the apex.
    vertices=NTuple{3,Float64}[]
    for ring in cone_face.rings, p in ring
        all(q->q!=p,vertices) && push!(vertices,p)
    end
    for p in vertices
        t=_brep_vdot(_brep_vsub(p,c0),z)
        expect=R+t*tan_a
        expect<-tol && throw(ArgumentError(
            "$caller: conical face #$(cone_face.id) boundary vertex lies "*
            "beyond the cone apex"))
        abs(_brep_axis_dist(p,c0,z)-expect)<=tol || throw(ArgumentError(
            "$caller: conical face #$(cone_face.id) boundary vertex is off "*
            "the conical surface"))
        (any(q->abs(_brep_vdot(_brep_vsub(p,q[1]),z))<=tol,qc) ||
         (apex_seen && _brep_axis_dist(p,apex,z)<=tol &&
          abs(_brep_vdot(_brep_vsub(p,apex),z))<=tol)) ||
            throw(ArgumentError(
                "$caller: conical face #$(cone_face.id) boundary vertex is "*
                "off the rim circles and apex"))
    end

    # Caps: each bounds only closed circles sharing one rim, and its PLANE
    # contains that rim's centre with an axial normal.
    covered=falses(length(qc))
    for pi in plane_indices
        cap=faces[pi]
        pfe=_deref_entity(entities,(:ref,cap.id))
        pfe===nothing && throw(ArgumentError(
            "$caller: cap face #$(cap.id) record is missing"))
        cedges=_step_face_edge_bounds(entities,pfe,curvekinds,caller)
        rim=0
        for (v1,v2,base) in cedges
            base.kind=="CIRCLE" || (push!(curvekinds,base.kind); return nothing)
            v1==v2 || throw(ArgumentError(
                "$caller: cap boundary of conical shell face #$(cap.id) is a "*
                "partial arc"))
            center,cn,cr=_step_circle_frame(entities,base,caller)
            j=findfirst(q->_brep_axis_dist(q[1],center,z)<=tol &&
                        abs(_brep_vdot(_brep_vsub(q[1],center),z))<=tol &&
                        abs(q[2]-cr)<=tol,qc)
            j===nothing && throw(ArgumentError(
                "$caller: cap CIRCLE #$(base.id) does not close a cone rim"))
            rim==0 || rim==j || throw(ArgumentError(
                "$caller: cap of conical shell face #$(cap.id) bounds "*
                "both rim planes"))
            rim=j
            abs(_brep_vdot(cn,z))>=1.0-atol || throw(ArgumentError(
                "$caller: cap CIRCLE #$(base.id) is not perpendicular to the "*
                "cone axis"))
            abs(sqrt(_brep_vdot(_brep_vsub(v1,center),_brep_vsub(v1,center)))-cr)<=tol ||
                throw(ArgumentError(
                    "$caller: cap CIRCLE #$(base.id) vertex is off the circle"))
        end
        rim!=0 || throw(ArgumentError(
            "$caller: cap of conical shell face #$(cap.id) bounds no rim"))
        p0,pn=_step_plane_frame(entities,cap.surf,caller)
        qc_i=qc[rim]
        abs(_brep_vdot(pn,z))>=1.0-atol || throw(ArgumentError(
            "$caller: cap PLANE #$(cap.surf.id) is not perpendicular to the "*
            "cone axis"))
        abs(_brep_vdot(_brep_vsub(qc_i[1],p0),pn))<=tol || throw(ArgumentError(
            "$caller: cap PLANE #$(cap.surf.id) does not contain its rim circle"))
        covered[rim]=true
    end
    all(covered) || throw(ArgumentError(
        "$caller: conical shell caps do not close every rim"))

    if pointed
        q=qc[1]
        d=_brep_vsub(q[1],apex); h=sqrt(_brep_vdot(d,d))
        return cone_surface(apex,_brep_vunit(d,caller),0.0,q[2],h)
    end
    sort!(qc,by=q->q[3])
    lo,hi=qc[1],qc[2]
    return cone_surface(lo[1],z,lo[2],hi[2],hi[3]-lo[3])
end

# A three-face closed shell — one TOROIDAL_SURFACE lateral face and two PLANE
# caps — covers a partial-angle torus segment only when the lateral bounds
# are two rim CIRCLEs lying in meridian planes (each perpendicular to the
# equatorial plane, containing the axis, centred on the tube circle with the
# minor radius) joined by optional open seam arcs on surface parallels, and
# each cap binds closed circles of one rim in the same meridian plane. The
# cap face orientations disambiguate which of the two complementary segments
# is materialized: the outward cap normal at the lower end opposes the
# revolution tangent while the upper end agrees with it. Anything else is a
# genuine trim and stays unsupported. Returns nothing when the face
# inventory is not this shape; throws on certified mismatches.
function _step_torus_segment_shell(entities,faces,curvekinds,caller)
    length(faces)==3 || return nothing
    torus_index=0;plane_indices=Int[]
    for (i,face) in enumerate(faces)
        face.surf===nothing && return nothing
        if face.surf.kind=="TOROIDAL_SURFACE"
            torus_index==0 || return nothing; torus_index=i
        elseif face.surf.kind=="PLANE"
            push!(plane_indices,i)
        else
            return nothing
        end
    end
    (torus_index!=0 && length(plane_indices)==2) || return nothing
    all(f->f.rings!==nothing,faces) || return nothing
    torus_face=faces[torus_index]
    center,z,x,R,r=_step_torus_params(entities,torus_face.surf,caller)
    z=_brep_vunit(z,caller)
    x=x===nothing ? _brep_default_x(z,caller) : _brep_ortho(x,z,caller)
    y=_brep_vcross(z,x)
    tol=1e-9*max(R,1.0);atol=1e-9

    fe=_deref_entity(entities,(:ref,torus_face.id))
    fe===nothing && throw(ArgumentError(
        "$caller: toroidal face #$(torus_face.id) record is missing"))
    edges=_step_face_edge_bounds(entities,fe,curvekinds,caller)

    # Rim circles carry (centre, normal). Open CIRCLE edges are seam
    # candidates: arcs on surface parallels (coaxial, axial normal, radius
    # within the tube band) joining one rim plane to the other.
    qc=Tuple{NTuple{3,Float64},NTuple{3,Float64}}[]
    seams=Tuple{NTuple{3,Float64},NTuple{3,Float64}}[]
    for (v1,v2,base) in edges
        if base.kind!="CIRCLE"
            push!(curvekinds,base.kind)
            return nothing
        end
        center_c,cn,cr=_step_circle_frame(entities,base,caller)
        if v1==v2
            # Meridian rim: minor radius, on the tube centre circle, in a
            # vertical plane containing the axis.
            abs(cr-r)<=tol || throw(ArgumentError(
                "$caller: rim CIRCLE #$(base.id) radius does not match the "*
                "toroidal surface"))
            abs(_brep_axis_dist(center_c,center,z)-R)<=tol ||
                throw(ArgumentError(
                    "$caller: rim CIRCLE #$(base.id) center is off the tube "*
                    "circle"))
            abs(_brep_vdot(_brep_vsub(center_c,center),z))<=tol ||
                throw(ArgumentError(
                    "$caller: rim CIRCLE #$(base.id) center is off the "*
                    "equatorial plane"))
            abs(_brep_vdot(cn,z))<=atol || throw(ArgumentError(
                "$caller: rim CIRCLE #$(base.id) does not lie in a meridian "*
                "plane"))
            abs(_brep_vdot(_brep_vsub(center,center_c),cn))<=tol ||
                throw(ArgumentError(
                    "$caller: rim CIRCLE #$(base.id) plane does not contain "*
                    "the torus axis"))
            abs(sqrt(_brep_vdot(_brep_vsub(v1,center_c),_brep_vsub(v1,center_c)))-cr)<=tol ||
                throw(ArgumentError(
                    "$caller: rim CIRCLE #$(base.id) vertex is off the circle"))
            all(q->sqrt(_brep_vdot(_brep_vsub(q[1],center_c),_brep_vsub(q[1],center_c)))>tol,qc) &&
                push!(qc,(center_c,cn))
        else
            # Parallel seam arc: coaxial circle with axial normal whose
            # radius stays inside the tube band.
            _brep_axis_dist(center_c,center,z)<=tol || throw(ArgumentError(
                "$caller: seam CIRCLE #$(base.id) is not a surface parallel "*
                "— trimmed tori unsupported"))
            abs(_brep_vdot(cn,z))>=1.0-atol || throw(ArgumentError(
                "$caller: seam CIRCLE #$(base.id) is not a surface parallel "*
                "— trimmed tori unsupported"))
            (cr>=R-r-tol && cr<=R+r+tol && cr>tol) || throw(ArgumentError(
                "$caller: seam CIRCLE #$(base.id) radius is outside the "*
                "torus band — trimmed tori unsupported"))
            h=_brep_vdot(_brep_vsub(center_c,center),z)
            abs(sqrt((cr-R)*(cr-R)+h*h)-r)<=tol || throw(ArgumentError(
                "$caller: seam CIRCLE #$(base.id) is off the toroidal "*
                "surface — trimmed tori unsupported"))
            push!(seams,(v1,v2))
        end
    end
    length(qc)==2 || throw(ArgumentError(
        "$caller: toroidal face #$(torus_face.id) does not bound exactly two "*
        "rim circles — trimmed tori unsupported"))

    # Every lateral vertex sits on the torus and on a rim plane; seam
    # endpoints must land on the rim planes too.
    onrim(p)=any(q->abs(_brep_vdot(_brep_vsub(p,q[1]),q[2]))<=tol,qc)
    for (v1,v2) in seams
        (onrim(v1) && onrim(v2)) || throw(ArgumentError(
            "$caller: seam arc of toroidal face #$(torus_face.id) does not "*
            "join the rim circles"))
    end
    vertices=NTuple{3,Float64}[]
    for ring in torus_face.rings, p in ring
        all(q->q!=p,vertices) && push!(vertices,p)
    end
    for p in vertices
        w=_brep_vsub(p,center)
        rho=_brep_axis_dist(p,center,z); t=_brep_vdot(w,z)
        d=sqrt((rho-R)*(rho-R)+t*t)
        abs(d-r)<=tol || throw(ArgumentError(
            "$caller: toroidal face #$(torus_face.id) boundary vertex is off "*
            "the toroidal surface"))
        onrim(p) || throw(ArgumentError(
            "$caller: toroidal face #$(torus_face.id) boundary vertex is off "*
            "both rim planes"))
    end

    # Caps: each bounds only closed circles sharing one rim, and its PLANE
    # is that rim's meridian plane.
    covered=falses(2); cap_rim=zeros(Int,2)
    for (ci,pi) in enumerate(plane_indices)
        cap=faces[pi]
        pfe=_deref_entity(entities,(:ref,cap.id))
        pfe===nothing && throw(ArgumentError(
            "$caller: cap face #$(cap.id) record is missing"))
        cedges=_step_face_edge_bounds(entities,pfe,curvekinds,caller)
        rim=0
        for (v1,v2,base) in cedges
            base.kind=="CIRCLE" || (push!(curvekinds,base.kind); return nothing)
            v1==v2 || throw(ArgumentError(
                "$caller: cap boundary of toroidal shell face #$(cap.id) is "*
                "a partial arc"))
            center_c,cn,cr=_step_circle_frame(entities,base,caller)
            j=findfirst(q->sqrt(_brep_vdot(_brep_vsub(q[1],center_c),_brep_vsub(q[1],center_c)))<=tol &&
                        abs(_brep_vdot(q[2],cn))>=1.0-atol &&
                        abs(cr-r)<=tol,qc)
            j===nothing && throw(ArgumentError(
                "$caller: cap CIRCLE #$(base.id) does not close a torus rim"))
            rim==0 || rim==j || throw(ArgumentError(
                "$caller: cap of toroidal shell face #$(cap.id) bounds "*
                "both rim planes"))
            rim=j
            abs(sqrt(_brep_vdot(_brep_vsub(v1,center_c),_brep_vsub(v1,center_c)))-cr)<=tol ||
                throw(ArgumentError(
                    "$caller: cap CIRCLE #$(base.id) vertex is off the circle"))
        end
        rim!=0 || throw(ArgumentError(
            "$caller: cap of toroidal shell face #$(cap.id) bounds no rim"))
        p0,pn=_step_plane_frame(entities,cap.surf,caller)
        abs(_brep_vdot(pn,qc[rim][2]))>=1.0-atol || throw(ArgumentError(
            "$caller: cap PLANE #$(cap.surf.id) is not a meridian plane"))
        abs(_brep_vdot(_brep_vsub(qc[rim][1],p0),pn))<=tol || throw(ArgumentError(
            "$caller: cap PLANE #$(cap.surf.id) does not contain its rim circle"))
        covered[rim]=true; cap_rim[ci]=rim
    end
    all(covered) || throw(ArgumentError(
        "$caller: toroidal shell caps do not close both rims"))

    # The two complementary u-spans share these rims; the cap face
    # orientations pick the materialized one. At the lower end the solid's
    # outward cap normal opposes the revolution tangent; at the upper end it
    # agrees.
    u=(0.0,0.0); s=(0.0,0.0)
    for (k,pi) in enumerate(plane_indices)
        cap=faces[pi]
        w=_brep_vsub(qc[cap_rim[k]][1],center)
        t=_brep_vdot(w,z)
        ud=_brep_vunit((w[1]-t*z[1],w[2]-t*z[2],w[3]-t*z[3]),caller)
        uu=atan(_brep_vdot(ud,y),_brep_vdot(ud,x))
        tang=(-sin(uu)*x[1]+cos(uu)*y[1],
              -sin(uu)*x[2]+cos(uu)*y[2],
              -sin(uu)*x[3]+cos(uu)*y[3])
        _,pn=_step_plane_frame(entities,cap.surf,caller)
        nout=cap.sense ? pn : (-pn[1],-pn[2],-pn[3])
        si=_brep_vdot(nout,tang)
        abs(si)>=1.0-atol || throw(ArgumentError(
            "$caller: cap face #$(cap.id) orientation does not align with "*
            "the revolution direction"))
        u=Base.setindex(u,uu,k); s=Base.setindex(s,si,k)
    end
    s[1]*s[2]<0 || throw(ArgumentError(
        "$caller: toroidal shell cap orientations are inconsistent"))
    lo_i=s[1]<0 ? 1 : 2
    u0=u[lo_i]
    sweep=mod(u[3-lo_i]-u0,2π)
    (sweep>atol && sweep<2π-atol) || throw(ArgumentError(
        "$caller: toroidal shell rims do not bound a partial-angle segment"))
    return _torus_segment_surface(center,z,x,R,r,u0,sweep,caller)
end

# Pole-free periodic torus boundary: u is the revolution angle, v the meridian
# angle; the parametric rectangle wraps so seam vertices are shared by index.
function _torus_surface(center,Z,X,R,r,caller)
    z=_brep_vunit(Z,caller)
    x=X===nothing ? _brep_default_x(z,caller) : _brep_ortho(X,z,caller)
    y=_brep_vcross(z,x)
    nu=_BREP_TORUS_NU; nv=_BREP_TORUS_NV
    nn=_checked_brep_mul(nu,nv,caller,"torus node count")
    nn<=_BREP_MAX_SURFACE_NODES || throw(ArgumentError(
        "$caller: torus boundary exceeds the surface node limit"))
    nt=_checked_brep_mul(2,nn,caller,"torus triangle count")
    nt<=_BREP_MAX_SURFACE_TRIS || throw(ArgumentError(
        "$caller: torus boundary exceeds the surface triangle limit"))
    C=Matrix{Float64}(undef,3,nn)
    tp=2π
    for i in 0:nu-1
        u=tp*i/nu; cu=cos(u); su=sin(u)
        for j in 0:nv-1
            v=tp*j/nv; cv=cos(v); sv=sin(v)
            rho=R+r*cv
            idx=i*nv+j+1
            C[1,idx]=center[1]+rho*(cu*x[1]+su*y[1])+r*sv*z[1]
            C[2,idx]=center[2]+rho*(cu*x[2]+su*y[2])+r*sv*z[2]
            C[3,idx]=center[3]+rho*(cu*x[3]+su*y[3])+r*sv*z[3]
        end
    end
    T=Matrix{Int32}(undef,3,nt); k=0
    for i in 0:nu-1, j in 0:nv-1
        a=Int32(i*nv+j+1);        b=Int32(((i+1)%nu)*nv+j+1)
        c=Int32(((i+1)%nu)*nv+((j+1)%nv)+1); d=Int32(i*nv+((j+1)%nv)+1)
        k+=1; T[:,k]=[a;b;c]
        k+=1; T[:,k]=[a;c;d]
    end
    surface=Mesh(C;tris=T)
    diag=validate(surface)
    diag.ok || throw(ErrorException(
        "$caller: torus boundary mesh is invalid — "*join(diag.messages,"; ")))
    return surface
end

# Partial-angle torus segment: u sweeps [u0,u0+sweep) while v keeps the full
# meridian wrap; each end caps with a fan disc in the meridian plane. The
# lateral quad split mirrors _torus_surface without the u wraparound.
function _torus_segment_surface(center,Z,X,R,r,u0,sweep,caller)
    z=_brep_vunit(Z,caller)
    x=X===nothing ? _brep_default_x(z,caller) : _brep_ortho(X,z,caller)
    y=_brep_vcross(z,x)
    nv=_BREP_TORUS_NV
    nu=max(4,ceil(Int,_BREP_TORUS_NU*sweep/(2π)))
    nn=_checked_brep_mul(nu+1,nv,caller,"torus segment node count")
    nn=_checked_brep_add(nn,2,caller,"torus segment node count")
    nn<=_BREP_MAX_SURFACE_NODES || throw(ArgumentError(
        "$caller: torus segment boundary exceeds the surface node limit"))
    nt=_checked_brep_add(_checked_brep_mul(2,_checked_brep_mul(nu,nv,caller,
        "torus segment triangle count"),caller,"torus segment triangle count"),
        _checked_brep_mul(2,nv,caller,"torus segment triangle count"),
        caller,"torus segment triangle count")
    nt<=_BREP_MAX_SURFACE_TRIS || throw(ArgumentError(
        "$caller: torus segment boundary exceeds the surface triangle limit"))
    C=Matrix{Float64}(undef,3,nn)
    for i in 0:nu
        u=u0+sweep*i/nu; cu=cos(u); su=sin(u)
        for j in 0:nv-1
            v=2π*j/nv; cv=cos(v); sv=sin(v)
            rho=R+r*cv
            idx=i*nv+j+1
            C[1,idx]=center[1]+rho*(cu*x[1]+su*y[1])+r*sv*z[1]
            C[2,idx]=center[2]+rho*(cu*x[2]+su*y[2])+r*sv*z[2]
            C[3,idx]=center[3]+rho*(cu*x[3]+su*y[3])+r*sv*z[3]
        end
    end
    lo=(nn-1); hi=nn
    for (k,u,cap) in ((1,u0,lo),(2,u0+sweep,hi))
        cu=cos(u); su=sin(u)
        C[1,cap]=center[1]+R*(cu*x[1]+su*y[1])
        C[2,cap]=center[2]+R*(cu*x[2]+su*y[2])
        C[3,cap]=center[3]+R*(cu*x[3]+su*y[3])
    end
    T=Matrix{Int32}(undef,3,nt); k=0
    for i in 0:nu-1, j in 0:nv-1
        a=Int32(i*nv+j+1);        b=Int32((i+1)*nv+j+1)
        c=Int32((i+1)*nv+((j+1)%nv)+1); d=Int32(i*nv+((j+1)%nv)+1)
        k+=1; T[:,k]=[a;b;c]
        k+=1; T[:,k]=[a;c;d]
    end
    for j in 0:nv-1
        a=Int32(j+1); b=Int32((j+1)%nv+1)
        k+=1; T[:,k]=[lo;a;b]
        c=Int32(nu*nv+j+1); d=Int32(nu*nv+(j+1)%nv+1)
        k+=1; T[:,k]=[hi;d;c]
    end
    surface=Mesh(C;tris=T)
    diag=validate(surface)
    diag.ok || throw(ErrorException(
        "$caller: torus segment boundary mesh is invalid — "*join(diag.messages,"; ")))
    return surface
end

# ── polygonal shell assembly ──────────────────────────────────────────────────

function _poly_scale(pts)
    isempty(pts) && return 0.0
    x0=y0=z0=Inf; x1=y1=z1=-Inf
    for p in pts
        x0=min(x0,p[1]); y0=min(y0,p[2]); z0=min(z0,p[3])
        x1=max(x1,p[1]); y1=max(y1,p[2]); z1=max(z1,p[3])
    end
    all(isfinite,(x0,y0,z0,x1,y1,z1)) || return 0.0
    dx=x1-x0; dy=y1-y0; dz=z1-z0
    return sqrt(dx*dx+dy*dy+dz*dz)
end

# The volume a closed triangulation encloses, taken about one of its own
# nodes, and the volume that counts as zero for a body of its extent.
function _brep_shell_volume(nodes,tris)
    o=nodes[1]
    V=sum(_brep_vdot(_brep_vsub(nodes[t[1]],o),_brep_vcross(
        _brep_vsub(nodes[t[2]],o),_brep_vsub(nodes[t[3]],o)))/6 for t in tris)
    return V,1e-12*_poly_scale(nodes)^3
end

# Snap-deduplicate ring vertices: sorted clustering merges only points within
# a relative 1e-9 tolerance, so independently-written identical corners merge
# while genuinely distinct vertices stay separate.
function _dedup_ring_nodes(rings,caller)
    pts=NTuple{3,Float64}[]
    for f in eachindex(rings), i in eachindex(rings[f])
        push!(pts,rings[f][i])
    end
    isempty(pts) && throw(ArgumentError("$caller: polyhedral shell has no vertices"))
    tol=1e-9*max(_poly_scale(pts),1.0)
    order=sortperm(pts)
    canon=Vector{Int32}(undef,length(pts))
    nodes=NTuple{3,Float64}[]
    heads=Int[]; lo=1
    for oi in order
        p=pts[oi]
        while lo<=length(heads) && nodes[heads[lo]][1]<p[1]-tol
            lo+=1
        end
        hit=0
        for k in lo:length(heads)
            q=nodes[heads[k]]
            if abs(p[1]-q[1])<=tol && abs(p[2]-q[2])<=tol && abs(p[3]-q[3])<=tol
                hit=heads[k]; break
            end
        end
        if hit==0
            push!(nodes,p); push!(heads,length(nodes)); hit=length(nodes)
        end
        canon[oi]=Int32(hit)
    end
    length(nodes)<=_BREP_MAX_SURFACE_NODES || throw(ArgumentError(
        "$caller: polyhedral shell exceeds the surface node limit"))
    irings=Vector{Int32}[]
    k=0
    for f in eachindex(rings)
        out=Int32[]; prev=Int32(0)
        for _ in eachindex(rings[f])
            k+=1; v=canon[k]
            v!=prev && push!(out,v); prev=v
        end
        length(out)>1 && first(out)==last(out) && pop!(out)
        push!(irings,out)
    end
    return nodes,irings
end

function _fan_signed_volume(ring,nodes,origin)
    area_vector=_newell_normal(view(nodes,ring))
    return _brep_vdot(_brep_vsub(nodes[first(ring)],origin),area_vector)/6
end

function _signed_area2(xs,ys)
    s=0.0; n=length(xs)
    n<3 && return s
    x0=first(xs); y0=first(ys)
    for i in 2:n-1
        s+=(xs[i]-x0)*(ys[i+1]-y0)-(xs[i+1]-x0)*(ys[i]-y0)
    end
    return s/2
end

# Ear-clipping triangulation of a planar polygon. The working list is kept in
# CCW order in the dominant-axis projection; emitted triangles are flipped back
# when the stored ring was clockwise so they match the ring's 3-D orientation.
function _ear_clip!(tris,ring,nodes,caller)
    n=length(ring)
    nv=_newell_normal(view(nodes,ring))
    (all(isfinite,nv) && _brep_vdot(nv,nv)>0) || throw(ArgumentError(
        "$caller: face polygon is degenerate (zero or non-finite area)"))
    ax=abs(nv[1]); ay=abs(nv[2]); az=abs(nv[3])
    i1,i2=ax>=ay ? (ax>=az ? (2,3) : (1,2)) : (ay>=az ? (1,3) : (1,2))
    xs=[nodes[v][i1] for v in ring]
    ys=[nodes[v][i2] for v in ring]
    W=collect(1:n)
    rev=_signed_area2(xs,ys)<0
    rev && reverse!(W)
    while length(W)>3
        t=_find_ear(W,xs,ys,true)
        if t==0
            t=_find_ear(W,xs,ys,false)
            t!=0 && (deleteat!(W,t); continue)
        end
        t==0 && throw(ArgumentError(
            "$caller: face boundary is not a simple polygon"))
        m=length(W)
        ip=W[t==1 ? m : t-1]; ic=W[t]; inx=W[t==m ? 1 : t+1]
        rev ? push!(tris,(ring[ip],ring[inx],ring[ic])) :
              push!(tris,(ring[ip],ring[ic],ring[inx]))
        deleteat!(W,t)
    end
    a,b,c=ring[W[1]],ring[W[2]],ring[W[3]]
    rev ? push!(tris,(a,c,b)) : push!(tris,(a,b,c))
    return tris
end

# convex=true: find a convex ear (emits a triangle); convex=false: find a
# straight-line vertex safe to remove without emitting. A vertex on the
# ear's closed triangle blocks it, with the exact orientation predicate: a
# reflex vertex lying on the diagonal (an L-shaped face, whose notch corner
# lines up with two others) let a triangle cover the notch and fold another
# one over. Vertices at one of the ear's own corners (a ring touching
# itself) do not block.
function _find_ear(W,xs,ys,convex)
    m=length(W)
    for t in 1:m
        ip=W[t==1 ? m : t-1]; ic=W[t]; inx=W[t==m ? 1 : t+1]
        a=(xs[ip],ys[ip]); b=(xs[ic],ys[ic]); c=(xs[inx],ys[inx])
        cross=orient2(a,b,c)
        if convex
            cross>0 || continue
        else
            cross==0 || continue
            dabx=c[1]-a[1]; daby=c[2]-a[2]
            dot=(b[1]-a[1])*dabx+(b[2]-a[2])*daby
            (0<=dot<=dabx*dabx+daby*daby) || continue
        end
        inside=false
        for u in W
            (u==ip||u==ic||u==inx) && continue
            q=(xs[u],ys[u])
            (q==a || q==b || q==c) && continue
            if orient2(a,b,q)>=0 && orient2(b,c,q)>=0 && orient2(c,a,q)>=0
                inside=true; break
            end
        end
        inside || return t
    end
    return 0
end

# Assemble a closed, consistently oriented polygonal shell into a surface Mesh.
# rings: one outer boundary polygon per face (points in traversal order);
# roles: +1 outer shell, -1 void shell, one per face.
function _polyhedral_surface(rings,roles,caller)
    nfaces=length(rings)
    nfaces>=4 || throw(ArgumentError(
        "$caller: a closed polyhedral shell needs at least four faces"))
    nodes,irings=_dedup_ring_nodes(rings,caller)
    edge_dir=Dict{Tuple{Int32,Int32},Int}()
    edge_faces=Dict{Tuple{Int32,Int32},Vector{Int}}()
    face_edges=[Tuple{Int32,Int32}[] for _ in 1:nfaces]
    for f in 1:nfaces
        r=irings[f]; n=length(r)
        n>=3 || throw(ArgumentError(
            "$caller: face $f has fewer than three distinct vertices"))
        for i in 1:n
            a=r[i]; b=r[i==n ? 1 : i+1]
            a==b && throw(ArgumentError("$caller: face $f contains a zero-length edge"))
            key=a<b ? (a,b) : (b,a)
            edge_dir[(a,b)]=get(edge_dir,(a,b),0)+1
            fl=get!(edge_faces,key,Int[])
            f in fl || push!(fl,f)
            push!(face_edges[f],(a,b))
        end
    end
    for key in sort!(collect(keys(edge_faces)))
        ab=get(edge_dir,(key[1],key[2]),0)
        ba=get(edge_dir,(key[2],key[1]),0)
        (length(edge_faces[key])==2 && ab+ba==2) || throw(ArgumentError(
            "$caller: polyhedral shell is not closed — edge $(key) belongs to "*
            "$(length(edge_faces[key])) face(s)"))
        (ab==1 && ba==1) || throw(ArgumentError(
            "$caller: polyhedral shell faces are inconsistently oriented across edge $(key)"))
    end
    comp=fill(0,nfaces)
    ncomp=_brep_assign_components!(comp,face_edges,edge_faces,nfaces)
    scale=_poly_scale(nodes)
    vtol=1e-12*scale*scale*scale
    total=0.0
    for c in 1:ncomp
        members=[f for f in 1:nfaces if comp[f]==c]
        role=roles[members[1]]
        all(f->roles[f]==role,members) || throw(ArgumentError(
            "$caller: shell component $c mixes outer and void faces"))
        # Every face in a closed component must use the same origin.
        origin=nodes[first(irings[first(members)])]
        V=sum(_fan_signed_volume(irings[f],nodes,origin) for f in members)
        isfinite(V) && abs(V)>vtol || throw(ArgumentError(
            "$caller: polyhedral shell component $c has zero volume"))
        if (role>0)==(V<0)
            for f in members
                reverse!(irings[f])
            end
            V=-V
        end
        total+=role>0 ? V : -abs(V)
    end
    total>vtol || throw(ArgumentError(
        "$caller: polyhedral shells do not bound a positive volume"))
    tris=NTuple{3,Int32}[]
    for f in 1:nfaces
        _ear_clip!(tris,irings[f],nodes,caller)
    end
    length(tris)<=_BREP_MAX_SURFACE_TRIS || throw(ArgumentError(
        "$caller: polyhedral shell exceeds the surface triangle limit"))
    C=Matrix{Float64}(undef,3,length(nodes))
    for (i,p) in enumerate(nodes); C[:,i]=[p...]; end
    T=Matrix{Int32}(undef,3,length(tris))
    for (i,t) in enumerate(tris); T[:,i]=[t...]; end
    surface=Mesh(C;tris=T)
    diag=validate(surface)
    diag.ok || throw(ErrorException(
        "$caller: assembled polyhedral surface is invalid — "*join(diag.messages,"; ")))
    return surface
end

function _brep_assign_components!(comp,face_edges,edge_faces,nfaces)
    nc=0; queue=Int[]
    for seed in 1:nfaces
        comp[seed]!=0 && continue
        nc+=1; comp[seed]=nc; empty!(queue); push!(queue,seed)
        while !isempty(queue)
            f=popfirst!(queue)
            for (a,b) in face_edges[f]
                key=a<b ? (a,b) : (b,a)
                for g in edge_faces[key]
                    g!=f && comp[g]==0 && (comp[g]=nc; push!(queue,g))
                end
            end
        end
    end
    return nc
end

function _step_brep_solid(brep::StepEntity,entities,fill;factor::Float64=1.0)
    caller="import_step"
    sphere=_step_vertex_loop_sphere(entities,brep,caller)
    if sphere!==nothing
        center,_,r=sphere
        surface=_step_unit_scaled(sphere_surface(center,r),factor)
        return fill ? _filled(surface,caller) : surface
    end
    length(brep.args)>=2 || throw(ArgumentError(
        "$caller: $(brep.kind) #$(brep.id) has no shell"))
    shells=Tuple{Int,StepEntity}[]
    for (si,sarg) in enumerate(brep.args[2:end])
        items=sarg isa Vector ? sarg : Any[sarg]
        for item in items
            se=_deref_entity(entities,item)
            se===nothing && throw(ArgumentError(
                "$caller: $(brep.kind) #$(brep.id) references a missing shell"))
            se.kind=="OPEN_SHELL" && throw(ArgumentError(
                "$caller: $(brep.kind) #$(brep.id) references OPEN_SHELL #$(se.id) — "*
                "the shell is not closed"))
            se.kind=="CLOSED_SHELL" || throw(ArgumentError(
                "$caller: $(brep.kind) #$(brep.id) references $(se.kind) #$(se.id) "*
                "where a CLOSED_SHELL was expected"))
            push!(shells,(si==1 ? 1 : -1,se))
        end
    end
    isempty(shells) && throw(ArgumentError(
        "$caller: $(brep.kind) #$(brep.id) has no shells"))
    curvekinds=Set{String}(); seen=Set{String}()
    faces=NamedTuple{(:role,:rings,:surf,:sense,:straight,:id),
                     Tuple{Int,Union{Nothing,Vector{Vector{NTuple{3,Float64}}}},
                           Union{Nothing,StepEntity},Bool,Bool,Int}}[]
    for (role,sh) in shells
        i=_skip_name(sh.args)
        length(sh.args)>=i || throw(ArgumentError(
            "$caller: CLOSED_SHELL #$(sh.id) has no face list"))
        flist=sh.args[i]
        flist isa Vector || throw(ArgumentError(
            "$caller: CLOSED_SHELL #$(sh.id) face list is malformed"))
        isempty(flist) && throw(ArgumentError("$caller: CLOSED_SHELL #$(sh.id) is empty"))
        for fref in flist
            fe=_deref_entity(entities,fref)
            fe===nothing && throw(ArgumentError(
                "$caller: CLOSED_SHELL #$(sh.id) references a missing face"))
            fe.kind in _STEP_BREP_FACE_KINDS || throw(ArgumentError(
                "$caller: CLOSED_SHELL #$(sh.id) member $(fe.kind) #$(fe.id) is not a face"))
            rings,surf,sense,straight=_step_face_parts(entities,fe,curvekinds,caller)
            surf===nothing || push!(seen,surf.kind)
            push!(faces,(role=role,rings=rings,surf=surf,sense=sense,
                         straight=straight,id=fe.id))
        end
    end
    if any(f->f.surf!==nothing && f.surf.kind=="CYLINDRICAL_SURFACE",faces)
        cylinder=_step_cylinder_shell(entities,faces,curvekinds,caller)
        if cylinder===nothing
            cylinder=_step_tubed_shell(entities,faces,curvekinds,caller)
        end
        if cylinder===nothing
            cylinder=_step_prismatic_shell(entities,faces,curvekinds,caller)
        end
        if cylinder===nothing
            cylinder=_step_partial_cylinder_shell(entities,faces,curvekinds,caller)
        end
        if cylinder!==nothing
            cylinder=_step_unit_scaled(cylinder,factor)
            return fill ? _filled(cylinder,caller) : cylinder
        end
    elseif any(f->f.surf!==nothing &&
               f.surf.kind=="SURFACE_OF_LINEAR_EXTRUSION",faces)
        prism=_step_prismatic_shell(entities,faces,curvekinds,caller)
        if prism!==nothing
            prism=_step_unit_scaled(prism,factor)
            return fill ? _filled(prism,caller) : prism
        end
    end
    if any(f->f.surf!==nothing && f.surf.kind=="CONICAL_SURFACE",faces)
        cone=_step_conical_shell(entities,faces,curvekinds,caller)
        if cone!==nothing
            cone=_step_unit_scaled(cone,factor)
            return fill ? _filled(cone,caller) : cone
        end
    end
    if any(f->f.surf!==nothing && f.surf.kind=="TOROIDAL_SURFACE",faces) &&
       length(faces)>1
        segment=_step_torus_segment_shell(entities,faces,curvekinds,caller)
        if segment!==nothing
            segment=_step_unit_scaled(segment,factor)
            return fill ? _filled(segment,caller) : segment
        end
    end
    planar=!isempty(faces); ntorus=0; torus_face=nothing; nsphere=0; sphere_face=nothing
    has_nurbs=any(f->f.surf!==nothing && _step_is_nurbs_surface(f.surf),faces)
    for face in faces
        face.rings===nothing && (planar=false; continue)
        isempty(face.rings) && (planar=false;continue)
        ring=face.rings[1]
        if face.surf===nothing
            _check_poly_face(ring,face.id,caller)
        elseif face.surf.kind=="PLANE"
            if has_nurbs && !face.straight
                # A NURBS-mixed shell's plane faces may bound closed curved
                # trims whose vertex-only ring is degenerate — the trimmed
                # certificate audits them; do not let the planar pre-check
                # hard-fail first.
                planar=false; continue
            end
            _check_plane_face(entities,face.surf,ring,face.sense,face.id,caller)
        elseif face.surf.kind=="TOROIDAL_SURFACE"
            planar=false; ntorus+=1; torus_face=face; continue
        elseif face.surf.kind=="SPHERICAL_SURFACE"
            planar=false; nsphere+=1; sphere_face=face; continue
        else
            planar=false; push!(curvekinds,"face surface $(_step_surface_name(face.surf))"); continue
        end
        face.straight || (planar=false)
    end
    if planar
        surface=_polyhedral_surface_faces([f.rings for f in faces],[f.role for f in faces],caller)
        surface=_step_unit_scaled(surface,factor)
        return fill ? _filled(surface,caller) : surface
    end
    if ntorus==1 && length(faces)==1 && torus_face.rings!==nothing &&
       _rings_all_degenerate(torus_face.rings)
        surface=_step_torus_face(entities,torus_face.surf,false,caller)
        surface=_step_unit_scaled(surface,factor)
        return fill ? _filled(surface,caller) : surface
    end
    if nsphere==1 && length(faces)==1 && sphere_face.rings!==nothing
        center,z,R=_step_sphere_params(entities,sphere_face.surf,caller)
        if _step_sphere_cover(sphere_face.rings,center,z,R)
            surface=_step_unit_scaled(sphere_surface(center,R),factor)
            return fill ? _filled(surface,caller) : surface
        end
    end
    if length(faces)==1 && only(faces).rings!==nothing &&
       _step_is_nurbs_surface(only(faces).surf)
        nurbs_shell=_step_nurbs_face_shell(entities,only(faces),curvekinds,caller)
        if nurbs_shell!==nothing
            nurbs_shell=_step_unit_scaled(nurbs_shell,factor)
            return fill ? _filled(nurbs_shell,caller) : nurbs_shell
        end
    end
    if has_nurbs
        trimmed=_step_nurbs_trimmed_shell(entities,faces,curvekinds,caller)
        if trimmed!==nothing
            trimmed=_step_unit_scaled(trimmed,factor)
            return fill ? _filled(trimmed,caller) : trimmed
        end
    end
    ntorus==1 && length(faces)==1 && throw(ArgumentError(
        "$caller: trimmed TOROIDAL_SURFACE faces are not supported (full torus only)"))
    nsphere==1 && length(faces)==1 && throw(ArgumentError(
        "$caller: trimmed SPHERICAL_SURFACE faces are not supported (full sphere only)"))
    kinds=sort!(collect(union(seen,curvekinds)))
    isempty(kinds) && push!(kinds,"unrecognized topology")
    throw(ArgumentError(
        "$caller: unsupported BREP face or edge topology; saw $(join(kinds,", "))"))
end

# ── IGES ──────────────────────────────────────────────────────────────────────

"""
    import_iges(path; fill=true) -> Mesh or MixedMesh

Import one classified IGES solid: a type 150 Block, type 158 Sphere, the
supported type 156 Cylinder/Cone layouts, a type 160/198 torus, a full-torus
type 120 Surface of Revolution (full-circle generatrix in an axial plane,
full 2π sweep — the OCC export layout), or a
closed-shell polyhedron bounded by trimmed planar faces over line edges —
either through type 143 bounded or type 144 trimmed surfaces on type 108/190 planes with
142/141→102/110 boundaries, or through the type 186/514/510/508/504/502
manifold-solid chain. `fill=true` returns a validated tetrahedral mesh and
`fill=false` returns the closed triangle boundary. Multiple independent source
solids with distinct positive directory-entry identities return a classified
`MixedMesh`, with one discrete closed-shell Surface and Region per source solid.
Strictly disjoint bounding boxes certify separation; touching/overlapping boxes
are unsupported. This mesh import does not reconstruct analytic CAD wires.
Nonplanar/nonlinear face topology, and files without a recognized solid are
explicit blockers. Use [`import_nurbs_iges`](@ref) for IGES 126/128 entities.
"""
function import_iges(path::AbstractString; fill::Bool=true)
    isfile(path) || throw(ArgumentError("import_iges: missing file $path"))
    lines=read(path,String)
    types,params,bad,transforms,frame_context=_iges_entity_records(lines;with_frame_context=true)
    # CSG solids no reader here classifies are explicit blockers: beside a
    # block, a 154 cylinder or a 180 Boolean tree was dropped without a word
    unsupported=sort!(unique(t for t in values(types)
                             if t in (152,154,162,164,168,180)))
    isempty(unsupported) || throw(ArgumentError(
        "import_iges: unsupported solid entity type $(first(unsupported)) " *
        "(152 wedge, 154 cylinder, 162/164 swept solids, 168 ellipsoid and " *
        "180 Boolean trees are not read)"))
    has_structured=any(type->type in (143,144,160,186,198),values(types))
    primitive_entries=has_structured ? _iges_linked_primitive_entries(types,params,bad) :
                                     _iges_records_with_ids(lines)
    root_count=count(type->type in (186,160,198),values(types))+
        (any(type->type in (143,144),values(types)) && !any(==(186),values(types)) ? 1 : 0)+
        count(entry->_as_int(entry.record[1],"import_iges","entity type") in (150,156,158),
              primitive_entries)
    if root_count>1
        _iges_assembly_directory_certificate(lines,types)
        records=_iges_assembly_records(primitive_entries,types,params,bad,transforms;frame_context)
        length(records)>1 && return _brep_assembly(records,fill,"import_iges")
    end
    surface=_iges_structured_solid(types,params,bad,transforms,"import_iges";frame_context)
    if surface!==nothing
        nprim=count(rec->(!isempty(rec) && isinteger(rec[1]) &&
                          Int(rec[1]) in (150,156,158)),values(params))
        nprim==0 || throw(ArgumentError(
            "import_iges: multiple recognized solids are not supported in one import"))
        return fill ? _filled(surface,"import_iges") : surface
    end
    records=_iges_records(lines)
    isempty(records) && throw(ArgumentError("import_iges: no parameter records"))
    matches=Mesh[]
    for rec in records
        type=_as_int(rec[1],"import_iges","entity type")
        if type==150 && length(rec)>=7
            L,W,H=rec[2],rec[3],rec[4]
            x,y,z=rec[5],rec[6],rec[7]
            (L>0 && W>0 && H>0) || throw(ArgumentError("import_iges: Block extents must be positive"))
            push!(matches,box_surface(x,x+L,y,y+W,z,z+H))
        elseif type==158 && length(rec)>=5
            r=rec[2]; x,y,z=rec[3],rec[4],rec[5]
            r>0 || throw(ArgumentError("import_iges: Sphere radius must be positive"))
            push!(matches,sphere_surface((x,y,z),r))
        elseif type==156 && length(rec)>=10
            h,r1,r2=rec[2],rec[3],rec[4]
            x,y,z=rec[5],rec[6],rec[7]
            zi,zj,zk=rec[8],rec[9],rec[10]
            (h>0 && (r1>0 || r2>0) && r1>=0 && r2>=0) || throw(ArgumentError(
                "import_iges: Cone height must be positive and at least one radius must be positive"))
            push!(matches,cone_surface((x,y,z),(zi,zj,zk),r1,r2,h))
        elseif type==156 && length(rec)>=8
            r,h=rec[2],rec[3]; x,y,z=rec[4],rec[5],rec[6]
            zi,zj,zk=rec[7],rec[8], length(rec)>=9 ? rec[9] : 1.0
            (r>0 && h>0) || throw(ArgumentError("import_iges: Cylinder radius/height must be positive"))
            push!(matches,cylinder_surface((x,y,z),(zi,zj,zk),r,h))
        end
    end
    length(matches)<=1 || throw(ArgumentError(
        "import_iges: multiple recognized solids are not supported in one import"))
    isempty(matches) || return fill ? _filled(only(matches),"import_iges") : only(matches)
    types=sort!(unique(_as_int(rec[1],"import_iges","entity type") for rec in records))
    throw(ArgumentError(
        "import_iges: no supported solid (150 Block, 158 Sphere, 156 Cylinder/Cone); saw types $(types). " *
        "NURBS curves/surfaces use import_nurbs_iges"))
end

_iges_records(source::AbstractString)=[entry.record for entry in _iges_records_with_ids(source)]

function _iges_records_with_ids(source::AbstractString)
    isascii(source) || throw(ArgumentError("IGES import: input must be ASCII"))
    records=NamedTuple{(:id,:record),Tuple{Union{Nothing,Int},Vector{Float64}}}[]
    buf=IOBuffer()
    for raw in split(source, r"\r?\n")
        line=length(raw)>=80 ? raw[1:80] : rpad(raw,80)
        section=line[73]
        section=='P' || continue
        # IGES parameter data occupy columns 1:64. Columns 65:72 are the
        # directory-entry pointer and must never be parsed as parameters.
        body=rstrip(line[1:64])
        print(buf, body)
        if occursin(';', body)
            text=String(take!(buf))
            terminator=findfirst(==(';'),text)
            terminator===nothing && throw(ArgumentError("IGES import: missing record terminator"))
            tail=text[nextind(text,terminator):end]
            isempty(strip(tail)) || throw(ArgumentError(
                "IGES import: unexpected data after parameter-record terminator"))
            payload=text[firstindex(text):prevind(text,terminator)]
            pieces=split(payload, ','; keepempty=true)
            vals=Float64[]
            for piece in pieces
                token=strip(piece)
                isempty(token) && throw(ArgumentError("IGES import: empty numeric parameter"))
                normalized=replace(token,'D'=>'E','d'=>'e')
                v=tryparse(Float64,normalized)
                v===nothing && throw(ArgumentError(
                    "IGES import: invalid numeric parameter $(repr(token))"))
                isfinite(v) || throw(ArgumentError(
                    "IGES import: non-finite numeric parameter $(repr(token))"))
                push!(vals,v)
            end
            isempty(vals) || push!(records,(id=_iges_int_field(line[65:72]),record=vals))
        end
    end
    position(buf)==0 || throw(ArgumentError("IGES import: unterminated parameter record"))
    return records
end

function _as_int(value, caller, name)
    value isa Real || throw(ArgumentError("$caller: $name must be a real integer"))
    value isa Bool && throw(ArgumentError("$caller: $name must not be Bool"))
    v=try Float64(value) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: $name must be Float64-representable"))
    end
    (isfinite(v) && isinteger(v)) || throw(ArgumentError(
        "$caller: $name must be a finite integer"))
    (typemin(Int)<=v<=typemax(Int)) || throw(ArgumentError(
        "$caller: $name exceeds the platform Int range"))
    return Int(v)
end

# ── IGES directory-entry-linked entity parse ─────────────────────────────────

# Unlike `_iges_records` (flat, strict) this parser links each parameter record
# to its directory-entry sequence number so entity references can be resolved,
# and captures each entity's DE transform pointer (field 7, columns 49-56) so a
# referenced type 124 matrix can be applied when classifying analytic geometry.
# Records with non-numeric parameters (e.g. Hollerith names) are tolerated and
# marked in `bad`; structural malformation still throws.
function _iges_entity_records(source::AbstractString;with_frame_context::Bool=false)
    isascii(source) || throw(ArgumentError("IGES import: input must be ASCII"))
    types=Dict{Int,Int}(); params=Dict{Int,Vector{Float64}}(); bad=Set{Int}()
    transforms=Dict{Int,Int}()
    forms=Dict{Int,Int}()
    buf=IOBuffer()
    for raw in split(source, r"\r?\n")
        line=length(raw)>=80 ? raw[1:80] : rpad(raw,80)
        section=line[73]
        if section=='D'
            seq=_iges_int_field(line[74:80]); seq===nothing && continue
            if iseven(seq)
                form=_iges_int_field(line[33:40])
                with_frame_context && form!==nothing && (forms[seq-1]=form)
                continue
            end
            t=_iges_int_field(line[1:8]); t===nothing && continue
            types[seq]=t
            xf=_iges_int_field(line[49:56])
            xf!==nothing && xf!=0 && (transforms[seq]=xf)
        elseif section=='P'
            body=rstrip(line[1:64])
            print(buf,body)
            occursin(';',body) || continue
            text=String(take!(buf))
            terminator=findfirst(==(';'),text)
            terminator===nothing && throw(ArgumentError(
                "IGES import: missing record terminator"))
            tail=text[nextind(text,terminator):end]
            isempty(strip(tail)) || throw(ArgumentError(
                "IGES import: unexpected data after parameter-record terminator"))
            payload=text[firstindex(text):prevind(text,terminator)]
            vals=_iges_param_values(payload)
            de=_iges_int_field(line[65:72])
            if de===nothing
                # record whose owning DE cannot be identified: ignore
            elseif vals===nothing
                push!(bad,de)
            else
                params[de]=vals
            end
        end
    end
    position(buf)==0 || throw(ArgumentError(
        "IGES import: unterminated parameter record"))
    return with_frame_context ? (types,params,bad,transforms,(;forms,transforms)) :
                                (types,params,bad,transforms)
end

_iges_int_field(s)=tryparse(Int,strip(s))

function _iges_param_values(payload)
    vals=Float64[]
    for piece in split(payload,',';keepempty=true)
        token=strip(piece)
        isempty(token) && return nothing
        normalized=replace(token,'D'=>'E','d'=>'e')
        v=tryparse(Float64,normalized)
        (v===nothing || !isfinite(v)) && return nothing
        push!(vals,v)
    end
    return vals
end

function _iges_rec(params,bad,de,caller)
    de in bad && throw(ArgumentError(
        "$caller: IGES entity #$de has unsupported parameter data"))
    rec=get(params,de,nothing)
    rec===nothing && throw(ArgumentError(
        "$caller: IGES entity #$de is missing or unparseable"))
    return rec
end

function _iges_param_int(rec,i,caller,name)
    i<=length(rec) || throw(ArgumentError("$caller: $name — record is truncated"))
    return _as_int(rec[i],caller,name)
end

# ── IGES structured solids ───────────────────────────────────────────────────

function _iges_structured_solid(types,params,bad,transforms,caller;frame_context=nothing)
    msbo=sort!([de for (de,t) in types if t==186])
    trimmed=sort!([de for (de,t) in types if t==144])
    bounded=sort!([de for (de,t) in types if t==143])
    tori=sort!([de for (de,t) in types if t==160 || t==198])
    hasbrep=!isempty(msbo)||!isempty(trimmed)||!isempty(bounded)
    hasbrep || isempty(tori) || return _iges_torus_solid(types,params,bad,tori,caller)
    hasbrep || return nothing
    length(msbo)>1 && throw(ArgumentError(
        "$caller: multiple recognized solids are not supported in one import"))
    isempty(tori) || throw(ArgumentError(
        "$caller: multiple recognized solids are not supported in one import"))
    return _iges_brep_surface(types,params,bad,transforms,msbo,trimmed,bounded,caller;frame_context)
end

function _iges_torus_solid(types,params,bad,tori,caller)
    length(tori)>1 && throw(ArgumentError(
        "$caller: multiple recognized solids are not supported in one import"))
    return _iges_torus_surface(types,params,bad,only(tori),caller)
end

function _iges502_point(types,params,bad,vde,idx,caller)
    get(types,vde,0)==502 || throw(ArgumentError(
        "$caller: edge references #$vde which is not a Vertex List (type 502)"))
    rec=_iges_rec(params,bad,vde,caller)
    idx>=1 || throw(ArgumentError("$caller: vertex list index must be positive"))
    # rec[1] is the entity type, rec[2] the vertex count — vertex idx starts
    # at 3+3*(idx-1).
    base=3+3*(idx-1)
    length(rec)>=base+2 || throw(ArgumentError(
        "$caller: vertex list #$vde is truncated at index $idx"))
    return (rec[base],rec[base+1],rec[base+2])
end

_pt_close(a,b,tol)=abs(a[1]-b[1])<=tol && abs(a[2]-b[2])<=tol && abs(a[3]-b[3])<=tol

# Directed segments → vertex ring (unclosed; last point != first). IGES
# composites are expected to be ordered; a greedy reconnect tolerates writers
# that list members out of order or with flipped storage.
function _chain_segments(segs,tol,caller)
    length(segs)>=3 || throw(ArgumentError(
        "$caller: boundary loop has fewer than three edges"))
    if _segments_chained(segs,tol)
        _pt_close(segs[end][2],segs[1][1],tol) || throw(ArgumentError(
            "$caller: boundary loop does not close"))
        return NTuple{3,Float64}[s[1] for s in segs]
    end
    remaining=collect(segs)
    s0=popfirst!(remaining)
    chain=NTuple{3,Float64}[s0[1]]
    lastend=s0[2]
    while !isempty(remaining)
        found=false
        for (i,(a,b)) in enumerate(remaining)
            if _pt_close(a,lastend,tol)
                push!(chain,a); lastend=b; deleteat!(remaining,i); found=true; break
            end
        end
        found && continue
        for (i,(a,b)) in enumerate(remaining)
            if _pt_close(b,lastend,tol)
                push!(chain,b); lastend=a; deleteat!(remaining,i); found=true; break
            end
        end
        found || throw(ArgumentError(
            "$caller: boundary edges do not form a closed chain"))
    end
    _pt_close(lastend,chain[1],tol) || throw(ArgumentError(
        "$caller: boundary loop does not close"))
    return chain
end

function _segments_chained(segs,tol)
    for i in 1:length(segs)-1
        _pt_close(segs[i][2],segs[i+1][1],tol) || return false
    end
    return true
end

# Model-space boundary curves: type 110 lines and type 102 composites of them.
# Returns Vector{(p1,p2)} or nothing (recording the curve type in curvekinds).
function _iges_model_segments(types,params,bad,de,curvekinds,caller)
    t=get(types,de,0)
    rec=_iges_rec(params,bad,de,caller)
    if t==110
        length(rec)>=7 || throw(ArgumentError("$caller: IGES line #$de is truncated"))
        return Tuple{NTuple{3,Float64},NTuple{3,Float64}}[
            ((rec[2],rec[3],rec[4]),(rec[5],rec[6],rec[7]))]
    elseif t==102
        n=_iges_param_int(rec,2,caller,"composite curve member count")
        length(rec)>=2+n || throw(ArgumentError(
            "$caller: composite curve #$de is truncated"))
        segs=Tuple{NTuple{3,Float64},NTuple{3,Float64}}[]
        for k in 1:n
            part=_iges_model_segments(types,params,bad,
                       _iges_param_int(rec,2+k,caller,"composite curve member"),
                       curvekinds,caller)
            part===nothing && return nothing
            append!(segs,part)
        end
        return segs
    end
    push!(curvekinds,t)
    return nothing
end

# Resolve a 510 Loop (edge-list topology) to a vertex ring.
function _iges_loop508(types,params,bad,de,curvekinds,caller)
    get(types,de,0)==508 || throw(ArgumentError(
        "$caller: face references #$de which is not a Loop (type 508)"))
    rec=_iges_rec(params,bad,de,caller)
    n=_iges_param_int(rec,2,caller,"loop edge count")
    edges=Tuple{NTuple{3,Float64},NTuple{3,Float64}}[]
    i=3
    for _ in 1:n
        length(rec)>=i+4 || throw(ArgumentError("$caller: loop #$de is truncated"))
        typ=_iges_param_int(rec,i,caller,"loop entry type")
        ede=_iges_param_int(rec,i+1,caller,"loop edge list")
        ndx=_iges_param_int(rec,i+2,caller,"loop edge index")
        of=_iges_param_int(rec,i+3,caller,"loop edge orientation")
        npc=_iges_param_int(rec,i+4,caller,"loop parameter-curve count")
        npc>=0 || throw(ArgumentError("$caller: loop #$de has a negative parameter count"))
        i+=5+2*npc
        length(rec)>=i-1 || throw(ArgumentError("$caller: loop #$de is truncated"))
        typ==0 || throw(ArgumentError(
            "$caller: loop #$de uses non-edge entries (type $typ) — unsupported"))
        get(types,ede,0)==504 || throw(ArgumentError(
            "$caller: loop #$de edge #$ede is not an Edge List (type 504)"))
        erec=_iges_rec(params,bad,ede,caller)
        ndx>=1 || throw(ArgumentError("$caller: loop #$de edge index must be positive"))
        # erec[1] is the entity type, erec[2] the edge count — edge ndx starts
        # at 3+5*(ndx-1) (CURV,SVP,SVI,TVP,TVI).
        base=3+5*(ndx-1)
        length(erec)>=base+4 || throw(ArgumentError(
            "$caller: edge list #$ede is truncated at edge $ndx"))
        cde=_iges_param_int(erec,base,caller,"edge curve")
        ct=get(types,cde,0)
        ct==110 || (push!(curvekinds,ct); return nothing)
        svp=_iges_param_int(erec,base+1,caller,"edge start vertex list")
        svi=_iges_param_int(erec,base+2,caller,"edge start vertex index")
        tvp=_iges_param_int(erec,base+3,caller,"edge end vertex list")
        tvi=_iges_param_int(erec,base+4,caller,"edge end vertex index")
        sv=_iges502_point(types,params,bad,svp,svi,caller)
        tv=_iges502_point(types,params,bad,tvp,tvi,caller)
        push!(edges,of==0 ? (tv,sv) : (sv,tv))
    end
    isempty(edges) && throw(ArgumentError("$caller: loop #$de is empty"))
    tol=1e-9*max(_poly_scale(vcat([s[1] for s in edges],[s[2] for s in edges])),1.0)
    return _chain_segments(edges,tol,caller)
end

# Resolve a face boundary entity (142 curve-on-surface, 141 boundary, 102/110
# model curves, or a 508 loop) to a vertex ring, or nothing for unsupported
# curve kinds (recorded in curvekinds).
function _iges_boundary(types,params,bad,de,curvekinds,caller;
                        frame_context=nothing,expected_surface=nothing)
    t=get(types,de,0)
    rec=_iges_rec(params,bad,de,caller)
    if t==142
        length(rec)>=5 || throw(ArgumentError(
            "$caller: curve-on-surface #$de is truncated"))
        parameter=_iges_param_int(rec,4,caller,"curve-on-surface parameter curve")
        model=_iges_param_int(rec,5,caller,"curve-on-surface model curve")
        if model!=0
            return _iges_boundary(types,params,bad,model,curvekinds,caller;
                                  frame_context,expected_surface)
        end
        return _iges_plane_uv_wire(types,params,bad,de,parameter,rec,caller,
                                   frame_context,expected_surface)
    elseif t==141
        length(rec)>=5 || throw(ArgumentError("$caller: boundary #$de is truncated"))
        btype=_iges_param_int(rec,2,caller,"boundary type")
        btype in (0,1) || throw(ArgumentError(
            "$caller: boundary #$de has invalid representation type $btype"))
        nb=_iges_param_int(rec,5,caller,"boundary curve count")
        segs=Tuple{NTuple{3,Float64},NTuple{3,Float64}}[]
        i=6
        for _ in 1:nb
            length(rec)>=i+2 || throw(ArgumentError("$caller: boundary #$de is truncated"))
            mde=_iges_param_int(rec,i,caller,"boundary model curve")
            mflag=_iges_param_int(rec,i+1,caller,"boundary curve orientation")
            npc=_iges_param_int(rec,i+2,caller,"boundary parameter-curve count")
            npc>=0 || throw(ArgumentError(
                "$caller: boundary #$de has a negative parameter count"))
            i+=3+npc
            length(rec)>=i-1 || throw(ArgumentError("$caller: boundary #$de is truncated"))
            part=_iges_model_segments(types,params,bad,mde,curvekinds,caller)
            part===nothing && return nothing
            if mflag==2
                part=reverse!([(b,a) for (a,b) in part])
            elseif mflag!=1
                throw(ArgumentError(
                    "$caller: boundary #$de uses curve orientation flag $mflag — unsupported"))
            end
            append!(segs,part)
        end
        isempty(segs) && throw(ArgumentError("$caller: boundary #$de is empty"))
        tol=1e-9*max(_poly_scale(vcat([s[1] for s in segs],[s[2] for s in segs])),1.0)
        return _chain_segments(segs,tol,caller)
    elseif t==102 || t==110
        segs=_iges_model_segments(types,params,bad,de,curvekinds,caller)
        segs===nothing && return nothing
        tol=1e-9*max(_poly_scale(vcat([s[1] for s in segs],[s[2] for s in segs])),1.0)
        return _chain_segments(segs,tol,caller)
    elseif t==508
        return _iges_loop508(types,params,bad,de,curvekinds,caller)
    end
    push!(curvekinds,t)
    return nothing
end

# Face over type 144 Trimmed Parametric Surface.
# Returns (rings, surface_type, surface_de); rings is empty for an untrimmed
# natural-boundary face (only meaningful on a torus) or unresolvable curves.
function _iges_face144(types,params,bad,de,curvekinds,caller;frame_context=nothing)
    rec=_iges_rec(params,bad,de,caller)
    length(rec)>=5 || throw(ArgumentError(
        "$caller: trimmed surface #$de is truncated"))
    surf_de=_iges_param_int(rec,2,caller,"trimmed surface base")
    n1=_iges_param_int(rec,3,caller,"outer-boundary flag")
    n2=_iges_param_int(rec,4,caller,"inner-boundary count")
    n2>=0 || throw(ArgumentError("$caller: trimmed surface #$de has a negative inner count"))
    length(rec)>=5+n2 || throw(ArgumentError("$caller: trimmed surface #$de is truncated"))
    stype=get(types,surf_de,0)
    stype!=0 || throw(ArgumentError(
        "$caller: trimmed surface #$de references missing surface #$surf_de"))
    n1==0 || n1==1 || throw(ArgumentError(
        "$caller: trimmed surface #$de outer-boundary flag $n1 is invalid"))
    if n1==0
        n2==0 || throw(ArgumentError("$caller: trimmed surface #$de has inner wires without an outer wire"))
        stype==198 || throw(ArgumentError(
            "$caller: trimmed surface #$de on type $stype has no outer boundary"))
        return Vector{NTuple{3,Float64}}[],stype,surf_de
    end
    ptro=_iges_param_int(rec,5,caller,"outer boundary")
    ptro!=0 || throw(ArgumentError(
        "$caller: trimmed surface #$de has no outer boundary"))
    ring=_iges_boundary(types,params,bad,ptro,curvekinds,caller;
                        frame_context,expected_surface=surf_de)
    ring===nothing && return Vector{NTuple{3,Float64}}[],stype,surf_de
    rings=Vector{NTuple{3,Float64}}[ring]
    for index in 1:n2
        inner=_iges_boundary(types,params,bad,_iges_param_int(rec,5+index,caller,"inner boundary"),curvekinds,caller;
                             frame_context,expected_surface=surf_de)
        inner===nothing && return Vector{NTuple{3,Float64}}[],stype,surf_de
        push!(rings,inner)
    end
    return rings,stype,surf_de
end

# Face over type 510 Face (manifold-solid boundary).
# Returns (rings, surface_type, surface_de); rings is empty for unresolvable
# curve kinds.
function _iges_face510(types,params,bad,de,curvekinds,caller)
    rec=_iges_rec(params,bad,de,caller)
    length(rec)>=4 || throw(ArgumentError("$caller: face #$de is truncated"))
    surf_de=_iges_param_int(rec,2,caller,"face surface")
    n=_iges_param_int(rec,3,caller,"face loop count")
    outer=_iges_param_int(rec,4,caller,"face outer-loop flag")
    n>=1 || throw(ArgumentError("$caller: face #$de has no boundary loops"))
    n==1 || outer in (0,1) || throw(ArgumentError(
        "$caller: holed face #$de has an invalid outer-loop flag"))
    length(rec)>=4+n || throw(ArgumentError("$caller: face #$de is truncated"))
    stype=get(types,surf_de,0)
    stype!=0 || throw(ArgumentError(
        "$caller: face #$de references missing surface #$surf_de"))
    rings=Vector{NTuple{3,Float64}}[]
    for index in 1:n
        ring=_iges_loop508(types,params,bad,
            _iges_param_int(rec,4+index,caller,"face loop"),curvekinds,caller)
        ring===nothing && return Vector{NTuple{3,Float64}}[],stype,surf_de
        push!(rings,ring)
    end
    n>1 && outer==0 && (rings=_brep_face_outer_wire_order(rings,caller))
    return rings,stype,surf_de
end

# Plane parameters for type 108 (implicit plane) and 190 (plane surface).
function _iges_plane_params(types,params,bad,surf_de,caller;frame_context=nothing)
    st=get(types,surf_de,0)
    rec=_iges_rec(params,bad,surf_de,caller)
    if st==108
        length(rec)>=5 || throw(ArgumentError("$caller: plane #$surf_de is truncated"))
        nrm=(rec[2],rec[3],rec[4]); d=rec[5]
        un=_brep_vunit(nrm,caller)
        all(isfinite,(d,)) || throw(ArgumentError(
            "$caller: plane #$surf_de has a non-finite offset"))
        return un,(un[1]*d,un[2]*d,un[3]*d)
    elseif st==190
        if frame_context!==nothing && get(frame_context.transforms,surf_de,0)!=0
            origin,x,y=_iges_plane_uv_frame(types,params,bad,surf_de,caller,frame_context)
            return _brep_vunit(_brep_vcross(x,y),caller),origin
        end
        length(rec)>=3 || throw(ArgumentError(
            "$caller: plane surface #$surf_de is truncated"))
        pde=_iges_param_int(rec,2,caller,"plane surface point")
        nde=_iges_param_int(rec,3,caller,"plane surface normal")
        get(types,pde,0)==116 || throw(ArgumentError(
            "$caller: plane surface #$surf_de point #$pde is not a Point (type 116)"))
        get(types,nde,0)==123 || throw(ArgumentError(
            "$caller: plane surface #$surf_de normal #$nde is not a Direction (type 123)"))
        prec=_iges_rec(params,bad,pde,caller)
        nrec=_iges_rec(params,bad,nde,caller)
        length(prec)>=4 || throw(ArgumentError("$caller: point #$pde is truncated"))
        length(nrec)>=4 || throw(ArgumentError("$caller: direction #$nde is truncated"))
        p0=(prec[2],prec[3],prec[4]); nrm=(nrec[2],nrec[3],nrec[4])
        all(isfinite,p0) || throw(ArgumentError("$caller: point #$pde is non-finite"))
        return _brep_vunit(nrm,caller),p0
    end
    return nothing
end

# Return literal wire groups per Face, preserving outer/inner boundary roles.
function _iges_brep_faces(types,params,bad,msbo,trimmed,bounded,caller;frame_context=nothing)
    facerecs=Tuple{Vector{Vector{NTuple{3,Float64}}},Int,Int}[]
    curvekinds=Set{Int}(); seen=Set{Int}()
    for de in msbo
        rec=_iges_rec(params,bad,de,caller)
        nv=_iges_param_int(rec,4,caller,"MSBO void-shell count")
        nv>=0 || throw(ArgumentError("$caller: MSBO #$de has a negative void count"))
        length(rec)>=4+2*nv || throw(ArgumentError("$caller: MSBO #$de is truncated"))
        shells=Tuple{Int,Int,Int}[]
        push!(shells,(1,_iges_param_int(rec,2,caller,"MSBO shell"),
                      _iges_param_int(rec,3,caller,"MSBO shell orientation")))
        for k in 1:nv
            push!(shells,(-1,_iges_param_int(rec,4+2k-1,caller,"MSBO void shell"),
                          _iges_param_int(rec,4+2k,caller,"MSBO void orientation")))
        end
        for (role,sde,sflag) in shells
            get(types,sde,0)==514 || throw(ArgumentError(
                "$caller: MSBO #$de references #$sde which is not a Shell (type 514)"))
            srec=_iges_rec(params,bad,sde,caller)
            nf=_iges_param_int(srec,2,caller,"shell face count")
            nf>=1 || throw(ArgumentError("$caller: shell #$sde is empty"))
            length(srec)>=2+2*nf || throw(ArgumentError("$caller: shell #$sde is truncated"))
            for k in 1:nf
                fde=_iges_param_int(srec,2+2k-1,caller,"shell face")
                fof=_iges_param_int(srec,2+2k,caller,"shell face orientation")
                get(types,fde,0)==510 || throw(ArgumentError(
                    "$caller: shell #$sde member #$fde is not a Face (type 510)"))
                rings,stype,surf_de=_iges_face510(types,params,bad,fde,curvekinds,caller)
                push!(seen,stype)
                flip=(fof==0)!=(sflag==0)
                for r in rings
                    flip && reverse!(r)
                end
                push!(facerecs,(rings,role,surf_de))
            end
        end
    end
    for de in trimmed
        rings,stype,surf_de=_iges_face144(types,params,bad,de,curvekinds,caller;frame_context)
        push!(seen,stype)
        push!(facerecs,(rings,1,surf_de))
    end
    for de in bounded
        rec=_iges_rec(params,bad,de,caller)
        length(rec)>=4 || throw(ArgumentError("$caller: bounded surface #$de is truncated"))
        _iges_param_int(rec,1,caller,"bounded surface entity type")==143 || throw(ArgumentError(
            "$caller: bounded surface #$de parameter type disagrees with its directory entry"))
        representation=_iges_param_int(rec,2,caller,"bounded surface type")
        representation in (0,1) || throw(ArgumentError(
            "$caller: bounded surface #$de has invalid representation type $representation"))
        surf_de=_iges_param_int(rec,3,caller,"bounded surface base")
        nb=_iges_param_int(rec,4,caller,"bounded surface boundary count")
        nb>=1 || throw(ArgumentError("$caller: bounded surface #$de has no boundaries"))
        length(rec)>=4+nb || throw(ArgumentError("$caller: bounded surface #$de is truncated"))
        stype=get(types,surf_de,0)
        stype!=0 || throw(ArgumentError(
            "$caller: bounded surface #$de references missing surface #$surf_de"))
        push!(seen,stype)
        refs=[_iges_param_int(rec,4+index,caller,"bounded surface boundary") for index in 1:nb]
        allunique(refs) || throw(ArgumentError("$caller: bounded surface #$de repeats a boundary"))
        rings=Vector{NTuple{3,Float64}}[]
        for boundary in refs
            boundary_type=get(types,boundary,0)
            if boundary_type in (141,142)
                boundary_rec=_iges_rec(params,bad,boundary,caller)
                _iges_param_int(boundary_rec,1,caller,"boundary entity type")==boundary_type ||
                    throw(ArgumentError("$caller: boundary #$boundary parameter type disagrees with its directory entry"))
                surface_index=boundary_type==141 ? 4 : 3
                _iges_param_int(boundary_rec,surface_index,caller,"boundary surface")==surf_de ||
                    throw(ArgumentError("$caller: bounded surface #$de and boundary #$boundary reference different surfaces"))
            end
            ring=_iges_boundary(types,params,bad,boundary,curvekinds,caller;
                                frame_context,expected_surface=surf_de)
            if ring===nothing
                empty!(rings);break
            end
            push!(rings,ring)
        end
        length(rings)>1 && (rings=_brep_face_outer_wire_order(rings,caller))
        push!(facerecs,(rings,1,surf_de))
    end
    return facerecs,curvekinds,seen
end

function _iges_brep_surface(types,params,bad,transforms,msbo,trimmed,bounded,caller;frame_context=nothing)
    facerecs,curvekinds,seen=_iges_brep_faces(types,params,bad,msbo,trimmed,bounded,caller;frame_context)
    planar=!isempty(facerecs); ntorus=0; torus_de=0
    face_rings=Vector{Vector{NTuple{3,Float64}}}[]; roles=Int[]
    for (rings,role,surf_de) in facerecs
        stype=get(types,surf_de,0)
        if stype==198 || stype==120
            planar=false; ntorus+=1; torus_de=surf_de; continue
        end
        if stype==108 || stype==190
            isempty(rings) && (planar=false; continue)
            plane=_iges_plane_params(types,params,bad,surf_de,caller;frame_context)
            nrm,p0=plane
            for ring in rings
                scale=_ring_scale(ring)
                _check_coplanar(ring,nrm,p0,1e-9*max(scale,1.0),surf_de,caller)
            end
            push!(face_rings,rings); push!(roles,role); continue
        end
        planar=false
    end
    if planar
        surface=_polyhedral_surface_faces(face_rings,roles,caller)
        return surface
    end
    if ntorus==1 && length(facerecs)==1
        rings=facerecs[1][1]
        length(rings)<=1 || throw(ArgumentError("$caller: holed curved faces are not supported"))
        ring=isempty(rings) ? NTuple{3,Float64}[] : only(rings)
        if get(types,torus_de,0)==120
            return _iges_torus120(
                types,params,bad,transforms,torus_de,ring,caller)
        end
        (isempty(ring) || _ring_degenerate(ring)) || throw(ArgumentError(
            "$caller: trimmed type-198 torus faces are not supported (full torus only)"))
        return _iges_torus_surface(types,params,bad,torus_de,caller)
    end
    kinds=sort!(collect(union(seen,curvekinds)))
    isempty(kinds) && push!(kinds,0)
    throw(ArgumentError(
        "$caller: unsupported IGES BRep face or edge topology; saw entity types $(kinds)"))
end

function _iges_torus_surface(types,params,bad,de,caller)
    t=get(types,de,0)
    rec=_iges_rec(params,bad,de,caller)
    center=(0.0,0.0,0.0); z=(0.0,0.0,1.0); x=nothing
    if t==160
        length(rec)>=9 || throw(ArgumentError("$caller: torus #$de is truncated"))
        R=rec[2]; r=rec[3]
        center=(rec[4],rec[5],rec[6]); z=(rec[7],rec[8],rec[9])
    elseif t==198
        length(rec)>=5 || throw(ArgumentError("$caller: toroidal surface #$de is truncated"))
        pde=_iges_param_int(rec,2,caller,"torus center point")
        ade=_iges_param_int(rec,3,caller,"torus axis direction")
        get(types,pde,0)==116 || throw(ArgumentError(
            "$caller: toroidal surface #$de center #$pde is not a Point (type 116)"))
        get(types,ade,0)==123 || throw(ArgumentError(
            "$caller: toroidal surface #$de axis #$ade is not a Direction (type 123)"))
        prec=_iges_rec(params,bad,pde,caller)
        arec=_iges_rec(params,bad,ade,caller)
        length(prec)>=4 || throw(ArgumentError("$caller: point #$pde is truncated"))
        length(arec)>=4 || throw(ArgumentError("$caller: direction #$ade is truncated"))
        center=(prec[2],prec[3],prec[4]); z=(arec[2],arec[3],arec[4])
        R=rec[4]; r=rec[5]
        if length(rec)>=6
            rde=_iges_param_int(rec,6,caller,"torus reference direction")
            rde!=0 || (x=nothing)
            if rde!=0
                get(types,rde,0)==123 || throw(ArgumentError(
                    "$caller: toroidal surface #$de reference #$rde is not a Direction"))
                rrec=_iges_rec(params,bad,rde,caller)
                length(rrec)>=4 || throw(ArgumentError(
                    "$caller: direction #$rde is truncated"))
                x=(rrec[2],rrec[3],rrec[4])
            end
        end
    else
        throw(ArgumentError("$caller: entity #$de type $t is not a torus"))
    end
    (isfinite(R) && isfinite(r) && R>0 && r>0) || throw(ArgumentError(
        "$caller: torus #$de radii must be positive"))
    r<R || throw(ArgumentError(
        "$caller: torus #$de is not a ring torus (minor radius ≥ major radius)"))
    all(isfinite,center) || throw(ArgumentError("$caller: torus #$de has a non-finite center"))
    all(isfinite,z) || throw(ArgumentError("$caller: torus #$de has a non-finite axis"))
    return _torus_surface(center,z,x,R,r,caller)
end

# Transform (type 124) referenced by an entity's DE transform
# field → ((row1,row2,row3), translation), or nothing for the identity.
# Under `rigid` rotation columns must be orthonormal — anything else is not
# a rigid motion and would distort the classified circle. Entity-level
# transforms feeding analytic classification stay rigid; a solid-root
# transform applies to the already-triangulated product, where any finite
# nonsingular affine is exact, so the root passes rigid=false.
function _iges_de_transform(types,params,bad,transforms,de,caller;rigid::Bool=true)
    tde=get(transforms,de,0)
    tde==0 && return nothing
    get(types,tde,0)==124 || throw(ArgumentError(
        "$caller: entity #$de references #$tde which is not a Transformation " *
        "Matrix (type 124)"))
    rec=_iges_rec(params,bad,tde,caller)
    length(rec)>=13 || throw(ArgumentError(
        "$caller: transformation matrix #$tde is truncated"))
    # Type 124 stores the translation interleaved: R11,R12,R13,T1, R21,...,T3.
    R=((rec[2],rec[3],rec[4]),(rec[6],rec[7],rec[8]),(rec[10],rec[11],rec[12]))
    t=(rec[5],rec[9],rec[13])
    vals=(R[1]...,R[2]...,R[3]...,t...)
    all(isfinite,vals) || throw(ArgumentError(
        "$caller: transformation matrix #$tde is non-finite"))
    if rigid
        for i in 1:3, j in i:3
            col_i=(R[1][i],R[2][i],R[3][i]); col_j=(R[1][j],R[2][j],R[3][j])
            want=i==j ? 1.0 : 0.0
            abs(_brep_vdot(col_i,col_j)-want)<=1e-6 || throw(ArgumentError(
                "$caller: transformation matrix #$tde is not a rigid motion"))
        end
    else
        determinant=R[1][1]*(R[2][2]*R[3][3]-R[2][3]*R[3][2])-
            R[1][2]*(R[2][1]*R[3][3]-R[2][3]*R[3][1])+
            R[1][3]*(R[2][1]*R[3][2]-R[2][2]*R[3][1])
        determinant==0 && throw(ArgumentError(
            "$caller: transformation matrix #$tde is singular"))
    end
    return R,t
end

# Apply (R,t) to a point (translate=true) or a direction (translate=false).
function _iges_xf_apply(xf,p,translate::Bool)
    xf===nothing && return p
    R,t=xf
    q=(R[1][1]*p[1]+R[1][2]*p[2]+R[1][3]*p[3],
       R[2][1]*p[1]+R[2][2]*p[2]+R[2][3]*p[3],
       R[3][1]*p[1]+R[3][2]*p[2]+R[3][3]*p[3])
    return translate ? (q[1]+t[1],q[2]+t[2],q[3]+t[3]) : q
end

# Type 120 Surface of Revolution → full ring torus. The generatrix must be a
# complete circular arc (type 100, start == end point) whose plane contains
# the revolution axis (a type 110 line), swept through a full 2π. `ring` is
# the resolved face boundary: OCC-style exports carry the (u,v)-param-box
# seam, whose coordinates sit off the surface and carry no trim — ignored.
# Any ring vertex landing ON the torus is a real 3-D trim → explicit blocker.
function _iges_torus120(types,params,bad,transforms,de,ring,caller)
    rec=_iges_rec(params,bad,de,caller)
    length(rec)>=5 || throw(ArgumentError(
        "$caller: surface of revolution #$de is truncated"))
    lde=_iges_param_int(rec,2,caller,"revolution axis line")
    gde=_iges_param_int(rec,3,caller,"revolution generatrix")
    sa,ea=rec[4],rec[5]
    (isfinite(sa) && isfinite(ea)) || throw(ArgumentError(
        "$caller: surface of revolution #$de has a non-finite sweep"))
    get(types,lde,0)==110 || throw(ArgumentError(
        "$caller: surface of revolution #$de axis #$lde is not a Line " *
        "(type 110)"))
    lrec=_iges_rec(params,bad,lde,caller)
    length(lrec)>=7 || throw(ArgumentError("$caller: line #$lde is truncated"))
    lxf=_iges_de_transform(types,params,bad,transforms,lde,caller)
    p1=_iges_xf_apply(lxf,(lrec[2],lrec[3],lrec[4]),true)
    p2=_iges_xf_apply(lxf,(lrec[5],lrec[6],lrec[7]),true)
    (all(isfinite,p1) && all(isfinite,p2)) || throw(ArgumentError(
        "$caller: line #$lde is non-finite"))
    axis=_brep_vunit(_brep_vsub(p2,p1),caller)
    span=ea-sa
    abs(span-2π)<=1e-6*max(1.0,abs(span)) || throw(ArgumentError(
        "$caller: surface of revolution #$de is not a full 2π sweep"))
    get(types,gde,0)==100 || throw(ArgumentError(
        "$caller: surface of revolution #$de generatrix #$gde is not a " *
        "Circular Arc (type 100)"))
    grec=_iges_rec(params,bad,gde,caller)
    length(grec)>=8 || throw(ArgumentError("$caller: arc #$gde is truncated"))
    zl,xc,yc,x1,y1,x2,y2=grec[2],grec[3],grec[4],
                          grec[5],grec[6],grec[7],grec[8]
    all(isfinite,(zl,xc,yc,x1,y1,x2,y2)) || throw(ArgumentError(
        "$caller: arc #$gde is non-finite"))
    rl=hypot(x1-xc,y1-yc)
    rl>0 || throw(ArgumentError("$caller: arc #$gde has a zero radius"))
    hypot(x1-x2,y1-y2)<=1e-9*max(1.0,rl) || throw(ArgumentError(
        "$caller: revolution #$de generatrix #$gde is not a full circle"))
    gxf=_iges_de_transform(types,params,bad,transforms,gde,caller)
    C=_iges_xf_apply(gxf,(xc,yc,zl),true)
    n=_iges_xf_apply(gxf,(0.0,0.0,1.0),false)
    all(isfinite,C) || throw(ArgumentError("$caller: arc #$gde is non-finite"))
    n=_brep_vunit(n,caller)
    tol=1e-7*max(1.0,rl,sqrt(_brep_vdot(C,C)))
    # A torus generatrix circle lies in a plane through the revolution axis:
    # the axis direction is parallel to the circle plane and the axis itself
    # satisfies the plane equation.
    abs(_brep_vdot(axis,n))<=1e-7 || throw(ArgumentError(
        "$caller: revolution #$de axis is not parallel to the generatrix " *
        "plane — not a torus"))
    abs(_brep_vdot(_brep_vsub(p1,C),n))<=tol || throw(ArgumentError(
        "$caller: revolution #$de axis does not lie in the generatrix " *
        "plane — not a torus"))
    rel=_brep_vsub(C,p1)
    axial=_brep_vdot(rel,axis)
    radial=_brep_vsub(rel,(axis[1]*axial,axis[2]*axial,axis[3]*axial))
    R=sqrt(_brep_vdot(radial,radial))
    (isfinite(R) && R>rl) || throw(ArgumentError(
        "$caller: revolution #$de generatrix reaches the axis — " *
        "not a ring torus"))
    center=(p1[1]+axis[1]*axial,p1[2]+axis[2]*axial,p1[3]+axis[3]*axial)
    x=_brep_vunit(radial,caller)
    r2=rl*rl
    for p in ring
        d=_brep_vsub(p,center)
        av=_brep_vdot(d,axis)
        rv=_brep_vsub(d,(axis[1]*av,axis[2]*av,axis[3]*av))
        rho=sqrt(_brep_vdot(rv,rv))
        abs((rho-R)^2+av*av-r2)<=1e-7*max(1.0,R*R,r2) && throw(ArgumentError(
            "$caller: trimmed surface-of-revolution faces are not " *
            "supported (full torus only)"))
    end
    return _torus_surface(center,axis,x,R,rl,caller)
end

function _checked_brep_add(args...)
    length(args)>=4 || throw(ArgumentError("BRep: internal checked-add contract"))
    caller=args[end-1]; name=args[end]
    total=0
    try
        for value in args[1:end-2]
            value isa Int || throw(ArgumentError("$caller: $name is not an Int count"))
            total=Base.checked_add(total,value)
        end
    catch err
        err isa InterruptException && rethrow()
        err isa ArgumentError && rethrow()
        throw(ArgumentError("$caller: $name overflows the platform Int range"))
    end
    return total
end

function _checked_brep_mul(a::Int,b::Int,caller,name)
    try
        return Base.checked_mul(a,b)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: $name overflows the platform Int range"))
    end
end

function _expand_knots(mults, knots, caller)
    mults isa Vector && knots isa Vector || throw(ArgumentError(
        "$caller: knot multiplicities and knots must be lists"))
    length(mults)==length(knots) || throw(ArgumentError(
        "$caller: knot multiplicity count mismatch"))
    expanded=Tuple{Int,Float64}[]
    total=0
    for (m,k) in zip(mults,knots)
        mm=_as_int(m,caller,"knot multiplicity")
        mm>=1 || throw(ArgumentError("$caller: knot multiplicity must be ≥ 1"))
        kk=try Float64(k) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("$caller: knot must be Float64-representable"))
        end
        isfinite(kk) || throw(ArgumentError("$caller: non-finite knot"))
        total=try Base.checked_add(total,mm) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("$caller: expanded knot count overflows Int"))
        end
        total<=_MAX_BREP_KNOT_VALUES || throw(ArgumentError(
            "$caller: expanded knot count $total exceeds $_MAX_BREP_KNOT_VALUES"))
        push!(expanded,(mm,kk))
    end
    U=Float64[]; sizehint!(U,total)
    for (mm,kk) in expanded, _ in 1:mm
        push!(U,kk)
    end
    return U
end

function _ref_points(entities, arg)
    arg isa Vector || return nothing
    points=NTuple{3,Float64}[]
    for item in arg
        p=_deref_point(entities,item)
        p===nothing && return nothing
        push!(points,p)
    end
    return points
end

function _float_vec(arg, caller)
    arg isa Vector || throw(ArgumentError("$caller: expected a numeric list"))
    vals=Float64[]
    for item in arg
        item isa Real || throw(ArgumentError("$caller: expected numbers"))
        v=try Float64(item) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("$caller: number must be Float64-representable"))
        end
        isfinite(v) || throw(ArgumentError("$caller: non-finite number"))
        push!(vals,v)
    end
    return vals
end

function _skip_name(args)
    return !isempty(args) && args[1] isa AbstractString ? 2 : 1
end

function _bspline_curve_from_args(entities, degree_arg, points_arg, mults_arg, knots_arg,
                                  weights_arg, caller)
    degree=_as_int(degree_arg,caller,"degree")
    points=_ref_points(entities, points_arg)
    points===nothing && throw(ArgumentError("$caller: missing control points"))
    knots=_expand_knots(mults_arg, knots_arg, caller)
    weights=weights_arg===nothing ? nothing : _float_vec(weights_arg, caller)
    return NURBSCurve(degree, knots, points, weights)
end

function _complex_parts(ent::StepEntity, caller)
    parts=Dict{String,StepEntity}()
    for part in ent.args
        part isa StepEntity || continue
        haskey(parts,part.kind) && throw(ArgumentError(
            "$caller: duplicate complex component $(part.kind)"))
        parts[part.kind]=part
    end
    return parts
end

function _step_nurbs_curve(ent::StepEntity, entities)
    if ent.kind=="B_SPLINE_CURVE_WITH_KNOTS"
        i=_skip_name(ent.args)
        length(ent.args)>=i+6 || return nothing
        return _bspline_curve_from_args(entities, ent.args[i], ent.args[i+1],
                                        ent.args[i+5], ent.args[i+6], nothing,
                                        "import_nurbs_step")
    elseif ent.kind=="COMPLEX"
        parts=_complex_parts(ent,"import_nurbs_step")
        haskey(parts,"B_SPLINE_CURVE") || return nothing
        haskey(parts,"B_SPLINE_CURVE_WITH_KNOTS") || return nothing
        bc=parts["B_SPLINE_CURVE"]; bk=parts["B_SPLINE_CURVE_WITH_KNOTS"]
        length(bc.args)>=2 && length(bk.args)>=2 || return nothing
        weights=if haskey(parts,"RATIONAL_B_SPLINE_CURVE") && !isempty(parts["RATIONAL_B_SPLINE_CURVE"].args)
            parts["RATIONAL_B_SPLINE_CURVE"].args[1]
        else
            nothing
        end
        return _bspline_curve_from_args(entities, bc.args[1], bc.args[2],
                                        bk.args[1], bk.args[2], weights,
                                        "import_nurbs_step")
    end
    return nothing
end

function _nested_ref_points(entities, arg)
    arg isa Vector || return nothing
    rows=Vector{NTuple{3,Float64}}[]
    for row in arg
        pts=_ref_points(entities,row)
        pts===nothing && return nothing
        push!(rows,pts)
    end
    isempty(rows) && return nothing
    nv=length(rows[1])
    all(length(r)==nv for r in rows) || return nothing
    nu=length(rows)
    C=Matrix{NTuple{3,Float64}}(undef,nu,nv)
    for i in 1:nu, j in 1:nv
        C[i,j]=rows[i][j]
    end
    return C
end

function _nested_float_matrix(arg, caller)
    arg isa Vector || throw(ArgumentError("$caller: weights must be a nested list"))
    isempty(arg) && throw(ArgumentError("$caller: weight matrix must not be empty"))
    rows=Vector{Float64}[]
    for row in arg
        push!(rows,_float_vec(row,caller))
    end
    nv=length(rows[1])
    nv>0 || throw(ArgumentError("$caller: weight rows must not be empty"))
    all(length(row)==nv for row in rows) || throw(ArgumentError(
        "$caller: weight rows must have equal lengths"))
    nu=length(rows)
    W=Matrix{Float64}(undef,nu,nv)
    for i in 1:nu, j in 1:nv
        W[i,j]=rows[i][j]
    end
    return W
end

function _bspline_surface_from_args(entities,du_arg,dv_arg,points_arg,
                                    u_mults_arg,v_mults_arg,u_knots_arg,v_knots_arg,
                                    weights_arg,caller)
    du=_as_int(du_arg,caller,"degree_u")
    dv=_as_int(dv_arg,caller,"degree_v")
    C=_nested_ref_points(entities,points_arg)
    C===nothing && throw(ArgumentError("$caller: missing surface control points"))
    u_knots=_expand_knots(u_mults_arg,u_knots_arg,caller)
    v_knots=_expand_knots(v_mults_arg,v_knots_arg,caller)
    weights=weights_arg===nothing ? nothing : _nested_float_matrix(weights_arg,caller)
    return NURBSSurface(du,dv,u_knots,v_knots,C,weights)
end

function _step_nurbs_surface(ent::StepEntity, entities, caller="import_nurbs_step")
    if ent.kind=="B_SPLINE_SURFACE_WITH_KNOTS"
        i=_skip_name(ent.args)
        length(ent.args)>=i+10 || return nothing
        return _bspline_surface_from_args(entities,ent.args[i],ent.args[i+1],
            ent.args[i+2],ent.args[i+7],ent.args[i+8],ent.args[i+9],ent.args[i+10],
            nothing,caller)
    elseif ent.kind=="COMPLEX"
        parts=_complex_parts(ent,caller)
        haskey(parts,"B_SPLINE_SURFACE") || return nothing
        haskey(parts,"B_SPLINE_SURFACE_WITH_KNOTS") || return nothing
        bs=parts["B_SPLINE_SURFACE"]; bk=parts["B_SPLINE_SURFACE_WITH_KNOTS"]
        length(bs.args)>=3 && length(bk.args)>=4 || return nothing
        weights=if haskey(parts,"RATIONAL_B_SPLINE_SURFACE") &&
                   !isempty(parts["RATIONAL_B_SPLINE_SURFACE"].args)
            parts["RATIONAL_B_SPLINE_SURFACE"].args[1]
        else
            nothing
        end
        return _bspline_surface_from_args(entities,bs.args[1],bs.args[2],bs.args[3],
            bk.args[1],bk.args[2],bk.args[3],bk.args[4],weights,
            caller)
    end
    return nothing
end

"""
    import_nurbs_step(path) -> Vector

Import supported STEP `B_SPLINE_CURVE_WITH_KNOTS` and
`B_SPLINE_SURFACE_WITH_KNOTS` entities as native [`NURBSCurve`](@ref) and
[`NURBSSurface`](@ref) objects, including supported complex rational curve and
surface forms. Returns every recognized object in STEP entity order and blocks
when none are present.
"""
function import_nurbs_step(path::AbstractString)
    isfile(path) || throw(ArgumentError("import_nurbs_step: missing file $path"))
    source=read(path,String)
    occursin("ISO-10303-21",source) || throw(ArgumentError(
        "import_nurbs_step: $path is not an ISO-10303-21 STEP file"))
    entities=parse_step_entities(source)
    objects=Any[]
    for ent in sort!(collect(values(entities)); by=e->e.id)
        c=_step_nurbs_curve(ent,entities)
        c===nothing || push!(objects,c)
        s=_step_nurbs_surface(ent,entities)
        s===nothing || push!(objects,s)
    end
    isempty(objects) && throw(ArgumentError(
        "import_nurbs_step: no B_SPLINE_CURVE_WITH_KNOTS or B_SPLINE_SURFACE_WITH_KNOTS"))
    return objects
end

function _iges_nurbs_curve(rec)
    _as_int(rec[1],"import_nurbs_iges","entity type")==126 || return nothing
    length(rec)>=8 || throw(ArgumentError("import_nurbs_iges: IGES 126 record is truncated"))
    K=_as_int(rec[2],"import_nurbs_iges","K")
    M=_as_int(rec[3],"import_nurbs_iges","M")
    (K>=1 && M>=1 && K>=M) || throw(ArgumentError(
        "import_nurbs_iges: require K ≥ M ≥ 1 for IGES 126"))
    n=_checked_brep_add(K,1,"import_nurbs_iges","control count")
    nknots=_checked_brep_add(K,M,2,"import_nurbs_iges","knot count")
    (n<=_MAX_BREP_KNOT_VALUES && nknots<=_MAX_BREP_KNOT_VALUES) || throw(ArgumentError(
        "import_nurbs_iges: IGES 126 count exceeds $_MAX_BREP_KNOT_VALUES"))
    i=8
    required=_checked_brep_add(i-1,nknots,n,
                               _checked_brep_mul(3,n,"import_nurbs_iges","control coordinate count"),
                               "import_nurbs_iges","IGES 126 record length")
    length(rec)>=required || throw(ArgumentError(
        "import_nurbs_iges: IGES 126 record is truncated"))
    knots=Float64[rec[i+k-1] for k in 1:nknots]; i+=nknots
    weights=Float64[rec[i+k-1] for k in 1:n]; i+=n
    controls=NTuple{3,Float64}[]
    for _ in 1:n
        push!(controls,(rec[i],rec[i+1],rec[i+2])); i+=3
    end
    return NURBSCurve(M,knots,controls,weights)
end

function _iges_nurbs_surface(rec)
    _as_int(rec[1],"import_nurbs_iges","entity type")==128 || return nothing
    length(rec)>=10 || throw(ArgumentError("import_nurbs_iges: IGES 128 record is truncated"))
    K1=_as_int(rec[2],"import_nurbs_iges","K1")
    K2=_as_int(rec[3],"import_nurbs_iges","K2")
    M1=_as_int(rec[4],"import_nurbs_iges","M1")
    M2=_as_int(rec[5],"import_nurbs_iges","M2")
    (K1>=1 && M1>=1 && K1>=M1 && K2>=1 && M2>=1 && K2>=M2) ||
        throw(ArgumentError("import_nurbs_iges: require K1 ≥ M1 ≥ 1 and K2 ≥ M2 ≥ 1"))
    nu=_checked_brep_add(K1,1,"import_nurbs_iges","u control count")
    nv=_checked_brep_add(K2,1,"import_nurbs_iges","v control count")
    nku=_checked_brep_add(K1,M1,2,"import_nurbs_iges","u knot count")
    nkv=_checked_brep_add(K2,M2,2,"import_nurbs_iges","v knot count")
    maximum((nu,nv,nku,nkv))<=_MAX_BREP_KNOT_VALUES || throw(ArgumentError(
        "import_nurbs_iges: IGES 128 count exceeds $_MAX_BREP_KNOT_VALUES"))
    ncontrols=_checked_brep_mul(nu,nv,"import_nurbs_iges","surface control count")
    ncoords=_checked_brep_mul(3,ncontrols,"import_nurbs_iges","control coordinate count")
    i=11
    required=_checked_brep_add(i-1,nku,nkv,ncontrols,ncoords,
                               "import_nurbs_iges","IGES 128 record length")
    length(rec)>=required || throw(ArgumentError(
        "import_nurbs_iges: IGES 128 record is truncated"))
    knots_u=Float64[rec[i+k-1] for k in 1:nku]; i+=nku
    knots_v=Float64[rec[i+k-1] for k in 1:nkv]; i+=nkv
    W=Matrix{Float64}(undef,nu,nv)
    C=Matrix{NTuple{3,Float64}}(undef,nu,nv)
    for j in 1:nv, iu in 1:nu
        W[iu,j]=rec[i]; i+=1
    end
    for j in 1:nv, iu in 1:nu
        C[iu,j]=(rec[i],rec[i+1],rec[i+2]); i+=3
    end
    return NURBSSurface(M1,M2,knots_u,knots_v,C,W)
end

"""
    import_nurbs_iges(path) -> Vector

Import all supported IGES type 126 B-spline curves and type 128 tensor-product
B-spline surfaces as native NURBS objects. Record counts, finite numeric data,
and allocation bounds are checked before arrays are allocated.
"""
function import_nurbs_iges(path::AbstractString)
    isfile(path) || throw(ArgumentError("import_nurbs_iges: missing file $path"))
    records=_iges_records(read(path,String))
    isempty(records) && throw(ArgumentError("import_nurbs_iges: no parameter records"))
    objects=Any[]
    for rec in records
        isempty(rec) && continue
        c=_iges_nurbs_curve(rec)
        c===nothing || push!(objects,c)
        s=_iges_nurbs_surface(rec)
        s===nothing || push!(objects,s)
    end
    isempty(objects) && throw(ArgumentError(
        "import_nurbs_iges: no IGES 126/128 NURBS records"))
    return objects
end

function _iges126_fields(c::NURBSCurve)
    K=length(c.controls)-1
    polynomial=all(==(1.0), c.weights) ? 1.0 : 0.0
    rec=Float64[126,K,c.degree,0,0,polynomial,0]
    append!(rec,c.knots)
    append!(rec,c.weights)
    for p in c.controls
        append!(rec, (p[1],p[2],p[3]))
    end
    push!(rec,c.knots[c.degree+1],c.knots[end-c.degree],0.0,0.0,0.0)
    return rec
end

function _iges128_fields(s::NURBSSurface)
    nu,nv=size(s.controls)
    K1,K2=nu-1,nv-1
    polynomial=all(==(1.0), s.weights) ? 1.0 : 0.0
    rec=Float64[128,K1,K2,s.degree_u,s.degree_v,0,0,polynomial,0,0]
    append!(rec,s.knots_u)
    append!(rec,s.knots_v)
    for j in 1:nv, i in 1:nu
        push!(rec,s.weights[i,j])
    end
    for j in 1:nv, i in 1:nu
        p=s.controls[i,j]
        append!(rec,(p[1],p[2],p[3]))
    end
    push!(rec, s.knots_u[s.degree_u+1], s.knots_u[end-s.degree_u],
          s.knots_v[s.degree_v+1], s.knots_v[end-s.degree_v])
    return rec
end

function _iges_sequence(section::Char,sequence::Int)
    1<=sequence<=9_999_999 || throw(ArgumentError(
        "export_iges_nurbs: $section sequence $sequence exceeds seven digits"))
    return string(section,lpad(sequence,7,'0'))
end

function _iges_count_field(section::Char,count::Int)
    0<=count<=9_999_999 || throw(ArgumentError(
        "export_iges_nurbs: $section count $count exceeds seven digits"))
    return string(section,lpad(count,7))
end

function _iges_section_line(data::AbstractString,section::Char,sequence::Int)
    isascii(data) || throw(ArgumentError("export_iges_nurbs: IGES sections must be ASCII"))
    ncodeunits(data)<=72 || throw(ArgumentError(
        "export_iges_nurbs: internal $section-section line exceeds 72 columns"))
    return rpad(data,72)*_iges_sequence(section,sequence)
end

_iges_hollerith(value::AbstractString)=string(ncodeunits(value),'H',value)

function _iges_global_lines()
    # A stable compatibility epoch makes otherwise identical exports byte-for-byte
    # reproducible. It is metadata only; geometric parameter records carry no date.
    timestamp="20260824.000000"
    fields=["","",_iges_hollerith("Tessella"),_iges_hollerith("Tessella.iges"),
            _iges_hollerith("Tessella.jl"),_iges_hollerith("Tessella.jl"),
            "32","308","15","308","15","","1.","2",_iges_hollerith("MM"),
            "1","0.01",_iges_hollerith(timestamp),"1E-12","1E308","","",
            "11","0",_iges_hollerith(timestamp),""]
    payload=join(fields,',')*';'
    chunks=String[]
    start=firstindex(payload)
    while start<=lastindex(payload)
        stop=min(start+71,lastindex(payload))
        push!(chunks,payload[start:stop])
        start=stop+1
    end
    return [_iges_section_line(chunk,'G',i) for (i,chunk) in enumerate(chunks)]
end

function _iges_numeric_text(record::Vector{Float64})
    out=IOBuffer()
    for (i,value) in enumerate(record)
        isfinite(value) || throw(ArgumentError(
            "export_iges_nurbs: record contains a non-finite value"))
        i>1 && write(out,',')
        if isinteger(value) && abs(value)<1e12
            print(out,Int(value))
        else
            print(out,value)
        end
    end
    write(out,';')
    return String(take!(out))
end

function _iges_parameter_chunks(record::Vector{Float64})
    encoded=_iges_numeric_text(record)
    chunks=String[]
    start=firstindex(encoded)
    while start<=lastindex(encoded)
        stop=min(start+63,lastindex(encoded))
        push!(chunks,encoded[start:stop])
        start=stop+1
    end
    return chunks
end

function _iges_directory_lines(entity_type::Int,parameter_start::Int,
                               parameter_lines::Int,directory_sequence::Int,
                               status::String)
    length(status)==8 && all(isdigit,status) || throw(ArgumentError(
        "export_iges_nurbs: internal directory status must have eight digits"))
    first_fields=(entity_type,parameter_start,0,0,0,0,0,0)
    all(value->0<=value<=99_999_999,first_fields) || throw(ArgumentError(
        "export_iges_nurbs: directory field exceeds eight digits"))
    first=join(lpad.(string.(first_fields),8))*status*
          _iges_sequence('D',directory_sequence)
    second_fields=Any[entity_type,0,0,parameter_lines,0,nothing,nothing,nothing,0]
    second=join(value===nothing ? " "^8 : lpad(string(value),8)
                for value in second_fields)*_iges_sequence('D',directory_sequence+1)
    return first,second
end

function _iges_output_entities(records)
    entities=NamedTuple{(:record,:status),Tuple{Vector{Float64},String}}[]
    for record in records
        entity_type=_as_int(record[1],"export_iges_nurbs","entity type")
        entity_type in (126,128) || throw(ArgumentError(
            "export_iges_nurbs: internal unsupported entity type $entity_type"))
        if entity_type==128
            # An IGES 128 is a parametric surface definition. A 144 wrapper with
            # no trimming loops exposes its full rectangular parameter domain as
            # a topological surface to independent CAD readers.
            base_index=length(entities)+2
            base_directory_sequence=2base_index-1
            push!(entities,(record=Float64[144,base_directory_sequence,0,0,0],
                            status="00000000"))
            push!(entities,(record=record,status="00010000"))
        else
            push!(entities,(record=record,status="00000000"))
        end
        2length(entities)<=9_999_999 || throw(ArgumentError(
            "export_iges_nurbs: directory entry count exceeds seven digits"))
    end
    return entities
end

function _write_iges(path, records)
    target=abspath(path); parent=dirname(target)
    isdir(parent) || throw(ArgumentError(
        "export_iges_nurbs: parent directory does not exist: $parent"))
    entities=_iges_output_entities(records)
    chunks=[_iges_parameter_chunks(entity.record) for entity in entities]
    parameter_starts=Int[]; next_parameter=1
    for entity_chunks in chunks
        push!(parameter_starts,next_parameter)
        next_parameter=_checked_brep_add(next_parameter,length(entity_chunks),
                                          "export_iges_nurbs","parameter sequence")
        next_parameter-1<=9_999_999 || throw(ArgumentError(
            "export_iges_nurbs: parameter line count exceeds seven digits"))
    end
    global_lines=_iges_global_lines()
    FilePublish.writer_mktemp(parent) do temporary,io
        println(io,_iges_section_line("Tessella.jl NURBS IGES export",'S',1))
        for line in global_lines
            println(io,line)
        end
        for i in eachindex(entities)
            entity_type=_as_int(entities[i].record[1],"export_iges_nurbs","entity type")
            directory_sequence=2i-1
            first,second=_iges_directory_lines(entity_type,parameter_starts[i],
                                                length(chunks[i]),directory_sequence,
                                                entities[i].status)
            println(io,first); println(io,second)
        end
        parameter_sequence=1
        for i in eachindex(entities),chunk in chunks[i]
            directory_sequence=2i-1
            pointer=lpad(string(lpad(directory_sequence,7,'0')),8)
            println(io,rpad(chunk,64)*pointer*_iges_sequence('P',parameter_sequence))
            parameter_sequence+=1
        end
        counts=_iges_count_field('S',1)*_iges_count_field('G',length(global_lines))*
               _iges_count_field('D',2length(entities))*
               _iges_count_field('P',parameter_sequence-1)
        println(io,_iges_section_line(counts,'T',1))
        flush(io); close(io)
        mv(temporary,target;force=true)
    end
    return path
end

"""
    export_iges_nurbs(path, objects) -> path

Validate and atomically write a nonempty collection of native NURBS curves and
surfaces as IGES type 126/128 parameter records. Each surface receives an
untrimmed type-144 wrapper so CAD readers expose it as a topological face.
Unsupported objects are rejected before the destination is replaced.
"""
function export_iges_nurbs(path::AbstractString, objects)
    items=try collect(objects) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("export_iges_nurbs: objects must be an iterable collection"))
    end
    isempty(items) && throw(ArgumentError("export_iges_nurbs: no NURBS objects"))
    records=Vector{Vector{Float64}}()
    for obj in items
        if obj isa NURBSCurve
            checked=NURBSCurve(obj.degree,obj.knots,obj.controls,obj.weights)
            push!(records,_iges126_fields(checked))
        elseif obj isa NURBSSurface
            checked=NURBSSurface(obj.degree_u,obj.degree_v,obj.knots_u,obj.knots_v,
                                 obj.controls,obj.weights)
            push!(records,_iges128_fields(checked))
        else
            throw(ArgumentError("export_iges_nurbs: expected NURBSCurve or NURBSSurface"))
        end
    end
    return _write_iges(path, records)
end

include("BRepCurvedTrims.jl")
include("BRepNurbsTrims.jl")

end # module
