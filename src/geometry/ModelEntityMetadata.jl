const _MODEL_ENTITY_TYPES=("Point","Line","Plane","Volume")

# Whether an entity came from a boundary-layer extrusion. Its place follows from
# the mesh of the wall, so Gmsh has separate types for it.
function _model_boundary_layer_entity(m::GeoModel,dimension::Int,tag::Int)
    layer_point(point)=get(m.meshing.point_bl,point,(false,0))[1]
    dimension==0 && return layer_point(tag)
    dimension==1 && return _curve_type(m,tag)===:boundary_layer ||
        get(m.meshing.extrude_sources,(1,tag),(-1,0))[1]==0 && layer_point(m.curves[tag][2])
    dimension==2 || return false
    spec=get(m.meshing.extrude_specs,(2,tag),nothing)
    return spec isa NamedTuple && get(spec,:type,nothing) in (:boundary_layer,:bl_surface)
end

# Gmsh `getTypeString` names for the native curve/surface kinds.
function _model_entity_type_name(m::GeoModel,dimension::Int,tag::Int)
    _model_boundary_layer_entity(m,dimension,tag) &&
        return ("Boundary layer point","Boundary layer curve","Boundary layer surface")[dimension+1]
    if dimension==1
        geometry=get(m.curve_geometry,tag,nothing)
        geometry isa NamedTuple && hasproperty(geometry,:native_type) &&
            return geometry.native_type
        if geometry!==nothing && get(geometry,:occ,nothing)===:copied_curve
            curve=geometry.curve
            if curve isa _ModelOCCSectionCurve
                for face in _model_curve_faces(m,tag)
                    record=get(m.surface_geometry,face,nothing)
                    record!==nothing && get(record,:occ,nothing)===:cone &&
                        return _model_occ_section_type(curve,record)
                end
            end
            native=_model_occ_native_curve_type(curve)
            native===nothing || return native
        end
        # a `.geo` spline of the OpenCASCADE factory bound into the kernel is
        # an OCC B-spline or Bezier curve (`OCCEdge::geomType`), not a Nurb
        if _curve_type(m,tag) in (:spline,:bspline,:bezier,:nurbs)
            id=get(m.occ_kernel.bindings,(1,tag),nothing)
            if id!==nothing
                k=get(m.occ_kernel.shapes[id].geometry,:kind,nothing)
                k===:tensor_bspline && return "BSpline"
                k===:tensor_bezier && return "Bezier"
            end
        end
        return _curve_type_name(_declared_curve_type(m,tag))
    end
    if dimension==2
        geometry=get(m.surface_geometry,tag,nothing)
        geometry isa NamedTuple && haskey(geometry,:geometry) && geometry.declared===:plane &&
            return "Parametric surface"
        # an exact NURBS stand-in for an OCC surface kind without a native
        # record (a swept surface) reports the kind Gmsh names
        geometry isa NamedTuple && hasproperty(geometry,:native_type) &&
            return geometry.native_type
        _model_nurbs_surface(geometry) && return geometry.patch.family===:bezier ?
            "Bezier surface" : "BSpline surface"
        return _surface_type_name(_surface_type(m,tag))
    end
    return _MODEL_ENTITY_TYPES[dimension+1]
end

function _model_metadata_entity(
    m::GeoModel,dim,tag,caller::AbstractString)
    dimension=_dimension(dim,caller)
    entity_tag=_tag(tag,caller,dimension)
    entity_tag>=0 || throw(ArgumentError(
        "$caller: entity tag must be non-negative"))
    _model_entity_known(m,dimension,entity_tag) ||
        throw(ArgumentError(
            "$caller: unknown entity ($dimension,$entity_tag)"))
    return dimension,entity_tag
end

"""
    model_entity_type(model, dim, tag) -> String

Return the native geometry type of an existing positive-tag entity. Explicit
curves report their native family, including `"Line"`, `"Circle"`,
`"Ellipse"`, `"Hyperbola"` and converted `"BSpline"`; explicit surfaces report
`"Plane"` or the ruled-filling `"Surface"`; points and volumes report
`"Point"`/`"Volume"`. Native primitive and Boolean solids expose only their
`"Volume"` entity because their boundary topology is implicit.
"""
function model_entity_type(m::GeoModel,dim,tag)
    dimension,entity_tag=_model_metadata_entity(
        m,dim,tag,"model_entity_type")
    imported=get(m.meshing.imported_entities,(dimension,entity_tag),nothing)
    imported===nothing || return imported.kind
    # A discrete vertex inherits GVertex::geomType()==Point in Gmsh 4.15.2;
    # the higher-dimensional discrete classes supply their own type names.
    haskey(m.discrete,(dimension,entity_tag)) &&
        return ("Point","Discrete curve",
                "Discrete surface","Discrete volume")[dimension+1]
    return _model_entity_type_name(m,dimension,entity_tag)
end

function _model_plane_geometry(
    m::GeoModel,tag::Int,caller::AbstractString)
    _model_require_plane_surface(m,tag,caller,"plane properties")
    loops=m.surfaces[tag]
    isempty(loops) && throw(ErrorException(
        "$caller: Plane[$tag] has no boundary loops; rebuild the model"))
    all_points=_model_points_of(m,[(2,tag)],caller)
    outer_points=unique!(_loop_points(m,first(loops)))
    point_tags=copy(outer_points)
    seen=Set(point_tags)
    # Arc control points join the fit so the coplanarity certificate covers
    # every arc on the boundary.
    for loop in loops, signed_curve in m.loops[loop],
        point in get(m.curve_control_points,abs(signed_curve),Int[])
        point in seen && continue
        push!(point_tags,point)
        push!(seen,point)
    end
    for point in all_points
        point in seen && continue
        push!(point_tags,point)
        push!(seen,point)
    end
    coordinates=NTuple{3,Float64}[m.points[point] for point in point_tags]
    # An OCC circle edge collapses to a single endpoint; evaluated rim samples
    # stand in for the missing vertices so a cap bounded by one closed circle
    # still yields three non-collinear plane points.
    occ_samples,occ_sample_tags=_occ_surface_samples(m,tag,caller)
    native_samples,native_sample_tags=_native_curve_plane_samples(m,tag,caller)
    append!(point_tags,occ_sample_tags);append!(point_tags,native_sample_tags)
    append!(coordinates,occ_samples);append!(coordinates,native_samples)
    anchor,second,third,projection=
        _model_surface_projection(coordinates,point_tags,tag,caller)

    R=Rational{BigInt}
    first_offset=ntuple(index->R(second[index])-R(anchor[index]),3)
    second_offset=ntuple(index->R(third[index])-R(anchor[index]),3)
    normal=(
        first_offset[2]*second_offset[3]-
            first_offset[3]*second_offset[2],
        first_offset[3]*second_offset[1]-
            first_offset[1]*second_offset[3],
        first_offset[1]*second_offset[2]-
            first_offset[2]*second_offset[1],
    )
    squared=sum(component->component^2,normal)
    squared>0 || throw(ErrorException(
        "$caller: Plane[$tag] has a degenerate boundary; rebuild the model"))
    rhs_exact=sum(index->normal[index]*R(anchor[index]),1:3)
    properties=setprecision(BigFloat,256) do
        magnitude=sqrt(BigFloat(squared))
        coefficients=ntuple(
            index->Float64(BigFloat(normal[index])/magnitude),3)
        rhs=Float64(BigFloat(rhs_exact)/magnitude)
        (coefficients...,rhs)
    end
    all(isfinite,properties) || throw(ErrorException(
        "$caller: Plane[$tag] equation is not Float64-representable; " *
        "rebuild the model"))
    return (
        point_tags=point_tags,
        coordinates=coordinates,
        anchor=anchor,
        second=second,
        third=third,
        projection=projection,
        properties=properties,
    )
end

_model_plane_properties(m::GeoModel,tag::Int,caller::AbstractString)=
    _model_plane_geometry(m,tag,caller).properties

"""
    model_entity_properties(model, dim, tag) -> (Vector{Int}, Vector{Float64})

Return the numbers that describe an entity, as `gmsh.model.getEntityProperties` does.
Only Surfaces have some, all of them real:

- a `Plane` has `[a,b,c,d]` with a unit normal. The equation is `a*x+b*y+c*z=d` for a
  Plane of the built-in kernel, oriented by its exterior loop, and `a*x+b*y+c*z+d=0` for
  one of the OpenCASCADE kernel,
- a `Sphere` has its center and radius,
- a `Cylinder`, `Cone` or `Torus` has a point and the direction of its axis. The radius of
  the cylinder, the radius at the point and the half angle of the cone, or the two radii of
  the torus follow.
"""
function model_entity_properties(m::GeoModel,dim,tag)
    dimension,entity_tag=_model_metadata_entity(
        m,dim,tag,"model_entity_properties")
    dimension==2 || return Int[],Float64[]
    g=get(m.surface_geometry,entity_tag,nothing)
    kind=g isa NamedTuple ? get(g,:occ,nothing) : nothing
    reals=if kind===:sphere
        [g.center...,g.radius]
    elseif kind===:cylinder
        [g.center...,g.axis...,g.radius]
    elseif kind===:cone
        [g.center...,g.axis...,g.r1,atan((g.r2-g.r1)/g.height)]
    elseif kind===:torus
        [g.center...,g.axis...,g.r1,g.r2]
    elseif _surface_type(m,entity_tag)===:plane
        a,b,c,d=_model_plane_properties(m,entity_tag,"model_entity_properties")
        [a,b,c,haskey(m.occ_kernel.bindings,(2,entity_tag)) ? -d : d]
    else
        Float64[]
    end
    return Int[],Float64[reals...]
end

"""
    model_parent(model, dim, tag) -> Tuple{Int,Int}

Return an imported partition entity's parent. Ordinary geometry and ghost
entities return `(-1,-1)`.
"""
function model_parent(m::GeoModel,dim,tag)
    key=_model_metadata_entity(m,dim,tag,"model_parent")
    imported=get(m.meshing.imported_entities,key,nothing)
    return imported===nothing ? (-1,-1) : imported.parent
end

"""
    model_number_of_partitions(model) -> Int

Return the number of mesh partitions represented by the native geometry model.
Imported MSH partition metadata supplies this count; ordinary geometry models
have zero partitions.
"""
model_number_of_partitions(m::GeoModel)=m.meshing.imported_num_partitions

"""
    model_partitions(model, dim, tag) -> Vector{Int}

Return a detached list of partitions containing an existing entity.
Imported partition and ghost entities retain their file membership. Ordinary
geometry entities return an empty list.
"""
function model_partitions(m::GeoModel,dim,tag)
    key=_model_metadata_entity(m,dim,tag,"model_partitions")
    imported=get(m.meshing.imported_entities,key,nothing)
    return imported===nothing ? Int[] : copy(imported.partitions)
end

function _model_imported_ghost_remap!(m,mapping;drop_removed=false)
    for members in values(m.meshing.imported_ghost_elements)
        replacement=Tuple{UInt64,Int32}[]
        for (uid,partition) in members
            haskey(mapping,uid) || !drop_removed || continue
            push!(replacement,(get(mapping,uid,uid),partition))
        end
        empty!(members);append!(members,replacement)
    end
    return nothing
end
