"""Pending OCC shape operations, separate from the public geometry model."""
module occ
import ....Model
import ....GeoExec
import ...API
using ...API: OPTIONS, _native_diagnostic_emit_locked,_native_mesh_input_error_locked,LAST_MESH,LAST_MESH_CLASS,CURRENT

# The tags of a dimension that has no shape yet start at `Geometry.FirstEntityTag`.
# With `parts`, what a transformation has left without a tag gets one first: for
# an operation, which may use it, or only while a query runs. A new shape, a
# transformation, `remove` and `synchronize` do without.
_with_model(f;parts::Bool=true,options...)=API._with_model(;options...) do m
    parts && _based(m).occ_kernel.parts_left && Model._model_occ_bind_parts!(m,m.occ_kernel,"OCC")
    f(_based(m))
end
_read_model(f;parts::Bool=true)=API._read_model() do m
    parts && _based(m).occ_kernel.parts_left ? Model._model_occ_with_parts(()->f(m),m) : f(_based(m))
end
function _based(m)
    base=Int(OPTIONS["Geometry.FirstEntityTag"])-1
    base>0 && replace!(m.occ_kernel.maxima,0=>base)
    # A script leaves shapes to bind that none of its own operations needed.
    isempty(m.occ_kernel.unbound) || GeoExec._geo_occ_bind_unbound!(m,"API.model.occ")
    m.occ_kernel.fast_unbind=Int(OPTIONS["Geometry.OCCFastUnbind"])
    return m
end

# Recoverable OCC `Msg::Error` diagnostics the operation survives — e.g.
# `_multiBind`'s "Cannot bind multiple volumes to single tag" — ride the
# `msg_out` sink and emit through the native Msg channel like upstream:
# `General.AbortOnError` decides whether the call then raises.
function _occ_boolean_msgs(f)
    msgs=String[];warnings=String[]
    out=f((msg_out=msgs,warn_out=warnings))
    for text in warnings
        _native_diagnostic_emit_locked(:warning,text)
    end
    foreach(_native_mesh_input_error_locked,msgs)
    return out
end

add_point(x,y,z;tag=-1,meshSize=0.0)=_with_model(;parts=false) do m
    Model._model_occ_add_point!(m,x,y,z;tag,mesh_size=meshSize)
end

add_bezier(points;kwargs...)=_with_model() do m
    Model._model_occ_add_bezier!(m,points;kwargs...)
end

add_bspline(points;kwargs...)=_with_model() do m
    Model._model_occ_add_bspline!(m,points;tolerance=OPTIONS["Geometry.Tolerance"],kwargs...)
end

add_spline(points;kwargs...)=_with_model() do m
    Model._model_occ_add_spline!(m,points;tolerance=OPTIONS["Geometry.Tolerance"],kwargs...)
end

add_line(start,stop;kwargs...)=_with_model(;parts=false) do m
    Model._model_occ_add_line!(m,start,stop;kwargs...)
end

add_circle_arc(start,middle,stop;tag=-1,center=true)=_with_model(;parts=false) do m
    Model._model_occ_add_circle_arc!(m,start,middle,stop;tag,center)
end

add_circle(x,y,z,r;tag=-1,angle1=0.0,angle2=2*pi,
           zAxis=Float64[],xAxis=Float64[])=_with_model(;parts=false) do m
    Model._model_occ_add_circle!(m,x,y,z,r;tag,angle1,angle2,
                                 zaxis=zAxis,xaxis=xAxis)
end

add_ellipse_arc(start,center,major,stop;tag=-1)=API._session_call(()->_with_model(;parts=false) do m
    Model._model_occ_add_ellipse_arc!(m,start,center,major,stop;tag)
end)

add_ellipse(x,y,z,rx,ry;tag=-1,angle1=0.0,angle2=2*pi,
            zAxis=Float64[],xAxis=Float64[])=_with_model(;parts=false) do m
    Model._model_occ_add_ellipse!(m,x,y,z,rx,ry;tag,angle1,angle2,
                                  zaxis=zAxis,xaxis=xAxis)
end

add_disk(x,y,z,rx,ry;tag=-1,
         zAxis=Float64[],xAxis=Float64[])=_with_model(;parts=false) do m
    Model._model_occ_add_disk!(m,x,y,z,rx,ry;tag,zaxis=zAxis,xaxis=xAxis)
end

add_wire(curve_tags;tag=-1,checkClosed=false)=_with_model() do m
    Model._model_occ_add_wire!(m,curve_tags;tag,check_closed=checkClosed)
end

add_curve_loop(curve_tags;tag=-1)=_with_model() do m
    Model._model_occ_add_curve_loop!(m,curve_tags;tag)
end

add_curve_loops(curve_tags)=_with_model() do m
    Model._model_occ_curve_loops(m,curve_tags)
end

add_plane_surface(wire_tags;tag=-1)=_with_model() do m
    Model._model_occ_add_plane_surface!(m,wire_tags;tag)
end

"""
    add_surface_filling(wire; tag=-1, points=[], degree=2, points_on_curves=15,
                        iterations=2, tol3d=1e-4)

Fill a wire with the smoothest surface through it and through `points`: the one of
least bending energy in the derivatives of order `degree`, held at about
`points_on_curves` points of each curve and at more in up to `iterations` passes
where the wire is further than `tol3d` from it. A plane wire gives a plane.
"""
add_surface_filling(wire_tag;tag=-1,points=Int[],degree=2,points_on_curves=15,iterations=2,
        tol3d=1e-4)=_with_model() do m
    Model._model_occ_surface_filling(m,tag,wire_tag;points,degree,points_on_curves,iterations,tol3d)
end

"""
    add_bspline_filling(wire; tag=-1, type="")

Fill a wire of three or four curves with a B-spline patch. `type` is "Stretch",
the flattest patch, "Coons", or "Curved", the roundest and the default.
"""
add_bspline_filling(wire_tag;tag=-1,type="")=_with_model() do m
    Model._model_occ_patch_filling(m,tag,wire_tag,:bspline,type)
end

"""Fill a wire of three or four Bezier curves with a Bezier patch; see `add_bspline_filling`."""
add_bezier_filling(wire_tag;tag=-1,type="")=_with_model() do m
    Model._model_occ_patch_filling(m,tag,wire_tag,:bezier,type)
end

"""
    add_pipe(dim_tags, wire_tag; tag=-1, trihedron="")

Sweep Curves or Surfaces along the curves of a wire: a `(dim, tag)` pair, a list of
such pairs, which share the walls over their common boundaries, or the tag of a wire.
`trihedron` says how the section turns along a curve of the wire: "DiscreteTrihedron" or
"CorrectedFrenet" without a twist, "Frenet" with the curve's torsion. Without it the
option `Geometry.PipeDefaultTrihedron` decides.
"""
add_pipe(dim_tags,wire_tag;tag=-1,trihedron="")=_with_model() do m
    name=isempty(trihedron) ? get(API.SESSION_OPTIONS[].strings,
        ("Geometry",0,"PipeDefaultTrihedron"),"") : trihedron
    kind=Model._pipe_trihedron(name,text->_native_diagnostic_emit_locked(:warning,text))
    Model._model_occ_pipe!(m,dim_tags,wire_tag;tag,trihedron=kind)
end

add_trimmed_surface(wire_tag,surface_tag=-1;tag=-1,wire_3d=true)=_with_model() do m
    Model._model_occ_trimmed_surface(m,tag,wire_tag,surface_tag;wire_3d)
end

add_thick_solid(volume_tag,exclude_surface_tags,offset;tag=-1)=
    _with_model() do m
        Model._model_occ_thick_solid(m,tag,volume_tag,exclude_surface_tags,
                                     Float64(offset))
    end

# Tessella extension — gmsh 4.15.2 publishes no `occ.addThickSections`
# (its OCC set ends at `addThruSections`/`addThickSolid`). This follows
# the OCCT `BRepOffset` thick-sections recipe: each listed offset bounds
# one solid slab along the face normal, sharing the intermediate
# section faces. See `Model._model_occ_thick_sections`.
add_thick_sections(surface_tag,offsets;tag=-1)=_with_model() do m
    Model._model_occ_thick_sections(m,tag,surface_tag,offsets)
end

import_shapes(file_name;highestDimOnly=true,format="")=_with_model() do m
    GeoExec._import_shapes(m,String(file_name),API._import_scale(OPTIONS)...;
        highest_dim_only=highestDimOnly,format,caller="OCC.importShapes")
end

function heal_shapes(dim_tags=Tuple{Int,Int}[];tolerance=-1.0,fixDegenerated=true,
                     fixSmallEdges=true,fixSmallFaces=true,sewFaces=true,
                     makeSolids=true)
    repairs=(;fixDegenerated,fixSmallEdges,fixSmallFaces,sewFaces,makeSolids)
    flags=NamedTuple(name=>Model._flag(value,"OCC.heal_shapes",name) for (name,value) in pairs(repairs))
    return _with_model(m->Model._model_occ_heal_shapes(m,dim_tags;tolerance,flags...))
end

# A retained source volume must still own its original faces and edges. Run
# the operation on a copied shape graph, translating subshape tags by identity.
# Publish the copy only after success so an invalid edge cannot leak a solid.
function _edit_volumes(f,m,volume_tags,remove_volume,caller)
    remove_volume=Model._flag(remove_volume,caller,"removeVolume")
    tag(t)=abs(Model._model_occ_requested_tag(t,caller))
    volumes=Int[tag(t) for t in volume_tags]
    remove_volume && return f(m,volumes,(d,t)->tag(t))
    stage=Model.GeoModel()
    stage.occ_kernel=deepcopy(m.occ_kernel)
    tags=Dict{Tuple{Int,Int},Int}()
    copies=Model._model_occ_copy!(stage,[(3,t) for t in volumes],caller;tag_map=tags)
    function mapped(d,t)
        get(tags,(d,tag(t))) do
            throw(ArgumentError("$caller: entity ($d,$t) is outside the selected volumes"))
        end
    end
    out=f(stage,last.(copies),mapped)
    m.occ_kernel=stage.occ_kernel
    return out
end

function _defeature_volumes(volume_tags,tags;removeVolume=true)
    return _with_model() do m
        _edit_volumes(m,volume_tags,removeVolume,"OCC.defeature") do stage,vols,mapped
            faces=Int[mapped(2,t) for t in tags]
            [(3,Model._model_occ_defeature(stage,vt,faces)) for vt in vols]
        end
    end
end

function defeature(dim_tags,tags;removeVolume=true)
    _defeature_volumes([t for (d,t) in dim_tags if Int(d)==3],tags;removeVolume)
    return nothing
end

chamfer(volume_tags,curve_tags,distance1,distance2)=_with_model() do m
    Model._model_occ_chamfer(m,Int[abs(Int(t)) for t in volume_tags],
        Int[abs(Int(t)) for t in curve_tags],
        Float64(distance1),Float64(distance2))
end

# Gmsh's form: `chamfer(volumeTags, curveTags, surfaceTags, distances)`,
# the first distance of each curve measured on its surface.
chamfer(volume_tags,curve_tags,surface_tags::Union{AbstractVector,Tuple},
        distances::Union{AbstractVector,Tuple};removeVolume=true)=_with_model() do m
    _edit_volumes(m,volume_tags,removeVolume,"OCC.chamfer") do stage,vols,mapped
        Model._model_occ_chamfer(stage,vols,Int[mapped(1,t) for t in curve_tags],
            Int[mapped(2,t) for t in surface_tags],Float64[Float64(d) for d in distances])
    end
end

"""Round volume edges. With `removeVolume=false`, keep the original solid and return the new tags."""
fillet(volume_tags,curve_tags,radii;removeVolume=true)=_with_model() do m
    _edit_volumes(m,volume_tags,removeVolume,"OCC.fillet") do stage,vols,mapped
        Model._model_occ_fillet(stage,vols,Int[mapped(1,t) for t in curve_tags],
            radii isa Tuple ? collect(radii) : radii)
    end
end

add_surface_loop(surface_tags;tag=-1,sewing=false)=_with_model() do m
    Model._model_occ_add_surface_loop!(m,surface_tags;tag,sewing)
end

add_volume(shell_tags;tag=-1)=_with_model() do m
    Model._model_occ_add_volume!(m,shell_tags;tag)
end

add_box(x,y,z,dx,dy,dz;tag=-1)=_with_model(;parts=false) do m
    Model._model_occ_add_box!(m,x,y,z,dx,dy,dz;tag)
end

add_cylinder(x,y,z,dx,dy,dz,r;tag=-1,angle=2*pi)=_with_model(;parts=false) do m
    Model._model_occ_add_cylinder!(m,x,y,z,dx,dy,dz,r;tag,angle)
end

add_cone(x,y,z,dx,dy,dz,r1,r2;tag=-1,angle=2*pi)=_with_model(;parts=false) do m
    Model._model_occ_add_cone!(m,x,y,z,dx,dy,dz,r1,r2;tag,angle)
end

add_sphere(xc,yc,zc,radius;tag=-1,angle1=-pi/2,angle2=pi/2,
           angle3=2*pi)=_with_model(;parts=false) do m
    Model._model_occ_add_sphere!(m,xc,yc,zc,radius;tag,angle1,angle2,angle3)
end

add_torus(x,y,z,r1,r2;tag=-1,angle=2*pi,zAxis=Float64[])=_with_model(;parts=false) do m
    Model._model_occ_add_torus!(m,x,y,z,r1,r2;tag,angle,zAxis)
end

add_wedge(x,y,z,dx,dy,dz;tag=-1,ltx=0.,zAxis=Float64[])=_with_model(;parts=false) do m
    Model._model_occ_add_wedge!(m,x,y,z,dx,dy,dz;tag,ltx,zAxis)
end

add_rectangle(x,y,z,dx,dy;tag=-1,roundedRadius=0.)=_with_model(;parts=false) do m
    Model._model_occ_add_rectangle!(m,x,y,z,dx,dy;tag,
                                    rounded_radius=roundedRadius)
end

add_bezier_surface(points,num_points_u;kwargs...)=_with_model() do m
    Model._model_occ_add_bezier_surface!(m,points,num_points_u;kwargs...)
end

add_bspline_surface(points,num_points_u;kwargs...)=_with_model() do m
    Model._model_occ_add_bspline_surface!(m,points,num_points_u;kwargs...)
end

get_entities(dim=-1)=_read_model(;parts=false) do m;Model._model_occ_entities(m,dim) end
get_max_tag(dim)=_read_model(;parts=false) do m;Model._model_occ_max_tag(m,dim) end
set_max_tag(dim,tag)=_with_model(;parts=false) do m;Model._model_occ_set_max_tag!(m,dim,tag) end
remove(dim_tags,recursive=false)=_with_model(m->Model._model_occ_remove!(m,dim_tags,recursive);parts=false)

translate(dim_tags,dx,dy,dz)=_with_model(;parts=false) do m;Model._model_occ_translate!(m,dim_tags,dx,dy,dz) end
rotate(dim_tags,x,y,z,ax,ay,az,angle)=_with_model(;parts=false) do m;Model._model_occ_rotate!(m,dim_tags,x,y,z,ax,ay,az,angle) end
dilate(dim_tags,x,y,z,a,b,c)=_with_model(;parts=false) do m;Model._model_occ_dilate!(m,dim_tags,x,y,z,a,b,c) end
mirror(dim_tags,a,b,c,d)=_with_model(;parts=false) do m;Model._model_occ_mirror!(m,dim_tags,a,b,c,d) end
symmetrize(dim_tags,a,b,c,d)=mirror(dim_tags,a,b,c,d)
affine_transform(dim_tags,mat)=API._session_call(()->_with_model(m->
    Model._model_occ_affine_transform!(m,dim_tags,mat)))
copy(dim_tags)=_with_model(m->Model._model_occ_copy_entities!(m,dim_tags))

get_bounding_box(dim,tag)=_read_model(m->Model._model_occ_get_bounding_box(m,dim,tag))
get_entities_in_bounding_box(xmin,ymin,zmin,xmax,ymax,zmax;dim=-1)=
    _read_model(m->Model._model_occ_entities_in_bounding_box(
        m,xmin,ymin,zmin,xmax,ymax,zmax,dim))
_loops(tags,members)=Int32.(tags),Vector{Int32}[Int32.(list) for list in members]
get_curve_loops(surface_tag)=_loops(_read_model(m->Model._model_occ_get_curve_loops(m,surface_tag))...)
get_surface_loops(volume_tag)=_loops(_read_model(m->Model._model_occ_get_surface_loops(m,volume_tag))...)
# An entity a `.geo` OpenCASCADE statement left in the model only (a `Box`,
# `Sphere`, ... the script never handed to a kernel operation) is bound the
# way the script's own `Mass` query binds it: upstream every one of them is
# an OpenCASCADE shape.
function _occ_bind_for_query!(m,dim,tag)
    d=Int(dim); t=abs(Int(tag))
    haskey(m.occ_kernel.bindings,(d,t)) && return nothing
    known=d==0 ? haskey(m.points,t) : d==1 ? haskey(m.curves,t) :
        d==2 ? haskey(m.surfaces,t) : d==3 ? haskey(m.volumes,t) : false
    known || return nothing
    kernel=GeoExec._geo_occ_prepare_kernel!(m)
    GeoExec._geo_occ_bind_entities!(m,[(d,t)],kernel,"OCC query")
    return nothing
end

get_mass(dim,tag)=_read_model() do m
    _occ_bind_for_query!(m,dim,tag)
    Model._model_occ_get_mass(m,dim,tag)
end
get_center_of_mass(dim,tag)=_read_model() do m
    _occ_bind_for_query!(m,dim,tag)
    Model._model_occ_get_center_of_mass(m,dim,tag)
end
get_matrix_of_inertia(dim,tag)=_read_model() do m
    _occ_bind_for_query!(m,dim,tag)
    Model._model_occ_get_matrix_of_inertia(m,dim,tag)
end
get_closest_entities(x,y,z,dim_tags,n=1)=
    _read_model(m->Model._model_occ_get_closest_entities(m,x,y,z,dim_tags,n))
get_distance(dim1,tag1,dim2,tag2)=
    _read_model(m->Model._model_occ_get_distance(m,dim1,tag1,dim2,tag2))
extrude(dim_tags,dx,dy,dz;numElements=Int[],heights=Float64[],
        recombine=false)=_with_model(
    m->Model._model_occ_extrude(m,dim_tags,dx,dy,dz;
        num_elements=numElements,heights=heights,recombine=recombine))
revolve(dim_tags,x,y,z,ax,ay,az,angle;numElements=Int[],
        heights=Float64[],recombine=false)=_with_model(
    m->Model._model_occ_revolve(m,dim_tags,x,y,z,ax,ay,az,angle;
        num_elements=numElements,heights=heights,recombine=recombine))
# `Geometry.OCCBooleanSimplify` and `Geometry.OCCBooleanPreserveNumbering`
_occ_boolean_rules()=(simplify=Int(OPTIONS["Geometry.OCCBooleanSimplify"]),
    preserve=!iszero(OPTIONS["Geometry.OCCBooleanPreserveNumbering"]))
function _occ_boolean(kind::Symbol,caller,objects,tools,tag,removeObject,removeTool)
    remove_object=Model._flag(removeObject,caller,"removeObject")
    remove_tool=Model._flag(removeTool,caller,"removeTool")
    return _with_model(m->_occ_boolean_msgs(
        msgs->Model._model_occ_boolean(m,kind,objects,tools,tag,remove_object,remove_tool,
            caller;msgs...,_occ_boolean_rules()...)))
end
fuse(objectDimTags,toolDimTags;tag=-1,removeObject=true,removeTool=true)=
    _occ_boolean(:union,"OCC.fuse",objectDimTags,toolDimTags,tag,removeObject,removeTool)
cut(objectDimTags,toolDimTags;tag=-1,removeObject=true,removeTool=true)=
    _occ_boolean(:difference,"OCC.cut",objectDimTags,toolDimTags,tag,removeObject,removeTool)
intersect(objectDimTags,toolDimTags;tag=-1,removeObject=true,removeTool=true)=
    _occ_boolean(:intersection,"OCC.intersect",objectDimTags,toolDimTags,tag,removeObject,removeTool)
fragment(objectDimTags,toolDimTags;tag=-1,removeObject=true,removeTool=true)=
    _occ_boolean(:fragments,"OCC.fragment",objectDimTags,toolDimTags,tag,removeObject,removeTool)
remove_all_duplicates()=_with_model(
    m->Model._model_occ_remove_all_duplicates(m,"OCC.removeAllDuplicates"))
fillet_2d(edge_tag1,edge_tag2,radius;tag=-1,pointTag=-1,reverse=false)=
    _with_model(m->Model._model_occ_fillet_2d!(
        m,edge_tag1,edge_tag2,radius;tag,point_tag=pointTag,reverse))
chamfer_2d(edge_tag1,edge_tag2,distance1,distance2;tag=-1)=
    _with_model(m->Model._model_occ_chamfer_2d!(
        m,edge_tag1,edge_tag2,distance1,distance2;tag))
offset_curve(curveLoopTag,offset)=_with_model(
    m->Model._model_occ_offset_wire!(m,curveLoopTag,offset;
        caller="OCC.offsetCurve"))
function convert_to_nurbs(dimTags)
    _with_model() do m
        meshed=LAST_MESH[]!==nothing || any(pair->!isempty(last(pair).node_tags) ||
            !isempty(last(pair).element_tags),Model._discrete_mesh_records_model(m))
        has_status=m.meshing.mesh_authority!==nothing && !isempty(m.meshing.mesh_authority.done)
        affected=Model._model_occ_convert_to_nurbs!(m,dimTags,"OCC.convertToNURBS";
            mesh_clear=meshed || has_status,mesh_topology=meshed && LAST_MESH_CLASS[]===nothing)
        meshed && !isempty(affected.entities) &&
            getfield(parentmodule(parentmodule(@__MODULE__)),:_clear_mesh_native_lookup_live)(
                affected.entities;upward_override=affected.upward)
        Model._model_occ_nurbs_mesh_status!(CURRENT[],affected.entities)
        return nothing
    end
end
add_thru_sections(wireTags;tag=-1,makeSolid=true,makeRuled=false,
    maxDegree=-1,continuity="",parametrization="",smoothing=false)=
    _with_model(m->Model._model_occ_thru_sections!(m,tag,wireTags;
        make_solid=makeSolid,make_ruled=makeRuled,
        max_degree=maxDegree>0 ? maxDegree : Int(OPTIONS["Geometry.OCCThruSectionsDegree"]),
        continuity=continuity,parametrization=parametrization,
        smoothing=smoothing))

module mesh
    import .....Model
    using ....API: _with_model
    set_size(dim_tags,size)=_with_model(
        m->Model._model_occ_set_size!(m,dim_tags,size))
end

function synchronize()
    _with_model(;parts=false,synchronize_geometry=true) do m
        # Entities the kernel unbound since the last synchronize (removed, or
        # rebound to a new shape by a transform or a Boolean) leave the model
        # here, and with them their mesh: `OCC_Internals::synchronize` deletes
        # the GEntities no longer bound (Gmsh 4.15.2: translating one of two
        # meshed boxes leaves only the other box's mesh).
        stale=[entity for entity in m.occ_kernel.removed
            if entity[1]>=0 && Model._model_entity_known(m,entity...)]
        Model._model_occ_synchronize!(m)
        isempty(stale) || getfield(parentmodule(parentmodule(@__MODULE__)),
            :_drop_removed_entities_locked!)(stale)
    end
    return nothing
end
end
