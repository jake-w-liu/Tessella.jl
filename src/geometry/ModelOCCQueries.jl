# `gmsh.model.occ` kernel-side queries — `OCC_Internals::getBoundingBox`,
# `getEntitiesInBoundingBox`, `getCurveLoops`, `getSurfaceLoops` and the
# `occ.mesh.setSize` point attribute. Upstream queries the bound TopoDS
# registry directly (no synchronization), so these operate on
# `kernel.shapes`/`kernel.bindings` — the same graph `synchronize` imports.
# Boxes are exact where the synced `_model_*_bounding_box` paths are exact:
# line endpoints, circle/ellipse/torus extrema, the sphere's ball box,
# NURBS control hulls padded by 1e-7 like `Bnd_Box`, and boundary unions
# elsewhere — which stays exact for plane faces and ruled rim faces whose
# axis-aligned extrema lie on their boundary curves.

# 6-tuple box for one point or an arbitrary point iterator.
@inline _model_occ_box_point(p::NTuple{3,Float64})=
    (p[1],p[2],p[3],p[1],p[2],p[3])

function _model_occ_box_points(points)
    bounds=_MODEL_EMPTY_BOUNDS
    for p in points
        bounds=_model_bounds_include(bounds,(p[1],p[2],p[3]))
    end
    return bounds
end

# Box of a copied-curve edge. A Boolean section curve is one traced contour
# shared by all the edges cut from it, so its whole-curve hull also covers
# the parts lying outside the operand that trimmed it — an edge's box must
# follow its own `[t0,t1]`: the composed curve sampled at every smoothness
# break and span midpoint of the range.
function _model_occ_copied_curve_bbox(rec)
    curve=rec.curve
    lo,hi=minmax(Float64(rec.t0),Float64(rec.t1))
    if curve isa _ModelOCCNURBSCurve
        a,b=_model_occ_curve_bounds(curve)
        a<=lo<hi<=b && (lo-a>1e-9 || b-hi>1e-9) && (curve=_ModelOCCNURBSCurve(
            curve.family,_occ_iges_nurbs_segment(curve.curve,lo,hi)))
    end
    curve isa _ModelOCCSectionCurve || return _model_occ_curve_bbox(curve)
    ts=vcat(Float64[lo],_model_occ_curve_panels(curve,lo,hi),Float64[hi])
    bounds=_MODEL_EMPTY_BOUNDS
    for i in eachindex(ts)
        bounds=_model_bounds_include(bounds,
            _model_occ_curve_d2(curve,ts[i])[1])
        i<length(ts) && (bounds=_model_bounds_include(bounds,
            _model_occ_curve_d2(curve,(ts[i]+ts[i+1])/2)[1]))
    end
    return bounds
end

# NURBS control-polytope box — the `Bnd_Box`-style padded hull the synced
# `_model_entity_bounding_box` reports for tensor surfaces.
_model_occ_controls_box(controls)=_model_occ_pad_box(_model_occ_box_points(controls))

@inline _model_occ_pad_box(bounds)=
    (bounds[1]-1e-7,bounds[2]-1e-7,bounds[3]-1e-7,
     bounds[4]+1e-7,bounds[5]+1e-7,bounds[6]+1e-7)

# Whether OpenCASCADE holds the face's surface as one swept from a curve
# (`Geom_SurfaceOfLinearExtrusion`, which Gmsh types Unknown, or
# `Geom_SurfaceOfRevolution`), whatever exact form the record has.
function _model_occ_swept_surface(g)
    native=get(g,:native_type,nothing)
    return native=="Unknown" || native=="Surface of Revolution"
end

# `BndLib_AddSurface::Add` has no rule for a swept surface: its box is that of
# 33 by 33 points over the face's parameter bounds, enlarged by the tolerance.
# It can be smaller than the face; `_model_occ_surface_enclosure` cannot.
function _model_occ_swept_bbox(g)
    lo,hi=_occ_surface_bounds(g)
    u0,v0=Float64(lo[1]),Float64(lo[2]);du,dv=Float64(hi[1])-u0,Float64(hi[2])-v0
    return _model_occ_pad_box(_model_occ_box_points(
        _occ_surface_point(g,u0+du*i/32,v0+dv*j/32) for i in 0:32 for j in 0:32))
end

# A box that contains the whole face, for culling: the control hull of a
# tensor patch, or else `bbox()`, exact for the analytic surfaces.
_model_occ_surface_enclosure(bbox,g)=_model_nurbs_surface(g) ?
    _model_occ_controls_box(g.patch.surface.controls) : bbox()

# A partial sphere patch (records carrying `lat1`/`lat2`/`angle`) can
# reach an axis-aligned extremum in the patch interior — the point whose
# radial direction is exactly ±ê — which no boundary edge contains. The
# box is the boundary-edge union plus those interior candidates.
function _occ_sphere_face_bbox(kernel,shape,rec)
    bounds=_MODEL_EMPTY_BOUNDS
    for wire in shape.children
        for edge in kernel.shapes[wire].children
            bounds=_model_bounds_union(bounds,
                _model_occ_shape_bbox(kernel,edge))
        end
    end
    a=get(rec,:angle,_OCC_TWO_PI)
    v1=get(rec,:lat1,-π/2); v2=get(rec,:lat2,π/2)
    for axis in 1:3, s in (-1.0,1.0)
        vc=_myasin(clamp(s*rec.axis[axis],-1.0,1.0))
        (v1-1e-12<=vc<=v2+1e-12) || continue
        uc=mod(_gm_atan2(s*rec.Y[axis],s*rec.X[axis]),_OCC_TWO_PI)
        uc>a+1e-12 && uc<_OCC_TWO_PI-1e-12 && continue
        d=ntuple(k->k==axis ? s : 0.0,3)
        bounds=_model_bounds_union(bounds,_model_occ_box_point(
            ntuple(k->rec.center[k]+rec.radius*d[k],3)))
    end
    return bounds
end

# The wires of a face as (pcurve, start, end) uses, of a kernel shape or a model Surface.
function _occ_shape_face_wires(kernel,shape,rec)
    use(eid,rev)=begin
        ent=rec.pcurves[kernel.shape_tags[eid][2]]
        eg=kernel.shapes[eid].geometry.geometry
        ((rev && ent.rev!==nothing) ? ent.rev : ent.fwd,(rev ? (eg.t1,eg.t0) : (eg.t0,eg.t1))...)
    end
    return [[use(eid,rev) for (eid,rev) in kernel.shapes[wire].geometry.uses]
            for wire in shape.children]
end

function _model_face_wires(m::GeoModel,tag::Int,rec)
    use(signed)=begin
        ent=rec.pcurves[abs(signed)];eg=m.curve_geometry[abs(signed)]
        ((signed<0 && ent.rev!==nothing) || ent.fwd===nothing ? ent.rev : ent.fwd,
         (signed<0 ? (eg.t1,eg.t0) : (eg.t0,eg.t1))...)
    end
    return [[use(signed) for signed in m.loops[abs(loop)]] for loop in m.surfaces[tag]]
end

# A wire of a chart of period 2π in u as one closed polygon: each pcurve
# goes on from the end of the last one, at the period that is nearest to it.
function _occ_wire_polygon(wire)
    polygon=NTuple{2,Float64}[]
    for (pc,first_t,last_t) in wire
        ts=_brep_pc_grid(pc,minmax(first_t,last_t)...)
        first_t>last_t && reverse!(ts)
        points=NTuple{2,Float64}[Tuple(_brep_pc_eval(pc,t)) for t in ts]
        if isempty(polygon)
            append!(polygon,points)
        else
            shift=_OCC_TWO_PI*round((polygon[end][1]-points[1][1])/_OCC_TWO_PI)
            append!(polygon,((p[1]+shift,p[2]) for p in @view(points[2:end])))
        end
    end
    return polygon
end

# Whether a chart point, at any period, is inside a polygon. Neighbouring sides
# share their corner, so a corner level with the point counts once.
function _occ_polygon_contains(polygon,u,v)
    lo,hi=extrema(first,polygon)
    return any(ceil(Int,(lo-u)/_OCC_TWO_PI):floor(Int,(hi-u)/_OCC_TWO_PI)) do period
        x=u+period*_OCC_TWO_PI;inside=false;a=polygon[end]
        for b in polygon
            (a[2]>v)!=(b[2]>v) && a[1]+(v-a[2])*(b[1]-a[1])/(b[2]-a[2])>x && (inside=!inside)
            a=b
        end
        inside
    end
end

# Containment of a chart point in a face: inside the outer wire, outside every hole.
_occ_face_uv_inside(polygons,u,v)=all(enumerate(polygons)) do (index,polygon)
    _occ_polygon_contains(polygon,u,v)==(index==1)
end

# The box of a trimmed sphere face: that of its edges and of the six
# axis-extreme points of the sphere that lie inside its wires. (An extreme
# point on a pole or on the seam is on an edge.)
function _occ_sphere_trimmed_box(rec,edge_boxes,wires)
    bounds=reduce(_model_bounds_union,edge_boxes;init=_MODEL_EMPTY_BOUNDS)
    polygons=map(_occ_wire_polygon,wires)
    for axis in 1:3, s in (-1.0,1.0)
        p=ntuple(k->k==axis ? rec.center[k]+s*rec.radius : rec.center[k],3)
        uv=_brep_surface_uv(rec,p)
        _brep_uv_singular(rec,uv,1e-9) && continue
        _occ_face_uv_inside(polygons,uv[1],uv[2]) &&
            (bounds=_model_bounds_union(bounds,_model_occ_box_point(p)))
    end
    return bounds
end

function _model_occ_shape_bbox(kernel,id)
    shape=kernel.shapes[id]
    d=shape.dimension; g=shape.geometry
    d==0 && return _model_occ_box_point(g.point)
    if d==1
        rec=g.geometry
        if rec.occ===:line
            return _model_occ_box_points(
                (_occ_line_point(rec,rec.t0),_occ_line_point(rec,rec.t1)))
        elseif rec.occ===:circle
            return _occ_circle_bounding_box(rec)
        elseif rec.occ===:ellipse
            return _occ_ellipse_bounding_box(rec)
        elseif rec.occ===:degenerate
            tag=kernel.shape_tags[id][2]
            return _model_occ_box_point(_occ_degenerate_point(rec,tag,rec.t0))
        elseif rec.occ===:surface_iso
            face=rec.face
            haskey(face,:patch) || throw(ErrorException(
                "OCC.get_bounding_box: iso curve on a non-NURBS face " *
                "is not supported"))
            surface=face.patch.surface
            controls=rec.axis==1 ?
                @view(surface.controls[:,rec.fixed==first(surface.knots_v) ?
                    1 : size(surface.controls,2)]) :
                @view(surface.controls[rec.fixed==first(surface.knots_u) ?
                    1 : size(surface.controls,1),:])
            return _model_occ_controls_box(controls)
        end
        # :copied_curve — the trimmed sub-range stays inside the full
        # control hull.
        return _model_occ_copied_curve_bbox(rec)
    elseif d==2
        rec=g.geometry
        _model_occ_swept_surface(rec) && return _model_occ_swept_bbox(
            _occ_trimmed_record(kernel,shape,rec))
        hasproperty(rec,:natural_bounds) && return _occ_natural_surface_bbox(rec)
        rec.occ===:sphere && (haskey(rec,:lat1) || haskey(rec,:lat2) ||
            haskey(rec,:angle)) && return _occ_sphere_face_bbox(kernel,shape,rec)
        rec.occ===:sphere && haskey(rec,:pcurves) &&
            !_occ_quadric_window_wire(kernel,shape,rec,
                                      _occ_quadric_window(rec)...) &&
            return _occ_sphere_trimmed_box(rec,
                (_model_occ_shape_bbox(kernel,edge) for wire in shape.children
                 for edge in kernel.shapes[wire].children),
                _occ_shape_face_wires(kernel,shape,rec))
        rec.occ===:sphere && return (
            rec.center[1]-rec.radius,rec.center[2]-rec.radius,
            rec.center[3]-rec.radius,
            rec.center[1]+rec.radius,rec.center[2]+rec.radius,
            rec.center[3]+rec.radius)
        rec.occ===:torus &&
            return _occ_torus_bounding_box(_occ_trimmed_record(kernel,shape,rec))
        haskey(rec,:patch) && !get(rec,:ruled_bounds,false) &&
            return _model_occ_controls_box(rec.patch.surface.controls)
        # Plane faces and ruled rim faces (cylinder, cone) reach every
        # axis-aligned extremum on a boundary edge — the recursive child
        # union below covers them exactly.
    end
    # Generic recursion: wires → edges, shells → faces, solids → shells,
    # faces → wires. The union is exact whenever the boundary covers the
    # shape's extrema (all current producers).
    bounds=_MODEL_EMPTY_BOUNDS
    for child in shape.children
        bounds=_model_bounds_union(bounds,_model_occ_shape_bbox(kernel,child))
    end
    bounds[1]==Inf && throw(ErrorException(
        "OCC.get_bounding_box: OCC shape has no geometry"))
    d==2 && get(g.geometry,:ruled_bounds,false) &&
        return _model_occ_pad_box(bounds)
    return bounds
end

function _model_occ_get_bounding_box(m::GeoModel,dim,tag)
    caller="OCC.get_bounding_box"
    d=_model_occ_dimension(dim,caller)
    t=_model_occ_requested_tag(tag,caller)
    id=get(m.occ_kernel.bindings,(d,t),nothing)
    id===nothing && throw(ArgumentError(
        "$caller: Unknown OpenCASCADE entity of dimension $d with tag $t"))
    return _model_occ_shape_bbox(m.occ_kernel,id)
end

# `getEntitiesInBoundingBox` — upstream iterates the bound public maps for
# dims 0..3 (`dim=-1` selects all) and keeps entities whose box is
# CONTAINED in the query box. Result order is dim-ascending like the
# upstream loop and, inside each dim, the `_tagVertex`/`_tagEdge`/...
# `TopTools_DataMap` iteration order `get_entities` reproduces (tags past
# the bucket count interleave, e.g. 1,2,3,206,4,105,5,7).
function _model_occ_entities_in_bounding_box(
        m::GeoModel,xmin,ymin,zmin,xmax,ymax,zmax,dim)
    caller="OCC.get_entities_in_bounding_box"
    dim isa Integer && !(dim isa Bool) && -1<=dim<=3 || throw(ArgumentError(
        "$caller: OCC dimension must be in -1:3"))
    box=NTuple{6,Float64}(_finite_scalar(v,caller,"bounding box coordinate")
                          for v in (xmin,ymin,zmin,xmax,ymax,zmax))
    kernel=m.occ_kernel
    out=Tuple{Int,Int}[]
    for d in 0:3
        (dim==-1 || dim==d) || continue
        for (_,t) in _model_occ_entity_map_entities(kernel.entity_maps[d+3],d)
            b=_model_occ_shape_bbox(kernel,kernel.bindings[(d,t)])
            (b[1]>=box[1] && b[4]<=box[4] && b[2]>=box[2] &&
             b[5]<=box[5] && b[3]>=box[3] && b[6]<=box[6]) &&
                push!(out,(d,t))
        end
    end
    return out
end

# Twice the vector area of a closed boundary from its curves' chords
# (Σ start×end over oriented curves, about `origin`): its winding, whatever
# order the curves are stored in.
function _model_occ_chord_area(kernel,uses,origin)
    ax=ay=az=0.0
    for (e,r) in uses
        a,b=kernel.shapes[e].children
        p=kernel.shapes[r ? b : a].geometry.point
        q=kernel.shapes[r ? a : b].geometry.point
        px=p[1]-origin[1]; py=p[2]-origin[2]; pz=p[3]-origin[3]
        qx=q[1]-origin[1]; qy=q[2]-origin[2]; qz=q[3]-origin[3]
        ax+=py*qz-pz*qy; ay+=pz*qx-px*qz; az+=px*qy-py*qx
    end
    return (ax,ay,az)
end

# A hole wire's curves as its face holds them, in stored order. The outer
# wire is held FORWARD with its traversal (`uses`). BRepBuilderAPI_MakeFace
# (addPlaneSurface: `holes_reversed`) holds each hole REVERSED, its curves
# flipped; a hole ShapeFix_Face rebuilt (`hole_forward`) is held FORWARD,
# its curves in hole direction from its first stored curve: `uses`
# reversed and flipped. Elsewhere the producer stores a plane face's hole
# either way: in hole direction its chords wind against the outer wire's,
# otherwise it is held reversed. Other faces keep their stored curves.
function _model_occ_held_hole(kernel,face,uses,outer_area,origin)
    get(face.geometry,:holes_reversed,false) &&
        return [(e,!r) for (e,r) in uses]
    if outer_area!==nothing
        w=_model_occ_chord_area(kernel,uses,origin)
        _dot3(w,outer_area)>0.0 && return [(e,!r) for (e,r) in uses]
    end
    return collect(uses)
end

# `getCurveLoops` — `TopExp_Explorer(face, TopAbs_WIRE)`, then
# `BRepTools_WireExplorer` over each wire as the face holds it: from its
# first stored curve, curve after curve end to start, backwards in a face that
# its solid uses reversed. For a hole held reversed that walks the stored
# traversal backwards: hole [5,6,7,8] lists
# [5,8,7,6] (Gmsh 4.15.2). Every wire and edge in the kernel is bound, so
# the on-demand `_bind` upstream performs for unbound members never
# triggers.
function _model_occ_get_curve_loops(m::GeoModel,surface_tag)
    caller="OCC.get_curve_loops"
    tag=_model_occ_requested_tag(surface_tag,caller)
    kernel=m.occ_kernel
    id=get(kernel.bindings,(2,tag),nothing)
    id===nothing && throw(ArgumentError(
        "$caller: Unknown OpenCASCADE surface with tag $tag"))
    face=kernel.shapes[id]
    loop_tags=Int[]; curve_tags=Vector{Int}[]
    plane=get(face.geometry,:kind,nothing)===:plane
    outer_area=nothing; origin=(0.0,0.0,0.0)
    for (k,wire_id) in enumerate(face.children)
        rec=kernel.shapes[wire_id].geometry
        named=get(rec,:held,wire_id)                   # a wire that this face holds backwards
        haskey(kernel.shape_tags,named) || throw(ErrorException(
            "$caller: unbound wire inside Surface[$tag]"))
        push!(loop_tags,kernel.shape_tags[named][2])
        uses=rec.uses
        held=if k==1
            if plane && !isempty(uses)
                e,r=first(uses)
                origin=kernel.shapes[kernel.shapes[e].children[r ? 2 : 1]].geometry.point
                outer_area=_model_occ_chord_area(kernel,uses,origin)
            end
            uses
        elseif get(rec,:hole_forward,false)
            [(e,!r) for (e,r) in Iterators.reverse(uses)]
        else
            _model_occ_held_hole(kernel,face,uses,
                                 plane ? outer_area : nothing,origin)
        end
        order=if k==1 || length(held)<=2
            eachindex(held)
        else
            stored=[(edge=e,rev=r,a=kernel.shapes[e].children[1],
                     b=kernel.shapes[e].children[2]) for (e,r) in held]
            _model_occ_wire_traversal(stored)
        end
        walk=UInt64[held[i][1] for i in order]
        first_edge=findfirst(in(walk),get(kernel.explorer,id,UInt64[]))
        first_edge===nothing || circshift!(walk,
            1-findfirst(==(kernel.explorer[id][first_edge]),walk))
        get(face.geometry.geometry,:reversed,false) && reverse!(walk,2)
        push!(curve_tags,map(walk) do edge_id
            haskey(kernel.shape_tags,edge_id) || throw(ErrorException(
                "$caller: unbound curve inside Surface[$tag]"))
            kernel.shape_tags[edge_id][2]
        end)
    end
    return loop_tags,curve_tags
end

# `getSurfaceLoops` — `TopExp_Explorer(solid, TopAbs_SHELL)` then per-shell
# `TopAbs_FACE` in `uses` order.
function _model_occ_get_surface_loops(m::GeoModel,volume_tag)
    caller="OCC.get_surface_loops"
    tag=_model_occ_requested_tag(volume_tag,caller)
    kernel=m.occ_kernel
    id=get(kernel.bindings,(3,tag),nothing)
    id===nothing && throw(ArgumentError(
        "$caller: Unknown OpenCASCADE volume with tag $tag"))
    loop_tags=Int[]; surface_tags=Vector{Int}[]
    for shell_id in kernel.shapes[id].children
        haskey(kernel.shape_tags,shell_id) || throw(ErrorException(
            "$caller: unbound shell inside Volume[$tag]"))
        push!(loop_tags,kernel.shape_tags[shell_id][2])
        push!(surface_tags,[
            begin
                haskey(kernel.shape_tags,face_id) || throw(ErrorException(
                    "$caller: unbound surface inside Volume[$tag]"))
                kernel.shape_tags[face_id][2]
            end for (face_id,_) in kernel.shapes[shell_id].geometry.uses])
    end
    return loop_tags,surface_tags
end

# `occ.mesh.setSize` — `OCC_Internals::setMeshSize`: only dimension-0
# entities are handled and unbound tags are ignored silently. `synchronize`
# takes the size to `m.point_size`.
function _model_occ_set_size!(m::GeoModel,dim_tags,size)
    caller="OCC.mesh.set_size"
    s=_finite_scalar(size,caller,"size")
    kernel=m.occ_kernel
    for entry in dim_tags
        d=_model_occ_dimension(first(entry),caller)
        d==0 || continue
        _model_occ_set_vertex_size!(kernel,_model_occ_requested_tag(last(entry),caller),s)
    end
    return nothing
end
