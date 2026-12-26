# `gmsh.model.occ.extrude` — `OCC_Internals::extrude`: a
# `BRepPrimAPI_MakePrism`-style translation sweep per input dimension.
# A point sweeps a line, a line a plane, a circle along its axis a cylinder and any
# other curve a surface of linear extrusion, all exactly. A face sweeps a solid with
# a wall on every boundary curve; it is the solid's bottom, its copy the top. Volumes
# and directions within a face are refused. `numElements`/`heights`/`recombine` engage
# the native Layers machinery through `_model_occ_sweep_transport!`, which mirrors
# upstream's `ExtrudeParams` attachment onto every created entity.
# Output order follows upstream's `getReturnedShapes` reorder — per
# input `[top (dim-1), body (dim), laterals …]` — with dim-0 inputs
# emitting just the swept edge, all grouped by ascending dimension like
# `_extrude`'s per-dim compound pass.

function _model_occ_extrude_direction(dx,dy,dz,caller)
    d=_finite3(dx,dy,dz,caller)
    _occ_modulus(d)>0 || throw(ArgumentError(
        "$caller: extrusion direction must have positive length"))
    return d
end

# Per-call sweep bookkeeping: translated vertices/edges and swept
# lateral edges deduplicate across inputs (one compound like upstream),
# `cursor` hands out per-dim tags and resyncs when an eager producer
# (the cylinder path) advances `kernel.maxima` mid-call.
mutable struct _ModelOCCSweep
    d::NTuple{3,Float64}
    caller::String
    pending::Vector{Tuple{Int,Int,UInt64,_ModelOCCShape}}
    shapes::Dict{UInt64,_ModelOCCShape}
    tags::Dict{UInt64,Int}
    cursor::Vector{Int}
    next_id::UInt64
    vmap::Dict{UInt64,UInt64}
    emap::Dict{UInt64,UInt64}
    lmap::Dict{UInt64,UInt64}
    rmap::Dict{UInt64,UInt64}
    fmap::Dict{UInt64,UInt64}
    # `smap` carries the extrusion's swept faces (face id -> generatrix edge
    # id; `fmap` plays the same role for the revolve); `links` holds the
    # cap/solid/compact-publication source records that the maps cannot
    # express — `(dim, entity_tag) => (source_dim, source_tag)` mesh links
    # consumed by `_model_occ_sweep_transport!` when `numElements` engages
    # the Layers machinery.
    smap::Dict{UInt64,UInt64}
    links::Vector{Tuple{Int,Int,Tuple{Int,Int}}}
end

function _model_occ_sweep_setup(d,caller,kernel)
    return _ModelOCCSweep(d,caller,
        Tuple{Int,Int,UInt64,_ModelOCCShape}[],
        Dict{UInt64,_ModelOCCShape}(),Dict{UInt64,Int}(),
        collect(kernel.maxima),kernel.next_shape,
        Dict{UInt64,UInt64}(),Dict{UInt64,UInt64}(),
        Dict{UInt64,UInt64}(),Dict{UInt64,UInt64}(),
        Dict{UInt64,UInt64}(),Dict{UInt64,UInt64}(),
        Tuple{Int,Int,Tuple{Int,Int}}[])
end

# `next_shape` only advances at the flush, so identity allocation is
# sweep-scoped; it still resyncs defensively if an eager producer bumped
# `kernel.next_shape` mid-call, and the flush takes `max` against those
# eagerly-bound shapes.
function _model_occ_sweep_id!(sw::_ModelOCCSweep,kernel)
    sw.next_id=max(sw.next_id,kernel.next_shape)
    sw.next_id<=typemax(UInt64)-1 || throw(ArgumentError(
        "$(sw.caller): OCC shape identity allocation overflow"))
    id=sw.next_id
    sw.next_id+=1
    return id
end

function _model_occ_sweep_tag!(sw::_ModelOCCSweep,kernel,dim)
    index=dim+3
    tag=sw.cursor[index]=max(sw.cursor[index],kernel.maxima[index])+1
    tag<=typemax(Int32) || throw(ArgumentError(
        "$(sw.caller): OCC entity tag allocation exceeds Int32"))
    return tag
end

function _model_occ_sweep_bind!(sw::_ModelOCCSweep,dim,tag,id,shape)
    push!(sw.pending,(dim,tag,id,shape))
    sw.shapes[id]=shape
    sw.tags[id]=tag
    return nothing
end

# Bind the shapes of a sweep to the kernel with their explorer orders `xp`. A point
# inside a face has no tag yet.
function _model_occ_sweep_publish!(kernel,sw::_ModelOCCSweep,xp)
    for (dimension,tag,id,_) in sw.pending
        _model_occ_bind_shape!(kernel,dimension,tag,id,sw.shapes[id])
    end
    for (id,shape) in sw.shapes
        haskey(sw.tags,id) || (kernel.shapes[id]=shape;kernel.parts_left=true)
    end
    merge!(kernel.explorer,xp)
    isempty(sw.pending) ||
        (kernel.next_shape=max(kernel.next_shape,sw.next_id))
    return nothing
end

# Bind a pending face reversed or not: `reversed` turns the face's normal and
# its mesh against du×dv, while shell use flags stay relative to du×dv. Gmsh
# binds the faces of a swept solid through the solid, so they face out of it.
# The flush binds `sw.shapes`, which this updates.
function _model_occ_sweep_orient!(sw::_ModelOCCSweep,id,reversed::Bool)
    sh=sw.shapes[id]
    get(sh.geometry.geometry,:reversed,false)==reversed && return nothing
    sw.shapes[id]=_ModelOCCShape(sh.dimension,merge(sh.geometry,
        (geometry=merge(sh.geometry.geometry,(reversed=reversed,)),)),sh.children)
    return nothing
end

# What lies inside a face goes with it: a curve sweeps a face inside the solid, and the
# face at the end holds the moved curves and points.
_model_occ_held(ids)=isempty(ids) ? (;) : (internal=ids,)

function _model_occ_sweep_vertex!(sw::_ModelOCCSweep,kernel,src_id)
    haskey(sw.vmap,src_id) && return sw.vmap[src_id]
    source=kernel.shapes[src_id]
    point=_occ3_add(source.geometry.point,sw.d)
    id=_model_occ_sweep_id!(sw,kernel)
    tag=_model_occ_sweep_tag!(sw,kernel,0)
    _model_occ_sweep_bind!(sw,0,tag,id,
        _ModelOCCShape(0,(point=point,
                          mesh_size=something(_model_occ_vertex_size(kernel,src_id),0.0)),UInt64[]))
    sw.vmap[src_id]=id
    return id
end

# Swept vertex edge src → src+d.
function _model_occ_sweep_lateral_edge!(sw::_ModelOCCSweep,kernel,src_id)
    haskey(sw.lmap,src_id) && return sw.lmap[src_id]
    top=_model_occ_sweep_vertex!(sw,kernel,src_id)
    a=kernel.shapes[src_id].geometry.point
    b=_model_occ_sweep_shape_of(sw,kernel,top).geometry.point
    diff=_arc_sub(b,a)
    id=_model_occ_sweep_id!(sw,kernel)
    tag=_model_occ_sweep_tag!(sw,kernel,1)
    _model_occ_sweep_bind!(sw,1,tag,id,
        _ModelOCCShape(1,(kind=:line,geometry=
            (occ=:line,origin=a,dir=_occ_dir(diff),
             t0=0.0,t1=_occ_modulus(diff))),
            UInt64[src_id,top]))
    sw.lmap[src_id]=id
    return id
end

# The circle or circular arc of an edge record, nothing for other curves. addDisk
# bounds its disk by an ellipse of equal radii, which Gmsh 4.15.2 types Ellipse.
_model_occ_as_circle(g)=g.occ===:circle ? g :
    g.occ===:ellipse && abs(g.rx-g.ry)<=_OCC_ANGULAR*g.rx ?
    (occ=:circle,center=g.center,n=g.n,X=g.X,Y=g.Y,r=g.rx,t0=g.t0,t1=g.t1,
     native_type="Ellipse") : nothing

# Translated copy of a line edge — the prism "top" for curve inputs.
function _model_occ_sweep_top_edge!(sw::_ModelOCCSweep,kernel,src_id,caller)
    haskey(sw.emap,src_id) && return sw.emap[src_id]
    source=kernel.shapes[src_id]
    g=source.geometry.geometry
    a_id,b_id=source.children
    a=_model_occ_sweep_vertex!(sw,kernel,a_id)
    b=_model_occ_sweep_vertex!(sw,kernel,b_id)
    id=_model_occ_sweep_id!(sw,kernel)
    tag=_model_occ_sweep_tag!(sw,kernel,1)
    circle=_model_occ_as_circle(g)
    record=g.occ===:line ?
        (occ=:line,origin=_occ3_add(g.origin,sw.d),dir=g.dir,
         t0=g.t0,t1=g.t1) :
        _model_occ_translated_curve_record(something(circle,g),sw.d,caller)
    _model_occ_sweep_bind!(sw,1,tag,id,
        _ModelOCCShape(1,(kind=circle===nothing ? source.geometry.kind : :circle,
            geometry=record),UInt64[a,b]))
    sw.emap[src_id]=id
    return id
end

# The record of a curve translated by `d`, same parametrization: conics move
# their centre, NURBS-backed records their poles (with any analytic shadow).
function _model_occ_translated_curve_record(g,d,caller)
    if g.occ===:circle || g.occ===:ellipse
        out=merge(g,(center=_occ3_add(g.center,d),))
        hasproperty(g,:native_geometry) && (out=merge(out,(native_geometry=
            _model_occ_translated_curve_record(g.native_geometry,d,caller),)))
        return out
    elseif g.occ===:line
        return merge(g,(origin=_occ3_add(g.origin,d),))
    elseif g.occ===:copied_curve && hasproperty(g,:curve)
        t=_affine_translation(d,caller)
        out=merge(g,(curve=_model_occ_transform_nurbs_curve(g.curve,t,caller),))
        hasproperty(g,:center) && (out=merge(out,(center=_occ3_add(g.center,d),)))
        hasproperty(g,:origin) && (out=merge(out,(origin=_occ3_add(g.origin,d),)))
        return out
    elseif g.occ===:degenerate && hasproperty(g,:face)
        return merge(g,(face=_transform_occ_surface_record(g.face,
            _affine_translation(d,caller),caller,"the profile"),))
    end
    throw(ArgumentError(
        "$caller: extrusion of OCC curve kind $(g.occ) is not yet supported"))
end

# A profile edge as the generatrix of a swept surface: its rational form over
# the edge's own range, and the map from the edge's parameter to the form's
# where they differ (a conic is parametrized by its angle).
function _model_occ_sweep_generatrix(g,caller)
    if g.occ===:line
        return _model_occ_nurbs_line(g,caller).curve,nothing
    elseif g.occ===:circle || g.occ===:ellipse
        return _model_occ_nurbs_conic(g,caller).curve,_model_occ_conic_chart(g.t0,g.t1)
    end
    g.occ===:copied_curve && hasproperty(g,:curve) || throw(ArgumentError(
        "$caller: unsupported edge curve kind $(g.occ)"))
    g=_model_occ_splined(g)
    angle=g.curve isa _ModelOCCNURBSCurve ? nothing : g.curve.reparam
    # The part of the curve under the edge: the knots of a closed spline run
    # past both ends. The map keeps its own knots.
    s0,s1=(angle===nothing || t in angle.knots ? t : first(_occ_conic_reparam(angle,t))
           for t in (g.t0,g.t1))
    return _occ_iges_nurbs_segment(g.curve.curve,s0,s1),angle
end

# The surface a curved edge sweeps along `sw.d`: the exact degree-(p,1) patch
# between the edge's rational form and its translated copy.
function _model_occ_extrude_patch(sw::_ModelOCCSweep,kernel,edge_id,g,la,lb,top,forward,caller)
    # `BRepSweep_Translation` gives a `Geom_SurfaceOfLinearExtrusion` against
    # the sweep: u is the edge's parameter, v runs from 0 at the edge to minus
    # the length at its copy. In a pipe v runs along the sweep.
    nc,angle=_model_occ_sweep_generatrix(g,caller)
    u0,u1=g.t0,g.t1;top_v=forward ? _occ_modulus(sw.d) : -_occ_modulus(sw.d)
    nu=length(nc.controls)
    ctrl=Matrix{NTuple{3,Float64}}(undef,nu,2)
    wts=Matrix{Float64}(undef,nu,2)
    for i in 1:nu
        p=nc.controls[i]
        ctrl[i,1],ctrl[i,2]=forward ? (p,_occ3_add(p,sw.d)) : (_occ3_add(p,sw.d),p)
        wts[i,1]=nc.weights[i]; wts[i,2]=nc.weights[i]
    end
    patch=_ModelNURBSSurface(:bspline,NURBS.NURBSSurface(nc.degree,1,
        nc.knots,sort!(Float64[top_v,top_v,0.0,0.0]),ctrl,wts))
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
    pc=Dict{Int,NamedTuple}()
    pc[tag_of(edge_id)]=(fwd=(lin2d=((0.0,0.0),(1.0,0.0)),),rev=nothing)
    pc[tag_of(top)]=(fwd=(lin2d=((0.0,top_v),(1.0,0.0)),),rev=nothing)
    side_curve(id,u)=_loft_seam_pcurve(u,sw.shapes[id].geometry.geometry.t0,
        sw.shapes[id].geometry.geometry.t1,0.0,top_v)
    _model_occ_sweep_side_pcurves!(pc,tag_of(la),side_curve(la,u0),tag_of(lb),side_curve(lb,u1);
        forward)
    a_id,b_id=kernel.shapes[edge_id].children
    ta_id,tb_id=_model_occ_sweep_shape_of(sw,kernel,top).children
    vuv=Dict{Int,NTuple{2,Float64}}()
    for (vid,uv) in ((a_id,(u0,0.0)),(b_id,(u1,0.0)),
                     (ta_id,(u0,top_v)),(tb_id,(u1,top_v)))
        haskey(vuv,tag_of(vid)) || (vuv[tag_of(vid)]=uv)
    end
    chart=(patch=patch,reparam=angle===nothing ? nothing : (u=angle,v=nothing))
    # Gmsh types a surface of linear extrusion Unknown
    return (;occ=:tensor_bspline,chart...,pcurves=pc,vertex_uv=vuv,native_type="Unknown")
end

# The parameter curves of the edges at the start and the end of a swept edge, which
# are one seam if the edge is closed: the wire runs forward along the start, in a pipe
# along the end.
function _model_occ_sweep_side_pcurves!(pcurves,start_tag,start,end_tag,stop;forward::Bool=false)
    if start_tag==end_tag
        pcurves[start_tag]=forward ? (fwd=stop,rev=start) : (fwd=start,rev=stop)
    else
        pcurves[start_tag]=(fwd=start,rev=nothing)
        pcurves[end_tag]=(fwd=stop,rev=nothing)
    end
    return nothing
end

# The cylinder that a circle or an arc of one sweeps along its axis. As in
# `GeomAdaptor_SurfaceOfLinearExtrusion`, u is the circle's parameter and v runs
# against the sweep, so the frame is left-handed for a sweep along the circle's
# normal. In a pipe v runs along the sweep. Gmsh 4.15.2 types the wall of addDisk's
# circle Unknown, and every such wall of a pipe.
function _model_occ_extrude_cylinder(sw::_ModelOCCSweep,kernel,edge_id,circle,la,lb,top,
                                     forward,caller)
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
    h=_occ_modulus(sw.d)
    # v at the circle and at its copy
    v0,v1=forward ? (0.0,h) : (h,0.0)
    pcurves=Dict{Int,NamedTuple}(
        tag_of(top)=>(fwd=(lin2d=((0.0,v1),(1.0,0.0)),),rev=nothing),
        tag_of(edge_id)=>(fwd=(lin2d=((0.0,v0),(1.0,0.0)),),rev=nothing))
    side_curve(u)=(lin2d=((u,v0),(0.0,forward ? 1.0 : -1.0)),)
    _model_occ_sweep_side_pcurves!(pcurves,tag_of(la),side_curve(circle.t0),
        tag_of(lb),side_curve(circle.t1);forward)
    along=_occ_dir(sw.d)
    geometry=(occ=:cylinder,center=forward ? circle.center : _occ3_add(circle.center,sw.d),
        axis=forward ? along : .-along,
        X=circle.X,Y=circle.Y,radius=circle.r,height=h,pcurves=pcurves)
    return forward || haskey(circle,:native_type) ?
        merge(geometry,(native_type="Unknown",)) : geometry
end

# The circle of an edge that is swept along its axis, else nothing.
function _model_occ_swept_circle(g,d)
    circle=_model_occ_as_circle(g)
    return circle!==nothing &&
        _occ_modulus(_occ_cross(_occ_dir(d),circle.n))<=_OCC_ANGULAR ? circle : nothing
end

# Whether a conic is swept within its own plane.
_model_occ_swept_in_plane(g,d)=g.occ in (:circle,:ellipse) &&
    abs(_dot3(g.n,d))<=_OCC_ANGULAR*_occ_modulus(d)

# The plane that a line, or a conic within its plane, sweeps, as
# `GeomAdaptor_SurfaceOfLinearExtrusion` gives it: u starts along the edge, v runs
# against the sweep, in a pipe along it.
function _model_occ_extrude_plane(sw::_ModelOCCSweep,kernel,g,uses,forward,caller)
    shape_of=id->_model_occ_sweep_shape_of(sw,kernel,id)
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
    at(t)=g.occ===:line ? (_occ_line_point(g,t),g.dir) :
        g.occ===:circle ? (_occ_circle_point(g,t),_occ_circle_derivative(g,t)) :
        (_occ_ellipse_point(g,t),_occ_ellipse_derivative(g,t))
    along=_occ_dir(sw.d)
    # the first of these points where the edge leaves the sweep's direction
    k=findfirst(k->_occ_modulus(_occ_cross(along,_occ_dir(at(g.t0+(g.t1-g.t0)*k/20)[2])))>1.0e-12,0:20)
    origin,tangent=at(g.t0+(g.t1-g.t0)*(something(k,1)-1)/20)
    X=_occ_dir(tangent)
    axis=_occ_dir(forward ? _occ_crossed(X,along) : _occ_crossed(along,X))
    geometry=_model_occ_plane_face_geometry(shape_of,tag_of,[uses],caller;orient=axis)
    return _occ_plane_reframe(merge(geometry,(axis=axis,)),shape_of,tag_of,[uses],
        origin,X,_occ_crossed(axis,X))
end

_model_occ_sweep_shape_of(sw::_ModelOCCSweep,kernel,id)=
    get(sw.shapes,id) do
        kernel.shapes[id]
    end

_model_occ_sweep_tag_of(sw::_ModelOCCSweep,kernel,id,caller)=
    get(sw.tags,id) do
        _model_occ_shape_tag(kernel,id,caller)
    end

# dim-0 input: one new top vertex and the swept line edge, reported as
# `[top vertex, edge]` (Gmsh 4.15.2: `extrude([(0,1)],…)` → `[(0,2),(1,1)]`;
# the reorder gate's `dim` is the swept dimension, 1 for a point).
function _model_occ_extrude_point!(sw::_ModelOCCSweep,kernel,src_id)
    src=_model_occ_sweep_lateral_edge!(sw,kernel,src_id)
    return sw.tags[sw.vmap[src_id]],sw.tags[src]
end

# `TopExp_Explorer` order of a prism lateral, which copy, fillet and chamfer
# number by (Gmsh 4.15.2, copy of an extruded rectangle: its first lateral
# lists the edges swept by the profile edge's vertices, the edge, then its
# translated copy): the vertices in the edge's own explorer order (a box edge
# lists its end first), which the translated copy keeps. Staged in `xp`.
function _model_occ_sweep_prism_explorer!(xp,sw,kernel,face_id,edge_id,top)
    vs=_occ_xp_vertices(kernel,edge_id)
    xp[face_id]=UInt64[[sw.lmap[v] for v in vs];edge_id;top]
    tv=UInt64[sw.vmap[v] for v in vs]
    tv==unique(_model_occ_sweep_shape_of(sw,kernel,top).children) || (xp[top]=tv)
    return nothing
end

# Touch the edges an edge's vertices sweep in its explorer order, then its
# translated copy: OpenCASCADE's tag order for the lateral's new shapes.
function _model_occ_sweep_prism_order!(sw,kernel,edge_id,caller)
    for vid in _occ_xp_vertices(kernel,edge_id)
        _model_occ_sweep_lateral_edge!(sw,kernel,vid)
    end
    return _model_occ_sweep_top_edge!(sw,kernel,edge_id,caller)
end

# Stage a face with one wire.
function _model_occ_sweep_face!(sw::_ModelOCCSweep,kernel,uses,geometry)
    wire_id=_model_occ_sweep_id!(sw,kernel)
    _model_occ_sweep_bind!(sw,-1,_model_occ_sweep_tag!(sw,kernel,-1),wire_id,
        _ModelOCCShape(-1,(uses=uses,),UInt64[u[1] for u in uses]))
    face_id=_model_occ_sweep_id!(sw,kernel)
    _model_occ_sweep_bind!(sw,2,_model_occ_sweep_tag!(sw,kernel,2),face_id,
        _ModelOCCShape(2,(kind=geometry.occ,geometry=geometry),UInt64[wire_id]))
    return face_id
end

# The wire that OpenCASCADE gives the face swept by an edge, about its natural
# normal sweep×edge: the edge swept by the start, the copy, the edge swept by the
# end, the edge itself. It begins with the edge swept by the vertex that the edge
# lists first. The face of a pipe, `forward`, winds the other way round.
function _model_occ_sweep_wire(kernel,edge_id,la,lb,top;forward::Bool=false)
    forward && return la==lb ?
        Tuple{UInt64,Bool}[(la,false),(top,true),(la,true),(edge_id,false)] :
        Tuple{UInt64,Bool}[(la,true),(edge_id,false),(lb,false),(top,true)]
    wire=Tuple{UInt64,Bool}[(la,false),(top,false),(lb,true),(edge_id,true)]
    from_start=first(_occ_xp_vertices(kernel,edge_id))==first(kernel.shapes[edge_id].children)
    return from_start ? wire : circshift(wire,2)
end

# The face that an edge sweeps, used reversed or not, and the edge's copy. The face
# of a pipe, `forward`, has its parameter v along the sweep.
function _model_occ_extrude_side!(sw::_ModelOCCSweep,kernel,edge_id,xp,caller;
                                  reversed::Bool=false,forward::Bool=false)
    top=_model_occ_sweep_prism_order!(sw,kernel,edge_id,caller)
    la,lb=(_model_occ_sweep_lateral_edge!(sw,kernel,v) for v in kernel.shapes[edge_id].children)
    uses=_model_occ_sweep_wire(kernel,edge_id,la,lb,top;forward)
    g=kernel.shapes[edge_id].geometry.geometry
    circle=_model_occ_swept_circle(g,sw.d)
    geometry=circle!==nothing ?
        _model_occ_extrude_cylinder(sw,kernel,edge_id,circle,la,lb,top,forward,caller) :
        g.occ===:line || _model_occ_swept_in_plane(g,sw.d) ?
        _model_occ_extrude_plane(sw,kernel,g,uses,forward,caller) :
        _model_occ_extrude_patch(sw,kernel,edge_id,g,la,lb,top,forward,caller)
    face_id=_model_occ_sweep_face!(sw,kernel,uses,merge(geometry,(reversed=reversed,)))
    sw.smap[face_id]=edge_id
    _model_occ_sweep_prism_explorer!(xp,sw,kernel,face_id,edge_id,top)
    return face_id,top
end

# The edges of a profile face that sweep a side, in explorer order, each with
# whether the face lies on its left, seen against the face's natural normal. An
# edge that the face uses on both sides sweeps none, nor does a pole
# (`BRepSweep_Translation::HasShape`). The wires of a plane face can be stored
# either way round. Curves inside the face are not among them.
function _model_occ_profile_edges(kernel,face_id,caller)
    face=kernel.shapes[face_id]
    g=face.geometry.geometry
    left=Dict{UInt64,Bool}();both=Set{UInt64}()
    for (k,wire_id) in enumerate(face.children)
        uses=kernel.shapes[wire_id].geometry.uses
        turned=false
        if g.occ===:plane
            normal=_model_occ_wire_axis(_model_occ_wire_samples(
                id->kernel.shapes[id],uses,caller))
            normal===nothing && throw(ArgumentError(
                "$caller: face boundary has no consistent normal"))
            turned=(_dot3(normal,g.axis)>0)==(k>1)
        end
        for (edge,reversed) in uses
            haskey(left,edge) && push!(both,edge)
            left[edge]=reversed==turned
        end
    end
    return Tuple{UInt64,Bool}[(edge,left[edge]) for edge in _occ_xp_edges(kernel,face_id)
        if haskey(left,edge) && !(edge in both) && kernel.shapes[edge].geometry.kind!==:degenerate]
end

# Whether the natural normal of a face in the middle of its parameters points
# where the sweep takes that point (`BRepSweep_Translation::DirectSolid`): the
# solid then uses the face reversed. `towards` gives the direction at a point.
function _model_occ_sweeps_along(towards,kernel,face_id,caller)
    g=kernel.shapes[face_id].geometry.geometry
    lower,upper=if get(g,:pcurves,())==() || isempty(g.pcurves)
        _occ_surface_bounds(g)
    else
        ranges=Dict{Int,NTuple{2,Float64}}(_model_occ_shape_tag(kernel,edge,caller)=>
            (kernel.shapes[edge].geometry.geometry.t0,kernel.shapes[edge].geometry.geometry.t1)
            for edge in _occ_xp_edges(kernel,face_id))
        _occ_face_uv_bounds(tag->ranges[tag],g)
    end
    for x in (0.5,0.43213918)
        point,du,dv=_occ_surface_d1(g,lower[1]+x*(upper[1]-lower[1]),lower[2]+x*(upper[2]-lower[2]))
        direction=towards(point)
        normal=g.occ===:plane ? g.axis : _occ_cross(du,dv)
        side=_dot3(normal,direction)
        abs(side)<=_OCC_CONFUSION*_occ_modulus(normal)*_occ_modulus(direction) || return side>0
    end
    throw(ArgumentError("$caller: the sweep stays in the face"))
end

# The profile face at the end of a sweep, moved by `t`, with the copies that `copy!`
# gives its edges, those inside included; `moved(p)` is the place of a point inside.
# OpenCASCADE's copy keeps the surface with its parameters and the wires.
function _model_occ_sweep_cap!(copy!,moved,sw::_ModelOCCSweep,kernel,src_id,t,reversed,xp,caller)
    source=kernel.shapes[src_id]
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
    edges=_occ_xp_edges(kernel,src_id)
    copies=UInt64[copy!(edge) for edge in edges]
    curves=Dict{Int,Int}(tag_of(e)=>tag_of(c) for (e,c) in zip(edges,copies))
    points=Dict{Int,Int}(tag_of(v)=>tag_of(get(sw.vmap,v,v))
        for e in edges for v in kernel.shapes[e].children)
    renamed(record)=_model_identity_record(record,curves,points)
    for id in copies
        shape=get(sw.shapes,id,nothing)
        shape===nothing || !haskey(shape.geometry.geometry,:face) || (sw.shapes[id]=
            _ModelOCCShape(1,merge(shape.geometry,(geometry=renamed(shape.geometry.geometry),)),
                shape.children))
    end
    geometry=renamed(_transform_occ_surface_record(
        source.geometry.geometry,t,caller,"the profile"))
    geometry=merge(Base.structdiff(geometry,(primitive=nothing,)),(reversed=reversed,))
    wire_ids=UInt64[]
    for wire in source.children
        uses=Tuple{UInt64,Bool}[(sw.emap[e],r) for (e,r) in kernel.shapes[wire].geometry.uses]
        wire_id=_model_occ_sweep_id!(sw,kernel)
        wire_tag=_model_occ_sweep_tag!(sw,kernel,-1)
        _model_occ_sweep_bind!(sw,-1,wire_tag,wire_id,
            _ModelOCCShape(-1,merge(kernel.shapes[wire].geometry,(uses=uses,)),
                UInt64[u[1] for u in uses]))
        push!(wire_ids,wire_id)
    end
    held=map(get(source.geometry,:internal,())) do id
        kernel.shapes[id].dimension==1 && return copy!(id)
        get!(sw.vmap,id) do
            # Gmsh gives such a point its tag in `synchronize`: it stays unbound.
            point=_model_occ_sweep_id!(sw,kernel)
            sw.shapes[point]=_ModelOCCShape(0,(point=moved(kernel.shapes[id].geometry.point),
                mesh_size=something(_model_occ_vertex_size(kernel,id),0.0)),UInt64[])
            return point
        end
    end
    cap_id=_model_occ_sweep_id!(sw,kernel)
    cap_tag=_model_occ_sweep_tag!(sw,kernel,2)
    _model_occ_sweep_bind!(sw,2,cap_tag,cap_id,_ModelOCCShape(2,merge(
        Base.structdiff(source.geometry,(internal=nothing,)),(geometry=geometry,),
        _model_occ_held(collect(UInt64,held))),wire_ids))
    push!(sw.links,(2,cap_tag,(2,tag_of(src_id))))
    # the copy explores its edges as the profile does
    xp[cap_id]=copies
    return cap_id
end

# Bind the solid of a swept face with its shells, the faces with their use flags.
function _model_occ_sweep_solid!(sw::_ModelOCCSweep,kernel,src_id,shells,geometry,caller)
    shell_ids=UInt64[]
    for uses in shells
        id=_model_occ_sweep_id!(sw,kernel)
        tag=_model_occ_sweep_tag!(sw,kernel,-2)
        _model_occ_sweep_bind!(sw,-2,tag,id,
            _ModelOCCShape(-2,(uses=uses,),UInt64[u[1] for u in uses]))
        push!(shell_ids,id)
    end
    solid_id=_model_occ_sweep_id!(sw,kernel)
    solid_tag=_model_occ_sweep_tag!(sw,kernel,3)
    _model_occ_sweep_bind!(sw,3,solid_tag,solid_id,_ModelOCCShape(3,geometry,shell_ids))
    push!(sw.links,(3,solid_tag,(2,_model_occ_sweep_tag_of(sw,kernel,src_id,caller))))
    return solid_tag
end

# dim-1 input: the face sharing the source edge as its bottom boundary (a
# parallelogram under a line), the translated copy as top, and two swept
# lateral edges. Reports (top edge, face, laterals) in profile order.
function _model_occ_extrude_curve!(sw::_ModelOCCSweep,kernel,src_id,xp,caller)
    face_id,top=_model_occ_extrude_side!(sw,kernel,src_id,xp,caller)
    return sw.tags[top],sw.tags[face_id],
        [sw.tags[sw.lmap[v]] for v in kernel.shapes[src_id].children]
end

# The record of the solid that a face with the boundary `profile` sweeps along d: a
# disk along its axis gives a whole cylinder.
function _model_occ_prism_record(kernel,face_id,profile,d)
    circle=length(profile)==1 && kernel.shapes[face_id].geometry.kind===:plane ?
        _model_occ_swept_circle(kernel.shapes[first(only(profile))].geometry.geometry,d) :
        nothing
    return circle===nothing ? (kind=:solid,) : (kind=:solid,primitive=(occ=:cylinder,
        record=(center=circle.center,axis=d,radius=circle.r,height=_occ_modulus(d))))
end

# dim-2 input: a face sweeps a solid with a side on every edge and a copy of the
# face at the end. OpenCASCADE builds and Gmsh numbers the sides in the face's
# explorer order (a box face lists its edges against its wire: sweeping box face 1
# by -x puts Surface 8 at z=3). `side_of` keeps the side of an edge for the next
# face that has it: one compound upstream, so the second solid uses the same side.
function _model_occ_extrude_face!(sw::_ModelOCCSweep,kernel,src_id,side_of,xp,caller)
    along=_model_occ_sweeps_along(Returns(sw.d),kernel,src_id,caller)
    shell=Tuple{UInt64,Bool}[]
    profile=_model_occ_profile_edges(kernel,src_id,caller)
    isempty(profile) && throw(ArgumentError("$caller: no edge of the surface sweeps a side"))
    for (edge_id,left) in profile
        haskey(side_of,edge_id) || (side_of[edge_id]=first(_model_occ_extrude_side!(
            sw,kernel,edge_id,xp,caller;reversed=left==along)))
        push!(shell,(side_of[edge_id],left==along))
    end
    faces=UInt64[first(_model_occ_extrude_side!(sw,kernel,id,xp,caller))
        for id in _occ_inner(kernel,src_id,1)]
    sides=[sw.tags[side] for side in [first.(shell);faces]]
    cap_id=_model_occ_sweep_cap!(e->_model_occ_sweep_top_edge!(sw,kernel,e,caller),
        p->_occ3_add(p,sw.d),sw,kernel,src_id,_affine_translation(sw.d,caller),!along,xp,caller)
    push!(shell,(src_id,along),(cap_id,!along))
    solid_tag=_model_occ_sweep_solid!(sw,kernel,src_id,[shell],
        merge(_model_occ_prism_record(kernel,src_id,profile,sw.d),_model_occ_held(faces)),caller)
    return sw.tags[cap_id],solid_tag,sides
end

# Refuse an edge that the sweep moves along itself: a line, or a conic swept
# within its plane that has such a tangent between its ends.
function _model_occ_extrude_check_edge(kernel,edge_id,d,caller,what)
    g=kernel.shapes[edge_id].geometry.geometry
    if g.occ===:line
        _occ_modulus(_occ_cross(g.dir,d))>_OCC_CONFUSION*_occ_modulus(g.dir)*_occ_modulus(d) ||
            throw(ArgumentError("$caller: extrusion direction is parallel to $what"))
    elseif _model_occ_swept_in_plane(g,d)
        rx,ry=g.occ===:circle ? (g.r,g.r) : (g.rx,g.ry)
        turn=atan(-ry*_dot3(d,g.X),rx*_dot3(d,g.Y))
        turn+π*ceil((g.t0-turn)/π+1.0e-9)<g.t1-1.0e-9 && throw(ArgumentError(
            "$caller: $what folds over itself along the extrusion direction"))
    end
    return nothing
end

# Gmsh reads `recombine` as an int: any nonzero value recombines
# (`recombine=2` raised InexactError from Bool(2)).
function _model_occ_sweep_flag(value,caller)
    value isa Bool && return value
    value isa Real && isfinite(value) && return !iszero(value)
    throw(ArgumentError("$caller: recombine must be a Bool or a number"))
end

# `numElements`/`heights`/`recombine` — the OCC sweep meshing options.
# Upstream attaches `ExtrudeParams` (`mesh.ExtrudeMesh`) to every entity the
# sweep creates; here the equivalent `_GeoExtrudeParams` record plus the
# `(dim,tag)`-keyed source/spec links feed the existing Julia-native Layers
# machinery once the shapes materialize. `heights` are the upstream
# normalized cumulative layer boundaries — verbatim into `params.heights`,
# defaulting to uniform spacing when omitted. Without `numElements` the
# options are inert (upstream's `ExtrudeMesh` gate stays closed) except a
# bare `heights` list, which is a clear argument error.
function _model_occ_sweep_mesh_params(num_elements,heights,recombine,caller)
    isempty(num_elements) && !isempty(heights) && throw(ArgumentError(
        "$caller: heights requires numElements"))
    isempty(num_elements) && return nothing
    layers=Int[]
    for e in num_elements
        (e isa Integer || (e isa Real && isinteger(e))) && e>0 ||
            throw(ArgumentError(
                "$caller: numElements entries must be positive integers"))
        push!(layers,Int(e))
    end
    hs=isempty(heights) ?
        Float64[j/length(layers) for j in 1:length(layers)] :
        Float64[_finite_scalar(h,caller,"heights entry") for h in heights]
    length(hs)==length(layers) || throw(ArgumentError(
        "$caller: heights must have one cumulative entry per numElements " *
        "layer ($(length(hs)) heights for $(length(layers)) layers)"))
    for j in eachindex(hs)
        hs[j]>(j==1 ? 0.0 : hs[j-1]) || throw(ArgumentError(
            "$caller: heights must be strictly increasing positive " *
            "fractions normalized to 1"))
    end
    hs[end]==1.0 || throw(ArgumentError(
        "$caller: heights must be normalized to 1 — the last cumulative " *
        "layer boundary is the swept cap"))
    return (layers=layers,heights=hs,scale_last=false,
            recombine=_model_occ_sweep_flag(recombine,caller),
            quad_to_tri=:none,
            recomb_laterals=false)::_GeoExtrudeParams
end

# Attach the `ExtrudeParams` records to every created entity. The maps carry
# shape ids resolved through `sw.tags`; `sw.links` holds tag-level records
# for caps, solids and the compact cylinder/torus publications.
function _model_occ_sweep_transport!(m::GeoModel,kernel,
                                     sw::_ModelOCCSweep,
                                     params::_GeoExtrudeParams,spec)
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,sw.caller)
    function attach(dim::Int,tag::Int,src::NTuple{2,Int})
        m.meshing.extrude[(dim,tag)]=params
        m.meshing.extrude_sources[(dim,tag)]=src
        m.meshing.extrude_specs[(dim,tag)]=spec
    end
    # Vertex-swept edges: extrusion connectors, revolve rim circles, and
    # apex degenerate edges all take the point-generatrix link.
    for (vid,eid) in sw.lmap
        eid==0 && continue
        attach(1,sw.tags[eid],(0,tag_of(vid)))
    end
    for (vid,cid) in sw.rmap
        cid==0 && continue
        attach(1,sw.tags[cid],(0,tag_of(vid)))
    end
    # Translated top-edge copies take the copyMesh link on the source edge; an
    # edge on the axis of a revolution is its own copy.
    for (eid,teid) in sw.emap
        teid==eid || attach(1,sw.tags[teid],(1,tag_of(eid)))
    end
    # Swept surfaces take the EXTRUDED_ENTITY link on their generatrix
    # edge — `smap` keys the face id to its generatrix edge id.
    for (fid,eid) in sw.smap
        attach(2,sw.tags[fid],(1,tag_of(eid)))
    end
    for (eid,fid) in sw.fmap
        attach(2,sw.tags[fid],(1,tag_of(eid)))
    end
    for (dim,tag,src) in sw.links
        attach(dim,tag,src)
    end
    return nothing
end

# Upstream sweeps each input dimension as its own compound, so shapes are
# shared within a dimension only: the edge a point sweeps and the lateral
# edge of a line through that point are two entities
# (`extrude([(0,p),(1,e)],…)` returns six distinct entities in Gmsh 4.15.2).
# Park the finished dimension's mesh links and start the next one with empty
# dedup maps. The revolve does the same with its rim and face maps:
# `revolve([(0,p),(1,e)],…)` by a quarter turn gives the point its own arc
# and end point, and the line's lateral arc through that point another
# (Gmsh 4.15.2: [(0,3),(1,2),(1,5),(2,1),(1,3),(1,4)], five points and five
# curves).
function _model_occ_sweep_next_dim!(sw::_ModelOCCSweep,kernel)
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,sw.caller)
    for (vid,eid) in sw.lmap
        haskey(sw.tags,eid) && push!(sw.links,(1,sw.tags[eid],(0,tag_of(vid))))
    end
    for (vid,cid) in sw.rmap
        haskey(sw.tags,cid) && push!(sw.links,(1,sw.tags[cid],(0,tag_of(vid))))
    end
    for (eid,teid) in sw.emap
        haskey(sw.tags,teid) && push!(sw.links,(1,sw.tags[teid],(1,tag_of(eid))))
    end
    for (fid,eid) in sw.smap
        push!(sw.links,(2,sw.tags[fid],(1,tag_of(eid))))
    end
    for (eid,fid) in sw.fmap
        push!(sw.links,(2,sw.tags[fid],(1,tag_of(eid))))
    end
    empty!(sw.vmap);empty!(sw.lmap);empty!(sw.emap);empty!(sw.smap)
    empty!(sw.rmap);empty!(sw.fmap)
    return nothing
end

function _model_occ_extrude(m::GeoModel,dim_tags,dx,dy,dz;
                            num_elements=Int[],heights=Float64[],
                            recombine=false,caller="OCC.extrude",
                            params_override=nothing)
    # `.geo` OCC-factory `Extrude` statements pass their parsed `Layers`
    # record (QuadTri options included) verbatim.
    params=params_override===nothing ?
        _model_occ_sweep_mesh_params(num_elements,heights,recombine,caller) :
        params_override
    d=_model_occ_extrude_direction(dx,dy,dz,caller)
    kernel=m.occ_kernel
    # Phase 1: validate and classify every input before any bind so a
    # rejection leaves the registry untouched.
    inputs=Tuple{Int,UInt64}[]
    for entry in dim_tags
        dim=_model_occ_dimension(first(entry),caller)
        0<=dim<=3 || throw(ArgumentError(
            "$caller: Wrong input dimension in extrusion"))
        tag=_model_occ_requested_tag(last(entry),caller)
        id=get(kernel.bindings,(dim,tag),nothing)
        id===nothing && throw(ArgumentError(
            "$caller: Unknown OpenCASCADE entity of dimension $dim " *
            "with tag $tag"))
        if dim==1
            _model_occ_extrude_check_edge(kernel,id,d,caller,"the curve")
        elseif dim==2
            g=kernel.shapes[id].geometry.geometry
            g.occ===:plane && abs(_dot3(g.axis,d))<=_OCC_CONFUSION*_occ_modulus(d) &&
                throw(ArgumentError(
                    "$caller: extrusion direction is coplanar with the surface"))
            for (edge_id,_) in _model_occ_profile_edges(kernel,id,caller)
                _model_occ_extrude_check_edge(kernel,edge_id,d,caller,"a boundary curve")
            end
        elseif dim==3
            throw(ArgumentError(
                "$caller: extrusion of OCC volumes is not yet supported"))
        end
        push!(inputs,(dim,id))
    end
    sw=_model_occ_sweep_setup(d,caller,kernel)
    out=Tuple{Int,Int}[]
    # Phase 2: construct per ascending dimension like upstream's
    # `_extrude` per-dim compound pass.
    # Upstream sweeps one compound: an input listed twice is swept once
    # and its results are listed again (a second sweep of the same face
    # made a coincident solid of volume -2 next to the true one).
    swept=Dict{UInt64,UnitRange{Int}}()
    side_of=Dict{UInt64,UInt64}()
    # explorer orders of the new shapes, published with them
    xp=Dict{UInt64,Vector{UInt64}}()
    for dim in (0,1,2)
        for (edim,id) in inputs
            edim==dim || continue
            if haskey(swept,id)
                append!(out,out[swept[id]]); continue
            end
            first_out=length(out)+1
            if dim==0
                top,body=_model_occ_extrude_point!(sw,kernel,id)
                push!(out,(0,top));push!(out,(1,body))
            elseif dim==1
                top,body,laterals=_model_occ_extrude_curve!(
                    sw,kernel,id,xp,caller)
                push!(out,(1,top));push!(out,(2,body))
                for tag in laterals
                    push!(out,(1,tag))
                end
            else
                top,body,laterals=_model_occ_extrude_face!(sw,kernel,id,side_of,xp,caller)
                push!(out,(2,top));push!(out,(3,body))
                for tag in laterals
                    push!(out,(2,tag))
                end
            end
            swept[id]=first_out:length(out)
        end
        dim<2 && _model_occ_sweep_next_dim!(sw,kernel)
    end
    _model_occ_sweep_publish!(kernel,sw,xp)
    params===nothing || _model_occ_sweep_transport!(
        m,kernel,sw,params,_extrude_spec_translate(d))
    return out
end

# ---------------------------------------------------------------------------
# `gmsh.model.occ.revolve` — `OCC_Internals::revolve`, `BRepPrimAPI_MakeRevol` per
# input dimension. A point sweeps a circle or an arc about the axis, a line a
# cylinder, a cone or a plane ring, any other curve a surface of revolution, exactly.
# A face sweeps a solid with the surface of every boundary curve off the axis; its
# record is that of a cylinder, a cone or a sector of one if it is just that. In a
# partial turn the profile and its turned copy close the solid; in a full turn the
# two coincide, and the profile answers as the "top". Shared points and curves sweep
# shared shapes (`rmap`, `fmap`, `vmap`, `emap`, as in the prism). A profile across
# the axis or one that stays in its own surface is refused.
# `numElements`/`heights`/`recombine` engage the same Layers transport as the
# extrusion.

# (rho,h,radial vector) of a point in the revolve frame: h is the axial
# coordinate along unit axis n, rho the distance to the axis line.
function _model_occ_revol_rh(pt,p,n)
    w=_arc_sub(pt,p);h=_dot3(w,n)
    r=_occ3_add(w,_occ3_scale(n,-h))
    return _occ_modulus(r),h,r
end

# Rotated copy of a profile vertex at the sweep end `a` (partial turns
# only — at 2·Pi the source vertex answers). An on-axis vertex rotates
# to itself, so the source id answers directly and stays shared with the
# profile edges that reference it. Deduplicated through `vmap` like the
# prism sweep's translated copies. The position takes the spec's step
# chain — not the gp_Trsf compact form — so the vertex welds bitwise
# onto the Layers emitter's closing row (the two formulas differ in the
# last ulp through the 1-cos assembly).
function _model_occ_revol_vertex!(sw,kernel,src_id,p,n,Ma,loca,spec)
    haskey(sw.vmap,src_id) && return sw.vmap[src_id]
    source=kernel.shapes[src_id]
    pt=source.geometry.point
    rho,_,_=_model_occ_revol_rh(pt,p,n)
    if rho<=_OCC_CONFUSION
        sw.vmap[src_id]=src_id
        return src_id
    end
    id=_model_occ_sweep_id!(sw,kernel)
    tag=_model_occ_sweep_tag!(sw,kernel,0)
    _model_occ_sweep_bind!(sw,0,tag,id,
        _ModelOCCShape(0,(point=_extrude_rotate_point(
                              spec.axis,spec.origin,spec.angle,pt),
                          mesh_size=something(_model_occ_vertex_size(kernel,src_id),0.0)),UInt64[]))
    sw.vmap[src_id]=id
    return id
end

# Rotated copy of a profile line edge — the revolve "top" edge at the
# sweep end (partial turns), deduplicated through `emap` like the prism
# sweep's translated tops.
function _model_occ_revol_top_edge!(sw,kernel,src_id,p,n,Ma,loca,spec,
                                    caller)
    haskey(sw.emap,src_id) && return sw.emap[src_id]
    source=kernel.shapes[src_id]
    g=source.geometry.geometry
    if g.occ===:degenerate
        pole=_model_occ_revol_vertex!(sw,kernel,first(source.children),p,n,Ma,loca,spec)
        id=_model_occ_sweep_id!(sw,kernel)
        tag=_model_occ_sweep_tag!(sw,kernel,1)
        turned=_transform_occ_surface_record(g.face,
            _affine_rotation(spec.axis,spec.origin,spec.angle,caller),caller,"the profile")
        _model_occ_sweep_bind!(sw,1,tag,id,_ModelOCCShape(1,merge(source.geometry,
            (geometry=merge(g,(face=turned,)),)),UInt64[pole,pole]))
        sw.emap[src_id]=id
        return id
    end
    spline=_model_occ_revol_spline_profile(g)
    conic=g.occ===:circle || g.occ===:ellipse
    g.occ===:line || spline || conic || throw(ArgumentError(
        "$caller: revolve of OCC curve kind $(g.occ) is not yet " *
        "supported"))
    a_id,b_id=source.children
    a=_model_occ_revol_vertex!(sw,kernel,a_id,p,n,Ma,loca,spec)
    b=_model_occ_revol_vertex!(sw,kernel,b_id,p,n,Ma,loca,spec)
    if conic
        # the rotated conic keeps its parameter: centre and frame rotate,
        # also those of the native record a center-form arc evaluates
        # first (left behind, the rotated copy traced the source arc)
        function rotated(c)
            r=merge(c,(center=_occ_xform_pnt(Ma,loca,c.center),
                       X=_occ_xform_dir(Ma,c.X),n=_occ_xform_dir(Ma,c.n)))
            return hasproperty(c,:Y) ? merge(r,(Y=_occ_xform_dir(Ma,c.Y),)) : r
        end
        rec=rotated(g)
        hasproperty(g,:native_geometry) &&
            (rec=merge(rec,(native_geometry=rotated(g.native_geometry),)))
        id=_model_occ_sweep_id!(sw,kernel)
        tag=_model_occ_sweep_tag!(sw,kernel,1)
        _model_occ_sweep_bind!(sw,1,tag,id,
            _ModelOCCShape(1,(kind=source.geometry.kind,geometry=rec),
                UInt64[a,b]))
        sw.emap[src_id]=id
        return id
    end
    if spline
        # a rotation acts on a rational curve through its poles
        curve=g.curve.curve
        poles=NTuple{3,Float64}[_occ_xform_pnt(Ma,loca,q) for q in curve.controls]
        id=_model_occ_sweep_id!(sw,kernel)
        tag=_model_occ_sweep_tag!(sw,kernel,1)
        _model_occ_sweep_bind!(sw,1,tag,id,
            _ModelOCCShape(1,merge(source.geometry,(geometry=merge(g,
                (curve=_ModelOCCNURBSCurve(g.curve.family,NURBS.NURBSCurve(
                    curve.degree,curve.knots,poles,curve.weights)),)),)),
                UInt64[a,b]))
        sw.emap[src_id]=id
        return id
    end
    if a==a_id && b==b_id
        # an edge on the revolution axis sweeps to itself: the rotated
        # wall is bounded by the profile's own edge, not by a coincident
        # copy of it
        sw.emap[src_id]=src_id
        return src_id
    end
    id=_model_occ_sweep_id!(sw,kernel)
    tag=_model_occ_sweep_tag!(sw,kernel,1)
    _model_occ_sweep_bind!(sw,1,tag,id,
        _ModelOCCShape(1,(kind=:line,geometry=
            (occ=:line,origin=_occ_xform_pnt(Ma,loca,g.origin),
             dir=_occ_xform_dir(Ma,g.dir),t0=g.t0,t1=g.t1)),
            UInt64[a,b]))
    sw.emap[src_id]=id
    return id
end

# Rim circle (full turn) or rim arc (partial turn over `[0,a]`) swept by
# a profile vertex, deduplicated through `rmap`; an on-axis vertex maps
# to the zero sentinel and is skipped by the callers (it sweeps to
# itself, not a curve). Partial arcs end at the rotated copy vertex.
function _model_occ_revol_rim!(sw,kernel,vid,p,n,a,Ma,loca,spec,caller)
    haskey(sw.rmap,vid) && return sw.rmap[vid]
    v=kernel.shapes[vid].geometry.point
    rho,h,r=_model_occ_revol_rh(v,p,n)
    if rho<=_OCC_CONFUSION
        sw.rmap[vid]=zero(UInt64)
        return zero(UInt64)
    end
    Xc,Yc=_occ_ax2_setx(n,_occ_dir(r))
    end_vid=a<_OCC_TWO_PI ?
        _model_occ_revol_vertex!(sw,kernel,vid,p,n,Ma,loca,spec) : vid
    id=_model_occ_sweep_id!(sw,kernel)
    tag=_model_occ_sweep_tag!(sw,kernel,1)
    _model_occ_sweep_bind!(sw,1,tag,id,
        _ModelOCCShape(1,(kind=:circle,
            geometry=(occ=:circle,
                      center=_occ3_add(p,_occ3_scale(n,h)),
                      n=_occ_crossed(Xc,Yc),X=Xc,Y=Yc,r=rho,
                      t0=0.0,t1=a)),UInt64[vid,end_vid]))
    sw.rmap[vid]=id
    return id
end

# Degenerate rim edge for an apex vertex (rho==0) on a cone lateral —
# the producer convention binds the collapsed meridian limit to the
# (shared) profile vertex. Partial sweeps collapse over `[0,a]`.
function _model_occ_revol_apex!(sw,kernel,vid,face_geometry,a,caller)
    id=_model_occ_sweep_id!(sw,kernel)
    tag=_model_occ_sweep_tag!(sw,kernel,1)
    _model_occ_sweep_bind!(sw,1,tag,id,
        _ModelOCCShape(1,(kind=:degenerate,
            geometry=(occ=:degenerate,t0=0.0,t1=a,
                      face=face_geometry)),UInt64[vid,vid]))
    # The degenerate collapsed rim is the on-axis vertex's swept edge — the
    # point-generatrix link applies like the rim circles' (`lmap` carries
    # vertex->edge for the revolve; the extrusion never sees it).
    sw.lmap[vid]=id
    return id
end

# lin2d origin shifted so the pcurve evaluates correctly on an edge
# whose own parameter starts at t0 (lin2d evals at absolute t).
_occ_pcurve_shift(o,d,t0)=(o[1]-d[1]*t0,o[2]-d[2]*t0)

# Pappus moments of the revolved profile polygon: over fan triangles
# from the first vertex, ∫∫ρ dA drives the volume (a·∫∫ρ dA over the
# sweep angle `a`) and the ρ-weighted axial moment ∫∫h·ρ dA drives the
# centroid's axial coordinate — for a linear function the triangle mean
# is the vertex average, and for the bilinear h·ρ the mean is
# [(Σh)(Σρ)+Σhᵢρᵢ]/12. For partial turns the centroid also rides the
# sector bisector at radius 2·sin(a/2)·∫∫ρ² dA/(a·J0) — the quadratic
# ρ² integrates exactly through the edge-midpoint rule
# A/3·Σ ρ(mᵢⱼ)² with ρ(mᵢⱼ)=(ρᵢ+ρⱼ)/2 for linear ρ. Signed terms
# cancel in the ratios; V takes |a·J0|, the profile area |ΣA2|/2.
function _model_occ_revol_profile_moments(verts,a)
    r0,h0=verts[1]
    J0=J1=J2=area2=0.0
    for i in 2:length(verts)-1
        r1,h1=verts[i];r2,h2=verts[i+1]
        A2=(r1-r0)*(h2-h0)-(r2-r0)*(h1-h0)
        sr=r0+r1+r2;sh=h0+h1+h2
        area2+=A2
        J0+=A2*sr/6
        J1+=A2*(sh*sr+r0*h0+r1*h1+r2*h2)/24
        J2+=A2*((r0+r1)^2+(r1+r2)^2+(r2+r0)^2)/24
    end
    s2,c2=_gm_sincos(a/2)
    arm=J0==0.0 ? 0.0 : 2*s2*J2/(a*J0)
    return abs(a*J0),J0==0.0 ? 0.0 : J1/J0,arm,abs(area2)/2
end

# Meridian face swept by a profile line edge: the canonical
# cylinder/cone lateral record (ascending meridian, X at the seam's
# radial direction) with the source edge reused as seam and rim
# circles (or a degenerate apex edge) per endpoint. Partial turns carry
# `angle=a` on the lateral record, trim the rim circles to arcs, and
# split the seam into the source edge at u=0 plus its rotated copy at
# u=a. `fmap` deduplicates per profile edge. Returns the swept face's
# shape id.
function _model_occ_revol_meridian!(sw,kernel,src_id,p,n,a,Ma,loca,spec,
                                    caller)
    haskey(sw.fmap,src_id) && return sw.fmap[src_id]
    g=kernel.shapes[src_id].geometry.geometry
    pa,pb=(kernel.shapes[v].geometry.point for v in kernel.shapes[src_id].children)
    ra,ha,rd_a=_model_occ_revol_rh(pa,p,n)
    rb,hb,rd_b=_model_occ_revol_rh(pb,p,n)
    # OpenCASCADE's surface starts at the line's start and v runs along the line,
    # so that of a descending line has a left-handed frame and faces the axis
    Xc,Yc=_occ_ax2_setx(n,_occ_dir(ra>_OCC_CONFUSION ? rd_a : rd_b))
    center=_occ3_add(p,_occ3_scale(n,ha));axis=hb<ha ? .-n : n
    pcurves=Dict{Int,NamedTuple}()
    geometry=abs(ra-rb)<=_OCC_CONFUSION*max(ra,rb,1.0) ?
        (occ=:cylinder,center=center,axis=axis,X=Xc,Y=Yc,radius=ra,
         height=abs(hb-ha),angle=a,pcurves=pcurves) :
        (occ=:cone,center=center,axis=axis,X=Xc,Y=Yc,r1=ra,r2=rb,
         height=abs(hb-ha),angle=a,pcurves=pcurves)
    speed=_occ_modulus(_arc_sub(pb,pa))/(g.t1-g.t0)
    return _model_occ_revol_wall!(sw,kernel,src_id,geometry,-g.t0*speed,
        speed,p,n,a,Ma,loca,spec,caller)
end

# A profile the sweep can revolve as it is: a polynomial or rational
# B-spline curve (`addSpline`, `addBSpline`, `addBezier`).
_model_occ_revol_spline_profile(g)=get(g,:occ,nothing)===:copied_curve &&
    haskey(g,:curve) && g.curve isa _ModelOCCNURBSCurve

# A closed profile sweeps one parallel shared by both ends. The wire uses
# the start rim forward and the end rim reversed, at opposite v limits.
function _model_occ_revol_rim_trace!(pcurves,tag,trace)
    previous=get(pcurves,tag,nothing)
    pcurves[tag]=previous===nothing ? (fwd=trace,rev=nothing) :
        (fwd=previous.fwd,rev=trace)
end

# Surface of revolution of a spline profile. Revolving a rational curve
# about an axis is exact as a tensor product: every pole of the profile
# sweeps the rational quadratic circle of its own radius, so the surface is
# the circle's pole ring (degree 2 in u) through each profile pole, with the
# profile's knots in v and the two weights multiplied. u is the angle, which
# `reparam` maps to the circle's rational parameter; v is the profile's own
# parameter. Edge layout and face orientation are OpenCASCADE's
# (`BRepPrimAPI_MakeRevol`): start-vertex rim, the profile at u = a, the
# end-vertex rim reversed, the profile reversed at u = 0; the normal
# Su x Sv points away from the axis where the profile runs along it.
function _model_occ_revol_spline!(sw,kernel,src_id,p,n,a,Ma,loca,spec,caller)
    haskey(sw.fmap,src_id) && return sw.fmap[src_id]
    profile=kernel.shapes[src_id].geometry.geometry.curve.curve
    vals,qs,ws,U,urep=_occ_nurbs_conic_axis(0.0,a)
    nu,nv=length(vals),length(profile.controls)
    controls=Matrix{NTuple{3,Float64}}(undef,nu,nv)
    W=Matrix{Float64}(undef,nu,nv)
    for j in 1:nv
        _,h,radial=_model_occ_revol_rh(profile.controls[j],p,n)
        on_axis=_occ3_add(p,_occ3_scale(n,h))
        side=_occ_cross(n,radial)
        for i in 1:nu
            sn,cs=_gm_sincos(vals[i])
            controls[i,j]=ntuple(k->fma(qs[i]*cs,radial[k],
                fma(qs[i]*sn,side[k],on_axis[k])),3)
            W[i,j]=ws[i]*profile.weights[j]
        end
    end
    patch=_ModelNURBSSurface(:bspline,NURBS.NURBSSurface(
        2,profile.degree,U,copy(profile.knots),controls,W))
    # Gmsh's getType names it "Surface of Revolution" (examples/boolean/
    # hyperboloid.geo), as for the conic profiles below
    geometry=(occ=:tensor_bspline,patch=patch,pcurves=Dict{Int,NamedTuple}(),
              vertex_uv=Dict{Int,NTuple{2,Float64}}(),reversed=false,
              reparam=(u=urep,v=nothing),native_type="Surface of Revolution")
    return _model_occ_revol_wall!(sw,kernel,src_id,geometry,0.0,1.0,
        p,n,a,Ma,loca,spec,caller)
end

# Bind the face that an edge sweeps about the axis: on the surface `geometry` v is
# `offset` plus `speed` times the edge's parameter. OpenCASCADE makes what the
# vertices sweep in the edge's explorer order (a rim, or for a vertex on the axis a
# degenerate edge, one per face: two cones that share an apex have two), then the
# turned copy of the edge.
function _model_occ_revol_wall!(sw,kernel,src_id,geometry,offset,speed,p,n,a,Ma,loca,
                                spec,caller)
    g=kernel.shapes[src_id].geometry.geometry
    a_id,b_id=kernel.shapes[src_id].children
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
    pcurves=geometry.pcurves
    rims=Dict{UInt64,UInt64}()
    for vid in _occ_xp_vertices(kernel,src_id)
        rho,_,_=_model_occ_revol_rh(kernel.shapes[vid].geometry.point,p,n)
        rims[vid]=rho<=_OCC_CONFUSION ?
            _model_occ_revol_apex!(sw,kernel,vid,geometry,a,caller) :
            _model_occ_revol_rim!(sw,kernel,vid,p,n,a,Ma,loca,spec,caller)
    end
    for (vid,t) in ((a_id,g.t0),(b_id,g.t1))
        _model_occ_revol_rim_trace!(pcurves,tag_of(rims[vid]),
            (lin2d=((0.0,offset+speed*t),(1.0,0.0)),))
    end
    at_start=(lin2d=((0.0,offset),(0.0,speed)),)
    at_end=(lin2d=((a,offset),(0.0,speed)),)
    rot_id=src_id
    if a==_OCC_TWO_PI
        pcurves[tag_of(src_id)]=(fwd=at_end,rev=at_start)
    else
        rot_id=_model_occ_revol_top_edge!(sw,kernel,src_id,p,n,Ma,loca,spec,caller)
        pcurves[tag_of(src_id)]=(fwd=at_start,rev=nothing)
        pcurves[tag_of(rot_id)]=(fwd=at_end,rev=nothing)
    end
    wire=_model_occ_sweep_wire(kernel,src_id,rims[a_id],rims[b_id],rot_id)
    return sw.fmap[src_id]=_model_occ_sweep_face!(sw,kernel,wire,geometry)
end

# Gmsh's getType of the face a conic sweeps
# (`GeomAdaptor_SurfaceOfRevolution::GetType`, which BRepSweep_Rotation
# canonizes by): a circle coplanar with the axis revolves to a Sphere when its
# centre lies on the axis line (within Precision::Confusion), to a Torus when
# farther from it than its radius (Gmsh 4.15.2: d=1+1e-13, r=1 is a Torus,
# the horn torus d=r is not), else to a Surface of Revolution, as an ellipse
# and every other curve does.
function _model_occ_revol_native_type(g,p,n)
    g.occ===:circle || return "Surface of Revolution"
    (abs(_dot3(g.n,n))<=_OCC_ANGULAR &&
     abs(_dot3(_arc_sub(g.center,p),g.n))<=_OCC_CONFUSION) ||
        return "Surface of Revolution"
    d,_,_=_model_occ_revol_rh(g.center,p,n)
    d<_OCC_CONFUSION && return "Sphere"
    return d>g.r ? "Torus" : "Surface of Revolution"
end

# The sphere or torus OpenCASCADE replaces the revolution of a circle by, or
# its tensor form for every other curve: the shape's kind, the record without
# pcurves and the offset from the edge's parameter to the surface's v. On the
# canonical surfaces v runs along the arc from the outward direction, so an arc
# that runs against the axis has a left-handed frame; the range starts in
# [0,2π) on a torus and lies in [-π/2,π/2] on a sphere.
function _model_occ_revol_surface(g,p,n,a,caller)
    circle=_model_occ_as_circle(g)
    if circle!==nothing && haskey(circle,:native_type)
        # addDisk's circle sweeps what Gmsh 4.15.2 types a Surface of
        # Revolution; the record is the exact sphere or torus
        kind,surface,offset=_model_occ_revol_surface(
            Base.structdiff(circle,(native_type=nothing,)),p,n,a,caller)
        return kind,merge(surface,(native_type="Surface of Revolution",)),offset
    end
    native=_model_occ_revol_native_type(g,p,n)
    native in ("Sphere","Torus") || return :tensor_bspline,
        merge(_model_occ_revol_tensor(g,p,n,a,caller),(native_type=native,)),0.0
    sphere=native=="Sphere"
    distance,height,out=_model_occ_revol_rh(g.center,p,n)
    middle=(g.t0+g.t1)/2
    sphere && ((_,_,out)=_model_occ_revol_rh(_occ_circle_point(g,middle),p,n))
    X=_occ_dir(out);Y=_occ_cross(n,X)
    axis=_dot3(_occ_cross(g.n,X),n)>0 ? n : _occ3_scale(n,-1.0)
    offset=atan(_dot3(g.X,axis),_dot3(g.X,X))
    offset-=_OCC_TWO_PI*(sphere ? round((middle+offset)/_OCC_TWO_PI) :
        floor((g.t0+offset+_OCC_PCONFUSION)/_OCC_TWO_PI))
    frame=(center=_occ3_add(p,_occ3_scale(n,height)),axis=axis,X=X,Y=Y,angle=a)
    sphere || return :torus,merge((occ=:torus,r1=distance,r2=g.r),frame),offset
    return :sphere,merge((occ=:sphere,radius=g.r,lat1=max(g.t0+offset,-π/2),
        lat2=min(g.t1+offset,π/2)),frame),offset
end

# Surface of revolution of a profile edge: the exact tensor product of each
# pole's rational circle (u, the ring's parameter, equal to the angle at its
# knots) and the edge's rational form (v). `reparam` makes u the angle and v
# the edge's own parameter, as in OpenCASCADE's `Geom_SurfaceOfRevolution`.
function _model_occ_revol_tensor(g,p,n,a,caller)
    profile,angle=_model_occ_sweep_generatrix(g,caller)
    vals,qs,ws,U,urep=_occ_nurbs_conic_axis(0.0,a)
    nu,nv=length(vals),length(profile.controls)
    controls=Matrix{NTuple{3,Float64}}(undef,nu,nv)
    W=Matrix{Float64}(undef,nu,nv)
    for j in 1:nv
        _,h,radial=_model_occ_revol_rh(profile.controls[j],p,n)
        on_axis=_occ3_add(p,_occ3_scale(n,h))
        side=_occ_cross(n,radial)
        for i in 1:nu
            sn,cs=_gm_sincos(vals[i])
            controls[i,j]=ntuple(k->fma(qs[i]*cs,radial[k],
                fma(qs[i]*sn,side[k],on_axis[k])),3)
            W[i,j]=ws[i]*profile.weights[j]
        end
    end
    patch=_ModelNURBSSurface(:bspline,NURBS.NURBSSurface(
        2,profile.degree,U,copy(profile.knots),controls,W))
    return (occ=:tensor_bspline,patch=patch,reversed=false,reparam=(u=urep,v=angle),
            vertex_uv=Dict{Int,NTuple{2,Float64}}())
end

# The face a conic edge sweeps. Wire as for the B-spline profiles: start-vertex
# rim, the rotated copy, the end-vertex rim reversed, the profile reversed; a
# full turn uses the profile on both u sides.
function _model_occ_revol_curved!(sw,kernel,src_id,p,n,a,Ma,loca,spec,caller)
    haskey(sw.fmap,src_id) && return sw.fmap[src_id]
    _,surface,offset=_model_occ_revol_surface(
        kernel.shapes[src_id].geometry.geometry,p,n,a,caller)
    return _model_occ_revol_wall!(sw,kernel,src_id,merge(surface,
        (pcurves=Dict{Int,NamedTuple}(),)),offset,1.0,p,n,a,Ma,loca,spec,caller)
end

# Annulus (or disk) plane face swept by a radial profile edge at axial
# coordinate h — two concentric circles for a full turn, one open sector
# wire for a partial turn. OpenCASCADE gives it the natural normal dθ×dE of
# the edge as stored, -sign(ρb-ρa)·n (Gmsh 4.15.2: the line r 1->4 sweeps an
# annulus facing -z, r 4->1 one facing +z; both faced +n, the plane fit's
# conic flip undoing the side asked for), its wires winding counterclockwise
# about it. Returns the face id.
function _model_occ_revol_annulus!(sw,kernel,src_id,p,n,a,Ma,loca,spec,
                                   caller)
    haskey(sw.fmap,src_id) && return sw.fmap[src_id]
    source=kernel.shapes[src_id]
    a_id,b_id=source.children
    pa=kernel.shapes[a_id].geometry.point
    pb=kernel.shapes[b_id].geometry.point
    ra,ha,rd_a=_model_occ_revol_rh(pa,p,n)
    rb,_,rd_b=_model_occ_revol_rh(pb,p,n)
    axis=rb>ra ? _occ3_scale(n,-1.0) : n
    # the rims in the line's explorer order (an end on the axis has none, a plane
    # no degenerate edge), counterclockwise about +n
    rims=Dict{UInt64,UInt64}(v=>_model_occ_revol_rim!(sw,kernel,v,p,n,a,Ma,loca,spec,caller)
        for v in _occ_xp_vertices(kernel,src_id))
    rim_a,rim_b=rims[a_id],rims[b_id]
    shape_of=id->_model_occ_sweep_shape_of(sw,kernel,id)
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
    full=a==_OCC_TWO_PI
    uses=Vector{Tuple{UInt64,Bool}}[]
    if full
        # The outer circle bounds the face, wound about its axis; a hole
        # wire keeps the same stored orientation (the children index marks
        # it, like `add_plane_surface` users).
        c_out,c_in=ra>=rb ? (rim_a,rim_b) : (rim_b,rim_a)
        flag=rb>ra
        push!(uses,Tuple{UInt64,Bool}[(c_out,flag)])
        c_in!=0 && push!(uses,Tuple{UInt64,Bool}[(c_in,flag)])
    else
        # OpenCASCADE's sector wire: the arc swept by a, the rotated edge,
        # the arc swept by b reversed, the profile edge reversed — about the
        # axis above, its signed area being a(ρa²-ρb²)/2 about +n
        rot_id=_model_occ_revol_top_edge!(
            sw,kernel,src_id,p,n,Ma,loca,spec,caller)
        wire=filter(use->first(use)!=0,_model_occ_sweep_wire(kernel,src_id,rim_a,rim_b,rot_id))
        push!(uses,circshift(wire,1-findfirst(use->first(use) in (rim_a,rim_b),wire)))
    end
    # the axis is prescribed: the rims' own +n would flip a fit facing -n
    geometry=_model_occ_plane_face_geometry(shape_of,tag_of,uses,caller;
                                            orient=axis)
    # OpenCASCADE puts the origin on the axis and u against the line's own
    # direction from there, v along the turn
    rhat=_occ_dir(ra>_OCC_CONFUSION ? rd_a : rd_b)
    geometry=_occ_plane_reframe(merge(geometry,(axis=axis,)),shape_of,tag_of,uses,
        _occ3_add(p,_occ3_scale(n,ha)),rb>ra ? .-rhat : rhat,_occ_crossed(n,rhat))
    wire_ids=UInt64[]
    for use in uses
        wire_id=_model_occ_sweep_id!(sw,kernel)
        wire_tag=_model_occ_sweep_tag!(sw,kernel,-1)
        _model_occ_sweep_bind!(sw,-1,wire_tag,wire_id,
            _ModelOCCShape(-1,(uses=use,),UInt64[u[1] for u in use]))
        push!(wire_ids,wire_id)
    end
    face_id=_model_occ_sweep_id!(sw,kernel)
    face_tag=_model_occ_sweep_tag!(sw,kernel,2)
    _model_occ_sweep_bind!(sw,2,face_tag,face_id,
        _ModelOCCShape(2,(kind=:plane,geometry=geometry),wire_ids))
    sw.fmap[src_id]=face_id
    return face_id
end

# dim-0 input: the vertex sweeps a rim circle (full turn) or rim arc
# (partial turn). Upstream emits [top vertex, swept edge]; at 2·Pi the
# top is the source vertex, at partial angles the rotated copy.
function _model_occ_revol_point!(sw,kernel,src_id,p,n,a,Ma,loca,spec,
                                 caller)
    eid=_model_occ_revol_rim!(sw,kernel,src_id,p,n,a,Ma,loca,spec,caller)
    top_vid=a<_OCC_TWO_PI ?
        _model_occ_revol_vertex!(sw,kernel,src_id,p,n,Ma,loca,spec) :
        src_id
    top_tag=_model_occ_sweep_tag_of(sw,kernel,top_vid,caller)
    return top_tag,_model_occ_sweep_tag_of(sw,kernel,eid,caller)
end

# The face that an edge sweeps, by the kind that `_model_occ_revol_check_line` gives.
function _model_occ_revol_side!(sw,kernel,edge_id,kind,p,n,a,Ma,loca,spec,caller)
    sweep! = kind===:spline ? _model_occ_revol_spline! :
        kind===:conic ? _model_occ_revol_curved! :
        kind===:annulus ? _model_occ_revol_annulus! : _model_occ_revol_meridian!
    return sweep!(sw,kernel,edge_id,p,n,a,Ma,loca,spec,caller)
end

# dim-1 input: the line sweeps a meridian lateral or an annulus/disk
# plane face; laterals are the rim curves swept by its vertices. The
# reported top edge is the source at 2·Pi, its rotated copy otherwise.
function _model_occ_revol_line!(sw,kernel,src_id,p,n,a,Ma,loca,spec,
                                kind,caller)
    a_id,b_id=kernel.shapes[src_id].children
    full=a==_OCC_TWO_PI
    face_id=_model_occ_revol_side!(sw,kernel,src_id,kind,p,n,a,Ma,loca,spec,caller)
    top_eid=full ? src_id :
        _model_occ_revol_top_edge!(sw,kernel,src_id,p,n,Ma,loca,spec,
                                   caller)
    top_tag=_model_occ_sweep_tag_of(sw,kernel,top_eid,caller)
    face_tag=_model_occ_sweep_tag_of(sw,kernel,face_id,caller)
    laterals=Int[]
    for vid in (a_id,b_id)
        eid=_model_occ_revol_rim!(sw,kernel,vid,p,n,a,Ma,loca,spec,caller)
        # Gmsh also lists the collapsed parallel of a vertex on the axis,
        # for line profiles too (a cone's line listed its rim alone); a
        # radial line's plane face has none, unless an earlier input's
        # face through the vertex made one
        eid==0 && (eid=get(sw.lmap,vid,zero(UInt64)))
        eid!=0 && push!(laterals,
            _model_occ_sweep_tag_of(sw,kernel,eid,caller))
    end
    return top_tag,face_tag,laterals
end

# `TopExp_Explorer` order of the faces of revolution, by which copies, moves,
# sewing and blends number them, as that of a prism's laterals: the edges swept
# by the vertices of the profile edge, in its own explorer order, the profile
# edge, its turned copy, as far as the face has them. The turned copy keeps the
# profile edge's order. Staged in `xp`, which the caller publishes with the shapes.
function _model_occ_revol_explorer!(xp,sw,kernel)
    for (edge,face) in sw.fmap
        own=UInt64[e for wire in sw.shapes[face].children for e in sw.shapes[wire].children]
        turned=get(sw.emap,edge,edge)
        vertices=_occ_xp_vertices(kernel,edge)
        order=UInt64[]
        for vertex in vertices
            swept=findfirst(e->e!=edge && e!=turned && first(sw.shapes[e].children)==vertex,own)
            swept===nothing || push!(order,own[swept])
        end
        xp[face]=unique!(append!(order,filter(in(own),(edge,turned))))
        turned==edge && continue
        xp[turned]=UInt64[get(sw.vmap,vertex,vertex) for vertex in vertices]
    end
    return nothing
end

# dim-2 input: a face sweeps a solid with the face of every edge off the axis and,
# short of a full turn, the turned copy of the face. In a full turn the faces of
# each wire close a shell of their own.
function _model_occ_revol_face!(xp,sw,kernel,src_id,kind,p,n,a,Ma,loca,spec,caller)
    source=kernel.shapes[src_id]
    along=_model_occ_sweeps_along(q->_occ_crossed(n,_arc_sub(q,p)),kernel,src_id,caller)
    wire_of=Dict(edge=>k for (k,wire) in enumerate(source.children)
        for (edge,_) in kernel.shapes[wire].geometry.uses)
    shells=[Tuple{UInt64,Bool}[] for _ in source.children]
    for (edge_id,left) in _model_occ_profile_edges(kernel,src_id,caller)
        _model_occ_revol_on_axis(kernel,edge_id,p,n) && continue
        # a face made here is bound facing out of this solid (Gmsh binds a
        # revolved solid's faces through it); one an earlier profile made
        # keeps its binding
        fresh=!haskey(sw.fmap,edge_id)
        side=_model_occ_revol_side!(sw,kernel,edge_id,
            _model_occ_revol_check_line(kernel,edge_id,p,n,caller),
            p,n,a,Ma,loca,spec,caller)
        fresh && _model_occ_sweep_orient!(sw,side,left==along)
        push!(shells[wire_of[edge_id]],(side,left==along))
    end
    faces=UInt64[_model_occ_revol_side!(sw,kernel,id,_model_occ_revol_check_line(kernel,id,p,n,caller),
        p,n,a,Ma,loca,spec,caller) for id in _occ_inner(kernel,src_id,1)
        if !_model_occ_revol_on_axis(kernel,id,p,n)]
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
    sides=[tag_of(side) for side in [[first(use) for shell in shells for use in shell];faces]]
    geometry=kind===:lines ? _model_occ_revol_lines_geometry(
        sw,kernel,src_id,p,n,a,caller) : (kind=:solid,)
    end_id=src_id
    if a<_OCC_TWO_PI
        end_id=_model_occ_sweep_cap!(e->_model_occ_revol_top_edge!(sw,kernel,e,p,n,Ma,loca,spec,caller),
            q->_extrude_rotate_point(spec.axis,spec.origin,spec.angle,q),
            sw,kernel,src_id,_affine_rotation(n,p,a,caller),!along,xp,caller)
        shells=[push!(reduce(vcat,shells),(src_id,along),(end_id,!along))]
    end
    solid_tag=_model_occ_sweep_solid!(sw,kernel,src_id,filter!(!isempty,shells),
        merge(geometry,_model_occ_held(faces)),caller)
    return tag_of(end_id),solid_tag,sides
end

_model_occ_revol_on_axis(kernel,edge_id,p,n)=
    kernel.shapes[edge_id].geometry.kind===:line && all(kernel.shapes[edge_id].children) do v
        first(_model_occ_revol_rh(kernel.shapes[v].geometry.point,p,n))<=_OCC_CONFUSION
    end

# The record of the solid that lines in the plane of the axis sweep: the cylinder
# or cone, or its sector, if they bound just that. Otherwise the profile's Pappus
# moments, which give the closed-form volume and the centroid's axial coordinate;
# in a partial turn the centroid lies on the sector's bisector, `arm` off the axis.
function _model_occ_revol_lines_geometry(sw,kernel,src_id,p,n,a,caller)
    full=a==_OCC_TWO_PI
    corners=Tuple{Float64,Float64}[]  # radius and height, in wire order
    ends=Tuple{Float64,Float64}[]     # height and inner radius of the plane faces
    walls=UInt64[]
    rhat=nothing
    for (edge_id,rev) in kernel.shapes[only(kernel.shapes[src_id].children)].geometry.uses
        pa,pb=(kernel.shapes[v].geometry.point for v in kernel.shapes[edge_id].children)
        ra,ha,rd_a=_model_occ_revol_rh(pa,p,n)
        rb,hb,rd_b=_model_occ_revol_rh(pb,p,n)
        push!(corners,rev ? (rb,hb) : (ra,ha))
        max(ra,rb)<=_OCC_CONFUSION && continue
        rhat===nothing && (rhat=_occ_dir(ra>=rb ? rd_a : rd_b))
        abs(hb-ha)<=_OCC_CONFUSION*_occ_modulus(_arc_sub(pb,pa)) ?
            push!(ends,((ha+hb)/2,min(ra,rb))) : push!(walls,sw.fmap[edge_id])
    end
    if length(walls)==1 && !isempty(ends) && all(e->e[2]<=_OCC_CONFUSION,ends)
        g=_model_occ_sweep_shape_of(sw,kernel,only(walls)).geometry.geometry
        start=_dot3(_arc_sub(g.center,p),n)
        stop=start+g.height*_dot3(g.axis,n)
        if length(ends)==(g.occ===:cone && min(g.r1,g.r2)<=_OCC_CONFUSION ? 1 : 2) &&
                all(e->min(abs(e[1]-start),abs(e[1]-stop))<=_OCC_CONFUSION,ends)
            axis=_occ3_scale(g.axis,g.height)
            radii=g.occ===:cylinder ? (radius=g.radius,) : (r1=g.r1,r2=g.r2)
            return full ? (kind=:solid,primitive=(occ=g.occ,record=(;
                    center=g.center,axis=axis,radii...,height=g.height))) :
                (kind=:solid,sector=(;occ=g.occ,center=g.center,axis=axis,X=g.X,Y=g.Y,
                    radii...,height=g.height,angle=a))
        end
    end
    V,h_c,arm,area=_model_occ_revol_profile_moments(corners,a)
    # V/(a·area) is the profile centroid's distance to the axis, a
    # length held against Precision::Confusion; V itself scales with
    # the cube of the profile (a 1e-3 rectangle sweeps 9.4e-9, which
    # the length tolerance refused although Gmsh 4.15.2 builds it).
    V>_OCC_CONFUSION*a*area || throw(ArgumentError(
        "$caller: revolved profile has zero swept volume (its " *
        "material lies on the revolution axis)"))
    return (kind=:solid,primitive=(occ=:revolved,record=full ?
        (point=p,axis=n,V=V,h_c=h_c) :
        (point=p,axis=n,V=V,h_c=h_c,angle=a,
         bisector=_occ_dir(_occ3_add(_occ3_scale(rhat,cos(a/2)),
             _occ3_scale(_occ_crossed(n,rhat),sin(a/2)))),arm=arm)))
end

# Side of an open circle or ellipse arc along u, a unit radial direction in
# an axial plane holding the arc: its signed distance to the axis is
# s(t)=(P(t)-p)·u = s_c + α cos t + β sin t = s_c + R cos(t-φ). Returns the
# sign of s inside the arc, 0 when the arc reaches the axis (or beyond it)
# between its ends; the ends themselves may lie on the axis.
function _model_occ_revol_conic_side(g,p,u)
    r1,r2=g.occ===:circle ? (g.r,g.r) : (g.rx,g.ry)
    sc=_dot3(_arc_sub(g.center,p),u)
    α=r1*_dot3(g.X,u); β=r2*_dot3(g.Y,u)
    s(t)=(sn_cs=_gm_sincos(t); sc+α*sn_cs[2]+β*sn_cs[1])
    sm=s((g.t0+g.t1)/2)
    abs(sm)>_OCC_CONFUSION || return 0
    σ=sm>0 ? 1 : -1
    σ*s(g.t0)>=-_OCC_CONFUSION && σ*s(g.t1)>=-_OCC_CONFUSION || return 0
    # σ·s is least where cos(t-φ)=-σ: inside the arc it must clear the axis
    t=atan(β,α)+(σ>0 ? π : 0.0)
    t=g.t0+mod(t-g.t0,_OCC_TWO_PI)
    g.t0+1e-9<t<g.t1-1e-9 && σ*sc-hypot(α,β)<=_OCC_CONFUSION && return 0
    return σ
end

# The point at the parameter middle of a curved (conic or spline) edge.
function _model_occ_revol_edge_midpoint(g)
    t=(g.t0+g.t1)/2
    g.occ===:circle && return _occ_circle_point(g,t)
    g.occ===:ellipse && return _occ_ellipse_point(g,t)
    return first(_model_occ_curve_d2(g.curve,t))
end

# Phase-1 classifier for a line input: rejects non-:line records,
# fully on-axis segments and segments whose endpoints sit in different
# axial half-planes (profile crossing or leaving the revolution's
# meridian plane). Returns :annulus for radial profiles, :meridian
# otherwise (cylinder/cone decided at build time).
function _model_occ_revol_check_line(kernel,src_id,p,n,caller)
    source=kernel.shapes[src_id]
    g=source.geometry
    if _model_occ_revol_spline_profile(g.geometry)
        # The tensor surface needs the profile off the axis except at its
        # ends, where the parallel collapses to a point.
        curve=g.geometry.curve
        t0,t1=g.geometry.t0,g.geometry.t1
        samples=16*max(1,length(curve.curve.controls)-curve.curve.degree)
        before=nothing
        for i in 1:samples-1
            point,_,_=_model_occ_curve_d2(curve,t0+(t1-t0)*i/samples)
            rho,_,radial=_model_occ_revol_rh(point,p,n)
            # on the axis, or through it since the last sample (the
            # radial direction turned over)
            rho>_OCC_CONFUSION &&
                (before===nothing || _dot3(before,radial)>0) ||
                throw(ArgumentError(
                    "$caller: cannot revolve a spline that meets the " *
                    "revolution axis between its ends"))
            before=radial
        end
        return :spline
    end
    if g.kind in (:circle,:ellipse)
        # a conic arc in an axial plane: its exact tensor surface of
        # revolution; it may end on the axis, not reach it in between
        # (the swept face then self-intersects; Gmsh 4.15.2: "Could not
        # revolve")
        geo=g.geometry
        tilt=_dot3(geo.n,n)
        height=_dot3(_arc_sub(geo.center,p),geo.n)
        meets=if abs(tilt)>1.0e-10
            # the one point of the axis in the conic's plane
            q=_occ3_add(p,_occ3_scale(n,height/tilt))
            r=_arc_sub(q,geo.center)
            rx,ry=geo.occ===:circle ? (geo.r,geo.r) : (geo.rx,geo.ry)
            t=geo.t0+mod(atan(_dot3(r,geo.Y)/ry,_dot3(r,geo.X)/rx)-geo.t0,_OCC_TWO_PI)
            geo.t0<t<geo.t1 && _occ_modulus(_arc_sub(q,(geo.occ===:circle ?
                _occ_circle_point : _occ_ellipse_point)(geo,t)))<=_OCC_CONFUSION
        else
            abs(height)<=_OCC_CONFUSION &&
                _model_occ_revol_conic_side(geo,p,_occ_dir(_occ_cross(geo.n,n)))==0
        end
        meets && throw(ArgumentError("$caller: cannot revolve a conic arc that " *
                                "meets the revolution axis between its ends"))
        return :conic
    end
    g.kind===:line || throw(ArgumentError(
        "$caller: revolution of a $(g.kind) profile is not yet " *
        "supported — only line, conic and spline curves are"))
    a_id,b_id=source.children
    pa=kernel.shapes[a_id].geometry.point
    pb=kernel.shapes[b_id].geometry.point
    ra,ha,rd_a=_model_occ_revol_rh(pa,p,n)
    rb,hb,rd_b=_model_occ_revol_rh(pb,p,n)
    len=_occ_modulus(_arc_sub(pb,pa))
    ra>_OCC_CONFUSION || rb>_OCC_CONFUSION || throw(ArgumentError(
        "$caller: cannot revolve a line lying on the revolution axis"))
    # `GeomAdaptor_SurfaceOfRevolution::GetType`: a line in the plane of the
    # axis sweeps a cone or a cylinder, any other a hyperboloid.
    if abs(_dot3(_arc_sub(pa,p),_occ_cross(_occ_dir(_arc_sub(pb,pa)),n)))>_OCC_CONFUSION
        abs(hb-ha)<=_OCC_CONFUSION*len || return :conic
        # one that only leaves the axis, or nears it, sweeps its ring once
        nearest=-_dot3(rd_a,_arc_sub(pb,pa))/len
        _OCC_CONFUSION<nearest<len-_OCC_CONFUSION && throw(ArgumentError(
            "$caller: cannot revolve a line perpendicular to the revolution " *
            "axis that passes beside it: the swept annulus overlaps itself"))
        return :annulus
    end
    ra>_OCC_CONFUSION && rb>_OCC_CONFUSION && _dot3(rd_a,rd_b)<0 &&
        throw(ArgumentError("$caller: revolve profile crosses the revolution axis"))
    return abs(hb-ha)<=_OCC_CONFUSION*len ? :annulus : :meridian
end

# The kind of solid that a face sweeps: `:lines` for a plane face in the plane of
# the axis with one wire of lines, else `:face`.
function _model_occ_revol_check_face(kernel,face_id,p,n,caller)
    face=kernel.shapes[face_id]
    g=face.geometry.geometry
    edges=[edge for (edge,_) in _model_occ_profile_edges(kernel,face_id,caller)
           if !_model_occ_revol_on_axis(kernel,edge,p,n)]
    foreach(edge->_model_occ_revol_check_line(kernel,edge,p,n,caller),edges)
    isempty(edges) && throw(ArgumentError("$caller: no edge of the profile sweeps a face"))
    radials=[radial for edge in edges for v in kernel.shapes[edge].children
        for (rho,_,radial) in (_model_occ_revol_rh(kernel.shapes[v].geometry.point,p,n),)
        if rho>_OCC_CONFUSION]
    (g.occ===:plane && abs(_dot3(g.axis,n))<=1.0e-10 &&
        all(radial->abs(_dot3(g.axis,_occ_dir(radial)))<=1.0e-10,radials)) || return :face
    # A profile in the plane of the axis lies on one side of it along the plane's
    # radial direction u: every vertex off the axis, and the inside of every curved
    # edge. Comparing only the two ends of each edge passed a quad crossing
    # the axis through two on-axis vertices (it revolved to a
    # self-intersecting pi/4) and a lens of two arcs between such vertices.
    u=_occ_dir(_occ_cross(g.axis,n))
    signs=Set(sign(_dot3(radial,u)) for radial in radials)
    for edge in edges
        eg=kernel.shapes[edge].geometry.geometry
        eg.occ===:line && continue
        push!(signs,eg.occ in (:circle,:ellipse) ? sign(_model_occ_revol_conic_side(eg,p,u)) :
            sign(_dot3(_arc_sub(_model_occ_revol_edge_midpoint(eg),p),u)))
    end
    length(signs)==1 && !(0.0 in signs) || throw(ArgumentError(
        "$caller: revolve profile crosses the revolution axis"))
    return length(face.children)==1 &&
        all(edge->kernel.shapes[edge].geometry.kind===:line,edges) ? :lines : :face
end

function _model_occ_revolve(m::GeoModel,dim_tags,x,y,z,ax,ay,az,angle;
                            num_elements=Int[],heights=Float64[],
                            recombine=false,params_override=nothing)
    caller="OCC.revolve"
    params=params_override===nothing ?
        _model_occ_sweep_mesh_params(num_elements,heights,recombine,caller) :
        params_override
    p=_finite3(x,y,z,caller)
    d=_finite3(ax,ay,az,caller)
    _occ_modulus(d)>0 || throw(ArgumentError(
        "$caller: revolution axis direction must have positive length"))
    n=_occ_dir(d)
    a=_finite_scalar(angle,caller,"angle")
    a==0.0 && throw(ArgumentError("$caller: angle must be nonzero"))
    # Revolving by -a about n is the same as a about -n.
    a<0.0 && (a=-a; n=_occ3_scale(n,-1.0))
    # BRepSweep_Revol closes a sweep within Precision::Angular of a turn
    # (Gmsh 4.15.2 revolves prevfloat(2π), 2π-1e-13 and 25*(2π/25) fully;
    # a partial turn one ulp short left coincident duplicate faces)
    abs(a-_OCC_TWO_PI)<=1e-12 && (a=_OCC_TWO_PI)
    a<=_OCC_TWO_PI || throw(ArgumentError(
        "$caller: angle magnitude must not exceed 2*Pi"))
    full=a==_OCC_TWO_PI
    # `OCC_Internals::_setExtrudedAttributes`: "Extruded meshes by
    # revolution only for angle < 2*Pi" — a full turn keeps its geometry but
    # drops the Layers attributes (OCC removes the origin edge of a closed
    # sweep), so every created entity meshes as an ordinary one.
    full && (params=nothing)
    # The sweep-end rotation — partial turns place a rotated copy of
    # every profile entity at u=a (rim arcs, rotated edges and faces);
    # at 2*Pi the copies coincide with the sources and are skipped.
    # `Ma/loca` is the gp_Trsf for records; `spec` is the Layers
    # transport's step-chain transform — vertex positions take the
    # latter so they weld bitwise onto the emitted mesh rows.
    Ma,loca=_occ_trsf_rot(p,n,a)
    spec=_extrude_spec_rotate(n,p,a,caller)
    kernel=m.occ_kernel
    # Phase 1: validate and classify every input before any bind, like
    # the prism sweep — a rejection leaves the registry untouched.
    classified=Tuple{Int,UInt64,Symbol}[]
    for entry in dim_tags
        dim=_model_occ_dimension(first(entry),caller)
        0<=dim<=3 || throw(ArgumentError(
            "$caller: Wrong input dimension in revolve"))
        tag=_model_occ_requested_tag(last(entry),caller)
        id=get(kernel.bindings,(dim,tag),nothing)
        id===nothing && throw(ArgumentError(
            "$caller: Unknown OpenCASCADE entity of dimension $dim " *
            "with tag $tag"))
        kind=if dim==0
            rho,_,_=_model_occ_revol_rh(
                kernel.shapes[id].geometry.point,p,n)
            rho>_OCC_CONFUSION || throw(ArgumentError(
                "$caller: cannot revolve a point on the revolution axis"))
            :point
        elseif dim==1
            _model_occ_revol_check_line(kernel,id,p,n,caller)
        elseif dim==2
            _model_occ_revol_check_face(kernel,id,p,n,caller)
        else
            throw(ArgumentError(
                "$caller: revolution of OCC volumes is not yet supported"))
        end
        push!(classified,(dim,id,kind))
    end
    # A full-turn strip whose last level welds onto the source row needs
    # at least three subdivisions: with two, each arc's second gap lands
    # on the same four rows as the first — coincident cells that no mesh
    # can represent. A pure point generatrix only sweeps a ring curve —
    # two arcs still tile it, but one is a degenerate self-loop. Partial
    # turns end on the rotated copy instead of welding — one layer
    # already tiles the strip.
    if params!==nothing
        need=full ? (any(dim>0 for (dim,_,_) in classified) ? 3 : 2) : 1
        sum(params.layers)<need && throw(ArgumentError(
            "$caller: a $(full ? "full-turn" : "partial") revolve " *
            "needs at least $need total numElements subdivisions"))
    end
    sw=_model_occ_sweep_setup(n,caller,kernel)
    # explorer orders of the new shapes, published with them below so a
    # refusal in a later input leaves `kernel.explorer` untouched
    xp=Dict{UInt64,Vector{UInt64}}()
    out=Tuple{Int,Int}[]
    # one compound upstream: a repeated input is swept once, listed again
    swept=Dict{UInt64,UnitRange{Int}}()
    for dim in (0,1,2)
        for (edim,id,kind) in classified
            edim==dim || continue
            if haskey(swept,id)
                append!(out,out[swept[id]]); continue
            end
            first_out=length(out)+1
            if dim==0
                top,body=_model_occ_revol_point!(
                    sw,kernel,id,p,n,a,Ma,loca,spec,caller)
                push!(out,(0,top));push!(out,(1,body))
            elseif dim==1
                top,body,laterals=_model_occ_revol_line!(
                    sw,kernel,id,p,n,a,Ma,loca,spec,kind,caller)
                push!(out,(1,top));push!(out,(2,body))
                for tag in laterals
                    push!(out,(1,tag))
                end
            else
                top,body,laterals=_model_occ_revol_face!(
                    xp,sw,kernel,id,kind,p,n,a,Ma,loca,spec,caller)
                push!(out,(2,top));push!(out,(3,body))
                for tag in laterals
                    push!(out,(2,tag))
                end
            end
            swept[id]=first_out:length(out)
        end
        _model_occ_revol_explorer!(xp,sw,kernel)
        dim<2 && _model_occ_sweep_next_dim!(sw,kernel)
    end
    _model_occ_sweep_publish!(kernel,sw,xp)
    params===nothing || _model_occ_sweep_transport!(
        m,kernel,sw,params,spec)
    return out
end

# ---------------------------------------------------------------------------
# `model.occ.addThickSections` — thicken a bound OCC surface into solids
# along its normal. Upstream gmsh 4.15.2 publishes no endpoint of this
# name (its OCC set ends at `addThruSections`/`addThickSolid`); the
# contract here follows the OCCT `BRepOffset` thickening recipe — a face
# offset copy at each listed distance bounds one *thick section*, so
# `offsets` reads as the signed section boundaries measured along the
# face normal with an implicit leading 0 at the source surface. Each of
# the `n` slabs [o_{i-1}, o_i] is the exact prism sweep of the lower
# section face along ±n̂ — the same records `_model_occ_extrude_planar!`
# certifies — and adjacent slabs share the intermediate offset face,
# wires, edges and vertices, matching the Layers-style conforming
# decomposition. The offset list must be strictly monotone so the
# sections cannot overlap or degenerate. The bounded scope mirrors the
# prism sweep's two exact profile classes: all-line boundaries (ruled
# side walls) and the single full-circle profile (compact cylinder
# wall); every other surface family rejects loudly. `tag` binds the sole
# resulting solid like upstream's `_multiBind` tag rule — it applies
# only when a single entity is produced.

# Retag a bound shape in place: upstream's `_multiBind` honors `tag`
# only for a sole result entity, which the sweep cursor already
# allocated by the time the caller knows the answer. The entity is a
# leaf (no bound parent references it), so moving its tag touches only
# the three lookup tables plus the per-dim maximum.
function _model_occ_retag_shape!(kernel,dimension,from,to,caller)
    from==to && return nothing
    id=get(kernel.bindings,(dimension,from),nothing)
    id===nothing && throw(ArgumentError(
        "$caller: OCC entity ($dimension,$from) is unbound"))
    haskey(kernel.bindings,(dimension,to)) && throw(ArgumentError(
        "$caller: OCC entity ($dimension,$to) already exists"))
    _model_occ_entity_map_unbind!(kernel.entity_maps[dimension+3],from)
    delete!(kernel.bindings,(dimension,from))
    kernel.bindings[(dimension,to)]=id
    _model_occ_entity_map_bind!(kernel.entity_maps[dimension+3],to)
    kernel.shape_tags[id]=(dimension,to)
    kernel.maxima[dimension+3]=_model_occ_highest_tag(kernel,dimension)
    kernel.changed=true
    return nothing
end

function _model_occ_thick_sections(m::GeoModel,tag,surface_tag,offsets;
                                   caller="OCC.addThickSections")
    kernel=m.occ_kernel
    requested=_model_occ_requested_tag(tag,caller)
    # A negative tag flips the face normal — the same reversed-use
    # convention `add_wire` applies to negative curve tags.
    st=_model_occ_requested_tag(surface_tag,caller)
    st==0 && throw(ArgumentError("$caller: OCC Surface[0] is invalid"))
    flip=st<0
    fid=get(kernel.bindings,(2,abs(st)),nothing)
    fid===nothing && throw(ArgumentError(
        "$caller: unknown OCC Surface[$(abs(st))]"))
    fshape=kernel.shapes[fid]
    fg=fshape.geometry
    fg.kind===:plane || throw(ArgumentError(
        "$caller: addThickSections needs a planar surface " *
        "(got kind=$(fg.kind))"))
    offs=Float64[_finite_scalar(o,caller,"offset") for o in offsets]
    isempty(offs) && throw(ArgumentError(
        "$caller: addThickSections requires at least one offset"))
    # The source surface is the implicit 0-boundary; every listed offset
    # bounds one slab, so the sequence must march strictly in one
    # direction along the normal.
    sign_of=offs[1]>0.0 ? 1.0 : offs[1]<0.0 ? -1.0 : 0.0
    sign_of==0.0 && throw(ArgumentError(
        "$caller: the first offset must be non-zero — the source " *
        "surface is the implicit zero-thickness section"))
    bounds=Vector{Float64}(undef,length(offs)+1)
    bounds[1]=0.0
    for i in eachindex(offs)
        bounds[i+1]=offs[i]
        step=bounds[i+1]-bounds[i]
        step*sign_of>0.0 || throw(ArgumentError(
            "$caller: offsets must be strictly monotone — the thick " *
            "sections would overlap or degenerate"))
    end
    # Profile admissibility — the same two classes the prism sweep
    # certifies exactly (the sweep direction below is always the face
    # normal, so the direction gates cannot fire).
    edges=0;all_lines=true
    for wid in fshape.children,
            (eid,_) in kernel.shapes[wid].geometry.uses
        edges+=1
        kernel.shapes[eid].geometry.kind===:line || (all_lines=false)
    end
    if !all_lines
        edges==1 || throw(ArgumentError(
            "$caller: addThickSections supports all-line boundaries " *
            "or a single full-circle profile only"))
        eid=only(kernel.shapes[only(fshape.children)].geometry.uses)[1]
        eg=kernel.shapes[eid].geometry.geometry
        if eg.occ===:circle || (eg.occ===:ellipse &&
                abs(eg.rx-eg.ry)<=_OCC_CONFUSION*eg.rx)
            let es=kernel.shapes[eid]
                es.children[1]==es.children[2]
            end || throw(ArgumentError(
                "$caller: addThickSections supports full-circle " *
                "profiles only"))
        else
            throw(ArgumentError(
                "$caller: addThickSections supports circular " *
                "profiles only"))
        end
    end
    # The face's canonical normal — `reversed` marks records baked with
    # the opposite intent, the same convention `_occ_surface_normal`
    # applies.
    n_eff=get(fg.geometry,:reversed,false) ? (.-fg.geometry.axis) :
                                           fg.geometry.axis
    flip && (n_eff=(.-n_eff))
    ndir=_occ_dir(n_eff)
    nsolids=length(offs)
    # Upstream `_multiBind` binds `tag` to the first entity only and
    # errors when a second entity of that dimension would share it —
    # reject before any bind so the failure stays atomic.
    requested>0 && nsolids>1 && throw(ArgumentError(
        "$caller: cannot bind $nsolids volumes to a single tag " *
        "$requested — use tag=-1 for multi-slab thickening"))
    requested>0 && haskey(kernel.bindings,(3,requested)) &&
        throw(ArgumentError(
            "$caller: OCC Volume[$requested] already exists"))
    # Each interval is the lower face swept by the signed step along
    # n̂; the previous slab's cap is the next section's source face, so
    # the intermediate offset faces stay shared entities.
    solid_tags=Int[]
    prev_tag=abs(st)
    for i in eachindex(offs)
        step=bounds[i+1]-bounds[i]
        d=_occ3_scale(ndir,step)
        seg=_model_occ_extrude(m,[(2,prev_tag)],d[1],d[2],d[3];
                               caller=caller)
        # dim-2 extrusion reports [(2,cap),(3,solid),(2,laterals…)].
        cap_tag=seg[1][2]; solid_tag=seg[2][2]
        push!(solid_tags,solid_tag)
        prev_tag=cap_tag
    end
    if requested>0 && nsolids==1
        _model_occ_retag_shape!(kernel,3,solid_tags[1],requested,caller)
        solid_tags[1]=requested
    end
    return Tuple{Int,Int}[(3,t) for t in solid_tags]
end
