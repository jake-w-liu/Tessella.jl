# `gmsh.model.occ.extrude` — `OCC_Internals::extrude`: a
# `BRepPrimAPI_MakePrism`-style translation sweep per input dimension.
# The bounded implementation covers the all-linear profiles exactly:
# points sweep to line edges, line edges to ruled parallelogram plane
# faces, and line-bounded plane faces to prism solids; a single-circle
# disk swept along its own normal reuses the compact cylinder
# publication (upstream shares the source face as the bottom cap — the
# producer builds a geometrically identical cap instead, so the source
# stays bound as an independent entity). `numElements`/`heights`/
# `recombine` engage the native Layers machinery through
# `_model_occ_sweep_transport!`, which mirrors upstream's
# `ExtrudeParams` attachment onto every created entity. Curved profiles
# other than disks, solid inputs and in-plane directions reject loudly.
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

function _model_occ_sweep_vertex!(sw::_ModelOCCSweep,kernel,src_id)
    haskey(sw.vmap,src_id) && return sw.vmap[src_id]
    source=kernel.shapes[src_id]
    point=_occ3_add(source.geometry.point,sw.d)
    id=_model_occ_sweep_id!(sw,kernel)
    tag=_model_occ_sweep_tag!(sw,kernel,0)
    _model_occ_sweep_bind!(sw,0,tag,id,
        _ModelOCCShape(0,(point=point,
                          mesh_size=source.geometry.mesh_size),UInt64[]))
    sw.vmap[src_id]=id
    return id
end

# Swept vertex edge src → src+d.
function _model_occ_sweep_lateral_edge!(sw::_ModelOCCSweep,kernel,src_id)
    haskey(sw.lmap,src_id) && return sw.lmap[src_id]
    top=_model_occ_sweep_vertex!(sw,kernel,src_id)
    a=kernel.shapes[src_id].geometry.point
    b=sw.shapes[top].geometry.point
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
    record=g.occ===:line ?
        (occ=:line,origin=_occ3_add(g.origin,sw.d),dir=g.dir,
         t0=g.t0,t1=g.t1) :
        _model_occ_translated_curve_record(g,sw.d,caller)
    _model_occ_sweep_bind!(sw,1,tag,id,
        _ModelOCCShape(1,(kind=source.geometry.kind,geometry=record),
            UInt64[a,b]))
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
    end
    throw(ArgumentError(
        "$caller: extrusion of OCC curve kind $(g.occ) is not yet supported"))
end

# The lateral face a curved profile edge sweeps along `sw.d`: the exact
# degree-(p,1) tensor patch between the edge's NURBS form and its translated
# copy (`BRepSweep_Translation` gives a surface of linear extrusion of the
# same curve, which Gmsh's getType names "Unknown"). Wire: the edge (u
# increasing), the swept edge at u = 1, the
# translated copy reversed, the swept edge at u = 0 reversed; a closed edge
# uses its one swept edge on both sides. The wall's outward direction is the
# traversal tangent times the profile normal (the material on the
# traversal's left; `material_right` for a hole wire wound like the outer
# one); the record's `reversed` flag and the shell use carry the flip, as the
# loft's tensor laterals do.
function _model_occ_extrude_curved_lateral!(sw::_ModelOCCSweep,kernel,edge_id,
                                            la,lb,top,traversal_rev,
                                            material_right,outer_normal,caller)
    uses=Tuple{UInt64,Bool}[(edge_id,false),(lb,false),(top,true),(la,true)]
    return _model_occ_extrude_curved_face!(sw,kernel,edge_id,la,lb,top,uses,caller) do du,dv
        # traversal tangent at the middle, turned where the material lies on
        # the traversal's right
        tangent=traversal_rev ? (.-du) : du
        material_right && (tangent=(.-tangent))
        _dot3(_occ_cross(du,dv),_occ_cross(tangent,outer_normal))<0
    end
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
    angle=g.curve isa _ModelOCCNURBSCurve ? nothing : g.curve.reparam
    # The part of the curve under the edge: the knots of a closed spline run
    # past both ends. The map keeps its own knots.
    s0,s1=(angle===nothing || t in angle.knots ? t : first(_occ_conic_reparam(angle,t))
           for t in (g.t0,g.t1))
    return _occ_iges_nurbs_segment(g.curve.curve,s0,s1),angle
end

# The face a curved edge sweeps, with the wire `uses`; `faces_back(du,dv)` says
# from the patch derivatives at its middle whether the face is reversed.
function _model_occ_extrude_curved_face!(faces_back,sw::_ModelOCCSweep,kernel,edge_id,
                                         la,lb,top,uses,caller)
    g=kernel.shapes[edge_id].geometry.geometry
    # `BRepSweep_Translation` gives a `Geom_SurfaceOfLinearExtrusion` against
    # the sweep: u is the edge's parameter, v runs from 0 at the edge to minus
    # the length at its copy.
    nc,angle=_model_occ_sweep_generatrix(g,caller)
    u0,u1=g.t0,g.t1;top_v=-_occ_modulus(sw.d)
    nu=length(nc.controls)
    ctrl=Matrix{NTuple{3,Float64}}(undef,nu,2)
    wts=Matrix{Float64}(undef,nu,2)
    for i in 1:nu
        p=nc.controls[i]
        ctrl[i,1]=_occ3_add(p,sw.d); ctrl[i,2]=p
        wts[i,1]=nc.weights[i]; wts[i,2]=nc.weights[i]
    end
    patch=_ModelNURBSSurface(:bspline,NURBS.NURBSSurface(nc.degree,1,
        nc.knots,Float64[top_v,top_v,0.0,0.0],ctrl,wts))
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
    pc=Dict{Int,NamedTuple}()
    pc[tag_of(edge_id)]=(fwd=(lin2d=((0.0,0.0),(1.0,0.0)),),rev=nothing)
    pc[tag_of(top)]=(fwd=(lin2d=((0.0,top_v),(1.0,0.0)),),rev=nothing)
    for (sid,u_side,reversed_use) in ((la,u0,true),(lb,u1,false))
        rec=sw.shapes[sid].geometry.geometry
        pcv=_loft_seam_pcurve(u_side,rec.t0,rec.t1,0.0,top_v)
        ent=get(pc,tag_of(sid),(fwd=nothing,rev=nothing))
        pc[tag_of(sid)]=reversed_use ? (fwd=ent.fwd,rev=pcv) :
                                       (fwd=pcv,rev=ent.rev)
    end
    a_id,b_id=kernel.shapes[edge_id].children
    ta_id,tb_id=sw.shapes[top].children
    vuv=Dict{Int,NTuple{2,Float64}}()
    for (vid,uv) in ((a_id,(u0,0.0)),(b_id,(u1,0.0)),
                     (ta_id,(u0,top_v)),(tb_id,(u1,top_v)))
        haskey(vuv,tag_of(vid)) || (vuv[tag_of(vid)]=uv)
    end
    chart=(patch=patch,reparam=angle===nothing ? nothing : (u=angle,v=nothing))
    _,du,dv=_model_nurbs_surface_d1(chart,(u0+u1)/2,top_v/2)
    reversed=faces_back(du,dv)
    wire_id=_model_occ_sweep_id!(sw,kernel)
    wire_tag=_model_occ_sweep_tag!(sw,kernel,-1)
    _model_occ_sweep_bind!(sw,-1,wire_tag,wire_id,
        _ModelOCCShape(-1,(uses=uses,),UInt64[u[1] for u in uses]))
    face_id=_model_occ_sweep_id!(sw,kernel)
    face_tag=_model_occ_sweep_tag!(sw,kernel,2)
    # Gmsh's getType: BRepSweep_Translation canonizes a circle swept along
    # its axis to a Cylinder; every other curve sweeps a surface of linear
    # extrusion, "Unknown" (an ellipse too, also addDisk's)
    native=g.occ===:circle &&
        _occ_modulus(_occ_cross(_occ_dir(sw.d),g.n))<=_OCC_ANGULAR ?
        "Cylinder" : "Unknown"
    _model_occ_sweep_bind!(sw,2,face_tag,face_id,
        _ModelOCCShape(2,(kind=:tensor_bspline,geometry=(;occ=:tensor_bspline,
            chart...,pcurves=_brep_pc_slots(pc),vertex_uv=vuv,reversed=reversed,
            native_type=native,ruled_bounds=native=="Cylinder")),
            UInt64[wire_id]))
    sw.smap[face_id]=edge_id
    return face_id,face_tag,reversed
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
    tv==unique(sw.shapes[top].children) || (xp[top]=tv)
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

# dim-1 input: the face sharing the source edge as its bottom boundary (a
# parallelogram under a line), the translated copy as top, and two swept
# lateral edges. Reports (top edge, face, laterals) in profile order.
function _model_occ_extrude_curve!(sw::_ModelOCCSweep,kernel,src_id,xp,caller)
    source=kernel.shapes[src_id]
    a_id,b_id=source.children
    # tag order of the swept face's new edges is OCC's exploration order:
    # the two swept-vertex edges, then the translated copy (a line swept
    # from Curve 1 has laterals 2 and 3 and top 4)
    top=_model_occ_sweep_prism_order!(sw,kernel,src_id,caller)
    la=_model_occ_sweep_lateral_edge!(sw,kernel,a_id)
    lb=_model_occ_sweep_lateral_edge!(sw,kernel,b_id)
    # OpenCASCADE's face of the swept line faces d×dE of the line as stored,
    # its wire [lateral at a, top, lateral at b reversed, the line reversed]
    # (Gmsh 4.15.2: a +x line swept by +z faces +y, boundary [2,4,-3,-1]; the
    # face faced dE×d)
    uses=Tuple{UInt64,Bool}[(la,false),(top,false),
                           (lb,true),(src_id,true)]
    if source.geometry.kind!==:line
        # the patch of a curve runs along it and then along d: d×dE is its back
        face_id,face_tag,_=_model_occ_extrude_curved_face!(Returns(false),sw,kernel,
            src_id,la,lb,top,uses,caller)
        _model_occ_sweep_prism_explorer!(xp,sw,kernel,face_id,src_id,top)
        return sw.tags[top],face_tag,[sw.tags[la],sw.tags[lb]]
    end
    shape_of=id->_model_occ_sweep_shape_of(sw,kernel,id)
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
    geometry=_model_occ_plane_face_geometry(shape_of,tag_of,[uses],caller)
    wire_id=_model_occ_sweep_id!(sw,kernel)
    wire_tag=_model_occ_sweep_tag!(sw,kernel,-1)
    _model_occ_sweep_bind!(sw,-1,wire_tag,wire_id,
        _ModelOCCShape(-1,(uses=uses,),UInt64[u[1] for u in uses]))
    face_id=_model_occ_sweep_id!(sw,kernel)
    face_tag=_model_occ_sweep_tag!(sw,kernel,2)
    _model_occ_sweep_bind!(sw,2,face_tag,face_id,
        _ModelOCCShape(2,(kind=:plane,geometry=geometry),
                       UInt64[wire_id]))
    sw.smap[face_id]=src_id
    _model_occ_sweep_prism_explorer!(xp,sw,kernel,face_id,src_id,top)
    return sw.tags[top],face_tag,[sw.tags[la],sw.tags[lb]]
end

# Single-circle disk swept along its normal → the compact cylinder
# publication. Upstream shares the source face as the bottom cap; here
# the shell reuses it directly and the lateral wire reuses the source
# circle — the native Layers machinery's bitwise row welding then makes
# the swept strip close on the source entities' own cells (the seam
# runs through the profile's vertex, the rims grade at the source's
# phase). `sw` records carry the mesh-transport links.
function _model_occ_extrude_disk!(m::GeoModel,kernel,sw,face_id,d,xp,caller)
    face=kernel.shapes[face_id]
    wire=kernel.shapes[only(face.children)]
    edge_id=only(wire.geometry.uses)[1]
    g=kernel.shapes[edge_id].geometry.geometry
    # Phase 1 already certified the full-circle, axis-aligned profile.
    radius=g.occ===:circle ? g.r : g.rx
    h=_occ_modulus(d);nd=_occ_dir(d)
    src_vid=kernel.shapes[edge_id].children[1]
    src_vtx=kernel.shapes[src_vid].geometry.point
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
    src_tag=tag_of(face_id);circle_tag=tag_of(edge_id)
    vtx_tag=tag_of(src_vid)
    # `flips` marks an anti-normal sweep: the profile circle's parameter
    # runs backward around +d̂, so wire flags and pcurve legs mirror.
    flips=_dot3(nd,g.n)<0
    Xf,Yf=_occ_ax2_setx(nd,g.X)
    # The lateral u is the profile's parameter t (2π-t when anti-normal).
    # A closed profile circle can start off zero (add_circle(-π,π) runs
    # π..3π, its vertex at t=π), so the seam sits at the domain ends and
    # the top circle keeps the profile's range rather than 0..2π.
    u0,u1=flips ? (_OCC_TWO_PI-g.t1,_OCC_TWO_PI-g.t0) : (g.t0,g.t1)
    top_vtx=_occ3_add(src_vtx,d)
    top_vid=_model_occ_sweep_id!(sw,kernel)
    tv_tag=_model_occ_sweep_tag!(sw,kernel,0)
    _model_occ_sweep_bind!(sw,0,tv_tag,top_vid,
        _ModelOCCShape(0,(point=top_vtx,mesh_size=
            kernel.shapes[src_vid].geometry.mesh_size),UInt64[]))
    rim_id=_model_occ_sweep_id!(sw,kernel)
    # OCC explores the lateral face's swept-vertex edge before the
    # translated circle: a disk's prism has seam 2 and top circle 3
    seam_tag=_model_occ_sweep_tag!(sw,kernel,1)
    rim_tag=_model_occ_sweep_tag!(sw,kernel,1)
    # addDisk bounds its disk by an ellipse of equal radii: Gmsh 4.15.2 types
    # the prism's top curve Ellipse and its lateral Unknown (a surface of
    # linear extrusion); the records stay the exact circle and cylinder
    ellipse=g.occ===:ellipse
    rim_geometry=(occ=:circle,center=_occ3_add(g.center,d),n=nd,
                  X=Xf,Y=Yf,r=radius,t0=u0,t1=u1)
    ellipse && (rim_geometry=merge(rim_geometry,(native_type="Ellipse",)))
    _model_occ_sweep_bind!(sw,1,rim_tag,rim_id,
        _ModelOCCShape(1,(kind=:circle,geometry=rim_geometry),
            UInt64[top_vid,top_vid]))
    seam_id=_model_occ_sweep_id!(sw,kernel)
    _model_occ_sweep_bind!(sw,1,seam_tag,seam_id,
        _ModelOCCShape(1,(kind=:line,
            geometry=(occ=:line,origin=src_vtx,dir=nd,t0=0.0,t1=h)),
            UInt64[src_vid,top_vid]))
    lat_pc=Dict{Int,NamedTuple}(
        rim_tag=>(fwd=(lin2d=((0.0,h),(1.0,0.0)),),rev=nothing),
        seam_tag=>(fwd=(lin2d=((u1,0.0),(0.0,1.0)),),
                   rev=(lin2d=((u0,0.0),(0.0,1.0)),)))
    lat_pc[circle_tag]=flips ?
        (fwd=(lin2d=((_OCC_TWO_PI,0.0),(-1.0,0.0)),),rev=nothing) :
        (fwd=(lin2d=((0.0,0.0),(1.0,0.0)),),rev=nothing)
    lwire_id=_model_occ_sweep_id!(sw,kernel)
    lwire_tag=_model_occ_sweep_tag!(sw,kernel,-1)
    _model_occ_sweep_bind!(sw,-1,lwire_tag,lwire_id,
        _ModelOCCShape(-1,(uses=Tuple{UInt64,Bool}[(rim_id,true),
            (seam_id,true),(edge_id,flips),(seam_id,false)],),
            UInt64[rim_id,seam_id,edge_id,seam_id]))
    lat_id=_model_occ_sweep_id!(sw,kernel)
    lat_tag=_model_occ_sweep_tag!(sw,kernel,2)
    lat_geometry=(occ=:cylinder,center=g.center,axis=nd,X=Xf,Y=Yf,
                  radius=radius,height=h,pcurves=lat_pc)
    ellipse && (lat_geometry=merge(lat_geometry,(native_type="Unknown",)))
    _model_occ_sweep_bind!(sw,2,lat_tag,lat_id,
        _ModelOCCShape(2,(kind=:cylinder,geometry=lat_geometry),
            UInt64[lwire_id]))
    top_center=_occ3_add(g.center,d)
    twire_id=_model_occ_sweep_id!(sw,kernel)
    twire_tag=_model_occ_sweep_tag!(sw,kernel,-1)
    _model_occ_sweep_bind!(sw,-1,twire_tag,twire_id,
        _ModelOCCShape(-1,(uses=Tuple{UInt64,Bool}[(rim_id,false)],),
                       UInt64[rim_id]))
    top_pc=Dict{Int,NamedTuple}(
        rim_tag=>(fwd=(circ2d=((0.0,0.0),(1.0,0.0),radius),),rev=nothing))
    cap_id=_model_occ_sweep_id!(sw,kernel)
    cap_tag=_model_occ_sweep_tag!(sw,kernel,2)
    _model_occ_sweep_bind!(sw,2,cap_tag,cap_id,
        _ModelOCCShape(2,(kind=:plane,
            geometry=(occ=:plane,center=top_center,axis=nd,X=Xf,Y=Yf,
                      reversed=false,pcurves=top_pc,
                      uvb=_model_occ_prim_uvb(top_pc,
                          Dict(rim_tag=>(u0,u1))))),
            UInt64[twire_id]))
    shell_id=_model_occ_sweep_id!(sw,kernel)
    shell_tag=_model_occ_sweep_tag!(sw,kernel,-2)
    src_axis=face.geometry.geometry.axis
    _model_occ_sweep_bind!(sw,-2,shell_tag,shell_id,
        _ModelOCCShape(-2,(uses=Tuple{UInt64,Bool}[(lat_id,false),
            (face_id,_dot3(src_axis,d)>0),(cap_id,false)],),
            UInt64[lat_id,face_id,cap_id]))
    solid_id=_model_occ_sweep_id!(sw,kernel)
    solid_tag=_model_occ_sweep_tag!(sw,kernel,3)
    _model_occ_sweep_bind!(sw,3,solid_tag,solid_id,
        _ModelOCCShape(3,(kind=:solid,
            primitive=(occ=:cylinder,
                record=(center=g.center,axis=d,radius=radius,height=h))),
            UInt64[shell_id]))
    # its lateral explores the seam, the profile circle, the top circle
    xp[lat_id]=UInt64[seam_id,edge_id,rim_id]
    push!(sw.links,(1,rim_tag,(1,flips ? -circle_tag : circle_tag)))
    push!(sw.links,(1,seam_tag,(0,vtx_tag)))
    push!(sw.links,(2,lat_tag,(1,circle_tag)))
    push!(sw.links,(2,cap_tag,(2,src_tag)))
    push!(sw.links,(3,solid_tag,(2,src_tag)))
    return cap_tag,solid_tag,[lat_tag]
end

# dim-2 input: all-line plane faces sweep to a prism — translated caps,
# one ruled lateral per wire edge, one exterior shell (hole laterals
# join the same shell since the swept void is open at the caps). Each
# new face record bakes its intended outward normal into `reversed`
# like `add_box`, so the shell enumerates all-forward uses except the
# shared source cap. `lateral_of` maps a profile edge to the lateral face it
# swept in this call, for profiles sharing it.
function _model_occ_extrude_planar!(sw::_ModelOCCSweep,kernel,src_id,
                                    lateral_of,xp,caller)
    source=kernel.shapes[src_id]
    g=source.geometry.geometry
    # Solid consumers read `σ·axis` from the shell use flag, so the
    # source cap's outward flip keys on the raw stored axis.
    src_normal=g.axis
    shape_of=id->_model_occ_sweep_shape_of(sw,kernel,id)
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
    function wire_normal(wire_id)
        axis=_model_occ_wire_axis(_model_occ_wire_samples(
            shape_of,kernel.shapes[wire_id].geometry.uses,caller))
        axis===nothing && throw(ArgumentError(
            "$caller: face boundary has no consistent normal"))
        return axis
    end
    outer_normal=wire_normal(first(source.children))
    laterals=Tuple{UInt64,Int}[]
    curved_rev=Dict{UInt64,Bool}()
    # each edge's use flag and side of the material
    use_of=Dict{UInt64,Tuple{Bool,Bool}}()
    for (windex,wire_id) in enumerate(source.children)
        wire=kernel.shapes[wire_id]
        # The material lies left of the outer wire's traversal about its
        # normal, and left of a hole wire's when the hole winds against it
        # (OpenCASCADE's orientation, which occ.cut leaves); a hole wound
        # like the outer wire (add_plane_surface stores them so) has it on
        # the right. Every hole was taken for the latter, which turned the
        # walls of a cut face's hole into the material (a 4x4 square less a
        # 2x2 hole swept by 1 measured 17.33, Gmsh 4.15.2: 12).
        material_right=windex>1 && _dot3(wire_normal(wire_id),outer_normal)>0
        for (edge_id,rev) in wire.geometry.uses
            use_of[edge_id]=(rev,material_right)
        end
    end
    # OpenCASCADE builds and Gmsh numbers the laterals in the profile's
    # explorer order (a box face lists its edges against its wire): sweeping
    # box face 1 by -x put Surface 8 at z=0, Gmsh's at z=1
    for edge_id in _occ_xp_edges(kernel,src_id)
        rev,material_right=use_of[edge_id]
        a_id,b_id=kernel.shapes[edge_id].children
        a=kernel.shapes[a_id].geometry.point
        b=kernel.shapes[b_id].geometry.point
        tangent=_arc_sub(b,a)
        # per lateral face, OCC's exploration order: the swept-vertex
        # edges, then the translated copy
        top=_model_occ_sweep_prism_order!(sw,kernel,edge_id,caller)
        la=_model_occ_sweep_lateral_edge!(sw,kernel,a_id)
        lb=_model_occ_sweep_lateral_edge!(sw,kernel,b_id)
        # An edge two input faces share sweeps one lateral face (one
        # compound, as upstream): the second solid uses it reversed. (A
        # scan of `smap` per edge made the call quadratic in the faces.)
        shared=get(lateral_of,edge_id,nothing)
        if shared!==nothing
            srec=sw.shapes[shared].geometry.geometry
            first_rev=srec.occ===:tensor_bspline ? srec.reversed : false
            push!(laterals,(shared,sw.tags[shared]))
            curved_rev[shared]=!first_rev
            continue
        end
        if kernel.shapes[edge_id].geometry.kind!==:line
            lface_id,lface_tag,lrev=_model_occ_extrude_curved_lateral!(
                sw,kernel,edge_id,la,lb,top,rev,material_right,
                outer_normal,caller)
            lateral_of[edge_id]=lface_id
            _model_occ_sweep_prism_explorer!(xp,sw,kernel,lface_id,
                                             edge_id,top)
            push!(laterals,(lface_id,lface_tag))
            curved_rev[lface_id]=lrev
            continue
        end
        # The quad traversal is built on the wire's traversal flag,
        # opposite where the material lies on its right, so its Newell
        # lands on the wall's outward side directly — `axis` carries the
        # effective normal for every solid consumer.
        f=material_right ? !rev : rev
        luses=f ? Tuple{UInt64,Bool}[(edge_id,true),(la,false),
                                     (top,false),(lb,true)] :
                  Tuple{UInt64,Bool}[(edge_id,false),(lb,false),
                                     (top,true),(la,true)]
        lgeo=_model_occ_plane_face_geometry(
            shape_of,tag_of,[luses],caller)
        udir=_occ_dir(f ? _arc_sub(a,b) : tangent)
        # The wall's outward normal is perpendicular to the edge and to
        # the sweep, on the profile-outward side; it is the in-plane
        # edge normal only for a sweep along the profile normal (an
        # oblique prism was rejected as "inconsistent winding").
        wall=_occ_crossed(udir,sw.d)
        intended=_dot3(wall,_occ_crossed(udir,outer_normal))<0 ?
            _occ3_scale(wall,-1.0) : wall
        # The traversal's own Newell is û_f×d̂ — it lands on the
        # intended side only when d̂ agrees with the profile normal;
        # the mirror traversal corrects the anti-normal sweep.
        if _dot3(lgeo.axis,intended)<0
            luses=Tuple{UInt64,Bool}[(e,!r) for (e,r) in
                Iterators.reverse(luses)]
            lgeo=_model_occ_plane_face_geometry(
                shape_of,tag_of,[luses],caller)
        end
        _dot3(lgeo.axis,intended)>0.999 || throw(ArgumentError(
            "$caller: internal lateral face winding is inconsistent"))
        lwire_id=_model_occ_sweep_id!(sw,kernel)
        lwire_tag=_model_occ_sweep_tag!(sw,kernel,-1)
        _model_occ_sweep_bind!(sw,-1,lwire_tag,lwire_id,
            _ModelOCCShape(-1,(uses=luses,),
                          UInt64[u[1] for u in luses]))
        lface_id=_model_occ_sweep_id!(sw,kernel)
        lface_tag=_model_occ_sweep_tag!(sw,kernel,2)
        _model_occ_sweep_bind!(sw,2,lface_tag,lface_id,
            _ModelOCCShape(2,(kind=:plane,geometry=lgeo),
                          UInt64[lwire_id]))
        sw.smap[lface_id]=edge_id
        lateral_of[edge_id]=lface_id
        _model_occ_sweep_prism_explorer!(xp,sw,kernel,lface_id,edge_id,top)
        push!(laterals,(lface_id,lface_tag))
    end
    # the cap is the translated profile, wire by wire
    cap_uses=Vector{Tuple{UInt64,Bool}}[
        Tuple{UInt64,Bool}[(sw.emap[e],r) for (e,r) in
                           kernel.shapes[w].geometry.uses]
        for w in source.children]
    # When the sweep runs against the profile normal the translated cap
    # must wind opposite so its Newell — hence `axis` — points along d̂.
    # A conic-bounded profile keeps its conics' axis whatever the winding,
    # so the cap's normal is prescribed rather than fitted: rewound, it
    # pointed into the solid (a rounded 3x2 rectangle swept by -1 measured
    # 1.928 instead of 5.785).
    cap_geometry=_model_occ_plane_face_geometry(
        shape_of,tag_of,cap_uses,caller;orient=sw.d)
    if _dot3(cap_geometry.axis,sw.d)<0
        cap_uses=[Tuple{UInt64,Bool}[(e,!r) for (e,r) in
                    Iterators.reverse(cap)] for cap in cap_uses]
        cap_geometry=_model_occ_plane_face_geometry(
            shape_of,tag_of,cap_uses,caller;orient=sw.d)
    end
    cap_wire_ids=UInt64[]
    for cap in cap_uses
        wire_id=_model_occ_sweep_id!(sw,kernel)
        wire_tag=_model_occ_sweep_tag!(sw,kernel,-1)
        _model_occ_sweep_bind!(sw,-1,wire_tag,wire_id,
            _ModelOCCShape(-1,(uses=cap,),UInt64[u[1] for u in cap]))
        push!(cap_wire_ids,wire_id)
    end
    cap_id=_model_occ_sweep_id!(sw,kernel)
    cap_tag=_model_occ_sweep_tag!(sw,kernel,2)
    _model_occ_sweep_bind!(sw,2,cap_tag,cap_id,
        _ModelOCCShape(2,(kind=:plane,geometry=cap_geometry),
                       cap_wire_ids))
    # the translated profile explores its edges as the profile does
    xp[cap_id]=UInt64[sw.emap[e] for e in _occ_xp_edges(kernel,src_id)]
    # shell order as the prism's: laterals, the profile, the cap
    shell_uses=Tuple{UInt64,Bool}[(fid,get(curved_rev,fid,false))
                                  for (fid,_) in laterals]
    push!(shell_uses,(src_id,_dot3(src_normal,sw.d)>0))
    push!(shell_uses,(cap_id,false))
    shell_id=_model_occ_sweep_id!(sw,kernel)
    shell_tag=_model_occ_sweep_tag!(sw,kernel,-2)
    _model_occ_sweep_bind!(sw,-2,shell_tag,shell_id,
        _ModelOCCShape(-2,(uses=shell_uses,),
                      UInt64[u[1] for u in shell_uses]))
    solid_id=_model_occ_sweep_id!(sw,kernel)
    solid_tag=_model_occ_sweep_tag!(sw,kernel,3)
    _model_occ_sweep_bind!(sw,3,solid_tag,solid_id,
        _ModelOCCShape(3,(kind=:solid,),UInt64[shell_id]))
    src_tag=tag_of(src_id)
    push!(sw.links,(2,cap_tag,(2,src_tag)))
    push!(sw.links,(3,solid_tag,(2,src_tag)))
    return cap_tag,solid_tag,[tag for (_,tag) in laterals]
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
    classified=Tuple{Int,UInt64,Symbol}[]
    for entry in dim_tags
        dim=_model_occ_dimension(first(entry),caller)
        0<=dim<=3 || throw(ArgumentError(
            "$caller: Wrong input dimension in extrusion"))
        tag=_model_occ_requested_tag(last(entry),caller)
        id=get(kernel.bindings,(dim,tag),nothing)
        id===nothing && throw(ArgumentError(
            "$caller: Unknown OpenCASCADE entity of dimension $dim " *
            "with tag $tag"))
        kind=if dim==0
            :point
        elseif dim==1
            g=kernel.shapes[id].geometry
            if g.kind===:line
                a_id,b_id=kernel.shapes[id].children
                tangent=_arc_sub(
                    kernel.shapes[b_id].geometry.point,
                    kernel.shapes[a_id].geometry.point)
                cross=_occ_cross(tangent,d)
                _occ_modulus(cross)>_OCC_CONFUSION*_occ_modulus(tangent)*
                    _occ_modulus(d) || throw(ArgumentError(
                    "$caller: extrusion direction is parallel to the curve"))
            elseif g.geometry.occ in (:circle,:ellipse)
                abs(_dot3(g.geometry.n,d))>_OCC_CONFUSION*_occ_modulus(d) || throw(
                    ArgumentError("$caller: extrusion of a circle or an ellipse " *
                                  "within its own plane is not yet supported"))
            end
            :curve
        elseif dim==2
            g=kernel.shapes[id].geometry
            g.kind===:plane || throw(ArgumentError(
                "$caller: extrusion of OCC surface kind $(g.kind) is " *
                "not yet supported"))
            all_lines=true;edges=0
            for wire_id in kernel.shapes[id].children
                for (edge_id,_) in
                    kernel.shapes[wire_id].geometry.uses
                    edges+=1
                    eshape=kernel.shapes[edge_id]
                    if eshape.geometry.kind===:line
                        a_id,b_id=eshape.children
                        tangent=_arc_sub(
                            kernel.shapes[b_id].geometry.point,
                            kernel.shapes[a_id].geometry.point)
                        cross=_occ_cross(tangent,d)
                        _occ_modulus(cross)>_OCC_CONFUSION*
                            _occ_modulus(tangent)*_occ_modulus(d) ||
                            throw(ArgumentError(
                            "$caller: extrusion direction is " *
                            "parallel to a boundary curve"))
                    else
                        all_lines=false
                    end
                end
            end
            abs(_dot3(g.geometry.axis,d))>
                _OCC_CONFUSION*_occ_modulus(d) || throw(
                ArgumentError(
                "$caller: extrusion direction is coplanar with " *
                "the surface"))
            if all_lines
                :planar
            elseif edges==1
                eid=only(kernel.shapes[only(
                    kernel.shapes[id].children)].geometry.uses)[1]
                eg=kernel.shapes[eid].geometry.geometry
                if eg.occ===:circle ||
                        (eg.occ===:ellipse &&
                         abs(eg.rx-eg.ry)<=_OCC_CONFUSION*eg.rx)
                    # a closed edge (one vertex) is the full turn, also
                    # when it starts off zero with a span of 2π-ulp
                    let es=kernel.shapes[eid]
                        es.children[1]==es.children[2]
                    end || throw(ArgumentError(
                        "$caller: extrusion of partial-circle " *
                        "profiles is not yet supported"))
                    # an oblique sweep of a disk is the general prism
                    _occ_modulus(_occ_cross(d,eg.n))<
                        _OCC_CONFUSION*_occ_modulus(d) ? :disk : :planar
                else
                    :planar
                end
            else
                :planar
            end
        else
            throw(ArgumentError(
                "$caller: extrusion of OCC volumes is not yet supported"))
        end
        kind===:unsupported && throw(ArgumentError(
            "$caller: extrusion of this OCC entity is not yet supported"))
        push!(classified,(dim,id,kind))
    end
    sw=_model_occ_sweep_setup(d,caller,kernel)
    out=Tuple{Int,Int}[]
    # Phase 2: construct per ascending dimension like upstream's
    # `_extrude` per-dim compound pass.
    # Upstream sweeps one compound: an input listed twice is swept once
    # and its results are listed again (a second sweep of the same face
    # made a coincident solid of volume -2 next to the true one).
    swept=Dict{UInt64,UnitRange{Int}}()
    lateral_of=Dict{UInt64,UInt64}()
    # explorer orders of the new shapes, published with them
    xp=Dict{UInt64,Vector{UInt64}}()
    for dim in (0,1,2)
        for (edim,id,kind) in classified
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
                top,body,laterals=kind===:disk ?
                    _model_occ_extrude_disk!(m,kernel,sw,id,d,xp,caller) :
                    _model_occ_extrude_planar!(sw,kernel,id,lateral_of,xp,
                                               caller)
                push!(out,(2,top));push!(out,(3,body))
                for tag in laterals
                    push!(out,(2,tag))
                end
            end
            swept[id]=first_out:length(out)
        end
        dim<2 && _model_occ_sweep_next_dim!(sw,kernel)
    end
    for (dimension,tag,id,_) in sw.pending
        _model_occ_bind_shape!(kernel,dimension,tag,id,sw.shapes[id])
    end
    merge!(kernel.explorer,xp)
    isempty(sw.pending) ||
        (kernel.next_shape=max(kernel.next_shape,sw.next_id))
    params===nothing || _model_occ_sweep_transport!(
        m,kernel,sw,params,_extrude_spec_translate(d))
    return out
end

# ---------------------------------------------------------------------------
# `gmsh.model.occ.revolve` — `OCC_Internals::revolve`: a
# `BRepPrimAPI_MakeRevol`-style rotational sweep per input dimension.
# The bounded implementation covers sweeps of axial-plane profiles
# exactly: points sweep to rim circles (arcs on partial turns), line
# edges to cylinder/cone laterals or annulus/disk plane faces,
# single-wire all-line plane faces to revolved solids (cylinder/cone
# compact encodings when the profile produces a primitive, `sector`
# records on partial turns), and a full-circle disk pierced by the
# axis to the compact torus publication (a torus segment with two
# meridian disk caps on partial turns). At 2·Pi the rotated "top"
# coincides with the profile — the source entity answers as `top` and
# both meridian legs reuse the source edge; at partial angles the top
# is the rotated copy and the two walls are the source face and its
# rotated image. Non-axial-plane profiles, axis-crossing profiles,
# curved profiles other than disks, solid inputs and multi-wire faces
# reject loudly. `numElements`/`heights`/`recombine` engage the same
# native Layers transport as the extrusion. Rim curves, meridian
# faces, rotated copies and degenerate apex edges deduplicate across
# shared profile entities through `rmap`/`fmap`/`vmap`/`emap` like the
# prism sweep's maps.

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
                          mesh_size=source.geometry.mesh_size),UInt64[]))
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

# Tag order of the edges a profile edge's swept face introduces is OCC's
# exploration order: the arcs swept by its start and end vertex, then (on a
# partial turn) the rotated copy — a rectangle's quarter turn has arcs 5 and
# 6 and rotated edge 7 on its first wall. Every producer below is memoized,
# so touching them in that order fixes the tags.
function _model_occ_revol_edge_order!(sw,kernel,edge_id,p,n,a,Ma,loca,spec,
                                      caller)
    # A vertex on the axis sweeps a degenerate edge, in its place in that
    # order (shell_sewing.geo's cone: degenerate 104 then circle 105), one
    # per face (two cones sharing an apex have two, Gmsh 4.15.2 numbering
    # each before its rim) — unless the edge is radial and its swept face a
    # plane, which has none, or the edge lies on the axis and sweeps nothing
    # (revolving box face 1 left Curves 13 and 14 unused). The vertices go in
    # the edge's explorer order.
    ch=kernel.shapes[edge_id].children
    radial=false
    if kernel.shapes[edge_id].geometry.kind===:line && length(ch)==2
        pa=kernel.shapes[ch[1]].geometry.point
        pb=kernel.shapes[ch[2]].geometry.point
        radial=abs(_model_occ_revol_rh(pa,p,n)[2]-
                   _model_occ_revol_rh(pb,p,n)[2])<=
            _OCC_CONFUSION*max(1.0,_occ_modulus(_arc_sub(pb,pa)))
    end
    on_axis=all(v->first(_model_occ_revol_rh(
        kernel.shapes[v].geometry.point,p,n))<=_OCC_CONFUSION,ch)
    fresh=!haskey(sw.fmap,edge_id)
    for vid in _occ_xp_vertices(kernel,edge_id)
        id=_model_occ_revol_rim!(sw,kernel,vid,p,n,a,Ma,loca,spec,caller)
        if id==0 && !radial && !on_axis && fresh
            # reserve the degenerate edge's tag; `_model_occ_revol_apex!`
            # binds it
            rid=_model_occ_sweep_id!(sw,kernel)
            sw.tags[rid]=_model_occ_sweep_tag!(sw,kernel,1)
            sw.lmap[vid]=rid
        end
    end
    a==_OCC_TWO_PI || _model_occ_revol_top_edge!(
        sw,kernel,edge_id,p,n,Ma,loca,spec,caller)
    return nothing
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
    # a tag reserved in OCC's edge order (`_model_occ_revol_edge_order!`)
    rid=get(sw.lmap,vid,zero(UInt64))
    if rid!=0 && !haskey(sw.shapes,rid) && haskey(sw.tags,rid)
        id=rid; tag=sw.tags[rid]
    else
        id=_model_occ_sweep_id!(sw,kernel)
        tag=_model_occ_sweep_tag!(sw,kernel,1)
    end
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
    source=kernel.shapes[src_id]
    g=source.geometry.geometry
    a_id,b_id=source.children
    pa=kernel.shapes[a_id].geometry.point
    pb=kernel.shapes[b_id].geometry.point
    ra,ha,rd_a=_model_occ_revol_rh(pa,p,n)
    rb,hb,rd_b=_model_occ_revol_rh(pb,p,n)
    len=_occ_modulus(_arc_sub(pb,pa))
    rhat=_occ_dir(ra>=rb ? rd_a : rd_b)
    lo_vid,hi_vid=ha<=hb ? (a_id,b_id) : (b_id,a_id)
    rho_lo,rho_hi=ha<=hb ? (ra,rb) : (rb,ra)
    h_lo=min(ha,hb);span=abs(hb-ha)
    Xc,Yc=_occ_ax2_setx(n,rhat)
    cen=_occ3_add(p,_occ3_scale(n,h_lo))
    cylinder=abs(rho_hi-rho_lo)<=_OCC_CONFUSION*max(rho_hi,1.0)
    full=a==_OCC_TWO_PI
    seam_tag=_model_occ_sweep_tag_of(sw,kernel,src_id,caller)
    rot_id=full ? zero(UInt64) :
        _model_occ_revol_top_edge!(sw,kernel,src_id,p,n,Ma,loca,spec,
                                   caller)
    rot_tag=full ? 0 :
        _model_occ_sweep_tag_of(sw,kernel,rot_id,caller)
    # The meridian-leg pcurves map the edge's own parameter to the
    # meridian v: ascending profiles run 0->len, descending len->0. A
    # full turn reuses the source edge on both seam columns (u=0 rev,
    # u=2*Pi fwd); a partial turn puts the source edge at u=0 and its
    # rotated copy at u=a — each column map serves both directions
    # since each edge is used once.
    gspan=g.t1-g.t0
    sc=(a_id==lo_vid ? 1.0 : -1.0)*len/gspan
    o_seam=_occ_pcurve_shift(a_id==lo_vid ? (0.0,0.0) : (0.0,len),
                           (0.0,sc),g.t0)
    lat_pcurves=Dict{Int,NamedTuple}()
    if full
        lat_pcurves[seam_tag]=
            (fwd=(lin2d=((_OCC_TWO_PI,o_seam[2]),(0.0,sc)),),
             rev=(lin2d=((0.0,o_seam[2]),(0.0,sc)),))
    else
        lat_pcurves[seam_tag]=
            (fwd=(lin2d=((0.0,o_seam[2]),(0.0,sc)),),
             rev=(lin2d=((0.0,o_seam[2]),(0.0,sc)),))
        lat_pcurves[rot_tag]=
            (fwd=(lin2d=((a,o_seam[2]),(0.0,sc)),),
             rev=(lin2d=((a,o_seam[2]),(0.0,sc)),))
    end
    c_lo=c_hi=zero(UInt64)
    lat_geometry=nothing
    if cylinder
        lat_geometry=(occ=:cylinder,center=cen,axis=n,X=Xc,Y=Yc,
                      radius=rho_lo,height=span,angle=a,
                      pcurves=lat_pcurves)
    else
        lat_geometry=(occ=:cone,center=cen,axis=n,X=Xc,Y=Yc,
                      r1=rho_lo,r2=rho_hi,height=span,angle=a,
                      pcurves=lat_pcurves)
    end
    for (vid,vpos,is_hi) in ((lo_vid,0.0,false),(hi_vid,len,true))
        rho=vid==lo_vid ? rho_lo : rho_hi
        if rho<=_OCC_CONFUSION
            eid=_model_occ_revol_apex!(sw,kernel,vid,lat_geometry,a,caller)
        else
            eid=_model_occ_revol_rim!(sw,kernel,vid,p,n,a,Ma,loca,spec,
                                      caller)
        end
        etag=_model_occ_sweep_tag_of(sw,kernel,eid,caller)
        lat_pcurves[etag]=(fwd=(lin2d=((0.0,vpos),(1.0,0.0)),),
                           rev=nothing)
        is_hi ? (c_hi=eid) : (c_lo=eid)
    end
    # Producer lateral wire: [rim_hi rev, u=0 leg down, rim_lo fwd,
    # u=u_max leg up]. Full turns reuse the source edge on both legs;
    # partial turns give the u=a leg the rotated copy. Leg flags adapt
    # to the source edge's own child order (children run lo->hi like
    # the producers, or hi->lo).
    wire=Tuple{UInt64,Bool}[(c_hi,true)]
    push!(wire,(src_id,a_id==lo_vid))
    push!(wire,(c_lo,false))
    push!(wire,(full ? src_id : rot_id,!(a_id==lo_vid)))
    wire_id=_model_occ_sweep_id!(sw,kernel)
    wire_tag=_model_occ_sweep_tag!(sw,kernel,-1)
    _model_occ_sweep_bind!(sw,-1,wire_tag,wire_id,
        _ModelOCCShape(-1,(uses=wire,),UInt64[u[1] for u in wire]))
    face_id=_model_occ_sweep_id!(sw,kernel)
    face_tag=_model_occ_sweep_tag!(sw,kernel,2)
    _model_occ_sweep_bind!(sw,2,face_tag,face_id,
        _ModelOCCShape(2,(kind=cylinder ? :cylinder : :cone,
                         geometry=lat_geometry),UInt64[wire_id]))
    sw.fmap[src_id]=face_id
    return face_id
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
    source=kernel.shapes[src_id]
    g=source.geometry.geometry
    profile=g.curve.curve
    a_id,b_id=source.children
    full=a==_OCC_TWO_PI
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
    seam_tag=_model_occ_sweep_tag_of(sw,kernel,src_id,caller)
    pcurves=Dict{Int,NamedTuple}()
    # Gmsh's getType names it "Surface of Revolution" (examples/boolean/
    # hyperboloid.geo), as for the conic profiles below
    geometry=(occ=:tensor_bspline,patch=patch,pcurves=pcurves,
              vertex_uv=Dict{Int,NTuple{2,Float64}}(),reversed=false,
              reparam=(u=urep,v=nothing),native_type="Surface of Revolution")
    # Tags in OpenCASCADE's order: the edge swept by the start vertex, the
    # one swept by the end vertex (a rim, or the collapsed parallel of a
    # vertex on the axis), then the rotated copy of the profile.
    rims=UInt64[]
    for (vid,v) in ((a_id,g.t0),(b_id,g.t1))
        rho,_,_=_model_occ_revol_rh(kernel.shapes[vid].geometry.point,p,n)
        if rho<=_OCC_CONFUSION
            # the collapsed parallel of a profile end on the axis
            eid=_model_occ_revol_apex!(sw,kernel,vid,geometry,a,caller)
        else
            eid=_model_occ_revol_rim!(sw,kernel,vid,p,n,a,Ma,loca,spec,caller)
        end
        _model_occ_revol_rim_trace!(pcurves,
            _model_occ_sweep_tag_of(sw,kernel,eid,caller),(lin2d=((0.0,v),(1.0,0.0)),))
        push!(rims,eid)
    end
    rot_id=full ? src_id :
        _model_occ_revol_top_edge!(sw,kernel,src_id,p,n,Ma,loca,spec,caller)
    at_start=(lin2d=((0.0,0.0),(0.0,1.0)),)
    at_end=(lin2d=((a,0.0),(0.0,1.0)),)
    if full
        pcurves[seam_tag]=(fwd=at_end,rev=at_start)
    else
        pcurves[seam_tag]=(fwd=at_start,rev=nothing)
        pcurves[_model_occ_sweep_tag_of(sw,kernel,rot_id,caller)]=
            (fwd=at_end,rev=nothing)
    end
    wire=Tuple{UInt64,Bool}[(rims[1],false),(rot_id,false),(rims[2],true),
                            (src_id,true)]
    wire_id=_model_occ_sweep_id!(sw,kernel)
    wire_tag=_model_occ_sweep_tag!(sw,kernel,-1)
    _model_occ_sweep_bind!(sw,-1,wire_tag,wire_id,
        _ModelOCCShape(-1,(uses=wire,),UInt64[u[1] for u in wire]))
    face_id=_model_occ_sweep_id!(sw,kernel)
    face_tag=_model_occ_sweep_tag!(sw,kernel,2)
    _model_occ_sweep_bind!(sw,2,face_tag,face_id,
        _ModelOCCShape(2,(kind=:tensor_bspline,geometry=geometry),
                       UInt64[wire_id]))
    sw.fmap[src_id]=face_id
    return face_id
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
    source=kernel.shapes[src_id]
    g=source.geometry.geometry
    a_id,b_id=source.children
    full=a==_OCC_TWO_PI
    kind,surface,offset=_model_occ_revol_surface(g,p,n,a,caller)
    pcurves=Dict{Int,NamedTuple}()
    geometry=merge(surface,(pcurves=pcurves,))
    rims=UInt64[]
    for (vid,v) in ((a_id,g.t0+offset),(b_id,g.t1+offset))
        rho,_,_=_model_occ_revol_rh(kernel.shapes[vid].geometry.point,p,n)
        if rho<=_OCC_CONFUSION
            eid=_model_occ_revol_apex!(sw,kernel,vid,geometry,a,caller)
        else
            eid=_model_occ_revol_rim!(sw,kernel,vid,p,n,a,Ma,loca,spec,caller)
        end
        _model_occ_revol_rim_trace!(pcurves,
            _model_occ_sweep_tag_of(sw,kernel,eid,caller),(lin2d=((0.0,v),(1.0,0.0)),))
        push!(rims,eid)
    end
    rot_id=full ? src_id :
        _model_occ_revol_top_edge!(sw,kernel,src_id,p,n,Ma,loca,spec,caller)
    at_start=(lin2d=((0.0,offset),(0.0,1.0)),)
    at_end=(lin2d=((a,offset),(0.0,1.0)),)
    src_tag=_model_occ_sweep_tag_of(sw,kernel,src_id,caller)
    if full
        pcurves[src_tag]=(fwd=at_end,rev=at_start)
    else
        pcurves[src_tag]=(fwd=at_start,rev=nothing)
        pcurves[_model_occ_sweep_tag_of(sw,kernel,rot_id,caller)]=
            (fwd=at_end,rev=nothing)
    end
    wire=Tuple{UInt64,Bool}[(rims[1],false),(rot_id,false),(rims[2],true),
                            (src_id,true)]
    wire_id=_model_occ_sweep_id!(sw,kernel)
    wire_tag=_model_occ_sweep_tag!(sw,kernel,-1)
    _model_occ_sweep_bind!(sw,-1,wire_tag,wire_id,
        _ModelOCCShape(-1,(uses=wire,),UInt64[u[1] for u in wire]))
    face_id=_model_occ_sweep_id!(sw,kernel)
    face_tag=_model_occ_sweep_tag!(sw,kernel,2)
    _model_occ_sweep_bind!(sw,2,face_tag,face_id,
        _ModelOCCShape(2,(kind=kind,geometry=geometry),
                       UInt64[wire_id]))
    sw.fmap[src_id]=face_id
    return face_id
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
    ra,ha,_=_model_occ_revol_rh(pa,p,n)
    rb,hb,_=_model_occ_revol_rh(pb,p,n)
    axis=rb>ra ? _occ3_scale(n,-1.0) : n
    # the rims (an on-axis end has none), counterclockwise about +n
    rim_a=_model_occ_revol_rim!(sw,kernel,a_id,p,n,a,Ma,loca,spec,caller)
    rim_b=_model_occ_revol_rim!(sw,kernel,b_id,p,n,a,Ma,loca,spec,caller)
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
        wire=Tuple{UInt64,Bool}[]
        rim_a!=0 && push!(wire,(rim_a,false))
        push!(wire,(rot_id,false))
        rim_b!=0 && push!(wire,(rim_b,true))
        push!(wire,(src_id,true))
        push!(uses,wire)
    end
    # the axis is prescribed: the rims' own +n would flip a fit facing -n
    geometry=_model_occ_plane_face_geometry(shape_of,tag_of,uses,caller;
                                            orient=axis)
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

# dim-1 input: the line sweeps a meridian lateral or an annulus/disk
# plane face; laterals are the rim curves swept by its vertices. The
# reported top edge is the source at 2·Pi, its rotated copy otherwise.
# Explorer orders go to `xp`, which the caller publishes with the shapes.
function _model_occ_revol_line!(sw,kernel,src_id,p,n,a,Ma,loca,spec,
                                kind,xp,caller)
    a_id,b_id=kernel.shapes[src_id].children
    pa=kernel.shapes[a_id].geometry.point
    pb=kernel.shapes[b_id].geometry.point
    ra,ha,_=_model_occ_revol_rh(pa,p,n)
    rb,hb,_=_model_occ_revol_rh(pb,p,n)
    full=a==_OCC_TWO_PI
    fresh=!haskey(sw.fmap,src_id)
    kind in (:spline,:conic) || _model_occ_revol_edge_order!(
        sw,kernel,src_id,p,n,a,Ma,loca,spec,caller)
    if kind===:spline
        face_id=_model_occ_revol_spline!(
            sw,kernel,src_id,p,n,a,Ma,loca,spec,caller)
    elseif kind===:conic
        face_id=_model_occ_revol_curved!(
            sw,kernel,src_id,p,n,a,Ma,loca,spec,caller)
    elseif kind===:annulus
        face_id=_model_occ_revol_annulus!(
            sw,kernel,src_id,p,n,a,Ma,loca,spec,caller)
    else
        face_id=_model_occ_revol_meridian!(
            sw,kernel,src_id,p,n,a,Ma,loca,spec,caller)
        # The canonical cylinder or cone faces away from the axis; the face
        # OpenCASCADE sweeps from the line (dθ×dE as stored) faces it when the
        # line descends, and Gmsh binds it that way (the line (2,0,3)->(2,0,0)
        # sweeps a cylinder facing the axis).
        fresh && hb<ha && _model_occ_sweep_orient!(sw,face_id,true)
    end
    top_eid=full ? src_id :
        _model_occ_revol_top_edge!(sw,kernel,src_id,p,n,Ma,loca,spec,
                                   caller)
    top_tag=_model_occ_sweep_tag_of(sw,kernel,top_eid,caller)
    face_tag=_model_occ_sweep_tag_of(sw,kernel,face_id,caller)
    full && _model_occ_revol_explorer!(xp,sw,kernel,face_id,src_id)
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

# `TopExp_Explorer` order of a full-turn face of revolution (what a later
# sewing or blend renumbers from): the parallel swept by the profile's start
# vertex, the one swept by its end vertex, then the profile as the seam — the
# order its edges take their tags in. Staged in `xp` (face id => edges) and
# published with the shapes: a sweep refused after this input left the entry
# in `kernel.explorer` under a shape id the next new shape then took.
function _model_occ_revol_explorer!(xp,sw,kernel,face_id,src_id)
    face=_model_occ_sweep_shape_of(sw,kernel,face_id)
    a_id,b_id=kernel.shapes[src_id].children
    edges=UInt64[u for w in face.children
                 for (u,_) in _model_occ_sweep_shape_of(sw,kernel,w).geometry.uses]
    rim(v)=findfirst(e->e!=src_id &&
        v in _model_occ_sweep_shape_of(sw,kernel,e).children,edges)
    ia=rim(a_id); ib=rim(b_id)
    (ia===nothing || ib===nothing || ia==ib) && return nothing
    xp[face_id]=UInt64[edges[ia],edges[ib],src_id]
    return nothing
end

# dim-2 disk input: a full-circle profile in an axial plane at radius
# rho>r_disk sweeps the compact torus publication. The producer's solid
# answers as body, its single torus face as the one lateral. The rim
# vertex and the seam meridian reuse the profile's own vertex and circle
# — the native Layers strip then welds bitwise onto the source entities'
# cells, the same convention as the compact disk prism. `sw` records
# carry the mesh-transport links: the rim parallel through the seam
# takes the point-generatrix link (via `rmap`), the torus face links the
# profile circle and the solid links the source face.
function _model_occ_revol_disk!(m::GeoModel,kernel,sw,face_id,p,n,a,
                                Ma,loca,spec,caller)
    face=kernel.shapes[face_id]
    wire=kernel.shapes[only(face.children)]
    edge_id=only(wire.geometry.uses)[1]
    g=kernel.shapes[edge_id].geometry.geometry
    radius=g.occ===:circle ? g.r : g.rx
    _,h_c,rd=_model_occ_revol_rh(g.center,p,n)
    r1=_occ_modulus(rd)
    cen=_occ3_add(p,_occ3_scale(n,h_c))
    src_vid=kernel.shapes[edge_id].children[1]
    src_vtx=kernel.shapes[src_vid].geometry.point
    # Seam radial direction and parallel: the torus frame X points at the
    # seam azimuth so the wire legs sit at u=0/u=u_max like the
    # producer's.
    rs,hs,rd_s=_model_occ_revol_rh(src_vtx,p,n)
    Xs=_occ_dir(rd_s)
    Ys=_occ_crossed(n,Xs)
    # Poloidal angle of the seam vertex on the profile circle, measured
    # from the outer radial toward +n (the producer's meridian winds
    # about Dm=-Y at the seam azimuth).
    v_s=atan(hs-h_c,rs-r1)
    flips=_dot3(g.n,Ys)>0.0
    full=a==_OCC_TWO_PI
    # The profile parameter reaches the seam vertex at t0, which a closed
    # circle need not start at zero (add_circle(-π,π) runs π..3π): the
    # meridian legs read v = v_s + σ(t - t0).
    v_t0=iszero(g.t0) ? v_s : v_s-(flips ? -1.0 : 1.0)*g.t0
    eq_id=_model_occ_revol_rim!(sw,kernel,src_vid,p,n,a,Ma,loca,spec,
                                caller)
    eq_id==zero(UInt64) && throw(ArgumentError(
        "$caller: cannot revolve a disk seam vertex on the revolution axis"))
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
    src_tag=tag_of(face_id);circle_tag=tag_of(edge_id)
    eq_tag=tag_of(eq_id)
    σ=flips ? -1.0 : 1.0
    v2=flips ? v_s-_OCC_TWO_PI : v_s+_OCC_TWO_PI
    shell_uses=Tuple{UInt64,Bool}[]
    # the swept (torus) face precedes the rotated cap in OCC's exploration
    # of the result: a disk's partial turn has torus 2 and end cap 3
    face_tag=_model_occ_sweep_tag!(sw,kernel,2)
    tpc=Dict{Int,NamedTuple}(
        eq_tag=>(fwd=(lin2d=((0.0,v_s),(1.0,0.0)),),
                 rev=(lin2d=((0.0,v2),(1.0,0.0)),)))
    if full
        # The source circle answers both meridian legs — u=0 under one
        # traversal flag, u=2*Pi under the other.
        tpc[circle_tag]=flips ?
            (fwd=(lin2d=((0.0,v_t0),(0.0,-1.0)),),
             rev=(lin2d=((_OCC_TWO_PI,v_t0),(0.0,-1.0)),)) :
            (fwd=(lin2d=((_OCC_TWO_PI,v_t0),(0.0,1.0)),),
             rev=(lin2d=((0.0,v_t0),(0.0,1.0)),))
        torus_uses=Tuple{UInt64,Bool}[(eq_id,true),
            (edge_id,flips),(eq_id,false),(edge_id,!flips)]
        end_cap_id=zero(UInt64);end_cap_tag=0
    else
        # Partial turn: the profile circle bounds the u=0 cut alone and
        # a rotated copy bounds the u=a cut (the producer's
        # start/end-meridian pair); both columns map through the same
        # poloidal direction σ.
        rot_vid=_model_occ_revol_vertex!(sw,kernel,src_vid,p,n,Ma,loca,
                                         spec)
        rot_id=_model_occ_sweep_id!(sw,kernel)
        rot_tag=_model_occ_sweep_tag!(sw,kernel,1)
        _model_occ_sweep_bind!(sw,1,rot_tag,rot_id,
            _ModelOCCShape(1,(kind=g.occ,
                geometry=(occ=g.occ,
                    center=_occ_xform_pnt(Ma,loca,g.center),
                    n=_occ_xform_dir(Ma,g.n),
                    X=_occ_xform_dir(Ma,g.X),Y=_occ_xform_dir(Ma,g.Y),
                    (g.occ===:circle ? (;r=g.r) : (;rx=g.rx,ry=g.ry))...,
                    t0=g.t0,t1=g.t1)),UInt64[rot_vid,rot_vid]))
        tpc[circle_tag]=
            (fwd=(lin2d=((0.0,v_t0),(0.0,σ)),),
             rev=(lin2d=((0.0,v_t0),(0.0,σ)),))
        tpc[rot_tag]=
            (fwd=(lin2d=((a,v_t0),(0.0,σ)),),
             rev=(lin2d=((a,v_t0),(0.0,σ)),))
        torus_uses=Tuple{UInt64,Bool}[(eq_id,true),
            (edge_id,true),(eq_id,false),(rot_id,false)]
        # Meridian caps: the source disk bounds the u=0 cut and its
        # rotated copy the u=a cut. Cap outward normals are −(n×Xs) and
        # +rot(n×Xs) — the shell flags key on the record axes.
        M=_occ_crossed(n,Xs)
        cap_wire_id=_model_occ_sweep_id!(sw,kernel)
        cap_wire_tag=_model_occ_sweep_tag!(sw,kernel,-1)
        _model_occ_sweep_bind!(sw,-1,cap_wire_tag,cap_wire_id,
            _ModelOCCShape(-1,(uses=Tuple{UInt64,Bool}[(rot_id,false)],),
                UInt64[rot_id]))
        shape_of=id->_model_occ_sweep_shape_of(sw,kernel,id)
        cap_geometry=_model_occ_plane_face_geometry(
            shape_of,tag_of,
            Vector{Tuple{UInt64,Bool}}[[(rot_id,false)]],caller)
        end_cap_id=_model_occ_sweep_id!(sw,kernel)
        end_cap_tag=_model_occ_sweep_tag!(sw,kernel,2)
        _model_occ_sweep_bind!(sw,2,end_cap_tag,end_cap_id,
            _ModelOCCShape(2,(kind=:plane,geometry=cap_geometry),
                UInt64[cap_wire_id]))
        src_axis=face.geometry.geometry.axis
        rot_M=_occ_xform_dir(Ma,M)
        cap_rev=_dot3(cap_geometry.axis,rot_M)<0.0
        _model_occ_sweep_orient!(sw,end_cap_id,cap_rev)
        push!(shell_uses,(face_id,_dot3(src_axis,M)>0.0))
        push!(shell_uses,(end_cap_id,cap_rev))
        push!(sw.links,(2,end_cap_tag,(2,src_tag)))
        push!(sw.links,(1,rot_tag,(1,circle_tag)))
    end
    lwire_id=_model_occ_sweep_id!(sw,kernel)
    lwire_tag=_model_occ_sweep_tag!(sw,kernel,-1)
    _model_occ_sweep_bind!(sw,-1,lwire_tag,lwire_id,
        _ModelOCCShape(-1,(uses=torus_uses,),
            UInt64[u[1] for u in torus_uses]))
    face_id2=_model_occ_sweep_id!(sw,kernel)
    # an ellipse of equal radii (addDisk's) revolves to what Gmsh 4.15.2
    # types a Surface of Revolution; the record stays the exact torus
    torus=(occ=:torus,center=cen,axis=n,X=Xs,Y=Ys,
           r1=r1,r2=radius,angle=a,pcurves=tpc)
    g.occ===:ellipse && (torus=merge(torus,(native_type="Surface of Revolution",)))
    _model_occ_sweep_bind!(sw,2,face_tag,face_id2,
        _ModelOCCShape(2,(kind=:torus,geometry=torus),
            UInt64[lwire_id]))
    shell_id=_model_occ_sweep_id!(sw,kernel)
    shell_tag=_model_occ_sweep_tag!(sw,kernel,-2)
    _model_occ_sweep_bind!(sw,-2,shell_tag,shell_id,
        _ModelOCCShape(-2,(uses=Tuple{UInt64,Bool}[
            (face_id2,false),shell_uses...],),
            UInt64[face_id2,first.(shell_uses)...]))
    solid_id=_model_occ_sweep_id!(sw,kernel)
    solid_tag=_model_occ_sweep_tag!(sw,kernel,3)
    _model_occ_sweep_bind!(sw,3,solid_tag,solid_id,
        _ModelOCCShape(3,(kind=:solid,),UInt64[shell_id]))
    push!(sw.links,(2,face_tag,(1,circle_tag)))
    push!(sw.links,(3,solid_tag,(2,src_tag)))
    top_tag=full ? src_tag : end_cap_tag
    return top_tag,solid_tag,[face_tag]
end

# dim-2 input: a single-wire all-line plane face lying in an axial
# plane sweeps a revolved solid — every boundary edge contributes its
# swept surface (on-axis edges collapse), the shell's use flags carry
# the outward convention measured by `σ·axis`/`_occ_surface_normal`,
# and profiles that land exactly on a primitive layout carry the
# compact encoding for the measure/sync consumers.
function _model_occ_revol_planar!(sw,kernel,src_id,p,n,a,Ma,loca,spec,
                                  caller)
    source=kernel.shapes[src_id]
    g=source.geometry.geometry
    face_axis=g.axis
    wire=kernel.shapes[only(source.children)]
    full=a==_OCC_TWO_PI
    laterals=UInt64[]
    shell_uses=Tuple{UInt64,Bool}[]
    cyl_faces=cone_faces=0
    caps=Tuple{Float64,Float64}[]
    verts=Tuple{Float64,Float64}[]
    rot_wire=Tuple{UInt64,Bool}[]
    rhat=nothing
    curved=false
    # the profile polygon (its Pappus moments) and an off-axis direction, in
    # wire order
    rev_of=Dict{UInt64,Bool}()
    for (edge_id,rev) in wire.geometry.uses
        rev_of[edge_id]=rev
        a_id,b_id=kernel.shapes[edge_id].children
        ra,ha,rd_a=_model_occ_revol_rh(kernel.shapes[a_id].geometry.point,p,n)
        rb,hb,rd_b=_model_occ_revol_rh(kernel.shapes[b_id].geometry.point,p,n)
        push!(verts,rev ? (rb,hb) : (ra,ha))
        rhat===nothing && ra>_OCC_CONFUSION &&
            (rhat=_occ_dir(rd_a))
        rhat===nothing && rb>_OCC_CONFUSION &&
            (rhat=_occ_dir(rd_b))
    end
    # OpenCASCADE sweeps, and Gmsh numbers, the edges in the profile's
    # explorer order (box face 1 revolved: Surface 7 at z=1 as in Gmsh, it
    # was at z=0)
    for edge_id in _occ_xp_edges(kernel,src_id)
        rev=rev_of[edge_id]
        a_id,b_id=kernel.shapes[edge_id].children
        pa=kernel.shapes[a_id].geometry.point
        pb=kernel.shapes[b_id].geometry.point
        ra,ha,rd_a=_model_occ_revol_rh(pa,p,n)
        rb,hb,rd_b=_model_occ_revol_rh(pb,p,n)
        len=_occ_modulus(_arc_sub(pb,pa))
        # Profile-edge outward in the meridian plane: the wire's CCW
        # traversal (material left, like the extrusion caps) puts the
        # outward on the right of the traversal direction.
        tangent=_arc_sub(pb,pa)
        udir=_occ_dir(rev ? _occ3_scale(tangent,-1.0) : tangent)
        o3=_occ_crossed(udir,face_axis)
        dh=abs(hb-ha)
        _model_occ_revol_edge_order!(sw,kernel,edge_id,p,n,a,Ma,loca,spec,
                                     caller)
        ekind=kernel.shapes[edge_id].geometry.kind
        # a face made here is bound facing out of this solid (Gmsh binds a
        # revolved solid's faces through it); one an earlier profile made
        # keeps its binding
        fresh=!haskey(sw.fmap,edge_id)
        if ekind!==:line
            # a curved profile edge: the use flag from the swept normal at
            # the middle of the edge
            fid=_model_occ_revol_curved!(sw,kernel,edge_id,p,n,a,Ma,loca,
                                         spec,caller)
            rec=_model_occ_sweep_shape_of(sw,kernel,fid).geometry.geometry
            eg=kernel.shapes[edge_id].geometry.geometry
            _,vm=_occ_pcurve_d0(rec.pcurves[_model_occ_sweep_tag_of(
                sw,kernel,edge_id,caller)].fwd,(eg.t0+eg.t1)/2)
            _,du,dv=_occ_surface_d1(rec,a/2,vm)
            # outward at the profile point: the in-plane outward of the
            # edge's traversal, rotated with the sweep
            _,_,pdu=_occ_surface_d1(rec,0.0,vm)
            o_edge=_occ_crossed(_occ_dir(rev ? _occ3_scale(pdu,-1.0) : pdu),
                                face_axis)
            # rotate o_edge by a/2 about the axis
            half=_extrude_rotate_point(n,(0.0,0.0,0.0),a/2,o_edge)
            flag=_dot3(_occ_cross(du,dv),half)<0
            push!(shell_uses,(fid,flag))
            fresh && _model_occ_sweep_orient!(sw,fid,flag)
            curved=true
            push!(laterals,fid)
            continue
        end
        if ra<=_OCC_CONFUSION && rb<=_OCC_CONFUSION
            continue  # on-axis profile edge sweeps nothing
        elseif dh<=_OCC_CONFUSION*len
            fid=_model_occ_revol_annulus!(
                sw,kernel,edge_id,p,n,a,Ma,loca,spec,caller)
            rec=_model_occ_sweep_shape_of(sw,kernel,fid).geometry
            rev_flag=_dot3(rec.geometry.axis,o3)<0
            push!(shell_uses,(fid,rev_flag))
            fresh && _model_occ_sweep_orient!(sw,fid,rev_flag)
            push!(caps,((ha+hb)/2,min(ra,rb)))
        else
            fid=_model_occ_revol_meridian!(
                sw,kernel,edge_id,p,n,a,Ma,loca,spec,caller)
            rec=_model_occ_sweep_shape_of(sw,kernel,fid).geometry
            # the use flag is relative to du×dv, the binding aside
            nv=_occ_surface_normal(rec.geometry,0.0,
                                   _occ_modulus(_arc_sub(pb,pa))/2)
            get(rec.geometry,:reversed,false) && (nv=_occ3_scale(nv,-1.0))
            flag=_dot3(nv,o3)<0
            push!(shell_uses,(fid,flag))
            fresh && _model_occ_sweep_orient!(sw,fid,flag)
            rec.kind===:cylinder ? (cyl_faces+=1) : (cone_faces+=1)
        end
        push!(laterals,fid)
    end
    # the rotated copy's wire, in the profile's wire order
    if !full
        for (edge_id,rev) in wire.geometry.uses
            push!(rot_wire,(_model_occ_revol_top_edge!(
                sw,kernel,edge_id,p,n,Ma,loca,spec,caller),rev))
        end
    end
    if rhat===nothing
        # every vertex on the axis (a crescent of two arcs): the side the
        # curved edges take, which phase 1 found to be one
        for (edge_id,_) in wire.geometry.uses
            eg=kernel.shapes[edge_id].geometry
            eg.kind===:line && continue
            _,_,rd=_model_occ_revol_rh(
                _model_occ_revol_edge_midpoint(eg.geometry),p,n)
            rhat=_occ_dir(rd); break
        end
    end
    rhat===nothing && throw(ArgumentError(
        "$caller: revolve profile lies on the revolution axis"))
    top_tag=src_tag=
        _model_occ_sweep_tag_of(sw,kernel,src_id,caller)
    if !full
        # Meridian walls: the source face bounds the u=0 cut, its
        # rotated copy bounds u=a. The wall outward normals are
        # ∓(n×rhat) — flag keys on the record axes like the other
        # shell uses.
        shape_of=id->_model_occ_sweep_shape_of(sw,kernel,id)
        tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
        M=_occ_crossed(n,rhat)
        # the rotated copy of the profile face keeps its normal, whatever
        # its conics' (OpenCASCADE's last shape of the sweep), and is bound
        # facing out of the solid
        rot_geometry=_model_occ_plane_face_geometry(
            shape_of,tag_of,[rot_wire],caller;
            orient=_occ_xform_dir(Ma,face_axis))
        rot_rev=_dot3(rot_geometry.axis,_occ_xform_dir(Ma,M))<0.0
        rot_geometry=merge(rot_geometry,(reversed=rot_rev,))
        rot_wire_id=_model_occ_sweep_id!(sw,kernel)
        rot_wire_tag=_model_occ_sweep_tag!(sw,kernel,-1)
        _model_occ_sweep_bind!(sw,-1,rot_wire_tag,rot_wire_id,
            _ModelOCCShape(-1,(uses=rot_wire,),
                UInt64[u[1] for u in rot_wire]))
        rot_face_id=_model_occ_sweep_id!(sw,kernel)
        rot_face_tag=_model_occ_sweep_tag!(sw,kernel,2)
        _model_occ_sweep_bind!(sw,2,rot_face_tag,rot_face_id,
            _ModelOCCShape(2,(kind=:plane,geometry=rot_geometry),
                UInt64[rot_wire_id]))
        push!(shell_uses,(src_id,_dot3(face_axis,M)>0.0))
        push!(shell_uses,(rot_face_id,rot_rev))
        push!(sw.links,(2,rot_face_tag,(2,src_tag)))
        top_tag=rot_face_tag
    end
    shell_id=_model_occ_sweep_id!(sw,kernel)
    shell_tag=_model_occ_sweep_tag!(sw,kernel,-2)
    _model_occ_sweep_bind!(sw,-2,shell_tag,shell_id,
        _ModelOCCShape(-2,(uses=shell_uses,),
                      UInt64[u[1] for u in shell_uses]))
    solid_geometry=(kind=:solid,)
    # Compact encodings when the swept boundary is exactly a primitive:
    # one cylinder + two axis-centered disk caps, or one cone + its
    # disk cap(s). Full turns carry the `primitive` record; partial
    # turns carry the `sector` wedge record the partial-sweep
    # primitives already measure through.
    # Each entry in `caps` is (axial h, inner radius); a disk cap's
    # inner radius is ~0 and its h must sit at a quadric end.
    cap_is_disk(c)=c[2]<=_OCC_CONFUSION
    cap_at(rec,c)=begin
        h_lo=_dot3(_arc_sub(rec.center,p),n)
        abs(c[1]-h_lo)<=_OCC_CONFUSION ||
            abs(c[1]-(h_lo+rec.height))<=_OCC_CONFUSION
    end
    shape_kind(fid)=
        _model_occ_sweep_shape_of(sw,kernel,fid).geometry.kind
    if cyl_faces==1 && cone_faces==0 && length(caps)==2 &&
            all(cap_is_disk,caps)
        rec=_model_occ_sweep_shape_of(sw,kernel,only(
            fid for (fid,_) in shell_uses
            if shape_kind(fid)===:cylinder)).geometry.geometry
        all(c->cap_at(rec,c),caps) &&
            (solid_geometry=full ?
                (kind=:solid,
                 primitive=(occ=:cylinder,
                     record=(center=rec.center,
                             axis=_occ3_scale(rec.axis,rec.height),
                             radius=rec.radius,height=rec.height))) :
                (kind=:solid,
                 sector=(occ=:cylinder,center=rec.center,
                         axis=_occ3_scale(rec.axis,rec.height),
                         X=rec.X,Y=rec.Y,radius=rec.radius,
                         height=rec.height,angle=a)))
    elseif cone_faces==1 && cyl_faces==0 &&
            1<=length(caps)<=2 && all(cap_is_disk,caps)
        rec=_model_occ_sweep_shape_of(sw,kernel,only(
            fid for (fid,_) in shell_uses
            if shape_kind(fid)===:cone)).geometry.geometry
        all(c->cap_at(rec,c),caps) &&
            (solid_geometry=full ?
                (kind=:solid,
                 primitive=(occ=:cone,
                     record=(center=rec.center,
                             axis=_occ3_scale(rec.axis,rec.height),
                             r1=rec.r1,r2=rec.r2,height=rec.height))) :
                (kind=:solid,
                 sector=(occ=:cone,center=rec.center,
                         axis=_occ3_scale(rec.axis,rec.height),
                         X=rec.X,Y=rec.Y,r1=rec.r1,r2=rec.r2,
                         height=rec.height,angle=a)))
    end
    # Every revolved solid carries Pappus integrals as a fallback
    # encoding: the profile moments give the closed-form volume and
    # the centroid's axial coordinate for the measure path even when
    # the boundary isn't a compact primitive. Partial turns add the
    # sector bisector and its radial arm — the centroid rides the
    # u=a/2 meridian off axis.
    # (a curved profile's polygon moments are not its moments: the volume
    # then integrates over the boundary like any other solid)
    if !curved && !haskey(solid_geometry,:primitive) &&
            !haskey(solid_geometry,:sector)
        V,h_c,arm,area=_model_occ_revol_profile_moments(verts,a)
        # V/(a·area) is the profile centroid's distance to the axis, a
        # length held against Precision::Confusion; V itself scales with
        # the cube of the profile (a 1e-3 rectangle sweeps 9.4e-9, which
        # the length tolerance refused although Gmsh 4.15.2 builds it).
        V>_OCC_CONFUSION*a*area || throw(ArgumentError(
            "$caller: revolved profile has zero swept volume (its " *
            "material lies on the revolution axis)"))
        solid_geometry=(kind=:solid,
            primitive=(occ=:revolved,
                record=full ? (point=p,axis=n,V=V,h_c=h_c) :
                    (point=p,axis=n,V=V,h_c=h_c,angle=a,
                     bisector=_occ_dir(_occ3_add(
                         _occ3_scale(rhat,cos(a/2)),
                         _occ3_scale(_occ_crossed(n,rhat),sin(a/2)))),
                     arm=arm)))
    end
    solid_id=_model_occ_sweep_id!(sw,kernel)
    solid_tag=_model_occ_sweep_tag!(sw,kernel,3)
    _model_occ_sweep_bind!(sw,3,solid_tag,solid_id,
        _ModelOCCShape(3,solid_geometry,UInt64[shell_id]))
    push!(sw.links,(3,solid_tag,(2,src_tag)))
    lat_tags=Int[_model_occ_sweep_tag_of(sw,kernel,fid,caller)
                 for fid in laterals]
    return top_tag,solid_tag,lat_tags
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
# A partial turn of a circle or ellipse that ends within Precision::Confusion
# of the axis, but off it: that end counts as on the axis, so the rotated
# copy must end at the unmoved vertex, which the exactly rotated conic misses
# by 2·rho·sin(a/2) (up to 2e-7). The revolve went through and synchronize
# then refused the changed model ("geometry is inconsistent with its
# endpoints"); Gmsh 4.15.2 absorbs the gap in OpenCASCADE's vertex
# tolerance. Refused before any change. (Lines and splines meet the vertex.)
function _model_occ_revol_check_near_axis(kernel,id,dim,p,n,a,caller)
    edges=dim==1 ? UInt64[id] : UInt64[e for w in kernel.shapes[id].children
                                    for (e,_) in kernel.shapes[w].geometry.uses]
    for eid in edges
        kernel.shapes[eid].geometry.kind in (:circle,:ellipse) || continue
        for vid in kernel.shapes[eid].children
            point=kernel.shapes[vid].geometry.point
            rho,_,_=_model_occ_revol_rh(point,p,n)
            rho<=_OCC_CONFUSION || continue
            # the curve records' endpoint tolerance
            2*rho*sin(a/2)>0.5e-9*max(1.0,maximum(abs,point)) && throw(ArgumentError(
                "$caller: a circle or ellipse ending within Precision::Confusion " *
                "of the revolution axis ($(rho) from it) cannot be revolved by " *
                "a partial turn: its rotated copy does not end at that vertex"))
        end
    end
    return nothing
end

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
        abs(hb-ha)<=_OCC_CONFUSION*len && throw(ArgumentError(
            "$caller: cannot revolve a line perpendicular to the revolution " *
            "axis that passes beside it: the swept annulus overlaps itself"))
        return :conic
    end
    ra>_OCC_CONFUSION && rb>_OCC_CONFUSION && _dot3(rd_a,rd_b)<0 &&
        throw(ArgumentError("$caller: revolve profile crosses the revolution axis"))
    return abs(hb-ha)<=_OCC_CONFUSION*len ? :annulus : :meridian
end

# Phase-1 classifier for a face input: a single-wire all-line plane
# face whose plane contains the revolution axis (:planar), or a
# full-circle disk pierced by an axis lying in its plane (:disk).
# Everything else — curved wires, multi-wire faces, non-axial planes —
# rejects here so phase 2 cannot fail after binding.
function _model_occ_revol_check_face(kernel,face_id,p,n,caller)
    face=kernel.shapes[face_id]
    g=face.geometry
    g.kind===:plane || throw(ArgumentError(
        "$caller: revolution of a $(g.kind) face is not yet " *
        "supported — only planar profiles are"))
    length(face.children)==1 || throw(ArgumentError(
        "$caller: revolution of a face with interior wires is not " *
        "yet supported"))
    wire=kernel.shapes[only(face.children)]
    uses=wire.geometry.uses
    kinds=[kernel.shapes[eid].geometry.kind
           for (eid,_) in uses]
    if length(uses)==1 &&
            (kinds[1]===:circle ||
             (kinds[1]===:ellipse &&
              let e=kernel.shapes[uses[1][1]].geometry.geometry
                  abs(e.rx-e.ry)<=_OCC_CONFUSION*e.rx
              end))
        # Disk profile: the axis must lie in the disk's own plane —
        # its normal is perpendicular to n and the center's offset
        # from the axis line has no n-normal component — and the
        # disk must clear the axis (rho > radius) or the swept torus
        # self-intersects at the spindle.
        gg=kernel.shapes[uses[1][1]].geometry.geometry
        radius=gg.occ===:circle ? gg.r : gg.rx
        _,_,rd=_model_occ_revol_rh(gg.center,p,n)
        abs(_dot3(g.geometry.axis,n))<=1.0e-10 || throw(ArgumentError(
            "$caller: cannot revolve a disk whose plane does not " *
            "contain the revolution axis"))
        _occ_modulus(rd)>radius+_OCC_CONFUSION || throw(ArgumentError(
            "$caller: cannot revolve a disk that reaches or crosses " *
            "the revolution axis (spindle torus)"))
        return :disk
    end
    # a spline edge sweeps its tensor surface of revolution (the line
    # classifier checks it stays off the axis between its ends)
    for (k,(eid,_)) in zip(kinds,uses)
        k in (:line,:circle,:ellipse) && continue
        _model_occ_revol_spline_profile(kernel.shapes[eid].geometry.geometry) ||
            throw(ArgumentError("$caller: revolution of a face bounded by " *
                                "$k curves is not yet supported"))
        _model_occ_revol_check_line(kernel,eid,p,n,caller)
    end
    # The face plane must be an axial plane: its axis is perpendicular
    # to n and every vertex's radial direction lies in the plane.
    abs(_dot3(g.geometry.axis,n))<=1.0e-10 || throw(ArgumentError(
        "$caller: revolve profile plane does not contain the " *
        "revolution axis"))
    # ... and the profile on one side of the axis along the plane's radial
    # direction u: every vertex off the axis, and the inside of every curved
    # edge. Comparing only the two ends of each edge passed a quad crossing
    # the axis through two on-axis vertices (it revolved to a
    # self-intersecting pi/4) and a lens of two arcs between such vertices.
    u=_occ_dir(_occ_cross(g.geometry.axis,n))
    positive=negative=false
    for (edge_id,_) in uses
        edge=kernel.shapes[edge_id]
        for vid in edge.children
            rho,_,rd=_model_occ_revol_rh(kernel.shapes[vid].geometry.point,p,n)
            rho>_OCC_CONFUSION || continue
            abs(_dot3(g.geometry.axis,_occ_dir(rd)))<=1.0e-10 ||
                throw(ArgumentError(
                    "$caller: revolve profile is not planar with the " *
                    "revolution axis"))
            _dot3(rd,u)>0.0 ? (positive=true) : (negative=true)
        end
        eg=edge.geometry.geometry
        if eg.occ in (:circle,:ellipse)
            side=_model_occ_revol_conic_side(eg,p,u)
            side==0 && throw(ArgumentError(
                "$caller: revolve profile crosses the revolution axis (a " *
                "boundary arc meets it between its ends)"))
            side>0 ? (positive=true) : (negative=true)
        elseif edge.geometry.kind!==:line
            # a spline, checked above to stay off the axis between its ends
            _dot3(_arc_sub(_model_occ_revol_edge_midpoint(eg),p),u)>0.0 ?
                (positive=true) : (negative=true)
        end
    end
    positive && negative && throw(ArgumentError(
        "$caller: revolve profile crosses the revolution axis"))
    positive || negative || throw(ArgumentError(
        "$caller: revolve profile lies on the revolution axis"))
    return :planar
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
        full || dim==0 || _model_occ_revol_check_near_axis(kernel,id,dim,p,n,a,caller)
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
                    sw,kernel,id,p,n,a,Ma,loca,spec,kind,xp,caller)
                push!(out,(1,top));push!(out,(2,body))
                for tag in laterals
                    push!(out,(1,tag))
                end
            else
                top,body,laterals=kind===:disk ?
                    _model_occ_revol_disk!(m,kernel,sw,id,p,n,a,Ma,loca,
                        spec,caller) :
                    _model_occ_revol_planar!(sw,kernel,id,p,n,a,Ma,loca,
                        spec,caller)
                push!(out,(2,top));push!(out,(3,body))
                for tag in laterals
                    push!(out,(2,tag))
                end
            end
            swept[id]=first_out:length(out)
        end
        dim<2 && _model_occ_sweep_next_dim!(sw,kernel)
    end
    for (dimension,tag,id,_) in sw.pending
        _model_occ_bind_shape!(kernel,dimension,tag,id,sw.shapes[id])
    end
    merge!(kernel.explorer,xp)
    isempty(sw.pending) ||
        (kernel.next_shape=max(kernel.next_shape,sw.next_id))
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
    kernel.maxima[dimension+3]=maximum(
        (t for (d,t) in keys(kernel.bindings) if d==dimension);init=0)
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
