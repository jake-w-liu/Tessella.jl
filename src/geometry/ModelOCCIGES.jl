# `occ.importShapes` / `Merge` — IGES (.igs/.iges) import into the native
# OCC kernel. IGES carries no shared topology: a bounded face
# (143/144/114) or an MSBO (186 → 514 shell → 510 face → 508 loop →
# 504 edge list → 502 vertex list) stores its own boundary curves, and
# two coincident 3-D curves stay distinct entities. Rather than
# duplicating the STEP import machinery, this file materializes each
# IGES graph as a synthesized STEP-entity table — the same
# `EDGE_CURVE`/`EDGE_LOOP`/`ADVANCED_FACE`/`CLOSED_SHELL`/
# `MANIFOLD_SOLID_BREP` shapes — so the importer's edge records
# (line/circle/degenerate/NURBS), surface records (plane/cylinder/cone/
# sphere/torus/tensor_bspline), projected pcurves, and the shell
# validator's two-surface-per-curve certificate all apply unchanged.
#
# Binding scope matches OCC's `importShapes` result: standalone bounded
# faces and bare surfaces bind independently (unwelded, one face per
# IGES face entity), while inside one MSBO coincident vertices and
# shared edge-list members weld — the same contract STEP's shared
# EDGE_CURVEs give the shell validator. Duplicated seam curves inside
# one boundary (the coincident arc pairs OCC writes on a closed face)
# weld through a canonical geometry signature so the wire's seam pair
# shares one edge like STEP's SEAM_CURVE.
#
# Entity coverage is the IGES BRep core: 100 arcs, 110 lines, 126
# rational B-spline curves, 102 composites; 108/190 planes, 198 tori,
# 120 surfaces of revolution (parallel-line → cylinder, coplanar line
# crossing the axis once → cone, axial-plane circle → torus, every
# other generatrix or partial sweep → the exact NURBS revolve), 122
# tabulated cylinders (line → plane strip, arc extruded along its
# plane normal → cylinder, otherwise the exact NURBS extrusion), and
# 128 rational B-spline surfaces; 124 rigid-transform chains;
# 141/142/143/144/114 boundaries; 502/504/508/510/514/186 manifold
# topology; standalone 116 points; and CSG primitives 150/156/158/160
# bound through the OCC primitive adders. Conics (104), copious data
# (106), parametric splines (112), ruled (118) and offset (140)
# surfaces are explicit blockers.

# ── synthesized entity-graph state ────────────────────────────────────

mutable struct _OCCIgesCtx
    caller::String
    entities::Dict{Int,BRep.StepEntity}
    next_id::Int
    types::Dict{Int,Int}
    params::Dict{Int,Vector{Float64}}
    bad::Set{Int}
    transforms::Dict{Int,Int}
    forms::Dict{Int,Int}
    xf_cache::Dict{Int,Any}                  # de => (R,t)|nothing
    geom::Dict{Int,Int}                      # curve de => entity id
    geom_ends::Dict{Int,
        Tuple{NTuple{3,Float64},NTuple{3,Float64}}}
    surf::Dict{Int,Int}                      # surface de => entity id
    cp::Dict{NTuple{3,Float64},Int}          # pos => CARTESIAN_POINT
    dir::Dict{NTuple{3,Float64},Int}         # dir => DIRECTION
    plc::Dict{Any,Int}                       # frame => AXIS2_PLACEMENT_3D
    referenced::Set{Int}                     # des consumed by roots
end

function _OCCIgesCtx(types,params,bad,transforms,forms,caller)
    maxde=isempty(types) ? 0 : maximum(keys(types))
    return _OCCIgesCtx(caller,Dict{Int,BRep.StepEntity}(),maxde+1,
        types,params,bad,transforms,forms,
        Dict{Int,Any}(),Dict{Int,Int}(),
        Dict{Int,Tuple{NTuple{3,Float64},NTuple{3,Float64}}}(),
        Dict{Int,Int}(),Dict{NTuple{3,Float64},Int}(),
        Dict{NTuple{3,Float64},Int}(),Dict{Any,Int}(),Set{Int}())
end

# Per-binding-unit synthesis dedupe: one IGES face binds independently,
# an MSBO's whole graph shares vertices/edges (STEP shared-entity
# semantics). `snappable` marks boundary edges whose junction vertex may
# still be rewritten bitwise onto its successor's start.
struct _OCCIgesSynth
    vert::Dict{NTuple{3,Float64},Int}        # pos => VERTEX_POINT
    ecmap::Dict{Any,Int}                     # edge key => EDGE_CURVE
    snappable::Set{Int}
end
_OCCIgesSynth()=_OCCIgesSynth(Dict{NTuple{3,Float64},Int}(),
                              Dict{Any,Int}(),Set{Int}())

function _occ_iges_ent!(ctx::_OCCIgesCtx,kind::String,args)
    id=ctx.next_id;ctx.next_id+=1
    ent=BRep.StepEntity(id,kind,Any[args...])
    ctx.entities[id]=ent
    return ent
end

function _occ_iges_cp!(ctx::_OCCIgesCtx,p::NTuple{3,Float64})
    id=get(ctx.cp,p,nothing);id!==nothing && return id
    ent=_occ_iges_ent!(ctx,"CARTESIAN_POINT",("",[p[1],p[2],p[3]]))
    ctx.cp[p]=ent.id
    return ent.id
end

function _occ_iges_dir!(ctx::_OCCIgesCtx,d::NTuple{3,Float64})
    id=get(ctx.dir,d,nothing);id!==nothing && return id
    ent=_occ_iges_ent!(ctx,"DIRECTION",("",[d[1],d[2],d[3]]))
    ctx.dir[d]=ent.id
    return ent.id
end

function _occ_iges_plc!(ctx::_OCCIgesCtx,loc,axis,x)
    key=(loc,axis,x)
    id=get(ctx.plc,key,nothing);id!==nothing && return id
    ent=_occ_iges_ent!(ctx,"AXIS2_PLACEMENT_3D",
        ("",(:ref,_occ_iges_cp!(ctx,loc)),
         (:ref,_occ_iges_dir!(ctx,axis)),
         (:ref,_occ_iges_dir!(ctx,x))))
    ctx.plc[key]=ent.id
    return ent.id
end

function _occ_iges_vert!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                        p::NTuple{3,Float64})
    id=get(synth.vert,p,nothing);id!==nothing && return id
    ent=_occ_iges_ent!(ctx,"VERTEX_POINT",
        ("",(:ref,_occ_iges_cp!(ctx,p))))
    synth.vert[p]=ent.id
    return ent.id
end

# ── type-124 transforms ───────────────────────────────────────────────

# An entity's DE field-7 transform. OpenCASCADE's IGES reader applies the
# directly referenced matrix only and ignores that matrix's own DE-7
# pointer: Gmsh 4.15.2 places a line under rotate(90deg z) -> translate(10,0,0)
# at the rotation alone, (0,0,0)-(0,1,0), and the same holds for points,
# B-splines and surfaces of revolution, although IGES 5.3 section 4.21
# composes the chain. Gmsh parity is this reader's contract (the mesh
# path's UV-chart transform composes per the standard).
function _occ_iges_xf(ctx::_OCCIgesCtx,de::Int)
    haskey(ctx.xf_cache,de) && return ctx.xf_cache[de]
    xf=BRep._iges_de_transform(ctx.types,ctx.params,ctx.bad,ctx.transforms,
        de,ctx.caller)
    ctx.xf_cache[de]=xf
    return xf
end

_occ_iges_pt(ctx,de,p)=BRep._iges_xf_apply(_occ_iges_xf(ctx,de),p,true)
_occ_iges_dv(ctx,de,d)=BRep._iges_xf_apply(_occ_iges_xf(ctx,de),d,false)

# ── curve geometry entities ───────────────────────────────────────────

# Full knot vector → (multiplicities, distinct knots).
function _occ_iges_knot_mults(U::Vector{Float64})
    mults=Int[];knots=Float64[]
    i=1
    while i<=length(U)
        j=i
        while j<length(U) && U[j+1]==U[i];j+=1;end
        push!(mults,j-i+1);push!(knots,U[i]);i=j+1
    end
    return mults,knots
end

# NURBSCurve → B_SPLINE_CURVE_WITH_KNOTS or a rational COMPLEX entity.
function _occ_iges_bspline_curve_ent!(ctx::_OCCIgesCtx,nc::NURBS.NURBSCurve)
    prefs=Any[(:ref,_occ_iges_cp!(ctx,p)) for p in nc.controls]
    mults,knots=_occ_iges_knot_mults(nc.knots)
    if all(w->w==1.0,nc.weights)
        ent=_occ_iges_ent!(ctx,"B_SPLINE_CURVE_WITH_KNOTS",
            ("",nc.degree,prefs,".UNSPECIFIED.",".F.",".F.",
             mults,knots,".UNSPECIFIED."))
        return ent.id
    end
    bc=BRep.StepEntity(0,"B_SPLINE_CURVE",
        Any[nc.degree,prefs,".UNSPECIFIED.",".F.",".F."])
    bk=BRep.StepEntity(0,"B_SPLINE_CURVE_WITH_KNOTS",
        Any[mults,knots,".UNSPECIFIED."])
    br=BRep.StepEntity(0,"RATIONAL_B_SPLINE_CURVE",
        Any[Float64[w for w in nc.weights]])
    ent=_occ_iges_ent!(ctx,"COMPLEX",Any[bc,bk,br])
    return ent.id
end

# NURBSSurface → B_SPLINE_SURFACE_WITH_KNOTS or a rational COMPLEX
# entity. STEP control rows are u-major (outer index = u index).
function _occ_iges_bspline_surf_ent!(ctx::_OCCIgesCtx,
                                    ns::NURBS.NURBSSurface)
    nu,nv=size(ns.controls)
    rows=Any[Any[(:ref,_occ_iges_cp!(ctx,ns.controls[i,j]))
               for j in 1:nv] for i in 1:nu]
    umults,uknots=_occ_iges_knot_mults(ns.knots_u)
    vmults,vknots=_occ_iges_knot_mults(ns.knots_v)
    if all(w->w==1.0,ns.weights)
        ent=_occ_iges_ent!(ctx,"B_SPLINE_SURFACE_WITH_KNOTS",
            ("",ns.degree_u,ns.degree_v,rows,".UNSPECIFIED.",".F.",".F.",
             ".F.",umults,vmults,uknots,vknots,".UNSPECIFIED."))
        return ent.id
    end
    bs=BRep.StepEntity(0,"B_SPLINE_SURFACE",
        Any[ns.degree_u,ns.degree_v,rows,".UNSPECIFIED.",".F.",".F.",
            ".F."])
    bk=BRep.StepEntity(0,"B_SPLINE_SURFACE_WITH_KNOTS",
        Any[umults,vmults,uknots,vknots,".UNSPECIFIED."])
    br=BRep.StepEntity(0,"RATIONAL_B_SPLINE_SURFACE",
        Any[[[ns.weights[i,j] for j in 1:nv] for i in 1:nu]])
    ent=_occ_iges_ent!(ctx,"COMPLEX",Any[bs,bk,br])
    return ent.id
end

# An IGES 100 arc → NURBSCurve (quadratic rational spans ≤ 120 degrees,
# matching the canonical conic chart used by NURBS conversion).
function _occ_iges_arc_nurbs(C,X,n,r::Float64,ta::Float64,tb::Float64)
    caller="IGES arc"
    Y=BRep._brep_vcross(n,X)
    span=tb-ta
    span>0 || throw(ArgumentError("$caller: non-positive arc span"))
    nseg=max(1,ceil(Int,span/(2π/3)))
    step=span/nseg
    wc=cos(step/2)
    controls=NTuple{3,Float64}[];weights=Float64[];knots=Float64[]
    for k in 0:nseg-1
        a0,a1=ta+step*k,ta+step*(k+1);am=(a0+a1)/2
        p0=(C[1]+r*(cos(a0)*X[1]+sin(a0)*Y[1]),
            C[2]+r*(cos(a0)*X[2]+sin(a0)*Y[2]),
            C[3]+r*(cos(a0)*X[3]+sin(a0)*Y[3]))
        pm=(C[1]+(r/wc)*(cos(am)*X[1]+sin(am)*Y[1]),
            C[2]+(r/wc)*(cos(am)*X[2]+sin(am)*Y[2]),
            C[3]+(r/wc)*(cos(am)*X[3]+sin(am)*Y[3]))
        p1=(C[1]+r*(cos(a1)*X[1]+sin(a1)*Y[1]),
            C[2]+r*(cos(a1)*X[2]+sin(a1)*Y[2]),
            C[3]+r*(cos(a1)*X[3]+sin(a1)*Y[3]))
        if k==0
            push!(controls,p0,pm,p1);append!(weights,(1.0,wc,1.0))
            append!(knots,(a0,a0,a0))
        else
            push!(controls,pm,p1);append!(weights,(wc,1.0))
            append!(knots,(a0,a0))
        end
    end
    append!(knots,(tb,tb,tb))
    return NURBS.NURBSCurve(2,knots,controls,weights)
end

# A 126 record → (curve under its DE-7 transform, V0, V1). V0/V1 follow
# the control block, before the unit normal; they default to the curve's
# domain [u_(p+1), u_(m-p)], also for an unclamped knot vector.
function _occ_iges_bspline126(ctx::_OCCIgesCtx,de::Int)
    caller=ctx.caller
    rec=BRep._iges_rec(ctx.params,ctx.bad,de,caller)
    nc=BRep._iges_nurbs_curve(rec)
    nc===nothing && throw(ArgumentError(
        "$caller: IGES entity #$de is not a rational B-spline curve"))
    xf=_occ_iges_xf(ctx,de)
    if xf!==nothing
        controls=NTuple{3,Float64}[
            BRep._iges_xf_apply(xf,p,true) for p in nc.controls]
        nc=NURBS.NURBSCurve(nc.degree,nc.knots,controls,nc.weights)
    end
    n=length(nc.controls);nknots=length(nc.knots)
    i=8+nknots+n+3n
    lo,hi=nc.knots[nc.degree+1],nc.knots[end-nc.degree]
    v0=length(rec)>=i+1 ? rec[i] : lo
    v1=length(rec)>=i+1 ? rec[i+1] : hi
    (isfinite(v0) && isfinite(v1)) || throw(ArgumentError(
        "$caller: IGES B-spline curve #$de has a non-finite range"))
    v0=clamp(v0,lo,hi);v1=clamp(v1,lo,hi)
    v1>v0 || throw(ArgumentError(
        "$caller: IGES B-spline curve #$de has an empty range"))
    return nc,v0,v1
end

# A rigid DE-7 transform applied to a tensor surface's control net (exact:
# rational B-splines are affine invariant).
function _occ_iges_xf_surface(xf,ns::NURBS.NURBSSurface)
    xf===nothing && return ns
    controls=Matrix{NTuple{3,Float64}}(undef,size(ns.controls))
    for idx in eachindex(ns.controls)
        controls[idx]=BRep._iges_xf_apply(xf,ns.controls[idx],true)
    end
    return NURBS.NURBSSurface(ns.degree_u,ns.degree_v,ns.knots_u,ns.knots_v,
                              controls,ns.weights)
end

# The start point of a directrix/generatrix curve, under its own DE-7
# transform: a line's first point, an arc's start, a B-spline at V0.
function _occ_iges_curve_start(ctx::_OCCIgesCtx,de::Int)
    t=get(ctx.types,de,0);caller=ctx.caller
    t==110 && return first(_occ_iges_line_ends(ctx,de))
    if t==100
        rec=BRep._iges_rec(ctx.params,ctx.bad,de,caller)
        length(rec)>=8 || throw(ArgumentError(
            "$caller: IGES arc #$de is truncated"))
        return _occ_iges_pt(ctx,de,(rec[5],rec[6],rec[2]))
    elseif t==126
        nc,v0,_=_occ_iges_bspline126(ctx,de)
        return NURBS.nurbs_eval(nc,v0)
    end
    throw(ArgumentError(
        "$caller: IGES generatrix entity #$de has unsupported type $t"))
end

# Simple curve de → (geometry entity id, transformed stored endpoints).
# 102 expands at the edge layer so it is rejected here.
function _occ_iges_curve_geom!(ctx::_OCCIgesCtx,de::Int)
    id=get(ctx.geom,de,nothing)
    id!==nothing && return id,ctx.geom_ends[de]
    t=get(ctx.types,de,0);caller=ctx.caller
    rec=BRep._iges_rec(ctx.params,ctx.bad,de,caller)
    if t==110
        length(rec)>=7 || throw(ArgumentError(
            "$caller: IGES line #$de is truncated"))
        p1=_occ_iges_pt(ctx,de,(rec[2],rec[3],rec[4]))
        p2=_occ_iges_pt(ctx,de,(rec[5],rec[6],rec[7]))
        delta=BRep._brep_vsub(p2,p1)
        len=sqrt(BRep._brep_vdot(delta,delta))
        dir=len>0 ? BRep._brep_vunit(delta,caller) : (1.0,0.0,0.0)
        vec=_occ_iges_ent!(ctx,"VECTOR",
            ("",(:ref,_occ_iges_dir!(ctx,dir)),max(len,1.0)))
        ent=_occ_iges_ent!(ctx,"LINE",
            ("",(:ref,_occ_iges_cp!(ctx,p1)),(:ref,vec.id)))
        ends=(p1,p2)
    elseif t==100
        length(rec)>=8 || throw(ArgumentError(
            "$caller: IGES arc #$de is truncated"))
        zl,xc,yc,xs,ys,xe,ye=rec[2],rec[3],rec[4],
            rec[5],rec[6],rec[7],rec[8]
        all(isfinite,(zl,xc,yc,xs,ys,xe,ye)) || throw(ArgumentError(
            "$caller: IGES arc #$de is non-finite"))
        C=_occ_iges_pt(ctx,de,(xc,yc,zl))
        n=BRep._brep_vunit(_occ_iges_dv(ctx,de,(0.0,0.0,1.0)),caller)
        S=_occ_iges_pt(ctx,de,(xs,ys,zl))
        E=_occ_iges_pt(ctx,de,(xe,ye,zl))
        rs=BRep._brep_vsub(S,C);r=sqrt(BRep._brep_vdot(rs,rs))
        r>0 || throw(ArgumentError(
            "$caller: IGES arc #$de has zero radius"))
        X=BRep._brep_vunit(rs,caller)
        plc=_occ_iges_plc!(ctx,C,n,X)
        ent=_occ_iges_ent!(ctx,"CIRCLE",("",(:ref,plc),r))
        ends=(S,E)
    elseif t==126
        nc,v0,v1=_occ_iges_bspline126(ctx,de)
        ends=(NURBS.nurbs_eval(nc,v0),NURBS.nurbs_eval(nc,v1))
        id=_occ_iges_bspline_curve_ent!(ctx,nc)
        ctx.geom[de]=id;ctx.geom_ends[de]=ends
        return id,ends
    else
        throw(ArgumentError(
            "$caller: IGES curve entity #$de has unsupported type $t"))
    end
    ctx.geom[de]=ent.id;ctx.geom_ends[de]=ends
    return ent.id,ends
end

# The part of a NURBS curve over [a,b] ⊆ its domain as a clamped curve:
# Boehm insertion brings both ends to multiplicity p, after which the
# poles between them span exactly [a,b] (the same locus and parameter).
function _occ_iges_nurbs_segment(nc::NURBS.NURBSCurve,a::Float64,b::Float64)
    p=nc.degree
    c=nc
    for u in (a,b),_ in count(==(u),c.knots)+1:p
        c=_loft_nc_insert(c,u)
    end
    U=c.knots
    e=findlast(==(a),U);s2=findfirst(==(b),U)
    first_pole,last_pole=e-p,s2-1
    (first_pole==1 && last_pole==length(c.controls) &&
     e==p+1 && s2==length(U)-p) && return c
    knots=Float64[fill(a,p+1);U[e+1:s2-1];fill(b,p+1)]
    return NURBS.NURBSCurve(p,knots,c.controls[first_pole:last_pole],
                            c.weights[first_pole:last_pole])
end

# A generatrix de → NURBSCurve for the 120/122 tensor fallback, under the
# curve's own DE-7 transform and over its IGES range (a B-spline's
# [V0,V1], an arc from its start counterclockwise to its end).
function _occ_iges_generatrix_nurbs(ctx::_OCCIgesCtx,de::Int)
    t=get(ctx.types,de,0);caller=ctx.caller
    if t==110
        p1,p2=_occ_iges_line_ends(ctx,de)
        d=BRep._brep_vsub(p2,p1)
        len=sqrt(BRep._brep_vdot(d,d))
        len>0 || throw(ArgumentError(
            "$caller: IGES line #$de has zero length"))
        return NURBS.NURBSCurve(1,[0.0,0.0,len,len],[p1,p2],[1.0,1.0])
    elseif t==126
        nc,v0,v1=_occ_iges_bspline126(ctx,de)
        return _occ_iges_nurbs_segment(nc,v0,v1)
    elseif t==100
        rec=BRep._iges_rec(ctx.params,ctx.bad,de,caller)
        length(rec)>=8 || throw(ArgumentError(
            "$caller: IGES arc #$de is truncated"))
        zl,xc,yc,xs,ys,xe,ye=rec[2],rec[3],rec[4],
            rec[5],rec[6],rec[7],rec[8]
        C=_occ_iges_pt(ctx,de,(xc,yc,zl))
        n=BRep._brep_vunit(_occ_iges_dv(ctx,de,(0.0,0.0,1.0)),caller)
        S=_occ_iges_pt(ctx,de,(xs,ys,zl))
        E=_occ_iges_pt(ctx,de,(xe,ye,zl))
        rs=BRep._brep_vsub(S,C);r=sqrt(BRep._brep_vdot(rs,rs))
        r>0 || throw(ArgumentError(
            "$caller: IGES arc #$de has zero radius"))
        X=BRep._brep_vunit(rs,caller)
        Y=BRep._brep_vcross(n,X)
        re=BRep._brep_vsub(E,C)
        closed=sqrt(BRep._brep_vdot(BRep._brep_vsub(E,S),
                    BRep._brep_vsub(E,S)))<=1e-9*max(1.0,r)
        # Counterclockwise from S (angle 0) to E: atan2 lies in (-pi,pi],
        # so a sweep beyond pi wraps once (it was shortened to 2pi+2tb).
        tb=closed ? 2π : atan(BRep._brep_vdot(re,Y),BRep._brep_vdot(re,X))
        tb<=0 && (tb+=2π)
        return _occ_iges_arc_nurbs(C,X,n,r,0.0,tb)
    end
    throw(ArgumentError(
        "$caller: IGES generatrix entity #$de has unsupported type $t"))
end

# ── surface entities ──────────────────────────────────────────────────

# Exact revolution of a NURBSCurve generatrix about an axis over
# [sa,ea] (quadratic rational arcs in the sweep direction).
function _occ_iges_revolve_surface(gen::NURBS.NURBSCurve,A0,axis,
                                   sa::Float64,ea::Float64,caller)
    span=ea-sa
    (isfinite(span) && span>0) || throw(ArgumentError(
        "$caller: surface of revolution has a non-positive sweep"))
    nseg=max(1,ceil(Int,span/(2π/3)))
    step=span/nseg
    wc=cos(step/2)
    nu=2nseg+1;nv=length(gen.controls)
    C=Matrix{NTuple{3,Float64}}(undef,nu,nv)
    W=Matrix{Float64}(undef,nu,nv)
    for j in 1:nv
        P=gen.controls[j];w=gen.weights[j]
        axial=BRep._brep_vdot(BRep._brep_vsub(P,A0),axis)
        foot=(A0[1]+axis[1]*axial,A0[2]+axis[2]*axial,A0[3]+axis[3]*axial)
        rad=BRep._brep_vsub(P,foot)
        rho=sqrt(BRep._brep_vdot(rad,rad))
        udir=rho>0 ? BRep._brep_vunit(rad,caller) : (0.0,0.0,0.0)
        tdir=BRep._brep_vcross(axis,udir)
        for k in 0:nseg-1
            a0=sa+step*k;a1=sa+step*(k+1);am=(a0+a1)/2
            C[2k+1,j]=(foot[1]+rho*(cos(a0)*udir[1]+sin(a0)*tdir[1]),
                       foot[2]+rho*(cos(a0)*udir[2]+sin(a0)*tdir[2]),
                       foot[3]+rho*(cos(a0)*udir[3]+sin(a0)*tdir[3]))
            C[2k+2,j]=(foot[1]+(rho/wc)*(cos(am)*udir[1]+sin(am)*tdir[1]),
                       foot[2]+(rho/wc)*(cos(am)*udir[2]+sin(am)*tdir[2]),
                       foot[3]+(rho/wc)*(cos(am)*udir[3]+sin(am)*tdir[3]))
            W[2k+1,j]=w;W[2k+2,j]=w*wc
        end
        C[nu,j]=(foot[1]+rho*(cos(ea)*udir[1]+sin(ea)*tdir[1]),
                 foot[2]+rho*(cos(ea)*udir[2]+sin(ea)*tdir[2]),
                 foot[3]+rho*(cos(ea)*udir[3]+sin(ea)*tdir[3]))
        W[nu,j]=w
    end
    ku=Float64[]
    append!(ku,(sa,sa,sa))
    for k in 1:nseg-1
        append!(ku,(sa+step*k,sa+step*k))
    end
    append!(ku,(ea,ea,ea))
    return NURBS.NURBSSurface(2,gen.degree,ku,gen.knots,C,W)
end

# Exact extrusion of a NURBSCurve generatrix along displacement `d`.
function _occ_iges_extrude_surface(gen::NURBS.NURBSCurve,d)
    n=length(gen.controls)
    C=Matrix{NTuple{3,Float64}}(undef,n,2)
    W=Matrix{Float64}(undef,n,2)
    for i in 1:n
        P=gen.controls[i]
        C[i,1]=P
        C[i,2]=(P[1]+d[1],P[2]+d[2],P[3]+d[3])
        W[i,1]=gen.weights[i];W[i,2]=gen.weights[i]
    end
    return NURBS.NURBSSurface(gen.degree,1,gen.knots,
        [0.0,0.0,1.0,1.0],C,W)
end

function _occ_iges_plane_ent!(ctx::_OCCIgesCtx,loc,axis,x)
    plc=_occ_iges_plc!(ctx,loc,axis,x)
    return _occ_iges_ent!(ctx,"PLANE",("",(:ref,plc))).id
end

# A placement (location, axis, reference direction) given in an entity's
# definition space, mapped to model space by its rigid DE-7 transform.
function _occ_iges_xf_plc!(ctx::_OCCIgesCtx,xf,loc,axis,x)
    xf===nothing && return _occ_iges_plc!(ctx,loc,axis,x)
    caller=ctx.caller
    n=BRep._brep_vunit(BRep._iges_xf_apply(xf,axis,false),caller)
    return _occ_iges_plc!(ctx,BRep._iges_xf_apply(xf,loc,true),n,
        BRep._brep_ortho(BRep._iges_xf_apply(xf,x,false),n,caller))
end

# Point (116) / direction (123) readers — each record's own DE
# transform applies to its stored data.
function _occ_iges_point116(ctx::_OCCIgesCtx,de::Int)
    get(ctx.types,de,0)==116 || throw(ArgumentError(
        "$(ctx.caller): referenced entity #$de is not a Point " *
        "(type 116)"))
    rec=BRep._iges_rec(ctx.params,ctx.bad,de,ctx.caller)
    length(rec)>=4 || throw(ArgumentError(
        "$(ctx.caller): IGES point #$de is truncated"))
    return _occ_iges_pt(ctx,de,(rec[2],rec[3],rec[4]))
end

function _occ_iges_dir123(ctx::_OCCIgesCtx,de::Int)
    get(ctx.types,de,0)==123 || throw(ArgumentError(
        "$(ctx.caller): referenced entity #$de is not a Direction " *
        "(type 123)"))
    rec=BRep._iges_rec(ctx.params,ctx.bad,de,ctx.caller)
    length(rec)>=4 || throw(ArgumentError(
        "$(ctx.caller): IGES direction #$de is truncated"))
    return BRep._brep_vunit(_occ_iges_dv(ctx,de,
        (rec[2],rec[3],rec[4])),ctx.caller)
end

# Line (110) record → (p1,p2) transformed — the 120 axis reader.
function _occ_iges_line_ends(ctx::_OCCIgesCtx,de::Int)
    get(ctx.types,de,0)==110 || throw(ArgumentError(
        "$(ctx.caller): referenced entity #$de is not a Line " *
        "(type 110)"))
    rec=BRep._iges_rec(ctx.params,ctx.bad,de,ctx.caller)
    length(rec)>=7 || throw(ArgumentError(
        "$(ctx.caller): IGES line #$de is truncated"))
    return _occ_iges_pt(ctx,de,(rec[2],rec[3],rec[4])),
           _occ_iges_pt(ctx,de,(rec[5],rec[6],rec[7]))
end

function _occ_iges_surface_ent!(ctx::_OCCIgesCtx,de::Int;
                                bounded_root::Bool=false)
    id=get(ctx.surf,de,nothing);id!==nothing && return id
    t=get(ctx.types,de,0);caller=ctx.caller
    rec=BRep._iges_rec(ctx.params,ctx.bad,de,caller)
    if t==108
        length(rec)>=5 || throw(ArgumentError(
            "$caller: IGES plane #$de is truncated"))
        nrm=(rec[2],rec[3],rec[4]);dval=rec[5]
        (all(isfinite,nrm) && isfinite(dval)) || throw(ArgumentError(
            "$caller: IGES plane #$de is non-finite"))
        nlen=sqrt(BRep._brep_vdot(nrm,nrm))
        nlen>0 || throw(ArgumentError(
            "$caller: IGES plane #$de has a zero normal"))
        n=(nrm[1]/nlen,nrm[2]/nlen,nrm[3]/nlen)
        loc=(n[1]*dval/nlen,n[2]*dval/nlen,n[3]*dval/nlen)
        xf=_occ_iges_xf(ctx,de)
        loc=BRep._iges_xf_apply(xf,loc,true)
        n=BRep._brep_vunit(BRep._iges_xf_apply(xf,n,false),caller)
        id=_occ_iges_plane_ent!(ctx,loc,n,BRep._brep_default_x(n,caller))
    elseif t==190
        length(rec)>=3 || throw(ArgumentError(
            "$caller: IGES plane surface #$de is truncated"))
        pde=BRep._iges_param_int(rec,2,caller,"plane surface point")
        nde=BRep._iges_param_int(rec,3,caller,"plane surface normal")
        loc=_occ_iges_point116(ctx,pde)
        n=_occ_iges_dir123(ctx,nde)
        x=length(rec)>=4 && rec[4]!=0 ?
            BRep._brep_ortho(_occ_iges_dir123(ctx,
                BRep._iges_param_int(rec,4,caller,
                    "plane surface reference direction")),n,caller) :
            BRep._brep_default_x(n,caller)
        id=_occ_iges_ent!(ctx,"PLANE",
            ("",(:ref,_occ_iges_xf_plc!(ctx,_occ_iges_xf(ctx,de),loc,n,x)))).id
    elseif t==198
        length(rec)>=5 || throw(ArgumentError(
            "$caller: IGES toroidal surface #$de is truncated"))
        pde=BRep._iges_param_int(rec,2,caller,"torus center")
        ade=BRep._iges_param_int(rec,3,caller,"torus axis")
        C=_occ_iges_point116(ctx,pde)
        n=_occ_iges_dir123(ctx,ade)
        R,r=rec[4],rec[5]
        (isfinite(R) && isfinite(r) && R>0 && r>0) || throw(ArgumentError(
            "$caller: toroidal surface #$de radii must be positive"))
        r<R || throw(ArgumentError(
            "$caller: toroidal surface #$de is not a ring torus"))
        x=length(rec)>=6 && rec[6]!=0 ?
            BRep._brep_ortho(_occ_iges_dir123(ctx,
                BRep._iges_param_int(rec,6,caller,
                    "torus reference direction")),n,caller) :
            BRep._brep_default_x(n,caller)
        plc=_occ_iges_xf_plc!(ctx,_occ_iges_xf(ctx,de),C,n,x)
        id=_occ_iges_ent!(ctx,"TOROIDAL_SURFACE",
            ("",(:ref,plc),R,r)).id
    elseif t==120
        id=_occ_iges_surf120!(ctx,de,rec;bounded_root=bounded_root)
    elseif t==122
        id=_occ_iges_surf122!(ctx,de,rec;bounded_root=bounded_root)
    elseif t==128
        ns=_occ_iges_xf_surface(_occ_iges_xf(ctx,de),
            BRep._iges_nurbs_surface(rec))
        id=_occ_iges_bspline_surf_ent!(ctx,ns)
    else
        throw(ArgumentError(
            "$caller: IGES surface entity #$de has unsupported " *
            "type $t"))
    end
    ctx.surf[de]=id
    return id
end

# Type 120 surface of revolution: a full 2π sweep classifies into the
# analytic records when the generatrix allows (line parallel to the
# axis → cylinder, coplanar line crossing the axis once → cone, circle
# in an axial plane → torus); every other generatrix or partial sweep
# produces the exact NURBS revolve. A bare root (`bounded_root`) binds
# the analytic record only when it is closed in both directions (a
# torus); every other generatrix takes the tensor revolve whose
# natural domain is the (sweep × generatrix) box.
#
# The axis and generatrix are read in the 120's definition space (each
# under its own DE-7 transform); the 120's own transform then maps the
# surface to model space, as OpenCASCADE moves the revolved face by it
# (a Gmsh-written cone lies under diag(1,-1,-1)).
function _occ_iges_surf120!(ctx::_OCCIgesCtx,de::Int,rec;
                            bounded_root::Bool=false)
    caller=ctx.caller
    length(rec)>=5 || throw(ArgumentError(
        "$caller: surface of revolution #$de is truncated"))
    lde=BRep._iges_param_int(rec,2,caller,"revolution axis")
    gde=BRep._iges_param_int(rec,3,caller,"revolution generatrix")
    sa,ea=rec[4],rec[5]
    (isfinite(sa) && isfinite(ea) && ea>sa) || throw(ArgumentError(
        "$caller: surface of revolution #$de has an invalid sweep"))
    xf=_occ_iges_xf(ctx,de)
    p1,p2=_occ_iges_line_ends(ctx,lde)
    axis=BRep._brep_vunit(BRep._brep_vsub(p2,p1),caller)
    A0=p1
    full=abs(ea-sa-2π)<=1e-9*max(1.0,abs(ea-sa))
    gt=get(ctx.types,gde,0)
    tol=1e-9
    if full && gt==110 && !bounded_root
        g1,g2=_occ_iges_line_ends(ctx,gde)
        gd=BRep._brep_vsub(g2,g1)
        glen=sqrt(BRep._brep_vdot(gd,gd))
        glen>0 || throw(ArgumentError(
            "$caller: revolution #$de generatrix has zero length"))
        ghat=(gd[1]/glen,gd[2]/glen,gd[3]/glen)
        cr=BRep._brep_vcross(ghat,axis)
        cn=sqrt(BRep._brep_vdot(cr,cr))
        rel=BRep._brep_vsub(g1,A0)
        if cn<=tol*glen
            # Generatrix parallel to the axis → cylinder.
            axial=BRep._brep_vdot(rel,axis)
            rad=BRep._brep_vsub(rel,(axis[1]*axial,axis[2]*axial,
                                    axis[3]*axial))
            rho=sqrt(BRep._brep_vdot(rad,rad))
            rho>tol || throw(ArgumentError(
                "$caller: revolution #$de generatrix lies on its axis"))
            loc=(A0[1]+axis[1]*axial,A0[2]+axis[2]*axial,
                 A0[3]+axis[3]*axial)
            X=BRep._brep_vunit(rad,caller)
            plc=_occ_iges_xf_plc!(ctx,xf,loc,axis,X)
            return _occ_iges_ent!(ctx,"CYLINDRICAL_SURFACE",
                ("",(:ref,plc),rho)).id
        end
        ndir=(cr[1]/cn,cr[2]/cn,cr[3]/cn)
        skew=abs(BRep._brep_vdot(rel,ndir))
        if skew<=tol*max(1.0,sqrt(BRep._brep_vdot(rel,rel)))
            # Coplanar non-parallel — a cone whose apex is the
            # generatrix/axis intersection.
            tstar=BRep._brep_vdot(
                BRep._brep_vcross(BRep._brep_vsub(A0,g1),axis),cr)/(cn*cn)
            apex=(g1[1]+ghat[1]*tstar,g1[2]+ghat[2]*tstar,
                  g1[3]+ghat[3]*tstar)
            h1=BRep._brep_vdot(BRep._brep_vsub(g1,apex),axis)
            h2=BRep._brep_vdot(BRep._brep_vsub(g2,apex),axis)
            sgn=h1>tol && h2>tol ? 1.0 :
                h1<-tol && h2<-tol ? -1.0 : 0.0
            if sgn!=0.0
                ax=sgn>0 ? axis : (-axis[1],-axis[2],-axis[3])
                alpha=atan(cn,abs(BRep._brep_vdot(ghat,axis)))
                mid=BRep._brep_vsub(
                    ((g1[1]+g2[1])/2,(g1[2]+g2[2])/2,(g1[3]+g2[3])/2),
                    apex)
                X=BRep._brep_ortho(mid,ax,caller)
                plc=_occ_iges_xf_plc!(ctx,xf,apex,ax,X)
                return _occ_iges_ent!(ctx,"CONICAL_SURFACE",
                    ("",(:ref,plc),0.0,alpha)).id
            end
        end
    elseif full && gt==100
        grec=BRep._iges_rec(ctx.params,ctx.bad,gde,caller)
        length(grec)>=8 || throw(ArgumentError(
            "$caller: generatrix arc #$gde is truncated"))
        zl,xc,yc=grec[2],grec[3],grec[4]
        C=_occ_iges_pt(ctx,gde,(xc,yc,zl))
        an=BRep._brep_vunit(_occ_iges_dv(ctx,gde,(0.0,0.0,1.0)),caller)
        S=_occ_iges_pt(ctx,gde,(grec[5],grec[6],zl))
        E=_occ_iges_pt(ctx,gde,(grec[7],grec[8],zl))
        rad=BRep._brep_vsub(S,C);rl=sqrt(BRep._brep_vdot(rad,rad))
        rl>0 || throw(ArgumentError(
            "$caller: generatrix arc #$gde has zero radius"))
        ctol=1e-7*max(1.0,rl,sqrt(BRep._brep_vdot(C,C)))
        # A bare-root natural wire covers the whole tube, so the torus
        # classification requires a closed generatrix; a partial arc
        # takes the tensor revolve (its own bounded v-domain).
        closed=sqrt(BRep._brep_vdot(BRep._brep_vsub(E,S),
                    BRep._brep_vsub(E,S)))<=ctol
        if (!bounded_root || closed) &&
           abs(BRep._brep_vdot(axis,an))<=1e-7 &&
           abs(BRep._brep_vdot(BRep._brep_vsub(A0,C),an))<=ctol
            # Circle in an axial plane → torus (a partial arc sweeps a
            # toroidal band over the same surface record).
            rel=BRep._brep_vsub(C,A0)
            axial=BRep._brep_vdot(rel,axis)
            radial=BRep._brep_vsub(rel,(axis[1]*axial,axis[2]*axial,
                                        axis[3]*axial))
            R=sqrt(BRep._brep_vdot(radial,radial))
            if R>rl+ctol
                center=(A0[1]+axis[1]*axial,A0[2]+axis[2]*axial,
                        A0[3]+axis[3]*axial)
                X=BRep._brep_vunit(radial,caller)
                plc=_occ_iges_xf_plc!(ctx,xf,center,axis,X)
                return _occ_iges_ent!(ctx,"TOROIDAL_SURFACE",
                    ("",(:ref,plc),R,rl)).id
            elseif R<=ctol && !bounded_root
                # An arc centred on the axis sweeps a sphere (a Gmsh-written
                # sphere, hemisphere or cap): the analytic record gives the
                # exact box and the analytic seam and pole pcurves.
                center=(A0[1]+axis[1]*axial,A0[2]+axis[2]*axial,
                        A0[3]+axis[3]*axial)
                plc=_occ_iges_xf_plc!(ctx,xf,center,axis,
                    BRep._brep_default_x(axis,caller))
                return _occ_iges_ent!(ctx,"SPHERICAL_SURFACE",
                    ("",(:ref,plc),rl)).id
            end
        end
    end
    gen=_occ_iges_generatrix_nurbs(ctx,gde)
    ns=_occ_iges_revolve_surface(gen,A0,axis,sa,ea,caller)
    return _occ_iges_bspline_surf_ent!(ctx,_occ_iges_xf_surface(xf,ns))
end

# Type 122 tabulated cylinder: a line generatrix gives a plane strip,
# an arc extruded along its plane normal gives a cylinder; everything
# else is the exact NURBS extrusion of the generatrix. A bare root
# always binds the extruded tensor — its natural domain is bounded
# where the analytic plane/cylinder records are not.
#
# IGES 5.3 §4.19: the generatrix runs from the directrix's start point to
# L=(LX,LY,LZ), both in the 122's definition space (the directrix under
# its own DE-7 transform); the 122's own transform then maps the surface
# to model space. L read as the displacement itself tilted every strip.
function _occ_iges_surf122!(ctx::_OCCIgesCtx,de::Int,rec;
                            bounded_root::Bool=false)
    caller=ctx.caller
    length(rec)>=5 || throw(ArgumentError(
        "$caller: tabulated cylinder #$de is truncated"))
    gde=BRep._iges_param_int(rec,2,caller,
        "tabulated cylinder generatrix")
    L=(rec[3],rec[4],rec[5])
    all(isfinite,L) || throw(ArgumentError(
        "$caller: tabulated cylinder #$de has a non-finite generatrix " *
        "end point"))
    xf=_occ_iges_xf(ctx,de)
    disp=BRep._brep_vsub(L,_occ_iges_curve_start(ctx,gde))
    dlen=sqrt(BRep._brep_vdot(disp,disp))
    (isfinite(dlen) && dlen>0) || throw(ArgumentError(
        "$caller: tabulated cylinder #$de has a zero-length generatrix"))
    dhat=(disp[1]/dlen,disp[2]/dlen,disp[3]/dlen)
    gt=get(ctx.types,gde,0)
    tol=1e-9
    if !bounded_root && gt==110
        g1,g2=_occ_iges_line_ends(ctx,gde)
        gd=BRep._brep_vsub(g2,g1)
        glen=sqrt(BRep._brep_vdot(gd,gd))
        glen>0 || throw(ArgumentError(
            "$caller: tabulated cylinder #$de generatrix has zero " *
            "length"))
        ghat=(gd[1]/glen,gd[2]/glen,gd[3]/glen)
        n=BRep._brep_vcross(ghat,dhat)
        nn=sqrt(BRep._brep_vdot(n,n))
        nn>tol || throw(ArgumentError(
            "$caller: tabulated cylinder #$de sweeps along its own " *
            "generatrix — degenerate surface"))
        n=(n[1]/nn,n[2]/nn,n[3]/nn)
        return _occ_iges_ent!(ctx,"PLANE",
            ("",(:ref,_occ_iges_xf_plc!(ctx,xf,g1,n,ghat)))).id
    elseif !bounded_root && gt==100
        grec=BRep._iges_rec(ctx.params,ctx.bad,gde,caller)
        length(grec)>=8 || throw(ArgumentError(
            "$caller: generatrix arc #$gde is truncated"))
        zl,xc,yc=grec[2],grec[3],grec[4]
        C=_occ_iges_pt(ctx,gde,(xc,yc,zl))
        an=BRep._brep_vunit(_occ_iges_dv(ctx,gde,(0.0,0.0,1.0)),caller)
        S=_occ_iges_pt(ctx,gde,(grec[5],grec[6],zl))
        rad=BRep._brep_vsub(S,C);rl=sqrt(BRep._brep_vdot(rad,rad))
        rl>0 || throw(ArgumentError(
            "$caller: generatrix arc #$gde has zero radius"))
        if abs(BRep._brep_vdot(dhat,an))>=1.0-1e-7
            sgn=BRep._brep_vdot(dhat,an)>0 ? 1.0 : -1.0
            ax=(sgn*dhat[1],sgn*dhat[2],sgn*dhat[3])
            X=BRep._brep_vunit(rad,caller)
            plc=_occ_iges_xf_plc!(ctx,xf,C,ax,X)
            return _occ_iges_ent!(ctx,"CYLINDRICAL_SURFACE",
                ("",(:ref,plc),rl)).id
        end
    end
    gen=_occ_iges_generatrix_nurbs(ctx,gde)
    ns=_occ_iges_extrude_surface(gen,disp)
    return _occ_iges_bspline_surf_ent!(ctx,_occ_iges_xf_surface(xf,ns))
end

# ── edges and boundary loops ──────────────────────────────────────────

# Geometric identity of a line or arc segment traversed pa→pb, for the
# seam weld: its kind, ends, the point halfway along it (complementary
# semicircles share their ends but not this point) and, for an arc, its
# circle. `nothing` for B-splines, which weld by entity only.
function _occ_iges_segment_probe(ctx::_OCCIgesCtx,cent::Int,pa,pb)
    ent=ctx.entities[cent]
    if ent.kind=="LINE"
        mid=((pa[1]+pb[1])/2,(pa[2]+pb[2])/2,(pa[3]+pb[3])/2)
        return (kind=:line,pa=pa,pb=pb,mid=mid,center=mid,r=0.0,
                n=(0.0,0.0,0.0))
    elseif ent.kind=="CIRCLE"
        plc=BRep._deref_entity(ctx.entities,ent.args[2])
        C=BRep._deref_point(ctx.entities,plc.args[2])
        n=BRep._deref_direction(ctx.entities,plc.args[3])
        X=BRep._deref_direction(ctx.entities,plc.args[4])
        Y=BRep._brep_vcross(n,X)
        r=Float64(ent.args[3])
        angle(p)=(d=BRep._brep_vsub(p,C);
            atan(BRep._brep_vdot(d,Y),BRep._brep_vdot(d,X)))
        # an IGES arc runs counterclockwise about n from its start
        ta=angle(pa)
        sweep=_model_occ_vertices_coincide(pa,pb) ? 2π :
            mod(angle(pb)-ta,2π)
        sm,cm=sincos(ta+sweep/2)
        mid=(C[1]+r*(cm*X[1]+sm*Y[1]),C[2]+r*(cm*X[2]+sm*Y[2]),
             C[3]+r*(cm*X[3]+sm*Y[3]))
        return (kind=:circle,pa=pa,pb=pb,mid=mid,center=C,r=r,n=n)
    end
    return nothing
end

function _occ_iges_edge_probe(ctx::_OCCIgesCtx,ecid::Int)
    ec=ctx.entities[ecid]
    return _occ_iges_segment_probe(ctx,ec.args[4][2],
        BRep._step_vertex_point(ctx.entities,ec.args[2]),
        BRep._step_vertex_point(ctx.entities,ec.args[3]))
end

# Weld cells: the line/arc EDGE_CURVEs of one binding unit are filed in
# `synth.ecmap` under (:weld, cell, k) by the cell of their halfway point
# ((:weld, cell, 0) holds the count), so a probe compares only the edges of
# the 27 neighbouring cells — coincident points lie within one cell.
_occ_iges_weld_cell(p)=(floor(p[1]/1e-5),floor(p[2]/1e-5),floor(p[3]/1e-5))

function _occ_iges_weld_file!(synth::_OCCIgesSynth,ecid::Int,probe)
    cell=_occ_iges_weld_cell(probe.mid)
    k=get(synth.ecmap,(:weld,cell,0),0)+1
    synth.ecmap[(:weld,cell,0)]=k
    synth.ecmap[(:weld,cell,k)]=ecid
    return nothing
end

# The existing edge this segment duplicates, as (ecid, rev), or nothing:
# the same kind and circle, the same halfway point and both ends (either
# order) within Precision::Confusion — the kernel's vertex-weld rule.
# `rev` follows the traversal: an open copy is reversed when it starts at
# the edge's end, a closed one when its circle turns the other way.
function _occ_iges_weld_find(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,probe)
    near=_model_occ_vertices_coincide
    c=_occ_iges_weld_cell(probe.mid)
    for dx in -1.0:1.0,dy in -1.0:1.0,dz in -1.0:1.0
        cell=(c[1]+dx,c[2]+dy,c[3]+dz)
        for k in 1:get(synth.ecmap,(:weld,cell,0),0)
            ecid=synth.ecmap[(:weld,cell,k)]
            rec=_occ_iges_edge_probe(ctx,ecid)
            (rec.kind===probe.kind && near(rec.mid,probe.mid)) || continue
            if rec.kind===:circle
                (near(rec.center,probe.center) &&
                 abs(rec.r-probe.r)<=_OCC_CONFUSION &&
                 _occ_modulus(BRep._brep_vcross(rec.n,probe.n))<=1e-9) ||
                    continue
            end
            if near(probe.pa,probe.pb)
                near(rec.pa,probe.pa) || continue
                return ecid,BRep._brep_vdot(rec.n,probe.n)<0
            elseif near(rec.pa,probe.pa) && near(rec.pb,probe.pb)
                return ecid,false
            elseif near(rec.pa,probe.pb) && near(rec.pb,probe.pa)
                return ecid,true
            end
        end
    end
    return nothing
end

# One (edge_curve_id, rev) use for a simple curve de bounded by pa→pb
# (transformed positions). `key` names an explicit shared edge (an edge
# list entry, a UV segment); otherwise a line or arc that duplicates an
# earlier edge of this binding unit — the coincident seam copies OCC
# writes for a closed face — reuses that edge in its own direction, and a
# B-spline reuses the edge of its own entity.
function _occ_iges_edge_use!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                            de::Int,pa,pb;key=nothing,rev::Bool=false,
                            snappable::Bool=true)
    newedge(cent)=_occ_iges_ent!(ctx,"EDGE_CURVE",
        ("",(:ref,_occ_iges_vert!(ctx,synth,pa)),
         (:ref,_occ_iges_vert!(ctx,synth,pb)),(:ref,cent),".T.")).id
    if key!==nothing
        ecid=get(synth.ecmap,key,nothing)
        if ecid===nothing
            cent,_=_occ_iges_curve_geom!(ctx,de)
            ecid=newedge(cent);synth.ecmap[key]=ecid
            snappable && push!(synth.snappable,ecid)
        end
        return (ecid,rev)
    end
    cent,_=_occ_iges_curve_geom!(ctx,de)
    probe=_occ_iges_segment_probe(ctx,cent,pa,pb)
    hit=probe===nothing ? get(synth.ecmap,(:entity,de),nothing) :
        _occ_iges_weld_find(ctx,synth,probe)
    if hit!==nothing
        ecid,reused_rev=hit isa Int ? (hit,false) : hit
        # a shared edge keeps its vertices (no closing-junction rewrite)
        delete!(synth.snappable,ecid)
        return (ecid,reused_rev)
    end
    ecid=newedge(cent)
    probe===nothing ? (synth.ecmap[(:entity,de)]=ecid) :
        _occ_iges_weld_file!(synth,ecid,probe)
    snappable && push!(synth.snappable,ecid)
    return (ecid,rev)
end

# A synthetic LINE edge for curves that have no entity (UV-chart
# boundaries mapped through a Form-1 plane frame).
function _occ_iges_line_edge_use!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                                  pa,pb,key)
    ecid=get(synth.ecmap,key,nothing)
    if ecid===nothing
        delta=BRep._brep_vsub(pb,pa)
        len=sqrt(BRep._brep_vdot(delta,delta))
        dir=len>0 ? BRep._brep_vunit(delta,ctx.caller) : (1.0,0.0,0.0)
        vec=_occ_iges_ent!(ctx,"VECTOR",
            ("",(:ref,_occ_iges_dir!(ctx,dir)),max(len,1.0)))
        cent=_occ_iges_ent!(ctx,"LINE",
            ("",(:ref,_occ_iges_cp!(ctx,pa)),(:ref,vec.id)))
        ec=_occ_iges_ent!(ctx,"EDGE_CURVE",
            ("",(:ref,_occ_iges_vert!(ctx,synth,pa)),
             (:ref,_occ_iges_vert!(ctx,synth,pb)),(:ref,cent.id),".T."))
        ecid=ec.id;synth.ecmap[key]=ecid
    end
    return (ecid,false)
end

# A vertex list (502) entry's point, under the list's own transform.
function _occ_iges_502_point(ctx::_OCCIgesCtx,vde::Int,idx::Int)
    get(ctx.types,vde,0)==502 || throw(ArgumentError(
        "$(ctx.caller): edge references #$vde which is not a Vertex " *
        "List (type 502)"))
    rec=BRep._iges_rec(ctx.params,ctx.bad,vde,ctx.caller)
    # compare the index, not 3idx (a huge index wrapped negative and read
    # the record out of bounds)
    (1<=idx<=(length(rec)-2)÷3) || throw(ArgumentError(
        "$(ctx.caller): vertex list #$vde is truncated at index $idx"))
    base=3+3*(idx-1)
    return _occ_iges_pt(ctx,vde,(rec[base],rec[base+1],rec[base+2]))
end

# Expand nested composites once, in use order, before any edge construction.
# Repeated uses are legal. Revisiting an active composite is a cycle.
function _occ_iges_curve102_members(ctx::_OCCIgesCtx,de::Int)
    active=Set{Int}()
    members=Int[]
    visits=0
    function expand(id)
        visits+=1
        visits<=BRep._BREP_MAX_SURFACE_NODES || throw(ArgumentError(
            "$(ctx.caller): IGES composite expansion exceeds the import limit"))
        if get(ctx.types,id,0)!=102
            push!(members,id)
            return
        end
        id in active && throw(ArgumentError(
            "$(ctx.caller): cyclic IGES composite curve #$id"))
        length(active)<128 || throw(ArgumentError(
            "$(ctx.caller): IGES composite nesting exceeds 128"))
        push!(active,id)
        rec=BRep._iges_rec(ctx.params,ctx.bad,id,ctx.caller)
        n=BRep._iges_param_int(rec,2,ctx.caller,"composite member count")
        1<=n<=length(rec)-2 || throw(ArgumentError(
            "$(ctx.caller): composite curve #$id is empty or truncated"))
        for k in 1:n
            expand(BRep._iges_param_int(rec,2+k,ctx.caller,"composite member"))
        end
        delete!(active,id)
        return
    end
    expand(de)
    return members
end

# A 504 edge-list member → uses (a composite member expands).
function _occ_iges_edge504_uses!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                                ede::Int,ndx::Int)
    erec=BRep._iges_rec(ctx.params,ctx.bad,ede,ctx.caller)
    (1<=ndx<=(length(erec)-2)÷5) || throw(ArgumentError(
        "$(ctx.caller): edge list #$ede is truncated at edge $ndx"))
    base=3+5*(ndx-1)
    cde=BRep._iges_param_int(erec,base,ctx.caller,"edge curve")
    svp=BRep._iges_param_int(erec,base+1,ctx.caller,
        "edge start vertex list")
    svi=BRep._iges_param_int(erec,base+2,ctx.caller,"edge start vertex")
    tvp=BRep._iges_param_int(erec,base+3,ctx.caller,
        "edge end vertex list")
    tvi=BRep._iges_param_int(erec,base+4,ctx.caller,"edge end vertex")
    sv=_occ_iges_502_point(ctx,svp,svi)
    tv=_occ_iges_502_point(ctx,tvp,tvi)
    if get(ctx.types,cde,0)==102
        uses=Tuple{Int,Bool}[]
        members=_occ_iges_curve102_members(ctx,cde)
        prev=nothing
        for (mi,mde) in enumerate(members)
            pa,pb=_occ_iges_curve_geom!(ctx,mde)[2]
            pa=prev===nothing ? (mi==1 ? sv : pa) : prev
            pb=mi==length(members) ? tv : pb
            push!(uses,_occ_iges_edge_use!(ctx,synth,mde,pa,pb;
                key=(:e504,ede,ndx,mi),snappable=false))
            prev=pb
        end
        return uses
    end
    return [_occ_iges_edge_use!(ctx,synth,cde,sv,tv;
        key=(:e504,ede,ndx),snappable=false)]
end

# Whether a parameter-space curve is lines only (110, or composites of
# them), the curves a 190 chart wire carries.
function _occ_iges_uv_lines(ctx::_OCCIgesCtx,de::Int)
    t=get(ctx.types,de,0)
    t==110 && return true
    t==102 || return false
    return all(m->get(ctx.types,m,0)==110,_occ_iges_curve102_members(ctx,de))
end

# UV-only boundary (a 142 with no model curve) → straight model-space
# edges through a Form-1 190 chart — the `_iges_plane_uv_*` semantics of
# the mesh path, mapped to EDGE_CURVEs instead of a vertex ring.
function _occ_iges_uv_wire_uses!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                                bde::Int,pde::Int,surf_de::Int)
    caller=ctx.caller
    st=get(ctx.types,surf_de,0)
    st==190 || throw(ArgumentError(
        "$caller: UV-only boundary #$bde needs a Form-1 plane surface " *
        "base — entity #$surf_de has type $st"))
    # The chart frame takes the plane's own matrix only, as `_occ_iges_xf`
    # places the plane (a 124's DE-7 pointer does not chain in OCC).
    transforms=Dict(de=>xf for (de,xf) in ctx.transforms
                    if get(ctx.types,de,0)!=124)
    context=(;forms=ctx.forms,transforms)
    origin,x,y=BRep._iges_plane_uv_frame(ctx.types,ctx.params,ctx.bad,
        surf_de,caller,context)
    segments=BRep._iges_plane_uv_segments(ctx.types,ctx.params,ctx.bad,
        pde,caller,context,Set{Int}())
    uses=Tuple{Int,Bool}[]
    prev_end=nothing
    for (a,b) in segments
        pa=(origin[1]+a[1]*x[1]+a[2]*y[1],
            origin[2]+a[1]*x[2]+a[2]*y[2],
            origin[3]+a[1]*x[3]+a[2]*y[3])
        pb=(origin[1]+b[1]*x[1]+b[2]*y[1],
            origin[2]+b[1]*x[2]+b[2]*y[2],
            origin[3]+b[1]*x[3]+b[2]*y[3])
        prev_end!==nothing && (pa=prev_end)
        prev_end=pb
        push!(uses,_occ_iges_line_edge_use!(ctx,synth,pa,pb,
            (:uv,bde,length(uses)+1)))
    end
    return uses
end

# The traversal start/end vertex positions of one (ecid,rev) use.
function _occ_iges_use_ends(ctx,use)
    ecid,rev=use
    ec=ctx.entities[ecid]
    pa=BRep._step_vertex_point(ctx.entities,ec.args[2])
    pb=BRep._step_vertex_point(ctx.entities,ec.args[3])
    return rev ? (pb,pa) : (pa,pb)
end
_occ_iges_use_end(ctx,use)=_occ_iges_use_ends(ctx,use)[2]

# Simple curve de → uses, snapping pa onto `prev_end` when the junction
# is within tolerance (files that round-trip endpoints separately).
function _occ_iges_member_uses!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                               de::Int;prev_end=nothing)
    t=get(ctx.types,de,0);caller=ctx.caller
    if t==102
        uses=Tuple{Int,Bool}[]
        pe=prev_end
        for mde in _occ_iges_curve102_members(ctx,de)
            more=_occ_iges_member_uses!(ctx,synth,mde;prev_end=pe)
            pe=isempty(more) ? pe : _occ_iges_use_end(ctx,more[end])
            append!(uses,more)
        end
        return uses
    elseif t in (110,100,126)
        _,(pa,pb)=_occ_iges_curve_geom!(ctx,de)
        if prev_end!==nothing
            tol=1e-7*max(1.0,BRep._poly_scale(
                NTuple{3,Float64}[prev_end,pa,pb]))
            BRep._pt_close(prev_end,pa,tol) && (pa=prev_end)
        end
        return [_occ_iges_edge_use!(ctx,synth,de,pa,pb)]
    end
    throw(ArgumentError(
        "$caller: IGES boundary references entity #$de — only Line " *
        "(110), Arc (100), B-spline (126) and Composite (102) curves " *
        "bind as OCC edges (saw type $t)"))
end

# Resolve one boundary/loop entity de to ordered (ecid,rev) uses.
# A 142 or 141 that reaches itself again (its model-space curve or a
# member pointing back) is a cycle; recursing on it overflowed the stack.
function _occ_iges_boundary_uses!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                                 de::Int;expected_surface::Int=0,
                                 prev_end=nothing,active=Set{Int}())
    de in active && throw(ArgumentError(
        "$(ctx.caller): IGES boundary #$de refers back to itself"))
    length(active)<128 || throw(ArgumentError(
        "$(ctx.caller): IGES boundary #$de nests deeper than 128 levels"))
    push!(active,de)
    try
        return _occ_iges_boundary_step!(ctx,synth,de,expected_surface,
                                        prev_end,active)
    finally
        delete!(active,de)
    end
end

function _occ_iges_boundary_step!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                                  de::Int,expected_surface::Int,prev_end,
                                  active::Set{Int})
    t=get(ctx.types,de,0);caller=ctx.caller
    rec=BRep._iges_rec(ctx.params,ctx.bad,de,caller)
    if t==142
        length(rec)>=6 || throw(ArgumentError(
            "$caller: curve-on-surface #$de is truncated"))
        surf=BRep._iges_param_int(rec,3,caller,
            "curve-on-surface surface")
        (expected_surface==0 || surf==expected_surface) ||
            throw(ArgumentError(
            "$caller: curve-on-surface #$de binds surface #$surf, " *
            "expected #$expected_surface"))
        pde=BRep._iges_param_int(rec,4,caller,"parametric curve")
        cde=BRep._iges_param_int(rec,5,caller,"model-space curve")
        # PREF=1 names the parameter-space curve as the one to use, and
        # OpenCASCADE's reader takes it (read.surfacecurve.mode 0): on a
        # 190 Form-1 plane its chart carries it, under the plane's own
        # matrix (the model curves of brep_plane190_chain_model_box.igs lie
        # where the chain would put them, Gmsh 4.15.2 uses the chart).
        (rec[6]==1 && pde!=0 && get(ctx.types,surf,0)==190 &&
         get(ctx.forms,surf,0)==1 && _occ_iges_uv_lines(ctx,pde)) &&
            return _occ_iges_uv_wire_uses!(ctx,synth,de,pde,surf)
        cde!=0 && return _occ_iges_boundary_uses!(ctx,synth,cde;
            prev_end=prev_end,active=active)
        pde!=0 || throw(ArgumentError(
            "$caller: curve-on-surface #$de carries neither a " *
            "model-space nor a parametric curve"))
        return _occ_iges_uv_wire_uses!(ctx,synth,de,pde,surf)
    elseif t==141
        length(rec)>=5 || throw(ArgumentError(
            "$caller: boundary #$de is truncated"))
        if expected_surface!=0
            BRep._iges_param_int(rec,4,caller,"boundary surface")==
                expected_surface || throw(ArgumentError(
                "$caller: boundary #$de does not bind its declared " *
                "face surface"))
        end
        nb=BRep._iges_param_int(rec,5,caller,"boundary curve count")
        uses=Tuple{Int,Bool}[];i=6
        for _ in 1:nb
            length(rec)>=i+2 || throw(ArgumentError(
                "$caller: boundary #$de is truncated"))
            mde=BRep._iges_param_int(rec,i,caller,"boundary curve")
            mflag=BRep._iges_param_int(rec,i+1,caller,
                "boundary curve orientation")
            npc=BRep._iges_param_int(rec,i+2,caller,
                "boundary parameter-curve count")
            npc>=0 || throw(ArgumentError(
                "$caller: boundary #$de has a negative parameter " *
                "count"))
            i+=3+npc
            mflag in (1,2) || throw(ArgumentError(
                "$caller: boundary #$de uses orientation flag $mflag"))
            part=_occ_iges_boundary_uses!(ctx,synth,mde;
                prev_end=isempty(uses) ? prev_end :
                    _occ_iges_use_end(ctx,uses[end]),active=active)
            mflag==2 && (part=reverse!([(e,!r) for (e,r) in part]))
            append!(uses,part)
        end
        isempty(uses) && throw(ArgumentError(
            "$caller: boundary #$de is empty"))
        return uses
    elseif t==508
        length(rec)>=3 || throw(ArgumentError(
            "$caller: loop #$de is truncated"))
        n=BRep._iges_param_int(rec,2,caller,"loop edge count")
        uses=Tuple{Int,Bool}[];i=3
        for _ in 1:n
            length(rec)>=i+4 || throw(ArgumentError(
                "$caller: loop #$de is truncated"))
            typ=BRep._iges_param_int(rec,i,caller,"loop entry type")
            ede=BRep._iges_param_int(rec,i+1,caller,"loop edge list")
            ndx=BRep._iges_param_int(rec,i+2,caller,"loop edge index")
            of=BRep._iges_param_int(rec,i+3,caller,
                "loop edge orientation")
            npc=BRep._iges_param_int(rec,i+4,caller,
                "loop parameter-curve count")
            npc>=0 || throw(ArgumentError(
                "$caller: loop #$de has a negative parameter count"))
            i+=5+2*npc
            length(rec)>=i-1 || throw(ArgumentError(
                "$caller: loop #$de is truncated"))
            typ==0 || throw(ArgumentError(
                "$caller: loop #$de uses non-edge entries " *
                "(type $typ)"))
            get(ctx.types,ede,0)==504 || throw(ArgumentError(
                "$caller: loop #$de edge #$ede is not an Edge List " *
                "(type 504)"))
            of in (0,1) || throw(ArgumentError(
                "$caller: loop #$de uses edge orientation $of"))
            for (ecid,srev) in
                    _occ_iges_edge504_uses!(ctx,synth,ede,ndx)
                push!(uses,(ecid,of==0 ? !srev : srev))
            end
        end
        isempty(uses) && throw(ArgumentError(
            "$caller: loop #$de is empty"))
        return uses
    elseif t in (102,110,100,126)
        return _occ_iges_member_uses!(ctx,synth,de;prev_end=prev_end)
    end
    throw(ArgumentError(
        "$caller: IGES boundary entity #$de has unsupported type $t"))
end

# Snap the closing junction of a uses list onto its first vertex when
# they coincide within tolerance but differ bitwise — the ring path's
# exact chain check compares tuples with `==`.
function _occ_iges_snap_close!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                             uses::Vector{Tuple{Int,Bool}})
    n=length(uses)
    n<2 && return uses
    first_start=_occ_iges_use_ends(ctx,uses[1])[1]
    last_end=_occ_iges_use_ends(ctx,uses[end])[2]
    last_end==first_start && return uses
    tol=1e-7*max(1.0,BRep._poly_scale(
        NTuple{3,Float64}[first_start,last_end]))
    BRep._pt_close(last_end,first_start,tol) || return uses
    ecid,rev=uses[end]
    ecid in synth.snappable || return uses
    ec=ctx.entities[ecid]
    pa=BRep._step_vertex_point(ctx.entities,ec.args[2])
    pb=BRep._step_vertex_point(ctx.entities,ec.args[3])
    # The traversal end is `pb` for a forward use, `pa` reversed.
    na,nb=rev ? (first_start,pb) : (pa,first_start)
    ec2=_occ_iges_ent!(ctx,"EDGE_CURVE",
        ("",(:ref,_occ_iges_vert!(ctx,synth,na)),
         (:ref,_occ_iges_vert!(ctx,synth,nb)),
         (:ref,ec.args[4][2]),".T."))
    uses[end]=(ec2.id,rev)
    return uses
end

# Ring positions for a uses list — the containment certificate
# `BRep._brep_face_outer_wire_order` consumes.
function _occ_iges_uses_ring(ctx,uses)
    ring=NTuple{3,Float64}[]
    for use in uses
        push!(ring,_occ_iges_use_ends(ctx,use)[1])
    end
    return ring
end

# Synthesize FACE_(OUTER_)BOUND/EDGE_LOOP/ORIENTED_EDGE entities around
# a uses list; returns the bound entity id.
function _occ_iges_loop_bound!(ctx::_OCCIgesCtx,uses;outer::Bool)
    oes=Any[]
    for (ecid,rev) in uses
        oe=_occ_iges_ent!(ctx,"ORIENTED_EDGE",
            ("",nothing,nothing,(:ref,ecid),rev ? ".F." : ".T."))
        push!(oes,(:ref,oe.id))
    end
    loop=_occ_iges_ent!(ctx,"EDGE_LOOP",("",oes))
    return _occ_iges_ent!(ctx,
        outer ? "FACE_OUTER_BOUND" : "FACE_BOUND",
        ("",(:ref,loop.id),".T.")).id
end

# The points where a surface collapses a whole parameter line — the pole
# of a revolve whose generatrix touches its axis (a sphere, an apex cone)
# or a cone's apex.
function _occ_iges_surface_poles(ctx::_OCCIgesCtx,surf_ent::Int)
    ent=ctx.entities[surf_ent]
    poles=NTuple{3,Float64}[]
    if ent.kind=="CONICAL_SURFACE" && Float64(ent.args[3])==0.0
        plc=BRep._deref_entity(ctx.entities,ent.args[2])
        push!(poles,BRep._deref_point(ctx.entities,plc.args[2]))
    elseif ent.kind=="SPHERICAL_SURFACE"
        plc=BRep._deref_entity(ctx.entities,ent.args[2])
        C=BRep._deref_point(ctx.entities,plc.args[2])
        z=BRep._deref_direction(ctx.entities,plc.args[3])
        r=Float64(ent.args[3])
        push!(poles,ntuple(i->C[i]+r*z[i],3),ntuple(i->C[i]-r*z[i],3))
    elseif ent.kind in ("B_SPLINE_SURFACE_WITH_KNOTS","COMPLEX")
        ns=BRep._step_nurbs_surface(ent,ctx.entities)
        ns===nothing && return poles
        for (fixed,knots,p) in ((:u,ns.knots_u,ns.degree_u),
                                (:v,ns.knots_v,ns.degree_v)),
                value in (knots[p+1],knots[end-p])
            side=_occ_iges_iso_curve(ns,fixed,value).controls
            all(q->_model_occ_vertices_coincide(q,side[1]),side) &&
                push!(poles,side[1])
        end
    end
    return poles
end

# A wire through a pole meets it at two different chart points, so
# OpenCASCADE's reader adds a degenerate edge there (Gmsh 4.15.2 reads a
# Gmsh-written sphere's seam pair with one at each pole); without it the
# sphere's chart wire did not close and meshing threw in insert_segment!.
# The degenerate use is a closed LINE edge at the junction vertex, which
# the STEP importer binds as its pole connector.
function _occ_iges_pole_uses!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                              uses::Vector{Tuple{Int,Bool}},poles)
    isempty(poles) && return uses
    # a use that is itself a pole edge: a closed LINE (a degenerate edge)
    # or a B-spline whose poles all coincide (a natural chart's collapsed
    # side)
    collapsed(use)=begin
        a,b=_occ_iges_use_ends(ctx,use)
        _model_occ_vertices_coincide(a,b) || return false
        curve=ctx.entities[ctx.entities[use[1]].args[4][2]]
        curve.kind=="LINE" && return true
        nc=BRep._step_nurbs_curve(curve,ctx.entities)
        nc!==nothing &&
            all(q->_model_occ_vertices_coincide(q,a),nc.controls)
    end
    out=Tuple{Int,Bool}[]
    n=length(uses)
    for (i,use) in enumerate(uses)
        push!(out,use)
        next=uses[mod1(i+1,n)]
        q=_occ_iges_use_end(ctx,use)
        any(p->_model_occ_vertices_coincide(q,p),poles) || continue
        (collapsed(use) || collapsed(next)) && continue
        vid=_occ_iges_vert!(ctx,synth,q)
        vec=_occ_iges_ent!(ctx,"VECTOR",
            ("",(:ref,_occ_iges_dir!(ctx,(1.0,0.0,0.0))),1.0))
        line=_occ_iges_ent!(ctx,"LINE",
            ("",(:ref,_occ_iges_cp!(ctx,q)),(:ref,vec.id)))
        push!(out,(_occ_iges_ent!(ctx,"EDGE_CURVE",
            ("",(:ref,vid),(:ref,vid),(:ref,line.id),".T.")).id,false))
    end
    return out
end

# Synthesize one ADVANCED_FACE over `surf_ent` from per-loop uses
# lists; `outer` is the designated outer loop index (0 → resolve by
# containment). `sense` is the ADVANCED_FACE same_sense flag.
function _occ_iges_synth_face!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                               surf_ent::Int,loop_uses;outer::Int=1,
                               sense::Bool=true)
    for uses in loop_uses
        _occ_iges_snap_close!(ctx,synth,uses)
    end
    if outer==0 && length(loop_uses)>1
        rings=[_occ_iges_uses_ring(ctx,u) for u in loop_uses]
        ordered=BRep._brep_face_outer_wire_order(rings,ctx.caller)
        idx=findfirst(==(first(ordered)),rings)
        outer=idx===nothing ? 1 : idx
    end
    poles=_occ_iges_surface_poles(ctx,surf_ent)
    loop_uses=[_occ_iges_pole_uses!(ctx,synth,uses,poles)
               for uses in loop_uses]
    bounds=Any[]
    for (i,uses) in enumerate(loop_uses)
        isempty(uses) && throw(ArgumentError(
            "$(ctx.caller): IGES face has an empty boundary loop"))
        push!(bounds,(:ref,_occ_iges_loop_bound!(ctx,uses;
            outer=i==outer)))
    end
    fe=_occ_iges_ent!(ctx,"ADVANCED_FACE",
        ("",bounds,(:ref,surf_ent),sense ? ".T." : ".F."))
    return fe
end

# ── natural-domain wires ──────────────────────────────────────────────

# Iso-curve extraction on a knot-plane boundary: collapsing the control
# net in homogeneous space at `value` is exact.
function _occ_iges_iso_curve(ns::NURBS.NURBSSurface,fixed::Symbol,
                             value::Float64)
    nu,nv=size(ns.controls)
    if fixed===:u
        basis=[NURBS.bspline_basis(i,ns.degree_u,ns.knots_u,value)
               for i in 1:nu]
        controls=NTuple{3,Float64}[];weights=Float64[]
        for j in 1:nv
            hp=(0.0,0.0,0.0);hw=0.0
            for i in 1:nu
                b=basis[i]*ns.weights[i,j]
                hp=(hp[1]+b*ns.controls[i,j][1],
                    hp[2]+b*ns.controls[i,j][2],
                    hp[3]+b*ns.controls[i,j][3])
                hw+=b
            end
            hw>0 || throw(ArgumentError(
                "IGES import: degenerate iso-curve weight"))
            push!(controls,(hp[1]/hw,hp[2]/hw,hp[3]/hw))
            push!(weights,hw)
        end
        return NURBS.NURBSCurve(ns.degree_v,ns.knots_v,controls,weights)
    else
        basis=[NURBS.bspline_basis(j,ns.degree_v,ns.knots_v,value)
               for j in 1:nv]
        controls=NTuple{3,Float64}[];weights=Float64[]
        for i in 1:nu
            hp=(0.0,0.0,0.0);hw=0.0
            for j in 1:nv
                b=basis[j]*ns.weights[i,j]
                hp=(hp[1]+b*ns.controls[i,j][1],
                    hp[2]+b*ns.controls[i,j][2],
                    hp[3]+b*ns.controls[i,j][3])
                hw+=b
            end
            hw>0 || throw(ArgumentError(
                "IGES import: degenerate iso-curve weight"))
            push!(controls,(hp[1]/hw,hp[2]/hw,hp[3]/hw))
            push!(weights,hw)
        end
        return NURBS.NURBSCurve(ns.degree_u,ns.knots_u,controls,weights)
    end
end

# Natural (u,v)-box boundary of a tensor_bspline surface entity —
# four iso-curves wound CCW in parameter space.
function _occ_iges_natural_uses!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                                surf_ent_id::Int)
    ent=ctx.entities[surf_ent_id]
    ns=BRep._step_nurbs_surface(ent,ctx.entities)
    ns===nothing && throw(ArgumentError(
        "$(ctx.caller): natural-boundary synthesis needs a B-spline " *
        "surface (saw $(ent.kind) #$surf_ent_id)"))
    # the patch's domain [u_(p+1), u_(m-p)], also for unclamped knots
    u0,u1=ns.knots_u[ns.degree_u+1],ns.knots_u[end-ns.degree_u]
    v0,v1=ns.knots_v[ns.degree_v+1],ns.knots_v[end-ns.degree_v]
    function viso(value,pa,pb)
        nc=_occ_iges_iso_curve(ns,:v,value)
        cid=_occ_iges_bspline_curve_ent!(ctx,nc)
        _occ_iges_ent!(ctx,"EDGE_CURVE",
            ("",(:ref,_occ_iges_vert!(ctx,synth,pa)),
             (:ref,_occ_iges_vert!(ctx,synth,pb)),
             (:ref,cid),".T.")).id
    end
    function uiso(value,pa,pb)
        nc=_occ_iges_iso_curve(ns,:u,value)
        cid=_occ_iges_bspline_curve_ent!(ctx,nc)
        _occ_iges_ent!(ctx,"EDGE_CURVE",
            ("",(:ref,_occ_iges_vert!(ctx,synth,pa)),
             (:ref,_occ_iges_vert!(ctx,synth,pb)),
             (:ref,cid),".T.")).id
    end
    p(u,v)=NURBS.nurbs_eval(ns,u,v)
    e_v0=viso(v0,p(u0,v0),p(u1,v0))
    e_v1=viso(v1,p(u0,v1),p(u1,v1))
    e_u0=uiso(u0,p(u0,v0),p(u0,v1))
    e_u1=uiso(u1,p(u1,v0),p(u1,v1))
    # Periodic seam welding: an iso-curve pair collapses to one edge used
    # in both directions only when the exact seam certificate (Bernstein
    # bounds over the whole domain, as for BREP natural faces) closes it.
    # Nine samples welded u=0 and u=1 of seam_gap128.igs although they are
    # 30.93 apart at v=1/16 (Gmsh 4.15.2 keeps 4 curves).
    patch=(patch=_ModelNURBSSurface(:bspline,ns),)
    _model_nurbs_patch_seam_period(patch,1)>0 && (e_u1=e_u0)
    _model_nurbs_patch_seam_period(patch,2)>0 && (e_v1=e_v0)
    # CCW in (u,v): v0 forward, u1 forward, v1 reversed, u0 reversed.
    return Tuple{Int,Bool}[(e_v0,false),(e_u1,false),
                            (e_v1,true),(e_u0,true)]
end

# Natural wire of a full torus: the rim (outer equator) and meridian
# (u=0 tube circle), each closed circle used in both directions — the
# same seam-pair structure the importer's periodic-wire handling
# expects.
function _occ_iges_torus_natural!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                                  surf_ent_id::Int)
    caller=ctx.caller
    ent=ctx.entities[surf_ent_id]
    refs=[a for a in ent.args if a isa Tuple && a[1]===:ref]
    plc=BRep._deref_entity(ctx.entities,refs[1])
    loc,n,X,Y=_occ_import_placement(ctx.entities,plc,caller)
    R=Float64(ent.args[3]);r=Float64(ent.args[4])
    # Outer equator circle: center on the axis at the torus center,
    # radius R+r, in the X-Y plane.
    vp=(loc[1]+(R+r)*X[1],loc[2]+(R+r)*X[2],loc[3]+(R+r)*X[3])
    rim_ent=_occ_iges_ent!(ctx,"CIRCLE",
        ("",(:ref,_occ_iges_plc!(ctx,loc,n,X)),R+r))
    vid=_occ_iges_vert!(ctx,synth,vp)
    rim=_occ_iges_ent!(ctx,"EDGE_CURVE",
        ("",(:ref,vid),(:ref,vid),(:ref,rim_ent.id),".T."))
    # u=0 meridian: circle of radius r about the tube center
    # loc+R·X, in the plane spanned by X and n (normal n×X).
    merC=(loc[1]+R*X[1],loc[2]+R*X[2],loc[3]+R*X[3])
    tdir=BRep._brep_vcross(n,X)
    mer_ent=_occ_iges_ent!(ctx,"CIRCLE",
        ("",(:ref,_occ_iges_plc!(ctx,merC,tdir,X)),r))
    vm=(merC[1]+r*X[1],merC[2]+r*X[2],merC[3]+r*X[3])
    vid2=_occ_iges_vert!(ctx,synth,vm)
    mer=_occ_iges_ent!(ctx,"EDGE_CURVE",
        ("",(:ref,vid2),(:ref,vid2),(:ref,mer_ent.id),".T."))
    # Wire: rim fwd, meridian fwd, rim rev, meridian rev.
    return Tuple{Int,Bool}[(rim.id,false),(mer.id,false),
                            (rim.id,true),(mer.id,true)]
end

# ── face/solid entry resolution ───────────────────────────────────────

# A 144 trimmed surface → (surf_de, loop_uses | :natural, outer_index).
function _occ_iges_face144_loops!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                                 de::Int)
    caller=ctx.caller
    rec=BRep._iges_rec(ctx.params,ctx.bad,de,caller)
    length(rec)>=5 || throw(ArgumentError(
        "$caller: trimmed surface #$de is truncated"))
    surf_de=BRep._iges_param_int(rec,2,caller,"trimmed surface base")
    n1=BRep._iges_param_int(rec,3,caller,"outer-boundary flag")
    n2=BRep._iges_param_int(rec,4,caller,"inner-boundary count")
    n2>=0 || throw(ArgumentError(
        "$caller: trimmed surface #$de has a negative inner count"))
    length(rec)>=5+n2 || throw(ArgumentError(
        "$caller: trimmed surface #$de is truncated"))
    get(ctx.types,surf_de,0)!=0 || throw(ArgumentError(
        "$caller: trimmed surface #$de references missing surface " *
        "#$surf_de"))
    n1 in (0,1) || throw(ArgumentError(
        "$caller: trimmed surface #$de outer-boundary flag $n1 " *
        "is invalid"))
    if n1==0
        n2==0 || throw(ArgumentError(
            "$caller: trimmed surface #$de has inner wires without " *
            "an outer wire"))
        return surf_de,:natural,1
    end
    pto=BRep._iges_param_int(rec,5,caller,"outer boundary")
    pto!=0 || throw(ArgumentError(
        "$caller: trimmed surface #$de has no outer boundary"))
    loops=Vector{Tuple{Int,Bool}}[
        _occ_iges_boundary_uses!(ctx,synth,pto;
            expected_surface=surf_de)]
    for k in 1:n2
        pti=BRep._iges_param_int(rec,5+k,caller,"inner boundary")
        pti!=0 || throw(ArgumentError(
            "$caller: trimmed surface #$de has a null inner boundary"))
        push!(loops,_occ_iges_boundary_uses!(ctx,synth,pti;
            expected_surface=surf_de))
    end
    return surf_de,loops,1
end

# A 143/114 bounded surface → (surf_de, loop_uses, outer_index).
function _occ_iges_bounded_loops!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                                 de::Int)
    caller=ctx.caller
    rec=BRep._iges_rec(ctx.params,ctx.bad,de,caller)
    length(rec)>=4 || throw(ArgumentError(
        "$caller: bounded surface #$de is truncated"))
    surf_de=BRep._iges_param_int(rec,3,caller,"bounded surface base")
    nb=BRep._iges_param_int(rec,4,caller,
        "bounded surface boundary count")
    (nb>=1 && length(rec)>=4+nb) || throw(ArgumentError(
        "$caller: bounded surface #$de has no boundaries"))
    get(ctx.types,surf_de,0)!=0 || throw(ArgumentError(
        "$caller: bounded surface #$de references missing surface " *
        "#$surf_de"))
    loops=Vector{Tuple{Int,Bool}}[]
    for k in 1:nb
        bde=BRep._iges_param_int(rec,4+k,caller,
            "bounded surface boundary")
        push!(loops,_occ_iges_boundary_uses!(ctx,synth,bde;
            expected_surface=surf_de))
    end
    return surf_de,loops,length(loops)>1 ? 0 : 1
end

# A 510 face → (surf_de, loop_uses, outer_index).
function _occ_iges_face510_loops!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                                 de::Int)
    caller=ctx.caller
    rec=BRep._iges_rec(ctx.params,ctx.bad,de,caller)
    length(rec)>=4 || throw(ArgumentError(
        "$caller: face #$de is truncated"))
    surf_de=BRep._iges_param_int(rec,2,caller,"face surface")
    n=BRep._iges_param_int(rec,3,caller,"face loop count")
    of=BRep._iges_param_int(rec,4,caller,"face outer-loop flag")
    n>=1 || throw(ArgumentError("$caller: face #$de has no loops"))
    n==1 || of in (0,1) || throw(ArgumentError(
        "$caller: face #$de has an invalid outer-loop flag $of"))
    length(rec)>=4+n || throw(ArgumentError(
        "$caller: face #$de is truncated"))
    get(ctx.types,surf_de,0)!=0 || throw(ArgumentError(
        "$caller: face #$de references missing surface #$surf_de"))
    loops=Vector{Tuple{Int,Bool}}[]
    for k in 1:n
        lde=BRep._iges_param_int(rec,4+k,caller,"face loop")
        push!(loops,_occ_iges_boundary_uses!(ctx,synth,lde;
            expected_surface=surf_de))
    end
    # Flag 1 → the first loop is the designated outer; flag 0 →
    # resolve by containment (matches `BRep._iges_face510`).
    outer=n==1 ? 1 : (of==1 ? 1 : 0)
    return surf_de,loops,outer
end

# Whether the synthesized surface of IGES surface entity `de` turns its
# normal the IGES way. OpenCASCADE orients a 120 face by dS/dt x dS/dtheta
# (t along the generatrix, theta about the axis) and a 122 face by
# dS/du x dS/dv (directrix tangent x generatrix): Gmsh 4.15.2 reports the
# outward normal of a Gmsh-written sphere and the inward one of a half
# revolve whose line runs along its axis direction. The tensor revolve
# runs (theta,t), the opposite turn, and the analytic records carry their
# own outward normals, so those are compared at a point of the surface.
function _occ_iges_surface_agrees(ctx::_OCCIgesCtx,de::Int,surf_ent::Int)
    t=get(ctx.types,de,0)
    t in (120,122) || return true
    ent=ctx.entities[surf_ent]
    tensor=ent.kind in ("B_SPLINE_SURFACE_WITH_KNOTS","COMPLEX")
    # the IGES point and normal (model space), and the record's own normal
    caller=ctx.caller
    rec=BRep._iges_rec(ctx.params,ctx.bad,de,caller)
    xf=_occ_iges_xf(ctx,de)
    if t==120
        tensor && return false
        p1,p2=_occ_iges_line_ends(ctx,BRep._iges_param_int(rec,2,caller,
            "revolution axis"))
        a=BRep._brep_vunit(BRep._brep_vsub(p2,p1),caller)
        gen=_occ_iges_generatrix_nurbs(ctx,BRep._iges_param_int(rec,3,caller,
            "revolution generatrix"))
        lo,hi=gen.knots[gen.degree+1],gen.knots[end-gen.degree]
        point,tangent,_=_model_occ_curve_d2(_ModelOCCNURBSCurve(:bspline,gen),
            lo/2+hi/2)
        # rotate to the start angle (Rodrigues) about the axis through p1
        sn,cs=sincos(rec[4])
        turn(v)=(c=BRep._brep_vcross(a,v);d=BRep._brep_vdot(a,v);
            ntuple(i->v[i]*cs+c[i]*sn+a[i]*d*(1-cs),3))
        rel=turn(BRep._brep_vsub(point,p1))
        P=(p1[1]+rel[1],p1[2]+rel[2],p1[3]+rel[3])
        St=turn(tangent);Sθ=BRep._brep_vcross(a,rel)
        normal=BRep._brep_vcross(BRep._iges_xf_apply(xf,St,false),
                                 BRep._iges_xf_apply(xf,Sθ,false))
    else
        tensor && return true
        gde=BRep._iges_param_int(rec,2,caller,"tabulated cylinder generatrix")
        start=_occ_iges_curve_start(ctx,gde)
        gt=get(ctx.types,gde,0)
        tangent=if gt==110
            q1,q2=_occ_iges_line_ends(ctx,gde);BRep._brep_vsub(q2,q1)
        else                                    # 100: counterclockwise
            grec=BRep._iges_rec(ctx.params,ctx.bad,gde,caller)
            C=_occ_iges_pt(ctx,gde,(grec[3],grec[4],grec[2]))
            BRep._brep_vcross(_occ_iges_dv(ctx,gde,(0.0,0.0,1.0)),
                              BRep._brep_vsub(start,C))
        end
        d=BRep._brep_vsub((rec[3],rec[4],rec[5]),start)
        P=start
        normal=BRep._brep_vcross(BRep._iges_xf_apply(xf,tangent,false),
                                 BRep._iges_xf_apply(xf,d,false))
    end
    P=BRep._iges_xf_apply(xf,P,true)
    plc=BRep._deref_entity(ctx.entities,ent.args[2])
    loc,axis,_,_=_occ_import_placement(ctx.entities,plc,caller)
    rel=BRep._brep_vsub(P,loc)
    h=BRep._brep_vdot(rel,axis)
    radial=(rel[1]-h*axis[1],rel[2]-h*axis[2],rel[3]-h*axis[3])
    own=if ent.kind=="PLANE"
        axis
    elseif ent.kind=="CYLINDRICAL_SURFACE"
        radial
    elseif ent.kind=="CONICAL_SURFACE"
        r=BRep._brep_vunit(radial,caller);ta=tan(Float64(ent.args[4]))
        (r[1]-ta*axis[1],r[2]-ta*axis[2],r[3]-ta*axis[3])
    elseif ent.kind=="TOROIDAL_SURFACE"
        r=BRep._brep_vunit(radial,caller);R=Float64(ent.args[3])
        BRep._brep_vsub(rel,(R*r[1],R*r[2],R*r[3]))
    elseif ent.kind=="SPHERICAL_SURFACE"
        rel
    else
        throw(ArgumentError("$caller: IGES surface #$de is synthesized as " *
            "an unexpected $(ent.kind)"))
    end
    return BRep._brep_vdot(normal,own)>0
end

# The ADVANCED_FACE id of one IGES face over `surf_de`: its loops' uses,
# or the surface's natural wire (`loops === :natural`). `sense` is relative
# to the IGES surface's normal.
function _occ_iges_face_entity!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                                surf_de::Int,loops,outer::Int,sense::Bool)
    caller=ctx.caller
    surf_ent=_occ_iges_surface_ent!(ctx,surf_de)
    sense=sense==_occ_iges_surface_agrees(ctx,surf_de,surf_ent)
    if loops===:natural
        ent=ctx.entities[surf_ent]
        uses=if ent.kind in ("B_SPLINE_SURFACE_WITH_KNOTS","COMPLEX")
            _occ_iges_natural_uses!(ctx,synth,surf_ent)
        elseif ent.kind=="TOROIDAL_SURFACE"
            _occ_iges_torus_natural!(ctx,synth,surf_ent)
        else
            throw(ArgumentError(
                "$caller: IGES face on surface #$surf_de keeps its " *
                "natural boundary — unsupported on a $(ent.kind) base"))
        end
        loops=[uses];outer=1
    end
    return _occ_iges_synth_face!(ctx,synth,surf_ent,loops;outer=outer,
        sense=sense).id
end

# The ADVANCED_FACE ids of a 514 shell's faces, synthesized in `synth`
# (one binding unit: its edge-list members and vertices weld). `sflag` is
# the shell's orientation flag (1 for a free shell).
function _occ_iges_shell_faces!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                                sde::Int,sflag::Int)
    caller=ctx.caller
    srec=BRep._iges_rec(ctx.params,ctx.bad,sde,caller)
    nf=BRep._iges_param_int(srec,2,caller,"shell face count")
    (nf>=1 && length(srec)>=2+2nf) || throw(ArgumentError(
        "$caller: shell #$sde is empty or truncated"))
    faces=Int[]
    for k in 1:nf
        fde=BRep._iges_param_int(srec,2+2k-1,caller,"shell face")
        fof=BRep._iges_param_int(srec,2+2k,caller,
            "shell face orientation")
        get(ctx.types,fde,0)==510 || throw(ArgumentError(
            "$caller: shell #$sde member #$fde is not a Face " *
            "(type 510)"))
        fof in (0,1) || throw(ArgumentError(
            "$caller: shell #$sde uses face orientation $fof"))
        flip=xor(fof==1,sflag==1)
        surf_de,loops,outer=_occ_iges_face510_loops!(ctx,synth,fde)
        push!(faces,_occ_iges_face_entity!(ctx,synth,surf_de,loops,outer,
                                           !flip))
    end
    return faces
end

# One MSBO (186) → the id of its synthesized MANIFOLD_SOLID_BREP (or
# BREP_WITH_VOIDS). All shells and faces share one synth table so
# coincident vertices and edge-list members weld like shared STEP
# topology.
function _occ_iges_msbo_entity!(ctx::_OCCIgesCtx,de::Int)
    caller=ctx.caller
    rec=BRep._iges_rec(ctx.params,ctx.bad,de,caller)
    nv=BRep._iges_param_int(rec,4,caller,"MSBO void-shell count")
    (nv>=0 && length(rec)>=4+2nv) || throw(ArgumentError(
        "$caller: MSBO #$de is truncated"))
    synth=_OCCIgesSynth()
    shells=Tuple{Int,Int}[]
    push!(shells,(BRep._iges_param_int(rec,2,caller,"MSBO shell"),
                  BRep._iges_param_int(rec,3,caller,
                      "MSBO shell orientation")))
    for k in 1:nv
        push!(shells,(BRep._iges_param_int(rec,4+2k-1,caller,
                          "MSBO void shell"),
                      BRep._iges_param_int(rec,4+2k,caller,
                          "MSBO void orientation")))
    end
    shell_ents=Int[]
    for (sde,sflag) in shells
        get(ctx.types,sde,0)==514 || throw(ArgumentError(
            "$caller: MSBO #$de references #$sde which is not a " *
            "Shell (type 514)"))
        sflag in (0,1) || throw(ArgumentError(
            "$caller: MSBO #$de uses shell orientation $sflag"))
        faces=_occ_iges_shell_faces!(ctx,synth,sde,sflag)
        push!(shell_ents,_occ_iges_ent!(ctx,"CLOSED_SHELL",
            ("",Any[(:ref,f) for f in faces])).id)
    end
    length(shell_ents)==1 && return _occ_iges_ent!(ctx,
        "MANIFOLD_SOLID_BREP",("",(:ref,shell_ents[1]))).id
    return _occ_iges_ent!(ctx,"BREP_WITH_VOIDS",
        ("",(:ref,shell_ents[1]),
         Any[(:ref,i) for i in shell_ents[2:end]])).id
end

# One standalone IGES face (144/143/114 or a free 510) → its
# ADVANCED_FACE id, an independent binding unit matching OCC's
# one-face-per-FACE transfer.
function _occ_iges_face_root_entity!(ctx::_OCCIgesCtx,de::Int)
    t=get(ctx.types,de,0)
    synth=_OCCIgesSynth()
    surf_de,loops,outer=t==144 ? _occ_iges_face144_loops!(ctx,synth,de) :
        t==510 ? _occ_iges_face510_loops!(ctx,synth,de) :
        _occ_iges_bounded_loops!(ctx,synth,de)
    return _occ_iges_face_entity!(ctx,synth,surf_de,loops,outer,true)
end

# A bare surface root (120/122/128/190/198) → the ADVANCED_FACE id of its
# natural-domain face where bounded. Unbounded surfaces (bare planes,
# cylinders/cones without a bounded domain) are explicit blockers.
function _occ_iges_surface_root_entity!(ctx::_OCCIgesCtx,de::Int)
    caller=ctx.caller
    t=get(ctx.types,de,0)
    surf_ent=_occ_iges_surface_ent!(ctx,de;bounded_root=true)
    ent=ctx.entities[surf_ent]
    synth=_OCCIgesSynth()
    uses=if ent.kind in ("B_SPLINE_SURFACE_WITH_KNOTS","COMPLEX")
        _occ_iges_natural_uses!(ctx,synth,surf_ent)
    elseif ent.kind=="TOROIDAL_SURFACE"
        _occ_iges_torus_natural!(ctx,synth,surf_ent)
    else
        throw(ArgumentError(
            "$caller: bare IGES surface #$de of type $t has no " *
            "bounded natural domain — only B-spline and toroidal " *
            "surfaces bind without a bounded-face wrapper"))
    end
    return _occ_iges_synth_face!(ctx,synth,surf_ent,[uses];outer=1,
        sense=_occ_iges_surface_agrees(ctx,de,surf_ent)).id
end

# A free curve root → the EDGE_CURVE ids of its edges, appended to `out`
# in one binding unit (a composite's members share their junction
# vertices, as in OCC's wire). A free 142 binds its model-space curve and
# a free 141 its member curves.
function _occ_iges_curve_root_edges!(ctx::_OCCIgesCtx,synth::_OCCIgesSynth,
                                     de::Int,out::Vector{Int})
    caller=ctx.caller
    t=get(ctx.types,de,0)
    if t==102
        for mde in _occ_iges_curve102_members(ctx,de)
            _occ_iges_curve_root_edges!(ctx,synth,mde,out)
        end
    elseif t in (110,100,126)
        _,(pa,pb)=_occ_iges_curve_geom!(ctx,de)
        push!(out,first(_occ_iges_edge_use!(ctx,synth,de,pa,pb)))
    elseif t in (141,142)
        rec=BRep._iges_rec(ctx.params,ctx.bad,de,caller)
        members=Int[]
        if t==142
            length(rec)>=6 || throw(ArgumentError(
                "$caller: curve-on-surface #$de is truncated"))
            cde=BRep._iges_param_int(rec,5,caller,"model-space curve")
            cde!=0 || throw(ArgumentError(
                "$caller: free IGES curve-on-surface #$de has no " *
                "model-space curve"))
            push!(members,cde)
        else
            length(rec)>=5 || throw(ArgumentError(
                "$caller: boundary #$de is truncated"))
            i=6
            for _ in 1:BRep._iges_param_int(rec,5,caller,
                                            "boundary curve count")
                length(rec)>=i+2 || throw(ArgumentError(
                    "$caller: boundary #$de is truncated"))
                push!(members,BRep._iges_param_int(rec,i,caller,
                    "boundary curve"))
                npc=BRep._iges_param_int(rec,i+2,caller,
                    "boundary parameter-curve count")
                npc>=0 || throw(ArgumentError(
                    "$caller: boundary #$de has a negative parameter " *
                    "count"))
                i+=3+npc
            end
        end
        for mde in members
            mt=get(ctx.types,mde,0)
            mt in (102,110,100,126) || throw(ArgumentError(
                "$caller: IGES curve #$de references entity #$mde — " *
                "only Line (110), Arc (100), B-spline (126) and " *
                "Composite (102) curves bind as OCC edges (saw type $mt)"))
            _occ_iges_curve_root_edges!(ctx,synth,mde,out)
        end
    else
        throw(ArgumentError(
            "$caller: IGES curve root #$de has unsupported type $t"))
    end
    return out
end

# Bind one transferred root: (dim, tag) results.
function _occ_iges_bind_plan!(m,ctx::_OCCIgesCtx,kind::Symbol,payload)
    caller=ctx.caller
    kind===:solid && return _occ_import_step_solid(m,ctx.entities[payload],
        ctx.entities,caller)
    kind===:primitive && return _occ_iges_bind_primitive_root!(m,ctx,payload)
    kind===:point && return [(0,_model_occ_add_point!(m,payload...))]
    d=_OCCImportDedupe();st=_OCCImportStructural()
    curvekinds=Set{String}()
    if kind===:faces
        return Tuple{Int,Int}[(2,first(_occ_import_step_face(m,d,st,
            m.occ_kernel,ctx.entities,ctx.entities[fe],curvekinds,caller)))
            for fe in payload]
    end
    return Tuple{Int,Int}[(1,_model_occ_shape_tag(m.occ_kernel,
        first(_occ_import_step_edge!(m,d,st,ctx.entities,(:ref,ecid),
              curvekinds,caller)),caller)) for ecid in payload]
end

# CSG primitive roots → OCC volume primitives.
function _occ_iges_bind_primitive_root!(m,ctx::_OCCIgesCtx,de::Int)
    caller=ctx.caller
    t=get(ctx.types,de,0)
    rec=BRep._iges_rec(ctx.params,ctx.bad,de,caller)
    if t==150
        length(rec)>=7 || throw(ArgumentError(
            "$caller: IGES block #$de is truncated"))
        L,W,H=rec[2],rec[3],rec[4]
        (L>0 && W>0 && H>0) || throw(ArgumentError(
            "$caller: block #$de extents must be positive"))
        # IGES 5.3 section 4.29: the block spans [0,L]x[0,W]x[0,H] in the
        # frame at the corner (X1,Y1,Z1) whose local X and Z axes are
        # (I1,J1,K1) and (I2,J2,K2), by default (1,0,0) and (0,0,1); the
        # axes were ignored.
        xa=length(rec)>=10 ? (rec[8],rec[9],rec[10]) : (1.0,0.0,0.0)
        za=length(rec)>=13 ? (rec[11],rec[12],rec[13]) : (0.0,0.0,1.0)
        X=BRep._brep_vunit(xa,caller);Z=BRep._brep_vunit(za,caller)
        abs(BRep._brep_vdot(X,Z))<=1e-9 || throw(ArgumentError(
            "$caller: block #$de axes are not orthogonal"))
        corner=_occ_iges_pt(ctx,de,(rec[5],rec[6],rec[7]))
        axes=(_occ_iges_dv(ctx,de,X),_occ_iges_dv(ctx,de,
            BRep._brep_vcross(Z,X)),_occ_iges_dv(ctx,de,Z))
        ext=(L,W,H)
        # An axis-aligned frame (local axis i along model axis perm[i] with
        # sign sgn[i]) is an OCC box with permuted extents whose min corner
        # moves along every negative image; any other frame places the box
        # by its rigid motion.
        perm=zeros(Int,3);sgn=zeros(Int,3)
        for i in 1:3
            nz=[j for j in 1:3 if abs(axes[i][j])>0.5]
            length(nz)==1 && abs(abs(axes[i][nz[1]])-1.0)<=1e-9 || continue
            perm[i]=nz[1];sgn[i]=axes[i][nz[1]]>0 ? 1 : -1
        end
        if sort(perm)==[1,2,3]
            for i in 1:3
                sgn[i]<0 || continue
                corner=ntuple(k->corner[k]-(k==perm[i] ? ext[i] : 0.0),3)
            end
            ext=ntuple(j->ext[findfirst(==(j),perm)],3)
            return [(3,_model_occ_add_box!(m,corner[1],corner[2],corner[3],
                ext[1],ext[2],ext[3]))]
        end
        tag=_model_occ_add_box!(m,0.0,0.0,0.0,L,W,H)
        linear=ntuple(i->axes[mod1(i,3)][cld(i,3)],9)
        _model_occ_transform!(m,[(3,tag)],_AffineTransform(linear,corner,
            NTuple{16,Float64}[],(linear=linear,loc=corner)),caller)
        return [(3,tag)]
    elseif t==158
        length(rec)>=5 || throw(ArgumentError(
            "$caller: IGES sphere #$de is truncated"))
        r=rec[2];r>0 || throw(ArgumentError(
            "$caller: sphere #$de radius must be positive"))
        c=_occ_iges_pt(ctx,de,(rec[3],rec[4],rec[5]))
        return [(3,_model_occ_add_sphere!(m,c[1],c[2],c[3],r))]
    elseif t==156
        if length(rec)>=10
            h,r1,r2=rec[2],rec[3],rec[4]
            b=_occ_iges_pt(ctx,de,(rec[5],rec[6],rec[7]))
            dir=_occ_iges_dv(ctx,de,(rec[8],rec[9],rec[10]))
        elseif length(rec)>=8
            # Short cylinder form: radius, height, base center, axis.
            r1=r2=rec[2];h=rec[3]
            b=_occ_iges_pt(ctx,de,(rec[4],rec[5],rec[6]))
            dir=_occ_iges_dv(ctx,de,(rec[7],rec[8],
                length(rec)>=9 ? rec[9] : 1.0))
        else
            throw(ArgumentError("$caller: IGES cone #$de is truncated"))
        end
        (h>0 && r1>=0 && r2>=0 && (r1>0 || r2>0)) || throw(ArgumentError(
            "$caller: cone #$de has invalid dimensions"))
        dl=sqrt(BRep._brep_vdot(dir,dir))
        dl>0 || throw(ArgumentError(
            "$caller: cone #$de has a zero axis"))
        if r1==r2
            tag=_model_occ_add_cylinder!(m,b[1],b[2],b[3],
                dir[1]/dl*h,dir[2]/dl*h,dir[3]/dl*h,r1)
        else
            tag=_model_occ_add_cone!(m,b[1],b[2],b[3],
                dir[1]/dl*h,dir[2]/dl*h,dir[3]/dl*h,r1,r2)
        end
        return [(3,tag)]
    elseif t==160
        length(rec)>=9 || throw(ArgumentError(
            "$caller: IGES torus #$de is truncated"))
        R,r=rec[2],rec[3]
        (R>0 && r>0 && r<R) || throw(ArgumentError(
            "$caller: torus #$de is not a ring torus"))
        c=_occ_iges_pt(ctx,de,(rec[4],rec[5],rec[6]))
        z=_occ_iges_dv(ctx,de,(rec[7],rec[8],rec[9]))
        tag=_model_occ_add_torus!(m,c[1],c[2],c[3],R,r;
            zAxis=Float64[z[1],z[2],z[3]])
        return [(3,tag)]
    end
    throw(ArgumentError(
        "$caller: IGES primitive entity #$de has unsupported type $t"))
end

# ── root detection ────────────────────────────────────────────────────

# The entities one IGES record points to through its parameter data
# (IGES 5.3 field layouts). Trailing associativity/property pointers and
# directory-entry fields are not references here, as for OpenCASCADE's
# root rule. A count or pointer that is not a positive integer within the
# record is skipped; the binder reports such records when it reads them.
function _occ_iges_pointers(t::Int,rec::Vector{Float64},form::Int)
    ptrs=Int[]
    n=length(rec)
    value(i)=i<=n ? rec[i] : 0.0
    add(i)=(v=value(i); isinteger(v) && 0<v<=typemax(Int32) &&
                        push!(ptrs,Int(v)); nothing)
    cnt(i)=(v=value(i); isinteger(v) && 0<=v<=n ? Int(v) : 0)
    if t==102 || (t==402 && form in (1,7,14,15))
        for j in 1:cnt(2); add(2+j); end
    elseif t==402 && form==9
        add(4); for j in 1:cnt(3); add(4+j); end
    elseif t==108
        add(6)
    elseif t==116
        add(5)
    elseif t in (118,120)
        add(2); add(3)
    elseif t in (122,162,164,182,408,430)
        add(2)
    elseif t==130
        add(2); add(4)
    elseif t==140
        add(6)
    elseif t==141
        i=6
        for _ in 1:cnt(5)
            i<=n || break
            add(i); k=cnt(i+2)
            for j in 1:k; add(i+2+j); end
            i+=3+k
        end
    elseif t==142
        add(3); add(4); add(5)
    elseif t==143
        add(3); for j in 1:cnt(4); add(4+j); end
    elseif t==144
        add(2); add(5); for j in 1:cnt(4); add(5+j); end
    elseif t==180
        for j in 1:cnt(2)
            v=value(2+j)
            isinteger(v) && v<0 && -v<=typemax(Int32) && push!(ptrs,Int(-v))
        end
    elseif t==184
        for j in 1:2cnt(2); add(2+j); end
    elseif t==186
        add(2); for j in 1:cnt(4); add(4+2j-1); end
    elseif t==190
        add(2); add(3); add(4)
    elseif t==192
        add(2); add(3); add(5)
    elseif t==194
        add(2); add(3); add(6)
    elseif t==196
        add(2); add(4); add(5)
    elseif t==198
        add(2); add(3); add(6)
    elseif t==504
        for j in 1:cnt(2)
            base=3+5*(j-1); add(base); add(base+1); add(base+3)
        end
    elseif t==508
        i=3
        for _ in 1:cnt(2)
            i<=n || break
            add(i+1); k=cnt(i+4)
            for m in 1:k; add(i+4+2m); end
            i+=5+2k
        end
    elseif t==510
        add(2); for j in 1:cnt(3); add(4+j); end
    elseif t==514
        for j in 1:cnt(2); add(2+2j-1); end
    end
    return ptrs
end

# Mark every entity another record points to (`ctx.referenced`) and reject
# a pointer cycle — a composite, boundary or group reaching itself again,
# which no traversal could resolve. OpenCASCADE's IGESControl_Reader
# transfers only the entities nobody shares; binding every entity a
# binder happened not to visit made a 142's parameter-space curves, a
# composite's members and a revolve's generatrix extra free geometry
# (brep_curve142_dual_space_box.igs: 120 points and 72 curves for a box,
# Gmsh 24 and 24).
function _occ_iges_reference_graph!(ctx::_OCCIgesCtx)
    children=Dict{Int,Vector{Int}}()
    for (de,t) in ctx.types
        de in ctx.bad && continue
        rec=get(ctx.params,de,nothing)
        rec===nothing && continue
        ptrs=filter!(p->haskey(ctx.types,p),
                     _occ_iges_pointers(t,rec,get(ctx.forms,de,0)))
        isempty(ptrs) && continue
        children[de]=ptrs
        union!(ctx.referenced,ptrs)
    end
    state=Dict{Int,Bool}()             # false: on the search path; true: done
    stack=Tuple{Int,Int}[]
    for start in sort!(collect(keys(children)))
        haskey(state,start) && continue
        state[start]=false;push!(stack,(start,1))
        while !isempty(stack)
            node,i=stack[end]
            kids=get(children,node,Int[])
            if i>length(kids)
                state[node]=true;pop!(stack)
                continue
            end
            stack[end]=(node,i+1)
            kid=kids[i]
            seen=get(state,kid,nothing)
            seen===false && throw(ArgumentError(
                "$(ctx.caller): cyclic IGES reference — entity #$kid " *
                "is reached again through #$node"))
            seen===nothing && (state[kid]=false;push!(stack,(kid,1)))
        end
    end
    return ctx.referenced
end

# The transfer roots in file order: every unreferenced entity, a group
# (402 forms 1/7/14/15, which OpenCASCADE transfers as a compound of its
# members) replaced by its members in their listed order, each entity once.
function _occ_iges_root_order(ctx::_OCCIgesCtx)
    out=Int[];seen=Set{Int}();pending=Int[]
    for de in sort!(collect(keys(ctx.types)))
        de in ctx.referenced && continue
        push!(pending,de)
        while !isempty(pending)
            cur=pop!(pending)
            cur in seen && continue
            push!(seen,cur)
            form=get(ctx.forms,cur,0)
            if get(ctx.types,cur,0)==402 && form in (1,7,14,15)
                members=_occ_iges_pointers(402,
                    BRep._iges_rec(ctx.params,ctx.bad,cur,ctx.caller),form)
                for member in members
                    haskey(ctx.types,member) || throw(ArgumentError(
                        "$(ctx.caller): IGES group #$cur lists missing " *
                        "entity #$member"))
                end
                append!(pending,Iterators.reverse(members))
            else
                push!(out,cur)
            end
        end
    end
    return out
end

# ── entry ─────────────────────────────────────────────────────────────

const _OCC_IGES_FACE_TYPES=(144,143,114)
const _OCC_IGES_SURFACE_ROOTS=(128,120,122,190,198)
const _OCC_IGES_CURVE_ROOTS=(110,100,126,102)
const _OCC_IGES_PRIMITIVE_ROOTS=(150,156,158,160)

# The Global section's parameters (columns 1-72 of the `G` lines), with
# Hollerith strings (`nH...`) read verbatim; `nothing` for an empty one.
function _occ_iges_global_params(source::AbstractString)
    text=IOBuffer()
    for line in eachline(IOBuffer(source))
        line=rstrip(line,'\r')
        if length(line)>=73 && line[73]=='G'
            print(text,line[1:72])
        else
            # a short record still ends in its section letter and an
            # eight-column sequence field
            short=match(r"^(.{0,72})G[ 0-9]{7}$",line)
            short===nothing || print(text,short.captures[1])
        end
    end
    g=String(take!(text))
    delim=',';record=';'
    if startswith(g,"1H") && length(g)>=3
        delim=g[3]; g=g[4:end]
        startswith(g,string(delim)) && (g=g[2:end])
    elseif startswith(g,",")
        g=g[2:end]
    end
    if startswith(g,"1H") && length(g)>=3
        record=g[3]; g=g[4:end]
    end
    params=Union{Nothing,String}[string(delim),string(record)]
    i=firstindex(g)
    startswith(g,string(delim)) && (i=nextind(g,i))
    while i<=lastindex(g)
        j=i
        while j<=lastindex(g) && isspace(g[j]); j=nextind(g,j); end
        k=j
        while k<=lastindex(g) && isdigit(g[k]); k=nextind(g,k); end
        if k>j && k<=lastindex(g) && g[k]=='H'
            n=parse(Int,g[j:prevind(g,k)])
            start=nextind(g,k)
            stop=min(lastindex(g),start+n-1)
            push!(params,start<=lastindex(g) ? g[start:stop] : "")
            i=nextind(g,stop)
            while i<=lastindex(g) && g[i]!=delim && g[i]!=record
                i=nextind(g,i)
            end
        else
            k=j
            while k<=lastindex(g) && g[k]!=delim && g[k]!=record
                k=nextind(g,k)
            end
            token=strip(g[j:prevind(g,k)])
            push!(params,isempty(token) ? nothing : String(token))
            i=k
        end
        i>lastindex(g) && break
        g[i]==record && break
        i=nextind(g,i)
    end
    return params
end

const _OCC_IGES_UNIT_MM=Dict(1=>25.4,2=>1.0,4=>304.8,5=>1609344.0,6=>1000.0,
    7=>1.0e6,8=>0.0254,9=>0.001,10=>10.0,11=>2.54e-5)
const _OCC_IGES_UNIT_NAMES=Dict("IN"=>1,"INCH"=>1,"MM"=>2,"FT"=>4,"MI"=>5,
    "M"=>6,"KM"=>7,"MIL"=>8,"UM"=>9,"CM"=>10,"UIN"=>11)

# Millimetres per model unit from Global parameters 14 (units flag) and 15
# (units name), as OpenCASCADE's IGES reader converts them (Gmsh 4.15.2):
# a flag other than 3 decides alone; otherwise the name does, an unknown
# name reading as millimetres and a missing one as the inch default.
function _occ_iges_length_factor(source::AbstractString)
    params=_occ_iges_global_params(source)
    flag=length(params)>=14 ? params[14] : nothing
    code=flag===nothing ? nothing : tryparse(Float64,flag)
    if code!==nothing && isinteger(code) && haskey(_OCC_IGES_UNIT_MM,Int(code))
        return _OCC_IGES_UNIT_MM[Int(code)]
    end
    name=length(params)>=15 ? params[15] : nothing
    (name===nothing || isempty(strip(name))) && return 25.4
    unit=get(_OCC_IGES_UNIT_NAMES,uppercase(strip(name)),nothing)
    return unit===nothing ? 1.0 : _OCC_IGES_UNIT_MM[unit]
end

"""
Import an IGES file's topology into the OCC kernel — the `.igs`/`.iges`
counterpart of `_model_occ_import_shapes` STEP import. MSBO
(186) solids bind as volumes, bounded faces (143/144/114/510) as
surfaces, bare supported surfaces as natural-domain faces, unreferenced
curves/points as edges/points, and CSG primitives (150/156/158/160) as
primitive volumes. `highest_dim_only` keeps only the top-dimensional
products, matching OCC's `importShapes` contract.
"""
function _model_occ_import_iges(m::GeoModel,path;highest_dim_only=true,
                                caller="OCC.importShapes")
    isfile(path) || throw(ArgumentError("$caller: missing file $path"))
    source=read(path,String)
    types,params,bad,transforms,frame_context=
        BRep._iges_entity_records(source;with_frame_context=true)
    isempty(types) && throw(ArgumentError(
        "$caller: $path has no IGES directory entries"))
    ctx=_OCCIgesCtx(types,params,bad,transforms,frame_context.forms,
        caller)
    _occ_iges_reference_graph!(ctx)
    # Lengths convert from the file's unit to millimetres after the
    # transfer (an inch box measured 1 instead of 25.4).
    factor=_occ_iges_length_factor(source)
    kernel=m.occ_kernel
    before=Set{UInt64}(keys(kernel.shapes))
    # Every root is transferred first — its records read and synthesized
    # as STEP entities — and then bound tier by tier (solids, faces,
    # curves, points, each in root order), as Gmsh's _multiBind walks the
    # compound OpenCASCADE's reader transferred. With highestDimOnly only
    # the top tier is bound: the free 116 point of iges_occ_curves.igs
    # was bound next to its curves.
    plans=Tuple{Int,Symbol,Any}[]          # (dimension, kind, payload)
    for de in _occ_iges_root_order(ctx)
        t=get(types,de,0)
        if t==186
            push!(plans,(3,:solid,_occ_iges_msbo_entity!(ctx,de)))
        elseif t in _OCC_IGES_PRIMITIVE_ROOTS
            push!(plans,(3,:primitive,de))
        elseif t in _OCC_IGES_FACE_TYPES || t==510
            push!(plans,(2,:faces,[_occ_iges_face_root_entity!(ctx,de)]))
        elseif t==514
            push!(plans,(2,:faces,
                _occ_iges_shell_faces!(ctx,_OCCIgesSynth(),de,1)))
        elseif t in _OCC_IGES_SURFACE_ROOTS
            push!(plans,(2,:faces,[_occ_iges_surface_root_entity!(ctx,de)]))
        elseif t in _OCC_IGES_CURVE_ROOTS || t in (141,142)
            push!(plans,(1,:edges,
                _occ_iges_curve_root_edges!(ctx,_OCCIgesSynth(),de,Int[])))
        elseif t==116
            push!(plans,(0,:point,_occ_iges_point116(ctx,de)))
        elseif t in (180,184,308,408,430)
            # Their members are not roots, so skipping them would drop
            # the geometry they place.
            throw(ArgumentError(
                "$caller: IGES entity #$de of type $t (a CSG tree, solid " *
                "assembly, subfigure or instance) is not supported"))
        end
    end
    isempty(plans) && throw(ArgumentError(
        "$caller: no supported IGES geometry in $path (saw entity " *
        "types $(sort!(unique(collect(values(types))))))"))
    top=highest_dim_only ? maximum(first,plans) : -1
    result=Tuple{Int,Int}[]
    for tier in 3:-1:0
        (top<0 || tier==top) || continue
        for (dim,kind,payload) in plans
            dim==tier && append!(result,_occ_iges_bind_plan!(m,ctx,kind,payload))
        end
    end
    if factor!=1.0
        t=_affine_dilation((0.0,0.0,0.0),(factor,factor,factor),caller)
        for id in collect(keys(kernel.shapes))
            id in before && continue
            shape=kernel.shapes[id]
            kernel.shapes[id]=_ModelOCCShape(shape.dimension,
                _model_occ_transform_geometry(m,shape,t,caller,"IGES shape"),
                shape.children)
        end
    end
    return result
end
