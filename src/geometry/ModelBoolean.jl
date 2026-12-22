# ── Analytic B-rep Booleans over materialized OCC-style solids ──────────────
#
# `boolean_volumes!` materializes the result boundary like Gmsh's OCC kernel
# (`BRepAlgoAPI_*` over `BOPAlgo`): operand faces are intersected pairwise to
# section curves, operand edges split where they pierce the other solid, each
# face's parameter domain is re-wired by directed half-edge traversal, kept
# regions are classified against the other solid, and the surviving pieces
# are materialized as ordinary points/curves/surfaces/loops/volume entities
# with OCC geometry records. The operand triangle snapshots remain for the
# volume meshing path (`mesh_boolean`), which is unchanged.
#
# Supported sections are restricted to what the entity model can represent —
# line and circle curves on plane/cylinder/sphere/cone faces. Anything else
# (ellipses, general surface-surface curves, torus sections, coincident
# same-domain surfaces other than coplanar planes and coaxial equal-radius
# cylinders, which imprint each other) fails explicitly rather than
# approximating.
#
# Internal representation:
#   solid = (pts, ptags, edges, ctags, faces)
#     pts/ptags — vertex coordinates and source point tags (0 when new)
#     edges/ctags — (curve, t0, t1, v1, v2) and source curve tags (0 when new);
#         curve = (kind=:line,o,d) | (kind=:circle,c,n,x,y,r) |
#                 (kind=:degenerate,xyz)
#     faces — (sg, stag, orev, wires)
#         sg    — OCC surface record (:plane/:cylinder/:sphere/:cone/:torus)
#         orev  — ±1 outward orientation flag (the surface's sign in the shell)
#         wires — Vector of wires; wires[1] is the outer wire. A wire is a
#                 Vector of wedges (eidx, sign, pc); pc is the pcurve record
#                 for that direction ((lin2d=(o,d))/(circ2d=(c,x,r)) evaluated
#                 at the edge parameter, matching `m.surface_geometry` pcurves)

const _BREP_TOL = 1e-9

# The coordinates the running OpenCASCADE Boolean works in
# (`_occ_in_boolean_frame`): a point p of the model is (p-origin)*unit, and
# `reach` is the greatest coordinate of the operands times `unit`.
struct _OCCBooleanFrame
    unit::Float64
    origin::NTuple{3,Float64}
    reach::Float64
end
const _OCC_BOOLEAN_FRAME=
    Base.ScopedValues.ScopedValue{Union{Nothing,_OCCBooleanFrame}}(nothing)

# Precision::Confusion, a length of the model, in that frame.
_occ_confusion()=(f=_OCC_BOOLEAN_FRAME[];
    f===nothing ? _OCC_CONFUSION : _OCC_CONFUSION*f.unit)

# A length of that frame in the model, for a message.
_occ_model_length(x)=(f=_OCC_BOOLEAN_FRAME[];f===nothing ? x : x/f.unit)

# The rounding error of positions of magnitude `x`, which the operands of a
# Boolean had at their place in the model.
_brep_position_eps(x::Float64)=(f=_OCC_BOOLEAN_FRAME[];
    eps(f===nothing ? x : max(x,f.reach)))

# ── small 3-D helpers ────────────────────────────────────────────────────────

@inline _b3(a,b) = (a[1]-b[1],a[2]-b[2],a[3]-b[3])
@inline _b3add(a,b) = (a[1]+b[1],a[2]+b[2],a[3]+b[3])
@inline _b3mul(a,s) = (a[1]*s,a[2]*s,a[3]*s)
@inline _b3dot(a,b) = a[1]*b[1]+a[2]*b[2]+a[3]*b[3]
@inline _b3cross(a,b) = (a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],a[1]*b[2]-a[2]*b[1])
@inline _b3norm(a) = sqrt(_b3dot(a,a))
@inline _b3unit(a) = (l=_b3norm(a); (a[1]/l,a[2]/l,a[3]/l))
@inline _b3dist(a,b) = _b3norm(_b3(a,b))

function _brep_curve_eval(curve::NamedTuple,t::Float64)
    if curve.kind===:line
        return _b3add(curve.o,_b3mul(curve.d,t))
    elseif curve.kind===:circle
        s,c=_gm_sincos(t)
        return _b3add(curve.c,_b3add(_b3mul(curve.x,c*curve.r),
                                   _b3mul(curve.y,s*curve.r)))
    elseif curve.kind===:ellipse
        return _occ_ellipse_point(curve.g,t)
    elseif curve.kind===:bspline
        # exact evaluator of the stored/copied OCC curve — homogeneous
        # de Boor through `_model_occ_curve_d2`
        return _model_occ_curve_d2(curve.curve,t)[1]
    end
    throw(ArgumentError(
        "_brep_curve_eval: $(curve.kind) edge has no 3-D curve evaluator"))
end

# ── surface evaluation / inversion ──────────────────────────────────────────

_brep_surface_eval(sg::NamedTuple,u::Float64,v::Float64) =
    _occ_surface_point(sg,u,v)

# Geometric unit normal at (u,v), oriented by the record's `reversed` flag
# like `_occ_surface_normal` — mesh winding aligns to the face normal.
function _brep_surface_normal(sg::NamedTuple,u::Float64,v::Float64)
    n=if sg.occ===:plane
        sg.axis
    elseif sg.occ===:cylinder
        s,c=_gm_sincos(u)
        _b3unit((fma(c,sg.X[1],s*sg.Y[1]),fma(c,sg.X[2],s*sg.Y[2]),
                 fma(c,sg.X[3],s*sg.Y[3])))
    elseif sg.occ===:sphere
        su,cu=_gm_sincos(u); sv,cv=_gm_sincos(v)
        _b3unit((fma(cv*cu,sg.X[1],fma(cv*su,sg.Y[1],sv*sg.axis[1])),
                 fma(cv*cu,sg.X[2],fma(cv*su,sg.Y[2],sv*sg.axis[2])),
                 fma(cv*cu,sg.X[3],fma(cv*su,sg.Y[3],sv*sg.axis[3]))))
    elseif sg.occ===:cone
        s,c=_gm_sincos(u)
        slope=(sg.r2-sg.r1)/sg.height
        l=sqrt(1.0+slope*slope)
        radial=(fma(c,sg.X[1],s*sg.Y[1]),fma(c,sg.X[2],s*sg.Y[2]),
                fma(c,sg.X[3],s*sg.Y[3]))
        ((radial[1]-slope*sg.axis[1])/l,
         (radial[2]-slope*sg.axis[2])/l,
         (radial[3]-slope*sg.axis[3])/l)
    elseif sg.occ===:torus
        # outward tube normal: cos v·(radial dir) + sin v·axis
        s,c=_gm_sincos(u); sv,cv=_gm_sincos(v)
        _b3unit((fma(cv*c,sg.X[1],fma(cv*s,sg.Y[1],sv*sg.axis[1])),
                 fma(cv*c,sg.X[2],fma(cv*s,sg.Y[2],sv*sg.axis[2])),
                 fma(cv*c,sg.X[3],fma(cv*s,sg.Y[3],sv*sg.axis[3]))))
    elseif sg.occ in (:tensor_bspline,:tensor_bezier)
        _,du,dv=_occ_surface_d1(sg,u,v)
        _b3unit(_b3cross(du,dv))
    else
        throw(ArgumentError("_brep_surface_normal: unsupported surface $(sg.occ)"))
    end
    return get(sg,:reversed,false) ? (-n[1],-n[2],-n[3]) : n
end

# Analytic inversion — (u,v) of a point known to lie on the surface.
function _brep_surface_uv(sg::NamedTuple,p::NTuple{3,Float64})
    if sg.occ===:plane
        d=_b3(p,sg.center)
        return (_b3dot(d,sg.X),_b3dot(d,sg.Y))
    elseif sg.occ===:cylinder || sg.occ===:cone
        d=_b3(p,sg.center)
        u=atan(_b3dot(d,sg.Y),_b3dot(d,sg.X))
        u<0 && (u+=_OCC_TWO_PI)
        v=_b3dot(d,sg.axis)
        if sg.occ===:cone
            # the record's v is slant length along the generatrix
            # (wire pcurves put the top rim at v=slant); axial z is
            # v·cos(half-angle)
            _,csa=_gm_sincos(_gm_atan((sg.r2-sg.r1)/sg.height))
            v/=csa
        end
        return (u,v)
    elseif sg.occ===:sphere
        d=_b3(p,sg.center)
        z=_b3dot(d,sg.axis); rr=_b3dot(d,sg.X); ri=_b3dot(d,sg.Y)
        v=atan(z,sqrt(rr*rr+ri*ri))
        u=atan(ri,rr); u<0 && (u+=_OCC_TWO_PI)
        return (u,v)
    elseif sg.occ===:torus
        # P = C + (r1+r2·cos v)·(cos u·X + sin u·Y) + r2·sin v·axis —
        # u is the spine angle, v the tube angle measured from the
        # outward radial toward +axis.
        d=_b3(p,sg.center)
        rr=_b3dot(d,sg.X); ri=_b3dot(d,sg.Y)
        u=atan(ri,rr); u<0 && (u+=_OCC_TWO_PI)
        v=atan(_b3dot(d,sg.axis),sqrt(rr*rr+ri*ri)-sg.r1)
        v<0 && (v+=_OCC_TWO_PI)
        return (u,v)
    elseif sg.occ in (:tensor_bspline,:tensor_bezier)
        u,v,_=_model_nurbs_surface_project(sg,p)
        return (u,v)
    end
    throw(ArgumentError("_brep_surface_uv: unsupported surface $(sg.occ)"))
end

# u-period of a parametrization: analytic revolutions wrap at 2π; a
# tensor patch's u-period is its knot-domain width when its seam is
# geometrically closed (STEP/IGES B-spline bounded faces on periodic
# supports) — projection pcurves unwrap across the seam with it.
_brep_uperiod(sg::NamedTuple) =
    if sg.occ in (:cylinder,:sphere,:cone,:torus)
        _OCC_TWO_PI
    elseif sg.occ in (:tensor_bspline,:tensor_bezier)
        _model_nurbs_patch_seam_period(sg,1)
    else
        0.0
    end
# v-chart period of a parametrization: a torus's tube angle and a
# tensor patch's v-seam period; other charts are non-periodic in v.
_brep_vperiod(sg::NamedTuple) =
    if sg.occ===:torus
        _OCC_TWO_PI
    elseif sg.occ in (:tensor_bspline,:tensor_bezier)
        _model_nurbs_patch_seam_period(sg,2)
    else
        0.0
    end

# Chart singularity: a sphere pole is one 3-D point for every longitude, so
# a 3-D vertex match there says nothing about which uv node a curve ends on.
_brep_uv_singular(sg::NamedTuple,uv,tol) =
    sg.occ===:sphere && abs(abs(uv[2])-π/2)<=tol

# ── pcurve evaluation ────────────────────────────────────────────────────────

# `neg2d` pcurve wrapper: evaluated at the edge parameter t as `inner(−t)` —
# the form a left-handed uv trace takes, e.g. a circle rim whose axis is
# anti-parallel to the face's synthesized plane frame (the trace is the same
# circle run backwards, which no right-handed `circ2d` can write down).
_brep_pc_unneg(pc) =
    hasproperty(pc,:neg2d) ? (pc.neg2d[1],true) : (pc,false)

# 2π-periodic pcurves — intersection and inversion params report mod 2π, so
# spanning and lift logic treats circles and ellipses identically (`neg2d`
# keeps the same periodic inner record).
_brep_pc_iscirc(pc) = hasproperty(pc,:circ2d) ||
    hasproperty(pc,:ellips2d) || hasproperty(pc,:per2d) ||
    (hasproperty(pc,:neg2d) && _brep_pc_iscirc(pc.neg2d[1]))

# Every stored pcurve kind the OCC face model produces — `lin2d`, `circ2d`,
# `ellips2d`, `spl2d`, the loft `tan2d`/`tan2dv` conic-reparam traces and the
# `neg2d` mirror — evaluates through the shared `Geom2d` adaptors.
@inline _brep_pc_eval(pc,t) = _occ_pcurve_d0(pc,Float64(t))

# Tangent vector of a pcurve at t (not normalized).
@inline _brep_pc_tangent(pc,t) = _occ_pcurve_d1(pc,Float64(t))[2]

# ── generic pcurve machinery ────────────────────────────────────────────────
#
# The analytic lin2d/circ2d fast paths below each carry a generic sibling
# covering `ellips2d`, `spl2d`, `tan2d`/`tan2dv` and any future stored record:
# structure-aware sample grids + bisected sign-changes for level roots, and a
# grid-seeded Newton projection for parameter inversion. These are the same
# primitives the meshing evaluators use — the records already carry exact
# `_occ_pcurve_d0`/`d1`/`d2` semantics.

# parameter-space sample grid over [lo,hi]: B-splines densify per knot span,
# smooth records take a uniform grid
function _brep_pc_grid(pc,lo,hi;subs::Int=8)
    local bk
    if hasproperty(pc,:spl2d)
        bk=unique(pc.spl2d[1])
    elseif hasproperty(pc,:tan2d)
        bk=pc.tan2d[1].knots
    elseif hasproperty(pc,:tan2dv)
        bk=pc.tan2dv[1].knots
    else
        bk=nothing
    end
    ts=Float64[]
    if bk!==nothing
        bounds=vcat(Float64[lo],
                    Float64[k for k in bk if lo-1e-12<k<hi+1e-12],
                    Float64[hi])
        sort!(bounds)
        for i in 1:length(bounds)-1
            a,b=bounds[i],bounds[i+1]
            for j in 0:subs
                push!(ts,fma((b-a),j/subs,a))
            end
        end
    else
        n=64
        for i in 0:n
            push!(ts,fma(hi-lo,i/n,lo))
        end
    end
    return ts
end

# all t in the sorted sample grid `ts` where the smooth scalar field `f`
# crosses zero — sign changes bisect to parameter accuracy; interior grid
# points whose |f| sits below `tol`·scale report as tangent contacts (the
# analytic pair solvers' disc≈0 convention)
function _brep_scalar_roots(f,ts::AbstractVector{<:Real},tol;
                            tangents::Bool=true)
    n=length(ts)
    fs=[f(Float64(t)) for t in ts]
    fscl=max(1.0,maximum(abs,fs))
    ztol=tol*fscl
    out=Float64[]
    for i in 1:n-1
        a,b=ts[i],ts[i+1];fa,fb=fs[i],fs[i+1]
        if fa==0.0
            (isempty(out) || a-out[end]>1e-9*max(1.0,b-a)) &&
                push!(out,Float64(a))
        elseif signbit(fa)!=signbit(fb)
            flo=fa;lo_,hi_=a,b
            for _ in 1:80
                mid=(lo_+hi_)/2
                # the bracket is two neighbouring numbers: a further step
                # evaluates one of them again and leaves it as it is
                (mid==lo_ || mid==hi_) && break
                fm=f(mid)
                fm==0.0 && (lo_=hi_=mid;break)
                signbit(fm)==signbit(flo) ? (lo_=mid;flo=fm) : (hi_=mid)
            end
            r=(lo_+hi_)/2
            (isempty(out) || r-out[end]>1e-9*max(1.0,b-a)) &&
                push!(out,r)
        elseif tangents && i>1 && i<n-1 && abs(fa)<=ztol &&
                abs(fa)<=abs(fs[i-1]) && abs(fa)<=abs(fb)
            # tangent touch at a grid node — mirror the analytic
            # disc==0 → two-coincident-roots convention as one entry
            (isempty(out) || ts[i]-out[end]>1e-9*max(1.0,b-a)) &&
                push!(out,Float64(ts[i]))
        end
    end
    fs[n]==0.0 && (isempty(out) || ts[n]-out[end]>1e-9*max(1.0,ts[n]-ts[n-1])) &&
        push!(out,Float64(ts[n]))
    return out
end

# `_brep_scalar_roots(f,_brep_pc_grid(pc,lo,hi),tol)` for an `f` that is a
# linear form a·x+b·y+c of a B-spline pcurve (`order` 0) or of its first
# derivative (`order` 1): the same roots, bit for bit, without evaluating
# the knot spans that cannot hold one.
#
# The grid has nine points in every knot span, and a section trace fitted
# on a sphere chart to 1e-9 has some 1,400 spans: one root search evaluated
# the spline 12,850 times, and the 96 searches of one sphere/box Boolean
# 421,450 times (730 s when interpreted). On a knot span the spline lies in
# the hull of the span's poles, so the linear form is bounded by its values
# on those poles: a span whose bounds keep one sign, clear of zero, has no
# zero, no sign change and no near-zero node, and contributes nothing to the
# search. Only the other spans are sampled, with `f` itself and on the same
# nodes, and the search runs over them as it does over the whole grid.
#
# The one global quantity of the search is the scale of its tangent test,
# the largest |f| on the grid. The poles bound it from above and the
# sampled nodes from below; a node between the two thresholds falls back
# on the full grid.
function _brep_spl_linear_roots(f,pc,order::Int,a::Float64,b::Float64,
                                c::Float64,lo,hi,tol;tangents::Bool=true,
                                subs::Int=8)
    full()=_brep_scalar_roots(f,_brep_pc_grid(pc,lo,hi;subs=subs),tol;
                              tangents=tangents)
    hasproperty(pc,:spl2d) || return full()
    knots,deg,cps=pc.spl2d
    (deg isa Integer && order<=deg<=7 && length(cps)>deg) || return full()
    p=Int(deg);q=p-order
    npoles=length(cps)-order
    count=length(knots)-2order
    inner=@view(knots[1+order:end-order])
    # the linear form on pole `i` of the spline or of its derivative
    form(i)=begin
        pole=_occ_spl2d_pole(knots,p,cps,i,order)
        a*pole[1]+b*pole[2]+c
    end
    bounds=Float64[lo]
    last_knot=NaN
    for k in knots
        k==last_knot && continue
        last_knot=k
        lo-1e-12<k<hi+1e-12 && push!(bounds,Float64(k))
    end
    push!(bounds,Float64(hi))
    sort!(bounds)
    spans=length(bounds)-1
    spans>=1 || return full()
    # bounds of the form on each grid span, from the poles of its knot span
    lows=Vector{Float64}(undef,spans);highs=Vector{Float64}(undef,spans)
    top=0.0
    for k in 1:spans
        mid=clamp((bounds[k]+bounds[k+1])/2,knots[1+order],knots[end-order])
        sidx=clamp(searchsortedlast(inner,mid),q+1,count-q-1)
        low=Inf;high=-Inf
        for i in sidx-q:sidx
            1<=i<=npoles || continue
            value=form(i)
            low=min(low,value);high=max(high,value)
        end
        (isfinite(low) && isfinite(high)) || return full()
        lows[k]=low;highs[k]=high
        top=max(top,abs(low),abs(high))
    end
    scale=max(1.0,top)
    # clear of zero by more than the tangent threshold and the rounding of
    # an evaluation or of a node one ulp past its knot
    margin=4.0*tol*scale+1.0e-9*scale
    # The last node of a span sits on its right knot and is evaluated on
    # the span beyond it; where the spline (or its derivative) jumps there,
    # that value belongs to the next hull, so a span answers for both.
    active=Vector{Bool}(undef,spans)
    for k in 1:spans
        low=lows[k];high=highs[k]
        k<spans && (low=min(low,lows[k+1]);high=max(high,highs[k+1]))
        active[k]=!(low>margin || high<-margin)
    end
    any(active) || return Float64[]
    n=(subs+1)*spans
    out=Float64[]
    ts=Vector{Float64}(undef,subs+1);fs=Vector{Float64}(undef,subs+1)
    previous_f=0.0;previous_t=0.0;previous_before=0.0;have_previous=false
    seen=0.0                   # largest |f| sampled so far
    pending=Tuple{Int,Float64,Float64}[]   # tangent candidates (out slot, t, |f|)
    emit(r,width)=(isempty(out) || r-out[end]>1e-9*max(1.0,width)) &&
        push!(out,r)
    # one grid step of `_brep_scalar_roots`: nodes i and i+1, the value
    # before node i for the tangent test
    function step(i,ta,tb,fa,fb,before,has_before)
        if fa==0.0
            emit(Float64(ta),tb-ta)
        elseif signbit(fa)!=signbit(fb)
            flo=fa;lo_,hi_=ta,tb
            for _ in 1:80
                mid=(lo_+hi_)/2
                (mid==lo_ || mid==hi_) && break
                fm=f(mid)
                fm==0.0 && (lo_=hi_=mid;break)
                signbit(fm)==signbit(flo) ? (lo_=mid;flo=fm) : (hi_=mid)
            end
            emit((lo_+hi_)/2,tb-ta)
        elseif tangents && i>1 && i<n-1 && has_before &&
                abs(fa)<=abs(before) && abs(fa)<=abs(fb)
            # decided once the scale of the whole grid is bracketed
            push!(pending,(length(out),ta,abs(fa)))
            abs(fa)<=tol*scale &&
                (isempty(out) || ta-out[end]>1e-9*max(1.0,tb-ta)) &&
                push!(out,Float64(ta))
        end
        return nothing
    end
    for k in 1:spans
        if !active[k]
            have_previous=false
            continue
        end
        lower=bounds[k];upper=bounds[k+1]
        for j in 0:subs
            t=fma(upper-lower,j/subs,lower)
            ts[j+1]=t;fs[j+1]=f(t)
            seen=max(seen,abs(fs[j+1]))
        end
        base=(subs+1)*(k-1)
        # the step from the last node of the span before to this first one
        have_previous && step(base,previous_t,ts[1],previous_f,fs[1],
                              previous_before,true)
        for j in 1:subs
            before=j>1 ? fs[j-1] : previous_f
            step(base+j,ts[j],ts[j+1],fs[j],fs[j+1],before,
                 j>1 || have_previous)
        end
        previous_f=fs[subs+1];previous_t=ts[subs+1]
        previous_before=fs[subs];have_previous=true
    end
    active[spans] && fs[subs+1]==0.0 &&
        (isempty(out) || ts[subs+1]-out[end]>1e-9*max(1.0,ts[subs+1]-ts[subs])) &&
        push!(out,Float64(ts[subs+1]))
    # the tangent test compared |f| with tol·(largest |f| on the grid): the
    # answers above used the upper bound of that scale; they stand when the
    # lower bound gives the same ones
    exact_low=tol*max(1.0,seen);exact_high=tol*scale
    for (_,_,magnitude) in pending
        exact_low<magnitude<=exact_high && return full()
    end
    return out
end

# Outer and inner bounds (umin,umax,vmin,vmax) of what a B-spline pcurve's
# sample grid over [lo,hi] spans: the hull of its poles contains every
# sample, and the sample nearest the parameter of each extreme pole is one
# of them. `nothing` when the record is not a plain spline over that range.
function _brep_spl_extent_bounds(pc,lo,hi;subs::Int=8)
    knots,deg,cps=pc.spl2d
    (deg isa Integer && 0<=deg<=7 && length(cps)>deg) || return nothing
    p=Int(deg);n=length(cps)
    (lo<=knots[1] && hi>=knots[end]) || return nothing
    umin=vmin=Inf;umax=vmax=-Inf
    iumin=iumax=ivmin=ivmax=1
    for i in 1:n
        pole=cps[i]
        pole[1]<umin && (umin=pole[1];iumin=i)
        pole[1]>umax && (umax=pole[1];iumax=i)
        pole[2]<vmin && (vmin=pole[2];ivmin=i)
        pole[2]>vmax && (vmax=pole[2];ivmax=i)
    end
    (isfinite(umin) && isfinite(umax) && isfinite(vmin) && isfinite(vmax)) ||
        return nothing
    # the grid node nearest pole i's own parameter (the mean of its knots)
    function sample(i)
        t=p==0 ? knots[i] : sum(@view(knots[i+1:i+p]))/p
        t=clamp(t,lo,hi)
        k=clamp(searchsortedlast(knots,t),1,length(knots)-1)
        lower=knots[k];upper=knots[k+1]
        while upper==lower && k<length(knots)-1
            k+=1;upper=knots[k+1]
        end
        upper>lower || return _brep_pc_eval(pc,lower)
        j=clamp(round(Int,subs*(t-lower)/(upper-lower)),0,subs)
        return _brep_pc_eval(pc,fma(upper-lower,j/subs,lower))
    end
    return ((umin,umax,vmin,vmax),
            (sample(iumin)[1],sample(iumax)[1],
             sample(ivmin)[2],sample(ivmax)[2]))
end

# The linear form of `_brep_pc_level` when the pcurve is a line: (a,b,c) with
# level(uv)=a·u+b·v+c, else `nothing`.
function _brep_pc_level_linear(pc)
    hasproperty(pc,:neg2d) && return _brep_pc_level_linear(pc.neg2d[1])
    (hasproperty(pc,:lvl2d) || !hasproperty(pc,:lin2d)) && return nothing
    o,d=pc.lin2d
    nn=hypot(d[1],d[2])
    nn==0.0 && return nothing
    return (d[2]/nn,-d[1]/nn,-(o[1]*d[2]-o[2]*d[1])/nn)
end

# implicit level of an elementary pcurve — ~signed uv distance (negative
# inside the bounded side of conics). `nothing` for spline/reparam traces.
# Generated spl2d section traces carry `lvl2d` — the level set the trace was
# extracted from — which is stronger than distance-field minima where the
# trace merely brushes a wire without crossing it.
function _brep_pc_level(pc)
    hasproperty(pc,:neg2d) &&
        return _brep_pc_level(pc.neg2d[1])
    if hasproperty(pc,:lvl2d)
        return pc.lvl2d
    elseif hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        nn=hypot(d[1],d[2])
        nn==0.0 && return nothing
        return uv->((uv[1]-o[1])*d[2]-(uv[2]-o[2])*d[1])/nn
    elseif hasproperty(pc,:circ2d)
        c,x,r=pc.circ2d
        return uv->(hypot(uv[1]-c[1],uv[2]-c[2])-r)
    elseif hasproperty(pc,:ellips2d)
        o,x,a,b=pc.ellips2d
        return uv->(hypot(((uv[1]-o[1])*x[1]+(uv[2]-o[2])*x[2])/a,
                          ((uv[1]-o[1])*x[2]-(uv[2]-o[2])*x[1])/b)-1.0)*
                    min(a,b)
    end
    return nothing
end

# natural parameter domain of a pcurve record — splines and conic-reparam
# traces are bounded by their knot tables; elementary curves are unbounded
function _brep_pc_domain(pc)
    if hasproperty(pc,:spl2d)
        k=pc.spl2d[1]
        return (k[1],k[end])
    elseif hasproperty(pc,:tan2d)
        k=pc.tan2d[1].knots
        return (k[1],k[end])
    elseif hasproperty(pc,:tan2dv)
        k=pc.tan2dv[1].knots
        return (k[1],k[end])
    end
    return (-Inf,Inf)
end

# Newton refinement of a point-on-pcurve parameter over [lo,hi] — the
# g(t)=(p(t)−uv)·p′(t) normal-equation root, seeded on the curve's grid.
# `nothing` when no in-range root matches within `tol`.
function _brep_pc_project(pc,uv,lo,hi,tol)
    r=_brep_pc_project_res(pc,uv,lo,hi)
    r===nothing && return nothing
    t,res=r
    scl=max(1.0,abs(uv[1]),abs(uv[2]))
    res<10tol*scl || return nothing
    return t
end

# The grid spans of a B-spline pcurve over [lo,hi] and the box of each
# span's poles: `(bounds, boxes)`, or `nothing` when a box is not finite.
# They depend on the spline and the interval only, and a fragment pass
# projects thousands of points onto the same trimmed section curve; each
# projection rebuilt them (with the box order, a third of the coax bend's
# fragment time; 50,000 projections there fall on 78 (spline, interval)
# pairs). A Boolean operation keeps the layouts while it runs
# (`_brep_with_span_layouts`): per pole vector, found by its identity, and
# checked bit for bit against copies of the knots and poles, so a spline
# changed in place reads as a miss. They are dropped with the operation. A
# table outliving it could not hit again: the next operation works on a
# fresh copy of the model, whose vectors are new objects. It would only
# keep the poles of finalized models alive (about 0.45 MB per sphere
# section) and carry the precompile workload's entries in the package image.
struct _BRepSplSpanLayout
    knots::Vector{Float64}
    cps::Vector{NTuple{2,Float64}}
    p::Int
    lo::Float64
    hi::Float64
    bounds::Vector{Float64}
    boxes::Union{Nothing,Vector{NTuple{4,Float64}}}
end
struct _BRepSplSpanLayouts
    table::IdDict{Vector{NTuple{2,Float64}},Vector{_BRepSplSpanLayout}}
    lock::ReentrantLock
end
_BRepSplSpanLayouts()=_BRepSplSpanLayouts(
    IdDict{Vector{NTuple{2,Float64}},Vector{_BRepSplSpanLayout}}(),ReentrantLock())
const _BREP_SPL_SPAN_LAYOUTS=
    Base.ScopedValues.ScopedValue{Union{Nothing,_BRepSplSpanLayouts}}(nothing)

# `f()` with a span layout table: the enclosing operation's, or a new one
# that lives exactly as long as this call.
function _brep_with_span_layouts(f)
    _BREP_SPL_SPAN_LAYOUTS[]===nothing || return f()
    return Base.ScopedValues.with(f,_BREP_SPL_SPAN_LAYOUTS=>_BRepSplSpanLayouts())
end

@inline function _brep_bits_equal(a::Vector{T},b::Vector{T}) where {T}
    length(a)==length(b) || return false
    GC.@preserve a b begin
        return Base.memcmp(pointer(a),pointer(b),sizeof(T)*length(a))==0
    end
end

function _brep_spl_span_layout(knots,p::Int,cps,lo::Float64,hi::Float64)
    layouts=_BREP_SPL_SPAN_LAYOUTS[]
    (layouts!==nothing && knots isa Vector{Float64} &&
     cps isa Vector{NTuple{2,Float64}}) ||
        return _brep_spl_span_layout_build(knots,p,cps,lo,hi)
    hit=nothing
    lock(layouts.lock)
    try
        entries=get(layouts.table,cps,nothing)
        if entries!==nothing
            for entry in entries
                if entry.p==p && entry.lo===lo && entry.hi===hi &&
                        _brep_bits_equal(entry.knots,knots) &&
                        _brep_bits_equal(entry.cps,cps)
                    hit=entry;break
                end
            end
        end
    finally
        unlock(layouts.lock)
    end
    if hit===nothing
        layout=_brep_spl_span_layout_build(knots,p,cps,lo,hi)
        bounds,boxes=layout===nothing ? (Float64[],nothing) : layout
        hit=_BRepSplSpanLayout(copy(knots),copy(cps),p,lo,hi,bounds,boxes)
        lock(layouts.lock)
        try
            entries=get!(()->_BRepSplSpanLayout[],layouts.table,cps)
            length(entries)>=16 && empty!(entries)
            push!(entries,hit)
        finally
            unlock(layouts.lock)
        end
    end
    hit.boxes===nothing && return nothing
    return hit.bounds,hit.boxes
end

function _brep_spl_span_layout_build(knots,p::Int,cps,lo::Float64,hi::Float64)
    npoles=length(cps);count=length(knots)
    bounds=Float64[lo]
    last_knot=NaN
    for k in knots
        k==last_knot && continue
        last_knot=k
        lo-1e-12<k<hi+1e-12 && push!(bounds,Float64(k))
    end
    push!(bounds,Float64(hi))
    sort!(bounds)
    spans=length(bounds)-1
    spans>=1 || return nothing
    at=Vector{Int}(undef,spans)            # knot span of each grid span
    # `searchsortedlast(knots,mid)` for increasing mids: one walk over the
    # knots instead of a binary search per span
    position=0
    for k in 1:spans
        mid=clamp((bounds[k]+bounds[k+1])/2,knots[1],knots[end])
        while position<count && !(mid<knots[position+1])
            position+=1
        end
        at[k]=clamp(position,p+1,count-p-1)
    end
    boxes=Vector{NTuple{4,Float64}}(undef,spans)
    for k in 1:spans
        umin=vmin=Inf;umax=vmax=-Inf
        # the span's own poles, and the next span's: the last node sits on
        # the right knot and can be evaluated there
        for i in at[k]-p:at[min(k+1,spans)]
            1<=i<=npoles || continue
            pole=cps[i]
            umin=min(umin,pole[1]);umax=max(umax,pole[1])
            vmin=min(vmin,pole[2]);vmax=max(vmax,pole[2])
        end
        (isfinite(umin) && isfinite(umax) && isfinite(vmin) && isfinite(vmax)) ||
            return nothing
        boxes[k]=(umin,umax,vmin,vmax)
    end
    return bounds,boxes
end

# The node of `_brep_pc_grid(pc,lo,hi;subs)` nearest to `uv`, the first one
# in grid order among equals, for a plain B-spline pcurve; `nothing` for
# any other record. Every projection onto a fitted trace walked that whole
# grid (five points in each of some 1,400 knot spans, about 300 projections
# in one sphere/box Boolean: 2.2 million evaluations). A knot span lies in
# the box of its poles, so the distance from `uv` to that box bounds what
# any of its nodes can reach: the spans are visited nearest box first and
# the walk ends when no box left can beat the node in hand.
function _brep_spl_nearest_node(pc,uv,lo,hi;subs::Int=4)
    hasproperty(pc,:spl2d) || return nothing
    knots,deg,cps=pc.spl2d
    (deg isa Integer && 0<=deg<=7 && length(cps)>deg) || return nothing
    layout=_brep_spl_span_layout(knots,Int(deg),cps,Float64(lo),Float64(hi))
    layout===nothing && return nothing
    bounds,boxes=layout
    spans=length(boxes)
    reach=Vector{Float64}(undef,spans)     # squared distance to the box
    @inbounds for k in 1:spans
        umin,umax,vmin,vmax=boxes[k]
        du=max(umin-uv[1],0.0,uv[1]-umax);dv=max(vmin-uv[2],0.0,uv[2]-vmax)
        reach[k]=du*du+dv*dv
    end
    # The spans are visited in the stable order of `sortperm(reach)` until a
    # box is farther than the node in hand. Only the boxes within reach of
    # the first span's best node can be visited at all, so those few are
    # ordered instead of every span: sorting all of them was a third of a
    # projection, and a coax bend's fragments project 10^5 points.
    first_span=1
    @inbounds for k in 2:spans
        reach[k]<reach[first_span] && (first_span=k)
    end
    state=_brep_spl_visit_span(pc,uv,bounds,subs,first_span,
        (bounds[1],Inf,typemax(Int)))
    limit=state[2]*(1.0+1.0e-9)
    candidates=Int[]
    @inbounds for k in 1:spans
        k!=first_span && !(reach[k]>limit) && push!(candidates,k)
    end
    sort!(candidates;by=k->(reach[k],k))
    for k in candidates
        # a box strictly farther than the node in hand (rounding allowed
        # for) holds no nearer node, and no equal one either
        reach[k]>state[2]*(1.0+1.0e-9) && break
        state=_brep_spl_visit_span(pc,uv,bounds,subs,k,state)
    end
    best,bd,_=state
    isfinite(bd) || return nothing
    return best
end

function _brep_spl_visit_span(pc,uv,bounds,subs,k,state)
    best,bd,best_index=state
    lower=bounds[k];upper=bounds[k+1]
    for j in 0:subs
        t=fma(upper-lower,j/subs,lower)
        q=_brep_pc_eval(pc,t)
        d2=(q[1]-uv[1])*(q[1]-uv[1])+(q[2]-uv[2])*(q[2]-uv[2])
        index=(subs+1)*(k-1)+j+1
        if d2<bd || (d2==bd && index<best_index)
            bd=d2;best=t;best_index=index
        end
    end
    return (best,bd,best_index)
end

# project uv onto pc over [lo,hi] — returns (t, uv residual) at the
# converged nearest point regardless of tolerance
function _brep_pc_project_res(pc,uv,lo,hi)
    best=_brep_spl_nearest_node(pc,uv,lo,hi)
    if best===nothing
        ts=_brep_pc_grid(pc,lo,hi;subs=4)
        best=ts[1];bd=Inf
        for t in ts
            p=_brep_pc_eval(pc,t)
            d2=(p[1]-uv[1])*(p[1]-uv[1])+(p[2]-uv[2])*(p[2]-uv[2])
            d2<bd && (bd=d2;best=t)
        end
    end
    t=best
    for _ in 1:40
        p,d1,d2=_occ_pcurve_d2(pc,t)
        r=(p[1]-uv[1],p[2]-uv[2])
        g=r[1]*d1[1]+r[2]*d1[2]
        gp=d1[1]*d1[1]+d1[2]*d1[2]+r[1]*d2[1]+r[2]*d2[2]
        gp==0.0 && break
        step=g/gp
        t=clamp(t-step,lo,hi)
        abs(step)<=2eps(Float64)*max(1.0,abs(t)) && break
    end
    p=_brep_pc_eval(pc,t)
    return t,hypot(p[1]-uv[1],p[2]-uv[2])
end

# ── operand extraction ──────────────────────────────────────────────────────

@inline _brep_plane_uv(sg,p) =
    (d=_b3(p,sg.center); (_b3dot(d,sg.X),_b3dot(d,sg.Y)))

function _brep_edge_curve(m::GeoModel,ctag::Int)
    rec=get(m.curve_geometry,ctag,nothing)
    a,b=m.curves[ctag]
    if rec===nothing || !hasproperty(rec,:occ)
        pa=m.points[a];pb=m.points[b]
        d=_b3(pb,pa);len=_b3norm(d)
        return (kind=:line,o=pa,d=(d[1]/len,d[2]/len,d[3]/len)),0.0,len
    elseif rec.occ===:line ||
            (rec.occ===:copied_curve && get(rec,:converted_from,nothing)===:line)
        # NURBS-converted records keep the analytic parametrization as inert
        # metadata — the materializer consumes the preserved shadow, whose
        # locus is bitwise identical.
        return (kind=:line,o=rec.origin,d=rec.dir),rec.t0,rec.t1
    elseif rec.occ===:circle ||
            (rec.occ===:copied_curve && rec.curve isa _ModelOCCReparamCurve &&
             get(rec,:converted_from,nothing)===:circle)
        return (kind=:circle,c=rec.center,n=rec.n,x=rec.X,y=rec.Y,r=rec.r),
               rec.t0,rec.t1
    elseif rec.occ===:ellipse ||
            (rec.occ===:copied_curve && rec.curve isa _ModelOCCReparamCurve &&
             get(rec,:converted_from,nothing)===:ellipse)
        # like the converted line/circle shadows above: a NURBS-converted
        # ellipse keeps its analytic record as inert metadata — the same
        # evaluator `_occ_ellipse_point` serves both forms bitwise.
        return (kind=:ellipse,c=rec.center,n=rec.n,x=rec.X,y=rec.Y,
                rx=rec.rx,ry=rec.ry,g=rec),rec.t0,rec.t1
    elseif rec.occ===:copied_curve && hasproperty(rec,:curve)
        # imported/swept B-spline or NURBS edge — the record owns the exact
        # `_ModelOCCNURBSCurve`/`_ModelOCCReparamCurve` evaluator; the engine
        # consumes it through `_brep_curve_eval`/`_brep_curve_param`.
        return (kind=:bspline,curve=rec.curve,g=rec,
                ctype=get(m.curve_types,ctag,:copied_curve)),rec.t0,rec.t1
    elseif rec.occ===:surface_iso && hasproperty(rec,:face) &&
            _model_nurbs_surface(rec.face)
        # isoparametric edge of a tensor patch — the composed
        # surface∘lin2d evaluator rides the patch exactly; the seed
        # polyline supplies knots/controls for grids and projections
        lo,hi=minmax(rec.t0,rec.t1)
        n=max(9,2*length(unique(rec.axis==1 ?
            rec.face.patch.surface.knots_u :
            rec.face.patch.surface.knots_v))+1)
        pts=[_model_surface_iso_point(rec,fma(hi-lo,i/(n-1),lo))
             for i in 0:n-1]
        pknots=Float64[lo,lo]
        append!(pknots,[fma(hi-lo,i/(n-1),lo) for i in 1:n-2])
        push!(pknots,hi,hi)
        poly=NURBS.NURBSCurve(1,pknots,pts)
        pc=rec.axis==1 ? (lin2d=((0.0,rec.fixed),(1.0,0.0)),) :
                         (lin2d=((rec.fixed,0.0),(0.0,1.0)),)
        ev=_ModelOCCSectionCurve(:bspline,rec.face,pc,poly)
        return (kind=:bspline,curve=ev,g=rec,
                ctype=get(m.curve_types,ctag,:surface_iso)),rec.t0,rec.t1
    elseif rec.occ===:degenerate
        return (kind=:degenerate,xyz=m.points[a]),rec.t0,rec.t1
    end
    throw(ArgumentError("_brep_edge_curve: unsupported curve record"))
end

# 3-D sample points of a stored curve loop's traversal: edge start points
# plus arc midpoints (an arc's winding contribution needs a sample inside
# the span).
function _brep_wire_pts(m::GeoModel,loop_tag::Int)
    pts=NTuple{3,Float64}[]
    for ce in m.loops[loop_tag]
        a,b=m.curves[abs(ce)]
        push!(pts,m.points[ce>0 ? a : b])
        curve,t0,t1=_brep_edge_curve(m,abs(ce))
        # an arc's winding contribution needs a sample inside the span —
        # every non-straight evaluable curve contributes its midpoint
        curve.kind in (:line,:degenerate) && continue
        if a==b
            # a closed edge's two endpoint samples coincide — the winding
            # comes from interior samples in the signed traversal order.
            for i in (ce>0 ? (1:3) : (3:-1:1))
                push!(pts,_brep_curve_eval(curve,t0+(t1-t0)*i/4))
            end
        else
            push!(pts,_brep_curve_eval(curve,(t0+t1)/2))
        end
    end
    return pts
end

# One circular rim, possibly split into arcs or closed by a chord, fixes
# its plane analytically. Fitting a tiny cap to translated points can tilt
# its plane enough for two adjacent cylinder caps to appear nonparallel.
function _brep_cap_circle(m::GeoModel,stag::Int)
    length(m.surfaces[stag])==1 || return nothing
    rim=nothing
    chord=nothing
    for sc in m.loops[only(m.surfaces[stag])]
        c,_,_=_brep_edge_curve(m,abs(sc))
        if c.kind===:circle
            if rim!==nothing
                c.c==rim.c && c.r==rim.r || return nothing
                _b3norm(_b3cross(c.n,rim.n))<_BREP_TOL || return nothing
            end
            rim=c
        elseif c.kind===:line && chord===nothing
            chord=m.curves[abs(sc)]
        else
            return nothing
        end
    end
    rim===nothing && return nothing
    if chord!==nothing
        for p in chord
            abs(_b3dot(_b3(m.points[p],rim.c),rim.n))<_BREP_TOL || return nothing
        end
    end
    return rim
end

# Synthesize a :plane record for a native plane surface so every operand face
# carries an occ-style record. The record's `axis` must match the outer
# wire's winding normal — the surface-loop sign then reads the use reversal
# uniformly across operands (`orev·axis` = outward); the frame's exact
# fitted normal supplies the magnitude, the winding supplies the sign.
function _brep_plane_record(m::GeoModel,stag::Int,caller::AbstractString)
    frame=_model_plane_frame(m,stag,caller)
    n=BRep._newell_normal(_brep_wire_pts(m,m.surfaces[stag][1]))
    rim=_brep_cap_circle(m,stag)
    if rim!==nothing
        axis=_b3dot(n,rim.n)<0 ? .-rim.n : rim.n
        X,Y=_occ_ax2_setx(axis,frame.first_direction)
        return (occ=:plane,center=rim.c,axis=axis,X=X,Y=Y,
                reversed=false,pcurves=Dict{Int,NamedTuple}())
    end
    if _b3dot(n,frame.normal)<0
        return (occ=:plane,center=frame.origin,axis=.-frame.normal,
                X=frame.first_direction,Y=.-frame.second_direction,
                reversed=false,pcurves=Dict{Int,NamedTuple}())
    end
    return (occ=:plane,center=frame.origin,axis=frame.normal,
            X=frame.first_direction,Y=frame.second_direction,
            reversed=false,pcurves=Dict{Int,NamedTuple}())
end

# The pcurve of an edge on a synthesized plane record. A line projects its
# endpoints over its own parameter range; a circle projects its center and
# X direction into the face frame. An anti-aligned circle (e.g. a hole rim
# wound against the face normal) traces a left-handed uv circle, which a
# right-handed `circ2d` cannot represent — the `neg2d` wrapper evaluates
# the same record at −t, exactly the mirrored trace.
function _brep_synth_pcurve(sg,curve::NamedTuple,t0,t1,caller::AbstractString)
    if curve.kind===:circle
        xu=(_b3dot(curve.x,sg.X),_b3dot(curve.x,sg.Y))
        pc=(circ2d=(_brep_plane_uv(sg,curve.c),xu,curve.r),)
        return _b3dot(curve.n,_b3cross(sg.X,sg.Y))>=0 ? pc : (neg2d=(pc,),)
    elseif curve.kind===:ellipse
        # exact frame projection — same handedness rule as the circle
        xu=(_b3dot(curve.x,sg.X),_b3dot(curve.x,sg.Y))
        pc=(ellips2d=(_brep_plane_uv(sg,curve.c),xu,curve.rx,curve.ry),)
        return _b3dot(curve.n,_b3cross(sg.X,sg.Y))>=0 ? pc : (neg2d=(pc,),)
    elseif curve.kind===:bspline
        cv=curve.curve
        if cv isa _ModelOCCNURBSCurve &&
                all(w->w==1.0,cv.curve.weights)
            # exact: the plane's orthonormal projection acts on the poles
            # affinely — a non-rational B-spline's uv trace is the B-spline
            # of its projected control points over the same knots
            cps=NTuple{2,Float64}[
                _brep_plane_uv(sg,c) for c in cv.curve.controls]
            return (spl2d=(cv.curve.knots,cv.curve.degree,cps),)
        end
        # rational / reparametrized trace — the importer's own convention:
        # a monotone C1 cubic through edge-parameter samples
        ts=[t0+(t1-t0)*i/16 for i in 0:16]
        uvs=[_brep_plane_uv(sg,_brep_curve_eval(curve,t)) for t in ts]
        return (spl2d=_pchip_bspline_2d(ts,uvs),)
    end
    curve.kind in (:line,:degenerate) || throw(ArgumentError(
        "$caller: unsupported $(curve.kind) edge on an untyped plane"))
    o=_brep_plane_uv(sg,_brep_curve_eval(curve,t0))
    e=_brep_plane_uv(sg,_brep_curve_eval(curve,t1))
    dt=t1-t0
    return (lin2d=(o,((e[1]-o[1])/dt,(e[2]-o[2])/dt)),)
end

function _brep_extract(m::GeoModel,tag::Int,caller::AbstractString)
    pts=NTuple{3,Float64}[];ptags=Int[]
    edges=NamedTuple[];ctags=Int[]
    faces=NamedTuple[]
    pmap=Dict{Int,Int}();emap=Dict{Int,Int}()
    function vertex(p)
        get!(pmap,p) do
            push!(pts,m.points[p]);push!(ptags,p);length(pts)
        end
    end
    for shell in m.volumes[tag]
        first_face=length(faces)+1
        for ssigned in m.surface_loops[shell]
            stag=abs(ssigned);orev=ssigned>0 ? 1 : -1
            sg=get(m.surface_geometry,stag,nothing)
            occ_face=sg!==nothing && hasproperty(sg,:occ)
            occ_face || (sg=_brep_plane_record(m,stag,caller))
            wires=Vector{Tuple{Int,Int,NamedTuple}}[]
            for loop_tag in m.surfaces[stag]
                wire=Tuple{Int,Int,NamedTuple}[]
                for sc in m.loops[loop_tag]
                    ctag=abs(sc);sgn=sc>0 ? 1 : -1
                    eidx=get!(emap,ctag) do
                        curve,t0,t1=_brep_edge_curve(m,ctag)
                        a,b=m.curves[ctag]
                        push!(edges,(curve=curve,t0=t0,t1=t1,
                                     v1=vertex(a),v2=vertex(b)))
                        push!(ctags,ctag);length(edges)
                    end
                    local pc
                    if occ_face
                        ent=_brep_occ_face_pc(m,sg,ctag,stag,caller)
                        pc=(sgn<0 && ent.rev!==nothing) ? ent.rev : ent.fwd
                        pc===nothing && throw(ArgumentError(
                            "$caller: Surface[$stag] lacks a pcurve for " *
                            "Curve[$ctag]"))
                        erec=get(m.curve_geometry,ctag,nothing)
                        if erec===nothing || !hasproperty(erec,:occ)
                            # A record-free edge (an untyped materialized
                            # line) stores its pcurve on the `[0,1]`
                            # segment parameter; the engine runs it on the
                            # arc-length `[t0,t1]` convention — restretch
                            # the trace to this edge's range.
                            e=edges[eidx]
                            Δ=e.t1-e.t0
                            pc=_occ_pcurve_reparam(pc,-e.t0/Δ,1.0/Δ)
                        end
                    else
                        e=edges[eidx]
                        pc=_brep_synth_pcurve(sg,e.curve,e.t0,e.t1,caller)
                    end
                    push!(wire,(eidx,sgn,pc))
                end
                push!(wires,wire)
            end
            isempty(wires) && throw(ArgumentError(
                "$caller: Surface[$stag] has no boundary wires"))
            push!(faces,(sg=sg,stag=stag,orev=orev,wires=wires))
        end
        _brep_orient_shell!(m,faces,first_face,edges)
    end
    isempty(faces) && throw(ArgumentError(
        "$caller: Volume[$tag] has no materialized boundary"))
    return (pts=pts,ptags=ptags,edges=edges,ctags=ctags,faces=faces)
end

# A `.geo` shell of Plane Surfaces need not be oriented: its Surface Loop
# lists every face positive whatever way each Curve Loop winds (Gmsh's
# examples/boolean/simple4.geo), and OpenCASCADE sews it into a solid of
# positive volume. A shell holding such untyped faces is made consistent
# here: faces sharing an edge must traverse it opposite ways, starting from
# an OpenCASCADE face (whose use is trusted) or the first face, and an
# all-planar shell enclosing a negative volume is turned inside out.
function _brep_orient_shell!(m::GeoModel,faces,first_face::Int,edges)
    idx=first_face:length(faces)
    typed0(k)=hasproperty(get(m.surface_geometry,faces[k].stag,(;)),:occ)
    all(typed0,idx) && return faces
    # an all-planar shell is oriented by its enclosed volume alone (a
    # Plane Surface of the `.geo` kernel carries an OpenCASCADE plane record
    # whose normal follows its Curve Loop, not the solid); with curved
    # faces the OpenCASCADE faces' uses are trusted
    planar=all(k->faces[k].sg.occ===:plane,idx)
    typed(k)=!planar && typed0(k)
    uses=Dict{Int,Vector{Tuple{Int,Int}}}()
    for k in idx, wire in faces[k].wires, (eidx,sgn,_) in wire
        push!(get!(Vector{Tuple{Int,Int}},uses,eidx),(k,sgn))
    end
    orev=Dict{Int,Int}()
    order=sort(collect(idx);by=k->typed(k) ? 0 : 1)
    for seed in order
        haskey(orev,seed) && continue
        orev[seed]=faces[seed].orev
        queue=[seed]
        while !isempty(queue)
            k=popfirst!(queue)
            for wire in faces[k].wires, (eidx,sgn,_) in wire
                for (j,sj) in uses[eidx]
                    (j==k || haskey(orev,j)) && continue
                    typed(j) && (orev[j]=faces[j].orev;push!(queue,j);continue)
                    orev[j]=-sgn*orev[k]*sj
                    push!(queue,j)
                end
            end
        end
    end
    if planar
        vol=0.0
        origin=nothing
        for k in idx
            lt=m.surfaces[faces[k].stag]
            pts=_brep_wire_pts(m,lt[1])
            n=BRep._newell_normal(pts)
            outer_area=_b3norm(n)
            outer_area==0.0 && continue
            area=outer_area
            for h in lt[2:end]
                area-=_b3norm(BRep._newell_normal(_brep_wire_pts(m,h)))
            end
            origin===nothing && (origin=pts[1])
            p=_b3(pts[1],origin)
            vol+=orev[k]*_b3dot(p,n)*area/outer_area
        end
        vol<0 && for k in idx
            orev[k]=-orev[k]
        end
    end
    for k in idx
        orev[k]==faces[k].orev || (faces[k]=merge(faces[k],(orev=orev[k],)))
    end
    return faces
end

# pcurve entry `(fwd,rev)` for an edge on an OCC-geometry face — the stored
# pcurve table, or the domain-axis lin2d for a `surface_iso` boundary edge
# of an untrimmed tensor patch (which carries no pcurve table).
function _brep_occ_face_pc(m,sg,ctag,stag,caller)
    pcdict=hasproperty(sg,:pcurves) ? sg.pcurves : nothing
    ent=pcdict===nothing ? nothing : get(pcdict,ctag,nothing)
    ent===nothing || return ent
    erec0=get(m.curve_geometry,ctag,nothing)
    (erec0!==nothing && hasproperty(erec0,:occ) &&
     erec0.occ===:surface_iso && hasproperty(erec0,:face) &&
     hasproperty(erec0.face,:patch) && hasproperty(sg,:patch) &&
     erec0.face.patch===sg.patch) || throw(ArgumentError(
        "$caller: Surface[$stag] lacks a pcurve for Curve[$ctag]"))
    return (fwd=erec0.axis==1 ?
            (lin2d=((0.0,erec0.fixed),(1.0,0.0)),) :
            (lin2d=((erec0.fixed,0.0),(0.0,1.0)),),
            rev=nothing)
end

# ── 2-D wire containment (even-odd parity) ──────────────────────────────────

# Rightward crossings of a horizontal ray from (pu,pv) against one pcurve over
# the edge's parameter range. Half-open convention: a vertex-level crossing
# counts only when the edge enters the half-plane from below.
function _brep_pc_ray_crossings(pc,t0,t1,pu,pv,tol)
    if hasproperty(pc,:neg2d)
        return _brep_pc_ray_crossings(pc.neg2d[1],-t1,-t0,pu,pv,tol)
    end
    lo,hi=minmax(t0,t1)
    if hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        (iszero(d[2]) || abs(d[2])<tol) && return 0
        t=(pv-o[2])/d[2]
        (t<lo-tol || t>hi+tol) && return 0
        x=o[1]+t*d[1]
        x<=pu+tol && return 0
        (t<=lo+tol && d[2]<0) && return 0
        (t>=hi-tol && d[2]>0) && return 0
        return 1
    elseif hasproperty(pc,:circ2d)
        c,x,r=pc.circ2d
        dy=pv-c[2]
        dy*dy>r*r && return 0
        # u(t)=c1+r·cos(t+α), v(t)=c2+r·sin(t+α), α=atan2(x2,x1)
        α=atan(x[2],x[1])
        β=asin(clamp(dy/r,-1.0,1.0))
        hits=0
        for γ in (β,π-β)
            t=mod(γ-α,_OCC_TWO_PI)
            px=c[1]+r*cos(γ)
            px<=pu+tol && continue
            # v'(t)=r·cos(t+α)=px−c1 — the endpoint rule mirrors lin2d: a
            # crossing at an arc's v-lower endpoint counts, at its v-upper
            # endpoint does not (vertex crossings count exactly once).
            dv=r*cos(γ)
            ok=false
            for k in -2:2
                tk=t+k*_OCC_TWO_PI
                (tk<lo-tol || tk>hi+tol) && continue
                if (tk>lo+tol && tk<hi-tol) ||
                   (tk<=lo+tol && dv>0) || (tk>=hi-tol && dv<0)
                    ok=true;break
                end
            end
            ok && (hits+=1)
        end
        return hits
    elseif hasproperty(pc,:ellips2d)
        o,x,a,b=pc.ellips2d
        # v(t)=o2+a·x2·cos+b·x1·sin — A·cos+B·sin=pv−o2
        A=a*x[2];B=b*x[1];C=pv-o[2]
        amp=hypot(A,B)
        amp<tol && return 0
        abs(C)>amp && return 0
        φ=atan(B,A);δ=acos(clamp(C/amp,-1.0,1.0))
        hits=0
        for γ in (φ-δ,φ+δ)
            px=o[1]+a*x[1]*cos(γ)-b*x[2]*sin(γ)
            px<=pu+tol && continue
            dv=-a*x[2]*sin(γ)+b*x[1]*cos(γ)
            ok=false
            for k in -2:2
                tk=γ+k*_OCC_TWO_PI
                (tk<lo-tol || tk>hi+tol) && continue
                if (tk>lo+tol && tk<hi-tol) ||
                   (tk<=lo+tol && dv>0) || (tk>=hi-tol && dv<0)
                    ok=true;break
                end
            end
            ok && (hits+=1)
        end
        return hits
    end
    # generic records (spl2d, tan2d/tan2dv): sign changes of v(t)−pv over
    # the curve's own sample grid; tangency on the ray adds an even count,
    # so parity follows the interior sign-change roots alone
    hits=0
    for t in _brep_spl_linear_roots(t->_brep_pc_eval(pc,t)[2]-pv,pc,0,
                                    0.0,1.0,-Float64(pv),lo,hi,tol;
                                    tangents=false)
        px=_brep_pc_eval(pc,t)[1]
        px<=pu+tol && continue
        dv=_brep_pc_tangent(pc,t)[2]
        if (t>lo+tol && t<hi-tol) ||
           (t<=lo+tol && dv>0) || (t>=hi-tol && dv<0)
            hits+=1
        end
    end
    return hits
end

function _brep_uv_in_wire(edges,wire,pu,pv,tol)
    crossings=0
    for (eidx,sign,pc) in wire
        e=edges[eidx]
        crossings+=_brep_pc_ray_crossings(pc,e.t0,e.t1,pu,pv,tol)
    end
    return isodd(crossings)
end

# uv containment against a face (inside outer wire, outside hole wires).
function _brep_uv_in_face(edges,face,uv,tol)
    _brep_uv_in_wire(edges,face.wires[1],uv[1],uv[2],tol) || return false
    for k in 2:length(face.wires)
        _brep_uv_in_wire(edges,face.wires[k],uv[1],uv[2],tol) && return false
    end
    return true
end

# ── surface × surface sections ──────────────────────────────────────────────

_brep_pc_line_on_plane(sg,o,d) =
    (lin2d=(_brep_plane_uv(sg,o),(_b3dot(d,sg.X),_b3dot(d,sg.Y))),)

# A section circle's uv trace is a right-handed circ2d only when the
# circle's normal agrees with the uv frame's handedness; an anti-aligned
# trace mirrors the parameter — the neg2d wrapper evals the same record at
# −t so pcurve params keep tracking the edge parameter. Synthesized plane
# records may carry a left-handed frame (axis mirrored out of X×Y), so the
# test runs against X×Y rather than axis.
function _brep_pc_circ_on_plane(sg,c,n,x,r)
    pc=(circ2d=(_brep_plane_uv(sg,c),(_b3dot(x,sg.X),_b3dot(x,sg.Y)),r),)
    return _b3dot(n,_b3cross(sg.X,sg.Y))>=0 ? pc : (neg2d=(pc,),)
end

# Start angle and direction (±1) in u of the circle with normal n and start
# direction x about the axis of sg: u runs from X to Y, clockwise about the axis
# in the left-handed frame of a mirrored surface. A circle running against u
# goes down from its start, on the seam from 2π.
function _brep_circle_u(sg,n,x)
    sgn=_b3dot(n,_b3cross(sg.X,sg.Y))>=0 ? 1.0 : -1.0
    u0=atan(_b3dot(x,sg.Y),_b3dot(x,sg.X));u0<0 && (u0+=_OCC_TWO_PI)
    sgn<0 && u0==0 && (u0=_OCC_TWO_PI)
    return u0,sgn
end

# circle at constant height on a cylinder/cone-like uv domain (u=angle,v=z).
function _brep_pc_circ_on_cylinder(sg,center,n,x,r)
    u0,sgn=_brep_circle_u(sg,n,x)
    v=_b3dot(_b3(center,sg.center),sg.axis)
    if sg.occ===:cone
        # cone v is slant length along the generatrix, not axial height
        _,csa=_gm_sincos(_gm_atan((sg.r2-sg.r1)/sg.height))
        v/=csa
    end
    return (lin2d=((u0,v),(sgn,0.0)),)
end

# Pcurve(s) of a 3-D section circle on a sphere uv domain (u=lon,v=lat).
# A sphere section trace is representable as lin2d only in two cases:
#   latitude circle — the circle's plane ⊥ the polar axis (n∥axis): the
#     trace is a horizontal line u=u0+t·sgn at constant v;
#   meridian great circle — the circle's plane contains the axis and the
#     sphere center: the trace is two vertical half-lines at antipodal
#     longitudes, split at the poles. On each pole-to-pole half the latitude
#     is piecewise-linear in the circle parameter: v=π/2+δ−θ over
#     θ∈[δ,δ+π] and v=θ−δ−3π/2 over θ∈[δ+π,δ+2π], with
#     δ=atan2(y·axis,x·axis) the north-pole parameter.
# Every other section has a sinusoidal uv trace the model cannot represent —
# it must fail rather than approximate.
function _brep_sphere_section_pcs(sg,c,n,x,y,r,caller)
    axn=_b3dot(n,sg.axis)
    dc=_b3(c,sg.center)
    z=_b3dot(dc,sg.axis)
    rho=_b3norm(_b3(dc,_b3mul(sg.axis,z)))
    if abs(abs(axn)-1.0)<=_BREP_TOL && rho<=_BREP_TOL
        u0,sgn=_brep_circle_u(sg,n,x)
        v=atan(z,r)
        return NamedTuple[(lin2d=((u0,v),(sgn,0.0)),)]
    end
    if abs(axn)<=_BREP_TOL && rho<=_BREP_TOL &&
            abs(r-sg.radius)<=_BREP_TOL*max(1.0,sg.radius)
        xa=_b3dot(x,sg.axis);ya=_b3dot(y,sg.axis)
        δ=atan(ya,xa)
        out=NamedTuple[]
        for (tm,vo,vd) in ((δ+π/2,π/2+δ,-1.0),(δ+3π/2,-δ-3π/2,1.0))
            p=_b3add(c,_b3add(_b3mul(x,r*cos(tm)),_b3mul(y,r*sin(tm))))
            u=_brep_surface_uv(sg,p)[1]
            push!(out,(lin2d=((u,vo),(0.0,vd)),))
        end
        return out
    end
    throw(ArgumentError(
        "$caller: sphere section pcurve is not representable " *
        "(non-latitude, non-meridian circle)"))
end

# Is a section circle's sphere-domain pcurve lin2d-representable? — the
# same latitude/meridian conditions `_brep_sphere_section_pcs` enforces.
function _brep_sphere_pc_ok(sg,c,n,r)
    axn=_b3dot(n,sg.axis)
    dc=_b3(c,sg.center)
    z=_b3dot(dc,sg.axis)
    rho=_b3norm(_b3(dc,_b3mul(sg.axis,z)))
    return (abs(abs(axn)-1.0)<=_BREP_TOL && rho<=_BREP_TOL) ||
           (abs(axn)<=_BREP_TOL && rho<=_BREP_TOL &&
            abs(r-sg.radius)<=_BREP_TOL*max(1.0,sg.radius))
end

# line (parallel to axis) at angle u0 on a cylinder/cone domain.
function _brep_pc_line_on_cylinder(sg,o,d)
    p0=_brep_surface_uv(sg,o)
    sgn=_b3dot(d,sg.axis)>=0 ? 1.0 : -1.0
    return (lin2d=(p0,(0.0,sgn)),)
end

# ── exact conic sections with a fitted chart trace ──────────────────────────
#
# A plane cuts a sphere in a circle and a cylinder (obliquely) in an ellipse;
# two spheres meet in a circle. The 3-D curve is exact even when its trace on
# the curved face's chart is no line, and its trace on a plane is an exact
# circ2d/ellips2d. Only the curved side's chart trace has to be fitted: a C1
# cubic through exact chart points with exact chart velocities, refined until
# it reproduces the conic to 1e-10·scale in space. The trace is laid out over
# three turns ([-2π,4π]) and marked `per2d`, which makes it a natively
# periodic pcurve like the conic itself — section spans may wrap the
# parameter origin instead of being cut there.

function _brep_conic_d1(curve,θ)
    s,c=_gm_sincos(θ)
    rx,ry=curve.kind===:circle ? (curve.r,curve.r) : (curve.rx,curve.ry)
    return _b3add(_b3mul(curve.x,-s*rx),_b3mul(curve.y,c*ry))
end

# Chart trace of the closed conic `curve` on the curved face surface `sg`,
# parametrized by the conic's own angle; `partner` is the other face of the
# section (its distance field becomes the trace's level set). `nothing` when
# the conic runs through a chart singularity or the fit does not converge —
# the caller then falls back to the level-set tracer.
function _brep_fit_conic_pc(sg,partner,curve)
    fld,_=_brep_partner_field(partner)
    uper=_brep_uperiod(sg);vper=_brep_vperiod(sg)
    c=curve.c
    # Translating the model should not loosen the fit beyond the
    # rounding error incurred by evaluating the translated points.
    radius=curve.kind===:circle ? curve.r : max(curve.rx,curve.ry)
    tolfit=max(1e-9*radius,64eps(max(radius,abs(c[1]),abs(c[2]),abs(c[3]))))
    # Invert the ellipse in the cylinder's frame. At an offset of 100,
    # rounding a 3 μm point in world coordinates displaces the angle by
    # several times the parameter tolerance, adding a spurious seam arc.
    chart,conic=sg,curve
    if sg.occ===:cylinder && curve.kind===:ellipse
        c0=_b3(curve.c,sg.center)
        chart=merge(sg,(center=(0.,0.,0.),))
        conic=merge(curve,(c=c0,g=merge(curve.g,(center=c0,))))
    end
    # exact chart point (on the branch nearest `ref`) and chart velocity
    function node(θ,ref)
        u,v=_brep_surface_uv(chart,_brep_curve_eval(conic,θ))
        if ref!==nothing
            uper>0 && (u+=uper*round((ref[1]-u)/uper))
            vper>0 && (v+=vper*round((ref[2]-v)/vper))
        end
        V=_brep_conic_d1(curve,θ)
        _,bu,bv=_occ_surface_d1(sg,u,v)
        a=_b3dot(bu,bu);b=_b3dot(bu,bv);d=_b3dot(bv,bv)
        det=a*d-b*b
        # chart singularity (pole, apex) on the conic
        det>1e-12*a*d || return nothing
        r1=_b3dot(V,bu);r2=_b3dot(V,bv)
        return (θ,(u,v),((d*r1-b*r2)/det,(a*r2-b*r1)/det))
    end
    # cubic Hermite point of the interval between two nodes
    function hermite(n0,n1,θ)
        h=n1[1]-n0[1];t=(θ-n0[1])/h
        h00=(1+2t)*(1-t)^2;h10=t*(1-t)^2;h01=t*t*(3-2t);h11=t*t*(t-1)
        return (h00*n0[2][1]+h10*h*n0[3][1]+h01*n1[2][1]+h11*h*n1[3][1],
                h00*n0[2][2]+h10*h*n0[3][2]+h01*n1[2][2]+h11*h*n1[3][2])
    end
    # The trace's fourth derivative peaks where the conic nears a chart
    # singularity, so the nodes are placed by bisection: an interval is
    # split until its Hermite cubic lifts onto the conic within `tolfit`.
    # A uniform layout needs ten times the knots for the same accuracy, and
    # every consumer of the trace pays for each of them.
    nodes=Vector{Any}(undef,0)
    first_node=node(0.0,nothing)
    first_node===nothing && return nothing
    push!(nodes,first_node)
    for i in 1:16
        nd=node(_OCC_TWO_PI*i/16,nodes[end][2])
        nd===nothing && return nothing
        push!(nodes,nd)
    end
    i=1
    while i<length(nodes)
        n0=nodes[i];n1=nodes[i+1]
        worst=0.0
        for frac in (0.25,0.5,0.75)
            θ=fma(n1[1]-n0[1],frac,n0[1])
            uv=hermite(n0,n1,θ)
            worst=max(worst,_b3dist(_brep_surface_eval(sg,uv[1],uv[2]),
                                    _brep_curve_eval(curve,θ)))
        end
        if worst<=tolfit
            i+=1
            continue
        end
        (n1[1]-n0[1]<1e-5 || length(nodes)>2048) && return nothing
        mid=(n0[1]+n1[1])/2
        nd=node(mid,hermite(n0,n1,mid))
        nd===nothing && return nothing
        insert!(nodes,i+1,nd)
    end
    n=length(nodes)-1
    turn=(nodes[end][2][1]-nodes[1][2][1],nodes[end][2][2]-nodes[1][2][2])
    ts3=Float64[];p3=NTuple{2,Float64}[];d3=NTuple{2,Float64}[]
    for k in -1:1, i in (k==-1 ? 1 : 2):n+1
        nd=nodes[i]
        push!(ts3,nd[1]+k*_OCC_TWO_PI)
        push!(p3,(nd[2][1]+k*turn[1],nd[2][2]+k*turn[2]))
        push!(d3,i==n+1 ? nodes[1][3] : nd[3])
    end
    knots,deg,cps=_hermite_bspline_2d(ts3,p3,d3)
    return (spl2d=(knots,deg,cps),
            lvl2d=(uv->fld(_brep_surface_eval(sg,uv[1],uv[2]))),
            per2d=_OCC_TWO_PI)
end

# A plane face bounded by straight edges lies in the convex hull of its
# vertices: with every vertex strictly inside the ball it cannot meet the
# sphere. A box inside a sphere then needs no sections at all — six circle
# traces used to be built and trimmed away again.
function _brep_plane_face_in_ball(S,f,sp)
    r2=(sp.radius*(1-1e-9))^2
    for wire in f.wires, (eidx,_,_) in wire
        e=S.edges[eidx]
        e.curve.kind===:line || return false
        for v in (e.v1,e.v2)
            d=_b3(S.pts[v],sp.center)
            _b3dot(d,d)<r2 || return false
        end
    end
    return true
end

# Face pairs that provably do not meet, decided from the faces themselves
# before their carrier surfaces are intersected.
# The untrimmed surfaces of nested elbows can intersect in an entirely
# discarded portion of each cylinder. Bound each chart by the convex
# hulls of its trim spans. The boxes may overlap. A negative decision
# is valid only after excluding every pair of patches.
function _brep_trim_wire(S,wire)
    spans=NTuple{6,Float64}[]
    ends=NTuple{2,Float64}[]
    for (i,_,pc) in wire
        e=S.edges[i]
        t0,t1=minmax(e.t0,e.t1)
        if hasproperty(pc,:neg2d)
            pc=pc.neg2d[1];t0,t1=-t1,-t0
        end
        hasproperty(pc,:lin2d) || hasproperty(pc,:spl2d) || return nothing
        a=_brep_pc_eval(pc,t0);b=_brep_pc_eval(pc,t1)
        push!(ends,a,b)
        if hasproperty(pc,:lin2d)
            push!(spans,(min(a[1],b[1]),min(a[2],b[2]),
                         max(a[1],b[1]),max(a[2],b[2]),a[2],b[2]))
        elseif hasproperty(pc,:spl2d)
            knots,p,P=pc.spl2d
            1<=p<=7 && length(knots)==length(P)+p+1 || return nothing
            knots[p+1]<=t0 && t1<=knots[end-p] || return nothing
            for j in p+1:length(P)
                lo=max(t0,knots[j]);hi=min(t1,knots[j+1])
                lo<hi || continue
                # A discontinuous trace has no well-defined crossing parity.
                lo>t0 && knots[j-p]==knots[j] && return nothing
                a=b=P[j]
                for k in j-p:j-1
                    a=min.(a,P[k]);b=max.(b,P[k])
                end
                push!(spans,(a...,b...,_brep_pc_eval(pc,lo)[2],
                             _brep_pc_eval(pc,hi)[2]))
            end
        end
    end
    # A wire that closes only modulo a period needs the normal section
    # calculation. Close roundoff gaps explicitly for the parity test.
    while !isempty(ends)
        a=pop!(ends)
        j=findfirst(b->max(abs(a[1]-b[1]),abs(a[2]-b[2]))<=_BREP_TOL,ends)
        j===nothing && return nothing
        b=ends[j];deleteat!(ends,j)
        a==b || push!(spans,(min(a[1],b[1]),min(a[2],b[2]),
                             max(a[1],b[1]),max(a[2],b[2]),a[2],b[2]))
    end
    return spans
end

function _brep_trim_boxes(S,f)
    spans=NTuple{6,Float64}[]
    for wire in f.wires
        # Keep the broad phase bounded even on heavily subdivided imports.
        length(wire)<=256 || return nothing
        part=_brep_trim_wire(S,wire)
        part===nothing && return nothing
        append!(spans,part)
    end
    isempty(spans) && return nothing
    all(s->all(isfinite,s),spans) || return nothing
    bounds=(minimum(first,spans),minimum(b->b[2],spans),
            maximum(b->b[3],spans),maximum(b->b[4],spans))
    # Imported frames can be non-orthonormal. The maximum absolute row
    # sum of their Gram matrix bounds the squared operator norm.
    sg=f.sg
    frame=(sg.X,sg.Y,sg.axis)
    stretch=sqrt(maximum(x->sum(y->abs(_b3dot(x,y)),frame),frame))
    isfinite(stretch) && stretch>0 || return nothing
    return (;spans,bounds,stretch)
end

function _brep_trim_overlaps(spans,b,v)
    # A span whose hull misses the rectangle and meets the centre ray
    # must lie wholly to its right or left at that height. Endpoint
    # parity counts all crossings, even for a tangent or looping span.
    inside=false
    for a in spans
        (a[3]<b[1] || a[4]<b[2] || a[2]>b[4]) && continue
        a[1]<=b[3] && return true
        inside=xor(inside,xor(a[5]>v,a[6]>v))
    end
    return inside
end

function _brep_chart_patch(sg,trim,b)
    u=b[1]/2+b[3]/2;v=b[2]/2+b[4]/2
    _brep_trim_overlaps(trim.spans,b,v) || return nothing
    du=(b[3]-b[1])*sg.radius/2
    dv=(b[4]-b[2])*(sg.occ===:sphere ? sg.radius : 1.0)/2
    # Bound the chart by arc length before applying the frame.
    rounding=64eps(max(abs(u),abs(v),1.0))*max(1.0,sg.radius)
    return (b,_brep_surface_eval(sg,u,v),trim.stretch*(hypot(du,dv)+rounding),du>=dv)
end

function _brep_patches_apart(Sa,fa,Sb,fb,tol,cache)
    a=get!(() -> _brep_trim_boxes(Sa,fa),cache,fa.wires)
    a===nothing && return false
    b=get!(() -> _brep_trim_boxes(Sb,fb),cache,fb.wires)
    b===nothing && return false
    pa=_brep_chart_patch(fa.sg,a,a.bounds)
    pb=_brep_chart_patch(fb.sg,b,b.bounds)
    (pa===nothing || pb===nothing) && return false
    stack=[(pa,pb)]
    for _ in 1:4096
        isempty(stack) && return true
        x,y=pop!(stack)
        _b3dist(x[2],y[2])>x[3]+y[3]+tol && continue
        split_a=x[3]>=y[3]
        p=split_a ? x : y
        p[3]<=tol && return false
        k=p[4] ? 1 : 2
        mid=p[1][k]/2+p[1][k+2]/2
        p[1][k]<mid<p[1][k+2] || return false
        for i in (k,k+2)
            box=Base.setindex(p[1],mid,i)
            r=split_a ? _brep_chart_patch(fa.sg,a,box) :
                        _brep_chart_patch(fb.sg,b,box)
            r===nothing || push!(stack,split_a ? (r,y) : (x,r))
        end
    end
    return false
end

function _brep_faces_apart(Sa,fa,Sb,fb,cache=IdDict())
    if fa.sg.occ in (:sphere,:cylinder) && fb.sg.occ in (:sphere,:cylinder) &&
            (fa.sg.occ===:cylinder || fb.sg.occ===:cylinder)
        a=fa.sg;b=fb.sg
        tol=8*_BREP_TOL+64*_brep_position_eps(max(maximum(abs,a.center),maximum(abs,b.center),
                                   a.radius,b.radius))
        # Equal-radius crossed cylinders and coaxial cylinders already
        # have analytic sections.
        if a.occ!==b.occ || (abs(a.radius-b.radius)>tol &&
                !iszero(_b3norm(_b3cross(a.axis,b.axis))))
            _brep_patches_apart(Sa,fa,Sb,fb,tol,cache) && return true
        end
    end
    fa.sg.occ===:plane && fb.sg.occ===:sphere &&
        return _brep_plane_face_in_ball(Sa,fa,fb.sg)
    fa.sg.occ===:sphere && fb.sg.occ===:plane &&
        return _brep_plane_face_in_ball(Sb,fb,fa.sg)
    return false
end

# ── tensor-patch × analytic-surface sections ────────────────────────────────
#
# A tensor B-spline/Bezier face meets an analytic face (plane, sphere,
# cylinder, cone, torus) in the zero contour of the partner's signed-
# distance field over the patch's (u,v) domain. The contour is traced by
# marching squares on a knot-aware grid (each crossing Newton-refined onto
# the level set), chained into components and fit by a cubic `spl2d`
# interpolant whose domain doubles as the section curve's parameter. The
# 3-D section curve evaluates S∘pc — it rides the patch exactly, which is
# what welds its endpoints onto the faces' wire vertices.

# Signed-distance field of an analytic face record: returns
# (fld(P)→distance, grd(P)→unit ∇fld). ∇ of a signed distance is the
# partner's geometric normal at the closest point — the direction the
# projected-gradient Newton correction needs. The zero set is the
# (extended) analytic surface; the fields stay continuous wherever a
# traced contour can reach, with an arbitrary unit fallback at the
# measure-zero gradient singularities (axis/centre/apex) where |fld|
# is bounded away from zero for non-degenerate records.
function _brep_partner_field(sg::NamedTuple)
    if sg.occ===:plane
        c=sg.center;n=sg.axis
        return (P->_b3dot(_b3(P,c),n), P->n)
    elseif sg.occ===:sphere
        c=sg.center;r=sg.radius
        return (P->(w=_b3(P,c);_b3norm(w)-r),
                P->(w=_b3(P,c);l=_b3norm(w);
                    l>eps() ? (w[1]/l,w[2]/l,w[3]/l) : sg.X))
    elseif sg.occ===:cylinder
        c=sg.center;a=sg.axis;r=sg.radius
        rad=P->(w=_b3(P,c);_b3(w,_b3mul(a,_b3dot(w,a))))
        return (P->(ρ=rad(P);_b3norm(ρ)-r),
                P->(ρ=rad(P);l=_b3norm(ρ);
                    l>eps() ? (ρ[1]/l,ρ[2]/l,ρ[3]/l) : sg.X))
    elseif sg.occ===:cone
        # In the (axial z, radial ρ) half-plane the cone's lateral
        # surface is the line through (0,r1)–(h,r2); the signed
        # distance to that line lifts to the signed distance to the
        # single nappe (ρ≥0 keeps the second nappe off the zero set).
        c=sg.center;a=sg.axis
        h=sg.height;dr=sg.r2-sg.r1
        L=sqrt(h*h+dr*dr)
        cz=h/L;cr=dr/L
        return (P->(w=_b3(P,c);z=_b3dot(w,a);
                    ρ=_b3norm(_b3(w,_b3mul(a,z)));
                    (ρ-sg.r1)*cz-z*cr),
                P->(w=_b3(P,c);z=_b3dot(w,a);
                    ρv=_b3(w,_b3mul(a,z));l=_b3norm(ρv);
                    ρ̂=l>eps() ? (ρv[1]/l,ρv[2]/l,ρv[3]/l) : sg.X;
                    (fma(cz,ρ̂[1],-cr*a[1]),
                     fma(cz,ρ̂[2],-cr*a[2]),
                     fma(cz,ρ̂[3],-cr*a[3]))))
    elseif sg.occ===:torus
        # distance to the spine circle minus the tube radius — a true
        # signed distance to the torus
        c=sg.center;a=sg.axis;r1=sg.r1;r2=sg.r2
        return (P->(w=_b3(P,c);z=_b3dot(w,a);
                    ρ=_b3norm(_b3(w,_b3mul(a,z)));
                    sqrt(fma(ρ-r1,ρ-r1,z*z))-r2),
                P->(w=_b3(P,c);z=_b3dot(w,a);
                    ρv=_b3(w,_b3mul(a,z));l=_b3norm(ρv);
                    if l<=eps()
                        return a
                    end;
                    s=(l-r1)/l;
                    _b3unit((fma(s,ρv[1],z*a[1]),
                             fma(s,ρv[2],z*a[2]),
                             fma(s,ρv[3],z*a[3])))))
    elseif _model_nurbs_surface(sg)
        # generic surface partner: project P onto the patch and take the
        # signed distance along the foot normal. The zero set is exactly
        # the patch (P on S ⇒ foot≈P ⇒ f≈0); off-surface the field is a
        # faithful signed distance, which is all the level-set tracer
        # needs.
        fld=P->begin
            u,v,_=_model_nurbs_surface_project(sg,P)
            F=_brep_surface_eval(sg,u,v)
            _b3dot(_b3(P,F),_brep_surface_normal(sg,u,v))
        end
        grd=P->begin
            u,v,_=_model_nurbs_surface_project(sg,P)
            _brep_surface_normal(sg,u,v)
        end
        return (fld,grd)
    end
    throw(ArgumentError(
        "_brep_partner_field: unsupported surface $(sg.occ)"))
end

# Move (u,v) onto the partner level set by projected-gradient Newton —
# the contour's correction direction is ∇f with ∇f=⟨(S_u,S_v),∇dist⟩.
# Returns (u,v,on_level).
function _brep_level_refine(sg,fld,grd,u,v,ftol,ulo,uhi,vlo,vhi)
    ok=false
    for _ in 1:50
        p,du,dv=_occ_surface_d1(sg,u,v)
        f=fld(p)
        if abs(f)<=ftol
            ok=true;break
        end
        n=grd(p)
        gu=_b3dot(du,n);gv=_b3dot(dv,n)
        g2=gu*gu+gv*gv
        g2<=0.0 && break
        λ=f/g2
        du_step=λ*gu;dv_step=λ*gv
        u=clamp(u-du_step,ulo,uhi);v=clamp(v-dv_step,vlo,vhi)
        hypot(du_step,dv_step)<=1e-14*max(1.0,hypot(u,v)) && break
    end
    p=_brep_surface_eval(sg,u,v)
    return (u,v,abs(fld(p))<=ftol)
end

# Marching-squares trace of f=0 on a surface domain. `us`/`vs` are the
# grid node coordinates (knot-densified); F[i,j]=f(us[i],vs[j]). `fld2`
# is the partner level field on the domain and `refine(u,v)` the Newton
# corrector. Nodes within `ztol` of zero snap to node-keyed crossings so
# adjacent cells weld through the shared vertex. `uper`/`vper` mark a
# periodic domain direction: the last grid line then coincides with the
# first and the chainer welds the seam instead of ending the contour
# there. Returns a list of components (verts, closed).
function _brep_msq_trace(sg,fld2,refine,us,vs,F,ztol,ftol,caller;
                       uper=0.0,vper=0.0)
    nu,nv=length(us),length(vs)
    ci(i)=uper>0.0 && i==nu ? 1 : i      # canonical node column
    cj(j)=vper>0.0 && j==nv ? 1 : j      # canonical node row
    # canonicalize a refined point sitting on a periodic seam line so
    # both adjacent cells record bitwise-identical crossing vertices
    function seam_uv(u,v)
        uper>0.0 && abs(u-us[nu])<=ztol && (u=us[1])
        vper>0.0 && abs(v-vs[nv])<=ztol && (v=vs[1])
        return (u,v)
    end
    # crossing record per grid edge: h-edges (i,j)–(i+1,j), v-edges (i,j)–(i,j+1)
    hcross=Matrix{Any}(nothing,nu-1,nv)
    vcross=Matrix{Any}(nothing,nu,nv-1)
    function edge_refine(ua,va,fa,ub,vb,fb)
        # bisect on the edge param, then Newton onto the level
        a=0.0;b=1.0;flo=fa
        for _ in 1:60
            m=(a+b)/2
            fm=fld2(fma(ua,1-m,ub*m),fma(va,1-m,vb*m))
            fm==0.0 && (a=b=m;break)
            signbit(fm)==signbit(flo) ? (a=m;flo=fm) : (b=m)
        end
        m=(a+b)/2
        u2,v2,_=refine(fma(ua,1-m,ub*m),fma(va,1-m,vb*m))
        return seam_uv(u2,v2)
    end
    for j in 1:(vper>0.0 ? nv-1 : nv), i in 1:nu-1
        fa=F[i,j];fb=F[i+1,j]
        if abs(fa)<=ztol
            hcross[i,j]=((:n,ci(i),cj(j)),(us[ci(i)],vs[cj(j)]))
        elseif abs(fb)<=ztol
            hcross[i,j]=((:n,ci(i+1),cj(j)),(us[ci(i+1)],vs[cj(j)]))
        elseif signbit(fa)!=signbit(fb)
            hcross[i,j]=((:h,i,cj(j)),
                edge_refine(us[i],vs[j],fa,us[i+1],vs[j],fb))
        end
    end
    for i in 1:(uper>0.0 ? nu-1 : nu), j in 1:nv-1
        fa=F[i,j];fb=F[i,j+1]
        if abs(fa)<=ztol
            vcross[i,j]=((:n,ci(i),cj(j)),(us[ci(i)],vs[cj(j)]))
        elseif abs(fb)<=ztol
            vcross[i,j]=((:n,ci(i),cj(j+1)),(us[ci(i)],vs[cj(j+1)]))
        elseif signbit(fa)!=signbit(fb)
            vcross[i,j]=((:v,ci(i),j),
                edge_refine(us[i],vs[j],fa,us[i],vs[j+1],fb))
        end
    end
    # per-cell boundary crossings, cyclic order B,R,T,L; pair into segments
    segs=Tuple{Any,NTuple{2,Float64},Any,NTuple{2,Float64}}[]
    for j in 1:nv-1, i in 1:nu-1
        cr=NTuple{3,Any}[]
        for e in (hcross[i,j],vcross[ci(i+1),j],hcross[i,cj(j+1)],vcross[i,j])
            e===nothing || push!(cr,(e[1],e[2],length(cr)))
        end
        length(cr)==0 && continue
        if length(cr)==3
            # a zero-node contact contributes two incidences — merge the
            # duplicate node entry so the count is even again
            di=findfirst(x->cr[x][1] isa Tuple && cr[x][1][1]===:n &&
                           any(y->y!=x && cr[y][1]==cr[x][1],
                               eachindex(cr)),eachindex(cr))
            di===nothing && throw(ErrorException(
                "$caller: tensor×analytic trace hit an odd crossing count"))
            cr=NTuple{3,Any}[cr[k] for k in eachindex(cr) if k!=di]
        end
        if length(cr)==2
            push!(segs,(cr[1][1],cr[1][2],cr[2][1],cr[2][2]))
        elseif length(cr)==4
            uc=(us[i]+us[i+1])/2;vc=(vs[j]+vs[j+1])/2
            fc=fld2(uc,vc)
            # cyclic entries (B,R,T,L): same sign as the BL corner pairs
            # (B,R)+(T,L), opposite pairs (B,L)+(R,T)
            same=signbit(fc)==signbit(F[i,j])
            if same
                push!(segs,(cr[1][1],cr[1][2],cr[2][1],cr[2][2]),
                           (cr[3][1],cr[3][2],cr[4][1],cr[4][2]))
            else
                push!(segs,(cr[1][1],cr[1][2],cr[4][1],cr[4][2]),
                           (cr[2][1],cr[2][2],cr[3][1],cr[3][2]))
            end
        else
            throw(ErrorException(
                "$caller: tensor×analytic trace hit an odd crossing count"))
        end
    end
    # A level set running exactly along a shared grid edge emits the same
    # segment (same node/edge key pair, same endpoints) from both adjacent
    # cells — dedup, else the chainer welds the coincident pair into an
    # out-and-back hairpin that later trips the zero-area wire guard.
    if !isempty(segs)
        seen=Dict{Tuple{Any,Any},Int}()
        keep=trues(length(segs))
        for (i,s) in enumerate(segs)
            kk=isless(s[1],s[3]) ? (s[1],s[3]) : (s[3],s[1])
            j=get(seen,kk,0)
            if j!=0
                o=segs[j]
                same_uv=(hypot(s[2][1]-o[2][1],s[2][2]-o[2][2])<=ztol &&
                         hypot(s[4][1]-o[4][1],s[4][2]-o[4][2])<=ztol) ||
                        (hypot(s[2][1]-o[4][1],s[2][2]-o[4][2])<=ztol &&
                         hypot(s[4][1]-o[2][1],s[4][2]-o[2][2])<=ztol)
                same_uv && (keep[i]=false;continue)
            end
            seen[kk]=i
        end
        segs=segs[keep]
    end
    return _brep_msq_chains(segs,caller)
end

# Chain cell segments through shared end keys (edge or node) into ordered
# components. Edge keys have degree ≤2; a node key can reach degree 4 when
# the level set runs through a shared grid vertex (saddle contact) — the
# four incidences then pair by opposite departure direction so both smooth
# branches continue through the vertex rather than turning.
function _brep_msq_chains(segs,caller)
    ends=Dict{Any,Vector{Tuple{Int,Int}}}()
    for (i,s) in enumerate(segs)
        push!(get!(Vector{Tuple{Int,Int}},ends,s[1]),(i,1))
        push!(get!(Vector{Tuple{Int,Int}},ends,s[3]),(i,2))
    end
    partner=Dict{Tuple{Int,Int},Tuple{Int,Int}}()
    for v in values(ends)
        n=length(v)
        n<=2 && continue
        n>4 && throw(ErrorException(
            "$caller: tensor×analytic section self-intersects at a grid vertex"))
        vuv=nothing;angs=Float64[]
        for (si,sd) in v
            s=segs[si]
            if sd==1
                vuv===nothing && (vuv=s[2])
                push!(angs,atan(s[4][2]-vuv[2],s[4][1]-vuv[1]))
            else
                vuv===nothing && (vuv=s[4])
                push!(angs,atan(s[2][2]-vuv[2],s[2][1]-vuv[1]))
            end
        end
        ord=sortperm(angs)
        if n==4
            for k in 1:2
                a=v[ord[k]];b=v[ord[k+2]]
                partner[a]=b;partner[b]=a
            end
        else
            # degree 3: a through-branch plus a tangent contact — pair the
            # most-opposite incidences; the odd one stays an open endpoint
            bi,bj,bd=1,2,0.0
            for a in 1:n, b in a+1:n
                d=abs(angs[a]-angs[b]);d=min(d,2π-d)
                d>bd && (bd=d;bi=a;bj=b)
            end
            partner[v[bi]]=v[bj];partner[v[bj]]=v[bi]
        end
    end
    used=falses(length(segs))
    comps=Tuple{Vector{NTuple{2,Float64}},Bool}[]
    for s0 in eachindex(segs)
        used[s0] && continue
        s=segs[s0]
        used[s0]=true
        verts=NTuple{2,Float64}[s[2],s[4]]
        closed=false
        # forward: exit through end-2's key; the last vertex equals the first
        # on a closed loop since shared keys carry identical uv
        key=s[3];cur=s0;curside=2
        while true
            nxt=get(partner,(cur,curside),nothing)
            if nxt===nothing
                for (si,sd) in get(ends,key,Tuple{Int,Int}[])
                    # a used segment belongs to an already-chained arc
                    # (except s0 — returning to the start seg IS the wrap
                    # that closes a ring); an incidence holding a planned
                    # pairing belongs to this node's through-branch — only
                    # an unpaired incidence (degree-2 node, or a degree-3
                    # spur) is a free continuation, and the spur correctly
                    # ends the arc
                    (si==cur || (used[si] && si!=s0) ||
                     haskey(partner,(si,sd))) && continue
                    nxt=(si,sd);break
                end
            end
            nxt===nothing && break
            nn,nd=nxt
            if nn==s0
                closed=true;break
            end
            used[nn] && throw(ErrorException(
                "$caller: tensor×analytic section chaining is inconsistent"))
            used[nn]=true
            ns=segs[nn]
            okey,ouv=nd==1 ? (ns[3],ns[4]) : (ns[1],ns[2])
            push!(verts,ouv);key=okey;cur=nn;curside=nd==1 ? 2 : 1
        end
        if !closed
            key=s[1];cur=s0;curside=1
            while true
                nxt=get(partner,(cur,curside),nothing)
                if nxt===nothing
                    for (si,sd) in get(ends,key,Tuple{Int,Int}[])
                        (si==cur || (used[si] && si!=s0) ||
                         haskey(partner,(si,sd))) && continue
                        nxt=(si,sd);break
                    end
                end
                nxt===nothing && break
                nn,nd=nxt
                if nn==s0
                    closed=true;break
                end
                used[nn] && throw(ErrorException(
                    "$caller: tensor×analytic section chaining is inconsistent"))
                used[nn]=true
                ns=segs[nn]
                okey,ouv=nd==1 ? (ns[3],ns[4]) : (ns[1],ns[2])
                pushfirst!(verts,ouv);key=okey;cur=nn;curside=nd==1 ? 2 : 1
            end
        end
        push!(comps,(verts,closed))
    end
    return comps
end

# Gauss–Newton projection of a 3-D point onto a tensor patch, seeded by the
# nearest traced sample — used only while the section is built (the stored
# lvl2d closure for the plane-side pcurve consults it per evaluation).
function _brep_nurbs_project_seed(sg,P,seeds_uv,seeds_pt,ulo,uhi,vlo,vhi)
    bi=1;bd=Inf
    for i in eachindex(seeds_pt)
        d=_b3dist(seeds_pt[i],P)
        d<bd && (bd=d;bi=i)
    end
    u,v=seeds_uv[bi]
    for _ in 1:60
        p,du,dv=_occ_surface_d1(sg,u,v)
        r=_b3(p,P)
        g1=_b3dot(r,du);g2=_b3dot(r,dv)
        a=_b3dot(du,du);b=_b3dot(du,dv);c=_b3dot(dv,dv)
        det=a*c-b*b
        det<=0.0 && break
        Δu=(g1*c-g2*b)/det;Δv=(g2*a-g1*b)/det
        u=clamp(u-Δu,ulo,uhi);v=clamp(v-Δv,vlo,vhi)
        hypot(Δu,Δv)<=1e-13*max(1.0,hypot(u,v)) && break
    end
    return u,v
end

# implicit level on the PARTNER's uv domain for a tensor×analytic section:
# signed distance from the lifted partner-surface point to the tensor
# surface. Returns (value, partner-uv gradient) — the gradient of a
# signed distance is the tensor normal at the foot, contracted with the
# partner's parametric partials.
function _brep_partner_lvl(sg,sgB,seeds_uv,seeds_pt,ulo,uhi,vlo,vhi,x,y)
    P,bu,bv=_occ_surface_d1(sgB,x,y)
    u,v=_brep_nurbs_project_seed(sg,P,seeds_uv,seeds_pt,ulo,uhi,vlo,vhi)
    p,du,dv=_occ_surface_d1(sg,u,v)
    n=_b3cross(du,dv)
    nn=_b3norm(n)
    nn==0.0 && return (Inf,(1.0,0.0))
    n=_b3mul(n,1/nn)
    r=_b3(P,p)
    g=_b3dot(r,n)
    return g,(_b3dot(bu,n),_b3dot(bv,n))
end

# Newton-refine a partner-uv point onto the zero level of
# `_brep_partner_lvl` — the partner-domain analog of `_brep_level_refine`.
function _brep_partner_lvl_refine(sg,sgB,seeds_uv,seeds_pt,ulo,uhi,vlo,vhi,
                                  x,y,ftol)
    for _ in 1:50
        g,(gx,gy)=_brep_partner_lvl(sg,sgB,seeds_uv,seeds_pt,
                                    ulo,uhi,vlo,vhi,x,y)
        abs(g)<=ftol && return (x,y,true)
        g2=gx*gx+gy*gy
        g2<=0.0 && break
        λ=g/g2
        x-=λ*gx;y-=λ*gy
        abs(λ)*hypot(gx,gy)<=1e-14*max(1.0,hypot(x,y)) && break
    end
    g,_=_brep_partner_lvl(sg,sgB,seeds_uv,seeds_pt,ulo,uhi,vlo,vhi,x,y)
    return (x,y,abs(g)<=ftol)
end

# Shift each uv's first coordinate by whole `uper` periods so consecutive
# samples stay within half a period — the partner-side pcurve of a
# contour crossing the u-seam is then a continuous spline in the
# unwrapped chart (periodic evaluators identify u mod `uper`, and the
# seam-aware machinery already unwraps projection pcurves the same way).
function _brep_unwrap_axis!(pts,per,ax)
    per<=0.0 && return pts
    for i in 2:length(pts)
        k=round((pts[i][ax]-pts[i-1][ax])/per)
        k!=0 && (pts[i]=ax==1 ?
            (pts[i][1]-k*per,pts[i][2]) :
            (pts[i][1],pts[i][2]-k*per))
    end
    return pts
end
_brep_unwrap_u!(pts,uper)=_brep_unwrap_axis!(pts,uper,1)
_brep_unwrap_v!(pts,vper)=_brep_unwrap_axis!(pts,vper,2)

# Contour tangent direction on the tensor domain at (u,v): the level
# field's parameter-space gradient is ⟨S_u,n⟩·∂u + ⟨S_v,n⟩·∂v with n the
# partner field gradient at S(u,v) — the contour runs perpendicular.
# Returns a NaN pair where the gradient vanishes (tangent intersection)
# so the caller's Hermite fit falls back to a secant slope there.
function _brep_contour_tangent(sg,grd,u,v)
    p,du,dv=_occ_surface_d1(sg,u,v)
    n=grd(p)
    fu=_b3dot(du,n);fv=_b3dot(dv,n)
    l=hypot(fu,fv)
    l<=eps() && return (NaN,NaN)
    return (-fv/l,fu/l)
end

# Joint cubic `spl2d` fit of one traced component in BOTH operand domains.
# The tensor-side trace is chord-timed in (u,v); each refined tensor-side
# sample lifts to the partner-domain uv exactly — the two interpolants
# share the section parameter, so pcA(t) and pcB(t) always name the same
# contour point (required for the engine's shared-parameter section
# convention). Both sides fit Hermite cubics on EXACT contour tangents —
# the estimated pchip slopes only converge ~O(h²) and cannot reach
# `tolfit` inside the point cap on a strongly curved trace. The tensor
# side's tangent comes from `_brep_contour_tangent`; the partner side's
# is the same 3-D contour velocity pushed through the partner
# parametrization (J_B⁺·J_A·dA), which keeps the shared-parameter
# contract exact at every knot. Intervals are split where the
# interpolants' midpoints fail to refine back onto the level set within
# `tolfit`. On u-periodic partners the pcB samples are unwrapped by
# `_brep_unwrap_u!` so the fit never interpolates across the seam.
# Returns (ts, pta, ptb, fitA, fitB) with fitA/fitB the (knots,deg,cps)
# triples. `tuper`/`tvper` are the TRACE domain's chart periods — the
# pca samples are unwrapped by them so a contour crossing the trace
# domain's own seam interpolates in the unwrapped chart.
function _brep_fit_section_pcs(sg,sgB,fld2,refine,grd,verts,closed,
                              ftol,tolfit,ulo,uhi,vlo,vhi,caller;
                              tuper=0.0,tvper=0.0)
    # drop consecutive near-duplicate vertices (below parameter resolution)
    pta=NTuple{2,Float64}[verts[1]]
    for q in verts
        hypot(q[1]-pta[end][1],q[2]-pta[end][2])>1e-14 &&
            push!(pta,q)
    end
    closed || length(pta)>=2 || return nothing
    closed && length(pta)<4 && return nothing
    _brep_unwrap_u!(pta,tuper)
    _brep_unwrap_v!(pta,tvper)
    function chords(ws)
        out=Float64[0.0]
        for i in 2:length(ws)
            push!(out,out[end]+hypot(ws[i][1]-ws[i-1][1],
                                     ws[i][2]-ws[i-1][2]))
        end
        return out
    end
    ts=chords(pta)
    ts[end]<=0.0 && return nothing
    uper=_brep_uperiod(sgB)
    vper=_brep_vperiod(sgB)
    ptb=_brep_unwrap_v!(_brep_unwrap_u!(NTuple{2,Float64}[
        _brep_surface_uv(sgB,_brep_surface_eval(sg,q...)) for q in pta],
        uper),vper)
    _brep_pole_longitude!(ptb,sgB)
    # The point budget below bounds the refinement, not a pass count.
    # Near a point where the contour turns sharply each pass halves only
    # the worst interval: the mm-scale torus x fill-cylinder section of a
    # coax bend needed more than 30 passes to reach 1e-7 of its extent.
    for it in 1:256
        n=length(pta)
        n>=2 || return nothing
        # exact contour tangents on the tensor side, oriented along the
        # chain and scaled by the local chord speed so they read as
        # d(uv)/dt under the chord parameter
        # Consecutive tangents are compared as 3-D velocities: a chart's
        # metric can be far from isometric (a cylinder's u is an angle, its
        # v a length), and a contour turning tightly in (u,v) — the end of
        # a narrow oval where a torus tube pierces a cylinder wall — turns
        # its uv tangent by more than a right angle between samples while
        # the 3-D velocity turns smoothly. A uv comparison then reversed
        # every later tangent and the Hermite fit never converged.
        duv=Vector{NTuple{2,Float64}}(undef,n)
        prev=(NaN,NaN,NaN)
        for i in 1:n
            dir=_brep_contour_tangent(sg,grd,pta[i][1],pta[i][2])
            if isnan(dir[1])
                duv[i]=dir;continue
            end
            _,su,sv=_occ_surface_d1(sg,pta[i][1],pta[i][2])
            V=(fma(dir[1],su[1],dir[2]*sv[1]),fma(dir[1],su[2],dir[2]*sv[2]),
               fma(dir[1],su[3],dir[2]*sv[3]))
            if i>1 && !isnan(prev[1]) && _b3dot(V,prev)<0.0
                dir=(-dir[1],-dir[2]);V=_b3mul(V,-1.0)
            elseif i==1 && n>1
                sx,sy=pta[2][1]-pta[1][1],pta[2][2]-pta[1][2]
                if dir[1]*sx+dir[2]*sy<0.0
                    dir=(-dir[1],-dir[2]);V=_b3mul(V,-1.0)
                end
            end
            prev=V
            lo=i==1 ? 1 : i-1; hi=i==n ? n : i+1
            h=ts[hi]-ts[lo]
            mag=h>0.0 ?
                hypot(pta[hi][1]-pta[lo][1],pta[hi][2]-pta[lo][2])/h : 1.0
            duv[i]=(dir[1]*mag,dir[2]*mag)
        end
        if closed && n>=2
            # the ring's two ends are the same contour point — force the
            # shared tangent so the clamped spline closes C1 instead of
            # bulging off the level set at the last interval
            duv[n]=duv[1]
        end
        # partner-side tangents: push each tensor-side velocity through
        # the partner parametrization — duvB solves J_B·duvB = J_A·duvA
        # (the same 3-D contour velocity), so pcB'(t) is exact wherever
        # the partner chart is regular
        duvB=Vector{NTuple{2,Float64}}(undef,n)
        for i in 1:n
            dA=duv[i]
            if isnan(dA[1])
                duvB[i]=dA;continue
            end
            _,au,av=_occ_surface_d1(sg,pta[i][1],pta[i][2])
            V=(fma(dA[1],au[1],dA[2]*av[1]),
               fma(dA[1],au[2],dA[2]*av[2]),
               fma(dA[1],au[3],dA[2]*av[3]))
            _,bu,bv=_occ_surface_d1(sgB,ptb[i][1],ptb[i][2])
            a=_b3dot(bu,bu);b=_b3dot(bu,bv);c=_b3dot(bv,bv)
            det=a*c-b*b
            # singular partner chart (pole/apex): at a sphere pole the
            # Gram determinant is a rounding residue, and its 1e15 slope
            # held a section through the poles off its fit
            if !(det>eps()*a*c) ||
                    (sgB.occ===:sphere && abs(abs(ptb[i][2])-π/2)<=1e-7)
                duvB[i]=(NaN,NaN);continue
            end
            r1=_b3dot(V,bu);r2=_b3dot(V,bv)
            duvB[i]=((c*r1-b*r2)/det,(a*r2-b*r1)/det)
        end
        closed && n>=2 && (duvB[n]=duvB[1])
        pca=_hermite_bspline_2d(ts,pta,duv)
        pcb=_hermite_bspline_2d(ts,ptb,duvB)
        bad=Int[]
        badt=Float64[]
        wf=wg=0.0;wfi=wgi=0
        for i in 1:n-1
            for frac in (0.3,0.5,0.7)
                tm=fma(ts[i+1]-ts[i],frac,ts[i])
                # tensor side: the interpolant's midpoint must land on the
                # partner within `tolfit` — |f| IS the 3-D distance to it
                uvm=_occ_spl2d_eval(pca[1],pca[2],pca[3],tm)
                rA=abs(fld2(uvm[1],uvm[2]))
                rA>wf && (wf=rA;wfi=i)
                rA>tolfit && (push!(bad,i);push!(badt,tm);break)
                # partner side: pcB(t) must name the SAME contour point as
                # pcA(t) (the shared-parameter contract) — compare the
                # lifted partner point to the tensor-side eval directly
                bvm=_occ_spl2d_eval(pcb[1],pcb[2],pcb[3],tm)
                Q=_brep_surface_eval(sgB,bvm[1],bvm[2])
                rB=_b3dist(Q,_brep_surface_eval(sg,uvm[1],uvm[2]))
                rB>wg && (wg=rB;wgi=i)
                rB>tolfit && (push!(bad,i);push!(badt,tm);break)
            end
        end
        isempty(bad) && return ts,pta,ptb,pca,pcb
        length(pta)+length(bad)>6000 && throw(ArgumentError(
            "$caller: tensor×analytic section trace did not converge to " *
            "the pcurve fit tolerance"))
        for k in length(bad):-1:1
            i=bad[k];tm=badt[k]
            uvm=_occ_spl2d_eval(pca[1],pca[2],pca[3],tm)
            u2,v2,ok=refine(uvm[1],uvm[2])
            ok || throw(ArgumentError(
                "$caller: tensor×analytic section trace is singular " *
                "(no local level-set point)"))
            splice!(pta,i+1:i,[(u2,v2)])
            splice!(ptb,i+1:i,
                [_brep_surface_uv(sgB,_brep_surface_eval(sg,u2,v2))])
            splice!(ts,i+1:i,[tm])
        end
        _brep_unwrap_v!(_brep_unwrap_u!(ptb,uper),vper)
        _brep_pole_longitude!(ptb,sgB)
        _brep_unwrap_v!(_brep_unwrap_u!(pta,tuper),tvper)
        ts=chords(pta)
    end
    throw(ArgumentError(
        "$caller: tensor×analytic section trace did not converge to " *
        "the pcurve fit tolerance"))
end

# Generic section-builder for a level-set trace: the zero contour of the
# partner's signed-distance field is marched over the trace face's uv
# domain, Newton-refined, and fitted into shared-parameter spl2d pcurves
# on both domains. `ts` is the trace-domain face record — a tensor
# patch or an analytic surface; `sgB` is the partner face record
# (plane/sphere/cylinder/cone/torus or another tensor patch). Emits
# (curve,closed,pcA,pcB) records like the analytic solvers;
# `sgB_is_b` selects which operand side the partner belongs to.
function _brep_sec_msq(ts,sgB,sgB_is_b,caller)
    isT=_model_nurbs_surface(ts)
    isT && hasproperty(ts,:reparam) && ts.reparam!==nothing &&
        throw(ArgumentError(
            "$caller: level-set section on a reparametrized patch is " *
            "unsupported"))
    fld,grd=_brep_partner_field(sgB)
    # trace-domain window + node grid: knot-densified for tensor patches,
    # a uniform subdivision for analytic charts
    if isT
        lo,hi=_model_nurbs_surface_bounds(ts)
        ulo,uhi,vlo,vhi=lo[1],hi[1],lo[2],hi[2]
        s=ts.patch.surface
        ku=unique(s.knots_u[s.degree_u+1:end-s.degree_u])
        kv=unique(s.knots_v[s.degree_v+1:end-s.degree_v])
        subu=clamp(div(160,length(ku)-1),6,24)
        subv=clamp(div(160,length(kv)-1),6,24)
        us=Float64[]
        for i in 1:length(ku)-1, j in 0:subu-1
            push!(us,fma(ku[i+1]-ku[i],j/subu,ku[i]))
        end
        push!(us,ku[end])
        vs=Float64[]
        for i in 1:length(kv)-1, j in 0:subv-1
            push!(vs,fma(kv[i+1]-kv[i],j/subv,kv[i]))
        end
        push!(vs,kv[end])
    else
        lo,hi=_occ_surface_bounds(ts)
        ulo,uhi,vlo,vhi=lo[1],hi[1],lo[2],hi[2]
        us=collect(range(ulo,uhi,97))
        vs=collect(range(vlo,vhi,97))
    end
    # domain wrap: a parametrization period only welds the domain's grid
    # lines when the face window actually spans the whole period — a
    # partial-revolution face's chart seam is a real boundary
    uper=_brep_uperiod(ts)
    uper = uper>0.0 && uhi-ulo>=uper-1e-9*max(1.0,uper) ? uper : 0.0
    vper=_brep_vperiod(ts)
    vper = vper>0.0 && vhi-vlo>=vper-1e-9*max(1.0,vper) ? vper : 0.0
    fld2=(u,v)->fld(_brep_surface_eval(ts,u,v))
    F=[fld2(u,v) for u in us, v in vs]
    # model scale for the 3-D residual (Newton target): control-pole
    # bound on tensor patches, sampled-lift bound on analytic charts. It
    # is the half extent of those points, not their distance from the
    # origin: a 0.1 ball through a cylinder wall lost 1.5e-5 of its volume
    # at an offset of 100. Rounding of the coordinates bounds it below.
    lo3=(Inf,Inf,Inf);hi3=(-Inf,-Inf,-Inf)
    if isT
        for c in ts.patch.surface.controls
            q=(c[1],c[2],c[3]);lo3=min.(lo3,q);hi3=max.(hi3,q)
        end
    else
        su=max(1,div(length(us),8));sv=max(1,div(length(vs),8))
        for i in 1:su:length(us), j in 1:sv:length(vs)
            p=_brep_surface_eval(ts,us[i],vs[j])
            lo3=min.(lo3,p);hi3=max.(hi3,p)
        end
    end
    mscale=maximum(hi3.-lo3)/2
    ftol=max(1e-9*mscale,64eps(max(maximum(abs,lo3),maximum(abs,hi3))))
    # The zero tolerance of the grid field, relative to the field itself
    # (an absolute 1e-9 was 3e-4 of two crossing 3 μm cylinders and hid
    # the gap between near-equal radii) and above the coordinate rounding.
    ztol=max(1e-9*maximum(abs,F),ftol/64)
    # a field below the zero tolerance on EVERY grid node is a coincident
    # surface pair (same-domain contact) — every cell would flood with
    # node crossings; reject like the other same-domain carriers
    maximum(abs,F)<=ztol && throw(ArgumentError(
        "$caller: coincident surfaces (same-domain) are not yet supported"))
    # canonicalize unwrapped-chart seeds into the window before Newton —
    # a seed past the seam clamps to the domain boundary and loses the
    # level entirely (the field is periodic, the box clamp is not)
    function refine(u,v)
        uper>0.0 && (u=ulo+mod(u-ulo,uper))
        vper>0.0 && (v=vlo+mod(v-vlo,vper))
        return _brep_level_refine(ts,fld,grd,u,v,ftol,
                                  ulo,uhi,vlo,vhi)
    end
    comps=_brep_msq_trace(ts,fld2,refine,us,vs,F,ztol,ftol,caller;
                          uper=uper,vper=vper)
    isT || (comps=_brep_msq_pole_split(ts,sgB,comps,ftol,uper))
    comps=_brep_msq_ring_start(ts,comps,ulo,uper,vlo,vper)
    out=NamedTuple[]
    tolfit=100ftol
    for (verts,closed) in comps
        length(verts)<2 && continue
        res=_brep_fit_section_pcs(ts,sgB,fld2,refine,grd,verts,closed,
                                  ftol,tolfit,ulo,uhi,vlo,vhi,caller;
                                  tuper=uper,tvper=vper)
        res===nothing && continue
        ts_,pta,ptb,(knotsA,pdegA,cpsA),(knotsB,pdegB,cpsB)=res
        seeds_uv=copy(pta)
        seeds_pt=NTuple{3,Float64}[_brep_surface_eval(ts,q...) for q in pta]
        lvlA=uv->fld2(uv[1],uv[2])
        lvlB=uv->_brep_partner_lvl(ts,sgB,seeds_uv,seeds_pt,
                                   ulo,uhi,vlo,vhi,uv[1],uv[2])[1]
        pca=(spl2d=(knotsA,pdegA,cpsA),lvl2d=lvlA)
        pcb=(spl2d=(knotsB,pdegB,cpsB),lvl2d=lvlB)
        # degree-1 seed polyline through the refined contour points: supplies
        # the NURBSCurve hull (knots/controls for panels, bounds, bbox) while
        # evaluation itself composes surface∘pcurve exactly
        pknots=Float64[ts_[1],ts_[1]]
        append!(pknots,ts_[2:end-1])
        push!(pknots,ts_[end],ts_[end])
        poly=NURBS.NURBSCurve(1,pknots,seeds_pt)
        # against a plane the curve is the plane's lift of its own pcurve:
        # it lies in the plane exactly (the plane face is meshed only when
        # its boundary is coplanar) and off the traced face by the fit
        # tolerance, which that face's projections absorb. slicer.geo's cut
        # faces stopped with "Point[2] is not coplanar with Surface[4]".
        ev=sgB.occ===:plane ?
            _ModelOCCSectionCurve(:bspline,sgB,
                                  (spl2d=(knotsB,pdegB,cpsB),),poly) :
            _ModelOCCSectionCurve(:bspline,ts,
                                  (spl2d=(knotsA,pdegA,cpsA),),poly)
        curve=(kind=:bspline,curve=ev,
               g=(occ=:copied_curve,curve=ev),ctype=:copied_curve)
        push!(out,(curve=curve,closed=closed,
                   pcA=sgB_is_b ? pca : pcb,
                   pcB=sgB_is_b ? pcb : pca))
    end
    return out
end
const _brep_sec_tensor_analytic=_brep_sec_msq

# A section through a pole of a partner sphere (a ball centred on a
# cylinder wall) has no pcurve on the sphere's chart across the pole:
# the longitude jumps by π there. End the traced chains at the poles, as
# OpenCASCADE does, so each piece keeps one longitude up to the pole.
function _brep_msq_pole_split(ts,sgB,comps,ftol,uper)
    sgB.occ===:sphere || return comps
    fldT,_=_brep_partner_field(ts)
    ax=_b3unit(sgB.axis)
    for sgn in (1.0,-1.0)
        P=_b3add(sgB.center,_b3mul(ax,sgn*sgB.radius))
        abs(fldT(P))<=100ftol || continue
        uvP=_brep_surface_uv(ts,P)
        # the traced vertex nearest the pole, over every chain
        best=Inf;ci=0;k=0
        for (c,(verts,_)) in enumerate(comps), (i,q) in enumerate(verts)
            d=_b3dist(_brep_surface_eval(ts,q...),P)
            d<best && (best=d;ci=c;k=i)
        end
        ci==0 && continue
        verts,closed=comps[ci]
        q=verts[k]
        uv=uper>0 ? (uvP[1]+uper*round((q[1]-uvP[1])/uper),uvP[2]) : uvP
        verts=copy(verts)
        verts[k]=uv
        pieces=Tuple{Vector{NTuple{2,Float64}},Bool}[]
        if closed
            n=length(verts)
            push!(pieces,(NTuple{2,Float64}[verts[mod1(k+j,n)] for j in 0:n],false))
            # the wrap of a periodic chart: keep the chain unwrapped
            if uper>0
                w=pieces[1][1]
                for j in 2:length(w)
                    w[j]=(w[j][1]+uper*round((w[j-1][1]-w[j][1])/uper),w[j][2])
                end
            end
        else
            if k==1 || k==length(verts)
                # the chain already ends at the pole
                comps=[c==ci ? (verts,false) : comps[c] for c in eachindex(comps)]
                continue
            end
            push!(pieces,(verts[1:k],false),(verts[k:end],false))
        end
        comps=vcat(comps[1:ci-1],pieces,comps[ci+1:end])
    end
    return comps
end

# A ring's first vertex is where its fitted trace starts and ends, a vertex
# of the result like OpenCASCADE's own start of a closed intersection line.
# On a periodic chart the section is also cut where it crosses the seam
# (`_brep_pc_seam_cuts`), and the marching squares put a vertex on every
# grid line it crosses, the seam line included. Near a pole the ring
# starts beside such a crossing, because the lowest cell row runs along
# the pole: 6.5e-6 from it for a ball centred 1e-4 inside a box face. That
# is within the snap of the fitted-end anchoring (`_brep_sec_vertex`), so
# the start welds onto the crossing and the piece between them closes on
# itself, a loop the face split cannot sample. A ring starting that close
# to one of its seam crossings, but not on it, starts instead at the vertex
# farthest from them all. A ring that starts on a crossing is left alone:
# the crossing's cut is its own end (a tee of near-equal cylinders, Gmsh's
# 6 points). Starting every ring on a crossing instead dropped the start
# vertex OpenCASCADE keeps on a ball fused through a cylinder wall (Gmsh's
# 5 points there became 4), and at a millimetre scale broke that shell.
function _brep_msq_ring_start(ts,comps,ulo,uper,vlo,vper)
    (uper>0 || vper>0) || return comps
    onseam(q)=(uper>0 && abs(rem(q[1]-ulo,uper,RoundNearest))<=1e-9*uper) ||
              (vper>0 && abs(rem(q[2]-vlo,vper,RoundNearest))<=1e-9*vper)
    out=copy(comps)
    for (c,(verts,closed)) in enumerate(comps)
        (closed && length(verts)>=4 && verts[end]==verts[1]) || continue
        n=length(verts)-1
        any(i->onseam(verts[i]),1:n) || continue
        pts=NTuple{3,Float64}[_brep_surface_eval(ts,verts[i]...) for i in 1:n]
        seams=[pts[i] for i in 1:n if onseam(verts[i])]
        lo=reduce((a,b)->min.(a,b),pts);hi=reduce((a,b)->max.(a,b),pts)
        extent=maximum(hi.-lo)/2
        gap=minimum(s->_b3dist(pts[1],s),seams)
        1e-9*extent<gap<=1e-2*extent || continue
        best=-1.0;k=1
        for i in 1:n
            d=minimum(s->_b3dist(pts[i],s),seams)
            d>best && (best=d;k=i)
        end
        k==1 && continue
        out[c]=(NTuple{2,Float64}[verts[mod1(k+j,n)] for j in 0:n],true)
    end
    return out
end

# A fitted chain that ends on a pole of a partner sphere takes the
# longitude of its approach there (the chart is singular at the pole).
function _brep_pole_longitude!(ptb,sgB)
    sgB.occ===:sphere && length(ptb)>=2 || return ptb
    for (i,j) in ((1,2),(length(ptb),length(ptb)-1))
        abs(abs(ptb[i][2])-π/2)<=1e-7 || continue
        ptb[i]=(ptb[j][1],ptb[i][2])
    end
    return ptb
end

# Vertex anchoring for numerically-fitted section endpoints. A traced
# contour's fitted pcurve terminates a fit-residual off the wire edge it
# meets; projected per face that endpoint disagrees with the true pierce
# vertex by more than the uv node tolerance, so section arcs dangle and
# faces never split. Resolve each span end once in 3-D and consistently:
# prefer the already-computed edge pierce params (one authoritative vertex
# per edge crossing — every section landing there then shares bit-identical
# uv on the partner face), falling back to a projected wire point when the
# endpoint sits where no pierce was registered.
function _brep_sec_vertex(solids,oi,oj,esA,esB,sec,s,tol,mscale;
                           seams=nothing)
    p3=_brep_curve_eval(sec.curve,s)
    # Analytic lines and conics do not need the approximation allowance of
    # fitted curves. At millimetre scales it can span a whole end cap
    # and snap the two ends of a diameter to the same wire pierce.
    analytic=sec.curve.kind in (:line,:circle,:ellipse)
    # `mscale` is the operands' feature scale (`_brep_anchor_scale`).
    snap3=analytic ? 10tol : 1e-4*mscale
    recs=Any[nothing,nothing]
    for (side,(S,fidx,spc,es)) in enumerate((
            (solids[oi],sec.fa,sec.pcA,esA),
            (solids[oj],sec.fb,sec.pcB,esB)))
        seams!==nothing && !seams[side] && continue
        f=S.faces[fidx]
        uv=_brep_pc_eval(spc,s)
        # canonicalize on this face's chart — a seam-crossing trace's
        # endpoint may sit a whole period off the wire pcurves' coordinates
        uper=_brep_uperiod(f.sg);vper=_brep_vperiod(f.sg)
        if uper>0 || vper>0
            uw1=uper>0 ?
                _brep_face_ubase(S.edges,f)+
                    mod(uv[1]-_brep_face_ubase(S.edges,f),uper) : uv[1]
            uv=(uw1,vper>0 ? mod(uv[2],vper) : uv[2])
        end
        uvtol=analytic ? 10tol : 1e-4*max(1.0,hypot(uv[1],uv[2]))
        # a section running into a sphere pole ends on the pole's degenerate
        # edge at the section's own longitude. The 3-D nearest wire pierce
        # there is the seam meridian's end — the same point in space but a
        # different uv node — so anchoring to it welds the section onto the
        # seam and the face never splits. Leave this side unanchored: the
        # endpoint's pcurve eval is exact and splits the degenerate edge.
        _brep_uv_singular(f.sg,uv,1e-9) && continue
        # per side: the authoritative vertex is this face's own wire-edge
        # pierce — its pcurve eval at the pierce param is bitwise the edge
        # split's node uv, where a projected candidate can sit the STEP
        # pcurve/edge inconsistency off and the section arc dangles
        bestd=Inf;res=nothing;proj=nothing;projd=Inf
        for wire in f.wires,(eidx,_,epc) in wire
            e=S.edges[eidx]
            e.curve.kind===:degenerate && continue
            if seams!==nothing
                # An internal chart cut may anchor only to that chart's
                # actual seam edge, never to a nearby unrelated wire.
                uper>0 || continue
                ulo,uhi=_brep_pc_urange(epc,e.t0,e.t1)
                abs(uhi-ulo)<=tol || continue
                base=_brep_face_ubase(S.edges,f)
                abs(rem(ulo-base,uper,RoundNearest))<=tol || continue
            end
            for tp in get(es,eidx,Float64[])
                cand=_brep_curve_eval(e.curve,tp)
                d=_b3dist(p3,cand)
                d<bestd && (bestd=d;res=(cand,eidx,tp))
            end
            elo,ehi=minmax(e.t0,e.t1)
            te=_brep_pc_param(epc,uv,elo,ehi,1e-3)
            te===nothing && continue
            # uv-domain residual of the endpoint onto this edge — fitted
            # section endpoints are level-exact on the boundary in uv
            # while their 3-D image carries the trace's fit slack, so the
            # uv distance (not the 3-D one) decides the anchor
            qe=_brep_pc_eval(epc,te)
            duv=hypot(qe[1]-uv[1],qe[2]-uv[2])
            duv<projd || continue
            projd=duv
            proj=(_brep_curve_eval(e.curve,te),eidx,te,duv)
        end
        if get(ENV,"BREP_DEBUG_ARCS","")!=""
            println("DBG secvert s=$(round(s,digits=3)) side=$side " *
                    "uv=$(round.(uv,digits=3)) bestd=$(round(bestd,sigdigits=3)) " *
                    "resedge=$(res===nothing ? -1 : res[2]) " *
                    "projd=$(round(projd,sigdigits=3)) " *
                    "projedge=$(proj===nothing ? -1 : proj[2]) uvtol=$uvtol")
        end
        # The uv reach is 1e-4 of the coordinates' magnitude, and a chart's
        # coordinates can be lengths: the axial span of a 0.3 mm tee's branch
        # is 9e-4, and a section 3.4e-4 above its bottom circle was anchored
        # onto it and split it. Its point in space must lie within the same
        # slack of the edge as a fitted end's pierce may.
        # At large offsets the fit's roundoff allowance in mscale can
        # exceed a cylinder's entire height. Scale the extra projection
        # slack by the axial span, keeping the fit's own snap tolerance.
        slack=analytic ? 50snap3 :
            max(snap3,5e-3*min(mscale,get(f.sg,:height,mscale)))
        if res!==nothing && bestd<snap3
            recs[side]=res
        elseif proj!==nothing && projd<=uvtol && _b3dist(p3,proj[1])<=slack
            # the endpoint sits on proj's edge in uv; if it also lies
            # within the section's 3-D slack of a registered pierce on
            # the same edge, the canonical pierce param keeps every
            # referencing face bitwise aligned
            if res!==nothing && res[2]==proj[2] && bestd<slack
                recs[side]=res
            else
                recs[side]=proj[1:3]
            end
        elseif proj!==nothing && _b3dist(p3,proj[1])<snap3
            recs[side]=proj[1:3]
        end
    end
    (recs[1]===nothing && recs[2]===nothing) && return nothing
    return (A=recs[1],B=recs[2])
end

# The scale of the fitted-section anchoring in `_brep_sec_vertex`: the
# half extent of the operands' vertices, not their distance from the
# origin (which made the snap 1e-2 at an offset of 100). A fit holds 6400
# ulps of the coordinates at best (`_brep_sec_msq`), and the snap stays a
# thousand times the fit.
function _brep_anchor_scale(solids)
    lo=(Inf,Inf,Inf);hi=(-Inf,-Inf,-Inf)
    for S in solids, p in S.pts
        lo=min.(lo,p);hi=max.(hi,p)
    end
    isfinite(lo[1]) || return 1.0
    return max(maximum(hi.-lo)/2,
               6.4e10*eps(max(maximum(abs,lo),maximum(abs,hi))))
end

# Internal periodic cuts are endpoints of result edges too. Resolve only
# sides whose chart generated this cut; ordinary contact cuts stay unanchored.
function _brep_sec_seam_vertex(solids,oi,oj,esA,esB,sec,s,cuts,tol,mscale)
    sides=ntuple(side->any(c->c[2]==side && abs(c[1]-s)<tol,cuts),2)
    any(sides) || return nothing
    return _brep_sec_vertex(solids,oi,oj,esA,esB,sec,s,tol,mscale;seams=sides)
end

# An anchored section span end's authoritative 3-D vertex — the operand-
# edge pierce evaluation the anchored side's wire pieces materialize
# bitwise. Unanchored endpoints keep the section curve's own evaluation.
_brep_sec_vfix(a)=a===nothing ? nothing :
    (a.A!==nothing ? a.A[1] : a.B[1])

# An anchored section endpoint's node uv on face `f` (which belongs to
# operand side `myside`): when the anchor is this operand's own wire-edge
# pierce, the edge pcurve eval at the pierce param reproduces the edge
# split's node uv bitwise — a surface projection of the 3-D vertex lands
# the pcurve/edge inconsistency off and the arc dangles. When only the
# partner side anchored (its edge pierces this face's interior), fall back
# to projecting its 3-D vertex.
function _brep_anchor_uv(f,myside,a)
    a===nothing && return nothing
    r=myside==1 ? a.A : a.B
    if r!==nothing
        for wire in f.wires,(eidx,_,epc) in wire
            eidx==r[2] || continue
            return _brep_pc_eval(epc,r[3])
        end
    end
    ro=myside==1 ? a.B : a.A
    ro===nothing && return nothing
    uv=_brep_surface_uv(f.sg,ro[1])
    # the inverse map picks an arbitrary longitude at a pole — the section
    # pcurve's own endpoint is the node there
    _brep_uv_singular(f.sg,uv,1e-9) && return nothing
    return uv
end

# did this endpoint anchor on `myside`'s own wire edge? — then the pierce
# param is already in that side's split table and no projected duplicate
# may be added
_brep_anchor_own(myside,a) = a!==nothing &&
    (myside==1 ? a.A : a.B)!==nothing

function _brep_face_sections(fa,fb,caller;Sa=nothing,Sb=nothing)
    ka,kb=fa.sg.occ,fb.sg.occ
    # identical curved carriers are a same-domain contact — their wires
    # coincide on one physical surface, so no section curve exists.
    # Planes go through the coincident-imprint path upstream; cylinders
    # and spheres have their own coaxial/concentric branches below.
    if ka===kb && ka in (:cone,:torus,:tensor_bspline,:tensor_bezier) &&
            _brep_sg_identical(fa.sg,fb.sg,_BREP_TOL)
        throw(ArgumentError(
            "$caller: coincident $ka faces (same-domain) are not yet supported"))
    end
    if ka===:plane && kb===:plane
        return _brep_sec_plane_plane(fa.sg,fb.sg,caller)
    elseif ka===:plane && kb===:cylinder
        return _brep_sec_plane_cylinder(fa.sg,fb.sg,true,caller)
    elseif ka===:cylinder && kb===:plane
        return _brep_sec_plane_cylinder(fb.sg,fa.sg,false,caller)
    elseif ka===:plane && kb===:sphere
        return _brep_sec_plane_sphere(fa.sg,fb.sg,true,caller)
    elseif ka===:sphere && kb===:plane
        return _brep_sec_plane_sphere(fb.sg,fa.sg,false,caller)
    elseif ka===:plane && kb===:cone
        return _brep_sec_plane_cone(fa.sg,fb.sg,true,caller)
    elseif ka===:cone && kb===:plane
        return _brep_sec_plane_cone(fb.sg,fa.sg,false,caller)
    elseif ka===:plane && kb===:torus
        return _brep_sec_plane_torus(fa.sg,fb.sg,true,caller)
    elseif ka===:torus && kb===:plane
        return _brep_sec_plane_torus(fb.sg,fa.sg,false,caller)
    elseif ka===:sphere && kb===:sphere
        return _brep_sec_sphere_sphere(fa.sg,fb.sg,caller)
    elseif ka===:cylinder && kb===:sphere
        return _brep_sec_cylinder_sphere(fa.sg,fb.sg,true,caller)
    elseif ka===:sphere && kb===:cylinder
        return _brep_sec_cylinder_sphere(fb.sg,fa.sg,false,caller)
    elseif ka===:cylinder && kb===:cylinder
        return _brep_sec_cylinder_cylinder(fa.sg,fb.sg,caller)
    end
    if ka===:cylinder && kb===:torus
        tsec=_brep_sec_cylinder_torus_tangent(Sa,fa,Sb,fb,true)
        tsec===nothing || return tsec
    elseif ka===:torus && kb===:cylinder
        tsec=_brep_sec_cylinder_torus_tangent(Sb,fb,Sa,fa,false)
        tsec===nothing || return tsec
    end
    # generic level-set section: march the zero contour of one face's
    # signed-distance field over the other face's uv domain. The trace
    # domain is picked by chart quality — a tensor patch's knot-adapted
    # grid first, then the least-singular analytic chart; a plane's
    # unbounded uvb window never hosts a trace.
    _msq_cap(x)=x===:plane || x===:sphere || x===:cylinder ||
                x===:cone || x===:torus ||
                x===:tensor_bspline || x===:tensor_bezier
    if _msq_cap(ka) && _msq_cap(kb)
        _msq_rank(x)=x===:tensor_bspline||x===:tensor_bezier ? 0 :
                     x===:sphere ? 1 : x===:cylinder ? 2 :
                     x===:cone ? 3 : x===:torus ? 4 : 5
        if _msq_rank(ka)<=_msq_rank(kb)
            return _brep_sec_msq(fa.sg,fb.sg,true,caller)
        else
            return _brep_sec_msq(fb.sg,fa.sg,false,caller)
        end
    end
    throw(ArgumentError(
        "$caller: unsupported Boolean face pair $(ka)×$(kb)"))
end

function _brep_sec_plane_plane(pa,pb,caller)
    n=_b3cross(pa.axis,pb.axis);l=_b3norm(n)
    if l<_BREP_TOL
        d=_b3dot(_b3(pb.center,pa.center),pa.axis)
        abs(d)<_BREP_TOL && throw(ArgumentError(
            "$caller: coincident faces (same-domain) are not yet supported"))
        return NamedTuple[]
    end
    d=_b3unit(n)
    ca,cb=pa.center,pb.center
    na,nb=pa.axis,pb.axis
    # point on both planes: o = ca + λ1·na + λ2·nb with
    # na·(o-ca)=0 and nb·(o-cb)=0 → λ1 + a12·λ2 = 0, a12·λ1 + λ2 = nb·(cb-ca)
    a12=_b3dot(na,nb)
    det=1.0-a12*a12
    b2=_b3dot(_b3(cb,ca),nb)
    λ2=b2/det;λ1=-a12*λ2
    o=_b3add(ca,_b3add(_b3mul(na,λ1),_b3mul(nb,λ2)))
    curve=(kind=:line,o=o,d=d)
    return [(curve=curve,closed=false,
             pcA=_brep_pc_line_on_plane(pa,o,d),
             pcB=_brep_pc_line_on_plane(pb,o,d))]
end

function _brep_sec_plane_cylinder(pl,cy,plane_is_a,caller)
    dot=_b3dot(pl.axis,cy.axis)
    if abs(abs(dot)-1.0)<_BREP_TOL
        # plane ⊥ axis → circle
        axpt=_b3add(cy.center,
            _b3mul(cy.axis,_b3dot(_b3(pl.center,cy.center),cy.axis)))
        c=_b3(axpt,_b3mul(pl.axis,_b3dot(_b3(axpt,pl.center),pl.axis)))
        n=dot>0 ? pl.axis : (.-pl.axis)
        x,y=_occ_ax2_setx(n,cy.X)
        curve=(kind=:circle,c=c,n=n,x=x,y=y,r=cy.radius)
        pc_pl=_brep_pc_circ_on_plane(pl,c,n,x,cy.radius)
        pc_cy=_brep_pc_circ_on_cylinder(cy,c,n,x,cy.radius)
        return [(curve=curve,closed=true,
                 pcA=plane_is_a ? pc_pl : pc_cy,
                 pcB=plane_is_a ? pc_cy : pc_pl)]
    elseif abs(dot)<_BREP_TOL
        # plane ∥ axis → 0/1/2 axial lines
        dist=_b3dot(_b3(pl.center,cy.center),pl.axis)
        ad=abs(dist)
        ad>cy.radius+_BREP_TOL && return NamedTuple[]
        axpt=_b3add(cy.center,
            _b3mul(cy.axis,_b3dot(_b3(pl.center,cy.center),cy.axis)))
        foot=_b3add(axpt,_b3mul(pl.axis,dist))
        out=NamedTuple[]
        off=_b3unit(_b3cross(pl.axis,cy.axis))
        # A plane at the radius within the rounding of the positions touches
        # the cylinder along one line, as a line edge there pierces it once
        # (`_brep_line_surface`). The half-width sqrt(r²−d²) of the chord is
        # the square root of that rounding: a radius-0.5 rod mirrored about
        # x = −0.5 gave two lines 1.5e-8 apart, whose ends split the plane's
        # edges beside the tangent point.
        h2=_brep_tangent_disc(4*(cy.radius*cy.radius-dist*dist),1.0,
            cy.radius,16*_brep_position_eps(max(maximum(abs,pl.center),
                                maximum(abs,cy.center),cy.radius)))/4
        w=sqrt(max(0.0,h2))
        for sgn in (w<=_BREP_TOL ? (1.0,) : (1.0,-1.0))
            o=_b3add(foot,_b3mul(off,sgn*w))
            pcA=plane_is_a ? _brep_pc_line_on_plane(pl,o,cy.axis) :
                             _brep_pc_line_on_cylinder(cy,o,cy.axis)
            pcB=plane_is_a ? _brep_pc_line_on_cylinder(cy,o,cy.axis) :
                             _brep_pc_line_on_plane(pl,o,cy.axis)
            push!(out,(curve=(kind=:line,o=o,d=cy.axis),closed=false,
                       pcA=pcA,pcB=pcB))
        end
        return out
    end
    # oblique section — an exact ellipse centred where the axis pierces
    # the plane: minor semi-axis R along axis×n, major R/|cos| along n×minor
    n=pl.axis
    c0=_b3add(cy.center,_b3mul(cy.axis,
        _b3dot(_b3(pl.center,cy.center),n)/dot))
    minor=_b3unit(_b3cross(cy.axis,n))
    X=_b3cross(n,minor)
    Y=_b3cross(n,X)
    rx=cy.radius/abs(dot);ry=cy.radius
    g=(occ=:ellipse,center=c0,n=n,X=X,Y=Y,rx=rx,ry=ry,
       t0=0.0,t1=_OCC_TWO_PI)
    curve=(kind=:ellipse,c=c0,n=n,x=X,y=Y,rx=rx,ry=ry,g=g)
    fit=_brep_fit_conic_pc(cy,pl,curve)
    fit===nothing && return _brep_sec_msq(cy,pl,!plane_is_a,caller)
    pc_pl=_brep_synth_pcurve(pl,curve,0.0,_OCC_TWO_PI,caller)
    return _brep_sec_entries(curve,true,NamedTuple[pc_pl],NamedTuple[fit],
                             plane_is_a)
end

# Cartesian product of per-face pcurve lists into section entries.
function _brep_sec_entries(curve,closed,pcs_a,pcs_b,plane_is_a)
    out=NamedTuple[]
    for pa in pcs_a, pb in pcs_b
        push!(out,(curve=curve,closed=closed,
                   pcA=plane_is_a ? pa : pb,
                   pcB=plane_is_a ? pb : pa))
    end
    return out
end

function _brep_sec_plane_sphere(pl,sp,plane_is_a,caller)
    dist=_b3dot(_b3(pl.center,sp.center),pl.axis)
    ad=abs(dist)
    ad>sp.radius+_BREP_TOL && return NamedTuple[]
    # A sphere touching the plane meets it in one point: no section curve,
    # and neither face is cut (a sphere resting on a box face, or touching
    # it from inside).
    ad>=sp.radius-_BREP_TOL && return NamedTuple[]
    r=sqrt(sp.radius*sp.radius-dist*dist)
    c=_b3add(sp.center,_b3mul(pl.axis,dist))
    n=pl.axis
    x,y=_occ_ax2_frame(n)
    # a tilted-axis sphere (imported/rotated record) sees a non-latitude,
    # non-meridian circle — its uv trace isn't lin2d, so trace on the
    # sphere chart instead of rejecting
    curve=(kind=:circle,c=c,n=n,x=x,y=y,r=r)
    pc_pl=NamedTuple[_brep_pc_circ_on_plane(pl,c,n,x,r)]
    if !_brep_sphere_pc_ok(sp,c,n,r)
        # neither a parallel nor a meridian of this sphere: exact circle,
        # fitted chart trace
        fit=_brep_fit_conic_pc(sp,pl,curve)
        fit===nothing && return _brep_sec_msq(sp,pl,!plane_is_a,caller)
        return _brep_sec_entries(curve,true,pc_pl,NamedTuple[fit],plane_is_a)
    end
    pc_sp=_brep_sphere_section_pcs(sp,c,n,x,y,r,caller)
    return _brep_sec_entries(curve,true,pc_pl,pc_sp,plane_is_a)
end

function _brep_sec_plane_cone(pl,cn,plane_is_a,caller)
    dot=_b3dot(pl.axis,cn.axis)
    if abs(abs(dot)-1.0)<_BREP_TOL
        v=_b3dot(_b3(pl.center,cn.center),cn.axis)
        rv=cn.r1+v*(cn.r2-cn.r1)/cn.height
        rv<-_BREP_TOL && return NamedTuple[]
        rv<=_BREP_TOL && throw(ArgumentError(
            "$caller: plane×cone apex contact is unsupported"))
        axpt=_b3add(cn.center,_b3mul(cn.axis,v))
        c=_b3(axpt,_b3mul(pl.axis,_b3dot(_b3(axpt,pl.center),pl.axis)))
        n=dot>0 ? pl.axis : (.-pl.axis)
        x,y=_occ_ax2_setx(n,cn.X)
        curve=(kind=:circle,c=c,n=n,x=x,y=y,r=rv)
        pc_pl=_brep_pc_circ_on_plane(pl,c,n,x,rv)
        pc_cn=_brep_pc_circ_on_cylinder(cn,c,n,x,rv)
        return [(curve=curve,closed=true,
                 pcA=plane_is_a ? pc_pl : pc_cn,
                 pcB=plane_is_a ? pc_cn : pc_pl)]
    end
    # non-axial section — a conic, parametrized in closed form on the cone
    # chart; the level-set tracer remains the fallback
    exact=_brep_sec_cone_conic(pl,cn,plane_is_a,caller)
    exact===nothing || return exact
    return _brep_sec_msq(cn,pl,!plane_is_a,caller)
end

# ── plane sections with a closed-form parametrization ──────────────────────
#
# A plane meets a cone in a conic and a torus, when it is parallel to the
# axis, in a spiric section. Neither is a circle or an ellipse in general,
# but both have a closed-form parametrization on the curved face's chart:
# `sample(θ)` returns the exact chart point and its exact derivative. The
# section is built from those: both pcurves are C1 cubics through exact
# points with exact velocities, their nodes placed by bisection until each
# lifts onto the exact curve within 1e-10·scale, and the 3-D curve is the
# plane's own lift of its pcurve — exactly coplanar, where the level-set
# tracer's curve rode the curved face and left the plane by its 1e-7 fit
# ("Point[N] is not coplanar with Surface[M]" when the plane face was
# meshed). `nothing` when the sampler fails or the fit does not converge;
# the caller then falls back to the tracer.
function _brep_sec_exact_trace(pl,sg,plane_is_a,sample,a,b,closed)
    fld_sg,_=_brep_partner_field(sg)
    fld_pl,_=_brep_partner_field(pl)
    function node(θ)
        smp=sample(θ)
        smp===nothing && return nothing
        uv,duv=smp
        (isfinite(uv[1]) && isfinite(uv[2]) && isfinite(duv[1]) &&
         isfinite(duv[2])) || return nothing
        P,bu,bv=_occ_surface_d1(sg,uv[1],uv[2])
        V=(fma(duv[1],bu[1],duv[2]*bv[1]),fma(duv[1],bu[2],duv[2]*bv[2]),
           fma(duv[1],bu[3],duv[2]*bv[3]))
        st=_brep_plane_uv(pl,P)
        st1=_brep_plane_uv(pl,_b3add(P,V))
        return (θ,uv,duv,st,(st1[1]-st[1],st1[2]-st[2]),P)
    end
    # cubic Hermite point between two nodes for the value/derivative pair
    # stored at tuple positions (k,k+1)
    function hermite(n0,n1,θ,k)
        h=n1[1]-n0[1];t=(θ-n0[1])/h
        h00=(1+2t)*(1-t)^2;h10=t*(1-t)^2;h01=t*t*(3-2t);h11=t*t*(t-1)
        p0=n0[k];m0=n0[k+1];p1=n1[k];m1=n1[k+1]
        return (h00*p0[1]+h10*h*m0[1]+h01*p1[1]+h11*h*m1[1],
                h00*p0[2]+h10*h*m0[2]+h01*p1[2]+h11*h*m1[2])
    end
    nodes=Any[]
    for i in 0:16
        nd=node(fma(b-a,i/16,a))
        nd===nothing && return nothing
        push!(nodes,nd)
    end
    scale=1.0
    for nd in nodes
        scale=max(scale,abs(nd[6][1]),abs(nd[6][2]),abs(nd[6][3]))
    end
    tolfit=1e-10*scale
    i=1
    while i<length(nodes)
        n0=nodes[i];n1=nodes[i+1]
        worst=0.0
        for frac in (0.25,0.5,0.75)
            θ=fma(n1[1]-n0[1],frac,n0[1])
            exact=node(θ)
            exact===nothing && return nothing
            uv=hermite(n0,n1,θ,2);st=hermite(n0,n1,θ,4)
            worst=max(worst,
                _b3dist(_brep_surface_eval(sg,uv[1],uv[2]),exact[6]),
                _b3dist(_brep_surface_eval(pl,st[1],st[2]),exact[6]))
        end
        if worst<=tolfit
            i+=1
            continue
        end
        (n1[1]-n0[1]<1e-7*(b-a) || length(nodes)>4096) && return nothing
        nd=node((n0[1]+n1[1])/2)
        nd===nothing && return nothing
        insert!(nodes,i+1,nd)
    end
    ts=Float64[nd[1] for nd in nodes]
    knotsS,degS,cpsS=_hermite_bspline_2d(ts,
        NTuple{2,Float64}[nd[2] for nd in nodes],
        NTuple{2,Float64}[nd[3] for nd in nodes])
    knotsP,degP,cpsP=_hermite_bspline_2d(ts,
        NTuple{2,Float64}[nd[4] for nd in nodes],
        NTuple{2,Float64}[nd[5] for nd in nodes])
    pc_sg=(spl2d=(knotsS,degS,cpsS),
           lvl2d=(uv->fld_pl(_brep_surface_eval(sg,uv[1],uv[2]))))
    pc_pl=(spl2d=(knotsP,degP,cpsP),
           lvl2d=(uv->fld_sg(_brep_surface_eval(pl,uv[1],uv[2]))))
    pknots=Float64[ts[1],ts[1]]
    append!(pknots,ts[2:end-1])
    push!(pknots,ts[end],ts[end])
    poly=NURBS.NURBSCurve(1,pknots,NTuple{3,Float64}[nd[6] for nd in nodes])
    ev=_ModelOCCSectionCurve(:bspline,pl,(spl2d=(knotsP,degP,cpsP),),poly)
    curve=(kind=:bspline,curve=ev,
           g=(occ=:copied_curve,curve=ev),ctype=:copied_curve)
    return (curve=curve,closed=closed,
            pcA=plane_is_a ? pc_pl : pc_sg,pcB=plane_is_a ? pc_sg : pc_pl)
end

# Spiric sections: a plane parallel to a torus's axis at distance `d` from
# it. In the chart, with α the angle from the plane's normal direction,
# the curve is (R + r·cos v)·cos α = d.
#   d between R−r and R+r — one closed oval around the outer equator
#     (α,v)=(0,0). The region it bounds is star-shaped about that point, so
#     the oval is r(θ) along rays from it; r solves a monotone scalar
#     equation and its derivative follows by implicit differentiation.
#   d below R−r — two closed curves around the tube, α = ±acos(d/ρ(v)).
function _brep_sec_spiric(pl,to,plane_is_a,caller)
    R=to.r1;r=to.r2
    Yt=hasproperty(to,:Y) ? to.Y : _b3cross(to.axis,to.X)
    d=_b3dot(_b3(pl.center,to.center),pl.axis)
    e=d>=0 ? pl.axis : _b3mul(pl.axis,-1.0)
    d=abs(d)
    φ=atan(_b3dot(e,Yt),_b3dot(e,to.X))
    out=NamedTuple[]
    d>R+r+_BREP_TOL && return out
    (abs(d-(R+r))<=_BREP_TOL || abs(d-(R-r))<=_BREP_TOL) &&
        throw(ArgumentError(
            "$caller: tangent plane×torus contact is unsupported"))
    if d>R-r
        function oval(θ)
            sθ,cθ=_gm_sincos(θ)
            lo=0.0
            hi=min(abs(cθ)>1e-12 ? (π/2)/abs(cθ) : Inf,
                   abs(sθ)>1e-12 ? π/abs(sθ) : Inf)
            G(s)=(R+r*cos(s*sθ))*cos(s*cθ)-d
            for _ in 1:200
                mid=(lo+hi)/2
                (mid==lo || mid==hi) && break
                G(mid)>0 ? (lo=mid) : (hi=mid)
            end
            s=(lo+hi)/2
            α=s*cθ;v=s*sθ
            sv,cv=_gm_sincos(v);sα,cα=_gm_sincos(α)
            ρ=R+r*cv
            Gs=-r*sv*sθ*cα-ρ*sα*cθ
            Gθ=-r*sv*s*cθ*cα+ρ*sα*s*sθ
            abs(Gs)>1e-14 || return nothing
            ds=-Gθ/Gs
            return ((φ+α,v),(ds*cθ-s*sθ,ds*sθ+s*cθ))
        end
        sec=_brep_sec_exact_trace(pl,to,plane_is_a,oval,0.0,_OCC_TWO_PI,true)
        sec===nothing && return nothing
        push!(out,sec)
    else
        for sgn in (1.0,-1.0)
            function loop(v)
                sv,cv=_gm_sincos(v)
                ρ=R+r*cv
                x=d/ρ
                return ((φ+sgn*acos(x),v),
                        (-sgn*(d*r*sv/(ρ*ρ))/sqrt(1-x*x),1.0))
            end
            sec=_brep_sec_exact_trace(pl,to,plane_is_a,loop,0.0,
                                      _OCC_TWO_PI,true)
            sec===nothing && return nothing
            push!(out,sec)
        end
    end
    return out
end

# Plane × cone away from the axial position: a conic. Along a ruling at
# chart angle u the plane's equation is linear in the height z, so the
# section is the graph z(u) = −(c0 + r1·g(u)) / (n·a + k·g(u)) with
# g(u) = n·e(u): the whole turn for an ellipse, and for a hyperbola or a
# parabola the u-intervals on which the graph stays between the cone's two
# rims (their ends are closed-form too).
function _brep_sec_cone_conic(pl,cn,plane_is_a,caller)
    k=(cn.r2-cn.r1)/cn.height
    _,ca=_gm_sincos(_gm_atan(k))
    Yc=hasproperty(cn,:Y) ? cn.Y : _b3cross(cn.axis,cn.X)
    nX=_b3dot(pl.axis,cn.X);nY=_b3dot(pl.axis,Yc)
    na=_b3dot(pl.axis,cn.axis)
    c0=_b3dot(_b3(cn.center,pl.center),pl.axis)
    amp=hypot(nX,nY)
    amp>_BREP_TOL || return nothing
    φ0=atan(nY,nX)
    g(u)=nX*cos(u)+nY*sin(u)
    dg(u)=-nX*sin(u)+nY*cos(u)
    z(u)=-(c0+cn.r1*g(u))/(na+k*g(u))
    breaks=Float64[]
    function crossings!(rhs)
        abs(rhs)<amp || return
        δ=acos(clamp(rhs/amp,-1.0,1.0))
        push!(breaks,mod(φ0-δ,_OCC_TWO_PI),mod(φ0+δ,_OCC_TWO_PI))
    end
    for zs in (0.0,cn.height)
        rad=cn.r1+zs*k
        rad>_BREP_TOL && crossings!(-(c0+zs*na)/rad)
    end
    abs(k)>_BREP_TOL && crossings!(-na/k)
    function graph(u)
        den=na+k*g(u)
        abs(den)>1e-14 || return nothing
        num=-(c0+cn.r1*g(u))
        dz=-dg(u)*(cn.r1*den+k*num)/(den*den)
        return ((u,num/den/ca),(1.0,dz/ca))
    end
    inside(u)=(den=na+k*g(u);abs(den)>1e-12 &&
               (zz=z(u);zz>_BREP_TOL && zz<cn.height-_BREP_TOL))
    out=NamedTuple[]
    if isempty(breaks)
        inside(0.0) || return out
        sec=_brep_sec_exact_trace(pl,cn,plane_is_a,graph,0.0,_OCC_TWO_PI,true)
        sec===nothing && return nothing
        return push!(out,sec)
    end
    sort!(breaks)
    uniq=Float64[]
    for u in breaks
        (isempty(uniq) || u-uniq[end]>1e-9) && push!(uniq,u)
    end
    length(uniq)>1 && uniq[1]+_OCC_TWO_PI-uniq[end]<=1e-9 && pop!(uniq)
    for (i,ua) in enumerate(uniq)
        ub=i<length(uniq) ? uniq[i+1] : uniq[1]+_OCC_TWO_PI
        ub-ua>1e-9 || continue
        inside((ua+ub)/2) || continue
        sec=_brep_sec_exact_trace(pl,cn,plane_is_a,graph,ua,ub,false)
        sec===nothing && return nothing
        push!(out,sec)
    end
    return out
end

# Plane × torus. Two positions of the plane give circles, exact in space and
# straight lines in the torus chart: normal to the axis it cuts the tube in
# up to two parallels (v constant), through the axis in the two meridian
# circles (u constant). Any other plane meets the torus in a quartic (a
# spiric section when it is parallel to the axis), which the level-set
# tracer follows on the torus chart.
function _brep_sec_plane_torus(pl,to,plane_is_a,caller)
    dot=_b3dot(pl.axis,to.axis)
    out=NamedTuple[]
    emit(curve,pc_pl,pc_to)=push!(out,(curve=curve,closed=true,
        pcA=plane_is_a ? pc_pl : pc_to,pcB=plane_is_a ? pc_to : pc_pl))
    if abs(abs(dot)-1.0)<_BREP_TOL
        h=_b3dot(_b3(pl.center,to.center),to.axis)
        abs(h)>to.r2+_BREP_TOL && return out
        abs(abs(h)-to.r2)<=_BREP_TOL && throw(ArgumentError(
            "$caller: tangent plane×torus contact is unsupported"))
        v1=asin(clamp(h/to.r2,-1.0,1.0))
        c=_b3add(to.center,_b3mul(to.axis,h))
        y=_b3cross(to.axis,to.X)
        for v in (v1,π-v1)
            ρ=to.r1+to.r2*cos(v)
            ρ<=_BREP_TOL && continue
            curve=(kind=:circle,c=c,n=to.axis,x=to.X,y=y,r=ρ)
            emit(curve,_brep_pc_circ_on_plane(pl,c,to.axis,to.X,ρ),
                 (lin2d=((0.0,mod(v,_OCC_TWO_PI)),(1.0,0.0)),))
        end
        return out
    end
    if abs(dot)<_BREP_TOL &&
            abs(_b3dot(_b3(to.center,pl.center),pl.axis))<_BREP_TOL
        e=_b3unit(_b3cross(to.axis,pl.axis))
        for x in (e,_b3mul(e,-1.0))
            u=atan(_b3dot(x,_b3cross(to.axis,to.X)),_b3dot(x,to.X))
            u<0 && (u+=_OCC_TWO_PI)
            c=_b3add(to.center,_b3mul(x,to.r1))
            n=_b3cross(x,to.axis)
            curve=(kind=:circle,c=c,n=n,x=x,y=to.axis,r=to.r2)
            emit(curve,_brep_pc_circ_on_plane(pl,c,n,x,to.r2),
                 (lin2d=((u,0.0),(0.0,1.0)),))
        end
        return out
    end
    if abs(dot)<_BREP_TOL
        exact=_brep_sec_spiric(pl,to,plane_is_a,caller)
        exact===nothing || return exact
    end
    return _brep_sec_msq(to,pl,!plane_is_a,caller)
end

function _brep_sec_sphere_sphere(sa,sb,caller)
    d=_b3(sb.center,sa.center);dist=_b3norm(d)
    if dist<_BREP_TOL
        # concentric: equal radii → coincident surfaces (same-domain
        # contact, no section); different radii never touch
        abs(sa.radius-sb.radius)<=_BREP_TOL && throw(ArgumentError(
            "$caller: coincident spheres (same-domain) are not yet supported"))
        return NamedTuple[]
    end
    (dist>sa.radius+sb.radius-_BREP_TOL ||
     dist<abs(sa.radius-sb.radius)+_BREP_TOL) && return NamedTuple[]
    a=(sa.radius^2-sb.radius^2+dist^2)/(2dist)
    h2=sa.radius^2-a^2
    h2<=_BREP_TOL && throw(ArgumentError(
        "$caller: tangent sphere×sphere contact is unsupported"))
    n=_b3mul(d,1/dist)
    c=_b3add(sa.center,_b3mul(n,a))
    r=sqrt(h2)
    x,y=_occ_ax2_frame(n)
    curve=(kind=:circle,c=c,n=n,x=x,y=y,r=r)
    # each sphere takes its exact parallel/meridian trace where the circle
    # is one, a fitted trace otherwise; only a circle through a pole of a
    # sphere it is not a meridian of falls back to the level-set tracer
    local pcA,pcB
    if _brep_sphere_pc_ok(sa,c,n,r)
        pcA=_brep_sphere_section_pcs(sa,c,n,x,y,r,caller)
    else
        fit=_brep_fit_conic_pc(sa,sb,curve)
        fit===nothing && return _brep_sec_msq(sa,sb,true,caller)
        pcA=NamedTuple[fit]
    end
    if _brep_sphere_pc_ok(sb,c,n,r)
        pcB=_brep_sphere_section_pcs(sb,c,n,x,y,r,caller)
    else
        fit=_brep_fit_conic_pc(sb,sa,curve)
        fit===nothing && return _brep_sec_msq(sa,sb,true,caller)
        pcB=NamedTuple[fit]
    end
    out=NamedTuple[]
    for pa in pcA,pb in pcB
        push!(out,(curve=curve,closed=true,pcA=pa,pcB=pb))
    end
    return out
end

function _brep_sec_cylinder_sphere(cy,sp,cy_is_a,caller)
    # the analytic path covers the coaxial case → circles; anything else
    # traces on the cylinder domain
    d=_b3(sp.center,cy.center)
    axial=_b3dot(d,cy.axis)
    radial=_b3(d,_b3mul(cy.axis,axial))
    _b3norm(radial)>_BREP_TOL &&
        return _brep_sec_msq(cy,sp,cy_is_a,caller)
    # the sphere reaches the lateral wall only when r > R — a smaller
    # on-axis sphere never meets it; r ≈ R is tangent contact
    sp.radius<cy.radius-_BREP_TOL && return NamedTuple[]
    # An equal ball on the axis touches the wall along one great circle,
    # a double root no trace can follow (a cylinder capped by a ball).
    # It is the exact section when the circle is a latitude or meridian
    # of the sphere's own chart.
    tangent=sp.radius<=cy.radius+_BREP_TOL
    dz=tangent ? 0.0 : sqrt((sp.radius-cy.radius)*(sp.radius+cy.radius))
    sgns=tangent ? (1.0,) : (1.0,-1.0)
    # the sphere-side pcurve is lin2d only when the sphere's own axis
    # lines up with the circle plane — otherwise trace on the cylinder
    for sgn in sgns
        c=_b3add(cy.center,_b3mul(cy.axis,axial+sgn*dz))
        _brep_sphere_pc_ok(sp,c,cy.axis,cy.radius) && continue
        tangent && throw(ArgumentError(
            "$caller: tangent cylinder×sphere contact is unsupported"))
        return _brep_sec_msq(cy,sp,cy_is_a,caller)
    end
    out=NamedTuple[]
    for sgn in sgns
        z0=axial+sgn*dz
        c=_b3add(cy.center,_b3mul(cy.axis,z0))
        n=cy.axis
        x,y=cy.X,cy.Y
        curve=(kind=:circle,c=c,n=n,x=x,y=y,r=cy.radius)
        pc_cy=_brep_pc_circ_on_cylinder(cy,c,n,x,cy.radius)
        for pc_sp in _brep_sphere_section_pcs(sp,c,n,x,y,cy.radius,caller)
            push!(out,(curve=curve,closed=true,
                       pcA=cy_is_a ? pc_cy : pc_sp,
                       pcB=cy_is_a ? pc_sp : pc_cy))
        end
    end
    return out
end

# The tolerance within which two cylinders' radii are equal, and their axes
# meet, for the exact two-ellipse section (`_brep_sec_cylinder_cylinder`).
_brep_cyl_equal_rtol(ca,cb)=max(1e-9*max(ca.radius,cb.radius),
    16*_brep_position_eps(max(maximum(abs,ca.center),maximum(abs,cb.center),
              ca.radius,cb.radius)))

# Two cylinders whose radii agree within `_brep_cyl_equal_rtol` are cut as
# equal: two ellipses crossing where the cylinders touch, O ± r·(a×b)/|a×b|.
# An operand edge running through such a point pierces the other cylinder
# beside it, at a root the radius difference moves by its square root: in a
# tee of radii 0.003 and 0.003(1+1e-12) the branch's seam pierced the main
# cylinder 4.2e-9 from the touch point. The anchoring of section ends tied
# the ellipses to that pierce, and their result vertex lay off the ellipse
# by more than a curve's end may ("Curve[6] geometry is inconsistent with
# its endpoints"). At an offset of 100 the coordinate rounding made the
# pierce a tangency as well, and the fuse matched Gmsh's. Pierces within
# that square-root reach of a touch point are moved onto it: the contact
# is the tangency the sections take it for. `sections` carry their faces as
# (oi,fa) and (oj,fb), operands 1 and 2 when unnamed.
function _brep_snap_touch_pierces!(esplits,solids,sections)
    touches=Tuple{NTuple{3,Float64},Float64}[]
    for sec in sections
        sec.curve.kind===:ellipse || continue
        ca=solids[get(sec,:oi,1)].faces[sec.fa].sg
        cb=solids[get(sec,:oj,2)].faces[sec.fb].sg
        (ca.occ===:cylinder && cb.occ===:cylinder) || continue
        rtol=_brep_cyl_equal_rtol(ca,cb)
        gap=abs(ca.radius-cb.radius)
        (0<gap<=rtol) || continue
        m=_b3cross(_b3unit(ca.axis),_b3unit(cb.axis));mm=_b3norm(m)
        mm>_BREP_TOL || continue
        reach=4*sqrt(2*max(ca.radius,cb.radius)*rtol)
        for sg in (1.0,-1.0)
            T=_b3add(sec.curve.c,_b3mul(m,sg*ca.radius/mm))
            any(x->_b3dist(x[1],T)<=reach,touches) || push!(touches,(T,reach))
        end
    end
    isempty(touches) && return nothing
    for (k,S) in enumerate(solids), (eidx,ps) in esplits[k]
        e=S.edges[eidx]
        for i in eachindex(ps), (T,reach) in touches
            _b3dist(_brep_curve_eval(e.curve,ps[i]),T)<=reach || continue
            t=_brep_curve_param(e.curve,T,ps[i])
            t===nothing || (ps[i]=t)
        end
    end
    return nothing
end

function _brep_sec_cylinder_cylinder(ca,cb,caller)
    if _b3norm(_b3cross(ca.axis,cb.axis))<_BREP_TOL
        d=_b3(cb.center,ca.center)
        proj=_b3(d,_b3mul(ca.axis,_b3dot(d,ca.axis)))
        rd=_b3norm(proj)
        if rd<_BREP_TOL
            # coaxial: equal radii → coincident surfaces (same-domain
            # contact, no section); different radii never touch
            abs(ca.radius-cb.radius)<=_BREP_TOL && throw(ArgumentError(
                "$caller: coaxial cylinders (same-domain) are not yet " *
                "supported"))
            return NamedTuple[]
        end
        # parallel off-axis: the section is axial lines where the
        # lateral fields meet — the generic trace finds them; a
        # single-line tangent contact is a degenerate root the trace
        # cannot certify. Axes farther apart than the radii's sum, or
        # nearer than their difference, never meet: a plate drilled with
        # 60 equal holes traced all 1,770 pairs of them on a 97×97 grid,
        # 4.2 GiB and most of the cut's time for no section at all.
        (rd>ca.radius+cb.radius+_BREP_TOL ||
         rd<abs(ca.radius-cb.radius)-_BREP_TOL) && return NamedTuple[]
        (abs(rd-(ca.radius+cb.radius))<=_BREP_TOL ||
         abs(rd-abs(ca.radius-cb.radius))<=_BREP_TOL) &&
            throw(ArgumentError(
                "$caller: tangent cylinder×cylinder contact is unsupported"))
        return _brep_sec_msq(ca,cb,true,caller)
    end
    # Equal radii and intersecting axes (boolean.geo's three crossed
    # cylinders): the section is two ellipses in the planes bisecting the
    # axes, crossing each other where the cylinders touch. The level-set
    # trace cannot follow that singular curve; it is exact here.
    # Equal and meeting are relative to the radius: an absolute 1e-9 made
    # radii of 3e-6 and 3.0002e-6 equal. Coordinate rounding bounds both.
    rtol=_brep_cyl_equal_rtol(ca,cb)
    if abs(ca.radius-cb.radius)<=rtol
        a=_b3unit(ca.axis);b=_b3unit(cb.axis)
        m=_b3cross(a,b);mm=_b3norm(m)
        w=_b3(cb.center,ca.center)
        if abs(_b3dot(w,m))<=mm*max(rtol,16eps(_b3norm(w)))
            # the axes meet at O = ca.center + s a
            c=_b3dot(a,b);wa=_b3dot(w,a);wb=_b3dot(w,b)
            s=(wa-c*wb)/(1-c*c)
            O=_b3add(ca.center,_b3mul(a,s))
            r=ca.radius
            out=NamedTuple[]
            for sg in (1.0,-1.0)
                X=_b3unit(_b3add(a,_b3mul(b,sg)))
                n=_b3unit(_b3(a,_b3mul(b,sg)))
                Y=_b3cross(n,X)
                ua=_b3dot(X,a)
                rx=r/sqrt(max(1e-300,1-ua*ua))
                g=(occ=:ellipse,center=O,n=n,X=X,Y=Y,rx=rx,ry=r,
                   t0=0.0,t1=_OCC_TWO_PI)
                curve=(kind=:ellipse,c=O,n=n,x=X,y=Y,rx=rx,ry=r,g=g)
                pa=_brep_fit_conic_pc(ca,cb,curve)
                pb=_brep_fit_conic_pc(cb,ca,curve)
                (pa===nothing || pb===nothing) &&
                    return _brep_sec_msq(ca,cb,true,caller)
                push!(out,(curve=curve,closed=true,pcA=pa,pcB=pb))
            end
            return out
        end
    end
    # Radii that differ by more than that but little: where the cylinders
    # nearly touch, the section's two branches pass d = 2√(2Δr) apart. The
    # trace's fitted ends are anchored to operand-edge pierces within 1e-4 of
    # the operands' extent (`_brep_sec_vertex`), which can weld an end of one
    # branch to the other's. A tee of radii 3e-5 and 3e-5(1+1e-7) at an offset
    # of 100 (where the coordinate rounding sets that extent to 9.1e-4) came
    # out 3.7e-5 too large in volume, and across four scales and two offsets
    # every wrong volume had d below that reach. d also has to clear the
    # kernel's 1e-9 tolerance by tenfold: a 3 μm tee 1e-8 apart could not be
    # wired. Such crossings are refused rather than cut from welded branches.
    a=_b3unit(ca.axis);b=_b3unit(cb.axis)
    m=_b3cross(a,b);mm=_b3norm(m)
    w=_b3(cb.center,ca.center)
    if abs(_b3dot(w,m))<=mm*max(rtol,16eps(_b3norm(w)))
        Δ=abs(ca.radius-cb.radius)
        rmin=min(ca.radius,cb.radius)
        d=2sqrt(2Δ*rmin)
        # the anchoring reach of `_brep_anchor_scale`, from these operands
        ext=max(ca.radius,cb.radius,get(ca,:height,0.0),get(cb,:height,0.0))/2
        scale=max(ext,6.4e10*eps(max(maximum(abs,ca.center),
                                     maximum(abs,cb.center))))
        d<=max(2e-4*scale,10*_BREP_TOL) && throw(ArgumentError(
            "$caller: cylinders of radii $(_occ_model_length(ca.radius)) " *
            "and $(_occ_model_length(cb.radius)) " *
            "cross where they nearly touch: the radii differ by " *
            "$(Float32(Δ/rmin)) of the smaller one, and the two branches of " *
            "their section pass $(Float32(_occ_model_length(d))) apart there, within the " *
            "kernel's resolution at this size and position; make the radii " *
            "equal or more distinct"))
    end
    # non-parallel axes — the generic level-set section traces the
    # curve on the first cylinder's domain
    return _brep_sec_msq(ca,cb,true,caller)
end

# Cylinder tangent to a torus along a meridian circle — the straight leg of
# a bend (coax centre pin: cylinder → torus elbow → cylinder). The cylinder's
# radius equals the tube radius and its axis is tangent to the spine circle at
# T, so the surfaces share the meridian circle at T with a common tangent
# plane: a double root of either partner's distance field (it changes sign
# with the tube angle along the circle and only touches zero across it),
# which the level-set tracer cannot follow. The plane through T normal to the
# axis splits space into two closed half-spaces. A torus point at spine angle
# u lies at signed distance ρ·sin(u−u_T) from that plane (ρ>0 for a ring
# torus), so a face whose spine range fits in [u_T,u_T+π] (or [u_T−π,u_T])
# lies wholly on one side, touching the plane only along the meridians u_T
# and u_T+π; the latter sits 2r1 from T, farther than r from the cylinder
# axis. A cylinder face whose axial range ends at T lies wholly on one side
# and meets the plane only in its own end circle — the u_T meridian. With the
# faces on opposite sides that circle is therefore their whole common set,
# returned here exactly (lin2d on both charts). Anything else (overlapping
# legs, a full torus, a spine range wider than π) returns nothing and keeps
# the generic path.
function _brep_sec_cylinder_torus_tangent(Scy,fcy,Sto,fto,cy_is_a)
    (Scy===nothing || Sto===nothing) && return nothing
    cy=fcy.sg;to=fto.sg
    scale=max(1.0,to.r1,maximum(abs,to.center),maximum(abs,cy.center))
    tol=_BREP_TOL*scale
    a=cy.axis;n=to.axis
    (abs(_b3norm(a)-1)<=_BREP_TOL && abs(_b3norm(n)-1)<=_BREP_TOL) ||
        return nothing
    abs(cy.radius-to.r2)<=tol || return nothing
    to.r1>to.r2 || return nothing
    abs(_b3dot(a,n))<=_BREP_TOL || return nothing
    # T: foot of the perpendicular from the torus centre onto the axis
    zT=_b3dot(_b3(to.center,cy.center),a)
    T=_b3add(cy.center,_b3mul(a,zT))
    d=_b3(T,to.center)
    abs(_b3dot(d,n))<=tol || return nothing
    abs(_b3norm(d)-to.r1)<=tol || return nothing
    x=_b3unit(d)
    uT=atan(_b3dot(x,to.Y),_b3dot(x,to.X))
    uT<0 && (uT+=_OCC_TWO_PI)
    # direction of increasing spine angle at u_T (∥ the cylinder axis)
    su,cu=_gm_sincos(uT)
    tdir=(fma(-su,to.X[1],cu*to.Y[1]),fma(-su,to.X[2],cu*to.Y[2]),
          fma(-su,to.X[3],cu*to.Y[3]))
    σa=_b3dot(a,tdir)
    abs(abs(σa)-1)<=1e-6 || return nothing
    σa=sign(σa)
    # torus face spine extent and cylinder face axial extent from the wires
    ulo,uhi=Inf,-Inf
    for wire in fto.wires,(eidx,_,pc) in wire
        e=Sto.edges[eidx]
        e.curve.kind===:degenerate && continue
        lo,hi=_brep_pc_urange(pc,e.t0,e.t1)
        ulo=min(ulo,lo);uhi=max(uhi,hi)
    end
    vlo,vhi=Inf,-Inf
    for wire in fcy.wires,(eidx,_,pc) in wire
        e=Scy.edges[eidx]
        e.curve.kind===:degenerate && continue
        lo,hi=_brep_pc_vrange(pc,e.t0,e.t1)
        vlo=min(vlo,lo);vhi=max(vhi,hi)
    end
    (isfinite(ulo) && isfinite(uhi) && isfinite(vlo) && isfinite(vhi)) ||
        return nothing
    atol=tol/to.r1
    w=uhi-ulo
    w<=π+atol || return nothing
    δp=mod(ulo-uT+atol,_OCC_TWO_PI)-atol
    δm=mod(uT-uhi+atol,_OCC_TWO_PI)-atol
    σt=δp+w<=π+atol ? 1.0 : δm+w<=π+atol ? -1.0 : 0.0
    σt==0 && return nothing
    # cylinder side of the plane, measured along tdir: (P−T)·a = v−zT
    σc=vhi<=zT+tol ? -σa : vlo>=zT-tol ? σa : 0.0
    σc==-σt || return nothing
    nrm=_b3cross(x,n)
    curve=(kind=:circle,c=T,n=nrm,x=x,y=n,r=to.r2)
    pc_cy=_brep_pc_circ_on_cylinder(cy,T,nrm,x,cy.radius)
    pc_to=(lin2d=((uT,0.0),(0.0,1.0)),)
    return NamedTuple[(curve=curve,closed=true,
                       pcA=cy_is_a ? pc_cy : pc_to,
                       pcB=cy_is_a ? pc_to : pc_cy)]
end

# ── 2-D pcurve × pcurve intersections ───────────────────────────────────────
#
# Intersect a section pcurve (infinite line or full circle) with a boundary
# edge's pcurve (over the edge parameter range [et0,et1]); return
# section-parameter values.

function _brep_pc_intersect(sec_pc,edge_pc,et0,et1,tol;
                            sec_crv=nothing,edge_crv=nothing,
                            pu=0.0,pv=0.0)
    # Unwrap neg2d pcurves: the edge parameter mirrors the inner parameter,
    # so the reported span reflects to (−et1,−et0) before dispatch. A negated
    # section pcurve reports mirrored section parameters back to the caller.
    sec_pc,nsec=_brep_pc_unneg(sec_pc)
    edge_pc,nedge=_brep_pc_unneg(edge_pc)
    nedge && ((et0,et1)=(-et1,-et0))
    out=if hasproperty(sec_pc,:lin2d) && hasproperty(edge_pc,:lin2d)
        _brep_ix_lin_lin(sec_pc.lin2d,edge_pc.lin2d,et0,et1,tol;pu=pu,pv=pv)
    elseif hasproperty(sec_pc,:lin2d) && hasproperty(edge_pc,:circ2d)
        _brep_ix_lin_circ(sec_pc.lin2d,edge_pc.circ2d,et0,et1,tol;
                          ptol=_brep_position_tol(edge_crv,edge_pc.circ2d))
    elseif hasproperty(sec_pc,:circ2d) && hasproperty(edge_pc,:lin2d)
        _brep_ix_circ_lin(sec_pc.circ2d,edge_pc.lin2d,et0,et1,tol;
                          ptol=_brep_position_tol(sec_crv,sec_pc.circ2d))
    elseif hasproperty(sec_pc,:circ2d) && hasproperty(edge_pc,:circ2d)
        _brep_ix_circ_circ(sec_pc.circ2d,edge_pc.circ2d,et0,et1,tol)
    elseif hasproperty(edge_pc,:lin2d)
        # generic trace × line-pcurve edge: solve on the section's own
        # chart — more robust than the level-field + inversion route for
        # fitted traces whose partner-projection degrades near clamps.
        # Elementary carriers (ellips2d) report an unbounded domain —
        # their exact implicit level keeps them on the generic solver.
        dlo,dhi=_brep_pc_domain(sec_pc)
        if isfinite(dlo)&&isfinite(dhi)
            _brep_ix_sec_lin(sec_pc,edge_pc.lin2d,et0,et1,tol;pu=pu,pv=pv)
        else
            _brep_ix_generic(sec_pc,edge_pc,et0,et1,tol;
                             sec_crv=sec_crv,edge_crv=edge_crv,pu=pu,pv=pv)
        end
    else
        _brep_ix_generic(sec_pc,edge_pc,et0,et1,tol;
                         sec_crv=sec_crv,edge_crv=edge_crv,pu=pu,pv=pv)
    end
    return nsec ? .-out : out
end

# snap a circle parameter into [lo,hi] modulo 2π; nothing when out of range.
function _brep_snap_theta(t,lo,hi,tol)
    base=mod(t,_OCC_TWO_PI)
    for k in -2:2
        tk=base+k*_OCC_TWO_PI
        (tk>=lo-tol && tk<=hi+tol) && return tk
    end
    return nothing
end

function _brep_ix_lin_lin(sl,el,et0,et1,tol;pu=0.0,pv=0.0)
    so,sd=sl;eo,ed=el
    det=sd[1]*ed[2]-sd[2]*ed[1]
    abs(det)<tol && return Float64[]
    lo,hi=minmax(et0,et1)
    out=Float64[]
    # the section line may run unwrapped on a periodic domain — try whole-
    # period translates of its origin so a canonical edge span still matches
    for ku in (pu>0 ? (-1:1) : (0:0)), kv in (pv>0 ? (-1:1) : (0:0))
        o2=(so[1]+ku*pu,so[2]+kv*pv)
        w=(eo[1]-o2[1],eo[2]-o2[2])
        t=(w[1]*ed[2]-w[2]*ed[1])/det
        s=(w[1]*sd[2]-w[2]*sd[1])/det
        (s<lo-tol || s>hi+tol) && continue
        isempty(out) || abs(t-out[end])<=tol || push!(out,t)
        isempty(out) && push!(out,t)
    end
    return out
end

# params on a generic section trace where it crosses a boundary edge whose
# pcurve is a straight uv line — solved on the SECTION's own chart as roots
# of the line's implicit equation, so no uv inversion or level field is
# needed. Whole-period translates cover a seam-crossing trace's unwrapped
# coordinates: copies parallel to the edge leave the line invariant (they
# only matter to the edge-span check), copies normal to it shift the roots.
function _brep_ix_sec_lin(sec_pc,el,et0,et1,tol;pu=0.0,pv=0.0)
    eo,ed=el
    dd=ed[1]*ed[1]+ed[2]*ed[2]
    dd<=0.0 && return Float64[]
    lo,hi=minmax(et0,et1)
    dlo,dhi=_brep_pc_domain(sec_pc)
    (isfinite(dlo)&&isfinite(dhi)) || return Float64[]
    # edge uv extent over its span (linear → ends suffice)
    e1=(eo[1]+lo*ed[1],eo[2]+lo*ed[2])
    e2=(eo[1]+hi*ed[1],eo[2]+hi*ed[2])
    eu_lo,eu_hi=minmax(e1[1],e2[1]);ev_lo,ev_hi=minmax(e1[2],e2[2])
    # The section's uv extent over its sample grid is only asked which
    # periodic copies of the line can meet it. The poles bound that extent
    # from outside and one sample at each extreme pole from inside: when
    # both give the same copies, those are the grid's (the grid, nine
    # evaluations in each of a fitted trace's 1,400 spans, was walked for
    # every edge otherwise, and is when the two disagree).
    copies(umin,umax,vmin,vmax)=(
        pu>0 ? (floor(Int,(umin-eu_hi)/pu)-1,ceil(Int,(umax-eu_lo)/pu)+1) : (0,0),
        pv>0 ? (floor(Int,(vmin-ev_hi)/pv)-1,ceil(Int,(vmax-ev_lo)/pv)+1) : (0,0))
    kuv=nothing
    if pu<=0 && pv<=0
        kuv=((0,0),(0,0))
    elseif hasproperty(sec_pc,:spl2d)
        outer=_brep_spl_extent_bounds(sec_pc,dlo,dhi)
        if outer!==nothing
            from_poles=copies(outer[1]...)
            from_poles==copies(outer[2]...) && (kuv=from_poles)
        end
    end
    if kuv===nothing
        umin,umax,vmin,vmax=Inf,-Inf,Inf,-Inf
        for tt in _brep_pc_grid(sec_pc,dlo,dhi)
            q=_brep_pc_eval(sec_pc,tt)
            umin=min(umin,q[1]);umax=max(umax,q[1])
            vmin=min(vmin,q[2]);vmax=max(vmax,q[2])
        end
        kuv=copies(umin,umax,vmin,vmax)
    end
    # copies of the line in u: distinct only when the edge is not u-parallel
    un=abs(ed[2])>1e-12*sqrt(dd)          # u-shift moves the line
    vn=abs(ed[1])>1e-12*sqrt(dd)          # v-shift moves the line
    kus=(pu>0 && un) ? (kuv[1][1]:kuv[1][2]) : (0:0)
    kvs=(pv>0 && vn) ? (kuv[2][1]:kuv[2][2]) : (0:0)
    # validation copies cover both axes fully (a u-parallel edge's copies
    # coincide as lines but its span still lives on the canonical band)
    kusV=pu>0 ? (kuv[1][1]:kuv[1][2]) : (0:0)
    kvsV=pv>0 ? (kuv[2][1]:kuv[2][2]) : (0:0)
    ns=sqrt(dd)
    out=Float64[]
    for ku in kus, kv in kvs
        δu,δv=ku*pu,kv*pv
        hits=_brep_spl_linear_roots(
            t->(q=_brep_pc_eval(sec_pc,t);
                ((q[1]-δu-eo[1])*ed[2]-(q[2]-δv-eo[2])*ed[1])/ns),
            sec_pc,0,ed[2]/ns,-ed[1]/ns,
            ((δv+eo[2])*ed[1]-(δu+eo[1])*ed[2])/ns,dlo,dhi,tol)
        for t in hits
            for ku2 in kusV, kv2 in kvsV
                uw=(let q=_brep_pc_eval(sec_pc,t);
                    (q[1]-ku2*pu,q[2]-kv2*pv);end)
                s=((uw[1]-eo[1])*ed[1]+(uw[2]-eo[2])*ed[2])/dd
                (s<lo-tol || s>hi+tol) && continue
                r=(uw[1]-fma(s,ed[1],eo[1]),uw[2]-fma(s,ed[2],eo[2]))
                hypot(r[1],r[2])<=
                    1000tol*max(1.0,abs(uw[1]),abs(uw[2])) || continue
                push!(out,t);break
            end
        end
    end
    sort!(out)
    ded=Float64[]
    for t in out
        (isempty(ded) || t-ded[end]>tol) && push!(ded,t)
    end
    return ded
end

# params on the LINE where it meets the arc.
# Rounding of the 3-D positions behind a circle's chart trace: its
# centre's magnitude, not its radius, sets the absolute error.
function _brep_position_tol(crv,circ)
    scale=max(abs(circ[1][1]),abs(circ[1][2]),abs(circ[3]))
    if crv!==nothing && hasproperty(crv,:c)
        scale=max(scale,maximum(abs,crv.c))
    end
    return 16*_brep_position_eps(scale)
end

# A line meets a circle in the chord of half-length h, at the depth
# (sagitta) h^2/(r+sqrt(r^2-h^2)) inside it. Near tangency h is the square
# root of the positional rounding: a line tangent to a radius-0.3 circle
# at an offset of 100 cut a spurious 8e-8 chord. A sagitta within the
# rounding `ptol` of the positions is one tangent contact. So is a line
# missing the circle by that rounding: h^2 < 0 then, and the same formula
# is its distance from the circle. Rounding gives either sign: a box face
# around an inscribed cylinder lost two of its four tangent points, and
# the face's corner regions merged through them.
function _brep_tangent_disc(disc,A,r,ptol)
    h2=disc/(4A)
    return abs(h2)<=ptol*(r+sqrt(max(0.0,r*r-h2))) ? 0.0 : disc
end

# For both line-circle queries compute the discriminant from the normal
# offset e*b-f*a. Subtracting squared distances along the line erased the
# chord of a 3 μm disk translated by 100.
function _brep_ix_lin_circ(sl,ec,et0,et1,tol;ptol=0.0)
    so,sd=sl;c,x,r=ec
    rel=(so[1]-c[1],so[2]-c[2])
    a=sd[1]*x[1]+sd[2]*x[2]
    b=sd[2]*x[1]-sd[1]*x[2]
    e=rel[1]*x[1]+rel[2]*x[2]
    f=rel[2]*x[1]-rel[1]*x[2]
    A=a*a+b*b;B=2(e*a+f*b)
    A<tol && return Float64[]
    disc=_brep_tangent_disc(4*(A*r*r-(e*b-f*a)^2),A,r,ptol)
    disc<0 && return Float64[]
    out=Float64[];sq=sqrt(max(0.0,disc))
    lo,hi=minmax(et0,et1)
    for t in ((-B+sq)/(2A),(-B-sq)/(2A))
        uv=(so[1]+t*sd[1],so[2]+t*sd[2])
        cx=(uv[1]-c[1])*x[1]+(uv[2]-c[2])*x[2]
        cy=(uv[2]-c[2])*x[1]-(uv[1]-c[1])*x[2]
        θ=_brep_snap_theta(atan(cy,cx),lo,hi,tol)
        θ===nothing || push!(out,t)
    end
    return out
end

# params on the CIRCLE (section) where it meets the line segment.
function _brep_ix_circ_lin(sc,el,et0,et1,tol;ptol=0.0)
    c,x,r=sc;eo,ed=el
    rel=(eo[1]-c[1],eo[2]-c[2])
    a=ed[1]*x[1]+ed[2]*x[2]
    b=ed[2]*x[1]-ed[1]*x[2]
    e=rel[1]*x[1]+rel[2]*x[2]
    f=rel[2]*x[1]-rel[1]*x[2]
    A=a*a+b*b;B=2(e*a+f*b)
    A<tol && return Float64[]
    disc=_brep_tangent_disc(4*(A*r*r-(e*b-f*a)^2),A,r,ptol)
    disc<0 && return Float64[]
    out=Float64[];sq=sqrt(max(0.0,disc))
    lo,hi=minmax(et0,et1)
    for s in ((-B+sq)/(2A),(-B-sq)/(2A))
        (s<lo-tol || s>hi+tol) && continue
        uv=(eo[1]+s*ed[1],eo[2]+s*ed[2])
        cx=(uv[1]-c[1])*x[1]+(uv[2]-c[2])*x[2]
        cy=(uv[2]-c[2])*x[1]-(uv[1]-c[1])*x[2]
        push!(out,mod(atan(cy,cx),_OCC_TWO_PI))
    end
    return out
end

# params on the FIRST (section) circle where it meets the arc.
function _brep_ix_circ_circ(sc,ec,et0,et1,tol)
    c1,x1,r1=sc;c2,x2,r2=ec
    d=(c2[1]-c1[1],c2[2]-c1[2]);dist=sqrt(d[1]^2+d[2]^2)
    (dist>r1+r2-tol || dist<abs(r1-r2)+tol || dist<tol) && return Float64[]
    a=(r1*r1-r2*r2+dist*dist)/(2dist)
    h2=r1*r1-a*a
    h2<0 && return Float64[]
    h=sqrt(max(0.0,h2))
    ux=(d[1]*x1[1]+d[2]*x1[2])/dist
    uy=(d[2]*x1[1]-d[1]*x1[2])/dist
    out=Float64[]
    lo,hi=minmax(et0,et1)
    for sgn in (1.0,-1.0)
        bx=a*ux-sgn*h*uy; by=a*uy+sgn*h*ux
        t=atan(by,bx)
        uv=_occ_circ2d_eval(c1,x1,r1,t)
        cx=(uv[1]-c2[1])*x2[1]+(uv[2]-c2[2])*x2[2]
        cy=(uv[2]-c2[2])*x2[1]-(uv[1]-c2[1])*x2[2]
        θ=_brep_snap_theta(atan(cy,cx),lo,hi,tol)
        θ===nothing || push!(out,mod(t,_OCC_TWO_PI))
    end
    return out
end

# parameter on `pc` of the point nearest `uv`, over the natural domain or
# [lo,hi] when supplied — analytic for elementary records, the seeded Newton
# projection for splines and conic-reparam traces.
function _brep_pc_uv_to_t(pc,uv,tol,lo=-Inf,hi=Inf)
    if hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        dd=d[1]*d[1]+d[2]*d[2]
        dd==0.0 && return nothing
        t=((uv[1]-o[1])*d[1]+(uv[2]-o[2])*d[2])/dd
        (t<lo-tol || t>hi+tol) && return nothing
        return t
    elseif hasproperty(pc,:circ2d)
        c,x,r=pc.circ2d
        cx=(uv[1]-c[1])*x[1]+(uv[2]-c[2])*x[2]
        cy=(uv[2]-c[2])*x[1]-(uv[1]-c[1])*x[2]
        return _brep_snap_theta(atan(cy,cx),lo,hi,tol)
    elseif hasproperty(pc,:ellips2d)
        o,x,a,b=pc.ellips2d
        cx=((uv[1]-o[1])*x[1]+(uv[2]-o[2])*x[2])/a
        cy=((uv[2]-o[2])*x[1]-(uv[1]-o[1])*x[2])/b
        return _brep_snap_theta(atan(cy,cx),lo,hi,tol)
    end
    dlo,dhi=_brep_pc_domain(pc)
    _brep_pc_project(pc,uv,max(lo,dlo),min(hi,dhi),tol)
end

# hits of an edge pcurve against a generic section pcurve — the distance
# field edge(t)→dist(t,sec) has no sign change, so local minima below
# tolerance on the sample grid get a golden-section refinement instead.
function _brep_pc_curve_hits(sec_pc,edge_pc,ts,tol)
    slo,shi=_brep_pc_domain(sec_pc)
    slo=isinf(slo) ? -4*_OCC_TWO_PI : slo
    shi=isinf(shi) ?  4*_OCC_TWO_PI : shi
    function dist(t)
        uv=_brep_pc_eval(edge_pc,t)
        s=_brep_pc_project(sec_pc,uv,slo,shi,tol)
        s===nothing && return Inf
        p=_brep_pc_eval(sec_pc,s)
        return hypot(p[1]-uv[1],p[2]-uv[2])
    end
    fs=[dist(Float64(t)) for t in ts]
    scl=max(1.0,maximum(x->isfinite(x) ? x : 0.0,fs))
    hits=Float64[];φ=(sqrt(5)-1)/2
    for i in 2:length(ts)-1
        (isfinite(fs[i]) && fs[i]<=fs[i-1] && fs[i]<=fs[i+1] &&
         fs[i]<10tol*scl) || continue
        a,b=ts[i-1],ts[i+1]
        c=b-φ*(b-a);d=a+φ*(b-a);fc=dist(c);fd=dist(d)
        for _ in 1:60
            if fc<fd
                b=d;d=c;fd=fc;c=b-φ*(b-a);fc=dist(c)
            else
                a=c;c=d;fc=fd;d=a+φ*(b-a);fd=dist(d)
            end
        end
        tm=(a+b)/2
        if dist(tm)<10tol*scl &&
                (isempty(hits) || tm-hits[end]>1e-9*max(1.0,b-a))
            push!(hits,tm)
        end
    end
    return hits
end

# generic pair solver — the edge pcurve stays the bounded operand: march
# its own grid for crossings of the section's implicit level (or its raw
# distance field when the section has none), then invert each crossing uv
# back onto the section. `pu`/`pv` are the face domain's chart periods: a
# seam-crossing trace keeps unwrapped coordinates while every wire pcurve
# stays canonical, so an inversion that fails by a whole period is retried
# on the matching uv translate.
function _brep_ix_generic(sec_pc,edge_pc,et0,et1,tol;
                          sec_crv=nothing,edge_crv=nothing,
                          pu=0.0,pv=0.0)
    lo,hi=minmax(et0,et1)
    lvl=_brep_pc_level(sec_pc)
    if lvl!==nothing
        line=_brep_pc_level_linear(sec_pc)
        hits=line===nothing ?
            _brep_scalar_roots(t->lvl(_brep_pc_eval(edge_pc,t)),
                               _brep_pc_grid(edge_pc,lo,hi),tol) :
            _brep_spl_linear_roots(t->lvl(_brep_pc_eval(edge_pc,t)),
                                   edge_pc,0,line[1],line[2],line[3],
                                   lo,hi,tol)
    else
        hits=_brep_pc_curve_hits(sec_pc,edge_pc,
                                 _brep_pc_grid(edge_pc,lo,hi),tol)
    end
    out=Float64[]
    # fitted traces (spl2d carrying lvl2d) deviate from the true contour by
    # their fit residual — in a distorted uv metric the gap to a wire
    # crossing defeats the nominal inversion tolerance, so such sections
    # get a second, slack-bounded inversion pass
    fitted=lvl!==nothing && hasproperty(sec_pc,:spl2d)
    ext=NaN
    ubox=nothing
    for te in hits
        uv=_brep_pc_eval(edge_pc,te)
        st=_brep_pc_uv_to_t(sec_pc,uv,tol)
        if st===nothing && (fitted || pu>0 || pv>0)
            dlo,dhi=_brep_pc_domain(sec_pc)
            if isfinite(dlo)&&isfinite(dhi)
                # candidate uv translates: the canonical hit plus whole-
                # period shifts that reach the trace's unwrapped band
                if ubox===nothing
                    umin,umax,vmin,vmax=Inf,-Inf,Inf,-Inf
                    for tt in _brep_pc_grid(sec_pc,dlo,dhi;subs=2)
                        q=_brep_pc_eval(sec_pc,tt)
                        umin=min(umin,q[1]);umax=max(umax,q[1])
                        vmin=min(vmin,q[2]);vmax=max(vmax,q[2])
                    end
                    ubox=(umin,umax,vmin,vmax)
                end
                umin,umax,vmin,vmax=ubox
                kulo=pu>0 ? floor(Int,(uv[1]-umax)/pu)-1 : 0
                kuhi=pu>0 ? ceil(Int,(uv[1]-umin)/pu)+1 : 0
                kvlo=pv>0 ? floor(Int,(uv[2]-vmax)/pv)-1 : 0
                kvhi=pv>0 ? ceil(Int,(uv[2]-vmin)/pv)+1 : 0
                for ku in kulo:kuhi, kv in kvlo:kvhi
                    (ku==0 && kv==0) && continue
                    st=_brep_pc_uv_to_t(
                        sec_pc,(uv[1]+ku*pu,uv[2]+kv*pv),tol)
                    st===nothing || break
                end
                if st===nothing && fitted
                    isnan(ext) &&
                        (ext=_brep_pc_uv_extent(sec_pc,dlo,dhi))
                    best=nothing;bd=Inf
                    for ku in kulo:kuhi, kv in kvlo:kvhi
                        pr=_brep_pc_project_res(
                            sec_pc,(uv[1]+ku*pu,uv[2]+kv*pv),dlo,dhi)
                        pr===nothing && continue
                        pr[2]<bd && (bd=pr[2];best=pr[1])
                    end
                    if best!==nothing && bd<=max(0.05*ext,1000tol)
                        st=best
                    elseif sec_crv!==nothing && edge_crv!==nothing
                        # near-degenerate uv metric or a residual just past
                        # the slack bound: verify in 3-D — the wire pierce
                        # lies on the traced curve within its fit residual,
                        # a different component stays macroscopically far
                        V=_brep_curve_eval(edge_crv,te)
                        vtol=2e-3*max(1.0,_b3norm(V))
                        if best!==nothing &&
                                _b3dist(_brep_curve_eval(sec_crv,best),V)<=vtol
                            st=best
                        else
                            t2=_brep_curve_param(sec_crv,V,0.0)
                            if t2!==nothing &&
                                    _b3dist(_brep_curve_eval(sec_crv,t2),V)<=
                                    vtol
                                st=t2
                            end
                        end
                    end
                elseif st===nothing &&
                        sec_crv!==nothing && edge_crv!==nothing
                    # unfitted trace on a periodic domain: no level slack to
                    # spend, but a shifted projection may still be nearest —
                    # admit it only on a strict 3-D check
                    V=_brep_curve_eval(edge_crv,te)
                    vtol=2e-3*max(1.0,_b3norm(V))
                    best=nothing;bd=Inf
                    for ku in kulo:kuhi, kv in kvlo:kvhi
                        pr=_brep_pc_project_res(
                            sec_pc,(uv[1]+ku*pu,uv[2]+kv*pv),dlo,dhi)
                        pr===nothing && continue
                        pr[2]<bd && (bd=pr[2];best=pr[1])
                    end
                    if best!==nothing &&
                            _b3dist(_brep_curve_eval(sec_crv,best),V)<=vtol
                        st=best
                    end
                end
            end
        end
        st===nothing || push!(out,st)
    end
    return out
end

# uv bounding-box diagonal of a pcurve over [lo,hi] — the scale a fitted
# trace's fit residual is measured against
function _brep_pc_uv_extent(pc,lo,hi)
    umin=umax=vmin=vmax=nothing
    for t in _brep_pc_grid(pc,lo,hi;subs=2)
        p=_brep_pc_eval(pc,t)
        if umin===nothing
            umin=umax=p[1];vmin=vmax=p[2]
        else
            umin=min(umin,p[1]);umax=max(umax,p[1])
            vmin=min(vmin,p[2]);vmax=max(vmax,p[2])
        end
    end
    umin===nothing && return 0.0
    return hypot(umax-umin,vmax-vmin)
end

# ── section trimming ────────────────────────────────────────────────────────
#
# Restrict a section to the parameter intervals lying inside one face's
# domain: gather crossings of the section pcurve with the face's wires, then
# keep intervals whose midpoints classify inside. Returns (a,b) parameter
# spans in the section curve's natural parameter (circle: angle in [0,2π)
# wraps; line: unbounded → spans end at wire crossings only, so an inside
# line section always terminates at crossings).

# leftmost u of a face's own wire arcs — origin of the canonical cut domain
# for U-periodic surfaces (0 for non-periodic).
function _brep_face_ubase(edges,face)
    _brep_uperiod(face.sg)>0 || return 0.0
    ulo=Inf
    for wire in face.wires,(eidx,sign,pc) in wire
        e=edges[eidx]
        lo,_=_brep_pc_urange(pc,e.t0,e.t1)
        ulo=min(ulo,lo)
    end
    return isfinite(ulo) ? ulo : 0.0
end

# lowest v of a face's own wire arcs — the cut domain's origin in the second
# periodic direction (a torus's tube angle); 0 for surfaces without one
function _brep_face_vbase(edges,face)
    _brep_vperiod(face.sg)>0 || return 0.0
    vlo=Inf
    for wire in face.wires,(eidx,sign,pc) in wire
        e=edges[eidx]
        lo,_=_brep_pc_vrange(pc,e.t0,e.t1)
        vlo=min(vlo,lo)
    end
    return isfinite(vlo) ? vlo : 0.0
end

# wrap a uv point into the face's cut domain in both periodic directions. A
# section that crosses a torus's v seam continues a whole tube turn away in
# the unwrapped chart; probing it there, outside the face's wire, read every
# such piece as "not on the face", and half of each plane×torus section was
# dropped.
@inline function _brep_wrap_uv(uv,ulo,uper,vlo,vper)
    u=uper>0 ? ulo+mod(uv[1]-ulo,uper) : uv[1]
    v=vper>0 ? vlo+mod(uv[2]-vlo,vper) : uv[2]
    return (u,v)
end

# wrap a uv point's u into [ulo, ulo+period) for periodic faces
@inline function _brep_wrap_u(uv,ulo,period)
    period>0 || return uv
    u=ulo+mod(uv[1]-ulo,period)
    return (u,uv[2])
end

# Does the section pcurve run along a domain boundary at `uv`? A span whose
# trace coincides with a wire edge is in-domain even though the parity probe
# is ambiguous on the boundary — the section's 3-D curve then coincides with
# that operand edge and the edge-section conversion claims it downstream.
function _brep_uv_on_wire(edges,face,spc,uv,tol)
    for wire in face.wires,(eidx,_,epc) in wire
        e=edges[eidx]
        e.curve.kind===:degenerate && continue
        _brep_pc_same_carrier(spc,epc,tol) || continue
        elo,ehi=minmax(e.t0,e.t1)
        _brep_pc_param(epc,uv,elo,ehi,tol)===nothing || return true
    end
    return false
end

function _brep_trim_section(solid,face,pc,closed,tol;scrv=nothing)
    uper=_brep_uperiod(face.sg)
    vper=_brep_vperiod(face.sg)
    ulo=_brep_face_ubase(solid.edges,face)
    vlo=_brep_face_vbase(solid.edges,face)
    if uper>0
        # fold the section pcurve into the face's canonical u band so its
        # crossings with the wires compare in the same coordinates — a trace
        # that still lands a whole period off a wire edge is reconciled by
        # the periodic-translate retries inside `_brep_pc_intersect`
        uc=_brep_pc_eval(pc,0.0)[1]
        kshift=uc-(ulo+mod(uc-ulo,uper))
        kshift!=0 && (pc=_brep_shift_pc(pc,kshift))
    end
    params=Float64[]
    for wire in face.wires
        for (eidx,sign,epc) in wire
            e=solid.edges[eidx]
            # degenerate pole/apex edges carry real domain-boundary pcurves
            # (e.g. v=±π/2 on a sphere) — their crossings delimit sections
            append!(params,_brep_pc_intersect(pc,epc,e.t0,e.t1,tol;
                                             sec_crv=scrv,
                                             edge_crv=e.curve,
                                             pu=uper,pv=vper))
        end
    end
    sort!(params)
    uniq=Float64[]
    for p in params
        (isempty(uniq) || p-uniq[end]>tol) && push!(uniq,p)
    end
    out=Tuple{Float64,Float64}[]
    # a section whose uv trace closes on itself (circ2d) wraps its parameter;
    # a cylindrical latitude circle closes by periodicity alone and is
    # handled below over one unwrapped parameter interval
    if _brep_pc_iscirc(pc)
        isempty(uniq) && begin
            uv0=_brep_wrap_uv(_brep_pc_eval(pc,0.0),ulo,uper,vlo,vper)
            (_brep_uv_in_face(solid.edges,face,uv0,tol) ||
             _brep_uv_on_wire(solid.edges,face,pc,uv0,tol)) &&
                push!(out,(0.0,_OCC_TWO_PI))
            return out
        end
        u0=mod(uniq[1],_OCC_TWO_PI)
        # crossings arrive in any lift — negated pcurves report mirrored
        # (often negative) params — rebase every crossing into [u0,u0+2π)
        # before adjoining the wrap endpoint; an interval that wrapped the
        # whole circle otherwise gets a midpoint on the wrong arc
        uniq=sort!([u0+mod(p-u0,_OCC_TWO_PI) for p in uniq])
        push!(uniq,u0+_OCC_TWO_PI)
        for i in 1:length(uniq)-1
            a,b=uniq[i],uniq[i+1]
            b-a<tol && continue
            uvm=_brep_wrap_uv(_brep_pc_eval(pc,(a+b)/2),ulo,uper,vlo,vper)
            (_brep_uv_in_face(solid.edges,face,uvm,tol) ||
             _brep_uv_on_wire(solid.edges,face,pc,uvm,tol)) || continue
            push!(out,(a,b))
        end
        return out
    end
    dlo,dhi=_brep_pc_domain(pc)
    # A latitude circle is a line in the cylindrical chart. Limit its
    # parameter to one turn. Probing beyond both ends of the line can
    # wrap onto a kept half-rim and incorrectly extend it to a full rim.
    on_rim=false
    if closed && face.sg.occ===:cylinder && hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        if d[2]==0 && abs(d[1])==1
            dlo,dhi=minmax((ulo-o[1])/d[1],(ulo+uper-o[1])/d[1])
            # At the axial limit a horizontal ray runs along the rim.
            # Roundoff at a fitted endpoint can flip its parity, so only
            # the intervals covered by a real rim edge can be retained.
            vmin,vmax=Inf,-Inf
            coincident=false
            for (eidx,_,epc) in face.wires[1]
                e=solid.edges[eidx]
                coincident |= _brep_pc_same_carrier(pc,epc,tol)
                lo,hi=_brep_pc_vrange(epc,e.t0,e.t1)
                vmin=min(vmin,lo);vmax=max(vmax,hi)
            end
            on_rim=coincident && (abs(o[2]-vmin)<=tol || abs(o[2]-vmax)<=tol)
        end
    end
    if isfinite(dlo) && isfinite(dhi)
        # A bounded trace exists only on its own parameter domain.
        # Wire crossings delimit subintervals of the trace, and a
        # crossing-free contour is kept or dropped by a single probe
        cuts=Float64[dlo]
        for p in uniq
            dlo+tol<p<dhi-tol && push!(cuts,p)
        end
        push!(cuts,dhi)
        for i in 1:length(cuts)-1
            a,b=cuts[i],cuts[i+1]
            b-a<tol && continue
            uvm=_brep_wrap_uv(_brep_pc_eval(pc,(a+b)/2),ulo,uper,vlo,vper)
            ((!on_rim && _brep_uv_in_face(solid.edges,face,uvm,tol)) ||
             _brep_uv_on_wire(solid.edges,face,pc,uvm,tol)) || continue
            push!(out,(a,b))
        end
        return out
    end
    isempty(uniq) && return out
    n=length(uniq)
    for i in 0:n
        if i==0
            a=-Inf;b=uniq[1];probe=b-max(1.0,uniq[min(n,2)]-uniq[1])
        elseif i==n
            a=uniq[n];b=Inf;probe=a+max(1.0,uniq[n]-uniq[max(1,n-1)])
        else
            a,b=uniq[i],uniq[i+1];probe=(a+b)/2
        end
        uvm=_brep_wrap_uv(_brep_pc_eval(pc,probe),ulo,uper,vlo,vper)
        (_brep_uv_in_face(solid.edges,face,uvm,tol) ||
         _brep_uv_on_wire(solid.edges,face,pc,uvm,tol)) || continue
        push!(out,(a,b))
    end
    return out
end

# ── edge × face piercing (operand edge splitting) ───────────────────────────

function _brep_edge_face_params(solid,e,face,tol)
    curve=e.curve
    curve.kind===:degenerate && return Float64[]
    sg=face.sg
    params=Float64[]
    if sg.occ in (:tensor_bspline,:tensor_bezier)
        # signed closest-foot distance roots — see `_brep_edge_pierce_tensor`
        append!(params,_brep_edge_pierce_tensor(sg,curve,
                                                minmax(e.t0,e.t1)...,tol))
    elseif curve.kind===:line
        append!(params,_brep_line_surface(sg,curve))
    elseif curve.kind===:circle
        append!(params,_brep_circle_surface(sg,curve,callerless=true))
    elseif curve.kind===:ellipse && sg.occ===:plane
        # same A·cos+B·sin=C normal-distance structure as the circle,
        # axis-weighted by the two radii
        A=curve.rx*_b3dot(curve.x,sg.axis)
        B=curve.ry*_b3dot(curve.y,sg.axis)
        C=_b3dot(_b3(sg.center,curve.c),sg.axis)
        amp=hypot(A,B)
        if amp>=_BREP_TOL && abs(C)<=amp+_BREP_TOL
            φ=atan(B,A);δ=acos(clamp(C/amp,-1.0,1.0))
            for g in (φ-δ,φ+δ), k in -1:1
                push!(params,g+k*_OCC_TWO_PI)
            end
        end
    else
        # generic records — level roots on the curve's own knot grid
        lvl=_brep_surface_level(sg)
        if lvl!==nothing
            grid=_brep_curve_grid(curve,minmax(e.t0,e.t1)...)
            # a curve lying in the surface (component8.step's hexagon edge
            # in the slicing plane) has only rounding-noise roots, which
            # split it at a point no other entity has; its contact is the
            # coincident-section path's
            inside=true
            for t in grid
                p=_brep_curve_eval(curve,t)
                abs(lvl(p))<=1e3*tol*max(1.0,_b3norm(p)) || (inside=false;break)
            end
            inside || append!(params,_brep_scalar_roots(
                t->lvl(_brep_curve_eval(curve,t)),grid,tol;tangents=false))
        end
    end
    out=Float64[]
    lo,hi=minmax(e.t0,e.t1)
    for t in params
        (t<lo-tol || t>hi+tol) && continue
        p=_brep_curve_eval(curve,t)
        uv=_brep_surface_uv(sg,p)
        _brep_uv_in_face(solid.edges,face,uv,tol) || continue
        push!(out,t)
    end
    # a grazing contact reports two roots straddling the touch point; their
    # images coincide in 3-D — collapse them to one cut so the wire doesn't
    # grow a sliver arc around a single vertex
    length(out)<2 && return out
    return _brep_edge_splits(curve,out,e.t0,e.t1,tol)
end

# sort + dedup an edge's split parameters — crossings whose 3-D images
# coincide (grazing contacts, two faces meeting at one point) or that sit
# within the parameter range's own resolution collapse to a single cut; a
# sliver arc around one vertex is not a region
function _brep_edge_splits(curve,params,t0,t1,tol)
    ps=sort!(collect(params))
    ptol=tol*max(1.0,abs(t0),abs(t1))
    out=Float64[]
    for t in ps
        if !isempty(out)
            if t-out[end]<ptol
                continue
            end
            # a degenerate (pole/apex) edge has one 3-D image for its whole
            # parameter range — its cuts are distinct uv nodes
            curve.kind===:degenerate && (push!(out,t);continue)
            pa=_brep_curve_eval(curve,out[end])
            pb=_brep_curve_eval(curve,t)
            _b3dist(pa,pb)<100tol && continue
        end
        push!(out,t)
    end
    return out
end

# Edge × tensor-patch piercing: the unsigned distance to a free-form surface
# has no scalar level to root, so track the closest-foot point instead —
# g(t)=⟨C(t)−S(u(t),v(t)),n(u(t),v(t))⟩ with (u(t),v(t)) the projection foot.
# A transversal piercing changes g's sign; bisect each sign-change bracket.
# A discontinuous foot jump can mimic a sign change at a large residual, so
# a candidate is kept only when g re-evaluates ~0 at the root. Tangential
# grazes (g touches 0 without crossing) are not piercings.
function _brep_edge_pierce_tensor(sg,crv,lo,hi,tol)
    mscale=1.0
    smin=(Inf,Inf,Inf);smax=(-Inf,-Inf,-Inf)
    for c in sg.patch.surface.controls
        mscale=max(mscale,abs(c[1]),abs(c[2]),abs(c[3]))
        smin=min.(smin,c);smax=max.(smax,c)
    end
    ftol=50tol*mscale
    # A crossing is kept below only where the curve comes within `ftol` of
    # the surface. A patch with positive weights lies in the box of its
    # control points; when the curve's own box stays farther from it than
    # that (twice, for the rounding of the boxes), no sample can lead to a
    # kept crossing, and each sample is a projection onto the patch. Slicing
    # a solid asks every edge against every face: most pairs end here.
    box=_brep_curve_box(crv,lo,hi)
    if box!==nothing && all(>(0.0),sg.patch.surface.weights)
        cmin,cmax=box
        margin=2ftol
        (cmin[1]>smax[1]+margin || cmax[1]<smin[1]-margin ||
         cmin[2]>smax[2]+margin || cmax[2]<smin[2]-margin ||
         cmin[3]>smax[3]+margin || cmax[3]<smin[3]-margin) && return Float64[]
    end
    function footlvl(t)
        P=_brep_curve_eval(crv,t)
        u,v,xyz=_model_nurbs_surface_project(sg,P)
        _,du,dv=_occ_surface_d1(sg,u,v)
        n=_b3cross(du,dv)
        nn=_b3norm(n)
        nn<=eps(Float64) && return Inf
        return _b3dot(_b3(P,xyz),n)/nn
    end
    ts=_brep_curve_grid(crv,lo,hi)
    out=Float64[]
    gb=footlvl(ts[1])
    for i in 2:length(ts)
        a,b=ts[i-1],ts[i]
        ga=gb;gb=footlvl(b)
        (isfinite(ga) && isfinite(gb)) || continue
        signbit(ga)==signbit(gb) && continue
        # local Newton on C(t)=S(u,v) from the bracket's secant point; the
        # bisection below (a global projection per step) only when it leaves
        # the bracket or the patch
        r=_brep_pierce_newton(sg,crv,a,b,ga,gb,ftol)
        r===nothing || (push!(out,r);continue)
        fa=ga
        for _ in 1:60
            m=(a+b)/2
            # Once the bracket is two neighbouring numbers the midpoint is
            # one of its ends and every further step repeats itself: the
            # root below is the same, and each step is a projection.
            (m==a || m==b) && break
            fm=footlvl(m)
            isfinite(fm) || break
            fm==0.0 && (a=b=m;break)
            signbit(fm)==signbit(fa) ? (a=m;fa=fm) : (b=m)
        end
        r=(a+b)/2
        fr=footlvl(r)
        isfinite(fr) && abs(fr)<=ftol && push!(out,r)
    end
    return out
end

# Point and first derivative of a Boolean curve record.
function _brep_curve_d1(crv,t::Float64)
    if crv.kind===:line
        return _b3add(crv.o,_b3mul(crv.d,t)),crv.d
    elseif crv.kind===:circle
        s,c=_gm_sincos(t)
        p=_b3add(crv.c,_b3add(_b3mul(crv.x,c*crv.r),_b3mul(crv.y,s*crv.r)))
        return p,_b3add(_b3mul(crv.x,-s*crv.r),_b3mul(crv.y,c*crv.r))
    elseif crv.kind===:bspline
        p,d,_=_model_occ_curve_d2(crv.curve,t)
        return p,d
    end
    h=1e-7*max(1.0,abs(t))
    pa=_brep_curve_eval(crv,t-h);pb=_brep_curve_eval(crv,t+h)
    return _brep_curve_eval(crv,t),_b3mul(_b3(pb,pa),1/(2h))
end

# Where an edge pierces a tensor patch inside the bracket [a,b] of a sign
# change of its signed foot distance: Newton on C(t)=S(u,v) in (t,u,v),
# seeded at the secant point and its projection foot. `nothing` when the
# iteration leaves the bracket or the patch, or does not converge.
function _brep_pierce_newton(sg,crv,a,b,ga,gb,ftol)
    t=a+(b-a)*(ga/(ga-gb))
    (a<t<b) || (t=(a+b)/2)
    u,v,_=_model_nurbs_surface_project(sg,_brep_curve_eval(crv,t))
    plo,phi=_model_nurbs_surface_bounds(sg)
    du0=1e-9*max(1.0,phi[1]-plo[1]);dv0=1e-9*max(1.0,phi[2]-plo[2])
    for _ in 1:30
        P,Ct=_brep_curve_d1(crv,t)
        S,Su,Sv=_occ_surface_d1(sg,u,v)
        F=_b3(P,S)
        c2=_b3mul(Su,-1.0);c3=_b3mul(Sv,-1.0)
        x23=_b3cross(c2,c3)
        det=_b3dot(Ct,x23)
        (isfinite(det) && det!=0.0) || return nothing
        mF=_b3mul(F,-1.0)
        dt=_b3dot(mF,x23)/det
        du=_b3dot(Ct,_b3cross(mF,c3))/det
        dv=_b3dot(Ct,_b3cross(c2,mF))/det
        t+=dt;u+=du;v+=dv
        (a<=t<=b) || return nothing
        (plo[1]-du0<=u<=phi[1]+du0 && plo[2]-dv0<=v<=phi[2]+dv0) || return nothing
        if abs(dt)<=4eps(max(1.0,abs(t)))
            P=_brep_curve_eval(crv,t)
            return _b3dist(P,_occ_surface_d1(sg,u,v)[1])<=ftol ? t : nothing
        end
    end
    return nothing
end

# A box that holds the curve record over `[lo,hi]`, or `nothing` when none is
# known: the end points of a segment (each coordinate is monotone along it),
# a circle's center give or take its radius along each axis, the control
# points of a B-spline with positive weights.
function _brep_curve_box(crv,lo::Float64,hi::Float64)
    if crv.kind===:line
        a=_brep_curve_eval(crv,lo);b=_brep_curve_eval(crv,hi)
        return (min.(a,b),max.(a,b))
    elseif crv.kind===:circle
        r=abs(crv.r)
        reach=(r*(abs(crv.x[1])+abs(crv.y[1])),r*(abs(crv.x[2])+abs(crv.y[2])),
               r*(abs(crv.x[3])+abs(crv.y[3])))
        return (crv.c.-reach,crv.c.+reach)
    elseif crv.kind===:bspline && crv.curve isa _ModelOCCNURBSCurve
        curve=crv.curve.curve
        all(>(0.0),curve.weights) || return nothing
        lower=(Inf,Inf,Inf);upper=(-Inf,-Inf,-Inf)
        for c in curve.controls
            lower=min.(lower,c);upper=max.(upper,c)
        end
        return (lower,upper)
    end
    return nothing
end

# implicit level of an elementary surface record (~signed distance to the
# underlying surface) — nothing for NURBS/revolution records, whose generic
# edge crossings are not enumerated
function _brep_surface_level(sg)
    if sg.occ===:plane
        return p->_b3dot(_b3(p,sg.center),sg.axis)
    elseif sg.occ===:sphere
        return p->(_b3norm(_b3(p,sg.center))-sg.radius)
    elseif sg.occ===:cylinder || sg.occ===:cone
        return p->begin
            rel=_b3(p,sg.center);oa=_b3dot(rel,sg.axis)
            rp=_b3(rel,_b3mul(sg.axis,oa))
            if sg.occ===:cylinder
                sqrt(_b3dot(rp,rp))-sg.radius
            else
                k=(sg.r2-sg.r1)/sg.height
                sqrt(_b3dot(rp,rp))-(sg.r1+k*oa)
            end
        end
    elseif sg.occ===:torus
        # tube-distance squared: (ρ−r1)²+a²−r2² in the torus frame —
        # negative inside the solid's tube, zero on the surface
        return p->begin
            rel=_b3(p,sg.center);a=_b3dot(rel,sg.axis)
            rho2=_b3dot(rel,rel)-a*a
            rho=sqrt(max(0.0,rho2))
            (rho-sg.r1)^2+a*a-sg.r2^2
        end
    end
    return nothing
end

# parameter-space sample grid for a 3-D curve record over [lo,hi] —
# B-splines densify at their knot-span breakpoints like the pcurve grid
function _brep_curve_grid(crv,lo,hi;subs::Int=8)
    local bk
    if crv.kind===:bspline && crv.curve isa _ModelOCCNURBSCurve
        bk=unique(crv.curve.curve.knots)
    elseif crv.kind===:bspline && crv.curve isa _ModelOCCReparamCurve
        bk=crv.curve.reparam.knots
    elseif crv.kind===:bspline && crv.curve isa _ModelOCCSectionCurve
        bk=unique(crv.curve.curve.knots)
    else
        bk=nothing
    end
    ts=Float64[]
    if bk!==nothing
        bounds=vcat(Float64[lo],
                    Float64[k for k in bk if lo-1e-12<k<hi+1e-12],
                    Float64[hi])
        sort!(bounds)
        for i in 1:length(bounds)-1
            a,b=bounds[i],bounds[i+1]
            for j in 0:subs
                push!(ts,fma(b-a,j/subs,a))
            end
        end
    else
        for i in 0:64
            push!(ts,fma(hi-lo,i/64,lo))
        end
    end
    return ts
end

# line × surface → curve params (unclamped). A line tangent to a cylinder
# or sphere within the rounding of the positions is one double root: the
# branch of a translated tee has its seam tangent to the body there.
function _brep_line_surface(sg,curve)
    o,d=curve.o,curve.d
    if sg.occ===:plane
        den=_b3dot(d,sg.axis)
        abs(den)<_BREP_TOL && return Float64[]
        return [_b3dot(_b3(sg.center,o),sg.axis)/den]
    elseif sg.occ===:cylinder || sg.occ===:cone
        rel=_b3(o,sg.center)
        da=_b3dot(d,sg.axis);oa=_b3dot(rel,sg.axis)
        dp=_b3(d,_b3mul(sg.axis,da));rp=_b3(rel,_b3mul(sg.axis,oa))
        if sg.occ===:cylinder
            A=_b3dot(dp,dp);B=2*_b3dot(dp,rp);C=_b3dot(rp,rp)-sg.radius^2
        else
            k=(sg.r2-sg.r1)/sg.height
            A=_b3dot(dp,dp)-(k*da)^2
            B=2*(_b3dot(dp,rp)-k*k*oa*da-k*sg.r1*da)
            C=_b3dot(rp,rp)-(sg.r1+k*oa)^2
        end
        abs(A)<_BREP_TOL && return Float64[]
        disc=B*B-4A*C
        sg.occ===:cylinder && (disc=_brep_tangent_disc(disc,A,sg.radius,
            16*_brep_position_eps(max(maximum(abs,o),maximum(abs,sg.center),sg.radius))))
        disc<0 && return Float64[]
        sq=sqrt(max(0.0,disc))
        return [(-B+sq)/(2A),(-B-sq)/(2A)]
    elseif sg.occ===:sphere
        rel=_b3(o,sg.center)
        A=_b3dot(d,d);B=2*_b3dot(d,rel);C=_b3dot(rel,rel)-sg.radius^2
        disc=_brep_tangent_disc(B*B-4A*C,A,sg.radius,
            16*_brep_position_eps(max(maximum(abs,o),maximum(abs,sg.center),sg.radius)))
        disc<0 && return Float64[]
        sq=sqrt(max(0.0,disc))
        return [(-B+sq)/(2A),(-B-sq)/(2A)]
    elseif sg.occ===:torus
        # line × torus is a quartic — no elementary solver. The torus sits
        # inside the bounding sphere |p−c| ≤ r1+2·r2, so the line's possible
        # hits bracket exactly inside its sphere passage; root the implicit
        # tube level on a tube-scaled grid there (transversal crossings only
        # — grazes carry no sign change and are parity-neutral).
        lvl=_brep_surface_level(sg)
        rel=_b3(o,sg.center)
        R=sg.r1+2*sg.r2
        A=_b3dot(d,d);B=2*_b3dot(d,rel);C=_b3dot(rel,rel)-R*R
        disc=B*B-4A*C
        (A<_BREP_TOL || disc<0) && return Float64[]
        sq=sqrt(disc)
        lo,hi=(-B-sq)/(2A),(-B+sq)/(2A)
        n=clamp(ceil(Int,8*(hi-lo)/max(sg.r2,eps())),64,2048)
        ts=[fma(hi-lo,i/n,lo) for i in 0:n]
        return _brep_scalar_roots(
            t->lvl(_b3add(o,_b3mul(d,t))),ts,_BREP_TOL;tangents=false)
    end
    return Float64[]
end

# circle × surface → angle params.
function _brep_circle_surface(sg,curve;callerless::Bool=false)
    if sg.occ===:plane
        A=curve.r*_b3dot(curve.x,sg.axis)
        B=curve.r*_b3dot(curve.y,sg.axis)
        C=_b3dot(_b3(sg.center,curve.c),sg.axis)
        amp=sqrt(A*A+B*B)
        amp<_BREP_TOL && return Float64[]
        abs(C)>amp+_BREP_TOL && return Float64[]
        φ=atan(B,A)
        δ=acos(clamp(C/amp,-1.0,1.0))
        return [mod(φ-δ,_OCC_TWO_PI),mod(φ+δ,_OCC_TWO_PI)]
    end
    callerless && return Float64[]
    throw(ArgumentError("_brep_circle_surface: circle×$(sg.occ) unsupported"))
end

# ── uv arcs and the face arrangement ────────────────────────────────────────
#
# An arc is a directed-capable uv segment: (a, b, pc, t0, t1, key, eidx).
# `a`/`b` are node indices with `a` at parameter t0 and `b` at t1. `key`
# identifies the source for 3-D edge deduplication:
#   (:edge, operand, edge_idx, sub) — piece of an operand boundary edge
#   (:sec, operand, sec_idx, sub)   — piece of a section curve
#   (:seam, operand, u_side, sub)   — periodic-domain cut arc
# `eidx` links back to the operand edge record for :edge arcs, or to a
# pending-edge slot for :sec/:seam arcs.

# Node table with tolerance merging.
function _brep_uv_nodes(points,tol)
    nodes=Tuple{Float64,Float64}[]
    idx=Int[]
    for p in points
        found=0
        for (i,q) in enumerate(nodes)
            if abs(p[1]-q[1])<tol && abs(p[2]-q[2])<tol
                found=i;break
            end
        end
        if found==0
            push!(nodes,p);found=length(nodes)
        end
        push!(idx,found)
    end
    return nodes,idx
end

# A face's wire meets itself at its vertices: two consecutive edges of a
# wire end at one vertex even where their pcurves end apart in uv by more
# than the node tolerance. A fitted section piece of a Boolean result ends
# a fit residual off the exact rim it meets: 1.7e-7 on the ball of a coax
# pin joint (2.7e-10 in space). In the next Boolean of that result the
# ball's wire fell apart and the face was lost. Each wire arc end carries
# the junction it sits on (`j0`/`j1`); the two ends of one junction share a
# node when they lie within 1e-6 of the face's uv extent of each other. The
# two images of a vertex on either side of a periodic seam are a period
# apart and stay two nodes.
function _brep_wire_junctions!(idx,pts,arcs)
    seen=Dict{Any,Int}()
    lo1=lo2=Inf;hi1=hi2=-Inf
    for p in pts
        lo1=min(lo1,p[1]);hi1=max(hi1,p[1]);lo2=min(lo2,p[2]);hi2=max(hi2,p[2])
    end
    bound=1e-6*hypot(hi1-lo1,hi2-lo2)
    parent=Dict{Int,Int}()
    root(x)=(while get(parent,x,x)!=x; x=parent[x]; end; x)
    for (i,ar) in enumerate(arcs), (k,j) in ((2i-1,get(ar,:j0,nothing)),
                                             (2i,get(ar,:j1,nothing)))
        j===nothing && continue
        o=get(seen,j,0)
        if o==0
            seen[j]=k
        else
            p,q=pts[o],pts[k]
            ra,rb=root(idx[o]),root(idx[k])
            ra!=rb && hypot(p[1]-q[1],p[2]-q[2])<=bound &&
                (parent[rb]=ra)
        end
    end
    isempty(parent) && return idx
    for k in eachindex(idx)
        idx[k]=root(idx[k])
    end
    return idx
end

# Departure tangent of arc at a node it leaves from (a-leaving or b-leaving).
function _brep_arc_dep_tangent(ar,from_a::Bool)
    d=_brep_pc_tangent(ar.pc,from_a ? ar.t0 : ar.t1)
    return from_a ? d : (.-d)
end

# Arrival tangent of arc at a node it enters (into a means b→a traversal).
function _brep_arc_arr_tangent(ar,into_b::Bool)
    d=_brep_pc_tangent(ar.pc,into_b ? ar.t1 : ar.t0)
    return into_b ? d : (.-d)
end

# Signed uv curvature of an arc leaving a node (a-leaving runs forward from
# t0, b-leaving backward from t1, which turns the other way). Two arcs that
# leave a node along one direction — a circle touching a line, a cylinder
# inscribed in a box — part at second order: the one curving more to the
# left lies first counterclockwise.
function _brep_arc_dep_curvature(ar,from_a::Bool)
    _,d1,d2=_occ_pcurve_d2(ar.pc,Float64(from_a ? ar.t0 : ar.t1))
    n=hypot(d1[1],d1[2])
    n==0.0 && return 0.0
    k=(d1[1]*d2[2]-d1[2]*d2[1])/(n*n*n)
    return from_a ? k : -k
end

# u-extent of a pcurve arc over [t0,t1].
function _brep_pc_urange(pc,t0,t1)
    hasproperty(pc,:neg2d) &&
        return _brep_pc_urange(pc.neg2d[1],-t1,-t0)
    lo,hi=minmax(t0,t1)
    if hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        return minmax(o[1]+d[1]*t0,o[1]+d[1]*t1)
    elseif hasproperty(pc,:circ2d)
        c,x,r=pc.circ2d
        umin,umax=Inf,-Inf
        for t in (t0,t1)
            u=_brep_pc_eval(pc,t)[1]
            umin=min(umin,u);umax=max(umax,u)
        end
        α=atan(x[2],x[1])
        for (g,s) in ((0.0,r),(π,-r))   # u extremum where t+α≡g
            t=mod(g-α,_OCC_TWO_PI)
            for k in -3:3
                tk=t+k*_OCC_TWO_PI
                lo<tk<hi && (umin=min(umin,c[1]+s);umax=max(umax,c[1]+s))
            end
        end
        return umin,umax
    elseif hasproperty(pc,:ellips2d)
        # u(t)=o1+a·x1·cos−b·x2·sin — extrema where du/dt=0
        o,x,a,b=pc.ellips2d
        umin,umax=Inf,-Inf
        for t in (t0,t1)
            u=_brep_pc_eval(pc,t)[1]
            umin=min(umin,u);umax=max(umax,u)
        end
        φ=atan(-b*x[2],a*x[1])          # u=A·cos+B·sin, max at t=atan(B,A)
        for g in (φ,φ+π)
            for k in -3:3
                tk=g+k*_OCC_TWO_PI
                if lo<tk<hi
                    u=_brep_pc_eval(pc,tk)[1]
                    umin=min(umin,u);umax=max(umax,u)
                end
            end
        end
        return umin,umax
    end
    # generic — du/dt=0 roots on the curve's own knot grid are the exact
    # extrema candidates; endpoints close the bracket
    umin,umax=Inf,-Inf
    for t in (t0,t1)
        u=_brep_pc_eval(pc,t)[1]
        umin=min(umin,u);umax=max(umax,u)
    end
    for t in _brep_spl_linear_roots(t->_brep_pc_tangent(pc,t)[1],pc,1,
                                    1.0,0.0,0.0,lo,hi,1e-9;tangents=false)
        u=_brep_pc_eval(pc,t)[1]
        umin=min(umin,u);umax=max(umax,u)
    end
    return umin,umax
end

# v-extent of a pcurve arc over [t0,t1] — the generic mirror of
# `_brep_pc_urange` (endpoints + dv/dt=0 roots on the knot grid).
function _brep_pc_vrange(pc,t0,t1)
    hasproperty(pc,:neg2d) &&
        return _brep_pc_vrange(pc.neg2d[1],-t1,-t0)
    lo,hi=minmax(t0,t1)
    vmin,vmax=Inf,-Inf
    for t in (t0,t1)
        v=_brep_pc_eval(pc,t)[2]
        vmin=min(vmin,v);vmax=max(vmax,v)
    end
    for t in _brep_spl_linear_roots(t->_brep_pc_tangent(pc,t)[2],pc,1,
                                    0.0,1.0,0.0,lo,hi,1e-9;tangents=false)
        v=_brep_pc_eval(pc,t)[2]
        vmin=min(vmin,v);vmax=max(vmax,v)
    end
    return vmin,vmax
end

# Split a pcurve segment at u=u_seam0+k·period crossings (periodic cut-domain
# seam). Returns (t_ranges) covering [t0,t1] with no interior seam crossing.
function _brep_pc_split_at_useam(pc,t0,t1,u_seam0,period,tol)
    if hasproperty(pc,:neg2d)
        inner=_brep_pc_split_at_useam(
            pc.neg2d[1],-t1,-t0,u_seam0,period,tol)
        return Tuple{Float64,Float64}[(-b,-a) for (a,b) in reverse(inner)]
    end
    cuts=Float64[]
    if hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        if abs(d[1])>tol
            ua=o[1]+d[1]*t0;ub=o[1]+d[1]*t1
            kmin=ceil(Int,(min(ua,ub)-u_seam0)/period)-1
            kmax=floor(Int,(max(ua,ub)-u_seam0)/period)+1
            for k in kmin:kmax
                t=(u_seam0+k*period-o[1])/d[1]
                (t>t0+tol && t<t1-tol) && push!(cuts,t)
            end
        end
    elseif hasproperty(pc,:circ2d) || hasproperty(pc,:ellips2d)
        # u(t)=A·cos+B·sin+C=u_seam0+k·period for both conic kinds
        if hasproperty(pc,:circ2d)
            c,x,r=pc.circ2d
            A=r*x[1];B=-r*x[2];C=c[1]
        else
            o,x,a,b=pc.ellips2d
            A=a*x[1];B=-b*x[2];C=o[1]
        end
        amp=hypot(A,B)
        amp<tol && return [(t0,t1)]
        φ=atan(B,A)
        lo,hi=minmax(t0,t1)
        kmin=floor(Int,(C-amp-u_seam0)/period)-1
        kmax=ceil(Int,(C+amp-u_seam0)/period)+1
        for k in kmin:kmax
            du=(u_seam0+k*period-C)/amp
            abs(du)<=1.0 || continue
            δ=acos(clamp(du,-1.0,1.0))
            for γ in (φ-δ,φ+δ)
                for j in -2:2
                    tk=γ+j*_OCC_TWO_PI
                    (tk>t0+tol && tk<t1-tol) && push!(cuts,tk)
                end
            end
        end
    else
        # generic records — u(t)=u_seam0+k·period roots on the knot grid
        umin,umax=_brep_pc_urange(pc,t0,t1)
        kmin=ceil(Int,(umin-u_seam0)/period)-1
        kmax=floor(Int,(umax-u_seam0)/period)+1
        lo,hi=minmax(t0,t1)
        for k in kmin:kmax
            append!(cuts,_brep_spl_linear_roots(
                t->_brep_pc_eval(pc,t)[1]-u_seam0-k*period,pc,0,
                1.0,0.0,-(u_seam0+k*period),lo,hi,tol;tangents=false))
        end
        filter!(t->t>t0+tol && t<t1-tol,cuts)
    end
    sort!(cuts)
    unique!(cuts)
    out=Tuple{Float64,Float64}[]
    a=t0
    for t in cuts
        push!(out,(a,t));a=t
    end
    push!(out,(a,t1))
    return out
end

# Directed half-edge traversal. `arcs` is a Vector of NamedTuples
# (a,b,pc,t0,t1,key,eidx). Returns cycles: each a Vector of (arc_idx,fwd).
function _brep_uv_arrange(arcs,nnodes::Int,tol,caller)
    n=length(arcs)
    used=falses(n,2)
    adj=[Tuple{Int,Bool}[] for _ in 1:nnodes]
    for (i,ar) in enumerate(arcs)
        push!(adj[ar.a],(i,true))
        push!(adj[ar.b],(i,false))
    end
    cycles=Vector{Tuple{Int,Bool}}[]
    for i0 in 1:n, fwd0 in (true,false)
        used[i0,fwd0 ? 1 : 2] && continue
        cycle=Tuple{Int,Bool}[]
        cur=i0;fwd=fwd0
        closed=false
        steps=0
        while true
            steps+=1
            steps>4n+8 && throw(ErrorException(
                "$caller: face wiring traversal did not terminate"))
            used[cur,fwd ? 1 : 2]=true
            push!(cycle,(cur,fwd))
            ar=arcs[cur]
            node=fwd ? ar.b : ar.a
            tin=_brep_arc_arr_tangent(ar,fwd)   # travel direction INTO node
            rev=(-tin[1],-tin[2])
            angrev=atan(rev[2],rev[1])
            best=0;bestfwd=true;bestang=Inf;bestk=NaN
            krev=NaN               # curvature of the reversed arrival, lazily
            for (j,departs_a) in adj[node]
                jfwd=departs_a
                if j==i0 && jfwd==fwd0
                    # closing candidate allowed
                else
                    used[j,jfwd ? 1 : 2] && continue
                end
                tdep=_brep_arc_dep_tangent(arcs[j],jfwd)
                angdep=atan(tdep[2],tdep[1])
                # smallest clockwise turn from reversed-arrival
                da=mod(angrev-angdep,_OCC_TWO_PI)
                kj=NaN
                if da<tol || da>_OCC_TWO_PI-tol
                    # Leaving along the arrival line: the curvatures decide
                    # whether the arc turns just clockwise of the way back
                    # (the first turn of all), just counterclockwise of it
                    # (the last), or runs straight back — the last resort.
                    # Taking every such arc as straight back walked a box
                    # face around a cylinder inscribed in it and left the
                    # disk as a hole touching the outer wire.
                    isnan(krev) && (krev=_brep_arc_dep_curvature(ar,!fwd))
                    kj=_brep_arc_dep_curvature(arcs[j],jfwd)
                    dk=krev-kj
                    ktol=1e-9*max(1.0,abs(krev),abs(kj))
                    da=dk>ktol ? 0.0 :
                       dk<-ktol ? _OCC_TWO_PI : _OCC_TWO_PI+1.0
                end
                if best==0 || da<bestang-tol
                    bestang=da;best=j;bestfwd=jfwd;bestk=kj
                elseif abs(da-bestang)<=tol
                    # two arcs leave along one direction: the one curving
                    # more to the left is met first clockwise from the
                    # way back
                    isnan(kj) && (kj=_brep_arc_dep_curvature(arcs[j],jfwd))
                    isnan(bestk) &&
                        (bestk=_brep_arc_dep_curvature(arcs[best],bestfwd))
                    if kj>bestk+1e-9*max(1.0,abs(kj),abs(bestk))
                        bestang=min(da,bestang);best=j;bestfwd=jfwd;bestk=kj
                    end
                end
            end
            if best==0
                break
            elseif best==i0 && bestfwd==fwd0
                closed=true
                break
            end
            cur=best;fwd=bestfwd
        end
        closed || throw(ErrorException(
            "$caller: face wiring traversal hit a dead end"))
        push!(cycles,cycle)
    end
    return cycles
end

# Signed uv area of a cycle (∮u dv − v du)/2 via Green's theorem on arcs.
function _brep_cycle_area(arcs,cycle)
    total=0.0
    for (i,fwd) in cycle
        ar=arcs[i]
        ta,tb=fwd ? (ar.t0,ar.t1) : (ar.t1,ar.t0)
        total+=_brep_pc_arc_area(ar.pc,ta,tb)
    end
    return total
end

# A rebuilt face in OpenCASCADE's orientation. General Fuse keeps a split
# face's orientation on its surface: its outer wire winds in uv the way the
# source face's outer wire does. The traced regions wind one fixed way, so
# a face whose source winds the other way (every face of an OpenCASCADE box
# whose plane normal is the inward one) is stored reversed: the cycle runs
# backwards from the same first arc. Gmsh 4.15.2 then lists the bottom slab
# of a box as `-21,23,22,16` where the traced region gives `21,-16,-22,-23`.
# Returns the spec and whether it was reversed (its shell uses flip).
function _brep_spec_natural(spec,src,edges)
    (src===nothing || isempty(spec.wires) || isempty(src.wires)) &&
        return spec,false
    sa=0.0
    for (e,sgn,pc) in src.wires[1]
        ed=edges[e]
        sa+=_brep_pc_arc_area(pc,sgn>0 ? ed.t0 : ed.t1,sgn>0 ? ed.t1 : ed.t0)
    end
    best=0.0
    for w in spec.wires
        a=0.0
        for ar in w
            a+=_brep_pc_arc_area(ar.pc,ar.fwd ? ar.t0 : ar.t1,
                                 ar.fwd ? ar.t1 : ar.t0)
        end
        abs(a)>abs(best) && (best=a)
    end
    (sa==0.0 || best==0.0 || (sa>0)==(best>0)) && return spec,false
    wires=map(spec.wires) do w
        r=[merge(ar,(fwd=!ar.fwd,)) for ar in Iterators.reverse(w)]
        vcat(r[end:end],r[1:end-1])
    end
    return merge(spec,(wires=wires,)),true
end

# The order in which OpenCASCADE meets the faces that build operand `i`'s
# split solids: its own faces (each one's pieces in turn), then the faces of
# other operands inside it, walked breadth-first from the first one over
# shared edges, each face's edges in stored order (its chain's first edge,
# then the rest backwards). A split solid's shell starts at its first face
# in this order: the common piece of two overlapping boxes starts at the
# first box's z=1 piece, reached from its x=0 face through the z=1 face.
# Returns face index => rank.
function _brep_block_rank(kept,wires,i::Int)
    # own faces in order, a coincident wall owned by a lower operand where
    # this operand's own face was (`also`)
    own=Tuple{Float64,Int}[]
    for (fi,spec) in enumerate(kept)
        if get(spec,:oi,0)==i
            push!(own,(Float64(fi),fi))
        else
            for (j,p) in get(spec,:also,())
                j==i && (push!(own,(Float64(p),fi));break)
            end
        end
    end
    sort!(own)
    L=Int[]
    for (_,fi) in own
        fi in L || push!(L,fi)
    end
    bit=_brep_bit(i)
    for (fi,spec) in enumerate(kept)
        fi in L && continue
        any(u->(u[1]&bit)!=0,spec.uses) && push!(L,fi)
    end
    adj=Dict{Any,Vector{Int}}()
    for fi in L, w in wires[fi], ar in w
        v=get!(Vector{Int},adj,ar.key)
        fi in v || push!(v,fi)
    end
    rank=Dict{Int,Int}()
    queue=Int[]
    for s in L
        haskey(rank,s) && continue
        rank[s]=length(rank)+1;push!(queue,s)
        while !isempty(queue)
            fi=popfirst!(queue)
            for w in wires[fi], k in Iterators.flatten((1:min(1,length(w)),
                                                       length(w):-1:2))
                for fj in adj[w[k].key]
                    haskey(rank,fj) && continue
                    rank[fj]=length(rank)+1;push!(queue,fj)
                end
            end
        end
    end
    return rank
end

# The face order of a shell OpenCASCADE builds anew. Its shell splitter
# (BOPAlgo_ShellSplitter) grows a shell breadth-first from its first face,
# taking each face's neighbours in the stored order of its edges (the
# chain's first edge, then the rest backwards). Measured against Gmsh 4.15.2
# (`getBoundary(combined=false)` of fragmented slabs, cut, fused and
# fragmented boxes). Faces the walk does not reach keep their order after it.
function _brep_shell_bfs(cf::Vector{Int},wires,edge_key=ar->ar.key)
    n=length(cf)
    n<=2 && return cf
    at=Dict{Any,Vector{Int}}()
    for (k,fi) in enumerate(cf), w in wires[fi], ar in w
        v=get!(Vector{Int},at,edge_key(ar))
        k in v || push!(v,k)
    end
    seen=falses(n)
    order=Int[]
    sizehint!(order,n)
    for s in 1:n
        seen[s] && continue
        seen[s]=true;push!(order,s)
        i=length(order)
        while i<=length(order)
            k=order[i];i+=1
            for w in wires[cf[k]], j in Iterators.flatten((1:min(1,length(w)),
                                                          length(w):-1:2))
                for q in at[edge_key(w[j])]
                    seen[q] && continue
                    seen[q]=true;push!(order,q)
                end
            end
        end
    end
    return cf[order]
end

# The shell splitter visits the original faces before the cut discards
# material. If the first face disappears, start on its first surviving
# neighbour in that walk. Scanning only the output faces can pick the
# opposite end of a solid before any of the newly shortened side faces.
function _brep_cut_shell_seed(cf,kept,rep)
    faces=rep.faces
    isempty(faces) && return 0
    any(fi->kept[fi].stag==first(faces).stag,cf) && return 0
    first_use=Dict{Int,Int}()
    for (k,fi) in enumerate(cf)
        get!(first_use,kept[fi].stag,k)
    end
    for i in _brep_shell_bfs(collect(eachindex(faces)),[f.wires for f in faces],first)
        seed=get(first_use,faces[i].stag,0)
        seed!=0 && return seed
    end
    return 0
end

# The faces of one result shell in OpenCASCADE's order. A solid the
# operation splits (or that holds another operand's faces) is rebuilt by
# its shell splitter: breadth-first from its first face in its owner's
# block order (`_brep_block_rank`). A solid whose faces were only split or
# replaced keeps its source face order, each face's pieces in turn and a
# coincident wall owned by a lower operand where its own face was (Gmsh
# 4.15.2's compsolid.geo: two boxes touching on part of a face).
function _brep_shell_faces(cf::Vector{Int},kept,wires,own::Int,draft::Bool,
                           rank,seed::Int=0)
    if draft
        key(fi)=begin
            s=kept[fi]
            get(s,:oi,0)==own && return Float64(fi)
            for (i,p) in get(s,:also,())
                i==own && return Float64(p)
            end
            return Inf
        end
        return sort(cf;by=key)
    end
    k=seed==0 ? argmin([get(rank,fi,typemax(Int)) for fi in cf]) : seed
    k==1 || (cf=vcat(cf[k:k],cf[1:k-1],cf[k+1:end]))
    return _brep_shell_bfs(cf,wires)
end

# Whether a piece of operand `own` is that operand's draft solid: its only
# piece, with no face of another operand inside it (only coincident walls
# that stand in for its own faces).
function _brep_piece_draft(comps,kept,own::Int,npieces_of_own::Int)
    npieces_of_own==1 || return false
    for cf in comps, fi in cf
        s=kept[fi]
        get(s,:oi,0)==own && continue
        any(t->t[1]==own,get(s,:also,())) || return false
    end
    return true
end

# Where OpenCASCADE starts the outer wire of a rebuilt face (the first edge
# Gmsh lists). Its source wire is stored as the chain's first edge, then the
# rest backwards. A face cut by another shape (its wire holds an arc that
# lies on no source edge) starts at the first piece of the first split
# source edge in that stored order; whole source edges are passed over.
# Otherwise its source edges keep their order and the first one starts it.
# Measured against Gmsh 4.15.2 on boxes cut by boxes and by walls.
function _brep_spec_start(spec,src,edges,ctags;alias::Bool=false)
    use_alias=alias
    (src===nothing || isempty(spec.wires) || isempty(src.wires)) && return spec
    # the face builder's path walk fixed where the outer wire starts
    # (`_brep_path_order`)
    pf=get(spec,:pfirst,nothing)
    if pf!==nothing
        w=spec.wires[1]
        k=findfirst(ar->ar.key==pf[1] && ar.fwd==pf[2],w)
        k===nothing && (k=findfirst(ar->ar.key==pf[1],w))
        if k!==nothing
            k==1 && return spec
            wires=copy(spec.wires)
            wires[1]=vcat(w[k:end],w[1:k-1])
            return merge(spec,(wires=wires,))
        end
    end
    sw=src.wires[1]
    n=length(sw)
    spos=Dict{Int,Tuple{Int,Int,Float64,Float64}}()   # ctag -> (stored, sgn, t0, t1)
    for (k,(e,sgn,_)) in enumerate(sw)
        ed=edges[e]
        spos[ctags[e]]=(k==1 ? 1 : n+2-k,sgn,min(ed.t0,ed.t1),max(ed.t0,ed.t1))
    end
    outer=1;best=-1.0
    for (wi,w) in enumerate(spec.wires)
        a=0.0
        for ar in w
            a+=_brep_pc_arc_area(ar.pc,ar.fwd ? ar.t0 : ar.t1,
                                 ar.fwd ? ar.t1 : ar.t0)
        end
        abs(a)>best && (best=abs(a);outer=wi)
    end
    w=spec.wires[outer]
    foreign=false
    cands=Tuple{Bool,Int,Float64,Int}[]   # (whole, stored pos, param, arc)
    alias=use_alias ? _brep_src_alias(spec,src,edges,ctags) : Dict{Any,Int}()
    for (k,ar) in enumerate(w)
        key=ar.key
        pos=key isa Tuple && length(key)>=4 && key[1]===:e ?
            get(spos,key[2],nothing) : nothing
        if pos===nothing && haskey(alias,key)
            # another operand's coincident copy of a whole source edge
            si,_,_,_=spos[alias[key]]
            push!(cands,(true,si,0.0,k))
            continue
        end
        if pos===nothing
            foreign=true;continue
        end
        si,sgn,t0,t1=pos
        lo,hi=minmax(key[3],key[4])
        tol=1e-9*max(1.0,abs(t0),abs(t1))
        whole=abs(lo-t0)<=tol && abs(hi-t1)<=tol
        push!(cands,(whole,si,sgn>0 ? lo : -hi,k))
    end
    isempty(cands) && return spec
    rank(c)=foreign ? (c[1],c[2],c[3]) : (false,c[2],c[3])
    k=cands[argmin([rank(c) for c in cands])][4]
    k==1 && return spec
    wires=copy(spec.wires)
    wires[outer]=vcat(w[k:end],w[1:k-1])
    return merge(spec,(wires=wires,))
end

# The stored edge order of a face OpenCASCADE's face builder
# (BOPAlgo_BuilderFace) rebuilds because a section or internal edge lies on
# it, when its outer wire is a regular block (every vertex on two of its
# edges, no other edge touching it). The wire splitter then stores the block
# as it collected it (BOPAlgo_WireSplitter::MakeConnexityBlocks): from the
# first stored vertex of the first input edge, level by level, each
# vertex's edges in input order. The input is the source face's edges in
# stored order (the listing's first edge, then the rest backwards), each
# split edge's pieces by parameter. An edge kept whole from a box stores its
# end vertex first (BRepPrim: Gmsh 4.15.2 numbers a box's point (0,0,1)
# before (0,0,0)); an edge the operation made (a piece, or a block of two
# operands' coincident edges) stores its start first. The face's listing
# starts at the first stored edge. Measured against Gmsh 4.15.2 on a box
# with a sheet crossing its x = 0 face (it lists x0 y0 z1 z0 y1 x1) and two
# boxes with a sheet crossing their shared wall (box 2: x0 y0 z0 z1 y1 x1).
# `spos[ctag]` is the source edge's stored position, `endfirst(key)` the
# vertex rule; returns the outer wire's arc indices in stored order, or
# `nothing` when the face is not such a block.
function _brep_regular_store(spec,spos::Dict{Int,Int},endfirst,tol,
                             alias::Dict{Any,Int})
    isempty(spec.wires) && return nothing
    w=spec.wires[1]
    n=length(w)
    n<2 && return nothing
    srcpos(key)=haskey(spos,key[2]) ? spos[key[2]] : spos[alias[key]]
    for ar in w
        key=ar.key
        (key isa Tuple && length(key)>=4 && key[1]===:e &&
         (haskey(spos,key[2]) || haskey(alias,key))) || return nothing
    end
    # rebuilt by the face builder: an internal edge, or a section edge
    rebuilt=!isempty(get(spec,:emb,()))
    for wi in 2:length(spec.wires), ar in spec.wires[wi]
        ar.key isa Tuple && ar.key[1]===:e || (rebuilt=true)
    end
    rebuilt || return nothing
    # the block's vertices: each arc's ends at its edge parameters
    pt=NTuple{3,Float64}[]
    function vid(q)
        for (i,p) in enumerate(pt)
            _b3dist(p,q)<=tol && return i
        end
        push!(pt,q);return length(pt)
    end
    sv=Vector{NTuple{2,Int}}(undef,n)
    for k in 1:n
        ar=w[k]
        ta,tb=minmax(ar.key[3],ar.key[4])
        lo=vid(_brep_curve_eval(ar.crv,ta));hi=vid(_brep_curve_eval(ar.crv,tb))
        lo==hi && return nothing
        sv[k]=endfirst(ar.key) ? (hi,lo) : (lo,hi)
    end
    nv=length(pt)
    nv==n || return nothing
    # no other edge of the face may meet the outer block
    for wi in 2:length(spec.wires), ar in spec.wires[wi]
        for t in (ar.t0,ar.t1)
            q=_brep_curve_eval(ar.crv,t)
            any(p->_b3dist(p,q)<=tol,pt) && return nothing
        end
    end
    # an internal edge dangling from the wire does not count: the face
    # builder sets aside edges with a free vertex before splitting the
    # wires (BOPAlgo_BuilderFace::PerformShapesToAvoid) and adds them back
    # as internal edges
    input=sortperm([(srcpos(w[k].key),min(w[k].key[3],w[k].key[4]))
                    for k in 1:n])
    out=_brep_level_blocks(sv,input,nv)
    length(out)==n || return nothing
    return out
end

# OpenCASCADE's wire splitter collects a face's edges into blocks
# (BOPAlgo_WireSplitter::MakeConnexityBlocks): from each not yet reached
# vertex in the order the input edges first store them, level by level, each
# vertex's edges in input order. `sv[k]` are edge k's stored vertices (of
# `nv`), `input` the edge input order; returns the edges in block order.
function _brep_level_blocks(sv::Vector{NTuple{2,Int}},input::Vector{Int},
                            nv::Int)
    vorder=Int[]
    ve=[Int[] for _ in 1:nv]
    for k in input, v in sv[k]
        isempty(ve[v]) && push!(vorder,v)
        k in ve[v] || push!(ve[v],k)
    end
    out=Int[]
    vseen=falses(nv);eseen=falses(length(sv))
    level=Int[];nxt=Int[]
    for v0 in vorder
        vseen[v0] && continue
        vseen[v0]=true
        empty!(level);push!(level,v0)
        while !isempty(level)
            empty!(nxt)
            for v in level, k in ve[v]
                eseen[k] && continue
                eseen[k]=true;push!(out,k)
                for u in sv[k]
                    vseen[u] || (vseen[u]=true;push!(nxt,u))
                end
            end
            level,nxt=nxt,level
        end
    end
    return out
end

# Arcs of a result face that are another operand's coincident copy of one
# of its source face's whole edges (a wall two boxes share keeps the lower
# box's edge keys): arc key => source curve tag.
function _brep_src_alias(spec,src,edges,ctags)
    alias=Dict{Any,Int}()
    (src===nothing || isempty(src.wires)) && return alias
    own=Set{Int}()
    for sw in src.wires, (e,_,_) in sw
        push!(own,ctags[e])
    end
    for w in spec.wires, ar in w
        key=ar.key
        (key isa Tuple && length(key)>=4 && key[1]===:e &&
         !(key[2] in own)) || continue
        p=_brep_curve_eval(ar.crv,key[3]);q=_brep_curve_eval(ar.crv,key[4])
        for sw in src.wires, (e,_,_) in sw
            ed=edges[e]
            a=_brep_curve_eval(ed.curve,ed.t0);b=_brep_curve_eval(ed.curve,ed.t1)
            if (_b3dist(p,a)<=_BREP_TOL && _b3dist(q,b)<=_BREP_TOL) ||
               (_b3dist(p,b)<=_BREP_TOL && _b3dist(q,a)<=_BREP_TOL)
                alias[key]=ctags[e]
                break
            end
        end
    end
    return alias
end

# A hole wire's signed curve list in the model's convention: the negated
# reversal of its traversal (it then winds like the outer wire).
function _brep_hole_loop(ids::Vector{Int})
    out=Vector{Int}(undef,length(ids))
    n=length(ids)
    for k in 1:n
        out[k]=-ids[n+1-k]
    end
    return out
end

# Green's theorem contribution of one pcurve arc over [ta,tb] (signed by
# direction of evaluation): ∫(u·v' − v·u')/2 dt.
function _brep_pc_arc_area(pc,ta,tb)
    # ∫(u v'−v u')dt with u(t)=inner(−t): substituting s=−t yields
    # −∫[−tb,−ta] G(s)ds — the mirrored traversal flips the sign.
    hasproperty(pc,:neg2d) &&
        return -_brep_pc_arc_area(pc.neg2d[1],-tb,-ta)
    if hasproperty(pc,:lin2d)
        u0,v0=_brep_pc_eval(pc,ta)
        u1,v1=_brep_pc_eval(pc,tb)
        return (u0*v1-u1*v0)/2
    elseif hasproperty(pc,:circ2d)
        c,x,r=pc.circ2d
        # u = c1 + r(cos t·x1 − sin t·x2), v = c2 + r(cos t·x2 + sin t·x1)
        # (Y = rot90(X)). u v'−v u' = r² + r·[cos t·(c1x1+c2x2) + sin t·(c2x1−c1x2)]
        # — the concentric term is constant; the off-centre term integrates the
        # frame components against ds = sin tb−sin ta, dc = cos tb−cos ta.
        s0,co0=_gm_sincos(ta);s1,co1=_gm_sincos(tb)
        dc=co1-co0;ds=s1-s0
        return (r*r*(tb-ta) +
                r*(c[1]*(x[1]*ds + x[2]*dc) + c[2]*(x[2]*ds - x[1]*dc)))/2
    elseif hasproperty(pc,:ellips2d)
        # u=o1+A cos+B sin, v=o2+C cos+D sin with A=a·x1,B=−b·x2,C=a·x2,
        # D=b·x1 — the concentric term collapses to a·b(x1²+x2²)=a·b.
        o,x,a,b=pc.ellips2d
        A=a*x[1];B=-b*x[2];C=a*x[2];D=b*x[1]
        s0,co0=_gm_sincos(ta);s1,co1=_gm_sincos(tb)
        dc=co1-co0;ds=s1-s0
        return (a*b*(tb-ta) + o[1]*(C*dc+D*ds) - o[2]*(A*dc+B*ds))/2
    end
    # generic records — 5-point Gauss–Legendre over each knot span
    gn=(-0.9061798459386640,-0.5384693101056831,0.0,
         0.5384693101056831,0.9061798459386640)
    gw=(0.2369268850561891,0.4786286704993665,0.5688888888888889,
        0.4786286704993665,0.2369268850561891)
    sgn=ta<=tb ? 1.0 : -1.0
    breaks=_brep_pc_grid(pc,min(ta,tb),max(ta,tb);subs=1)
    total=0.0
    for i in 1:length(breaks)-1
        x0,x1=breaks[i],breaks[i+1]
        h=(x1-x0)/2
        h<=0 && continue
        m=(x0+x1)/2;s=0.0
        for j in 1:5
            t=m+h*gn[j]
            uv=_brep_pc_eval(pc,t);d=_brep_pc_tangent(pc,t)
            s+=gw[j]*(uv[1]*d[2]-uv[2]*d[1])
        end
        total+=h*s
    end
    return sgn*total/2
end

# Point-in-cycle test (even-odd) for arc lists.
function _brep_cycle_inside(arcs,cycle,uv,tol)
    crossings=0
    for (i,fwd) in cycle
        ar=arcs[i]
        t0,t1=fwd ? (ar.t0,ar.t1) : (ar.t1,ar.t0)
        crossings+=_brep_pc_ray_crossings(ar.pc,t0,t1,uv[1],uv[2],tol)
    end
    return isodd(crossings)
end

# Interior (bounded-side) sample point of a single traversal cycle: midpoint
# of its longest arc nudged left of travel for positive-area (CCW) cycles,
# right for negative ones.
function _brep_cycle_sample(arcs,cycle,area,tol,caller)
    order=sortperm([abs(arcs[i].t1-arcs[i].t0) for (i,f) in cycle],rev=true)
    for oi in order
        i,fwd=cycle[oi]
        ar=arcs[i]
        tm=(ar.t0+ar.t1)/2
        uv=_brep_pc_eval(ar.pc,tm)
        d=_brep_pc_tangent(ar.pc,tm)
        fwd || (d=(.-d))
        l=sqrt(d[1]*d[1]+d[2]*d[2])
        l<eps() && continue
        s=area>0 ? 1.0 : -1.0
        left=(s*-d[2]/l,s*d[1]/l)
        # Classify the face immediately adjacent to the wire. An absolute
        # 1e-3 step can cross into a nested wire and assign a hole to its
        # own reverse traversal. Start near this arc, clear of the ray
        # tolerance and coordinate roundoff, then try larger displacements
        # when the near-edge parity test is ambiguous.
        step=max(8tol,16eps(max(abs(uv[1]),abs(uv[2]))))
        span=l*abs(ar.t1-ar.t0)
        for scale in (step,step*4,1e-5*span,1e-4*span,1e-3*span,1e-2*span)
            cand=(uv[1]+left[1]*scale,uv[2]+left[2]*scale)
            ins=_brep_cycle_inside(arcs,cycle,cand,tol)
            ins && return cand
        end
    end
    throw(ErrorException(
        "$caller: could not sample a Boolean wiring region"))
end

# Group traversal cycles into face regions. Each bounded partition region is
# a positive-area (CCW) cycle; the complement boundary is negative. A negative
# cycle h is a hole of the region that contains the region h encloses: the
# smallest positive cycle d containing h's interior sample, then the smallest
# positive cycle strictly containing d's sample is h's region. Negative cycles
# with no such parent (complement boundaries) are discarded.
function _brep_group_cycles(arcs,cycles,edges,f,tol,caller)
    areas=[_brep_cycle_area(arcs,cy) for cy in cycles]
    samples=Tuple{Float64,Float64}[]
    in_domain=Bool[]
    for (i,a) in enumerate(areas)
        # Compare UV area with a squared coordinate tolerance.
        if abs(a)<tol^2
            throw(ErrorException(
                "$caller: degenerate zero-area wire in Boolean face split"))
        end
        s=_brep_cycle_sample(arcs,cycles[i],a,tol,caller)
        push!(samples,s)
        push!(in_domain,_brep_uv_in_face(edges,f,s,tol))
    end
    pos=[i for i in eachindex(cycles) if areas[i]>0]
    neg=[i for i in eachindex(cycles) if areas[i]<0]
    # smallest positive cycle (by |area|) containing uv, excluding `excl`
    smallest_containing(uv,excl)=begin
        best=0;ba=Inf
        for p in pos
            p==excl && continue
            abs(areas[p])<ba || continue
            _brep_cycle_inside(arcs,cycles[p],uv,tol) || continue
            best=p;ba=abs(areas[p])
        end
        best
    end
    regions=Vector{Int}[]
    for c in pos
        in_domain[c] || continue
        wires=[c]
        for h in neg
            d=smallest_containing(samples[h],0)
            d==0 && continue              # h bounds no region → complement
            parent=smallest_containing(samples[d],d)
            parent==c && push!(wires,h)
        end
        push!(regions,wires)
    end
    return regions,areas
end

# ── solid classification ────────────────────────────────────────────────────
#
# Point-in-solid by ray parity: intersect a ray from P with every face
# surface, keep hits whose uv lands inside the trimmed face, count. Ambiguous
# (grazing/boundary) directions fall through to the next candidate.

# u-coordinate of a face wire's period image center — the mean of its
# arc midpoints' u. Union-merged faces on periodic carriers live on an
# unwrapped chart (u off the canonical [0,2π) window), so containment
# tests must first re-center the probe uv onto the wire's period image.
function _brep_face_wire_ucenter(solid,face)
    s=0.0;n=0
    for wire in face.wires,(eidx,_,pc) in wire
        e=solid.edges[eidx]
        e.curve.kind===:degenerate && continue
        s+=_brep_pc_eval(pc,(e.t0+e.t1)/2)[1];n+=1
    end
    n==0 && return 0.0
    return s/n
end

# Ray parameters where a ray pierces a tensor patch (untrimmed). The ray is
# clipped to the box of the patch's control points (positive weights keep
# the patch inside it) and handed to the edge piercing. Without it a ray
# met no free-form face at all, and every containment query on a solid of
# STEP patches counted only its plane faces.
function _brep_ray_tensor(sg,P,D,tol)
    s=sg.patch.surface
    all(>(0.0),s.weights) || return Float64[]
    smin=(Inf,Inf,Inf);smax=(-Inf,-Inf,-Inf)
    for c in s.controls
        smin=min.(smin,c);smax=max.(smax,c)
    end
    ext=max(smax[1]-smin[1],smax[2]-smin[2],smax[3]-smin[3],1.0)
    pad=1e-6*ext
    t0=0.0;t1=Inf
    for k in 1:3
        lo=smin[k]-pad;hi=smax[k]+pad
        if abs(D[k])<=eps(Float64)
            (P[k]<lo || P[k]>hi) && return Float64[]
        else
            a=(lo-P[k])/D[k];b=(hi-P[k])/D[k]
            a>b && ((a,b)=(b,a))
            t0=max(t0,a);t1=min(t1,b)
        end
    end
    (isfinite(t1) && t1>t0) || return Float64[]
    return _brep_edge_pierce_tensor(sg,(kind=:line,o=P,d=D),t0,t1,tol)
end

function _brep_ray_face_hits(solid,face,P,D,tol)
    sg=face.sg
    params=sg.occ===:tensor_bspline || sg.occ===:tensor_bezier ?
        _brep_ray_tensor(sg,P,D,tol) : _brep_line_surface(sg,(o=P,d=D))
    count=0;ambiguous=false
    uper=_brep_uperiod(sg);vper=_brep_vperiod(sg)
    # the hit is wrapped into the face's own cut domain, which starts at
    # the leftmost u of its wire. Centring it on the mean u of the wire
    # moved hits on a face spanning the whole period (a sphere less one
    # octant) a period outside it.
    ulo=uper>0 ? _brep_face_ubase(solid.edges,face) : 0.0
    vlo=vper>0 ? _brep_face_vbase(solid.edges,face) : 0.0
    for t in params
        t<=tol && continue
        p=_b3add(P,_b3mul(D,t))
        uv=_brep_surface_uv(sg,p)
        (uper>0 || vper>0) && (uv=_brep_wrap_uv(uv,ulo,uper,vlo,vper))
        # inside the trimmed face?
        inside=_brep_uv_in_face(solid.edges,face,uv,tol)
        # near a wire boundary → ambiguous direction
        near=false
        for wire in face.wires,(eidx,sign,pc) in wire
            e=solid.edges[eidx]
            e.curve.kind===:degenerate && continue
            # coarse proximity: evaluate edge midpoint? use cheap endpoint
            # distance + interval projection for lin2d only
            if _brep_pc_near(pc,e.t0,e.t1,uv,20tol)
                near=true;break
            end
        end
        near && (ambiguous=true)
        inside && (count+=1)
    end
    return count,ambiguous
end

# Cheap uv proximity of a point to a pcurve arc (endpoint + line distance).
function _brep_pc_near(pc,t0,t1,uv,tol)
    hasproperty(pc,:neg2d) &&
        return _brep_pc_near(pc.neg2d[1],-t1,-t0,uv,tol)
    if hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        n2=d[1]*d[1]+d[2]*d[2]
        n2<tol*tol && begin
            return abs(uv[1]-o[1])<tol && abs(uv[2]-o[2])<tol
        end
        s=((uv[1]-o[1])*d[1]+(uv[2]-o[2])*d[2])/n2
        s=clamp(s,min(t0,t1),max(t0,t1))
        dx=uv[1]-(o[1]+s*d[1]);dy=uv[2]-(o[2]+s*d[2])
        return dx*dx+dy*dy<tol*tol
    elseif hasproperty(pc,:circ2d) || hasproperty(pc,:ellips2d)
        # coarse radial band (absolute — the level is signed inside the
        # conic's disk), then the exact angular range check
        lvl=_brep_pc_level(pc)
        abs(lvl(uv))<tol || return false
        return _brep_pc_uv_to_t(pc,uv,tol,min(t0,t1),max(t0,t1))!==nothing
    end
    # generic records — seeded Newton projection gives the closest point;
    # the caller's `tol` is the near band itself (typically ~20·tol)
    s=_brep_pc_project(pc,uv,min(t0,t1),max(t0,t1),tol)
    s===nothing && return false
    p=_brep_pc_eval(pc,s)
    return hypot(p[1]-uv[1],p[2]-uv[2])<tol
end

const _BREP_RAY_DIRS = (
    (0.890120899537191, 0.342847862075555, 0.304948994628101),
    (0.334354466399804, 0.887197286487756, 0.318721580386145),
    (0.312217584669563, 0.301256145227518, 0.900553430549812),
    (0.577350269189626, 0.577350269189626, 0.577350269189626))

function _brep_point_in_solid(solid,P,tol,caller)
    for D in _BREP_RAY_DIRS
        count=0;ambiguous=false
        for face in solid.faces
            c,amb=_brep_ray_face_hits(solid,face,P,D,tol)
            count+=c;ambiguous|=amb
        end
        ambiguous && continue
        return isodd(count)
    end
    throw(ErrorException(
        "$caller: solid containment query is degenerate on all ray directions"))
end
# ── per-face arrangement ────────────────────────────────────────────────────

# shift a pcurve record's u-coordinate by -shift
function _brep_shift_pc(pc,shift)
    hasproperty(pc,:neg2d) &&
        return (neg2d=(_brep_shift_pc(pc.neg2d[1],shift),),)
    if hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        return (lin2d=((o[1]-shift,o[2]),d),)
    elseif hasproperty(pc,:circ2d)
        c,x,r=pc.circ2d
        return (circ2d=((c[1]-shift,c[2]),x,r),)
    elseif hasproperty(pc,:ellips2d)
        o,x,a,b=pc.ellips2d
        return (ellips2d=((o[1]-shift,o[2]),x,a,b),)
    elseif hasproperty(pc,:spl2d)
        knots,p,cps=pc.spl2d
        out=(spl2d=(knots,p,
            NTuple{2,Float64}[(c[1]-shift,c[2]) for c in cps]),)
        if hasproperty(pc,:lvl2d)
            l=pc.lvl2d
            out=merge(out,(lvl2d=(uv->l((uv[1]+shift,uv[2]))),))
        end
        hasproperty(pc,:per2d) && (out=merge(out,(per2d=pc.per2d,)))
        return out
    elseif hasproperty(pc,:tan2d)
        inner,u0,us,vv=pc.tan2d
        return (tan2d=(inner,u0-shift,us,vv),)
    elseif hasproperty(pc,:tan2dv)
        inner,uu,v0,vs=pc.tan2dv
        return (tan2dv=(inner,uu-shift,v0,vs),)
    end
    throw(ArgumentError("_brep_shift_pc: unsupported pcurve record"))
end

# every parameter in (t0,t1) where the pcurve's u crosses a cut-domain seam
# (u = ulo + k·period) for U-periodic surfaces
function _brep_pc_split_all_useams(pc,t0,t1,period,ulo,tol)
    if hasproperty(pc,:neg2d)
        inner=_brep_pc_split_all_useams(
            pc.neg2d[1],-t1,-t0,period,ulo,tol)
        return Tuple{Float64,Float64}[(-b,-a) for (a,b) in reverse(inner)]
    end
    cuts=Float64[]
    if hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        if abs(d[1])>tol
            ua=o[1]+d[1]*t0; ub=o[1]+d[1]*t1
            kmin=ceil(Int,(min(ua,ub)-ulo)/period)-1
            kmax=floor(Int,(max(ua,ub)-ulo)/period)+1
            for k in kmin:kmax
                t=(ulo+k*period-o[1])/d[1]
                (t>t0+tol && t<t1-tol) && push!(cuts,t)
            end
        end
    elseif hasproperty(pc,:circ2d) || hasproperty(pc,:ellips2d)
        if hasproperty(pc,:circ2d)
            c,x,r=pc.circ2d
            A=r*x[1];B=-r*x[2];C=c[1]
        else
            o,x,a,b=pc.ellips2d
            A=a*x[1];B=-b*x[2];C=o[1]
        end
        amp=hypot(A,B)
        amp<tol && return [(t0,t1)]
        φ=atan(B,A)
        kmin=floor(Int,(C-amp-ulo)/period)-1
        kmax=ceil(Int,(C+amp-ulo)/period)+1
        for k in kmin:kmax
            v=(ulo+k*period-C)/amp
            abs(v)<=1.0 || continue
            δ=acos(clamp(v,-1.0,1.0))
            for γ in (φ-δ,φ+δ)
                for j in -2:2
                    tk=γ+j*_OCC_TWO_PI
                    (tk>t0+tol && tk<t1-tol) && push!(cuts,tk)
                end
            end
        end
    else
        # generic records — seam crossings found on the curve's knot grid
        umin,umax=_brep_pc_urange(pc,t0,t1)
        kmin=ceil(Int,(umin-ulo)/period)-1
        kmax=floor(Int,(umax-ulo)/period)+1
        lo,hi=minmax(t0,t1)
        for k in kmin:kmax
            append!(cuts,_brep_spl_linear_roots(
                t->_brep_pc_eval(pc,t)[1]-ulo-k*period,pc,0,
                1.0,0.0,-(ulo+k*period),lo,hi,tol;tangents=false))
        end
        filter!(t->t>t0+tol && t<t1-tol,cuts)
    end
    sort!(cuts)
    unique!(cuts)
    out=Tuple{Float64,Float64}[]
    a=t0
    for t in cuts
        push!(out,(a,t));a=t
    end
    push!(out,(a,t1))
    return out
end

# The second periodic direction (a torus's tube angle) is cut exactly like
# the first: a pcurve with its coordinates exchanged crosses a u seam where
# the original crosses a v seam. Only straight and fitted traces occur on a
# torus chart.
function _brep_pc_swap_uv(pc)
    hasproperty(pc,:neg2d) && return (neg2d=(_brep_pc_swap_uv(pc.neg2d[1]),),)
    if hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        return (lin2d=((o[2],o[1]),(d[2],d[1])),)
    elseif hasproperty(pc,:spl2d)
        knots,p,cps=pc.spl2d
        return (spl2d=(knots,p,NTuple{2,Float64}[(c[2],c[1]) for c in cps]),)
    end
    throw(ArgumentError("_brep_pc_swap_uv: unsupported pcurve record"))
end

_brep_pc_split_all_vseams(pc,t0,t1,period,vlo,tol)=
    _brep_pc_split_all_useams(_brep_pc_swap_uv(pc),t0,t1,period,vlo,tol)

# shift a pcurve record's v-coordinate by -shift
function _brep_shift_pc_v(pc,shift)
    hasproperty(pc,:neg2d) &&
        return (neg2d=(_brep_shift_pc_v(pc.neg2d[1],shift),),)
    if hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        return (lin2d=((o[1],o[2]-shift),d),)
    elseif hasproperty(pc,:spl2d)
        knots,p,cps=pc.spl2d
        out=(spl2d=(knots,p,
            NTuple{2,Float64}[(c[1],c[2]-shift) for c in cps]),)
        if hasproperty(pc,:lvl2d)
            l=pc.lvl2d
            out=merge(out,(lvl2d=(uv->l((uv[1],uv[2]+shift))),))
        end
        hasproperty(pc,:per2d) && (out=merge(out,(per2d=pc.per2d,)))
        return out
    end
    throw(ArgumentError("_brep_shift_pc_v: unsupported pcurve record"))
end

# Parameters in (lo,hi) where a section's trace on `face` crosses one of the
# face's chart seams, in either periodic direction. Each is the end of a
# result edge: a face is never continued across its seam.
function _brep_pc_seam_cuts(edges,face,spc,lo,hi,tol)
    cuts=Float64[]
    uper=_brep_uperiod(face.sg)
    if uper>0
        ulo=_brep_face_ubase(edges,face)
        for p in _brep_pc_split_all_useams(spc,lo,hi,uper,ulo,tol)[2:end]
            push!(cuts,p[1])
        end
    end
    vper=_brep_vperiod(face.sg)
    if vper>0
        vlo=_brep_face_vbase(edges,face)
        for p in _brep_pc_split_all_vseams(spc,lo,hi,vper,vlo,tol)[2:end]
            push!(cuts,p[1])
        end
    end
    return cuts
end

# split [t0,t1] at strictly-interior params (sorted, deduplicated)
function _brep_split_ranges(t0,t1,params,tol)
    uniq=Float64[]
    for p in sort!(collect(params))
        (p>t0+tol && p<t1-tol) || continue
        (isempty(uniq) || p-uniq[end]>tol) && push!(uniq,p)
    end
    out=Tuple{Float64,Float64}[]
    a=t0
    for p in uniq
        push!(out,(a,p));a=p
    end
    push!(out,(a,t1))
    return out
end

# invert a pcurve: parameter t∈[t0,t1] with eval(pc,t)≈uv, or nothing
function _brep_pc_param(pc,uv,t0,t1,tol)
    if hasproperty(pc,:neg2d)
        s=_brep_pc_param(pc.neg2d[1],uv,-t1,-t0,tol)
        return s===nothing ? nothing : -s
    end
    if hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        n2=d[1]*d[1]+d[2]*d[2]
        n2<tol*tol && return nothing
        s=((uv[1]-o[1])*d[1]+(uv[2]-o[2])*d[2])/n2
        e=_brep_pc_eval(pc,s)
        (abs(e[1]-uv[1])<10tol && abs(e[2]-uv[2])<10tol) || return nothing
        (s>=t0-tol && s<=t1+tol) || return nothing
        return s
    elseif hasproperty(pc,:circ2d) || hasproperty(pc,:ellips2d)
        lvl=_brep_pc_level(pc)
        rs=hasproperty(pc,:circ2d) ? pc.circ2d[3] :
           min(pc.ellips2d[3],pc.ellips2d[4])
        # absolute band — the conic level is signed (negative inside)
        abs(lvl(uv))>10tol*max(1.0,rs) && return nothing
        return _brep_pc_uv_to_t(pc,uv,tol,t0,t1)
    end
    # generic records — grid-seeded projection restricted to [t0,t1]
    return _brep_pc_project(pc,uv,min(t0,t1),max(t0,t1),tol)
end

# Build the face's uv arrangement (boundary sub-edges + section pieces, cut at
# the periodic seam) and extract kept-region wires by leftmost-turn traversal.
# Returns (regions, arcs, cycles) — each region is a Vector of cycles (outer
# first); a cycle is a Vector of (arc_index, forward).
function _brep_face_regions(solid,f,side,edge_splits,secs,extras,tol,caller)
    uper=_brep_uperiod(f.sg)
    vper=_brep_vperiod(f.sg)
    if get(ENV,"BREP_DEBUG_ARCS","")!=""
        println("DBG face sg=$(f.sg.occ) stag=$(get(f,:stag,0)) secs=",
                [(se=sf.se,span=sf.span) for sf in secs],
                " esplits=",Dict(k=>sort(round.(v,digits=3)) for (k,v) in edge_splits))
    end
    raw=NamedTuple[]
    # a section arc coincident with an earlier section arc is the same
    # geometric edge (e.g. an operand edge lying in this face's plane gives
    # the section of both adjacent faces) — keep the first; a wire piece
    # coincident with a section drops in favour of the section's shared
    # (:s,se) key so both faces reference one result edge
    kept_secs=NamedTuple[]
    for sf in secs
        uvm=_brep_pc_eval(sf.pc,(sf.span[1]+sf.span[2])/2)
        dup=any(ks->_brep_pc_same_carrier(sf.pc,ks.pc,tol) &&
                _brep_pc_param(ks.pc,uvm,ks.span[1],ks.span[2],tol)!==nothing,
                kept_secs)
        dup || push!(kept_secs,sf)
    end
    for (wi,wire) in enumerate(f.wires),(wp,(eidx,sign,pc)) in enumerate(wire)
        e=solid.edges[eidx]
        # the wire's junctions at this use's parameter ends: the one after it
        # in traversal and the one before it (`_brep_wire_junctions!`)
        jend=(wi,wp);jstart=(wi,mod1(wp-1,length(wire)))
        jt0,jt1=sign>0 ? (jstart,jend) : (jend,jstart)
        # every writer upstream (pierce roots, section endpoints, imprint
        # contacts) feeds one vertex set — collapse params whose 3-D images
        # coincide so a grazing or doubly-reported contact can't grow a
        # sliver arc around a single vertex
        extra=_brep_edge_splits(e.curve,get(edge_splits,eidx,Float64[]),
                                e.t0,e.t1,tol)
        for (k,(ta,tb)) in enumerate(_brep_split_ranges(e.t0,e.t1,extra,tol))
            uvm=_brep_pc_eval(pc,(ta+tb)/2)
            dup=any(ks->_brep_pc_same_carrier(pc,ks.pc,tol) &&
                    _brep_pc_param(ks.pc,uvm,ks.span[1],ks.span[2],tol)!==
                    nothing, kept_secs)
            # a degenerate-section imprint carries the shared edge's own key
            # — the coincident wire piece yields to it
            if !dup
                dup=any(ex->get(ex,:esec,false) &&
                        _brep_pc_same_carrier(pc,ex.pc,tol) &&
                        _brep_pc_param(ex.pc,uvm,ex.t0,ex.t1,tol)!==
                        nothing, extras)
            end
            dup && continue
            # the canonical edge identity is the model curve tag plus the
            # edge-parameter span — two operand solids sharing the same
            # Curve (e.g. republished cells on a common wall) resolve to
            # one result edge; pieces split differently per operand keep
            # distinct keys rather than union into a broken loop
            push!(raw,(pc=pc,t0=ta,t1=tb,
                       key=(:e,solid.ctags[eidx],ta,tb),crv=e.curve,
                       j0=ta==e.t0 ? jt0 : nothing,
                       j1=tb==e.t1 ? jt1 : nothing))
        end
    end
    for sf in kept_secs
        push!(raw,(pc=sf.pc,t0=sf.span[1],t1=sf.span[2],
                   key=(:s,sf.se),crv=sf.crv,
                   fix0=get(sf,:fix0,nothing),fix1=get(sf,:fix1,nothing)))
    end
    append!(raw,extras)
    # canonical cut domain: [ulo, ulo+uper], ulo = leftmost u of the face's
    # own wires. Stray section pieces fold into it; arcs ON the right seam
    # (u≈ulo+uper) stay — the two seam wedges of a periodic edge are distinct
    # arcs and must not collapse onto each other.
    # A partner's imprinted edge also has an :e key but may live on an
    # adjacent lift. Including its minimum moves the seam through this
    # face's original wires and can discard an entire cylindrical wall.
    ulo=_brep_face_ubase(solid.edges,f)
    vlo=_brep_face_vbase(solid.edges,f)
    arcs=NamedTuple[]
    for ar in raw
        # `neg` arcs are imprinted pcurves evaluated at s = −t_edge — the
        # result edge's own parameter range is recovered as (−t1,−t0)
        neg=get(ar,:neg,false)
        if uper>0
            for (ua,ub) in _brep_pc_split_all_useams(ar.pc,ar.t0,ar.t1,
                                                    uper,ulo,tol)
                umid=_brep_pc_eval(ar.pc,(ua+ub)/2)[1]
                band=floor(Int,(umid-ulo)/uper)
                band>0 && umid-ulo-band*uper<tol && (band-=1)
                pcu=band==0 ? ar.pc : _brep_shift_pc(ar.pc,band*uper)
                # a torus chart is cut along its v seam as well: split and
                # fold each piece into [vlo, vlo+vper] the same way, arcs on
                # the upper seam staying there
                vpieces=vper>0 ?
                    _brep_pc_split_all_vseams(pcu,ua,ub,vper,vlo,tol) :
                    [(ua,ub)]
                for (ta,tb) in vpieces
                    pc2=pcu
                    if vper>0
                        vmid=_brep_pc_eval(pcu,(ta+tb)/2)[2]
                        vband=floor(Int,(vmid-vlo)/vper)
                        vband>0 && vmid-vlo-vband*vper<tol && (vband-=1)
                        vband==0 || (pc2=_brep_shift_pc_v(pcu,vband*vper))
                    end
                    # section arcs keep (:s,se) — spans were already split
                    # at both faces' seams, so each se maps to one result
                    # edge on either side; wire arcs carry their own piece
                    # key
                    va,vb=neg ? (-tb,-ta) : (ta,tb)
                    fx0=ta==ar.t0 ? get(ar,:fix0,nothing) : nothing
                    fx1=tb==ar.t1 ? get(ar,:fix1,nothing) : nothing
                    # anchor fixes are expressed in the face's canonical
                    # chart while a fitted trace's pcurve can sit whole
                    # periods off (unwrapped contour, right-seam wedge), and
                    # an anchor on a seam was read from one of the seam
                    # edge's two uses: lift each fix onto the band its own
                    # piece's endpoint eval occupies so the shared vertex
                    # stays bitwise
                    if fx0!==nothing
                        e0=_brep_pc_eval(pc2,ta)
                        fx0=(fx0[1]+round(Int,(e0[1]-fx0[1])/uper)*uper,
                             vper>0 ? fx0[2]+round(Int,(e0[2]-fx0[2])/vper)*
                                      vper : fx0[2])
                    end
                    if fx1!==nothing
                        e1=_brep_pc_eval(pc2,tb)
                        fx1=(fx1[1]+round(Int,(e1[1]-fx1[1])/uper)*uper,
                             vper>0 ? fx1[2]+round(Int,(e1[2]-fx1[2])/vper)*
                                      vper : fx1[2])
                    end
                    push!(arcs,(pc=pc2,t0=ta,t1=tb,key=ar.key,crv=ar.crv,
                                vt0=va,vt1=vb,neg=neg,a=0,b=0,
                                fix0=fx0,fix1=fx1,
                                j0=ta==ar.t0 ? get(ar,:j0,nothing) : nothing,
                                j1=tb==ar.t1 ? get(ar,:j1,nothing) : nothing))
                end
            end
        else
            va,vb=neg ? (-ar.t1,-ar.t0) : (ar.t0,ar.t1)
            push!(arcs,(pc=ar.pc,t0=ar.t0,t1=ar.t1,key=ar.key,crv=ar.crv,
                        vt0=va,vt1=vb,neg=neg,a=0,b=0,
                        fix0=get(ar,:fix0,nothing),
                        fix1=get(ar,:fix1,nothing),
                        j0=get(ar,:j0,nothing),j1=get(ar,:j1,nothing)))
        end
    end
    isempty(arcs) && return NamedTuple[],arcs,Vector{Tuple{Int,Bool}}[]
    pts=Tuple{Float64,Float64}[]
    for ar in arcs
        # anchored section ends place the shared vertex exactly — the
        # fitted pcurve's own endpoint can sit a residual off it
        push!(pts,ar.fix0===nothing ? _brep_pc_eval(ar.pc,ar.t0) : ar.fix0)
        push!(pts,ar.fix1===nothing ? _brep_pc_eval(ar.pc,ar.t1) : ar.fix1)
    end
    nodes,idx=_brep_uv_nodes(pts,tol)
    _brep_wire_junctions!(idx,pts,arcs)
    arcs=[merge(ar,(a=idx[2i-1],b=idx[2i])) for (i,ar) in enumerate(arcs)]
    # coincident duplicate arcs — e.g. two operands' edges imprinted onto the
    # same span of this face — only pair into zero-area lens cycles; keep the
    # first (face-wire arcs precede section/imprint extras)
    keep_arc=trues(length(arcs))
    for i in eachindex(arcs), j in i+1:length(arcs)
        keep_arc[i] && keep_arc[j] || continue
        ai,aj=arcs[i],arcs[j]
        (ai.a==aj.a && ai.b==aj.b || ai.a==aj.b && ai.b==aj.a) || continue
        mi=_brep_pc_eval(ai.pc,(ai.t0+ai.t1)/2)
        mj=_brep_pc_eval(aj.pc,(aj.t0+aj.t1)/2)
        hypot(mi[1]-mj[1],mi[2]-mj[2])<tol && (keep_arc[j]=false)
    end
    arcs=arcs[keep_arc]
    # collapsed self-loops: an arc whose endpoints merged to one node only
    # bounds a region when the loop has real extent (a closed conic edge).
    # A sliver piece whose whole loop fits inside tol — e.g. a grazing
    # contact split the wire twice around one vertex — carries no region;
    # drop it before traversal pairs it into a zero-area lens cycle
    keep_arc=trues(length(arcs))
    for (i,ar) in enumerate(arcs)
        ar.a==ar.b || continue
        p0=_brep_pc_eval(ar.pc,ar.t0)
        dev=0.0
        for t in _brep_pc_grid(ar.pc,ar.t0,ar.t1;subs=2)
            q=_brep_pc_eval(ar.pc,t)
            dev=max(dev,hypot(q[1]-p0[1],q[2]-p0[2]))
            dev>=tol && break
        end
        dev<tol && (keep_arc[i]=false)
    end
    arcs=arcs[keep_arc]
    # dangling chords: a section piece may end strictly inside this face
    # where the OTHER operand's boundary pierces it (e.g. a bounded sheet
    # stabbed through a solid's wall). Such pieces split no region — prune
    # them iteratively like graph leaves so wiring traversal never pairs a
    # chord with itself into a zero-area lens.
    while true
        deg=zeros(Int,length(nodes))
        for ar in arcs
            deg[ar.a]+=1;deg[ar.b]+=1
        end
        drop=findall(i->deg[arcs[i].a]<2 || deg[arcs[i].b]<2,
                     eachindex(arcs))
        isempty(drop) && break
        if get(ENV,"BREP_DEBUG_ARCS","")!=""
            for i in drop
                ar=arcs[i]
                println("DBG   DROP key=$(ar.key) t=[$(ar.t0),$(ar.t1)] deg" *
                        " $(deg[ar.a]),$(deg[ar.b])")
            end
        end
        deleteat!(arcs,drop)
    end
    isempty(arcs) && return NamedTuple[],arcs,Vector{Tuple{Int,Bool}}[]
    if get(ENV,"BREP_DEBUG_ARCS","")!=""
        println("DBG regions face sg=$(f.sg.occ) stag=$(get(f,:stag,0)) arcs:")
        for (i,ar) in enumerate(arcs)
            u0=_brep_pc_eval(ar.pc,ar.t0);u1=_brep_pc_eval(ar.pc,ar.t1)
            println("   arc$i key=$(ar.key) t=[$(ar.t0),$(ar.t1)] " *
                    "uv $(round.(u0,digits=3))->$(round.(u1,digits=3)) " *
                    "nodes $(ar.a)->$(ar.b)")
        end
    end
    cycles=_brep_uv_arrange(arcs,length(nodes),tol,caller)
    regions,_=_brep_group_cycles(arcs,cycles,solid.edges,f,tol,caller)
    if get(ENV,"BREP_DEBUG_ARCS","")!=""
        println("DBG   cycles=$(cycles) regions=$regions")
        for (ci,cy) in enumerate(cycles)
            println("DBG   cycle$ci area=",
                    round(_brep_cycle_area(arcs,cy),sigdigits=6))
        end
    end
    return regions,arcs,cycles
end

# A uv point strictly inside the region's outer cycle and outside its holes:
# midpoint of the longest outer arc, nudged toward the interior (left of
# travel for a CCW outer cycle).
function _brep_region_sample(arcs,cycles,region,tol,caller)
    outer=cycles[region[1]]
    # domain scale from arc endpoints
    umin=vmin=Inf;umax=vmax=-Inf
    for cy in region,(i,fwd) in cycles[cy]
        ar=arcs[i]
        for t in (ar.t0,ar.t1)
            uv=_brep_pc_eval(ar.pc,t)
            umin=min(umin,uv[1]);vmin=min(vmin,uv[2])
            umax=max(umax,uv[1]);vmax=max(vmax,uv[2])
        end
    end
    ds=max(1e-3,umax-umin,vmax-vmin)
    order=sortperm([abs(arcs[i].t1-arcs[i].t0) for (i,fwd) in outer],rev=true)
    for oi in order
        i,fwd=outer[oi]
        ar=arcs[i]
        tm=(ar.t0+ar.t1)/2
        uv=_brep_pc_eval(ar.pc,tm)
        d=_brep_pc_tangent(ar.pc,tm)
        fwd || (d=(.-d))
        l=sqrt(d[1]*d[1]+d[2]*d[2])
        l<eps() && continue
        left=(-d[2]/l,d[1]/l)
        for scale in (1e-3,1e-4,1e-5,1e-6,1e-7)
            cand=(uv[1]+left[1]*scale*ds,uv[2]+left[2]*scale*ds)
            _brep_cycle_inside(arcs,outer,cand,tol) || continue
            ok=true
            for c in region[2:end]
                _brep_cycle_inside(arcs,cycles[c],cand,tol) && (ok=false;break)
            end
            ok && return cand
        end
    end
    throw(ErrorException(
        "$caller: could not place a sample point inside a Boolean face region"))
end

# Intersect two kept-span sets on a section curve. Open curves use plain
# interval intersection; closed (circ2d-trace) curves decompose the period
# [0,2π) into cells at all span endpoints so differently-lifted spans
# intersect correctly. Returns merged (lo,hi) ranges.
# natural parameter period of a closed section pcurve: conic records are
# natively 2π-periodic; a bounded fitted trace closes over its own knot
# domain. Returns 0 for unbounded/non-periodic parametrizations.
function _brep_pc_param_period(pc)
    hasproperty(pc,:neg2d) && return _brep_pc_param_period(pc.neg2d[1])
    (hasproperty(pc,:circ2d) || hasproperty(pc,:ellips2d)) &&
        return _OCC_TWO_PI
    hasproperty(pc,:per2d) && return pc.per2d
    dlo,dhi=_brep_pc_domain(pc)
    (isfinite(dlo)&&isfinite(dhi)) || return 0.0
    return dhi-dlo
end

# whether the pcurve evaluator itself wraps parameters — conic records
# evaluate sin/cos of t so an out-of-domain t stays a valid trace point;
# bounded spline/reparam traces do not (their wrap point must become an
# ordinary span boundary instead).
_brep_pc_native_periodic(pc) =
    hasproperty(pc,:neg2d) ? _brep_pc_native_periodic(pc.neg2d[1]) :
    (hasproperty(pc,:circ2d) || hasproperty(pc,:ellips2d) ||
     hasproperty(pc,:per2d))

# A closed section's merged spans come back on the [0,2π) turn, but a chart
# trace that is not itself a closed curve is valid on one turn only: each
# half of a great circle through a sphere's poles is the meridian line
# v=±θ+const for the θ on which |v|≤π/2. Move every span to the turn on which
# both traces lie in their faces; without this the half whose valid turn is
# not the first evaluated outside the sphere's chart and its arc was lost.
function _brep_relift_spans(spans,Sa,fa,pca,Sb,fb,pcb,tol)
    (_brep_pc_native_periodic(pca) && _brep_pc_native_periodic(pcb)) &&
        return spans
    function inface(S,f,pc,t)
        dlo,dhi=_brep_pc_domain(pc)
        (t<dlo-tol || t>dhi+tol) && return false
        uper=_brep_uperiod(f.sg)
        ulo=_brep_face_ubase(S.edges,f)
        uv=_brep_wrap_u(_brep_pc_eval(pc,t),ulo,uper)
        return _brep_uv_in_face(S.edges,f,uv,tol) ||
               _brep_uv_on_wire(S.edges,f,pc,uv,tol)
    end
    out=Tuple{Float64,Float64}[]
    for (lo,hi) in spans
        shift=0.0
        for cand in (0.0,_OCC_TWO_PI,-_OCC_TWO_PI)
            m=(lo+hi)/2+cand
            if inface(Sa,fa,pca,m) && inface(Sb,fb,pcb,m)
                shift=cand;break
            end
        end
        push!(out,(lo+shift,hi+shift))
    end
    return out
end

function _brep_intersect_spans(spansA,spansB,closed,tol,caller;pc=nothing)
    if !closed
        ovl=Tuple{Float64,Float64}[]
        for (a0,a1) in spansA,(b0,b1) in spansB
            lo=max(a0,b0);hi=min(a1,b1)
            lo<hi-tol || continue
            push!(ovl,(lo,hi))
        end
    else
        # the closed parameter circle's period: conic traces wrap mod 2π,
        # bounded fitted traces close over their own domain — and since
        # their evaluator does not wrap, spans must stay inside it
        per=_OCC_TWO_PI;base=0.0;native=true
        if pc!==nothing
            per=_brep_pc_param_period(pc)
            dlo,_=_brep_pc_domain(pc)
            native=_brep_pc_native_periodic(pc)
            # a periodic fitted trace spans several turns; its cells start
            # at the parameter origin like a conic's
            isfinite(dlo) && !native && (base=dlo)
        end
        per>0 || (per=_OCC_TWO_PI)
        cuts=Float64[base]
        for s in Iterators.flatten((spansA,spansB)), t in s
            isfinite(t) || continue
            c=base+mod(t-base,per)
            any(q->abs(q-c)<tol,cuts) || push!(cuts,c)
        end
        sort!(cuts)
        incell(spans,m)=any(
            ((a,b),)->begin
                for k in -1:1
                    mk=m+k*per
                    (mk>a+tol && mk<b-tol) && return true
                end
                false
            end, spans)
        ovl=Tuple{Float64,Float64}[]
        n=length(cuts)
        for i in 1:n
            a=cuts[i];b=i<n ? cuts[i+1] : cuts[1]+per
            m=(a+b)/2
            (incell(spansA,m) && incell(spansB,m)) || continue
            push!(ovl,(a,b))
        end
        # merge across the wrap point when both end cells are kept — only
        # natively periodic traces may carry the wrapped (negative-t) span;
        # a bounded trace keeps two in-domain pieces welded at the wrap node
        while native && length(ovl)>1 &&
                ovl[end][2]>=ovl[1][1]+per-tol
            ovl[1]=(ovl[end][1]-per,ovl[1][2])
            pop!(ovl)
        end
    end
    merged=Tuple{Float64,Float64}[]
    for (lo,hi) in sort!(ovl)
        (isfinite(lo) && isfinite(hi)) || throw(ErrorException(
            "$caller: an unbounded section piece survived trimming"))
        if !isempty(merged) && lo<=merged[end][2]+tol
            merged[end]=(merged[end][1],max(merged[end][2],hi))
        else
            push!(merged,(lo,hi))
        end
    end
    return merged
end

# ── coincident (same-domain) plane faces ────────────────────────────────────
#
# Two faces sharing a carrier plane produce no section curve — their overlap
# is resolved by imprinting: each face's boundary wires are mapped into the
# other's uv domain and join the arrangement as ordinary arcs, so kept
# regions split along the coincident partner's outline. Every crossing and
# collinear-overlap endpoint becomes a global operand-edge split or a section
# cut so the implied result vertices exist on every face that needs them.

_brep_planes_coincident(pa,pb) =
    _b3norm(_b3cross(pa.axis,pb.axis))<_BREP_TOL &&
    abs(_b3dot(_b3(pb.center,pa.center),pa.axis))<_BREP_TOL

# Coaxial cylinders of equal radius are one carrier surface whatever their
# extents, seams and axis senses — the same-domain contact of a coax bore
# and the annuli lining it. The test is the coaxial branch of
# `_brep_sec_cylinder_cylinder`, so every pair that section path cannot cut
# is routed through the imprint path instead.
function _brep_cylinders_coincident(ca,cb)
    _b3norm(_b3cross(ca.axis,cb.axis))<_BREP_TOL || return false
    abs(ca.radius-cb.radius)<=_BREP_TOL || return false
    d=_b3(cb.center,ca.center)
    return _b3norm(_b3(d,_b3mul(ca.axis,_b3dot(d,ca.axis))))<_BREP_TOL
end

# Two face carriers that are one physical surface and imprint each other.
_brep_faces_coincident(a,b) =
    (a.occ===:plane && b.occ===:plane && _brep_planes_coincident(a,b)) ||
    (a.occ===:cylinder && b.occ===:cylinder &&
     _brep_cylinders_coincident(a,b))

# src-uv → dst-uv between coaxial equal-radius cylinders. Both charts are
# (angle about the axis, axial height), so the map is affine: u turns by the
# angle φ of src.X in dst's chart, in the sense the two charts' rotations
# agree on (s = ±1); v is the axial offset of the centres with the axes'
# relative sense σ = ±1. φ is one lift in [0,2π): callers place the image on
# the target face's own period.
function _brep_cylinder_map(dst,src)
    s=_b3dot(_b3cross(src.X,src.Y),_b3cross(dst.X,dst.Y))>0 ? 1.0 : -1.0
    σ=_b3dot(src.axis,dst.axis)>0 ? 1.0 : -1.0
    φ=mod(atan(_b3dot(src.X,dst.Y),_b3dot(src.X,dst.X)),_OCC_TWO_PI)
    # a seam angle within rounding of 0 or 2π is the same seam
    (φ<=_BREP_TOL || _OCC_TWO_PI-φ<=_BREP_TOL) && (φ=0.0)
    Δv=_b3dot(_b3(src.center,dst.center),dst.axis)
    return (c1=(s,0.0),c2=(0.0,σ),b=(φ,Δv))
end

# The uv map of a coincident carrier pair (`_brep_faces_coincident`).
_brep_coinc_map(dst,src) = dst.occ===:cylinder ?
    _brep_cylinder_map(dst,src) : _brep_plane_map(dst,src)

# The lifts of an imprinted pcurve on face f. On a plane it is the pcurve
# itself. On a periodic chart the first lift is the one whose u-range starts
# on the face's own period [ulo,ulo+2π), followed by its translates one
# period either side: the face's wires and sections each live on one lift,
# and a partner edge crossing the face's seam meets the wire pieces past it
# only on a neighbouring lift.
function _brep_coinc_lifts(S,f,mpc,slo,shi)
    uper=_brep_uperiod(f.sg)
    uper>0 || return [mpc]
    ulo=_brep_face_ubase(S.edges,f)
    u0,_=_brep_pc_urange(mpc,slo,shi)
    k=floor((u0-ulo)/uper)
    # an image starting on the right seam starts the next period
    u0-ulo-(k+1)*uper>=-_BREP_TOL && (k+=1)
    base=k==0 ? mpc : _brep_shift_pc(mpc,k*uper)
    return [base,_brep_shift_pc(base,uper),_brep_shift_pc(base,-uper)]
end

# Do two coincident faces put their material on the same side at P? Each
# face's outward normal is its shell sign times the chart normal Su×Sv: a
# plane's axis, a cylinder's radial direction times its chart handedness
# (X×Y along or against the axis). Coaxial equal radii share the radial
# direction, so only the signs and handedness decide.
function _brep_coinc_sameside(f,of)
    if f.sg.occ===:cylinder
        hf=_b3dot(_b3cross(f.sg.X,f.sg.Y),f.sg.axis)>0 ? 1 : -1
        ho=_b3dot(_b3cross(of.sg.X,of.sg.Y),of.sg.axis)>0 ? 1 : -1
        return f.orev*of.orev*hf*ho>0
    end
    return (f.orev*of.orev*_b3dot(f.sg.axis,of.sg.axis))>0
end

# Does a kept region spec contain the 3-D point P of its carrier? Its arcs
# are folded onto one period of a periodic chart, which the inversion's
# [0,2π) need not match — every lift is tried.
function _brep_spec_has_point(spec,P,tol)
    uv=_brep_surface_uv(spec.sg,P)
    uper=_brep_uperiod(spec.sg)
    for d in (uper>0 ? (0.0,uper,-uper) : (0.0,))
        _occ_spec_in_uv(spec,uv[1]+d,uv[2],tol) && return true
    end
    return false
end

# Is the 3-D point P (on the face's carrier) inside the face? A periodic
# chart's inversion returns u in [0,2π); the face's wires live on their own
# period [ulo,ulo+2π], so u wraps there first.
function _brep_point_in_face(edges,face,P,tol)
    uv=_brep_surface_uv(face.sg,P)
    uper=_brep_uperiod(face.sg)
    uper>0 && (uv=_brep_wrap_u(uv,_brep_face_ubase(edges,face),uper))
    return _brep_uv_in_face(edges,face,uv,tol)
end

# affine map src-uv → dst-uv between coincident planes (exact: the columns
# are the images of src.X/src.Y in dst's frame)
function _brep_plane_map(dst,src)
    o=_brep_plane_uv(dst,_brep_surface_eval(src,0.0,0.0))
    u=_brep_plane_uv(dst,_brep_surface_eval(src,1.0,0.0))
    v=_brep_plane_uv(dst,_brep_surface_eval(src,0.0,1.0))
    return (c1=(u[1]-o[1],u[2]-o[2]),c2=(v[1]-o[1],v[2]-o[2]),b=o)
end

@inline _brep_map_uv(mp,uv) =
    (fma(uv[1],mp.c1[1],fma(uv[2],mp.c2[1],mp.b[1])),
     fma(uv[1],mp.c1[2],fma(uv[2],mp.c2[2],mp.b[2])))

@inline _brep_map_dir(mp,d) =
    (mp.c1[1]*d[1]+mp.c2[1]*d[2],mp.c1[2]*d[1]+mp.c2[2]*d[2])

# pcurve under an orthogonal affine map. A reflection (det M<0) cannot be a
# `circ2d` evaluated at the same parameter — the returned pcurve evaluated at
# -t gives the mapped point and `neg` reports the reversal (lines are
# unaffected by orientation).
function _brep_map_pc(pc,mp)
    inner,wrapped=_brep_pc_unneg(pc)
    if hasproperty(inner,:lin2d)
        o,d=inner.lin2d
        return (lin2d=(_brep_map_uv(mp,o),_brep_map_dir(mp,d)),),false
    elseif hasproperty(inner,:circ2d) || hasproperty(inner,:ellips2d)
        neg=(mp.c1[1]*mp.c2[2]-mp.c1[2]*mp.c2[1])<0
        mapped=if hasproperty(inner,:circ2d)
            c,x,r=inner.circ2d
            (circ2d=(_brep_map_uv(mp,c),_brep_map_dir(mp,x),r),)
        else
            o,x,a,b=inner.ellips2d
            (ellips2d=(_brep_map_uv(mp,o),_brep_map_dir(mp,x),a,b),)
        end
        # a reflection inside the map composes with an existing neg2d
        # wrapper: mapped(inner(−t)) needs −t evaluated on the mapped conic.
        return (wrapped ? (neg2d=(mapped,),) : mapped),neg
    elseif hasproperty(inner,:spl2d)
        # affine pole map is exact for B-splines and carries no handedness
        knots,p,cps=inner.spl2d
        mapped=(spl2d=(knots,p,
            NTuple{2,Float64}[_brep_map_uv(mp,c) for c in cps]),)
        return (wrapped ? (neg2d=(mapped,),) : mapped),false
    end
    throw(ArgumentError(
        "_brep_map_pc: $(first(propertynames(inner))) pcurve has no " *
        "plane-map representable image"))
end

# pcurve with its parameter reversed (t → −t): used to store an imprinted
# arc's pcurve under the operand edge's own parametrization. A reversed
# line negates its direction; a reversed circle's left-handed trace carries
# the `neg2d` wrapper.
function _brep_flip_pc(pc,caller)
    hasproperty(pc,:neg2d) && return pc.neg2d[1]
    hasproperty(pc,:lin2d) &&
        return (lin2d=(pc.lin2d[1],(-pc.lin2d[2][1],-pc.lin2d[2][2])),)
    (hasproperty(pc,:circ2d) || hasproperty(pc,:ellips2d)) &&
        return (neg2d=(pc,),)
    if hasproperty(pc,:spl2d)
        # exact parameter reversal: p(−t) is the same spline over mirrored
        # knots with mirrored poles
        knots,p,cps=pc.spl2d
        out=(spl2d=(Float64[-k for k in Iterators.reverse(knots)],p,
                    NTuple{2,Float64}[cp for cp in
                                      Iterators.reverse(cps)]),)
        hasproperty(pc,:lvl2d) && (out=merge(out,(lvl2d=pc.lvl2d,)))
        hasproperty(pc,:per2d) && (out=merge(out,(per2d=pc.per2d,)))
        return out
    end
    throw(ArgumentError(
        "$caller: unrepresentable parameter-reversed pcurve"))
end

# same carrier test: collinear lines or coincident conics — generic records
# decide by sampling one operand's trace and projecting onto the other
function _brep_pc_same_carrier(a,b,tol)
    a,_=_brep_pc_unneg(a);b,_=_brep_pc_unneg(b)
    if hasproperty(a,:lin2d) && hasproperty(b,:lin2d)
        (o1,d1),(o2,d2)=a.lin2d,b.lin2d
        n1=d1[1]*d1[1]+d1[2]*d1[2];n2=d2[1]*d2[1]+d2[2]*d2[2]
        (n1<tol*tol || n2<tol*tol) && return false
        abs(d1[1]*d2[2]-d1[2]*d2[1])>100tol*sqrt(n1*n2) && return false
        w1=o2[1]-o1[1];w2=o2[2]-o1[2]
        return abs(w1*d1[2]-w2*d1[1])<100tol*sqrt(n1)
    elseif hasproperty(a,:circ2d) && hasproperty(b,:circ2d)
        c1,x1,r1=a.circ2d;c2,x2,r2=b.circ2d
        return abs(c1[1]-c2[1])<100tol && abs(c1[2]-c2[2])<100tol &&
               abs(r1-r2)<100tol
    elseif hasproperty(a,:ellips2d) && hasproperty(b,:ellips2d)
        o1,x1,a1,b1=a.ellips2d;o2,x2,a2,b2=b.ellips2d
        (abs(o1[1]-o2[1])<100tol && abs(o1[2]-o2[2])<100tol &&
         abs(a1-a2)<100tol && abs(b1-b2)<100tol) || return false
        # a circle's x direction is arbitrary; a true ellipse needs the
        # first semi-axis directions ±parallel
        abs(a1-b1)<100tol &&
            return true
        return abs(x1[1]*x2[1]+x1[2]*x2[2])>1-100tol
    end
    # mismatched kinds or splines: seven samples of a's locus must each lie
    # on b — periodic records sample one period, splines their knot domain
    dlo,dhi=_brep_pc_domain(a)
    if isinf(dlo)
        dlo,dhi=0.0,_OCC_TWO_PI
    end
    blo,bhi=_brep_pc_domain(b)
    if isinf(blo)
        blo,bhi=-4*_OCC_TWO_PI,4*_OCC_TWO_PI
    end
    for i in 0:6
        t=fma(dhi-dlo,i/6,dlo)
        uv=_brep_pc_eval(a,t)
        _brep_pc_project(b,uv,blo,bhi,tol)===nothing && return false
    end
    return true
end

# same 3-D carrier test for result curves (collinear lines / same circle)
function _brep_same_curve3d(c1,c2,tol)
    c1.kind!==c2.kind && return false
    if c1.kind===:line
        _b3norm(_b3cross(c1.d,c2.d))>100tol && return false
        return _b3norm(_b3cross(_b3(c2.o,c1.o),c1.d))<100tol
    elseif c1.kind===:circle
        return _b3dist(c1.c,c2.c)<100tol && abs(c1.r-c2.r)<100tol &&
               _b3norm(_b3cross(c1.n,c2.n))<100tol
    elseif c1.kind===:ellipse
        _b3dist(c1.c,c2.c)<100tol || return false
        _b3norm(_b3cross(c1.n,c2.n))<100tol || return false
        # the conic metric xxᵀ/rx²+yyᵀ/ry² is frame-rotation invariant
        for i in 1:3, j in i:3
            m1=(c1.x[i]*c1.x[j])/c1.rx^2+(c1.y[i]*c1.y[j])/c1.ry^2
            m2=(c2.x[i]*c2.x[j])/c2.rx^2+(c2.y[i]*c2.y[j])/c2.ry^2
            abs(m1-m2)>100tol*max(1.0,abs(m1),abs(m2)) && return false
        end
        return true
    elseif c1.kind===:bspline
        c1.curve===c2.curve && return true
        (c1.curve isa _ModelOCCNURBSCurve &&
         c2.curve isa _ModelOCCNURBSCurve) || return false
        k1=c1.curve.curve;k2=c2.curve.curve
        (k1.degree==k2.degree && k1.knots==k2.knots &&
         k1.weights==k2.weights &&
         length(k1.controls)==length(k2.controls)) || return false
        return all(i->_b3dist(k1.controls[i],k2.controls[i])<100tol,
                   eachindex(k1.controls))
    end
    return false
end

# parameter of a 3-D point on a result curve, lifted near tref (conics)
function _brep_curve_param(crv,p,tref)
    if crv.kind===:line
        return _b3dot(_b3(p,crv.o),crv.d)
    elseif crv.kind===:circle
        rel=_b3(p,crv.c)
        θ=atan(_b3dot(rel,crv.y),_b3dot(rel,crv.x))
        return tref+mod(θ-tref+π,_OCC_TWO_PI)-π
    elseif crv.kind===:ellipse
        rel=_b3(p,crv.c)
        θ=atan(_b3dot(rel,crv.y)/crv.ry,_b3dot(rel,crv.x)/crv.rx)
        return tref+mod(θ-tref+π,_OCC_TWO_PI)-π
    elseif crv.kind===:bspline
        lo,hi=_model_occ_curve_bounds(crv.curve)
        res=_model_occ_curve_project(crv.curve,p,lo,hi)
        res===nothing && return nothing
        t,pp=res
        _b3dist(pp,p)<1e-6*max(1.0,_b3norm(p)) || return nothing
        return t
    end
    return nothing
end

# ── sections degenerating onto operand edges ────────────────────────────────
#
# When a section curve coincides with an operand edge the result edge IS that
# operand edge — the owning faces keep their wire piece keys, and every face
# of the other operand carrying the line receives an imprint arc keyed by the
# operand edge's piece so all references resolve to one result edge.

# pcurve under the affine parameter change t_old = α·t_new + β (α = ±1 for
# circles, arbitrary nonzero for lines). Returns (pcurve, neg): when a circle
# reparametrization reverses orientation the returned pcurve is evaluated at
# s = −t_new (neg=true) since a left-handed 2-D frame is not a `circ2d`.
function _brep_pc_reparam(pc,α,β,tol,caller)
    # a negated pcurve mirrors the affine map: t_old = −α·t_new − β — the
    # recursive neg flag composes into the returned (pcurve,neg) contract.
    hasproperty(pc,:neg2d) &&
        return _brep_pc_reparam(pc.neg2d[1],-α,-β,tol,caller)
    if hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        return (lin2d=((fma(β,d[1],o[1]),fma(β,d[2],o[2])),
                       (α*d[1],α*d[2])),),false
    elseif hasproperty(pc,:circ2d)
        abs(abs(α)-1)>100tol && throw(ArgumentError(
            "$caller: coincident conic section with a non-angular " *
            "parameter map has no representable pcurve"))
        c,x=pc.circ2d[1],pc.circ2d[2]
        sb,cb=_gm_sincos(β)
        # frame rotated by β: eval(t) = pc(t+β); for α<0 evaluated at
        # s=−t it yields pc(−t+β) — exactly the reversed-parameter map
        xr=(fma(cb,x[1],-sb*x[2]),fma(cb,x[2],sb*x[1]))
        return (circ2d=(c,xr,pc.circ2d[3]),),α<0
    elseif hasproperty(pc,:ellips2d)
        abs(abs(α)-1)>100tol && throw(ArgumentError(
            "$caller: coincident ellipse section with a non-angular " *
            "parameter map has no representable pcurve"))
        c,x,rx,ry=pc.ellips2d
        y=(-x[2],x[1])
        sb,cb=_gm_sincos(β)
        # t_old = α·s + β expanded into conjugate diameters of the shifted
        # trace:  X' = rx·cosβ·x + α·ry·sinβ·y,
        #         Y' = −rx·sinβ·x + α·ry·cosβ·y.
        # ellips2d stores an axis-aligned frame, so this is representable
        # only when X'⊥Y' — i.e. rx≈ry or β≡0 (mod π/2). Otherwise the
        # mapped trace is sampled into spl2d below.
        Xp=(fma(rx*cb,x[1],α*ry*sb*y[1]),fma(rx*cb,x[2],α*ry*sb*y[2]))
        Yp=(fma(-rx*sb,x[1],α*ry*cb*y[1]),fma(-rx*sb,x[2],α*ry*cb*y[2]))
        dot=Xp[1]*Yp[1]+Xp[2]*Yp[2]
        nXp=hypot(Xp[1],Xp[2]); nYp=hypot(Yp[1],Yp[2])
        if abs(dot)<=1e-9*nXp*nYp && nXp>tol && nYp>tol
            xr=(Xp[1]/nXp,Xp[2]/nXp)
            # perp(xr)=(−xr[2],xr[1]); Yp = ry'·perp(xr) fixes the signed
            # minor radius (negative bakes the α<0 reflection into ry')
            ryp=Yp[1]*(-xr[2])+Yp[2]*xr[1]
            abs(ryp)>tol ||
                throw(ArgumentError(
                    "$caller: coincident ellipse section's parameter " *
                    "map collapses a semi-axis"))
            return (ellips2d=(c,xr,nXp,ryp),),false
        end
        # genuine axis-mismatch: sample the mapped conic into a spl2d
        # carrier so coincident-arc merging still succeeds. s∈[0,2π] maps
        # to t_old over the full period regardless of the sign of α.
        nS=48
        ss=collect(range(0.0,2π,nS+1))
        uvs=[let t=fma(α,s,β)
                 (c[1]+rx*cos(t)*x[1]+ry*sin(t)*y[1],
                  c[2]+rx*cos(t)*x[2]+ry*sin(t)*y[2])
             end for s in ss]
        return (spl2d=_pchip_bspline_2d(ss,uvs),),false
    elseif hasproperty(pc,:spl2d)
        # exact affine reparametrization of a B-spline: knots map through
        # (k−β)/α; α<0 mirrors the knot vector and pole order
        knots,p,cps=pc.spl2d
        out=if α>0
            (spl2d=(Float64[(k-β)/α for k in knots],p,cps),)
        else
            (spl2d=(Float64[(k-β)/α for k in Iterators.reverse(knots)],
                    p,NTuple{2,Float64}[cp for cp in
                                        Iterators.reverse(cps)]),)
        end
        hasproperty(pc,:lvl2d) && (out=merge(out,(lvl2d=pc.lvl2d,)))
        return out,false
    end
    throw(ArgumentError(
        "$caller: coincident section's pcurve has no representable " *
        "affine reparametrization"))
end

# pcurve of a 3-D curve known to lie in the target surface, parametrized by
# the curve's own parameter. The uv trace is classified as a line or a
# (possibly reversed) circle; any other trace has no representation and
# fails explicitly.
function _brep_pc_on_surface(sg,crv,t0,t1,tol,caller)
    ws=NTuple{2,Float64}[]
    us=NTuple{2,Float64}[]
    ts=(t0,t0+0.25(t1-t0),0.5(t0+t1),t0+0.75(t1-t0),t1)
    for t in ts
        push!(us,_brep_surface_uv(sg,_brep_curve_eval(crv,t)))
    end
    # Project a conic's frame directly. Fitting a tiny circle to samples
    # far from the origin can move its centre by a few ulps, splitting
    # the same rim at different angles on its adjacent faces.
    if sg.occ===:plane && crv.kind in (:circle,:ellipse,:bspline)
        pc=_brep_synth_pcurve(sg,crv,t0,t1,caller)
        if all(i->(pe=_brep_pc_eval(pc,ts[i]);
                   abs(pe[1]-us[i][1])<100tol &&
                   abs(pe[2]-us[i][2])<100tol),eachindex(us))
            return crv.kind===:circle ? _brep_pc_unneg(pc) : (pc,false)
        end
    end
    # lift the samples continuously in both periodic directions: the
    # inversion folds u (and a torus's tube angle v) into one period, so a
    # trace crossing a seam — a full parallel, or a torus meridian whose
    # start is off the v seam — would otherwise break at the fold. Quarter
    # samples of a line/circle trace step well under half a period.
    uper=_brep_uperiod(sg)
    vper=_brep_vperiod(sg)
    push!(ws,us[1])
    for i in 2:length(us)
        p=ws[end]
        u=uper>0 ? us[i][1]+uper*round((p[1]-us[i][1])/uper) : us[i][1]
        v=vper>0 ? us[i][2]+vper*round((p[2]-us[i][2])/vper) : us[i][2]
        push!(ws,(u,v))
    end
    # straight uv trace → lin2d (parametrization must stay affine in t)
    d=((ws[5][1]-ws[1][1])/(t1-t0),(ws[5][2]-ws[1][2])/(t1-t0))
    o=(fma(-t0,d[1],ws[1][1]),fma(-t0,d[2],ws[1][2]))
    if hypot(d[1],d[2])>tol && all(2:4) do i
            pe=_brep_pc_eval((lin2d=(o,d),),ts[i])
            abs(pe[1]-ws[i][1])<100tol && abs(pe[2]-ws[i][2])<100tol
        end
        return (lin2d=(o,d),),false
    end
    # circular trace: circumcenter of three samples, then frame and
    # handedness from the first — a reversed trace needs the negated
    # parameter since `circ2d` frames are right-handed. A closed edge (a
    # full circle) returns to its first sample at the last one, so the
    # circumcircle then goes through the quarter samples instead.
    closed=hypot(ws[5][1]-ws[1][1],ws[5][2]-ws[1][2])<=
           tol*max(1.0,hypot(ws[3][1]-ws[1][1],ws[3][2]-ws[1][2]))
    (a,b,c)=closed ? (ws[1],ws[2],ws[4]) : (ws[1],ws[3],ws[5])
    d1=(b[1]-a[1],b[2]-a[2]);d2=(c[1]-b[1],c[2]-b[2])
    m1=((a[1]+b[1])/2,(a[2]+b[2])/2);m2=((b[1]+c[1])/2,(b[2]+c[2])/2)
    det=d1[1]*d2[2]-d1[2]*d2[1]
    abs(det)<tol*hypot(d1[1],d1[2])*hypot(d2[1],d2[2]) && throw(ArgumentError(
        "$caller: coincident edge's uv trace is neither line nor circle " *
        "— unrepresentable pcurve"))
    r1=m1[1]*d1[1]+m1[2]*d1[2];r2=m2[1]*d2[1]+m2[2]*d2[2]
    ctr=((r1*d2[2]-r2*d1[2])/det,(d1[1]*r2-d2[1]*r1)/det)
    rr=hypot(ws[1][1]-ctr[1],ws[1][2]-ctr[2])
    rr<tol && throw(ArgumentError(
        "$caller: coincident edge degenerates to a point in the face " *
        "domain — unrepresentable pcurve"))
    for i in 2:length(ws)
        abs(hypot(ws[i][1]-ctr[1],ws[i][2]-ctr[2])-rr)<100tol ||
            throw(ArgumentError(
                "$caller: coincident edge's uv trace is neither line nor " *
                "circle — unrepresentable pcurve"))
    end
    w0=((ws[1][1]-ctr[1])/rr,(ws[1][2]-ctr[2])/rr)
    t0s=ts[1]
    for neg in (false,true)
        sgn=neg ? -1.0 : 1.0
        # frame mapping param s=sgn·t onto the trace: x = cos(s·t0)·w0 −
        # sin(s·t0)·rot90(w0) with rot90(u,v)=(−v,u)
        s0,c0=_gm_sincos(sgn*t0s)
        x=(fma(c0,w0[1],s0*w0[2]),fma(c0,w0[2],-s0*w0[1]))
        pc=(circ2d=(ctr,x,rr),)
        all(2:length(ws)) do i
            pe=_brep_pc_eval(pc,sgn*ts[i])
            abs(pe[1]-ws[i][1])<100tol && abs(pe[2]-ws[i][2])<100tol
        end && return pc,neg
    end
    throw(ArgumentError(
        "$caller: coincident edge's circular uv trace has a " *
        "non-angular parametrization — unrepresentable pcurve"))
end

# An imprinted ellipse and a new section can both lie on the same two
# cylinders. Their common level field then vanishes along both curves.
# Inverting its numerical roots on a fitted chart makes spurious vertices
# in the middle of the new section. For nonparallel planes, intersect the
# conics in space and keep only points on both trimmed arcs.
function _brep_imprint_ellipses!(cuts,si,sec,splits,ei,e,lo,hi,tol)
    a=sec.curve
    (a.kind===:ellipse && e.kind===:ellipse) || return false
    _b3norm(_b3cross(a.n,e.n))>100tol || return false
    radius=max(a.rx,a.ry,e.rx,e.ry)
    ptol=max(1e-7*radius,16*_brep_position_eps(max(maximum(abs,a.c),maximum(abs,e.c))))
    # Invert relative to the imprinted edge's centre. Rounding a 3 μm
    # ellipse point at an offset of 100 can move an exact endpoint by
    # more than the angular tolerance, either inside or outside the arc.
    recenter(crv,c)=merge(crv,(c=c,g=merge(crv.g,(center=c,))))
    a0=recenter(a,_b3(a.c,e.c))
    e0=recenter(e,(0.,0.,0.))
    for θ in _brep_ellipse_plane_params(a,e), (s0,s1) in sec.spans
        s=_brep_snap_theta(θ,s0,s1,tol)
        s===nothing && continue
        P=_brep_curve_eval(a0,s)
        t=_brep_curve_param(e0,P,(lo+hi)/2)
        lo-tol<=t<=hi+tol || continue
        _b3dist(P,_brep_curve_eval(e0,t))<=ptol || continue
        s0+tol<s<s1-tol && push!(get!(Vector{Float64},cuts,si),s)
        lo+tol<t<hi-tol && push!(get!(Vector{Float64},splits,ei),t)
    end
    return true
end

# Contact pass for one edge trace `mpc` imprinted onto S's face `fidx`
# (O's edge `eOidx`, parametrized by s with edge param t = neg ? −s : s over
# [slo,shi]): crossings and collinear contacts with the face's wires and
# section arcs push splits onto both operands' edges (global — every face
# owning the edge sees them) and cuts onto the shared section spans.
# `skip_sec` excludes the degenerate section the imprint itself replaces.
function _brep_imprint_contacts!(S,O,fidx,eOidx,mpc,neg,slo,shi,es_S,es_O,
                                 sec_cuts,sections,S_is_A,tol,
                                 skip_sec::Int=0)
    f=S.faces[fidx]
    s2t(s)=neg ? -s : s
    # snap a first-arg pcurve param into [slo,shi] (circ2d intersections
    # report mod-2π; lin2d report unbounded)
    function inrange(s)
        if _brep_pc_iscirc(mpc)
            return _brep_snap_theta(s,slo,shi,tol)
        end
        return (s>=slo-tol && s<=shi+tol) ? s : nothing
    end
    for wire2 in f.wires,(eidx2,_,epc2) in wire2
        e2=S.edges[eidx2]
        e2.curve.kind===:degenerate && continue
        lo2,hi2=minmax(e2.t0,e2.t1)
        for t in _brep_pc_intersect(epc2,mpc,slo,shi,tol)
            # Mirrored conics report an equivalent negative angle. Store
            # its lift in the actual edge domain so the shared wire is split.
            cut=_brep_pc_iscirc(epc2) ? _brep_snap_theta(t,lo2,hi2,tol) : t
            cut===nothing || push!(get!(Vector{Float64},es_S,eidx2),cut)
        end
        for s in _brep_pc_intersect(mpc,epc2,lo2,hi2,tol)
            ss=inrange(s)
            ss===nothing ||
                push!(get!(Vector{Float64},es_O,eOidx),s2t(ss))
        end
        _brep_pc_same_carrier(epc2,mpc,tol) || continue
        # collinear contact: only endpoint projections delimit the
        # overlap — the transverse solve misses them entirely
        for te in (e2.t0,e2.t1)
            uv=_brep_pc_eval(epc2,te)
            sp=_brep_pc_param(mpc,uv,slo,shi,tol)
            sp===nothing ||
                push!(get!(Vector{Float64},es_O,eOidx),s2t(sp))
        end
        for se in (slo,shi)
            uv=_brep_pc_eval(mpc,se)
            tp=_brep_pc_param(epc2,uv,lo2,hi2,tol)
            tp===nothing ||
                push!(get!(Vector{Float64},es_S,eidx2),tp)
        end
    end
    for (si,sec) in enumerate(sections)
        si==skip_sec && continue
        (S_is_A ? sec.fa : sec.fb)==fidx || continue
        spc=S_is_A ? sec.pcA : sec.pcB
        _brep_imprint_ellipses!(sec_cuts,si,sec,es_O,eOidx,O.edges[eOidx].curve,
                                 minmax(s2t(slo),s2t(shi))...,tol) && continue
        # circ2d intersections report mod-2π — push every lift so spans at
        # other lifts are still cut
        nlifts=_brep_pc_iscirc(spc) ? (-1,0,1) : (0,)
        for t in _brep_pc_intersect(spc,mpc,slo,shi,tol), k in nlifts
            push!(get!(Vector{Float64},sec_cuts,si),t+k*_OCC_TWO_PI)
        end
        for span in sec.spans
            for s in _brep_pc_intersect(mpc,spc,span[1],span[2],tol)
                ss=inrange(s)
                ss===nothing ||
                    push!(get!(Vector{Float64},es_O,eOidx),s2t(ss))
            end
            _brep_pc_same_carrier(spc,mpc,tol) || continue
            for te in span
                uv=_brep_pc_eval(spc,te)
                sp=_brep_pc_param(mpc,uv,slo,shi,tol)
                sp===nothing ||
                    push!(get!(Vector{Float64},es_O,eOidx),s2t(sp))
            end
            for se in (slo,shi)
                uv=_brep_pc_eval(mpc,se)
                tp=_brep_pc_param(spc,uv,span[1],span[2],tol)
                tp===nothing ||
                    push!(get!(Vector{Float64},sec_cuts,si),tp)
            end
        end
    end
    return nothing
end

# Register one direction of a coincident pair: O's face `oidx` is imprinted
# onto S's face `fidx`. The mapped pcurve per edge is recorded for arc
# construction once all splits settle.
function _brep_coinc_imprints!(S,O,fidx,oidx,es_S,es_O,sec_cuts,imps,
                               sections,S_is_A,tol)
    f=S.faces[fidx];of=O.faces[oidx]
    mp=_brep_coinc_map(f.sg,of.sg)
    seen=Set{Int}()
    for wire in of.wires,(eidx,sign,epc) in wire
        eidx in seen && continue
        push!(seen,eidx)
        e=O.edges[eidx]
        e.curve.kind===:degenerate && continue
        mpc,neg=_brep_map_pc(epc,mp)
        elo,ehi=minmax(e.t0,e.t1)
        slo,shi=neg ? (-ehi,-elo) : (elo,ehi)
        lifts=_brep_coinc_lifts(S,f,mpc,slo,shi)
        for lift in lifts
            _brep_imprint_contacts!(S,O,fidx,eidx,lift,neg,slo,shi,
                                    es_S,es_O,sec_cuts,sections,S_is_A,tol)
        end
        push!(imps,(eidx=eidx,pc=lifts[1],neg=neg,crv=e.curve))
    end
    return nothing
end

# Does a section span lie on operand edge `e`? Sharing the carrier curve is
# not enough: a meridian plane cuts a sphere along the seam's great circle,
# but only the half on the seam's side is the seam edge — the other half
# shares both endpoints (the poles) and is an ordinary section arc. The
# span's midpoint decides.
function _brep_span_on_edge(sec,e,tol)
    lo,hi=sec.spans[1]
    pm=_brep_curve_eval(sec.curve,(lo+hi)/2)
    tm=_brep_curve_param(e.curve,pm,(e.t0+e.t1)/2)
    tm===nothing && return false
    elo,ehi=minmax(e.t0,e.t1)
    return elo-tol<=tm<=ehi+tol
end

# Winner-edge parameter sub-spans for a degenerate-section span (lo,hi),
# returned as (σa,σb,ta,tb) tuples pairing each directed section-parameter
# bound with the matching winner-edge parameter in canonical edge
# coordinates. On a closed (full-period) edge a span can cross the
# parametric seam: endpoint projections alone are then ambiguous (antipodal
# endpoints bound two complementary arcs), so the section midpoint
# disambiguates and the wrapped span splits into canonical pieces. nothing
# when an endpoint does not project onto the edge.
function _brep_esec_tspans(we,scrv,lo,hi,tol)
    p1=_brep_curve_eval(scrv,lo)
    p2=_brep_curve_eval(scrv,hi)
    wmid=(we.t0+we.t1)/2
    t1=_brep_curve_param(we.curve,p1,wmid)
    t2=_brep_curve_param(we.curve,p2,wmid)
    (t1===nothing || t2===nothing) && return nothing
    per=(we.curve.kind in (:circle,:ellipse) &&
         abs(we.t1-we.t0-_OCC_TWO_PI)<1e-6) ? _OCC_TWO_PI : 0.0
    a,b=minmax(t1,t2)
    if per>0
        pm=_brep_curve_eval(scrv,0.5(lo+hi))
        tm=_brep_curve_param(we.curve,pm,wmid)
        # A span running once around the whole closed curve starts and ends
        # at one point, so t1 = t2 and its midpoint lies on both ways
        # round. A quarter point tells which way it runs: the edge's seam
        # vertex need not be where the span starts (a coaxial cylinder
        # with another seam angle meets this edge's circle there).
        closed=hi-lo>tol && _b3dist(p1,p2)<=100tol
        if closed
            pq=_brep_curve_eval(scrv,fma(0.25,hi-lo,lo))
            tq=_brep_curve_param(we.curve,pq,wmid)
            tq===nothing && return nothing
            T2=mod(tq-t1,per)<per/2 ? t1+per : t1-per
            Tlo,Thi=minmax(t1,T2)
        end
        if closed || (tm!==nothing && !any(k->a-tol<tm+k*per<b+tol,-1:1))
            # the midpoint projects onto the complementary arc: the true
            # directed span t1→t2 crosses the seam. Unwrap t2 onto the
            # branch containing the midpoint, then cut the span at every
            # domain boundary it crosses into canonical pieces.
            if !closed
                T2=t1>t2 ? t2+per : t2-per
                Tlo,Thi=minmax(t1,T2)
                if !any(k->Tlo-tol<tm+k*per<Thi+tol,-1:1)
                    T2=t1>t2 ? t2-per : t2+per
                    abs(T2-t1)<per-tol || return [(lo,hi,t1,t2)]
                    Tlo,Thi=minmax(t1,T2)
                    any(k->Tlo-tol<tm+k*per<Thi+tol,-1:1) ||
                        return [(lo,hi,t1,t2)]
                end
            end
            σof=T->lo+(hi-lo)*(T-t1)/(T2-t1)
            subs=NTuple{4,Float64}[]
            klo=floor(Int,(Tlo-we.t0)/per)-1
            khi=ceil(Int,(Thi-we.t1)/per)+1
            for k in klo:khi
                plo=max(Tlo,we.t0+k*per)
                phi=min(Thi,we.t1+k*per)
                phi-plo>tol || continue
                push!(subs,(σof(plo),σof(phi),plo-k*per,phi-k*per))
            end
            return subs
        end
    end
    return [(lo,hi,t1,t2)]
end

# Imprint arcs for sections degenerating onto operand edges: the winner
# edge's pieces covering each recorded span, keyed like the winner's own
# wire pieces so every face's references resolve to one result edge. Each
# spec carries the target-face pcurve (parametrized by the winner edge's
# parameter, or its negation for `neg`).
function _brep_esec_arcs(W,L,f,esecs,es_W,wside,tol)
    arcs=NamedTuple[]
    emitted=Set{Tuple{Int,Int}}()
    uper=_brep_uperiod(f.sg);vper=_brep_vperiod(f.sg)
    ulo=_brep_face_ubase(L.edges,f);vlo=_brep_face_vbase(L.edges,f)
    for es in esecs
        e=W.edges[es.weidx]
        pieces=_brep_split_ranges(e.t0,e.t1,get(es_W,es.weidx,Float64[]),tol)
        for (k,(ta,tb)) in enumerate(pieces)
            any(sp->ta>=sp[1]-tol && tb<=sp[2]+tol,es.spans) || continue
            sa,sb=es.neg ? (-tb,-ta) : (ta,tb)
            pc=es.pc
            uvm=_brep_pc_eval(pc,(sa+sb)/2)
            # On a periodic chart (cylinder, torus) a piece running along
            # the face's own coincident wire edge is on the face although
            # the parity probe is ambiguous there; it must still be
            # emitted, or the wire keeps its own piece key and the shared
            # edge splits into two unmatched copies (a cylinder leg fused
            # onto a torus end meridian). Planar faces keep the probe
            # alone: their abutting rims are relabelled onto one key later
            # by `_occ_shared_rim_keys`.
            if !_brep_uv_in_face(L.edges,f,uvm,tol) &&
                    !((uper>0 || vper>0) &&
                      _brep_uv_on_wire(L.edges,f,pc,uvm,tol))
                # a closed winner edge's trace on a periodic chart (a full
                # circle on a cylinder or torus starting off the face's
                # seam) runs whole periods past the face's band over part
                # of its range; such a piece belongs to the face one
                # period over, where the regions fold it anyway
                (uper>0 || vper>0) || continue
                w=_brep_wrap_uv(uvm,ulo,uper,vlo,vper)
                du=w[1]-uvm[1];dv=w[2]-uvm[2]
                du!=0 || dv!=0 || continue
                base,_=_brep_pc_unneg(pc)
                dv==0 || hasproperty(base,:lin2d) ||
                    hasproperty(base,:spl2d) || continue
                pcw=du==0 ? pc : _brep_shift_pc(pc,-du)
                dv==0 || (pcw=_brep_shift_pc_v(pcw,-dv))
                (_brep_uv_in_face(L.edges,f,w,tol) ||
                 _brep_uv_on_wire(L.edges,f,pcw,w,tol)) || continue
                pc=pcw
            end
            # two degenerate sections can project the same winner-edge piece
            # onto this face — emit it once
            (es.weidx,k) in emitted && continue
            push!(emitted,(es.weidx,k))
            push!(arcs,(pc=pc,t0=sa,t1=sb,
                        key=(:e,W.ctags[es.weidx],ta,tb),crv=es.crv,
                        neg=es.neg,esec=true))
        end
    end
    return arcs
end

# Build the imprint arcs on face f: O's boundary-edge pieces (split by the
# finalized global edge splits) mapped into f's domain, kept where they lie
# strictly inside it and are not already carried by f's own wires or by a
# section arc. Arc keys carry O's canonical curve tag plus the edge span,
# so they match O's own wire pieces for the same edge piece.
function _brep_imprint_arcs(S,O,f,imps,es_O,secs_f,oside,also,tol)
    arcs=NamedTuple[]
    # a periodic face's wires, sections and earlier imprints each sit on one
    # lift of the chart: an imprint piece matches a carrier on any of them
    uper=_brep_uperiod(f.sg)
    ulo=_brep_face_ubase(S.edges,f)
    shifts=uper>0 ? (0.0,uper,-uper) : (0.0,)
    on(pc,uvm,t0,t1)=any(d->_brep_pc_param(pc,(uvm[1]+d,uvm[2]),t0,t1,tol)!==
                            nothing,shifts)
    for im in imps
        e=O.edges[im.eidx]
        pieces=_brep_split_ranges(e.t0,e.t1,get(es_O,im.eidx,Float64[]),tol)
        for (k,(ta,tb)) in enumerate(pieces)
            sa,sb=im.neg ? (-tb,-ta) : (ta,tb)
            uvm=_brep_pc_eval(im.pc,(sa+sb)/2)
            covered=false
            for wire in f.wires,(eidx2,_,epc2) in wire
                e2=S.edges[eidx2]
                _brep_pc_same_carrier(im.pc,epc2,tol) || continue
                on(epc2,uvm,e2.t0,e2.t1) || continue
                covered=true;break
            end
            if !covered
                for sf in secs_f
                    _brep_pc_same_carrier(im.pc,sf.pc,tol) || continue
                    on(sf.pc,uvm,sf.span[1],sf.span[2]) || continue
                    covered=true;break
                end
            end
            # degenerate-section imprints and earlier imprint arcs already
            # carry the coincident trace — a duplicate would fold a region
            # to zero area
            if !covered
                covered=any(ex->_brep_pc_same_carrier(im.pc,ex.pc,tol) &&
                            on(ex.pc,uvm,ex.t0,ex.t1), also)
            end
            if !covered
                covered=any(ex->_brep_pc_same_carrier(im.pc,ex.pc,tol) &&
                            on(ex.pc,uvm,ex.t0,ex.t1), arcs)
            end
            covered && continue
            _brep_uv_in_face(S.edges,f,_brep_wrap_u(uvm,ulo,uper),tol) ||
                continue
            push!(arcs,(pc=im.pc,t0=sa,t1=sb,
                        key=(:e,O.ctags[im.eidx],ta,tb),crv=im.crv,neg=im.neg))
        end
    end
    return arcs
end

# ── union same-domain unification ───────────────────────────────────────────
#
# A fuse glues coplanar faces across operands: kept regions that share a
# result edge on one geometric surface merge into a single face spanning the
# combined domain (two side-by-side boxes yield one spanning face per plane,
# not split pieces). Applied to :union and :intersection — a difference keeps
# its imprint splits (OCC cut does not unify same-domain pieces).

# Can two kept specs merge into one face? Same geometric carrier, same
# outward normal direction, and a representable frame map. Plane pairs map
# affinely; other carriers merge only under identical uv frames (conservative
# — an unmapped merge is left as separate valid faces rather than
# approximated).
function _brep_unifiable(a,b,tol)
    a.sg.occ===b.sg.occ || return false
    if a.sg.occ===:plane
        na=_b3mul(a.sg.axis,Float64(a.sgn))
        nb=_b3mul(b.sg.axis,Float64(b.sgn))
        _b3dist(na,nb)>10tol && return false
        return _brep_planes_coincident(a.sg,b.sg)
    end
    a.sgn==b.sgn || return false
    for k in (:axis,:center,:X,:Y)
        hasproperty(a.sg,k) || continue
        _b3dist(getproperty(a.sg,k),getproperty(b.sg,k))>100tol &&
            return false
    end
    for k in (:radius,:radius1,:radius2,:half_angle,:r1,:r2)
        hasproperty(a.sg,k) || continue
        abs(getproperty(a.sg,k)-getproperty(b.sg,k))>100tol && return false
    end
    if a.sg.occ===:cone
        abs(a.sg.height-b.sg.height)>100tol && return false
    end
    # tensor carriers merge only across one shared patch record — two
    # distinct patches' uv domains are unrelated even when their
    # surfaces coincide
    if hasproperty(a.sg,:patch)
        (hasproperty(b.sg,:patch) && a.sg.patch===b.sg.patch) ||
            return false
    elseif hasproperty(b.sg,:patch)
        return false
    end
    return true
end

# Same-physical-surface certificate for a cross-operand face pair: same
# carrier kind with every geometric parameter equal — the uv frame fields
# (:X,:Y) are chart choices, not surface identity, so rotated frames of one
# cylinder still count; tensor carriers must share one patch record. A
# coincident pair is a same-domain contact, not a Boolean section.
function _brep_sg_identical(a,b,tol)
    a.occ===b.occ || return false
    for k in (:axis,:center)
        hasproperty(a,k) || continue
        _b3dist(getproperty(a,k),getproperty(b,k))>100tol &&
            return false
    end
    # carrier-identity scalar fields: :radius for sphere/cylinder,
    # :r1/:r2 for cone (frustum radii — with the axial :height they fix
    # apex and slope) and torus (spine and tube radii). A torus's :angle
    # and a cylinder's :height are chart extents, not carrier identity.
    for k in (:radius,:radius1,:radius2,:half_angle,:r1,:r2)
        hasproperty(a,k) || continue
        abs(getproperty(a,k)-getproperty(b,k))>100tol && return false
    end
    if a.occ===:cone
        # same apex+frame but a different slant extent is a different cone
        abs(a.height-b.height)>100tol && return false
    end
    if hasproperty(a,:patch)
        (hasproperty(b,:patch) && a.patch===b.patch) || return false
    elseif hasproperty(b,:patch)
        return false
    end
    return true
end

# Merge the kept specs of one edge-connected component into unified faces.
# Every member wire's arcs map into the reference member's uv frame; arcs
# whose edge key is used by more than one member are internal to the merged
# domain and drop out. The remainder is re-traversed and each resulting
# bounded face that overlaps a member region becomes a merged face spec.
function _brep_merge_union_faces(kept,comp,tol,caller)
    ref=kept[comp[1]]
    maps=Dict{Int,Any}(mi => (kept[mi].sg.occ===:plane ?
        _brep_plane_map(ref.sg,kept[mi].sg) : nothing) for mi in comp)
    # Periodic-carrier unwrap: two member pieces of one periodic patch are
    # split by the canonical chart cut — their shared result edge's two
    # pcurve copies sit whole periods apart (the face's own seam edge).
    # OCC unifies them into one face, so place every member's chart at the
    # whole-period offset that lands its shared arcs on an already-placed
    # member's position; the coincident copies then drop as internal below
    # and the merged domain reads contiguously across the seam. Members
    # sharing no key with a placed member keep the canonical chart — any
    # non-coincident shared arcs simply stay boundary (previous behavior).
    uper=_brep_uperiod(ref.sg)
    # interior side of each arc at its stored direction: an outer (CCW)
    # wire puts the region left of a forward traversal, a hole (CW) wire
    # puts it right — used by the sub-span certificate to require both
    # regions on the same side of the shared edge, and by the coincident
    # drop below to certify a wall carried by distinct edges is internal
    # to the merged domain (opposite sides)
    member_side=Dict{Int,Vector{Int}}(
        mi=>Int[(wi==1)==ar.fwd ? 1 : -1
                for (wi,w) in enumerate(kept[mi].wires) for ar in w]
        for mi in comp)
    ushift=Dict{Int,Float64}()
    if uper>0
        ushift[comp[1]]=0.0
        member_arcs=Dict{Int,Vector{NamedTuple}}(
            mi=>NamedTuple[ar for w in kept[mi].wires for ar in w]
            for mi in comp)
        # constant-u ("slit") arcs per member — `(marc base index is the
        # flattened position below)`, u position and v extent in the
        # member's own chart. Two such arcs a whole u-period apart trace
        # the same physical slit line — the members bound the chart cut
        # through distinct edges (a periodic face whose window ends are
        # carried by separate edges, e.g. an imported trimmed periodic
        # face or an imprint on the cut) and share no result-edge key.
        member_cu=Dict{Int,
            Vector{Tuple{Int,NamedTuple,Float64,Float64,Float64,Int}}}(
            mi=>Tuple{Int,NamedTuple,Float64,Float64,Float64,Int}[]
            for mi in comp)
        let flat=0
            for mi in comp
                ai=0
                for ar in member_arcs[mi]
                    flat+=1;ai+=1
                    # lin2d-only: the residual v→t cut below is exact
                    # for a straight uv trace — a curved slit trace
                    # stays conservative (no partner, previous behavior)
                    hasproperty(ar.pc,:lin2d) || continue
                    u0,u1=_brep_pc_urange(ar.pc,ar.t0,ar.t1)
                    abs(u1-u0)<tol || continue
                    v0,v1=_brep_pc_vrange(ar.pc,ar.t0,ar.t1)
                    push!(member_cu[mi],
                          (flat,ar,u0,min(v0,v1),max(v0,v1),
                           member_side[mi][ai]))
                end
            end
        end
        grown=true
        while grown
            grown=false
            for mi in comp
                haskey(ushift,mi) || continue
                si=ushift[mi]
                for (ai,ar) in enumerate(member_arcs[mi])
                    mu=_brep_pc_eval(ar.pc,(ar.t0+ar.t1)/2)
                    for mj in comp
                        mj==mi && continue
                        haskey(ushift,mj) && continue
                        for (bi,br) in enumerate(member_arcs[mj])
                            br.key==ar.key || continue
                            if abs((br.t1-br.t0)-(ar.t1-ar.t0))<tol
                                bu=_brep_pc_eval(br.pc,(br.t0+br.t1)/2)
                                # the two copies of one periodic-edge span
                                # carry identical v; a whole-period u
                                # offset aligns them. When the copies are
                                # not coincident the pair may still be
                                # adjacent pieces of one seam-split span,
                                # so fall through to the junction
                                # certificate below instead of skipping.
                                if abs(bu[2]-mu[2])<=10tol
                                    k=round(Int,(mu[1]+si-bu[1])/uper)
                                    sj=k*uper
                                    if abs(mu[1]+si-(bu[1]+sj))<=10tol
                                        ushift[mj]=sj;grown=true;break
                                    end
                                end
                            end
                            # Sub-span shared key: the canonical u-seam
                            # split cuts one edge piece into adjacent
                            # spans that keep the parent's key and land
                            # in different members — a periodic carrier
                            # whose face wires hold no seam edge (tensor
                            # patch, imported trimmed periodic face)
                            # gives no coincident-span copy to place the
                            # far member through. Two adjacent same-key
                            # sub-spans still certify the period shift:
                            # the only producer of such pairs is the
                            # seam split, so their shared endpoint sits
                            # exactly on a u-seam line — evaluate both
                            # pcurves at the junction and require the
                            # same v at a u a whole number of periods
                            # apart (non-adjacent or overlapping
                            # sub-spans prove nothing and stay
                            # conservative). The members must also bound
                            # the shared edge from the same side — the
                            # two pieces continue through the junction
                            # along one curve, so equal interior sides
                            # put both regions on one side of it and the
                            # union tiles the seam wedge; opposite
                            # senses only touch at the point and a shift
                            # would weld a pinched domain.
                            tj=abs(ar.t1-br.t0)<=tol ? (ar.t1,br.t0) :
                               (abs(br.t1-ar.t0)<=tol ?
                                (ar.t0,br.t1) : nothing)
                            tj===nothing && continue
                            member_side[mi][ai]==
                                member_side[mj][bi] || continue
                            muj=_brep_pc_eval(ar.pc,tj[1])
                            buj=_brep_pc_eval(br.pc,tj[2])
                            abs(buj[2]-muj[2])>10tol && continue
                            k=round(Int,(muj[1]+si-buj[1])/uper)
                            sj=k*uper
                            abs(muj[1]+si-(buj[1]+sj))>10tol &&
                                continue
                            ushift[mj]=sj;grown=true;break
                        end
                    end
                end
                # Slit partners: two members may bound the chart cut
                # through distinct constant-u edges a whole period
                # apart whose v extents overlap — the same physical
                # slit line carried by different edges (an imported
                # trimmed periodic face stores the two window uses as
                # separate edges, or an imprint lies on the cut) — so
                # their domains are contiguous across it. Certify at
                # the overlap midpoint: the two traces must land on one
                # uv point under the candidate whole-period shift. A
                # same-key slit edge is already matched by the loops
                # above.
                for mj in comp
                    mj==mi && continue
                    haskey(ushift,mj) && continue
                    placed=false
                    for (_,sa,ua,va0,va1,sidea) in member_cu[mi],
                        (_,sb,ub,vb0,vb1,sideb) in member_cu[mj]
                        abs(abs(ua-ub)-uper)>10tol && continue
                        # a real slit wall is internal to the union —
                        # the members must bound it from opposite sides
                        sidea==sideb && continue
                        vl=max(va0,vb0);vh=min(va1,vb1)
                        vh-vl>tol || continue
                        vm=(vl+vh)/2
                        ta=_brep_pc_param(sa.pc,(ua,vm),sa.t0,sa.t1,tol)
                        tb=_brep_pc_param(sb.pc,(ub,vm),sb.t0,sb.t1,tol)
                        (ta===nothing || tb===nothing) && continue
                        muj=_brep_pc_eval(sa.pc,ta)
                        buj=_brep_pc_eval(sb.pc,tb)
                        abs(muj[2]-buj[2])>10tol && continue
                        k=round(Int,(muj[1]+si-buj[1])/uper)
                        sj=k*uper
                        abs(muj[1]+si-(buj[1]+sj))>10tol && continue
                        ushift[mj]=sj;grown=true;placed=true;break
                    end
                    placed && break
                end
            end
        end
    end
    if get(ENV,"BREP_DEBUG_UNWRAP","")!="" && uper>0
        unplaced=[mi for mi in comp if !haskey(ushift,mi)]
        println("DBGUNWRAP comp=$comp uper=$uper ushift=$ushift unplaced=$unplaced")
        for mi in comp, (wi,w) in enumerate(kept[mi].wires), ar in w
            mu=_brep_pc_eval(ar.pc,(ar.t0+ar.t1)/2)
            println("DBGUNWRAP   m$mi w$wi key=$(ar.key) t=($(ar.t0),$(ar.t1)) " *
                    "vt=($(ar.vt0),$(ar.vt1)) uvmid=$(round.(mu,digits=4)) neg=$(ar.neg)")
        end
    end
    marcs=NamedTuple[]
    test_arcs=NamedTuple[]
    member_cycles=Vector{Vector{Vector{Tuple{Int,Bool}}}}()
    keylocs=Dict{Any,Vector{Tuple{Int,Int}}}()   # key -> [(member, marcs idx)]
    marc_member=Int[]                            # marcs idx -> member
    for mi in comp
        mp=maps[mi]
        sj=get(ushift,mi,0.0)
        cycs=Vector{Tuple{Int,Bool}}[]
        for w in kept[mi].wires
            cy=Tuple{Int,Bool}[]
            for ar in w
                rec=ar
                if mp!==nothing
                    mpc,flip=_brep_map_pc(ar.pc,mp)
                    a0=ar.t0;a1=ar.t1
                    if flip
                        a0=-ar.t1;a1=-ar.t0
                    end
                    n2=xor(ar.neg,flip)
                    rec=(key=ar.key,fwd=ar.fwd,pc=mpc,t0=a0,t1=a1,
                         crv=ar.crv,vt0=(n2 ? -a1 : a0),
                         vt1=(n2 ? -a0 : a1),neg=n2)
                elseif sj!=0.0
                    # `_brep_shift_pc` subtracts its argument from the
                    # evaluated u — negate to land the arc at +sj
                    rec=(key=ar.key,fwd=ar.fwd,
                         pc=_brep_shift_pc(ar.pc,-sj),
                         t0=ar.t0,t1=ar.t1,crv=ar.crv,
                         vt0=ar.vt0,vt1=ar.vt1,neg=ar.neg)
                end
                push!(test_arcs,rec)
                push!(cy,(length(test_arcs),ar.fwd))
                push!(marcs,merge(rec,(a=0,b=0)))
                push!(marc_member,mi)
                push!(get!(Vector{Tuple{Int,Int}},keylocs,ar.key),
                      (mi,length(marcs)))
            end
            push!(cycs,cy)
        end
        push!(member_cycles,cycs)
    end
    isempty(marcs) && return [kept[mi] for mi in comp]
    # An arc is internal to the merged domain only when another member uses
    # the same edge over the same uv segment. Period-shifted copies of a
    # periodic seam edge share the key at different uv positions; they are
    # distinct domain boundaries and must be kept, or the merged region would
    # wrap the seam and lose its planar cycle representation — unless the
    # members were unwrapped onto one contiguous domain above, which lands
    # the copies at the same uv so they cancel like any shared edge.
    keeparc=trues(length(marcs))
    for lst in values(keylocs)
        length(lst)>1 || continue
        for x in 1:length(lst), y in x+1:length(lst)
            mi,ix=lst[x];mj,iy=lst[y]
            mi==mj && continue
            ax=marcs[ix];ay=marcs[iy]
            abs((ax.t1-ax.t0)-(ay.t1-ay.t0))<tol || continue
            mx=_brep_pc_eval(ax.pc,(ax.t0+ax.t1)/2)
            my=_brep_pc_eval(ay.pc,(ay.t0+ay.t1)/2)
            if hypot(mx[1]-my[1],mx[2]-my[2])>=tol
                # One edge crossing the chart (u varies along it) used by
                # two members whole periods apart: the unwrap placed them on
                # different lifts, so their union wraps around the carrier
                # (a band cut by two seams of coaxial cylinders) and has no
                # planar domain. Keep the members as separate faces.
                if uper>0 && abs(mx[2]-my[2])<10tol &&
                        abs(mx[1]-my[1])>uper/2
                    u0,u1=_brep_pc_urange(ax.pc,ax.t0,ax.t1)
                    u1-u0>=tol && return [kept[mi] for mi in comp]
                end
                continue
            end
            keeparc[ix]=keeparc[iy]=false
        end
    end
    # The same physical wall may reach the merge through distinct edges —
    # a periodic face whose window ends are stored as separate edges, an
    # imprint lying on a boundary, or a seam slit carried by non-lin2d
    # pcurves the overlap pass below cannot cut. Two such arcs bound one
    # uv segment as an internal wall only when the members' regions lie
    # on opposite sides of it — sample each member's domain on both
    # sides of the coincident midpoint (the member_cycles polygon is
    # already in this reference chart, so no map bookkeeping is needed);
    # equal-side or uncovered coincidences stay boundary.
    cpos=Dict{Int,Int}(mi=>k for (k,mi) in enumerate(comp))
    in_member=function(mpos,uv)
        cycs=member_cycles[mpos]
        _brep_cycle_inside(test_arcs,cycs[1],uv,tol) || return false
        any(h->_brep_cycle_inside(test_arcs,h,uv,tol),cycs[2:end]) &&
            return false
        return true
    end
    side_of=function(mpos,uv,n)
        off=100tol
        pin=(uv[1]+n[1]*off,uv[2]+n[2]*off)
        pout=(uv[1]-n[1]*off,uv[2]-n[2]*off)
        in_member(mpos,pin) && return 1
        in_member(mpos,pout) && return -1
        return 0
    end
    for i in 1:length(marcs)-1, j in i+1:length(marcs)
        mi=marc_member[i];mj=marc_member[j]
        mi==mj && continue
        ax=marcs[i];ay=marcs[j]
        ax.key==ay.key && continue
        abs((ax.t1-ax.t0)-(ay.t1-ay.t0))<tol || continue
        mx=_brep_pc_eval(ax.pc,(ax.t0+ax.t1)/2)
        my=_brep_pc_eval(ay.pc,(ay.t0+ay.t1)/2)
        hypot(mx[1]-my[1],mx[2]-my[2])<tol || continue
        d=_brep_pc_tangent(ax.pc,(ax.t0+ax.t1)/2)
        L=hypot(d[1],d[2]);L<tol && continue
        n=(-d[2]/L,d[1]/L)
        sa=side_of(cpos[mi],mx,n)
        sb=side_of(cpos[mj],mx,n)
        (sa==0 || sb==0 || sa==sb) && continue
        keeparc[i]=keeparc[j]=false
    end
    # Different-edge slit partners: two uses of one physical slit line
    # carried by distinct edges land coincident once the members are
    # unwrapped — the shared part is internal to the unified domain.
    # The overlap drops; each use's residual ends stay boundary (the
    # slit arcs are lin2d by the partner certificate, so the residual
    # v→parameter cut is exact).
    extra_marcs=NamedTuple[]
    if uper>0 && !isempty(member_cu)
        drop_iv=Dict{Int,Vector{Tuple{Float64,Float64}}}()
        for (ix,mi) in enumerate(comp),jx in ix+1:length(comp)
            mj=comp[jx]
            si=get(ushift,mi,0.0);sjb=get(ushift,mj,0.0)
            for (fi,sa,ua,va0,va1,sidea) in member_cu[mi],
                (fj,sb,ub,vb0,vb1,sideb) in member_cu[mj]
                sa.key==sb.key && continue
                # only a wall bounded by the two members from opposite
                # sides is internal to the merged domain
                sidea==sideb && continue
                vl=max(va0,vb0);vh=min(va1,vb1)
                vh-vl>tol || continue
                # the partner copies land coincident only when both
                # members were placed consistently — a member that
                # failed to place leaves its arc's u a whole period
                # off, where the pair can stay boundary as before
                abs(ua+si-(ub+sjb))>10tol && continue
                push!(get!(Vector{Tuple{Float64,Float64}},drop_iv,fi),
                      (vl,vh))
                push!(get!(Vector{Tuple{Float64,Float64}},drop_iv,fj),
                      (vl,vh))
            end
        end
        for (ix,ivs) in drop_iv
            keeparc[ix] || continue
            ar=marcs[ix]
            o,d=ar.pc.lin2d
            v0,v1=_brep_pc_vrange(ar.pc,ar.t0,ar.t1)
            sort!(ivs)
            res=Tuple{Float64,Float64}[]
            cur=v0
            for (dl,dh) in ivs
                dl-cur>tol && push!(res,(cur,dl))
                cur=max(cur,dh)
            end
            v1-cur>tol && push!(res,(cur,v1))
            keeparc[ix]=false
            for (rl,rh) in res
                rh-rl>tol || continue
                ta=(rl-o[2])/d[2];tb=(rh-o[2])/d[2]
                q0,q1=minmax(ta,tb)
                (q0>=ar.t0-tol && q1<=ar.t1+tol) || continue
                f0=(q0-ar.t0)/(ar.t1-ar.t0)
                f1=(q1-ar.t0)/(ar.t1-ar.t0)
                push!(extra_marcs,
                      (key=ar.key,fwd=ar.fwd,pc=ar.pc,t0=q0,t1=q1,
                       crv=ar.crv,
                       vt0=ar.vt0+f0*(ar.vt1-ar.vt0),
                       vt1=ar.vt0+f1*(ar.vt1-ar.vt0),
                       neg=ar.neg,a=0,b=0))
            end
        end
    end
    marcs=marcs[keeparc]
    append!(marcs,extra_marcs)
    if isempty(marcs)
        # every member arc was claimed by another member at the same uv —
        # the members cover one identical domain (a duplicate split), so
        # the unified result is a single face carrying the union of the
        # members' cell memberships, like OCC's same-domain merge
        spec=(sg=ref.sg,sgn=ref.sgn,wires=ref.wires,stag=ref.stag)
        hasproperty(ref,:sev) && (spec=merge(spec,(sev=ref.sev,)))
        if hasproperty(ref,:uses)
            uses=Tuple{UInt64,Int}[]
            for mi in comp, u in kept[mi].uses
                u in uses || push!(uses,u)
            end
            spec=merge(spec,(uses=uses,))
        end
        return [spec]
    end
    pts=Tuple{Float64,Float64}[]
    for ar in marcs
        push!(pts,_brep_pc_eval(ar.pc,ar.t0))
        push!(pts,_brep_pc_eval(ar.pc,ar.t1))
    end
    nodes,idx=_brep_uv_nodes(pts,tol)
    narcs=[merge(ar,(a=idx[2i-1],b=idx[2i])) for (i,ar) in enumerate(marcs)]
    cycles=_brep_uv_arrange(narcs,length(nodes),tol,caller)
    areas=[_brep_cycle_area(narcs,cy) for cy in cycles]
    # merged-domain containment: inside a member's outer wire (cycs[1]) and
    # outside its hole wires
    in_merged=function(uv)
        for cycs in member_cycles
            isempty(cycs) && continue
            _brep_cycle_inside(test_arcs,cycs[1],uv,tol) || continue
            any(h->_brep_cycle_inside(test_arcs,h,uv,tol),cycs[2:end]) ||
                return true
        end
        return false
    end
    pos=[i for i in eachindex(cycles) if areas[i]>tol^2]
    neg=[i for i in eachindex(cycles) if areas[i]<-tol^2]
    for i in eachindex(cycles)
        abs(areas[i])<=tol^2 && throw(ErrorException(
            "$caller: degenerate zero-area wire in Boolean face merge"))
    end
    samples=[_brep_cycle_sample(narcs,cycles[i],areas[i],tol,caller)
             for i in eachindex(cycles)]
    smallest_containing=function(uv,excl)
        best=0;ba=Inf
        for p in pos
            p==excl && continue
            abs(areas[p])<ba || continue
            _brep_cycle_inside(narcs,cycles[p],uv,tol) || continue
            best=p;ba=abs(areas[p])
        end
        best
    end
    out=NamedTuple[]
    for c in pos
        in_merged(samples[c]) || continue
        wires=[ [(key=narcs[i].key,fwd=fwd,pc=narcs[i].pc,
                  t0=narcs[i].t0,t1=narcs[i].t1,crv=narcs[i].crv,
                  vt0=narcs[i].vt0,vt1=narcs[i].vt1,neg=narcs[i].neg)
                for (i,fwd) in cycles[c]] ]
        for h in neg
            d=smallest_containing(samples[h],0)
            d==0 && continue
            parent=smallest_containing(samples[d],d)
            parent==c || continue
            push!(wires,[(key=narcs[i].key,fwd=fwd,pc=narcs[i].pc,
                          t0=narcs[i].t0,t1=narcs[i].t1,crv=narcs[i].crv,
                          vt0=narcs[i].vt0,vt1=narcs[i].vt1,neg=narcs[i].neg)
                         for (i,fwd) in cycles[h]])
        end
        spec=(sg=ref.sg,sgn=ref.sgn,wires=wires,stag=ref.stag)
        hasproperty(ref,:sev) && (spec=merge(spec,(sev=ref.sev,)))
        if hasproperty(ref,:uses)
            # N-way specs keep their cell memberships — the merged face
            # carries the union of its members' uses
            uses=Tuple{UInt64,Int}[]
            for mi in comp, u in kept[mi].uses
                u in uses || push!(uses,u)
            end
            spec=merge(spec,(uses=uses,))
        end
        push!(out,spec)
    end
    return out
end

# Are two arcs the two uses of one seam edge — constant-u traces a whole
# chart period apart?
function _brep_seam_pair(a,b,uper,tol)
    uper>0 || return false
    (hasproperty(a.pc,:lin2d) && hasproperty(b.pc,:lin2d)) || return false
    a0,a1=_brep_pc_urange(a.pc,a.t0,a.t1)
    b0,b1=_brep_pc_urange(b.pc,b.t0,b.t1)
    (abs(a1-a0)<tol && abs(b1-b0)<tol) || return false
    return abs(abs(a0-b0)-uper)<=10tol
end

# A straight constant-u trace (along a cylinder's axis, like a seam).
function _brep_const_u_arc(a,tol)
    hasproperty(a.pc,:lin2d) || return false
    u0,u1=_brep_pc_urange(a.pc,a.t0,a.t1)
    return abs(u1-u0)<tol
end

# The same for the second periodic direction: constant-v traces a whole tube
# turn apart are the two uses of a torus's v seam.
function _brep_seam_pair_v(a,b,vper,tol)
    vper>0 || return false
    (hasproperty(a.pc,:lin2d) && hasproperty(b.pc,:lin2d)) || return false
    a0,a1=_brep_pc_vrange(a.pc,a.t0,a.t1)
    b0,b1=_brep_pc_vrange(b.pc,b.t0,b.t1)
    (abs(a1-a0)<tol && abs(b1-b0)<tol) || return false
    return abs(abs(a0-b0)-vper)<=10tol
end

# Kept pieces cut from coaxial equal-radius cylinders charted from different
# centres along the axis, with the same seam and senses, are one carrier
# whose charts differ by a v translation. Moving them onto the first such
# piece's record lets `_brep_unifiable` see the one carrier, so the merge
# glues them like OCC's same-domain unification. Rotated or reversed charts
# keep their own records and their pieces stay separate faces.
function _brep_cylinder_rechart(kept,tol)
    out=kept
    for (i,s) in enumerate(kept)
        s.sg.occ===:cylinder || continue
        for r in 1:i-1
            ref=out[r].sg
            ref.occ===:cylinder || continue
            _brep_cylinders_coincident(ref,s.sg) || continue
            _b3dist(ref.center,s.sg.center)<=100tol && break
            (_b3dist(ref.X,s.sg.X)<=100tol && _b3dist(ref.Y,s.sg.Y)<=100tol &&
             _b3dist(ref.axis,s.sg.axis)<=100tol) || continue
            mp=_brep_cylinder_map(ref,s.sg)
            mp.b[1]==0.0 || continue
            wires=[[merge(ar,(pc=first(_brep_map_pc(ar.pc,mp)),)) for ar in w]
                   for w in s.wires]
            out===kept && (out=copy(kept))
            out[i]=merge(s,(sg=ref,wires=wires))
            break
        end
    end
    return out
end

function _brep_unify_union(kept,tol,caller;same_uses::Bool=false)
    kept=_brep_cylinder_rechart(kept,tol)
    reps=Int[];gid=zeros(Int,length(kept))
    for (i,s) in enumerate(kept)
        j=findfirst(reps) do r
            _brep_unifiable(kept[r],s,tol) &&
                (!same_uses || Set(kept[r].uses)==Set(s.uses))
        end
        j===nothing && (push!(reps,i);j=length(reps))
        gid[i]=j
    end
    out=NamedTuple[]
    for g in eachindex(reps)
        mem=findall(==(g),gid)
        if length(mem)==1
            push!(out,kept[mem[1]]);continue
        end
        # connected components via shared result-edge keys
        uf=Dict{Int,Int}(mi=>mi for mi in mem)
        findr=function(x)
            while uf[x]!=x; uf[x]=uf[uf[x]];x=uf[x] end
            x
        end
        uperg=_brep_uperiod(kept[reps[g]].sg)
        # A torus face is cut along two seams that cross; its pieces around
        # that crossing cannot be laid out on one chart, and OpenCASCADE
        # leaves them as separate faces in a fuse too (a box fused with a
        # torus poking through an edge has four torus faces in Gmsh
        # 4.15.2). They are never continued across either seam.
        vperg=_brep_vperiod(kept[reps[g]].sg)
        split_seams=same_uses || vperg>0
        keyowner=Dict{Any,Tuple{Int,Any}}()
        for mi in mem,w in kept[mi].wires,ar in w
            o=get(keyowner,ar.key,nothing)
            if o===nothing
                keyowner[ar.key]=(mi,ar)
            else
                # the two uses of the carrier's own seam edge bound the
                # chart from opposite ends. Only a fuse continues a face
                # across its seam (Gmsh simplifies fuse results —
                # `Geometry.OCCBooleanSimplify` — and nothing else); a
                # common keeps the pieces on either side as separate faces
                # sharing the seam edge, like OCC's
                split_seams && _brep_seam_pair(o[2],ar,uperg,tol) && continue
                _brep_seam_pair_v(o[2],ar,vperg,tol) && continue
                # nor does a common glue across the seam a coaxial partner
                # imprinted inside the shared region: OCC's common keeps the
                # partner's seam edge, so the region stays two faces
                same_uses && uperg>0 && _brep_const_u_arc(ar,tol) &&
                    _brep_const_u_arc(o[2],tol) && continue
                ra,rb=findr(mi),findr(o[1])
                ra!=rb && (uf[ra]=rb)
            end
        end
        # slit partners carry no shared key: two members may bound the
        # periodic chart cut through distinct constant-u edges a whole
        # u-period apart (a periodic face whose window ends are stored
        # as separate edges — e.g. an imported trimmed periodic face —
        # or an imprint lying on the cut). The traces are the same
        # physical slit line, so whenever their v extents overlap AND
        # the members bound them from opposite sides — a real slit wall
        # is internal — the members' domains are contiguous across the
        # slit: group them. Same-side traces are duplicate-domain
        # artifacts the merge certificates reject anyway.
        if uperg>0
            for (ix,mi) in enumerate(mem),jx in ix+1:length(mem)
                mj=mem[jx]
                findr(mi)==findr(mj) && continue
                hit=false
                for (wi,wa) in enumerate(kept[mi].wires),aa in wa
                    hasproperty(aa.pc,:lin2d) || continue
                    ua0,ua1=_brep_pc_urange(aa.pc,aa.t0,aa.t1)
                    abs(ua1-ua0)<tol || continue
                    va0,va1=_brep_pc_vrange(aa.pc,aa.t0,aa.t1)
                    sa=(wi==1)==aa.fwd ? 1 : -1
                    for (wj,wb) in enumerate(kept[mj].wires),bb in wb
                        hasproperty(bb.pc,:lin2d) || continue
                        ub0,ub1=_brep_pc_urange(bb.pc,bb.t0,bb.t1)
                        abs(ub1-ub0)<tol || continue
                        abs(abs(ua0-ub0)-uperg)>10tol && continue
                        # one seam edge used on both sides is no slit pair
                        split_seams && aa.key==bb.key && continue
                        vb0,vb1=_brep_pc_vrange(bb.pc,bb.t0,bb.t1)
                        min(va1,vb1)-max(va0,vb0)>tol || continue
                        sb=(wj==1)==bb.fwd ? 1 : -1
                        sa==sb && continue
                        hit=true;break
                    end
                    hit && break
                end
                hit && (uf[findr(mi)]=findr(mj))
            end
        end
        comps=Dict{Int,Vector{Int}}()
        for mi in mem
            push!(get!(Vector{Int},comps,findr(mi)),mi)
        end
        # components emit in first-face order — `Dict` iteration order
        # would make result order depend on the runtime's hashing
        for comp in sort!(collect(values(comps));by=minimum)
            if length(comp)==1
                push!(out,kept[comp[1]])
            else
                append!(out,_brep_merge_union_faces(kept,comp,tol,caller))
            end
        end
    end
    out=_brep_merge_edge_pieces(out,tol,caller)
    return out
end

# affine map v_new → v_old between two result curves on one carrier, or
# nothing when the carrier kinds do not afford one (degenerate/bspline)
function _brep_canonical_map(cm,cc,vm0,tol)
    if cc.kind===:line
        cm.kind===:line || return nothing
        dc2=_b3dot(cc.d,cc.d)
        α=_b3dot(cm.d,cc.d)/dc2
        β=_b3dot(_b3(cm.o,cc.o),cc.d)/dc2
        return α,β
    elseif cc.kind===:circle && cm.kind===:circle
        _b3dist(cm.c,cc.c)<100tol || return nothing
        abs(cm.r-cc.r)<100tol || return nothing
        nn=_b3dot(cm.n,cc.n)
        (abs(abs(nn)-1)>100tol) && return nothing
        α=nn>0 ? 1.0 : -1.0
        pA=_brep_curve_eval(cm,vm0)
        θA=_brep_curve_param(cc,pA,α*vm0)
        θA===nothing && return nothing
        return α,θA-α*vm0
    elseif cc.kind===:ellipse && cm.kind===:ellipse
        # same angular convention as circles — the metric check gates the
        # shared carrier; matched radii keep the map affine
        _brep_same_curve3d(cm,cc,tol) || return nothing
        (abs(cm.rx-cc.rx)<100tol && abs(cm.ry-cc.ry)<100tol) ||
            return nothing
        nn=_b3dot(cm.n,cc.n)
        (abs(abs(nn)-1)>100tol) && return nothing
        α=nn>0 ? 1.0 : -1.0
        pA=_brep_curve_eval(cm,vm0)
        θA=_brep_curve_param(cc,pA,α*vm0)
        θA===nothing && return nothing
        return α,θA-α*vm0
    elseif cc.kind===:bspline && cm.kind===:bspline
        # one shared evaluator → the same parameter is the canonical map;
        # distinct evaluators stay unmerged (conservative)
        cm.curve===cc.curve || return nothing
        return 1.0,0.0
    end
    return nothing
end

# Fuse piece-edges: result-edge keys on one carrier sharing a 3-D endpoint
# and bounded by the same pair of faces merge into a single edge (OCC's
# same-domain edge gluing — the vertex between two collinear pieces of one
# boundary is not a result vertex). Every arc keyed to a member is relabeled
# into the canonical edge's parametrization, then consecutive arcs of one
# key inside a wire join.
# Authoritative endpoints survive canonical reparametrization and piece joins.
function _brep_piece_vertex(spec,ar,t)
    t==ar.vt0 && hasproperty(ar,:v0) && return ar.v0
    t==ar.vt1 && hasproperty(ar,:v1) && return ar.v1
    if hasproperty(spec,:sev) && spec.sev!==nothing &&
            ar.key isa Tuple && length(ar.key)>=2 && ar.key[1]===:s &&
            1<=ar.key[2]<=length(spec.sev)
        edge=spec.sev[ar.key[2]]
        t==edge.t0 && edge.v0!==nothing && return edge.v0
        t==edge.t1 && edge.v1!==nothing && return edge.v1
    end
    return _brep_vertex_eval(ar.crv,t)
end

function _brep_record_piece_vertices!(vertices,ei,spec,ar,curve)
    # Relabeled rim partners can use foreign parameters on another evaluator.
    ar.crv===curve || return nothing
    lo,hi=minmax(ar.vt0,ar.vt1)
    p0=_brep_piece_vertex(spec,ar,lo)
    p1=_brep_piece_vertex(spec,ar,hi)
    old=get(vertices,ei,nothing)
    vertices[ei]=old===nothing ? (t0=lo,t1=hi,v0=p0,v1=p1) :
        (t0=min(lo,old.t0),t1=max(hi,old.t1),
         v0=lo<old.t0 ? p0 : old.v0,v1=hi>old.t1 ? p1 : old.v1)
    return nothing
end

function _brep_merge_edge_pieces(kept,tol,caller)
    # Use the same anchored vertices as result materialization. A fitted
    # section can miss its operand-edge pierce by more than the weld tolerance.
    endpoint=_brep_piece_vertex
    scale=1.0
    for s in kept,w in s.wires,ar in w
        for t in (ar.vt0,ar.vt1)
            p=endpoint(s,ar,t)
            scale=max(scale,abs(p[1]),abs(p[2]),abs(p[3]))
        end
    end
    tol3=1e-9*scale
    keyfaces=Dict{Any,Set{Int}}()
    keyrep=Dict{Any,NamedTuple}()
    # every key whose span ends at a junction point — a junction used by a
    # third edge key is a real degree-3+ vertex, not a removable piece split
    junction=Dict{NTuple{3,Float64},Set{Any}}()
    jpts=NTuple{3,Float64}[]
    for (fi,s) in enumerate(kept),w in s.wires,ar in w
        push!(get!(Set{Int},keyfaces,ar.key),fi)
        haskey(keyrep,ar.key) ||
            (keyrep[ar.key]=(crv=ar.crv,vt0=ar.vt0,vt1=ar.vt1,
                p0=endpoint(s,ar,ar.vt0),p1=endpoint(s,ar,ar.vt1)))
        for tt in (ar.vt0,ar.vt1)
            p=endpoint(s,ar,tt)
            i=findfirst(q->_b3dist(q,p)<tol3,jpts)
            i===nothing && (push!(jpts,p);i=length(jpts))
            push!(get!(Set{Any},junction,jpts[i]),ar.key)
        end
    end
    ks=collect(keys(keyrep))
    uf=Dict{Any,Any}(k=>k for k in ks)
    function findk(k)
        r=k
        while uf[r]!=r; r=uf[r] end
        uf[k]=r
        return r
    end
    for i in eachindex(ks), j in i+1:length(ks)
        k1,k2=ks[i],ks[j]
        keyfaces[k1]==keyfaces[k2] || continue
        r1,r2=keyrep[k1],keyrep[k2]
        _brep_same_curve3d(r1.crv,r2.crv,tol) || continue
        # a junction pairing one piece's domain-start to the other's
        # domain-end on the same bounded evaluator is the carrier's own
        # periodic wrap, not a removable vertex: the merged edge would
        # span the whole closed domain and appear twice in one wire
        wrap=false
        if r1.crv.kind===:bspline && r1.crv.curve===r2.crv.curve
            blo,bhi=_model_occ_curve_bounds(r1.crv.curve)
            if bhi>blo
                for (s1,p1) in ((r1.vt0,r1.p0),(r1.vt1,r1.p1)),
                    (s2,p2) in ((r2.vt0,r2.p0),(r2.vt1,r2.p1))
                    _b3dist(p1,p2)<tol3 || continue
                    ((abs(s1-blo)<tol3 && abs(s2-bhi)<tol3) ||
                     (abs(s1-bhi)<tol3 && abs(s2-blo)<tol3)) &&
                        (wrap=true;break)
                end
            end
        end
        # a closed ellipse keeps its vertex at its own origin (OpenCASCADE's
        # intersection ellipse; Gmsh 4.15.2 keeps it in a fuse of crossed
        # cylinders)
        if !wrap && r1.crv.kind===:ellipse && r2.crv.kind===:ellipse
            for (s1,p1) in ((r1.vt0,r1.p0),(r1.vt1,r1.p1)),
                (_,p2) in ((r2.vt0,r2.p0),(r2.vt1,r2.p1))
                _b3dist(p1,p2)<tol3 || continue
                m=mod(s1,_OCC_TWO_PI)
                (m<tol || _OCC_TWO_PI-m<tol) && (wrap=true;break)
            end
        end
        wrap && continue
        adj=false
        for p in (r1.p0,r1.p1), p2 in (r2.p0,r2.p1)
            _b3dist(p,p2)<tol3 || continue
            i=findfirst(q->_b3dist(q,p)<tol3,jpts)
            # merge through this junction only when no third key ends there
            if i!==nothing && issubset(junction[jpts[i]],Set{Any}((k1,k2)))
                adj=true;break
            end
        end
        adj || continue
        # every member must afford an affine map onto the root's carrier —
        # otherwise the pieces stay distinct rather than misparametrized
        findk(k1)==findk(k2) && continue
        uf[findk(k1)]=findk(k2)
    end
    # components → canonical (root) key; verify affine maps for all members
    comps=Dict{Any,Vector{Any}}()
    for k in ks
        push!(get!(Vector{Any},comps,findk(k)),k)
    end
    canon=Dict{Any,Tuple{Any,Float64,Float64}}()   # key → (root,α,β)
    for (root,mem) in comps
        length(mem)>1 || continue
        cc=keyrep[root].crv
        maps=NamedTuple[]
        ok=true
        for k in mem
            r=keyrep[k]
            ab=_brep_canonical_map(r.crv,cc,r.vt0,tol)
            ab===nothing && (ok=false;break)
            push!(maps,(k=k,α=ab[1],β=ab[2]))
        end
        ok || continue
        # a closed conic's canonical map is unique only mod 2π — members
        # meeting the root through the parametrization seam must unwrap onto
        # the covered span or their canonical intervals stay disjoint
        per=cc.kind in (:circle,:ellipse) ? _OCC_TWO_PI : 0.0
        covered=Tuple{Float64,Float64}[]
        iroot=findfirst(mp->mp.k==root,maps)
        if iroot===nothing
            mp=maps[1];r=keyrep[mp.k]
            push!(covered,minmax(mp.α*r.vt0+mp.β,mp.α*r.vt1+mp.β))
        else
            mp=maps[iroot];r=keyrep[root]
            push!(covered,minmax(mp.α*r.vt0+mp.β,mp.α*r.vt1+mp.β))
        end
        # A closed curve cut into pieces meets the covered span at both ends
        # once the last piece is placed; of the touching lifts, the one
        # joining through a removable junction (no key outside this
        # component ends there) keeps the real vertex — where a face's seam
        # line meets the curve — as the merged edge's end.
        memset=Set{Any}(mem)
        removable=function(t)
            p=_brep_curve_eval(cc,t)
            i=findfirst(q->_b3dist(q,p)<tol3,jpts)
            return i!==nothing && issubset(junction[jpts[i]],memset)
        end
        for mp in maps
            α,β=mp.α,mp.β
            if per>0 && mp.k!=root
                r=keyrep[mp.k]
                lo,hi=minmax(α*r.vt0+β,α*r.vt1+β)
                bg=Inf;bk=0;brem=false
                for ks in (-2,-1,0,1,2)
                    l2=lo+ks*per;h2=hi+ks*per
                    g=Inf;tp=l2
                    for (cl,ch) in covered
                        gg=l2>ch ? l2-ch : (h2<cl ? cl-h2 : 0.0)
                        gg<g && (g=gg;tp=abs(l2-ch)<=abs(h2-cl) ? l2 : h2)
                    end
                    rem=g<=tol && removable(tp)
                    if g<bg-tol || (g<=bg+tol && rem && !brem)
                        bg=g;bk=ks;brem=rem
                    end
                end
                β+=bk*per
                push!(covered,(lo+bk*per,hi+bk*per))
            end
            canon[mp.k]=(root,α,β)
        end
    end
    isempty(canon) && return kept
    out=NamedTuple[]
    for s in kept
        # join consecutive arc-uses of one merged edge inside a wire: the
        # chain links exit parameter to entry parameter (each is t0 or t1
        # depending on traversal direction)
        exitp(ar)=ar.fwd ? ar.t1 : ar.t0
        entryp(ar)=ar.fwd ? ar.t0 : ar.t1
        joinable(last,rec)=last.key==rec.key && last.neg==rec.neg &&
            last.fwd==rec.fwd && _brep_pc_same_carrier(last.pc,rec.pc,tol) &&
            (abs(exitp(last)-entryp(rec))<tol ||
             # seam-unwrapped canonical pieces meet end-to-start in stored
             # parameters independent of the traversal flag convention
             abs(last.t1-rec.t0)<tol || abs(rec.t1-last.t0)<tol)
        join(last,rec)=(key=last.key,fwd=last.fwd,pc=last.pc,
                        t0=min(last.t0,rec.t0),t1=max(last.t1,rec.t1),
                        crv=last.crv,vt0=min(last.vt0,rec.vt0),
                        vt1=max(last.vt1,rec.vt1),neg=last.neg,
                        v0=last.vt0<=rec.vt0 ? last.v0 : rec.v0,
                        v1=last.vt1>=rec.vt1 ? last.v1 : rec.v1)
        wires=Vector{NamedTuple}[]
        for w in s.wires
            nw=NamedTuple[]
            for ar in w
                p0=endpoint(s,ar,ar.vt0);p1=endpoint(s,ar,ar.vt1)
                c=get(canon,ar.key,nothing)
                rec=ar
                if c!==nothing
                    root,α,β=c
                    # canonical param u = α·t_member + β, so the merged
                    # pcurve in u composes the member pcurve with the
                    # inverse map t = (u−β)/α — negated for a neg arc,
                    # whose stored pcurve takes s = −t_member
                    γ,δ=ar.neg ? (-1/α,β/α) : (1/α,-β/α)
                    vlo,vhi=minmax(α*ar.vt0+β,α*ar.vt1+β)
                    pc2,f=_brep_pc_reparam(ar.pc,γ,δ,tol,caller)
                    # `fwd` is a traversal flag in the arc's stored
                    # parameters — the affine map from member to canonical
                    # stored params changes sign whenever the neg flags or
                    # α differ, so the traversal flag composes with it
                    fwd2=xor(ar.fwd,α<0,ar.neg,f)
                    rec= f ? (key=root,fwd=fwd2,pc=pc2,t0=-vhi,t1=-vlo,
                              crv=keyrep[root].crv,vt0=vlo,vt1=vhi,neg=true) :
                             (key=root,fwd=fwd2,pc=pc2,t0=vlo,t1=vhi,
                              crv=keyrep[root].crv,vt0=vlo,vt1=vhi,neg=false)
                    α<0 && ((p0,p1)=(p1,p0))
                end
                rec=merge(rec,(v0=p0,v1=p1))
                if !isempty(nw) && joinable(nw[end],rec)
                    nw[end]=join(nw[end],rec)
                else
                    push!(nw,rec)
                end
            end
            # the cycle may wrap: the last piece joins the first
            if length(nw)>1 && joinable(nw[end],nw[1])
                nw[1]=join(nw[end],nw[1])
                pop!(nw)
            end
            push!(wires,nw)
        end
        spec=(sg=s.sg,sgn=s.sgn,wires=wires,stag=s.stag)
        hasproperty(s,:uses) && (spec=merge(spec,(uses=s.uses,)))
        hasproperty(s,:sev) && (spec=merge(spec,(sev=s.sev,)))
        push!(out,spec)
    end
    return out
end

# ── the driver ──────────────────────────────────────────────────────────────

# Sections + trims + edge splits + imprints + per-face kept regions, for both
# operands. Returns the kept face specs: (sg, sgn, wires) — wires are
# traversal-ordered cycles of arc-uses (key,fwd,pc,t0,t1,crv,vt0,vt1,neg).
function _brep_collect_faces(m::GeoModel,op::Symbol,ta::Int,tb::Int,caller)
    tol=_BREP_TOL
    A=_brep_extract(m,ta,caller)
    B=_brep_extract(m,tb,caller)
    # coincident (same-domain) plane pairs produce no section — their wires
    # imprint into each other's domain instead
    coinc=Tuple{Int,Int}[]
    sections=NamedTuple[]
    trim_cache=IdDict()
    for (ia,fa) in enumerate(A.faces),(ib,fb) in enumerate(B.faces)
        if _brep_faces_coincident(fa.sg,fb.sg)
            push!(coinc,(ia,ib));continue
        end
        _brep_faces_apart(A,fa,B,fb,trim_cache) && continue
        for s in _brep_face_sections(fa,fb,caller;Sa=A,Sb=B)
            # trim each section on both faces; intersect the kept span sets
            spansA=_brep_trim_section(A,fa,s.pcA,s.closed,tol;
                                      scrv=s.curve)
            spansB=_brep_trim_section(B,fb,s.pcB,s.closed,tol;
                                      scrv=s.curve)
            merged=_brep_intersect_spans(spansA,spansB,s.closed,tol,
                                         caller;pc=s.pcA)
            isempty(merged) && continue
            s.closed && (merged=_brep_relift_spans(merged,A,fa,s.pcA,
                                                   B,fb,s.pcB,tol))
            push!(sections,(curve=s.curve,closed=s.closed,pcA=s.pcA,
                            pcB=s.pcB,fa=ia,fb=ib,spans=merged))
        end
    end
    # operand edge splits — 3-D pierce params first; a split is a 3-D vertex
    # shared by every face owning the edge, so all are collected before any
    # arrangement is built
    esplits=(Dict{Int,Vector{Float64}}(),Dict{Int,Vector{Float64}}())
    for (sd,S,other) in ((1,A,B),(2,B,A))
        es=esplits[sd]
        for (eidx,e) in enumerate(S.edges)
            e.curve.kind===:degenerate && continue
            ps=Float64[]
            for of in other.faces
                append!(ps,_brep_edge_face_params(other,e,of,tol))
            end
            isempty(ps) ||
                (es[eidx]=_brep_edge_splits(e.curve,ps,e.t0,e.t1,tol))
        end
    end
    _brep_snap_touch_pierces!(esplits,(A,B),sections)
    # coincident-face imprints: crossings and collinear contacts become edge
    # splits and section cuts
    sec_cuts=Dict{Int,Vector{Float64}}()
    imps=([NamedTuple[] for _ in A.faces],[NamedTuple[] for _ in B.faces])
    for (ia,ib) in coinc
        _brep_coinc_imprints!(A,B,ia,ib,esplits[1],esplits[2],sec_cuts,
                              imps[1][ia],sections,true,tol)
        _brep_coinc_imprints!(B,A,ib,ia,esplits[2],esplits[1],sec_cuts,
                              imps[2][ib],sections,false,tol)
    end
    # coincident section curves (an operand edge lying in a face's plane
    # gives the section of both adjacent faces) share their span endpoints as
    # cuts so the pieces align on every face carrying them
    for i in eachindex(sections), j in i+1:length(sections)
        si,sj=sections[i],sections[j]
        _brep_same_curve3d(si.curve,sj.curve,tol) || continue
        for span in si.spans, te in span, spanj in sj.spans
            p=_brep_curve_eval(si.curve,te)
            tj=_brep_curve_param(sj.curve,p,(spanj[1]+spanj[2])/2)
            (tj===nothing || tj<=spanj[1]+tol || tj>=spanj[2]-tol) &&
                continue
            push!(get!(Vector{Float64},sec_cuts,j),tj)
        end
        for span in sj.spans, te in span, spani in si.spans
            p=_brep_curve_eval(sj.curve,te)
            ti=_brep_curve_param(si.curve,p,(spani[1]+spani[2])/2)
            (ti===nothing || ti<=spani[1]+tol || ti>=spani[2]-tol) &&
                continue
            push!(get!(Vector{Float64},sec_cuts,i),ti)
        end
    end
    # sections whose curve coincides with an operand edge degenerate: the
    # result edge IS that edge — the owning faces keep their wire pieces,
    # the other operand's faces receive imprint arcs with the same key
    _brep_wire_uses_edge(wires,e)=any(w->any(x->x[1]==e,w),wires)
    esec_imps=([NamedTuple[] for _ in A.faces],[NamedTuple[] for _ in B.faces])
    esec_skip=falses(length(sections))
    for (si,sec) in enumerate(sections)
        fa=A.faces[sec.fa];fb=B.faces[sec.fb]
        eA=0;eB=0
        for wire in fa.wires,(eidx,_,_) in wire
            _brep_same_curve3d(sec.curve,A.edges[eidx].curve,tol) &&
                (eA=eidx;break)
        end
        for wire in fb.wires,(eidx,_,_) in wire
            _brep_same_curve3d(sec.curve,B.edges[eidx].curve,tol) &&
                (eB=eidx;break)
        end
        (eA==0 && eB==0) && continue
        esec_skip[si]=true
        wside,weidx = eA!=0 ? (1,eA) : (2,eB)
        lside=3-wside
        W=wside==1 ? A : B
        L=wside==1 ? B : A
        we=W.edges[weidx]
        leidx=wside==1 ? eB : eA
        # target faces of the loser operand: the section's other face, plus
        # (4-way coincidence) every loser face adjacent to the loser edge
        targets=Tuple{Int,Int,Any}[]
        if wside==1
            push!(targets,(2,sec.fb,sec.pcB))
            if eB!=0
                for (tf,tface) in enumerate(B.faces)
                    tf==sec.fb && continue
                    _brep_wire_uses_edge(tface.wires,eB) || continue
                    push!(targets,(2,tf,nothing))
                end
            end
        else
            push!(targets,(1,sec.fa,sec.pcA))
            if eA!=0
                for (tf,tface) in enumerate(A.faces)
                    tf==sec.fa && continue
                    _brep_wire_uses_edge(tface.wires,eA) || continue
                    push!(targets,(1,tf,nothing))
                end
            end
        end
        for (lo,hi) in sec.spans
            subs=_brep_esec_tspans(we,sec.curve,lo,hi,tol)
            subs===nothing && throw(ArgumentError(
                "$caller: a coincident section endpoint does not project " *
                "onto its operand edge"))
            for (sa,sb,ta,tb) in subs
                p1=_brep_curve_eval(sec.curve,sa)
                p2=_brep_curve_eval(sec.curve,sb)
                wlo,whi=minmax(ta,tb)
                push!(get!(Vector{Float64},esplits[wside],weidx),wlo,whi)
                if leidx!=0
                    le=L.edges[leidx]
                    lmid=(le.t0+le.t1)/2
                    l1=_brep_curve_param(le.curve,p1,lmid)
                    l2=_brep_curve_param(le.curve,p2,lmid)
                    l1===nothing || l2===nothing ||
                        push!(get!(Vector{Float64},esplits[lside],leidx),
                              min(l1,l2),max(l1,l2))
                end
                for (ts,tf,spc) in targets
                    tface=L.faces[tf]
                    pc,neg = if spc!==nothing
                        α=(sb-sa)/(tb-ta);β=sa-α*ta
                        _brep_pc_reparam(spc,α,β,tol,caller)
                    else
                        _brep_pc_on_surface(tface.sg,we.curve,wlo,whi,
                                            tol,caller)
                    end
                    sslo,sshi=neg ? (-whi,-wlo) : (wlo,whi)
                    _brep_imprint_contacts!(L,W,tf,weidx,pc,neg,sslo,sshi,
                                            esplits[ts],esplits[wside],
                                            sec_cuts,sections,ts==1,tol,si)
                    # span endpoints landing on the target face's wires
                    # split those edges too
                    for te in (sslo,sshi)
                        uv=_brep_pc_eval(pc,te)
                        for wire in tface.wires,(e2,_,epc2) in wire
                            e2r=L.edges[e2]
                            lo2,hi2=minmax(e2r.t0,e2r.t1)
                            tp=_brep_pc_param(epc2,uv,lo2,hi2,10tol)
                            (tp===nothing || tp<=lo2+tol || tp>=hi2-tol) &&
                                continue
                            push!(get!(Vector{Float64},esplits[ts],e2),tp)
                        end
                    end
                    # the same 3-D edge can be reached through several
                    # section records (each face pair of the 4-way
                    # coincidence emits one) — collect the spans under one
                    # spec rather than duplicating the carrier. A seam-
                    # wrapped span produces one spec per canonical piece:
                    # their pcurves differ by a period shift and must not
                    # share a record.
                    ex_i=findfirst(es->es.weidx==weidx && es.neg==neg &&
                                       es.pc==pc,esec_imps[ts][tf])
                    if ex_i===nothing
                        push!(esec_imps[ts][tf],
                              (pc=pc,spans=[(wlo,whi)],neg=neg,
                               wside=wside,weidx=weidx,crv=we.curve))
                    else
                        es=esec_imps[ts][tf][ex_i]
                        any(sp->abs(sp[1]-wlo)<tol && abs(sp[2]-whi)<tol,
                            es.spans) || push!(es.spans,(wlo,whi))
                    end
                end
            end
        end
    end
    # sections touching a face's boundary are cut where its edge is split
    _brep_section_touch_cuts!(sec_cuts,sections,esec_skip,(A,B),esplits,tol)
    # section sub-edges, cut at both faces' cut-domain seams (a seam crossing
    # is a real result vertex shared by both faces' arcs, so the same
    # sub-edge keys must appear on each side) and at coincident contacts
    sec_edges=NamedTuple[]
    secs_A=[NamedTuple[] for _ in A.faces]
    secs_B=[NamedTuple[] for _ in B.faces]
    # fitted-section endpoint anchors — see `_brep_sec_vertex`
    mscale=_brep_anchor_scale((A,B))
    for (si,sec) in enumerate(sections)
        esec_skip[si] && continue
        for (lo,hi) in sec.spans
            va=_brep_sec_vertex((A,B),1,2,esplits[1],esplits[2],
                                sec,lo,tol,mscale)
            vb=_brep_sec_vertex((A,B),1,2,esplits[1],esplits[2],
                                sec,hi,tol,mscale)
            for a in (va,vb)
                a===nothing && continue
                a.A!==nothing && push!(
                    get!(Vector{Float64},esplits[1],a.A[2]),a.A[3])
                a.B!==nothing && push!(
                    get!(Vector{Float64},esplits[2],a.B[2]),a.B[3])
            end
            cuts=copy(get(sec_cuts,si,Float64[]))
            seamcuts=Tuple{Float64,Int}[]
            for (side,(S,face,spc)) in enumerate(((A,A.faces[sec.fa],sec.pcA),
                                 (B,B.faces[sec.fb],sec.pcB)))
                for t in _brep_pc_seam_cuts(S.edges,face,spc,lo,hi,tol)
                    push!(cuts,t)
                    push!(seamcuts,(t,side))
                end
            end
            for (s0,s1) in _brep_split_ranges(lo,hi,cuts,tol)
                a0=s0-lo<tol ? va : _brep_sec_seam_vertex(
                    (A,B),1,2,esplits[1],esplits[2],sec,s0,seamcuts,tol,mscale)
                a1=s1-hi>-tol ? vb : _brep_sec_seam_vertex(
                    (A,B),1,2,esplits[1],esplits[2],sec,s1,seamcuts,tol,mscale)
                push!(sec_edges,(curve=sec.curve,t0=s0,t1=s1,
                                 v0=_brep_sec_vfix(a0),
                                 v1=_brep_sec_vfix(a1)))
                se=length(sec_edges)
                fA=_brep_anchor_uv(A.faces[sec.fa],1,a0)
                fA1=_brep_anchor_uv(A.faces[sec.fa],1,a1)
                fB=_brep_anchor_uv(B.faces[sec.fb],2,a0)
                fB1=_brep_anchor_uv(B.faces[sec.fb],2,a1)
                if get(ENV,"BREP_DEBUG_ARCS","")!=""
                    println("DBG se$se span=($(round(s0,digits=3))," *
                            "$(round(s1,digits=3))) fa=$(sec.fa) fb=$(sec.fb)" *
                            " fixA0=$(fA===nothing ? nothing : round.(fA,digits=3))" *
                            " fixA1=$(fA1===nothing ? nothing : round.(fA1,digits=3))" *
                            " fixB0=$(fB===nothing ? nothing : round.(fB,digits=3))" *
                            " fixB1=$(fB1===nothing ? nothing : round.(fB1,digits=3))")
                end
                push!(secs_A[sec.fa],(se=se,span=(s0,s1),pc=sec.pcA,
                                      crv=sec.curve,anc0=a0,anc1=a1,
                                      fix0=fA,fix1=fA1))
                push!(secs_B[sec.fb],(se=se,span=(s0,s1),pc=sec.pcB,
                                      crv=sec.curve,anc0=a0,anc1=a1,
                                      fix0=fB,fix1=fB1))
            end
        end
    end
    # section endpoints landing on a wedge split that edge globally
    for (sd,S,secs) in ((1,A,secs_A),(2,B,secs_B))
        es=esplits[sd]
        for (fidx,f) in enumerate(S.faces), sf in secs[fidx]
            uper=_brep_uperiod(f.sg)
            ulo=_brep_face_ubase(S.edges,f)
            for (tend,anc) in ((sf.span[1],get(sf,:anc0,nothing)),
                               (sf.span[2],get(sf,:anc1,nothing)))
                # Register internal seam anchors as well as span ends.
                # Re-projecting their fitted uv would add a residual-off split.
                if _brep_anchor_own(sd,anc)
                    anchor=sd==1 ? anc.A : anc.B
                    params=get!(Vector{Float64},es,anchor[2])
                    anchor[3] in params || push!(params,anchor[3])
                    continue
                end
                uv=_brep_wrap_u(_brep_pc_eval(sf.pc,tend),ulo,uper)
                for wire in f.wires,(eidx,sign,epc) in wire
                    e=S.edges[eidx]
                    lo,hi=minmax(e.t0,e.t1)
                    t=_brep_pc_param(epc,uv,lo,hi,10tol)
                    t===nothing && continue
                    (t>lo+tol && t<hi-tol) || continue
                    push!(get!(Vector{Float64},es,eidx),t)
                end
            end
        end
    end
    # per-face coincident partner lists for the region keep-table
    coinc_by_face=(Dict{Int,Vector{Int}}(),Dict{Int,Vector{Int}}())
    for (ia,ib) in coinc
        push!(get!(Vector{Int},coinc_by_face[1],ia),ib)
        push!(get!(Vector{Int},coinc_by_face[2],ib),ia)
    end
    kept=NamedTuple[]
    for (side,S,other,secs) in ((1,A,B,secs_A),(2,B,A,secs_B))
        es=esplits[side];oes=esplits[3-side]
        # imprint arcs are built only after every split settles — the pieces
        # are indexed by the other operand's own split table; degenerate-
        # section arcs come first so coincident-face imprints covered by
        # them drop instead of duplicating a carrier
        extras=[begin
                    ea=_brep_esec_arcs(other,S,S.faces[fidx],
                                     esec_imps[side][fidx],oes,3-side,tol)
                    append!(_brep_imprint_arcs(S,other,S.faces[fidx],
                                               imps[side][fidx],oes,
                                               secs[fidx],3-side,ea,tol),ea)
                end for fidx in eachindex(S.faces)]
        for (fidx,f) in enumerate(S.faces)
            regions,arcs,cycles=_brep_face_regions(
                S,f,side,es,secs[fidx],extras[fidx],tol,caller)
            cofaces=get(coinc_by_face[side],fidx,Int[])
            for region in regions
                uv=_brep_region_sample(arcs,cycles,region,tol,caller)
                P=_brep_surface_eval(f.sg,uv[1],uv[2])
                # a region lying inside a coincident partner face sits on the
                # other solid's boundary — containment cannot classify it;
                # the op's same-domain rule resolves by outward-normal sign
                ci=0
                for oi in cofaces
                    of=other.faces[oi]
                    _brep_point_in_face(other.edges,of,P,tol) || continue
                    ci=oi;break
                end
                keep,flip=if ci>0
                    of=other.faces[ci]
                    same=_brep_coinc_sameside(f,of)
                    # like-oriented coincident faces share material on one
                    # side: union/intersection keep the A copy (the B copy is
                    # dropped, deduplicating), difference drops both;
                    # opposite-oriented faces sandwich material — difference
                    # keeps the A copy, union/intersection drop both
                    (side==1 ? (op===:difference ? !same : same) : false),
                    false
                else
                    inside=_brep_point_in_solid(other,P,tol,caller)
                    if side==1
                        (op===:intersection ? inside : !inside),false
                    else
                        if op===:difference
                            inside,true
                        else
                            (op===:intersection ? inside : !inside),false
                        end
                    end
                end
                if get(ENV,"BREP_DEBUG_ARCS","")!=""
                    println("DBG   side=$side fidx=$fidx region=$region " *
                            "uv=$(round.(uv,digits=3)) P=$(round.(P,digits=3)) " *
                            "inside=$(ci>0 ? "coinc" : _brep_point_in_solid(other,P,tol,caller)) " *
                            "keep=$keep flip=$flip")
                end
                keep || continue
                wires=[ [ (key=arcs[i].key,fwd=fwd,pc=arcs[i].pc,
                           t0=arcs[i].t0,t1=arcs[i].t1,crv=arcs[i].crv,
                           vt0=arcs[i].vt0,vt1=arcs[i].vt1,neg=arcs[i].neg)
                         for (i,fwd) in cycles[c] ] for c in region ]
                sgn=flip ? -f.orev : f.orev
                spec=(sg=f.sg,sgn=sgn,wires=wires,stag=f.stag)
                isempty(sec_edges) ||
                    (spec=merge(spec,(sev=sec_edges,)))
                push!(kept,spec)
            end
        end
    end
    # fuse/intersection glue same-domain pieces on one carrier into single
    # faces; a difference keeps its imprint splits
    (op===:union || op===:intersection) &&
        (kept=_brep_unify_union(kept,tol,caller))
    return kept
end

# ── multi-operand arrangement ───────────────────────────────────────────────
#
# N-way generalization of the pairwise pipeline for `.geo` Boolean lists —
# Gmsh's OCC `booleanOperator` over object/tool operand vectors. Every operand
# pair contributes sections and coincident-face imprints exactly like the
# binary pass; each resulting face region is then classified by the SET of
# operands containing its inside and outside sides (a membership bitmask over
# the operand order, objects in the low bits). The kept cells of that
# arrangement each materialize into one result volume, matching OCC's
# BOPAlgo/BuilderAlgo cell decomposition: union fuses all nonempty cells into
# connected solids, difference keeps object cells clear of every tool,
# intersection keeps cells inside at least one object and one tool, and
# fragments keeps every nonempty cell with the partition walls shared.

# Operand-membership masks are UInt64 bit sets over the operand order.
_brep_bit(i::Int) = UInt64(1) << (i-1)

# Is a cell with membership `label` part of the result? Objects occupy the
# low `nobj` bits.
function _brep_label_keep(op::Symbol,label::UInt64,nobj::Int)
    label==0 && return false
    (op===:union || op===:fragments) && return true
    objmask=(UInt64(1)<<nobj)-UInt64(1)
    if op===:difference
        return (label & objmask)!=0 && (label & ~objmask)==0
    end
    return (label & objmask)!=0 && (label & ~objmask)!=0
end

# `_brep_imprint_contacts!` for the N-way sections table: a section matches
# the imprinted face when either endpoint operand is the face's operand.
function _brep_imprint_contacts_n!(solids,si,fidx,oi,eOidx,mpc,neg,slo,shi,
                                   esplits,sec_cuts,sections,tol,
                                   skip_sec::Int=0)
    S=solids[si];O=solids[oi]
    es_S=esplits[si];es_O=esplits[oi]
    f=S.faces[fidx]
    s2t(s)=neg ? -s : s
    function inrange(s)
        if _brep_pc_iscirc(mpc)
            return _brep_snap_theta(s,slo,shi,tol)
        end
        return (s>=slo-tol && s<=shi+tol) ? s : nothing
    end
    for wire2 in f.wires,(eidx2,_,epc2) in wire2
        e2=S.edges[eidx2]
        e2.curve.kind===:degenerate && continue
        lo2,hi2=minmax(e2.t0,e2.t1)
        for t in _brep_pc_intersect(epc2,mpc,slo,shi,tol)
            # Mirrored conics report an equivalent negative angle. Store
            # its lift in the actual edge domain so the shared wire is split.
            cut=_brep_pc_iscirc(epc2) ? _brep_snap_theta(t,lo2,hi2,tol) : t
            cut===nothing || push!(get!(Vector{Float64},es_S,eidx2),cut)
        end
        for s in _brep_pc_intersect(mpc,epc2,lo2,hi2,tol)
            ss=inrange(s)
            ss===nothing ||
                push!(get!(Vector{Float64},es_O,eOidx),s2t(ss))
        end
        _brep_pc_same_carrier(epc2,mpc,tol) || continue
        for te in (e2.t0,e2.t1)
            uv=_brep_pc_eval(epc2,te)
            sp=_brep_pc_param(mpc,uv,slo,shi,tol)
            sp===nothing ||
                push!(get!(Vector{Float64},es_O,eOidx),s2t(sp))
        end
        for se in (slo,shi)
            uv=_brep_pc_eval(mpc,se)
            tp=_brep_pc_param(epc2,uv,lo2,hi2,tol)
            tp===nothing ||
                push!(get!(Vector{Float64},es_S,eidx2),tp)
        end
    end
    for (nsi,sec) in enumerate(sections)
        nsi==skip_sec && continue
        local spc
        if sec.oi==si && sec.fa==fidx
            spc=sec.pcA
        elseif sec.oj==si && sec.fb==fidx
            spc=sec.pcB
        else
            continue
        end
        _brep_imprint_ellipses!(sec_cuts,nsi,sec,es_O,eOidx,O.edges[eOidx].curve,
                                 minmax(s2t(slo),s2t(shi))...,tol) && continue
        nlifts=_brep_pc_iscirc(spc) ? (-1,0,1) : (0,)
        for t in _brep_pc_intersect(spc,mpc,slo,shi,tol), k in nlifts
            push!(get!(Vector{Float64},sec_cuts,nsi),t+k*_OCC_TWO_PI)
        end
        for span in sec.spans
            for s in _brep_pc_intersect(mpc,spc,span[1],span[2],tol)
                ss=inrange(s)
                ss===nothing ||
                    push!(get!(Vector{Float64},es_O,eOidx),s2t(ss))
            end
            _brep_pc_same_carrier(spc,mpc,tol) || continue
            for te in span
                uv=_brep_pc_eval(spc,te)
                sp=_brep_pc_param(mpc,uv,slo,shi,tol)
                sp===nothing ||
                    push!(get!(Vector{Float64},es_O,eOidx),s2t(sp))
            end
            for se in (slo,shi)
                uv=_brep_pc_eval(mpc,se)
                tp=_brep_pc_param(spc,uv,span[1],span[2],tol)
                tp===nothing ||
                    push!(get!(Vector{Float64},sec_cuts,nsi),tp)
            end
        end
    end
    return nothing
end

# One direction of a coincident pair: operand `oj`'s face `fj` is imprinted
# onto operand `si`'s face `fi`.
function _brep_coinc_imprints_n!(solids,si,fi,oj,fj,esplits,sec_cuts,imps_out,
                                 sections,tol)
    S=solids[si];O=solids[oj]
    f=S.faces[fi];of=O.faces[fj]
    mp=_brep_coinc_map(f.sg,of.sg)
    seen=Set{Int}()
    for wire in of.wires,(eidx,sign,epc) in wire
        eidx in seen && continue
        push!(seen,eidx)
        e=O.edges[eidx]
        e.curve.kind===:degenerate && continue
        mpc,neg=_brep_map_pc(epc,mp)
        elo,ehi=minmax(e.t0,e.t1)
        slo,shi=neg ? (-ehi,-elo) : (elo,ehi)
        lifts=_brep_coinc_lifts(S,f,mpc,slo,shi)
        for lift in lifts
            _brep_imprint_contacts_n!(solids,si,fi,oj,eidx,lift,neg,slo,shi,
                                      esplits,sec_cuts,sections,tol)
        end
        push!(imps_out,(eidx=eidx,pc=lifts[1],neg=neg,crv=e.curve))
    end
    return nothing
end

include("ModelBooleanSweptTube.jl")

# Collect the kept face regions of an N-way Boolean. `tags` lists the operand
# volumes in order — objects first, then tools; `nobj` is the object count.
# Returns `(kept, touched)` where each kept spec carries
# `uses::Vector{Tuple{UInt64,Int}}` — the adjacent result cells (membership
# mask) plus the face sign inside that cell's shell — and `touched` marks
# operands participating in any geometric interaction (needed for OCC's
# modified-vs-unmodified tag semantics downstream).
_brep_collect_faces_n(m::GeoModel,op::Symbol,tags::Vector{Int},nobj::Int,caller)=
    _brep_with_span_layouts(()->_brep_collect_faces_n_impl(m,op,tags,nobj,caller))
function _brep_collect_faces_n_impl(m::GeoModel,op::Symbol,tags::Vector{Int},
                                    nobj::Int,caller)
    tol=_BREP_TOL
    N=length(tags)
    N<=62 || throw(ArgumentError(
        "$caller: at most 62 Boolean operands per operation"))
    # Collect actual values without inferring every CAD evaluator for a generator's element type.
    solids=isempty(tags) ? NamedTuple[] : [_brep_extract(m,first(tags),caller)]
    for t in Iterators.drop(tags,1)
        push!(solids,_brep_extract(m,t,caller))
    end
    if op===:union && N>=3 && isodd(N)
        tube=Base.inferencebarrier(_brep_swept_tube)(solids)
        if tube!==nothing
            # The tube is one sewn shell. Preserve this information on
            # the result without changing the analytic surface records.
            tube[1]=merge(tube[1],(swept_tube=true,))
            return tube,trues(N)
        end
    end
    coinc=NTuple{4,Int}[]
    sections=NamedTuple[]
    touched=falses(N)
    trim_cache=IdDict()
    for i in 1:N, j in i+1:N
        Si=solids[i];Sj=solids[j]
        for (fi,fI) in enumerate(Si.faces), (fj,fJ) in enumerate(Sj.faces)
            if _brep_faces_coincident(fI.sg,fJ.sg)
                push!(coinc,(i,fi,j,fj))
                continue
            end
            _brep_faces_apart(Si,fI,Sj,fJ,trim_cache) && continue
            for s in _brep_face_sections(fI,fJ,caller;Sa=Si,Sb=Sj)
                spansI=_brep_trim_section(Si,fI,s.pcA,s.closed,tol;
                                          scrv=s.curve)
                spansJ=_brep_trim_section(Sj,fJ,s.pcB,s.closed,tol;
                                          scrv=s.curve)
                merged=_brep_intersect_spans(spansI,spansJ,s.closed,tol,
                                             caller;pc=s.pcA)
                isempty(merged) && continue
                s.closed && (merged=_brep_relift_spans(
                    merged,Si,fI,s.pcA,Sj,fJ,s.pcB,tol))
                push!(sections,(curve=s.curve,closed=s.closed,pcA=s.pcA,
                                pcB=s.pcB,oi=i,fa=fi,oj=j,fb=fj,
                                spans=merged))
                touched[i]=touched[j]=true
            end
        end
    end
    # one span per section record: whether a span degenerates onto an
    # operand edge is decided span by span below
    sections=NamedTuple[merge(sec,(spans=[span],))
                        for sec in sections for span in sec.spans]
    contacts=_brep_vertex_face_touch!(touched,solids,coinc,tol;
        modify=!(op===:difference || op===:intersection))
    op===:fragments && _brep_vertex_vertex_touch!(touched,solids,tol)
    # operand edges piercing other operands' faces split those edges
    esplits=[Dict{Int,Vector{Float64}}() for _ in 1:N]
    for i in 1:N
        Si=solids[i];es=esplits[i]
        for (eidx,e) in enumerate(Si.edges)
            e.curve.kind===:degenerate && continue
            ps=Float64[]
            for j in 1:N
                j==i && continue
                for of in solids[j].faces
                    append!(ps,_brep_edge_face_params(solids[j],e,of,tol))
                end
            end
            if !isempty(ps)
                es[eidx]=sort!(ps)
                # An edge that only ends on the other operand (the seam of
                # a sphere resting on a box by its pole) is not split, and
                # its solid not modified by that.
                ends=(_brep_curve_eval(e.curve,e.t0),
                      _brep_curve_eval(e.curve,e.t1))
                any(t->begin
                        q=_brep_curve_eval(e.curve,t)
                        _b3dist(q,ends[1])>_occ_confusion() &&
                            _b3dist(q,ends[2])>_occ_confusion()
                    end,ps) && (touched[i]=true)
            end
        end
    end
    _brep_snap_touch_pierces!(esplits,solids,sections)
    # coincident face pairs imprint each partner's boundary onto the other
    sec_cuts=Dict{Int,Vector{Float64}}()
    imps=[[Dict{Int,Vector{NamedTuple}}() for _ in solids[i].faces]
          for i in 1:N]
    for (i,fi,j,fj) in coinc
        _brep_coinc_imprints_n!(solids,i,fi,j,fj,esplits,sec_cuts,
            get!(Vector{NamedTuple},imps[i][fi],j),sections,tol)
        _brep_coinc_imprints_n!(solids,j,fj,i,fi,esplits,sec_cuts,
            get!(Vector{NamedTuple},imps[j][fj],i),sections,tol)
    end
    # sections whose curve coincides with an operand edge degenerate: the
    # lowest-indexed owning operand's edge becomes the result edge and the
    # other operands' faces receive imprint arcs carrying its key
    esec_imps=[[NamedTuple[] for _ in solids[i].faces] for i in 1:N]
    esec_skip=falses(length(sections))
    for (si,sec) in enumerate(sections)
        owners=Int[];owned=Int[]
        for k in (sec.oi,sec.oj)
            S=solids[k]
            efound=0
            for wire in S.faces[k==sec.oi ? sec.fa : sec.fb].wires,
                (eidx,_,_) in wire
                if _brep_same_curve3d(sec.curve,S.edges[eidx].curve,tol) &&
                        _brep_span_on_edge(sec,S.edges[eidx],tol)
                    efound=eidx;break
                end
            end
            efound==0 || (push!(owners,k);push!(owned,efound))
        end
        isempty(owners) && continue
        esec_skip[si]=true
        # a third operand's edge can coincide with the section line over the
        # same span — it is the same result edge, so it joins the owners and
        # the globally lowest-indexed owner wins; without this both it and
        # the section's own winner would imprint duplicate arcs
        for k in 1:N
            (k==sec.oi || k==sec.oj) && continue
            S=solids[k];efound=0
            for tface in S.faces, wire in tface.wires,(eidx,_,_) in wire
                e=S.edges[eidx]
                _brep_same_curve3d(sec.curve,e.curve,tol) || continue
                covers=any(sec.spans) do (lo,hi)
                    pm=_brep_curve_eval(sec.curve,(lo+hi)/2)
                    tp=_brep_curve_param(e.curve,pm,(e.t0+e.t1)/2)
                    tp!==nothing && tp>=min(e.t0,e.t1)-tol &&
                        tp<=max(e.t0,e.t1)+tol
                end
                covers && (efound=eidx;break)
            end
            efound==0 || (push!(owners,k);push!(owned,efound))
        end
        wpos=argmin(owners);w=owners[wpos];weidx=owned[wpos]
        we=solids[w].edges[weidx]
        targets=Tuple{Int,Int,Any}[]
        for k in (sec.oi,sec.oj)
            k==w && continue
            kf=k==sec.oi ? sec.fa : sec.fb
            kpc=k==sec.oi ? sec.pcA : sec.pcB
            push!(targets,(k,kf,kpc))
            kp=findfirst(==(k),owners)
            if kp!==nothing
                ke=owned[kp]
                for (tf,tface) in enumerate(solids[k].faces)
                    tf==kf && continue
                    any(wr->any(x->x[1]==ke,wr),tface.wires) || continue
                    push!(targets,(k,tf,nothing))
                end
            end
        end
        # non-endpoint owners are never the section face; every face of a
        # losing non-endpoint owner carrying the edge needs the imprint
        for (k2,oe) in zip(owners,owned)
            (k2==w || k2==sec.oi || k2==sec.oj) && continue
            for (tf,tface) in enumerate(solids[k2].faces)
                any(wr->any(x->x[1]==oe,wr),tface.wires) || continue
                push!(targets,(k2,tf,nothing))
            end
        end
        for (lo,hi) in sec.spans
            subs=_brep_esec_tspans(we,sec.curve,lo,hi,tol)
            subs===nothing && throw(ArgumentError(
                "$caller: a coincident section endpoint does not project " *
                "onto its operand edge"))
            for (sa,sb,ta,tb) in subs
                p1=_brep_curve_eval(sec.curve,sa)
                p2=_brep_curve_eval(sec.curve,sb)
                wlo,whi=minmax(ta,tb)
                push!(get!(Vector{Float64},esplits[w],weidx),wlo,whi)
                touched[w]=true
                for (k2,oe) in zip(owners,owned)
                    k2==w && continue
                    oer=solids[k2].edges[oe]
                    omid=(oer.t0+oer.t1)/2
                    l1=_brep_curve_param(oer.curve,p1,omid)
                    l2=_brep_curve_param(oer.curve,p2,omid)
                    l1===nothing || l2===nothing || (push!(get!(
                        Vector{Float64},esplits[k2],oe),min(l1,l2),
                        max(l1,l2));touched[k2]=true)
                end
                for (tk,tf,spc) in targets
                    tface=solids[tk].faces[tf]
                    pc,neg = if spc!==nothing
                        α=(sb-sa)/(tb-ta);β=sa-α*ta
                        _brep_pc_reparam(spc,α,β,tol,caller)
                    else
                        _brep_pc_on_surface(tface.sg,we.curve,wlo,whi,
                                            tol,caller)
                    end
                    sslo,sshi=neg ? (-whi,-wlo) : (wlo,whi)
                    _brep_imprint_contacts_n!(solids,tk,tf,w,weidx,pc,neg,
                                              sslo,sshi,esplits,sec_cuts,
                                              sections,tol,si)
                    for te in (sslo,sshi)
                        uv=_brep_pc_eval(pc,te)
                        for wire in tface.wires,(e2,_,epc2) in wire
                            e2r=solids[tk].edges[e2]
                            lo2,hi2=minmax(e2r.t0,e2r.t1)
                            tp=_brep_pc_param(epc2,uv,lo2,hi2,10tol)
                            (tp===nothing || tp<=lo2+tol || tp>=hi2-tol) &&
                                continue
                            push!(get!(Vector{Float64},esplits[tk],e2),tp)
                            touched[tk]=true
                        end
                    end
                    ex_i=findfirst(es->es.wside==w && es.weidx==weidx &&
                                       es.neg==neg && es.pc==pc,
                                   esec_imps[tk][tf])
                    if ex_i===nothing
                        push!(esec_imps[tk][tf],
                              (pc=pc,spans=[(wlo,whi)],neg=neg,
                               wside=w,weidx=weidx,crv=we.curve))
                    else
                        es=esec_imps[tk][tf][ex_i]
                        any(sp->abs(sp[1]-wlo)<tol && abs(sp[2]-whi)<tol,
                            es.spans) || push!(es.spans,(wlo,whi))
                    end
                end
            end
        end
    end
    # sections crossing each other on a shared face cut each other there
    _brep_section_crossings!(sec_cuts,sections,esec_skip,tol;solids=solids)
    # and where three operands meet inside their faces
    triples=_brep_section_triple_cuts!(sec_cuts,sections,esec_skip,solids,tol)
    # sections touching a face's boundary are cut where its edge is split
    _brep_section_touch_cuts!(sec_cuts,sections,esec_skip,solids,esplits,tol)
    # section sub-edges, cut at both faces' seam lifts and contact cuts
    sec_edges=NamedTuple[]
    secs_pf=[[NamedTuple[] for _ in solids[i].faces] for i in 1:N]
    # fitted-section endpoint anchors — see `_brep_sec_vertex`
    mscale=_brep_anchor_scale(solids)
    for (si,sec) in enumerate(sections)
        esec_skip[si] && continue
        for (lo,hi) in sec.spans
            va=_brep_sec_vertex(solids,sec.oi,sec.oj,
                                esplits[sec.oi],esplits[sec.oj],
                                sec,lo,tol,mscale)
            vb=_brep_sec_vertex(solids,sec.oi,sec.oj,
                                esplits[sec.oi],esplits[sec.oj],
                                sec,hi,tol,mscale)
            for a in (va,vb)
                a===nothing && continue
                a.A!==nothing && push!(get!(Vector{Float64},
                    esplits[sec.oi],a.A[2]),a.A[3])
                a.B!==nothing && push!(get!(Vector{Float64},
                    esplits[sec.oj],a.B[2]),a.B[3])
            end
            cuts=copy(get(sec_cuts,si,Float64[]))
            seamcuts=Tuple{Float64,Int}[]
            for (side,k) in enumerate((sec.oi,sec.oj))
                S=solids[k]
                face=k==sec.oi ? S.faces[sec.fa] : S.faces[sec.fb]
                spc=k==sec.oi ? sec.pcA : sec.pcB
                for t in _brep_pc_seam_cuts(S.edges,face,spc,lo,hi,tol)
                    push!(cuts,t)
                    push!(seamcuts,(t,side))
                end
            end
            for (s0,s1) in _brep_split_ranges(lo,hi,cuts,tol)
                a0=s0-lo<tol ? va : _brep_sec_seam_vertex(solids,sec.oi,sec.oj,
                    esplits[sec.oi],esplits[sec.oj],sec,s0,seamcuts,tol,mscale)
                a1=s1-hi>-tol ? vb : _brep_sec_seam_vertex(solids,sec.oi,sec.oj,
                    esplits[sec.oi],esplits[sec.oj],sec,s1,seamcuts,tol,mscale)
                P0=_brep_triple_at(triples,si,s0,tol)
                P1=_brep_triple_at(triples,si,s1,tol)
                push!(sec_edges,(curve=sec.curve,t0=s0,t1=s1,
                                 v0=P0===nothing ? _brep_sec_vfix(a0) : P0,
                                 v1=P1===nothing ? _brep_sec_vfix(a1) : P1))
                se=length(sec_edges)
                fa=solids[sec.oi].faces[sec.fa]
                fb=solids[sec.oj].faces[sec.fb]
                push!(secs_pf[sec.oi][sec.fa],
                      (se=se,span=(s0,s1),pc=sec.pcA,crv=sec.curve,
                       anc0=a0,anc1=a1,myside=1,
                       fix0=P0===nothing ? _brep_anchor_uv(fa,1,a0) :
                            _brep_triple_uv(fa,P0),
                       fix1=P1===nothing ? _brep_anchor_uv(fa,1,a1) :
                            _brep_triple_uv(fa,P1)))
                push!(secs_pf[sec.oj][sec.fb],
                      (se=se,span=(s0,s1),pc=sec.pcB,crv=sec.curve,
                       anc0=a0,anc1=a1,myside=2,
                       fix0=P0===nothing ? _brep_anchor_uv(fb,2,a0) :
                            _brep_triple_uv(fb,P0),
                       fix1=P1===nothing ? _brep_anchor_uv(fb,2,a1) :
                            _brep_triple_uv(fb,P1)))
            end
        end
    end
    # section endpoints landing on a wire edge split that edge globally
    for i in 1:N
        es=esplits[i];S=solids[i]
        for (fidx,f) in enumerate(S.faces), sf in secs_pf[i][fidx]
            uper=_brep_uperiod(f.sg)
            ulo=_brep_face_ubase(S.edges,f)
            for (tend,anc) in ((sf.span[1],get(sf,:anc0,nothing)),
                               (sf.span[2],get(sf,:anc1,nothing)))
                # Register internal seam anchors as well as span ends.
                # Re-projecting their fitted uv would add a residual-off split.
                myside=get(sf,:myside,0)
                if _brep_anchor_own(myside,anc)
                    anchor=myside==1 ? anc.A : anc.B
                    params=get!(Vector{Float64},es,anchor[2])
                    anchor[3] in params || push!(params,anchor[3])
                    continue
                end
                uv=_brep_wrap_u(_brep_pc_eval(sf.pc,tend),ulo,uper)
                for wire in f.wires,(eidx,sign,epc) in wire
                    e=S.edges[eidx]
                    lo,hi=minmax(e.t0,e.t1)
                    t=_brep_pc_param(epc,uv,lo,hi,10tol)
                    t===nothing && continue
                    (t>lo+tol && t<hi-tol) || continue
                    push!(get!(Vector{Float64},es,eidx),t)
                    touched[i]=true
                end
            end
        end
    end
    # per-face coincident partner lists for the region keep-table
    coinc_by_face=[Dict{Int,Vector{Tuple{Int,Int}}}() for _ in 1:N]
    for (i,fi,j,fj) in coinc
        push!(get!(Vector{Tuple{Int,Int}},coinc_by_face[i],fi),(j,fj))
        push!(get!(Vector{Tuple{Int,Int}},coinc_by_face[j],fj),(i,fi))
    end
    kept=NamedTuple[]
    extra_arcs=map(1:N) do i
        S=solids[i]
        # imprint arcs settle only after every split does — the pieces are
        # indexed by the partner operands' own split tables; degenerate-
        # section arcs come first so covered imprints drop instead of
        # duplicating a carrier
        [begin
                    f=S.faces[fidx]
                    ea=NamedTuple[]
                    by_winner=Dict{Int,Vector{NamedTuple}}()
                    for spec in esec_imps[i][fidx]
                        push!(get!(Vector{NamedTuple},by_winner,spec.wside),
                              spec)
                    end
                    for w in sort!(collect(keys(by_winner)))
                        append!(ea,_brep_esec_arcs(solids[w],S,f,
                                                 by_winner[w],esplits[w],
                                                 w,tol))
                    end
                    arcs=copy(ea)
                    for j in sort!(collect(keys(imps[i][fidx])))
                        append!(arcs,_brep_imprint_arcs(
                            S,solids[j],f,imps[i][fidx][j],esplits[j],
                            secs_pf[i][fidx],j,arcs,tol))
                    end
                    arcs
                end for fidx in eachindex(S.faces)]
    end
    # Fragments keep an operand whose every face, edge and vertex comes through
    # whole (`_brep_uncut_faces`): `rebuilt` collects the others.
    uncut=op===:fragments ?
        _brep_uncut_faces(solids,esplits,secs_pf,extra_arcs,tol) : nothing
    rebuilt=falses(N)
    # (operand, carrier, point, rank) of walls another operand's face stands for
    replaced=Tuple{Int,Int,Any,NTuple{3,Float64},Float64}[]
    for i in 1:N
        S=solids[i];es=esplits[i];extras=extra_arcs[i]
        for (fidx,f) in enumerate(S.faces)
            # an operand is geometrically modified when a face carries
            # interior imprint/section arcs or loses a region — a coincident
            # plane without overlapping imprint does not modify it
            isempty(extras[fidx]) || (touched[i]=true)
            regions,arcs,cycles=_brep_face_regions(
                S,f,i,es,secs_pf[i][fidx],extras[fidx],tol,caller)
            shared=if op===:difference && f.sg.occ===:plane && length(regions)>1 &&
                      !isempty(extras[fidx]) && !isempty(imps[i][fidx])
                _brep_imprinted_lines(S,f,solids,imps[i][fidx],tol)
            end
            po=_brep_path_order(S,f,regions,arcs,cycles,tol;
                sections=secs_pf[i][fidx],shared)
            pfirsts=nothing
            if po===nothing
                regions=_brep_regions_from_first_vertex(S,f,regions,arcs,cycles)
            else
                regions,pfirsts=po
            end
            cofaces=get(coinc_by_face[i],fidx,Tuple{Int,Int}[])
            for (ri,region) in enumerate(regions)
                uv=_brep_region_sample(arcs,cycles,region,tol,caller)
                P=_brep_surface_eval(f.sg,uv[1],uv[2])
                if get(ENV,"BREP_DEBUG_ARCS","")!=""
                    println("DBG   region i=$i fidx=$fidx stag=" *
                            "$(get(f,:stag,0)) uv=$(round.(uv,digits=3)) " *
                            "P=$(round.(P,digits=3)) area=",
                            round(sum(abs,_brep_cycle_area(arcs,cycles[c])
                                     for c in region),sigdigits=6))
                end
                # a region sitting on coincident partner faces is on those
                # solids' boundary — point-in-solid cannot classify them; the
                # partners join the membership labels by normal direction
                same_p=Int[];opp_p=Int[]
                whole_p=uncut!==nothing && uncut[i][fidx] ? i : N+1
                for (oj,ofidx) in cofaces
                    of=solids[oj].faces[ofidx]
                    _brep_point_in_face(solids[oj].edges,of,P,tol) || continue
                    push!(_brep_coinc_sameside(f,of) ? same_p : opp_p,oj)
                    uncut!==nothing && uncut[oj][ofidx] && (whole_p=min(whole_p,oj))
                end
                coincident=!isempty(same_p)||!isempty(opp_p)
                lin=_brep_bit(i);lout=UInt64(0)
                for oj in same_p
                    lin|=_brep_bit(oj)
                end
                for oj in opp_p
                    lout|=_brep_bit(oj)
                end
                for k in 1:N
                    k==i && continue
                    (k in same_p || k in opp_p) && continue
                    _brep_point_in_solid(solids[k],P,tol,caller) || continue
                    b=_brep_bit(k);lin|=b;lout|=b
                end
                keep_in=_brep_label_keep(op,lin,nobj)
                keep_out=_brep_label_keep(op,lout,nobj)
                uses=Tuple{UInt64,Int}[]
                if coincident
                    # the lowest-indexed coincident copy carries the wall,
                    # an uncut face before a piece of a cut one —
                    # the same computation on that operand's own face emits
                    # the identical uses, so non-owners emit nothing
                    owner=whole_p<=N ? whole_p : minimum(vcat(i,same_p,opp_p))
                    if owner!=i
                        touched[i]=rebuilt[i]=true
                        push!(replaced,(i,owner,f.sg,P,length(kept)+0.5))
                        continue
                    end
                    if !isempty(opp_p) &&
                            (op===:union || op===:intersection)
                        # opposite-normal copies sandwich distinct material —
                        # under fuse/common that seam is internal and drops
                        touched[i]=true;continue
                    end
                    keep_in && push!(uses,(lin,f.orev))
                    keep_out && push!(uses,(lout,-f.orev))
                else
                    keep_in && push!(uses,(lin,f.orev))
                    keep_out && push!(uses,(lout,-f.orev))
                end
                # a wall between two kept cells is internal to the fuse — it
                # carries no result boundary. The cell ops keep both uses:
                # the wall separates two different result pieces
                if op===:union && length(uses)==2
                    # A containing solid participates even if all its own
                    # boundary faces survive. The fused solid has new identity.
                    for k in 1:N
                        ((lin|lout)&_brep_bit(k))!=0 && (touched[k]=true)
                    end
                    empty!(uses)
                end
                isempty(uses) && (touched[i]=rebuilt[i]=true;continue)
                # a face bounding a cell that another operand occupies is a
                # foreign wall inside that operand's solid — e.g. a tool fully
                # contained in the object bounds a cavity of the object's
                # result piece. The container is then modified even though
                # none of its own faces is cut, so it must not be taken for
                # an unmodified (pseudo) operand that keeps its old shell.
                for (mask,_) in uses, k in 1:N
                    (k==i || (mask&_brep_bit(k))==0) && continue
                    (k in same_p || k in opp_p) && continue
                    touched[k]=rebuilt[k]=true
                end
                wires=[ [ (key=arcs[k].key,fwd=fwd,pc=arcs[k].pc,
                           t0=arcs[k].t0,t1=arcs[k].t1,crv=arcs[k].crv,
                           vt0=arcs[k].vt0,vt1=arcs[k].vt1,neg=arcs[k].neg)
                         for (k,fwd) in cycles[c] ] for c in region ]
                spec=(sg=f.sg,stag=f.stag,wires=wires,uses=uses,
                      sgn=uses[1][2],oi=i)
                isempty(sec_edges) ||
                    (spec=merge(spec,(sev=sec_edges,)))
                pfirsts===nothing || (spec=merge(spec,(pfirst=pfirsts[ri],)))
                length(regions)==1 && haskey(contacts,(i,fidx)) &&
                    (spec=merge(spec,(inner=contacts[(i,fidx)],)))
                push!(kept,spec)
            end
        end
    end
    # the owner's piece of a wall stands in for operand i's face there when
    # i's image is ordered
    for (i,owner,sg,P,rank) in replaced
        fo=findfirst(ks->get(ks,:oi,0)==owner && _brep_faces_coincident(ks.sg,sg) &&
                         _brep_spec_has_point(ks,P,tol),kept)
        fo===nothing || (kept[fo]=merge(kept[fo],
            (also=vcat(get(kept[fo],:also,Tuple{Int,Float64}[]),[(i,rank)]),)))
    end
    # fuse glues same-domain pieces on one carrier into single faces;
    # fragments/difference keep their imprint splits. Common glues only
    # regions serving the same cell set — a cross-cell merge would erase the
    # shared wall edges that bound each piece's shell. Abutting operands
    # carry coincident rims under distinct operand keys — relabel them onto
    # one canonical key first or the unify cannot see the shared edge and
    # each kept partner emits its own copy (a dangling curve in the shell).
    kept=_occ_shared_rim_keys(kept,tol)
    if op===:fragments
        # solids touching along an edge share it: both operands are rebuilt
        # around the one curve
        before=[Set(ar.key for w in s.wires for ar in w) for s in kept]
        kept=_occ_shared_rim_keys(kept,tol;cross=true)
        for (k,s) in enumerate(kept)
            all(ar->ar.key in before[k],(ar for w in s.wires for ar in w)) &&
                continue
            touched[s.oi]=rebuilt[s.oi]=true
            for w in s.wires, ar in w
                ar.key in before[k] && continue
                for (k2,s2) in enumerate(kept)
                    ar.key in before[k2] && (touched[s2.oi]=rebuilt[s2.oi]=true)
                end
            end
        end
        # Contact alone modifies no solid (Gmsh 4.15.2: a rod standing on a
        # box, or filling a hole of it, keeps its Volume, Surface, Curve and
        # Point tags; the box is rebuilt around the rod's face).
        for i in 1:N
            rebuilt[i] || !all(uncut[i]) || any(key->key[1]==i,keys(contacts)) ||
                (touched[i]=false)
        end
    end
    op===:union && (kept=_brep_unify_union(kept,tol,caller))
    op===:intersection &&
        (kept=_brep_unify_union(kept,tol,caller;same_uses=true))
    return kept,touched
end

# For each (piece, operand): the first kept-face position of that operand's
# own faces (or coincident stand-ins) on the piece's boundary.
function _brep_piece_first_own(pieces,kept)
    own=Dict{Tuple{Any,Int},Float64}()
    for p in pieces, cf in p.comps, fi in cf
        for (oi,pos) in vcat([(get(kept[fi],:oi,0),Float64(fi))],
                             get(kept[fi],:also,Tuple{Int,Float64}[]))
            oi==0 && continue
            k=(p,oi)
            own[k]=min(get(own,k,Inf),pos)
        end
    end
    return own
end

# The pieces of a split face in OpenCASCADE's order, as far as measured: the
# piece at the far end of the face's first wire edge comes first. Gmsh
# 4.15.2 lists a box fragmented by a sphere over its (xmin,ymin,zmin) corner
# as box∩sphere, then the rest (the box's first edge -1 runs down to that
# corner); a pyramid whose base is pierced by a cylinder as the pyramid's
# outer part first; a cylinder's band at its top circle first.
function _brep_regions_from_first_vertex(S,f,regions,arcs,cycles)
    length(regions)<2 && return regions
    (isempty(f.wires) || isempty(f.wires[1])) && return regions
    eidx,sgn,_=f.wires[1][1]
    e=S.edges[eidx]
    P0=_brep_vertex_eval(e.curve,sgn>0 ? e.t1 : e.t0)
    scale=max(1.0,abs(P0[1]),abs(P0[2]),abs(P0[3]))
    at(r)=any(c->any(a->begin
            ar=arcs[a[1]]
            _b3dist(_brep_vertex_eval(ar.crv,ar.vt0),P0)<=1e-9*scale ||
                _b3dist(_brep_vertex_eval(ar.crv,ar.vt1),P0)<=1e-9*scale
        end,cycles[c]),r)
    k=findfirst(at,regions)
    (k===nothing || k==1) && return regions
    return vcat([regions[k]],regions[1:k-1],regions[k+1:end])
end

# A whole line coincident with another operand's edge becomes a common
# block. In the wire splitter it then iterates from its start, just as a
# split edge does, even though it still spans the original parameter range.
function _brep_imprinted_lines(S,f,solids,imprints,tol)
    shared=Set{Int}()
    for wire in f.wires, (eidx,_,_) in wire
        e=S.edges[eidx]
        e.curve.kind===:line || continue
        a,b=S.pts[e.v1],S.pts[e.v2]
        for (j,items) in imprints, imp in items
            other=solids[j]
            g=other.edges[imp.eidx]
            g.curve.kind===:line || continue
            c,d=other.pts[g.v1],other.pts[g.v2]
            if (_b3dist(a,c)<=tol && _b3dist(b,d)<=tol) ||
               (_b3dist(a,d)<=tol && _b3dist(b,c)<=tol)
                push!(shared,S.ctags[eidx])
                break
            end
        end
    end
    return shared
end

# OpenCASCADE's face builder (BOPAlgo_BuilderFace) on a face a section or
# imprint edge lies on. Its wire splitter takes the face's edges as
# BOPAlgo_Builder::BuildSplitFaces lists them — the source face's edges in
# stored order (the chain's first edge, then the rest backwards), each one's
# pieces by parameter in the face's orientation, then every section edge
# FORWARD and REVERSED — and collects them into connexity blocks level by
# level (`_brep_level_blocks`). In a block that is not one plain loop the
# path walk (BOPAlgo_WireSplitter::Path) starts at each vertex in the
# block's vertex order, along each of its unused outgoing edges in turn, and
# a loop closes on the cycle that edge starts; it is stored backwards from
# the edge that closes it, which is the edge Gmsh lists first (ShapeFix_Wire
# keeps the first stored edge). The face's pieces come in the order their
# outer loops close. A piece's vertices iterate from its lower parameter, a
# box edge kept whole from its end (BRepPrim).
#
# Returns the regions in that order and, per region, the key of the outer
# wire's first listed arc, or `nothing` when the face's blocks are plain
# loops (stored as collected: `_brep_regular_store`) or a cycle has no
# entry the walk can start from.
#
# `sheet`: the source is a sheet, whose wire is stored as its chain and
# whose edges (BRepBuilderAPI_MakeEdge) iterate from their start.
function _brep_path_order(S,f,regions,arcs,cycles,tol;sheet::Bool=false, sections=(),shared=nothing)
    isempty(regions) && return nothing
    (isempty(f.wires) || isempty(f.wires[1])) && return nothing
    # A section, a sheet edge, or a linear imprint across a planar cut
    # requires the wire walk. A cylinder's end circles on the cutting
    # planes keep their own ordering (transfinite.geo).
    own=Set{Int}()
    if sheet || shared!==nothing
        for w in f.wires, (eidx,_,_) in w
            push!(own,S.ctags[eidx])
        end
    end
    any(arcs) do ar
        !(ar.key isa Tuple && ar.key[1]===:e) ||
            ((sheet || (shared!==nothing && ar.crv.kind===:line)) && !(ar.key[2] in own))
    end || return nothing
    # the source face's winding against the traced cycles: the walk runs in
    # the face's own orientation
    sa=0.0
    for (eidx,sgn,pc) in f.wires[1]
        ed=S.edges[eidx]
        sa+=_brep_pc_arc_area(pc,sgn>0 ? ed.t0 : ed.t1,sgn>0 ? ed.t1 : ed.t0)
    end
    tr=0.0
    for r in regions
        a=_brep_cycle_area(arcs,cycles[r[1]])
        abs(a)>abs(tr) && (tr=a)
    end
    (sa==0.0 || tr==0.0) && return nothing
    flip=(sa>0)!=(tr>0)
    # directed arcs of each cycle in the face's orientation
    ncyc=length(cycles)
    nat=Vector{Vector{Tuple{Int,Bool}}}(undef,ncyc)
    for c in 1:ncyc
        cy=cycles[c]
        v=Vector{Tuple{Int,Bool}}(undef,length(cy))
        for (q,(k,fwd)) in enumerate(cy)
            v[flip ? length(cy)+1-q : q]=(k,fwd⊻flip)
        end
        nat[c]=v
    end
    used=Dict{Tuple{Int,Bool},Int}()   # directed arc => cycle of a region
    for rg in regions, c in rg, d in nat[c]
        used[d]=c
    end
    # 3-D vertices
    pts=NTuple{3,Float64}[]
    function vid(q)
        sc=max(1.0,abs(q[1]),abs(q[2]),abs(q[3]))
        for (i,p) in enumerate(pts)
            _b3dist(p,q)<=1e-7*sc && return i
        end
        push!(pts,q);return length(pts)
    end
    na=length(arcs)
    vlo=Vector{Int}(undef,na);vhi=Vector{Int}(undef,na)
    for (k,ar) in enumerate(arcs)
        lo,hi=ar.vt0<=ar.vt1 ? (ar.vt0,ar.vt1) : (ar.vt1,ar.vt0)
        vlo[k]=vid(_brep_vertex_eval(ar.crv,lo))
        vhi[k]=vid(_brep_vertex_eval(ar.crv,hi))
    end
    # the builder's input: directed arcs with their vertices in iteration
    # order
    ent=Tuple{Int,Bool}[];sv=NTuple{2,Int}[]
    added=falses(na)
    plane=!sheet && f.sg.occ===:plane
    function add_arc!(k)
        added[k] && return
        added[k]=true
        ar=arcs[k]
        first_hi=false
        if plane && ar.key isa Tuple && ar.key[1]===:e
            # a box edge kept whole iterates from its end vertex
            for (eidx,_,_) in Iterators.flatten(f.wires)
                S.ctags[eidx]==ar.key[2] || continue
                ed=S.edges[eidx]
                lo,hi=minmax(ed.t0,ed.t1)
                a,b=minmax(ar.key[3],ar.key[4])
                ptol=1e-9*max(1.0,abs(lo),abs(hi))
                first_hi=abs(a-lo)<=ptol && abs(b-hi)<=ptol &&
                    (shared===nothing || !(ar.key[2] in shared))
                break
            end
        end
        pair=first_hi ? (vhi[k],vlo[k]) : (vlo[k],vhi[k])
        for d in ((k,true),(k,false))
            haskey(used,d) || continue
            push!(ent,d);push!(sv,pair)
        end
    end
    for w in f.wires
        n=length(w)
        for q in (sheet ? (1:n) : Iterators.flatten((1:min(1,n),n:-1:2)))
            ct=S.ctags[w[q][1]]
            ks=Int[]
            for (k,ar) in enumerate(arcs)
                (ar.key isa Tuple && ar.key[1]===:e && ar.key[2]==ct) &&
                    push!(ks,k)
            end
            sort!(ks;by=k->min(arcs[k].key[3],arcs[k].key[4]))
            if length(ks) > 2 && !isempty(sections)
                # Edge-edge contacts split the source edge before edge-face
                # intersections. Subdividing a span later appends its new
                # pieces after the surviving spans. This changes the first
                # vertex of the wire walk when a rod meets a ridge on exit.
                eidx = w[q][1]
                edge = S.edges[eidx]
                early = Float64[edge.t0, edge.t1]
                for section in sections, anchor in (section.anc0, section.anc1)
                    anchor === nothing && continue
                    (anchor.A === nothing || anchor.B === nothing) && continue
                    hit = section.myside == 1 ? anchor.A : anchor.B
                    hit[2] == eidx && push!(early, hit[3])
                end
                if length(early) > 2
                    original(t) = any(u -> abs(t - u) <= tol, early)
                    sort!(ks; by=k -> !(original(arcs[k].key[3]) && original(arcs[k].key[4])))
                end
            end
            for k in ks
                add_arc!(k)
            end
        end
    end
    for k in 1:na
        add_arc!(k)
    end
    ne=length(ent)
    nv=length(pts)
    # connexity blocks, level by level from each unreached vertex in input
    # order (BOPAlgo_WireSplitter::MakeConnexityBlocks)
    ve=[Int[] for _ in 1:nv]
    vorder=Int[]
    for j in 1:ne, v in sv[j]
        isempty(ve[v]) && push!(vorder,v)
        j in ve[v] || push!(ve[v],j)
    end
    blk=zeros(Int,ne);border=Int[]
    vseen=falses(nv)
    level=Int[];nxt=Int[]
    nb=0
    for v0 in vorder
        vseen[v0] && continue
        vseen[v0]=true;nb+=1
        empty!(level);push!(level,v0)
        while !isempty(level)
            empty!(nxt)
            for v in level, j in ve[v]
                blk[j]==0 || continue
                blk[j]=nb;push!(border,j)
                for u in sv[j]
                    vseen[u] || (vseen[u]=true;push!(nxt,u))
                end
            end
            level,nxt=nxt,level
        end
    end
    # a block that is one plain loop is stored as collected
    deg=zeros(Int,nv);bv=zeros(Int,nv)
    for b in 1:nb
        fill!(deg,0)
        for j in border
            blk[j]==b || continue
            for v in sv[j]
                deg[v]+=1
            end
        end
        all(d->d==0 || d==2,deg) && return nothing
    end
    # each block's vertex order and per-vertex edge lists (SplitBlock), from
    # the block's edges in level order: Gmsh 4.15.2 lists a square's pieces
    # cut by disks at its corners (0,0), the rest, (1,0), (0,1), (1,1)
    vrank=zeros(Int,nv);pos=Dict{Tuple{Int,Int},Int}()
    cnt=zeros(Int,nv);r=0
    for j in border
        for v in sv[j]
            vrank[v]==0 && (r+=1;vrank[v]=r)
            cnt[v]+=1;pos[(j,v)]=cnt[v]
        end
    end
    # a directed arc's start vertex
    function startv(d)
        k,fwd=d;ar=arcs[k]
        return (ar.vt0<=ar.vt1)==fwd ? vlo[k] : vhi[k]
    end
    best=fill((typemax(Int),typemax(Int),typemax(Int)),ncyc)
    bstart=zeros(Int,ncyc)
    for j in 1:ne
        d=ent[j];c=used[d]
        v=startv(d)
        p=get(pos,(j,v),0)
        p==0 && continue
        key=(blk[j],vrank[v],p)
        key<best[c] && (best[c]=key;bstart[c]=j)
    end
    order=sortperm(collect(eachindex(regions));by=ri->best[regions[ri][1]])
    out=regions[order]
    firsts=Tuple{Any,Bool}[]
    for rg in out
        c=rg[1]
        bstart[c]==0 && return nothing
        d=ent[bstart[c]]
        q=findfirst(==(d),nat[c])
        q===nothing && return nothing
        k,fwd=nat[c][mod1(q-1,length(nat[c]))]
        push!(firsts,(arcs[k].key,fwd))
    end
    return out,firsts
end

# Two sections on a common face that cross each other (the two ellipses of
# equal crossed cylinders, which meet where the cylinders touch) cut each
# other there: the crossing is a vertex of both, so the face's wire graph
# splits into regions at it. Without the cut the faces stayed whole and a
# fuse of two such cylinders returned one of them unchanged.
function _brep_section_crossings!(sec_cuts,sections,skip,tol;solids=nothing)
    n=length(sections)
    # a closed ellipse section of two curved faces has a vertex at its own
    # origin (the +X end of its major axis), as OpenCASCADE's intersection
    # curve: Gmsh 4.15.2 splits the crossed cylinders' ellipses at (r,±r,0).
    # A plane's ellipse on a cylinder is cut at the cylinder's seam only
    # (simple5.geo: 12 points).
    for si in 1:n
        skip[si] && continue
        A=sections[si]
        (A.closed && A.curve.kind===:ellipse) || continue
        solids!==nothing &&
            (solids[A.oi].faces[A.fa].sg.occ===:plane ||
             solids[A.oj].faces[A.fb].sg.occ===:plane) && continue
        for (lo,hi) in A.spans, k in -2:3
            t=k*_OCC_TWO_PI
            (lo+tol<t<hi-tol) || continue
            cuts=get!(Vector{Float64},sec_cuts,si)
            any(c->abs(c-t)<tol,cuts) || push!(cuts,t)
        end
    end
    for si in 1:n, sj in 1:n
        si==sj && continue
        (skip[si] || skip[sj]) && continue
        A=sections[si];B=sections[sj]
        # ellipse sections (crossed cylinders, two or three) — other
        # sections meet at operand edges, where the edge splits already cut
        # them; fitted traces of sphere/cylinder contacts produced hundreds
        # of spurious crossings (compsolid2.geo)
        (A.curve.kind===:ellipse && B.curve.kind===:ellipse) || continue
        _brep_same_curve3d(A.curve,B.curve,tol) && continue
        pa=pb=nothing
        for (ka,fa,pca) in ((A.oi,A.fa,A.pcA),(A.oj,A.fb,A.pcB)),
                (kb,fb,pcb) in ((B.oi,B.fa,B.pcA),(B.oj,B.fb,B.pcB))
            (ka==kb && fa==fb) || continue
            pa=pca;pb=pcb;break
        end
        pa===nothing && continue
        ts=_brep_ellipse_plane_params(A.curve,B.curve)
        for (lo,hi) in A.spans, (blo,bhi) in B.spans
        for t0 in ts, k in (A.closed ? (-2:2) : (0:0))
            t=t0+k*_OCC_TWO_PI
            (lo+tol<t<hi-tol) || continue
            P=_brep_curve_eval(A.curve,t)
            tb=_brep_curve_param(B.curve,P,(blo+bhi)/2)
            # the lift nearest the middle of B's span
            (tb!==nothing && blo-tol<=tb<=bhi+tol) || continue
            # Both points lie in B's plane, so this is the distance within
            # it: relative to the conics, not to their position.
            _b3dist(_brep_curve_eval(B.curve,tb),P)<=
                1e-7*max(A.curve.rx,A.curve.ry,B.curve.rx,B.curve.ry) || continue
            cuts=get!(Vector{Float64},sec_cuts,si)
            any(c->abs(c-t)<tol,cuts) || push!(cuts,t)
        end
        end
    end
    return nothing
end

# Three operands meet in points where a face of each crosses the other two:
# the ball of a coax pin joint, the rod ending in it and the cross rod
# leaving it meet in two such points, through which run the rod's rim on
# the ball, the cross rod's rim on the ball and the two rods' own section.
# With two operands, two sections on one face meet only on an edge of the
# other operand, and its edge splits cut them there. Points of three lie
# inside all three faces and nothing cut the sections at them, so the
# faces' wiring ran through them: the union of the rod with the ball and
# the cross rod left Curve[17] on one face, where uniting the three one at
# a time succeeded. A pair of sections on a common face whose other faces
# belong to two different operands is cut where the two curves cross: a
# crossing of their pcurves on that face, refined to the meeting point in
# space. The ellipse pairs are `_brep_section_crossings!`'s. Coincident
# sections give no crossings: a ball across the common wall of two abutting
# boxes meets both walls in one circle (compsolid2.geo), where a search for
# crossings once found hundreds. Returns each cut section's (parameter,
# point) pairs, one point per meeting shared by all the sections through
# it: their pieces end at that vertex, and on each face at one uv node (a
# fitted pcurve reaches it a residual off the exact one, and the ball's two
# rims never met in the wiring).
function _brep_section_triple_cuts!(sec_cuts,sections,skip,solids,tol)
    n=length(sections)
    triples=Dict{Int,Vector{Tuple{Float64,NTuple{3,Float64}}}}()
    n<3 && return triples
    points=NTuple{3,Float64}[]
    samples(sec)=begin
        lo,hi=sec.spans[1]
        [_brep_curve_eval(sec.curve,lo+(hi-lo)*k/16) for k in 0:16]
    end
    pts=[skip[i] ? NTuple{3,Float64}[] : samples(sections[i]) for i in 1:n]
    function box(p)
        lo=reduce((a,b)->min.(a,b),p);hi=reduce((a,b)->max.(a,b),p)
        return lo,hi
    end
    boxes=[isempty(p) ? nothing : box(p) for p in pts]
    for si in 1:n, sj in si+1:n
        (skip[si] || skip[sj]) && continue
        A=sections[si];B=sections[sj]
        (A.curve.kind===:ellipse && B.curve.kind===:ellipse) && continue
        shared=nothing
        for (ka,fa,pa,oa) in ((A.oi,A.fa,A.pcA,A.oj),(A.oj,A.fb,A.pcB,A.oi)),
                (kb,fb,pb,ob) in ((B.oi,B.fa,B.pcA,B.oj),(B.oj,B.fb,B.pcB,B.oi))
            (ka==kb && fa==fb && oa!=ob) || continue
            shared=(k=ka,f=fa,pa=pa,pb=pb);break
        end
        shared===nothing && continue
        (alo,aB),(blo,bB)=boxes[si],boxes[sj]
        ext=max(maximum(aB.-alo),maximum(bB.-blo))
        ctol=1e-6*ext
        all(i->alo[i]<=bB[i]+ctol && blo[i]<=aB[i]+ctol,1:3) || continue
        _brep_same_curve3d(A.curve,B.curve,tol) && continue
        a0,a1=A.spans[1];b0,b1=B.spans[1]
        # coincident: B's samples lie on A
        on=count(q->begin
                ta=_brep_curve_param(A.curve,q,(a0+a1)/2)
                ta!==nothing && _b3dist(_brep_curve_eval(A.curve,ta),q)<=ctol
            end,pts[sj])
        on>=3 && continue
        face=solids[shared.k].faces[shared.f]
        tas=_brep_ix_generic(shared.pa,shared.pb,b0,b1,tol;
                             sec_crv=A.curve,edge_crv=B.curve,
                             pu=_brep_uperiod(face.sg),pv=_brep_vperiod(face.sg))
        periodic=A.curve.kind in (:circle,:ellipse)
        for ta in tas
            if periodic
                ta=a0+mod(ta-a0,_OCC_TWO_PI)
            end
            tb=_brep_curve_param(B.curve,_brep_curve_eval(A.curve,ta),(b0+b1)/2)
            tb===nothing && continue
            # the meeting point in space: Gauss-Newton on |A(s)-B(t)|²
            s,t=ta,tb
            for _ in 1:12
                P,dA=_brep_curve_d1(A.curve,s);Q,dB=_brep_curve_d1(B.curve,t)
                r=_b3(P,Q)
                g11=_b3dot(dA,dA);g12=-_b3dot(dA,dB);g22=_b3dot(dB,dB)
                h1=_b3dot(dA,r);h2=-_b3dot(dB,r)
                det=g11*g22-g12*g12
                det>0 || break
                ds=-(g22*h1-g12*h2)/det;dt=-(g11*h2-g12*h1)/det
                s+=ds;t+=dt
                abs(ds)+abs(dt)<=1e-15*max(1.0,abs(s),abs(t)) && break
            end
            # on both trimmed spans
            (a0-tol<=s<=a1+tol && b0-tol<=t<=b1+tol) || continue
            P,dA=_brep_curve_d1(A.curve,s);Q,dB=_brep_curve_d1(B.curve,t)
            _b3dist(P,Q)<=ctol || continue
            # a transversal crossing; a touching pair is no vertex here
            _b3norm(_b3cross(dA,dB))>1e-6*_b3norm(dA)*_b3norm(dB) || continue
            M=_b3mul(_b3add(P,Q),0.5)
            k=findfirst(X->_b3dist(X,M)<=ctol,points)
            k===nothing ? push!(points,M) : (M=points[k])
            for (idx,sec,u,(lo,hi)) in ((si,A,s,(a0,a1)),(sj,B,t,(b0,b1)))
                lo+tol<u<hi-tol || continue
                cuts=get!(Vector{Float64},sec_cuts,idx)
                X=_brep_curve_eval(sec.curve,u)
                any(c->abs(c-u)<tol ||
                       _b3dist(_brep_curve_eval(sec.curve,c),X)<=ctol,cuts) &&
                    continue
                push!(cuts,u)
                push!(get!(Vector{Tuple{Float64,NTuple{3,Float64}}},
                           triples,idx),(u,M))
            end
        end
    end
    return triples
end

# The meeting point a triple cut of section `si` placed at parameter `t`.
function _brep_triple_at(triples,si,t,tol)
    for (u,P) in get(triples,si,())
        abs(u-t)<tol && return P
    end
    return nothing
end

# A meeting point's node on face `f`, the same for every piece ending there.
function _brep_triple_uv(f,P)
    uv=_brep_surface_uv(f.sg,P)
    _brep_uv_singular(f.sg,uv,1e-9) && return nothing
    return uv
end

# A section that touches a boundary edge of one of its faces without
# crossing it — a box face's trace of a cylinder inscribed in the box, a
# circle tangent to the face's side — keeps its span through the point,
# where the edge itself is split (the pierce of a tangent line is a double
# root). The point is a vertex of both: cut the section there, or the face's
# wiring passes it by and the regions on either side merge through it
# (four corners of the face came out as one face pinched at the tangent
# points, and a cut of the box failed). Only analytic sections: a traced one
# ends where it meets a wire. `sections` carry their faces as (oi,fa) and
# (oj,fb), operands 1 and 2 when unnamed; `esplits[k]` is operand k's edge
# split table.
function _brep_section_touch_cuts!(sec_cuts,sections,skip,solids,esplits,tol)
    for (si,sec) in enumerate(sections)
        skip[si] && continue
        sec.curve.kind in (:line,:circle,:ellipse) || continue
        for (k,fidx) in ((get(sec,:oi,1),sec.fa),(get(sec,:oj,2),sec.fb))
            S=solids[k];es=esplits[k]
            for wire in S.faces[fidx].wires,(eidx,_,_) in wire
                ps=get(es,eidx,nothing)
                ps===nothing && continue
                e=S.edges[eidx]
                e.curve.kind===:degenerate && continue
                for t in ps, (lo,hi) in sec.spans
                    P=_brep_curve_eval(e.curve,t)
                    s=_brep_curve_param(sec.curve,P,(lo+hi)/2)
                    (s!==nothing && lo+tol<s<hi-tol) || continue
                    Q=_brep_curve_eval(sec.curve,s)
                    _b3dist(Q,P)<=10tol*max(1.0,maximum(abs,P)) || continue
                    # a point the edge's splits take for a vertex the section
                    # already has (`_brep_edge_splits` merges them) is that
                    # vertex, not a cut a few 1e-8 beside it
                    near(x)=_b3dist(_brep_curve_eval(sec.curve,x),Q)<100tol
                    (near(lo) || near(hi)) && continue
                    # A cylinder seam crossing is cut on the local chart.
                    # Re-inverting its rounded world point on a translated
                    # ellipse can place a second cut a few ulps beside it.
                    f=S.faces[fidx]
                    if sec.curve.kind===:ellipse && f.sg.occ===:cylinder &&
                            e.curve.kind===:line
                        pc=k==get(sec,:oi,1) ? sec.pcA : sec.pcB
                        seams=_brep_pc_seam_cuts(S.edges,f,pc,lo,hi,tol)
                        scale=max(maximum(abs,P),sec.curve.rx,sec.curve.ry)
                        ptol=min(100tol,16*_brep_position_eps(scale))
                        any(u->_b3dist(P,_brep_curve_eval(sec.curve,u))<=ptol,
                            seams) && continue
                    end
                    cuts=get!(Vector{Float64},sec_cuts,si)
                    any(near,cuts) || push!(cuts,s)
                end
            end
        end
    end
    return nothing
end

# Parameters where the ellipse `a` meets the plane of the ellipse `b`.
# Two sections of the same two cylinders lie on both of them. The level
# field of either face then vanishes along the other section, and only
# rounding decides its sign: at an offset of 100 its roots cut the
# ellipse every few degrees. The crossing is the root of
# α cos t + β sin t = γ instead.
function _brep_ellipse_plane_params(a,b)
    n=_b3unit(b.n)
    α=a.rx*_b3dot(n,a.x)
    β=a.ry*_b3dot(n,a.y)
    γ=_b3dot(n,_b3(b.c,a.c))
    amp=hypot(α,β)
    # Rounding of the centres and frames bounds a meaningful amplitude.
    ptol=16*_brep_position_eps(max(maximum(abs,a.c),maximum(abs,b.c),a.rx,a.ry,b.rx,b.ry))
    (amp>ptol && abs(γ)<=amp+ptol) || return Float64[]
    φ=atan(β,α)
    # A plane touching the ellipse within that rounding meets it once.
    amp-abs(γ)<=ptol && return [γ<0 ? φ+π : φ]
    δ=acos(clamp(γ/amp,-1.0,1.0))
    return [φ-δ,φ+δ]
end

# The order of a split sheet face's pieces in OpenCASCADE: as its own edges
# meet them, edge by edge in stored order (the chain's first edge, then the
# rest backwards: baffles.geo's Surface 19 lists its piece in the first box
# before the one in the second) and each edge's pieces along it;
# then the pieces bounded only by other shapes' edges, as those edges meet
# them: the last operand's edges first, each operand's edges in stored
# order, the piece inside the operand owning the edge first. Gmsh
# 4.15.2 (extrude.geo's fragment of a rectangle, a square inside it and a
# disk): rectangle rest 1, rectangle∩disk 2, square∩disk 3, square rest 4;
# with the disk before the square the last two swap. A square cut by a
# strip lists its pieces along its first edge. `opof` maps a curve tag to
# (operand, position among that operand's stored edges).
function _brep_regions_sheet_order(S,f,regions,arcs,cycles,
                                   opof=Dict{Int,Tuple{Int,Int}}(),
                                   where=ar->nothing,inside=(j,r)->false)
    length(regions)<2 && return regions
    on=Dict{Int,Vector{Tuple{Int,Bool}}}()      # arc -> (region, fwd)
    for (ri,r) in enumerate(regions), c in r, (a,fwd) in cycles[c]
        push!(get!(Vector{Tuple{Int,Bool}},on,a),(ri,fwd))
    end
    order=Int[]
    add(ri)=(ri in order || push!(order,ri))
    for wire in f.wires, kk in Iterators.flatten((1:min(1,length(wire)),
                                                 length(wire):-1:2))
        (eidx,sgn,_)=wire[kk]
        ct=S.ctags[eidx]
        pieces=Tuple{Float64,Int}[]
        for (a,ar) in enumerate(arcs)
            k=ar.key
            (k isa Tuple && length(k)>=4 && k[1]===:e && k[2]==ct) || continue
            push!(pieces,(sgn>0 ? min(k[3],k[4]) : -max(k[3],k[4]),a))
        end
        sort!(pieces)
        for (_,a) in pieces, (ri,_) in get(on,a,())
            add(ri)
        end
    end
    # other operands' edge pieces: last operand first, then along each edge
    rank=Tuple{Int,Int,Float64,Int}[]
    for (a,ar) in enumerate(arcs)
        k=ar.key
        o,pos=k isa Tuple && length(k)>=4 && k[1]===:e ?
            get(opof,k[2],(0,0)) : (0,0)
        if o!=0
            push!(rank,(-o,pos,min(k[3],k[4]),a))
        else
            # a section arc: the operand edge it lies on, found by position
            w=where(ar)
            push!(rank,w===nothing ? (1,0,0.0,a) : (-w[1],w[2],w[3],a))
        end
    end
    sort!(rank)
    for (o,_,_,a) in rank
        hits=get(on,a,())
        # the piece inside the operand whose edge this is comes first
        for (ri,_) in hits
            o<0 && inside(-o,regions[ri]) && add(ri)
        end
        for (ri,_) in hits
            add(ri)
        end
    end
    for ri in eachindex(regions)
        add(ri)
    end
    return regions[order]
end

# The faces of each operand that no other one cuts: nothing is drawn on them, no
# edge of theirs is split, and no vertex coincides with another operand's (two
# coinciding vertices make a new one, and with it new edges and faces). Such a
# face stands for all that coincide with it (BOPAlgo_Builder prefers the original
# face over a piece of a split one).
function _brep_uncut_faces(solids,esplits,secs_pf,extras,tol)
    return map(eachindex(solids)) do i
        S=solids[i]
        whole=map(enumerate(S.edges)) do (eidx,e)
            ends=(_brep_vertex_eval(e.curve,e.t0),_brep_vertex_eval(e.curve,e.t1))
            lo,hi=minmax(e.t0,e.t1)
            for t in get(esplits[i],eidx,())
                lo<t<hi || continue
                q=_brep_vertex_eval(e.curve,t)
                all(p->_b3dist(q,p)>_occ_confusion(),ends) && return false
            end
            return !any(eachindex(solids)) do j
                j!=i && any(enumerate(solids[j].pts)) do (b,q)
                    any(p->_b3dist(p,q)<=tol,ends) && !(solids[j].ptags[b] in S.ptags)
                end
            end
        end
        [isempty(extras[i][k]) && isempty(secs_pf[i][k]) &&
             all(use->whole[use[1]],Iterators.flatten(f.wires)) for (k,f) in enumerate(S.faces)]
    end
end

# Operands whose distinct vertices coincide (two boxes touching at a corner)
# share that vertex in OpenCASCADE's result, so both are rebuilt around it
# (Gmsh 4.15.2: 15 points, not 16). Vertices that are already one entity —
# cells of an earlier fragment — are no contact.
function _brep_vertex_vertex_touch!(touched,solids,tol)
    N=length(solids)
    for i in 1:N, j in i+1:N
        (touched[i] && touched[j]) && continue
        hit=false
        for (a,p) in enumerate(solids[i].pts), (b,q) in enumerate(solids[j].pts)
            solids[i].ptags[a]==solids[j].ptags[b] && continue
            _b3dist(p,q)<=tol || continue
            hit=true;break
        end
        hit && (touched[i]=touched[j]=true)
    end
    return touched
end

# ── result materialization ──────────────────────────────────────────────────

function _brep_vertex_eval(crv,t)
    crv.kind===:degenerate && return crv.xyz
    return _brep_curve_eval(crv,t)
end

# Solid-shaped view of a kept-face subset for `_brep_point_in_solid` — the
# containment tests that group result shells into volumes.
function _brep_spec_solid_view(kept,fis)
    faces=NamedTuple[];vedges=NamedTuple[]
    for fi in fis
        spec=kept[fi]
        wires=Vector{Tuple{Int,Int,NamedTuple}}[]
        for wire in spec.wires
            w=Tuple{Int,Int,NamedTuple}[]
            for ar in wire
                # a per-arc edge view — the arc's t0/t1 are the pcurve's own
                # parameter range, which a mirrored imprint negates
                push!(vedges,(curve=ar.crv,t0=ar.t0,t1=ar.t1))
                push!(w,(length(vedges),ar.fwd ? 1 : -1,ar.pc))
            end
            push!(wires,w)
        end
        push!(faces,(sg=spec.sg,stag=spec.stag,orev=1,wires=wires))
    end
    return (edges=vedges,faces=faces)
end

# One boundary vertex of a kept-face subset — the representative point used
# for shell containment tests.
_brep_spec_rep(kept,fis) =
    _brep_vertex_eval(kept[fis[1]].wires[1][1].crv,
                      kept[fis[1]].wires[1][1].vt0)

# OpenCASCADE's vertex/face interference: a vertex of one operand inside a
# plane face of another (the pole of a sphere resting on a box) becomes an
# internal vertex of that face, and the face's solid a modified shape, which
# fuse and fragments rebind under fresh tags (Gmsh 4.15.2: the box of
# `fuse(box, resting sphere)` comes back as volume 3 with faces 8 to 13). A
# cut leaves the object as it is (`modify=false`). Faces of coincident
# planes are imprinted by their own pass and need nothing from here.
# Returns the contact points by (operand, face): a rebuilt face embeds them,
# so that the two surface meshes share the node where they touch (a cavity
# touching its box is no valid boundary for the volume mesh otherwise).
function _brep_vertex_face_touch!(touched,solids,coinc,tol;modify=true)
    inset=1.0e-6
    N=length(solids)
    contacts=Dict{Tuple{Int,Int},Vector{NTuple{3,Float64}}}()
    for i in 1:N, j in 1:N
        i==j && continue
        for e in solids[i].edges, t in (e.t0,e.t1)
            P=_brep_vertex_eval(e.curve,t)
            for (fj,f) in enumerate(solids[j].faces)
                f.sg.occ===:plane || continue
                abs(_b3dot(_b3(P,f.sg.center),f.sg.axis))<=tol || continue
                any(c->(c[1]==i && c[3]==j && c[4]==fj) ||
                       (c[1]==j && c[2]==fj && c[3]==i),coinc) && continue
                uv=_brep_surface_uv(f.sg,P)
                all(d->_brep_uv_in_face(solids[j].edges,f,
                        (uv[1]+d[1],uv[2]+d[2]),tol),
                    ((0.0,0.0),(inset,0.0),(-inset,0.0),(0.0,inset),
                     (0.0,-inset))) || continue
                modify && (touched[j]=true)
                known=get!(Vector{NTuple{3,Float64}},contacts,(j,fj))
                any(q->_b3dist(q,P)<=_occ_confusion(),known) || push!(known,P)
                break
            end
        end
    end
    return contacts
end

# Whether the 3-D point P lies on the boundary of the solid view `solid`:
# on one of its faces (carrier within 100·tol of P, uv inside the trim) or
# on a face's wire. Ray parity says nothing there.
function _brep_point_on_view(solid,P,tol)
    dtol=100tol*max(1.0,abs(P[1]),abs(P[2]),abs(P[3]))
    for face in solid.faces
        sg=face.sg
        uv=_brep_surface_uv(sg,P)
        _b3dist(_brep_surface_eval(sg,uv[1],uv[2]),P)<=dtol || continue
        uper=_brep_uperiod(sg);vper=_brep_vperiod(sg)
        (uper>0 || vper>0) && (uv=_brep_wrap_uv(uv,
            _brep_face_ubase(solid.edges,face),uper,
            _brep_face_vbase(solid.edges,face),vper))
        _brep_uv_in_face(solid.edges,face,uv,tol) && return true
        for wire in face.wires,(eidx,_,pc) in wire
            e=solid.edges[eidx]
            e.curve.kind===:degenerate && continue
            _brep_pc_near(pc,e.t0,e.t1,uv,20tol) && return true
        end
    end
    return false
end

# Whether the shell component `fis` lies inside the solid view `outer`. The
# first of its points off `outer`'s boundary decides — its representative
# vertex, then points along its edges, then inside its faces. Where the two
# shells touch the containment test answers either way: a sphere inscribed
# in a box touches it at its poles and at the middle of its seam, the old
# vote over those three points read the cavity as outside, and it became a
# solid of its own with a negative volume. The vote is kept for a component
# every sampled point of which lies on `outer`.
function _brep_spec_inside(kept,fis,outer,tol,caller)
    decide(P)=_brep_point_on_view(outer,P,tol) ? nothing :
        _brep_point_in_solid(outer,P,tol,caller)
    r=decide(_brep_spec_rep(kept,fis))
    r===nothing || return r
    for fi in fis, wire in kept[fi].wires, ar in wire
        ar.crv.kind===:degenerate && continue
        span=ar.vt1-ar.vt0
        for f in (0.5,0.25,0.75)
            r=decide(_brep_curve_eval(ar.crv,ar.vt0+f*span))
            r===nothing || return r
        end
    end
    for fi in fis
        uv=_occ_spec_ruv(kept[fi],tol,caller)
        r=decide(_brep_surface_eval(kept[fi].sg,uv[1],uv[2]))
        r===nothing || return r
    end
    first=_brep_point_in_solid(outer,_brep_spec_rep(kept,fis),tol,caller)
    for fi in fis, wire in kept[fi].wires, ar in wire
        ar.crv.kind===:degenerate && continue
        span=ar.vt1-ar.vt0
        second=_brep_point_in_solid(
            outer,_brep_curve_eval(ar.crv,ar.vt0+0.5*span),tol,caller)
        second==first && return first
        return _brep_point_in_solid(
            outer,_brep_curve_eval(ar.crv,ar.vt0+0.25*span),tol,caller)
    end
    return first
end

# Join the faces that meet at a non-manifold result edge (more than two face
# uses) as OpenCASCADE's shell splitter does: around the edge, two faces
# next to each other with the solid's material between them bound the same
# solid there. Joining every use glued the four corner solids of a box cut
# by a cylinder inscribed in it, which meet along the tangent lines, into one
# broken shell, and a pairing by count alone joined the two halves of a
# cylinder cut by a ball tangent to it at the equator into one solid with a
# cavity touching its wall. Faces leaving the edge tangentially (the side of
# the box and the cylinder there) part at a nudge into each face. `key` is
# the edge's arc key, `fs` its face uses, `sgnof(fi)` a face's side sign in
# this cell (the cell lies on the −sign·normal side), `at(fi)` a face's
# union-find index. When the fan cannot be laid out, shells the edge leaves
# open (an odd number of uses) join each other.
function _brep_fan_join!(parent,findroot,at,kept,key,fs,sgnof)
    tol=_BREP_TOL
    rows=Tuple{Int,NTuple{3,Float64},NTuple{3,Float64}}[]   # (fi, Pin, m)
    ar0=nothing
    for fi in unique(fs)
        spec=kept[fi]
        for w in spec.wires, ar in w
            ar.key==key || continue
            ar0===nothing && (ar0=ar)
            tm=(ar.t0+ar.t1)/2
            uvm=_brep_pc_eval(ar.pc,tm)
            dt=_brep_pc_tangent(ar.pc,tm)
            dn=hypot(dt[1],dt[2])
            dn>0.0 || return false
            nx,ny=-dt[2]/dn,dt[1]/dn
            ext=max(_brep_pc_uv_extent(ar.pc,ar.t0,ar.t1),tol)
            Pin=nothing
            for fδ in (1e-2,1e-3,1e-1,1e-4)
                δ=fδ*ext;pt=nothing;nside=0
                for sgn in (1,-1)
                    q=(uvm[1]+sgn*δ*nx,uvm[2]+sgn*δ*ny)
                    _occ_spec_in_uv(spec,q[1],q[2],tol) || continue
                    nside+=1;pt=q
                end
                nside==1 || continue
                Pin=_brep_surface_eval(spec.sg,pt[1],pt[2])
                break
            end
            Pin===nothing && return false
            # the cell lies on the −sign·normal side of the face
            m=_b3mul(_brep_surface_normal(spec.sg,uvm[1],uvm[2]),
                     -Float64(sgnof(fi)))
            push!(rows,(fi,Pin,m))
        end
    end
    (ar0===nothing || length(rows)<3) && return false
    tm=(ar0.vt0+ar0.vt1)/2
    Pe=_brep_curve_eval(ar0.crv,tm)
    t=_occ_edge_tangent(ar0.crv,tm,tol)
    (t===nothing || _b3norm(t)<tol) && return false
    t=_b3unit(t)
    ref=abs(t[1])<0.9 ? (1.0,0.0,0.0) : (0.0,1.0,0.0)
    u1=_b3unit(_b3cross(t,ref));u2=_b3cross(t,u1)
    # each face's angle around the edge (counterclockwise about t) and the
    # side of its radial its material lies on: the cross product of the
    # radial with the material normal stays clear of zero for faces leaving
    # tangentially, where the normal against a bisector does not
    fan=Tuple{Float64,Int,Int}[]
    for (fi,Pin,m) in rows
        r=_b3(Pin,Pe);r=_b3(r,_b3mul(t,_b3dot(r,t)))
        _b3norm(r)<tol && return false
        side=_b3dot(_b3cross(r,m),t)
        side==0.0 && return false
        push!(fan,(atan(_b3dot(r,u2),_b3dot(r,u1)),fi,side>0 ? 1 : -1))
    end
    sort!(fan;by=first)
    k=length(fan)
    for i in 1:k
        _,fa,sa=fan[i];_,fb,sb=fan[mod1(i+1,k)]
        # material counterclockwise of a and clockwise of b: one wedge
        (sa>0 && sb<0 && fa!=fb) || continue
        ri,rj=findroot(parent,at(fa)),findroot(parent,at(fb))
        ri!=rj && (parent[ri]=rj)
    end
    return true
end

function _brep_join_open_shells!(parent,findroot,fs,at,kept,key,sgnof)
    _brep_fan_join!(parent,findroot,at,kept,key,fs,sgnof) && return nothing
    open=Dict{Int,Bool}()
    for fi in fs
        r=findroot(parent,at(fi))
        open[r]=!get(open,r,false)
    end
    any(values(open)) || return nothing
    for i in eachindex(fs), j in i+1:length(fs)
        fi,fj=fs[i],fs[j]
        (hasproperty(kept[fi],:uses) && hasproperty(kept[fj],:uses) &&
         isdisjoint((u[1] for u in kept[fi].uses),
                    (u[1] for u in kept[fj].uses))) && continue
        ri,rj=findroot(parent,at(fi)),findroot(parent,at(fj))
        (ri==rj || !open[ri] || !open[rj]) && continue
        parent[ri]=rj
        open[rj]=false;open[ri]=false
    end
    return nothing
end

# Containment forms a forest: a component's parent is the component containing
# it one nesting level up. Even-depth components are disjoint solids — each
# becomes its own result volume (Gmsh's OCC Boolean returns one volume per
# solid); odd-depth components are void shells attached to their parent
# volume. Returns the volume groups (each a list of component indices, first
# entry the outer shell).
function _brep_volume_groups(inside,inside_count,caller)
    ncomp=length(inside_count)
    parent=zeros(Int,ncomp)
    for i in 1:ncomp
        inside_count[i]==0 && continue
        for j in 1:ncomp
            if inside[j,i] && inside_count[j]==inside_count[i]-1
                parent[i]=j;break
            end
        end
        parent[i]==0 && throw(ErrorException(
            "$caller: nested Boolean result shell has no parent component"))
    end
    groups=Vector{Int}[]
    vol_of=zeros(Int,ncomp)
    for i in sortperm(inside_count)
        if iseven(inside_count[i])
            push!(groups,[i]);vol_of[i]=length(groups)
        else
            push!(groups[vol_of[parent[i]]],i)
            vol_of[i]=vol_of[parent[i]]
        end
    end
    return groups
end

_brep_materialize_boolean!(m::GeoModel,t::Int,op::Symbol,ta::Int,tb::Int,caller)=
    _brep_with_span_layouts(()->_brep_materialize_boolean_impl!(m,t,op,ta,tb,caller))
function _brep_materialize_boolean_impl!(m::GeoModel,t::Int,op::Symbol,
                                         ta::Int,tb::Int,caller)
    kept=_brep_collect_faces(m,op,ta,tb,caller)
    isempty(kept) && return nothing   # empty result — the caller drops the
                                      # preallocated records and binds nothing
    tol=_BREP_TOL
    # global result edge table + 3-D vertex dedupe, first-appearance order
    scale=1.0
    for p in values(m.points)
        scale=max(scale,abs(p[1]),abs(p[2]),abs(p[3]))
    end
    tol3=1e-9*scale
    res_edges=NamedTuple[]            # (curve,t0,t1) — same shape as operands
    res_verts=NTuple{3,Float64}[]
    emap=Dict{Any,Int}()
    function vertex_of(p)
        for (i,q) in enumerate(res_verts)
            _b3dist(p,q)<tol3 && return i
        end
        push!(res_verts,p);return length(res_verts)
    end
    # Keep terminal anchors from every canonical piece, including joined spans.
    vfix=Dict{Int,NamedTuple}()
    for spec in kept, wire in spec.wires, ar in wire
        ei=get!(emap,ar.key) do
            # vt0/vt1 are the 3-D curve's own parameters (imprint arcs carry
            # a reversed pcurve parametrization under mirrored frame maps)
            push!(res_edges,(curve=ar.crv,t0=ar.vt0,t1=ar.vt1))
            length(res_edges)
        end
        # a merged key spans several source pieces — widen to their union.
        # A rim-relabeled partner traces the same segment on its own curve
        # record — its params are foreign, and the canonical span already
        # covers it (both endpoints coincide), so only same-record arcs
        # extend the stored span.
        e=res_edges[ei]
        if ar.crv===e.curve
            lo=min(e.t0,ar.vt0,ar.vt1);hi=max(e.t1,ar.vt0,ar.vt1)
            (lo==e.t0 && hi==e.t1) ||
                (res_edges[ei]=(curve=e.curve,t0=lo,t1=hi))
        end
        _brep_record_piece_vertices!(vfix,ei,spec,ar,res_edges[ei].curve)
    end
    # endpoints → vertices (deduped, first appearance in wire order); the
    # endpoints of a merged edge are its span extrema — interior piece
    # junctions are not result vertices
    edge_verts=Vector{Tuple{Int,Int}}(undef,length(res_edges))
    for (ei,e) in enumerate(res_edges)
        fx=get(vfix,ei,nothing)
        p0=fx!==nothing && e.t0==fx.t0 && fx.v0!==nothing ?
            fx.v0 : _brep_vertex_eval(e.curve,e.t0)
        p1=fx!==nothing && e.t1==fx.t1 && fx.v1!==nothing ?
            fx.v1 : _brep_vertex_eval(e.curve,e.t1)
        va=vertex_of(p0)
        vb=vertex_of(p1)
        edge_verts[ei]=(va,vb)
    end
    # shell components: faces adjacent through shared result edges
    parent=collect(1:length(kept))
    function findroot(uf,x)
        while uf[x]!=x
            uf[x]=uf[uf[x]];x=uf[x]
        end
        x
    end
    edge_faces=Dict{Int,Vector{Int}}()
    for (fi,spec) in enumerate(kept), wire in spec.wires, ar in wire
        ei=emap[ar.key]
        push!(get!(Vector{Int},edge_faces,ei),fi)
    end
    # two faces on a result edge is a manifold edge — join unconditionally.
    # More than two is a non-manifold tangent contact through one shared
    # key: only shells left open there join (`_brep_join_open_shells!`).
    for fs in values(edge_faces)
        length(fs)==2 || continue
        fi,fj=fs
        ri,rj=findroot(parent,fi),findroot(parent,fj)
        ri!=rj && (parent[ri]=rj)
    end
    ekey=Vector{Any}(undef,length(res_edges))
    for (k,i) in emap
        ekey[i]=k
    end
    for ei in eachindex(res_edges)
        fs=get(edge_faces,ei,nothing)
        (fs===nothing || length(fs)<=2) && continue
        _brep_join_open_shells!(parent,findroot,fs,identity,kept,ekey[ei],
                                fi->kept[fi].sgn)
    end
    comps=Dict{Int,Vector{Int}}()
    for fi in 1:length(kept)
        push!(get!(Vector{Int},comps,findroot(parent,fi)),fi)
    end
    # operand order: A's kept faces precede B's, so sorting components by
    # first face index puts the A-derived component's solid first
    comp_faces=sort!(collect(values(comps));by=minimum)
    # exterior components first: a component inside another component's shell
    # is a cavity
    ncomp=length(comp_faces)
    inside=falses(ncomp,ncomp)          # inside[j,i] — comp i sits inside comp j
    inside_count=zeros(Int,ncomp)
    for i in 1:ncomp, j in 1:ncomp
        i==j && continue
        if _brep_spec_inside(kept,comp_faces[i],
                _brep_spec_solid_view(kept,comp_faces[j]),tol,caller)
            inside[j,i]=true;inside_count[i]+=1
        end
    end
    groups=_brep_volume_groups(inside,inside_count,caller)
    # materialize — every new entity is tracked for rollback
    points=Int[];curves=Int[];loops=Int[];surfaces=Int[];shells=Int[]
    extra_volumes=Int[]
    try
        ptag=Vector{Int}(undef,length(res_verts))
        for (i,p) in enumerate(res_verts)
            ptag[i]=_add_occ_point!(m,p)
            push!(points,ptag[i])
        end
        # like the OCC primitive materializers, result vertices carry no
        # explicit mesh-size constraint — `_volume_boundary_size_field`
        # derives them from incident edges
        for p in points
            delete!(m.point_size,p)
            delete!(m.point_w,p)
        end
        ctag=Vector{Int}(undef,length(res_edges))
        for (i,e) in enumerate(res_edges)
            va,vb=edge_verts[i]
            crv=e.curve
            local c
            if crv.kind===:degenerate
                c=_add_occ_degenerate!(m,ptag[va])
                # a pole edge cut by sections keeps its own longitude span
                (e.t0==0.0 && e.t1==_OCC_TWO_PI) ||
                    (m.curve_geometry[c]=merge(m.curve_geometry[c],
                                               (t0=e.t0,t1=e.t1)))
            elseif crv.kind===:line
                c=_alloc_tag!(m,1,0,caller)
                m.curves[c]=(ptag[va],ptag[vb])
                m.curve_geometry[c]=(occ=:line,origin=crv.o,dir=crv.d,
                                     t0=e.t0,t1=e.t1)
            elseif crv.kind===:circle
                c=_add_occ_circle!(m,ptag[va],ptag[vb],crv.c,crv.n,
                                   crv.x,crv.y,crv.r,e.t0,e.t1)
            elseif crv.kind===:ellipse
                c=_alloc_tag!(m,1,0,caller)
                m.curves[c]=(ptag[va],ptag[vb])
                m.curve_types[c]=:ellipse
                m.curve_geometry[c]=(occ=:ellipse,center=crv.c,n=crv.n,
                                     X=crv.x,Y=crv.y,rx=crv.rx,ry=crv.ry,
                                     t0=e.t0,t1=e.t1)
            else
                # :bspline — re-emit the evaluator record restamped to the
                # result span; `crv.ctype` preserves the source curve kind
                # (:copied_curve/:tensor_bspline/:tensor_bezier)
                crv.kind===:bspline || throw(ArgumentError(
                    "$caller: unsupported result curve kind $(crv.kind)"))
                c=_alloc_tag!(m,1,0,caller)
                m.curves[c]=(ptag[va],ptag[vb])
                m.curve_types[c]=crv.ctype
                m.curve_geometry[c]=merge(crv.g,(t0=e.t0,t1=e.t1))
            end
            ctag[i]=c;push!(curves,c)
        end
        # a multi-component result extracts its own shells' components from the
        # shared snapshot mesh — the primary tag links to itself
        length(groups)>1 && (m.boolean_components[t]=t)
        for (gi,group) in enumerate(groups)
            volume_shells=Int[]
            for ci in group
                stags=Int[]
                for fi in comp_faces[ci]
                    spec=kept[fi]
                    pcdict=Dict{Int,NamedTuple}()
                    loop_tags=Int[]
                    for wire in spec.wires
                        ids=Int[]
                        for ar in wire
                            c=ctag[emap[ar.key]]
                            # a neg arc's pcurve params run opposite the edge
                            # parameter — uv-forward traversal is then
                            # edge-backward, so the OCC occurrence
                            # orientation (signed tag + pcurve slot) flips
                            efwd=ar.fwd ⊻ ar.neg
                            push!(ids,efwd ? c : -c)
                            # stored pcurves are edge-parametrized — mirrored
                            # imprints negate their pcurve's parameter
                            pcst=ar.neg ? _brep_flip_pc(ar.pc,caller) : ar.pc
                            ent=get(pcdict,c,nothing)
                            if efwd
                                if !(ent===nothing || ent.fwd===nothing)
                                    throw(ErrorException(
                                        "$caller: duplicate forward pcurve " *
                                        "on Curve[$c]"))
                                end
                                pcdict[c]=(fwd=pcst,
                                           rev=ent===nothing ? nothing :
                                                                  ent.rev)
                            else
                                ent===nothing || ent.rev===nothing ||
                                    throw(ErrorException(
                                        "$caller: duplicate reverse pcurve " *
                                        "on Curve[$c]"))
                                pcdict[c]=(fwd=ent===nothing ? nothing :
                                                                  ent.fwd,
                                           rev=pcst)
                            end
                        end
                        lt=add_curve_loop!(m,ids)
                        push!(loops,lt);push!(loop_tags,lt)
                    end
                    sg=merge(spec.sg,(pcurves=_brep_pc_slots(pcdict),))
                    st=_add_occ_surface!(m,spec.sg.occ,loop_tags,sg)
                    push!(surfaces,st);push!(stags,spec.sgn*st)
                    face=m.surface_geometry[st]
                    for wire in spec.wires, ar in wire
                        c=ctag[emap[ar.key]]
                        ar.crv.kind===:degenerate &&
                            _occ_bind_degenerate!(m,c,face)
                    end
                end
                sh=add_surface_loop!(m,stags)
                push!(shells,sh);push!(volume_shells,sh)
            end
            if gi==1
                m.volumes[t]=volume_shells
            else
                et=_alloc_tag!(m,3,0,caller)
                m.volumes[et]=volume_shells
                m.booleans[et]=(op=op,a=ta,b=tb)
                m.boolean_operands[et]=m.boolean_operands[t]
                m.boolean_components[et]=t
                push!(extra_volumes,et)
            end
        end
    catch
        for et in extra_volumes
            delete!(m.volumes,et);delete!(m.booleans,et)
            delete!(m.boolean_operands,et);delete!(m.boolean_components,et)
        end
        for sh in shells
            delete!(m.surface_loops,sh)
        end
        _occ_materialize_rollback!(m,points,curves,loops,surfaces,0)
        m.volumes[t]=Int[]
        delete!(m.boolean_components,t)
        rethrow()
    end
    return nothing
end

# ── multi-operand materialization ───────────────────────────────────────────
#
# Group an N-way Boolean's kept face regions into result solids. A fuse
# merges every kept cell through shared result edges; the other ops keep one
# piece per membership cell — a face between two kept cells enters both
# pieces' shells with opposite signs (OCC's shared partition wall). Each
# group's boundary components then decompose under the same containment
# forest as the binary path.
#
# Returns `(pieces, image, created)`:
#   pieces — sorted `(srcs, pseudo, shells)`; `srcs` is the union of the
#       piece's cell membership bits, `pseudo` is the operand index the piece
#       coincides with when it is exactly that operand's own unmodified solid
#       (0 otherwise), `shells` its materialized surface loops
#   image  — per operand, the indices of `pieces` forming its modified image
#       (union/difference credit objects only, matching OCC's GF maps)
#   created — every materialized entity tag, for caller-side rollback

_brep_materialize_multi!(m::GeoModel,op::Symbol,tags,kept,touched,nops::Int,
                         nobj::Int,caller;natural::Bool=false)=
    _brep_with_span_layouts(()->_brep_materialize_multi_impl!(
        m,op,tags,kept,touched,nops,nobj,caller;natural=natural))
function _brep_materialize_multi_impl!(m::GeoModel,op::Symbol,tags,
                                       kept,touched,nops::Int,nobj::Int,caller;
                                       natural::Bool=false)
    tol=_BREP_TOL
    scale=1.0
    for p in values(m.points)
        scale=max(scale,abs(p[1]),abs(p[2]),abs(p[3]))
    end
    tol3=1e-9*scale
    # piece grouping: fuse merges all cells; the cell ops group by mask
    if op===:union
        gspecs=[collect(eachindex(kept))]
        gmasks=[UInt64(0)]
    else
        gmasks=sort!(collect(Set{UInt64}(
            u[1] for spec in kept for u in spec.uses)))
        gspecs=[[fi for (fi,spec) in enumerate(kept)
                 if any(u->u[1]==gm,spec.uses)] for gm in gmasks]
    end
    pieces=NamedTuple[]     # (srcs,pseudo,comps,order)
    for (gi,fis) in enumerate(gspecs)
        n=length(fis)
        pos=Dict{Int,Int}(fi=>k for (k,fi) in enumerate(fis))
        parent=collect(1:n)
        function findroot(uf,x)
            while uf[x]!=x
                uf[x]=uf[uf[x]];x=uf[x]
            end
            x
        end
        # each key's face uses, keys in first-use order
        edge_faces=Dict{Any,Vector{Int}}()
        keyorder=Any[]
        for fi in fis, wire in kept[fi].wires, ar in wire
            haskey(edge_faces,ar.key) || push!(keyorder,ar.key)
            push!(get!(Vector{Int},edge_faces,ar.key),fi)
        end
        # A key shared by two faces is an ordinary manifold edge — join them
        # even across operands (section rims bound both cells).
        for fs in values(edge_faces)
            length(fs)==2 || continue
            fi,fj=fs
            ri,rj=findroot(parent,pos[fi]),findroot(parent,pos[fj])
            ri!=rj && (parent[ri]=rj)
        end
        # A key shared by MORE than two faces is a non-manifold tangent
        # contact: a rim imprinted across operands carries ONE key, and
        # joining all four faces would glue disjoint volumes into a broken
        # shell.
        for key in keyorder
            fs=edge_faces[key]
            length(fs)>2 || continue
            _brep_join_open_shells!(parent,findroot,fs,fi->pos[fi],kept,key,
                fi->op===:union ? kept[fi].uses[1][2] :
                    kept[fi].uses[findfirst(u->u[1]==gmasks[gi],
                                            kept[fi].uses)][2])
        end
        compsd=Dict{Int,Vector{Int}}()
        for fi in fis
            push!(get!(Vector{Int},compsd,findroot(parent,pos[fi])),fi)
        end
        comp_faces=sort!(collect(values(compsd));by=minimum)
        ncomp=length(comp_faces)
        inside=falses(ncomp,ncomp);inside_count=zeros(Int,ncomp)
        for i in 1:ncomp, j in 1:ncomp
            i==j && continue
            if _brep_spec_inside(kept,comp_faces[i],
                    _brep_spec_solid_view(kept,comp_faces[j]),tol,caller)
                inside[j,i]=true;inside_count[i]+=1
            end
        end
        for vg in _brep_volume_groups(inside,inside_count,caller)
            comps=[comp_faces[ci] for ci in vg]
            srcs=UInt64(0)
            if op===:union
                for cf in comps, fi in cf, u in kept[fi].uses
                    srcs|=u[1]
                end
            else
                srcs=gmasks[gi]
            end
            push!(pieces,(srcs=srcs,pseudo=0,comps=comps,
                          order=minimum(minimum,comps)))
        end
    end
    # operand images — a piece credits every operand in its membership mask
    # (OCC's modified/generated maps list the piece under each member)
    image=[Int[] for _ in 1:nops]
    for (pi,p) in enumerate(pieces)
        s=p.srcs
        for i in 1:nops
            (s&_brep_bit(i))!=0 && push!(image[i],pi)
        end
    end
    # a piece is exactly operand i (OCC Extent==0 / IsSame) when i never
    # interacted and this piece is i's only image — all of i's faces then
    # bound it whole. Membership-mask cardinality is not the criterion: a
    # contained operand's face labels include the container's bit
    for (pi,p) in enumerate(pieces)
        for i in 1:nops
            (p.srcs&_brep_bit(i))!=0 || continue
            if !touched[i] && image[i]==[pi]
                pieces[pi]=merge(p,(pseudo=i,));break
            end
        end
    end
    # Fuse follows first appearance. For cell operations the lowest operand
    # and its first face break ties in the shell traversal below.
    first_own=_brep_piece_first_own(pieces,kept)
    if op===:union
        sort!(pieces,by=p->p.order)
    else
        sort!(pieces,by=p->(trailing_zeros(p.srcs),
            get(first_own,(p,trailing_zeros(p.srcs)+1),Inf),p.order))
    end
    # the image indices were computed pre-sort — rebuild them
    image=[Int[] for _ in 1:nops]
    for (pi,p) in enumerate(pieces)
        s=p.srcs
        for i in 1:nops
            (s&_brep_bit(i))!=0 && push!(image[i],pi)
        end
    end
    if op===:union
        for i in 1:nops
            sort!(image[i],by=pi->(get(first_own,(pieces[pi],i),Inf),pi))
        end
    end
    # Both frontends number split solids and their images in shell traversal
    # order. Visiting the two opposite end faces before the shared walls
    # would put the middle piece of three overlapping boxes last.
    srcrep=Dict{Int,Any}()
    if op!==:union && any(img->length(img)>1,image)
        # each face's edges as OpenCASCADE stores them: in its source face's
        # orientation from the edge Gmsh lists first (`_brep_spec_natural`,
        # `_brep_spec_start`)
        wires0=Vector{Any}(undef,length(kept))
        for (fi,s) in enumerate(kept)
            wires0[fi]=s.wires
            haskey(s,:pfirst) || continue
            oi=get(s,:oi,0)
            (oi>0 && s.stag>0 && haskey(m.volumes,tags[oi])) || continue
            rep=get!(()->_brep_extract(m,tags[oi],caller),srcrep,oi)
            k=findfirst(f->f.stag==s.stag,rep.faces)
            k===nothing && continue
            s2,_=_brep_spec_natural(s,rep.faces[k],rep.edges)
            wires0[fi]=_brep_spec_start(s2,rep.faces[k],rep.edges,rep.ctags).wires
        end
        prank(pi,rk)=begin
            best=typemax(Int)
            for cf in pieces[pi].comps, fi in cf
                best=min(best,get(rk,fi,typemax(Int)))
            end
            best
        end
        rks=Dict{Int,Dict{Int,Int}}()
        for i in 1:nops
            rks[i]=_brep_block_rank(kept,wires0,i)
        end
        perm=sortperm(collect(eachindex(pieces));by=pi->begin
            o=trailing_zeros(pieces[pi].srcs)+1
            (o,prank(pi,rks[o]),pi)
        end)
        inv=invperm(perm)
        permute!(pieces,perm)
        for i in 1:nops
            for k in eachindex(image[i])
                image[i][k]=inv[image[i][k]]
            end
            rk=rks[i]
            sort!(image[i];by=pj->(prank(pj,rk),pj))
        end
    end
    emit=falses(length(kept))
    for p in pieces
        p.pseudo==0 || continue
        for cf in p.comps, fi in cf
            emit[fi]=true
        end
    end
    # faces shared between a materialized piece and a preserved (pseudo)
    # operand reuse the operand's existing surface — OCC shares the face
    # TShape, so the neighbor piece's shell references the same Surface
    piece_of=Dict{UInt64,Int}(p.srcs=>pi for (pi,p) in enumerate(pieces))
    pseudo_surf=Dict{Int,Set{Int}}()
    pseudo_ctag=Dict{Int,Vector{Int}}()
    for p in pieces
        p.pseudo==0 && continue
        ss=Set{Int}()
        for sh in m.volumes[tags[p.pseudo]], sc in m.surface_loops[sh]
            push!(ss,abs(sc))
        end
        pseudo_surf[p.pseudo]=ss
        pseudo_ctag[p.pseudo]=_brep_extract(m,tags[p.pseudo],caller).ctags
    end
    reuse=falses(length(kept))
    reuse_ctag=Dict{Any,Int}()
    for (fi,spec) in enumerate(kept)
        emit[fi] || continue
        spec.stag>0 || continue
        i=0
        for u in spec.uses
            pi=get(piece_of,u[1],0)
            if pi!=0 && pieces[pi].pseudo!=0
                i=pieces[pi].pseudo;break
            end
        end
        i==0 && continue
        spec.stag in pseudo_surf[i] || continue
        ok=true
        pset=Set(pseudo_ctag[i])
        for w in spec.wires, ar in w
            (ar.key isa Tuple && length(ar.key)>=2 &&
             ar.key[1]===:e && ar.key[2] in pset) || (ok=false;break)
        end
        ok || continue
        reuse[fi]=true;emit[fi]=false
        for w in spec.wires, ar in w
            # canonical keys already carry the operand's own curve tag
            reuse_ctag[ar.key]=ar.key[2]
        end
    end
    # global result edge table + 3-D vertex dedupe, first-appearance order
    res_edges=NamedTuple[]
    res_verts=NTuple{3,Float64}[]
    emap=Dict{Any,Int}()
    function vertex_of(p)
        for (i,q) in enumerate(res_verts)
            _b3dist(p,q)<tol3 && return i
        end
        push!(res_verts,p);return length(res_verts)
    end
    # Keep terminal anchors from every canonical piece, including joined spans.
    vfix=Dict{Int,NamedTuple}()
    for (fi,spec) in enumerate(kept)
        emit[fi] || continue
        for wire in spec.wires, ar in wire
            haskey(reuse_ctag,ar.key) && continue
            ei=get!(emap,ar.key) do
                push!(res_edges,(curve=ar.crv,t0=ar.vt0,t1=ar.vt1))
                length(res_edges)
            end
            # rim-relabeled partners share the key but carry their own
            # curve record — foreign params; the canonical span already
            # covers the coincident segment, so only same-record arcs widen it
            e=res_edges[ei]
            if ar.crv===e.curve
                lo=min(e.t0,ar.vt0,ar.vt1);hi=max(e.t1,ar.vt0,ar.vt1)
                (lo==e.t0 && hi==e.t1) ||
                    (res_edges[ei]=(curve=e.curve,t0=lo,t1=hi))
            end
            _brep_record_piece_vertices!(vfix,ei,spec,ar,res_edges[ei].curve)
        end
    end
    edge_verts=Vector{Tuple{Int,Int}}(undef,length(res_edges))
    for (ei,e) in enumerate(res_edges)
        fx=get(vfix,ei,nothing)
        p0=fx!==nothing && e.t0==fx.t0 && fx.v0!==nothing ?
            fx.v0 : _brep_vertex_eval(e.curve,e.t0)
        p1=fx!==nothing && e.t1==fx.t1 && fx.v1!==nothing ?
            fx.v1 : _brep_vertex_eval(e.curve,e.t1)
        va=vertex_of(p0)
        vb=vertex_of(p1)
        edge_verts[ei]=(va,vb)
    end
    # each emitted face in its source face's orientation (the OCC bridge
    # re-derives plane axes from the wires it publishes)
    natw=Vector{Any}(undef,length(kept))
    flipped=falses(length(kept))
    for (fi,spec) in enumerate(kept)
        natw[fi]=spec.wires
        (natural && emit[fi]) || continue
        oi=get(spec,:oi,0)
        (oi>0 && spec.stag>0 && haskey(m.volumes,tags[oi])) || continue
        rep=get!(()->_brep_extract(m,tags[oi],caller),srcrep,oi)
        k=findfirst(f->f.stag==spec.stag,rep.faces)
        k===nothing && continue
        s2,fl=_brep_spec_natural(spec,rep.faces[k],rep.edges)
        s2=_brep_spec_start(s2,rep.faces[k],rep.edges,rep.ctags)
        natw[fi]=s2.wires;flipped[fi]=fl
    end
    points=Int[];curves=Int[];loops=Int[];surfaces=Int[];shells=Int[]
    pieces_out=Vector{NamedTuple}(undef,length(pieces))
    try
        # a new curve that ends at a vertex of a preserved operand ends in its Point
        kept_points=sort!(unique!(Int[p for c in values(reuse_ctag) for p in m.curves[c]]))
        ptag=Vector{Int}(undef,length(res_verts))
        for (i,p) in enumerate(res_verts)
            own=findfirst(q->_b3dist(m.points[q],p)<tol3,kept_points)
            if own!==nothing
                ptag[i]=kept_points[own]
                continue
            end
            ptag[i]=_add_occ_point!(m,p)
            push!(points,ptag[i])
        end
        # same convention as the OCC primitive materializers: result
        # vertices carry no explicit mesh-size constraint
        for p in points
            delete!(m.point_size,p)
            delete!(m.point_w,p)
        end
        ctag=Vector{Int}(undef,length(res_edges))
        for (i,e) in enumerate(res_edges)
            va,vb=edge_verts[i]
            crv=e.curve
            local c
            if crv.kind===:degenerate
                c=_add_occ_degenerate!(m,ptag[va])
                # a pole edge cut by sections keeps its own longitude span
                (e.t0==0.0 && e.t1==_OCC_TWO_PI) ||
                    (m.curve_geometry[c]=merge(m.curve_geometry[c],
                                               (t0=e.t0,t1=e.t1)))
            elseif crv.kind===:line
                c=_alloc_tag!(m,1,0,caller)
                m.curves[c]=(ptag[va],ptag[vb])
                m.curve_geometry[c]=(occ=:line,origin=crv.o,dir=crv.d,
                                     t0=e.t0,t1=e.t1)
            elseif crv.kind===:circle
                c=_add_occ_circle!(m,ptag[va],ptag[vb],crv.c,crv.n,
                                   crv.x,crv.y,crv.r,e.t0,e.t1)
            elseif crv.kind===:ellipse
                c=_alloc_tag!(m,1,0,caller)
                m.curves[c]=(ptag[va],ptag[vb])
                m.curve_types[c]=:ellipse
                m.curve_geometry[c]=(occ=:ellipse,center=crv.c,n=crv.n,
                                     X=crv.x,Y=crv.y,rx=crv.rx,ry=crv.ry,
                                     t0=e.t0,t1=e.t1)
            else
                crv.kind===:bspline || throw(ArgumentError(
                    "$caller: unsupported result curve kind $(crv.kind)"))
                c=_alloc_tag!(m,1,0,caller)
                m.curves[c]=(ptag[va],ptag[vb])
                m.curve_types[c]=crv.ctype
                m.curve_geometry[c]=merge(crv.g,(t0=e.t0,t1=e.t1))
            end
            ctag[i]=c;push!(curves,c)
        end
        # one surface per emitted spec — a face shared by two cells is a
        # single surface referenced by both pieces' shells (opposite signs)
        stag=zeros(Int,length(kept))
        for (fi,spec) in enumerate(kept)
            if reuse[fi]
                stag[fi]=spec.stag
                continue
            end
            emit[fi] || continue
            pcdict=Dict{Int,NamedTuple}()
            loop_tags=Int[]
            for wire in natw[fi]
                ids=Int[]
                for ar in wire
                    c=haskey(reuse_ctag,ar.key) ? reuse_ctag[ar.key] :
                        ctag[emap[ar.key]]
                    # a neg arc's pcurve params run opposite the edge
                    # parameter — uv-forward traversal is then edge-backward,
                    # so the OCC occurrence orientation flips
                    efwd=ar.fwd ⊻ ar.neg
                    push!(ids,efwd ? c : -c)
                    pcst=ar.neg ? _brep_flip_pc(ar.pc,caller) : ar.pc
                    ent=get(pcdict,c,nothing)
                    if efwd
                        if !(ent===nothing || ent.fwd===nothing)
                            throw(ErrorException(
                                "$caller: duplicate forward pcurve " *
                                "on Curve[$c]"))
                        end
                        pcdict[c]=(fwd=pcst,
                                   rev=ent===nothing ? nothing : ent.rev)
                    else
                        ent===nothing || ent.rev===nothing ||
                            throw(ErrorException(
                                "$caller: duplicate reverse pcurve " *
                                "on Curve[$c]"))
                        pcdict[c]=(fwd=ent===nothing ? nothing : ent.fwd,
                                   rev=pcst)
                    end
                end
                lt=try
                    add_curve_loop!(m,ids)
                catch err
                    if get(ENV,"BREP_DEBUG_LOOP","")!=""
                        println("DBGLOOP fi=$fi sg=$(spec.sg.occ) " *
                                "nwire=$(length(spec.wires)) ids=$ids")
                        for (k,id) in enumerate(ids)
                            a,b=m.curves[abs(id)]
                            pa=m.points[a];pb=m.points[b]
                            dprev=0.0
                            if k>1
                                a0,b0=m.curves[abs(ids[k-1])]
                                pend=m.points[ids[k-1]>0 ? b0 : a0]
                                dprev=_b3dist(pend,id>0 ? pa : pb)
                            end
                            println("  id=$id ends=($a,$b) " *
                                    "pa=$(round.(pa,digits=10)) " *
                                    "pb=$(round.(pb,digits=10)) " *
                                    "dgap=$(round(dprev,sigdigits=3))")
                        end
                        for (wi,ww) in enumerate(spec.wires), ar in ww
                            println("  w$wi key=$(ar.key) vt=($(ar.vt0)," *
                                    "$(ar.vt1)) fwd=$(ar.fwd) neg=$(ar.neg)")
                        end
                    end
                    rethrow()
                end
                push!(loops,lt);push!(loop_tags,lt)
            end
            sg=_brep_piece_sg(spec,pcdict)
            st=_add_occ_surface!(m,spec.sg.occ,loop_tags,sg)
            push!(surfaces,st);stag[fi]=st
            face=m.surface_geometry[st]
            for wire in spec.wires, ar in wire
                c=haskey(reuse_ctag,ar.key) ? reuse_ctag[ar.key] :
                    ctag[emap[ar.key]]
                ar.crv.kind===:degenerate &&
                    _occ_bind_degenerate!(m,c,face)
            end
            # Contact points of another operand's vertices: the result
            # vertex there when the result has one, else the point of the
            # operand that stays as it is. Only a contact inside one
            # result solid is embedded (a cavity touching the outer shell:
            # its boundary is no valid triangulation unless both surface
            # meshes have the node). Two solids touching in a point mesh
            # apart, each with its own node there; sharing it, as Gmsh
            # does, is refused by the merged-mesh manifold check.
            for P in get(spec,:inner,())
                at(ar)=_b3dist(P,_brep_vertex_eval(ar.crv,ar.vt0))<tol3 ||
                       _b3dist(P,_brep_vertex_eval(ar.crv,ar.vt1))<tol3
                any(p->p.pseudo==0 && any(cf->fi in cf,p.comps) &&
                       any(cf->any(fk->fk!=fi && any(w->any(at,w),
                           kept[fk].wires),cf),p.comps),pieces) || continue
                vi=findfirst(q->_b3dist(P,q)<tol3,res_verts)
                pt=vi===nothing ? 0 : ptag[vi]
                if pt==0
                    for (tag,q) in m.points
                        _b3dist(P,q)<tol3 && (pt==0 || tag<pt) && (pt=tag)
                    end
                end
                pt==0 && continue
                inner=get!(Vector{NTuple{2,Int}},m.embeds,(2,st))
                (0,pt) in inner || push!(inner,(0,pt))
            end
        end
        # shells per piece component — the shell entry sign is the spec's use
        # sign for this piece's cell
        ranks=Dict{Int,Dict{Int,Int}}()
        for (pi,p) in enumerate(pieces)
            p.pseudo!=0 && continue
            pshells=Int[]
            for cf in p.comps
                # OpenCASCADE's face order (its owner is the lowest operand)
                if natural && op===:union
                    cf=_brep_shell_bfs(cf,natw)
                elseif natural
                    own=trailing_zeros(p.srcs)+1
                    draft=_brep_piece_draft(p.comps,kept,own,length(image[own]))
                    seed=!draft && op===:difference && length(image[own])==1 &&
                        haskey(srcrep,own) ? _brep_cut_shell_seed(cf,kept,srcrep[own]) : 0
                    rk=draft || seed!=0 ? nothing :
                        get!(()->_brep_block_rank(kept,natw,own),ranks,own)
                    cf=_brep_shell_faces(cf,kept,natw,own,draft,rk,seed)
                end
                stags=Int[]
                for fi in cf
                    spec=kept[fi]
                    sgn=if op===:union
                        spec.uses[1][2]
                    else
                        ui=findfirst(u->u[1]==p.srcs,spec.uses)
                        ui===nothing && throw(ErrorException(
                            "$caller: face piece lost its cell membership"))
                        spec.uses[ui][2]
                    end
                    flipped[fi] && (sgn=-sgn)
                    push!(stags,sgn*stag[fi])
                end
                if get(ENV,"BREP_DEBUG_SHELL","")=="1"
                    println("DBGSHELL pi=$pi cf=$cf stags=$stags")
                    for fi in cf
                        spec=kept[fi]
                        println("  fi=$fi sg=$(spec.sg.occ) uses=$(spec.uses)")
                        for (wi,w) in enumerate(spec.wires), ar in w
                            ei=get(emap,ar.key,0)
                            c=ei!=0 ? ctag[ei] : get(reuse_ctag,ar.key,0)
                            println("    w$wi key=$(ar.key) ei=$ei ctag=$c")
                        end
                    end
                end
                sh=add_surface_loop!(m,stags)
                push!(shells,sh);push!(pshells,sh)
            end
            pieces_out[pi]=(srcs=p.srcs,pseudo=p.pseudo,shells=pshells)
            if op===:union && get(first(kept),:swept_tube,false)
                pieces_out[pi]=merge(pieces_out[pi],(swept_tube=true,))
            end
        end
        for (pi,p) in enumerate(pieces)
            p.pseudo==0 || (pieces_out[pi]=(srcs=p.srcs,pseudo=p.pseudo,
                                            shells=Int[]))
        end
    catch
        for sh in shells
            delete!(m.surface_loops,sh)
        end
        for st in surfaces
            delete!(m.embeds,(2,st))
        end
        _occ_materialize_rollback!(m,points,curves,loops,surfaces,0)
        rethrow()
    end
    return pieces_out,image,(points=points,curves=curves,loops=loops,
                             surfaces=surfaces,shells=shells)
end

# ── multi-component result meshes ────────────────────────────────────────────
#
# A multi-component Boolean result owns one volume per disjoint solid. Extra
# volumes carry the same (op, operand-snapshot) records as the primary tag
# plus a `boolean_components` link; their boundary surface is the subset of
# the shared result mesh containing the volume's own materialized shells.

# Connected tri components of a surface mesh, unioned over shared nodes.
function _mesh_surface_components(mesh::Mesh)
    nt=ntris(mesh)
    parent=collect(1:nt)
    function root(i)
        while parent[i]!=i
            parent[i]=parent[parent[i]];i=parent[i]
        end
        i
    end
    first=Dict{Int32,Int}()
    for ti in 1:nt, k in 1:3
        v=mesh.tris[k,ti]
        j=get(first,v,0)
        if j==0
            first[v]=ti
        else
            ri,rj=root(ti),root(j)
            ri!=rj && (parent[ri]=rj)
        end
    end
    comps=Dict{Int,Vector{Int}}()
    for ti in 1:nt
        push!(get!(Vector{Int},comps,root(ti)),ti)
    end
    return collect(values(comps))
end

function _mesh_tris_subset(mesh::Mesh,trilist::Vector{Int})
    coords=NTuple{3,Float64}[]
    nmap=Dict{Int32,Int32}()
    tris=NTuple{3,Int32}[]
    for ti in trilist
        push!(tris,ntuple(3) do k
            v=mesh.tris[k,ti]
            get!(nmap,v) do
                push!(coords,(mesh.coords[1,v],mesh.coords[2,v],
                              mesh.coords[3,v]))
                Int32(length(coords))
            end
        end)
    end
    cm=Matrix{Float64}(undef,3,length(coords))
    for (i,c) in enumerate(coords)
        cm[:,i].=c
    end
    tm=Matrix{Int32}(undef,3,length(tris))
    for (i,tr) in enumerate(tris)
        tm[:,i].=tr
    end
    return Mesh(cm;tris=tm)
end

# A boundary vertex of a materialized shell — any point on its first face.
function _boolean_shell_rep(m::GeoModel,sh::Int,caller::AbstractString)
    for st in m.surface_loops[sh], lt in m.surfaces[abs(st)]
        ids=m.loops[lt]
        isempty(ids) && continue
        p=m.curves[abs(ids[1])][1]
        return m.points[p]
    end
    throw(ErrorException(
        "$caller: Boolean result shell $sh has no boundary vertices"))
end

# Boundary mesh of one result volume: the connected components of the full
# Boolean result mesh containing the volume's materialized shells.
function _boolean_component_surface(m::GeoModel,t::Int,full::Mesh,
                                    caller::AbstractString)
    reps=NTuple{3,Float64}[
        _boolean_shell_rep(m,sh,caller) for sh in m.volumes[t]]
    isempty(reps) && throw(ErrorException(
        "$caller: Boolean Volume[$t] has no materialized result shells"))
    comps=_mesh_surface_components(full)
    scale=0.0
    for i in axes(full.coords,2)
        scale=max(scale,abs(full.coords[1,i]),abs(full.coords[2,i]),
                  abs(full.coords[3,i]))
    end
    tol=1e-7*scale
    keep=falses(length(comps))
    for rep in reps
        best=0;bestd=Inf;secondd=Inf
        for (ci,tris) in enumerate(comps)
            d=Inf
            for ti in tris, k in 1:3
                v=full.tris[k,ti]
                dd=_b3dist(rep,(full.coords[1,v],full.coords[2,v],
                                full.coords[3,v]))
                dd<d && (d=dd)
            end
            if d<bestd
                secondd=bestd;bestd=d;best=ci
            elseif d<secondd
                secondd=d
            end
        end
        (best!=0 && bestd<=tol) || throw(ErrorException(
            "$caller: Boolean result component is missing from the result " *
            "surface mesh"))
        secondd>tol || throw(ErrorException(
            "$caller: Boolean result components are not separated enough to " *
            "assign mesh components unambiguously"))
        keep[best]=true
    end
    trilist=Int[ti for (ci,tris) in enumerate(comps) if keep[ci]
                for ti in tris]
    return _mesh_tris_subset(full,trilist)
end


# ── parametric surface tessellation ─────────────────────────────────────────
# `mesh_model_surface` meshes planar (and ruled/tric) faces; OCC curved faces
# mesh through their (u,v) domain instead. The boundary reuses the planar
# path's curve discretization — the same `_surface_curve_parameters` grading
# and canonical 3-D coordinates — so neighbouring faces weld shared-edge
# nodes bitwise. The wire's pcurves bound the face's uv domain; on periodic
# surfaces `u` unwraps along the traversal so the domain is an ordinary PSLG
# for `constrained_delaunay`. Interior vertices evaluate through
# `_occ_surface_point`; boundary vertices keep their canonical coordinates.
# Welded-boundary certificate of a lifted parametric sheet. Every welded edge
# is shared by two cells, except an edge carrying exactly one boundary
# segment of the parameter domain (a real rim), which has one. A seam edge
# carries two boundary segments — its two sheets — and closes like an
# interior edge; segments of a collapsed pole/apex row weld away. `false`
# means the sheet does not close: cells dropped as duplicates or collapsed
# where the fill left the seam or a pole under-resolved.
function _occ_weld_boundary_consistent(cells,remap,uxs,uys,xs,ys,segs)
    row=Dict{NTuple{2,Float64},Int}()
    for k in eachindex(uxs)
        get!(row,(uxs[k],uys[k]),k)
    end
    expected=Dict{NTuple{2,Int32},Int}()
    for (i,j) in segs
        ki=get(row,(xs[i],ys[i]),0);kj=get(row,(xs[j],ys[j]),0)
        # An unmapped boundary vertex is not this certificate's finding.
        (ki==0 || kj==0) && return true
        wi=remap[ki];wj=remap[kj]
        wi==wj && continue
        key=wi<wj ? (wi,wj) : (wj,wi)
        expected[key]=get(expected,key,0)+1
    end
    incidence=Dict{NTuple{2,Int32},Int}()
    for tri in cells,(x,y) in ((tri[1],tri[2]),(tri[2],tri[3]),(tri[3],tri[1]))
        key=x<y ? (x,y) : (y,x)
        incidence[key]=get(incidence,key,0)+1
    end
    for (key,count) in incidence
        count==(get(expected,key,0)==1 ? 1 : 2) || return false
    end
    for key in keys(expected)
        haskey(incidence,key) || return false
    end
    return true
end

function _model_occ_curved_surface_mesh_tracked(m::GeoModel,t::Int,
                                        caller::AbstractString;
                                        initial_only::Bool=false,
                                        raw_preimage::Bool=false,
                                        sized_algorithm::Int=0,
                                        size_field=nothing,
                                        _mesh1d_options=nothing,
                                        _sized_strict::Bool=false)
    if sized_algorithm in (5,6) && !initial_only && !raw_preimage &&
            !_sized_strict
        # The sized fill must hand back a sheet that closes on its boundary.
        # If it does not — or its weld repair gives up — the Surface is
        # produced by the fixed lattice instead, never left open.
        attempt=try
            _model_occ_curved_surface_mesh_tracked(m,t,caller;initial_only,
                raw_preimage,sized_algorithm,size_field,_mesh1d_options,
                _sized_strict=true)
        catch err
            err isa InterruptException && rethrow()
            (err isa ArgumentError || err isa ErrorException) || rethrow()
            err
        end
        attempt isa Exception || return attempt
        # Input the builder rejects is rejected again here, by the same check.
        fallback=_model_occ_curved_surface_mesh_tracked(m,t,caller;
            initial_only,raw_preimage,sized_algorithm=0,size_field,
            _mesh1d_options)
        _model_mesh_warn(_model_algorithm_size_options(m,_mesh1d_options,caller),
            "Surface $t: sized parametric fill was not accepted (" *
            sprint(showerror,attempt) * "); using the fixed parametric lattice")
        return fallback
    end
    sg=get(m.surface_geometry,t,nothing)
    occ=sg===nothing ? nothing : get(sg,:occ,nothing)
    (occ in (:cylinder,:sphere,:cone,:torus,:tensor_bspline,:tensor_bezier) ||
     occ===:plane && hasproperty(sg,:natural_bounds)) ||
        throw(ArgumentError(
            "$caller: Surface[$t] has no parametric OCC record"))
    pcurves=get(sg,:pcurves,nothing)
    pcurves===nothing && throw(ArgumentError(
        "$caller: Surface[$t] carries no pcurves"))
    period=_brep_uperiod(sg)
    vperiod=_brep_vperiod(sg)
    forced=Dict{Int,Vector{Float64}}()
    _attribute_forced_parameters(m,t,forced,caller;
        _mesh1d_options=_mesh1d_options)
    xs=Float64[];ys=Float64[]
    lift=NTuple{3,Float64}[]          # canonical 3-D per PSLG vertex
    segs=Tuple{Int,Int}[]
    index=Dict{NTuple{2,Float64},Int}()
    # (owner, parametric) provenance per emitted uv vertex — a boundary
    # sample's Point/Curve identity and curve parameter, or the face itself
    # plus its (u,v) for interior vertices. Same `emit` dedup rule as `lift`:
    # the first writer of a uv position owns the metadata too.
    vertex_meta=Dict{NTuple{2,Float64},
        Tuple{Tuple{Int,Int32},Union{Nothing,NodeParameter}}}()
    # Writer-rounded pcurves of the same cylindrical seam corner can
    # disagree by a few parameter ulps (e.g. 2π versus its decimal record).
    # Reconcile only repeated actual lower-node identities. Distinct CAD
    # entities and the two chart representatives separated by a period keep
    # their own vertices.
    lower_preimages=Dict{Tuple{Int,Int32,Float64},Vector{NTuple{2,Float64}}}()
    uv_tolerance=occ===:cylinder ?
        (128eps(Float64)*period,128eps(Float64)*abs(sg.height)) : (0.,0.)
    function emit(uv,p3,owner,param)
        adjusted=uv
        if occ===:cylinder && (owner[1]==0 || owner[1]==1 && length(param)==1)
            key=(owner[1],owner[2],owner[1]==0 ? 0. : param[1])
            preimages=get!(()->NTuple{2,Float64}[],lower_preimages,key)
            for previous in preimages
                adjusted=(abs(adjusted[1]-previous[1])<=uv_tolerance[1] ?
                    previous[1] : adjusted[1],
                    abs(adjusted[2]-previous[2])<=uv_tolerance[2] ?
                    previous[2] : adjusted[2])
            end
            adjusted in preimages || push!(preimages,adjusted)
        end
        position=adjusted
        return get!(index,position) do
            push!(xs,position[1]);push!(ys,position[2]);push!(lift,p3)
            vertex_meta[position]=(owner,param)
            return length(xs)
        end
    end
    for loop_id in m.surfaces[t]
        _verify_loop_closed(m,loop_id,caller,"Surface[$t]")
        loop_idx=Int[]
        u_prev=nothing;v_prev=nothing
        for signed in m.loops[loop_id]
            curve=abs(signed)
            a,b=m.curves[curve]
            t0,t1=_model_curve_param_bounds(m,curve,caller)
            ent=get(pcurves,curve,nothing)
            ent===nothing && throw(ArgumentError(
                "$caller: Surface[$t] has no pcurve for Curve[$curve]"))
            crec=get(m.curve_geometry,curve,nothing)
            pc=signed<0 && ent.rev!==nothing ? ent.rev : ent.fwd
            if (crec!==nothing && get(crec,:occ,nothing)===:degenerate) ||
                    get(m.curve_types,curve,nothing)===:degenerate
                # A degenerate edge is a single 3-D vertex, but its pcurve
                # still bounds the uv domain: a point-like trace simply
                # deduplicates into a neighbour vertex, while a real span
                # collapses an entire domain row onto the pole. Emit the
                # collapsed row as an ordinary boundary chain — the pole fan.
                # Every sample lifts to the canonical pole vertex, so the
                # bitwise weld below folds the row into the fan apex and each
                # CDT cell touching two row vertices collapses out of the
                # lifted mesh. The row is deliberately NOT u-periodic
                # unwrapped: its two endpoint representatives legitimately
                # differ by the domain's full period, and anchoring the row to
                # `u_prev` would fold the whole wire onto one seam column.
                u0,v0=_occ_pcurve_d0(pc,t0)
                u1,v1=_occ_pcurve_d0(pc,t1)
                tol=1e-9*max(1.0,abs(u0),abs(u1),abs(v0),abs(v1))
                if abs(u1-u0)>tol || abs(v1-v0)>tol
                    # A genuine degenerate edge collapses onto ONE vertex;
                    # distinct endpoints on a row-spanning pcurve is a
                    # corrupt record, not a fan boundary.
                    a==b || throw(ArgumentError(
                        "$caller: Surface[$t] degenerate Curve[$curve] " *
                        "has distinct endpoints — not a collapsed " *
                        "pole/apex"))
                    pole=m.points[a]
                    pscale=max(1.0,abs(pole[1]),abs(pole[2]),abs(pole[3]))
                    ptol=1e-8*pscale
                    uvtol=1e-9*max(1.0,hypot(u1-u0,v1-v0))
                    plist=get(forced,curve,nothing)
                    ordered=plist===nothing ? Float64[t0,t1] :
                                             collect(Float64,plist)
                    isempty(ordered) && (ordered=Float64[t0,t1])
                    # `_surface_curve_parameters` endpoint snapping, so a
                    # stored parameter an ulp off a bound still emits the
                    # exact corner representative.
                    snap=128eps(Float64)*max(1.0,abs(t1-t0))
                    for i in eachindex(ordered)
                        ordered[i]-t0<=snap && (ordered[i]=t0)
                        t1-ordered[i]<=snap && (ordered[i]=t1)
                    end
                    signed<0 && reverse!(ordered)
                    tfirst=signed>0 ? t0 : t1
                    tlast=signed>0 ? t1 : t0
                    first(ordered)==tfirst || pushfirst!(ordered,tfirst)
                    last(ordered)==tlast || push!(ordered,tlast)
                    # Flatten the collapsed trace: a straight lin2d row keeps
                    # just its endpoint representatives; a curved trace
                    # subdivides until the polyline follows the pcurve.
                    seq=Float64[]
                    function _pole_row_flat(pa,pb,depth)
                        pm=(pa+pb)/2
                        if depth<10
                            ua,va=_occ_pcurve_d0(pc,pa)
                            ub,vb=_occ_pcurve_d0(pc,pb)
                            um,vm=_occ_pcurve_d0(pc,pm)
                            if hypot(um-(ua+ub)/2,vm-(va+vb)/2)>uvtol
                                _pole_row_flat(pa,pm,depth+1)
                                _pole_row_flat(pm,pb,depth+1)
                                return nothing
                            end
                        end
                        push!(seq,pa)
                        return nothing
                    end
                    for k in 2:length(ordered)
                        _pole_row_flat(ordered[k-1],ordered[k],0)
                    end
                    push!(seq,last(ordered))
                    for parameter in seq
                        u,v=_occ_pcurve_d0(pc,parameter)
                        # The collapsed row must lift to the pole — a pcurve
                        # that does not is a corrupt degenerate record, not a
                        # meshable fan boundary.
                        lifted=_occ_surface_point(sg,u,v)
                        _b3dist(lifted,pole)<=ptol || throw(ArgumentError(
                            "$caller: Surface[$t] degenerate Curve[$curve] " *
                            "pcurve does not collapse onto its pole vertex"))
                        u_prev=u;v_prev=v
                        # Every sample on the collapsed row is the same 3-D
                        # vertex — the degenerate edge's own Point entity.
                        push!(loop_idx,emit((u,v),pole,(0,Int32(a)),
                            Float64[]))
                    end
                    continue
                end
            end
            for parameter in _surface_curve_parameters(
                    m,forced,curve,signed,caller)
                if parameter==t0
                    p3=m.points[a];owner=(0,Int32(a));param=Float64[]
                elseif parameter==t1
                    p3=m.points[b];owner=(0,Int32(b));param=Float64[]
                else
                    p3=_periodic_curve_point(m,curve,parameter,caller)
                    owner=(1,Int32(curve));param=Float64[parameter]
                end
                u,v=_occ_pcurve_d0(pc,parameter)
                if period>0.0 && u_prev!==nothing
                    u+=period*round((u_prev-u)/period)
                end
                if vperiod>0.0 && v_prev!==nothing
                    v+=vperiod*round((v_prev-v)/vperiod)
                end
                u_prev=u;v_prev=v
                push!(loop_idx,emit((u,v),p3,owner,param))
            end
        end
        nloop=length(loop_idx)
        nloop>=3 || throw(ArgumentError(
            "$caller: Loop[$loop_id] needs at least three points"))
        for k in 1:nloop
            i,j=loop_idx[k],loop_idx[mod1(k+1,nloop)]
            i==j || (xs[i]==xs[j] && ys[i]==ys[j]) || push!(segs,(i,j))
        end
    end
    if isempty(segs) && hasproperty(sg,:natural_bounds)
        _occ_natural_surface_scaffold!(m,t,sg,emit,segs,_mesh1d_options,caller)
    end
    isempty(segs) && throw(ArgumentError(
        "$caller: Surface[$t] has an empty parametric boundary"))
    # Interior sampling: a boundary-only CDT of a sparse uv domain produces
    # chords between distant angles that dive deep into the solid (most
    # visible when the two rims of a lofted/cylindrical band carry different
    # node counts).  Seed a uv lattice at the boundary's 3-D target spacing
    # mapped through the local patch metric so lifted triangles stay local.
    umin=minimum(xs);umax=maximum(xs);vmin=minimum(ys);vmax=maximum(ys)
    uspan=umax-umin;vspan=vmax-vmin
    if raw_preimage && (period>0 || vperiod>0) && uspan>0 && vspan>0 &&
            length(unique(lift))<length(lift)
        # A periodic chart needs a topological interior scaffold even before
        # sizing adaptation: with only seam/pole rows, all corners can lift
        # onto one meridian or one vertex. These fixed interior stations make
        # the initial cover a genuine surface; the local producer determines
        # the final density with its own edge operations.
        for fu in (.25,.5,.75),fv in (.25,.5,.75)
            u=umin+fu*uspan;v=vmin+fv*vspan
            # The analytic support rectangle may contain trimmed-out regions
            # and holes. Seed only strictly inside the actual wire domain;
            # a new vertex on a lower Curve would need that Curve's UID.
            inside=false;on_boundary=false
            for (i,j) in segs
                a=(xs[i],ys[i]);b=(xs[j],ys[j])
                if orient2(a,b,(u,v))==0 &&
                        min(a[1],b[1])<=u<=max(a[1],b[1]) &&
                        min(a[2],b[2])<=v<=max(a[2],b[2])
                    on_boundary=true;break
                end
                if (a[2]>v)!=(b[2]>v) &&
                        u<a[1]+(v-a[2])*(b[1]-a[1])/(b[2]-a[2])
                    inside=!inside
                end
            end
            inside && !on_boundary || continue
            emit((u,v),_occ_surface_point(sg,u,v),(2,Int32(t)),[u,v])
        end
    end
    # Size-driven fill (`sized_algorithm` 5 Delaunay / 6 Frontal-Delaunay):
    # the boundary-only CDT is refined in the parameter plane under the
    # patch metric and the resolved background size, the way upstream
    # `meshGFace` fills an OCC face. A sheet the kernel cannot refine falls
    # back to the fixed lattice below instead of failing the Surface.
    sized=nothing
    if !initial_only && !raw_preimage && sized_algorithm in (5,6) &&
            uspan>0.0 && vspan>0.0
        sized=_occ_curved_surface_sized_fill(m,t,sg,xs,ys,segs,lift,
            _mesh1d_options,size_field,sized_algorithm,caller)
    end
    # Upstream `ALGO_2D_INITIAL_ONLY` stops at the recovered 1-D boundary
    # mesh, so initial-only suppresses the size-based interior lattice.
    if sized===nothing && !initial_only && uspan>0.0 && vspan>0.0
        # Direction-aware targets: a swept band's boundary mixes long
        # v-direction seams with short u-direction rim chords, so a single
        # mean spacing starves the short direction of lattice columns and
        # the CDT bridges whole profile arcs — the lifted triangles then fold
        # through the sweep (a self-intersecting patch).  Classify each
        # boundary edge by its dominant uv direction and target each lattice
        # direction at its own rim spacing.
        h3u=0.0;nu_e=0;h3v=0.0;nv_e=0
        for (i,j) in segs
            a=lift[i];b=lift[j]
            l3=sqrt((b[1]-a[1])^2+(b[2]-a[2])^2+(b[3]-a[3])^2)
            if abs(xs[j]-xs[i])>=abs(ys[j]-ys[i])
                h3u+=l3;nu_e+=1
            else
                h3v+=l3;nv_e+=1
            end
        end
        h3=(h3u+h3v)/max(nu_e+nv_e,1)
        # A direction whose ONLY boundary edges collapse to zero 3-D length —
        # a sphere's pole rows lift to a single apex vertex — has no rim
        # spacing of its own; fall back to the global mean rather than
        # seeding at a zero (Inf uv) step.
        h3u=nu_e>0 && h3u>0.0 ? h3u/nu_e : h3
        h3v=nv_e>0 && h3v>0.0 ? h3v/nv_e : h3
        # The metric of a swept/lofted patch varies across the domain
        # (a pipe's inner bend, a cone's apex); take the densest of a few
        # stations so no region is seeded coarser than its own curvature.
        su=0.0;sv=0.0
        for fu in (0.25,0.5,0.75), fv in (0.25,0.5,0.75)
            _,du_c,dv_c=_occ_surface_d1(sg,umin+fu*uspan,vmin+fv*vspan)
            su=max(su,sqrt(_b3dot(du_c,du_c)))
            sv=max(sv,sqrt(_b3dot(dv_c,dv_c)))
        end
        du_t=h3u/max(su,1e-12);dv_t=h3v/max(sv,1e-12)
        # Skip seeding in a direction whose uv step is not a positive finite
        # length (a singular metric, or a fully collapsed boundary) — an
        # empty lattice degrades to boundary-only CDT, never a hard error.
        nu=du_t>0.0 && isfinite(uspan/du_t) ?
            clamp(floor(Int,uspan/du_t)-1,0,64) : 0
        nv=dv_t>0.0 && isfinite(vspan/dv_t) ?
            clamp(floor(Int,vspan/dv_t)-1,0,64) : 0
        # Degrade proportionally under the seed cap rather than dropping the
        # lattice wholesale — an empty interior is exactly what seeds prevent.
        while nu>1 && nv>1 && nu*nv>4096
            nu>=nv ? (nu=(nu+1)÷2) : (nv=(nv+1)÷2)
        end
        if nu>0 && nv>0 && nu*nv<=4096
            du=uspan/(nu+1);dv=vspan/(nv+1)
            tol2=(0.35*min(du,dv))^2
            for i in 1:nu,j in 1:nv
                u=umin+i*du;v=vmin+j*dv
                # skip lattice points that would create slivers against the
                # boundary discretization
                near=false
                for k in eachindex(xs)
                    (xs[k]-u)^2+(ys[k]-v)^2<tol2 && (near=true;break)
                end
                near && continue
                p3=_occ_surface_point(sg,u,v)
                emit((u,v),p3,(2,Int32(t)),[u,v])
            end
        end
    end
    if sized===nothing
        T=constrained_delaunay(xs,ys,segs)
        interior=classify_interior(T)
    else
        T,interior=sized
    end
    mesh=to_mesh(T;interior)
    # Lift: boundary vertices keep the canonical 3-D they share with the
    # neighbouring faces' curve nodes; interior vertices evaluate the
    # analytic patch.
    canonical=Dict{NTuple{2,Float64},NTuple{3,Float64}}()
    for k in eachindex(lift)
        canonical[(xs[k],ys[k])]=lift[k]
    end
    uvcoords=mesh.coords
    coords=Matrix{Float64}(undef,3,nnodes(mesh))
    face_owned=falses(nnodes(mesh))
    for k in 1:nnodes(mesh)
        u=uvcoords[1,k];v=uvcoords[2,k]
        p3=get(canonical,(u,v),nothing)
        p3===nothing && (face_owned[k]=true;p3=_occ_surface_point(sg,u,v))
        coords[1,k]=p3[1];coords[2,k]=p3[2];coords[3,k]=p3[3]
    end
    # Upstream `meshGFace` ends Delaunay/Frontal with `Mesh.Smoothing`
    # Laplacian passes on the face-owned vertices.
    if sized!==nothing
        constrained=Set{NTuple{2,NTuple{2,Float64}}}()
        for (i,j) in segs
            push!(constrained,((xs[i],ys[i]),(xs[j],ys[j])))
        end
        _occ_curved_surface_fan_flips!(uvcoords,mesh.tris,coords,face_owned,sg,
            constrained)
        _occ_curved_surface_smooth!(uvcoords,mesh.tris,coords,
            face_owned,sg,m.meshing.native_smoothing)
    end
    # Degenerate-face collapse: the two uv boundary representatives of a pole
    # or apex (the degenerate edge's endpoints at u=0 and u=a) lift to the same
    # 3-D vertex, so a uv triangle touching both collapses to an edge. Weld
    # bitwise-identical lifted nodes and drop collapsed cells — each surviving
    # edge still pairs the same two neighbours, so incidence is preserved.
    welded=Dict{NTuple{3,Float64},Int32}()
    remap=Vector{Int32}(undef,nnodes(mesh))
    kept=NTuple{3,Float64}[]
    kept_uv=NTuple{2,Float64}[]
    for k in 1:nnodes(mesh)
        p3=(coords[1,k],coords[2,k],coords[3,k])
        remap[k]=get!(welded,p3) do
            push!(kept,p3)
            push!(kept_uv,(uvcoords[1,k],uvcoords[2,k]))
            return Int32(length(kept))
        end
    end
    # Periodic-seam repair: on a closed-section face the seam appears as two uv
    # boundary columns whose nodes weld pairwise in 3-D. An interior uv edge
    # (seamL_i, X) and its twin (seamR_i, X) then weld to the same 3-D edge and
    # would carry four incident triangles. Whenever a welded edge collects more
    # than two incident uv triangles, subdivide surplus interior preimage edges
    # at their uv midpoint; the split halves weld uniquely, so every repair
    # strictly reduces the over-use count and cannot create a new collision.
    uxs=[uvcoords[1,k] for k in 1:nnodes(mesh)]
    uys=[uvcoords[2,k] for k in 1:nnodes(mesh)]
    # Preimage provenance parallel to uxs/uys: emitted vertices carry their
    # recorded owner/parameter; CDT Steiner vertices are face-owned with
    # their uv as the parametrization.
    pre_owner=Vector{Tuple{Int,Int32}}(undef,length(uxs))
    pre_param=NodeParameterColumn(undef,length(uxs))
    for k in eachindex(uxs)
        meta=get(vertex_meta,(uxs[k],uys[k]),nothing)
        if meta===nothing
            pre_owner[k]=(2,Int32(t));pre_param[k]=[uxs[k],uys[k]]
        else
            pre_owner[k]=meta[1];pre_param[k]=meta[2]
        end
    end
    tris_uv=NTuple{3,Int32}[(mesh.tris[1,c],mesh.tris[2,c],mesh.tris[3,c])
                            for c in axes(mesh.tris,2)]
    if raw_preimage
        # The adaptive producer operates on the original planar cover. The
        # repair below constructs a welded scalar tessellation and may move
        # fan preimages between sheets; that result is not a UV triangulation.
        # Preserve actual boundary coordinates and provenance until the
        # adaptive producer performs its own final quotient and certificates.
        world=NTuple{3,Float64}[Tuple(coords[:,k]) for k in axes(coords,2)]
        if hasproperty(sg,:natural_bounds)
            tris_uv=_occ_natural_surface_cover!(sg,uxs,uys,world,tris_uv,
                pre_owner,pre_param,t,caller)
        end
        unwrapped=(u=uxs,v=uys,cells=tris_uv,owners=pre_owner,params=pre_param,
            world=world,
            period=period)
        return nothing,nothing,nothing,unwrapped
    end
    cells=NTuple{3,Int32}[]
    seen_cells=Set{NTuple{3,Int32}}()
    for _ in 1:(8*length(tris_uv)+8)
        # uv edge incidence (true triangulation degrees) and welded-edge
        # incidence over surviving, deduplicated cells.
        uvcnt=Dict{NTuple{2,Int32},Int}()
        for (a,b,c) in tris_uv, (x,y) in ((a,b),(b,c),(c,a))
            uvk=x<y ? (x,y) : (y,x)
            uvcnt[uvk]=get(uvcnt,uvk,0)+1
        end
        einc=Dict{NTuple{2,Int32},Int}()
        preim=Dict{NTuple{2,Int32},Vector{NTuple{2,Int32}}}()
        empty!(cells);empty!(seen_cells)
        for (a,b,c) in tris_uv
            wa,wb,wc=remap[a],remap[b],remap[c]
            (wa==wb || wb==wc || wc==wa) && continue
            tri=(wa,wb,wc)
            key=tuple(sort!(Int[tri[1],tri[2],tri[3]])...)
            key in seen_cells && continue
            push!(seen_cells,key);push!(cells,tri)
            for (x,y) in ((a,b),(b,c),(c,a))
                wx,wy=remap[x],remap[y]
                wx==wy && continue
                we=wx<wy ? (wx,wy) : (wy,wx)
                einc[we]=get(einc,we,0)+1
                uvk=x<y ? (x,y) : (y,x)
                lst=get!(preim,we,NTuple{2,Int32}[])
                uvk in lst || push!(lst,uvk)
            end
        end
        bad_e=nothing
        for (e,c) in einc
            c>2 && (bad_e===nothing || e<bad_e) && (bad_e=e)
        end
        bad_e===nothing && break
        cands=[e for e in preim[bad_e] if get(uvcnt,e,0)==2]
        isempty(cands) && throw(ArgumentError(
            "$caller: Surface[$t] weld repair found no interior edge to split"))
        (a,b)=minimum(cands)
        mu=(uxs[a]+uxs[b])/2; mv=(uys[a]+uys[b])/2
        p3=_occ_surface_point(sg,mu,mv)
        push!(uxs,mu);push!(uys,mv)
        push!(pre_owner,(2,Int32(t)));push!(pre_param,[mu,mv])
        push!(remap,get!(welded,p3) do
            push!(kept,p3);push!(kept_uv,(mu,mv))
            return Int32(length(kept))
        end)
        mn=Int32(length(uxs))
        split=NTuple{3,Int32}[]
        for (x,y,z) in tris_uv
            if x==a && y==b
                push!(split,(a,mn,z),(mn,b,z))
            elseif x==b && y==a
                push!(split,(b,mn,z),(mn,a,z))
            elseif y==a && z==b
                push!(split,(a,mn,x),(mn,b,x))
            elseif y==b && z==a
                push!(split,(b,mn,x),(mn,a,x))
            elseif z==a && x==b
                push!(split,(a,mn,y),(mn,b,y))
            elseif z==b && x==a
                push!(split,(b,mn,y),(mn,a,y))
            else
                push!(split,(x,y,z))
            end
        end
        tris_uv=split
    end
    # Vertex-link repair: on a closed-section face the two uv seam columns
    # weld onto the same 3-D nodes, but CDT chords that reach both columns
    # asymmetrically can leave a welded vertex with a disconnected triangle
    # link (a pinch — two fans meeting only at the vertex).  Rebuild the
    # vertex's whole star on one covering sheet — shifting each incident
    # preimage's neighbourhood back by the domain's u period — so the star
    # becomes a single polygon that a fresh CDT fans around the vertex.
    umin_r=minimum(uxs);umax_r=maximum(uxs);P_r=umax_r-umin_r
    if P_r>0.0
        for _ in 1:16
            empty!(cells);empty!(seen_cells)
            for (a,b,c) in tris_uv
                wa,wb,wc=remap[a],remap[b],remap[c]
                (wa==wb || wb==wc || wc==wa) && continue
                tri=(wa,wb,wc)
                key=tuple(sort!(Int[tri[1],tri[2],tri[3]])...)
                key in seen_cells && continue
                push!(seen_cells,key);push!(cells,tri)
            end
            pre_of=Dict{Int32,Vector{Int32}}()
            for (i,r) in enumerate(remap)
                push!(get!(pre_of,r,Int32[]),Int32(i))
            end
            badw=Int32(0)
            for (a,b,c) in cells, w in (a,b,c)
                pre=get(pre_of,w,nothing)
                (pre===nothing || length(pre)<2) && continue
                lk=Dict{Int32,Vector{Int32}}()
                for (x,y,z) in cells
                    p1,p2=x==w ? (y,z) : y==w ? (z,x) :
                          z==w ? (x,y) : continue
                    push!(get!(lk,p1,Int32[]),p2)
                    push!(get!(lk,p2,Int32[]),p1)
                end
                seen_v=Set{Int32}();ncomp=0
                for s in keys(lk)
                    s in seen_v && continue
                    ncomp+=1;stack=Int32[s]
                    while !isempty(stack)
                        z=pop!(stack);z in seen_v && continue
                        push!(seen_v,z)
                        for q2 in lk[z]
                            q2 in seen_v || push!(stack,q2)
                        end
                    end
                end
                ncomp>1 && (badw=w;break)
            end
            badw==0 && break
            pre=pre_of[badw]
            qmin=pre[argmin([uxs[q] for q in pre])]
            up=uxs[qmin];wv=uys[qmin]
            # Every incident cell contains the welded vertex, so its union on
            # the covering sheet is star-shaped about w: shifting each cell so
            # that its badw preimage lands at (up,wv) places every neighbour
            # at a unique position — including the two seam preimages of a
            # welded neighbour, which coincide there.  The star polygon is
            # then the neighbours in angular order around w.
            inc=Set{Int}()
            npmap=Dict{NTuple{2,Float64},Int32}()
            for (ci,(a,b,c)) in enumerate(tris_uv)
                np=(remap[a]==badw)+(remap[b]==badw)+(remap[c]==badw)
                np==1 || continue
                q=remap[a]==badw ? a : remap[b]==badw ? b : c
                d=up-uxs[q]
                push!(inc,ci)
                for v in (a,b,c)
                    v==q && continue
                    pu=uxs[v]+d
                    pos=(pu==0.0 ? 0.0 : pu, uys[v]==0.0 ? 0.0 : uys[v])
                    old=get(npmap,pos,Int32(0))
                    if old==0
                        npmap[pos]=v
                    elseif pu>up
                        # right of w: keep the umin-side preimage
                        uxs[v]<uxs[old] && (npmap[pos]=v)
                    elseif pu<up
                        # left of w: keep the umax-side preimage
                        uxs[v]>uxs[old] && (npmap[pos]=v)
                    end
                end
            end
            length(npmap)>=3 || break
            order=sort!(collect(keys(npmap));
                        by=p->atan(p[2]-wv,p[1]-up))
            # A welded neighbour may occupy several covering positions (one
            # per sheet): the cylinder link visits it once, so pick one
            # representative position per welded vertex — the nearest to w —
            # for the fan; the skipped copies form rim "ears" that are
            # retriangulated separately without w.
            chosen=Dict{Int32,NTuple{2,Float64}}()
            for p in order
                W=remap[npmap[p]]
                old=get(chosen,W,nothing)
                if old===nothing ||
                        (p[1]-up)^2+(p[2]-wv)^2 <
                        (old[1]-up)^2+(old[2]-wv)^2
                    chosen[W]=p
                end
            end
            repset=Set(values(chosen))
            fan=NTuple{2,Float64}[p for p in order if p in repset]
            length(fan)>=3 || break
            newt=NTuple{3,Int32}[]
            # fan triangles around w over the representative positions
            fi=indexin(fan,order)
            for k in eachindex(fan)
                a=npmap[fan[k]]
                b=npmap[fan[mod1(k+1,length(fan))]]
                push!(newt,(qmin,a,b))
            end
            # ears: runs of skipped positions between consecutive fan verts
            for (k,ia) in enumerate(fi)
                ib=fi[mod1(k+1,length(fi))]
                skips=Int[]
                j=ia
                while true
                    j=mod1(j+1,length(order))
                    j==ib && break
                    push!(skips,j)
                end
                isempty(skips) && continue
                epoly=NTuple{2,Float64}[fan[k]]
                append!(epoly,(order[j] for j in skips))
                push!(epoly,fan[mod1(k+1,length(fan))])
                exs=Float64[p[1] for p in epoly]
                eys=Float64[p[2] for p in epoly]
                en=length(epoly)
                esegs=Tuple{Int,Int}[(i,mod1(i+1,en)) for i in 1:en]
                T3=constrained_delaunay(exs,eys,esegs)
                interior3=classify_interior(T3)
                em=to_mesh(T3;interior=interior3)
                for c in axes(em.tris,2)
                    vs=Int32[]
                    ok=true
                    for r in (em.tris[1,c],em.tris[2,c],em.tris[3,c])
                        pos=(em.coords[1,r]==0.0 ? 0.0 : em.coords[1,r],
                             em.coords[2,r]==0.0 ? 0.0 : em.coords[2,r])
                        vi=get(npmap,pos,Int32(0))
                        if vi==0
                            # CDT Steiner point in the ear
                            ub=umin_r+mod(pos[1]-umin_r,P_r)
                            ub>=umax_r && (ub=umin_r)
                            p3=_occ_surface_point(sg,ub,pos[2])
                            push!(uxs,ub);push!(uys,pos[2])
                            push!(pre_owner,(2,Int32(t)))
                            push!(pre_param,[ub,pos[2]])
                            push!(remap,get!(welded,p3) do
                                push!(kept,p3);push!(kept_uv,(ub,pos[2]))
                                return Int32(length(kept))
                            end)
                            vi=Int32(length(uxs))
                            npmap[pos]=vi
                        end
                        push!(vs,vi)
                    end
                    ok && push!(newt,(vs[1],vs[2],vs[3]))
                end
            end
            isempty(newt) && break
            tris_uv=NTuple{3,Int32}[
                t for (i,t) in enumerate(tris_uv) if !(i in inc)]
            append!(tris_uv,newt)
        end
    end
    if sized!==nothing && _sized_strict
        _occ_weld_boundary_consistent(cells,remap,uxs,uys,xs,ys,segs) ||
            throw(ArgumentError("$caller: Surface[$t] sized parametric " *
                "fill does not close on its boundary"))
    end
    post=Dict{NTuple{2,Int32},Int}()
    for tri in cells, (x,y) in ((tri[1],tri[2]),(tri[2],tri[3]),(tri[3],tri[1]))
        we=x<y ? (x,y) : (y,x)
        post[we]=get(post,we,0)+1
    end
    for (we,c) in post
        c<=2 || throw(ArgumentError(
            "$caller: Surface[$t] seam weld did not converge to a manifold mesh"))
    end
    # Resolve each welded node's ownership from its preimages: the
    # lowest-dimensional owner wins (a Point beats a Curve beats the face),
    # matching the precedence `model_to_mixed` applies on planar faces, and
    # ties keep the first preimage — deterministic by emit order. The stored
    # parameter follows the winning preimage, so a curve-owned boundary
    # vertex keeps its curve parameter and a face-owned vertex keeps a uv.
    kept_owner=Vector{Tuple{Int,Int32}}(undef,length(kept))
    kept_param=NodeParameterColumn(undef,length(kept))
    # The preimage each kept row takes its parameter from: the seam fold
    # below rewrites that preimage's parameter too.
    kept_source=zeros(Int,length(kept))
    resolved=falses(length(kept))
    for (k,r) in enumerate(remap)
        owner=pre_owner[k]
        (!resolved[r] || owner[1]<kept_owner[r][1]) || continue
        resolved[r]=true;kept_owner[r]=owner;kept_param[r]=pre_param[k];kept_source[r]=k
    end
    # Periodic faces unwrap u across the domain seam while traversing the
    # wire; fold stored surface parameters back into the analytic interval so
    # `model_parametrization`/`model_value` round-trip on the native bounds.
    if period>0.0
        ulo=_occ_surface_bounds(sg)[1][1]
        for r in eachindex(kept_param)
            kept_owner[r][1]==2 || continue
            p=kept_param[r]
            p===nothing && continue
            folded=Elements._node_parameter(Base.setindex(p.values,ulo+mod(p[1]-ulo,period),1),length(p))
            kept_param[r]=folded
            pre_param[kept_source[r]]=folded
        end
    end
    coords=Matrix{Float64}(undef,3,length(kept))
    for k in eachindex(kept)
        coords[1,k]=kept[k][1];coords[2,k]=kept[k][2];coords[3,k]=kept[k][3]
    end
    tris=Matrix{Int32}(undef,3,length(cells))
    for k in eachindex(cells)
        tris[1,k]=cells[k][1];tris[2,k]=cells[k][2];tris[3,k]=cells[k][3]
    end
    mesh=Mesh(coords;tris=tris)
    isempty(cells) && throw(ArgumentError(
        "$caller: Surface[$t] parametric triangulation collapsed entirely"))
    # The unwrapped (u,v) triangulation behind the welded product: the
    # algorithm-7 metric producer refines this preimage representation —
    # seam columns and collapsed degenerate rows stay distinct parametric
    # vertices sharing world positions — so its certified local operations
    # run on an ordinary manifold disk before the same weld folds the
    # refined sheet back onto the closed surface. `world` carries the
    # canonical lifted position per row (`kept[remap]`, so boundary rows
    # keep the curve product's bitwise coordinates and every row of a weld
    # class shares one position); `owners`/`params` are the per-row
    # provenance `pre_owner`/`pre_param`; `cells` index the unwrapped rows.
    unwrapped=(u=uxs,v=uys,cells=tris_uv,owners=pre_owner,params=pre_param,
        world=NTuple{3,Float64}[kept[remap[k]] for k in eachindex(uxs)],
        period=period)
    # The uv-CCW winding lifts to either side of the face depending on the
    # parametrization's handedness; align the patch with the face's
    # geometric normal like a planar patch follows its `axis`.
    # Decide on a cell whose three welded nodes each have a single parametric
    # preimage: a seam or pole node keeps only its first representative in
    # `kept_uv`, so a cell touching one would average parameters from both
    # sheets and read the normal at an unrelated point of the face.
    preimages=zeros(Int32,length(kept))
    for r in remap
        preimages[r]+=Int32(1)
    end
    decision=1
    for c in axes(mesh.tris,2)
        if preimages[mesh.tris[1,c]]==1 && preimages[mesh.tris[2,c]]==1 &&
                preimages[mesh.tris[3,c]]==1
            decision=c
            break
        end
    end
    cell=mesh.tris[:,decision]
    um=(kept_uv[cell[1]][1]+kept_uv[cell[2]][1]+kept_uv[cell[3]][1])/3
    vm=(kept_uv[cell[1]][2]+kept_uv[cell[2]][2]+kept_uv[cell[3]][2])/3
    nn=_brep_surface_normal(sg,um,vm)
    pa=coords[:,cell[1]];pb=coords[:,cell[2]];pc_=coords[:,cell[3]]
    n3=_b3cross(_b3(pb,pa),_b3(pc_,pa))
    if _b3dot(n3,nn)<0
        flipped=Matrix{Int32}(undef,3,size(mesh.tris,2))
        flipped[1,:].=mesh.tris[1,:]
        flipped[2,:].=mesh.tris[3,:]
        flipped[3,:].=mesh.tris[2,:]
        mesh=Mesh(coords;tris=flipped)
    end
    return mesh,kept_owner,kept_param,unwrapped
end

# The lifted tessellation alone — the volume-PLC consumer classifies boundary
# vertices geometrically and does not need per-node provenance.
function _model_occ_curved_surface_mesh(m::GeoModel,t::Int,
                                        caller::AbstractString;kwargs...)
    mesh,_,_,_=_model_occ_curved_surface_mesh_tracked(m,t,caller;kwargs...)
    return mesh
end

# Wrap the lifted (u,v) tessellation in the native producer's identity record,
# the same contract `_gmsh_native_surface_export` emits so `generate(2)`
# classifies the patch like any other surface product: boundary vertices that
# coincide bitwise with an actual Point/Curve product node keep that node's
# UID (retained), every other vertex allocates above the consumed high-water
# mark, and each node carries its owner plus parametric coordinates — the
# curve parameter on boundary edges and the face's own (u,v) inside.
function _occ_curved_surface_production(m::GeoModel,t::Int,mesh::Mesh,
                                        owners::Vector{Tuple{Int,Int32}},
                                        params,input,limit,caller::AbstractString)
    tags=Vector{UInt64}(undef,nnodes(mesh))
    retained=falses(nnodes(mesh))
    lookup=Dict{Tuple{Int,Int32,NTuple{3,Float64}},UInt64}()
    source=input===nothing ? nothing : input.mesh
    if source!==nothing && source.entity_data!==nothing
        data=source.entity_data
        for row in 1:nnodes(source)
            entity=data.node_entities[row]
            key=(entity[1],entity[2],
                 (source.coords[1,row],source.coords[2,row],
                  source.coords[3,row]))
            haskey(lookup,key) || (lookup[key]=data.external_node_tags[row])
        end
    end
    next=UInt64(limit)
    for k in 1:nnodes(mesh)
        owner=owners[k]
        point=(mesh.coords[1,k],mesh.coords[2,k],mesh.coords[3,k])
        tag=get(lookup,(owner[1],owner[2],point),UInt64(0))
        if tag!=0
            tags[k]=tag;retained[k]=true
        else
            next+=UInt64(1)
            iszero(next) && throw(ArgumentError(
                "$caller: Surface[$t] vertex births exhaust UInt64 labels"))
            tags[k]=next
        end
    end
    return _ModelSurfaceProduction(mesh,tags,owners,params,retained,next)
end

# Axis-aligned bounds of a materialized Boolean result from its own trimmed
# faces: every boundary edge sampled, plus the points of each curved face
# inside its trim — a sphere's six axis extremes exactly, other carriers on a
# parameter grid. Gmsh boxes such a volume from OpenCASCADE's triangulation
# when `Geometry.OCCBoundsUseStl` is set (t18 selects pieces by it); the
# untrimmed carrier boxes are far looser and the operand-snapshot Boolean
# refuses coplanar contact.
# The bounds are a pure function of the extracted shell (its points, edge
# curves and trimmed faces), which is cheap to extract and to compare; the
# sampling below is not. A shell seen before -- the same Volume in the next
# generate's working copy -- reuses its box, bit for bit; any change to the
# geometry it reads gives a different shell and a fresh computation.
# The key compares the shell by value (`ModelStructuralKey.jl`): its fitted
# pcurves hold closures, which `isequal` compares by identity, so a shell and
# its copy were never equal and the memo never hit for such a Volume.
# Each key is a deep copy of its shell (about 40 KB on the coax bend, 180 KB
# for a sphere piece, more for a shell with many fitted faces). The memo
# outlives models, so it is bounded by bytes as well as by count. Shells seen
# while the package image is generated stay out of it: the image would carry
# them into every session.
const _BREP_BOUNDS_MEMO=Dict{_StructuralKey,NTuple{6,Float64}}()
const _BREP_BOUNDS_MEMO_BYTES=Ref(0)
const _BREP_BOUNDS_MEMO_BUDGET=32*2^20
const _BREP_BOUNDS_LOCK=ReentrantLock()

function _brep_shell_bounds(m::GeoModel,tag::Int,caller)
    S=_brep_extract(m,tag,caller)
    key=_StructuralKey(S)
    hit=lock(()->get(_BREP_BOUNDS_MEMO,key,nothing),_BREP_BOUNDS_LOCK)
    hit===nothing || return hit
    bounds=_brep_shell_bounds(S)
    copied=deepcopy(S)
    bytes=Base.summarysize(copied)
    bytes<=_BREP_BOUNDS_MEMO_BUDGET || return bounds
    # the precompile workload runs this store too, into a table of its own
    memo=Base.generating_output() ? Dict{_StructuralKey,NTuple{6,Float64}}() :
        _BREP_BOUNDS_MEMO
    lock(_BREP_BOUNDS_LOCK) do
        if memo===_BREP_BOUNDS_MEMO && (length(memo)>=64 ||
                _BREP_BOUNDS_MEMO_BYTES[]+bytes>_BREP_BOUNDS_MEMO_BUDGET)
            empty!(memo)
            _BREP_BOUNDS_MEMO_BYTES[]=0
        end
        memo[_StructuralKey(copied,key.hash)]=bounds
        memo===_BREP_BOUNDS_MEMO && (_BREP_BOUNDS_MEMO_BYTES[]+=bytes)
    end
    return bounds
end

function _brep_shell_bounds(S::NamedTuple)
    lo=[Inf,Inf,Inf];hi=[-Inf,-Inf,-Inf]
    add(p)=for k in 1:3
        lo[k]=min(lo[k],p[k]);hi[k]=max(hi[k],p[k])
    end
    for p in S.pts
        add(p)
    end
    for e in S.edges
        e.curve.kind===:degenerate && continue
        n=e.curve.kind===:line ? 1 : 256
        for k in 0:n
            add(_brep_curve_eval(e.curve,e.t0+(e.t1-e.t0)*k/n))
        end
        if e.curve.kind===:circle
            # a circle's axis extremes, exactly, where its arc reaches them
            c=e.curve;a,b=minmax(e.t0,e.t1)
            for k in 1:3, θ0 in (atan(c.y[k],c.x[k]),atan(c.y[k],c.x[k])+π)
                θ=a+mod(θ0-a,2π)
                θ<=b && add(_brep_curve_eval(c,θ))
            end
        end
    end
    tol=_BREP_TOL
    for f in S.faces
        sg=f.sg
        sg.occ===:plane && continue
        # strictly inside: an extreme on the carrier circle of a boundary
        # edge but beyond its arc reads inside on the edge itself (the
        # edge samples already cover the extremes the boundary reaches)
        ulo=_brep_face_ubase(S.edges,f);uper=_brep_uperiod(sg)
        function inface(P)
            uv=_brep_wrap_u(_brep_surface_uv(sg,P),ulo,uper)
            # nudged off the point: a ray cast along a boundary arc's own
            # parameter line (an extreme on the equator of a face trimmed
            # there) misreads the point itself
            all(d->_brep_uv_in_face(S.edges,f,(uv[1]+d[1],uv[2]+d[2]),tol),
                ((1e-6,1e-6),(-1e-6,1e-6),(1e-6,-1e-6),(-1e-6,-1e-6)))
        end
        if sg.occ===:sphere
            for k in 1:3, s in (-1.0,1.0)
                P=ntuple(i->sg.center[i]+(i==k ? s*sg.radius : 0.0),3)
                inface(P) && add(P)
            end
            continue
        end
        umin=vmin=Inf;umax=vmax=-Inf
        for wire in f.wires,(eidx,_,pc) in wire
            e=S.edges[eidx]
            for t in _brep_pc_grid(pc,min(e.t0,e.t1),max(e.t0,e.t1);subs=8)
                uv=_brep_pc_eval(pc,t)
                umin=min(umin,uv[1]);umax=max(umax,uv[1])
                vmin=min(vmin,uv[2]);vmax=max(vmax,uv[2])
            end
        end
        isfinite(umin) && isfinite(vmin) || continue
        n=64
        # On an analytic carrier the point is defined off the trim as well:
        # one that `add` would leave the box unchanged by needs no trim
        # test, which is the expensive part (ray crossings against every
        # fitted pcurve) and is true of nearly every grid point once the
        # edge samples are in. The box is the same, bit for bit.
        analytic=sg.occ in (:cylinder,:cone,:torus)
        for i in 0:n, j in 0:n
            uv=(umin+(umax-umin)*i/n,vmin+(vmax-vmin)*j/n)
            if analytic
                P=_brep_surface_eval(sg,uv[1],uv[2])
                all(k->min(lo[k],P[k])===lo[k] && max(hi[k],P[k])===hi[k],1:3) &&
                    continue
                _brep_uv_in_face(S.edges,f,uv,tol) || continue
                add(P)
                continue
            end
            _brep_uv_in_face(S.edges,f,uv,tol) || continue
            add(_brep_surface_eval(sg,uv[1],uv[2]))
        end
    end
    return (lo[1],lo[2],lo[3],hi[1],hi[2],hi[3])
end

# `CurveOnSurface` slots of an emitted face: `fwd` holds the edge's pcurve
# and is always present, `rev` only for a seam used both ways. The emitters
# fill a slot per use, so an edge used only reversed (a sphere's pole edge
# on the piece below it) moves its pcurve to `fwd` — the kernel publication
# does the same (`_model_occ_boolean_pc_entry`), and degenerate-edge
# evaluation reads `fwd`.
_brep_pc_slots(pcdict)=Dict{Int,NamedTuple}(
    c=>(e.fwd===nothing ? (fwd=e.rev,rev=nothing) : e) for (c,e) in pcdict)

# The surface record of a rebuilt face. A piece of a patch that covered its
# whole knot domain (an untrimmed STEP face) is bounded by a section or an
# imprint and is a trimmed face now: the measures integrate its wires, not
# the patch (component8.step cut by a plane kept both halves of a bore face
# at the whole face's area).
function _brep_piece_sg(spec,pcdict)
    sg=merge(spec.sg,(pcurves=_brep_pc_slots(pcdict),))
    # the source face of a rebuilt plane face: its OpenCASCADE frame is the
    # piece's (`_brep_source_frame`)
    sg.occ===:plane && spec.stag>0 && (sg=merge(sg,(src_face=spec.stag,)))
    (hasproperty(sg,:patch) && !get(sg,:trimmed,false)) || return sg
    for w in spec.wires, ar in w
        ar.key isa Tuple && ar.key[1]===:e && continue
        return merge(sg,(trimmed=true,))
    end
    return sg
end

# A rebuilt plane face in its source face's frame. OpenCASCADE keeps the
# source's Geom_Plane (origin, X and Y directions) on every piece, and Gmsh
# meshes a plane face in that parametrization: frag_boxes' x = 0 face of the
# left region is meshed mirrored in z when the piece carries the frame fitted
# to its wire. `g` is the piece's record (pcurves in its own frame), `kg` the
# source's plane record; the pcurves are mapped into `kg`'s uv. `nothing`
# when the planes differ or a conic pcurve would be mirrored by the map.
function _brep_source_frame(g,kg)
    (hasproperty(kg,:center) && hasproperty(kg,:X) && hasproperty(kg,:Y) &&
     hasproperty(kg,:axis)) || return nothing
    _brep_planes_coincident(g,kg) || return nothing
    mp=_brep_plane_map(kg,g)
    mirror=(mp.c1[1]*mp.c2[2]-mp.c1[2]*mp.c2[1])<0
    pcs=Dict{Int,NamedTuple}()
    for (c,e) in g.pcurves
        slot(pc)=begin
            pc===nothing && return nothing
            inner,wrapped=_brep_pc_unneg(pc)
            mapped=if hasproperty(inner,:lin2d)
                o,d=inner.lin2d
                (lin2d=(_brep_map_uv(mp,o),_brep_map_dir(mp,d)),)
            elseif hasproperty(inner,:spl2d)
                knots,p,cps=inner.spl2d
                (spl2d=(knots,p,
                    NTuple{2,Float64}[_brep_map_uv(mp,q) for q in cps]),)
            elseif hasproperty(inner,:circ2d)
                cc,x,r=inner.circ2d
                (circ2d=(_brep_map_uv(mp,cc),_brep_map_dir(mp,x),r),)
            elseif hasproperty(inner,:ellips2d)
                o,x,a,b=inner.ellips2d
                (ellips2d=(_brep_map_uv(mp,o),_brep_map_dir(mp,x),a,b),)
            else
                return :fail
            end
            # A reflection maps a conic traced at s onto the mapped conic
            # traced at -s (an indirect Geom2d axis), so it toggles neg2d; a
            # line or a B-spline maps pointwise.
            xor(wrapped,mirror && !hasproperty(inner,:lin2d) &&
                !hasproperty(inner,:spl2d)) ? (neg2d=(mapped,),) : mapped
        end
        f=slot(e.fwd);r=slot(e.rev)
        (f===:fail || r===:fail) && return nothing
        pcs[c]=(fwd=f,rev=r)
    end
    g=merge(Base.structdiff(g,(src_face=0,)),
            (center=kg.center,X=kg.X,Y=kg.Y,axis=kg.axis,
             reversed=get(kg,:reversed,false),pcurves=pcs))
    # The parameter bounds move with the frame (BRepTools::UVBounds of the
    # piece in the source's plane): a vertex reparametrized by projection
    # onto the face (an internal edge's end) is searched inside them.
    hasproperty(g,:uvb) || return g
    lo,hi=g.uvb
    (all(isfinite,lo) && all(isfinite,hi)) || return g
    umin=vmin=Inf;umax=vmax=-Inf
    for u in (lo[1],hi[1]),v in (lo[2],hi[2])
        q=_brep_map_uv(mp,(u,v))
        umin=min(umin,q[1]);umax=max(umax,q[1])
        vmin=min(vmin,q[2]);vmax=max(vmax,q[2])
    end
    return merge(g,(uvb=([umin,vmin],[umax,vmax]),))
end

# ── result surfaces (any Boolean record) ────────────────────────────────────
#
# `m.boolean_operands` carries either a binary snapshot `(A,B)` or a
# multi-operand record `(meshes, cell)`. A multi piece's boundary mesh
# composes its arrangement cell — `∩ members ∖ ∪ non-members` — from binary
# `mesh_boolean` calls on the operation-time snapshots; a fuse piece takes the
# full fused mesh and lets the component extraction pick its own shells.

# Boundary mesh of one arrangement cell over operand snapshot `meshes`:
# intersect the members, subtract every other operand.
function _boolean_cell_mesh(meshes::AbstractVector,cell::UInt64,caller)
    n=length(meshes)
    members=[i for i in 1:n if (cell & _brep_bit(i))!=0]
    isempty(members) && throw(ErrorException(
        "$caller: Boolean result cell has no member operands"))
    acc=_boolean_snapshot_mesh(meshes[members[1]],caller)
    for i in members[2:end]
        acc=mesh_boolean(acc,_boolean_snapshot_mesh(meshes[i],caller),
                         :intersection)
    end
    for i in 1:n
        (cell & _brep_bit(i))==0 || continue
        acc=mesh_boolean(acc,_boolean_snapshot_mesh(meshes[i],caller),
                         :difference)
    end
    return acc
end

# The result surface of any Boolean record: the binary snapshot path, or the
# per-piece composition for multi-operand results. Multi-component fuse
# pieces extract their own connected components via `boolean_components`.
function _boolean_result_surface(m::GeoModel,t::Int,
                                 caller::AbstractString)
    spec=m.booleans[t]
    if get(spec,:swept_tube,false)
        # A subsequent operation needs a snapshot of the sewn boundary.
        # Intersecting independently faceted cylinders and spheres loses
        # the tangency data even if their analytic radii agree.
        return _model_explicit_volume_geometry(m,t,caller).surface
    end
    rec=m.boolean_operands[t]
    surface=if rec isa Tuple{Mesh,Mesh}
        mesh_boolean(rec[1],rec[2],spec.op)
    else
        if rec.cell===nothing
            # a fuse piece's boundary is the union of ITS member operands —
            # tangent contact contributes no volume, so a single-member
            # piece's boundary is that operand's own (closed, manifold)
            # surface; fusing every operand would weld coincident rims into
            # a non-manifold surface that cannot be certified or split back
            members=hasproperty(rec,:members) ? rec.members :
                foldl((a,i)->a|_brep_bit(i),1:length(rec.meshes);init=UInt64(0))
            acc=nothing
            for i in 1:length(rec.meshes)
                (members & _brep_bit(i))==0 && continue
                snap=_boolean_snapshot_mesh(rec.meshes[i],caller)
                acc===nothing && (acc=snap;continue)
                acc=mesh_boolean(acc,snap,:union)
            end
            acc
        else
            _boolean_cell_mesh(rec.meshes,rec.cell,caller)
        end
    end
    haskey(m.boolean_components,t) || return surface
    return _boolean_component_surface(m,t,surface,caller)
end
