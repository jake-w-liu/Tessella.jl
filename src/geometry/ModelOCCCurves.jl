# Standalone OCC curve geometry owns copied poles. The pending shape registry
# retains endpoint shape identities independently of this evaluator's controls.
struct _ModelOCCNURBSCurve
    family::Symbol
    curve::NURBS.NURBSCurve
    nets::NTuple{3,Union{Nothing,Vector{NTuple{4,Float64}}}}
end

_model_occ_native_curve_type(geometry)=nothing
# a B-spline record (STEP/BREP import, `addBSpline`, a NURBS conversion):
# Gmsh's OCCEdge reports GeomAbs_BSplineCurve / GeomAbs_BezierCurve
_model_occ_native_curve_type(g::_ModelOCCNURBSCurve)=
    g.family===:bezier ? "Bezier" : "BSpline"

function _model_occ_curve_derivative_net(net,degree,knots)
    degree==0 && return nothing
    result=Vector{NTuple{4,Float64}}(undef,length(net)-1)
    for index in eachindex(result)
        denominator=knots[index+degree+1]-knots[index+1]
        factor=denominator==0.0 ? 0.0 : degree/denominator
        first,last=net[index],net[index+1]
        result[index]=ntuple(axis->factor*(last[axis]-first[axis]),4)
    end
    return result
end

function _ModelOCCNURBSCurve(family,curve::NURBS.NURBSCurve)
    net=NTuple{4,Float64}[(weight*point[1],weight*point[2],weight*point[3],weight)
                        for (point,weight) in zip(curve.controls,curve.weights)]
    all(point->all(isfinite,point),net) || throw(ArgumentError(
        "OCC Curve: homogeneous controls must be finite"))
    first=_model_occ_curve_derivative_net(net,curve.degree,curve.knots)
    second=curve.degree<2 ? nothing :
        _model_occ_curve_derivative_net(first,curve.degree-1,curve.knots[2:end-1])
    return _ModelOCCNURBSCurve(family,curve,(net,first,second))
end

# The point, or a derivative of `order`, before the division by the weight. The knots of
# a derivative are those of the curve less the ends, so its span starts at the same pole.
_model_occ_curve_span(geometry,u::Float64)=(c=geometry.curve;NURBS._span(c.degree,c.knots,u)-c.degree)
function _model_occ_curve_homogeneous(geometry,order::Int,u::Float64,start::Int=_model_occ_curve_span(geometry,u),
                                      buffer=NURBS._nurbs_work(geometry.curve.degree+1))
    net=geometry.nets[order+1]
    net===nothing && return (0.0,0.0,0.0,0.0)
    degree=geometry.curve.degree-order
    return _model_nurbs_deboor(j->@inbounds(net[start+j]),degree,geometry.curve.knots,start+order,u,buffer)
end

function _model_occ_curve_d2(geometry::_ModelOCCNURBSCurve,parameter)
    u=Float64(parameter);start=_model_occ_curve_span(geometry,u);buffer=NURBS._nurbs_work(geometry.curve.degree+1)
    value=_model_occ_curve_homogeneous(geometry,0,u,start,buffer)
    first=_model_occ_curve_homogeneous(geometry,1,u,start,buffer)
    second=_model_occ_curve_homogeneous(geometry,2,u,start,buffer)
    isfinite(value[4]) && value[4]!=0.0 || throw(ArgumentError(
        "OCC Curve: homogeneous weight must be finite and nonzero"))
    point=ntuple(axis->value[axis]/value[4],3)
    derivative=ntuple(axis->(first[axis]-first[4]*point[axis])/value[4],3)
    second_derivative=ntuple(axis->(second[axis]-second[4]*point[axis]-
        2.0*first[4]*derivative[axis])/value[4],3)
    result=(point,derivative,second_derivative)
    all(vector->all(isfinite,vector),result) || throw(ArgumentError(
        "OCC Curve: evaluated derivatives must be finite"))
    return result
end

# The first of these alone, for many points of a curve.
_model_occ_curve_point(geometry,parameter)=_model_occ_curve_d2(geometry,parameter)[1]
function _model_occ_curve_point(geometry::_ModelOCCNURBSCurve,parameter)
    value=_model_occ_curve_homogeneous(geometry,0,Float64(parameter))
    isfinite(value[4]) && value[4]!=0.0 || throw(ArgumentError(
        "OCC Curve: homogeneous weight must be finite and nonzero"))
    point=(value[1]/value[4],value[2]/value[4],value[3]/value[4])
    all(isfinite,point) || throw(ArgumentError(
        "OCC Curve: evaluated derivatives must be finite"))
    return point
end

function _model_occ_curve_bounds(geometry::_ModelOCCNURBSCurve)
    curve=geometry.curve
    return curve.knots[curve.degree+1],curve.knots[end-curve.degree]
end

# A copied curve's control hull bounds its entire parameter domain, including
# interior extrema that are absent from its topological endpoint Points.
_model_occ_curve_bbox(geometry)=_model_occ_controls_box(geometry.curve.controls)

# OpenCASCADE's BndLib_Add3dCurve, which Gmsh reads: samples of every knot span,
# widened by 1.5 times the largest distance of a middle sample from its chord,
# within the box of the poles. A box of the poles alone gave a model with
# splines a larger size, and so a coarser default mesh, than Gmsh's.
function _model_occ_curve_bbox(geometry::_ModelOCCNURBSCurve)
    curve=geometry.curve;knots=curve.knots;degree=curve.degree
    function point(parameter)
        value=_model_occ_curve_homogeneous(geometry,0,Float64(parameter))
        return (value[1]/value[4],value[2]/value[4],value[3]/value[4])
    end
    start=point(knots[degree+1])
    lower=upper=start;sagitta=0.0
    for span in degree+1:length(knots)-degree-1
        knots[span]<knots[span+1] || continue
        step=(knots[span+1]-knots[span])/(2*degree)
        for part in 1:degree
            middle=point(knots[span]+(2part-1)*step)
            stop=point(part==degree ? knots[span+1] : knots[span]+2part*step)
            sagitta=max(sagitta,sqrt(sum(abs2,(start.+stop)./2 .-middle)))
            lower=min.(lower,middle,stop);upper=max.(upper,middle,stop)
            start=stop
        end
    end
    poles=_model_occ_box_points(curve.controls);margin=1.5sagitta
    return _model_occ_pad_box((
        max(lower[1]-margin,poles[1]),max(lower[2]-margin,poles[2]),max(lower[3]-margin,poles[3]),
        min(upper[1]+margin,poles[4]),min(upper[2]+margin,poles[5]),min(upper[3]+margin,poles[6])))
end

function _model_occ_curve_geometry(family,controls;degree=3,weights=Float64[],
                                   knots=Float64[],multiplicities=Int[],
                                   caller="OCC Curve",periodic=false)
    family in (:bezier,:bspline) || throw(ArgumentError("$caller: unknown curve family"))
    count=length(controls)
    count>=2 || throw(ArgumentError("$caller: at least two controls are required"))
    degree=_whole(degree)
    degree isa Integer && !(degree isa Bool) || throw(ArgumentError(
        "$caller: degree must be an integer"))
    actual_degree=family===:bezier ? count-1 : min(degree<=0 ? 3 : degree,count-1)
    actual_degree<=25 || throw(ArgumentError("$caller: curve degree exceeds 25"))
    expanded=family===:bezier ? vcat(zeros(count),ones(count)) : periodic ?
        _model_occ_periodic_knots(count,actual_degree,knots,multiplicities,caller) :
        _model_nurbs_knots(count,actual_degree,knots,multiplicities,caller,"Curve")
    coefficients=isempty(weights) ? ones(Float64,count) :
        Float64[_finite_scalar(weight,caller,"weight") for weight in weights]
    length(coefficients)==count || throw(ArgumentError("$caller: weight count mismatch"))
    if periodic
        index=mod1.(1:length(expanded)-actual_degree-1,count-1)
        controls,coefficients=controls[index],coefficients[index]
    end
    curve=NURBS.NURBSCurve(actual_degree,expanded,controls,coefficients)
    return _ModelOCCNURBSCurve(family,curve)
end

# The knots of a closed B-spline whose last of `count` controls repeats its
# first: one period, continued on both sides as far as the degree reaches.
function _model_occ_periodic_knots(count,degree,knots,multiplicities,caller)
    values=isempty(knots) ? Float64.(0:count-1) :
        Float64[_finite_scalar(k,caller,"Curve knot") for k in knots]
    mult=Int.(multiplicities)
    isempty(knots) && append!(resize!(mult,min(length(mult),count)),
        ones(Int,max(0,count-length(mult))))
    length(values)==length(mult)>=2 && issorted(values) && allunique(values) ||
        throw(ArgumentError("$caller: Curve knots must be strictly increasing, " *
            "with one multiplicity each"))
    first(mult)==last(mult) || throw(ArgumentError("$caller: the end knots of a " *
        "periodic B-spline must have the same multiplicity"))
    all(m->1<=m<=degree,mult) || throw(ArgumentError(
        "$caller: a periodic knot multiplicity must be between 1 and the degree"))
    sum(mult)-last(mult)==count-1 || throw(ArgumentError(
        "$caller: the multiplicities of a periodic B-spline without its last " *
        "knot must sum to $(count-1)"))
    period=last(values)-first(values)
    flat=reduce(vcat,(fill(k,m) for (k,m) in zip(values[1:end-1],mult)))
    at(i)=flat[mod1(i,count-1)]+fld(i-1,count-1)*period
    return Float64[at(i) for i in mult[1]-degree:count+degree]
end

# Geom_{Bezier,BSpline}Curve::Resolution / BSplCLib::Resolution.
function _model_occ_curve_resolution(geometry::_ModelOCCNURBSCurve)
    curve=geometry.curve
    controls,weights,knots,degree=curve.controls,curve.weights,curve.knots,curve.degree
    count=length(controls)
    rational=any(weight->weight!=weights[1],weights)
    maximum_derivative=0.0
    for i in 1:count-1
        inverse=1.0/(knots[i+degree+1]-knots[i+1])
        current,previous=controls[i+1],controls[i]
        if rational
            for j in max(i-degree-1,0):min(2degree+1+i,count)-1
                pole=controls[j+1]
                value=0.0
                for axis in 1:3
                    factor=(pole[axis]-current[axis])*weights[i+1]-
                        (pole[axis]-previous[axis])*weights[i]
                    value+=abs(factor)
                end
                value*=inverse
                maximum_derivative<value && (maximum_derivative=value)
            end
        else
            value=0.0
            for axis in 1:3
                value+=abs(current[axis]-previous[axis])
            end
            value*=inverse
            maximum_derivative<value && (maximum_derivative=value)
        end
    end
    rational && (maximum_derivative/=minimum(weights))
    maximum_derivative*=degree
    denominator=maximum_derivative>floatmin(Float64) ? maximum_derivative : floatmin(Float64)
    return 1e-7*(1.0/denominator)
end

function _model_occ_curve_extrema_state(geometry,target,parameter)
    point,derivative,acceleration=_model_occ_curve_d2(geometry,parameter)
    residual=ntuple(axis->point[axis]-target[axis],3)
    value=(residual[1]*derivative[1]+residual[2]*derivative[2])+residual[3]*derivative[3]
    slope=((derivative[1]*derivative[1]+residual[1]*acceleration[1])+
        (derivative[2]*derivative[2]+residual[2]*acceleration[2]))+
        (derivative[3]*derivative[3]+residual[3]*acceleration[3])
    distance=(residual[1]*residual[1]+residual[2]*residual[2])+residual[3]*residual[3]
    return point,residual,value,slope,distance
end

# The interval solver retains the existing Newton computation. The surrounding
# Extrema_GExtPC admission/order is literal; math_FunctionRoots arithmetic is
# still a separate native parity requirement.
function _model_occ_curve_interval_extrema!(states,geometry,target,first,last,samples,tolerance)
    for seed in 0:samples
        parameter=first+(last-first)*(seed/samples)
        converged=false
        for iteration in 1:100
            _,_,value,slope,_=_model_occ_curve_extrema_state(geometry,target,parameter)
            slope==0.0 && break
            proposal=clamp(parameter-value/slope,first,last)
            if abs(proposal-parameter)<=2eps(Float64)*max(1.0,abs(parameter))
                parameter=proposal
                converged=true
                break
            end
            parameter=proposal
        end
        converged || continue
        point,residual,normal,_,distance=_model_occ_curve_extrema_state(geometry,target,parameter)
        derivative=_model_occ_curve_d2(geometry,parameter)[2]
        # the residual is known to within the rounding of the two points, some 1e-15
        # of their coordinates
        size=max(hypot(residual...),1e-5*max(maximum(abs,point),maximum(abs,target)))
        abs(normal)<=1e-10*size*hypot(derivative...) || continue
        finished_parameter=parameter
        any(state->abs(state[1]-finished_parameter)<=tolerance,states) && continue
        push!(states,(parameter,point,distance))
    end
    return nothing
end

function _model_occ_curve_project(geometry::_ModelOCCNURBSCurve,target,lower,upper)
    curve=geometry.curve
    tolerance=_model_occ_curve_resolution(geometry)
    states=Tuple{Float64,NTuple{3,Float64},Float64}[]
    if geometry.family===:bezier
        _model_occ_curve_interval_extrema!(states,geometry,target,lower,upper,2length(curve.controls),tolerance)
    else
        actual_lower,actual_upper=_model_occ_curve_bounds(geometry)
        knots=unique(Float64[knot for knot in curve.knots if actual_lower<=knot<=actual_upper])
        coefficient=(upper-lower)*1e-9
        first_used=1
        for i in eachindex(knots)
            lower>=knots[i]-coefficient || break
            first_used=i
        end
        last_used=length(knots)
        for i in length(knots):-1:1
            upper<=knots[i]+coefficient || break
            last_used=i
        end
        if first_used==last_used
            first_used=1
            last_used=2
        end
        first_state=_model_occ_curve_extrema_state(geometry,target,lower)
        last_state=_model_occ_curve_extrema_state(geometry,target,upper)
        square_confusion=1e-7*1e-7
        samples=curve.degree+1
        if curve.degree==1
            distance_min=floatmax(Float64)
            minimum_state=(0.0,(0.0,0.0,0.0),distance_min)
            previous_distance=0.0
            for i in first_used:last_used-1
                first,last=knots[i],knots[i+1]
                if i==first_used
                    first=lower
                elseif i==last_used-1
                    last=upper
                end
                first_point,first_residual,_,_,first_distance=
                    _model_occ_curve_extrema_state(geometry,target,first)
                last_point,last_residual,_,_,last_distance=
                    _model_occ_curve_extrema_state(geometry,target,last)
                chord=ntuple(axis->first_point[axis]-last_point[axis],3)
                value1=(chord[1]*first_residual[1]+chord[2]*first_residual[2])+chord[3]*first_residual[3]
                value2=(chord[1]*last_residual[1]+chord[2]*last_residual[2])+chord[3]*last_residual[3]
                if i!=first_used && distance_min>previous_distance
                    distance_min=previous_distance
                    minimum_state=(first,first_point,distance_min)
                end
                previous_distance=last_distance
                minimum_distance=min(first_distance,last_distance)
                minimum_derivative=min(abs(value1),abs(value2))
                if abs(value1)<1e100 && abs(value2)<1e100 &&
                    (value1*value2<=0.0 || minimum_distance<100.0*square_confusion ||
                     2.0*minimum_derivative<1e-7)
                    _model_occ_curve_interval_extrema!(states,geometry,target,first,last,samples,tolerance)
                end
            end
            finished_distance=distance_min
            finished_minimum=minimum_state
            if finished_distance<1e100 && all(state->finished_distance<state[3] &&
                abs(state[1]-finished_minimum[1])>tolerance,states)
                push!(states,minimum_state)
            end
        else
            parameters=Float64[]
            distances=Float64[]
            for i in first_used:last_used-1
                first=i==first_used ? lower : knots[i]
                last=i==last_used-1 ? upper : knots[i+1]
                step=(last-first)/samples
                for sample in 0:samples-1
                    parameter=first+step*sample
                    push!(parameters,parameter)
                    push!(distances,_model_occ_curve_extrema_state(geometry,target,parameter)[5])
                end
            end
            push!(parameters,upper)
            push!(distances,last_state[5])
            for i in 2:length(parameters)-1
                if distances[i]<=square_confusion
                    point=_model_occ_curve_d2(geometry,parameters[i])[1]
                    push!(states,(parameters[i],point,distances[i]))
                end
                if (distances[i]>=distances[i+1] && distances[i]>=distances[i-1]) ||
                    (distances[i]<=distances[i+1] && distances[i]<=distances[i-1])
                    _model_occ_curve_interval_extrema!(states,geometry,target,
                        parameters[i-1],parameters[i+1],samples,tolerance)
                end
            end
            for endpoint in (1,length(parameters))
                endpoint_state=endpoint==1 ? first_state : last_state
                distance=endpoint_state[5]
                distance>square_confusion && distance<1e100 || continue
                first_index=endpoint==1 ? 1 : length(parameters)-1
                first,last=parameters[first_index],parameters[first_index+1]
                _,residual1,value1,_,_=_model_occ_curve_extrema_state(geometry,target,first)
                _,residual2,value2,_,_=_model_occ_curve_extrema_state(geometry,target,last)
                product=(residual1[1]*residual2[1]+residual1[2]*residual2[2])+residual1[3]*residual2[3]
                value=endpoint==1 ? value1 : value2
                if abs(value1)<1e100 && abs(value2)<1e100 &&
                    (value1*value2<=0.0 || product<=0.0 || 2.0*abs(value)<1e-7)
                    _model_occ_curve_interval_extrema!(states,geometry,target,first,last,samples,tolerance)
                end
            end
        end
        if first_state[5]<square_confusion && !any(state->abs(state[1]-lower)<tolerance,states)
            pushfirst!(states,(lower,first_state[1],first_state[5]))
        end
        last_added=any(state->abs(state[1]-lower)>=tolerance &&
            abs(upper-state[1])<tolerance,states)
        if last_state[5]<square_confusion && !last_added
            push!(states,(upper,last_state[1],last_state[5]))
        end
    end
    best=nothing
    for state in states
        (best===nothing || state[3]<best[3]) && (best=state)
    end
    return best===nothing ? nothing : (best[1],best[2])
end

# ── converted-curve reparametrization ────────────────────────────────────────
# `convertToNURBS` replaces a conic record by a quadratic-rational NURBS
# whose public parameter map is preserved exactly: internal knots sit at the
# angular breakpoints and the tangent half-angle map
#   s = a + Δ/2·(1 + tan((t−m)/2)/tan(Δ/4)),   m = (a+b)/2
# carries the external angle t onto the internal B-spline parameter s.
# Because the external parametrization is unchanged, every stored pcurve and
# upstream/downstream parameter reference stays bitwise valid — stricter than
# the upstream behaviour, which refits 2-D curves approximately.
struct _ModelOCCConicReparam
    knots::Vector{Float64}              # span breakpoints (knot values)
    tanq::Vector{Float64}               # tan(Δ_i/4) per span
end

# Same field layout as `_ModelOCCNURBSCurve` plus the reparametrization data,
# so generic field access (`curve.curve.knots`, `curve.nets`, `curve.family`)
# keeps working for every consumer that does not evaluate.
struct _ModelOCCReparamCurve
    family::Symbol
    curve::NURBS.NURBSCurve
    nets::NTuple{3,Union{Nothing,Vector{NTuple{4,Float64}}}}
    reparam::_ModelOCCConicReparam
end

function _occ_conic_reparam_lookup(r::_ModelOCCConicReparam,t)
    index=clamp(searchsortedlast(r.knots,t),1,length(r.tanq))
    a=r.knots[index]
    span=r.knots[index+1]-a
    return a,span,a+span/2,r.tanq[index]
end

# t → (s, ds/dt, d²s/dt²) on the interior of each span; at a shared knot
# either adjacent span yields the same s and the composed curve stays C¹.
function _occ_conic_reparam(r::_ModelOCCConicReparam,t)
    a,span,mid,factor=_occ_conic_reparam_lookup(r,Float64(t))
    sx,cx=_gm_sincos((t-mid)/2)
    tangent=sx/cx
    ds=span/(4*factor*cx*cx)
    # At a span endpoint the `1+tangent/factor` cancellation is not exact in
    # floating point; pinning s inside its own span keeps de Boor's
    # span selection (`searchsortedlast` → the span STARTING at the knot)
    # consistent with the ds/dds factors computed here.
    s=clamp(a+span/2*(1+tangent/factor),a,a+span)
    return s,ds,ds*tangent
end

# s → t: the angle the internal parameter reaches, θ = m + 2·atan(u·tan(Δ/4)).
function _occ_conic_reparam_inv(r::_ModelOCCConicReparam,s)
    a,span,mid,factor=_occ_conic_reparam_lookup(r,Float64(s))
    # The public and rational parameters agree at every knot. An atan
    # round trip can put an endpoint one ulp inside the face, introducing
    # a spurious final span in the section grid.
    (s==a || s==last(r.knots)) && return Float64(s)
    return mid+2.0*_gm_atan((2*(s-a)/span-1)*factor)
end

function _model_occ_curve_d2(geometry::_ModelOCCReparamCurve,parameter)
    s,ds,dds=_occ_conic_reparam(geometry.reparam,Float64(parameter))
    point,first,second=_model_occ_curve_d2(
        _ModelOCCNURBSCurve(geometry.family,geometry.curve,geometry.nets),s)
    return (point,
            ntuple(axis->first[axis]*ds,3),
            ntuple(axis->first[axis]*dds+second[axis]*ds*ds,3))
end

_model_occ_curve_point(geometry::_ModelOCCReparamCurve,parameter)=_model_occ_curve_point(
    _ModelOCCNURBSCurve(geometry.family,geometry.curve,geometry.nets),
    _occ_conic_reparam(geometry.reparam,Float64(parameter))[1])

# The internal knot range equals the external parameter range numerically.
_model_occ_curve_bounds(geometry::_ModelOCCReparamCurve)=
    _model_occ_curve_bounds(
        _ModelOCCNURBSCurve(geometry.family,geometry.curve,geometry.nets))
_model_occ_curve_resolution(geometry::_ModelOCCReparamCurve)=
    _model_occ_curve_resolution(
        _ModelOCCNURBSCurve(geometry.family,geometry.curve,geometry.nets))

function _model_occ_curve_project(geometry::_ModelOCCReparamCurve,target,
                                  lower,upper)
    inner=_ModelOCCNURBSCurve(geometry.family,geometry.curve,geometry.nets)
    result=_model_occ_curve_project(inner,target,
        _occ_conic_reparam(geometry.reparam,lower)[1],
        _occ_conic_reparam(geometry.reparam,upper)[1])
    result===nothing && return nothing
    return _occ_conic_reparam_inv(geometry.reparam,result[1]),result[2]
end

# ── Boolean-generated section curves on tensor surfaces ─────────────────────
#
# A tensor×plane section curve is stored as its own evaluator: C(t) =
# S(pc(t)) where `pc` is the cubic `spl2d` trace of the plane's signed-
# distance zero contour in the surface's (u,v) domain. The composed form is
# the OCC `same-parameter` contract taken literally — the curve rides the
# surface exactly, so section-arc endpoints weld onto the wire vertices that
# produced them without a secondary 3-D fit's residual. `curve` is a degree-1
# seed polyline through the refined contour samples; it supplies the knot
# layout (projection seeds, measure panels) and a bounded control hull.
struct _ModelOCCSectionCurve
    family::Symbol                 # :bspline
    face                           # trace-domain surface record
    pc                             # trace-domain spl2d pcurve record
    curve::NURBS.NURBSCurve        # seed polyline through refined samples
end

# OpenCASCADE keeps an intersection as a B-spline when it is no line or conic. A plane
# that is steeper than the side of a cone cuts it in a hyperbola.
_model_occ_native_curve_type(::_ModelOCCSectionCurve)="BSpline"
function _model_occ_section_type(g::_ModelOCCSectionCurve,cone)
    places=g.curve.controls
    first_place,last_place=places[1],places[end]
    middle=places[cld(length(places),2)]
    normal=_occ_cross(_occ3_sub(last_place,first_place),_occ3_sub(middle,first_place))
    size=_occ_modulus(normal)
    size>0 || return "BSpline"
    normal=_occ3_scale(normal,1/size)
    extent=maximum(_occ_modulus(_occ3_sub(place,first_place)) for place in places)
    flat=all(place->abs(_dot3(normal,_occ3_sub(place,first_place)))<=1e-6*extent,places)
    slope=abs(cone.r1-cone.r2)/hypot(cone.r1-cone.r2,cone.height)
    return flat && abs(_dot3(normal,cone.axis))<slope*_occ_modulus(cone.axis) ? "Hyperbola" : "BSpline"
end

_model_occ_curve_d2(geometry::_ModelOCCSectionCurve,parameter)=
    _model_occ_section_d2(geometry.face,geometry.pc,Float64(parameter))

# The carrier and its trace are untyped fields of the curve; evaluating
# through them directly meant two dynamic calls with boxed results for every
# point of the curve's 1-D mesh. One dispatch on their concrete record types
# here, and the evaluation below is static. Same arithmetic, same values.
function _model_occ_section_d2(face,pc,parameter::Float64)
    uv,dt,ddt=_occ_pcurve_d2(pc,parameter)
    # generic surface D2 — tensor patches and analytic records alike
    point,Su,Sv,Suu,Svv,Suv=_occ_surface_d2(face,uv[1],uv[2])
    first=ntuple(axis->Su[axis]*dt[1]+Sv[axis]*dt[2],3)
    second=ntuple(axis->Suu[axis]*dt[1]*dt[1]+
        2.0*Suv[axis]*dt[1]*dt[2]+Svv[axis]*dt[2]*dt[2]+
        Su[axis]*ddt[1]+Sv[axis]*ddt[2],3)
    result=(point,first,second)
    all(vector->all(isfinite,vector),result) || throw(ArgumentError(
        "OCC Curve: evaluated derivatives must be finite"))
    return result
end

_model_occ_curve_point(geometry::_ModelOCCSectionCurve,parameter)=
    _model_occ_section_point(geometry.face,geometry.pc,Float64(parameter))
function _model_occ_section_point(face,pc,parameter::Float64)
    point=_occ_surface_point(face,_occ_pcurve_d0(pc,parameter)...)
    all(isfinite,point) || throw(ArgumentError(
        "OCC Curve: evaluated derivatives must be finite"))
    return point
end

# The quintic spline that takes the points `p` and the derivatives `d1` and `d2` at the
# parameters `ts`: C2, with knots of multiplicity three. Returns its knots and poles.
_quintic_poles(h,p,u,v,q,x,y)=(p,p.+(h/5).*u,p.+(2h/5).*u.+(h*h/20).*v,
    q.-(2h/5).*x.+(h*h/20).*y,q.-(h/5).*x,q)
function _quintic_point(poles,s)
    r=1-s;w=(r^5,5r^4*s,10r^3*s^2,10r^2*s^3,5r*s^4,s^5)
    return ntuple(i->sum(w[j]*poles[j][i] for j in 1:6),length(poles[1]))
end
function _quintic_spline(ts,p,d1,d2)
    n=length(ts)-1
    piece(k)=_quintic_poles(ts[k+1]-ts[k],p[k],d1[k],d2[k],p[k+1],d1[k+1],d2[k+1])
    now=piece(1);controls=eltype(p)[now[1],now[2],now[3]]
    for k in 1:n-1                              # the poles are blossoms of the pieces
        next=piece(k+1);s=(ts[k]-ts[k+1])/(ts[k+2]-ts[k+1])
        push!(controls,now[4],next[2].+s.*(next[3].-next[2]),next[3])
        now=next
    end
    push!(controls,now[4],now[5],now[6])
    return [fill(Float64(ts[1]),6);repeat(Float64.(ts[2:n]);inner=3);fill(Float64(ts[end]),6)],controls
end

# A spline along `d2(t)`, which gives a curve's point and two derivatives, over the
# curve's own parameter: quintic Hermite pieces that join C2, halved until their
# middles and quarters are within `tol` of the curve.
function _occ_hermite_spline(d2,t0::Float64,t1::Float64,tol::Float64)
    isfinite(t1-t0) && t1>t0 || throw(ArgumentError(
        "OCC Curve: the section needs a finite, positive parameter interval"))
    knots=Float64[t0,t1];ends=[d2(t0),d2(t1)]
    poles(k)=_quintic_poles(knots[k+1]-knots[k],ends[k]...,ends[k+1]...)
    function off(k,fraction)
        h=knots[k+1]-knots[k]
        t=knots[k]+fraction*h
        # Use the parameter that was actually sampled. Near an endpoint
        # the requested fraction can round to the endpoint itself.
        s=(t-knots[k])/h
        target=d2(t)[1]
        b=(1.0,5.0,10.0,10.0,5.0,1.0);p=poles(k)
        # A translation can put the requested tolerance below one ulp of
        # a coordinate. Sum the residual locally, allowing for the rounding
        # of that coordinate's poles and sample.
        residual=ntuple(3) do i
            delta=sum(b[j]*s^(j-1)*(1-s)^(6-j)*(p[j][i]-target[i]) for j in 1:6)
            max(0.,abs(delta)-4eps(maximum(q->abs(q[i]),p)))
        end
        return hypot(residual...)
    end
    k=1
    while k<length(knots)
        width=knots[k+1]-knots[k]
        mid=knots[k]+width/2
        if knots[k]<mid<knots[k+1] && width>1e-6*(t1-t0) && any(s->off(k,s)>tol,(0.25,0.5,0.75))
            insert!(knots,k+1,mid);insert!(ends,k+1,d2(mid))
        else
            k+=1
        end
    end
    flat,controls=_quintic_spline(knots,getindex.(ends,1),getindex.(ends,2),getindex.(ends,3))
    return NURBS.NURBSCurve(5,flat,controls,ones(length(controls)))
end

# An edge's record with a spline for the intersection of two surfaces, which is known
# as a trace on one of them.
function _model_occ_splined(g)
    g.occ===:copied_curve && get(g,:curve,nothing) isa _ModelOCCSectionCurve || return g
    size=maximum(maximum(p[k] for p in g.curve.curve.controls)-
        minimum(p[k] for p in g.curve.curve.controls) for k in 1:3)
    return merge(g,(curve=_ModelOCCNURBSCurve(:bspline,_occ_hermite_spline(
        t->_model_occ_curve_d2(g.curve,t),Float64(g.t0),Float64(g.t1),1e-9*size)),))
end

_model_occ_curve_bounds(geometry::_ModelOCCSectionCurve) =
    (geometry.curve.knots[geometry.curve.degree+1],
     geometry.curve.knots[end-geometry.curve.degree])

# Extremal-distance projection on the composed curve: Newton refinement
# seeded on the seed-polyline's knot grid plus span midpoints, with the
# curve endpoints admitted — mirrors the `_ModelOCCNURBSCurve` path's
# structure at lower density.
function _model_occ_curve_project(geometry::_ModelOCCSectionCurve,target,
                                  lower,upper)
    lo,hi=minmax(lower,upper)
    bk=unique(geometry.curve.knots)
    bounds=vcat(Float64[lo],
                Float64[k for k in bk if lo-1e-12<k<hi+1e-12],
                Float64[hi])
    sort!(bounds)
    states=Tuple{Float64,NTuple{3,Float64},Float64}[]
    tolerance=(hi-lo)*1e-9+eps(Float64)
    for i in 1:length(bounds)-1
        a,b=bounds[i],bounds[i+1]
        _model_occ_curve_interval_extrema!(states,geometry,target,
                                           a,b,4,tolerance)
    end
    for t in (lo,hi)
        point,_,_,_,dist=_model_occ_curve_extrema_state(geometry,target,t)
        push!(states,(t,point,dist))
    end
    best=nothing
    for state in states
        (best===nothing || state[3]<best[3]) && (best=state)
    end
    return best===nothing ? nothing : (best[1],best[2])
end
