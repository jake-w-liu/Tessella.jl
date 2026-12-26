# An OCC-style tensor-product patch owns its control geometry and the separate
# BRep boundary entities. Control Point identity is not boundary-vertex identity.
struct _ModelNURBSSurface
    family::Symbol
    surface::NURBS.NURBSSurface
    nets::NTuple{6,Union{Nothing,Matrix{NTuple{4,Float64}}}}
end

_model_nurbs_surface(g)=g!==nothing && hasproperty(g,:patch) &&
    g.patch isa _ModelNURBSSurface

function _model_nurbs_derivative_net(net,degree,knots,axis)
    degree==0 && return nothing
    nu,nv=size(net)
    out=Matrix{NTuple{4,Float64}}(undef,nu-(axis==1),nv-(axis==2))
    for j in axes(out,2),i in axes(out,1)
        k=axis==1 ? i : j
        denominator=knots[k+degree+1]-knots[k+1]
        factor=denominator==0.0 ? 0.0 : degree/denominator
        a=net[i,j];b=axis==1 ? net[i+1,j] : net[i,j+1]
        out[i,j]=ntuple(component->factor*(b[component]-a[component]),4)
    end
    return out
end

function _ModelNURBSSurface(family,surface::NURBS.NURBSSurface)
    net=map(surface.controls,surface.weights) do point,weight
        (weight*point[1],weight*point[2],weight*point[3],weight)
    end
    all(point->all(isfinite,point),net) || throw(ArgumentError(
        "NURBS Surface: homogeneous control points must be finite"))
    pu,pv=surface.degree_u,surface.degree_v
    U,V=surface.knots_u,surface.knots_v
    du=_model_nurbs_derivative_net(net,pu,U,1)
    dv=_model_nurbs_derivative_net(net,pv,V,2)
    duu=pu<2 ? nothing : _model_nurbs_derivative_net(du,pu-1,U[2:end-1],1)
    dvv=pv<2 ? nothing : _model_nurbs_derivative_net(dv,pv-1,V[2:end-1],2)
    duv=_model_nurbs_derivative_net(du,pv,V,2)
    return _ModelNURBSSurface(family,surface,(net,du,dv,duu,dvv,duv))
end

# De Boor's algorithm on the homogeneous points in `buffer`, those of the span
# whose first knot is `knots[first+degree+1]`.
@inline function _model_nurbs_deboor_h!(buffer::Vector{NTuple{4,Float64}},degree::Int,
                                        knots::Vector{Float64},first::Int,u::Float64)
    @inbounds for level in 1:degree,j in degree:-1:level
        lower=knots[first+j+1]
        upper=knots[first+degree+j-level+2]
        factor=(u-lower)/(upper-lower)
        left=buffer[j];right=buffer[j+1]
        buffer[j+1]=((1.0-factor)*left[1]+factor*right[1],
                     (1.0-factor)*left[2]+factor*right[2],
                     (1.0-factor)*left[3]+factor*right[3],
                     (1.0-factor)*left[4]+factor*right[4])
    end
    return @inbounds buffer[degree+1]
end

# The same on the points themselves, `row` those left before `level`. Up to the third
# degree this takes half the time: nothing goes through memory.
@inline _model_nurbs_deboor(row::NTuple{1,NTuple{4,Float64}},degree::Int,level::Int,
                            knots::Vector{Float64},first::Int,u::Float64)=row[1]
@inline function _model_nurbs_deboor(row::NTuple{N,NTuple{4,Float64}},degree::Int,level::Int,
                                     knots::Vector{Float64},first::Int,u::Float64) where {N}
    next=ntuple(Val(N-1)) do k
        j=k+level-1;a=row[k];b=row[k+1]
        lower=@inbounds knots[first+j+1];upper=@inbounds knots[first+degree+j-level+2]
        factor=(u-lower)/(upper-lower)
        ((1.0-factor)*a[1]+factor*b[1],(1.0-factor)*a[2]+factor*b[2],
         (1.0-factor)*a[3]+factor*b[3],(1.0-factor)*a[4]+factor*b[4])
    end
    return _model_nurbs_deboor(next,degree,level+1,knots,first,u)
end
# The points come from `at(1)` to `at(degree+1)`.
@inline function _model_nurbs_deboor(at::F,degree::Int,knots,first::Int,u::Float64,buffer) where {F}
    degree==1 && return _model_nurbs_deboor((at(1),at(2)),1,1,knots,first,u)
    degree==2 && return _model_nurbs_deboor((at(1),at(2),at(3)),2,1,knots,first,u)
    degree==3 && return _model_nurbs_deboor((at(1),at(2),at(3),at(4)),3,1,knots,first,u)
    @inbounds for j in 1:degree+1;buffer[j]=at(j);end
    return _model_nurbs_deboor_h!(buffer,degree,knots,first,u)
end

# Only degree_u+1 rows contribute, regardless of the number of knot spans: their values,
# and the controls of one of them. A task keeps the two lists, so that an evaluation
# allocates nothing; loops over many points ask for them once.
function _model_nurbs_scratch(patch::_ModelNURBSSurface)
    lists=get!(()->(NURBS._work_list(),NURBS._work_list()),task_local_storage(),
        :tessella_nurbs_rows)::NTuple{2,Vector{NTuple{4,Float64}}}
    n=max(patch.surface.degree_u,patch.surface.degree_v)+1
    length(lists[1])<n && foreach(list->resize!(list,n),lists)
    return lists
end

# The knot spans of a point. A net of derivatives has the knots of the patch less the
# ends, and its rows of that point begin where those of the patch do.
_model_nurbs_spans(patch::_ModelNURBSSurface,u::Float64,v::Float64)=(s=patch.surface;
    (NURBS._span(s.degree_u,s.knots_u,u)-s.degree_u,NURBS._span(s.degree_v,s.knots_v,v)-s.degree_v))

function _model_nurbs_homogeneous(patch::_ModelNURBSSurface,slot::Int,u::Float64,
        v::Float64,(iu,iv)::NTuple{2,Int},columns::Vector{NTuple{4,Float64}},
        buffer::Vector{NTuple{4,Float64}})
    net=patch.nets[slot]
    net===nothing && return (0.0,0.0,0.0,0.0)
    ou,ov=slot==1 ? (0,0) : slot==2 ? (1,0) : slot==3 ? (0,1) :
          slot==4 ? (2,0) : slot==5 ? (0,2) : (1,1)
    surface=patch.surface
    pu,pv=surface.degree_u-ou,surface.degree_v-ov
    @inbounds for i in 1:pu+1
        columns[i]=_model_nurbs_deboor(j->@inbounds(net[iu+i,iv+j]),pv,surface.knots_v,iv+ov,v,buffer)
    end
    return _model_nurbs_deboor(i->@inbounds(columns[i]),pu,surface.knots_u,iu+ou,u,buffer)
end

function _model_nurbs_homogeneous(patch,slot,u,v)
    columns,buffer=_model_nurbs_scratch(patch)
    return _model_nurbs_homogeneous(patch,Int(slot),Float64(u),Float64(v),
        _model_nurbs_spans(patch,Float64(u),Float64(v)),columns,buffer)
end

@inline function _model_nurbs_weight_check(h,u,v)
    isfinite(h[4]) && !iszero(h[4]) || throw(ArgumentError(
        "NURBS Surface: zero or non-finite homogeneous weight at ($u,$v)"))
    return nothing
end

# A patch that closes on itself in one direction (its last control rows repeat
# its first ones, weights included) is periodic in it: a parameter
# one period outside the knot domain names the surface point one period back.
# Evaluating it as given instead extends the last span's polynomial, which
# for a converted torus stays on the torus but at another point and with
# other derivatives. A face meshed on a sheet shifted by a period (the sheet
# is anchored where its seam curve's pcurve lies) then folded over itself.
# Excursions within rounding of the domain keep their one-sided evaluation.
@inline function _model_nurbs_closed_parameters(patch::_ModelNURBSSurface,u::Float64,v::Float64)
    s=patch.surface
    lo=s.knots_u[s.degree_u+1];hi=s.knots_u[end-s.degree_u]
    tolerance=1e-9*(hi-lo)
    (u<lo-tolerance || u>hi+tolerance) && (u=_model_nurbs_wrapped(s,1,u,lo,hi))
    lo=s.knots_v[s.degree_v+1];hi=s.knots_v[end-s.degree_v]
    tolerance=1e-9*(hi-lo)
    (v<lo-tolerance || v>hi+tolerance) && (v=_model_nurbs_wrapped(s,2,v,lo,hi))
    return u,v
end

@noinline function _model_nurbs_wrapped(s,axis::Int,value::Float64,lo::Float64,hi::Float64)
    width=hi-lo
    isfinite(value) && width>0 && _model_nurbs_closed(s,axis) || return value
    return lo+mod(value-lo,width)
end

function _model_nurbs_closed(s,axis::Int)
    knots=axis==1 ? s.knots_u : s.knots_v
    degree=axis==1 ? s.degree_u : s.degree_v
    controls=s.controls;weights=s.weights
    # As many rows repeat as the seam knot leaves continuous: one for a clamped patch.
    lo=knots[degree+1];hi=knots[end-degree]
    seam=count(==(lo),knots)
    rows=max(1,degree+1-seam)
    seam==count(==(hi),knots) || return false
    shift=size(controls,axis)-rows
    shift>0 || return false
    if seam<=degree
        for k in 1:degree+1+rows
            abs(knots[k+shift]-knots[k]-(hi-lo))<=1e-12*max(abs(lo),abs(hi)) || return false
        end
    end
    scale=0.0
    for point in controls
        scale=max(scale,abs(point[1]),abs(point[2]),abs(point[3]))
    end
    tolerance=1e-12*max(scale,floatmin(Float64))
    for other in axes(controls,3-axis),row in 1:rows
        a=axis==1 ? controls[row,other] : controls[other,row]
        b=axis==1 ? controls[row+shift,other] : controls[other,row+shift]
        wa=axis==1 ? weights[row,other] : weights[other,row]
        wb=axis==1 ? weights[row+shift,other] : weights[other,row+shift]
        abs(a[1]-b[1])<=tolerance && abs(a[2]-b[2])<=tolerance &&
            abs(a[3]-b[3])<=tolerance && abs(wa-wb)<=1e-12*max(abs(wa),abs(wb)) ||
            return false
    end
    return true
end

# Point and derivatives of the bare patch. The evaluation used to be written
# in `_model_nurbs_surface_d2` itself, where the results were assigned in two
# branches and captured by closures: every intermediate was boxed, and each
# homogeneous evaluation sliced the knot vectors and allocated a buffer per
# control row. That was several hundred heap objects per evaluated point,
# and a caller that wanted the point alone still paid for all six nets.
function _model_nurbs_patch_d2(patch::_ModelNURBSSurface,u::Float64,v::Float64)
    u,v=_model_nurbs_closed_parameters(patch,u,v)
    columns,buffer=_model_nurbs_scratch(patch);spans=_model_nurbs_spans(patch,u,v)
    h=_model_nurbs_homogeneous(patch,1,u,v,spans,columns,buffer)
    hu=_model_nurbs_homogeneous(patch,2,u,v,spans,columns,buffer)
    hv=_model_nurbs_homogeneous(patch,3,u,v,spans,columns,buffer)
    huu=_model_nurbs_homogeneous(patch,4,u,v,spans,columns,buffer)
    hvv=_model_nurbs_homogeneous(patch,5,u,v,spans,columns,buffer)
    huv=_model_nurbs_homogeneous(patch,6,u,v,spans,columns,buffer)
    _model_nurbs_weight_check(h,u,v)
    point=ntuple(axis->h[axis]/h[4],3)
    du=ntuple(axis->(hu[axis]-hu[4]*point[axis])/h[4],3)
    dv=ntuple(axis->(hv[axis]-hv[4]*point[axis])/h[4],3)
    duu=ntuple(axis->(huu[axis]-huu[4]*point[axis]-2.0*hu[4]*du[axis])/h[4],3)
    dvv=ntuple(axis->(hvv[axis]-hvv[4]*point[axis]-2.0*hv[4]*dv[axis])/h[4],3)
    duv=ntuple(axis->(huv[axis]-huv[4]*point[axis]-hu[4]*dv[axis]-hv[4]*du[axis])/h[4],3)
    result=(point,du,dv,duu,dvv,duv)
    all(value->all(isfinite,value),result) || throw(ArgumentError(
        "NURBS Surface: evaluated derivatives must be finite"))
    return result
end
_model_nurbs_patch_d2(patch::_ModelNURBSSurface,u,v)=
    _model_nurbs_patch_d2(patch,Float64(u),Float64(v))

# The first three results of `_model_nurbs_patch_d2`, from three nets.
function _model_nurbs_patch_d1(patch::_ModelNURBSSurface,u::Float64,v::Float64,scratch)
    u,v=_model_nurbs_closed_parameters(patch,u,v)
    columns,buffer=scratch;spans=_model_nurbs_spans(patch,u,v)
    h=_model_nurbs_homogeneous(patch,1,u,v,spans,columns,buffer)
    hu=_model_nurbs_homogeneous(patch,2,u,v,spans,columns,buffer)
    hv=_model_nurbs_homogeneous(patch,3,u,v,spans,columns,buffer)
    _model_nurbs_weight_check(h,u,v)
    point=ntuple(axis->h[axis]/h[4],3)
    du=ntuple(axis->(hu[axis]-hu[4]*point[axis])/h[4],3)
    dv=ntuple(axis->(hv[axis]-hv[4]*point[axis])/h[4],3)
    all(isfinite,point) && all(isfinite,du) && all(isfinite,dv) ||
        throw(ArgumentError("NURBS Surface: evaluated derivatives must be finite"))
    return point,du,dv
end

# The point alone, from the control net.
function _model_nurbs_patch_point(patch::_ModelNURBSSurface,u::Float64,v::Float64,
                                  scratch=_model_nurbs_scratch(patch))
    u,v=_model_nurbs_closed_parameters(patch,u,v)
    columns,buffer=scratch
    h=_model_nurbs_homogeneous(patch,1,u,v,_model_nurbs_spans(patch,u,v),columns,buffer)
    _model_nurbs_weight_check(h,u,v)
    point=ntuple(axis->h[axis]/h[4],3)
    all(isfinite,point) || throw(ArgumentError(
        "NURBS Surface: evaluated derivatives must be finite"))
    return point
end

# The conic reparametrization of a record that carries one: the patch
# parameters with their first and second derivatives.
function _model_nurbs_reparam(g,u,v)
    ru,rv=g.reparam.u,g.reparam.v
    su,dsu,ddsu=_model_nurbs_reparam(g,1,ru,u)
    sv,dsv,ddsv=_model_nurbs_reparam(g,2,rv,v)
    return su,dsu,ddsu,sv,dsv,ddsv
end

# One direction of it. The map ends with the patch, so the wrap of a parameter
# a period outside a closed patch (`_model_nurbs_closed_parameters`) comes
# before it: the map alone returned the seam for all of them.
_model_nurbs_reparam(g,axis::Int,::Nothing,t)=(t,1.0,0.0)
function _model_nurbs_reparam(g,axis::Int,map,t)
    lo,hi=_occ_conic_reparam_range(map)
    pad=1e-9*(hi-lo)
    (t<lo-pad || t>hi+pad) &&
        (t=_model_nurbs_wrapped(g.patch.surface,axis,Float64(t),lo,hi))
    return _occ_conic_reparam(map,t)
end
@inline _model_nurbs_reparametrized(g)=hasproperty(g,:reparam) && g.reparam!==nothing

function _model_nurbs_surface_d2(g,u,v)
    _model_nurbs_reparametrized(g) || return _model_nurbs_patch_d2(g.patch,u,v)
    su,dsu,ddsu,sv,dsv,ddsv=_model_nurbs_reparam(g,u,v)
    point,du,dv,duu,dvv,duv=_model_nurbs_patch_d2(g.patch,su,sv)
    return (point,
        (du[1]*dsu,du[2]*dsu,du[3]*dsu),
        (dv[1]*dsv,dv[2]*dsv,dv[3]*dsv),
        (duu[1]*dsu*dsu+du[1]*ddsu,duu[2]*dsu*dsu+du[2]*ddsu,
         duu[3]*dsu*dsu+du[3]*ddsu),
        (dvv[1]*dsv*dsv+dv[1]*ddsv,dvv[2]*dsv*dsv+dv[2]*ddsv,
         dvv[3]*dsv*dsv+dv[3]*ddsv),
        (duv[1]*dsu*dsv,duv[2]*dsu*dsv,duv[3]*dsu*dsv))
end

# `(point, du, dv)` of a NURBS record: `_model_nurbs_surface_d2` without the
# three second-derivative nets.
function _model_nurbs_surface_d1(g,u,v,scratch=_model_nurbs_scratch(g.patch))
    _model_nurbs_reparametrized(g) ||
        return _model_nurbs_patch_d1(g.patch,Float64(u),Float64(v),scratch)
    su,dsu,_,sv,dsv,_=_model_nurbs_reparam(g,u,v)
    point,du,dv=_model_nurbs_patch_d1(g.patch,Float64(su),Float64(sv),scratch)
    return point,(du[1]*dsu,du[2]*dsu,du[3]*dsu),(dv[1]*dsv,dv[2]*dsv,dv[3]*dsv)
end

# The point of a NURBS record: one net instead of six.
function _model_nurbs_surface_point(g,u,v,scratch=_model_nurbs_scratch(g.patch))
    _model_nurbs_reparametrized(g) ||
        return _model_nurbs_patch_point(g.patch,Float64(u),Float64(v),scratch)
    su,_,_,sv,_,_=_model_nurbs_reparam(g,u,v)
    return _model_nurbs_patch_point(g.patch,Float64(su),Float64(sv),scratch)
end

# The knot domain: where the patch is defined, whatever part of it a face
# covers.
function _model_nurbs_patch_bounds(g)
    s=g.patch.surface
    return [s.knots_u[s.degree_u+1],s.knots_v[s.degree_v+1]],
           [s.knots_u[end-s.degree_u],s.knots_v[end-s.degree_v]]
end

# The face's parameter bounds, `OCCFace::parBounds`: the box of its boundary
# pcurves (`ShapeAnalysis::GetFaceUVBounds`). A face trimmed by a wire stores
# that box as `uvb`; a face over its whole patch has the knot domain. The
# trimmed square [1,2]² on the patch x=3u, y=3v reported [0,1]², where Gmsh
# reports [1/3,2/3]².
function _model_nurbs_surface_bounds(g)
    hasproperty(g,:uvb) || return _model_nurbs_patch_bounds(g)
    lo,hi=g.uvb
    return Float64[lo[1],lo[2]],Float64[hi[1],hi[2]]
end

# The parameter box a projection onto the face searches, in patch parameters,
# before the projector's padding: `OCCFace` initializes its projector on the
# face's bounds, so a point beside a trimmed face projects onto the face's
# box, not onto the patch around it. `nothing` for a face over its whole
# patch. A direction in which the stored box leaves the knot domain (a trim
# unwrapped across the seam of a closed patch, whose pcurves run past the
# domain end) keeps the knot interval: the projector evaluates the patch, not
# its periodic continuation.
function _model_nurbs_projection_domain(g)
    hasproperty(g,:uvb) || return nothing
    lo,hi=g.uvb
    plower,pupper=_model_nurbs_patch_bounds(g)
    lower=copy(plower);upper=copy(pupper)
    reparam=_model_nurbs_reparametrized(g) ? g.reparam : nothing
    for axis in 1:2
        a,b=Float64(lo[axis]),Float64(hi[axis])
        mapping=reparam===nothing ? nothing : axis==1 ? reparam.u : reparam.v
        if mapping!==nothing
            a=first(_occ_conic_reparam(mapping,a));b=first(_occ_conic_reparam(mapping,b))
        end
        tolerance=1e-9*(pupper[axis]-plower[axis])
        (isfinite(a) && isfinite(b) && a<b &&
         plower[axis]-tolerance<=a && b<=pupper[axis]+tolerance) || continue
        lower[axis]=a;upper[axis]=b
    end
    lower==plower && upper==pupper && return nothing
    return lower,upper
end

# Complete-domain seam certificate for trim/Boolean unwrap support. The
# positive-weight homogeneous curves are compared through exact Bernstein
# bounds, including nonclamped/rational supports and intermediate knot spans.
include("ModelNURBSSeams.jl")
# The certificate runs in exact rational arithmetic and depends only on the
# surface, the axis and the seam tolerance, so it is computed once per
# surface: ray containment asks it for every face hit (t20's STEP slice
# spent a third of its time re-certifying the same seams). Keyed weakly by
# the control net, like the projection grids; a hit is checked against the
# rest of the surface.
const _MODEL_NURBS_SEAM_PERIODS=WeakKeyDict{Matrix{NTuple{3,Float64}},
    Vector{Tuple{Any,Float64}}}()
const _MODEL_NURBS_SEAM_LOCK=ReentrantLock()

function _model_nurbs_patch_seam_period(g,dim::Int)
    surface=g.patch.surface
    controls=surface.controls
    controls isa Matrix{NTuple{3,Float64}} ||
        return _model_nurbs_certified_seam_period(g,dim)
    key=(dim,Float64(get(g,:seam_tolerance,1e-7)),surface.degree_u,
         surface.degree_v,surface.knots_u,surface.knots_v,surface.weights)
    same(k)=k[1]==key[1] && k[2]===key[2] && k[3]==key[3] && k[4]==key[4] &&
        (k[5]===key[5] || k[5]==key[5]) && (k[6]===key[6] || k[6]==key[6]) &&
        (k[7]===key[7] || k[7]==key[7])
    hit=lock(_MODEL_NURBS_SEAM_LOCK) do
        entries=get(_MODEL_NURBS_SEAM_PERIODS,controls,nothing)
        entries===nothing && return nothing
        for (k,p) in entries
            same(k) && return p
        end
        return nothing
    end
    hit===nothing || return hit
    p=_model_nurbs_certified_seam_period(g,dim)
    lock(_MODEL_NURBS_SEAM_LOCK) do
        entries=get!(()->Tuple{Any,Float64}[],_MODEL_NURBS_SEAM_PERIODS,controls)
        any(e->same(e[1]),entries) || push!(entries,(key,p))
    end
    return p
end

function _model_nurbs_knots(count,degree,knots,multiplicities,caller,axis)
    mult=Int[]
    for value in multiplicities
        value isa Integer && !(value isa Bool) || throw(ArgumentError(
            "$caller: $axis multiplicities must be integers"))
        push!(mult,Int(value))
    end
    if isempty(knots)
        size=count-degree+1
        unique_knots=Float64.(0:size-1)
        # Native vector::resize retains existing interior multiplicities,
        # initializes new slots to one, then replaces the two endpoints.
        resize!(mult,min(length(mult),size))
        append!(mult,ones(Int,size-length(mult)))
        mult[1]=degree+1;mult[end]=degree+1
    else
        unique_knots=Float64[_finite_scalar(k,caller,"$axis knot") for k in knots]
        length(unique_knots)==length(mult) || throw(ArgumentError(
            "$caller: $axis knots and multiplicities must have equal length"))
    end
    all(>(0),mult) || throw(ArgumentError(
        "$caller: $axis multiplicities must be positive integers"))
    length(unique_knots)>=2 && issorted(unique_knots) && allunique(unique_knots) ||
        throw(ArgumentError("$caller: $axis knots must be strictly increasing"))
    for (position,value) in enumerate(mult)
        limit=position in (1,length(mult)) ? degree+1 : degree
        value<=limit || throw(ArgumentError(
            "$caller: $axis knot multiplicity exceeds the native degree limit"))
    end
    sum(mult)==count+degree+1 || throw(ArgumentError(
        "$caller: $axis knot multiplicity sum must be $(count+degree+1)"))
    expanded=Float64[]
    for (k,m) in zip(unique_knots,mult)
        append!(expanded,fill(k,m))
    end
    return expanded
end

# The knots of a closed direction, one period and its continuation. Without values they
# are Gmsh's: the integers, with the multiplicity `degree-1` at the seam.
function _model_closed_knots(count,degree,knots,multiplicities,caller,axis)
    if isempty(knots)
        seam=max(1,degree-1)
        knots=0.0:count-seam
        multiplicities=[seam;ones(Int,length(knots)-2);seam]
    end
    return _model_occ_periodic_knots(count,degree,knots,multiplicities,"$caller: $axis")
end

function _model_tensor_surface!(m,points,num_points_u,family,tag,degree_u,degree_v,
                                weights,knots_u,knots_v,multiplicities_u,
                                multiplicities_v,wire_tags,wire_3d,caller)
    num_points_u isa Integer && !(num_points_u isa Bool) && num_points_u>=2 ||
        throw(ArgumentError("$caller: need at least two control points along U"))
    nu=Int(num_points_u)
    tags=Int[_tag(point,caller,0) for point in points]
    length(tags)%nu==0 || throw(ArgumentError("$caller: wrong control grid shape"))
    nv=length(tags)÷nu
    nv>=2 || throw(ArgumentError("$caller: need at least two control points along V"))
    for point in tags
        haskey(m.points,point) || throw(ArgumentError("$caller: unknown control Point[$point]"))
    end
    isempty(wire_tags) || throw(ArgumentError(
        "$caller: trimmed tensor-product Surface wires are not implemented"))
    _flag(wire_3d,caller,"wire3D")
    grid=reshape(tags,nu,nv)
    # A direction whose last Points are its first ones is closed.
    closed_u=family===:bspline && all(j->grid[1,j]==grid[end,j],1:nv)
    closed_v=family===:bspline && all(i->grid[i,1]==grid[i,end],1:nu)
    for degree in (degree_u,degree_v)
        degree isa Integer && !(degree isa Bool) || throw(ArgumentError(
            "$caller: Surface degrees must be integers"))
    end
    pu=family===:bezier ? nu-1 : min(degree_u<=0 ? 3 : Int(degree_u),nu-1)
    pv=family===:bezier ? nv-1 : min(degree_v<=0 ? 3 : Int(degree_v),nv-1)
    pu<=25 && pv<=25 || throw(ArgumentError(
        "$caller: Surface degree exceeds the native maximum of 25"))
    U=family===:bezier ? vcat(zeros(pu+1),ones(pu+1)) :
        (closed_u ? _model_closed_knots : _model_nurbs_knots)(
            nu,pu,knots_u,multiplicities_u,caller,"U")
    V=family===:bezier ? vcat(zeros(pv+1),ones(pv+1)) :
        (closed_v ? _model_closed_knots : _model_nurbs_knots)(
            nv,pv,knots_v,multiplicities_v,caller,"V")
    W=isempty(weights) ? ones(nu,nv) : begin
        length(weights)==length(tags) || throw(ArgumentError("$caller: wrong weight count"))
        reshape(Float64[_finite_scalar(w,caller,"weight") for w in weights],nu,nv)
    end
    controls=map(point->m.points[point],grid)
    if closed_u || closed_v
        rows=closed_u ? mod1.(1:length(U)-pu-1,nu-1) : 1:nu
        columns=closed_v ? mod1.(1:length(V)-pv-1,nv-1) : 1:nv
        controls,W=controls[rows,columns],W[rows,columns]
    end
    surface=NURBS.NURBSSurface(pu,pv,U,V,controls,W)
    patch=_ModelNURBSSurface(family,surface)
    requested=_tag(tag,caller,2)
    (requested>0 && (haskey(m.surfaces,requested) || haskey(m.discrete,(2,requested)))) &&
        throw(ArgumentError("$caller: Surface[$requested] already exists"))
    staged=_model_mesh_transaction_copy(m)
    lo=(U[pu+1],V[pv+1]);hi=(U[end-pu],V[end-pv])
    # A closed direction has the same Curve and Points at both ends.
    corners=(1,closed_v ? 1 : 2,closed_u ? 1 : 3,closed_u ? (closed_v ? 1 : 2) : closed_v ? 3 : 4)
    sides=(1,2,closed_u ? 1 : 3,closed_v ? 2 : 4)
    point_tags=zeros(Int,4)
    for (corner,uv) in enumerate((lo,(lo[1],hi[2]),(hi[1],lo[2]),hi))
        corners[corner]==corner || (point_tags[corner]=point_tags[corners[corner]];continue)
        # The BRep vertices lie on the active-domain corners. Non-clamped
        # knot vectors do not interpolate the corner control poles.
        point=first(_model_nurbs_surface_d2((patch=patch,),uv...))
        boundary_point=add_point!(staged,point...;mesh_size=1.0)
        staged.point_size[boundary_point]=0.0
        point_tags[corner]=boundary_point
    end
    vertex_uv=Dict(point_tags[4]=>hi,point_tags[3]=>(hi[1],lo[2]),
                   point_tags[2]=>(lo[1],hi[2]),point_tags[1]=>lo)
    curve_tags=Int[];side_tags=zeros(Int,4)
    # Each boundary edge is an iso-parameter line of the patch, so its pcurve
    # is that line of the (u,v) square. With the pcurves on the record the
    # face is meshed in its own parameter domain like every other curved OCC
    # face; without them it reached the plane mesher and was rejected
    # ("plane geometry requires a Plane surface").
    pcurves=Dict{Int,NamedTuple}()
    geometry=(occ=family===:bezier ? :tensor_bezier : :tensor_bspline,
              patch=patch,vertex_uv=vertex_uv,reversed=false)
    endpoints=((1,2),(1,3),(3,4),(2,4))
    for side in 1:4
        sides[side]==side || (side_tags[side]=side_tags[sides[side]];continue)
        curve=side_tags[side]=_alloc_tag!(staged,1,0,caller)
        a,b=endpoints[side]
        staged.curves[curve]=(point_tags[a],point_tags[b])
        staged.curve_types[curve]=family===:bezier ? :tensor_bezier : :tensor_bspline
        axis=side in (1,3) ? 2 : 1
        fixed=side in (1,2) ? lo[3-axis] : hi[3-axis]
        staged.curve_geometry[curve]=(occ=:surface_iso,face=geometry,axis=axis,
                                      fixed=fixed,t0=lo[axis],t1=hi[axis])
        line(value)=(lin2d=axis==1 ? ((0.0,Float64(value)),(1.0,0.0)) :
                                     ((Float64(value),0.0),(0.0,1.0)),)
        # The face runs a seam forward at the end of u and at the start of v.
        seam=axis==1 ? closed_v : closed_u
        pcurves[curve]=!seam ? (fwd=line(fixed),rev=nothing) :
            axis==1 ? (fwd=line(lo[2]),rev=line(hi[2])) : (fwd=line(hi[1]),rev=line(lo[1]))
        push!(curve_tags,curve)
    end
    loop=add_curve_loop!(staged,[-side_tags[1],side_tags[2],side_tags[3],-side_tags[4]])
    surface_tag=_alloc_tag!(staged,2,requested,caller)
    staged.surfaces[surface_tag]=[loop]
    staged.surface_types[surface_tag]=family===:bezier ? :tensor_bezier : :tensor_bspline
    staged.surface_geometry[surface_tag]=merge(geometry,
        (boundary_curves=curve_tags,pcurves=pcurves))
    for field in fieldnames(GeoModel)
        setfield!(m,field,getfield(staged,field))
    end
    return surface_tag
end

"""Add an untrimmed nonperiodic Bezier Surface from a U-fast public Point grid."""
function add_bezier_surface!(m::GeoModel,points,num_points_u;tag::Integer=0,
                             wire_tags=Int[],wire_3d=false)
    return _model_tensor_surface!(m,points,num_points_u,:bezier,tag,3,3,
        Float64[],Float64[],Float64[],Int[],Int[],wire_tags,wire_3d,"add_bezier_surface!")
end

"""
Add an untrimmed rational BSpline Surface from a U-fast Point grid. A direction whose
last Points are its first ones is closed.
"""
function add_bspline_surface!(m::GeoModel,points,num_points_u;tag::Integer=0,
                              degree_u=3,degree_v=3,weights=Float64[],
                              knots_u=Float64[],knots_v=Float64[],
                              multiplicities_u=Int[],multiplicities_v=Int[],
                              wire_tags=Int[],wire_3d=false)
    return _model_tensor_surface!(m,points,num_points_u,:bspline,tag,degree_u,degree_v,
        weights,knots_u,knots_v,multiplicities_u,multiplicities_v,wire_tags,wire_3d,
        "add_bspline_surface!")
end

_model_surface_iso_uv(g,u)=g.axis==1 ? (u,g.fixed) : (g.fixed,u)
_model_surface_iso_point(g,u)=first(_model_nurbs_surface_d2(g.face,_model_surface_iso_uv(g,u)...))
function _model_surface_iso_d1(g,u)
    values=_model_nurbs_surface_d2(g.face,_model_surface_iso_uv(g,u)...)
    return values[g.axis+1]
end
function _model_surface_iso_d2(g,u)
    values=_model_nurbs_surface_d2(g.face,_model_surface_iso_uv(g,u)...)
    return values[g.axis+3]
end

# The parameters of the face for those of its patch.
function _model_nurbs_public_parameters(g,u::Float64,v::Float64)
    _model_nurbs_reparametrized(g) || return u,v
    ru,rv=g.reparam.u,g.reparam.v
    return ru===nothing ? u : _occ_conic_reparam_inv(ru,u),
           rv===nothing ? v : _occ_conic_reparam_inv(rv,v)
end

function _model_nurbs_surface_project(g,point)
    domain=_model_nurbs_projection_domain(g)
    result=domain===nothing ? _model_nurbs_projection_cached(g.patch,point) :
        _model_nurbs_projection_cached(g.patch,point,domain...)
    return _model_nurbs_public_parameters(g,result.uv[1],result.uv[2])...,result.xyz
end

function _model_nurbs_surface_support(m,surface,nodes,key,caller;
                                      quadrangle_boundary=nothing)
    g=m.surface_geometry[surface]
    uv=(0.0,0.0)
    for (position,weight) in key
        node=nodes[position]
        owner=node.owner
        parameter=if owner==(2,Int32(surface)) && node.parameter!==nothing &&
                     length(node.parameter)==2
            node.parameter
        elseif owner[1]==0
            model_reparametrize_on_surface(m,0,Int(owner[2]),Float64[],surface)
        elseif owner[1]==1 && node.parameter!==nothing && !isempty(node.parameter)
            model_reparametrize_on_surface(m,1,Int(owner[2]),[node.parameter[1]],surface)
        else
            project=_model_nurbs_surface_project(g,node.point)
            (project[1],project[2])
        end
        uv=(uv[1]+weight*parameter[1],uv[2]+weight*parameter[2])
    end
    target=ntuple(axis->sum(weight*nodes[position].point[axis]
                           for (position,weight) in key),3)
    if quadrangle_boundary!==nothing
        length(quadrangle_boundary)==8 || throw(ArgumentError(
            "$caller: quadratic quadrangle interior needs its eight boundary births"))
        target=ntuple(3) do axis
            result=0.0
            for slot in 1:8
                coefficient=slot<=4 ? -0.25 : 0.5
                result+=coefficient*nodes[quadrangle_boundary[slot]].point[axis]
            end
            result
        end
    end
    u,v,point=_model_nurbs_surface_project(g,target)
    return point,Float64[u,v]
end
