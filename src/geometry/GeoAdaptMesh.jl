# Levelset declarations live in the execution context. In particular, signed
# scalar data cannot pass through the positive-size checks of a Field.
using ..SizeField: AbstractAnisoField, Metric3, parse_matheval, eval_matheval,
                   isotropic_metric,
                   matheval_field_tags, _sym3_eigh, _metric_from_raw_axes,
                   intersection_conserve_mostaniso
import ..SizeField: metric_at

const _AdaptPoint=NTuple{3,Float64}
struct _AdaptPlane
    normal::_AdaptPoint
    offset::Float64
end
struct _AdaptSphere
    center::_AdaptPoint
    radius::Float64
end

@inline _adot(a,b)=a[1]*b[1]+a[2]*b[2]+a[3]*b[3]
@inline _across(a,b)=(a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],a[1]*b[2]-a[2]*b[1])
@inline _aunit(v)=v ./ hypot(v...)
@inline _apoint(m,i)=(m.coords[1,i],m.coords[2,i],m.coords[3,i])

function _adapt_integer(value,caller)
    isinteger(value) && typemin(Int32)<=value<=typemax(Int32) ||
        throw(ArgumentError("$caller: expected an integer, got $value"))
    return Int(value)
end

function _adapt_numbers(raw,context,caller)
    numbers=_geo_numeric_list_values(raw,context,caller;allow_multiplier=false)
    all(isfinite,numbers) || throw(ArgumentError("$caller: expected finite values"))
    return numbers
end

function _adapt_primitive_args(rhs,context,caller)
    startswith(rhs,"{") && endswith(rhs,"}") ||
        throw(ArgumentError("$caller: expected braced arguments"))
    parts=_geo_split_top_commas(rhs[2:end-1],caller)
    startswith(parts[1],"{") || return _adapt_numbers(rhs,context,caller)
    args=Float64[]
    for part in parts
        isempty(part) && continue
        v=_adapt_numbers(part,context,caller)
        length(v)==(startswith(part,"{") ? 3 : 1) ||
            throw(ArgumentError("$caller: expected a three-component vector or scalar"))
        append!(args,v)
    end
    return args
end

function _geo_exec_levelset!(line,context)
    caller="execute_geo: Levelset"
    mm=match(r"^Levelset\s+(\w+)\s*\((.*?)\)\s*=\s*(.*?)\s*;\s*$"s,line)
    mm===nothing && throw(ArgumentError(
        "$caller: expected a Plane, Sphere or MathEval definition"))
    kind,rawtag,rhs=mm.captures
    tag=_adapt_integer(_geo_eval_numeric(rawtag,context,caller),caller)
    haskey(context.levelsets,tag) && throw(ArgumentError("$caller $tag already exists"))
    shape=if kind=="Plane"
        v=_adapt_primitive_args(rhs,context,caller)
        if length(v)==4
            n=(v[1],v[2],v[3]);d=v[4]
        elseif length(v) in (6,9)
            p=(v[1],v[2],v[3]);q=(v[4],v[5],v[6])
            n=length(v)==6 ? q : _across(q.-p,(v[7],v[8],v[9]).-p)
            d=-_adot(n,p)
        else
            throw(ArgumentError("$caller Plane expects four coefficients, a point " *
                "and a normal, or three points"))
        end
        0<hypot(n...)<Inf && isfinite(d) || throw(ArgumentError(
            "$caller Plane requires a finite nonzero normal and finite offset"))
        _AdaptPlane(n,d)
    elseif kind=="Sphere"
        v=_adapt_primitive_args(rhs,context,caller)
        length(v)==4 && v[4]!=0 || throw(ArgumentError(
            "$caller Sphere expects a center and a nonzero signed radius"))
        _AdaptSphere((v[1],v[2],v[3]),v[4])
    elseif kind=="MathEval"
        expr=parse_matheval(_geo_eval_string(rhs,context,caller))
        isempty(matheval_field_tags(expr)) || throw(ArgumentError(
            "$caller MathEval accepts functions of x, y and z only"))
        expr
    else
        throw(ArgumentError("$caller: unsupported levelset '$kind'"))
    end
    context.levelsets[tag]=shape
    return nothing
end

# Consume the entire statement. Ignoring text between brace groups could
# silently discard a parameter set or run adaptation on malformed input.
function _adapt_groups(raw,caller)
    s=strip(raw)
    groups=String[]
    while !isempty(s)
        startswith(s,"{") || throw(ArgumentError("$caller: expected a braced list"))
        stop=_geo_braced_end(s)
        stop===nothing && throw(ArgumentError("$caller: unmatched opening brace"))
        push!(groups,String(s[1:stop]))
        s=strip(s[nextind(s,stop):end])
    end
    return groups
end

function _geo_exec_adapt_mesh_stmt!(m::GeoModel,rest::AbstractString,
                                    context::_GeoNumericContext,caller::AbstractString)
    caller="$caller: AdaptMesh"
    groups=_adapt_groups(chopsuffix(strip(rest),";"),caller)
    length(groups)==4 || throw(ArgumentError(
        "$caller: expected {techniques} {levelsets} {{parameters}} {niter, meshAll}"))
    techniques=[_adapt_integer(v,caller) for v in _adapt_numbers(groups[1],context,caller)]
    tags=[_adapt_integer(v,caller) for v in _adapt_numbers(groups[2],context,caller)]
    isempty(techniques) && throw(ArgumentError("$caller: need at least one technique"))
    all(t->t in 1:6,techniques) || throw(ArgumentError(
        "$caller: supported techniques are 1 through 6"))
    raw=strip(groups[3][2:end-1])
    params=isempty(raw) ? Vector{Float64}[] : map(_geo_split_top_commas(raw,caller)) do p
        startswith(p,"{") && endswith(p,"}") || throw(ArgumentError(
            "$caller: expected a braced parameter list per technique"))
        _adapt_numbers(p,context,caller)
    end
    tail=_adapt_numbers(groups[4],context,caller)
    length(tail)==2 || throw(ArgumentError("$caller: expected {niter, meshAll}"))
    niter=_adapt_integer(tail[1],caller)
    # Preserve Tessella's pre-levelset syntax for a single sizing Field or
    # background field. An explicit Levelset always wins a numeric tag collision.
    legacy=techniques==[1] && (isempty(tags) ||
        (length(tags)==1 && !haskey(context.levelsets,tags[1])))
    if legacy
        length(params)<=1 && (isempty(params) || length(params[1])<=2) ||
            throw(ArgumentError("$caller: a sizing Field takes {lcmin, lcmax}"))
    else
        length(tags)==length(techniques)==length(params) || throw(ArgumentError(
            "$caller: each technique requires one levelset and one parameter list"))
        for tag in tags
            haskey(context.levelsets,tag) || throw(ArgumentError(
                "$caller: unknown levelset $tag"))
        end
    end
    dim=isempty(m.volumes) ? 2 : 3
    if context.mesh===nothing
        _geo_sync_physical_view_if_changed!(m,context)
        context.mesh,context.mesh_node_owner=_geo_mesh_model(m,dim,context)
    end
    mesh=context.mesh
    mesh isa Mesh && (!isempty(mesh.tets) || !isempty(mesh.tris)) ||
        throw(ArgumentError("$caller: expected a triangle or tetrahedron mesh"))
    isempty(context.mesh_parts) && throw(ArgumentError("$caller: mesh has no classification"))
    build_field=function (mesh)
        legacy || return _adapt_levelset_field(mesh,context,techniques,tags,params,caller)
        f=_geo_adapt_field(m,context,isempty(tags) ? nothing : first(tags),caller)
        p=isempty(params) ? Float64[] : first(params)
        return isempty(p) ? f : BoundedSize(f;size_min=p[1],size_max=length(p)==2 ? p[2] : 1e22)
    end
    # Regeneration runs the metric producers, which certify boundary curves
    # against a tensor field. Present a scalar sizing Field as its isotropic
    # metric there.
    tail[2]==0 || return _geo_exec_adapt_mesh_all!(m,context,caller,dim,niter,
        mesh->(f=build_field(mesh);f isa AbstractAnisoField ? f : _AdaptIsotropic(f)))
    return _geo_exec_adapt_mesh!(m,context,caller,build_field(mesh),niter<=0 ? 10 : niter)
end

struct _AdaptIsotropic{F<:AbstractSizeField} <: AbstractAnisoField
    size::F
end
metric_at(f::_AdaptIsotropic,x,y,z)=isotropic_metric(field_value(f.size,x,y,z))
metric_at(f::_AdaptIsotropic,x,y,z,entity::Tuple{T,U}) where {T<:Integer,U<:Integer}=
    isotropic_metric(field_value(f.size,x,y,z,entity))

@inline _adapt_shallow(x)=x isa Union{AbstractDict,AbstractVector,AbstractSet} ? copy(x) : x

function _adapt_detach!(m::GeoModel)
    meshing=Model.ModelMeshingAttributes()
    for i in 1:fieldcount(Model.ModelMeshingAttributes)
        setfield!(meshing,i,_adapt_shallow(getfield(m.meshing,i)))
    end
    m.meshing=meshing
    m.curve_params=copy(m.curve_params)
    return m
end

# Keep the exception path small. Iterating the tuple of every GeoModel
# field name during unwinding crashed Julia 1.12 on Apple Silicon.
@noinline function _adapt_restore!(m::GeoModel,original,context,saved)
    for i in eachindex(original)
        setfield!(m,i,original[i])
    end
    for (name,value) in saved
        setfield!(context,name,value)
    end
    return nothing
end

# `GModel::adaptMesh` with `meshAll`: each pass builds the metric on the
# current mesh, installs it as the only background field and regenerates
# every dimension from the CAD model with the metric surface and volume
# algorithms (7), integration precision 1e-4 and no point sizes. It stops
# after `niter` passes, or after more than three when the element count
# changes by less than one percent. All options are restored afterwards.
# A failed pass restores the mesh, its identities and options in full.
function _geo_exec_adapt_mesh_all!(m::GeoModel,context::_GeoNumericContext,caller,
                                   dim::Int,iterations::Int,build_field)
    isempty(m.discrete) || throw(ArgumentError(
        "$caller: meshAll regenerates from CAD and cannot remesh discrete entities. " *
        "Use meshAll = 0 to adapt their current simplices"))
    # Publication replaces the model fields. Detach the containers that
    # de-meshing empties in place so a failure can restore every reference.
    original=Any[getfield(m,i) for i in 1:fieldcount(GeoModel)]
    saved=Dict{Symbol,Any}(name=>getfield(context,name) for name in
        (:mesh,:mesh_node_owner,:mesh_parts,:mesh_part_rows,:mesh_geometry_parts,
         :mesh_node_parametric,:mesh_node_max,:mesh_element_max,
         :native_element_lookup_receipt))
    options=copy(context.option_numbers)
    try
        _adapt_detach!(m)
        context.mesh_part_rows=copy(context.mesh_part_rows)
        context.mesh_parts=copy(context.mesh_parts)
        context.mesh_node_parametric=copy(context.mesh_node_parametric)
        previous=0
        for pass in 1:max(iterations,1)
            field=build_field(context.mesh)
            for (name,value) in (("LcIntegrationPrecision",1e-4),("Algorithm",7.0),
                                 ("Algorithm3D",7.0),("MeshSizeFromPoints",0.0))
                context.option_numbers[("Mesh",0,name)]=value
            end
            _geo_delete_meshes!(m,context)
            Base.ScopedValues.with(_GEO_ADAPT_BACKGROUND=>field) do
                context.mesh,context.mesh_node_owner=_geo_mesh_model(m,dim,context)
            end
            mesh=context.mesh
            count=mesh isa Mesh ? size(mesh.segs,2)+size(mesh.tris,2)+size(mesh.tets,2) :
                  nnodes(mesh)
            pass>3 && abs(count-previous)<0.01*previous && break
            previous=count
        end
    catch
        _adapt_restore!(m,original,context,saved)
        rethrow()
    finally
        empty!(context.option_numbers)
        merge!(context.option_numbers,options)
    end
    return nothing
end

# Metric tensors use the packed (xx, yy, zz, xy, xz, yz) ordering throughout.
# Differentiate primitives exactly. For a general MathEval use centred
# differences at a scale appropriate for second derivatives, including the
# mixed entries, without clamping negative function values.
using ..SizeField: _MEProgram
const _AdaptScalar=Union{_AdaptPlane,_AdaptSphere,_MEProgram}
const _AdaptFrame=NTuple{3,_AdaptPoint}

@inline _adapt_jet(f::_AdaptPlane,p,h)=
    (_adot(f.normal,p)+f.offset,f.normal,ntuple(_->0.0,6))

function _adapt_jet(f::_AdaptSphere,p,h)
    d=p.-f.center
    r=hypot(d...)
    s=sign(f.radius)
    r==0 && return (-f.radius,(0.0,0.0,0.0),ntuple(_->0.0,6))
    x,y,z=n=d./r
    return s*r-f.radius,s.*n,(s/r).*(1-x*x,1-y*y,1-z*z,-x*y,-x*z,-y*z)
end

function _adapt_math_value(f,p)
    v=try
        eval_matheval(f,p...,())
    catch err
        err isa Union{ArgumentError,DomainError,DivideError,OverflowError} || rethrow()
        throw(ArgumentError("AdaptMesh: invalid MathEval value at $p: $(sprint(showerror,err))"))
    end
    isfinite(v) || throw(ArgumentError("AdaptMesh: nonfinite MathEval value at $p"))
    return v
end

function _adapt_jet(f::_MEProgram,p,h)
    value(q)=_adapt_math_value(f,q)
    v=value(p)
    step=ntuple(i->max(h,8*eps(p[i])),3)
    shift(q,i,s)=Base.setindex(q,q[i]+s*step[i],i)
    plus=ntuple(i->value(shift(p,i,1))-v,3)
    minus=ntuple(i->value(shift(p,i,-1))-v,3)
    g=ntuple(i->(plus[i]-minus[i])/(2*step[i]),3)
    function mixed(i,j)
        a=shift(p,i,1);b=shift(p,i,-1)
        return ((value(shift(a,j,1))-value(shift(a,j,-1)))-
                (value(shift(b,j,1))-value(shift(b,j,-1))))/(4*step[i]*step[j])
    end
    diag=ntuple(i->(plus[i]+minus[i])/step[i]^2,3)
    H=(diag...,mixed(1,2),mixed(1,3),mixed(2,3))
    isfinite(v) && all(isfinite,g) && all(isfinite,H) || throw(ArgumentError(
        "AdaptMesh: nonfinite MathEval value or derivative near $p"))
    return v,g,H
end

struct _AdaptMetric
    mode::Int
    f::_AdaptScalar
    width::Float64
    negative_width::Float64
    hmin::Float64
    hmax::Float64
    points::Float64
    scale::Float64
end

struct _AdaptMetricField <: AbstractAnisoField
    metrics::Vector{_AdaptMetric}
    # An orthonormal frame restricts Hessians and gradients to the plane of
    # a 2-D mesh. A volume uses the full spatial derivatives.
    frame::Union{Nothing,_AdaptFrame}
    step::Float64
    growth::Float64
    cache::Dict{_AdaptPoint,Metric3}
end

@inline _adapt_mul(H,v)=(H[1]*v[1]+H[4]*v[2]+H[5]*v[3],
                          H[4]*v[1]+H[2]*v[2]+H[6]*v[3],
                          H[5]*v[1]+H[6]*v[2]+H[3]*v[3])
@inline _adapt_outer(n)=(n[1]^2,n[2]^2,n[3]^2,n[1]*n[2],n[1]*n[3],n[2]*n[3])

# Principal directions of H restricted to span(u,v). The half-angle
# formula avoids a dimension-dependent branch for repeated eigenvalues.
function _adapt_principal(H,u,v)
    a=_adot(u,_adapt_mul(H,u))
    b=_adot(v,_adapt_mul(H,v))
    c=_adot(v,_adapt_mul(H,u))
    c==0 && return (a,b),(u,v)
    s,t=sincos(atan(2*c,a-b)/2)
    mid=(a+b)/2;r=hypot((a-b)/2,c)
    return (mid+r,mid-r),(t.*u.+s.*v,t.*v.-s.*u)
end

@inline _adapt_spectrum(H,::Nothing)=_sym3_eigh(H...)
function _adapt_spectrum(H,frame::_AdaptFrame)
    u,v,w=frame
    (a,b),(s,t)=_adapt_principal(H,u,v)
    return (a,b,1.0),(s,t,w)
end

@inline function _adapt_spectral(values,axes,frame,lo,hi,scale)
    d=map(x->clamp(abs(x)*scale,lo,hi),values)
    return _metric_from_raw_axes(d[1],d[2],frame===nothing ? d[3] : 1.0,axes...)
end

# The Hessian scale equates the integrated metric volume to the requested
# number of unit equilateral simplices. Use one centroid per current cell
# and clamp the final (scaled) principal sizes to the requested bounds.
function _adapt_hessian_scale(m,f,frame,h,target)
    cells=frame===nothing ? m.tets : m.tris
    count=0.0
    for c in eachcol(cells)
        a,b,d=_apoint(m,c[1]),_apoint(m,c[2]),_apoint(m,c[3])
        cross=_across(b.-a,d.-a)
        if frame===nothing
            e=_apoint(m,c[4])
            p=(a.+b.+d.+e)./4
            units=abs(_adot(cross,e.-a))*sqrt(2.0)
        else
            p=(a.+b.+d)./3
            units=hypot(cross...)*2/sqrt(3.0)
        end
        _,_,H=_adapt_jet(f,p,h)
        values,_=_adapt_spectrum(H,frame)
        count+=units*prod(x->sqrt(clamp(abs(x),1e-24,1e24)),values)
    end
    scale=(target/count)^(frame===nothing ? 2/3 : 1.0)
    0<scale<Inf || throw(ArgumentError("AdaptMesh: invalid Hessian metric scale"))
    return scale
end

function _adapt_tensor(metric::_AdaptMetric,p,frame,step,growth)
    (;mode,f,width,negative_width,hmin,hmax,points,scale)=metric
    lo=inv(hmax)^2;hi=inv(hmin)^2
    value,g,H=_adapt_jet(f,p,step)
    if mode==2
        values,axes=_adapt_spectrum(H,frame)
        raw=map(x->clamp(abs(x),1e-24,1e24),values)
        return _adapt_spectral(raw,axes,frame,lo,hi,scale)
    end
    if frame!==nothing
        g=g.-_adot(g,frame[3]).*frame[3]
    end
    mag=hypot(g...)
    band=value<0 ? negative_width : width
    d=abs(value)
    if d>=band || mag==0 || mode==6
        # Isotropic size interpolation (6), or the coarse exterior.
        h=d>=band || mag==0 ? hmax : hmin+(hmax-hmin)*(d/band)
        v=inv(h)^2
        return Metric3(v,v,v,0.0,0.0,0.0)
    end
    n=g./mag
    if mode==1 || mode==3
        # Coupez normal size law. Frey augments it with the Hessian
        # weighted by the Laplacian and the requested circle resolution.
        normal=inv(hmin+(hmax-hmin)*(d/band))^2
        tensor=(lo,lo,lo,0.0,0.0,0.0).+(normal-lo).*_adapt_outer(n)
        mode==1 && return Metric3(tensor...)
        laplacian=H[1]+H[2]+H[3]
        if frame!==nothing
            laplacian-=_adot(frame[3],_adapt_mul(H,frame[3]))
        end
        augmented=tensor.+(laplacian*(points/(2pi))^2).*H
        values,axes=_adapt_spectrum(augmented,frame)
        return _adapt_spectral(values,axes,frame,lo,hi,inv(width))
    end
    # Eigen-direction metrics (4, 5). The shape operator is the tangential
    # projection of the Hessian divided by the gradient magnitude.
    normal=mode==4 ? hi*(1-d/band)+lo*(d/band) :
        inv(min(hmin+d*growth,hmax))^2
    tangential(k)=clamp((points/(2pi)*k/mag)^2,lo,hi)
    if frame!==nothing
        t=_aunit(_across(frame[3],n))
        k=_adot(t,_adapt_mul(H,t))
        return _metric_from_raw_axes(normal,tangential(k),1.0,n,t,frame[3])
    end
    ref=abs(n[1])<0.8 ? (1.0,0.0,0.0) : (0.0,1.0,0.0)
    u=_aunit(_across(ref,n));v=_across(n,u)
    (a,b),(s,t)=_adapt_principal(H,u,v)
    return _metric_from_raw_axes(normal,tangential(a),tangential(b),n,s,t)
end

function metric_at(field::_AdaptMetricField,x,y,z)
    p=(Float64(x),Float64(y),Float64(z))
    # This cache belongs to one serial adaptation, never to the global
    # levelset definitions. Bound its growth on deeply refined meshes.
    cached=get(field.cache,p,nothing)
    cached!==nothing && return cached
    tensor=_adapt_tensor(field.metrics[1],p,field.frame,field.step,field.growth)
    for i in 2:length(field.metrics)
        next=_adapt_tensor(field.metrics[i],p,field.frame,field.step,field.growth)
        tensor=intersection_conserve_mostaniso(tensor,next)
    end
    length(field.cache)>=131072 && empty!(field.cache)
    field.cache[p]=tensor
    return tensor
end

function _adapt_levelset_field(mesh,context,techniques,tags,params,caller)
    extent=maximum(axes(mesh.coords,1)) do i
        a,b=extrema(@view mesh.coords[i,:])
        b-a
    end
    0<extent<Inf || throw(ArgumentError("$caller: invalid mesh extent"))
    step=eps(Float64)^0.25*extent
    frame=if isempty(mesh.tets)
        a,b,c=map(i->_apoint(mesh,i),mesh.tris[:,1])
        u=_aunit(b.-a);w=_aunit(_across(u,c.-a))
        tol=256eps(Float64)*max(extent,maximum(abs,mesh.coords))
        all(i->abs(_adot(w,_apoint(mesh,i).-a))<=tol,mesh.tris) ||
            throw(ArgumentError("$caller: levelset adaptation in 2-D requires coplanar triangles"))
        (u,_across(w,u),w)
    end
    ratio=something(_geo_option_number(context,"Mesh",0,"SmoothRatio"),1.8)
    5 in techniques && !(1<=ratio<Inf) && throw(ArgumentError(
        "$caller: technique 5 requires Mesh.SmoothRatio >= 1"))
    metrics=_AdaptMetric[]
    for (mode,tag,p) in zip(techniques,tags,params)
        limit=mode in (1,2) ? 3 : mode==3 ? 4 : 5
        (length(p)==1 || 3<=length(p)<=limit) || throw(ArgumentError(
            "$caller: invalid parameter count for technique $mode"))
        p[1]>0 && (mode!=2 || isinteger(p[1])) || throw(ArgumentError(
            "$caller: expected a positive width or positive integer Hessian target"))
        hmin=length(p)>=3 ? p[2] : something(_geo_option_number(context,"Mesh",0,"MeshSizeMin"),0.0)
        hmax=length(p)>=3 ? p[3] : something(_geo_option_number(context,"Mesh",0,"MeshSizeMax"),1e22)
        0<hmin<=hmax && 0<inv(hmax)^2<=inv(hmin)^2<Inf || throw(ArgumentError(
            "$caller: supply positive finite size bounds (0 < lcmin <= lcmax)"))
        points=length(p)>=4 ? p[4] : 15.0
        negative=length(p)>=5 ? abs(p[5]) : p[1]
        points>0 && negative>0 || throw(ArgumentError(
            "$caller: circle resolution and interface widths must be positive"))
        f=context.levelsets[tag]
        scale=mode==2 ? _adapt_hessian_scale(mesh,f,frame,step,p[1]) : 1.0
        push!(metrics,_AdaptMetric(mode,f,p[1],negative,hmin,hmax,points,scale))
    end
    return _AdaptMetricField(metrics,frame,step,5 in techniques ? log(ratio) : 0.0,
                             Dict{_AdaptPoint,Metric3}())
end
