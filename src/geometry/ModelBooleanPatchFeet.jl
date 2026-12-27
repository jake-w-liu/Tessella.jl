# The feet of many points on one spline patch, for the traces of a Boolean. The hull of a
# knot span bounds the distance of its part of the patch from below, so only the spans
# next to a point are searched, each from its nearest sample by Gauss-Newton steps. (The
# projector of ModelNURBSProjectionSeeds.jl finds every extremum, as OpenCASCADE's does,
# and visits the whole patch for each point.)

struct _BrepPatchSpan
    lower::NTuple{2,Float64}
    upper::NTuple{2,Float64}
    box::NTuple{2,NTuple{3,Float64}}
    samples::Vector{Tuple{NTuple{2,Float64},NTuple{3,Float64}}}
end
struct _BrepPatchFeet
    patch::_ModelNURBSSurface
    spans::Vector{_BrepPatchSpan}
    bounds::Vector{Float64}                            # squared, of the current point
    scratch::NTuple{2,Vector{NTuple{4,Float64}}}
end

# The nonempty knot spans of a patch with the hulls of their poles, which hold the patch
# where the weights are positive.
function _brep_patch_hulls(patch::_ModelNURBSSurface)
    s=patch.surface;p,q=s.degree_u,s.degree_v;U,V=s.knots_u,s.knots_v
    out=Tuple{NTuple{2,Float64},NTuple{2,Float64},NTuple{3,Float64},NTuple{3,Float64}}[]
    for j in q+1:length(V)-q-1, i in p+1:length(U)-p-1
        U[i]<U[i+1] && V[j]<V[j+1] || continue
        lo=(Inf,Inf,Inf);hi=(-Inf,-Inf,-Inf)
        for b in j-q:j, a in i-p:i
            c=s.controls[a,b];lo=min.(lo,c);hi=max.(hi,c)
            s.weights[a,b]>0 || (lo=(-Inf,-Inf,-Inf);hi=.-lo)
        end
        push!(out,((U[i],V[j]),(U[i+1],V[j+1]),lo,hi))
    end
    return out
end

function _brep_patch_feet(sg)::_BrepPatchFeet
    domain=_model_nurbs_projection_domain(sg)
    lower,upper=domain===nothing ? _model_nurbs_patch_bounds(sg) : domain
    # kept while the operation runs
    layouts=_BREP_SPL_SPAN_LAYOUTS[]
    layouts===nothing && return _brep_make_patch_feet(sg.patch,lower,upper)
    lock(layouts.lock) do
        made=get!(()->Tuple{Vector{Float64},Vector{Float64},_BrepPatchFeet}[],layouts.feet,sg.patch)
        k=findfirst(x->x[1]==lower && x[2]==upper,made)
        k===nothing || return made[k][3]
        push!(made,(collect(lower),collect(upper),_brep_make_patch_feet(sg.patch,lower,upper)))
        return made[end][3]
    end
end

function _brep_make_patch_feet(patch,lower,upper)
    s=patch.surface
    spans=_BrepPatchSpan[]
    for (from,to,lo,hi) in _brep_patch_hulls(patch)
        a=max.(from,(lower[1],lower[2]));b=min.(to,(upper[1],upper[2]))
        all(a.<b) || continue
        nu,nv=s.degree_u+1,s.degree_v+1
        samples=[(uv=(a[1]+(b[1]-a[1])*(i/nu),a[2]+(b[2]-a[2])*(j/nv));(uv,_model_nurbs_patch_point(patch,uv...)))
                 for j in 0:nv for i in 0:nu]
        push!(spans,_BrepPatchSpan(a,b,(lo,hi),samples))
    end
    return _BrepPatchFeet(patch,spans,zeros(length(spans)),_model_nurbs_scratch(patch))
end

_brep_square(v)=v[1]*v[1]+v[2]*v[2]+v[3]*v[3]

# The nearest point of the patch to P: `(S,Su,Sv)` there and the parameters of the patch.
function _brep_patch_foot(feet::_BrepPatchFeet,P::NTuple{3,Float64})
    (;patch,spans,bounds,scratch)=feet
    for (k,span) in enumerate(spans)
        bounds[k]=_brep_square(max.(span.box[1].-P,P.-span.box[2],0.0))
    end
    best=Inf;found=((NaN,NaN,NaN),(1.0,0.0,0.0),(0.0,1.0,0.0),(NaN,NaN))
    while true
        k=argmin(bounds)
        bounds[k]<best || return found
        bounds[k]=Inf;span=spans[k]
        uv=argmin(((_,S),)->_brep_square(S.-P),span.samples)[1]
        S,Su,Sv=_model_nurbs_patch_d1(patch,uv[1],uv[2],scratch);d=_brep_square(S.-P)
        wide=span.upper.-span.lower
        for _ in 1:40
            r=P.-S;a,b,c=_b3dot(Su,Su),_b3dot(Su,Sv),_b3dot(Sv,Sv);x,y=_b3dot(r,Su),_b3dot(r,Sv)
            # at a border of the span only steps into it count
            u_held=uv[1]<=span.lower[1] && x<=0 || uv[1]>=span.upper[1] && x>=0
            v_held=uv[2]<=span.lower[2] && y<=0 || uv[2]>=span.upper[2] && y>=0
            det=a*c-b*b
            # at a pole one direction is lost, and what rounding leaves of it leads nowhere
            lu,lv=a*wide[1]^2,c*wide[2]^2
            u_held|=lu<=1e-20lv;v_held|=lv<=1e-20lu
            step=if u_held && v_held
                (0.0,0.0)
            elseif u_held || !v_held && det<=1e-12*a*c && c>=a
                (0.0,c>0 ? y/c : 0.0)
            elseif v_held || det<=1e-12*a*c
                (a>0 ? x/a : 0.0,0.0)
            else
                ((c*x-b*y)/det,(a*y-b*x)/det)
            end
            next=uv;best_d=d
            for _ in 1:8                               # shorter until it is nearer
                next=clamp.(uv.+step,span.lower,span.upper)
                T=_model_nurbs_patch_d1(patch,next[1],next[2],scratch);best_d=_brep_square(T[1].-P)
                best_d<=d && ((S,Su,Sv)=T;break)
                step=step./4
            end
            moved=abs.(next.-uv)
            best_d<=d || break
            d=best_d;uv=next
            all(moved.<=1e-15.*max.(1.0,abs.(uv))) && break
        end
        d<best && (best=d;found=(S,Su,Sv,uv))
    end
end

# The nearest point of a patch in the chart of its record: `(u,v,point)`.
function _brep_patch_project(sg,P)
    _BREP_SPL_SPAN_LAYOUTS[]===nothing && return _model_nurbs_surface_project(sg,P)
    S,_,_,uv=_brep_patch_foot(_brep_patch_feet(sg),P)
    return _model_nurbs_public_parameters(sg,uv[1],uv[2])...,S
end

# A patch as the partner of a traced section (`_brep_partner_field`): project P onto it
# and take the signed distance along the foot normal. The zero set is exactly the patch
# (P on S ⇒ foot≈P ⇒ f≈0); off-surface the field is a faithful signed distance, which is
# all the level-set tracer needs. A Newton step asks for the distance and the normal of
# one point: the last are kept.
mutable struct _BrepPatchField
    const sg::NamedTuple
    const turn::Float64
    const feet::_BrepPatchFeet
    last::NTuple{3,Float64}
    foot::Tuple{Float64,NTuple{3,Float64}}
end
function _brep_patch_field!(f::_BrepPatchField,P)
    P===f.last && return f.foot
    S,Su,Sv=_brep_patch_foot(f.feet,P)
    m=_b3cross(Su,Sv);l=_b3norm(m)
    # at a pole of the patch only its own normal is defined
    n=l>1e-12*_b3norm(Su)*_b3norm(Sv) ? _b3mul(m,f.turn/l) : _brep_projected_normal(f.sg,P)
    f.foot=(_b3dot(_b3(P,S),n),n);f.last=P
    return f.foot
end
_brep_projected_normal(sg,P)=(q=_model_nurbs_surface_project(sg,P);_brep_surface_normal(sg,q[1],q[2]))

# The chart direction (1 or 2) that a spline patch has lost at `uv`, where one of its
# sides is a single point (the nose of a revolved profile); 0 elsewhere.
function _brep_patch_collapsed(sg,uv)
    lo,hi=_model_nurbs_surface_bounds(sg)
    _,du,dv=_occ_surface_d1(sg,uv[1],uv[2])
    a,b=_b3norm(du)*(hi[1]-lo[1]),_b3norm(dv)*(hi[2]-lo[2])
    return a<=1e-7b ? 1 : b<=1e-7a ? 2 : 0
end
