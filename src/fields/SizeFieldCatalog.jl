# Extended Gmsh 4.15.2 field catalog. Included from SizeField after the core
# Distance/Threshold/Box/Ball/Cylinder/Frustum/Min/Max/Bounded types. Some
# geometry- or view-backed fields below intentionally expose native discrete
# constructors; the .geo builder rejects them until their required model context
# is available instead of pretending that a coordinate-only substitute is parity.

using ..Predicates: orient2, orient3, _two_diff_pair, _two_two_diff
using ..Elements: lagrange_nodes
using LinearAlgebra: SingularException

# ── Anisotropic metric ────────────────────────────────────────────────────────

"""Symmetric 3×3 metric `xᵀ M x`. Isotropic size `h` corresponds to `M = I / h²`."""
struct Metric3
    m11::Float64; m22::Float64; m33::Float64
    m12::Float64; m13::Float64; m23::Float64
    function Metric3(m11::Real,m22::Real,m33::Real,m12::Real,m13::Real,m23::Real)
        any(value -> value isa Bool,(m11,m22,m33,m12,m13,m23)) &&
            throw(ArgumentError("Metric3: entries must not be Bool"))
        values = try
            (Float64(m11),Float64(m22),Float64(m33),
             Float64(m12),Float64(m13),Float64(m23))
        catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("Metric3: entries must be Float64-representable"))
        end
        all(isfinite,values) || throw(ArgumentError("Metric3: entries must be finite"))
        _metric_positive_definite(values...) || throw(ArgumentError(
            "Metric3: matrix must be symmetric positive definite"))
        return new(values...)
    end
end

"""Return the isotropic metric `I / h²` for a finite, representable size `h`."""
function isotropic_metric(h::Real)
    hh=_positive_value(h,"isotropic_metric","h")
    ih=inv(hh); s=ih*ih
    (isfinite(s) && s>0) || throw(ArgumentError(
        "isotropic_metric: h=$hh is outside the representable metric range"))
    return Metric3(s,s,s,0.0,0.0,0.0)
end

@inline function _metric_quad(m::Metric3,x,y,z)
    return m.m11*x*x + m.m22*y*y + m.m33*z*z + 2*(m.m12*x*y + m.m13*x*z + m.m23*y*z)
end

@inline function _jacobi_rotation(app,aqq,apq)
    threshold=16eps(Float64)*sqrt(abs(app))*sqrt(abs(aqq))
    abs(apq)<=threshold && return (false,1.0,0.0)
    tau=(aqq-app)/(2*apq)
    t=tau>=0 ? 1/(tau+hypot(1,tau)) : -1/(-tau+hypot(1,tau))
    cosine=inv(sqrt(1+t*t))
    return (true,cosine,t*cosine)
end

@inline function _jacobi12(A::NTuple{6,Float64},V::NTuple{9,Float64})
    a11,a22,a33,a12,a13,a23=A
    changed,c,s=_jacobi_rotation(a11,a22,a12)
    changed || return A,V,false
    matrix=(c*c*a11-2s*c*a12+s*s*a22,
            s*s*a11+2s*c*a12+c*c*a22,a33,0.0,
            c*a13-s*a23,s*a13+c*a23)
    vectors=(c*V[1]-s*V[2],s*V[1]+c*V[2],V[3],
             c*V[4]-s*V[5],s*V[4]+c*V[5],V[6],
             c*V[7]-s*V[8],s*V[7]+c*V[8],V[9])
    return matrix,vectors,true
end

@inline function _jacobi13(A::NTuple{6,Float64},V::NTuple{9,Float64})
    a11,a22,a33,a12,a13,a23=A
    changed,c,s=_jacobi_rotation(a11,a33,a13)
    changed || return A,V,false
    matrix=(c*c*a11-2s*c*a13+s*s*a33,a22,
            s*s*a11+2s*c*a13+c*c*a33,
            c*a12-s*a23,0.0,s*a12+c*a23)
    vectors=(c*V[1]-s*V[3],V[2],s*V[1]+c*V[3],
             c*V[4]-s*V[6],V[5],s*V[4]+c*V[6],
             c*V[7]-s*V[9],V[8],s*V[7]+c*V[9])
    return matrix,vectors,true
end

@inline function _jacobi23(A::NTuple{6,Float64},V::NTuple{9,Float64})
    a11,a22,a33,a12,a13,a23=A
    changed,c,s=_jacobi_rotation(a22,a33,a23)
    changed || return A,V,false
    matrix=(a11,c*c*a22-2s*c*a23+s*s*a33,
            s*s*a22+2s*c*a23+c*c*a33,
            c*a12-s*a13,s*a12+c*a13,0.0)
    vectors=(V[1],c*V[2]-s*V[3],s*V[2]+c*V[3],
             V[4],c*V[5]-s*V[6],s*V[5]+c*V[6],
             V[7],c*V[8]-s*V[9],s*V[8]+c*V[9])
    return matrix,vectors,true
end

# At most `sweeps` cyclic Jacobi sweeps, stopping after the first that rotates
# nothing. One compiled copy serves every caller: the solver is a few hundred
# floating-point operations, so a call costs nothing beside it, while a copy
# inlined at each of the dozen uses per metric intersection made single
# functions with megabytes of compiler data.
function _jacobi_sweeps(A::NTuple{6,Float64},V::NTuple{9,Float64},sweeps::Int)
    for _ in 1:sweeps
        A,V,c12=_jacobi12(A,V)
        A,V,c13=_jacobi13(A,V)
        A,V,c23=_jacobi23(A,V)
        (c12||c13||c23) || break
    end
    return A,V
end

@noinline function _sym3_eigh(a11,a22,a33,a12,a13,a23)
    if a12==0 && a13==0 && a23==0
        return ((Float64(a11),Float64(a22),Float64(a33)),
                ((1.0,0.0,0.0),(0.0,1.0,0.0),(0.0,0.0,1.0)))
    end
    scale=max(abs(a11),abs(a22),abs(a33),abs(a12),abs(a13),abs(a23))
    scale==0 && return ((0.0,0.0,0.0),
                        ((1.0,0.0,0.0),(0.0,1.0,0.0),(0.0,0.0,1.0)))
    isfinite(scale) || throw(ArgumentError("metric eigensystem: non-finite matrix"))
    A=(Float64(a11/scale),Float64(a22/scale),Float64(a33/scale),
       Float64(a12/scale),Float64(a13/scale),Float64(a23/scale))
    V=(1.0,0.0,0.0,0.0,1.0,0.0,0.0,0.0,1.0)
    A,V=_jacobi_sweeps(A,V,12)
    values=(scale*A[1],scale*A[2],scale*A[3])
    spectral=max(abs(values[1]),abs(values[2]),abs(values[3]))
    if spectral>0 && minimum(abs,values)<=4096eps(Float64)*spectral
        return _sym3_eigh_high_precision(a11,a22,a33,a12,a13,a23)
    end
    vectors=((V[1],V[4],V[7]),(V[2],V[5],V[8]),(V[3],V[6],V[9]))
    return values,vectors
end

@noinline function _sym3_eigh_big(a11,a22,a33,a12,a13,a23;bits=256)
    return setprecision(BigFloat,bits) do
        A=BigFloat[BigFloat(a11) BigFloat(a12) BigFloat(a13);
                   BigFloat(a12) BigFloat(a22) BigFloat(a23);
                   BigFloat(a13) BigFloat(a23) BigFloat(a33)]
        V=fill(BigFloat(0),3,3)
        V[1,1]=V[2,2]=V[3,3]=BigFloat(1)
        tolerance=ldexp(BigFloat(1),36-bits)
        for _ in 1:80
            changed=false
            for (p,q) in ((1,2),(1,3),(2,3))
                app=A[p,p]; aqq=A[q,q]; apq=A[p,q]
                abs(apq)<=tolerance*sqrt(abs(app))*sqrt(abs(aqq)) && continue
                tau=(aqq-app)/(2apq)
                t=tau>=0 ? inv(tau+hypot(BigFloat(1),tau)) :
                           -inv(-tau+hypot(BigFloat(1),tau))
                cosine=inv(sqrt(1+t*t)); sine=t*cosine
                for k in 1:3
                    (k==p || k==q) && continue
                    akp=A[k,p]; akq=A[k,q]
                    A[k,p]=A[p,k]=cosine*akp-sine*akq
                    A[k,q]=A[q,k]=sine*akp+cosine*akq
                end
                A[p,p]=cosine*cosine*app-2sine*cosine*apq+sine*sine*aqq
                A[q,q]=sine*sine*app+2sine*cosine*apq+cosine*cosine*aqq
                A[p,q]=A[q,p]=0
                for k in 1:3
                    vkp=V[k,p]; vkq=V[k,q]
                    V[k,p]=cosine*vkp-sine*vkq
                    V[k,q]=sine*vkp+cosine*vkq
                end
                changed=true
            end
            changed || break
        end
        values=(A[1,1],A[2,2],A[3,3])
        vectors=((V[1,1],V[2,1],V[3,1]),
                 (V[1,2],V[2,2],V[3,2]),
                 (V[1,3],V[2,3],V[3,3]))
        return values,vectors
    end
end

function _sym3_eigh_high_precision(a11,a22,a33,a12,a13,a23)
    values,vectors=_sym3_eigh_big(a11,a22,a33,a12,a13,a23)
    tofloat(value)=begin
        result=Float64(value)
        result==0 && !iszero(value) ?
            (signbit(value) ? -nextfloat(0.0) : nextfloat(0.0)) : result
    end
    return map(tofloat,values),map(v->map(Float64,v),vectors)
end

function _metric_spectrum_certified(m::Metric3,values,vectors)
    all(value->isfinite(value) && value>0,values) || return false
    all(vector->all(isfinite,vector),vectors) || return false
    bits=max(maximum(precision,values),maximum(v->maximum(precision,v),vectors))
    # Rational(BigFloat) scales through ldexp in the current precision. Retain
    # every held mantissa bit before forming exact dyadic residuals.
    return setprecision(BigFloat,bits) do
        R=Rational{BigInt};tolerance=R(BigInt(1),BigInt(1)<<80)
        matrix=((R(m.m11),R(m.m12),R(m.m13)),
                (R(m.m12),R(m.m22),R(m.m23)),
                (R(m.m13),R(m.m23),R(m.m33)))
        axes=map(vector->map(R,vector),vectors)
        for index in 1:3
            vector=axes[index]
            abs(sum(abs2,vector)-1)<=tolerance || return false
            for other in 1:index-1
                abs(sum(vector[k]*axes[other][k] for k in 1:3))<=tolerance || return false
            end
            eigenvalue=R(values[index])
            residual=sum(abs(sum(matrix[row][column]*vector[column] for column in 1:3)-
                eigenvalue*vector[row]) for row in 1:3)
            residual<=tolerance*eigenvalue*maximum(abs,vector) || return false
        end
        return true
    end
end

@noinline function _metric_big_spectrum(m::Metric3)
    for bits in (256,512,1024,2048,4096,8192)
        values,vectors=_sym3_eigh_big(m.m11,m.m22,m.m33,m.m12,m.m13,m.m23;bits)
        _metric_spectrum_certified(m,values,vectors) && return values,vectors
    end
    throw(ErrorException("metric eigensystem: positive spectrum could not be certified"))
end

@noinline function _metric_eigenvalues_precise(m::Metric3)
    values,_=_metric_big_spectrum(m)
    return _sort3(map(Float64,values))
end

@noinline function _metric_principal_sizes_big(m::Metric3)
    values,_=_metric_big_spectrum(m)
    return setprecision(BigFloat,256) do
        map(value->Float64(inv(sqrt(value))),values)
    end
end

@noinline function _metric_from_big_spectrum(values,vectors)
    bits=max(256,maximum(precision,values),maximum(v->maximum(precision,v),vectors))
    return setprecision(BigFloat,bits) do
        entry(i,j)=sum(values[k]*vectors[k][i]*vectors[k][j] for k in 1:3)
        Metric3(Float64(entry(1,1)),Float64(entry(2,2)),Float64(entry(3,3)),
                Float64(entry(1,2)),Float64(entry(1,3)),Float64(entry(2,3)))
    end
end

function _metric_cholesky_components(a,b,c,d,e,f)::Union{Nothing,NTuple{6,Float64}}
    all(isfinite,(a,b,c,d,e,f)) || return nothing
    (a>0 && b>0 && c>0) || return nothing
    l11=sqrt(a); l21=d/l11; l31=e/l11
    l21sq=l21*l21
    r22=b-l21sq
    # Once a Schur complement loses roughly half the Float64 significand, its
    # square root is not accurate enough for directional length certificates.
    # Reconstruct those uncommon, ill-conditioned factors from exact dyadics.
    guard=sqrt(eps(Float64))
    uncertain22=max(abs(b),abs(l21sq))>0 &&
                abs(r22)<=guard*max(abs(b),abs(l21sq))
    if r22>0 && !uncertain22
        product=l31*l21; numerator=f-product
        uncertain32=max(abs(f),abs(product))>0 &&
                    abs(numerator)<=guard*max(abs(f),abs(product))
        l22=sqrt(r22); l32=numerator/l22
        l31sq=l31*l31; l32sq=l32*l32
        r33=c-l31sq-l32sq
        uncertain33=max(abs(c),abs(l31sq)+abs(l32sq))>0 &&
                    abs(r33)<=guard*max(abs(c),abs(l31sq)+abs(l32sq))
        if r33>0 && !uncertain32 && !uncertain33
            result=(l11,l21,l22,l31,l32,sqrt(r33))
            all(isfinite,result) && return result
        end
    end
    return _metric_positive_definite(a,b,c,d,e,f) ?
           _metric_cholesky_exact(a,b,c,d,e,f) : nothing
end

@inline function _sort3(v::NTuple{3,Float64})
    a,b,c=v
    a>b && ((a,b)=(b,a)); b>c && ((b,c)=(c,b)); a>b && ((a,b)=(b,a))
    return (a,b,c)
end
"""Return the three eigenvalues of `m` in ascending order."""
function metric_eigenvalues(m::Metric3)
    m.m12==0 && m.m13==0 && m.m23==0 && return _sort3((m.m11,m.m22,m.m33))
    λ,_=_sym3_eigh(m.m11,m.m22,m.m33,m.m12,m.m13,m.m23)
    (!all(isfinite,λ) || minimum(λ)<=4096eps(Float64)*maximum(abs,λ)) &&
        return _metric_eigenvalues_precise(m)
    return _sort3(λ)
end

"""Return the smallest directional size `1 / √λₘₐₓ` represented by `m`."""
function metric_size(m::Metric3)
    λ=metric_eigenvalues(m)
    h=minimum(λ)>0 && isfinite(maximum(λ)) ? inv(sqrt(maximum(λ))) :
        minimum(_metric_principal_sizes_big(m))
    (isfinite(h) && h>0) || throw(ArgumentError("metric_size: size is not representable (λ=$λ)"))
    return h
end

function _metric_coarsest_size(m::Metric3)
    λ=metric_eigenvalues(m);smallest=minimum(λ)
    return isfinite(smallest) && smallest>=floatmin(Float64) ? inv(sqrt(smallest)) :
        maximum(_metric_principal_sizes_big(m))
end

@noinline function _metric_aniso_cap_extreme(m::Metric3,amax)
    values,vectors=_metric_big_spectrum(m)
    return setprecision(BigFloat,max(256,maximum(precision,values))) do
        smallest=argmin(values);cap=values[smallest]*BigFloat(amax)^2
        maximum(values)<=cap && return m
        bounded=ntuple(i->i==smallest ? values[i] : min(values[i],cap),3)
        return _metric_from_big_spectrum(bounded,vectors)
    end
end

function metric_from_axes(λ1,λ2,λ3,v1,v2,v3)
    # M = Σ λ_i v_i v_iᵀ with unit axes
    n1=_norm3(v1); n2=_norm3(v2); n3=_norm3(v3)
    (n1>0 && n2>0 && n3>0) || throw(ArgumentError("metric_from_axes: axes must have positive length"))
    e1=ntuple(i->v1[i]/n1,3); e2=ntuple(i->v2[i]/n2,3); e3=ntuple(i->v3[i]/n3,3)
    tol=1024eps(Float64)
    (abs(_dot3(e1,e2))<=tol && abs(_dot3(e1,e3))<=tol && abs(_dot3(e2,e3))<=tol) ||
        throw(ArgumentError("metric_from_axes: axes must be mutually orthogonal"))
    a=_positive_value(λ1,"metric_from_axes","λ1")
    b=_positive_value(λ2,"metric_from_axes","λ2")
    c=_positive_value(λ3,"metric_from_axes","λ3")
    m11=a*e1[1]*e1[1]+b*e2[1]*e2[1]+c*e3[1]*e3[1]
    m22=a*e1[2]*e1[2]+b*e2[2]*e2[2]+c*e3[2]*e3[2]
    m33=a*e1[3]*e1[3]+b*e2[3]*e2[3]+c*e3[3]*e3[3]
    m12=a*e1[1]*e1[2]+b*e2[1]*e2[2]+c*e3[1]*e3[2]
    m13=a*e1[1]*e1[3]+b*e2[1]*e2[3]+c*e3[1]*e3[3]
    m23=a*e1[2]*e1[3]+b*e2[2]*e2[3]+c*e3[2]*e3[3]
    return Metric3(m11,m22,m33,m12,m13,m23)
end

"""
    metric_aniso_cap(m::Metric3, aniso_max) -> Metric3

Bound `m`'s physical anisotropy `hmax/hmin = sqrt(λmax/λmin)` — `Mesh.AnisoMax`
in the BGM metric — to `aniso_max` by coarsening the over-fine directions:
eigenvalues larger than `λmin·aniso_max²` are clamped down to that cap while
`λmin` is unchanged, so the capped metric never exceeds the coarsest
requested size and never refines. Returns `m` unchanged when `aniso_max` is
non-finite, `<= 0` or `>= 1e33` (the upstream unbounded default), when
`λmin <= 0` (the positive-definiteness check stays with callers), or when `m`
is already within the bound.
"""
function metric_aniso_cap(m::Metric3,aniso_max::Real)
    amax=Float64(aniso_max)
    (isfinite(amax) && amax>0 && amax<1e33) || return m
    values,vectors=_sym3_eigh(m.m11,m.m22,m.m33,m.m12,m.m13,m.m23)
    (any(!isfinite,values) || minimum(values)<floatmin(Float64) ||
        minimum(values)<=4096eps(Float64)*maximum(abs,values)) &&
        return _metric_aniso_cap_extreme(m,amax)
    order=sortperm(collect(values))
    λmin=values[order[1]]
    λmin>0 || return m
    cap=λmin*amax*amax
    values[order[3]]<=cap && return m
    return metric_from_axes(λmin,min(values[order[2]],cap),
                            min(values[order[3]],cap),
                            vectors[order[1]],vectors[order[2]],
                            vectors[order[3]])
end

function _metric_from_raw_axes(λ1::Float64,λ2::Float64,λ3::Float64,
                               v1::NTuple{3,Float64},v2::NTuple{3,Float64},
                               v3::NTuple{3,Float64})::Metric3
    m11=λ1*v1[1]^2+λ2*v2[1]^2+λ3*v3[1]^2
    m22=λ1*v1[2]^2+λ2*v2[2]^2+λ3*v3[2]^2
    m33=λ1*v1[3]^2+λ2*v2[3]^2+λ3*v3[3]^2
    m12=λ1*v1[1]*v1[2]+λ2*v2[1]*v2[2]+λ3*v3[1]*v3[2]
    m13=λ1*v1[1]*v1[3]+λ2*v2[1]*v2[3]+λ3*v3[1]*v3[3]
    m23=λ1*v1[2]*v1[3]+λ2*v2[2]*v2[3]+λ3*v3[2]*v3[3]
    return Metric3(m11,m22,m33,m12,m13,m23)
end

@inline _metric_matrix(m::Metric3) =
    (m.m11,m.m12,m.m13, m.m12,m.m22,m.m23, m.m13,m.m23,m.m33)
@inline _transpose3(a::NTuple{9,Float64}) =
    (a[1],a[4],a[7], a[2],a[5],a[8], a[3],a[6],a[9])
@inline function _mul3(a::NTuple{9,Float64},b::NTuple{9,Float64})
    return (a[1]*b[1]+a[2]*b[4]+a[3]*b[7],
            a[1]*b[2]+a[2]*b[5]+a[3]*b[8],
            a[1]*b[3]+a[2]*b[6]+a[3]*b[9],
            a[4]*b[1]+a[5]*b[4]+a[6]*b[7],
            a[4]*b[2]+a[5]*b[5]+a[6]*b[8],
            a[4]*b[3]+a[5]*b[6]+a[6]*b[9],
            a[7]*b[1]+a[8]*b[4]+a[9]*b[7],
            a[7]*b[2]+a[8]*b[5]+a[9]*b[8],
            a[7]*b[3]+a[8]*b[6]+a[9]*b[9])
end
@inline function _symmetric_metric(a::NTuple{9,Float64})
    return Metric3(a[1],a[5],a[9],(a[2]+a[4])/2,(a[3]+a[7])/2,(a[6]+a[8])/2)
end

"""
    intersection_alauzet(m1, m2) -> Metric3

Return the symmetric-positive-definite metric intersection obtained by a
generalized eigendecomposition. The result is independently certifiable in the
Loewner order: it dominates both input metrics in every direction.
"""
function intersection_alauzet(m1::Metric3, m2::Metric3)
    m1==m2 && return m1
    # Avoid rebuilding a metric only after a guarded or exact certificate. A
    # bare floating generalized ratio of one can be a false positive for a
    # nearly singular residual at the top of the Float64 range.
    _metric_dominates(m1,m2) && return m1
    _metric_dominates(m2,m1) && return m2
    diagonal1=(m1.m12==0 && m1.m13==0 && m1.m23==0)
    diagonal2=(m2.m12==0 && m2.m13==0 && m2.m23==0)
    if diagonal1 && diagonal2
        return Metric3(max(m1.m11,m2.m11),max(m1.m22,m2.m22),max(m1.m33,m2.m33),
                       0.0,0.0,0.0)
    end
    # Normalize both metrics by the same exact power of two. This prevents the
    # Cholesky/generalized-eigen reconstruction from overflowing when the
    # representable answer lies near `floatmax`.
    scale=max(abs(m1.m11),abs(m1.m22),abs(m1.m33),abs(m1.m12),abs(m1.m13),abs(m1.m23),
              abs(m2.m11),abs(m2.m22),abs(m2.m33),abs(m2.m12),abs(m2.m13),abs(m2.m23))
    exponent2=exponent(scale)
    a=_metric_ldexp(m1,-exponent2)
    b=_metric_ldexp(m2,-exponent2)
    if a===nothing || b===nothing
        return _metric_boundary_upper(nothing,m1,m2)
    end
    reduced_result=try
        _intersection_alauzet_core(a::Metric3,b::Metric3)
    catch err
        err isa InterruptException && rethrow()
        err isa ArgumentError || rethrow()
        return _metric_boundary_upper(nothing,m1,m2)
    end
    result=_metric_ldexp(reduced_result,exponent2)
    result===nothing && return _metric_boundary_upper(nothing,m1,m2)
    return _inflate_to_dominate(result::Metric3,m1,m2)
end

function _intersection_alauzet_core(m1::Metric3,m2::Metric3)
    l11,l21,l22,l31,l32,l33=_metric_cholesky_components(
        m1.m11,m1.m22,m1.m33,m1.m12,m1.m13,m1.m23)::NTuple{6,Float64}
    invL=(inv(l11),0.0,0.0,
          -l21/(l11*l22),inv(l22),0.0,
          (l21*l32-l31*l22)/(l11*l22*l33),-l32/(l22*l33),inv(l33))
    reduced=_mul3(_mul3(invL,_metric_matrix(m2)),_transpose3(invL))
    c=_symmetric_metric(reduced)
    λ,Q=_sym3_eigh(c.m11,c.m22,c.m33,c.m12,c.m13,c.m23)
    q=(Q[1][1],Q[2][1],Q[3][1],
       Q[1][2],Q[2][2],Q[3][2],
       Q[1][3],Q[2][3],Q[3][3])
    d=(max(1.0,λ[1]),0.0,0.0, 0.0,max(1.0,λ[2]),0.0,
       0.0,0.0,max(1.0,λ[3]))
    reduced_intersection=_mul3(_mul3(q,d),_transpose3(q))
    L=(l11,0.0,0.0, l21,l22,0.0, l31,l32,l33)
    return _symmetric_metric(_mul3(_mul3(L,reduced_intersection),_transpose3(L)))
end

function intersection_conserve_m1(m1::Metric3, m2::Metric3)
    _metric_dominates(m1,m2) && return m1
    _metric_dominates(m2,m1) && return m2
    _,V=_sym3_eigh(m1.m11,m1.m22,m1.m33,m1.m12,m1.m13,m1.m23)
    v1,v2,v3=V
    n1=_norm3(v1); n2=_norm3(v2); n3=_norm3(v3)
    (n1>0 && n2>0 && n3>0) || return intersection_alauzet(m1,m2)
    e1=ntuple(i->v1[i]/n1,3); e2=ntuple(i->v2[i]/n2,3); e3=ntuple(i->v3[i]/n3,3)
    l0=max(_metric_quad(m1,e1...),_metric_quad(m2,e1...))
    l1=max(_metric_quad(m1,e2...),_metric_quad(m2,e2...))
    l2=max(_metric_quad(m1,e3...),_metric_quad(m2,e3...))
    candidate=try
        metric_from_axes(l0,l1,l2,e1,e2,e3)
    catch err
        err isa InterruptException && rethrow()
        err isa ArgumentError || rethrow()
        return _metric_boundary_upper(nothing,m1,m2)
    end
    return _inflate_to_dominate(candidate,m1,m2)
end

function intersection_conserve_mostaniso(m1::Metric3, m2::Metric3)
    λ1=metric_eigenvalues(m1); λ2=metric_eigenvalues(m2)
    r1=minimum(λ1)/maximum(λ1); r2=minimum(λ2)/maximum(λ2)
    return r1<r2 ? intersection_conserve_m1(m1,m2) : intersection_conserve_m1(m2,m1)
end

@inline function _metric_dominates(a::Metric3,b::Metric3)
    a==b && return true
    if a.m12==0 && a.m13==0 && a.m23==0 &&
       b.m12==0 && b.m13==0 && b.m23==0
        return a.m11>=b.m11 && a.m22>=b.m22 && a.m33>=b.m33
    end
    # A floating generalized eigenvalue is not a one-sided certificate at high
    # condition number. The outward interval check is allocation-free and can
    # only accept when every exact residual principal minor is nonnegative.
    return _metric_interval_dominates(a,b)
end

@inline function _metric_residual_sdd_guarded(a::Metric3,b::Metric3)
    d1=a.m11-b.m11; d2=a.m22-b.m22; d3=a.m33-b.m33
    u=a.m12-b.m12; v=a.m13-b.m13; w=a.m23-b.m23
    all(isfinite,(d1,d2,d3,u,v,w)) || return false
    factor=1+64sqrt(eps(Float64))
    return _metric_sdd_row(d1,u,v,factor) && _metric_sdd_row(d2,u,w,factor) &&
           _metric_sdd_row(d3,v,w,factor)
end

@inline function _metric_sdd_row(diagonal,x,y,factor)
    diagonal>=0 || return false
    off=abs(x)+abs(y)
    isfinite(off) || return false
    off==0 && return true
    return diagonal>=factor*off
end

function _metric_generalized_min(a::Metric3,b::Metric3)
    l11,l21,l22,l31,l32,l33=_metric_cholesky_components(
        b.m11,b.m22,b.m33,b.m12,b.m13,b.m23)::NTuple{6,Float64}
    invL=(inv(l11),0.0,0.0,
          -l21/(l11*l22),inv(l22),0.0,
          (l21*l32-l31*l22)/(l11*l22*l33),-l32/(l22*l33),inv(l33))
    reduced=_mul3(_mul3(invL,_metric_matrix(a)),_transpose3(invL))
    all(isfinite,reduced) || return -Inf
    values,_=_sym3_eigh(reduced[1],reduced[5],reduced[9],
                        (reduced[2]+reduced[4])/2,
                        (reduced[3]+reduced[7])/2,
                        (reduced[6]+reduced[8])/2)
    return minimum(values)
end

# Gmsh's `intersection` has two source-visible numerical quirks: it stores the
# lower triangle of `inv(m1) * m2` back into an SMetric3 before diagonalizing,
# and it assumes the resulting Euclidean eigenvectors are the metric axes. Keep
# this behavior private to field scalar overloads that require exact 4.15.2
# parity; the public Alauzet helper retains Tessella's certified Loewner-upper
# contract.
function _gmsh_metric_intersection_core(m1::Metric3,m2::Metric3,
                                                proportional_shortcut::Bool)
    chol=_metric_cholesky_components(
        m1.m11,m1.m22,m1.m33,m1.m12,m1.m13,m1.m23)
    chol===nothing && return nothing
    l11,l21,l22,l31,l32,l33=chol::NTuple{6,Float64}
    invL=(inv(l11),0.0,0.0,
          -l21/(l11*l22),inv(l22),0.0,
          (l21*l32-l31*l22)/(l11*l22*l33),-l32/(l22*l33),inv(l33))
    all(isfinite,invL) || return nothing
    inverse=_mul3(_transpose3(invL),invL)
    product=_mul3(inverse,_metric_matrix(m2))
    all(isfinite,product) || return nothing
    # SMetric3::setMat visits rows in order, so the later lower-triangle values
    # overwrite the upper-triangle entries in packed symmetric storage.
    values,vectors=_sym3_eigh(product[1],product[5],product[9],
                              product[4],product[7],product[8])
    all(isfinite,values) || return nothing
    largest=max(values...);smallest=min(values...)
    if proportional_shortcut && largest!=0 && isfinite(largest) &&
       abs((largest-smallest)/largest)<1e-2
        return largest>=1 ? m2 : m1
    end
    weights=ntuple(i->max(_metric_quad(m1,vectors[i]...),
                          _metric_quad(m2,vectors[i]...)),3)
    all(isfinite,weights) || return nothing
    return try
        _metric_from_raw_axes(weights[1],weights[2],weights[3],
                              vectors[1],vectors[2],vectors[3])
    catch err
        err isa InterruptException && rethrow()
        err isa ArgumentError || rethrow()
        nothing
    end
end

function _gmsh_metric_intersection_impl(m1::Metric3,m2::Metric3,
                                                proportional_shortcut::Bool)
    scale=max(abs(m1.m11),abs(m1.m22),abs(m1.m33),abs(m1.m12),abs(m1.m13),abs(m1.m23),
              abs(m2.m11),abs(m2.m22),abs(m2.m33),abs(m2.m12),abs(m2.m13),abs(m2.m23))
    exponent2=exponent(scale)
    a=_metric_ldexp(m1,-exponent2);b=_metric_ldexp(m2,-exponent2)
    (a===nothing || b===nothing) && return intersection_alauzet(m1,m2)
    candidate=_gmsh_metric_intersection_core(a::Metric3,b::Metric3,
                                             proportional_shortcut)
    candidate===nothing && return intersection_alauzet(m1,m2)
    result=_metric_ldexp(candidate::Metric3,exponent2)
    return result===nothing ? intersection_alauzet(m1,m2) : result::Metric3
end

@inline _gmsh_metric_intersection(m1::Metric3,m2::Metric3)=
    _gmsh_metric_intersection_impl(m1,m2,true)
@inline _gmsh_metric_intersection_alauzet(m1::Metric3,m2::Metric3)=
    _gmsh_metric_intersection_impl(m1,m2,false)

@inline function _metric_scale(m::Metric3,factor::Float64)
    return Metric3(factor*m.m11,factor*m.m22,factor*m.m33,
                   factor*m.m12,factor*m.m13,factor*m.m23)
end

@inline function _metric_ldexp(m::Metric3,power::Int)
    values=(ldexp(m.m11,power),ldexp(m.m22,power),ldexp(m.m33,power),
            ldexp(m.m12,power),ldexp(m.m13,power),ldexp(m.m23,power))
    all(isfinite,values) || return nothing
    return try
        Metric3(values...)
    catch err
        err isa InterruptException && rethrow()
        err isa ArgumentError || rethrow()
        nothing
    end
end

@inline _metric_rational(x::Float64)=Rational{BigInt}(x)
@inline _metric_rational(x::Rational{BigInt})=x

const _MetricInterval=NTuple{2,Float64}

@inline function _metric_iv_scaled(x::Float64,power::Int)::_MetricInterval
    value=ldexp(x,power)
    return ldexp(value,-power)==x ? (value,value) :
           (prevfloat(value),nextfloat(value))
end

@inline function _metric_iv_twosum(x::Float64,y::Float64)::_MetricInterval
    value=x+y
    residual=(x-(value-(value-x)))+(y-(value-x))
    return residual>0 ? (value,nextfloat(value)) :
           (residual<0 ? (prevfloat(value),value) : (value,value))
end

@inline function _metric_iv_sub(x::_MetricInterval,y::_MetricInterval)::_MetricInterval
    x[1]==x[2] && y[1]==y[2] && return _metric_iv_twosum(x[1],-y[1])
    return (prevfloat(x[1]-y[2]),nextfloat(x[2]-y[1]))
end
@inline _metric_iv_add(x::_MetricInterval,y::_MetricInterval) =
    (prevfloat(x[1]+y[1]),nextfloat(x[2]+y[2]))
@inline function _metric_iv_mul(x::_MetricInterval,y::_MetricInterval)::_MetricInterval
    p1=x[1]*y[1]; p2=x[1]*y[2]; p3=x[2]*y[1]; p4=x[2]*y[2]
    return (prevfloat(min(p1,p2,p3,p4)),nextfloat(max(p1,p2,p3,p4)))
end
@inline function _metric_iv_square(x::_MetricInterval)::_MetricInterval
    if x[1]<=0<=x[2]
        return (0.0,nextfloat(max(x[1]*x[1],x[2]*x[2])))
    end
    return (prevfloat(min(x[1]*x[1],x[2]*x[2])),
            nextfloat(max(x[1]*x[1],x[2]*x[2])))
end
@inline _metric_iv_minor(x,y,z)=_metric_iv_sub(_metric_iv_mul(x,y),
                                                _metric_iv_square(z))

# Allocation-free one-sided certificate. Every operation encloses its exact
# IEEE-dyadic value after a common power-of-two normalization; accepting the
# lower bounds of all seven principal minors therefore cannot produce a false
# Loewner-dominance result.
function _metric_interval_dominates(candidate::Metric3,input::Metric3)
    scale=max(abs(candidate.m11),abs(candidate.m22),abs(candidate.m33),
              abs(candidate.m12),abs(candidate.m13),abs(candidate.m23),
              abs(input.m11),abs(input.m22),abs(input.m33),
              abs(input.m12),abs(input.m13),abs(input.m23))
    power=-exponent(scale)
    a=_metric_iv_sub(_metric_iv_scaled(candidate.m11,power),
                     _metric_iv_scaled(input.m11,power))
    b=_metric_iv_sub(_metric_iv_scaled(candidate.m22,power),
                     _metric_iv_scaled(input.m22,power))
    c=_metric_iv_sub(_metric_iv_scaled(candidate.m33,power),
                     _metric_iv_scaled(input.m33,power))
    d=_metric_iv_sub(_metric_iv_scaled(candidate.m12,power),
                     _metric_iv_scaled(input.m12,power))
    e=_metric_iv_sub(_metric_iv_scaled(candidate.m13,power),
                     _metric_iv_scaled(input.m13,power))
    f=_metric_iv_sub(_metric_iv_scaled(candidate.m23,power),
                     _metric_iv_scaled(input.m23,power))
    a[1]>=0 && b[1]>=0 && c[1]>=0 || return false
    _metric_iv_minor(a,b,d)[1]>=0 && _metric_iv_minor(a,c,e)[1]>=0 &&
        _metric_iv_minor(b,c,f)[1]>=0 || return false
    determinant=_metric_iv_add(_metric_iv_mul(_metric_iv_mul(a,b),c),
        _metric_iv_mul((2.0,2.0),_metric_iv_mul(_metric_iv_mul(d,e),f)))
    determinant=_metric_iv_sub(determinant,_metric_iv_mul(a,_metric_iv_square(f)))
    determinant=_metric_iv_sub(determinant,_metric_iv_mul(b,_metric_iv_square(e)))
    determinant=_metric_iv_sub(determinant,_metric_iv_mul(c,_metric_iv_square(d)))
    return determinant[1]>=0
end

function _metric_exact_positive_definite(a::Float64,b::Float64,c::Float64,
                                         d::Float64,e::Float64,f::Float64)
    ra=Rational{BigInt}(a); rb=Rational{BigInt}(b); rc=Rational{BigInt}(c)
    rd=Rational{BigInt}(d); re=Rational{BigInt}(e); rf=Rational{BigInt}(f)
    ra>0 || return false
    ra*rb-rd*rd>0 || return false
    return ra*rb*rc+2rd*re*rf-ra*rf*rf-rb*re*re-rc*rd*rd>0
end

# Sound strict Sylvester certificate. The interval path is allocation-free;
# exact dyadic arithmetic settles only the rounding-indeterminate boundary.
@inline function _metric_positive_definite(a::Float64,b::Float64,c::Float64,
                                           d::Float64,e::Float64,f::Float64)::Bool
    all(isfinite,(a,b,c,d,e,f)) || return false
    (a>0 && b>0 && c>0) || return false
    # For a diagonal matrix these are the three eigenvalues. No products
    # are needed, even for subnormal entries or widely separated scales.
    d==0 && e==0 && f==0 && return true
    scale=max(abs(a),abs(b),abs(c),abs(d),abs(e),abs(f))
    power=-exponent(scale)
    ia=_metric_iv_scaled(a,power); ib=_metric_iv_scaled(b,power)
    ic=_metric_iv_scaled(c,power); id=_metric_iv_scaled(d,power)
    ie=_metric_iv_scaled(e,power); iff=_metric_iv_scaled(f,power)
    minor2=_metric_iv_minor(ia,ib,id)
    determinant=_metric_iv_add(_metric_iv_mul(_metric_iv_mul(ia,ib),ic),
        _metric_iv_mul((2.0,2.0),_metric_iv_mul(_metric_iv_mul(id,ie),iff)))
    determinant=_metric_iv_sub(determinant,_metric_iv_mul(ia,_metric_iv_square(iff)))
    determinant=_metric_iv_sub(determinant,_metric_iv_mul(ib,_metric_iv_square(ie)))
    determinant=_metric_iv_sub(determinant,_metric_iv_mul(ic,_metric_iv_square(id)))
    minor2[1]>0 && determinant[1]>0 && return true
    (minor2[2]<=0 || determinant[2]<=0) && return false
    return _metric_exact_positive_definite(a,b,c,d,e,f)
end

function _metric_cholesky_exact(a::Float64,b::Float64,c::Float64,
                                d::Float64,e::Float64,
                                f::Float64)::Union{Nothing,NTuple{6,Float64}}
    ra=Rational{BigInt}(a); rb=Rational{BigInt}(b); rc=Rational{BigInt}(c)
    rd=Rational{BigInt}(d); re=Rational{BigInt}(e); rf=Rational{BigInt}(f)
    l21=rd/ra; l31=re/ra
    d2=rb-l21*rd
    l32=(rf-l31*rd)/d2
    d3=rc-l31*re-l32*l32*d2
    (ra>0 && d2>0 && d3>0) || return nothing
    return setprecision(BigFloat,256) do
        s1=sqrt(BigFloat(ra)); s2=sqrt(BigFloat(d2)); s3=sqrt(BigFloat(d3))
        positive_float(value)=begin
            result=Float64(value)
            result==0 && value>0 ? nextfloat(0.0) : result
        end
        result=(positive_float(s1),Float64(BigFloat(l21)*s1),positive_float(s2),
                Float64(BigFloat(l31)*s1),Float64(BigFloat(l32)*s2),positive_float(s3))
        return all(isfinite,result) ? result : nothing
    end
end

# Exact IEEE-dyadic Loewner certificate for a symmetric 3x3 residual. All seven
# principal minors are nonnegative iff the residual is positive semidefinite.
function _metric_exact_dominates(candidate::Metric3,input::Metric3)
    a=_metric_rational(candidate.m11)-_metric_rational(input.m11)
    b=_metric_rational(candidate.m22)-_metric_rational(input.m22)
    c=_metric_rational(candidate.m33)-_metric_rational(input.m33)
    d=_metric_rational(candidate.m12)-_metric_rational(input.m12)
    e=_metric_rational(candidate.m13)-_metric_rational(input.m13)
    f=_metric_rational(candidate.m23)-_metric_rational(input.m23)
    a>=0 && b>=0 && c>=0 || return false
    a*b-d*d>=0 && a*c-e*e>=0 && b*c-f*f>=0 || return false
    return a*b*c+2*d*e*f-a*f*f-b*e*e-c*d*d>=0
end

@inline function _metric_midpoint(a::Float64,b::Float64)
    return signbit(a)==signbit(b) ? a+(b-a)/2 : a/2+b/2
end

function _metric_round_up(r::Rational{BigInt})
    r>0 || return nothing
    r<=_metric_rational(floatmax(Float64)) || return nothing
    value=Float64(r)
    _metric_rational(value)<r && (value=nextfloat(value))
    return isfinite(value) ? value : nothing
end

function _metric_centered_sdd(a::Metric3,b::Metric3)
    d=_metric_midpoint(a.m12,b.m12)
    e=_metric_midpoint(a.m13,b.m13)
    f=_metric_midpoint(a.m23,b.m23)
    rd=_metric_rational(d); re=_metric_rational(e); rf=_metric_rational(f)
    function diagonal(input::Metric3,which::Int)
        if which==1
            return _metric_rational(input.m11)+abs(rd-_metric_rational(input.m12))+
                   abs(re-_metric_rational(input.m13))
        elseif which==2
            return _metric_rational(input.m22)+abs(rd-_metric_rational(input.m12))+
                   abs(rf-_metric_rational(input.m23))
        end
        return _metric_rational(input.m33)+abs(re-_metric_rational(input.m13))+
               abs(rf-_metric_rational(input.m23))
    end
    r1=max(diagonal(a,1),diagonal(b,1))
    r2=max(diagonal(a,2),diagonal(b,2))
    r3=max(diagonal(a,3),diagonal(b,3))
    c1=_metric_round_up(r1); c1===nothing && return nothing
    c2=_metric_round_up(r2); c2===nothing && return nothing
    c3=_metric_round_up(r3); c3===nothing && return nothing
    candidate=try
        Metric3(c1::Float64,c2::Float64,c3::Float64,d,e,f)
    catch err
        err isa InterruptException && rethrow()
        err isa ArgumentError || rethrow()
        return nothing
    end
    return (_metric_exact_dominates(candidate,a) &&
            _metric_exact_dominates(candidate,b)) ? candidate : nothing
end

const _METRIC_BOUNDARY_PAIRS=((1,2),(1,3),(2,3))

@inline _metric_diagonal(m::Metric3,i::Int)=
    i==1 ? m.m11 : (i==2 ? m.m22 : m.m33)
@inline _metric_offdiagonal(m::Metric3,k::Int)=
    k==1 ? m.m12 : (k==2 ? m.m13 : m.m23)
@inline _metric_boundary_scaled(x::Float64)=ldexp(x,-1023)

function _metric_boundary_interval_disjoint(a::Metric3,b::Metric3,k::Int)
    i,j=_METRIC_BOUNDARY_PAIRS[k]
    F=_metric_rational(floatmax(Float64))
    ra=(F-_metric_rational(_metric_diagonal(a,i)))*
       (F-_metric_rational(_metric_diagonal(a,j)))
    rb=(F-_metric_rational(_metric_diagonal(b,i)))*
       (F-_metric_rational(_metric_diagonal(b,j)))
    delta=_metric_rational(_metric_offdiagonal(a,k))-
          _metric_rational(_metric_offdiagonal(b,k))
    distance2=delta*delta
    excess=distance2-ra-rb
    return distance2>ra+rb && excess*excess>4ra*rb
end

function _metric_boundary_box(a::Metric3,b::Metric3)
    top=_metric_boundary_scaled(floatmax(Float64))
    function bounds(m::Metric3,k::Int)
        i,j=_METRIC_BOUNDARY_PAIRS[k]
        center=_metric_boundary_scaled(_metric_offdiagonal(m,k))
        ri=max(0.0,top-_metric_boundary_scaled(_metric_diagonal(m,i)))
        rj=max(0.0,top-_metric_boundary_scaled(_metric_diagonal(m,j)))
        radius=sqrt(ri*rj)
        return prevfloat(center-radius),nextfloat(center+radius)
    end
    ab=ntuple(k->bounds(a,k),3); bb=ntuple(k->bounds(b,k),3)
    lo=ntuple(k->max(ab[k][1],bb[k][1]),3)
    hi=ntuple(k->min(ab[k][2],bb[k][2]),3)
    return lo,hi
end

@inline function _metric_boundary_forces(m::Metric3,k::Int)
    i,j=_METRIC_BOUNDARY_PAIRS[k]
    F=floatmax(Float64)
    return _metric_diagonal(m,i)==F || _metric_diagonal(m,j)==F
end

function _metric_boundary_inverse_logdet(m::Metric3,y::NTuple{3,Float64},shift::Float64)
    top=_metric_boundary_scaled(floatmax(Float64))
    a=top-_metric_boundary_scaled(m.m11)+shift
    b=top-_metric_boundary_scaled(m.m22)+shift
    c=top-_metric_boundary_scaled(m.m33)+shift
    d=y[1]-_metric_boundary_scaled(m.m12)
    e=y[2]-_metric_boundary_scaled(m.m13)
    f=y[3]-_metric_boundary_scaled(m.m23)
    chol=_metric_cholesky_components(a,b,c,d,e,f)
    chol===nothing && return nothing
    l11,_,l22,_,_,l33=chol::NTuple{6,Float64}
    determinant=a*b*c+2*d*e*f-a*f*f-b*e*e-c*d*d
    (determinant>0 && isfinite(determinant)) || return nothing
    inverse=((b*c-f*f)/determinant,(a*c-e*e)/determinant,
             (a*b-d*d)/determinant,(e*f-c*d)/determinant,
             (d*f-b*e)/determinant,(d*e-a*f)/determinant)
    all(isfinite,inverse) || return nothing
    logdet=2*(log(l11)+log(l22)+log(l33))
    return isfinite(logdet) ? (logdet,inverse) : nothing
end

function _metric_boundary_barrier(a::Metric3,b::Metric3,
                                  y::NTuple{3,Float64},shift::Float64)
    va=_metric_boundary_inverse_logdet(a,y,shift); va===nothing && return nothing
    vb=_metric_boundary_inverse_logdet(b,y,shift); vb===nothing && return nothing
    loga,ga=va; logb,gb=vb
    a11,a22,a33,a12,a13,a23=ga
    b11,b22,b33,b12,b13,b23=gb
    gradient=(2*(a12+b12),2*(a13+b13),2*(a23+b23))
    K=(2*(a11*a22+a12*a12+b11*b22+b12*b12),
       2*(a11*a33+a13*a13+b11*b33+b13*b13),
       2*(a22*a33+a23*a23+b22*b33+b23*b23),
       2*(a11*a23+a13*a12+b11*b23+b13*b12),
       2*(a12*a23+a13*a22+b12*b23+b13*b22),
       2*(a12*a33+a13*a23+b12*b33+b13*b23))
    all(isfinite,gradient) && all(isfinite,K) || return nothing
    return (loga+logb,gradient,K)
end

function _metric_boundary_newton(K::NTuple{6,Float64},gradient::NTuple{3,Float64},
                                 fixed::NTuple{3,Bool})
    a,b,c,d,e,f=K; g1,g2,g3=gradient
    fixed[1] && ((a,d,e,g1)=(1.0,0.0,0.0,0.0))
    fixed[2] && ((b,d,f,g2)=(1.0,0.0,0.0,0.0))
    fixed[3] && ((c,e,f,g3)=(1.0,0.0,0.0,0.0))
    chol=_metric_cholesky_components(a,b,c,d,e,f)
    chol===nothing && return nothing
    l11,l21,l22,l31,l32,l33=chol::NTuple{6,Float64}
    z1=g1/l11; z2=(g2-l21*z1)/l22; z3=(g3-l31*z1-l32*z2)/l33
    x3=z3/l33; x2=(z2-l32*x3)/l22; x1=(z1-l21*x2-l31*x3)/l11
    step=(x1,x2,x3)
    return all(isfinite,step) ? step : nothing
end

@inline function _metric_boundary_clamp(y,lo,hi,fixed,forced)
    return ntuple(k->fixed[k] ? forced[k] : clamp(y[k],lo[k],hi[k]),3)
end

function _metric_boundary_optimize(a,b,initial,shift,lo,hi,fixed,forced)
    y=_metric_boundary_clamp(initial,lo,hi,fixed,forced)
    current=_metric_boundary_barrier(a,b,y,shift)
    current===nothing && return nothing
    for _ in 1:30
        objective,gradient,K=current
        step=_metric_boundary_newton(K,gradient,fixed); step===nothing && return y
        ascent=gradient[1]*step[1]+gradient[2]*step[2]+gradient[3]*step[3]
        (isfinite(ascent) && ascent>16eps(Float64)) || return y
        alpha=1.0; accepted=false
        for _ in 1:40
            # explicit tuples: closures over the reassigned `y`, `alpha`, and
            # `trial` boxed all three
            raw_trial=(y[1]+alpha*step[1],y[2]+alpha*step[2],y[3]+alpha*step[3])
            trial=_metric_boundary_clamp(raw_trial,lo,hi,fixed,forced)
            displacement=(trial[1]-y[1],trial[2]-y[2],trial[3]-y[3])
            directional=gradient[1]*displacement[1]+gradient[2]*displacement[2]+
                        gradient[3]*displacement[3]
            if directional>0
                value=_metric_boundary_barrier(a,b,trial,shift)
                if value!==nothing && value[1]>=objective+1e-4*directional
                    y=trial; current=value; accepted=true; break
                end
            end
            alpha*=0.5
        end
        accepted || return y
    end
    return y
end

function _metric_boundary_candidate(y,a::Metric3,b::Metric3)
    values=(ldexp(y[1],1023),ldexp(y[2],1023),ldexp(y[3],1023))
    all(isfinite,values) || return nothing
    candidate=try
        Metric3(floatmax(Float64),floatmax(Float64),floatmax(Float64),values...)
    catch err
        err isa InterruptException && rethrow()
        err isa ArgumentError || rethrow()
        return nothing
    end
    return _metric_exact_dominates(candidate,a) && _metric_exact_dominates(candidate,b) ?
           candidate : nothing
end

function _metric_fixed_diagonal_search(a::Metric3,b::Metric3)
    for k in 1:3
        _metric_boundary_interval_disjoint(a,b,k) && return nothing,:impossible
    end
    box_lo,box_hi=_metric_boundary_box(a,b)
    (box_lo[1]>box_hi[1] || box_lo[2]>box_hi[2] || box_lo[3]>box_hi[3]) &&
        return nothing,:search
    fixed=ntuple(k->_metric_boundary_forces(a,k)||_metric_boundary_forces(b,k),3)
    forced=ntuple(3) do k
        source=_metric_boundary_forces(a,k) ? a : b
        _metric_boundary_scaled(_metric_offdiagonal(source,k))
    end
    # distinct names: reassigning `lo`/`hi` captured by the closures boxed them
    lo=ntuple(k->fixed[k] ? forced[k] : box_lo[k],3)
    hi=ntuple(k->fixed[k] ? forced[k] : box_hi[k],3)
    offa=ntuple(k->_metric_boundary_scaled(_metric_offdiagonal(a,k)),3)
    offb=ntuple(k->_metric_boundary_scaled(_metric_offdiagonal(b,k)),3)
    starts=(ntuple(k->_metric_midpoint(lo[k],hi[k]),3),
            ntuple(k->clamp(_metric_midpoint(offa[k],offb[k]),lo[k],hi[k]),3),
            ntuple(k->clamp(offa[k],lo[k],hi[k]),3),
            ntuple(k->clamp(offb[k],lo[k],hi[k]),3))
    for start in starts
        y=_metric_boundary_clamp(start,lo,hi,fixed,forced)
        candidate=_metric_boundary_candidate(y,a,b)
        candidate===nothing || return candidate,:ok
        completed=true
        for k in 0:58
            next=_metric_boundary_optimize(a,b,y,ldexp(8.0,-k),lo,hi,fixed,forced)
            if next===nothing; completed=false; break; end
            y=next
        end
        completed || continue
        next=_metric_boundary_optimize(a,b,y,0.0,lo,hi,fixed,forced)
        next===nothing || (y=next)
        candidate=_metric_boundary_candidate(y,a,b)
        candidate===nothing || return candidate,:ok
    end
    return nothing,:search
end

function _metric_boundary_upper(candidate::Union{Nothing,Metric3},a::Metric3,b::Metric3)
    if candidate!==nothing
        current=candidate::Metric3
        (_metric_exact_dominates(current,a) && _metric_exact_dominates(current,b)) &&
            return current
        for _ in 1:16
            d1=nextfloat(current.m11); d2=nextfloat(current.m22)
            d3=nextfloat(current.m33)
            (isfinite(d1) || isfinite(d2) || isfinite(d3)) || break
            d1=isfinite(d1) ? d1 : current.m11
            d2=isfinite(d2) ? d2 : current.m22
            d3=isfinite(d3) ? d3 : current.m33
            current=Metric3(d1,d2,d3,current.m12,current.m13,current.m23)
            (_metric_exact_dominates(current,a) &&
             _metric_exact_dominates(current,b)) && return current
        end
    end
    sdd=_metric_centered_sdd(a,b)
    sdd===nothing || return sdd
    maximal=Metric3(floatmax(Float64),floatmax(Float64),floatmax(Float64),0.0,0.0,0.0)
    (_metric_exact_dominates(maximal,a) && _metric_exact_dominates(maximal,b)) &&
        return maximal
    searched,status=_metric_fixed_diagonal_search(a,b)
    searched===nothing || return searched
    status===:impossible && throw(ErrorException(
        "intersection_alauzet: no finite Float64 metric can dominate both inputs (exact range-boundary interval proof)"))
    throw(ErrorException(
        "intersection_alauzet: unable to certify a common upper metric at the Float64 range boundary"))
end

function _inflate_to_dominate(candidate::Metric3,a::Metric3,b::Metric3)
    guard=64sqrt(eps(Float64))
    for _ in 1:6
        (_metric_interval_dominates(candidate,a) &&
         _metric_interval_dominates(candidate,b)) && return candidate
        ratio=min(_metric_generalized_min(candidate,a),
                  _metric_generalized_min(candidate,b))
        (isfinite(ratio) && ratio>0) || return _metric_boundary_upper(candidate,a,b)
        # A ratio that claims dominance while the one-sided interval proof does
        # not is a numerical-uncertainty signal, never an acceptance proof.
        ratio>=1+guard/2 && return _metric_boundary_upper(candidate,a,b)
        # Never shrink an uncertified candidate, even if the generalized ratio
        # is slightly greater than one through rounding.
        factor=max(1+guard,(1+guard)/ratio)
        isfinite(factor) || return _metric_boundary_upper(candidate,a,b)
        limit=floatmax(Float64)/factor
        maxentry=max(abs(candidate.m11),abs(candidate.m22),abs(candidate.m33),
                     abs(candidate.m12),abs(candidate.m13),abs(candidate.m23))
        maxentry<=limit || return _metric_boundary_upper(candidate,a,b)
        nextcandidate=try
            _metric_scale(candidate,factor)
        catch err
            err isa InterruptException && rethrow()
            err isa ArgumentError || rethrow()
            return _metric_boundary_upper(candidate,a,b)
        end
        candidate=nextcandidate
    end
    return _metric_boundary_upper(candidate,a,b)
end

"""
Anisotropic size field. Unless a Gmsh field type defines a distinct scalar
operator, `field_value` returns `1/√λ_max(M)`.
"""

"""
    metric_at(field, x, y, z) -> Metric3

Evaluate the anisotropic metric of `field`; isotropic size fields are converted
to `I / h²`.
"""
function metric_at end

function metric_at(field::AbstractSizeField,x,y,z)
    field isa AbstractAnisoField &&
        throw(ErrorException("metric_at: $(typeof(field)) must implement metric_at"))
    return isotropic_metric(size_at(field,x,y,z))
end

function field_value(field::AbstractAnisoField,x,y,z)
    return metric_size(metric_at(field,x,y,z))
end

"""
    directional_size(field, point, direction) -> Float64

Return the physical length corresponding to unit metric length in `direction`.
For an isotropic field this is exactly `size_at(field, point)`.
"""
function directional_size(field::AbstractSizeField,p,direction;entity=nothing)
    q=_point3(p,"directional_size")
    d=_point3(direction,"directional_size")
    scale=max(abs(d[1]),abs(d[2]),abs(d[3]))
    scale>0 || throw(ArgumentError("directional_size: direction must have positive length"))
    field isa AbstractAnisoField || return size_at(field,q...,entity)
    scaled=(d[1]/scale,d[2]/scale,d[3]/scale)
    n=_norm3(scaled)
    u=(scaled[1]/n,scaled[2]/n,scaled[3]/n)
    m=metric_at(field,q...,entity)
    m isa Metric3 || throw(ArgumentError(
        "directional_size: metric_at returned $(typeof(m)), not Metric3"))
    value=_metric_displacement(m,u...,"directional_size")
    value>0 || throw(ArgumentError(
        "directional_size: metric is not positive in direction $u at $q"))
    h=inv(value)
    (isfinite(h) && h>0) || throw(ArgumentError(
        "directional_size: directional size is not representable at $q"))
    return h
end

@inline function _metric_linear3(a::Float64,x::Float64,b::Float64,y::Float64,
                                 c::Float64,z::Float64)
    p1=a*x; p2=b*y; p3=c*z
    all(isfinite,(p1,p2,p3)) || return (0.0,false)
    # Subnormal products and rounded-to-zero products have no useful relative
    # error bound. They are rare and go through the exact dyadic path below.
    for (coefficient,component,product) in ((a,x,p1),(b,y,p2),(c,z,p3))
        coefficient!=0 && component!=0 &&
            (product==0 || abs(product)<floatmin(Float64)) && return (0.0,false)
    end
    magnitude=abs(p1)+abs(p2)+abs(p3)
    isfinite(magnitude) || return (0.0,false)
    value=p1+p2+p3
    isfinite(value) || return (0.0,false)
    magnitude==0 && return (value,true)
    abs(value)>64eps(Float64)*magnitude || return (value,false)
    return (value,true)
end

@inline function _metric_displacement_fast(m::Metric3,dx::Float64,dy::Float64,
                                            dz::Float64)
    l11,l21,l22,l31,l32,l33=_metric_cholesky_components(
        m.m11,m.m22,m.m33,m.m12,m.m13,m.m23)::NTuple{6,Float64}
    u,safeu=_metric_linear3(l11,dx,l21,dy,l31,dz)
    v,safev=_metric_linear3(0.0,dx,l22,dy,l32,dz)
    w,safew=_metric_linear3(0.0,dx,0.0,dy,l33,dz)
    safeu && safev && safew || return nothing
    result=hypot(u,v,w)
    return isfinite(result) && (result>0 || (dx==0 && dy==0 && dz==0)) ? result : nothing
end

function _metric_positive_sqrt(value::Rational{BigInt},caller::AbstractString)
    value>0 || throw(ErrorException(
        "$caller: a positive-definite metric produced a non-positive squared length"))
    result=setprecision(BigFloat,256) do
        setrounding(BigFloat,RoundUp) do
            Float64(sqrt(BigFloat(value)),RoundUp)
        end
    end
    isfinite(result) || throw(ArgumentError(
        "$caller: metric displacement is outside the representable Float64 range"))
    return result
end

function _metric_displacement_exact(m::Metric3,dx,dy,dz,caller::AbstractString)
    x=_metric_rational(dx); y=_metric_rational(dy); z=_metric_rational(dz)
    value=_metric_rational(m.m11)*x*x+
          _metric_rational(m.m22)*y*y+
          _metric_rational(m.m33)*z*z+
          2*(_metric_rational(m.m12)*x*y+
             _metric_rational(m.m13)*x*z+
             _metric_rational(m.m23)*y*z)
    return _metric_positive_sqrt(value,caller)
end

function _metric_endpoint_displacement_exact(m::Metric3,p,q,caller::AbstractString)
    dx=_metric_rational(q[1])-_metric_rational(p[1])
    dy=_metric_rational(q[2])-_metric_rational(p[2])
    dz=_metric_rational(q[3])-_metric_rational(p[3])
    return _metric_displacement_exact(m,dx,dy,dz,caller)
end

@inline function _metric_displacement(m::Metric3,dx::Float64,dy::Float64,dz::Float64,
                                      caller::AbstractString)
    # For M=L*Lᵀ, evaluate ‖Lᵀd‖ with `hypot`. Expanding dᵀMd can
    # become spuriously negative through cancellation for rotated metrics and
    # can overflow while the final norm is still representable.
    result=_metric_displacement_fast(m,dx,dy,dz)
    result===nothing || return result::Float64
    return _metric_displacement_exact(m,dx,dy,dz,caller)
end

@inline function _metric_endpoint_displacement(m::Metric3,p,q,caller::AbstractString)
    dx=q[1]-p[1]; dy=q[2]-p[2]; dz=q[3]-p[3]
    if all(isfinite,(dx,dy,dz))
        result=_metric_displacement_fast(m,dx,dy,dz)
        result===nothing || return result::Float64
    end
    return _metric_endpoint_displacement_exact(m,p,q,caller)
end

function _isotropic_endpoint_ratio_exact(p,q,h::Float64,caller::AbstractString)
    dx=_metric_rational(q[1])-_metric_rational(p[1])
    dy=_metric_rational(q[2])-_metric_rational(p[2])
    dz=_metric_rational(q[3])-_metric_rational(p[3])
    rh=_metric_rational(h)
    value=(dx*dx+dy*dy+dz*dz)/(rh*rh)
    return _metric_positive_sqrt(value,caller)
end

@inline function _isotropic_endpoint_ratio(p,q,dx,dy,dz,h::Float64,
                                           caller::AbstractString)
    distance=hypot(dx,dy,dz)
    value=distance/h
    isfinite(value) && value>0 && return value
    return _isotropic_endpoint_ratio_exact(p,q,h,caller)
end

@inline function _coordinate_midpoint(a::Float64,b::Float64)
    if signbit(a)!=signbit(b) ||
       (abs(a)<=floatmax(Float64)/2 && abs(b)<=floatmax(Float64)/2)
        return (a+b)/2
    end
    return a/2+b/2
end

"""
    metric_edge_length(field, a, b) -> Float64

Maximum metric length of edge `a`–`b`, sampling the metric at both endpoints
and the midpoint. A value at most one satisfies the field's directional edge
size contract.
"""
function metric_edge_length(field::AbstractSizeField,a,b;entity=nothing)
    p=_point3(a,"metric_edge_length")
    q=_point3(b,"metric_edge_length")
    dx=q[1]-p[1]; dy=q[2]-p[2]; dz=q[3]-p[3]
    p==q && return 0.0
    mx=_coordinate_midpoint(p[1],q[1]); my=_coordinate_midpoint(p[2],q[2])
    mz=_coordinate_midpoint(p[3],q[3])
    if !(field isa AbstractAnisoField)
        h0=size_at(field,p...,entity); h1=size_at(field,q...,entity)
        hm=size_at(field,mx,my,mz,entity)
        return max(_isotropic_endpoint_ratio(p,q,dx,dy,dz,h0,"metric_edge_length"),
                   _isotropic_endpoint_ratio(p,q,dx,dy,dz,h1,"metric_edge_length"),
                   _isotropic_endpoint_ratio(p,q,dx,dy,dz,hm,"metric_edge_length"))
    end
    m0=metric_at(field,p...,entity); m1=metric_at(field,q...,entity)
    mm=metric_at(field,mx,my,mz,entity)
    (m0 isa Metric3 && m1 isa Metric3 && mm isa Metric3) || throw(ArgumentError(
        "metric_edge_length: metric_at must return Metric3"))
    return max(_metric_endpoint_displacement(m0,p,q,"metric_edge_length"),
               _metric_endpoint_displacement(m1,p,q,"metric_edge_length"),
               _metric_endpoint_displacement(mm,p,q,"metric_edge_length"))
end

# Trapezoidal metric increment used by curve integration. Keeping this separate
# from the max-sampled edge certificate preserves Gmsh-style arc-length grading.
function _metric_curve_increment(field::AbstractSizeField,a,b,entity=nothing)
    p=_point3(a,"metric curve increment"); q=_point3(b,"metric curve increment")
    dx=q[1]-p[1]; dy=q[2]-p[2]; dz=q[3]-p[3]
    p==q && return 0.0
    if !(field isa AbstractAnisoField)
        first=_isotropic_endpoint_ratio(p,q,dx,dy,dz,size_at(field,p...,entity),
                                        "metric curve increment")
        second=_isotropic_endpoint_ratio(p,q,dx,dy,dz,size_at(field,q...,entity),
                                         "metric curve increment")
        return first/2+second/2
    end
    m0=metric_at(field,p...,entity); m1=metric_at(field,q...,entity)
    (m0 isa Metric3 && m1 isa Metric3) || throw(ArgumentError(
        "metric curve increment: metric_at must return Metric3"))
    first=_metric_endpoint_displacement(m0,p,q,"metric curve increment")
    second=_metric_endpoint_displacement(m1,p,q,"metric curve increment")
    return first/2+second/2
end

# Entity-aware evaluation. 4-arg methods remain the default; the 5-arg form is
# used by Restrict/Constant. Existing fields ignore the entity.
field_value(field::AbstractField,x,y,z,::Nothing)=field_value(field,x,y,z)
field_value(field::AbstractField,x,y,z,::Tuple{T,U}) where {T<:Integer,U<:Integer}=
    field_value(field,x,y,z)
metric_at(field::AbstractAnisoField,x,y,z,::Nothing)=metric_at(field,x,y,z)
metric_at(field::AbstractAnisoField,x,y,z,::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=metric_at(field,x,y,z)
function metric_at(field::AbstractSizeField,x,y,z,entity)
    field isa AbstractAnisoField && throw(ErrorException(
        "metric_at: $(typeof(field)) must implement entity-aware metric_at"))
    return isotropic_metric(size_at(field,x,y,z,entity))
end
field_value(field::AbstractAnisoField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=metric_size(metric_at(field,x,y,z,entity))
function size_at(field::AbstractSizeField,x,y,z,::Nothing)
    return _checked_field_result(field_value(field,x,y,z,nothing),"size_at",x,y,z;positive=true)
end
function size_at(field::AbstractSizeField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}
    dim=Int(entity[1]); tag=Int(entity[2])
    dim in 0:3 || throw(ArgumentError("size_at: entity dimension must be in 0:3"))
    tag>0 || throw(ArgumentError("size_at: entity tag must be positive"))
    return _checked_field_result(field_value(field,x,y,z,entity),"size_at",x,y,z;positive=true)
end
size_at(field::AbstractSizeField,x,y,z,entity)=throw(ArgumentError(
    "size_at: entity context must be nothing or a (dimension, tag) integer tuple (got $entity)"))

# ── MathEval ──────────────────────────────────────────────────────────────────

const _MATH_FUN1=Dict{String,UInt8}(
    "abs"=>1,"fabs"=>1,"acos"=>2,"asin"=>3,"atan"=>4,"cos"=>5,"cosh"=>6,
    "deg"=>7,"exp"=>8,"fac"=>9,"log"=>10,"log10"=>11,"rad"=>12,
    "round"=>13,"sign"=>14,"sin"=>15,"sinh"=>16,"sqrt"=>17,"step"=>18,
    "tan"=>19,"tanh"=>20,"atanh"=>21,"trunc"=>22,"floor"=>23,"ceil"=>24)
const _MATH_FUNN=Dict{String,UInt8}("sum"=>1,"max"=>2,"min"=>3,"med"=>4)

abstract type _MENode end
struct _MELit <: _MENode; v::Float64; end
struct _MEVar <: _MENode; which::UInt8; end          # 0=x,1=y,2=z,3=pi
struct _MEField <: _MENode; tag::Int; end
struct _MEUn <: _MENode; op::UInt8; a::_MENode; end  # 0=-, 1=+
struct _MEBin <: _MENode; op::UInt8; a::_MENode; b::_MENode; end # 0+ 1- 2* 3/ 4^ 5%
struct _MECall1 <: _MENode; f::UInt8; a::_MENode; end
struct _MECallN <: _MENode; f::UInt8; args::Vector{_MENode}; end

struct _MEInstr
    op::UInt8
    a::Int32
    b::Int32
    value::Float64
end
struct _MEProgram
    code::Vector{_MEInstr}
    root::Int32
    field_tags::Vector{Int}
end

mutable struct _MELex
    s::String
    i::Int
    tok::Symbol
    num::Float64
    ident::String
    nodes::Int
    depth::Int
end

@inline _me_ascii_digit(c::Char)=('0'<=c<='9')
@inline _me_ascii_alpha(c::Char)=(('a'<=c<='z')||('A'<=c<='Z'))

@inline function _me_node!(L::_MELex,node::_MENode)
    L.nodes+=1
    L.nodes<=1024 || throw(ArgumentError("MathEval: expression exceeds 1024 syntax nodes"))
    return node
end

function _me_lex!(L::_MELex)
    s=L.s; n=lastindex(s)
    while L.i<=n && isspace(s[L.i]); L.i=nextind(s,L.i); end
    if L.i>n; L.tok=:eof; return; end
    c=s[L.i]
    if c in ('+','-','*','/','%','^','(',')',',')
        L.tok=Symbol(c); L.i=nextind(s,L.i); return
    end
    if c=='.' || _me_ascii_digit(c)
        j=L.i
        while j<=n && (_me_ascii_digit(s[j]) || s[j]=='.' ||
                       (s[j] in ('e','E','+','-') && j>L.i))
            # allow exponent sign only after e/E
            if s[j] in ('+','-')
                previous=prevind(s,j)
                s[previous] in ('e','E') || break
            end
            j=nextind(s,j)
        end
        raw=s[L.i:prevind(s,j)]; v=tryparse(Float64,raw)
        v===nothing && throw(ArgumentError("MathEval: invalid number $raw"))
        L.num=v; L.tok=:num; L.i=j; return
    end
    if _me_ascii_alpha(c) || c=='_'
        j=L.i
        while j<=n && (_me_ascii_alpha(s[j]) || _me_ascii_digit(s[j]) || s[j]=='_')
            j=nextind(s,j)
        end
        L.ident=s[L.i:prevind(s,j)]; L.tok=:ident; L.i=j; return
    end
    throw(ArgumentError("MathEval: unexpected character $(repr(c)) at position $(L.i)"))
end

function parse_matheval(expr::AbstractString)
    raw=String(strip(expr))
    isempty(raw) && throw(ArgumentError("MathEval: empty expression"))
    ncodeunits(raw)<=65536 || throw(ArgumentError(
        "MathEval: expression exceeds the 65536-byte resource limit"))
    L=_MELex(raw,1,:eof,0.0,"",0,0)
    _me_lex!(L)
    node=_me_expr!(L)
    L.tok===:eof || throw(ArgumentError("MathEval: trailing input after expression"))
    return _me_compile(node)
end

function _me_expect!(L,t)
    L.tok===t || throw(ArgumentError("MathEval: expected $t, got $(L.tok)"))
    _me_lex!(L)
end

function _me_expr!(L)
    a=_me_term!(L)
    while L.tok===:+ || L.tok===:-
        op=L.tok===:+ ? UInt8(0) : UInt8(1); _me_lex!(L)
        (L.tok===:+ || L.tok===:-) && throw(ArgumentError(
            "MathEval: signed operands after binary operators must be parenthesized"))
        a=_me_node!(L,_MEBin(op,a,_me_term!(L)))
    end
    return a
end
function _me_term!(L)
    a=_me_power!(L)
    while L.tok===:* || L.tok===:/ || L.tok===Symbol("%")
        op=L.tok===:* ? UInt8(2) : L.tok===:/ ? UInt8(3) : UInt8(5); _me_lex!(L)
        (L.tok===:+ || L.tok===:-) && throw(ArgumentError(
            "MathEval: signed operands after binary operators must be parenthesized"))
        a=_me_node!(L,_MEBin(op,a,_me_power!(L)))
    end
    return a
end
function _me_power!(L)
    a=_me_unary!(L)
    if L.tok===:^
        _me_lex!(L)
        (L.tok===:+ || L.tok===:-) && throw(ArgumentError(
            "MathEval: parenthesize a signed exponent"))
        # Gmsh MathEx accepts one power at this level; `2^3^2` is rejected.
        a=_me_node!(L,_MEBin(UInt8(4),a,_me_unary!(L)))
    end
    return a
end
function _me_unary!(L)
    if L.tok===:-
        _me_lex!(L)
        (L.tok===:+ || L.tok===:-) && throw(ArgumentError(
            "MathEval: consecutive unary signs are invalid"))
        return _me_node!(L,_MEUn(UInt8(0),_me_primary!(L)))
    elseif L.tok===:+
        _me_lex!(L)
        (L.tok===:+ || L.tok===:-) && throw(ArgumentError(
            "MathEval: consecutive unary signs are invalid"))
        return _me_node!(L,_MEUn(UInt8(1),_me_primary!(L)))
    end
    return _me_primary!(L)
end
const _ME_LPAREN=Symbol("(")
const _ME_RPAREN=Symbol(")")
const _ME_COMMA=Symbol(",")

function _me_primary!(L)
    if L.tok===:num
        v=L.num; _me_lex!(L); return _me_node!(L,_MELit(v))
    elseif L.tok===:ident
        name=L.ident; _me_lex!(L)
        if L.tok===_ME_LPAREN
            _me_lex!(L)
            L.depth+=1
            L.depth<=256 || throw(ArgumentError(
                "MathEval: expression nesting exceeds the 256-level resource limit"))
            args=_MENode[]
            try
                if L.tok!==_ME_RPAREN
                    push!(args,_me_expr!(L))
                    while L.tok===_ME_COMMA
                        _me_lex!(L); push!(args,_me_expr!(L))
                    end
                end
                _me_expect!(L,_ME_RPAREN)
            finally
                L.depth-=1
            end
            key=lowercase(name)
            gmsh_case=(name==key || name==uppercasefirst(key))
            gmsh_case && key=="rand" && throw(ArgumentError(
                "MathEval: rand() requires nondeterministic shared state and is unsupported; use FunctionSize with an explicit RNG"))
            if gmsh_case && haskey(_MATH_FUN1,key)
                length(args)==1 || throw(ArgumentError(
                    "MathEval: function $name requires exactly one argument"))
                return _me_node!(L,_MECall1(_MATH_FUN1[key],args[1]))
            elseif gmsh_case && haskey(_MATH_FUNN,key)
                isempty(args) && throw(ArgumentError(
                    "MathEval: function $name requires at least one argument"))
                return _me_node!(L,_MECallN(_MATH_FUNN[key],args))
            end
            throw(ArgumentError("MathEval: unknown function $name"))
        end
        name=="x" && return _me_node!(L,_MEVar(UInt8(0)))
        name=="y" && return _me_node!(L,_MEVar(UInt8(1)))
        name=="z" && return _me_node!(L,_MEVar(UInt8(2)))
        name in ("Pi","pi") && return _me_node!(L,_MEVar(UInt8(3)))
        name=="e" && return _me_node!(L,_MELit(Float64(MathConstants.e)))
        if length(name)>=2 && name[1]=='F' && all(_me_ascii_digit,name[2:end])
            tag=tryparse(Int,name[2:end])
            tag===nothing && throw(ArgumentError("MathEval: field tag is outside the Int range"))
            tag>=0 || throw(ArgumentError("MathEval: field tag $tag is invalid"))
            return _me_node!(L,_MEField(tag))
        end
        throw(ArgumentError("MathEval: unknown identifier $name"))
    elseif L.tok===_ME_LPAREN
        _me_lex!(L); L.depth+=1
        L.depth<=256 || throw(ArgumentError(
            "MathEval: expression nesting exceeds the 256-level resource limit"))
        try
            a=_me_expr!(L); _me_expect!(L,_ME_RPAREN); return a
        finally
            L.depth-=1
        end
    end
    throw(ArgumentError("MathEval: unexpected token $(L.tok)"))
end

function _me_emit!(code::Vector{_MEInstr},tags::Vector{Int},node::_MENode)::Int32
    if node isa _MELit
        push!(code,_MEInstr(0,0,0,node.v))
    elseif node isa _MEVar
        push!(code,_MEInstr(1,Int32(node.which),0,0.0))
    elseif node isa _MEField
        node.tag<=typemax(Int32) || throw(ArgumentError(
            "MathEval: field tag $(node.tag) exceeds the Int32 evaluator limit"))
        push!(tags,node.tag); push!(code,_MEInstr(2,Int32(node.tag),0,0.0))
    elseif node isa _MEUn
        a=_me_emit!(code,tags,node.a)
        node.op==1 && return a
        push!(code,_MEInstr(3,a,0,0.0))
    elseif node isa _MEBin
        a=_me_emit!(code,tags,node.a); b=_me_emit!(code,tags,node.b)
        push!(code,_MEInstr(UInt8(4+node.op),a,b,0.0))
    elseif node isa _MECall1
        a=_me_emit!(code,tags,node.a)
        push!(code,_MEInstr(UInt8(32+node.f),a,0,0.0))
    else
        args=(node::_MECallN).args
        root=_me_emit!(code,tags,args[1])
        foldop=node.f==2 ? UInt8(10) : node.f==3 ? UInt8(11) : UInt8(4)
        @inbounds for i in 2:length(args)
            b=_me_emit!(code,tags,args[i]); push!(code,_MEInstr(foldop,root,b,0.0))
            root=Int32(length(code))
        end
        if node.f==4
            push!(code,_MEInstr(0,0,0,Float64(length(args)))); n=Int32(length(code))
            push!(code,_MEInstr(7,root,n,0.0)); root=Int32(length(code))
        end
        return root
    end
    return Int32(length(code))
end

function _me_compile(node::_MENode)
    code=_MEInstr[]; tags=Int[]; root=_me_emit!(code,tags,node)
    sort!(unique!(tags))
    return _MEProgram(code,root,tags)
end
matheval_field_tags(program::_MEProgram)=copy(program.field_tags)

@inline function _me_fac(x::Float64)
    (isfinite(x) && 0<=x<=170) || throw(ArgumentError("MathEval: fac argument is outside [0,170]"))
    x<2 && return 1.0
    n=trunc(Int,x+0.5)
    n==2 && return 2.0
    value=1.0
    @inbounds for k in 2:n; value*=k; end
    return value
end
@inline function _me_call1(f::UInt8,x::Float64)
    f==1 && return abs(x); f==2 && return acos(x); f==3 && return asin(x)
    f==4 && return atan(x); f==5 && return cos(x); f==6 && return cosh(x)
    f==7 && return x*180/π; f==8 && return exp(x); f==9 && return _me_fac(x)
    f==10 && return log(x); f==11 && return log10(x); f==12 && return x*π/180
    f==13 && return trunc(x+0.5); f==14 && return x<0 ? -1.0 : 1.0
    f==15 && return sin(x); f==16 && return sinh(x); f==17 && return sqrt(x)
    f==18 && return x<0 ? 0.0 : 1.0; f==19 && return tan(x)
    f==20 && return tanh(x); f==21 && return atanh(x); f==22 && return trunc(x)
    f==23 && return floor(x); return ceil(x)
end

struct _MEFieldBinding{F<:AbstractField}
    tag::Int
    field::F
end

function _me_field_bindings(fields)
    table=try
        Dict{Int,AbstractField}(fields)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("MathEval: fields must map integer tags to AbstractField values"))
    end
    tags=sort!(collect(keys(table)))
    return Tuple(_MEFieldBinding(tag,table[tag]) for tag in tags)
end

@noinline function _me_unknown_field(tag::Int)
    # Gmsh warns and substitutes MAX_LC for an unresolved F<tag> reference.
    return GMSH_MAX_SIZE
end

@generated function _me_field_value(bindings::T,tag::Int,x::Float64,y::Float64,
                                    z::Float64,entity::E)::Float64 where
                                    {T<:Tuple,E}
    body=:(return _me_unknown_field(tag))
    for i in fieldcount(T):-1:1
        body=quote
            binding=getfield(bindings,$i)
            if binding.tag==tag
                return _checked_field_result(field_value(binding.field,x,y,z,entity),
                                             "MathEval field reference",x,y,z)
            end
            $body
        end
    end
    return body
end

function _me_eval(program::_MEProgram,index::Int32,x::Float64,y::Float64,z::Float64,
                  fields::Tuple,entity)::Float64
    ins=@inbounds program.code[index]; op=ins.op
    op==0 && return ins.value
    if op==1
        ins.a==0 && return x; ins.a==1 && return y; ins.a==2 && return z
        return Float64(π)
    elseif op==2
        return _me_field_value(fields,Int(ins.a),x,y,z,entity)
    elseif op==3
        return -_me_eval(program,ins.a,x,y,z,fields,entity)
    elseif op>=33
        return _me_call1(UInt8(op-32),_me_eval(program,ins.a,x,y,z,fields,entity))
    end
    a=_me_eval(program,ins.a,x,y,z,fields,entity)
    b=_me_eval(program,ins.b,x,y,z,fields,entity)
    op==4 && return a+b; op==5 && return a-b; op==6 && return a*b
    op==7 && (b==0 && throw(ArgumentError("MathEval: division by zero")); return a/b)
    op==8 && return a^b
    op==9 && return rem(a,b)
    op==10 && return max(a,b)
    return min(a,b)
end

eval_matheval(program::_MEProgram,x,y,z,fields::Tuple)=
    _me_eval(program,program.root,Float64(x),Float64(y),Float64(z),fields,nothing)
eval_matheval(program::_MEProgram,x,y,z,fields)=
    eval_matheval(program,x,y,z,_me_field_bindings(fields))

@inline _eval_matheval_entity(program::_MEProgram,x,y,z,fields::Tuple,entity)=
    _me_eval(program,program.root,Float64(x),Float64(y),Float64(z),fields,entity)

"""
    MathEvalField(expr; fields=Dict{Int,AbstractField}())

Gmsh `MathEval`. `expr` may use `x,y,z,Pi` and `F<tag>` references into `fields`.
"""
struct MathEvalField{F<:Tuple} <: AbstractSizeField
    expr::String
    ast::_MEProgram
    fields::F
end
function MathEvalField(expr::AbstractString; fields=Dict{Int,AbstractField}())
    ast=parse_matheval(expr)
    bindings=_me_field_bindings(fields)
    return MathEvalField{typeof(bindings)}(String(expr),ast,bindings)
end
function _matheval_value(field::MathEvalField,x,y,z,entity)
    x=_float_value(x,"MathEvalField","x"); y=_float_value(y,"MathEvalField","y")
    z=_float_value(z,"MathEvalField","z")
    v=try
        _eval_matheval_entity(field.ast,x,y,z,field.fields,entity)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("MathEvalField: cannot evaluate $(field.expr) at ($x,$y,$z): $err"))
    end
    return _checked_field_result(v,"MathEvalField",x,y,z)
end
field_value(field::MathEvalField,x,y,z)=_matheval_value(field,x,y,z,nothing)
field_value(field::MathEvalField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_matheval_value(field,x,y,z,entity)

"""Gmsh `MathEvalAniso`: six expressions for the packed SPD metric."""
struct MathEvalAnisoField{F<:Tuple} <: AbstractAnisoField
    m11::_MEProgram; m22::_MEProgram; m33::_MEProgram
    m12::_MEProgram; m13::_MEProgram; m23::_MEProgram
    fields::F
end
function MathEvalAnisoField(; m11,m22,m33,m12="0",m13="0",m23="0",
                            fields=Dict{Int,AbstractField}())
    bindings=_me_field_bindings(fields)
    return MathEvalAnisoField{typeof(bindings)}(
        parse_matheval(m11),parse_matheval(m22),parse_matheval(m33),
        parse_matheval(m12),parse_matheval(m13),parse_matheval(m23),bindings)
end
function _matheval_aniso_metric(field::MathEvalAnisoField,x,y,z,entity)
    x=_float_value(x,"MathEvalAnisoField","x"); y=_float_value(y,"MathEvalAnisoField","y")
    z=_float_value(z,"MathEvalAnisoField","z")
    ev(n)=_eval_matheval_entity(n,x,y,z,field.fields,entity)
    m=Metric3(ev(field.m11),ev(field.m22),ev(field.m33),ev(field.m12),ev(field.m13),ev(field.m23))
    # Metric3 certifies positivity from its held entries. A positive eigenvalue
    # can round to zero in the public Float64 spectrum without invalidating it.
    return m
end
metric_at(field::MathEvalAnisoField,x,y,z)=
    _matheval_aniso_metric(field,x,y,z,nothing)
metric_at(field::MathEvalAnisoField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_matheval_aniso_metric(field,x,y,z,entity)

# Gmsh's scalar MathEvalAniso operator is deliberately not a mesh length: it
# evaluates M11 only. MathEval `F<tag>` references and scalar differential fields
# call this operator, while anisotropic mesh consumers call `metric_at` above.
function _matheval_aniso_value(field::MathEvalAnisoField,x,y,z,entity)
    x=_float_value(x,"MathEvalAnisoField","x");y=_float_value(y,"MathEvalAnisoField","y")
    z=_float_value(z,"MathEvalAnisoField","z")
    value=_eval_matheval_entity(field.m11,x,y,z,field.fields,entity)
    return _checked_field_result(value,"MathEvalAnisoField",x,y,z)
end
field_value(field::MathEvalAnisoField,x,y,z)=
    _matheval_aniso_value(field,x,y,z,nothing)
field_value(field::MathEvalAnisoField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_matheval_aniso_value(field,x,y,z,entity)

# ── Finite-difference operators ───────────────────────────────────────────────

# Gmsh's `BGM_MeshSize` reads the scalar operator of whatever field is the
# background field, so the operators, coordinate maps, Octree, Structured and
# PostView fields are size fields like MathEval: `size_at` enforces the finite,
# positive size at each query. Only Distance stays a generic scalar field.

function _fd_delta(delta,caller)
    d=_float_value(delta,caller,"delta")
    d>0 || throw(ArgumentError("$caller: delta must be positive"))
    return d
end

function _fd_stencil_numerator(samples,weights)
    R=Rational{BigInt}
    return sum(R(samples[i])*weights[i] for i in eachindex(samples))
end

@noinline function _fd_stencil_exact(samples,weights,delta,degree,divisor)
    R=Rational{BigInt}
    return Float64(_fd_stencil_numerator(samples,weights)/(R(delta)^degree*divisor))
end

# Keep the ordinary stencil allocation-free; only unrepresentable intermediate
# sums or spacing powers require exact arithmetic on the already held samples.
@inline function _fd_stencil(samples,weights,delta,::Val{degree},divisor=1) where {degree}
    if all(sample->sample==samples[1],samples)
        iszero(sum(weights)) && return 0.0
        degree==0 && sum(weights)==divisor && return Float64(samples[1])
    end
    numerator=0.0
    for i in eachindex(samples)
        sample=Float64(samples[i])
        numerator=muladd(Float64(weights[i]),sample,numerator)
    end
    denominator=delta^degree*divisor
    value=numerator/denominator
    if !isfinite(value) || !isfinite(denominator) || abs(denominator)<floatmin(Float64)
        return _fd_stencil_exact(samples,weights,delta,degree,divisor)
    end
    return value
end

"""Gmsh `Gradient`: component 0/1/2 = ∂/∂x,∂/∂y,∂/∂z; 3 = Euclidean norm."""
struct GradientField{F<:AbstractField} <: AbstractSizeField
    input::F; kind::Int; delta::Float64
end
function GradientField(input::AbstractField; kind::Integer=3, delta::Real=1e-4)
    k=Int(kind); k in 0:3 || throw(ArgumentError("GradientField: kind must be 0,1,2, or 3"))
    return GradientField{typeof(input)}(input,k,_fd_delta(delta,"GradientField"))
end
function _gradient_value(field::GradientField,x,y,z,entity)
    x=_float_value(x,"GradientField","x"); y=_float_value(y,"GradientField","y")
    z=_float_value(z,"GradientField","z"); d=field.delta; g=field.input
    gx()=_fd_stencil((field_value(g,x+d/2,y,z,entity),
        field_value(g,x-d/2,y,z,entity)),(1,-1),d,Val(1))
    gy()=_fd_stencil((field_value(g,x,y+d/2,z,entity),
        field_value(g,x,y-d/2,z,entity)),(1,-1),d,Val(1))
    gz()=_fd_stencil((field_value(g,x,y,z+d/2,entity),
        field_value(g,x,y,z-d/2,entity)),(1,-1),d,Val(1))
    value = field.kind==0 ? gx() : field.kind==1 ? gy() : field.kind==2 ? gz() :
            hypot(gx(),gy(),gz())
    return _checked_field_result(value,"GradientField",x,y,z)
end
field_value(field::GradientField,x,y,z)=_gradient_value(field,x,y,z,nothing)
field_value(field::GradientField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_gradient_value(field,x,y,z,entity)

"""Gmsh `Laplacian` of the input field."""
struct LaplacianField{F<:AbstractField} <: AbstractSizeField
    input::F; delta::Float64
end
LaplacianField(input::AbstractField; delta::Real=1e-4) =
    LaplacianField{typeof(input)}(input,_fd_delta(delta,"LaplacianField"))
function _laplacian_value(field::LaplacianField,x,y,z,entity)
    x=_float_value(x,"LaplacianField","x"); y=_float_value(y,"LaplacianField","y")
    z=_float_value(z,"LaplacianField","z"); d=field.delta; g=field.input
    value=_fd_stencil((field_value(g,x+d,y,z,entity),field_value(g,x-d,y,z,entity),
            field_value(g,x,y+d,z,entity),field_value(g,x,y-d,z,entity),
            field_value(g,x,y,z+d,entity),field_value(g,x,y,z-d,entity),
            field_value(g,x,y,z,entity)),(1,1,1,1,1,1,-6),d,Val(2))
    return _checked_field_result(value,"LaplacianField",x,y,z)
end
field_value(field::LaplacianField,x,y,z)=_laplacian_value(field,x,y,z,nothing)
field_value(field::LaplacianField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_laplacian_value(field,x,y,z,entity)

"""Gmsh `Mean` of seven samples of the input field."""
struct MeanField{F<:AbstractField} <: AbstractSizeField
    input::F; delta::Float64
end
MeanField(input::AbstractField; delta::Real=1e-4) =
    MeanField{typeof(input)}(input,_fd_delta(delta,"MeanField"))
function _mean_value(field::MeanField,x,y,z,entity)
    x=_float_value(x,"MeanField","x"); y=_float_value(y,"MeanField","y")
    z=_float_value(z,"MeanField","z"); d=field.delta; g=field.input
    value=_fd_stencil((field_value(g,x+d,y,z,entity),field_value(g,x-d,y,z,entity),
            field_value(g,x,y+d,z,entity),field_value(g,x,y-d,z,entity),
            field_value(g,x,y,z+d,entity),field_value(g,x,y,z-d,entity),
            field_value(g,x,y,z,entity)),(1,1,1,1,1,1,1),d,Val(0),7)
    return _checked_field_result(value,"MeanField",x,y,z)
end
field_value(field::MeanField,x,y,z)=_mean_value(field,x,y,z,nothing)
field_value(field::MeanField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_mean_value(field,x,y,z,entity)

"""Gmsh `Curvature`: `div(grad(F)/|grad(F)|)` by finite differences."""
struct CurvatureOpField{F<:AbstractField} <: AbstractSizeField
    input::F; delta::Float64
end
CurvatureOpField(input::AbstractField; delta::Real=1e-4) =
    CurvatureOpField{typeof(input)}(input,_fd_delta(delta,"CurvatureField"))
"""Alias for [`CurvatureOpField`](@ref), matching Gmsh's `Curvature` name."""
const CurvatureField=CurvatureOpField
@noinline function _grad_norm_exact(samples)
    R=Rational{BigInt}
    differences=ntuple(i->R(samples[2i-1])-R(samples[2i]),3)
    scale=maximum(abs,differences)
    scale==0 && return nothing
    direction=map(value->Float64(value/scale),differences)
    norm=_norm3(direction)
    return map(value->value/norm,direction)
end
function _grad_norm(f,x,y,z,d,entity)
    samples=(field_value(f,x+d/2,y,z,entity),field_value(f,x-d/2,y,z,entity),
       field_value(f,x,y+d/2,z,entity),field_value(f,x,y-d/2,z,entity),
       field_value(f,x,y,z+d/2,entity),field_value(f,x,y,z-d/2,entity))
    gradient=ntuple(i->samples[2i-1]-samples[2i],3)
    scale=maximum(abs,gradient)
    isfinite(scale) || return _grad_norm_exact(samples)
    scale==0 && return nothing
    direction=map(value->value/scale,gradient)
    norm=_norm3(direction)
    return map(value->value/norm,direction)
end
function _curvature_value(field::CurvatureOpField,x,y,z,entity)
    x=_float_value(x,"CurvatureField","x"); y=_float_value(y,"CurvatureField","y")
    z=_float_value(z,"CurvatureField","z"); d=field.delta; g=field.input
    gp=_grad_norm(g,x+d/2,y,z,d,entity); gm=_grad_norm(g,x-d/2,y,z,d,entity)
    hp=_grad_norm(g,x,y+d/2,z,d,entity); hm=_grad_norm(g,x,y-d/2,z,d,entity)
    kp=_grad_norm(g,x,y,z+d/2,d,entity); km=_grad_norm(g,x,y,z-d/2,d,entity)
    (gp===nothing || gm===nothing || hp===nothing || hm===nothing ||
     kp===nothing || km===nothing) && return GMSH_MAX_SIZE
    gp=gp::NTuple{3,Float64}; gm=gm::NTuple{3,Float64}
    hp=hp::NTuple{3,Float64}; hm=hm::NTuple{3,Float64}
    kp=kp::NTuple{3,Float64}; km=km::NTuple{3,Float64}
    value=(gp[1]-gm[1]+hp[2]-hm[2]+kp[3]-km[3])/d
    return _checked_field_result(value,"CurvatureField",x,y,z)
end
field_value(field::CurvatureOpField,x,y,z)=_curvature_value(field,x,y,z,nothing)
field_value(field::CurvatureOpField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_curvature_value(field,x,y,z,entity)

"""Gmsh `MaxEigenHessian`: largest eigenvalue of the Hessian of the input."""
struct MaxEigenHessianField{F<:AbstractField} <: AbstractSizeField
    input::F; delta::Float64
end
MaxEigenHessianField(input::AbstractField; delta::Real=1e-4) =
    MaxEigenHessianField{typeof(input)}(input,_fd_delta(delta,"MaxEigenHessianField"))

@noinline function _fd_hessian_max_exact(stencils,delta)
    numerators=ntuple(6) do index
        weights=index<=3 ? (1,1,-2) : (1,1,-1,-1)
        _fd_stencil_numerator(stencils[index],weights)
    end
    # A large negative curvature need not make the largest eigenvalue overflow.
    # Keep the six held stencils together until the final scalar conversion.
    # This rare path has a fixed mantissa and the eigensolver's bounded sweeps.
    return setprecision(BigFloat,8192) do
        setrounding(BigFloat,RoundNearest) do
            eigenvalues,_=_sym3_eigh_big(numerators...;bits=8192)
            Float64(maximum(eigenvalues)/BigFloat(delta)^2)
        end
    end
end

function _maxeigenhessian_value(field::MaxEigenHessianField,x,y,z,entity)
    x=_float_value(x,"MaxEigenHessianField","x"); y=_float_value(y,"MaxEigenHessianField","y")
    z=_float_value(z,"MaxEigenHessianField","z"); d=field.delta; g=field.input
    f0=field_value(g,x,y,z,entity)
    xx=(field_value(g,x+d,y,z,entity),field_value(g,x-d,y,z,entity),f0)
    yy=(field_value(g,x,y+d,z,entity),field_value(g,x,y-d,z,entity),f0)
    zz=(field_value(g,x,y,z+d,entity),field_value(g,x,y,z-d,entity),f0)
    xy=(field_value(g,x+d/2,y+d/2,z,entity),
        field_value(g,x-d/2,y-d/2,z,entity),field_value(g,x-d/2,y+d/2,z,entity),
        field_value(g,x+d/2,y-d/2,z,entity))
    xz=(field_value(g,x+d/2,y,z+d/2,entity),
        field_value(g,x-d/2,y,z-d/2,entity),field_value(g,x-d/2,y,z+d/2,entity),
        field_value(g,x+d/2,y,z-d/2,entity))
    yz=(field_value(g,x,y+d/2,z+d/2,entity),
        field_value(g,x,y-d/2,z-d/2,entity),field_value(g,x,y-d/2,z+d/2,entity),
        field_value(g,x,y+d/2,z-d/2,entity))
    hxx=_fd_stencil(xx,(1,1,-2),d,Val(2))
    hyy=_fd_stencil(yy,(1,1,-2),d,Val(2))
    hzz=_fd_stencil(zz,(1,1,-2),d,Val(2))
    hxy=_fd_stencil(xy,(1,1,-1,-1),d,Val(2))
    hxz=_fd_stencil(xz,(1,1,-1,-1),d,Val(2))
    hyz=_fd_stencil(yz,(1,1,-1,-1),d,Val(2))
    all(isfinite,(hxx,hyy,hzz,hxy,hxz,hyz)) || return _checked_field_result(
        _fd_hessian_max_exact((xx,yy,zz,xy,xz,yz),d),"MaxEigenHessianField",x,y,z)
    λ,_=_sym3_eigh(hxx,hyy,hzz,hxy,hxz,hyz)
    return _checked_field_result(maximum(λ),"MaxEigenHessianField",x,y,z)
end
field_value(field::MaxEigenHessianField,x,y,z)=
    _maxeigenhessian_value(field,x,y,z,nothing)
field_value(field::MaxEigenHessianField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_maxeigenhessian_value(field,x,y,z,entity)

# ── Coordinate maps ───────────────────────────────────────────────────────────

"""Gmsh `LonLat`: evaluate the input in geographic coordinates."""
struct LonLatField{F<:AbstractField} <: AbstractSizeField
    input::F; from_stereo::Bool; radius::Float64
end
function LonLatField(input::AbstractField; from_stereo::Bool=false, radius::Real=6371e3)
    r=_positive_value(radius,"LonLatField","radius")
    return LonLatField{typeof(input)}(input,from_stereo,r)
end
function _lonlat_value(field::LonLatField,x,y,z,entity)
    x=_float_value(x,"LonLatField","x"); y=_float_value(y,"LonLatField","y")
    z=_float_value(z,"LonLatField","z")
    az=if field.from_stereo
        scale=max(abs(x),abs(y),field.radius)
        sx=x/scale;sy=y/scale;diameter=2*(field.radius/scale)
        radial=sx*sx+sy*sy;polar=diameter*diameter
        # The common positive stereographic scale does not change longitude.
        # Form latitude directly from bounded dimensionless components.
        (polar-radial)/(polar+radial)
    else
        z/field.radius
    end
    # Gmsh's asin produces an invalid sample outside the sphere; represent the
    # resulting unconstrained field explicitly instead of leaking NaN.
    abs(az)<=1 || return GMSH_MAX_SIZE
    value=field_value(field.input,atan(y,x),asin(az),0.0,entity)
    return _checked_field_result(value,"LonLatField",x,y,z)
end
field_value(field::LonLatField,x,y,z)=_lonlat_value(field,x,y,z,nothing)
field_value(field::LonLatField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_lonlat_value(field,x,y,z,entity)

"""Gmsh `Param`: evaluate the input at `(FX(x,y,z), FY, FZ)`."""
struct ParametricField{F<:AbstractField,B<:Tuple} <: AbstractSizeField
    input::F; fx::_MEProgram; fy::_MEProgram; fz::_MEProgram
    fields::B
end
@inline _parse_parametric_expression(expr::AbstractString)=
    isempty(expr) ? _me_compile(_MELit(GMSH_MAX_SIZE)) : parse_matheval(expr)
function ParametricField(input::AbstractField; fx::AbstractString="", fy::AbstractString="",
                         fz::AbstractString="", fields=Dict{Int,AbstractField}())
    bindings=_me_field_bindings(fields)
    return ParametricField{typeof(input),typeof(bindings)}(
        input,_parse_parametric_expression(fx),_parse_parametric_expression(fy),
        _parse_parametric_expression(fz),bindings)
end
function _parametric_value(field::ParametricField,x,y,z,entity)
    x=_float_value(x,"ParametricField","x"); y=_float_value(y,"ParametricField","y")
    z=_float_value(z,"ParametricField","z")
    X=_checked_field_result(_eval_matheval_entity(field.fx,x,y,z,field.fields,entity),
                            "ParametricField FX",x,y,z)
    Y=_checked_field_result(_eval_matheval_entity(field.fy,x,y,z,field.fields,entity),
                            "ParametricField FY",x,y,z)
    Z=_checked_field_result(_eval_matheval_entity(field.fz,x,y,z,field.fields,entity),
                            "ParametricField FZ",x,y,z)
    return _checked_field_result(field_value(field.input,X,Y,Z,entity),
                                 "ParametricField input",x,y,z)
end
field_value(field::ParametricField,x,y,z)=_parametric_value(field,x,y,z,nothing)
field_value(field::ParametricField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_parametric_value(field,x,y,z,entity)

# ── Structured grid ───────────────────────────────────────────────────────────

"""Gmsh `Structured`: trilinear interpolation on a regular 3-D grid."""
struct StructuredField <: AbstractSizeField
    origin::NTuple{3,Float64}
    delta::NTuple{3,Float64}
    nx::Int; ny::Int; nz::Int
    data::Array{Float64,3}            # (nx, ny, nz) with v[i,j,k] = v(i-1,j-1,k-1)
    outside::Union{Nothing,Float64}
end
function StructuredField(origin, delta, data::AbstractArray{<:Real,3};
                         outside=nothing)
    o=_point3(origin,"StructuredField")
    draw=_point3(delta,"StructuredField")
    nx,ny,nz=size(data)
    nx>=1 && ny>=1 && nz>=1 || throw(ArgumentError("StructuredField: grid must be non-empty"))
    dims=(nx,ny,nz); names=("x","y","z")
    d=ntuple(3) do i
        draw[i]!=0 && return draw[i]
        dims[i]==1 && return 1.0
        throw(ArgumentError(
            "StructuredField: D$(names[i]) must be non-zero when n$(names[i]) > 1"))
    end
    grid=Array{Float64}(undef,nx,ny,nz)
    @inbounds for i in 1:nx, j in 1:ny, k in 1:nz
        v=Float64(data[i,j,k]); isfinite(v) ||
            throw(ArgumentError("StructuredField: non-finite sample at ($i,$j,$k)"))
        grid[i,j,k]=v
    end
    out=if outside===nothing
        nothing
    else
        vo=_float_value(outside,"StructuredField","outside"); vo
    end
    return StructuredField(o,d,nx,ny,nz,grid,out)
end
function _structured_count(nx::Int,ny::Int,nz::Int,max_samples::Int)
    (nx>0 && ny>0 && nz>0) || throw(ArgumentError("StructuredField: invalid grid size"))
    count=try
        Base.checked_mul(Base.checked_mul(nx,ny),nz)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("StructuredField: grid dimensions overflow the platform Int limit"))
    end
    count<=max_samples || throw(ArgumentError(
        "StructuredField: $count samples exceed max_samples=$max_samples"))
    return count
end

function _structured_dim(value::Float64,name::AbstractString)
    (isfinite(value) && value==trunc(value)) || throw(ArgumentError(
        "StructuredField: $name must be an integer"))
    return try
        Int(value)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("StructuredField: $name exceeds the platform Int range"))
    end
end

function StructuredField(path::AbstractString; text::Bool=true, outside=nothing,
                         max_samples::Integer=10_000_000)
    isfile(path) || throw(ArgumentError("StructuredField: cannot open $path"))
    limit=try
        Int(max_samples)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("StructuredField: max_samples exceeds the platform Int limit"))
    end
    limit>0 || throw(ArgumentError("StructuredField: max_samples must be positive"))
    if text
        maxbytes=try
            Base.checked_add(1_048_576,Base.checked_mul(64,limit))
        catch err
            err isa InterruptException && rethrow()
            err isa OverflowError || rethrow()
            typemax(Int)
        end
        filesize(path)<=maxbytes || throw(ArgumentError(
            "StructuredField: ASCII file exceeds the configured resource limit"))
        nums=Float64[]
        open(path,"r") do io
            for raw in eachline(io)
                line=strip(first(split(raw,'#';limit=2)))
                isempty(line) && continue
                for tok in split(line)
                    v=tryparse(Float64,tok)
                    v===nothing && throw(ArgumentError("StructuredField: non-numeric token $tok"))
                    push!(nums,v)
                    length(nums)<=limit+9 || throw(ArgumentError(
                        "StructuredField: ASCII grid exceeds max_samples=$limit"))
                end
            end
        end
        length(nums)>=9 || throw(ArgumentError("StructuredField: truncated ASCII grid"))
        o=(nums[1],nums[2],nums[3]); d=(nums[4],nums[5],nums[6])
        nx=_structured_dim(nums[7],"nx"); ny=_structured_dim(nums[8],"ny")
        nz=_structured_dim(nums[9],"nz")
        count=_structured_count(nx,ny,nz,limit)
        length(nums)==9+count || throw(ArgumentError("StructuredField: sample count mismatch"))
        data=Array{Float64}(undef,nx,ny,nz)
        t=10
        # Gmsh stores k-fastest then j then i.
        @inbounds for i in 1:nx, j in 1:ny, k in 1:nz
            data[i,j,k]=nums[t]; t+=1
        end
        return StructuredField(o,d,data;outside=outside)
    end
    filesize(path)>=60 || throw(ArgumentError("StructuredField: truncated binary grid header"))
    try
        return open(path,"r") do io
            o=ntuple(_->read(io,Float64),3)
            d=ntuple(_->read(io,Float64),3)
            n=ntuple(_->Int(read(io,Int32)),3)
            count=_structured_count(n[1],n[2],n[3],limit)
            expected=try
                Base.checked_add(60,Base.checked_mul(8,count))
            catch err
                err isa InterruptException && rethrow()
                throw(ArgumentError("StructuredField: binary grid byte count overflow"))
            end
            filesize(path)==expected || throw(ArgumentError(
                "StructuredField: binary file size mismatch (expected $expected bytes)"))
            data=Array{Float64}(undef,n)
            @inbounds for i in 1:n[1], j in 1:n[2], k in 1:n[3]
                data[i,j,k]=read(io,Float64)
            end
            return StructuredField(o,d,data;outside=outside)
        end
    catch err
        err isa InterruptException && rethrow()
        err isa EOFError && throw(ArgumentError("StructuredField: truncated binary grid"))
        rethrow()
    end
end
function _structured_axis(field,coordinate,axis)
    count=(field.nx,field.ny,field.nz)[axis]
    count==1 && return (1,1,0.0,false,false)
    origin=field.origin[axis];delta=field.delta[axis]
    difference=coordinate-origin;t=difference/delta
    if !isfinite(difference) || (t==0 && difference!=0) || 0<abs(t)<floatmin(Float64)
        return (1,1,0.0,false,true)
    end
    if field.outside!==nothing
        t<0 && return (1,1,0.0,true,false)
        if t>=count-1
            endpoint_residual=_pv_normalization_residual(coordinate,
                Float64(count-1),origin,delta)
            isfinite(endpoint_residual) || return (1,1,0.0,false,true)
            before_endpoint=endpoint_residual!=0 &&
                signbit(endpoint_residual)!=signbit(delta)
            # Division can round an interior coordinate to the upper endpoint.
            # Only its exact-tail signed residual can certify OutsideValue.
            return (1,1,0.0,!before_endpoint,before_endpoint)
        end
    end
    t<0 && return (1,1,0.0,false,false)
    lower=floor(Int,clamp(t,0.0,Float64(count-1)))
    residual=_pv_normalization_residual(coordinate,Float64(lower),origin,delta)
    isfinite(residual) || return (1,1,0.0,false,true)
    fraction=residual/delta
    if lower==count-1
        return (count,count,0.0,false,fraction<0)
    end
    if !isfinite(fraction) || fraction<0 || fraction>1 ||
            (fraction==0 && residual!=0) || 0<abs(fraction)<floatmin(Float64)
        return (1,1,0.0,false,true)
    end
    return (lower+1,lower+2,fraction,false,false)
end

@noinline function _structured_value_exact(field,point)
    R=Rational{BigInt}
    axes=ntuple(3) do axis
        count=(field.nx,field.ny,field.nz)[axis]
        count==1 && return (1,1,R(0),false)
        t=(R(point[axis])-R(field.origin[axis]))/R(field.delta[axis])
        field.outside!==nothing && (t<0 || t>=count-1) && return (1,1,R(0),true)
        t=clamp(t,R(0),R(count-1))
        lower=floor(Int,t);upper=min(lower+1,count-1)
        return (lower+1,upper+1,t-lower,false)
    end
    any(axis->axis[4],axes) && return field.outside::Float64
    value=R(0)
    for i in 0:1,j in 0:1,k in 0:1
        indices=(axes[1][i+1],axes[2][j+1],axes[3][k+1])
        weights=(i==0 ? 1-axes[1][3] : axes[1][3],
                 j==0 ? 1-axes[2][3] : axes[2][3],
                 k==0 ? 1-axes[3][3] : axes[3][3])
        value+=R(field.data[indices...])*weights[1]*weights[2]*weights[3]
    end
    return Float64(value)
end

function field_value(field::StructuredField,x,y,z)
    x=_float_value(x,"StructuredField","x"); y=_float_value(y,"StructuredField","y")
    z=_float_value(z,"StructuredField","z")
    point=(x,y,z);axes=ntuple(axis->_structured_axis(field,point[axis],axis),3)
    any(axis->axis[5],axes) && return _checked_field_result(
        _structured_value_exact(field,point),"StructuredField",x,y,z)
    any(axis->axis[4],axes) && return field.outside::Float64
    a,b,c=axes
    @inbounds begin
        x00=_field_lerp(field.data[a[1],b[1],c[1]],field.data[a[2],b[1],c[1]],a[3])
        x10=_field_lerp(field.data[a[1],b[2],c[1]],field.data[a[2],b[2],c[1]],a[3])
        x01=_field_lerp(field.data[a[1],b[1],c[2]],field.data[a[2],b[1],c[2]],a[3])
        x11=_field_lerp(field.data[a[1],b[2],c[2]],field.data[a[2],b[2],c[2]],a[3])
    end
    v=_field_lerp(_field_lerp(x00,x10,b[3]),_field_lerp(x01,x11,b[3]),c[3])
    return _checked_field_result(v,"StructuredField",x,y,z)
end

# ── Restrict / Constant (entity-aware) ────────────────────────────────────────

function _tagset(values,caller)
    s=Set{Int}()
    for v in values
        t=Int(v); t>0 || throw(ArgumentError("$caller: entity tags must be positive"))
        push!(s,t)
    end
    return s
end

function _topology_links(topology,key,caller)
    topology isa AbstractDict || throw(ArgumentError(
        "$caller: entity topology must be an AbstractDict"))
    raw=get(topology,key,())
    links=Tuple{Int,Int}[]
    for item in raw
        (item isa Tuple && length(item)==2 && item[1] isa Integer &&
         item[2] isa Integer) || throw(ArgumentError(
            "$caller: topology values must contain (dimension, tag) integer tuples"))
        dim=Int(item[1]); tag=Int(item[2])
        dim in 0:3 && tag>0 || throw(ArgumentError(
            "$caller: invalid topology entity ($dim,$tag)"))
        push!(links,(dim,tag))
    end
    return links
end

function _expanded_entity_sets(points,curves,surfaces,volumes,include_boundary,
                               include_embedded,boundaries,embedded,caller)
    sets=(_tagset(points,caller),_tagset(curves,caller),
          _tagset(surfaces,caller),_tagset(volumes,caller))
    seeds=Tuple{Int,Int}[]
    for dim in 0:3,tag in sets[dim+1]; push!(seeds,(dim,tag)); end
    function add_boundary!(root)
        queue=Tuple{Int,Int}[root]; seen=Set{Tuple{Int,Int}}()
        while !isempty(queue)
            key=pop!(queue); key in seen && continue; push!(seen,key)
            for child in _topology_links(boundaries,key,caller)
                push!(sets[child[1]+1],child[2]); push!(queue,child)
            end
        end
    end
    include_boundary && foreach(add_boundary!,seeds)
    if include_embedded
        for seed in seeds
            seed[1] in (2,3) || continue
            for child in _topology_links(embedded,seed,caller)
                child[1]<seed[1] || throw(ArgumentError(
                    "$caller: embedded entity $child must have lower dimension than $seed"))
                push!(sets[child[1]+1],child[2])
                # Gmsh always includes the bounding vertices of embedded curves
                # and the bounding curves/vertices of embedded surfaces,
                # independently of IncludeBoundary on the explicit seeds.
                child[1] in (1,2) && add_boundary!(child)
            end
        end
    end
    return sets
end

function _entity_hit(dim,tag,points,curves,surfaces,volumes,include_boundary)
    dim==0 && tag in points && return true
    dim==1 && tag in curves && return true
    dim==2 && tag in surfaces && return true
    dim==3 && tag in volumes && return true
    include_boundary || return false
    # Without a CAD adjacency graph, boundary inclusion is the caller's job via
    # passing the bounding entity tag. Geometric membership is handled separately.
    return false
end

"""
Gmsh `Restrict`: apply `input` only on listed entity tags. Anisotropic
inputs retain their metric and their distinct scalar operator.
"""
struct RestrictField{F<:AbstractField} <: AbstractSizeField
    input::F
    points::Set{Int}; curves::Set{Int}; surfaces::Set{Int}; volumes::Set{Int}
    include_boundary::Bool; include_embedded::Bool
end

struct RestrictAnisoField{F<:AbstractAnisoField} <: AbstractAnisoField
    input::F
    points::Set{Int}; curves::Set{Int}; surfaces::Set{Int}; volumes::Set{Int}
    include_boundary::Bool; include_embedded::Bool
end
function RestrictField(input::AbstractField; points=(), curves=(), surfaces=(), volumes=(),
                       include_boundary::Bool=true,include_embedded::Bool=true,
                       entity_boundaries=Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}(),
                       entity_embedded=Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}())
    sets=_expanded_entity_sets(points,curves,surfaces,volumes,include_boundary,
        include_embedded,entity_boundaries,entity_embedded,"RestrictField")
    input isa AbstractAnisoField && return RestrictAnisoField(
        input,sets...,include_boundary,include_embedded)
    return RestrictField{typeof(input)}(input,sets...,include_boundary,include_embedded)
end
function field_value(field::RestrictField,x,y,z)
    return field_value(field.input,x,y,z)
end
field_value(field::RestrictField,x,y,z,::Nothing)=field_value(field.input,x,y,z)
function field_value(field::RestrictField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}
    dim=Int(entity[1]); tag=Int(entity[2])
    _entity_hit(dim,tag,field.points,field.curves,field.surfaces,field.volumes,
                field.include_boundary) && return field_value(field.input,x,y,z,entity)
    return GMSH_MAX_SIZE
end

field_value(field::RestrictAnisoField,x,y,z)=field_value(field.input,x,y,z)
field_value(field::RestrictAnisoField,x,y,z,::Nothing)=field_value(field.input,x,y,z)
function field_value(field::RestrictAnisoField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}
    dim=Int(entity[1]);tag=Int(entity[2])
    _entity_hit(dim,tag,field.points,field.curves,field.surfaces,field.volumes,
                field.include_boundary) && return field_value(field.input,x,y,z,entity)
    return GMSH_MAX_SIZE
end
metric_at(field::RestrictAnisoField,x,y,z)=metric_at(field.input,x,y,z)
function metric_at(field::RestrictAnisoField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}
    dim=Int(entity[1]);tag=Int(entity[2])
    _entity_hit(dim,tag,field.points,field.curves,field.surfaces,field.volumes,
                field.include_boundary) && return metric_at(field.input,x,y,z,entity)
    return isotropic_metric(GMSH_MAX_SIZE)
end

"""Gmsh `Constant`: `VIn` on listed entities, `VOut` elsewhere."""
struct ConstantField <: AbstractSizeField
    vin::Float64; vout::Float64
    points::Set{Int}; curves::Set{Int}; surfaces::Set{Int}; volumes::Set{Int}
    include_boundary::Bool; include_embedded::Bool
end
function ConstantField(; vin::Real=GMSH_MAX_SIZE, vout::Real=GMSH_MAX_SIZE,
                       points=(), curves=(), surfaces=(), volumes=(),
                       include_boundary::Bool=true,include_embedded::Bool=true,
                       entity_boundaries=Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}(),
                       entity_embedded=Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}())
    sets=_expanded_entity_sets(points,curves,surfaces,volumes,include_boundary,
        include_embedded,entity_boundaries,entity_embedded,"ConstantField")
    return ConstantField(_float_value(vin,"ConstantField","vin"),
                         _float_value(vout,"ConstantField","vout"),
                         sets...,include_boundary,include_embedded)
end
function field_value(field::ConstantField,x,y,z)
    return GMSH_MAX_SIZE
end
field_value(field::ConstantField,x,y,z,::Nothing)=GMSH_MAX_SIZE
function field_value(field::ConstantField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}
    dim=Int(entity[1]); tag=Int(entity[2])
    _entity_hit(dim,tag,field.points,field.curves,field.surfaces,field.volumes,
                field.include_boundary) && return field.vin
    return field.vout
end

# ── Extend ────────────────────────────────────────────────────────────────────

struct _ExtendSamples
    points::Matrix{Float64}     # 3 × n
    sizes::Vector{Float64}
    tree::DistanceField
end

function _extend_samples(seeds,sizes,caller)
    pts=_point_matrix(seeds,"ExtendField")
    sz=Float64[ _positive_value(s,"ExtendField","size") for s in sizes ]
    size(pts,2)==length(sz) || throw(ArgumentError("ExtendField: seed and size counts differ"))
    size(pts,2)>0 || throw(ArgumentError("ExtendField: need at least one seed"))
    tree=DistanceField(;points=[(pts[1,j],pts[2,j],pts[3,j]) for j in 1:size(pts,2)])
    return _ExtendSamples(pts,sz,tree)
end

"""
    ExtendField(; curve_seeds, curve_sizes, surface_seeds, surface_sizes,
                dist_max=1, size_max=1, power=1, global_factor=1,
                entity_factors=Dict())

Gmsh `Extend`: extend sizes from already-meshed curve elements while meshing a
surface, and from already-meshed surface elements while meshing a volume. Samples
are boundary-element barycentres and their edge length or mean triangle-edge
length. Queries without a geometric entity, in dimensions 0/1, or without the
corresponding seed set return `GMSH_MAX_SIZE`.

Boundary sizes are divided by the target entity's factor and `global_factor`
before interpolation, matching Gmsh's later application of those factors.
The positional `ExtendField(seeds, sizes; ...)` convenience uses the same discrete
samples for both surface and volume queries; it still requires an entity context.
"""
struct ExtendField <: AbstractSizeField
    curves::Union{Nothing,_ExtendSamples}
    surfaces::Union{Nothing,_ExtendSamples}
    dist_max::Float64
    size_max::Float64
    power::Float64
    global_factor::Float64
    entity_factors::Dict{Tuple{Int,Int},Float64}
end

function ExtendField(;curve_seeds=nothing,curve_sizes=(),surface_seeds=nothing,
                     surface_sizes=(),dist_max::Real=1.0,size_max::Real=1.0,
                     power::Real=1.0,global_factor::Real=1.0,
                     entity_factors=Dict{Tuple{Int,Int},Float64}())
    curves=curve_seeds===nothing ? nothing :
           _extend_samples(curve_seeds,curve_sizes,"ExtendField")
    surfaces=surface_seeds===nothing ? nothing :
             _extend_samples(surface_seeds,surface_sizes,"ExtendField")
    dm=_positive_value(dist_max,"ExtendField","dist_max")
    sm=_positive_value(size_max,"ExtendField","size_max")
    pw=_float_value(power,"ExtendField","power")
    gf=_positive_value(global_factor,"ExtendField","global_factor")
    factors=Dict{Tuple{Int,Int},Float64}()
    entity_factors isa AbstractDict || throw(ArgumentError(
        "ExtendField: entity_factors must be a dictionary"))
    for (key,value) in entity_factors
        key isa Tuple && length(key)==2 && key[1] isa Integer && key[2] isa Integer ||
            throw(ArgumentError("ExtendField: entity-factor keys must be (dimension, tag) tuples"))
        dim=Int(key[1]);tag=Int(key[2])
        dim in 0:3 && tag>0 || throw(ArgumentError(
            "ExtendField: invalid entity-factor key $key"))
        factors[(dim,tag)]=_positive_value(value,"ExtendField","entity factor")
    end
    return ExtendField(curves,surfaces,dm,sm,pw,gf,factors)
end

function ExtendField(seeds,sizes;kwargs...)
    data=_extend_samples(seeds,sizes,"ExtendField")
    field=ExtendField(;kwargs...)
    return ExtendField(data,data,field.dist_max,field.size_max,field.power,
                       field.global_factor,field.entity_factors)
end

field_value(::ExtendField,x,y,z)=GMSH_MAX_SIZE
field_value(::ExtendField,x,y,z,::Nothing)=GMSH_MAX_SIZE

@noinline function _extend_value_exact(sample,factor,global_factor,weight,size_max)
    R=Rational{BigInt}
    return Float64(R(weight)*R(sample)/(R(factor)*R(global_factor))+
        (1-R(weight))*R(size_max))
end

function field_value(field::ExtendField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}
    p=(_float_value(x,"ExtendField","x"),_float_value(y,"ExtendField","y"),
       _float_value(z,"ExtendField","z"))
    dim=Int(entity[1]);tag=Int(entity[2])
    samples=dim==2 ? field.curves : dim==3 ? field.surfaces : nothing
    samples===nothing && return GMSH_MAX_SIZE
    best,ibest=_nearest_point(samples.tree,p)
    best>=field.dist_max && return field.size_max
    f=(field.dist_max-best)/field.dist_max
    field.power!=1 && (f=f^field.power)
    isfinite(f) || return _checked_field_result(f,"ExtendField",p...;positive=true)
    entity_factor=get(field.entity_factors,(dim,tag),1.0)
    factor=entity_factor*field.global_factor
    boundary_size=samples.sizes[ibest]/factor
    value=if !isfinite(factor) || factor<floatmin(Float64) ||
            !isfinite(boundary_size) || boundary_size==0
        _extend_value_exact(samples.sizes[ibest],entity_factor,
            field.global_factor,f,field.size_max)
    else
        _field_lerp(field.size_max,boundary_size,f)
    end
    return _checked_field_result(value,"ExtendField",p...;positive=true)
end

# ── Octree acceleration ───────────────────────────────────────────────────────

mutable struct _OctCell
    leaf::Bool
    value::Float64
    children::Vector{_OctCell}
end
function _oct_build(field,x0,y0,z0,l,level,budget::Base.RefValue{Int})
    budget[]>0 || throw(ArgumentError(
        "OctreeField: adaptive tree exceeds max_cells resource limit"))
    budget[]-=1
    vc=_checked_field_result(field_value(field,x0+l/2,y0+l/2,z0+l/2),
                             "OctreeField input",x0+l/2,y0+l/2,z0+l/2)
    split=level>0
    if level>-4 && !split
        dl=l/2
        dmax=0.0; vmin=vc
        @inbounds for i in 0:2, j in 0:2, k in 0:2
            sx=x0+i*dl; sy=y0+j*dl; sz=z0+k*dl
            w=_checked_field_result(field_value(field,sx,sy,sz),
                                    "OctreeField input",sx,sy,sz)
            dmax=max(dmax,abs(vc-w)); vmin=min(vmin,w)
            if dmax/vmin>0.2 && vmin<l
                split=true; break
            end
        end
    end
    if split && level> -4
        kids=_OctCell[]
        l2=l/2
        for (dx,dy,dz) in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1))
            push!(kids,_oct_build(field,x0+dx*l2,y0+dy*l2,z0+dz*l2,l2,level-1,budget))
        end
        return _OctCell(false,vc,kids)
    end
    return _OctCell(true,vc,_OctCell[])
end
function _oct_eval(cell::_OctCell,x,y,z)
    cell.leaf && return cell.value
    i=x>0.5 ? 1 : 0; j=y>0.5 ? 1 : 0; k=z>0.5 ? 1 : 0
    return _oct_eval(cell.children[i*4+j*2+k+1],2x-i,2y-j,2z-k)
end

"""Gmsh `Octree`: precompute another field on an adaptive octree over `bbox`."""
struct OctreeField{F<:AbstractField} <: AbstractSizeField
    input::F
    origin::NTuple{3,Float64}
    length::Float64
    root::_OctCell
end
function OctreeField(input::AbstractField, xmin,xmax,ymin,ymax,zmin,zmax;
                     max_level::Integer=4,max_cells::Integer=1_000_000)
    xa=_float_value(xmin,"OctreeField","xmin"); xb=_float_value(xmax,"OctreeField","xmax")
    ya=_float_value(ymin,"OctreeField","ymin"); yb=_float_value(ymax,"OctreeField","ymax")
    za=_float_value(zmin,"OctreeField","zmin"); zb=_float_value(zmax,"OctreeField","zmax")
    (xb>=xa && yb>=ya && zb>=za) || throw(ArgumentError(
        "OctreeField: bounding-box maxima must not be below minima"))
    l=max(xb-xa,yb-ya,zb-za)
    (isfinite(l) && l>0) || throw(ArgumentError("OctreeField: empty bounding box"))
    lv=try
        Int(max_level)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("OctreeField: max_level exceeds the platform Int range"))
    end
    lv>=0 || throw(ArgumentError("OctreeField: max_level must be non-negative"))
    lv<=32 || throw(ArgumentError("OctreeField: max_level must be at most 32"))
    cells=try
        Int(max_cells)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("OctreeField: max_cells exceeds the platform Int range"))
    end
    cells>0 || throw(ArgumentError("OctreeField: max_cells must be positive"))
    budget=Ref(cells)
    root=_oct_build(input,xa,ya,za,l,lv,budget)
    return OctreeField{typeof(input)}(input,(xa,ya,za),l,root)
end
function field_value(field::OctreeField,x,y,z)
    x=_float_value(x,"OctreeField","x"); y=_float_value(y,"OctreeField","y")
    z=_float_value(z,"OctreeField","z")
    xn=(x-field.origin[1])/field.length
    yn=(y-field.origin[2])/field.length
    zn=(z-field.origin[3])/field.length
    return _oct_eval(field.root,xn,yn,zn)
end

# ── PostView ──────────────────────────────────────────────────────────────────

# One `.pos` custom-interpolation element. The value basis is
# `Σₜ coefval[i,t] · Mₜ(u,v,w)` over exponent rows `expval` (Gmsh's
# `computeShapeFunctions` convention); when `coefgeo` is non-empty the same
# product maps reference coordinates to physical geometry, otherwise the
# family's canonical first-order map applies. Pyramid families evaluate every
# monomial Bergot-style as `uᵃvᵇwᶜ·(1-w)^(max(a,b)-a-b)`.
# Native/certified-partition geometry keeps translation-stable nodal offsets.
# Native pyramid maps and nonpartition schemes bind their coordinate
# polynomials once, with exact dyadic coefficient accumulation.
struct _PVGeometryMap
    origin::NTuple{3,Float64}
    scale::Float64
    coefficients::Matrix{Float64}
    exponents::Vector{NTuple{3,Float64}}
    normal_ratio::Float64
end

struct _PVSchemeCell
    kind::UInt8
    flat::Bool
    pyramid::Bool
    coefval::Matrix{Float64}
    expval::Vector{NTuple{3,Float64}}
    coefgeo::Matrix{Float64}
    expgeo::Vector{NTuple{3,Float64}}
    coords::Matrix{Float64}
    values::Matrix{Float64}
    geometry::Union{Nothing,_PVGeometryMap}
    native_pyramid_geometry::Bool
    native_pyramid_values::Bool
end

_PVSchemeCell(kind,flat,pyramid,cv,ev,cg,eg,coords,values,geometry)=
    _PVSchemeCell(kind,flat,pyramid,cv,ev,cg,eg,coords,values,geometry,false,false)

@inline function _pv_geometry_zero_term(kind,e)
    return (kind==1 && (e[2]>0 || e[3]>0)) ||
           ((kind==2 || kind==7) && e[3]>0)
end

# Group duplicate monomials before certification. Float64 coefficients are
# dyadic rationals; no tolerance may silently erase a supplied near-unity
# defect. Native producers separately declare the exact partition semantics
# of their rounded Lagrange coefficient tables.
function _pv_geometry_groups(kind,coefficients,exponents)
    R=Rational{BigInt}
    groups=Dict{NTuple{3,Float64},Vector{R}}()
    order=NTuple{3,Float64}[]
    for term in eachindex(exponents)
        e=ntuple(axis->iszero(exponents[term][axis]) ? 0.0 : exponents[term][axis],3)
        _pv_geometry_zero_term(kind,e) && continue
        if !haskey(groups,e)
            groups[e]=zeros(R,size(coefficients,1));push!(order,e)
        end
        for node in axes(coefficients,1)
            groups[e][node]+=R(coefficients[node,term])
        end
    end
    partition=true
    for e in order
        expected=all(iszero,e) ? R(1) : R(0)
        sum(groups[e])==expected || (partition=false)
    end
    haskey(groups,(0.0,0.0,0.0)) || (partition=false)
    return groups,order,partition
end

function _pv_geometry_map(kind,coefficients,exponents,coords)
    groups,order,partition=_pv_geometry_groups(kind,coefficients,exponents)
    partition && return nothing
    R=Rational{BigInt}
    world=zeros(R,3,length(order))
    for (term,e) in enumerate(order),axis in 1:3,node in axes(coords,2)
        world[axis,term]+=R(coords[axis,node])*groups[e][node]
    end
    constant=findfirst(e->all(iszero,e),order)
    origin=ntuple(3) do axis
        constant===nothing && return 0.0
        value=Float64(world[axis,constant])
        return isfinite(value) ? value : 0.0
    end
    # Retain the exact constant residual after choosing a representable
    # physical origin; dropping it would change a large translated custom
    # map. Variation, not the untransformed control hull, sets the scale.
    if constant!==nothing
        for axis in 1:3;world[axis,constant]-=R(origin[axis]);end
    end
    magnitude=maximum(abs,world;init=R(0))
    iszero(magnitude) && return _PVGeometryMap(origin,0.0,zeros(3,length(order)),order,1.0)
    scale=Float64(magnitude)
    isfinite(scale) || (scale=floatmax(Float64))
    iszero(scale) && (scale=nextfloat(0.0))
    normalized=Float64.(world./R(scale))
    all(isfinite,normalized) || throw(ArgumentError(
        "PostViewField: custom geometry exceeds normalized Float64 range"))
    previous=_pv_control_scale(coords)
    ratio=previous>0 ? Float64(R(scale)/R(previous)) : 1.0
    return _PVGeometryMap(origin,scale,normalized,order,ratio)
end

function _pv_native_pyramid_geometry(coefficients,exponents,coords)
    origin=(coords[1,1],coords[2,1],coords[3,1])
    scale=_pv_control_scale(coords)
    scale>0 || return nothing
    R=Rational{BigInt}
    relative=[(R(coords[axis,node])-R(origin[axis]))/R(scale)
        for axis in 1:3,node in axes(coords,2)]
    normalized=zeros(Float64,3,size(coefficients,2))
    # High-order edge traces have large cancelling nodal coefficients. Bind
    # their offset polynomial before queries instead of repeating the nodal
    # sum at each Newton step. Every supplied dyadic term is retained.
    for term in axes(coefficients,2),axis in 1:3
        value=R(0)
        for node in axes(coords,2)
            value+=R(coefficients[node,term])*relative[axis,node]
        end
        normalized[axis,term]=Float64(value)
    end
    all(isfinite,normalized) || throw(ArgumentError(
        "PostViewField: native pyramid geometry exceeds normalized Float64 range"))
    return _PVGeometryMap(origin,scale,normalized,exponents,1.0)
end

function _PVSchemeCell(kind,flat,pyramid,cv,ev,cg,eg,coords,values;
                       native_geometry::Bool=false,
                       native_pyramid_geometry::Bool=false,
                       native_pyramid_values::Bool=false)
    geometry=flat ? nothing : native_geometry ?
        (pyramid ? _pv_native_pyramid_geometry(cg,eg,coords) : nothing) :
        _pv_geometry_map(kind,cg,eg,coords)
    return _PVSchemeCell(kind,flat,pyramid,cv,ev,cg,eg,coords,values,geometry,
        pyramid && native_pyramid_geometry,pyramid && native_pyramid_values)
end

@inline _pv_scheme_with_values(cell::_PVSchemeCell,values)=
    _PVSchemeCell(cell.kind,cell.flat,cell.pyramid,cell.coefval,cell.expval,
        cell.coefgeo,cell.expgeo,cell.coords,values,cell.geometry,
        cell.native_pyramid_geometry,cell.native_pyramid_values)

@inline _pv_scheme_base(cell::_PVSchemeCell)=cell.geometry===nothing ?
    (cell.coords[1,1],cell.coords[2,1],cell.coords[3,1]) : cell.geometry.origin

# `_postview_cell_kind` codes reused for the scheme-cell reference domains:
# line=1, triangle=2, tetrahedron=3, hexahedron=4, prism=5, pyramid=6,
# quadrangle=7 (scheme cells themselves dispatch as kind 8).
const _POSTVIEW_SCHEME_KIND=(line=UInt8(1),triangle=UInt8(2),
    tetrahedron=UInt8(3),hexahedron=UInt8(4),prism=UInt8(5),
    pyramid=UInt8(6),quadrangle=UInt8(7))
const _POSTVIEW_SCHEME_SAMPLE_MSH=(line=8,triangle=9,quadrangle=10,
    tetrahedron=11,hexahedron=12,prism=13,pyramid=14)

"""
    PostViewField(coords, values; points=nothing, lines=(), triangles=(),
                  quadrangles=(), tetrahedra=(), hexahedra=(), prisms=(),
                  pyramids=(), crop_negative=true, use_closest=true,
                  reference_tolerance=1e-6, max_nodes=1_000_000,
                  max_elements=1_000_000)

Gmsh `PostView` on first-order list data. `coords` is `3×n`. Scalar `values`
can be a length-`n` vector or a `1×n` matrix; vector and tensor values are `3×n`
and `9×n` matrices; multiple time steps pass a `c×n×steps` array and select one
with `time` (all steps are validated, the selected step is stored). Connectivity
is 1-based and can be an
arity-by-element matrix or an iterable of index tuples. When no connectivity is
supplied, every column remains a point element, preserving the original API.
With explicit topology, point elements are absent unless supplied through
`points`.

Queries use Gmsh's first-order reference-element interpolants for points, lines,
triangles, planar quadrangles, tetrahedra, hexahedra, prisms and pyramids. If no
element contains the query, `use_closest=true` retries at the closest active
node. Scalar data returns the interpolant; vector data returns the Euclidean norm
of the interpolated vector, matching the scalar operator of Gmsh's `PostView`
field. The scalar operator of tensor data is [`GMSH_MAX_SIZE`](@ref), as Gmsh
does; tensor views are instead evaluated through [`metric_raw`](@ref) and
[`metric_at`](@ref), or wrapped as a [`PostViewAnisoField`](@ref) so the field
composes with anisotropic combinators and `refine_to_size`.
Non-positive scalar results become `GMSH_MAX_SIZE` when `crop_negative=true`.

Element records built through `PostViewField(records)` may additionally carry
a `.scheme` (`Post.PosScheme`-compatible) custom-interpolation basis — the
`SL2`/`INTERPOLATION_SCHEME` high-order `.pos` extension. Scheme elements are
stored as `_PVSchemeCell`s: the value basis evaluates
`Σₜ coefval[i,t]·Mₜ` and an optional `coefgeo`/`expgeo` pair curves the
reference map, inverted per query by Newton iteration. Mixed component counts
and non-planar first-order quadrangles are still rejected.
Vector norms use overflow-safe arithmetic; results that are not representable
as finite `Float64` values are rejected by the field-result contract.
"""
struct PostViewField <: AbstractSizeField
    coords::Matrix{Float64}
    values::Vector{Float64}
    num_components::UInt8
    points::Matrix{Int32}
    lines::Matrix{Int32}
    triangles::Matrix{Int32}
    quadrangles::Matrix{Int32}
    tetrahedra::Matrix{Int32}
    hexahedra::Matrix{Int32}
    prisms::Matrix{Int32}
    pyramids::Matrix{Int32}
    crop_negative::Bool
    use_closest::Bool
    reference_tolerance::Float64
    tree::DistanceField
    bvh_order::Vector{Int}
    bvh_lo::Vector{NTuple{3,Float64}}
    bvh_hi::Vector{NTuple{3,Float64}}
    bvh_left::Vector{Int}
    bvh_right::Vector{Int}
    bvh_first::Vector{Int}
    bvh_count::Vector{Int}
    cell_lo::Vector{NTuple{3,Float64}}
    cell_hi::Vector{NTuple{3,Float64}}
    scheme_cells::Vector{_PVSchemeCell}
end

const _POSTVIEW_BVH_LEAF_SIZE=8

function _postview_limit(value::Integer,name::AbstractString)
    value isa Bool && throw(ArgumentError("PostViewField: $name must be an integer"))
    limit=try
        Int(value)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("PostViewField: $name exceeds the platform Int range"))
    end
    limit>0 || throw(ArgumentError("PostViewField: $name must be positive"))
    return limit
end

@inline function _postview_index(value,n::Int,what::AbstractString)
    (value isa Integer && !(value isa Bool)) || throw(ArgumentError(
        "PostViewField: $what indices must be integers"))
    index=try
        Int(value)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("PostViewField: $what index $value exceeds the platform Int range"))
    end
    1<=index<=n || throw(ArgumentError(
        "PostViewField: $what index $value is outside 1:$n"))
    return Int32(index)
end

function _postview_connectivity(input,arity::Int,n::Int,what::AbstractString,
                                remaining::Int)
    if input isa AbstractMatrix
        size(input,1)==arity || throw(ArgumentError(
            "PostViewField: $what connectivity must have $arity rows"))
        count=size(input,2)
        count<=remaining || throw(ArgumentError(
            "PostViewField: element count exceeds max_elements"))
        result=Matrix{Int32}(undef,arity,count)
        row_axes=axes(input,1); column_axes=axes(input,2)
        @inbounds for (j,source_j) in enumerate(column_axes),
                      (i,source_i) in enumerate(row_axes)
            result[i,j]=_postview_index(input[source_i,source_j],n,what)
        end
        return result
    end
    count=try
        length(input)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError(
            "PostViewField: $what connectivity must be a matrix or a finite iterable with length"))
    end
    count>=0 || throw(ArgumentError(
        "PostViewField: $what connectivity reported a negative length"))
    count<=remaining || throw(ArgumentError(
        "PostViewField: element count exceeds max_elements"))
    result=Matrix{Int32}(undef,arity,count)
    seen=0
    for cell in input
        seen+=1
        seen<=count || throw(ArgumentError(
            "PostViewField: $what connectivity yielded more entries than its length"))
        if arity==1 && cell isa Integer
            result[1,seen]=_postview_index(cell,n,what)
        else
            cell_length=try
                length(cell)
            catch err
                err isa InterruptException && rethrow()
                throw(ArgumentError(
                    "PostViewField: each $what entry must contain $arity indices"))
            end
            cell_length==arity || throw(ArgumentError(
                "PostViewField: each $what entry must contain $arity indices"))
            for i in 1:arity
                result[i,seen]=_postview_index(cell[i],n,what)
            end
        end
    end
    seen==count || throw(ArgumentError(
        "PostViewField: $what connectivity yielded fewer entries than its length"))
    return result
end

@inline _postview_point(coords,i::Integer)=
    (coords[1,i],coords[2,i],coords[3,i])

@inline function _postview_cross(a,b)
    return (a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],
            a[1]*b[2]-a[2]*b[1])
end

@inline _postview_det(a,b,c)=_dot3(a,_postview_cross(b,c))

@inline function _postview_shape(kind::UInt8,slot::Int,u,v,w)
    if kind==7 # quadrangle
        slot==1 && return 0.25*(1-u)*(1-v)
        slot==2 && return 0.25*(1+u)*(1-v)
        slot==3 && return 0.25*(1+u)*(1+v)
        return 0.25*(1-u)*(1+v)
    elseif kind==4 # hexahedron
        slot==1 && return 0.125*(1-u)*(1-v)*(1-w)
        slot==2 && return 0.125*(1+u)*(1-v)*(1-w)
        slot==3 && return 0.125*(1+u)*(1+v)*(1-w)
        slot==4 && return 0.125*(1-u)*(1+v)*(1-w)
        slot==5 && return 0.125*(1-u)*(1-v)*(1+w)
        slot==6 && return 0.125*(1+u)*(1-v)*(1+w)
        slot==7 && return 0.125*(1+u)*(1+v)*(1+w)
        return 0.125*(1-u)*(1+v)*(1+w)
    elseif kind==5 # prism
        slot==1 && return 0.5*(1-u-v)*(1-w)
        slot==2 && return 0.5*u*(1-w)
        slot==3 && return 0.5*v*(1-w)
        slot==4 && return 0.5*(1-u-v)*(1+w)
        slot==5 && return 0.5*u*(1+w)
        return 0.5*v*(1+w)
    elseif kind==6 # pyramid
        r=(w!=1 && slot!=5) ? u*v*w/(1-w) : zero(u+v+w)
        slot==1 && return 0.25*((1-u)*(1-v)-w+r)
        slot==2 && return 0.25*((1+u)*(1-v)-w-r)
        slot==3 && return 0.25*((1+u)*(1+v)-w+r)
        slot==4 && return 0.25*((1-u)*(1+v)-w-r)
        return w
    end
    throw(ErrorException("PostViewField: internal unsupported shape kind $kind"))
end

@inline function _postview_shape_gradient(kind::UInt8,slot::Int,u,v,w)
    if kind==7
        slot==1 && return (-0.25*(1-v),-0.25*(1-u),0.0)
        slot==2 && return ( 0.25*(1-v),-0.25*(1+u),0.0)
        slot==3 && return ( 0.25*(1+v), 0.25*(1+u),0.0)
        return (-0.25*(1+v),0.25*(1-u),0.0)
    elseif kind==4
        slot==1 && return (-0.125*(1-v)*(1-w),-0.125*(1-u)*(1-w),-0.125*(1-u)*(1-v))
        slot==2 && return ( 0.125*(1-v)*(1-w),-0.125*(1+u)*(1-w),-0.125*(1+u)*(1-v))
        slot==3 && return ( 0.125*(1+v)*(1-w), 0.125*(1+u)*(1-w),-0.125*(1+u)*(1+v))
        slot==4 && return (-0.125*(1+v)*(1-w), 0.125*(1-u)*(1-w),-0.125*(1-u)*(1+v))
        slot==5 && return (-0.125*(1-v)*(1+w),-0.125*(1-u)*(1+w), 0.125*(1-u)*(1-v))
        slot==6 && return ( 0.125*(1-v)*(1+w),-0.125*(1+u)*(1+w), 0.125*(1+u)*(1-v))
        slot==7 && return ( 0.125*(1+v)*(1+w), 0.125*(1+u)*(1+w), 0.125*(1+u)*(1+v))
        return (-0.125*(1+v)*(1+w),0.125*(1-u)*(1+w),0.125*(1-u)*(1+v))
    elseif kind==5
        slot==1 && return (-0.5*(1-w),-0.5*(1-w),-0.5*(1-u-v))
        slot==2 && return ( 0.5*(1-w),0.0,-0.5*u)
        slot==3 && return (0.0,0.5*(1-w),-0.5*v)
        slot==4 && return (-0.5*(1+w),-0.5*(1+w),0.5*(1-u-v))
        slot==5 && return ( 0.5*(1+w),0.0,0.5*u)
        return (0.0,0.5*(1+w),0.5*v)
    elseif kind==6
        if w==1
            slot==1 && return (-0.25,-0.25,-0.25)
            slot==2 && return ( 0.25,-0.25,-0.25)
            slot==3 && return ( 0.25, 0.25,-0.25)
            slot==4 && return (-0.25, 0.25,-0.25)
            return (0.0,0.0,1.0)
        end
        denominator=1-w
        rr=u*v/denominator+u*v*w/(denominator*denominator)
        slot==1 && return (0.25*(-(1-v)+v*w/denominator),
                            0.25*(-(1-u)+u*w/denominator),0.25*(-1+rr))
        slot==2 && return (0.25*((1-v)-v*w/denominator),
                            0.25*(-(1+u)-u*w/denominator),0.25*(-1-rr))
        slot==3 && return (0.25*((1+v)+v*w/denominator),
                            0.25*((1+u)+u*w/denominator),0.25*(-1+rr))
        slot==4 && return (0.25*(-(1+v)-v*w/denominator),
                            0.25*((1-u)-u*w/denominator),0.25*(-1-rr))
        return (0.0,0.0,1.0)
    end
    throw(ErrorException("PostViewField: internal unsupported gradient kind $kind"))
end

@inline function _postview_relative(coords,index::Integer,base::Integer,d::Int,
                                    scale::Float64)
    delta=coords[d,index]-coords[d,base]
    return isfinite(delta) ? delta/scale :
           coords[d,index]/scale-coords[d,base]/scale
end

function _postview_cell_scale(coords,cells,j,arity::Int)
    base=cells[1,j]; scale=0.0
    @inbounds for slot in 2:arity, d in 1:3
        delta=coords[d,cells[slot,j]]-coords[d,base]
        if isfinite(delta)
            scale=max(scale,abs(delta))
        else
            scale=max(scale,abs(coords[d,cells[slot,j]]),abs(coords[d,base]))
        end
    end
    return scale
end

@inline function _postview_reference_jacobian(coords,cells,j,arity::Int,
                                               kind::UInt8,u,v,w,scale)
    du=(0.0,0.0,0.0);dv=(0.0,0.0,0.0);dw=(0.0,0.0,0.0)
    base=cells[1,j]
    @inbounds for slot in 1:arity
        gradient=_postview_shape_gradient(kind,slot,u,v,w)
        index=cells[slot,j]
        q=(_postview_relative(coords,index,base,1,scale),
           _postview_relative(coords,index,base,2,scale),
           _postview_relative(coords,index,base,3,scale))
        du=(muladd(q[1],gradient[1],du[1]),muladd(q[2],gradient[1],du[2]),
            muladd(q[3],gradient[1],du[3]))
        dv=(muladd(q[1],gradient[2],dv[1]),muladd(q[2],gradient[2],dv[2]),
            muladd(q[3],gradient[2],dv[3]))
        dw=(muladd(q[1],gradient[3],dw[1]),muladd(q[2],gradient[3],dw[2]),
            muladd(q[3],gradient[3],dw[3]))
    end
    if kind==7
        a=( _postview_relative(coords,cells[2,j],base,1,scale),
            _postview_relative(coords,cells[2,j],base,2,scale),
            _postview_relative(coords,cells[2,j],base,3,scale))
        b=( _postview_relative(coords,cells[3,j],base,1,scale),
            _postview_relative(coords,cells[3,j],base,2,scale),
            _postview_relative(coords,cells[3,j],base,3,scale))
        normal=_postview_cross(a,b)
        physical_scale=(normal[1]*scale,normal[2]*scale,normal[3]*scale)
        # Gmsh inserts the physical (length-squared) surface normal as the
        # artificial third Jacobian row. Restore that relative scaling after
        # normalizing coordinates; for extreme data, retain the finite
        # normalized normal instead of manufacturing an infinite Jacobian.
        usable_physical_scale=all(isfinite,physical_scale) &&
            (!iszero(physical_scale[1]) || !iszero(physical_scale[2]) ||
             !iszero(physical_scale[3]))
        dw=usable_physical_scale ? physical_scale : normal
    end
    return du,dv,dw
end

function _postview_triangle_nondegenerate(coords,cell,j)
    a=_postview_point(coords,cell[1,j]);b=_postview_point(coords,cell[2,j])
    c=_postview_point(coords,cell[3,j])
    return _postview_orient2_nonzero(a[1],a[2],b[1],b[2],c[1],c[2]) ||
           _postview_orient2_nonzero(a[1],a[3],b[1],b[3],c[1],c[3]) ||
           _postview_orient2_nonzero(a[2],a[3],b[2],b[3],c[2],c[3])
end

@inline function _postview_orient2_nonzero(ax,ay,bx,by,cx,cy)
    orient2((ax,ay),(bx,by),(cx,cy))!=0 && return true
    # `orient2` deliberately optimizes zero-product cases. At the extreme ends
    # of Float64, however, a finite subtraction can overflow and turn 0*Inf
    # into NaN; confirm an apparent zero exactly before rejecting list data.
    axr=_metric_rational(ax);ayr=_metric_rational(ay)
    bxr=_metric_rational(bx);byr=_metric_rational(by)
    cxr=_metric_rational(cx);cyr=_metric_rational(cy)
    return (bxr-axr)*(cyr-ayr)-(byr-ayr)*(cxr-axr)!=0
end

function _postview_tetrahedron_nondegenerate(coords,cell,j)
    a=_postview_point(coords,cell[1,j]);b=_postview_point(coords,cell[2,j])
    c=_postview_point(coords,cell[3,j]);d=_postview_point(coords,cell[4,j])
    return orient3(a,b,c,d)!=0
end

function _postview_unique_cell(cell,j,arity::Int,what::AbstractString)
    @inbounds for a in 1:arity-1, b in a+1:arity
        cell[a,j]!=cell[b,j] || throw(ArgumentError(
            "PostViewField: $what $j repeats a node index"))
    end
    return nothing
end

function _postview_nonlinear_nondegenerate(coords,cell,j,arity::Int,kind::UInt8)
    scale=_postview_cell_scale(coords,cell,j,arity)
    scale>0 || return false
    du,dv,dw=_postview_reference_jacobian(
        coords,cell,j,arity,kind,0.0,0.0,0.0,scale)
    determinant=_postview_det(du,dv,dw)
    return isfinite(determinant) && !iszero(determinant)
end

function _postview_quadrangle_planar(coords,cell,j)
    scale=_postview_cell_scale(coords,cell,j,4)
    scale>0 || return false
    base=cell[1,j]
    a=ntuple(d->_postview_relative(coords,cell[2,j],base,d,scale),3)
    b=ntuple(d->_postview_relative(coords,cell[3,j],base,d,scale),3)
    c=ntuple(d->_postview_relative(coords,cell[4,j],base,d,scale),3)
    normal=_postview_cross(a,b);normal_length=hypot(normal...)
    (isfinite(normal_length) && normal_length>0) || return false
    distance=abs(_dot3(c,normal))/normal_length
    # Affine construction in Float64 can leave an exact-predicate residue of a
    # few ulps. Accept only that rounding envelope, not geometrically warped
    # quadrangles whose Gmsh reference lookup is not reliable.
    return isfinite(distance) && distance<=128eps(Float64)
end

function _validate_postview_cells(coords,lines,triangles,quadrangles,
                                  tetrahedra,hexahedra,prisms,pyramids)
    @inbounds for j in axes(lines,2)
        a=lines[1,j];b=lines[2,j]
        a!=b && _postview_point(coords,a)!=_postview_point(coords,b) ||
            throw(ArgumentError("PostViewField: line $j is degenerate"))
    end
    @inbounds for j in axes(triangles,2)
        a=triangles[1,j];b=triangles[2,j];c=triangles[3,j]
        (a!=b && a!=c && b!=c) || throw(ArgumentError(
            "PostViewField: triangle $j repeats a node index"))
        _postview_triangle_nondegenerate(coords,triangles,j) || throw(ArgumentError(
            "PostViewField: triangle $j is degenerate"))
    end
    @inbounds for j in axes(quadrangles,2)
        _postview_unique_cell(quadrangles,j,4,"quadrangle")
        _postview_quadrangle_planar(coords,quadrangles,j) || throw(ArgumentError(
            "PostViewField: quadrangle $j is non-planar; warped first-order list quadrangles are unsupported"))
        _postview_nonlinear_nondegenerate(coords,quadrangles,j,4,UInt8(7)) ||
            throw(ArgumentError("PostViewField: quadrangle $j is degenerate"))
    end
    @inbounds for j in axes(tetrahedra,2)
        a=tetrahedra[1,j];b=tetrahedra[2,j]
        c=tetrahedra[3,j];d=tetrahedra[4,j]
        (a!=b && a!=c && a!=d && b!=c && b!=d && c!=d) || throw(ArgumentError(
            "PostViewField: tetrahedron $j repeats a node index"))
        _postview_tetrahedron_nondegenerate(coords,tetrahedra,j) ||
            throw(ArgumentError("PostViewField: tetrahedron $j is degenerate"))
    end
    @inbounds for (cells,arity,kind,what) in
            ((hexahedra,8,UInt8(4),"hexahedron"),
             (prisms,6,UInt8(5),"prism"),(pyramids,5,UInt8(6),"pyramid"))
        for j in axes(cells,2)
            _postview_unique_cell(cells,j,arity,what)
            _postview_nonlinear_nondegenerate(coords,cells,j,arity,kind) ||
                throw(ArgumentError("PostViewField: $what $j is degenerate"))
        end
    end
    return nothing
end

@inline function _postview_cell_kind(field,id::Int)
    nt=size(field.tetrahedra,2);nh=size(field.hexahedra,2)
    ni=size(field.prisms,2);ny=size(field.pyramids,2)
    ntri=size(field.triangles,2);nq=size(field.quadrangles,2);nl=size(field.lines,2)
    id<=nt && return UInt8(3),id
    id-=nt;id<=nh && return UInt8(4),id
    id-=nh;id<=ni && return UInt8(5),id
    id-=ni;id<=ny && return UInt8(6),id
    id-=ny;id<=ntri && return UInt8(2),id
    id-=ntri;id<=nq && return UInt8(7),id
    id-=nq;id<=nl && return UInt8(1),id
    id-=nl;np=size(field.points,2)
    id<=np && return UInt8(0),id
    return UInt8(8),id-np
end

@inline function _postview_cell_indices(tetrahedra,hexahedra,prisms,pyramids,
                                        triangles,quadrangles,lines,points,id::Int)
    nt=size(tetrahedra,2);nh=size(hexahedra,2);ni=size(prisms,2)
    ny=size(pyramids,2);ntri=size(triangles,2);nq=size(quadrangles,2)
    nl=size(lines,2)
    if id<=nt
        return tetrahedra,id,4
    end
    id-=nt;id<=nh && return hexahedra,id,8
    id-=nh;id<=ni && return prisms,id,6
    id-=ni;id<=ny && return pyramids,id,5
    id-=ny;id<=ntri && return triangles,id,3
    id-=ntri;id<=nq && return quadrangles,id,4
    id-=nq;id<=nl && return lines,id,2
    return points,id-nl,1
end

@inline function _postview_saturating_sub(x::Float64,y::Float64)
    value=x-y
    return isfinite(value) ? value : -floatmax(Float64)
end

@inline function _postview_saturating_add(x::Float64,y::Float64)
    value=x+y
    return isfinite(value) ? value : floatmax(Float64)
end

# Bound the complete geometry map, not a finite sample of its nodal hull.
# All native polynomial bases use nonnegative integer exponents. On simplex
# coordinates every monomial lies in [0,1]; signed tensor coordinates add the
# odd-power sign. On a pyramid |u|,|v| <= 1-w, hence the Bergot factor
# u^i*v^j*w^k/(1-w)^min(i,j) also has magnitude <= 1. The apex clamp only
# reduces that magnitude. Outward Float64 intervals enclose coefficient
# cancellation and coordinate differences without per-cell BigInt storage.
function _pv_scheme_monomial_range(kind::UInt8,e::NTuple{3,Float64})
    all(x->isfinite(x) && x>=0 && isinteger(x),e) || return nothing
    if (kind==1 && (e[2]>0 || e[3]>0)) ||
       ((kind==2 || kind==7) && e[3]>0)
        return (0,0)
    end
    all(iszero,e) && return (1,1)
    odd1=rem(e[1],2.0)==1.0
    odd2=rem(e[2],2.0)==1.0
    odd3=rem(e[3],2.0)==1.0
    signed=kind==1 ? odd1 : kind==4 ? odd1 || odd2 || odd3 :
        kind==5 ? odd3 : (kind==6 || kind==7) ? odd1 || odd2 : false
    return signed ? (-1,1) : (0,1)
end

# The map evaluates normalized offsets, coefficient/monomial products and
# node-by-node FMAs. Grouping coefficients for tighter real-polynomial bounds
# changes that evaluation order. Enclose its floating roundoff separately,
# including normalization, basis products, accumulation, and final rescaling.
function _pv_scheme_roundoff(cell,ranges)
    nodes,terms=size(cell.coefgeo)
    operations=nextfloat(32.0+nextfloat(8.0*nextfloat(Float64(nodes)*Float64(terms))))
    for exponent in cell.expgeo,degree in exponent
        operations=nextfloat(operations+nextfloat(16.0*degree))
    end
    mu=nextfloat(operations*(eps(Float64)/2))
    isfinite(mu) && mu<0.5 || return nothing
    gamma=nextfloat(mu/prevfloat(1.0-mu))
    masses=zeros(Float64,nodes)
    for node in 1:nodes,term in 1:terms
        ranges[term]==(0,0) && continue
        masses[node]=nextfloat(masses[node]+abs(cell.coefgeo[node,term]))
    end
    all(isfinite,masses) || return nothing
    return (;operations,gamma,masses,scale=_pv_scheme_scale(cell))
end

function _pv_scheme_axis_bounds(cell,axis,ranges,roundoff)
    extent=floatmax(Float64)
    full=(-extent,extent)
    base=cell.coords[axis,1]
    lo=base;hi=base
    for term in eachindex(cell.expgeo)
        range=ranges[term]
        range==(0,0) && continue
        alpha_lo=0.0;alpha_hi=0.0
        for node in axes(cell.coords,2)
            coefficient=cell.coefgeo[node,term]
            iszero(coefficient) && continue
            coordinate=cell.coords[axis,node]
            coordinate==base && continue
            delta=coordinate-base
            isfinite(delta) || return full
            delta_lo=prevfloat(delta);delta_hi=nextfloat(delta)
            product_lo=prevfloat(coefficient*(coefficient>0 ? delta_lo : delta_hi))
            product_hi=nextfloat(coefficient*(coefficient>0 ? delta_hi : delta_lo))
            alpha_lo=prevfloat(alpha_lo+product_lo)
            alpha_hi=nextfloat(alpha_hi+product_hi)
            isfinite(alpha_lo) && isfinite(alpha_hi) || return full
        end
        if range==(-1,1)
            radius=max(abs(alpha_lo),abs(alpha_hi))
            term_lo=-radius;term_hi=radius
        elseif range==(1,1)
            term_lo=alpha_lo;term_hi=alpha_hi
        else
            term_lo=min(0.0,alpha_lo);term_hi=max(0.0,alpha_hi)
        end
        lo=prevfloat(lo+term_lo);hi=nextfloat(hi+term_hi)
        isfinite(lo) && isfinite(hi) || return full
    end
    magnitude=0.0;mass=0.0
    for node in axes(cell.coords,2)
        coordinate=cell.coords[axis,node]
        # A zero offset is represented exactly and contributes no map error.
        coordinate==base && continue
        coefficient_mass=roundoff.masses[node]
        coordinate_mass=nextfloat(abs(coordinate)+abs(base))
        magnitude=nextfloat(magnitude+nextfloat(coordinate_mass*coefficient_mass))
        mass=nextfloat(mass+coefficient_mass)
    end
    isfinite(magnitude) && isfinite(mass) || return full
    # Include absolute subnormal errors, especially a normalized offset that
    # underflows before multiplication by a very large cell scale.
    tiny=nextfloat(0.0)
    floor=nextfloat(tiny*max(1.0,roundoff.scale))
    floor=nextfloat(floor*roundoff.operations)
    floor=nextfloat(floor*nextfloat(mass+1.0))
    envelope=nextfloat(nextfloat(roundoff.gamma*magnitude)+floor)
    isfinite(envelope) || return full
    lo=prevfloat(lo-envelope);hi=nextfloat(hi+envelope)
    return isfinite(lo) && isfinite(hi) ? (lo,hi) : full
end

# Bound the same rebased floating program used by the inverse. Each
# coefficient conversion is enclosed by one outward ulp; the separate
# arithmetic envelope covers monomials, FMAs, rescaling and origin addition.
function _pv_rebased_geometry_bounds(cell)
    geometry=cell.geometry
    extent=floatmax(Float64);full=((-extent,-extent,-extent),(extent,extent,extent))
    ranges=Tuple{Int,Int}[]
    operations=32.0+8.0*length(geometry.exponents)
    for e in geometry.exponents
        range=_pv_scheme_monomial_range(cell.kind,e)
        range===nothing && return full
        push!(ranges,range)
        for degree in e;operations=nextfloat(operations+nextfloat(16.0*degree));end
    end
    mu=nextfloat(operations*(eps(Float64)/2))
    isfinite(mu) && mu<0.5 || return full
    gamma=nextfloat(mu/prevfloat(1.0-mu))
    roundoff_operations=operations
    bounds=ntuple(3) do axis
        if all(term->iszero(geometry.coefficients[axis,term]),axes(geometry.coefficients,2))
            value=geometry.origin[axis]
            return (value,value)
        end
        lo=0.0;hi=0.0;mass=0.0
        for term in eachindex(ranges)
            range=ranges[term];range==(0,0) && continue
            c=geometry.coefficients[axis,term]
            iszero(c) && continue
            lower=prevfloat(c);upper=nextfloat(c)
            if range==(-1,1)
                radius=max(abs(lower),abs(upper));lower=-radius;upper=radius
            elseif range!=(1,1)
                lower=min(0.0,lower);upper=max(0.0,upper)
            end
            lo=prevfloat(lo+lower);hi=nextfloat(hi+upper)
            mass=nextfloat(mass+abs(c))
        end
        norm_floor=nextfloat(nextfloat(0.0)*roundoff_operations)
        norm_floor=nextfloat(norm_floor*nextfloat(mass+1.0))
        norm_error=nextfloat(nextfloat(gamma*mass)+norm_floor)
        lo=prevfloat(lo-norm_error);hi=nextfloat(hi+norm_error)
        scale=geometry.scale;origin=geometry.origin[axis]
        lo=prevfloat(origin+prevfloat(scale*lo));hi=nextfloat(origin+nextfloat(scale*hi))
        # Account for query normalization too, including large physical
        # translations perpendicular to an otherwise very thin element.
        magnitude=nextfloat(abs(origin)+nextfloat(scale*mass))
        floor=nextfloat(nextfloat(0.0)*max(1.0,scale))
        floor=nextfloat(nextfloat(floor*roundoff_operations)*nextfloat(mass+1.0))
        error=nextfloat(nextfloat(gamma*magnitude)+floor)
        lower=prevfloat(lo-error);upper=nextfloat(hi+error)
        return isfinite(lower) && isfinite(upper) ? (lower,upper) : (-extent,extent)
    end
    return (ntuple(axis->bounds[axis][1],3),ntuple(axis->bounds[axis][2],3))
end

function _pv_scheme_geometry_bounds(cell)
    cell.geometry===nothing || return _pv_rebased_geometry_bounds(cell)
    ranges=Tuple{Int,Int}[]
    for exponent in cell.expgeo
        range=_pv_scheme_monomial_range(cell.kind,exponent)
        # Non-polynomial user schemes need a conservative candidate box too;
        # final inversion/domain certificates continue to decide membership.
        if range===nothing
            extent=floatmax(Float64)
            return ((-extent,-extent,-extent),(extent,extent,extent))
        end
        push!(ranges,range)
    end
    roundoff=_pv_scheme_roundoff(cell,ranges)
    if roundoff===nothing
        extent=floatmax(Float64)
        return ((-extent,-extent,-extent),(extent,extent,extent))
    end
    bounds=ntuple(axis->_pv_scheme_axis_bounds(cell,axis,ranges,roundoff),3)
    return (ntuple(axis->bounds[axis][1],3),ntuple(axis->bounds[axis][2],3))
end

include("PostViewCertificateBounds.jl")

function _build_postview_bvh(coords,tetrahedra,hexahedra,prisms,pyramids,
                             triangles,quadrangles,lines,points,scheme_cells,reference_tolerance)
    nfirst=sum(size(cells,2) for cells in
        (tetrahedra,hexahedra,prisms,pyramids,triangles,quadrangles,lines,points))
    ncells=nfirst+length(scheme_cells)
    primitive_lo=Matrix{Float64}(undef,3,ncells)
    primitive_hi=Matrix{Float64}(undef,3,ncells)
    centroid=Matrix{Float64}(undef,3,ncells)
    @inbounds for id in 1:ncells
        compact_padding=nothing
        if id<=nfirst
            cells,j,arity=_postview_cell_indices(
                tetrahedra,hexahedra,prisms,pyramids,
                triangles,quadrangles,lines,points,id)
            for k in 1:3
                lo=Inf;hi=-Inf
                for slot in 1:arity
                    value=coords[k,cells[slot,j]]
                    lo=min(lo,value);hi=max(hi,value)
                end
                primitive_lo[k,id]=lo;primitive_hi[k,id]=hi
            end
            dx=primitive_hi[1,id]-primitive_lo[1,id]
            dy=primitive_hi[2,id]-primitive_lo[2,id]
            dz=primitive_hi[3,id]-primitive_lo[3,id]
            diagonal=hypot(dx,dy,dz)
            compact_padding=isfinite(diagonal) ? 0.01diagonal : floatmax(Float64)
            kind=cells===tetrahedra ? UInt8(3) : cells===hexahedra ? UInt8(4) :
                 cells===prisms ? UInt8(5) : cells===pyramids ? UInt8(6) :
                 cells===triangles ? UInt8(2) : cells===quadrangles ? UInt8(7) :
                 cells===lines ? UInt8(1) : UInt8(0)
            if kind!=0
                lower,upper=_pv_compact_certificate_bounds(coords,cells,j,kind,reference_tolerance)
                for k in 1:3
                    primitive_lo[k,id]=min(primitive_lo[k,id],lower[k])
                    primitive_hi[k,id]=max(primitive_hi[k,id],upper[k])
                end
            end
        else
            cell=scheme_cells[id-nfirst]
            ccoords=cell.coords
            for k in 1:3
                lo=Inf;hi=-Inf
                for i in axes(ccoords,2)
                    value=ccoords[k,i]
                    lo=min(lo,value);hi=max(hi,value)
                end
                primitive_lo[k,id]=lo;primitive_hi[k,id]=hi
            end
            if !cell.flat || reference_tolerance>0
                lower,upper=_pv_scheme_certificate_bounds(cell,reference_tolerance)
                for k in 1:3
                    primitive_lo[k,id]=cell.geometry===nothing ? min(primitive_lo[k,id],lower[k]) : lower[k]
                    primitive_hi[k,id]=cell.geometry===nothing ? max(primitive_hi[k,id],upper[k]) : upper[k]
                end
            end
        end
        dx=primitive_hi[1,id]-primitive_lo[1,id]
        dy=primitive_hi[2,id]-primitive_lo[2,id]
        dz=primitive_hi[3,id]-primitive_lo[3,id]
        diagonal=hypot(dx,dy,dz)
        padding=compact_padding===nothing ?
            (isfinite(diagonal) ? 0.01diagonal : floatmax(Float64)) : compact_padding
        for k in 1:3
            lo=_postview_saturating_sub(primitive_lo[k,id],padding)
            hi=_postview_saturating_add(primitive_hi[k,id],padding)
            primitive_lo[k,id]=lo;primitive_hi[k,id]=hi
            centroid[k,id]=signbit(lo)==signbit(hi) ? lo+(hi-lo)/2 : lo/2+hi/2
        end
    end
    # Gmsh's element octree gates candidacy on each element's own thickened
    # bounding box, not just the aggregate leaf box — keep the per-element
    # boxes so the lookup can apply the same filter.
    cell_lo=NTuple{3,Float64}[(primitive_lo[1,id],primitive_lo[2,id],
                               primitive_lo[3,id]) for id in 1:ncells]
    cell_hi=NTuple{3,Float64}[(primitive_hi[1,id],primitive_hi[2,id],
                               primitive_hi[3,id]) for id in 1:ncells]
    order,lo,hi,left,right,first,count=_aabb_hierarchy(
        ncells,primitive_lo,primitive_hi,centroid,_POSTVIEW_BVH_LEAF_SIZE)
    return order,lo,hi,left,right,first,count,cell_lo,cell_hi
end

function _postview_values(values,n::Int,time::Int)
    if values isa AbstractVector
        length(values)==n || throw(ArgumentError("PostViewField: value count mismatch"))
        time==1 || throw(ArgumentError(
            "PostViewField: time step $time is outside the single-step data"))
        return _postview_finite(Matrix{Float64}(reshape(values,1,n))),1
    elseif values isa AbstractMatrix
        size(values,2)==n || throw(ArgumentError("PostViewField: value count mismatch"))
        size(values,1) in (1,3,9) || throw(ArgumentError(
            "PostViewField: values must have 1, 3, or 9 components per node"))
        time==1 || throw(ArgumentError(
            "PostViewField: time step $time is outside the single-step data"))
        return _postview_finite(Matrix{Float64}(values)),1
    elseif values isa AbstractArray && ndims(values)==3
        size(values,2)==n || throw(ArgumentError("PostViewField: value count mismatch"))
        size(values,1) in (1,3,9) || throw(ArgumentError(
            "PostViewField: values must have 1, 3, or 9 components per node"))
        steps=size(values,3)
        steps<=typemax(Int32) || throw(ArgumentError(
            "PostViewField: time-step count exceeds the Int32 limit"))
        steps>0 || throw(ArgumentError("PostViewField: empty time-step array"))
        1<=time<=steps || throw(ArgumentError(
            "PostViewField: time step $time is outside 1:$steps"))
        # Validate every step once; only the selected step is retained.
        full=try
            Matrix{Float64}(reshape(values,size(values,1),n*steps))
        catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("PostViewField: values must be Float64-representable"))
        end
        all(isfinite,full) || throw(ArgumentError("PostViewField: values must be finite"))
        lo=(time-1)*n+1
        return full[:,lo:lo+n-1],steps
    else
        throw(ArgumentError(
            "PostViewField: values must be a vector, a c×n matrix, or a c×n×steps array"))
    end
end

@inline function _postview_finite(result::Matrix{Float64})
    all(isfinite,result) || throw(ArgumentError("PostViewField: values must be finite"))
    return result
end

function PostViewField(coords::AbstractMatrix{<:Real}, values;
                       points=nothing,lines=(),triangles=(),quadrangles=(),
                       tetrahedra=(),hexahedra=(),prisms=(),pyramids=(),
                       time::Integer=1,
                       crop_negative::Bool=true,use_closest::Bool=true,
                       reference_tolerance::Real=1e-6,
                       max_nodes::Integer=1_000_000,
                       max_elements::Integer=1_000_000,
                       _scheme_cells::Vector{_PVSchemeCell}=_PVSchemeCell[],
                       _extra_nodes::Union{Nothing,AbstractMatrix{<:Real}}=nothing)
    size(coords,1)==3 || throw(ArgumentError("PostViewField: coords must be 3×n"))
    (size(coords,2)>0 || !isempty(_scheme_cells)) ||
        throw(ArgumentError("PostViewField: empty view"))
    node_limit=_postview_limit(max_nodes,"max_nodes")
    element_limit=_postview_limit(max_elements,"max_elements")
    n=size(coords,2)
    n<=node_limit || throw(ArgumentError(
        "PostViewField: node count $n exceeds max_nodes=$node_limit"))
    n<=typemax(Int32) || throw(ArgumentError(
        "PostViewField: node count $n exceeds the Int32 connectivity limit"))
    C=try
        Matrix{Float64}(coords)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("PostViewField: coordinates must be Float64-representable"))
    end
    time==0 && throw(ArgumentError("PostViewField: time step 0 is outside range"))
    tsel=Int(time); tsel>=1 || throw(ArgumentError(
        "PostViewField: negative time step $time"))
    V,_steps=_postview_values(values,n,tsel)
    @inbounds for i in axes(C,2), d in 1:3
        isfinite(C[d,i]) || throw(ArgumentError("PostViewField: non-finite coordinate"))
    end
    tolerance=_float_value(reference_tolerance,"PostViewField","reference_tolerance")
    tolerance>=0 || throw(ArgumentError(
        "PostViewField: reference_tolerance must be non-negative"))

    remaining=element_limit
    L=_postview_connectivity(lines,2,n,"line",remaining);remaining-=size(L,2)
    T=_postview_connectivity(triangles,3,n,"triangle",remaining);remaining-=size(T,2)
    Q=_postview_connectivity(quadrangles,4,n,"quadrangle",remaining);remaining-=size(Q,2)
    S=_postview_connectivity(tetrahedra,4,n,"tetrahedron",remaining);remaining-=size(S,2)
    H=_postview_connectivity(hexahedra,8,n,"hexahedron",remaining);remaining-=size(H,2)
    I=_postview_connectivity(prisms,6,n,"prism",remaining);remaining-=size(I,2)
    Y=_postview_connectivity(pyramids,5,n,"pyramid",remaining);remaining-=size(Y,2)
    explicit_topology=any(!isempty,(L,T,Q,S,H,I,Y))
    P=if points===nothing
        explicit_topology ? Matrix{Int32}(undef,1,0) :
            reshape(Int32.(1:n),1,n)
    else
        _postview_connectivity(points,1,n,"point",remaining)
    end
    size(P,2)<=remaining || throw(ArgumentError(
        "PostViewField: element count exceeds max_elements=$element_limit"))
    remaining-=size(P,2)
    length(_scheme_cells)<=remaining || throw(ArgumentError(
        "PostViewField: element count exceeds max_elements=$element_limit"))
    ncells=sum(size(cells,2) for cells in (P,L,T,Q,S,H,I,Y)) +
        length(_scheme_cells)
    ncells>0 || throw(ArgumentError("PostViewField: view contains no elements"))
    _validate_postview_cells(C,L,T,Q,S,H,I,Y)

    used=falses(n)
    @inbounds for cells in (P,L,T,Q,S,H,I,Y), index in cells
        used[index]=true
    end
    # Scheme-element geometry nodes join the closest-node set (Gmsh's
    # searchClosest fallbacks see every element node, not just the shared
    # first-order connectivity).
    nearest_count=count(used)
    extra=_extra_nodes===nothing ? 0 : size(_extra_nodes,2)
    nearest_coords=Matrix{Float64}(undef,3,nearest_count+extra)
    j=0
    @inbounds for index in 1:n
        used[index] || continue
        j+=1
        for d in 1:3
            nearest_coords[d,j]=C[d,index]
        end
    end
    if _extra_nodes!==nothing
        size(_extra_nodes,1)==3 || throw(ArgumentError(
            "PostViewField: _extra_nodes must be a 3×m matrix"))
        @inbounds for j2 in 1:extra,d in 1:3
            value=Float64(_extra_nodes[d,j2])
            isfinite(value) || throw(ArgumentError(
                "PostViewField: _extra_nodes must be finite"))
            nearest_coords[d,nearest_count+j2]=value
        end
    end
    isempty(nearest_coords) && throw(ArgumentError(
        "PostViewField: view contains no active nodes"))
    tree=DistanceField(;points=nearest_coords)
    bvh=_build_postview_bvh(C,S,H,I,Y,T,Q,L,P,_scheme_cells,tolerance)
    return PostViewField(C,vec(V),UInt8(size(V,1)),P,L,T,Q,S,H,I,Y,
                         crop_negative,use_closest,tolerance,tree,bvh...,
                         _scheme_cells)
end

# ── Record-list constructor (parsed .pos views) ─────────────────────────────

const _POSTVIEW_RECORD_ARITY=(point=1,line=2,triangle=3,quadrangle=4,
                              tetrahedron=4,hexahedron=8,prism=6,pyramid=5)
const _POSTVIEW_RECORD_CELLS=(point=:points,line=:lines,triangle=:triangles,
                              quadrangle=:quadrangles,tetrahedron=:tetrahedra,
                              hexahedron=:hexahedra,prism=:prisms,
                              pyramid=:pyramids)

@inline function _postview_record_property(record,name::Symbol,i::Int,
                                           caller::AbstractString)
    hasproperty(record,name) || throw(ArgumentError(
        "$caller: record $i has no .$name property (expected a view element " *
        "record exposing .kind, .coords, .values)"))
    return getproperty(record,name)
end

function _postview_record_kind(record,i::Int,caller::AbstractString)
    kind=_postview_record_property(record,:kind,i,caller)
    kind isa Symbol && haskey(_POSTVIEW_RECORD_ARITY,kind) ||
        throw(ArgumentError(
            "$caller: record $i kind $(repr(kind)) is unsupported (expected one " *
            "of point/line/triangle/quadrangle/tetrahedron/hexahedron/prism/pyramid)"))
    return kind
end

function _postview_record_coords(record,arity::Int,i::Int,
                                 caller::AbstractString)
    c=_postview_record_property(record,:coords,i,caller)
    c isa AbstractMatrix{<:Real} || throw(ArgumentError(
        "$caller: record $i coords must be a 3×$arity real matrix"))
    size(c,1)==3 || throw(ArgumentError(
        "$caller: record $i coords must be 3×$arity"))
    size(c,2)==arity || throw(ArgumentError(
        "$caller: record $i coords must have exactly $arity nodes"))
    any(value->value isa Bool,c) && throw(ArgumentError(
        "$caller: record $i coords must not contain Bool entries"))
    return c
end

function _postview_record_values(record,arity::Int,i::Int,
                                 caller::AbstractString)
    v=_postview_record_property(record,:values,i,caller)
    (v isa AbstractArray{<:Real} && ndims(v) in (2,3)) || throw(ArgumentError(
        "$caller: record $i values must be a c×$arity matrix or " *
        "c×$arity×steps array"))
    size(v,2)==arity || throw(ArgumentError(
        "$caller: record $i values must have exactly $arity nodes"))
    any(value->value isa Bool,v) && throw(ArgumentError(
        "$caller: record $i values must not contain Bool entries"))
    return v
end

"""
    PostViewField(records::AbstractVector; time=1, crop_negative=true,
                  use_closest=true, reference_tolerance=1e-6,
                  max_nodes=1_000_000, max_elements=1_000_000)

Build a `PostViewField` from element-typed view records — objects exposing
`.kind` (`:point`, `:line`, `:triangle`, `:quadrangle`, `:tetrahedron`,
`:hexahedron`, `:prism`, `:pyramid`), `.coords` (`3×arity`), and `.values`
(`c×arity` or `c×arity×steps`, `c ∈ (1,3,9)`), as produced by
`Post.PosElement`. Every record's nodes are appended to the shared node list
(so coincident nodes across records stay independent, like Gmsh's flat list
data), and the record's kind selects the element family. All records must
share the component count `c` and time-step count; records of a different
component kind must be filtered beforehand, matching Gmsh's
tensor-then-vector-then-scalar precedence. Step data are validated for every
step; `time` selects the active step (1-based).
"""
function PostViewField(records::AbstractVector;
                       time::Integer=1,crop_negative::Bool=true,
                       use_closest::Bool=true,reference_tolerance::Real=1e-6,
                       max_nodes::Integer=1_000_000,max_elements::Integer=1_000_000,
                       _native_geometry_partition::Bool=false,
                       _native_pyramid_basis::Bool=false)
    caller="PostViewField"
    isempty(records) && throw(ArgumentError(
        "$caller: records must be a non-empty vector"))
    node_limit=_postview_limit(max_nodes,"max_nodes")
    element_limit=_postview_limit(max_elements,"max_elements")
    length(records)<=element_limit || throw(ArgumentError(
        "$caller: element count exceeds max_elements=$element_limit"))
    tsel=Int(time)
    tsel>=1 || throw(ArgumentError("$caller: time step $time is outside range"))
    ncomp=0;nsteps=0;ntotal=0;nscheme_nodes=0
    kinds=Vector{Symbol}(undef,length(records))
    scheme_flags=falses(length(records))
    @inbounds for i in eachindex(records)
        record=records[i]
        kind=_postview_record_kind(record,i,caller)
        has_scheme=kind!==:point && hasproperty(record,:scheme) &&
            getproperty(record,:scheme)!==nothing
        if hasproperty(record,:scheme) && getproperty(record,:scheme)!==nothing
            kind===:point && throw(ArgumentError(
                "$caller: record $i is a point element but carries an " *
                "interpolation scheme"))
        end
        if has_scheme
            # Scheme records have scheme-defined widths; the cell builder
            # validates them against the coefficient row counts.
            v=_postview_record_property(record,:values,i,caller)
            (v isa AbstractArray{<:Real} && ndims(v) in (2,3)) ||
                throw(ArgumentError(
                    "$caller: record $i values must be a matrix or " *
                    "matrix×steps array"))
            any(value->value isa Bool,v) && throw(ArgumentError(
                "$caller: record $i values must not contain Bool entries"))
            components=size(v,1)
            steps=ndims(v)==3 ? size(v,3) : 1
            scheme_flags[i]=true
        else
            arity=_POSTVIEW_RECORD_ARITY[kind]
            _postview_record_coords(record,arity,i,caller)
            values=_postview_record_values(record,arity,i,caller)
            components=size(values,1)
            steps=ndims(values)==3 ? size(values,3) : 1
            ntotal+=arity
            ntotal<=node_limit || throw(ArgumentError(
                "$caller: node count exceeds max_nodes=$node_limit"))
            ntotal<=typemax(Int32) || throw(ArgumentError(
                "$caller: node count exceeds the Int32 connectivity limit"))
        end
        components in (1,3,9) || throw(ArgumentError(
            "$caller: record $i values must have 1, 3, or 9 components per node"))
        steps>0 || throw(ArgumentError(
            "$caller: record $i has an empty time-step array"))
        steps<=typemax(Int32) || throw(ArgumentError(
            "$caller: record $i time-step count exceeds the Int32 limit"))
        ncomp==0 ? (ncomp=components) : components==ncomp ||
            throw(ArgumentError(
                "$caller: record $i has $components components per node but " *
                "earlier records have $ncomp"))
        nsteps==0 ? (nsteps=steps) : steps==nsteps || throw(ArgumentError(
            "$caller: record $i has $steps time steps but earlier records " *
            "have $nsteps"))
        kinds[i]=kind
    end
    tsel<=nsteps || throw(ArgumentError(
        "$caller: time step $tsel is outside 1:$nsteps"))
    coords=Matrix{Float64}(undef,3,ntotal)
    values=Array{Float64,3}(undef,ncomp,ntotal,nsteps)
    columns=Dict{Symbol,Vector{Int32}}(kw=>Int32[] for
                                       kw in keys(_POSTVIEW_RECORD_CELLS))
    scheme_cells=_PVSchemeCell[]
    first_node=Int32(1)
    @inbounds for i in eachindex(records)
        record=records[i];kind=kinds[i]
        if scheme_flags[i]
            cell_obj=_postview_scheme_cell(record,kind,i,tsel,caller;
                native_geometry=_native_geometry_partition,native_pyramid=_native_pyramid_basis)
            nscheme_nodes+=size(cell_obj.coords,2)
            nscheme_nodes<=node_limit || throw(ArgumentError(
                "$caller: node count exceeds max_nodes=$node_limit"))
            push!(scheme_cells,cell_obj)
            continue
        end
        arity=_POSTVIEW_RECORD_ARITY[kind]
        c=_postview_record_property(record,:coords,i,caller)
        v=_postview_record_property(record,:values,i,caller)
        last_node=first_node+arity-1
        for d in 1:3,j in 1:arity
            coords[d,first_node+j-1]=Float64(c[d,j])
        end
        for j in 1:arity,component in 1:ncomp,step in 1:nsteps
            values[component,first_node+j-1,step]=Float64(
                ndims(v)==3 ? v[component,j,step] : v[component,j])
        end
        append!(columns[kind],first_node:last_node)
        first_node=last_node+1
    end
    cell(name)=reshape(columns[name],_POSTVIEW_RECORD_ARITY[name],
                       length(columns[name])÷_POSTVIEW_RECORD_ARITY[name])
    extra_nodes=Matrix{Float64}(undef,3,nscheme_nodes)
    offset=0
    @inbounds for cell_obj in scheme_cells
        c=cell_obj.coords
        for i2 in axes(c,2),d in 1:3
            extra_nodes[d,offset+i2]=c[d,i2]
        end
        offset+=size(c,2)
    end
    return PostViewField(coords,values;
                         points=cell(:point),lines=cell(:line),
                         triangles=cell(:triangle),
                         quadrangles=cell(:quadrangle),
                         tetrahedra=cell(:tetrahedron),
                         hexahedra=cell(:hexahedron),prisms=cell(:prism),
                         pyramids=cell(:pyramid),time=tsel,
                         crop_negative=crop_negative,use_closest=use_closest,
                         reference_tolerance=reference_tolerance,
                         max_nodes=max_nodes,max_elements=max_elements,
                         _scheme_cells=scheme_cells,
                         _extra_nodes=isempty(scheme_cells) ? nothing :
                             extra_nodes)
end

@inline function _postview_scaled_query(p,a,scale)
    delta=_sub3(p,a)
    all(isfinite,delta) && return (delta[1]/scale,delta[2]/scale,delta[3]/scale)
    return (p[1]/scale-a[1]/scale,p[2]/scale-a[2]/scale,
            p[3]/scale-a[3]/scale)
end

@inline _postview_component(field::PostViewField,component::Int,index::Integer)=
    field.values[component+Int(field.num_components)*(Int(index)-1)]

@inline function _postview_weighted_component(field,cells,j,weights,arity::Int,
                                              component::Int)
    value=0.0
    @inbounds for slot in 1:arity
        value=muladd(weights[slot],_postview_component(
            field,component,cells[slot,j]),value)
    end
    return value
end

@inline function _postview_weighted_scalar_operator(field,cells,j,weights,arity::Int)
    if field.num_components==1
        return _postview_weighted_component(field,cells,j,weights,arity,1)
    end
    x=_postview_weighted_component(field,cells,j,weights,arity,1)
    y=_postview_weighted_component(field,cells,j,weights,arity,2)
    z=_postview_weighted_component(field,cells,j,weights,arity,3)
    return hypot(x,y,z)
end

@inline function _postview_node_scalar_operator(field,index::Integer)
    field.num_components==1 && return _postview_component(field,1,index)
    return hypot(_postview_component(field,1,index),
                 _postview_component(field,2,index),
                 _postview_component(field,3,index))
end

# Tensor-valued queries reuse the same geometric point-location code as the
# scalar operator; `combine` maps (cells, j, weights, arity) to either a scalar
# or a 9-component row-major tensor. The "miss" sentinel is NaN for scalar and
# an all-NaN 9-tuple for tensor queries, mirroring Gmsh's `searchTensorClosest`
# while keeping the BVH carry type concrete (no `Union{Nothing,...}` boxing).
@inline function _postview_tensor_combine(field,cells,j,weights,arity::Int)
    # Explicit 9-tuple: a capturing `ntuple` closure would heap-allocate the
    # captured state on every element query.
    return (_postview_weighted_component(field,cells,j,weights,arity,1),
            _postview_weighted_component(field,cells,j,weights,arity,2),
            _postview_weighted_component(field,cells,j,weights,arity,3),
            _postview_weighted_component(field,cells,j,weights,arity,4),
            _postview_weighted_component(field,cells,j,weights,arity,5),
            _postview_weighted_component(field,cells,j,weights,arity,6),
            _postview_weighted_component(field,cells,j,weights,arity,7),
            _postview_weighted_component(field,cells,j,weights,arity,8),
            _postview_weighted_component(field,cells,j,weights,arity,9))
end

# Vector-valued queries reuse the same geometric point-location code; the
# combine maps to a plain 3-component tuple (Gmsh's `searchVector` result —
# the raw interpolated vector, not its Euclidean norm).
@inline function _postview_vector_combine(field,cells,j,weights,arity::Int)
    return (_postview_weighted_component(field,cells,j,weights,arity,1),
            _postview_weighted_component(field,cells,j,weights,arity,2),
            _postview_weighted_component(field,cells,j,weights,arity,3))
end

@inline _postview_cell_miss(::typeof(_postview_weighted_scalar_operator))=NaN
@inline _postview_cell_miss(::typeof(_postview_tensor_combine))=
    ntuple(_->NaN,Val(9))
@inline _postview_cell_miss(::typeof(_postview_vector_combine))=
    ntuple(_->NaN,Val(3))

@inline _postview_hit(value::Float64)=!isnan(value)
@inline _postview_hit(value::NTuple{9,Float64})=!any(isnan,value)
@inline _postview_hit(value::NTuple{3,Float64})=!any(isnan,value)

@inline function _postview_check_interpolant(value::Float64,
                                             what::AbstractString,j::Int)
    isnan(value) && throw(ArgumentError(
        "PostViewField: $what $j produced a NaN interpolant"))
    return value
end
@inline function _postview_check_interpolant(value::NTuple{9,Float64},
                                             what::AbstractString,j::Int)
    any(isnan,value) && throw(ArgumentError(
        "PostViewField: $what $j produced a NaN interpolant"))
    return value
end
@inline function _postview_check_interpolant(value::NTuple{3,Float64},
                                             what::AbstractString,j::Int)
    any(isnan,value) && throw(ArgumentError(
        "PostViewField: $what $j produced a NaN interpolant"))
    return value
end

@inline _postview_node_combine(::typeof(_postview_weighted_scalar_operator),
                               field,index::Integer)=
    _postview_node_scalar_operator(field,index)
@inline _postview_node_combine(::typeof(_postview_tensor_combine),
                               field,index::Integer)=
    (_postview_component(field,1,index),_postview_component(field,2,index),
     _postview_component(field,3,index),_postview_component(field,4,index),
     _postview_component(field,5,index),_postview_component(field,6,index),
     _postview_component(field,7,index),_postview_component(field,8,index),
     _postview_component(field,9,index))
@inline _postview_node_combine(::typeof(_postview_vector_combine),
                               field,index::Integer)=
    (_postview_component(field,1,index),_postview_component(field,2,index),
     _postview_component(field,3,index))

@inline function _postview_big_combine(field::PostViewField,kind::UInt8,j::Int,p,
                                       ::typeof(_postview_weighted_scalar_operator))
    return _postview_big_value_or_nan(field,kind,j,p)
end
@inline function _postview_big_combine(field::PostViewField,kind::UInt8,j::Int,p,
                                       ::typeof(_postview_tensor_combine))
    return _postview_big_tensor(field,kind,j,p)
end
@inline function _postview_big_combine(field::PostViewField,kind::UInt8,j::Int,p,
                                       ::typeof(_postview_vector_combine))
    return _postview_big_vector(field,kind,j,p)
end

# Rational-precision componentwise tensor interpolation for the near-boundary
# and extreme-magnitude branches; `nothing` reports a verified miss.
function _postview_big_tensor(field::PostViewField,kind::UInt8,j::Int,p)
    found,value=_postview_cell_value_big(field,kind,j,p,1)
    found || return _postview_cell_miss(_postview_tensor_combine)
    # `cell_value_big` can infer `Tuple{Bool,Any}` (its point tuple is built
    # with a runtime arity), so the elements are asserted back to Float64 —
    # otherwise every caller's `NTuple{9,...}` widens to `NTuple{9,Any}` and
    # each element heap-boxes on the hot path.
    return (value::Float64,
            _postview_cell_value_big(field,kind,j,p,2)[2]::Float64,
            _postview_cell_value_big(field,kind,j,p,3)[2]::Float64,
            _postview_cell_value_big(field,kind,j,p,4)[2]::Float64,
            _postview_cell_value_big(field,kind,j,p,5)[2]::Float64,
            _postview_cell_value_big(field,kind,j,p,6)[2]::Float64,
            _postview_cell_value_big(field,kind,j,p,7)[2]::Float64,
            _postview_cell_value_big(field,kind,j,p,8)[2]::Float64,
            _postview_cell_value_big(field,kind,j,p,9)[2]::Float64)
end

# The three-component counterpart for vector queries.
function _postview_big_vector(field::PostViewField,kind::UInt8,j::Int,p)
    found,value=_postview_cell_value_big(field,kind,j,p,1)
    found || return _postview_cell_miss(_postview_vector_combine)
    return (value::Float64,
            _postview_cell_value_big(field,kind,j,p,2)[2]::Float64,
            _postview_cell_value_big(field,kind,j,p,3)[2]::Float64)
end

function _postview_cell_value_big(field::PostViewField,kind::UInt8,j::Int,p,
                                  component::Int)::Tuple{Bool,Float64}
    cells=kind==3 ? field.tetrahedra : kind==2 ? field.triangles : field.lines
    arity=Int(kind)+1
    points=ntuple(slot->ntuple(k->_metric_rational(field.coords[k,cells[slot,j]]),3),arity)
    query=ntuple(k->_metric_rational(p[k]),3)
    tolerance=_metric_rational(field.reference_tolerance)
    if kind==1
        a,b=points;d=_sub3(b,a)
        midpoint=ntuple(k->(a[k]+b[k])/2,3);q=_sub3(query,midpoint)
        u=2*_dot3(q,d)/_dot3(d,d)
        artificial=if (abs(d[1])>=abs(d[2]) && abs(d[1])>=abs(d[3])) ||
                      (abs(d[2])>=abs(d[1]) && abs(d[2])>=abs(d[3]))
            (d[2],-d[1],zero(tolerance))
        else
            (zero(tolerance),d[3],-d[2])
        end
        normal=_postview_cross(d,artificial)
        v=_dot3(q,artificial)/_dot3(artificial,artificial)
        w=_dot3(q,normal)/_dot3(normal,normal)
        (u<-(1+tolerance)||u>1+tolerance||abs(v)>tolerance||abs(w)>tolerance) &&
            return false,0.0
        weights=((1-u)/2,(1+u)/2)
    elseif kind==2
        a,b,c=points;e1=_sub3(b,a);e2=_sub3(c,a);q=_sub3(query,a)
        jxy=e1[1]*e2[2]-e1[2]*e2[1]
        jxz=e1[1]*e2[3]-e1[3]*e2[1]
        jyz=e1[2]*e2[3]-e1[3]*e2[2]
        if abs(jxy)>abs(jxz) && abs(jxy)>abs(jyz)
            u=(q[1]*e2[2]-q[2]*e2[1])/jxy
            v=(q[2]*e1[1]-q[1]*e1[2])/jxy
            omitted=3
        elseif abs(jxz)>abs(jyz)
            u=(q[1]*e2[3]-q[3]*e2[1])/jxz
            v=(q[3]*e1[1]-q[1]*e1[3])/jxz
            omitted=2
        else
            u=(q[2]*e2[3]-q[3]*e2[2])/jyz
            v=(q[3]*e1[2]-q[2]*e1[3])/jyz
            omitted=1
        end
        (u < -tolerance || v < -tolerance || u > (1+tolerance)-v) &&
            return false,0.0
        distance=abs(q[omitted]-u*e1[omitted]-v*e2[omitted])
        thickness=_metric_rational(_postview_triangle_thickness(field.coords,cells,j))
        distance<=thickness || return false,0.0
        weights=(1-u-v,u,v)
    else
        a,b,c,d=points;e1=_sub3(b,a);e2=_sub3(c,a);e3=_sub3(d,a)
        q=_sub3(query,a);det=_postview_det(e1,e2,e3)
        u=_postview_det(q,e2,e3)/det
        v=_postview_det(e1,q,e3)/det
        w=_postview_det(e1,e2,q)/det
        (u < -tolerance || v < -tolerance || w < -tolerance ||
         u > (1+tolerance)-v-w) && return false,0.0
        weights=(1-u-v-w,u,v,w)
    end
    value=zero(tolerance)
    @inbounds for slot in 1:arity
        value+=weights[slot]*_metric_rational(
            _postview_component(field,component,cells[slot,j]))
    end
    return true,Float64(value)
end

@inline function _postview_big_value_or_nan(field,kind,j,p)::Float64
    found,x=_postview_cell_value_big(field,kind,j,p,1)
    found || return NaN
    field.num_components==1 && return x
    _,y=_postview_cell_value_big(field,kind,j,p,2)
    _,z=_postview_cell_value_big(field,kind,j,p,3)
    return hypot(x,y,z)
end

@inline function _postview_line_offset_lost(point,anchor)
    for axis in 1:3
        value=point[axis];base=anchor[axis]
        difference=value-base
        isfinite(difference) || return true
        virtual=value-difference
        error=(value-(difference+virtual))+(virtual-base)
        iszero(error) || return true
    end
    return false
end

@inline function _postview_line_value(field::PostViewField,j::Int,p,
                                      combine::C=_postview_weighted_scalar_operator) where {C}
    cells=field.lines
    a=_postview_point(field.coords,cells[1,j])
    b=_postview_point(field.coords,cells[2,j])
    d=_sub3(b,a)
    if all(isfinite,d)
        scale=max(abs(d[1]),abs(d[2]),abs(d[3]))
        scale>0 && (d=(d[1]/scale,d[2]/scale,d[3]/scale))
    else
        scale=max(abs(a[1]),abs(a[2]),abs(a[3]),
                  abs(b[1]),abs(b[2]),abs(b[3]))
        if scale>0
            abase=(a[1]/scale,a[2]/scale,a[3]/scale)
            d=(b[1]/scale-abase[1],b[2]/scale-abase[2],b[3]/scale-abase[3])
        end
    end
    scale>0 || return _postview_big_combine(field,UInt8(1),j,p,combine)
    q=_postview_scaled_query(p,a,scale)
    all(isfinite,q) || return _postview_big_combine(field,UInt8(1),j,p,combine)
    midpoint_offset=(q[1]-d[1]/2,q[2]-d[2]/2,q[3]-d[3]/2)
    denominator=_dot3(d,d)
    u=2*_dot3(midpoint_offset,d)/denominator
    artificial=if (abs(d[1])>=abs(d[2]) && abs(d[1])>=abs(d[3])) ||
                  (abs(d[2])>=abs(d[1]) && abs(d[2])>=abs(d[3]))
        (d[2],-d[1],0.0)
    else
        (0.0,d[3],-d[2])
    end
    normal=_postview_cross(d,artificial)
    v=_dot3(midpoint_offset,artificial)/_dot3(artificial,artificial)
    # Gmsh forms the second artificial vector from two physical-length
    # vectors. Its coefficient therefore has one extra inverse-length factor.
    w=_dot3(midpoint_offset,normal)/(scale*_dot3(normal,normal))
    all(isfinite,(u,v,w)) || return _postview_big_combine(field,UInt8(1),j,p,combine)
    tolerance=field.reference_tolerance
    guard=64eps(Float64)*(1+abs(u)+abs(v)+abs(w)+tolerance)
    min(abs(u+1+tolerance),abs(1+tolerance-u),
        abs(abs(v)-tolerance),abs(abs(w)-tolerance))<=guard &&
        return _postview_big_combine(field,UInt8(1),j,p,combine)
    (u<-(1+tolerance)||u>1+tolerance||abs(v)>tolerance||abs(w)>tolerance) &&
        return _postview_cell_miss(combine)
    # Reconstruct the small endpoint weight from that endpoint's own offset;
    # forming it as 1-u discards small physical offsets on a long Line.
    backward=_postview_scaled_query(p,b,scale)
    all(isfinite,backward) || return _postview_big_combine(field,UInt8(1),j,p,combine)
    near_first=_dot3(q,q)<=_dot3(backward,backward)
    anchor=near_first ? a : b
    _postview_line_offset_lost(p,anchor) &&
        return _postview_big_combine(field,UInt8(1),j,p,combine)
    weight=near_first ? _dot3(q,d)/denominator : -_dot3(backward,d)/denominator
    # A normalized subnormal (or vanished nonzero offset) can become
    # representable again after multiplying the nodal data. Reuse the
    # existing exact dyadic interpolation instead of rounding it early.
    (issubnormal(weight) || (iszero(weight) && p!=anchor)) &&
        return _postview_big_combine(field,UInt8(1),j,p,combine)
    weights=near_first ? (1-weight,weight) : (weight,1-weight)
    value=combine(field,cells,j,weights,2)
    return _postview_check_interpolant(value,"line",j)
end

# Compact triangles use a two-axis inverse. The omitted physical
# coordinate still needs a geometric certificate: the native node-box
# thickness remains the accepted distance from the lifted triangle plane,
# including at reference coordinates extended by the configured tolerance.
@inline function _postview_triangle_thickness(coords,cells,j)
    spans=ntuple(3) do axis
        a=coords[axis,cells[1,j]];b=coords[axis,cells[2,j]];c=coords[axis,cells[3,j]]
        max(a,b,c)-min(a,b,c)
    end
    diagonal=hypot(spans...)
    isfinite(diagonal) && return 0.01diagonal
    # A hull span can overflow while one percent of the diagonal remains
    # representable. Normalize only this rare case, scaling before restoring
    # the length so the certificate does not become effectively unbounded.
    scale=maximum(abs,coords[:,cells[:,j]])
    normalized=ntuple(3) do axis
        a=coords[axis,cells[1,j]];b=coords[axis,cells[2,j]];c=coords[axis,cells[3,j]]
        lo=min(a,b,c);hi=max(a,b,c);span=hi-lo
        isfinite(span) ? span/scale : hi/scale-lo/scale
    end
    return (0.01scale)*hypot(normalized...)
end

@inline function _postview_triangle_value(field::PostViewField,j::Int,p,
                                          combine::C=_postview_weighted_scalar_operator) where {C}
    cells=field.triangles
    a=_postview_point(field.coords,cells[1,j])
    b=_postview_point(field.coords,cells[2,j])
    c=_postview_point(field.coords,cells[3,j])
    e1=_sub3(b,a);e2=_sub3(c,a)
    if all(isfinite,e1) && all(isfinite,e2)
        scale=max(abs(e1[1]),abs(e1[2]),abs(e1[3]),
                  abs(e2[1]),abs(e2[2]),abs(e2[3]))
        if scale>0
            e1=(e1[1]/scale,e1[2]/scale,e1[3]/scale)
            e2=(e2[1]/scale,e2[2]/scale,e2[3]/scale)
        end
    else
        scale=max(abs(a[1]),abs(a[2]),abs(a[3]),
                  abs(b[1]),abs(b[2]),abs(b[3]),
                  abs(c[1]),abs(c[2]),abs(c[3]))
        if scale>0
            abase=(a[1]/scale,a[2]/scale,a[3]/scale)
            e1=(b[1]/scale-abase[1],b[2]/scale-abase[2],b[3]/scale-abase[3])
            e2=(c[1]/scale-abase[1],c[2]/scale-abase[2],c[3]/scale-abase[3])
        end
    end
    scale>0 || return _postview_big_combine(field,UInt8(2),j,p,combine)
    q=_postview_scaled_query(p,a,scale)
    all(isfinite,q) || return _postview_big_combine(field,UInt8(2),j,p,combine)
    jxy=e1[1]*e2[2]-e1[2]*e2[1]
    jxz=e1[1]*e2[3]-e1[3]*e2[1]
    jyz=e1[2]*e2[3]-e1[3]*e2[2]
    if abs(jxy)>abs(jxz) && abs(jxy)>abs(jyz)
        abs(jxy)<=16eps(Float64)*(abs(e1[1]*e2[2])+abs(e1[2]*e2[1])) &&
            return _postview_big_combine(field,UInt8(2),j,p,combine)
        u=(q[1]*e2[2]-q[2]*e2[1])/jxy
        v=(q[2]*e1[1]-q[1]*e1[2])/jxy
        omitted=3
    elseif abs(jxz)>abs(jyz)
        abs(jxz)<=16eps(Float64)*(abs(e1[1]*e2[3])+abs(e1[3]*e2[1])) &&
            return _postview_big_combine(field,UInt8(2),j,p,combine)
        u=(q[1]*e2[3]-q[3]*e2[1])/jxz
        v=(q[3]*e1[1]-q[1]*e1[3])/jxz
        omitted=2
    elseif !iszero(jyz)
        abs(jyz)<=16eps(Float64)*(abs(e1[2]*e2[3])+abs(e1[3]*e2[2])) &&
            return _postview_big_combine(field,UInt8(2),j,p,combine)
        u=(q[2]*e2[3]-q[3]*e2[2])/jyz
        v=(q[3]*e1[2]-q[2]*e1[3])/jyz
        omitted=1
    else
        return _postview_big_combine(field,UInt8(2),j,p,combine)
    end
    all(isfinite,(u,v)) || return _postview_big_combine(field,UInt8(2),j,p,combine)
    tolerance=field.reference_tolerance
    guard=64eps(Float64)*(1+abs(u)+abs(v)+tolerance)
    min(abs(u+tolerance),abs(v+tolerance),
        abs(1+tolerance-u-v))<=guard &&
        return _postview_big_combine(field,UInt8(2),j,p,combine)
    (u < -tolerance || v < -tolerance || u > (1+tolerance)-v) &&
        return _postview_cell_miss(combine)
    thickness=_postview_triangle_thickness(field.coords,cells,j)/scale
    distance=abs(muladd(-u,e1[omitted],muladd(-v,e2[omitted],q[omitted])))
    envelope=64eps(Float64)*(abs(q[omitted])+abs(u*e1[omitted])+
                            abs(v*e2[omitted])+thickness)
    if !isfinite(distance) || !isfinite(envelope) || abs(distance-thickness)<=envelope
        return _postview_big_combine(field,UInt8(2),j,p,combine)
    end
    distance<=thickness || return _postview_cell_miss(combine)
    value=combine(field,cells,j,(1-u-v,u,v),3)
    return _postview_check_interpolant(value,"triangle",j)
end

@inline function _postview_tetrahedron_value(field::PostViewField,j::Int,p,
                                             combine::C=_postview_weighted_scalar_operator) where {C}
    cells=field.tetrahedra
    a=_postview_point(field.coords,cells[1,j])
    b=_postview_point(field.coords,cells[2,j])
    c=_postview_point(field.coords,cells[3,j])
    d=_postview_point(field.coords,cells[4,j])
    e1=_sub3(b,a);e2=_sub3(c,a);e3=_sub3(d,a)
    if all(isfinite,e1) && all(isfinite,e2) && all(isfinite,e3)
        scale=max(abs(e1[1]),abs(e1[2]),abs(e1[3]),
                  abs(e2[1]),abs(e2[2]),abs(e2[3]),
                  abs(e3[1]),abs(e3[2]),abs(e3[3]))
        if scale>0
            e1=(e1[1]/scale,e1[2]/scale,e1[3]/scale)
            e2=(e2[1]/scale,e2[2]/scale,e2[3]/scale)
            e3=(e3[1]/scale,e3[2]/scale,e3[3]/scale)
        end
    else
        scale=max(abs(a[1]),abs(a[2]),abs(a[3]),
                  abs(b[1]),abs(b[2]),abs(b[3]),
                  abs(c[1]),abs(c[2]),abs(c[3]),
                  abs(d[1]),abs(d[2]),abs(d[3]))
        if scale>0
            abase=(a[1]/scale,a[2]/scale,a[3]/scale)
            e1=(b[1]/scale-abase[1],b[2]/scale-abase[2],b[3]/scale-abase[3])
            e2=(c[1]/scale-abase[1],c[2]/scale-abase[2],c[3]/scale-abase[3])
            e3=(d[1]/scale-abase[1],d[2]/scale-abase[2],d[3]/scale-abase[3])
        end
    end
    scale>0 || return _postview_big_combine(field,UInt8(3),j,p,combine)
    q=_postview_scaled_query(p,a,scale)
    all(isfinite,q) || return _postview_big_combine(field,UInt8(3),j,p,combine)
    p1=e1[1]*e2[2]*e3[3];p2=e1[2]*e2[3]*e3[1]
    p3=e1[3]*e2[1]*e3[2];p4=e1[3]*e2[2]*e3[1]
    p5=e1[2]*e2[1]*e3[3];p6=e1[1]*e2[3]*e3[2]
    determinant=_postview_det(e1,e2,e3)
    iszero(determinant) && return _postview_big_combine(field,UInt8(3),j,p,combine)
    abs(determinant)<=32eps(Float64)*
        (abs(p1)+abs(p2)+abs(p3)+abs(p4)+abs(p5)+abs(p6)) &&
        return _postview_big_combine(field,UInt8(3),j,p,combine)
    u=_postview_det(q,e2,e3)/determinant
    v=_postview_det(e1,q,e3)/determinant
    w=_postview_det(e1,e2,q)/determinant
    all(isfinite,(u,v,w)) || return _postview_big_combine(field,UInt8(3),j,p,combine)
    tolerance=field.reference_tolerance
    guard=64eps(Float64)*(1+abs(u)+abs(v)+abs(w)+tolerance)
    min(abs(u+tolerance),abs(v+tolerance),abs(w+tolerance),
        abs(1+tolerance-u-v-w))<=guard &&
        return _postview_big_combine(field,UInt8(3),j,p,combine)
    (u < -tolerance || v < -tolerance || w < -tolerance ||
     u > (1+tolerance)-v-w) && return _postview_cell_miss(combine)
    value=combine(field,cells,j,(1-u-v-w,u,v,w),4)
    return _postview_check_interpolant(value,"tetrahedron",j)
end

@inline function _postview_nonlinear_cells(field::PostViewField,kind::UInt8)
    kind==4 && return field.hexahedra,8,"hexahedron"
    kind==5 && return field.prisms,6,"prism"
    kind==6 && return field.pyramids,5,"pyramid"
    kind==7 && return field.quadrangles,4,"quadrangle"
    throw(ErrorException("PostViewField: internal unsupported nonlinear cell kind $kind"))
end

@inline function _postview_nonlinear_scalar_operator(field,cells,j,arity::Int,
                                                     kind::UInt8,u,v,w)
    x=0.0;y=0.0;z=0.0
    if field.num_components==1
        @inbounds for slot in 1:arity
            weight=_postview_shape(kind,slot,u,v,w)
            x=muladd(weight,_postview_component(field,1,cells[slot,j]),x)
        end
        return x
    end
    @inbounds for slot in 1:arity
        weight=_postview_shape(kind,slot,u,v,w);index=cells[slot,j]
        x=muladd(weight,_postview_component(field,1,index),x)
        y=muladd(weight,_postview_component(field,2,index),y)
        z=muladd(weight,_postview_component(field,3,index),z)
    end
    return hypot(x,y,z)
end

@inline function _postview_reference_inside(kind::UInt8,u,v,w,tolerance)
    if kind==7
        return u>=-(1+tolerance) && u<=1+tolerance &&
               v>=-(1+tolerance) && v<=1+tolerance && abs(w)<=tolerance
    elseif kind==4
        return u>=-(1+tolerance) && u<=1+tolerance &&
               v>=-(1+tolerance) && v<=1+tolerance &&
               w>=-(1+tolerance) && w<=1+tolerance
    elseif kind==5
        return w>=-(1+tolerance) && w<=1+tolerance && u>=-tolerance &&
               v>=-tolerance && u<=(1+tolerance)-v
    end
    return u>=w-(1+tolerance) && u<=(1+tolerance)-w &&
           v>=w-(1+tolerance) && v<=(1+tolerance)-w &&
           w>=-tolerance && w<=1+tolerance
end

@inline function _postview_nonlinear_value(field::PostViewField,kind::UInt8,
                                           j::Int,p,
                                           combine::C=_postview_weighted_scalar_operator) where {C}
    cells,arity,what=_postview_nonlinear_cells(field,kind)
    scale=_postview_cell_scale(field.coords,cells,j,arity)
    scale>0 || return _postview_cell_miss(combine)
    base=cells[1,j];a=_postview_point(field.coords,base)
    query=_postview_scaled_query(p,a,scale)
    all(isfinite,query) || return _postview_cell_miss(combine)
    u=0.0;v=0.0;w=0.0;error=1.0;iteration=1
    while error>1e-6 && iteration<20
        mapped=(0.0,0.0,0.0)
        @inbounds for slot in 1:arity
            weight=_postview_shape(kind,slot,u,v,w);index=cells[slot,j]
            mapped=(muladd(weight,_postview_relative(
                        field.coords,index,base,1,scale),mapped[1]),
                    muladd(weight,_postview_relative(
                        field.coords,index,base,2,scale),mapped[2]),
                    muladd(weight,_postview_relative(
                        field.coords,index,base,3,scale),mapped[3]))
        end
        residual=_sub3(query,mapped)
        du,dv,dw=_postview_reference_jacobian(
            field.coords,cells,j,arity,kind,u,v,w,scale)
        determinant=_postview_det(du,dv,dw)
        (isfinite(determinant) && !iszero(determinant)) ||
            return _postview_cell_miss(combine)
        delta_u=_postview_det(residual,dv,dw)/determinant
        delta_v=_postview_det(du,residual,dw)/determinant
        delta_w=_postview_det(du,dv,residual)/determinant
        all(isfinite,(delta_u,delta_v,delta_w)) ||
            return _postview_cell_miss(combine)
        un=u+delta_u;vn=v+delta_v;wn=w+delta_w
        all(isfinite,(un,vn,wn)) || return _postview_cell_miss(combine)
        error=hypot(un-u,vn-v,wn-w)
        u=un;v=vn;w=wn;iteration+=1
    end
    _postview_reference_inside(kind,u,v,w,field.reference_tolerance) ||
        return _postview_cell_miss(combine)
    if _pv_query_roundtrip_differs(p,query,a,scale)
        derivatives=_postview_reference_jacobian(
            field.coords,cells,j,arity,kind,u,v,w,scale)
        if _pv_normalization_needs_precision((u,v,w),p,query,a,scale,
                derivatives,_pv_scheme_dim(kind))
            return _postview_precise_result(combine,
                _postview_nonlinear_precise_value(field,kind,j,p,(u,v,w),combine))
        end
    end
    value=if combine===_postview_weighted_scalar_operator
        _postview_nonlinear_scalar_operator(field,cells,j,arity,kind,u,v,w)
    else
        combine(field,cells,j,_postview_shape_weights(kind,u,v,w),arity)
    end
    return _postview_check_interpolant(value,what,j)
end

# Shape-function weights per nonlinear kind as a fixed `NTuple{8,Float64}`,
# zero-padded beyond `arity` (the weighted loops only index `1:arity`). A
# uniform length keeps the inferred return concrete — a per-kind tuple-length
# union would heap-box `weights` at the `combine` call. The tuple is written
# out instead of `ntuple(slot->shape(kind,slot,u,v,w),arity)` so no closure
# captures the Newton-updated (u,v,w) — a captured mutable local is boxed,
# which erases the combine specialization.
@inline function _postview_shape_weights(kind::UInt8,u,v,w)
    kind==UInt8(4) && return (
        _postview_shape(kind,1,u,v,w),_postview_shape(kind,2,u,v,w),
        _postview_shape(kind,3,u,v,w),_postview_shape(kind,4,u,v,w),
        _postview_shape(kind,5,u,v,w),_postview_shape(kind,6,u,v,w),
        _postview_shape(kind,7,u,v,w),_postview_shape(kind,8,u,v,w))
    kind==UInt8(5) && return (
        _postview_shape(kind,1,u,v,w),_postview_shape(kind,2,u,v,w),
        _postview_shape(kind,3,u,v,w),_postview_shape(kind,4,u,v,w),
        _postview_shape(kind,5,u,v,w),_postview_shape(kind,6,u,v,w),
        0.0,0.0)
    kind==UInt8(6) && return (
        _postview_shape(kind,1,u,v,w),_postview_shape(kind,2,u,v,w),
        _postview_shape(kind,3,u,v,w),_postview_shape(kind,4,u,v,w),
        _postview_shape(kind,5,u,v,w),0.0,0.0,0.0)
    return (_postview_shape(kind,1,u,v,w),_postview_shape(kind,2,u,v,w),
            _postview_shape(kind,3,u,v,w),_postview_shape(kind,4,u,v,w),
            0.0,0.0,0.0,0.0)
end

# ── Scheme-cell evaluation ────────────────────────────────────────────────────
# Monomial/geometry basis for `_PVSchemeCell`s. Pyramid families evaluate
# every exponent row Bergot-style — `uᵃvᵇwᶜ·(1-w)^(max(a,b)-a-b)`. Explicit
# POS matrices keep their denominator clamp; native nodal bases use the
# actual collapse coordinate and their finite central apex convention.

@inline function _pv_monomial(e::NTuple{3,Float64},u,v,w,pyramid::Bool,
                             native_pyramid::Bool=false)
    if pyramid && native_pyramid && w==1
        return iszero(e[1]) && iszero(e[2]) ? w^e[3] : zero(w)
    end
    value=u^e[1]*v^e[2]*w^e[3]
    pyramid || return value
    t=native_pyramid ? 1.0-w : max(1e-14,1.0-w)
    return value*t^(max(e[1],e[2])-e[1]-e[2])
end

@inline function _pv_monomial_gradient(e::NTuple{3,Float64},u,v,w,
                                       pyramid::Bool,native_pyramid::Bool=false)
    a,b,c=e
    if pyramid && native_pyramid && w==1
        # Native nodal pyramids use their central finite apex convention.
        # Explicit POS matrices retain their separately clamped denominator.
        return (a==1 && b==0 ? one(w) : zero(w),
                a==0 && b==1 ? one(w) : zero(w),
                a==0 && b==0 ? c*one(w) : zero(w))
    end
    if !pyramid
        du=a==0 ? 0.0 : a*u^(a-1)*v^b*w^c
        dv=b==0 ? 0.0 : b*u^a*v^(b-1)*w^c
        dw=c==0 ? 0.0 : c*u^a*v^b*w^(c-1)
        return du,dv,dw
    end
    ee=max(a,b)-a-b
    t=native_pyramid ? 1.0-w : max(1e-14,1.0-w)
    power=t^ee
    du=a==0 ? 0.0 : a*u^(a-1)*v^b*w^c*power
    dv=b==0 ? 0.0 : b*u^a*v^(b-1)*w^c*power
    dw=u^a*v^b*((c==0 ? 0.0 : c*w^(c-1))*power +
                w^c*(ee==0 ? 0.0 : -ee*t^(ee-1)))
    return du,dv,dw
end

# Canonical first-order shape functions for kinds the nonlinear table does
# not cover (line/triangle/tetrahedron) — the flat-geometry scheme basis.
@inline function _pv_canonical_shape(kind::UInt8,slot::Int,u,v,w)
    kind==1 && return slot==1 ? 0.5*(1-u) : 0.5*(1+u)
    kind==2 && return slot==1 ? 1-u-v : slot==2 ? u : v
    kind==3 && return slot==1 ? 1-u-v-w : slot==2 ? u : slot==3 ? v : w
    return _postview_shape(kind,slot,u,v,w)
end

@inline function _pv_canonical_gradient(kind::UInt8,slot::Int,u,v,w)
    kind==1 && return (slot==1 ? -0.5 : 0.5,0.0,0.0)
    kind==2 && return slot==1 ? (-1.0,-1.0,0.0) :
                slot==2 ? (1.0,0.0,0.0) : (0.0,1.0,0.0)
    kind==3 && return slot==1 ? (-1.0,-1.0,-1.0) :
                slot==2 ? (1.0,0.0,0.0) :
                slot==3 ? (0.0,1.0,0.0) : (0.0,0.0,1.0)
    return _postview_shape_gradient(kind,slot,u,v,w)
end

@inline function _pv_relative(cell::_PVSchemeCell,i::Int,base,d::Int,
                              scale::Float64)
    x=cell.coords[d,i]
    delta=x-base[d]
    return isfinite(delta) ? delta/scale : x/scale-base[d]/scale
end

function _pv_scheme_scale(cell::_PVSchemeCell)
    cell.geometry===nothing || return cell.geometry.scale
    return _pv_control_scale(cell.coords)
end

function _pv_control_scale(coords)
    scale=0.0
    @inbounds for i in 2:size(coords,2), d in 1:3
        delta=coords[d,i]-coords[d,1]
        if isfinite(delta)
            scale=max(scale,abs(delta))
        else
            scale=max(scale,abs(coords[d,i]),abs(coords[d,1]))
        end
    end
    return scale
end

# Physical map `Σᵢ Gᵢ(r)·qᵢ` in scale-normalized coordinates (`qᵢ` are the
# node offsets from node 1). Flat cells use the canonical first-order family
# basis; curved cells use `coefgeo[i,t]·Mₜ` over `expgeo` rows.
function _pv_scheme_map(cell::_PVSchemeCell,u,v,w,base,scale::Float64)
    mapped=(0.0,0.0,0.0)
    geometry=cell.geometry
    if geometry!==nothing
        @inbounds for term in eachindex(geometry.exponents)
            m=_pv_monomial(geometry.exponents[term],u,v,w,cell.pyramid,
                cell.native_pyramid_geometry)
            mapped=(muladd(geometry.coefficients[1,term],m,mapped[1]),
                    muladd(geometry.coefficients[2,term],m,mapped[2]),
                    muladd(geometry.coefficients[3,term],m,mapped[3]))
        end
        return mapped
    end
    coords=cell.coords
    if cell.flat
        kind=cell.kind
        @inbounds for i in 1:size(coords,2)
            g=_pv_canonical_shape(kind,i,u,v,w)
            mapped=(muladd(g,_pv_relative(cell,i,base,1,scale),mapped[1]),
                    muladd(g,_pv_relative(cell,i,base,2,scale),mapped[2]),
                    muladd(g,_pv_relative(cell,i,base,3,scale),mapped[3]))
        end
        return mapped
    end
    cg=cell.coefgeo
    pyramid=cell.pyramid
    @inbounds for t in eachindex(cell.expgeo)
        m=_pv_monomial(cell.expgeo[t],u,v,w,pyramid,cell.native_pyramid_geometry)
        for i in 1:size(coords,2)
            a=cg[i,t]*m
            mapped=(muladd(a,_pv_relative(cell,i,base,1,scale),mapped[1]),
                    muladd(a,_pv_relative(cell,i,base,2,scale),mapped[2]),
                    muladd(a,_pv_relative(cell,i,base,3,scale),mapped[3]))
        end
    end
    return mapped
end

# dX/du,dX/dv,dX/dw of the normalized map. Intrinsically lower-dimensional
# cells complete the 3×3 system with artificial columns exactly like the
# first-order paths: two perpendiculars for lines, the physical surface
# normal for triangles/quadrangles.
function _pv_scheme_jacobian(cell::_PVSchemeCell,u,v,w,base,scale::Float64)
    du=(0.0,0.0,0.0);dv=(0.0,0.0,0.0);dw=(0.0,0.0,0.0)
    coords=cell.coords
    geometry=cell.geometry
    if geometry!==nothing
        @inbounds for term in eachindex(geometry.exponents)
            gu,gv,gw=_pv_monomial_gradient(geometry.exponents[term],u,v,w,
                cell.pyramid,cell.native_pyramid_geometry)
            q1=geometry.coefficients[1,term]
            q2=geometry.coefficients[2,term]
            q3=geometry.coefficients[3,term]
            du=(muladd(q1,gu,du[1]),muladd(q2,gu,du[2]),muladd(q3,gu,du[3]))
            dv=(muladd(q1,gv,dv[1]),muladd(q2,gv,dv[2]),muladd(q3,gv,dv[3]))
            dw=(muladd(q1,gw,dw[1]),muladd(q2,gw,dw[2]),muladd(q3,gw,dw[3]))
        end
    elseif cell.flat
        kind=cell.kind
        @inbounds for i in 1:size(coords,2)
            g=_pv_canonical_gradient(kind,i,u,v,w)
            q=(_pv_relative(cell,i,base,1,scale),
               _pv_relative(cell,i,base,2,scale),
               _pv_relative(cell,i,base,3,scale))
            du=(muladd(q[1],g[1],du[1]),muladd(q[2],g[1],du[2]),
                muladd(q[3],g[1],du[3]))
            dv=(muladd(q[1],g[2],dv[1]),muladd(q[2],g[2],dv[2]),
                muladd(q[3],g[2],dv[3]))
            dw=(muladd(q[1],g[3],dw[1]),muladd(q[2],g[3],dw[2]),
                muladd(q[3],g[3],dw[3]))
        end
    else
        cg=cell.coefgeo
        pyramid=cell.pyramid
        @inbounds for t in eachindex(cell.expgeo)
            gu,gv,gw=_pv_monomial_gradient(cell.expgeo[t],u,v,w,pyramid,
                cell.native_pyramid_geometry)
            for i in 1:size(coords,2)
                c=cg[i,t]
                q1=_pv_relative(cell,i,base,1,scale)
                q2=_pv_relative(cell,i,base,2,scale)
                q3=_pv_relative(cell,i,base,3,scale)
                du=(muladd(q1,c*gu,du[1]),muladd(q2,c*gu,du[2]),
                    muladd(q3,c*gu,du[3]))
                dv=(muladd(q1,c*gv,dv[1]),muladd(q2,c*gv,dv[2]),
                    muladd(q3,c*gv,dv[3]))
                dw=(muladd(q1,c*gw,dw[1]),muladd(q2,c*gw,dw[2]),
                    muladd(q3,c*gw,dw[3]))
            end
        end
    end
    kind=cell.kind
    if kind==1
        d=du
        artificial=if (abs(d[1])>=abs(d[2]) && abs(d[1])>=abs(d[3])) ||
                      (abs(d[2])>=abs(d[1]) && abs(d[2])>=abs(d[3]))
            (d[2],-d[1],0.0)
        else
            (0.0,d[3],-d[2])
        end
        normal=_postview_cross(d,artificial)
        ratio=geometry===nothing ? 1.0 : geometry.normal_ratio
        return du,artificial,(normal[1]*ratio,normal[2]*ratio,normal[3]*ratio)
    elseif kind==2 || kind==7
        normal=_postview_cross(du,dv)
        ratio=geometry===nothing ? 1.0 : geometry.normal_ratio
        return du,dv,(normal[1]*ratio,normal[2]*ratio,normal[3]*ratio)
    end
    return du,dv,dw
end

@inline function _pv_scheme_inside(kind::UInt8,u,v,w,tolerance)
    kind==1 && return abs(u)<=1+tolerance &&
                      abs(v)<=tolerance && abs(w)<=tolerance
    kind==2 && return u>=-tolerance && v>=-tolerance &&
                      u+v<=1+tolerance && abs(w)<=tolerance
    kind==3 && return u>=-tolerance && v>=-tolerance && w>=-tolerance &&
                      u+v+w<=1+tolerance
    return _postview_reference_inside(kind,u,v,w,tolerance)
end

# Value basis `Σₜ coefval[i,t]·Mₜ(r)` dotted with the element's stored
# components — scalar/vector fold for the scalar operator.
function _pv_scheme_scalar(cell::_PVSchemeCell,num_components::UInt8,u,v,w)
    values=cell.values
    cv=cell.coefval
    pyramid=cell.pyramid
    x=0.0;y=0.0;z=0.0
    if num_components==1
        @inbounds for t in eachindex(cell.expval)
            m=_pv_monomial(cell.expval[t],u,v,w,pyramid,cell.native_pyramid_values)
            for i in 1:size(values,2)
                x=muladd(cv[i,t]*m,values[1,i],x)
            end
        end
        return x
    end
    @inbounds for t in eachindex(cell.expval)
        m=_pv_monomial(cell.expval[t],u,v,w,pyramid,cell.native_pyramid_values)
        for i in 1:size(values,2)
            a=cv[i,t]*m
            x=muladd(a,values[1,i],x)
            y=muladd(a,values[2,i],y)
            z=muladd(a,values[3,i],z)
        end
    end
    return hypot(x,y,z)
end

# Same fold for the nine row-major tensor components — written out so the
# result is a concrete `NTuple{9,Float64}` without closure boxing.
function _pv_scheme_tensor(cell::_PVSchemeCell,u,v,w)
    values=cell.values
    cv=cell.coefval
    pyramid=cell.pyramid
    t1=0.0;t2=0.0;t3=0.0;t4=0.0;t5=0.0;t6=0.0;t7=0.0;t8=0.0;t9=0.0
    @inbounds for t in eachindex(cell.expval)
        m=_pv_monomial(cell.expval[t],u,v,w,pyramid,cell.native_pyramid_values)
        for i in 1:size(values,2)
            a=cv[i,t]*m
            t1=muladd(a,values[1,i],t1);t2=muladd(a,values[2,i],t2)
            t3=muladd(a,values[3,i],t3);t4=muladd(a,values[4,i],t4)
            t5=muladd(a,values[5,i],t5);t6=muladd(a,values[6,i],t6)
            t7=muladd(a,values[7,i],t7);t8=muladd(a,values[8,i],t8)
            t9=muladd(a,values[9,i],t9)
        end
    end
    return (t1,t2,t3,t4,t5,t6,t7,t8,t9)
end

# The same fold for the three vector components — Gmsh's `searchVector`
# result for a 3-component scheme element.
function _pv_scheme_vector(cell::_PVSchemeCell,u,v,w)
    values=cell.values
    cv=cell.coefval
    pyramid=cell.pyramid
    x=0.0;y=0.0;z=0.0
    @inbounds for t in eachindex(cell.expval)
        m=_pv_monomial(cell.expval[t],u,v,w,pyramid,cell.native_pyramid_values)
        for i in 1:size(values,2)
            a=cv[i,t]*m
            x=muladd(a,values[1,i],x)
            y=muladd(a,values[2,i],y)
            z=muladd(a,values[3,i],z)
        end
    end
    return (x,y,z)
end

# Newton inversion of the scheme geometry map followed by the value fold —
# the `_postview_cell_value` arm for kind-8 cells. Only the element's
# intrinsic coordinates are iterated (the off-direction artificial parameters
# do not move the map, so iterating them just accumulates drift); the
# off-surface offsets are recovered afterwards by projecting the final
# residual onto the artificial Jacobian columns — the same decomposition the
# first-order line/quadrangle paths apply in closed form.
@inline _pv_scheme_dim(kind::UInt8)=
    kind==1 ? 1 : (kind==2 || kind==7) ? 2 : 3

@inline function _pv_frame_reliable(a,b,c,determinant)
    permanent=abs(a[1])*(abs(b[2]*c[3])+abs(b[3]*c[2]))+
        abs(a[2])*(abs(b[1]*c[3])+abs(b[3]*c[1]))+
        abs(a[3])*(abs(b[1]*c[2])+abs(b[2]*c[1]))
    return isfinite(determinant) && isfinite(permanent) &&
        abs(determinant)>64eps(Float64)*permanent+64nextfloat(0.0)
end

@inline function _pv_scaled_columns(a,b,c)
    scales=(maximum(abs,a),maximum(abs,b),maximum(abs,c))
    all(s->isfinite(s) && s>0,scales) || return nothing
    return (ntuple(i->a[i]/scales[1],3),ntuple(i->b[i]/scales[2],3),
        ntuple(i->c[i]/scales[3],3),scales)
end

@inline _pv_exact_det(a,b,c)=a[1]*(b[2]*c[3]-b[3]*c[2])-
    a[2]*(b[1]*c[3]-b[3]*c[1])+a[3]*(b[1]*c[2]-b[2]*c[1])

@noinline function _pv_exact_rank(a,b,c)
    R=Rational{BigInt}
    return !iszero(_pv_exact_det(map(R,a),map(R,b),map(R,c)))
end

@inline function _pv_frame_nonsingular(a,b,c)
    all(isfinite,a) && all(isfinite,b) && all(isfinite,c) || return false
    determinant=_postview_det(a,b,c)
    _pv_frame_reliable(a,b,c,determinant) && return true
    frame=_pv_scaled_columns(a,b,c)
    frame===nothing && return false
    aa,bb,cc,_=frame
    _pv_frame_reliable(aa,bb,cc,_postview_det(aa,bb,cc)) && return true
    return _pv_exact_rank(a,b,c)
end

@noinline function _pv_exact_step(a,b,c,rhs,dim)
    R=Rational{BigInt}
    aa=map(R,a);bb=map(R,b);cc=map(R,c);rr=map(R,rhs)
    determinant=_pv_exact_det(aa,bb,cc)
    iszero(determinant) && return nothing
    corrections=(_pv_exact_det(rr,bb,cc)/determinant,
        dim>=2 ? _pv_exact_det(aa,rr,cc)/determinant : R(0),
        dim==3 ? _pv_exact_det(aa,bb,rr)/determinant : R(0))
    # A regular map can need an initial Newton correction above floatmax.
    # Dampen its exact direction before conversion, just as for a virtual
    # normal frame, so line search can reach an ordinary finite parameter.
    factor=max(R(1),maximum(abs,corrections)/2)
    step=map(x->Float64(x/factor),corrections)
    return all(isfinite,step) ? step : nothing
end

@inline function _pv_frame_step(a,b,c,rhs,dim)
    determinant=_postview_det(a,b,c)
    if abs(determinant)>=floatmin(Float64) && _pv_frame_reliable(a,b,c,determinant)
        step=(_postview_det(rhs,b,c)/determinant,
            dim>=2 ? _postview_det(a,rhs,c)/determinant : 0.0,
            dim==3 ? _postview_det(a,b,rhs)/determinant : 0.0)
        all(isfinite,step) && return step
    end
    frame=_pv_scaled_columns(a,b,c)
    frame===nothing && return nothing
    aa,bb,cc,scales=frame
    determinant=_postview_det(aa,bb,cc)
    if abs(determinant)>=floatmin(Float64) && _pv_frame_reliable(aa,bb,cc,determinant)
        size=maximum(abs,rhs)
        size==0.0 && return (0.0,0.0,0.0)
        rr=ntuple(i->rhs[i]/size,3)
        step=((_postview_det(rr,bb,cc)/determinant)*(size/scales[1]),
            dim>=2 ? (_postview_det(aa,rr,cc)/determinant)*(size/scales[2]) : 0.0,
            dim==3 ? (_postview_det(aa,bb,rr)/determinant)*(size/scales[3]) : 0.0)
        all(isfinite,step) && return step
    end
    return _pv_exact_step(a,b,c,rhs,dim)
end

@inline function _pv_normal_coordinate(residual,normal)
    denominator=_dot3(normal,normal)
    numerator=_dot3(residual,normal)
    isfinite(numerator) && isfinite(denominator) && denominator>=floatmin(Float64) &&
        return numerator/denominator
    scale=maximum(abs,normal)
    isfinite(scale) && scale>0 || return NaN
    scaled=ntuple(i->normal[i]/scale,3)
    return (_dot3(residual,scaled)/_dot3(scaled,scaled))/scale
end

# An intrinsic tangent can be nonzero while the product forming its
# artificial normal underflows. Reconstruct only that rare frame exactly
# from the already evaluated Float64 tangents. These are the original
# reference normal columns, not normalized replacements with wider tubes.
@noinline function _pv_virtual_frame(cell,a,b)
    dim=_pv_scheme_dim(cell.kind)
    dim<3 && all(isfinite,a) && all(isfinite,b) || return nothing
    ratio=cell.geometry===nothing ? 1.0 : cell.geometry.normal_ratio
    isfinite(ratio) && ratio>0 || return nothing
    R=Rational{BigInt};aa=map(R,a);bb=map(R,b)
    normal=map(x->x*R(ratio),_postview_cross(aa,bb))
    any(!iszero,normal) || return nothing
    return aa,bb,normal
end

@inline _pv_scheme_nonsingular(cell,a,b,c)=
    _pv_frame_nonsingular(a,b,c) || _pv_virtual_frame(cell,a,b)!==nothing

@noinline function _pv_virtual_step(cell,a,b,residual)
    frame=_pv_virtual_frame(cell,a,b)
    frame===nothing && return nothing
    aa,bb,_=frame;R=Rational{BigInt};rr=map(R,residual)
    g11=_dot3(aa,aa);r1=_dot3(aa,rr)
    corrections=if _pv_scheme_dim(cell.kind)==1
        (r1/g11,R(0),R(0))
    else
        g12=_dot3(aa,bb);g22=_dot3(bb,bb);r2=_dot3(bb,rr)
        determinant=g11*g22-g12*g12
        iszero(determinant) && return nothing
        ((g22*r1-g12*r2)/determinant,(g11*r2-g12*r1)/determinant,R(0))
    end
    # Damping an oversized intrinsic Newton correction preserves its descent
    # direction and avoids overflowing Float64 before line search can run.
    factor=max(R(1),maximum(abs,corrections)/2)
    step=map(x->Float64(x/factor),corrections)
    return all(isfinite,step) ? step : nothing
end

@noinline function _pv_virtual_projection(cell,a,b,residual)
    frame=_pv_virtual_frame(cell,a,b)
    frame===nothing && return nothing
    _,bb,normal=frame;R=Rational{BigInt};rr=map(R,residual)
    v=_pv_scheme_dim(cell.kind)==1 ? _dot3(rr,bb)/_dot3(bb,bb) : R(0)
    w=_dot3(rr,normal)/_dot3(normal,normal)
    remaining=ntuple(i->rr[i]-v*bb[i]-w*normal[i],3)
    result=(Float64(v),Float64(w),map(Float64,remaining))
    # Line search needs the intrinsic residual even when an intermediate
    # normal coordinate exceeds Float64. The final certificate separately
    # requires finite normal coordinates within the reference domain.
    return all(isfinite,result[3]) ? result : nothing
end

function _pv_scheme_inverse_certificate(cell,u,v,w,query,base,scale;precise=false)
    dim=_pv_scheme_dim(cell.kind)
    mapped=_pv_scheme_map(cell,u,v,w,base,scale)
    all(isfinite,mapped) || return nothing
    residual=_sub3(query,mapped)
    du,dv,dw=_pv_scheme_jacobian(cell,u,v,w,base,scale)
    usable=_pv_frame_nonsingular(du,dv,dw)
    if !usable
        projection=_pv_virtual_projection(cell,du,dv,residual)
        projection===nothing && return nothing
        normal_v,w,residual=projection
        dim==1 && (v=normal_v)
    elseif dim==1
        v=_pv_normal_coordinate(residual,dv)
        w=_pv_normal_coordinate(residual,dw)
        residual=(muladd(-v,dv[1],muladd(-w,dw[1],residual[1])),
                  muladd(-v,dv[2],muladd(-w,dw[2],residual[2])),
                  muladd(-v,dv[3],muladd(-w,dw[3],residual[3])))
    elseif dim==2
        w=_pv_normal_coordinate(residual,dw)
        residual=(muladd(-w,dw[1],residual[1]),
                  muladd(-w,dw[2],residual[2]),
                  muladd(-w,dw[3],residual[3]))
    end
    all(isfinite,(u,v,w)) && all(isfinite,residual) || return nothing
    # Certify the actual normalized map after removing only the artificial
    # normal directions. Their original reference-space bounds still apply
    # in `_pv_scheme_inside`; an off-surface tolerance probe remains legal.
    # `residual` is reassigned during normal projection. An anonymous
    # ntuple closure would box it and widen the ordinary inverse path.
    intrinsic_query=precise ? (mapped[1]+residual[1],mapped[2]+residual[2],
                              mapped[3]+residual[3]) : query
    tolerance=precise ? max(nextfloat(0.0),64eps(Float64)*max(hypot(intrinsic_query...),hypot(mapped...))) :
        max(1e-10,256eps(Float64)*max(1.0,abs(query[1]),abs(query[2]),abs(query[3])))
    hypot(residual...)<=tolerance || return nothing
    # A small world residual alone cannot certify a parameter near a flat
    # part of a regular nonlinear map. Check the remaining intrinsic Newton
    # correction relative to the actual coordinates before accepting it.
    correction=_pv_frame_step(du,dv,dw,residual,dim)
    correction===nothing && dim<3 &&
        (correction=_pv_virtual_step(cell,du,dv,residual))
    correction===nothing && return nothing
    for axis in 1:dim
        value=(u,v,w)[axis]
        abs(correction[axis])<=max(nextfloat(0.0),64eps(Float64)*abs(value)) || return nothing
    end
    return (u::Float64,v::Float64,w::Float64)
end

@noinline function _pv_inverse_exact_decrease(residual,trial)
    R=Rational{BigInt};rr=map(R,residual);tt=map(R,trial)
    return _dot3(tt,tt)<_dot3(rr,rr)
end

function _pv_scheme_inverse(cell,query,base,scale)
    dim=_pv_scheme_dim(cell.kind)
    u=0.0;v=0.0;w=0.0
    precise=false
    # A regular nonlinear coordinate can span many binary exponents while
    # other coordinates converge first. Keep progress bounded by the
    # Float64 positive-exponent range rather than stopping after 64 steps.
    for _ in 1:1075
        mapped=_pv_scheme_map(cell,u,v,w,base,scale)
        all(isfinite,mapped) || return nothing
        residual=_sub3(query,mapped)
        residual_norm=hypot(residual...)
        isfinite(residual_norm) || return nothing
        du,dv,dw=_pv_scheme_jacobian(cell,u,v,w,base,scale)
        step=_pv_frame_step(du,dv,dw,residual,dim)
        if step===nothing && dim<3
            step=_pv_virtual_step(cell,du,dv,residual)
            precise=true
        end
        step===nothing && return nothing
        largest=maximum(abs,step)
        if largest>2.0
            step=(2.0*(step[1]/largest),2.0*(step[2]/largest),2.0*(step[3]/largest))
        end
        merit_residual=residual
        if precise
            projection=_pv_virtual_projection(cell,du,dv,residual)
            projection===nothing && return nothing
            merit_residual=projection[3]
            residual_norm=hypot(merit_residual...)
        end
        delta_u,delta_v,delta_w=step
        # A tiny backtracked step cannot establish convergence. Require the
        # full Newton correction to be small, then verify the actual map.
        if hypot(delta_u,delta_v,delta_w)<=1e-6
            un=u+delta_u;vn=v+delta_v;wn=w+delta_w
            if all(isfinite,(un,vn,wn))
                certified=try
                    _pv_scheme_inverse_certificate(cell,un,vn,wn,query,base,scale;precise)
                catch error
                    (error isa DomainError || error isa OverflowError) || rethrow()
                    nothing
                end
                certified===nothing || return certified
            end
            certified=_pv_scheme_inverse_certificate(cell,u,v,w,query,base,scale;precise)
            certified===nothing || return certified
        end
        motion=(muladd(du[1],delta_u,muladd(dv[1],delta_v,dw[1]*delta_w)),
                muladd(du[2],delta_u,muladd(dv[2],delta_v,dw[2]*delta_w)),
                muladd(du[3],delta_u,muladd(dv[3],delta_v,dw[3]*delta_w)))
        ratio=hypot(motion...)/residual_norm
        slope=isfinite(ratio) ? min(1.0,ratio)^2 : 1.0
        alpha=1.0;advanced=false
        for _ in 1:1075
            un=u+alpha*delta_u;vn=v+alpha*delta_v;wn=w+alpha*delta_w
            if all(isfinite,(un,vn,wn))
                trial=try
                    _pv_scheme_map(cell,un,vn,wn,base,scale)
                catch error
                    (error isa DomainError || error isa OverflowError) || rethrow()
                    (NaN,NaN,NaN)
                end
                if all(isfinite,trial)
                    trial_residual=_sub3(query,trial)
                    merit_trial=if precise
                        tangent,second,_=_pv_scheme_jacobian(cell,un,vn,wn,base,scale)
                        projection=_pv_virtual_projection(cell,tangent,second,trial_residual)
                        projection===nothing ? (Inf,Inf,Inf) : projection[3]
                    else
                        trial_residual
                    end
                    trial_norm=hypot(merit_trial...)
                    # Armijo decrease resolves attracting Newton cycles;
                    # scale by intrinsic motion so permitted normal residual
                    # does not demand an impossible relative reduction.
                    # A tiny coordinate's progress can be hidden beneath
                    # another coordinate's unchanged residual in hypot.
                    # Resolve only rounded norm ties using exact squares;
                    # the final certificate still checks every coordinate.
                    decreases=trial_norm<residual_norm ||
                        (trial_norm==residual_norm && merit_trial!=merit_residual &&
                         _pv_inverse_exact_decrease(merit_residual,merit_trial))
                    if decreases &&
                       trial_norm<=residual_norm*(1.0-1e-4*alpha*slope)
                        u=un;v=vn;w=wn;advanced=true
                        break
                    end
                end
            end
            alpha*=0.5
        end
        advanced || return nothing
    end
    return nothing
end

const _PV_PRECISE_INVERSE_BITS=16384

@inline function _pv_normalization_residual(point,query,base,scale)
    product=query*scale
    isfinite(product) || return NaN
    # An FMA product tail is exact only when its least possible bit remains
    # representable. Uncertain products take the retained precise query path.
    query!=0 && abs(product)<ldexp(floatmin(Float64),53) && return NaN
    product_tail=fma(query,scale,-product)
    difference,difference_tail=_two_diff_pair(point,base)
    terms=_two_two_diff(difference,difference_tail,product,product_tail)
    all(isfinite,terms) || return NaN
    return ((terms[1]+terms[2])+terms[3])+terms[4]
end

@inline _pv_query_roundtrip_differs(point,query,base,scale)=
    !iszero(_pv_normalization_residual(point[1],query[1],base[1],scale)) ||
    !iszero(_pv_normalization_residual(point[2],query[2],base[2],scale)) ||
    !iszero(_pv_normalization_residual(point[3],query[3],base[3],scale))

function _pv_normalization_needs_precision(coordinates,point,query,base,scale,
                                          derivatives,dim)
    difference=ntuple(axis->_pv_normalization_residual(point[axis],query[axis],
        base[axis],scale),3)
    all(iszero,difference) && return false
    relative=(difference[1]/scale,difference[2]/scale,difference[3]/scale)
    all(isfinite,relative) || return true
    any(axis->difference[axis]!=0 && relative[axis]==0,1:3) && return true
    correction=_pv_frame_step(derivatives...,relative,dim)
    correction===nothing && return true
    for axis in 1:dim
        abs(correction[axis])>max(nextfloat(0.),
            64eps(Float64)*abs(coordinates[axis])) && return true
    end
    return false
end

function _pv_precise_scope(f::F) where {F}
    return setprecision(BigFloat,_PV_PRECISE_INVERSE_BITS) do
        setrounding(BigFloat,RoundNearest) do
            f()
        end
    end
end

function _pv_scheme_precise_certificate(cell,coordinates,query,base,scale,tolerance,step;
                                        relative_accuracy=64eps(Float64),
                                        absolute_accuracy=nextfloat(0.))
    mapped=_pv_scheme_map(cell,coordinates...,base,scale)
    all(isfinite,mapped) || return nothing
    residual=ntuple(axis->query[axis]-mapped[axis],3)
    derivatives=_pv_scheme_jacobian(cell,coordinates...,base,scale)
    all(column->all(isfinite,column),derivatives) || return nothing
    dim=_pv_scheme_dim(cell.kind)
    reference=collect(coordinates)
    if dim<=2
        for axis in (dim==1 ? (2,3) : (3,))
            normal=derivatives[axis]
            denominator=sum(abs2,normal)
            denominator>0 || return nothing
            reference[axis]=(residual[1]*normal[1]+residual[2]*normal[2]+
                residual[3]*normal[3])/denominator
            residual=(residual[1]-reference[axis]*normal[1],
                residual[2]-reference[axis]*normal[2],
                residual[3]-reference[axis]*normal[3])
        end
    end
    all(isfinite,reference) || return nothing
    world_tolerance=max(BigFloat(1e-10),BigFloat(256eps(Float64))*
        max(BigFloat(1),maximum(abs,query)))
    hypot(residual...)<=world_tolerance || return nothing
    # Certify intrinsic accuracy independently of a rounded world residual.
    for axis in 1:dim
        abs(step[axis])<=max(BigFloat(absolute_accuracy),
            BigFloat(relative_accuracy)*abs(coordinates[axis])) || return nothing
    end
    result=(reference[1],reference[2],reference[3])
    _pv_scheme_inside(cell.kind,result...,tolerance) || return nothing
    return result
end

@noinline function _pv_scheme_precise_inverse(cell,point,seed,tolerance;
                                             full_precision::Bool=false)
    scale=_pv_scheme_scale(cell)
    scale>0 || return nothing
    return _pv_precise_scope() do
        base=map(BigFloat,_pv_scheme_base(cell))
        query=ntuple(axis->(BigFloat(point[axis])-base[axis])/BigFloat(scale),3)
        dim=_pv_scheme_dim(cell.kind)
        coordinates=ntuple(axis->axis<=dim ? BigFloat(seed[axis]) : BigFloat(0),3)
        relative_accuracy=full_precision ? 64eps(BigFloat) : BigFloat(64eps(Float64))
        absolute_accuracy=full_precision ? relative_accuracy : BigFloat(nextfloat(0.))
        for _ in 1:64
            mapped=_pv_scheme_map(cell,coordinates...,base,scale)
            all(isfinite,mapped) || return nothing
            residual=BigFloat[query[axis]-mapped[axis] for axis in 1:3]
            derivatives=_pv_scheme_jacobian(cell,coordinates...,base,scale)
            all(column->all(isfinite,column),derivatives) || return nothing
            jacobian=BigFloat[derivatives[column][axis] for axis in 1:3,column in 1:dim]
            step=try
                (transpose(jacobian)*jacobian)\(transpose(jacobian)*residual)
            catch error
                error isa SingularException || rethrow()
                return nothing
            end
            all(isfinite,step) || return nothing
            # Field admission needs Float64 intrinsic accuracy. Raw view
            # values can amplify a much smaller coordinate error, so those
            # callers retain the available precision with a map-roundoff floor.
            if all(axis->abs(step[axis])<=max(absolute_accuracy,
                    relative_accuracy*abs(coordinates[axis])),1:dim)
                certified=_pv_scheme_precise_certificate(cell,coordinates,query,
                    base,scale,tolerance,step;relative_accuracy,absolute_accuracy)
                certified===nothing || return certified
            end
            previous=sum(abs2,residual);alpha=BigFloat(1);advanced=false
            for _ in 1:24
                candidate=ntuple(axis->axis<=dim ? coordinates[axis]+alpha*step[axis] : BigFloat(0),3)
                trial=try
                    _pv_scheme_map(cell,candidate...,base,scale)
                catch error
                    (error isa DomainError || error isa OverflowError) || rethrow()
                    nothing
                end
                if trial!==nothing && all(isfinite,trial) && sum(abs2,query.-trial)<=previous
                    coordinates=candidate;advanced=true;break
                end
                alpha/=2
            end
            advanced || return nothing
        end
        return nothing
    end
end

# Keep the rare recovery branch's scalar/vector/tensor result concrete in
# the ordinary kernel, even across the dynamically scoped arithmetic call.
@inline _postview_precise_result(::typeof(_postview_weighted_scalar_operator),value)=value::Float64
@inline _postview_precise_result(::typeof(_postview_vector_combine),value)=value::NTuple{3,Float64}
@inline _postview_precise_result(::typeof(_postview_tensor_combine),value)=value::NTuple{9,Float64}

@noinline function _postview_scheme_precise_value(field,j,p,seed,combine::C) where {C}
    return _pv_precise_scope() do
        cell=field.scheme_cells[j]
        coordinates=_pv_scheme_precise_inverse(cell,p,seed,field.reference_tolerance)
        coordinates===nothing && return _postview_cell_miss(combine)
        value=if combine===_postview_weighted_scalar_operator
            Float64(_pv_scheme_scalar(cell,field.num_components,coordinates...))
        elseif combine===_postview_vector_combine
            map(Float64,_pv_scheme_vector(cell,coordinates...))
        else
            map(Float64,_pv_scheme_tensor(cell,coordinates...))
        end
        return _postview_check_interpolant(value,"scheme element",j)
    end
end

@noinline function _postview_nonlinear_precise_value(field,kind,j,p,seed,combine::C) where {C}
    return _pv_precise_scope() do
        cells,arity,_=_postview_nonlinear_cells(field,kind)
        coordinates=field.coords[:,cells[:,j]]
        empty_matrix=zeros(Float64,0,0);empty_exponents=NTuple{3,Float64}[]
        cell=_PVSchemeCell(kind,true,kind==6,empty_matrix,empty_exponents,
            empty_matrix,empty_exponents,coordinates,empty_matrix)
        reference=_pv_scheme_precise_inverse(cell,p,seed,field.reference_tolerance)
        reference===nothing && return _postview_cell_miss(combine)
        components=Vector{BigFloat}(undef,Int(field.num_components))
        for component in eachindex(components)
            value=BigFloat(0)
            for slot in 1:arity
                weight=_pv_canonical_shape(kind,slot,reference...)
                value+=weight*BigFloat(_postview_component(field,component,cells[slot,j]))
            end
            components[component]=value
        end
        value=if combine===_postview_weighted_scalar_operator
            length(components)==1 ? Float64(components[1]) :
                Float64(hypot(components[1],components[2],components[3]))
        elseif combine===_postview_vector_combine
            (Float64(components[1]),Float64(components[2]),Float64(components[3]))
        else
            ntuple(i->Float64(components[i]),9)
        end
        return _postview_check_interpolant(value,"nonlinear element",j)
    end
end

function _postview_scheme_value(field::PostViewField,j::Int,p,
                                combine::C=_postview_weighted_scalar_operator) where {C}
    cell=field.scheme_cells[j]
    scale=_pv_scheme_scale(cell)
    scale>0 || return _postview_cell_miss(combine)
    base=_pv_scheme_base(cell)
    query=_postview_scaled_query(p,base,scale)
    all(isfinite,query) || return _postview_cell_miss(combine)
    coordinates=_pv_scheme_inverse(cell,query,base,scale)
    coordinates===nothing && return _postview_precise_result(combine,
        _postview_scheme_precise_value(field,j,p,(0.,0.,0.),combine))
    if _pv_query_roundtrip_differs(p,query,base,scale)
        derivatives=_pv_scheme_jacobian(cell,coordinates...,base,scale)
        if _pv_normalization_needs_precision(coordinates,p,query,base,scale,
                derivatives,_pv_scheme_dim(cell.kind))
            return _postview_precise_result(combine,
                _postview_scheme_precise_value(field,j,p,coordinates,combine))
        end
    end
    u,v,w=coordinates
    _pv_scheme_inside(cell.kind,u,v,w,field.reference_tolerance) ||
        return _postview_cell_miss(combine)
    value=if combine===_postview_weighted_scalar_operator
        _pv_scheme_scalar(cell,field.num_components,u,v,w)
    elseif combine===_postview_vector_combine
        _pv_scheme_vector(cell,u,v,w)
    else
        _pv_scheme_tensor(cell,u,v,w)
    end
    return _postview_check_interpolant(value,"scheme element",j)
end

# Constructor-side geometric validation: flat cells reuse the family's
# first-order degeneracy predicates; curved cells sample the geometric
# Jacobian on the family's order-2 reference nodes and require a nonsingular
# map at every node.
function _pv_scheme_validate(cell::_PVSchemeCell,i::Int,caller::AbstractString)
    coords=cell.coords
    scale=_pv_scheme_scale(cell)
    scale>0 || throw(ArgumentError(
        "$caller: scheme element $i is degenerate (all nodes coincide)"))
    ngeom=size(coords,2)
    cells=Matrix{Int32}(undef,ngeom,1)
    @inbounds for j in 1:ngeom
        cells[j,1]=Int32(j)
    end
    kind=cell.kind
    if cell.flat
        if kind==1
            _postview_point(coords,1)!=_postview_point(coords,2) ||
                throw(ArgumentError(
                    "$caller: scheme line $i is degenerate"))
        elseif kind==2
            _postview_triangle_nondegenerate(coords,cells,1) ||
                throw(ArgumentError(
                    "$caller: scheme triangle $i is degenerate"))
        elseif kind==7
            _postview_quadrangle_planar(coords,cells,1) || throw(ArgumentError(
                "$caller: scheme quadrangle $i is non-planar; warped " *
                "first-order geometry quadrangles are unsupported"))
            _postview_nonlinear_nondegenerate(coords,cells,1,4,UInt8(7)) ||
                throw(ArgumentError(
                    "$caller: scheme quadrangle $i is degenerate"))
        elseif kind==3
            _postview_tetrahedron_nondegenerate(coords,cells,1) ||
                throw(ArgumentError(
                    "$caller: scheme tetrahedron $i is degenerate"))
        else
            _postview_nonlinear_nondegenerate(coords,cells,1,ngeom,kind) ||
                throw(ArgumentError(
                    "$caller: scheme element $i is degenerate"))
        end
        return nothing
    end
    base=_pv_scheme_base(cell)
    nodes=lagrange_nodes(_POSTVIEW_SCHEME_SAMPLE_MSH[
        kind==1 ? :line : kind==2 ? :triangle : kind==3 ? :tetrahedron :
        kind==4 ? :hexahedron : kind==5 ? :prism : kind==6 ? :pyramid :
        :quadrangle])
    for j in axes(nodes,2)
        du,dv,dw=_pv_scheme_jacobian(cell,nodes[1,j],nodes[2,j],nodes[3,j],
                                   base,scale)
        _pv_scheme_nonsingular(cell,du,dv,dw) || throw(ArgumentError(
            "$caller: scheme element $i has a singular geometry map at " *
            "reference node $j"))
    end
    return nothing
end

# Extract/validate one scheme matrix (`coefval`/`coefgeo`) or exponent table
# (`expval`/`expgeo`) off a duck-typed record `.scheme`. Exponent tables are
# zero-padded to three columns for a uniform monomial evaluator.
function _postview_scheme_matrix(scheme,name::Symbol,i::Int,
                                 caller::AbstractString)
    hasproperty(scheme,name) || throw(ArgumentError(
        "$caller: record $i scheme has no .$name property"))
    m=getproperty(scheme,name)
    m isa AbstractMatrix{<:Real} || throw(ArgumentError(
        "$caller: record $i scheme .$name must be a real matrix"))
    any(value->value isa Bool,m) && throw(ArgumentError(
        "$caller: record $i scheme .$name must not contain Bool entries"))
    converted=try
        Float64.(m)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError(
            "$caller: record $i scheme .$name must be Float64-representable"))
    end
    all(isfinite,converted) || throw(ArgumentError(
        "$caller: record $i scheme .$name must be finite"))
    return converted
end

function _postview_scheme_exponents(scheme,name::Symbol,i::Int,
                                    caller::AbstractString)
    m=_postview_scheme_matrix(scheme,name,i,caller)
    1<=size(m,2)<=3 || throw(ArgumentError(
        "$caller: record $i scheme .$name must have 1 to 3 columns"))
    rows=Vector{NTuple{3,Float64}}(undef,size(m,1))
    @inbounds for r in 1:size(m,1)
        rows[r]=(size(m,2)>=1 ? m[r,1] : 0.0,
                 size(m,2)>=2 ? m[r,2] : 0.0,
                 size(m,2)>=3 ? m[r,3] : 0.0)
    end
    return rows
end

# Build the `_PVSchemeCell` for record `i`: width checks against the scheme
# matrix row counts, the active-step value slice, and geometric validation.
function _postview_scheme_cell(record,kind::Symbol,i::Int,tsel::Int,
                               caller::AbstractString;native_geometry::Bool=false,
                               native_pyramid::Bool=false)
    scheme=_postview_record_property(record,:scheme,i,caller)
    cv=_postview_scheme_matrix(scheme,:coefval,i,caller)
    ev=_postview_scheme_exponents(scheme,:expval,i,caller)
    size(cv,2)==length(ev) || throw(ArgumentError(
        "$caller: record $i value coefficient column count $(size(cv,2)) " *
        "must equal the value exponent row count $(length(ev))"))
    has_geo=hasproperty(scheme,:coefgeo) &&
        !isempty(getproperty(scheme,:coefgeo))
    has_exp=hasproperty(scheme,:expgeo) &&
        !isempty(getproperty(scheme,:expgeo))
    has_geo==has_exp || throw(ArgumentError(
        "$caller: record $i geometry coefficients and exponents must be " *
        "provided together"))
    if has_geo
        cg=_postview_scheme_matrix(scheme,:coefgeo,i,caller)
        eg=_postview_scheme_exponents(scheme,:expgeo,i,caller)
        size(cg,2)==length(eg) || throw(ArgumentError(
            "$caller: record $i geometry coefficient column count " *
            "$(size(cg,2)) must equal the geometry exponent row count " *
            "$(length(eg))"))
    else
        cg=Matrix{Float64}(undef,0,0);eg=NTuple{3,Float64}[]
    end
    ngeom=has_geo ? size(cg,1) : _POSTVIEW_RECORD_ARITY[kind]
    nval=size(cv,1)
    c=_postview_record_coords(record,ngeom,i,caller)
    v=_postview_record_values(record,nval,i,caller)
    C=try
        Float64.(c)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError(
            "$caller: record $i coordinates must be Float64-representable"))
    end
    all(isfinite,C) || throw(ArgumentError(
        "$caller: record $i coordinates must be finite"))
    V=try
        ndims(v)==3 ? Float64.(v[:,:,tsel]) : Float64.(v)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError(
            "$caller: record $i values must be Float64-representable"))
    end
    all(isfinite,V) || throw(ArgumentError(
        "$caller: record $i values must be finite"))
    cell=_PVSchemeCell(_POSTVIEW_SCHEME_KIND[kind],!has_geo,kind===:pyramid,
                       cv,ev,cg,eg,C,V;native_geometry,
                       native_pyramid_geometry=native_pyramid,
                       native_pyramid_values=native_pyramid)
    _pv_scheme_validate(cell,i,caller)
    return cell
end

@inline function _postview_cell_value(field::PostViewField,id::Int,p,
                                      combine::C=_postview_weighted_scalar_operator) where {C}
    kind,j=_postview_cell_kind(field,id)
    if kind==0
        index=field.points[1,j]
        found=p[1]==field.coords[1,index] && p[2]==field.coords[2,index] &&
              p[3]==field.coords[3,index]
        return found ? _postview_node_combine(combine,field,index) :
               _postview_cell_miss(combine)
    end
    kind==1 && return _postview_line_value(field,j,p,combine)
    kind==2 && return _postview_triangle_value(field,j,p,combine)
    kind==3 && return _postview_tetrahedron_value(field,j,p,combine)
    kind in UInt8(4):UInt8(7) &&
        return _postview_nonlinear_value(field,kind,j,p,combine)
    kind==8 && return _postview_scheme_value(field,j,p,combine)
    throw(ErrorException("PostViewField: internal unsupported cell kind $kind"))
end

@inline function _postview_in_box(p,lo,hi)
    return lo[1]<=p[1]<=hi[1] && lo[2]<=p[2]<=hi[2] && lo[3]<=p[3]<=hi[3]
end

# Scheme cells retain the same shape precedence as canonical first-order
# cells. Their separate storage must not demote a volume below its boundary.
@inline function _postview_cell_priority(field,id::Int)
    id==typemax(Int) && return (9,id)
    kind,j=_postview_cell_kind(field,id)
    kind==8 && (kind=field.scheme_cells[j].kind)
    rank=kind==3 ? 1 : kind==4 ? 2 : kind==5 ? 3 : kind==6 ? 4 :
         kind==2 ? 5 : kind==7 ? 6 : kind==1 ? 7 : 8
    return (rank,id)
end

function _postview_bvh_lookup(field::PostViewField,node::Int,p,best_id::Int,
                              best,combine::C) where {C}
    _postview_in_box(p,field.bvh_lo[node],field.bvh_hi[node]) ||
        return best_id,best
    count=field.bvh_count[node]
    if count>0
        first=field.bvh_first[node]
        best_priority=_postview_cell_priority(field,best_id)
        @inbounds for pos in first:first+count-1
            id=field.bvh_order[pos]
            priority=_postview_cell_priority(field,id)
            isless(priority,best_priority) || continue
            _postview_in_box(p,field.cell_lo[id],field.cell_hi[id]) ||
                continue
            value=_postview_cell_value(field,id,p,combine)
            if _postview_hit(value)
                best_id=id;best=value;best_priority=priority
            end
        end
        return best_id,best
    end
    best_id,best=_postview_bvh_lookup(
        field,field.bvh_left[node],p,best_id,best,combine)
    return _postview_bvh_lookup(
        field,field.bvh_right[node],p,best_id,best,combine)
end

function field_value(field::PostViewField,x,y,z)
    p=(_float_value(x,"PostViewField","x"),_float_value(y,"PostViewField","y"),
       _float_value(z,"PostViewField","z"))
    # `PostViewField::operator()`, unlike its metric overload, deliberately has
    # no scalar interpretation for tensor views in Gmsh 4.15.2.
    field.num_components==9 && return GMSH_MAX_SIZE
    _,value=_postview_bvh_lookup(field,1,p,typemax(Int),NaN,
                                 _postview_weighted_scalar_operator)
    if isnan(value)
        field.use_closest || return GMSH_MAX_SIZE
        _,nearest=_nearest_point(field.tree,p)
        closest=(field.tree.points[1,nearest],field.tree.points[2,nearest],
                 field.tree.points[3,nearest])
        _,value=_postview_bvh_lookup(field,1,closest,typemax(Int),NaN,
                                     _postview_weighted_scalar_operator)
        isnan(value) && throw(ErrorException(
            "PostViewField: closest active node is not contained in any view element"))
    end
    (value<=0 && field.crop_negative) && return GMSH_MAX_SIZE
    return _checked_field_result(value,"PostViewField",p...)
end

"""
    metric_raw(field::PostViewField, x, y, z) -> Union{NTuple{9,Float64},Nothing}

Interpolate the nine components of a tensor `PostViewField` at `(x,y,z)`,
returning the row-major components exactly as stored in the view (Gmsh's
`searchTensorClosest` result). A `use_closest` field falls back to the closest
active node, like Gmsh; otherwise an uncovered query returns `nothing`. The
components are not symmetrized — apply [`metric_at`](@ref) for a symmetric
positive definite `Metric3`, or inspect `raw[3i+j]` directly. Throws
`ArgumentError` unless the field holds 9-component data.
"""
function metric_raw(field::PostViewField,x,y,z)
    field.num_components==9 || throw(ArgumentError(
        "metric_raw: PostViewField does not hold tensor data " *
        "(num_components=$(Int(field.num_components)))"))
    p=(_float_value(x,"metric_raw","x"),_float_value(y,"metric_raw","y"),
       _float_value(z,"metric_raw","z"))
    _,value=_postview_bvh_lookup(field,1,p,typemax(Int),
                                 _postview_cell_miss(_postview_tensor_combine),
                                 _postview_tensor_combine)
    if any(isnan,value)
        field.use_closest || return nothing
        _,nearest=_nearest_point(field.tree,p)
        closest=(field.tree.points[1,nearest],field.tree.points[2,nearest],
                 field.tree.points[3,nearest])
        _,value=_postview_bvh_lookup(field,1,closest,typemax(Int),
                                     _postview_cell_miss(_postview_tensor_combine),
                                     _postview_tensor_combine)
        any(isnan,value) && throw(ErrorException(
            "metric_raw: closest active node is not contained in any view element"))
    end
    return value::NTuple{9,Float64}
end

"""
    vector_raw(field::PostViewField, x, y, z) -> Union{NTuple{3,Float64},Nothing}

Interpolate the three components of a vector `PostViewField` at `(x,y,z)`,
returning the raw vector exactly as stored in the view — Gmsh's
`OctreePost::searchVector` result, used (un-normalized) by boundary-layer
`Extrude` `View[i]` directions. A `use_closest` field falls back to the
closest active node like Gmsh's `searchVectorClosest`; otherwise an
uncovered query returns `nothing` (upstream's `false` return, which callers
translate to a zero vector). Throws `ArgumentError` unless the field holds
3-component data.
"""
function vector_raw(field::PostViewField,x,y,z)
    field.num_components==3 || throw(ArgumentError(
        "vector_raw: PostViewField does not hold vector data " *
        "(num_components=$(Int(field.num_components)))"))
    p=(_float_value(x,"vector_raw","x"),_float_value(y,"vector_raw","y"),
       _float_value(z,"vector_raw","z"))
    _,value=_postview_bvh_lookup(field,1,p,typemax(Int),
                                 _postview_cell_miss(_postview_vector_combine),
                                 _postview_vector_combine)
    if any(isnan,value)
        field.use_closest || return nothing
        _,nearest=_nearest_point(field.tree,p)
        closest=(field.tree.points[1,nearest],field.tree.points[2,nearest],
                 field.tree.points[3,nearest])
        _,value=_postview_bvh_lookup(field,1,closest,typemax(Int),
                                     _postview_cell_miss(_postview_vector_combine),
                                     _postview_vector_combine)
        any(isnan,value) && throw(ErrorException(
            "vector_raw: closest active node is not contained in any view element"))
    end
    return value::NTuple{3,Float64}
end

"""
    metric_at(field::PostViewField, x, y, z) -> Metric3

Symmetric-projection [`Metric3`](@ref) of a tensor `PostViewField` at
`(x,y,z)`: the nine interpolated components are averaged as
`(tᵢⱼ + tⱼᵢ)/2` and checked for positive definiteness, matching the
`SMetric3` Gmsh builds from `PostView` tensor data (for symmetric input — the
only data this field is meant for — the projection is exact). A query with no
containing element returns the identity metric, mirroring Gmsh's
default-constructed `SMetric3`; Gmsh's `CropNegativeValues` does not apply to
tensor data, so it is ignored here as well. Throws `ArgumentError` when the
field is not tensor-valued or the projected tensor is not positive definite.
"""
function metric_at(field::PostViewField,x,y,z)
    raw=metric_raw(field,x,y,z)
    raw===nothing && return Metric3(1.0,1.0,1.0,0.0,0.0,0.0)
    return try
        _symmetric_metric(raw)
    catch err
        err isa InterruptException && rethrow()
        err isa ArgumentError || rethrow()
        throw(ArgumentError(
            "metric_at: interpolated PostView tensor is not symmetric " *
            "positive definite at ($x,$y,$z)"))
    end
end

"""
    PostViewAnisoField(field::PostViewField)

`AbstractAnisoField` adapter exposing a tensor-valued [`PostViewField`](@ref)
through [`metric_at`](@ref), so it composes with anisotropic field combinators
(`MinAnisoField`, `IntersectAnisoField`, …) and can drive `refine_to_size` or a
`build_geo_size_field` `context_fields` resolver directly. `field_value` is
Gmsh's directional-size `1/√λₘₐₓ` of the interpolated metric.
"""
struct PostViewAnisoField <: AbstractAnisoField
    field::PostViewField
    function PostViewAnisoField(field::PostViewField)
        field.num_components==9 || throw(ArgumentError(
            "PostViewAnisoField: requires a tensor (9-component) PostViewField"))
        return new(field)
    end
end
metric_at(field::PostViewAnisoField,x,y,z)=metric_at(field.field,x,y,z)
field_value(field::PostViewAnisoField,x,y,z)=
    metric_size(metric_at(field.field,x,y,z))
field_value(field::PostViewAnisoField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=field_value(field,x,y,z)

# ── Anisotropic composition and attractor ─────────────────────────────────────

# Gmsh's anisotropic list operators use a default-constructed identity metric
# for unresolved/self references in their scalar overloads, while their metric
# overloads skip some entries. Preserve list position explicitly.
struct _GmshAnisoReferencePlaceholder <: AbstractAnisoField end
@inline metric_at(::_GmshAnisoReferencePlaceholder,x,y,z)=
    Metric3(1.0,1.0,1.0,0.0,0.0,0.0)
@inline field_value(::_GmshAnisoReferencePlaceholder,x,y,z)=1.0

"""Anisotropic minimum: intersect every child metric in the Loewner order."""
struct MinAnisoField{F<:Tuple} <: AbstractAnisoField
    fields::F
end
function MinAnisoField(fields::Union{Tuple,AbstractVector})
    values=Tuple(fields)
    all(f->f isa AbstractField,values) ||
        throw(ArgumentError("MinAnisoField: every input must be an AbstractField"))
    return MinAnisoField{typeof(values)}(values)
end
function _minaniso_metric(field::MinAnisoField,x,y,z,entity)
    # Gmsh seeds MinAniso with SMetric3(1 / MAX_LC), corresponding to
    # directional size sqrt(MAX_LC).
    seed=inv(GMSH_MAX_SIZE)
    m=Metric3(seed,seed,seed,0.0,0.0,0.0)
    for child in field.fields
        child isa _GmshAnisoReferencePlaceholder && continue
        m=intersection_conserve_mostaniso(m,_as_metric(child,x,y,z,entity))
    end
    return m
end
metric_at(field::MinAnisoField,x,y,z)=_minaniso_metric(field,x,y,z,nothing)
metric_at(field::MinAnisoField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_minaniso_metric(field,x,y,z,entity)

# Gmsh's scalar MinAniso operator uses its ordinary `intersection` fold, which
# is intentionally distinct from the most-anisotropic conservative metric fold
# above. This is the value observed by MathEval F-references.
function _minaniso_value(field::MinAnisoField,x,y,z,entity)
    seed=inv(GMSH_MAX_SIZE)
    metric=Metric3(seed,seed,seed,0.0,0.0,0.0)
    for child in field.fields
        metric=_gmsh_metric_intersection(metric,_as_metric(child,x,y,z,entity))
    end
    return metric_size(metric)
end
field_value(field::MinAnisoField,x,y,z)=_minaniso_value(field,x,y,z,nothing)
field_value(field::MinAnisoField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_minaniso_value(field,x,y,z,entity)

"""Pairwise conservative anisotropic metric intersection."""
struct IntersectAnisoField{F<:Tuple} <: AbstractAnisoField
    fields::F
end
function IntersectAnisoField(fields::Union{Tuple,AbstractVector})
    values=Tuple(fields)
    all(f->f isa AbstractField,values) ||
        throw(ArgumentError("IntersectAnisoField: every input must be an AbstractField"))
    return IntersectAnisoField{typeof(values)}(values)
end
function _as_metric(child,x,y,z,entity)
    child isa AbstractAnisoField && return metric_at(child,x,y,z,entity)
    # Gmsh's anisotropic composers square raw scalar values. Intermediate
    # scalar fields may therefore be negative; only zero is unrepresentable.
    h=_checked_field_result(field_value(child,x,y,z,entity),
                            "anisotropic field composition",x,y,z)
    h==0 && throw(ArgumentError(
        "anisotropic field composition: zero scalar value at ($x,$y,$z)"))
    return isotropic_metric(abs(h))
end
function _intersect_aniso_metric(field::IntersectAnisoField,x,y,z,entity)
    isempty(field.fields) && return Metric3(1.0,1.0,1.0,0.0,0.0,0.0)
    value=Metric3(1.0,1.0,1.0,0.0,0.0,0.0)
    @inbounds for i in eachindex(field.fields)
        child=field.fields[i]
        child isa _GmshAnisoReferencePlaceholder && continue
        metric=_as_metric(child,x,y,z,entity)
        value=i==firstindex(field.fields) ? metric :
              _gmsh_metric_intersection_alauzet(value,metric)
    end
    return value
end
metric_at(field::IntersectAnisoField,x,y,z)=
    _intersect_aniso_metric(field,x,y,z,nothing)
metric_at(field::IntersectAnisoField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_intersect_aniso_metric(field,x,y,z,entity)

function _intersect_aniso_value(field::IntersectAnisoField,x,y,z,entity)
    metric=Metric3(1.0,1.0,1.0,0.0,0.0,0.0)
    @inbounds for i in eachindex(field.fields)
        child_metric=_as_metric(field.fields[i],x,y,z,entity)
        metric=i==firstindex(field.fields) ? child_metric :
               _gmsh_metric_intersection_alauzet(metric,child_metric)
    end
    return metric_size(metric)
end
field_value(field::IntersectAnisoField,x,y,z)=
    _intersect_aniso_value(field,x,y,z,nothing)
field_value(field::IntersectAnisoField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_intersect_aniso_value(field,x,y,z,entity)

"""
    AttractorAnisoCurveField(points, tangents; dist_min, dist_max,
                             size_min_tangent, size_max_tangent,
                             size_min_normal, size_max_normal)

Gmsh `AttractorAnisoCurve` on an already-sampled curve.
"""
struct AttractorAnisoCurveField <: AbstractAnisoField
    points::Matrix{Float64}
    tangents::Matrix{Float64}
    dist_min::Float64; dist_max::Float64
    lmin_t::Float64; lmax_t::Float64; lmin_n::Float64; lmax_n::Float64
    tree::DistanceField
end
function AttractorAnisoCurveField(points, tangents; dist_min::Real, dist_max::Real,
                                  size_min_tangent::Real, size_max_tangent::Real,
                                  size_min_normal::Real, size_max_normal::Real)
    P=_point_matrix(points,"AttractorAnisoCurveField")
    T=_point_matrix(tangents,"AttractorAnisoCurveField")
    size(P,2)==size(T,2) && size(P,2)>0 ||
        throw(ArgumentError("AttractorAnisoCurveField: need matching non-empty samples"))
    dmin=_float_value(dist_min,"AttractorAnisoCurveField","dist_min")
    dmax=_float_value(dist_max,"AttractorAnisoCurveField","dist_max")
    dmax>dmin || throw(ArgumentError("AttractorAnisoCurveField: require dist_max > dist_min"))
    @inbounds for j in axes(T,2)
        _norm3((T[1,j],T[2,j],T[3,j]))>0 || throw(ArgumentError(
            "AttractorAnisoCurveField: zero tangent at sample $j"))
    end
    tree=DistanceField(;points=[(P[1,j],P[2,j],P[3,j]) for j in axes(P,2)])
    return AttractorAnisoCurveField(P,T,dmin,dmax,
        _positive_value(size_min_tangent,"AttractorAnisoCurveField","size_min_tangent"),
        _positive_value(size_max_tangent,"AttractorAnisoCurveField","size_max_tangent"),
        _positive_value(size_min_normal,"AttractorAnisoCurveField","size_min_normal"),
        _positive_value(size_max_normal,"AttractorAnisoCurveField","size_max_normal"),tree)
end
function _lerp_size(d,dmin,dmax,amin,amax)
    d<=dmin && return amin
    d>=dmax && return amax
    return amin+(amax-amin)*(d-dmin)/(dmax-dmin)
end
function metric_at(field::AttractorAnisoCurveField,x,y,z)
    p=(_float_value(x,"AttractorAnisoCurveField","x"),
       _float_value(y,"AttractorAnisoCurveField","y"),
       _float_value(z,"AttractorAnisoCurveField","z"))
    best,ibest=_nearest_point(field.tree,p)
    lt=_lerp_size(best,field.dist_min,field.dist_max,field.lmin_t,field.lmax_t)
    ln=_lerp_size(best,field.dist_min,field.dist_max,field.lmin_n,field.lmax_n)
    tangent=(field.tangents[1,ibest],field.tangents[2,ibest],field.tangents[3,ibest])
    nt=_norm3(tangent); nt>0 || throw(ArgumentError("AttractorAnisoCurveField: zero tangent"))
    unit_tangent=(tangent[1]/nt,tangent[2]/nt,tangent[3]/nt)
    helper=abs(unit_tangent[1])>abs(unit_tangent[2]) ?
           (0.0,1.0,0.0) : (1.0,0.0,0.0)
    n0=_cross3(unit_tangent,helper)
    if !(_norm3(n0)>0)
        helper=(0.0,0.0,1.0)
        n0=_cross3(unit_tangent,helper)
    end
    n1=_cross3(unit_tangent,n0)
    # Match Gmsh 4.15.2: the tangent is normalized during curve sampling, but
    # the two cross-product normals are passed to SMetric3 without renormalizing.
    return _metric_from_raw_axes(1/(lt*lt),1/(ln*ln),1/(ln*ln),unit_tangent,n0,n1)
end
@inline _cross3(a,b)=(a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1])

# Gmsh exposes a separate scalar operator for F-references: the closest sampled
# curve distance, cropped from below at 0.05, independent of the metric sizes.
function field_value(field::AttractorAnisoCurveField,x,y,z)
    p=(_float_value(x,"AttractorAnisoCurveField","x"),
       _float_value(y,"AttractorAnisoCurveField","y"),
       _float_value(z,"AttractorAnisoCurveField","z"))
    distance,_=_nearest_point(field.tree,p)
    return max(distance,0.05)
end
field_value(field::AttractorAnisoCurveField,x,y,z,
            ::Tuple{T,U}) where {T<:Integer,U<:Integer}=field_value(field,x,y,z)

# ── Boundary layer size ───────────────────────────────────────────────────────

"""
    BoundaryLayerField(distance; hwall, ratio, thickness, hfar)

Gmsh `BoundaryLayer` scalar law: `h = min(hFar, dist*(ratio-1) + hWall)`
inside `thickness*ratio`, otherwise `GMSH_MAX_SIZE`. Options are retained as
finite raw scalars: non-positive combinations can be no-ops or intermediate
non-positive values, with positivity enforced only when the field is consumed
as a final mesh size.
"""
struct BoundaryLayerField{F<:AbstractField} <: AbstractSizeField
    distance::F
    hwall::Float64
    ratio::Float64
    thickness::Float64
    hfar::Float64
end
function BoundaryLayerField(distance::AbstractField; hwall::Real, ratio::Real,
                            thickness::Real, hfar::Real)
    hw=_float_value(hwall,"BoundaryLayerField","hwall")
    ra=_float_value(ratio,"BoundaryLayerField","ratio")
    th=_float_value(thickness,"BoundaryLayerField","thickness")
    hf=_float_value(hfar,"BoundaryLayerField","hfar")
    return BoundaryLayerField{typeof(distance)}(distance,hw,ra,th,hf)
end
function _boundary_layer_value(field::BoundaryLayerField,x,y,z,entity)
    d=_checked_field_result(field_value(field.distance,x,y,z,entity),
                            "BoundaryLayerField",x,y,z)
    d<0 && throw(ArgumentError("BoundaryLayerField: distance is negative at ($x,$y,$z)"))
    d>field.thickness*field.ratio && return GMSH_MAX_SIZE
    value=min(field.hfar, d*(field.ratio-1)+field.hwall)
    return _checked_field_result(value,"BoundaryLayerField",x,y,z)
end
field_value(field::BoundaryLayerField,x,y,z)=
    _boundary_layer_value(field,x,y,z,nothing)
field_value(field::BoundaryLayerField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_boundary_layer_value(field,x,y,z,entity)

# ── Automatic mesh size from discrete curvature ───────────────────────────────

# The automatic-size octree: a dyadic cube tree over the padded surface
# bounding box. Every leaf carries one size — the smallest size prescribed by
# the surface triangles that touch it, or `hbulk` where no triangle reaches —
# so evaluation is the containing leaf's stored value, mirroring upstream's
# "size at the center of the cells" octree storage. Child slots are indexed
# `1 + xbit + 2·ybit + 4·zbit` where each bit selects the upper half of the
# parent's box along that axis.
struct _AutoOctree
    lo::NTuple{3,Float64}                # root box min corner
    edge::Float64                        # root edge (the padded span)
    child::Vector{NTuple{8,Int32}}       # zero slots ⇒ leaf
    nodelo::Vector{NTuple{3,Float64}}    # node box min corner
    level::Vector{Int32}                 # root = 0
    size::Vector{Float64}                # leaf-local stored size
end

"""
    AutomaticMeshSizeField(surface; n_nodes_per_circle=20, hmin, hmax)
    AutomaticMeshSizeField(surfaces; n_nodes_per_circle=20, n_points_per_gap=0,
                           hmin, hmax, hbulk, gradation=1.1, smoothing=true,
                           features=true, source_points, source_point_sizes,
                           source_segments, source_segment_sizes, source_fields)

Native analogue of Gmsh `AutomaticMeshSizeField` over one or more
triangulated surfaces. Surface vertices carry prescribed sizes: per-vertex
maximum principal curvature `kmax` — estimated per input mesh by the same
published Rusinkiewicz 2004 construction upstream's `CurvatureRusinkiewicz`
runs on each model face (per-triangle least-squares second-fundamental
tensors, vertex-frame projection, 2×2 eigensystem) — yields
`h = clamp(2π /(n·kmax), hmin, hmax)`, the upstream
`2π/(nodePerTwoPi·kmax)` rule. `n_nodes_per_circle = 0` disables the
curvature channel here; upstream's `nodePerTwoPi > 0` test instead gates
its whole octree refine pass (bulk refinement included) — a divergent
bundle the per-channel form below deliberately avoids, since its only
observable difference is on the `nPointsPerGap > 0` feature channel, which
keeps working here. Each input mesh keeps its own vertex set, so curvature
estimates never bleed across crease boundaries (upstream's shared-vertex
merge likewise resolves per-face, last face winning).

On a vector/tuple of surfaces the union additionally applies the remaining
prescription stages of Gmsh's HXT field as discrete analogues:

- `features && n_points_per_gap > 0` — local feature size between
  non-incident triangles whose closest point lies within 60° of the
  candidate's normal cone ("thin layers"), contributing
  `h_gap = dist / n_points_per_gap` — upstream's `featureSize` writes the
  same `edgeLength / nPointsPerGap` prescription onto Delaunay edges
  spanning a medial-axis pole; the nearest-facing-triangle detector is the
  honest stand-in for that Delaunay/medial machinery, which cannot be
  reproduced without the restricted HXT tetrahedralizer (and cannot be
  verified — the shipped oracle binary lacks HXT+P4EST). Triangles
  incident to the query vertex — including co-located duplicate vertices
  on neighbouring surfaces — are excluded so shared edges are not phantom
  gaps. Note: upstream binds `features` to a flag it never reads — the
  probe gates on `nPointsPerGap > 0` alone there; here the documented
  option is honoured, so `features=false` suppresses the stage (a strict
  superset of upstream's behaviour).
- `hbulk` — fallback size where neither curvature nor a gap prescribes
  one (default `1.3·span/20`, the size upstream assigns to octree cells
  that never touched the surface; upstream additionally coarsens
  all-untouched families — value-equal here since such leaves store the
  same `hbulk`).
- `smoothing && gradation > 0` — relaxation so sizes grow by at most
  `max(0, gradation−1)` per unit of distance, applied along union edges
  before the sizes are stored (the surface-edge part of upstream's
  gradation model).

Non-surface size sources feed the same octree through optional keyword
arguments — the analogue of the extra vertex/`sizeFunction` channels the
upstream forest accepts (`forestOptions->sizeFunction`,
`featureSizeAtVertices`; upstream's field itself exposes no source options,
so these are constructor-level here):

- `source_points` — a `3×n` matrix, a list of point tuples, or one or more
  `Mesh`es (their nodes) prescribing `source_point_sizes` (scalar or
  per-point; default `hbulk`, upstream's unspecified-`lc` behaviour). A
  leaf containing a point refines while its edge exceeds the smallest
  prescribed size inside it, then stores that minimum — the same
  feature-like (unhalved) rule the upstream cell test applies to
  `featureSizeAtVertices`.
- `source_segments` — `(a,b)` endpoint pairs or `Mesh`es (their segments)
  prescribing `source_segment_sizes` (scalar or per-segment). A leaf whose
  box overlaps a segment refines the same way, so a curve source tightens
  the field along its whole length without dense sampling.
- `source_fields` — one or more scalar `AbstractField`s (`DistanceField`
  wrapped by `ThresholdField`, `MathEvalField`, `ExtendField`, …) sampled
  at cell centers and corners: a leaf refines while its edge exceeds the
  smallest sample, then stores the clamped center sample. This is the
  upstream `sizeFunction` hook made effective — upstream only assigns it
  and never refines on it — so a source feature narrower than a leaf's
  nine-point stencil can still be under-resolved (documented bound;
  upstream's bulk grid can likewise miss features smaller than `hbulk`).

The sizes are stored on an adaptive octree over the `1.3·span` cube centred
on the surface bounding box — the analogue of upstream's p4est/HXT map,
which keeps one size "at the center of the cells". A leaf intersected by
surface triangles refines while its edge exceeds `min(hc/2, hf)` — the
exact upstream `curvatureRefineCallback` criterion `h > fmin(hc /
nElemPerCell, hf)` with `nElemPerCell = 2` (the curvature prescription is
halved, the feature prescription is not), still bounded by `edge ≥ hmin` —
and stores the clamped `min(hc, hf)`; non-surface sources refine with the
feature-like (unhalved) target. Triangle touchers are detected by exact
SAT triangle/box overlap — strictly tighter than upstream's triangle-AABB
R-Tree candidate test, which can flag cells the surface never reaches. The
unconditional `edge ≤ hBulk` cover pass upstream runs
(`refineToBulkSizeCallback`) is not reproduced: untouched leaves carry
`hbulk` at coarser granularity, which is value-equal but cheaper than the
`O((span/hbulk)³)` uniform grid. The tree is 2:1 face-balanced, and
`smoothing` applies the volumetric gradation — the upstream `limitSize`
analogue, `h[q] = min(h[q], h[p] + (gradation−1)·(edge_p+edge_q)/2)` over
face-adjacent leaf pairs (upstream's exact per-pair axial distance), solved
as a multi-source shortest path so the result is order-independent;
upstream converges a finite-difference gradient sweep to the same family
of bounds within a 1e-3 tolerance.

Evaluation is cell-local: `field_value` descends to the leaf containing
the query (out-of-domain points clamp onto the boundary leaf; upstream
returns an unfound `1e22` sentinel outside its padded domain) and returns
its stored size clamped to `[hmin, hmax]` — piecewise constant across the
domain. Upstream's scalar `operator()` evaluates `size + ds·(p−c)` per
leaf — a first-order correction by the residual finite-difference
gradient left over from its smoothing iterations (bounded by
`(gradation−1+1e-3)·edge/2`, and identically zero when `smoothing=false`)
— and takes the minimum over leaves containing a boundary point; the
piecewise-constant leaf value kept here agrees at every cell centre and
differs inside a leaf by at most that bounded tilt.

Default sizes follow upstream's resolution order: the model scale is the
largest surface bounding-box span padded by 1.3, `hmin` defaults to
`L/1000`, `hbulk` to `L/20`, and an unset `hmax` follows `hbulk` — so an
explicit `hBulk` above `span/20` is not silently clamped away.
"""
struct AutomaticMeshSizeField <: AbstractSizeField
    coords::Matrix{Float64}
    h::Vector{Float64}
    octree::_AutoOctree          # cell-local stored sizes
    slope::Float64               # max(0, gradation−1)
    hbulk::Float64
    hmin::Float64
    hmax::Float64
    extend::Bool                 # smoothing enabled → cell-graph gradation
end
function AutomaticMeshSizeField(surface::Mesh;kwargs...)
    return AutomaticMeshSizeField((surface,);kwargs...)
end
function AutomaticMeshSizeField(surfaces::AbstractVector;kwargs...)
    return AutomaticMeshSizeField(Tuple(surfaces);kwargs...)
end
function AutomaticMeshSizeField(surfaces::Tuple;
                                n_nodes_per_circle::Real=20.0,
                                n_points_per_gap::Real=0.0,
                                hmin=nothing,hmax=nothing,hbulk=nothing,
                                gradation::Real=1.1,smoothing::Bool=true,
                                features::Bool=true,
                                source_points=nothing,
                                source_point_sizes=nothing,
                                source_segments=nothing,
                                source_segment_sizes=nothing,
                                source_fields=nothing)
    caller="AutomaticMeshSizeField"
    n=_float_value(n_nodes_per_circle,caller,"n_nodes_per_circle")
    n>=0 || throw(ArgumentError(
        "$caller: n_nodes_per_circle must be non-negative"))
    ngap=_float_value(n_points_per_gap,caller,"n_points_per_gap")
    ngap>=0 || throw(ArgumentError(
        "$caller: n_points_per_gap must be non-negative"))
    g=_float_value(gradation,caller,"gradation")
    g>=0 || throw(ArgumentError("$caller: gradation must be non-negative"))
    isempty(surfaces) && throw(ArgumentError(
        "$caller: at least one surface mesh is required"))
    nv_total=0;nt_total=0
    @inbounds for (index,mesh) in pairs(surfaces)
        mesh isa Mesh || throw(ArgumentError(
            "$caller: surface $index is a $(typeof(mesh)), expected Mesh"))
        diagnostic=validate(mesh;require_positive_tets=false,
                            require_manifold_tris=true)
        diagnostic.ok || throw(ArgumentError(
            "$caller: invalid surface mesh $index: " *
            "$(join(diagnostic.messages, "; "))"))
        size(mesh.tris,2)>0 || throw(ArgumentError(
            "$caller: surface $index has no triangles"))
        nv_total+=size(mesh.coords,2);nt_total+=size(mesh.tris,2)
    end
    coords=Matrix{Float64}(undef,3,nv_total)
    tris=Matrix{Int32}(undef,3,nt_total)
    offset=0;tpos=0
    xmin=Inf;xmax=-Inf;ymin=Inf;ymax=-Inf;zmin=Inf;zmax=-Inf
    @inbounds for mesh in surfaces
        nv=size(mesh.coords,2);nt=size(mesh.tris,2)
        for i in 1:nv,d in 1:3
            coords[d,offset+i]=mesh.coords[d,i]
        end
        for t in 1:nt,d in 1:3
            tris[d,tpos+t]=mesh.tris[d,t]+offset
        end
        for i in 1:nv
            x=mesh.coords[1,i];y=mesh.coords[2,i];z=mesh.coords[3,i]
            xmin=min(xmin,x);xmax=max(xmax,x)
            ymin=min(ymin,y);ymax=max(ymax,y)
            zmin=min(zmin,z);zmax=max(zmax,z)
        end
        offset+=nv;tpos+=nt
    end
    # Gmsh's automatic-size backend builds the octree over the surface
    # bounding box scaled by 1.3 and derives its model scale from that padded
    # span (distinct from CTX::lc's diagonal convention).
    model_length=max(xmax-xmin,ymax-ymin,zmax-zmin)
    (isfinite(model_length) && model_length>0) || throw(ArgumentError(
        "$caller: maximum surface bounding-box span must be positive and finite"))
    # Upstream resolves the three bounds in a fixed order: an unset hBulk and
    # hMin default to L/20 and L/1000 of the padded span, and an unset hMax
    # then follows hBulk — an explicit hBulk larger than L/20 therefore lifts
    # hMax instead of being clamped by it.
    padded_length=1.3*model_length
    hn=hmin===nothing ? padded_length/1000 :
       _positive_value(hmin,caller,"hmin")
    hb=hbulk===nothing ? padded_length/20 :
       _positive_value(hbulk,caller,"hbulk")
    hx=hmax===nothing ? hb : _positive_value(hmax,caller,"hmax")
    (isfinite(hn) && hn>0 && isfinite(hx) && hx>0 && isfinite(hb) && hb>0) ||
        throw(ArgumentError(
            "$caller: default sizes are not representable"))
    hx>=hn || throw(ArgumentError("$caller: require hmax >= hmin"))
    # Curvature and feature prescriptions stay separate: the upstream cell
    # test refines on `min(hc/nElemPerCell, hf)` with `nElemPerCell = 2`, so
    # only the curvature half is halved, while the stored leaf size is the
    # clamped `min(hc, hf)` — the combined `h` below.
    hc=Vector{Float64}(undef,nv_total)
    voff=0
    @inbounds for mesh in surfaces
        # Upstream runs `CurvatureRusinkiewicz` on each face's own mesh, so
        # each input surface estimates its principal curvatures alone —
        # estimates never bleed across crease boundaries or co-located
        # copies. `n_nodes_per_circle=0` disables the curvature channel only
        # (upstream's `nodePerTwoPi>0` test gates its whole refine pass, but
        # the curvature term is the only part it changes here).
        kmax=_auto_vertex_max_curvature(mesh.coords,mesh.tris)
        for i in axes(kmax,1)
            κ=kmax[i]
            hc[voff+i]=(κ>0 && n>0) ? 2*π/(n*κ) : Inf
        end
        voff+=length(kmax)
    end
    # Local feature size between non-incident, normal-facing triangles —
    # the honest stand-in for upstream's Delaunay/medial-axis `featureSize`
    # (which prescribes the same `length/nPointsPerGap` on gap-spanning
    # Delaunay edges). Co-located duplicate vertices on neighbouring
    # surfaces count as incident, so glued edges are not phantom gaps.
    # Upstream binds its `features` option to a flag nothing reads — the
    # stage is gated on `nPointsPerGap > 0` alone there; here the option is
    # honoured and also disables the stage.
    lfs=features && ngap>0 ?
        _auto_local_feature_sizes(coords,tris,groups=_auto_colocated_groups(
            coords),bound=hx*ngap) : fill(Inf,nv_total)
    hf=Vector{Float64}(undef,nv_total)
    h=Vector{Float64}(undef,nv_total)
    @inbounds for i in 1:nv_total
        hf[i]=isfinite(lfs[i]) ? lfs[i]/ngap : Inf
        raw=min(hc[i],hf[i])
        isfinite(raw) || (raw=hb)
        h[i]=clamp(raw,hn,hx)
        isfinite(h[i]) && h[i]>0 || throw(ArgumentError(
            "$caller: non-positive size at vertex $i"))
    end
    slope=max(0.0,g-1.0)
    smoothing && _auto_smooth_sizes!(h,coords,tris,slope)
    # Non-surface size sources: point prescriptions (model points, curve or
    # volume mesh nodes), segment prescriptions (curve skeletons), and
    # scalar field samplers (distance-field compositions). Unsized discrete
    # sources default to `hbulk` — upstream's unspecified-`lc` behaviour —
    # so they place no constraint beyond the bulk size.
    spts=_auto_source_point_matrix(source_points,caller)
    sph=_auto_source_sizes(source_point_sizes,size(spts,2),hb,
                           caller,"source_point_sizes")
    ssegs=_auto_source_segment_matrix(source_segments,caller)
    ssh=_auto_source_sizes(source_segment_sizes,size(ssegs,2),hb,
                           caller,"source_segment_sizes")
    sfields=_auto_source_fields(source_fields,caller)
    # The octree domain is the `1.3·span` cube centred on the surface bounding
    # box — upstream builds the tree over `1.3·bbox`.
    half=padded_length/2
    center=((xmin+xmax)/2,(ymin+ymax)/2,(zmin+zmax)/2)
    octree=_auto_octree_build(coords,tris,h,hc,hf,hb,hn,slope,smoothing,
        (center[1]-half,center[2]-half,center[3]-half),padded_length,
        spts,sph,ssegs,ssh,sfields)
    return AutomaticMeshSizeField(coords,h,octree,slope,hb,hn,hx,smoothing)
end

# Non-surface source normalization for the automatic octree. Points accept a
# `3×n` matrix, a list of coordinate triples, or one or more `Mesh`es (the
# nodes — this is also how curve and volume discretizations enter); segments
# accept `(a, b)` endpoint pairs or `Mesh`es (their segments); fields accept
# one or more `AbstractField` scalar samplers.
function _auto_source_point_matrix(spec,caller::AbstractString)
    spec===nothing && return Matrix{Float64}(undef,3,0)
    spec isa Mesh && return Matrix{Float64}(spec.coords)
    if spec isa Union{Tuple,AbstractVector} && !isempty(spec) &&
            all(m->m isa Mesh,spec)
        total=sum(m->size(m.coords,2),spec)
        out=Matrix{Float64}(undef,3,total);off=0
        for m in spec
            for i in axes(m.coords,2),d in 1:3
                out[d,off+i]=m.coords[d,i]
            end
            off+=size(m.coords,2)
        end
        return out
    end
    return _point_matrix(spec,caller)
end
function _auto_source_segment_matrix(spec,caller::AbstractString)
    spec===nothing && return Matrix{Float64}(undef,6,0)
    meshes=spec isa Mesh ? (spec,) :
        (spec isa Union{Tuple,AbstractVector} && !isempty(spec) &&
         all(m->m isa Mesh,spec) ? spec : nothing)
    if meshes!==nothing
        total=sum(m->size(m.segs,2),meshes)
        out=Matrix{Float64}(undef,6,total);off=0
        for m in meshes
            for i in axes(m.segs,2)
                a=Int(m.segs[1,i]);b=Int(m.segs[2,i])
                for d in 1:3
                    out[d,off+i]=m.coords[d,a];out[d+3,off+i]=m.coords[d,b]
                end
            end
            off+=size(m.segs,2)
        end
        return out
    end
    if spec isa AbstractMatrix
        size(spec,1)==6 || throw(ArgumentError(
            "$caller: source_segments matrix must have 6 rows (a|b columns)"))
        return Matrix{Float64}(spec)
    end
    return _primitive_matrix(spec,2,caller)
end
function _auto_source_sizes(spec,count::Int,hbulk::Float64,
                            caller::AbstractString,name)
    count==0 &&
        return (spec===nothing || (spec isa Union{Tuple,AbstractVector} &&
                isempty(spec))) ?
            Float64[] : throw(ArgumentError(
                "$caller: $name given without matching sources"))
    if spec===nothing
        return fill(hbulk,count)
    elseif spec isa Real
        v=_positive_value(spec,caller,name)
        return fill(v,count)
    end
    vals=collect(spec)
    length(vals)==count || throw(ArgumentError(
        "$caller: $name must be a scalar or one value per source " *
        "(got $(length(vals)), expected $count)"))
    out=Vector{Float64}(undef,count)
    @inbounds for i in 1:count
        out[i]=_positive_value(vals[i],caller,name)
    end
    return out
end
function _auto_source_fields(spec,caller::AbstractString)
    spec===nothing && return AbstractField[]
    raws=spec isa AbstractField ? (spec,) : collect(spec)
    fields=AbstractField[]
    for (index,f) in pairs(raws)
        f isa AbstractField || throw(ArgumentError(
            "$caller: source_fields[$index] is a $(typeof(f)), " *
            "expected an AbstractField scalar sampler"))
        applicable(field_value,f,0.0,0.0,0.0) || throw(ArgumentError(
            "$caller: source_fields[$index] does not support field_value(x,y,z)"))
        push!(fields,f)
    end
    return fields
end

# Vertices that share an identical position — duplicates introduced when the
# same boundary edge is meshed once per adjacent surface. Each member maps to
# the shared 1-based group index.
function _auto_colocated_groups(coords::AbstractMatrix{Float64})
    groups=Dict{NTuple{3,Float64},Int}()
    index=Vector{Int32}(undef,size(coords,2))
    next=0
    @inbounds for i in axes(coords,2)
        key=(coords[1,i],coords[2,i],coords[3,i])
        id=get(groups,key,0)
        id==0 && (next+=1;groups[key]=next;id=next)
        index[i]=Int32(id)
    end
    members=[Int32[] for _ in 1:next]
    @inbounds for i in axes(coords,2)
        push!(members[index[i]],Int32(i))
    end
    return index,members
end

# Closest point of triangle (a,b,c) to p, with the point itself — the
# barycentric/edge Ericson case split shared by the feature-size probe.
function _auto_closest_triangle_kernel(p,a,b,c)
    ab=_sub3(b,a);ac=_sub3(c,a);ap=_sub3(p,a)
    d1=_distance_dot3(ab,ap);d2=_distance_dot3(ac,ap)
    (isfinite(d1) && isfinite(d2)) || return nothing
    (d1<=0 && d2<=0) && return _norm3(ap),a,map(-,ap)
    bp=_sub3(p,b);d3=_distance_dot3(ab,bp);d4=_distance_dot3(ac,bp)
    (isfinite(d3) && isfinite(d4)) || return nothing
    (d3>=0 && d4<=d3) && return _norm3(bp),b,map(-,bp)
    vc=d1*d4-d3*d2
    _distance_region_uncertain(d1,d4,d3,d2,vc) && return nothing
    if vc<=0 && d1>=0 && d3<=0
        t=d1/(d1-d3);q=_addscaled3(a,ab,t)
        direction=(t*ab[1]-ap[1],t*ab[2]-ap[2],t*ab[3]-ap[3])
        return _norm3(direction),q,direction
    end
    cp=_sub3(p,c);d5=_distance_dot3(ab,cp);d6=_distance_dot3(ac,cp)
    (isfinite(d5) && isfinite(d6)) || return nothing
    (d6>=0 && d5<=d6) && return _norm3(cp),c,map(-,cp)
    vb=d5*d2-d1*d6
    _distance_region_uncertain(d5,d2,d1,d6,vb) && return nothing
    if vb<=0 && d2>=0 && d6<=0
        t=d2/(d2-d6);q=_addscaled3(a,ac,t)
        direction=(t*ac[1]-ap[1],t*ac[2]-ap[2],t*ac[3]-ap[3])
        return _norm3(direction),q,direction
    end
    va=d3*d6-d5*d4
    _distance_region_uncertain(d3,d6,d5,d4,va) && return nothing
    if va<=0 && (d4-d3)>=0 && (d5-d6)>=0
        t=(d4-d3)/((d4-d3)+(d5-d6));bc=_sub3(c,b)
        q=_addscaled3(b,bc,t)
        direction=(t*bc[1]-bp[1],t*bc[2]-bp[2],t*bc[3]-bp[3])
        return _norm3(direction),q,direction
    end
    denom=inv(va+vb+vc);v=vb*denom;w=vc*denom
    q=_addscaled3(_addscaled3(a,ab,v),ac,w)
    # The world closest point can be unrepresentable even when its local
    # perpendicular displacement is accurate. Preserve that displacement
    # independently for both distance and the feature-size normal cone.
    normal=_distance_cross3(ab,ac)
    height=_distance_dot3(ap,normal)
    isfinite(height) || return nothing
    if height isa Float64
        magnitude=abs(ap[1]*normal[1])+abs(ap[2]*normal[2])+abs(ap[3]*normal[3])
        magnitude>0 && abs(height)<=8eps(Float64)*magnitude && return nothing
    end
    normal_length=_norm3(normal)
    signed_distance=height/normal_length
    direction=map(x->-signed_distance*(x/normal_length),normal)
    return abs(signed_distance),q,direction
end

@noinline function _auto_closest_triangle_exact(p,a,b,c)
    return setprecision(BigFloat,256) do
        R=Rational{BigInt}
        result=_auto_closest_triangle_kernel(map(R,p),map(R,a),map(R,b),map(R,c))
        result===nothing && error("AutomaticMeshSizeField: invalid closest-point geometry")
        return Float64(result[1]),map(Float64,result[2]),map(Float64,result[3])
    end
end

function _auto_closest_triangle(p,a,b,c)
    result=_auto_closest_triangle_kernel(p,a,b,c)
    if result===nothing || !isfinite(result[1]) || !all(isfinite,result[2]) || !all(isfinite,result[3])
        return _auto_closest_triangle_exact(p,a,b,c)
    end
    return result
end

function _auto_closest_point_triangle(p,a,b,c)
    distance,point,_=_auto_closest_triangle(p,a,b,c)
    return distance,point
end

@inline function _auto_scaled_tangent(edge)
    magnitude=maximum(abs,edge)
    isfinite(magnitude) && magnitude>0 || return nothing
    _,exponent=frexp(magnitude)
    scaled=(ldexp(edge[1],-exponent),ldexp(edge[2],-exponent),ldexp(edge[3],-exponent))
    for axis in 1:3
        edge[axis]!=0 && scaled[axis]==0 && return nothing
    end
    return scaled
end

@noinline function _auto_feature_cone_exact(p,a,b,c)
    return setprecision(BigFloat,256) do
        R=Rational{BigInt};pp=map(R,p);aa=map(R,a);bb=map(R,b);cc=map(R,c)
        normal=_distance_cross3(_sub3(bb,aa),_sub3(cc,aa))
        normal_squared=_dot3(normal,normal)
        iszero(normal_squared) && return false
        result=_auto_closest_triangle_kernel(pp,aa,bb,cc)
        result===nothing && return false
        approach=_sub3(result[2],pp)
        projection=_dot3(approach,normal)
        return 4projection^2>=_dot3(approach,approach)*normal_squared
    end
end

@inline function _auto_feature_cone(p,a,b,c,direction)
    first=_auto_scaled_tangent(_sub3(b,a));second=_auto_scaled_tangent(_sub3(c,a))
    (first===nothing || second===nothing) && return _auto_feature_cone_exact(p,a,b,c)
    normal=_distance_cross3(first,second);normal_length=_norm3(normal)
    # Nearly parallel rounded tangents can hide small vertex differences.
    # Decide their angle from the original coordinates instead.
    isfinite(normal_length) && normal_length>64eps(Float64) ||
        return _auto_feature_cone_exact(p,a,b,c)
    normal=(normal[1]/normal_length,normal[2]/normal_length,normal[3]/normal_length)
    scale=maximum(abs,direction)
    isfinite(scale) && scale>=floatmin(Float64) || return _auto_feature_cone_exact(p,a,b,c)
    approach=(direction[1]/scale,direction[2]/scale,direction[3]/scale)
    projection=abs(_dot3(approach,normal));threshold=.5*_norm3(approach)
    difference=projection-threshold
    # Normalization amplifies edge-subtraction error near parallel
    # tangents. Resolve the resulting angular uncertainty exactly.
    uncertainty=64eps(Float64)*max(1.0,inv(normal_length))*max(projection,threshold)
    abs(difference)<=uncertainty &&
        return _auto_feature_cone_exact(p,a,b,c)
    return difference>=0
end

# Per-vertex distance to the nearest non-incident triangle whose closest
# point lies within 60° of the candidate's normal cone. Triangles touching a
# co-located vertex are incident — shared edges are not gaps. `bound`
# (typically hmax·n_points_per_gap) prunes the BVH so only relevant hits are
# evaluated.
function _auto_local_feature_sizes(coords::AbstractMatrix{Float64},
                                   tris::AbstractMatrix{Int32};
                                   groups, bound::Float64)
    _,group_members=groups
    nt=size(tris,2)
    tf=DistanceField(;triangles=[
        ((coords[1,Int(tris[1,j])],coords[2,Int(tris[1,j])],
          coords[3,Int(tris[1,j])]),
         (coords[1,Int(tris[2,j])],coords[2,Int(tris[2,j])],
          coords[3,Int(tris[2,j])]),
         (coords[1,Int(tris[3,j])],coords[2,Int(tris[3,j])],
          coords[3,Int(tris[3,j])])) for j in 1:nt])
    # Per-vertex incident-triangle sets, shared through the co-location group.
    tris_of_vertex=[Int32[] for _ in axes(coords,2)]
    @inbounds for j in 1:nt
        for slot in 1:3
            push!(tris_of_vertex[Int(tris[slot,j])],Int32(j))
        end
    end
    incident=Vector{Set{Int32}}(undef,size(coords,2))
    @inbounds for i in axes(coords,2)
        incident[i]=Set{Int32}()
    end
    @inbounds for members in group_members
        shared=Set{Int32}()
        for v in members
            union!(shared,tris_of_vertex[Int(v)])
        end
        for v in members
            incident[Int(v)]=shared
        end
    end
    lfs=Vector{Float64}(undef,size(coords,2))
    @inbounds for i in axes(coords,2)
        p=(coords[1,i],coords[2,i],coords[3,i])
        lfs[i]=_auto_lfs_search(tf,1,p,incident[i],Float64(bound))
    end
    return lfs
end

function _auto_lfs_search(tf::DistanceField,node::Int,p,
                          incident::Set{Int32},best::Float64)
    _distance_box(p,tf.bvh_lo[node],tf.bvh_hi[node])>=best && return best
    count=tf.bvh_count[node]
    if count>0
        first=tf.bvh_first[node]
        np=size(tf.points,2);ns=size(tf.segments,2)
        @inbounds for pos in first:first+count-1
            j=tf.bvh_order[pos]-np-ns
            (j<1 || j in incident) && continue
            a=(tf.triangles[1,j],tf.triangles[2,j],tf.triangles[3,j])
            b=(tf.triangles[4,j],tf.triangles[5,j],tf.triangles[6,j])
            c=(tf.triangles[7,j],tf.triangles[8,j],tf.triangles[9,j])
            d,_,dq=_auto_closest_triangle(p,a,b,c)
            d<best || continue
            # Facing test: the approach direction must lie inside the
            # triangle's 60° normal cone (the medial-axis heuristic; coplanar
            # continuations approach in-plane and are not gaps).
            _auto_feature_cone(p,a,b,c,dq) || continue
            best=d
        end
        return best
    end
    left=tf.bvh_left[node];right=tf.bvh_right[node]
    dl=_distance_box(p,tf.bvh_lo[left],tf.bvh_hi[left])
    dr=_distance_box(p,tf.bvh_lo[right],tf.bvh_hi[right])
    if dl<=dr
        dl<best && (best=_auto_lfs_search(tf,left,p,incident,best))
        dr<best && (best=_auto_lfs_search(tf,right,p,incident,best))
    else
        dr<best && (best=_auto_lfs_search(tf,right,p,incident,best))
        dl<best && (best=_auto_lfs_search(tf,left,p,incident,best))
    end
    return best
end

# ── Adaptive octree storage ───────────────────────────────────────────────────

@inline _auto_isleaf(t::_AutoOctree,n::Int)=t.child[n][1]==0

@inline function _auto_octree_box(t::_AutoOctree,n::Int)
    e=t.edge/2^Int(t.level[n]);lo=t.nodelo[n]
    return lo,(lo[1]+e,lo[2]+e,lo[3]+e),e
end

function _auto_octree(lo::NTuple{3,Float64},edge::Float64)
    return _AutoOctree(lo,edge,[ntuple(_->Int32(0),8)],[lo],
                       Int32[0],Float64[Inf])
end

# Every prescription channel the octree resolves. `tri_ref`/`tri_sto` keep the
# upstream split between the refinement target `min(hc/2, hf)` (raw,
# `nElemPerCell = 2` halves the curvature part only) and the stored leaf size
# `min(hc, hf)` clamped into `[hmin, hmax]`. Non-surface sources carry
# feature-like (unhalved) refine targets and stored minima.
struct _AutoSources
    coords::Matrix{Float64}
    tris::Matrix{Int32}
    tri_ref::Vector{Float64}     # per-triangle refine target min(hc/2, hf)
    tri_sto::Vector{Float64}     # per-triangle stored size (clamped vertex min)
    pts::Matrix{Float64}         # 3×np point sources
    pt_h::Vector{Float64}        # prescribed size per point
    segs::Matrix{Float64}        # 6×ns segment sources (a|b columns)
    seg_h::Vector{Float64}       # prescribed size per segment
    fields::Vector{AbstractField} # scalar field samplers
    hn::Float64                  # hmin — global refinement floor
end

# Per-node membership of the prescription channels — split leaves re-sort
# their parents' lists into the children they still reach.
struct _AutoTouchers
    tri::Vector{Vector{Int32}}
    seg::Vector{Vector{Int32}}
    pt::Vector{Vector{Int32}}
end
_auto_touchers()=_AutoTouchers([Int32[]],[Int32[]],[Int32[]])

# Split leaf `n`. Touching triangles/segments and contained source points are
# re-tested against each child box, so a child no prescription reaches goes
# back to interior (its running minimum stays `Inf` and resolves to `hbulk`
# at finalisation).
function _auto_octree_split!(t::_AutoOctree,n::Int,
                             touch::_AutoTouchers,src::_AutoSources)
    lo,_,e=_auto_octree_box(t,n);h2=e/2
    kids=Vector{Int32}(undef,8)
    for slot in 1:8
        b0,b1,b2=(slot-1)&1,(slot-1)>>1&1,(slot-1)>>2&1
        clo=(lo[1]+b0*h2,lo[2]+b1*h2,lo[3]+b2*h2)
        push!(t.nodelo,clo);push!(t.level,t.level[n]+Int32(1))
        push!(t.child,ntuple(_->Int32(0),8));push!(t.size,Inf)
        push!(touch.tri,Int32[]);push!(touch.seg,Int32[]);push!(touch.pt,Int32[])
        kids[slot]=Int32(length(t.child))
    end
    t.child[n]=Tuple(kids)
    old_tri=touch.tri[n];old_seg=touch.seg[n];old_pt=touch.pt[n]
    touch.tri[n]=Int32[];touch.seg[n]=Int32[];touch.pt[n]=Int32[]
    coords=src.coords;tris=src.tris
    for j in old_tri
        a=(coords[1,Int(tris[1,j])],coords[2,Int(tris[1,j])],
           coords[3,Int(tris[1,j])])
        b=(coords[1,Int(tris[2,j])],coords[2,Int(tris[2,j])],
           coords[3,Int(tris[2,j])])
        c=(coords[1,Int(tris[3,j])],coords[2,Int(tris[3,j])],
           coords[3,Int(tris[3,j])])
        for k in kids
            c_lo,c_hi,_=_auto_octree_box(t,Int(k))
            _auto_tri_box_overlap(c_lo,c_hi,a,b,c) || continue
            push!(touch.tri[Int(k)],j)
            v=t.size[Int(k)];hv=src.tri_sto[j]
            t.size[Int(k)]=v<hv ? v : hv
        end
    end
    for j in old_seg
        a=(src.segs[1,j],src.segs[2,j],src.segs[3,j])
        b=(src.segs[4,j],src.segs[5,j],src.segs[6,j])
        for k in kids
            c_lo,c_hi,_=_auto_octree_box(t,Int(k))
            _auto_seg_box_overlap(c_lo,c_hi,a,b) || continue
            push!(touch.seg[Int(k)],j)
            v=t.size[Int(k)];hv=src.seg_h[j]
            t.size[Int(k)]=v<hv ? v : hv
        end
    end
    for j in old_pt
        p=(src.pts[1,j],src.pts[2,j],src.pts[3,j])
        for k in kids
            c_lo,c_hi,_=_auto_octree_box(t,Int(k))
            (c_lo[1]<=p[1]<=c_hi[1] && c_lo[2]<=p[2]<=c_hi[2] &&
             c_lo[3]<=p[3]<=c_hi[3]) || continue
            push!(touch.pt[Int(k)],j)
            v=t.size[Int(k)];hv=src.pt_h[j]
            t.size[Int(k)]=v<hv ? v : hv
        end
    end
    return t
end

# Triangle/AABB overlap — the thirteen separating axes of the standard test
# (three box face normals, the triangle plane normal, and nine box-edge ×
# triangle-edge cross products).
@inline function _auto_sat_overlap(axis,v0,v1,v2,r)
    p0=axis[1]*v0[1]+axis[2]*v0[2]+axis[3]*v0[3]
    p1=axis[1]*v1[1]+axis[2]*v1[2]+axis[3]*v1[3]
    p2=axis[1]*v2[1]+axis[2]*v2[2]+axis[3]*v2[3]
    lo=min(p0,p1,p2);hi=max(p0,p1,p2)
    return lo<=r && hi>=-r
end
function _auto_tri_box_overlap(lo::NTuple{3,Float64},hi::NTuple{3,Float64},
                               a,b,c)
    cx=(lo[1]+hi[1])/2;cy=(lo[2]+hi[2])/2;cz=(lo[3]+hi[3])/2
    hx=(hi[1]-lo[1])/2;hy=(hi[2]-lo[2])/2;hz=(hi[3]-lo[3])/2
    v0=(a[1]-cx,a[2]-cy,a[3]-cz)
    v1=(b[1]-cx,b[2]-cy,b[3]-cz)
    v2=(c[1]-cx,c[2]-cy,c[3]-cz)
    # Box face axes.
    (max(v0[1],v1[1],v2[1])<-hx || min(v0[1],v1[1],v2[1])>hx) && return false
    (max(v0[2],v1[2],v2[2])<-hy || min(v0[2],v1[2],v2[2])>hy) && return false
    (max(v0[3],v1[3],v2[3])<-hz || min(v0[3],v1[3],v2[3])>hz) && return false
    e0=_sub3(v1,v0);e1=_sub3(v2,v1);e2=_sub3(v0,v2)
    # Box-edge × triangle-edge cross axes.
    for e in (e0,e1,e2)
        _auto_sat_overlap((0.0,-e[3],e[2]),v0,v1,v2,
                          hy*abs(e[3])+hz*abs(e[2])) || return false
        _auto_sat_overlap((e[3],0.0,-e[1]),v0,v1,v2,
                          hx*abs(e[3])+hz*abs(e[1])) || return false
        _auto_sat_overlap((-e[2],e[1],0.0),v0,v1,v2,
                          hx*abs(e[2])+hy*abs(e[1])) || return false
    end
    # Triangle plane normal.
    nx=e0[2]*e1[3]-e0[3]*e1[2]
    ny=e0[3]*e1[1]-e0[1]*e1[3]
    nz=e0[1]*e1[2]-e0[2]*e1[1]
    s=nx*v0[1]+ny*v0[2]+nz*v0[3]
    r=hx*abs(nx)+hy*abs(ny)+hz*abs(nz)
    return abs(s)<=r
end

# Exact segment/AABB overlap — Liang–Barsky slab clipping of `ab`'s parameter
# interval by the three box slabs. The segment touches the box iff the
# clipped interval is non-empty.
function _auto_seg_box_overlap(lo::NTuple{3,Float64},hi::NTuple{3,Float64},
                               a,b)
    t0=0.0;t1=1.0
    @inbounds for d in 1:3
        dir=b[d]-a[d]
        if dir==0
            (a[d]<lo[d] || a[d]>hi[d]) && return false
        else
            u1=(lo[d]-a[d])/dir;u2=(hi[d]-a[d])/dir
            u1>u2 && ((u1,u2)=(u2,u1))
            t0=t0>u1 ? t0 : u1;t1=t1<u2 ? t1 : u2
            t0>t1 && return false
        end
    end
    return true
end

# Depth-first insertion of triangle `j`: every leaf whose box overlaps the
# triangle records it, and a touched leaf refines while
# `edge > min(hc/2, hf)` — the exact upstream `curvatureRefineCallback`
# criterion (`nElemPerCell = 2` halves the curvature prescription; the
# feature prescription is not halved) — still bounded by `edge ≥ hmin`,
# then stores the clamped `min(hc, hf)` minimum over its touchers.
function _auto_octree_insert_tri!(t::_AutoOctree,touch::_AutoTouchers,
                                  src::_AutoSources,j::Int)
    coords=src.coords;tris=src.tris
    a=(coords[1,Int(tris[1,j])],coords[2,Int(tris[1,j])],
       coords[3,Int(tris[1,j])])
    b=(coords[1,Int(tris[2,j])],coords[2,Int(tris[2,j])],
       coords[3,Int(tris[2,j])])
    c=(coords[1,Int(tris[3,j])],coords[2,Int(tris[3,j])],
       coords[3,Int(tris[3,j])])
    target=src.tri_ref[j];hv=src.tri_sto[j];hn=src.hn
    stack=Int32[1]
    while !isempty(stack)
        n=Int(pop!(stack))
        lo,hi,e=_auto_octree_box(t,n)
        _auto_tri_box_overlap(lo,hi,a,b,c) || continue
        if _auto_isleaf(t,n)
            if e>target && e>=hn && t.level[n]<64
                _auto_octree_split!(t,n,touch,src)
                append!(stack,t.child[n])
            else
                push!(touch.tri[n],Int32(j))
                t.size[n]>hv && (t.size[n]=hv)
            end
        else
            append!(stack,t.child[n])
        end
    end
    return t
end

# Point source `j`: every leaf whose (closed) box contains the point records
# it and refines while its edge exceeds the prescribed size — the feature-like
# unhalved rule upstream applies to `featureSizeAtVertices`. A point on a
# shared face may sit in several leaves; all of them tighten identically.
function _auto_octree_insert_point!(t::_AutoOctree,touch::_AutoTouchers,
                                    src::_AutoSources,j::Int)
    p=(src.pts[1,j],src.pts[2,j],src.pts[3,j])
    hv=src.pt_h[j];hn=src.hn
    stack=Int32[1]
    while !isempty(stack)
        n=Int(pop!(stack))
        lo,hi,e=_auto_octree_box(t,n)
        (lo[1]<=p[1]<=hi[1] && lo[2]<=p[2]<=hi[2] && lo[3]<=p[3]<=hi[3]) ||
            continue
        if _auto_isleaf(t,n)
            if e>hv && e>=hn && t.level[n]<64
                _auto_octree_split!(t,n,touch,src)
                append!(stack,t.child[n])
            else
                push!(touch.pt[n],Int32(j))
                t.size[n]>hv && (t.size[n]=hv)
            end
        else
            append!(stack,t.child[n])
        end
    end
    return t
end

# Segment source `j`: same prescription as a point, detected by the exact
# segment/box overlap — a curve tightens the octree along its whole length.
function _auto_octree_insert_seg!(t::_AutoOctree,touch::_AutoTouchers,
                                  src::_AutoSources,j::Int)
    a=(src.segs[1,j],src.segs[2,j],src.segs[3,j])
    b=(src.segs[4,j],src.segs[5,j],src.segs[6,j])
    hv=src.seg_h[j];hn=src.hn
    stack=Int32[1]
    while !isempty(stack)
        n=Int(pop!(stack))
        lo,hi,e=_auto_octree_box(t,n)
        _auto_seg_box_overlap(lo,hi,a,b) || continue
        if _auto_isleaf(t,n)
            if e>hv && e>=hn && t.level[n]<64
                _auto_octree_split!(t,n,touch,src)
                append!(stack,t.child[n])
            else
                push!(touch.seg[n],Int32(j))
                t.size[n]>hv && (t.size[n]=hv)
            end
        else
            append!(stack,t.child[n])
        end
    end
    return t
end

# Smallest finite sample of the source fields at `p`; non-finite answers
# place no constraint.
function _auto_fields_at(fields,p)
    m=Inf
    @inbounds for f in fields
        v=field_value(f,p[1],p[2],p[3])
        (isfinite(v) && v<m) && (m=v)
    end
    return m
end

# Scalar field sources — the upstream `sizeFunction` hook made effective.
# A leaf refines while its edge exceeds the smallest finite sample over the
# nine-point stencil (center + corners): corner samples catch a thin source
# band crossing the cell edge that the center alone would miss. A source
# strictly interior to a leaf and invisible to the stencil stays
# under-resolved — the documented bound on this channel (upstream's uniform
# hBulk grid misses sub-hBulk features the same way).
function _auto_octree_fields_refine!(t::_AutoOctree,touch::_AutoTouchers,
                                     src::_AutoSources)
    isempty(src.fields) && return t
    hn=src.hn
    while true
        marked=Int32[]
        for n in eachindex(t.child)
            _auto_isleaf(t,n) || continue
            t.level[n]<64 || continue
            lo,hi,e=_auto_octree_box(t,n)
            e>=hn || continue
            c=((lo[1]+hi[1])/2,(lo[2]+hi[2])/2,(lo[3]+hi[3])/2)
            m=_auto_fields_at(src.fields,c)
            @inbounds for b0 in (0,1),b1 in (0,1),b2 in (0,1)
                p=(b0==0 ? lo[1] : hi[1],b1==0 ? lo[2] : hi[2],
                   b2==0 ? lo[3] : hi[3])
                s=_auto_fields_at(src.fields,p)
                s<m && (m=s)
            end
            (isfinite(m) && e>m) && push!(marked,Int32(n))
        end
        isempty(marked) && return t
        for n in marked
            _auto_isleaf(t,Int(n)) &&
                _auto_octree_split!(t,Int(n),touch,src)
        end
    end
end

# Leaves sharing positive area with leaf `n`'s face in direction `dir`
# (1…6 = −x,+x,−y,+y,−z,+z) are appended to `out` (which is emptied first);
# `stack` is scratch space — both are caller-owned so the inner loops do not
# allocate. The level-`n` node on the far side is located by descending to a
# probe just across the face centre, then its subtree is pruned to the
# boundary leaves overlapping the face square — coarser neighbours collapse
# to the single early leaf.
function _auto_face_neighbors!(out::Vector{Int32},stack::Vector{Int32},
                               t::_AutoOctree,n::Int,dir::Int)
    empty!(out)
    axis=(dir+1)>>1;forward=iseven(dir)
    lo,hi,e=_auto_octree_box(t,n)
    faceplane=forward ? hi[axis] : lo[axis]
    # Faces on the padded domain boundary have no neighbour.
    forward && faceplane>=t.lo[axis]+t.edge-1e-9*e && return out
    !forward && faceplane<=t.lo[axis]+1e-9*e && return out
    probe=((lo[1]+hi[1])/2,(lo[2]+hi[2])/2,(lo[3]+hi[3])/2)
    probe=Base.setindex(probe,faceplane+(forward ? 1e-6*e : -1e-6*e),axis)
    m=1;target=Int(t.level[n])
    while !_auto_isleaf(t,m) && Int(t.level[m])<target
        lo_m,_,e_m=_auto_octree_box(t,m);h2=e_m/2
        slot=1+(probe[1]>=lo_m[1]+h2 ? 1 : 0)+
                (probe[2]>=lo_m[2]+h2 ? 2 : 0)+(probe[3]>=lo_m[3]+h2 ? 4 : 0)
        m=Int(t.child[m][slot])
    end
    _auto_isleaf(t,m) && (push!(out,Int32(m));return out)
    mask=Int32(1)<<(axis-1);bit=forward ? Int32(0) : mask
    tol=1e-12*e
    empty!(stack);push!(stack,Int32(m))
    while !isempty(stack)
        u=Int(pop!(stack));_,_,ue=_auto_octree_box(t,u)
        for (ci,c) in enumerate(t.child[u])
            c==0 && continue
            (Int32(ci-1)&mask)!=bit && continue   # only the leaf-facing half
            clo=t.nodelo[Int(c)];ce=ue/2
            inside=true
            for d in 1:3
                d==axis && continue
                if min(clo[d]+ce,hi[d])-max(clo[d],lo[d])<=-tol
                    inside=false;break
                end
            end
            inside || continue
            _auto_isleaf(t,Int(c)) ? push!(out,c) : push!(stack,c)
        end
    end
    return out
end
# 2:1 face balance: no leaf may sit next to a face-adjacent leaf more than
# one level deeper. Splits redistribute every prescription channel the same
# way the refinement splits do.
function _auto_octree_balance!(t::_AutoOctree,touch::_AutoTouchers,
                               src::_AutoSources)
    out=Int32[];stack=Int32[]
    while true
        marked=Int32[]
        for n in eachindex(t.child)
            _auto_isleaf(t,n) || continue
            ln=Int(t.level[n]);splitn=false
            for dir in 1:6
                _auto_face_neighbors!(out,stack,t,n,dir)
                for nb in out
                    Int(t.level[nb])>ln+1 && (splitn=true;break)
                end
                splitn && break
            end
            splitn && push!(marked,Int32(n))
        end
        isempty(marked) && return t
        for n in marked
            _auto_isleaf(t,Int(n)) &&
                _auto_octree_split!(t,Int(n),touch,src)
        end
    end
end

# Volumetric gradation (the upstream `limitSize` analogue): the multi-source
# shortest-path fixpoint `h[q] = min(h[q], h[p] + slope·(edge_p+edge_q)/2)`
# over face-adjacent leaf pairs — upstream's per-pair bound uses exactly the
# cell-edge half-sum `data_opp1->h/2 + data->h/2`, the axial centre distance
# across the shared face. Deterministic (float-key, id tie-break) and
# order-independent; upstream instead iterates a finite-difference gradient
# estimate and clamps pairs while the net directional gradient exceeds
# α+1e-3, so this fixpoint enforces the same bound uniformly and a little
# more strongly.
function _auto_octree_gradation!(t::_AutoOctree,slope::Float64)
    # Every face-adjacent pair is recorded exactly once: a deeper leaf's
    # across-face probe lands in its coarser neighbour leaf directly (the
    # deeper leaf records the pair), while equal-level pairs are recorded by
    # the larger id only — a coarser or same-level leaf's subtree walk also
    # reaches the deeper neighbour, so it is skipped there.
    pairs=Tuple{Int32,Int32}[]
    leaves=Int32[]
    out=Int32[];stack=Int32[]
    for n in eachindex(t.child)
        _auto_isleaf(t,n) || continue
        push!(leaves,Int32(n))
        ln=Int32(t.level[n])
        for dir in 1:6
            _auto_face_neighbors!(out,stack,t,n,dir)
            for nb in out
                (t.level[nb]>ln || (t.level[nb]==ln && n<Int(nb))) &&
                    continue
                push!(pairs,(Int32(n),nb))
            end
        end
    end
    nn=length(t.child)
    deg=zeros(Int,nn)
    for (a,b) in pairs
        deg[a]+=1;deg[b]+=1
    end
    firsts=Vector{Int}(undef,nn+1);firsts[1]=1
    @inbounds for i in 1:nn
        firsts[i+1]=firsts[i]+deg[i]
    end
    fill!(deg,0)
    nbr=Vector{Int32}(undef,2*length(pairs))
    wgt=Vector{Float64}(undef,2*length(pairs))
    for (a,b) in pairs
        _,_,ea=_auto_octree_box(t,Int(a))
        _,_,eb=_auto_octree_box(t,Int(b))
        # Upstream `limitSize` distances face neighbours by the axial
        # centre separation (edge_a + edge_b)/2 — tangential offsets of
        # hanging centres do not relax the bound.
        w=(ea+eb)/2*slope
        ia=firsts[a]+deg[a];deg[a]+=1;nbr[ia]=b;wgt[ia]=w
        ib=firsts[b]+deg[b];deg[b]+=1;nbr[ib]=a;wgt[ib]=w
    end
    heap=Tuple{Float64,Int32}[(t.size[n],n) for n in leaves]
    _auto_heap_siftup!.(Ref(heap),eachindex(heap))
    settled=falses(nn)
    while !isempty(heap)
        key,u=_auto_heap_pop!(heap)
        settled[u] && continue
        settled[u]=true
        t.size[u]=key
        @inbounds for k in firsts[u]:firsts[u+1]-1
            v=Int(nbr[k])
            settled[v] && continue
            cand=key+wgt[k]
            cand<t.size[v] || continue
            t.size[v]=cand
            _auto_heap_push!(heap,(cand,Int32(v)))
        end
    end
    return t
end

function _auto_octree_build(coords::AbstractMatrix{Float64},
                            tris::AbstractMatrix{Int32},
                            h::AbstractVector{Float64},
                            hc::AbstractVector{Float64},
                            hf::AbstractVector{Float64},
                            hbulk::Float64,hn::Float64,
                            slope::Float64,extend::Bool,
                            lo::NTuple{3,Float64},edge::Float64,
                            spts::AbstractMatrix{Float64},
                            sph::AbstractVector{Float64},
                            ssegs::AbstractMatrix{Float64},
                            ssh::AbstractVector{Float64},
                            sfields::Vector{AbstractField})
    t=_auto_octree(lo,edge)
    touch=_auto_touchers()
    nt=size(tris,2)
    tri_ref=Vector{Float64}(undef,nt);tri_sto=Vector{Float64}(undef,nt)
    @inbounds for j in axes(tris,2)
        a=Int(tris[1,j]);b=Int(tris[2,j]);c=Int(tris[3,j])
        # Upstream `curvatureRefineCallback`: refine while
        # `edge > min(hc/nElemPerCell, hf)` with `nElemPerCell = 2`; store the
        # clamped `min(hc, hf)` (the per-vertex `h` already combines both).
        tri_ref[j]=min(min(hc[a]/2,hf[a]),min(hc[b]/2,hf[b]),
                       min(hc[c]/2,hf[c]))
        tri_sto[j]=min(h[a],h[b],h[c])
    end
    src=_AutoSources(coords,tris,tri_ref,tri_sto,spts,sph,ssegs,ssh,
                     sfields,hn)
    for j in axes(tris,2)
        _auto_octree_insert_tri!(t,touch,src,j)
    end
    @inbounds for k in axes(spts,2)
        _auto_octree_insert_point!(t,touch,src,k)
    end
    @inbounds for k in axes(ssegs,2)
        _auto_octree_insert_seg!(t,touch,src,k)
    end
    _auto_octree_balance!(t,touch,src)
    if !isempty(sfields)
        # Balance may expose a field source to new leaf centers/corners, so
        # alternate refinement and balance until both are stable.
        while true
            _auto_octree_fields_refine!(t,touch,src)
            count=length(t.child)
            _auto_octree_balance!(t,touch,src)
            length(t.child)==count && break
        end
    end
    # Interior leaves — no prescription reaches them — take `hbulk`; a
    # source field still tightens every leaf to its clamped center sample,
    # the upstream `sizeFunction`/`assignSizeAfterRefinement` semantics.
    # Internal nodes carry the children minimum for introspection only.
    @inbounds for n in eachindex(t.child)
        if _auto_isleaf(t,n)
            v=t.size[n]
            isfinite(v) || (v=hbulk)
            if !isempty(sfields)
                lo_n,hi_n,_=_auto_octree_box(t,n)
                fc=_auto_fields_at(sfields,
                    ((lo_n[1]+hi_n[1])/2,(lo_n[2]+hi_n[2])/2,
                     (lo_n[3]+hi_n[3])/2))
                (isfinite(fc) && fc<v) && (v=fc)
            end
            t.size[n]=v
        end
    end
    @inbounds for n in reverse(eachindex(t.child))
        _auto_isleaf(t,n) && continue
        m=Inf
        for c in t.child[n]
            m=min(m,t.size[Int(c)])
        end
        t.size[n]=m
    end
    extend && _auto_octree_gradation!(t,slope)
    return t
end

# The leaf containing `p`; queries outside the padded domain clamp onto the
# boundary leaf, mirroring upstream's bounded octree.
function _auto_octree_locate(t::_AutoOctree,p::NTuple{3,Float64})
    hi=(t.lo[1]+t.edge,t.lo[2]+t.edge,t.lo[3]+t.edge)
    q=(clamp(p[1],t.lo[1],hi[1]),clamp(p[2],t.lo[2],hi[2]),
       clamp(p[3],t.lo[3],hi[3]))
    n=1
    while !_auto_isleaf(t,n)
        lo,_,e=_auto_octree_box(t,n);h2=e/2
        slot=1+(q[1]>=lo[1]+h2 ? 1 : 0)+(q[2]>=lo[2]+h2 ? 2 : 0)+
                (q[3]>=lo[3]+h2 ? 4 : 0)
        n=Int(t.child[n][slot])
    end
    return n
end

# Edge-length gradation as a multi-source shortest-path problem on the union
# edge graph: h'[v] = min_u (h[u] + slope·|u…v|). Every vertex starts as a
# source at its prescribed value; a binary-heap Dijkstra settles the unique
# order-independent fixpoint in O(E log V) with vertex-id tie-breaks so the
# pop order is deterministic.
function _auto_smooth_sizes!(h::AbstractVector{Float64},
                             coords::AbstractMatrix{Float64},
                             tris::AbstractMatrix{Int32},slope::Float64)
    nv=length(h)
    edges=Set{Tuple{Int32,Int32}}()
    @inbounds for j in axes(tris,2)
        a=tris[1,j];b=tris[2,j];c=tris[3,j]
        push!(edges,a<b ? (a,b) : (b,a))
        push!(edges,b<c ? (b,c) : (c,b))
        push!(edges,a<c ? (a,c) : (c,a))
    end
    ordered=sort!(collect(edges))
    # CSR adjacency.
    degree=zeros(Int,nv)
    @inbounds for e in ordered
        degree[Int(e[1])]+=1;degree[Int(e[2])]+=1
    end
    firsts=Vector{Int}(undef,nv+1);firsts[1]=1
    @inbounds for i in 1:nv
        firsts[i+1]=firsts[i]+degree[i]
    end
    fill!(degree,0)
    nbr=Vector{Int32}(undef,2length(ordered))
    wgt=Vector{Float64}(undef,2length(ordered))
    @inbounds for e in ordered
        a,b=Int(e[1]),Int(e[2])
        d=sqrt((coords[1,a]-coords[1,b])^2+
               (coords[2,a]-coords[2,b])^2+
               (coords[3,a]-coords[3,b])^2)*slope
        ia=firsts[a]+degree[a];degree[a]+=1
        ib=firsts[b]+degree[b];degree[b]+=1
        nbr[ia]=Int32(b);wgt[ia]=d
        nbr[ib]=Int32(a);wgt[ib]=d
    end
    # Min-heap of (tentative size, vertex) with vertex-id tie-breaks.
    heap=Tuple{Float64,Int32}[(h[i],Int32(i)) for i in 1:nv]
    _auto_heap_siftup!.(Ref(heap),eachindex(heap))
    settled=falses(nv)
    while !isempty(heap)
        key,u=_auto_heap_pop!(heap)
        settled[u] && continue
        settled[u]=true
        h[u]=key
        @inbounds for k in firsts[u]:firsts[u+1]-1
            v=Int(nbr[k])
            settled[v] && continue
            cand=key+wgt[k]
            cand<h[v] || continue
            h[v]=cand
            _auto_heap_push!(heap,(cand,Int32(v)))
        end
    end
    return h
end

@inline function _auto_heap_less(a::Tuple{Float64,Int32},
                                 b::Tuple{Float64,Int32})
    return a[1]<b[1] || (a[1]==b[1] && a[2]<b[2])
end
function _auto_heap_push!(heap::Vector{Tuple{Float64,Int32}},
                          item::Tuple{Float64,Int32})
    push!(heap,item)
    _auto_heap_siftup!(heap,length(heap))
    return heap
end
function _auto_heap_siftup!(heap::Vector{Tuple{Float64,Int32}},i::Int)
    while i>1
        parent=i>>1
        _auto_heap_less(heap[i],heap[parent]) || return heap
        heap[i],heap[parent]=heap[parent],heap[i]
        i=parent
    end
    return heap
end
function _auto_heap_pop!(heap::Vector{Tuple{Float64,Int32}})
    top=heap[1]
    tail=pop!(heap)
    isempty(heap) && return top
    heap[1]=tail
    i=1;n=length(heap)
    while true
        child=2i
        child>n && break
        child<n && _auto_heap_less(heap[child+1],heap[child]) && (child+=1)
        _auto_heap_less(heap[child],heap[i]) || break
        heap[i],heap[child]=heap[child],heap[i]
        i=child
    end
    return top
end
# Per-vertex maximum principal curvature |κ| — the native counterpart of
# upstream's `CurvatureRusinkiewicz` (src/numeric/curvature.cpp), which the
# automatic field runs separately on each model face. The pipeline is the
# published Rusinkiewicz 2004 construction: area-weighted vertex normals, a
# 6×4 least-squares second-fundamental tensor per triangle in its own edge
# frame, a per-vertex projection/accumulation into the vertex tangent frame
# (uniform mean, as upstream — no Voronoi weighting), and the 2×2 symmetric
# eigendecomposition whose extreme |λ| is the kmax upstream feeds
# `2π/(nodePerTwoPi·kmax)`. Only the eigenvalue magnitudes are needed, so the
# eigenvectors upstream builds for its vector output are skipped.
function _auto_vertex_max_curvature(coords::AbstractMatrix{Float64},
                                    tris::AbstractMatrix{Int32})
    nv=size(coords,2);nt=size(tris,2)
    normals=zeros(Float64,3,nv)
    incident=[Int32[] for _ in 1:nv]
    @inbounds for t in 1:nt
        a=Int(tris[1,t]);b=Int(tris[2,t]);c=Int(tris[3,t])
        ab=_sub3((coords[1,b],coords[2,b],coords[3,b]),
                 (coords[1,a],coords[2,a],coords[3,a]))
        ac=_sub3((coords[1,c],coords[2,c],coords[3,c]),
                 (coords[1,a],coords[2,a],coords[3,a]))
        n=(ab[2]*ac[3]-ab[3]*ac[2],ab[3]*ac[1]-ab[1]*ac[3],
           ab[1]*ac[2]-ab[2]*ac[1])
        for v in (a,b,c)
            normals[1,v]+=n[1];normals[2,v]+=n[2];normals[3,v]+=n[3]
            push!(incident[v],Int32(t))
        end
    end
    @inbounds for i in 1:nv
        nn=_norm3((normals[1,i],normals[2,i],normals[3,i]))
        if isfinite(nn) && nn>0
            normals[1,i]/=nn;normals[2,i]/=nn;normals[3,i]/=nn
        else
            normals[1,i]=0.0;normals[2,i]=0.0;normals[3,i]=0.0
        end
    end
    # Second fundamental tensor per triangle, solved in the triangle's own
    # frame u = p1−p0, v = n×u. The 6×4 least-squares system pairs each
    # opposite-edge direction with the normal difference across it
    # (eₖ = pₖ₊₁−pₖ₊₂, Δnₖ = nₖ₊₁−nₖ₊₂), then symmetrizes the two
    # off-diagonal coefficients.
    tensor=zeros(Float64,3,nt)   # rows: c00, c01=c10 (symmetrized), c11
    sys=zeros(Float64,6,4);rhs=zeros(Float64,6)
    @inbounds for t in 1:nt
        i0=Int(tris[1,t]);i1=Int(tris[2,t]);i2=Int(tris[3,t])
        p=((coords[1,i0],coords[2,i0],coords[3,i0]),
           (coords[1,i1],coords[2,i1],coords[3,i1]),
           (coords[1,i2],coords[2,i2],coords[3,i2]))
        e=(_sub3(p[2],p[3]),_sub3(p[3],p[1]),_sub3(p[1],p[2]))
        dn=(_sub3((normals[1,i1],normals[2,i1],normals[3,i1]),
                  (normals[1,i2],normals[2,i2],normals[3,i2])),
            _sub3((normals[1,i2],normals[2,i2],normals[3,i2]),
                  (normals[1,i0],normals[2,i0],normals[3,i0])),
            _sub3((normals[1,i0],normals[2,i0],normals[3,i0]),
                  (normals[1,i1],normals[2,i1],normals[3,i1])))
        e0=_sub3(p[2],p[1]);e1=_sub3(p[3],p[1])
        nx=e0[2]*e1[3]-e0[3]*e1[2]
        ny=e0[3]*e1[1]-e0[1]*e1[3]
        nz=e0[1]*e1[2]-e0[2]*e1[1]
        nn=_norm3((nx,ny,nz))
        (isfinite(nn) && nn>0) || continue    # degenerate: zero tensor
        nu=(nx/nn,ny/nn,nz/nn)
        lu=_norm3(e0)
        (isfinite(lu) && lu>0) || continue
        u=(e0[1]/lu,e0[2]/lu,e0[3]/lu)
        v=(nu[2]*u[3]-nu[3]*u[2],nu[3]*u[1]-nu[1]*u[3],nu[1]*u[2]-nu[2]*u[1])
        fill!(sys,0.0);fill!(rhs,0.0)
        for k in 1:3
            eu=_distance_dot3(e[k],u);ev=_distance_dot3(e[k],v)
            sys[2k-1,1]=eu;sys[2k-1,2]=ev
            sys[2k,3]=eu;sys[2k,4]=ev
            rhs[2k-1]=_distance_dot3(dn[k],u);rhs[2k]=_distance_dot3(dn[k],v)
        end
        # Normal equations solved by the shared 4×4 elimination — the
        # upstream cofactor inverse is used unconditionally there (its
        # singular-det path returns garbage); a singular system here keeps
        # the zero tensor, which a planar triangle produces anyway.
        N=zeros(Float64,4,4);B=zeros(Float64,4)
        for i in 1:4,j in 1:4
            s=0.0
            for k in 1:6; s+=sys[k,i]*sys[k,j]; end
            N[i,j]=s
        end
        for i in 1:4
            s=0.0
            for k in 1:6; s+=sys[k,i]*rhs[k]; end
            B[i]=s
        end
        sol=_solve4(N,B)
        sol===nothing && continue
        tensor[1,t]=sol[1]
        tensor[2,t]=0.5*(sol[2]+sol[3])
        tensor[3,t]=sol[4]
    end
    # Per-vertex: project each incident triangle's tensor into the vertex
    # tangent frame and average — upstream's uniform `A /= count` form, no
    # area weighting. kmax is the extreme |λ| of the 2×2 symmetric tensor.
    kmax=zeros(Float64,nv)
    @inbounds for i in 1:nv
        inc=incident[i]
        isempty(inc) && continue
        n=(normals[1,i],normals[2,i],normals[3,i])
        # computeLocalFrame: u along z if |nx| dominates, else x.
        seed=abs(n[1])>abs(n[2]) && abs(n[1])>abs(n[3]) ?
             (0.0,0.0,1.0) : (1.0,0.0,0.0)
        vP=_cross3(n,seed);lv=_norm3(vP)
        (isfinite(lv) && lv>0) || continue   # zero normal: no curvature
        vP=(vP[1]/lv,vP[2]/lv,vP[3]/lv)
        uP=_cross3(vP,n)
        A=0.0;B=0.0;D=0.0;count=0
        for t32 in inc
            t=Int(t32)
            i0=Int(tris[1,t]);i1=Int(tris[2,t]);i2=Int(tris[3,t])
            p0=(coords[1,i0],coords[2,i0],coords[3,i0])
            p1=(coords[1,i1],coords[2,i1],coords[3,i1])
            p2=(coords[1,i2],coords[2,i2],coords[3,i2])
            e0=_sub3(p1,p0);e1=_sub3(p2,p0)
            nx=e0[2]*e1[3]-e0[3]*e1[2]
            ny=e0[3]*e1[1]-e0[1]*e1[3]
            nz=e0[1]*e1[2]-e0[2]*e1[1]
            nn=_norm3((nx,ny,nz))
            (isfinite(nn) && nn>0) || continue
            nu=(nx/nn,ny/nn,nz/nn)
            lu=_norm3(e0)
            (isfinite(lu) && lu>0) || continue
            uF=(e0[1]/lu,e0[2]/lu,e0[3]/lu)
            vF=_cross3(nu,uF)
            up=(_distance_dot3(uP,uF),_distance_dot3(uP,vF))
            lup=hypot(up[1],up[2])
            (isfinite(lup) && lup>0) || continue
            up=(up[1]/lup,up[2]/lup)
            vp=(_distance_dot3(vP,uF),_distance_dot3(vP,vF))
            lvp=hypot(vp[1],vp[2])
            (isfinite(lvp) && lvp>0) || continue
            vp=(vp[1]/lvp,vp[2]/lvp)
            c0=tensor[1,t];c1=tensor[2,t];c3=tensor[3,t]
            A+=up[1]*up[1]*c0+2*up[1]*up[2]*c1+up[2]*up[2]*c3
            D+=vp[1]*vp[1]*c0+2*vp[1]*vp[2]*c1+vp[2]*vp[2]*c3
            B+=vp[1]*up[1]*c0+(vp[2]*up[1]+vp[1]*up[2])*c1+vp[2]*up[2]*c3
            count+=1
        end
        count>0 || continue
        A/=count;B/=count;D/=count
        tr=A+D;det2=A*D-B*B
        s=sqrt(max(tr*tr/4-det2,0.0))
        λ1=tr/2+s;λ2=tr/2-s
        kmax[i]=max(abs(λ1),abs(λ2))
    end
    return kmax
end
# 4×4 partial-pivot solve for the curvature normal equations. The pivot test
# is relative to the input's own magnitude — an absolute `eps` floor would
# misreport any mesh scaled below ~1e-8 as singular (the normal-equation
# entries scale with edge², so a 1e-9 octahedron sits at 1e-18), silently
# dropping every triangle's tensor and flattening the curvature estimate.
function _solve4(A::Matrix{Float64},b::Vector{Float64})
    M=copy(A); x=copy(b)
    ref=0.0
    @inbounds for i in 1:4, j in 1:4
        ref=max(ref,abs(M[i,j]))
    end
    tol=eps(Float64)*ref
    @inbounds for k in 1:4
        piv=k; amax=abs(M[k,k])
        for i in k+1:4
            if abs(M[i,k])>amax; amax=abs(M[i,k]); piv=i; end
        end
        amax<=tol && return nothing
        if piv!=k
            for j in k:4; M[k,j],M[piv,j]=M[piv,j],M[k,j]; end
            x[k],x[piv]=x[piv],x[k]
        end
        for i in k+1:4
            f=M[i,k]/M[k,k]; M[i,k]=0
            for j in k+1:4; M[i,j]-=f*M[k,j]; end
            x[i]-=f*x[k]
        end
    end
    @inbounds for i in 4:-1:1
        s=x[i]
        for j in i+1:4; s-=M[i,j]*x[j]; end
        abs(M[i,i])<=tol && return nothing
        x[i]=s/M[i,i]
    end
    return x
end
function field_value(field::AutomaticMeshSizeField,x,y,z)
    p=(_float_value(x,"AutomaticMeshSizeField","x"),
       _float_value(y,"AutomaticMeshSizeField","y"),
       _float_value(z,"AutomaticMeshSizeField","z"))
    leaf=_auto_octree_locate(field.octree,p)
    return clamp(field.octree.size[leaf],field.hmin,field.hmax)
end

# ── External process ──────────────────────────────────────────────────────────

"""
    ExternalProcessField(command)

Gmsh `ExternalProcess` protocol: write three native `Float64` coordinates and
read one `Float64` size. An empty command or a failed handshake is a blocker.
"""
mutable struct ExternalProcessField <: AbstractSizeField
    command::String
    io::Union{Nothing,Base.Process}
    lock::ReentrantLock
    closed::Bool
end
function ExternalProcessField(command::AbstractString)
    cmd=String(strip(command))
    isempty(cmd) && throw(ArgumentError("ExternalProcessField: command must be non-empty"))
    field=ExternalProcessField(cmd,nothing,ReentrantLock(),false)
    finalizer(field) do value
        _ext_close_io!(value,false)
    end
    return field
end
function _ext_start!(field::ExternalProcessField)
    field.closed && throw(ArgumentError("ExternalProcessField: field is closed"))
    field.io===nothing || return
    try
        command=if Sys.iswindows()
            # cmd.exe parses its command tail itself. CRT argument escaping
            # would insert backslashes before quotes in executable/file paths.
            # /s removes exactly our outer quote pair, preserving the user's
            # command, and ComSpec works even when PATH omits System32.
            shell=get(ENV,"COMSPEC",joinpath(get(ENV,"SystemRoot","C:\\Windows"),
                                            "System32","cmd.exe"))
            Cmd(Cmd([shell,"/d","/s","/c","\""*field.command*"\""]);
                windows_verbatim=true,windows_hide=true)
        else
            Cmd(["/bin/sh","-c",field.command])
        end
        field.io=open(command; read=true, write=true)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("ExternalProcessField: failed to launch $(field.command): $err"))
    end
end

function _ext_close_io!(field::ExternalProcessField,throw_errors::Bool)
    io=field.io
    field.io=nothing
    io===nothing && return nothing
    first_error=nothing
    # Some failed or partially initialized process streams throw from `isopen`.
    # Attempting the protocol terminator directly keeps finalization best-effort
    # while explicit `close` still reports a real transport error.
    try
        write(io,NaN); write(io,NaN); write(io,NaN); flush(io)
    catch err
        err isa InterruptException && throw_errors && rethrow()
        # Once the NaN shutdown record reaches the child it may close its read
        # end before Julia finishes flushing/closing the bidirectional process.
        # EPIPE is therefore an expected shutdown race; `close(io)` below still
        # reports an abnormal child exit through its own non-EPIPE exception.
        !(err isa Base.IOError && err.code==Base.UV_EPIPE) && (first_error=err)
    end
    # Close only the child's stdin before waiting. Closing the read side here
    # can race with the child's final response flush and make an otherwise clean
    # protocol peer exit with EPIPE.
    try
        close(Base.pipe_writer(io))
    catch err
        err isa InterruptException && throw_errors && rethrow()
        if !(err isa Base.IOError && err.code==Base.UV_EPIPE)
            first_error===nothing && (first_error=err)
        end
    end
    if throw_errors
        status=timedwait(() -> process_exited(io),5.0;pollint=0.01)
        if status==:timed_out
            try
                kill(io)
                wait(io)
            catch err
                err isa InterruptException && rethrow()
                first_error===nothing && (first_error=err)
            end
            first_error===nothing && (first_error=ErrorException(
                "external process did not exit within 5 seconds after its shutdown record"))
        else
            try
                success(io) || (first_error===nothing &&
                    (first_error=Base.ProcessFailedException(io)))
            catch err
                err isa InterruptException && rethrow()
                first_error===nothing && (first_error=err)
            end
        end
    elseif process_running(io)
        # A finalizer or failed/cancelled transaction cannot safely reuse this
        # transport. Terminate the process owned by this field before dropping
        # the last handle; libuv will reap it asynchronously.
        try
            kill(io)
        catch
        end
    end
    try
        close(Base.pipe_reader(io))
    catch err
        err isa InterruptException && throw_errors && rethrow()
        if !(err isa Base.IOError && err.code==Base.UV_EPIPE)
            first_error===nothing && (first_error=err)
        end
    end
    if throw_errors && first_error!==nothing
        throw(ArgumentError("ExternalProcessField: failed to close process: " *
                            sprint(showerror,first_error)))
    end
    return nothing
end

function Base.close(field::ExternalProcessField)
    lock(field.lock)
    try
        field.closed && return nothing
        field.closed=true
        return _ext_close_io!(field,true)
    finally
        unlock(field.lock)
    end
end
Base.isopen(field::ExternalProcessField)=!field.closed

function field_value(field::ExternalProcessField,x,y,z)::Float64
    x=_float_value(x,"ExternalProcessField","x")
    y=_float_value(y,"ExternalProcessField","y")
    z=_float_value(z,"ExternalProcessField","z")
    lock(field.lock)
    try
        _ext_start!(field)
        io=field.io::Base.Process
        write(io,x); write(io,y); write(io,z); flush(io)
        v=read(io,Float64)
        isfinite(v) || throw(ArgumentError("ExternalProcessField: non-finite value at ($x,$y,$z)"))
        return v
    catch err
        _ext_close_io!(field,false)
        field.closed=true
        err isa InterruptException && rethrow()
        err isa ArgumentError && rethrow()
        throw(ArgumentError("ExternalProcessField: protocol failure at ($x,$y,$z): $err"))
    finally
        unlock(field.lock)
    end
end
