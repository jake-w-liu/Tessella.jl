"""
    Predicates

Exact, adaptive geometric predicates — the correctness foundation of the whole
mesher. Floating-point predicate
inconsistency is *the* root cause of the "overlapping facets / empty volume"
failures we are building Tessella to defeat, so every sign returned here is
provably the true sign of an exact determinant.

Scheme (Shewchuk-style staged precision, simplified to two stages):

1. **Fast filter.** Evaluate the determinant in `Float64` with a certified a
   priori error bound. If the magnitude exceeds the bound, the floating-point
   sign is guaranteed correct and is returned immediately.
2. **Exact fallback.** Otherwise recompute the determinant in exact
   `Rational{BigInt}` arithmetic (every finite `Float64` is a dyadic rational, so
   the conversion is loss-free) and return its exact sign.

The bare predicates (`orient2`, `orient3`, `incircle`, `insphere`) return
`-1`, `0`, or `+1` and are checked against an *independent* exact-rational oracle
on an exhaustive degenerate set (see `test/core/predicates_test.jl`).

On top of them, the `*_sos` variants take vertex **indices** and apply
Simulation of Simplicity (Edelsbrunner–Mücke): when the exact determinant is
zero, a deterministic symbolic perturbation keyed on the indices breaks the tie,
so a mesher never has to handle a genuine zero. The perturbation is consistent
(the same four points always resolve the same way), which is what keeps the
3-D kernel's decisions globally coherent.
"""
module Predicates

export orient2, orient3, incircle, insphere
export orient2_sos, orient3_sos, incircle_sos, insphere_sos
export incircle3_sos
export orient2_rat, orient3_rat, incircle_rat, insphere_rat
export diametral_sign

# ── Shewchuk static error bounds for IEEE-754 double ────────────────────────────
# ε is the unit roundoff (half an ulp at 1.0). The A-bounds are the first-stage
# static filters from Shewchuk, "Adaptive Precision Floating-Point Arithmetic and
# Fast Robust Geometric Predicates" (1997), §4. orient2/orient3 run the A-stage
# filter, then the exact expansion stages B–D (PredicatesAdaptive.jl), and only
# fall back to exact dyadic BigInt arithmetic outside the expansion magnitude
# guard; incircle/insphere run the A-stage filter, then an exact expansion
# evaluation, and use BigInt only outside the expansion magnitude band.
const EPS = 2.0^-53
const CCWERRBOUND_A  = (3.0  + 16.0  * EPS) * EPS
const O3DERRBOUND_A  = (7.0  + 56.0  * EPS) * EPS
const ICCERRBOUND_A  = (10.0 + 96.0  * EPS) * EPS
const ISPERRBOUND_A  = (16.0 + 224.0 * EPS) * EPS

@inline _isign(x)::Int = x > 0 ? 1 : (x < 0 ? -1 : 0)
@inline _normal_errbound(x::Float64) = isfinite(x)&&x>=floatmin(Float64)
# Shewchuk's A-stage bounds assume an unbounded exponent range.  With gradual
# underflow every multiplication may additionally lose up to half the smallest
# subnormal (2^-1075) in absolute terms, and an underflowed partial product is
# later MULTIPLIED by the remaining factors (a z-difference, a lift), so its lost
# bits can dominate a determinant whose computed value and permanent are both
# comfortably normal (e.g. orient3 with |Δz|≈1e300 and |Δx·Δy|≈1e-400).  Each
# A-stage bound therefore adds `_UNDERFLOW_PAD` times an upper bound (≥ 1) on the
# factor that multiplies each partial product.  The pad only needs to cover a few
# multiples of 2^-1075; it is taken as floatmin(Float64) = 2^-1022 so that the pad
# arithmetic itself never produces a subnormal (subnormal operands make x86 float
# operations ~10x slower), and it only matters for determinants near 2^-1022.
const _UNDERFLOW_PAD = floatmin(Float64)

# Scratch owned by the thread that runs a task. A caller takes its slot and
# finishes with it before any yield point, so no other task on that thread can
# touch it meanwhile. Growth may wait for the lock, and the waiting task can
# resume on another thread, so the thread id is read again after every growth.
# Growth publishes a new vector instead of resizing the one other threads are
# reading; existing slots keep their objects.
mutable struct _ThreadSlots{T,F}
    @atomic slots::Vector{T}
    const make::F
    const lock::ReentrantLock
end
_ThreadSlots{T}(make::F) where {T,F}=_ThreadSlots{T,F}(T[],make,ReentrantLock())

@inline function _thread_slot(holder::_ThreadSlots)
    while true
        tid=Threads.threadid()
        slots=@atomic :acquire holder.slots
        tid<=length(slots) && return @inbounds slots[tid]
        _grow_thread_slots!(holder,tid)
    end
end

@noinline function _grow_thread_slots!(holder::_ThreadSlots{T},tid::Int) where {T}
    lock(holder.lock) do
        old=@atomic :acquire holder.slots
        count=max(tid,Threads.maxthreadid())
        length(old)>=count && return nothing
        slots=Vector{T}(undef,count)
        copyto!(slots,old)
        for index in length(old)+1:count
            slots[index]=holder.make()
        end
        @atomic :release holder.slots=slots
        return nothing
    end
    return nothing
end

include("PredicatesAdaptive.jl") # stages B–D: exact expansions for orient2/orient3

# Points are accepted either as tuples/vectors of coordinates.  Predicates are public
# numerical contracts, so a non-finite or non-representable coordinate is an explicit
# input error rather than a fabricated zero sign (NaN comparisons are all false).
@inline function _coordf(p,i::Int)
    raw=try
        p[i]
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("geometric predicate: point has no coordinate $i: " *
                            sprint(showerror,err)))
    end
    raw isa Bool && throw(ArgumentError(
        "geometric predicate: coordinate $i must not be Bool"))
    v=_coord_float64(raw,i)
    isfinite(v)||throw(ArgumentError("geometric predicate: coordinate $i must be finite (got $v)"))
    v
end
@inline _coord_float64(raw::Float64,::Int)=raw
function _coord_float64(raw,i::Int)
    v=try
        Float64(raw)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("geometric predicate: coordinate $i must be Float64-representable: " *
                            sprint(showerror,err)))
    end
    # `Float64` rounds a rational, a wide integer or a BigFloat without a word,
    # and the sign would then be that of the rounded point: (1, 1//3) is exactly
    # on the line through (0,0) and (3,1), its rounding is not. The *_rat
    # predicates take exact coordinates.
    (isfinite(v) && v!=raw) && throw(ArgumentError(
        "geometric predicate: coordinate $i ($raw) is not exactly a Float64; " *
        "use the *_rat predicates for exact rational coordinates"))
    v
end
@inline _x(p) = _coordf(p,1)
@inline _y(p) = _coordf(p,2)
@inline _z(p) = _coordf(p,3)

@inline function _sos_indices(idx::Tuple{Vararg{Integer,N}},caller::AbstractString) where {N}
    out=ntuple(N) do k
        i=idx[k]
        i isa Bool && throw(ArgumentError("$caller: indices must not be Bool"))
        (typemin(Int)<=i<=typemax(Int)) ||
            throw(ArgumentError("$caller: index $i does not fit the platform Int type"))
        Int(i)
    end
    @inbounds for i in 1:N-1,j in i+1:N
        out[i]!=out[j] || throw(ArgumentError("$caller: SoS indices must be pairwise distinct"))
    end
    out
end

@inline function _ratpoint(p,d::Int,caller::AbstractString)
    ntuple(d) do k
        raw=try
            p[k]
        catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("$caller: point has no coordinate $k: " *
                                sprint(showerror,err)))
        end
        raw isa Bool && throw(ArgumentError("$caller: coordinate $k must not be Bool"))
        try
            Rational{BigInt}(raw)
        catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("$caller: coordinate $k must be an exact finite real: " *
                                sprint(showerror,err)))
        end
    end
end
@inline function _ratpoint(p::NTuple{2,Rational{BigInt}},d::Int,caller::AbstractString)
    d==2||throw(ArgumentError("$caller: point has 2 coordinates but $d are required"));p
end
@inline function _ratpoint(p::NTuple{3,Rational{BigInt}},d::Int,caller::AbstractString)
    d==3||throw(ArgumentError("$caller: point has 3 coordinates but $d are required"));p
end

# ════════════════════════════════════════════════════════════════════════════════
# orient2 — sign of the signed area of triangle (a, b, c).
#   > 0 : c is left of a→b (counter-clockwise)
#   < 0 : c is right (clockwise)
#   = 0 : a, b, c collinear
# ════════════════════════════════════════════════════════════════════════════════
"""
    orient2(a, b, c) -> Int

Exact sign of the signed area of the triangle `(a, b, c)`. `+1` if `c` lies to
the left of the directed line `a→b` (counter-clockwise), `-1` to the right,
`0` if the three points are exactly collinear. `a`,`b`,`c` are indexable 2-D
coordinates.
"""
function orient2(a, b, c)::Int
    ax = _x(a); ay = _y(a)
    bx = _x(b); by = _y(b)
    cx = _x(c); cy = _y(c)

    detleft  = (ax - cx) * (by - cy)
    detright = (ay - cy) * (bx - cx)
    det = detleft - detright

    # Certain-sign shortcuts + A-stage filter. A product rounds to a value of
    # its own sign, but it can underflow to zero: then only an exactly zero
    # factor certifies detright = 0. Near 2^-1075 the rounded differences can
    # even order detleft and an underflowed detright the wrong way.
    if detleft > 0.0
        (detright < 0.0 || (detright == 0.0 && (ay == cy || bx == cx))) && return 1
        detsum = detleft + detright
    elseif detleft < 0.0
        (detright > 0.0 || (detright == 0.0 && (ay == cy || bx == cx))) && return -1
        detsum = -detleft - detright
    else
        if ax==cx||by==cy
            sy=ay>cy ? 1 : (ay<cy ? -1 : 0)
            sx=bx>cx ? 1 : (bx<cx ? -1 : 0)
            return -sy*sx
        end
        # A nonzero exact product can underflow to signed zero (for example at
        # coordinate scale 1e-300). Zero floating products therefore do not
        # certify collinearity; the exact dyadic fallback must decide the sign.
        return _orient2_exact(ax, ay, bx, by, cx, cy)
    end
    errbound = CCWERRBOUND_A * detsum + _UNDERFLOW_PAD
    (_normal_errbound(errbound)&&(det>=errbound||-det>=errbound)) && return _isign(det)

    # Stages B–D: exact Float64 expansions (no allocation); the BigInt path
    # remains for inputs outside the expansion magnitude guard.
    adaptive = _orient2_adaptive(ax, ay, bx, by, cx, cy, detsum)
    adaptive === nothing || return adaptive
    return _orient2_exact(ax, ay, bx, by, cx, cy)
end

# Every finite Float64 is dyadic (m·2^e), so a coordinate tuple shares a common
# denominator 2^K; scaling by that positive 2^K leaves every exact-predicate SIGN
# unchanged — orient2/orient3 are homogeneous in the coords, and incircle/insphere in
# the coords AND their paraboloid lift with matching total degree. Evaluating over
# these common-denominator BigInt INTEGERS skips Rational GCD/normalization on every
# op: ≈1.8× faster on the exact fallback path, sign-identical (verified against the
# Rational form and the module's exhaustive independent oracle).
@inline function _common_ints(vals::NTuple{N,Float64}) where {N}
    rs = ntuple(i -> Rational{BigInt}(vals[i]), N)
    ks = ntuple(i -> trailing_zeros(denominator(rs[i])), N)
    K  = maximum(ks)
    return ntuple(i -> numerator(rs[i]) << (K - ks[i]), N)
end

function _orient2_exact(ax, ay, bx, by, cx, cy)::Int
    Ax, Ay, Bx, By, Cx, Cy = _common_ints((ax, ay, bx, by, cx, cy))
    det = (Ax - Cx) * (By - Cy) - (Ay - Cy) * (Bx - Cx)
    return det > 0 ? 1 : (det < 0 ? -1 : 0)
end

# ════════════════════════════════════════════════════════════════════════════════
# orient3 — sign of the signed volume of tetrahedron (a, b, c, d).
#   > 0 : d is below the plane of a,b,c as seen so that a,b,c is CCW
#         (i.e. (a,b,c,d) is negatively/positively oriented per convention below)
# Convention (Shewchuk): returns > 0 iff d lies below the oriented plane through
# a,b,c — equivalently the determinant of [a-d; b-d; c-d] is positive.
# ════════════════════════════════════════════════════════════════════════════════
"""
    orient3(a, b, c, d) -> Int

Exact sign of the orientation determinant of the tetrahedron `(a, b, c, d)`:
`sign(det[a-d, b-d, c-d])`. `+1` if `d` is below the plane through `a,b,c`
oriented counter-clockwise (right-hand rule), `-1` above, `0` if the four points
are exactly coplanar.
"""
function orient3(a, b, c, d)::Int
    ax = _x(a); ay = _y(a); az = _z(a)
    bx = _x(b); by = _y(b); bz = _z(b)
    cx = _x(c); cy = _y(c); cz = _z(c)
    dx = _x(d); dy = _y(d); dz = _z(d)

    adx = ax - dx; ady = ay - dy; adz = az - dz
    bdx = bx - dx; bdy = by - dy; bdz = bz - dz
    cdx = cx - dx; cdy = cy - dy; cdz = cz - dz

    bdxcdy = bdx * cdy; cdxbdy = cdx * bdy
    cdxady = cdx * ady; adxcdy = adx * cdy
    adxbdy = adx * bdy; bdxady = bdx * ady

    det = adz * (bdxcdy - cdxbdy) +
          bdz * (cdxady - adxcdy) +
          cdz * (adxbdy - bdxady)

    permanent = (abs(bdxcdy) + abs(cdxbdy)) * abs(adz) +
                (abs(cdxady) + abs(adxcdy)) * abs(bdz) +
                (abs(adxbdy) + abs(bdxady)) * abs(cdz)
    errbound = O3DERRBOUND_A * permanent +
               _UNDERFLOW_PAD * ((abs(adz) + abs(bdz)) + (abs(cdz) + 1.0))
    (_normal_errbound(errbound)&&(det>errbound||-det>errbound)) && return _isign(det)

    # Stages B–D: exact Float64 expansions (no allocation); the BigInt path
    # remains for inputs outside the expansion magnitude guard.
    adaptive = _orient3_adaptive(ax, ay, az, bx, by, bz, cx, cy, cz, dx, dy, dz,
                                 permanent)
    adaptive === nothing || return adaptive
    return _orient3_exact(ax, ay, az, bx, by, bz, cx, cy, cz, dx, dy, dz)
end

# Native circumcenters consume the adaptive determinant magnitude.
function _orient3_value(a,b,c,d)
    a=(_x(a),_y(a),_z(a));b=(_x(b),_y(b),_z(b))
    c=(_x(c),_y(c),_z(c));d=(_x(d),_y(d),_z(d))
    adx=a[1]-d[1];ady=a[2]-d[2];adz=a[3]-d[3]
    bdx=b[1]-d[1];bdy=b[2]-d[2];bdz=b[3]-d[3]
    cdx=c[1]-d[1];cdy=c[2]-d[2];cdz=c[3]-d[3]
    p1=bdx*cdy;p2=cdx*bdy;p3=cdx*ady;p4=adx*cdy;p5=adx*bdy;p6=bdx*ady
    value=adz*(p1-p2)+bdz*(p3-p4)+cdz*(p5-p6)
    permanent=(abs(p1)+abs(p2))*abs(adz)+(abs(p3)+abs(p4))*abs(bdz)+
              (abs(p5)+abs(p6))*abs(cdz)
    error=O3DERRBOUND_A*permanent+_UNDERFLOW_PAD*((abs(adz)+abs(bdz))+(abs(cdz)+1.0))
    (isfinite(error)&&error>=floatmin(Float64)&&(value>error||-value>error)) && return value
    adaptive=_orient3_adaptive(a...,b...,c...,d...,permanent,Val(true))
    adaptive===nothing || return adaptive
    R=Rational{BigInt}
    u=ntuple(axis->R(a[axis])-R(d[axis]),3)
    v=ntuple(axis->R(b[axis])-R(d[axis]),3)
    w=ntuple(axis->R(c[axis])-R(d[axis]),3)
    return Float64(u[3]*(v[1]*w[2]-w[1]*v[2])+
        v[3]*(w[1]*u[2]-u[1]*w[2])+w[3]*(u[1]*v[2]-v[1]*u[2]))
end

function _orient3_exact(ax, ay, az, bx, by, bz, cx, cy, cz, dx, dy, dz)::Int
    Ax,Ay,Az,Bx,By,Bz,Cx,Cy,Cz,Dx,Dy,Dz = _common_ints((ax,ay,az,bx,by,bz,cx,cy,cz,dx,dy,dz))
    adx = Ax-Dx; ady = Ay-Dy; adz = Az-Dz
    bdx = Bx-Dx; bdy = By-Dy; bdz = Bz-Dz
    cdx = Cx-Dx; cdy = Cy-Dy; cdz = Cz-Dz
    det = adz * (bdx * cdy - cdx * bdy) +
          bdz * (cdx * ady - adx * cdy) +
          cdz * (adx * bdy - bdx * ady)
    return det > 0 ? 1 : (det < 0 ? -1 : 0)
end

# ════════════════════════════════════════════════════════════════════════════════
# incircle — is d inside the circle through a, b, c?
# Returns > 0 iff d is inside the circumcircle of the CCW triangle (a,b,c).
# ════════════════════════════════════════════════════════════════════════════════
"""
    incircle(a, b, c, d) -> Int

Exact in-circle test. With `(a, b, c)` in counter-clockwise order, returns `+1`
if `d` lies strictly inside their circumcircle, `-1` strictly outside, `0`
exactly on the circle. (If `(a,b,c)` is clockwise the sign is reversed, per the
determinant definition.)
"""
function incircle(a, b, c, d)::Int
    ax = _x(a); ay = _y(a)
    bx = _x(b); by = _y(b)
    cx = _x(c); cy = _y(c)
    dx = _x(d); dy = _y(d)

    adx = ax - dx; ady = ay - dy
    bdx = bx - dx; bdy = by - dy
    cdx = cx - dx; cdy = cy - dy

    bdxcdy = bdx * cdy; cdxbdy = cdx * bdy
    cdxady = cdx * ady; adxcdy = adx * cdy
    adxbdy = adx * bdy; bdxady = bdx * ady

    alift = adx * adx + ady * ady
    blift = bdx * bdx + bdy * bdy
    clift = cdx * cdx + cdy * cdy

    det = alift * (bdxcdy - cdxbdy) +
          blift * (cdxady - adxcdy) +
          clift * (adxbdy - bdxady)

    ka = abs(bdxcdy) + abs(cdxbdy)
    kb = abs(cdxady) + abs(adxcdy)
    kc = abs(adxbdy) + abs(bdxady)
    permanent = ka * alift + kb * blift + kc * clift
    # Underflow pad: a lost bit of a 2x2 minor is scaled by its lift, a lost bit
    # of a lift by its minor.
    errbound = ICCERRBOUND_A * permanent +
               _UNDERFLOW_PAD * (((alift + blift) + (clift + 1.0)) + ((ka + kb) + kc))
    (_normal_errbound(errbound)&&(det>errbound||-det>errbound)) && return _isign(det)

    # Exact Float64 expansions (no allocation); BigInt only outside their band.
    expansion = _incircle_expansion(ax, ay, bx, by, cx, cy, dx, dy)
    expansion === nothing || return expansion
    return _incircle_exact(ax, ay, bx, by, cx, cy, dx, dy)
end

function _incircle_exact(ax, ay, bx, by, cx, cy, dx, dy)::Int
    Ax,Ay,Bx,By,Cx,Cy,Dx,Dy = _common_ints((ax,ay,bx,by,cx,cy,dx,dy))
    adx = Ax-Dx; ady = Ay-Dy
    bdx = Bx-Dx; bdy = By-Dy
    cdx = Cx-Dx; cdy = Cy-Dy
    alift = adx * adx + ady * ady
    blift = bdx * bdx + bdy * bdy
    clift = cdx * cdx + cdy * cdy
    det = alift * (bdx * cdy - cdx * bdy) +
          blift * (cdx * ady - adx * cdy) +
          clift * (adx * bdy - bdx * ady)
    return det > 0 ? 1 : (det < 0 ? -1 : 0)
end

# ════════════════════════════════════════════════════════════════════════════════
# insphere — is e inside the sphere through a, b, c, d?
# Returns > 0 iff e is inside the circumsphere of the positively-oriented
# tetrahedron (a,b,c,d) (i.e. orient3(a,b,c,d) > 0).
# ════════════════════════════════════════════════════════════════════════════════
"""
    insphere(a, b, c, d, e) -> Int

Exact in-sphere test. If `orient3(a,b,c,d) > 0`, returns `+1` when `e` lies
strictly inside the circumsphere of `(a,b,c,d)`, `-1` outside, `0` on the sphere.
The raw determinant sign is relative to the orientation of `(a,b,c,d)`; callers
that need the geometric "inside" should combine with `orient3`.
"""
function insphere(a, b, c, d, e)::Int
    ax = _x(a); ay = _y(a); az = _z(a)
    bx = _x(b); by = _y(b); bz = _z(b)
    cx = _x(c); cy = _y(c); cz = _z(c)
    dx = _x(d); dy = _y(d); dz = _z(d)
    ex = _x(e); ey = _y(e); ez = _z(e)

    aex = ax - ex; aey = ay - ey; aez = az - ez
    bex = bx - ex; bey = by - ey; bez = bz - ez
    cex = cx - ex; cey = cy - ey; cez = cz - ez
    dex = dx - ex; dey = dy - ey; dez = dz - ez

    ab = aex * bey - bex * aey
    bc = bex * cey - cex * bey
    cd = cex * dey - dex * cey
    da = dex * aey - aex * dey
    ac = aex * cey - cex * aey
    bd = bex * dey - dex * bey

    abc = aez * bc - bez * ac + cez * ab
    bcd = bez * cd - cez * bd + dez * bc
    cda = cez * da + dez * ac + aez * cd
    dab = dez * ab + aez * bd + bez * da

    alift = aex * aex + aey * aey + aez * aez
    blift = bex * bex + bey * bey + bez * bez
    clift = cex * cex + cey * cey + cez * cez
    dlift = dex * dex + dey * dey + dez * dez

    det = (dlift * abc - clift * dab) + (blift * cda - alift * bcd)

    aezplus = abs(aez); bezplus = abs(bez)
    cezplus = abs(cez); dezplus = abs(dez)
    aexbey = abs(aex * bey); bexaey = abs(bex * aey)
    bexcey = abs(bex * cey); cexbey = abs(cex * bey)
    cexdey = abs(cex * dey); dexcey = abs(dex * cey)
    dexaey = abs(dex * aey); aexdey = abs(aex * dey)
    aexcey = abs(aex * cey); cexaey = abs(cex * aey)
    bexdey = abs(bex * dey); dexbey = abs(dex * bey)
    ka = (cexdey + dexcey) * bezplus + (dexbey + bexdey) * cezplus +
         (bexcey + cexbey) * dezplus
    kb = (dexaey + aexdey) * cezplus + (aexcey + cexaey) * dezplus +
         (cexdey + dexcey) * aezplus
    kc = (aexbey + bexaey) * dezplus + (bexdey + dexbey) * aezplus +
         (dexaey + aexdey) * bezplus
    kd = (bexcey + cexbey) * aezplus + (cexaey + aexcey) * bezplus +
         (aexbey + bexaey) * cezplus
    permanent = ka * alift + kb * blift + kc * clift + kd * dlift
    # Underflow pad: lost bits of a 2x2 minor are scaled by a z-difference and a
    # lift, of a 3x3 minor by a lift, of a lift by its 3x3 minor.
    liftsum = (alift + blift) + (clift + dlift)
    zsum = (aezplus + bezplus) + (cezplus + dezplus)
    errbound = ISPERRBOUND_A * permanent +
               _UNDERFLOW_PAD * ((zsum + 1.0) * liftsum + (((ka + kb) + (kc + kd)) + 1.0))
    (_normal_errbound(errbound)&&(det>errbound||-det>errbound)) && return _isign(det)

    # Exact Float64 expansions (no allocation); BigInt only outside their band.
    expansion = _insphere_expansion(ax, ay, az, bx, by, bz, cx, cy, cz, dx, dy, dz, ex, ey, ez)
    expansion === nothing || return expansion
    return _insphere_exact(ax, ay, az, bx, by, bz, cx, cy, cz, dx, dy, dz, ex, ey, ez)
end

function _insphere_exact(ax, ay, az, bx, by, bz, cx, cy, cz,
                         dx, dy, dz, ex, ey, ez)::Int
    Ax,Ay,Az,Bx,By,Bz,Cx,Cy,Cz,Dx,Dy,Dz,Ex,Ey,Ez =
        _common_ints((ax,ay,az,bx,by,bz,cx,cy,cz,dx,dy,dz,ex,ey,ez))
    aex = Ax-Ex; aey = Ay-Ey; aez = Az-Ez
    bex = Bx-Ex; bey = By-Ey; bez = Bz-Ez
    cex = Cx-Ex; cey = Cy-Ey; cez = Cz-Ez
    dex = Dx-Ex; dey = Dy-Ey; dez = Dz-Ez

    ab = aex * bey - bex * aey
    bc = bex * cey - cex * bey
    cd = cex * dey - dex * cey
    da = dex * aey - aex * dey
    ac = aex * cey - cex * aey
    bd = bex * dey - dex * bey

    abc = aez * bc - bez * ac + cez * ab
    bcd = bez * cd - cez * bd + dez * bc
    cda = cez * da + dez * ac + aez * cd
    dab = dez * ab + aez * bd + bez * da

    alift = aex * aex + aey * aey + aez * aez
    blift = bex * bex + bey * bey + bez * bez
    clift = cex * cex + cey * cey + cez * cez
    dlift = dex * dex + dey * dey + dez * dez

    det = (dlift * abc - clift * dab) + (blift * cda - alift * bcd)
    return _isign(det)
end

# ════════════════════════════════════════════════════════════════════════════════
# Simulation of Simplicity (SoS) wrappers.
#
# Edelsbrunner & Mücke, "Simulation of Simplicity" (1990). Each point i is
# perturbed by (ε^(2^(i·d − 1)), …, ε^(2^(i·d − d))) for ε → 0⁺, with a virtual
# "infinite" index ordering. The upshot for a determinant predicate that comes
# out exactly zero is: expand the perturbed determinant as a polynomial in ε and
# return the sign of the lowest-order nonzero term. For orient/incircle/insphere
# those leading terms are a fixed sequence of lower-degree minors evaluated in a
# canonical order determined by *sorting the point indices*.
#
# We realise SoS operationally: sort the input points by index (tracking the
# permutation parity), evaluate the exact primary determinant, and if it is zero
# fall to the documented minor sequence in sorted order. Sorting makes the
# tie-break independent of the argument order the caller happened to use, which
# is exactly the global consistency SoS guarantees. The returned sign is the
# geometric sign for the *original* argument order (parity reapplied).
# ════════════════════════════════════════════════════════════════════════════════

# Sort helper: returns (perm parity ∈ {+1,-1}, sorted point tuple) for indices.
@inline function _sort2(i, pi, j, pj)
    i < j ? (1, pi, pj) : (-1, pj, pi)
end

"""
    orient2_sos(pa, pb, pc, ia, ib, ic) -> Int (±1, never 0)

Simulation-of-Simplicity orient2: exact orient2, and on an exact collinearity a
deterministic symbolic tie-break keyed on the integer indices `ia,ib,ic`
(all distinct). Never returns 0.
"""
function orient2_sos(pa, pb, pc, ia::Integer, ib::Integer, ic::Integer)::Int
    idx=_sos_indices((ia,ib,ic),"orient2_sos")
    s = orient2(pa, pb, pc)
    s != 0 && return s
    # Degenerate (collinear/coincident): resolve by the exact +ε Edelsbrunner–Mücke SoS
    # via the SAME canonical evaluator (`_orient_nd_sos_exact`) that orient3_sos/
    # incircle_sos/insphere_sos fall through to, so all four predicates break ties under
    # ONE consistent +ε scheme. (The earlier hand-coded first-order minor sequence agreed
    # on all distinct-point configs but disagreed with the canonical evaluator on
    # coincident-coordinate inputs — measured 144/4416 coincident vs 0/1584 distinct; the
    # canonical route makes the four-predicate consistency hold for every input.)
    return _orient2_sos_exact(pa, pb, pc, idx...)
end

# Sort four (index, point) pairs ascending by index; return (parity, sorted).
@inline function _sort4_pts(t)
    v = [t[1], t[2], t[3], t[4]]
    perm = 1
    @inbounds for i in 1:3, j in 1:3-i+1
        if v[j][1] > v[j+1][1]
            v[j], v[j+1] = v[j+1], v[j]
            perm = -perm
        end
    end
    return perm, (v[1], v[2], v[3], v[4])
end

"""
    orient3_sos(pa, pb, pc, pd, ia, ib, ic, id) -> Int (±1, never 0)

Simulation-of-Simplicity orient3. Exact orient3; on an exact coplanarity, a
deterministic tie-break keyed on the distinct indices. Never returns 0.
"""
function orient3_sos(pa, pb, pc, pd,
                     ia::Integer, ib::Integer, ic::Integer, id::Integer)::Int
    idx=_sos_indices((ia,ib,ic,id),"orient3_sos")
    s = orient3(pa, pb, pc, pd)
    s != 0 && return s
    # Exact coplanarity: resolve by the canonical +ε Edelsbrunner–Mücke SoS, the SAME
    # evaluator orient2_sos/incircle_sos/insphere_sos use — so all four predicates break
    # ties under ONE consistent scheme. (The earlier hand-coded 8-minor sequence agreed
    # with the canonical evaluator on most configs but MIScomputed the +ε leading term on
    # some coplanar-distinct configs — verified against a finite-ε exact-rational oracle:
    # e.g. points on x=2 gave −1 where the true +ε limit is +1. That path is reachable in
    # the perturb=false kernel, so it is replaced with the always-correct exact SoS.)
    return _orient3_sos_exact(pa, pb, pc, pd, idx...)
end

"""
    incircle_sos(pa, pb, pc, pd, ia, ib, ic, id) -> Int (±1, never 0)

Simulation-of-Simplicity in-circle. Never returns 0.
"""
function incircle_sos(pa, pb, pc, pd,
                      ia::Integer, ib::Integer, ic::Integer, id::Integer)::Int
    idx=_sos_indices((ia,ib,ic,id),"incircle_sos")
    s = incircle(pa, pb, pc, pd)
    s != 0 && return s
    perm, sp = _sort4_pts(((idx[1], pa), (idx[2], pb), (idx[3], pc), (idx[4], pd)))
    b = sp[2][2]; c = sp[3][2]; d = sp[4][2]
    # Leading SoS term of a degenerate in-circle is the orient2 of the three
    # highest-sorted points (lifting the lowest away): the first nonzero of an
    # orient3-style minor sequence. Using orient2 of (b,c,d) resolves the
    # generic cocircular tie; deeper minors cover full symmetry.
    m = orient2(b, c, d); m != 0 && return perm * m
    a = sp[1][2]
    m = orient2(a, c, d); m != 0 && return perm * (-m)
    m = orient2(a, b, d); m != 0 && return perm * m
    m = orient2(a, b, c); m != 0 && return perm * (-m)
    # Fully degenerate (all orient2 minors vanish ⇒ the 4 points are collinear): the
    # fast minors cannot resolve it. Fall to the exact +ε SoS of the paraboloid-lifted
    # points, correct here where the constant `return perm` was only coincidentally so.
    return _incircle_sos_exact(pa, pb, pc, pd, idx...)
end

"""
    insphere_sos(pa, pb, pc, pd, pe, ia, ib, ic, id, ie) -> Int (±1, never 0)

Simulation-of-Simplicity in-sphere. Never returns 0.
"""
function insphere_sos(pa, pb, pc, pd, pe,
                      ia::Integer, ib::Integer, ic::Integer,
                      id::Integer, ie::Integer)::Int
    idx=_sos_indices((ia,ib,ic,id,ie),"insphere_sos")
    s = insphere(pa, pb, pc, pd, pe)
    s != 0 && return s
    # Exact +ε SoS via the paraboloid lift — consistent with orient3/incircle. The old
    # hand-derived orient3-minor sequence evaluated the OPPOSITE (−ε) perturbation (a
    # sign inconsistency with orient3, which the 3-D kernel needs to agree — cavity by
    # insphere, orientation by orient3; verified 120/120 vs the +ε canonical oracle),
    # and its constant `return perm` fallthrough was also wrong for 5 coplanar points.
    # Reached only for exactly cospherical inputs (rare — the kernel pre-perturbs), so
    # the BigInt cost is irrelevant.
    return _insphere_sos_exact(pa, pb, pc, pd, pe, idx...)
end

# ════════════════════════════════════════════════════════════════════════════════
# Exact +ε Simulation-of-Simplicity leading-term sign (degenerate fallthrough).
#
# When the fast float-minor sequence leaves a *fully* degenerate tie unresolved (all
# minors vanish — e.g. 4 collinear points for orient3), fall to this exact
# evaluation under the Edelsbrunner–Mücke perturbation
# pᵢ[j] += ε^(2^(rankᵢ·d − j)), ε→0⁺. Distinct powers of two make every subset of
# perturbed entries carry a unique exponent, so generalized exact cofactors can be
# visited in exponent order and evaluation stops at the first nonzero coefficient.
# This is the SoS definition itself, without materialising a potentially huge sparse
# polynomial. It is correct for every configuration and consistent with the +ε fast-
# path minors (which handle the common, non-fully-degenerate degeneracies).
# ════════════════════════════════════════════════════════════════════════════════

# rank[k] = ascending-index rank (1-based) of the k-th argument point.
@inline _sos_ranks(idx::NTuple{N,Int}) where {N} =
    ntuple(i -> 1 + count(j -> idx[j] < idx[i], 1:N), N)   # indices are distinct

# Exact +ε SoS sign of the orientation of M=(d+1) points in d-space. `coords[k]` is a
# length-d tuple of exact values (Float64 for real coords, Rational{BigInt} for a
# paraboloid-lift coordinate). Correct for every degenerate configuration.
#
# Each perturbation exponent is a distinct power of two.  Consequently every subset
# of perturbed matrix entries has a unique epsilon exponent: coefficients from
# different subsets can never cancel.  Expand by generalized cofactors over the
# at-most 501 partial row/coordinate-column matchings of a 5x5 determinant, ordered
# by exponent, and stop at the first nonzero exact minor.  The ordered cofactor
# table depends only on (M, d) and the index ranks, so it is built once per rank
# permutation and cached.  A minor that keeps only Float64 coordinate columns
# (`nf` leading columns of every point are Float64) is the homogeneous orientation
# of a coordinate projection — a coordinate comparison, `orient2` or `orient3` —
# and is decided by those exact adaptive predicates without allocation; any other
# minor (one that keeps a paraboloid-lift column, or rational coordinates) is
# evaluated by the exact fraction-free BigInt determinant.
struct _SoSTerm
    rows::Vector{Int8}   # remaining rows (argument positions), increasing
    cols::Vector{Int8}   # remaining coordinate columns, increasing (ones column implicit)
    flip::Bool           # generalized-cofactor sign
end

const _SOS_TERMS = Dict{Tuple{Int,Int,NTuple{5,Int8}},Vector{_SoSTerm}}()
const _SOS_TERMS_LOCK = ReentrantLock()

function _build_sos_terms(M::Int, d::Int, rk)
    choices = Tuple{Int,Vector{Int},Vector{Int}}[]
    rows = Int[]; cols = Int[]
    function visit(nextrow::Int, used::UInt, exponent::Int)
        push!(choices, (exponent, copy(rows), copy(cols)))
        @inbounds for r in nextrow:M, c in 1:d
            bit = UInt(1) << (c - 1)
            used & bit == 0 || continue
            push!(rows, r); push!(cols, c)
            visit(r + 1, used | bit, exponent + (1 << (rk[r] * d - c)))
            pop!(rows); pop!(cols)
        end
    end
    visit(1, zero(UInt), 0); sort!(choices; by=first)
    terms = Vector{_SoSTerm}(undef, length(choices))
    for (k, (_, rs, cs)) in enumerate(choices)
        inversions = 0
        @inbounds for i in 1:length(cs), j in i+1:length(cs); cs[i] > cs[j] && (inversions += 1); end
        terms[k] = _SoSTerm(Int8[r for r in 1:M if !(r in rs)], Int8[c for c in 1:d if !(c in cs)],
                            isodd(sum(rs) + sum(cs) + inversions))
    end
    return terms
end

function _sos_terms(M::Int, d::Int, rk)
    key = (M, d, ntuple(i -> i <= M ? Int8(rk[i]) : Int8(0), 5))
    lock(_SOS_TERMS_LOCK) do
        get!(() -> _build_sos_terms(M, d, rk), _SOS_TERMS, key)
    end
end

# Exact sign of det[coords[r][cols] 1] over r in rows (homogeneous orientation).
function _sos_minor_sign(coords, rows::Vector{Int8}, cols::Vector{Int8}, nf::Int)::Int
    k = length(rows)
    k == 1 && return 1
    @inbounds if cols[end] <= nf
        r1 = rows[1]; r2 = rows[2]
        if k == 2
            a = Float64(coords[r1][cols[1]]); b = Float64(coords[r2][cols[1]])
            return a > b ? 1 : (a < b ? -1 : 0)
        elseif k == 3
            c1 = cols[1]; c2 = cols[2]; r3 = rows[3]
            return orient2((Float64(coords[r1][c1]), Float64(coords[r1][c2])),
                           (Float64(coords[r2][c1]), Float64(coords[r2][c2])),
                           (Float64(coords[r3][c1]), Float64(coords[r3][c2])))
        elseif k == 4
            p(r) = (Float64(coords[r][cols[1]]), Float64(coords[r][cols[2]]),
                    Float64(coords[r][cols[3]]))
            return orient3(p(r1), p(r2), p(rows[3]), p(rows[4]))
        end
    end
    if k <= 4 && coords[1] isa _LiftPt
        s = _lift_minor_expansion(coords, rows, cols, nf)
        s === nothing || return s
    end
    A = Matrix{_RAT}(undef, k, k)
    @inbounds for (i, r) in enumerate(rows)
        for (j, c) in enumerate(cols); A[i, j] = _RAT(coords[r][c]); end
        A[i, k] = one(_RAT)
    end
    return _rat_det_sign(A)
end

# `known_zero=true` skips the unperturbed determinant (term 1) when the caller has
# already established that it vanishes exactly.
function _orient_nd_sos_exact(coords, idx::NTuple{M,Int}, d::Int; nf::Int=0,
                              known_zero::Bool=false)::Int where {M}
    rk = _sos_ranks(idx)
    M == d + 1 || throw(ArgumentError("SoS orientation requires d+1 points"))
    terms = _sos_terms(M, d, rk)
    for k in (known_zero ? 2 : 1):length(terms)
        term = @inbounds terms[k]
        s = _sos_minor_sign(coords, term.rows, term.cols, nf)
        s == 0 && continue
        return term.flip ? -s : s
    end
    error("SoS determinant remained identically zero")
end

"""
    _orient2_sos_exact(pa,pb,pc, ia,ib,ic) -> Int (±1)

Exact +ε SoS sign of the 2-D orientation for the (degenerate) argument points, keyed
on the distinct indices — the 2-D analogue of `_orient3_sos_exact`, so `orient2_sos`
resolves ties by the same canonical evaluator as the higher-dimension predicates.
"""
function _orient2_sos_exact(pa, pb, pc, ia::Integer, ib::Integer, ic::Integer)::Int
    coords = ((_x(pa),_y(pa)), (_x(pb),_y(pb)), (_x(pc),_y(pc)))
    return _orient_nd_sos_exact(coords, (Int(ia),Int(ib),Int(ic)), 2; nf=2, known_zero=true)
end

"""
    _orient3_sos_exact(pa,pb,pc,pd, ia,ib,ic,id) -> Int (±1)

Exact +ε SoS sign of the 3-D orientation for the (degenerate) argument points, keyed
on the distinct indices. Correct for every configuration, collinear included.
"""
function _orient3_sos_exact(pa, pb, pc, pd,
                            ia::Integer, ib::Integer, ic::Integer, id::Integer)::Int
    coords = ((_x(pa),_y(pa),_z(pa)), (_x(pb),_y(pb),_z(pb)),
              (_x(pc),_y(pc),_z(pc)), (_x(pd),_y(pd),_z(pd)))
    return _orient_nd_sos_exact(coords, (Int(ia),Int(ib),Int(ic),Int(id)), 3; nf=3, known_zero=true)
end

# incircle SoS = orientation SoS of the points lifted to the paraboloid (x,y,x²+y²),
# with the lift an INDEPENDENT coordinate perturbed by the EM scheme (the algorithm-
# consistent formulation — verified against a canonical lifted-orientation oracle over
# every degenerate labeling). Reached only for the fully-degenerate (collinear) tie.
@inline _incircle_lift(p) = (x = _x(p); y = _y(p); _LiftPt((x, y), (x, y)))
function _incircle_sos_exact(pa, pb, pc, pd,
                             ia::Integer, ib::Integer, ic::Integer, id::Integer)::Int
    coords = (_incircle_lift(pa), _incircle_lift(pb), _incircle_lift(pc), _incircle_lift(pd))
    return _orient_nd_sos_exact(coords, (Int(ia),Int(ib),Int(ic),Int(id)), 3; nf=2, known_zero=true)
end

"""
    incircle3_sos(a,b,c,p, ia,ib,ic,ip) -> Int

Exact in-circle sign for four coplanar 3-D `Float64` points.  The first three
points define the oriented plane circle; the result has the sign of their chosen
non-degenerate coordinate projection and is positive on the inside for a positive
projected orientation.  Exact cocircular ties use the same +ε SoS evaluator as
the other predicates.
"""
function incircle3_sos(pa,pb,pc,pd,
                       ia::Integer,ib::Integer,ic::Integer,id::Integer)::Int
    idx=_sos_indices((ia,ib,ic,id),"incircle3_sos")
    a=(_coordf(pa,1),_coordf(pa,2),_coordf(pa,3))
    b=(_coordf(pb,1),_coordf(pb,2),_coordf(pb,3))
    c=(_coordf(pc,1),_coordf(pc,2),_coordf(pc,3))
    d=(_coordf(pd,1),_coordf(pd,2),_coordf(pd,3))
    orient3(a,b,c,d)==0 ||
        throw(ArgumentError("incircle3_sos: a,b,c,d must be coplanar"))
    axes=orient2((a[1],a[2]),(b[1],b[2]),(c[1],c[2]))!=0 ? (1,2) :
         orient2((a[2],a[3]),(b[2],b[3]),(c[2],c[3]))!=0 ? (2,3) :
         orient2((a[3],a[1]),(b[3],b[1]),(c[3],c[1]))!=0 ? (3,1) :
         throw(ArgumentError("incircle3_sos: a,b,c are collinear"))
    R=Rational{BigInt}
    rel(q)=ntuple(k->R(q[k])-R(d[k]),3)
    ar=rel(a);br=rel(b);cr=rel(c)
    lift(q)=q[1]^2+q[2]^2+q[3]^2
    ax,ay=ar[axes[1]],ar[axes[2]];bx,by=br[axes[1]],br[axes[2]]
    cx,cy=cr[axes[1]],cr[axes[2]];al=lift(ar);bl=lift(br);cl=lift(cr)
    det=al*(bx*cy-cx*by)+bl*(cx*ay-ax*cy)+cl*(ax*by-bx*ay)
    det>0&&return 1;det<0&&return -1
    lifted=ntuple(4) do k
        q=(a,b,c,d)[k];_LiftPt((q[axes[1]],q[axes[2]]),q)
    end
    return _orient_nd_sos_exact(lifted,idx,3;nf=2,known_zero=true)
end

# insphere SoS = orientation SoS of the points lifted to (x,y,z,x²+y²+z²) in 4-D — the
# same paraboloid-lift construction as incircle, one dimension up. Correct-by-construction
# +ε for EVERY degenerate configuration (cospherical or coplanar).
@inline _insphere_lift(p) = (x = _x(p); y = _y(p); z = _z(p); _LiftPt((x, y, z), (x, y, z)))
function _insphere_sos_exact(pa, pb, pc, pd, pe,
                             ia::Integer, ib::Integer, ic::Integer, id::Integer, ie::Integer)::Int
    coords = (_insphere_lift(pa), _insphere_lift(pb), _insphere_lift(pc), _insphere_lift(pd), _insphere_lift(pe))
    return _orient_nd_sos_exact(coords, (Int(ia),Int(ib),Int(ic),Int(id),Int(ie)), 4; nf=3, known_zero=true)
end

# ════════════════════════════════════════════════════════════════════════════════
# Exact-coordinate predicates (Rational{BigInt}) — for the exact recovery kernel.
#
# The predicates above take Float64 (dyadic) coordinates and exploit dyadic
# representability. The exact kernel places Steiner points at rational positions that
# are NOT Float64-representable (e.g. a crease midpoint of two float vertices), so it
# needs predicates that consume exact `Rational{BigInt}` coordinates directly. These
# evaluate the SAME homogeneous-determinant forms as `test/core/oracles.jl` (so on dyadic
# input they agree with orient2/3/incircle/insphere_sos), and on a zero (degenerate)
# determinant fall through to the SHARED +ε SoS `_orient_nd_sos_exact` — identical tie-
# break scheme as the Float64 predicates, keeping the two kernels mutually consistent.
# Points are `NTuple`s of `Rational{BigInt}` (or anything the arithmetic promotes).
# ════════════════════════════════════════════════════════════════════════════════
const _RAT = Rational{BigInt}

# exact determinant by recursive Laplace expansion (n ≤ 5 here; O(n!) but exact).
function _rat_det(M::AbstractMatrix{_RAT})::_RAT
    n = size(M, 1)
    n == 1 && return M[1, 1]
    n == 2 && return M[1, 1]*M[2, 2] - M[1, 2]*M[2, 1]
    acc = zero(_RAT); sgn = one(_RAT)
    @inbounds for j in 1:n
        keep = [c for c in 1:n if c != j]
        acc += sgn * M[1, j] * _rat_det(@view M[2:n, keep]); sgn = -sgn
    end
    return acc
end

# Fraction-free (Bareiss) exact integer determinant — O(n³) with exact integer
# division (each cross-multiply is exactly divisible by the previous pivot), no gcd,
# no fraction growth. Much faster than rational Laplace for the kernel's n≤5 matrices.
function _bigint_det(A::Matrix{BigInt})::BigInt
    n = size(A, 1)
    n == 1 && return A[1, 1]
    prev = one(BigInt); sgn = 1
    @inbounds for k in 1:n-1
        if A[k, k] == 0
            piv = 0
            for i in k+1:n; A[i, k] != 0 && (piv = i; break); end
            piv == 0 && return zero(BigInt)                 # singular
            for j in 1:n; A[k, j], A[piv, j] = A[piv, j], A[k, j]; end
            sgn = -sgn
        end
        for i in k+1:n, j in k+1:n
            A[i, j] = (A[i, j]*A[k, k] - A[i, k]*A[k, j]) ÷ prev
        end
        prev = A[k, k]
    end
    return sgn * A[n, n]
end

# Exact SIGN of a rational determinant, fast: clear each row's denominators (scaling a
# row by its positive lcm-of-denominators multiplies det by a POSITIVE number, so the
# sign is preserved), then take the fraction-free integer determinant sign.
function _rat_det_sign(M::AbstractMatrix{_RAT})::Int
    n = size(M, 1)
    A = Matrix{BigInt}(undef, n, n)
    @inbounds for i in 1:n
        d = one(BigInt)
        for j in 1:n; d = lcm(d, denominator(M[i, j])); end
        for j in 1:n; A[i, j] = numerator(M[i, j]) * (d ÷ denominator(M[i, j])); end
    end
    s = _bigint_det(A)
    return s > 0 ? 1 : (s < 0 ? -1 : 0)
end

"""
    orient3_rat(a,b,c,d, ia,ib,ic,id) -> Int (±1)

Exact 3-D orientation sign on `Rational{BigInt}` points (never 0: degeneracies break
by the shared +ε SoS). Matches `orient3`/`orient3_sos` on dyadic input.
"""
function orient3_rat(a, b, c, d, ia::Integer, ib::Integer, ic::Integer, id::Integer)::Int
    idx=_sos_indices((ia,ib,ic,id),"orient3_rat")
    a=_ratpoint(a,3,"orient3_rat");b=_ratpoint(b,3,"orient3_rat")
    c=_ratpoint(c,3,"orient3_rat");d=_ratpoint(d,3,"orient3_rat")
    M = _RAT[a[1] a[2] a[3] one(_RAT); b[1] b[2] b[3] one(_RAT);
             c[1] c[2] c[3] one(_RAT); d[1] d[2] d[3] one(_RAT)]
    s = _rat_det_sign(M)
    s > 0 && return 1
    s < 0 && return -1
    return _orient_nd_sos_exact((a, b, c, d), idx, 3)
end

"""
    insphere_rat(a,b,c,d,e, ia,ib,ic,id,ie) -> Int (±1)

Exact in-sphere sign on `Rational{BigInt}` points: `>0` matches `insphere_sos` (for a
positively-oriented `a,b,c,d`, `e` strictly inside the circumsphere). Cospherical ties
break by the shared +ε SoS via the 4-D paraboloid lift.
"""
function insphere_rat(a, b, c, d, e, ia::Integer, ib::Integer, ic::Integer, id::Integer, ie::Integer)::Int
    idx=_sos_indices((ia,ib,ic,id,ie),"insphere_rat")
    a=_ratpoint(a,3,"insphere_rat");b=_ratpoint(b,3,"insphere_rat")
    c=_ratpoint(c,3,"insphere_rat");d=_ratpoint(d,3,"insphere_rat");e=_ratpoint(e,3,"insphere_rat")
    lift(p) = p[1]*p[1] + p[2]*p[2] + p[3]*p[3]
    M = _RAT[a[1] a[2] a[3] lift(a) one(_RAT); b[1] b[2] b[3] lift(b) one(_RAT);
             c[1] c[2] c[3] lift(c) one(_RAT); d[1] d[2] d[3] lift(d) one(_RAT);
             e[1] e[2] e[3] lift(e) one(_RAT)]
    s = _rat_det_sign(M)
    s > 0 && return 1
    s < 0 && return -1
    lp(p) = (p[1], p[2], p[3], lift(p))
    return _orient_nd_sos_exact((lp(a), lp(b), lp(c), lp(d), lp(e)),
                                idx, 4)
end

"""
    orient2_rat(a,b,c, ia,ib,ic) -> Int (±1)

Exact 2-D orientation sign on `Rational{BigInt}` points; degeneracies break by SoS.
"""
function orient2_rat(a, b, c, ia::Integer, ib::Integer, ic::Integer)::Int
    idx=_sos_indices((ia,ib,ic),"orient2_rat")
    a=_ratpoint(a,2,"orient2_rat");b=_ratpoint(b,2,"orient2_rat");c=_ratpoint(c,2,"orient2_rat")
    M = _RAT[a[1] a[2] one(_RAT); b[1] b[2] one(_RAT); c[1] c[2] one(_RAT)]
    s = _rat_det_sign(M)
    s > 0 && return 1
    s < 0 && return -1
    return _orient_nd_sos_exact((a, b, c), idx, 2)
end

"""
    incircle_rat(a,b,c,d, ia,ib,ic,id) -> Int (±1)

Exact in-circle sign on `Rational{BigInt}` 2-D points (paraboloid-lift SoS for ties).
"""
function incircle_rat(a, b, c, d, ia::Integer, ib::Integer, ic::Integer, id::Integer)::Int
    idx=_sos_indices((ia,ib,ic,id),"incircle_rat")
    a=_ratpoint(a,2,"incircle_rat");b=_ratpoint(b,2,"incircle_rat")
    c=_ratpoint(c,2,"incircle_rat");d=_ratpoint(d,2,"incircle_rat")
    lift(p) = p[1]*p[1] + p[2]*p[2]
    M = _RAT[a[1] a[2] lift(a) one(_RAT); b[1] b[2] lift(b) one(_RAT);
             c[1] c[2] lift(c) one(_RAT); d[1] d[2] lift(d) one(_RAT)]
    s = _rat_det_sign(M)
    s > 0 && return 1
    s < 0 && return -1
    lp(p) = (p[1], p[2], lift(p))
    return _orient_nd_sos_exact((lp(a), lp(b), lp(c), lp(d)),
                                idx, 3)
end


# ════════════════════════════════════════════════════════════════════════════════
# Exact diametral test — sign of (a-p)·(b-p) for 2-D Float64 points.
# Error-free transformations expand every difference and product into exact
# Float64 term pairs (Shewchuk 1997, TWO-DIFF / TWO-PRODUCT via fma); the sign of
# the resulting 16-term sum is read from a nonoverlapping expansion built by
# GROW-EXPANSION, whose most significant nonzero component carries the sign of
# the whole.  No heap allocation on this path; a Rational{BigInt} evaluation
# remains the fallback for non-finite intermediates (overflow).
# ════════════════════════════════════════════════════════════════════════════════
@inline function _two_sum(a::Float64,b::Float64)
    x=a+b; bvirt=x-a; avirt=x-bvirt
    return x,(a-avirt)+(b-bvirt)
end
@inline _two_diff(a::Float64,b::Float64)=_two_sum(a,-b)
@inline function _two_product(a::Float64,b::Float64)
    x=a*b
    return x,fma(a,b,-x)
end

# Up to 16 products feed the expansion; each GROW step adds one component.
const _DIAMETRAL_EXPANSION_CAPACITY=20
# Smallest product magnitude whose fma error term is still exactly
# representable: floatmin(Float64)·2^53.
const _DIAMETRAL_PRODUCT_FLOOR=ldexp(floatmin(Float64),53)
const _DIAMETRAL_SCRATCH=_ThreadSlots{Vector{Float64}}(
    ()->Vector{Float64}(undef,_DIAMETRAL_EXPANSION_CAPACITY))

@inline _diametral_scratch()=_thread_slot(_DIAMETRAL_SCRATCH)

# GROW-EXPANSION(h[1:n], b) in place; returns the new component count.
@inline function _grow_expansion!(h::Vector{Float64},n::Int,b::Float64)
    q=b
    @inbounds for i in 1:n
        q,h[i]=_two_sum(q,h[i])
    end
    @inbounds h[n+1]=q
    return n+1
end

function _diametral_sign_rational(pa,pb,p)::Int
    R=Rational{BigInt}
    ax=R(pa[1])-R(p[1]);ay=R(pa[2])-R(p[2])
    bx=R(pb[1])-R(p[1]);by=R(pb[2])-R(p[2])
    value=ax*bx+ay*by
    return value>0 ? 1 : (value<0 ? -1 : 0)
end

"""
    diametral_sign(a, b, p) -> Int

Exact sign of `(a-p)·(b-p)` for finite 2-D `Float64` points: `-1` when `p` lies
strictly inside the diametral disk of segment `(a,b)`, `0` exactly on its
circle, `+1` outside. Evaluated with error-free Float64 expansions (no heap
allocation) and an exact rational fallback for overflowing intermediates.
"""
function diametral_sign(pa,pb,p)::Int
    ax=Float64(pa[1]);ay=Float64(pa[2]);bx=Float64(pb[1]);by=Float64(pb[2])
    px=Float64(p[1]);py=Float64(p[2])
    (isfinite(ax)&&isfinite(ay)&&isfinite(bx)&&isfinite(by)&&isfinite(px)&&
     isfinite(py)) || throw(ArgumentError("diametral_sign: points must be finite"))
    dax,eax=_two_diff(ax,px);dbx,ebx=_two_diff(bx,px)
    day,eay=_two_diff(ay,py);dby,eby=_two_diff(by,py)
    (isfinite(dax)&&isfinite(dbx)&&isfinite(day)&&isfinite(dby)) ||
        return _diametral_sign_rational(pa,pb,p)
    h=_diametral_scratch();n=0
    factors=((dax,dbx),(dax,ebx),(eax,dbx),(eax,ebx),
             (day,dby),(day,eby),(eay,dby),(eay,eby))
    @inbounds for k in 1:8
        u,v=factors[k]
        (u==0||v==0) && continue
        hi,lo=_two_product(u,v)
        # TWO-PRODUCT is exact only without overflow and without underflow of
        # the error term: a product below 2^-969 (or one that vanished) may
        # have lost bits to the subnormal range, so the rational path decides.
        (isfinite(hi) && abs(hi)>=_DIAMETRAL_PRODUCT_FLOOR) ||
            return _diametral_sign_rational(pa,pb,p)
        n=_grow_expansion!(h,n,hi)
        lo==0 || (n=_grow_expansion!(h,n,lo))
    end
    @inbounds for i in n:-1:1
        component=h[i]
        isfinite(component) || return _diametral_sign_rational(pa,pb,p)
        component>0 && return 1
        component<0 && return -1
    end
    return 0
end

end # module Predicates
