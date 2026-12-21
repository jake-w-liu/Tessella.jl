"""
    Mesh2D

Planar meshing: incremental **Delaunay**
triangulation (Bowyer–Watson) with a symbolic point at infinity, **constrained
Delaunay** (CDT) for planar straight-line graphs, and **Ruppert** quality
refinement.

Everything rides on the exact predicates in [`Predicates`](@ref) — orientation
and in-circle tests are `*_sos` (Simulation of Simplicity), so the kernel never
sees a genuine tie and its topological decisions stay globally consistent. That
exactness makes the empty-circumcircle property hold *exactly* (the oracle the
tests check).

Robustness note: rather than a finite bounding super-triangle (which is *not*
robust — a point outside the evolving hull can be wrongly excluded from a
super-adjacent triangle's circumcircle, cracking the boundary), the convex hull
is closed by **ghost triangles** sharing a single vertex `GHOST` at infinity.
A ghost triangle's "in-circumcircle" test degenerates to an orientation test on
its real hull edge — the exact, correct behaviour in the limit. Ghost triangles
are stripped at export.

The working triangulation is index-compact: two flat `Int32` arrays (`tv`
vertices, `tn` neighbours, 3 per triangle) plus a free list, so insert/delete is
`O(1)` amortized. [`check_consistency`](@ref) validates the half-edge adjacency
after operations in the test suite.
"""
module Mesh2D

import ..Predicates
using ..Predicates: orient2, orient2_sos, incircle_sos, diametral_sign
using ..MeshTypes: Mesh, triangle_area
using ..GmshLibm: _gm87_sin, _gm87_cos, _gm87_atan2

export Triangulation, triangulate, delaunay2d, dedup_points
export check_consistency, is_delaunay, to_mesh, ntriangles_live, insert_point!
export insert_segment!, constrained_delaunay, classify_interior, is_constrained_delaunay
export refine!

const GHOST = Int32(0)   # the single vertex at infinity closing the convex hull

# ════════════════════════════════════════════════════════════════════════════════
# Working triangulation
# ════════════════════════════════════════════════════════════════════════════════

mutable struct _SlotHeap
    h::Vector{Int32}
    member::BitVector
end
_SlotHeap() = _SlotHeap(Int32[], falses(0))

"""
    Triangulation(xs, ys)

Owned working storage for planar Delaunay/CDT construction. `xs` and `ys` must
be finite `Vector{Float64}` values of equal length and are copied. The public
[`delaunay2d`](@ref) and [`constrained_delaunay`](@ref) drivers return initialized
instances; the two-vector constructor creates empty working topology.
"""
mutable struct Triangulation
    x::Vector{Float64}          # real point x, indices 1..nreal (GHOST=0 has no coords)
    y::Vector{Float64}
    tv::Vector{Int32}           # 3 per triangle: vertex ids
    tn::Vector{Int32}           # 3 per triangle: neighbour across edge opposite vertex k (0-slot = none)
    alive::Vector{Bool}
    freelist::Vector{Int32}
    nreal::Int
    last::Int32                 # walk hint
    vtri::Vector{Int32}         # per real vertex: one incident triangle (O(1) lookup hint)
    seg::Set{NTuple{2,Int32}}   # boundary constrained edges (toggle interior/exterior)
    internal::Set{NTuple{2,Int32}}  # embedded constrained edges (recovered, no toggle)
    # Refinement scan caches (order-preserving accelerators, see `refine!`):
    # the deterministic sorted constraint list, rebuilt only after the sets
    # change, and the lowest triangle slot that may have become bad since the
    # last quality scan (every slot below it was verified good and untouched).
    sorted_segs::Vector{NTuple{2,Int32}}
    sorted_segs_valid::Bool
    bad_scan_from::Int32
    # Slots that may hold a bad triangle (allocated or reclassified since they
    # were last verified good); every other slot is known good.
    bad_pending::_SlotHeap
    # Constraint-box index for `_check_constraint_intersections`: a uniform
    # cell -> constraint-key raster over the point domain. A true crossing or
    # overlap implies the two segments' padded Float64 boxes share a point,
    # so only constraints whose boxes overlap the proposed segment's box can
    # flag the exact predicates — box-disjoint constraints skip the scan
    # without changing which violation reports first (surviving candidates
    # are tested in `_sorted_segs` order). Built lazily on first use and
    # updated incrementally at the two constraint-mutation sites
    # (`_mark_constraint!`, `_split_subsegment!`).
    segidx_cells::Dict{NTuple{2,Int32},Vector{NTuple{2,Int32}}}
    segidx_box::Dict{NTuple{2,Int32},NTuple{4,Float64}}
    segidx_extra::Vector{NTuple{2,Int32}}    # non-finite / oversized boxes — always scanned
    segidx_origin::NTuple{2,Float64}
    segidx_inv::Float64                      # inverse cell size (0 = grid disabled)
    segidx_n::Int32                          # cells per axis
    segidx_valid::Bool

    function Triangulation(xs::Vector{Float64},ys::Vector{Float64})
        n=_validate_points(xs,ys,"Triangulation")
        new(copy(xs),copy(ys),Int32[],Int32[],Bool[],Int32[],n,Int32(0),
            zeros(Int32,n),Set{NTuple{2,Int32}}(),Set{NTuple{2,Int32}}(),
            NTuple{2,Int32}[],false,Int32(1),_SlotHeap(),
            Dict{NTuple{2,Int32},Vector{NTuple{2,Int32}}}(),
            Dict{NTuple{2,Int32},NTuple{4,Float64}}(),
            NTuple{2,Int32}[],(0.0,0.0),0.0,Int32(1),false)
    end
end

@inline _constrained_edge(T::Triangulation, key) = key in T.seg || key in T.internal

# Min-heap of distinct triangle slots (the refinement scan's pending set).
function _slotheap_push!(H::_SlotHeap, t::Integer)
    t = Int32(t)
    m = H.member
    if length(m) < t
        old = length(m); resize!(m, max(Int(t), 2old)); fill!(view(m, old+1:length(m)), false)
    end
    @inbounds m[t] && return nothing
    @inbounds m[t] = true
    h = H.h; push!(h, t); i = length(h)
    @inbounds while i > 1
        p = i >> 1
        h[p] <= t && break
        h[i] = h[p]; i = p
    end
    @inbounds h[i] = t
    return nothing
end
function _slotheap_popmin!(H::_SlotHeap)
    h = H.h
    @inbounds top = h[1]; H.member[top] = false
    @inbounds last = pop!(h)
    n = length(h)
    if n > 0
        i = 1
        @inbounds while true
            c = 2i
            c > n && break
            (c < n && h[c+1] < h[c]) && (c += 1)
            h[c] >= last && break
            h[i] = h[c]; i = c
        end
        @inbounds h[i] = last
    end
    return top
end
function _slotheap_empty!(H::_SlotHeap)
    @inbounds for t in H.h; H.member[t] = false; end
    empty!(H.h)
    return nothing
end

@inline _pt(T::Triangulation, i::Integer) = @inbounds (T.x[i], T.y[i])
@inline _vert(T::Triangulation, t::Integer, k::Integer) = @inbounds T.tv[3*(t-1)+k]
@inline _setv!(T::Triangulation, t::Integer, k::Integer, val) = @inbounds (T.tv[3*(t-1)+k] = Int32(val))
@inline _nbr(T::Triangulation, t::Integer, k::Integer) = @inbounds T.tn[3*(t-1)+k]
@inline _setn!(T::Triangulation, t::Integer, k::Integer, val) = @inbounds (T.tn[3*(t-1)+k] = Int32(val))
@inline _is_ghost_v(v) = v == GHOST

@inline function _ghost_slot(T::Triangulation, t::Integer)
    base = 3*(t-1)
    @inbounds (T.tv[base+1]==GHOST) && return 1
    @inbounds (T.tv[base+2]==GHOST) && return 2
    @inbounds (T.tv[base+3]==GHOST) && return 3
    return 0
end
@inline _is_ghost_tri(T::Triangulation, t::Integer) = _ghost_slot(T, t) != 0

"""Return the number of live real and ghost triangles in working storage."""
function ntriangles_live(T::Triangulation)
    _assert_structure(T,"ntriangles_live")
    return count(T.alive)
end

@inline function _newtri!(T::Triangulation, a, b, c)
    if !isempty(T.freelist)
        t = pop!(T.freelist); base = 3*(t-1)
        @inbounds T.tv[base+1]=a; T.tv[base+2]=b; T.tv[base+3]=c
        @inbounds T.tn[base+1]=0; T.tn[base+2]=0; T.tn[base+3]=0
        @inbounds T.alive[t]=true
        _touch_vtri!(T, Int32(t), a, b, c)
        t<T.bad_scan_from && (T.bad_scan_from=Int32(t))
        _slotheap_push!(T.bad_pending, t)
        return Int32(t)
    else
        length(T.alive)<typemax(Int32) ||
            throw(ArgumentError("Mesh2D: triangle storage exceeds the Int32 indexing limit"))
        push!(T.tv, Int32(a), Int32(b), Int32(c))
        push!(T.tn, Int32(0), Int32(0), Int32(0))
        push!(T.alive, true)
        t = Int32(length(T.alive))
        _touch_vtri!(T, t, a, b, c)
        t<T.bad_scan_from && (T.bad_scan_from=t)
        _slotheap_push!(T.bad_pending, t)
        return t
    end
end

# record `t` as an incident triangle for each of its real vertices (lookup hint)
@inline function _touch_vtri!(T::Triangulation, t::Int32, a, b, c)
    @inbounds begin
        (1 <= a <= T.nreal) && (T.vtri[a] = t)
        (1 <= b <= T.nreal) && (T.vtri[b] = t)
        (1 <= c <= T.nreal) && (T.vtri[c] = t)
    end
    return nothing
end

@inline function _killtri!(T::Triangulation, t)
    @inbounds T.alive[t] = false
    push!(T.freelist, Int32(t))
    return nothing
end

@inline function _nslot(T::Triangulation, t, s)
    base = 3*(t-1)
    @inbounds (T.tn[base+1]==s) && return 1
    @inbounds (T.tn[base+2]==s) && return 2
    @inbounds (T.tn[base+3]==s) && return 3
    return 0
end

# the two vertices of the edge opposite local vertex k, in the triangle's stored order
@inline function _edge(T::Triangulation, t, k)
    base = 3*(t-1)
    if k == 1
        @inbounds return (T.tv[base+2], T.tv[base+3])
    elseif k == 2
        @inbounds return (T.tv[base+3], T.tv[base+1])
    else
        @inbounds return (T.tv[base+1], T.tv[base+2])
    end
end

@inline function _nslot_by_edge(T::Triangulation, t, u, v)
    @inbounds for k in 1:3
        a, b = _edge(T, t, k)
        ((a==u && b==v) || (a==v && b==u)) && return k
    end
    return 0
end

@inline function _link_spoke!(T, spoke, w::Int32, t::Int32, slot::Int)
    if haskey(spoke, w)
        (t2, slot2) = spoke[w]
        _setn!(T, t, slot, t2)
        _setn!(T, t2, Int(slot2), t)
        delete!(spoke, w)
    else
        spoke[w] = (t, Int32(slot))
    end
end

# ════════════════════════════════════════════════════════════════════════════════
# In-circle (ghost-aware) — the heart of robustness
# ════════════════════════════════════════════════════════════════════════════════

# Is real point `vid` inside triangle `t`'s circumdisk?  Real triangle → exact
# incircle_sos. Ghost triangle [.,.,GHOST] → its real hull edge (u,v) is stored so
# the solid is to the RIGHT of u→v; the ghost's circumdisk is the OUTER half-plane
# (left of u→v). The test is *collinear-aware* and uses exact `orient2` (not SoS):
# strictly outside ⇒ in; strictly inside ⇒ out; exactly on the edge's line ⇒ in
# only if `vid` lies strictly *between* u and v. This is what prevents flat
# (zero-area) triangles on collinear convex-hull edges while keeping `locate` and
# the cavity test mutually consistent (see the analysis in the module docs/tests).
@inline function _in_circumcircle(T::Triangulation, t, vid)
    gs = _ghost_slot(T, t)
    if gs == 0
        a = _vert(T,t,1); b = _vert(T,t,2); c = _vert(T,t,3)
        return incircle_sos(_pt(T,a),_pt(T,b),_pt(T,c),_pt(T,vid), a,b,c,Int32(vid)) > 0
    else
        u, v = _edge(T, t, gs)
        pu = _pt(T,u); pv = _pt(T,v); pp = _pt(T,vid)
        o = orient2(pu, pv, pp)
        o > 0 && return true
        o < 0 && return false
        return _strictly_between(pu, pv, pp)   # collinear ⇒ only mid-segment points
    end
end

function _strictly_between(u, v, p)
    # The caller has already certified exact collinearity.  Comparing along any
    # coordinate on which the endpoints differ is exact for Float64 and avoids
    # overflowing the dot-product form on opposite-sign extreme coordinates.
    u[1]!=v[1] && return min(u[1],v[1])<p[1]<max(u[1],v[1])
    u[2]!=v[2] && return min(u[2],v[2])<p[2]<max(u[2],v[2])
    return false
end

# ════════════════════════════════════════════════════════════════════════════════
# Construction & initialization
# ════════════════════════════════════════════════════════════════════════════════

function _validate_points(xs::Vector{Float64}, ys::Vector{Float64}, caller::AbstractString)
    n = length(xs)
    length(ys) == n ||
        throw(ArgumentError("$caller: xs and ys must have the same length (got $n and $(length(ys)))"))
    n <= typemax(Int32) ||
        throw(ArgumentError("$caller: $n points exceed the Int32 indexing limit"))
    @inbounds for i in 1:n
        (isfinite(xs[i]) && isfinite(ys[i])) ||
            throw(ArgumentError("$caller: point $i has non-finite coordinates ($(xs[i]), $(ys[i]))"))
    end
    return n
end

function _structure_error(T::Triangulation)
    n=T.nreal
    n>=0 || return "nreal is negative ($n)"
    n<=typemax(Int32) || return "nreal exceeds the Int32 indexing limit ($n)"
    length(T.x)==n || return "x length $(length(T.x)) does not match nreal=$n"
    length(T.y)==n || return "y length $(length(T.y)) does not match nreal=$n"
    length(T.vtri)==n || return "vtri length $(length(T.vtri)) does not match nreal=$n"
    @inbounds for i in 1:n
        (isfinite(T.x[i])&&isfinite(T.y[i])) ||
            return "point $i has non-finite coordinates ($(T.x[i]), $(T.y[i]))"
    end

    nslots=length(T.alive)
    nslots<=typemax(Int32) ||
        return "triangle storage exceeds the Int32 indexing limit ($nslots slots)"
    nslots<=typemax(Int)÷3 || return "triangle storage size overflows the platform Int limit"
    expected=3*nslots
    length(T.tv)==expected ||
        return "tv length $(length(T.tv)) does not equal 3 × triangle slots ($expected)"
    length(T.tn)==expected ||
        return "tn length $(length(T.tn)) does not equal 3 × triangle slots ($expected)"
    length(T.freelist)<=nslots || return "freelist is longer than triangle storage"

    free=falses(nslots)
    @inbounds for (position,raw) in pairs(T.freelist)
        id=Int(raw)
        1<=id<=nslots || return "freelist entry $position references slot $raw outside 1:$nslots"
        free[id] && return "freelist contains duplicate triangle slot $id"
        T.alive[id] && return "freelist references live triangle $id"
        free[id]=true
    end
    @inbounds for t in 1:nslots
        if !T.alive[t]
            free[t] || return "dead triangle $t is missing from the freelist"
            continue
        end
        base=3*(t-1)
        a=T.tv[base+1];b=T.tv[base+2];c=T.tv[base+3]
        (0<=a<=n && 0<=b<=n && 0<=c<=n) ||
            return "triangle $t has a vertex outside 0:$n ($a,$b,$c)"
        (a!=b && b!=c && a!=c) || return "triangle $t repeats a vertex ($a,$b,$c)"
        ghosts=(a==GHOST)+(b==GHOST)+(c==GHOST)
        ghosts<=1 || return "triangle $t has $ghosts ghost vertices"
        for k in 1:3
            raw=T.tn[base+k];neighbor=Int(raw)
            1<=neighbor<=nslots ||
                return "triangle $t neighbour slot $k references $raw outside 1:$nslots"
            neighbor!=t || return "triangle $t is its own neighbour in slot $k"
            T.alive[neighbor] || return "triangle $t references dead neighbour $neighbor"
        end
    end

    @inbounds for (vertex,raw) in pairs(T.vtri)
        id=Int(raw)
        0<=id<=nslots || return "vtri entry $vertex references slot $raw outside 0:$nslots"
    end
    last=Int(T.last)
    0<=last<=nslots || return "last references triangle $(T.last) outside 0:$nslots"
    if last==0
        any(T.alive) && return "last is zero despite live triangle storage"
    else
        T.alive[last] || return "last references dead triangle $last"
    end
    for (kind,constraints) in (("boundary",T.seg),("internal",T.internal))
        for (a,b) in constraints
            (1<=a<b<=n) || return "$kind constraint ($a,$b) is not a canonical edge in 1:$n"
        end
    end
    for edge in T.seg
        edge in T.internal && return "constraint $edge is both boundary and internal"
    end
    return nothing
end

function _assert_structure(T::Triangulation,caller::AbstractString)
    problem=_structure_error(T)
    problem===nothing || throw(ArgumentError(
        "$caller: invalid mutable triangulation state — $problem"))
    return nothing
end

function _assert_consistent(T::Triangulation,caller::AbstractString)
    ok,message=check_consistency(T)
    ok || throw(ArgumentError("$caller: invalid mutable triangulation state — $message"))
    return nothing
end

function _assert_operable(T::Triangulation,caller::AbstractString)
    _assert_consistent(T,caller)
    for (kind,constraints) in (("boundary",T.seg),("internal",T.internal))
        for (a,b) in constraints
            (@inbounds T.vtri[a]!=0&&T.vtri[b]!=0) || throw(ArgumentError(
                "$caller: $kind constraint ($a,$b) has an uninserted endpoint"))
            present=try
                _edge_between(T,a,b)[1]!=0
            catch err
                err isa InterruptException && rethrow()
                err isa ErrorException || rethrow()
                false
            end
            present || throw(ArgumentError(
                "$caller: $kind constraint ($a,$b) is absent from the triangulation"))
        end
    end
    return nothing
end

function _seed64(seed::Integer, caller::AbstractString)
    seed isa Bool && throw(ArgumentError("$caller: rng_seed must not be Bool"))
    0 <= seed <= typemax(UInt64) ||
        throw(ArgumentError("$caller: rng_seed must be in 0:$(typemax(UInt64)) (got $seed)"))
    return UInt64(seed)
end

# Build the seed: first non-collinear triple → 1 real triangle ringed by 3 ghosts.
# Returns the set of the (up to 3) real vertices already placed, or an empty set
# if all points are collinear (no triangle possible).
function _init_triangulation!(T::Triangulation)
    n = T.nreal
    n < 3 && return Int32[]
    a = Int32(1)
    b = Int32(0)
    @inbounds for i in 2:n
        if (T.x[i], T.y[i]) != (T.x[a], T.y[a]); b = Int32(i); break; end
    end
    b == 0 && return Int32[]
    c = Int32(0)
    @inbounds for i in 2:n
        (i == b) && continue
        if orient2(_pt(T,a), _pt(T,b), _pt(T,i)) != 0; c = Int32(i); break; end
    end
    c == 0 && return Int32[]
    # orient CCW
    if orient2(_pt(T,a), _pt(T,b), _pt(T,c)) < 0
        b, c = c, b
    end
    Rt = _newtri!(T, a, b, c)                     # [a,b,c] CCW
    # ghosts across each hull edge, stored reversed so solid is right of the edge
    Ga = _newtri!(T, c, b, GHOST)                 # across edge opp a (b,c) → reversed (c,b)
    Gb = _newtri!(T, a, c, GHOST)                 # across edge opp b (c,a) → reversed (a,c)
    Gc = _newtri!(T, b, a, GHOST)                 # across edge opp c (a,b) → reversed (b,a)
    _setn!(T, Rt, 1, Ga); _setn!(T, Ga, 3, Rt)
    _setn!(T, Rt, 2, Gb); _setn!(T, Gb, 3, Rt)
    _setn!(T, Rt, 3, Gc); _setn!(T, Gc, 3, Rt)
    # link the three ghosts into a ring by their shared REAL hull vertex
    spoke = Dict{Int32, Tuple{Int32,Int32}}()
    # Ga=[c,b,GHOST]: slot1 (opp c)=edge(b,GHOST) shares vertex b; slot2 (opp b)=edge(GHOST,c) shares c
    _link_spoke!(T, spoke, b, Ga, 1); _link_spoke!(T, spoke, c, Ga, 2)
    # Gb=[a,c,GHOST]: slot1 (opp a)=edge(c,GHOST) shares c; slot2 (opp c)=edge(GHOST,a) shares a
    _link_spoke!(T, spoke, c, Gb, 1); _link_spoke!(T, spoke, a, Gb, 2)
    # Gc=[b,a,GHOST]: slot1 (opp b)=edge(a,GHOST) shares a; slot2 (opp a)=edge(GHOST,b) shares b
    _link_spoke!(T, spoke, a, Gc, 1); _link_spoke!(T, spoke, b, Gc, 2)
    isempty(spoke) || error("Mesh2D._init: ghost ring did not close")
    T.last = Rt
    return Int32[a, b, c]
end

# ════════════════════════════════════════════════════════════════════════════════
# Point location (Lawson walk, ghost-aware)
# ════════════════════════════════════════════════════════════════════════════════

# Exact SoS orientation with an O(1) collinear tie-break. `orient2_sos` resolves
# an exact collinearity through `_orient_nd_sos_exact`'s BigInt cofactor
# enumeration; sampled constraint wires hand the locate walk long runs of
# exactly collinear vertices, so that enumeration dominates dense PSLGs. For
# three distinct-coordinate collinear arguments the canonical evaluator's first
# nonzero cofactor is always the lowest-index argument's y-column (ε-exponent 1)
# or x-column (exponent 2) entry, whose complement minors are the other two
# arguments' x- resp. y-difference taken in argument order — so the sign is
# decided by an exact coordinate comparison, with no arithmetic at all.
# Verified exhaustively against the canonical evaluator (all index orders,
# axis-aligned/subnormal/extreme/coincident coordinates); coincident-coordinate
# inputs, the only case whose leading cofactor sits deeper, still take the
# canonical path so the returned sign is identical for every input.
@inline function _orient2_sos(pa, pb, pc, ia, ib, ic)
    (ia != ib && ib != ic && ia != ic) || return orient2_sos(pa, pb, pc, ia, ib, ic)
    s = orient2(pa, pb, pc)
    s != 0 && return s
    x1, y1 = pa; x2, y2 = pb; x3, y3 = pc
    if ia < ib && ia < ic          # r*=arg 1 (odd pos): -sign(x2-x3), +sign(y2-y3)
        x2 != x3 && return x2 > x3 ? -1 : 1
        y2 != y3 && return y2 > y3 ? 1 : -1
    elseif ib < ic                 # r*=arg 2 (even pos): +sign(x1-x3), -sign(y1-y3)
        x1 != x3 && return x1 > x3 ? 1 : -1
        y1 != y3 && return y1 > y3 ? -1 : 1
    else                           # r*=arg 3 (odd pos): -sign(x1-x2), +sign(y1-y2)
        x1 != x2 && return x1 > x2 ? -1 : 1
        y1 != y2 && return y1 > y2 ? 1 : -1
    end
    return orient2_sos(pa, pb, pc, ia, ib, ic)
end

# Remembering *stochastic* walk (Devillers–Pion–Teillaud): at each triangle test
# the three edges starting from a pseudo-random offset and cross the first edge
# `p` is outside of, never immediately back to `prev`. Randomizing the edge order
# breaks the cycles a purely deterministic visibility walk can fall into, giving
# guaranteed termination on a Delaunay triangulation. The offset stream is keyed
# on `vid`, so the walk (hence the whole triangulation) stays reproducible.
function locate(T::Triangulation, px, py, vid; start::Integer=T.last)
    t = start
    (t == 0 || !T.alive[t]) && (t = _first_alive(T))
    # step onto a real triangle to start (the real neighbour is opposite GHOST,
    # whose slot varies — insertion-created ghosts don't keep GHOST in slot 3)
    let gs = _ghost_slot(T, t)
        gs != 0 && (t = _nbr(T, t, gs))
    end
    prev = Int32(0)
    rs = UInt64(vid) * 0x9E3779B97F4A7C15 + 0xD1B54A32D192ED03
    guard = 0; maxsteps = 12 * length(T.alive) + 64
    @inbounds while true
        guard += 1
        guard > maxsteps && error("Mesh2D.locate: walk did not terminate")
        rs ⊻= rs << 13; rs ⊻= rs >> 7; rs ⊻= rs << 17
        r = Int(rs % UInt64(3))
        moved = false
        for i in 0:2
            k = (r + i) % 3 + 1
            nb = _nbr(T, t, k)
            (nb == prev || nb == 0) && continue
            if _is_ghost_tri(T, nb)
                # cross into the ghost only if it genuinely contains p (collinear-
                # aware); otherwise this hull edge is not the way out.
                _in_circumcircle(T, nb, vid) && return nb
                continue
            end
            a, b = _edge(T, t, k)
            # p strictly right of CCW edge a→b ⇒ outside t across edge k
            if _orient2_sos((T.x[a],T.y[a]),(T.x[b],T.y[b]),(px,py), a, b, Int32(vid)) < 0
                prev = Int32(t); t = nb; moved = true; break
            end
        end
        moved || return t
    end
end

# Walk start from a nearby inserted vertex `hint` (the driver loops keep a bucket
# grid of inserted vertices).  For a point strictly inside the current hull the
# SoS walk result is the unique containing triangle whatever the start, so the
# triangulation is unchanged.  Any other point (outside the hull, or on an edge
# line of the found triangle, where ghost and SoS decisions are path dependent)
# repeats the default walk from `T.last`, keeping the result (and the storage
# order of every later triangle) identical.
function _locate_hinted(T::Triangulation, px, py, vid, hint::Integer)
    s = @inbounds T.vtri[hint]
    (s != 0 && s <= length(T.alive) && T.alive[s] && _vslot(T, s, hint) != 0) ||
        return locate(T, px, py, vid)
    t = locate(T, px, py, vid; start=s)
    _is_ghost_tri(T, t) && return locate(T, px, py, vid)
    # Only a point STRICTLY inside a real triangle is certainly strictly inside
    # the hull; a point on an edge line takes the default walk.
    @inbounds for k in 1:3
        a, b = _edge(T, t, k)
        orient2(_pt(T, a), _pt(T, b), (px, py)) == 0 && return locate(T, px, py, vid)
    end
    return t
end

# Uniform bucket grid remembering the last inserted vertex per cell.
struct _StartGrid
    x0::Float64; y0::Float64; inv::Float64; g::Int
    cell::Vector{Int32}
end
function _StartGrid(xs::Vector{Float64}, ys::Vector{Float64})
    n = length(xs)
    n == 0 && return _StartGrid(0.0, 0.0, 0.0, 1, zeros(Int32, 1))
    x0, x1 = extrema(xs); y0, y1 = extrema(ys)
    span = max(x1 - x0, y1 - y0)
    g = clamp(ceil(Int, sqrt(n / 2)), 1, 4096)
    inv = (isfinite(span) && span > 0) ? g / span : 0.0
    isfinite(inv) || (inv = 0.0)
    inv == 0.0 && (g = 1)
    return _StartGrid(x0, y0, inv, g, zeros(Int32, g * g))
end
@inline function _gridcell(G::_StartGrid, x::Float64, y::Float64)
    G.g == 1 && return 0, 0
    i = (x - G.x0) * G.inv; j = (y - G.y0) * G.inv
    ci = isfinite(i) ? clamp(unsafe_trunc(Int, min(max(i, 0.0), Float64(G.g - 1))), 0, G.g - 1) : 0
    cj = isfinite(j) ? clamp(unsafe_trunc(Int, min(max(j, 0.0), Float64(G.g - 1))), 0, G.g - 1) : 0
    return ci, cj
end
@inline function _grid_insert!(G::_StartGrid, x::Float64, y::Float64, v::Int32)
    ci, cj = _gridcell(G, x, y)
    @inbounds G.cell[cj * G.g + ci + 1] = v
    return nothing
end
# A recently inserted vertex near (x,y), or 0 (searches up to three rings).
function _grid_hint(G::_StartGrid, x::Float64, y::Float64)
    ci, cj = _gridcell(G, x, y); g = G.g
    @inbounds for r in 0:3
        for dj in -r:r, di in -r:r
            (abs(di) == r || abs(dj) == r) || continue
            i = ci + di; j = cj + dj
            (0 <= i < g && 0 <= j < g) || continue
            v = G.cell[j * g + i + 1]
            v != 0 && return v
        end
    end
    return Int32(0)
end

function _first_alive(T::Triangulation)
    @inbounds for t in eachindex(T.alive)
        T.alive[t] && return Int32(t)
    end
    error("Mesh2D: no live triangles")
end

# ════════════════════════════════════════════════════════════════════════════════
# Bowyer–Watson insertion
# ════════════════════════════════════════════════════════════════════════════════

"""
    insert_point!(T, vid; constrained=false)

Insert a not-yet-placed coordinate already stored at vertex index `vid` into an
initialized working triangulation. Ordinary callers should use [`delaunay2d`](@ref);
this low-level form exists for kernels that preallocate coordinates. Existing
boundary/internal constraints are preserved even when `constrained=false`.
"""
function insert_point!(T::Triangulation,vid::Integer;constrained::Bool=false)
    _assert_operable(T,"insert_point!")
    preserve=constrained||!isempty(T.seg)||!isempty(T.internal)
    _insert_point!(T,vid;constrained=preserve)
    _assert_operable(T,"insert_point! result")
    return nothing
end

function _insert_point!(T::Triangulation,vid::Integer;constrained::Bool=false,
                        newtris::Union{Nothing,Vector{Int32}}=nothing,workspace=nothing,
                        hint::Integer=0)
    vid isa Bool && throw(ArgumentError("insert_point!: vertex index must not be Bool"))
    1 <= vid <= T.nreal ||
        throw(ArgumentError("insert_point!: vertex $vid is outside 1:$(T.nreal)"))
    @inbounds T.vtri[vid] == 0 ||
        throw(ArgumentError("insert_point!: vertex $vid is already present in the triangulation"))
    any(T.alive) || throw(ArgumentError(
        "insert_point!: triangulation has no initialized non-collinear seed; use delaunay2d"))
    vid = Int32(vid)
    px, py = _pt(T, vid)
    t0 = hint == 0 ? locate(T, px, py, vid) : _locate_hinted(T, px, py, vid, hint)
    cavity, boundary = _delaunay_cavity(T, t0, vid, constrained;workspace)
    for t in cavity; _killtri!(T, t); end
    _retriangulate_cavity!(T, boundary, Int32(vid), newtris;workspace)
    return nothing
end

# Delaunay insertion cavity rooted at `t0`: every neighbour whose
# circumcircle contains `vid` is absorbed; constrained edges are never
# crossed when `constrained` (CDT-preserving). Returns `(cavity, boundary)`
# where `boundary` lists the shell edges `(a, b, outside_neighbour)` — the
# same structure upstream's `recurFindCavity` produces for `insertVertexB`.
function _delaunay_cavity(T::Triangulation, t0, vid, constrained::Bool;
                          circle_test=_in_circumcircle,workspace=nothing)
    if workspace===nothing
        cavity=Int32[t0]
        incav=Set{Int32}()
        boundary=Tuple{Int32,Int32,Int32}[]
        stack=Int32[t0]
    else
        cavity=empty!(workspace.cavity);push!(cavity,t0)
        incav=empty!(workspace.incav)
        boundary=empty!(workspace.boundary)
        stack=empty!(workspace.stack);push!(stack,t0)
    end
    push!(incav,t0)
    @inbounds while !isempty(stack)
        t = pop!(stack)
        for k in 1:3
            nb = _nbr(T, t, k)
            (nb != 0 && (nb in incav)) && continue
            a, b = _edge(T, t, k)
            # a constrained edge is never crossed by the growing cavity (CDT-preserving)
            blocked = constrained && _constrained_edge(T, _skey(a, b))
            inside = !blocked && nb != 0 && circle_test(T, nb, vid)
            if inside
                push!(incav, nb); push!(cavity, nb); push!(stack, nb)
            else
                push!(boundary, (a, b, nb))
            end
        end
    end
    return cavity, boundary
end

function _retriangulate_cavity!(T::Triangulation, boundary, vid::Int32,
                                newtris::Union{Nothing,Vector{Int32}}=nothing;workspace=nothing)
    spoke=workspace===nothing ? Dict{Int32,Tuple{Int32,Int32}}() : empty!(workspace.spoke)
    anytri = Int32(0)
    for (a, b, nb) in boundary
        t = _newtri!(T, a, b, vid)               # [a, b, vid]; a or b may be GHOST
        anytri = t
        newtris !== nothing && push!(newtris, t)
        _setn!(T, t, 3, nb)                       # slot3 (opp vid) = edge (a,b) → nb
        if nb != 0
            j = _nslot_by_edge(T, nb, a, b)
            j != 0 && _setn!(T, nb, j, t)
        end
        _link_spoke!(T, spoke, a, t, 2)           # slot2 (opp b) = edge (vid,a), spoke at a
        _link_spoke!(T, spoke, b, t, 1)           # slot1 (opp a) = edge (b,vid), spoke at b
    end
    isempty(spoke) || error("Mesh2D: cavity boundary not a simple polygon (unmatched spoke)")
    anytri != 0 && (T.last = anytri)
    return nothing
end

# ════════════════════════════════════════════════════════════════════════════════
# Edge flip (foundation of constrained insertion & Lawson legalization)
# ════════════════════════════════════════════════════════════════════════════════

# Flip the edge opposite local vertex `k` in triangle `t` (shared with its
# neighbour). The two triangles t=[p,q,r] (apex p) and t2 (apex s) forming the
# quad p→q→s→r are replaced in place by [p,q,s] and [p,s,r] (the other diagonal
# p–s). All four outer neighbours and both apex spokes are relinked. Returns the
# two new triangle ids. Neither triangle may be a ghost, and the quad must be
# strictly convex (checked by callers via orient2).
function _flip!(T::Triangulation, t::Integer, k::Integer)
    p = _vert(T, t, k)
    q, r = _edge(T, t, k)                     # CCW edge q→r, p to its left
    t2 = _nbr(T, t, k)
    j = _nslot(T, t2, t)
    s = _vert(T, t2, j)                       # apex of t2
    # outer neighbours by undirected edge
    Npq = _nbr(T, t, _nslot_by_edge(T, t, p, q))
    Nrp = _nbr(T, t, _nslot_by_edge(T, t, r, p))
    Nqs = _nbr(T, t2, _nslot_by_edge(T, t2, q, s))
    Nsr = _nbr(T, t2, _nslot_by_edge(T, t2, s, r))
    # rebuild in place: A reuses t = [p,q,s]; B reuses t2 = [p,s,r]
    A = Int32(t); B = Int32(t2)
    _setv!(T, A, 1, p); _setv!(T, A, 2, q); _setv!(T, A, 3, s)
    _setv!(T, B, 1, p); _setv!(T, B, 2, s); _setv!(T, B, 3, r)
    # A neighbours: opp p(slot1)=(q,s)→Nqs; opp q(slot2)=(s,p)→B; opp s(slot3)=(p,q)→Npq
    _setn!(T, A, 1, Nqs); _setn!(T, A, 2, B); _setn!(T, A, 3, Npq)
    # B neighbours: opp p(slot1)=(s,r)→Nsr; opp s(slot2)=(r,p)→Nrp; opp r(slot3)=(p,s)→A
    _setn!(T, B, 1, Nsr); _setn!(T, B, 2, Nrp); _setn!(T, B, 3, A)
    # relink outer neighbours' back-pointers (match by undirected edge)
    _relink!(T, Npq, A, p, q)
    _relink!(T, Nqs, A, q, s)
    _relink!(T, Nsr, B, s, r)
    _relink!(T, Nrp, B, r, p)
    _touch_vtri!(T, A, p, q, s); _touch_vtri!(T, B, p, s, r)
    T.last = A
    return A, B
end

@inline function _relink!(T::Triangulation, nb, newt, u, w)
    nb == 0 && return
    slot = _nslot_by_edge(T, nb, u, w)
    slot != 0 && _setn!(T, nb, slot, newt)
    return
end

# ════════════════════════════════════════════════════════════════════════════════
# Constrained Delaunay: segment insertion (flip-based, Sloan/Anglada)
# ════════════════════════════════════════════════════════════════════════════════

@inline _skey(a, b) = a < b ? (Int32(a), Int32(b)) : (Int32(b), Int32(a))
@inline _vslot(T::Triangulation, t, v) =
    (@inbounds T.tv[3*(t-1)+1]==v) ? 1 : ((@inbounds T.tv[3*(t-1)+2]==v) ? 2 :
     ((@inbounds T.tv[3*(t-1)+3]==v) ? 3 : 0))

# a live real triangle incident to real vertex vi (hint, with scan fallback)
function _find_incident(T::Triangulation, vi::Integer)
    h = @inbounds T.vtri[vi]
    (h != 0 && T.alive[h] && _vslot(T, h, vi) != 0) && return Int32(h)
    @inbounds for t in eachindex(T.alive)
        (T.alive[t] && _vslot(T, t, vi) != 0) && (T.vtri[vi] = Int32(t); return Int32(t))
    end
    error("Mesh2D: vertex $vi not incident to any live triangle")
end

# rotate CCW around vi: from triangle t (vi at slot s), the next incident triangle
# is across the edge (vi, w) where w is the CCW-previous vertex — that edge is
# opposite the CCW-next vertex u (slot s%3+1).
@inline function _rotate_ccw(T::Triangulation, t, s)
    return _nbr(T, t, s % 3 + 1)
end

"""Is `(vi,vj)` already an edge of the triangulation? Return `(t, k)` or `(0,0)`."""
function _edge_between(T::Triangulation, vi::Integer, vj::Integer)
    t0 = _find_incident(T, vi); t = t0
    while true
        s = _vslot(T, t, vi)
        u = _vert(T, t, s % 3 + 1)          # CCW-next
        if u == vj
            k = _nslot_by_edge(T, t, vi, vj)
            return (Int32(t), Int32(k))
        end
        nt = _rotate_ccw(T, t, s)
        (nt == 0 || nt == t0) && break
        t = nt
    end
    return (Int32(0), Int32(0))
end

# proper crossing of open segments (e1,e2) and (vi,vj); shared endpoints ⇒ false
function _crosses_segment(T::Triangulation, e1, e2, vi, vj)
    (e1==vi||e1==vj||e2==vi||e2==vj) && return false
    o1 = orient2(_pt(T,vi),_pt(T,vj),_pt(T,e1))
    o2 = orient2(_pt(T,vi),_pt(T,vj),_pt(T,e2))
    o3 = orient2(_pt(T,e1),_pt(T,e2),_pt(T,vi))
    o4 = orient2(_pt(T,e1),_pt(T,e2),_pt(T,vj))
    return (o1>0) != (o2>0) && (o3>0) != (o4>0) && o1!=0 && o2!=0 && o3!=0 && o4!=0
end

function _overlaps_segment(T::Triangulation,e1,e2,vi,vj)
    pvi=_pt(T,vi);pvj=_pt(T,vj);pe1=_pt(T,e1);pe2=_pt(T,e2)
    orient2(pvi,pvj,pe1)==0 || return false
    orient2(pvi,pvj,pe2)==0 || return false
    return _strictly_between(pvi,pvj,pe1) || _strictly_between(pvi,pvj,pe2) ||
           _strictly_between(pe1,pe2,pvi) || _strictly_between(pe1,pe2,pvj)
end

# ── constraint-box spatial index ───────────────────────────────────────────
#
# `_check_constraint_intersections` must only run the exact predicates on
# constraints that could actually cross or overlap the proposed segment.
# `_crosses_segment`/`_overlaps_segment` are positive only when the two open
# segments share a point, so a flagged pair always has overlapping padded
# Float64 boxes — the raster's candidate set is a conservative superset.
# The grid is the 2-D analogue of RecoverCDT's `_AABBGrid`, incremental
# rather than rebuilt: `segidx_cells` maps a cell to the constraint keys
# rasterized into it, `segidx_box` stores each key's padded box (needed to
# delete a key's raster footprint later), and `segidx_extra` holds boxes
# that are non-finite or cover too many cells — those are tested against
# every query. Boxes rasterize to clamped cell ranges; the clamp map is
# monotone, so two truly-overlapping boxes always share at least one cell
# (both ranges contain the clamped image of their shared point).

const _SEGIDX_GRID_MAX=128        # cells per axis cap
const _SEGIDX_CELL_MAXSPAN=4096   # a box rasterizing to more cells goes to extra

@inline _segbox_pad_lo(x)=prevfloat(x,2)
@inline _segbox_pad_hi(x)=nextfloat(x,2)

function _seg_box(T::Triangulation,a,b)
    ax,ay=_pt(T,a); bx,by=_pt(T,b)
    return (_segbox_pad_lo(min(ax,bx)),_segbox_pad_lo(min(ay,by)),
            _segbox_pad_hi(max(ax,bx)),_segbox_pad_hi(max(ay,by)))
end

@inline _segidx_gridable(T::Triangulation,box)=
    T.segidx_inv!=0.0 && isfinite(box[1]) && isfinite(box[2]) &&
    isfinite(box[3]) && isfinite(box[4])

# One coordinate -> clamped cell index. (box-ox) may overflow to +-Inf when
# the box and origin are huge opposite-signed Float64s; that still carries
# the correct side, so it maps to the corresponding boundary cell. Finite
# ratios outside [0,n) short-circuit too — `floor(Int,1e19)` would throw.
@inline function _segidx_c(v,ox,inv,n)
    r=(v-ox)*inv
    isfinite(r) || return signbit(r) ? 0 : n-1
    r<=0.0 && return 0
    r>=n && return n-1
    return floor(Int,r)
end

@inline function _segidx_span(T::Triangulation,box)
    ox,oy=T.segidx_origin; inv=T.segidx_inv; n=Int(T.segidx_n)
    i0=_segidx_c(box[1],ox,inv,n)
    i1=_segidx_c(box[3],ox,inv,n)
    j0=_segidx_c(box[2],oy,inv,n)
    j1=_segidx_c(box[4],oy,inv,n)
    return i0,i1,j0,j1
end

function _segidx_insert!(T::Triangulation,key::NTuple{2,Int32})
    T.segidx_valid || return
    haskey(T.segidx_box,key) && return
    a,b=key
    box=_seg_box(T,a,b)
    T.segidx_box[key]=box
    gridable=_segidx_gridable(T,box)
    i0=i1=j0=j1=0
    if gridable
        i0,i1,j0,j1=_segidx_span(T,box)
        gridable=(i1-i0+1)*(j1-j0+1)<=_SEGIDX_CELL_MAXSPAN
    end
    gridable || (push!(T.segidx_extra,key);return)
    for j in j0:j1, i in i0:i1
        cellkey=(Int32(i),Int32(j))
        vec=get!(T.segidx_cells,cellkey) do
            NTuple{2,Int32}[]
        end
        push!(vec,key)
    end
    return
end

function _segidx_delete!(T::Triangulation,key::NTuple{2,Int32})
    T.segidx_valid || return
    box=get(T.segidx_box,key,nothing)
    box===nothing && return
    delete!(T.segidx_box,key)
    k=findfirst(==(key),T.segidx_extra)
    if k!==nothing
        deleteat!(T.segidx_extra,k); return
    end
    _segidx_gridable(T,box) || return
    i0,i1,j0,j1=_segidx_span(T,box)
    for j in j0:j1, i in i0:i1
        cellkey=(Int32(i),Int32(j))
        vec=get(T.segidx_cells,cellkey,nothing)
        vec===nothing && continue
        k2=findfirst(==(key),vec)
        k2===nothing || deleteat!(vec,k2)
        isempty(vec) && delete!(T.segidx_cells,cellkey)
    end
    return
end

# One-time build: grid over the stored point cloud's bbox, then rasterize
# every existing constraint. Coordinates are immutable once stored, so the
# boxes stay exact for the index's lifetime; constraints added later go
# through `_segidx_insert!`, removals through `_segidx_delete!`.
function _segidx_prepare!(T::Triangulation)
    T.segidx_valid && return
    lo_x=Inf;lo_y=Inf;hi_x=-Inf;hi_y=-Inf
    for i in 1:T.nreal
        x=T.x[i];y=T.y[i]
        x<lo_x&&(lo_x=x);x>hi_x&&(hi_x=x)
        y<lo_y&&(lo_y=y);y>hi_y&&(hi_y=y)
    end
    span=max(hi_x-lo_x,hi_y-lo_y)
    if isfinite(span)&&span>0
        G=clamp(ceil(Int,sqrt(2*max(T.nreal,1))),8,_SEGIDX_GRID_MAX)
        cell=span/G
        T.segidx_origin=(lo_x,lo_y);T.segidx_inv=1/cell;T.segidx_n=Int32(G)
    else
        # degenerate point cloud (or +-Inf extremes): no grid — every
        # constraint lands on `extra` and is scanned exactly like before.
        T.segidx_origin=(0.0,0.0);T.segidx_inv=0.0;T.segidx_n=Int32(1)
    end
    T.segidx_valid=true
    for key in T.seg
        _segidx_insert!(T,key)
    end
    for key in T.internal
        _segidx_insert!(T,key)
    end
    return
end

# Sorted candidate list: every existing constraint whose padded box overlaps
# the proposed segment's box. The sort reproduces `_sorted_segs` iteration
# order so a PSLG with several violations reports the same first one as the
# former full scan.
function _segidx_candidates(T::Triangulation,vi::Int32,vj::Int32)
    _segidx_prepare!(T)
    box=_seg_box(T,vi,vj)
    seen=Set{NTuple{2,Int32}}()
    gridable=_segidx_gridable(T,box)
    if gridable
        i0,i1,j0,j1=_segidx_span(T,box)
        if (i1-i0+1)*(j1-j0+1)<=_SEGIDX_CELL_MAXSPAN
            for j in j0:j1, i in i0:i1
                vec=get(T.segidx_cells,(Int32(i),Int32(j)),nothing)
                vec===nothing && continue
                for key in vec
                    b2=T.segidx_box[key]
                    (b2[1]<=box[3]&&b2[3]>=box[1]&&
                     b2[2]<=box[4]&&b2[4]>=box[2]) && push!(seen,key)
                end
            end
        else
            gridable=false    # oversized query — same fallback as extras
        end
    end
    if !gridable
        for key in T.seg; push!(seen,key); end
        for key in T.internal; push!(seen,key); end
    end
    for key in T.segidx_extra
        b2=T.segidx_box[key]
        (b2[1]<=box[3]&&b2[3]>=box[1]&&
         b2[2]<=box[4]&&b2[4]>=box[2]) && push!(seen,key)
    end
    return sort!(collect(seen))
end

function _check_constraint_intersections(T::Triangulation,vi::Int32,vj::Int32)
    proposed=_skey(vi,vj)
    for (a,b) in _segidx_candidates(T,vi,vj)
        (a,b)==proposed && continue
        if _crosses_segment(T,a,b,vi,vj)
            throw(ArgumentError(
                "insert_segment!: proposed constraint ($vi,$vj) crosses existing constraint ($a,$b)"))
        end
        if _overlaps_segment(T,a,b,vi,vj)
            throw(ArgumentError(
                "insert_segment!: proposed constraint ($vi,$vj) overlaps existing constraint ($a,$b)"))
        end
    end
    return nothing
end

# entry into the segment walk: rotate around vi to the triangle whose opposite
# edge vi→vj crosses. Returns (:cross, t, u, w) with the entry triangle t and its
# opposite edge (u,w) — u left, w right of vi→vj — or (:vertex, w, t) if vj is
# collinear beyond an incident vertex w (split there).
function _segment_entry(T::Triangulation, vi::Integer, vj::Integer)
    t0 = _find_incident(T, vi); t = t0
    while true
        s = _vslot(T, t, vi)
        u = _vert(T, t, s % 3 + 1)          # CCW-next
        w = _vert(T, t, (s+1) % 3 + 1)      # CCW-prev
        if !_is_ghost_v(u) && !_is_ghost_v(w)
            ou = orient2(_pt(T,vi), _pt(T,u), _pt(T,vj))
            ow = orient2(_pt(T,vi), _pt(T,w), _pt(T,vj))
            (ou == 0 && _forward(T, vi, u, vj)) && return (:vertex, Int32(t), Int32(u), Int32(0))
            (ow == 0 && _forward(T, vi, w, vj)) && return (:vertex, Int32(t), Int32(w), Int32(0))
            (ou > 0 && ow < 0) && return (:cross, Int32(t), Int32(u), Int32(w))
        end
        nt = _rotate_ccw(T, t, s)
        (nt == 0 || nt == t0) && break
        t = nt
    end
    error("Mesh2D._segment_entry: no entry triangle for ($vi,$vj)")
end

# is w strictly between vi and vj on their common line (assumes collinear)?
@inline function _forward(T, vi, w, vj)
    return _strictly_between(_pt(T,vi),_pt(T,vj),_pt(T,w))
end

# triangles sharing undirected edge (a,b): returns (t1, k1, t2) with k1 the slot
# in t1 opposite (a,b); (0,0,0) if the edge doesn't exist.
function _edge_triangles(T::Triangulation, a, b)
    t0 = _find_incident(T, a); t = t0
    while true
        s = _vslot(T, t, a)
        u = _vert(T, t, s % 3 + 1)
        if u == b
            k = _nslot_by_edge(T, t, a, b)
            return (Int32(t), Int32(k), _nbr(T, t, k))
        end
        nt = _rotate_ccw(T, t, s)
        (nt == 0 || nt == t0) && break
        t = nt
    end
    return (Int32(0), Int32(0), Int32(0))
end

"""
    insert_segment!(T, vi, vj)

Force segment `(vi, vj)` to appear as an edge (constrained Delaunay), then mark
it constrained. Crossed edges are removed by flips; if a vertex lies on the
segment the segment is split there. Finally the affected non-constrained edges
are re-legalized to restore the constrained-Delaunay property. Crossings and
positive-length overlaps with existing constraints are rejected before mutation.
"""
function insert_segment!(T::Triangulation,vi::Integer,vj::Integer;internal::Bool=false)
    _assert_operable(T,"insert_segment!")
    _insert_segment!(T,vi,vj;internal=internal)
    _assert_operable(T,"insert_segment! result")
    return nothing
end

function _insert_segment!(T::Triangulation,vi::Integer,vj::Integer;internal::Bool=false)
    (vi isa Bool || vj isa Bool) && throw(ArgumentError(
        "insert_segment!: vertex indices must not be Bool"))
    1 <= vi <= T.nreal ||
        throw(ArgumentError("insert_segment!: vertex $vi is outside 1:$(T.nreal)"))
    1 <= vj <= T.nreal ||
        throw(ArgumentError("insert_segment!: vertex $vj is outside 1:$(T.nreal)"))
    vi == vj && throw(ArgumentError("insert_segment!: a constraint must have two distinct endpoints"))
    (@inbounds T.vtri[vi] != 0) ||
        throw(ArgumentError("insert_segment!: vertex $vi has not been inserted"))
    (@inbounds T.vtri[vj] != 0) ||
        throw(ArgumentError("insert_segment!: vertex $vj has not been inserted"))
    vi = Int32(vi); vj = Int32(vj)
    _check_constraint_intersections(T,vi,vj)
    et, _ = _edge_between(T, vi, vj)
    if et != 0
        _mark_constraint!(T, vi, vj, internal)
        return
    end
    kind, t, u, w = _segment_entry(T, vi, vj)
    if kind === :vertex
        _insert_segment!(T,vi,u;internal=internal)
        _insert_segment!(T,u,vj;internal=internal)
        return
    end
    # kind === :cross : entry triangle t, opposite (crossed) edge = {u,w}. Assign
    # left/right by side of the segment vi→vj (the wedge order u,w is unrelated).
    crossed = Tuple{Int32,Int32}[]
    la, ra = orient2(_pt(T,vi), _pt(T,vj), _pt(T,u)) > 0 ? (u, w) : (w, u)
    push!(crossed, _skey(la, ra))
    guard = 0; maxstep = 8*length(T.alive) + 64
    while true
        guard += 1; guard > maxstep && error("Mesh2D: segment walk stalled")
        k = _nslot_by_edge(T, t, la, ra)
        nt = _nbr(T, t, k)
        _is_ghost_tri(T, nt) && error("Mesh2D: segment walk left the hull (bug)")
        c = _vert(T, nt, _nslot(T, nt, t))           # apex of the triangle ahead
        c == vj && break
        o = orient2(_pt(T,vi), _pt(T,vj), _pt(T,c))
        if o == 0
            _insert_segment!(T,vi,c;internal=internal)
            _insert_segment!(T,c,vj;internal=internal)
            return
        elseif o > 0                                  # c left → next edge (c, ra)
            la = Int32(c)
        else                                          # c right → next edge (la, c)
            ra = Int32(c)
        end
        push!(crossed, _skey(la, ra))
        t = nt
    end
    # flip crossed edges until the segment exists
    newedges = Tuple{Int32,Int32}[]
    # Amortized-O(1) FIFO. `popfirst!` shifts the full vector on every flip and made
    # long constraint walks quadratic in both copied bytes and wall time.
    front = reverse!(crossed)
    back = Tuple{Int32,Int32}[]
    guard = 0; maxflip = 200*length(crossed) + 1000
    while !isempty(front) || !isempty(back)
        guard += 1; guard > maxflip && error("Mesh2D: segment flip loop stalled")
        if isempty(front)
            reverse!(back)
            front, back = back, front
        end
        (a, b) = pop!(front)
        _constrained_edge(T, _skey(a, b)) &&
            throw(ArgumentError("Mesh2D: constraint ($vi,$vj) crosses existing constraint ($a,$b); PSLG segments must not cross (split them at the intersection first)"))
        t1, k1, t2 = _edge_triangles(T, a, b)
        t1 == 0 && continue                          # edge already gone
        (_is_ghost_tri(T, t1) || _is_ghost_tri(T, t2)) && continue
        p = _vert(T, t1, k1)                          # apex of t1
        x, y = _edge(T, t1, k1)                        # the shared edge, CCW in t1
        s = _vert(T, t2, _nslot(T, t2, t1))           # apex of t2
        # convex quad ⇔ x, y on opposite sides of line p→s (orientation-agnostic)
        ox = orient2(_pt(T,p),_pt(T,s),_pt(T,x)); oy = orient2(_pt(T,p),_pt(T,s),_pt(T,y))
        if (ox > 0) != (oy > 0) && ox != 0 && oy != 0
            _flip!(T, t1, k1)                          # (x,y) → (p,s)
            if _crosses_segment(T, p, s, vi, vj)
                push!(back, _skey(p, s))
            else
                push!(newedges, _skey(p, s))
            end
        else
            push!(back, (a, b))                        # non-convex: defer
        end
    end
    _mark_constraint!(T, vi, vj, internal)
    _legalize!(T, newedges)
    return nothing
end

function _mark_constraint!(T::Triangulation, vi::Int32, vj::Int32, internal::Bool)
    key=_skey(vi, vj)
    T.sorted_segs_valid=false
    if internal
        key in T.seg || push!(T.internal, key)
    else
        delete!(T.internal, key)
        push!(T.seg, key)
    end
    # either branch leaves `key` a member of the constraint union — the index
    # tracks union membership only, so a boundary<->internal move needs no
    # update; `_segidx_insert!` is idempotent for an already-indexed key.
    _segidx_insert!(T,key)
    return nothing
end

# Constrained Lawson legalization: flip any non-constrained edge in `edges` (and
# edges exposed by those flips) that violates the empty-circumcircle test.
function _legalize!(T::Triangulation, edges::Vector{Tuple{Int32,Int32}})
    stack = copy(edges)
    guard = 0; maxg = 500*length(edges) + 2000
    while !isempty(stack)
        guard += 1
        guard > maxg &&
            error("Mesh2D: constrained-edge legalization did not converge after $maxg operations")
        (a, b) = pop!(stack)
        _constrained_edge(T, _skey(a,b)) && continue             # never flip a constraint
        t1, k1, t2 = _edge_triangles(T, a, b)
        t1 == 0 && continue
        (_is_ghost_tri(T, t1) || _is_ghost_tri(T, t2)) && continue
        p = _vert(T, t1, k1)
        x, y = _edge(T, t1, k1)                        # shared edge, CCW in t1 ⇒ (p,x,y) CCW
        s = _vert(T, t2, _nslot(T, t2, t1))
        ox = orient2(_pt(T,p),_pt(T,s),_pt(T,x)); oy = orient2(_pt(T,p),_pt(T,s),_pt(T,y))
        ((ox > 0) != (oy > 0) && ox != 0 && oy != 0) || continue   # convex only
        # s inside circumcircle of t1=(p,x,y) ⇒ edge illegal, flip it
        if incircle_sos(_pt(T,p),_pt(T,x),_pt(T,y),_pt(T,s), p,x,y,s) > 0
            _flip!(T, t1, k1)                          # (x,y)→(p,s)
            push!(stack, _skey(p,x)); push!(stack, _skey(x,s))
            push!(stack, _skey(s,y)); push!(stack, _skey(y,p))
        end
    end
    return nothing
end

# ════════════════════════════════════════════════════════════════════════════════
# Driver + export
# ════════════════════════════════════════════════════════════════════════════════

"""
    delaunay2d(xs, ys; rng_seed=1) -> Triangulation

Delaunay triangulation of the (deduplicated) 2-D points. Points are inserted in a
fixed-seed randomized order; the resulting triangulation is order-independent
(SoS makes even degenerate ties deterministic in the vertex indices).
"""
function delaunay2d(xs::Vector{Float64}, ys::Vector{Float64}; rng_seed::Integer=1)
    seed = _seed64(rng_seed, "delaunay2d")
    ux, uy, _ = dedup_points(xs, ys)
    T = Triangulation(ux, uy)
    placed = _init_triangulation!(T)
    isempty(placed) && return T                    # <3 non-collinear points → no triangles
    placedset = Set{Int32}(placed)
    order = Int32[i for i in 1:T.nreal if !(Int32(i) in placedset)]
    _shuffle_det!(order, seed)
    if length(order)>1
        workspace=(cavity=Int32[],incav=Set{Int32}(),
            boundary=Tuple{Int32,Int32,Int32}[],stack=Int32[],
            spoke=Dict{Int32,Tuple{Int32,Int32}}())
        grid=_StartGrid(T.x,T.y)
        for v in placed; _grid_insert!(grid,T.x[v],T.y[v],v); end
        for v in order
            _insert_point!(T,v;workspace,hint=_grid_hint(grid,T.x[v],T.y[v]))
            _grid_insert!(grid,T.x[v],T.y[v],v)
        end
    else
        for v in order
            _insert_point!(T,v)
        end
    end
    _assert_consistent(T,"delaunay2d result")
    return T
end

"""
    dedup_points(xs, ys) -> (ux, uy, remap)

Merge exactly-coincident points (Delaunay of duplicated points is undefined).
`remap[i]` is the unique-point index original point `i` maps to (for CDT segment
relabelling).
"""
function dedup_points(xs::Vector{Float64}, ys::Vector{Float64})
    n = _validate_points(xs, ys, "dedup_points")
    seen = Dict{Tuple{Float64,Float64},Int32}()
    ux = Float64[]; uy = Float64[]; remap = Vector{Int32}(undef, n)
    @inbounds for i in 1:n
        # Dict uses `isequal`, which distinguishes -0.0 from +0.0 even though they
        # are the same geometric coordinate. Canonicalize zeros before keying.
        x = xs[i] == 0.0 ? 0.0 : xs[i]
        y = ys[i] == 0.0 ? 0.0 : ys[i]
        key = (x, y)
        id = get(seen, key, Int32(0))
        if id == 0
            push!(ux, x); push!(uy, y); id = Int32(length(ux)); seen[key] = id
        end
        remap[i] = id
    end
    return ux, uy, remap
end

# deterministic Fisher–Yates via a splitmix64 stream (no RNG dep in the core)
function _shuffle_det!(a::Vector{Int32}, seed::UInt64)
    s = seed
    @inbounds for i in length(a):-1:2
        s += 0x9E3779B97F4A7C15
        z = s
        z = (z ⊻ (z >> 30)) * 0xBF58476D1CE4E5B9
        z = (z ⊻ (z >> 27)) * 0x94D049BB133111EB
        z = z ⊻ (z >> 31)
        j = Int(z % UInt64(i)) + 1
        a[i], a[j] = a[j], a[i]
    end
    return a
end

"""
    to_mesh(T; interior=nothing) -> Mesh

Export live *real* triangles (ghosts dropped) to a [`Mesh`](@ref), compacting the
referenced nodes to a canonical `1:N` ordered by coordinate (so identical
geometry yields an identical `mesh_crc` regardless of insertion order). If
`interior` (a per-triangle `Bool` vector) is given, only interior triangles are
kept — used by CDT/refinement to drop exterior/hole regions.
"""
function to_mesh(T::Triangulation; interior::Union{Nothing,AbstractVector{Bool}}=nothing)
    _assert_consistent(T,"to_mesh")
    interior!==nothing && Base.require_one_based_indexing(interior)
    interior !== nothing && length(interior) != length(T.alive) &&
        throw(ArgumentError("to_mesh: interior mask length $(length(interior)) does not match triangle storage length $(length(T.alive))"))
    tris = NTuple{3,Int32}[]
    @inbounds for t in eachindex(T.alive)
        T.alive[t] || continue
        _is_ghost_tri(T, t) && continue
        interior !== nothing && !interior[t] && continue
        push!(tris, (_vert(T,t,1), _vert(T,t,2), _vert(T,t,3)))
    end
    # canonical node ordering by coordinate
    usedset = Set{Int32}()
    for tr in tris, v in tr; push!(usedset, v); end
    used = sort(collect(usedset); by = v -> (T.x[v], T.y[v]))
    newid = Dict{Int32,Int32}()
    for (k, v) in enumerate(used); newid[v] = Int32(k); end
    coords = Matrix{Float64}(undef, 3, length(used))
    @inbounds for (k, v) in enumerate(used)
        coords[1,k]=T.x[v]; coords[2,k]=T.y[v]; coords[3,k]=0.0
    end
    triM = Matrix{Int32}(undef, 3, length(tris))
    @inbounds for (j, tr) in enumerate(tris)
        triM[1,j]=newid[tr[1]]; triM[2,j]=newid[tr[2]]; triM[3,j]=newid[tr[3]]
    end
    return Mesh(coords; tris=triM)
end

"""Return the canonical finalized [`Mesh`](@ref) for planar points `xs, ys`."""
triangulate(xs::Vector{Float64}, ys::Vector{Float64}; rng_seed::Integer=1) =
    to_mesh(delaunay2d(xs, ys; rng_seed=rng_seed))

"""
    constrained_delaunay(xs, ys, segments; rng_seed=1) -> Triangulation

Constrained Delaunay triangulation of the PSLG: points `(xs, ys)` plus `segments`
(a vector of `(i, j)` index pairs into the original points). Every segment is
forced to appear as an edge and marked constrained. Coincident points are merged
and segment indices relabelled consistently. `internal_segments` are recovered
as embedded edges but do not toggle the domain parity used by
[`classify_interior`](@ref).
"""
function constrained_delaunay(xs::Vector{Float64},ys::Vector{Float64},
                              segments::AbstractVector;
                              internal_segments::AbstractVector=Tuple{Int,Int}[],
                              rng_seed::Integer=1)
    seed = _seed64(rng_seed, "constrained_delaunay")
    ux, uy, remap = dedup_points(xs, ys)
    n = length(xs)
    segseen=Set{NTuple{2,Int32}}()
    function _endpoints(record,s,kind)
        (record isa Tuple&&length(record)==2) || throw(ArgumentError(
            "constrained_delaunay: $kind $s must be a two-integer tuple (got $record)"))
        i,j=record
        (i isa Integer&&j isa Integer) || throw(ArgumentError(
            "constrained_delaunay: $kind $s must have integer endpoints (got $record)"))
        (i isa Bool||j isa Bool) && throw(ArgumentError(
            "constrained_delaunay: $kind $s endpoints must not be Bool"))
        1 <= i <= n ||
            throw(ArgumentError("constrained_delaunay: $kind $s endpoint $i is outside 1:$n"))
        1 <= j <= n ||
            throw(ArgumentError("constrained_delaunay: $kind $s endpoint $j is outside 1:$n"))
        i != j ||
            throw(ArgumentError("constrained_delaunay: $kind $s has identical endpoints $i"))
        remap[i] != remap[j] ||
            throw(ArgumentError("constrained_delaunay: $kind $s collapses after coincident-point deduplication"))
        key=_skey(remap[i],remap[j])
        return key
    end
    boundaries=NTuple{2,Int32}[]
    for (s,record) in enumerate(segments)
        key=_endpoints(record,s,"segment")
        key in segseen && throw(ArgumentError(
            "constrained_delaunay: duplicate segment $s after point deduplication"))
        push!(segseen,key)
        push!(boundaries,key)
    end
    internals=NTuple{2,Int32}[]
    for (s,record) in enumerate(internal_segments)
        key=_endpoints(record,s,"internal segment")
        key in segseen && continue
        push!(segseen,key)
        push!(internals,key)
    end
    T = Triangulation(ux, uy)
    placed = _init_triangulation!(T)
    if isempty(placed)
        isempty(boundaries)&&isempty(internals) && return T
        throw(ArgumentError("constrained_delaunay: the points are degenerate (fewer than 3 " *
              "non-coincident, non-collinear points); a 2-D triangulation with constraints " *
              "does not exist"))
    end
    placedset = Set{Int32}(placed)
    order = Int32[i for i in 1:T.nreal if !(Int32(i) in placedset)]
    _shuffle_det!(order, seed)
    workspace=(cavity=Int32[],incav=Set{Int32}(),
        boundary=Tuple{Int32,Int32,Int32}[],stack=Int32[],
        spoke=Dict{Int32,Tuple{Int32,Int32}}())
    grid=_StartGrid(T.x,T.y)
    for v in placed; _grid_insert!(grid,T.x[v],T.y[v],v); end
    for v in order
        _insert_point!(T,v;workspace,hint=_grid_hint(grid,T.x[v],T.y[v]))
        _grid_insert!(grid,T.x[v],T.y[v],v)
    end
    for (i,j) in boundaries
        _insert_segment!(T,i,j)
    end
    for (i,j) in internals
        _insert_segment!(T,i,j;internal=true)
    end
    _assert_consistent(T,"constrained_delaunay result")
    return T
end

"""
    classify_interior(T) -> Vector{Bool}

Per-triangle interior flag by a **parity** flood-fill from the ghost region:
crossing a constrained edge toggles inside/outside, other edges keep it. A real
triangle is interior iff its parity is odd. This correctly excludes nested holes
(inside the outer loop but inside a hole loop → even parity → exterior). Requires
closed constrained boundary loops. Loops may meet at shared vertices.
"""
function classify_interior(T::Triangulation)
    _assert_operable(T,"classify_interior")
    return _classify_interior(T)
end

# `classify_interior` without the full O(n) structural assertion, for internal
# callers that maintain the invariants themselves (refinement segment splits).
function _classify_interior(T::Triangulation)
    isempty(T.seg) && throw(ArgumentError(
        "classify_interior: at least one closed constrained boundary loop is required"))
    ntri = length(T.alive)
    # Closed loops may meet at a vertex, including two tangent holes.
    # Every boundary contributes two edges at that vertex. An odd degree
    # still identifies an open end or a dangling branch. Check the parity
    # directly so a large fan of loops cannot overflow a degree counter.
    odd = fill(false, T.nreal)
    @inbounds for (a, b) in T.seg
        odd[a] = !odd[a]
        odd[b] = !odd[b]
    end
    v = findfirst(odd)
    v === nothing || throw(ArgumentError(
        "classify_interior: constrained boundary is open at vertex $v (odd degree)"))
    visited = falses(ntri)
    par = falses(ntri)                 # false = exterior side, true = interior
    stack = Tuple{Int32,Bool}[]
    @inbounds for t in eachindex(T.alive)
        (T.alive[t] && _is_ghost_tri(T, t)) || continue
        visited[t] = true; par[t] = false; push!(stack, (Int32(t), false))
    end
    @inbounds while !isempty(stack)
        t, p = pop!(stack)
        for k in 1:3
            nb = _nbr(T, t, k)
            (nb == 0 || !T.alive[nb]) && continue
            a, b = _edge(T, t, k)
            np = (_skey(a, b) in T.seg) ? !p : p    # crossing a constraint toggles
            if visited[nb]
                par[nb] == np ||
                    throw(ArgumentError("classify_interior: inconsistent boundary parity across edge $(_skey(a,b))"))
                continue
            end
            visited[nb] = true; par[nb] = np; push!(stack, (nb, np))
        end
    end
    interior = falses(ntri)
    @inbounds for t in eachindex(T.alive)
        interior[t] = T.alive[t] && !_is_ghost_tri(T, t) && par[t]
    end
    return interior
end

# ════════════════════════════════════════════════════════════════════════════════
# Ruppert quality refinement
# ════════════════════════════════════════════════════════════════════════════════

# append a real vertex; returns its id (nreal grows; vtri extended)
function _add_vertex!(T::Triangulation, x::Float64, y::Float64)
    (isfinite(x)&&isfinite(y)) || throw(ArgumentError("refine!: attempted to add a non-finite vertex"))
    T.nreal<typemax(Int32) || throw(ArgumentError("refine!: node count exceeds the Int32 indexing limit"))
    push!(T.x, x); push!(T.y, y); T.nreal += 1
    push!(T.vtri, Int32(0))
    return Int32(T.nreal)
end

@inline _dist(a, b) = hypot(a[1]-b[1],a[2]-b[2])
@inline _midpoint2(a::Float64,b::Float64) =
    signbit(a)==signbit(b) ? a+(b-a)/2 : a/2+b/2

@inline function _tri_area2(a, b, c)
    return triangle_area((a[1],a[2],0.0),(b[1],b[2],0.0),(c[1],c[2],0.0))
end

function _circumcenter2(a, b, c)
    coordinate_scale,anchor,edge_scale,P=_quality_frame2(a,b,c)
    edge_scale==0 && return (NaN,NaN)
    bx,by=P[2];cx,cy=P[3]
    d=2.0*(bx*cy-by*cx)
    if d!=0
        b2=bx*bx+by*by;c2=cx*cx+cy*cy
        ox=(cy*b2-by*c2)/d;oy=(bx*c2-cx*b2)/d
        scaled_x=muladd(edge_scale,ox,anchor[1])
        scaled_y=muladd(edge_scale,oy,anchor[2])
        ux=coordinate_scale*scaled_x;uy=coordinate_scale*scaled_y
        (isfinite(ux)&&isfinite(uy)) && return (ux,uy)
    end
    return _circumcenter2_exact(a,b,c)
end

# radius-edge ratio = circumradius / shortest edge (≈ 1/(2 sin θ_min))
function _radius_edge2(a, b, c)
    _,_,edge_scale,P=_quality_frame2(a,b,c)
    edge_scale==0 && return Inf
    lab=_dist(P[1],P[2]);lbc=_dist(P[2],P[3]);lca=_dist(P[3],P[1])
    mn=min(lab,lbc,lca)
    mn==0 && return Inf
    cc=_circumcenter2(P...);R=_dist(P[1],cc)
    isfinite(R)||return Inf
    return R/mn
end

function _quality_frame2(a,b,c)
    points=(a,b,c)
    edge_scale=0.0;finite_edges=true
    @inbounds for i in 1:2,j in i+1:3,dimension in 1:2
        difference=points[j][dimension]-points[i][dimension]
        if isfinite(difference)
            edge_scale=max(edge_scale,abs(difference))
        else
            finite_edges=false
        end
    end
    coordinate_scale=1.0
    scaled=points
    if !(finite_edges&&(edge_scale==0||isfinite(inv(edge_scale))))
        coordinate_scale=max(abs(a[1]),abs(a[2]),abs(b[1]),abs(b[2]),abs(c[1]),abs(c[2]))
        coordinate_scale==0 && return (0.0,(0.0,0.0),0.0,
                                       ((0.0,0.0),(0.0,0.0),(0.0,0.0)))
        # Explicit tuple instead of a closure: capturing the reassigned
        # `coordinate_scale` boxed it and made the whole frame type-unstable.
        scaled=((a[1]/coordinate_scale,a[2]/coordinate_scale),
                (b[1]/coordinate_scale,b[2]/coordinate_scale),
                (c[1]/coordinate_scale,c[2]/coordinate_scale))
    end
    anchor=scaled[1]
    bx=scaled[2][1]-anchor[1];by=scaled[2][2]-anchor[2]
    cx=scaled[3][1]-anchor[1];cy=scaled[3][2]-anchor[2]
    edge_scale=max(abs(bx),abs(by),abs(cx),abs(cy))
    edge_scale==0 && return (coordinate_scale,anchor,0.0,
                             ((0.0,0.0),(0.0,0.0),(0.0,0.0)))
    P=((0.0,0.0),(bx/edge_scale,by/edge_scale),(cx/edge_scale,cy/edge_scale))
    return coordinate_scale,anchor,edge_scale,P
end

function _circumcenter2_exact(a,b,c)
    R=Rational{BigInt}
    ax=R(a[1]);ay=R(a[2])
    bx=R(b[1])-ax;by=R(b[2])-ay
    cx=R(c[1])-ax;cy=R(c[2])-ay
    d=2*(bx*cy-by*cx)
    d==0 && return (NaN,NaN)
    b2=bx*bx+by*by;c2=cx*cx+cy*cy
    ux=ax+(cy*b2-by*c2)/d
    uy=ay+(bx*c2-cx*b2)/d
    return (Float64(ux),Float64(uy))
end

@inline function _edge_metric_violation(edgefn,a,b)
    raw=edgefn(a[1],a[2],b[1],b[2])
    raw isa Real || throw(ArgumentError(
        "refine!: edge_metric callback must return a real metric length (got $(typeof(raw)))"))
    value=_mesh2_float(raw,"edge_metric callback result")
    (isfinite(value) && value>=0) || throw(ArgumentError(
        "refine!: edge_metric callback returned invalid metric length $raw"))
    return value>1
end

# Circumradius of the triangle in coordinate units; Inf for degenerate input.
@inline function _circumradius2(a,b,c)
    _,_,edge_scale,_=_quality_frame2(a,b,c)
    edge_scale==0 && return Inf
    cc=_circumcenter2(a,b,c)
    R=_dist(a,cc)
    return isfinite(R) ? R : Inf
end

# Preserve the ordinary arithmetic order, but do not let an overflowing sum
# turn three finite positive sizes into an unconstrained mean.
@inline function _mean_size3(a,b,c)
    total=a+b+c
    return isfinite(total) || isinf(a) || isinf(b) || isinf(c) ?
        total/3 : a/3+b/3+c/3
end

@inline function _needs_refine(T, t, B, maxarea, sizefn,edgefn,radiusfn,
                               gsizes=nothing)
    a=_pt(T,_vert(T,t,1)); b=_pt(T,_vert(T,t,2)); c=_pt(T,_vert(T,t,3))
    (_tri_area2(a,b,c) > maxarea || _radius_edge2(a,b,c) > B) && return true
    if gsizes !== nothing
        # `MTri3` badness: XYZ circumradius over `min(lc, lcBGM)`, the means
        # of the triangle's own vertex sizes (propagated / background).
        i=_vert(T,t,1);j=_vert(T,t,2);k=_vert(T,t,3)
        lc=min(_mean_size3(gsizes.vsize[i],gsizes.vsize[j],gsizes.vsize[k]),
               _mean_size3(gsizes.vbgm[i],gsizes.vbgm[j],gsizes.vbgm[k]))
        return _circumradius2(a,b,c) > (sqrt(2.0)/2.0)*lc
    end
    if sizefn !== nothing || radiusfn !== nothing
        cx = a[1]/3+b[1]/3+c[1]/3; cy = a[2]/3+b[2]/3+c[2]/3
        h = 0.0
        if sizefn !== nothing
            rawh = sizefn(cx, cy)
            rawh isa Real ||
                throw(ArgumentError("refine!: size callback must return a real size (got $(typeof(rawh))) at ($cx,$cy)"))
            h=_mesh2_float(rawh,"size callback result")
            (isfinite(h) && h > 0) ||
                throw(ArgumentError("refine!: size callback returned invalid size $rawh at ($cx,$cy)"))
            emax = max(_dist(a,b), _dist(b,c), _dist(c,a))
            emax > h && return true
        end
        if radiusfn !== nothing
            if radiusfn !== sizefn
                rawh = radiusfn(cx, cy)
                rawh isa Real ||
                    throw(ArgumentError("refine!: size_radius callback must return a real size (got $(typeof(rawh))) at ($cx,$cy)"))
                h=_mesh2_float(rawh,"size_radius callback result")
                (isfinite(h) && h > 0) ||
                    throw(ArgumentError("refine!: size_radius callback returned invalid size $rawh at ($cx,$cy)"))
            end
            # Gmsh's Delaunay insertion stops at R/lc < sqrt(2)/2
            # (`MTri3` radiusNorm 2): refine while the circumradius exceeds
            # that fraction of the local target size.
            _circumradius2(a,b,c) > (sqrt(2.0)/2.0)*h && return true
        end
    end
    if edgefn!==nothing
        (_edge_metric_violation(edgefn,a,b) || _edge_metric_violation(edgefn,b,c) ||
         _edge_metric_violation(edgefn,c,a)) && return true
    end
    return false
end

# is subsegment (a,b) encroached by point p? (p strictly inside the diametral disk)
function _encroaches(pa,pb,p)
    (isfinite(pa[1])&&isfinite(pa[2])&&isfinite(pb[1])&&isfinite(pb[2])&&
     isfinite(p[1])&&isfinite(p[2])) || return false
    ax=pa[1]-p[1];ay=pa[2]-p[2];bx=pb[1]-p[1];by=pb[2]-p[2]
    scale=max(abs(ax),abs(ay),abs(bx),abs(by))
    if isfinite(scale)&&scale>0
        ax/=scale;ay/=scale;bx/=scale;by/=scale
        dot=ax*bx+ay*by;perm=abs(ax*bx)+abs(ay*by)
        abs(dot)>16eps(Float64)*perm && return dot<0
    end
    # Near-zero dot products (right angles are routine on structured input):
    # exact expansion arithmetic instead of the former Rational{BigInt} path.
    return diametral_sign(pa,pb,p)<0
end

# Diametral-disk index of the subsegments for `_encroached_by_point` (see
# there); built per legacy refinement and kept by `_split_subsegment!`.
mutable struct _DiskIndex
    origin::NTuple{2,Float64}
    inv::Float64
    n::Int
    cells::Vector{Vector{NTuple{2,Int32}}}
    extra::Vector{NTuple{2,Int32}}
end

const _DISKIDX_GRID_MAX=128
const _DISKIDX_CELL_MAXSPAN=64

# encroaching vertex for subsegment (a,b), or 0 — the apex of the triangle on
# each side suffices to detect any encroachment in a CDT.
function _subseg_encroacher(T::Triangulation, a, b)
    t1, k1, t2 = _edge_triangles(T, a, b)
    t1 == 0 && return Int32(0)
    pa = _pt(T,a); pb = _pt(T,b)
    p = _vert(T, t1, k1)
    !_is_ghost_v(p) && _encroaches(pa, pb, _pt(T,p)) && return p
    j = _nslot(T, t2, t1); s = _vert(T, t2, j)
    !_is_ghost_v(s) && _encroaches(pa, pb, _pt(T,s)) && return s
    return Int32(0)
end

# encroached by an adjacent apex? (in a CDT this suffices to detect any encroachment)
_subseg_encroached(T::Triangulation, a, b) = _subseg_encroacher(T, a, b) != 0

@inline function _setflag!(v::Vector{Bool}, i::Integer, val::Bool)
    while length(v) < i; push!(v, false); end
    @inbounds v[i] = val
    return nothing
end

# split subsegment (a,b) at its midpoint; update constraints and interior flags
function _split_subsegment!(T::Triangulation, a::Int32, b::Int32, interior::Vector{Bool},pointids,
                            encpending::Union{Nothing,Vector{NTuple{2,Int32}}}=nothing,
                            workspace=nothing,newt::Vector{Int32}=Int32[],
                            diskidx::Union{Nothing,_DiskIndex}=nothing)
    pa = _pt(T,a); pb = _pt(T,b)
    mx=_midpoint2(pa[1],pb[1]);my=_midpoint2(pa[2],pb[2])
    mp=(mx==0 ? 0.0 : mx,my==0 ? 0.0 : my)
    (isfinite(mp[1])&&isfinite(mp[2])&&mp!=pa&&mp!=pb) ||
        throw(ErrorException("refine!: constrained-segment midpoint is below Float64 coordinate resolution"))
    existing=get(pointids,mp,Int32(0))
    existing==0 || throw(ErrorException("refine!: constrained-segment midpoint already exists as vertex $existing"))
    mid = _add_vertex!(T,mp[1],mp[2])
    pointids[mp]=mid
    key=_skey(a,b)
    T.sorted_segs_valid=false
    if key in T.internal
        delete!(T.internal, key)
        push!(T.internal, _skey(a,mid)); push!(T.internal, _skey(mid,b))
    else
        delete!(T.seg, key)
        push!(T.seg, _skey(a,mid)); push!(T.seg, _skey(mid,b))
    end
    _segidx_delete!(T,key)
    _segidx_insert!(T,_skey(a,mid)); _segidx_insert!(T,_skey(mid,b))
    if diskidx!==nothing
        _diskidx_delete!(diskidx,T,key)
        _diskidx_insert!(diskidx,T,_skey(a,mid)); _diskidx_insert!(diskidx,T,_skey(mid,b))
    end
    # `_insert_point!(T,mid;constrained=true)`, keeping the cavity and the new
    # cells in hand for the interior update below.
    px,py=_pt(T,mid)
    cavity,boundary=_delaunay_cavity(T,locate(T,px,py,mid),mid,true;workspace)
    for t in cavity; _killtri!(T,t); end
    empty!(newt)
    _retriangulate_cavity!(T,boundary,mid,newt;workspace)
    # A rounded midpoint is not exactly on the segment.  At Float64 resolution
    # (cascading splits at a small input angle) the cavity can then miss a half;
    # report that here instead of through a later parity/assertion failure.
    (_edge_between(T,a,mid)[1]!=0 && _edge_between(T,mid,b)[1]!=0) ||
        throw(ErrorException("refine!: splitting constrained segment ($a,$b) at Float64 " *
                             "resolution lost a subsegment (an input angle is too small for " *
                             "the requested quality bound)"))
    # The split leaves the constrained loops what they were, so every cell
    # outside the cavity keeps its side. Only the cells of the new vertex's
    # star need a flag, and each has one edge on the cavity shell: it lies on
    # its outer neighbour's side unless that edge is a boundary constraint.
    # (This used to reclassify the whole triangulation by flood fill on every
    # split: 67% of a refinement to 150,000 triangles, and quadratic.) New
    # slots are already pending for the quality scan through `_newtri!`.
    @inbounds for t in cavity
        t<=length(interior) && (interior[t]=false)
    end
    while length(interior)<length(T.alive); push!(interior,false); end
    @inbounds for t in newt
        if _is_ghost_tri(T,t)
            interior[t]=false
            continue
        end
        outer=_nbr(T,t,3)                      # across the shell edge
        side=outer!=0 && interior[outer]
        interior[t]=(_skey(_vert(T,t,1),_vert(T,t,2)) in T.seg) ? !side : side
    end
    encpending===nothing || _enc_push_cells!(encpending,T,newt)
    return mid
end

# ── Candidates of the encroachment search ──────────────────────────────────
# `_find_encroached` returns the first encroached subsegment in key order,
# and a subsegment is encroached exactly when the apex of one of its two
# adjacent cells lies in its diametral disk. That can only change when one
# of those cells is replaced, so the refinement loop keeps the subsegments
# whose adjacent cells changed in a min-heap by key and examines only those:
# the smallest encroached key in the heap is the one a scan of every
# subsegment would return. (The scan of all subsegments on every step was
# 21% of a refinement to 150,000 triangles and grew with the boundary.)
@inline function _enc_push!(heap::Vector{NTuple{2,Int32}},key::NTuple{2,Int32})
    push!(heap,key)
    slot=length(heap)
    @inbounds while slot>1
        parent=slot>>1
        heap[parent]<=key && break
        heap[slot]=heap[parent]
        slot=parent
    end
    @inbounds heap[slot]=key
    return nothing
end

function _enc_pop!(heap::Vector{NTuple{2,Int32}})
    last=pop!(heap)
    isempty(heap) && return nothing
    slot=1;count=length(heap)
    @inbounds while 2slot<=count
        child=2slot
        child<count && heap[child+1]<heap[child] && (child+=1)
        heap[child]<last || break
        heap[slot]=heap[child]
        slot=child
    end
    @inbounds heap[slot]=last
    return nothing
end

# The constrained edges of freshly created cells become candidates.
function _enc_push_cells!(heap::Vector{NTuple{2,Int32}},T::Triangulation,cells)
    @inbounds for t in cells
        _is_ghost_tri(T,t) && continue
        for k in 1:3
            a,b=_edge(T,t,k)
            key=_skey(a,b)
            (key in T.seg || key in T.internal) && _enc_push!(heap,key)
        end
    end
    return nothing
end

# Every subsegment, as the initial candidate heap (an ascending list is one).
_enc_candidates(T::Triangulation)=copy(_sorted_segs(T))

function _find_encroached!(T::Triangulation,heap::Vector{NTuple{2,Int32}})
    @inbounds while !isempty(heap)
        key=heap[1]
        (key in T.seg || key in T.internal) &&
            _subseg_encroached(T,key[1],key[2]) && return key
        _enc_pop!(heap)
    end
    return nothing
end

# Upstream `bidimMeshData`: per-vertex size arrays grown as Steiner vertices
# are inserted. `vsize` is the propagated field — boundary vertices carry
# `vSizesMap` (incident-edge sizes), inserted vertices the barycentric
# interpolation inside their containing triangle (`lc1` in `addVertex`).
# `vbgm` holds the background values — identical to `vsize` for initial
# vertices, `BGM_MeshSize` at the insertion point for Steiner vertices (Inf
# when no background evaluator exists, so the propagated side governs).
struct _GmshVertexSizes{F,S}
    vsize::Vector{Float64}
    vbgm::Vector{Float64}
    bgm::F
    trace::S
end
_GmshVertexSizes(sizes,background,evaluator)=_GmshVertexSizes(sizes,background,evaluator,nothing)

include("Mesh2DGmshInitialOrder.jl")
include("Mesh2DGmshInitial.jl")
include("Mesh2DGmshInitialConversion.jl")
include("Mesh2DGmshInsertion.jl")

"""
    refine!(T; min_angle_deg=25.0, max_area=Inf, size=nothing,
            edge_metric=nothing, size_radius=nothing,
            vertex_sizes=nothing, vertex_bgm=nothing, bgm_size=nothing,
            gmsh_algorithm=:legacy, gmsh_extend_boundary=true,
            maxsteps=300_000) -> Vector{Bool}

Ruppert refinement of the constrained Delaunay triangulation `T`: split
encroached subsegments and insert circumcenters of skinny interior triangles
(radius-edge ratio > 1/(2 sin θ), or area > `max_area`) until the quality bound
holds. Constraints are preserved (constrained point insertion). Returns the final
per-triangle interior mask. `min_angle_deg ≲ 20.7°` guarantees termination.
If `maxsteps` is exhausted while any criterion remains unmet, refinement throws an
explicit blocker rather than returning a mesh that violates the requested bounds.
`edge_metric(ax,ay,bx,by)` can additionally return the dimensionless metric
length of an edge; values greater than one request refinement.
`size(cx,cy)` bounds each triangle's longest edge by the local size, while
`size_radius(cx,cy)` bounds its circumradius by `sqrt(2)/2` times the local
size — the criterion Gmsh's 2-D Delaunay insertion uses (`MTri3`,
`radiusNorm=2`). Both may be given; a triangle failing either bound refines.
`gmsh_insertion=true` switches the Steiner insertion rules to Gmsh's
`insertVertexB` model (meshGFaceDelaunayInsertion.cpp): constrained segments
are never split on encroachment, and a candidate point is rejected — the
triangle permanently skipped like upstream's `forceRadius(-1)` — when a new
triangle edge would violate `d < 0.5·LL` to a vertex, `d < 0.4·LL`
perpendicular to a constrained edge, or `cos(v) < -0.9999`. `LL` is the mean
of the size callback at the candidate triangle's vertices (the boundary-edge
length when no callback is given). Because rejections leave some triangles
unrefined, `gmsh_insertion` callers accept a mesh that can retain locally
oversized triangles near constraints, exactly as Gmsh does.
`vertex_sizes` (requires `gmsh_insertion`) supplies per-vertex target sizes
for the initial vertices — upstream's `vSizesMap`. Refinement then propagates
them through the mesh: each inserted vertex is sized by barycentric
interpolation inside its containing triangle, and a triangle is bad when its
circumradius exceeds `sqrt(2)/2·min(lc, lcBGM)`, where `lc` and `lcBGM` are
the means of the propagated and background (`vertex_bgm`, defaulting to the
propagated values) sizes of its own three vertices. `bgm_size(x,y)` is the
background evaluator assigned to inserted vertices — upstream's
`BGM_MeshSize`. In this mode the angle/area bounds still apply when set
(`min_angle_deg=0` disables them for the pure upstream R/lc criterion), while
`size`, `size_radius`, and `edge_metric` must be left unset.
`gmsh_algorithm=:delaunay` uses maximum normalized-circumradius priority.
`:frontal` uses the active front and Rebay off-center points. These modes
require `vertex_sizes`, `gmsh_insertion=true`, and disabled angle/area bounds.
`gmsh_extend_boundary=false` selects the background sizes for triangle radius
and active-edge point placement. Model supplies finite background evaluations
and physical plane coordinates for the native algorithm ids 5 and 6.
`gmsh_vertex_numbers` binds initial vertices to explicit birth labels for the
reference priority tie rule. `gmsh_vertex_high_water` includes other consumed
labels. `return_vertex_numbers=true` returns the final interior flags, retained
birth labels and consumed high water in a native insertion product.
"""
function refine!(T::Triangulation; min_angle_deg::Real=25.0, max_area::Real=Inf,
                 size=nothing, edge_metric=nothing, size_radius=nothing,
                 gmsh_insertion::Bool=false,
                 gmsh_algorithm::Symbol=:legacy,
                 gmsh_extend_boundary::Bool=true,
                 gmsh_vertex_numbers=nothing,gmsh_vertex_high_water=nothing,
                 return_vertex_numbers::Bool=false,
                 _gmsh_surface_trace=nothing,
                 vertex_sizes=nothing, vertex_bgm=nothing, bgm_size=nothing,
                 model_vertices=nothing,
                 # The native Delaunay/Frontal queue terminates on its own:
                 # every pop inserts a vertex or retires its triangle for
                 # good. A step cap there only truncates large meshes (a
                 # plane beyond ~6e5 triangles); the Ruppert loop keeps one.
                 maxsteps::Integer=gmsh_algorithm===:legacy ? 300_000 :
                                                             typemax(Int))
    _assert_operable(T,"refine!")
    angle = _mesh2_float(min_angle_deg,"min_angle_deg")
    (isfinite(angle) && 0 <= angle < 60) ||
        throw(ArgumentError("refine!: min_angle_deg must be finite and in [0, 60) (got $min_angle_deg)"))
    area = _mesh2_float(max_area,"max_area")
    (!isnan(area) && area > 0) ||
        throw(ArgumentError("refine!: max_area must be positive or Inf (got $max_area)"))
    maxsteps isa Bool && throw(ArgumentError("refine!: maxsteps must not be Bool"))
    maxsteps > 0 || throw(ArgumentError("refine!: maxsteps must be positive (got $maxsteps)"))
    maxsteps<=typemax(Int) || throw(ArgumentError("refine!: maxsteps exceeds the platform Int limit"))
    nsteps=Int(maxsteps)
    gmsh_algorithm in (:legacy,:delaunay,:frontal) || throw(ArgumentError(
        "refine!: gmsh_algorithm must be :legacy, :delaunay or :frontal"))
    if gmsh_algorithm!==:legacy
        gmsh_insertion && vertex_sizes!==nothing || throw(ArgumentError(
            "refine!: native Delaunay/Frontal modes require " *
            "gmsh_insertion=true and vertex_sizes"))
        angle==0 && area==Inf || throw(ArgumentError(
            "refine!: native Delaunay/Frontal modes require " *
            "min_angle_deg=0 and max_area=Inf"))
    elseif gmsh_vertex_numbers!==nothing || gmsh_vertex_high_water!==nothing || return_vertex_numbers
        throw(ArgumentError("refine!: native vertex numbers require Delaunay/Frontal mode"))
    end
    numbers,vertex_high_water=gmsh_algorithm===:legacy ?
        (nothing,UInt64(0)) : _gmsh_vertex_numbers(
            T,gmsh_vertex_numbers,gmsh_vertex_high_water)
    B = angle == 0 ? Inf : 1.0 / (2.0*sind(angle))
    interior = Vector{Bool}(collect(classify_interior(T)))
    pointids=Dict{NTuple{2,Float64},Int32}()
    sizehint!(pointids,T.nreal)
    @inbounds for i in 1:T.nreal
        key=(T.x[i]==0 ? 0.0 : T.x[i],T.y[i]==0 ? 0.0 : T.y[i])
        haskey(pointids,key) && throw(ArgumentError("refine!: triangulation contains duplicate point coordinates"))
        pointids[key]=Int32(i)
    end
    # The quality scan resumes from `bad_scan_from`; every call starts with a
    # complete scan because the criteria may differ from an earlier call.
    T.bad_scan_from=Int32(1)
    _reset_bad_pending!(T)
    # `gmsh_insertion` mode: triangles whose Steiner candidate was rejected by
    # the LL-distance rules stay permanently out of the queue (upstream
    # `forceRadius(-1)`). Keys are sorted vertex triples so triangulation-slot
    # recycling cannot leak a mark onto an unrelated triangle.
    skipped=Set{NTuple{3,Int32}}()
    gsizes=nothing
    vertex_sizes===nothing && (vertex_bgm!==nothing || bgm_size!==nothing) &&
        throw(ArgumentError("refine!: vertex_bgm and bgm_size require vertex_sizes"))
    if vertex_sizes!==nothing
        gmsh_insertion || throw(ArgumentError(
            "refine!: vertex_sizes requires gmsh_insertion=true"))
        size===nothing && size_radius===nothing && edge_metric===nothing ||
            throw(ArgumentError(
                "refine!: vertex_sizes cannot be combined with size, " *
                "size_radius, or edge_metric"))
        vertex_sizes isa AbstractVector{<:Real} || throw(ArgumentError(
            "refine!: vertex_sizes must be a vector of real sizes"))
        length(vertex_sizes)==T.nreal || throw(ArgumentError(
            "refine!: vertex_sizes must hold one size per vertex " *
            "($(T.nreal) vertices, got $(length(vertex_sizes)))"))
        vsize=Float64.(vertex_sizes)
        all(s->isfinite(s) && s>0,vsize) || throw(ArgumentError(
            "refine!: vertex_sizes entries must be finite and positive"))
        vbgm=if vertex_bgm===nothing
            copy(vsize)
        else
            vertex_bgm isa AbstractVector{<:Real} || throw(ArgumentError(
                "refine!: vertex_bgm must be a vector of real sizes"))
            length(vertex_bgm)==T.nreal || throw(ArgumentError(
                "refine!: vertex_bgm must hold one size per vertex " *
                "($(T.nreal) vertices, got $(length(vertex_bgm)))"))
            bg=Float64.(vertex_bgm)
            # Background entries may be Inf (no constraint); NaN or
            # non-positive values are invalid.
            all(s->!isnan(s) && s>0,bg) || throw(ArgumentError(
                "refine!: vertex_bgm entries must be positive"))
            bg
        end
        gsizes=_GmshVertexSizes(vsize,vbgm,bgm_size,_gmsh_surface_trace)
    end
    # Upstream's perpendicular-distance test (`d4 < .4·LL`) applies to shell
    # edges whose endpoints both live on model vertices/curves
    # (`onWhat()->dim() != 2`), not on the triangle interior — every vertex
    # of a constrained or embedded segment qualifies, plus any caller-added
    # `model_vertices` (embedded points). Steiner vertices never qualify.
    onmodel=nothing
    if gmsh_insertion
        onmodel=BitSet()
        for key in Iterators.flatten((T.seg,T.internal))
            push!(onmodel,key[1]);push!(onmodel,key[2])
        end
        if model_vertices!==nothing
            model_vertices isa Bool && throw(ArgumentError(
                "refine!: model_vertices must not be Bool"))
            for v in model_vertices
                (v isa Integer && !(v isa Bool) && 1<=v<=T.nreal) || throw(ArgumentError(
                    "refine!: model_vertices entry $v is not a vertex of the triangulation"))
                push!(onmodel,Int32(v))
            end
        end
    elseif model_vertices!==nothing
        throw(ArgumentError(
            "refine!: model_vertices requires gmsh_insertion=true"))
    end
    llsrc=size_radius===nothing ? size : size_radius
    circle_test=gmsh_algorithm===:legacy ? _in_circumcircle :
                _GmshSurfaceCircleTest(_gmsh_surface_trace)
    queue=gmsh_algorithm===:legacy ? nothing : _gmsh_queue_init(
        T,interior,skipped,gsizes,gmsh_algorithm,gmsh_extend_boundary,
        numbers,vertex_high_water)
    # The native Delaunay/Frontal queue has its own loop. In this function
    # the queue, the sizes and the trace are each `nothing` or a record, and
    # the loop below serves every combination, so each step boxed the sizes
    # record, the shell resolver and the keyword tuple of the accept test.
    queue===nothing || return _refine_gmsh_queue!(T,queue,gsizes,
        _gmsh_surface_trace,circle_test,interior,skipped,onmodel,pointids,
        gmsh_algorithm,gmsh_extend_boundary,nsteps,return_vertex_numbers)
    encpending=gmsh_insertion ? nothing : _enc_candidates(T)
    diskidx=gmsh_insertion ? nothing : _DiskIndex(T)
    workspace=(cavity=Int32[],incav=Set{Int32}(),
        boundary=Tuple{Int32,Int32,Int32}[],stack=Int32[],
        spoke=Dict{Int32,Tuple{Int32,Int32}}())
    steiner_cells=Int32[]
    for _ in 1:nsteps
        # (1) split an encroached subsegment, if any — Gmsh mode never does:
        # `insertVertexB` preserves boundary edges and rejects the point.
        enc = encpending===nothing ? nothing : _find_encroached!(T,encpending)
        if enc !== nothing
            _split_subsegment!(T, enc[1], enc[2], interior,pointids,
                encpending,workspace,steiner_cells,diskidx)
            continue
        end
        # (2) pick a triangle that violates the angle/area/size criteria
        t,active_edge=queue===nothing ?
            (_find_bad(T,interior,B,area,size,edge_metric,size_radius,
                       gmsh_insertion ? skipped : nothing,gsizes),0) :
            _gmsh_queue_select!(queue,T,interior,skipped,gsizes,
                                gmsh_algorithm,gmsh_extend_boundary)
        if t==0
            if queue!==nothing && _gmsh_surface_second_pass!(
                    _gmsh_surface_trace,T,interior,skipped)
                queue=_gmsh_queue_init(T,interior,skipped,gsizes,
                    gmsh_algorithm,gmsh_extend_boundary,
                    queue.vertex_numbers,queue.vertex_high_water)
                continue
            end
            _assert_operable(T,"refine! result")
            return _gmsh_surface_insertion_result(interior,queue,return_vertex_numbers)
        end
        a,b,c=_gmsh_surface_triangle_nodes(T,t,_gmsh_surface_trace)
        candidate=gmsh_algorithm===:frontal ?
            _gmsh_frontal_point(T,t,active_edge,gsizes,gmsh_extend_boundary) :
            gmsh_algorithm===:delaunay ?
                _gmsh_surface_delaunay_point(T,a,b,c,_gmsh_surface_trace) :
                _circumcenter2(_pt(T,a),_pt(T,b),_pt(T,c))
        if candidate===nothing
            push!(skipped,_trikey(T,t))
            continue
        end
        cc=candidate
        if gmsh_insertion
            # Upstream `insertAPoint`: the point is placed first (the exact
            # predicates need its coordinates), the cavity grows from `worst`
            if false && circle_test isa _GmshSurfaceCircleTest
                # recurFindCavityAniso's `metricb` overload: the whole cavity
                # is grown against the candidate's seed-metric, not fresh
                # per-member tensors.
                circle_test.metric[]=_gmsh_surface_metric(_gmsh_surface_trace,
                    _pt(T,a),_pt(T,b),_pt(T,c))
            end
            # while the point is strictly inside its circumcircle and
            # otherwise from the triangle actually containing it (`ptin`),
            # and `insertVertexB` then rejects on a single-triangle cavity,
            # an Euler count mismatch, a non-star-shaped cavity, or a
            # too-close shell edge — leaving `worst` out of the queue.
            key=(cc[1]==0 ? 0.0 : cc[1],cc[2]==0 ? 0.0 : cc[2])
            vid=Int32(0);ptin=Int32(0);lc1=NaN;bg=Inf
            stored_point_key=false
            number=UInt64(0)
            cavity=nothing;boundary=nothing
            ok=false
            try
                if isfinite(cc[1]) && isfinite(cc[2]) &&
                   (queue!==nothing || !haskey(pointids,key))
                    queue===nothing && gsizes!==nothing &&
                        (bg=_gmsh_bgm(gsizes,cc))
                    vid=_add_vertex!(T,cc[1],cc[2])
                    if !haskey(pointids,key)
                        pointids[key]=vid
                        stored_point_key=true
                    end
                    if circle_test(T,t,vid)
                        cavity,boundary=queue===nothing ? _delaunay_cavity(
                            T,t,vid,true;circle_test) : _gmsh_delaunay_cavity(T,t,vid,_gmsh_surface_trace)
                        ptin=_cavity_container(T,cavity,cc;native_semantics=queue!==nothing,
                                               trace=_gmsh_surface_trace)
                    else
                        tc=if queue===nothing
                            try
                                locate(T,cc[1],cc[2],vid)
                            catch err
                                err isa InterruptException && rethrow()
                                Int32(0)
                            end
                        else
                            _gmsh_locate_surface(T,cc,interior,t)
                        end
                        if tc!=0 && tc<=length(interior) && interior[tc] &&
                           !_is_ghost_tri(T,tc)
                            ptin=tc
                            cavity,boundary=queue===nothing ? _delaunay_cavity(
                                T,ptin,vid,true;circle_test) : _gmsh_delaunay_cavity(T,ptin,vid,_gmsh_surface_trace)
                        end
                    end
                    if ptin!=0 && gsizes!==nothing
                        # Native MFaceVertex allocation and BGM evaluation occur
                        # only after finding a containing actual Surface triangle.
                        # A rejected insertion still consumes its birth label.
                        if queue!==nothing
                            number=_gmsh_next_vertex_number!(queue)
                            bg=_gmsh_bgm(gsizes,cc;allow_failure=false)
                        end
                        ta,tb,td=_gmsh_surface_triangle_nodes(T,ptin,_gmsh_surface_trace)
                        w=queue===nothing ?
                            _barycentric2(_pt(T,ta),_pt(T,tb),_pt(T,td),cc) :
                            _gmsh_barycentric2(_pt(T,ta),_pt(T,tb),_pt(T,td),cc)
                        lc1 = w===nothing ? NaN :
                            w[1]*gsizes.vsize[ta]+w[2]*gsizes.vsize[tb]+
                            w[3]*gsizes.vsize[td]
                    end
                end
                if ptin!=0 && gsizes!==nothing && isfinite(lc1) && lc1>0
                    _gmsh_surface_trace_children!(_gmsh_surface_trace,T,cavity,boundary,
                        vid,gsizes.vsize,gsizes.vbgm,lc1,bg)
                end
                ok = ptin!=0 &&
                     (gsizes===nothing || (isfinite(lc1) && lc1>0)) &&
                     _gmsh_cavity_accept(T,cavity,boundary,cc,onmodel,
                         queue===nothing ? _ShellLL(T,cc,llsrc,gsizes,lc1,bg) :
                                           _GmshShellLL(gsizes,lc1,bg);
                         native_semantics=queue!==nothing,
                         trace=_gmsh_surface_trace,
                         verify_star_shapeness=gmsh_algorithm!==:delaunay)
            finally
                # Candidate evaluation has not changed topology. Roll back
                # its coordinate on rejection and on callback/geometry errors.
                if !ok && vid!=0
                    pop!(T.x);pop!(T.y);pop!(T.vtri);T.nreal-=1
                    stored_point_key && delete!(pointids,key)
                end
            end
            if !ok
                # `forceRadius(0)`/`forceRadius(-1)`: drop the point, keep the
                # triangle out of the queue.
                push!(skipped,_trikey(T,t))
                _gmsh_surface_trace isa _GmshSurfaceTrace &&
                    (_gmsh_surface_trace.radii[t]=ptin==0 ? 0.0 : -1.0)
                continue
            end
            # A failure past this point is a structural invariant break (a
            # partially flipped cavity cannot be undone by popping the
            # coordinate), so it propagates rather than skipping.
            for ct in cavity; _killtri!(T,ct); end
            newt=Int32[]
            _retriangulate_cavity!(T,boundary,vid,newt)
            _gmsh_surface_trace isa _GmshSurfaceTrace && gsizes!==nothing &&
                _gmsh_surface_trace_bind!(_gmsh_surface_trace,newt)
            for nt in newt; _setflag!(interior,nt,true); end
            gsizes===nothing ||
                (push!(gsizes.vsize,lc1);push!(gsizes.vbgm,bg))
            queue===nothing || push!(queue.vertex_numbers,number)
            _gmsh_surface_trace===nothing || push!(_gmsh_surface_trace.world,
                _gmsh_surface_trace.lift(cc...))
            queue===nothing || _gmsh_queue_update!(
                queue,T,newt,interior,skipped,gsizes,
                gmsh_algorithm,gmsh_extend_boundary)
            continue
        end
        # (3) if the circumcenter encroaches subsegments, split those instead
        sp = _encroached_by_point(T, cc, diskidx)
        if sp !== nothing
            _split_subsegment!(T, sp[1], sp[2], interior,pointids,
                encpending,workspace,steiner_cells,diskidx)
            continue
        end
        # (4) insert the circumcenter (constrained); skip if it falls outside the domain
        pa=_pt(T,a);pb=_pt(T,b);pc=_pt(T,c)
        fallback=(pa[1]/3+pb[1]/3+pc[1]/3,pa[2]/3+pb[2]/3+pc[2]/3)
        _insert_steiner!(T, cc, interior,pointids;fallback=fallback,
            encpending,workspace,newt=steiner_cells)
    end
    enc = encpending===nothing ? nothing : _find_encroached!(T,encpending)
    T.bad_scan_from=Int32(1)
    _reset_bad_pending!(T)
    bad=queue===nothing ? _find_bad(T,interior,B,area,size,edge_metric,
        size_radius,gmsh_insertion ? skipped : nothing,gsizes) :
        first(_gmsh_queue_select!(queue,T,interior,skipped,gsizes,
                                  gmsh_algorithm,gmsh_extend_boundary))
    if enc===nothing&&bad==0
        _assert_operable(T,"refine! result")
        return _gmsh_surface_insertion_result(interior,queue,return_vertex_numbers)
    end
    remaining = enc === nothing ? "a triangle still violates a quality/area/size bound" :
                                  "constrained segment $(enc) remains encroached"
    throw(ErrorException("refine!: reached maxsteps=$maxsteps before convergence; $remaining"))
end

# Sorted vertex triple identifying a triangle independent of its storage slot
# (slots recycle through `T.freelist` during refinement).
@inline function _trikey(T,t)
    a=_vert(T,t,1);b=_vert(T,t,2);c=_vert(T,t,3)
    a>b && ((a,b)=(b,a))
    b>c && ((b,c)=(c,b))
    a>b && ((a,b)=(b,a))
    return (a,b,c)
end

# The insertion loop of the native Delaunay and Frontal-Delaunay modes
# (`refine!` with a queue): pop the worst triangle, place its candidate,
# grow the cavity, accept or retire. Every argument has one concrete type
# here, the list of new cells and the spoke table are reused across
# insertions, and the trace learns the slot of each new cell from the
# kernel, so an insertion allocates only its cavity and shell lists.
function _refine_gmsh_queue!(T::Triangulation,queue::_GmshTriangleQueue,
        gsizes::_GmshVertexSizes,trace,circle_test,interior::Vector{Bool},
        skipped::Set{NTuple{3,Int32}},onmodel::BitSet,
        pointids::Dict{NTuple{2,Float64},Int32},algorithm::Symbol,
        extend_boundary::Bool,nsteps::Int,return_vertex_numbers::Bool)
    newt=Int32[]
    workspace=(spoke=Dict{Int32,Tuple{Int32,Int32}}(),)
    cavity_workspace=_GmshCavityWorkspace()
    for _ in 1:nsteps
        t,active_edge=_gmsh_queue_select!(queue,T,interior,skipped,gsizes,
                                          algorithm,extend_boundary)
        if t==0
            if _gmsh_surface_second_pass!(trace,T,interior,skipped)
                queue=_gmsh_queue_init(T,interior,skipped,gsizes,
                    algorithm,extend_boundary,
                    queue.vertex_numbers,queue.vertex_high_water)
                continue
            end
            _assert_operable(T,"refine! result")
            return _gmsh_surface_insertion_result(interior,queue,return_vertex_numbers)
        end
        a,b,c=_gmsh_surface_triangle_nodes(T,t,trace)
        candidate=algorithm===:frontal ?
            _gmsh_frontal_point(T,t,active_edge,gsizes,extend_boundary) :
            _gmsh_surface_delaunay_point(T,a,b,c,trace)
        # insertAPoint's `metricb`: on a curved chart every cavity test of
        # this candidate reads the seed cell's tensor.
        seed=_gmsh_seed_metric(trace,T,a,b,c)
        circle_test.metric[]=seed
        if candidate===nothing || (algorithm===:frontal &&
                                   !_gmsh_surface_candidate_inside(trace,candidate))
            push!(skipped,_trikey(T,t))
            continue
        end
        cc=candidate
        # Upstream `insertAPoint`: the point is placed first (the exact
        # predicates need its coordinates), the cavity grows from `worst`
        # while the point is strictly inside its circumcircle and otherwise
        # from the triangle actually containing it (`ptin`), and
        # `insertVertexB` then rejects on a single-triangle cavity, an Euler
        # count mismatch, a non-star-shaped cavity, or a too-close shell
        # edge — leaving `worst` out of the queue.
        key=(cc[1]==0 ? 0.0 : cc[1],cc[2]==0 ? 0.0 : cc[2])
        vid=Int32(0);ptin=Int32(0);lc1=NaN;bg=Inf
        stored_point_key=false
        number=UInt64(0)
        cavity=nothing;boundary=nothing
        ok=false
        try
            if isfinite(cc[1]) && isfinite(cc[2])
                vid=_add_vertex!(T,cc[1],cc[2])
                if !haskey(pointids,key)
                    pointids[key]=vid
                    stored_point_key=true
                end
                if circle_test(T,t,vid)
                    cavity,boundary=_gmsh_delaunay_cavity(T,t,vid,trace,seed;
                        workspace=cavity_workspace)
                    ptin=_cavity_container(T,cavity,cc;native_semantics=true,
                                           trace=trace)
                else
                    tc=_gmsh_locate_surface(T,cc,interior,t)
                    if tc!=0 && tc<=length(interior) && interior[tc] &&
                       !_is_ghost_tri(T,tc)
                        ptin=tc
                        cavity,boundary=_gmsh_delaunay_cavity(T,ptin,vid,trace,seed;
                            workspace=cavity_workspace)
                    end
                end
                if ptin!=0
                    # Native MFaceVertex allocation and BGM evaluation occur
                    # only after finding a containing actual Surface triangle.
                    # A rejected insertion still consumes its birth label.
                    number=_gmsh_next_vertex_number!(queue)
                    bg=_gmsh_bgm(gsizes,cc;allow_failure=false)
                    ta,tb,td=_gmsh_surface_triangle_nodes(T,ptin,trace)
                    w=_gmsh_barycentric2(_pt(T,ta),_pt(T,tb),_pt(T,td),cc)
                    lc1 = w===nothing ? NaN :
                        w[1]*gsizes.vsize[ta]+w[2]*gsizes.vsize[tb]+
                        w[3]*gsizes.vsize[td]
                end
            end
            if ptin!=0 && isfinite(lc1) && lc1>0
                _gmsh_surface_trace_children!(trace,T,cavity,boundary,
                    vid,gsizes.vsize,gsizes.vbgm,lc1,bg)
            end
            ok = ptin!=0 && isfinite(lc1) && lc1>0 &&
                 _gmsh_cavity_accept(T,cavity,boundary,cc,onmodel,
                     _GmshShellLL(gsizes,lc1,bg);
                     native_semantics=true,trace=trace,
                     verify_star_shapeness=algorithm!==:delaunay)
        finally
            # Candidate evaluation has not changed topology. Roll back
            # its coordinate on rejection and on callback/geometry errors.
            if !ok && vid!=0
                pop!(T.x);pop!(T.y);pop!(T.vtri);T.nreal-=1
                stored_point_key && delete!(pointids,key)
            end
        end
        if !ok
            # `forceRadius(0)`/`forceRadius(-1)`: drop the point, keep the
            # triangle out of the queue.
            push!(skipped,_trikey(T,t))
            trace isa _GmshSurfaceTrace &&
                (trace.radii[t]=ptin==0 ? 0.0 : -1.0)
            continue
        end
        # A failure past this point is a structural invariant break (a
        # partially flipped cavity cannot be undone by popping the
        # coordinate), so it propagates rather than skipping.
        for ct in cavity; _killtri!(T,ct); end
        empty!(newt)
        _retriangulate_cavity!(T,boundary,vid,newt;workspace)
        # One new cell per shell edge, in shell order: the trace's records of
        # the candidate's children move to those slots.
        _gmsh_surface_trace_bind!(trace,newt)
        for nt in newt; _setflag!(interior,nt,true); end
        push!(gsizes.vsize,lc1);push!(gsizes.vbgm,bg)
        push!(queue.vertex_numbers,number)
        trace===nothing || push!(trace.world,trace.lift(cc...))
        _gmsh_queue_update!(queue,T,newt,interior,skipped,gsizes,
            algorithm,extend_boundary)
    end
    T.bad_scan_from=Int32(1)
    _reset_bad_pending!(T)
    bad=first(_gmsh_queue_select!(queue,T,interior,skipped,gsizes,
                                  algorithm,extend_boundary))
    if bad==0
        _assert_operable(T,"refine! result")
        return _gmsh_surface_insertion_result(interior,queue,return_vertex_numbers)
    end
    throw(ErrorException("refine!: reached maxsteps=$nsteps before convergence; a triangle still violates a quality/area/size bound"))
end

# Per-candidate LL resolver for the cavity shell sweep — a callable struct,
# not a lambda, so the per-iteration `lc1`/`bg` state is never boxed.
struct _ShellLL{Tt,S}
    T::Tt
    cc::NTuple{2,Float64}
    llsrc::S
    gsizes::Union{Nothing,_GmshVertexSizes}
    lc1::Float64
    bg::Float64
end
@inline function (s::_ShellLL)(u::Integer,v::Integer)
    s.gsizes===nothing && return _gmsh_edge_ll(s.T,u,v,s.cc,s.llsrc)
    return min(_mean_size3(s.gsizes.vsize[u],s.gsizes.vsize[v],s.lc1),
               _mean_size3(s.gsizes.vbgm[u],s.gsizes.vbgm[v],s.bg))
end

# `LL` for one candidate triangle edge — upstream evaluates the mean of the
# three vertex sizes of each new triangle `(u,v,cc)` (`ONE_THIRD * vSizes`
# in `insertVertexB`). With no size callback the edge's own length is the
# scale, matching upstream's edge-length floors.
function _gmsh_edge_ll(T,u,v,cc,llsrc)
    d3=hypot(_pt(T,v)[1]-_pt(T,u)[1],_pt(T,v)[2]-_pt(T,u)[2])
    llsrc===nothing && return d3
    values=try
        (llsrc(_pt(T,u)[1],_pt(T,u)[2]),
         llsrc(_pt(T,v)[1],_pt(T,v)[2]),
         llsrc(cc[1],cc[2]))
    catch err
        err isa InterruptException && rethrow()
        # An out-of-domain candidate has no interpolated size — upstream
        # drops it (`forceRadius(0)`); returning Inf forces the reject.
        return Inf
    end
    sizes=map(values) do raw
        raw isa Real || throw(ArgumentError(
            "refine!: size callback must return a real size (got $(typeof(raw)))"))
        value=_mesh2_float(raw,"size callback result")
        isfinite(value) && value>0 || throw(ArgumentError(
            "refine!: size callback returned invalid size $raw"))
        value
    end
    return _mean_size3(sizes...)
end

# First cavity member containing `p`, matching upstream's `ptin` search —
# barycentric membership with `invMapUV`'s 1e-8 tolerance. Ghost members can
# never contain an in-domain point.
function _cavity_container(T::Triangulation,cavity,cc;native_semantics::Bool=false,
                           trace=nothing)
    tol=1e-8
    for ct in cavity
        _is_ghost_tri(T,ct) && continue
        a,b,c=_gmsh_surface_triangle_nodes(T,ct,trace)
        w=native_semantics ? _gmsh_barycentric2(_pt(T,a),_pt(T,b),_pt(T,c),cc) :
                            _barycentric2(_pt(T,a),_pt(T,b),_pt(T,c),cc)
        w===nothing && continue
        (w[2]>=-tol && w[3]>=-tol && w[2]<=1+tol && w[3]<=1+tol &&
         w[1]>-tol) && return ct
    end
    return Int32(0)
end

# The `insertVertexB` accept test over the Delaunay cavity: reject when the
# cavity has a single triangle or reaches outside the domain (ghost member),
# when the shell count violates the Euler relation `shell == cavity + 2`,
# when the retriangulated area differs from the cavity area (not star
# shaped), or when any shell edge is too close — `d < .5·LL` to an endpoint,
# `d < .4·LL` perpendicular on a model-edge pair (both endpoints `onmodel`),
# or a degenerate new angle (`cosv < -.9999`). `llof(u,v)` resolves `LL` for
# the candidate triangle `(u,v,new)`.
function _gmsh_cavity_accept(T::Triangulation,cavity,boundary,cc,
                             onmodel,llof;native_semantics::Bool=false,
                             trace=nothing,
                             verify_star_shapeness::Bool=true)
    if native_semantics && trace!==nothing
        return _gmsh_native_trace_cavity_accept(T,cavity,boundary,cc,onmodel,
            llof,trace,verify_star_shapeness)
    end
    length(cavity)==1 && return false
    for ct in cavity
        _is_ghost_tri(T,ct) && return false
    end
    length(boundary)!=length(cavity)+2 && return false
    # All areas and distances must use one frame. Scale extreme coordinates
    # by an exact power of two so products neither overflow nor underflow;
    # the ordinary coordinate range retains its original arithmetic.
    magnitude=max(abs(cc[1]),abs(cc[2]))
    for ct in cavity, k in 1:3
        p=_pt(T,_vert(T,ct,k))
        magnitude=max(magnitude,abs(p[1]),abs(p[2]))
    end
    scale=0x1p-250<=magnitude<=0x1p250 ? 1.0 : exp2(exponent(magnitude))
    center=(cc[1]/scale,cc[2]/scale)
    area=native_semantics ? _gmsh_surface_area2 : _tri_area2
    oldv=0.0
    for ct in cavity
        oldv+=area(_scaled_pt2(T,_vert(T,ct,1),scale),
                  _scaled_pt2(T,_vert(T,ct,2),scale),
                  _scaled_pt2(T,_vert(T,ct,3),scale))
    end
    newv=0.0;tooclose=false
    for (u,v,_) in boundary
        pu=_scaled_pt2(T,u,scale);pv=_scaled_pt2(T,v,scale)
        d1=native_semantics ? sqrt((center[1]-pu[1])^2+(center[2]-pu[2])^2) :
                             hypot(center[1]-pu[1],center[2]-pu[2])
        d2=native_semantics ? sqrt((center[1]-pv[1])^2+(center[2]-pv[2])^2) :
                             hypot(center[1]-pv[1],center[2]-pv[2])
        d3=native_semantics ? sqrt((pv[1]-pu[1])^2+(pv[2]-pu[2])^2) :
                             hypot(pv[1]-pu[1],pv[2]-pu[2])
        ll=llof(u,v)/scale
        if d1==0.0 || d2==0.0
            tooclose=true
        else
            (d1<0.5*ll || d2<0.5*ll) && (tooclose=true)
            if u in onmodel && v in onmodel && d3>0
                d4=abs((pv[1]-pu[1])*(pu[2]-center[2])-
                       (pu[1]-center[1])*(pv[2]-pu[2]))/d3
                d4<0.4*ll && (tooclose=true)
            end
            (d1*d1+d2*d2-d3*d3)/(2*d1*d2)<-0.9999 && (tooclose=true)
        end
        value=area(pu,pv,center)
        native_semantics && value<1e-25 && (value=1e22)
        newv+=value
    end
    if native_semantics
        epsilon=verify_star_shapeness ? 1e-12 : 1e12
        abs(oldv-newv)<epsilon*oldv || return false
    else
        abs(oldv-newv)>1e-12*oldv && return false
    end
    tooclose && return false
    return true
end

@inline function _scaled_pt2(T,i,scale)
    p=_pt(T,i)
    return (p[1]/scale,p[2]/scale)
end

# Barycentric coordinates of `p` inside triangle (a,b,c); `nothing` for a
# degenerate triangle.
@inline function _barycentric2(a,b,c,p)
    v0x=b[1]-a[1];v0y=b[2]-a[2]
    v1x=c[1]-a[1];v1y=c[2]-a[2]
    v2x=p[1]-a[1];v2y=p[2]-a[2]
    d=muladd(v0x,v1y,-v1x*v0y)
    n2=v2x*v1y-v1x*v2y
    n3=v0x*v2y-v2x*v0y
    if !(isfinite(d) && abs(d)>=floatmin(Float64) && isfinite(n2) && isfinite(n3))
        # Exact fallback also distinguishes true degeneracy from underflow.
        R=Rational{BigInt}
        v0x=R(b[1])-R(a[1]);v0y=R(b[2])-R(a[2])
        v1x=R(c[1])-R(a[1]);v1y=R(c[2])-R(a[2])
        v2x=R(p[1])-R(a[1]);v2y=R(p[2])-R(a[2])
        exact_d=v0x*v1y-v1x*v0y
        exact_d==0 && return nothing
        w2=Float64((v2x*v1y-v1x*v2y)/exact_d)
        w3=Float64((v0x*v2y-v2x*v0y)/exact_d)
        return (1.0-w2-w3,w2,w3)
    end
    w2=n2/d
    w3=n3/d
    return (1.0-w2-w3,w2,w3)
end

# `BGM_MeshSize` for a candidate point — the background evaluator when one is
# installed, otherwise Inf so `min(lc, lcBGM)` keeps the propagated side.
# The generic legacy path permits an unavailable out-of-domain background
# value. Native Delaunay/Frontal modes evaluate only after containment and set
# allow_failure=false so actual evaluator and callback errors propagate.
function _gmsh_bgm(gsizes::_GmshVertexSizes,cc;allow_failure::Bool=true)
    gsizes.bgm===nothing && return Inf
    raw=try
        gsizes.bgm(cc[1],cc[2])
    catch err
        err isa InterruptException && rethrow()
        allow_failure || rethrow()
        return Inf
    end
    raw isa Real || throw(ArgumentError(
        "refine!: bgm_size callback must return a real size " *
        "(got $(typeof(raw)))"))
    v=_mesh2_float(raw,"bgm_size callback result")
    (isnan(v) || v<=0) && throw(ArgumentError(
        "refine!: bgm_size callback returned invalid size $raw"))
    return v
end

# Deterministic iteration order over the constraint set (a Set has none), so the
# refinement sequence — hence the output mesh — is reproducible across runs.
# The list is cached on the triangulation and rebuilt only after a constraint
# mutation; callers iterate it read-only.
function _sorted_segs(T::Triangulation)
    if !T.sorted_segs_valid
        cache=T.sorted_segs
        resize!(cache,length(T.seg)+length(T.internal))
        position=0
        for key in T.seg
            position+=1; @inbounds cache[position]=key
        end
        for key in T.internal
            position+=1; @inbounds cache[position]=key
        end
        sort!(cache)
        T.sorted_segs_valid=true
    end
    return T.sorted_segs
end

function _find_encroached(T::Triangulation)
    for (a, b) in _sorted_segs(T)
        _subseg_encroached(T, a, b) && return (a, b)
    end
    return nothing
end

function _reset_bad_pending!(T::Triangulation)
    _slotheap_empty!(T.bad_pending)
    for t in 1:length(T.alive); _slotheap_push!(T.bad_pending, t); end
    return nothing
end

# First bad triangle in slot order.  Only slots in `bad_pending` can be bad:
# every other slot was verified good by an earlier scan and has not been
# reallocated (`_newtri!`) or reclassified (segment splits) since, and
# `_needs_refine` depends only on a triangle's own (immutable) vertices, so the
# smallest bad pending slot is exactly the slot a full scan from slot 1 would
# return.  Slots found good are dropped, so the total scan cost is linear in the
# number of insertions.  (The former resume-from-lowest-changed-slot scan went
# quadratic because recycled slots from the freelist are low.)
function _find_bad(T::Triangulation, interior::Vector{Bool}, B, maxarea, sizefn,edgefn,radiusfn,
                   skipped::Union{Nothing,Set{NTuple{3,Int32}}}=nothing,
                   gsizes=nothing)
    pending=T.bad_pending
    nslots=length(T.alive)
    found=Int32(0)
    while !isempty(pending.h)
        t=Int(@inbounds pending.h[1])
        if t>nslots
            _slotheap_empty!(pending); break
        end
        @inbounds if (T.alive[t] && t <= length(interior) && interior[t] && !_is_ghost_tri(T,t)) &&
                     !(skipped!==nothing && _trikey(T,t) in skipped) &&
                     _needs_refine(T, t, B, maxarea, sizefn,edgefn,radiusfn,gsizes)
            found=Int32(t)
            break
        end
        _slotheap_popmin!(pending)
    end
    T.bad_scan_from=found==0 ? Int32(nslots+1) : found
    return found
end

# first subsegment (deterministic order) encroached by coordinate p, or nothing
function _encroached_by_point(T::Triangulation, p)
    for (a, b) in _sorted_segs(T)
        _encroaches(_pt(T,a), _pt(T,b), p) && return (a, b)
    end
    return nothing
end

# ── Diametral-disk index of the subsegments ─────────────────────────────────
# `_encroached_by_point` scanned every subsegment for every circumcenter,
# about half of a refinement with 1,600 boundary segments. A point can only
# encroach a subsegment whose diametral disk contains it, so each subsegment
# is rasterized over the padded box of its disk; a query tests the subsegments
# of its cell and of `extra` (disks spanning too many cells) and returns the
# smallest encroached key — the first one `_sorted_segs` order would reach.
# The clamped cell map is monotone, so a point outside the grid still meets
# every disk that contains it in its boundary cell.
function _DiskIndex(T::Triangulation)
    lo_x=Inf;lo_y=Inf;hi_x=-Inf;hi_y=-Inf
    @inbounds for i in 1:T.nreal
        x=T.x[i];y=T.y[i]
        x<lo_x&&(lo_x=x);x>hi_x&&(hi_x=x)
        y<lo_y&&(lo_y=y);y>hi_y&&(hi_y=y)
    end
    keys=_sorted_segs(T)
    span=max(hi_x-lo_x,hi_y-lo_y)
    n=clamp(ceil(Int,sqrt(max(length(keys),1))),1,_DISKIDX_GRID_MAX)
    inv=(isfinite(span) && span>0) ? n/span : 0.0
    isfinite(inv) || (inv=0.0)
    inv==0.0 && (n=1)
    index=_DiskIndex((lo_x,lo_y),inv,n,[NTuple{2,Int32}[] for _ in 1:n*n],NTuple{2,Int32}[])
    for key in keys
        _diskidx_insert!(index,T,key)
    end
    return index
end

# Padded box of the diametral disk of (a,b): centre and radius carry a few
# ulps of rounding, the padding many times that.
@inline function _diskidx_box(T::Triangulation,a,b)
    ax,ay=_pt(T,a);bx,by=_pt(T,b)
    cx=ax/2+bx/2;cy=ay/2+by/2
    r=hypot(bx-ax,by-ay)/2
    pad=r*1e-12+16*(eps(max(abs(cx),abs(cy),r)))
    return (cx-r-pad,cy-r-pad,cx+r+pad,cy+r+pad)
end

@inline function _diskidx_range(index::_DiskIndex,box)
    n=index.n
    i0=_segidx_c(box[1],index.origin[1],index.inv,n)
    i1=_segidx_c(box[3],index.origin[1],index.inv,n)
    j0=_segidx_c(box[2],index.origin[2],index.inv,n)
    j1=_segidx_c(box[4],index.origin[2],index.inv,n)
    return i0,i1,j0,j1
end

function _diskidx_insert!(index::_DiskIndex,T::Triangulation,key::NTuple{2,Int32})
    box=_diskidx_box(T,key[1],key[2])
    if index.inv==0.0 || !all(isfinite,box)
        push!(index.extra,key);return
    end
    i0,i1,j0,j1=_diskidx_range(index,box)
    if (i1-i0+1)*(j1-j0+1)>_DISKIDX_CELL_MAXSPAN
        push!(index.extra,key);return
    end
    @inbounds for j in j0:j1, i in i0:i1
        push!(index.cells[j*index.n+i+1],key)
    end
    return
end

function _diskidx_delete!(index::_DiskIndex,T::Triangulation,key::NTuple{2,Int32})
    k=findfirst(==(key),index.extra)
    if k!==nothing
        deleteat!(index.extra,k);return
    end
    box=_diskidx_box(T,key[1],key[2])
    i0,i1,j0,j1=_diskidx_range(index,box)
    @inbounds for j in j0:j1, i in i0:i1
        cell=index.cells[j*index.n+i+1]
        k=findfirst(==(key),cell)
        k===nothing || deleteat!(cell,k)
    end
    return
end

function _encroached_by_point(T::Triangulation, p, index::_DiskIndex)
    (isfinite(p[1]) && isfinite(p[2])) || return nothing
    best=nothing
    if index.inv!=0.0
        n=index.n
        i=_segidx_c(p[1],index.origin[1],index.inv,n)
        j=_segidx_c(p[2],index.origin[2],index.inv,n)
        @inbounds for key in index.cells[j*n+i+1]
            (best===nothing || key<best) || continue
            _encroaches(_pt(T,key[1]),_pt(T,key[2]),p) && (best=key)
        end
    end
    @inbounds for key in index.extra
        (best===nothing || key<best) || continue
        _encroaches(_pt(T,key[1]),_pt(T,key[2]),p) && (best=key)
    end
    return best
end

# insert Steiner point p (a coordinate) if it lands in an interior triangle.
# The vertex is added first (so locate's SoS/ghost tests can read its coordinates),
# then undone if the point falls outside the domain — locate never mutates the
# triangulation, so the trailing vertex is safe to pop.
function _insert_steiner!(T::Triangulation,p,interior::Vector{Bool},pointids;fallback=nothing,
                          encpending::Union{Nothing,Vector{NTuple{2,Int32}}}=nothing,
                          workspace=nothing,newt::Vector{Int32}=Int32[])
    if !(isfinite(p[1])&&isfinite(p[2]))
        fallback===nothing &&
            throw(ErrorException("refine!: triangle circumcenter is not representable as a finite Float64 point"))
        return _insert_steiner!(T,fallback,interior,pointids;encpending,workspace,newt)
    end
    key=(p[1]==0 ? 0.0 : p[1],p[2]==0 ? 0.0 : p[2])
    existing=get(pointids,key,Int32(0))
    if existing!=0
        fallback===nothing &&
            throw(ErrorException("refine!: required Steiner point coincides with existing vertex $existing at Float64 resolution"))
        return _insert_steiner!(T,fallback,interior,pointids;encpending,workspace,newt)
    end
    vid = _add_vertex!(T, p[1], p[2])
    pointids[key]=vid
    # `locate` may fail on numerically degenerate cavity shells; the point is
    # uninsertable then, exactly like a landing outside the domain.
    tc = try
        locate(T, p[1], p[2], vid)
    catch err
        err isa InterruptException && rethrow()
        Int32(0)
    end
    if tc == 0 || _is_ghost_tri(T, tc) || tc > length(interior) || !interior[tc]
        pop!(T.x); pop!(T.y); pop!(T.vtri); T.nreal -= 1;delete!(pointids,key)     # undo
        fallback===nothing &&
            throw(ErrorException("refine!: no representable interior Steiner point for the selected triangle"))
        return _insert_steiner!(T,fallback,interior,pointids;encpending,workspace,newt)
    end
    empty!(newt)
    _insert_point!(T,vid;constrained=true,newtris=newt,workspace)
    for nt in newt; _setflag!(interior, nt, true); end
    encpending===nothing || _enc_push_cells!(encpending,T,newt)
    return true
end

function _mesh2_float(x::Real,name::AbstractString)
    x isa Bool && throw(ArgumentError("refine!: $name must not be Bool"))
    try
        return Float64(x)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("refine!: $name must be representable as Float64"))
    end
end

# ════════════════════════════════════════════════════════════════════════════════
# Verification helpers (CRC test suite)
# ════════════════════════════════════════════════════════════════════════════════

"""
    check_consistency(T) -> (ok::Bool, msg::String)

Structural invariants: real triangles are CCW; ghost triangles carry exactly one
`GHOST`; every neighbour link is mutual and matches on a shared *reversed* edge;
no dangling references to dead triangles.
"""
function check_consistency(T::Triangulation)
    problem=_structure_error(T)
    problem===nothing || return (false,problem)
    first_live=Int32(0);has_ghost=false
    @inbounds for t in eachindex(T.alive)
        T.alive[t] || continue
        first_live==0 && (first_live=Int32(t))
        gs = _ghost_slot(T, t)
        gs!=0 && (has_ghost=true)
        a = _vert(T,t,1); b = _vert(T,t,2); c = _vert(T,t,3)
        (a==b || b==c || a==c) && return (false, "degenerate triangle $t ($a,$b,$c)")
        if gs == 0
            orient2(_pt(T,a),_pt(T,b),_pt(T,c)) > 0 || return (false, "real triangle $t not CCW")
        end
        for k in 1:3
            s = _nbr(T, t, k)
            s == 0 && return (false, "triangle $t has an open edge (slot $k = 0)")
            T.alive[s] || return (false, "triangle $t neighbour $s dead")
            j = _nslot(T, s, t)
            j == 0 && return (false, "triangle $t→$s not mutual")
            u, w = _edge(T, t, k); u2, w2 = _edge(T, s, j)
            (u==w2 && w==u2) || return (false, "triangle $t/$s edge mismatch")
        end
    end
    if first_live!=0
        has_ghost || return (false,"live topology has no ghost boundary triangle")
        visited=falses(length(T.alive));visited[first_live]=true
        stack=Int32[first_live];reached=0
        @inbounds while !isempty(stack)
            t=pop!(stack);reached+=1
            for k in 1:3
                neighbor=_nbr(T,t,k)
                if !visited[neighbor]
                    visited[neighbor]=true;push!(stack,neighbor)
                end
            end
        end
        reached==count(T.alive) || return (false,
            "live topology is disconnected ($reached of $(count(T.alive)) triangles reachable)")
    end
    return (true, "ok")
end

"""
    is_delaunay(T) -> (ok::Bool, nviol::Int)

The defining oracle: for every live *real* triangle, no other real vertex lies
strictly inside its circumcircle (exact `incircle_sos`). Exact ⇒ a true
independent verification of the empty-circumcircle property.
"""
function is_delaunay(T::Triangulation)
    _assert_consistent(T,"is_delaunay")
    nviol = 0
    @inbounds for t in eachindex(T.alive)
        T.alive[t] || continue
        _is_ghost_tri(T, t) && continue
        a = _vert(T,t,1); b = _vert(T,t,2); c = _vert(T,t,3)
        for v in 1:T.nreal
            (v==a || v==b || v==c) && continue
            if incircle_sos(_pt(T,a),_pt(T,b),_pt(T,c),_pt(T,v), a,b,c,Int32(v)) > 0
                nviol += 1
            end
        end
    end
    return (nviol == 0, nviol)
end

"""
    is_constrained_delaunay(T) -> (ok, n_missing_constraints, n_local_violations)

Constrained-Delaunay oracle: every constrained segment is present as an edge, and
every **non-constrained** interior edge is locally Delaunay (the opposite vertex
of its neighbour is not strictly inside the triangle's circumcircle).
"""
function is_constrained_delaunay(T::Triangulation)
    _assert_consistent(T,"is_constrained_delaunay")
    missing = 0
    for constraints in (T.seg,T.internal), (a,b) in constraints
        if (@inbounds T.vtri[a]==0||T.vtri[b]==0)
            missing+=1
            continue
        end
        present=try
            _edge_between(T,a,b)[1]!=0
        catch err
            err isa InterruptException && rethrow()
            err isa ErrorException || rethrow()
            false
        end
        !present && (missing+=1)
    end
    viol = 0
    @inbounds for t in eachindex(T.alive)
        (T.alive[t] && !_is_ghost_tri(T, t)) || continue
        for k in 1:3
            nb = _nbr(T, t, k)
            (nb == 0 || _is_ghost_tri(T, nb)) && continue
            a, b = _edge(T, t, k)
            _constrained_edge(T, _skey(a, b)) && continue
            s = _vert(T, nb, _nslot(T, nb, t))
            p = _vert(T, t, k)                        # t = (p,a,b) CCW
            if incircle_sos(_pt(T,p),_pt(T,a),_pt(T,b),_pt(T,s), p,a,b,s) > 0
                viol += 1
            end
        end
    end
    return (missing == 0 && viol == 0, missing, viol)
end

end # module Mesh2D
