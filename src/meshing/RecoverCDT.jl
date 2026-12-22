"""
    RecoverCDT

General robust boundary recovery by **conforming-Delaunay refinement on the exact
kernel** — the piece that closes the one class `Mesh3D.recover_boundary` could not
mesh: a **non-star + reflex** polyhedron (the twisted prism).

`recover_boundary_cdt(surface)` recovers an arbitrary closed PLC surface as a
**conforming** interior tetrahedral mesh (every input facet a union of tet faces, by
exact-arithmetic conformity) or throws an explicit blocker — never a silent
non-conforming mesh (PLAN principle #4).

Algorithm (conforming Delaunay by Gabriel encroachment, Shewchuk — driven directly off
the exact 3-D Delaunay rather than a conservative diametral proxy, which is what makes it
*converge* on thin small-angle features instead of diverging):

 1. exact-Delaunay the current rational vertex set (`ExactMesh3D.delaunay3d_exact`);
 2. any crease **subsegment** that is not a Delaunay edge is encroached → split at its
    exact rational **midpoint**;
 3. once all creases are present, any Delaunay **edge that pierces a coplanar region's
    interior** means that facet-region is not yet recovered → insert the **exact rational
    point where that edge crosses the region plane** (a Steiner point exactly on the facet);
 4. repeat until no crease is missing and no edge pierces a region, and every
    region triangle's sample points are covered by a coplanar Delaunay face
    (uncovered triangles get their exact centroid as a facet Steiner point);
 5. carve the exterior (flood-fill from convex-hull boundary faces across
    non-constraint faces — faces not lying inside an input facet) and keep each
    unreached tet component whose centroids vote majority-inside, then pass an
    **exact `Rational{BigInt}` conformity certificate** (crease edges present,
    no edge pierces a region, every boundary face lies in the surface,
    per-region exact projected area matches) — accept only if it passes.

All Steiner coordinates are exact `Rational{BigInt}` (midpoints / edge–plane
intersections of rational points), so they stay exactly on-feature — impossible with a
Float64 kernel. Verified conforming (exact volume + area) on box, genus-1 tunnel, hollow
shell, faceted cylinder, and the **twisted (non-star+reflex) prism**.
"""
module RecoverCDT

using ..ExactMesh3D: delaunay3d_exact,DEFAULT_MAX_TETS,
                     DEFAULT_MAX_WORK_TETS,DEFAULT_MAX_PREDICATE_TESTS
using ..MeshTypes: Mesh, validate, is_closed_manifold, boundary_faces, triangle_area,
                   node, ntris, ntets, nnodes, tet_volume
using ..PipelineSupport: PIPELINE_DEFAULT_MAX_NODES
import ..Mesh3D
import ..Mesh2D
import ..MeshTypes

export recover_boundary_cdt, recover_constrained_cdt, recover_partition_cdt, mesh_sized_cdt

const RB = Rational{BigInt}
const RBv = NTuple{3,RB}
const _DEFAULT_MAX_FACETS = 1_000_000
const _DEFAULT_MAX_RECOVERY_TESTS = 100_000_000
# `maxpts=0` (the public default) resolves the Steiner-point budget against the
# input vertex count: dense curved PLCs legitimately need a multiple of their
# vertex count in crease-split/pierce/coverage points — the t13 remeshed
# aneurysm (1233 vertices / 2470 facets / 1436 regions) converges at ~5.1×
# (6238 points) and was rejected by the flat 6000 cap.  Eight times input
# vertices keeps the bound proportional so a small pathological PLC still
# stops quickly; explicit `maxpts` values remain literal hard caps.
const _AUTO_MAXPTS_FACTOR = 8
@inline _auto_maxpts(n0::Int) = max(6000, _AUTO_MAXPTS_FACTOR * n0)

struct _RecoveryLimits
    iterations::Int
    points::Int
    facets::Int
    tets::Int
    work_tets::Int
    predicate_tests::Int
    recovery_tests::Int
end

# Resolve the `maxpts=0` auto sentinel into a concrete bound once the
# deduplicated input size is known; explicit limits pass through unchanged.
function _resolve_recovery_limits(limits::_RecoveryLimits, n0::Int)
    limits.points != 0 && return limits
    return _RecoveryLimits(limits.iterations, _auto_maxpts(n0), limits.facets,
        limits.tets, limits.work_tets, limits.predicate_tests,
        limits.recovery_tests)
end

mutable struct _RecoveryBudget
    remaining::Int
    limit::Int
    caller::String
end

@inline function _consume_recovery_test!(budget::_RecoveryBudget)
    budget.remaining>0 || throw(ArgumentError(
        "$(budget.caller): exact PLC recovery work exceeds " *
        "max_recovery_tests=$(budget.limit); increase max_recovery_tests " *
        "or simplify the PLC"))
    budget.remaining-=1
    return nothing
end

@inline function _recovery_limit(value,caller::AbstractString,name::AbstractString;
                                 minimum::Int=0,maximum::Int=typemax(Int))
    value isa Integer || throw(ArgumentError("$caller: $name must be an integer"))
    value isa Bool && throw(ArgumentError("$caller: $name must not be Bool"))
    minimum<=value<=maximum || throw(ArgumentError(
        "$caller: $name must lie in $minimum:$maximum (got $value)"))
    return Int(value)
end

function _recovery_limits(caller::AbstractString;
                          maxiter=2000,maxpts=0,
                          max_facets=_DEFAULT_MAX_FACETS,
                          max_tets=DEFAULT_MAX_TETS,
                          max_work_tets=DEFAULT_MAX_WORK_TETS,
                          max_predicate_tests=DEFAULT_MAX_PREDICATE_TESTS,
                          max_recovery_tests=_DEFAULT_MAX_RECOVERY_TESTS)
    iterations=_recovery_limit(maxiter,caller,"maxiter";minimum=1)
    points=maxpts==0 ? 0 : _recovery_limit(maxpts,caller,"maxpts";minimum=4,
                           maximum=Int(typemax(Int32)))
    facets=_recovery_limit(max_facets,caller,"max_facets";minimum=4,
                           maximum=Int(typemax(Int32)))
    tets=_recovery_limit(max_tets,caller,"max_tets";minimum=1,
                         maximum=Int(typemax(Int32)))
    work_tets=_recovery_limit(max_work_tets,caller,"max_work_tets";minimum=1,
                              maximum=Int(typemax(Int32)))
    predicate_tests=_recovery_limit(max_predicate_tests,caller,
                                    "max_predicate_tests";minimum=1)
    recovery_tests=_recovery_limit(max_recovery_tests,caller,
                                   "max_recovery_tests";minimum=1)
    return _RecoveryLimits(iterations,points,facets,tets,work_tets,
                           predicate_tests,recovery_tests)
end

function _partition_facet_count(surfaces,limit::Int,caller::AbstractString)
    total=0
    for (region,surface) in enumerate(surfaces)
        surface isa Mesh || throw(ArgumentError(
            "$caller: region $region must be a Mesh"))
        count=size(surface.tris,2)
        count<=limit-total || throw(ArgumentError(
            "$caller: input facets exceed max_facets=$limit; increase " *
            "max_facets or simplify the PLC collection"))
        total+=count
    end
    return total
end

@inline rsub(a,b)=(a[1]-b[1],a[2]-b[2],a[3]-b[3])
@inline radd(a,b)=(a[1]+b[1],a[2]+b[2],a[3]+b[3])
@inline rdot(a,b)=a[1]*b[1]+a[2]*b[2]+a[3]*b[3]
@inline rcross(a,b)=(a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],a[1]*b[2]-a[2]*b[1])
@inline rscale(a,s)=(a[1]*s,a[2]*s,a[3]*s)
@inline rsign(x)=x>0 ? 1 : (x<0 ? -1 : 0)
@inline det3(a,b,c)=a[1]*(b[2]*c[3]-b[3]*c[2])-a[2]*(b[1]*c[3]-b[3]*c[1])+a[3]*(b[1]*c[2]-b[2]*c[1])
@inline ekey(a,b)=a<=b ? (a,b) : (b,a)
@inline function ekey3(a,b,c)
    a>b && ((a,b)=(b,a)); b>c && ((b,c)=(c,b)); a>b && ((a,b)=(b,a))
    return (a,b,c)
end
@inline proj2(p,drop)= drop==1 ? (p[2],p[3]) : (drop==2 ? (p[1],p[3]) : (p[1],p[2]))
@inline function orient2(a,b,c)
    rsign((b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1]))
end
# exact 2D projected (unsigned) area of triangle, dropping axis `drop`
@inline function parea2(a::RBv,b::RBv,c::RBv,drop::Int)
    a2=proj2(a,drop); b2=proj2(b,drop); c2=proj2(c,drop)
    d=(b2[1]-a2[1])*(c2[2]-a2[2])-(b2[2]-a2[2])*(c2[1]-a2[1])
    (d<0 ? -d : d)//2
end

struct Plane; A0::RBv; N::RBv; drop::Int; end
mutable struct Region
    plane::Plane
    tris::Vector{NTuple{3,Int}}       # ORIGINAL facet triangles of the region
    bnd::Set{NTuple{2,Int}}           # current boundary subsegments (atomic)
    intedges::Set{NTuple{2,Int}}      # interior edges of the region's input triangulation
end
@inline side(pl::Plane, x)=rsign(rdot(pl.N, rsub(x, pl.A0)))

function pierces_region(reg::Region,pts,y,budget::_RecoveryBudget)
    drop=reg.plane.drop; y2=proj2(y,drop)
    for (a,b,c) in reg.tris
        _consume_recovery_test!(budget)
        pa=proj2(pts[a],drop); pb=proj2(pts[b],drop); pc=proj2(pts[c],drop)
        s1=orient2(pa,pb,y2); s2=orient2(pb,pc,y2); s3=orient2(pc,pa,y2)
        (s1!=0 && s2!=0 && s3!=0 && s1==s2 && s2==s3) && return true
        zc=(s1==0)+(s2==0)+(s3==0)
        if zc==1
            nz=filter(!=(0),(s1,s2,s3))
            if length(nz)==2 && nz[1]==nz[2]
                e = s1==0 ? ekey(a,b) : (s2==0 ? ekey(b,c) : ekey(c,a))
                e in reg.intedges && return true
            end
        end
    end
    false
end
# closed (inside or on boundary) point-in-region test (for boundary-in-surface certification)
function in_region_closed(reg::Region,pts,y,budget::_RecoveryBudget)
    drop=reg.plane.drop; y2=proj2(y,drop)
    for (a,b,c) in reg.tris
        _consume_recovery_test!(budget)
        pa=proj2(pts[a],drop); pb=proj2(pts[b],drop); pc=proj2(pts[c],drop)
        s1=orient2(pa,pb,y2); s2=orient2(pb,pc,y2); s3=orient2(pc,pa,y2)
        hp=(s1>0)||(s2>0)||(s3>0); hn=(s1<0)||(s2<0)||(s3<0)
        (hp && hn) || return true
    end
    false
end

function edge_pierces(reg::Region,pts,p,q,budget::_RecoveryBudget)
    _consume_recovery_test!(budget)
    pp=pts[p]; qq=pts[q]; sp=side(reg.plane,pp); sq=side(reg.plane,qq)
    (sp!=0 && sq!=0 && sp!=sq) || return (false, pp)
    num=rdot(reg.plane.N, rsub(reg.plane.A0, pp)); den=rdot(reg.plane.N, rsub(qq,pp))
    den==0 && return (false, pp)
    t=num//den
    y=(pp[1]+t*(qq[1]-pp[1]), pp[2]+t*(qq[2]-pp[2]), pp[3]+t*(qq[3]-pp[3]))
    pierces_region(reg,pts,y,budget) ? (true,y) : (false,y)
end

function dedup(surface)
    seen=Dict{NTuple{3,Float64},Int}(); pts=RBv[]; remap=zeros(Int,size(surface.coords,2))
    for i in 1:size(surface.coords,2)
        k=(surface.coords[1,i]==0 ? 0.0 : surface.coords[1,i],
           surface.coords[2,i]==0 ? 0.0 : surface.coords[2,i],
           surface.coords[3,i]==0 ? 0.0 : surface.coords[3,i]); id=get(seen,k,0)
        if id==0; push!(pts,(RB(k[1]),RB(k[2]),RB(k[3]))); id=length(pts); seen[k]=id; end
        remap[i]=id
    end
    facets=NTuple{3,Int}[]
    for f in 1:size(surface.tris,2)
        a=remap[surface.tris[1,f]];b=remap[surface.tris[2,f]];c=remap[surface.tris[3,f]]
        (a==b||b==c||a==c)&&continue; push!(facets,(a,b,c))
    end
    pts,facets
end

# Deduplicate a collection of closed surfaces into one exact point/facet registry.
# Coincident triangles (the two copies of a shared material interface) are constraints
# only once.
function dedup_partition(surfaces::AbstractVector)
    seen=Dict{NTuple{3,Float64},Int}(); pts=RBv[]
    allfacets=NTuple{3,Int}[]; facekeys=Set{NTuple{3,Int}}()
    for surface in surfaces
        remap=Vector{Int}(undef,size(surface.coords,2))
        for i in axes(surface.coords,2)
            # Canonicalise signed zero: they are the same geometric point and must not
            # become distinct exact Rational vertices.
            k=(surface.coords[1,i]==0 ? 0.0 : surface.coords[1,i],
               surface.coords[2,i]==0 ? 0.0 : surface.coords[2,i],
               surface.coords[3,i]==0 ? 0.0 : surface.coords[3,i])
            id=get(seen,k,0)
            if id==0
                push!(pts,(RB(k[1]),RB(k[2]),RB(k[3])))
                id=length(pts);seen[k]=id
            end
            remap[i]=id
        end
        for f in axes(surface.tris,2)
            tri=(remap[surface.tris[1,f]],remap[surface.tris[2,f]],remap[surface.tris[3,f]])
            q=sort(Int[tri[1],tri[2],tri[3]]);key=(q[1],q[2],q[3])
            if !(key in facekeys)
                push!(facekeys,key);push!(allfacets,tri)
            end
        end
    end
    pts,allfacets
end
mutable struct UF; p::Vector{Int}; end
uf(n)=UF(collect(1:n)); ufind(u,i)=(while u.p[i]!=i; u.p[i]=u.p[u.p[i]]; i=u.p[i]; end; i); ufunion(u,i,j)=(u.p[ufind(u,i)]=ufind(u,j))

function build_regions(pts, facets)
    nf=length(facets); e2f=Dict{NTuple{2,Int},Vector{Int}}()
    for (fi,(a,b,c)) in enumerate(facets); for e in (ekey(a,b),ekey(b,c),ekey(a,c)); push!(get!(e2f,e,Int[]),fi); end; end
    u=uf(nf)
    for (e,fs) in e2f
        length(fs)==2 || continue
        f1=facets[fs[1]]; f2=facets[fs[2]]; (p,q)=e
        w1=f1[1]; (w1==p||w1==q)&&(w1=f1[2]); (w1==p||w1==q)&&(w1=f1[3])
        w2=f2[1]; (w2==p||w2==q)&&(w2=f2[2]); (w2==p||w2==q)&&(w2=f2[3])
        det3(rsub(pts[q],pts[p]),rsub(pts[w1],pts[p]),rsub(pts[w2],pts[p]))==0 && ufunion(u,fs[1],fs[2])
    end
    comp=Dict{Int,Vector{Int}}(); for fi in 1:nf; push!(get!(comp,ufind(u,fi),Int[]),fi); end
    regions=Region[]
    for fis in sort!(collect(values(comp)); by=minimum)
        tris=[facets[fi] for fi in fis]; a,b,c=tris[1]
        A0=pts[a]; N=rcross(rsub(pts[b],pts[a]),rsub(pts[c],pts[a]))
        an=(abs(N[1]),abs(N[2]),abs(N[3])); drop = an[1]>=an[2] ? (an[1]>=an[3] ? 1 : 3) : (an[2]>=an[3] ? 2 : 3)
        inc=Dict{NTuple{2,Int},Int}()
        for (x,y,z) in tris, e in (ekey(x,y),ekey(y,z),ekey(x,z)); inc[e]=get(inc,e,0)+1; end
        bnd=Set{NTuple{2,Int}}(); intl=Set{NTuple{2,Int}}()
        for (e,ci) in inc; ci==1 ? push!(bnd,e) : push!(intl,e); end
        push!(regions, Region(Plane(A0,N,drop), tris, bnd, intl))
    end
    regions
end

# ---- conservative AABB candidate index --------------------------------------
#
# Every acceptance decision in this module is exact; this uniform grid only
# narrows the *candidate enumeration* in the O(regions × edges/faces) scans.
# Stored boxes are Float64 images of exact rational extents expanded by a
# further 2 ulps per side, so each exact box lies strictly inside its stored
# box and exact overlap ⇒ stored overlap.  The query result is therefore a
# conservative superset of the pairs the exact predicates could accept —
# the same conservative-superset argument `_raygrid` uses for its haloed
# rasterisation — and dropping never-overlapping pairs cannot change any
# accept/reject outcome.  Items whose box has a non-finite side (only
# reachable via Float64 overflow of an exact coordinate) are kept on an
# overflow list and tested against every query.

const _AABB_MAXREFS_FACTOR = 64

mutable struct _AABBGrid
    lo::Vector{NTuple{3,Float64}}     # padded Float64 box lows per item
    hi::Vector{NTuple{3,Float64}}     # padded Float64 box highs per item
    big::Vector{Int32}                # non-finite items, tested on every query
    omin::NTuple{3,Float64}
    ospan::NTuple{3,Float64}
    nx::Int; ny::Int; nz::Int
    off::Vector{Int32}                # CSR cell -> items
    items::Vector{Int32}
    seen::Vector{Int32}               # per-query dedupe stamp
    stamp::Int32
end

@inline function _box_overlap(alo, ahi, blo, bhi)
    return alo[1] <= bhi[1] && ahi[1] >= blo[1] &&
           alo[2] <= bhi[2] && ahi[2] >= blo[2] &&
           alo[3] <= bhi[3] && ahi[3] >= blo[3]
end

# Float64 box strictly containing the exact extent of `pts[i]` for `i in ids`.
# `Float64(::Rational{BigInt})` rounds to nearest (≤ ½ ulp error); the extra
# 2-ulp pad makes the stored box a strict superset of the exact extent, so an
# exact overlap always implies a stored overlap.
@inline _fpad_lo(x) = prevfloat(x, 2)
@inline _fpad_hi(x) = nextfloat(x, 2)

function _exact_points_box(pts, ids)
    xlo = Inf; ylo = Inf; zlo = Inf; xhi = -Inf; yhi = -Inf; zhi = -Inf
    for i in ids
        p = pts[i]
        x = Float64(p[1]); y = Float64(p[2]); z = Float64(p[3])
        x < xlo && (xlo = x); y < ylo && (ylo = y); z < zlo && (zlo = z)
        x > xhi && (xhi = x); y > yhi && (yhi = y); z > zhi && (zhi = z)
    end
    return (_fpad_lo(xlo), _fpad_lo(ylo), _fpad_lo(zlo)),
           (_fpad_hi(xhi), _fpad_hi(yhi), _fpad_hi(zhi))
end

@inline function _agrid_coord(q, qmin, qspan, n)
    qspan == 0 && return 0
    q <= qmin && return 0
    q >= qmin + qspan && return n - 1
    r = (q - qmin) / qspan
    (r <= 0 || isnan(r)) && return 0
    r >= 1 && return n - 1
    return floor(Int, r * n)
end

# Cell span of a box on the grid, clamped; assumes finite inputs.
@inline function _agrid_cellspan(nx, ny, nz, omin, ospan, lo, hi)
    i0 = _agrid_coord(lo[1], omin[1], ospan[1], nx)
    i1 = _agrid_coord(hi[1], omin[1], ospan[1], nx)
    j0 = _agrid_coord(lo[2], omin[2], ospan[2], ny)
    j1 = _agrid_coord(hi[2], omin[2], ospan[2], ny)
    k0 = _agrid_coord(lo[3], omin[3], ospan[3], nz)
    k1 = _agrid_coord(hi[3], omin[3], ospan[3], nz)
    return i0, i1, j0, j1, k0, k1
end

@inline function _agrid_dims(ncell, ospan)
    smax = max(ospan[1], ospan[2], ospan[3])
    d(k) = (smax > 0 && ospan[k] > 0) ?
        clamp(round(Int, ncell * ospan[k] / smax), 1, ncell) : 1
    return d(1), d(2), d(3)
end

function _aabb_grid(los::Vector{NTuple{3,Float64}},
                    his::Vector{NTuple{3,Float64}})
    length(los) == length(his) || throw(DimensionMismatch(
        "_aabb_grid: box array length mismatch"))
    n = length(los)
    big = Int32[]
    omin = (Inf, Inf, Inf); omax = (-Inf, -Inf, -Inf)
    for i in 1:n
        lo = los[i]; hi = his[i]
        if !(isfinite(lo[1]) && isfinite(lo[2]) && isfinite(lo[3]) &&
             isfinite(hi[1]) && isfinite(hi[2]) && isfinite(hi[3]))
            push!(big, Int32(i)); continue
        end
        omin = (min(omin[1], lo[1]), min(omin[2], lo[2]), min(omin[3], lo[3]))
        omax = (max(omax[1], hi[1]), max(omax[2], hi[2]), max(omax[3], hi[3]))
    end
    seen = zeros(Int32, n)
    nfin = n - length(big)
    if nfin == 0
        return _AABBGrid(los, his, big, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0),
                         1, 1, 1, Int32[1, 1], Int32[], seen, Int32(0))
    end
    ospan = (omax[1] - omin[1], omax[2] - omin[2], omax[3] - omin[3])
    for k in 1:3
        (isfinite(ospan[k]) && ospan[k] >= 0) || (ospan = Base.setindex(ospan, 0.0, k))
    end
    ncell = max(1, floor(Int, cbrt(2 * nfin)))
    # CSR storage is Int32-indexed like `_raygrid`; the ref budget keeps the
    # total rasterised references comfortably inside that range.
    maxrefs = min(Int(typemax(Int32)) - 1,
                  max(nfin, _AABB_MAXREFS_FACTOR * nfin))
    nx = ny = nz = 1
    total = 0
    while true
        nx, ny, nz = _agrid_dims(ncell, ospan)
        total = 0; fits = true
        for i in 1:n
            lo = los[i]
            (isfinite(lo[1]) && isfinite(lo[2]) && isfinite(lo[3])) || continue
            i0, i1, j0, j1, k0, k1 =
                _agrid_cellspan(nx, ny, nz, omin, ospan, lo, his[i])
            add = (i1 - i0 + 1) * (j1 - j0 + 1) * (k1 - k0 + 1)
            if add > maxrefs - total; fits = false; break; end
            total += add
        end
        (fits || ncell == 1) && break
        ncell = max(1, ncell ÷ 2)
    end
    ncells = nx * ny * nz
    cnt = zeros(Int32, ncells)
    for i in 1:n
        lo = los[i]
        (isfinite(lo[1]) && isfinite(lo[2]) && isfinite(lo[3])) || continue
        i0, i1, j0, j1, k0, k1 =
            _agrid_cellspan(nx, ny, nz, omin, ospan, lo, his[i])
        for k in k0:k1, j in j0:j1, ci in i0:i1
            cnt[(k * ny + j) * nx + ci + 1] += Int32(1)
        end
    end
    off = Vector{Int32}(undef, ncells + 1)
    off[1] = Int32(1)
    for c in 1:ncells
        off[c+1] = off[c] + cnt[c]
    end
    items = Vector{Int32}(undef, Int(off[end]) - 1)
    cur = copy(off)
    for i in 1:n
        lo = los[i]
        (isfinite(lo[1]) && isfinite(lo[2]) && isfinite(lo[3])) || continue
        i0, i1, j0, j1, k0, k1 =
            _agrid_cellspan(nx, ny, nz, omin, ospan, lo, his[i])
        for k in k0:k1, j in j0:j1, ci in i0:i1
            c = (k * ny + j) * nx + ci + 1
            items[cur[c]] = Int32(i); cur[c] += Int32(1)
        end
    end
    return _AABBGrid(los, his, big, omin, ospan, nx, ny, nz, off, items,
                     seen, Int32(0))
end

# Sorted (ascending item id) conservative candidate list: every stored box
# overlapping the query box, plus the non-finite overflow items.  `out` is a
# caller-owned buffer reused across queries.
function _aabb_candidates!(out::Vector{Int32}, g::_AABBGrid, qlo, qhi)
    empty!(out)
    g.stamp == typemax(Int32) && (fill!(g.seen, 0); g.stamp = Int32(0))
    st = (g.stamp += Int32(1))
    scanall = !(isfinite(qlo[1]) && isfinite(qlo[2]) && isfinite(qlo[3]) &&
                isfinite(qhi[1]) && isfinite(qhi[2]) && isfinite(qhi[3]))
    if !scanall
        i0, i1, j0, j1, k0, k1 =
            _agrid_cellspan(g.nx, g.ny, g.nz, g.omin, g.ospan, qlo, qhi)
        scanall = (i1 - i0 + 1) * (j1 - j0 + 1) * (k1 - k0 + 1) * 2 >
                  g.nx * g.ny * g.nz
    end
    if scanall
        for id in eachindex(g.lo)
            g.seen[id] == st && continue
            g.seen[id] = st
            _box_overlap(g.lo[id], g.hi[id], qlo, qhi) && push!(out, Int32(id))
        end
    else
        for k in k0:k1, j in j0:j1, i in i0:i1
            c = (k * g.ny + j) * g.nx + i + 1
            @inbounds for p in g.off[c]:(g.off[c+1] - Int32(1))
                id = g.items[p]
                g.seen[id] == st && continue
                g.seen[id] = st
                _box_overlap(g.lo[id], g.hi[id], qlo, qhi) && push!(out, id)
            end
        end
        for id in g.big
            g.seen[id] == st && continue
            g.seen[id] = st
            _box_overlap(g.lo[id], g.hi[id], qlo, qhi) && push!(out, id)
        end
    end
    sort!(out)
    return out
end

# Padded Float64 boxes over each planar region's input triangles.  Region
# `tris`/planes are immutable for a whole recovery run (only `bnd`/`intedges`
# mutate), so one index serves every round.
function _region_boxes(pts, regions)
    los = Vector{NTuple{3,Float64}}(undef, length(regions))
    his = similar(los)
    for (ri, reg) in enumerate(regions)
        xlo = Inf; ylo = Inf; zlo = Inf; xhi = -Inf; yhi = -Inf; zhi = -Inf
        for (a, b, c) in reg.tris, v in (a, b, c)
            p = pts[v]
            x = Float64(p[1]); y = Float64(p[2]); z = Float64(p[3])
            x < xlo && (xlo = x); y < ylo && (ylo = y); z < zlo && (zlo = z)
            x > xhi && (xhi = x); y > yhi && (yhi = y); z > zhi && (zhi = z)
        end
        los[ri] = (_fpad_lo(xlo), _fpad_lo(ylo), _fpad_lo(zlo))
        his[ri] = (_fpad_hi(xhi), _fpad_hi(yhi), _fpad_hi(zhi))
    end
    return los, his
end

_region_grid(pts, regions) = _aabb_grid(_region_boxes(pts, regions)...)

# ---- exact certification: does mesh m conform to the input surface, in exact arithmetic? ----
#
# The three O(regions × candidates) scans below enumerate their (region,
# edge/face) pairs through `_aabb_candidates!` — a pierce point / in-region
# centroid lies inside the region's exact extent, hence inside its padded
# Float64 box, so box-disjoint pairs could never pass the exact predicates.
# Every exact test runs on the surviving candidates unchanged.
# The first `nouter` regions are the surface; the others are facets in the volume, and
# `needed` are the rows of points that must be nodes.
function certify_exact(m::Mesh,pts::Vector{RBv},regions,nouter::Int,needed,seg2regs,
                       budget::_RecoveryBudget,
                       regidx::_AABBGrid=_region_grid(pts,regions))
    v=validate(m); v.ok || return (false, "invalid mesh: "*join(v.messages,"; "))
    is_closed_manifold(m) || return (false, "not closed manifold")
    key2pid=Dict{NTuple{3,Float64},Int}()
    for i in 1:length(pts)
        k=(Float64(pts[i][1]),Float64(pts[i][2]),Float64(pts[i][3]))
        (isfinite(k[1])&&isfinite(k[2])&&isfinite(k[3])) ||
            return (false,"exact point $i is not finite in Float64 output coordinates")
        haskey(key2pid,k) && key2pid[k]!=i &&
            return (false,"distinct exact points $(key2pid[k]) and $i collide in Float64 output coordinates")
        key2pid[k]=i
    end
    mid=Vector{Int}(undef, size(m.coords,2))
    for i in 1:size(m.coords,2)
        k=(m.coords[1,i],m.coords[2,i],m.coords[3,i])
        haskey(key2pid,k) || return (false,"mesh node $i has no exact-rational preimage")
        mid[i]=key2pid[k]
    end
    E=Set{NTuple{2,Int}}()
    for t in 1:ntets(m)
        vs=(mid[m.tets[1,t]],mid[m.tets[2,t]],mid[m.tets[3,t]],mid[m.tets[4,t]])
        for i in 1:4,j in i+1:4; push!(E,ekey(vs[i],vs[j])); end
    end
    for e in keys(seg2regs)
        (e in E) || return (false,"crease subsegment $e not a tet edge")
    end
    nodes=Set{Int}(v for e in E for v in e)
    issubset(needed,nodes) || return (false,"a point of a constraint is not a node")
    buf=Int32[]
    # An edge whose exact pierce point lands inside a region overlaps that
    # region's padded box — index the sorted edge set once and let each
    # region test only its overlap candidates (region-major order retained).
    edges=sort!(collect(E))
    elos=Vector{NTuple{3,Float64}}(undef,length(edges))
    ehis=similar(elos)
    for (i,e) in enumerate(edges)
        elos[i],ehis[i]=_exact_points_box(pts,e)
    end
    eidx=_aabb_grid(elos,ehis)
    for (ri,reg) in enumerate(regions)
        for ei in _aabb_candidates!(buf,eidx,regidx.lo[ri],regidx.hi[ri])
            e=edges[ei]
            pr,_ = edge_pierces(reg,pts,e[1],e[2],budget)
            pr && return (false,"tet edge $e pierces region $ri interior")
        end
    end
    bf = first(boundary_faces(m.tets))
    for f in bf
        a=mid[f[1]]; b=mid[f[2]]; c=mid[f[3]]
        cen=rscale(radd(radd(pts[a],pts[b]),pts[c]), 1//3)
        qlo,qhi=_exact_points_box(pts,(a,b,c))
        found=false
        for ri in _aabb_candidates!(buf,regidx,qlo,qhi)
            ri<=nouter || continue
            reg=regions[ri]
            (side(reg.plane,pts[a])==0 && side(reg.plane,pts[b])==0 && side(reg.plane,pts[c])==0) || continue
            in_region_closed(reg,pts,cen,budget) && (found=true; break)
        end
        found || return (false,"boundary face ($a,$b,$c) lies outside the input surface")
    end
    # The faces in a region have exactly its area: the faces of the boundary for the
    # surface, those between two tetrahedra for a facet in the volume. A region is a
    # connected patch, so a face belongs to it by its centroid, not by its plane alone.
    got=[zero(RB) for _ in regions]
    function add!(a,b,c,range)
        qlo,qhi=_exact_points_box(pts,(a,b,c))
        cen=rscale(radd(radd(pts[a],pts[b]),pts[c]),1//3)
        for ri in _aabb_candidates!(buf,regidx,qlo,qhi)
            ri in range || continue
            reg=regions[ri]
            (side(reg.plane,pts[a])==0 && side(reg.plane,pts[b])==0 && side(reg.plane,pts[c])==0) || continue
            in_region_closed(reg,pts,cen,budget) && (got[ri]+=parea2(pts[a],pts[b],pts[c],reg.plane.drop))
        end
    end
    for f in bf;add!(mid[f[1]],mid[f[2]],mid[f[3]],1:nouter);end
    if length(regions)>nouter
        outside=Set(bf)
        for f in unique(Mesh3D._sorted_tet_faces(m.tets))
            f in outside || add!(mid[f[1]],mid[f[2]],mid[f[3]],nouter+1:length(regions))
        end
    end
    for (ri,reg) in enumerate(regions)
        want=sum(parea2(pts[a],pts[b],pts[c],reg.plane.drop) for (a,b,c) in reg.tris;init=zero(RB))
        want==got[ri] || return (false,"region $ri exact area mismatch: want $(Float64(want)) got $(Float64(got[ri]))")
    end
    return (true,"conforming (exact)")
end

# Assemble the kept working tets (indices into `etets`, chosen by the carving
# classification in `_recover`) into the output Float64 mesh.  Exact point
# images are checked for collisions so the certificate can map every mesh node
# back to its rational preimage.
function _finalize(pts,etets,keep,tet_limit::Int,caller::AbstractString)
    coordsF=_float_coords(pts,caller)
    length(keep)<=tet_limit || throw(ArgumentError(
        "$caller: output tetrahedra exceed max_tets=$tet_limit; " *
        "increase max_tets or reduce the PLC"))
    isempty(keep) && throw(ErrorException("$caller: the carved interior is empty"))
    tetM=Matrix{Int32}(undef,4,length(keep))
    for (j,ti) in enumerate(keep)
        t=etets[ti]
        tetM[1,j]=Int32(t[1]);tetM[2,j]=Int32(t[2]);tetM[3,j]=Int32(t[3]);tetM[4,j]=Int32(t[4])
    end
    Mesh(coordsF; tets=tetM)
end

function _float_coords(pts,caller::AbstractString)
    length(pts)<=typemax(Int32) ||
        throw(ArgumentError("$caller: output node count exceeds Int32"))
    coords=Matrix{Float64}(undef,3,length(pts));seen=Dict{NTuple{3,Float64},Int}()
    for i in eachindex(pts)
        p=(Float64(pts[i][1]),Float64(pts[i][2]),Float64(pts[i][3]))
        (isfinite(p[1])&&isfinite(p[2])&&isfinite(p[3])) ||
            throw(ArgumentError("$caller: exact point $i cannot be represented by finite Float64 output"))
        haskey(seen,p) && throw(ArgumentError(
            "$caller: distinct exact points $(seen[p]) and $i collapse to one Float64 coordinate"))
        seen[p]=i;coords[1,i]=p[1];coords[2,i]=p[2];coords[3,i]=p[3]
    end
    coords
end

function _partition_tets_float(pts,limits::_RecoveryLimits;seed::Int=1,
                               exact_first::Bool=true)
    caller="recover_partition_cdt"
    coords=_float_coords(pts,caller)
    # Exact rational images of the Float64 coordinates actually emitted.  The
    # returned topology is certified by `validate` on those Float64 rows (its
    # sign comes from the exact `orient3` predicate), so each tet's orientation
    # and flatness must be judged on `fpts` — the exact determinant of the
    # output coordinates — and not on the arbitrary-rational preimage `pts`.
    # Recovery Steiner vertices sit ~1 ulp off their Float64 images; on a
    # near-flat tet the two determinants can disagree in sign (and exact-flat
    # preimages can image nonzero), so orienting by `pts` both manufactured
    # negatively-oriented output cells and voided attempts on tets that are
    # positive in the coordinate system the certificate checks.
    fpts=RBv[(RB(coords[1,i]),RB(coords[2,i]),RB(coords[3,i])) for i in axes(coords,2)]
    lastreason="no triangulation attempted"
    # First use the exact kernel on the bounded-size dyadic Float64 images.  Unlike
    # repeatedly feeding it arbitrary intersection rationals, operand sizes cannot
    # grow from one recovery iteration to the next; its completeness gate also avoids
    # the physically flat cells possible in the ghost-based Float kernel.  On highly
    # cospherical inputs the exact insphere degeneracies can still exhaust memory,
    # so recovery loops whose own certificates stay exact may pass exact_first=false
    # and let the Float trials below (all verified on the exact preimage) choose the
    # topology directly.
    function dyadic_attempt()
        try
            candidate=delaunay3d_exact(
                fpts;max_points=limits.points==0 ? _auto_maxpts(length(pts)) :
                    limits.points,max_tets=limits.work_tets,
                max_work_tets=limits.work_tets,
                max_predicate_tests=limits.predicate_tests)
            etets=NTuple{4,Int}[];used=falses(length(pts));flat=false
            for q0 in candidate
                q=q0;s=det3(rsub(fpts[q[2]],fpts[q[1]]),rsub(fpts[q[3]],fpts[q[1]]),rsub(fpts[q[4]],fpts[q[1]]))
                if s==0;flat=true;break;end
                s<0&&(q=(q[1],q[2],q[4],q[3]))
                push!(etets,q);for v in q;used[v]=true;end
            end
            if !flat&&!isempty(etets)&&all(used)
                tm=Matrix{Int32}(undef,4,length(etets))
                for (j,t) in enumerate(etets),i in 1:4;tm[i,j]=Int32(t[i]);end
                diag=validate(Mesh(coords;tets=tm))
                diag.ok&&return etets
                lastreason="dyadic-exact topology was invalid — "*join(diag.messages,"; ")
            elseif flat
                lastreason="dyadic-exact topology contained a tetrahedron flat in the exact preimage"
            else
                lastreason="dyadic-exact topology was empty or incomplete"
            end
        catch err
            err isa InterruptException&&rethrow()
            err isa ArgumentError&&rethrow()
            # A GMP/bignum allocation failure inside the exact kernel must not
            # kill the run — degrade to the bounded Float insertion trials.
            (err isa ErrorException || err isa ReadOnlyMemoryError ||
             err isa OutOfMemoryError)||rethrow()
            try
                lastreason="dyadic-exact topology failed — "*sprint(showerror,err)
            catch
                lastreason="dyadic-exact topology failed"
            end
        end
        return nothing
    end
    if exact_first
        r=dyadic_attempt();r!==nothing&&return r
    end
    # The unperturbed topology is preferred.  Cospherical/coplanar Float inputs can
    # make its SoS connectivity physically flat, so bounded deterministic insertion-
    # order trials use the kernel's coordinate perturbation only to choose a topology;
    # all vertices and every acceptance predicate remain the unperturbed exact points.
    for attempt in 0:16
        perturb=attempt!=0;trialseed=attempt==0 ? seed : seed+attempt-1
        try
            T=Mesh3D.delaunay3d(collect(coords[1,:]),collect(coords[2,:]),collect(coords[3,:]);
                                rng_seed=trialseed,perturb=perturb)
            etets=NTuple{4,Int}[];used=falses(length(pts));flat=false
            for ti in eachindex(T.alive)
                (T.alive[ti]&&!Mesh3D._is_ghost_tet(T,ti))||continue
                q=(Int(Mesh3D._vert(T,ti,1)),Int(Mesh3D._vert(T,ti,2)),
                   Int(Mesh3D._vert(T,ti,3)),Int(Mesh3D._vert(T,ti,4)))
                s=det3(rsub(fpts[q[2]],fpts[q[1]]),rsub(fpts[q[3]],fpts[q[1]]),rsub(fpts[q[4]],fpts[q[1]]))
                if s==0;flat=true;break;end
                s<0&&(q=(q[1],q[2],q[4],q[3]))
                length(etets)<limits.work_tets || throw(ArgumentError(
                    "$caller: topology tetrahedra exceed max_work_tets=$(limits.work_tets)"))
                push!(etets,q);for v in q;used[v]=true;end
            end
            flat&&(lastreason="attempt $attempt contained an exactly flat tetrahedron";continue)
            isempty(etets)&&(lastreason="attempt $attempt produced no tetrahedra";continue)
            all(used)||(lastreason="attempt $attempt omitted $(count(!,used)) exact points";continue)
            tm=Matrix{Int32}(undef,4,length(etets))
            for (j,t) in enumerate(etets),i in 1:4;tm[i,j]=Int32(t[i]);end
            diag=validate(Mesh(coords;tets=tm))
            if diag.ok;return etets;end
            lastreason="attempt $attempt was invalid — "*join(diag.messages,"; ")
        catch err
            err isa InterruptException&&rethrow()
            err isa ArgumentError&&rethrow()
            err isa ErrorException||rethrow()
            lastreason="attempt $attempt failed — "*sprint(showerror,err)
        end
    end
    if !exact_first
        r=dyadic_attempt();r!==nothing&&return r
    end
    throw(ErrorException("$caller: no valid Float-assisted topology in 17 deterministic attempts; $lastreason"))
end

# Exact closed-segment containment: `p` collinear with segment (a,b) and
# between its endpoints (Rational{BigInt} arithmetic — no tolerances).
@inline function _onseg3(p,a,b)
    u=rsub(b,a);v=rsub(p,a);c=rcross(u,v)
    (c[1]==0&&c[2]==0&&c[3]==0)||return false
    for k in 1:3
        u[k]==0&&continue
        t=v[k]/u[k]
        return 0<=t<=1
    end
    return false
end

# Is the exact segment (pa,pb) covered by kept tet edges?  Walk the kept-edge
# adjacency from `pa`'s emitted node along edges lying on the segment and
# union their parameter intervals: coverage from t=0 can only come from that
# connected piece, so a dropped crease endpoint or a missing piece fails.
# (A whole input crease the prismatic extrusion legitimately subdivides — by
# axial levels or arrangement intersections — is recovered exactly by the
# covering chain, the same conformance the atomic-subsegment check certifies
# in the conforming-Delaunay path.)
function _crease_covered(pa,pb,preimage,outidx,adj)
    oa=get(outidx,pa,0);oa==0&&return false
    d=rsub(pb,pa)
    ax=d[1]!=0 ? 1 : (d[2]!=0 ? 2 : (d[3]!=0 ? 3 : 0))
    ax==0&&return false
    da=d[ax]
    ints=NTuple{2,RB}[]
    seen=Set{Int}((oa,));stack=[oa]
    while !isempty(stack)
        u=pop!(stack)
        tu=(preimage[u][ax]-pa[ax])//da
        for v in get(adj,u,Int[])
            pv=preimage[v]
            _onseg3(pv,pa,pb)||continue
            tv=(pv[ax]-pa[ax])//da
            tv==tu&&continue
            push!(ints,tu<tv ? (tu,tv) : (tv,tu))
            v in seen||(push!(seen,v);push!(stack,v))
        end
    end
    isempty(ints)&&return false
    sort!(ints;by=first)
    reach=zero(RB)
    for (s,e) in ints
        s<=reach||return false
        e>reach&&(reach=e)
        reach>=1&&return true
    end
    return reach>=one(RB)
end

function _certify_partition_exact(surfaces,m,preimage,regions,
                                  budget::_RecoveryBudget,regionpts=preimage,
                                  regidx::_AABBGrid=_region_grid(regionpts,regions))
    caller="recover_partition_cdt"
    # Every current crease subsegment must survive interior classification —
    # a segment carried only by exterior-classified tets drops out of the kept
    # boundary even though it was a Delaunay edge of the working complex.
    keptE=Set{NTuple{2,Int}}()
    for c in axes(m.tets,2)
        vs=m.tets[:,c]
        for i in 1:4,j in i+1:4
            push!(keptE,ekey(Int(vs[i]),Int(vs[j])))
        end
    end
    if regionpts===preimage
        # The conforming-Delaunay path indexes `reg.bnd` and `m.tets` in the
        # same registry: each atomic crease subsegment is itself a kept edge.
        for (ri,reg) in enumerate(regions), e in reg.bnd
            (e in keptE) || return (false,
                "region $ri boundary segment $e is not a tet edge of the kept complex")
        end
    else
        # The prismatic path indexes `reg.bnd` in the input point registry
        # (`regionpts`) while `m.tets`/`keptE` index `preimage` (the emitted
        # nodes).  Translate by exact coordinates and certify coverage: an
        # input crease spanning several axial levels or subdivided by an
        # arrangement intersection is recovered by a chain of kept edges.
        outidx=Dict{RBv,Int}(p=>i for (i,p) in enumerate(preimage))
        adj=Dict{Int,Vector{Int}}()
        for (u,v) in keptE
            push!(get!(adj,u,Int[]),v);push!(get!(adj,v,Int[]),u)
        end
        for (ri,reg) in enumerate(regions), e in reg.bnd
            _crease_covered(regionpts[e[1]],regionpts[e[2]],
                            preimage,outidx,adj) || return (false,
                "region $ri boundary segment $e is not recovered by kept tet edges")
        end
    end
    buf=Int32[]
    for r in eachindex(surfaces)
        ids=Int[t for t in axes(m.tets,2) if m.tet_tag[t]==Int32(r)]
        isempty(ids)&&return (false,"effective region $r received no tet")
        tm=m.tets[:,ids];part=Mesh(m.coords;tets=tm)
        d=validate(part;pinch_link_chi=MeshTypes._pinch_link_chi(surfaces[r],m.coords))
        d.ok||return (false,"effective region $r is not a tetrahedral manifold — "*join(d.messages,"; "))
        bf=first(boundary_faces(tm))
        for f in bf
            a=Int(f[1]);b=Int(f[2]);c=Int(f[3])
            pa=preimage[a];pb=preimage[b];pc=preimage[c]
            cen=rscale(radd(radd(pa,pb),pc),1//3)
            qlo,qhi=_exact_points_box(preimage,(a,b,c))
            found=false
            for ri in _aabb_candidates!(buf,regidx,qlo,qhi)
                reg=regions[ri]
                (side(reg.plane,pa)==0&&side(reg.plane,pb)==0&&side(reg.plane,pc)==0)||continue
                if in_region_closed(reg,regionpts,cen,budget);found=true;break;end
            end
            found||return (false,"effective region $r has boundary face ($a,$b,$c) outside every input PLC")
        end
    end
    (true,"conforming partition (exact preimage certificate)")
end

# Interior/exterior classification of the working triangulation: the same
# centroid ray-cast `_finalize_partition` applies, factored so the recovery loop
# can also test which tets — hence which crease subsegments — would survive.
function _partition_classify(surfaces,grids,bboxes,pts,etets,caller)
    keep=NTuple{4,Int}[];tags=Int32[]
    sizehint!(keep,min(length(etets),1<<20))
    sizehint!(tags,min(length(etets),1<<20))
    for t in etets
        c=((pts[t[1]][1]+pts[t[2]][1]+pts[t[3]][1]+pts[t[4]][1])/4,
           (pts[t[1]][2]+pts[t[2]][2]+pts[t[3]][2]+pts[t[4]][2])/4,
           (pts[t[1]][3]+pts[t[2]][3]+pts[t[3]][3]+pts[t[4]][3])/4)
        cf=(Float64(c[1]),Float64(c[2]),Float64(c[3]))
        (isfinite(cf[1])&&isfinite(cf[2])&&isfinite(cf[3])) ||
            throw(ArgumentError("$caller: exact tetrahedron centroid is not finite in Float64"))
        for r in eachindex(surfaces)
            lo,hi=bboxes[r]
            (lo[1]<=cf[1]<=hi[1]&&lo[2]<=cf[2]<=hi[2]&&lo[3]<=cf[3]<=hi[3]) || continue
            if Mesh3D._inside_grid(cf,grids[r])
                push!(keep,t);push!(tags,Int32(r));break
            end
        end
    end
    return keep,tags
end

function _partition_grids_bboxes(surfaces)
    grids=[Mesh3D._raygrid(s) for s in surfaces]
    bboxes=[begin
        lo=(Inf,Inf,Inf);hi=(-Inf,-Inf,-Inf)
        for i in axes(s.coords,2)
            lo=(min(lo[1],s.coords[1,i]),min(lo[2],s.coords[2,i]),min(lo[3],s.coords[3,i]))
            hi=(max(hi[1],s.coords[1,i]),max(hi[2],s.coords[2,i]),max(hi[3],s.coords[3,i]))
        end
        (lo,hi)
    end for s in surfaces]
    return grids,bboxes
end

function _finalize_partition(surfaces,pts,etets,regions,tet_limit::Int,
                             budget::_RecoveryBudget;
                             grids_bboxes=nothing,regidx=nothing)
    caller="recover_partition_cdt"
    coords=_float_coords(pts,caller)
    grids,bboxes=grids_bboxes===nothing ? _partition_grids_bboxes(surfaces) :
                                        grids_bboxes
    keep,tags=_partition_classify(surfaces,grids,bboxes,pts,etets,caller)
    length(keep)<=tet_limit || throw(ArgumentError(
        "$caller: output tetrahedra exceed max_tets=$tet_limit; " *
        "increase max_tets or simplify the PLC collection"))
    isempty(keep) && throw(ErrorException("$caller: the classified partition is empty"))
    tets=Matrix{Int32}(undef,4,length(keep))
    for (j,t) in enumerate(keep),i in 1:4;tets[i,j]=Int32(t[i]);end
    out=Mesh(coords;tets=tets,tet_tag=tags)
    diag=validate(out)
    diag.ok || throw(ErrorException("$caller: produced an invalid mesh — "*join(diag.messages,"; ")))
    counts=Dict{Int32,Int}()
    for tag in tags;counts[tag]=get(counts,tag,0)+1;end
    for r in eachindex(surfaces)
        get(counts,Int32(r),0)>0 || throw(ErrorException("$caller: effective region $r received no tet"))
    end
    ok,reason=_certify_partition_exact(surfaces,out,pts,regions,budget,pts,
        regidx===nothing ? _region_grid(pts,regions) : regidx)
    ok||throw(ErrorException("$caller: exact partition certification failed — $reason"))
    out
end

@inline _rsub2(a,b)=(a[1]-b[1],a[2]-b[2])
@inline _rcross2(a,b)=a[1]*b[2]-a[2]*b[1]
@inline _project_axis(p,ax)=ax==1 ? (p[2],p[3]) : (ax==2 ? (p[1],p[3]) : (p[1],p[2]))

function _prismatic_axis(surfaces)
    for ax in 1:3
        good=true
        for s in surfaces,f in axes(s.tris,2)
            ids=(s.tris[1,f],s.tris[2,f],s.tris[3,f])
            q=(s.coords[ax,ids[1]],s.coords[ax,ids[2]],s.coords[ax,ids[3]])
            (q[1]==q[2]&&q[2]==q[3])&&continue
            p1=_project_axis((s.coords[1,ids[1]],s.coords[2,ids[1]],s.coords[3,ids[1]]),ax)
            p2=_project_axis((s.coords[1,ids[2]],s.coords[2,ids[2]],s.coords[3,ids[2]]),ax)
            p3=_project_axis((s.coords[1,ids[3]],s.coords[2,ids[3]],s.coords[3,ids[3]]),ax)
            _rcross2(_rsub2(p2,p1),_rsub2(p3,p1))==0||(good=false;break)
        end
        good&&return ax
    end
    0
end

@inline function _on_segment2(p,a,b)
    _rcross2(_rsub2(p,a),_rsub2(b,a))==0&&
        min(a[1],b[1])<=p[1]<=max(a[1],b[1])&&min(a[2],b[2])<=p[2]<=max(a[2],b[2])
end

# Exact planar arrangement + globally conforming prism extrusion for collections of
# co-axial prismatic PLCs (boxes, slots, polygonal cylinders, and shells).  This avoids
# the small-angle nontermination of conforming-Delaunay edge splitting at a feed-through
# while retaining exact preimages for every line/plane intersection.
function _recover_prismatic_partition(surfaces,limits::_RecoveryLimits,
                                      regionpts,facets,budget::_RecoveryBudget)
    nmax=limits.points;tet_limit=limits.tets
    ax=_prismatic_axis(surfaces);ax==0&&return nothing
    dims=ax==1 ? (2,3) : (ax==2 ? (1,3) : (1,2))
    segset=Set{Tuple{NTuple{2,RB},NTuple{2,RB}}}()
    levels=RB[]
    for s in surfaces
        append!(levels,(RB(s.coords[ax,i]) for i in axes(s.coords,2)))
        for f in axes(s.tris,2)
            v=(s.tris[1,f],s.tris[2,f],s.tris[3,f])
            av=(s.coords[ax,v[1]],s.coords[ax,v[2]],s.coords[ax,v[3]])
            # Cap triangulation diagonals are not cross-section features; retaining
            # them creates artificial near-coincident intersections when a supplied
            # decimal midpoint is not the exact dyadic midpoint of its endpoints.
            (av[1]==av[2]&&av[2]==av[3])&&continue
            for (i,j) in ((1,2),(2,3),(3,1))
                a=(RB(s.coords[dims[1],v[i]]),RB(s.coords[dims[2],v[i]]))
                b=(RB(s.coords[dims[1],v[j]]),RB(s.coords[dims[2],v[j]]))
                a==b&&continue
                if isless(b,a);a,b=b,a;end
                push!(segset,(a,b))
            end
        end
    end
    segs=sort!(collect(segset));nseg=length(segs)
    nseg>0||throw(ErrorException("recover_partition_cdt: prismatic arrangement has no projected segments"))
    pairs=try Base.checked_mul(nseg,nseg-1)÷2 catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("recover_partition_cdt: projected arrangement pair count overflows Int"))
    end
    pairs<=5_000_000||throw(ArgumentError(
        "recover_partition_cdt: projected arrangement has $pairs segment pairs, exceeding the bounded exact-arrangement budget"))
    splits=Vector{Set{NTuple{2,RB}}}(undef,nseg)
    arrangement_points=Set{NTuple{2,RB}}()
    function record_point!(point)
        if !(point in arrangement_points)
            length(arrangement_points)<nmax || throw(ArgumentError(
                "recover_partition_cdt: planar arrangement points exceed maxpts=$nmax; " *
                "increase maxpts or simplify the projected interfaces"))
            push!(arrangement_points,point)
        end
        return nothing
    end
    for (i,(a,b)) in enumerate(segs)
        record_point!(a);record_point!(b)
        splits[i]=Set{NTuple{2,RB}}((a,b))
    end
    for i in 1:nseg-1,j in i+1:nseg
        a,b=segs[i];c,d=segs[j];r=_rsub2(b,a);s=_rsub2(d,c);den=_rcross2(r,s)
        if den!=0
            ca=_rsub2(c,a);t=_rcross2(ca,s)/den;u=_rcross2(ca,r)/den
            if 0<=t<=1&&0<=u<=1
                p=(a[1]+t*r[1],a[2]+t*r[2]);record_point!(p)
                push!(splits[i],p);push!(splits[j],p)
            end
        elseif _rcross2(_rsub2(c,a),r)==0
            for p in (a,b,c,d)
                if _on_segment2(p,a,b)&&_on_segment2(p,c,d)
                    record_point!(p);push!(splits[i],p);push!(splits[j],p)
                end
            end
        end
    end
    p2=NTuple{2,RB}[];pid=Dict{NTuple{2,RB},Int}()
    function getpid(p)
        get!(pid,p) do
            push!(p2,p);length(p2)
        end
    end
    atomic=Set{NTuple{2,Int}}()
    for (si,(a,b)) in enumerate(segs)
        r=_rsub2(b,a);usex=abs(r[1])>=abs(r[2])
        q=sort!(collect(splits[si]);by=p->usex ? (p[1]-a[1])/r[1] : (p[2]-a[2])/r[2])
        for k in 1:length(q)-1
            u=getpid(q[k]);v=getpid(q[k+1]);u==v&&continue
            push!(atomic,u<v ? (u,v) : (v,u))
        end
    end
    length(p2)<=nmax||throw(ArgumentError(
        "recover_partition_cdt: planar arrangement has $(length(p2)) nodes, exceeding maxpts=$nmax"))
    xs=Vector{Float64}(undef,length(p2));ys=similar(xs);fmap=Dict{NTuple{2,Float64},NTuple{2,RB}}()
    for i in eachindex(p2)
        q=(Float64(p2[i][1]),Float64(p2[i][2]))
        (isfinite(q[1])&&isfinite(q[2]))||throw(ArgumentError(
            "recover_partition_cdt: projected exact intersection is not finite in Float64"))
        haskey(fmap,q)&&fmap[q]!=p2[i]&&throw(ArgumentError(
            "recover_partition_cdt: distinct projected intersections collapse at Float64 point $q"))
        fmap[q]=p2[i];xs[i]=q[1];ys[i]=q[2]
    end
    asegs=sort!(collect(atomic));T2=Mesh2D.constrained_delaunay(xs,ys,asegs)
    m2=Mesh2D.to_mesh(T2)
    size(m2.tris,2)>0||throw(ErrorException("recover_partition_cdt: projected arrangement triangulation is empty"))
    pre2=Vector{NTuple{2,RB}}(undef,size(m2.coords,2))
    for i in eachindex(pre2)
        k=(m2.coords[1,i]==0 ? 0.0 : m2.coords[1,i],m2.coords[2,i]==0 ? 0.0 : m2.coords[2,i])
        haskey(fmap,k)||throw(ErrorException("recover_partition_cdt: 2-D triangulation introduced an unmapped point"))
        pre2[i]=fmap[k]
    end
    sort!(unique!(levels));length(levels)>=2||throw(ErrorException(
        "recover_partition_cdt: prismatic surfaces have fewer than two axial levels"))
    nv=size(m2.coords,2);nl=length(levels)
    nall=try Base.checked_mul(nv,nl) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("recover_partition_cdt: prismatic node count overflows Int"))
    end
    nall<=nmax||throw(ArgumentError(
        "recover_partition_cdt: prismatic partition needs $nall nodes, exceeding maxpts=$nmax"))
    preall=Vector{RBv}(undef,nall)
    for k in 1:nl,i in 1:nv
        q=pre2[i];preall[(k-1)*nv+i]=ax==1 ? (levels[k],q[1],q[2]) :
            (ax==2 ? (q[1],levels[k],q[2]) : (q[1],q[2],levels[k]))
    end
    grids=[Mesh3D._raygrid(s) for s in surfaces]
    tv=NTuple{4,Int}[];tags=Int32[];used=Set{Int}()
    potential=try Base.checked_mul(3,Base.checked_mul(size(m2.tris,2),nl-1)) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("recover_partition_cdt: prismatic tetrahedron count overflows Int"))
    end
    sizehint!(tv,min(potential,tet_limit));sizehint!(tags,min(potential,tet_limit))
    for k in 1:nl-1,ti in axes(m2.tris,2)
        v=sort!(Int[m2.tris[1,ti],m2.tris[2,ti],m2.tris[3,ti]])
        pce=((pre2[v[1]][1]+pre2[v[2]][1]+pre2[v[3]][1])/3,
             (pre2[v[1]][2]+pre2[v[2]][2]+pre2[v[3]][2])/3)
        pcent=(Float64(pce[1]),Float64(pce[2]));amid=Float64((levels[k]+levels[k+1])/2)
        (isfinite(pcent[1])&&isfinite(pcent[2])&&isfinite(amid)) ||
            throw(ArgumentError("recover_partition_cdt: a prismatic classification point is not finite in Float64"))
        p=ax==1 ? (amid,pcent[1],pcent[2]) : (ax==2 ? (pcent[1],amid,pcent[2]) : (pcent[1],pcent[2],amid))
        tag=0
        for r in eachindex(grids);Mesh3D._inside_grid(p,grids[r])&&(tag=r;break);end
        tag==0&&continue
        b1=(k-1)*nv+v[1];b2=(k-1)*nv+v[2];b3=(k-1)*nv+v[3]
        t1=k*nv+v[1];t2=k*nv+v[2];t3=k*nv+v[3]
        for q0 in ((b1,b2,b3,t3),(b1,b2,t3,t2),(b1,t2,t3,t1))
            q=q0;s=det3(rsub(preall[q[2]],preall[q[1]]),rsub(preall[q[3]],preall[q[1]]),rsub(preall[q[4]],preall[q[1]]))
            s==0&&throw(ErrorException("recover_partition_cdt: prismatic subdivision produced a flat tetrahedron"))
            s<0&&(q=(q[1],q[2],q[4],q[3]))
            length(tv)<tet_limit || throw(ArgumentError(
                "recover_partition_cdt: prismatic output exceeds max_tets=$tet_limit; " *
                "increase max_tets or simplify the PLC collection"))
            push!(tv,q);push!(tags,Int32(tag));union!(used,q)
        end
    end
    isempty(tv)&&throw(ErrorException("recover_partition_cdt: prismatic partition is empty"))
    uv=sort!(collect(used));nid=Dict{Int,Int32}(v=>Int32(i) for (i,v) in enumerate(uv))
    pre=preall[uv];coords=_float_coords(pre,"recover_partition_cdt")
    tm=Matrix{Int32}(undef,4,length(tv))
    for (j,q) in enumerate(tv),i in 1:4;tm[i,j]=nid[q[i]];end
    out=Mesh(coords;tets=tm,tet_tag=tags);d=validate(out)
    d.ok||throw(ErrorException("recover_partition_cdt: prismatic partition is invalid — "*join(d.messages,"; ")))
    regions=build_regions(regionpts,facets)
    ok,reason=_certify_partition_exact(surfaces,out,pre,regions,budget,regionpts)
    ok||throw(ErrorException("recover_partition_cdt: prismatic exact certificate failed — $reason"))
    out
end

"""
    recover_boundary_cdt(surface; maxiter=2000, maxpts=0,
                         max_facets=1_000_000, max_tets=10_000_000,
                         max_work_tets=20_000_000,
                         max_predicate_tests=500_000_000,
                         max_recovery_tests=100_000_000) -> Mesh

Conforming tetrahedralization of a closed PLC `surface` by exact-kernel conforming-
Delaunay refinement (see the module docstring). Returns a validated, closed-manifold,
**exactly-conforming** tet mesh, or throws an explicit blocker (never a silent
non-conforming mesh). Closes the non-star+reflex class the Float64 `recover_boundary`
cannot; also recovers the supported classes (box / genus-1 tunnel / hollow shell /
faceted cylinder) with 0 Steiner points where they are already Delaunay-conforming.
`maxiter` bounds recovery rounds, `maxpts` bounds exact PLC/Steiner points,
`max_facets` bounds input triangles, and `max_tets` bounds the returned volume mesh.
`max_work_tets` and `max_predicate_tests` bound each exact triangulation's retained
work cells and exact predicate evaluations. `max_recovery_tests` bounds exact
edge/region and certification tests across the complete recovery call. The default
`maxpts=0` resolves to `max(6000, 8·input vertices)` — dense curved PLCs
legitimately need several Steiner points per input vertex; explicit values are
literal hard caps.
"""
function recover_boundary_cdt(surface;
                              maxiter=2000,maxpts=0,
                              max_facets=_DEFAULT_MAX_FACETS,
                              max_tets=DEFAULT_MAX_TETS,
                              max_work_tets=DEFAULT_MAX_WORK_TETS,
                              max_predicate_tests=DEFAULT_MAX_PREDICATE_TESTS,
                              max_recovery_tests=_DEFAULT_MAX_RECOVERY_TESTS)
    limits=_recovery_limits(
        "recover_boundary_cdt";maxiter,maxpts,max_facets,max_tets,
        max_work_tets,max_predicate_tests,max_recovery_tests)
    surface isa Mesh || throw(ArgumentError(
        "recover_boundary_cdt: surface must be a Mesh"))
    ntris(surface)<=limits.facets || throw(ArgumentError(
        "recover_boundary_cdt: $(ntris(surface)) input facets exceed " *
        "max_facets=$(limits.facets); increase max_facets or simplify the PLC"))
    m, _, _, _, _ = _recover(surface,limits,"recover_boundary_cdt")
    return m
end

"""
    recover_constrained_cdt(surface; points=(), segments=(), facets=(), maxiter=2000,
                            maxpts=0, ...) -> Mesh

Tetrahedra inside the closed `surface` that also contain the given entities:
`points` as nodes, `segments` (pairs of points) as chains of edges, and `facets`
(triples of points) as unions of faces. Every point is a tuple of three `Float64`;
equal tuples are the same node. The entities may share points and sides with each
other and with the surface, but may not cross it or each other.

The method and the resource keywords are those of [`recover_boundary_cdt`](@ref): it
adds points on a constraint until the constraint is present, and certifies the
result in exact arithmetic. It does not depend on the size or the position of the
body. An entity outside the surface, or one that crosses another, is an error.
"""
function recover_constrained_cdt(surface;points=(),segments=(),facets=(),
                                 maxiter=2000,maxpts=0,
                                 max_facets=_DEFAULT_MAX_FACETS,
                                 max_tets=DEFAULT_MAX_TETS,
                                 max_work_tets=DEFAULT_MAX_WORK_TETS,
                                 max_predicate_tests=DEFAULT_MAX_PREDICATE_TESTS,
                                 max_recovery_tests=_DEFAULT_MAX_RECOVERY_TESTS)
    caller="recover_constrained_cdt"
    limits=_recovery_limits(caller;maxiter,maxpts,max_facets,max_tets,max_work_tets,
                            max_predicate_tests,max_recovery_tests)
    surface isa Mesh || throw(ArgumentError("$caller: surface must be a Mesh"))
    ntris(surface)+length(facets)<=limits.facets || throw(ArgumentError(
        "$caller: $(ntris(surface)+length(facets)) facets exceed max_facets=$(limits.facets)"))
    entity(list,n,name)=map(collect(list)) do item
        length(item)==n && all(p->length(p)==3 && all(isfinite,p),item) || throw(ArgumentError(
            "$caller: each of `$name` must be $n points of three finite coordinates"))
        ntuple(k->NTuple{3,Float64}(item[k]),n)
    end
    return _recover_constrained(surface,first.(entity(((p,) for p in points),1,"points")),
        entity(segments,2,"segments"),entity(facets,3,"facets"),limits,caller).mesh
end

# Also returns the edges of every segment and the faces of every facet, as rows of
# the mesh. The surface vertices keep their rows, then come the new `points`.
function _recover_constrained(surface::Mesh,points,segments,facets,limits::_RecoveryLimits,
                              caller::AbstractString)
    m,pts,_,_,_=_recover(surface,limits,caller;points,segments,facets)
    row=Dict{RBv,Int}(p=>i for (i,p) in enumerate(pts))
    id(p)=row[(RB(p[1]),RB(p[2]),RB(p[3]))]
    index=_point_index(pts)
    edges=[NTuple{2,Int32}.(_segment_pieces(pts,index,id(a),id(b))) for (a,b) in segments]
    faces=[NTuple{3,Int32}[] for _ in facets]
    isempty(facets) && return (mesh=m,segments=edges,facets=faces)
    corners=[id.(f) for f in facets]
    planes=[build_regions(pts,[c])[1].plane for c in corners]
    grid=_region_grid_of(pts,corners);near=Int32[]
    for f in unique(Mesh3D._sorted_tet_faces(m.tets))
        for k in _aabb_candidates!(near,grid,_exact_points_box(pts,Int.(f))...)
            (a,b,c),plane=corners[k],planes[k]
            all(v->side(plane,pts[v])==0,f) || continue
            q=proj2(rscale(radd(radd(pts[f[1]],pts[f[2]]),pts[f[3]]),1//3),plane.drop)
            A,B,C=proj2(pts[a],plane.drop),proj2(pts[b],plane.drop),proj2(pts[c],plane.drop)
            s=(orient2(A,B,q),orient2(B,C,q),orient2(C,A,q))
            (all(>(0),s) || all(<(0),s)) && push!(faces[k],f)
        end
    end
    return (mesh=m,segments=edges,facets=faces)
end

_region_grid_of(pts,tuples)=(b=[_exact_points_box(pts,t) for t in tuples];_aabb_grid(first.(b),last.(b)))
_point_index(pts)=_region_grid_of(pts,[(i,) for i in eachindex(pts)])

# The pieces of the segment (a,b) between the points exactly on it, in order.
function _segment_pieces(pts,index,a::Int,b::Int)
    d=rsub(pts[b],pts[a]);dd=rdot(d,d)
    chain=[(zero(RB),a),(one(RB),b)]
    for w in _aabb_candidates!(Int32[],index,_exact_points_box(pts,(a,b))...)
        (w==a || w==b) && continue
        q=rsub(pts[w],pts[a]);s=rdot(q,d)//dd
        0<s<1 && q==rscale(d,s) && push!(chain,(s,Int(w)))
    end
    sort!(chain)
    return [(chain[k][2],chain[k+1][2]) for k in 1:length(chain)-1]
end

# The constraints in the volume, as rows of `pts`, which gets the new points: the
# triangles, and the pieces of the segments between the points that lie on them.
function _inner_constraints!(pts,surface::Mesh,surface_facets,points,segments,facets,
                             caller::AbstractString)
    row=Dict{RBv,Int}(p=>i for (i,p) in enumerate(pts))
    function id(p)
        q=(RB(p[1]),RB(p[2]),RB(p[3]))
        return get!(()->(push!(pts,q);length(pts)),row,q)
    end
    needed=Set{Int}(id(p) for p in points)
    triangles=unique!(Vector{Int}[sort!(collect(Int,id.(f))) for f in facets])
    ends=unique!(NTuple{2,Int}[ekey(id(a),id(b)) for (a,b) in segments])
    for t in triangles;union!(needed,t);end
    for e in ends;union!(needed,e);end
    known=Set(Tuple(sort(collect(f))) for f in surface_facets)
    inner=NTuple{3,Int}[Tuple(t) for t in triangles if !(Tuple(t) in known)]
    all(t->allunique(t),inner) && all(e->e[1]!=e[2],ends) || throw(ArgumentError(
        "$caller: a constraint repeats a point"))
    if !isempty(inner)
        coords=Float64[pts[i][k] for k in 1:3,i in eachindex(pts)]
        all_facets=vcat(NTuple{3,Int}[Tuple(f) for f in surface_facets],inner)
        crossing=Mesh3D._plc_self_intersection3(Mesh(coords;tris=Int32[f[k] for k in 1:3,f in all_facets]))
        crossing===nothing || throw(ArgumentError(
            "$caller: the facets $(all_facets[crossing[1]]) and $(all_facets[crossing[2]]) cross"))
    end
    # Every side of a facet is a segment too, so that each facet is a union of faces
    # by itself. A point on a segment is a node, so the segment is a chain there.
    union!(ends,ekey(t[i],t[j]) for t in inner for (i,j) in ((1,2),(2,3),(1,3)))
    pieces=NTuple{2,Int}[]
    index=isempty(ends) ? nothing : _point_index(pts)
    for (a,b) in ends;append!(pieces,ekey(u...) for u in _segment_pieces(pts,index,a,b));end
    return inner,pieces,needed
end

"""
    recover_partition_cdt(surfaces; maxiter=2000, maxpts=0,
                          max_facets=1_000_000, max_tets=10_000_000,
                          max_work_tets=20_000_000,
                          max_predicate_tests=500_000_000,
                          max_recovery_tests=100_000_000) -> Mesh

Recover every piecewise-linear interface in an ordered collection of closed surfaces,
then classify each tetrahedron by the first surface containing its centroid. Co-axial
prismatic PLCs use an exact planar arrangement and globally conforming extrusion;
other PLCs use exact-preimage conforming-Delaunay refinement. This implements the same
priority semantics as `tetrahedralize_conforming[_exact]`, including overlapping solids,
and adds exact Steiner points wherever the joint vertex-only Delaunay lacks an interface.
Every effective material region is certified as a tetrahedral manifold whose boundary
is a subcomplex of the input PLC collection; otherwise the function throws.
Resource keywords have the meanings documented by [`recover_boundary_cdt`](@ref);
here `max_facets` applies to the combined input collection.
"""
function recover_partition_cdt(surfaces;
                               maxiter=2000,maxpts=0,
                               max_facets=_DEFAULT_MAX_FACETS,
                               max_tets=DEFAULT_MAX_TETS,
                               max_work_tets=DEFAULT_MAX_WORK_TETS,
                               max_predicate_tests=DEFAULT_MAX_PREDICATE_TESTS,
                               max_recovery_tests=_DEFAULT_MAX_RECOVERY_TESTS)
    limits=_recovery_limits(
        "recover_partition_cdt";maxiter,maxpts,max_facets,max_tets,
        max_work_tets,max_predicate_tests,max_recovery_tests)
    surfaces isa AbstractVector || throw(ArgumentError(
        "recover_partition_cdt: surfaces must be an AbstractVector of Mesh values"))
    isempty(surfaces) && throw(ArgumentError("recover_partition_cdt: no surfaces"))
    length(surfaces)<=typemax(Int32) ||
        throw(ArgumentError("recover_partition_cdt: region count exceeds Int32 tags"))
    _partition_facet_count(surfaces,limits.facets,"recover_partition_cdt")
    for (r,s) in enumerate(surfaces)
        Mesh3D._require_surface3(s,"recover_partition_cdt region $r")
    end
    nit=limits.iterations
    pts,facets=dedup_partition(surfaces)
    limits=_resolve_recovery_limits(limits,length(pts));nmax=limits.points
    length(pts)>=4 || throw(ArgumentError("recover_partition_cdt: need at least 4 distinct vertices"))
    length(pts)<=nmax || throw(ArgumentError(
        "recover_partition_cdt: input already has $(length(pts)) points, exceeding " *
        "maxpts=$nmax; increase maxpts or simplify the PLC collection"))
    isempty(facets) && throw(ArgumentError("recover_partition_cdt: combined PLC has no facets"))
    budget=_RecoveryBudget(limits.recovery_tests,limits.recovery_tests,
                           "recover_partition_cdt")
    prismatic=_recover_prismatic_partition(surfaces,limits,pts,facets,budget)
    prismatic===nothing||return prismatic
    pointmap=Dict{RBv,Int}(p=>i for (i,p) in enumerate(pts))
    regions=build_regions(pts,facets)
    isempty(regions) && throw(ArgumentError("recover_partition_cdt: combined PLC has no planar regions"))
    # Static conservative region index: the piercing scan below enumerates
    # (region, edge) candidates by padded Float64 box overlap; a true pierce
    # point lies inside the region's exact extent, so no accepting pair is
    # dropped.  `regidx` is reused by the final exact certificate.
    regidx=_region_grid(pts,regions)
    candbuf=Int32[]
    seg2regs=Dict{NTuple{2,Int},Vector{Int}}()
    for (ri,reg) in enumerate(regions),e in reg.bnd
        push!(get!(seg2regs,e,Int[]),ri)
    end
    grids,bboxes=_partition_grids_bboxes(surfaces)

    function split_seg!(e)
        a,b=e;mid=rscale(radd(pts[a],pts[b]),1//2);m=get(pointmap,mid,0)
        if m==0
            length(pts)<nmax || throw(ArgumentError(
                "recover_partition_cdt: maxpts=$nmax reached while splitting a crease; " *
                "increase maxpts or simplify the PLC collection"))
            push!(pts,mid);m=length(pts);pointmap[mid]=m
        end
        regs=seg2regs[e];delete!(seg2regs,e)
        for e2 in (ekey(a,m),ekey(m,b))
            dst=get!(seg2regs,e2,Int[])
            for ri in regs;ri in dst||push!(dst,ri);end
        end
        for ri in regs
            reg=regions[ri];delete!(reg.bnd,e)
            push!(reg.bnd,ekey(a,m));push!(reg.bnd,ekey(m,b))
        end
        nothing
    end

    for _ in 1:nit
        # Connectivity is built with the production Float64 kernel for bounded
        # memory, while every recovery and acceptance decision below uses the exact
        # Rational preimages.  The conversion gate rejects point collisions, and the
        # exact certificate—not the approximate Delaunay property—is authoritative.
        # Float trials run first: the dyadic-exact attempt is retained only as a
        # last resort inside `_partition_tets_float` because highly cospherical
        # inputs can exhaust memory in the exact insphere predicate.
        etets=_partition_tets_float(pts,limits;exact_first=false)
        E=Set{NTuple{2,Int}}()
        for t in etets,i in 1:4,j in i+1:4;push!(E,ekey(t[i],t[j]));end

        missing=sort!(NTuple{2,Int}[e for e in keys(seg2regs) if !(e in E)])
        if !isempty(missing)
            for e in missing;haskey(seg2regs,e)&&split_seg!(e);end
            continue
        end

        # `_finalize_partition` keeps only interior-classified tets, so a
        # crease subsegment present in `etets` but carried solely by
        # exterior tets would drop out of the assembled boundary — the
        # certificate `_certify_partition_exact` (and `_rb_gate` downstream)
        # reject that as non-conforming.  Split until interior tets carry it.
        kept,_=_partition_classify(surfaces,grids,bboxes,pts,etets,
                                   "recover_partition_cdt")
        keptE=Set{NTuple{2,Int}}()
        for t in kept,i in 1:4,j in i+1:4;push!(keptE,ekey(t[i],t[j]));end
        dropped=sort!(NTuple{2,Int}[e for e in keys(seg2regs)
                                    if !(e in keptE)])
        if !isempty(dropped)
            for e in dropped;haskey(seg2regs,e)&&split_seg!(e);end
            continue
        end

        candidates=RBv[]
        sortedE=sort!(collect(E))
        # Same semantics as the literal scan — one piercing point per region,
        # emitted in region order — but each edge only tests the regions whose
        # padded boxes overlap its own.  `firsty` keeps the first piercing
        # edge per region in `sortedE` order, exactly like the original
        # region-outer `break` enumeration.
        firsty=Dict{Int,RBv}()
        for e in sortedE
            qlo,qhi=_exact_points_box(pts,e)
            for ri in _aabb_candidates!(candbuf,regidx,qlo,qhi)
                haskey(firsty,ri) && continue
                pierced,y=edge_pierces(regions[ri],pts,e[1],e[2],budget)
                pierced && (firsty[ri]=y)
            end
        end
        for ri in sort!(collect(keys(firsty)))
            push!(candidates,firsty[ri])
        end
        if !isempty(candidates)
            fresh=RBv[y for y in unique(candidates) if !haskey(pointmap,y)]
            isempty(fresh) && throw(ErrorException(
                "recover_partition_cdt: an interface remains pierced but every exact intersection point already exists"))
            length(fresh)<=nmax-length(pts) || throw(ArgumentError(
                "recover_partition_cdt: adding interface points would exceed maxpts=$nmax; " *
                "increase maxpts or simplify the PLC collection"))
            for y in fresh;push!(pts,y);pointmap[y]=length(pts);end
            continue
        end

        return _finalize_partition(
            surfaces,pts,etets,regions,limits.tets,budget;
            grids_bboxes=(grids,bboxes),regidx=regidx)
    end
    throw(ArgumentError(
        "recover_partition_cdt: maxiter=$nit reached before convergence " *
        "(verts=$(length(pts))); increase maxiter, maxpts, or simplify the PLC"))
end

# internal: run the refinement and return (mesh, pts, regions, seg2regs, n0) so sizing can reuse it.
function _recover(surface::Mesh,limits::_RecoveryLimits,caller::AbstractString;
                  points=(),segments=(),facets=())
    Mesh3D._require_surface3(surface,caller)
    nit=limits.iterations
    budget=_RecoveryBudget(limits.recovery_tests,limits.recovery_tests,
                           String(caller))
    pts, outer = dedup(surface)
    length(pts)>=4 || throw(ArgumentError("$caller: need ≥ 4 distinct vertices"))
    isempty(outer) && throw(ArgumentError("$caller: surface has no facets"))
    inner,pieces,needed=_inner_constraints!(pts,surface,outer,points,segments,facets,caller)
    n0=length(pts)
    limits=_resolve_recovery_limits(limits,n0);nmax=limits.points
    n0<=nmax || throw(ArgumentError(
        "$caller: input already has $n0 points, exceeding maxpts=$nmax; " *
        "increase maxpts or simplify the PLC"))
    pointmap=Dict{RBv,Int}(p=>i for (i,p) in enumerate(pts))
    # Only the first `nouter` regions bound the volume.
    regions=build_regions(pts,outer);nouter=length(regions)
    append!(regions,build_regions(pts,inner))
    seg2regs=Dict{NTuple{2,Int},Vector{Int}}()
    for (ri,reg) in enumerate(regions), e in reg.bnd; push!(get!(seg2regs,e,Int[]),ri); end
    for e in pieces; get!(seg2regs,e,Int[]); end
    raygrid=Mesh3D._raygrid(surface)
    # Conservative static region index for the whole run (region tris and
    # planes never change): the piercing scan and the constraint-face test
    # enumerate (region, edge/face) candidates by padded Float64 box overlap
    # — a true pierce/in-region point lies inside the region's exact extent,
    # hence inside its padded box, so no accepting pair is ever dropped.
    regidx=_region_grid(pts,regions)
    candbuf=Int32[]
    # Per-(region, point) exact plane-side cache — `pts` only ever grows, so
    # every entry stays valid.  Only pairs that survive the box filter ever
    # get evaluated, replacing the former O(regions×pts) materialisation.
    sidecache=[Dict{Int,Int8}() for _ in 1:length(regions)]
    function sideof(ri,p)
        c=sidecache[ri]
        s=get(c,p,Int8(-2))
        if s==Int8(-2)
            s=Int8(side(regions[ri].plane,pts[p]));c[p]=s
        end
        return s
    end

    function split_seg!(e)
        a,b=e;mid=rscale(radd(pts[a],pts[b]),1//2);m=get(pointmap,mid,0)
        if m==0
            length(pts)<nmax || throw(ArgumentError(
                "$caller: maxpts=$nmax reached while splitting a crease; " *
                "increase maxpts or simplify the PLC"))
            push!(pts,mid);m=length(pts);pointmap[mid]=m
        end
        regs=seg2regs[e]; delete!(seg2regs,e)
        for e2 in (ekey(a,m),ekey(m,b))
            dst=get!(seg2regs,e2,Int[])
            for ri in regs;ri in dst||push!(dst,ri);end
        end
        for ri in regs; reg=regions[ri]; delete!(reg.bnd,e); push!(reg.bnd,ekey(a,m)); push!(reg.bnd,ekey(m,b)); end
        m
    end

    local etets
    for it in 1:nit
        length(pts) <= nmax || throw(ArgumentError(
            "$caller: maxpts=$nmax exceeded during refinement; " *
            "increase maxpts or simplify the PLC"))
        # Working complex: float-assisted topology (`_partition_tets_float`)
        # instead of `delaunay3d_exact` on the raw rationals — crease/Steiner
        # midpoint operands grow in bit size each round and unbounded exact
        # Bowyer-Watson can exhaust memory on cospherical inputs.  Every
        # acceptance predicate and the certificate remain exact on `pts`, so
        # the advisory connectivity does not change correctness.
        etets = _partition_tets_float(pts,limits;seed=it,exact_first=false)
        E=Set{NTuple{2,Int}}()
        for t in etets; for i in 1:4,j in i+1:4; push!(E,ekey(t[i],t[j])); end; end
        # 1) missing crease subsegments -> midpoint split
        missing=NTuple{2,Int}[]
        for e in keys(seg2regs); (e in E) || push!(missing,e); end
        sort!(missing)
        if !isempty(missing)
            for e in missing; haskey(seg2regs,e) && split_seg!(e); end
            continue
        end
        # 2) facet piercing -> insert every exact piercing point found this
        #    round.  One-per-region batching would need a full re-triangulation
        #    per pierced facet, which dense PLCs cannot afford; every inserted
        #    point is the exact edge/plane intersection, so batching changes
        #    only the iteration count, never the certificate.
        newpts=RBv[]
        sortedE=sort!(collect(E))
        # Same enumeration as the literal regions×edges scan — per region the
        # piercing edges in `sortedE` order — but each edge only tests the
        # regions whose padded box overlaps its own.  An edge piercing a
        # region's interior lands inside the region's exact extent, hence
        # inside its padded box: the candidate list is a superset filter.
        perreg=[RBv[] for _ in 1:length(regions)]
        for e in sortedE
            qlo,qhi=_exact_points_box(pts,e)
            for ri in _aabb_candidates!(candbuf,regidx,qlo,qhi)
                sp=sideof(ri,e[1]);sp==0 && continue
                sq=sideof(ri,e[2]);(sq!=0 && sp!=sq) || continue
                pr,y=edge_pierces(regions[ri],pts,e[1],e[2],budget)
                pr && push!(perreg[ri],y)
            end
        end
        for ri in 1:length(regions); append!(newpts,perreg[ri]); end
        if !isempty(newpts)
            fresh=RBv[y for y in unique(newpts) if !haskey(pointmap,y)]
            isempty(fresh) && throw(ErrorException(
                "$caller: a facet remains pierced but every exact intersection point already exists"))
            length(fresh)<=nmax-length(pts) ||
                throw(ArgumentError(
                    "$caller: adding piercing points would exceed maxpts=$nmax; " *
                    "increase maxpts or simplify the PLC"))
            for y in fresh;push!(pts,y);pointmap[y]=length(pts);end
            continue
        end
        # 3) pierce-free: build the tet adjacency and find the constraint
        #    faces — Delaunay faces lying inside an input region (coplanar
        #    vertices and centroid inside the region, the same test the
        #    certificate applies to boundary faces).  Candidate regions are
        #    enumerated by face/region box overlap: a region admitting the
        #    face contains its centroid, hence overlaps the face's box.
        face2tets=Dict{NTuple{3,Int},Vector{Int}}()
        for (ti,t) in enumerate(etets)
            for f in (ekey3(t[1],t[2],t[3]),ekey3(t[1],t[2],t[4]),
                      ekey3(t[1],t[3],t[4]),ekey3(t[2],t[3],t[4]))
                push!(get!(face2tets,f,Int[]),ti)
            end
        end
        constraint=Set{NTuple{3,Int}}()
        regfaces=Dict{Int,Vector{NTuple{3,Int}}}()
        for f in keys(face2tets)
            qlo,qhi=_exact_points_box(pts,f)
            for ri in _aabb_candidates!(candbuf,regidx,qlo,qhi)
                (sideof(ri,f[1])==0&&sideof(ri,f[2])==0&&sideof(ri,f[3])==0)||continue
                reg=regions[ri]
                cen=rscale(radd(radd(pts[f[1]],pts[f[2]]),pts[f[3]]),1//3)
                if in_region_closed(reg,pts,cen,budget)
                    push!(constraint,f)
                    push!(get!(regfaces,ri,NTuple{3,Int}[]),f)
                end
            end
        end
        # 3a) facet coverage — pierce-free does not imply recovered: a region
        #     triangle can still have no coplanar face over part of its area
        #     (the hole would let the carve flood the interior).  A triangle
        #     whose centroid or edge midpoints are covered by no constraint
        #     face gets its exact centroid as a facet Steiner point.
        uncovered=RBv[]
        for (ri,reg) in enumerate(regions)
            fl=get(regfaces,ri,NTuple{3,Int}[])
            drop=reg.plane.drop
            for (a,b,c) in reg.tris
                cen=rscale(radd(radd(pts[a],pts[b]),pts[c]),1//3)
                hole=false
                for q in (cen,rscale(radd(pts[a],pts[b]),1//2),
                          rscale(radd(pts[b],pts[c]),1//2),
                          rscale(radd(pts[c],pts[a]),1//2))
                    q2=proj2(q,drop);inside=false
                    for f in fl
                        s1=orient2(proj2(pts[f[1]],drop),proj2(pts[f[2]],drop),q2)
                        s2=orient2(proj2(pts[f[2]],drop),proj2(pts[f[3]],drop),q2)
                        s3=orient2(proj2(pts[f[3]],drop),proj2(pts[f[1]],drop),q2)
                        if !(((s1>0)||(s2>0)||(s3>0))&&((s1<0)||(s2<0)||(s3<0)))
                            inside=true;break
                        end
                    end
                    inside || (hole=true;break)
                end
                hole && push!(uncovered,cen)
            end
        end
        if !isempty(uncovered)
            fresh=RBv[y for y in unique(uncovered) if !haskey(pointmap,y)]
            isempty(fresh) && throw(ErrorException(
                "$caller: a facet remains uncovered but every candidate centroid already exists"))
            length(fresh)<=nmax-length(pts) || throw(ArgumentError(
                "$caller: adding facet Steiner points would exceed maxpts=$nmax; " *
                "increase maxpts or simplify the PLC"))
            for y in fresh;push!(pts,y);pointmap[y]=length(pts);end
            continue
        end
        # 4) carve: flood exterior tets from convex-hull boundary faces across
        #    non-constraint faces.  With every subsegment and facet conforming,
        #    the constraint faces form a closed superset of the surface, so an
        #    unreached tet cannot cross the boundary — the per-tet centroid
        #    ray-cast this replaces could flip a wholly-interior tet whose
        #    centroid landed on a sliver wall.  Unreached *components* are
        #    interior unless their centroids vote majority-outside (voids
        #    enclosed by an inner surface component, e.g. the hollow shell).
        reached=falses(length(etets));stack=Int[]
        for (f,ts) in face2tets
            if length(ts)==1 && !(f in constraint)
                reached[ts[1]]=true;push!(stack,ts[1])
            end
        end
        while !isempty(stack)
            ti=pop!(stack);t=etets[ti]
            for f in (ekey3(t[1],t[2],t[3]),ekey3(t[1],t[2],t[4]),
                      ekey3(t[1],t[3],t[4]),ekey3(t[2],t[3],t[4]))
                f in constraint&&continue
                for tj in get(face2tets,f,Int[])
                    reached[tj] || (reached[tj]=true;push!(stack,tj))
                end
            end
        end
        compid=zeros(Int32,length(etets));comps=Vector{Int}[]
        for ti in eachindex(etets)
            (reached[ti]||compid[ti]!=0) && continue
            compid[ti]=Int32(length(comps)+1);members=Int[ti];st=Int[ti]
            while !isempty(st)
                u=pop!(st);t=etets[u]
                for f in (ekey3(t[1],t[2],t[3]),ekey3(t[1],t[2],t[4]),
                          ekey3(t[1],t[3],t[4]),ekey3(t[2],t[3],t[4]))
                    f in constraint && continue
                    for v in get(face2tets,f,Int[])
                        (reached[v]||compid[v]!=0) && continue
                        compid[v]=compid[ti];push!(members,v);push!(st,v)
                    end
                end
            end
            push!(comps,members)
        end
        keep=Int[]
        for members in comps
            inside=0
            for ti in members
                t=etets[ti]
                cf=(Float64((pts[t[1]][1]+pts[t[2]][1]+pts[t[3]][1]+pts[t[4]][1])/4),
                    Float64((pts[t[1]][2]+pts[t[2]][2]+pts[t[3]][2]+pts[t[4]][2])/4),
                    Float64((pts[t[1]][3]+pts[t[2]][3]+pts[t[3]][3]+pts[t[4]][3])/4))
                Mesh3D._inside_grid(cf,raygrid) && (inside+=1)
            end
            inside*2>length(members) && append!(keep,members)
        end
        # 4b) a crease subsegment still carried solely by reached tets drops
        #     out of the kept complex — split it.  This is the post-conformity
        #     safety net the old pre-conformity placement made divergent on
        #     thin reflex rims: run before facet recovery, the unreliable
        #     centroid classification kept flagging unrecoverable creases and
        #     each split generated two more flagged subsegments.
        keptE=Set{NTuple{2,Int}}()
        for ti in keep
            t=etets[ti]
            for i in 1:4,j in i+1:4;push!(keptE,ekey(t[i],t[j]));end
        end
        keptV=Set{Int}(v for e in keptE for v in e)
        for p in sort!(collect(needed))
            p in keptV || throw(ArgumentError(
                "$caller: the point $(Float64.(pts[p])) of a constraint is not inside the surface"))
        end
        dropped=NTuple{2,Int}[]
        for e in keys(seg2regs); (e in keptE) || push!(dropped,e); end
        sort!(dropped)
        if !isempty(dropped)
            for e in dropped; haskey(seg2regs,e) && split_seg!(e); end
            continue
        end
        # 5) converged: assemble + EXACT certification (never return a
        #    silently non-conforming mesh)
        m=_finalize(pts,etets,keep,limits.tets,caller)
        ok,reason=certify_exact(m,pts,regions,nouter,needed,seg2regs,budget,regidx)
        ok && return (m,pts,regions,seg2regs,n0)
        throw(ErrorException(
            "$caller: convergence gate passed but exact certification failed: $reason"))
    end
    throw(ArgumentError(
        "$caller: maxiter=$nit reached before convergence " *
        "(verts=$(length(pts))); increase maxiter, maxpts, or simplify the PLC"))
end

"""
    mesh_sized_cdt(surface; hmax, maxiter=2000, maxpts=0,
                   max_nodes=10_000_000, max_facets=1_000_000,
                   max_tets=10_000_000, max_work_tets=20_000_000,
                   max_predicate_tests=500_000_000,
                   max_recovery_tests=100_000_000) -> Mesh

Uniform size control on an **arbitrary** (curved / non-star) domain, on top of the
exact conforming-Delaunay recovery. First recover the boundary conformingly
([`recover_boundary_cdt`](@ref)), then apply conforming longest-edge bisection to
every overlong tet edge. Boundary faces are subdivided on their own planes, so the
piecewise-linear PLC is unchanged. The returned mesh is exactly PLC-conforming and
has **every edge `≤ hmax`**; failure to prove either postcondition is an explicit
blocker, never a silent unsized fallback.
Recovery limits have the meanings documented by [`recover_boundary_cdt`](@ref).
`max_nodes`, `max_tets`, and `max_work_tets` also bound the subsequent conforming
longest-edge refinement.
"""
function mesh_sized_cdt(surface;hmax,
                        maxiter=2000,maxpts=0,
                        max_nodes=PIPELINE_DEFAULT_MAX_NODES,
                        max_facets=_DEFAULT_MAX_FACETS,
                        max_tets=DEFAULT_MAX_TETS,
                        max_work_tets=DEFAULT_MAX_WORK_TETS,
                        max_predicate_tests=DEFAULT_MAX_PREDICATE_TESTS,
                        max_recovery_tests=_DEFAULT_MAX_RECOVERY_TESTS)
    limits=_recovery_limits(
        "mesh_sized_cdt";maxiter,maxpts,max_facets,max_tets,
        max_work_tets,max_predicate_tests,max_recovery_tests)
    node_limit=_recovery_limit(max_nodes,"mesh_sized_cdt","max_nodes";
                               minimum=4,maximum=Int(typemax(Int32)))
    surface isa Mesh || throw(ArgumentError("mesh_sized_cdt: surface must be a Mesh"))
    ntris(surface)<=limits.facets || throw(ArgumentError(
        "mesh_sized_cdt: $(ntris(surface)) input facets exceed " *
        "max_facets=$(limits.facets); increase max_facets or simplify the PLC"))
    hmax isa Real || throw(ArgumentError("mesh_sized_cdt: hmax must be real"))
    hmax isa Bool && throw(ArgumentError("mesh_sized_cdt: hmax must not be Bool"))
    hm=try Float64(hmax) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("mesh_sized_cdt: hmax must be Float64-representable: $(sprint(showerror,err))"))
    end
    (isfinite(hm)&&hm>0) || throw(ArgumentError("mesh_sized_cdt: hmax must be finite and positive (got $hmax)"))
    point_bound=limits.points==0 ? _auto_maxpts(size(surface.coords,2)) :
                                   limits.points
    effective_limits=_RecoveryLimits(
        limits.iterations,min(point_bound,node_limit),limits.facets,limits.tets,
        limits.work_tets,limits.predicate_tests,limits.recovery_tests)
    m0,_,_,_,_=_recover(surface,effective_limits,"mesh_sized_cdt")
    m=Mesh3D.refine_to_size(
        m0,hm;max_nodes=node_limit,max_tets=limits.tets,
        max_work_tets=limits.work_tets)
    ok,reason=Mesh3D._certify_surface_fill(surface,m)
    ok || throw(ErrorException("mesh_sized_cdt: refined mesh failed the exact PLC certificate — $reason"))
    return m
end

end # module RecoverCDT
