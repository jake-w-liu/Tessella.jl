"""
    MeshTypes

Compact, cache-friendly mesh container and its topology / quality / checksum
machinery.

Storage is column-major and index-compact:

* `coords :: Matrix{Float64}` is `3 × nnodes`; node `i` occupies the contiguous
  column `i`, so `node(m,i)` returns an `NTuple{3,Float64}` with **zero
  allocation**. Planar meshes carry `z = 0`.
* Cell connectivity is `Matrix{Int32}` (`2×`, `3×`, `4×` for segments, triangles,
  tets). `Int32` halves memory versus `Int` and still addresses 2.1 G nodes.

This is the *finalized* container used for I/O, validation and regression
checksums. Meshing kernels keep their own growable working structures and emit a
`Mesh` at the end.

Everything here is verified against independent oracles (analytic areas/volumes,
Euler characteristic of known complexes, hand-computed regular-tetrahedron
quality) in `test/core/meshtypes_test.jl`.
"""
module MeshTypes

import SHA
using ..Predicates: orient3

export Mesh, nnodes, nsegs, ntris, ntets, node, node2
export triangle_area, tet_volume, tet_signed_volume
export tet_dihedral_extrema, tet_circumradius, tet_radius_edge
export boundary_faces, boundary_edges, unique_edges, unique_faces
export euler_characteristic, boundary_euler, is_closed_manifold
export bounding_box, validate, MeshDiagnostic
export mesh_crc, crc_string

# ════════════════════════════════════════════════════════════════════════════════
# Container
# ════════════════════════════════════════════════════════════════════════════════

"""
    Mesh(coords; segs, tris, tets, seg_tag, tri_tag, tet_tag)

Finalized simplex mesh. `coords` is `3 × nnodes` (`Matrix{Float64}`); `segs`,
`tris`, `tets` are `2×`, `3×`, `4×` `Int32` connectivity (1-based). Tag vectors,
when supplied, are per-cell region/physical ids; otherwise zero-filled.
"""
struct Mesh
    coords::Matrix{Float64}   # 3 × nnodes
    segs::Matrix{Int32}       # 2 × nsegs
    tris::Matrix{Int32}       # 3 × ntris
    tets::Matrix{Int32}       # 4 × ntets
    seg_tag::Vector{Int32}
    tri_tag::Vector{Int32}
    tet_tag::Vector{Int32}

    function Mesh(coords::AbstractMatrix{<:Real};
                  segs::AbstractMatrix{<:Integer}=Matrix{Int32}(undef, 2, 0),
                  tris::AbstractMatrix{<:Integer}=Matrix{Int32}(undef, 3, 0),
                  tets::AbstractMatrix{<:Integer}=Matrix{Int32}(undef, 4, 0),
                  seg_tag::AbstractVector{<:Integer}=zeros(Int32, size(segs, 2)),
                  tri_tag::AbstractVector{<:Integer}=zeros(Int32, size(tris, 2)),
                  tet_tag::AbstractVector{<:Integer}=zeros(Int32, size(tets, 2)))
        size(coords, 1) == 3 || throw(ArgumentError("coords must be 3 × nnodes"))
        size(segs, 1) == 2 || throw(ArgumentError("segs must be 2 × nsegs"))
        size(tris, 1) == 3 || throw(ArgumentError("tris must be 3 × ntris"))
        size(tets, 1) == 4 || throw(ArgumentError("tets must be 4 × ntets"))
        length(seg_tag) == size(segs, 2) || throw(ArgumentError("seg_tag length mismatch"))
        length(tri_tag) == size(tris, 2) || throw(ArgumentError("tri_tag length mismatch"))
        length(tet_tag) == size(tets, 2) || throw(ArgumentError("tet_tag length mismatch"))
        (eltype(coords)<:Bool || any(value->value isa Bool,coords)) && throw(ArgumentError(
            "Mesh: coordinates must not be Bool"))
        nn = size(coords, 2)
        nn <= typemax(Int32) || throw(ArgumentError("Mesh: $nn nodes exceed Int32 indexing"))
        for (what,cells) in (("segments",segs),("triangles",tris),("tetrahedra",tets))
            size(cells,2)<=typemax(Int32) ||
                throw(ArgumentError("Mesh: $(size(cells,2)) $what exceed the Int32 topology limit"))
        end
        _check_ids(segs, nn, "segment"); _check_ids(tris, nn, "triangle"); _check_ids(tets, nn, "tet")
        C=try Matrix{Float64}(coords) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("Mesh: coordinates must be Float64-representable: "*sprint(showerror,err)))
        end
        @inbounds for i in axes(C,2),d in 1:3
            isfinite(C[d,i]) || throw(ArgumentError("Mesh: node $i has a non-finite coordinate"))
        end
        S=_connectivity_i32(segs,"segment");F=_connectivity_i32(tris,"triangle")
        T=_connectivity_i32(tets,"tet")
        st=_tags_i32(seg_tag,"segment");ft=_tags_i32(tri_tag,"triangle");tt=_tags_i32(tet_tag,"tet")
        new(C,S,F,T,st,ft,tt)
    end
end

function _connectivity_i32(cells,what)
    try Matrix{Int32}(cells) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("Mesh: $what connectivity does not fit Int32: "*sprint(showerror,err)))
    end
end
function _tags_i32(tags,what)
    eltype(tags)<:Bool && throw(ArgumentError("Mesh: $what tags must not be Bool"))
    @inbounds for (i,tag) in pairs(tags)
        tag isa Bool && throw(ArgumentError("Mesh: $what tag $i must not be Bool"))
        (0<=tag<=typemax(Int32)) || throw(ArgumentError(
            "Mesh: $what tag $i is outside 0:$(typemax(Int32)) ($tag)"))
    end
    out=try Vector{Int32}(tags) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("Mesh: $what tags do not fit Int32: "*sprint(showerror,err)))
    end
    @inbounds for (i,tag) in pairs(out)
        tag>=0 || throw(ArgumentError("Mesh: $what tag $i is negative ($tag)"))
    end
    return out
end

function _check_ids(cells::AbstractMatrix, nn::Integer, what::AbstractString)
    eltype(cells)<:Bool && throw(ArgumentError("$what node indices must not be Bool"))
    @inbounds for j in axes(cells, 2), i in axes(cells, 1)
        v = cells[i, j]
        v isa Bool && throw(ArgumentError("$what $j node index must not be Bool"))
        (1 <= v <= nn) || throw(ArgumentError("$what $j references node $v outside 1:$nn"))
    end
end

"""Return the number of coordinate columns (mesh nodes)."""
@inline nnodes(m::Mesh) = size(m.coords, 2)
"""Return the number of segment cells."""
@inline nsegs(m::Mesh)  = size(m.segs, 2)
"""Return the number of triangle cells."""
@inline ntris(m::Mesh)  = size(m.tris, 2)
"""Return the number of tetrahedron cells."""
@inline ntets(m::Mesh)  = size(m.tets, 2)

"""`node(m, i)` → the `(x,y,z)` of node `i` as an allocation-free `NTuple{3}`."""
@inline function node(m::Mesh,i::Int)::NTuple{3,Float64}
    @boundscheck 1<=i<=nnodes(m) || throw(BoundsError(m.coords,(Colon(),i)))
    @inbounds (m.coords[1,i],m.coords[2,i],m.coords[3,i])
end
@inline function node(m::Mesh,i::Int32)::NTuple{3,Float64}
    @boundscheck 1<=i<=nnodes(m) || throw(BoundsError(m.coords,(Colon(),i)))
    @inbounds (m.coords[1,i],m.coords[2,i],m.coords[3,i])
end
@inline function node(m::Mesh,i::Integer)::NTuple{3,Float64}
    i isa Bool && throw(ArgumentError("node: index must not be Bool"))
    1<=i<=nnodes(m) || throw(BoundsError(m.coords,(Colon(),i)))
    return node(m,Int(i))
end

"""`node2(m, i)` → the `(x,y)` of node `i` (planar), allocation-free."""
@inline function node2(m::Mesh,i::Int)::NTuple{2,Float64}
    @boundscheck 1<=i<=nnodes(m) || throw(BoundsError(m.coords,(Colon(),i)))
    @inbounds (m.coords[1,i],m.coords[2,i])
end
@inline function node2(m::Mesh,i::Int32)::NTuple{2,Float64}
    @boundscheck 1<=i<=nnodes(m) || throw(BoundsError(m.coords,(Colon(),i)))
    @inbounds (m.coords[1,i],m.coords[2,i])
end
@inline function node2(m::Mesh,i::Integer)::NTuple{2,Float64}
    i isa Bool && throw(ArgumentError("node2: index must not be Bool"))
    1<=i<=nnodes(m) || throw(BoundsError(m.coords,(Colon(),i)))
    return node2(m,Int(i))
end

# ════════════════════════════════════════════════════════════════════════════════
# Geometry / quality (allocation-free, tuple in — scalar out)
# ════════════════════════════════════════════════════════════════════════════════

@inline _sub(a, b) = (a[1]-b[1], a[2]-b[2], a[3]-b[3])
@inline _dot(a, b) = a[1]*b[1] + a[2]*b[2] + a[3]*b[3]
@inline _cross(a, b) = (a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1])
@inline _norm(a) = hypot(a[1],a[2],a[3])
@inline _scale(a, s) = (a[1]*s, a[2]*s, a[3]*s)
@inline _add(a, b) = (a[1]+b[1], a[2]+b[2], a[3]+b[3])

# Form edges in the precision assumed by the error bounds. Subtraction and
# products in the caller's integer type can wrap before the norm is taken.
@inline _measure_edge(a,b) = (Float64(a[1])-Float64(b[1]),
                              Float64(a[2])-Float64(b[2]),
                              Float64(a[3])-Float64(b[3]))

# Preserve exact numeric coordinates. Other inputs, such as π, retain
# their Float64 interpretation since they have no exact rational form.
@inline _quality_coordinate(x::Union{Integer,Rational,AbstractFloat}) = x
@inline _quality_coordinate(x) = Float64(x)

"""Unsigned area of triangle `(a,b,c)` (3-D points)."""
function triangle_area(a, b, c)
    coords=(a...,b...,c...)
    all(isfinite,coords) || return NaN
    if !(coords isa NTuple{9,Float64}) && any(x->Float64(x)!=_quality_coordinate(x),coords)
        return _triangle_area_big(a,b,c)
    end
    A=_measure_edge(b,a);B=_measure_edge(c,a)
    twice_area=_norm(_cross(A,B))
    # A sign bound alone can leave very few significant bits in the area.
    # Check cancellation in the norm, allowing zero individual components.
    if isfinite(twice_area) &&
            twice_area>sqrt(eps(Float64))*_cross_permanent(A,B)+floatmin(Float64)
        return 0.5twice_area
    end
    return _triangle_area_big(a,b,c)
end

"""Signed volume of tet `(a,b,c,d)` = det[b-a, c-a, d-a]/6 (sign = orientation)."""
function tet_signed_volume(a, b, c, d)
    all(isfinite,(a...,b...,c...,d...)) || return NaN
    # orient3 also checks exact Float64 conversion of the input coordinates.
    sgn=-orient3(a,b,c,d)
    sgn==0 && return 0.0
    A=_measure_edge(b,a);B=_measure_edge(c,a);C=_measure_edge(d,a)
    det=_dot(A,_cross(B,C))
    permanent=abs(A[1])*(abs(B[2]*C[3])+abs(B[3]*C[2]))+
              abs(A[2])*(abs(B[1]*C[3])+abs(B[3]*C[1]))+
              abs(A[3])*(abs(B[1]*C[2])+abs(B[2]*C[1]))
    # A subnormal product in B × C can lose bits that multiplication by
    # a large A amplifies, even when the final determinant is normal.
    pad=floatmin(Float64)*((abs(A[1])+abs(A[2]))+(abs(A[3])+1.0))
    if isfinite(det) && abs(det)>sqrt(eps(Float64))*permanent+pad
        return copysign(abs(det)/6,sgn)
    end
    v=_tet_volume_big(a,b,c,d)
    return sgn>0 ? v : -v
end

"""Unsigned volume of tetrahedron `(a,b,c,d)`."""
@inline tet_volume(a,b,c,d)=abs(tet_signed_volume(a,b,c,d))

function _triangle_area_big(a,b,c)
    R=Rational{BigInt}
    point(x)=R(_quality_coordinate(x))
    A=ntuple(i->point(b[i])-point(a[i]),3)
    B=ntuple(i->point(c[i])-point(a[i]),3)
    C=(A[2]*B[3]-A[3]*B[2],A[3]*B[1]-A[1]*B[3],A[1]*B[2]-A[2]*B[1])
    sq=C[1]^2+C[2]^2+C[3]^2
    sq==0&&return 0.0
    setprecision(BigFloat,256) do
        y=Float64(sqrt(BigFloat(sq))/2)
        y==0.0 ? nextfloat(0.0) : y
    end
end

function _tet_volume_big(a,b,c,d)
    R=Rational{BigInt}
    A=ntuple(i->R(b[i])-R(a[i]),3)
    B=ntuple(i->R(c[i])-R(a[i]),3)
    C=ntuple(i->R(d[i])-R(a[i]),3)
    det=A[1]*(B[2]*C[3]-B[3]*C[2])-A[2]*(B[1]*C[3]-B[3]*C[1])+
        A[3]*(B[1]*C[2]-B[2]*C[1])
    det==0&&return 0.0
    setprecision(BigFloat,256) do
        y=Float64(BigFloat(abs(det))/6)
        y==0.0 ? nextfloat(0.0) : y
    end
end

"""
    tet_dihedral_extrema(a,b,c,d) -> (min_angle, max_angle) in radians

Min and max of the six dihedral angles of the tet. Slivers show a min near 0 or
a max near π. Computed from normalized face normals, with exact refinement
when conversion rounds a coordinate or normalization loses a face or a small angle.
"""
function tet_dihedral_extrema(a, b, c, d)
    normalized=_normalized_quality_tet(a,b,c,d,"tet_dihedral_extrema")
    normalized===nothing && return (NaN,NaN)
    normalized===:exact && return _tet_dihedral_exact(a,b,c,d)
    _,raw_points=normalized
    _,P=_relative_quality_tet(raw_points)
    # edges as vertex-index pairs and the two "apex" vertices of each edge
    edges = ((1,2,3,4), (1,3,2,4), (1,4,2,3), (2,3,1,4), (2,4,1,3), (3,4,1,2))
    mn = Inf; mx = -Inf
    @inbounds for e in edges
        i, j, k, l = e
        eij = _sub(P[j], P[i])
        # Subtracting two vertices translated by a distant anchor may
        # erase part of a short edge even when its length stays nonzero.
        _norm(eij) > sqrt(eps(Float64)) || return _tet_dihedral_exact(a,b,c,d)
        vk = _sub(P[k], P[i]); vl = _sub(P[l], P[i])
        nk = _cross(eij, vk); nl = _cross(eij, vl)
        dk = _norm(nk); dl = _norm(nl)
        (dk > sqrt(eps(Float64))*_cross_permanent(eij,vk) &&
         dl > sqrt(eps(Float64))*_cross_permanent(eij,vl)) ||
            return _tet_dihedral_exact(a,b,c,d)
        nk = (nk[1]/dk,nk[2]/dk,nk[3]/dk)
        nl = (nl[1]/dl,nl[2]/dl,nl[3]/dl)
        sine = _norm(_cross(nk,nl)); cosine = _dot(nk,nl)
        # atan keeps the sine of thin-feature angles when their cosine rounds
        # to +/-1. Resolve cancellation and collapsed normalized axes exactly.
        sine > sqrt(eps(Float64)) || return _tet_dihedral_exact(a,b,c,d)
        ang = atan(sine,cosine)
        ang < mn && (mn = ang)
        ang > mx && (mx = ang)
    end
    return (mn, mx)
end

@inline _cross_permanent(a,b) = abs(a[2]*b[3])+abs(a[3]*b[2])+
    abs(a[3]*b[1])+abs(a[1]*b[3])+abs(a[1]*b[2])+abs(a[2]*b[1])

"""Circumradius of tet `(a,b,c,d)`. Returns `Inf` for a degenerate (flat) tet."""
function tet_circumradius(a, b, c, d)
    normalized=_normalized_quality_tet(a,b,c,d,"tet_circumradius")
    normalized===nothing && return Inf
    normalized===:exact && return _tet_circumradius_exact(a,b,c,d,false)
    coordinate_scale,raw_points=normalized
    edge_scale,P=_relative_quality_tet(raw_points)
    radius=_tet_circumradius_normalized(P...)
    isfinite(radius) || return _tet_circumradius_exact(a,b,c,d,false)
    edge_scaled=edge_scale*radius
    result=coordinate_scale*edge_scaled
    return isfinite(result) && result>0 ? result :
           _tet_circumradius_exact(a,b,c,d,false)
end

function _tet_circumradius_normalized(a,b,c,d)
    A = _sub(b, a); B = _sub(c, a); C = _sub(d, a)
    scale=max(abs(A[1]),abs(A[2]),abs(A[3]),abs(B[1]),abs(B[2]),abs(B[3]),
              abs(C[1]),abs(C[2]),abs(C[3]))
    (isfinite(scale)&&scale>0) || return Inf
    An=_scale(A,inv(scale));Bn=_scale(B,inv(scale));Cn=_scale(C,inv(scale))
    determinant = _dot(An, _cross(Bn, Cn))
    permanent=abs(An[1])*(abs(Bn[2]*Cn[3])+abs(Bn[3]*Cn[2]))+
              abs(An[2])*(abs(Bn[1]*Cn[3])+abs(Bn[3]*Cn[1]))+
              abs(An[3])*(abs(Bn[1]*Cn[2])+abs(Bn[2]*Cn[1]))
    # The largest normalized edge component has magnitude one. Even if
    # the determinant itself is accurate, a tiny divisor can amplify
    # cancellation in the center numerator for nearly coplanar vertices.
    abs(determinant)>sqrt(eps(Float64))*max(1.0,permanent) || return Inf
    denom = 2.0 * determinant                 # normalized 12·signed volume
    la = _dot(An, An); lb = _dot(Bn, Bn); lc = _dot(Cn, Cn)
    O = _add(_add(_scale(_cross(Bn, Cn), la), _scale(_cross(Cn, An), lb)),
             _scale(_cross(An, Bn), lc))
    O = (O[1]/denom,O[2]/denom,O[3]/denom)
    return scale*_norm(O)
end

"""Radius-edge ratio = circumradius / shortest edge (Delaunay-refinement quality)."""
function tet_radius_edge(a, b, c, d)
    normalized=_normalized_quality_tet(a,b,c,d,"tet_radius_edge")
    normalized===nothing && return NaN
    normalized===:exact && return _tet_circumradius_exact(a,b,c,d,true)
    _,raw_points=normalized
    _,P=_relative_quality_tet(raw_points)
    R=_tet_circumradius_normalized(P...)
    isfinite(R) || return _tet_circumradius_exact(a,b,c,d,true)
    mn = Inf
    @inbounds for i in 1:4, j in i+1:4
        l = _norm(_sub(P[i], P[j])); l < mn && (mn = l)
    end
    mn == 0 && return _tet_circumradius_exact(a,b,c,d,true)
    result=R/mn
    return isfinite(result) ? result : _tet_circumradius_exact(a,b,c,d,true)
end

@inline _quality_exact_points(a,b,c,d) =
    ntuple(j->ntuple(i->Rational{BigInt}(_quality_coordinate((a,b,c,d)[j][i])),3),4)

function _tet_circumradius_exact(a,b,c,d,relative::Bool)::Float64
    points=_quality_exact_points(a,b,c,d)
    A=_sub(points[2],points[1]);B=_sub(points[3],points[1])
    C=_sub(points[4],points[1])
    denominator=2*_dot(A,_cross(B,C))
    denominator==0 && return Inf
    numerator=_add(_add(_scale(_cross(B,C),_dot(A,A)),
                         _scale(_cross(C,A),_dot(B,B))),
                    _scale(_cross(A,B),_dot(C,C)))
    squared_radius=_dot(numerator,numerator)/denominator^2
    squared=if relative
        shortest=minimum(_dot(_sub(points[i],points[j]),
                              _sub(points[i],points[j]))
                         for i in 1:3 for j in i+1:4)
        shortest==0 && return Inf
        squared_radius/shortest
    else
        squared_radius
    end
    return setprecision(BigFloat,256) do
        Float64(sqrt(BigFloat(squared)))
    end
end

function _tet_dihedral_exact(a,b,c,d)
    points=_quality_exact_points(a,b,c,d)
    minimum_angle=Inf;maximum_angle=-Inf
    for (i,j,k,l) in ((1,2,3,4),(1,3,2,4),(1,4,2,3),
                      (2,3,1,4),(2,4,1,3),(3,4,1,2))
        edge=_sub(points[j],points[i])
        first=_cross(edge,_sub(points[k],points[i]))
        second=_cross(edge,_sub(points[l],points[i]))
        (_dot(first,first)==0 || _dot(second,second)==0) &&
            return (0.0,Float64(pi))
        normal_cross=_cross(first,second)
        sine_squared=_dot(normal_cross,normal_cross)
        cosine=_dot(first,second)
        angle=setprecision(BigFloat,256) do
            Float64(atan(sqrt(BigFloat(sine_squared)),BigFloat(cosine)))
        end
        minimum_angle=min(minimum_angle,angle)
        maximum_angle=max(maximum_angle,angle)
    end
    return minimum_angle,maximum_angle
end

function _relative_quality_tet(points)
    edge_scale=0.0
    @inbounds for i in 1:3,j in i+1:4,dimension in 1:3
        edge_scale=max(edge_scale,abs(points[j][dimension]-points[i][dimension]))
    end
    edge_scale==0 && return (0.0,points)
    anchor=points[1]
    # Explicit tuples: an ntuple closure over the reassigned `edge_scale` boxed
    # it and made every downstream quality kernel allocate per tetrahedron.
    b=points[2];c=points[3];d=points[4]
    relative=((0.0,0.0,0.0),
              ((b[1]-anchor[1])/edge_scale,(b[2]-anchor[2])/edge_scale,
               (b[3]-anchor[3])/edge_scale),
              ((c[1]-anchor[1])/edge_scale,(c[2]-anchor[2])/edge_scale,
               (c[3]-anchor[3])/edge_scale),
              ((d[1]-anchor[1])/edge_scale,(d[2]-anchor[2])/edge_scale,
               (d[3]-anchor[3])/edge_scale))
    return edge_scale,relative
end

function _normalized_quality_tet(a,b,c,d,caller::AbstractString)
    points=(a,b,c,d)
    converted=ntuple(4) do j
        point=points[j]
        length(point)==3 || throw(ArgumentError("$caller: point $j must have three coordinates"))
        try
            (Float64(point[1]),Float64(point[2]),Float64(point[3]))
        catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("$caller: point $j must be Float64-representable"))
        end
    end
    # Rounding before subtraction can collapse an edge or change its
    # length. Native mesh coordinates are already Float64.
    if !all(p->eltype(p)===Float64,points)
        rounded=false
        for j in 1:4,i in 1:3
            x=_quality_coordinate(points[j][i])
            isfinite(x) || return nothing
            rounded |= converted[j][i]!=x
        end
        rounded && return :exact
    end
    all(isfinite,(converted[1]...,converted[2]...,converted[3]...,converted[4]...)) ||
        return nothing
    edge_scale=0.0
    finite_edges=true
    @inbounds for i in 1:3,j in i+1:4,dimension in 1:3
        difference=converted[j][dimension]-converted[i][dimension]
        if !isfinite(difference)
            finite_edges=false
        else
            edge_scale=max(edge_scale,abs(difference))
        end
    end
    # Preserve ordinary-scale arithmetic exactly. Rescale only when subtraction
    # overflowed or inversion of a subnormal edge scale would overflow.
    if finite_edges && (edge_scale==0 || isfinite(inv(edge_scale)))
        return 1.0,converted
    end
    coordinate_scale=maximum(abs,(converted[1]...,converted[2]...,
                                  converted[3]...,converted[4]...))
    coordinate_scale==0 && return (0.0,converted)
    normalized=ntuple(j->ntuple(i->converted[j][i]/coordinate_scale,3),4)
    return coordinate_scale,normalized
end

# ════════════════════════════════════════════════════════════════════════════════
# Topology: facet incidence, boundary extraction, Euler, manifoldness
# ════════════════════════════════════════════════════════════════════════════════

@inline _sort3(a, b, c) = a <= b ? (a <= c ? (b <= c ? (a,b,c) : (a,c,b)) : (c,a,b)) :
                                    (b <= c ? (a <= c ? (b,a,c) : (b,c,a)) : (c,b,a))
@inline _sort2(a, b) = a <= b ? (a, b) : (b, a)

function _check_cell_matrix(cells::AbstractMatrix{<:Integer},arity::Int,
                            records_per_cell::Int,caller::AbstractString)
    Base.require_one_based_indexing(cells)
    size(cells,1)==arity || throw(ArgumentError(
        "$caller: connectivity must be $arity × ncells"))
    eltype(cells)<:Bool && throw(ArgumentError(
        "$caller: node indices must not be Bool"))
    ncells=size(cells,2)
    ncells<=typemax(Int32) || throw(ArgumentError(
        "$caller: $ncells cells exceed the Int32 topology limit"))
    ncells<=typemax(Int)÷records_per_cell || throw(ArgumentError(
        "$caller: topology record count exceeds the platform Int limit"))
    @inbounds for cell in 1:ncells,local_index in 1:arity
        value=cells[local_index,cell]
        value isa Bool && throw(ArgumentError(
            "$caller: cell $cell node index must not be Bool"))
        (1<=value<=typemax(Int32)) || throw(ArgumentError(
            "$caller: cell $cell references node $value outside 1:$(typemax(Int32))"))
    end
    return ncells
end

"""
    boundary_faces(tets) -> Vector{NTuple{3,Int32}}, max_incidence

Triangular faces incident to exactly one tet (the volume boundary), each as a
sorted vertex triple. Also returns the maximum face incidence: `>2` ⇒ the tet
complex is non-manifold.
"""
function boundary_faces(tets::AbstractMatrix{<:Integer})
    ntets=_check_cell_matrix(tets,4,4,"boundary_faces")
    inc = Dict{NTuple{3,Int32}, Int}()
    sizehint!(inc,2*ntets)
    @inbounds for t in 1:ntets
        v1 = Int32(tets[1,t]); v2 = Int32(tets[2,t]); v3 = Int32(tets[3,t]); v4 = Int32(tets[4,t])
        for f in (_sort3(v2,v3,v4), _sort3(v1,v3,v4), _sort3(v1,v2,v4), _sort3(v1,v2,v3))
            inc[f] = get(inc, f, 0) + 1
        end
    end
    maxinc = 0
    bnd = NTuple{3,Int32}[]
    for (f, c) in inc
        c > maxinc && (maxinc = c)
        c == 1 && push!(bnd, f)
    end
    return bnd, maxinc
end

"""
    boundary_edges(tris) -> Vector{NTuple{2,Int32}}, max_incidence

Edges incident to exactly one triangle (the surface boundary), each a sorted
vertex pair; plus the max edge incidence (`>2` ⇒ non-manifold surface).
"""
function boundary_edges(tris::AbstractMatrix{<:Integer})
    ntris=_check_cell_matrix(tris,3,3,"boundary_edges")
    inc = Dict{NTuple{2,Int32}, Int}()
    sizehint!(inc,2*ntris)
    @inbounds for t in 1:ntris
        v1 = Int32(tris[1,t]); v2 = Int32(tris[2,t]); v3 = Int32(tris[3,t])
        for e in (_sort2(v1,v2), _sort2(v2,v3), _sort2(v1,v3))
            inc[e] = get(inc, e, 0) + 1
        end
    end
    maxinc = 0
    bnd = NTuple{2,Int32}[]
    for (e, c) in inc
        c > maxinc && (maxinc = c)
        c == 1 && push!(bnd, e)
    end
    return bnd, maxinc
end

"""Set of unique undirected edges over triangles+tets (for Euler characteristic)."""
function unique_edges(tris::AbstractMatrix{<:Integer}, tets::AbstractMatrix{<:Integer})
    ntri=_check_cell_matrix(tris,3,3,"unique_edges triangles")
    ntet=_check_cell_matrix(tets,4,6,"unique_edges tetrahedra")
    edges = Set{NTuple{2,Int32}}()
    @inbounds for t in 1:ntri
        v1=Int32(tris[1,t]); v2=Int32(tris[2,t]); v3=Int32(tris[3,t])
        push!(edges, _sort2(v1,v2)); push!(edges, _sort2(v2,v3)); push!(edges, _sort2(v1,v3))
    end
    @inbounds for t in 1:ntet
        v1=Int32(tets[1,t]); v2=Int32(tets[2,t]); v3=Int32(tets[3,t]); v4=Int32(tets[4,t])
        push!(edges, _sort2(v1,v2)); push!(edges, _sort2(v1,v3)); push!(edges, _sort2(v1,v4))
        push!(edges, _sort2(v2,v3)); push!(edges, _sort2(v2,v4)); push!(edges, _sort2(v3,v4))
    end
    return edges
end

"""Set of unique triangular faces over triangles+tets (for Euler characteristic)."""
function unique_faces(tris::AbstractMatrix{<:Integer}, tets::AbstractMatrix{<:Integer})
    ntri=_check_cell_matrix(tris,3,1,"unique_faces triangles")
    ntet=_check_cell_matrix(tets,4,4,"unique_faces tetrahedra")
    faces = Set{NTuple{3,Int32}}()
    @inbounds for t in 1:ntri
        push!(faces, _sort3(Int32(tris[1,t]), Int32(tris[2,t]), Int32(tris[3,t])))
    end
    @inbounds for t in 1:ntet
        v1=Int32(tets[1,t]); v2=Int32(tets[2,t]); v3=Int32(tets[3,t]); v4=Int32(tets[4,t])
        push!(faces, _sort3(v2,v3,v4)); push!(faces, _sort3(v1,v3,v4))
        push!(faces, _sort3(v1,v2,v4)); push!(faces, _sort3(v1,v2,v3))
    end
    return faces
end

"""
    euler_characteristic(m) -> Int

`V − E + F − T` over the mesh's triangle+tet complex (unique edges/faces). For a
triangulated 3-ball this is `1`; for a triangulated 2-sphere (tris only, closed)
it is `2`.
"""
function euler_characteristic(m::Mesh)
    _assert_mesh_structure(m,"euler_characteristic")
    # V counts nodes referenced by the triangle+tet complex (isolated coords
    # excluded). Segment nodes are deliberately NOT counted: E/F/T span only
    # tris+tets, so adding segment vertices to V without their 1-cells to E would
    # inflate V − E + F − T (a lone segment would read χ=2 instead of 1).
    used = falses(nnodes(m))
    @inbounds for t in axes(m.tris, 2), i in 1:3; used[m.tris[i,t]] = true; end
    @inbounds for t in axes(m.tets, 2), i in 1:4; used[m.tets[i,t]] = true; end
    V = count(used)
    E = length(unique_edges(m.tris, m.tets))
    F = length(unique_faces(m.tris, m.tets))
    T = ntets(m)
    return V - E + F - T
end

"""Euler characteristic of the extracted boundary surface (`V − E + F`)."""
function boundary_euler(m::Mesh)
    _assert_mesh_structure(m,"boundary_euler")
    bf, _ = boundary_faces(m.tets)
    isempty(bf) && return 0
    verts = Set{Int32}()
    edges = Set{NTuple{2,Int32}}()
    for f in bf
        push!(verts, f[1]); push!(verts, f[2]); push!(verts, f[3])
        push!(edges, _sort2(f[1],f[2])); push!(edges, _sort2(f[2],f[3])); push!(edges, _sort2(f[1],f[3]))
    end
    return length(verts) - length(edges) + length(bf)
end

"""
    is_closed_manifold(m) -> Bool

True iff the nonempty tet complex is a combinatorial 3-manifold with boundary.
Besides face incidence, every vertex link is certified as a connected triangulated
sphere (interior vertex) or disk (boundary vertex); this rejects cells that touch
only at an edge/vertex and other pinched complexes that a face-count test misses.
"""
function is_closed_manifold(m::Mesh)
    messages=String[]
    _mesh_structure_messages!(messages,m) || return false
    ok, _ = _tet_topology(m.tets)
    return ok
end

# A tetrahedral pseudocomplex can have face incidence <= 2 yet fail to be a
# 3-manifold (two solids touching only at one edge or vertex are the common case).
# The definitive local criterion is the link of every vertex: it must be a connected
# 2-manifold homeomorphic to S² (interior) or D² (boundary).  For each link we check
# edge incidence, triangle connectivity, boundary degree, and Euler characteristic.
# A link edge is the original face opposite one of its vertices, so these incidence
# checks also certify every tet face without a redundant global face table.  Global
# records are flat, compact arrays; per-link scratch is reused, avoiding one
# Set/Vector allocation per mesh vertex.
@inline function _uf_find!(p::Vector{Int32}, i::Int32)
    while @inbounds(p[i] != i)
        @inbounds p[i] = p[p[i]]
        @inbounds i = p[i]
    end
    return i
end
@inline function _uf_union!(p::Vector{Int32}, a::Int32, b::Int32)
    ra = _uf_find!(p, a); rb = _uf_find!(p, b)
    ra != rb && (@inbounds p[ra] = rb)
    return nothing
end
@inline function _nunique_sorted(v)
    isempty(v) && return 0
    n = 1
    @inbounds for i in 2:length(v); v[i] != v[i-1] && (n += 1); end
    return n
end

# With `touching`, parts of the boundary may meet in points or along edges, as
# they do where a cavity stands on the wall of its solid. The vertices at which
# the boundary faces touch are then exempt from the conditions on their links;
# every other vertex is held to them.
function _tet_topology(tets::AbstractMatrix{<:Integer};touching::Bool=false)
    # A valid complex is certified by the global tables below; anything they
    # do not accept goes through the vertex-by-vertex audit, which decides
    # and names the defect.
    if tets isa Matrix{Int32}
        tables = _tet_tables()
        if tables === nothing
            _tet_topology_accepts(tets) && return (true, "ok")
        else
            # The certificate reads the connectivity only, so a complex that
            # passed it is not certified again while its columns are the same.
            stamp = (size(tets, 2), _tet_content_key(tets))
            stamp in tables.certified && return (true, "ok")
            if _tet_topology_accepts(tets)
                length(tables.certified) >= 4 && popfirst!(tables.certified)
                push!(tables.certified, stamp)
                return (true, "ok")
            end
        end
    end
    ok, reason = _tet_topology_audit(tets)
    (ok || !touching) && return ok, reason
    faces, incidence = boundary_faces(tets)
    incidence > 2 && return ok, reason
    exempt = _touching_vertices(reinterpret(reshape,Int32,faces))
    (exempt === nothing || !any(exempt)) && return ok, reason
    return _tet_topology_audit(tets; exempt)
end

# Where the triangles that bound regions touch each other: around such a vertex
# they form several rings, or one of its edges lies on four or more of them.
# `nothing` if an edge lies on an odd number of triangles, which bound nothing.
function _touching_vertices(tris::AbstractMatrix{<:Integer})
    nt=size(tris,2)
    3nt<=typemax(Int32) || return nothing
    edges=Vector{NTuple{3,Int32}}(undef,3nt)
    @inbounds for t in 1:nt,k in 1:3
        a=Int32(tris[k,t]);b=Int32(tris[k==3 ? 1 : k+1,t])
        edges[3(t-1)+k]=(min(a,b),max(a,b),Int32(t))
    end
    sort!(edges;alg=QuickSort)
    touching=falses(nt==0 ? 0 : Int(maximum(tris)))
    parent=collect(Int32,1:3nt)      # union-find over the corners 3(t-1)+slot
    corner(v,t)=Int32(3(t-1)+(tris[1,t]==v ? 1 : tris[2,t]==v ? 2 : 3))
    i=1
    @inbounds while i<=3nt
        a,b,t=edges[i];j=i+1
        while j<=3nt && edges[j][1]==a && edges[j][2]==b;j+=1;end
        isodd(j-i) && return nothing
        if j-i==2
            other=edges[i+1][3]
            _uf_union!(parent,corner(a,t),corner(a,other))
            _uf_union!(parent,corner(b,t),corner(b,other))
        else
            touching[a]=touching[b]=true
        end
        i=j
    end
    root=zeros(Int32,length(touching))
    @inbounds for t in 1:nt,k in 1:3
        v=tris[k,t];r=_uf_find!(parent,Int32(3(t-1)+k))
        root[v]==0 ? (root[v]=r) : (root[v]==r || (touching[v]=true))
    end
    return touching
end

# ── Tables of one tetrahedron complex, built once ────────────────────────────
# Meshing a Volume asks the same questions of the same complex again and again:
# the initial fill, the boundary write-back, the constraint certificate, the
# insertion's entry and exit checks, the optimizer and the final validation
# each wanted the sorted table of all faces (twelve tables for one Region) and
# five of them ran the whole topology certificate. Nothing links those callers
# but the complex itself, so the tables are kept by what they describe: a
# fingerprint of every entry of the connectivity. A caller that changed the
# complex, in place or not, has another fingerprint and gets its own tables.
# The memo lives in the task for the duration of one Volume and is gone with it.
mutable struct _TetFaceTable
    columns::Int
    key::NTuple{2,UInt64}
    faces::Vector{NTuple{3,Int32}}
end

mutable struct _TetTables
    first::_TetFaceTable
    second::_TetFaceTable
    replace_first::Bool
    certified::Vector{Tuple{Int,NTuple{2,UInt64}}}
    # Working arrays of the face sort (packed keys and the radix sort's
    # scratch), reused by every table built for this Volume.
    sort_keys::Vector{UInt64}
    sort_scratch::Vector{UInt64}
end

const _TET_TABLES_KEY = :tessella_tet_tables

_TetTables() = _TetTables(_TetFaceTable(-1, (UInt64(0), UInt64(0)), NTuple{3,Int32}[]),
                          _TetFaceTable(-1, (UInt64(0), UInt64(0)), NTuple{3,Int32}[]),
                          true, Tuple{Int,NTuple{2,UInt64}}[], UInt64[], UInt64[])

# Begin keeping tables in this task; `true` when this call began it and must end it.
function _tet_tables_begin!()
    storage = task_local_storage()
    haskey(storage, _TET_TABLES_KEY) && return false
    storage[_TET_TABLES_KEY] = _TetTables()
    return true
end

function _tet_tables_end!(began::Bool)
    began && delete!(task_local_storage(), _TET_TABLES_KEY)
    return nothing
end

function _tet_tables()
    tables = get(task_local_storage(), _TET_TABLES_KEY, nothing)
    return tables isa _TetTables ? tables : nothing
end

# Two independent 64-bit fingerprints of every entry, in order. Unlike `hash`
# of an array, which samples a large one, no entry is skipped.
function _tet_content_key(tets::Matrix{Int32})
    first = 0xcbf29ce484222325; second = 0x9e3779b97f4a7c15
    @inbounds for index in eachindex(tets)
        word = UInt64(reinterpret(UInt32, tets[index]))
        first = (first ⊻ word) * 0x00000100000001b3
        second = (second + word) * 0xff51afd7ed558ccd
        second ⊻= second >> 31
    end
    return (first, second)
end

# The kept face table of `tets`, built by `build` when no kept table is of
# this complex. The table is shared with every later caller: read it only.
function _tet_tables_faces!(build, tables::_TetTables, tets::Matrix{Int32})
    columns = size(tets, 2); key = _tet_content_key(tets)
    for table in (tables.first, tables.second)
        table.columns == columns && table.key == key && return table.faces
    end
    faces = build(tets)::Vector{NTuple{3,Int32}}
    table = tables.replace_first ? tables.first : tables.second
    tables.replace_first = !tables.replace_first
    table.columns = columns; table.key = key; table.faces = faces
    return faces
end

# Sort `key[lo:hi]` ascending and carry `who` along.
function _sort_face_bucket!(key::Vector{UInt64}, who::Vector{Int32}, lo::Int, hi::Int)
    if hi - lo < 96
        @inbounds for i in lo+1:hi
            k = key[i]; w = who[i]; j = i - 1
            while j >= lo && key[j] > k
                key[j+1] = key[j]; who[j+1] = who[j]; j -= 1
            end
            key[j+1] = k; who[j+1] = w
        end
    else
        order = sortperm(@view key[lo:hi])
        key[lo:hi] = key[lo:hi][order]
        who[lo:hi] = who[lo:hi][order]
    end
    return nothing
end

# True only when `_tet_topology_audit` accepts `tets`. The audit examines the
# link of every vertex; each of its conditions is a statement about the faces
# and edges of the whole complex, which one face table and one edge table
# decide for all vertices at once:
#
#   link edge incidence <= 2      every face lies in at most two tetrahedra
#   connected link                the corners of a vertex are joined through
#                                 the interior faces that contain it
#   circular link boundary        every edge of a boundary face lies in
#                                 exactly two boundary faces
#   Euler characteristic          neighbours - faces + tetrahedra at the
#                                 vertex: 2 inside, 1 on the boundary
#   no duplicate tetrahedron      the two tetrahedra of an interior face have
#                                 different opposite vertices
#
# A `false` is not a verdict: sparse or non-positive labels and every defect
# are left to the audit.
function _tet_topology_accepts(tets::Matrix{Int32})
    nt = size(tets, 2)
    (size(tets, 1) == 4 && 0 < nt <= (typemax(Int32) >> 3)) || return false
    nv = 0
    @inbounds for t in 1:nt, k in 1:4
        v = Int(tets[k,t])
        v > 0 || return false
        v > nv && (nv = v)
    end
    nv <= 8nt + 1024 || return false

    # Bucket sizes: faces by their smallest vertex, edges by their smaller
    # endpoint. With the vertices of a tetrahedron sorted s1<s2<s3<s4, three
    # faces start at s1 and one at s2; three edges start at s1, two at s2 and
    # one at s3.
    degree = zeros(Int32, nv)
    face_end = zeros(Int32, nv + 2)
    edge_end = zeros(Int32, nv + 2)
    @inbounds for t in 1:nt
        a = tets[1,t]; b = tets[2,t]; c = tets[3,t]; d = tets[4,t]
        (a==b || a==c || a==d || b==c || b==d || c==d) && return false
        s = _sort4(a, b, c, d)
        degree[a] += Int32(1); degree[b] += Int32(1)
        degree[c] += Int32(1); degree[d] += Int32(1)
        face_end[s[1]+2] += Int32(3); face_end[s[2]+2] += Int32(1)
        edge_end[s[1]+2] += Int32(3); edge_end[s[2]+2] += Int32(2)
        edge_end[s[3]+2] += Int32(1)
    end
    @inbounds for v in 1:nv
        face_end[v+2] += face_end[v+1]
        edge_end[v+2] += edge_end[v+1]
    end
    # After the fill, bucket `v` spans `end[v]+1 : end[v+1]`.
    nf = 4nt
    key = Vector{UInt64}(undef, nf)      # (middle, largest) vertex of a face
    who = Vector{Int32}(undef, nf)       # 4(t-1) + slot of the opposite vertex
    other = Vector{Int32}(undef, 6nt)    # larger endpoint of an edge
    @inbounds for t in 1:nt
        a = tets[1,t]; b = tets[2,t]; c = tets[3,t]; d = tets[4,t]
        base = Int32(4(t-1))
        for (slot, face) in ((1, (b,c,d)), (2, (a,c,d)), (3, (a,b,d)), (4, (a,b,c)))
            low, middle, high = _sort3(face...)
            position = (face_end[low+1] += Int32(1))
            key[position] = (UInt64(middle) << 32) | UInt64(high)
            who[position] = base + Int32(slot)
        end
        s = _sort4(a, b, c, d)
        position = Int(edge_end[s[1]+1])
        other[position+1] = s[2]; other[position+2] = s[3]; other[position+3] = s[4]
        edge_end[s[1]+1] += Int32(3)
        position = Int(edge_end[s[2]+1])
        other[position+1] = s[3]; other[position+2] = s[4]
        edge_end[s[2]+1] += Int32(2)
        other[(edge_end[s[3]+1] += Int32(1))] = s[4]
    end

    parent = Vector{Int32}(undef, nf)    # union-find over the corners 4(t-1)+slot
    @inbounds for i in 1:nf; parent[i] = Int32(i); end
    faces = zeros(Int32, nv)             # distinct faces at a vertex
    on_boundary = falses(nv)
    boundary_edges = UInt64[]
    @inbounds for low in 1:nv
        first = Int(face_end[low]) + 1; last = Int(face_end[low+1])
        first > last && continue
        _sort_face_bucket!(key, who, first, last)
        i = first
        while i <= last
            k = key[i]
            j = i + 1
            while j <= last && key[j] == k; j += 1; end
            j - i > 2 && return false
            middle = Int32(k >> 32); high = Int32(k & 0xffffffff)
            faces[low] += Int32(1); faces[middle] += Int32(1); faces[high] += Int32(1)
            if j - i == 2
                w1 = Int(who[i]); w2 = Int(who[i+1])
                t1 = (w1 - 1) >> 2 + 1; t2 = (w2 - 1) >> 2 + 1
                tets[(w1-1)&3+1, t1] == tets[(w2-1)&3+1, t2] && return false
                for v in (Int32(low), middle, high)
                    c1 = tets[1,t1]==v ? 1 : tets[2,t1]==v ? 2 : tets[3,t1]==v ? 3 : 4
                    c2 = tets[1,t2]==v ? 1 : tets[2,t2]==v ? 2 : tets[3,t2]==v ? 3 : 4
                    _uf_union!(parent, Int32(4(t1-1)+c1), Int32(4(t2-1)+c2))
                end
            else
                on_boundary[low] = true; on_boundary[middle] = true; on_boundary[high] = true
                # Vararg push! can scan the growing vector's LinearIndices
                # on each tuple copy in bounds-checked Julia builds.
                push!(boundary_edges, (UInt64(low) << 32) | UInt64(middle))
                push!(boundary_edges, (UInt64(low) << 32) | UInt64(high))
                push!(boundary_edges, (UInt64(middle) << 32) | UInt64(high))
            end
            i = j
        end
    end
    isempty(boundary_edges) && return false
    sort!(boundary_edges)
    i = 1
    @inbounds while i <= length(boundary_edges)
        j = i + 1
        while j <= length(boundary_edges) && boundary_edges[j] == boundary_edges[i]; j += 1; end
        j - i == 2 || return false
        i = j
    end

    root = zeros(Int32, nv)
    @inbounds for t in 1:nt, slot in 1:4
        v = tets[slot,t]
        r = _uf_find!(parent, Int32(4(t-1)+slot))
        if root[v] == 0
            root[v] = r
        elseif root[v] != r
            return false
        end
    end

    neighbours = zeros(Int32, nv)        # distinct edges at a vertex
    stamp = zeros(Int32, nv)
    @inbounds for low in 1:nv
        for i in Int(edge_end[low])+1:Int(edge_end[low+1])
            high = other[i]
            stamp[high] == low && continue
            stamp[high] = Int32(low)
            neighbours[low] += Int32(1); neighbours[high] += Int32(1)
        end
    end
    @inbounds for v in 1:nv
        degree[v] == 0 && continue
        expected = on_boundary[v] ? 1 : 2
        neighbours[v] - faces[v] + degree[v] == expected || return false
    end
    return true
end

# `exempt` marks the vertices whose links need not be a sphere or a disk.
function _tet_topology_audit(tets::AbstractMatrix{<:Integer};exempt=nothing)
    nt = size(tets, 2)
    nt == 0 && return (false, "tet complex is empty")
    nt <= typemax(Int32) ||
        return (false, "tet count $nt exceeds the Int32 topology-audit limit")
    n4 = try
        Base.checked_mul(4, nt)
    catch err
        err isa InterruptException && rethrow()
        return (false, "tet topology record count overflow")
    end

    vertex_tets = Vector{NTuple{2,Int32}}(undef, n4)
    tetkeys = Vector{NTuple{4,Int32}}(undef, nt)
    vi = 0
    @inbounds for t in 1:nt
        a=Int32(tets[1,t]); b=Int32(tets[2,t]); c=Int32(tets[3,t]); d=Int32(tets[4,t])
        (a==b || a==c || a==d || b==c || b==d || c==d) &&
            return (false, "tet $t repeats a vertex")
        tetkeys[t] = _sort4(a,b,c,d)
        ti = Int32(t)
        for v in (a,b,c,d); vi += 1; vertex_tets[vi] = (v,ti); end
    end

    sort!(tetkeys; alg=QuickSort)
    @inbounds for i in 2:nt
        tetkeys[i] == tetkeys[i-1] && return (false, "duplicate tetrahedron")
    end

    sort!(vertex_tets; alg=QuickSort)
    linkverts = Int32[]
    linkedges = NTuple{3,Int32}[]       # (link edge endpoints, local triangle id)
    boundaryverts = Int32[]             # endpoints of incidence-1 link edges
    parent = Int32[]
    hasboundary = false
    i = 1
    while i <= n4
        j = i + 1
        @inbounds while j <= n4 && vertex_tets[j][1] == vertex_tets[i][1]; j += 1; end
        v = @inbounds vertex_tets[i][1]
        degree = j - i
        empty!(linkverts); empty!(linkedges); empty!(boundaryverts)
        resize!(parent, degree)
        @inbounds for k in 1:degree; parent[k] = Int32(k); end

        @inbounds for k in i:j-1
            t = Int(vertex_tets[k][2]); localid = Int32(k-i+1)
            a=Int32(tets[1,t]); b=Int32(tets[2,t]); c=Int32(tets[3,t]); d=Int32(tets[4,t])
            x,y,z = v==a ? (b,c,d) : (v==b ? (a,c,d) : (v==c ? (a,b,d) : (a,b,c)))
            push!(linkverts, x, y, z)
            e1=_sort2(x,y); e2=_sort2(y,z); e3=_sort2(x,z)
            push!(linkedges, (e1[1],e1[2],localid),
                             (e2[1],e2[2],localid),
                             (e3[1],e3[2],localid))
        end

        sort!(linkedges; alg=QuickSort)
        nedges = 0; k = 1
        @inbounds while k <= length(linkedges)
            l = k + 1
            while l <= length(linkedges) &&
                  linkedges[l][1] == linkedges[k][1] && linkedges[l][2] == linkedges[k][2]
                l += 1
            end
            incidence = l-k; nedges += 1
            incidence > 2 && return (false, "vertex $v has a non-manifold link edge")
            if incidence == 2
                _uf_union!(parent, linkedges[k][3], linkedges[k+1][3])
            else
                hasboundary = true
                push!(boundaryverts, linkedges[k][1], linkedges[k][2])
            end
            k = l
        end

        if exempt !== nothing && v <= length(exempt) && exempt[v]
            i = j
            continue
        end
        root = _uf_find!(parent, Int32(1))
        @inbounds for k in 2:degree
            _uf_find!(parent, Int32(k)) == root ||
                return (false, "vertex $v has a disconnected link")
        end

        sort!(linkverts; alg=QuickSort)
        nlinkverts = _nunique_sorted(linkverts)
        if !isempty(boundaryverts)
            sort!(boundaryverts; alg=QuickSort)
            k = 1
            @inbounds while k <= length(boundaryverts)
                l = k + 1
                while l <= length(boundaryverts) && boundaryverts[l] == boundaryverts[k]; l += 1; end
                l-k == 2 || return (false, "vertex $v has a non-circular link boundary")
                k = l
            end
        end
        chi = nlinkverts - nedges + degree
        expected = isempty(boundaryverts) ? 2 : 1
        chi == expected ||
            return (false, "vertex $v link has Euler characteristic $chi (expected $expected)")
        i = j
    end
    hasboundary || return (false, "tet complex has an empty boundary")
    return (true, "ok")
end

# Per-vertex star audit shared by `_tri_topology`: `trilist` are the triangle
# indices incident to `v` in one link component scope.  A 2-manifold link is a
# connected cycle (interior vertex) or a connected path (boundary vertex).
function _tri_link_audit(tris::AbstractMatrix{<:Integer},v::Int32,
                         trilist,endpoints,parent,boundary_fans::Int=0)
    degree=length(trilist)
    empty!(endpoints);resize!(parent,degree)
    @inbounds for k in 1:degree;parent[k]=Int32(k);end
    @inbounds for k in 1:degree
        t=Int(trilist[k]);eid=Int32(k)
        a=Int32(tris[1,t]);b=Int32(tris[2,t]);c=Int32(tris[3,t])
        x,y=v==a ? (b,c) : (v==b ? (a,c) : (a,b))
        push!(endpoints,(x,eid),(y,eid))
    end
    sort!(endpoints;alg=QuickSort)
    ndegree1=0;k=1
    @inbounds while k<=length(endpoints)
        l=k+1
        while l<=length(endpoints)&&endpoints[l][1]==endpoints[k][1];l+=1;end
        inc=l-k
        inc<=2||return (false,"vertex $v has a non-manifold triangle-link vertex")
        if inc==1
            ndegree1+=1
        else
            _uf_union!(parent,endpoints[k][2],endpoints[k+1][2])
        end
        k=l
    end
    if boundary_fans>1
        # A CAD boundary can pass through one declared point K times.
        # Its link must have exactly K open paths. The incidence check
        # above excludes branches, and counting roots excludes extra cycles.
        components=count(k->parent[k]==k,eachindex(parent))
        components==boundary_fans && ndegree1==2boundary_fans || return (false,
            "vertex $v triangle link does not match its $boundary_fans boundary fans")
        return (true,"ok")
    end
    root=_uf_find!(parent,Int32(1))
    @inbounds for k in 2:degree
        _uf_find!(parent,Int32(k))==root||return (false,"vertex $v has a disconnected triangle link")
    end
    (ndegree1==0||ndegree1==2)||return (false,
        "vertex $v triangle link has $ndegree1 endpoints (expected 0 or 2)")
    return (true,"ok")
end

# Whether two triangles have the same nodes (`keys` has them, sorted). Two entities with
# one boundary may each have a triangle on the same three nodes of it.
function _repeats_triangle(tris,keys,owners)
    any(keys[i]==keys[i-1] for i in 2:length(keys)) || return false
    owners===nothing && return true
    owned=[(_sort3(Int32(tris[1,t]),Int32(tris[2,t]),Int32(tris[3,t]))...,owners[t]) for t in axes(tris,2)]
    return !allunique(owned)
end

# Triangle analogue of the tetrahedral vertex-link audit.  At each original vertex,
# every incident triangle contributes one edge to its link.  A 2-manifold link is a
# connected cycle (interior vertex) or a connected path (boundary vertex).  This
# catches edge incidence >2 and triangles that meet only at a pinched vertex, neither
# of which an area check can detect.  With `owners` — a per-triangle part index from
# an entity merge — the audit runs per owner at every vertex: a union of manifold
# entity meshes sharing a curve or point is legitimately non-manifold only between
# parts (e.g. a closed swept strip welded to a bounded face along its seam).
function _tri_topology(tris::AbstractMatrix{<:Integer},
                       owners::Union{Nothing,AbstractVector{<:Integer}}=nothing,
                       boundary_fans=nothing)
    nt=size(tris,2)
    nt==0&&return (true,"ok")
    nt<=typemax(Int32)||return (false,"triangle count $nt exceeds the Int32 topology-audit limit")
    owners===nothing||length(owners)==nt||return (false,"triangle owner record count mismatch")
    n3=try Base.checked_mul(3,nt) catch err
        err isa InterruptException && rethrow()
        return (false,"triangle topology record count overflow")
    end
    vertex_tris=Vector{NTuple{2,Int32}}(undef,n3)
    trikeys=Vector{NTuple{3,Int32}}(undef,nt);ri=0
    @inbounds for t in 1:nt
        a=Int32(tris[1,t]);b=Int32(tris[2,t]);c=Int32(tris[3,t])
        (a==b||a==c||b==c)&&return (false,"triangle $t repeats a vertex")
        trikeys[t]=_sort3(a,b,c);ti=Int32(t)
        for v in (a,b,c);ri+=1;vertex_tris[ri]=(v,ti);end
    end
    sort!(trikeys;alg=QuickSort)
    _repeats_triangle(tris,trikeys,owners) && return (false,"duplicate triangle")
    sort!(vertex_tris;alg=QuickSort)
    endpoints=NTuple{2,Int32}[] # (link vertex, local link-edge id)
    parent=Int32[];i=1
    trilist=Int32[];seen=Int32[]
    while i<=n3
        j=i+1
        @inbounds while j<=n3&&vertex_tris[j][1]==vertex_tris[i][1];j+=1;end
        v=@inbounds vertex_tris[i][1]
        if owners===nothing
            resize!(trilist,j-i)
            @inbounds for k in i:j-1;trilist[k-i+1]=vertex_tris[k][2];end
            fans=boundary_fans===nothing ? 0 : get(boundary_fans,(Int32(0),v),0)
            ok,reason=_tri_link_audit(tris,v,trilist,endpoints,parent,fans)
            ok||return (false,reason)
        else
            # Partition the star by part: each owner must form an
            # independent manifold link (path or cycle).
            empty!(seen)
            @inbounds for k in i:j-1
                o=Int32(owners[vertex_tris[k][2]])
                o in seen||push!(seen,o)
            end
            for o in seen
                empty!(trilist)
                @inbounds for k in i:j-1
                    Int32(owners[vertex_tris[k][2]])==o&&push!(trilist,vertex_tris[k][2])
                end
                fans=boundary_fans===nothing ? 0 : get(boundary_fans,(o,v),0)
                ok,reason=_tri_link_audit(tris,v,trilist,endpoints,parent,fans)
                ok||return (false,reason)
            end
        end
        i=j
    end
    return (true,"ok")
end

# ════════════════════════════════════════════════════════════════════════════════
# Bounding box, validation, checksum
# ════════════════════════════════════════════════════════════════════════════════

"""Axis-aligned bounding box `(lo, hi)` over referenced nodes (isolated coords
excluded, matching [`euler_characteristic`](@ref)). Since `mesh_crc` embeds this
box, an unreferenced far-away node must not be allowed to enlarge it."""
function bounding_box(m::Mesh)
    _assert_mesh_structure(m,"bounding_box")
    return _bounding_box(m)
end

function _bounding_box(m::Mesh)
    nnodes(m) == 0 && return ((0.0,0.0,0.0), (0.0,0.0,0.0))
    used = falses(nnodes(m))
    @inbounds for t in axes(m.segs, 2), i in 1:2; used[m.segs[i,t]] = true; end
    @inbounds for t in axes(m.tris, 2), i in 1:3; used[m.tris[i,t]] = true; end
    @inbounds for t in axes(m.tets, 2), i in 1:4; used[m.tets[i,t]] = true; end
    lo = (Inf, Inf, Inf); hi = (-Inf, -Inf, -Inf)
    any_used = false
    @inbounds for i in 1:nnodes(m)
        used[i] || continue
        any_used = true
        p = node(m, i)
        lo = (min(lo[1],p[1]), min(lo[2],p[2]), min(lo[3],p[3]))
        hi = (max(hi[1],p[1]), max(hi[2],p[2]), max(hi[3],p[3]))
    end
    any_used || return ((0.0,0.0,0.0), (0.0,0.0,0.0))
    return lo, hi
end

# `General.NumThreads` (owned by the session's interfaces layer) requests
# parallel workers for the O(cells) scans in the validation stage below and in
# `MeshElementQuality`. The option lives outside this module, so the interfaces
# layer registers a zero-argument source returning the live request; reading it
# lazily keeps option updates and session resets effective without a second
# store. Actual concurrency is capped by the request and runtime pool. Every
# parallel scan writes disjoint per-element slots and reduces serially in
# traversal order, so diagnostics are identical under any requested worker
# count — including one worker on a multithreaded runtime.
const _PARALLEL_WORKER_SOURCE=Ref{Any}(nothing)
_set_parallel_worker_source!(source)=(_PARALLEL_WORKER_SOURCE[]=source;nothing)
function _parallel_workers()
    source=_PARALLEL_WORKER_SOURCE[]
    requested=source===nothing ? 1.0 : source()
    (requested isa Real && isfinite(requested) && requested>=2.0) || return 1
    return Int(requested)
end

function _parallel_for(body::F,indices,workers::Int) where {F}
    # Keep threading macro expansion in this small function: embedding it in
    # a large producer forces whole-function compilation under --compile=min.
    count=length(indices)
    count==0 && return nothing
    tasks=min(max(workers,1),Threads.threadpoolsize(:default),count)
    if tasks==1
        for index in indices
            body(index)
        end
        return nothing
    end
    width,remainder=divrem(count,tasks)
    first_position=firstindex(indices)
    @sync for worker in 1:tasks
        Threads.@spawn begin
            offset=(worker-1)*width+min(worker-1,remainder)
            chunk_size=width+Int(worker<=remainder)
            for position in offset:offset+chunk_size-1
                body(indices[first_position+position])
            end
        end
    end
    return nothing
end

"""
    MeshDiagnostic(ok, messages)

Owned result from mesh validation. `ok` is true exactly when `messages` is
empty; a failing diagnostic requires at least one nonempty message.
"""
struct MeshDiagnostic
    ok::Bool
    messages::Vector{String}

    function MeshDiagnostic(ok::Bool,messages::AbstractVector{<:AbstractString})
        owned=String.(messages)
        all(message->!isempty(strip(message)),owned) || throw(ArgumentError(
            "MeshDiagnostic: messages must be nonempty"))
        ok==isempty(owned) || throw(ArgumentError(
            "MeshDiagnostic: ok must be true exactly when messages is empty"))
        new(ok,owned)
    end
end
Base.show(io::IO, d::MeshDiagnostic) =
    print(io, "MeshDiagnostic(ok=$(d.ok)" * (isempty(d.messages) ? "" : ", " * join(d.messages, "; ")) * ")")

"""
    validate(m; require_positive_tets=true,
             require_manifold_tris=(ntets(m)==0), touching=false) -> MeshDiagnostic

Completeness contract: a mesh is either validated or carries a
precise diagnostic — never a silent defect. Checks index bounds (already enforced
at construction), non-degenerate cells, positive tet volumes, finite coordinates,
and non-manifold cells. Standalone surface meshes require a 2-manifold by default.
In a volume mesh, triangles are lower-dimensional physical/embedded cells: their
union need not be a 2-manifold, so only finiteness, degeneracy, and global duplication
are checked unless `require_manifold_tris=true` is requested explicitly. With
`touching=true` the boundary may meet itself in points or along edges, as it does where a
cavity stands on the wall of its solid: a surface mesh must then have an even number of
triangles at every edge, and a volume mesh a sphere or a disk around every vertex at
which its boundary does not touch itself. Empty-region
detection is the caller's job (it must count tets *per region*); `validate` reports the
global tet count so "no empty volumes" can never be vacuously true.
"""
# Per-element validation classes. Each scan writes one disjoint slot per
# element and reduces serially in traversal order, so task
# scheduling cannot change the emitted diagnostics: non-finite measure → 1,
# zero measure → 2, negative signed volume → 3, valid → 0.
@inline function _validate_seg_entry(m::Mesh,allow_degenerate_segs::Bool,s::Int)
    a = m.segs[1,s]; b = m.segs[2,s]
    pa = node(m,a); pb = node(m,b)
    len = hypot(pb[1]-pa[1], pb[2]-pa[2], pb[3]-pa[3])
    return _sort2(a,b),(!isfinite(len) ? UInt8(1) :
        (!allow_degenerate_segs && len == 0 ? UInt8(2) : UInt8(0)))
end

@inline function _validate_tet_entry(m::Mesh,t::Int)
    a = node(m, m.tets[1,t]); b = node(m, m.tets[2,t])
    c = node(m, m.tets[3,t]); d = node(m, m.tets[4,t])
    v = tet_signed_volume(a, b, c, d)
    return !isfinite(v) ? UInt8(1) : (v == 0 ? UInt8(2) : (v < 0 ? UInt8(3) : UInt8(0)))
end

@inline function _validate_tri_entry(m::Mesh,t::Int)
    a = node(m, m.tris[1,t]); b = node(m, m.tris[2,t]); c = node(m, m.tris[3,t])
    ar = triangle_area(a, b, c)
    return _sort3(Int32(m.tris[1,t]),Int32(m.tris[2,t]),Int32(m.tris[3,t])),
        (!isfinite(ar) ? UInt8(1) : (ar == 0 ? UInt8(2) : UInt8(0)))
end

# Each scan fills disjoint per-element slots in its own function so the
# parallel callback captures only call arguments — never shared
# boxed locals that an enclosing scope could rebind (see the structure-scan
# note below).
function _scan_seg_entries!(keys::Vector{NTuple{2,Int32}},flags::Vector{UInt8},
                            m::Mesh,allow::Bool,workers::Int)
    if workers>1
        _parallel_for(1:nsegs(m),workers) do s
            key,flag=_validate_seg_entry(m,allow,s)
            @inbounds keys[s]=key; flags[s]=flag
        end
    else
        @inbounds for s in 1:nsegs(m)
            key,flag=_validate_seg_entry(m,allow,s)
            keys[s]=key; flags[s]=flag
        end
    end
    return nothing
end

function _scan_tet_entries!(flags::Vector{UInt8},m::Mesh,workers::Int)
    if workers>1
        _parallel_for(1:ntets(m),workers) do t
            @inbounds flags[t]=_validate_tet_entry(m,t)
        end
    else
        @inbounds for t in 1:ntets(m)
            flags[t]=_validate_tet_entry(m,t)
        end
    end
    return nothing
end

function _scan_tri_entries!(keys::Vector{NTuple{3,Int32}},flags::Vector{UInt8},
                            m::Mesh,workers::Int)
    if workers>1
        _parallel_for(1:ntris(m),workers) do t
            key,flag=_validate_tri_entry(m,t)
            @inbounds keys[t]=key; flags[t]=flag
        end
    else
        @inbounds for t in 1:ntris(m)
            key,flag=_validate_tri_entry(m,t)
            keys[t]=key; flags[t]=flag
        end
    end
    return nothing
end

function validate(m::Mesh; require_positive_tets::Bool=true,
                  require_manifold_tris::Bool=ntets(m)==0,
                  allow_degenerate_segs::Bool=false,
                  allow_flat_tets::Bool=false,
                  require_tet_topology::Bool=true,
                  allow_degenerate_tris::Bool=false,
                  allow_duplicate_cells::Bool=false,
                  tri_owners::Union{Nothing,AbstractVector{<:Integer}}=nothing,
                  _tri_boundary_fans=nothing,
                  touching::Bool=false)
    msgs = String[]
    _mesh_structure_messages!(msgs,m) || return MeshDiagnostic(false,msgs)
    workers=_parallel_workers()
    # Segments are cells too: repeated endpoints, geometrically coincident
    # endpoints, overflowed lengths, and duplicate undirected cells are invalid.
    # `allow_degenerate_segs` exists for serialization: MSH stores degenerate
    # elements (closed zero-length curves) that Gmsh itself writes.
    segkeys = Vector{NTuple{2,Int32}}(undef, nsegs(m))
    nbadseg=0; ndegseg=0
    if workers>1
        segflags = Vector{UInt8}(undef, nsegs(m))
        _scan_seg_entries!(segkeys,segflags,m,allow_degenerate_segs,workers)
        nbadseg=count(==(UInt8(1)),segflags); ndegseg=count(==(UInt8(2)),segflags)
    else
        # The serial path fuses key emission and measure counting — no
        # per-element flag vector is materialized.
        @inbounds for s in 1:nsegs(m)
            key,flag=_validate_seg_entry(m,allow_degenerate_segs,s)
            segkeys[s]=key
            flag==UInt8(1) && (nbadseg+=1)
            flag==UInt8(2) && (ndegseg+=1)
        end
    end
    nbadseg > 0 && push!(msgs, "$nbadseg segments have non-finite computed length")
    ndegseg > 0 && push!(msgs, "$ndegseg degenerate (zero-length) segments")
    sort!(segkeys; alg=QuickSort)
    ndupseg = 0
    @inbounds for s in 2:length(segkeys)
        segkeys[s] == segkeys[s-1] && (ndupseg += 1)
    end
    ndupseg > 0 && !allow_duplicate_cells &&
        push!(msgs, "$ndupseg duplicate undirected segments")
    # degenerate / inverted tets
    nbadvol=0; nflat=0; nneg=0
    if workers>1
        tetflags = Vector{UInt8}(undef, ntets(m))
        _scan_tet_entries!(tetflags,m,workers)
        nbadvol=count(==(UInt8(1)),tetflags); nflat=count(==(UInt8(2)),tetflags)
        nneg=count(==(UInt8(3)),tetflags)
    else
        @inbounds for t in 1:ntets(m)
            flag=_validate_tet_entry(m,t)
            flag==UInt8(1) && (nbadvol+=1)
            flag==UInt8(2) && (nflat+=1)
            flag==UInt8(3) && (nneg+=1)
        end
    end
    nbadvol > 0 && push!(msgs, "$nbadvol tets have non-finite computed volume")
    nflat > 0 && !allow_flat_tets && push!(msgs, "$nflat degenerate (zero-volume) tets")
    if require_positive_tets && nneg > 0
        push!(msgs, "$nneg negatively-oriented tets")
    end
    # degenerate triangles
    nbadtri=0; ndegtri=0
    if ntris(m) > 0
        trikeys = Vector{NTuple{3,Int32}}(undef, ntris(m))
        if workers>1
            triflags = Vector{UInt8}(undef, ntris(m))
            _scan_tri_entries!(trikeys,triflags,m,workers)
            nbadtri=count(==(UInt8(1)),triflags); ndegtri=count(==(UInt8(2)),triflags)
        else
            @inbounds for t in 1:ntris(m)
                key,flag=_validate_tri_entry(m,t)
                trikeys[t]=key
                flag==UInt8(1) && (nbadtri+=1)
                flag==UInt8(2) && (ndegtri+=1)
            end
        end
        nbadtri > 0 && push!(msgs, "$nbadtri triangles have non-finite computed area")
        ndegtri > 0 && !allow_degenerate_tris && push!(msgs, "$ndegtri degenerate (zero-area) triangles")
        # Full combinatorial-manifold audits (incidence alone misses vertex pinches).
        # Lower-dimensional cells in a volume mesh may be arbitrary physical or embedded
        # entity subsets. They still may not duplicate a canonical cell globally.
        sort!(trikeys;alg=QuickSort)
        duplicate=!allow_duplicate_cells && _repeats_triangle(m.tris,trikeys,tri_owners)
        if duplicate
            push!(msgs,"non-manifold triangle complex: duplicate triangle")
        elseif require_manifold_tris
            topok,reason=_tri_topology(m.tris,tri_owners,_tri_boundary_fans)
            topok || touching && tri_owners===nothing && _touching_vertices(m.tris)!==nothing ||
                push!(msgs,"non-manifold triangle complex: $reason")
        end
    end
    if ntets(m) > 0 && require_tet_topology
        topok, reason = _tet_topology(m.tets; touching)
        topok || push!(msgs, "non-manifold tet complex: $reason")
    end
    return MeshDiagnostic(isempty(msgs), msgs)
end

@inline function _nonfinite_simplex_measure(message::AbstractString)
    return occursin(" tets have non-finite computed volume", message) ||
           occursin(" triangles have non-finite computed area", message)
end

function _throw_simplex_validation(caller::AbstractString,
                                   messages::AbstractVector{<:AbstractString})
    if !isempty(messages) && all(_nonfinite_simplex_measure, messages)
        throw(ArgumentError(
            "$caller: represented boundary areas and tetrahedron volumes must " *
            "remain finite Float64 values: " * join(messages, "; ")))
    end
    throw(ErrorException(
        "$caller: constructed mesh failed validation: " * join(messages, "; ")))
end

# Parallel per-index scans write one disjoint output slot each and reduce
# serially in traversal order, so emitted diagnostics are identical under any
# `General.NumThreads` request — including one worker on a multithreaded
# runtime. Every scan lives in its own function so its parallel callback
# captures only call arguments: workers were observed reading a torn
# captured local (correct array object, stale contents) when the closure
# shared boxed locals across an enclosing loop's iterations.
function _scan_nonfinite_nodes!(flags::Vector{Bool},coords::Matrix{Float64},workers::Int)
    nn=size(coords,2)
    if workers>1
        _parallel_for(1:nn,workers) do i
            @inbounds flags[i]=!isfinite(coords[1,i]) ||
                !isfinite(coords[2,i]) || !isfinite(coords[3,i])
        end
    else
        @inbounds for i in 1:nn
            flags[i]=!isfinite(coords[1,i]) ||
                !isfinite(coords[2,i]) || !isfinite(coords[3,i])
        end
    end
    return flags
end

function _scan_negative_tags!(flags::Vector{Bool},tags::Vector{Int32},workers::Int)
    if workers>1
        _parallel_for(eachindex(tags),workers) do i
            @inbounds flags[i]=tags[i]<0
        end
    else
        @inbounds for i in eachindex(tags)
            flags[i]=tags[i]<0
        end
    end
    return flags
end

function _scan_out_of_range!(out::Vector{Int8},cells::AbstractMatrix{<:Integer},
                             nn::Integer,workers::Int)
    ncols=size(cells,2);nrows=size(cells,1)
    if workers>1
        _parallel_for(1:ncols,workers) do cell
            local_index=Int8(0)
            for row in 1:nrows
                value=cells[row,cell]
                if value<1 || value>nn
                    local_index=Int8(row);break
                end
            end
            out[cell]=local_index
        end
    else
        @inbounds for cell in 1:ncols
            local_index=Int8(0)
            for row in 1:nrows
                value=cells[row,cell]
                if value<1 || value>nn
                    local_index=Int8(row);break
                end
            end
            out[cell]=local_index
        end
    end
    return out
end

function _mesh_structure_messages!(messages::Vector{String},m::Mesh;
                                   require_finite_coords::Bool=true)
    valid=true
    workers=_parallel_workers()
    if require_finite_coords
        if workers>1
            # One flag per node column; the serial walk emits every offending
            # node in ascending order, identical to the fused scan.
            bad_nodes=_scan_nonfinite_nodes!(
                Vector{Bool}(undef,nnodes(m)),m.coords,workers)
            for i in eachindex(bad_nodes)
                bad_nodes[i] || continue
                push!(messages,"node $i has a non-finite coordinate")
                valid=false
            end
        else
            @inbounds for i in 1:nnodes(m),dimension in 1:3
                if !isfinite(m.coords[dimension,i])
                    push!(messages,"node $i has a non-finite coordinate")
                    valid=false
                    break
                end
            end
        end
    end
    for (what,cells,tags) in (("segment",m.segs,m.seg_tag),
                              ("triangle",m.tris,m.tri_tag),
                              ("tet",m.tets,m.tet_tag))
        if length(tags)!=size(cells,2)
            push!(messages,"$what tag length $(length(tags)) does not match cell count $(size(cells,2))")
            valid=false
        end
        # First negative tag and first out-of-range cell keep their serial
        # index: disjoint flags are reduced in traversal order. The serial
        # path fuses both early-exit scans — no flag vectors materialize.
        if workers>1
            negative=_scan_negative_tags!(Vector{Bool}(undef,length(tags)),tags,workers)
            index=findfirst(identity,negative)
            if index!==nothing
                tag=tags[index]
                push!(messages,"$what tag $index is negative ($tag)")
                valid=false
            end
            out_of_range=_scan_out_of_range!(
                Vector{Int8}(undef,size(cells,2)),cells,nnodes(m),workers)
            index=findfirst(!iszero,out_of_range)
            if index!==nothing
                value=cells[Int(out_of_range[index]),index]
                push!(messages,"$what $index references node $value outside 1:$(nnodes(m))")
                valid=false
            end
        else
            @inbounds for (i,tag) in pairs(tags)
                if tag<0
                    push!(messages,"$what tag $i is negative ($tag)")
                    valid=false
                    break
                end
            end
            bad=false
            @inbounds for cell in axes(cells,2)
                for local_index in axes(cells,1)
                    value=cells[local_index,cell]
                    if !(1<=value<=nnodes(m))
                        push!(messages,"$what $cell references node $value outside 1:$(nnodes(m))")
                        valid=false;bad=true
                        break
                    end
                end
                bad && break
            end
        end
    end
    return valid
end

function _assert_mesh_structure(m::Mesh,caller::AbstractString;
                                require_finite_coords::Bool=true)
    messages=String[]
    _mesh_structure_messages!(messages,m;
                              require_finite_coords=require_finite_coords) ||
        throw(ArgumentError(
            "$caller: invalid mutable mesh structure — "*join(messages,"; ")))
    return nothing
end

"""
    mesh_crc(m) -> NamedTuple

Deterministic regression checksum:
`(n_nodes, n_segs, n_tris, n_tets, bbox, dihedral (min,mean), radius-edge
(min,mean), n_boundary_faces, sha)` where `sha` is the SHA-256 of the mesh's
*canonically sorted* connectivity (invariant to per-cell vertex order and cell
order — so it tracks topology, not incidental labelling).
"""
function mesh_crc(m::Mesh)
    _assert_mesh_structure(m,"mesh_crc")
    lo,hi=_bounding_box(m)
    # tet quality aggregates
    dmin = Inf; dsum = 0.0; remin = Inf; resum = 0.0; nt = ntets(m)
    radius_sum_overflowed = false
    @inbounds for t in 1:nt
        a = node(m, m.tets[1,t]); b = node(m, m.tets[2,t])
        c = node(m, m.tets[3,t]); d = node(m, m.tets[4,t])
        dmn, _ = tet_dihedral_extrema(a, b, c, d)
        dmn < dmin && (dmin = dmn); dsum += dmn
        re = tet_radius_edge(a, b, c, d)
        re < remin && (remin = re)
        if radius_sum_overflowed
            # Ratios are nonnegative, so this online mean cannot overflow
            # when the individual ratios are finite. A truly infinite ratio
            # still produces an infinite mean on subsequent cells.
            resum = isinf(resum) || isinf(re) ? Inf : resum + (re-resum)/t
        else
            total = resum + re
            if isinf(total) && isfinite(resum) && isfinite(re)
                resum = resum/t + re/t
                radius_sum_overflowed = true
            else
                resum = total
            end
        end
    end
    dihedral = nt == 0 ? (0.0, 0.0) : (dmin, dsum/nt)
    radedge  = nt == 0 ? (0.0, 0.0) :
               (remin, radius_sum_overflowed ? resum : resum/nt)
    nbf = nt == 0 ? 0 : length(first(boundary_faces(m.tets)))

    return (n_nodes = nnodes(m), n_segs = nsegs(m), n_tris = ntris(m), n_tets = nt,
            bbox = (lo, hi), dihedral = dihedral, radius_edge = radedge,
            n_boundary_faces = nbf, sha = _connectivity_sha(m))
end

"""SHA-256 (hex) of canonicalized connectivity: each cell's vertices sorted, then
cells sorted lexicographically, per cell type, hashed as little-endian Int32."""
function _connectivity_sha(m::Mesh)
    ctx = SHA.SHA2_256_CTX()
    _hash_cells!(ctx, m.segs, 2)
    _hash_cells!(ctx, m.tris, 3)
    _hash_cells!(ctx, m.tets, 4)
    return bytes2hex(SHA.digest!(ctx))
end

function _hash_cells!(ctx, cells::AbstractMatrix{<:Integer}, k::Int)
    n = size(cells, 2)
    rows = Vector{NTuple{4,Int32}}(undef, n)   # pad to 4 for a uniform key type
    @inbounds for j in 1:n
        a = Int32(cells[1,j]); b = Int32(cells[2,j])
        if k == 2
            (a, b) = _sort2(a, b); rows[j] = (a, b, Int32(0), Int32(0))
        elseif k == 3
            c = Int32(cells[3,j]); (a, b, c) = _sort3(a, b, c); rows[j] = (a, b, c, Int32(0))
        else
            c = Int32(cells[3,j]); d = Int32(cells[4,j])
            s = _sort4(a, b, c, d); rows[j] = s
        end
    end
    sort!(rows)
    buf = Vector{UInt8}(undef, 16)
    @inbounds for r in rows
        _put_i32!(buf, 1, r[1]); _put_i32!(buf, 5, r[2])
        _put_i32!(buf, 9, r[3]); _put_i32!(buf, 13, r[4])
        SHA.update!(ctx, buf)
    end
    # length tag so [] vs [] of different type can't collide
    tag = UInt8[k % UInt8, (n % 256) % UInt8, ((n >> 8) % 256) % UInt8, ((n >> 16) % 256) % UInt8]
    SHA.update!(ctx, tag)
end

@inline function _sort4(a, b, c, d)
    # sort 4 Int32 ascending (branchy but tiny/allocation-free)
    if a > b; a, b = b, a; end
    if c > d; c, d = d, c; end
    if a > c; a, c = c, a; end
    if b > d; b, d = d, b; end
    if b > c; b, c = c, b; end
    return (a, b, c, d)
end

@inline function _put_i32!(buf, off, v::Int32)
    u = reinterpret(UInt32, v)
    @inbounds buf[off]   = u % UInt8
    @inbounds buf[off+1] = (u >> 8)  % UInt8
    @inbounds buf[off+2] = (u >> 16) % UInt8
    @inbounds buf[off+3] = (u >> 24) % UInt8
    return nothing
end

"""One-line human-readable form of a `mesh_crc` result for STATUS.md logging."""
function crc_string(crc)
    lo, hi = crc.bbox
    return string(
        "nodes=", crc.n_nodes, " segs=", crc.n_segs, " tris=", crc.n_tris,
        " tets=", crc.n_tets,
        " bbox=[", round.(lo; sigdigits=6), "→", round.(hi; sigdigits=6), "]",
        " dihedral(min,mean)=", round.(crc.dihedral; sigdigits=5),
        " radedge(min,mean)=", round.(crc.radius_edge; sigdigits=5),
        " bfaces=", crc.n_boundary_faces,
        " sha=", crc.sha[1:16], "…")
end

end # module MeshTypes
