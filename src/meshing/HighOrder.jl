"""
    HighOrder

High-order (curved) elements. This module generates
**quadratic (10-node, P2) tetrahedra** from a linear tet [`Mesh`](@ref) by adding
one shared node at the midpoint of every edge, in Gmsh's type-11 node order
(4 corners, then the 6 edge nodes on edges `(1,2),(2,3),(3,1),(1,4),(3,4),(2,4)`).
The same construction lifts linear triangles to **quadratic (6-node, P2)
triangles** in Gmsh's type-9 order (3 corners, then edge nodes on `(1,2)`,
`(2,3)`, `(3,1)`), certified by the exact degree-4 Bernstein bound of the Gram
determinant `|∂x/∂r × ∂x/∂s|²`, and linear segments to **quadratic (3-node, P2)
segments** in Gmsh's type-8 order (endpoints, then the mid-node), certified by
the exact degree-2 Bernstein bound of the squared speed `|∂x/∂ξ|²` on `[-1,1]`.

Edge nodes use the correctly rounded Float64 midpoint. When the mathematical
average is representable, straight-sided P2 is geometrically identical to the
linear mesh; [`p2_volume`](@ref) always measures the actual stored isoparametric
mapping. [`curve_to_cylinder!`](@ref) / [`curve_to_surface!`](@ref) then curve
edge nodes onto the true boundary geometry for curved-boundary accuracy.

Curving is done safely: only mid-nodes on genuine **boundary-surface edges** are
moved (never interior chords — moving those tangles the volume), and every
projection is reverted unless every incident element has a strictly positive
exact cubic-Bernstein Jacobian certificate over the whole reference tetrahedron.
Thus a between-sample fold cannot pass the guard.

The same exact-Bernstein certification is extended to the curved non-simplex
reference families by [`p2_quad_min_jacobian`](@ref) (gmsh type-10 9-node
quadrangle, degree-(6,6) tensor-Bernstein bound of the Gram determinant
`|∂x/∂u × ∂x/∂v|²`), [`p2_hex_min_jacobian`](@ref) (gmsh type-12 27-node
hexahedron, degree-(5,5,5) bound of `det ∂x/∂(u,v,w)`) and
[`p2_prism_min_jacobian`](@ref) (gmsh type-13 18-node prism,
triangle-degree-4 × line-degree-5 product-Bernstein bound of the same signed
determinant).
"""
module HighOrder
import ..FilePublish

using ..MeshTypes: Mesh, MeshDiagnostic, node, boundary_faces
using ..MeshQuadrature: mesh_integration_points
using ..Refine: _midpoint_coordinate
import ..Elements: msh_dimension
import ..MeshTypes: nnodes, nsegs, ntris, ntets, validate  # extended for P2 types
using Printf: @printf

export P2Mesh, P2SegMesh, P2TriMesh, p2_segmesh, p2_tetmesh, p2_trimesh,
       p2_seg_length, p2_volume, p2_tri_area,
       write_msh_p2, curve_to_curve!, curve_to_cylinder!, curve_to_surface!,
       p2_min_jacobian, p2_seg_min_jacobian, p2_tri_min_jacobian,
       p2_quad_min_jacobian, p2_hex_min_jacobian, p2_prism_min_jacobian,
       optimize_p2_tet_interior!, optimize_p2_interior!

const _P2_EDGE_SLOTS = ((5, 1, 2), (6, 2, 3), (7, 3, 1),
                        (8, 1, 4), (9, 3, 4), (10, 2, 4))

"""
    P2Mesh(coords, tet10; tet_tag=zeros)

Quadratic tet mesh: `coords` is `3 × N` (original corners followed by edge-mid
nodes); `tet10` is `10 × ntet` in gmsh type-11 order; and `tet_tag` stores one
nonnegative physical/region tag per element. Inputs are copied. The arrays remain
mutable, and public consumers revalidate their structural invariants before use.
"""
struct P2Mesh
    coords::Matrix{Float64}
    tet10::Matrix{Int32}
    tet_tag::Vector{Int32}
    function P2Mesh(coords, tet10;
                    tet_tag=zeros(Int32,
                                  tet10 isa AbstractMatrix ? size(tet10, 2) : 0),
                    require_positive_tets::Bool=true,
                    _check_geometry::Bool=true)
        coords isa AbstractMatrix || throw(ArgumentError(
            "P2Mesh: coords must be a matrix"))
        tet10 isa AbstractMatrix || throw(ArgumentError(
            "P2Mesh: tet10 must be a matrix"))
        tet_tag isa AbstractVector || throw(ArgumentError(
            "P2Mesh: tet_tag must be a vector"))
        size(coords, 1) == 3 || throw(ArgumentError("P2Mesh: coords must be 3 × nnodes"))
        size(tet10, 1) == 10 || throw(ArgumentError("P2Mesh: tet10 must be 10 × ntets"))
        length(tet_tag) == size(tet10, 2) || throw(ArgumentError(
            "P2Mesh: tet_tag length mismatch"))
        (eltype(coords) <: Bool || any(value -> value isa Bool, coords)) &&
            throw(ArgumentError("P2Mesh: coordinates must not be Bool"))
        (eltype(tet10) <: Bool || any(value -> value isa Bool, tet10)) &&
            throw(ArgumentError("P2Mesh: connectivity must not be Bool"))
        (eltype(tet_tag) <: Bool || any(value -> value isa Bool, tet_tag)) &&
            throw(ArgumentError("P2Mesh: tags must not be Bool"))
        nn = size(coords, 2)
        size(tet10,2)<=typemax(Int32) ||
            throw(ArgumentError("P2Mesh: tetrahedron count exceeds the Int32 topology limit"))
        nn <= typemax(Int32) ||
            throw(ArgumentError("P2Mesh: $nn nodes exceed the Int32 indexing limit"))
        C = try
            Matrix{Float64}(coords)
        catch err
            err isa InterruptException && rethrow()
            err isa OutOfMemoryError && rethrow()
            throw(ArgumentError(
                "P2Mesh: coordinates must be representable as Float64: " *
                sprint(showerror, err)))
        end
        T = try
            Matrix{Int32}(tet10)
        catch err
            err isa InterruptException && rethrow()
            err isa OutOfMemoryError && rethrow()
            throw(ArgumentError("P2Mesh: connectivity must fit Int32: " *
                                sprint(showerror, err)))
        end
        tags = try
            Vector{Int32}(tet_tag)
        catch err
            err isa InterruptException && rethrow()
            err isa OutOfMemoryError && rethrow()
            throw(ArgumentError("P2Mesh: tags must fit Int32: " *
                                sprint(showerror, err)))
        end
        _check_p2_arrays(C, T, tags, "P2Mesh";
                         require_positive_tets=require_positive_tets,
                         _check_geometry)
        new(C, T, tags)
    end
end

function _check_p2_arrays(coords::Matrix{Float64}, tet10::Matrix{Int32},
                          tet_tag::Vector{Int32}, caller::AbstractString;
                          require_positive_tets::Bool=true,
                          _check_geometry::Bool=true)
    size(coords, 1) == 3 || throw(ArgumentError(
        "$caller: coords storage must have three rows"))
    size(tet10, 1) == 10 || throw(ArgumentError(
        "$caller: tet10 storage must have ten rows"))
    nn = size(coords, 2)
    ne = size(tet10, 2)
    nn <= typemax(Int32) || throw(ArgumentError(
        "$caller: node count exceeds the Int32 indexing limit"))
    ne <= typemax(Int32) || throw(ArgumentError(
        "$caller: tetrahedron count exceeds the Int32 topology limit"))
    length(tet_tag) == ne || throw(ArgumentError(
        "$caller: tet_tag length does not match the tetrahedron count"))
    @inbounds for i in axes(coords, 2), d in 1:3
        isfinite(coords[d, i]) || throw(ArgumentError(
            "$caller: node $i has a non-finite coordinate"))
    end
    @inbounds for t in axes(tet10, 2)
        tag = tet_tag[t]
        tag >= 0 || throw(ArgumentError(
            "$caller: tet $t has negative tag $tag"))
        for k in 1:10
            value = tet10[k, t]
            1 <= value <= nn || throw(ArgumentError(
                "$caller: tet $t references node $value outside 1:$nn"))
            for j in 1:k-1
                tet10[j, t] != value || throw(ArgumentError(
                    "$caller: tet $t repeats node $value"))
            end
        end
    end
    ne == 0 && return nothing

    if _check_geometry
        linear = Mesh(coords; tets=Matrix(@view tet10[1:4, :]))
        diagnostic = validate(linear; require_positive_tets=require_positive_tets)
        diagnostic.ok || throw(ArgumentError(
            "$caller: linear corner complex is invalid — " *
            join(diagnostic.messages, "; ")))
    end
    edge_mid = Dict{Tuple{Int32,Int32},Int32}()
    mid_edge = Dict{Int32,Tuple{Int32,Int32}}()
    corners = Set{Int32}(@view tet10[1:4, :])
    edge_bound=min(Base.checked_mul(6,ne),nn-length(corners))
    sizehint!(edge_mid,edge_bound)
    sizehint!(mid_edge,edge_bound)
    @inbounds for t in axes(tet10, 2), (slot, i, j) in _P2_EDGE_SLOTS
        a = tet10[i, t]
        b = tet10[j, t]
        key = minmax(a, b)
        mid = tet10[slot, t]
        old = get(edge_mid, key, Int32(0))
        (old == 0 || old == mid) || throw(ArgumentError(
            "$caller: edge $key uses inconsistent mid-nodes $old and $mid"))
        old_edge = get(mid_edge, mid, nothing)
        (old_edge === nothing || old_edge == key) || throw(ArgumentError(
            "$caller: mid-node $mid is reused by distinct edges $old_edge and $key"))
        edge_mid[key] = mid
        mid_edge[mid] = key
    end
    for mid in keys(mid_edge)
        mid in corners && throw(ArgumentError(
            "$caller: node $mid is used as both a corner and an edge mid-node"))
    end
    return nothing
end

function _require_p2_structure(p::P2Mesh, caller::AbstractString)
    _check_p2_arrays(p.coords, p.tet10, p.tet_tag, caller)
    return nothing
end

"""
    validate(p::P2Mesh) -> MeshDiagnostic

Validate P2 storage, shared-edge ownership, the positive linear corner complex,
and the exact global positive-Jacobian certificate of every quadratic element.
"""
function validate(p::P2Mesh)
    try
        _require_p2_structure(p, "P2Mesh validation")
    catch err
        err isa InterruptException && rethrow()
        err isa OutOfMemoryError && rethrow()
        err isa ArgumentError || rethrow()
        return MeshDiagnostic(false, [sprint(showerror, err)])
    end
    uncertified = 0
    @inbounds for t in 1:ntets(p)
        _p2_bernstein_bound(p.coords, p.tet10, t)[1] || (uncertified += 1)
    end
    messages = uncertified == 0 ? String[] :
        ["$uncertified quadratic tets lack a global positive-Jacobian certificate"]
    return MeshDiagnostic(isempty(messages), messages)
end

nnodes(p::P2Mesh) = size(p.coords, 2)
ntets(p::P2Mesh) = size(p.tet10, 2)

@inline function _p2_limit(value, name::AbstractString, caller::AbstractString)
    (value isa Integer && !(value isa Bool)) || throw(ArgumentError(
        "$caller: $name must be an integer other than Bool"))
    0 <= value <= typemax(Int32) || throw(ArgumentError(
        "$caller: $name must lie in 0:$(typemax(Int32))"))
    return Int(value)
end

@inline function _p2_checked_mul(x::Int, y::Int, what::AbstractString,
                                 caller::AbstractString)
    try
        return Base.checked_mul(x, y)
    catch err
        err isa InterruptException && rethrow()
        err isa OverflowError || rethrow()
        throw(ArgumentError(
            "$caller: $what count overflows the platform Int limit"))
    end
end

@inline function _p2_checked_add(x::Int, y::Int, what::AbstractString,
                                 caller::AbstractString)
    try
        return Base.checked_add(x, y)
    catch err
        err isa InterruptException && rethrow()
        err isa OverflowError || rethrow()
        throw(ArgumentError(
            "$caller: $what count overflows the platform Int limit"))
    end
end

@inline _p2_edge(a::Int32, b::Int32) = a < b ? (a, b) : (b, a)

"""
    p2_tetmesh(m::Mesh;
               max_nodes=typemax(Int32),
               max_tets=typemax(Int32)) -> P2Mesh

Convert a linear tet mesh to quadratic tets, sharing one correctly rounded
Float64 mid-node per edge (so the node count grows by exactly the number of
unique edges). The input tetrahedron tags are preserved. `max_nodes` and
`max_tets` are nonnegative allocation limits bounded by `typemax(Int32)`.
"""
function p2_tetmesh(m::Mesh;
                    max_nodes=typemax(Int32),
                    max_tets=typemax(Int32),
                    require_positive_tets::Bool=true)
    node_limit = _p2_limit(max_nodes, "max_nodes", "p2_tetmesh")
    tet_limit = _p2_limit(max_tets, "max_tets", "p2_tetmesh")
    diagnostic = validate(m; require_positive_tets=require_positive_tets)
    diagnostic.ok || throw(ArgumentError(
        "p2_tetmesh: input mesh is invalid — " * join(diagnostic.messages, "; ")))
    nn = nnodes(m)
    nt = ntets(m)
    nn <= node_limit || throw(ArgumentError(
        "p2_tetmesh: $nn input nodes exceed max_nodes=$node_limit"))
    nt <= tet_limit || throw(ArgumentError(
        "p2_tetmesh: $nt input tetrahedra exceed max_tets=$tet_limit"))
    nt == 0 && return P2Mesh(
        m.coords, Matrix{Int32}(undef, 10, 0); tet_tag=m.tet_tag,
        require_positive_tets=require_positive_tets)

    edge_records = _p2_checked_mul(6, nt, "edge-record", "p2_tetmesh")
    _p2_checked_mul(edge_records, sizeof(NTuple{2,Int32}), "edge-record byte", "p2_tetmesh")
    edges = Vector{NTuple{2,Int32}}()
    edge_ids = Dict{NTuple{2,Int32},Int32}()
    available_nodes = node_limit - nn
    function register_edge(a::Int32, b::Int32)
        edge = _p2_edge(a, b)
        old = get(edge_ids, edge, Int32(0))
        old != 0 && return old
        length(edges) < available_nodes || throw(ArgumentError(
            "p2_tetmesh: quadratic output requires more than max_nodes=$node_limit"))
        push!(edges, edge)
        node_id = Int32(nn + length(edges))
        edge_ids[edge] = node_id
        return node_id
    end
    @inbounds for t in 1:nt, (_, i, j) in _P2_EDGE_SLOTS
        register_edge(m.tets[i, t], m.tets[j, t])
    end

    final_nodes = _p2_checked_add(nn, length(edges), "quadratic node", "p2_tetmesh")
    final_nodes <= typemax(Int32) || throw(ArgumentError(
        "p2_tetmesh: quadratic node count exceeds Int32 indexing"))
    coordinate_entries = _p2_checked_mul(3, final_nodes, "coordinate entry", "p2_tetmesh")
    connectivity_entries = _p2_checked_mul(10, nt, "connectivity entry", "p2_tetmesh")
    _p2_checked_mul(coordinate_entries, sizeof(Float64), "coordinate byte", "p2_tetmesh")
    _p2_checked_mul(connectivity_entries, sizeof(Int32), "connectivity byte", "p2_tetmesh")
    _p2_checked_mul(nt, sizeof(Int32), "tag byte", "p2_tetmesh")

    coords = Matrix{Float64}(undef, 3, final_nodes)
    @inbounds for i in 1:nn, d in 1:3
        coords[d, i] = m.coords[d, i]
    end
    @inbounds for (index, edge) in pairs(edges)
        a, b = edge
        pa = node(m, a)
        pb = node(m, b)
        midpoint = (_midpoint_coordinate(pa[1], pb[1]),
                    _midpoint_coordinate(pa[2], pb[2]),
                    _midpoint_coordinate(pa[3], pb[3]))
        all(isfinite, midpoint) || throw(ArgumentError(
            "p2_tetmesh: edge $edge has a non-finite midpoint"))
        (midpoint != pa && midpoint != pb) || throw(ArgumentError(
            "p2_tetmesh: edge $edge midpoint is below Float64 coordinate resolution"))
        output_node = nn + index
        coords[1, output_node] = midpoint[1]
        coords[2, output_node] = midpoint[2]
        coords[3, output_node] = midpoint[3]
    end

    tet10 = Matrix{Int32}(undef, 10, nt)
    @inbounds for t in 1:nt
        for corner in 1:4
            tet10[corner, t] = m.tets[corner, t]
        end
        for (slot, i, j) in _P2_EDGE_SLOTS
            tet10[slot, t] = edge_ids[_p2_edge(m.tets[i, t], m.tets[j, t])]
        end
    end
    return P2Mesh(coords, tet10; tet_tag=m.tet_tag,
                  require_positive_tets=require_positive_tets)
end

"""
Total isoparametric volume of a P2 mesh. The P2 Jacobian determinant is cubic, so
its exact cubic Bernstein coefficients integrate to their sum divided by 120.
Every element first has to pass the exact global Bernstein positivity certificate;
the positive coefficients are then accumulated with 256-bit arithmetic before the
single `Float64` result conversion. A folded element cannot be hidden by absolute
values or sampled quadrature. For a straight-sided P2 tet this reduces to its
linear corner-tet volume.
"""
function p2_volume(p::P2Mesh)
    _require_p2_structure(p, "p2_volume")
    return setprecision(BigFloat, 256) do
        total = BigFloat(0)
        @inbounds for t in 1:ntets(p)
            sums, scaleexp = _p2_bernstein_coeffs(p.coords,p.tet10,t)
            all(>(0), sums) ||
                throw(ArgumentError("p2_volume: tet $t lacks a global positive-Jacobian certificate"))
            for i in eachindex(sums)
                total += ldexp(BigFloat(sums[i]) / _B3_NPERM[i], scaleexp) / 120
            end
        end
        v = Float64(total)
        (isfinite(v) && (v > 0 || ntets(p) == 0)) ||
            throw(ArgumentError("p2_volume: total volume is not representable as a positive Float64"))
        v
    end
end

# ════════════════════════════════════════════════════════════════════════════════
# P2 element validity — exact global cubic-Bernstein Jacobian certificate.
# ════════════════════════════════════════════════════════════════════════════════
# Reference tet corners N1=(0,0,0),N2=(1,0,0),N3=(0,1,0),N4=(0,0,1);
# barycentric L1=1-r-s-t, L2=r, L3=s, L4=t.  Shape functions (type-11 order):
#   corner i : Li(2Li-1)  ->  grad = (4Li-1)·grad(Li)
#   edge(a,b): 4·La·Lb    ->  grad = 4·(La·grad(Lb) + Lb·grad(La))
# with grad(L1)=(-1,-1,-1), grad(L2)=(1,0,0), grad(L3)=(0,1,0), grad(L4)=(0,0,1).
@inline function _p2_grads(r::Real, s::Real, t::Real)
    L1=1.0-r-s-t; L2=r; L3=s; L4=t
    g1=(-(4L1-1), -(4L1-1), -(4L1-1))
    g2=(4L2-1, 0.0, 0.0)
    g3=(0.0, 4L3-1, 0.0)
    g4=(0.0, 0.0, 4L4-1)
    # edge(a,b) = 4(La·grad Lb + Lb·grad La)
    g5=(4*(L1*1.0 + L2*(-1.0)), 4*(L2*(-1.0)),           4*(L2*(-1.0)))          # (1,2)
    g6=(4*(L3*1.0),             4*(L2*1.0),               0.0)                    # (2,3)
    g7=(4*(L3*(-1.0)),          4*(L1*1.0 + L3*(-1.0)),   4*(L3*(-1.0)))          # (3,1)
    g8=(4*(L4*(-1.0)),          4*(L4*(-1.0)),            4*(L1*1.0 + L4*(-1.0))) # (1,4)
    g9=(0.0,                    4*(L4*1.0),               4*(L3*1.0))             # (3,4)
    g10=(4*(L4*1.0),            0.0,                      4*(L2*1.0))             # (2,4)
    return (g1,g2,g3,g4,g5,g6,g7,g8,g9,g10)
end

# At the four reference vertices J is affine.  Expanding
# det(ΣλᵢJᵢ) by its three columns groups the 4³ mixed determinants into the
# 20 degree-3 tetrahedral Bernstein coefficients.  Positivity of every exact
# coefficient proves det(J)>0 everywhere by the Bernstein convex-hull property.
const _REF_VERTEX_GRADS = let rv=((0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(0.,0.,1.))
    ntuple(4) do i
        g=_p2_grads(rv[i]...)
        ntuple(k -> (Int(g[k][1]),Int(g[k][2]),Int(g[k][3])),10)
    end
end
const _B3_MULTI = Tuple((a,b,c,3-a-b-c) for a in 0:3 for b in 0:3-a for c in 0:3-a-b)
const _B3_NPERM = Tuple(6 ÷ (factorial(q[1])*factorial(q[2])*factorial(q[3])*factorial(q[4]))
                         for q in _B3_MULTI)
const _B3_GROUP = let G=Array{Int8}(undef,4,4,4)
    for i in 1:4,j in 1:4,k in 1:4
        q=(count(==(1),(i,j,k)),count(==(2),(i,j,k)),
           count(==(3),(i,j,k)),count(==(4),(i,j,k)))
        G[i,j,k]=Int8(findfirst(==(q),_B3_MULTI))
    end
    G
end

# Exact IEEE-754 decomposition x = mantissa*2^exponent (finite x only).
@inline function _dyadic_parts(x::Float64)
    u=reinterpret(UInt64,x); eb=Int((u>>52)&0x7ff); frac=u&0x000fffffffffffff
    if eb==0
        m=BigInt(frac); e=-1074
    else
        m=BigInt(frac|0x0010000000000000); e=eb-1023-52
    end
    (u>>63)!=0 && (m=-m)
    return m,e
end

function _integer_element_coords(coords,conn,t::Integer,label::AbstractString)
    nnode=size(conn,1)
    C=Matrix{BigInt}(undef,3,nnode); exps=Vector{Int}(undef,3)
    @inbounds for d in 1:3
        parts=Vector{Tuple{BigInt,Int}}(undef,nnode); emin=typemax(Int)
        for k in 1:nnode
            x=coords[d,conn[k,t]]; isfinite(x) ||
                throw(ArgumentError("P2 Jacobian: $label $t has a non-finite coordinate"))
            parts[k]=_dyadic_parts(x)
            parts[k][1]!=0 && (emin=min(emin,parts[k][2]))
        end
        emin==typemax(Int) && (emin=0)
        base=parts[1][1]==0 ? BigInt(0) : parts[1][1]<<(parts[1][2]-emin)
        tz=typemax(Int)
        for k in 1:nnode
            m,e=parts[k]
            q=(m==0 ? BigInt(0) : m<<(e-emin))-base
            C[d,k]=q; q!=0 && (tz=min(tz,trailing_zeros(q)))
        end
        if tz!=typemax(Int) && tz>0
            for k in 1:nnode; C[d,k] >>= tz; end
            emin += tz
        end
        exps[d]=emin
    end
    return C,exps
end

@inline function _mixed_det(J,i,j,k)
    x1=J[1,i];x2=J[2,i];x3=J[3,i]
    y1=J[4,j];y2=J[5,j];y3=J[6,j]
    z1=J[7,k];z2=J[8,k];z3=J[9,k]
    x1*(y2*z3-y3*z2)-y1*(x2*z3-x3*z2)+z1*(x2*y3-x3*y2)
end

function _p2_bernstein_coeffs(coords,tet10,t::Integer)
    C,exps=_integer_element_coords(coords,tet10,t,"tet")
    scaleexp=exps[1]+exps[2]+exps[3]
    J=Matrix{BigInt}(undef,9,4)
    @inbounds for q in 1:4,c in 1:3,d in 1:3
        s=BigInt(0)
        for k in 1:10
            g=_REF_VERTEX_GRADS[q][k][c]
            g!=0 && (s += C[d,k]*g)
        end
        J[d+3(c-1),q]=s
    end
    sums=[BigInt(0) for _ in 1:20]
    @inbounds for i in 1:4,j in 1:4,k in 1:4
        g=Int(_B3_GROUP[i,j,k]); sums[g]+=_mixed_det(J,i,j,k)
    end
    return sums,scaleexp
end

function _p2_bernstein_bound(coords,tet10,t::Integer)
    sums,scaleexp=_p2_bernstein_coeffs(coords,tet10,t)
    mini=1
    @inbounds for i in 2:20
        sums[i]*_B3_NPERM[mini] < sums[mini]*_B3_NPERM[i] && (mini=i)
    end
    return all(>(0),sums),sums[mini],_B3_NPERM[mini],scaleexp
end

function _bound_float(n::BigInt,d::Int,e::Int)
    setprecision(BigFloat,128) do
        y=Float64(ldexp(BigFloat(n)/d,e))
        y==0.0 && n>0 && return nextfloat(0.0)
        y==0.0 && n<0 && return -nextfloat(0.0)
        y
    end
end

"""
    p2_min_jacobian(p::P2Mesh) -> Float64

Minimum exact degree-3 Bernstein coefficient of the P2 isoparametric Jacobian
determinant over all elements, returned as `Float64`. It is a conservative global
lower bound: `> 0` formally certifies every element over the whole reference
tetrahedron; `≤ 0` means the mesh is not certified (and may be folded). For a
straight-sided mesh this equals `6·min tet volume > 0`.
"""
function p2_min_jacobian(p::P2Mesh)
    _require_p2_structure(p, "p2_min_jacobian")
    ntets(p) == 0 && return 0.0
    mn = Inf
    for t in 1:ntets(p)
        _,n,dn,e = _p2_bernstein_bound(p.coords,p.tet10,t)
        d = _bound_float(n,dn,e)
        d < mn && (mn = d)
    end
    return mn
end

# ════════════════════════════════════════════════════════════════════════════════
# Curving edge nodes onto boundary geometry (safe: boundary edges only + validity)
# ════════════════════════════════════════════════════════════════════════════════
# mid-node → its two corner endpoints, and mid-node → incident tet list.
function _mid_maps(p::P2Mesh)
    endp = Dict{Int32, Tuple{Int32,Int32}}()
    midtets = Dict{Int32, Vector{Int32}}()
    @inbounds for t in 1:ntets(p), (sl,i,j) in _P2_EDGE_SLOTS
        m = p.tet10[sl,t]
        endp[m] = (p.tet10[i,t], p.tet10[j,t])
        push!(get!(() -> Int32[], midtets, m), Int32(t))
    end
    return endp, midtets
end

# undirected corner-edges that lie on a boundary surface face (of the linear tets).
function _boundary_corner_edges(p::P2Mesh)
    bf, _ = boundary_faces(@view p.tet10[1:4, :])
    edges = Set{Tuple{Int32,Int32}}()
    for f in bf
        a,b,c = f[1],f[2],f[3]
        push!(edges, minmax(a,b)); push!(edges, minmax(b,c)); push!(edges, minmax(a,c))
    end
    return edges
end

# `factor * bounding-box diagonal`, evaluated without first overflowing the
# physical diagonal or losing a narrow span at a large translation.
function _scaled_bbox_diag(coords::Matrix{Float64}, factor::Float64)
    lo1=lo2=lo3=Inf; hi1=hi2=hi3=-Inf
    @inbounds for i in axes(coords,2)
        x=coords[1,i]; y=coords[2,i]; z=coords[3,i]
        x<lo1 && (lo1=x); x>hi1 && (hi1=x)
        y<lo2 && (lo2=y); y>hi2 && (hi2=y)
        z<lo3 && (lo3=z); z>hi3 && (hi3=z)
    end
    scale = max(abs(lo1), abs(lo2), abs(lo3), abs(hi1), abs(hi2), abs(hi3))
    scale == 0 && return 0.0
    span(lo, hi) = signbit(lo) == signbit(hi) ?
        (hi - lo) / scale : hi / scale - lo / scale
    normalized = hypot(span(lo1, hi1), span(lo2, hi2), span(lo3, hi3))
    value = setprecision(BigFloat, 128) do
        Float64(BigFloat(factor) * BigFloat(scale) * BigFloat(normalized))
    end
    isfinite(value) || throw(ArgumentError(
        "P2 curving: displacement tolerance overflowed Float64"))
    return value
end

@inline function _moved_beyond(a::NTuple{3,Float64},
                               b::NTuple{3,Float64}, tolerance::Float64)
    dx = a[1] - b[1]
    dy = a[2] - b[2]
    dz = a[3] - b[3]
    all(isfinite, (dx, dy, dz)) || return true
    return hypot(dx, dy, dz) > tolerance
end

# Core curving. `qualifies(a,b)::Bool` gates on the two corner endpoints; `project`
# snaps a point onto the surface. Only boundary-surface edges are curved, and any
# projection whose incident elements lack an exact global positive-Jacobian
# certificate is reverted (so the mesh never gains an inverted element). Deterministic (mid-nodes
# processed in ascending id order). Returns the number of nodes actually moved.
function _curve_boundary!(p::P2Mesh, qualifies, project; rtol::Float64=1e-6)
    _require_p2_structure(p, "P2 curving")
    ntets(p) == 0 && return 0
    @inbounds for t in 1:ntets(p)
        _p2_bernstein_bound(p.coords,p.tet10,t)[1] ||
            throw(ArgumentError("P2 curving: input tet $t lacks a global positive-Jacobian certificate"))
    end
    bnd = _boundary_corner_edges(p)
    endp, midtets = _mid_maps(p)
    movetol = _scaled_bbox_diag(p.coords, rtol)
    ncurved = 0
    originals = Vector{Tuple{Int32,NTuple{3,Float64}}}()
    try
        for mid in sort!(collect(keys(endp)))
            a, b = endp[mid]
            (minmax(a,b) in bnd) || continue        # boundary-surface edge only
            qualifies(a, b) || continue             # geometric predicate on endpoints
            old = @inbounds (p.coords[1,mid], p.coords[2,mid], p.coords[3,mid])
            raw = project(old...)
            q = _input_point3(raw, "P2 curving: project result")
            all(isfinite, q) || continue
            push!(originals, (mid, old))
            @inbounds begin
                p.coords[1,mid]=q[1]
                p.coords[2,mid]=q[2]
                p.coords[3,mid]=q[3]
            end
            ok = true
            for t in midtets[mid]
                certified,_,_,_ = _p2_bernstein_bound(p.coords,p.tet10,t)
                certified || (ok=false;break)
            end
            if ok
                _moved_beyond(q, old, movetol) && (ncurved += 1)
            else
                @inbounds begin
                    p.coords[1,mid]=old[1]
                    p.coords[2,mid]=old[2]
                    p.coords[3,mid]=old[3]
                end
            end
        end
    catch
        for (mid, old) in Iterators.reverse(originals)
            @inbounds begin
                p.coords[1,mid]=old[1]
                p.coords[2,mid]=old[2]
                p.coords[3,mid]=old[3]
            end
        end
        rethrow()
    end
    return ncurved
end

"""
    curve_to_cylinder!(p::P2Mesh, center, axis, radius; rtol=1e-6) -> n_curved

Curve the quadratic mesh onto a cylinder of the given `center`, `axis`, `radius`:
every **boundary-surface** edge whose *both* corner endpoints lie on the lateral
wall (radial distance `radius` from the axis, within `rtol`) has its mid-node
projected radially onto the exact cylinder — turning the straight chord into a
true curved P2 edge. Interior chords are never touched, and any projection that
would invert an incident element is reverted (see module docstring). Flat caps and
axial spokes stay straight. Returns the number of mid-nodes moved.
"""
function curve_to_cylinder!(p::P2Mesh, center, axis, radius; rtol=1e-6)
    R = _input_float(radius, "curve_to_cylinder!: radius")
    c = _input_point3(center, "curve_to_cylinder!: center")
    (isfinite(R) && R > 0) ||
        throw(ArgumentError("curve_to_cylinder!: radius must be finite and positive (got $radius)"))
    (isfinite(c[1]) && isfinite(c[2]) && isfinite(c[3])) ||
        throw(ArgumentError("curve_to_cylinder!: center must be finite"))
    tolrel = _input_float(rtol, "curve_to_cylinder!: rtol")
    (isfinite(tolrel) && tolrel >= 0) ||
        throw(ArgumentError("curve_to_cylinder!: rtol must be finite and non-negative (got $rtol)"))
    ez = _unit3(_input_point3(axis, "curve_to_cylinder!: axis"))
    tol = tolrel * R
    isfinite(tol) || throw(ArgumentError("curve_to_cylinder!: rtol * radius overflowed Float64"))
    @inline function radial(x, y, z)
        rx=x-c[1]; ry=y-c[2]; rz=z-c[3]
        (isfinite(rx) && isfinite(ry) && isfinite(rz)) ||
            throw(ArgumentError("curve_to_cylinder!: coordinate subtraction overflowed Float64"))
        ax = rx*ez[1] + ry*ez[2] + rz*ez[3]
        vx=rx-ax*ez[1]; vy=ry-ax*ez[2]; vz=rz-ax*ez[3]
        d=hypot(vx,vy,vz)
        (isfinite(ax) && isfinite(vx) && isfinite(vy) && isfinite(vz) && isfinite(d)) ||
            throw(ArgumentError("curve_to_cylinder!: radial projection overflowed Float64"))
        (d, ax, vx, vy, vz)
    end
    onwall(v::Integer) = abs(radial(p.coords[1,v], p.coords[2,v], p.coords[3,v])[1] - R) <= tol
    qualifies(a::Integer, b::Integer) = onwall(a) && onwall(b)
    function project(x, y, z)
        d, ax, vx, vy, vz = radial(x, y, z)
        d == 0 && return (Inf, Inf, Inf)          # on the axis — unprojectable, skip
        (c[1] + ax*ez[1] + (vx/d)*R,
         c[2] + ax*ez[2] + (vy/d)*R,
         c[3] + ax*ez[3] + (vz/d)*R)
    end
    return _curve_boundary!(p, qualifies, project; rtol=tolrel)
end

@inline function _unit3(a)
    l = hypot(a[1],a[2],a[3])
    (isfinite(l) && l > 0) ||
        throw(ArgumentError("curve_to_cylinder!: axis must have finite positive length"))
    (a[1]/l, a[2]/l, a[3]/l)
end

function _input_float(x, what::AbstractString)
    (x isa Real && !(x isa Bool)) || throw(ArgumentError(
        "$what must be a real number other than Bool"))
    y = try
        Float64(x)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$what must be representable as Float64"))
    end
    return y
end

function _input_point3(p, what::AbstractString)
    (p isa Tuple || p isa AbstractVector) || throw(ArgumentError(
        "$what must contain exactly three real coordinates"))
    length(p) == 3 || throw(ArgumentError(
        "$what must contain exactly three real coordinates"))
    try
        return (_input_float(p[1], what), _input_float(p[2], what), _input_float(p[3], what))
    catch err
        err isa InterruptException && rethrow()
        err isa ArgumentError && rethrow()
        throw(ArgumentError("$what must contain three real coordinates"))
    end
end

"""
    curve_to_surface!(p::P2Mesh, project, on_surface; rtol=1e-6) -> n_curved

Curve the quadratic mesh onto an **arbitrary** target surface — the general form
of [`curve_to_cylinder!`](@ref). `project(x,y,z) -> (x,y,z)` snaps a point onto the
surface; `on_surface(x,y,z) -> Bool` tests whether a *corner* lies on it. A
mid-node is curved only when it sits on a genuine **boundary-surface edge** *and*
both its corner endpoints satisfy `on_surface` — interior chords (whose endpoints
may also lie on the surface) are never moved. Any projection that would invert an
incident element, or that returns a non-finite point, is reverted, so the result
never contains an inverted element. Returns the number of mid-nodes actually moved
(displacement > `rtol` × bounding-box diagonal).
"""
function curve_to_surface!(p::P2Mesh, project, on_surface; rtol=1e-6)
    tolrel = _input_float(rtol, "curve_to_surface!: rtol")
    (isfinite(tolrel) && tolrel >= 0) ||
        throw(ArgumentError("curve_to_surface!: rtol must be finite and non-negative (got $rtol)"))
    function onsurf(v::Integer)
        q = @inbounds on_surface(p.coords[1,v], p.coords[2,v], p.coords[3,v])
        q isa Bool || throw(ArgumentError("curve_to_surface!: on_surface must return Bool"))
        return q
    end
    qualifies(a::Integer, b::Integer) = onsurf(a) && onsurf(b)
    return _curve_boundary!(p, qualifies, (x,y,z) -> project(x,y,z); rtol=tolrel)
end

"""
    write_msh_p2(path, p::P2Mesh; tet_tag=p.tet_tag) -> path

Write a quadratic tet mesh as Gmsh MSH v2.2 with 10-node (type-11) elements.
The mesh's preserved tags are written by default. The destination is replaced
atomically only after all storage, tags, and Jacobians have been validated.
"""
function write_msh_p2(path, p::P2Mesh; tet_tag=p.tet_tag)
    path isa AbstractString || throw(ArgumentError(
        "write_msh_p2: path must be a string"))
    isempty(path) && throw(ArgumentError("write_msh_p2: path must not be empty"))
    tet_tag isa AbstractVector || throw(ArgumentError(
        "write_msh_p2: tet_tag must be a vector"))
    length(tet_tag) == ntets(p) || throw(ArgumentError("write_msh_p2: tet_tag length mismatch"))
    tags=Vector{Int32}(undef,ntets(p))
    @inbounds for t in 1:ntets(p)
        tag=tet_tag[t]
        (tag isa Integer && !(tag isa Bool)) || throw(ArgumentError(
            "write_msh_p2: tet tag $t must be an integer other than Bool"))
        0<=tag<=typemax(Int32) ||
            throw(ArgumentError("write_msh_p2: tet tag $tag must be non-negative and fit Int32"))
        tags[t]=Int32(tag)
    end
    _require_p2_structure(p, "write_msh_p2")
    # Refuse folded input before touching the destination.
    @inbounds for t in 1:ntets(p)
        ok,_,_,_=_p2_bernstein_bound(p.coords,p.tet10,t)
        ok || throw(ArgumentError("write_msh_p2: tet $t lacks a global positive-Jacobian certificate"))
    end
    target=abspath(path);parent=dirname(target)
    isdir(parent) || throw(ArgumentError("write_msh_p2: parent directory does not exist: $parent"))
    isdir(target) && throw(ArgumentError(
        "write_msh_p2: destination is a directory: $target"))
    FilePublish.writer_mktemp(parent) do tmp,io
        println(io, "\$MeshFormat"); println(io, "2.2 0 8"); println(io, "\$EndMeshFormat")
        println(io, "\$Nodes"); println(io, nnodes(p))
        @inbounds for i in 1:nnodes(p)
            @printf(io, "%d %.17g %.17g %.17g\n", i, p.coords[1,i], p.coords[2,i], p.coords[3,i])
        end
        println(io, "\$EndNodes")
        println(io, "\$Elements"); println(io, ntets(p))
        @inbounds for t in 1:ntets(p)
            tag = tags[t]
            print(io, t, " 11 2 ", tag, " ", tag)
            for k in 1:10; print(io, " ", p.tet10[k,t]); end
            println(io)
        end
        println(io, "\$EndElements")
        flush(io);close(io);Base.rename(tmp,target)
    end
    return path
end

# ════════════════════════════════════════════════════════════════════════════════
# Quadratic (6-node, P2) triangles — gmsh type-9 order: corners 1,2,3 then edge
# mid-nodes 4=(1,2), 5=(2,3), 6=(3,1).  Coordinates stay 3-D so boundary and
# interior edge nodes can be curved onto a genuine embedding surface.
# ════════════════════════════════════════════════════════════════════════════════
const _P2TRI_EDGE_SLOTS = ((4, 1, 2), (5, 2, 3), (6, 3, 1))

"""
    P2TriMesh(coords, tri6; tri_tag=zeros)

Quadratic triangle mesh: `coords` is `3 × N` (original corners followed by
edge-mid nodes); `tri6` is `6 × ntri` in gmsh type-9 order; and `tri_tag` stores
one nonnegative physical/surface tag per element. Inputs are copied. The arrays
remain mutable, and public consumers revalidate their structural invariants
before use.
"""
struct P2TriMesh
    coords::Matrix{Float64}
    tri6::Matrix{Int32}
    tri_tag::Vector{Int32}
    function P2TriMesh(coords, tri6;
                       tri_tag=zeros(Int32,
                                     tri6 isa AbstractMatrix ? size(tri6, 2) : 0),
                       _check_geometry::Bool=true)
        coords isa AbstractMatrix || throw(ArgumentError(
            "P2TriMesh: coords must be a matrix"))
        tri6 isa AbstractMatrix || throw(ArgumentError(
            "P2TriMesh: tri6 must be a matrix"))
        tri_tag isa AbstractVector || throw(ArgumentError(
            "P2TriMesh: tri_tag must be a vector"))
        size(coords, 1) == 3 || throw(ArgumentError(
            "P2TriMesh: coords must be 3 × nnodes"))
        size(tri6, 1) == 6 || throw(ArgumentError(
            "P2TriMesh: tri6 must be 6 × ntris"))
        length(tri_tag) == size(tri6, 2) || throw(ArgumentError(
            "P2TriMesh: tri_tag length mismatch"))
        (eltype(coords) <: Bool || any(value -> value isa Bool, coords)) &&
            throw(ArgumentError("P2TriMesh: coordinates must not be Bool"))
        (eltype(tri6) <: Bool || any(value -> value isa Bool, tri6)) &&
            throw(ArgumentError("P2TriMesh: connectivity must not be Bool"))
        (eltype(tri_tag) <: Bool || any(value -> value isa Bool, tri_tag)) &&
            throw(ArgumentError("P2TriMesh: tags must not be Bool"))
        size(coords, 2) <= typemax(Int32) || throw(ArgumentError(
            "P2TriMesh: $(size(coords,2)) nodes exceed the Int32 indexing limit"))
        size(tri6, 2) <= typemax(Int32) || throw(ArgumentError(
            "P2TriMesh: triangle count exceeds the Int32 topology limit"))
        C = try
            Matrix{Float64}(coords)
        catch err
            err isa InterruptException && rethrow()
            err isa OutOfMemoryError && rethrow()
            throw(ArgumentError(
                "P2TriMesh: coordinates must be representable as Float64: " *
                sprint(showerror, err)))
        end
        T = try
            Matrix{Int32}(tri6)
        catch err
            err isa InterruptException && rethrow()
            err isa OutOfMemoryError && rethrow()
            throw(ArgumentError("P2TriMesh: connectivity must fit Int32: " *
                                sprint(showerror, err)))
        end
        tags = try
            Vector{Int32}(tri_tag)
        catch err
            err isa InterruptException && rethrow()
            err isa OutOfMemoryError && rethrow()
            throw(ArgumentError("P2TriMesh: tags must fit Int32: " *
                                sprint(showerror, err)))
        end
        _check_p2tri_arrays(C, T, tags, "P2TriMesh";_check_geometry)
        new(C, T, tags)
    end
end

function _check_p2tri_arrays(coords::Matrix{Float64}, tri6::Matrix{Int32},
                             tri_tag::Vector{Int32}, caller::AbstractString;
                             _check_geometry::Bool=true)
    nn = size(coords, 2)
    ne = size(tri6, 2)
    nn <= typemax(Int32) || throw(ArgumentError(
        "$caller: node count exceeds the Int32 indexing limit"))
    ne <= typemax(Int32) || throw(ArgumentError(
        "$caller: triangle count exceeds the Int32 topology limit"))
    length(tri_tag) == ne || throw(ArgumentError(
        "$caller: tri_tag length does not match the triangle count"))
    @inbounds for i in axes(coords, 2), d in 1:3
        isfinite(coords[d, i]) || throw(ArgumentError(
            "$caller: node $i has a non-finite coordinate"))
    end
    @inbounds for t in axes(tri6, 2)
        tag = tri_tag[t]
        tag >= 0 || throw(ArgumentError(
            "$caller: triangle $t has negative tag $tag"))
        for k in 1:6
            value = tri6[k, t]
            1 <= value <= nn || throw(ArgumentError(
                "$caller: triangle $t references node $value outside 1:$nn"))
            for j in 1:k-1
                tri6[j, t] != value || throw(ArgumentError(
                    "$caller: triangle $t repeats node $value"))
            end
        end
    end
    ne == 0 && return nothing

    if _check_geometry
        linear = Mesh(coords; tris=Matrix(@view tri6[1:3, :]))
        diagnostic = validate(linear)
        diagnostic.ok || throw(ArgumentError(
            "$caller: linear corner complex is invalid — " *
            join(diagnostic.messages, "; ")))
    end
    edge_mid = Dict{Tuple{Int32,Int32},Int32}()
    mid_edge = Dict{Int32,Tuple{Int32,Int32}}()
    corners = Set{Int32}(@view tri6[1:3, :])
    edge_bound=min(Base.checked_mul(3,ne),nn-length(corners))
    sizehint!(edge_mid,edge_bound)
    sizehint!(mid_edge,edge_bound)
    @inbounds for t in axes(tri6, 2), (slot, i, j) in _P2TRI_EDGE_SLOTS
        a = tri6[i, t]
        b = tri6[j, t]
        key = minmax(a, b)
        mid = tri6[slot, t]
        old = get(edge_mid, key, Int32(0))
        (old == 0 || old == mid) || throw(ArgumentError(
            "$caller: edge $key uses inconsistent mid-nodes $old and $mid"))
        old_edge = get(mid_edge, mid, nothing)
        (old_edge === nothing || old_edge == key) || throw(ArgumentError(
            "$caller: mid-node $mid is reused by distinct edges $old_edge and $key"))
        edge_mid[key] = mid
        mid_edge[mid] = key
    end
    for mid in keys(mid_edge)
        mid in corners && throw(ArgumentError(
            "$caller: node $mid is used as both a corner and an edge mid-node"))
    end
    return nothing
end

function _require_p2tri_structure(p::P2TriMesh, caller::AbstractString)
    _check_p2tri_arrays(p.coords, p.tri6, p.tri_tag, caller)
    return nothing
end

nnodes(p::P2TriMesh) = size(p.coords, 2)
ntris(p::P2TriMesh) = size(p.tri6, 2)

"""
    p2_trimesh(m::Mesh;
               max_nodes=typemax(Int32),
               max_tris=typemax(Int32)) -> P2TriMesh

Convert the linear triangles of `m` to quadratic triangles, sharing one
correctly rounded Float64 mid-node per unique mesh edge (so the node count
grows by exactly the number of unique triangle edges). Input triangle tags are
preserved; segments and tetrahedra are not carried over. `max_nodes` and
`max_tris` are nonnegative allocation limits bounded by `typemax(Int32)`.
"""
function p2_trimesh(m::Mesh;
                    max_nodes=typemax(Int32),
                    max_tris=typemax(Int32))
    node_limit = _p2_limit(max_nodes, "max_nodes", "p2_trimesh")
    tri_limit = _p2_limit(max_tris, "max_tris", "p2_trimesh")
    diagnostic = validate(m)
    diagnostic.ok || throw(ArgumentError(
        "p2_trimesh: input mesh is invalid — " * join(diagnostic.messages, "; ")))
    nn = nnodes(m)
    nt = ntris(m)
    nn <= node_limit || throw(ArgumentError(
        "p2_trimesh: $nn input nodes exceed max_nodes=$node_limit"))
    nt <= tri_limit || throw(ArgumentError(
        "p2_trimesh: $nt input triangles exceed max_tris=$tri_limit"))
    nt == 0 && return P2TriMesh(
        m.coords, Matrix{Int32}(undef, 6, 0); tri_tag=m.tri_tag)

    edge_records = _p2_checked_mul(3, nt, "edge-record", "p2_trimesh")
    _p2_checked_mul(edge_records, sizeof(NTuple{2,Int32}), "edge-record byte", "p2_trimesh")
    edges = Vector{NTuple{2,Int32}}()
    edge_ids = Dict{NTuple{2,Int32},Int32}()
    available_nodes = node_limit - nn
    function register_edge(a::Int32, b::Int32)
        edge = _p2_edge(a, b)
        old = get(edge_ids, edge, Int32(0))
        old != 0 && return old
        length(edges) < available_nodes || throw(ArgumentError(
            "p2_trimesh: quadratic output requires more than max_nodes=$node_limit"))
        push!(edges, edge)
        node_id = Int32(nn + length(edges))
        edge_ids[edge] = node_id
        return node_id
    end
    @inbounds for t in 1:nt, (_, i, j) in _P2TRI_EDGE_SLOTS
        register_edge(m.tris[i, t], m.tris[j, t])
    end

    final_nodes = _p2_checked_add(nn, length(edges), "quadratic node", "p2_trimesh")
    final_nodes <= typemax(Int32) || throw(ArgumentError(
        "p2_trimesh: quadratic node count exceeds Int32 indexing"))
    coordinate_entries = _p2_checked_mul(3, final_nodes, "coordinate entry", "p2_trimesh")
    connectivity_entries = _p2_checked_mul(6, nt, "connectivity entry", "p2_trimesh")
    _p2_checked_mul(coordinate_entries, sizeof(Float64), "coordinate byte", "p2_trimesh")
    _p2_checked_mul(connectivity_entries, sizeof(Int32), "connectivity byte", "p2_trimesh")
    _p2_checked_mul(nt, sizeof(Int32), "tag byte", "p2_trimesh")

    coords = Matrix{Float64}(undef, 3, final_nodes)
    @inbounds for i in 1:nn, d in 1:3
        coords[d, i] = m.coords[d, i]
    end
    @inbounds for (index, edge) in pairs(edges)
        a, b = edge
        pa = node(m, a)
        pb = node(m, b)
        midpoint = (_midpoint_coordinate(pa[1], pb[1]),
                    _midpoint_coordinate(pa[2], pb[2]),
                    _midpoint_coordinate(pa[3], pb[3]))
        all(isfinite, midpoint) || throw(ArgumentError(
            "p2_trimesh: edge $edge has a non-finite midpoint"))
        (midpoint != pa && midpoint != pb) || throw(ArgumentError(
            "p2_trimesh: edge $edge midpoint is below Float64 coordinate resolution"))
        output_node = nn + index
        coords[1, output_node] = midpoint[1]
        coords[2, output_node] = midpoint[2]
        coords[3, output_node] = midpoint[3]
    end

    tri6 = Matrix{Int32}(undef, 6, nt)
    @inbounds for t in 1:nt
        for corner in 1:3
            tri6[corner, t] = m.tris[corner, t]
        end
        for (slot, i, j) in _P2TRI_EDGE_SLOTS
            tri6[slot, t] = edge_ids[_p2_edge(m.tris[i, t], m.tris[j, t])]
        end
    end
    return P2TriMesh(coords, tri6; tri_tag=m.tri_tag)
end

# ════════════════════════════════════════════════════════════════════════════════
# P2 triangle validity — exact global degree-4 Bernstein certificate of the
# Gram determinant g(r,s) = |∂x/∂r × ∂x/∂s|² over the reference triangle
# {r,s ≥ 0, r+s ≤ 1} with barycentric L1=1-r-s, L2=r, L3=s.
# Type-9 shape functions: corner i: Li(2Li-1); edge(a,b): 4·La·Lb.
# The isoparametric map is quadratic, so each Jacobian column is a degree-1
# barycentric vector polynomial Jr = ΣAi·λi, Js = ΣBi·λi.  The cross product
# w = 2·(Jr × Js) is degree-2 with six vector Bernstein coefficients, and
# 4·g = |w|² is degree-4 with fifteen scalar Bernstein coefficients.
# Positivity of every exact coefficient proves g > 0 everywhere on the closed
# reference triangle by the Bernstein convex-hull property — i.e. the curved
# surface element is everywhere regular, planar or not.
# ════════════════════════════════════════════════════════════════════════════════
const _B2TRI_MULTI = ((2,0,0),(0,2,0),(0,0,2),(1,1,0),(1,0,1),(0,1,1))
const _B2TRI_WEIGHT = (1,1,1,2,2,2)
const _B4TRI_MULTI = Tuple((a,b,4-a-b) for a in 0:4 for b in 0:4-a)
const _B4TRI_WEIGHT = Tuple(24 ÷ (factorial(g[1])*factorial(g[2])*factorial(g[3]))
                            for g in _B4TRI_MULTI)
# In the square, each off-diagonal product occurs twice.
const _B4TRI_PAIRS = Tuple(Tuple((i, j, (i == j ? 1 : 2)*_B2TRI_WEIGHT[i]*_B2TRI_WEIGHT[j])
    for i in 1:6 for j in i:6
    if _B2TRI_MULTI[i][1]+_B2TRI_MULTI[j][1]==g[1] &&
       _B2TRI_MULTI[i][2]+_B2TRI_MULTI[j][2]==g[2] &&
       _B2TRI_MULTI[i][3]+_B2TRI_MULTI[j][3]==g[3])
    for g in _B4TRI_MULTI)

@inline function _bigint_cross(a, b)
    return (a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1])
end

# Vertex-evaluated degree-1 Bernstein coefficient vectors of the two Jacobian
# columns.  Every combination sums to zero, so the per-dimension translation
# base of _integer_element_coords cancels.
function _p2tri_jacobi_vertices(C::Matrix{BigInt})
    A = Matrix{BigInt}(undef, 3, 3)
    B = Matrix{BigInt}(undef, 3, 3)
    @inbounds for d in 1:3
        x1=C[d,1]; x2=C[d,2]; x3=C[d,3]; x4=C[d,4]; x5=C[d,5]; x6=C[d,6]
        A[d,1] = -3x1 - x2 + 4x4
        A[d,2] = x1 + 3x2 - 4x4
        A[d,3] = x1 - x2 + 4x5 - 4x6
        B[d,1] = -3x1 - x3 + 4x6
        B[d,2] = x1 - x3 - 4x4 + 4x5
        B[d,3] = x1 + 3x3 - 4x6
    end
    return A, B
end

# Degree-2 Bernstein coefficient vectors of w = 2·(Jr × Js).
function _p2tri_cross_coeffs(A::Matrix{BigInt}, B::Matrix{BigInt})
    U = Vector{NTuple{3,BigInt}}(undef, 6)
    @inbounds begin
        a1=(A[1,1],A[2,1],A[3,1]); a2=(A[1,2],A[2,2],A[3,2]); a3=(A[1,3],A[2,3],A[3,3])
        b1=(B[1,1],B[2,1],B[3,1]); b2=(B[1,2],B[2,2],B[3,2]); b3=(B[1,3],B[2,3],B[3,3])
        c11=_bigint_cross(a1,b1); c22=_bigint_cross(a2,b2); c33=_bigint_cross(a3,b3)
        U[1]=2 .* c11; U[2]=2 .* c22; U[3]=2 .* c33
        c12=_bigint_cross(a1,b2); c21=_bigint_cross(a2,b1)
        c13=_bigint_cross(a1,b3); c31=_bigint_cross(a3,b1)
        c23=_bigint_cross(a2,b3); c32=_bigint_cross(a3,b2)
        U[4]=c12 .+ c21; U[5]=c13 .+ c31; U[6]=c23 .+ c32
    end
    return U
end

# Fifteen exact degree-4 Bernstein coefficients of |w|² = 4·g, expressed as
# T_γ·2^fmin where fmin is the shared cross-component scale exponent.  The true
# coefficient of g in Bernstein form is T_γ·2^(fmin-2)/C(4,γ).
function _p2tri_bernstein_coeffs(coords, tri6, t::Integer)
    C, exps = _integer_element_coords(coords, tri6, t, "triangle")
    A, B = _p2tri_jacobi_vertices(C)
    U = _p2tri_cross_coeffs(A, B)
    f = (exps[2]+exps[3], exps[1]+exps[3], exps[1]+exps[2])
    fmin = 2*min(f[1], f[2], f[3])
    T = zeros(BigInt, 15)
    @inbounds for c in 1:3
        shift = 2*f[c] - fmin
        for gidx in 1:15
            s = zero(BigInt)
            for (i, j, weight) in _B4TRI_PAIRS[gidx]
                s += weight*U[i][c]*U[j][c]
            end
            T[gidx] += s << shift
        end
    end
    return T, fmin
end

function _p2tri_bernstein_bound(coords, tri6, t::Integer)
    T, fmin = _p2tri_bernstein_coeffs(coords, tri6, t)
    mini = 1
    @inbounds for i in 2:15
        T[i]*_B4TRI_WEIGHT[mini] < T[mini]*_B4TRI_WEIGHT[i] && (mini = i)
    end
    return all(>(0), T), T[mini], _B4TRI_WEIGHT[mini], fmin-2
end

"""
    p2_tri_min_jacobian(p::P2TriMesh) -> Float64

Minimum exact degree-4 Bernstein coefficient of the quadratic-triangle Gram
determinant `g = |∂x/∂r × ∂x/∂s|²` over all elements, returned as `Float64`. It
is a conservative global lower bound: `> 0` formally certifies every element is
a regular surface map over the whole reference triangle; `≤ 0` means the mesh
is not certified (and may be folded or degenerate). For a straight-sided P2
triangle this equals `(2·area)² > 0`.
"""
function p2_tri_min_jacobian(p::P2TriMesh)
    _require_p2tri_structure(p, "p2_tri_min_jacobian")
    ntris(p) == 0 && return 0.0
    mn = Inf
    for t in 1:ntris(p)
        _, n, dn, e = _p2tri_bernstein_bound(p.coords, p.tri6, t)
        d = _bound_float(n, dn, e)
        d < mn && (mn = d)
    end
    return mn
end

@inline function _p2tri_grads(r::Real, s::Real)
    L1=1.0-r-s; L2=r; L3=s
    dr=(1-4L1, 4L2-1, 0.0, 4(L1-L2), 4L3, -4L3)
    ds=(1-4L1, 0.0, 4L3-1, -4L2, 4L2, 4(L1-L3))
    return dr, ds
end

# Both certificates already give the squared metric as a sum of positive
# barycentric monomials times 2^(fmin-2). Use these exact coefficients to
# avoid cancellation in translated or thin elements. Keep the common power
# of two outside the square root so the squared metric need not fit Float64.
function _p2_accumulate_metric(total, tiny, T, fmin, terms, weights)
    # For large integers retain at least 512 leading bits of the largest
    # coefficient. Every monomial at these interior nodes exceeds 2^-50,
    # so the discarded bits cannot affect the integral at Float64 precision.
    shift = max(0, ndigits(maximum(T); base=2) ÷ 2 - 256)
    coeffs = shift == 0 ? Float64.(T) : [Float64(t >> (2shift)) for t in T]
    element = 0.0
    @inbounds for q in eachindex(weights)
        g = 0.0
        for i in eachindex(coeffs)
            g += coeffs[i] * terms[q][i]
        end
        element += weights[q] * sqrt(g)
    end
    power = shift + fmin ÷ 2 - 1
    # Several elements smaller than one Float64 subnormal can have a
    # representable sum. Keep an extra 128 exponent bits for small terms,
    # more than the bit width of the element count.
    if power < -960
        return total, tiny + ldexp(element, power + 128)
    end
    return total + ldexp(element, power), tiny
end

# The economical rule samples outside the triangle, where the certified
# Jacobian can change sign. The tensor rule stays inside the simplex.
const _P2_TRI_AREA_RULE = let
    points, weights = mesh_integration_points(2, "CompositeGauss16")
    terms = map(eachindex(weights)) do q
        r, s = points[3q-2], points[3q-1]
        map(_B4TRI_MULTI) do (a,b,c)
            (1-r-s)^a * r^b * s^c
        end
    end
    terms, weights
end

"""
    p2_tri_area(p::P2TriMesh) -> Float64

Total isoparametric surface area of a quadratic triangle mesh, measured by a
fixed order-16 Gauss rule on the reference triangle. Every element first has
to pass the exact global positive Gram-determinant certificate. The integrand
`|∂x/∂r × ∂x/∂s|` is a square root of a degree-4 polynomial, so the value is a
high-order quadrature estimate, not an exact integral — use
[`p2_tri_min_jacobian`](@ref) for the certified bound. For a straight-sided P2
triangle this reduces to its linear corner-triangle area.
"""
function p2_tri_area(p::P2TriMesh)
    _require_p2tri_structure(p, "p2_tri_area")
    ntris(p) == 0 && return 0.0
    terms, weights = _P2_TRI_AREA_RULE
    total, tiny = 0.0, 0.0
    @inbounds for t in 1:ntris(p)
        T, fmin = _p2tri_bernstein_coeffs(p.coords, p.tri6, t)
        all(>(0), T) || throw(ArgumentError(
            "p2_tri_area: triangle $t lacks a global positive-Jacobian certificate"))
        total, tiny = _p2_accumulate_metric(total, tiny, T, fmin, terms, weights)
    end
    total += ldexp(tiny, -128)
    (isfinite(total) && total > 0) || throw(ArgumentError(
        "p2_tri_area: total area is not representable as a positive Float64"))
    return total
end

"""
    validate(p::P2TriMesh) -> MeshDiagnostic

Validate P2 surface storage, shared-edge ownership, the positive linear corner
complex, and the exact global positive Gram-determinant certificate of every
quadratic element.
"""
function validate(p::P2TriMesh)
    try
        _require_p2tri_structure(p, "P2TriMesh validation")
    catch err
        err isa InterruptException && rethrow()
        err isa OutOfMemoryError && rethrow()
        err isa ArgumentError || rethrow()
        return MeshDiagnostic(false, [sprint(showerror, err)])
    end
    uncertified = 0
    @inbounds for t in 1:ntris(p)
        _p2tri_bernstein_bound(p.coords, p.tri6, t)[1] || (uncertified += 1)
    end
    messages = uncertified == 0 ? String[] :
        ["$uncertified quadratic triangles lack a global positive-Jacobian certificate"]
    return MeshDiagnostic(isempty(messages), messages)
end

# mid-node → its two corner endpoints, and mid-node → incident triangle list.
function _p2tri_mid_maps(p::P2TriMesh)
    endp = Dict{Int32, Tuple{Int32,Int32}}()
    midtris = Dict{Int32, Vector{Int32}}()
    @inbounds for t in 1:ntris(p), (sl,i,j) in _P2TRI_EDGE_SLOTS
        m = p.tri6[sl,t]
        endp[m] = (p.tri6[i,t], p.tri6[j,t])
        push!(get!(() -> Int32[], midtris, m), Int32(t))
    end
    return endp, midtris
end

"""
    curve_to_surface!(p::P2TriMesh, project, on_surface; rtol=1e-6)

Curve quadratic-triangle edge nodes onto a surface: `project(x,y,z)` snaps a
point and `on_surface(x,y,z)` gates on the two corner endpoints. Every edge of
a surface triangle lies on the surface, so every qualifying mid-node is moved —
including interior edges, whose midpoint is off a genuinely curved surface.
Any projection whose incident elements lose the exact global positive
Gram-determinant certificate is reverted, so the mesh never gains a folded
element. Deterministic (mid-nodes processed in ascending id order). Returns the
number of nodes actually moved by more than `rtol·bbox-diagonal`.
"""
function curve_to_surface!(p::P2TriMesh, project, on_surface; rtol=1e-6)
    tolrel = _input_float(rtol, "curve_to_surface!: rtol")
    (isfinite(tolrel) && tolrel >= 0) ||
        throw(ArgumentError("curve_to_surface!: rtol must be finite and non-negative (got $rtol)"))
    _require_p2tri_structure(p, "curve_to_surface!")
    ntris(p) == 0 && return 0
    @inbounds for t in 1:ntris(p)
        _p2tri_bernstein_bound(p.coords,p.tri6,t)[1] ||
            throw(ArgumentError("curve_to_surface!: input triangle $t lacks a global positive-Jacobian certificate"))
    end
    function onsurf(v::Integer)
        q = @inbounds on_surface(p.coords[1,v], p.coords[2,v], p.coords[3,v])
        q isa Bool || throw(ArgumentError("curve_to_surface!: on_surface must return Bool"))
        return q
    end
    endp, midtris = _p2tri_mid_maps(p)
    movetol = _scaled_bbox_diag(p.coords, tolrel)
    ncurved = 0
    originals = Vector{Tuple{Int32,NTuple{3,Float64}}}()
    try
        for mid in sort!(collect(keys(endp)))
            a, b = endp[mid]
            (onsurf(a) && onsurf(b)) || continue
            old = @inbounds (p.coords[1,mid], p.coords[2,mid], p.coords[3,mid])
            raw = project(old...)
            q = _input_point3(raw, "curve_to_surface!: project result")
            all(isfinite, q) || continue
            push!(originals, (mid, old))
            @inbounds begin
                p.coords[1,mid]=q[1]
                p.coords[2,mid]=q[2]
                p.coords[3,mid]=q[3]
            end
            ok = true
            for t in midtris[mid]
                certified,_,_,_ = _p2tri_bernstein_bound(p.coords,p.tri6,t)
                certified || (ok=false;break)
            end
            if ok
                _moved_beyond(q, old, movetol) && (ncurved += 1)
            else
                @inbounds begin
                    p.coords[1,mid]=old[1]
                    p.coords[2,mid]=old[2]
                    p.coords[3,mid]=old[3]
                end
            end
        end
    catch
        for (mid, old) in Iterators.reverse(originals)
            @inbounds begin
                p.coords[1,mid]=old[1]
                p.coords[2,mid]=old[2]
                p.coords[3,mid]=old[3]
            end
        end
        rethrow()
    end
    return ncurved
end

"""
    write_msh_p2(path, p::P2TriMesh; tri_tag=p.tri_tag) -> path

Write a quadratic triangle mesh as Gmsh MSH v2.2 with 6-node (type-9) elements.
The mesh's preserved tags are written by default. The destination is replaced
atomically only after all storage, tags, and Gram-determinant certificates have
been validated.
"""
function write_msh_p2(path, p::P2TriMesh; tri_tag=p.tri_tag)
    path isa AbstractString || throw(ArgumentError(
        "write_msh_p2: path must be a string"))
    isempty(path) && throw(ArgumentError("write_msh_p2: path must not be empty"))
    tri_tag isa AbstractVector || throw(ArgumentError(
        "write_msh_p2: tri_tag must be a vector"))
    length(tri_tag) == ntris(p) || throw(ArgumentError("write_msh_p2: tri_tag length mismatch"))
    tags=Vector{Int32}(undef,ntris(p))
    @inbounds for t in 1:ntris(p)
        tag=tri_tag[t]
        (tag isa Integer && !(tag isa Bool)) || throw(ArgumentError(
            "write_msh_p2: tri tag $t must be an integer other than Bool"))
        0<=tag<=typemax(Int32) ||
            throw(ArgumentError("write_msh_p2: tri tag $tag must be non-negative and fit Int32"))
        tags[t]=Int32(tag)
    end
    _require_p2tri_structure(p, "write_msh_p2")
    @inbounds for t in 1:ntris(p)
        ok,_,_,_=_p2tri_bernstein_bound(p.coords,p.tri6,t)
        ok || throw(ArgumentError("write_msh_p2: triangle $t lacks a global positive-Jacobian certificate"))
    end
    target=abspath(path);parent=dirname(target)
    isdir(parent) || throw(ArgumentError("write_msh_p2: parent directory does not exist: $parent"))
    isdir(target) && throw(ArgumentError(
        "write_msh_p2: destination is a directory: $target"))
    FilePublish.writer_mktemp(parent) do tmp,io
        println(io, "\$MeshFormat"); println(io, "2.2 0 8"); println(io, "\$EndMeshFormat")
        println(io, "\$Nodes"); println(io, nnodes(p))
        @inbounds for i in 1:nnodes(p)
            @printf(io, "%d %.17g %.17g %.17g\n", i, p.coords[1,i], p.coords[2,i], p.coords[3,i])
        end
        println(io, "\$EndNodes")
        println(io, "\$Elements"); println(io, ntris(p))
        @inbounds for t in 1:ntris(p)
            tag = tags[t]
            print(io, t, " 9 2 ", tag, " ", tag)
            for k in 1:6; print(io, " ", p.tri6[k,t]); end
            println(io)
        end
        println(io, "\$EndElements")
        flush(io);close(io);Base.rename(tmp,target)
    end
    return path
end

# ════════════════════════════════════════════════════════════════════════════════
# Quadratic (3-node, P2) segments — gmsh type-8 order: endpoints 1,2 then the
# edge mid-node 3.  The reference domain is Gmsh's ξ ∈ [-1,1] with Lagrange
# nodes at -1, +1, 0.  Coordinates stay 3-D so mid-nodes can be curved onto a
# genuine embedding curve.
# ════════════════════════════════════════════════════════════════════════════════

"""
    P2SegMesh(coords, seg3; seg_tag=zeros)

Quadratic segment mesh: `coords` is `3 × N` (original endpoints followed by
edge-mid nodes); `seg3` is `3 × nseg` in gmsh type-8 order; and `seg_tag`
stores one nonnegative physical/curve tag per element. Inputs are copied. The
arrays remain mutable, and public consumers revalidate their structural
invariants before use.
"""
struct P2SegMesh
    coords::Matrix{Float64}
    seg3::Matrix{Int32}
    seg_tag::Vector{Int32}
    function P2SegMesh(coords, seg3;
                       seg_tag=zeros(Int32,
                                     seg3 isa AbstractMatrix ? size(seg3, 2) : 0))
        coords isa AbstractMatrix || throw(ArgumentError(
            "P2SegMesh: coords must be a matrix"))
        seg3 isa AbstractMatrix || throw(ArgumentError(
            "P2SegMesh: seg3 must be a matrix"))
        seg_tag isa AbstractVector || throw(ArgumentError(
            "P2SegMesh: seg_tag must be a vector"))
        size(coords, 1) == 3 || throw(ArgumentError(
            "P2SegMesh: coords must be 3 × nnodes"))
        size(seg3, 1) == 3 || throw(ArgumentError(
            "P2SegMesh: seg3 must be 3 × nsegs"))
        length(seg_tag) == size(seg3, 2) || throw(ArgumentError(
            "P2SegMesh: seg_tag length mismatch"))
        (eltype(coords) <: Bool || any(value -> value isa Bool, coords)) &&
            throw(ArgumentError("P2SegMesh: coordinates must not be Bool"))
        (eltype(seg3) <: Bool || any(value -> value isa Bool, seg3)) &&
            throw(ArgumentError("P2SegMesh: connectivity must not be Bool"))
        (eltype(seg_tag) <: Bool || any(value -> value isa Bool, seg_tag)) &&
            throw(ArgumentError("P2SegMesh: tags must not be Bool"))
        size(coords, 2) <= typemax(Int32) || throw(ArgumentError(
            "P2SegMesh: $(size(coords,2)) nodes exceed the Int32 indexing limit"))
        size(seg3, 2) <= typemax(Int32) || throw(ArgumentError(
            "P2SegMesh: segment count exceeds the Int32 topology limit"))
        C = try
            Matrix{Float64}(coords)
        catch err
            err isa InterruptException && rethrow()
            err isa OutOfMemoryError && rethrow()
            throw(ArgumentError(
                "P2SegMesh: coordinates must be representable as Float64: " *
                sprint(showerror, err)))
        end
        S = try
            Matrix{Int32}(seg3)
        catch err
            err isa InterruptException && rethrow()
            err isa OutOfMemoryError && rethrow()
            throw(ArgumentError("P2SegMesh: connectivity must fit Int32: " *
                                sprint(showerror, err)))
        end
        tags = try
            Vector{Int32}(seg_tag)
        catch err
            err isa InterruptException && rethrow()
            err isa OutOfMemoryError && rethrow()
            throw(ArgumentError("P2SegMesh: tags must fit Int32: " *
                                sprint(showerror, err)))
        end
        _check_p2seg_arrays(C, S, tags, "P2SegMesh")
        new(C, S, tags)
    end
end

function _check_p2seg_arrays(coords::Matrix{Float64}, seg3::Matrix{Int32},
                             seg_tag::Vector{Int32}, caller::AbstractString)
    nn = size(coords, 2)
    ne = size(seg3, 2)
    nn <= typemax(Int32) || throw(ArgumentError(
        "$caller: node count exceeds the Int32 indexing limit"))
    ne <= typemax(Int32) || throw(ArgumentError(
        "$caller: segment count exceeds the Int32 topology limit"))
    length(seg_tag) == ne || throw(ArgumentError(
        "$caller: seg_tag length does not match the segment count"))
    @inbounds for i in axes(coords, 2), d in 1:3
        isfinite(coords[d, i]) || throw(ArgumentError(
            "$caller: node $i has a non-finite coordinate"))
    end
    @inbounds for s in axes(seg3, 2)
        tag = seg_tag[s]
        tag >= 0 || throw(ArgumentError(
            "$caller: segment $s has negative tag $tag"))
        for k in 1:3
            value = seg3[k, s]
            1 <= value <= nn || throw(ArgumentError(
                "$caller: segment $s references node $value outside 1:$nn"))
            for j in 1:k-1
                seg3[j, s] != value || throw(ArgumentError(
                    "$caller: segment $s repeats node $value"))
            end
        end
    end
    ne == 0 && return nothing

    linear = Mesh(coords; segs=Matrix(@view seg3[1:2, :]))
    diagnostic = validate(linear)
    diagnostic.ok || throw(ArgumentError(
        "$caller: linear corner complex is invalid — " *
        join(diagnostic.messages, "; ")))
    edge_mid = Dict{Tuple{Int32,Int32},Int32}()
    mid_edge = Dict{Int32,Tuple{Int32,Int32}}()
    endpoints = Set{Int32}(@view seg3[1:2, :])
    @inbounds for s in axes(seg3, 2)
        a = seg3[1, s]
        b = seg3[2, s]
        key = minmax(a, b)
        mid = seg3[3, s]
        old = get(edge_mid, key, Int32(0))
        (old == 0 || old == mid) || throw(ArgumentError(
            "$caller: edge $key uses inconsistent mid-nodes $old and $mid"))
        old_edge = get(mid_edge, mid, nothing)
        (old_edge === nothing || old_edge == key) || throw(ArgumentError(
            "$caller: mid-node $mid is reused by distinct edges $old_edge and $key"))
        edge_mid[key] = mid
        mid_edge[mid] = key
    end
    for mid in keys(mid_edge)
        mid in endpoints && throw(ArgumentError(
            "$caller: node $mid is used as both an endpoint and an edge mid-node"))
    end
    return nothing
end

function _require_p2seg_structure(p::P2SegMesh, caller::AbstractString)
    _check_p2seg_arrays(p.coords, p.seg3, p.seg_tag, caller)
    return nothing
end

nnodes(p::P2SegMesh) = size(p.coords, 2)
nsegs(p::P2SegMesh) = size(p.seg3, 2)

"""
    p2_segmesh(m::Mesh;
               max_nodes=typemax(Int32),
               max_segs=typemax(Int32)) -> P2SegMesh

Convert the linear segments of `m` to quadratic segments, sharing one
correctly rounded Float64 mid-node per unique endpoint pair. Input segment
tags are preserved; triangles and tetrahedra are not carried over.
`max_nodes` and `max_segs` are nonnegative allocation limits bounded by
`typemax(Int32)`.
"""
function p2_segmesh(m::Mesh;
                    max_nodes=typemax(Int32),
                    max_segs=typemax(Int32))
    node_limit = _p2_limit(max_nodes, "max_nodes", "p2_segmesh")
    seg_limit = _p2_limit(max_segs, "max_segs", "p2_segmesh")
    diagnostic = validate(m)
    diagnostic.ok || throw(ArgumentError(
        "p2_segmesh: input mesh is invalid — " * join(diagnostic.messages, "; ")))
    nn = nnodes(m)
    ns = nsegs(m)
    nn <= node_limit || throw(ArgumentError(
        "p2_segmesh: $nn input nodes exceed max_nodes=$node_limit"))
    ns <= seg_limit || throw(ArgumentError(
        "p2_segmesh: $ns input segments exceed max_segs=$seg_limit"))
    ns == 0 && return P2SegMesh(
        m.coords, Matrix{Int32}(undef, 3, 0); seg_tag=m.seg_tag)

    _p2_checked_mul(ns, sizeof(NTuple{2,Int32}), "edge-record byte", "p2_segmesh")
    edges = Vector{NTuple{2,Int32}}()
    edge_ids = Dict{NTuple{2,Int32},Int32}()
    available_nodes = node_limit - nn
    function register_edge(a::Int32, b::Int32)
        edge = _p2_edge(a, b)
        old = get(edge_ids, edge, Int32(0))
        old != 0 && return old
        length(edges) < available_nodes || throw(ArgumentError(
            "p2_segmesh: quadratic output requires more than max_nodes=$node_limit"))
        push!(edges, edge)
        node_id = Int32(nn + length(edges))
        edge_ids[edge] = node_id
        return node_id
    end
    @inbounds for s in 1:ns
        register_edge(m.segs[1, s], m.segs[2, s])
    end

    final_nodes = _p2_checked_add(nn, length(edges), "quadratic node", "p2_segmesh")
    final_nodes <= typemax(Int32) || throw(ArgumentError(
        "p2_segmesh: quadratic node count exceeds Int32 indexing"))
    coordinate_entries = _p2_checked_mul(3, final_nodes, "coordinate entry", "p2_segmesh")
    connectivity_entries = _p2_checked_mul(3, ns, "connectivity entry", "p2_segmesh")
    _p2_checked_mul(coordinate_entries, sizeof(Float64), "coordinate byte", "p2_segmesh")
    _p2_checked_mul(connectivity_entries, sizeof(Int32), "connectivity byte", "p2_segmesh")
    _p2_checked_mul(ns, sizeof(Int32), "tag byte", "p2_segmesh")

    coords = Matrix{Float64}(undef, 3, final_nodes)
    @inbounds for i in 1:nn, d in 1:3
        coords[d, i] = m.coords[d, i]
    end
    @inbounds for (index, edge) in pairs(edges)
        a, b = edge
        pa = node(m, a)
        pb = node(m, b)
        midpoint = (_midpoint_coordinate(pa[1], pb[1]),
                    _midpoint_coordinate(pa[2], pb[2]),
                    _midpoint_coordinate(pa[3], pb[3]))
        all(isfinite, midpoint) || throw(ArgumentError(
            "p2_segmesh: edge $edge has a non-finite midpoint"))
        (midpoint != pa && midpoint != pb) || throw(ArgumentError(
            "p2_segmesh: edge $edge midpoint is below Float64 coordinate resolution"))
        output_node = nn + index
        coords[1, output_node] = midpoint[1]
        coords[2, output_node] = midpoint[2]
        coords[3, output_node] = midpoint[3]
    end

    seg3 = Matrix{Int32}(undef, 3, ns)
    @inbounds for s in 1:ns
        seg3[1, s] = m.segs[1, s]
        seg3[2, s] = m.segs[2, s]
        seg3[3, s] = edge_ids[_p2_edge(m.segs[1, s], m.segs[2, s])]
    end
    return P2SegMesh(coords, seg3; seg_tag=m.seg_tag)
end

# ════════════════════════════════════════════════════════════════════════════════
# P2 segment validity — exact global degree-2 Bernstein certificate of the
# squared speed g(ξ) = |∂x/∂ξ|² over ξ ∈ [-1,1] (Gmsh's line reference).
# Type-8 shape functions: N1=ξ(ξ-1)/2, N2=ξ(ξ+1)/2, N3=1-ξ².  The velocity
# v = ∂x/∂ξ is a degree-1 barycentric vector polynomial with coefficients
# A = v(-1) = (-3x1 - x2 + 4x3)/2 and B = v(1) = (x1 + 3x2 - 4x3)/2, so g has
# the three Bernstein coefficients A·A, A·B, B·B.  Positivity of every exact
# coefficient proves |v| > 0 everywhere on the closed segment — the curved
# element is an everywhere-regular parametrization.
# ════════════════════════════════════════════════════════════════════════════════
const _B2SEG_WEIGHT = (1, 2, 1)          # C(2,γ) for γ=(2,0),(1,1),(0,2)

function _p2seg_bernstein_coeffs(coords, seg3, s::Integer)
    C, exps = _integer_element_coords(coords, seg3, s, "segment")
    A = Vector{BigInt}(undef, 3)
    B = Vector{BigInt}(undef, 3)
    @inbounds for d in 1:3
        x1=C[d,1]; x2=C[d,2]; x3=C[d,3]
        A[d] = -3x1 - x2 + 4x3          # 2·v(-1); the /2 is folded into fmin
        B[d] = x1 + 3x2 - 4x3           # 2·v(1)
    end
    # With A,B above, |2v|² has Bernstein coefficients Σ_c A_c², 2·Σ_c A_cB_c,
    # Σ_c B_c² times 2^(2e_c); fmin normalizes the shared exponent.
    fmin = 2*min(exps[1], exps[2], exps[3])
    T = zeros(BigInt, 3)
    @inbounds for c in 1:3
        shift = 2*exps[c] - fmin
        T[1] += A[c]*A[c] << shift
        T[2] += 2*A[c]*B[c] << shift    # ordered pairs (1,2) and (2,1)
        T[3] += B[c]*B[c] << shift
    end
    return T, fmin
end

function _p2seg_bernstein_bound(coords, seg3, s::Integer)
    T, fmin = _p2seg_bernstein_coeffs(coords, seg3, s)
    mini = 1
    @inbounds for i in 2:3
        T[i]*_B2SEG_WEIGHT[mini] < T[mini]*_B2SEG_WEIGHT[i] && (mini = i)
    end
    # g = |v|² = |2v|²/4 — the Bernstein coefficient is (T/C(2,γ))·2^(fmin-2).
    return all(>(0), T), T[mini], _B2SEG_WEIGHT[mini], fmin-2
end

"""
    p2_seg_min_jacobian(p::P2SegMesh) -> Float64

Minimum exact degree-2 Bernstein coefficient of the quadratic-segment squared
speed `g = |∂x/∂ξ|²` over all elements, returned as `Float64`. It is a
conservative global lower bound: `> 0` formally certifies every element is an
everywhere-regular curve map over `ξ ∈ [-1,1]`; `≤ 0` means the mesh is not
certified (and may stall or fold). For a straight-sided P2 segment this equals
`(length/2)² > 0`.
"""
function p2_seg_min_jacobian(p::P2SegMesh)
    _require_p2seg_structure(p, "p2_seg_min_jacobian")
    nsegs(p) == 0 && return 0.0
    mn = Inf
    for s in 1:nsegs(p)
        _, n, dn, e = _p2seg_bernstein_bound(p.coords, p.seg3, s)
        d = _bound_float(n, dn, e)
        d < mn && (mn = d)
    end
    return mn
end

const _P2_SEG_LENGTH_RULE = let
    points, weights = mesh_integration_points(1, "Gauss16")
    terms = map(eachindex(weights)) do q
        xi = points[3q-2]
        a, b = (1-xi)/2, (1+xi)/2
        (a*a, a*b, b*b)
    end
    terms, weights
end

"""
    p2_seg_length(p::P2SegMesh) -> Float64

Total isoparametric length of a quadratic segment mesh, measured by a fixed
order-16 Gauss rule on `ξ ∈ [-1,1]`. Every element first has to pass the exact
global positive-speed certificate. The integrand `|∂x/∂ξ|` is a square root of
a degree-2 polynomial, so the value is a high-order quadrature estimate, not
an exact integral — use [`p2_seg_min_jacobian`](@ref) for the certified bound.
For a straight-sided P2 segment this reduces to its linear endpoint-chord
length.
"""
function p2_seg_length(p::P2SegMesh)
    _require_p2seg_structure(p, "p2_seg_length")
    nsegs(p) == 0 && return 0.0
    terms, weights = _P2_SEG_LENGTH_RULE
    total, tiny = 0.0, 0.0
    @inbounds for s in 1:nsegs(p)
        T, fmin = _p2seg_bernstein_coeffs(p.coords, p.seg3, s)
        all(>(0), T) || throw(ArgumentError(
            "p2_seg_length: segment $s lacks a global positive-speed certificate"))
        total, tiny = _p2_accumulate_metric(total, tiny, T, fmin, terms, weights)
    end
    total += ldexp(tiny, -128)
    (isfinite(total) && total > 0) || throw(ArgumentError(
        "p2_seg_length: total length is not representable as a positive Float64"))
    return total
end

"""
    validate(p::P2SegMesh) -> MeshDiagnostic

Validate P2 curve storage, shared-edge ownership, the positive linear corner
complex, and the exact global positive-speed certificate of every quadratic
element.
"""
function validate(p::P2SegMesh)
    try
        _require_p2seg_structure(p, "P2SegMesh validation")
    catch err
        err isa InterruptException && rethrow()
        err isa OutOfMemoryError && rethrow()
        err isa ArgumentError || rethrow()
        return MeshDiagnostic(false, [sprint(showerror, err)])
    end
    uncertified = 0
    @inbounds for s in 1:nsegs(p)
        _p2seg_bernstein_bound(p.coords, p.seg3, s)[1] || (uncertified += 1)
    end
    messages = uncertified == 0 ? String[] :
        ["$uncertified quadratic segments lack a global positive-speed certificate"]
    return MeshDiagnostic(isempty(messages), messages)
end

"""
    curve_to_curve!(p::P2SegMesh, project, on_curve; rtol=1e-6)

Curve quadratic-segment mid-nodes onto a curve: `project(x,y,z)` snaps a point
and `on_curve(x,y,z)` gates on the two endpoints. Any projection whose element
loses the exact global positive-speed certificate is reverted, so the mesh
never gains a folded element. Deterministic (segments processed in ascending
mid-node id order). Returns the number of nodes actually moved by more than
`rtol·bbox-diagonal`.
"""
function curve_to_curve!(p::P2SegMesh, project, on_curve; rtol=1e-6)
    tolrel = _input_float(rtol, "curve_to_curve!: rtol")
    (isfinite(tolrel) && tolrel >= 0) ||
        throw(ArgumentError("curve_to_curve!: rtol must be finite and non-negative (got $rtol)"))
    _require_p2seg_structure(p, "curve_to_curve!")
    nsegs(p) == 0 && return 0
    @inbounds for s in 1:nsegs(p)
        _p2seg_bernstein_bound(p.coords,p.seg3,s)[1] ||
            throw(ArgumentError("curve_to_curve!: input segment $s lacks a global positive-speed certificate"))
    end
    function onc(v::Integer)
        q = @inbounds on_curve(p.coords[1,v], p.coords[2,v], p.coords[3,v])
        q isa Bool || throw(ArgumentError("curve_to_curve!: on_curve must return Bool"))
        return q
    end
    segs_of = Dict{Int32,Int32}()
    @inbounds for s in 1:nsegs(p)
        segs_of[p.seg3[3,s]] = Int32(s)
    end
    movetol = _scaled_bbox_diag(p.coords, tolrel)
    ncurved = 0
    originals = Vector{Tuple{Int32,NTuple{3,Float64}}}()
    try
        for mid in sort!(collect(keys(segs_of)))
            s = segs_of[mid]
            a = p.seg3[1,s]; b = p.seg3[2,s]
            (onc(a) && onc(b)) || continue
            old = @inbounds (p.coords[1,mid], p.coords[2,mid], p.coords[3,mid])
            raw = project(old...)
            q = _input_point3(raw, "curve_to_curve!: project result")
            all(isfinite, q) || continue
            push!(originals, (mid, old))
            @inbounds begin
                p.coords[1,mid]=q[1]
                p.coords[2,mid]=q[2]
                p.coords[3,mid]=q[3]
            end
            certified,_,_,_ = _p2seg_bernstein_bound(p.coords,p.seg3,s)
            if certified
                _moved_beyond(q, old, movetol) && (ncurved += 1)
            else
                @inbounds begin
                    p.coords[1,mid]=old[1]
                    p.coords[2,mid]=old[2]
                    p.coords[3,mid]=old[3]
                end
            end
        end
    catch
        for (mid, old) in Iterators.reverse(originals)
            @inbounds begin
                p.coords[1,mid]=old[1]
                p.coords[2,mid]=old[2]
                p.coords[3,mid]=old[3]
            end
        end
        rethrow()
    end
    return ncurved
end

"""
    write_msh_p2(path, p::P2SegMesh; seg_tag=p.seg_tag) -> path

Write a quadratic segment mesh as Gmsh MSH v2.2 with 3-node (type-8) elements.
The mesh's preserved tags are written by default. The destination is replaced
atomically only after all storage, tags, and speed certificates have been
validated.
"""
function write_msh_p2(path, p::P2SegMesh; seg_tag=p.seg_tag)
    path isa AbstractString || throw(ArgumentError(
        "write_msh_p2: path must be a string"))
    isempty(path) && throw(ArgumentError("write_msh_p2: path must not be empty"))
    seg_tag isa AbstractVector || throw(ArgumentError(
        "write_msh_p2: seg_tag must be a vector"))
    length(seg_tag) == nsegs(p) || throw(ArgumentError("write_msh_p2: seg_tag length mismatch"))
    tags=Vector{Int32}(undef,nsegs(p))
    @inbounds for s in 1:nsegs(p)
        tag=seg_tag[s]
        (tag isa Integer && !(tag isa Bool)) || throw(ArgumentError(
            "write_msh_p2: seg tag $s must be an integer other than Bool"))
        0<=tag<=typemax(Int32) ||
            throw(ArgumentError("write_msh_p2: seg tag $tag must be non-negative and fit Int32"))
        tags[s]=Int32(tag)
    end
    _require_p2seg_structure(p, "write_msh_p2")
    @inbounds for s in 1:nsegs(p)
        ok,_,_,_=_p2seg_bernstein_bound(p.coords,p.seg3,s)
        ok || throw(ArgumentError("write_msh_p2: segment $s lacks a global positive-speed certificate"))
    end
    target=abspath(path);parent=dirname(target)
    isdir(parent) || throw(ArgumentError("write_msh_p2: parent directory does not exist: $parent"))
    isdir(target) && throw(ArgumentError(
        "write_msh_p2: destination is a directory: $target"))
    FilePublish.writer_mktemp(parent) do tmp,io
        println(io, "\$MeshFormat"); println(io, "2.2 0 8"); println(io, "\$EndMeshFormat")
        println(io, "\$Nodes"); println(io, nnodes(p))
        @inbounds for i in 1:nnodes(p)
            @printf(io, "%d %.17g %.17g %.17g\n", i, p.coords[1,i], p.coords[2,i], p.coords[3,i])
        end
        println(io, "\$EndNodes")
        println(io, "\$Elements"); println(io, nsegs(p))
        @inbounds for s in 1:nsegs(p)
            tag = tags[s]
            print(io, s, " 8 2 ", tag, " ", tag)
            for k in 1:3; print(io, " ", p.seg3[k,s]); end
            println(io)
        end
        println(io, "\$EndElements")
        flush(io);close(io);Base.rename(tmp,target)
    end
    return path
end

# ════════════════════════════════════════════════════════════════════════════════
# Curved-P2 Jacobian certification on the non-simplex reference families —
# gmsh type-10 (9-node quadrangle), type-12 (27-node hexahedron) and type-13
# (18-node prism).  Every shape function is a product of quadratic Lagrange
# factors on Gmsh's 1-D reference interval [-1,1] (cardinal nodes -1, 0, +1),
# so each Jacobian column is a product-Bernstein polynomial whose exact
# coefficients are accumulated in the same dyadic integer coordinate frame as
# the simplex paths.  The certificates below follow the `p2_min_jacobian`
# contract exactly: the returned Float64 is the smallest exact Bernstein
# coefficient — a conservative global lower bound on the closed reference
# domain, with `> 0` certifying strict positivity everywhere.
#
# 1-D factors on ξ∈[-1,1] with barycentric α=(1-ξ)/2, β=(1+ξ)/2: each ℓ_i is
# the integer table /2 in the degree-2 Bernstein basis (α²,2αβ,β²) and each
# ℓ_i' is the integer table /2 in the degree-1 basis (α,β), so every product
# factor of a shape function or a derivative carries one exact 1/2.
# ════════════════════════════════════════════════════════════════════════════════
const _P2L2_VAL = ((2,-1,0),(0,4,0),(0,-1,2))     # 2·ℓ_i at ξ=-1,0,+1, in B²
const _P2L2_DER = ((-3,1),(4,-4),(-1,3))          # 2·ℓ_i' at ξ=-1,0,+1, in B¹
const _P2B2 = (1,2,1)
const _P2B5 = (1,5,10,10,5,1)
const _P2B6 = (1,6,15,20,15,6,1)

# Per-node 1-D indices (1 ↔ ξ=-1, 2 ↔ 0, 3 ↔ +1) in the gmsh node order of
# `lagrange_nodes`: corners, edge mids, face centers, body center.
const _P2QUAD_NODES = ((1,1),(3,1),(3,3),(1,3),
                        (2,1),(3,2),(2,3),(1,2),(2,2))
const _P2HEX_NODES = (
    (1,1,1),(3,1,1),(3,3,1),(1,3,1),(1,1,3),(3,1,3),(3,3,3),(1,3,3),
    (2,1,1),(1,2,1),(1,1,2),(3,2,1),(3,1,2),(2,3,1),(3,3,2),(1,3,2),
    (2,1,3),(1,2,3),(3,2,3),(2,3,3),
    (2,2,1),(2,1,2),(1,2,2),(3,2,2),(2,3,2),(2,2,3),(2,2,2))
# Prism nodes are (type-9 triangle node a, 1-D w-node b) products on the
# triangle {r,s ≥ 0, r+s ≤ 1} × w ∈ [-1,1] domain.  The type-9 basis enters
# through its exact degree-1 derivative Bernstein rows and the 2·T_a degree-2
# value rows (multi order of _B2TRI_MULTI).
const _P2PRI_NODES = (
    (1,1),(2,1),(3,1),(1,3),(2,3),(3,3),
    (4,1),(6,1),(1,2),(5,1),(2,2),(3,2),
    (4,3),(6,3),(5,3),(4,2),(6,2),(5,2))
const _P2TRI_DR = ((-3,1,1),(-1,3,-1),(0,0,0),(4,-4,0),(0,0,4),(0,0,-4))
const _P2TRI_DS = ((-3,1,1),(0,0,0),(-1,-1,3),(0,-4,0),(0,4,0),(4,0,-4))
const _P2TRI_V2 = ((2,0,0,-1,-1,0),(0,2,0,-1,0,-1),(0,0,2,0,-1,-1),
                    (0,0,0,4,0,0),(0,0,0,0,0,4),(0,0,0,0,4,0))
const _P2TRI_VTX = ((1,0,0),(0,1,0),(0,0,1))
const _P2PRI_GROUP = let G = Array{Int8}(undef,3,3,6)
    for v1 in 1:3, v2 in 1:3, g in 1:6
        q = _P2TRI_VTX[v1] .+ _P2TRI_VTX[v2] .+ _B2TRI_MULTI[g]
        G[v1,v2,g] = Int8(findfirst(==(q),_B4TRI_MULTI))
    end
    G
end

function _p2_element_coords(coords, caller::AbstractString)
    coords isa AbstractMatrix || throw(ArgumentError(
        "$caller: coords must be a matrix"))
    size(coords, 1) == 3 || throw(ArgumentError(
        "$caller: coords must be 3 × nnodes"))
    (eltype(coords) <: Bool || any(value -> value isa Bool, coords)) &&
        throw(ArgumentError("$caller: coordinates must not be Bool"))
    C = try
        Matrix{Float64}(coords)
    catch err
        err isa InterruptException && rethrow()
        err isa OutOfMemoryError && rethrow()
        throw(ArgumentError(
            "$caller: coordinates must be representable as Float64: " *
            sprint(showerror, err)))
    end
    nn = size(C, 2)
    nn <= typemax(Int32) || throw(ArgumentError(
        "$caller: $nn nodes exceed the Int32 indexing limit"))
    @inbounds for i in axes(C, 2), d in 1:3
        isfinite(C[d, i]) || throw(ArgumentError(
            "$caller: node $i has a non-finite coordinate"))
    end
    return C
end

function _p2_element_conn(conn, rows::Int, what::AbstractString,
                          caller::AbstractString)
    conn isa AbstractMatrix || throw(ArgumentError(
        "$caller: $what must be a matrix"))
    size(conn, 1) == rows || throw(ArgumentError(
        "$caller: $what must be $rows × nelements"))
    (eltype(conn) <: Bool || any(value -> value isa Bool, conn)) &&
        throw(ArgumentError("$caller: $what connectivity must not be Bool"))
    size(conn, 2) <= typemax(Int32) || throw(ArgumentError(
        "$caller: $what element count exceeds the Int32 topology limit"))
    T = try
        Matrix{Int32}(conn)
    catch err
        err isa InterruptException && rethrow()
        err isa OutOfMemoryError && rethrow()
        throw(ArgumentError("$caller: $what connectivity must fit Int32: " *
                            sprint(showerror, err)))
    end
    return T
end

function _p2_element_check(coords::AbstractMatrix{Float64}, conn::Matrix{Int32},
                           what::AbstractString, caller::AbstractString)
    nn = size(coords, 2)
    @inbounds for t in axes(conn, 2), k in axes(conn, 1)
        value = conn[k, t]
        1 <= value <= nn || throw(ArgumentError(
            "$caller: $what $t references node $value outside 1:$nn"))
        for j in 1:k-1
            conn[j, t] != value || throw(ArgumentError(
                "$caller: $what $t repeats node $value"))
        end
    end
    return nothing
end

@inline function _p2_det3(a::NTuple{3,BigInt}, b::NTuple{3,BigInt},
                          c::NTuple{3,BigInt})
    a[1]*(b[2]*c[3]-b[3]*c[2]) - a[2]*(b[1]*c[3]-b[3]*c[1]) +
    a[3]*(b[1]*c[2]-b[2]*c[1])
end

# ── P2 quadrangle (gmsh type 10) — Gram determinant g = |∂x/∂u × ∂x/∂v|² ────
# ∂x/∂u has tensor-Bernstein degree (1,2) and ∂x/∂v degree (2,1) on the
# [-1,1]² reference square, so the cross product w has degree (3,3) and g
# degree (6,6).  Each Jacobian column carries 2^e_d/4 per component, so w
# carries 2^(f_c)/16 and g's Bernstein coefficient at (p,q) is
# T_(p,q)·2^(fmin-8)/(C(6,p)C(6,q)); the per-component exponent normalization
# of _p2tri_bernstein_coeffs applies unchanged.
function _p2quad_bernstein_coeffs(coords, quad9, q::Integer)
    C, exps = _integer_element_coords(coords, quad9, q, "quadrangle")
    A = Matrix{BigInt}(undef, 3, 6)   # ∂x/∂u coefficient vectors, degree (1,2)
    B = Matrix{BigInt}(undef, 3, 6)   # ∂x/∂v coefficient vectors, degree (2,1)
    @inbounds for d in 1:3
        for i in 0:1, j in 0:2
            s = zero(BigInt)
            for k in 1:9
                a, b = _P2QUAD_NODES[k]
                c = _P2L2_DER[a][i+1]*_P2L2_VAL[b][j+1]
                c != 0 && (s += C[d,k]*c)
            end
            A[d, i*3+j+1] = s
        end
        for i in 0:2, j in 0:1
            s = zero(BigInt)
            for k in 1:9
                a, b = _P2QUAD_NODES[k]
                c = _P2L2_VAL[a][i+1]*_P2L2_DER[b][j+1]
                c != 0 && (s += C[d,k]*c)
            end
            B[d, i*2+j+1] = s
        end
    end
    # Cross-product coefficient vectors of w̃ = Ã × B̃, degree (3,3).  The
    # C(3,·) product denominators are deferred: Ũ already holds the numerator
    # weights, and they cancel exactly in the squared-norm sum below.
    U = Array{NTuple{3,BigInt}}(undef, 4, 4)
    fill!(U, (BigInt(0), BigInt(0), BigInt(0)))
    @inbounds for i in 0:1, j in 0:2
        m1 = i*3+j+1
        a1 = (A[1,m1], A[2,m1], A[3,m1])
        for i2 in 0:2, j2 in 0:1
            m2 = i2*2+j2+1
            wgt = _P2B2[i2+1]*_P2B2[j+1]
            cross = _bigint_cross(a1, (B[1,m2], B[2,m2], B[3,m2]))
            U[i+i2+1, j+j2+1] = U[i+i2+1, j+j2+1] .+ wgt .* cross
        end
    end
    f = (exps[2]+exps[3], exps[1]+exps[3], exps[1]+exps[2])
    fmin = 2*min(f[1], f[2], f[3])
    T = zeros(BigInt, 7, 7)
    @inbounds for c in 1:3
        shift = 2*f[c] - fmin
        for i in 0:3, j in 0:3, i2 in 0:3, j2 in 0:3
            s = U[i+1,j+1][c]*U[i2+1,j2+1][c]
            s != 0 && (T[i+i2+1, j+j2+1] += s << shift)
        end
    end
    return T, fmin
end

function _p2quad_bernstein_bound(coords, quad9, q::Integer)
    T, fmin = _p2quad_bernstein_coeffs(coords, quad9, q)
    mp = mq = 1
    @inbounds for p in 0:6, qq in 0:6
        T[p+1,qq+1]*_P2B6[mp]*_P2B6[mq] <
            T[mp,mq]*_P2B6[p+1]*_P2B6[qq+1] && (mp = p+1; mq = qq+1)
    end
    return all(>(0), T), T[mp,mq], _P2B6[mp]*_P2B6[mq], fmin-8
end

"""
    p2_quad_min_jacobian(coords, quad9) -> Float64

Minimum exact degree-(6,6) tensor-Bernstein coefficient of the
quadratic-quadrangle Gram determinant `g = |∂x/∂u × ∂x/∂v|²` over all
elements, returned as `Float64`. `coords` is a `3 × nnodes` real coordinate
matrix and `quad9` is a `9 × nquads` integer connectivity matrix in gmsh
type-10 order (corners, then the edge mids on `(1,2),(2,3),(3,4),(4,1)`, then
the face center — the `lagrange_nodes(10)` layout). It is a conservative
global lower bound: `> 0` formally certifies every element is a regular
surface map over the whole closed reference square `[-1,1]²`; `≤ 0` means the
batch is not certified (and may be folded or degenerate). For a planar
parallelogram element this equals `(area/4)² > 0`.
"""
function p2_quad_min_jacobian(coords, quad9)
    C = _p2_element_coords(coords, "p2_quad_min_jacobian")
    Q = _p2_element_conn(quad9, 9, "quad9", "p2_quad_min_jacobian")
    _p2_element_check(C, Q, "quadrangle", "p2_quad_min_jacobian")
    size(Q, 2) == 0 && return 0.0
    mn = Inf
    for q in axes(Q, 2)
        _, n, dn, e = _p2quad_bernstein_bound(C, Q, q)
        d = _bound_float(n, dn, e)
        d < mn && (mn = d)
    end
    return mn
end

# ── P2 hexahedron (gmsh type 12) — signed det J, tensor degree (5,5,5) ─────
# ∂x/∂u has tensor-Bernstein degree (1,2,2), ∂x/∂v (2,1,2), ∂w (2,2,1) on
# [-1,1]³; each carries 2^e_d/8 per component so det J is represented exactly
# by its 216 Bernstein coefficients S_(p,q,r)·2^(scaleexp-9)/(C5p·C5q·C5r).
function _p2hex_bernstein_coeffs(coords, hex27, t::Integer)
    C, exps = _integer_element_coords(coords, hex27, t, "hexahedron")
    A = Matrix{BigInt}(undef, 3, 18)  # ∂x/∂u coefficient vectors, degree (1,2,2)
    B = Matrix{BigInt}(undef, 3, 18)  # ∂x/∂v coefficient vectors, degree (2,1,2)
    D = Matrix{BigInt}(undef, 3, 18)  # ∂x/∂w coefficient vectors, degree (2,2,1)
    @inbounds for d in 1:3
        for i in 0:1, j in 0:2, k in 0:2
            s = zero(BigInt)
            for n in 1:27
                a, b, c = _P2HEX_NODES[n]
                cf = _P2L2_DER[a][i+1]*_P2L2_VAL[b][j+1]*_P2L2_VAL[c][k+1]
                cf != 0 && (s += C[d,n]*cf)
            end
            A[d, i*9+j*3+k+1] = s
        end
        for i in 0:2, j in 0:1, k in 0:2
            s = zero(BigInt)
            for n in 1:27
                a, b, c = _P2HEX_NODES[n]
                cf = _P2L2_VAL[a][i+1]*_P2L2_DER[b][j+1]*_P2L2_VAL[c][k+1]
                cf != 0 && (s += C[d,n]*cf)
            end
            B[d, i*6+j*3+k+1] = s
        end
        for i in 0:2, j in 0:2, k in 0:1
            s = zero(BigInt)
            for n in 1:27
                a, b, c = _P2HEX_NODES[n]
                cf = _P2L2_VAL[a][i+1]*_P2L2_VAL[b][j+1]*_P2L2_DER[c][k+1]
                cf != 0 && (s += C[d,n]*cf)
            end
            D[d, i*6+j*2+k+1] = s
        end
    end
    S = zeros(BigInt, 6, 6, 6)
    @inbounds for i1 in 0:1, j1 in 0:2, k1 in 0:2
        m1 = i1*9+j1*3+k1+1
        a1 = (A[1,m1], A[2,m1], A[3,m1])
        for i2 in 0:2, j2 in 0:1, k2 in 0:2
            m2 = i2*6+j2*3+k2+1
            b2 = (B[1,m2], B[2,m2], B[3,m2])
            for i3 in 0:2, j3 in 0:2, k3 in 0:1
                m3 = i3*6+j3*2+k3+1
                wgt = _P2B2[i2+1]*_P2B2[i3+1]*_P2B2[j1+1]*_P2B2[j3+1]*
                      _P2B2[k1+1]*_P2B2[k2+1]
                S[i1+i2+i3+1, j1+j2+j3+1, k1+k2+k3+1] +=
                    wgt*_p2_det3(a1, b2, (D[1,m3], D[2,m3], D[3,m3]))
            end
        end
    end
    return S, exps[1]+exps[2]+exps[3]
end

function _p2hex_bernstein_bound(coords, hex27, t::Integer)
    S, scaleexp = _p2hex_bernstein_coeffs(coords, hex27, t)
    mp = mq = mr = 1
    @inbounds for p in 0:5, q in 0:5, r in 0:5
        S[p+1,q+1,r+1]*_P2B5[mp]*_P2B5[mq]*_P2B5[mr] <
            S[mp,mq,mr]*_P2B5[p+1]*_P2B5[q+1]*_P2B5[r+1] &&
            (mp = p+1; mq = q+1; mr = r+1)
    end
    return all(>(0), S), S[mp,mq,mr], _P2B5[mp]*_P2B5[mq]*_P2B5[mr], scaleexp-9
end

"""
    p2_hex_min_jacobian(coords, hex27) -> Float64

Minimum exact degree-(5,5,5) tensor-Bernstein coefficient of the
quadratic-hexahedron isoparametric Jacobian determinant `det ∂x/∂(u,v,w)`
over all elements, returned as `Float64`. `coords` is a `3 × nnodes` real
coordinate matrix and `hex27` is a `27 × nhexes` integer connectivity matrix
in gmsh type-12 order (corners, edge mids, face centers, body center — the
`lagrange_nodes(12)` layout). It is a conservative global lower bound: `> 0`
formally certifies every element over the whole closed reference cube
`[-1,1]³`; `≤ 0` means the batch is not certified (and may be folded). For a
straight-sided parallelepiped element this equals `volume/8 > 0`.
"""
function p2_hex_min_jacobian(coords, hex27)
    C = _p2_element_coords(coords, "p2_hex_min_jacobian")
    H = _p2_element_conn(hex27, 27, "hex27", "p2_hex_min_jacobian")
    _p2_element_check(C, H, "hexahedron", "p2_hex_min_jacobian")
    size(H, 2) == 0 && return 0.0
    mn = Inf
    for t in axes(H, 2)
        _, n, dn, e = _p2hex_bernstein_bound(C, H, t)
        d = _bound_float(n, dn, e)
        d < mn && (mn = d)
    end
    return mn
end

# ── P2 prism (gmsh type 13) — signed det J on the product domain ────────────
# ∂x/∂r and ∂x/∂s are triangle-degree-1 × line-degree-2 (9 coefficient
# vectors, each carrying 2^e_d/2), ∂x/∂w is triangle-degree-2 × line-degree-1
# (12 vectors, 2^e_d/4).  det J therefore lives in the triangle-degree-4 ×
# line-degree-5 product Bernstein basis (90 coefficients) and is represented
# exactly by T_(γ,p)·2^(scaleexp-4)/(C(4,γ)·C(5,p)).
function _p2pri_bernstein_coeffs(coords, pri18, t::Integer)
    C, exps = _integer_element_coords(coords, pri18, t, "prism")
    R = Matrix{BigInt}(undef, 3, 9)   # ∂x/∂r coefficient vectors, deg tri-1 × w-2
    S = Matrix{BigInt}(undef, 3, 9)   # ∂x/∂s coefficient vectors, deg tri-1 × w-2
    W = Matrix{BigInt}(undef, 3, 12)  # ∂x/∂w coefficient vectors, deg tri-2 × w-1
    @inbounds for d in 1:3
        for v in 1:3, b in 0:2
            sr = ss = zero(BigInt)
            for n in 1:18
                a, bw = _P2PRI_NODES[n]
                cr = _P2TRI_DR[a][v]*_P2L2_VAL[bw][b+1]
                cr != 0 && (sr += C[d,n]*cr)
                cs = _P2TRI_DS[a][v]*_P2L2_VAL[bw][b+1]
                cs != 0 && (ss += C[d,n]*cs)
            end
            R[d, (v-1)*3+b+1] = sr
            S[d, (v-1)*3+b+1] = ss
        end
        for g in 1:6, b in 0:1
            s = zero(BigInt)
            for n in 1:18
                a, bw = _P2PRI_NODES[n]
                c = _P2TRI_V2[a][g]*_P2L2_DER[bw][b+1]
                c != 0 && (s += C[d,n]*c)
            end
            W[d, (g-1)*2+b+1] = s
        end
    end
    T = zeros(BigInt, 15, 6)
    @inbounds for v1 in 1:3, b1 in 0:2
        m1 = (v1-1)*3+b1+1
        a1 = (R[1,m1], R[2,m1], R[3,m1])
        for v2 in 1:3, b2 in 0:2
            m2 = (v2-1)*3+b2+1
            a2 = (S[1,m2], S[2,m2], S[3,m2])
            for g in 1:6, b3 in 0:1
                m3 = (g-1)*2+b3+1
                wgt = _P2B2[b1+1]*_P2B2[b2+1]*_B2TRI_WEIGHT[g]
                T[Int(_P2PRI_GROUP[v1,v2,g]), b1+b2+b3+1] +=
                    wgt*_p2_det3(a1, a2, (W[1,m3], W[2,m3], W[3,m3]))
            end
        end
    end
    return T, exps[1]+exps[2]+exps[3]
end

function _p2pri_bernstein_bound(coords, pri18, t::Integer)
    T, scaleexp = _p2pri_bernstein_coeffs(coords, pri18, t)
    mg = mp = 1
    @inbounds for g in 1:15, p in 0:5
        T[g,p+1]*_B4TRI_WEIGHT[mg]*_P2B5[mp] <
            T[mg,mp]*_B4TRI_WEIGHT[g]*_P2B5[p+1] && (mg = g; mp = p+1)
    end
    return all(>(0), T), T[mg,mp], _B4TRI_WEIGHT[mg]*_P2B5[mp], scaleexp-4
end

"""
    p2_prism_min_jacobian(coords, pri18) -> Float64

Minimum exact triangle-degree-4 × line-degree-5 product-Bernstein coefficient
of the quadratic-prism isoparametric Jacobian determinant
`det ∂x/∂(r,s,w)` over all elements, returned as `Float64`. `coords` is a
`3 × nnodes` real coordinate matrix and `pri18` is a `18 × nprisms` integer
connectivity matrix in gmsh type-13 order (corners, edge mids, quadrilateral
face centers — the `lagrange_nodes(13)` layout). It is a conservative global
lower bound: `> 0` formally certifies every element over the whole closed
reference prism `{r,s ≥ 0, r+s ≤ 1} × [-1,1]`; `≤ 0` means the batch is not
certified (and may be folded). For a straight-sided prism this equals its
volume `> 0` (the reference prism has unit volume).
"""
function p2_prism_min_jacobian(coords, pri18)
    C = _p2_element_coords(coords, "p2_prism_min_jacobian")
    P = _p2_element_conn(pri18, 18, "pri18", "p2_prism_min_jacobian")
    _p2_element_check(C, P, "prism", "p2_prism_min_jacobian")
    size(P, 2) == 0 && return 0.0
    mn = Inf
    for t in axes(P, 2)
        _, n, dn, e = _p2pri_bernstein_bound(C, P, t)
        d = _bound_float(n, dn, e)
        d < mn && (mn = d)
    end
    return mn
end

# ════════════════════════════════════════════════════════════════════════════════
# Mesh.HighOrderOptimize=1 — bounded interior high-order-node relocation (OPT01).
# ════════════════════════════════════════════════════════════════════════════════
# Generic certificate-gated pass over the full-P2 families holding an exact
# whole-domain Bernstein positivity bound in this module — gmsh type 9 (Tri6,
# degree-4 Gram bound), type 10 (Quad9, degree-(6,6) Gram bound), type 11
# (Tet10, degree-3 determinant bound), type 12 (Hex27, degree-(5,5,5)
# determinant bound) and type 13 (Prism18, product triangle-degree-4 ×
# line-degree-5 determinant bound).  Type 14 (Pyr14) is admitted by
# HighOrderPyramid.jl, which wraps its throw-based interval/Bernstein sign
# certificate as the gate (an inconclusive bound freezes the element).
# Every node referenced by an uncertified block is excluded as a candidate.
#
# A node moves only when it is strictly interior to ONE certified family:
#   * a mid-edge node whose supporting primary edge touches no boundary
#     facet of the combined family complex — mids on boundary faces/edges
#     and on owner-group interfaces carry the CAD-projected geometry
#     supports and never move, and surface-family edge mids (Tri6, Quad9)
#     are never candidates at all since even interior wire edges support
#     the CAD surface (parametric surface sliding is a separate stage);
#   * a face-center node whose supporting primary face is an interior
#     facet of the complex (Hex27, Prism18);
#   * an element-interior node (Quad9 center, Hex27 body center);
#   * and only when no other block family references it at all — a mid
#     shared between a surface and a volume element, or between two
#     different families, is a geometric support and stays fixed.
# Every candidate position must keep the exact Bernstein positivity
# certificate on all incident elements AND strictly improve the minimum
# scaled Jacobian measure sampled at the family's interpolation points —
# det(J)/(|c1|·|c2|·|c3|) for volume families, |c1×c2|/(|c1|·|c2|) for
# surface families (the unsigned scaled-Jacobian analogue of the 2-D map,
# since a Gram bound cannot rank element orientation).  No accepted move
# leaves an incident element uncertified, so the pass never folds an
# element; one that enters folded is repaired when a single move certifies
# every element around the node (a fan whose interior mid was pushed 0.12
# off its edge goes from -0.089 to +0.19), as upstream untangles.

# Interpolation-point sample sets per family.  The ten type-11 points are
# the corners and edge midpoints of the reference tet; the surface
# families use the node coordinates of their own reference elements, and
# the volume families the same tensor/product layouts — the
# `lagrange_nodes` coordinates of each type, listed in gmsh node order.
const _P2_OPT_SAMPLES = (
    (0.,0.,0.), (1.,0.,0.), (0.,1.,0.), (0.,0.,1.),
    (0.5,0.,0.), (0.5,0.5,0.), (0.,0.5,0.),
    (0.,0.,0.5), (0.,0.5,0.5), (0.5,0.,0.5))
const _P2OPT_TRI6_SAMPLES = (
    (0.,0.,0.), (1.,0.,0.), (0.,1.,0.),
    (0.5,0.,0.), (0.,0.5,0.), (0.5,0.5,0.))
const _P2OPT_QUAD9_SAMPLES = Tuple(
    (Float64(a-2), Float64(b-2), 0.0) for (a, b) in _P2QUAD_NODES)
const _P2OPT_HEX27_SAMPLES = Tuple(
    (Float64(a-2), Float64(b-2), Float64(c-2)) for (a, b, c) in _P2HEX_NODES)
const _P2OPT_PRI18_SAMPLES = let rtri =
        ((0.,0.), (1.,0.), (0.,1.), (0.5,0.), (0.5,0.5), (0.,0.5))
    Tuple((rtri[a][1], rtri[a][2], Float64(bw-2)) for (a, bw) in _P2PRI_NODES)
end

# Per-family relocation descriptors.  `facets` are the primary-node cycles
# whose incidence-1 subset bounds the family complex — element edges for
# surface families, faces for volume families; `edge_slots` map mid-edge
# slots to their endpoint corners; `face_slots` map face-center slots to
# the primary facet they interpolate; `interior_slots` are element-interior
# slots that can never touch a boundary facet.
const _P2OPT_FAMILIES = (
    (kind=Val(9), msh=Int32(9), rows=6, primary=3,
     edge_slots=_P2TRI_EDGE_SLOTS, face_slots=(), interior_slots=(),
     facets=((1,2),(2,3),(3,1)),
     samples=_P2OPT_TRI6_SAMPLES, volume=false),
    (kind=Val(10), msh=Int32(10), rows=9, primary=4,
     edge_slots=((5,1,2),(6,2,3),(7,3,4),(8,4,1)),
     face_slots=(), interior_slots=(9,),
     facets=((1,2),(2,3),(3,4),(4,1)),
     samples=_P2OPT_QUAD9_SAMPLES, volume=false),
    (kind=Val(11), msh=Int32(11), rows=10, primary=4,
     edge_slots=_P2_EDGE_SLOTS, face_slots=(), interior_slots=(),
     facets=((1,3,2),(1,2,4),(1,4,3),(4,2,3)),
     samples=_P2_OPT_SAMPLES, volume=true),
    (kind=Val(12), msh=Int32(12), rows=27, primary=8,
     edge_slots=((9,1,2),(10,1,4),(11,1,5),(12,2,3),(13,2,6),(14,3,4),
                 (15,3,7),(16,4,8),(17,5,6),(18,5,8),(19,6,7),(20,7,8)),
     face_slots=((21,(1,4,3,2)),(22,(1,2,6,5)),(23,(1,5,8,4)),
                 (24,(2,3,7,6)),(25,(3,4,8,7)),(26,(5,6,7,8))),
     interior_slots=(27,),
     facets=((1,4,3,2),(1,2,6,5),(1,5,8,4),(2,3,7,6),(3,4,8,7),(5,6,7,8)),
     samples=_P2OPT_HEX27_SAMPLES, volume=true),
    (kind=Val(13), msh=Int32(13), rows=18, primary=6,
     edge_slots=((7,1,2),(8,1,3),(9,1,4),(10,2,3),(11,2,5),(12,3,6),
                 (13,4,5),(14,4,6),(15,5,6)),
     face_slots=((16,(1,2,5,4)),(17,(1,4,6,3)),(18,(2,3,6,5))),
     interior_slots=(),
     facets=((1,3,2),(4,5,6),(1,2,5,4),(1,4,6,3),(2,3,6,5)),
     samples=_P2OPT_PRI18_SAMPLES, volume=true))

# The certified relocation families by gmsh type; `nothing` for every other
# block type (linear cells, points), whose nodes are only tracked as
# exclusions. HighOrderPyramid.jl adds Pyr14 (type 14) through methods on
# the concrete integer types.
function _p2opt_family(msh::Integer)
    for fam in _P2OPT_FAMILIES
        fam.msh == msh && return fam
    end
    return nothing
end

# Shape-function gradients of each certified family at a reference point —
# the same tables the exact Bernstein certificates are built from, in Float64.
# 1-D quadratic Lagrange values/derivatives on [-1,1] at nodes (-1,0,+1):
@inline _p2opt_lagrange1(x) = (0.5x*(x-1.0), 1.0-x*x, 0.5x*(x+1.0))
@inline _p2opt_dlagrange1(x) = (x-0.5, -2.0x, x+0.5)
# Type-9 triangle values in node order (corners, then edge (1,2),(2,3),(3,1)):
@inline function _p2opt_tri_values(r, s)
    L1=1.0-r-s; L2=r; L3=s
    return (L1*(2L1-1), L2*(2L2-1), L3*(2L3-1), 4L1*L2, 4L2*L3, 4L1*L3)
end

@inline function _p2opt_grads(::Val{9}, r, s, w)
    dr, ds = _p2tri_grads(r, s)
    return ((dr[1],ds[1],0.0),(dr[2],ds[2],0.0),(dr[3],ds[3],0.0),
            (dr[4],ds[4],0.0),(dr[5],ds[5],0.0),(dr[6],ds[6],0.0))
end
@inline function _p2opt_grads(::Val{10}, u, v, w)
    lu=_p2opt_lagrange1(u); du=_p2opt_dlagrange1(u)
    lv=_p2opt_lagrange1(v); dv=_p2opt_dlagrange1(v)
    return ntuple(Val(9)) do k
        a, b = _P2QUAD_NODES[k]
        (du[a]*lv[b], lu[a]*dv[b], 0.0)
    end
end
@inline _p2opt_grads(::Val{11}, r, s, t) = _p2_grads(r, s, t)
@inline function _p2opt_grads(::Val{12}, u, v, w)
    lu=_p2opt_lagrange1(u); du=_p2opt_dlagrange1(u)
    lv=_p2opt_lagrange1(v); dv=_p2opt_dlagrange1(v)
    lw=_p2opt_lagrange1(w); dw=_p2opt_dlagrange1(w)
    return ntuple(Val(27)) do n
        a, b, c = _P2HEX_NODES[n]
        (du[a]*lv[b]*lw[c], lu[a]*dv[b]*lw[c], lu[a]*lv[b]*dw[c])
    end
end
@inline function _p2opt_grads(::Val{13}, r, s, w)
    dr, ds = _p2tri_grads(r, s)
    tv = _p2opt_tri_values(r, s)
    lw=_p2opt_lagrange1(w); dw=_p2opt_dlagrange1(w)
    return ntuple(Val(18)) do n
        a, b = _P2PRI_NODES[n]
        (dr[a]*lw[b], ds[a]*lw[b], tv[a]*dw[b])
    end
end

include("HighOrderBezier.jl")

# The family's exact Bernstein positivity certificate — the relocation gate.
# The Float64 coefficients decide it unless rounding could change a sign;
# only then is it evaluated exactly.
function _p2opt_certify(kind::Union{Val{9},Val{10},Val{11},Val{12},Val{13}},
                        coords, conn, t)
    positive = _p2_bezier_positive(kind, coords, conn, t)
    return positive === nothing ? _p2_exact_positive(kind, coords, conn, t) : positive
end
_p2opt_certify(::Val, coords, conn, t) = false

_p2_exact_positive(::Val{9},  coords, conn, t) = _p2tri_bernstein_bound(coords, conn, t)[1]
_p2_exact_positive(::Val{10}, coords, conn, t) = _p2quad_bernstein_bound(coords, conn, t)[1]
_p2_exact_positive(::Val{11}, coords, conn, t) = _p2_bernstein_bound(coords, conn, t)[1]
_p2_exact_positive(::Val{12}, coords, conn, t) = _p2hex_bernstein_bound(coords, conn, t)[1]
_p2_exact_positive(::Val{13}, coords, conn, t) = _p2pri_bernstein_bound(coords, conn, t)[1]

# Whether the step of node `v` from `old` leaves no cell folded that was not folded
# before it. A cell that enters the pass folded can so be unfolded by several steps.
function _p2opt_step_certified(coords, fams, conns, inc, v::Integer, old::NTuple{3,Float64})
    @inbounds for (b, t) in inc
        _p2opt_certify(fams[b].kind, coords, conns[b], t) && continue
        new = (coords[1,v], coords[2,v], coords[3,v])
        coords[1,v] = old[1]; coords[2,v] = old[2]; coords[3,v] = old[3]
        before = _p2opt_certify(fams[b].kind, coords, conns[b], t)
        coords[1,v] = new[1]; coords[2,v] = new[2]; coords[3,v] = new[3]
        before && return false
    end
    return true
end

# Scaled Jacobian measure of the isoparametric map at reference point
# (r,s,u): detJ/(|c1|·|c2|·|c3|) for volume families, |c1×c2|/(|c1|·|c2|)
# for surface families; degenerate or non-finite Jacobian columns give -Inf.
@inline function _p2opt_scaled_jac(coords, fam, conn, t, r, s, u)
    grads=_p2opt_grads(fam.kind, r, s, u)
    j11=0.0;j12=0.0;j13=0.0;j21=0.0;j22=0.0;j23=0.0;j31=0.0;j32=0.0;j33=0.0
    first_node=conn[1,t]
    x0=coords[1,first_node]; y0=coords[2,first_node]; z0=coords[3,first_node]
    @inbounds for k in eachindex(grads)
        v=conn[k,t]; x=coords[1,v]-x0; y=coords[2,v]-y0; z=coords[3,v]-z0; g=grads[k]
        j11+=x*g[1]; j12+=x*g[2]; j13+=x*g[3]
        j21+=y*g[1]; j22+=y*g[2]; j23+=y*g[3]
        j31+=z*g[1]; j32+=z*g[2]; j33+=z*g[3]
    end
    # Divide each column before taking products: this dimensionless measure
    # must not overflow or underflow with the physical element volume/area.
    n1=hypot(j11,j21,j31);n2=hypot(j12,j22,j32)
    (isfinite(n1) && n1>0 && isfinite(n2) && n2>0) || return -Inf
    j11/=n1;j21/=n1;j31/=n1
    j12/=n2;j22/=n2;j32/=n2
    if fam.volume
        n3=hypot(j13,j23,j33)
        (isfinite(n3) && n3>0) || return -Inf
        j13/=n3;j23/=n3;j33/=n3
        return j11*(j22*j33-j23*j32) - j12*(j21*j33-j23*j31) +
               j13*(j21*j32-j22*j31)
    else
        return hypot(j21*j32-j31*j22, j31*j12-j11*j32,
                     j11*j22-j21*j12)
    end
end

# Minimum scaled Jacobian measure over the element's interpolation points.
function _p2opt_elem_jac(coords, fam, conn, t::Integer)
    mn = Inf
    @inbounds for p in fam.samples
        v = _p2opt_scaled_jac(coords, fam, conn, t, p[1], p[2], p[3])
        v < mn && (mn = v)
    end
    return mn
end

# Minimum scaled Jacobian measure over the incident element list of a node —
# `inc` holds `(block_index, column)` pairs into `(fams, conns)`.
function _p2opt_node_jac(coords, fams, conns, inc)
    mn = Inf
    @inbounds for (b, t) in inc
        v = _p2opt_elem_jac(coords, fams[b], conns[b], t)
        v < mn && (mn = v)
    end
    return mn
end

# Sorted global-vertex key of a primary facet cycle — the identity shared by
# coincident facets across elements and across the API's owner-group split.
function _p2opt_facet_key(conn, t::Integer, facet)
    key = Vector{Int32}(undef, length(facet))
    @inbounds for i in eachindex(facet)
        key[i] = conn[facet[i], t]
    end
    return Tuple(sort!(key))
end

# Boundary supports of one family inside a block list: facets with combined
# incidence exactly one (the complex boundary), reported as the set of
# undirected primary edges they contain plus the sorted facet keys
# themselves for the face-center test.  Facet edges come from the
# connectivity's own cycle order — the sorted key is only the identity.
function _p2opt_family_boundary(fam, conns)
    inc = Dict{Tuple{Vararg{Int32}},Int}()
    cycleof = Dict{Tuple{Vararg{Int32}},Tuple{Vararg{Int32}}}()
    @inbounds for conn in conns, t in axes(conn, 2)
        for facet in fam.facets
            key = _p2opt_facet_key(conn, t, facet)
            inc[key] = get(inc, key, 0) + 1
            haskey(cycleof, key) ||
                (cycleof[key] = Tuple(conn[facet[i], t] for i in eachindex(facet)))
        end
    end
    edges = Set{NTuple{2,Int32}}()
    facets = Set{Tuple{Vararg{Int32}}}()
    for (f, c) in inc
        c == 1 || continue
        push!(facets, f)
        cycle = cycleof[f]
        n = length(cycle)
        for i in 1:n
            a, b = cycle[i], cycle[i==n ? 1 : i+1]
            push!(edges, minmax(a, b))
        end
    end
    return edges, facets
end

# Longest primary edge over the incident elements of a node — the step scale
# for candidates whose support is not a primary edge (face/body centers).
function _p2opt_incident_diameter(coords, fams, conns, inc)
    d = 0.0
    @inbounds for (b, t) in inc
        conn = conns[b]
        for facet in fams[b].facets
            n = length(facet)
            for i in 1:n
                a=conn[facet[i],t]; c=conn[facet[i==n ? 1 : i+1],t]
                l = hypot(coords[1,a]-coords[1,c],
                          coords[2,a]-coords[2,c],
                          coords[3,a]-coords[3,c])
                l > d && (d = l)
            end
        end
    end
    return d
end

# Register `node` as a high-order node of family `msh`: references by two
# different certified families mark it -1 — a cross-family support that can
# never move.
@inline function _p2opt_claim!(midfam, node::Int32, msh::Int32)
    midfam[node] = get(midfam, node, msh) == msh ? msh : Int32(-1)
    return nothing
end

# Unit normal of the surface an interior node of a surface family lies on —
# the Newell normal of its elements' primary corners — or `nothing` for
# nodes free in space, and `false` when the surface has no normal.
function _p2opt_support_normal(coords, fams, conns, inc_v, v, interiors)
    v in interiors || return nothing
    nx = ny = nz = 0.0
    for (b, t) in inc_v
        fam = fams[b]
        fam.volume && return nothing
        conn = conns[b]
        o = conn[1, t]
        @inbounds for k in 1:fam.primary
            p = conn[k, t]; q = conn[k == fam.primary ? 1 : k + 1, t]
            px = coords[1,p]-coords[1,o]; py = coords[2,p]-coords[2,o]; pz = coords[3,p]-coords[3,o]
            qx = coords[1,q]-coords[1,o]; qy = coords[2,q]-coords[2,o]; qz = coords[3,q]-coords[3,o]
            nx += (py - qy) * (pz + qz)
            ny += (pz - qz) * (px + qx)
            nz += (px - qx) * (py + qy)
        end
    end
    length_n = hypot(nx, ny, nz)
    (isfinite(length_n) && length_n > 0) || return false
    return (nx/length_n, ny/length_n, nz/length_n)
end

# One bounded descent for node `v` with incident list `inc_v` and initial
# step `h`.  Mutates `coords` in place; returns `(moved, evals)` where
# `evals` counts incident-minimum scaled-Jacobian evaluations performed.
# `normal` confines the steps to the plane orthogonal to it: a surface
# family's interior node (the Quad9 centre) is a surface support, and the
# measure rises when it leaves the surface, so unconfined steps drifted a
# planar Quad9 centre 0.028 off its plane.
function _p2_opt_relocate!(coords, fams, conns, inc_v, v::Integer,
                           h::Float64, hmin::Float64,
                           itermax::Int, tolerance::Float64,
                           normal::Union{Nothing,NTuple{3,Float64}}=nothing,
                           measure::F=_p2opt_node_jac, probe::P=measure) where {F,P}
    f_old = measure(coords, fams, conns, inc_v)
    moved = false
    evals = 1
    iters = 0
    while iters < itermax && h > hmin
        iters += 1
        # Forward-difference gradient of the incident minimum scaled Jacobian.
        gx = gy = gz = 0.0
        ox = oy = oz = 0.0
        @inbounds begin
            ox = coords[1,v]; oy = coords[2,v]; oz = coords[3,v]
            coords[1,v] = ox + h
            gx = probe(coords, fams, conns, inc_v) - f_old
            coords[1,v] = ox
            coords[2,v] = oy + h
            gy = probe(coords, fams, conns, inc_v) - f_old
            coords[2,v] = oy
            coords[3,v] = oz + h
            gz = probe(coords, fams, conns, inc_v) - f_old
            coords[3,v] = oz
        end
        evals += 3
        if normal !== nothing
            along = gx*normal[1] + gy*normal[2] + gz*normal[3]
            gx -= along*normal[1]; gy -= along*normal[2]; gz -= along*normal[3]
        end
        gn = hypot(gx, gy, gz)
        if gn > 0 && isfinite(gn)
            inv = h / gn
            cx = ox + gx*inv; cy = oy + gy*inv; cz = oz + gz*inv
            if all(isfinite, (cx, cy, cz))
                @inbounds begin
                    coords[1,v] = cx; coords[2,v] = cy; coords[3,v] = cz
                end
                # The sampled measure decides first; only an improving step
                # pays for the exact certificates. The accepted steps are
                # those of certifying first: both tests must pass.
                f_new = measure(coords, fams, conns, inc_v)
                evals += 1
                if f_new > f_old + tolerance &&
                        _p2opt_step_certified(coords, fams, conns, inc_v, v, (ox, oy, oz))
                    f_old = f_new
                    moved = true
                else
                    @inbounds begin
                        coords[1,v] = ox; coords[2,v] = oy; coords[3,v] = oz
                    end
                end
            end
        end
        h *= 0.5
    end
    return moved, evals
end

"""
Parametric support of a certified-P2 node that must stay on its owning CAD
entity instead of moving freely in space — the descriptor `sliders` maps
carry in [`optimize_p2_interior!`](@ref).

- `u`: current parameter values (`[u]` for curve-owned nodes, `[u,v]` for
  surface-owned nodes). Replaced — never mutated in place — by an accepted
  candidate so a rejected pass leaves the stored state untouched.
- `lift`: `lift(u::Vector{Float64}) -> NTuple{3,Float64}` re-evaluates the
  owning entity at candidate parameters; it must be the same evaluator that
  produced the node's stored coordinates.
- `lower`, `upper`: per-coordinate parameter bounds; probes and candidates
  are clamped to this box so a node can never leave its entity's range.
"""
mutable struct _P2ParametricSupport
    u::Vector{Float64}
    lift::Any
    lower::Vector{Float64}
    upper::Vector{Float64}
end

# Consistent finite parameter state inside the bounds box — a descriptor that
# fails this check can never slide and its node stays fixed.
function _p2opt_support_usable(support::_P2ParametricSupport)
    d = length(support.u)
    (d == length(support.lower) && d == length(support.upper)) || return false
    support.lift === nothing && return false
    @inbounds for i in 1:d
        (isfinite(support.u[i]) && isfinite(support.lower[i]) &&
         isfinite(support.upper[i]) &&
         support.lower[i] <= support.u[i] <= support.upper[i]) || return false
    end
    return true
end

# Lifted 3-coordinate candidate from a parametric evaluator, or nothing when
# the evaluator cannot produce a finite point.
@inline function _p2opt_lift(lift, u::Vector{Float64})
    p = lift(u)
    p isa Tuple && length(p) == 3 || return nothing
    x = Float64(p[1]); y = Float64(p[2]); z = Float64(p[3])
    (isfinite(x) && isfinite(y) && isfinite(z)) || return nothing
    return (x, y, z)
end

# The change of each parameter that moves a point of `support` by the length one, at its
# current parameters. A step of length `h` stays within the parameter range, also where
# the entity is singular.
function _p2opt_slide_rates(support::_P2ParametricSupport, h::Float64)
    d = length(support.u)
    rates = zeros(d)
    here = _p2opt_lift(support.lift, support.u)
    here === nothing && return rates
    near = copy(support.u)
    @inbounds for i in 1:d
        span = support.upper[i] - support.lower[i]
        span > 0 || continue
        delta = 1e-4 * span
        near[i] = support.u[i] + delta <= support.upper[i] ? support.u[i] + delta : support.u[i] - delta
        point = _p2opt_lift(support.lift, near)
        near[i] = support.u[i]
        point === nothing && continue
        length_moved = hypot(point[1]-here[1], point[2]-here[2], point[3]-here[3])
        rates[i] = min(delta / length_moved, span / h)
    end
    return rates
end

# One bounded ascent for node `v` in the parameter space of `support`, with
# incident list `inc_v` and initial step `h`, a length on the entity.
# Mirrors `_p2_opt_relocate!` step-for-step: forward-difference
# gradient, one step of length `h` along it, certificate gate on every
# incident element, strict improvement to accept, bit-for-bit coordinate
# restore on rejection, `h` halved each iteration.  The difference is that
# probes perturb the parameter state and the candidate position is the
# entity's own evaluation — the node stays exactly on its CAD support.  On
# success `support.u` is replaced by the accepted parameter vector; on
# failure both the coordinates and `support.u` are left untouched.
function _p2_opt_slide!(coords, fams, conns, inc_v, v::Integer,
                        support::_P2ParametricSupport, h::Float64,
                        hmin::Float64, itermax::Int, tolerance::Float64,
                        measure::F=_p2opt_node_jac) where {F}
    f_old = measure(coords, fams, conns, inc_v)
    moved = false
    evals = 1
    iters = 0
    d = length(support.u)
    rates = _p2opt_slide_rates(support, h)
    u = copy(support.u)
    grad = Vector{Float64}(undef, d)
    cand = similar(u)
    @inbounds while iters < itermax && h > hmin
        iters += 1
        fill!(grad, 0.0)
        for i in 1:d
            ui = u[i]
            # Forward probe clamped to the bounds box; fall back to a
            # backward probe when the parameter sits on the upper bound.
            du = min(h * rates[i], support.upper[i] - ui)
            if du > 0
                copyto!(cand, u); cand[i] = ui + du
                p = _p2opt_lift(support.lift, cand)
                if p !== nothing
                    ox = coords[1,v]; oy = coords[2,v]; oz = coords[3,v]
                    coords[1,v] = p[1]; coords[2,v] = p[2]; coords[3,v] = p[3]
                    grad[i] = measure(coords, fams, conns, inc_v) - f_old
                    coords[1,v] = ox; coords[2,v] = oy; coords[3,v] = oz
                    evals += 1
                    continue
                end
            end
            du = min(h * rates[i], ui - support.lower[i])
            if du > 0
                copyto!(cand, u); cand[i] = ui - du
                p = _p2opt_lift(support.lift, cand)
                if p !== nothing
                    ox = coords[1,v]; oy = coords[2,v]; oz = coords[3,v]
                    coords[1,v] = p[1]; coords[2,v] = p[2]; coords[3,v] = p[3]
                    # Backward difference: negate so positive grad still
                    # means the +u direction improves.
                    grad[i] = f_old -
                        measure(coords, fams, conns, inc_v)
                    coords[1,v] = ox; coords[2,v] = oy; coords[3,v] = oz
                    evals += 1
                end
            end
        end
        gn = 0.0
        for i in 1:d
            gn += grad[i] * grad[i]
        end
        gn = sqrt(gn)
        if gn > 0 && isfinite(gn)
            inv = h / gn
            moved_step = false
            for i in 1:d
                ui = u[i]
                ci = ui + grad[i] * inv * rates[i]
                ci = min(support.upper[i], max(support.lower[i], ci))
                cand[i] = ci
                ci != ui && (moved_step = true)
            end
            if moved_step
                p = _p2opt_lift(support.lift, cand)
                if p !== nothing
                    ox = coords[1,v]; oy = coords[2,v]; oz = coords[3,v]
                    coords[1,v] = p[1]; coords[2,v] = p[2]; coords[3,v] = p[3]
                    f_new = measure(coords, fams, conns, inc_v)
                    evals += 1
                    if f_new > f_old + tolerance &&
                            _p2opt_step_certified(coords, fams, conns, inc_v, v, (ox, oy, oz))
                        f_old = f_new
                        copyto!(u, cand)
                        moved = true
                    else
                        coords[1,v] = ox; coords[2,v] = oy; coords[3,v] = oz
                    end
                end
            end
        end
        h *= 0.5
    end
    moved && (support.u = copy(u))
    return moved, evals
end

"""
    optimize_p2_interior!(coords, blocks, movable;
        itermax=100, passes=25, fraction=0.2, hmin_fraction=1e-3,
        tolerance=1e-10, fixed_edges=nothing, fixed_facets=nothing,
        sliders=nothing, threshold_min=Inf, threshold_max=Inf)
        -> (moved, min_before, min_after, sweeps, evals)

Bounded relocation pass for the interior high-order nodes of the certified
quadratic families (gmsh types 9, 10, 11, 12, 13 and 14) — the
`Mesh.HighOrderOptimize=1` engine.  `coords` is the shared `3 × nnodes`
Float64 matrix updated in place; `blocks` is an iterable of
`(msh_type, connectivity)` pairs covering the blocks that share `coords`
(certified families are optimized; every other block only excludes the
nodes it references); `movable` is a length-`nnodes` boolean mask
additionally restricting candidates — a node moves only when it is marked
movable, is referenced exclusively through high-order slots of a single
certified family (never as a corner of any element, never by an
uncertified block), and its support is interior to the family complex:
mid-edge nodes need a primary edge touching no boundary facet (and only
volume-family edge mids are eligible — surface edge mids support the CAD
surface even on interior wire edges), face-center nodes an interior
primary face, and element-interior nodes are always eligible.  `fixed_edges`/`fixed_facets` may pass extra undirected
primary-edge pairs and sorted facet tuples whose mids must also stay fixed
— the API layer uses them for owner-group interfaces that are internal to
the combined complex but still carry surface-projected supports.

`sliders` optionally maps a node index (`Int32`) to a
[`_P2ParametricSupport`](@ref) describing the node's owning-entity
parametrization.  A slider node is a candidate even when `movable` marks it
fixed: instead of free-space relocation it performs the same bounded ascent
in parameter space (`_p2_opt_slide!`), generating candidate coordinates by
re-evaluating `lift(u)` inside `[lower, upper]`, so the node stays exactly
on its CAD entity.  Sliders bypass the boundary-edge/facet support checks —
the caller's classification asserts the entity ownership — but stay blocked
as corners, cross-family or multi-role nodes, and by references from
uncertified blocks other than 1-D cell blocks (a Seg3 block discretizing the
same owning curve shares the node's parameter state rather than conflicting
with it).  An accepted move replaces `support.u`; a rejected one restores
the stored coordinates bit-for-bit and leaves `support.u` untouched.

Each node performs a bounded ascent on a measure of its incident elements:
under a band, the smallest lower end of the Jacobian's range over the
straight element's (Gmsh's scaled Jacobian), or `threshold_max/high` for an
upper end `high` beyond the band; otherwise the minimum of `det J/(|c1|·|c2|·|c3|)` for volume families and
`|c1×c2|/(|c1|·|c2|)` for surface families, sampled at the family's
interpolation points.  A candidate position is kept only when the exact
Bernstein certificate stays positive on every touched element that had it *and*
the minimum strictly improves; otherwise the node is restored
bit-for-bit.  The pass therefore never creates an inverted element, and an
element that enters it folded can be unfolded by several moves.
`itermax` bounds the per-node descent steps, `passes`
bounds global sweeps (a sweep without any accepted move stops early),
`fraction` sets the initial step as a fraction of the supporting length,
`hmin_fraction` stops the descent below that fraction, and `tolerance` is
the strict improvement threshold.  `threshold_min`/`threshold_max` are
upstream's `Mesh.HighOrderThresholdMin/Max`: only the nodes of elements
whose Jacobian over the straight element's leaves
`[threshold_min, threshold_max]` (elements of the highest dimension
present) and of their neighbours are candidates, sweep by sweep.
`threshold_max <= 0` sets no upper bound and `threshold_min = Inf`
optimizes every element.  Returns the number of distinct nodes moved, the
global minimum of the scaled Jacobian (or sampled measure) before/after,
the number of sweeps performed, and the count of candidate evaluations.
"""
function optimize_p2_interior!(coords::AbstractMatrix{Float64},
                               blocks,
                               movable::AbstractVector{Bool};
                               itermax::Integer=100,
                               passes::Integer=25,
                               fraction::Real=0.2,
                               hmin_fraction::Real=1e-3,
                               tolerance::Real=1e-10,
                               fixed_edges::Union{Nothing,Set{NTuple{2,Int32}}}=nothing,
                               fixed_facets::Union{Nothing,Set{Tuple{Vararg{Int32}}}}=nothing,
                               sliders::Union{Nothing,
                                   AbstractDict{Int32,_P2ParametricSupport}}=nothing,
                               threshold_min::Real=Inf,
                               threshold_max::Real=Inf)
    caller = "optimize_p2_interior!"
    blocks isa Tuple && length(blocks) == 2 &&
        blocks[1] isa Integer && (blocks = (blocks,))
    size(coords, 1) == 3 || throw(ArgumentError(
        "$caller: coords must be 3 × nnodes"))
    nn = size(coords, 2)
    nn <= typemax(Int32) || throw(ArgumentError(
        "$caller: $nn nodes exceed the Int32 indexing limit"))
    length(movable) == nn || throw(ArgumentError(
        "$caller: movable must have one entry per node ($(length(movable)) != $nn)"))
    @inbounds for i in axes(coords, 2), d in 1:3
        isfinite(coords[d, i]) || throw(ArgumentError(
            "$caller: node $i has a non-finite coordinate"))
    end
    iters = _p2_limit(itermax, "itermax", caller)
    npass = _p2_limit(passes, "passes", caller)
    frac = _input_float(fraction, "$caller: fraction")
    (isfinite(frac) && frac > 0) ||
        throw(ArgumentError("$caller: fraction must be finite and positive"))
    hfrac = _input_float(hmin_fraction, "$caller: hmin_fraction")
    (isfinite(hfrac) && hfrac >= 0) ||
        throw(ArgumentError("$caller: hmin_fraction must be finite and nonnegative"))
    tol = _input_float(tolerance, "$caller: tolerance")
    (isfinite(tol) && tol >= 0) ||
        throw(ArgumentError("$caller: tolerance must be finite and nonnegative"))
    band_lo = _input_float(threshold_min, "$caller: threshold_min")
    band_hi = _input_float(threshold_max, "$caller: threshold_max")
    (isnan(band_lo) || isnan(band_hi)) && throw(ArgumentError(
        "$caller: threshold_min and threshold_max must not be NaN"))
    band_hi > 0 || (band_hi = Inf)
    measure = band_lo == Inf ? _p2opt_node_jac :
        (at, families, cells, inc) -> _p2opt_node_range(at, families, cells, inc, band_hi)
    if sliders !== nothing
        for (v, support) in sliders
            support isa _P2ParametricSupport || throw(ArgumentError(
                "$caller: sliders values must be _P2ParametricSupport"))
            1 <= v <= nn || throw(ArgumentError(
                "$caller: sliders key $v outside node range 1:$nn"))
        end
    end

    # Certified blocks are converted and optimized; every other block only
    # marks the nodes it references — shared nodes across a family boundary
    # are geometric supports and never candidates.  `crossref` tracks the
    # stronger version used for sliders: a node referenced by an uncertified
    # block is still allowed to slide when that block is a 1-D cell block —
    # a Seg3 discretization of the node's owning curve shares its parameter
    # state instead of conflicting with it.
    fams = Any[]
    conns = Matrix{Int32}[]
    otherref = falses(nn)
    crossref = falses(nn)
    volumes = any(blocks) do item
        fam = item isa Tuple && length(item) == 2 && item[1] isa Integer ?
            _p2opt_family(item[1]) : nothing
        fam !== nothing && fam.volume
    end
    for item in blocks
        item isa Tuple && length(item) == 2 || throw(ArgumentError(
            "$caller: blocks must hold (msh_type, connectivity) pairs"))
        msh, conn = item
        msh isa Integer || throw(ArgumentError(
            "$caller: block type $msh must be an integer"))
        conn isa AbstractVecOrMat{<:Integer} || throw(ArgumentError(
            "$caller: MSH $msh connectivity must be an integer matrix or vector"))
        fam = _p2opt_family(msh)
        # Beside volume cells, a surface cell follows the nodes that slide on its
        # face, as a 1-D cell does on its curve: it is a side of a volume cell.
        follower = fam !== nothing && volumes && !fam.volume
        if fam === nothing || follower
            follows = follower || msh_dimension(msh) == 1
            for v in conn
                if 1 <= v <= nn
                    otherref[v] = true
                    follows || (crossref[v] = true)
                end
            end
            continue
        end
        push!(fams, fam)
        push!(conns, _p2_element_conn(conn, fam.rows, "msh $(fam.msh)", caller))
    end
    isempty(conns) && return (0, Inf, Inf, 0, 0)
    total = sum(size(c, 2) for c in conns; init=0)
    total == 0 && return (0, Inf, Inf, 0, 0)
    for (fam, conn) in zip(fams, conns)
        _p2_element_check(coords, conn, "msh $(fam.msh)", caller)
    end
    bad = _p2opt_bad_elements(coords, fams, conns, band_lo, band_hi)
    if !any(any, bad)
        value = _p2opt_minimum(coords, fams, conns, band_lo)
        return (0, value, value, 0, 0)
    end

    # Node bookkeeping: mid-slot references, mid→support identity, and
    # mid→incident elements.  `midfam` records the single certified family
    # claiming each high-order node (-1 on a cross-family conflict); nodes
    # referenced as corners anywhere, or by an uncertified block, are never
    # movable.
    endp = Dict{Int32,NTuple{2,Int32}}()
    facetof = Dict{Int32,Tuple{Vararg{Int32}}}()
    interiors = Set{Int32}()
    incident = Dict{Int32,Vector{Tuple{Int,Int32}}}()
    midfam = Dict{Int32,Int32}()
    midref = falses(nn)
    cornerref = falses(nn)
    @inbounds for (b, conn) in pairs(conns), t in axes(conn, 2)
        fam = fams[b]
        for k in 1:fam.primary
            cornerref[conn[k, t]] = true
        end
        for (slot, i, j) in fam.edge_slots
            m = conn[slot, t]
            midref[m] = true
            _p2opt_claim!(midfam, m, fam.msh)
            # Edge mids of surface families are surface supports even on
            # interior wire edges — moving them off the CAD surface needs
            # the parametric-slide relocation stage, so only volume-family
            # edge mids (and face/interior slots) become free candidates.
            # Slider mids still need their primary edge and incident list —
            # their candidates come from the owning entity's parametrization.
            fam.volume ||
                (sliders !== nothing && haskey(sliders, m)) || continue
            endp[m] = (conn[i, t], conn[j, t])
            push!(get!(() -> Tuple{Int,Int32}[], incident, m), (b, Int32(t)))
        end
        for (slot, facet) in fam.face_slots
            m = conn[slot, t]
            midref[m] = true
            facetof[m] = _p2opt_facet_key(conn, t, facet)
            _p2opt_claim!(midfam, m, fam.msh)
            push!(get!(() -> Tuple{Int,Int32}[], incident, m), (b, Int32(t)))
        end
        for slot in fam.interior_slots
            m = conn[slot, t]
            midref[m] = true
            push!(interiors, m)
            _p2opt_claim!(midfam, m, fam.msh)
            push!(get!(() -> Tuple{Int,Int32}[], incident, m), (b, Int32(t)))
        end
    end
    # Combined-complex boundary supports per family — the same role
    # `boundary_faces` plays for the legacy tet-only entry, generalized to
    # edge facets for surfaces and to face facets for volume families.
    bedges = Dict{Int32,Set{NTuple{2,Int32}}}()
    bfacets = Dict{Int32,Set{Tuple{Vararg{Int32}}}}()
    byfam = Dict{Int32,Vector{Matrix{Int32}}}()
    for (fam, conn) in zip(fams, conns)
        push!(get!(() -> Matrix{Int32}[], byfam, fam.msh), conn)
    end
    for (msh, cs) in byfam
        bedges[msh], bfacets[msh] = _p2opt_family_boundary(
            _p2opt_family(msh), cs)
    end

    # Candidates, worst-incident-element first.  A parametric slider is a
    # candidate without the movable bit — its support is the entity asserted
    # by the classification, so the boundary-edge/facet tests (which encode
    # "free space cannot leave the geometry") do not apply.  Cross-family
    # conflicts, corners, multi-role nodes and uncertified non-curve block
    # references still keep a slider fixed.
    fedge = fixed_edges === nothing ? NTuple{2,Int32}[] : fixed_edges
    ffacet = fixed_facets === nothing ? Tuple{Vararg{Int32}}[] : fixed_facets
    patch = _p2opt_patches(bad, conns, nn)
    candidates = Tuple{Int32,Float64}[]
    for (mid, fmsh) in midfam
        fmsh > 0 || continue
        slide = sliders === nothing ? nothing : get(sliders, mid, nothing)
        slide !== nothing && !_p2opt_support_usable(slide) && (slide = nothing)
        (midref[mid] && !cornerref[mid]) || continue
        if slide === nothing
            (!otherref[mid] && movable[Int(mid)]) || continue
        else
            crossref[mid] && continue
        end
        # A node must hold exactly one interior role: an element whose own
        # connectivity mixes a node across slot kinds is inconsistent and
        # its node stays fixed.
        roles = (haskey(endp, mid) ? 1 : 0) +
                (haskey(facetof, mid) ? 1 : 0) + (mid in interiors ? 1 : 0)
        roles == 1 || continue
        if slide === nothing && haskey(endp, mid)
            e = endp[mid]
            pair = minmax(e[1], e[2])
            (pair in bedges[fmsh] || pair in fedge) && continue
        elseif slide === nothing && haskey(facetof, mid)
            f = facetof[mid]
            (f in bfacets[fmsh] || f in ffacet) && continue
        end
        # Measuring a node evaluates every incident cell. Only the nodes of
        # the active patch participate in the initial ordering.
        _p2opt_touches(patch, incident[mid]) || continue
        push!(candidates, (mid, measure(coords, fams, conns, incident[mid])))
    end
    min_before = _p2opt_minimum(coords, fams, conns, band_lo)
    isempty(candidates) &&
        return (0, min_before, min_before, 0, 0)
    sort!(candidates; by = last, alg = Base.Sort.MergeSort)

    probe_terms = Float64[]
    moved = falses(nn)
    evals = 0
    sweeps = 0
    for pass in 1:npass
        moved_pass = false
        for (mid, _) in candidates
            inc_v = incident[mid]
            _p2opt_touches(patch, inc_v) || continue
            slide = sliders === nothing ? nothing : get(sliders, mid, nothing)
            if slide !== nothing && !_p2opt_support_usable(slide)
                slide = nothing
            end
            if haskey(endp, mid)
                a, b = endp[mid]
                @inbounds begin
                    ax = coords[1,a]; ay = coords[2,a]; az = coords[3,a]
                    bx = coords[1,b]; by = coords[2,b]; bz = coords[3,b]
                end
                elen = hypot(bx-ax, by-ay, bz-az)
            else
                elen = _p2opt_incident_diameter(coords, fams, conns, inc_v)
            end
            (isfinite(elen) && elen > 0) || continue
            if slide === nothing
                normal = _p2opt_support_normal(coords, fams, conns, inc_v, mid,
                                               interiors)
                normal === false && continue
                probe = if band_lo != Inf && midfam[mid] == 12 && iters >= 4 && frac > 8hfrac
                    _p2_hex_probe!(probe_terms, coords, conns, inc_v, mid, band_hi, measure)
                else
                    measure
                end
                node_moved, node_evals = _p2_opt_relocate!(
                    coords, fams, conns, inc_v, mid,
                    frac*elen, hfrac*elen, iters, tol, normal, measure, probe)
            else
                node_moved, node_evals = _p2_opt_slide!(
                    coords, fams, conns, inc_v, mid, slide,
                    frac*elen, hfrac*elen, iters, tol, measure)
            end
            evals += node_evals
            node_moved || continue
            moved_pass = moved[mid] = true
            _p2opt_update_bad!(bad, coords, fams, conns, inc_v, band_lo, band_hi)
        end
        sweeps = pass
        moved_pass && any(any, bad) || break
        patch = _p2opt_patches(bad, conns, nn)
    end
    min_after = _p2opt_minimum(coords, fams, conns, band_lo)
    return (count(moved), min_before, min_after, sweeps, evals)
end

# The band's objective at a node: the smallest lower end of its elements'
# scaled Jacobian ranges, and `hi/high` for an upper end beyond the band.
function _p2opt_node_range(coords, fams, conns, inc, hi)
    isempty(inc) && return Inf
    # Mostly all elements around a node are of one family: one call that knows its type.
    first_block = first(inc)[1]
    all(entry -> entry[1] == first_block, inc) &&
        return _p2opt_family_range(coords, fams[first_block], conns[first_block], inc, hi)::Float64
    worst = Inf
    for (b, t) in inc
        low, high = _p2_scaled_range(fams[b], coords, conns[b], t)
        worst = min(worst, low, high > hi ? hi / high : Inf)
    end
    return worst
end

function _p2opt_family_range(coords, fam, conn, inc, hi)
    worst = Inf
    for (_, t) in inc
        low, high = _p2_scaled_range(fam, coords, conn, t)
        worst = min(worst, low, high > hi ? hi / high : Inf)
    end
    return worst
end

# The reported minimum: upstream's scaled Jacobian over the elements of the
# highest dimension under a band, the sampled measure otherwise.
function _p2opt_minimum(coords, fams, conns, lo)
    volume = any(fam -> fam.volume, fams)
    return minimum(lo == Inf ? _p2opt_elem_jac(coords, fam, conn, t) :
                   fam.volume == volume ? _p2_scaled_range(fam, coords, conn, t)[1] : Inf
                   for (fam, conn) in zip(fams, conns) for t in axes(conn, 2); init=Inf)
end

# Upstream's badness: an element is optimized when its Jacobian over the
# straight element's leaves [lo, hi]. The mesh's dimension decides: a
# surface element beside volume elements is none of the optimizer's patches.
_p2opt_bad(coords, fam, conn, t, lo, hi) = lo == Inf || begin
    low, high = _p2_scaled_range(fam, coords, conn, t)
    low < lo || high > hi
end

function _p2opt_bad_elements(coords, fams, conns, lo, hi)
    volume = any(fam -> fam.volume, fams)
    return [BitVector(fam.volume == volume && _p2opt_bad(coords, fam, conn, t, lo, hi)
                      for t in axes(conn, 2)) for (fam, conn) in zip(fams, conns)]
end

# The bad elements and their neighbours through a shared node: upstream's
# patches hold at least that layer, whose nodes give a folded element the
# room no single move of its own does.
function _p2opt_patches(bad, conns, nn)
    reached = falses(nn)
    for (flags, conn) in zip(bad, conns), t in findall(flags), node in axes(conn, 1)
        reached[conn[node, t]] = true
    end
    return [BitVector(any(node -> reached[conn[node, t]], axes(conn, 1))
                      for t in axes(conn, 2)) for conn in conns]
end

# Whether every element of `blocks` is inside the band already.
function _p2_blocks_in_band(coords, blocks, lo, hi)
    hi > 0 || (hi = Inf)
    known = [(_p2opt_family(msh), conn) for (msh, conn) in blocks if _p2opt_family(msh) !== nothing]
    return !any(any, _p2opt_bad_elements(coords, first.(known), last.(known), lo, hi))
end

_p2opt_touches(patch, inc) = any(((b, t),) -> patch[b][t], inc)

function _p2opt_update_bad!(bad, coords, fams, conns, inc, lo, hi)
    lo == Inf && return bad
    volume = any(fam -> fam.volume, fams)
    for (b, t) in inc
        fams[b].volume == volume &&
            (bad[b][t] = _p2opt_bad(coords, fams[b], conns[b], t, lo, hi))
    end
    return bad
end

"""
    optimize_p2_tet_interior!(coords, blocks, movable; kw...)
        -> (moved, min_before, min_after, sweeps, evals)

The Tet10-only entry of [`optimize_p2_interior!`](@ref): `blocks` is one
`10 × ne` integer connectivity matrix or an iterable of such matrices,
each handled as a gmsh type-11 block of the generic pass; all keyword
arguments forward unchanged.  Interior face centers and other families'
nodes are outside this entry's scope by construction — use the generic
engine for mixed-family relocation.
"""
function optimize_p2_tet_interior!(coords::AbstractMatrix{Float64},
                                   blocks,
                                   movable::AbstractVector{Bool};
                                   kwargs...)
    blocks isa AbstractMatrix && (blocks = (blocks,))
    return optimize_p2_interior!(
        coords, ((Int32(11), b) for b in blocks), movable; kwargs...)
end

include("HighOrderPyramid.jl")
include("HighOrderElastic.jl")

end # module HighOrder
