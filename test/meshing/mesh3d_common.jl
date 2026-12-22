# Surfaces and checks shared by the mesh3d_*_test.jl files.
using Test, Tessella, Tessella.Mesh3D, Tessella.ExactMesh3D, Tessella.MeshTypes, Tessella.Geometry
using Tessella.Mesh2D: constrained_delaunay, to_mesh, classify_interior

"A generator of reproducible numbers in [0, 1)."
function uniform(seed)
    state = UInt64(seed)
    return function ()
        state ⊻= state << 13; state ⊻= state >> 7; state ⊻= state << 17
        return (state >> 11) / 2.0^53
    end
end
cloud(next, n) = ntuple(_ -> [next() for _ in 1:n], 3)

corners(m, cell) = map(v -> node(m, v), Tuple(cell))
volume(m, tag=nothing) = sum(tet_volume(corners(m, m.tets[:, t])...)
    for t in 1:ntets(m) if tag === nothing || m.tet_tag[t] == tag; init=0.0)
area(m, faces=eachcol(m.tris)) = sum(triangle_area(corners(m, f)...) for f in faces; init=0.0)
longest(m) = maximum(hypot((m.coords[k, a] - m.coords[k, b] for k in 1:3)...) for t in eachcol(m.tets) for a in t for b in t)

"Volume inside a closed surface, by the divergence theorem."
enclosed(s) = abs(sum(eachcol(s.tris)) do t
    a, b, c = corners(s, t)
    a[1] * (b[2] * c[3] - b[3] * c[2]) - a[2] * (b[1] * c[3] - b[3] * c[1]) + a[3] * (b[1] * c[2] - b[2] * c[1])
end) / 6

"Positive tetrahedra, no face in more than two of them, a closed boundary, and the given size."
function check(m, expected; boundary=nothing, edge=Inf, rtol=1e-9)
    @test validate(m).ok
    @test is_closed_manifold(m)
    @test volume(m) ≈ expected rtol=rtol
    boundary === nothing || @test area(m, first(boundary_faces(m.tets))) ≈ boundary rtol=rtol
    edge == Inf || @test longest(m) <= edge + 1e-9
    return m
end
fills(m, surface; options...) = check(m, enclosed(surface); boundary=area(surface), options...)

merged(a, b) = Mesh(hcat(a.coords, b.coords); tris=hcat(a.tris, b.tris .+ Int32(nnodes(a))))

"The prism over a polygon whose top is turned by `twist` around the mean of the corners."
function prism(polygon; height=1.0, twist=0.0)
    n = length(polygon)
    plane = constrained_delaunay(Float64.(first.(polygon)), Float64.(last.(polygon)), [(i, mod1(i + 1, n)) for i in 1:n])
    cap = to_mesh(plane; interior=classify_interior(plane))
    number = Dict(p => i for (i, p) in enumerate(polygon))
    x, y = sum(first, polygon) / n, sum(last, polygon) / n
    turned((u, v)) = ((u - x) * cos(twist) - (v - y) * sin(twist) + x, (u - x) * sin(twist) + (v - y) * cos(twist) + y)
    triangles = NTuple{3,Int}[]
    for i in 1:n
        j = mod1(i + 1, n)
        push!(triangles, (i, j, n + j), (i, n + j, n + i))
    end
    for t in eachcol(cap.tris)
        a, b, c = (number[(cap.coords[1, v], cap.coords[2, v])] for v in t)
        push!(triangles, (a, c, b), (n + a, n + b, n + c))
    end
    points = [[(p..., 0.0) for p in polygon]; [(p..., height) for p in turned.(polygon)]]
    return Mesh(stack(collect.(points)); tris=Int32.(stack(collect.(triangles))))
end

const L_SHAPE = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0), (1.0, 2.0), (0.0, 2.0)]
const U_SHAPE = [(0.0, 0.0), (3.0, 0.0), (3.0, 3.0), (2.0, 3.0), (2.0, 1.0), (1.0, 1.0), (1.0, 3.0), (0.0, 3.0)]
const COMB = [(0.0, 0.0), (5.0, 0.0), (5.0, 2.0), (4.0, 2.0), (4.0, 1.0), (3.0, 1.0), (3.0, 2.0), (2.0, 2.0), (2.0, 1.0),
    (1.0, 1.0), (1.0, 2.0), (0.0, 2.0)]
const STAR = [(2.0, 0.0), (2.6, 1.4), (4.0, 1.5), (3.0, 2.6), (3.4, 4.0), (2.0, 3.2), (0.6, 4.0), (1.0, 2.6), (0.0, 1.5),
    (1.4, 1.4)]
"Schönhardt's polyhedron: no tetrahedra fill it without further points."
schoenhardt() = prism([(cospi(2k / 3), sinpi(2k / 3)) for k in 0:2]; twist=pi / 6)
