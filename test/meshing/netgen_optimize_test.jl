module NetgenOptimizeTest
using Test, Tessella
const A = Tessella.API
const NG = Tessella.Mesh3D

# optimize("Netgen") is Gmsh 4.15.2's NETGEN pass (Ng_OptimizeVolumeMesh). The
# fixtures are the Python gmsh wheel's own data for the OCC unit box at size 0.45:
# box045_in.txt is the mesh just before optimize("Netgen") (coordinates %.17g,
# node lists per entity, boundary triangles, region faces, tetrahedra) and
# box045_out.txt the mesh after it. NETGEN collapses, splits and swaps edges and
# moves every inner vertex by BFGS: 81 -> 99 nodes, 184 -> 294 tetrahedra.
const DATA = joinpath(@__DIR__, "..", "fixtures", "netgen_optimize")

function read_fixture(path)
    nodes = Dict{Int,NTuple{3,Float64}}(); order = Int[]
    entities = Tuple{Int,Int,Vector{Int}}[]
    tris = Dict{Int,Vector{Int}}(); regions = Tuple{Int,Vector{Int}}[]
    tets = Dict{Int,Vector{Int}}()
    lines = readlines(path); k = 1
    while k <= length(lines)
        w = split(lines[k])
        if w[1] == "NODES"
            for q in 1:parse(Int, w[2])
                v = split(lines[k+q]); t = parse(Int, v[1])
                nodes[t] = (parse(Float64, v[2]), parse(Float64, v[3]), parse(Float64, v[4]))
                push!(order, t)
            end
            k += parse(Int, w[2]) + 1
        elseif w[1] == "ENTITYNODES"
            for q in 1:parse(Int, w[2])
                v = parse.(Int, split(lines[k+q]))
                push!(entities, (v[1], v[2], v[4:end]))
            end
            k += parse(Int, w[2]) + 1
        else
            w[1] == "TRIS" && (tris[parse(Int, w[2])] = parse.(Int, w[4:end]))
            w[1] == "REGION" && push!(regions, (parse(Int, w[2]), parse.(Int, w[4:end])))
            w[1] == "TETS" && (tets[parse(Int, w[2])] = parse.(Int, w[4:end]))
            k += 1
        end
    end
    return (; nodes, order, entities, tris, regions, tets)
end

@testset "NETGEN optimizer (Gmsh 4.15.2 optimize(\"Netgen\"))" begin
    input = read_fixture(joinpath(DATA, "box045_in.txt"))
    output = read_fixture(joinpath(DATA, "box045_out.txt"))
    region, faces = only(input.regions)
    # buildNetgenStructure: boundary vertices sorted by number, then the
    # Region's vertices, boundary triangles face by face, the tetrahedra.
    boundary = Int[]
    for f in faces, v in input.tris[f]
        push!(boundary, v)
    end
    boundary = sort!(unique!(boundary))
    volume = only(e[3] for e in input.entities if e[1] == 3 && e[2] == region)
    index = Dict{Int,Int32}()
    points = NTuple{3,Float64}[]
    for v in vcat(boundary, volume)
        push!(points, input.nodes[v]); index[v] = Int32(length(points))
    end
    triangles = NTuple{3,Int32}[]
    for f in faces
        t = input.tris[f]
        for q in 1:3:length(t)
            push!(triangles, (index[t[q]], index[t[q+1]], index[t[q+2]]))
        end
    end
    t = input.tets[region]
    tets = NTuple{4,Int32}[(index[t[q]], index[t[q+1]], index[t[q+2]], index[t[q+3]])
                           for q in 1:4:length(t)]
    new_points, cells = NG._netgen_optimize_region(points, length(boundary), triangles, tets)
    nnodes = length(input.order) - length(volume) + length(new_points)
    if Sys.ARCH === :x86_64
        @test nnodes == 99 == length(output.order)
        @test length(cells) == 294 == length(output.tets[region]) ÷ 4
    else
        @test abs(nnodes - 99) <= 4
        @test abs(length(cells) - 294) <= 12
    end
    if Sys.iswindows() && Sys.ARCH === :x86_64
        # Gmsh's vertex for every NETGEN point, by exact coordinates, and the
        # tetrahedra in NETGEN's order (Gmsh's orientation after
        # setAllVolumesPositive, which swaps the first two vertices).
        where = Dict(p => tag for (tag, p) in output.nodes)
        tagof = Int[get(where, p, 0) for p in vcat(points[1:length(boundary)], new_points)]
        @test all(!iszero, tagof)
        expected = output.tets[region]
        same = 0
        for (k, c) in enumerate(cells)
            v = ntuple(s -> tagof[c[s]], 4)
            P = ntuple(s -> output.nodes[v[s]], 4)
            NG._ng_gmsh_volume(P...) < 0 && (v = (v[2], v[1], v[3], v[4]))
            v == Tuple(expected[4k-3:4k]) && (same += 1)
        end
        @test same == 294
    end

    # The API pass on Tessella's own mesh of the same box: its generate(3) is
    # Gmsh's, so the result is too (counts; node tags and connectivity were
    # compared identical with the wheel).
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.model.occ.add_box(0, 0, 0, 1, 1, 1); A.model.occ.synchronize()
        A.option("Mesh.MeshSizeMin", 0.45); A.option("Mesh.MeshSizeMax", 0.45)
        A.mesh.generate(3)
        A.mesh.optimize("Netgen")
        counts = (length(A.mesh.get_nodes()[1]), sum(length, A.mesh.get_elements(3)[2]))
        if Sys.ARCH === :x86_64
            @test counts == (99, 294)
        else
            @test abs(counts[1] - 99) <= 4 && abs(counts[2] - 294) <= 12
        end
    finally
        A.finalize()
    end
end

@testset "NETGEN handles disconnected tetrahedra" begin
    # Six distinct edges per component exceeds the 64 slots estimated for
    # sixteen tets. The old combine pass probed forever on the 65th edge.
    n = 16
    tet = reshape(collect(Int32, 1:4n), 4, n)
    xyz = Float64[0 1 0 0; 0 0 1 0; 0 0 0 1]
    mesh = Mesh(reduce(hcat, (xyz .+ [2i,0,0] for i in 1:n)); tets=tet)
    result = NG._netgen_optimize_tetrahedra(mesh)
    @test result.mesh.coords == mesh.coords
    @test result.mesh.tets == tet
    @test validate(result.mesh).ok
    # Splits and swaps also share this resizable table. Check unordered
    # membership across growth and reuse independently of the collapse gate.
    pairs = NG._NgPairSet()
    edges = [(t[i],t[j]) for t in eachcol(tet) for (i,j) in NG._NG_TETEDGES]
    for _ in 1:2
        NG._ng_pairs_reset!(pairs, 1)
        @test all(!NG._ng_pairs_test_set!(pairs,a,b) for (a,b) in edges)
        @test all(NG._ng_pairs_test_set!(pairs,b,a) for (a,b) in edges)
    end
end

@testset "NETGEN respects embedded cells and preserves their identities" begin
    # A tetrahedron split at an interior vertex. Its three-dimensional
    # optimizer must not retire row 5 while an embedded cell still uses it.
    xyz = Float64[0 1 0 0 0.2; 0 0 1 0 0.2; 0 0 0 1 0.2]
    tet = Int32[5 1 1 1; 2 5 2 2; 3 3 5 3; 4 4 4 5]
    for (mesh, constraints) in (
            (Mesh(xyz; tets=tet, segs=reshape([5,1],2,1), seg_tag=[7]), (;)),
            (Mesh(xyz; tets=tet, tris=reshape([5,2,1],3,1), tri_tag=[8]), (;)),
            (Mesh(xyz; tets=tet), (; embedded_edges=[(5,1)])),
            (Mesh(xyz; tets=tet), (; embedded_faces=[(5,2,1)])))
        result = NG._netgen_optimize_tetrahedra(mesh; constraints...)
        @test result.rows == 1:5
        @test result.element_numbers == 1:4
        @test result.element_high_water == 4
        @test result.mesh.tets == tet && result.mesh.coords == xyz
        @test result.mesh.segs == mesh.segs && result.mesh.seg_tag == mesh.seg_tag
        @test result.mesh.tris == mesh.tris && result.mesh.tri_tag == mesh.tri_tag
    end

    # The diagonal 4–5 and face (4,5,1) of this bipyramid are internal
    # even though all five vertices are on the boundary.
    xyz = Float64[1 0 -1 0 0; 0 1 -1 0 0; 0 0 0 -1 1]
    tet = Int32[4 4 4; 5 5 5; 1 2 3; 2 3 1]
    mesh = Mesh(xyz; tets=tet)
    @test validate(mesh).ok
    for constraints in ((; embedded_edges=[(5,4)]), (; embedded_faces=[(5,4,1)]))
        result = NG._netgen_optimize_tetrahedra(mesh; constraints...)
        @test result.element_numbers == 1:3
        @test result.mesh.tets == tet
    end
    # The same shape with only boundary constraints must still optimize.
    result = NG._netgen_optimize_tetrahedra(mesh; embedded_edges=[(1,4)],
                                              embedded_faces=[(4,2,1)])
    @test all(>(3), result.element_numbers)
    @test validate(result.mesh).ok
end
end
