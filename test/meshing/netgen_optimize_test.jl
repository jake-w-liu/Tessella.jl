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
const DATA = joinpath(@__DIR__, "..", "data", "netgen_optimize")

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
end
