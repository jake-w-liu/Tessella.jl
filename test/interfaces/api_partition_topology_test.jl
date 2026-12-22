module APIPartitionTopologyTest

using Test, Tessella

const API = Tessella.API

# Gmsh's partition topology (meshPartition.cpp: createNewEntities,
# divideNonConnectedEntities, createPartitionTopology, assignMeshVertices),
# entity by entity. The mesh is Gmsh's coarse unit cube (100 tetrahedra) read
# from MSH 4.1, partitioned with the element-to-partition split METIS gives in
# Gmsh 4.15.2 (gmsh.model.mesh.partition(3)), passed explicitly to both
# programs. Each row is Gmsh's answer for one entity: (dim, tag, node count,
# order-weighted sum of getNodes tags, element count, order-weighted sum of
# getElements tags, parent, partitions, oriented boundary). The signs in the
# last three rows are the surfaces' orientation in the volume; Gmsh compares
# vertex lists literally and prints minus signs for 30, 34, 31, 33, 36, 38, 37
# and 39, whose triangles only start at another vertex.
const MSH = joinpath(@__DIR__, "..", "fixtures", "gmsh_4152_api_partition_cube.msh")

# Partition of element tags 1:216, one digit per element.
const SPLIT = "112322321311231321133233133121123123221312312131332111133122311232233131222233121132333112222332123231133222311113333222222333121232331111331113113311332232322311112222121111113322221213213333332233333333222222222222"

const GMSH = [(0,1,0,0,0,0,(-1,-1),[],[]),
 (0,2,0,0,0,0,(-1,-1),[],[]),
 (0,3,0,0,0,0,(-1,-1),[],[]),
 (0,4,0,0,0,0,(-1,-1),[],[]),
 (0,5,0,0,0,0,(-1,-1),[],[]),
 (0,6,0,0,0,0,(-1,-1),[],[]),
 (0,10,0,0,0,0,(-1,-1),[],[]),
 (0,14,0,0,0,0,(-1,-1),[],[]),
 (0,15,1,1,1,101,(0,1),[3],[]),
 (0,16,1,2,1,102,(0,2),[1],[]),
 (0,17,1,3,1,103,(0,3),[1],[]),
 (0,18,1,4,1,104,(0,4),[3],[]),
 (0,19,1,5,1,105,(0,5),[3],[]),
 (0,20,1,6,1,106,(0,6),[2],[]),
 (0,21,1,7,1,107,(0,10),[2],[]),
 (0,22,1,8,1,108,(0,14),[2],[]),
 (0,23,1,13,1,259,(1,6),[2,3],[]),
 (0,24,1,34,1,260,(2,21),[1,2,3],[]),
 (0,25,1,11,1,261,(1,3),[1,3],[]),
 (0,26,1,9,1,262,(1,1),[1,3],[]),
 (0,27,1,16,1,263,(1,9),[2,3],[]),
 (0,28,1,18,1,264,(1,12),[1,2],[]),
 (0,29,1,19,1,265,(1,16),[1,2],[]),
 (0,30,1,20,1,266,(1,20),[2,3],[]),
 (0,31,1,27,1,267,(2,13),[1,2,3],[]),
 (1,1,0,0,0,0,(-1,-1),[],[1,2]),
 (1,2,0,0,0,0,(-1,-1),[],[2,3]),
 (1,3,0,0,0,0,(-1,-1),[],[3,4]),
 (1,4,0,0,0,0,(-1,-1),[],[4,1]),
 (1,6,0,0,0,0,(-1,-1),[],[5,6]),
 (1,7,0,0,0,0,(-1,-1),[],[6,10]),
 (1,8,0,0,0,0,(-1,-1),[],[10,14]),
 (1,9,0,0,0,0,(-1,-1),[],[14,5]),
 (1,11,0,0,0,0,(-1,-1),[],[1,5]),
 (1,12,0,0,0,0,(-1,-1),[],[2,6]),
 (1,16,0,0,0,0,(-1,-1),[],[3,10]),
 (1,20,0,0,0,0,(-1,-1),[],[4,14]),
 (1,21,0,0,1,109,(1,1),[3],[15,26]),
 (1,22,0,0,1,110,(1,1),[1],[26,16]),
 (1,23,1,10,2,335,(1,2),[1],[16,17]),
 (1,24,0,0,1,113,(1,3),[1],[17,25]),
 (1,25,0,0,1,114,(1,3),[3],[25,18]),
 (1,26,1,12,2,347,(1,4),[3],[18,15]),
 (1,27,0,0,1,117,(1,6),[3],[19,23]),
 (1,28,0,0,1,118,(1,6),[2],[23,20]),
 (1,29,1,14,2,359,(1,7),[2],[20,21]),
 (1,30,1,15,2,365,(1,8),[2],[21,22]),
 (1,31,0,0,1,123,(1,9),[2],[22,27]),
 (1,32,0,0,1,124,(1,9),[3],[27,19]),
 (1,33,1,17,2,377,(1,11),[3],[15,19]),
 (1,34,0,0,1,127,(1,12),[1],[16,28]),
 (1,35,0,0,1,128,(1,12),[2],[28,20]),
 (1,36,0,0,1,129,(1,16),[1],[17,29]),
 (1,37,0,0,1,130,(1,16),[2],[29,21]),
 (1,38,0,0,1,131,(1,20),[3],[18,30]),
 (1,39,0,0,1,132,(1,20),[2],[30,22]),
 (1,40,0,0,1,238,(2,13),[1,2],[28,31]),
 (1,41,0,0,1,239,(2,13),[1,3],[31,26]),
 (1,42,1,42,2,752,(2,26),[2,3],[27,23]),
 (1,43,2,64,3,1494,(2,1),[1,3],[25,26]),
 (1,44,0,0,1,242,(2,21),[1,3],[25,24]),
 (1,45,1,39,2,739,(2,25),[2,3],[30,27]),
 (1,46,1,33,2,754,(2,21),[2,3],[24,30]),
 (1,47,1,45,2,759,(3,1),[1,2,3],[24,31]),
 (1,48,2,88,3,1499,(2,17),[1,2],[29,28]),
 (1,49,1,26,2,765,(2,13),[2,3],[23,31]),
 (1,50,1,35,2,760,(2,21),[1,2],[24,29]),
 (2,1,0,0,0,0,(-1,-1),[],[1,2,3,4]),
 (2,13,0,0,0,0,(-1,-1),[],[1,12,-6,-11]),
 (2,17,0,0,0,0,(-1,-1),[],[2,16,-7,-12]),
 (2,21,0,0,0,0,(-1,-1),[],[3,20,-8,-16]),
 (2,25,0,0,0,0,(-1,-1),[],[4,11,-9,-20]),
 (2,26,0,0,0,0,(-1,-1),[],[6,7,8,9]),
 (2,27,0,0,5,2098,(2,1),[3],[21,25,26,-43]),
 (2,28,2,70,9,6402,(2,1),[1],[22,23,24,43]),
 (2,29,1,28,7,4341,(2,13),[3],[-27,-33,21,-41,-49]),
 (2,30,0,0,2,449,(2,13),[1],[22,34,40,41]),
 (2,31,1,25,5,2356,(2,13),[2],[-28,35,-40,49]),
 (2,32,2,94,9,7655,(2,17),[1],[-34,23,36,48]),
 (2,33,0,0,5,2520,(2,17),[2],[-29,-35,37,-48]),
 (2,34,1,36,5,2756,(2,21),[1],[-36,24,44,50]),
 (2,35,0,0,3,1091,(2,21),[3],[25,38,-44,-46]),
 (2,36,0,0,6,3852,(2,21),[2],[-30,-37,39,46,-50]),
 (2,37,3,229,12,15428,(2,25),[3],[-32,-38,26,33,-45]),
 (2,38,0,0,2,587,(2,25),[2],[-31,-39,45]),
 (2,39,0,0,2,611,(2,26),[3],[27,32,-42]),
 (2,40,3,253,12,16562,(2,26),[2],[28,29,30,31,42]),
 (2,41,0,0,8,8241,(3,1),[2,3],[-42,-45,-46,47,-49]),
 (2,42,0,0,5,3450,(3,1),[1,3],[-41,43,-44,-47]),
 (2,43,0,0,8,8291,(3,1),[1,2],[-40,47,-48,-50]),
 (3,1,0,0,0,0,(-1,-1),[],[-1,26,13,17,21,25]),
 (3,2,0,0,33,34015,(3,1),[1],[-28,30,34,32,42,43]),
 (3,3,0,0,33,40510,(3,1),[2],[31,33,36,38,40,41,-43]),
 (3,4,0,0,34,39555,(3,1),[3],[-27,37,39,29,35,-41,-42])]

checksum(v) = sum(i * Int(x) for (i, x) in enumerate(v); init=0)

function signature()
    rows = []
    for (d, t) in API.model.get_entities()
        n = API.mesh.get_nodes(d, t)[1]
        e = [x for b in API.mesh.get_elements(d, t)[2] for x in b]
        p = API.model.get_parent(d, t)
        b = d > 0 ? [x[2] for x in API.model.get_boundary([(d, t)], false, true)] : Int[]
        push!(rows, (d, t, length(n), checksum(n), length(e), checksum(e), (p[1], p[2]),
                     Int.(API.model.get_partitions(d, t)), Int.(b)))
    end
    return rows
end

expected() = [(r[1], r[2], r[3], r[4], r[5], r[6], r[7], collect(Int, r[8]), collect(Int, r[9])) for r in GMSH]

@testset "partition topology entity by entity as Gmsh" begin
    API.initialize()
    try
        API.option("General.Terminal", 0)
        API.open(MSH)
        API.option("Mesh.PartitionCreateTopology", 1)
        API.mesh.partition(3, collect(1:216), [parse(Int, c) for c in SPLIT])
        @test signature() == expected()
    finally
        API.finalize()
    end
end

# A second-order brick of two hexahedra, two prisms and a pyramid with four
# cells on its base, split in three with ghost cells. Each row is Gmsh's answer:
# (dim, tag, node count, node checksum, element types, element count, element
# checksum, connectivity checksum, parent, partitions, unsigned boundary, ghost
# cells with their own partitions).
const BRICK = joinpath(@__DIR__, "..", "fixtures", "gmsh_4152_api_partition_brick.msh")
const BRICK_GMSH = [
 (1,1,3,72,[8],1,28,72,(2,5),[2,3],[],[]),
 (1,2,3,85,[8],1,29,85,(2,5),[1,2],[],[]),
 (1,3,3,145,[8],1,30,145,(3,1),[1,2,3],[],[]),
 (2,5,0,0,[],0,0,0,(-1,-1),[],[],[]),
 (2,6,6,536,[9,10],2,54,2172,(2,5),[2],[1,2],[]),
 (2,7,3,116,[9],1,17,355,(2,5),[3],[1],[]),
 (2,8,6,468,[10],1,18,922,(2,5),[1],[2],[]),
 (2,9,6,1034,[10],1,25,1852,(3,1),[2,3],[1],[]),
 (2,10,3,220,[10],1,26,1303,(3,1),[1,2],[2,3],[]),
 (2,11,6,730,[10],1,27,1461,(3,1),[1,3],[3],[]),
 (3,1,0,0,[],0,0,0,(-1,-1),[],[5],[]),
 (3,2,6,850,[12],1,20,12637,(3,1),[1],[8,10,11],[]),
 (3,3,12,4081,[12,13],2,65,38192,(3,1),[2],[6,9,10],[]),
 (3,5,6,1266,[13],1,23,8166,(3,1),[3],[7,9],[]),
 (3,6,5,953,[14],1,24,4891,(3,1),[3],[11],[]),
 (3,7,0,0,[12,14],2,69,33927,(-1,-1),[1],[],[(24,3),(21,2)]),
 (3,8,0,0,[12,13,14],3,138,66581,(-1,-1),[2],[],[(24,3),(20,1),(23,3)]),
 (3,9,0,0,[12,13],3,128,89169,(-1,-1),[3],[],[(22,2),(20,1),(21,2)])]

function brick_signature()
    return map(API.model.get_entities()) do (d, t)
        nodes = API.mesh.get_nodes(d, t)[1]
        types, elements, connectivity = API.mesh.get_elements(d, t)
        kind = API.model.get_type(d, t)
        boundary = [abs(x[2]) for x in API.model.get_boundary([(d, t)], false, true)]
        ghosts = startswith(kind, "Ghost") ? sort(collect(zip(API.mesh.get_ghost_elements(d, t)...))) : []
        parent = startswith(kind, "Partition") ? API.model.get_parent(d, t) : (-1, -1)
        parts = startswith(kind, r"Partition|Ghost") ? API.model.get_partitions(d, t) : Int[]
        (d, t, length(nodes), checksum(nodes), Int.(types), sum(length, elements; init=0),
         checksum(reduce(vcat, elements; init=UInt64[])), checksum(reduce(vcat, connectivity; init=UInt64[])),
         (Int(parent[1]), Int(parent[2])), Int.(parts), Int.(boundary), [Int.(g) for g in ghosts])
    end
end

# Twice the vector area of a volume partition's boundary, whose faces must all
# be meshed, each surface taken
# with its sign: zero when every sign is the surface's orientation.
function closed_boundary(volume)
    area = zeros(3)
    for (_, signed) in API.model.get_boundary([(3, volume)], false, true)
        for (type, nodes) in zip(API.mesh.get_elements(2, abs(signed))[[1, 3]]...)
            width = type in (2, 9) ? 3 : 4
            stride = Dict(2 => 3, 3 => 4, 9 => 6, 10 => 9)[type]
            for k in 1:stride:length(nodes)
                x = [API.mesh.get_node(nodes[k+i])[1] for i in 0:width-1]
                a, b = width == 3 ? (x[2] - x[1], x[3] - x[1]) : (x[3] - x[1], x[4] - x[2])
                area .+= sign(signed) .* [a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1]]
            end
        end
    end
    return maximum(abs, area) < 1e-12
end

@testset "hexahedra, prisms, pyramids, order 2 and ghost cells as Gmsh" begin
    API.initialize()
    try
        API.option("General.Terminal", 0)
        API.open(BRICK)
        API.option("Mesh.PartitionCreateTopology", 1)
        API.option("Mesh.PartitionCreateGhostCells", 1)
        API.mesh.partition(3, collect(16:24), [2, 3, 1, 2, 1, 2, 2, 3, 3])
        sorted(rows) = [(r[1:11]..., sort(collect(Tuple{Int,Int}, r[12]))) for r in rows]
        @test sorted(brick_signature()) == sorted(BRICK_GMSH)
        API.mesh.unpartition()
        @test API.model.get_number_of_partitions() == 0 &&
            sum(length, API.mesh.get_elements()[2]) == 9
        # The cube's volumes, all of whose boundary is meshed.
        API.open(MSH)
        API.option("Mesh.PartitionCreateGhostCells", 0)
        API.mesh.partition(3, collect(1:216), [parse(Int, c) for c in SPLIT])
        @test all(closed_boundary, 2:4)
    finally
        API.finalize()
    end
end

end
