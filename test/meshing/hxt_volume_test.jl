module HxtVolumeTest
using Test, Tessella
const A = Tessella.API

# Mesh.Algorithm3D = 10 (HXT): counts are Gmsh 4.15.2's own (Python gmsh
# wheel, one thread), reproduced cell for cell by the port of HXT.
function hxt_counts(build, size)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        build(); A.model.occ.synchronize()
        A.option("Mesh.MeshSizeMin", size); A.option("Mesh.MeshSizeMax", size)
        A.option("Mesh.Algorithm3D", 10)
        A.mesh.generate(3)
        tets = sum(length, A.mesh.get_elements(3)[2]; init=0)
        return length(A.mesh.get_nodes()[1]), tets
    finally
        A.finalize()
    end
end

@testset "HXT volume mesher" begin
    # A box's surface mesh is Gmsh's, so the whole volume is: nodes, tags
    # and connectivity were checked identical (SHA) against the gmsh wheel.
    coarse = hxt_counts(() -> A.model.occ.add_box(0, 0, 0, 1, 1, 1), 0.25)
    fine = hxt_counts(() -> A.model.occ.add_box(0, 0, 0, 1, 1, 1), 0.2)
    if Sys.ARCH === :x86_64
        @test coarse == (145, 399)
        @test fine == (231, 699)
    else
        @test abs(coarse[2] - 399) <= 8
        @test abs(fine[2] - 699) <= 12
    end
    # A thin plate's boundary is not in the Delaunay tetrahedralization of its
    # vertices: Gmsh recovers 14 facets with TetGen/BR (hxt_boundary_recovery),
    # then refines and optimizes.
    plate = hxt_counts(() -> A.model.occ.add_box(0, 0, 0, 1, 1, 0.05), 0.3)
    if Sys.ARCH === :x86_64
        @test plate == (62, 132)
    else
        @test plate[1] == 62 && abs(plate[2] - 132) <= 6
    end
    # A Line embedded in the Volume: HXT constrains its edges (they are in no
    # triangle) and refines around them.
    embedded = hxt_counts(0.25) do
        A.model.occ.add_box(0, 0, 0, 1, 1, 1)
        a = A.model.occ.add_point(0.2, 0.5, 0.5); b = A.model.occ.add_point(0.8, 0.5, 0.5)
        l = A.model.occ.add_line(a, b); A.model.occ.synchronize()
        A.mesh.embed(1, [l], 3, 1)
    end
    if Sys.ARCH === :x86_64
        @test embedded == (146, 414)
    else
        @test embedded[1] >= 140 && abs(embedded[2] - 414) <= 10
    end
end

# A reduced section of a layered model. The original TetGen order leaves
# one edge blocked. Recovering the constrained panels must preserve every
# input vertex and the reciprocal adjacency, including the ghost cells.
@testset "HXT recovers closely spaced panels without splitting the boundary" begin
    H = Tessella.Hxt
    points = [(0,0,0), (-259,19,0), (-100,170,0),
              (-111,160,80), (35,-39,80), (-48,-250,80), (-203,-65,80),
              (35,-39,120), (-132,36,160), (1,-178,160), (56,10,160),
              (129,92,200), (99,-142,200), (-102,2,200),
              (-281,9,240), (-44,35,240), (-120,-167,240), (-50,-85,320)]
    faces = [(2,1,3), (5,4,7), (6,5,7), (9,10,11), (12,14,13), (15,17,16)]
    m = H.Mesh(Float64[v for p in points for v in (p...,0.0)])
    m.tri_node = UInt32[v-1 for face in faces for v in face]
    m.tri_color = UInt32.(1:length(faces))
    append!(m.point_node, UInt32.(0:length(points)-1))
    opt = H.DelaunayOptions(H.bbox(m), nothing, 0, 0, 0.0, false, false)
    H.empty_mesh!(m, opt)
    @test last(H.tri2tet_map(m)) > 0
    m.node, m.neigh, m.ntet = Tessella.Model._model_hxt_boundary_recovery(m)
    resize!(m.flag, m.ntet)
    fill!(m.flag, 0)
    @test last(H.tri2tet_map(m)) == 0
    @test all(i -> m.neigh[m.neigh[i]+1] == i-1, eachindex(m.neigh))
    @test m.nv == length(points)
    @test all(i -> H.point(m,i-1) == points[i], eachindex(points))
end
end
