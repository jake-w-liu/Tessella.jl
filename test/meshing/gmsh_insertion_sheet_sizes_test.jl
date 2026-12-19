module GmshInsertionSheetSizesTest
# Gmsh's insertVerticesInRegion runs setLcs over the triangles of every GFace,
# embedded Surfaces included, before the tetrahedra: a vertex of an embedded
# sheet is a boundary vertex sized by its sheet triangles. Tessella sized it
# by its tetrahedron edges instead, so Gmsh's tutorial t15 (an embedded
# Surface in Volume 1) gave 431 tetrahedra where Gmsh meshes the same boundary
# with 460 (Tessella's 2-D mesh fed to Gmsh 4.15.2 as discrete surfaces); with
# the sheet sizes Tessella gives 461.
using Test, Tessella
import Tessella.Mesh3D as M3

@testset "embedded sheet vertices take their triangle sizes" begin
    corners = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0), (0.0, 1.0, 0.0),
               (0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (1.0, 1.0, 1.0), (0.0, 1.0, 1.0)]
    faces = [(1, 3, 2), (1, 4, 3), (5, 6, 7), (5, 7, 8), (1, 2, 6), (1, 6, 5),
             (2, 3, 7), (2, 7, 6), (3, 4, 8), (3, 8, 7), (4, 1, 5), (4, 5, 8)]
    coords = hcat(reduce(hcat, [collect(p) for p in corners]), [0.3, 0.3, 0.3])
    center = Int32(9)
    tets = reduce(hcat, [Int32[f[1], f[2], f[3], center] for f in faces])
    mesh = Tessella.Mesh(coords; tets=tets)
    for column in axes(mesh.tets, 2)    # positive orientation
        a, b, c, d = (Tuple(mesh.coords[:, mesh.tets[k, column]]) for k in 1:4)
        if Tessella.MeshTypes.tet_signed_volume(a, b, c, d) < 0
            mesh.tets[1, column], mesh.tets[2, column] = mesh.tets[2, column], mesh.tets[1, column]
        end
    end
    @test Tessella.validate(mesh).ok
    T, _, exterior = M3._gmsh3_triangulation(mesh)
    plain, _ = M3._gmsh3_initial_sizes(T, mesh, exterior, false, Dict{Int32,Float64}())
    # Interior vertex: its longest tetrahedron edge, to the corner (1,1,1).
    @test plain[center] ≈ sqrt(3 * 0.7^2)
    sheet = Set([(Int32(1), Int32(2), center)])
    sized, _ = M3._gmsh3_initial_sizes(T, mesh, exterior, false, Dict{Int32,Float64}();
                                       sheet_faces=sheet)
    # A sheet vertex: its longest sheet-triangle edge, to the corner (1,0,0).
    @test sized[center] ≈ sqrt(0.7^2 + 2 * 0.3^2)
    @test sized[1:8] == plain[1:8]
end

# insertVerticesInRegion ends with Mesh.Smoothing passes of smoothVertex over
# the cells whose quality (the normalized circumradius) is below 0.4: such a
# cell's Region vertices move to the volume-weighted centroid of their stars.
# Tessella's insertion stopped before that pass, so a box with an embedded
# line (whose short chain links leave small cells) kept 69 interior vertices
# where Gmsh 4.15.2 had relocated them, and after optimization had 22,141
# tetrahedra where Gmsh has 22,136.
@testset "insertion relocates the vertices of small cells" begin
    corners = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0), (0.0, 1.0, 0.0),
               (0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (1.0, 1.0, 1.0), (0.0, 1.0, 1.0)]
    faces = [(1, 3, 2), (1, 4, 3), (5, 6, 7), (5, 7, 8), (1, 2, 6), (1, 6, 5),
             (2, 3, 7), (2, 7, 6), (3, 4, 8), (3, 8, 7), (4, 1, 5), (4, 5, 8)]
    coords = hcat(reduce(hcat, [collect(p) for p in corners]), [0.3, 0.3, 0.3])
    tets = reduce(hcat, [Int32[f[1], f[2], f[3], 9] for f in faces])
    mesh = Tessella.Mesh(coords; tets=tets)
    for column in axes(mesh.tets, 2)
        a, b, c, d = (Tuple(mesh.coords[:, mesh.tets[k, column]]) for k in 1:4)
        if Tessella.MeshTypes.tet_signed_volume(a, b, c, d) < 0
            mesh.tets[1, column], mesh.tets[2, column] = mesh.tets[2, column], mesh.tets[1, column]
        end
    end
    # Large corner sizes: every cell is far below the insertion target, and its
    # normalized circumradius is below 0.4.
    corner_sizes = Dict(Int32(i) => 10.0 for i in 1:8)
    refine(smoothing) = M3._refine_gmsh_delaunay3(mesh, (x, y, z) -> 10.0;
        native_storage_order=true, embedded_sizes=corner_sizes, smoothing)
    # The cells come back in Gmsh's order; compare them as vertex sets.
    cells(m) = sort!([sort!(m.tets[:, c]) for c in axes(m.tets, 2)])
    still = refine(0)
    @test still.coords == mesh.coords && cells(still) == cells(mesh)
    moved = refine(1)
    @test cells(moved) == cells(mesh)
    @test moved.coords[:, 1:8] == mesh.coords[:, 1:8]
    # The cells tile the unit cube, so the centroid of their volume-weighted
    # centroids is the cube's centre.
    @test isapprox(moved.coords[:, 9], [0.5, 0.5, 0.5]; atol=1e-12)
    @test Tessella.validate(moved).ok
    @test_throws ArgumentError M3._refine_gmsh_delaunay3(mesh, (x, y, z) -> 10.0;
        native_storage_order=true, smoothing=-1)
end

@testset "a box with an embedded line has Gmsh's tetrahedra" begin
    A = Tessella.API
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.model.occ.add_box(0, 0, 0, 1, 1, 1)
        A.model.occ.add_point(0.2, 0.3, 0.4; tag=100)
        A.model.occ.add_point(0.8, 0.6, 0.5; tag=101)
        A.model.occ.add_line(100, 101; tag=100)
        A.model.occ.synchronize()
        A.mesh.embed(1, [100], 3, 1)
        A.option("Mesh.MeshSizeMin", 0.06); A.option("Mesh.MeshSizeMax", 0.06)
        A.mesh.generate(3)
        count(dim, type) = (r = A.mesh.get_elements(dim);
            sum((length(r[2][i]) for i in eachindex(r[1]) if r[1][i] == type); init=0))
        # Gmsh 4.15.2, same calls: 4641 nodes, 4136 triangles, 22136 tetrahedra.
        @test (length(A.mesh.get_nodes()[1]), count(2, 2), count(3, 4)) == (4641, 4136, 22136)
    finally
        A.finalize()
    end
end
# An embedded curve far from the origin: its chain vertices carry the
# rounding of coordinates near 1e6 (one unit in the last place is 1.2e-10),
# so none lies within the former absolute 1e-12 of the line, and a box at
# offset 1e6 with an embedded line stopped with "embedded Curve[100] is
# absent from the final tetrahedron edge complex" (Gmsh 4.15.2 meshes it).
@testset "segment coverage far from the origin" begin
    o = 1e6
    p = (o + 0.2, o + 0.3, o + 0.4); q = (o + 0.8, o + 0.6, o + 0.5)
    m = p .+ (q .- p) ./ 3
    v = q .- p; w = m .- p
    off = hypot(v[2]*w[3]-v[3]*w[2], v[3]*w[1]-v[1]*w[3], v[1]*w[2]-v[2]*w[1]) / hypot(v...)
    @test off > 1e-12
    a = (o + 0.5, o + 0.2, o + 0.9); b = (o + 0.4, o + 0.8, o + 0.1)
    coords = reduce(hcat, [collect(x) for x in (p, m, q, a, b)])
    tets = Int32[1 2; 2 3; 4 4; 5 5]
    for column in axes(tets, 2)
        x = ntuple(k -> Tuple(coords[:, tets[k, column]]), 4)
        if Tessella.MeshTypes.tet_signed_volume(x...) < 0
            tets[3, column], tets[4, column] = tets[4, column], tets[3, column]
        end
    end
    mesh = Tessella.Mesh(coords; tets=tets)
    @test Tessella.validate(mesh).ok
    @test M3.mesh_covers_segment3(mesh, p, q)
    @test !M3.mesh_covers_segment3(mesh, p, q .+ (0.0, 1e-6, 0.0))
    @test !M3.mesh_covers_segment3(mesh, p, a .+ (0.0, 0.0, 1e-6))
end

@testset "an embedded line far from the origin is recovered" begin
    A = Tessella.API
    A.initialize()
    try
        A.option("General.Terminal", 0)
        o = 1e6
        A.model.occ.add_box(o, o, o, 1, 1, 1)
        A.model.occ.add_point(o + 0.2, o + 0.3, o + 0.4; tag=100)
        A.model.occ.add_point(o + 0.8, o + 0.6, o + 0.5; tag=101)
        A.model.occ.add_line(100, 101; tag=100)
        A.model.occ.synchronize()
        A.mesh.embed(1, [100], 3, 1)
        A.option("Mesh.MeshSizeMin", 0.06); A.option("Mesh.MeshSizeMax", 0.06)
        A.mesh.generate(3)
        @test length(A.mesh.get_nodes(1, 100)[1]) == 11
        types, _, nodes = A.mesh.get_elements(3)
        @test 4 in types && !isempty(nodes[findfirst(==(4), types)])
    finally
        A.finalize()
    end
end
end
