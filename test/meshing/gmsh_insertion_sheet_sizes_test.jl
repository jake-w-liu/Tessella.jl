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

# One embedded-line box run through the session at size 0.2: Gmsh 4.15.2
# (same calls) has 236 nodes and 731 tetrahedra and relocates node 216 to
# the point below; Tessella left it 0.03 away.
function embedded_line_box(offset, h; smoothing=nothing)
    A = Tessella.API
    A.initialize()
    A.option("General.Terminal", 0)
    A.model.occ.add_box(offset, offset, offset, 1, 1, 1)
    A.model.occ.add_point(offset + 0.2, offset + 0.3, offset + 0.4; tag=100)
    A.model.occ.add_point(offset + 0.8, offset + 0.6, offset + 0.5; tag=101)
    A.model.occ.add_line(100, 101; tag=100)
    A.model.occ.synchronize()
    A.mesh.embed(1, [100], 3, 1)
    A.option("Mesh.MeshSizeMin", h); A.option("Mesh.MeshSizeMax", h)
    smoothing === nothing || A.option("Mesh.Smoothing", smoothing)
    A.mesh.generate(3)
    return A
end

# With zero passes the model driver must also disable the relocation in
# insertVerticesInRegion. Previously it disabled surface smoothing alone.
@testset "Mesh.Smoothing reaches volume insertion" begin
    A = embedded_line_box(0.0, 0.2; smoothing=0)
    try
        tags, xyz, _ = A.mesh.get_nodes()
        @test Tessella.validate(A.mesh.get()).ok
        if Sys.iswindows() && Sys.ARCH === :x86_64
            # Gmsh 4.15.2 with this same size and disabled smoothing. These
            # three interior nodes moved when the volume pass still ran.
            @test length(tags) == 235
            for (tag, expected) in (
                    (212, [0.5222620988659443, 0.4820750340726722, 0.7313224526450639]),
                    (215, [0.4725752170440153, 0.239764508373807, 0.23976450837380703]),
                    (225, [0.2187749646827536, 0.4947666445332737, 0.24653018436271662]))
                k = only(findall(==(tag), tags))
                @test xyz[3k-2:3k] ≈ expected atol=1e-9
            end
        end
    finally
        A.finalize()
    end
end

@testset "a box with an embedded line has Gmsh's relocated vertex" begin
    A = embedded_line_box(0.0, 0.2)
    try
        tags, xyz, _ = A.mesh.get_nodes()
        types, _, nodes = A.mesh.get_elements(3)
        @test length(tags) == 236 && length(nodes[findfirst(==(4), types)]) == 4 * 731
        k = findfirst(==(216), tags)
        @test isapprox(xyz[3k-2:3k], [0.4848059883037209, 0.20216700359132192, 0.5751032417010093];
                       atol=1e-9)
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
    A = embedded_line_box(1e6, 0.2)
    try
        @test length(A.mesh.get_nodes(1, 100)[1]) == 3
        types, _, nodes = A.mesh.get_elements(3)
        @test 4 in types && !isempty(nodes[findfirst(==(4), types)])
    finally
        A.finalize()
    end
end

# Gmsh 4.15.2 inserts without an iteration limit (Mesh.MaxIterDelaunay3D is
# 0). Each iteration pops a cell once, so the node limit bounds the loop; a
# default of one million iterations, a tenth of the node limit, stopped a
# unit cube refined to size 0.0085 (about two million vertices) with
# "iteration limit reached" after its first million insertions.
@testset "insertion is bounded by the node limit, not an iteration count" begin
    @test M3._GMSH3_MAX_ITERATIONS >= M3.PIPELINE_DEFAULT_MAX_NODES
    box = M3.mesh_box(0, 1, 0, 1, 0, 1; hmax=0.5)
    sizes = Dict(Int32(i) => 0.1 for i in axes(box.coords, 2))
    refine(; limits...) = M3._refine_gmsh_delaunay3(box, (x, y, z) -> 0.1;
        extend_boundary=false, minimize_boundary=true, embedded_sizes=sizes, limits...)
    refined = refine(max_iterations=M3._GMSH3_MAX_ITERATIONS)
    @test size(refined.coords, 2) > 2 * size(box.coords, 2) && Tessella.validate(refined).ok
    @test_throws ArgumentError refine(max_nodes=size(box.coords, 2) + 1)
end
end
