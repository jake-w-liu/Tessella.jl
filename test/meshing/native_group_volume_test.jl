module NativeGroupVolumeTest
using Test, Tessella
const A = Tessella.API

# Gmsh's MeshDelaunayVolume meshes the Regions connected through shared
# Surfaces together: one Delaunay of all their vertices, one TetGen/BR
# recovery of all their bounding and embedded faces, then the cells are
# split per Region as insertVerticesInRegion classifies them. Counts are
# Gmsh 4.15.2's (Python gmsh wheel, one thread).

# Two unit cubes sharing the face x = 1 and a sheet z = 0.5 crossing it: one
# piece embedded in each Volume, their common edge embedded in the shared
# face. Built-in kernel, so the 2-D mesh is Gmsh's node for node.
const SHEET2 = """
lc = 0.3;
Point(1) = {0, 0, 0, lc}; Point(2) = {1, 0, 0, lc}; Point(3) = {1, 1, 0, lc}; Point(4) = {0, 1, 0, lc};
Point(5) = {0, 0, 1, lc}; Point(6) = {1, 0, 1, lc}; Point(7) = {1, 1, 1, lc}; Point(8) = {0, 1, 1, lc};
Point(9) = {2, 0, 0, lc}; Point(10) = {2, 1, 0, lc}; Point(11) = {2, 0, 1, lc}; Point(12) = {2, 1, 1, lc};
Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4}; Line(4) = {4, 1};
Line(5) = {5, 6}; Line(6) = {6, 7}; Line(7) = {7, 8}; Line(8) = {8, 5};
Line(9) = {1, 5}; Line(10) = {2, 6}; Line(11) = {3, 7}; Line(12) = {4, 8};
Line(13) = {2, 9}; Line(14) = {9, 10}; Line(15) = {10, 3};
Line(16) = {6, 11}; Line(17) = {11, 12}; Line(18) = {12, 7};
Line(19) = {9, 11}; Line(20) = {10, 12};
Curve Loop(1) = {1, 2, 3, 4}; Plane Surface(1) = {1};
Curve Loop(2) = {5, 6, 7, 8}; Plane Surface(2) = {2};
Curve Loop(3) = {1, 10, -5, -9}; Plane Surface(3) = {3};
Curve Loop(4) = {3, 12, -7, -11}; Plane Surface(4) = {4};
Curve Loop(5) = {4, 9, -8, -12}; Plane Surface(5) = {5};
Curve Loop(6) = {2, 11, -6, -10}; Plane Surface(6) = {6};
Curve Loop(7) = {13, 14, 15, -2}; Plane Surface(7) = {7};
Curve Loop(8) = {16, 17, 18, -6}; Plane Surface(8) = {8};
Curve Loop(9) = {13, 19, -16, -10}; Plane Surface(9) = {9};
Curve Loop(10) = {15, 11, -18, -20}; Plane Surface(10) = {10};
Curve Loop(11) = {14, 20, -17, -19}; Plane Surface(11) = {11};
Surface Loop(1) = {1, 2, 3, 4, 5, 6}; Volume(1) = {1};
Surface Loop(2) = {7, 8, 9, 10, 11, 6}; Volume(2) = {2};
Point(21) = {0.3, 0.2, 0.5, lc}; Point(22) = {1, 0.2, 0.5, lc};
Point(23) = {1, 0.8, 0.5, lc}; Point(24) = {0.3, 0.8, 0.5, lc};
Point(25) = {1.7, 0.2, 0.5, lc}; Point(26) = {1.7, 0.8, 0.5, lc};
Line(21) = {21, 22}; Line(22) = {22, 23}; Line(23) = {23, 24}; Line(24) = {24, 21};
Line(25) = {22, 25}; Line(26) = {25, 26}; Line(27) = {26, 23};
Curve Loop(12) = {21, 22, 23, 24}; Plane Surface(12) = {12};
Curve Loop(13) = {25, 26, 27, -22}; Plane Surface(13) = {13};
Curve{22} In Surface{6};
Surface{12} In Volume{1};
Surface{13} In Volume{2};
"""

# The same crossing sheet through an OpenCASCADE fragment.
const SHEET2_OCC = """
SetFactory("OpenCASCADE");
Mesh.MeshSizeMax = 0.3;
Box(1) = {0, 0, 0, 1, 1, 1};
Box(2) = {1, 0, 0, 1, 1, 1};
Rectangle(20) = {0.3, 0.2, 0.5, 1.4, 0.6};
BooleanFragments{ Volume{1, 2}; Delete; }{ Surface{20}; Delete; }
"""

function counts(text, dim)
    path = joinpath(mktempdir(), "model.geo")
    write(path, text)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        A.mesh.generate(dim)
        nodes = length(A.mesh.get_nodes()[1])
        per = [length(A.mesh.get_elements(3, v)[2][1]) for (_, v) in A.model.get_entities(3) if dim == 3]
        return nodes, per
    finally
        A.finalize()
    end
end

@testset "Connected Regions meshed together (MeshDelaunayVolume)" begin
    nodes, per = counts(SHEET2, 3)
    if Sys.iswindows() && Sys.ARCH === :x86_64
        # Gmsh: 284 nodes, 478 + 486 tetrahedra (the Regions meshed one at a
        # time give 477 in Volume 1)
        @test (nodes, per) == (284, [478, 486])
    else
        @test abs(nodes - 284) <= 6
        @test length(per) == 2 && abs(per[1] - 478) <= 15 && abs(per[2] - 486) <= 15
    end

    # A fragment piece of a plane face keeps its source face's frame and its
    # parameter bounds move with it: the cut line's end Points, reparametrized
    # by projection onto the interface face, used to land outside it and the
    # 2-D recovery of the cut line failed.
    path = joinpath(mktempdir(), "occ.geo")
    write(path, SHEET2_OCC)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        lo, hi = A.model.get_parametrization_bounds(2, 8)
        @test all(isapprox.(lo, [0.0, -1.0]; atol=1e-12)) && all(isapprox.(hi, [1.0, 0.0]; atol=1e-12))
        # The shared wall intersects the sheet once per solid. Its common
        # section enlarges each solid's box by hypot(1.5e-7, 1.5e-7).
        @test A.option("General.BoundingBoxSize") ≈ 2.449490435603513 atol=1e-14
        @test A.model.get_parametrization_bounds(1, 3) == ([-0.55], [0.050000000000000044])
        @test A.model.get_parametrization_bounds(2, 2) ==
            ([0.0, -0.30000000000000016], [0.7000000000000001, 0.3000000000000002])
        # The second box's x-edges are collinear with the first box's
        # edges. Each keeps the original line and its own parameter range.
        for tag in (20, 22, 23, 25)
            @test A.model.get_parametrization_bounds(1, tag) == ([0.0], [1.0])
            @test A.model.get_value(1, tag, [0.0])[1] == 1.0
        end
        A.mesh.generate(2)
        nodes2 = length(A.mesh.get_nodes()[1])
        if Sys.iswindows() && Sys.ARCH === :x86_64
            @test nodes2 == 389
            @test [length(A.mesh.get_nodes(2, tag)[1]) for tag in 1:13] ==
                [8, 8, 24, 24, 24, 24, 24, 18, 25, 24, 25, 25, 24]
            @test A.mesh.get_nodes(1, 3)[3] == [-0.34999999999999987, -0.1499999999999993]
        else
            @test abs(nodes2 - 389) <= 6
        end
    finally
        A.finalize()
    end

    nodes3, per3 = counts(SHEET2_OCC, 3)
    if Sys.iswindows() && Sys.ARCH === :x86_64
        @test (nodes3, per3) == (426, [706, 719])
    else
        @test abs(nodes3 - 426) <= 6
        @test length(per3) == 2 && abs(per3[1] - 706) <= 15 && abs(per3[2] - 719) <= 15
    end
end

# A box fragmented with a rectangle reaching out of it. OpenCASCADE locates
# the rectangle's plane where BRepLib_FindSurface puts it, keeps the
# rectangle's lines on the pieces of its cut edges, and builds the cut line
# of the box face from the two planes (IntAna_QuadQuadGeo). Plain arithmetic
# on exact inputs: Gmsh 4.15.2's values on any platform.
const RECT_FRAGMENT = """
SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 1, 1, 1};
Rectangle(18) = {-0.2, 0.3, 0.5, 0.3, 0.3, 0};
BooleanFragments{ Volume{1}; Delete; }{ Surface{18}; Delete; }
"""

@testset "Fragment edges on OpenCASCADE's carriers" begin
    path = joinpath(mktempdir(), "rect.geo")
    write(path, RECT_FRAGMENT)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        @test A.option("General.BoundingBoxSize") ≈ 1.8547242166964526 atol=1e-14
        @test A.model.get_value(2, 1, [0.0, 0.0]) == [-0.05000000000000001, 0.45000000000000007, 0.5]
        # a piece of the rectangle's edge x = -0.2 + 0.3 (not 0.1)
        lo, hi = A.model.get_parametrization_bounds(1, 2)
        @test (lo[1], hi[1]) == (0.09999999999999998, 0.3)
        @test A.model.get_value(1, 2, [0.0]) == [0.09999999999999998, 0.6, 0.5]
        # the cut line on the box face x = 0
        lo, hi = A.model.get_parametrization_bounds(1, 3)
        @test (lo[1], hi[1]) == (-0.37499999999999994, -0.07499999999999996)
        @test A.model.get_value(1, 3, [0.0]) == [0.0, 0.22500000000000003, 0.5]
        lo, hi = A.model.get_parametrization_bounds(1, 5)
        @test (lo[1], hi[1]) == (0.0, 0.09999999999999998)
        # The inner piece's right edge must stay on the original line in
        # both the plane chart and world coordinates.
        _, hi = A.model.get_parametrization_bounds(2, 2)
        @test hi[1] == 0.15
        @test A.model.get_value(2, 2, [hi[1], 0.0])[1] == 0.09999999999999998
    finally
        A.finalize()
    end
end

# What a volume pass reads from the whole model is read once for the pass, not
# once per Region (512 cubes: 14.6 GB and 19 s, now 0.9 GB and 2.4 s). The
# sizes at the model's faces (setLcs) are compared with a fold for one Region
# at a time from the faces' cut meshes.
function size_fold(m, t, uids, authority, minimize)
    M = Tessella.Model
    own = Set(abs.(M._model_volume_boundary_surfaces(m, t, "test")))
    union!(own, [e for (d, e) in get(m.embeds, (3, t), NTuple{2,Int}[]) if d == 2])
    rows = Dict(uid => Int32(row) for (row, uid) in enumerate(uids))
    sizes = Dict{Int32,Float64}()
    for s in keys(m.surfaces)
        s in own && continue
        mesh = M._model_mesh_product(authority, 2, s; caller="test", producer_order=true, shared=true)
        tags = mesh.entity_data.external_node_tags
        for face in M._volume_boundary_faces(mesh), (i, j) in ((1, 2), (2, 3), (3, 1))
            x, y = mesh.coords[:, face[i]], mesh.coords[:, face[j]]
            edge = sqrt((x[1] - y[1])^2 + (x[2] - y[2])^2 + (x[3] - y[3])^2)
            for node in (face[i], face[j])
                row = get(rows, tags[node], Int32(0))
                row == 0 && continue
                sizes[row] = haskey(sizes, row) ? (minimize ? min : max)(sizes[row], edge) : edge
            end
        end
    end
    return sizes
end

@testset "A volume pass reads the model once" begin
    M = Tessella.Model
    # a test that calls `mesh_model_volume` itself leaves its pass behind
    delete!(task_local_storage(), :tessella_native_group_fills)
    path = joinpath(mktempdir(), "pass.geo")
    # quadrangles on two faces of Volume 2, a third Region apart from the others
    write(path, SHEET2 * """
    Recombine Surface{7, 11};
    Point(31) = {4, 0, 0, lc}; Point(32) = {5, 0, 0, lc}; Point(33) = {4, 1, 0, lc}; Point(34) = {4, 0, 1, lc};
    Line(31) = {31, 32}; Line(32) = {32, 33}; Line(33) = {33, 31};
    Line(34) = {31, 34}; Line(35) = {32, 34}; Line(36) = {33, 34};
    Curve Loop(31) = {31, 32, 33}; Plane Surface(31) = {31};
    Curve Loop(32) = {31, 35, -34}; Plane Surface(32) = {32};
    Curve Loop(33) = {32, 36, -35}; Plane Surface(33) = {33};
    Curve Loop(34) = {33, 34, -36}; Plane Surface(34) = {34};
    Surface Loop(3) = {31, 32, 33, 34}; Volume(3) = {3};
    """)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        A.mesh.generate(2)
        m = A._with_model(identity)
        authority = m.meshing.mesh_authority
        uids = authority.mesh.entity_data.external_node_tags
        @test any(block.msh == 3 for block in authority.mesh.blocks)
        task_local_storage(:tessella_native_group_fills, nothing) do
            for minimize in (false, true)
                for t in 1:3
                    sizes = M._model_volume_model_face_sizes(m, t, nothing, uids, authority, minimize, "test")
                    @test sizes == size_fold(m, t, uids, authority, minimize)
                    @test !isempty(sizes)
                end
                table = M._model_volume_pass(authority).face_sizes
                @test table === M._model_face_sizes(m, authority, minimize)
            end
            first_group = M._model_hxt_group(m, 1, "test"; _mesh_input=authority)
            @test first_group == [1, 2]
            @test M._model_hxt_group(m, 2, "test"; _mesh_input=authority) === first_group
            @test M._model_hxt_group(m, 3, "test"; _mesh_input=authority) == [3]
            pass = M._model_volume_pass(authority)
            @test pass.regions.bounding == Set([1:11; 31:34])
            @test pass.regions.faces[2] == [6, 7, 8, 9, 10, 11]
        end
        # A transfinite Region is not part of a group, but is in its own.
        A.mesh.set_transfinite_volume(2)
        m = A._with_model(identity)
        @test M._model_hxt_group(m, 1, "test") == [1]
        @test M._model_hxt_group(m, 2, "test") == [1, 2]
        @test get(task_local_storage(), :tessella_native_group_fills, nothing) === nothing
    finally
        A.finalize()
    end
    # nothing of the pass stays with the task
    counts(SHEET2, 3)
    @test get(task_local_storage(), :tessella_native_group_fills, nothing) === nothing
end


# n unit cubes in a row, each sharing a face with the next.
const CUBE_ROW = """
lc = 0.5;
For i In {0:n}
  Point(4*i+1) = {i, 0, 0, lc}; Point(4*i+2) = {i, 1, 0, lc};
  Point(4*i+3) = {i, 1, 1, lc}; Point(4*i+4) = {i, 0, 1, lc};
  For k In {1:4}
    Line(100*i+k) = {4*i+k, 4*i+k%4+1};
  EndFor
  Curve Loop(100*i+1) = {100*i+1, 100*i+2, 100*i+3, 100*i+4}; Plane Surface(100*i+1) = {100*i+1};
EndFor
For i In {1:n}
  For k In {1:4}
    Line(100*i+10+k) = {4*(i-1)+k, 4*i+k};
  EndFor
  For k In {1:4}
    Curve Loop(100*i+10+k) = {100*(i-1)+k, 100*i+10+k%4+1, -(100*i+k), -(100*i+10+k)};
    Plane Surface(100*i+10+k) = {100*i+10+k};
  EndFor
  Surface Loop(i) = {100*(i-1)+1, 100*i+1, 100*i+11:100*i+14}; Volume(i) = {i};
EndFor
"""

@testset "A Region costs the same among 8 and among 64" begin
    bytes = map((8, 64)) do n
        path = joinpath(mktempdir(), "row.geo")
        write(path, "n = $n;\n" * CUBE_ROW)
        runs = map(1:2) do _ # the first run compiles
            A.initialize()
            try
                A.option("General.Terminal", 0)
                A.open(path)
                A.mesh.generate(2)
                used = @allocated A.mesh.generate(3)
                tets = [length(A.mesh.get_elements(3, v)[2][1]) for v in 1:n]
                if Sys.iswindows() && Sys.ARCH === :x86_64
                    # Gmsh: 276 nodes for 8 cubes, 2124 for 64
                    @test length(A.mesh.get_nodes()[1]) == 33n + 12
                    @test all(==(100), tets)
                else
                    @test all(count -> abs(count - 100) <= 10, tets)
                end
                used
            finally
                A.finalize()
            end
        end
        minimum(runs) / n
    end
    # 1.86 and 1.88 MiB per Region; 2.35 and 6.05 MiB when each read the model
    @test bytes[2] < 1.5 * bytes[1]
end

end
