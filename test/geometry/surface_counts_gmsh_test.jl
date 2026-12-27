module SurfaceCountsGmshTests
# Mesh.Algorithm 1 is Gmsh's MeshAdapt (`refineMeshBDS`): split, swap, collapse
# and smooth passes on the mesh of the parameter plane until the edges are
# between 0.7 and 1.4 sizes long. Mesh.Algorithm 8 places its points for right
# triangles along the cross field. The counts are Gmsh 4.15.2's, except where the
# comment gives those of Gmsh's mirrored cross field. Its sine and
# cosine are the system's, so that one cylinder differs between Windows and Linux.
using Test, Tessella, LinearAlgebra
const A = Tessella.API
const occ = A.model.occ
const FULL = 2pi

function session(f, size; options...)
    A.initialize()
    try
        A.option("General.Terminal", 0); A.option("Mesh.Algorithm", 1)
        A.option("Mesh.MeshSizeMax", size)
        for (name, value) in options
            A.option("Mesh.$name", value)
        end
        return f()
    finally
        A.finalize()
    end
end

geo(text) = mktempdir() do directory
    path = joinpath(directory, "model.geo"); write(path, text); A.open(path)
end
square(z) = geo("""
Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={1,1,$z};Point(4)={0,1,0};
Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
Curve Loop(1)={1,2,3,4};$(z == 0 ? "Plane Surface" : "Surface")(1)={1};""")
spline(points...) = occ.add_spline([occ.add_point(p...) for p in points])
revolve(curve, angle) = occ.revolve([(1, curve)], 0, 0, 0, 0, 0, 1, angle)
arc(x, z, r, a, b) = occ.add_circle(x, 0, z, r; angle1 = a, angle2 = b, zAxis = [0, -1, 0], xAxis = [1, 0, 0])

holed() = geo("""SetFactory("OpenCASCADE");
Point(1)={0,0,0};Point(2)={2,0,0};Point(3)={2,1,0};Point(4)={0,1,0};
Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};Circle(5)={1,.5,0,.2};
Curve Loop(1)={1,2,3,4};Curve Loop(2)={5};Plane Surface(1)={1,2};""")

# Numbers of nodes and triangles; checks what holds on every face.
function surface_mesh(build, closed)
    build(); occ.synchronize()
    A.mesh.generate(1)
    tags, xyz, _ = A.mesh.get_nodes()
    lower = Dict(tag => xyz[3i-2:3i] for (i, tag) in enumerate(tags))
    A.mesh.generate(2)
    tags, xyz, _ = A.mesh.get_nodes()
    point = Dict(tag => xyz[3i-2:3i] for (i, tag) in enumerate(tags))
    @test all(point[tag] == p for (tag, p) in lower)
    _, nodes = A.mesh.get_elements_by_type(2)
    cells = collect(eachcol(reshape(nodes, 3, :)))
    uses = Dict{Tuple{UInt64,UInt64},Int}()
    for cell in cells, i in 1:3
        edge = minmax(cell[i], cell[mod1(i + 1, 3)])
        uses[edge] = get(uses, edge, 0) + 1
    end
    @test all(closed ? ==(2) : in(1:2), values(uses))
    @test all(cells) do cell
        a, b, c = (point[tag] for tag in cell)
        norm(cross(b - a, c - a)) > 0
    end
    for (_, face) in A.model.get_entities(2)
        inner, coordinates, parameters = A.mesh.get_nodes(2, face, false, true)
        isempty(inner) && continue
        @test maximum(abs, A.model.get_value(2, face, parameters) .- coordinates) < 1e-9
    end
    return length(tags), length(cells)
end

@testset "counts of Gmsh: $name" for (name, size, options, closed, counts, build) in [
        ("plane", .1, (;), false, (165, 288), () -> square(0)),
        ("ruled", .1, (;), false, (169, 294), () -> square(.4)),
        ("ellipse", .2, (;), false, (118, 201), () -> occ.add_disk(0, 0, 0, 1.3, .7)),
        ("finer at a Point inside", .3, (;), false, (42, 66), () -> geo("""
            Point(1)={0,0,0,.3};Point(2)={1,0,0,.3};Point(3)={1,1,0,.3};Point(4)={0,1,0,.3};
            Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};Curve Loop(1)={1,2,3,4};
            Plane Surface(1)={1};Point(7)={.4,.5,0,.05};Point{7} In Surface{1};""")),
        ("cylinder", .25, (;), true, Sys.iswindows() ? (215, 426) : (213, 422), () -> occ.add_cylinder(0, 0, 0, 0, 0, 1, .5)),
        ("cone", .25, (;), true, (155, 306), () -> occ.add_cone(0, 0, 0, 0, 0, 1, .6, .2)),
        ("cone with apex", .3, (;), true, (131, 258), () -> occ.add_cone(0, 0, 0, 0, 0, .8, .6, 0)),
        ("sphere", .2, (;), true, (289, 574), () -> occ.add_sphere(0, 0, 0, .8)),
        ("sphere, one step", .2, (; RefineSteps = 1), true, (347, 690), () -> occ.add_sphere(0, 0, 0, .8)),
        ("plane, no swaps", .1, (; AllowSwapAngle = 0), false, (149, 256), () -> square(0)),
        ("ruled, swaps to 1 degree", .1, (; AllowSwapAngle = 1), false, (161, 278), () -> square(.4)),
        ("box, no swaps", .3, (; AllowSwapAngle = 0), true, (266, 528), () -> occ.add_box(0, 0, 0, 1, 1, 1)),
        ("torus", .25, (;), true, (361, 722), () -> occ.add_torus(0, 0, 0, 1, .4)),
        ("box", .3, (;), true, (284, 564), () -> occ.add_box(0, 0, 0, 1, 1, 1)),
        ("spline of revolution", .3, (;), false, (173, 306),
            () -> revolve(spline((1, 0, 0), (1.3, 0, .5), (.8, 0, 1.1)), FULL)),
        ("spline turned partly", .3, (;), false, (80, 131),
            () -> revolve(spline((1, 0, 0), (1.3, 0, .5), (.8, 0, 1.1)), 2.2)),
        ("hyperboloid", .3, (;), false, (125, 202),
            () -> revolve(occ.add_line(occ.add_point(1, -.5, 0), occ.add_point(1, .5, 1)), FULL)),
        ("extruded elliptic arc", .3, (;), false, (59, 88),
            () -> occ.extrude([(1, occ.add_ellipse(0, 0, 0, 1.3, .7; angle1 = .4, angle2 = 2.5))], 0, 0, .8)),
        ("part of a torus", .3, (;), false, (82, 127), () -> revolve(arc(2, 0, .5, .4, 2.5), 1.9)),
        ("part of a sphere", .3, (;), false, (103, 176), () -> revolve(arc(0, .3, .9, -1, 1), 1.9)),
        ("sphere cut by a box", .3, (;), true, (225, 446),
            () -> (occ.add_sphere(0, 0, 0, 1); occ.add_box(.2, .3, -2, 4, 4, 4);
                   occ.cut([(3, 1)], [(3, 2)]))),
        ("rectangle, algorithm 8", .1, (; Algorithm = 8), false, (231, 400), () -> occ.add_rectangle(0, 0, 0, 2, 1)),
        ("hole, algorithm 8", .1, (; Algorithm = 8), false, (234, 395), holed),   # (236, 399)
        ("cylinder, algorithm 8", .1, (; Algorithm = 8), true, (795, 1586),   # (793, 1582)
            () -> occ.add_cylinder(0, 0, 0, 0, 0, 2, .5)),
        ("cone, algorithm 8", .3, (; Algorithm = 8), true, (119, 234), () -> occ.add_cone(0, 0, 0, 0, 0, 1, 1, .4)),
        ("torus, algorithm 8", .3, (; Algorithm = 8), true, (189, 378), () -> occ.add_torus(0, 0, 0, 1, .3)),
    ]
    session(size; options...) do
        result = surface_mesh(build, closed)
        # fused multiply-adds decide ties differently on other processors
        Sys.ARCH === :x86_64 ? (@test result == counts) :
            (@test all(abs.(result .- counts) .<= 4 .+ counts .÷ 20))
    end
end

# Its right triangles pair into quadrangles without a triangle left, in any
# position: Gmsh gives the turned rectangle 213 quadrangles and 2 triangles.
@testset "algorithm 8 recombines $name" for (name, counts, build) in [
        ("a rectangle", (231, 200), () -> occ.add_rectangle(0, 0, 0, 2, 1)),
        ("a turned rectangle", (231, 200), () -> geo("""c=Cos(Pi/6);s=Sin(Pi/6);
            Point(1)={0,0,0};Point(2)={2*c,2*s,0};Point(3)={2*c-s,2*s+c,0};Point(4)={-s,c,0};
            Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
            Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};""")),
        ("a box", (602, 600), () -> occ.add_box(0, 0, 0, 1, 1, 1))]
    session(.1; Algorithm = 8, RecombineAll = 1) do
        build(); occ.synchronize(); A.mesh.generate(2)
        @test (length(A.mesh.get_nodes()[1]), length(A.mesh.get_elements_by_type(3)[1])) == counts
        @test isempty(A.mesh.get_elements_by_type(2)[1])
        @test minimum(A.mesh.get_element_qualities(A.mesh.get_elements_by_type(3)[1], "minSICN")) > .99
    end
end

# A closed face coarser than its own girth: two edges between the same nodes run
# along either side of it, and triangles repeat across the seam. Gmsh returns
# such meshes, or never returns; Tessella splits those edges.
@testset "faces coarser than their girth, algorithm $algorithm" for algorithm in (1, 5, 6)
    for (size, volume, build) in [
            (1.0, 2pi^2 * .4 * .15^2, () -> occ.add_torus(0, 0, 0, .4, .15)),
            (.3, nothing, () -> occ.add_torus(0, 0, 0, 1, .05)),
            (1.0, nothing, () -> occ.add_sphere(0, 0, 0, .3)),
            (.3, pi * .1^2, () -> occ.add_cylinder(0, 0, 0, 0, 0, 1, .1)),
            (.05, pi / 3 * .2^2, () -> occ.add_cone(0, 0, 0, 0, 0, 1, .2, 0)),
            (.5, pi / 3 * .2^2, () -> occ.add_cone(0, 0, 0, 0, 0, 1, 0, .2))]
        session(size; MeshSizeMin = size, MeshSizeExtendFromBoundary = 0, Algorithm = algorithm) do
            surface_mesh(build, true)
            # several radii coarse, the straight triangles cross each other;
            # otherwise they cut across the solid but bound a volume
            volume === nothing && return
            A.mesh.generate(3)
            filled = sum(A.mesh.get_element_qualities(only(A.mesh.get_elements(3)[2]), "volume"))
            @test 0 < filled < volume
        end
    end
end

# The first five nodes that Gmsh creates in the unit square. It projects a
# smoothed node iteratively, so positions agree to about 1e-12.
@testset "positions of Gmsh" begin
    session(.1) do
        square(0); A.mesh.generate(2)
        _, xyz, _ = A.mesh.get_nodes(2, 1)
        @test xyz[1:15] ≈ [0.2893905361706618, 0.840444501530364, 0,
            0.20463024340034047, 0.8426998206168165, 0, 0.22757289436208716, 0.771199335204294, 0,
            0.14986999440936855, 0.8021521622030434, 0, 0.8379665044099315, 0.7080796157376115, 0] atol = 1e-9
    end
end

@testset "a recombined plane keeps its embedded Curve" begin
    session(.35; RecombinationAlgorithm = 0) do
        square(0)
        a, b = A.model.geo.add_point(.25, .5, 0), A.model.geo.add_point(.75, .5, 0)
        line = A.model.geo.add_line(a, b); A.model.geo.synchronize()
        A.mesh.set_transfinite_curve(line, 3)
        A.mesh.embed(1, [line], 2, 1); A.mesh.set_recombine(2, 1)
        A.mesh.generate(2)
        kinds, labels, nodes = A.mesh.get_elements(2, 1)
        @test 3 in kinds
        edges = Set{Tuple{UInt64,UInt64}}()
        for (kind, connected) in zip(kinds, nodes), cell in eachcol(reshape(connected, kind == 3 ? 4 : 3, :))
            foreach(i -> push!(edges, minmax(cell[i], cell[mod1(i + 1, length(cell))])), eachindex(cell))
        end
        @test all(e -> minmax(e...) in edges, eachcol(reshape(only(A.mesh.get_elements(1, line)[3]), 2, :)))
        @test sum(A.mesh.get_element_qualities(reduce(vcat, labels), "volume")) ≈ 1
    end
end
# Curve meshes that cross where their Curves do not: the crossing segments are
# halved until they do not, and the Surfaces beside them are meshed again. An
# embedded segment stays although it is not a Delaunay edge. Nodes,
# segments of each Curve and triangles are Gmsh 4.15.2's.
const CRESCENT = """
Point(1)={-1,0,0};Point(2)={0,0.5,0};Point(3)={1,0,0};Point(4)={0,0.45,0};
Spline(1)={1,2,3};Spline(2)={3,4,1};Curve Loop(1)={1,2};Plane Surface(1)={1};
Transfinite Curve{1}=3;Transfinite Curve{2}=6;
"""
const THIN = """
n=9; d=0.004;
For i In {0:n}
  a=Pi*i/n; Point(1+i)={Cos(a),Sin(a),0};
EndFor
For i In {1:n-1}
  a=Pi*i/n; Point(101+i)={(1-d*Sin(a))*Cos(a),(1-d*Sin(a))*Sin(a),0};
EndFor
Spline(1)={1:n+1};Spline(2)={n+1,101+n-1:102:-1,1};Curve Loop(1)={1,2};Plane Surface(1)={1};
Transfinite Curve{1}=13;Transfinite Curve{2}=20;
"""
const SQUARE = """
Point(1)={0,0,0,1};Point(2)={1,0,0,1};Point(3)={1,1,0,1};Point(4)={0,1,0,1};
Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};Curve Loop(1)={1:4};Plane Surface(1)={1};Transfinite Curve{1:4}=2;
Point(5)={0.1,0.5,0,1};Point(6)={0.9,0.5,0,1};Line(5)={5,6};Transfinite Curve{5}=2;
"""
counted() = (length(A.mesh.get_nodes()[1]), [length(only(A.mesh.get_elements(1, c)[2])) for (_, c) in A.model.get_entities(1)],
    length(A.mesh.get_elements_by_type(2)[1]))

@testset "crossing curve meshes: $name" for (name, counts, text) in [
        ("crescent", (13, [4, 7], 9), CRESCENT),
        ("OpenCASCADE crescent", (13, [4, 7], 9), "SetFactory(\"OpenCASCADE\");\n" * CRESCENT),
        ("many crossings", (93, [28, 49], 75), THIN),
        ("a meshed neighbour", (23, [4, 7, 1, 4, 2], 26), """
            Point(5)={1,1,0,.5};Point(6)={-1,1,0,.5};Line(3)={3,5};Line(4)={5,6};Line(5)={6,1};
            Curve Loop(2)={1,2};Curve Loop(3)={1,3,4,5};Plane Surface(1)={3};Plane Surface(2)={2};""" |>
            rest -> replace(CRESCENT, "Curve Loop(1)={1,2};Plane Surface(1)={1};" => rest)),
        ("embedded arc", (16, [2, 2, 1, 1, 4], 22), """
            Point(1)={0,0,0,1};Point(2)={1,0,0,1};Point(3)={0,1,0,1};Point(4)={-1,0,0,1};Point(5)={0,-1,0,1};
            Circle(1)={2,1,3};Circle(2)={3,1,4};Circle(3)={4,1,5};Circle(4)={5,1,2};Curve Loop(1)={1:4};Plane Surface(1)={1};Transfinite Curve{1:4}=2;
            Point(6)={0.6,0.6,0,1};Point(7)={-0.6,0.6,0,1};Circle(5)={6,1,7};Curve{5} In Surface{1};Transfinite Curve{5}=4;"""),
        ("embedded line, not Delaunay", (8, ones(Int, 5), 10),
            SQUARE * "Point(7)={0.5,0.45,0,1};Point(8)={0.5,0.55,0,1};Curve{5} In Surface{1};Point{7,8} In Surface{1};")]
    for steps in ((2,), (1, 2)), threads in (1, 2)
        session(1e22; Algorithm = 6) do
            geo(text); A.option("General.NumThreads", threads); foreach(A.mesh.generate, steps)
            @test counted() == counts
        end
    end
end

@testset "crossing curve meshes that others copy, and Curves that cross" begin
    # Gmsh loses the copies of the halved Curves. Both ends must stay alike.
    session(1e22; Algorithm = 6) do
        geo(CRESCENT * "Extrude{0,0,1}{Surface{1};Layers{2};}"); A.mesh.generate(3)
        @test counted()[2][1:4] == [4, 7, 4, 7]
        tetrahedra = only(A.mesh.get_elements(3)[2])
        @test sum(A.mesh.get_element_qualities(tetrahedra, "volume")) > 0
        @test minimum(A.mesh.get_element_qualities(tetrahedra, "volume")) > 0
    end
    session(1e22; Algorithm = 6) do
        geo(replace(CRESCENT, "Transfinite" => """
            Point(11)={-1,0,2};Point(12)={0,0.5,2};Point(13)={1,0,2};Point(14)={0,0.45,2};Spline(11)={11,12,13};Spline(12)={11,14,13};
            Curve Loop(11)={11,-12};Plane Surface(11)={11};Periodic Surface{11}={1} Translate{0,0,2};
            Transfinite"""; count = 1)); A.mesh.generate(2)
        @test counted() == (26, [4, 7, 4, 7], 18)
        _, slaves, masters, _ = A.mesh.get_periodic_nodes(2, 11)
        at(tag) = A.mesh.get_node(tag)[1]
        @test length(slaves) == 11 && all(isapprox(at(s), at(m) + [0, 0, 2]; atol = 1e-7) for (s, m) in zip(slaves, masters))
        # Like Gmsh, the nodes are listed along the halved Curve.
        @test issorted(A.mesh.get_nodes(1, 2)[3]) && issorted(A.mesh.get_nodes(1, 2)[1])
    end
    for (text, curves) in (("Point(1)={0,0,0};Point(2)={1,1,0};Point(3)={1,0,0};Point(4)={0,1,0};" *
            "Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};Curve Loop(1)={1:4};Plane Surface(1)={1};", "1, 3"),
            (SQUARE * "Point(7)={0.4,0.1,0,1};Point(8)={0.6,0.9,0,1};Line(6)={7,8};Transfinite Curve{6}=2;Curve{5,6} In Surface{1};", "5, 6"))
        session(1; Algorithm = 6) do
            geo(text)
            @test_throws "Curves $curves of Surface[1] cross each other" A.mesh.generate(2)
        end
    end
end

# Sizes from the curvature at the tip of a cone, where it has no bound. Gmsh 4.15.2 leaves
# cells of 1e-9 with algorithm 1, or runs without end, and fails with 5 and 6. A cone cut
# off just below its tip has Gmsh's triangles.
@testset "sizes from curvature at the tip of a cone, algorithm $algorithm" for algorithm in (1, 5, 6, 8)
    for (radius, height, top, cells) in ((0.65, 0.75, 0.0, nothing), (0.54, 1.21, 0.0, nothing), (0.65, 0.75, 0.003, 1003))
        session(0.26; Algorithm = algorithm, MeshSizeFromCurvature = 8) do
            occ.add_cone(0, 0, 0, 0, 0, height, radius, top); occ.synchronize(); A.mesh.generate(3)
            tetrahedra = only(A.mesh.get_elements(3)[2])
            @test sum(A.mesh.get_element_qualities(tetrahedra, "volume")) ≈ π * height * (radius^2 + radius * top + top^2) / 3 rtol = 0.025
            @test minimum(A.mesh.get_element_qualities(tetrahedra, "gamma")) > 0.1
            count = length(only(A.mesh.get_elements(2, 1)[2]))
            @test algorithm == 1 && cells !== nothing ? count == cells : 500 < count < 3000
        end
    end
end

# A quadrangle with three corners on the base circle forced its pyramid
# below the cap. Recover the whole shell and keep the other quadrangles.
@testset "pyramids along the rim of a frustum" begin
    session(.36; Algorithm=2, Algorithm3D=1, RecombineAll=1, HighOrderOptimize=4) do
        occ.add_cone(0, 0, 0, 0, 0, 1.01, .78, .14)
        occ.synchronize()
        A.mesh.generate(3)
        types, tags, _ = A.mesh.get_elements(3)
        @test sort(types) == [4, 7]
        cells = reduce(vcat, tags)
        @test minimum(A.mesh.get_element_qualities(cells, "minSICN")) > 0
        volume = sum(A.mesh.get_element_qualities(cells, "volume"))
        @test isapprox(volume, pi * 1.01 * (.78^2 + .78 * .14 + .14^2) / 3; rtol=.03)
    end
end

# Halving the whole boundary three times produced 8977 quads and nearly
# 60000 tetrahedra. Curving the rim then folded cells between pyramids.
@testset "recombined quadratic cone, radii $a and $b" for (a,b) in ((.57,0.),(0.,.57))
    session(.27; Algorithm=2, Algorithm3D=1, RecombineAll=1, ElementOrder=2) do
        occ.add_cone(0, 0, 0, 0, 0, 1.01, a, b)
        occ.synchronize()
        A.mesh.generate(3)
        types, tags, _ = A.mesh.get_elements(3)
        @test sort(types) == [11, 14]
        cells = reduce(vcat, tags)
        @test length(cells) < 5000
        @test minimum(A.mesh.get_element_qualities(cells, "minSICN")) > 0
        volume = sum(A.mesh.get_element_qualities(cells, "volume"))
        @test isapprox(volume, pi * 1.01 * .57^2 / 3; rtol=.02)
    end
end

# A long, narrow cone used to produce over 100,000 triangles and then
# fail to fill. Exercise both directions of the generator. Its eight-sided
# rim limits the volume accuracy at this resolution.
@testset "graded seam of a slender cone" for (bottom, top) in ((0.2, 0.0), (0.0, 0.2))
    session(0.26; MeshSizeFromCurvature = 8) do
        occ.add_cone(0, 0, 0, 0, 0, 3, bottom, top)
        occ.synchronize()
        A.mesh.generate(3)
        @test length(only(A.mesh.get_elements(2, 1)[2])) < 6000
        volumes = A.mesh.get_element_qualities(only(A.mesh.get_elements(3)[2]), "volume")
        @test all(>(0), volumes)
        @test sum(volumes) ≈ π * 0.2^2 rtol = 0.05
    end
end

# MeshAdapt gives up on a periodic face with triangles turned against its
# normal; Gmsh then halves its whole boundary: 26 segments on the cone.
@testset "a boundary halved for turned triangles" begin
    for (build, size, segments, nodes) in ((() -> occ.add_cone(0, 0, 0, 0, 0, 1, .5, 0), 1e22, 52, 468),
            (() -> occ.add_torus(0, 0, 0, 1, .1), .3, 62, 340))
        session(size; Algorithm = 6, MeshSizeMin = size > 1 ? 0 : size) do
            build(); occ.synchronize(); A.mesh.generate(2)
            @test length(A.mesh.get_elements_by_type(1)[1]) == segments
            @test abs(length(A.mesh.get_nodes()[1]) - nodes) <= nodes ÷ 50
        end
    end
end

end
