module TransfiniteVolumeGmshCornersTest

using Test
using Tessella

# Unpinned transfinite Volume corners follow upstream
# `findTransfiniteCorners(GRegion*)`: the first bounding face's GEdgeLoop
# order (first curve with sign +1) fixes the (i,j,k) tab and hence the
# six-tetrahedron split. The source loop {3,4,1,2} starts at Point 3, not at
# the smallest Point tag. Expected tetrahedra are Gmsh 4.15.2's, as indices
# 9z+3y+x on the 3x3x3 lattice of node coordinates {0,0.5,1}.
const _GMSH_TETS = Set([
    (0,1,3,12),(0,1,10,12),(0,9,10,12),(1,2,4,13),(1,2,11,13),(1,3,4,13),
    (1,3,12,13),(1,10,11,13),(1,10,12,13),(2,4,5,14),(2,4,13,14),(2,11,13,14),
    (3,4,6,15),(3,4,13,15),(3,12,13,15),(4,5,7,16),(4,5,14,16),(4,6,7,16),
    (4,6,15,16),(4,13,14,16),(4,13,15,16),(5,7,8,17),(5,7,16,17),(5,14,16,17),
    (9,10,12,21),(9,10,19,21),(9,18,19,21),(10,11,13,22),(10,11,20,22),
    (10,12,13,22),(10,12,21,22),(10,19,20,22),(10,19,21,22),(11,13,14,23),
    (11,13,22,23),(11,20,22,23),(12,13,15,24),(12,13,22,24),(12,21,22,24),
    (13,14,16,25),(13,14,23,25),(13,15,16,25),(13,15,24,25),(13,22,23,25),
    (13,22,24,25),(14,16,17,26),(14,16,25,26),(14,23,25,26)])

# A first face whose GEdgeLoop runs clockwise seen from inside gives Gmsh a
# left-handed (i,j,k) tab; the kernel runs on the right-handed relabelling
# with the `CREATE_SIM` templates mirrored. Gmsh 4.15.2's tetrahedra.
const _GMSH_LEFT_HANDED_TETS = Set([
    (0,1,3,9),(1,2,4,10),(1,3,4,9),(1,4,9,10),(2,4,5,10),(2,5,10,11),
    (3,4,6,12),(3,4,9,12),(4,5,7,13),(4,5,10,13),(4,6,7,12),(4,7,12,13),
    (4,9,10,12),(4,10,12,13),(5,7,8,13),(5,8,13,14),(5,10,11,13),(5,11,13,14),
    (6,7,12,15),(7,8,13,16),(7,12,13,15),(7,13,15,16),(8,13,14,16),(8,14,16,17),
    (9,10,12,18),(10,11,13,19),(10,12,13,18),(10,13,18,19),(11,13,14,19),
    (11,14,19,20),(12,13,15,21),(12,13,18,21),(13,14,16,22),(13,14,19,22),
    (13,15,16,21),(13,16,21,22),(13,18,19,21),(13,19,21,22),(14,16,17,22),
    (14,17,22,23),(14,19,20,22),(14,20,22,23),(15,16,21,24),(16,17,22,25),
    (16,21,22,24),(16,22,24,25),(17,22,23,25),(17,23,25,26)])

const _RIGHT_HANDED_GEO = """
    Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={1,1,0}; Point(4)={0,1,0};
    Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
    Curve Loop(1)={3,4,1,2}; Plane Surface(1)={1};
    Extrude {0,0,1} { Surface{1}; }
    Transfinite Curve{:} = 3;
    Transfinite Surface{:};
    Transfinite Volume{1};
    """

const _LEFT_HANDED_GEO = """
    Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={1,1,0}; Point(4)={0,1,0};
    Point(5)={0,0,1}; Point(6)={1,0,1}; Point(7)={1,1,1}; Point(8)={0,1,1};
    Line(1)={1,2}; Line(2)={3,2}; Line(3)={3,4}; Line(4)={4,1};
    Line(5)={5,6}; Line(6)={6,7}; Line(7)={8,7}; Line(8)={8,5};
    Line(9)={1,5}; Line(10)={2,6}; Line(11)={3,7}; Line(12)={4,8};
    Curve Loop(1)={4,1,-2,3}; Plane Surface(1)={1};
    Curve Loop(2)={5,6,-7,8}; Plane Surface(2)={2};
    Curve Loop(3)={1,10,-5,-9}; Plane Surface(3)={3};
    Curve Loop(4)={-2,11,-6,-10}; Plane Surface(4)={4};
    Curve Loop(5)={3,12,7,-11}; Plane Surface(5)={5};
    Curve Loop(6)={4,9,-8,-12}; Plane Surface(6)={6};
    Surface Loop(1)={3,1,2,4,5,6}; Volume(1)={1};
    Transfinite Curve{:} = 3;
    Transfinite Surface{:};
    Transfinite Volume{1};
    """

function lattice_tets(source)
    A = Tessella.API
    path = joinpath(mktempdir(), "tv.geo")
    write(path, source)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        A.mesh.generate(3)
        tags, xyz, _ = A.mesh.get_nodes()
        lattice = Dict(t => round(Int, 2xyz[3i-2]) + 3round(Int, 2xyz[3i-1]) +
                            9round(Int, 2xyz[3i]) for (i, t) in enumerate(tags))
        types, _, nodes = A.mesh.get_elements(3)
        types == [4] || return nothing
        return Set(Tuple(sort([lattice[n] for n in nodes[1][q:q+3]]))
                   for q in 1:4:length(nodes[1]))
    finally
        A.finalize()
    end
end

@testset "transfinite Volume default corners follow Gmsh" begin
    @test lattice_tets(_RIGHT_HANDED_GEO) == _GMSH_TETS
    @test lattice_tets(_LEFT_HANDED_GEO) == _GMSH_LEFT_HANDED_TETS
end

# An explicit corner list sets the tab in its own handedness and Gmsh makes
# the elements positive afterwards: the left-handed list {1,4,3,2,5,8,7,6}
# was rejected ("corners must use the positive canonical Gmsh order").
# Gmsh 4.15.2's tetrahedra for the left- and right-handed lists.
const _GMSH_EXPLICIT_LEFT_TETS = Set([
    (0,1,3,9),(1,2,4,10),(1,3,4,12),(1,3,9,12),(1,4,10,12),(1,9,10,12),
    (2,4,5,13),(2,4,10,13),(2,5,11,13),(2,10,11,13),(3,4,6,12),(4,5,7,13),
    (4,6,7,15),(4,6,12,15),(4,7,13,15),(4,10,12,13),(4,12,13,15),(5,7,8,16),
    (5,7,13,16),(5,8,14,16),(5,11,13,14),(5,13,14,16),(7,13,15,16),(8,14,16,17),
    (9,10,12,18),(10,11,13,19),(10,12,13,21),(10,12,18,21),(10,13,19,21),
    (10,18,19,21),(11,13,14,22),(11,13,19,22),(11,14,20,22),(11,19,20,22),
    (12,13,15,21),(13,14,16,22),(13,15,16,24),(13,15,21,24),(13,16,22,24),
    (13,19,21,22),(13,21,22,24),(14,16,17,25),(14,16,22,25),(14,17,23,25),
    (14,20,22,23),(14,22,23,25),(16,22,24,25),(17,23,25,26)])
const _GMSH_EXPLICIT_RIGHT_TETS = Set([
    (0,1,3,9),(1,2,4,10),(1,3,4,10),(1,3,9,10),(2,4,5,11),(2,4,10,11),
    (3,4,6,12),(3,4,10,12),(3,9,10,12),(4,5,7,13),(4,5,11,13),(4,6,7,13),
    (4,6,12,13),(4,10,11,13),(4,10,12,13),(5,7,8,14),(5,7,13,14),(5,11,13,14),
    (6,7,13,15),(6,12,13,15),(7,8,14,16),(7,13,14,16),(7,13,15,16),(8,14,16,17),
    (9,10,12,18),(10,11,13,19),(10,12,13,19),(10,12,18,19),(11,13,14,20),
    (11,13,19,20),(12,13,15,21),(12,13,19,21),(12,18,19,21),(13,14,16,22),
    (13,14,20,22),(13,15,16,22),(13,15,21,22),(13,19,20,22),(13,19,21,22),
    (14,16,17,23),(14,16,22,23),(14,20,22,23),(15,16,22,24),(15,21,22,24),
    (16,17,23,25),(16,22,23,25),(16,22,24,25),(17,23,25,26)])

@testset "explicit transfinite Volume corners of either handedness" begin
    box(corners) = """
        Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={1,1,0}; Point(4)={0,1,0};
        Point(5)={0,0,1}; Point(6)={1,0,1}; Point(7)={1,1,1}; Point(8)={0,1,1};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
        Line(9)={1,5}; Line(10)={2,6}; Line(11)={3,7}; Line(12)={4,8};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Curve Loop(2)={5,6,7,8}; Plane Surface(2)={2};
        Curve Loop(3)={1,10,-5,-9}; Plane Surface(3)={3};
        Curve Loop(4)={2,11,-6,-10}; Plane Surface(4)={4};
        Curve Loop(5)={3,12,-7,-11}; Plane Surface(5)={5};
        Curve Loop(6)={4,9,-8,-12}; Plane Surface(6)={6};
        Surface Loop(1)={1,2,3,4,5,6}; Volume(1)={1};
        Transfinite Curve{:} = 3;
        Transfinite Surface{:};
        Transfinite Volume{1} = {$corners};
        """
    @test lattice_tets(box("1,4,3,2,5,8,7,6")) == _GMSH_EXPLICIT_LEFT_TETS
    @test lattice_tets(box("1,2,3,4,5,6,7,8")) == _GMSH_EXPLICIT_RIGHT_TETS
end

# Cells of `generate(dim)` as integer lattice keys round.(scale .* xyz).
function lattice_cells(source, dim, scale)
    A = Tessella.API
    path = joinpath(mktempdir(), "lattice.geo")
    write(path, source)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        A.mesh.generate(dim)
        tags, xyz, _ = A.mesh.get_nodes()
        key = Dict(t => ntuple(a -> round(Int, scale[a] * xyz[3i-3+a]), 3)
                   for (i, t) in enumerate(tags))
        types, _, nodes = A.mesh.get_elements(dim)
        width = dim == 3 ? 4 : 3
        return length(tags), Set(Tuple(sort([key[n] for n in only(nodes)[q:q+width-1]]))
                                 for q in 1:width:length(only(nodes)))
    finally
        A.finalize()
    end
end

# The default collapsed (`Mesh.TransfiniteTri = 0`) triangle put its apex at
# the start of the signed loop: `{-1,2,3}` collapsed Point 2. Gmsh's
# `findTransfiniteCorners` chains the loop through `GEdgeLoop` — first Curve
# in its storage direction — so the apex is Point 1, as for the compact
# algorithm. The prism below (both triangular loops restarted with a
# negative first Curve) threw "Incompatible surface 2 in transfinite volume
# 1". Expected cells are Gmsh 4.15.2's, as keys 9xyz (triangle) and
# (4x,4y,2z) (prism).
const _GMSH_COLLAPSED_TRIANGLES = Set([
    ((0,0,0),(0,3,0),(1,2,0)),((0,0,0),(1,2,0),(2,1,0)),((0,0,0),(2,1,0),(3,0,0)),
    ((0,3,0),(0,6,0),(2,4,0)),((0,3,0),(1,2,0),(2,4,0)),((0,6,0),(0,9,0),(3,6,0)),
    ((0,6,0),(2,4,0),(3,6,0)),((1,2,0),(2,1,0),(4,2,0)),((1,2,0),(2,4,0),(4,2,0)),
    ((2,1,0),(3,0,0),(6,0,0)),((2,1,0),(4,2,0),(6,0,0)),((2,4,0),(3,6,0),(6,3,0)),
    ((2,4,0),(4,2,0),(6,3,0)),((4,2,0),(6,0,0),(9,0,0)),((4,2,0),(6,3,0),(9,0,0))])
const _GMSH_COLLAPSED_PRISM_TETS = Set([
    ((0,0,0),(0,0,1),(0,2,1),(1,2,0)),((0,0,0),(0,0,1),(1,2,0),(2,0,0)),
    ((0,0,0),(0,2,0),(0,2,1),(1,2,0)),((0,0,1),(0,0,2),(0,2,2),(1,2,1)),
    ((0,0,1),(0,0,2),(1,2,1),(2,0,1)),((0,0,1),(0,2,1),(0,2,2),(1,2,1)),
    ((0,0,1),(0,2,1),(1,2,0),(1,2,1)),((0,0,1),(1,2,0),(1,2,1),(2,0,0)),
    ((0,0,1),(1,2,1),(2,0,0),(2,0,1)),((0,0,2),(0,2,2),(1,2,1),(1,2,2)),
    ((0,0,2),(1,2,1),(1,2,2),(2,0,1)),((0,0,2),(1,2,2),(2,0,1),(2,0,2)),
    ((0,2,0),(0,2,1),(0,4,1),(1,2,0)),((0,2,0),(0,4,0),(0,4,1),(1,2,0)),
    ((0,2,1),(0,2,2),(0,4,2),(1,2,1)),((0,2,1),(0,4,1),(0,4,2),(1,2,1)),
    ((0,2,1),(0,4,1),(1,2,0),(1,2,1)),((0,2,2),(0,4,2),(1,2,1),(1,2,2)),
    ((0,4,0),(0,4,1),(1,2,0),(2,2,0)),((0,4,1),(0,4,2),(1,2,1),(2,2,1)),
    ((0,4,1),(1,2,0),(1,2,1),(2,2,0)),((0,4,1),(1,2,1),(2,2,0),(2,2,1)),
    ((0,4,2),(1,2,1),(1,2,2),(2,2,1)),((0,4,2),(1,2,2),(2,2,1),(2,2,2)),
    ((1,2,0),(1,2,1),(2,0,0),(2,2,0)),((1,2,1),(1,2,2),(2,0,1),(2,2,1)),
    ((1,2,1),(2,0,0),(2,0,1),(2,2,0)),((1,2,1),(2,0,1),(2,2,0),(2,2,1)),
    ((1,2,2),(2,0,1),(2,0,2),(2,2,1)),((1,2,2),(2,0,2),(2,2,1),(2,2,2)),
    ((2,0,0),(2,0,1),(2,2,0),(4,0,0)),((2,0,1),(2,0,2),(2,2,1),(4,0,1)),
    ((2,0,1),(2,2,0),(2,2,1),(4,0,0)),((2,0,1),(2,2,1),(4,0,0),(4,0,1)),
    ((2,0,2),(2,2,1),(2,2,2),(4,0,1)),((2,0,2),(2,2,2),(4,0,1),(4,0,2))])

@testset "collapsed transfinite triangles take the GEdgeLoop apex" begin
    triangle = """
        Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={0,1,0};
        Line(1)={1,2}; Line(2)={1,3}; Line(3)={3,2};
        Curve Loop(1)={-1,2,3}; Plane Surface(1)={1};
        Transfinite Curve{:}=4;
        Transfinite Surface{1};
        """
    @test lattice_cells(triangle, 2, (9, 9, 9)) == (13, _GMSH_COLLAPSED_TRIANGLES)
    prism = """
        Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={0,1,0};
        Point(4)={0,0,1}; Point(5)={1,0,1}; Point(6)={0,1,1};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,1};
        Line(4)={1,4}; Line(5)={2,5}; Line(6)={3,6};
        Line(7)={4,5}; Line(8)={5,6}; Line(9)={6,4};
        Curve Loop(1)={-3,-2,-1}; Curve Loop(2)={9,7,8};
        Curve Loop(3)={1,5,-7,-4}; Curve Loop(4)={2,6,-8,-5};
        Curve Loop(5)={3,4,-9,-6};
        Surface(1)={1}; Surface(2)={2};
        Surface(3)={3}; Surface(4)={4}; Surface(5)={5};
        Surface Loop(1)={1,2,3,4,5};
        Volume(1)={1};
        Transfinite Curve{:}=3;
        Transfinite Surface{:};
        Transfinite Volume{1};
        """
    @test lattice_cells(prism, 3, (4, 4, 2)) == (21, _GMSH_COLLAPSED_PRISM_TETS)
end

# A five-face prism whose first triangular face chains clockwise seen from
# above has a left-handed upstream (s0,s1,s2,s4) frame: Gmsh builds its tab
# on that frame and makes the elements positive afterwards. Tessella
# relabelled the frame right-handed (s1 and s2 exchanged), which is a
# different split — it gave the mirrored prism's tetrahedra — and the
# compact (`Mesh.TransfiniteTri = 1`) variant threw "interpolation produced
# a zero-volume tetrahedron"; an explicit left-handed corner list was
# rejected. Expected cells are Gmsh 4.15.2's, as keys (4x,4y,2z).
const _GMSH_LEFT_PRISM_TETS = Set([
    ((0,0,0),(0,0,1),(0,2,0),(1,1,0)),((0,0,0),(0,0,1),(1,1,0),(2,0,0)),
    ((0,0,1),(0,0,2),(0,2,1),(1,1,1)),((0,0,1),(0,0,2),(1,1,1),(2,0,1)),
    ((0,0,1),(0,2,0),(0,2,1),(1,1,0)),((0,0,1),(0,2,1),(1,1,0),(1,1,1)),
    ((0,0,1),(1,1,0),(1,1,1),(2,0,0)),((0,0,1),(1,1,1),(2,0,0),(2,0,1)),
    ((0,0,2),(0,2,1),(0,2,2),(1,1,1)),((0,0,2),(0,2,2),(1,1,1),(1,1,2)),
    ((0,0,2),(1,1,1),(1,1,2),(2,0,1)),((0,0,2),(1,1,2),(2,0,1),(2,0,2)),
    ((0,2,0),(0,2,1),(0,4,0),(1,1,0)),((0,2,1),(0,2,2),(0,4,1),(1,1,1)),
    ((0,2,1),(0,4,0),(0,4,1),(1,1,0)),((0,2,1),(0,4,1),(1,1,0),(1,1,1)),
    ((0,2,2),(0,4,1),(0,4,2),(1,1,1)),((0,2,2),(0,4,2),(1,1,1),(1,1,2)),
    ((0,4,0),(0,4,1),(1,1,0),(2,2,0)),((0,4,1),(0,4,2),(1,1,1),(2,2,1)),
    ((0,4,1),(1,1,0),(1,1,1),(2,2,0)),((0,4,1),(1,1,1),(2,2,0),(2,2,1)),
    ((0,4,2),(1,1,1),(1,1,2),(2,2,1)),((0,4,2),(1,1,2),(2,2,1),(2,2,2)),
    ((1,1,0),(1,1,1),(2,0,0),(2,2,0)),((1,1,1),(1,1,2),(2,0,1),(2,2,1)),
    ((1,1,1),(2,0,0),(2,0,1),(2,2,1)),((1,1,1),(2,0,0),(2,2,0),(2,2,1)),
    ((1,1,2),(2,0,1),(2,0,2),(2,2,2)),((1,1,2),(2,0,1),(2,2,1),(2,2,2)),
    ((2,0,0),(2,0,1),(2,2,1),(4,0,0)),((2,0,0),(2,2,0),(2,2,1),(4,0,0)),
    ((2,0,1),(2,0,2),(2,2,2),(4,0,1)),((2,0,1),(2,2,1),(2,2,2),(4,0,1)),
    ((2,0,1),(2,2,1),(4,0,0),(4,0,1)),((2,0,2),(2,2,2),(4,0,1),(4,0,2))])
const _GMSH_LEFT_COMPACT_PRISM_TETS = Set([
    ((0,0,0),(0,0,1),(0,2,0),(2,0,0)),((0,0,1),(0,0,2),(0,2,1),(2,0,1)),
    ((0,0,1),(0,2,0),(0,2,1),(2,0,0)),((0,0,1),(0,2,1),(2,0,0),(2,0,1)),
    ((0,0,2),(0,2,1),(0,2,2),(2,0,1)),((0,0,2),(0,2,2),(2,0,1),(2,0,2)),
    ((0,2,0),(0,2,1),(0,4,0),(2,2,0)),((0,2,0),(0,2,1),(2,0,0),(2,2,0)),
    ((0,2,1),(0,2,2),(0,4,1),(2,2,1)),((0,2,1),(0,2,2),(2,0,1),(2,2,1)),
    ((0,2,1),(0,4,0),(0,4,1),(2,2,0)),((0,2,1),(0,4,1),(2,2,0),(2,2,1)),
    ((0,2,1),(2,0,0),(2,0,1),(2,2,0)),((0,2,1),(2,0,1),(2,2,0),(2,2,1)),
    ((0,2,2),(0,4,1),(0,4,2),(2,2,1)),((0,2,2),(0,4,2),(2,2,1),(2,2,2)),
    ((0,2,2),(2,0,1),(2,0,2),(2,2,1)),((0,2,2),(2,0,2),(2,2,1),(2,2,2)),
    ((2,0,0),(2,0,1),(2,2,0),(4,0,0)),((2,0,1),(2,0,2),(2,2,1),(4,0,1)),
    ((2,0,1),(2,2,0),(2,2,1),(4,0,0)),((2,0,1),(2,2,1),(4,0,0),(4,0,1)),
    ((2,0,2),(2,2,1),(2,2,2),(4,0,1)),((2,0,2),(2,2,2),(4,0,1),(4,0,2))])

@testset "left-handed transfinite prism frames keep their own tab" begin
    prism(header, volume) = """
        $header
        Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={0,1,0};
        Point(4)={0,0,1}; Point(5)={1,0,1}; Point(6)={0,1,1};
        Line(1)={1,3}; Line(2)={3,2}; Line(3)={2,1};
        Line(4)={4,6}; Line(5)={6,5}; Line(6)={5,4};
        Line(7)={1,4}; Line(8)={2,5}; Line(9)={3,6};
        Curve Loop(1)={1,2,3}; Plane Surface(1)={1};
        Curve Loop(2)={4,5,6}; Plane Surface(2)={2};
        Curve Loop(3)={1,9,-4,-7}; Plane Surface(3)={3};
        Curve Loop(4)={-3,8,6,-7}; Plane Surface(4)={4};
        Curve Loop(5)={2,8,-5,-9}; Plane Surface(5)={5};
        Surface Loop(1)={1,3,4,5,2}; Volume(1)={1};
        Transfinite Curve{:} = 3;
        Transfinite Surface{:};
        $volume
        """
    @test lattice_cells(prism("", "Transfinite Volume{1};"), 3, (4, 4, 2)) ==
          (21, _GMSH_LEFT_PRISM_TETS)
    @test lattice_cells(prism("", "Transfinite Volume{1} = {1,3,2,4,6,5};"), 3, (4, 4, 2)) ==
          (21, _GMSH_LEFT_PRISM_TETS)
    @test lattice_cells(prism("Mesh.TransfiniteTri=1;", "Transfinite Volume{1};"), 3, (4, 4, 2)) ==
          (19, _GMSH_LEFT_COMPACT_PRISM_TETS)
end

# Gmsh stores Reverse and Smoothing attributes on Curves and Surfaces only
# (`setReverseMesh`, `setSmoothing`) and leaves every volume element
# positive. `geo.mesh.set_reverse(3,…)` was stored and emitted all 48
# tetrahedra of this transfinite cube inverted; Gmsh 4.15.2 gives 48
# positive tetrahedra, the same with or without both calls.
@testset "Volume Reverse and Smoothing attributes are Gmsh no-ops" begin
    A = Tessella.API
    function tetrahedra(attributes::Bool)
        path = joinpath(mktempdir(), "cube.geo")
        write(path, """
            Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={1,1,0}; Point(4)={0,1,0};
            Point(5)={0,0,1}; Point(6)={1,0,1}; Point(7)={1,1,1}; Point(8)={0,1,1};
            Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
            Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
            Line(9)={1,5}; Line(10)={2,6}; Line(11)={3,7}; Line(12)={4,8};
            Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
            Curve Loop(2)={5,6,7,8}; Plane Surface(2)={2};
            Curve Loop(3)={1,10,-5,-9}; Plane Surface(3)={3};
            Curve Loop(4)={2,11,-6,-10}; Plane Surface(4)={4};
            Curve Loop(5)={3,12,-7,-11}; Plane Surface(5)={5};
            Curve Loop(6)={4,9,-8,-12}; Plane Surface(6)={6};
            Surface Loop(1)={1,2,3,4,5,6}; Volume(1)={1};
            Transfinite Curve{:} = 3;
            Transfinite Surface{:};
            Transfinite Volume{1} = {1,2,3,4,5,6,7,8};
            """)
        A.initialize()
        try
            A.option("General.Terminal", 0)
            A.open(path)
            if attributes
                A.model.geo.mesh.set_reverse(3, 1, true)
                A.model.geo.mesh.set_smoothing(3, 1, 3)
                A.model.geo.synchronize()
            end
            A.mesh.generate(3)
            tags, xyz, _ = A.mesh.get_nodes()
            position = Dict(tag => (xyz[3i-2], xyz[3i-1], xyz[3i]) for (i, tag) in enumerate(tags))
            _, _, nodes = A.mesh.get_elements(3, 1)
            cells = reshape(only(nodes), 4, :)
            volumes = map(eachcol(cells)) do cell
                a, b, c, d = (position[node] for node in cell)
                u = b .- a; v = c .- a; w = d .- a
                u[1]*(v[2]*w[3]-v[3]*w[2]) - u[2]*(v[1]*w[3]-v[3]*w[1]) + u[3]*(v[1]*w[2]-v[2]*w[1])
            end
            return cells, volumes
        finally
            A.finalize()
        end
    end
    plain, plain_volumes = tetrahedra(false)
    attributed, attributed_volumes = tetrahedra(true)
    @test size(plain, 2) == 48 && all(>(0), plain_volumes)
    @test attributed == plain && all(>(0), attributed_volumes)
end

# Faces of an OpenCASCADE box: the grid of each begins at the start of its first curve.
# The nodes are those of Gmsh 4.15.2.
@testset "grids of recombined OpenCASCADE faces" begin
    gmsh = Tessella.gmsh
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal",0)
        mesh = gmsh.model.mesh
        gmsh.model.occ.addBox(0,0,0,1,1,1);gmsh.model.occ.synchronize()
        foreach(i->mesh.setTransfiniteCurve(i,3),1:12)
        foreach(i->(mesh.setTransfiniteSurface(i);mesh.setRecombine(2,i)),1:6)
        mesh.setTransfiniteVolume(1);mesh.generate(3)
        first_nodes(dim,tag) = only(mesh.getElements(dim,tag)[3])
        @test [first_nodes(2,i)[1:4] for i in 1:6] ==
            [[2,9,21,12],[6,16,22,13],[2,17,23,9],[4,11,24,19],[2,12,25,17],[1,18,26,10]]
        @test first_nodes(3,1)[1:16] == [21,9,2,12,27,23,17,25,27,23,17,25,22,13,6,16]
    finally
        gmsh.finalize()
    end
end

# Three sides on a sphere and on a cone. The pole is the second corner, where the
# parameters of the sides differ. Sums over the nodes inside, from Gmsh 4.15.2.
@testset "triangular grids on curved OpenCASCADE faces" begin
    gmsh = Tessella.gmsh
    octant(occ) = occ.addSphere(0,0,0,1,1,0,pi/2,pi/2)
    cone(occ) = occ.addCone(0,0,0,0,0,1,1,0,1,1.3)
    @testset "$shape, recombined $quads, compact $compact" for (shape,quads,compact,uv,xyz,cells) in (
            (octant,false,0,[7.068583,3.534292],[5.571562,5.295494,3.335601],(28,0)),
            (octant,true,0,[7.068583,3.534292],[5.571562,5.295494,3.335601],(4,12)),
            (octant,false,1,[3.141593,1.570796],[1.277433,2.160116,1.472474],(16,0)),
            (octant,true,1,[3.141593,1.570796],[1.277433,2.160116,1.472474],(4,6)),
            (cone,false,0,[5.85,3.181981],[5.330962,3.751796,2.25],(28,0)),
            (cone,true,1,[2.6,1.414214],[1.298523,1.488517,1.0],(4,6)))
        gmsh.initialize()
        try
            gmsh.option.setNumber("General.Terminal",0);gmsh.option.setNumber("Mesh.TransfiniteTri",compact)
            mesh = gmsh.model.mesh
            shape(gmsh.model.occ);gmsh.model.occ.synchronize()
            foreach(c->mesh.setTransfiniteCurve(c[2],5),gmsh.model.getEntities(1))
            mesh.setTransfiniteSurface(1,"Left",[3,1,2]);quads && mesh.setRecombine(2,1)
            mesh.generate(2)
            _,places,parameters = mesh.getNodes(2,1)
            @test vec(sum(reshape(parameters,2,:);dims=2)) ≈ uv rtol=1e-6
            @test vec(sum(reshape(places,3,:);dims=2)) ≈ xyz rtol=1e-6
            @test (length(mesh.getElementsByType(2,1)[1]),length(mesh.getElementsByType(3,1)[1])) == cells
        finally
            gmsh.finalize()
        end
    end
end

end
