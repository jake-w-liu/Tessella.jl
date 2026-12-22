# The entity lists of Physical groups and MeshSize take every list expression:
# wildcards, bounding boxes, boundaries, PointsOf, groups and arithmetic.
# Answers of Gmsh 4.15.2.
module GeoEntityListTests
using Test, Tessella
const A = Tessella.API

function opened(action, source)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        mktempdir() do directory
            path = joinpath(directory, "lists.geo")
            write(path, source)
            A.open(path)
        end
        return action()
    finally
        A.finalize()
    end
end
group(dim) = Int.(A.model.get_entities_for_physical_group(dim, 1))
sized() = [t for (_, t) in A.model.get_entities(0) if A.mesh.get_sizes([(0, t)]) == [0.3]]

# A prism over the triangle 1, 2, 3; its top has the Points 4, 5 and 9.
const PRISM = """
    Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={0,1,0};Line(1)={1,2};Line(2)={2,3};Line(3)={3,1};
    Curve Loop(1)={1,2,3};Plane Surface(1)={1};a[]=Extrude{0,0,1}{Surface{1};};
    """
const BOX = "SetFactory(\"OpenCASCADE\");Box(1)={0,0,0,1,1,1};"
const LOW = "In BoundingBox{-1,-1,-1,2,2,.5}"

@testset "Physical $kind(1)=$list" for (kind, list, expected) in (
    ("Point", "Point{:}", [1, 2, 3, 4, 5, 9]), ("Point", "{Point{:}}", [1, 2, 3, 4, 5, 9]),
    ("Curve", "Curve{:}", [1, 2, 3, 5, 6, 7, 9, 10, 14]), ("Curve", "Line{:}", [1, 2, 3, 5, 6, 7, 9, 10, 14]),
    ("Surface", "Surface{:}", [1, 11, 15, 19, 20]), ("Surface", "{1,Surface{:}}", [1, 11, 15, 19, 20]),
    ("Surface", "Surface $LOW", [1]), ("Surface", "{Surface $LOW}", [1]),
    ("Volume", "Volume{:}", [1]), ("Volume", "a[1]", [1]),
    ("Point", "PointsOf{Volume{1};}", [1, 2, 3, 4, 5, 9]), ("Point", "Boundary{Curve{1:3};}", [1, 2, 3]),
    ("Curve", "Boundary{Surface{:};}", [1, 2, 3, 5, 6, 7, 9, 10, 14]), ("Curve", "Boundary{Surface{-1};}", [1, 2, 3]),
    ("Curve", "-Boundary{Surface{1};}", [1, 2, 3]), ("Curve", "OrientedBoundary{Surface{1};}", [1, 2, 3]),
    ("Curve", "{Boundary{Surface{1};},7}", [1, 2, 3, 7]),
    ("Surface", "CombinedBoundary{Volume{1};}", [1, 11, 15, 19, 20]), ("Surface", "Unique(Abs(Boundary{Volume{:};}))", [1, 11, 15, 19, 20]),
    # The tags are used as they are, whatever dimension they came from.
    ("Curve", "Boundary{Volume{1};}", [1]), ("Curve", "PointsOf{Surface{1};}", [1, 2, 3]))
    dim = Dict("Point" => 0, "Curve" => 1, "Surface" => 2, "Volume" => 3)[kind]
    @test opened(() -> group(dim), PRISM * "Physical $kind(1)=$list;") == expected
end

@testset "Physical groups from groups" begin
    @test opened(() -> group(1), PRISM * "Physical Curve(1)=Curve{:};Physical Curve(1)-=Boundary{Surface{1};};") == [5, 6, 7, 9, 10, 14]
    @test opened(() -> group(2), PRISM * "Physical Surface(3)={1};Physical Surface(1)=Physical Surface{3};") == [1]
    for list in ("CombinedBoundary{Curve{1,1};}", "Boundary{}", "Boundary{Point{1};}", "PointsOf{Physical Surface{4};}")
        @test isempty(opened(A.model.get_physical_groups, PRISM * "Physical Point(1)=$list;"))
    end
end

@testset "MeshSize{$list}" for (list, expected) in (
    (":", [1, 2, 3, 4, 5, 9]), ("Point{:}", [1, 2, 3, 4, 5, 9]), ("Point $LOW", [1, 2, 3]), ("-1", [1]), ("77", []), ("", []),
    ("PointsOf{}", []), ("PointsOf{Surface{1};}", [1, 2, 3]), ("PointsOf{Surface{:};}", [1, 2, 3, 4, 5, 9]), ("1,PointsOf{Curve{2};}", [1, 2, 3]),
    ("Boundary{Curve{1};}", [1, 2]), ("Abs(Boundary{Curve{1};})", [1, 2]), ("CombinedBoundary{Curve{1,2};}", [1, 3]), ("Boundary{Surface{1};}", [1, 2, 3]))
    @test opened(sized, PRISM * "MeshSize{$list}=.3;") == expected
    @test opened(sized, PRISM * "Characteristic Length{$list}=.3;") == expected
end

@testset "OpenCASCADE shapes" begin
    for (shape, points, faces) in (("Box(1)={0,0,0,1,1,1};", 8, 6), ("Cylinder(1)={0,0,0,0,0,1,.5};", 2, 3))
        source = "SetFactory(\"OpenCASCADE\");$(shape)MeshSize{PointsOf{Volume{1};}}=.3;Physical Surface(1)=CombinedBoundary{Volume{1};};"
        @test opened(() -> (sized(), group(2)), source) == (1:points, 1:faces)
    end
    # Closest gives all its candidates, the nearest first.
    @test opened(() -> (sized(), group(2)), BOX * "MeshSize{Closest{.5,.5,.5}{Point{1:8};}}=.3;Physical Surface(1)=Closest{0,0,0}{Surface{:};};") == (1:8, 1:6)
end

@testset "refused: $source" for (source, message) in (
    ("Physical Curve(1)=Boundary{Surface{99};};", "Unknown model face with tag 99"),
    ("MeshSize{PointsOf{Surface{99};}}=.3;", "Unknown model face with tag 99"),
    ("Physical Curve(1)=Boundary{Surface{1}};", "syntax error (})"), ("MeshSize{PointsOf{Surface{1}}}=.3;", "syntax error (})"),
    ("MeshSize{PointsOf{Curve Loop{1};}}=.3;", "syntax error"), ("MeshSize{PointsOf{Surface{};}}=.3;", "empty"),
    ("Physical Surface(1)=Surface{1,11};", "syntax error"), ("Physical Curve(1)={:};", "syntax error (:)"),
    ("Physical Surface(1)=Closest{0,0,0}{Surface{1};};", "only available with OpenCASCADE geometry kernel"),
    # 2^21 copies of one Surface bound more Curves than a list may hold.
    ("s[]={1};For i In {1:21}\n s[]+=s[];\nEndFor\nPhysical Curve(1)=Boundary{Surface{s[]};};", "expands beyond"))
    @test_throws message opened(() -> nothing, PRISM * source)
end
end
