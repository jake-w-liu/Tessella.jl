# `model.occ.fuse/cut/intersect/fragment`: result tags, image maps, options and
# errors, on boxes and rectangles. Results are Gmsh 4.15.2's, measures closed
# forms. Curved operands, curves and points as operands, and the numbering of
# the pieces' boundaries have files of their own.
using TOML
const A = Tessella.API
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
counts() = [length(A.model.get_entities(d)) for d in 0:3]
mass(d, t) = occ.get_mass(d, t)
masses(d) = Float64[mass(e...) for e in occ.get_entities(d)]
center(d, t) = collect(occ.get_center_of_mass(d, t))
box(d, t) = collect(occ.get_bounding_box(d, t))
volumes(tags) = [(3, t) for t in tags]
function unchanged(message, call)
    before = deepcopy(A._with_model(m -> m.occ_kernel))
    @test_throws message call()
    @test A._with_model(m -> m.occ_kernel) == before
end

const UNIT, CORNER, FAR = (0, 0, 0, 1, 1, 1), (0.5, 0.5, 0.5, 1, 1, 1), (5, 0, 0, 1, 1, 1)
const HALF, SLAB = (0.5, 0, 0, 1, 1, 1), (0.4, -0.5, -0.5, 0.2, 2, 2)
# (name, operation, boxes, number of objects, options, out, images, masses of
# all volumes in tag order). A result keeps its operand's tag when it is that
# operand's only image; new tags follow the largest one left after the operands
# are removed.
const SOLIDS = (("overlap", :fuse, (UNIT, CORNER), 1, (;), [1], [[1], []], [1.875]),
    ("overlap", :cut, (UNIT, CORNER), 1, (;), [1], [[1], []], [0.875]),
    ("overlap", :intersect, (UNIT, CORNER), 1, (;), [1], [[1], [1]], [0.125]),
    ("overlap", :fragment, (UNIT, CORNER), 1, (;), [1, 2, 3], [[1, 2], [2, 3]], [0.875, 0.125, 0.875]),
    ("apart", :fuse, (UNIT, FAR), 1, (;), [1, 2], [[1], [2]], [1, 1]),
    ("apart", :intersect, (UNIT, FAR), 1, (;), [], [[], []], Float64[]),
    ("one tool apart", :fragment, (UNIT, HALF, FAR), 2, (;), [4, 5, 6, 3], [[4, 5], [5, 6], [3]], [1, 0.5, 0.5, 0.5]),
    # Gmsh lists what has the tool's tag now as its image
    ("two pieces", :cut, (UNIT, SLAB), 1, (;), [1, 2], [[1, 2], [2]], [0.4, 0.4]),
    ("two pieces, one tag", :cut, (UNIT, SLAB), 1, (; tag=77), [77], [[77], []], [0.4]),   # the rest is dropped
    ("tag", :cut, (UNIT, CORNER), 1, (; tag=42), [42], [[42], []], [0.875]),
    ("operands kept", :cut, (UNIT, CORNER), 1, (; removeObject=false, removeTool=false), [3], [[3], [2]], [1, 1, 0.875]),
    ("tool inside", :cut, ((0, 0, 0, 2, 2, 2), (0.6, 0.6, 0.6, 0.8, 0.8, 0.8)), 1, (;), [1], [[1], []], [8 - 0.512]),
    ("tool on the overlap", :fragment, ((0.5, 0.5, 0.5, 0.5, 0.5, 0.5), UNIT, CORNER), 2, (;), [1, 2, 3], [[1], [2, 1], [1, 3]], [0.125, 0.875, 0.875]),
    # the second box uses edges of the first one, which run the other way
    ("a common face", :fragment, ((-1, -1, -1, 2, 2, 2), (1, -1, -1, 2, 2, 2)), 1, (;), [1, 2], [[1], [2]], [8, 8]))
@testset "$op: $name" for (name, op, boxes, n, options, out, images, m) in SOLIDS
    fresh()
    tags = volumes([occ.add_box(b...) for b in boxes])
    if name == "two pieces, one tag"        # an error, after which the first piece is there
        @test_throws "Cannot bind multiple volumes to single tag 77" occ.cut(tags[1:1], tags[2:2]; options...)
        @test occ.get_entities(3) == volumes(out)
        A.clear(); A.option("General.AbortOnError", 0); foreach(b -> occ.add_box(b...), boxes)
    end
    result = getproperty(occ, op)(tags[1:n], tags[n+1:end]; options...)
    @test result == (volumes(out), volumes.(images))
    @test masses(3) ≈ m rtol = 1e-12
    name == "operands kept" || @test issetequal(occ.get_entities(3), result[1])
    # the results are closed solids with contiguous faces, edges and points
    occ.synchronize()
    @test all(isempty(A.model.get_boundary(A.model.get_boundary([v], false, true), true, true)) for v in result[1])
end

@testset "a small solid can add or lose volume below the large solid's tolerance" begin
    for (op,x,expected) in ((:fuse,2.,[1.e-9,1.]),
                            (:fuse,0.9995,[1.0 + 5.e-10]),
                            (:intersect,2.,Float64[]),
                            (:intersect,0.9995,[5.e-10]))
        fresh()
        large=occ.add_box(UNIT...)
        small=occ.add_box(x,0.3,0.4,0.001,0.001,0.001)
        out,_=getproperty(occ,op)([(3,large)],[(3,small)])
        occ.synchronize()
        actual=sort([mass(e...) for e in out])
        @test length(actual)==length(expected)
        @test all(isapprox(a,b;rtol=1e-12) for (a,b) in zip(actual,expected))
        @test all(isempty(A.model.get_boundary(A.model.get_boundary([v],false,true),true,true)) for v in out)
    end
end

@testset "a result is an ordinary shape" begin
    fresh()
    occ.fuse([(3, occ.add_box(UNIT...))], [(3, occ.add_box(CORNER...))])
    @test box(3, 1) ≈ [0, 0, 0, 1.5, 1.5, 1.5]
    @test center(3, 1) ≈ [0.75, 0.75, 0.75] rtol = 1e-12
    @test occ.get_closest_entities(2, 0.5, 0.5, [(3, 1)], 1)[1:2] == ([(3, 1)], [0.5])
    @test occ.get_distance(3, 1, 0, occ.add_point(3, 3, 3))[1] ≈ sqrt(6.75) rtol = 1e-10
    copy = only(occ.copy([(3, 1)])); occ.translate([copy], 10, 0, 0)
    @test box(copy...)[[1, 4]] ≈ [10, 11.5]
    @test mass(copy...) ≈ 1.875 rtol = 1e-12
    occ.remove([copy], true); occ.synchronize()
    A.mesh.generate(3)
    @test sum(A.mesh.get_element_qualities(A.mesh.get_elements(3)[2][1], "volume")) ≈ 1.875 rtol = 1e-12
    # the counts and tags of a cut
    fresh()
    occ.cut([(3, occ.add_box(UNIT...; tag=5))], [(3, occ.add_box(SLAB...; tag=9))])
    @test occ.get_entities(3) == volumes(1:2)
    fresh()
    occ.cut([(3, occ.add_box(UNIT...))], [(3, occ.add_box(CORNER...))]); occ.synchronize()
    @test counts() == [14, 21, 9, 1]
    @test all(last.(occ.get_entities(d)) == 1:n for (d, n) in ((0, 14), (1, 21), (2, 9)))
end

@testset "fused images of two boxes: $(case["name"])" for case in
        TOML.parsefile(joinpath(@__DIR__, "..", "fixtures", "native_occ_fuse_images.toml"))["cases"]
    fresh()
    occ.add_box(UNIT...); occ.add_box(case["box"]...)
    out, images = occ.fuse([(3, 1)], [(3, 2)]; tag=case["tag"], removeObject=case["remove_object"], removeTool=case["remove_tool"])
    tuples(rows) = [Tuple(r) for r in rows]
    @test out == tuples(case["out"]) && images == tuples.(case["images"])
    occ.synchronize()
    @test issubset(Iterators.flatten(images), A.model.get_entities(3))
end

@testset "repeated fragments" begin
    fresh()
    occ.remove_all_duplicates()                        # nothing to do
    occ.add_box(UNIT...); occ.remove_all_duplicates()
    @test masses(3) ≈ [1] rtol = 1e-12
    occ.add_box(0.4, 0, 0, 1, 1, 1); occ.remove_all_duplicates()
    @test masses(3) ≈ [0.4, 0.6, 0.4] rtol = 1e-12
    @test occ.fragment(volumes(1:3), []) == (volumes(1:3), [[(3, t)] for t in 1:3])
    @test masses(3) ≈ [0.4, 0.6, 0.4] rtol = 1e-12
    @test box(3, 1)[[1, 4]] ≈ [0, 0.4] atol = 1e-6
    @test box(3, 3)[4] ≈ 1.4
    # a coincident pair becomes one volume
    occ.add_box(5, 5, 5, 1, 1, 1); occ.add_box(5, 5, 5, 1, 1, 1)
    @test occ.fragment(volumes(1:5), []) == (volumes(1:4), [[(3, t)] for t in (1, 2, 3, 4, 4)])
    occ.remove_all_duplicates()
    @test masses(3) ≈ [0.4, 0.6, 0.4, 1] rtol = 1e-12
    fresh(); occ.add_rectangle(5, 5, 5, 1, 1; tag=7); occ.remove_all_duplicates()
    @test occ.get_entities(2) == [(2, 7)]
end

@testset "retained solid, complement, and a surrounding shell" begin
    fresh()
    occ.add_box(-1, -1, -1, 2, 2, 2)
    occ.rotate(volumes(1:1), 0, 0, 0, 1, 0, 0, pi / 10)
    occ.add_box(-2, -2, -2, 4, 4, 4)
    occ.cut(volumes(2:2), volumes(1:1); removeTool=false)
    occ.add_box(-3, -3, -3, 6, 6, 6)
    occ.add_box(-2, -2, -2, 4, 4, 4)
    occ.cut(volumes(3:3), volumes(4:4))
    # The inner pair already share their wall. The other pair starts
    # with distinct coincident walls. Both interfaces must be preserved.
    occ.remove_all_duplicates()
    @test masses(3) ≈ [8, 56, 152] rtol=1e-12
    @test occ.fragment(volumes(1:3), []) == (volumes(1:3), [[(3, t)] for t in 1:3])
    occ.synchronize()
    @test counts() == [24, 36, 18, 3]
    signed(t) = last.(A.model.get_boundary([(3, t)], false, true))
    @test all(f -> -f in signed(2), signed(1))
    @test length(intersect(signed(2), -signed(3))) == 6
    @test length(A.model.get_boundary(volumes(1:3))) == 6
end

@testset "errors" begin
    fresh()
    occ.add_box(UNIT...); occ.add_box(CORNER...); p = occ.add_point(0, 0, 0)
    occ.add_rectangle(-0.5, -0.5, 0.5, 3, 3; tag=20)
    @test occ.fuse([], [(3, 1)]) == ([], [])
    for (message, call) in (("Unknown OpenCASCADE entity of dimension 3 with tag 99", () -> occ.fuse([(3, 99)], [(3, 1)])),
            ("Union failed - BOPAlgo_AlertBOPNotAllowed", () -> occ.fuse([(0, p)], [(3, 1)])),
            ("Union failed - BOPAlgo_AlertTooFewArguments", () -> occ.fuse([(3, 1), (3, 2)], [])),
            ("Difference failed - BOPAlgo_AlertTooFewArguments", () -> occ.cut([(3, 1)], [])),
            ("tag must be an integer", () -> occ.fuse([(3, 1)], [(3, 2)]; tag=1.5)),
            ("removeObject must be true or false", () -> occ.fuse([(3, 1)], [(3, 2)]; removeObject="yes")),
            ("Difference failed - BOPAlgo_AlertBOPNotAllowed", () -> occ.cut([(3, 1)], [(2, 20)])),
            ("Union failed - BOPAlgo_AlertBOPNotAllowed", () -> occ.fuse([(3, 1)], [(2, 20)])))
        unchanged(message, call)
    end
    occ.add_box(FAR...; tag=42)
    unchanged("already exists", () -> occ.fuse([(3, 1)], [(3, 2)]; tag=42))
end

# `open` and `merge` throw the first error of a script and leave the session as
# it was (upstream's General.AbortOnError = 2); a script may set 0 to go on.
@testset "a Boolean that fails in a script" begin
    script = """
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; Delete; }{ Volume{7}; Delete; }
        Box(2) = {2,0,0, 1,1,1};
        """
    path = joinpath(mktempdir(), "script.geo"); write(path, script)
    fresh()
    models = A.model.list()
    @test_throws ArgumentError A.open(path)
    @test A.model.list() == models && isempty(A.model.get_entities(3))
    @test_throws ArgumentError A.merge(path)
    @test isempty(A.model.get_entities(3))
    write(path, "General.AbortOnError = 0;\n" * script)
    A.open(path)
    @test A.model.get_entities(3) == volumes(1:2)
end

const WIDE = (-0.5, -0.5, 0.5, 3, 3)
B(t...) = [(3, x) for x in t]
S(t...) = [(2, x) for x in t]
# (name, operation, objects, rectangles 7…, out, images, volumes, area of
# surface 7, embedded surfaces of volume 1). Gmsh lists a sheet once for each
# solid it bounds and once more as an operand.
const SHEETS = (("a wall", :fragment, [(3, 1)], ((0, 0, 0.5, 1, 1),), [B(1, 2); S(7, 7, 7)], [B(1, 2), S(7)], [0.5, 0.5], 1, []),
    ("two walls", :fragment, [(3, 1)], ((0, 0, 0.3, 1, 1), (0, 0, 0.7, 1, 1)), [B(1, 2, 3); S(7, 8, 7, 8, 7, 8)], [B(1, 2, 3), S(7), S(8)], [0.3, 0.4, 0.3], 1, []),
    ("inside", :fragment, [(3, 1)], ((0.25, 0.25, 0.5, 0.5, 0.5),), [B(1); S(7:13..., 7)], [B(1), S(7)], [1], 0.25, S(7)),
    # its middle is the box's top face, Surface 6
    ("on the top face", :fragment, [(3, 1)], ((-0.5, -0.5, 1, 2, 2),), [B(1); S(7)], [B(1), S(7, 6)], [1], 3, []),
    ("sheet minus box", :cut, [(2, 7)], (WIDE,), S(7), [S(7), []], Float64[], 8, nothing),
    ("box and sheet", :intersect, [(3, 1)], (WIDE,), S(7), [[], S(7)], Float64[], 1, nothing))
@testset "a box and sheets: $name" for (name, op, objects, rectangles, out, images, m, area, embedded) in SHEETS
    fresh()
    occ.add_box(UNIT...)
    sheets = [(2, occ.add_rectangle(r...)) for r in rectangles]
    tools = objects == [(3, 1)] ? sheets : [(3, 1)]
    @test getproperty(occ, op)(objects, tools) == (out, images)
    occ.synchronize()
    @test masses(3) ≈ m rtol = 1e-12
    @test mass(2, 7) ≈ area rtol = 1e-12
    @test box(2, 7)[3] ≈ box(2, 7)[6]
    embedded === nothing || @test A.mesh.get_embedded(3, 1) == embedded
    name == "inside" && @test counts() == [12, 16, 7, 1]
    name == "two walls" && @test box(3, 2)[[3, 6]] ≈ [0.3, 0.7]
end

@testset "two rectangles with a common edge: $op" for (op, out, images, areas) in
        ((:fragment, S(1, 2), [S(1), S(2)], [1, 1]), (:fuse, S(1), [S(1), S(1)], [2]), (:cut, S(1), [S(1), []], [1]))
    fresh()
    occ.add_rectangle(0, 0, 0, 1, 1); occ.add_rectangle(1, 0, 0, 1, 1)
    @test getproperty(occ, op)([(2, 1)], [(2, 2)]) == (out, images)
    @test masses(2) ≈ areas rtol = 1e-12
end

# Boxes that touch at a corner, along an edge or half an edge share it.
@testset "boxes touching at $at" for (at, n) in (((1, 1, 1), [15, 24, 12, 2]), ((1, 1, 0), [14, 23, 12, 2]), ((1, 0.5, 0), [16, 26, 13, 2]))
    fresh()
    occ.add_box(UNIT...); occ.add_box(at..., 1, 1, 1)
    @test occ.fragment(B(1), B(2)) == (B(1, 2), [B(1), B(2)])
    occ.synchronize()
    @test counts() == n
    @test masses(3) ≈ [1, 1] rtol = 1e-12
    @test count(e -> A.model.get_value(e..., Float64[]) == [1, 1, 1], A.model.get_entities(0)) == 1
    if at == (1, 1, 1)
        A.option("Mesh.MeshSizeMax", 0.5); A.mesh.generate(3)
        _, xyz, _ = A.mesh.get_nodes()
        @test count(==([1, 1, 1]), eachcol(reshape(xyz, 3, :))) == 1
        for v in 1:2
            @test sum(A.mesh.get_element_qualities(A.mesh.get_elements(3, v)[2][1], "volume")) ≈ 1 rtol = 1e-12
        end
    end
end
