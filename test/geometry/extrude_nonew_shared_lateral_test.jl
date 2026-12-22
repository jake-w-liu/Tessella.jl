# Neighbouring extrusions with QuadTriNoNewVerts share the Surface between them.
# Both Regions must arrive on the same facets of it, from opposite sides, and
# the mesh of all Regions must close. Counts and walls are Gmsh 4.15.2's over 20
# fresh runs: QuadToTri orders vertices by address, so one input can give several.
module SharedLateralTests
using Test, Tessella
using Tessella.Elements: MixedMesh, ElementBlock, msh_dimension
using Tessella.MeshTypes: Mesh, nnodes, validate
using Tessella.Model: mesh_model_volume, mesh_model_surface, model_to_mixed,
    _extrude_volume_pass, _extrude_quadtri_regions, _extrude_cell_signed_volume
const M = Tessella.Model

# ------------------------------------------------------------------ geometry
# Two rectangles [0,x1] and [x1,x2] by [0,y], sharing Curve 2.
const LEFT_QUADS = "Transfinite Curve{:}=2;Transfinite Surface{:};Recombine Surface{1};"
const STRUCTURED = LEFT_QUADS * "Recombine Surface{:};"
function pair(; x=(1, 2), y=1, lc=1, loops=("1,2,3,4", "5,6,7,-2"), line2="2,3", mesh=STRUCTURED, bulge=(0, 0))
    curve(tag, a, b, x, z) = z == 0 ? "Line($tag)={$a,$b};" : "Point($(tag+20))={$x,0,$z,$lc};BSpline($tag)={$a,$(tag+20),$b};"
    kind(z) = z == 0 ? "Plane" : "Ruled"
    return """
        Point(1)={0,0,0,$lc};Point(2)={$(x[1]),0,0,$lc};Point(3)={$(x[1]),$y,0,$lc};Point(4)={0,$y,0,$lc};
        Point(5)={$(x[2]),0,0,$lc};Point(6)={$(x[2]),$y,0,$lc};
        $(curve(1, 1, 2, 0.5, bulge[1]))Line(2)={$line2};Line(3)={3,4};Line(4)={4,1};
        $(curve(5, 2, 5, 2.5, bulge[2]))Line(6)={5,6};Line(7)={6,3};
        Curve Loop(1)={$(loops[1])};$(kind(bulge[1])) Surface(1)={1};
        Curve Loop(2)={$(loops[2])};$(kind(bulge[2])) Surface(2)={2};
        $mesh
        """
end
# Unit squares at the given lower left corners; equal edges become one Curve.
function squares(corners...)
    text = "";points = Dict{NTuple{2,Int},Int}();curves = Dict{NTuple{2,Int},Int}()
    for (k, (a, b)) in enumerate(corners)
        ring = map(((a, b), (a + 1, b), (a + 1, b + 1), (a, b + 1))) do p
            get!(points, p) do
                text *= "Point($(length(points)+1))={$(p[1]),$(p[2]),0,1};"
                length(points) + 1
            end
        end
        loop = map(1:4) do i
            from, to = ring[i], ring[mod1(i + 1, 4)]
            haskey(curves, (to, from)) && return -curves[(to, from)]
            curves[(from, to)] = length(curves) + 1
            text *= "Line($(length(curves)))={$from,$to};"
            length(curves)
        end
        text *= "Curve Loop($k)={$(join(loop, ","))};Plane Surface($k)={$k};\n"
    end
    return text * STRUCTURED
end
const NN = "Layers{2};Recombine;QuadTriNoNewVerts"
const PLAIN = "Layers{2}"                       # prisms cut into tetrahedra
const WHOLE = "Layers{2};Recombine"
# s1[], s2[], ... : one sweep per Surface.
sweeps(records...) = join("s$k[]=Extrude{0,0,1}{Surface{$k};$r;};\n" for (k, r) in enumerate(records))
function run(source; mesh_dim=3)
    mktempdir() do directory
        path = joinpath(directory, "shared.geo")
        write(path, source)
        return execute_geo(path; mesh_dim)
    end
end
common(execution, k...) = intersect((Int.(execution.lists["s$i"])[3:end] for i in k)...)

# -------------------------------------------------------------------- facets
blocks(m::Mesh) = [ElementBlock(1, m.segs), ElementBlock(2, m.tris), ElementBlock(4, m.tets)]
blocks(m::MixedMesh) = [b for b in m.blocks if b isa ElementBlock]
key(points) = Tuple(sort!(collect(points)))
cells(mesh, dim) = [[Tuple(mesh.coords[:, n]) for n in cell] for b in blocks(mesh) if msh_dimension(b.msh) == dim for cell in eachcol(b.nodes)]
faces(mesh) = Set(key(c) for c in cells(mesh, 2))
const OUTWARD = Dict(
    4 => ((1, 3, 2), (1, 2, 4), (2, 3, 4), (3, 1, 4)),
    5 => ((1, 4, 3, 2), (5, 6, 7, 8), (1, 2, 6, 5), (2, 3, 7, 6), (3, 4, 8, 7), (4, 1, 5, 8)),
    6 => ((1, 3, 2), (4, 5, 6), (1, 2, 5, 4), (2, 3, 6, 5), (3, 1, 4, 6)),
    7 => ((1, 4, 3, 2), (1, 2, 5), (2, 3, 5), (3, 4, 5), (4, 1, 5)))
# Every facet of the volume cells with the outward cycles in which it occurs.
function cycles(mesh)
    found = Dict{Tuple,Vector{Vector{NTuple{3,Float64}}}}()
    for b in blocks(mesh), cell in eachcol(b.nodes), face in get(OUTWARD, Int(b.msh), ())
        cycle = [Tuple(mesh.coords[:, cell[i]]) for i in face]
        push!(get!(Vector, found, key(cycle)), cycle)
    end
    return found
end
opposite(a, b) = any(circshift(reverse(a), k) == b for k in eachindex(a))
counts(mesh) = Dict(Int(b.msh) => n for b in blocks(mesh) if msh_dimension(b.msh) > 0 for n in (sum(size(c.nodes, 2) for c in blocks(mesh) if c.msh == b.msh),) if n > 0)
positive(mesh) = all(_extrude_cell_signed_volume(mesh.coords, b.nodes, c, b.msh) > 0
    for b in blocks(mesh) if msh_dimension(b.msh) == 3 for c in axes(b.nodes, 2))

# The wall in the plane x cut as `code` says, per segment along y and then per
# layer: whole (q), on the diagonal from low y and low z (a), or on the other (b).
function coded(wall, code)
    x = first(first(wall))[1]
    ys, zs = (sort!(unique(p[d] for f in wall for p in f)) for d in (2, 3))
    length(code) == (length(ys) - 1) * (length(zs) - 1) || return nothing
    expected = Set{Tuple}()
    for (k, (l, j)) in enumerate(Iterators.product(1:length(zs)-1, 1:length(ys)-1))
        A0, B0, A1, B1 = ((x, ys[j+s], zs[l+t]) for (s, t) in ((0, 0), (1, 0), (0, 1), (1, 1)))
        split = code[k] == 'q' ? ((A0, B0, A1, B1),) : code[k] == 'a' ? ((A0, B0, B1), (A0, B1, A1)) : ((A0, B0, A1), (B0, B1, A1))
        union!(expected, key.(split))
    end
    return expected
end

same(a::Mesh, b::Mesh) = all(getfield(a, f) == getfield(b, f) for f in (:coords, :segs, :tris, :tets, :seg_tag, :tri_tag, :tet_tag))
same(a::MixedMesh, b::MixedMesh) = a.coords == b.coords && length(a.blocks) == length(b.blocks) &&
    all((x.msh, x.nodes, x.tags) == (y.msh, y.nodes, y.tags) for (x, y) in zip(a.blocks, b.blocks))
same(a, b) = false

# The contract of every shared Surface, for walls => owning Regions.
function check(execution, walls)
    model, mesh = execution.model, execution.mesh
    @test validate(mesh).ok && positive(mesh)
    @test allunique(eachcol(mesh.coords))
    pass = _extrude_volume_pass(model, "test")
    regions = Dict(k => cycles(part) for (k, part) in pairs(pass.parts))
    shared = Set{Tuple}()
    for (s, owners) in walls
        @test sort(_extrude_quadtri_regions(model, s, "test")) == collect(owners)
        # Meshed once, the same alone as with its Regions.
        bound = pass.scope.surfaces[s]
        wall = faces(bound)
        @test validate(bound).ok && !isempty(wall)
        @test same(mesh_model_surface(model, s), bound)
        @test faces(geo_entity_mesh(execution, 2, s)) == wall
        for k in owners
            haskey(pass.scope.volumes, k) && @test faces(pass.scope.volumes[k].surfaces[s]) == wall
            @test all(f -> length(get(regions[k], f, ())) == 1, wall)
        end
        length(owners) == 2 && @test all(f -> opposite(regions[owners[1]][f][1], regions[owners[2]][f][1]), wall)
        union!(shared, wall)
    end
    # The Surfaces are the boundary of the volume cells and the shared walls.
    surfaces = cells(mesh, 2)
    @test allunique(key.(surfaces)) && shared ⊆ faces(mesh)
    if all(w -> length(w[2]) == 2, walls)
        incidence = Dict(f => length(c) for (f, c) in cycles(mesh))
        @test all(<=(2), values(incidence)) && all(f -> incidence[f] == 2, shared)
        @test Set(f for (f, n) in incidence if n == 1) == setdiff(faces(mesh), shared)
    end
    return pass
end
function check_pair(source, nodes, codes, expected=nothing)
    execution = run(source)
    s = only(common(execution, 1, 2))
    pass = check(execution, [s => (1, 2)])
    wall = faces(pass.scope.surfaces[s])
    nodes === nothing || @test nnodes(execution.mesh) == nodes
    @test isempty(codes) || any(code -> wall == coded(wall, code), codes)
    expected === nothing || @test counts(execution.mesh) in expected
    return execution, pass, s
end

# ------------------------------------------------------------------ two owners
@testset "one wall between two sweeps: $name" for (name, source, nodes, codes, expected) in (
    ("both split", pair() * sweeps(NN, NN), 18, ("aq", "bq", "qq"), nothing),
    ("whole laterals", pair() * sweeps(NN * " RecombLaterals", NN * " RecombLaterals"), 20, ("qq",), nothing),
    ("tetrahedral partner", pair(mesh=LEFT_QUADS) * sweeps(NN, PLAIN), 18, ("aa",), nothing),
    # Constraints on the wall do not change it.
    ("recombined wall", pair() * sweeps(NN, NN) * "Recombine Surface{s1[3]};", 18, ("aq", "qq", "bq"), nothing),
    ("all recombined", pair() * sweeps(NN, NN) * "Recombine Surface{:};", 18, ("aq", "qq", "bq"), nothing),
    ("periodic sides", pair() * sweeps(NN, NN) * "Periodic Curve{4}={-6} Translate{2,0,0};", 18, (), nothing),
    # Orientation of the loops, the generatrix, the Source and the wall.
    ("left loop reversed", pair(loops=("-4,-3,-2,-1", "5,6,7,-2")) * sweeps(NN, NN), 18, ("aq", "bq", "qq"), nothing),
    ("right loop reversed", pair(loops=("1,2,3,4", "2,-7,-6,-5")) * sweeps(NN, NN), 18, ("aq", "bq", "qq", "ba", "aa"), nothing),
    ("tetrahedral partner reversed", pair(loops=("1,2,3,4", "2,-7,-6,-5"), mesh=LEFT_QUADS) * sweeps(NN, PLAIN),
        18, ("bb",), (Dict(1 => 26, 2 => 34, 3 => 1, 4 => 22, 7 => 1),)),
    ("generatrix defined backwards", pair(line2="3,2", loops=("1,-2,3,4", "5,6,7,2")) * sweeps(NN, NN), 18, ("qq", "aq", "bq", "bb", "aa"), nothing),
    ("Reverse Curve", pair() * sweeps(NN, NN) * "Reverse Curve{2};", 18, ("qq", "bq", "aq", "qb"), nothing),
    ("Reverse Source", pair() * sweeps(NN, NN) * "Reverse Surface{2};", 18, ("qq", "aq", "bq", "aa"), nothing),
    ("Reverse wall", pair() * sweeps(NN, NN) * "Reverse Surface{s1[3]};", 18, ("aq", "bq", "qq", "ba"), nothing),
    # Sources with several cells.
    ("strip on the left", pair(x=(2, 3), mesh=STRUCTURED * "Transfinite Curve{1,3}=3;") * sweeps(NN, NN), 24, ("aq", "bq", "qq"), nothing),
    ("strip on the right", pair(x=(1, 3), mesh=STRUCTURED * "Transfinite Curve{5,7}=3;") * sweeps(NN, NN), 24, (), nothing),
    ("strip and tetrahedra", pair(x=(2, 3), mesh=LEFT_QUADS * "Transfinite Curve{1,3}=3;") * sweeps(NN, PLAIN), 24, ("aa",), nothing),
    ("strips on both sides", pair(x=(2, 4), mesh=STRUCTURED * "Transfinite Curve{1,3,5,7}=3;") * sweeps(NN, NN), 30, ("aq", "qq", "bq"), nothing),
    ("two cells along the wall", pair(y=2, mesh=STRUCTURED * "Transfinite Curve{2,4,6}=3;") * sweeps(NN, NN), 27,
        ("aqbq", "abbq", "aqba", "aqqa", "abqq", "abqa"), nothing),
    ("unstructured", pair(lc=0.6, mesh="") * sweeps(NN, NN), 63, ("qqqq",), nothing),
    ("unstructured, tetrahedral partner", pair(lc=0.6, mesh="") * sweeps(NN, PLAIN), 63, ("aaaa",), (Dict(1 => 40, 2 => 112, 4 => 140, 6 => 4, 7 => 8),)),
    ("coarse unstructured", pair(lc=3, mesh="") * sweeps(NN, NN), 24, ("qq",), nothing),
    ("coarse, tetrahedral partner", pair(lc=3, mesh="") * sweeps(NN, PLAIN), 24, ("aa",), nothing),
    # Ruled Sources over a B-spline that bulges out of the plane.
    ("ruled, planar partner, three layers", pair(bulge=(0.3, 0)) * replace(sweeps(NN, NN), "{2};Rec" => "{3};Rec"), 26, ("qqq", "aqq", "bqq", "qbq", "bqa"),
        (Dict(1 => 32, 2 => 42, 3 => 4, 4 => 24, 7 => 6), Dict(1 => 32, 2 => 40, 3 => 5, 4 => 20, 7 => 8), Dict(1 => 32, 2 => 40, 3 => 5, 4 => 19, 6 => 1, 7 => 7),
         Dict(1 => 32, 2 => 40, 3 => 5, 4 => 18, 6 => 2, 7 => 6), Dict(1 => 32, 2 => 42, 3 => 4, 4 => 23, 6 => 1, 7 => 5), Dict(1 => 32, 2 => 44, 3 => 3, 4 => 28, 7 => 4))),
    ("ruled, tetrahedral partner", pair(bulge=(0.3, 0), mesh=LEFT_QUADS) * sweeps(NN, PLAIN), 20, ("aa",),
        (Dict(1 => 26, 2 => 34, 3 => 1, 4 => 22, 7 => 1),)))
    check_pair(source, nodes, codes, expected)
end

@testset "the wall stays whole beside $name" for (name, source, nodes) in (
    ("an ordinary sweep", pair() * sweeps(NN, WHOLE), 18),
    ("an ordinary sweep made first", pair() * "s2[]=Extrude{0,0,1}{Surface{2};$WHOLE;};\ns1[]=Extrude{0,0,1}{Surface{1};$NN;};\n", 18),
    ("a sweep with new vertices", pair() * sweeps(NN, "Layers{2};Recombine;QuadTriAddVerts"), 20))
    execution, _, _ = check_pair(source, nothing, ("qq",))
    # Gmsh adds no vertex to the NoNewVerts Region; Tessella adds one per layer.
    @test_broken nnodes(execution.mesh) == nodes
end

@testset "ruled Sources classify on their Surface" begin
    seen = [Dict(1 => 26, 2 => 30, 3 => 3, 4 => 16, 7 => 4), Dict(1 => 26, 2 => 28, 3 => 4, 4 => 11, 6 => 1, 7 => 5), Dict(1 => 26, 2 => 28, 3 => 4, 4 => 10, 6 => 2, 7 => 4),
        Dict(1 => 26, 2 => 28, 3 => 4, 4 => 12, 7 => 6), Dict(1 => 26, 2 => 32, 3 => 2, 4 => 20, 7 => 2)]
    check_pair(pair(bulge=(0, 0.3)) * sweeps(NN, NN), 20, ("qq", "bq", "aq", "qb", "ba", "qa"),
        [seen; Dict(1 => 26, 2 => 30, 3 => 3, 4 => 15, 6 => 1, 7 => 3); Dict(1 => 26, 2 => 30, 3 => 3, 4 => 14, 6 => 2, 7 => 2)])
    execution, pass, _ = check_pair(pair(bulge=(0.3, 0.25)) * sweeps(NN, NN), 22, ("aq", "qq", "bq", "ab"), seen)
    # The corner (2,0,0) of the folded patch stalled a loose inverse 0.124 off.
    source = pass.scope.surfaces[2]
    flat = ElementBlock[ElementBlock(b.msh, b.nodes) for b in blocks(source) if msh_dimension(b.msh) == 2]
    projected = model_to_mixed(execution.model, MixedMesh(source.coords, flat), 2)
    @test validate(projected).ok && projected.coords == source.coords
    lifted = copy(source.coords)
    lifted[3, 2] += 0.01
    @test_throws r"off Surface\[2\]|does not represent Curve" model_to_mixed(execution.model, MixedMesh(lifted, flat), 2)
end

@testset "Reverse Surface on the wall turns its cells" begin
    wall(suffix) = (e = run(pair() * sweeps(NN, NN) * suffix; mesh_dim=0); mesh_model_surface(e.model, only(common(e, 1, 2))))
    @test !same(wall(""), wall("Reverse Surface{s1[3]};"))
end

# Gmsh leaves hanging nodes when the layers differ and drops cells of the second
# Region. Tessella meshes both Regions on the union of the levels instead.
@testset "layers $layers meet on the union of their levels" for layers in ((2, 3), (2, 4), (2, 3, 4))
    records = replace.(NN, "{2}" .=> string.("{", layers, "}"))
    n = length(layers)
    execution = run((n == 2 ? pair() : squares((0, 0), (1, 0), (2, 0))) * sweeps(records...))
    walls = [only(common(execution, k, k + 1)) => (k, k + 1) for k in 1:n-1]
    pass = check(execution, walls)
    levels = sort!(unique!([k / n for n in layers for k in 0:n]))
    for (s, _) in walls
        @test pass.scope.unions[s] == levels
        @test sort!(unique(p[3] for f in faces(pass.scope.surfaces[s]) for p in f)) == levels
    end
    @test all(k -> validate(mesh_model_volume(execution.model, k)).ok, 1:n)
end

# -------------------------------------------------------------- several walls
@testset "$name" for (name, corners, record, neighbours) in (
    ("three in a row", ((0, 0), (1, 0), (2, 0)), NN, ((1, 2), (2, 3))),
    ("three in a row, whole laterals", ((0, 0), (1, 0), (2, 0)), NN * " RecombLaterals", ((1, 2), (2, 3))),
    ("an L", ((0, 0), (1, 0), (0, 1)), NN, ((1, 2), (1, 3))),
    ("a square of four", ((0, 0), (1, 0), (0, 1), (1, 1)), NN, ((1, 2), (1, 3), (2, 4), (3, 4))))
    execution = run(squares(corners...) * sweeps(fill(record, length(corners))...))
    check(execution, [only(common(execution, k...)) => k for k in neighbours])
end

@testset "three sweeps on one Surface" begin
    # The third square lies inside the first, on the same side of the wall.
    execution = run(pair(mesh="""
        Point(7)={0.5,0.25,0,1};Point(8)={0.5,0.75,0,1};Line(8)={3,8};Line(9)={8,7};Line(10)={7,2};
        Curve Loop(3)={2,8,9,10};Plane Surface(3)={3};
        """ * STRUCTURED) * sweeps(NN, NN, NN))
    check(execution, [only(common(execution, 1, 2, 3)) => (1, 2, 3)])
end

@testset "a pentagon and a heptagon share two Surfaces, partner: $partner" for (partner, sides, expected) in (
    (NN, 4, Dict(1 => 38, 2 => 60, 3 => 4, 4 => 60, 7 => 12)), (PLAIN, 3, Dict(1 => 38, 2 => 68, 4 => 84)))
    execution = run("""
        Point(1)={0,0,0,3};Point(2)={1,0,0,3};Point(3)={1.4,0.6,0,3};Point(4)={0.7,1.2,0,3};Point(5)={-0.2,0.7,0,3};
        Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,5};Line(5)={5,1};
        Curve Loop(1)={1,2,3,4,5};Plane Surface(1)={1};
        Point(6)={2.2,0.2,0,3};Point(7)={2.6,0.9,0,3};Point(8)={1.8,1.4,0,3};Point(9)={0.8,1.5,0,3};
        Line(6)={2,6};Line(7)={6,7};Line(8)={7,8};Line(9)={8,9};Line(10)={9,4};
        Curve Loop(2)={6,7,8,9,10,-3,-2};Plane Surface(2)={2};
        """ * sweeps(NN, partner))
    walls = common(execution, 1, 2)
    @test length(walls) == 2
    pass = check(execution, [s => (1, 2) for s in walls])
    @test all(f -> length(f) == sides, union((faces(pass.scope.surfaces[s]) for s in walls)...))
    @test nnodes(execution.mesh) == 36 && counts(execution.mesh) == expected
end

@testset "a sweep on the copied cap of another, $layers layers" for layers in (2, 3)
    execution = run(squares((0, 0)) * sweeps(NN) * "s2[]=Extrude{0,0,1}{Surface{s1[0]};Layers{$layers};Recombine;QuadTriNoNewVerts;};")
    check(execution, [Int(execution.lists["s1"][1]) => (1, 2)])
end

@testset "a T-junction with equal layers" begin
    # The two half squares share a wall; the full square only touches them.
    tee(layers...) = """
        Point(1)={0,0,0,1};Point(2)={1,0,0,1};Point(3)={1,1,0,1};Point(4)={0,1,0,1};
        Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};
        Point(5)={1,0.5,0,1};Point(6)={2,0,0,1};Point(7)={2,0.5,0,1};Point(8)={2,1,0,1};
        Line(5)={2,6};Line(6)={6,7};Line(7)={7,5};Line(8)={5,2};Line(9)={5,7};Line(10)={7,8};Line(11)={8,3};Line(12)={3,5};
        Curve Loop(2)={5,6,7,8};Plane Surface(2)={2};Curve Loop(3)={9,10,11,12};Plane Surface(3)={3};
        """ * STRUCTURED * sweeps(replace.(NN, "{2}" .=> string.("{", layers, "}"))...)
    @test validate(run(tee(2, 2, 2)).mesh).ok
    # With unequal layers no discretization of the common edges suits all three.
    execution = run(tee(2, 3, 4); mesh_dim=0)
    s = only(common(execution, 2, 3))
    @test_throws r"shared-region planner" mesh_model_volume(execution.model, 2)
    @test_throws r"shared-region planner" mesh_model_volume(execution.model, 3)
    @test_throws r"shared-region planner" mesh_model_surface(execution.model, s)
end

# ------------------------------------------------------------------- one sweep
polygon(points; lc=3) = join("Point($k)={$(p[1]),$(p[2]),0,$lc};" for (k, p) in enumerate(points)) *
    join("Line($k)={$k,$(mod1(k + 1, length(points)))};" for k in eachindex(points)) *
    "Curve Loop(1)={$(join(eachindex(points), ","))};Plane Surface(1)={1};"
const SQUARE = [(0, 0), (1, 0), (1, 1), (0, 1)]
bulged(lc, mesh="") = "Point(1)={0,0,0,$lc};Point(2)={1,0,0,$lc};Point(3)={1,1,0,$lc};Point(4)={0,1,0,$lc};Point(5)={0.5,0,0.3,$lc};" *
    "BSpline(1)={1,5,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};Curve Loop(1)={1,2,3,4};Ruled Surface(1)={1};" * mesh
@testset "a single sweep: $name" for (name, source, record, nodes, expected) in (
    ("square", polygon(SQUARE; lc=0.6), NN, 36, Dict(1 => 24, 2 => 60, 4 => 56, 6 => 4, 7 => 8)),
    ("square, whole laterals", polygon(SQUARE; lc=0.6), NN * " RecombLaterals", 36, Dict(1 => 24, 2 => 28, 3 => 16, 6 => 28)),
    ("coarse square", polygon(SQUARE), NN, 15, Dict(1 => 16, 2 => 24, 4 => 24)),
    ("dart", polygon([(0, 0), (2, 0), (1, 0.3), (0, 1)]; lc=1.2), NN, 18, Dict(1 => 20, 2 => 32, 4 => 24)),
    ("pentagon", polygon([(0, 0), (1, 0), (1, 1), (0.5, 1.25), (0, 1)]), NN, 18, Dict(1 => 20, 2 => 30, 4 => 30)),
    ("hexagon", polygon([(0, 0), (1, 0), (2, 0.5), (2, 1.5), (1, 2), (0, 1.5)]), NN, 24, Dict(1 => 24, 2 => 40, 4 => 40, 7 => 4)),
    ("L", polygon([(0, 0), (2, 0), (2, 1), (1, 1), (1, 2), (0, 2)]), NN, 24, Dict(1 => 24, 2 => 40, 4 => 40, 7 => 4)),
    ("lens", "Point(1)={0,0,0,3};Point(2)={1,0,0,3};Point(3)={0.5,-0.5,0,3};Circle(1)={1,3,2};Line(2)={2,1};Curve Loop(1)={1,2};Plane Surface(1)={1};",
        NN, 14, Dict(1 => 12, 2 => 20, 4 => 12)),
    ("ruled", bulged(0.6), NN, 38, Dict(1 => 24, 2 => 60, 4 => 56, 6 => 4, 7 => 8)),
    ("ruled, tetrahedra", bulged(0.6), PLAIN, 38, Dict(1 => 24, 2 => 60, 4 => 84)),
    ("ruled, one cell", bulged(1, STRUCTURED), NN, 14, Dict(1 => 16, 2 => 18, 3 => 1, 4 => 10, 7 => 1)),
    ("ruled, hexahedra", bulged(1, STRUCTURED), WHOLE, 14, Dict(1 => 16, 3 => 10, 5 => 2)))
    mesh = run(source * sweeps(record)).mesh
    @test validate(mesh).ok && positive(mesh)
    @test nnodes(mesh) == nodes && counts(mesh) == expected
    @test Set(f for (f, c) in cycles(mesh) if length(c) == 1) == faces(mesh)
end

# -------------------------------------------------------------------- refusals
@testset "refused: $name" for (name, source, message) in (
    ("only one side keeps whole laterals", pair() * sweeps(NN, NN * " RecombLaterals"), r"shared-region planner"),
    ("quadrangles without Recombine", pair() * sweeps(NN, PLAIN), r"Cannot extrude quadrangles without Recombine"),
    ("strip against a whole wall", pair(x=(2, 3), mesh=STRUCTURED * "Transfinite Curve{1,3}=3;") * sweeps(NN, WHOLE), r"policy differs from its retained catalog"),
    # Gmsh: "Could not find extruded node ... in surface 3", 20 of 20 runs.
    ("strips joined along their length", """
        Point(1)={0,0,0,1};Point(2)={2,0,0,1};Point(3)={2,1,0,1};Point(4)={0,1,0,1};
        Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};
        Point(5)={4,0,0,1};Point(6)={4,1,0,1};Line(5)={3,5};Line(6)={5,6};Line(7)={6,4};
        Curve Loop(2)={5,6,7,-3};Plane Surface(2)={2};
        """ * STRUCTURED * "Transfinite Curve{1,3,5,7}=3;" * sweeps(NN, NN), r"planner|classified constraint was not recovered"),
    # Gmsh: 23 errors and no cells in Volume 2.
    ("compound Sources", pair() * "Compound Surface{1,2};" * sweeps(NN, NN), r"compound boundary entities"),
    ("a bent stack", squares((0, 0)) * sweeps(NN) * "s2[]=Extrude{1,0,0}{Surface{s1[0]};$NN;};", r""),
    # Gmsh: "Mesh of QuadToTri top surface 8 failed".
    ("one closed Curve", "Point(1)={1,0,0,3};Point(2)={0.7,0.7,0,3};Point(3)={0,1,0,3};Point(4)={-0.7,0.7,0,3};Point(5)={-1,0,0,3};" *
        "Point(6)={-0.7,-0.7,0,3};Point(7)={0,-1,0,3};Point(8)={0.7,-0.7,0,3};BSpline(1)={1,2,3,4,5,6,7,8,1};Curve Loop(1)={1};Plane Surface(1)={1};" * sweeps(NN), r""))
    @test_throws message run(source)
    @test_throws ArgumentError run(source)
end

@testset "Regions that can be meshed alone are" begin
    # Region 2 is refused above; Region 1 and the wall are not affected.
    execution = run(pair() * sweeps(NN, PLAIN); mesh_dim=0)
    @test validate(mesh_model_volume(execution.model, 1)).ok
    @test validate(mesh_model_surface(execution.model, only(common(execution, 1, 2)))).ok
    # Gmsh remeshes a transfinite wall with the diagonals of its Regions.
    execution = run(pair() * sweeps(NN, NN); mesh_dim=0)
    execution.model.meshing.transfinite_surfaces[only(common(execution, 1, 2))] = (arrangement=:left, corners=Int[])
    @test validate(mesh_model_volume(execution.model, 1)).ok
end

@testset "the wall classifies on its Surface" begin
    planned(source) = (e = run(source; mesh_dim=0); (e.model, only(common(e, 1, 2)), _extrude_volume_pass(e.model, "test")))
    model, s, pass = planned(pair() * sweeps(NN, NN))
    other, t, union = planned(pair() * sweeps(NN, replace(NN, "{2}" => "{3}")))
    for (model, s, pass) in ((model, s, pass), (other, t, union)), scope in (nothing, pass.scope)
        bound = pass.scope.surfaces[s]
        closure = Set([(2, s)])
        for loop in model.surfaces[s], curve in abs.(model.loops[loop])
            push!(closure, (1, curve), ((0, p) for p in model.curves[curve])...)
        end
        projected = model_to_mixed(model, bound, s; _extrude_scope=scope)
        @test validate(projected).ok && projected.coords == bound.coords && faces(projected) == faces(bound)
        @test issubset(projected.entity_data.node_entities, closure) && issubset(keys(projected.entity_data.entities), closure)
    end
    # A scope that did not plan the sweep, and a wall from another sweep.
    empty = M._ExtrudeNoNewScope(model, Dict{Int,M._ExtrudeNoNewCompletePlan}(), Dict{Int,Union{Mesh,MixedMesh}}())
    @test_throws r"absent from this mesh scope" model_to_mixed(model, pass.scope.surfaces[s], s; _extrude_scope=empty)
    @test_throws r"absent from this mesh scope" model_to_mixed(model, pass.parts[1], 3, 1; _extrude_scope=empty)
    bound = pass.scope.surfaces[s]
    triangles = reduce(hcat, b.nodes for b in blocks(bound) if b.msh == 2)
    @test_throws r"does not match the completed sweep" model_to_mixed(other, Mesh(bound.coords; tris=triangles), t)
end
end
