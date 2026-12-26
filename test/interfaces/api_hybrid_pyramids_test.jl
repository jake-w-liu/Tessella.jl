# Volumes bounded by Quad4 faces: one Pyramid5 per quadrangle, Tet4 inside.
# Mesh.OptimizePyramids places the apices: 0 keeps the default, a negative
# value puts them on the face normal, a positive one runs Winslow relocation.
module HybridPyramids
using Test, LinearAlgebra, Tessella
const A = Tessella.API
const E = Tessella.Elements
const W = Tessella.Model.ModelNativeHybridWinslow

session(body) = begin
    A.initialize()
    try
        foreach(((name, value),) -> A.option(name, value),
            ("General.Terminal" => 0, "Mesh.Renumber" => 0, "Mesh.MeshOnlyEmpty" => 1, "Mesh.SaveAll" => 1))
        body()
    finally
        A.finalize()
    end
end

function add_lines(pairs)
    for (tag, ends) in pairs
        A.model.add_line(ends...; tag)
        A.mesh.set_transfinite_curve(tag, 2)
    end
end
function add_faces(loops, quads, free)
    for (tag, loop) in loops
        A.model.add_curve_loop(tag % 100 == 1 ? collect(loop) : [-line for line in reverse(loop)]; tag)
        A.model.add_plane_surface([tag]; tag)
        tag in free || A.mesh.set_transfinite_surface(tag)
        tag in quads && A.mesh.set_recombine(2, tag)
    end
end

# A unit cube at `x` with faces offset+1:offset+6; face 4 is the one at x+1.
function cube(; offset=0, region=1, x=0.0, quads=1:6, free=())
    corners = ((0,0,0), (1,0,0), (1,1,0), (0,1,0), (0,0,1), (1,0,1), (1,1,1), (0,1,1))
    for (i, p) in enumerate(corners)
        A.model.add_point(x + p[1], p[2], p[3]; tag=offset + i, meshSize=1.0)
    end
    edges = ((1,2), (2,3), (3,4), (4,1), (5,6), (6,7), (7,8), (8,5), (1,5), (2,6), (3,7), (4,8))
    add_lines((offset + i) => offset .+ ends for (i, ends) in enumerate(edges))
    loops = ((1,2,3,4), (5,6,7,8), (1,10,-5,-9), (2,11,-6,-10), (3,12,-7,-11), (4,9,-8,-12))
    add_faces([(offset + i) => map(l -> sign(l) * (offset + abs(l)), loop) for (i, loop) in enumerate(loops)],
        offset .+ quads, free)
    faces = collect(offset+1:offset+6)
    A.model.add_surface_loop(faces; tag=offset + 1)
    A.model.add_volume([offset + 1]; tag=region)
    return region => faces
end
# Two cubes that share face 4.
function adjacent_cubes(; shared_quad=false, free=())
    left = cube(; quads=shared_quad ? (1:6) : [1, 2, 3, 5, 6], free)
    for (tag, p) in zip(101:104, ((2,0,0), (2,1,0), (2,0,1), (2,1,1)))
        A.model.add_point(p...; tag, meshSize=1.0)
    end
    add_lines(zip(101:108, ((2,101), (101,102), (102,3), (6,103), (103,104), (104,7), (101,103), (102,104))))
    add_faces(zip(101:105, ((101,102,103,-2), (104,105,106,-6), (101,107,-104,-10), (102,108,-105,-107), (103,11,-106,-108))),
        101:105, free)
    A.model.add_surface_loop([101:105; -4]; tag=101)
    A.model.add_volume([101]; tag=2)
    return [left, 2 => [101:105; 4]]
end
separate_cubes(; quads=1:6) = [cube(; quads), cube(; offset=100, region=2, x=3.0, quads)]

columns(kind, nodes) = eachcol(reshape(nodes, E.msh_num_nodes(kind), :))
cells(dim, tag) = [(Int(kind), Tuple(c)) for (kind, _, nodes) in zip(A.mesh.get_elements(dim, tag)...) for c in columns(kind, nodes)]
tagged_cells() = Dict(uid => (Int(kind), Int(tag), Tuple(c)) for (dim, tag) in A.model.get_entities()
    for (kind, ids, nodes) in zip(A.mesh.get_elements(dim, tag)...) for (uid, c) in zip(ids, columns(kind, nodes)))
lower_cells() = Dict(owner => sort(cells(owner...)) for owner in A.model.get_entities() if owner[1] < 3)
positions() = ((ids, xyz, _) = A.mesh.get_nodes(); Dict(uid => xyz[3i-2:3i] for (i, uid) in enumerate(ids)))
snapshot() = (A.mesh.get_nodes(), A.mesh.get_elements(), A.mesh.get_max_node_tag(), A.mesh.get_max_element_tag())
key(face) = Tuple(sort!(collect(face)))
mean(points) = sum(points) / length(points)

tetrahedron(at, c) = ((a, b, d, e) = (at[n] for n in c); det(hcat(b - a, d - a, e - a)) / 6)
volume(at, kind, c) = kind == 4 ? tetrahedron(at, c) : tetrahedron(at, c[[1, 2, 3, 5]]) + tetrahedron(at, c[[1, 3, 4, 5]])
const FACES = Dict(4 => ((1,2,3), (1,2,4), (1,3,4), (2,3,4)), 7 => ((1,2,3,4), (1,2,5), (2,3,5), (3,4,5), (4,1,5)))

# Positive cells of the given total volume, whose outer faces are exactly the
# surface cells, with one pyramid per quadrangle.
function check_filled((region, surfaces), at, lower, total)
    region_cells = cells(3, region)
    boundary = [cell for s in surfaces for cell in lower[(2, s)]]
    quads = [collect(c) for (kind, c) in boundary if kind == 3]
    pyramids = [collect(c) for (kind, c) in region_cells if kind == 7]
    @test Set(first.(region_cells)) == Set(isempty(quads) ? [4] : [4, 7])
    @test sort(key.(p[1:4] for p in pyramids)) == sort(key.(quads))
    volumes = [volume(at, kind, collect(c)) for (kind, c) in region_cells]
    @test all(>(0), volumes) && isapprox(sum(volumes), total; atol=2e-10)
    incidence = Dict{Tuple,Int}()
    for (kind, c) in region_cells, face in FACES[kind]
        k = key(c[i] for i in face)
        incidence[k] = get(incidence, k, 0) + 1
    end
    @test all(in((1, 2)), values(incidence))
    @test Set(face for (face, n) in incidence if n == 1) == Set(key(c) for (_, c) in boundary)
    @test allunique(p[5] for p in pyramids) && issubset([p[5] for p in pyramids], first(A.mesh.get_nodes(3, region)))
    return region_cells, boundary, quads, pyramids
end

# The unit cube, with the apices where the option puts them.
function check_region((region, surfaces), at, lower, factor)
    region_cells, boundary, quads, pyramids = check_filled(region => surfaces, at, lower, 1)
    centre = mean([at[n] for n in unique(n for (_, c) in boundary for n in c)])
    apices = [p[5] for p in pyramids]
    @test all(maximum(abs, at[a] - centre) < 0.5 for a in apices)
    if factor < 0
        height = abs(factor) * sqrt(2)              # |factor| times the diagonal of the base
        for p in pyramids
            base = mean([at[n] for n in p[1:4]])
            @test at[p[5]] ≈ base + height * normalize(centre - base) atol=32eps() rtol=0
        end
    elseif factor > 0 && length(quads) == 1         # the apex of Gmsh 4.15.2
        @test at[only(apices)] ≈ [centre[1], 0.5, 0.3808238751460152] atol=5e-5
    end
    return region_cells
end

@testset "$name, OptimizePyramids = $factor" for (name, build, factor) in (
        ("cube", () -> [cube()], 0.0),
        ("cube with one quadrangle", () -> [cube(; quads=1)], 1.0),
        ("cube", () -> [cube()], 1.0),
        ("separate cubes", separate_cubes, -0.1),
        ("separate cubes with one quadrangle each", () -> separate_cubes(; quads=1), 1.0),
        ("cubes sharing triangles", adjacent_cubes, -0.1),
        ("cubes sharing triangles", adjacent_cubes, 1.0))
    session() do
        regions = build()
        A.mesh.generate(2)
        lower, before = lower_cells(), positions()
        A.option("Mesh.OptimizePyramids", factor)
        A.mesh.generate(3)
        at = positions()
        @test lower_cells() == lower && all(at[n] == p for (n, p) in before)     # the surface mesh is kept
        used = [Set(n for (_, c) in check_region(region, at, lower, factor) for n in c) for region in regions]
        @test Set(keys(at)) == union(Set(keys(before)), used...)
        if length(used) == 2
            @test intersect(used...) == (name == "cubes sharing triangles" ? Set([2, 3, 6, 7]) : Set())
        end
        mesh = A.mesh.get()
        @test Tessella.validate(mesh).ok
        mesh.coords[1, 1] += 10                     # a copy, not the session's mesh
        @test positions() == at

        # A view file carries the mesh with its tags and owners.
        mktempdir() do directory
            path, ids = joinpath(directory, "view.msh"), collect(keys(at))
            view = A.view.add("x")
            A.view.add_model_data(view, 0, A.model.get_current(), "NodeData", ids, [[at[n][1]] for n in ids])
            A.view.write(view, path)
            back = E.read_mixed_msh(path)
            data = back.entity_data
            tags = data.external_node_tags
            @test Tessella.validate(back).ok && Set(tags) == Set(ids)
            @test all(maximum(abs, back.coords[:, i] - at[n]) <= 8eps() for (i, n) in enumerate(tags))
            @test tagged_cells() == Dict(uid => (Int(b.msh), Int(owner), Tuple(tags[c]))
                for (b, uids, owners) in zip(back.blocks, data.external_element_tags, data.block_entities)
                for (uid, owner, c) in zip(uids, owners, eachcol(b.nodes)))
            @test all(data.node_entities[i] == (3, A.mesh.get_node(n)[4]) for (i, n) in enumerate(tags) if !haskey(before, n))
        end
    end
end

const UP = [1.,0,0,0, 0,1,0,0, 0,0,1,1, 0,0,0,1]
const BACK = [1.,0,0,0, 0,1,0,1, 0,0,1,0, 0,0,0,1]
# The shared corner (1,1,1) is a slave of both relations when `crossed`.
function periodic_cubes(; crossed=false)
    second = crossed ? (105, 103, BACK) : (102, 101, UP)
    regions = adjacent_cubes(; free=(2, second[1]))
    A.mesh.set_periodic(2, [2], [1], UP)
    A.mesh.set_periodic(2, [second[1]], [second[2]], second[3])
    return regions, ((2, 1, UP), second)
end
function pairs_of((slave, master, affine), high=false)
    link = A.mesh.get_periodic_nodes(2, slave, high)
    @test link.master_entity == master && link.affine == affine
    shift = affine[[4, 8, 12]]
    @test all(first(A.mesh.get_node(s)) ≈ first(A.mesh.get_node(m)) + shift for (s, m) in zip(link.slave_nodes, link.master_nodes))
    return Dict(zip(link.slave_nodes, link.master_nodes))
end

@testset "periodic faces of adjacent cubes" begin
    session() do
        regions, relations = periodic_cubes()
        A.mesh.generate(2)
        lower, before = lower_cells(), pairs_of.(relations)
        @test length.(before) == (4, 4)
        A.mesh.generate(3)
        @test lower_cells() == lower && pairs_of.(relations) == before
        foreach(region -> check_region(region, positions(), lower, 0.0), regions)
        A.mesh.set_order(2)
        @test all(Set(first.(cells(3, region))) == Set([11, 14]) for region in (1, 2))
        @test pairs_of.(relations) == before && length.(pairs_of.(relations, true)) == (9, 9)
        mktempdir() do directory
            path = joinpath(directory, "periodic.msh")
            A.write(path)
            back = E.read_mixed_msh(path)
            tags = back.entity_data.external_node_tags
            for ((slave, master, affine), pairs) in zip(relations, before)
                link = only(l for l in back.periodic_links if l.dim == 2 && l.slave_entity == slave)
                @test link.master_entity == master && collect(link.affine) == affine
                @test Dict(zip(tags[link.slave_nodes], tags[link.master_nodes])) == pairs
            end
        end
    end
    session() do
        _, relations = periodic_cubes(; crossed=true)
        A.mesh.generate(3)
        up, back = pairs_of.(relations)
        corner = only(n for (n, p) in positions() if p == [1, 1, 1])
        @test up[corner] != back[corner]
        @test Tessella.validate(A.mesh.get()).ok
    end
end

@testset "a refused 3D pass leaves the 2D mesh: $message" for (build, factor, message) in (
        (separate_cubes, -1.0, "outside"),
        (() -> adjacent_cubes(; shared_quad=true), 1.0, "shared Quad"),
        (periodic_cubes, -0.1, "require default Pyramid optimization"))
    session() do
        build()
        A.mesh.generate(2)
        before = snapshot()
        A.option("Mesh.OptimizePyramids", factor)
        @test_throws ArgumentError A.mesh.generate(3)
        @test_throws message A.mesh.generate(3)
        @test snapshot() == before
        if factor == -1
            A.option("Mesh.OptimizePyramids", 0)
            A.mesh.generate(3)
            @test all(count(c -> c[1] == 7, cells(3, region)) == 6 for region in (1, 2))
        end
    end
end

# Hexahedra or prisms of a layered sweep next to a free Volume, whose pyramids
# stand on the sweep's quadrangles. Layers of tetrahedra remake the sides of
# their Volume before a free Volume is filled from them. Counts of Gmsh 4.15.2:
# nodes, tetrahedra, hexahedra, prisms and pyramids; in the OpenCASCADE model
# the 2-D meshes differ, "on tetrahedra" the 3-D ones by a tetrahedron.
const SQUARE = """
    lc=0.5;Point(1)={0,0,0,lc};Point(2)={1,0,0,lc};Point(3)={1,1,0,lc};Point(4)={0,1,0,lc};
    Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};Curve Loop(1)={1:4};Plane Surface(1)={1};
    """
const HEXAHEDRA = "Recombine Surface{1};a()=Extrude{0,0,0.4}{Surface{1};Layers{2};Recombine;};"
const ONTO_TOP, ONTO_SIDE = "Extrude{0,0,1}{Surface{a(0)};}", "Extrude{1,0,0}{Surface{a(3)};}"
const TETRAHEDRA = "a()=Extrude{0,0,1}{Surface{1};Layers{2};};"
@testset "free Volumes on a layered sweep: $name" for (name, geo, volumes, gmsh) in (
        ("on top", SQUARE * HEXAHEDRA * ONTO_TOP, (1.0,), (71, 112, 12, 0, 6)),
        ("beside prisms", SQUARE * HEXAHEDRA[22:end] * ONTO_SIDE, (0.4,), (64, 79, 0, 28, 4)),
        ("both", SQUARE * HEXAHEDRA * ONTO_TOP * ONTO_SIDE, (1.0, 0.4), (99, 191, 12, 0, 10)),
        ("on tetrahedra", SQUARE * TETRAHEDRA * ONTO_TOP * ONTO_SIDE, (1.0, 1.0), (101, 271, 0, 0, 0)),
        ("below tetrahedra", SQUARE * "a()=Extrude{0,0,1}{Surface{1};};Extrude{0,0,1}{Surface{a(0)};Layers{2};}",
            (1.0,), (69, 184, 0, 0, 0)),
        ("beside tetrahedra on prisms", SQUARE * "b()=Extrude{0,0,1}{Surface{1};Layers{2};Recombine;};" *
            replace(TETRAHEDRA, "Surface{1}" => "Surface{b(0)}") * ONTO_SIDE, (1.0, 1.0), (92, 171, 0, 28, 0)),
        ("OpenCASCADE", "SetFactory(\"OpenCASCADE\");Rectangle(1)={0,0,0,1,1};" * HEXAHEDRA * ONTO_TOP * "MeshSize{:}=0.5;", (1.0,), (71, 113, 12, 0, 6)))
    session() do
        mktempdir() do directory
            path = joinpath(directory, "layers.geo")
            write(path, geo)
            A.open(path)
        end
        A.mesh.generate(3)
        at, lower = positions(), lower_cells()
        for (region, total) in zip(2:3, volumes)
            check_filled(region => A.model.get_adjacencies(3, region)[2], at, lower, total)
        end
        kinds = [kind for (_, region) in A.model.get_entities(3) for (kind, _) in cells(3, region)]
        found = (length(at), (count(==(kind), kinds) for kind in 4:7)...)
        @test found[3:5] == gmsh[3:5]
        exact = !(name in ("OpenCASCADE", "on tetrahedra")) && Sys.iswindows() && Sys.ARCH === :x86_64
        @test all(isapprox.(found[1:2], gmsh[1:2]; rtol=exact ? 0 : 0.1))
    end
end

# Quadrangles on a torus: relocation in space folds some of them in the chart,
# and leaves the tips of pyramids behind their base. Gmsh 4.15.2 inverts four
# pyramids with algorithm 6 and reads invalid memory with algorithm 8.
@testset "a torus of quadrangles, algorithm $algorithm" for algorithm in (6, 8)
    session() do
        A.model.occ.add_torus(0, 0, 0, 1.5, 0.5); A.model.occ.synchronize()
        for (name, value) in ("Mesh.MeshSizeMax" => 0.25, "Mesh.Algorithm" => algorithm, "Mesh.RecombineAll" => 1)
            A.option(name, value)
        end
        A.mesh.generate(3)
        quality(kind) = A.mesh.get_element_qualities(A.mesh.get_elements_by_type(kind)[1], "minSICN")
        # the count of leftover triangles hangs on the last digits
        few = Sys.ARCH === :x86_64 ? 30 : 60
        @test length(quality(3)) > 480 - few && length(A.mesh.get_elements_by_type(2)[1]) < few
        @test all(>(0), quality(3))
        @test length(quality(7)) == length(quality(3)) && all(>(0), quality(7)) && all(>(0), quality(4))
    end
end

# Quadrangles bent over a curved seam: Gmsh 4.15.2 crashes on the closed ones or writes
# inverted pyramids (scaled Jacobians of -1.5 and worse).
@testset "bent quadrangles of a $name, size $h" for (name, h, build) in (
        ("ball", 0.2, occ -> occ.add_sphere(0, 0, 0, 1)), ("bend", 0.2, occ -> occ.add_torus(0, 0, 0, 1.5, 0.5; angle=2.0)),
        ("tee", 0.27, occ -> (occ.add_cylinder(0, 0, -1, 0, 0, 2, 0.5); occ.add_cylinder(0, 0, 0, 1.5, 0, 0, 0.3); occ.fuse([(3, 1)], [(3, 2)]))))
    session() do
        build(A.model.occ); A.model.occ.synchronize(); body, = A.model.get_entities(3)
        A.option("Mesh.MeshSizeMax", h); A.option("Mesh.Algorithm", 8); A.option("Mesh.RecombineAll", 1); A.mesh.generate(3)
        types, tags, _ = A.mesh.get_elements(3)
        quads = length(A.mesh.get_elements_by_type(3)[1])
        @test sort(Int.(types)) == [4, 7] && quads > 100 && length(tags[findfirst(==(7), types)]) == quads
        @test all(cells -> minimum(A.mesh.get_element_qualities(cells, "minSJ")) > 0, tags)
        # no corner stands off the plane of its quadrangle
        @test minimum(A.mesh.get_element_qualities(A.mesh.get_elements_by_type(3)[1], "minSICN")) > 0.15
        volume = sum(sum(A.mesh.get_element_qualities(cells, "volume")) for cells in tags)
        @test volume ≈ A.model.occ.get_mass(body...) rtol = 0.1
    end
end

@testset "only the Delaunay algorithm fills between quadrangles" begin
    session() do
        A.model.occ.add_box(0, 0, 0, 1, 1, 1); A.model.occ.synchronize(); A.option("Mesh.RecombineAll", 1)
        for algorithm in (4, 7)
            A.option("Mesh.Algorithm3D", algorithm)
            @test_throws "quadrangles on its boundary" A.mesh.generate(3)
        end
    end
end

# The tips of a negative factor follow the normals of the faces, and Gmsh 4.15.2 orients the
# faces before it fills the volume then: one call gives the cells of two. Its counts.
@testset "fixed tips, algorithm $algorithm" for (algorithm, numbers) in ((5, [585, 96]), (6, [822, 127]), (8, [590, 96]))
    cells = map(((3,), (2, 3))) do calls
        session() do
            p = [A.model.add_point(x, y, z; meshSize=0.3) for z in (0, 1) for y in (0, 1) for x in (0, 1)]
            lines = Dict{Tuple{Int,Int},Int}()
            line(a, b) = haskey(lines, (b, a)) ? -lines[(b, a)] : get!(() -> A.model.add_line(p[a], p[b]), lines, (a, b))
            inward = ((1,2,4,3), (5,7,8,6), (1,5,6,2), (3,4,8,7), (1,3,7,5), (2,6,8,4))
            faces = [A.model.add_plane_surface([A.model.add_curve_loop([line(q[i], q[mod1(i + 1, 4)]) for i in 1:4])]) for q in inward]
            A.model.add_volume([A.model.add_surface_loop(faces)])
            foreach(face -> A.mesh.set_recombine(2, face), faces)
            A.option("Mesh.Algorithm", algorithm); A.option("Mesh.OptimizePyramids", -0.1)
            foreach(A.mesh.generate, calls)
            _, tags, nodes = A.mesh.get_elements(3)
            @test length.(tags) == numbers
            @test sum(sum(A.mesh.get_element_qualities(t, "volume")) for t in tags) ≈ 1
            nodes
        end
    end
    @test cells[1] == cells[2]
end

@testset "the OptimizePyramids option" begin
    session() do
        @test A.option("Mesh.OptimizePyramids") == 0
        A.option("Mesh.OptimizePyramids", -1.7)
        @test_throws ArgumentError A.option("Mesh.OptimizePyramids", NaN)
        @test A.option("Mesh.OptimizePyramids") == -1.7
    end
end

@testset "Winslow energy" begin
    patch = [W.PatchTet(((0.,0.,0.), (1.,0.,0.), (0.,1.,0.), (0.,0.,1.)),
        ((-1.,-1.,-1.), (1.,0.,0.), (0.,1.,0.), (0.,0.,1.)), 4)]
    eps_ = 1e-6
    # The regularised determinant, written without cancellation on each side.
    chi(d) = d >= 0 ? (d + sqrt(d^2 + eps_^2)) / 2 : eps_^2 / (2 * (sqrt(d^2 + eps_^2) - d))
    energy(p) = (2 + sum(abs2, p)) / chi(p[3])^(2 / 3) + (p[3]^2 + 1) / chi(p[3])
    for (p, h, axes) in (((0.2, 0.3, 0.4), 1e-6, 1:3), ((0.2, 0.3, -100.0), 1e-3, 3:3))
        value, gradient, _ = W.energy_gradient(p, patch, eps_)
        @test value ≈ energy(p) rtol=2e-14
        for axis in axes
            step = ntuple(i -> i == axis ? h : 0.0, 3)
            @test gradient[axis] ≈ (energy(p .+ step) - energy(p .- step)) / 2h rtol=2e-8
        end
    end
    @test W.energy_gradient((0.2, 0.3, -0.4), patch, eps_)[3] < 0
    best, (value, gradient) = W.minimize((0.2, 0.3, 0.1), patch, eps_)
    @test collect(best) ≈ [0, 0, 1] atol=1e-4
    @test value ≈ 5 atol=1e-7
    @test norm(collect(gradient)) < 1e-4
end
end
