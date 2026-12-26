# Curve parameters of transfinite and meshed boundary nodes: Gmsh's node
# densities, and parameters that stay ordered and exact at large offsets, small
# scales and across the seam of a closed curve.
module CurveParameterTests
using Test, Tessella
using Tessella.MeshTypes: Mesh, nnodes, ntris
using Tessella.Model: GeoModel, add_cylinder!, mesh_model_surface, model_to_mixed
const M = Tessella.Model

run_geo(text) = mktempdir() do directory
    path = joinpath(directory, "curves.geo"); write(path, text)
    execute_geo(path; mesh_dim=0).model
end
increasing(p) = first(p) == 0 && last(p) == 1 && all(>(0), diff(p))
move!(f, model) = (map!(f, values(model.points)); model)

# Interior samples of Gmsh 4.15.2, which integrates and inverts the density
# numerically; they differ from the analytic law at extreme ratios.
@testset "transfinite densities" begin
    for (law, coefficient, count, samples, atol) in (
            ("Progression", 4., 3, [.2000000039104483], 2e-11),
            ("Progression", .25, 3, [.8000000128519222], 2e-11),
            ("Progression", 1e6, 3, [1.0074495582442956e-6], 2e-11),
            ("Progression", 1e15, 3, [7.450581596923805e-9], 2e-11),
            ("Progression", 1e-6, 3, [.9999999925474284], 2e-11),
            ("Progression", 1e-15, 3, [.499999996273405], 2e-11),
            ("Bump", .2, 7, [.08333334191164227, .249999996538392, .49999999999795225, .7500000034595244, .9166666580878113], 2e-11),
            ("Bump", 2., 7, [.2113246604743475, .3660253944175726, .4999999999989506, .6339746055809568, .788675339524792], 2e-11),
            ("Beta", 1.1, 7, [.06125511290227867, .15546752144623055, .2940833678182301, .4852738556462574, .7267565949164975], 2e-11),
            ("Progression_HWall", .1, 7, [.10000000039746743, .2202793661449751, .3649506245467072, .5389602948057355, .748258021875258], 3e-7),
            ("Bump_HWall", .01, 7, [.014064499421960246, .11176990985389142, .49999999999625205, .8882300901442276, .9859355005778916], 2e-11),
            ("Beta_HWall", .05, 7, [.06037197207705748, .15369595794395216, .2916878498704612, .482881864770212, .7252306565317737], 2e-11))
        model = run_geo("Point(1)={0,0,0};Point(2)={1,0,0};Line(1)={1,2};Transfinite Curve{1}=$count Using $law $coefficient;")
        spec = model.meshing.transfinite_curves[1]
        parameters(spec) = M._model_curve_transfinite_native_params(model, 1, 0., 1., spec, "density")
        @test increasing(parameters(spec))
        @test parameters(spec)[2:end-1] ≈ samples atol=atol
        @test parameters(merge(spec, (num_nodes=2,))) == [0., 1.]
    end
    model = run_geo("Point(1)={0,0,0};Point(2)={1,0,0};Line(1)={1,2};Transfinite Curve{1}=3;")
    model.points[2] = model.points[1]
    @test M._model_curve_transfinite_native_params(model, 1, 0., 1., model.meshing.transfinite_curves[1], "zero length") == [0., .5, 1.]
    @test isempty(M._model_curve_mesh_parts(model, "zero length"))
    density = M._transfinite_val(1, 1e-15, 1., 3)
    @test density(1., 1.) == 0
    @test_throws r"unrepresentable interior" density(1.1, 1.)
end

square(axes) = quadrangle(axes, ((0, 0), (1, 0), (1, 1), (0, 1)), "Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};")
ring(axes) = quadrangle(axes, ((1, 0), (2, 0), (0, 2), (0, 1), (0, 0)), "Line(1)={1,2};Circle(2)={2,5,3};Line(3)={3,4};Circle(4)={4,5,1};")
quadrangle(axes, points, curves) = join("Point($t)={$(join((k == axes[1] ? p[1] : k == axes[2] ? p[2] : 0 for k in 1:3), ','))};"
    for (t, p) in enumerate(points)) * curves * "Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};Transfinite Surface{1};"
const PLANES = ((1, 2, 3), (2, 3, 1), (3, 1, 2))

@testset "transfinite surfaces in plane $axes" for axes in PLANES
    function check(model, nodes, triangles; ordinary=nothing)
        surface = mesh_model_surface(model, 1)
        @test (nnodes(surface), ntris(surface)) == (nodes, triangles) && validate(surface).ok
        parameters = deepcopy(model.curve_params)
        @test all(increasing(parameters[c]) for c in 1:4)
        projected = model_to_mixed(model, surface, 2, 1)
        @test validate(projected).ok && nnodes(projected) == nodes
        again = mesh_model_surface(model, 1)
        @test (again.coords, again.tris, model.curve_params) == (surface.coords, surface.tris, parameters)
        return surface, parameters
    end
    # Far from the origin the plane keeps its exact coordinate.
    for text in (square(axes), ring(axes)), offset in (-2.0^50, 2.0^50)
        near, _ = check(run_geo(text * "Transfinite Curve{:}=3;"), 9, 8)
        far, parameters = check(move!(p -> ntuple(k -> p[k] + (k == axes[3] ? offset : 0.), 3), run_geo(text * "Transfinite Curve{:}=3;")), 9, 8)
        @test all(==(offset), far.coords[axes[3], :]) && far.tris == near.tris
        @test far.coords[collect(axes[1:2]), :] == near.coords[collect(axes[1:2]), :]
        @test all(parameters[c] ≈ [0, .5, 1] for c in 1:4)
    end
    for scale in (2.0^-40, 2.0^-48), n in (2, 4)
        check(move!(p -> scale .* p, run_geo(square(axes) * "Transfinite Curve{:}=$n;")), n^2, 2(n - 1)^2)
    end
    # Nodes next to an end point are not snapped to it, at any scale.
    graded(a, b, ratio) = "Transfinite Curve{:}=2;Transfinite Curve{$a}=3 Using Progression $ratio;Transfinite Curve{$b}=3 Using Progression $(1 / ratio);"
    for scale in (1., 1e8, 2.0^-48)
        _, p = check(move!(p -> scale .* p, run_geo(ring(axes) * graded(2, 4, 1e6))), 6, 4)
        @test p[2][2] ≈ 1 / (1 + 1e6) atol=1e-20
        @test p[4][2] ≈ 1 - 1 / (1 + 1e6) atol=2e-15
    end
    for (ratio, forward, backward) in ((1e6, 1.0074495582442956e-6, .9999999925474284), (1e15, 7.450581596923805e-9, .499999996273405)), scale in (1., 2.0^-48)
        _, p = check(move!(p -> scale .* p, run_geo(square(axes) * graded(1, 3, ratio))), 6, 4)
        @test p[1][2] ≈ forward atol=2e-11
        @test p[3][2] ≈ backward atol=2e-11
    end
end

@testset "a given node close to the end of a line keeps its parameter" begin
    model = run_geo("Point(1)={0,0,0};Point(2)={1,0,0};Line(1)={1,2};")
    tiny = 1 / (1 + 1e15)
    mesh = Mesh([0. tiny 1.; 0. 0. 0.; 0. 0. 0.]; segs=Int32[1 2; 2 3])
    entries, tolerance = M._curve_parameter_nodes(model, mesh, 1, trues(3), Set([(Int32(1), Int32(2)), (Int32(2), Int32(3))]), 1e-12, "line")
    @test first.(entries) == [0., tiny, 1.] && tolerance < tiny / 2
end

@testset "nodes of a closed circle" begin
    model = GeoModel(); add_cylinder!(model, 0, 0, 0, 0, 0, 2, 1e8)
    seam = collect(model.points[model.curves[1][1]])
    # A fan of the seam node and nodes at `angles` around the centre
    function fan(angles; drift=0.)
        rim = [hcat(seam, ([1e8cos(a), 1e8sin(a), 2.] for a in angles)...) [0., 0., 2.]]
        rim[2, 1] += drift
        n = length(angles) + 1
        surface = Mesh(rim; tris=Int32[fill(n + 1, n)'; (1:n)'; mod1.(2:n+1, n)'])
        @test validate(surface).ok
        return surface, M._surface_boundary_topology(surface, "circle")...
    end
    entries(surface, eligible, edges, admission) =
        M._curve_parameter_nodes_curved(model, surface, 1, eligible, edges, admission, "circle")

    surface, eligible, edges = fan((pi / 2, pi, 3pi / 2))
    found, tolerance = entries(surface, eligible, edges, 1e-12)
    @test last.(found) == 1:4 && first.(found) ≈ [0, pi / 2, pi, 3pi / 2] && 0 < tolerance < pi / 4
    @test isempty(model.curve_params)
    delete!(edges, (Int32(3), Int32(4)))
    @test_throws r"nodes do not form a mesh-edge chain" entries(surface, eligible, edges, 1e-12)

    # A node 1e-6 past the seam stays distinct even when the tolerance spans
    # the whole circle; a seam node off the circle switches snapping off.
    near = (1e-6, pi / 2, pi, 3pi / 2)
    surface, eligible, edges = fan(near)
    for admission in (1e-12, 1e9)
        found, tolerance = entries(surface, eligible, edges, admission)
        @test last.(found) == 1:5 && found[2][1] ≈ 1e-6 && issorted(first.(found)) && tolerance < 1e-6 / 4
    end
    cap = only(tag for (tag, loops) in model.surfaces if length(loops) == 1 && abs.(model.loops[only(loops)]) == [1])
    projected = model_to_mixed(model, surface, 2, cap)
    @test validate(projected).ok && [count(o -> o[1] == d, projected.entity_data.node_entities) for d in 0:1] == [1, 4]
    found, tolerance = entries(fan(near; drift=1.)..., 1e9)
    @test 0 < first(found)[1] < 1e-6 && tolerance == 0 && issorted(first.(found))
end

# The integral of a Curve far from the origin can take millions of points, which move to
# a file. Writing that file at its full capacity, 2.7 GB, took five seconds per Curve.
@testset "a long curve integral moves to a file" begin
    function fill_store()
        store = M._gmsh_curve_point_store(100)
        for i in 1:1000
            push!(store, M._IntegrationPoint(i, 2i, 3i, 4i, 5i))
        end
        path = store.path
        kept = isfile(path) && length(store) == 1000 && all(i -> store[i].t == i && store[i].h == 5i, 1:1000)
        M._gmsh_curve_close_points!(store)
        return kept && !isfile(path)
    end
    @test fill_store()
    @test (@elapsed fill_store()) < 2
end

# An arc much shorter than the mesh size is one segment, as in Gmsh.
@testset "a tiny arc" begin
    gmsh = Tessella.gmsh; gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0); gmsh.option.setNumber("Mesh.MeshSizeMax", 0.2)
        arc = gmsh.model.occ.addCircle(0, 0, 0, 0.5, -1, 0, 0.0025)
        gmsh.model.occ.addPoint(9, 0, 0); gmsh.model.occ.synchronize()    # the model is large, so its size is
        gmsh.model.mesh.generate(1)
        @test length(gmsh.model.mesh.getElements(1, arc)[2][1]) == 1
        @test isempty(gmsh.model.mesh.getNodes(1, arc)[1])
    finally
        gmsh.finalize()
    end
end
end
