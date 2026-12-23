# Mesh.Algorithm 7, BAMG: sizes that depend on the direction. The numbers of
# Lines and triangles are Gmsh 4.15.2's.
module BamgSurfaces
using Test, Tessella, LinearAlgebra
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ

function session(f; options...)
    A.initialize()
    try
        A.option("General.Terminal", 0); A.option("Mesh.Algorithm", 7)
        foreach(((k, v),) -> A.option("Mesh.$k", v), options)
        f()
    finally
        A.finalize()
    end
end
function background(m11, m22)
    field = A.mesh.field.add("MathEvalAniso")
    for (name, value) in ("M11" => m11, "M22" => m22, "M33" => "25", "M12" => "0", "M13" => "0", "M23" => "0")
        A.mesh.field.set_string(field, name, value)
    end
    A.mesh.field.set_as_background_mesh(field)
end
points() = Dict(zip(A.mesh.get_nodes()[1], eachcol(reshape(A.mesh.get_nodes()[2], 3, :))))
sides(cells) = Set(minmax(c[i], c[mod1(i + 1, length(c))]) for c in cells for i in eachindex(c))

function ruled()
    for (i, p) in enumerate(((0, 0, 0), (1, 0, .3), (1, 1, 0), (0, 1, .3))); A.model.geo.add_point(p..., 1., i); end
    for i in 1:4; A.model.geo.add_line(i, i % 4 + 1, i); end
    A.model.geo.add_curve_loop([1, 2, 3, 4], 1); A.model.geo.add_surface_filling([1], 1); A.model.geo.synchronize()
end
flat(build) = () -> (build(); occ.synchronize())
patch() = occ.extrude([(1, occ.add_circle(0, 0, 0, 1; angle1 = 0, angle2 = 1.2))], 0, 0, 2)
annulus() = (occ.add_disk(0, 0, 0, 1, 1); occ.add_disk(0, 0, 0, .5, .5); occ.cut([(2, 1)], [(2, 2)]))

@testset "a size of 0.02 along x and 0.2 along y: $name" for (name, build, lines, cells) in [
        ("square", flat(() -> occ.add_rectangle(0, 0, 0, 1, 1)), 110, 588),
        ("disk", flat(() -> occ.add_disk(0, 0, 0, 1, 1)), 204, 1798),
        ("ring", flat(annulus), 306, 1396), ("cylinder patch", flat(patch), 86, 740), ("ruled", ruled, 114, 586)]
    session() do
        build(); A.mesh.set_size(A.model.get_entities(0), 1.)
        background("2500", "25"); A.mesh.generate(2)
        @test sum(length, A.mesh.get_elements(1)[2]) == lines
        triangles = collect(eachcol(reshape(A.mesh.get_elements_by_type(2)[2], 3, :)))
        @test length(triangles) ≈ cells rtol = .06
        x = points()
        # in the metric, nearly all edges have a length near one
        lengths = [norm((x[a] - x[b]) .* (50, 5, 5)) for (a, b) in sides(triangles)]
        @test count(l -> .5 < l < 1.6, lengths) > .95length(lengths) && maximum(lengths) < 2.5
    end
end

# A face whose chart has a seam, where Gmsh's BAMG fails, a trimmed one, and a loft.
@testset "OpenCASCADE faces" begin
    cylinder() = occ.add_cylinder(0, 0, 0, 0, 0, 2, 1.5)
    trimmed() = occ.cut([(3, cylinder())], [(3, occ.add_box(-5, -5, 1, 10, 10, 10))])
    loft() = occ.add_thru_sections([occ.add_curve_loop([occ.add_circle(0, 0, z, r)]) for (z, r) in ((0, 1), (2, .5))])
    for (build, radius, height) in ((cylinder, z -> 1.5, 2), (trimmed, z -> 1.5, 1), (loft, z -> 1 - z / 4, 2))
        session() do
            build(); occ.synchronize(); background("16", "16"); A.mesh.generate(3)
            wall = only(t for (_, t) in A.model.get_entities(2) if A.model.get_type(2, t) != "Plane")
            nodes = reshape(A.mesh.get_nodes(2, wall, true)[2], 3, :)
            @test all(p -> abs(hypot(p[1], p[2]) - radius(p[3])) < 1e-7 && -1e-9 < p[3] < height + 1e-9, eachcol(nodes))
            volume = sum(A.mesh.get_element_qualities(A.mesh.get_elements(3)[2][1], "volume"))
            @test volume ≈ pi * height * (radius(0)^2 + radius(0) * radius(height) + radius(height)^2) / 3 rtol = .05
        end
    end
end

@testset "recombination $algorithm of a $name" for algorithm in 0:3,
        (name, build) in (("square", flat(() -> occ.add_rectangle(0, 0, 0, 1, 1))), ("ruled patch", ruled))
    session(; RecombineAll = 1, RecombinationAlgorithm = algorithm) do
        build()
        foreach(((_, c),) -> A.mesh.set_transfinite_curve(c, 7), A.model.get_entities(1))
        background("100", "9"); A.mesh.generate(2)
        kinds, tags, nodes = A.mesh.get_elements(2)
        @test 3 in kinds && (algorithm in (2, 3)) <= (kinds == [3])
        @test all(>(0), A.mesh.get_element_qualities(reduce(vcat, tags), "minSICN"))
        cells = [c for (k, n) in zip(kinds, nodes) for c in eachcol(reshape(n, k + 1, :))]
        given = sides(eachcol(reshape(A.mesh.get_elements_by_type(1)[2], 2, :)))
        @test length(given) == 24 && given ⊆ sides(cells)
        name == "square" && @test sum(A.mesh.get_element_qualities(reduce(vcat, tags), "volume")) ≈ 1
    end
end

@testset ".geo" begin
    mktempdir() do folder
        path = joinpath(folder, "cylinder.geo")
        write(path, """
            SetFactory("OpenCASCADE"); Cylinder(1) = {0,0,0, 0,0,2, 1.5}; Mesh.Algorithm = 7;
            Field[1] = MathEvalAniso; Field[1].M11 = 16; Field[1].M22 = 16; Field[1].M33 = 1;
            Field[1].M12 = 0; Field[1].M13 = 0; Field[1].M23 = 0;
            Background Field = 1; Mesh 2;""")
        run = execute_geo(path)
        @test run.msg_error_count == 0 && validate(run.mesh).ok && size(run.mesh.tris, 2) > 500
    end
end

# The Tessella call with a bound on the edges, on a tilted square.
const ORIGIN = [2., -1., 3.]
const BASIS = [1. 0.; 0. .6; 0. .8]
function tilted(; lines = 5, hole = false)
    model = GeoModel()
    square(a, b) = ((a, a), (b, a), (b, b), (a, b))
    loops = map(hole ? (square(0, 1), square(.25, .75)) : (square(0, 1),)) do corners
        p = [add_point!(model, (ORIGIN + BASIS * collect(c))...; mesh_size = .5) for c in corners]
        curves = [add_line!(model, p[i], p[mod1(i + 1, 4)]) for i in 1:4]
        foreach(c -> M.set_transfinite_curve!(model, c, lines + 1), curves)
        add_curve_loop!(model, curves)
    end
    return model, add_plane_surface!(model, loops)
end
cells(mesh) = [c for block in mesh.blocks for c in eachcol(block.nodes)]
cells(mesh::Tessella.Mesh) = collect(eachcol(mesh.tris))
longest(mesh, metric) = maximum(sides(cells(mesh))) do (a, b)
    p, q = mesh.coords[:, a], mesh.coords[:, b]
    maximum(x -> sqrt(dot(q - p, metric(x), q - p)), (p, q, (p + q) / 2))
end
area(mesh) = sum(norm(cross(mesh.coords[:, c[2]] - mesh.coords[:, c[1]], mesh.coords[:, c[3]] - mesh.coords[:, c[1]])) / 2 for c in cells(mesh))

@testset "a bound on the edges" begin
    graded = MathEvalAnisoField(m11 = "4+12*(x-2)", m22 = "1", m33 = "1")
    sheared = MathEvalAnisoField(m11 = "40", m22 = "20", m33 = "30", m12 = "5", m13 = "2.5", m23 = "4")
    for (field, metric) in ((graded, x -> Diagonal([4 + 12(x[1] - 2), 1, 1])),
                            (sheared, x -> [40 5 2.5; 5 20 4; 2.5 4 30])), hole in (false, true), bound in (.9, 2.)
        model, tag = tilted(; hole, lines = 8)
        before = deepcopy(model)
        mesh = mesh_model_surface(model, tag, field; max_metric_edge = bound)
        @test validate(mesh).ok && longest(mesh, metric) <= bound * (1 + 1e-12)
        @test area(mesh) ≈ (hole ? .75 : 1) && length(cells(mesh)) < 400 / bound^2 + 100
        @test all(p -> abs(p[3] - 3 - 4 / 3 * (p[2] + 1)) < 1e-12, eachcol(mesh.coords))
        @test isempty(before.curve_params) == isempty(model.curve_params) && model.meshing.algorithm_2d == before.meshing.algorithm_2d
        @test mesh.coords == mesh_model_surface(model, tag, field; max_metric_edge = bound).coords
    end
    # with full quads the quadrangles' sides obey the bound's own Lines
    model, tag = tilted(; lines = 6)
    model.meshing.recombine[(2, tag)] = 45.; model.meshing.recombine_algo = 2
    mesh = mesh_model_surface(model, tag, sheared; max_metric_edge = 1.2)
    @test validate(mesh).ok && all(c -> length(c) == 4, cells(mesh))
    # refusals
    model, tag = tilted()
    refuse(field; options...) = @test_throws ArgumentError mesh_model_surface(model, tag, field; options...)
    refuse(graded; max_metric_edge = 0); refuse(graded; max_metric_edge = true)
    refuse(graded; max_metric_edge = .5)                           # the given Lines are longer
    refuse(graded; max_nodes = 15); refuse(graded; max_nodes = 21, max_metric_edge = .81)
    refuse(graded; max_triangles = 18)
    refuse(MathEvalAnisoField(m11 = "1", m22 = "-1", m33 = "1"))
    M.set_transfinite_surface!(model, tag); refuse(graded)
end
end
