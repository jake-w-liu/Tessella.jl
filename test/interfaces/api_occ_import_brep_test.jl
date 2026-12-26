# `model.occ.import_shapes` of BREP files. The fixtures were written with
# OpenCASCADE: `analytic` holds a unit box, a cylinder (r = 0.5, h = 2), a
# frustum (1 to 0.4, h = 2), a unit sphere and a torus (1, 0.25). Counts, boxes
# and projections are Gmsh 4.15.2's, measures closed forms.
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
file(name) = joinpath(@__DIR__, "..", "fixtures", "brep_native_$name.brep")
load(path; o...) = (fresh(); out = occ.import_shapes(path; o...); occ.synchronize(); out)
counts() = [length(A.model.get_entities(d)) for d in 0:3]
value(d, t, uv...) = A.model.get_value(d, t, Float64[uv...])
bounds(d, t) = A.model.get_parametrization_bounds(d, t)
mass(d, t) = occ.get_mass(d, t)
box(d, t) = collect(A.model.get_bounding_box(d, t))
model() = A._with_model(identity)
# a file's text, edited, with another shape as its root
function edited(name, edits...)
    text = replace(read(name, String), "\r\n" => "\n", edits...)
    path = joinpath(mktempdir(), "edited.brep"); write(path, text)
    return path
end
root(n) = r"\+\d+ 0\s*$" => "+$n 0\n"

# Every edge's pcurve on every face gives the edge's points.
function traces_agree()
    return all(A.model.get_entities(2)) do (_, f)
        all(A.model.get_adjacencies(2, f)[2]) do c
            lo, hi = only.(bounds(1, c))
            all(range(lo, hi; length=5)) do t
                uv = [A.model.reparametrize_on_surface(1, c, [t], f, side) for side in (0, 1)]
                all(norm(A.model.get_value(2, f, x) - value(1, c, t)) < 2e-7 for x in uv)
            end
        end
    end
end

function sized(h, algorithm)
    A.option("Mesh.MeshSizeMin", h); A.option("Mesh.MeshSizeMax", h); A.option("Mesh.Algorithm", algorithm)
end
triples(cells) = collect(Iterators.partition(cells, 3))
function nodes()
    tags, xyz, _ = A.mesh.get_nodes()
    return Dict(t => xyz[3i-2:3i] for (i, t) in enumerate(tags))
end
# The triangles of all surfaces form a valid mesh without self-intersections
# and their nodes lie at their parameters. Returns the Euler number, the
# edges of a single triangle, the enclosed volume and the longest edge.
function surface_mesh(; thick=true)
    p = nodes(); index = Dict(t => i for (i, t) in enumerate(keys(p)))
    kinds, _, cells = A.mesh.get_elements(2)
    @test kinds == [2]
    triangles = triples(only(cells))
    mesh = Tessella.Mesh(reduce(hcat, values(p)); tris=Int32[index[t[k]] for k in 1:3, t in triangles])
    @test Tessella.validate(mesh).ok
    @test !thick || M._plc_self_intersection3(mesh) === nothing
    for (_, f) in A.model.get_entities(2)
        _, xyz, uv = A.mesh.get_nodes(2, f)
        @test A.model.get_value(2, f, uv) ≈ xyz atol = 2e-12
    end
    uses = Dict{Any,Int}()
    for (a, b, c) in triangles, e in ((a, b), (b, c), (c, a))
        uses[minmax(e...)] = get(uses, minmax(e...), 0) + 1
    end
    @test all(<=(2), values(uses))
    return (euler=length(p) - length(uses) + length(triangles), rim=Set(e for (e, n) in uses if n == 1),
        volume=sum(dot(p[a], cross(p[b], p[c])) for (a, b, c) in triangles) / 6, longest=maximum(norm(p[a] - p[b]) for (a, b) in keys(uses)))
end
# positive tetrahedra whose boundary is the surface mesh; returns their volume
function volume_mesh()
    p = nodes()
    kinds, _, cells = A.mesh.get_elements(3)
    @test kinds == [4]
    volumes, uses = Float64[], Dict{Any,Int}()
    for t in Iterators.partition(only(cells), 4)
        push!(volumes, dot(p[t[2]] - p[t[1]], cross(p[t[3]] - p[t[1]], p[t[4]] - p[t[1]])) / 6)
        for k in 1:4
            f = sort(t[setdiff(1:4, k)]); uses[f] = get(uses, f, 0) + 1
        end
    end
    @test all(>(0), volumes)
    @test Set(f for (f, n) in uses if n == 1) == Set(sort(t) for t in triples(only(A.mesh.get_elements(2)[3])))
    return sum(volumes)
end
lines() = Set(minmax(l...) for c in A.mesh.get_elements(1)[3] for l in Iterators.partition(c, 2))
# a mesh of dimension `d` over the curves' mesh keeps its nodes and lines
function mesh_over_curves(d)
    A.option("Mesh.MeshOnlyEmpty", 1); A.mesh.generate(1)
    p, l = nodes(), lines()
    A.mesh.generate(d)
    q = nodes()
    @test all(q[t] == x for (t, x) in p) && lines() == l
    return l
end

@testset "analytic solids" begin
    out = load(file("analytic"))
    @test out == [(3, t) for t in 1:5] && counts() == [15, 23, 14, 5]
    @test [mass(e...) for e in out] ≈ [1, π / 2, 2π * 1.56 / 3, 4π / 3, π^2 / 8] rtol = 1e-8
    @test traces_agree()
    occ.remove(out[2:end], true); occ.synchronize()
    @test counts() == [8, 12, 6, 1]
    sized(2, 6); A.mesh.generate(3)
    @test volume_mesh() ≈ 1 rtol = 1e-10
    # The seam of the cylinder is rounded by the writer.
    @test load(edited(file("analytic"), root(31))) == [(3, 1)]
    sized(0.8, 1); mesh_over_curves(2)
    @test surface_mesh().euler == 2
    # any file name, when the format is given
    path = joinpath(mktempdir(), "renamed.dat"); cp(joinpath(@__DIR__, "..", "fixtures", "half_cyl.brep"), path)
    @test load(path; format="brep") == [(3, 1)] && counts() == [4, 6, 4, 1]
    @test mass(3, 1) ≈ 2π rtol = 1e-9
    @test traces_agree()
end

@testset "faces and their pcurves" begin
    for sign in (1, -1)
        path = sign == 1 ? file("plane") : edited(file("plane"), r"\+1 0\s*$" => "-1 0\n")
        @test load(path) == [(2, 1)]
        @test A.model.get_normal(1, [0.5, 0.5]) ≈ [0, 0, sign]
        @test mass(2, 1) ≈ 1 rtol = 1e-12
        @test traces_agree()
    end
    load(file("nonlinear_pcurve"))
    @test traces_agree()
    @test mass(2, 1) ≈ 1 rtol = 1e-12
    # a pcurve around a cylinder stays on one branch of the angle
    load(file("nonlinear_cylinder"))
    @test traces_agree()
    face = model().surface_geometry[1]
    rim = only(c for (c, pc) in face.pcurves if A.model.get_type(1, c) == "Circle" && hasproperty(pc.fwd, :brep_inverse2d))
    lo, hi = only.(bounds(1, rim))
    @test [M._occ_pcurve_d0(face.pcurves[rim].fwd, t)[1] for t in range(lo, hi; length=21)] ≈ range(0, 2π; length=21) atol = 2e-10
    # a plane face whose edge is part of a longer curve
    load(file("trimmed_planar_curve"))
    @test value(1, 1, 0.5) ≈ [0.5, -0.1, 0] atol = 1e-14
    @test mass(2, 1) ≈ 16 / 15 rtol = 1e-12
    sized(0.5, 1); A.mesh.generate(2)
    @test all(p[3] == 0 for p in values(nodes())) && surface_mesh().euler == 1
end

# _multiBind stops after the first dimension that has shapes.
@testset "highestDimOnly" begin
    for (name, all) in (("spline", [20, 6, 1, 0]), ("extrusion", [5, 4, 1, 0]))
        @test load(file(name)) == [(2, 1)] && counts() == [4, 4, 1, 0]
        load(file(name); highestDimOnly=false)
        @test counts() == all
    end
    # with the free rational and periodic curves
    out = load(file("spline"); highestDimOnly=false)
    @test filter(e -> e[1] == 2, out) == [(2, 1)]
    middles = [value(1, c, sum(bounds(1, c))[1] / 2) for (_, c) in A.model.get_entities(1)]
    @test any(isapprox([1, 0.8235294117647058, 0]), middles) && any(isapprox([5, 2, 0]), middles)
    @test traces_agree()
    @test value(2, 1, 0.5, 0.5) ≈ [1, 1, 1.1025641025641026] rtol = 1e-12
    occ.translate([(2, 1)], 2, 3, 4); occ.synchronize()
    @test traces_agree()
    @test value(2, 1, 0.5, 0.5) ≈ [3, 4, 5.1025641025641026] rtol = 1e-12
    load(file("extrusion"))
    @test traces_agree()
    @test value(2, 1, 0.25, -0.75) ≈ [0.5, 0.375, 0.75] rtol = 1e-12
    occ.mirror([(2, 1)], 1, 0, 0, 0); occ.synchronize()
    @test traces_agree()
    @test value(2, 1, 0.25, -0.75) ≈ [-0.5, 0.375, 0.75] rtol = 1e-12
end

# OCCFace reports the box of the face's pcurves and projects onto it.
@testset "a trimmed B-spline face from $name" for name in ("brep_native_trimmed_bspline.brep", "occ_step_trimmed_bspline.step")
    @test load(joinpath(@__DIR__, "..", "fixtures", name)) == [(2, 1)]
    @test vcat(bounds(2, 1)...) ≈ [1, 1, 2, 2] ./ 3 atol = 1e-9
    for (q, p) in (([0.5, 0.5, 1], [0.99999999, 0.99999999, 0]), ([1.5, 1.5, 1], [1.5, 1.5, 0]), ([2.9, 1.5, 0.3], [2.00000001, 1.5, 0]))
        @test first(A.model.get_closest_point(2, 1, q)) ≈ p atol = 1e-8
    end
    @test mass(2, 1) ≈ 1 rtol = 1e-11
end

function brep(locations, shapes; vertex="1 2 3")
    path = joinpath(mktempdir(), "vertex.brep")
    write(path, "CASCADE Topology V1, (c) Matra-Datavision\nLocations $(length(locations))\n" * join(locations) *
        "Curve2ds 0\nCurves 0\nPolygon3D 0\nPolygonOnTriangulations 0\nSurfaces 0\nTriangulations 0\n" *
        "TShapes $(1 + length(shapes))\nVe\n1e-7\n$vertex\n0 0\n0101101\n*\n" * join("Co\n1100000\n$s *\n" for s in shapes) * "+1 0\n")
    return path
end
@testset "locations" begin
    here = "1\n1 0 0 0\n0 1 0 0\n0 0 1 0\n"
    # instances differ by their location's identity, not by its value
    for (locations, children, n) in (([here, here], "+2 1 +2 2", 2), ([here], "+2 1 +2 1", 1), ([here], "+2 0 +2 1", 2))
        out = load(brep(locations, [children]); highestDimOnly=false)
        @test length(out) == 2 && length(unique(out)) == n == counts()[1]
        @test all(value(e...) ≈ [1, 2, 3] for e in out)
    end
    load(brep(["1\n1e-200 0 0 0\n0 1e-200 0 0\n0 0 1e-200 0\n"], ["+2 1"]; vertex="1e200 0 0"))
    @test value(0, 1) ≈ [1, 0, 0] rtol = 1e-12
    # `2 1 1 2 1 0` is L2·L1: a quarter turn, then 10 along x
    load(brep(["1\n0 -1 0 0\n1 0 0 0\n0 0 1 0\n", "1\n1 0 0 10\n0 1 0 0\n0 0 1 0\n", "2 1 1 2 1 0\n"], ["+2 3"]; vertex="1 0 0"))
    @test value(0, 1) ≈ [10, 1, 0] atol = 1e-12
end

@testset "malformed files change nothing" begin
    fresh()
    occ.add_point(2, 3, 4)
    kernel = model().occ_kernel; before = deepcopy(kernel)
    half = joinpath(@__DIR__, "..", "fixtures", "half_cyl.brep")
    # nested compounds, each with the next one twice
    nested = brep([], ["+$(202 - k) 0 +$(202 - k) 0" for k in 200:-1:1])
    for path in (edited(half, r"(?s).*" => "not a BREP file"), edited(half, r"(?s)TShapes 21.*" => "TShapes 21\n"),
                 edited(half, "TShapes 21" => "TShapes 2147483647"), edited(half, "Curve2ds 13" => "Curve2ds 2147483647"), nested)
        @test_throws ArgumentError occ.import_shapes(path; highestDimOnly=false)
        @test kernel == before
    end
end

# value and first derivative; the public second one is Gmsh's 1e-3 difference
# of first derivatives
function check_curve(c, p, dp; tol=3e-14)
    lo, hi = only.(bounds(1, c))
    for t in lo .+ (hi - lo) .* (0, 0.13, 0.37, 0.79, 1)
        @test value(1, c, t) ≈ p(t) atol = tol
        @test A.model.get_derivative(1, c, [t]) ≈ dp(t) atol = 10tol
        a, b = t - 1e-3 <= lo ? t : t - 1e-3, t + 1e-3 >= hi ? t : t + 1e-3
        @test A.model.get_second_derivative(1, c, [t]) ≈ (dp(b) - dp(a)) / (b - a) atol = 2e-11
    end
end
helix(t) = [cos(2π * t), sin(2π * t), t]
dhelix(t) = [-2π * sin(2π * t), 2π * cos(2π * t), 1]
hyperbola(t) = [2cosh(t), sinh(t), 0]
dhyperbola(t) = [2sinh(t), cosh(t), 0]
# lengths by 60-digit integration; edges with only a pcurve have no type
const CURVES = (("pcurve_edge_plane", t -> [t^2, t, 0], t -> [2t, 1, 0], t -> [2, 0, 0], (0, 1), "Unknown", sqrt(5) / 2 + asinh(2) / 4, [0, 0, 0.25]),
    ("pcurve_edge_helix", helix, dhelix, t -> [-4π^2 * cos(2π * t), -4π^2 * sin(2π * t), 0], (0, 1), "Unknown", sqrt(4π^2 + 1), 0.1 .* [cos(0.6π), sin(0.6π), 0]),
    ("hyperbola", hyperbola, dhyperbola, hyperbola, (-0.7, 0.8), "Hyperbola", 2.0951434453736510, [0, 0, 0.4]))

@testset "edge: $name" for (name, p, dp, ddp, (lo, hi), type, len, off) in CURVES
    @test load(file(name)) == [(1, 1)]
    @test counts() == [2, 1, 0, 0] && A.model.get_type(1, 1) == type
    @test bounds(1, 1) == ([lo], [hi])
    check_curve(1, p, dp; tol=name == "hyperbola" ? 3e-14 : 2e-14)
    curve = model().curve_geometry[1]
    d2 = name == "hyperbola" ? t -> M._model_occ_curve_d2(curve.curve, t) : t -> M._occ_brep_edge_d2(curve, t)
    @test all(isapprox(collect(d2(t)[3]), ddp(t); atol=name == "hyperbola" ? 3e-14 : 1e-12) for t in Float64[lo, 0.13, 0.37, hi])
    @test mass(1, 1) ≈ len rtol = 1e-11
    b = box(1, 1)
    @test b == collect(occ.get_bounding_box(1, 1))
    @test all(all(b[1:3] .- 1e-14 .<= p(t) .<= b[4:6] .+ 1e-14) for t in range(lo, hi; length=101))
    foot, t = A.model.get_closest_point(1, 1, p(0.3) + off)
    @test foot ≈ p(0.3) atol = 3e-10
    @test only(t) ≈ 0.3 atol = 3e-10
    # an affine image keeps the parameter, also without its source
    @test occ.copy([(1, 1)]) == [(1, 2)]
    occ.translate([(1, 2)], 3, -2, 1); occ.dilate([(1, 2)], 0, 0, 0, 2, 3, 4); occ.mirror([(1, 2)], 1, 0, 0, 0)
    occ.synchronize()
    q(t) = [-2, 3, 4] .* (p(t) + [3, -2, 1])
    check_curve(2, q, t -> [-2, 3, 4] .* dp(t); tol=2e-13)
    @test value(1, 1, 0.3) ≈ p(0.3) atol = 3e-14
    b = box(1, 2)
    @test all(all(b[1:3] .<= q(t) .<= b[4:6]) for t in range(lo, hi; length=101))
    occ.remove([(1, 1)], true); occ.synchronize()
    @test value(1, 2, 0.3) ≈ q(0.3) atol = 2e-13
    sized(0.4, 6); A.mesh.generate(1)
    _, xyz, t = A.mesh.get_nodes(1, 2)
    @test !isempty(t)
    @test A.model.get_value(1, 2, t) ≈ xyz atol = 2e-12
    x = nodes()
    @test maximum(norm(x[a] - x[b]) for (a, b) in lines()) <= 0.4 + 1e-9
end

@testset "affine images whose product overflows" begin
    surface = (kind=2, center=(0.0, 0.0, 0.0), axis=(0.0, 0.0, 1.0), X=(1.0, 0.0, 0.0), Y=(0.0, 1.0, 0.0), a=1e-200, b=0.0)
    pcurve = (kind=6, degree=1, periodic=false, poles=[(0.0, 0.0), (2π, 1e-200)], weights=[1.0, 1.0], knots=[0.0, 0.0, 1.0, 1.0])
    linear = (1e200, 0.0, 0.0, 0.0, 1e200, 0.0, 0.0, 0.0, 1e200)
    transform = M._AffineTransform(linear, (0.0, 0.0, 0.0), NTuple{16,Float64}[], (; linear, loc=(0.0, 0.0, 0.0)))
    image = M._occ_brep_trace_curve(surface, pcurve, 0.0, 1.0, "test").curve
    for _ in 1:2
        image = M._model_occ_transform_nurbs_curve(image, transform, "test")
    end
    for (d, expected, tol) in zip(M._model_occ_curve_d2(image, 0.25), ([0, 1, 0.25], [-2π, 0, 1], [0, -4π^2, 0]), (1e-13, 1e-12, 1e-11))
        @test collect(d) ./ 1e200 ≈ expected atol = tol
    end
end

@testset "solids with an edge that has only pcurves" begin
    @test load(file("pcurve_edge_box")) == [(3, 1)]
    @test counts() == [8, 12, 6, 1] && A.model.get_type(1, 1) == "Unknown"
    @test mass(3, 1) ≈ 1 atol = 1e-12
    sized(2, 1); mesh_over_curves(3)
    @test volume_mesh() ≈ 1 rtol = 1e-12
    @test load(file("pcurve_edge_cylinder")) == [(3, 1)]
    @test counts() == [2, 3, 3, 1] && A.model.get_type(1, 1) == "Unknown"
    @test mass(3, 1) ≈ π / 2 rtol = 1e-12
    @test all(isapprox(value(1, 1, t), [3 + 0.5cos(t), 0.5sin(t), 2]; atol=2e-14) for t in (0.2, 1.7, 5.4))
    sized(0.8, 1); mesh_over_curves(2)
    @test length(A.mesh.get_nodes(1, 1)[3]) == length(A.mesh.get_nodes(1, 1)[1]) >= 2
    @test surface_mesh().euler == 2
end

# u of the rational quadratic that replaces a hyperbolic arc on [-0.7, 0.8]
function rational(t, w=1.5, q=tanh(w / 4))
    z = (2 * (t + 0.7) / w - 1) * q
    return 0.05 + 2atanh(z), 4q / (w * (1 - z^2))
end
@testset "hyperbolas: measures and conversion" begin
    load(file("hyperbola"))
    @test collect(occ.get_center_of_mass(1, 1)) ≈ [2.2394755927147707789, 0.082357717432982042789, 0] atol = 2e-11
    @test occ.get_matrix_of_inertia(1, 1) ≈ [0.53663981426191689839, -0.06121953968636170811, 0, -0.06121953968636170811,
        0.07630662726709414076, 0, 0, 0, 0.61294644152901103915] rtol = 1e-10
    @test box(1, 1) ≈ [2, sinh(-0.7), 0, 2cosh(0.8), sinh(0.8), 0] .+ 1e-7 .* [-1, -1, -1, 1, 1, 1] atol = 1e-14
    occ.convert_to_nurbs([(1, 1)]); occ.synchronize()
    @test A.model.get_type(1, 1) == "BSpline" && bounds(1, 1) == ([-0.7], [0.8])
    @test value(1, 1, 0.21) ≈ [2.0414317239075026, 0.20459929336141333, 0] atol = 3e-14          # Gmsh
    @test A.model.get_derivative(1, 1, [0.21]) ≈ [0.3933371162572466, 0.9811505872352092, 0] atol = 3e-14
    check_curve(1, t -> hyperbola(rational(t)[1]), t -> dhyperbola(rational(t)[1]) * rational(t)[2]; tol=5e-14)
    for s in (-0.6, 0.21, 0.5)
        foot, _ = A.model.get_closest_point(1, 1, hyperbola(s))
        @test foot ≈ hyperbola(s) atol = 1e-14
    end
end

@testset "hyperbolas: an extruded face" begin
    @test load(file("hyperbola_extrusion")) == [(2, 1)] && counts() == [4, 4, 1, 0]
    for (u, v) in ((-0.7, 0), (-0.13, 0.3), (0.35, 0.7), (0.8, 1))
        @test value(2, 1, u, v) ≈ hyperbola(u) + [0, 0, v] atol = 3e-13
        @test A.model.get_derivative(2, 1, Float64[u, v]) ≈ [dhyperbola(u); 0; 0; 1] atol = 3e-13
        @test A.model.get_second_derivative(2, 1, Float64[u, v]) ≈ [hyperbola(u); zeros(6)] atol = 6e-12
    end
    sized(0.6, 1)
    curves = mesh_over_curves(2)
    @test surface_mesh().rim == curves
    # Converting one edge clears its mesh and its face's, and nothing else.
    kept = A.mesh.get_nodes(1, 3, true), A.mesh.get_elements(1, 3)
    held = value(2, 1, 0.21, 0.3)
    occ.convert_to_nurbs([(1, 1)]); occ.synchronize()
    @test A.model.get_type(1, 1) == "BSpline" && value(2, 1, 0.21, 0.3) == held
    @test traces_agree()
    @test isempty(A.mesh.get_elements(1, 1)[1]) && isempty(A.mesh.get_elements(2, 1)[1])
    @test (A.mesh.get_nodes(1, 3, true), A.mesh.get_elements(1, 3)) == kept
    A.mesh.generate(2)                                 # still over the kept curve
    @test A.mesh.get_nodes(1, 3, true)[2:3] == kept[1][2:3]
    @test surface_mesh().rim == lines()
    occ.convert_to_nurbs([(2, 1)]); occ.synchronize()
    @test A.model.get_type(2, 1) == "BSpline surface"
    @test all(A.model.get_type(1, c) == "BSpline" for c in 1:4) && traces_agree()
    @test value(2, 1, 0.21, 0.3) ≈ [2.0414317239075026, 0.20459929336141333, 0.3] atol = 4e-14
    @test A.model.get_derivative(2, 1, [0.21, 0.3]) ≈ [0.393337116257247, 0.981150587235209, 0, 0, 0, 1] atol = 5e-14
    A.mesh.generate(2)
    @test surface_mesh().rim == lines()
end

@testset "conversion and other meshes" begin
    load(file("hyperbola"))
    other = occ.add_line(occ.add_point(10, 0, 0), occ.add_point(11, 0, 0)); occ.synchronize()
    # added by hand, without a generated mesh
    A.mesh.add_nodes(1, 1, UInt64[101], hyperbola(0.21), [0.21]); A.mesh.add_nodes(1, other, UInt64[201], [10.5, 0, 0], [0.5])
    kept = A.mesh.get_nodes(1, other)
    pending = (0, occ.add_point(20, 0, 0))
    occ.convert_to_nurbs([(1, 1)])
    @test pending ∉ A.model.get_entities(0)            # not published by the conversion
    occ.synchronize()
    @test pending ∈ A.model.get_entities(0)
    @test A.mesh.get_nodes()[1] == [201] && A.mesh.get_nodes(1, other) == kept
    load(file("hyperbola"))
    other = occ.add_line(occ.add_point(10, 0, 0), occ.add_point(11, 0, 0)); occ.synchronize()
    sized(0.6, 1); A.mesh.generate(1)
    kept, all = (A.mesh.get_nodes(1, other, true), A.mesh.get_elements(1, other)), A.mesh.get_nodes()
    @test_throws ArgumentError occ.convert_to_nurbs([(1, 999)])
    @test A.mesh.get_nodes() == all
    occ.convert_to_nurbs([(1, 1)]); occ.synchronize()
    @test (A.mesh.get_nodes(1, other, true), A.mesh.get_elements(1, other)) == kept
    @test Set(A.mesh.get_nodes()[1]) == Set(kept[1][1])
    # after a cleared mesh the replaced curve counts as empty again
    A.mesh.generate(1); A.mesh.clear()
    occ.convert_to_nurbs([(1, 1)]); occ.synchronize()
    A.option("Mesh.MeshOnlyEmpty", 1); A.mesh.generate(1)
    _, xyz, t = A.mesh.get_nodes(1, 1)
    @test !isempty(t)
    @test A.model.get_value(1, 1, t) ≈ xyz atol = 3e-12
end

# Faces without wires, on their surface's whole parameter range: one surface,
# no curves or points. All nodes belong to the surface.
closed() = M._occ_natural_surface_closed(model().surface_geometry[1])
# As Gmsh does, a face divides an edge above 1.4 (MeshAdapt) or 1.5 (BAMG) sizes.
const LONGEST = 1.5
own_nodes() = length(A.mesh.get_nodes(2, 1)[1]) == length(A.mesh.get_nodes()[1])
@testset "natural face: $name, Mesh.Algorithm $algorithm" for (name, algorithm, h, area, euler, change, limits, image) in (
        ("sphere", 1, 1, 4π, 2, nothing, [-1, -1, -1, 1, 1, 1], nothing),
        ("torus", 6, 1, π^2, 0, nothing, [-1.25, -1.25, -0.25, 1.25, 1.25, 0.25], nothing),
        ("torus_shifted", 1, 1, π^2, 0, nothing, nothing, nothing),
        ("plane", 7, 1, 6, 1, () -> occ.dilate([(2, 1)], 0, 0, 0, 2, 3, 4), [0, 0, 0, 2, 3, 0], p -> p .* [2, 3, 4]),
        ("bspline", 1, 1, 1.0158281995745169, 1, () -> occ.mirror([(2, 1)], 1, 0, 0, 0), [-1, 0, 0, 0, 1, 0.3], p -> p .* [-1, 1, 1]))
    @test load(file("natural_$name")) == [(2, 1)] && counts() == [0, 0, 1, 0]
    before = value(2, 1, 0.3, 0.7)
    change === nothing || (change(); occ.synchronize())
    image === nothing || @test value(2, 1, 0.3, 0.7) ≈ image(before) rtol = 1e-12
    name == "torus_shifted" && @test vcat(collect.(bounds(2, 1))...) ≈ [π / 3, 0, π / 3 + 2π, 2π] rtol = 1e-12
    @test mass(2, 1) ≈ area rtol = name == "bspline" ? 1e-10 : 1e-12
    limits === nothing || @test box(2, 1) ≈ limits atol = 1e-6
    @test closed() == (euler != 1)
    sized(h, algorithm); A.mesh.generate(2)
    # Algorithm 6 keeps triangles as long as the size, four times the radius of the tube.
    # Whether they cross is up to the last digits: they do on macOS.
    mesh = surface_mesh(; thick=algorithm != 6)
    @test mesh.euler == euler && own_nodes()
    @test isempty(mesh.rim) == closed()
    # the rim is one loop, or several
    @test all(n -> count(e -> n in e, mesh.rim) == 2, Iterators.flatten(mesh.rim))
    algorithm == 6 || @test mesh.longest <= LONGEST
    name == "torus_shifted" && @test mesh.longest > 0.7        # not refined by the shift
end

@testset "natural faces: copies and rejected maps" begin
    load(file("natural_sphere"))
    before = value(2, 1, 0.4, 0.2)
    @test occ.copy([(2, 1)]) == [(2, 2)]
    occ.translate([(2, 2)], 3, 2, 1); occ.dilate([(2, 2)], 3, 2, 1, 2, 2, 2); occ.synchronize()
    @test value(2, 1, 0.4, 0.2) ≈ before rtol = 1e-12
    @test value(2, 2, 0.4, 0.2) ≈ 2before + [3, 2, 1] rtol = 1e-12
    @test mass(2, 2) ≈ 16π rtol = 1e-12
    @test box(2, 2) ≈ [1, 0, -1, 5, 4, 3]
    sized(2, 6); A.mesh.generate(2)
    held = A.mesh.get_nodes(), deepcopy(model().surface_geometry)
    @test_throws ArgumentError occ.dilate([(2, 2)], 0, 0, 0, 2, 1, 1)
    @test (A.mesh.get_nodes(), model().surface_geometry) == held
end

@testset "natural solid: $name" for (name, h, algorithm, volume) in (("sphere", 2, 6, 4π / 3), ("torus", 1, 1, π^2 / 8))
    # the file's shapes are Face, Shell, Solid and Compound
    @test load(edited(file("natural_$name"), r"(?m)^\+4 0[ \t]*$" => "+2 0")) == [(3, 1)]
    @test counts() == [0, 0, 1, 1]
    sized(h, algorithm); A.mesh.generate(3)
    mesh = surface_mesh()
    @test volume_mesh() ≈ mesh.volume rtol = 2e-12
    @test 0 < mesh.volume < volume && isempty(mesh.rim)
end

# A surface of revolution is boxed by its extent, a B-spline by its poles
# (above): the poles reached 2.5 and a box query missed the face.
@testset "a natural surface of revolution" begin
    load(file("natural_revolution"))
    @test box(2, 1) ≈ [-1.25, -1.25, -0.25, 1.25, 1.25, 0.25] atol = 1e-6
    @test A.model.get_entities_in_bounding_box(-1.3, -1.3, -0.3, 1.3, 1.3, 0.3, 2) == [(2, 1)]
    @test all(isapprox(value(2, 1, u, v), [(1 + 0.25cos(v)) * cos(u), (1 + 0.25cos(v)) * sin(u), 0.25sin(v)]; atol=2e-14)
              for (u, v) in ((0.3, 0.7), (2, 3), (5, 4)))
    @test closed()
    occ.convert_to_nurbs([(2, 1)]); occ.synchronize()
    @test closed()
end

@testset "closed B-spline faces: $name" for name in ("weighted_closed", "nonclamped_closed")
    load(file(name))
    geometry = model().surface_geometry[1]
    @test (M._brep_uperiod(geometry), M._brep_vperiod(geometry)) == (1, 0) && closed()
    sized(1, 1); A.mesh.generate(2)
    # The body tapers to a point at both poles, thinner than any element
    # there: Gmsh's mesh of this patch crosses itself too.
    mesh = surface_mesh(; thick=false)
    @test mesh.euler == 2 && isempty(mesh.rim) && mesh.longest <= LONGEST && own_nodes()
end

@testset "faces that only seem closed" begin
    # Rounding far from the origin must not close a patch.
    for x in (0, 1e9, -1e12)
        load(file("natural_bspline"))
        x == 0 || (occ.translate([(2, 1)], x, 0, 0); occ.synchronize())
        geometry = model().surface_geometry[1]
        @test (M._brep_uperiod(geometry), M._brep_vperiod(geometry)) == (0, 0) && !closed()
        @test_throws ArgumentError M._validate_surface_loop(model(), [1], "test")
    end
    # The sides differ by 2²⁰∏(v - j/8), which is zero at nine samples.
    load(file("sampled_seam_gap"))
    gap(v) = norm(value(2, 1, 0, v) - value(2, 1, 1, v))
    @test all(gap(j / 8) < 1e-8 for j in 0:8)
    @test gap(1 / 16) ≈ 30.929946899414062 rtol = 1e-12
    @test M._brep_uperiod(model().surface_geometry[1]) == 0 && !closed()
end

patch(controls, weights, U, V) = (; patch=M._ModelNURBSSurface(:bspline, Tessella.NURBS.NURBSSurface(2, 2, U, V, controls, weights)))
@testset "seams of B-spline patches" begin
    clamped = [0.0, 0, 0, 1, 1, 1]
    # homogeneous sides (1+v) and (2-v) times the same curve
    rational = patch([(0.0, 0.0, 0.0) (1/3, 0.0, 0.0) (1.0, 0.0, 0.0); (0.0, 1.0, 0.0) (0.5, 1.0, 0.0) (1.0, 1.0, 0.0);
                      (0.0, 0.0, 0.0) (2/3, 0.0, 0.0) (1.0, 0.0, 0.0)], [1 1.5 2; 1 1 1; 2 1.5 1], clamped, clamped)
    @test [M._model_nurbs_patch_seam_period(rational, k) for k in 1:2] == [1, 0]
    # sides that average different control points
    ring = ((1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (2.0, 1.0))
    open = patch([j == 2 ? (ring[i]..., 0.0) : (0.0, 0.0, j - 2.0) for i in 1:4, j in 1:3], ones(4, 3), collect(-2.0:4), clamped)
    @test [M._model_nurbs_patch_seam_period(open, k) for k in 1:2] == [2, 0]
end

# p·n is only rounding in a plane through the origin; the quadrature scaled its
# tolerance by those terms and never converged.
@testset "quadrature of a vanishing volume" begin
    controls = [(x, 0.1z, z) for x in (0.0, 0.4, 1.1, 1.5, 2.0), z in (0.0, 0.7, 1.3, 2.0)]
    surface = Tessella.NURBS.NURBSSurface(3, 3, [0.0, 0, 0, 0, 0.5, 1, 1, 1, 1], [0.0, 0, 0, 0, 1, 1, 1, 1], controls, ones(5, 4))
    r = M._occ_natural_surface_integrals((occ=:tensor_bspline, patch=M._ModelNURBSSurface(:bspline, surface),
        natural_bounds=((0.0, 0.0), (1.0, 1.0))); fields=(:area, :volume, :div_first))
    @test r.area ≈ 4sqrt(1.01) rtol = 1e-12
    @test all(x -> abs(x) <= 1e-13, (r.volume, r.div_first...))
end
