module APIViewProbeTest
# Values, gradients and distances that `view.probe` finds in lists and in model data.
using Test, Tessella, Random, LinearAlgebra
using Tessella.Elements: lagrange_nodes
include("api_view_common.jl")
const F = Tessella.SizeField
const P = Tessella.Post
const R = Rational{BigInt}
const NOTHING = (Float64[], -1.0)

# Probes whose answer is another one: (view, point, options, values, distance).
missed(table) = [t for t in table if V.probe(t[1], t[2]...; t[3]...) != (t[4], t[5])]
value(v, p; k...) = first(V.probe(v, p...; k...))
gradient(v, p; k...) = value(v, p; gradient=true, k...)
# Values and gradient at a point of an element, as `≈` compares them.
found(v, p, values, slopes; k...) = V.probe(v, p...; k...)[2] == 0 && value(v, p; k...) ≈ values && gradient(v, p; k...) ≈ slopes

@testset "a curved line: nodal and element data, and through an alias" begin
    session() do
        n = mesh_model("curved", [0.0 1 0.5; 0 0 0.5; 0 0 0], (8, 77, 1:3))
        for (kind, tags, data) in (("NodeData", n, rows([1, 2, 1.25])), ("ElementNodeData", [77], [[1.0, 2.0, 1.25]]))
            v = model_view((0, "curved", kind, tags, data)); alias = V.add_alias(v)
            for source in (v, alias)
                source == alias && (V.remove(v); A.model.add("another"))
                @test found(source, (0.25, 0.375, 0), [1.0625], [0.25, 0.25, 0]) && V.probe("curved", source, 0.25, 0.375, 0) ≈ [1.0625]
                @test V.probe("curved", source, 0.5, 0.5, 0) ≈ [1.25]
            end
        end
    end
end

@testset "steps, gaps, components and distances" begin
    session() do
        p, q = (0.25, 0, 0), (1.5, 0, 0)
        n = mesh_model("straight", line(0, 1, 0.5), (8, 77, 1:3))
        v = model_view((0, "straight", "NodeData", n, rows([1, 2, 1.25])), (2, "straight", "NodeData", n, rows([4, 6, 4.5])))
        n = mesh_model("two", line(0, 1), (1, 77, 1:2))
        pair = model_view((0, "two", "NodeData", n, [[1.0, 2.0], [2.0, 4.0]]))
        late = model_view((2, "two", "NodeData", n, rows([1, 2])))
        both = list_view(("VL", [0.0, 1, 0, 0, 0, 0, 2, 3, 4, 2, 3, 4]), ("SL", [0.0, 1, 0, 0, 0, 0, 1, 1]))
        apart = list_view(("SL", [0.0, 1, 0, 0, 0, 0, 1, 1]), ("VL", [10.0, 11, 0, 0, 0, 0, 2, 3, 4, 2, 3, 4]))
        same = list_view(("ST", [0.0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 0, 0, 1, 0, 1, 0, 0, 0, 0, 2, 2, 2], 2))
        far = list_view(("SL", [-1e308, -9e307, 0, 0, 0, 0, 1, 2]))
        empty = V.add("empty")
        @test missed([(v, p, (;), [1.0625, 0, 4.125], 0), (v, p, (; step=2), [4.125], 0), (v, p, (; gradient=true), [0.5, 0, 0, 0, 0, 0, 1, 0, 0], 0),
            (v, q, (;), [], 0.5), (v, q, (; distanceMax=0.49), [], 0.5), (v, q, (; distanceMax=0.5), [2, 0, 6], 0.5), (v, q, (; distanceMax=-1), [2, 0, 6], 0.5),
            (v, p, (; numComp=3), [], -1), (v, p, (; dim=2), [], 0.25),
            # Two components are no scalar, vector or tensor.
            (pair, p, (;), [], 0.25), (pair, p, (; numComp=2), [], -1),
            (late, p, (;), [0, 0, 1.25], 0), (late, p, (; step=0), [0], 0), (late, p, (; gradient=true), [0, 0, 0, 0, 0, 0, 1, 0, 0], 0),
            (both, p, (;), [1], 0), (both, p, (; numComp=3), [2, 3, 4], 0), (both, p, (; numComp=9), [], -1), (both, p, (; gradient=true), [0, 0, 0], 0),
            # An element that holds the point comes before the nearest node.
            (apart, (10.25, 0, 0), (;), [2, 3, 4], 0), (apart, (10.25, 0, 0), (; distanceMax=100), [2, 3, 4], 0), (apart, (10.25, 0, 0), (; numComp=1), [], -1),
            (apart, (10.25, 0, 0), (; numComp=1, distanceMax=100), [], 0.25), (apart, (9, 0, 0), (; distanceMax=100), [2, 3, 4], 1),
            (apart, (9, 0, 0), (; numComp=3, distanceMax=100, gradient=true), zeros(9), 1), (apart, p, (; numComp=2), [], -1),
            # The last of two elements in one place, or the one with the given corners.
            (same, (0.2, 0.2, 0), (;), [2], 0), (same, (0.2, 0.2, 0), (; xElemCoord=[0.0, 1, 0], yElemCoord=[0.0, 0, 1], zElemCoord=zeros(3)), [1], 0),
            (far, (1e308, 0, 0), (; distanceMax=-1), [2], Inf), (empty, (0, 0, 0), (;), [], -1), (empty, (0, 0, 0), (; step=0), [], -1)]) == []
        @test V.probe("two", pair, p...) ≈ [1.25, 2.5]
        refused(k...) = V.probe(k[1], k[2]...; k[3]...)
        @test accepted(ArgumentError, [(refused, (v, p, (; step=3))), (refused, (v, (NaN, 0, 0), (;))),
            (refused, (same, (0.2, 0.2, 0), (; xElemCoord=[0.0], yElemCoord=[], zElemCoord=[])))]) == []
    end
end

@testset "elements of one view, some without data" begin
    session() do
        n = mesh_model("ragged", line(0, 1, 2, 3, 2.5), (1, 77, 1:2), (8, 88, 3:5))
        v = model_view((0, "ragged", "ElementNodeData", [77, 88], [[1.0, 2.0], [5.0, 10.0, 7.25]]))
        @test V.probe("ragged", v, 0.25, 0, 0) ≈ [1.25] && V.probe("ragged", v, 2.25, 0, 0) ≈ [6.0625] && gradient(v, (2.25, 0, 0)) ≈ [4.5, 0, 0]
        n = mesh_model("partial", line(0, 1, 10, 11), (1, 77, 1:2), (1, 88, 3:4))
        for (kind, tags, data) in (("NodeData", n[1:1], [[1.0]]), ("ElementData", [77], [[1.0]]), ("ElementNodeData", [77], [[1.0, 2.0]]))
            v = model_view((0, "partial", kind, tags, data))
            @test missed([(v, (10.25, 0, 0), (;), [0], 0), (v, (12, 0, 0), (; distanceMax=-1), [0], 1)]) == []
            if kind == "NodeData"
                @test V.probe("partial", v, 0.25, 0, 0) ≈ [0.75] && V.probe("partial", v, 10.25, 0, 0) == [0]
            else
                @test accepted(ArgumentError, [(V.probe, ("partial", v, 10.25, 0, 0))]) == []
            end
        end
    end
end

@testset "gradients use the element's own shape" begin
    session() do
        n = mesh_model("tilted", [0.0 1 0; 0 0 1; 0 1 1], (2, 77, 1:3))
        @test found(model_view((0, "tilted", "NodeData", n, rows([0, 1, 0]))), (0.2, 0.3, 0.5), [0.2], [2, -1, 1] ./ 3)
        cube = (lagrange_nodes(5) .+ 1) ./ 2; n = mesh_model("cube", cube, (5, 77, 1:8))
        v = model_view((0, "cube", "NodeData", n, [[p[1] + 2p[2], 3p[1] + 4p[3], 5p[2] + 6p[3]] for p in eachcol(cube)]))
        @test found(v, (0.2, 0.3, 0.4), [0.8, 2.2, 3.9], [1, 2, 0, 3, 0, 4, 0, 5, 6])
        pyramid = lagrange_nodes(7); n = mesh_model("pyramid", pyramid, (7, 77, 1:5))
        v = model_view((0, "pyramid", "NodeData", n, rows([p[1] + 2p[2] + 3p[3] for p in eachcol(pyramid)])))
        @test found(v, (0.2, 0.1, 0.4), [1.6], [1, 2, 3]) && found(v, (0, 0, 1), [3], [1, 2, 3])
        # The interpolation of the values and that of the places are independent.
        quadratic = ([0, -0.5, 0.5, 0, 0.5, 0.5, 1, 0, -1], [0.0, 0, 0, 1, 0, 0, 2, 0, 0]); linear = [0.0, 0, 0, 1, 0, 0]
        v = V.add("quadratic"); V.set_interpolation_matrices(v, "Line", 3, quadratic...); V.add_list_data(v, "SL", 1, [0.0, 1, 0, 0, 0, 0, 1, 2, 1.25])
        @test found(v, (0.25, 0, 0), [1.0625], [0.5, 0, 0])
        v = V.add("a tenth"); V.set_interpolation_matrices(v, "Line", 2, [0.5, -0.5, 0.5, 0.5], linear, 2, [0.05, -0.05, 0.05, 0.05], linear)
        V.add_list_data(v, "SL", 1, [0.0, 1, 0, 0, 0, 0, 1, 2])
        # The line ends at 0.1; its second node at 1 is not on it.
        @test found(v, (0.025, 0, 0), [1.25], [10, 0, 0]) && V.probe(v, 1, 0, 0) == ([], 0)
    end
end

@testset "steps on meshes that move" begin
    session() do
        x, unit = (0.25, 0, 0), [1.0, 0, 0]
        plugin(v, p) = (foreach(o -> A.plugin.set_number("Probe", o...), (("View", V.get_index(v)), ("X", p[1]), ("Y", p[2]), ("Z", p[3]))); A.plugin.run("Probe");
            V.get_list_data(last(V.get_tags())))
        n = mesh_model("a", line(0, 1), (1, 77, 1:2))
        mesh_model("b", line(0, 2), (1, 77, 1:2)); mesh_model("c", line(10, 11), (1, 77, 2:-1:1)); other = mesh_model("d", line(20, 21), (1, 88, 1:2); offset=100)
        first_step, second = (0, "a", "NodeData", n, rows([1, 2])), rows([11, 12])
        # All steps are taken at one place of the first mesh, a single step in its own.
        v = model_view(first_step, (1, "b", "NodeData", n, second))
        @test value(v, x) ≈ [1.25, 11.25] && gradient(v, x) ≈ [unit; unit] && value(v, x; step=1) ≈ [11.125] && gradient(v, x; step=1) ≈ [0.5, 0, 0]
        # By node, whatever the order of the nodes in the element.
        v = model_view(first_step, (1, "c", "NodeData", n, second))
        @test value(v, x) ≈ [1.25, 11.25] && gradient(v, x) ≈ [unit; unit] && value(v, (10.25, 0, 0); step=1) ≈ [11.25]
        @test only(plugin(v, x)[2]) ≈ [0.25, 0, 0, 1.25, 11.25]
        v = model_view(first_step, (2, "a", "NodeData", n[1:1], rows([11])))
        @test value(v, x) ≈ [1.25, 0, 8.75] && value(v, x; step=2) ≈ [8.25]
        @test gradient(v, x) ≈ [1, 0, 0, 0, 0, 0, -9, 0, 0] && gradient(v, x; step=2) ≈ [-11, 0, 0]
        # A mesh with other tags adds nothing to the first.
        for (kind, a, b, all, alone) in (("NodeData", (n, rows([1, 2])), (other, second), [1.25, 1.25], [11.25]), ("ElementData", ([77], [[1.0]]), ([88], [[11.0]]), [1, 1], [11]))
            v = model_view((0, "a", kind, a...), (1, "d", kind, b...))
            @test value(v, x) ≈ all && value(v, (20.25, 0, 0); step=1) ≈ alone
        end
        n = mesh_model("e", [0.0 1 0; 0 0 1; 0 0 0], (2, 77, 1:3)); mesh_model("f", [10.0 11 10; 0 0 1; 0 0 0], (2, 77, 1:3))
        v = model_view((0, "e", "NodeData", n, rows([2, 2, 2])), (1, "f", "NodeData", n, rows([7, 7, 7])))
        types, data = plugin(v, (0.25, 0.25, 0))
        @test types == ["SP"] && only(data) ≈ [0.25, 0.25, 0, 2, 7] && value(v, (0.25, 0.25, 0); step=1) == []
        v = list_view(("SL", [0.0, 1, 0, 0, 0, 0, 1, 1]), ("VL", [10.0, 11, 0, 0, 0, 0, 2, 3, 4, 2, 3, 4])); types, data = plugin(v, (10.25, 0, 0))
        @test types == ["VP"] && only(data) ≈ [10.25, 0, 0, 2, 3, 4]
    end
end

# ------------------------------------------------------------- nearest nodes
@testset "the nearest node of the whole view" begin
    session() do
        v = list_view(("SP", [0.0, 0, 0, 11]), ("SL", [2.0, 3, 0, 0, 0, 0, 22, 33]))
        # When it is of another dimension, a farther one does not take its place.
        table = [(v, (x, 0, 0), (; dim, distanceMax=radius), (dim in (-1, owner) && radius != 0 && (radius < 0 || distance <= radius)) ? [number] : [], distance)
            for (x, owner, number, distance) in ((1.8, 1, 22.0, 2 - 1.8), (0.2, 0, 11.0, 0.2)) for dim in -1:2 for radius in (0, -1, 0.5, 2)]
        tie = list_view(("SP", [1.0, 0, 0, 5]), ("SL", [1.0, 1, 0, 3, 0, 0, 6, 6, 1, 1, 0, -3, 0, 0, 7, 7], 2))
        huge = floatmax(); far = list_view(("SP", [-huge, -huge, 0, 1, -huge, 0, 0, 2], 2))
        @test missed([table; (tie, (1, 0, 0), (;), [7], 0); (tie, (1, 0, 0), (; dim=0), [5], 0); (tie, (0.5, 0, 0), (; distanceMax=-1), [7], 0.5);
            (tie, (0.5, 0, 0), (; distanceMax=-1, dim=0), [5], 0.5); (V.add("empty"), (1, 0, 0), (; dim=2, distanceMax=-1), [], -1);
            (v, (1.8, 0, 0), (; dim=0, numComp=1), [], -1); (far, (huge, huge, 0), (; distanceMax=-1), [2], Inf)]) == []

        rng = MersenneTwister(718231)
        for _ in 1:32
            places, blocks = Vector{Float64}[], Tuple{String,Vector{Float64},Int}[]
            for (type, width, components) in (("SP", 1, 1), ("VL", 2, 3), ("ST", 3, 1), ("TS", 4, 9))
                k = rand(rng, 1:9); data = Float64[]
                for _ in 1:k
                    corners = randn(rng, 3) .+ 0.3 .* randn(rng, 3, width)
                    append!(places, eachcol(corners)); append!(data, vec(corners'), randn(rng, width * components))
                end
                push!(blocks, (type, data, k))
            end
            v = list_view(blocks...)
            index = lock(A.STATE_LOCK) do
                A._slot_capture_locked!()
                A._view_probe_index(A._session_view_data(v, "test"), 0, "test")
            end
            for _ in 1:4
                p = 4 .* randn(rng, 3); values, distance = V.probe(v, p...)
                if isempty(values)
                    # Identify the actual node against an independent scan.
                    # Splatting a vector vs a tuple into hypot can differ
                    # by a rounding unit on arm64.
                    squared = q -> sum(i -> abs2(BigFloat(p[i]) - q[i]), 1:3)
                    expected = argmin(squared, places)
                    nearest, measured = A._view_probe_nearest(index, Tuple(p))
                    @test nearest == Tuple(expected)
                    @test measured == distance
                    reference = Float64(sqrt(squared(expected)))
                    @test abs(distance - reference) <= 2eps(reference)
                else
                    @test iszero(distance)
                end
            end
            V.remove(v)
        end
        # A probe of a large view looks at few of its elements.
        n = 20_000; data = Float64[]
        for e in 0:n-1
            x, y, z = e % 30 .+ [0, 1, 0, 0], (e ÷ 30) % 30 .+ [0, 0, 1, 0], e ÷ 900 .+ [0, 0, 0, 1]
            append!(data, x, y, z, x .+ 2 .* y .- z)
        end
        v = list_view(("SS", data, n)); probe(k) = value(v, (k % 30 + 0.2, k % 7 + 0.3, k % 11 + 0.1))
        @test all(k -> probe(k) ≈ [k % 30 + 0.2 + 2 * (k % 7 + 0.3) - (k % 11 + 0.1)], 1:200)
        @test (@allocated foreach(probe, 1:100)) < 100n
    end
end

# ---------------------------------------------------------------- arithmetic
# A line from 0 to h whose values are given by polynomials of the coordinate u, -1 to 1
# or, with `unit`, 0 to 1. Returns value and slope at x.
function polynomial(h, coefficients, powers, data, x; unit=true)
    exponents = Float64[p for power in powers for p in (power, 0, 0)]; linear = [0.0, 0, 0, 1, 0, 0]
    v = V.add("polynomial"); given = (Float64.(coefficients), Float64.(data)); kept = deepcopy(given)
    V.set_interpolation_matrices(v, "Line", length(data), given[1], exponents, 2, unit ? [1.0, -1, 0, 1] : [0.5, -0.5, 0.5, 0.5], linear)
    V.add_list_data(v, "SL", 1, [0; h; zeros(4); given[2]]); stored = V.get_list_data(v)
    a, b = V.probe(v, x, 0, 0), V.probe(v, x, 0, 0; gradient=true)
    @test given == kept && V.get_list_data(v) == stored && a[2] == b[2] == 0 && b[1][2:3] == [0, 0]
    return only(a[1]), b[1][1]
end

@testset "products are not rounded to zero or infinity on the way" begin
    session() do
        h, tiny = 2.0^-1000, nextfloat(0.0)
        nodal = [0, -0.5, 0.5, 0, 0.5, 0.5, 1, 0, -1]
        for (args, expected) in (
                ((h, nodal, 0:2, [0, tiny, 1], h / 2), (1, 2.0^-74)), ((1, nodal, 0:2, [0, 1, 1], 0.5), (1, 1)),
                ((h, [tiny], [2], [1], h / 4), (0, 2.0^-75)), ((1, [tiny], [1], [1e308], 0.5), (Float64(R(tiny) * R(1e308) / 2), Float64(R(tiny) * R(1e308)))),
                ((1, [1e100, 1, -1e100, 0, 0, 0, 0, 0, 0], [1, 1, 1], [1, 0, 0], 0.5), (0.5, 1)),
                ((h, [tiny], [0.5], [1], h), (tiny, 2.0^-75)), ((h, [1], [1100], [1], h / 2), (0, ldexp(1100.0, -99))),
                ((1, [tiny], [1e300], [1], 1), (tiny, Float64(R(tiny) * R(1e300)))))
            @test polynomial(args...; unit=args[2] !== nodal) == expected
        end
        # Large terms that cancel, in one function or between the values.
        u = 0.3; c = [1e100, -1e100 / u, 1e90]
        exact, slope = Float64(sum(R(c[i]) * R(u)^i for i in 1:3)), Float64(sum(i * R(c[i]) * R(u)^(i - 1) for i in 1:3))
        for sign in (1, -1), (coefficients, data) in (([c; zeros(6)], [sign, 0, 0]), (vec(Matrix(1.0I, 3, 3)), sign .* c))
            a, b = polynomial(1, coefficients, 1:3, data, u)
            @test a == sign * exact && b ≈ sign * slope
        end
        # The caller's precision and rounding are neither used nor changed.
        setprecision(BigFloat, 192) do
            setrounding(BigFloat, RoundDown) do
                @test polynomial(h, [tiny], [0.5], [1], h) == (tiny, 2.0^-75) && precision(BigFloat) == 192 && rounding(BigFloat) == RoundDown
            end
        end
    end
end

@testset "a point next to the end of a long line, and in flat elements" begin
    session() do
        for (data, x, expected, slope) in (([-1e16, 0, 0, 0, 0, 0, 1e16, 0], -0.25, 0.25, -1), ([0, 1e16, 0, 0, 0, 0, 0, 1e16], 0.25, 0.25, 1))
            @test missed([(list_view(("SL", data)), (x, 0, 0), (; gradient), gradient ? [slope, 0, 0] : [expected], 0) for gradient in (false, true)]) == []
        end
        for length in (1e16, 2.0^1000), offset in (0.25, nextfloat(0.0)), (type, n) in (("SL", 1), ("VL", 3), ("TL", 9)), turned in (false, true)
            a, b, x = turned ? (-length, 0.0, -offset) : (0.0, length, offset)
            left, right = turned ? (length .* (1:n), zeros(n)) : (zeros(n), length .* (1:n))
            t = (R(x) - R(a)) / (R(b) - R(a)); slopes = Float64.((R.(right) .- R.(left)) ./ (R(b) - R(a)))
            v = list_view((type, [a; b; zeros(4); left; right]))
            @test missed([(v, (x, 0, 0), (;), Float64.((1 - t) .* R.(left) .+ t .* R.(right)), 0), (v, (x, 0, 0), (; gradient=true), vec([slopes zeros(n, 2)]'), 0)]) == []
        end
        triangle(h, data) = (n = mesh_model("flat $h", [0.0 1 0; 0 0 h; 0 0 0], (2, 77, 1:3)); model_view((0, "flat $h", "NodeData", n, rows(data))))
        for (h, data, expected, slopes) in ((1e-200, [0, 1, 2], 0.75, [1, 2e200, 0]), (1e-310, [0, 1, 0], 0.25, [1, 0, 0]))
            v = triangle(h, data)
            @test V.probe("flat $h", v, 0.25, 0.25h, 0) ≈ [expected] && found(v, (0.25, 0.25h, 0), [expected], slopes)
        end
        quadratic(h, data) = (name = "scaled $h $(data[3])"; n = mesh_model(name, line(0, h, h / 2), (8, 77, 1:3)); model_view((0, name, "NodeData", n, rows(data))))
        for h in (1e308, 1e-300)
            @test found(quadratic(h, [0, 0, h]), (0, 0, 0), [0], [4, 0, 0])
        end
        @test gradient(quadratic(1e-300, [0, 1e-300, 1e308]), (5e-301, 0, 0)) ≈ [1, 0, 0]
        @test found(quadratic(1, [1e308, 1e308, 1e308]), (1, 0, 0), [1e308], [0, 0, 0])
    end
end

const EXPONENTS = Matrix(1.0I, 3, 3)
@testset "a thin map given by matrices" begin
    session() do
        for thin in (1e-8, 1e-10, 1e-12, 1e-14), x in (0.125, 0.3)
            geometry = [1 0 0; 1 thin 0; 0 0 3]; p = (x, x + thin * 0.25, 3x)
            exact = Float64((R(p[2]) - R(p[1])) / R(thin))
            for (type, n) in (("SY", 1), ("VY", 3), ("TY", 9))
                v = V.add("thin"); V.set_interpolation_matrices(v, "Pyramid", 1, [1.0], [0.0, 1, 0], 3, vec(geometry'), vec(EXPONENTS))
                V.add_list_data(v, type, 1, [vec(EXPONENTS); 1:n])
                a, b = V.probe(v, p...), V.probe(v, p...; gradient=true)
                @test isapprox(a[1], exact .* (1:n); rtol=2e-13) && isapprox(b[1], vec([-1 / thin, 1 / thin, 0] .* (1:n)'); rtol=2e-13) && a[2] == b[2] == 0
                @test value(v, (x, x + 2thin, 3x)) == []
            end
            scheme = P.PosScheme(ones(1, 1), [0.0 1 0], geometry, EXPONENTS)
            field = F.PostViewField([P.PosElement(:pyramid, EXPONENTS, ones(1, 1); scheme)]; crop_negative=false, use_closest=false)
            @test F.field_value(field, p...) ≈ exact atol = 1e-12
        end
        # The remainder of a division, not a number when it cannot be had.
        @test muladd(0.3 / 3, 3.0, 0.0) == 0.3 && F._pv_normalization_residual(0.3, 0.3 / 3, 0.0, 3.0) == Float64(R(0.3) - 3R(0.3 / 3)) != 0
        @test isnan(F._pv_normalization_residual(nextfloat(0.0), nextfloat(0.0), 0.0, 1.0)) && isnan(F._pv_normalization_residual(1.0, floatmax(), 0.0, 2.0))
    end
end

# ------------------------------------------------------------------ pyramids
@testset "next to the tip of a pyramid" begin
    session() do
        places = lagrange_nodes(7); n = mesh_model("tip", places, (7, 301, 1:5)); basis = A._native_view_writer_basis(7)
        coefficients, exponents = vec(basis.coefficients'), vec(Float64.(basis.exponents)')
        listed(scale, data) = (v = V.add("listed"); V.set_interpolation_matrices(v, "Pyramid", 5, coefficients, exponents, (scale == 0 ? () : (5, scale .* coefficients, exponents))...);
            V.add_list_data(v, "SY", 1, [vec(places'); data]); v)
        for exponent in (40, 48, 50, 53)
            q = 2.0^-exponent; p = (q / 4, q / 4, 1 - q); data = [1 / q, 0, 0, 0, 0]
            slopes = G.get_basis_functions(7, collect(p), "GradLagrange")[2][1:3]
            for (kind, tags, given) in (("NodeData", n, rows(data)), ("ElementNodeData", [301], [data]))
                v = model_view((0, "tip", kind, tags, given)); a, b = V.probe(v, p...), V.probe(v, p...; gradient=true)
                @test isapprox(a[1], [9 / 64]; atol=1e-12, rtol=1e-12) && isapprox(b[1], slopes ./ q; rtol=1e-12) && a[2] == b[2] == 0
                @test V.probe(v, 0, 0, 1) == ([0], 0) && isapprox(gradient(v, (0, 0, 1)), fill(-1 / 4q, 3); rtol=1e-12)
            end
            for components in (3, 9)
                v = model_view((0, "tip", "NodeData", n, [k == 1 ? (1:components) ./ q : zeros(components) for k in 1:5]))
                @test isapprox(value(v, p), 9 / 64 .* (1:components); rtol=1e-12) && isapprox(gradient(v, p), vec(slopes * (1:components)') ./ q; rtol=1e-12)
            end
            field = F.PostViewField(places, data; pyramids=[(1, 2, 3, 4, 5)], crop_negative=false, use_closest=false)
            @test exponent < 50 ? isapprox(F.field_value(field, p...), 9 / 64; rtol=1e-12) : F.field_value(field, p...) == 9 / 64
            # Gmsh's matrices have the denominator max(1e-14, 1 - w).
            exact = Float64((R(q) - R(p[1]) - R(p[2]) + R(p[1]) * R(p[2]) / R(max(1e-14, q))) / 4R(q))
            for scale in 0:2
                @test isapprox(value(listed(scale, data), max(scale, 1) .* p), [exact]; atol=1e-12, rtol=1e-12)
            end
            record = P.PosElement(:pyramid, places, reshape(data, 1, :); scheme=P.PosScheme(basis.coefficients, basis.exponents, basis.coefficients, basis.exponents))
            @test F.field_value(F.PostViewField([record]; crop_negative=false, use_closest=false), p...) ≈ exact atol = 1e-12
        end
        @test V.probe(listed(0.1, ones(5)), 0, 0, 1) == ([], 0)     # the map ends at 0.1
    end
end

function model_field(v)
    lock(A.STATE_LOCK) do
        A._slot_capture_locked!()
        A._model_post_view_field(A._session_view_data(v, "test"), Int(v); crop_negative=false, use_closest=false)
    end
end
@testset "a node in the middle of a bent edge of a pyramid" begin
    session() do
        places = lagrange_nodes(125); places[3, 6] += 0.05; n = mesh_model("bent", places, (125, 301, 1:21)); data = Float64.(1:21 .== 6); p = Tuple(places[:, 6])
        fields = map((("NodeData", n, rows(data)), ("ElementNodeData", [301], [data]))) do (kind, tags, given)
            views = [model_view((0, "bent", kind, tags, given))]
            mktempdir() do directory
                for binary in (0, 1)
                    A.option("PostProcessing.Binary", binary); path = joinpath(directory, "bent.msh"); V.write(views[1], path)
                    old = V.get_tags(); A.open(path); push!(views, only(setdiff(V.get_tags(), old)))
                end
            end
            for v in views
                @test isapprox(value(v, p), [1]; atol=1e-12) && V.probe(v, p...)[2] == 0 && isapprox(F.field_value(model_field(v), p...), 1; atol=1e-12)
            end
            model_field(views[1])
        end
        # Tasks with other precisions get the same, and keep theirs.
        field = fields[1]; kept = (precision(BigFloat), rounding(BigFloat), copy(field.values))
        tasks = map(zip((128, 192, 256, 320), (RoundDown, RoundUp, RoundNearest, RoundToZero))) do (bits, mode)
            Threads.@spawn setprecision(BigFloat, bits) do
                setrounding(BigFloat, mode) do
                    all(_ -> (yield(); isapprox(F.field_value(field, p...), 1; atol=1e-12) && (precision(BigFloat), rounding(BigFloat)) == (bits, mode)), 1:2)
                end
            end
        end
        @test all(fetch, tasks) && kept == (precision(BigFloat), rounding(BigFloat), field.values)
    end
end

@testset "linear data on a square of triangles" begin
    session(("Mesh.MeshSizeMax", 0.5)) do
        A.model.occ.add_rectangle(0, 0, 0, 1, 1); A.model.occ.synchronize(); G.generate(2); name = A.model.get_current()
        f(n) = (p = place(n); p[1] + 2p[2]); tags, all = G.get_elements_by_type(2)
        nodal = model_view((0, name, "NodeData", nodes(), rows(f.(nodes())))); flat = V.add("flat"); V.add_model_data(flat, 0, name, "ElementData", tags, fill(7.5, length(tags)))
        corner = model_view((0, name, "ElementNodeData", tags, [f.(all[3k-2:3k]) for k in eachindex(tags)], 0.0, 1, 0))
        for v in (nodal, corner), (x, y) in ((0.3, 0.4), (0.5, 0.5), (0.1, 0.8))
            @test V.probe(name, v, x, y, 0) ≈ [x + 2y] atol = 1e-10
        end
        @test V.probe(name, flat, 0.3, 0.4, 0) == [7.5]
        @test accepted("no element contains", [(V.probe, (name, nodal, 5, 5, 0))]) == [] && accepted("Unknown model", [(V.probe, ("nope", nodal, 0.3, 0.4, 0))]) == []
        @test accepted("unknown view tag", [(V.probe, (name, 99999, 0.3, 0.4, 0))]) == []
    end
end
end
