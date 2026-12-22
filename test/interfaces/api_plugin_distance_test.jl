# Plugins Distance (to the boundary elements, or from a diffusion problem) and CurvedBndDist.
module PluginDistanceChecks
using Test, Tessella
include("api_plugin_common.jl")

ring(n) = [[i, mod1(i + 1, n)] for i in 1:n]
fan(n, c) = [[e; c] for e in ring(n)]
# A model with the given nodes, one entity for each boundary element, and an entity 9 with the cells.
function domain(points, kind, boundary, kinds, cells; name="domain", first=0, new=true)
    dim = Tessella.Elements.msh_dimension(kinds[1]); new && A.model.add(name); owner = 9 + first
    foreach(t -> A.model.add_discrete_entity(dim - 1, first + t), eachindex(boundary)); A.model.add_discrete_entity(dim, owner)
    G.add_nodes(dim, owner, 100first .+ eachindex(points), Float64[x for p in points for x in p])
    foreach((t, e) -> G.add_elements_by_type(first + t, kind, [200first + 200 + t], 100first .+ e), eachindex(boundary), boundary)
    foreach((k, t, e) -> G.add_elements_by_type(owner, t, [200first + 300 + k], 100first .+ e), eachindex(cells), kinds, cells)
end
const CORNERS = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0.5, 0.5, 0)]
fans(points=CORNERS; options...) = domain(points, 1, ring(4), fill(2, 4), fan(4, 5); options...)
# Value at each place of a view of scalars; the elements agree about it.
function samples(tag)
    found = Dict{Vector{Float64},Float64}()
    for (type, flat) in data(tag)
        n = NODES[type[2]]
        for element in eachcol(reshape(flat, 4n, :)), k in 1:n
            place, value = element[k:n:3n], element[3n+k]
            @test get!(found, place, value) ≈ value rtol = 1e-11
        end
    end
    return found
end
distance(options...) = samples(only(run_plugin("Distance", options...)))
exactly(f) = setprecision(() -> Float64(f()), BigFloat, 512)

# ------------------------------------------------------------------ geometry
@testset "distance to the sides of a square" begin
    session() do
        square(n=4); A.model.add_physical_group(1, [1, 2]; tag=1); G.generate(2); before = state()
        inside(p) = min(p[1], 1 - p[1], p[2], 1 - p[2])
        for (options, value) in (((), inside), (("PhysicalLine" => 1,), p -> min(p[2], 1 - p[1])), (("PhysicalLine" => 0, "MinScale" => 1), p -> 1 + inside(p)))
            found = distance(options...); @test length(found) == length(nodes()) && all(((p, v),) -> isapprox(v, value(p); atol=1e-12), found)
        end
        @test all(isapprox.(extrema(values(distance("MinScale" => 1, "MaxScale" => 3))), (1, 3); atol=1e-12)) && state() == before
    end
end

@testset "distance to one element, of any size and order" begin
    session() do
        flat, solid = [(0, 0, 0), (1, 0, 0), (0.5, 1, 0)], [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0.2, 0.2, 1)]
        for scale in (1.0, 1e-80, 1e-160, 1e-200, 1e100), (points, kind, cell) in ((flat, 1, 2), (solid, 2, 4))
            A.clear(); domain([scale .* p for p in points], kind, [collect(1:length(points)-1)], [cell], [collect(eachindex(points))]); before = state()
            tag = only(run_plugin("Distance")); @test only(values_of(tag))[2] ≈ [zeros(length(points) - 1); scale] rtol = 8eps() atol = 0
            @test state() == before && V.get_number(tag, "NbTimeStep") == 1
        end
        # As in Gmsh, elements of order 2 count by their corners, on both sides; the data keeps its curved elements.
        middle = [(0.5, 0, 0.2), (0.5, 0.5, 0.1), (0, 0.5, 0.1)]
        for (points, kind, target, cell, source, expected, point, value) in [
                ([(0, 0, 0); (1, 0, 0); (0, 1, 0); middle], 1, [1, 2], 9, 1:6, ("ST", [0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1]), (0.2, 0.2, 0.16), 0.08),
                ([flat; (0.5, 0, 0.5)], 8, [1, 2, 4], 2, 1:3, ("ST", [0, 1, 0.5, 0, 0, 1, 0, 0, 0, 0, 0, 1]), (0.5, 0, 0.5), 7),
                ([solid; middle], 9, [1, 2, 3, 5, 6, 7], 4, 1:4, ("SS", [0, 1, 0, 0.2, 0, 0, 1, 0.2, 0, 0, 0, 1, 0, 0, 0, 1]), (0.5, 0, 0.2), 7)]
            A.clear(); domain(points, kind, [target], [cell], [collect(source)]); before = state()
            v = model_view((0, "domain", "NodeData", 1:length(points), rows(cell == 9 ? [0, 1, 1, 0.25, 0.5, 0.25] : [k > length(source) ? 7 : 0 for k in eachindex(points)])))
            kept = V.get_model_data(v, 0); @test near(made("Distance"), Dict([expected])) && state() == before && V.get_model_data(v, 0) == kept
            @test V.probe(v, point...)[1] ≈ [value]
        end
        a, b, c = (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0); segment, triangle = A._plugin_point_seg_dist, A._plugin_point_tri_dist
        @test wrong([(segment, (0.5, 1e100, 0.0, a, b), 1e100), (triangle, (0.25, 0.25, 1e100, a, b, c), 1e100), (segment, (0.0, 1.0, 0.0, a, a), 1.0), (triangle, (0.5, 1.0, 0.0, a, b, (2.0, 0.0, 0.0)), 1.0)]) == []
        for x in (0.0, 1e16, -1e16)
            @test triangle(x + 2, 1.0, 1.0, (x, 0.0, 0.0), (x + 4, 4.0, 0.0), (x, 0.0, 4.0)) ≈ sqrt(0.5) rtol = 8eps()
        end
        before = precision(BigFloat), rounding(BigFloat)
        setprecision(BigFloat, 80) do
            setrounding(BigFloat, RoundUp) do
                @test triangle(0.2e-200, 0.2e-200, 1e-200, a, (1e-200, 0.0, 0.0), (0.0, 1e-200, 0.0)) ≈ 1e-200 rtol = 8eps()
                @test (precision(BigFloat), rounding(BigFloat)) == (80, RoundUp)
            end
        end
        @test (precision(BigFloat), rounding(BigFloat)) == before && bytes_of(segment, 0.5, 1.0, 0.0, a, b) == bytes_of(triangle, 0.25, 0.25, 0.5, a, b, c) == 0
    end
end

# ------------------------------------------------------------------ diffusion
const SCALES = (2, 1, 0.5, 0.25, 0.1)
@testset "diffusion with values of Gmsh 4.15.2" begin
    session() do
        curved = [CORNERS; (0.5, 0, 0); (1, 0.5, 0); (0.5, 1, 0); (0, 0.5, 0); (0.25, 0.25, 0); (0.75, 0.25, 0); (0.75, 0.75, 0); (0.25, 0.75, 0)]
        order2(points) = domain(points, 8, [[ring(4)[k]; 5 + k] for k in 1:4], fill(9, 4), [[fan(4, 5)[k]; 5 + k; 9 + mod1(k + 1, 4); 9 + k] for k in 1:4])
        raised = [(x, y, k == 5 ? 0.1 : k > 9 ? 0.02 : 0) for (k, (x, y, _)) in enumerate(curved)]
        grid = [(i / 2, j / 2, 0) for j in 0:2 for i in 0:2]; around = [[1, 2], [2, 3], [3, 6], [6, 9], [9, 8], [8, 7], [7, 4], [4, 1]]; quads = [[1, 2, 5, 4], [2, 3, 6, 5], [4, 5, 8, 7], [5, 6, 9, 8]]
        solid = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (0.25, 0.25, 0.25)]; faces = [[1, 3, 2], [1, 2, 4], [2, 3, 4], [3, 1, 4]]
        # The value at the one node inside, for each DistanceType.
        for (build, center, expected) in [
                (() -> fans(), [0.5, 0.5, 0], (0.02946304896348487, 0.058934092430339834, 0.11812507609023656, 0.24506453586713703, 1.3025388268121334)),
                (() -> order2(curved), [0.5, 0.5, 0], (0.022045422176726236, 0.043783809989140714, 0.08519397586197644, 0.15345577644718975, 0.1851294667245662)),
                (() -> order2(raised), [0.5, 0.5, 0.1], (0.023175447269645176, 0.04601944282631918, 0.08947955979389964, 0.16075569527082229, 0.18906048602197745)),
                (() -> domain([(0, 0, 0), (0.5, 0, 0), (1, 0, 0)], 15, [[1], [3]], [1, 1], [[1, 2], [2, 3]]), [0.5, 0, 0], (nothing, 0.12260232209233239)),
                (() -> domain(grid, 1, around, fill(3, 4), quads), [0.5, 0.5, 0], (nothing, 0.06647658264152548)),
                (() -> domain(grid, 1, around, [3, 3, 3, 2, 2], [quads[1:3]; [[5, 6, 9], [5, 9, 8]]]), [0.5, 0.5, 0], (nothing, 0.06395794695823259)),
                (() -> domain(solid, 2, faces, fill(4, 4), [[1, 3, 2, 5], [1, 4, 2, 5], [2, 4, 3, 5], [3, 4, 1, 5]]), [0.25, 0.25, 0.25], (nothing, 0.006016160295109585))]
            A.clear(); build(); before = state()
            for (scale, value) in zip(SCALES, expected)
                value === nothing && continue
                found = distance("DistanceType" => scale)
                @test found[center] ≈ value rtol = 2e-11
                @test all(((p, v),) -> v == 0 || p == center || 0 < minimum(p) && maximum(p) < 1, found)
            end
            @test state() == before
        end
        # The same from a file.
        mktempdir() do directory
            path = joinpath(directory, "domain.msh"); A.clear(); fans(); A.write(path); A.clear(); A.open(path)
            @test distance("DistanceType" => 0.1)[[0.5, 0.5, 0]] ≈ 1.3025388268121334 rtol = 2e-11
        end
    end
end

@testset "diffusion from a part of the boundary" begin
    session() do
        set("Distance", "DistanceType" => 1); side = Dict([0.0, 0, 0] => 0, [1.0, 0, 0] => 0, [0.5, 0.5, 0] => 0.2860084318937513, [0.0, 1, 0] => 0.4570229177730143, [1.0, 1, 0] => 0.4570229177730143)
        same(found) = keys(found) == keys(side) && all(p -> isapprox(found[p], side[p]; rtol=2e-11), keys(side))
        fans(); A.model.add_physical_group(1, [1]; tag=13); @test same(distance("PhysicalLine" => 13))
        @test collect(extrema(values(distance("MinScale" => 1, "MaxScale" => 3)))) ≈ [1, 3] && isempty(distance("PhysicalLine" => 999))
        set("Distance", "PhysicalLine" => 0, "MinScale" => 0, "MaxScale" => 0)
        for n in (2, 1)
            A.clear(); fans(); for t in 1:n; A.model.add_discrete_entity(0, t); G.add_elements_by_type(t, 15, [100 + t], [t]); end
            A.model.add_physical_group(0, 1:n; tag=17); found = distance("PhysicalPoint" => 17); @test n == 2 ? same(found) : all(iszero, values(found))
        end
        # A second square without a boundary value keeps the solution of its reaction term.
        A.clear(); set("Distance", "PhysicalPoint" => 0); fans(); fans([p .+ (3, 0, 0) for p in CORNERS]; first=10, new=false); A.model.add_physical_group(1, 1:4; tag=13)
        for scale in (1.0, 1e200)
            found = distance("PhysicalLine" => 13, "DistanceType" => scale); far = -log1p(-0.9999) * scale * sqrt(2)
            @test found[[0.0, 0, 0]] == 0 < found[[0.5, 0.5, 0]] && all(p -> found[collect(p .+ (3.0, 0, 0))] ≈ far, CORNERS)
        end
    end
end

@testset "diffusion for any size, against the exact solution" begin
    session() do
        # A box of width w and height h with the center as its only free node.
        function center(w, h, m)
            m *= hypot(w, h); s = 2 / (12m^2 * (1 / w^2 + 1 / h^2) + 1); return -m * log1p(-s)
        end
        for (w, h, scale) in ((1e-100, 1e-100, 1), (1, 1, 1), (1e100, 1e100, 1), (1, 1, 1e200), (1e100, 1, 1e150), (1, 1e-200, 1e-100), (1, 1e-200, 1e-200), (1, 1e-300, 1e-300))
            A.clear(); fans([(w * x, h * y, 0) for (x, y) in CORNERS])
            expected = exactly(() -> center(big(w), big(h), big(scale))); @test distance("DistanceType" => scale)[[0.5w, 0.5h, 0]] ≈ expected rtol = 2e-11
            @test expected > 0
        end
        A.clear(); fans(); @test distance("DistanceType" => 1e-200)[[0.5, 0.5, 0]] ≈ -log1p(-0.9999) * 1e-200 * sqrt(2) rtol = 2e-11
        # A tiny square beside a large one: the scale is the one of both.
        for (e, scale) in ((1e-20, 1), (1e-100, 1), (1e-300, 1e-300))
            A.clear(); fans([p .- (10, 0, 0) for p in CORNERS]); fans([(e * x, e * y, 0) for (x, y) in CORNERS]; first=10, new=false); before = state()
            expected = exactly() do
                h = big(e); m = big(scale) * hypot(10 + h, 1); s = (h^2 / 3) / (4m^2 + h^2 / 6); -m * log1p(-s)
            end
            found = distance("DistanceType" => scale); @test found[[0.5e, 0.5e, 0]] ≈ expected rtol = 2e-11
            @test expected > 0 == found[[-10.0, 0, 0]] && state() == before
        end
        # Eight hexahedra in a box of thickness h.
        id(i, j, k) = 1 + i + 3j + 9k; ends = ((0, 0), (1, 0), (1, 1), (0, 1))
        cells = [[id(i + a, j + b, k + c) for c in 0:1 for (a, b) in ends] for k in 0:1 for j in 0:1 for i in 0:1]
        faces = [[id(circshift([side, a + u, b + v], axis)...) for (u, v) in ends] for axis in 0:2 for side in (0, 2) for a in 0:1 for b in 0:1]
        for h in (1e-20, 1e-200), x in (0.0, 10.0)
            A.clear(); domain([(x + i / 2, j * h / 2, k * h / 2) for k in 0:2 for j in 0:2 for i in 0:2], 3, faces, fill(5, 8), cells); before = state()
            expected = exactly() do
                H = big(h); m = H * sqrt(1 + 2H^2); s = (H^2 / 8) / (m^2 * (4 // 9) * (H^2 + 2) + H^2 / 27); -m * log1p(-s)
            end
            @test distance("DistanceType" => h)[[x + 0.5, 0.5h, 0.5h]] ≈ expected rtol = 2e-11
            @test expected > 0 && state() == before
        end
    end
end

@testset "distance between a Curve and its elements" begin
    session(("Mesh.MeshSizeMax", 0.8)) do
        @test accepted(ArgumentError, [(set, ("CurvedBndDist", "View" => -1)), (set, ("CurvedBndDist", "Curves" => "1"))]; kept=V.get_tags) == []
        A.model.occ.add_disk(0, 0, 0, 1, 1); A.model.occ.synchronize(); G.generate(2); @test isempty(made("CurvedBndDist"))
        # On elements of order 2 there is a line for each of them, from the circle to the element.
        G.set_order(2); lines = reshape(made("CurvedBndDist")["SL"], 8, :); @test size(lines, 2) == types(1)[8]
        for (x1, x2, y1, y2, z1, z2, a, b) in eachcol(lines)
            ends = hypot(x1, y1), hypot(x2, y2); @test (z1, z2, a, b) == (0, 0, 0, 1) && any(isapprox.(ends, 1; atol=1e-9)) && hypot(x1 - x2, y1 - y2) < 0.02
        end
        before = length(V.get_tags()); set("CurvedBndDist", "Run" => 1); @test length(V.get_tags()) == before + 1
    end
end
end
