# generate(3) with Mesh.MeshOnlyEmpty keeps the meshes that generate(2) gave the
# Source and the copied cap of a QuadTriNoNewVerts sweep, and fills the Volume
# between them: positive cells of the exact volume that meet face to face.
# api_nonew_shapes_test.jl checks these sweeps in one step.
module MeshCapTests
using Test, Tessella
include("api_mesh_common.jl")

connection(dim, tag) = G.get_elements(dim, tag)[3]
# Faces with all their nodes, sorted, and how many elements have each.
function faces(dim, tags)
    count = Dict{Vector{UInt64},Int}()
    for tag in tags, t in G.get_element_types(dim, tag), corners in (3, 4)
        width = corners == 3 ? (t < 8 ? 3 : 6) : (t < 8 ? 4 : 9)
        for f in Iterators.partition(G.get_element_face_nodes(t, corners, tag), width)
            count[sort(f)] = get(count, sort(f), 0) + 1
        end
    end
    return count
end

function filled(volume, surfaces)
    inner = faces(3, volume)
    @test all(<=(2), values(inner)) && filter(p -> p[2] == 1, inner) == faces(2, surfaces)
    @test measure(3, volume) ≈ 1 atol = 2e-11
    @test consistent()
end

# Runs `action(source, cap, volume, surfaces)` after generate(2).
function swept(action, args...; options...)
    session(("Mesh.Renumber", 0), ("Mesh.MeshOnlyEmpty", 1)) do
        s = Int.(open_source(sweep(args...; options...))["sweep"])
        G.generate(2)
        action(1, s[1], s[2], [1; s[1]; s[3:end]])
    end
end

@testset "every shape of the Source" begin
    # Gmsh stops the last one without coherence of the laterals.
    for (nx, ny, recombine, laterals) in ((1, 1, false, ""), (2, 1, true, ""), (4, 1, true, ""), (2, 2, true, ""), (2, 3, true, ""), (5, 1, true, "RecombLaterals"), (5, 1, true, ""))
        swept(nx, ny; recombine, laterals) do source, cap, volume, surfaces
            kept() = (connection(2, source), connection(2, cap), [G.get_nodes(e...) for e in A.model.get_entities() if e[1] < 3])
            before = kept()
            G.generate(3)
            @test kept() == before
            filled(volume, surfaces)
        end
    end
end

@testset "generate(2) beside a discrete Volume" begin
    swept() do source, cap, volume, surfaces
        A.model.add_discrete_entity(3, 90)
        G.add_nodes(3, 90, 6001:6004, [10.0, 0, 0, 11, 0, 0, 10, 1, 0, 10, 0, 1]); G.add_elements_by_type(90, 4, [9001], 6001:6004)
        G.generate(2)
        @test types() == Dict(1 => 28, 2 => 34, 3 => 5, 4 => 1, 15 => 8)
        @test G.get_element(9001) == (4, 6001:6004, 3, 90) && types(2, source) == Dict(3 => 5) && types(2, cap) == Dict(2 => 10)
    end
end

@testset "a Source and cap in another order" begin
    for swap in (false, true)
        swept() do source, cap, volume, surfaces
            G.renumber_nodes(nodes(), 10000 .+ 17 .* (1:length(nodes())))
            G.reorder_elements(3, source, reverse(0:4))
            # Triangles 2k-1 and 2k of the cap belong to quadrangle k of the Source.
            @test accepted("FindDiagonalEdgeIndices() encountered unexpected surface configuration", Any[(G.generate, (3,))];
                kept=() -> (state(), repr(A.CURRENT[]))) == []
            G.reorder_elements(2, cap, [2k + i for k in reverse(0:4) for i in 0:1])
            # Gmsh reads the diagonal from the first triangle of each pair only.
            swap && G.reorder_elements(2, cap, [1, 0, 2, 5, 4, 3, 6, 7, 8, 9])
            kept() = (connection(2, source), connection(2, cap), [G.get_nodes(e...) for e in A.model.get_entities() if e[1] < 3])
            before, last = kept(), G.get_max_element_tag()
            G.generate(3)
            @test kept() == before && all(>(last), reduce(vcat, G.get_elements(3, volume)[2]))
            filled(volume, surfaces)
        end
    end
end

@testset "order two, $layers layers" for layers in ("1", "3")
    swept(; layers) do source, cap, volume, surfaces
        corners(t, tag, width, n) = vec(reshape(only(connection(t, tag)), width, :)[1:n, :])
        before = corners(2, source, 4, 4), corners(2, cap, 3, 3)
        points = Dict(n => place(n) for n in union(before...))
        A.option("Mesh.ElementOrder", 2)
        for _ in 1:2            # the second time the order-two nodes are dropped first
            G.generate(3)
            @test (corners(2, source, 9, 4), corners(2, cap, 6, 3)) == before && all(place(n) == p for (n, p) in points)
            @test keys(types(3, volume)) ⊆ (11, 12, 13, 14)
            filled(volume, surfaces)
            for t in G.get_element_types(3, volume)
                middle(width, ns) = all(f -> isapprox(place(f[end]), sum(place, f[1:width]) ./ width; atol=2e-11, rtol=0), ns)
                @test middle(2, Iterators.partition(G.get_element_edge_nodes(t, volume), 3))
                @test middle(4, Iterators.partition(G.get_element_face_nodes(t, 4, volume), 9))
            end
            for (dim, tag) in A.model.get_entities()
                dim in (1, 2) || continue
                tags, xyz, uv = G.get_nodes(dim, tag, true, true)
                @test length(uv) == dim * length(tags) && maximum(abs, A.model.get_value(dim, tag, uv) - xyz; init=0.0) <= 2e-11
            end
        end
    end
end

@testset "a hidden sweep is filled too, but keeps order one" begin
    # A swept Volume is meshed again although it is neither empty nor visible.
    for order in 1:2, hidden in (false, true)
        swept() do source, cap, volume, surfaces
            A.option("Mesh.ElementOrder", order); G.generate(3)
            linear(count) = Dict((t > 7 ? t - 7 : t) => n for (t, n) in count)
            before, last = types(3, volume), G.get_max_element_tag()
            points = Dict(n => place(n) for (t, _, ns) in zip(G.get_elements(3, volume)...)
                for c in Iterators.partition(ns, Tessella.Elements.msh_num_nodes(t)) for n in c[1:Tessella.Elements.msh_num_nodes(t > 7 ? t - 7 : t)])
            A.model.set_visibility([(3, volume)], hidden ? 0 : 1)
            A.option("Mesh.MeshOnlyVisible", 1); G.generate(3)
            after = types(3, volume)
            @test keys(after) == Set(order == 2 && !hidden ? (11, 14) : (4, 7)) && linear(after) == linear(before)
            @test minimum(reduce(vcat, G.get_elements(3, volume)[2])) > last && all(place(n) == p for (n, p) in points)
            @test G.get_element_types(2, source) == [order == 2 ? 10 : 3] && A.model.get_visibility(3, volume) == (hidden ? 0 : 1)
            @test measure(3, volume) ≈ 1 atol = 2e-11
        end
    end
end
end
