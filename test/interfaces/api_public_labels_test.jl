module APIPublicLabelsTest
# Tags that the user chose stay with their node or element through every operation, and
# new ones start after the largest tag ever used. Tags and counts are Gmsh 4.15.2's.
using Test, Tessella
using Tessella.Elements: MixedMesh, ElementBlock, lagrange_nodes, msh_dimension
include("api_mesh_common.jl")

# The unit square with 8 triangles, 8 lines and 4 points (2 triangles for n = 2).
labelled(order=1; n=3) = (A.clear(); A.option("Mesh.Renumber", 0); square(; n); A.model.add_physical_group(2, [1]; tag=99);
    G.generate(2); order == 2 && G.set_order(2))
const TETRAHEDRON = [0.0 1 0 0; 0 0 1 0; 0 0 0 1]
# A tetrahedron, a hexahedron and a pyramid with tags far apart, in Volumes 11, 22 and 33.
function three_solids(order=1; volumes=(11, 22, 33))
    A.clear(); A.option("Mesh.Renumber", 0); foreach(v -> A.model.add_discrete_entity(3, v), unique(volumes))
    for (type, v, first, tag) in ((4, volumes[1], 101, 1001), (5, volumes[2], 211, 7007), (7, volumes[3], 311, 9009))
        places = lagrange_nodes(type) .+ [first / 10, 0, 0]; n = first .+ 4 .* (0:size(places, 2)-1)
        G.add_nodes(3, v, n, vec(places)); G.add_elements_by_type(v, type, [tag], n)
    end
    G.generate(3); order == 2 && G.set_order(2)
end
function add_triangle(surface, nodes, tag; x=0)
    G.add_nodes(2, surface, nodes, [x, 0, 0, x + 1, 0, 0, x, 1, 0]); G.add_elements_by_type(surface, 2, [tag], nodes)
end

# ------------------------------------------------------------------ renumber
# What is known of an element, but for its tag.
function known(tag)
    e = G.get_element(tag)
    return (e, G.get_jacobian(tag, [0.2, 0.2, 0.0]), G.get_element_qualities([tag], "volume"), G.get_element_qualities([tag], "minEdge"),
            G.get_keys_for_element(tag, "Lagrange"), G.get_visibility([tag]))
end
# Renumbers elements and says what else changed; `after` are all the new tags.
function renumbered(old, new, after)
    ids = elements(); G.set_visibility(ids[1:2:end], 0)
    before = known.(ids); lists = G.get_elements(); points = G.get_nodes()
    top = max(G.get_max_element_tag(), maximum(after))
    G.renumber_elements(old, new)
    return [name for (name, same) in ("tags" => elements() == after, "elements" => known.(after) == before, "nodes" => G.get_nodes() == points,
        "connectivity" => G.get_elements()[[1, 3]] == lists[[1, 3]], "largest tag" => G.get_max_element_tag() == top) if !same]
end

@testset "an element keeps all but its tag" begin
    session() do
        for (volumes, cases) in ((11, 22, 33) => [(Int[], Int[], [1, 2, 3]), ([1001], [55], [55, 56, 57]), ([666666], [44], [45, 46, 47]),
                    ([1001, 1001], [17, 18], [18, 19, 20]), ([1001, 7007, 9009], [7007, 9009, 1001], [7007, 9009, 1001]),
                    ([1001, 7007, 9009], [1, 2, 3], [1, 2, 3]), ([1001, 7007, 9009], [12001, 15001, 17001], [12001, 15001, 17001])],
                (91, 91, 91) => [([1001, 7007, 9009], [7007, 9009, 1001], [7007, 9009, 1001])]), (old, new, after) in cases
            three_solids(; volumes)
            @test renumbered(old, new, after) == []
            next = G.get_max_element_tag() + 1; first = G.get_max_node_tag() + 1
            G.add_nodes(3, volumes[1], UInt64[], vec(TETRAHEDRON)); G.add_elements_by_type(volumes[1], 4, UInt64[], first:first+3)
            @test G.get_element(next)[2] == first:first+3
        end
        moved() = (labelled(2); n = G.get_elements_by_type(9, 1)[2]; G.set_node(n[4], place(n[1]), G.get_node(n[4])[2]))
        for make in (labelled, () -> labelled(2), moved, () -> three_solids(2))
            make(); ids = elements()
            @test renumbered(ids, reverse(ids) .+ 1000, reverse(ids) .+ 1000) == []
            changed = elements()
            @test accepted(ArgumentError, [(G.renumber_elements, (changed, fill(77, length(changed)))), (G.renumber_elements, (changed, changed[1:end-1]))]) == []
            # The nodes too, twice: the second time in the opposite order.
            n, xyz, uv = G.get_nodes(); records = G.get_node.(n)
            for new in (10003 .+ 7 .* (0:length(n)-1), reverse(10003 .+ 7 .* (0:length(n)-1)))
                G.renumber_nodes(nodes(), new)
                @test G.get_nodes() == (new, xyz, uv) && G.get_node.(new) == records && elements() == changed
            end
        end
        # Before a mesh is made, for an element that uses the nodes of another Surface too.
        A.clear(); A.option("Mesh.Renumber", 0); foreach(s -> A.model.add_discrete_entity(2, s), 1:2); add_triangle(1, 1:3, 7); G.add_elements_by_type(2, 2, [8], [1, 3, 2])
        G.renumber_nodes(1:3, 11:13); @test [G.get_elements(2, s)[3] for s in 1:2] == [[[11, 12, 13]], [[11, 13, 12]]] && sort(nodes()) == 11:13
        # Elements are found in the order of the search, not of the tags.
        for order in 1:2
            labelled(order); ids = elements(); found() = G.get_elements_by_coordinates(0.5, 0.5, 0, 2, true)
            new = Dict(zip(ids, reverse(ids) .+ 1000)); before = found()
            G.renumber_elements(ids, reverse(ids) .+ 1000)
            @test found() == [new[t] for t in before] && G.get_element_by_coordinates(0.5, 0.5, 0, 2, true)[1] == new[before[1]]
        end
    end
end

@testset "orientations and keys follow the tags" begin
    session() do
        labelled(); n = nodes(); G.renumber_nodes(n, reverse(n) .+ 2000)
        tags, ids = G.get_elements_by_type(2)
        # The rank of the order of the three tags among its six.
        rank(a, b, c) = 2 * ((b < a) + (c < a)) + (c < b)
        ranks = [rank(ids[3k-2:3k]...) for k in eachindex(tags)]
        @test G.get_basis_functions_orientation(2, "H1Legendre3") == ranks == [G.get_basis_functions_orientation_for_element(t, "H1Legendre3") for t in tags]
        for order in 1:2
            A.clear(); A.option("Mesh.Renumber", 0); A.model.add_discrete_entity(3, 1)
            G.add_nodes(3, 1, [9, 7, 5, 3], vec(TETRAHEDRON)); G.add_elements_by_type(1, 4, [1001], [9, 7, 5, 3]); G.generate(3)
            order == 2 && G.set_order(2)
            tag = only(elements()); type = order == 1 ? 4 : 11
            # The inner function of a tetrahedron is named by its tag.
            @test tag == 1000 + order && G.get_keys_for_element(tag, "H1Legendre4")[2][end] == G.get_keys(type, "H1Legendre4")[2][end] == tag
            @test G.get_basis_functions_orientation_for_element(tag, "H1Legendre4") == 23
            @test G.get_keys_for_element(tag, "Lagrange")[2] == G.get_element(tag)[2]
        end
    end
end

# ------------------------------------------------------------- order, refine
@testset "new tags start after the largest one used" begin
    session() do
        labelled(); ids = elements(); G.renumber_elements(ids, ids .+ 9000); n = nodes(); G.renumber_nodes(n, reverse(n) .+ 2000)
        last_node, last_element = G.get_max_node_tag(), G.get_max_element_tag(); old = nodes()
        G.set_order(2)
        @test minimum(setdiff(nodes(), old)) == last_node + 1 && old ⊆ nodes()
        tags, lists = G.get_elements_by_type(9)
        @test minimum(tags) > last_element && G.get_nodes_by_element_type(9)[1] == lists
        of_group = G.get_nodes_for_physical_group(2, 99)
        @test of_group[1] == sort(unique(G.get_nodes(2, 1, true)[1])) && of_group[2] == reduce(vcat, place.(of_group[1]))
        # Orders of the inner functions: 3 corners, 3 x 4 on the edges, 6 inside.
        @test all(t -> length(G.get_keys_for_element(t, "H1Legendre5")[2]) == 21, tags)
        # Reordering, removing and moving elements.
        before = known.(tags); G.reorder_elements(9, 1, 7:-1:0)
        @test G.get_elements_by_type(9)[1] == reverse(tags) && known.(tags) == before
        G.remove_elements(2, 1, [tags[1]])
        @test sort(G.get_elements_by_type(9)[1]) == sort(tags[2:end]) && known.(tags[2:end]) == before[2:end]
        xyz = G.get_nodes()[2]; G.affine_transform([1.0, 0, 0, 2, 0, 1, 0, 3, 0, 0, 1, 4])
        @test G.get_nodes()[2] ≈ xyz + repeat([2, 3, 4], length(nodes())) atol=2e-11
        G.clear([(2, 1)]); @test G.get_max_element_tag() >= maximum(tags)

        labelled(2); ids = elements(); G.renumber_elements(ids, ids .+ 9000); last_element = G.get_max_element_tag()
        old = Dict(t => place(t) for t in nodes()); G.refine()
        @test keys(types()) == Set([1, 2, 15]) && minimum([G.get_elements_by_type(1)[1]; G.get_elements_by_type(2)[1]]) > last_element
        @test G.get_elements_by_type(15)[1] == 9001:9004 && consistent()
        @test all(place(t) == old[t] for t in nodes() if haskey(old, t))
        @test [measure(1), measure(2)] ≈ [4, 1] atol=2e-11
        n = nodes(); G.set_order(1); @test nodes() == n
        last_node = G.get_max_node_tag(); G.set_order(2)
        @test minimum(setdiff(nodes(), n)) == last_node + 1
    end
end

@testset "elements added to a generated mesh" begin
    session() do
        for order in 1:2
            labelled(order); ids = elements(); G.renumber_elements(ids, ids .+ 9000)
            n, e = G.get_max_node_tag(), G.get_max_element_tag(); count = length(nodes())
            G.add_nodes(2, 1, UInt64[], [0.0, 0, 0, 1, 0, 0, 0, 1, 0]); G.add_elements_by_type(1, 2, UInt64[], n+1:n+3)
            @test G.get_element(e + 1) == (2, n+1:n+3, 2, 1)
            @test accepted(ArgumentError, [(G.add_nodes, (2, 1, nodes()[1:1], [0.0, 0, 0])), (G.add_elements_by_type, (1, 2, [ids[1] + 9000], n+1:n+3))]) == []
            G.renumber_elements([e + 1], [77]); @test G.get_element(77) == (2, n+1:n+3, 2, 1) && length(nodes()) == count + 3
        end
        labelled(); t, n = G.get_elements_by_type(2, 1)
        @test accepted(ArgumentError, [(G.add_elements_by_type, (1, 2, t[1:1], n[1:3])), (G.set_order, (0,)), (G.generate, (4,))]) == []

        # They are raised and refined with the others, on their own nodes.
        labelled(); ids = elements(); G.renumber_elements(ids, ids .+ 3000); add_triangle(1, 80:82, 700); old = nodes(); n = G.get_max_node_tag()
        G.set_order(2)
        @test minimum(setdiff(nodes(), old)) == n + 1 && types(2) == Dict(9 => 9)
        e = G.get_max_element_tag(); G.refine()
        @test types(2) == Dict(2 => 36) && minimum(G.get_elements(2)[2][1]) > e && place(80) == [0, 0, 0] && consistent()
        @test accepted(ErrorException("Unknown element 700"), [(G.get_element, (700,))]) == [] && A.logger.get_last_error() == "Unknown element 700"
        ids = G.get_elements(2)[2][1]
        @test accepted(ArgumentError, [(G.remove_elements, (2, 1, [ids[1], 999999]))]) == []
        G.remove_elements(2, 1, ids[[1, end]])
        @test elements() ∩ ids == ids[2:end-1] && place(80) == [0, 0, 0]
        three_solids(); G.add_nodes(3, 11, 80:83, vec(TETRAHEDRON)); G.add_elements_by_type(11, 4, [800], 80:83); G.refine()
        @test types(3, 11) == Dict(4 => 16) && minimum(elements()) > 9009 && consistent()

        # Nine triangles, two of them on the same corners.
        labelled(2); ids = elements(); G.renumber_elements(ids, ids .+ 1000); t, n = G.get_elements_by_type(9, 1)
        corners(list, k) = sort([sort(list[i:i+2]) for i in 1:k:length(list)])
        G.add_elements_by_type(1, 9, [7000], n[1:6]); expected = corners([n; n[1:6]], 6); old = Dict(t => place(t) for t in n)
        @test G.get_nodes_by_element_type(9, 1, false)[2][end-17:end] == reduce(vcat, place.(n[1:6]))
        @test G.get_barycenters(9, 1, false, false)[end-2:end] ≈ sum(place, n[1:6]) / 6 atol=2e-11
        G.set_order(1)
        @test types() == Dict(1 => 8, 2 => 9, 15 => 4) && consistent() && !(7000 in elements())
        @test corners(G.get_elements_by_type(2, 1)[2], 3) == expected && all(place(t) == old[t] for t in nodes())

        # A line on the middle of an edge keeps that node when the edge is divided.
        labelled(2); n = reshape(G.get_elements_by_type(9, 1)[2], 6, :); middle = first(t for t in n[4:6, :] if G.get_node(t)[3:4] == (2, 1))
        A.model.add_discrete_entity(1, 90); G.add_elements_by_type(90, 1, [900], [n[1], middle]); G.refine()
        @test types(1, 90) == Dict(1 => 2) && middle in G.get_elements(1, 90)[3][1] && consistent()
    end
end

@testset "elements of a discrete Curve and of Points in every operation" begin
    session() do
        line() = (A.model.add_discrete_entity(1, 90); G.add_nodes(1, 90, 6001:6002, [10.0, 0, 0, 11, 0, 0]); G.add_elements_by_type(90, 1, [7000], 6001:6002))
        places() = place.(G.get_elements(1, 90)[3][1])
        for order in 1:2
            labelled(2); line(); G.set_order(order)
            @test types(1, 90) == Dict((1, 8)[order] => 1) && places() == [[10, 0, 0], [11, 0, 0], [10.5, 0, 0]][1:order+1] && consistent()
        end
        for renumber in 0:1
            labelled(2); ids = elements(); G.renumber_elements(ids, ids .+ 1000); A.option("Mesh.ElementOrder", 2); line(); A.option("Mesh.Renumber", renumber)
            G.generate(2)
            @test types(1, 90) == Dict(8 => 1) && places() == [[10, 0, 0], [11, 0, 0], [10.5, 0, 0]] && consistent()
            @test measure(2) ≈ 1 atol=2e-11
            A.option("Mesh.ElementOrder", 1)
        end
        # Points keep their tags, all else is numbered on.
        labelled(2); ids = elements(); G.renumber_elements(ids, ids .+ 1000); A.option("Mesh.ElementOrder", 2)
        for (p, n, e, x) in ((91, 6001, 901, 10.0), (92, 6002, 902, 11.0))
            A.model.add_discrete_entity(0, p); G.add_nodes(0, p, [n], [x, 0, 0]); G.add_elements_by_type(p, 15, [e], [n])
        end
        lower() = [record(0, p) for p in entities(0)]
        before = lower(); n, e = G.get_max_node_tag(), G.get_max_element_tag(); G.generate(2)
        @test lower() == before && minimum(filter(>(n), nodes())) == n + 1 && consistent()
        @test measure(2) ≈ 1 atol=2e-11
        @test all(t > e for d in 1:2 for t in G.get_elements(d)[2][1])
        A.option("Mesh.ElementOrder", 1)
        for change in (() -> G.set_order(1), () -> G.set_order(2), () -> G.refine())
            change(); @test lower() == before
        end
    end
end

@testset "a Point's own node and element through all phases of a box, renumber $renumber" for renumber in 0:1
    session(("Mesh.Renumber", renumber)) do
        A.model.add_box(0, 0, 0, 1, 1, 1; tag=1); p = A.model.get_value(0, 1, Float64[])
        G.add_nodes(0, 1, [111], p); G.add_elements_by_type(1, 15, [777], [111])
        structured(n) = (foreach(c -> G.set_transfinite_curve(c, n), entities(1)); foreach(s -> (G.set_transfinite_surface(s); G.set_recombine(2, s)), entities(2)); G.set_transfinite_volume(1))
        n, e = renumber == 0 ? (111, 777) : (1, 1)
        structured(2)
        for (step, cells, count) in ((3, Dict(5 => 1), 8), (:raise, Dict(12 => 1), 27), (:lower, Dict(5 => 1), 8), (3, Dict(5 => 1), 8), (2, Dict{Int,Int}(), 8), (3, Dict(5 => 1), 8))
            step === :raise ? G.set_order(2) : step === :lower ? G.set_order(1) : G.generate(step)
            @test record(0, 1) == (([n], p, []), ([15], [[e]], [[n]])) && types(3) == cells && length(nodes()) == count && consistent()
        end
        unit = ([1.0, 0, 0, 0, 1, 0, 0, 0, 1], [1.0], p); name = (Int32[0], UInt64[n], p)
        @test wrong([(G.get_node, (n,), (p, Float64[], 0, 1)), (G.get_element, (e,), (Int32(15), UInt64[n], 0, 1)), (G.get_nodes_by_element_type, (15, 1, true), (UInt64[n], p, Float64[])),
            (G.get_barycenters, (15, 1, false, true), p), (G.get_local_coordinates_in_element, (e, p...), (0.0, 0.0, 0.0)), (G.get_elements_by_coordinates, (p..., 0, true), UInt64[e]),
            (G.get_element_by_coordinates, (p..., 0, true), (UInt64(e), Int32(15), UInt64[n], 0.0, 0.0, 0.0)), (G.get_jacobian, (e, zeros(3)), unit), (G.get_jacobians, (15, zeros(3), 1), unit),
            (G.get_basis_functions_orientation, (15, "Lagrange", 1), Int32[0]), (G.get_keys_for_element, (e, "Lagrange", true), name), (G.get_keys, (15, "Lagrange", 1, true), name)]) == []
        structured(3)
        for (dim, count) in ((1, 20), (0, 20), (3, 27))
            G.generate(dim)
            @test record(0, 1) == (([n], p, []), ([15], [[e]], [[n]])) && length(nodes()) == count && types(3) == (dim == 3 ? Dict(5 => 8) : Dict())
        end
    end
end

@testset "tags go on after those of another Volume" begin
    session(("Mesh.Renumber", 1)) do
        A.model.add_box(0, 0, 0, 1, 1, 1; tag=1); G.add_nodes(0, 1, [1], [0.0, 0, 1]); A.model.add_discrete_entity(3, 99)
        G.add_nodes(3, 99, 2:5, [10.0, 0, 0, 11, 0, 0, 10, 1, 0, 10, 0, 1]); G.add_elements_by_type(99, 4, [1], 2:5)
        foreach(c -> G.set_transfinite_curve(c, 2), entities(1)); foreach(s -> (G.set_transfinite_surface(s); G.set_recombine(2, s)), entities(2)); G.set_transfinite_volume(1)
        G.generate(3)
        @test (G.get_max_node_tag(), G.get_max_element_tag()) == (12, 28) && types() == Dict(15 => 8, 1 => 12, 3 => 6, 4 => 1, 5 => 1)
        G.add_nodes(3, 99, UInt64[], [12.0, 2, 2]); n = [G.get_elements_by_type(4, 99)[2][2:4]; 13]
        G.add_elements_by_type(99, 4, UInt64[], n)
        @test place(13) == [12, 2, 2] && G.get_element(29)[2] == n
        @test G.get_element_qualities([29], "volume") ≈ [5/6] atol=2e-11
        G.set_order(2)
        @test consistent() && count(t -> place(t) == [12, 2, 2], nodes()) == 1 && types(3, 99) == Dict(11 => 2)
        @test measure(3, 99) ≈ 1 atol=2e-11
    end
end

# ------------------------------------------------------- periodic, duplicates
@testset "periodic nodes, names and data keep the new tags" begin
    session() do
        square(n=3); G.set_periodic(1, [3], [1], [1.0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 1, 0]); G.generate(2)
        pairs = G.get_periodic_nodes(1, 3); lists = G.get_periodic_keys(1, "Lagrange", 3)
        @test length(pairs.slave_nodes) == 3 && place.(pairs.slave_nodes) ≈ [p + [0, 1, 0] for p in place.(pairs.master_nodes)]
        n = nodes(); new = Dict(zip(n, reverse(n) .+ 2000)); e = elements(); G.renumber_elements(e, e .+ 1000); G.renumber_nodes(n, reverse(n) .+ 2000)
        @test G.get_periodic_nodes(1, 3)[(:slave_nodes, :master_nodes)] == map(v -> [new[t] for t in v], pairs[(:slave_nodes, :master_nodes)])
        renamed = G.get_periodic_keys(1, "Lagrange", 3)
        @test renamed[4:5] == map(v -> [new[t] for t in v], lists[4:5]) && renamed[6:7] == lists[6:7]
        # The same from a file with data and a comment.
        mktempdir() do dir
            path = joinpath(dir, "square.msh"); A.option("Mesh.SaveAll", 1); A.write(path); t = elements()[1]
            open(io -> print(io, "\$PhysicalNames\n1\n2 42 \"plate\"\n\$EndPhysicalNames\n\$ElementData\n1\n\"field\"\n1\n0\n3\n0\n1\n1\n$t 3\n\$EndElementData\n\$Comments\nkept\n\$EndComments\n"), path, "a")
            A.model.add("file"); open_with_data(path); before = A.LAST_MESH[]; pairs = G.get_periodic_nodes(1, 3); ids = elements(); G.renumber_elements(ids, reverse(ids)); after = A.LAST_MESH[]
            @test G.get_periodic_nodes(1, 3) == pairs
            for part in (:data_sections, :ancillary_sections, :periodic_links, :physical_names)
                @test repr(getfield(after, part)) == repr(getfield(before, part))
            end
        end
    end
end

@testset "duplicate nodes and elements of order 2" begin
    session() do
        A.option("Mesh.Renumber", 0); foreach(v -> A.model.add_discrete_entity(3, v), 1:2)
        G.add_nodes(3, 1, 1:8, [vec(TETRAHEDRON); vec(TETRAHEDRON)]); G.add_elements_by_type(1, 4, [700, 800], 1:8); G.generate(3); G.set_order(2)
        n = nodes(); G.renumber_nodes(n, reverse(n) .+ 1000); a, b = [G.get_element(t)[2] for t in elements()]
        G.add_elements_by_type(2, 4, [900], [b[5]; b[2:4]])
        @test issubset([a[1:5]; b[1:5]], G.get_duplicate_nodes())
        # Of two nodes the first in the mesh stays, whatever its tag.
        G.remove_duplicate_nodes()
        @test G.get_element(900)[2] == [a[5]; a[2:4]] && sort(nodes()) == sort(a) && G.get_element(801)[2] == G.get_element(802)[2] == a
        G.set_visibility([801], 0); G.remove_duplicate_elements()
        @test G.get_elements_by_type(11)[1] == [801] && G.get_visibility([801]) == [0]
        @test G.get_element_qualities([801], "volume") ≈ [1/6] atol=2e-11
        G.add_nodes(3, 2, [3000], place(a[5])); G.add_elements_by_type(2, 4, [901], [3000; a[2:4]]); G.remove_duplicate_nodes()
        @test G.get_element(901)[2] == [a[5]; a[2:4]] && !(3000 in nodes()) && G.get_max_node_tag() == 3000
    end
end

# ------------------------------------------------------------------ recombine
@testset "recombine keeps the nodes and numbers on" begin
    session(("Mesh.RecombinationAlgorithm", 0)) do
        labelled(n=2); n = nodes(); G.renumber_nodes(n, 10003 .+ 7 .* (0:3)); G.renumber_elements(G.get_elements(2, 1)[2][1], [30001, 30012])
        for (p, node, tag) in ((41000, 20001, 60001), (41001, 20003, 90001))
            A.model.add_discrete_entity(0, p); G.add_nodes(0, p, [node], [10.0, 10, 10]); G.add_elements_by_type(p, 15, [tag], [node])
        end
        G.remove_elements(0, 41001, [90001]); A.model.add_discrete_entity(2, 52000)
        G.add_nodes(2, 52000, [20005], [10.0, 10, 10]); G.add_elements_by_type(52000, 2, [65001], [10003, 10010, 20005])
        others = [record(e...) for e in ((0, 41000), (2, 52000))]; before = G.get_nodes()
        G.set_recombine(2, 1); G.recombine()
        @test G.get_elements(2, 1)[1:2] == ([3], [[90003]]) && G.get_max_element_tag() == 90003 && G.get_nodes() == before
        @test Set(G.get_element(90003)[2]) == Set(10003:7:10024) && measure(2, 1) ≈ 1 && G.get_barycenters(3, 1, false, false) == [0.5, 0.5, 0]
        @test [record(e...) for e in ((0, 41000), (2, 52000))] == others && consistent()

        # Triangles of order 2 stay, with their moved node.
        labelled(2; n=2); middle = only(G.get_nodes(2, 1)[1]); G.set_node(middle, [0.45, 0.55, 0.01], Float64[]); before = state()
        G.set_recombine(2, 1); G.recombine()
        @test state() == before && place(middle) == [0.45, 0.55, 0.01]
        # No tag is left.
        labelled(n=2); A.model.add_discrete_entity(0, 41000); G.add_nodes(0, 41000, [50001], [10.0, 10, 10]); G.add_elements_by_type(41000, 15, [typemax(Int32)], [50001])
        G.set_recombine(2, 1); G.create_edges(); G.create_faces()
        @test accepted("recombined element tags exceed Int32", [(G.recombine, ())]; kept=() -> (state(), G.get_all_edges(), G.get_all_faces(3))) == []
        # Blossom takes the pair that the simple algorithm below refuses.
        A.option("Mesh.RecombinationAlgorithm", 1); labelled(n=2); G.set_recombine(2, 1, 0.5); G.recombine()
        @test types(2) == Dict(3 => 1)
    end
end

@testset "the simple algorithm: angle, and a Curve on the diagonal" begin
    session(("Mesh.RecombinationAlgorithm", 0), ("Mesh.Renumber", 0)) do
        places = [0.0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0]; n = 10003:7:10024; triangles = n[[1, 2, 3, 1, 3, 4]]
        # Only a Curve with a line between the triangles keeps them apart.
        for (diagonal, angle, type, last) in ((:none, 0.5, 2, 90002), (:none, 1.0, 2, 90002), (:none, 1.01, 3, 90003), (:embedded, 45, 2, 90001), (:boundary, 45, 2, 90001), (:empty, 45, 3, 90003))
            A.clear()
            if diagonal in (:embedded, :empty)
                square(); A.model.add_line(1, 3; tag=11); foreach(k -> G.add_nodes(0, k, [n[k]], places[3k-2:3k]), 1:4); G.embed(1, [11], 2, 1)
            else
                diagonal === :boundary && A.model.add_discrete_entity(1, 11)
                A.model.add_discrete_entity(2, 1, diagonal === :boundary ? [11] : Int[]); G.add_nodes(2, 1, n, places)
            end
            G.add_elements_by_type(1, 2, [30001, 30012], triangles)
            diagonal in (:embedded, :boundary) && G.add_elements_by_type(11, 1, [40001], n[[1, 3]])
            A.model.add_discrete_entity(0, 41001); G.add_nodes(0, 41001, [20003], [12.0, 12, 12]); G.add_elements_by_type(41001, 15, [90001], [20003]); G.remove_elements(0, 41001, [90001])
            G.set_recombine(2, 1, angle); G.recombine(); found = G.get_elements(2, 1)
            @test found[1] == [type] && G.get_max_element_tag() == last && place.(n) == [places[3k-2:3k] for k in 1:4]
            @test type == 2 ? found[2:3] == ([[30001, 30012]], [triangles]) : found[2] == [[90003]] && Set(found[3][1]) == Set(n)
        end
    end
end

# ------------------------------------------------------- measures and memory
@testset "sizes of points, lines and triangles" begin
    session() do
        for order in 1:2
            labelled(order); before = state()
            for (type, volume, shortest, longest) in ((15, 1, 1e25, 0), ((1, 8)[order], 0.5, 0.5, 0.5), ((2, 9)[order], 0.125, 0.5, sqrt(0.5))), (name, value) in (("volume", volume), ("minEdge", shortest), ("maxEdge", longest))
                t = G.get_elements_by_type(type)[1]; found = G.get_element_qualities(t, name)
                @test length(t) == (type == 15 ? 4 : 8) && isapprox(found, fill(value, length(t)); atol=2e-11, rtol=0) && found == [only(G.get_element_qualities([e], name)) for e in t]
            end
            @test G.get_element_qualities(UInt64[], "volume") == Float64[] && state() == before
        end
    end
end

@testset "memory grows with the elements" begin
    session() do
        points_lines(n) = MixedMesh([(1:4n)'; zeros(2, 4n)], [ElementBlock(15, reshape(Int32.(1:4:4n), 1, n)), ElementBlock(8, reduce(hcat, [Int32[4k-2, 4k, 4k-1] for k in 1:n]))])
        measures(n) = (mesh = points_lines(n); tags = UInt64.(1:2n); () -> A.mesh_element_qualities(mesh, tags, "volume"))
        @test measures(2)() == [1, 1, 2, 2]
        # Element tags kept with the mesh, and with an entity before any mesh is generated.
        function triangles(n, generated)
            A.clear(); A.model.add_discrete_entity(2, 1); G.add_nodes(2, 1, 1:3n, reduce(vcat, [[3.0k, 0, 0, 3k + 1, 0, 0, 3k, 1, 0] for k in 1:n]))
            G.add_elements_by_type(1, 2, 1:n, 1:3n); generated && G.generate(2)
            G.renumber_elements(1:n, 10001:10000+n); G.renumber_elements()
            @test elements() == 1:n && G.get_max_element_tag() == 10000 + n
            return G.renumber_elements
        end
        memory(f) = (f(); minimum(@allocated(f()) for _ in 1:3))
        for make in (measures, n -> triangles(n, false), n -> triangles(n, true))
            small, large = [memory(make(n)) for n in (1000, 4000)]
            @test large <= 6.25small + 262144
        end
    end
end

end
