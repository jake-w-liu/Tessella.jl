module APINativeRecombineTest
# mesh.recombine: pairs of triangles, contraction of diamonds and relocation of nodes,
# compared with Gmsh 4.15.2.
using Test, Tessella
include("api_mesh_common.jl")

const DIAMONDS = ("Mesh.Renumber" => 0, "Mesh.Smoothing" => 0, "Mesh.RecombineOptimizeTopology" => 5)
flat(points) = Float64[x for p in points for x in p]
tag_lists(type, entity) = Int.(G.get_elements_by_type(type, entity)[2])
quads(entity=1) = G.get_elements(2, entity)

# ------------------------------------------------------------------ diamonds
# Seven quadrangles in an octagon: the inner one, 9 10 11 12, is a diamond whose nodes
# 9 and 11 have three quadrangles.
const XY = [(-1, 0), (-0.7, -0.7), (0, -1), (0.7, -0.7), (1, 0), (0.7, 0.7), (0, 1), (-0.7, 0.7), (-0.3, 0), (0, -0.3), (0.3, 0), (0, 0.3)]
const CELLS = [9 9 10 10 11 12 12; 10 1 2 4 5 6 8; 11 2 3 5 6 7 1; 12 10 4 11 12 8 9]
# The quadrangles 2 to 7 are left, with the node `keep` for both.
contracted(keep=9) = ([3], [2:7], [replace(vec(CELLS[:, 2:end]), 9 => keep, 11 => keep)])
nodes_without(drop) = filter(!=(drop), 1:12)

function octagon(; inner=XY[9:12], rotation=0, parameters=true, offset=0.0)
    A.clear(); points = [(x + offset, y + offset, 0.0) for (x, y) in [XY[1:8]; inner]]
    foreach(i -> A.model.add_point(points[i]...; tag=i), 1:8); foreach(i -> A.model.add_line(i, mod1(i + 1, 8); tag=i), 1:8)
    A.model.add_curve_loop(1:8; tag=1); A.model.add_plane_surface([1]; tag=1)
    foreach(i -> G.add_nodes(0, i, [i], collect(points[i])), 1:8)
    xyz = flat(points[9:12]); G.add_nodes(2, 1, 9:12, xyz, parameters ? A.model.get_parametrization(2, 1, xyz) : Float64[])
    G.add_elements_by_type(1, 3, 1:7, vec([circshift(CELLS[:, 1], rotation) CELLS[:, 2:end]]))
end

@testset "a diamond in a plane is contracted" begin
    session(DIAMONDS...) do
        for (rotation, keep, drop) in ((0, 9, 11), (2, 11, 9)), parameters in (false, true), offset in (0.0, 1e9)
            octagon(; rotation, parameters, offset); before = G.get_node.(1:12)
            G.recombine()
            @test quads() == contracted(keep) && sort(nodes()) == nodes_without(drop)
            @test place(keep) == [offset, offset, 0]
            @test G.get_node(keep)[2] == (parameters ? A.model.get_parametrization(2, 1, [offset, offset, 0.0]) : [])
            others = filter(!in((9, 11)), 1:12)
            @test G.get_node.(others) == before[others]
            @test G.get_max_node_tag() == 12 && G.get_max_element_tag() == 7
            once = state(); G.recombine()
            @test state() == once
        end
        # Two triangles become the diamond first; the new quadrangle gets the tag 9 or 10.
        octagon(parameters=false); G.remove_elements(2, 1, [1]); G.add_elements_by_type(1, 2, [1, 8], [9, 10, 11, 9, 11, 12])
        G.recombine()
        @test quads() == contracted(11) && place(11) == [0, 0, 0] && G.get_max_element_tag() == 10
        # Also with a field for boundary layers.
        octagon(); G.field.set_as_boundary_layer(G.field.add("BoundaryLayer")); G.recombine()
        @test quads() == contracted() && place(9) == [0, 0, 0]
    end
end

@testset "a diamond that stays" begin
    session(DIAMONDS...) do
        # The worst neighbour must improve: thin diamonds stay.
        for (a, b, gone) in ((0.05, 0.3, false), (0.1, 0.2, false), (0.1, 0.3, false), (0.2, 0.5, false), (0.1, 0.1, true), (0.2, 0.4, true), (0.3, 0.6, true))
            octagon(inner=[(-a, 0), (0, -b), (a, 0), (0, b)]); G.recombine()
            @test (a, b, types(2, 1)) == (a, b, Dict(3 => (gone ? 6 : 7))) && (11 in nodes()) == !gone
        end
        # The neighbours would not be convex.
        octagon(inner=[(-0.68, -0.14), (-0.21, -0.56), (0.57, -0.12), (-0.26, 0.08)]); before = (state(), G.get_node.(1:12))
        G.recombine(); @test (state(), G.get_node.(1:12)) == before
        A.option("Mesh.RecombineOptimizeTopology", 0); octagon(); before = (state(), G.get_node.(1:12))
        G.recombine(); @test (state(), G.get_node.(1:12)) == before
        A.option("Mesh.RecombineOptimizeTopology", 5)
        # Four corners with three quadrangles each.
        A.clear(); corners = [(-1, 0, 0), (0, -1, 0), (1, 0, 0), (0, 1, 0)]
        foreach(i -> A.model.add_point(corners[i]...; tag=i), 1:4); foreach(i -> A.model.add_line(i, mod1(i + 1, 4); tag=i), 1:4)
        A.model.add_curve_loop(1:4; tag=1); A.model.add_plane_surface([1]; tag=1)
        foreach(i -> G.add_nodes(0, i, [i], collect(corners[i])), 1:4); G.add_nodes(2, 1, 5:8, flat((x, y, 0) for (x, y) in XY[9:12]))
        G.add_elements_by_type(1, 3, 1:5, [5, 6, 7, 8, 5, 1, 2, 6, 5, 8, 4, 1, 7, 6, 2, 3, 7, 3, 4, 8]); before = state()
        G.recombine(); @test state() == before
    end
end

# A B-spline Surface over [-1, 1]^2 with the octagon on it. With `boundary` the nodes 1
# to 8 are the corners and the middles of its Curves.
function patch(kind; parameters=true, boundary=false)
    A.clear(); n = kind === :saddle ? 2 : 3; at = range(-1, 1; length=n)
    height(i, j) = kind === :saddle ? 0.2at[i] * at[j] : 0.2(1, -1, 1)[i] + 0.1(1, -1, 1)[j]
    face = A.model.occ.add_bspline_surface([A.model.occ.add_point(at[i], at[j], height(i, j)) for j in 1:n for i in 1:n], n; degree_u=n-1, degree_v=n-1)
    A.model.occ.synchronize()
    xy = boundary ? [(-1, -1), (0, -1), (1, -1), (1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), XY[9:12]...] : XY
    uv = flat((p .+ 1) ./ 2 for p in xy); xyz = A.model.get_value(2, face, uv); node(i) = xyz[3i-2:3i]
    if boundary
        lower = [[(d, t, A.model.get_value(d, t, Float64[]), Float64[]) for (d, t) in A.model.get_boundary([(2, face)], false, false, true)];
                 [(d, t, A.model.get_value(d, t, [0.5]), [0.5]) for (d, t) in A.model.get_boundary([(2, face)], false, false)]]
        for i in 1:8
            d, t, _, u = argmin(e -> sum(abs2, e[3] - node(i)), lower)
            G.add_nodes(d, t, [i], node(i), u)
        end
    else
        outer = [A.model.occ.add_point(node(i)...) for i in 1:8]; A.model.occ.synchronize()
        foreach(i -> G.add_nodes(0, outer[i], [i], node(i)), 1:8)
    end
    G.add_nodes(2, face, 9:12, xyz[25:36], parameters ? uv[17:24] : Float64[]); G.add_elements_by_type(face, 3, 1:7, vec(CELLS))
    return face
end

function disk(stored)
    A.clear(); face = A.model.occ.add_disk(0, 0, 0, 1, 1); A.model.occ.synchronize()
    curve = A.model.get_boundary([(2, face)], false, false)[1][2]; vertex = A.model.get_boundary([(1, curve)], false, false)[1][2]
    for (i, t) in enumerate((pi, 5pi/4, 3pi/2, 7pi/4, 0, pi/4, pi/2, 3pi/4))
        p = [cos(t), sin(t), 0]
        i == 5 ? G.add_nodes(0, vertex, [i], p) : G.add_nodes(1, curve, [i], p, stored ? A.model.get_parametrization(1, curve, p) : Float64[])
    end
    xyz = flat((x, y, 0) for (x, y) in XY[9:12]); G.add_nodes(2, face, 9:12, xyz, A.model.get_parametrization(2, face, xyz))
    G.add_elements_by_type(face, 3, 1:7, [9, 10, 11, 12, 9, 1, 2, 10, 10, 2, 3, 4, 10, 4, 5, 11, 11, 5, 6, 12, 12, 6, 7, 8, 12, 8, 1, 9])
    return face
end

@testset "a diamond on a curved Surface" begin
    session(DIAMONDS...) do
        # The node goes to the middle of the parameters.
        for kind in (:saddle, :paraboloid), parameters in (false, true)
            face = patch(kind; parameters); before = G.get_node.(1:12); G.recombine()
            @test quads(face) == contracted() && sort(nodes()) == nodes_without(11)
            @test place(9) ≈ A.model.get_value(2, face, [0.5, 0.5]) atol=1e-9
            @test parameters ? isapprox(G.get_node(9)[2], [0.5, 0.5]; atol=1e-9) : isempty(G.get_node(9)[2])
            @test G.get_node.([1:8; 10; 12]) == before[[1:8; 10; 12]]
        end
        # Then the nodes 9, 10 and 12 are smoothed. Places and parameters of Gmsh.
        A.option("Mesh.Smoothing", 1)
        for (make, expected) in (
                (() -> patch(:saddle; boundary=true), [([-1.6667334925779542e-05, -0.0015708059524401907, 5.236229782563144e-09], [0.4999916663325371, 0.4992145970237799]),
                    ([0.28250187434767016, -0.31353320807710716, -0.017714743790404167], [0.6412509371738351, 0.3432333959614464]),
                    ([-0.28567507660559954, 0.30630616754357964, -0.017500807575555947], [0.3571624616972002, 0.6531530837717898])]),
                (() -> patch(:paraboloid; boundary=true), [([0.0004017815550130255, -0.001206750126336864, 1.779102703263345e-07], [0.5002008907775065, 0.4993966249368315]),
                    ([0.3090992303389566, -0.3241954118062478, 0.029618733342849334], [0.6545496151694783, 0.33790229409687617]),
                    ([-0.31090888993330257, 0.3204154472780707, 0.029599473453352305], [0.34454555503334877, 0.6602077236390353])]),
                (() -> disk(true), [([0, 0, 0], [0, 0]), ([0, -0.4142135729975656, 0], [0, -0.4142135729975657]), ([0, 0.41421357299756567, 0], [0, 0.41421357299756556])]),
                (() -> disk(false), [([0.18313912161055637, 2.226160334420496e-05, 0], [0.18313912161055643, 2.2261603344117582e-05]),
                    ([0.189351618074891, -0.2180360975566466, 0], [0.18935161807489106, -0.21803609755664669]),
                    ([0.18949738649103004, 0.21874093267138872, 0], [0.1894973864910301, 0.21874093267138864])]))
            face = make(); before = G.get_node.(1:8); G.recombine()
            @test quads(face) == contracted() && sort(nodes()) == nodes_without(11) && G.get_node.(1:8) == before
            for (n, (xyz, uv)) in zip((9, 10, 12), expected)
                got = G.get_node(n)
                @test got[1] ≈ xyz atol=2e-12
                @test got[2] ≈ uv atol=2e-12
                @test A.model.get_value(2, face, got[2]) ≈ xyz atol=2e-12
                @test got[3:4] == (2, face)
            end
        end
    end
end

# ---------------------------------------------------------------- relocation
# The unit square with four quadrangles around the node 10009.
function four_quads(stored)
    A.clear(); square(size=0.1)
    foreach((t, p) -> G.add_nodes(0, t, [10000 + t], collect(Float64, p)), 1:4, ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)))
    for (t, p) in enumerate(([0.5, 0, 0], [1, 0.5, 0], [0.5, 1, 0], [0, 0.5, 0]))
        G.add_nodes(1, t, [10004 + t], p, A.model.get_parametrization(1, t, p))
        G.add_elements_by_type(t, 1, [20000 + 2t - 1, 20000 + 2t], 10000 .+ [t, 4 + t, 4 + t, mod1(t + 1, 4)])
    end
    p = [0.25, 0.3, 0]; G.add_nodes(2, 1, [10009], p, stored ? A.model.get_parametrization(2, 1, p) : Float64[])
    G.add_elements_by_type(1, 3, 30001:30004, 10000 .+ [1, 5, 9, 8, 5, 2, 6, 9, 9, 6, 3, 7, 8, 9, 7, 4])
end

@testset "a node of a plane is relocated" begin
    session(("Mesh.Renumber", 0)) do
        @test A.option.(["Mesh.RecombineNodeRepositioning", "Mesh.RecombineOptimizeTopology", "Mesh.Smoothing", "Mesh.RecombineMinimumQuality"]) == [1, 5, 1, 0.01]
        for (reposition, topology, xyz) in ((0, 0, [0.25, 0.3, 0]), (0, 5, [0.25, 0.3, 0]), (1, 0, [0.484375, 0.4875, 0]), (1, 5, [0.49609375, 0.496875, 0])), stored in (true, false)
            A.option("Mesh.RecombineNodeRepositioning", reposition); A.option("Mesh.RecombineOptimizeTopology", topology)
            four_quads(stored); before = (G.get_elements(), G.get_node.(10001:10008)); G.recombine()
            got = G.get_node(10009)
            @test got[1] ≈ xyz atol=1e-12
            # The first parameter of this Surface is y.
            @test stored ? isapprox(got[2], xyz[[2, 1]]; atol=1e-12) : isempty(got[2])
            @test got[3:4] == (2, 1) && (G.get_elements(), G.get_node.(10001:10008)) == before
            @test G.get_max_node_tag() == 10009 && G.get_max_element_tag() == 30004
        end
    end
end

# Gmsh moves no node whose cells touch the seam.
@testset "the nodes beside a seam stay" begin
    session(("Mesh.MeshSizeMax", 0.12), ("Mesh.RecombinationAlgorithm", 0), ("Mesh.RecombineOptimizeTopology", 0), ("Mesh.RecombineMinimumQuality", 0)) do
        A.model.occ.add_cylinder(0, 0, 0, 0, 0, 1, 0.5); A.model.occ.synchronize(); G.generate(2)
        side = only(t for t in entities(2) if A.model.get_type(2, t) == "Cylinder")
        seam = only(unique(abs(t) for (_, t) in A.model.get_boundary([(2, side)], false, false) if A.model.get_type(1, abs(t)) == "Line"))
        inner = G.get_nodes(2, side)[1]; before = place.(inner); G.recombine()
        list = quads(side); on_seam = Set(G.get_nodes(1, seam)[1]); beside = Set{UInt64}()
        for (type, n) in zip(list[1], list[3]), cell in Iterators.partition(n, type == 3 ? 4 : 3)
            isdisjoint(cell, on_seam) || union!(beside, cell)
        end
        still = [place(n) == p for (n, p) in zip(inner, before)]; near = in.(inner, Ref(beside))
        @test 3 in list[1] && count(near) > 10 && all(still[near]) && !all(still[.!near])
    end
end

# A refused contraction puts both nodes back, but the first one keeps a parameter of the
# other. Without smoothing nothing moves it afterwards.
@testset "a refused contraction leaves the node in its place" begin
    session(("Mesh.MeshSizeMax", 0.2), ("Mesh.Smoothing", 0), ("Mesh.RecombineAll", 1)) do
        A.model.occ.add_rectangle(0, 0, 0, 3, 1); A.model.occ.synchronize(); G.generate(2)
        @test types(2, 1) == Dict(3 => 103) && length(G.get_nodes(2, 1)[1]) == 82
        for (n, xyz, uv) in ((74, [1.5874579933433812, 0.5003829086102161, 0], [0.08745799334338114, -0.000651185327561964]),
                (77, [1.774924989675744, 0.4976253247761414, 0], [0.2749249896757441, -0.0003064873483026413]))
            @test place(n) ≈ xyz atol=1e-12
            @test G.get_node(n)[2] ≈ uv atol=1e-12
        end
    end
end

# --------------------------------------------------------------------- pairs
const SQUARE = "Point(1)={0,0,0,0.3};Point(2)={1,0,0,0.3};Point(3)={1,1,0,0.3};Point(4)={0,1,0,0.3};" *
    "Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};"

@testset "pairs of triangles" begin
    session() do
        # A periodic pair keeps its nodes.
        open_source("""lc=0.2;Point(1)={0,0,0,lc};Point(2)={1,0,0,lc};Point(3)={1,1,0,lc};Point(4)={0,1,0,lc};
            Point(5)={0,0,1,lc};Point(6)={1,0,1,lc};Point(7)={1,1,1,lc};Point(8)={0,1,1,lc};
            Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};Line(5)={5,6};Line(6)={6,7};Line(7)={7,8};Line(8)={8,5};
            Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};Curve Loop(2)={5,6,7,8};Plane Surface(2)={2};
            Periodic Surface{2}={1} Translate{0,0,1};Recombine Surface{1,2};"""); G.generate(2)
        for s in 1:2
            @test types(2, s) == Dict(3 => 45) && length(G.get_nodes(2, s)[1]) == 34
        end
        pairs = G.get_periodic_nodes(2, 2)
        @test pairs.master_entity == 1 && length(pairs.slave_nodes) == length(pairs.master_nodes) == 58
        # Generated meshes: exact cells of Gmsh for the algorithm "initial mesh only".
        A.clear(); open_source(SQUARE * "Transfinite Curve{:}=4;Recombine Surface{1};Mesh.Algorithm=3;Mesh.RecombinationAlgorithm=0;"); G.generate(2)
        @test tag_lists(2, 1) == [5, 6, 12, 12, 1, 5, 7, 8, 6, 6, 2, 7, 9, 10, 8, 8, 3, 9, 10, 4, 11, 11, 12, 10]
        @test tag_lists(3, 1) == [10, 12, 6, 8]
    end
    # With three relocations, and a node of two quadrangles that goes.
    session() do
        open_source("""Point(1)={0.07,-0.07,0,0.35};Point(2)={1.15,-0.06,0,0.35};Point(3)={0.91,0.87,0,0.35};Point(4)={-0.13,0.93,0,0.35};
            Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};Recombine Surface{1};
            Mesh.RecombinationAlgorithm=1;Mesh.Smoothing=3;"""); G.generate(2)
        @test tag_lists(3, 1) == [17, 23, 19, 24, 26, 6, 7, 22, 2, 8, 22, 7, 19, 12, 13, 21, 18, 21, 14, 15, 21, 13, 4, 14, 8, 9, 17, 22, 24, 18, 25, 20, 11, 23,
            10, 3, 5, 25, 16, 1, 12, 19, 23, 11, 22, 17, 24, 26, 6, 20, 25, 5, 9, 10, 23, 17, 15, 16, 25, 18, 6, 26, 24, 20, 19, 21, 18, 24]
        @test reduce(hcat, place.(17:26))[1:2, :] ≈ [0.7838330484024727 0.22736233782754708 0.4504696106872862 0.4491288268420667 0.1838132404002471 0.8471807779688573 0.7132247458206711 0.5196774041290689 0.2702433843143599 0.6741055157727935
            0.38768501428539526 0.4003667095863055 0.6357515332374096 0.1489465463315426 0.6545670253038189 0.15856256587183767 0.6332875241881447 0.33231557108662024 0.16259077733705252 0.1473395959093306] atol = 1e-9
    end
end

@testset "given triangles" begin
    # Beside two quadrangles, joined only by the node 5.
    for algorithm in (0, 1)
        session(("Mesh.Renumber", 0), ("Mesh.RecombinationAlgorithm", algorithm)) do
            at(n) = [(n - 1) % 3, (n - 1) ÷ 3, 0]; corners = (1, 3, 9, 7)
            foreach((t, n) -> A.model.geo.add_point(at(n)..., 1; tag=t), 1:4, corners); foreach(t -> A.model.geo.add_line(t, mod1(t + 1, 4); tag=t), 1:4)
            A.model.geo.add_curve_loop(1:4; tag=1); A.model.geo.add_plane_surface([1]; tag=1); A.model.geo.synchronize()
            foreach((t, n) -> G.add_nodes(0, t, [n], at(n)), 1:4, corners); foreach((t, n) -> G.add_nodes(1, t, [n], at(n), [0.5]), 1:4, (2, 6, 8, 4))
            G.add_nodes(2, 1, [5], at(5)); G.add_elements_by_type(1, 3, [1, 2], [1, 2, 5, 4, 5, 6, 9, 8])
            G.add_elements_by_type(1, 2, 3:6, [2, 3, 6, 2, 6, 5, 4, 5, 8, 4, 8, 7]); G.recombine()
            @test types(2, 1) == Dict(3 => 4)
        end
    end
    # A Surface without Curves: all its nodes stay, also with an odd triangle.
    for (n, expected) in ((12, Dict(3 => 6)), (11, Dict(2 => 1, 3 => 5)))
        session() do
            A.model.add_discrete_entity(2, 1); G.add_nodes(2, 1, 1:12, flat((x, y, 0) for y in 0:2 for x in 0:3))
            G.add_elements_by_type(1, 2, 1:n, [v for y in 0:1 for a in 4y+1:4y+3 for v in (a, a + 1, a + 5, a, a + 5, a + 4)][1:3n]); G.recombine()
            @test types(2, 1) == expected && length(nodes()) == 12 && measure(2, 1) ≈ n / 2
        end
    end
    # Six triangles around a node: no pair is given twice, whatever the order is.
    session("Mesh.Renumber" => 0, "Mesh.RecombinationAlgorithm" => 1, "Mesh.RecombineNodeRepositioning" => 0, "Mesh.RecombineOptimizeTopology" => 0, "Mesh.RecombineMinimumQuality" => 0) do
        for xyz in ([1.05 0.54 -0.48 -1.10 -0.49 0.56 0.02; 0 0.95 0.81 -0.03 -0.90 -0.89 0.03; 0 0 0 0 0 0 0], [1 0.5 -0.5 -1 -0.5 0.5 0; 0 1 1 0 -1 -1 0; 0 0 0 0 0 0 0]),
                shift in 0:5, tags in (10003:7:10045, reverse(10003:7:10045))
            A.clear(); A.model.add_discrete_entity(2, 1); G.add_nodes(2, 1, tags, vec(xyz))
            G.add_elements_by_type(1, 2, 30001:30006, [tags[v] for k in circshift(1:6, -shift) for v in (7, k, mod1(k + 1, 6))])
            G.set_recombine(2, 1, 0); before = G.get_nodes(); area = measure(2, 1); G.recombine()
            @test G.get_nodes() == before && types(2, 1) == Dict(3 => 3) && G.get_max_element_tag() == 30015 && measure(2, 1) ≈ area
        end
    end
end

# Two fans of three triangles that share no node: no pairing covers all six, so the best
# pairs are taken one after the other and a triangle of each fan is left.
@testset "two fans that cannot be paired in full, algorithm $algorithm" for algorithm in (0, 1)
    session("Mesh.RecombinationAlgorithm" => algorithm) do
        A.model.add_discrete_entity(2, 1); fan = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (-1, .6, 0)]
        G.add_nodes(2, 1, 1:10, flat([fan; [p .+ (5, 0, 0) for p in fan]]))
        G.add_elements_by_type(1, 2, UInt64[], [s + n for s in (0, 5) for n in (1, 2, 3, 1, 3, 4, 1, 4, 5)]); G.recombine()
        @test G.get_elements(2, 1) == ([2, 3], [[1, 2], [3, 4]], [[1, 4, 5, 6, 9, 10], [3, 4, 1, 2, 8, 9, 6, 7]])
    end
end

# Four triangles on 2 by 1 squares. A protected edge gives no pair, and one on the
# border leaves its triangles without the edges that close the graph.
@testset "protected edges in the matching" begin
    triangles = [1 1 2 2; 2 5 3 6; 5 4 6 5]
    for (protected, (quad_tags, left)) in ([] => ([90005, 90006], []), [(1, 2)] => ([90005, 90006], []), [(1, 5)] => ([90004], [30001, 30002]), [(1, 2), (1, 5)] => ([90004], [30001, 30002]))
        world = Float64[0 1 2 0 1 2; 0 0 0 1 1 1; 0 0 0 0 0 0]
        s = M._NativeSurfaceRecombine(copy(world), world[1:2, :], fill((2, Int32(1)), 6), UInt64.(10003:7:10038), [Tuple(Int32.(c)) for c in eachcol(triangles)],
            UInt64.(30001:30004), NTuple{4,Int32}[], UInt64[], trues(6), UInt64(90001), nothing, "test")
        M._native_recombine_initial!(s, s.node_tags, Set{Tuple{Int32,Int32}}(protected), true, 45.0)
        cells_of_quads = [(1, 2, 5, 4), (2, 3, 6, 5)][3-length(quad_tags):2]
        @test [Tuple(circshift(collect(q), 1 - argmin(q))) for q in s.quads] == cells_of_quads
        @test s.quad_tags == quad_tags && s.triangle_tags == left && s.triangles == [Tuple(c) for c in eachcol(triangles[:, 1:length(left)])]
        @test s.high_water == last(quad_tags) && s.world == world && all(s.alive)
    end
    # Edges added to close the graph (cost 100000) are never pairs.
    none = Tuple{Int,Int}[]; pair(a, b, cost) = (first=a, second=b, cost=cost); matching(args...) = (r = M._native_recombine_matching_result(args..., "test"); r === nothing ? nothing :
        [r.edges[i][1:2] for i in r.selected])
    for cost in (100000, 200001)
        r = M._native_recombine_matching_result(2, [pair(1, 2, cost)], [(1, 2)], "test")
        @test r.edges == [(1, 2, cost), (1, 2, 100000)] && r.selected == [2] && r.physical_count == 1
    end
    r = M._native_recombine_matching_result(4, [pair(3, 4, 367), pair(1, 4, 606)], [(2, 0), (3, 0), (2, 4), (3, 4)], "test")
    @test r.edges == [(3, 4, 367), (1, 4, 606), (2, 1, 100000), (3, 1, 100000), (2, 4, 100000), (3, 4, 100000)] && r.selected == [3, 1]
    @test matching(2, NamedTuple[], [(1, 0), (2, 0)]) == [(2, 1)] && matching(0, NamedTuple[], none) == []
    @test matching(3, NamedTuple[], none) === nothing && matching(4, [pair(1, 2, 0)], none) === nothing
    @test accepted(ArgumentError, [(matching, (2, [pair(1, 3, 0)], none)), (matching, (2, [pair(1, 2, typemax(Int))], none))]; kept=() -> 0) == []
    grown = map((1024, 2048, 4096)) do n
        pairs = [pair(i, i + 1, -i) for i in 1:2:n]
        @test matching(n, pairs, none) == [(i, i + 1) for i in 1:2:n]
        bytes_of(M._native_recombine_matching_result, n, pairs, none, "test")
    end
    @test grown[2] <= 2.15grown[1] + 65536 && grown[3] <= 2.15grown[2] + 65536
end

# ------------------------------------------------------------- the rest of the mesh
# Two triangles on Surface 1, a tetrahedron on Volume 1, two periodic Curves with a line
# each, and what a file adds: names, data, a comment and a ghost element.
function source(; consumed=false)
    E = Tessella.Elements
    xyz = Float64[0 1 1 0 10 12 13 12 12 0 1 0 1; 0 0 1 1 10 0 0 1 0 3 3 4 4; 0 0 0 0 10 0 0 0 1 0 0 0 0]
    tags = UInt64[10003, 10010, 10017, 10024, 70001, 80001:80004..., 90001:90004...]
    box(columns) = (extrema(view(xyz, 1, columns)), extrema(view(xyz, 2, columns)), extrema(view(xyz, 3, columns))) |> b -> (first.(b)..., last.(b)...)
    held = Dict((2, 1) => E.MixedEntity(2, 1, box(1:4); physical_tags=[7]), (0, 99) => E.MixedEntity(0, 99, (10.0, 10.0, 10.0)), (3, 1) => E.MixedEntity(3, 1, box(6:9); physical_tags=[91]),
        (1, 1) => E.MixedEntity(1, 1, box(10:11); physical_tags=[42]), (1, 2) => E.MixedEntity(1, 2, box(12:13); physical_tags=[43]))
    owners = [Int32[1, 1], Int32[1], Int32[1, 2]]
    data = E.MixedEntityData(held; external_node_tags=tags, block_entities=owners, external_element_tags=[UInt64[30001, 30002], UInt64[50001], UInt64[20001, 20002]],
        node_entities=[fill((2, Int32(1)), 4); (0, Int32(99)); fill((3, Int32(1)), 4); fill((1, Int32(1)), 2); fill((1, Int32(2)), 2)],
        node_parametric=Union{Nothing,Vector{Float64}}[fill(nothing, 9); [[0.1], [0.9], [0.1], [0.9]]])
    section(name, elements, at, offsets, values) = E.MshDataSection(name, ["field"], [0.0], Int64[0, 1, 1], Int32[elements...], Int32[at...], Int32[offsets...], false, Float64[values...], Int32(4))
    mesh = E.MixedMesh(xyz, [E.ElementBlock(2, cells(3, 1, 2, 3, 1, 3, 4), Int32[7, 7]), E.ElementBlock(4, cells(4, 6:9...), Int32[91]), E.ElementBlock(1, cells(2, 10:13...), Int32[42, 43])];
        entity_data=data, elementary_entities=owners, physical_names=Dict((2, 7) => "material", (3, 91) => "solid"),
        periodic_links=[E.MixedPeriodicLink(1, 2, 1, Int32[12, 13], Int32[10, 11]; affine=[1.0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 1, 0, 0, 0, 0, 1])],
        ancillary_sections=[E.MshAncillarySection("Comments", false, collect(codeunits("kept\n")), Int32(4))],
        data_sections=[section("NodeData", (), 6, (), 0.125), section("ElementData", 3, (), (), 0.375), section("ElementNodeData", 3, 6:9, 4, 1:4), (consumed ? [section("ElementData", 1, (), (), 0.5)] : [])...],
        partition_data=E.MixedPartitionData(2; ghost_elements=[E.MixedGhostElement(3, 1, [2])]))
    A.clear(); foreach(e -> A.model.add_discrete_entity(e...), ((0, 99), (1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (3, 1)))
    # Entities 3 and 2 are not in the mesh.
    G.add_nodes(1, 3, [91001, 91002], [2, 3, 0, 3, 3, 0], [0.2, 0.8]); G.add_elements_by_type(3, 1, [60001], [91001, 91002])
    G.add_nodes(2, 2, 92001:92004, [5, 0, 0, 6, 0, 0, 6, 1, 0, 5, 1, 0]); G.add_elements_by_type(2, 3, [61001], 92001:92004)
    lock(() -> A._replace_mesh_cache_locked!(mesh, A._higher_classification_from_data(mesh, "test")), A.STATE_LOCK)
    return mesh
end

@testset "what recombine does not touch" begin
    session(("Mesh.Renumber", 0)) do
        old = source(); others = [70001; 80001:80004; 90001:90004; 91001; 91002; 92001:92004]; before = G.get_node.(others)
        G.recombine()
        new = A.LAST_MESH[]; node_tags = new.entity_data.external_node_tags; element_tags = reduce(vcat, new.entity_data.external_element_tags)
        @test G.get_node.(others) == before && G.get_max_element_tag() == 61003
        type, tag, n = G.get_elements(2, 1)
        @test type == [3] && tag == [[61003]] && sort(n[1]) == [10003, 10010, 10017, 10024]
        @test G.get_elements(1, 3) == ([1], [[60001]], [[91001, 91002]]) && G.get_elements(2, 2) == ([3], [[61001]], [92001:92004])
        node, element, support = new.data_sections
        @test node_tags[node.nodes] == [80001] && node.values == [0.125]
        @test element_tags[element.elements] == element_tags[support.elements] == [50001] && element.values == [0.375]
        @test node_tags[support.nodes] == 80001:80004 && support.values == 1:4
        ghost = only(new.partition_data.ghost_elements); link = only(new.periodic_links)
        @test element_tags[ghost.element] == 50001 && ghost.ghost_partitions == [2]
        @test node_tags[link.slave_nodes] == [90003, 90004] && node_tags[link.master_nodes] == [90001, 90002] && link.affine == only(old.periodic_links).affine
        @test new.ancillary_sections[1].payload == codeunits("kept\n") && new.physical_names == old.physical_names
        groups = Dict(zip(element_tags, reduce(vcat, [b.tags for b in new.blocks])))
        @test [groups[t] for t in (50001, 20001, 20002)] == [91, 42, 43]
        # The new mesh shares nothing with the old one.
        node.values[1] = 9; new.ancillary_sections[1].payload[1] = 0; new.entity_data.entities[(2, 1)].physical_tags[1] = 8
        @test old.data_sections[1].values == [0.125] && old.ancillary_sections[1].payload == codeunits("kept\n") && old.entity_data.entities[(2, 1)].physical_tags == [7]
        # Data of a triangle has no element to go to.
        source(consumed=true)
        @test accepted("view-data transfer", [(G.recombine, ())]) == []
    end
end

# Next to a pole one parameter of the Point is arbitrary. Triangles that meet there are
# paired like the others, and a folded quadrangle is split along the diagonal inside it.
# Node counts with (triangles, quadrangles) are those of Gmsh 4.15.2.
@testset "recombination at the poles of closed faces" begin
    solids = (sphere=() -> A.model.occ.add_sphere(0, 0, 0, 0.5), half=() -> A.model.occ.add_sphere(0, 0, 0, 0.5; angle1=0),
              cone=() -> A.model.occ.add_cone(0, 0, 0, 0, 0, 1, 0.5, 0.2))
    for (name, algorithm, expected) in ((:sphere, 0, (190, 38, 169)), (:sphere, 1, (227, 0, 225)),
                                        (:half, 1, (158, 0, 156)), (:cone, 0, (193, 54, 164)))
        session(("Mesh.MeshSizeMax", 0.15), ("Mesh.RecombineAll", 1), ("Mesh.RecombinationAlgorithm", algorithm)) do
            solids[name](); A.model.occ.synchronize(); G.generate(2)
            counts = Dict(type => length(tags) for (type, tags) in zip(G.get_elements(2)...))
            found = (length(G.get_nodes()[1]), get(counts, 2, 0), get(counts, 3, 0))
            @test Sys.ARCH === :x86_64 ? found == expected : all(isapprox.(found, expected; atol=6, rtol=0.05))
        end
    end
end

# Coarse, narrow triangles beside the seams of two crossed cylinders. Next to the end Points
# of a seam nodes moved to the far side of the cylinder, so that cells overlapped (Gmsh
# 4.15.2 does this, too), and one poor quadrangle was reason to refuse the mesh.
@testset "recombined cells stay flat beside the ends of a seam" begin
    G = Tessella.gmsh; mesh = G.model.mesh; occ = G.model.occ
    set(; options...) = foreach(((k, v),) -> G.option.setNumber("Mesh.$k", v), pairs(options))
    cells() = reduce(vcat, mesh.getElements(2)[2])
    area() = sum(mesh.getElementQualities(cells(), "volume"))
    G.initialize(); G.option.setNumber("General.Terminal", 0)
    for (chord, angle, topology) in ((1, 1.2, 5), (0.05, 0.5, 5), (0.05, 0.5, 0), (0.01, 0.3, 5), (nothing, 0, 5))
        G.clear(); occ.fuse([(3, occ.addCylinder(0, 0, 0, 0, 0, 2, 0.5))], [(3, occ.addCylinder(-1, 0, 1, 2, 0, 0, 0.3))]); occ.synchronize()
        set(RecombineOptimizeTopology=topology, StlLinearDeflectionRelative=0)
        if chord === nothing        # recombined as it is generated
            set(Algorithm=8, MeshSizeMax=0.25); mesh.generate(2); before = area()
            set(RecombineAll=1); mesh.generate(2)
        else
            set(StlLinearDeflection=chord, StlAngularDeflection=angle); mesh.importStl(); before = area(); mesh.recombine()
        end
        @test 3 in mesh.getElementTypes(2)
        @test area() ≈ before rtol = 0.015
        @test minimum(mesh.getElementQualities(cells(), "minSICN")) > 0.02
    end
    G.finalize()
end

end
