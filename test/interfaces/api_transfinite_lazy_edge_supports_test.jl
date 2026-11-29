module APITransfiniteLazyEdgeSupportsTest

using Test
import Tessella

# A transfinite hexahedral block classifies its edges from the lattice and
# builds that table only when it is read (refinement, order elevation). The
# owners must be the ones the eager table held: every new node lands on the
# entity Gmsh puts it on. Counts from the Gmsh 4.15.2 Python wheel.
const GEO = """
SetFactory("OpenCASCADE");
Box(1) = {0,0,0,1,1,1};
Transfinite Curve{:} = 4;
Transfinite Surface{:};
Recombine Surface{:};
Transfinite Volume{1};
"""

function _tf_block(op)
    A = Tessella.API
    path = tempname() * ".geo"
    write(path, GEO)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        A.mesh.generate(3)
        op === :refine ? A.mesh.refine() : A.mesh.set_order(2)
        nodes = length(A.mesh.get_nodes()[1])
        types, elements, _ = A.mesh.get_elements(3)
        volume_nodes = length(A.mesh.get_nodes(3, 1)[1])
        return nodes, [(Int(t), length(e)) for (t, e) in zip(types, elements)], volume_nodes
    finally
        A.finalize()
        rm(path; force=true)
    end
end

@testset "Lazy edge support tables build once, as the eager merge would" begin
    API = Tessella.API
    K = NTuple{2,Int32}; V = Tuple{Int,Int32}
    first = Dict{K,V}((Int32(1), Int32(2)) => (3, Int32(5)), (Int32(2), Int32(3)) => (2, Int32(7)))
    second = Dict{K,V}((Int32(1), Int32(2)) => (1, Int32(4)))
    builds = Ref(0)
    lazy = API._LazySupportTable(() -> (builds[] += 1; copy(first)))
    remaps = Any[Int32[3, 1, 2], Int32[3, 1]]
    merged = API._merged_edge_supports(Any[lazy, second], remaps)
    @test merged isa API._LazySupportTable && API._support_unbuilt(merged)
    @test builds[] == 0 && API._support_unbuilt(lazy)
    eager = API._merge_edge_tables(Any[first, second], remaps)
    @test Dict(merged) == eager
    @test eager[(Int32(1), Int32(3))] == (1, Int32(4))  # the lower dimension owns it
    @test builds[] == 1 && length(merged) == 2 && length(lazy) == 2 && builds[] == 1
    # Two owners of one dimension: the build raises the eager merge's error.
    clash = Dict{K,V}((Int32(1), Int32(2)) => (3, Int32(9)))
    pending = API._merged_edge_supports(Any[API._LazySupportTable(() -> copy(first)), clash],
                                        Any[Int32[1, 2, 3], Int32[1, 2]])
    @test_throws ArgumentError length(pending)
end

@testset "Transfinite block edge owners after refine and set_order" begin
    @test _tf_block(:refine) == (343, [(5, 216)], 125)
    @test _tf_block(:order2) == (343, [(12, 27)], 125)
end

end
