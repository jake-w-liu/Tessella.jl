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

@testset "Transfinite block edge owners after refine and set_order" begin
    @test _tf_block(:refine) == (343, [(5, 216)], 125)
    @test _tf_block(:order2) == (343, [(12, 27)], 125)
end

end
