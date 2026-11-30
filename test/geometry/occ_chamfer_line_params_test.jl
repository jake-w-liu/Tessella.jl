# chamfer.geo: the chamfered box's lines keep the parametrization
# OpenCASCADE's ChFi3d gives them — a cut-back box edge keeps its own
# parameter (origin at the old start vertex), a line along a chamfer takes the
# chamfered edge's — so the 1-D nodes and the surface meshes are Gmsh
# 4.15.2's (Surface 8 was 81 nodes / 196 triangles, Gmsh 83 / 200).
module OCCChamferLineParamsTest

using Test, Tessella
const A = Tessella.API

const GEO = """
SetFactory("OpenCASCADE");
Mesh.MeshSizeMin = 0.1;
Mesh.MeshSizeMax = 0.1;
Box(1) = {0,0,0,1,1,1};
Chamfer{1}{1,2}{1,1}{0.2,0.05}
"""

@testset "chamfer.geo line parameters and meshes" begin
    path = joinpath(mktempdir(), "chamfer.geo")
    write(path, GEO)
    A.initialize(); A.option("General.Terminal", 0)
    m = A.model
    try
        A.open(path)
        # Gmsh 4.15.2's parameter ranges (to the last bits of the vertices)
        for (t, lo, hi) in ((2, 0.2, 1.0), (3, 0.2, 1.0), (5, 0.05, 1.0),
                            (10, 0.15, 1.0), (12, 0.2, 1.0), (17, 0.2, 1.0))
            b = m.get_parametrization_bounds(1, t)
            @test isapprox(b[1][1], lo; atol=1e-15)
            @test isapprox(b[2][1], hi; atol=1e-15)
        end
        A.mesh.generate(2)
        counts = Dict(1 => (83, 200), 2 => (110, 260), 3 => (3, 25),
                      4 => (102, 241), 5 => (29, 84), 6 => (106, 250),
                      7 => (102, 242), 8 => (83, 200))
        exact = Sys.ARCH === :x86_64
        for (s, (nn, ne)) in counts
            n = length(A.mesh.get_nodes(2, s, false, false)[1])
            e = 0
            for x in A.mesh.get_elements(2, s)[2]
                e += length(x)
            end
            if exact
                @test (n, e) == (nn, ne)
            else
                @test abs(n - nn) <= 3 && abs(e - ne) <= 6
            end
        end
    finally
        A.finalize()
    end
end

end
