module NativeGroupVolumeTest
using Test, Tessella
const A = Tessella.API

# Counts are Gmsh 4.15.2's (Python gmsh wheel, one thread).

# A sheet crossing the shared face of two boxes, through an OpenCASCADE
# fragment.
const SHEET2_OCC = """
SetFactory("OpenCASCADE");
Mesh.MeshSizeMax = 0.3;
Box(1) = {0, 0, 0, 1, 1, 1};
Box(2) = {1, 0, 0, 1, 1, 1};
Rectangle(20) = {0.3, 0.2, 0.5, 1.4, 0.6};
BooleanFragments{ Volume{1, 2}; Delete; }{ Surface{20}; Delete; }
"""

function counts(text, dim)
    path = joinpath(mktempdir(), "model.geo")
    write(path, text)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        A.mesh.generate(dim)
        nodes = length(A.mesh.get_nodes()[1])
        per = [length(A.mesh.get_elements(3, v)[2][1]) for (_, v) in A.model.get_entities(3) if dim == 3]
        return nodes, per
    finally
        A.finalize()
    end
end

@testset "Fragment pieces of plane faces: parameter bounds in the source frame" begin
    # A fragment piece of a plane face keeps its source face's frame and its
    # parameter bounds move with it: the cut line's end Points, reparametrized
    # by projection onto the interface face, used to land outside it and the
    # 2-D recovery of the cut line failed.
    path = joinpath(mktempdir(), "occ.geo")
    write(path, SHEET2_OCC)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        lo, hi = A.model.get_parametrization_bounds(2, 8)
        @test all(isapprox.(lo, [0.0, -1.0]; atol=1e-12)) && all(isapprox.(hi, [1.0, 0.0]; atol=1e-12))
        A.mesh.generate(2)
        @test length(A.mesh.get_nodes()[1]) > 0
    finally
        A.finalize()
    end
    # Gmsh 4.15.2 has 389 nodes in 2-D, 426 in 3-D (706 + 719 tetrahedra);
    # the fragment's cut curves are parametrized otherwise (their nodes differ
    # in the last digits and Box 2's faces are numbered differently).
    nodes2, _ = counts(SHEET2_OCC, 2)
    @test_broken nodes2 == 389
end
end
