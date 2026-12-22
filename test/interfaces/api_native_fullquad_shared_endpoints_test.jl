# Two Curves between the same two Points: the full-quad algorithms halve each
# Curve on its own and keep every one of its cells as an edge of a quadrangle.
using Test, Tessella
const A = Tessella.API

const OPTIONS = """
Mesh.Algorithm=3; Mesh.MeshSizeMin=10; Mesh.MeshSizeMax=10; Mesh.Smoothing=0; Mesh.Renumber=0;
Mesh.RecombineNodeRepositioning=0; Mesh.RecombineOptimizeTopology=0;
"""
const EMBEDDED = """
Point(1)={0,0,0,10}; Point(2)={1,0,0,10}; Point(3)={1,1,0,10}; Point(4)={0,1,0,10};
Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
Point(5)={0.3,0.5,0,10}; Point(6)={0.7,0.5,0,10}; Point(7)={0.5,0.8,0,10}; Point(8)={0.5,0.2,0,10};
Spline(10)={5,7,6}; Spline(11)={6,8,5};
Curve{10,11} In Surface{1};
Transfinite Curve{1,2,3,4,10,11}=3; Recombine Surface{1};
"""
const BOUNDARY = """
Point(1)={0,0,0,10}; Point(2)={2,0,0,10}; Point(3)={1,0.7,0,10}; Point(4)={1,-0.7,0,10};
Spline(1)={1,3,2}; Spline(2)={2,4,1};
Curve Loop(1)={1,2}; Plane Surface(1)={1};
Transfinite Curve{1,2}=3; Recombine Surface{1};
"""

@testset "$name, recombination algorithm $algorithm" for (name, source, algorithm, curves) in (
        ("embedded pair", EMBEDDED, 2, (1, 2, 3, 4, 10, 11)),
        ("embedded pair", EMBEDDED, 3, (1, 2, 3, 4, 10, 11)),
        ("boundary pair", BOUNDARY, 2, (1, 2)))
    A.initialize()
    try
        A.option("General.Terminal", 0)
        mktempdir() do directory
            path = joinpath(directory, "pair.geo")
            write(path, source, OPTIONS, "Mesh.RecombinationAlgorithm=$algorithm;\n")
            A.open_geo!(path; mesh_dim=2)
        end
        types, _, cells = A.mesh.get_elements(2, 1)
        @test types == [3]
        edges = Set(minmax(q[k], q[mod1(k + 1, 4)]) for q in Iterators.partition(only(cells), 4) for k in 1:4)
        for curve in curves
            chain = collect(Iterators.partition(only(A.mesh.get_elements(1, curve)[3]), 2))
            source === EMBEDDED && @test length(chain) == (curve < 10 ? 2 : 4)
            @test all(cell -> minmax(cell...) in edges, chain)
        end
    finally
        A.finalize()
    end
end
