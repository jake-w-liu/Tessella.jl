module BoundaryLayerFieldFillRefineTest

using Test, Tessella

# A 2-D `BoundaryLayer Field` grows its strip and then the remaining domain is
# refined by the surface algorithm under the background size (upstream
# `meshGenerator` keeps inserting after `modifyInitialMeshForBoundaryLayers`).
# Before, the fill was a bare constrained triangulation of the boundary nodes:
# 118 nodes and triangles up to ~0.9 long for `Mesh.MeshSizeMax = 0.1`.
# Gmsh 4.15.2: 215 nodes, 232 triangles, 70 quadrangles.
@testset "BoundaryLayer field fill is refined" begin
    path = joinpath(mktempdir(), "bl.geo")
    write(path, """
        Point(1)={0,0,0,0.1}; Point(2)={1,0,0,0.1}; Point(3)={1,1,0,0.1}; Point(4)={0,1,0,0.1};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Mesh.MeshSizeExtendFromBoundary=0; Mesh.MeshSizeFromPoints=0; Mesh.MeshSizeFromCurvature=0;
        Field[1]=BoundaryLayer; Field[1].CurvesList={1}; Field[1].PointsList={1,2};
        Field[1].Size=0.005; Field[1].Ratio=1.3; Field[1].Thickness=0.1; Field[1].Quads=1;
        BoundaryLayer Field=1; Mesh.MeshSizeMax=0.1;
        """)
    A = Tessella.API
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        A.mesh.generate(2)
        tags, xyz, _ = A.mesh.get_nodes()
        types, _, nodes = A.mesh.get_elements(2)
        quads = length(nodes[findfirst(==(3), types)]) ÷ 4
        @test quads == 70
        @test 200 <= length(tags) <= 230
        # Every triangle edge respects the background size up to the usual
        # insertion slack.
        position = Dict(t => (xyz[3i-2], xyz[3i-1]) for (i, t) in enumerate(tags))
        tri = nodes[findfirst(==(2), types)]
        longest = 0.0
        for q in 1:3:length(tri), (a, b) in ((0, 1), (1, 2), (2, 0))
            p = position[tri[q+a]]; r = position[tri[q+b]]
            longest = max(longest, hypot(p[1] - r[1], p[2] - r[2]))
        end
        @test longest < 0.16
    finally
        A.finalize()
    end
end

# Upstream `buildMeshGenerationDataStructures` raises vertex sizes to half of
# each incident line of the face's own boundary curves, not of the layer's
# top polyline the core is re-meshed from. On a thin channel the top vertex
# keeps its short cross-channel edge; flooring it at half of its 1.0-long top
# segment coarsened the core (18 triangles instead of Gmsh 4.15.2's 24, and
# 30 instead of 44 for the 1.2-high channel).
@testset "BoundaryLayer core sizes ignore the layer top segments" begin
    function counts(height)
        path = joinpath(mktempdir(), "channel.geo")
        write(path, """
            Point(1)={0,0,0,1.0}; Point(2)={6,0,0,1.0};
            Point(3)={6,$height,0,1.0}; Point(4)={0,$height,0,1.0};
            Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
            Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
            Field[1]=BoundaryLayer; Field[1].CurvesList={1}; Field[1].Size=0.01;
            Field[1].Ratio=1.3; Field[1].Thickness=0.05; Field[1].Quads=1;
            BoundaryLayer Field=1;
            """)
        mesh = execute_geo(path; mesh_dim=2).mesh
        cells(code) = sum(size(b.nodes, 2) for b in mesh.blocks
                          if b isa Tessella.Elements.ElementBlock && b.msh == code; init=0)
        return cells(2), cells(3)
    end
    low = counts(0.35)
    high = counts(1.2)
    @test low[2] == 12 && high[2] == 14
    if Sys.iswindows() && Sys.ARCH === :x86_64
        @test low[1] == 24   # Gmsh 4.15.2: 24
        @test high[1] == 42  # Gmsh 4.15.2: 44
    end
    @test low[1] >= 22 && high[1] >= 38
end

end # module
