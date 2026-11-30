# The suite includes every test file into Main; this file keeps its aliases to itself.
module OCCPlaneFaceGmshTests
using Test
using Tessella
const A = Tessella.API

# OpenCASCADE plane faces mesh as Gmsh 4.15.2 meshes them: in the plane's own
# frame (`gp_Pln`), with the boundary parameters OpenCASCADE's pcurves give
# (`gp_Dir2d` renormalizes a projected direction), `delaunayizeBDS` on the
# initial mesh and `optimalPointFrontalB` solved against `OCCFace::point`.
# Reference values: the Python `gmsh` 4.15.2 wheel, `occ.addWedge(0,0,0,1,1,1)`
# at h = 0.1 and `occ.cut(addBox(0,0,0,2,2,2), addCylinder(1,1,-1,0,0,4,0.5))`
# at h = 0.2, `Mesh.MeshSizeMin = Mesh.MeshSizeMax = h`, `generate(2)`. Each
# row: surface, nodes, triangles, first interior node tag, its xyz and uv.
const WEDGE = (
    (1, 104, 246, 98, (0.0, 0.45315970937165706, 0.08477828132215667), (0.08477828132215667, -0.45315970937165706)),
    (2, 162, 372, 202, (0.6279869455849221, 0.372013054415078, 0.922705188061941), (-0.5261059069336435, -0.922705188061941)),
    (3, 103, 244, 364, (0.4639102936910174, 0.0, 0.90499991188184), (0.90499991188184, 0.4639102936910174)),
    (4, 50, 133, 467, (0.4409867813822568, 0.44002934719909637, 0.0), (0.4409867813822568, 0.44002934719909637)),
    (5, 50, 133, 517, (0.4409867813822568, 0.44002934719909637, 1.0), (0.4409867813822568, 0.44002934719909637)))
const BOX_CUT_CYLINDER = (
    (1, 102, 242, 158, (0.0, 1.8267949192431123, 0.9), (0.9, -1.8267949192431123)),
    (2, 104, 246, 260, (0.9, 0.0, 1.8267949192431123), (1.8267949192431123, 0.9)),
    (3, 80, 216, 364, (0.17320508075688767, 1.5000000000000004, 2.0), (0.17320508075688767, 1.5000000000000004)),
    (4, 104, 246, 444, (0.9, 2.0, 1.8267949192431123), (1.8267949192431123, 0.9)),
    (5, 80, 216, 548, (0.17320508075688767, 1.5000000000000004, 0.0), (0.17320508075688767, 1.5000000000000004)),
    (6, 103, 244, 628, (2.0, 0.1880544819271021, 0.9272606834196836), (0.9272606834196836, -0.1880544819271021)))

# Node coordinates come out of the frontal construction and Laplace smoothing:
# Gmsh's own bits on the platform whose libm Tessella follows here.
const EXACT = Sys.iswindows() && Sys.ARCH === :x86_64

function check_faces(rows)
    for (surface, nodes, triangles, first_tag, xyz, uv) in rows
        tags, coordinates, parameters = A.mesh.get_nodes(2, surface, false, true)
        _, element_tags, _ = A.mesh.get_elements(2, surface)
        if EXACT
            @test length(tags) == nodes
            @test sum(length, element_tags) == triangles
            @test Int(tags[1]) == first_tag
            @test Tuple(coordinates[1:3]) == xyz
            @test Tuple(parameters[1:2]) == uv
        else
            # With another libm the frontal insertion can place a node or
            # two differently (a wedge face had 160 nodes for 162 on glibc).
            @test abs(length(tags) - nodes) <= max(3, nodes ÷ 25)
            @test abs(sum(length, element_tags) - triangles) <= max(6, triangles ÷ 25)
        end
    end
end

function meshed(build, h)
    A.initialize()
    A.option("General.Terminal", 0)
    build()
    A.model.occ.synchronize()
    A.option("Mesh.MeshSizeMin", h); A.option("Mesh.MeshSizeMax", h)
    A.mesh.generate(2)
end

@testset "OCC plane faces mesh as Gmsh 4.15.2's" begin
    @testset "wedge" begin
        try
            meshed(() -> A.model.occ.add_wedge(0, 0, 0, 1, 1, 1), 0.1)
            # The slanted face's frame starts at the (dx, 0, 0) corner, and the
            # slanted edge ends at `ElCLib::Parameter`, one ulp short of sqrt(2).
            @test A.model.get_value(2, 2, [0.0, 0.0]) == [1.0, 0.0, 0.0]
            @test A.model.get_parametrization_bounds(1, 7)[2] == [1.414213562373095]
            check_faces(WEDGE)
        finally
            A.finalize()
        end
    end
    @testset "plane faces with a hole, from a cut" begin
        try
            meshed(() -> A.model.occ.cut([(3, A.model.occ.add_box(0, 0, 0, 2, 2, 2))],
                [(3, A.model.occ.add_cylinder(1, 1, -1, 0, 0, 4, 0.5))]), 0.2)
            # Point 1 is the box edge's end vertex, as OpenCASCADE lists it;
            # the holed faces keep the box's frames.
            @test A.model.get_value(0, 1, Float64[]) == [0.0, 0.0, 2.0]
            @test A.model.get_derivative(2, 3, [0.0, 0.0]) == [1.0, 0.0, 0.0, 0.0, 1.0, 0.0]
            check_faces(BOX_CUT_CYLINDER)
        finally
            A.finalize()
        end
    end
end

end
