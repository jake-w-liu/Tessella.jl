module TransfiniteEllipticSmoothingTest

using Test
using Tessella

# Upstream `meshGFaceTransfinite` applies `Mesh.Smoothing - 1` (or the
# surface's `Smoother`/`setSmoothing` count) sweeps of its elliptic smoother
# to four-corner transfinite faces, in the face's (u,v) chart: rigid for a
# Plane Surface, the ruled chart for the extruded lateral `Surface`s.
# Expected interior nodes are Gmsh 4.15.2's for this script.
const _SMOOTHED_INTERIOR = [
    (0.23013991143936594, 0.7714440806691288), (0.23136096203492068, 0.23136402865901526),
    (0.24253300984315274, 0.5023326755602727), (0.5010830588092773, 0.7604748101941715),
    (0.5022491434581428, 0.5022501297246098), (0.5023773006665808, 0.24257869983491806),
    (0.7605013799020273, 0.5011093232225087), (0.7710917161950613, 0.7710892017838424),
    (0.7715452298638017, 0.23024195944912806)]

function _smoothed_face_interior(A, dim, tag, plane)
    tags, xyz, _ = A.mesh.get_nodes(dim, tag, false, false)
    pts = [Tuple(xyz[3i-2:3i]) for i in eachindex(tags)]
    return sort([plane(p) for p in pts])
end

@testset "transfinite elliptic smoothing matches Gmsh" begin
    A = Tessella.API
    path = joinpath(mktempdir(), "smooth.geo")
    write(path, """
        Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={1,1,0}; Point(4)={0,1,0};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Extrude {0,0,1} { Surface{1}; }
        Transfinite Curve{:} = 5 Using Bump 0.3;
        Transfinite Surface{:};
        Transfinite Volume{1};
        Mesh.Smoothing=5;
        """)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        A.mesh.generate(3)
        expected = sort(_SMOOTHED_INTERIOR)
        plane = _smoothed_face_interior(A, 2, 1, p -> (p[1], p[2]))
        ruled = _smoothed_face_interior(A, 2, 13, p -> (p[1], p[3]))
        @test length(plane) == 9 && length(ruled) == 9
        @test maximum(maximum(abs.(a .- b)) for (a, b) in zip(plane, expected)) < 1e-12
        @test maximum(maximum(abs.(a .- b)) for (a, b) in zip(ruled, expected)) < 1e-10
        # The default `Mesh.Smoothing = 1` leaves the Bump grid unsmoothed.
        A.option("Mesh.Smoothing", 1)
        A.mesh.clear()
        A.mesh.generate(2)
        raw = _smoothed_face_interior(A, 2, 1, p -> (p[1], p[2]))
        @test maximum(maximum(abs.(a .- b)) for (a, b) in zip(raw, expected)) > 1e-3
    finally
        A.finalize()
    end
end

# A transfinite volume reads its faces' (smoothed) transfinite grids. Called
# directly on the model, without the surface pass's products, the volume
# remeshed each face with the bare Coons patch: no elliptic smoothing, no
# ruled chart and the signed-loop frame, so 25 of the 49 nodes of the
# smoothed Surface[1] below were absent from the volume mesh. Every face
# mesh's nodes are now volume nodes, and the direct call gives the nodes of
# the generated mesh.
@testset "a direct transfinite volume reads its faces' own grids" begin
    box = """
        Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={1,1,0}; Point(4)={0,1,0};
        Point(5)={0,0,1}; Point(6)={1,0,1}; Point(7)={1,1,1}; Point(8)={0,1,1};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
        Line(9)={1,5}; Line(10)={2,6}; Line(11)={3,7}; Line(12)={4,8};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Curve Loop(2)={5,6,7,8}; Plane Surface(2)={2};
        Curve Loop(3)={1,10,-5,-9}; Plane Surface(3)={3};
        Curve Loop(4)={2,11,-6,-10}; Plane Surface(4)={4};
        Curve Loop(5)={3,12,-7,-11}; Plane Surface(5)={5};
        Curve Loop(6)={4,9,-8,-12}; Plane Surface(6)={6};
        Surface Loop(1)={1,2,3,4,5,6}; Volume(1)={1};
        Transfinite Curve{1,3,5,7} = 7 Using Progression 1.4;
        Transfinite Curve{2,4,6,8} = 7 Using Progression 0.8;
        Transfinite Curve{9,10,11,12} = 4;
        Transfinite Surface{:};
        Smoother Surface{:} = 3;
        Transfinite Volume{1};
        """
    extruded = """
        Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={1,1,0}; Point(4)={0,1,0};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Extrude {0,0,1} { Surface{1}; }
        Transfinite Curve{:} = 5 Using Bump 0.3;
        Transfinite Surface{:};
        Transfinite Volume{1};
        Mesh.Smoothing=5;
        """
    A = Tessella.API
    for source in (box, extruded)
        path = joinpath(mktempdir(), "volume.geo")
        write(path, source)
        model = execute_geo(path; mesh_dim=0).model
        volume = Tessella.Model.mesh_model_volume(model, 1)
        nodes = Set(Tuple(c) for c in eachcol(volume.coords))
        for signed in Tessella.Model._model_volume_boundary_surfaces(model, 1, "test")
            face = mesh_model_surface(model, abs(signed))
            @test all(c -> Tuple(c) in nodes, eachcol(face.coords))
        end
        A.initialize()
        try
            A.option("General.Terminal", 0)
            A.open(path)
            A.mesh.generate(3)
            _, xyz, _ = A.mesh.get_nodes()
            generated = [Tuple(xyz[3i-2:3i]) for i in 1:length(xyz)÷3]
            # The 1-D chords of the two paths may differ in the last bits.
            @test length(generated) == length(nodes) &&
                  all(p -> any(q -> maximum(abs.(p .- q)) <= 1e-10, generated), nodes)
        finally
            A.finalize()
        end
    end
end

# The per-Surface `Smoother`/`setSmoothing` count is a transfinite attribute:
# Gmsh reads it only in meshGFaceTransfinite ("smoothing only applies to
# transfinite meshes", gmsh.texi). Tessella also ran a world-space Laplacian
# with it after other producers: a recombined ruled Surface with an embedded
# Point threw "embedded Point[5] ... is not a mesh node" (Gmsh 4.15.2 gives
# the same 31 nodes with and without the Smoother), and the interior of a
# transfinite Bezier patch left the surface by 0.015.
@testset "per-Surface smoothing never moves nodes off their producer" begin
    A = Tessella.API
    ruled(smoother) = """
        Point(1)={0,0,0,0.25}; Point(2)={1,0,0,0.25}; Point(3)={1,1,0,0.25}; Point(4)={0,1,0,0.25};
        Point(5)={0.37,0.41,0,0.25};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(1)={1,2,3,4}; Surface(1)={1};
        Point{5} In Surface{1};
        Recombine Surface{1};
        $(smoother ? "Smoother Surface{1}=5;" : "")
        """
    function nodes(source)
        path = joinpath(mktempdir(), "ruled.geo")
        write(path, source)
        A.initialize()
        try
            A.option("General.Terminal", 0)
            A.open(path)
            A.mesh.generate(2)
            _, xyz, _ = A.mesh.get_nodes()
            return sort([Tuple(xyz[3i-2:3i]) for i in 1:length(xyz)÷3])
        finally
            A.finalize()
        end
    end
    plain = nodes(ruled(false))
    @test length(plain) == 31
    @test nodes(ruled(true)) == plain
    A.initialize()
    try
        A.option("General.Terminal", 0)
        occ = A.model.occ
        control = [occ.add_point(x, y, 0.2 * (x^2 + y^2)) for y in (-1.0, 0.0, 1.0) for x in (-1.0, 0.0, 1.0)]
        face = occ.add_bezier_surface(control, 3)
        occ.synchronize()
        for (_, curve) in A.model.get_entities(1)
            A.mesh.set_transfinite_curve(curve, 9, "Progression", 1.25)
        end
        A.mesh.set_transfinite_surface(face)
        A.mesh.set_smoothing(2, face, 5)
        A.mesh.generate(2)
        tags, xyz, _ = A.mesh.get_nodes(2, face, false, false)
        @test length(tags) == 49
        @test all(eachindex(tags)) do i
            point = xyz[3i-2:3i]
            closest, _ = A.model.get_closest_point(2, face, point)
            maximum(abs.(point .- closest)) <= 1e-12
        end
    finally
        A.finalize()
    end
end

@testset "Graded triangular lattice smoothing before recombination" begin
    # Gmsh 4.15.2, Mesh.TransfiniteTri=1, two sweeps. Grading one
    # boundary distinguishes simultaneous updates from in-place sweeps.
    expected = sort([0.14885636783602316, 0.303729648636798, 0.24333310662590465,
                     0.5327479776209522, 0.4427193604684738, 0.33100874451595674])
    A = Tessella.API
    mktempdir() do directory
        for recombine in (false,true)
            path = joinpath(directory,"triangle.geo")
            write(path, """
                Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={0.25,1,0};
                Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,1};
                Curve Loop(1)={1,2,3}; Plane Surface(1)={1};
                Transfinite Curve{1}=6 Using Progression 1.6;
                Transfinite Curve{2,3}=6;
                Mesh.TransfiniteTri=1;
                Transfinite Surface{1}={1,2,3};
                Mesh.Smoothing=3;
                """, recombine ? "Recombine Surface{1};\n" : "")
            A.initialize()
            try
                A.option("General.Terminal",0)
                A.open(path)
                if recombine
                    A.option("Mesh.Smoothing",1)
                    A.mesh.set_smoothing(2,1,2)
                end
                A.mesh.generate(2)
                actual = _smoothed_face_interior(A,2,1,first)
                @test length(actual)==6
                @test actual ≈ expected atol=1e-10 rtol=0
                @test (3 in A.mesh.get_element_types(2,1)) == recombine
            finally
                A.finalize()
            end
        end
    end
end

end # module
