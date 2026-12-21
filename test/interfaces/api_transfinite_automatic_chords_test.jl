module ApiTransfiniteAutomaticChordsTest

using Test
using Tessella

# `setTransfiniteAutomatic` follows upstream `MeshSetTransfiniteFacesAutomatic`:
# chord node counts come from the current 1-D size settings (here
# Mesh.MeshSizeMax) and are rounded up to an even count; quad faces become
# `Right` transfinite surfaces, recombined by default, and the six-faced
# volume becomes transfinite. Gmsh 4.15.2 on this box: 320 nodes, 189
# hexahedra, chords of 4/8/10 nodes.
@testset "set_transfinite_automatic matches Gmsh chord counts" begin
    A = Tessella.API
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.model.occ.add_box(0, 0, 0, 1, 2, 3)
        A.model.occ.synchronize()
        A.option("Mesh.MeshSizeMax", 0.4)
        A.mesh.set_transfinite_automatic()
        A.mesh.generate(3)
        tags, xyz, _ = A.mesh.get_nodes()
        @test length(tags) == 320
        types, elements, _ = A.mesh.get_elements(3)
        @test types == [5]
        @test length(elements[1]) == 189
        counts = Set{Int}()
        for (_, curve) in A.model.get_entities(1)
            ctags, _, _ = A.mesh.get_nodes(1, curve, true)
            push!(counts, length(ctags))
        end
        @test counts == Set([4, 8, 10])
    finally
        A.finalize()
    end
end

# Every chord is sized before any constraint is written: a size callback that
# fails on the second chord's Curve leaves no chord of the square transfinite.
@testset "set_transfinite_automatic writes nothing when a chord fails" begin
    A = Tessella.API
    A.initialize()
    try
        A.option("General.Terminal", 0)
        g = A.model.geo
        for (i, (x, y)) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1)))
            g.add_point(x, y, 0, 0.25, i)
        end
        for i in 1:4; g.add_line(i, mod1(i + 1, 4), i); end
        g.add_curve_loop([1, 2, 3, 4], 1); g.add_plane_surface([1], 1); g.synchronize()
        A.mesh.set_size_callback((dim, tag, x, y, z, lc) -> dim == 1 && tag == 2 ? error("no size") : lc)
        @test_throws ErrorException A.mesh.set_transfinite_automatic()
        @test isempty(A.CURRENT[].meshing.transfinite_curves)
        @test isempty(A.CURRENT[].meshing.transfinite_surfaces)
        A.mesh.remove_size_callback()
        A.mesh.set_transfinite_automatic()
        @test sort!(collect(keys(A.CURRENT[].meshing.transfinite_curves))) == 1:4
    finally
        A.finalize()
    end
end

# A BoundaryLayerCurve has no CAD derivative: its corner tangents come from
# differences of its extrusion's points, and the strip still qualifies.
@testset "set_transfinite_automatic on a boundary-layer strip" begin
    A = Tessella.API
    A.initialize()
    try
        A.option("General.Terminal", 0)
        mktempdir() do dir
            path = joinpath(dir, "strip.geo")
            write(path, "Point(1) = {0,0,0,0.1};\nPoint(2) = {1,0,0,0.1};\nLine(1) = {1,2};\n" *
                        "out[] = Extrude { Curve{1}; Layers{3}; Recombine; };\n")
            A.open(path)
        end
        @test Tessella.Model._curve_type(A.CURRENT[], 2) === :boundary_layer
        @test_throws ArgumentError Tessella.Model.model_derivative(A.CURRENT[], 1, 2, [0.0])
        A.mesh.set_transfinite_automatic()
        @test sort!(collect(keys(A.CURRENT[].meshing.transfinite_surfaces))) == [5]
    finally
        A.finalize()
    end
end

end # module

@testset "chord targets keep Mesh.LcIntegrationPrecision at any model size" begin
    # Gmsh 4.15.2: 84 and 62 interior nodes on the long and short sides at
    # every scale. The size integral ran at LcIntegrationPrecision times the
    # model size, and 82 were counted for a model of 3e6.
    A=Tessella.API
    for scale in (1e-3,1.0,1e6)
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.model.occ.add_rectangle(0,0,0,3scale,scale);A.model.occ.synchronize()
            A.mesh.field.add("MathEval",1)
            A.mesh.field.set_string(1,"F","$(repr(scale))*(0.01+0.3*abs(sin(7*x/"*
                "$(repr(scale))))*abs(cos(5*y/$(repr(scale)))))")
            A.mesh.field.set_as_background_mesh(1)
            A.option("Mesh.MeshSizeFromPoints",0)
            A.mesh.set_transfinite_automatic()
            A.mesh.generate(1)
            @test [length(A.mesh.get_nodes(1,c)[1]) for (_,c) in A.model.get_entities(1)]==
                [84,62,84,62]
        finally
            A.finalize()
        end
    end
end
