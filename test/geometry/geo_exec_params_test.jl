module GeoExecParamsTest

using Test, Tessella

const GX = Tessella.GeoExec

# `execute_geo` reads the values `GeoParams` reports off its own run (one
# pass), so option values computed from the geometry are the executed ones.
@testset "execute_geo reports the run's options, names and fields" begin
    mktempdir() do dir
        path = joinpath(dir, "p.geo")
        write(path, """
            Point(1) = {0, 0, 0};
            Point(2) = {2, 0, 0};
            Line(1) = {1, 2};
            Physical Curve("edge") = {};
            Physical Curve("edge") += {1};
            Mesh.MeshSizeMax = Sqrt(4) / 4;
            Mesh.MeshSizeMin = Mesh.MeshSizeMax / 5;
            Mesh.MeshSizeFactor = 3;
            Mesh.RandomSeed = 7;
            Geometry.Tolerance = 1e-6;
            Field[1] = MathEval;
            Field[1].F = "0.1";
            Background Field = 1;
            """)
        p = cd(() -> GX.execute_geo(path; mesh_dim=0).params, dir)
        @test p.mesh_size_max == 0.5
        @test p.mesh_size_min == 0.1
        @test p.mesh_size_factor == 3.0
        @test p.random_seed == Tessella.IO._gmsh_random_seed(7.0)
        @test p.geometry_tolerance == 1e-6
        @test p.physical_groups == Dict((1, 1) => "edge")
        @test sort!(collect(keys(p.fields))) == [1]
        @test p.background_field == 1
        # `Delete Options` (ReInitOptions) forgets the option writes before it.
        write(path, "Mesh.MeshSizeMax = 4;\nDelete Options;\nMesh.MeshSizeMin = 1;\n")
        q = cd(() -> GX.execute_geo(path; mesh_dim=0).params, dir)
        @test isnan(q.mesh_size_max)
        @test q.mesh_size_min == 1.0
    end
end

# Physical groups of a merged mesh live on its entities, outside the raw GEO
# groups. A `-=` that empties a raw group removes that tag only from entities
# of the group's own dimension (`GModel::removePhysicalGroup(dim, tag)`), so
# the merged mesh's same-numbered group of the other dimension survives.
# Tessella stripped the tag from every dimension and lost both merged groups.
# The expected groups are Gmsh 4.15.2's for the same scripts.
@testset "Physical -= removes memberships of its own dimension only" begin
    mktempdir() do dir
        # Gmsh 4.15.2 writes this unit square (mesh size 2) with
        # Physical Curve(1) "c1" = {1} and Physical Surface(1) "s1" = {1}.
        write(joinpath(dir, "sq.msh"), """
            \$MeshFormat
            4.1 0 8
            \$EndMeshFormat
            \$PhysicalNames
            2
            1 1 "c1"
            2 1 "s1"
            \$EndPhysicalNames
            \$Entities
            4 4 1 0
            1 0 0 0 0
            2 1 0 0 0
            3 1 1 0 0
            4 0 1 0 0
            1 0 0 0 1 0 0 1 1 2 1 -2
            2 1 0 0 1 1 0 0 2 2 -3
            3 0 1 0 1 1 0 0 2 3 -4
            4 0 0 0 0 1 0 0 2 4 -1
            1 0 0 0 1 1 0 1 1 4 1 2 3 4
            \$EndEntities
            \$Nodes
            6 5 1 5
            0 1 0 1
            1
            0 0 0
            0 2 0 1
            2
            1 0 0
            0 3 0 1
            3
            1 1 0
            0 4 0 1
            4
            0 1 0
            1 1 0 0
            2 1 0 1
            5
            0.5 0.5 0
            \$EndNodes
            \$Elements
            2 5 1 5
            1 1 1 1
            1 1 2
            2 1 2 4
            2 1 2 5
            3 4 1 5
            4 2 3 5
            5 3 4 5
            \$EndElements
            """)
        A = Tessella.API
        function groups(body)
            path = joinpath(dir, "strip.geo")
            write(path, "Merge \"sq.msh\";\n" * body)
            A.initialize()
            try
                A.option("General.Terminal", 0)
                cd(() -> A.open(path), dir)
                return Dict((d, t) => (A.model.get_physical_name(d, t),
                        sort!(collect(Int, A.model.get_entities_for_physical_group(d, t))))
                    for (d, t) in A.model.get_physical_groups())
            finally
                A.finalize()
            end
        end
        @test groups("") == Dict((1, 1) => ("c1", [1]), (2, 1) => ("s1", [1]))
        @test groups("Physical Surface(1) = {1};\nPhysical Surface(1) -= {1};\n") ==
            Dict((1, 1) => ("c1", [1]))
        @test groups("Physical Curve(1) = {2};\nPhysical Curve(1) -= {2};\n") ==
            Dict((2, 1) => ("s1", [1]))
    end
end

# `Geometry.OrientedPhysicals = 0` makes the physical pass of each sync
# resolve a member by its signed tag: `-1` is an unknown entity, skipped with
# the sync-time warning. The option is read when the groups synchronize, so a
# write after the declarations still applies. Tessella always resolved
# `abs(member)`. The expected groups and warnings are Gmsh 4.15.2's.
@testset "Geometry.OrientedPhysicals = 0 resolves signed members" begin
    mktempdir() do dir
        path = joinpath(dir, "oriented.geo")
        function run(before, after)
            write(path, before * """
                Point(1)={0,0,0,1}; Point(2)={1,0,0,1}; Point(3)={1,1,0,1};
                Line(1)={1,2}; Line(2)={2,3};
                Physical Curve(5) = {-1, 2};
                Physical Point(3) = {-1, 3};
                """ * after)
            return cd(() -> GX.execute_geo(path; mesh_dim=0), dir)
        end
        ex = run("", "")
        @test ex.model.physical[(1, 5)] == [1, 2]
        @test ex.model.physical[(0, 3)] == [1, 3]
        @test isempty(ex.warnings)
        ex = run("Geometry.OrientedPhysicals = 0;\n", "")
        @test ex.model.physical[(1, 5)] == [2]
        @test ex.model.physical[(0, 3)] == [3]
        @test ex.warnings == ["Skipping unknown point -1 in physical point 3",
                              "Skipping unknown curve -1 in physical curve 5"]
        ex = run("", "Geometry.OrientedPhysicals = 0;\n")
        @test ex.model.physical[(1, 5)] == [2]
        @test ex.model.physical[(0, 3)] == [3]
        @test ex.warnings == ["Skipping unknown point -1 in physical point 3",
                              "Skipping unknown curve -1 in physical curve 5"]
    end
end

# Gmsh's option callbacks coerce integer, flag, range-checked and clamped
# options on every write. These had no storage rule: a fractional
# `Mesh.Optimize` read back raw and reached `Int(0.5)` in the 1-D mesh
# options (an `InexactError` that aborted the run), and
# `Mesh.MeshSizeFromPoints = 0.5` stayed on. The expected values are
# Gmsh 4.15.2's for the same script at General.AbortOnError 2.
@testset "GEO option writes store Gmsh's coerced values" begin
    mktempdir() do dir
        path = joinpath(dir, "coerce.geo")
        write(path, """
            Point(1) = {0, 0, 0, 0.25}; Point(2) = {1, 0, 0, 0.25}; Line(1) = {1, 2};
            Mesh.Optimize = 0.5; a = Mesh.Optimize;
            Mesh.MeshSizeFromPoints = 0.5; b = Mesh.MeshSizeFromPoints;
            Mesh.MinimumCircleNodes = -3.5; c = Mesh.MinimumCircleNodes;
            General.GraphicsHeight = -3.5; d = General.GraphicsHeight;
            Mesh.LightLines = 7; e = Mesh.LightLines;
            General.ClipFactor = -3.5; f = General.ClipFactor;
            Geometry.OCCSewFaces = 2.7; g = Geometry.OCCSewFaces;
            View.TensorType = 1e5; h = View.TensorType;
            Mesh 1;
            """)
        ex = GX.execute_geo(path)
        @test isempty(ex.errors)
        @test [ex.values[k] for k in ("a", "b", "c", "d", "e", "f", "g", "h")] ==
            [0.0, 0.0, 2.0, 600.0, 1.0, 0.01, 1.0, 1.0]
        A = Tessella.API
        A.initialize()
        try
            A.option("General.Terminal", 0)
            A.open(path)
            # MeshSizeFromPoints is off, so the Point sizes 0.25 do not apply:
            # Gmsh meshes the unit Curve with one segment (2 nodes).
            @test length(A.mesh.get_nodes()[1]) == 2
        finally
            A.finalize()
        end
    end
end

# `Mesh.TransfiniteTri` and `Geometry.ExtrudeReturnLateralEntities` have their
# own statement handlers, which never stored the option, so reading them back
# gave the defaults (0 and 1), and TransfiniteTri rejected anything but 0 or
# 1. Gmsh 4.15.2 stores `(int)val` for both (values below are its read-backs
# on this script): any nonzero TransfiniteTri enables the three-sided
# algorithm, and ExtrudeReturnLateralEntities = 0.5 is 0, so the first Extrude
# list has only its top Curve and Surface.
@testset "TransfiniteTri and ExtrudeReturnLateralEntities store (int)val" begin
    mktempdir() do dir
        path = joinpath(dir, "readback.geo")
        write(path, """
            Mesh.TransfiniteTri = 1; a = Mesh.TransfiniteTri;
            Geometry.ExtrudeReturnLateralEntities = 0; b = Geometry.ExtrudeReturnLateralEntities;
            Mesh.TransfiniteTri = 2.5; c = Mesh.TransfiniteTri;
            Geometry.ExtrudeReturnLateralEntities = 0.5; d = Geometry.ExtrudeReturnLateralEntities;
            Point(1) = {0, 0, 0}; Point(2) = {1, 0, 0}; Line(1) = {1, 2};
            e[] = Extrude {0, 1, 0} { Curve{1}; };
            Geometry.ExtrudeReturnLateralEntities = 1;
            f[] = Extrude {0, 0, 1} { Curve{1}; };
            Mesh.TransfiniteTri = 0.5; h = Mesh.TransfiniteTri;
            Mesh.TransfiniteTri = -1; g = Mesh.TransfiniteTri;
            """)
        ex = GX.execute_geo(path)
        @test isempty(ex.errors)
        @test [ex.values[k] for k in ("a", "b", "c", "d", "h", "g")] ==
            [1.0, 0.0, 2.0, 0.0, 0.0, -1.0]
        @test ex.lists["e"] == [2.0, 5.0]
        @test length(ex.lists["f"]) == 4
        @test ex.transfinite_tri == 1
        @test ex.model.meshing.transfinite_tri == 1
    end
end

end
