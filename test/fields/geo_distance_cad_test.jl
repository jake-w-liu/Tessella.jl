module GeoDistanceCADTest

using Test, Tessella
const A = Tessella.API

@testset "CAD distance samples a closed sphere without planar projection" begin
    mktempdir() do dir
        path = joinpath(dir, "sphere.geo")
        write(path, """
            SetFactory("OpenCASCADE");
            Sphere(1) = {0,0,0,0.5};
            faces() = Boundary{ Volume{1}; };
            Field[1] = Distance;
            Field[1].SurfacesList = {faces()};
            Field[1].Sampling = 24;
            Field[2] = Threshold;
            Field[2].InField = 1;
            Field[2].SizeMin = 0.15;
            Field[2].SizeMax = 0.25;
            Field[2].DistMin = 0;
            Field[2].DistMax = 0.5;
            Background Field = 2;
            """)
        result = execute_geo(path; mesh_dim=2)
        @test isempty(result.errors)
        @test size(result.mesh.tris,2)>0
        A.initialize()
        try
            A.open(path)
            A.mesh.field.set_as_background_mesh(1)
            field = A._session_size_field_locked(A.CURRENT[];raw=true)
            @test 0.45 < Tessella.field_value(field,0.,0.,0.) <= 0.5
            for p in ((0.,0.,0.5),(0.,-0.5,0.),(0.5,0.,0.))
                @test Tessella.field_value(field,p...) < 0.08
            end
        finally
            A.finalize()
        end
    end
end

@testset "Distance follows the arc before and after curve meshing" begin
    mktempdir() do dir
        path = joinpath(dir,"arc.geo")
        write(path, """
            Point(1)={1,0,0,0.2}; Point(2)={0,0,0,0.2}; Point(3)={0,1,0,0.2};
            Circle(1)={1,2,3};
            """)
        A.initialize()
        try
            A.open(path)
            f = A.mesh.field.add("Distance")
            A.mesh.field.set_numbers(f,"CurvesList",[1.])
            A.mesh.field.set_number(f,"Sampling",5.)
            A.mesh.field.set_as_background_mesh(f)
            field = A._session_size_field_locked(A.CURRENT[];raw=true)
            @test Tessella.field_value(field,sqrt(0.5),sqrt(0.5),0.) < 1e-12
            @test Tessella.field_value(field,0.,0.,0.) ≈ 1.0
            @test Tessella.field_value(field,1.,0.,0.) ≈ 2sin(pi/16)
            A.option("Mesh.MeshSizeMin",0.18)
            A.mesh.generate(1)
            _,coords,_ = A.mesh.get_nodes(1,1)
            @test length(coords)>=3
            A.mesh.field.set_as_background_mesh(f)
            field = A._session_size_field_locked(A.CURRENT[];raw=true)
            for p in eachcol(reshape(coords,3,:))
                @test Tessella.field_value(field,p...) < 1e-10
            end
            @test Tessella.field_value(field,0.,0.,0.) ≈ 1.0
        finally
            A.finalize()
        end
    end
end


# The samples and distances depend on relative position only. Offsets of 1
# and 100 keep the sphere and arc values within a few ulps of the offset.
@testset "CAD distance is unchanged by translation" begin
    for o in (0.0, 1.0, 100.0)
        mktempdir() do dir
            path = joinpath(dir, "shifted.geo")
            write(path, """
                SetFactory("OpenCASCADE");
                Sphere(1) = {$o,$o,$o,0.5};
                Point(10) = {$(o+2),$o,$o}; Point(11) = {$(o+1),$o,$o}; Point(12) = {$(o+1),$(o+1),$o};
                Circle(20) = {10,11,12};
                """)
            A.initialize()
            try
                A.open(path)
                f = A.mesh.field.add("Distance")
                A.mesh.field.set_numbers(f,"SurfacesList",[1.])
                A.mesh.field.set_number(f,"Sampling",24.)
                g = A.mesh.field.add("Distance")
                A.mesh.field.set_numbers(g,"CurvesList",[20.])
                A.mesh.field.set_number(g,"Sampling",5.)
                A.mesh.field.set_as_background_mesh(f)
                sphere = A._session_size_field_locked(A.CURRENT[];raw=true)
                A.mesh.field.set_as_background_mesh(g)
                arc = A._session_size_field_locked(A.CURRENT[];raw=true)
                tol = 64eps(max(o,1.0))
                @test 0.45 < Tessella.field_value(sphere,o,o,o) <= 0.5
                for p in ((0.,0.,0.5),(0.,-0.5,0.),(0.5,0.,0.))
                    @test Tessella.field_value(sphere,(p.+o)...) < 0.08
                end
                @test Tessella.field_value(arc,o+1+sqrt(0.5),o+sqrt(0.5),o) < tol
                @test Tessella.field_value(arc,o+1,o,o) ≈ 1.0 atol=tol
                @test Tessella.field_value(arc,o+2,o,o) ≈ 2sin(pi/16) atol=tol
            finally
                A.finalize()
            end
        end
    end
end

end
