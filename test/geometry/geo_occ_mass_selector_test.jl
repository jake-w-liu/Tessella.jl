# `Mass`/`CenterOfMass`/`MatrixOfInertia X{t}` under the OpenCASCADE factory
# read the OCC mass properties (examples/boolean/mesh_size_per_volume.geo,
# number_of_tets.geo) instead of aborting. Values printed by Gmsh 4.15.2.
using Test
using Tessella

@testset "geo OCC Mass/CenterOfMass/MatrixOfInertia" begin
    dir=mktempdir()
    path=joinpath(dir,"mass.geo")
    write(path,"""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0,1,2,3};
        v = Mass Volume{1};
        s = Mass Surface{1};
        c() = CenterOfMass Volume{1};
        i() = MatrixOfInertia Volume{1};
        """)
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test ex.values["v"]≈6.0
    @test ex.values["s"]≈6.0
    @test ex.lists["c"]≈[0.5,1.0,1.5]
    i=ex.lists["i"]
    @test length(i)==9
    @test [i[1],i[5],i[9]]≈[6.5,5.0,2.5]
    @test abs(i[2])<1e-12
end

# A Surface Loop lists faces that look in any direction. OpenCASCADE turns them
# alike and the Volume outwards; the sum over the faces as listed was 21.33 for
# the box of 64. Masses, centres, faces and signs of Gmsh 4.15.2.
@testset "Volumes made of a Surface Loop" begin
    pyramid="""
        Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={1,1,0}; Point(4)={0,1,0}; Point(5)={0.5,0.5,1};
        Line(1)={1,2}; Line(2)={3,2}; Line(3)={4,3}; Line(4)={1,4};
        Line(5)={5,1}; Line(6)={5,2}; Line(7)={5,3}; Line(8)={5,4};
        Curve Loop(1)={1,2,3,4}; Curve Loop(2)={1,5,6}; Curve Loop(3)={2,6,7};
        Curve Loop(4)={3,7,8}; Curve Loop(5)={4,5,8};
        For i In {1:5}
        Plane Surface(i)={i};
        EndFor
        Surface Loop(1)={1,2,3,4,5}; Volume(5)={1};
        """
    for (shape,mass,center,boundary) in (
            ("Box(1)={0,0,0,4,4,4}; Surface Loop(10)={1,2,3,4,5,6}; Volume(5)={10};",
                64,[2,2,2],[-1,-3,2,4,-5,6]),
            ("Box(1)={0,0,0,4,4,4}; Box(2)={1,1,1,1,1,1}; Surface Loop(10)={1,2,3,4,5,6};" *
                "Surface Loop(11)={7,8,9,10,11,12}; Volume(5)={10,11};",
                63,[126.5,126.5,126.5]/63,[-1,-3,2,4,-5,6,7,9,-8,-10,11,-12]),
            ("Cylinder(1)={0,0,0,0,0,2,1}; Sphere(2)={0,0,1,0.4}; Surface Loop(10)={3,1,2};" *
                "Surface Loop(11)={4}; Volume(5)={10,11};",
                2pi-4pi/3*0.4^3,[0,0,1],[-3,1,2,-4]),
            (pyramid,1/3,[0.5,0.5,0.25],[-1,2,-3,-4,-5]))
        path=joinpath(mktempdir(),"loop.geo")
        write(path,"SetFactory(\"OpenCASCADE\");\n"*shape*
            "\nm()=Mass Volume{5};\nc()=CenterOfMass Volume{5};\n")
        ex=execute_geo(path)
        @test isempty(ex.errors)
        @test only(ex.lists["m"])≈mass rtol=1e-9
        @test ex.lists["c"]≈center atol=1e-9
        @test last.(Tessella.Model.model_boundary(
            ex.model,[(3,5)],false,true,false))==boundary
    end
end
