module GeoOccExtrudeNumberingTest

using Test, Tessella
const A = Tessella.API

# Under `SetFactory("OpenCASCADE")` the `.geo` `Extrude` statement runs the
# OCC sweep (upstream `OCC_Internals::extrude`/`revolve`): OCC numbering for
# the created entities and no GEO axis-centre points. Gmsh 4.15.2 numbers the
# surfaces 1..6 and keeps 8 points for both scripts below.
function entities_after(sweep::AbstractString)
    path = joinpath(mktempdir(), "occ.geo")
    write(path, """
        SetFactory("OpenCASCADE");
        Rectangle(1)={1,0,0,1,0.5};
        Rotate {{1,0,0},{0,0,0},Pi/2} { Surface{1}; }
        Transfinite Curve{:}=3; Transfinite Surface{1}; Recombine Surface{1};
        out[] = $sweep;
        """)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        A.mesh.generate(3)
        types, tags, _ = A.mesh.get_elements(3)
        return ([t for (_, t) in A.model.get_entities(0)],
                [t for (_, t) in A.model.get_entities(2)],
                Dict(t => length(e) for (t, e) in zip(types, tags)))
    finally
        A.finalize()
    end
end

@testset ".geo OCC-factory extrusions use OCC numbering" begin
    points, surfaces, cells = entities_after(
        "Extrude {0,0.7,0} { Surface{1}; Layers{2}; Recombine; }")
    @test points == collect(1:8)
    @test surfaces == collect(1:6)
    @test cells == Dict(5 => 8)
    points, surfaces, cells = entities_after(
        "Extrude {{0,0,1},{0,0,0},Pi/2} { Surface{1}; Layers{3}; Recombine; }")
    @test points == collect(1:8)
    @test surfaces == collect(1:6)
    @test cells == Dict(5 => 12)
end

# The sweep's new entities take each dimension's next free tag in the
# result's exploration order, so every tag has to sit where Gmsh puts it: the
# built-in sweep numbered a rectangle's prism 13, 17, 21, 25 and 26, and a
# script that addresses the top as `Surface{6}` hit nothing. Tags, the
# returned list and each entity's position are Gmsh 4.15.2's.
function sweep(text)
    dir=mktempdir()
    path=joinpath(dir,"sweep.geo")
    write(path,"SetFactory(\"OpenCASCADE\");\n"*text)
    ex=execute_geo(path)
    @test isempty(ex.errors)
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(path)
        centre(d,t)=(b=A.model.get_bounding_box(d,t);
            round.(((b[1]+b[4])/2,(b[2]+b[5])/2,(b[3]+b[6])/2);digits=6).+0.0)
        return Int.(ex.lists["out"]),
            Dict((d,t)=>centre(d,t) for d in 1:2 for (_,t) in A.model.get_entities(d)),
            ex.values
    finally
        A.finalize()
    end
end

@testset "geo OCC Extrude numbers its entities like OCC" begin
    out,at,values=sweep("""
        Rectangle(1) = {0,0,0,1,1};
        out[] = Extrude {0,0,1} { Surface{1}; Layers{2}; Recombine; };
        """)
    @test out==[6,1,2,3,4,5]
    @test at[(2,6)]==(0.5,0.5,1.0)
    @test [at[(2,t)] for t in 2:5]==
        [(0.5,0.0,0.5),(1.0,0.5,0.5),(0.5,1.0,0.5),(0.0,0.5,0.5)]
    # per wall: the two swept-vertex edges, then the translated copy
    @test [at[(1,t)] for t in 5:12]==[(0.0,0.0,0.5),(1.0,0.0,0.5),
        (0.5,0.0,1.0),(1.0,1.0,0.5),(1.0,0.5,1.0),(0.0,1.0,0.5),
        (0.5,1.0,1.0),(0.0,0.5,1.0)]

    # a quarter turn: arcs before the rotated copy, the walls before the cap
    out,at,values=sweep("""
        Rectangle(1) = {1,0,0,1,1};
        out[] = Extrude {{0,1,0},{0,0,0},Pi/2} { Surface{1}; };
        """)
    @test out==[6,1,2,3,4,5]
    @test at[(2,6)]==(0.0,0.5,-1.5)
    @test [at[(1,t)] for t in 5:9]==[(0.5,0.0,-0.5),(1.0,0.0,-1.0),
        (0.0,0.0,-1.5),(1.0,1.0,-1.0),(0.0,0.5,-2.0)]

    # a prism along a direction that is not the profile's normal used to be
    # rejected by the OCC sweep ("lateral face winding is inconsistent")
    out,at,values=sweep("""
        Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={0,1,0};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,1};
        Curve Loop(1)={1,2,3}; Plane Surface(1)={1};
        out[] = Extrude {0.2,0.1,1} { Surface{1}; };
        v = Mass Volume{1};
        """)
    @test out==[5,1,2,3,4]
    @test at[(2,5)]==(0.7,0.6,1.0)
    @test values["v"]≈0.5 rtol=1e-12
end

# Tessella once ran the built-in sweep on an OCC arc: the ruled Surface 5 with
# top curve 2 (`out[] = 2 5 4 -3`), where Gmsh 4.15.2 builds face 1 with top curve
# 4, a plane if the arc stays in its plane. A sweep that folds over itself (Gmsh:
# area 0) reports the recoverable "Could not extrude shapes" and creates nothing.
@testset "geo OCC Extrude of an arc along $direction" for (direction,type,area) in (
        ("0,0,1","Cylinder",pi/2),("1,1,0","Plane",2),("1,-1,0","",0))
    path=joinpath(mktempdir(),"arc.geo")
    write(path,"""
        SetFactory("OpenCASCADE");
        Circle(1) = {0,0,0, 1, 0, Pi/2};
        out[] = Extrude {$direction} { Curve{1}; };
        """)
    ex=execute_geo(path)
    if area>0
        @test isempty(ex.errors)
        @test Int.(ex.lists["out"])==[4,1,2,3]
        @test Tessella.Model.model_entity_type(ex.model,2,1)==type
        @test Tessella.Model._model_occ_get_mass(ex.model,2,1) ≈ area rtol=1e-12
    else
        @test any(e->occursin("Could not extrude shapes",e),ex.errors)
        @test isempty(ex.model.surfaces)
        @test sort!(collect(keys(ex.model.curves)))==[1]
    end
end

# Every face sweeps a solid: one of a cylinder, a sphere or a cone, one with holes,
# one beside the axis. Faces with a common edge share the wall over it, whatever its
# curve: a disk in a plate had two walls, so its volumes were not connected. The
# volumes with their shells and the types of the walls are Gmsh 4.15.2's.
const PLATE="Rectangle(1)={1,0,0,1,1}; Disk(2)={1.5,0.5,0,0.2}; " *
    "BooleanFragments{Surface{1};Delete;}{Surface{2};Delete;} "
# A pipe has a wall for every curve of its section on every curve of its spine, with
# exact surfaces along lines and arcs. At a corner the section keeps its direction.
const RISER="Point(100)={0,0,0}; Point(101)={0,0,1}; Line(100)={100,101}; "
const BEND="Point(110)={1,0,1}; Point(111)={1,0,2}; Circle(101)={101,110,111}; Wire(100)={100,101}; "
@testset "geo OCC solids of $script" for (script,solids,types) in (
    ("Cylinder(1)={0,0,0,0,0,2,1,Pi/2}; Extrude{3,3,0}{Surface{1};}",
     [(2,12.0,[[6,7,8,9,1,10]])],[7=>"Plane"]),
    ("Sphere(1)={0,0,0,1,0,Pi/2}; Extrude{0,0,3}{Surface{1};}",
     [(2,3pi,[[3,1,4]])],[3=>"Cylinder",4=>"Sphere"]),
    ("Sphere(1)={3,0,0,1,0.2,1,1.2}; Extrude{{0,0,1},{0,0,0},Pi/3}{Surface{1};}",
     [(2,1.06164,[[6,7,8,9,1,10]])],[6=>"Surface of Revolution"]),
    ("Rectangle(1)={1,0,0,1,1}; Extrude{{0,1,1},{0,0,0},Pi/3}{Surface{1};}",
     [(1,pi/sqrt(8),[[2,3,4,5,1,6]])],[2=>"Plane",3=>"Surface of Revolution"]),
    ("Rectangle(1)={0,0,0,3,3}; Rectangle(2)={1,1,0,1,1}; Delete{Surface{1,2};} " *
     "Curve Loop(11)={1,2,3,4}; Curve Loop(12)={5,6,7,8}; Plane Surface(1)={11,12}; " *
     "Extrude{{0,1,0},{-3,0,0},2*Pi}{Surface{1};}",
     [(1,72pi,[[2,3,4,5],[6,7,8,9]])],[2=>"Plane",3=>"Cylinder"]),
    (PLATE*"Extrude{0,0,1}{Surface{:};}",
     [(1,0.04pi,[[4,2,5]]),(2,1-0.04pi,[[6,7,8,9,4,3,10]])],[4=>"Unknown"]),
    (PLATE*"Extrude{{0,1,0},{0,0,0},Pi/2}{Surface{:};}",
     [(1,0.03pi^2,[[4,2,5]]),(2,0.75pi-0.03pi^2,[[6,7,8,9,4,3,10]])],
     [4=>"Surface of Revolution",7=>"Cylinder"]),
    ("Disk(1)={0,0,0,0.3}; Disk(2)={0,0,0,0.2}; BooleanFragments{Surface{1};Delete;}" *
     "{Surface{2};Delete;} "*RISER*BEND*"Extrude{Surface{:};} Using Wire {100}",
     [(1,0.04pi*(1+pi/2),[[4,5,6,7]]),(2,0.05pi*(1+pi/2),[[8,9,10,5,6,11]])],
     [5=>"Unknown",6=>"Unknown"]),
    ("Rectangle(1)={-0.2,-0.1,0,0.4,0.2}; "*RISER*"Point(102)={0.5,0,1+Sin(Pi/3)}; " *
     "Line(101)={101,102}; Wire(100)={100,101}; Extrude{Surface{1};} Using Wire {100}",
     [(1,0.08*(1+sqrt(0.75)),[collect(2:11)])],[3=>"Plane",10=>"Plane"]))
    path=joinpath(mktempdir(),"solids.geo")
    write(path,"SetFactory(\"OpenCASCADE\");\nMesh.MeshSizeMax=0.5;\n"*script*"\n")
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(path)
        for (volume,mass,shells) in solids
            @test A.model.occ.get_mass(3,volume) ≈ mass rtol=1e-5
            @test A.model.occ.get_surface_loops(volume)[2]==shells
        end
        @test all(A.model.get_type(2,face)==type for (face,type) in types)
        A.mesh.generate(3)
        whole=sum(A.model.occ.get_mass(d,t) for (d,t) in A.model.get_entities(3))
        tets=A.mesh.get_elements_by_type(4)[1]
        @test sum(A.mesh.get_element_qualities(tets,"volume")) ≈ whole rtol=0.1
    finally
        A.finalize()
    end
end

# A pipe runs along its whole spine, the profile lies where the spine passes it: in the
# middle of the bend here, near the start of a spline and at the end of one.
const _BENT="Rectangle(1)={-0.2,-0.1,0,0.4,0.2}; Rotate{{0,1,0},{0,0,0},Pi/4}{Surface{1};} " *
    "Translate{1-Cos(Pi/4),0,1+Sin(Pi/4)}{Surface{1};} "*RISER*BEND
const _TWISTED="Point(100)={0,0,0}; Point(101)={0,0,0.5}; Point(102)={0.5,0.2,1}; " *
    "Point(103)={0.8,0.9,1.2}; Point(104)={0.2,1.3,1.8}; Spline(100)={SPINE}; Wire(100)={100}; "

# Copies, moves and sweeps number the parts of a shape in OpenCASCADE's walking
# order: an edge of a primitive gives its end point first, a face its edges as it
# stores them. The places by tag are Gmsh 4.15.2's. The disc that a line sweeps
# could not be copied, the cut face of a sector not be extruded.
@testset "geo OCC numbers of the parts of $script" for (script,places) in (
    ("Wedge(1)={0,0,0,1,2,3,0.4}; copy{Volume{1}}",
     ((0,9)=>(0,0,8),(0,16)=>(0.4,2,5),(1,13)=>(0,0,6.5),(2,7)=>(0,1,6.5))),
    ("Cylinder(1)={0,0,0,0,0,2,1,Pi/2}; copy{Volume{1}}",
     ((0,7)=>(0,1,7),(0,8)=>(1,0,7),(2,9)=>(0.5,0,6),(2,10)=>(0,0.5,6))),
    ("Torus(1)={0,0,0,2,0.5,Pi/2}; copy{Volume{1}}",
     ((0,3)=>(0,2.5,5),(0,4)=>(2.5,0,5),(2,5)=>(2,0,5))),
    ("Box(1)={0,0,0,1,2,3}; copy{Curve{1}}",((0,9)=>(0,0,8),(0,10)=>(0,0,5))),
    ("Sphere(1)={0,0,0,1}; copy{Curve{2}}",((0,3)=>(0,0,6),(0,4)=>(0,0,4))),
    ("Box(1)={0,0,0,1,2,3}; Extrude{-1,0,0}{Surface{1};}",
     ((0,9)=>(-1,0,3),(0,10)=>(-1,0,0),(2,7)=>(-0.5,0,1.5),(2,8)=>(-0.5,1,3),
      (2,9)=>(-0.5,2,1.5),(2,10)=>(-0.5,1,0))),
    ("Cylinder(1)={0,0,0,0,0,2,1,Pi/2}; Extrude{0,-1,0}{Surface{4};}",
     ((0,7)=>(1,-1,0),(0,9)=>(0,-1,2),(2,6)=>(0.5,-0.5,0),(2,7)=>(0,-0.5,1),
      (2,8)=>(0.5,-0.5,2),(2,9)=>(1,-0.5,1))),
    ("Rectangle(1)={1,0,0,1,1}; Extrude{{0,1,0},{0,0,0},Pi/2}{Surface{1};} copy{Volume{1}}",
     ((0,11)=>(2,0,5),(0,12)=>(0,0,3),(1,15)=>(1.5,0,5))),
    ("Point(1)={1,0,0}; Point(2)={2,0,0}; Line(1)={1,2}; " *
        "Extrude{{0,1,0},{0,0,0},2*Pi}{Curve{1};} copy{Surface{1}}",
     ((0,3)=>(1,0,5),(0,4)=>(2,0,5),(2,2)=>(0,0,5))),
    (_BENT*"Extrude{Surface{1};} Using Wire {100}",
     ((0,112)=>(-0.2,-0.1,0),(0,117)=>(0.2,-0.1,1),(0,118)=>(1,-0.1,2.2),(0,121)=>(1,0.1,1.8))),
    ("Rectangle(1)={-0.2,-0.1,0.7,0.4,0.2}; "*replace(_TWISTED,"SPINE"=>"100:104") *
        "Extrude{Surface{1};} Using Wire {100}",
     ((0,105)=>(-0.129363548689,-0.0855672726566,-0.32177663476),
      (0,109)=>(0.470979498926,1.08703830988,1.70611539924))),
    ("Rectangle(1)={-0.2,-0.1,0,0.4,0.2}; "*replace(_TWISTED,"SPINE"=>"104:100:-1") *
        "Extrude{Surface{1};} Using Wire {100}",
     ((0,105)=>(0.215369881318,1.10789507778,1.9133995838),(0,110)=>(0.2,-0.1,0))))
    path=joinpath(mktempdir(),"parts.geo")
    write(path,"SetFactory(\"OpenCASCADE\");\n"*replace(script,
        r"copy\{(\w+\{\d\})\}"=>s"Translate{0,0,5}{Duplicata{\1;}}")*"\n")
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(path)
        for ((d,t),place) in places
            at=d==0 ? A.model.get_value(0,t,Float64[]) :
                A.model.occ.get_center_of_mass(d,t)
            @test collect(at) ≈ collect(place) atol=1e-9
        end
    finally
        A.finalize()
    end
end

end # module
