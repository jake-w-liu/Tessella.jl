# `General.MinX`…`General.MaxZ` read the synchronized model's bounding box
# (`GModel::current()->bounds()`, 0 for an empty model); they used to stay at
# their static 0 default, so examples/boolean/hybrid_occ_builtin.geo built a
# degenerate enclosing box. Values printed by Gmsh 4.15.2 on the same script.
using Test
using Tessella

@testset "geo General.MinX..MaxZ options" begin
    dir=mktempdir()
    path=joinpath(dir,"bounds.geo")
    write(path,"""
        a() = {General.MinX, General.MaxX, General.MinY, General.MaxY, General.MinZ, General.MaxZ};
        Point(1) = {1,2,3,0.1}; Point(2) = {4,6,3,0.1};
        b() = {General.MinX, General.MaxX, General.MinY, General.MaxY, General.MinZ, General.MaxZ};
        SetFactory("Built-in");
        c() = {General.MinX, General.MaxX, General.MinY, General.MaxY, General.MinZ, General.MaxZ};
        Point(3) = {-1,0,5,0.1};
        BoundingBox {0,10,0,20,0,0};
        d() = {General.MinX, General.MaxX, General.MinY, General.MaxY, General.MinZ, General.MaxZ};
        BoundingBox;
        e() = {General.MinX, General.MaxX, General.MinY, General.MaxY, General.MinZ, General.MaxZ};
        """)
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test ex.lists["a"]==zeros(6)
    # Not yet synchronized: still the empty-model zeros.
    @test ex.lists["b"]==zeros(6)
    @test ex.lists["c"]==[1.0,4.0,2.0,6.0,3.0,3.0]
    # A forced scene box does not change the model bounds.
    @test ex.lists["d"]==[1.0,4.0,2.0,6.0,3.0,3.0]
    @test ex.lists["e"]==[-1.0,4.0,0.0,6.0,3.0,5.0]
end

# DefaultOptions.h chooses some defaults with `#if` blocks (WIN32, __APPLE__)
# and spells Print.ParameterCommand as two adjacent C literals. The table
# generator dropped every `#if` option, so reading General.PolygonOffsetFactor
# or General.NativeFileChooser returned 0 with "Unknown number option", and it
# kept only the first literal of ParameterCommand. Gmsh 4.15.2 on Windows:
# 1, 1, 2 (int truncation), 0.25, "notepad.exe %s", "gmsh-tmp", "gmsh-errors",
# "gmsh-options", "gmshrc", the full ParameterCommand and "vim %s".
@testset "geo #if-conditional option defaults and joined literals" begin
    path=joinpath(mktempdir(),"conditional.geo")
    write(path,"""
        x = General.PolygonOffsetFactor;
        y = General.NativeFileChooser;
        General.NativeFileChooser = 2.7;
        y2 = General.NativeFileChooser;
        General.PolygonOffsetFactor = 0.25;
        x2 = General.PolygonOffsetFactor;
        s1 = StrCat(General.TextEditor);
        s2 = StrCat(General.TmpFileName);
        s3 = StrCat(General.ErrorFileName);
        s4 = StrCat(General.OptionsFileName);
        s5 = StrCat(General.SessionFileName);
        s6 = StrCat(Print.ParameterCommand);
        General.TextEditor = "vim %s";
        s7 = StrCat(General.TextEditor);
        """)
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test ex.values["x"]==(Sys.isapple() ? 0.5 : 1.0)
    @test ex.values["y"]==((Sys.isapple() || Sys.iswindows()) ? 1.0 : 0.0)
    @test ex.values["y2"]==2.0
    @test ex.values["x2"]==0.25
    dot=Sys.iswindows() ? "" : "."
    @test ex.strings["s1"]==[Sys.iswindows() ? "notepad.exe %s" :
                             Sys.isapple() ? "open -t %s" : "gedit %s"]
    @test ex.strings["s2"]==[dot*"gmsh-tmp"]
    @test ex.strings["s3"]==[dot*"gmsh-errors"]
    @test ex.strings["s4"]==[dot*"gmsh-options"]
    @test ex.strings["s5"]==[dot*"gmshrc"]
    @test ex.strings["s6"]==["Mesh.Clip=1; View.Clip=1; General.ClipWholeElements=1; " *
                             "General.Clip0D=Print.Parameter; SetChanged;"]
    @test ex.strings["s7"]==["vim %s"]
end

# The `tPoint` action multiplies a Point's coordinates and mesh size by
# `Geometry.ScalingFactor`; the option used to be ignored. Gmsh 4.15.2 on this
# script puts the Points at (2,0,0), (0,2,0) and (0,0,2), and the later
# (unscaled) `MeshSize` 0.5 splits the 2√2-long Curve into 6 segments.
@testset "geo Geometry.ScalingFactor scales Point" begin
    dir=mktempdir()
    path=joinpath(dir,"scaling.geo")
    write(path,"""
        Geometry.ScalingFactor = 2;
        Point(1) = {1, 0, 0, 0.5}; Point(2) = {0, 1, 0, 0.5}; Line(1) = {1, 2};
        Point(3) = {0, 0, 1};
        MeshSize{1, 2} = 0.5;
        Mesh 1;
        """)
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test [collect(ex.model.points[p]) for p in 1:3]==
          [[2.0,0.0,0.0],[0.0,2.0,0.0],[0.0,0.0,2.0]]
    Tessella.API.initialize()
    try
        Tessella.API.option("General.Terminal",0)
        Tessella.API.open(path)
        # 7 Curve nodes plus the free Point 3.
        @test length(Tessella.API.mesh.get_nodes()[1])==8
    finally
        Tessella.API.finalize()
    end
end

# The unit square of the CLI/IO audit with Mesh.MeshSizeMax = 0.3: Gmsh 4.15.2
# meshes it with 30 nodes and 42 triangles, and with `Geometry.ScalingFactor
# = 2;` (the option `gmsh -scale 2` sets) with 75 nodes and 120 triangles on
# [0,2]^2, the Point sizes 0.5 having become 1.0 under the 0.3 cap.
@testset "geo Geometry.ScalingFactor meshes the scaled square like Gmsh" begin
    square="""
        Point(1) = {0, 0, 0, 0.5}; Point(2) = {1, 0, 0, 0.5};
        Point(3) = {1, 1, 0, 0.5}; Point(4) = {0, 1, 0, 0.5};
        Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4}; Line(4) = {4, 1};
        Curve Loop(1) = {1, 2, 3, 4};
        Plane Surface(1) = {1};
        Mesh.MeshSizeMax = 0.3;
        """
    A=Tessella.API
    dir=mktempdir()
    for (prefix,nodes,triangles,extent) in (("",30,42,1.0),
                                            ("Geometry.ScalingFactor = 2;\n",75,120,2.0))
        path=joinpath(dir,"square.geo")
        write(path,prefix*square)
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.open(path)
            A.mesh.generate(2)
            tags,coordinates,_=A.mesh.get_nodes()
            _,_,cells=A.mesh.get_elements(2)
            @test length(tags)==nodes
            @test length(cells[1])÷3==triangles
            @test maximum(coordinates[1:3:end])==extent
        finally
            A.finalize()
        end
    end
end
