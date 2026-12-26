# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT

# The options of Gmsh in the API, in scripts and on the command line. Values
# and words are those of Gmsh 4.15.2.
module OptionRulesTest
using Test, Tessella

const API = Tessella.API
const gmsh = Tessella.gmsh
const Tables = Tessella.IO

function session(f)
    API.initialize()
    try
        API.option("General.Terminal",0)
        f()
    finally
        API.finalize()
    end
end

function script(f, text)
    mktempdir() do dir
        path = joinpath(dir,"a.geo");write(path,text)
        f(path)
    end
end
run_script(text) = script(path->Tessella.execute_geo(path),text)

# The messages of the session while `f` runs.
function messages(f)
    API.logger.start()
    try
        f()
        return copy(API.logger.get())
    finally
        API.logger.stop()
    end
end

# Where the largest size is below the smallest one, the largest wins. The lines, triangles and
# tetrahedra of a box at 0.2 are Gmsh's, whichever size a program sets first.
@testset "MeshSizeMin above MeshSizeMax" begin
    counts() = [length(only(API.mesh.get_elements(d)[2])) for d in 1:3]
    for sizes in (("Min"=>0.5,"Max"=>0.2),("Max"=>0.2,"Min"=>0.5))
        session() do
            API.model.occ.add_box(0,0,0,1,1,1);API.model.occ.synchronize()
            foreach(((name,value),)->API.option("Mesh.MeshSize$name",value),sizes)
            API.mesh.generate(3)
            @test counts()==[60,396,734]
        end
    end
    field = """SetFactory("OpenCASCADE");
        Mesh.MeshSizeMin=0.5; Mesh.MeshSizeMax=0.2; Box(1)={0,0,0,1,1,1};
        Field[1]=MathEval; Field[1].F="0.3"; Background Field=1; Mesh 3;"""
    session(()->script(path->(API.open(path);@test counts()==[60,396,734]),field))
end

@testset "all names are known, others are refused" begin
    session() do
        for (kind,table) in ((API.option,Tables._GEO_NUMBER_OPTION_TABLE),
                (API.option_string,Tables._GEO_STRING_OPTION_TABLE),
                (API.option_color,Tables._GEO_COLOR_OPTION_TABLE))
            names = ["$family.$member" for (family,members) in table for member in keys(members)]
            unusable = filter(names) do name
                try
                    value = kind(name)
                    kind === API.option_color ? kind(name,value...) : kind(name,value)
                    false
                catch
                    true
                end
            end
            # `Mesh.Points` is a deprecated color name and a number.
            @test isempty(unusable)
        end
        for name in ("Foo","Mesh","Mesh.Foo","mesh.Algorithm"," Mesh.Algorithm","Mesh.Algorithm.X","View[0].Foo","Foo.Bar")
            @test_throws "Could not get option '$name'" API.option(name)
            @test_throws "Could not set option '$name'" API.option(name,1)
            @test_throws "Could not get option '$name'" gmsh.option.getString(name)
            @test_throws "Could not set option '$name'" gmsh.option.setString(name,"a")
            @test_throws "Could not get option '$name'" gmsh.option.getColor(name)
            @test_throws "Could not set option '$name'" gmsh.option.setColor(name,1,2,3)
        end
        # A number is not a string.
        @test_throws "Could not get option 'Mesh.Algorithm'" gmsh.option.getString("Mesh.Algorithm")
    end
    for (text,message) in (("a=Mesh.Foo;","Unknown number option 'Mesh.Foo'"),
            ("Mesh.Foo=1;","Unknown number option 'Mesh.Foo'"),("Mesh.Foo+=1;","Unknown number option 'Mesh.Foo'"),
            ("View[0].Foo=1;","Unknown number option 'View.Foo'"),("Foo.Bar=1;","Unknown number option category 'Foo'"),
            ("a=Str(Mesh.Algorithm);","Unknown string option 'Mesh.Algorithm'"),
            ("Mesh.Foo=\"a\";","Unknown string option 'Mesh.Foo'"),
            ("Mesh.Color.Foo={1,2,3};","Unknown color option 'Mesh.Foo'"),
            ("Geometry.Color.Points=View.Color.Foo;","Unknown color option 'View.Foo'"))
        @test run_script(text).errors == [message]
    end
end

@testset "values are stored as in Gmsh" begin
    session() do
        for (name,value,stored) in (("Mesh.Algorithm",6.7,6),("Mesh.Algorithm",99,99),
                ("Mesh.SurfaceFaces",3.7,3),("General.Axes",-2.5,0),("General.Axes",3.7,3),
                ("Geometry.OCCScaling",-2.5,-2.5),("Mesh.MinCircleNodes",0,2),
                ("Print.Format",-2.5,-2),("Mesh[2].Smoothing",4,4),("View.RangeType",9,1),
                ("View[3].NbIso",5,5),("Mesh.NbNodes",7,0),("PostProcessing.NbViews",7,0))
            @test API.option(name,value) == stored && API.option(name) == stored
        end
        @test API.option("Mesh.Smoothing") == 4 && API.option("View.NbIso") == 5
        # Values that no mesh can follow stay errors.
        for (name,value) in (("Mesh.MeshSizeMax",0),("Mesh.MeshSizeMin",-1),("Mesh.MeshSizeFactor",0),
                ("Mesh.TransfiniteTri",7),("Mesh.Algorithm",true),("Mesh.Algorithm",NaN))
            @test_throws ArgumentError API.option(name,value)
        end
        @test gmsh.option.getColor("Mesh.Triangles") == (160,150,255,255)
        gmsh.option.setColor("Mesh.Color.Points",1,2,3)
        @test gmsh.option.getColor("Mesh.Nodes") == gmsh.option.getColor("Mesh.Points") == (1,2,3,255)
        @test_throws "color components" gmsh.option.setColor("Mesh.Points",300,0,0)
        gmsh.option.setString("View.Format","%g")
        @test gmsh.option.getString("View.NumberFormat") == "%g" && gmsh.option.getString("General.Version") == "4.15.2"
        view = gmsh.view.add("v")
        @test gmsh.view.option.getNumber(view,"NbIso") == 5 && gmsh.view.option.getString(view,"NumberFormat") == "%g"
        @test gmsh.option.getString("View[0].Name") == "v" && gmsh.option.getNumber("PostProcessing.NbViews") == 1
        gmsh.option.restoreDefaults()
        @test gmsh.view.option.getNumber(view,"NbIso") == 10 && gmsh.option.getNumber("Mesh.Smoothing") == 1
        @test gmsh.option.getColor("Mesh.Nodes") == (0,0,255,255)
    end
end

@testset "a deprecated name is another name of the option" begin
    old = """
    Mesh.CharacteristicLengthMax=0.5;Mesh.MinimumElementsPerTwoPi=9;Mesh.CharacteristicLengthFactor=-1;
    Geometry.Color.Lines={1,2,3};General.BoundingBoxSize=7;Mesh.NbNodes=7;
    a[]={Mesh.MeshSizeMax,Mesh.MeshSizeFromCurvature,Mesh.MeshSizeFactor,Mesh[4].MeshSizeMax,General.BoundingBoxSize,Mesh.NbNodes};
    """
    @test run_script(old).lists["a"] == [.5,9,1,.5,1,0]
    session() do
        script(path->API.open(path),old)
        @test API.option("Mesh.CharacteristicLengthMax") == API.option("Mesh.MeshSizeMax") == .5
        @test API.option("Mesh.MeshSizeFromCurvature") == 9
        @test API.option_color("Geometry.Curves") == (1,2,3,255)
        @test length(Tables._GEO_OPTION_ALIASES["Mesh"]) > 10 && !haskey(API.OPTIONS,"Mesh.CharacteristicLengthMax")
    end
end

@testset "a session and its scripts share their options" begin
    session() do
        gmsh.option.setNumber("Print.GeoLabels",0);gmsh.option.setString("General.DefaultFileName","one")
        gmsh.option.setColor("Mesh.Triangles",4,5,6);gmsh.option.setNumber("View.NbIso",7)
        script("""
        a=Print.GeoLabels;s=Str(General.DefaultFileName);n=View[0].NbIso;c[]={};
        Geometry.Color.Points=Mesh.Color.Triangles;
        If(a!=0||n!=7||StrCmp(s,"one")) Error("the script does not have the options"); EndIf
        Print.GeoLabels=3;General.DefaultFileName="two";View.NbIso=8;Mesh.Color.Triangles={7,8,9};
        """) do path
            API.open(path)
        end
        @test gmsh.option.getNumber("Print.GeoLabels") == 3 && gmsh.option.getString("General.DefaultFileName") == "two"
        @test gmsh.option.getColor("Mesh.Triangles") == (7,8,9,255) && gmsh.option.getColor("Geometry.Points") == (4,5,6,255)
        @test gmsh.view.option.getNumber(gmsh.view.add("new"),"NbIso") == 8
        script("Delete Options;\nView[0].NbIso=3;") do path
            API.merge(path)
        end
        @test gmsh.option.getNumber("Print.GeoLabels") == 1 && gmsh.option.getString("General.DefaultFileName") == "untitled.geo"
        @test gmsh.option.getNumber("View[0].NbIso") == 3
        # A script that fails changes nothing. `Delete Options` told the
        # session to go on after errors.
        @test gmsh.option.getNumber("General.AbortOnError") == 0
        gmsh.option.setNumber("General.AbortOnError",2)
        script("Print.GeoLabels=5;General.DefaultFileName=\"x\";Error(\"stop\");Point(1)={};") do path
            @test_throws Exception API.open(path)
        end
        @test gmsh.option.getNumber("Print.GeoLabels") == 1 && gmsh.option.getString("General.DefaultFileName") == "untitled.geo"
        # A new session starts from the defaults.
        gmsh.option.setString("General.DefaultFileName","y");API.initialize()
        @test gmsh.option.getString("General.DefaultFileName") == "untitled.geo"
    end
end

# Every value below is one of Gmsh 4.15.2's.
@testset "options of the geometry" begin
    geo, model, mesh = gmsh.model.geo, gmsh.model, gmsh.model.mesh
    arc(expert, old, from, to) = begin
        geo.addPoint(0,0,0,.3,1);geo.addPoint(from...,0,.3,2);geo.addPoint(to...,0,.3,3)
        gmsh.option.setNumber("General.ExpertMode",expert);gmsh.option.setNumber("Geometry.OldCircle",old)
        geo.addCircleArc(2,1,3,1);geo.synchronize()
        return model.getValue(1,1,[0,.25,1])
    end
    up, right, d = (0,1), (1,0), sqrt(.5)
    session(()->@test arc(0,0,up,right) ≈ [0,1,0,sin(pi/8),cos(pi/8),0,1,0,0] atol=1e-14)
    # The old description turns counterclockwise, whichever way is shorter.
    session(()->@test_throws "greater than Pi" arc(0,1,up,right))
    session(()->@test arc(1,1,up,right) ≈ [0,1,0,-cos(pi/8),sin(pi/8),0,1,0,0] atol=1e-14)
    @test run_script("General.ExpertMode=1;Point(1)={0,0,0};Point(2)={1,0,0};Circle(1)={2,1,2};").errors == []
    for (exact, value) in ((1,[1.0888353435569702,0.6084518013952913,0.2]),(0,[1.0736937151343176,0.5688480826339207,0.2]))
        session() do
            gmsh.option.setNumber("Geometry.ExactExtrusion",exact)
            geo.addSpline([geo.addPoint(x...) for x in ((1,0,0),(1.5,.3,.5),(1.2,0,1))],1)
            geo.revolve([(1,1)],0,0,0,0,0,1,1.3);geo.synchronize()
            @test model.getValue(2,only(model.getEntities(2))[2],[.2,.3]) ≈ value
        end
    end
end

@testset "options of meshes" begin
    geo, model, mesh = gmsh.model.geo, gmsh.model, gmsh.model.mesh
    square() = (p=[geo.addPoint(x,y,0,.4) for (x,y) in ((0,0),(1,0),(1,1),(0,1))];
        for i in 1:4 geo.addLine(p[i],p[mod1(i+1,4)]) end;
        geo.addCurveLoop(1:4,1);geo.addPlaneSurface([1],1);geo.synchronize())
    # Sizes of the control points of a curve.
    for (add, value, count) in ((geo.addSpline,1,31),(geo.addBSpline,1,27),(geo.addBezier,1,27),(geo.addSpline,0,24))
        session() do
            gmsh.option.setNumber("Mesh.MeshSizeFromParametricPoints",value)
            add([geo.addPoint(x,y,0,s) for (x,y,s) in ((0,0,.5),(1,.5,.05),(2,-.5,.4),(3,0,.02))],1);geo.synchronize()
            mesh.generate(1);@test length(mesh.getNodes(1,1)[1]) == count
        end
    end
    # Opposite sides with different numbers of nodes: triangles, quadrangles, sums of x and y inside.
    for (sides, cells, x, y) in (((3,3,5,3),(2,6),1,1.5),((5,3,3,3),(2,6),2,1.5),((3,3,3,5),(2,6),1.5,1),
            ((3,5,3,3),(2,6),1.5,2),((3,3,5,4),(3,9),1.75,2.5),((5,4,3,3),(3,9),4.25,3.5),((3,5,5,3),(4,12),3.5,6.5)), quads in (true,false)
        session() do
            square();gmsh.option.setNumber("Mesh.QuasiTransfinite",1)
            foreach(i->mesh.setTransfiniteCurve(i,sides[i]),1:4);mesh.setTransfiniteSurface(1)
            quads && mesh.setRecombine(2,1)
            mesh.generate(2)
            @test (length(mesh.getElementsByType(2)[1]),length(mesh.getElementsByType(3)[1])) == (quads ? cells : (cells[1]+2cells[2],0))
            inside = reshape(mesh.getNodes(2,1)[2],3,:)
            @test sum(inside;dims=2) ≈ [x,y,0]
        end
    end
    # How far beside an element a point may lie.
    for (tolerance, found) in ((1e-6,false),(1e-1,true))
        session() do
            model.occ.addBox(0,0,0,1,1,1);model.occ.synchronize();gmsh.option.setNumber("Mesh.MeshSizeMax",.6)
            gmsh.option.setNumber("Mesh.ToleranceReferenceElement",tolerance);mesh.generate(3)
            locate() = mesh.getElementByCoordinates(.5,.5,1.001,3,true)
            found ? (@test locate()[2] == 4) : @test_throws "no element found" locate()
        end
    end
    # Middle nodes of a curve that repeats another one with other parameters.
    for (value, first) in ((0,3.083683),(1,3.090082),(2,3.090082))
        session() do
            gmsh.option.setNumber("Mesh.HighOrderPeriodic",value)
            for x in (0,3), (k,(a,b)) in enumerate(((0,0),(1,0),(.5,.6),(.2,.5)))
                geo.addPoint(x+a,b,0,.5,10x+k)
            end
            geo.addSpline([1,4,3,2],1);geo.addBSpline([31,34,33,32],2);geo.synchronize()
            mesh.setPeriodic(1,[2],[1],[1,0,0,3,0,1,0,0,0,0,1,0,0,0,0,1]);mesh.generate(1);mesh.setOrder(2)
            @test mesh.getNodes(1,2)[2][10] ≈ first atol=1e-6
        end
    end
end

@testset "options of files" begin
    geo, model, mesh = gmsh.model.geo, gmsh.model, gmsh.model.mesh
    mktempdir() do dir
        file = joinpath(dir,"a.msh")
        pairs() = length(mesh.getPeriodicNodes(1,2,true)[2])
        for (value, stored) in ((0,4),(1,7))
            session() do
                p = [geo.addPoint(x,y,0,.4) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
                geo.addCurveLoop([geo.addLine(p[i],p[mod1(i+1,4)]) for i in 1:4],1);geo.addPlaneSurface([1],1);geo.synchronize()
                mesh.setPeriodic(1,[2],[4],[1,0,0,1,0,1,0,0,0,0,1,0,0,0,0,1]);mesh.generate(2);mesh.setOrder(2)
                gmsh.option.setNumber("Mesh.HighOrderSavePeriodic",value);gmsh.write(file)
                lines = readlines(file)
                @test lines[findlast(startswith("16 "),lines)+1] == string(stored) && pairs() == 7
                # Reading finds the pairs that the file leaves out.
                gmsh.open(file);@test pairs() == 7
            end
        end
        # Two triangles with surfaces of their own and no other entity.
        write(file,"\$MeshFormat\n2.2 0 8\n\$EndMeshFormat\n\$Nodes\n4\n1 0 0 0\n2 1 0 0\n3 1 1 0\n4 0 1 0\n\$EndNodes\n" *
            "\$Elements\n2\n1 2 2 1 1 1 2 3\n2 2 2 2 2 1 3 4\n\$EndElements\n")
        entities() = [length(model.getEntities(d)) for d in 0:2]
        for (value, expected) in ((0,[0,0,2]),(1,[2,3,2]))
            session() do
                gmsh.option.setNumber("Mesh.CreateTopologyMsh2",value);gmsh.open(file)
                @test entities() == expected && length(mesh.getNodes()[1]) == 4
            end
            read = run_script("Mesh.CreateTopologyMsh2=$value;Merge \"$(replace(file,'\\'=>'/'))\";")
            @test length(read.model.discrete) == sum(expected)
        end
        # The saved type of a view with a value per node of an element.
        for (option, section, data) in (("ForceNodeData","NodeData",["1 1","2 4","3 6","4 5"]),
                ("ForceElementData","ElementData",["1 1","2 4"]),("SaveMesh","ElementNodeData",["1 3 1 2 3","2 3 4 5 6"]))
            session() do
                view = gmsh.view.add("a")
                gmsh.view.addListData(view,"ST",2,[0,1,0, 0,0,1, 0,0,0, 1,2,3,  1,1,0, 0,1,1, 0,0,0, 4,5,6])
                gmsh.option.setNumber("PostProcessing."*option,1);gmsh.view.write(view,file)
                lines = readlines(file);at = findfirst(==("\$"*section),lines)
                @test at !== nothing && lines[at+9:at+8+length(data)] == data
            end
        end
    end
end

@testset "an option without effect warns once" begin
    name = "Geometry.OCCUseGenericClosestPoint"
    @test haskey(Tables._OPTIONS_WITHOUT_EFFECT,name)
    # The partitioner is given these two, and has the least cut whatever they say.
    @test all(haskey(Tables._OPTIONS_WITHOUT_EFFECT,"Mesh.$metis") for metis in ("MetisObjective","MetisMinConn"))
    session() do
        warned(f) = count(contains("$name has no effect"),messages(f))
        @test warned(()->API.option(name,0)) == 0
        @test warned(()->API.option(name,1)) == 1
        @test warned(()->API.option(name,2)) == 0
        @test script(path->warned(()->API.open(path)),"$name=3;") == 0 && API.option(name) == 3
        # What only the display uses is silent.
        @test isempty(messages(()->(API.option("Mesh.SurfaceFaces",1);API.option_color("Mesh.Triangles",1,2,3))))
        API.initialize();API.option("General.Terminal",0)
        @test warned(()->API.option(name,1)) == 1
    end
    @test count(contains("$name has no effect"),run_script("$name=0;$name=1;$name=2;").warnings) == 1
    @test all(reason->!isempty(reason) && islowercase(first(reason)) || isuppercase(first(reason)),
              values(Tables._OPTIONS_WITHOUT_EFFECT))
end

# What Gmsh 4.15.2 prints and logs for the same script, apart from the colors
# and from the lines about the file itself.
@testset "General.Terminal silences the terminal, not the logger" begin
    text = """
    Printf("a");
    Warning("w");
    x=y;
    Error("e");
    General.Verbosity=2;
    Printf("b");
    Warning("v");
    General.Verbosity=1;
    Warning("u");
    Error("f");
    """
    # The lines on the two streams while `f` runs.
    function printed(f)
        mktempdir() do dir
            open(joinpath(dir,"out"),"w") do out
                open(joinpath(dir,"err"),"w") do err
                    redirect_stdio(f;stdout=out,stderr=err)
                end
            end
            readlines(joinpath(dir,"out")),readlines(joinpath(dir,"err"))
        end
    end
    script(text) do path
        unknown = "'$path', line 3: Unknown variable 'y'"
        out = ["a"];err = ["Warning : w","Error   : $unknown","Error   : e","Warning : v","Error   : f"]
        log = ["Direct: a","Warning: w","Error: $unknown","Error: e","Warning: v","Error: f"]
        for terminal in (1,0)
            session() do
                gmsh.option.setNumber("General.AbortOnError",0);gmsh.logger.start()
                gmsh.option.setNumber("General.Terminal",terminal)
                @test printed(()->gmsh.open(path)) == (terminal == 1 ? (out,err) : (String[],String[]))
                @test filter(!startswith("Info"),gmsh.logger.get()) == log
                gmsh.logger.stop()
            end
        end
        # The command line prints unless it is told not to.
        shell(arguments...) = printed(()->try;Tessella.CLI.main([path,"-0",arguments...]);catch;end)
        @test shell()[1][1] == "a" && issubset(err,shell()[2])
        @test shell("-setnumber","General.Terminal","0") == (String[],String[])
    end
    # `Delete Options` sets the defaults, and that of General.Terminal is 0.
    script("Printf(\"a\");\nDelete Options;\nPrintf(\"b\");\n") do path
        @test printed(()->Tessella.execute_geo(path)) == (["a"],String[])
    end
    # A record of unknown type in a `.pos` file is an error like any other. Its line is one less
    # with Windows line ends, as in Gmsh.
    script("View \"v\" {\nSP(0,0,0){1};\nXX(0,0,0){1};\n};\nMerge \"a.pos\";\nPrintf(\"%g\",PostProcessing.NbViews);\n") do path
        pos = joinpath(dirname(path),"a.pos");write(pos,"View \"p\" {\nSP(0,0,0){1};\nYY(0,0,0){1};\n};\n")
        windows = joinpath(dirname(path),"b.pos");write(windows,replace(read(pos,String),"\n"=>"\r\n"))
        message = "'$pos', line 3: Unknown element type 'YY'"
        for (file,message) in ((pos,message),(windows,"'$windows', line 2: Unknown element type 'YY'")),
                (abort,views) in ((2,0),(0,1)), read in (gmsh.open,gmsh.merge)
            session() do
                gmsh.option.setNumber("General.AbortOnError",abort);gmsh.logger.start()
                abort == 0 ? read(file) : @test_throws message read(file)
                @test length(gmsh.view.getTags()) == views
                @test filter(!startswith("Info"),gmsh.logger.get()) == ["Error: $message"]
                @test gmsh.logger.getLastError() == message
                gmsh.logger.stop()
            end
        end
        session() do
            @test_throws "Unknown element type 'XX'" gmsh.open(path)
            gmsh.option.setNumber("General.AbortOnError",0);gmsh.logger.start();gmsh.open(path)
            @test filter(!startswith("Info"),gmsh.logger.get()) ==
                ["Error: '$path', line 3: Unknown element type 'XX'","Error: $message","Direct: 2"]
            gmsh.logger.stop()
        end
    end
end

@testset "warnings of readers and writers are messages" begin
    mktempdir() do dir
        facet(corners) = "facet normal 0 0 0\nouter loop\n"*join("vertex $corner\n" for corner in corners)*"endloop\nendfacet\n"
        stl = joinpath(dir,"a.stl");geo = joinpath(dir,"a.geo")
        write(stl,"solid a\n"*facet(("0 0 0","1 0 0","0 1 0"))*facet(("1 1 0","1 1 0","1 1 0"))*"endsolid a\n")
        write(geo,"Merge \"a.stl\";\n")
        skipped(lines) = count(contains("skipped 1 degenerate facet"),lines)
        for read in (()->gmsh.open(stl),()->gmsh.merge(stl),()->gmsh.open(geo))
            session() do
                lines = @test_logs messages(read)
                @test skipped(lines) == 1 && startswith(lines[findfirst(contains("skipped"),lines)],"Warning: ")
            end
        end
        @test skipped((@test_logs Tessella.execute_geo(geo)).warnings) == 1
        session() do
            box = gmsh.model.occ.addBox(0,0,0,1,1,1)
            @test messages(()->gmsh.model.occ.affineTransform([(3,box)],[1,0,0,0,0,1,0,0,0,0,1])) ==
                ["Warning: 11 < 12 entries in affine transform matrix"]
        end
        # The readers themselves use Julia's logger, and records of others go there as well.
        @test_logs (:warn,r"skipped 1 degenerate facet") Tessella.IO.read_stl(stl)
        @test_logs (:warn,"mine") (:info,"note") Tessella.IO._with_messages(error) do
            @warn "mine"
            @info "note"
            @debug "nobody asked"
        end
    end
end

@testset "options of the command line" begin
    script("Point(1)={0,0,0};Point(2)={1,0,0};Line(1)={1,2};Print.GeoLabels=Print.GeoLabels+1;") do path
        out = path*".msh"
        Tessella.CLI.main([path,"-1","-o",out,"-setnumber","Mesh.SurfaceFaces","1","-setnumber","Mesh.CharacteristicLengthMax","0.25",
                           "-setstring","General.DefaultFileName","x"])
        @test size(Tessella.IO.read_msh(out).mesh.segs,2) == 5
        @test_throws "Mesh.Foo" Tessella.CLI.main([path,"-1","-o",out,"-setnumber","Mesh.Foo","1"])
        # A mesh file as input: the options belong to the session.
        @test Tessella.CLI.main([out,"-o",path*".vtk","-save","-setnumber","Mesh.SurfaceFaces","1",
                                 "-setstring","Geometry.OCCSTEPAuthor","x"]) !== nothing
        @test_throws "Could not set option 'Mesh.Foo'" Tessella.CLI.main([out,"-o",path*".vtk","-save","-setnumber","Mesh.Foo","1"])
        @test_throws "Could not set option 'Mesh.Foo'" Tessella.CLI.main([out,"-o",path*".vtk","-save","-setstring","Mesh.Foo","x"])
    end
end

# The results of these calls in Gmsh: the surface and what `extrude` returns,
# the copy, the number of entities per dimension and the last coordinates.
@testset "geometry options hold for the calls of the API" begin
    function square(geo;options...)
        gmsh.model.add("m")
        for (name,value) in options;gmsh.option.setNumber("Geometry.$name",value);end
        gmsh.model.add("n")
        p = [geo.addPoint(x,y,0) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
        l = [geo.addLine(p[i],p[mod1(i+1,4)]) for i in 1:4]
        s = geo.addPlaneSurface([geo.addCurveLoop(l)])
        swept = haskey(options,:ExtrudeSplinePoints) ? geo.twist([(2,s)],0,0,0,0,0,1,0,0,1,.5) : geo.extrude([(2,s)],0,0,1)
        geo.synchronize();copied = geo.copy([(2,s)]);geo.synchronize()
        group = gmsh.model.addPhysicalGroup(2,[s])
        count = [length(gmsh.model.getEntities(dim)) for dim in 0:3]
        gmsh.option.restoreDefaults()
        return Int(s),last.(swept),last.(copied),count,Int(group)
    end
    session() do
        geo = gmsh.model.geo
        @test square(geo) == (1,[26,1,13,17,21,25],[27],[24,16,7,1],1)
        @test square(geo;ExtrudeReturnLateralEntities=0) == (1,[26,1],[27],[24,16,7,1],1)
        @test square(geo;FirstEntityTag=100) == (100,[125,100,112,116,120,124],[126],[24,16,7,1],1)
        @test square(geo;OldNewReg=0) == (1,[7,1,3,4,5,6],[8],[24,16,7,1],1)
        @test square(geo;AutoCoherence=0) == (1,[26,1,13,17,21,25],[27],[60,24,7,1],1)
        @test square(geo;ExtrudeSplinePoints=3)[4] == [32,16,7,1]
        @test square(geo;FirstPhysicalTag=7) == (1,[28,1,15,19,23,27],[29],[24,16,7,1],7)
        @test square(gmsh.model.occ;FirstEntityTag=100)[[1,3]] == (100,[106])
        gmsh.option.setNumber("Geometry.ScalingFactor",2);gmsh.model.add("scaled")
        geo.addPoint(1,2,3);geo.synchronize()
        @test gmsh.model.getBoundingBox(0,1)[4:6] == (2,4,6)
    end
end

# The numbers of cells that Gmsh puts on the copies, without and with
# Geometry.CopyMeshingMethod.
@testset "copies take the meshing method of their originals" begin
    square = """
        Point(1)={0,0,0,.5};Point(2)={1,0,0,.5};Point(3)={1,1,0,.5};Point(4)={0,1,0,.5};
        Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};
        """
    grid = "Transfinite Curve{1,3}=5;Transfinite Curve{2,4}=4;Transfinite Surface{1}"
    copied = "Translate{0,0,3}{Duplicata{Surface{1};}}"
    cube = "Extrude{0,0,1}{Surface{1};}Transfinite Curve{:}=4;Transfinite Surface{:};"
    cells(dim,tag) = sum(length,gmsh.model.mesh.getElements(dim,tag)[2];init=0)
    quads(tag) = length(gmsh.model.mesh.getElementsByType(3,tag)[1])
    warned(log) = count(contains("specifications can be copied"),log)
    session() do
        for (text,dim,copy,kept,given,recombined,warnings) in [
                ("Transfinite Curve{1}=8;Translate{0,0,1}{Duplicata{Curve{1};}}",1,5,2,7,false,0),
                (grid*";Recombine Surface{1};"*copied,2,5,14,12,true,0),
                (grid*"={1,2,3,4};"*copied,2,5,14,24,false,1),
                (grid*" Alternate;Smoother Surface{1}=5;"*copied,2,5,14,24,false,0),
                ("MeshAlgorithm Surface{1}=1;MeshSizeFromBoundary Surface{1}=0;"*copied,2,5,14,8,false,0),
                (cube*"Transfinite Volume{1};Recombine Surface{:};Translate{0,0,3}{Duplicata{Volume{1};}}",3,27,100,27,false,0),
                ("Transfinite Curve{1}=8;Extrude{0,0,1}{Curve{1};}",2,8,25,28,false,0),
                (grid*";Recombine Surface{1};Extrude{0,0,1}{Surface{1};}",2,26,14,12,true,0)]
            for option in (0,1)
                script("Geometry.CopyMeshingMethod=$option;\n"*square*text*"\n") do path
                    log = messages(()->API.open(path))
                    @test warned(log) == option*warnings
                end
                gmsh.model.mesh.generate(dim)
                @test cells(dim,copy) == (option==0 ? kept : given)
                dim==2 && @test quads(copy) == (recombined && option==1 ? given : 0)
            end
        end
    end
    # The same through the API: the copies keep their laws when the geometry is
    # synchronized again.
    session() do
        geo = gmsh.model.geo;gmsh.option.setNumber("Geometry.CopyMeshingMethod",1)
        for make in (s->geo.translate(geo.copy([(2,s)]),0,0,1),s->geo.extrude([(2,s)],0,0,1))
            gmsh.model.add("copy")
            p = [geo.addPoint(x,y,0,.5) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
            l = [geo.addLine(p[i],p[mod1(i+1,4)]) for i in 1:4]
            s = geo.addPlaneSurface([geo.addCurveLoop(l)])
            for (curve,nodes) in zip(l,(6,4,6,4));geo.mesh.setTransfiniteCurve(curve,nodes,"Progression",1.4);end
            geo.mesh.setTransfiniteSurface(s,"Right");geo.mesh.setRecombine(2,s)
            make(s);geo.synchronize();geo.synchronize();gmsh.model.mesh.generate(2)
            @test [cells(1,tag) for tag in 6:9] == [5,3,5,3]
            @test quads(last(gmsh.model.getEntities(2))[2]) == 15
        end
    end
    # Gmsh puts the small segments at the other end for the copy of a Curve
    # that is used against its direction.
    session() do
        script("Geometry.CopyMeshingMethod=1;\n"*square*
               "Transfinite Curve{1}=6 Using Progression 1.5;Extrude{0,0,1}{Curve{-1};}\n") do path
            API.open(path)
        end
        gmsh.model.mesh.generate(1)
        nodes(curve) = sort(gmsh.model.mesh.getNodes(1,curve)[2][1:3:end])
        # Each direction integrates the law to about 1e-9 of the geometric series.
        law = cumsum(1.5 .^ (0:3)) .* 0.5/(1.5^5-1)
        @test nodes(1) ≈ law atol=1e-8
        @test nodes(5) ≈ law atol=1e-8
    end
end

@testset "statistics are computed" begin
    session() do
        @test gmsh.option.getNumber("General.MaxX") == 0
        gmsh.model.occ.addBox(0,0,0,1,2,3);gmsh.model.occ.synchronize()
        @test gmsh.option.getNumber("General.MaxZ") ≈ 3 atol=1e-6
        gmsh.model.mesh.generate(3)
        nodes,elements = gmsh.model.mesh.getNodes()[1],gmsh.model.mesh.getElements(3)[2][1]
        @test gmsh.option.getNumber("Mesh.NbNodes") == length(nodes) && gmsh.option.getNumber("Mesh.NbTetrahedra") == length(elements)
        quality = gmsh.model.mesh.getElementQualities(elements)
        @test gmsh.option.getNumber("Mesh.MinQuality") == minimum(quality) && gmsh.option.getNumber("Mesh.AvgQuality") ≈ sum(quality)/length(quality)
        @test gmsh.option.getNumber("Mesh.CpuTime") >= 0
    end
    result = run_script("""
    Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={1,1,0};Line(1)={1,2};Line(2)={2,3};Line(3)={3,1};
    Curve Loop(1)={1,2,3};Plane Surface(1)={1};a=Mesh.MinQuality;Mesh.MeshSizeMax=5;Mesh 2;b=Mesh.MinQuality;c=Mesh.AvgQuality;
    """)
    @test result.values["a"] == 0 && 0 < result.values["b"] <= result.values["c"] <= 1
end

@testset "an option file has what differs from the defaults" begin
    written = session() do
        gmsh.option.setNumber("General.AbortOnError",0)
        gmsh.option.setNumber("Mesh.CharacteristicLengthMax",0.9);gmsh.option.setNumber("Mesh.MinimumElementsPerTwoPi",7)
        gmsh.option.setString("General.DefaultFileName","a.geo");gmsh.option.setColor("Mesh.Points",1,2,3,4)
        gmsh.option.setColor("Geometry.Color.Lines",5,6,7);gmsh.option.setNumber("Print.GeoLabels",0)
        view = gmsh.view.add("v");gmsh.view.addListData(view,"SP",1,[0,0,0,1.])
        gmsh.option.setNumber("View[0].NbIso",5);gmsh.option.setString("View[0].Format","%g");gmsh.option.setColor("View[0].Axes",9,8,7)
        mktempdir() do dir
            path = joinpath(dir,"x.opt");gmsh.write(path);readlines(path)
        end
    end
    # Gmsh writes these statements and four about the program, and its order
    # within a family is that of its tables.
    program = r"^(General\.(BuildInfo|BuildOptions|ExecutableFileName|Version)|Print\.Format) = "
    @test filter(!contains(program),rstrip.(written,';')) == split("""
        General.DefaultFileName = "a.geo"
        Geometry.Color.Curves = {5,6,7}
        Mesh.MeshSizeFromCurvature = 7
        Mesh.MeshSizeMax = 0.9
        Mesh.Color.Nodes = {1,2,3}
        PostProcessing.NbViews = 1
        View[0].Name = "v"
        View[0].NumberFormat = "%g"
        View[0].Max = 1
        View[0].MaxVisible = 1
        View[0].Min = 1
        View[0].MinVisible = 1
        View[0].NbIso = 5
        View[0].Time = 0
        View[0].Color.Axes = {9,8,7}
        Print.GeoLabels = 0""",r"\n *";keepempty=false)
end

@testset "unit and scale of CAD files" begin
    fixture = joinpath(pkgdir(Tessella),"test","fixtures","brep_native_analytic.brep")
    mktempdir() do dir
        step = joinpath(dir,"box.step");brep = joinpath(dir,"a.brep");cp(fixture,brep)
        # The bounding box of what `read()` imports with these options.
        function bounds(read,unit,scale)
            API.initialize()
            try
                API.option("General.Terminal",0)
                API.option_string("Geometry.OCCTargetUnit",unit);API.option("Geometry.OCCScaling",scale)
                read()
                return collect(API.model.get_bounding_box(-1,-1))
            finally
                API.finalize()
            end
        end
        session() do
            API.model.occ.add_box(1,0,0,1,2,3);API.model.occ.synchronize();API.write(step)
        end
        box = [1,0,0,2,2,3]
        merged(path) = ()->API.merge(path)
        imported(path) = ()->(API.model.occ.import_shapes(path);API.model.occ.synchronize())
        for (unit,scale,factor) in (("",1,1),("",2,2),("M",1,1e-3),("CM",2,0.2),("INCH",1,1/25.4),("UM",1,1e3)),
                read in (merged,imported)
            @test bounds(read(step),unit,scale) ≈ factor*box atol=1e-6*factor
        end
        @test bounds(merged(step),"",-1) ≈ [-2,-2,-3,-1,0,0] atol=1e-6
        plain = bounds(merged(brep),"",1)
        @test bounds(merged(brep),"M",1) == plain
        @test bounds(merged(brep),"M",2) ≈ 2plain rtol=1e-6
        script = joinpath(dir,"brep.geo");write(script,"Merge \"a.brep\";\n")
        @test bounds(()->API.open(script),"",1) == plain
        @test_throws "Could not set OpenCASCADE target unit 'mm'" bounds(merged(step),"mm",1)
        @test_throws "OCCScaling" bounds(merged(step),"",0)
        for read in ("Merge \"box.step\";","SetFactory(\"OpenCASCADE\");v() = ShapeFromFile(\"box.step\");")
            path = joinpath(dir,"a.geo");write(path,"Geometry.OCCTargetUnit=\"CM\";Geometry.OCCScaling=5;\n"*read*"\n")
            @test bounds(()->API.open(path),"",1) ≈ box/2 atol=1e-6
        end
    end
end

# Two files of Gmsh with a cylinder, a disk, a line and a point. As in Gmsh,
# `open` and `merge` keep the faces, curves and points that belong to no solid,
# `importShapes` and `ShapeFromFile` do not.
@testset "free shapes of CAD files" begin
    occ = gmsh.model.occ
    # The entities with their boxes and, for solids, their volumes.
    function entities(read;scale=1)
        gmsh.initialize()
        try
            gmsh.option.setNumber("General.Terminal",0);gmsh.option.setNumber("Geometry.OCCScaling",scale)
            read()
            tags = gmsh.model.getEntities()
            return tags,[collect(gmsh.model.getBoundingBox(d,t)) for (d,t) in tags],
                [occ.getMass(3,t) for (d,t) in tags if d == 3]
        finally
            gmsh.finalize()
        end
    end
    count_dimensions(tags) = [count(x->x[1] == d,tags) for d in 0:3]
    all_shapes = [6,5,4,1];solids = [2,3,3,1]
    for extension in ("step","brep")
        file = replace(joinpath(dirname(@__DIR__),"fixtures","brep_occ_free_shapes.$extension"),'\\'=>'/')
        plain = entities(()->gmsh.open(file))
        @test count_dimensions(plain[1]) == all_shapes && plain[3] ≈ [2pi]
        @test entities(()->gmsh.merge(file)) == plain
        for (statement,expected) in ("Merge \"$file\";"=>all_shapes,
                "SetFactory(\"OpenCASCADE\");v() = ShapeFromFile(\"$file\");"=>solids)
            mktempdir() do dir
                path = joinpath(dir,"a.geo");write(path,statement*"\n")
                @test count_dimensions(entities(()->gmsh.open(path))[1]) == expected
            end
        end
        import_file(options...) = ()->(occ.importShapes(file,options...);occ.synchronize())
        @test count_dimensions(entities(import_file())[1]) == solids
        @test entities(import_file(false))[1] == plain[1]
        # The scale changes no tag, and a solid keeps a positive volume.
        for scale in (3,-2)
            tags,boxes,volumes = entities(()->gmsh.open(file);scale)
            @test tags == plain[1] && volumes ≈ abs(scale)^3*plain[3]
            @test all(1:length(boxes)) do i
                box = scale*plain[2][i];scale < 0 && (box = box[[4,5,6,1,2,3]])
                isapprox(boxes[i],box;atol=1e-5)
            end
        end
    end
end

@testset "header of STEP files" begin
    fields = ["Description","ImplementationLevel","ModelName","TimeStamp","Author","Organization",
        "PreprocessorVersion","OriginatingSystem","Authorization","SchemaIdentifier"]
    header(path) = replace(first(split(read(path,String),"ENDSEC;")),r"\s*\n\s*"=>"")
    mktempdir() do dir
        file = joinpath(dir,"a.step")
        # As Gmsh writes these values, except for the order of the first two records.
        expected = "FILE_DESCRIPTION(('xDescription'),'xImplementationLevel');" *
            "FILE_NAME('xModelName','xTimeStamp',('it''s \\\\ Author'),('xOrganization'),'xPreprocessorVersion'," *
            "'xOriginatingSystem','xAuthorization');FILE_SCHEMA(('xSchemaIdentifier'));"
        value(field) = field=="Author" ? "it's \\ Author" : "x"*field
        session() do
            API.model.occ.add_box(0,0,0,1,1,1);API.model.occ.synchronize();API.write(file)
            @test occursin("('Tessella')",header(file)) && occursin("FILE_DESCRIPTION(('Tessella geometry'),'2;1')",header(file))
            foreach(field->API.option_string("Geometry.OCCSTEP"*field,value(field)),fields)
            API.write(file)
            @test endswith(header(file),expected)
        end
        text = "SetFactory(\"OpenCASCADE\");Box(1)={0,0,0,1,1,1};\n" *
            join("Geometry.OCCSTEP$field=\"$(value(field))\";\n" for field in fields) * "Save \"a.step\";\n"
        rm(file);write(joinpath(dir,"a.geo"),text);Tessella.execute_geo(joinpath(dir,"a.geo"))
        @test endswith(header(file),expected)
    end
end

@testset "labels and groups of unrolled scripts" begin
    text = """
        Point(1)={0,0,0,1};Point(2)={1,0,0,1};Point(3)={1,1,0,1};Point(4)={9,9,0,1};
        Line(1)={1,2};Line(2)={2,3};Line(3)={3,1};Line(4)={3,4};Curve Loop(1)={1,2,3};Plane Surface(1)={1};
        Physical Surface("a b",5)={1};Physical Curve(6)={2};Transfinite Curve{4}=5;
        """
    whole = ["cl__1 = 1;","Point(1) = {0, 0, 0, cl__1};","Point(2) = {1, 0, 0, cl__1};","Point(3) = {1, 1, 0, cl__1};",
        "Point(4) = {9, 9, 0, cl__1};","Line(1) = {1, 2};","Line(2) = {2, 3};","Line(3) = {3, 1};","Line(4) = {3, 4};",
        "Transfinite Curve {4} = 5 Using Progression 1;","Curve Loop(1) = {1, 2, 3};","Plane Surface(1) = {1};",
        "Physical Curve(6) = {2};","Physical Surface(\"a b\") = {1};"]
    lines(path) = filter(!isempty,readlines(path))
    script(text) do path
        output = joinpath(dirname(path),"b.geo_unrolled")
        for labels in (1,0), only in (0,1)
            expected = only==0 ? copy(whole) : whole[[1:4;6:8;11:14]]
            labels==0 && (expected[end]="Physical Surface(5) = {1};")
            session() do
                API.open(path);API.option("Print.GeoLabels",labels);API.option("Print.GeoOnlyPhysicals",only);API.write(output)
            end
            @test lines(output) == expected
            Tessella.CLI.main(["-0",path,"-setnumber","Print.GeoLabels",string(labels),"-setnumber","Print.GeoOnlyPhysicals",string(only),"-o",output])
            @test lines(output) == expected
            saved = joinpath(dirname(path),"c.geo")
            write(saved,text*"Print.GeoLabels=$labels;Print.GeoOnlyPhysicals=$only;\nSave \"b.geo_unrolled\";\n");rm(output)
            Tessella.execute_geo(saved)
            @test lines(output) == expected
        end
    end
end

# Without this check an option that nothing reads could be forgotten: it must
# have an entry in one of the lists of GmshOptionEffects.jl.
@testset "src reads every mesh and geometry option that is not listed" begin
    root = joinpath(pkgdir(Tessella),"src");quoted = Set{String}()
    for (dir,_,files) in walkdir(root), file in files
        endswith(file,".jl") || continue
        file in ("GeoOptionTables.jl","GmshOptionEffects.jl","CLI.jl","APIOptions.jl") && continue
        for line in eachline(joinpath(dir,file))
            startswith(lstrip(line),'#') && continue
            for word in eachmatch(r"[\":]([A-Z]\w*(?:\.\w+)?)\b",line)
                push!(quoted,word[1])
            end
        end
    end
    for family in ("Mesh","Geometry")
        names = union(keys(Tables._GEO_NUMBER_OPTION_TABLE[family]),keys(get(Tables._GEO_STRING_OPTION_TABLE,family,Dict())))
        listed = Set(Tables._SILENT_OPTIONS[family])
        forgotten = [name for name in names if !haskey(Tables._GEO_OPTION_ALIASES[family],name) &&
            !(name in quoted || "$family.$name" in quoted || name in listed || haskey(Tables._OPTIONS_WITHOUT_EFFECT,"$family.$name"))]
        @test isempty(forgotten)
        @test all(in(names),listed)
    end
    @test all(keys(Tables._OPTIONS_WITHOUT_EFFECT)) do name
        family,member = split(name,'.')
        any(table->haskey(get(table,family,Dict()),member),(Tables._GEO_NUMBER_OPTION_TABLE,Tables._GEO_STRING_OPTION_TABLE))
    end
end
end
