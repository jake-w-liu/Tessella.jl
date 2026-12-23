module APIPartitionViewRegressionsTest
# Partitions, files, discrete surfaces and views that once differed from Gmsh.
# The expected values are those of Gmsh 4.15.2 unless a comment says otherwise.
using Test, Tessella

const g=Tessella.gmsh

function session(f)
    g.initialize()
    g.option.setNumber("General.Terminal",0)
    try
        return f()
    finally
        g.finalize()
    end
end

elements(entity)=[Int.(tags) for tags in g.model.mesh.getElements(entity...)[2]]

@testset "a hexahedron with two tetrahedra on one face" begin
    # Each tetrahedron has half of the hexahedron's face, so it has three of
    # its nodes, and two quadrangle-faced elements would need four.
    function parts(count,topology)
        mesh=g.model.mesh
        g.model.addDiscreteEntity(3,1)
        mesh.addNodes(3,1,1:10,Float64[0,0,0, 1,0,0, 1,1,0, 0,1,0, 0,0,1,
            1,0,1, 1,1,1, 0,1,1, .6,.3,2, .3,.6,2])
        mesh.addElementsByType(1,4,[1,2],[5,6,7,9,5,7,8,10])
        mesh.addElementsByType(1,5,[3],1:8)
        g.option.setNumber("Mesh.PartitionCreateTopology",topology)
        mesh.partition(count)
        return [(tag,elements((3,tag))) for (_,tag) in g.model.getEntities(3)]
    end
    empty=Vector{Int}[]
    whole=[(1,empty),(2,[[1,2],[3]])]
    apart=[(1,empty),(2,[[1]]),(3,[[2]]),(4,[[3]])]
    @test session(()->parts(1,0))==whole
    # Gmsh does not come back from this one.
    @test session(()->parts(1,1))==whole
    @test session(()->parts(2,0))==[(1,empty),(2,[[1,2]]),(3,[[3]])]
    @test session(()->parts(2,1))==[(1,empty),(3,[[3]]),(4,[[1]]),(5,[[2]])]
    @test session(()->parts(3,0))==apart
    @test session(()->parts(3,1))==apart
end

# Two triangles, written by Gmsh. Groups 9, 11 and 21 have members of both
# signs. Curve 1 is in two groups, once reversed. Curve 2 was listed three
# times for group 13, with both signs. Group 9 was added last.
const REVERSED_MSH="""
\$MeshFormat
4.1 0 8
\$EndMeshFormat
\$PhysicalNames
2
1 11 "neg"
2 22 "a_b"
\$EndPhysicalNames
\$Entities
4 5 2 0
1 0 0 0 0
2 1 0 0 0
3 1 1 0 0
4 0 1 0 0
1 0 0 0 1 0 0 2 -11 12 2 1 -2
2 1 0 0 1 1 0 3 -12 -13 13 2 2 -3
3 0 0 0 1 1 0 0 2 3 -1
4 0 1 0 1 1 0 1 11 2 3 -4
5 0 0 0 0 1 0 0 2 4 -1
1 0 0 0 1 1 0 3 -21 -22 9 3 1 2 3
2 0 0 0 1 1 0 2 21 -9 3 -3 4 5
\$EndEntities
\$Nodes
4 4 1 4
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
\$EndNodes
\$Elements
5 5 1 5
1 1 1 1
1 1 2
1 2 1 1
2 2 3
1 4 1 1
3 3 4
2 1 2 1
4 1 2 3
2 2 2 1
5 1 3 4
\$EndElements
"""
const TWO_TRIANGLES="""
Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={1,1,0}; Point(4)={0,1,0};
Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,1}; Line(4)={3,4}; Line(5)={4,1};
Curve Loop(1)={1,2,3}; Curve Loop(2)={-3,4,5}; Plane Surface(1)={1}; Plane Surface(2)={2};
Transfinite Curve{:}=2;
"""

@testset "groups that hold an entity reversed" begin
    model=g.model
    nodes(entity)=[Int.(tags) for tags in model.mesh.getElements(entity...)[3]]
    members()=[(dim,tag,sort(Int.(model.getEntitiesForPhysicalGroup(dim,tag))))
        for (dim,tag) in model.getPhysicalGroups()]
    lists()=[(entity...,Int.(list)) for entity in model.getEntities()
        for list in (model.getPhysicalGroupsForEntity(entity...),) if !isempty(list)]
    # The lines of the curves and surfaces in a file.
    function lines(path)
        text=replace(read(path,String),"\r\n"=>"\n")
        return strip.(split(split(split(text,"\$Entities\n")[2],"\n\$End")[1],'\n'))[6:end]
    end
    held=[(1,11,[1,4]),(1,12,[1,2]),(1,13,[2]),(2,9,[1,2]),(2,21,[1,2]),(2,22,[1])]
    signed=[(1,1,[-11,12]),(1,2,[-12,-13,13]),(1,4,[11]),(2,1,[-21,-22,9]),(2,2,[21,-9])]
    # Curves without elements lose their box, as in Gmsh.
    written=["1 0 0 0 1 0 0 2 -11 12 2 1 -2","2 1 0 0 1 1 0 3 -12 -13 13 2 2 -3",
        "3 0 0 0 0 0 0 0 2 3 -1","4 0 1 0 1 1 0 1 11 2 3 -4","5 0 0 0 0 0 0 0 2 4 -1",
        "1 0 0 0 1 1 0 3 -21 -22 9 3 1 2 3","2 0 0 0 1 1 0 2 21 -9 3 -3 4 5"]
    generated=["1 0 0 0 1 0 0 2 -11 12 2 1 -2","2 1 0 0 1 1 0 3 -12 -13 13 2 2 -3",
        "3 0 0 0 1 1 0 0 2 3 -1","4 0 1 0 1 1 0 1 11 2 3 -4","5 0 0 0 0 1 0 0 2 4 -1",
        "1 0 0 0 1 1 0 2 -21 -22 3 1 2 3","2 0 0 0 1 1 0 1 21 3 -3 4 5"]
    mktempdir() do dir
        path(name)=replace(joinpath(dir,name),'\\'=>'/')
        write(path("gmsh.msh"),REVERSED_MSH)
        write(path("other.geo"),TWO_TRIANGLES*
            "Physical Curve(11)={1,-4}; Physical Surface(21)={1,-2};\n")
        write(path("same.geo"),TWO_TRIANGLES*"""
            Physical Curve("neg",11)={-1,4}; Physical Curve(12)={1,-2}; Physical Curve(13)={-2,2,-2};
            Physical Surface(21)={-1,2}; Physical Surface("a_b",22)={-1};
            """)
        session() do
            g.open(path("gmsh.msh"))
            @test members()==held
            @test lists()==signed
            @test nodes.([(1,1),(1,2),(1,4),(2,1),(2,2)])==[[[1,2]],[[2,3]],[[3,4]],[[1,2,3]],[[1,3,4]]]
            g.write(path("ascii.msh"))
            @test lines(path("ascii.msh"))==written
            view=g.view.add("v")
            g.view.addHomogeneousModelData(view,0,model.getCurrent(),"NodeData",[1],[1.0])
            g.view.write(view,path("view.msh"))
            @test lines(path("view.msh"))==written
            g.option.setNumber("Mesh.Binary",1)
            g.write(path("binary.msh"))
            g.option.setNumber("Mesh.Binary",0)
            # A partition entity has the list of its parent.
            model.mesh.partition(2)
            of(entity)=model.getPhysicalGroupsForEntity(entity...)
            children=[entity for entity in model.getEntities() if model.getParent(entity...)[1]==entity[1]]
            @test length(children)==5
            @test all(of(entity)==of(model.getParent(entity...)) for entity in children)
            g.write(path("parts.msh"))
            parts=lists()
            # Gmsh drops groups with an underscore in their name here.
            model.mesh.unpartition()
            @test lists()==[(1,1,[-11,12]),(1,2,[-12,-13,13]),(1,4,[11]),(2,1,[-21,9]),(2,2,[21,-9])]
            for (name,list) in (("binary.msh",signed),("parts.msh",parts))
                g.clear()
                g.open(path(name))
                @test lists()==list
            end
        end
        session() do
            g.open(path("other.geo"))
            g.merge(path("gmsh.msh"))
            @test members()==held
            @test lists()==[(1,1,[11,-11,12]),(1,2,[-12,-13,13]),(1,4,[-11,11]),
                (2,1,[21,-21,-22,9]),(2,2,[-21,21,-9])]
        end
        session() do
            g.open(path("other.geo"))
            g.option.setNumber("Geometry.MatchGeomAndMesh",1)
            g.merge(path("gmsh.msh"))
            @test members()==[(1,11,[1,4]),(2,9,[1,2]),(2,21,[1,2]),(2,22,[1])]
            @test lists()==[(1,1,[11]),(1,4,[-11]),(2,1,[-21,-22,9]),(2,2,[21,-9])]
        end
        session() do
            write(path("save.geo"),read(path("same.geo"),String)*"Mesh 2;\nSave \"$(path("saved.msh"))\";\n")
            g.open(path("save.geo"))
            @test lines(path("saved.msh"))==generated
        end
        Tessella.CLI.main([path("same.geo"),"-2","-o",path("cli.msh")])
        @test lines(path("cli.msh"))==generated
        mesh=Tessella.read_mixed_msh(path("gmsh.msh"))
        curve=mesh.entity_data.entities[(1,2)]
        @test curve.physical_tags==[12,13,13] && curve.signed_physical_tags==[-12,-13,13]
        Tessella.write_mixed_msh(path("mixed.msh"),mesh)
        @test lines(path("mixed.msh"))==lines(path("gmsh.msh"))
    end
end

@testset "createGeometry on surfaces that have no parametrization" begin
    closed="Surface 1: Invalid exterior boundary mesh for parametrization"
    corners=Float64[0,0,0, 1,0,0, 0,1,0, 0,0,1]
    tetrahedron=[1,3,2,1,2,4,2,3,4,3,1,4]
    function failure(f)
        try
            f()
        catch err
            err isa ArgumentError || rethrow()
            return err.msg
        end
        return ""
    end
    # The error of createGeometry for one surface. Its elements must stay.
    function refused(coords,type,nodes)
        session() do
            g.model.addDiscreteEntity(2,1)
            g.model.mesh.addNodes(2,1,1:length(coords)÷3,coords)
            g.model.mesh.addElementsByType(1,type,[],nodes)
            before=elements((2,1))
            message=failure(g.model.mesh.createGeometry)
            @test elements((2,1))==before
            return message
        end
    end
    @test occursin(closed,refused(corners,2,tetrahedron))
    @test occursin("one edge is incident to 3 triangles",
        refused(Float64[0,0,0, 1,0,0, 0,1,0, 0,-1,0, 0,0,1],2,[1,2,3,2,1,4,1,2,5]))
    @test occursin("Wrong topology of boundary mesh for parametrization",
        refused(Float64[0,0,0, 1,0,0, 0,1,0, -1,0,0, 0,-1,0],2,[1,2,3,1,4,5]))
    # Second-order triangles count with their corners.
    middle=Float64[0,.5,0, .5,.5,0, .5,0,0, .5,0,.5, 0,0,.5, 0,.5,.5]
    @test occursin(closed,refused([corners;middle],9,
        [1,3,2,5,6,7, 1,2,4,7,8,9, 2,3,4,6,10,8, 3,1,4,5,9,10]))
    # Gmsh gives surfaces of quadrangles no geometry and does not say so.
    # Here they have the parameters of their plane, unless they would overlap.
    @test refused(Float64[0,0,0, 1,0,0, 2,0,.5, 0,1,0, 1,1,.2, 2,1,0],3,[1,2,5,4,2,3,6,5])==""
    @test occursin("do not project one to one",refused(
        Float64[0,0,0, 1,0,0, 1,1,0, 0,1,0, 0,0,1, 1,0,1, 1,1,1, 0,1,1],3,
        [1,4,3,2,5,6,7,8,1,2,6,5,2,3,7,6,3,4,8,7,4,1,5,8]))
    # A closed surface next to a patch: the patch still gets its geometry.
    function two()
        g.model.addDiscreteEntity(2,1)
        g.model.mesh.addNodes(2,1,1:4,corners)
        g.model.mesh.addElementsByType(1,2,[],tetrahedron)
        g.model.addDiscreteEntity(2,2)
        g.model.mesh.addNodes(2,2,5:8,Float64[5,0,0, 6,0,0, 6,1,0, 5,1,0])
        g.model.mesh.addElementsByType(2,2,[],[5,6,7,5,7,8])
    end
    patch()=[round.(bound;digits=6) for bound in g.model.getParametrizationBounds(2,2)]
    session() do
        two()
        message=failure(g.model.mesh.createGeometry)
        @test occursin(closed,message) && !occursin("Surface 2",message)
        @test patch()==[[0,5],[1,6]]
    end
    mktempdir() do dir
        path(name)=replace(joinpath(dir,name),'\\'=>'/')
        session() do
            two()
            g.write(path("two.msh"))
        end
        write(path("two.geo"),"Merge \"two.msh\";\nCreateGeometry;\nPoint(77)={0,0,0};\n")
        session() do
            g.option.setNumber("General.AbortOnError",0)
            g.logger.start()
            g.open(path("two.geo"))
            @test any(line->occursin("Error",line) && occursin(closed,line),g.logger.get())
            g.logger.stop()
            @test patch()==[[0,5],[1,6]]
            @test (0,77) in g.model.getEntities(0)
        end
    end
end

@testset "scripts read the data options of their views" begin
    names=["Min","Max","MinVisible","MaxVisible","MinX","MinY","MinZ","MaxX","MaxY","MaxZ",
        "NbTimeStep","Time","TimeStep"]
    show(i)="Printf(\""*join(fill("%g",13)," ")*"\","*join(("View[$i].$name" for name in names),",")*");\n"
    steps="View \"a\" { TIME{0,.5,2}; SP(0,0,0){1,5,9}; SP(1,2,3){-2,7,4}; };\n"
    # What a script prints, and what `after` finds when it has run.
    function printed(text;before=()->nothing,after=nothing,read=g.open)
        session() do
            mktempdir() do dir
                before()
                write(joinpath(dir,"view.geo"),text)
                g.logger.start()
                read(joinpath(dir,"view.geo"))
                lines=[chopprefix(line,"Direct: ") for line in g.logger.get() if startswith(line,"Direct: ")]
                g.logger.stop()
                return after===nothing ? lines : (lines,after())
            end
        end
    end
    numbers(names...)=[g.view.option.getNumber(first(g.view.getTags()),name) for name in names]
    # The step and the time select each other, and the extrema follow.
    changes=[""=>"-2 9 -2 1 0 0 0 1 2 3 3 0 0",
        "View[0].TimeStep=1;"=>"-2 9 5 7 0 0 0 1 2 3 3 0.5 1",
        "View[0].TimeStep=5;"=>"-2 9 -2 1 0 0 0 1 2 3 3 0 0",
        "View[0].TimeStep=-1;"=>"-2 9 4 9 0 0 0 1 2 3 3 2 2",
        "View[0].Time=.6;"=>"-2 9 5 7 0 0 0 1 2 3 3 0.5 1",
        "View[0].Time=-3;"=>"-2 9 5 7 0 0 0 1 2 3 3 0.5 1",
        "View[0].TimeStep+=1;"=>"-2 9 4 9 0 0 0 1 2 3 3 2 2",
        "View[0].NbTimeStep=7;View[0].Min=3;View[0].MaxX=7;View[0].MinVisible=8;"=>
            "-2 9 4 9 0 0 0 1 2 3 3 2 2"]
    @test printed(steps*join(change*"\n"*show(0) for (change,_) in changes);
        after=()->numbers("TimeStep","Time","MinVisible","MaxVisible"))==(last.(changes),[2,2,4,9])
    # Two steps have time 0: setting it selects the first, though it is set.
    @test printed(replace(steps,"0,.5,2"=>"0,0,1")*
        "View[0].TimeStep=1;\n"*show(0)*"View[0].Time=0;\n"*show(0))==
        ["-2 9 5 7 0 0 0 1 2 3 3 0 1","-2 9 -2 1 0 0 0 1 2 3 3 0 0"]
    # Loops and conditions right after the view.
    @test printed(steps*"If(View[0].Max>3)\nPrintf(\"max\");\nEndIf\n")==["max"]
    @test printed(steps*"If(PostProcessing.NbViews==1)\nPrintf(\"one\");\nEndIf\n")==["one"]
    @test printed(steps*"If(StrCmp(View[0].Name,\"a\")==0)\nPrintf(\"a\");\nEndIf\n")==["a"]
    @test printed(steps*"For k In {1:View[0].NbTimeStep}\nPrintf(\"%g\",k);\nEndFor\n")==["1","2","3"]
    # Vectors count with their norm and tensors with their von Mises value.
    # `ForceNumComponents` and `TensorType` change what is visible.
    kinds=["View \"v\" { VP(0,0,0){3,4,0}; VP(1,0,0){0,1,-7}; };"=>"5 7.07107 5 7.07107 0 0 0 1 0 0 1 0 0",
        "View[0].ForceNumComponents=1;View[0].ComponentMap0=1;"=>"5 7.07107 1 4 0 0 0 1 0 0 1 0 0",
        "Delete View[0];View \"t\" { TP(0,0,0){1,0,0,0,2,0,0,0,3}; TP(0,0,2){0,4,0,1,0,0,0,0,0}; };"=>
            "1.73205 5.04975 1.73205 5.04975 0 0 0 0 0 2 1 0 0",
        "View[0].TensorType=2;"=>"1.73205 5.04975 2 3 0 0 0 0 0 2 1 0 0",
        "Delete View[0];View \"n\" { T3(5,6,7,0){\"hello\",\"there\"}; };"=>
            "1e+200 -1e+200 1e+200 -1e+200 5 6 7 5 6 7 2 0 0"]
    @test printed(join(change*"\n"*show(0) for (change,_) in kinds))==last.(kinds)
    # Views that share, lose or change their data keep their own step.
    @test printed(steps*"View[0].TimeStep=1;\nAlias View[0];\nView[1].TimeStep=2;\n"*join(show.(0:1)))==
        ["-2 9 5 7 0 0 0 1 2 3 3 0.5 1","-2 9 4 9 0 0 0 1 2 3 3 2 2"]
    @test printed("View \"b\" { SP(0,0,0){1}; };\n"*steps*
        "View[1].TimeStep=2;\nDelete View[0];\n"*show(0))==["-2 9 4 9 0 0 0 1 2 3 3 2 2"]
    @test printed("View \"t\" { ST(0,0,0,1,0,0,0,1,0){1,2,3}; };\n"*show(0)*
        "Plugin(Transform).Tx=5;\nPlugin(Transform).View=0;\nPlugin(Transform).Run;\n"*show(0))==
        ["1 3 1 3 0 0 0 1 1 0 1 0 0","1 3 1 3 5 0 0 6 1 0 1 0 0"]
    # A new name holds for every statement that follows.
    @test printed(steps*"View[0].Name=\"x\";\nPlugin(MathEval).View=0;\nPlugin(MathEval).Run;\n"*
        "Printf(StrCat(View[0].Name,\"|\",View[1].Name));\n";
        after=()->[g.view.option.getString(tag,"Name") for tag in g.view.getTags()])==
        (["x|x_MathEval"],["x","x_MathEval"])
    @test printed(replace(steps,"\"a\""=>"\"b\"")*steps*
        "View[0].Name=\"x\";\nView[1].Name=\"x\";\nCombine ElementsByViewName;\n"*
        "Printf(\"%g\",PostProcessing.NbViews);\nPrintf(View[0].Name);\n")==["1","x_Combine"]
    # Options belong to their view. An alias with options, a merged view and
    # `CopyOptions` copy them, a new view starts with those set without a view.
    list(name,count)="Printf(\""*join(fill("%g",count)," ")*"\","*
        join(("View[$i].$name" for i in 0:count-1),",")*");\n"
    types(count)=list("IntervalsType",count)
    a="View \"a\" { SP(0,0,0){1}; };\n"
    @test printed("View.IntervalsType=3;\n"*a*"View[0].IntervalsType=1;\n"*a*a*types(3)*
        "Delete View[0];\n"*types(2)*"Alias View[0];\n"*types(3)*
        "View[0].IntervalsType=4;\nAliasWithOptions View[0];\n"*types(4)*
        "CopyOptions View[0,1];\nView[0].IntervalsType=1;\n"*types(4)*
        "Delete View[0];\n"^4*a*types(1)*"Delete Options;\n"*types(1)*a*types(2))==
        ["1 3 3","3 3","3 3 3","4 3 3 4","1 4 3 4","3","2","2 2"]
    @test printed(steps*"View[0].TimeStep=2;\nView[0].Visible=0;\nView[0].Format=\"f\";\n"*
        "View[0].Color.Text3D={1,2,3};\nAliasWithOptions View[0];\n"*a*"CopyOptions View[1,2];\n"*
        list("TimeStep",3)*list("Visible",3)*list("MinVisible",3)*
        "Printf(StrCat(View[1].Format,View[2].Format));\n";
        after=()->[g.view.option.getColor(tag,"Text3D") for tag in g.view.getTags()])==
        (["2 2 2","0 0 0","4 4 1","ff"],fill((1,2,3,255),3))
    @test printed(a*a*"View[0].IntervalsType=3;\nView[1].IntervalsType=1;\n"*
        "Plugin(MathEval).View=0;\nPlugin(MathEval).Run;\n"*types(3)*
        "View[0].Visible=0;\nCombine ElementsFromVisibleViews;\n"*types(2))==["3 1 2","3 1"]
    @test printed(a*"View \"e\" { };\nView[1].IntervalsType=3;\n"*a*
        "View[2].IntervalsType=1;\nDelete Empty Views;\n"*types(2))==["2 1"]
    # A view that does not exist has no options.
    @test printed(steps*"Printf(\"%g %g\",View[4].IntervalsType,View[4].Max);\nView[4].Visible=0;\n"*
        "Printf(StrCat(\"name \",View[4].Name));\n")==["0 0","name "]
    @test printed("Printf(\"%g %g %g\",View.IntervalsType,View[3].NbTimeStep,View.Time);\n"*
        "View[3].TimeStep=1;\n"*steps*list("TimeStep",1)*list("MinVisible",1))==["2 1 0","1","5"]
    # A merged script reads and changes the views of the session.
    function view()
        tag=g.view.add("s")
        g.view.addListData(tag,"SP",2,[0,0,0,1,5,9,1,2,3,-2,7,4])
        g.view.option.setNumber(tag,"TimeStep",1)
        g.view.option.setNumber(tag,"IntervalsType",3)
    end
    @test printed("Printf(\"%g %g\",View[0].IntervalsType,PostProcessing.NbViews);\n"*show(0)*
        "View[0].TimeStep=2;\nView[0].Name=\"r\";\n";before=view,read=g.merge,
        after=()->[numbers("TimeStep","Time","MinVisible","MaxVisible","IntervalsType");
            g.view.option.getString(first(g.view.getTags()),"Name")])==
        (["3 1","-2 9 5 7 0 0 0 1 2 3 3 1 1"],[2,2,4,9,3,"r"])
    # `Save` lists the options that are not at their defaults.
    mktempdir() do dir
        saved(text)=session() do
            write(joinpath(dir,"view.geo"),text*"Save \"view.opt\";\n")
            g.open(joinpath(dir,"view.geo"))
            sort([replace(line,joinpath(dir,"view.geo")=>"view.geo") for line in readlines(joinpath(dir,"view.opt"))
                if startswith(line,"View[")])
        end
        file="FileName = \"view.geo\""
        @test saved(steps*"View[0].TimeStep=1;\nView[0].IntervalsType=3;\nView[0].Name=\"x\";\n")==
            ["View[0]."*line*";" for line in (file,"IntervalsType = 3","Max = 9","MaxVisible = 7","MaxX = 1",
                "MaxY = 2","MaxZ = 3","Min = -2","MinVisible = 5","Name = \"x\"","NbTimeStep = 3",
                "Time = 0.5","TimeStep = 1")]
        @test saved("View \"b\" { ST(0,0,0,1,0,0,0,1,5){1,2,3}; };\n")==
            ["View[0]."*line*";" for line in (file,"Max = 3","MaxVisible = 3","MaxX = 1","MaxY = 1","MaxZ = 5",
                "Min = 1","MinVisible = 1","Name = \"b\"","Time = 0")]
    end
end

@testset "partition entities stay in group 0" begin
    # Curve 2 and Surface 2 are in group 0 alone, so only it saves their elements.
    groups(entity)=Int.(g.model.getPhysicalGroupsForEntity(entity...))
    held=[(dim,tag) for dim in 0:3 for tag in ((1,2),(1,2),(1,2),(1,))[dim+1]]
    mktempdir() do dir
        file=joinpath(dir,"zero.msh")
        # The number of elements in the file.
        function written()
            lines=readlines(file)
            return parse(Int,split(lines[findfirst(==("\$Elements"),lines)+1])[2])
        end
        for parts in (1,3)
            session() do
                g.model.occ.addBox(0,0,0,1,1,1)
                g.model.occ.synchronize()
                for dim in 0:3
                    g.model.addPhysicalGroup(dim,[tag for (d,tag) in held if d==dim],0)
                    g.model.addPhysicalGroup(dim,[1],dim+3)
                end
                g.option.setNumber("Mesh.MeshSizeMax",.5)
                g.model.mesh.generate(3)
                g.write(file)
                whole=written()
                before=[groups(entity) for entity in held]
                g.model.mesh.partition(parts)
                for (dim,tag) in g.model.getEntities()
                    parent=g.model.getParent(dim,tag)
                    parent[1]==dim && @test groups((dim,tag))==groups(parent)
                end
                g.write(file)
                @test written()==whole
                g.model.mesh.unpartition()
                @test [groups(entity) for entity in held]==before
                @test [Int.(g.model.getEntitiesForPhysicalGroup(dim,0)) for dim in 0:3]==[[1,2],[1,2],[1,2],[1]]
            end
        end
    end
end

@testset "the interface of a partition on a model Surface" begin
    # Two cells and the cell between them, which is on a model Curve or
    # Surface. The interface of the parts has a copy of that cell.
    model=g.model;mesh=model.mesh
    function build(dim)
        foreach(model.addDiscreteEntity,(dim-1,dim,dim),(1,1,2),(Int[],[1],[1]))
        nodes=Float64[0,0,0, 1,0,0, 0,1,0, 0,0,1, 1,1,1]
        dim==2 && (nodes=Float64[0,0,0, 1,0,0, 0,1,0, 1,1,0])
        mesh.addNodes(dim,1,1:dim+2,nodes)
        between=2:dim+1
        for (element,(entity,type,corners)) in enumerate(dim==2 ?
                ((1,1,between),(1,2,1:3),(2,2,[2,4,3])) : ((1,2,between),(1,4,1:4),(2,4,2:5)))
            mesh.addElementsByType(entity,type,[element],corners)
        end
        mesh.partition(2,[1,2,3],[1,1,2])
    end
    # Entity, partitions, elements and nodes.
    state()=[(entity,Int.(model.getPartitions(entity...)),elements(entity),
              [Int.(nodes) for nodes in mesh.getElements(entity...)[3]])
             for entity in model.getEntities() if !isempty(model.getPartitions(entity...))]
    expected=(
        [((0,2),[1,2],[[5]],[[3]]),((0,3),[1,2],[[6]],[[2]]),((1,2),[1],[[1]],[[2,3]]),
         ((1,3),[1,2],[[4]],[[2,3]]),((2,3),[1],[[2]],[[1,2,3]]),((2,4),[2],[[3]],[[2,4,3]])],
        [((1,1),[1,2],[[5,6,7]],[[4,2,3,4,2,3]]),((2,2),[1],[[1]],[[2,3,4]]),
         ((2,3),[1,2],[[4]],[[4,2,3]]),((3,3),[1],[[2]],[[1,2,3,4]]),((3,4),[2],[[3]],[[2,3,4,5]])])
    mktempdir() do dir
        file=joinpath(dir,"parts.msh")
        for dim in 2:3, binary in 0:1
            session() do
                build(dim)
                @test state()==expected[dim-1]
                g.option.setNumber("Mesh.Binary",binary)
                g.write(file)
                g.clear();g.open(file)
                @test state()==expected[dim-1]
            end
        end
        # Two equal cells of model entities are still an error.
        session() do
            build(2);g.write(file)
            write(file,replace(read(file,String),r"^1 3 1 1$"m=>"1 2 1 1"))
            report=Tessella.validate(Tessella.Elements.read_mixed_msh(file))
            @test !report.ok && any(contains("duplicate type 1 cell"),report.messages)
        end
    end
end

@testset "a discrete Point without a node keeps its place" begin
    model=g.model
    corners=[[0,0,0],[1,0,0],[1,1,0],[0,1,0]]
    places()=[model.getValue(0,tag,Float64[]) for (_,tag) in model.getEntities(0)]
    mktempdir() do dir
        file=joinpath(dir,"points.msh")
        # The places of the Points in `\$Entities`.
        function written()
            g.write(file)
            lines=readlines(file)
            first=findfirst(==("\$Entities"),lines)+1
            return [parse.(Float64,split(line)[2:4]) for line in lines[first .+ (1:parse(Int,split(lines[first])[1]))]]
        end
        session() do
            g.option.setNumber("Mesh.SaveAll",1)
            write(file,REVERSED_MSH)
            g.open(file)
            # The nodes of the Points go to the entities of the partition.
            model.mesh.partition(2)
            @test places()[1:4]==corners && written()==corners
            g.clear()
            g.open(file)
            @test places()[1:4]==corners && written()==corners
            @test [collect(model.getBoundingBox(0,tag)) for tag in 1:4]==[[p;p] for p in corners]
            @test (0,2) in model.getEntitiesInBoundingBox(.9,-.1,-.1,1.1,.1,.1,0)
            model.mesh.unpartition()
            model.mesh.clear()
            @test places()==corners && written()==corners
            model.setCoordinates(3,7,8,9)
            @test places()[3]==[7,8,9]
            # The Points move with their nodes. Gmsh 4.15.2 writes the old places.
            write(file,REVERSED_MSH)
            g.clear()
            g.open(file)
            model.mesh.affineTransform([1,0,0,5, 0,1,0,0, 0,0,1,0])
            model.mesh.partition(2)
            @test written()==[p+[5,0,0] for p in corners]
        end
        session() do
            model.addDiscreteEntity(0,1)
            @test places()==[[0,0,0]]
            model.setCoordinates(1,1,2,3)
            @test places()==[[1,2,3]] && written()==[[1,2,3]]
            model.mesh.generate(1)
            @test model.mesh.getNodes()[2]==[1,2,3]
        end
    end
end

@testset "Plugin(Crack) of a surface" begin
    # Four triangles around node 5, between the nodes 6 and 7. The tetrahedra at
    # node 7 get another node 5, and with an open rim another node 2.
    model=g.model;mesh=model.mesh
    crack=[1,2,5, 2,3,5, 3,4,5, 4,1,5]
    for (rim,last_node,copy) in ((0,8,[1,2,8, 2,3,8, 3,4,8, 4,1,8]),(2,9,[1,8,9, 8,3,9, 3,4,9, 4,1,9]))
        session() do
            foreach(model.addDiscreteEntity,(1,2,3),(1,1,1),(Int[],[1],[1]))
            mesh.addNodes(3,1,1:7,[0,0,0, 1,0,0, 1,1,0, 0,1,0, .5,.5,0, .5,.5,-1, .5,.5,1])
            mesh.addElementsByType(1,1,[1,2],[1,2, 2,3])
            mesh.addElementsByType(1,2,3:6,crack)
            mesh.addElementsByType(1,4,7:14,[1,2,5,7, 2,3,5,7, 3,4,5,7, 4,1,5,7, 2,1,5,6, 3,2,5,6, 4,3,5,6, 1,4,5,6])
            model.addPhysicalGroup(1,[1],2);model.addPhysicalGroup(2,[1],1)
            for (name,value) in (("Dimension",2),("PhysicalGroup",1),("OpenBoundaryPhysicalGroup",rim))
                g.plugin.setNumber("Crack",name,value)
            end
            g.plugin.run("Crack")
            @test sort(mesh.getNodes()[1])==1:last_node
            @test mesh.getElements(2,1)[3]==[crack] && mesh.getElements(2,2)[3]==[copy]
            upper=[node for k in 1:3:10 for node in (copy[k:k+2]...,7)]
            @test mesh.getElements(3,1)[3]==[[upper;2;1;5;6;3;2;5;6;4;3;5;6;1;4;5;6]]
            @test model.getEntitiesForPhysicalGroup(2,1)==[1,2]
        end
    end
end

@testset "MSH 2.2 files have the parts and the reversed groups" begin
    model=g.model;option=g.option.setNumber
    # Six Points, seven Curves and two Surfaces with two triangles each.
    squares="""
    Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={2,0,0};Point(4)={2,1,0};Point(5)={1,1,0};Point(6)={0,1,0};
    Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,5};Line(5)={5,6};Line(6)={6,1};Line(7)={2,5};
    Curve Loop(1)={1,7,5,6};Plane Surface(1)={1};Curve Loop(2)={2,3,4,-7};Plane Surface(2)={2};
    Transfinite Curve{:}=2;Transfinite Surface{:};
    """
    groups="Physical Curve(6)={-1,2,-3};Physical Surface(4)={1,-2};Physical Surface(3)={1};\n"
    function section(file,name)
        lines=readlines(file)
        return lines[findfirst(==("\$"*name),lines)+1:findfirst(==("\$End"*name),lines)-1]
    end
    records(file,name="Elements")=section(file,name)[2:end]
    # The parts that Gmsh gives the elements, by dimension and entity.
    parts=[1,2,3,3,3,1, 1,3,3,3,2,1,2, 1,2,3,3]
    function divide(ghosts)
        option("Mesh.PartitionCreateGhostCells",ghosts)
        tags=[tag for dim in 0:2 for tag in only(model.mesh.getElements(dim)[2])]
        model.mesh.partition(3,tags,parts)
    end
    # Number, type, tag count, group, entity, partition count, partition,
    # minus the partitions of the ghosts, nodes.
    grouped=["1 1 4 6 1 1 1 2 1","2 1 4 6 2 1 3 2 3","3 1 4 6 3 1 3 4 3",
        "4 2 6 3 1 3 1 -2 -3 1 2 6","5 2 6 4 1 3 1 -2 -3 1 2 6",
        "6 2 6 3 1 3 2 -1 -3 6 2 5","7 2 6 4 1 3 2 -1 -3 6 2 5",
        "8 2 6 4 2 3 3 -1 -2 2 5 3","9 2 5 4 2 2 3 -2 5 4 3"]
    # The same records without ghosts (4 tags) or without partitions (2).
    function with_tags(record,count)
        fields=split(record);nodes=fields[4+parse(Int,fields[3]):end]
        return join([fields[1:2];count;fields[4:5];count==4 ? [1,fields[7]] : [];nodes]," ")
    end
    mktempdir() do dir
        script=joinpath(dir,"squares.geo");file=joinpath(dir,"a.msh")
        part(k)=joinpath(dir,"a_$k.msh")
        function build(lines)
            write(script,squares*lines)
            g.clear();g.open(script);model.mesh.generate(2)
        end
        function partitioned()
            g.logger.start();g.write(file)
            @test any(contains("MSH 2.2 has no partition entities"),g.logger.get())
            g.logger.stop()
        end
        session() do
            option("Mesh.MshFileVersion",2.2)
            build(groups);g.write(file)
            @test records(file)==with_tags.(grouped,2)
            option("Mesh.SaveAll",1);g.write(file);option("Mesh.SaveAll",0)
            @test records(file)[[7,14,16]]==["7 1 2 0 1 1 2","14 2 2 0 1 1 2 6","16 2 2 0 2 2 3 5"]
            option("Mesh.SaveTopology",1);g.write(file);option("Mesh.SaveTopology",0)
            @test section(file,"Entities")==["6 7 2 0";["$tag 0 " for tag in 1:6];
                "1 2 1 2 1 -6 ";"2 2 2 3 1 6 ";"3 2 3 4 1 -6 ";"4 2 4 5 0 ";"5 2 5 6 0 ";
                "6 2 6 1 0 ";"7 2 2 5 0 ";"1 4 1 7 5 6 2 3 4 ";"2 4 2 3 4 -7 1 -4 "]
            divide(0);partitioned()
            @test records(file)==with_tags.(grouped,4)
            build(groups);divide(1);option("Mesh.SaveTopology",1);partitioned()
            option("Mesh.SaveTopology",0)
            @test records(file)==grouped
            # The parts and the ghost entities are entities of the model.
            @test section(file,"Entities")[[1,38,39,40]]==["15 16 8 0","6 0 0 ","7 0 0 ","8 0 0 "]
            # One file for each part, and one numbering for all of them.
            option("Mesh.PartitionSplitMeshFiles",1);rm(file);partitioned()
            @test !isfile(file)
            count=0
            for (k,nodes,rows) in ((1,[1,2,6],[1,4,5]),(2,[2,5,6],[6,7]),(3,[2,3,4,5],[2,3,8,9]))
                @test [parse(Int,split(row)[1]) for row in records(part(k),"Nodes")]==nodes
                @test records(part(k))==[join([count+i;split(grouped[row])[2:end]]," ")
                                         for (i,row) in enumerate(rows)]
                count+=length(rows)
            end
            option("Mesh.PartitionSplitMeshFiles",0)
            # Without groups the file has all elements. Opened again, in ASCII
            # or binary form, the mesh has its parts and ghosts.
            for binary in (0,1)
                build("");divide(1)
                option("Mesh.Binary",binary);partitioned()
                rows=binary==0 ? records(file) : String[]
                @test binary==1 || length(rows)==17 && rows[[2,13,14,17]]==["2 15 4 0 2 1 2 2",
                    "13 1 4 0 7 1 2 2 5","14 2 6 0 1 3 1 -2 -3 1 2 6","17 2 5 0 2 2 3 -2 5 3 4"]
                g.clear();g.open(file)
                @test [(Int.(model.getPartitions(entity...)),only(elements(entity)))
                       for entity in model.getEntities(2) if entity[2]>2]==
                    [([1],[14]),([2],[15]),([3],[16,17]),([1],[15,16]),([2],[14,16,17]),([3],[14,15])]
            end
        end
        # Kept numbers, and 0 for the parameters that the mesh does not have.
        session() do
            for (dim,tag,nodes,places,type,element,corners) in (
                    (2,5,[10,20,30],[0,0,0,1,0,0,0,1,0],2,7,[10,20,30]),
                    (1,3,[40],[2,0,0],1,9,[20,40]),(0,2,[4],[3,0,0],15,1,[4]))
                model.addDiscreteEntity(dim,tag)
                model.mesh.addNodes(dim,tag,nodes,Float64.(places))
                model.mesh.addElementsByType(tag,type,[element],corners)
            end
            foreach(name->option("Mesh."*name,1),("PreserveNumberingMsh2","SaveParametric"))
            option("Mesh.MshFileVersion",2.2);g.write(file)
            @test section(file,"ParametricNodes")==["5","4 3 0 0 0 2","10 0 0 0 2 5 0 0",
                "20 1 0 0 2 5 0 0","30 0 1 0 2 5 0 0","40 2 0 0 1 3 0"]
            @test records(file)==["1 15 2 0 2 4","9 1 2 0 3 20 40","7 2 2 0 5 10 20 30"]
        end
    end
end

@testset "view files of format 2.2 keep the numbers" begin
    session() do
        g.model.add("m");g.model.addDiscreteEntity(2,3)
        g.model.mesh.addNodes(2,3,[11,15,12],[0,0,0,0,1,0,1,0,0]);g.model.mesh.addElementsByType(3,2,[70],[11,12,15])
        nodal=g.view.add("n");g.view.addHomogeneousModelData(nodal,0,"m","NodeData",[11,12,15],[1,2,3])
        cells=g.view.add("e");g.view.addHomogeneousModelData(cells,0,"m","ElementData",[70],[5])
        g.option.setNumber("Mesh.MshFileVersion",2.2);g.option.setNumber("PostProcessing.SaveInterpolationMatrices",0)
        mktempdir() do dir
            file=joinpath(dir,"a.msh")
            # Gmsh numbers the rows of ElementData anew, so that they miss their elements.
            for (keep,nodes,element,rows) in ((0,["1 0 0 0","2 0 1 0","3 1 0 0"],"1 2 2 0 3 1 3 2",["1 1","2 3","3 2"]),
                                              (1,["11 0 0 0","12 1 0 0","15 0 1 0"],"70 2 2 0 3 11 12 15",["11 1","12 2","15 3"]))
                g.option.setNumber("Mesh.PreserveNumberingMsh2",keep)
                g.view.write(nodal,file);lines=readlines(file)
                @test nodes==lines[findfirst(==("\$Nodes"),lines).+(2:4)] && element in lines
                @test sort(rows)==sort(lines[end-3:end-1])
                g.view.write(cells,file)
                @test "$(keep==1 ? 70 : 1) 5" in readlines(file)
                g.option.setNumber("PostProcessing.Binary",1);g.view.write(nodal,file)
                g.option.setNumber("PostProcessing.Binary",0);g.model.add("read $keep");g.open(file)
                @test sort(g.model.mesh.getNodes()[1])==(keep==1 ? [11,12,15] : 1:3)
                g.model.setCurrent("m")
            end
        end
    end
end

# The same calls give these names and files in Gmsh 4.15.2.
@testset "a view and its aliases have the name and the file of their data" begin
    session() do
        mktempdir() do dir
            file(name)=joinpath(dir,name);option=g.view.option
            names()=[(option.getString(tag,"Name"),option.getString(tag,"FileName")) for tag in g.view.getTags()]
            view=g.view.add("a");alias=g.view.addAlias(view)
            g.view.addListData(view,"ST",1,[0,1,0,0,0,1,0,0,0,1,2,3])
            option.setString(alias,"Name","in");option.setString(view,"FileName","x")
            @test names()==[("in",""),("in","")]
            g.view.write(view,file("in.pos"));g.view.remove(view);option.setString(alias,"Name","b")
            @test names()==[("b","")]
            write(file("view.geo"),"""
                View "s" { ST(0,0,0,1,0,0,0,1,0){1,2,3}; };
                Merge "in.pos";
                Alias View[2];
                View[3].Name="t";
                Plugin(Isosurface).Value=2;
                Plugin(Isosurface).View=1;
                Plugin(Isosurface).Run;
                View[1].FileName="x";
                Printf(StrCat(View[2].Name,"|",View[1].FileName));
                """)
            g.logger.start();g.open(file("view.geo"))
            @test "Direct: t|"*file("view.geo") in g.logger.get()
            g.logger.stop()
            @test names()==[("b",""),("s",file("view.geo")),("t",file("in.pos")),("t",file("in.pos")),
                ("s_Levelset_0",file("view.geo_Levelset_0.pos"))]
            # Data of another kind replace the file name.
            g.clear();g.model.addDiscreteEntity(0,1);g.model.mesh.addNodes(0,1,[1],[0,0,0])
            g.model.mesh.addElementsByType(1,15,[1],[1]);view=g.view.add("m")
            add(step,kind)=g.view.addHomogeneousModelData(view,step,g.model.getCurrent(),kind,[1],[2.0])
            add(0,"NodeData");option.setString(view,"Name","n");add(1,"NodeData")
            @test names()==[("n","m.msh")]
            g.view.addListData(view,"SP",1,[0,0,0,1]);option.setString(view,"Name","o")
            @test names()==[("o","n.pos")]
            add(0,"ElementData");option.setString(view,"Name","p");add(0,"NodeData")
            @test names()==[("p","p.msh")]
        end
    end
end

end
