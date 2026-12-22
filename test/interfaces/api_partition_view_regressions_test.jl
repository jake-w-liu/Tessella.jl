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

end
