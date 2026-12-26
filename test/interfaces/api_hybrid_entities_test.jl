module APIHybridEntitiesTest
using Test
using Tessella: gmsh

# Built-in entities on discrete ones, as in Gmsh's tutorial x2. Counts, orientations and
# volumes are those of Gmsh 4.15.2.
const CORNERS=[(0.0,0.0,0.1),(1.0,0.0,0.2),(1.0,1.0,0.1),(0.0,1.0,0.2)]

# A discrete square of four triangles with its Curves and Points.
function square!(;geometry=false)
    model=gmsh.model
    for (i,corner) in enumerate(CORNERS)
        model.addDiscreteEntity(0,i)
        model.setCoordinates(i,corner...)
    end
    foreach(i->model.addDiscreteEntity(1,i,[i,mod1(i+1,4)]),1:4)
    model.addDiscreteEntity(2,1,[1,2,3,4])
    model.mesh.addNodes(2,1,1:5,[reduce(vcat,collect.(CORNERS));0.5;0.5;0.15])
    for i in 1:4
        model.mesh.addElementsByType(i,15,[],[i])
        model.mesh.addElementsByType(i,1,[],[i,mod1(i+1,4)])
    end
    model.mesh.addElementsByType(1,2,[],[1,2,5,2,3,5,3,4,5,4,1,5])
    model.mesh.reclassifyNodes()
    geometry && model.mesh.createGeometry()
    return nothing
end

# The volume between the square and z=-1.
function volume!()
    geo=gmsh.model.geo
    low=[geo.addPoint(x,y,-1) for (x,y,_) in CORNERS]
    sides=[geo.addLine(low[i],low[mod1(i+1,4)]) for i in 1:4]
    up=[geo.addLine(low[i],i) for i in 1:4]
    floor=geo.addPlaneSurface([geo.addCurveLoop(sides)])
    walls=[geo.addPlaneSurface([geo.addCurveLoop([sides[i],up[mod1(i+1,4)],-i,-up[i]])]) for i in 1:4]
    body=geo.addVolume([geo.addSurfaceLoop([floor;walls;1])])
    geo.synchronize()
    return (;low,sides,up,floor,walls,body)
end
measure(dim,tag=-1)=sum(sum(gmsh.model.mesh.getElementQualities(tags,"volume"))
    for tags in gmsh.model.mesh.getElements(dim,tag)[2])
counts()=[length(gmsh.model.getEntities(dim)) for dim in 0:3]

@testset "a volume on a discrete surface" begin
    for geometry in (true,false)
        gmsh.initialize()
        try
            gmsh.model.add("square")
            square!(;geometry)
            made=volume!()
            @test made.low == 5:8 && made.sides == 5:8 && made.up == 9:12
            @test (made.floor,made.walls,made.body) == (2,3:6,1)
            @test counts() == [8,12,6,1]
            @test gmsh.model.getBoundary([(2,3)],false,true) == [(1,5),(1,10),(1,-1),(1,-9)]
            @test sort(gmsh.model.getBoundary([(3,1)],false,false)) == [(2,i) for i in 1:6]
            gmsh.option.setNumber("Mesh.MeshSizeMax",0.4)
            gmsh.model.mesh.generate(3)
            @test measure(3) ≈ 1.15 atol=1e-3
            # The volume, its walls and the square have the same nodes on their edges.
            for curve in 1:4
                ends=gmsh.model.mesh.getNodes(1,curve,true)[1]
                for face in (1,made.walls[curve])
                    @test issubset(ends,gmsh.model.mesh.getNodes(2,face,true)[1])
                end
            end
        finally
            gmsh.finalize()
        end
    end
end

@testset "a face in a closed discrete curve without points" begin
    gmsh.initialize()
    try
        gmsh.model.add("ring")
        count=50
        places=[f(2π*i/count) for i in 1:count for f in (cos,sin,zero)]
        gmsh.model.addDiscreteEntity(1,100)
        gmsh.model.mesh.addNodes(1,100,1:count,places)
        gmsh.model.mesh.addElementsByType(100,1,[],[k for i in 1:count for k in (i,mod1(i+1,count))])
        @test gmsh.model.geo.addCurveLoop([100],101) == 101
        @test gmsh.model.geo.addPlaneSurface([101],102) == 102
        gmsh.model.geo.synchronize()
        gmsh.model.mesh.generate(2)
        @test counts() == [0,1,1,0]
        @test measure(2) ≈ count/2*sin(2π/count)
        @test length(gmsh.model.mesh.getNodes(1,100)[1]) == count
        tags=gmsh.model.mesh.getElements(2,102)[2][1]
        @test minimum(gmsh.model.mesh.getElementQualities(tags,"gamma")) > 0.7
    finally
        gmsh.finalize()
    end
end

@testset "a script on a mesh file" begin
    mktempdir() do folder
        gmsh.initialize()
        try
            gmsh.model.add("square")
            square!()
            gmsh.write(joinpath(folder,"square.msh"))
            for prefix in ("","CreateGeometry;\n")
                write(joinpath(folder,"body.geo"),"Merge \"square.msh\";\n$prefix"*"""
                    Point(5) = {0,0,-1}; Point(6) = {1,0,-1}; Point(7) = {1,1,-1}; Point(8) = {0,1,-1};
                    Line(5) = {5,6}; Line(6) = {6,7}; Line(7) = {7,8}; Line(8) = {8,5};
                    Line(9) = {5,1}; Line(10) = {6,2}; Line(11) = {7,3}; Line(12) = {8,4};
                    Curve Loop(1) = {5,6,7,8}; Plane Surface(2) = {1};
                    Curve Loop(2) = {5,10,-1,-9}; Plane Surface(3) = {2};
                    Curve Loop(3) = {6,11,-2,-10}; Plane Surface(4) = {3};
                    Curve Loop(4) = {7,12,-3,-11}; Plane Surface(5) = {4};
                    Curve Loop(5) = {8,9,-4,-12}; Plane Surface(6) = {5};
                    Surface Loop(1) = {1,2,3,4,5,6}; Volume(1) = {1};
                    Mesh.MeshSizeMax = 0.4;
                    """)
                gmsh.open(joinpath(folder,"body.geo"))
                @test counts() == [8,12,6,1]
                gmsh.model.mesh.generate(3)
                @test measure(3) ≈ 1.15 atol=1e-3
            end
        finally
            gmsh.finalize()
        end
    end
end

end
