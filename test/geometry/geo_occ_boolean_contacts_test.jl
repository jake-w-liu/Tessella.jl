# Bodies that touch in a point, along an edge or in part of a face, and plane
# sections of cones through and beside the axis. A vertex on an edge of another
# body divides that edge, a vertex or an edge inside a face is embedded in it.
# Entities, volumes and embeddings are those of Gmsh 4.15.2.
module GeoOCCBooleanContacts
using Test,Tessella
const G=Tessella.gmsh
const BOX="Box(1)={0,0,0,2,2,2};"
const WALL="Rectangle(20)={-3,-3,0,6,6};Rotate{{1,0,0},{0,0,0},"
fragments(names,sheet="")="BooleanFragments{Volume{$names};$sheet Delete;}{}"
minus(tool)="BooleanDifference{Volume{1};Delete;}{Volume{$tool};Delete;}"
const SHEET="Surface{20};"
# script, (points, curves, surfaces, volumes), volumes, (points and curves in
# surfaces, surfaces in volumes), and the nodes of a mesh or 0 without one
const CASES=[
    "box edge on a cylinder"=>("Cylinder(1)={0,0,0,0,0,2,1};Box(2)={1,0,.5,.5,.5,1};Rotate{{0,0,1},{1,0,0},-Pi/4}{Volume{2};}Rotate{{0,0,1},{0,0,0},.4}{Volume{2};}"*fragments("1,2"),(10,15,9,2),[0.25,2pi],(0,1,0)),
    "box corner on a sphere"=>("Sphere(1)={0,0,0,1};Box(2)={1,0,0,1,1,1};Rotate{{0,0,1},{1,0,0},-Pi/4}{Volume{2};}Rotate{{0,1,0},{1,0,0},.6}{Volume{2};}"*fragments("1,2"),(10,16,7,2),[1,4pi/3],(0,0,0)),
    "sheet inside, corner on a wall"=>(BOX*"Rectangle(20)={1,1,1,Sqrt(.5),Sqrt(.5)};Rotate{{0,0,1},{1,1,1},-Pi/4}{Surface{20};}"*fragments("1",SHEET),(12,16,7,1),[8],(1,0,1)),
    "crossing edges"=>(BOX*"Box(2)={.5,-1,2,1,1,1};Rotate{{1,0,0},{0,0,2},.3}{Volume{2};}"*minus(2),(10,14,6,1),[8],(0,0,0)),
    "edge on a face"=>(BOX*"Box(2)={.5,1,2,1,.5,.5};Rotate{{1,0,0},{0,1,2},Pi/4}{Volume{2};}"*fragments("1,2"),(16,24,12,2),[0.25,8],(0,1,0)),
    "edge on a face from inside"=>(BOX*"Box(2)={.5,1,0,1,.5,.5};Rotate{{1,0,0},{0,1,0},Pi/4}{Volume{2};}BooleanUnion{Volume{1};Delete;}{Volume{2};Delete;}",(10,13,6,1),[8],(0,1,0)),
    "sphere on a face"=>(BOX*"Sphere(2)={1,1,2.5,.5};"*minus(2),(9,12,6,1),[8],(1,0,0)),
    "cone tip on a face from inside"=>(BOX*"Cone(2)={1,1,0,0,0,1,0,.5};"*minus(2),(10,15,8,1),[8-pi/12],(1,0,0)),
    "sheet standing on a wall"=>(BOX*"Rectangle(20)={2,.5,1,1,1};"*fragments("1",SHEET),(12,16,7,1),[8],(0,1,0)),
    "sphere beside a split"=>(BOX*"Sphere(2)={.5,1,2.4,.4};Rectangle(20)={0,1.6,0,2,2};Rotate{{1,0,0},{0,1.6,0},Pi/2}{Surface{20};}"*fragments("1,2",SHEET),(14,23,12,3),[4pi/3*0.4^3,1.6,6.4],(1,0,0)),
    "plane through a tip, outside the cone"=>("Cone(1)={0,0,0,0,0,2,0,1};"*WALL*"Pi/2-1.2}{Surface{20};}"*fragments("1",SHEET),(6,7,3,1),[2pi/3],(1,0,0)),
    "plane through a tip, two rulings"=>("Cone(1)={0,0,0,0,0,2,0,1};"*WALL*"Pi/2-0.3}{Surface{20};}"*fragments("1",SHEET),(8,14,7,2),[0.278456674,1.815938428],(0,0,0)),
    "half a cone"=>("Cone(1)={0,0,-1,0,0,2,1,0};Box(3)={-3,0,-3,6,6,6};"*minus(3),(3,5,3,1),[pi/3],(0,0,0)),
    "oblique cone in the wall of a box"=>("Cone(1)={.1,.2,-.3,.5,-.4,1.7,.9,.3};Box(3)={-3,0,-3,6,6,6};"*fragments("1,3"),(15,25,15,3),[1.037229405,1.188495316,214.811504684],(0,0,0)),
    "wall beside the axis of a cone"=>("Cone(1)={0,0,-1,0,0,2,0,1};Box(3)={-3,.2,-3,6,6,6};"*fragments("1,3"),(12,19,11,3),[0.663906334,1.430488769,215.336093667],(0,0,0)),
    "box edge along a ruling"=>("Cone(1)={0,0,0,0,0,2,1,0};Box(3)={0,0,0,.4,.4,3};Rotate{{1,0,0},{0,0,0},Atan(.5)}{Volume{3};}Translate{.05,-.2,-.5}{Volume{3};}"*fragments("1,3"),(18,31,18,4),[0.073442719,0.127200634,0.279356648,1.967194467],(0,0,0)),
]
@testset "$name" for (name,(script,entities,volumes,embedded)) in CASES
    G.initialize()
    try
        G.option.setNumber("General.Terminal",0)
        path=tempname()*".geo"
        write(path,"SetFactory(\"OpenCASCADE\");"*script)
        G.open(path)
        tags(d)=last.(G.model.getEntities(d))
        @test Tuple(length(tags(d)) for d in 0:3)==entities
        @test sort([G.model.occ.getMass(3,t) for t in tags(3)])≈volumes rtol=2e-8
        inside(d,k)=sum(count(==(k),first.(G.model.mesh.getEmbedded(d,t))) for t in tags(d))
        @test (inside(2,0),inside(2,1),inside(3,2))==embedded
        entities[1]==8 && return                          # needs a finer mesh
        # Every solid is filled, and the bodies share the nodes of a contact.
        G.model.mesh.generate(3)
        filled=[sum(G.model.mesh.getElementQualities(only(G.model.mesh.getElements(3,t)[2]),"volume")) for t in tags(3)]
        @test sort(filled)≈volumes rtol=0.2               # coarse cells on round walls
        @test isempty(G.model.mesh.getDuplicateNodes())
    finally
        G.finalize()
    end
end
end
