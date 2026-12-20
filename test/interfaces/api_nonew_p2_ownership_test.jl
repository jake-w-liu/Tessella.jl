module APINoNewP2OwnershipTest
# Order-two node ownership on QuadTriNoNewVerts sweeps, by Gmsh 4.15.2's rule:
# SetOrderN gives an edge node to the lowest-dimensional element that has the
# edge (a Curve line, then a Surface cell), the Volume owning the rest.
# Gmsh's getNodes(dim,tag) per entity agrees node for node with Tessella on
# these sources at orders 1 and 2 (cut down from the api_nonew_*_boundary
# files).
using Test, Tessella
const API=Tessella.API
include("api_nonew_gmsh_carriers.jl")

const _SQUARE="""Point(1)={0,0,0,1};Point(2)={1,0,0,1};Point(3)={1,1,0,1};Point(4)={0,1,0,1};
Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};
Transfinite Curve{:}=3;Transfinite Surface{1};Recombine Surface{1};
"""

@testset "QuadTri order-two nodes belong to the lowest entity having their edge" begin
    for policy in ("QuadTriNoNewVerts","QuadTriNoNewVerts RecombLaterals")
        API.initialize()
        try
            mktempdir() do directory
                path=joinpath(directory,"patch.geo")
                write(path,_SQUARE*"sweep[]=Extrude{0,0,1}{Surface{1};Layers{2};Recombine;$policy;};\n")
                opened=API.open_geo!(path;mesh_dim=0)
                volume=Int(opened.lists["sweep"][2])
                API.mesh.generate(3);API.mesh.set_order(2)
                edges,_=gmsh_carriers(API,volume)
                types,_,_=API.mesh.get_elements(3,volume)
                checked=0
                for msh in types
                    for edge in eachcol(reshape(API.mesh.get_element_edge_nodes(msh,volume,false),3,:))
                        support=Tuple(sort!(Int.(collect(edge[1:2]))))
                        _,_,dim,owner=API.mesh.get_node(edge[3])
                        @test (dim,owner)==get(edges,support,(3,volume))
                        checked+=1
                    end
                end
                @test checked>0
            end
        finally
            API.finalize()
        end
    end
end

# An order-two node that no lower-dimensional element created belongs to the
# element's own entity (Gmsh 4.15.2's HighOrder `getEdgeVertices`), even when
# both edge ends lie in another entity's closure. A one-segment chord closing
# a half circle took the arc's apex (an inverted P2 triangle, minSJ -6.27),
# and an OCC cylinder at size 1 failed to generate at order two because an
# interior tet edge between two lateral-face nodes was projected onto the face.
@testset "order-two nodes of an edge no lower element has stay on the element's entity" begin
    gm=Tessella.gmsh
    try
        API.finalize();gm.initialize();gm.option.setNumber("General.Terminal",0)
        arc=gm.model.occ.addCircle(0,0,0,1,-1,0.0,pi);gm.model.occ.synchronize()
        ends=[abs(t) for (_,t) in gm.model.getBoundary([(1,arc)])]
        chord=gm.model.occ.addLine(ends[2],ends[1]);gm.model.occ.synchronize()
        gm.model.mesh.setTransfiniteCurve(chord,2)
        gm.option.setNumber("Mesh.MeshSizeMin",0.3);gm.option.setNumber("Mesh.MeshSizeMax",0.3)
        gm.option.setNumber("Mesh.ElementOrder",2);gm.model.mesh.generate(1)
        _,_,nodes=gm.model.mesh.getElements(1,chord)
        point,_,dim,owner=gm.model.mesh.getNode(nodes[1][3])
        @test (dim,owner)==(1,chord) && maximum(abs,point)<1e-12  # Gmsh: (0,0,0)
        loop=gm.model.occ.addCurveLoop([arc,chord]);gm.model.occ.addPlaneSurface([loop])
        gm.model.occ.synchronize();gm.model.mesh.generate(2)
        triangles=gm.model.mesh.getElementsByType(9)[1]
        @test minimum(gm.model.mesh.getElementQualities(triangles,"minSJ"))>0.5  # Gmsh 0.926
        gm.finalize()

        gm.initialize();gm.option.setNumber("General.Terminal",0)
        gm.model.occ.addCylinder(0,0,0,0,0,2,1);gm.model.occ.synchronize()
        gm.option.setNumber("Mesh.MeshSizeMin",1.0);gm.option.setNumber("Mesh.MeshSizeMax",1.0)
        gm.option.setNumber("Mesh.ElementOrder",2);gm.model.mesh.generate(3)
        tets=gm.model.mesh.getElementsByType(11)[1]
        @test length(tets)==60  # as Gmsh
        @test minimum(gm.model.mesh.getElementQualities(tets,"minSJ"))>0  # Gmsh 0.0268
        _,_,cells=gm.model.mesh.getElements(3,1)
        columns=reshape(Int.(cells[1]),10,:)
        faces=Dict(tag=>Set(Set(c[1:3]) for c in eachcol(reshape(Int.(gm.model.mesh.getElements(2,tag)[3][1]),6,:)))
            for (_,tag) in gm.model.getEntities(2))
        for column in eachcol(columns),(slot,i,j) in ((5,1,2),(6,2,3),(7,1,3),(8,1,4),(9,3,4),(10,2,4))
            _,_,dim,owner=gm.model.mesh.getNode(column[slot])
            dim==2 || continue
            @test any(face->Set([column[i],column[j]])⊆face,faces[owner])
        end
    finally
        API.finalize()
    end
end

end
