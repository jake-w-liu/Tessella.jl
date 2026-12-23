using Test
using Tessella
using Tessella.MeshTypes: nnodes
using Tessella.Elements: ElementBlock, MixedMesh

function _mesh_identity_execute(source)
    mktemp() do path,io
        write(io,source);close(io)
        execute_geo(path)
    end
end

# Small, valid carrier cells isolate the ownership propagation from mesh
# generation. The embedded surface also belongs to a volume, so recovered
# curve nodes must retain one identity in segments, triangles and tetrahedra.
function _mesh_identity_common_carrier(;extra_point=false)
    model=GeoModel()
    add_box!(model,-1.,-2.,-1.,3.,4.,2.;tag=1)
    for (tag,x,y) in ((101,0.,0.),(102,1.,0.),(103,0.,-1.),
                      (104,1.,-1.),(105,1.,1.),(106,0.,1.),(110,0.5,0.))
        add_point!(model,x,y,0.;tag=tag)
    end
    add_line!(model,101,102;tag=101)
    for (tag,a,b) in ((102,103,104),(103,104,105),(104,105,106),(105,106,103))
        add_line!(model,a,b;tag=tag)
    end
    add_curve_loop!(model,[102,103,104,105];tag=101)
    add_plane_surface!(model,[101];tag=101)
    model.embeds[(2,101)]=[(0,110),(1,101)]
    model.embeds[(3,1)]=[(2,101)]
    model.curve_params[101]=[0.,0.25,0.5,1.]
    if extra_point
        Tessella.Model.add_discrete_nodes!(model,0,110,[1001,1002],
                                         [0.5,0,0,0.25,0,0])
    end
    curve=Mesh(Float64[0 0.25 0.5 1;0 0 0 0;0 0 0 0];
               segs=Int32[1 2 3;2 3 4])
    carrier=Mesh(Float64[0 0.25 0.5 1 0 0.25 0.5 1;
                        0 0 0 0 1 1 1 1;
                        0 0 0 0 0 0 0 0];
                 tris=Int32[1 1 2 2 3 3;2 6 3 7 4 8;6 5 7 6 8 7])
    volume=Mesh(hcat(carrier.coords,[0.5,0.5,0.75]);
                tets=vcat(carrier.tris,fill(Int32(9),1,6)))
    parts=Tuple{Int,Int,Union{Mesh,MixedMesh}}[
        (1,101,curve),(2,101,carrier),(3,1,volume)]
    append!(parts,Tessella.Model._model_point_mesh_parts(model,"test"))
    return model,parts
end

@testset "Recovered common-carrier point incidence" begin
    for extra_point in (false,true)
        model,parts=_mesh_identity_common_carrier(;extra_point)
        owners=Tessella.GeoExec._geo_mesh_part_node_entities(model,parts,"test")
        @test owners[1][1]==(0,101)
        @test owners[1][end]==(0,102)
        @test owners[1][3]==owners[2][3]==owners[3][3]==(0,110)
        @test owners[1][2]==owners[2][2]==owners[3][2]==(1,101)
        mesh,node_owners=Tessella.GeoExec._geo_merge_entity_meshes(parts;node_entities=owners)
        midpoint=findall(n->Tuple(mesh.coords[:,n])==(0.5,0.,0.),1:nnodes(mesh))
        quarter=findall(n->Tuple(mesh.coords[:,n])==(0.25,0.,0.),1:nnodes(mesh))
        @test length(midpoint)==1
        @test length(quarter)==(extra_point ? 2 : 1)
        node=only(midpoint)
        @test node_owners[node]==(0,110)
        @test node in mesh.segs && node in mesh.tris && node in mesh.tets
        @test validate(mesh).ok
    end
    # An orphan Point and a retained raw Curve have independent identities,
    # even at exactly matching coordinates in the same geometry.
    model,parts=_mesh_identity_common_carrier()
    model.embeds[(2,101)]=[(1,101)]
    owners=Tessella.GeoExec._geo_mesh_part_node_entities(model,parts,"test")
    @test owners[1][3]==owners[2][3]==owners[3][3]==(1,101)
    mesh,_=Tessella.GeoExec._geo_merge_entity_meshes(parts;node_entities=owners)
    @test count(n->Tuple(mesh.coords[:,n])==(0.5,0.,0.),1:nnodes(mesh))==2
    model,parts=_mesh_identity_common_carrier()
    empty!(model.curve_params)
    Tessella.Model.add_discrete_nodes!(model,1,101,[1001,1002,1003,1004],
        [0.,0,0,0.25,0,0,0.5,0,0,1.,0,0])
    owners=Tessella.GeoExec._geo_mesh_part_node_entities(model,parts,"test")
    @test owners[1][3]==(1,101)
    @test owners[2][3]==owners[3][3]==(0,110)
    # Unused carrier vertices cannot establish recovered curve incidence.
    model,parts=_mesh_identity_common_carrier()
    carrier=parts[2][3]
    parts[2]=(2,101,Mesh(carrier.coords;tris=carrier.tris[:,1:2]))
    owners=Tessella.GeoExec._geo_mesh_part_node_entities(model,parts,"test")
    @test owners[1][3]==(1,101)
    # Coincident competing embedded Points require an explicit diagnostic.
    model,parts=_mesh_identity_common_carrier()
    add_point!(model,0.5,0,0;tag=111)
    push!(model.embeds[(2,101)],(0,111))
    @test_throws r"preserving their separate constraint identities is not implemented" Tessella.GeoExec._geo_mesh_part_node_entities(model,parts,"test")
    model,parts=_mesh_identity_common_carrier()
    empty!(model.embeds)
    @test Tessella.GeoExec._geo_mesh_constraint_point_owners(model,parts,"test")===nothing
end

@testset "Homology of discrete entities follows their cells" begin
    A=Tessella.API;M=A.mesh
    groups(request)=(M.add_homology_request("Homology",[request],[],[0]);M.compute_homology();
        Set(A.model.get_physical_name(d,t) for (d,t) in A.model.get_physical_groups()))
    A.initialize();A.option("General.Terminal",0)
    try
        # Two intervals at the same place with their own nodes stay apart.
        for i in 1:2
            A.model.add_discrete_entity(1,i)
            M.add_nodes(1,i,10i.+[1,2,3],[0.5,0,0,1,0,0,0,0,0])
            M.add_elements_by_type(i,1,100i.+[1,2],10i.+[3,1,1,2])
        end
        A.model.add_physical_group(1,[1,2];tag=8)
        @test issubset(["H_0{8}1","H_0{8}2"],groups(8))
        # Two Points with a Line between them are one component, and every
        # point element of a discrete Point counts.
        A.clear()
        for (point,x) in ((1,0.0),(2,1.0))
            A.model.add_discrete_entity(0,point);M.add_nodes(0,point,[10+point],[x,0,0])
        end
        A.model.add_discrete_entity(1,1,[1,2]);M.add_elements_by_type(1,1,[101],[11,12])
        A.model.add_physical_group(1,[1];tag=7)
        A.model.add_discrete_entity(0,3);M.add_nodes(0,3,[21,22],[3.0,0,0,4,0,0])
        M.add_elements_by_type(3,15,[201,202],[21,22])
        A.model.add_physical_group(0,[3];tag=9)
        names=groups(7)
        @test "H_0{7}1" in names && !("H_0{7}2" in names)
        @test issubset(["H_0{9}1","H_0{9}2"],(M.clear_homology_requests();groups(9)))
    finally
        A.finalize()
    end
end

@testset "geometric point mesh identity" begin
    # Independent Gmsh 4.15.2 fixtures: an orphan point is a separate
    # GVertex/MVertex, including at an existing edge/face mesh position.
    points=_mesh_identity_execute("""
        Point(1)={0,0,0,1};Point(2)={0,0,0,1};Mesh 1;
        """)
    @test nnodes(points.mesh)==2
    @test points.mesh.coords[:,1]==points.mesh.coords[:,2]
    line=_mesh_identity_execute("""
        Point(1)={0,0,0,1};Point(2)={1,0,0,1};Point(3)={0.5,0,0,1};
        Line(1)={1,2};Transfinite Curve{1}=3;Mesh 1;
        """)
    @test nnodes(line.mesh)==4
    # `Mesh 1` grades like `Mesh 2`: Gmsh's integrated midpoint, next to
    # the orphan Point(3) at exactly 0.5.
    @test count(j->Tuple(line.mesh.coords[:,j])==(0.5,0.0,0.0),
                1:nnodes(line.mesh))==1
    @test count(j->Tuple(line.mesh.coords[:,j])==(0.4999999999986921,0.0,0.0),
                1:nnodes(line.mesh))==1
    @test length(Set(line.mesh.segs))==3
    square=_mesh_identity_execute("""
        Point(1)={0,0,0,1};Point(2)={1,0,0,1};
        Point(3)={1,1,0,1};Point(4)={0,1,0,1};Point(5)={0.5,0.5,0,1};
        Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
        Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};
        Transfinite Curve{:}=3;Transfinite Surface{1};
        Recombine Surface{1};Mesh 2;
        """)
    @test square.mesh isa MixedMesh
    @test nnodes(square.mesh)==10
    # Gmsh 4.15.2 puts the transfinite grid's centre node at
    # 0.50000000000037581 in x and y (its curve nodes come from numerical
    # integration), so only the orphan Point sits at exactly (0.5,0.5,0);
    # the two are distinct nodes 5e-13 apart.
    @test count(j->Tuple(square.mesh.coords[:,j])==(0.5,0.5,0.0),
                1:nnodes(square.mesh))==1
    @test count(j->Tuple(square.mesh.coords[:,j])==
                   (0.50000000000037581,0.50000000000037581,0.0),
                1:nnodes(square.mesh))==1
    quads=only(filter(b->b.msh==3,square.mesh.blocks))
    @test length(Set(quads.nodes))==9
    @test validate(square.mesh).ok
    # An interval and a distinct orphan vertex have two connected
    # components, even when the vertex lies at the interval's midpoint.
    homology=_mesh_identity_execute("""
        Point(1)={0,0,0,1};Point(2)={1,0,0,1};Point(3)={0.5,0,0,1};
        Line(1)={1,2};Transfinite Curve{1}=3;
        Physical Point(7)={3};Physical Curve(8)={1};
        Homology(0){{7,8},{}};Mesh 1;
        """)
    @test Set(values(homology.model.physical_names))==
        Set(["H_0{7,8}1","H_0{7,8}2"])
    separate=_mesh_identity_execute("""
        Point(1)={0,0,0,1};Point(2)={1,0,0,1};
        Point(3)={0,0,0,1};Point(4)={-1,0,0,1};
        Line(1)={1,2};Line(2)={3,4};Transfinite Curve{:}=3;
        Physical Curve(8)={1,2};Homology(0){{8},{}};Mesh 1;
        """)
    @test nnodes(separate.mesh)==6
    @test isempty(intersect(Set(separate.mesh.segs[:,1:2]),Set(separate.mesh.segs[:,3:4])))
    @test Set(values(separate.model.physical_names))==Set(["H_0{8}1","H_0{8}2"])
    source=""
    for offset in (0,4)
        for (index,(x,y)) in enumerate(((0,0),(1,0),(1,1),(0,1)))
            source*="Point($(offset+index))={$x,$y,0,1};\n"
        end
        for (index,(a,b)) in enumerate(((1,2),(2,3),(3,4),(4,1)))
            source*="Line($(offset+index))={$(offset+a),$(offset+b)};\n"
        end
        tag=offset==0 ? 1 : 2
        source*="Curve Loop($tag)={$(offset+1),$(offset+2),$(offset+3),$(offset+4)};Plane Surface($tag)={$tag};\n"
    end
    coincident=_mesh_identity_execute(source*"""
        Transfinite Curve{:}=3;Transfinite Surface{:};Recombine Surface{:};
        Physical Surface(8)={1,2};Homology(0){{8},{}};Mesh 2;
        """)
    @test nnodes(coincident.mesh)==18
    @test sum(size(b.nodes,2) for b in coincident.mesh.blocks if b.msh==3)==8
    @test validate(coincident.mesh).ok
    @test Set(values(coincident.model.physical_names))==Set(["H_0{8}1","H_0{8}2"])
end
