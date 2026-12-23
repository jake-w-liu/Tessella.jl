using Test
using Tessella
using Tessella.MeshTypes: Mesh, ntris, ntets, nnodes, validate, tet_volume, node,
                          mesh_crc

@testset "embedded Point identity beside distinct recovery vertices" begin
    model=GeoModel()
    add_point!(model,0.2,0.2,0.5;tag=10)
    coordinate=model.points[10]
    nearby=(coordinate[1],coordinate[2],coordinate[3]+8e-13)
    coords=hcat(collect(coordinate),collect(nearby),
        [1.2,0.2,0.5],[0.2,1.2,0.5],[0.2,0.2,1.5],
        [-0.8,0.2,nearby[3]],[0.2,-0.8,nearby[3]],[0.2,0.2,nearby[3]-1.0])
    mesh=Mesh(coords;tets=Int32[1 2;3 7;4 6;5 8])
    @test validate(mesh).ok
    before=deepcopy(mesh)
    resolve(input)=Tessella.Model._model_projection_embedded_point_node(
        model,input,10,"test";atol=1e-12)
    @test resolve(mesh)==1
    @test mesh_crc(mesh)==mesh_crc(before)
    @test reinterpret(UInt64,vec(mesh.coords))==reinterpret(UInt64,vec(before.coords))
    reversed=Mesh(mesh.coords[:,[2,1,3,4,5,6,7,8]];
        tets=Int32[2 1;3 7;4 6;5 8])
    @test resolve(reversed)==2
    duplicate=deepcopy(mesh)
    duplicate.coords[:,2].=coordinate
    @test_throws ArgumentError resolve(duplicate)
    ambiguous=deepcopy(mesh)
    ambiguous.coords[3,1]+=4e-13
    @test_throws ArgumentError resolve(ambiguous)
    fallback=Mesh(mesh.coords[:,[2,3,4,5]];tets=reshape(Int32[1,2,3,4],4,1))
    @test resolve(fallback)==1
end

@testset "surface projection retains exact nonzero areas" begin
    for axes in ((1,2),(1,3),(2,3)),scale in (1e-200,1.0,1e200)
        first=ntuple(_->0.0,3)
        second=ntuple(d->d==axes[1] ? scale : 0.0,3)
        third=ntuple(d->d==axes[2] ? scale : 0.0,3)
        projection=Tessella.Model._model_surface_projection(
            [first,second,third],[1,2,3],1,"test")
        @test projection[4]==axes
    end
    points=[(1e200,1e200,0.),(2e200,2e200,0.),(3e200,3e200+4e185,0.)]
    @test Tessella.Predicates.orient2(points[1],points[2],points[3])!=0
    @test Tessella.Model._model_surface_projection(points,[1,2,3],1,"test")[4]==(1,2)
    # Rounding each component to 15 digits can also erase an oblique
    # triangle without merging any two vertices.
    tilted=[(x,y,x) for (x,y,z) in points]
    basis=Tessella.Model._model_surface_projection(tilted,[1,2,3],1,"test")
    @test basis[1:3]==Tuple(tilted)
    @test_throws ArgumentError Tessella.Model._model_surface_projection(
        [(0.,0.,0.),(1.,1.,1.),(2.,2.,2.)],[1,2,3],1,"test")
    for scale in (1e-200,1e200)
        model=GeoModel()
        for (i,p) in enumerate(((0.,0.,0.),(scale,0.,0.),(0.,scale,0.)))
            add_point!(model,p...;tag=i)
        end
        for i in 1:3
            add_line!(model,i,mod1(i+1,3);tag=i)
        end
        add_curve_loop!(model,[1,2,3];tag=1)
        add_plane_surface!(model,[1];tag=1)
        plane=Tessella.Model._model_surface_plane(model,1,"test")
        @test isfinite(plane.norm) && plane.norm>0
        @test abs(Tessella.Model._plane_offset(plane,(0.,0.,scale)))==scale
    end
end

@testset "entity model validation and tag semantics" begin
    oriented=GeoModel()
    for (tag,(x,y)) in enumerate(((0,0),(1,0),(1,1),(0,1)))
        add_point!(oriented,x,y,0; tag=tag, mesh_size=0.5)
    end
    add_line!(oriented,1,2; tag=1)
    add_line!(oriented,2,3; tag=2)
    add_line!(oriented,3,4; tag=3)
    add_line!(oriented,4,1; tag=4)
    @test add_curve_loop!(oriented,[-4,-3,-2,-1]; tag=7)==7
    @test Tessella.Model._loop_points(oriented,7)==[1,4,3,2]
    @test add_plane_surface!(oriented,[7]; tag=7)==7
    reversed_mesh=mesh_model_surface(oriented,7)
    reversed_area=sum(abs((node(reversed_mesh,reversed_mesh.tris[2,t])[1]-
                           node(reversed_mesh,reversed_mesh.tris[1,t])[1])*
                          (node(reversed_mesh,reversed_mesh.tris[3,t])[2]-
                           node(reversed_mesh,reversed_mesh.tris[1,t])[2])-
                          (node(reversed_mesh,reversed_mesh.tris[3,t])[1]-
                           node(reversed_mesh,reversed_mesh.tris[1,t])[1])*
                          (node(reversed_mesh,reversed_mesh.tris[2,t])[2]-
                           node(reversed_mesh,reversed_mesh.tris[1,t])[2]))/2
                      for t in 1:ntris(reversed_mesh))
    @test validate(reversed_mesh).ok
    @test reversed_area≈1.0 atol=1e-12
    # Gmsh 4.15.2 gives 12 nodes and 14 triangles, all facing -z: the loop of
    # negated Curves turns the Plane's normal, and orientMeshGFace follows it.
    @test (nnodes(reversed_mesh),ntris(reversed_mesh))==(12,14)
    @test all(eachcol(reversed_mesh.tris)) do cell
        Tessella.Predicates.orient2((node(reversed_mesh,i) for i in cell)...)<0
    end
    @test mesh_crc(reversed_mesh).sha==
          "9b801d15d5502ff3902356256b63c9644d51fcdeff8e1cdb93081a0617f72709"

    loops_before=copy(oriented.loops)
    # Scrambled but chainable members sort into connectivity order like
    # Gmsh's SortEdgesInLoop, and an open chain is accepted (closure is
    # verified at mesh time); only dead-end chains and bad tags fail.
    @test add_curve_loop!(oriented,[1,3,2,4]; tag=8)==8
    @test oriented.loops[8]==[1,2,3,4]
    @test add_curve_loop!(oriented,[1,2,3]; tag=9)==9
    @test oriented.loops[9]==[1,2,3]
    @test_throws ArgumentError add_curve_loop!(oriented,[1,2,4]; tag=10)
    @test_throws ArgumentError add_curve_loop!(oriented,[0,2,3,4]; tag=10)
    @test_throws ArgumentError add_curve_loop!(oriented,(true,2,3,4); tag=10)
    @test_throws ArgumentError add_curve_loop!(oriented,[-(big(2)^100),2,3,4]; tag=10)
    delete!(oriented.loops,8)
    delete!(oriented.loops,9)
    @test oriented.loops==loops_before

    exhausted=GeoModel()
    @test add_point!(exhausted,0,0,0; tag=typemax(Int32))==typemax(Int32)
    # Auto-assignment past INT32_MAX wraps to INT32_MIN — Gmsh's `(int)` cast
    # on `getMaxTag()+1` (verified against 4.15.2 `Point(newp)` → -2147483648).
    @test add_point!(exhausted,1,0,0)==typemin(Int32)
    @test_throws ArgumentError add_point!(GeoModel(),0,0,0; tag=big(2)^100)
    @test exhausted.points[typemin(Int32)]==(1.0,0.0,0.0)

    invalid_primitives=GeoModel()
    @test_throws ArgumentError add_box!(invalid_primitives,0,0,0,Inf,1,1)
    @test_throws ArgumentError add_cylinder!(invalid_primitives,0,0,0,0,0,1,Inf)
    @test_throws ArgumentError add_cylinder!(invalid_primitives,0,0,0,
                                             floatmax(Float64),floatmax(Float64),0,1)
    @test_throws ArgumentError add_sphere!(invalid_primitives,0,0,0,NaN)
    @test_throws ArgumentError add_cone!(invalid_primitives,0,0,0,0,0,1,1,Inf)
    @test isempty(invalid_primitives.volumes)

    # A mid-construction failure rolls back every materialized subentity.
    overflow=GeoModel()
    @test_throws ArgumentError add_box!(overflow,1e308,0,0,1e308,1,1)
    @test isempty(overflow.points) && isempty(overflow.point_size)
    @test isempty(overflow.curves) && isempty(overflow.loops)
    @test isempty(overflow.surfaces) && isempty(overflow.surface_loops)
    @test isempty(overflow.volumes) && isempty(overflow.box_extents)

    transformed=GeoModel()
    add_box!(transformed,0,0,0,1,2,3; tag=1)
    box_before=transformed.box_extents[1]
    @test_throws ArgumentError translate_volume!(transformed,1,(0,0))
    @test_throws ArgumentError translate_volume!(transformed,1,(Inf,0,0))
    @test_throws ArgumentError dilate_volume!(transformed,1,(0,0),2)
    @test_throws ArgumentError dilate_volume!(transformed,1,(0,0,0),Inf)
    @test_throws ArgumentError rotate_volume!(transformed,1,(0,0),(0,0,0),π/2)
    @test_throws ArgumentError rotate_volume!(transformed,1,(0,0,1),(0,0),π/2)
    @test_throws ArgumentError rotate_volume!(transformed,1,(0,0,1),(0,0,0),Inf)
    @test transformed.box_extents[1]==box_before
    @test translate_volume!(transformed,1,(2,-1,0.5))==1
    @test transformed.box_extents[1]==(2.0,-1.0,0.5,1.0,2.0,3.0)
    oversized=GeoModel()
    add_sphere!(oversized,floatmax(Float64),0,0,floatmax(Float64); tag=1)
    sphere_before=oversized.spheres[1]
    @test_throws ArgumentError translate_volume!(oversized,1,(floatmax(Float64),0,0))
    @test oversized.spheres[1]==sphere_before
    @test_throws ArgumentError dilate_volume!(oversized,1,(0,0,0),2)
    @test oversized.spheres[1]==sphere_before

    translated_primitives=GeoModel()
    add_cylinder!(translated_primitives,0,0,0,0,0,2,1;tag=1)
    # a sphere inside the cylinder (no face contact — tangent contact is
    # unsupported) keeps the union materializable for the snapshot check
    add_sphere!(translated_primitives,0,0,1,0.5;tag=2)
    add_cone!(translated_primitives,0,0,0,0,0,2,1,0.5;tag=3)
    for tag in 1:3
        @test translate_volume!(translated_primitives,tag,(1,2,3))==tag
    end
    @test translated_primitives.cylinders[1].center==(1.0,2.0,3.0)
    @test translated_primitives.spheres[2].center==(1.0,2.0,4.0)
    @test translated_primitives.cones[3].center==(1.0,2.0,3.0)
    boolean_volumes!(translated_primitives,:union,1,2;tag=4)
    # Boolean results transform through their owned operand snapshots, like
    # the `.geo` Translate path on a BooleanUnion volume.
    snapshot_before=extrema(translated_primitives.boolean_operands[4][1].coords[1,:])
    @test translate_volume!(translated_primitives,4,(1,0,0))==4
    @test extrema(translated_primitives.boolean_operands[4][1].coords[1,:])==
        (snapshot_before[1]+1.0,snapshot_before[2]+1.0)
    @test translated_primitives.booleans[4]==(op=:union,a=1,b=2)

    embedded=GeoModel()
    add_box!(embedded,0,0,0,1,1,1; tag=1)
    add_point!(embedded,0.2,0.2,0.2; tag=10)
    add_point!(embedded,0.3,0.3,0.3; tag=11)
    @test_throws ArgumentError embed!(embedded,true,[10],3,1)
    @test_throws ArgumentError embed!(embedded,0,[10],true,1)
    @test_throws ArgumentError embed!(embedded,0,[10,99],3,1)
    @test !haskey(embedded.embeds,(3,1))
    @test embed!(embedded,0,[10],3,1)==1
    # A repeated member, in one call or across calls, embeds once (Gmsh
    # 4.15.2 accepts the repeat and meshes it like a single embedding).
    @test embed!(embedded,0,[11,11],3,1)==1
    @test embed!(embedded,0,[10],3,1)==1
    @test embedded.embeds[(3,1)]==[(0,10),(0,11)]
    embedded_before=copy(embedded.embeds[(3,1)])
    @test_throws ArgumentError embed!(embedded,0,[10,99],3,1)
    @test embedded.embeds[(3,1)]==embedded_before

    physical=GeoModel()
    add_box!(physical,0,0,0,1,1,1; tag=123)
    @test add_physical_group!(physical,3,[123];name="shared")==1
    @test Tessella.Model.model_physical_tags(physical,3,1)==[123]
    @test add_point!(physical,2,0,0;tag=10)==10
    @test add_point!(physical,3,0,0;tag=11)==11
    @test add_line!(physical,10,11;tag=13)==13
    @test add_physical_group!(physical,0,[10];name="shared")==2
    @test add_physical_group!(physical,1,[13];tag=20,name="edge")==20
    @test add_physical_group!(physical,0,[11];name="shared")==21
    @test physical.physical_tag_max==21
    expected_groups=[(0,2),(0,21),(1,20),(3,1)]
    @test Tessella.Model.model_physical_groups(physical)==expected_groups
    @test Tessella.Model.model_physical_groups(physical,0)==[(0,2),(0,21)]
    detached_groups=Tessella.Model.model_physical_groups(physical)
    push!(detached_groups,(3,99))
    @test Tessella.Model.model_physical_groups(physical)==expected_groups
    members=Tessella.Model.model_entities_for_physical_group(physical,3,1)
    @test members==[123]
    push!(members,999)
    @test Tessella.Model.model_entities_for_physical_group(physical,3,1)==[123]
    @test Tessella.Model.model_physical_groups_for_entity(physical,0,10)==[2]
    @test Tessella.Model.model_physical_groups_for_entity(physical,0,11)==[21]
    group_pairs,entity_pairs=
        Tessella.Model.model_physical_groups_entities(physical)
    @test group_pairs==expected_groups
    @test entity_pairs==[[(0,10)],[(0,11)],[(1,13)],[(3,123)]]
    push!(entity_pairs[1],(0,999))
    @test Tessella.Model.model_physical_groups_entities(physical)[2][1]==[(0,10)]
    @test Tessella.Model.model_physical_name(physical,3,1)=="shared"
    @test Tessella.Model.model_physical_name(physical,0,2)=="shared"
    @test Tessella.Model.model_physical_name(physical,0,21)==""
    @test Tessella.Model.model_physical_name(physical,0,999)==""
    @test Tessella.Model.model_entities_for_physical_name(physical,"shared")==
          [(0,10),(3,123)]
    @test Tessella.Model.set_physical_name!(physical,0,21,"shared")==""
    @test Tessella.Model.set_physical_name!(physical,0,21,"probe")=="probe"
    @test Tessella.Model.set_physical_name!(physical,0,21,"renamed")=="probe"
    @test Tessella.Model.set_physical_name!(physical,0,21,"")=="probe"
    # `GModel::setPhysicalName` binds the name table unconditionally — a tag
    # with no group still takes the name.
    @test Tessella.Model.set_physical_name!(physical,0,999,"ghost")=="ghost"
    @test Tessella.Model.model_physical_name(physical,0,999)=="ghost"
    @test Tessella.Model.remove_physical_name!(physical,"missing")==0
    @test Tessella.Model.remove_physical_name!(physical,"shared")==2
    @test Tessella.Model.model_physical_name(physical,0,2)==""
    @test Tessella.Model.model_physical_name(physical,3,1)==""
    @test Tessella.Model.model_physical_name(physical,0,21)=="probe"
    returned=Tessella.Model.model_physical_tags(physical,3,1)
    push!(returned,999)
    @test Tessella.Model.model_physical_tags(physical,3,1)==[123]
    groups_before=copy(physical.physical)
    @test_throws ArgumentError add_physical_group!(physical,3,[999])
    @test_throws ArgumentError add_physical_group!(physical,3,[123,123])
    @test_throws ArgumentError add_physical_group!(physical,true,[123])
    @test physical.physical==groups_before
    @test_throws ArgumentError Tessella.Model.model_entity(physical,true,123)
    @test_throws ArgumentError Tessella.Model.model_physical_tags(physical,3,big(2)^100)
    @test_throws ArgumentError Tessella.Model.set_physical_name!(physical,true,1,"bad")
    @test_throws ArgumentError Tessella.Model.model_physical_groups(physical,4)
    @test_throws ArgumentError Tessella.Model.model_entities_for_physical_group(
        physical,0,999)
    @test_throws ArgumentError Tessella.Model.model_physical_groups_for_entity(
        physical,0,999)
    @test_throws ArgumentError Tessella.Model.model_entities_for_physical_name(
        physical,"missing")
    # Physical tag 0 is a legal literal tag (`.geo` `Physical Point(0)`); a
    # missing group answers "" rather than throwing.
    @test Tessella.Model.model_physical_name(physical,0,0)==""

    physical_removal=deepcopy(physical)
    removal_groups=copy(physical_removal.physical)
    removal_names=copy(physical_removal.physical_names)
    @test_throws ArgumentError Tessella.Model.remove_physical_groups!(
        physical_removal,[(0,2),(4,1)])
    @test physical_removal.physical==removal_groups
    @test physical_removal.physical_names==removal_names
    # Removing a groupless tag erases its name binding — a real removal
    # (Gmsh's `removePhysicalGroup` clears `_physicalNames` unconditionally).
    @test Tessella.Model.remove_physical_groups!(physical_removal,[(0,999)])==1
    @test !haskey(physical_removal.physical_names,(0,999))
    @test Tessella.Model.remove_physical_groups!(
        physical_removal,[(0,2),(0,21),1=>20,(0,21)])==3
    @test Tessella.Model.model_physical_groups(physical_removal)==[(3,1)]
    @test physical_removal.physical_tag_max==21
    @test add_physical_group!(physical_removal,0,[10])==22
    @test Tessella.Model.remove_physical_groups!(physical_removal)==2
    @test isempty(Tessella.Model.model_physical_groups(physical_removal))
    @test isempty(physical_removal.physical_names)
    @test physical_removal.points==physical.points
    @test physical_removal.curves==physical.curves
    @test physical_removal.volumes==physical.volumes
    @test physical_removal.box_extents==physical.box_extents
    @test add_physical_group!(physical_removal,0,[11])==23

    physical_exhausted=GeoModel()
    add_point!(physical_exhausted,0,0,0;tag=1)
    @test add_physical_group!(
        physical_exhausted,0,[1];tag=typemax(Int32))==typemax(Int32)
    exhausted_groups=copy(physical_exhausted.physical)
    @test_throws ArgumentError add_physical_group!(physical_exhausted,0,[1])
    @test physical_exhausted.physical==exhausted_groups
    @test physical_exhausted.physical_tag_max==typemax(Int32)
end

@testset "persistent native straight-curve periodic constraints" begin
    function periodic_square()
        model=GeoModel()
        for (tag,(x,y)) in enumerate(((0.0,0.0),(1.0,0.0),
                                      (1.0,1.0),(0.0,1.0)))
            add_point!(model,x,y,0;tag=tag,mesh_size=0.25)
        end
        for (tag,(first,last)) in enumerate(((1,2),(2,3),(3,4),(4,1)))
            add_line!(model,first,last;tag=tag)
        end
        add_curve_loop!(model,[1,2,3,4];tag=1)
        add_plane_surface!(model,[1];tag=1)
        return model
    end

    function periodic_curve_graph()
        model=GeoModel()
        coordinates=(
            (1,0.0,0.0),(2,1.0,0.0),(3,1.0,1.0),(4,0.0,1.0),
            (101,0.2,0.2),(102,0.8,0.2),
            (103,0.2,0.5),(104,0.8,0.5),
            (105,0.2,0.8),(106,0.8,0.8),(107,0.425,0.8))
        for (tag,x,y) in coordinates
            add_point!(model,x,y,0;tag=tag,mesh_size=0.4)
        end
        endpoints=((1,1,2),(2,2,3),(3,3,4),(4,4,1),
                   (30,101,102),(20,103,104),(10,106,105))
        for (tag,first,last) in endpoints
            add_line!(model,first,last;tag=tag)
        end
        add_curve_loop!(model,[1,2,3,4];tag=1)
        add_plane_surface!(model,[1];tag=1)
        embed!(model,0,[107],2,1)
        embed!(model,1,[30,20,10],2,1)
        return model
    end

    # Independently check coverage in addition to the native producer's
    # exact node order and connectivity pinned below.
    function periodic_area(mesh)
        return sum(Tessella.MeshTypes.triangle_area(
            (Tuple(mesh.coords[:,i]) for i in cell)...) for cell in eachcol(mesh.tris))
    end

    translation=Float64[
        1,0,0,1,
        0,1,0,0,
        0,0,1,0,
        0,0,0,1,
    ]
    model=periodic_square()
    @test set_periodic!(model,1,[2],[4],translation)===nothing
    translation[4]=99
    constraints=model_periodic_constraints(model)
    @test length(constraints)==1
    constraint=only(constraints)
    @test constraint.slave_entity==2
    @test constraint.master_entity==4
    @test constraint.reversed
    @test constraint.affine[4]==1
    empty!(constraints)
    @test length(model_periodic_constraints(model))==1
    invalid_mesh=Mesh([0.0 1.0 2.0;0.0 0.0 0.0;0.0 0.0 0.0];
                      tris=reshape(Int32[1,2,3],3,1))
    @test_throws ArgumentError model_periodic_nodes(model,invalid_mesh,1,2)

    mesh=mesh_model_surface(model,1)
    @test validate(mesh).ok
    @test periodic_area(mesh)≈1.0 atol=1e-14
    @test mesh_crc(mesh).sha==
          "ea527e46857b066e5dca66d5b3cb3816fd3f241636e5503a1d2126399c7fd49f"
    mapping=model_periodic_nodes(model,mesh,1,2)
    @test mapping.master_entity==4
    @test length(mapping.slave_nodes)==length(mapping.master_nodes)==5
    for (slave,master) in zip(mapping.slave_nodes,mapping.master_nodes)
        @test Tuple(mesh.coords[:,slave])==
              (mesh.coords[1,master]+1,mesh.coords[2,master],mesh.coords[3,master])
    end
    unsynchronized=deepcopy(mesh)
    unsynchronized.coords[3,mapping.slave_nodes[2]]+=1e-6
    @test validate(unsynchronized).ok
    # The off-line node no longer discretizes Curve[2], so classification fails
    # inside the chain walk (ErrorException) rather than at affine matching.
    @test_throws ErrorException model_periodic_nodes(
        model,unsynchronized,1,2)
    mapping.slave_nodes[1]=1
    @test first(model_periodic_nodes(model,mesh,1,2).slave_nodes)!=1
    @test_throws ArgumentError model_periodic_nodes(model,mesh,1,4)
    @test_throws ArgumentError model_periodic_nodes(model,mesh,2,2)
    @test_throws ArgumentError mesh_model_surface(
        model,1;max_periodic_passes=false)
    @test_throws ArgumentError mesh_model_surface(
        model,1;max_periodic_passes=0)
    @test_throws ArgumentError mesh_model_surface(
        model,1;max_periodic_passes=65)
    # With upstream's reject-instead-of-split insertion the boundary
    # discretization is stable after one pass, so a single synchronization
    # pass already yields the converged mesh.
    @test mesh_crc(mesh_model_surface(model,1;max_periodic_passes=1)).sha==
          mesh_crc(mesh).sha

    # A surface containing only one entity of a relation meshes: the copy
    # lives in the curves' shared discretization, which the boundary keeps
    # (Gmsh 4.15.2 meshes this second square, Curve 2 <- 4 with 5 pairs), so
    # Surface 2 repeats Surface 1's Curve 2 nodes bitwise. The single-surface
    # classified projection, which serializes the relation, still needs both.
    add_point!(model,2,0,0;tag=5,mesh_size=0.25)
    add_point!(model,2,1,0;tag=6,mesh_size=0.25)
    add_line!(model,2,5;tag=5)
    add_line!(model,5,6;tag=6)
    add_line!(model,6,3;tag=7)
    add_curve_loop!(model,[5,6,7,-2];tag=2)
    add_plane_surface!(model,[2];tag=2)
    second=mesh_model_surface(model,2)
    @test validate(second).ok
    on_curve_2(part)=sort!([Tuple(part.coords[:,node]) for node in axes(part.coords,2)
                            if part.coords[1,node]==1.0])
    @test length(on_curve_2(second))==5
    @test on_curve_2(second)==on_curve_2(mesh)
    @test_throws ArgumentError model_to_mixed(model,second,2)

    rotation_model=GeoModel()
    for (tag,(x,y)) in enumerate(((1.0,0.0),(2.0,0.0),
                                  (0.0,1.0),(0.0,2.0)))
        add_point!(rotation_model,x,y,0;tag=tag,mesh_size=0.5)
    end
    add_line!(rotation_model,1,2;tag=1)
    add_line!(rotation_model,2,4;tag=2)
    add_line!(rotation_model,3,4;tag=3)
    add_line!(rotation_model,3,1;tag=4)
    add_curve_loop!(rotation_model,[1,2,-3,4];tag=1)
    add_plane_surface!(rotation_model,[1];tag=1)
    rotation=(0.0,-1.0,0.0,0.0,
              1.0, 0.0,0.0,0.0,
              0.0, 0.0,1.0,0.0,
              0.0, 0.0,0.0,1.0)
    set_periodic!(rotation_model,1,[3],[1],rotation)
    @test !only(model_periodic_constraints(rotation_model)).reversed
    rotation_mesh=mesh_model_surface(rotation_model,1)
    @test validate(rotation_mesh).ok
    @test periodic_area(rotation_mesh)≈1.5 atol=1e-14
    @test mesh_crc(rotation_mesh).sha==
          "7fc58daef644a1639cf70045ef2d76e0d2687421de696ae076f5923b0ce7ac95"
    rotation_mapping=model_periodic_nodes(rotation_model,rotation_mesh,1,3)
    @test length(rotation_mapping.master_nodes)==3
    for (slave,master) in zip(rotation_mapping.slave_nodes,
                              rotation_mapping.master_nodes)
        @test Tuple(rotation_mesh.coords[:,slave])==
              (-rotation_mesh.coords[2,master],
                rotation_mesh.coords[1,master],
                rotation_mesh.coords[3,master])
    end

    double_periodic=periodic_square()
    set_periodic!(double_periodic,1,[2],[4],(
        1.0,0.0,0.0,1.0,
        0.0,1.0,0.0,0.0,
        0.0,0.0,1.0,0.0,
        0.0,0.0,0.0,1.0))
    set_periodic!(double_periodic,1,[3],[1],(
        1.0,0.0,0.0,0.0,
        0.0,1.0,0.0,1.0,
        0.0,0.0,1.0,0.0,
        0.0,0.0,0.0,1.0))
    double_mesh=mesh_model_surface(double_periodic,1)
    @test validate(double_mesh).ok
    @test periodic_area(double_mesh)≈1.0 atol=1e-14
    @test mesh_crc(double_mesh).sha==
          "d1fe3bdd577404af8eb13412683d12bf6e02f4d44c24691928d4f62100eb84c7"
    @test length(model_periodic_constraints(double_periodic))==2
    for slave_entity in (2,3)
        double_mapping=model_periodic_nodes(
            double_periodic,double_mesh,1,slave_entity)
        @test length(double_mapping.slave_nodes)==5
        offset=slave_entity==2 ? (1.0,0.0,0.0) : (0.0,1.0,0.0)
        for (slave,master) in zip(double_mapping.slave_nodes,double_mapping.master_nodes)
            @test Tuple(double_mesh.coords[:,slave])==
                  Tuple(double_mesh.coords[:,master]).+offset
        end
    end

    translate_y03=(1.0,0.0,0.0,0.0,
                   0.0,1.0,0.0,0.3,
                   0.0,0.0,1.0,0.0,
                   0.0,0.0,0.0,1.0)
    translate_y06=(1.0,0.0,0.0,0.0,
                   0.0,1.0,0.0,0.6,
                   0.0,0.0,1.0,0.0,
                   0.0,0.0,0.0,1.0)

    branch=periodic_curve_graph()
    set_periodic!(branch,1,[20],[30],translate_y03)
    set_periodic!(branch,1,[10],[30],translate_y06)
    branch_constraints=model_periodic_constraints(branch)
    @test Int.(getproperty.(branch_constraints,:slave_entity))==[10,20]
    @test Int.(getproperty.(branch_constraints,:master_entity))==[30,30]
    @test branch_constraints[1].reversed
    branch_mesh=mesh_model_surface(branch,1)
    @test validate(branch_mesh).ok
    @test periodic_area(branch_mesh)≈1.0 atol=1e-14
    @test mesh_crc(branch_mesh).sha==
          "c7fe89ace2c0f6bc77c7672eda3379e7938311a2c2dac2f0967e5db81a6fe500"
    for (slave_entity,offset) in ((10,0.6),(20,0.3))
        branch_mapping=model_periodic_nodes(
            branch,branch_mesh,1,slave_entity)
        @test branch_mapping.master_entity==30
        @test length(branch_mapping.slave_nodes)==4
        for (slave,master) in zip(branch_mapping.slave_nodes,
                                  branch_mapping.master_nodes)
            @test Tuple(branch_mesh.coords[:,slave])==
                  (branch_mesh.coords[1,master],
                   branch_mesh.coords[2,master]+offset,
                   branch_mesh.coords[3,master])
        end
    end

    chain=periodic_curve_graph()
    @test set_periodic!(
        chain,1,[20,10],[30,20],translate_y03)===nothing
    chain_constraints=model_periodic_constraints(chain)
    @test Int.(getproperty.(chain_constraints,:slave_entity))==[10,20]
    @test Int.(getproperty.(chain_constraints,:master_entity))==[20,30]
    # Upstream stores cyclic relations — `setMeshMaster` has no cycle check —
    # and serializes every stored pair; only its mesh-time copy starves them.
    @test set_periodic!(chain,1,[30],[10],(
        1.0,0.0,0.0,0.0,
        0.0,1.0,0.0,-0.6,
        0.0,0.0,1.0,0.0,
        0.0,0.0,0.0,1.0))===nothing
    chain_constraints=model_periodic_constraints(chain)
    @test Int.(getproperty.(chain_constraints,:slave_entity))==[10,20,30]
    chain_mesh=mesh_model_surface(chain,1)
    @test validate(chain_mesh).ok
    @test periodic_area(chain_mesh)≈1.0 atol=1e-14
    @test mesh_crc(chain_mesh).sha==
          "571d73e9a7391078d18534f9f8ec369c5aedf50a894a9ee31a038a4577979060"
    chain_projection=model_to_mixed(chain,chain_mesh,1)
    @test validate(chain_projection).ok
    @test length(chain_projection.periodic_links)==9
    @test chain_projection.coords==chain_mesh.coords
    # Point 107 adds a fourth node to every synchronized chain. Curve 10
    # runs right to left, so the closing relation reverses both node lists.
    for (slave_entity,master_entity,offset,y) in
            ((10,20,0.3,0.8),(20,30,0.3,0.5),(30,10,-0.6,0.2))
        chain_mapping=model_periodic_nodes(
            chain,chain_mesh,1,slave_entity)
        @test chain_mapping.master_entity==master_entity
        @test length(chain_mapping.slave_nodes)==length(chain_mapping.master_nodes)==4
        link=only(l for l in chain_projection.periodic_links
                  if l.dim==1 && l.slave_entity==slave_entity)
        @test link.master_entity==master_entity
        @test link.slave_nodes==chain_mapping.slave_nodes
        @test link.master_nodes==chain_mapping.master_nodes
        xs=(0.2,0.425,0.5,0.8)
        for (slave,master,x) in zip(chain_mapping.slave_nodes,
                                    chain_mapping.master_nodes,
                                    master_entity==10 ? reverse(xs) : xs)
            actual=Tuple(chain_mesh.coords[:,slave])
            expected=(chain_mesh.coords[1,master],
                      chain_mesh.coords[2,master]+offset,
                      chain_mesh.coords[3,master])
            @test abs(actual[2]-y)<=1e-15
            @test actual[3]==expected[3]==0.0
            # Native cyclic copies evaluate each midpoint on its own curve.
            # The independent quadratures differ by about 9e-13 in x.
            if x==0.5
                @test abs(actual[1]-x)<=2e-12
                @test abs(actual[1]-expected[1])<=2e-12
                @test abs(actual[2]-expected[2])<=1e-15
            else
                @test actual[1]==expected[1]==x
                @test abs(actual[2]-expected[2])<=1e-15
            end
        end
    end

    inconsistent=periodic_square()
    set_periodic!(inconsistent,1,[2],[4],(
        1.0,1e-4,0.0,1.0,
        0.0,1.0, 0.0,0.0,
        0.0,0.0, 1.0,0.0,
        0.0,0.0, 0.0,1.0);atol=1e-3)
    set_periodic!(inconsistent,1,[3],[1],(
        1.0,0.0,0.0,0.0,
        0.0,1.0,0.0,1.0,
        0.0,0.0,1.0,0.0,
        0.0,0.0,0.0,1.0))
    # Gmsh 4.15.2 projects all copies onto the slave curve. Here the shear
    # displaces every point except y=0, but x must remain exactly 1.
    inconsistent_mesh=mesh_model_surface(inconsistent,1)
    @test validate(inconsistent_mesh).ok
    inconsistent_mapping=model_periodic_nodes(
        inconsistent,inconsistent_mesh,1,2)
    inconsistent_offsets=[
        maximum(abs.(inconsistent_mesh.coords[:,slave] .-
                   ([1.0 1e-4 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0] *
                    inconsistent_mesh.coords[:,master] .+ [1.0,0.0,0.0])))
        for (slave,master) in zip(inconsistent_mapping.slave_nodes,
                                  inconsistent_mapping.master_nodes)]
    @test all(==(1.0),inconsistent_mesh.coords[1,inconsistent_mapping.slave_nodes])
    @test count(>(1e-15),inconsistent_offsets)==4
    @test sort(inconsistent_offsets)≈[0.0,2.5e-5,5e-5,7.5e-5,1e-4] atol=1e-15
    @test maximum(inconsistent_offsets)<=1e-3
    projected=model_to_mixed(inconsistent,inconsistent_mesh,1)
    @test validate(projected).ok
    @test projected.coords==inconsistent_mesh.coords
    shear=only(l for l in projected.periodic_links if l.dim==1 && l.slave_entity==2)
    @test shear.affine==inconsistent_mapping.affine
    @test shear.slave_nodes==inconsistent_mapping.slave_nodes
    @test shear.master_nodes==inconsistent_mapping.master_nodes

    identity=(1.0,0.0,0.0,0.0,
              0.0,1.0,0.0,0.0,
              0.0,0.0,1.0,0.0,
              0.0,0.0,0.0,1.0)
    invalid=periodic_square()
    @test_throws ArgumentError set_periodic!(invalid,2,[2],[4],identity)
    @test_throws ArgumentError set_periodic!(invalid,false,[2],[4],identity)
    @test_throws ArgumentError set_periodic!(invalid,1,Int[],Int[],identity)
    @test_throws ArgumentError set_periodic!(invalid,1,[2],[4,1],identity)
    @test_throws ArgumentError set_periodic!(invalid,1,[2,2],[4,1],identity)
    @test_throws ArgumentError set_periodic!(invalid,1,[2],[9],identity)
    @test_throws ArgumentError set_periodic!(invalid,1,[9],[4],identity)
    @test_throws ArgumentError set_periodic!(invalid,1,[1],[2],identity)
    @test_throws ArgumentError set_periodic!(invalid,1,[2],[4],identity)
    @test_throws ArgumentError set_periodic!(
        invalid,1,[2],[4],zeros(4,4))
    @test_throws ArgumentError set_periodic!(
        invalid,1,[2],[4],identity;atol=true)
    @test_throws ArgumentError set_periodic!(
        invalid,1,[2],[4],identity;atol=-1)
    @test isempty(model_periodic_constraints(invalid))
    @test set_periodic!(invalid,1,[2],[4],(
        1.0,0.0,0.0,1.0,
        0.0,1.0,0.0,0.0,
        0.0,0.0,1.0,0.0,
        0.0,0.0,0.0,1.0))===nothing
    @test_throws ArgumentError set_periodic!(invalid,1,[1],[3],(
        1.0,0.0,0.0,0.0,
        0.0,1.0,0.0,1.0,
        0.0,0.0,1.0,0.0,
        0.0,0.0,0.0,1.0))
    @test length(model_periodic_constraints(invalid))==1

    degenerate=GeoModel()
    for tag in 1:4
        add_point!(degenerate,0,0,0;tag=tag)
    end
    add_line!(degenerate,1,2;tag=1)
    add_line!(degenerate,3,4;tag=2)
    @test_throws ArgumentError set_periodic!(
        degenerate,1,[2],[1],identity)
    @test isempty(model_periodic_constraints(degenerate))
end

@testset "entity model and .geo execution" begin
    m=GeoModel()
    p1=add_point!(m,0,0,0; tag=1, mesh_size=0.5)
    p2=add_point!(m,1,0,0; tag=2, mesh_size=0.5)
    p3=add_point!(m,1,1,0; tag=3, mesh_size=0.5)
    p4=add_point!(m,0,1,0; tag=4, mesh_size=0.5)
    @test (p1,p2,p3,p4)==(1,2,3,4)
    add_line!(m,1,2; tag=1); add_line!(m,2,3; tag=2)
    add_line!(m,3,4; tag=3); add_line!(m,4,1; tag=4)
    add_curve_loop!(m,[1,2,3,4]; tag=1)
    add_plane_surface!(m,[1]; tag=1)
    add_physical_group!(m,2,[1]; tag=10, name="front")
    surf=mesh_model_surface(m,1)
    @test validate(surf).ok
    @test ntris(surf)>0
    area=0.0
    for t in 1:ntris(surf)
        a=node(surf,surf.tris[1,t]); b=node(surf,surf.tris[2,t]); c=node(surf,surf.tris[3,t])
        area+=abs((b[1]-a[1])*(c[2]-a[2])-(c[1]-a[1])*(b[2]-a[2]))/2
    end
    @test area≈1.0 atol=1e-12
    @test_throws ArgumentError add_line!(m,1,1)
    @test_throws ArgumentError mesh_model_surface(m,99)

    box=GeoModel()
    add_box!(box,0,0,0,2,1,1; tag=1)
    vol=mesh_model_volume(box,1)
    @test validate(vol).ok
    @test ntets(vol)>0
    V=sum(tet_volume(node(vol,vol.tets[1,t]),node(vol,vol.tets[2,t]),
                     node(vol,vol.tets[3,t]),node(vol,vol.tets[4,t])) for t in 1:ntets(vol))
    @test V≈2.0 atol=1e-12

    geo=mktemp() do path,io
        write(io, """
            Point(1) = {0, 0, 0, 0.5};
            Point(2) = {1, 0, 0, 0.5};
            Point(3) = {1, 1, 0, 0.5};
            Point(4) = {0, 1, 0, 0.5};
            Line(1) = {1, 2};
            Line(2) = {2, 3};
            Line(3) = {3, 4};
            Line(4) = {4, 1};
            Line Loop(1) = {1, 2, 3, 4};
            Plane Surface(1) = {1};
            Physical Surface("front", 10) = {1};
            """)
        close(io)
        execute_geo(path; mesh_dim=2)
    end
    @test geo.mesh!==nothing
    @test validate(geo.mesh).ok
    @test ntris(geo.mesh)>0
    @test_throws ArgumentError execute_geo("/no/such/file.geo")
    @test_throws ArgumentError import_step("part.step")
    @test_throws ArgumentError import_iges("part.iges")

    cyl=GeoModel()
    add_cylinder!(cyl,0,0,0,0,0,2,1; tag=1)
    cvol=mesh_model_volume(cyl,1)
    @test validate(cvol).ok
    @test ntets(cvol)>0
    CV=sum(tet_volume(node(cvol,cvol.tets[1,t]),node(cvol,cvol.tets[2,t]),
                      node(cvol,cvol.tets[3,t]),node(cvol,cvol.tets[4,t]))
           for t in 1:ntets(cvol))
    @test CV≈0.5*24*sin(2π/24)*2 atol=1e-12

    sph=GeoModel()
    add_sphere!(sph,0,0,0,1; tag=1)
    svol=mesh_model_volume(sph,1)
    @test validate(svol).ok
    @test ntets(svol)>0

    bool=GeoModel()
    add_box!(bool,0,0,0,2,1,1; tag=1)
    add_box!(bool,0,0,0,1,1,1; tag=2)
    boolean_volumes!(bool,:difference,1,2; tag=3)
    bvol=mesh_model_volume(bool,3)
    @test validate(bvol).ok
    @test ntets(bvol)>0
    BV=sum(tet_volume(node(bvol,bvol.tets[1,t]),node(bvol,bvol.tets[2,t]),
                      node(bvol,bvol.tets[3,t]),node(bvol,bvol.tets[4,t]))
           for t in 1:ntets(bvol))
    @test BV≈1.0 atol=1e-12

    cylgeo=mktemp() do path,io
        write(io, """
            SetFactory("OpenCASCADE");
            Cylinder(1) = {0, 0, 0, 0, 0, 2, 1};
            """)
        close(io)
        execute_geo(path; mesh_dim=3)
    end
    @test cylgeo.mesh!==nothing
    @test validate(cylgeo.mesh).ok
    @test ntets(cylgeo.mesh)>0
    CG=sum(tet_volume(node(cylgeo.mesh,cylgeo.mesh.tets[1,t]),
                      node(cylgeo.mesh,cylgeo.mesh.tets[2,t]),
                      node(cylgeo.mesh,cylgeo.mesh.tets[3,t]),
                      node(cylgeo.mesh,cylgeo.mesh.tets[4,t]))
           for t in 1:ntets(cylgeo.mesh))
    # The OCC factory grades the rims by model size (19 segments each
    # in Gmsh 4.15.2). The barrel has additional nodes on the cylinder
    # between the caps, so the mesh volume depends on its triangulation.
    cm=cylgeo.mesh
    @test Tessella.Model.model_bounding_box(cylgeo.model,3,1)==
          (-1.0,-1.0,0.0,1.0,1.0,2.0)
    for z in (0.0,2.0)
        on_cap(i)=abs(cm.coords[3,i]-z)<=1e-12
        @test count(edge->all(on_cap,edge),eachcol(cm.segs))==19
        cap_area=sum(Tessella.MeshTypes.triangle_area(
                         node(cm,a),node(cm,b),node(cm,c))
                     for (a,b,c) in eachcol(cm.tris) if all(on_cap,(a,b,c)))
        @test cap_area≈0.5*19*sin(2π/19) atol=1e-12
    end
    # Independently integrate the emitted shell by joining every triangle
    # to the center. This catches gaps or overlapping tetrahedra.
    shell_volume=sum(tet_volume((0.0,0.0,1.0),node(cm,a),node(cm,b),node(cm,c))
                     for (a,b,c) in eachcol(cm.tris))
    @test CG≈shell_volume atol=1e-12
    @test 19*sin(2π/19)<CG<2π

    boolgeo=mktemp() do path,io
        write(io, """
            SetFactory("OpenCASCADE");
            Box(1) = {
              0, 0, 0, 2, 1, 1
            };
            Box(2) = {0, 0, 0, 1, 1, 1};
            BooleanDifference(3) = { Volume{1}; Delete; }{ Volume{2}; Delete; };
            """)
        close(io)
        execute_geo(path; mesh_dim=3)
    end
    @test length(boolgeo.model.volumes)==1
    @test validate(boolgeo.mesh).ok
    @test ntets(boolgeo.mesh)>0
    BG=sum(tet_volume(node(boolgeo.mesh,boolgeo.mesh.tets[1,t]),
                      node(boolgeo.mesh,boolgeo.mesh.tets[2,t]),
                      node(boolgeo.mesh,boolgeo.mesh.tets[3,t]),
                      node(boolgeo.mesh,boolgeo.mesh.tets[4,t]))
           for t in 1:ntets(boolgeo.mesh))
    @test BG≈1.0 atol=1e-12

    shifted=mktemp() do path,io
        write(io, """
            SetFactory("OpenCASCADE");
            Box(1) = {0, 0, 0, 1, 1, 1};
            Translate {2, 0, 0} { Volume{1}; }
            """)
        close(io)
        execute_geo(path; mesh_dim=3)
    end
    @test validate(shifted.mesh).ok
    xs=(shifted.mesh.coords[1,i] for i in 1:size(shifted.mesh.coords,2))
    @test minimum(xs)≈2.0 atol=1e-12
    @test maximum(xs)≈3.0 atol=1e-12
    SV=sum(tet_volume(node(shifted.mesh,shifted.mesh.tets[1,t]),
                      node(shifted.mesh,shifted.mesh.tets[2,t]),
                      node(shifted.mesh,shifted.mesh.tets[3,t]),
                      node(shifted.mesh,shifted.mesh.tets[4,t]))
           for t in 1:ntets(shifted.mesh))
    @test SV≈1.0 atol=1e-12

    selective=mktemp() do path,io
        write(io, """
            SetFactory("OpenCASCADE");
            /* A block comment is lexical whitespace. */
            Box(1) = {0, 0, 0, 1, 1, 1};
            Box(2) = {0.5, 0, 0, 1, 1, 1};
            BooleanUnion(3) = { Volume{1}; Delete; }{ Volume{2}; };
            """)
        close(io)
        execute_geo(path)
    end
    @test sort!(collect(keys(selective.model.volumes)))==[2,3]
    mktemp() do path,io
        write(io,"""
            SetFactory("OpenCASCADE");
            Box(1) = {0, 0, 0, 1, 1, 1};
            Box(2) = {0.5, 0, 0, 1, 1, 1};
            BooleanUnion(3) = { Volume{1}; Remove; }{ Volume{2}; };
            """)
        close(io)
        # A failed statement is an `Error   :` diagnostic upstream —
        # execution continues to the end of the file.
        @test !isempty(execute_geo(path).errors)
    end

    mktemp() do path,io
        write(io, "SetFactory(\"OpenCASCADE\");\nBox(1) = {0, 0, 0, 1, 1, 1};\nBox(2) = {2, 0, 0, 1, 1, 1};\n")
        close(io)
        # Multiple remaining volumes merge like a `Mesh 3` statement.
        merged=execute_geo(path; mesh_dim=3)
        @test validate(merged.mesh).ok
        @test ntets(merged.mesh)>0
        @test_throws ArgumentError execute_geo(path; mesh_dim=false)
        @test_throws ArgumentError execute_geo(path; mesh_dim=big(2)^100)
    end
    mktemp() do path,io
        write(io, "Extrude {0, 0, 1} { Surface{1}; };\n")
        close(io)
        # `Surface{1}` inside an extrude list is a grammar reject upstream —
        # recoverable `syntax error (;)`, execution continues.
        exec=execute_geo(path)
        @test exec.errors==["syntax error (;)"]
    end
    mktemp() do path,io
        # Gmsh 4.15.2 reports the open comment and keeps the statements
        # before it (`gmsh -0`); the API raises it under AbortOnError = 2.
        write(io,"Point(1) = {0, 0, 0, 1};\n/* unterminated\nPoint(2) = {1, 0, 0, 1};\n"); close(io)
        exec=execute_geo(path)
        @test exec.errors==["End of file in commented region"]
        @test sort!(collect(keys(exec.model.points)))==[1]
    end
    mktemp() do path,io
        write(io,"Point(1) = {0, 0, 0, 1}};\nPoint(2) = {1, 0, 0, 1};\n")
        close(io)
        # The stray `}` mid-production is an upstream `error tEND` abandon:
        # `syntax error (})` and the incomplete statement has no side
        # effects — later statements still run.
        exec=execute_geo(path)
        @test exec.errors==["syntax error (})"]
        @test !haskey(exec.model.points,1)
        @test haskey(exec.model.points,2)
    end

    hole=GeoModel()
    add_point!(hole,0,0,0; tag=1, mesh_size=0.5)
    add_point!(hole,1,0,0; tag=2, mesh_size=0.5)
    add_point!(hole,1,1,0; tag=3, mesh_size=0.5)
    add_point!(hole,0,1,0; tag=4, mesh_size=0.5)
    add_point!(hole,0.25,0.25,0; tag=5, mesh_size=0.5)
    add_point!(hole,0.75,0.25,0; tag=6, mesh_size=0.5)
    add_point!(hole,0.75,0.75,0; tag=7, mesh_size=0.5)
    add_point!(hole,0.25,0.75,0; tag=8, mesh_size=0.5)
    add_line!(hole,1,2; tag=1); add_line!(hole,2,3; tag=2)
    add_line!(hole,3,4; tag=3); add_line!(hole,4,1; tag=4)
    add_line!(hole,5,6; tag=5); add_line!(hole,6,7; tag=6)
    add_line!(hole,7,8; tag=7); add_line!(hole,8,5; tag=8)
    add_curve_loop!(hole,[1,2,3,4]; tag=1)
    add_curve_loop!(hole,[5,6,7,8]; tag=2)
    add_plane_surface!(hole,[1,2]; tag=1)
    hmesh=mesh_model_surface(hole,1)
    @test validate(hmesh).ok
    harea=sum(abs((node(hmesh,hmesh.tris[2,t])[1]-node(hmesh,hmesh.tris[1,t])[1])*
                  (node(hmesh,hmesh.tris[3,t])[2]-node(hmesh,hmesh.tris[1,t])[2])-
                  (node(hmesh,hmesh.tris[3,t])[1]-node(hmesh,hmesh.tris[1,t])[1])*
                  (node(hmesh,hmesh.tris[2,t])[2]-node(hmesh,hmesh.tris[1,t])[2]))/2
              for t in 1:ntris(hmesh))
    @test harea≈0.75 atol=1e-12

    emb=GeoModel()
    add_point!(emb,0,0,0; tag=1, mesh_size=0.5)
    add_point!(emb,1,0,0; tag=2, mesh_size=0.5)
    add_point!(emb,1,1,0; tag=3, mesh_size=0.5)
    add_point!(emb,0,1,0; tag=4, mesh_size=0.5)
    add_point!(emb,0.5,0.5,0; tag=5, mesh_size=0.25)
    add_line!(emb,1,2; tag=1); add_line!(emb,2,3; tag=2)
    add_line!(emb,3,4; tag=3); add_line!(emb,4,1; tag=4)
    add_curve_loop!(emb,[1,2,3,4]; tag=1)
    add_plane_surface!(emb,[1]; tag=1)
    embed!(emb,0,[5],2,1)
    emesh=mesh_model_surface(emb,1)
    @test validate(emesh).ok
    # Gmsh 4.15.2 also produces 16 triangles with the same connectivity
    # up to a half turn of the square. The native node order fixes the SHA.
    @test (nnodes(emesh),ntris(emesh))==(13,16)
    @test mesh_crc(emesh).sha==
          "3cd4d59bfba6a05ea54109c39231ed3dee71f20ba4a7baf46c214566fba89fa3"
    center=only(i for i in 1:nnodes(emesh) if node(emesh,i)==(0.5,0.5,0.0))
    @test count(==(center),emesh.tris)==6
    for x in (0.25,0.75), y in (0.25,0.75)
        @test count(i->hypot(emesh.coords[1,i]-x,emesh.coords[2,i]-y,
                             emesh.coords[3,i])<=1e-10,1:nnodes(emesh))==1
    end
    earea=sum(abs((node(emesh,emesh.tris[2,t])[1]-node(emesh,emesh.tris[1,t])[1])*
                  (node(emesh,emesh.tris[3,t])[2]-node(emesh,emesh.tris[1,t])[2])-
                  (node(emesh,emesh.tris[3,t])[1]-node(emesh,emesh.tris[1,t])[1])*
                  (node(emesh,emesh.tris[2,t])[2]-node(emesh,emesh.tris[1,t])[2]))/2
              for t in 1:ntris(emesh))
    @test earea≈1.0 atol=1e-12
    outside=GeoModel()
    add_point!(outside,0,0,0; tag=1, mesh_size=0.5)
    add_point!(outside,1,0,0; tag=2, mesh_size=0.5)
    add_point!(outside,1,1,0; tag=3, mesh_size=0.5)
    add_point!(outside,0,1,0; tag=4, mesh_size=0.5)
    add_point!(outside,2,2,0; tag=5, mesh_size=0.5)
    add_line!(outside,1,2; tag=1); add_line!(outside,2,3; tag=2)
    add_line!(outside,3,4; tag=3); add_line!(outside,4,1; tag=4)
    add_curve_loop!(outside,[1,2,3,4]; tag=1)
    add_plane_surface!(outside,[1]; tag=1)
    embed!(outside,0,[5],2,1)
    @test_throws Exception mesh_model_surface(outside,1)

    cone=GeoModel()
    add_cone!(cone,0,0,0,0,0,2,1,0.5; tag=1)
    conevol=mesh_model_volume(cone,1)
    @test validate(conevol).ok
    @test ntets(conevol)>0
    nθ=24
    expected=0.5*nθ*sin(2π/nθ)*2*(1+0.5+0.25)/3
    CEV=sum(tet_volume(node(conevol,conevol.tets[1,t]),node(conevol,conevol.tets[2,t]),
                       node(conevol,conevol.tets[3,t]),node(conevol,conevol.tets[4,t]))
            for t in 1:ntets(conevol))
    @test CEV≈expected rtol=1e-12

    dilated=GeoModel()
    add_box!(dilated,0,0,0,1,1,1; tag=1)
    dilate_volume!(dilated,1,(0,0,0),2)
    dvol=mesh_model_volume(dilated,1)
    DV=sum(tet_volume(node(dvol,dvol.tets[1,t]),node(dvol,dvol.tets[2,t]),
                      node(dvol,dvol.tets[3,t]),node(dvol,dvol.tets[4,t]))
           for t in 1:ntets(dvol))
    @test DV≈8.0 atol=1e-12

    rotated=GeoModel()
    add_box!(rotated,0,0,0,1,1,1; tag=1)
    rotate_volume!(rotated,1,(0,0,1),(0,0,0),π/2)
    rvol=mesh_model_volume(rotated,1)
    RV=sum(tet_volume(node(rvol,rvol.tets[1,t]),node(rvol,rvol.tets[2,t]),
                      node(rvol,rvol.tets[3,t]),node(rvol,rvol.tets[4,t]))
           for t in 1:ntets(rvol))
    @test RV≈1.0 atol=1e-12
    rx=(rvol.coords[1,i] for i in 1:nnodes(rvol))
    ry=(rvol.coords[2,i] for i in 1:nnodes(rvol))
    @test minimum(rx)≈-1.0 atol=1e-12
    @test maximum(rx)≈0.0 atol=1e-12
    @test minimum(ry)≈0.0 atol=1e-12
    @test maximum(ry)≈1.0 atol=1e-12

    xform=mktemp() do path,io
        write(io, """
            SetFactory("OpenCASCADE");
            Box(1) = {0, 0, 0, 1, 1, 1};
            Dilate {{0, 0, 0}, 2} { Volume{1}; }
            Rotate {{0, 0, 1}, {0, 0, 0}, $(π/2)} { Volume{1}; }
            """)
        close(io)
        execute_geo(path; mesh_dim=3)
    end
    @test validate(xform.mesh).ok
    XV=sum(tet_volume(node(xform.mesh,xform.mesh.tets[1,t]),
                      node(xform.mesh,xform.mesh.tets[2,t]),
                      node(xform.mesh,xform.mesh.tets[3,t]),
                      node(xform.mesh,xform.mesh.tets[4,t]))
           for t in 1:ntets(xform.mesh))
    @test XV≈8.0 atol=1e-12

    embedgeo=mktemp() do path,io
        write(io, """
            Point(1) = {0, 0, 0, 0.5};
            Point(2) = {1, 0, 0, 0.5};
            Point(3) = {1, 1, 0, 0.5};
            Point(4) = {0, 1, 0, 0.5};
            Point(5) = {0.5, 0.5, 0, 0.5};
            Line(1) = {1, 2};
            Line(2) = {2, 3};
            Line(3) = {3, 4};
            Line(4) = {4, 1};
            Line Loop(1) = {1, 2, 3, 4};
            Plane Surface(1) = {1};
            Point{5} In Surface{1};
            """)
        close(io)
        execute_geo(path; mesh_dim=2)
    end
    @test any(i->hypot(embedgeo.mesh.coords[1,i]-0.5,embedgeo.mesh.coords[2,i]-0.5)<=1e-12,
              1:nnodes(embedgeo.mesh))

    lineemb=GeoModel()
    add_point!(lineemb,0,0,0; tag=1, mesh_size=0.5)
    add_point!(lineemb,1,0,0; tag=2, mesh_size=0.5)
    add_point!(lineemb,1,1,0; tag=3, mesh_size=0.5)
    add_point!(lineemb,0,1,0; tag=4, mesh_size=0.5)
    add_point!(lineemb,0.25,0.5,0; tag=5, mesh_size=0.5)
    add_point!(lineemb,0.75,0.5,0; tag=6, mesh_size=0.5)
    add_line!(lineemb,1,2; tag=1); add_line!(lineemb,2,3; tag=2)
    add_line!(lineemb,3,4; tag=3); add_line!(lineemb,4,1; tag=4)
    add_line!(lineemb,5,6; tag=5)
    add_curve_loop!(lineemb,[1,2,3,4]; tag=1)
    add_plane_surface!(lineemb,[1]; tag=1)
    embed!(lineemb,1,[5],2,1)
    lmesh=mesh_model_surface(lineemb,1)
    @test validate(lmesh).ok
    larea=sum(abs((node(lmesh,lmesh.tris[2,t])[1]-node(lmesh,lmesh.tris[1,t])[1])*
                  (node(lmesh,lmesh.tris[3,t])[2]-node(lmesh,lmesh.tris[1,t])[2])-
                  (node(lmesh,lmesh.tris[3,t])[1]-node(lmesh,lmesh.tris[1,t])[1])*
                  (node(lmesh,lmesh.tris[2,t])[2]-node(lmesh,lmesh.tris[1,t])[2]))/2
              for t in 1:ntris(lmesh))
    @test larea≈1.0 atol=1e-12
    @test Tessella.Model._segment_chain3(lmesh,(0.25,0.5,0.0),(0.75,0.5,0.0),
        Tessella.Model._model_projection_triangle_edges(lmesh))!==nothing

    volpt=GeoModel()
    add_box!(volpt,0,0,0,1,1,1; tag=1)
    add_point!(volpt,0.2,0.3,0.4; tag=10)
    embed!(volpt,0,[10],3,1)
    vmesh=mesh_model_volume(volpt,1)
    @test validate(vmesh).ok
    @test ntets(vmesh)>0
    VV=sum(tet_volume(node(vmesh,vmesh.tets[1,t]),node(vmesh,vmesh.tets[2,t]),
                      node(vmesh,vmesh.tets[3,t]),node(vmesh,vmesh.tets[4,t]))
           for t in 1:ntets(vmesh))
    @test VV≈1.0 atol=1e-12
    @test any(i->hypot(vmesh.coords[1,i]-0.2,vmesh.coords[2,i]-0.3,vmesh.coords[3,i]-0.4)<=1e-12,
              1:nnodes(vmesh))

    linegeo=mktemp() do path,io
        write(io, """
            Point(1) = {0, 0, 0, 0.5};
            Point(2) = {1, 0, 0, 0.5};
            Point(3) = {1, 1, 0, 0.5};
            Point(4) = {0, 1, 0, 0.5};
            Point(5) = {0.25, 0.5, 0, 0.5};
            Point(6) = {0.75, 0.5, 0, 0.5};
            Line(1) = {1, 2};
            Line(2) = {2, 3};
            Line(3) = {3, 4};
            Line(4) = {4, 1};
            Line(5) = {5, 6};
            Line Loop(1) = {1, 2, 3, 4};
            Plane Surface(1) = {1};
            Line{5} In Surface{1};
            """)
        close(io)
        execute_geo(path; mesh_dim=2)
    end
    @test Tessella.Model._segment_chain3(linegeo.mesh,(0.25,0.5,0.0),(0.75,0.5,0.0),
        Tessella.Model._model_projection_triangle_edges(linegeo.mesh))!==nothing
    lgarea=sum(abs((node(linegeo.mesh,linegeo.mesh.tris[2,t])[1]-node(linegeo.mesh,linegeo.mesh.tris[1,t])[1])*
                   (node(linegeo.mesh,linegeo.mesh.tris[3,t])[2]-node(linegeo.mesh,linegeo.mesh.tris[1,t])[2])-
                   (node(linegeo.mesh,linegeo.mesh.tris[3,t])[1]-node(linegeo.mesh,linegeo.mesh.tris[1,t])[1])*
                   (node(linegeo.mesh,linegeo.mesh.tris[2,t])[2]-node(linegeo.mesh,linegeo.mesh.tris[1,t])[2]))/2
               for t in 1:ntris(linegeo.mesh))
    @test lgarea≈1.0 atol=1e-12

    volgeo=mktemp() do path,io
        write(io, """
            SetFactory("OpenCASCADE");
            Box(1) = {0, 0, 0, 1, 1, 1};
            Point(10) = {0.2, 0.3, 0.4, 0.5};
            Point{10} In Volume{1};
            """)
        close(io)
        execute_geo(path; mesh_dim=3)
    end
    @test any(i->hypot(volgeo.mesh.coords[1,i]-0.2,volgeo.mesh.coords[2,i]-0.3,
                       volgeo.mesh.coords[3,i]-0.4)<=1e-12, 1:nnodes(volgeo.mesh))
    VG=sum(tet_volume(node(volgeo.mesh,volgeo.mesh.tets[1,t]),
                      node(volgeo.mesh,volgeo.mesh.tets[2,t]),
                      node(volgeo.mesh,volgeo.mesh.tets[3,t]),
                      node(volgeo.mesh,volgeo.mesh.tets[4,t]))
           for t in 1:ntets(volgeo.mesh))
    @test VG≈1.0 atol=1e-12

    linevol=GeoModel()
    add_box!(linevol,0,0,0,1,1,1; tag=1)
    add_point!(linevol,0.2,0.3,0.4; tag=10)
    add_point!(linevol,0.7,0.6,0.5; tag=11)
    add_line!(linevol,10,11; tag=13)
    embed!(linevol,1,[13],3,1)
    lv=mesh_model_volume(linevol,1)
    @test validate(lv).ok
    @test ntets(lv)>0
    LV=sum(tet_volume(node(lv,lv.tets[1,t]),node(lv,lv.tets[2,t]),
                      node(lv,lv.tets[3,t]),node(lv,lv.tets[4,t]))
           for t in 1:ntets(lv))
    @test LV≈1.0 atol=1e-12
    @test Tessella.Mesh3D.mesh_covers_segment3(lv,(0.2,0.3,0.4),(0.7,0.6,0.5))

    sheet=GeoModel()
    add_box!(sheet,0,0,0,1,1,1; tag=1)
    add_point!(sheet,0.2,0.2,0.5; tag=10)
    add_point!(sheet,0.8,0.2,0.5; tag=11)
    add_point!(sheet,0.5,0.8,0.5; tag=12)
    add_line!(sheet,10,11; tag=13); add_line!(sheet,11,12; tag=14); add_line!(sheet,12,10; tag=15)
    add_curve_loop!(sheet,[13,14,15]; tag=7)
    add_plane_surface!(sheet,[7]; tag=7)
    embed!(sheet,2,[7],3,1)
    sv=mesh_model_volume(sheet,1)
    @test validate(sv).ok
    @test ntets(sv)>0
    SV=sum(tet_volume(node(sv,sv.tets[1,t]),node(sv,sv.tets[2,t]),
                      node(sv,sv.tets[3,t]),node(sv,sv.tets[4,t]))
           for t in 1:ntets(sv))
    @test SV≈1.0 atol=1e-12
    @test Tessella.Mesh3D.mesh_covers_triangle3(sv,(0.2,0.2,0.5),(0.8,0.2,0.5),(0.5,0.8,0.5))

    sheetgeo=mktemp() do path,io
        write(io, """
            SetFactory("OpenCASCADE");
            Box(1) = {0, 0, 0, 1, 1, 1};
            Point(10) = {0.2, 0.2, 0.5, 0.5};
            Point(11) = {0.8, 0.2, 0.5, 0.5};
            Point(12) = {0.5, 0.8, 0.5, 0.5};
            Line(13) = {10, 11};
            Line(14) = {11, 12};
            Line(15) = {12, 10};
            Line Loop(7) = {13, 14, 15};
            Plane Surface(7) = {7};
            Surface{7} In Volume{1};
            """)
        close(io)
        execute_geo(path; mesh_dim=3)
    end
    @test validate(sheetgeo.mesh).ok
    @test Tessella.Mesh3D.mesh_covers_triangle3(sheetgeo.mesh,(0.2,0.2,0.5),(0.8,0.2,0.5),(0.5,0.8,0.5))
    SG=sum(tet_volume(node(sheetgeo.mesh,sheetgeo.mesh.tets[1,t]),
                      node(sheetgeo.mesh,sheetgeo.mesh.tets[2,t]),
                      node(sheetgeo.mesh,sheetgeo.mesh.tets[3,t]),
                      node(sheetgeo.mesh,sheetgeo.mesh.tets[4,t]))
           for t in 1:ntets(sheetgeo.mesh))
    @test SG≈1.0 atol=1e-12

    function entity_line_cells(mixed,curve)
        cells=NTuple{2,Int32}[]
        for (block,cell_entities) in zip(mixed.blocks,mixed.elementary_entities)
            block.msh==1 || continue
            for cell in 1:size(block.nodes,2)
                cell_entities[cell]==curve || continue
                a,b=block.nodes[1,cell],block.nodes[2,cell]
                push!(cells,a<b ? (a,b) : (b,a))
            end
        end
        return cells
    end

    # A curved curve embedded directly in a volume seeds its whole stored
    # 1-D discretization and recovers each link as a straight-chord
    # tetrahedral edge chain (upstream `restoreEmbeddedEdges`).
    arcvol=GeoModel()
    add_box!(arcvol,0,0,0,1,1,1; tag=1)
    add_point!(arcvol,0.4,0.5,0.45; tag=11)
    add_point!(arcvol,0.5,0.5,0.55; tag=12)
    add_point!(arcvol,0.6,0.5,0.45; tag=13)
    add_circle_arc!(arcvol,11,12,13; tag=100)
    embed!(arcvol,1,[100],3,1)
    av=mesh_model_volume(arcvol,1)
    @test validate(av).ok
    avm=model_to_mixed(arcvol,av,3,1)
    @test validate(avm).ok
    avcells=entity_line_cells(avm,100)
    @test length(avcells)>1
    @test length(avcells)==length(unique(avcells))

    # A closed spline shares its first/last model point: the chain wraps
    # back to the shared vertex and no point maps to two mesh nodes.
    closedvol=GeoModel()
    add_box!(closedvol,0,0,0,1,1,1; tag=1)
    for (tag,x,y) in ((30,0.4,0.4),(31,0.6,0.4),(32,0.6,0.6),(33,0.4,0.6))
        add_point!(closedvol,x,y,0.5; tag=tag)
    end
    add_spline!(closedvol,[30,31,32,33,30]; tag=20)
    embed!(closedvol,1,[20],3,1)
    cv=mesh_model_volume(closedvol,1)
    @test validate(cv).ok
    cvm=model_to_mixed(closedvol,cv,3,1)
    @test validate(cvm).ok
    cvcells=entity_line_cells(cvm,20)
    @test length(cvcells)>2
    @test length(cvcells)==length(unique(cvcells))

    # A self-overlapping closed spline traverses one tetrahedral edge from
    # both parametric links — it still projects as a single element.
    overlapvol=GeoModel()
    add_box!(overlapvol,0,0,0,1,1,1; tag=1)
    for (tag,x,y) in ((30,0.3,0.5),(31,0.5,0.7),(32,0.7,0.5),(33,0.5,0.3))
        add_point!(overlapvol,x,y,0.5; tag=tag)
    end
    add_spline!(overlapvol,[30,31,32,33,30]; tag=20)
    embed!(overlapvol,1,[20],3,1)
    ov=mesh_model_volume(overlapvol,1)
    @test validate(ov).ok
    ovm=model_to_mixed(overlapvol,ov,3,1)
    @test validate(ovm).ok
    ovcells=entity_line_cells(ovm,20)
    @test length(ovcells)==length(unique(ovcells))

    # A curved curve nested in a surface embedded in a volume: the sheet's
    # own face edges carry the nested chain.
    nestvol=GeoModel()
    add_box!(nestvol,0,0,0,1,1,1; tag=1)
    add_point!(nestvol,0.2,0.2,0.5; tag=10)
    add_point!(nestvol,0.8,0.2,0.5; tag=11)
    add_point!(nestvol,0.5,0.8,0.5; tag=12)
    add_line!(nestvol,10,11; tag=13)
    add_line!(nestvol,11,12; tag=14)
    add_line!(nestvol,12,10; tag=15)
    add_curve_loop!(nestvol,[13,14,15]; tag=7)
    add_plane_surface!(nestvol,[7]; tag=7)
    add_point!(nestvol,0.4,0.4,0.5; tag=30)
    add_point!(nestvol,0.5,0.45,0.5; tag=31)
    add_point!(nestvol,0.6,0.4,0.5; tag=32)
    add_circle_arc!(nestvol,30,31,32; tag=20)
    embed!(nestvol,1,[20],2,7)
    embed!(nestvol,2,[7],3,1)
    nv=mesh_model_volume(nestvol,1)
    @test validate(nv).ok
    nvm=model_to_mixed(nestvol,nv,3,1)
    @test validate(nvm).ok
    nvcells=entity_line_cells(nvm,20)
    @test length(nvcells)==length(unique(nvcells))

    # A closed spline nested in an embedded surface: the wraparound link
    # closes through the shared vertex inside the sheet complex.
    nestclosed=GeoModel()
    add_box!(nestclosed,0,0,0,1,1,1; tag=1)
    add_point!(nestclosed,0.2,0.2,0.5; tag=10)
    add_point!(nestclosed,0.8,0.2,0.5; tag=11)
    add_point!(nestclosed,0.5,0.8,0.5; tag=12)
    add_line!(nestclosed,10,11; tag=13)
    add_line!(nestclosed,11,12; tag=14)
    add_line!(nestclosed,12,10; tag=15)
    add_curve_loop!(nestclosed,[13,14,15]; tag=7)
    add_plane_surface!(nestclosed,[7]; tag=7)
    add_point!(nestclosed,0.5,0.35,0.5; tag=30)
    add_point!(nestclosed,0.58,0.42,0.5; tag=31)
    add_point!(nestclosed,0.5,0.5,0.5; tag=32)
    add_point!(nestclosed,0.42,0.42,0.5; tag=33)
    add_spline!(nestclosed,[30,31,32,33,30]; tag=20)
    embed!(nestclosed,1,[20],2,7)
    embed!(nestclosed,2,[7],3,1)
    ncv=mesh_model_volume(nestclosed,1)
    @test validate(ncv).ok
    ncvm=model_to_mixed(nestclosed,ncv,3,1)
    @test validate(ncvm).ok
    ncvmcells=entity_line_cells(ncvm,20)
    @test length(ncvmcells)==length(unique(ncvmcells))

    # The .geo `Curve In Volume` statement routes through the same path.
    curvevolgeo=mktemp() do path,io
        write(io, """
            SetFactory("OpenCASCADE");
            Box(1) = {0, 0, 0, 1, 1, 1};
            Point(11) = {0.4, 0.5, 0.45, 0.3};
            Point(12) = {0.5, 0.5, 0.55, 0.3};
            Point(13) = {0.6, 0.5, 0.45, 0.3};
            Circle(100) = {11, 12, 13};
            Curve{100} In Volume{1};
            """)
        close(io)
        execute_geo(path; mesh_dim=3)
    end
    @test validate(curvevolgeo.mesh).ok
    curvemixed=model_to_mixed(curvevolgeo.model,
        geo_entity_mesh(curvevolgeo,3,1),3,1)
    @test validate(curvemixed).ok
end
