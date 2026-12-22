using Test
using Tessella
using Tessella.MeshTypes: Mesh, nnodes, ntris

function _periodic_projection_fixture()
    model=GeoModel()
    for (tag,(x,y)) in enumerate(((0.0,0.0),(1.0,0.0),
                                  (1.0,1.0),(0.0,1.0)))
        add_point!(model,x,y,0;tag=tag,mesh_size=0.5)
    end
    for (tag,(first_point,last_point)) in
        enumerate(((1,2),(2,3),(3,4),(4,1)))
        add_line!(model,first_point,last_point;tag=tag)
    end
    add_curve_loop!(model,[1,2,3,4];tag=1)
    add_plane_surface!(model,[1];tag=1)
    add_physical_group!(model,0,[1,2,3,4];tag=11,name="corners")
    add_physical_group!(model,1,[1,2,3,4];tag=12,name="walls")
    add_physical_group!(model,2,[1];tag=13,name="domain")
    add_physical_group!(model,2,[1];tag=14,name="domain_alias")
    affine=(1.0,0.0,0.0,1.0,
            0.0,1.0,0.0,0.0,
            0.0,0.0,1.0,0.0,
            0.0,0.0,0.0,1.0)
    set_periodic!(model,1,[2],[4],affine)
    return model,mesh_model_surface(model,1)
end

function _holed_projection_fixture()
    model=GeoModel()
    coordinates=((0.0,0.0),(1.0,0.0),(1.0,1.0),(0.0,1.0),
                 (0.25,0.25),(0.75,0.25),(0.75,0.75),(0.25,0.75))
    for (tag,(x,y)) in enumerate(coordinates)
        add_point!(model,x,y,0;tag=tag,mesh_size=0.5)
    end
    endpoints=((1,2),(2,3),(3,4),(4,1),
               (5,6),(6,7),(7,8),(8,5))
    for (tag,(first_point,last_point)) in enumerate(endpoints)
        add_line!(model,first_point,last_point;tag=tag)
    end
    add_curve_loop!(model,[1,2,3,4];tag=1)
    add_curve_loop!(model,[5,6,7,8];tag=2)
    add_plane_surface!(model,[1,2];tag=1)
    add_physical_group!(model,1,[5,6,7,8];tag=22,name="hole")
    add_physical_group!(model,2,[1];tag=23,name="domain")
    return model,mesh_model_surface(model,1)
end

function _embedded_projection_model()
    model=GeoModel()
    coordinates=((0.0,0.0),(1.0,0.0),(1.0,1.0),(0.0,1.0),
                 (0.25,0.5),(0.75,0.5),(0.5,0.5))
    for (tag,(x,y)) in enumerate(coordinates)
        add_point!(model,x,y,0;tag=tag,mesh_size=0.5)
    end
    for (tag,(first_point,last_point)) in enumerate(
            ((1,2),(2,3),(3,4),(4,1),(5,6)))
        add_line!(model,first_point,last_point;tag=tag)
    end
    add_curve_loop!(model,[1,2,3,4];tag=1)
    add_plane_surface!(model,[1];tag=1)
    embed!(model,0,[7],2,1)
    embed!(model,1,[5],2,1)
    add_physical_group!(model,0,[5,6,7];tag=31,name="embedded points")
    add_physical_group!(model,1,[5];tag=32,name="embedded line")
    add_physical_group!(model,2,[1];tag=33,name="domain")
    return model
end

function _embedded_periodic_model()
    model=_embedded_projection_model()
    add_point!(model,0.25,0.75,0;tag=8,mesh_size=0.5)
    add_point!(model,0.75,0.75,0;tag=9,mesh_size=0.5)
    add_line!(model,8,9;tag=6)
    embed!(model,1,[6],2,1)
    translate=(1.0,0.0,0.0,0.0,
               0.0,1.0,0.0,0.25,
               0.0,0.0,1.0,0.0,
               0.0,0.0,0.0,1.0)
    set_periodic!(model,1,[6],[5],translate)
    return model
end

@testset "native model periodic projection to mixed MSH metadata" begin
    model,mesh=_periodic_projection_fixture()
    projected=model_to_mixed(model,mesh,1)
    @test validate(projected).ok
    projected_crc=mixed_crc(projected)
    @test projected_crc.sha==
          "0925f9a64ad20e888c00791376b5e345d76c04dbb82cf9e325a014a3d6bf4441"
    @test [block.msh for block in projected.blocks]==[15,1,2]
    @test [length(block.tags) for block in projected.blocks]==[4,8,14]
    @test all(==(11),projected.blocks[1].tags)
    @test all(==(12),projected.blocks[2].tags)
    @test all(==(13),projected.blocks[3].tags)
    @test projected.physical_names==Dict(
        (0,11)=>"corners",(1,12)=>"walls",(2,13)=>"domain",
        (2,14)=>"domain_alias")

    data=projected.entity_data
    @test data!==nothing
    @test Set(keys(data.entities))==
          Set([(0,tag) for tag in 1:4] ∪
              [(1,tag) for tag in 1:4] ∪ [(2,1)])
    @test data.entities[(1,2)].boundaries==Int32[2,-3]
    @test data.entities[(2,1)].boundaries==Int32[1,2,3,4]
    @test data.entities[(2,1)].physical_tags==Int32[13,14]
    @test count(entity->entity[1]==0,data.node_entities)==4
    @test count(entity->entity[1]==1,data.node_entities)==4
    @test count(entity->entity[1]==2,data.node_entities)==nnodes(mesh)-8
    @test projected.elementary_entities==data.block_entities
    @test count(==(Int32(2)),data.block_entities[2])==2
    @test all(==(Int32(1)),data.block_entities[3])

    @test length(projected.periodic_links)==3
    @test sort([(Int(link.slave_entity),Int(link.master_entity))
                for link in projected.periodic_links if link.dim==0])==
          [(2,1),(3,4)]
    curve_link=only(filter(link->link.dim==1,projected.periodic_links))
    mapping=model_periodic_nodes(model,mesh,1,2)
    @test curve_link.slave_entity==2
    @test curve_link.master_entity==4
    @test curve_link.slave_nodes==mapping.slave_nodes
    @test curve_link.master_nodes==mapping.master_nodes
    @test curve_link.affine==mapping.affine

    format_crcs=Dict(2.2=>Set{String}(),4.1=>Set{String}())
    mktempdir() do directory
        for version in (2.2,4.1),binary in (false,true)
            path=joinpath(directory,"projected-$version-$binary.msh")
            @test write_mixed_msh(
                path,projected;version=version,binary=binary)==path
            reread=read_mixed_msh(path)
            @test length(reread.periodic_links)==3
            reread_curve=only(filter(link->link.dim==1,reread.periodic_links))
            @test reread_curve.slave_entity==2
            @test reread_curve.master_entity==4
            @test length(reread_curve.slave_nodes)==3
            @test sort(collect(zip(reread_curve.slave_nodes,reread_curve.master_nodes)))==
                  sort(collect(zip(mapping.slave_nodes,mapping.master_nodes)))
            @test reread_curve.affine==mapping.affine
            @test reread.physical_names==projected.physical_names
            if version==2.2
                # Gmsh 4.15.2 writes one legacy record per membership (28 for
                # the 14 triangles). The reader merges each cell's records
                # again: the triangles come back once, their entity carrying
                # both memberships as the MSH 4.1 representation does.
                @test reread.entity_data!==nothing
                @test reread.elementary_entities!==nothing
                tri=only(findall(block->block.msh==2,reread.blocks))
                @test reread.blocks[tri].tags==fill(Int32(13),14)
                @test reread.blocks[tri].nodes==projected.blocks[3].nodes
                @test reread.elementary_entities[tri]==fill(Int32(1),14)
                @test reread.entity_data.entities[(2,1)].physical_tags==Int32[13,14]
                @test Set(reread.entity_data.entities[(2,1)].physical_tags)==
                      Set(data.entities[(2,1)].physical_tags)
                @test validate(reread).ok

                # Preserved numbering keeps exactly one record per cell.
                @test write_mixed_msh(path,projected;version=version,
                                       binary=binary,preserve_numbering=true)==path
                numbered=read_mixed_msh(path)
                @test validate(numbered).ok
                triangles=only(filter(block->block.msh==2,numbered.blocks))
                @test triangles.tags==projected.blocks[3].tags
                @test triangles.nodes==projected.blocks[3].nodes
                @test mixed_crc(numbered).sha==
                      "211d43589c3bd10419805963fd50e053323f5406be0673fdf22768d63d25f57f"
            else
                @test validate(reread).ok
                @test reread.entity_data!==nothing
                @test reread.elementary_entities===nothing
                @test mixed_crc(reread)==projected_crc
            end
            push!(format_crcs[version],mixed_crc(reread).sha)
        end
    end
    @test all(length(crcs)==1 for crcs in values(format_crcs))
    # The 2.2 reread merges the per-membership copies (entity metadata, first
    # copies' element numbers), so it hashes differently from the source.
    @test only(format_crcs[2.2])==
          "aa347b87a9f27addf74bafd45f9b68ca5097c7d8203db3c4d7bd12e2bb92f5e4"
    @test only(format_crcs[4.1])==projected_crc.sha

    owned_crc=mixed_crc(projected)
    mesh.coords[1,1]+=10
    model.physical_names[(2,13)]="changed"
    @test mixed_crc(projected)==owned_crc

    fresh_model,fresh_mesh=_periodic_projection_fixture()
    @test_throws ArgumentError model_to_mixed(fresh_model,fresh_mesh,99)
    with_segments=Mesh(
        fresh_mesh.coords;segs=reshape(Int32[1,2],2,1),tris=fresh_mesh.tris)
    @test_throws ArgumentError model_to_mixed(fresh_model,with_segments,1)
    tagged=Mesh(
        fresh_mesh.coords;tris=fresh_mesh.tris,
        tri_tag=fill(Int32(7),ntris(fresh_mesh)))
    @test_throws ArgumentError model_to_mixed(fresh_model,tagged,1)
    invalid=deepcopy(fresh_mesh);invalid.coords[1,1]=NaN
    @test_throws ArgumentError model_to_mixed(fresh_model,invalid,1)
    damaged=Mesh(fresh_mesh.coords;tris=fresh_mesh.tris[:,1:end-1])
    @test_throws ArgumentError model_to_mixed(fresh_model,damaged,1)
    volumetric=mesh_box(0,1,0,1,0,1;hmax=2)
    @test_throws ArgumentError model_to_mixed(fresh_model,volumetric,1)
    @test_throws ArgumentError model_to_mixed(fresh_model,fresh_mesh,true)
    @test_throws ArgumentError model_to_mixed(
        fresh_model,Mesh(zeros(3,0)),1)

    nonplanar=deepcopy(fresh_mesh);nonplanar.coords[3,1]=1e-6
    @test_throws ArgumentError model_to_mixed(fresh_model,nonplanar,1)
    nonmanifold=Mesh(
        [0.0 1.0 0.5 0.5 0.5;
         0.0 0.0 0.5 -0.5 0.25;
         0.0 0.0 0.0 0.0 0.0];
        tris=Int32[1 2 1;2 1 2;3 4 5])
    @test_throws ArgumentError model_to_mixed(fresh_model,nonmanifold,1)

    unsynchronized=Mesh(
        [0.0 1.0 1.0 0.0 0.0;
         0.0 0.0 1.0 1.0 0.5;
         0.0 0.0 0.0 0.0 0.0];
        tris=Int32[1 2 3;2 3 4;5 5 5])
    incompatibility=try
        model_to_mixed(fresh_model,unsynchronized,1)
        nothing
    catch err
        err
    end
    @test incompatibility isa ArgumentError
    @test occursin(
        "model_to_mixed: periodic Curve[2] mapping is incompatible",
        sprint(showerror,incompatibility))

    unsnapped=deepcopy(fresh_mesh)
    slave=first(model_periodic_nodes(
        fresh_model,fresh_mesh,1,2).slave_nodes)
    unsnapped.coords[1,slave]+=1e-13
    @test_throws ArgumentError model_to_mixed(fresh_model,unsnapped,1)

    # Projected CAD coordinates allow a bounded residual. An interior pair
    # outside that tolerance must fail the affine check even with known IDs.
    off_curve=deepcopy(fresh_mesh)
    pairs=model_periodic_nodes(fresh_model,fresh_mesh,1,2)
    off_curve.coords[1,pairs.slave_nodes[2]]+=1e-4
    constraint=only(model_periodic_constraints(fresh_model))
    @test_throws "is not affine" Tessella.Model._model_mapping_matches(
        fresh_model,off_curve,constraint,pairs,"model_to_mixed";exact=false)
    @test_throws ArgumentError model_to_mixed(fresh_model,off_curve,1)

    embedded=deepcopy(fresh_model)
    # The point must not coincide with an existing mesh vertex — the refined
    # mesh does contain (0.5, 0.5).
    add_point!(embedded,0.37,0.61,0;tag=5,mesh_size=0.5)
    embed!(embedded,0,[5],2,1)
    @test_throws ArgumentError model_to_mixed(embedded,fresh_mesh,1)

    double_periodic=deepcopy(fresh_model)
    translate_y=(1.0,0.0,0.0,0.0,
                 0.0,1.0,0.0,1.0,
                 0.0,0.0,1.0,0.0,
                 0.0,0.0,0.0,1.0)
    set_periodic!(double_periodic,1,[3],[1],translate_y)
    double_mesh=mesh_model_surface(double_periodic,1)
    double_projection=model_to_mixed(double_periodic,double_mesh,1)
    @test validate(double_projection).ok
    @test length(double_projection.periodic_links)==5
    @test sort([(Int(link.slave_entity),Int(link.master_entity))
                for link in double_projection.periodic_links if link.dim==0])==
          [(2,1),(3,2),(4,1)]
    @test sort([(Int(link.slave_entity),Int(link.master_entity))
                for link in double_projection.periodic_links if link.dim==1])==
          [(2,4),(3,1)]
    @test mixed_crc(double_projection).sha==
          "bcad99420ec034d0ee001a99b35f4e5e4a448f1d24cce363c3b9dbf5ac8bbe0a"

end

@testset "embedded native surface projection" begin
    model=_embedded_projection_model()
    mesh=mesh_model_surface(model,1)
    projected=model_to_mixed(model,mesh,1)
    @test validate(projected).ok
    @test isempty(projected.periodic_links)
    @test [block.msh for block in projected.blocks]==[15,1,2]
    @test size(projected.blocks[1].nodes,2)==7
    @test Set(projected.entity_data.block_entities[1])==Set(Int32.(1:7))
    @test Set(projected.entity_data.block_entities[2])==Set(Int32.(1:5))
    @test projected.entity_data.entities[(2,1)].embedded_curves==Int32[5]
    @test projected.entity_data.entities[(2,1)].boundaries==Int32[1,2,3,4]
    @test projected.entity_data.entities[(1,5)].boundaries==Int32[5,-6]
    @test projected.entity_data.entities[(1,5)].physical_tags==Int32[32]
    @test projected.entity_data.entities[(0,7)].physical_tags==Int32[31]
    @test projected.physical_names==Dict(
        (0,31)=>"embedded points",(1,32)=>"embedded line",(2,33)=>"domain")

    point_nodes=Dict(Int(entity[2])=>node for (node,entity) in
        enumerate(projected.entity_data.node_entities) if entity[1]==0)
    @test Set(keys(point_nodes))==Set(1:7)
    @test projected.entity_data.node_entities[point_nodes[7]]==(0,Int32(7))
    embedded_line_cells=findall(==(Int32(5)),
        projected.entity_data.block_entities[2])
    @test length(embedded_line_cells)==2
    @test all(cell->point_nodes[7] in projected.blocks[2].nodes[:,cell],
              embedded_line_cells)
    @test all(cell->all(node->node in Set(values(point_nodes)) ||
            projected.entity_data.node_entities[node][1]==1,
            projected.blocks[2].nodes[:,cell]),embedded_line_cells)

    crc=mixed_crc(projected)
    @test crc.sha==
          "1b115c01b2e8565ccf1603f20803cd6b0e612e931fd45c80adb76079c60258b0"
    mktempdir() do directory
        for version in (2.2,4.1),binary in (false,true)
            path=joinpath(directory,"embedded-$version-$binary.msh")
            @test write_mixed_msh(
                path,projected;version=version,binary=binary)==path
            reread=read_mixed_msh(path)
            @test validate(reread).ok
            if version==4.1
                @test reread.entity_data.entities[(2,1)].embedded_curves==Int32[5]
                @test mixed_crc(reread)==crc
            else
                @test reread.entity_data===nothing
                point_block=only(findall(block->block.msh==15,reread.blocks))
                line_block=only(findall(block->block.msh==1,reread.blocks))
                @test Set(reread.elementary_entities[point_block])==
                      Set(Int32.(1:7))
                @test Set(reread.elementary_entities[line_block])==
                      Set(Int32.(1:5))
            end
        end
    end

    periodic_embedded=_embedded_periodic_model()
    @test_throws "Curve[6] is not represented" model_to_mixed(periodic_embedded,mesh,1)
    @test_throws ArgumentError mesh_model_surface(
        periodic_embedded,1;max_periodic_passes=0)
    # Point 7 is embedded on the face. The first triangulation recovers it
    # on Curve 5, then a second pass inserts its counterpart on Curve 6.
    @test_throws "periodic curve synchronization did not converge" mesh_model_surface(
        periodic_embedded,1;max_periodic_passes=1)
    periodic_mesh=mesh_model_surface(periodic_embedded,1)
    @test validate(periodic_mesh).ok
    @test mesh_crc(mesh_model_surface(periodic_embedded,1;max_periodic_passes=2))==
          mesh_crc(periodic_mesh)
    periodic_mapping=model_periodic_nodes(
        periodic_embedded,periodic_mesh,1,6)
    @test periodic_mapping.master_entity==5
    @test length(periodic_mapping.slave_nodes)==3
    @test Tuple(periodic_mesh.coords[:,periodic_mapping.master_nodes[2]])==(0.5,0.5,0.0)
    for (slave,master) in zip(periodic_mapping.slave_nodes,
                              periodic_mapping.master_nodes)
        @test Tuple(periodic_mesh.coords[:,slave])==
              (periodic_mesh.coords[1,master],
               periodic_mesh.coords[2,master]+0.25,
               periodic_mesh.coords[3,master])
    end
    periodic_projection=model_to_mixed(periodic_embedded,periodic_mesh,1)
    @test validate(periodic_projection).ok
    @test periodic_projection.entity_data.entities[(2,1)].embedded_curves==
          Int32[5,6]
    @test sort([(Int(link.slave_entity),Int(link.master_entity))
                for link in periodic_projection.periodic_links if link.dim==0])==
          [(8,5),(9,6)]
    periodic_link=only(filter(
        link->link.dim==1,periodic_projection.periodic_links))
    @test periodic_link.slave_entity==6
    @test periodic_link.master_entity==5
    @test periodic_link.slave_nodes==periodic_mapping.slave_nodes
    @test mixed_crc(periodic_projection).sha==
          "1d2ef1ab14931079a5a3a46f9a1eecab884e31c44e0de68de34f6a6f58bcae08"

    # With the same midpoint already in the master discretization the
    # periodic copy is complete before triangulation, even in one pass.
    synchronized=_embedded_periodic_model()
    Tessella.Model.set_transfinite_curve!(synchronized,5,3)
    first_pass=mesh_model_surface(synchronized,1;max_periodic_passes=1)
    @test validate(first_pass).ok
    first_mapping=model_periodic_nodes(synchronized,first_pass,1,6)
    @test length(first_mapping.slave_nodes)==3
    @test Tuple(first_pass.coords[:,first_mapping.slave_nodes[2]])==(0.5,0.75,0.0)
    first_projection=model_to_mixed(synchronized,first_pass,1)
    @test validate(first_projection).ok
    midpoint=first_mapping.master_nodes[2]
    @test Tuple(first_pass.coords[:,midpoint])==(0.5,0.5,0.0)
    @test first_projection.entity_data.node_entities[midpoint]==(0,Int32(7))
    @test count(cell->midpoint in cell,eachcol(first_projection.blocks[2].nodes))==2
    production=mesh_model_surface(synchronized,1;max_periodic_passes=1,
                                  _return_surface_production=true)
    point_row=only(findall(==((0,Int32(7))),production.node_owners))
    @test production.retained_nodes[point_row]
    @test production.curve_chains[5][2]==production.node_tags[point_row]
    @test count(==(production.node_tags[point_row]),production.node_tags)==1
end

@testset "holed native surface projection" begin
    model,mesh=_holed_projection_fixture()
    projected=model_to_mixed(model,mesh,1)
    @test validate(projected).ok
    @test isempty(projected.periodic_links)
    @test projected.entity_data!==nothing
    @test projected.entity_data.entities[(2,1)].boundaries==
          Int32[1,2,3,4,-8,-7,-6,-5]
    @test Set(projected.entity_data.block_entities[2])==Set(Int32.(1:8))
    @test projected.entity_data.entities[(1,5)].physical_tags==Int32[22]
    @test projected.entity_data.entities[(1,4)].physical_tags==Int32[]
    @test projected.physical_names==Dict((1,22)=>"hole",(2,23)=>"domain")
    @test mixed_crc(projected).sha==
          "c593812da8787b51771f244ae8bb613c701cc89fcfdc69ecd0a23760c5c2e12d"
end
