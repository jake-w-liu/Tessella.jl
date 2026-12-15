using Test
using Tessella
using Tessella.MeshTypes: Mesh, nnodes, ntets, tet_volume, triangle_area, node
using Tessella.Mesh3D: insert_steiner3, recover_segment3
using Tessella.Model: model_set_tag!, remove_entities!

function _classified_volume_fixture()
    model=GeoModel()
    add_box!(model,0,0,0,1,1,1;tag=1)

    add_point!(model,0.3,0.7,0.8;tag=10)
    add_point!(model,0.2,0.2,0.2;tag=11)
    add_point!(model,0.8,0.2,0.2;tag=12)
    add_line!(model,11,12;tag=20)

    add_point!(model,0.2,0.2,0.5;tag=21)
    add_point!(model,0.8,0.2,0.5;tag=22)
    add_point!(model,0.5,0.8,0.5;tag=23)
    add_line!(model,21,22;tag=31)
    add_line!(model,22,23;tag=32)
    add_line!(model,23,21;tag=33)
    add_curve_loop!(model,[31,32,33];tag=30)
    add_plane_surface!(model,[30];tag=30)

    add_point!(model,0.3,0.35,0.5;tag=24)
    add_point!(model,0.7,0.35,0.5;tag=25)
    add_point!(model,0.5,0.35,0.5;tag=26)
    add_line!(model,24,25;tag=34)
    embed!(model,0,[26],2,30)
    embed!(model,1,[34],2,30)

    embed!(model,0,[10],3,1)
    embed!(model,1,[20],3,1)
    embed!(model,2,[30],3,1)
    add_physical_group!(
        model,0,[10,11,12,21,22,23,24,25,26];
        tag=41,name="embedded points")
    add_physical_group!(
        model,1,[20,31,32,33,34];tag=42,name="embedded curves")
    add_physical_group!(model,2,[30];tag=43,name="embedded sheet")
    add_physical_group!(model,3,[1];tag=44,name="domain")
    return model,mesh_model_volume(model,1)
end

function _add_explicit_cube_shell!(model,offset::Int,lo::Float64,hi::Float64)
    coordinates=((lo,lo,lo),(hi,lo,lo),(hi,hi,lo),(lo,hi,lo),
                 (lo,lo,hi),(hi,lo,hi),(hi,hi,hi),(lo,hi,hi))
    for (index,coordinate) in pairs(coordinates)
        add_point!(model,coordinate...;tag=offset+index)
    end
    endpoints=((1,2),(2,3),(3,4),(4,1),(5,6),(6,7),(7,8),(8,5),
               (1,5),(2,6),(3,7),(4,8))
    for (index,(first_point,last_point)) in pairs(endpoints)
        add_line!(model,offset+first_point,offset+last_point;tag=offset+index)
    end
    loops=((1,2,3,4),(5,6,7,8),(1,10,-5,-9),(2,11,-6,-10),
           (3,12,-7,-11),(4,9,-8,-12))
    signed_tag(tag)=sign(tag)*(offset+abs(tag))
    for (index,curves) in pairs(loops)
        tag=offset+index
        add_curve_loop!(model,signed_tag.(curves);tag=tag)
        add_plane_surface!(model,[tag];tag=tag)
    end
    surfaces=collect((offset+1):(offset+6))
    return add_surface_loop!(model,surfaces;tag=offset+1)
end

function _periodic_cube_volume_fixture(;periodic::Bool=true)
    model=GeoModel()
    _add_explicit_cube_shell!(model,0,0.0,1.0)
    add_point!(model,0.0,0.5,0.5;tag=101)
    add_point!(model,1.0,0.5,0.5;tag=102)
    embed!(model,0,[101],2,6)
    embed!(model,0,[102],2,4)
    add_volume!(model,[1];tag=1)
    add_physical_group!(model,0,collect(1:8);tag=61,name="corners")
    add_physical_group!(model,0,[101,102];tag=65,name="face probes")
    add_physical_group!(model,1,collect(1:12);tag=62,name="edges")
    add_physical_group!(model,2,collect(1:6);tag=63,name="boundary")
    add_physical_group!(model,3,[1];tag=64,name="domain")
    if periodic
        set_periodic!(model,2,[4],[6],(
            1.0,0.0,0.0,1.0,
            0.0,1.0,0.0,0.0,
            0.0,0.0,1.0,0.0,
            0.0,0.0,0.0,1.0))
        set_periodic!(model,2,[5],[3],(
            1.0,0.0,0.0,0.0,
            0.0,1.0,0.0,1.0,
            0.0,0.0,1.0,0.0,
            0.0,0.0,0.0,1.0))
    end
    return model
end

function _mesh_volume_value(mesh)
    return sum(tet_volume(
        node(mesh,mesh.tets[1,cell]),node(mesh,mesh.tets[2,cell]),
        node(mesh,mesh.tets[3,cell]),node(mesh,mesh.tets[4,cell]))
        for cell in 1:ntets(mesh))
end

function _projected_surface_triangles(projected,tag)
    index=only(findall(block->block.msh==2,projected.blocks))
    cells=projected.blocks[index].nodes
    owners=projected.entity_data.block_entities[index]
    return [ntuple(i->Tuple(projected.coords[:,cells[i,j]]),3)
            for j in eachindex(owners) if owners[j]==tag]
end

_projected_surface_area(projected,tag)=
    sum(triangle_area(tri...) for tri in _projected_surface_triangles(projected,tag))

function _holed_sheet_volume_fixture()
    model=GeoModel()
    add_box!(model,0,0,0,1,1,1;tag=1)
    coordinates=((0.15,0.15,0.5),(0.85,0.15,0.5),
                 (0.85,0.85,0.5),(0.15,0.85,0.5),
                 (0.4,0.4,0.5),(0.6,0.4,0.5),
                 (0.6,0.6,0.5),(0.4,0.6,0.5),
                 (0.25,0.3,0.5),(0.75,0.3,0.5),(0.5,0.3,0.5))
    for (offset,coordinate) in enumerate(coordinates)
        add_point!(model,coordinate...;tag=100+offset)
    end
    for (tag,start_point,stop_point) in
            ((101,101,102),(102,102,103),(103,103,104),(104,104,101),
             (105,105,106),(106,106,107),(107,107,108),(108,108,105),
             (109,109,110))
        add_line!(model,start_point,stop_point;tag=tag)
    end
    add_curve_loop!(model,collect(101:104);tag=101)
    add_curve_loop!(model,collect(105:108);tag=102)
    add_plane_surface!(model,[101,102];tag=101)
    embed!(model,0,[111],2,101)
    embed!(model,1,[109],2,101)
    embed!(model,2,[101],3,1)
    add_physical_group!(model,0,collect(101:111);tag=71,name="sheet points")
    add_physical_group!(model,1,collect(101:109);tag=72,name="sheet curves")
    add_physical_group!(model,2,[101];tag=73,name="holed sheet")
    add_physical_group!(model,3,[1];tag=74,name="domain")
    return model
end

@testset "classified native volume projection" begin
    model,mesh=_classified_volume_fixture()
    projected=model_to_mixed(model,mesh,3,1)
    @test validate(projected).ok
    @test isempty(projected.periodic_links)
    @test [block.msh for block in projected.blocks]==[15,1,2,4]

    point_block=only(findall(block->block.msh==15,projected.blocks))
    line_block=only(findall(block->block.msh==1,projected.blocks))
    surface_block=only(findall(block->block.msh==2,projected.blocks))
    volume_block=only(findall(block->block.msh==4,projected.blocks))
    # The materialized Box presents its real boundary: corner nodes classify to
    # Points 1-8, skin edges to Curves 1-12, and skin triangles to Surfaces
    # 1-6, exactly like Gmsh's OCC `addBox` output.
    box_points=Set(Int32.(1:8));box_curves=Set(Int32.(1:12))
    box_faces=Set(Int32.(1:6))
    expected_points=union(box_points,Set(Int32[10,11,12,21,22,23,24,25,26]))
    expected_curves=union(box_curves,Set(Int32[20,31,32,33,34]))
    expected_surfaces=union(box_faces,Set(Int32[30]))
    point_entities=projected.entity_data.block_entities[point_block]
    line_entities=projected.entity_data.block_entities[line_block]
    surface_entities=projected.entity_data.block_entities[surface_block]
    @test Set(point_entities)==expected_points
    @test Set(line_entities)==expected_curves
    @test Set(surface_entities)==expected_surfaces
    @test _mesh_volume_value(mesh)≈1.0 atol=1e-12
    @test all(tag->isapprox(_projected_surface_area(projected,tag),1.0;
                            atol=1e-12),box_faces)
    @test _projected_surface_area(projected,30)≈0.18 atol=1e-12
    @test projected.entity_data.block_entities[volume_block]==
          fill(Int32(1),ntets(mesh))
    @test projected.entity_data.entities[(2,30)].boundaries==Int32[31,32,33]
    @test projected.entity_data.entities[(2,30)].embedded_curves==Int32[34]
    @test projected.entity_data.entities[(3,1)].boundaries==Int32[-1,2,-3,4,-5,6]
    @test projected.physical_names==Dict(
        (0,41)=>"embedded points",(1,42)=>"embedded curves",
        (2,43)=>"embedded sheet",(3,44)=>"domain")

    classified_points=Dict(Int(entity[2])=>Int32(node) for (node,entity) in
        enumerate(projected.entity_data.node_entities) if entity[1]==0)
    @test Set(keys(classified_points))==Set(Int.(expected_points))
    # Box boundary entities carry no Physical group, so their elements write
    # tag 0 while grouped embedded entities keep their group tags.
    @test all(i->projected.blocks[point_block].tags[i]==
              (point_entities[i] in box_points ? Int32(0) : Int32(41)),
              eachindex(point_entities))
    @test all(i->projected.blocks[line_block].tags[i]==
              (line_entities[i] in box_curves ? Int32(0) : Int32(42)),
              eachindex(line_entities))
    @test all(i->projected.blocks[surface_block].tags[i]==
              (surface_entities[i] in box_faces ? Int32(0) : Int32(43)),
              eachindex(surface_entities))
    @test all(==(Int32(44)),projected.blocks[volume_block].tags)
    @test size(projected.blocks[surface_block].nodes,2)>0
    @test any(entity->entity==(2,Int32(30)),
              projected.entity_data.node_entities)
    nested_point=only(node for (node,entity) in
        enumerate(projected.entity_data.node_entities)
        if entity==(0,Int32(26)))
    nested_line_cells=only(block for block in projected.blocks if block.msh==1)
    # Projecting detached tetrahedra follows the realized edges of the
    # embedded sheet. Its two edges meet at Point 26, even when the source
    # 1D mesh retains the single Line 34 joining Points 24 and 25.
    @test count(==(nested_point),nested_line_cells.nodes[:,line_entities.==34])==2
    @test any(nested_point in projected.blocks[surface_block].nodes[:,cell]
              for cell in axes(projected.blocks[surface_block].nodes,2))
    @test nnodes(mesh)==size(projected.coords,2)

    plain_model=deepcopy(model)
    empty!(plain_model.embeds)
    plain=model_to_mixed(plain_model,mesh,3,1)
    @test [block.msh for block in plain.blocks]==[15,1,2,4]
    @test Set(keys(plain.entity_data.entities))==Set(vcat(
        [(0,i) for i in 1:8],[(1,i) for i in 1:12],
        [(2,i) for i in 1:6],[(3,1)]))
    @test plain.physical_names==Dict((3,44)=>"domain")

    crc=mixed_crc(projected)
    @test crc.sha==
          "9798fd5c8b50497e7ecbf757cde1235fa94df0ac08396c2907ee3d09314bff2c"
    mktempdir() do directory
        for version in (2.2,4.1),binary in (false,true)
            path=joinpath(directory,"classified-volume-$version-$binary.msh")
            @test write_mixed_msh(
                path,projected;version=version,binary=binary)==path
            reread=read_mixed_msh(path)
            @test validate(reread).ok
            @test reread.physical_names==projected.physical_names
            if version==4.1
                @test mixed_crc(reread)==crc
                @test haskey(reread.entity_data.entities,(2,30))
                @test haskey(reread.entity_data.entities,(3,1))
                @test reread.entity_data.entities[(2,30)].embedded_curves==
                      Int32[34]
                @test reread.entity_data.entities[(3,1)].boundaries==
                      Int32[-1,2,-3,4,-5,6]
            else
                @test reread.entity_data===nothing
                ownership=Dict(block.msh=>Set(reread.elementary_entities[index])
                    for (index,block) in pairs(reread.blocks))
                @test ownership[15]==expected_points
                @test ownership[1]==expected_curves
                @test ownership[2]==expected_surfaces
                @test ownership[4]==Set(Int32[1])
            end
        end
    end

    @test_throws ArgumentError model_to_mixed(model,mesh,1,1)
    @test_throws ArgumentError model_to_mixed(model,mesh,true,1)
    @test_throws ArgumentError model_to_mixed(model,mesh,3,99)
    with_triangles=Mesh(
        mesh.coords;tris=reshape(mesh.tets[1:3,1],3,1),tets=mesh.tets)
    @test_throws ArgumentError model_to_mixed(model,with_triangles,3,1)
    tagged=Mesh(mesh.coords;tets=mesh.tets,tet_tag=fill(Int32(1),ntets(mesh)))
    @test_throws ArgumentError model_to_mixed(model,tagged,3,1)
    empty=Mesh(zeros(3,0))
    @test_throws ArgumentError model_to_mixed(model,empty,3,1)

    unrelated=Mesh(
        [2.0 3.0 2.0 2.0; 2.0 2.0 3.0 2.0; 2.0 2.0 2.0 3.0];
        tets=reshape(Int32[1,2,3,4],4,1))
    @test validate(unrelated).ok
    @test_throws ArgumentError model_to_mixed(plain_model,unrelated,3,1)

    explicit_shell=deepcopy(model)
    explicit_shell.volumes[1]=[30]
    @test_throws ArgumentError model_to_mixed(explicit_shell,mesh,3,1)

    off_sheet=deepcopy(model)
    add_point!(off_sheet,0.5,0.35,0.6;tag=27)
    embed!(off_sheet,0,[27],2,30)
    off_sheet_mesh,_=insert_steiner3(mesh,(0.5,0.35,0.6))
    @test_throws ArgumentError model_to_mixed(off_sheet,off_sheet_mesh,3,1)

    off_sheet_curve=deepcopy(model)
    add_point!(off_sheet_curve,0.3,0.35,0.6;tag=28)
    add_point!(off_sheet_curve,0.7,0.35,0.6;tag=29)
    add_line!(off_sheet_curve,28,29;tag=35)
    embed!(off_sheet_curve,1,[35],2,30)
    off_sheet_curve_mesh=recover_segment3(
        mesh,(0.3,0.35,0.6),(0.7,0.35,0.6))
    @test_throws ArgumentError model_to_mixed(
        off_sheet_curve,off_sheet_curve_mesh,3,1)

    bounding_embed=deepcopy(model)
    embed!(bounding_embed,1,[31],2,30)
    @test_throws ArgumentError mesh_model_volume(bounding_embed,1)

    overlapping_curve=deepcopy(model)
    add_line!(overlapping_curve,11,12;tag=40)
    embed!(overlapping_curve,1,[40],3,1)
    @test_throws ArgumentError model_to_mixed(overlapping_curve,mesh,3,1)

    overlapping_surface=deepcopy(model)
    add_plane_surface!(overlapping_surface,[30];tag=31)
    embed!(overlapping_surface,2,[31],3,1)
    @test_throws ArgumentError model_to_mixed(overlapping_surface,mesh,3,1)

    periodic=deepcopy(model)
    add_point!(periodic,0.2,0.3,0.2;tag=13)
    add_point!(periodic,0.8,0.3,0.2;tag=14)
    add_line!(periodic,13,14;tag=21)
    translate=(1.0,0.0,0.0,0.0,
               0.0,1.0,0.0,0.1,
               0.0,0.0,1.0,0.0,
               0.0,0.0,0.0,1.0)
    # The slave owns a periodic relation. An exterior slave adds no links
    # to its master's volume. An embedded slave needs a local master.
    missing_master=deepcopy(periodic)
    set_periodic!(periodic,1,[21],[20],translate)
    master_only=model_to_mixed(periodic,mesh,3,1)
    @test isempty(master_only.periodic_links)
    @test mixed_crc(master_only)==crc
    set_periodic!(missing_master,1,[20],[21],Base.setindex(translate,-0.1,8))
    @test_throws ArgumentError model_to_mixed(missing_master,mesh,3,1)
end

@testset "holed Surface-In-Volume recovery" begin
    model=_holed_sheet_volume_fixture()
    mesh=mesh_model_volume(model,1)
    @test validate(mesh).ok
    @test ntets(mesh)>0
    @test _mesh_volume_value(mesh)≈1.0 atol=1e-12

    projected=model_to_mixed(model,mesh,3,1)
    @test validate(projected).ok
    @test [block.msh for block in projected.blocks]==[15,1,2,4]
    surface_index=only(findall(block->block.msh==2,projected.blocks))
    surface_block=projected.blocks[surface_index]
    surface_entities=projected.entity_data.block_entities[surface_index]
    # The Box skin classifies onto its six materialized faces; the embedded
    # holed sheet keeps Surface 101.
    @test Set(surface_entities)==Set(Int32[1:6;101])
    @test projected.entity_data.entities[(2,101)].boundaries==
          Int32[101,102,103,104,-108,-107,-106,-105]
    @test projected.entity_data.entities[(2,101)].embedded_curves==Int32[109]
    @test projected.physical_names==Dict(
        (0,71)=>"sheet points",(1,72)=>"sheet curves",
        (2,73)=>"holed sheet",(3,74)=>"domain")

    sheet_area=0.0
    hole_centroid_hits=0
    for cell in axes(surface_block.nodes,2)
        surface_entities[cell]==Int32(101) || continue
        points=ntuple(slot->begin
            point=surface_block.nodes[slot,cell]
            (projected.coords[1,point],projected.coords[2,point],
             projected.coords[3,point])
        end,3)
        sheet_area+=triangle_area(points...)
        centroid=ntuple(axis->sum(point[axis] for point in points)/3,3)
        0.4<centroid[1]<0.6 && 0.4<centroid[2]<0.6 &&
            (hole_centroid_hits+=1)
    end
    @test sheet_area≈0.45 atol=1e-12
    @test all(tag->isapprox(_projected_surface_area(projected,tag),1.0;
                            atol=1e-12),1:6)
    @test hole_centroid_hits==0
    @test any(entity==(0,Int32(111))
              for entity in projected.entity_data.node_entities)
    @test mixed_crc(projected).sha==
          "7c07ef28f21a5855a07a8b7322ef44182c22921258798b6bcd36300fde45e363"
end

@testset "explicit modeled volume shells" begin
    model=GeoModel()
    @test _add_explicit_cube_shell!(model,0,0.0,1.0)==1
    @test add_volume!(model,[1];tag=1)==1
    @test Tessella.Model.model_entity(model,3,1)==[1]
    add_physical_group!(model,0,collect(1:8);tag=61,name="corners")
    add_physical_group!(model,1,collect(1:12);tag=62,name="edges")
    add_physical_group!(model,2,collect(1:6);tag=63,name="boundary")
    add_physical_group!(model,3,[1];tag=64,name="domain")

    mesh=mesh_model_volume(model,1)
    @test validate(mesh).ok
    @test ntets(mesh)>0
    @test _mesh_volume_value(mesh)≈1.0 atol=1e-12
    projected=model_to_mixed(model,mesh,3,1)
    @test validate(projected).ok
    @test [block.msh for block in projected.blocks]==[15,1,2,4]
    point_block=only(findall(block->block.msh==15,projected.blocks))
    curve_block=only(findall(block->block.msh==1,projected.blocks))
    surface_block=only(findall(block->block.msh==2,projected.blocks))
    volume_block=only(findall(block->block.msh==4,projected.blocks))
    @test Set(projected.entity_data.block_entities[point_block])==Set(Int32.(1:8))
    @test Set(projected.entity_data.block_entities[curve_block])==Set(Int32.(1:12))
    @test Set(projected.entity_data.block_entities[surface_block])==Set(Int32.(1:6))
    @test projected.entity_data.block_entities[volume_block]==
          fill(Int32(1),ntets(mesh))
    @test projected.entity_data.entities[(3,1)].boundaries==Int32.(1:6)
    @test projected.entity_data.entities[(2,3)].boundaries==Int32[1,10,-5,-9]
    @test projected.physical_names==Dict(
        (0,61)=>"corners",(1,62)=>"edges",(2,63)=>"boundary",(3,64)=>"domain")
    @test all(==(Int32(61)),projected.blocks[point_block].tags)
    @test all(==(Int32(62)),projected.blocks[curve_block].tags)
    @test all(==(Int32(63)),projected.blocks[surface_block].tags)
    @test all(==(Int32(64)),projected.blocks[volume_block].tags)
    @test all(tag->isapprox(_projected_surface_area(projected,tag),1.0;
                            atol=1e-12),1:6)
    crc=mixed_crc(projected)
    @test crc.sha==
          "ee9d2f6e6830625cf35a12863d7b44c943417aa77e989adc023eaa805074cc15"

    mktempdir() do directory
        for version in (2.2,4.1),binary in (false,true)
            path=joinpath(directory,"explicit-shell-$version-$binary.msh")
            @test write_mixed_msh(path,projected;version=version,binary=binary)==path
            reread=read_mixed_msh(path)
            @test validate(reread).ok
            @test reread.physical_names==projected.physical_names
            if version==4.1
                @test mixed_crc(reread)==crc
                @test reread.entity_data.entities[(3,1)].boundaries==Int32.(1:6)
            else
                @test reread.entity_data===nothing
                ownership=Dict(block.msh=>Set(reread.elementary_entities[index])
                    for (index,block) in pairs(reread.blocks))
                @test ownership[15]==Set(Int32.(1:8))
                @test ownership[1]==Set(Int32.(1:12))
                @test ownership[2]==Set(Int32.(1:6))
                @test ownership[4]==Set(Int32[1])
            end
        end
    end

    hollow=GeoModel()
    @test _add_explicit_cube_shell!(hollow,0,0.0,2.0)==1
    @test _add_explicit_cube_shell!(hollow,100,0.5,1.5)==101
    @test add_volume!(hollow,[1,101];tag=1)==1
    @test Tessella.Model._model_boundary(
        hollow,[(3,1)],"cavity Boundary")==
        vcat(collect(1:6),collect(101:106))
    @test Tessella.Model._model_boundary(
        hollow,[(3,1)],"cavity CombinedBoundary";combined=true)==
        vcat(collect(1:6),collect(101:106))
    hollow_mesh=mesh_model_volume(hollow,1)
    @test validate(hollow_mesh).ok
    @test _mesh_volume_value(hollow_mesh)≈7.0 atol=1e-12
    hollow_projected=model_to_mixed(hollow,hollow_mesh,3,1)
    @test validate(hollow_projected).ok
    @test hollow_projected.entity_data.entities[(3,1)].boundaries==
          Int32[1,2,3,4,5,6,-101,-102,-103,-104,-105,-106]
    @test all(tag->isapprox(_projected_surface_area(hollow_projected,tag),4.0;
                            atol=1e-12),1:6)
    @test all(tag->isapprox(_projected_surface_area(hollow_projected,tag),1.0;
                            atol=1e-12),101:106)
    @test mixed_crc(hollow_projected).sha==
          "7b6b0d5e3683e6119c90c24e591966f93e6197ba8b502f12a986ddd6406d68be"

    signed=GeoModel()
    _add_explicit_cube_shell!(signed,0,0.0,1.0)
    @test add_surface_loop!(signed,[-1,2,3,4,5,6];tag=20)==20
    add_point!(signed,0.25,0.5,1.0;tag=20)
    add_point!(signed,0.75,0.5,1.0;tag=21)
    add_point!(signed,0.5,0.25,1.0;tag=22)
    add_line!(signed,20,21;tag=20)
    embed!(signed,0,[22],2,2)
    embed!(signed,1,[20],2,2)
    @test add_volume!(signed,[20];tag=1)==1
    signed_mesh=mesh_model_volume(signed,1)
    signed_projected=model_to_mixed(signed,signed_mesh,3,1)
    @test signed_projected.entity_data.entities[(3,1)].boundaries==
          Int32[-1,2,3,4,5,6]
    @test signed_projected.entity_data.entities[(2,2)].embedded_curves==Int32[20]

    @test_throws ArgumentError add_surface_loop!(model,[1];tag=20)
    @test_throws ArgumentError add_surface_loop!(model,[1,1];tag=20)
    @test_throws ArgumentError add_surface_loop!(model,[1,2,3,4,5,99];tag=20)
    @test_throws ArgumentError add_volume!(model,[99];tag=2)
    @test_throws ArgumentError add_volume!(model,[0];tag=2)
    @test_throws ArgumentError add_volume!(model,[1,1];tag=2)
    @test_throws ArgumentError add_volume!(model,[1];tag=1)
    @test_throws ArgumentError add_surface_loop!(model,[true];tag=20)
    @test_throws ArgumentError add_volume!(model,[true];tag=2)

    duplicate_shell=deepcopy(model)
    @test add_surface_loop!(duplicate_shell,collect(1:6);tag=20)==20
    @test add_surface_loop!(duplicate_shell,collect(1:6))==21
    @test add_plane_surface!(duplicate_shell,[1])==7
    @test_throws ArgumentError add_volume!(duplicate_shell,[1,20];tag=2)

    disconnected=GeoModel()
    _add_explicit_cube_shell!(disconnected,0,0.0,1.0)
    _add_explicit_cube_shell!(disconnected,100,2.0,3.0)
    @test_throws ArgumentError add_surface_loop!(
        disconnected,vcat(collect(1:6),collect(101:106));tag=200)

    outside_cavity=GeoModel()
    _add_explicit_cube_shell!(outside_cavity,0,0.0,2.0)
    _add_explicit_cube_shell!(outside_cavity,100,3.0,3.5)
    add_volume!(outside_cavity,[1,101];tag=1)
    @test_throws ArgumentError mesh_model_volume(outside_cavity,1)
    @test_throws ArgumentError model_to_mixed(outside_cavity,mesh,3,1)

    overlapping_cavities=GeoModel()
    _add_explicit_cube_shell!(overlapping_cavities,0,0.0,4.0)
    _add_explicit_cube_shell!(overlapping_cavities,100,0.5,2.5)
    _add_explicit_cube_shell!(overlapping_cavities,200,1.5,3.5)
    add_volume!(overlapping_cavities,[1,101,201];tag=1)
    @test_throws ArgumentError mesh_model_volume(overlapping_cavities,1)

    nonplanar=deepcopy(model)
    nonplanar.points[8]=(0.0,1.0,1.1)
    @test_throws ArgumentError mesh_model_volume(nonplanar,1)

    damaged=Mesh(mesh.coords;tets=mesh.tets[:,1:(end-1)])
    @test_throws ArgumentError model_to_mixed(model,damaged,3,1)
    missing_loop=deepcopy(model)
    missing_loop.volumes[1]=[999]
    @test_throws ArgumentError model_to_mixed(missing_loop,mesh,3,1)
end

@testset "periodic planar boundaries of explicit volumes" begin
    model=_periodic_cube_volume_fixture()
    constraints=model_periodic_constraints(model)
    @test [(constraint.dim,Int(constraint.slave_entity),
            Int(constraint.master_entity)) for constraint in constraints]==
          [(2,4,6),(2,5,3)]
    @test all(!constraint.reversed for constraint in constraints)

    mesh=mesh_model_volume(model,1)
    @test validate(mesh).ok
    # Gmsh 4.15.2 with unit point sizes produces a centre on every face,
    # including both faces in the pair with no explicit probe.
    @test nnodes(mesh)==14
    @test ntets(mesh)==24
    @test _mesh_volume_value(mesh)≈1.0 atol=1e-12
    for axis in 1:3,side in (0.0,1.0)
        center=ntuple(d->d==axis ? side : 0.5,3)
        @test count(i->maximum(abs,node(mesh,i).-center)<1e-10,1:nnodes(mesh))==1
    end
    @test mesh_crc(mesh).sha==
          "147c3afaab6179b099a19dfdfb52e2d68ced53a07f46a573e455d4f815457302"
    for (slave,master,pairs,offset) in
            ((4,6,5,(1.0,0.0,0.0)),(5,3,5,(0.0,1.0,0.0)))
        mapping=model_periodic_nodes(model,mesh,2,slave)
        @test mapping.master_entity==master
        @test length(mapping.slave_nodes)==length(mapping.master_nodes)==pairs
        for (slave_node,master_node) in
                zip(mapping.slave_nodes,mapping.master_nodes)
            @test Tuple(mesh.coords[:,slave_node])==
                  Tuple(mesh.coords[:,master_node]).+offset
        end
    end

    projected=model_to_mixed(model,mesh,3,1)
    @test validate(projected).ok
    @test projected.physical_names==Dict(
        (0,61)=>"corners",(0,65)=>"face probes",(1,62)=>"edges",
        (2,63)=>"boundary",(3,64)=>"domain")
    point_links=sort!([(Int(link.slave_entity),Int(link.master_entity))
                       for link in projected.periodic_links if link.dim==0])
    curve_links=sort!([(Int(link.slave_entity),Int(link.master_entity))
                       for link in projected.periodic_links if link.dim==1])
    surface_links=sort!([(Int(link.slave_entity),Int(link.master_entity),
                          length(link.slave_nodes))
                         for link in projected.periodic_links if link.dim==2])
    @test point_links==[(2,1),(3,2),(4,1),(6,5),(7,6),(8,5)]
    @test curve_links==
          [(2,4),(3,1),(6,8),(7,5),(10,9),(11,10),(12,9)]
    @test surface_links==[(4,6,5),(5,3,5)]
    @test length(projected.periodic_links)==15
    projected_crc=mixed_crc(projected)
    @test projected_crc.sha==
          "ef792e3cc55d9b849f8f159c7d5cd3335922d9f5750656c89b64b70716f556a3"

    mktempdir() do directory
        for version in (2.2,4.1),binary in (false,true)
            path=joinpath(
                directory,"periodic-volume-$version-$binary.msh")
            @test write_mixed_msh(
                path,projected;version=version,binary=binary)==path
            reread=read_mixed_msh(path)
            @test validate(reread).ok
            @test [(link.dim,Int(link.slave_entity),Int(link.master_entity))
                   for link in reread.periodic_links]==
                  [(link.dim,Int(link.slave_entity),Int(link.master_entity))
                   for link in projected.periodic_links]
            if version==4.1
                @test mixed_crc(reread)==projected_crc
                @test reread.entity_data.entities[(3,1)].boundaries==
                      Int32.(1:6)
            else
                @test reread.entity_data===nothing
                @test mixed_crc(reread).sha==
                      "59d9fee9244c3e004bd1e3a4bbd1030f56756e34b2c5caac616665785f6827d9"
            end
        end
    end

    unsynchronized=_periodic_cube_volume_fixture(periodic=false)
    empty!(unsynchronized.embeds)
    set_point_mesh_size!(unsynchronized,[3],0.8)
    unsynchronized_mesh=mesh_model_volume(unsynchronized,1)
    set_periodic!(unsynchronized,2,[4],[6],constraints[1].affine)
    @test_throws ArgumentError model_periodic_nodes(
        unsynchronized,unsynchronized_mesh,2,4)
    @test_throws ArgumentError model_to_mixed(
        unsynchronized,unsynchronized_mesh,3,1)

    missing_probe=deepcopy(model)
    filter!(embedding->embedding!=(0,102),missing_probe.embeds[(2,4)])
    @test_throws ArgumentError mesh_model_volume(missing_probe,1)

    invalid=_periodic_cube_volume_fixture(periodic=false)
    identity=(1.0,0.0,0.0,0.0,
              0.0,1.0,0.0,0.0,
              0.0,0.0,1.0,0.0,
              0.0,0.0,0.0,1.0)
    @test_throws ArgumentError set_periodic!(
        invalid,2,[4,5],[6,3],constraints[1].affine)
    @test isempty(model_periodic_constraints(invalid))
    @test_throws ArgumentError set_periodic!(invalid,2,[4],[4],identity)
    @test_throws ArgumentError set_periodic!(invalid,2,[4],[99],identity)
    @test_throws ArgumentError set_periodic!(invalid,2,[3],[6],identity)
    @test_throws ArgumentError set_periodic!(invalid,3,[1],[1],identity)
    @test_throws ArgumentError set_periodic!(invalid,0,[1],[1],identity)
    @test_throws ArgumentError set_periodic!(
        invalid,2,[4],[6],constraints[1].affine;atol=true)
    @test isempty(model_periodic_constraints(invalid))

    cyclic=_periodic_cube_volume_fixture(periodic=false)
    set_periodic!(cyclic,2,[4],[6],constraints[1].affine)
    # Upstream stores the cyclic pair — `GFace::setMeshMaster` has no cycle
    # check — and its deferred copy starves both surfaces. Tessella's volume
    # path overwrite-copies after pre-meshing every boundary, so the
    # consistent cycle resolves instead.
    @test set_periodic!(cyclic,2,[6],[4],(
        1.0,0.0,0.0,-1.0,
        0.0,1.0,0.0,0.0,
        0.0,0.0,1.0,0.0,
        0.0,0.0,0.0,1.0))===nothing
    @test length(model_periodic_constraints(cyclic))==2
    cyclic_error=try
        mesh_model_surface(cyclic,4)
        nothing
    catch err
        err
    end
    @test cyclic_error isa ArgumentError
    @test occursin("cyclic periodic dependency Surface[4] -> Surface[6] -> Surface[4]",
                   sprint(showerror,cyclic_error))

    cross_volume=GeoModel()
    _add_explicit_cube_shell!(cross_volume,0,0.0,1.0)
    _add_explicit_cube_shell!(cross_volume,100,2.0,3.0)
    add_volume!(cross_volume,[1];tag=1)
    add_volume!(cross_volume,[101];tag=2)
    set_periodic!(cross_volume,2,[104],[6],(
        1.0,0.0,0.0,3.0,
        0.0,1.0,0.0,2.0,
        0.0,0.0,1.0,2.0,
        0.0,0.0,0.0,1.0))
    # Each volume has only one endpoint, so a local projection cannot
    # include the link. The two triangulations must still correspond.
    master_mesh=mesh_model_volume(cross_volume,1)
    slave_mesh=mesh_model_volume(cross_volume,2)
    for part in (master_mesh,slave_mesh)
        @test validate(part).ok
        @test _mesh_volume_value(part)≈1.0 atol=1e-12
    end
    master_part=model_to_mixed(cross_volume,master_mesh,3,1)
    slave_part=model_to_mixed(cross_volume,slave_mesh,3,2)
    @test isempty(master_part.periodic_links)
    @test isempty(slave_part.periodic_links)
    master_tris=_projected_surface_triangles(master_part,6)
    slave_tris=_projected_surface_triangles(slave_part,104)
    @test length(master_tris)==length(slave_tris)==4
    @test Set(sort([p.+(3.0,2.0,2.0) for p in tri]) for tri in master_tris)==
          Set(sort(collect(tri)) for tri in slave_tris)
end

@testset "stored periodic volume relations" begin
    translate=(1.0,0.0,0.0,2.0,
               0.0,1.0,0.0,0.0,
               0.0,0.0,1.0,0.0,
               0.0,0.0,0.0,1.0)
    model=GeoModel()
    _add_explicit_cube_shell!(model,0,0.0,1.0)
    _add_explicit_cube_shell!(model,100,2.0,3.0)
    add_volume!(model,[1];tag=1)
    add_volume!(model,[101];tag=2)
    set_periodic!(model,3,[2],[1],translate)
    constraint=only(model_periodic_constraints(model))
    @test constraint.dim==3
    @test constraint.slave_entity==2 && constraint.master_entity==1
    @test constraint.affine==translate

    # The relation is mesh-inert, as in Gmsh 4.15.2: both volumes mesh
    # independently and the volume link carries no node correspondence.
    master_mesh=mesh_model_volume(model,1)
    slave_mesh=mesh_model_volume(model,2)
    @test ntets(master_mesh)>0 && ntets(slave_mesh)>0
    mapping=model_periodic_nodes(model,slave_mesh,3,2)
    @test mapping.master_entity==1
    @test isempty(mapping.slave_nodes) && isempty(mapping.master_nodes)
    @test mapping.affine==translate
    mixed=model_to_mixed(model,slave_mesh,3,2)
    @test all(link->link.dim!=3,mixed.periodic_links)

    @test_throws ArgumentError set_periodic!(model,3,[2],[3],translate)
    @test_throws ArgumentError set_periodic!(model,3,[3],[1],translate)
    @test_throws ArgumentError set_periodic!(model,3,[2],[1],translate)
    @test_throws ArgumentError set_periodic!(model,3,[2],[1],(0.0,0.0,0.0,0.0,
        0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0))
    @test_throws ArgumentError set_periodic!(model,3,[2],[1],translate;
                                           atol=true)
    @test length(model_periodic_constraints(model))==1

    cyclic=GeoModel()
    _add_explicit_cube_shell!(cyclic,0,0.0,1.0)
    _add_explicit_cube_shell!(cyclic,100,2.0,3.0)
    add_volume!(cyclic,[1];tag=1)
    add_volume!(cyclic,[101];tag=2)
    set_periodic!(cyclic,3,[2],[1],translate)
    # Cycles store like upstream — `setMeshMaster` has no cycle check — and
    # mesh-inert volume relations need no acyclic guarantee downstream.
    @test set_periodic!(cyclic,3,[1],[2],(
        1.0,0.0,0.0,-2.0,
        0.0,1.0,0.0,0.0,
        0.0,0.0,1.0,0.0,
        0.0,0.0,0.0,1.0))===nothing
    @test length(model_periodic_constraints(cyclic))==2

    retagged=deepcopy(model)
    @test model_set_tag!(retagged,3,1,9)==9
    retagged_constraint=only(model_periodic_constraints(retagged))
    @test retagged_constraint.master_entity==9

    removed=deepcopy(model)
    remove_entities!(removed,[(3,1)])
    @test isempty(model_periodic_constraints(removed))
    removed_slave=deepcopy(model)
    remove_entities!(removed_slave,[(3,2)])
    @test isempty(model_periodic_constraints(removed_slave))
end

# Independent exact boundary integration. These are outward reference cycles,
# rather than the incidence-only topology table used by the implementation.
function _classified_exact_cell_face_volume(coordinates,order,faces)
    points=Tuple(ntuple(d->Rational{BigInt}(coordinates[d,index]),3) for index in order)
    anchor=points[1]
    total=Rational{BigInt}(0)
    for face in faces,k in 2:length(face)-1
        a=points[face[1]].-anchor
        b=points[face[k]].-anchor
        c=points[face[k+1]].-anchor
        determinant=a[1]*(b[2]*c[3]-b[3]*c[2])-
                    a[2]*(b[1]*c[3]-b[3]*c[1])+
                    a[3]*(b[1]*c[2]-b[2]*c[1])
        total+=determinant/6
    end
    return total
end

@testset "Mixed volume signed measure uses local represented coordinates" begin
    reference_cells=(
        (4,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(0.,0.,1.)),
           (2,1,3,4),((1,3,2),(1,2,4),(1,4,3),(2,3,4))),
        (5,((0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(0.,1.,0.),
            (0.,0.,1.),(1.,0.,1.),(1.,1.,1.),(0.,1.,1.)),
           (3,2,1,4,7,6,5,8),
           ((1,4,3,2),(5,6,7,8),(1,2,6,5),(2,3,7,6),(3,4,8,7),(4,1,5,8))),
        (6,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.),
            (0.,0.,1.),(1.,0.,1.),(0.,1.,1.)),
           (2,1,3,5,4,6),((1,3,2),(4,5,6),(1,2,5,4),(2,3,6,5),(3,1,4,6))),
        (7,((0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(0.,1.,0.),(.5,.5,1.)),
           (3,2,1,4,5),((1,2,5),(4,1,5),(2,3,5),(3,4,5),(1,4,3,2))))
    offset_base=2.0^50+2.0
    frames=(((0.,0.,0.),(1.,1.,1.)),
            ((offset_base,offset_base,offset_base),(1.,1.,1.)),
            ((0.,0.,offset_base),(1.,1.,.25)),
            ((-offset_base,-offset_base,-offset_base),(1.,1.,.25)),
            ((0.,0.,0.),(1e-100,1e-100,1e-100)),
            ((0.,0.,0.),(1e100,1e100,1e100)))
    for (msh,reference,reversed,faces) in reference_cells,(offset,scale) in frames
        coordinates=[offset[d]+scale[d]*point[d] for d in 1:3,point in reference]
        for (order,orientation) in ((Tuple(1:length(reference)),1),(reversed,-1))
            exact=_classified_exact_cell_face_volume(coordinates,order,faces)
            @test sign(exact)==orientation
            nodes=reshape(Int32[order...],:,1)
            actual=Tessella.Model._volume_cell_signed_volume(coordinates,nodes,1,msh)
            @test isfinite(actual)
            @test sign(actual)==orientation
            @test actual≈Float64(exact) rtol=8eps(Float64) atol=0
        end
    end
end
