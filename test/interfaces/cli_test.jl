using Test
using Tessella
using Tessella.CLI: main
using Tessella.IO: read_msh
using Tessella.Elements: read_mixed_msh, mixed_crc
using Tessella.MeshTypes: mesh_crc, ntris, validate

const _SQUARE_GEO="""
Point(1) = {0, 0, 0, 1};
Point(2) = {1, 0, 0, 1};
Point(3) = {1, 1, 0, 1};
Point(4) = {0, 1, 0, 1};
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};
"""

const _PERIODIC_CLI_GEO=replace(
    _SQUARE_GEO,"0, 1};"=>"0, 0.5};") *
    "Periodic Curve {2} = {4} Translate {1, 0, 0};\n"
const _PERIODIC_VOLUME_CLI_GEO=
    _PERIODIC_CLI_GEO * "SetFactory(\"OpenCASCADE\");\nBox(1) = {0, 0, 0, 1, 1, 1};\n"
const _PERIODIC_SURFACE_VOLUME_CLI_GEO=read(normpath(joinpath(
    @__DIR__,"..","fixtures","periodic_surface_volume.geo")),String)
const _GEOMETRY_EXPRESSION_CLI_GEO=read(normpath(joinpath(
    @__DIR__,"..","fixtures","geo_geometry_expressions.geo")),String)
const _LIST_VARIABLE_CLI_GEO=read(normpath(joinpath(
    @__DIR__,"..","fixtures","geo_list_variables.geo")),String)
const _DYNAMIC_TAG_CLI_GEO=read(normpath(joinpath(
    @__DIR__,"..","fixtures","geo_dynamic_tags.geo")),String)
const _SET_MAX_TAG_CLI_GEO=read(normpath(joinpath(
    @__DIR__,"..","fixtures","geo_set_max_tags.geo")),String)
const _POINT_MESH_SIZE_CLI_GEO=read(normpath(joinpath(
    @__DIR__,"..","fixtures","geo_point_mesh_sizes.geo")),String)
const _POINT_MESH_SIZE_POINTS_OF_CLI_GEO=read(normpath(joinpath(
    @__DIR__,"..","fixtures","geo_point_mesh_size_points_of.geo")),String)
const _PERIODIC_EMBEDDED_CLI_GEO=_SQUARE_GEO * """
Point(5) = {0.25, 0.25, 0, 1};
Point(6) = {0.75, 0.25, 0, 1};
Point(7) = {0.25, 0.75, 0, 1};
Point(8) = {0.75, 0.75, 0, 1};
Point(9) = {0.5, 0.25, 0, 1};
Line(5) = {5, 6};
Line(6) = {7, 8};
Point{9} In Surface{1};
Line{5, 6} In Surface{1};
Periodic Curve {6} = {5} Translate {0, 0.5, 0};
Physical Curve("periodic traces", 21) = {5, 6};
Physical Surface("domain", 22) = {1};
"""
const _PERIODIC_GRAPH_CLI_GEO="""
Point(1) = {0, 0, 0, 0.4};
Point(2) = {1, 0, 0, 0.4};
Point(3) = {1, 1, 0, 0.4};
Point(4) = {0, 1, 0, 0.4};
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};
Point(101) = {0.2, 0.2, 0, 0.4};
Point(102) = {0.8, 0.2, 0, 0.4};
Point(103) = {0.2, 0.5, 0, 0.4};
Point(104) = {0.8, 0.5, 0, 0.4};
Point(105) = {0.2, 0.8, 0, 0.4};
Point(106) = {0.8, 0.8, 0, 0.4};
Point(107) = {0.425, 0.8, 0, 0.4};
Line(30) = {101, 102};
Line(20) = {103, 104};
Line(10) = {106, 105};
Point{107} In Surface{1};
Line{30, 20, 10} In Surface{1};
graphSlaveBegin = Sqrt(100);
graphSlaveEnd = 4 * 5;
graphMasterBegin = graphSlaveEnd;
graphMasterEnd = 3 * 10;
graphCurveStep = 20 / 2;
graphShift = 3 / 10;
graphZero = Atan2(0, 1);
Periodic Curve {graphSlaveBegin:graphSlaveEnd:graphCurveStep} =
  {graphMasterBegin:graphMasterEnd:graphCurveStep}
  Translate {graphZero, graphShift, Sin(graphZero)};
Physical Curve("periodic traces", 41) = {30, 20, 10};
Physical Surface("domain", 42) = {1};
"""
const _UNUSED_PERIODIC_CLI_GEO=_SQUARE_GEO * """
Point(5) = {0, 2, 0, 0.5};
Point(6) = {1, 2, 0, 0.5};
Point(7) = {0, 3, 0, 0.5};
Point(8) = {1, 3, 0, 0.5};
Line(5) = {5, 6};
Line(6) = {7, 8};
Periodic Curve {5} = {6} Translate {0, -1, 0};
"""
const _EMBEDDED_CLI_GEO=_SQUARE_GEO * """
Point(5) = {0.25, 0.5, 0, 0.5};
Point(6) = {0.75, 0.5, 0, 0.5};
Point(7) = {0.5, 0.25, 0, 0.5};
Line(5) = {5, 6};
Point{7} In Surface{1};
Line{5} In Surface{1};
Physical Point("embedded points", 31) = {5, 6, 7};
Physical Curve("embedded line", 32) = {5};
Physical Surface("domain", 33) = {1};
"""
const _EMBEDDED_VOLUME_CLI_GEO="""
SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 1, 1, 1};
Point(101) = {0.2, 0.2, 0.5, 0.5};
Point(102) = {0.8, 0.2, 0.5, 0.5};
Point(103) = {0.5, 0.8, 0.5, 0.5};
Line(101) = {101, 102};
Line(102) = {102, 103};
Line(103) = {103, 101};
Line Loop(101) = {101, 102, 103};
Plane Surface(101) = {101};
Point(104) = {0.3, 0.35, 0.5, 0.5};
Point(105) = {0.7, 0.35, 0.5, 0.5};
Point(106) = {0.5, 0.35, 0.5, 0.5};
Line(104) = {104, 105};
Point{106} In Surface{101};
Line{104} In Surface{101};
Surface{101} In Volume{1};
Physical Point("sheet points", 51) = {101, 102, 103, 104, 105, 106};
Physical Curve("sheet curves", 52) = {101, 102, 103, 104};
Physical Surface("sheet", 53) = {101};
Physical Volume("domain", 54) = {1};
"""
const _EXPLICIT_SHELL_CLI_GEO="""
Point(1) = {0, 0, 0, 1};
Point(2) = {1, 0, 0, 1};
Point(3) = {0, 1, 0, 1};
Point(4) = {0, 0, 1, 1};
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 1};
Line(4) = {1, 4};
Line(5) = {2, 4};
Line(6) = {3, 4};
Curve Loop(1) = {1, 2, 3};
Curve Loop(2) = {1, 5, -4};
Curve Loop(3) = {2, 6, -5};
Curve Loop(4) = {3, 4, -6};
Plane Surface(1) = {1};
Plane Surface(2) = {2};
Plane Surface(3) = {3};
Plane Surface(4) = {4};
Surface Loop(1) = {1, 2, 3, 4};
Volume(1) = {1};
Physical Surface("boundary", 71) = {1, 2, 3, 4};
Physical Volume("domain", 72) = {1};
"""

@testset "bounded non-destructive CLI" begin
    mktempdir() do directory
        input=joinpath(directory,"square")
        write(input,_SQUARE_GEO)

        @test main([input])==input
        @test read(input,String)==_SQUARE_GEO

        output=main([input,"-2"])
        @test output==input*".msh"
        @test isfile(output)
        @test read(input,String)==_SQUARE_GEO
        mesh=read_msh(output).mesh
        @test validate(mesh).ok && ntris(mesh)>0
        @test mesh_crc(mesh).sha==
              "396cf0093729875dc14e06f600a97d07537b1d939d88a0d016005f7d8a60a5e6"

        explicit=joinpath(directory,"explicit.msh")
        wrapped="x"*input*"x"
        input_view=SubString(wrapped,nextind(wrapped,firstindex(wrapped)),
                            prevind(wrapped,lastindex(wrapped)))
        @test main([input_view])==input
        @test main([input,"-o",explicit,"-2"])==explicit
        @test mesh_crc(read_msh(explicit).mesh)==mesh_crc(mesh)

        @test_throws ArgumentError main([input,"-2","-o",input])
        @test read(input,String)==_SQUARE_GEO
        link=joinpath(directory,"input-link")
        hardlink(input,link)
        @test_throws ArgumentError main([input,"-2","-o",link])
        @test read(input,String)==_SQUARE_GEO

        @test_throws ArgumentError main(String[])
        @test_throws ArgumentError main([input,input])
        @test_throws ArgumentError main([input,"--bad"])
        @test_throws ArgumentError main([input,"-2","-2"])
        @test_throws ArgumentError main([input,"-2","-3"])
        @test_throws ArgumentError main([input,"-2","-o","a","-o","b"])
        @test_throws ArgumentError main([input,"-2","-o"])
        @test_throws ArgumentError main([input,"-2","-o","-3"])
        @test_throws ArgumentError main([input,"-o","unused.msh"])
        @test_throws ArgumentError main([""])
        @test_throws ArgumentError main([input*"\0bad"])
        @test_throws ArgumentError main(fill("x",10_001))
        @test_throws ArgumentError main([repeat("x",1_000_001)])

        periodic_input=joinpath(directory,"periodic.geo")
        periodic_output=joinpath(directory,"periodic.msh")
        write(periodic_input,_PERIODIC_CLI_GEO)
        @test main([periodic_input,"-2","-o",periodic_output])==
              periodic_output
        @test read(periodic_input,String)==_PERIODIC_CLI_GEO
        periodic=read_mixed_msh(periodic_output)
        @test validate(periodic).ok
        @test periodic.entity_data!==nothing
        @test periodic.elementary_entities===nothing
        @test mixed_crc(periodic).sha==
              "8b33e3d2b5c2301da57347e684e5fcf31ba87ade9fc767db9623b2fb05e07650"
        @test length(periodic.periodic_links)==3
        @test sort([(Int(link.slave_entity),Int(link.master_entity))
                    for link in periodic.periodic_links if link.dim==0])==
              [(2,1),(3,4)]
        periodic_curve=only(filter(
            link->link.dim==1,periodic.periodic_links))
        @test periodic_curve.slave_entity==2
        @test periodic_curve.master_entity==4
        @test length(periodic_curve.slave_nodes)==3

        periodic_embedded_input=joinpath(
            directory,"periodic-embedded.geo")
        periodic_embedded_output=joinpath(
            directory,"periodic-embedded.msh")
        write(periodic_embedded_input,_PERIODIC_EMBEDDED_CLI_GEO)
        @test main([periodic_embedded_input,"-2","-o",
                    periodic_embedded_output])==periodic_embedded_output
        @test read(periodic_embedded_input,String)==
              _PERIODIC_EMBEDDED_CLI_GEO
        periodic_embedded=read_mixed_msh(periodic_embedded_output)
        @test validate(periodic_embedded).ok
        @test periodic_embedded.entity_data.entities[(2,1)].embedded_curves==
              Int32[5,6]
        @test periodic_embedded.physical_names==Dict(
            (1,21)=>"periodic traces",(2,22)=>"domain")
        @test sort([(Int(link.slave_entity),Int(link.master_entity))
                    for link in periodic_embedded.periodic_links
                    if link.dim==0])==[(7,5),(8,6)]
        embedded_periodic_curve=only(filter(
            link->link.dim==1,periodic_embedded.periodic_links))
        @test embedded_periodic_curve.slave_entity==6
        @test embedded_periodic_curve.master_entity==5
        @test length(embedded_periodic_curve.slave_nodes)==3
        @test mixed_crc(periodic_embedded).sha==
              "ad40074b33981119ab736a6f63012a446841e3296e80f762f276014c2fec133b"

        periodic_graph_input=joinpath(directory,"periodic-graph.geo")
        periodic_graph_output=joinpath(directory,"periodic-graph.msh")
        write(periodic_graph_input,_PERIODIC_GRAPH_CLI_GEO)
        @test main([periodic_graph_input,"-2","-o",
                    periodic_graph_output])==periodic_graph_output
        @test read(periodic_graph_input,String)==_PERIODIC_GRAPH_CLI_GEO
        periodic_graph=read_mixed_msh(periodic_graph_output)
        @test validate(periodic_graph).ok
        @test periodic_graph.entity_data.entities[(2,1)].embedded_curves==
              Int32[10,20,30]
        @test periodic_graph.physical_names==Dict(
            (1,41)=>"periodic traces",(2,42)=>"domain")
        @test sort([(Int(link.slave_entity),Int(link.master_entity))
                    for link in periodic_graph.periodic_links
                    if link.dim==0])==
              [(103,101),(104,102),(105,103),(106,104)]
        graph_curve_links=Dict(
            Int(link.slave_entity)=>link for link in
            periodic_graph.periodic_links if link.dim==1)
        @test Dict(slave=>Int(link.master_entity)
                   for (slave,link) in graph_curve_links)==
              Dict(10=>20,20=>30)
        @test all(link->length(link.slave_nodes)==4,
                  values(graph_curve_links))
        @test mixed_crc(periodic_graph).sha==
              "d09af997b2cec9845502b4241bdeed52c8fc94ce75a44c8720b110be353fb8ea"

        embedded_input=joinpath(directory,"embedded.geo")
        embedded_output=joinpath(directory,"embedded.msh")
        write(embedded_input,_EMBEDDED_CLI_GEO)
        @test main([embedded_input,"-2","-o",embedded_output])==embedded_output
        @test read(embedded_input,String)==_EMBEDDED_CLI_GEO
        embedded=read_mixed_msh(embedded_output)
        @test validate(embedded).ok
        @test embedded.entity_data!==nothing
        @test embedded.entity_data.entities[(2,1)].embedded_curves==Int32[5]
        point_block=only(findall(block->block.msh==15,embedded.blocks))
        line_block=only(findall(block->block.msh==1,embedded.blocks))
        # Mesh.SaveAll = 0: only physical entities' elements are written
        # (Gmsh 4.15.2 writes point elements on 5,6,7 and lines on curve 5).
        @test Set(embedded.entity_data.block_entities[point_block])==
              Set(Int32[5,6,7])
        @test Set(embedded.entity_data.block_entities[line_block])==
              Set(Int32[5])
        @test embedded.physical_names==Dict(
            (0,31)=>"embedded points",(1,32)=>"embedded line",(2,33)=>"domain")
        @test mixed_crc(embedded).sha==
              "a9502c61fe11a6e08553945d368afa83a8b7847cc45fc6e9c269086193a0e170"

        embedded_volume_input=joinpath(directory,"embedded-volume.geo")
        embedded_volume_output=joinpath(directory,"embedded-volume.msh")
        write(embedded_volume_input,_EMBEDDED_VOLUME_CLI_GEO)
        @test main([embedded_volume_input,"-3","-o",embedded_volume_output])==
              embedded_volume_output
        @test read(embedded_volume_input,String)==_EMBEDDED_VOLUME_CLI_GEO
        embedded_volume=read_mixed_msh(embedded_volume_output)
        @test validate(embedded_volume).ok
        @test embedded_volume.entity_data!==nothing
        @test haskey(embedded_volume.entity_data.entities,(2,101))
        @test haskey(embedded_volume.entity_data.entities,(3,1))
        @test embedded_volume.entity_data.entities[(2,101)].embedded_curves==
              Int32[104]
        @test embedded_volume.entity_data.entities[(3,1)].boundaries==
              Int32[-1,2,-3,4,-5,6]
        @test Set(block.msh for block in embedded_volume.blocks)==Set([15,1,2,4])
        @test embedded_volume.physical_names==Dict(
            (0,51)=>"sheet points",(1,52)=>"sheet curves",
            (2,53)=>"sheet",(3,54)=>"domain")
        # Gmsh 4.15.2 keeps Curve 104 as one Line. Point 106 belongs to
        # the sheet, so its two half-edges occur only in the higher cells.
        sheet_data=embedded_volume.entity_data
        coords=embedded_volume.coords
        @test size(coords)==(3,316)
        @test Dict(block.msh=>size(block.nodes,2) for block in embedded_volume.blocks)==
              Dict(15=>6,1=>7,2=>16,4=>984)
        a,b,c=(only(findall(==((0,Int32(tag))),sheet_data.node_entities))
               for tag in (104,105,106))
        @test coords[:,[a,b,c]]==[0.3 0.7 0.5;0.35 0.35 0.35;0.5 0.5 0.5]
        i=only(findall(block->block.msh==1,embedded_volume.blocks))
        j=only(findall(==(104),sheet_data.block_entities[i]))
        @test embedded_volume.blocks[i].nodes[:,j]==[a,b]
        @test c ∉ embedded_volume.blocks[i].nodes
        sheet=only(block.nodes for block in embedded_volume.blocks if block.msh==2)
        tet_block=only(findall(block->block.msh==4,embedded_volume.blocks))
        tets=embedded_volume.blocks[tet_block].nodes
        for endpoint in (a,b)
            @test count(face->endpoint in face && c in face,eachcol(sheet))==2
            @test any(cell->endpoint in cell && c in cell,eachcol(tets))
        end
        @test all(face->count(cell->all(in(cell),face),eachcol(tets))==2,eachcol(sheet))
        @test sum(Tessella.MeshTypes.triangle_area(
            (Tuple(coords[:,n]) for n in face)...) for face in eachcol(sheet))≈0.18 atol=1e-14
        volumes=[Tessella.MeshTypes.tet_signed_volume(
            (Tuple(coords[:,n]) for n in cell)...) for cell in eachcol(tets)]
        @test all(>(0.0),volumes)
        @test sum(volumes)≈1.0 atol=1e-13
        # Gmsh 4.15.2 relocates these interior nodes after Delaunay insertion.
        # Skipping the pass kept the same cell counts but changed the
        # coordinates and which tetrahedra received the final element tags.
        for (tag,xyz) in ((296,[0.7823696060028089,0.5373626241914842,0.2421688666285861]),
                          (302,[0.8070882243682,0.28814297008247436,0.20920247194433814]))
            row=only(findall(==(tag),sheet_data.external_node_tags))
            @test coords[:,row]≈xyz atol=1e-13
        end
        column=only(findall(==(951),sheet_data.external_element_tags[tet_block]))
        @test sheet_data.external_node_tags[tets[:,column]]==[307,128,130,291]
        @test mixed_crc(embedded_volume).sha==
              "73cebbbc62d09a720dc8e0436fc2c2b8533a659c6b3843c4d2ba8db50339fc8f"

        explicit_shell_input=joinpath(directory,"explicit-shell.geo")
        explicit_shell_output=joinpath(directory,"explicit-shell.msh")
        write(explicit_shell_input,_EXPLICIT_SHELL_CLI_GEO)
        @test main([explicit_shell_input,"-3","-o",explicit_shell_output])==
              explicit_shell_output
        @test read(explicit_shell_input,String)==_EXPLICIT_SHELL_CLI_GEO
        explicit_shell=read_mixed_msh(explicit_shell_output)
        @test validate(explicit_shell).ok
        @test explicit_shell.entity_data!==nothing
        @test explicit_shell.entity_data.entities[(3,1)].boundaries==
              Int32[1,2,3,4]
        # Only the physical surfaces/volume are written (Gmsh 4.15.2: 2, 4).
        @test Set(block.msh for block in explicit_shell.blocks)==Set([2,4])
        @test explicit_shell.physical_names==Dict(
            (2,71)=>"boundary",(3,72)=>"domain")
        @test mixed_crc(explicit_shell).sha==
              "3b0956116f046ac14bdb54335a146ecc5082d862365db36da37c01ab4f7e10e2"

        geometry_expression_input=joinpath(
            directory,"geometry-expressions.geo")
        geometry_expression_output=joinpath(
            directory,"geometry-expressions.msh")
        write(geometry_expression_input,_GEOMETRY_EXPRESSION_CLI_GEO)
        @test main([geometry_expression_input,"-3","-o",
                    geometry_expression_output])==geometry_expression_output
        @test read(geometry_expression_input,String)==
              _GEOMETRY_EXPRESSION_CLI_GEO
        geometry_expression=read_mixed_msh(geometry_expression_output)
        @test validate(geometry_expression).ok
        @test geometry_expression.physical_names==Dict(
            (0,70)=>"corners",(0,71)=>"probe",(1,72)=>"edges",
            (2,73)=>"boundary",(3,74)=>"domain")
        @test mixed_crc(geometry_expression).sha==
              "7e1b27f1cd12b46c765b72e222f33f30d60a62759077746f5a747f296ed5fb90"

        list_variable_input=joinpath(directory,"list-variables.geo")
        list_variable_output=joinpath(directory,"list-variables.msh")
        write(list_variable_input,_LIST_VARIABLE_CLI_GEO)
        @test main([list_variable_input,"-3","-o",list_variable_output])==
              list_variable_output
        @test read(list_variable_input,String)==_LIST_VARIABLE_CLI_GEO
        list_variable_mesh=read_mixed_msh(list_variable_output)
        @test validate(list_variable_mesh).ok
        @test count(link->link.dim==2,list_variable_mesh.periodic_links)==2
        @test mixed_crc(list_variable_mesh).sha==
              "8f0d1e30e405a84189522c4d569a6027b5495984372b65aa1de3af2b2e0c7a9b"
        @test list_variable_mesh.physical_names==Dict(
            (0,61)=>"corners",(0,65)=>"face probes",(1,62)=>"edges",
            (2,63)=>"boundary",(3,64)=>"domain")

        dynamic_tag_input=joinpath(directory,"dynamic-tags.geo")
        dynamic_tag_output=joinpath(directory,"dynamic-tags.msh")
        write(dynamic_tag_input,_DYNAMIC_TAG_CLI_GEO)
        @test main([dynamic_tag_input,"-3","-o",dynamic_tag_output])==
              dynamic_tag_output
        @test read(dynamic_tag_input,String)==_DYNAMIC_TAG_CLI_GEO
        dynamic_tag_mesh=read_mixed_msh(dynamic_tag_output)
        @test validate(dynamic_tag_mesh).ok
        # Gmsh 4.15.2 `-3` gives the same 83 nodes, 36 lines, 160 triangles
        # and 188 tetrahedra at the same positions.
        @test count(link->link.dim==2,dynamic_tag_mesh.periodic_links)==2
        @test mixed_crc(dynamic_tag_mesh).sha==
              "67358c9a447ce83fb158f9d3b03439d69be9136f839d601a54abd2fba8f9bff6"
        @test dynamic_tag_mesh.physical_names==Dict(
            (0,61)=>"corners",(0,65)=>"face probes",(1,62)=>"edges",
            (2,63)=>"boundary",(3,64)=>"domain")
        @test sort([(Int(link.slave_entity),Int(link.master_entity),
                     length(link.slave_nodes))
                    for link in dynamic_tag_mesh.periodic_links
                    if link.dim==2])==[(22,24,21),(23,21,20)]

        set_max_tag_input=joinpath(directory,"set-max-tags.geo")
        set_max_tag_output=joinpath(directory,"set-max-tags.msh")
        write(set_max_tag_input,_SET_MAX_TAG_CLI_GEO)
        @test main([set_max_tag_input,"-3","-o",set_max_tag_output])==
              set_max_tag_output
        @test read(set_max_tag_input,String)==_SET_MAX_TAG_CLI_GEO
        set_max_tag_mesh=read_mixed_msh(set_max_tag_output)
        @test validate(set_max_tag_mesh).ok
        @test mixed_crc(set_max_tag_mesh).sha==
              "3f1ab24b0f7a674bbfd983d021e1df1a140abca4edaccb6b284b2c601af37cfb"
        @test set_max_tag_mesh.physical_names==Dict(
            (0,603)=>"corners",(1,604)=>"edges",
            (2,605)=>"boundary",(3,606)=>"domain")

        point_mesh_size_input=joinpath(directory,"point-mesh-sizes.geo")
        point_mesh_size_output=joinpath(directory,"point-mesh-sizes.msh")
        write(point_mesh_size_input,_POINT_MESH_SIZE_CLI_GEO)
        @test main([point_mesh_size_input,"-2","-o",point_mesh_size_output])==
              point_mesh_size_output
        @test read(point_mesh_size_input,String)==_POINT_MESH_SIZE_CLI_GEO
        point_mesh_size=read_msh(point_mesh_size_output).mesh
        @test validate(point_mesh_size).ok
        # Gmsh 4.15.2 writes the same 17 nodes and 22 triangles (identical
        # coordinates and triangle vertex sets) for this script.
        @test mesh_crc(point_mesh_size).sha==
              "8a67d9438df20ec8bbf33536ec089b59c458e61d9902bc8c93e0e2f27aaa8c22"

        points_of_input=joinpath(directory,"point-mesh-size-points-of.geo")
        points_of_output=joinpath(directory,"point-mesh-size-points-of.msh")
        write(points_of_input,_POINT_MESH_SIZE_POINTS_OF_CLI_GEO)
        @test main([points_of_input,"-3","-o",points_of_output])==
              points_of_output
        @test read(points_of_input,String)==_POINT_MESH_SIZE_POINTS_OF_CLI_GEO
        points_of_mesh=read_mixed_msh(points_of_output)
        @test validate(points_of_mesh).ok
        @test mixed_crc(points_of_mesh).sha==
              "7396d93e2c67a9e2d6762473ab5ffd48cfcef64c8dd92d474fdb141827758808"
        @test points_of_mesh.physical_names==
              Dict((0,11)=>"vertices",(3,12)=>"domain",
                   (0,21)=>"endpoints",(1,22)=>"face boundary",
                   (2,23)=>"skin",(1,25)=>"two face rim",
                   (1,26)=>"two face boundary",(0,27)=>"vertices query")

        periodic_surface_volume_input=joinpath(
            directory,"periodic-surface-volume.geo")
        periodic_surface_volume_output=joinpath(
            directory,"periodic-surface-volume.msh")
        write(periodic_surface_volume_input,_PERIODIC_SURFACE_VOLUME_CLI_GEO)
        @test main([periodic_surface_volume_input,"-3","-o",
                    periodic_surface_volume_output])==
              periodic_surface_volume_output
        @test read(periodic_surface_volume_input,String)==
              _PERIODIC_SURFACE_VOLUME_CLI_GEO
        periodic_surface_volume=read_mixed_msh(
            periodic_surface_volume_output)
        @test validate(periodic_surface_volume).ok
        @test count(link->link.dim==2,periodic_surface_volume.periodic_links)==2
        @test mixed_crc(periodic_surface_volume).sha==
              "8f0d1e30e405a84189522c4d569a6027b5495984372b65aa1de3af2b2e0c7a9b"
        @test length(periodic_surface_volume.periodic_links)==15
        @test sort([(Int(link.slave_entity),Int(link.master_entity),
                     length(link.slave_nodes))
                    for link in periodic_surface_volume.periodic_links
                    if link.dim==2])==[(4,6,21),(5,3,20)]
        @test periodic_surface_volume.physical_names==Dict(
            (0,61)=>"corners",(0,65)=>"face probes",(1,62)=>"edges",
            (2,63)=>"boundary",(3,64)=>"domain")

        periodic_volume_input=joinpath(directory,"periodic-volume.geo")
        periodic_volume_output=joinpath(directory,"periodic-volume.msh")
        write(periodic_volume_input,_PERIODIC_VOLUME_CLI_GEO)
        write(periodic_volume_output,"unchanged")
        projection_error=try
            main([periodic_volume_input,"-3","-o",periodic_volume_output])
            nothing
        catch err
            err
        end
        @test projection_error isa ArgumentError
        @test occursin(
            "selected volume projection omits periodic relations [(1, 2, 4)]",
            sprint(showerror,projection_error))
        @test read(periodic_volume_input,String)==_PERIODIC_VOLUME_CLI_GEO
        @test read(periodic_volume_output,String)=="unchanged"

        unused_input=joinpath(directory,"unused-periodic.geo")
        unused_output=joinpath(directory,"unused-periodic.msh")
        write(unused_input,_UNUSED_PERIODIC_CLI_GEO)
        write(unused_output,"unchanged")
        unused_error=try
            main([unused_input,"-2","-o",unused_output])
            nothing
        catch err
            err
        end
        @test unused_error isa ArgumentError
        @test occursin(
            "selected surface projection omits periodic relations [(1, 5, 6)]",
            sprint(showerror,unused_error))
        @test read(unused_input,String)==_UNUSED_PERIODIC_CLI_GEO
        @test read(unused_output,String)=="unchanged"
    end

end

@testset "CLI square topology and explicit public carrier bindings" begin
    word_bits(values)=collect(reinterpret(UInt64,Float64.(values)))
    mktempdir() do directory
        input=joinpath(directory,"square.geo")
        output=joinpath(directory,"square.msh")
        write(input,_SQUARE_GEO)
        execution=Tessella.GeoExec.execute_geo(input;mesh_dim=2)
        authority=execution.model.meshing.mesh_authority
        @test authority!==nothing
        actual=authority.mesh
        @test actual isa Tessella.Elements.MixedMesh
        data=actual.entity_data
        @test data!==nothing
        actual_cells=Dict()
        for (block,tags,owners) in zip(actual.blocks,data.external_element_tags,data.block_entities)
            for (column,uid) in enumerate(tags)
                @test !haskey(actual_cells,uid)
                dimension=Tessella.Elements.msh_dimension(block.msh)
                actual_cells[uid]=(family=Int(block.msh),
                    nodes=data.external_node_tags[block.nodes[:,column]],
                    owner=(dimension,owners[column]),physical=block.tags[column])
            end
        end
        @test isempty(execution.model.physical) && isempty(actual.physical_names)
        @test execution.msg_error_count==0
        @test isempty(execution.warnings)

        geometry=execution.mesh
        @test geometry isa Tessella.MeshTypes.Mesh
        @test authority.carrier===geometry
        rows=Int.(authority.carrier_rows)
        @test length(rows)==size(geometry.coords,2) && allunique(rows)
        @test all(row->1<=row<=size(actual.coords,2),rows)
        @test Set(data.external_node_tags[rows])==Set(data.external_node_tags)
        for (row,actual_row) in enumerate(rows)
            @test word_bits(geometry.coords[:,row])==word_bits(actual.coords[:,actual_row])
        end
        carrier_blocks=((1,geometry.segs),(2,geometry.tris),(4,geometry.tets))
        @test length(authority.carrier_cells)==length(carrier_blocks)
        bound=UInt64[]
        for ((family,connectivity),tags) in zip(carrier_blocks,authority.carrier_cells)
            @test length(tags)==size(connectivity,2)
            for (column,uid) in enumerate(tags)
                @test uid!==nothing
                cell=actual_cells[uid]
                @test family==cell.family
                mapped=data.external_node_tags[rows[Int.(connectivity[:,column])]]
                @test sort(mapped)==sort(cell.nodes)
                push!(bound,uid)
            end
        end
        @test allunique(bound)
        @test Set(bound)==Set(uid for (uid,cell) in actual_cells if cell.family!=15)
        @test main([input,"-2","-o",output])==output
        written=read_msh(output).mesh
        @test word_bits(vec(written.coords))==word_bits(vec(geometry.coords))
        @test sort(Tuple.(eachcol(written.segs)))==sort(Tuple.(eachcol(geometry.segs)))
        @test written.tris==geometry.tris && written.tets==geometry.tets
        @test mixed_crc(read_mixed_msh(output))==mixed_crc(actual)
        @test read(input,String)==_SQUARE_GEO
    end
end

@testset "CLI .geo diagnostics carry file/line prefixes" begin
    # Gmsh 4.15.2's `yymsg` prefix `'gmsh_yyname', line gmsh_yylineno - 1:` —
    # pinned on the same scripts against the reference binary. LF input
    # (what `write` emits) reports the physical line; the `-0` unroll and
    # `-2` mesh still complete past recoverable statement failures.
    mktempdir() do directory
        input=joinpath(directory,"diag.geo")
        write(input,"Point(1) = {0, 0, 0, 1};\nbad = undef;\n"*
                    "Point(2) = {1, 0, 0, 1};\n")
        err=mktemp() do errpath,errstream
            redirect_stderr(errstream) do
                # Upstream validates the `-o` name inside `CreateOutputFile`
                # (FORMAT_AUTO → `.geo` is not an output format) — after the
                # script executes — so the diagnostic prints before the
                # format rejection.
                e=try
                    main([input,"-0","-o",
                        joinpath(directory,"diag_unrolled.geo")]);""
                catch x;sprint(showerror,x);end
                @test occursin("unknown output file format",e)
            end
            flush(errstream);read(errpath,String)
        end
        @test occursin("Error   : '$input', line 2: Unknown variable 'undef'",err)

        # Syntax errors carry the same prefix; execution continues to `-2`
        # and the mesh is written, then the run fails: Gmsh 4.15.2's batch
        # main ends with `Msg::Exit(0)`, which exits with
        # `_atLeastOneErrorInRun` (1 here) after `CreateOutputFile`.
        write(input,"Point(1) = {0, 0, 0, 1};\na = 1 +;\n"*
                    "Point(2) = {1, 0, 0, 1};\n")
        output=joinpath(directory,"diag.msh")
        err=mktemp() do errpath,errstream
            redirect_stderr(errstream) do
                @test_throws ArgumentError main([input,"-2","-o",output])
            end
            flush(errstream);read(errpath,String)
        end
        @test occursin("Error   : '$input', line 2: syntax error (;)",err)
        @test isfile(output) && validate(read_msh(output).mesh).ok
    end
end
