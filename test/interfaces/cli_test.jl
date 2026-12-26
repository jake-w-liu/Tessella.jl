using Test
using Tessella
using Tessella.CLI: main
using Tessella.IO: read_msh
using Tessella.Elements: read_mixed_msh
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

# Runs `script.geo <dimension> -o script.msh` and returns the mesh. The script
# itself must not change.
function cli_mesh(script, dimension; read=read_mixed_msh)
    mktempdir() do directory
        input, output = joinpath(directory, "script.geo"), joinpath(directory, "script.msh")
        write(input, script)
        @test main([input, dimension, "-o", output]) == output
        @test Base.read(input, String) == script
        mesh = read(output)
        @test validate(mesh).ok
        return mesh
    end
end
cellcount(mesh) = Dict(Int(b.msh) => size(b.nodes, 2) for b in mesh.blocks)
curve_segments(mesh) = Dict(Int(l.slave_entity) => (Int(l.master_entity), length(l.slave_nodes) - 1)
    for l in mesh.periodic_links if l.dim == 1)

@testset "file names and arguments" begin
    mktempdir() do directory
        input = joinpath(directory, "square")
        write(input, _SQUARE_GEO)
        @test main([input]) == input                    # no output is written
        @test main([input, "-2"]) == input * ".msh"
        mesh = read_msh(input * ".msh").mesh
        @test validate(mesh).ok && (size(mesh.coords, 2), ntris(mesh)) == (5, 4)     # as Gmsh

        explicit = joinpath(directory, "explicit.msh")
        padded = "x" * input * "x"
        @test main([SubString(padded, 2, lastindex(padded) - 1)]) == input
        @test main([input, "-o", explicit, "-2"]) == explicit
        @test mesh_crc(read_msh(explicit).mesh) == mesh_crc(mesh)

        link = joinpath(directory, "input-link")
        hardlink(input, link)
        for arguments in ([input, "-2", "-o", input], [input, "-2", "-o", link], String[], [input, input],
                [input, "--bad"], [input, "-2", "-2"], [input, "-2", "-3"], [input, "-2", "-o", "a", "-o", "b"],
                [input, "-2", "-o"], [input, "-2", "-o", "-3"], [input, "-o", "unused.msh"], [""], [input * "\0bad"],
                fill("x", 10_001), [repeat("x", 1_000_001)])
            @test_throws ArgumentError main(arguments)
        end
        @test read(input, String) == _SQUARE_GEO
    end
end

# Nodes and cells by type (1 line, 2 triangle, 4 tetrahedron, 15 point) as
# Gmsh 4.15.2 writes them.
const _FACES = Dict((0, 61) => "corners", (0, 65) => "face probes", (1, 62) => "edges", (2, 63) => "boundary", (3, 64) => "domain")
@testset "$name writes Gmsh's mesh" for (name, script, dimension, nodes, cells, physical) in (
        ("periodic curve", _PERIODIC_CLI_GEO, "-2", 12, Dict(1=>8, 2=>14, 15=>4), Dict()),
        ("embedded entities", _EMBEDDED_CLI_GEO, "-2", 7, Dict(1=>1, 2=>8, 15=>3),
            Dict((0, 31) => "embedded points", (1, 32) => "embedded line", (2, 33) => "domain")),
        ("explicit shell", _EXPLICIT_SHELL_CLI_GEO, "-3", 7, Dict(2=>10, 4=>4), Dict((2, 71) => "boundary", (3, 72) => "domain")),
        ("geometry expressions", _GEOMETRY_EXPRESSION_CLI_GEO, "-3", 81, Dict(1=>36, 2=>156, 4=>184, 15=>9),
            Dict((0, 70) => "corners", (0, 71) => "probe", (1, 72) => "edges", (2, 73) => "boundary", (3, 74) => "domain")),
        ("list variables", _LIST_VARIABLE_CLI_GEO, "-3", 83, Dict(1=>36, 2=>160, 4=>188, 15=>10), _FACES),
        ("dynamic tags", _DYNAMIC_TAG_CLI_GEO, "-3", 83, Dict(1=>36, 2=>160, 4=>188, 15=>10), _FACES),
        ("periodic surfaces", _PERIODIC_SURFACE_VOLUME_CLI_GEO, "-3", 83, Dict(1=>36, 2=>160, 4=>188, 15=>10), _FACES),
        ("SetMaxTag", _SET_MAX_TAG_CLI_GEO, "-3", 17, Dict(1=>15, 2=>30, 4=>23, 15=>4),
            Dict((0, 603) => "corners", (1, 604) => "edges", (2, 605) => "boundary", (3, 606) => "domain")),
        ("point sizes", _POINT_MESH_SIZE_CLI_GEO, "-2", 17, Dict(2=>22, 15=>4), nothing),
        ("PointsOf sizes", _POINT_MESH_SIZE_POINTS_OF_CLI_GEO, "-3", 40, Dict(1=>19, 2=>76, 4=>77, 15=>4),
            Dict((0, 11) => "vertices", (3, 12) => "domain", (0, 21) => "endpoints", (1, 22) => "face boundary", (2, 23) => "skin",
                 (1, 25) => "two face rim", (1, 26) => "two face boundary", (0, 27) => "vertices query")))
    mesh = cli_mesh(script, dimension)
    @test (size(mesh.coords, 2), cellcount(mesh)) == (nodes, cells)
    physical === nothing || @test mesh.physical_names == physical
    data = mesh.entity_data
    faces = sort([(Int(l.slave_entity), Int(l.master_entity), length(l.slave_nodes)) for l in mesh.periodic_links if l.dim == 2])
    if name == "periodic curve"
        @test curve_segments(mesh) == Dict(2 => (4, 2))
        @test sort([(l.slave_entity, l.master_entity) for l in mesh.periodic_links if l.dim == 0]) == [(2, 1), (3, 4)]
    elseif name == "embedded entities"
        @test data.entities[(2, 1)].embedded_curves == [5]
        # Only cells of physical entities are written (Mesh.SaveAll = 0).
        owners(type) = Set(data.block_entities[findfirst(b -> b.msh == type, mesh.blocks)])
        @test owners(15) == Set([5, 6, 7]) && owners(1) == Set([5])
    elseif name == "explicit shell"
        @test data.entities[(3, 1)].boundaries == [1, 2, 3, 4]
    elseif name == "dynamic tags"
        @test faces == [(22, 24, 21), (23, 21, 20)]
    elseif name in ("list variables", "periodic surfaces")
        @test faces == [(4, 6, 21), (5, 3, 20)] && length(mesh.periodic_links) == 15
    end
end

# An embedded Point lies on an embedded periodic Curve. Gmsh 4.15.2 cannot
# recover that Curve ("Unable to recover the edge"); Tessella splits it at the
# Point and gives its periodic copies the same nodes.
@testset "a Point on a periodic embedded Curve" begin
    mesh = cli_mesh(_PERIODIC_EMBEDDED_CLI_GEO, "-2")
    @test curve_segments(mesh) == Dict(6 => (5, 2))
    @test mesh.entity_data.entities[(2, 1)].embedded_curves == [5, 6]
    @test mesh.physical_names == Dict((1, 21) => "periodic traces", (2, 22) => "domain")
    mesh = cli_mesh(_PERIODIC_GRAPH_CLI_GEO, "-2")
    @test curve_segments(mesh) == Dict(10 => (20, 3), 20 => (30, 3))
    @test mesh.entity_data.entities[(2, 1)].embedded_curves == [10, 20, 30]
    @test sort([(l.slave_entity, l.master_entity) for l in mesh.periodic_links if l.dim == 0]) ==
        [(103, 101), (104, 102), (105, 103), (106, 104)]
end

@testset "a sheet embedded in a box" begin
    embedded_volume = cli_mesh(_EMBEDDED_VOLUME_CLI_GEO, "-3")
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
    # Gmsh's mesh has 316 nodes and 984 tetrahedra. A flat one gives way to better ones
    # here. The four flattest stand on two narrow triangles of the sheet.
    @test 310<=size(coords,2)<=325
    counts=Dict(block.msh=>size(block.nodes,2) for block in embedded_volume.blocks)
    @test (counts[15],counts[1],counts[2])==(6,7,16) && 970<=counts[4]<=1010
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
    @test sort!([Tessella.Mesh3D._gopt_gamma((Tuple(coords[:,n]) for n in cell)...)[1] for cell in eachcol(tets)])[5]>0.16
    # Gmsh 4.15.2 relocates these interior nodes after Delaunay insertion.
    for (tag,xyz) in ((296,[0.7823696060028089,0.5373626241914842,0.2421688666285861]),
                      (302,[0.8070882243682,0.28814297008247436,0.20920247194433814]))
        row=only(findall(==(tag),sheet_data.external_node_tags))
        @test coords[:,row]≈xyz atol=1e-13
    end
end

@testset "periodic relations outside the written entities are refused" begin
    mktempdir() do directory
        input, output = joinpath(directory, "omitted.geo"), joinpath(directory, "omitted.msh")
        for (script, dimension, message) in (
                (_PERIODIC_VOLUME_CLI_GEO, "-3", "selected volume projection omits periodic relations [(1, 2, 4)]"),
                (_UNUSED_PERIODIC_CLI_GEO, "-2", "selected surface projection omits periodic relations [(1, 5, 6)]"))
            write(input, script); write(output, "unchanged")
            error = try main([input, dimension, "-o", output]) catch e; e end
            @test error isa ArgumentError && occursin(message, sprint(showerror, error))
            @test read(input, String) == script && read(output, String) == "unchanged"
        end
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
