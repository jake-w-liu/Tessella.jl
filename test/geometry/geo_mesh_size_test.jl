using Test
using Tessella
using Tessella.MeshTypes: mesh_crc, nnodes, node, ntris, ntets, triangle_area
using Tessella.Elements: mixed_crc

const _GEO_POINT_MESH_SIZE_FIXTURE=normpath(joinpath(
    @__DIR__,"..","fixtures","geo_point_mesh_sizes.geo"))
const _GEO_POINT_MESH_SIZE_POINTS_OF_FIXTURE=normpath(joinpath(
    @__DIR__,"..","fixtures","geo_point_mesh_size_points_of.geo"))

function _execute_point_mesh_size_source(source::AbstractString;mesh_dim=0)
    return mktemp() do path,io
        write(io,source)
        close(io)
        execute_geo(path;mesh_dim=mesh_dim)
    end
end

function _point_mesh_size_error(source::AbstractString)
    try
        ex=_execute_point_mesh_size_source(source)
        # Recoverable `Error   :` diagnostics surface through
        # `exec.errors`, not a throw — re-materialize them so the
        # assertions below keep checking the upstream text.
        !isempty(ex.errors) ?
            ArgumentError(join(ex.errors,"\n")) : nothing
    catch err
        return err
    end
end

function _point_mesh_size_square(sizes)
    model=GeoModel()
    for (tag,(x,y)) in enumerate(((0.0,0.0),(2.0,0.0),
                                  (2.0,2.0),(0.0,2.0)))
        add_point!(model,x,y,0;tag=tag,mesh_size=sizes[tag])
    end
    for (tag,(first,last)) in enumerate(((1,2),(2,3),(3,4),(4,1)))
        add_line!(model,first,last;tag=tag)
    end
    add_curve_loop!(model,[1,2,3,4];tag=1)
    add_plane_surface!(model,[1];tag=1)
    return model
end

function _point_mesh_size_quadrants(mesh)
    counts=zeros(Int,4)
    for triangle in 1:ntris(mesh)
        nodes=mesh.tris[:,triangle]
        x=sum(mesh.coords[1,nodes])/3
        y=sum(mesh.coords[2,nodes])/3
        counts[(x<1 ? 0 : 1)+(y<1 ? 0 : 2)+1]+=1
    end
    return counts
end

@testset "atomic Point mesh-size constraints" begin
    model=GeoModel()
    @test add_point!(model,0,0,0;tag=1,mesh_size=0.8)==1
    @test add_point!(model,1,0,0;tag=2,mesh_size=0.6)==2
    @test set_point_mesh_size!(model,(1,2,1),0.4)===nothing
    @test model.point_size==Dict(1=>0.4,2=>0.4)

    @test set_point_mesh_size!(model,[1],1//2)===nothing
    @test model.point_size==Dict(1=>0.5,2=>0.4)
    stable=copy(model.point_size)
    for (points,size) in (
            ([1,99],0.25),([0],0.25),([-1],0.25),([true],0.25),
            ([1.0],0.25),([big(typemax(Int32))+1],0.25),
            (Int[],0.25),(Set([1]),0.25),([1],true),([1],0.0),
            ([1],-0.25),([1],Inf),([1],NaN),([1],"0.25"),
            ([1],big(10)^1000))
        @test_throws ArgumentError set_point_mesh_size!(model,points,size)
        @test model.point_size==stable
    end

    parsed=execute_geo(_GEO_POINT_MESH_SIZE_FIXTURE)
    @test parsed.model.point_size==Dict(
        1=>0.8,2=>0.4,3=>3*0.8/4,4=>0.4)
    @test parsed.model.physical==Dict((0,10)=>collect(1:4),(2,20)=>[1])
    @test parsed.model.physical_names==Dict(
        (0,10)=>"corners",(2,20)=>"domain")

    topology=execute_geo(_GEO_POINT_MESH_SIZE_POINTS_OF_FIXTURE)
    @test [topology.model.point_size[tag] for tag in 1:5]==
          [0.4,0.5,0.2,0.4,1.0]
    @test topology.model.physical==
          Dict((0,11)=>collect(1:4),(3,12)=>[1],
               (0,21)=>[1,3],(1,22)=>[1,2,3],(2,23)=>collect(1:4),
               (1,25)=>[2,3,4,5],(1,26)=>collect(1:5),
               (0,27)=>collect(1:4))
    @test topology.model.physical_names==
          Dict((0,11)=>"vertices",(3,12)=>"domain",
               (0,21)=>"endpoints",(1,22)=>"face boundary",(2,23)=>"skin",
               (1,25)=>"two face rim",(1,26)=>"two face boundary",
               (0,27)=>"vertices query")
    for (entities,expected) in (
            ([(0,3)],[3]), ([(1,2)],[2,3]),
            ([(2,1)],[1,2,3]), ([(3,1)],collect(1:4)),
            ([(0,3),(1,4),(2,1),(3,1)],collect(1:4)))
        @test Tessella.Model._model_points_of(
            topology.model,entities,"test PointsOf")==expected
    end
    for (entities,combined,expected) in (
            ([(1,1)],false,[1,2]), ([(1,-1)],false,[2,1]),
            ([(2,1)],false,[1,2,3]),
            ([(2,1),(2,2)],false,[1,2,3,1,5,4]),
            ([(2,1),(2,2)],true,[2,3,4,5]),
            ([(2,1),(2,1)],true,Int[]),
            ([(3,1)],false,collect(1:4)))
        @test Tessella.Model._model_boundary(
            topology.model,entities,"test Boundary";combined=combined)==expected
    end
    topology_stable=copy(topology.model.point_size)
    physical_stable=copy(topology.model.physical)
    @test_throws ArgumentError Tessella.Model._model_points_of(
        topology.model,[(2,99)],"test PointsOf")
    @test_throws ArgumentError Tessella.Model._model_boundary(
        topology.model,[(2,99)],"test Boundary")
    @test_throws ArgumentError Tessella.Model._model_boundary(
        topology.model,[(1,1),(2,1)],"test Boundary")
    @test topology.model.point_size==topology_stable
    @test topology.model.physical==physical_stable

    unnamed=_execute_point_mesh_size_source(raw"""
        Point(1)={0,0,0,1};
        Physical Point(1)={1};
        """)
    @test unnamed.model.physical==Dict((0,1)=>[1])
    @test isempty(unnamed.model.physical_names)
    @test isempty(unnamed.params.physical_groups)

    topology_meshed=execute_geo(
        _GEO_POINT_MESH_SIZE_POINTS_OF_FIXTURE;mesh_dim=3)
    @test validate(topology_meshed.mesh).ok
    @test nnodes(topology_meshed.mesh)==40
    @test ntets(topology_meshed.mesh)==77
    @test mesh_crc(topology_meshed.mesh).sha==
          "8c2d900d27909ab59d214374ca8a72b8d172f0a3a7d6e81b5b1f6c5fb10579df"
    topology_projected=model_to_mixed(
        topology_meshed.model,geo_entity_mesh(topology_meshed,3,1),3,1)
    @test validate(topology_projected).ok
    @test topology_projected.physical_names==topology.model.physical_names
    @test mixed_crc(topology_projected).sha==
          "27dcec147a5b355d7fd3a5d0e05588a24726cdd8a9d4d52c41a71cef188d789e"

    holed_topology=_execute_point_mesh_size_source(raw"""
        Point(1)={0,0,0,1}; Point(2)={2,0,0,1};
        Point(3)={2,2,0,1}; Point(4)={0,2,0,1};
        Point(5)={0.5,0.5,0,1}; Point(6)={1.5,0.5,0,1};
        Point(7)={1.5,1.5,0,1}; Point(8)={0.5,1.5,0,1};
        Point(9)={1,1,0,1};
        Point(10)={0.25,1,0,1}; Point(11)={0.4,1,0,1};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
        Line(9)={10,11};
        Curve Loop(1)={1:4}; Curve Loop(2)={5:8};
        Plane Surface(1)={1,2}; Point{9} In Surface{1}; Line{9} In Surface{1};
        MeshSize{PointsOf{Surface{:};}}=0.25;
        Physical Curve("edge set",31)=Boundary{Surface{1};};
        """)
    @test [holed_topology.model.point_size[tag] for tag in 1:11]==
          vcat(fill(0.25,8),fill(1.0,3))
    @test holed_topology.model.physical==Dict((1,31)=>collect(1:8))

    meshed=execute_geo(_GEO_POINT_MESH_SIZE_FIXTURE;mesh_dim=2)
    @test validate(meshed.mesh).ok
    @test nnodes(meshed.mesh)==17
    @test ntris(meshed.mesh)==22
    @test mesh_crc(meshed.mesh).sha==
          "132a95502bc83280cca1771f2440076d1d8d9bb59199c3b979b638991a8cff58"
    area=sum(triangle_area(
        node(meshed.mesh,meshed.mesh.tris[1,triangle]),
        node(meshed.mesh,meshed.mesh.tris[2,triangle]),
        node(meshed.mesh,meshed.mesh.tris[3,triangle]))
        for triangle in 1:ntris(meshed.mesh))
    @test area≈1.0 atol=32eps(Float64)
    projected=model_to_mixed(meshed.model,
        geo_entity_mesh(meshed,2,1),2,1)
    @test validate(projected).ok
    @test projected.physical_names==parsed.model.physical_names
    @test mixed_crc(projected).sha==
          "2f05193f455d02380e98880ec046d560ede2c33ab60b23ae4bf9087e41bb719c"

    asymmetric=_point_mesh_size_square([0.1,0.8,0.8,0.8])
    asymmetric_mesh=mesh_model_surface(asymmetric,1;min_angle_deg=20)
    @test validate(asymmetric_mesh).ok
    @test nnodes(asymmetric_mesh)==45
    @test ntris(asymmetric_mesh)==68
    @test _point_mesh_size_quadrants(asymmetric_mesh)==[40,9,10,9]
    @test mesh_crc(asymmetric_mesh).sha==
          "ed0e05917d9ffbb593f8497d765cc592a16f1930fc08a03e024aa6fa44025576"
    for triangle in 1:ntris(asymmetric_mesh)
        nodes=asymmetric_mesh.tris[:,triangle]
        points=ntuple(slot->node(asymmetric_mesh,nodes[slot]),3)
        centroid=(sum(point[1] for point in points)/3,
                  sum(point[2] for point in points)/3)
        target=min(0.8,muladd(0.35,centroid[1]+centroid[2],0.1))
        longest=maximum(hypot(
            points[mod1(slot+1,3)][1]-points[slot][1],
            points[mod1(slot+1,3)][2]-points[slot][2]) for slot in 1:3)
        # Upstream's refinement bound `R < √2/2·lc` implies `longest ≤ √2·lc`
        # with `lc` the propagated mean vertex size at the centroid.
        @test longest<=sqrt(2)*target
    end

    xs=[0.0,2.0,2.0,0.0];ys=[0.0,0.0,2.0,2.0]
    initial=Tessella.Mesh2D.constrained_delaunay(
        xs,ys,[(1,2),(2,3),(3,4),(4,1)])
    interpolated=Tessella.Model._surface_point_size_field(
        initial,xs,ys,[0.1,0.8,0.8,0.8],1,"mesh_model_surface")
    @test interpolated(0.0,0.0)≈0.1
    @test interpolated(1.0,0.0)≈0.45
    @test interpolated(0.5,0.5)≈0.45
    @test interpolated(1.0,1.0)≈0.8
    extreme=Tessella.Model._surface_point_size_field(
        initial,xs,ys,[nextfloat(0.0),floatmax(Float64),
                       floatmax(Float64),floatmax(Float64)],1,
        "mesh_model_surface")
    @test extreme(0.0,0.0)==nextfloat(0.0)
    @test extreme(2.0,2.0)==floatmax(Float64)
    @test isfinite(extreme(1.0,0.0))
    interpolation_error=try
        interpolated(3.0,3.0)
        nothing
    catch err
        err
    end
    @test interpolation_error isa ErrorException
    @test occursin(
        "Point-size query (3.0,3.0) is outside the initial triangulation of Surface[1]",
        sprint(showerror,interpolation_error))

    generated=_point_mesh_size_square([0.1,0.8,0.8,0.8])
    generated_data=Tessella.Model._surface_pslg(
        generated,1,Dict(1=>[0.0,0.5,1.0]),"mesh_model_surface")
    generated_x,generated_y,generated_sizes=generated_data[1:3]
    midpoint=only(findall(eachindex(generated_x)) do index
        generated_x[index]==1.0 && generated_y[index]==0.0
    end)
    @test generated_sizes[midpoint]≈0.45

    add_point!(generated,1,1,0;tag=5,mesh_size=0.2)
    add_line!(generated,1,3;tag=5)
    embed!(generated,0,[5],2,1)
    embed!(generated,1,[5],2,1)
    coincident_data=Tessella.Model._surface_pslg(
        generated,1,Dict(5=>[0.0,0.5,1.0]),"mesh_model_surface")
    coincident_x,coincident_y,coincident_sizes=coincident_data[1:3]
    center=only(findall(eachindex(coincident_x)) do index
        coincident_x[index]==1.0 && coincident_y[index]==1.0
    end)
    @test coincident_sizes[center]==0.2

    merged=_point_mesh_size_square(fill(0.8,4))
    add_point!(merged,0,0,0;tag=5,mesh_size=0.2)
    add_point!(merged,1,1,0;tag=6,mesh_size=0.8)
    add_line!(merged,5,6;tag=5)
    embed!(merged,1,[5],2,1)
    merged_mesh=mesh_model_surface(merged,1;min_angle_deg=20)
    @test validate(merged_mesh).ok
    @test nnodes(merged_mesh)==24
    @test ntris(merged_mesh)==34
    @test mesh_crc(merged_mesh).sha==
          "c70f8dbb3eff803bd9743c78f3943a2c54d1618cb11b36ebe3a86438e150d198"
    # Gmsh 4.15.2 uses the corner Point 1 in triangles and the coincident
    # Point 5 only in Line 5. The complete mixed product thus has 25 nodes.
    production=mesh_model_surface(merged,1;min_angle_deg=20,
                                  _return_surface_production=true)
    @test production.curve_chains[1][1]!=production.curve_chains[5][1]
    @test production.curve_chains[1][1] in production.node_tags
    @test production.curve_chains[5][1] ∉ production.node_tags
    for complete in (model_to_mixed(merged,merged_mesh,1),
                     model_to_mixed(merged,[(1,merged_mesh)]))
        @test validate(complete).ok
        @test nnodes(complete)==25
        data=complete.entity_data
        corner=only(findall(==((0,Int32(1))),data.node_entities))
        endpoint=only(findall(==((0,Int32(5))),data.node_entities))
        @test complete.coords[:,corner]==complete.coords[:,endpoint]==zeros(3)
        triangles=only(block for block in complete.blocks if block.msh==2)
        @test corner in triangles.nodes
        @test endpoint ∉ triangles.nodes
        lines=only(findall(block->block.msh==1,complete.blocks))
        diagonal=complete.blocks[lines].nodes[:,data.block_entities[lines].==5]
        @test size(diagonal)==(2,4)
        @test diagonal[1,1]==endpoint
        @test diagonal[2,1:3]==diagonal[1,2:4]
        @test complete.coords[:,diagonal[2,4]]==[1.0,1.0,0.0]
        @test complete.coords[1,diagonal[1,:]]==merged.curve_params[5][1:4]
    end

    uniform_mesh=mesh_model_surface(
        _point_mesh_size_square(fill(0.8,4)),1;min_angle_deg=20)
    @test validate(uniform_mesh).ok
    @test nnodes(uniform_mesh)==20
    @test ntris(uniform_mesh)==26
    @test mesh_crc(uniform_mesh).sha==
          "5a9d9d061f5b70dd246e0f64a5b43b534a8c5655bd2a1faa7f32f5083daceeb9"

    periodic=_point_mesh_size_square([0.4,0.8,0.8,0.4])
    set_periodic!(periodic,1,[2],[4],(
        1.0,0.0,0.0,2.0,
        0.0,1.0,0.0,0.0,
        0.0,0.0,1.0,0.0,
        0.0,0.0,0.0,1.0))
    periodic_mesh=mesh_model_surface(periodic,1)
    @test validate(periodic_mesh).ok
    periodic_nodes=model_periodic_nodes(periodic,periodic_mesh,1,2)
    @test length(periodic_nodes.slave_nodes)==
          length(periodic_nodes.master_nodes)==6
    @test mesh_crc(periodic_mesh).sha==
          "b7370fc2509ece20fb4ad847b1b0a4786618b848b545e9222d5a365ccd111960"
    for (slave,master) in zip(periodic_nodes.slave_nodes,periodic_nodes.master_nodes)
        @test periodic_mesh.coords[:,slave]==periodic_mesh.coords[:,master].+[2.0,0.0,0.0]
    end
    for mesh in (asymmetric_mesh,merged_mesh,uniform_mesh,periodic_mesh)
        @test sum(triangle_area((node(mesh,i) for i in cell)...)
                  for cell in eachcol(mesh.tris))≈4.0 atol=2e-14
    end

    expressions=_execute_point_mesh_size_source(raw"""
        Point(1)={0,0,0,1}; Point(2)={1,0,0,1};
        Point(3)={1,1,0,1}; Point(4)={0,1,0,1};
        MeshSize {1:4}=0.9;
        selected[]={2,4,3}; MeshSize {selected[{0,1}]}=0.5;
        base=1; MeshSize {Max(1,base)+2}=0.6;
        Characteristic Length {base}=0.7;
        Point(newp)={2,2,0,1}; MeshSize {newp-1}=0.8;
        """)
    @test sort!(collect(keys(expressions.model.points)))==collect(1:5)
    @test expressions.model.point_size==Dict(
        1=>0.7,2=>0.5,3=>0.6,4=>0.5,5=>0.8)

    # `GModel::setMeshSize` silently skips unknown tags, empty selectors, and
    # topology queries it does not consume — the `.geo` statement records no
    # diagnostic and applies to the resolvable subset. A nonpositive size is
    # stored: the mesher reports it (below).
    silent_sources=(
        ("Point(1)={0,0,0,1}; MeshSize {1,99}=0.5;",Dict(1=>0.5)),
        ("MeshSize {1}=0.5; Point(1)={0,0,0,1};",Dict(1=>1.0)),
        ("Point(1)={0,0,0,1}; MeshSize {1}=0;",Dict(1=>-0.0)),
        ("Point(1)={0,0,0,1}; MeshSize {1}=-0.1;",Dict(1=>-0.1)),
        ("Point(1)={0,0,0,1}; MeshSize {}=0.5;",Dict(1=>1.0)),
        ("MeshSize {:}=0.5;",Dict{Int,Float64}()),
        ("Point(1)={0,0,0,1}; MeshSize{PointsOf{}}=0.5;",Dict(1=>1.0)),
        ("Point(1)={0,0,0,1}; MeshSize{Boundary{Point{1};}}=0.5;",
            Dict(1=>1.0)),
    )
    for (source,expected) in silent_sources
        silent=_execute_point_mesh_size_source(source)
        @test isempty(silent.errors)
        @test silent.model.point_size==expected
        # an explicit zero is not the unsized 0.0 of a Point without a size
        @test all(((tag,size),)->silent.model.point_size[tag]===size,expected)
    end
    # Gmsh 4.15.2 meshes with a nonpositive prescribed size as an error at
    # each evaluation, taking the model size there: 2 nodes for a unit Line
    # sized 0 or -1 at both ends (189 at one end), 6 without any size.
    line="Point(1)={0,0,0,0.1}; Point(2)={1,0,0,0.1}; Line(1)={1,2};"
    for (setting,nodes) in (("MeshSize {1,2}=0;",2),("MeshSize {1,2}=-1;",2),
                            ("MeshSize {2}=0;",189))
        meshed=redirect_stdout(devnull) do
            redirect_stderr(devnull) do
                _execute_point_mesh_size_source(line*setting;mesh_dim=1)
            end
        end
        @test any(contains("Wrong mesh element size lc = 0"),meshed.errors)
        if Sys.ARCH===:x86_64 || nodes==2
            @test size(meshed.mesh.coords,2)==nodes
        else
            @test 150<size(meshed.mesh.coords,2)<230
        end
    end
    unsized=_execute_point_mesh_size_source(
        "Point(1)={0,0,0}; Point(2)={1,0,0}; Line(1)={1,2};";mesh_dim=1)
    @test isempty(unsized.errors)
    @test size(unsized.mesh.coords,2)==6

    limit=Tessella.IO._MAX_GEO_LIST_ITEMS;half=limit÷2+1
    invalid_sources=(
        "Point(1)={0,0,0,1}; MeshSize{PointsOf{Surface{99};}}=0.5;"=>
            "unknown Surface[99]",
        "SetFactory(\"OpenCASCADE\"); Sphere(1)={0,0,0,0.5}; " *
            "MeshSize{PointsOf{Volume{99};}}=0.5;"=>"unknown Volume[99]",
        "Point(1)={0,0,0,1}; MeshSize{PointsOf{Surface{1}}}=0.5;"=>
            "every PointsOf entity block must end with a semicolon",
        "Point(1)={0,0,0,1}; MeshSize{PointsOf{Surface{};}}=0.5;"=>
            "entity list is empty",
        "Point(1)={0,0,0,1}; MeshSize{PointsOf{Surface{-2147483648};}}=0.5;"=>
            "magnitude exceeds Int32",
        "Point(1)={0,0,0,1}; MeshSize{PointsOf{Point{1:$half}; Point{1:$half};}}=0.5;"=>
            "PointsOf expands beyond $limit entities",
        "Point(1)={0,0,0,1}; MeshSize{PointsOf{Curve Loop{1};}}=0.5;"=>
            "supports Point, Curve/Line, Surface, and Volume blocks",
        "Physical Curve(\"bad\",1)=Boundary{Surface{99};};"=>
            "unknown Surface[99]",
        "SetFactory(\"OpenCASCADE\"); Cone(1)={0,0,0,0,0,1,0.5,0.2}; " *
            "Physical Surface(\"bad\",1)=CombinedBoundary{Volume{99};};"=>
            "unknown Volume[99]",
        "Physical Curve(\"bad\",1)=Boundary{Volume{1};};"=>
            "requires Surface blocks; got Volume",
        "Physical Volume(\"bad\",1)=Boundary{Volume{1};};"=>
            "there is no dimension-4 entity boundary",
        "Point(1)={0,0,0,1}; Point(2)={1,0,0,1}; Line(1)={1,2}; " *
            "Physical Point(\"bad\",1)=CombinedBoundary{Curve{1,1};};"=>
            "matched no entities after boundary cancellation",
        "Physical Curve(\"bad\",1)=Boundary{Surface{1}};"=>
            "every Boundary entity block must end with a semicolon",
        "Physical Curve(\"bad\",1)=Boundary{};"=>
            "Boundary must contain at least one entity block",
        "Physical Curve(\"bad\",1)=Boundary{Surface{-2147483648};};"=>
            "magnitude exceeds Int32",
        "Physical Point(\"bad\",1)=Boundary{Curve{1:$half}; Curve{1:$half};};"=>
            "Boundary expands beyond $limit entities",
        "Physical Point(\"bad\",1)=Boundary{Point{1};};"=>
            "requires Curve/Line blocks",
        "Physical Surface(\"bad\",1)=Closest{0,0,0}{Surface{1};};"=>
            "unsupported topology query",
        "Physical Curve(\"bad\",1)=PointsOf{Surface{1};};"=>
            "can only populate a Physical Point group",
    )
    for (source,message) in invalid_sources
        err=_point_mesh_size_error(source)
        @test err isa ArgumentError
        @test occursin(message,sprint(showerror,err))
    end

    # A materialized Box has explicit shell topology, so CombinedBoundary
    # resolves to its six faces exactly as Gmsh's OCC `addBox` does.
    box_boundary=_execute_point_mesh_size_source(
        "SetFactory(\"OpenCASCADE\"); Box(1)={0,0,0,1,1,1}; " *
        "Physical Surface(\"shell\",1)=CombinedBoundary{Volume{1};};")
    @test box_boundary.model.physical[(2,1)]==collect(1:6)

    # `PointsOf{Volume{1}}` resolves to the eight materialized corners, which
    # accept explicit mesh-size constraints like any other Point.
    box_points_of=_execute_point_mesh_size_source(
        "SetFactory(\"OpenCASCADE\"); Box(1)={0,0,0,1,1,1}; " *
        "MeshSize{PointsOf{Volume{1};}}=0.5;")
    @test box_points_of.model.point_size==Dict(tag=>0.5 for tag in 1:8)

    # The same holds for materialized OCC primitives: a Cylinder's two rim
    # Points take the size and `CombinedBoundary` yields its three faces.
    cylinder_points_of=_execute_point_mesh_size_source(
        "SetFactory(\"OpenCASCADE\"); Cylinder(1)={0,0,0,0,0,1,0.5}; " *
        "MeshSize{PointsOf{Volume{1};}}=0.5;")
    @test cylinder_points_of.model.point_size==Dict(1=>0.5,2=>0.5)
    cylinder_boundary=_execute_point_mesh_size_source(
        "SetFactory(\"OpenCASCADE\"); Cylinder(1)={0,0,0,0,0,1,0.5}; " *
        "Physical Surface(\"shell\",1)=CombinedBoundary{Volume{1};};")
    @test cylinder_boundary.model.physical[(2,1)]==[1,2,3]

    # 2^21 copies of a square's surface bound more curves than a list holds.
    boundary_expansion_error=_point_mesh_size_error("""
        s[]={1};
        For i In {1:21}
            s[]+=s[];
        EndFor
        Point(1)={0,0,0,1}; Point(2)={1,0,0,1};
        Point(3)={1,1,0,1}; Point(4)={0,1,0,1};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(1)={1:4}; Plane Surface(1)={1};
        Physical Curve("bounded",1)=Boundary{Surface{s[]};};
        """)
    @test boundary_expansion_error isa ArgumentError
    @test occursin(
        "Boundary expands beyond $limit entities",
        sprint(showerror,boundary_expansion_error))

end
