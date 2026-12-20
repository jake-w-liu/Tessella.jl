# `.geo` Boolean operand groups — the upstream
# `'{' ListOfShapes BooleanOption '}'` production (Gmsh.y `Boolean`/
# `BooleanShape`). Operand members are `ListOfShapes` items of any
# dimension (`Point`/`Curve`/`Line`/`Surface`/`Volume` blocks, `Line` as
# the `Curve` lexer alias, `GeoEntity{d}` clauses, `Physical`/`Parent`
# selectors, `:` wildcards and inline `Kind(tag) = ...` definitions), then
# the trailing `Delete`/`Recursive Delete` option with an optional `FExpr`
# gate. Operand lists reduce — side effects included — before the
# OpenCASCADE factory gate upstream, so resolution happens even under
# built-in. Typed OCC solids and mixed-dimensional operations use the
# same native kernel as `model.occ.*`. Operand dims the bounded kernel cannot
# map outside orthogonal arrangements surface a diagnostic plus the recoverable
# `Could not apply boolean operator`, and the statement stream continues.

using Test
using Tessella

function _execute_geo_source(source::AbstractString;mesh_dim=0)
    mktempdir() do dir
        path=joinpath(dir,"script.geo")
        write(path,source)
        execute_geo(path;mesh_dim=mesh_dim)
    end
end

# A unit box plus a `1×1` wall exactly covering its mid-plane — the
# `occ.fragment` volume-by-surface fixture from the API suite.
const _BOX_WALL="""
    SetFactory("OpenCASCADE");
    Box(1) = {0,0,0, 1,1,1};
    Rectangle(7) = {0,0,0.5, 1,1};
"""

@testset "volume fragmented by a surface wall" begin
    ex=_execute_geo_source(_BOX_WALL * """
        BooleanFragments{ Volume{1}; Delete; }{ Surface{7}; Delete; }
        """)
    @test isempty(ex.errors)
    # two half-volumes; the wall rebounds at its own tag
    @test sort(collect(keys(ex.model.volumes)))==[1,2]
    @test haskey(ex.model.surfaces,7)
    # the standalone `Boolean` term form takes the same operands — its
    # production carries no `tEND`, so a trailing `;` is the stray-token
    # syntax error upstream reports
    ex=_execute_geo_source(_BOX_WALL * """
        BooleanFragments{ Volume{1}; Delete; }{ Surface{7}; Delete; };
        """)
    @test ex.errors==["syntax error (;)"]
    @test sort(collect(keys(ex.model.volumes)))==[1,2]
    # tagged form with a multi-piece result — upstream `_multiBind` binds
    # the first top-dim piece at the tag (a half-box, six faces, mass 0.5),
    # reports `Msg::Error` on the second and drops the unbound remainder;
    # `booleanOperator` still returns true so no `Could not apply` follows
    # (verified live against Gmsh 4.15.2)
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Rectangle(7) = {-0.5,-0.5,0.5, 2,2};
        BooleanFragments(9) = { Volume{1}; Delete; }{ Surface{7}; Delete; };
        """)
    @test ex.errors==["Cannot bind multiple volumes to single tag 9"]
    @test sort(collect(keys(ex.model.volumes)))==[9]
    @test length(ex.model.surfaces)==6
end

# A unit box plus a `2×2` wall overhanging its footprint — the sheet's
# rim survives a `Surface - Volume` cut as the outside frame, and its
# interior patch is the `Volume ∩ Surface` section.
const _BOX_OVERHANG="""
    SetFactory("OpenCASCADE");
    Box(1) = {0,0,0, 1,1,1};
    Rectangle(7) = {-0.5,-0.5,0.5, 2,2};
"""

@testset "surface object operands" begin
    # sheet minus volume keeps the outside frame, rebound at its own tag
    ex=_execute_geo_source(_BOX_OVERHANG * """
        BooleanDifference{ Surface{7}; Delete; }{ Volume{1}; Delete; }
        """)
    @test isempty(ex.errors)
    @test isempty(ex.model.volumes)
    @test haskey(ex.model.surfaces,7)
    # volume ∩ sheet yields the section sheet
    ex=_execute_geo_source(_BOX_OVERHANG * """
        BooleanIntersection{ Volume{1}; Delete; }{ Surface{7}; Delete; }
        """)
    @test isempty(ex.errors)
    @test isempty(ex.model.volumes)
    @test haskey(ex.model.surfaces,7)
end

@testset "volume-only operands preserve retained shapes" begin
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {0.5,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; Delete; }{ Volume{2}; Delete; }
        """)
    @test isempty(ex.errors)
    @test length(ex.model.volumes)==1
    # `Recursive Delete` is accepted and treated like `Delete` upstream
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {0.5,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; Recursive Delete; }
                    { Volume{2}; Recursive Delete; }
        """)
    @test isempty(ex.errors)
    @test length(ex.model.volumes)==1
    # `Delete FExpr` gates: `Delete 0` keeps the object, `Delete 1`
    # removes the tool — the union rebinds at the post-removal maximum
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {0.5,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; Delete 0; }{ Volume{2}; Delete 1; }
        """)
    @test isempty(ex.errors)
    @test sort(collect(keys(ex.model.volumes)))==[1,2]
    # Gmsh 4.15.2 retains the x=0 wall, including its orientation,
    # and numbers five new faces after the surviving maximum.
    m=ex.model
    @test m.surface_loops[only(m.volumes[1])]==[-1,2,-3,4,-5,6]
    sh=m.surface_loops[only(m.volumes[2])]
    @test -1 in sh
    @test sort(abs.(sh))==[1,7,8,9,10,11]
    @test (length(m.points),length(m.curves),length(m.surfaces))==(12,20,11)
    # Both retained end walls share their edges with the new side faces.
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {0.5,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; }{ Volume{2}; }
        """)
    @test isempty(ex.errors)
    m=ex.model
    @test sort(collect(keys(m.volumes)))==[1,2,3]
    sh=m.surface_loops[only(m.volumes[3])]
    @test -1 in sh && 8 in sh
    @test sort(abs.(sh))==[1,8,13,14,15,16]
    @test (length(m.points),length(m.curves),length(m.surfaces))==(16,28,16)
    for sf in sh
        wire=m.loops[only(m.surfaces[abs(sf)])]
        edges=[c>0 ? m.curves[c] : reverse(m.curves[-c]) for c in wire]
        @test all(last(edges[i])==first(edges[mod1(i+1,length(edges))])
                  for i in eachindex(edges))
    end
    # disjoint difference honours the same flags
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {5,0,0, 1,1,1};
        BooleanDifference{ Volume{1}; Delete 0; }{ Volume{2}; Delete 1; }
        """)
    @test isempty(ex.errors)
    @test sort(collect(keys(ex.model.volumes)))==[1]
end

@testset "operand member forms" begin
    # `Line` is the upstream `tCurve` lexer alias — it resolves to a
    # dim-1 operand, which the bounded kernel then rejects atomically
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Point(13) = {0,0,0}; Point(14) = {1,0,0};
        Curve(13) = {13,14};
        BooleanUnion{ Line{13}; }{ Line{13}; }
        Point(30) = {2,0,0};
        """)
    @test any(err->occursin("dimension 1 are not yet supported",err),
              ex.errors)
    @test "Could not apply boolean operator" in ex.errors
    @test haskey(ex.model.points,30)
    # `GeoEntity{d}{tags}` clauses — dim-2 GeoEntity tool
    ex=_execute_geo_source(_BOX_WALL * """
        BooleanFragments{ Volume{1}; Delete; }{ GeoEntity{2}{7}; Delete; }
        """)
    @test isempty(ex.errors)
    @test sort(collect(keys(ex.model.volumes)))==[1,2]
    # `:` wildcard and `Physical` selectors resolve to operand entities —
    # the physical group member unions with the explicit tool volume
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {0.5,0,0, 1,1,1};
        Physical Volume(5) = {1};
        BooleanUnion{ Physical Volume{5}; Delete; }{ Volume{2}; Delete; }
        """)
    @test isempty(ex.errors)
    @test only(keys(ex.model.volumes))==1
    # With both operands deleted, numbering restarts at one.
    @test sort(abs.(ex.model.surface_loops[only(ex.model.volumes[1])]))==1:6
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {0.5,0,0, 1,1,1};
        BooleanUnion{ Volume{:}; Delete; }{ }
        """)
    @test isempty(ex.errors)
    @test length(ex.model.volumes)==1
    # an inline `Kind(tag) = ...` definition is a `Shape` member — its
    # side effect lands and the entity joins the operand list
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; Point(9) = {9,9,9}; }{ }
        """)
    @test haskey(ex.model.points,9)
    @test any(err->occursin("dimension 0 are not yet supported",err),
              ex.errors)
    @test "Could not apply boolean operator" in ex.errors
end

@testset "operand-group grammar tail" begin
    # a `Delete` clause anywhere but the tail cannot be the BooleanOption
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; Delete; Volume{1}; }{ Volume{1}; }
        Point(30) = {3,0,0};
        """)
    @test any(err->occursin("must close its",err),ex.errors)
    @test haskey(ex.model.points,30)
    # `Delete{..}` is the entity-delete action — not a BooleanOption
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; }{ Volume{1}; Delete{1}; }
        """)
    @test any(err->occursin("malformed operand clause",err),ex.errors)
    # `;;`/leading `;` and a missing member `tEND` are syntax errors
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Volume{1};; }{ Volume{1}; }
        """)
    @test "syntax error (;)" in ex.errors
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Volume{1} }{ Volume{1}; }
        """)
    @test "syntax error (})" in ex.errors
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; Delete }{ Volume{1}; }
        """)
    @test "syntax error (})" in ex.errors
    # a `Name{..}` transform/action is not a `ListOfShapes` member
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Duplicata{ Volume{1}; }; }{ Volume{1}; }
        """)
    @test any(err->occursin("not a Boolean operand member",err),ex.errors)
end

@testset "operand application diagnostics" begin
    # tags that resolve to no live entity report the OCC lookup pair
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanFragments{ Volume{1}; }{ Surface{9}; }
        Point(30) = {3,0,0};
        """)
    @test "Unknown OpenCASCADE entity of dimension 2 with tag 9" in
          ex.errors
    @test "Could not apply boolean operator" in ex.errors
    @test haskey(ex.model.points,30)
    # an empty object group is upstream's early `return true` no-op
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanFragments{ }{ Volume{1}; }
        BooleanFragments{ }{ Point{1}; }
        """)
    @test isempty(ex.errors)
    @test sort(collect(keys(ex.model.volumes)))==[1]
    # a lone operand maps to itself (A ∪ ∅, A \ ∅, fragments of one arg)
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; }{ }
        """)
    @test isempty(ex.errors)
    @test sort(collect(keys(ex.model.volumes)))==[1]
end

@testset "built-in factory gating" begin
    # the bare `Boolean` term reports the OCC-kernel diagnostic…
    ex=_execute_geo_source("""
        Point(1)={0,0,0};
        BooleanUnion{Volume{1};}{Volume{1};};
        Point(2)={1,0,0};
        """)
    @test "Boolean operators only available with OpenCASCADE " *
          "geometry kernel" in ex.errors
    @test haskey(ex.model.points,2)
    # …while the tagged `BooleanShape` statement silently no-ops upstream
    ex=_execute_geo_source("""
        Point(1)={0,0,0};
        BooleanUnion(3) = {Volume{1};}{Volume{1};};
        Point(2)={1,0,0};
        """)
    @test isempty(ex.errors)
    @test isempty(ex.model.volumes)
    # operand `ListOfShapes` side effects still land before the gate —
    # the inline `Shape` definition executes either way upstream
    ex=_execute_geo_source("""
        BooleanUnion{ Point(7)={1,0,0}; }{ };
        """)
    @test haskey(ex.model.points,7)
    @test "Boolean operators only available with OpenCASCADE " *
          "geometry kernel" in ex.errors
end

@testset "orthogonal fragments split a through line on a shared sheet" begin
    source="""
    SetFactory("OpenCASCADE");
    Mesh.MeshSizeMin=0.23; Mesh.MeshSizeMax=0.3;
    Box(1)={0,0,0,1,1,1};
    Rectangle(7)={0,0,0.5,1,1};
    Point(50)={0.5,0.5,0};
    Point(51)={0.5,0.5,1};
    Line(55)={50,51};
    BooleanFragments{Volume{1};Delete;}{Surface{7};Curve{55};Point{50,51};Delete;}
    regions[]=Volume In BoundingBox{-0.01,-0.01,-0.01,1.01,1.01,1.01};
    wall[]=Surface In BoundingBox{-0.01,-0.01,0.49,1.01,1.01,0.51};
    probe[]=Curve In BoundingBox{0.49,0.49,-0.01,0.51,0.51,1.01};
    Physical Volume("air",11)={regions[]};
    Physical Surface("wall",12)={wall[]};
    Physical Curve("line",13)={probe[]};
    Physical Point("pin",14)={51};
    """
    mktempdir() do dir
        geo=joinpath(dir,"through.geo")
        file=joinpath(dir,"through.msh")
        write(geo,source)
        Tessella.CLI.main(["-3",geo,"-format","msh2","-o",file])
        mesh=read_mixed_msh(file)
        @test validate(mesh).ok
        @test mesh.physical_names==Dict((0,14)=>"pin",(1,13)=>"line",
                                         (2,12)=>"wall",(3,11)=>"air")
        pins,wire,wall,air=(only(b for b in mesh.blocks if b.msh==t) for t in (15,1,2,4))
        @test mesh.coords[:,only(pins.nodes)]==[0.5,0.5,1.0]
        @test all(==(13),wire.tags) && all(==(12),wall.tags) && all(==(11),air.tags)
        @test all(==(0.5),mesh.coords[3,wall.nodes])
        @test all(==(0.5),mesh.coords[1:2,vec(wire.nodes)])
        @test sum(abs(mesh.coords[3,a]-mesh.coords[3,b]) for (a,b) in eachcol(wire.nodes))≈1
        triangles=Set(Tuple(sort(q)) for q in eachcol(wall.nodes))
        @test length(triangles)==length(wall.tags)
        hits=Dict(t=>0 for t in triangles)
        edges=Set{Tuple{Int32,Int32}}()
        for tet in eachcol(air.nodes)
            a,b,c,d=sort(tet)
            for face in ((a,b,c),(a,b,d),(a,c,d),(b,c,d))
                face in triangles && (hits[face]+=1)
            end
            for edge in ((a,b),(a,c),(a,d),(b,c),(b,d),(c,d))
                push!(edges,edge)
            end
        end
        @test all(==(2),values(hits))
        @test all(e->minmax(e...) in edges,eachcol(wire.nodes))
        shared=intersect(Set(wire.nodes),Set(wall.nodes))
        @test mesh.coords[:,only(shared)]==[0.5,0.5,0.5]
    end
end

@testset "orthogonal terminals can be imprinted without a tool sheet" begin
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1)={0,0,0,1,1,1};
        Point(50)={0,0.25,0};
        Point(51)={0,0.75,1};
        BooleanFragments{Volume{1};Delete;}{Point{50,51};Delete;}
        Line(100)={50,51};
        port[]=Surface In BoundingBox{-1e-5,-1e-5,-1e-5,1e-5,1.00001,1.00001};
        Curve{100} In Surface{port[0]};
        """)
    @test isempty(ex.errors)
    @test length(ex.model.volumes)==1
    @test ex.model.curves[100]==(50,51)
    for p in (50,51)
        @test count(ab->p in ab,values(ex.model.curves))==3
    end
    face=Int(only(ex.lists["port"]))
    @test (1,100) in ex.model.embeds[(2,face)]
end

@testset "coaxial square bore retains both annular end faces" begin
    # A 1 mm absolute probe on the end face of a 2.5 mm tube crosses
    # the outer wall and lands inside the bore.
    for u in (1.0, 1e-3, 1e-4)
        ex=_execute_geo_source("""
            SetFactory("OpenCASCADE");
            u=$u;
            Box(1)={4.25*u,-1.25*u,-10.5*u,2.5*u,2.5*u,10.5*u};
            Box(2)={5*u,-0.5*u,-10.5*u,u,u,10.5*u};
            BooleanDifference(3)={Volume{1};Delete;}{Volume{2};Delete;};
            v=Mass Volume{3};
            c()=CenterOfMass Volume{3};
            """)
        @test isempty(ex.errors)
        @test ex.values["v"]≈(2.5^2-1)*10.5*u^3 rtol=1e-10
        @test ex.lists["c"]≈u.*[5.5,0.0,-5.25] rtol=1e-10
        @test count(loops->length(loops)==2,values(ex.model.surfaces))==2
    end
end

@testset "Captured and diagonal feeds retain their curve and both endpoints" begin
    for (a,b,c,d,capture) in ((0.5,0.5,0.5,0.5,true),(0.2,0.2,0.8,0.7,false),
                               (0.2,0.2,0.8,0.7,true))
        op="BooleanFragments{Volume{1};Delete;}{Curve{55};Point{50,51};Delete;}"
        ex=_execute_geo_source("""
            SetFactory("OpenCASCADE");
            Box(1)={0,0,0,1,1,1};
            Point(50)={$a,$b,0}; Point(51)={$c,$d,1}; Line(55)={50,51};
            $(capture ? "v()="*op*";" : op)
            """;mesh_dim=3)
        @test isempty(ex.errors)
        @test length(ex.model.volumes)==1
        @test validate(ex.mesh).ok && size(ex.mesh.tets,2)>0
        @test ex.model.curves[55]==(50,51)
        @test (1,55) in ex.model.embeds[(3,1)]
        @test (0,50) in ex.model.embeds[(2,5)]
        @test (0,51) in ex.model.embeds[(2,6)]
        # One result per distinct dim-tag, in Gmsh's traversal order.
        capture && @test ex.lists["v"]==[1,1,2,3,4,5,6,55,50,51]
    end
end

@testset "A destructive fragment list can end with an empty tool block" begin
    # The paired terminal GEO groups the air volume and its probes together.
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1)={0,0,0,1,1,1};
        Point(50)={0,0.5,0.25}; Point(51)={0,0.5,0.75}; Line(55)={50,51};
        BooleanFragments{Volume{1}; Curve{55}; Point{50,51}; Delete;}{}
        Physical Curve("terminal",31)={55};
        """;mesh_dim=3)
    @test isempty(ex.errors)
    @test length(ex.model.volumes)==1
    @test ex.model.physical[(1,31)]==[55]
    # Gmsh 4.15.2 rebinds these on-face points to 9 and 10.
    @test ex.model.curves[55]==(9,10)
    @test ex.model.points[9]==(0.0,0.5,0.25)
    @test ex.model.points[10]==(0.0,0.5,0.75)
    @test (1,55) in ex.model.embeds[(2,1)]
    @test validate(ex.mesh).ok && size(ex.mesh.tets,2)>0
end

@testset "GEO fragments preserve curve and point operand order" begin
    prefix="""
        SetFactory("OpenCASCADE");
        Point(1)={0,0,0}; Point(2)={1,0,0}; Line(10)={1,2};
        """
    ex=_execute_geo_source(prefix*"""
        Point(3)={0.5,-1,0}; Point(4)={0.5,1,0}; Line(20)={3,4};
        v()=BooleanFragments{Curve{10};Delete;}{Curve{20};Delete;};
        """)
    @test isempty(ex.errors)
    @test ex.lists["v"]==[1,2,3,4]
    @test length(ex.model.points)==5
    @test ex.model.points[2]==(0.5,0.0,0.0)
    @test length(ex.model.curves)==4 && all(e->2 in e,values(ex.model.curves))
    for (obj,tool) in (("Point{3}","Curve{10}"),("Curve{10}","Point{3}"))
        ex=_execute_geo_source(prefix*"""
            Point(3)={0.5,0,0};
            v()=BooleanFragments{$obj;Delete;}{$tool;Delete;};
            """)
        @test isempty(ex.errors)
        @test ex.lists["v"]==[1,2,3]
        @test length(ex.model.curves)==2 && all(e->3 in e,values(ex.model.curves))
        @test ex.model.points[3]==(0.5,0.0,0.0)
    end
end

# Mixed fragments outside the orthogonal arrangement run through the BREP
# kernel like any other OCC Boolean; Gmsh 4.15.2 applies every one of these
# without an error. 300 points beyond the arrangement's 256-interval lattice
# limit, a Field defined before the fragment, a second box that is not an
# object, a cylinder and a sphere all leave the probe embedded in its volume
# (entity counts from Gmsh). Without Delete on an operand the BREP kernel
# does not yet build mixed fragments: the statement reports it, where Gmsh
# keeps the object as Volume 1 beside a new Volume 2 holding the probe
# (10/13/8/2), or embeds the probe in Volume 1 for kept tools (10/13/6/1).
@testset "mixed-dimensional fragments outside the arrangement use the BREP kernel" begin
    box="""
        SetFactory("OpenCASCADE");
        Box(1)={0,0,0,1,1,1};
        """
    probe="Point(50)={0.5,0.5,0};Point(51)={0.5,0.5,1};Line(55)={50,51};\n"
    counts(model)=[count(e->first(e)==d,Tessella.Model.model_entities(model)) for d in 0:3]
    embedded(model,volume)=haskey(model.embeds,(3,volume)) && (1,55) in model.embeds[(3,volume)]
    for statement in ("v()=BooleanFragments{Volume{1};}{Curve{55};Point{50,51};Delete;};",
                      "BooleanFragments{Volume{1};}{Curve{55};Point{50,51};}")
        ex=_execute_geo_source(box*probe*statement*"\n")
        @test any(e->occursin("Could not apply boolean operator",e),ex.errors)
        @test_broken counts(ex.model)==[10,13,8,2]
        @test_broken embedded(ex.model,2)
    end
    ex=_execute_geo_source(box*"Point(50)={0.2,0.2,0};Point(51)={0.8,0.7,1};Line(55)={50,51};\n"*
        "BooleanFragments{Volume{1};Delete;}{Curve{55};Point{50,51};}\n")
    @test any(e->occursin("Could not apply boolean operator",e),ex.errors)
    @test_broken embedded(ex.model,1)
    for (setup,statement) in (
            (probe*"Field[1]=MathEval;Field[1].F=\"0.3\";\n",
             "BooleanFragments{Volume{1};Delete;}{Curve{55};Point{50,51};Delete;}"),)
        ex=_execute_geo_source(box*setup*statement*"\n";mesh_dim=3)
        @test isempty(ex.errors)
        @test counts(ex.model)==[10,13,6,1]
        @test (1,55) in ex.model.embeds[(3,1)]
        @test validate(ex.mesh).ok && size(ex.mesh.tets,2)>0
    end
    points=join(("Point($(100+i))={$(i/301),0.5,0.5};" for i in 1:300),"\n")*"\n"
    ex=_execute_geo_source(box*points*
        "BooleanFragments{Volume{1};Delete;}{Point{101:400};Delete;}\n";mesh_dim=3)
    @test isempty(ex.errors)
    @test counts(ex.model)==[308,12,6,1]
    @test count(e->first(e)==0,ex.model.embeds[(3,1)])==300
    @test validate(ex.mesh).ok && size(ex.mesh.tets,2)>0
    for (setup,objects,counted) in (
            ("Box(1)={0,0,0,1,1,1};\nBox(2)={3,0,0,1,1,1};\nPoint(50)={0.5,0.5,0.5};\n",
             "Volume{1}",[17,24,12,2]),
            ("Cylinder(1)={0,0,0,0,0,1,0.5};\nPoint(50)={0,0,0.5};\n",
             "Volume{1}",[3,3,3,1]),
            ("Box(1)={0,0,0,1,1,1};\nSphere(2)={3,0,0,0.5};\nPoint(50)={0.5,0.5,0.5};\n",
             "Volume{1,2}",[11,15,7,2]))
        ex=_execute_geo_source("SetFactory(\"OpenCASCADE\");\n"*setup*
            "BooleanFragments{$objects;Delete;}{Point{50};Delete;}\n")
        @test isempty(ex.errors)
        @test counts(ex.model)==counted
        @test (0,50) in ex.model.embeds[(3,1)]
    end
end
