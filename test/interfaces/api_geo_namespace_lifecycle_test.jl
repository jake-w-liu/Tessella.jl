module GeoNamespaceLifecycleChecks
using Test,Tessella
const A=Tessella.API
@testset "GEO merge preserves its language and allocator; open resets them atomically" begin
    A.initialize();A.option("General.Terminal",0)
    try
        mktempdir() do directory
            first=joinpath(directory,"initial.geo")
            write(first,"n=7;xs[]={1,2};msg=\"λ\";Point(1)={0,0,0,1};\n"*
                "Macro later\nPoint(newp)={n,0,0,1};\nReturn\n")
            second=joinpath(directory,"merge.geo")
            write(second,"n+=1;v=external[1];xs[1]=9;msg=StrCat(msg,\"tail\");Call later;\n")
            @test A.open(first)===nothing
            A.parser.set_number("external",[11.,12.]);A.onelab.set_number("keep",[4.])
            @test A.merge(second)===nothing
            @test A.parser.get_number("n")==[8.]
            @test A.parser.get_number("v")==[12.]
            @test A.parser.get_number("xs")==[1.,9.]
            @test A.parser.get_string("msg")==["λtail"]
            @test A.model.get_entities()==[(0,1),(0,2)]
            @test A.model.get_value(0,2,Float64[])==[8.,0.,0.]
            before=A.model.get_entities()
            write(second,"n=99;SetNumber(\"keep\",99);Point(99)={99,0,0,1};Exit 7;\n")
            @test_throws ArgumentError A.merge(second)
            @test A.parser.get_number("n")==[8.] && A.model.get_entities()==before
            @test A.onelab.get_number("keep")==[4.]
            mesh=joinpath(directory,"point.msh");write(mesh,"invalid")
            @test_throws ArgumentError A.open(mesh)
            @test A.parser.get_number("n")==[8.] && A.model.get_entities()==before
            write(mesh,"\$MeshFormat\n2.2 0 8\n\$EndMeshFormat\n\$Nodes\n1\n"*
                "1 0 0 0\n\$EndNodes\n\$Elements\n1\n1 15 2 0 1 1\n\$EndElements\n")
            @test A.open(mesh)===nothing
            @test isempty(A.parser.get_number("n")) && isempty(A.parser.get_string("msg"))
            @test isnothing(A._ONELAB_LIVE_GEO[])
            @test A.onelab.get_number("keep")==[4.]
            write(second,"Point(newp)={2,0,0,1};\n")
            @test A.parser.parse(second)===nothing
            @test A.model.get_entities()==[(0,1),(0,2)]
            @test A.model.get_value(0,2,Float64[])==[2.,0.,0.]
        end
    finally
        A.finalize()
    end
end

@testset "Matched MSH open resets GEO namespace while merge preserves it" begin
    for operation in (A.open,A.merge)
        A.initialize();A.option("General.Terminal",0)
        try
            mktempdir() do directory
                geo=joinpath(directory,"initial.geo")
                write(geo,"n=7;msg=\"λ\";Point(1)={0,0,0,1};\n"*
                    "Macro later\nPoint(newp)={n,0,0,1};\nReturn\n")
                mesh=joinpath(directory,"point.msh")
                A.open(geo);A.option("Geometry.MatchGeomAndMesh",1)
                A.parser.set_number("external",[11.,12.])
                A.onelab.set_number("keep",[4.])
                previous_namespace=A._ONELAB_LIVE_GEO[]
                write(mesh,"invalid")
                @test_throws ArgumentError operation(mesh)
                @test A.parser.get_number("n")==[7.]
                @test A.parser.get_string("msg")==["λ"]
                @test A._ONELAB_LIVE_GEO[]===previous_namespace
                write(mesh,"\$MeshFormat\n2.2 0 8\n\$EndMeshFormat\n\$Nodes\n1\n"*
                    "1 0 0 0\n\$EndNodes\n\$Elements\n1\n1 15 2 0 1 1\n\$EndElements\n")
                before=A.model.list()
                @test operation(mesh)===nothing
                @test A.model.list()==before
                @test A.model.get_entities()==[(0,1)]
                @test first(A.mesh.get_nodes())==[1]
                @test A.onelab.get_number("keep")==[4.]
                second=joinpath(directory,"next.geo")
                if operation===A.open
                    @test isempty(A.parser.get_number("n"))
                    @test isempty(A.parser.get_number("external"))
                    @test isempty(A.parser.get_string("msg"))
                    @test isnothing(A._ONELAB_LIVE_GEO[])
                    write(second,"Point(newp)={2,0,0,1};\n")
                else
                    @test A.parser.get_number("n")==[7.]
                    @test A.parser.get_number("external")==[11.,12.]
                    @test A.parser.get_string("msg")==["λ"]
                    @test A._ONELAB_LIVE_GEO[]===previous_namespace
                    write(second,"n+=1;Call later;\n")
                end
                @test A.parser.parse(second)===nothing
                @test A.model.get_entities()==[(0,1),(0,2)]
                @test A.model.get_value(0,2,Float64[])==
                    [operation===A.open ? 2. : 8.,0.,0.]
            end
        finally
            A.finalize()
        end
    end
end

# `Geometry.MatchGeomAndMesh` grafts a merged mesh onto the model through
# `GeomMeshMatcher::match`. These files number their entities differently
# from the model, so the pairing is geometric.
function _matched_counts(directory,geo,files)
    for (name,text) in files
        write(joinpath(directory,name),text)
    end
    path=joinpath(directory,"match.geo")
    write(path,geo)
    A.initialize();A.option("General.Terminal",0);A.option("General.AbortOnError",0)
    try
        A.open(path)
        return Dict((d,t)=>(length(first(A.mesh.get_nodes(d,t))),
                            sum(length,A.mesh.get_elements(d,t)[2];init=0),
                            A.mesh.get_nodes(d,t)[2])
                    for d in 0:3 for (_,t) in A.model.get_entities(d))
    finally
        A.finalize()
    end
end

const _TET_GEO="""
    Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={0,1,0}; Point(4)={0,0,1};
    Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,1}; Line(4)={1,4}; Line(5)={2,4}; Line(6)={3,4};
    Curve Loop(1)={1,2,3}; Plane Surface(1)={1};
    Curve Loop(2)={1,5,-4}; Plane Surface(2)={2};
    Curve Loop(3)={2,6,-5}; Plane Surface(3)={3};
    Curve Loop(4)={3,4,-6}; Plane Surface(4)={4};
    Surface Loop(1)={1,2,3,4}; Volume(1)={1};
    """

# Gmsh 4.15.2 mesh of the tetrahedron's four faces, numbered 11 to 14, with
# no volume entity.
const _TET_FACES_MSH="""
    \$MeshFormat
    4.1 0 8
    \$EndMeshFormat
    \$Entities
    4 6 4 0
    1 0 0 0 0
    2 1 0 0 0
    3 0 1 0 0
    4 0 0 1 0
    1 0 0 0 1 0 0 0 2 1 -2
    2 0 0 0 1 1 0 0 2 2 -3
    3 0 0 0 0 1 0 0 2 3 -1
    4 0 0 0 0 0 1 0 2 1 -4
    5 0 0 0 1 0 1 0 2 2 -4
    6 0 0 0 0 1 1 0 2 3 -4
    11 0 0 0 1 1 0 0 3 1 2 3
    12 0 0 0 1 0 1 0 3 1 5 -4
    13 0 0 0 1 1 1 0 3 2 6 -5
    14 0 0 0 0 1 1 0 3 3 4 -6
    \$EndEntities
    \$Nodes
    14 4 1 4
    0 1 0 1
    1
    0 0 0
    0 2 0 1
    2
    1 0 0
    0 3 0 1
    3
    0 1 0
    0 4 0 1
    4
    0 0 1
    1 1 0 0
    1 2 0 0
    1 3 0 0
    1 4 0 0
    1 5 0 0
    1 6 0 0
    2 11 0 0
    2 12 0 0
    2 13 0 0
    2 14 0 0
    \$EndNodes
    \$Elements
    14 14 1 14
    0 1 15 1
    1 1
    0 2 15 1
    2 2
    0 3 15 1
    3 3
    0 4 15 1
    4 4
    1 1 1 1
    5 1 2
    1 2 1 1
    6 2 3
    1 3 1 1
    7 3 1
    1 4 1 1
    8 1 4
    1 5 1 1
    9 2 4
    1 6 1 1
    10 3 4
    2 11 2 1
    11 1 2 3
    2 12 2 1
    12 1 2 4
    2 13 2 1
    13 2 3 4
    2 14 2 1
    14 1 4 3
    \$EndElements
    """

# `matchRegions` succeeds at once when either model has no volume (Gmsh
# 4.15.2: one triangle on each face, the volume unmeshed).
@testset "A matched surface mesh needs no volume in the file" begin
    mktempdir() do directory
        counts=_matched_counts(directory,_TET_GEO*"""
            Geometry.MatchGeomAndMesh=1;
            Merge "faces.msh";
            """,("faces.msh"=>_TET_FACES_MSH,))
        @test [counts[(2,t)][2] for t in 1:4]==[1,1,1,1]
        @test [counts[(1,t)][2] for t in 1:6]==fill(1,6)
        @test counts[(3,1)][2]==0
    end
end

# Gmsh 4.15.2 mesh of an OpenCASCADE unit disk with its point, circle and
# face renumbered 3, 5 and 7; the closed circle lists its vertex twice.
const _DISK_MSH="""
    \$MeshFormat
    4.1 0 8
    \$EndMeshFormat
    \$Entities
    1 1 1 0
    3 1 0 0 0
    5 -1.0000001 -1.0000001 -1e-07 1.0000001 1.0000001 1e-07 0 2 3 -3
    7 -1.0000001 -1.0000001 -1e-07 1.0000001 1.0000001 1e-07 0 1 5
    \$EndEntities
    \$Nodes
    3 8 1 8
    0 3 0 1
    1
    1 0 0
    1 5 0 6
    2
    3
    4
    5
    6
    7
    0.6234898018587336 0.7818314824680298 0
    -0.2225209339563143 0.9749279121818236 0
    -0.900968867902419 0.4338837391175582 0
    -0.9009688679024191 -0.433883739117558 0
    -0.2225209339563146 -0.9749279121818236 0
    0.6234898018587334 -0.7818314824680299 0
    2 7 0 1
    8
    1.520288840329713e-17 -7.784672907807423e-18 0
    \$EndNodes
    \$Elements
    3 15 1 15
    0 3 15 1
    1 1
    1 5 1 7
    2 1 2
    3 2 3
    4 3 4
    5 4 5
    6 5 6
    7 6 7
    8 7 1
    2 7 2 7
    9 4 8 3
    10 5 8 4
    11 3 8 2
    12 6 8 5
    13 2 8 1
    14 7 8 6
    15 1 8 7
    \$EndElements
    """

# `matchEdges` pairs a closed model curve with a closed mesh curve (Gmsh
# 4.15.2: 6 nodes and 7 segments on the circle, 7 triangles on the face).
@testset "Matching pairs closed curves" begin
    mktempdir() do directory
        counts=_matched_counts(directory,"""
            SetFactory("OpenCASCADE");
            Disk(1) = {0,0,0,1};
            Geometry.MatchGeomAndMesh=1;
            Merge "disk.msh";
            """,("disk.msh"=>_DISK_MSH,))
        @test counts[(1,1)][1:2]==(6,7)
        @test counts[(2,1)][2]==7
        @test counts[(0,1)][3]==[1.0,0.0,0.0]
    end
end

# Gmsh 4.15.2 mesh of a unit square whose points 1 to 4 sit at (1,0), (1,1),
# (0,1) and (0,0): the same tags as the model, rotated by one corner.
const _ROTATED_SQUARE_MSH="""
    \$MeshFormat
    4.1 0 8
    \$EndMeshFormat
    \$Entities
    4 4 1 0
    1 1 0 0 0
    2 1 1 0 0
    3 0 1 0 0
    4 0 0 0 0
    1 1 0 0 1 1 0 0 2 1 -2
    2 0 1 0 1 1 0 0 2 2 -3
    3 0 0 0 0 1 0 0 2 3 -4
    4 0 0 0 1 0 0 0 2 4 -1
    1 0 0 0 1 1 0 0 4 1 2 3 4
    \$EndEntities
    \$Nodes
    9 5 1 5
    0 1 0 1
    1
    1 0 0
    0 2 0 1
    2
    1 1 0
    0 3 0 1
    3
    0 1 0
    0 4 0 1
    4
    0 0 0
    1 1 0 0
    1 2 0 0
    1 3 0 0
    1 4 0 0
    2 1 0 1
    5
    0.5 0.5 0
    \$EndNodes
    \$Elements
    9 12 1 12
    0 1 15 1
    1 1
    0 2 15 1
    2 2
    0 3 15 1
    3 3
    0 4 15 1
    4 4
    1 1 1 1
    5 1 2
    1 2 1 1
    6 2 3
    1 3 1 1
    7 3 4
    1 4 1 1
    8 4 1
    2 1 2 4
    9 1 2 5
    10 4 1 5
    11 2 3 5
    12 3 4 5
    \$EndElements
    """

# OpenFile tests `Geometry.MatchGeomAndMesh` before reading by tag (Gmsh
# 4.15.2: Point 1 at the origin receives the node at the origin; moved by
# 10 along x the square matches no point and keeps no mesh).
@testset "MatchGeomAndMesh pairs entities by geometry, not by tag" begin
    square(x)="""
        Point(1)={$x,0,0}; Point(2)={$(x+1),0,0}; Point(3)={$(x+1),1,0}; Point(4)={$x,1,0};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Geometry.MatchGeomAndMesh=1;
        Merge "square.msh";
        """
    mktempdir() do directory
        files=("square.msh"=>_ROTATED_SQUARE_MSH,)
        counts=_matched_counts(directory,square(0),files)
        @test [counts[(0,t)][3] for t in 1:4]==[[0.,0.,0.],[1.,0.,0.],[1.,1.,0.],[0.,1.,0.]]
        @test counts[(2,1)][2]==4
        counts=_matched_counts(directory,square(10),files)
        @test all(value->value[1]==0 && value[2]==0,values(counts))
    end
end

# OpenFile resets Geometry.MatchMeshScaleFactor to 1 when it reads an MSH
# file without matching, and keeps it when the matcher runs (Gmsh 4.15.2:
# x = 1, y = 3).
@testset "A plain MSH merge resets Geometry.MatchMeshScaleFactor" begin
    mktempdir() do directory
        write(joinpath(directory,"point.msh"),"\$MeshFormat\n2.2 0 8\n\$EndMeshFormat\n"*
            "\$Nodes\n1\n1 0 0 0\n\$EndNodes\n\$Elements\n1\n1 15 2 0 1 1\n\$EndElements\n")
        path=joinpath(directory,"scale.geo")
        write(path,"""
            Geometry.MatchMeshScaleFactor=2;
            Merge "point.msh";
            x = Geometry.MatchMeshScaleFactor;
            Point(10)={5,0,0};
            Geometry.MatchMeshScaleFactor=3;
            Geometry.MatchGeomAndMesh=1;
            Merge "point.msh";
            y = Geometry.MatchMeshScaleFactor;
            """)
        ex=Tessella.GeoExec.execute_geo(path)
        @test ex.values["x"]==1.0
        @test ex.values["y"]==3.0
    end
end
# OpenFile matches only MSH and CGNS files to the model. With
# Geometry.MatchGeomAndMesh the STL facets of a CAD square went to the matcher
# instead of a new discrete surface (Gmsh 4.15.2: Surfaces 7 and 8, two
# triangles on 8), and `API.merge` numbered an STL by the lowest free tag
# where Gmsh takes the largest one plus one.
@testset "A merged STL is its own surface, numbered after the largest" begin
    mktempdir() do directory
        stl=joinpath(directory,"square.stl")
        write(stl,"solid s\n"*join("facet normal 0 0 1\nouter loop\n"*
            join("vertex $x $y 0\n" for (x,y) in corners)*"endloop\nendfacet\n"
            for corners in (((0,0),(1,0),(1,1)),((0,0),(1,1),(0,1))))*"endsolid s\n")
        path=joinpath(directory,"stl.geo")
        write(path,"""
            Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={1,1,0}; Point(4)={0,1,0};
            Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
            Curve Loop(1)={1:4}; Plane Surface(7)={1};
            Geometry.MatchGeomAndMesh=1;
            Merge "square.stl";
            """)
        ex=Tessella.GeoExec.execute_geo(path)
        @test isempty(ex.errors)
        data=ex.model.meshing.mesh_authority.mesh.entity_data
        @test only(unique(reduce(vcat,data.block_entities)))==8
        A=Tessella.API
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.model.add_discrete_entity(2,2);A.model.add_discrete_entity(2,5)
            A.merge(stl)
            @test A.model.get_entities(2)==[(2,2),(2,5),(2,6)]
        finally
            A.finalize()
        end
    end
end
end
