module GeoOCCBooleanKernelNumberingChecks
using Test,Tessella
const A=Tessella.API

# `.geo` volume Booleans run through the kernel publication like the API's:
# a fragment of two abutting boxes and a box across their common face
# (compsolid2.geo with a box for the sphere) numbers its entities from 1 as
# Gmsh 4.15.2 does: 24/40/22/4, masses 7.5, 0.5, 0.5, 7.5.
@testset ".geo fragment numbering through the kernel" begin
    path=tempname()*".geo"
    write(path,"""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 2,2,2};
        Box(2) = {1.5,0.5,0.5, 1,1,1};
        Box(3) = {2,0,0, 2,2,2};
        f() = BooleanFragments { Volume{1:3}; Delete; }{};
        """)
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(path)
        @test [[t for (_,t) in A.model.get_entities(d)] for d in 0:3]==
            [collect(1:24),collect(1:40),collect(1:22),collect(1:4)]
        # `getMass` of `.geo` volumes binds them into the kernel lazily
        Tessella.API._with_model(m->Tessella.GeoExec._geo_occ_bind_entities!(m,
            [(3,t) for t in 1:4],Tessella.GeoExec._geo_occ_prepare_kernel!(m),"test"))
        @test [A.model.occ.get_mass(3,t) for t in 1:4]≈[7.5,0.5,0.5,7.5] rtol=1e-12
    finally
        A.finalize()
        rm(path;force=true)
    end
end

@testset "A new box after an OCC union uses the surviving tag maxima" begin
    # Gmsh 4.15.2 unbinds both operands before binding the fused shell.
    # A SetMaxTag after that operation still reserves new child tags.
    reserve="SetMaxTag Point(32); SetMaxTag Curve(52); SetMaxTag Surface(72);"
    for (before,after,start) in (("","",(9,13,7)),(reserve,"",(9,13,7)),
                                  ("",reserve,(33,53,73)))
        mktempdir() do directory
            path=joinpath(directory,"union.geo")
            write(path,"""
                SetFactory("OpenCASCADE");
                Box(1)={0,0,0,1,1,1};
                Box(2)={0.25,0,0,1,1,1};
                $before
                BooleanUnion{ Volume{1}; Delete; }{ Volume{2}; Delete; }
                $after
                Box(77)={6,0,0,1,1,1};
                """)
            A.initialize()
            try
                A.option("General.Terminal",0)
                A.open(path)
                children=[(3,77)]
                for (d,count) in ((2,6),(1,12),(0,8))
                    children=unique(A.model.get_boundary(children,false,false))
                    first_tag=start[d+1]
                    @test sort(children)==[(d,t) for t in first_tag:first_tag+count-1]
                end
            finally
                A.finalize()
            end
        end
    end
end

# With the OpenCASCADE factory `Coherence` is BooleanFragments of all entities of
# the highest dimension, or of the listed Points. The numbers of entities and the
# sums of lengths, areas and volumes are those of Gmsh 4.15.2.
@testset "Coherence with the OpenCASCADE factory" begin
    lines="Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={1,0,0};Point(4)={2,0,0};"*
        "Line(1)={1,2};Line(2)={3,4};"
    for (source,counts,masses) in (
        ("Box(1)={0,0,0,1,1,1};Box(2)={0.5,0,0,1,1,1};Coherence;",[16,28,16,3],(22,10,1.5)),
        ("Box(1)={0,0,0,1,1,1};Box(2)={1,0,0,1,1,1};Coherence;",[12,20,11,2],(20,11,2)),
        ("Rectangle(1)={0,0,0,1,1};Rectangle(2)={0.5,0.5,0,1,1};Coherence Geometry;",
         [10,12,3,0],(8,1.75,0)),
        ("Cylinder(1)={0,0,0,0,0,1,0.5};Cylinder(2)={0,0,0,0,0,1,0.3};Coherence;",
         [4,6,6,2],(3.2pi+2,2.1pi,0.25pi)),
        (lines*"Coherence;",[3,2,0,0],(2,0,0)),
        (lines*"Coherence Point{2,3};",[4,2,0,0],(2,0,0)))
        A.initialize()
        try
            A.option("General.Terminal",0)
            mktempdir() do directory
                path=joinpath(directory,"coherence.geo")
                write(path,"SetFactory(\"OpenCASCADE\");\n"*source)
                A.open(path)
            end
            @test length.(A.model.get_entities.(0:3))==counts
            for dim in 1:3
                @test sum(A.model.occ.get_mass(dim,t) for (_,t) in A.model.get_entities(dim);
                          init=0.0)≈masses[dim] atol=1e-9
            end
        finally
            A.finalize()
        end
    end
end

# Mixed fragments of axis-aligned solids take the orthogonal arrangement.
# Like `OCC_Internals::booleanOperator` under OCCBooleanPreserveNumbering, an
# input that is unchanged or replaced by one piece keeps its tag, and group
# names and the physical tag counter survive the edit. Gmsh 4.15.2: Box(5)
# stays Volume 5; of two boxes Volume 1 stays the one at x = 3 (centre 3.5)
# and the point lies in Volume 2; "second" and "s" take physical tags 2 and
# 3; an interior sheet keeps Surface 7 with 13/16/7/1 entities.
@testset ".geo mixed fragments keep their input tags" begin
    function execute(source)
        mktempdir() do directory
            path=joinpath(directory,"fragment.geo")
            write(path,source)
            Tessella.GeoExec.execute_geo(path)
        end
    end
    ex=execute("""
        SetFactory("OpenCASCADE");
        Box(5)={0,0,0,1,1,1};
        Point(50)={0.5,0.5,0.5};
        BooleanFragments{Volume{5};Delete;}{Point{50};Delete;}
        Physical Volume("air",1)={5};
        vols[]=Volume{:};
        """)
    @test isempty(ex.errors)
    @test ex.lists["vols"]==[5.0]
    @test ex.model.physical[(3,1)]==[5]
    @test ex.model.physical_names[(3,1)]=="air"
    @test (0,50) in ex.model.embeds[(3,5)]
    ex=execute("""
        SetFactory("OpenCASCADE");
        Box(1)={3,0,0,1,1,1};
        Box(2)={0,0,0,1,1,1};
        Physical Volume("right",7)={1};
        Point(50)={0.5,0.5,0.5};
        BooleanFragments{Volume{1,2};Delete;}{Point{50};Delete;}
        Physical Volume("after",8)={1};
        c()=CenterOfMass Volume{1};
        """)
    @test isempty(ex.errors)
    @test ex.lists["c"]≈[3.5,0.5,0.5] atol=1e-12
    @test ex.model.physical[(3,7)]==[1]
    @test ex.model.physical[(3,8)]==[1]
    @test ex.model.physical_names[(3,7)]=="right"
    @test (0,50) in ex.model.embeds[(3,2)]
    ex=execute("""
        SetFactory("OpenCASCADE");
        Box(1)={0,0,0,1,1,1};
        Physical Volume("air",1)={1};
        Point(50)={0.5,0.5,0.5};
        BooleanFragments{Volume{1};Delete;}{Point{50};Delete;}
        Physical Volume("second")={1};
        Physical Surface("s")={1};
        """)
    @test isempty(ex.errors)
    @test ex.model.physical_names[(3,1)]=="air"
    @test ex.model.physical_names[(3,2)]=="second"
    @test ex.model.physical_names[(2,3)]=="s"
    @test ex.model.physical[(3,2)]==[1]
    @test ex.model.physical[(2,3)]==[1]
    ex=execute("""
        SetFactory("OpenCASCADE");
        Box(1)={0,0,0,1,1,1};
        Rectangle(7)={0.25,0.25,0.5,0.5,0.5};
        Point(50)={0.5,0.5,0.25};
        BooleanFragments{Volume{1};Delete;}{Surface{7};Point{50};Delete;}
        """)
    @test isempty(ex.errors)
    @test [length(ex.model.points),length(ex.model.curves),length(ex.model.surfaces),
           length(ex.model.volumes)]==[13,16,7,1]
    @test (2,7) in ex.model.embeds[(3,1)]
    @test (0,50) in ex.model.embeds[(3,1)]
end
end
