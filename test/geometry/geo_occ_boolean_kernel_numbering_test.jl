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
end
