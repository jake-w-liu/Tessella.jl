module OCCImportFormatChecks
using Test, Tessella
const A=Tessella.API
const FIXTURES=joinpath(@__DIR__,"..","fixtures")

@testset "OCC explicit format selects the native reader" begin
    mktempdir() do directory
        for (source,format,extension) in (("iges_occ_curves.igs","iges",".stp"),
                                          ("brep_occ_box.step","step",".igs"))
            for suffix in (".dat",extension)
                path=joinpath(directory,"payload"*suffix)
                cp(joinpath(FIXTURES,source),path)
                A.initialize()
                try
                    A.option("General.Terminal",0)
                    out=A.model.occ.import_shapes(path;format)
                    @test !isempty(out)
                    @test all(first(dt)==(format=="iges" ? 1 : 3) for dt in out)
                finally
                    A.finalize()
                end
                rm(path)
            end
        end
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.model.occ.add_point(2.,3.,4.)
            before=A.model.occ.get_entities()
            for invalid in ("unknown","igs","stp","IGES",".step",7)
                @test_throws ArgumentError A.model.occ.import_shapes(
                    joinpath(FIXTURES,"brep_occ_box.step");format=invalid)
                @test A.model.occ.get_entities()==before
            end
            @test_throws ArgumentError A.model.occ.import_shapes(
                joinpath(FIXTURES,"iges_occ_curves.igs");format="step")
            @test A.model.occ.get_entities()==before
            @test_throws ArgumentError A.model.occ.import_shapes(
                joinpath(FIXTURES,"brep_occ_box.step");format="iges")
            @test A.model.occ.get_entities()==before
        finally
            A.finalize()
        end
    end
end

@testset "OCC import failures leave the live kernel untouched" begin
    mktempdir() do directory
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_point(2,3,4)
            before=A._with_model(m->deepcopy(m.occ_kernel))
            # A valid box and then a solid referring to a missing shell.
            box=read(joinpath(FIXTURES,"brep_occ_box.step"),String)
            i=first(findlast("ENDSEC;",box))
            path=joinpath(directory,"broken.step")
            write(path,box[1:i-1]*"#9001 = MANIFOLD_SOLID_BREP('',#9002);\n"*box[i:end])
            @test_throws "missing shell" occ.import_shapes(path)
            @test A._with_model(m->m.occ_kernel)==before
            # Each bad record follows several transferable curves.
            curves=read(joinpath(FIXTURES,"iges_occ_curves.igs"),String)
            path=joinpath(directory,"broken.igs")
            for (record,bad,reason) in (("116,5.,5.,5.,0;","116,5.;","truncated"),
                                        ("102,2,1,3;","102,2,1,7;","cyclic IGES"))
                write(path,replace(curves,record=>rpad(bad,length(record))))
                @test_throws reason occ.import_shapes(path)
                @test A._with_model(m->m.occ_kernel)==before
            end
            @test occ.add_point(0,0,0)==2
        finally
            A.finalize()
        end
    end
end
end
