@testset "current model file open" begin
    A=Tessella.API;A.initialize()
    try
        A.option("General.Terminal",0)
        mktempdir() do directory
            path=joinpath(directory,"opened.geo");Base.write(path,"Point(17)={1,2,3,1};\n")
            @test A.open(path)===nothing && A.model.list()==["opened"] && A.model.get_entities()==[(0,17)]
            before=(A.model.list(),A.model.get_current(),A.model.get_entities(),A.option("Mesh.MeshSizeFactor"))
            @test_throws ArgumentError A.open(joinpath(directory,"missing.msh"))
            @test (A.model.list(),A.model.get_current(),A.model.get_entities(),A.option("Mesh.MeshSizeFactor"))==before
        end
    finally;A.finalize();end
end

@testset "GEO imports apply AbortOnError when the diagnostic occurs" begin
    A = Tessella.API
    mktempdir() do directory
        path = joinpath(directory, "abort.geo")
        marker = joinpath(directory, "after.txt")
        action = "Printf(\"reached\") > \"$(replace(marker, '\\'=>'/'))\";\n"
        for load in (A.open, A.merge)
            A.initialize()
            try
                A.option("General.Terminal", 0)
                A.model.add("original")
                before = A.model.list()
                for (body, diagnostic) in (
                    ("x = missing_variable; General.AbortOnError = 0;", "missing_variable"),
                    ("General.AbortOnError = 0; Error(\"ignored\"); " *
                     "General.AbortOnError = 2; Error(\"stop here\");", "stop here"))
                    write(marker, "original")
                    write(path, "Point(7)={1,2,3,1};\n" * body * "\n" * action)
                    err = try
                        load(path)
                    catch e
                        e
                    end
                    @test err isa ArgumentError && occursin(diagnostic, err.msg)
                    @test read(marker, String) == "original"
                    @test A.model.list() == before && isempty(A.model.get_entities())
                    @test A.option("General.AbortOnError") == 2
                end
                write(path, "General.AbortOnError = 0; x = missing_variable;\n" *
                            "General.AbortOnError = 2; Point(8)={0,0,0,1};\n" * action)
                @test load(path) === nothing
                @test A.model.get_entities() == [(0, 8)]
                @test strip(read(marker, String)) == "reached"
            finally
                A.finalize()
            end
        end
    end
end
