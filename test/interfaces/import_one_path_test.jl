# `open`, `merge` and a script's `Merge` read every mesh format the same way.
const A = Tessella.API
fresh() = (A.initialize(); A.option("General.Terminal", 0))
summary() = ([length(A.model.get_entities(d)) for d in 0:3], length(A.model.mesh.get_nodes()[1]),
             sum(length, A.model.mesh.get_elements()[2]))

@testset "import" begin
    mktempdir() do dir
        fresh()
        A.model.occ.add_box(0, 0, 0, 1, 1, 1); A.model.occ.synchronize()
        A.option("Mesh.MeshSizeMin", 0.5); A.model.mesh.generate(3)
        formats = ("unv", "mesh", "stl", "vtk", "bdf", "off", "inp", "msh")
        foreach(e -> A.write(joinpath(dir, "b." * e)), formats)
        @testset "$format" for format in formats
            file = joinpath(dir, "b." * format)
            script = joinpath(dir, "s.geo"); write(script, "Merge \"b.$format\";\n")
            results = map((() -> A.merge(file), () -> A.open(file), () -> A.open(script))) do read!
                fresh(); read!(); summary()
            end
            @test allequal(results)
            @test results[1][2] > 0 && results[1][3] > 0
        end
        # the node numbers of the first mesh are taken
        write(joinpath(dir, "twice.geo"), "Merge \"b.msh\";\nMerge \"b.msh\";\n")
        fresh()
        @test_throws "node numbers that the current mesh has already" A.open(joinpath(dir, "twice.geo"))
        @testset "empty *$extension" for extension in Tessella.IO._IMPORT_EXTENSIONS
            file = joinpath(dir, "empty" * extension); touch(file)
            for read! in (A.open, A.merge)
                fresh(); read!(file)
                @test isempty(A.model.get_entities())
            end
        end
    end
end
