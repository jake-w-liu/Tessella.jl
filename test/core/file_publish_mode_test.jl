module FilePublishModeTest
using Test
using Tessella

# Outputs are staged and renamed over their destination. They once kept the
# 0600 mode of `mktemp` on Linux and macOS, so other users could not read them,
# and on Windows a writer's cleanup could delete a file that another writer had
# staged under the same name.
@testset "Renamed outputs get the ordinary creation mode" begin
    A = Tessella.API
    mktempdir() do dir
        ordinary = joinpath(dir, "ordinary")
        touch(ordinary)
        expected = filemode(ordinary) & 0o777
        A.initialize()
        try
            A.option("General.Terminal", 0)
            A.model.occ.add_box(0, 0, 0, 1, 1, 1)
            A.model.occ.synchronize()
            step = joinpath(dir, "box.step")
            A.write(step)
            A.mesh.generate(3)
            paths = [step]
            for name in ("box.msh", "box2.msh", "box.stl", "box.vtk")
                name == "box2.msh" && A.option("Mesh.MshFileVersion", 2.2)
                path = joinpath(dir, name)
                A.write(path)
                push!(paths, path)
            end
            mesh = Tessella.read_mixed_msh(joinpath(dir, "box.msh"))
            direct = joinpath(dir, "direct.msh")
            Tessella.Elements.write_mixed_msh(direct, mesh)
            push!(paths, direct)
            for path in paths
                @test isfile(path)
                if !Sys.iswindows()
                    @test filemode(path) & 0o777 == expected
                end
            end
        finally
            A.finalize()
        end
        names = [Tessella.FilePublish.writer_mktemp(dir) do temporary, io
            close(io)
            mv(temporary, joinpath(dir, "published"); force=true)
            temporary
        end for _ in 1:20]
        @test allunique(names)
    end
end

end # module
