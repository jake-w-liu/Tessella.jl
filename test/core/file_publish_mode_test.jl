module FilePublishModeTest
using Test
using Tessella

# Outputs staged with `mktemp` and renamed over their destination once kept
# mktemp's 0600 mode on Linux and macOS, so other users could not read them
# (Gmsh's fopen gives 0666 without the umask bits, 0644 usually).
@testset "Renamed outputs get the ordinary creation mode" begin
    expected = 0o666 & ~Tessella.FilePublish._UMASK[]
    A = Tessella.API
    mktempdir() do dir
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
    end
end

end # module
