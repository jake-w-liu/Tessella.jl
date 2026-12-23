# Attributes of a model in MSH files, as Gmsh 4.15.2 writes and reads them: a
# section per attribute, a line per value.
using Test, Tessella

const g = Tessella.gmsh
const VALUES = Dict("Author" => ["one", "two words", ""], "Unit of length" => ["m"], "Zero" => String[])

function session(f)
    g.initialize()
    try
        g.option.setNumber("General.Terminal", 0)
        return f()
    finally
        g.finalize()
    end
end
attributes() = Dict(name => g.model.getAttribute(name) for name in g.model.getAttributeNames())
sections(file) = [m[1] for m in eachmatch(r"^\$(?!End)(.+?)\r?$"m, read(file, String))]

@testset "attributes in MSH $version, binary=$binary" for version in (2.2, 4.1), binary in (0, 1)
    mktempdir() do dir
        file, copy = joinpath(dir, "a.msh"), joinpath(dir, "b.msh")
        session() do
            g.model.occ.addRectangle(0, 0, 0, 1, 1); g.model.occ.synchronize()
            for (name, values) in VALUES
                g.model.setAttribute(name, values)
            end
            g.model.mesh.generate(2)
            g.option.setNumber("Mesh.MshFileVersion", version)
            g.option.setNumber("Mesh.Binary", binary)
            g.write(file)
            @test last(sections(file), 3) == sort(collect(keys(VALUES)))
        end
        session() do
            g.open(file)
            @test attributes() == VALUES
            g.model.removeAttribute("Zero")
            g.model.setAttribute("Author", ["three"])
            g.model.mesh.generate(1)          # a new mesh keeps them
            g.option.setNumber("Mesh.MshFileVersion", version)
            g.write(copy)
        end
        session() do
            g.merge(copy)
            @test attributes() == Dict("Author" => ["three"], "Unit of length" => ["m"])
        end
        session() do
            g.option.setNumber("Mesh.IgnoreUnknownSections", 1)
            g.open(file)
            @test isempty(attributes())
        end
    end
end

@testset "a script keeps the attributes of a merged file" begin
    mktempdir() do dir
        a, b, script = joinpath.(dir, ("a.msh", "b.msh", "s.geo"))
        write(a, "\$MeshFormat\n4.1 0 8\n\$EndMeshFormat\n\$Note\nx = 1\n\$EndNote\n")
        write(script, "Merge \"a.msh\"; Save \"b.msh\";\n")
        cd(() -> session(() -> g.open(script)), dir)
        @test read(b, String) |> contains("\$Note\nx = 1\n\$EndNote\n")
    end
end

@testset "an attribute that would break the file is refused" begin
    mktempdir() do dir
        for (name, values, message) in (("Nodes", ["1"], "section of the MSH format"),
                ("End", ["1"], "reserved section name"), ("a\nb", ["1"], "invalid section name"),
                ("a", ["\$Enda"], "ends its section"))
            session() do
                g.model.setAttribute(name, values)
                @test_throws message g.write(joinpath(dir, "x.msh"))
            end
        end
    end
end
