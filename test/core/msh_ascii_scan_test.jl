module MshAsciiScanTest

using Test, Tessella

const E = Tessella.Elements

# The ASCII element readers translate well-formed one-record lines in place and
# hand every other line to the general tokenizer. Both routes must agree.

const V2 = """
\$MeshFormat
2.2 0 8
\$EndMeshFormat
\$Nodes
5
1 0 0 0
2 1 0 0
3 0 1 0
4 0 0 1
5 1 1 0
\$EndNodes
\$Elements
3
1 2 2 7 1 1 2 3
2 4 2 8 2 1 2 3 4
3 3 2 9 3 2 3 5 1
\$EndElements
"""

const V4 = """
\$MeshFormat
4.1 0 8
\$EndMeshFormat
\$Entities
0 0 2 1
1 0 0 0 1 1 0 1 7 0
2 0 0 0 1 1 1 1 8 0
3 0 0 0 1 1 1 0 0
\$EndEntities
\$Nodes
1 5 1 5
3 3 0 5
1
2
3
4
5
0 0 0
1 0 0
0 1 0
0 0 1
1 1 0
\$EndNodes
\$Elements
2 3 1 3
2 1 2 2
1 1 2 3
2 2 3 5
3 3 4 1
3 1 2 3 4
\$EndElements
"""

# Same content with every irregularity the scanner must not mishandle.
variant(text) = replace(text, "\n" => "\r\n")
spread(text) = replace(text, "1 1 2 3\n" => "1\n1 2\n3\n", "1 2 3 4\n" => "\n 1  2\t3 4  \n")
# MSH 2.2 records are one line each: only the spacing may vary.
spaced(text) = replace(text, "1 2 2 7 1 1 2 3" => "  1  2\t2 7 1  1 2 3 ",
                       "3 3 2 9 3 2 3 5 1" => "3 3 2 9 3 2 3 5 1\t")
signed(text) = replace(text, "1 2 2 7 1 1 2 3" => "1 2 2 +7 1 1 2 3")

function crc(path)
    m = E.read_mixed_msh(path)
    return (size(m.coords), [(b.msh, copy(b.nodes), copy(b.tags)) for b in m.blocks])
end

@testset "ASCII element lines: fast scan and general tokenizer agree" begin
    mktempdir() do dir
        for (name, text, derived) in (("v2", V2, (variant, spaced, signed)),
                                      ("v4", V4, (variant, spread)))
            base = joinpath(dir, name * ".msh")
            write(base, text)
            reference = crc(base)
            for f in derived
                path = joinpath(dir, name * "_" * string(f) * ".msh")
                write(path, f(text))
                @test crc(path) == reference
            end
        end
    end
end

@testset "ASCII element diagnostics are unchanged" begin
    mktempdir() do dir
        function fails(text; message = nothing, kwargs...)
            path = joinpath(dir, "bad.msh")
            write(path, text)
            err = try E.read_mixed_msh(path; kwargs...); nothing catch e; e end
            return err isa ArgumentError && (message === nothing || occursin(message, err.msg))
        end
        @test fails(replace(V2, "3 3 2 9 3 2 3 5 1" => "2 3 2 9 3 2 3 5 1"); message = "duplicate element tag")
        @test fails(replace(V2, "2 4 2 8 2 1 2 3 4" => "2 4 2 8 2 1 2 3 9"); message = "unknown node tag")
        @test fails(replace(V2, "1 2 2 7 1 1 2 3" => "0 2 2 7 1 1 2 3"); message = "positive")
        @test fails(replace(V2, "1 2 2 7 1 1 2 3" => "1 2 2 7 1 1 2"))
        @test fails(replace(V4, "2 2 3 5" => "2 2 3 9"); message = "unknown node tag")
        @test fails(replace(V4, "1 1 2 3\n" => "2 1 2 3\n"); message = "duplicate element tag")
        # A record of 300 000 tokens is refused without reading it as a line.
        long = replace(V2, "3 3 2 9 3 2 3 5 1" => "3 34 0 300000" * " 1"^300_000)
        @test fails(long; max_connectivity = 0)
    end
end

# An $ElementData section naming an unknown element is kept verbatim. Its
# ASCII rows used to be written into binary output, where every reader takes
# them for binary records: Tessella's reread then failed ("unterminated
# section") and Gmsh built a garbage view.
const OPAQUE_DATA = """
\$MeshFormat
4.1 0 8
\$EndMeshFormat
\$Entities
0 0 1 0
1 0 0 0 1 1 0 0 0
\$EndEntities
\$Nodes
1 3 1 3
2 1 0 3
1
2
3
0 0 0
1 0 0
0 1 0
\$EndNodes
\$Elements
1 1 1 1
2 1 2 1
1 1 2 3
\$EndElements
\$ElementData
1
"stale"
1
0
3
0
1
1
99 5.5
\$EndElementData
\$NodeData
1
"good"
1
0
3
0
1
3
1 10
2 20
3 30
\$EndNodeData
"""

@testset "Opaque ASCII view data and MSH4 P0 prisms are not written where readers fail" begin
    mktempdir() do dir
        source = joinpath(dir, "opaque.msh")
        write(source, OPAQUE_DATA)
        mesh = E.read_mixed_msh(source)
        @test any(section -> section.name == "ElementData" && !section.binary,
                  mesh.ancillary_sections)
        for version in (2.2, 4.1)
            @test_throws ArgumentError E.write_mixed_msh(
                joinpath(dir, "out$version.msh"), mesh; version = version, binary = true)
        end
        ascii = joinpath(dir, "ascii.msh")
        E.write_mixed_msh(ascii, mesh; version = 4.1, binary = false)
        back = E.read_mixed_msh(ascii)
        @test [section.values for section in back.data_sections] == [[10.0, 20.0, 30.0]]
        @test any(section -> section.name == "ElementData", back.ancillary_sections)
        # Such a file written by another program: text rows where the binary
        # header promises a 12-byte record read past "$EndElementData", and
        # the verbatim fallback swallowed the next ElementData section whole.
        plain = E.MixedMesh(mesh.coords, mesh.blocks; entity_data = mesh.entity_data)
        base = joinpath(dir, "base-bin.msh")
        E.write_mixed_msh(base, plain; version = 4.1, binary = true)
        header(label) = "\$ElementData\n1\n\"$label\"\n1\n0\n3\n0\n1\n1\n"
        binary_row(value) = vcat(collect(reinterpret(UInt8, [Int32(1)])),
                                 collect(reinterpret(UInt8, [value])))
        good = codeunits(header("good")) |> collect
        append!(good, binary_row(7.25)); append!(good, codeunits("\n\$EndElementData\n"))
        swallowing = joinpath(dir, "swallowing.msh")
        write(swallowing, vcat(read(base), collect(codeunits(header("stale") *
            "99 5.5\n\$EndElementData\n")), good))
        @test_throws r"run into \$EndElementData" E.read_mixed_msh(swallowing)
        twice = joinpath(dir, "two-binary-sections.msh")
        first = codeunits(header("first")) |> collect
        append!(first, binary_row(5.5)); append!(first, codeunits("\n\$EndElementData\n"))
        write(twice, vcat(read(base), first, good))
        @test [section.values for section in E.read_mixed_msh(twice).data_sections] ==
              [[5.5], [7.25]]
    end
    # A periodic link, ghost element or partitioned entity whose header claims
    # 2e7 values reserved them all before reading one (305 MiB for a 189-byte
    # file); storage now grows with the values actually present.
    claim = 20_000_000
    hostile = Dict(
        "periodic41" => "\$MeshFormat\n4.1 0 8\n\$EndMeshFormat\n\$Entities\n2 0 0 0\n" *
            "1 0 0 0 0\n2 1 0 0 0\n\$EndEntities\n\$Nodes\n2 2 1 2\n0 1 0 1\n1\n0 0 0\n" *
            "0 2 0 1\n2\n1 0 0\n\$EndNodes\n\$Periodic\n1\n0 2 1\n0\n$claim\n2 1\n\$EndPeriodic\n",
        "periodic22" => "\$MeshFormat\n2.2 0 8\n\$EndMeshFormat\n\$Nodes\n2\n1 0 0 0\n2 1 0 0\n" *
            "\$EndNodes\n\$Elements\n2\n1 15 2 0 1 1\n2 15 2 0 2 2\n\$EndElements\n" *
            "\$Periodic\n1\n0 2 1\n$claim\n2 1\n\$EndPeriodic\n",
        "ghosts" => "\$MeshFormat\n4.1 0 8\n\$EndMeshFormat\n\$Entities\n1 0 0 0\n1 0 0 0 0\n" *
            "\$EndEntities\n\$Nodes\n1 1 1 1\n0 1 0 1\n1\n0 0 0\n\$EndNodes\n\$Elements\n1 1 1 1\n" *
            "0 1 15 1\n1 1\n\$EndElements\n\$GhostElements\n1\n1 1 $claim 2\n\$EndGhostElements\n")
    mktempdir() do dir
        for (name, text) in hostile
            path = joinpath(dir, name * ".msh"); write(path, text)
            @test_throws ArgumentError E.read_mixed_msh(path)
            if Base.JLOptions().compile_enabled != 3
                bytes = @allocated try E.read_mixed_msh(path) catch end
                @test bytes < 16 * 2^20
            end
        end
    end
    # Gmsh's MSH 2.2 Mesh.SaveParametric=1 output: named, not "$Elements
    # appeared before $Nodes".
    mktempdir() do dir
        path = joinpath(dir, "parametric22.msh")
        write(path, "\$MeshFormat\n2.2 0 8\n\$EndMeshFormat\n\$ParametricNodes\n3\n" *
                    "1 0 0 0 0 1\n2 1 0 0 0 2\n3 0 1 0 2 1 0.0 1.0\n\$EndParametricNodes\n" *
                    "\$Elements\n1\n1 2 2 0 1 1 2 3\n\$EndElements\n")
        @test_throws r"ParametricNodes" E.read_mixed_msh(path)
    end
    # Gmsh 4.15.2 opens an MSH4 file with a P0 prism (type 89), then crashes
    # on getElements and on a resave (access violation).
    prism = E.MixedMesh([0.0 0.0 0.0]', [E.ElementBlock(89, reshape(Int32[1], 1, 1), Int32[1])])
    mktempdir() do dir
        @test_throws ArgumentError E.write_mixed_msh(joinpath(dir, "p.msh"), prism; version = 4.1)
        path = joinpath(dir, "q.msh")
        E.write_mixed_msh(path, prism; version = 4.1, gmsh_compatible = false)
        @test only(E.read_mixed_msh(path).blocks).msh == 89
    end
end

end # module
