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
        for text in (V2,signed(V2))
            @test fails(text; max_entities = 0, message = "max_entities")
            @test fails(text; max_entities = 2, message = "max_entities")
            # Refuse the second record before scanning a malformed third
            # record, even when the first went through the general tokenizer.
            bad = replace(text, "3 3 2 9 3 2 3 5 1" => "3 3 2 9 3 2 3 5 9")
            @test fails(bad; max_connectivity = 6, message = "max_connectivity=6")
        end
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
            bytes = @allocated try E.read_mixed_msh(path) catch end
            @test bytes < 16 * 2^20
        end
    end
    # Gmsh's MSH 2.2 Mesh.SaveParametric=1 output: the entity of a node and its
    # parameters follow the coordinates.
    mktempdir() do dir
        path = joinpath(dir, "parametric22.msh")
        write(path, "\$MeshFormat\n2.2 0 8\n\$EndMeshFormat\n\$ParametricNodes\n3\n" *
                    "1 0 0 0 0 1\n2 1 0 0 0 2\n3 0 1 0 2 1 0.0 1.0\n\$EndParametricNodes\n" *
                    "\$Elements\n1\n1 2 2 0 1 1 2 3\n\$EndElements\n")
        @test E.read_mixed_msh(path).coords == [0 1 0; 0 0 1; 0 0 0]
        text = read(path, String)
        for (record, wrong) in ("3 0 1 0 2 1 0.0 1.0" => "3 0 1 0 2 1 0.0", "1 0 0 0 0 1" => "1 0 0 0",
                                "2 1 0 0 0 2" => "2 1 0 0 4 2")
            write(path, replace(text, record => wrong))
            @test_throws ArgumentError E.read_mixed_msh(path)
        end
    end
    # A 2.2 source keeps no file tags, so its model-data rows must follow their
    # nodes and cells into the writer's numbering (they kept the file's tags
    # and landed on other nodes for permuted or sparse sources).
    mktempdir() do dir
        msh2(nodes, cells, data) = "\$MeshFormat\n2.2 0 8\n\$EndMeshFormat\n\$Nodes\n" *
            "$(length(nodes))\n" * join(("$t $x $y 0" for (t, x, y) in nodes), "\n") *
            "\n\$EndNodes\n\$Elements\n$(length(cells))\n" *
            join(("$t 2 2 0 1 $(join(c, ' '))" for (t, c) in cells), "\n") *
            "\n\$EndElements\n" * data
        rows(name, entries) = "\$$name\n1\n\"u\"\n1\n0\n3\n0\n1\n$(length(entries))\n" *
            join(("$t $v" for (t, v) in entries), "\n") * "\n\$End$name\n"
        # value per node coordinate / per cell (as sorted node coordinates)
        function values_by_place(mesh, kind)
            place(n) = (mesh.coords[1, n], mesh.coords[2, n])
            cells = [(b, c) for (b, block) in pairs(mesh.blocks) for c in axes(block.nodes, 2)]
            cell_place(k) = sort([place(n) for n in mesh.blocks[cells[k][1]].nodes[:, cells[k][2]]])
            tags = mesh.entity_data === nothing ? collect(1:length(cells)) :
                   reduce(vcat, mesh.entity_data.external_element_tags)
            node_tags = mesh.entity_data === nothing ? collect(1:size(mesh.coords, 2)) :
                        mesh.entity_data.external_node_tags
            found = Dict{Any,Float64}()
            for s in mesh.data_sections
                for (k, n) in pairs(s.nodes); found[place(n)] = s.values[k]; end
                for (k, e) in pairs(s.elements); found[cell_place(e)] = s.values[k]; end
            end
            for a in mesh.ancillary_sections
                a.uid_context === nothing && continue
                uid = E._msh_uid_decode(a)
                for (k, t) in pairs(uid.tags)
                    found[kind === :node ? place(findfirst(==(t), node_tags)) :
                          cell_place(findfirst(==(t), tags))] = uid.values[k]
                end
            end
            return found
        end
        cases = (
            # permuted node tags; node 2 written twice, 33 last
            ([(2, 0.0, 0.0), (3, 1.0, 0.0), (1, 0.0, 1.0)], [(1, (2, 3, 1))],
             rows("NodeData", [(2, 3.0), (3, 1.0), (1, 2.0), (2, 33.0)]), :node,
             Dict((0.0, 0.0) => 33.0, (1.0, 0.0) => 1.0, (0.0, 1.0) => 2.0)),
            # sparse node tags and a row for a node that does not exist
            ([(10, 0.0, 0.0), (30, 1.0, 0.0), (20, 0.0, 1.0)], [(1, (10, 30, 20))],
             rows("NodeData", [(10, 1.0), (30, 3.0), (20, 2.0), (99, 9.0)]), :node,
             Dict((0.0, 0.0) => 1.0, (1.0, 0.0) => 3.0, (0.0, 1.0) => 2.0)),
            # element tags 7 and 5, element 7 written twice
            ([(1, 0.0, 0.0), (2, 1.0, 0.0), (3, 0.0, 1.0), (4, 1.0, 1.0)],
             [(7, (1, 2, 3)), (5, (2, 4, 3))],
             rows("ElementData", [(7, 0.7), (5, 0.5), (7, 0.75)]), :element,
             Dict([(0.0, 0.0), (0.0, 1.0), (1.0, 0.0)] => 0.75,
                  [(0.0, 1.0), (1.0, 0.0), (1.0, 1.0)] => 0.5)))
        for (index, (nodes, cells, data, kind, expected)) in pairs(cases)
            source = joinpath(dir, "uid$index.msh")
            write(source, msh2(nodes, cells, data))
            mesh = E.read_mixed_msh(source)
            for version in (2.2, 4.1), binary in (false, true)
                out = joinpath(dir, "uid$index-$version-$binary.msh")
                E.write_mixed_msh(out, mesh; version = version, binary = binary)
                @test values_by_place(E.read_mixed_msh(out), kind) == expected
            end
        end
        # `API.open` gives the mesh entity metadata with the file's tags, so
        # there the rows keep those tags (with storage positions they landed
        # on other nodes, and element rows were lost).
        API = Tessella.API
        for index in (1, 3)
            nodes, cells, data, kind, expected = cases[index]
            for version in (2.2, 4.1), binary in (0, 1)
                API.initialize()
                try
                    API.option("General.Terminal", 0)
                    API.open(joinpath(dir, "uid$index.msh"))
                    API.option("Mesh.MshFileVersion", version)
                    API.option("Mesh.Binary", binary)
                    out = joinpath(dir, "api$index-$version-$binary.msh")
                    API.write(out)
                    @test values_by_place(E.read_mixed_msh(out), kind) == expected
                finally
                    API.finalize()
                end
            end
        end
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

# Gmsh writes an MSH 2.2 cell once per physical group of its entity. Those
# exact copies (same type, nodes in the same order, same elementary entity,
# another physical tag) read as one cell whose entity carries every
# membership, as MSH 4.1 represents it; they used to be duplicate cells that
# validate, write_mixed_msh, `-check` and API.write rejected.
const GROUPED_V4 = """
\$MeshFormat
4.1 0 8
\$EndMeshFormat
\$PhysicalNames
2
2 3 "fluid"
2 8 "all"
\$EndPhysicalNames
\$Entities
0 0 1 0
1 0 0 0 1 1 0 2 3 8 0
\$EndEntities
\$Nodes
1 4 1 4
2 1 0 4
1
2
3
4
0 0 0
1 0 0
0 1 0
1 1 0
\$EndNodes
\$Elements
1 2 1 2
2 1 2 2
1 1 2 3
2 2 4 3
\$EndElements
"""

@testset "MSH 2.2 group copies need an owner for every node" begin
    mktempdir() do dir
        source = joinpath(dir, "source.msh")
        out = joinpath(dir, "out.msh")
        # Node 4 still belongs to the surface after removing its second triangle.
        text = replace(GROUPED_V4, "1 2 1 2\n2 1 2 2\n1 1 2 3\n2 2 4 3" =>
                                   "1 1 1 1\n2 1 2 1\n1 1 2 3")
        write(source, text)
        mesh = E.read_mixed_msh(source)
        @test E.validate(mesh).ok
        @test size(mesh.coords, 2) == 4 && only(mesh.blocks).nodes[:, 1] == [1, 2, 3]
        write(out, "keep")
        for binary in (false, true), preserve_numbering in (false, true)
            @test_throws "unused nodes" E.write_mixed_msh(
                out, mesh; version = 2.2, binary, preserve_numbering)
            @test read(out, String) == "keep"
        end
        for binary in (false, true)
            E.write_mixed_msh(out, mesh; version = 4.1, binary)
            @test E.mixed_crc(E.read_mixed_msh(out)) == E.mixed_crc(mesh)
        end
        # One reversed membership changes the node order but needs no copies.
        write(source, replace(text, "2 3 8 0" => "1 -3 0"))
        single = E.read_mixed_msh(source)
        for binary in (false, true)
            E.write_mixed_msh(out, single; version = 2.2, binary)
            back = E.read_mixed_msh(out)
            @test back.coords == single.coords
            @test only(back.blocks).nodes[:, 1] == [1, 3, 2]
        end
    end
end

@testset "MSH 2.2 per-group copies read as one cell with all memberships" begin
    mktempdir() do dir
        source = joinpath(dir, "grouped.msh"); write(source, GROUPED_V4)
        reference = E.read_mixed_msh(source)
        members(mesh) = Set(mesh.entity_data.entities[(2, 1)].physical_tags)
        @test members(reference) == Set(Int32[3, 8])
        v2 = joinpath(dir, "grouped22.msh")
        E.write_mixed_msh(v2, reference; version = 2.2)
        @test count(line -> occursin(r"^\d+ 2 2 [38] 1 ", line), readlines(v2)) == 4
        back = E.read_mixed_msh(v2)
        @test sum(size(block.nodes, 2) for block in back.blocks) == 2
        @test only(back.blocks).nodes == only(reference.blocks).nodes
        @test members(back) == members(reference)
        @test E.validate(back).ok
        # A group copy costs connectivity but no additional entity. The
        # binary representation also has a single element block.
        for binary in (false,true)
            bounded = joinpath(dir, "bounded-$binary.msh")
            E.write_mixed_msh(bounded,reference; version=2.2,binary)
            @test members(E.read_mixed_msh(bounded; max_entities=1,
                max_connectivity=12,max_blocks=1)) == members(reference)
            @test_throws "max_entities" E.read_mixed_msh(bounded; max_entities=0)
            @test_throws "max_connectivity" E.read_mixed_msh(bounded; max_connectivity=11)
            if binary
                @test_throws "max_blocks" E.read_mixed_msh(bounded; max_blocks=0)
            end
        end
        for version in (2.2, 4.1), binary in (false, true)
            out = joinpath(dir, "again-$version-$binary.msh")
            E.write_mixed_msh(out, back; version = version, binary = binary)
            again = E.read_mixed_msh(out)
            @test members(again) == members(reference)
            @test sum(size(block.nodes, 2) for block in again.blocks) == 2
        end
        # `-check` reported "inconsistent mesh: duplicate type 2 cell".
        @test (redirect_stdout(() -> Tessella.CLI.main([v2, "-check"]), devnull); true)
        # `API.open` keeps every record as an element, as Gmsh 4.15.2 does
        # (ascent_gmsh_parity_test.jl pins that for GridapGmsh).
        API = Tessella.API
        API.initialize()
        try
            API.option("General.Terminal", 0)
            API.open(v2)
            @test length(API.mesh.get_elements(2)[2][1]) == 4
            @test sort([tag for (dim, tag) in API.model.get_physical_groups(2)]) == [3, 8]
        finally
            API.finalize()
        end
        # Repeated records that are not such copies stay duplicate cells.
        lines = readlines(v2)
        first_copy = findfirst(line -> occursin(r"^\d+ 2 2 3 1 1 2 3$", line), lines)
        for (label, record) in (("order", "2 2 2 8 1 2 1 3"), ("entity", "2 2 2 8 9 1 2 3"))
            changed = copy(lines); changed[first_copy + 1] = record
            path = joinpath(dir, "not-copies-$label.msh"); write(path, join(changed, "\n") * "\n")
            @test !E.validate(E.read_mixed_msh(path)).ok
        end
        # Gmsh's MSH 2.2 view output puts a cell's ElementData row on its last
        # copy (4.15.2 writes rows 3 and 5 for records 2,3 and 4,5). The row
        # follows the merged cell into either version; a 2.2 export puts it on
        # the first copy. Rows on two copies tell the copies apart, so those
        # stay separate cells.
        mesh_lines = readlines(v2)
        cells = findall(line -> occursin(r"^\d+ 2 2 [38] 1 ", line), mesh_lines)
        corners = [join(split(mesh_lines[i])[6:8], " ") for i in cells]
        body = join(mesh_lines[1:findfirst(==("\$EndElements"), mesh_lines)], "\n") * "\n"
        view_section(rows) = "\$ElementData\n1\n\"v\"\n1\n0\n3\n0\n1\n$(length(rows))\n" *
            join(rows, "\n") * "\n\$EndElementData\n"
        value_of(mesh) = Dict(join(only(mesh.blocks).nodes[:, cell], " ") => value
            for section in mesh.data_sections
            for (cell, value) in zip(section.elements, section.values))
        expected = Dict(corners[1] => 10.0, corners[3] => 30.0)
        for (label, rows) in (("last copies", ["2 10", "4 30"]),
                              ("repeated last copy", ["2 9", "4 30", "2 10"]))
            path = joinpath(dir, "view-$(replace(label, ' ' => '-')).msh")
            write(path, body * view_section(rows))
            viewed = E.read_mixed_msh(path)
            @test members(viewed) == members(reference)
            @test isempty(viewed.data_sections) || value_of(viewed) == expected
            for version in (2.2, 4.1), binary in (false, true)
                out = joinpath(dir, "view-$version-$binary.msh")
                E.write_mixed_msh(out, viewed; version = version, binary = binary)
                @test value_of(E.read_mixed_msh(out)) == expected
            end
        end
        E.write_mixed_msh(joinpath(dir, "first.msh"), E.read_mixed_msh(
            joinpath(dir, "view-last-copies.msh")); version = 2.2)
        @test occursin("\n1 10\n3 30\n", read(joinpath(dir, "first.msh"), String))
        for rows in (["1 10", "2 20"], ["1 10", "2 10"])
            path = joinpath(dir, "view-two-copies.msh"); write(path, body * view_section(rows))
            apart = E.read_mixed_msh(path)
            @test sum(size(block.nodes, 2) for block in apart.blocks) == 4
            @test only(apart.data_sections).values == parse.(Float64, last.(split.(rows)))
        end
    end
end

end # module
