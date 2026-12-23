# ── Long-tail surface/mesh decks: .off/.obj/.ply2 (write+read round trip) and
#    .dat/.m/.wrl/.key/.rad/.x3d (write) plus .celum rejection ────────────────
#
# Correctness: a discrete-surface fixture (unit square: 2 triangles + 1 quad
#   face on surface 1, a boundary line on curve 9, a point cell) is exported
#   through `API.write` for every new extension; OFF/OBJ/PLY2 re-import through
#   `API.open` and are compared on coordinates and face connectivity counts.
#   Write-only decks are checked structurally against the upstream layouts
#   captured from Gmsh 4.15.2 GModelIO_{TOCHNOG,MATLAB,VRML,KEY,RAD,X3D}.cpp.
# Robustness : .celum must reject truthfully (no parametric-surface normals/
#   curvatures on the foreign projection).

using Test
import Tessella

const _SD_API = Tessella.API

function _sd_counts()
    els = _SD_API.mesh.get_elements()
    ntri = 0; nquad = 0; nline = 0; npnt = 0
    types = els[1]; tags = els[2]
    for i in eachindex(types)
        t = Int(types[i]); n = length(tags[i])
        t == 2 && (ntri += n); t == 3 && (nquad += n)
        t == 1 && (nline += n); t == 15 && (npnt += n)
    end
    return (ntri=ntri, nquad=nquad, n2=ntri+nquad, nline=nline, npnt=npnt,
        nnodes=length(_SD_API.mesh.get_nodes()[1]))
end

@testset "long-tail mesh decks" begin
    _SD_API.initialize()
    try
        _SD_API.option("General.Terminal", 0)
        _SD_API.option("Mesh.SaveAll", 1.0)
        _SD_API.model.add("deck")
        _SD_API.model.add_discrete_entity(2, 1)
        _SD_API.model.add_discrete_entity(1, 9)
        _SD_API.model.add_discrete_entity(0, 5)
        # Square quad (1-4) plus a detached triangle (5-7); a 2-node line on
        # curve 9 and a point cell — no collinear faces.
        _SD_API.mesh.add_nodes(2, 1, [1, 2, 3, 4, 5, 6, 7],
            [0.0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0,
             2.0, 0, 0, 3, 0, 0, 2.5, 1, 0])
        _SD_API.mesh.add_nodes(1, 9, [8, 9], [0.0, 0.5, 0, 1.0, 0.5, 0])
        _SD_API.mesh.add_nodes(0, 5, [10], [0.0, 0.0, 0])
        _SD_API.mesh.add_elements_by_type(1, 3, [12], [1, 2, 3, 4])
        _SD_API.mesh.add_elements_by_type(1, 2, [10], [5, 6, 7])
        _SD_API.mesh.add_elements_by_type(9, 1, [13], [8, 9])
        _SD_API.mesh.add_elements_by_type(5, 15, [14], [10])
        _SD_API.model.add_physical_group(2, [1]; tag=7, name="plate")
        counts = _sd_counts()
        @test counts.ntri == 1 && counts.nquad == 1 && counts.nline == 1 &&
            counts.nnodes == 10
        mktempdir() do dir
            # Header detection must also accept versioned and arbitrary
            # MSH filenames in a merge, just as it does on open.
            for suffix in ("msh4", "cdf")
                input = joinpath(dir,"deck."*suffix)
                _SD_API.write(joinpath(dir,"deck.msh4"))
                suffix=="cdf" && cp(joinpath(dir,"deck.msh4"),input)
                _SD_API.model.add("merge-"*suffix)
                @test _SD_API.merge(input)===nothing
                @test _sd_counts()==counts
            end
            # Round-trippable decks.
            for ext in ("off", "obj", "ply2")
                p = joinpath(dir, "mesh." * ext)
                @test _SD_API.write(p) === nothing
                @test isfile(p)
            end
            off = readlines(joinpath(dir, "mesh.off"))
            hdr = split(off[1])
            @test hdr[1] == "OFF"
            @test parse(Int, hdr[2]) == counts.nnodes
            @test parse(Int, hdr[3]) == counts.n2
            # OFF re-import: nodes and 3/4 face records survive (0-based).
            _SD_API.model.add("reoff")
            @test _SD_API.open(joinpath(dir, "mesh.off")) === nothing
            re = _sd_counts()
            # Gmsh 4.15.2's readOFF classifies every vertex on the surface, so
            # the line and point nodes no face uses stay too.
            @test re.nnodes == counts.nnodes
            @test re.ntri == counts.ntri && re.nquad == counts.nquad
            obj = readlines(joinpath(dir, "mesh.obj"))
            @test obj[1] == "# Gmsh OBJ export"
            @test count(l->startswith(l, "v "), obj) == counts.nnodes
            @test count(l->startswith(l, "f "), obj) == counts.n2
            _SD_API.model.add("reobj")
            @test _SD_API.open(joinpath(dir, "mesh.obj")) === nothing
            @test _sd_counts().n2 == counts.n2
            ply = readlines(joinpath(dir, "mesh.ply2"))
            @test parse(Int, ply[1]) == counts.nnodes
            @test parse(Int, ply[2]) == counts.ntri
            _SD_API.model.add("reply")
            @test _SD_API.open(joinpath(dir, "mesh.ply2")) === nothing
            @test _sd_counts().ntri == counts.ntri

            # Write-only decks — structural checks against upstream layouts.
            # Re-select the original model: `API.open` above switched the
            # current model to the last re-import.
            _SD_API.model.set_current("deck")
            for ext in ("dat", "m", "wrl", "key", "rad", "x3d")
                p = joinpath(dir, "mesh." * ext)
                @test _SD_API.write(p) === nothing
                @test isfile(p)
                @test filesize(p) > 0
            end
            dat = read(joinpath(dir, "mesh.dat"), String)
            @test occursin("Tochnog Input File Created by Gmsh", dat)
            @test occursin(r"node \d+ [\d\.eE+-]+ [\d\.eE+-]+", dat)
            @test occursin(r"element \d+ -tria3", dat)
            @test occursin("element_group", dat)
            mm = read(joinpath(dir, "mesh.m"), String)
            @test occursin("%% Matlab mesh", mm)
            @test occursin("msh.nbNod = $(counts.nnodes);", mm)
            @test occursin("msh.TRIANGLES =[", mm)
            @test occursin("msh.QUADS =[", mm)
            wrl = read(joinpath(dir, "mesh.wrl"), String)
            @test occursin("#VRML V1.0 ascii", wrl)
            @test occursin("Coordinate3 {", wrl)
            @test occursin("IndexedFaceSet {", wrl)
            @test occursin("IndexedLineSet {", wrl)
            key = read(joinpath(dir, "mesh.key"), String)
            @test occursin("*KEYWORD", key)
            @test occursin("*NODE", key)
            @test occursin("*ELEMENT_SHELL", key)
            @test occursin("*END", key)
            rad = read(joinpath(dir, "mesh.rad"), String)
            @test occursin("#RADIOSS STARTER", rad)
            @test occursin("/BEGIN", rad)
            @test occursin("/NODE", rad)
            @test occursin("/SH3N/", rad)
            x3d = read(joinpath(dir, "mesh.x3d"), String)
            @test occursin("<X3D profile='Interchange'", x3d)
            @test occursin("<TriangleSet", x3d)
            @test isfile(joinpath(dir, "mesh_x3d.html"))
            # CELUM needs normals and curvatures, which this mesh without a
            # geometry does not have.
            @test_throws ArgumentError _SD_API.write(joinpath(dir, "mesh.celum"))
        end
    finally
        _SD_API.finalize()
    end
end

# ── Stanford .ply reader: ASCII + binary little/big-endian ───────────────────
# Upstream `GModel::readPLY` accepts all three encodings (binary marked
# experimental); `.ply` is read-only there — the writable dialect is `.ply2`.
# Faces are triangles built from the first three indices regardless of the
# declared count (upstream `sscanf` semantics); unreferenced vertices are
# dropped exactly like `_storeVerticesInEntities`.
function _sd_write_ply_le(path, coords, faces; be=false, extra=false)
    open(path, "w") do io
        endian = be ? "binary_big_endian" : "binary_little_endian"
        props = extra ? "property uchar red\n" : ""
        print(io, "ply\nformat $endian 1.0\ncomment devin ply fixture\n",
            "element vertex $(length(coords))\n",
            "property float x\nproperty float y\nproperty float z\n",
            props,
            "element face $(length(faces))\n",
            "property list uchar int vertex_indices\nend_header\n")
        pack = be ? (v -> bswap(v)) : identity
        for (i, xyz) in enumerate(coords)
            for x in xyz; write(io, pack(Float32(x))); end
            extra && write(io, UInt8(i))
        end
        for f in faces
            write(io, UInt8(length(f)))
            for i in f; write(io, pack(Int32(i - 1))); end
        end
    end
    return path
end

@testset "ply reader (ascii/binary)" begin
    _SD_API.initialize()
    try
        _SD_API.option("General.Terminal", 0)
        mktempdir() do dir
            # ASCII: square quad face + detached triangle + one unreferenced
            # vertex. Upstream takes the first three quad indices → 2 tris.
            asc = joinpath(dir, "tri.ply")
            write(asc, """
ply
format ascii 1.0
comment ascii fixture
element vertex 6
property float x
property float y
property float z
element face 2
property list uchar int vertex_indices
end_header
0 0 0
1 0 0
1 1 0
0 1 0
3 0 0
4 0 0
4 0 1 2 3
3 4 5 3
""")
            _SD_API.model.add("ply_a")
            @test _SD_API.open(asc) === nothing
            c = _sd_counts()
            @test c.ntri == 2 && c.nnodes == 6  # all 6 verts referenced

            le = joinpath(dir, "tri_le.ply")
            _sd_write_ply_le(le, [(0.0, 0, 0), (1, 0, 0), (1, 1, 0),
                (0, 1, 0), (9, 9, 9)], [[1, 2, 3], [1, 3, 4]])
            _SD_API.model.add("ply_le")
            @test _SD_API.open(le) === nothing
            c = _sd_counts()
            @test c.ntri == 2 && c.nnodes == 4  # vertex 5 unreferenced → dropped
            nodes = _SD_API.mesh.get_nodes()
            xs = nodes[2]
            @test maximum(xs[1:3:end]) ≈ 1.0  # coords decoded little-endian

            be = joinpath(dir, "tri_be.ply")
            _sd_write_ply_le(be, [(0.0, 0, 0), (1, 0, 0), (1, 1, 0),
                (0, 1, 0)], [[1, 2, 3], [1, 3, 4]]; be=true)
            _SD_API.model.add("ply_be")
            @test _SD_API.open(be) === nothing
            c = _sd_counts()
            @test c.ntri == 2 && c.nnodes == 4
            xs = _SD_API.mesh.get_nodes()[2]
            @test maximum(xs[1:3:end]) ≈ 1.0  # big-endian swap honored

            # Extra scalar vertex property: readable but dropped (upstream
            # would build a per-node PView; the mesh bridge has no channel).
            xp = joinpath(dir, "tri_prop.ply")
            _sd_write_ply_le(xp, [(0.0, 0, 0), (1, 0, 0), (1, 1, 0)],
                [[1, 2, 3]]; extra=true)
            _SD_API.model.add("ply_prop")
            @test _SD_API.open(xp) === nothing
            @test _sd_counts().ntri == 1

            # Rejections.
            write(joinpath(dir, "bad_fmt.ply"), "ply\nformat garbage 1.0\nelement vertex 0\nproperty float x\nproperty float y\nproperty float z\nend_header\n")
            @test_throws ArgumentError begin
                _SD_API.model.add("r1"); _SD_API.open(joinpath(dir, "bad_fmt.ply"))
            end
            write(joinpath(dir, "bad_elem.ply"), "ply\nformat ascii 1.0\nelement edge 1\nproperty int x\nend_header\n")
            @test_throws ArgumentError begin
                _SD_API.model.add("r2"); _SD_API.open(joinpath(dir, "bad_elem.ply"))
            end
            # binary quad face: upstream reads exactly 3 indices per record,
            # desyncing on 4 — Tessella rejects instead of fabricating.
            q = joinpath(dir, "quad_be.ply")
            _sd_write_ply_le(q, [(0.0, 0, 0), (1, 0, 0), (1, 1, 0),
                (0, 1, 0)], [[1, 2, 3, 4]])
            @test_throws ArgumentError begin
                _SD_API.model.add("r3"); _SD_API.open(q)
            end
            # `.ply` is read-only upstream: writes still reject.
            @test_throws ArgumentError _SD_API.write(joinpath(dir, "out.ply"))
        end
    finally
        _SD_API.finalize()
    end
end

# The optional HDF5 extension handles MED/CGNS. Without HDF5, point users
# to the Julia package they need. A malformed file fails in either mode.
# Upstream has no `.cdf` dispatch at all — unknown extensions fall through to
# the `.geo` parser, which Tessella reproduces literally.
@testset "format rejection diagnostics" begin
    _SD_API.initialize()
    try
        _SD_API.option("General.Terminal", 0)
        _SD_API.model.add("rej")
        mktempdir() do dir
            for ext in ("med", "mmed", "omm", "cgns")
                p = joinpath(dir, "x." * ext)
                write(p, "garbage\n")
                err = try
                    _SD_API.open(p); nothing
                catch e; e; end
                @test err isa ArgumentError
                msg = sprint(showerror, err)
                if Base.get_extension(Tessella,:TessellaHDF5Ext)===nothing
                    @test occursin(ext == "cgns" ? "CGNS" : "MED", msg)
                    @test occursin("HDF5.jl", msg)
                end
                err = try
                    _SD_API.merge(p); nothing
                catch e; e; end
                @test err isa ArgumentError
            end
            # `.cdf` is routed to the .geo executor like upstream's readGEO
            # fallthrough: a valid script opens, garbage fails as a parse
            # error rather than an extension complaint.
            good = joinpath(dir, "pt.cdf")
            write(good, "Point(1) = {0,0,0,1};\n")
            _SD_API.model.add("cdfsrc")
            @test _SD_API.open(good) === nothing
            bad = joinpath(dir, "raw.cdf")
            write(bad, "\x00\x01\x02binary blob\n")
            err = try
                _SD_API.model.add("cdfbad"); _SD_API.open(bad); nothing
            catch e; e; end
            @test err isa ArgumentError
            @test !occursin("supported file extensions", sprint(showerror, err))
        end
    finally
        _SD_API.finalize()
    end
end

# Element sections of Gmsh 4.15.2's writeKEY/writeRAD for one element of each
# type on entity 1 (node tags 1..n, element tag 1), captured from the Gmsh
# Python module; a type with no section maps to "".
const _SD_GMSH_KEY = Dict(
    8 => "*ELEMENT_BEAM_ELBOW\n\$#SET_ELEMENT=PhysicalLine11\n1, 1000001, 1, 3, 0, 0, 0, 0, 0, 0, 2\n",
    26 => "*ELEMENT_BEAM\n\$#SET_ELEMENT=PhysicalLine11\n1, 1000001, 1, 2, 3, 4\n",
    9 => "*ELEMENT_SHELL\n\$#SET_ELEMENT=PhysicalSurface11\n1, 2000001, 1, 2, 3, 3, 4, 5, 6, 6\n",
    20 => "*ELEMENT_SHELL\n\$#SET_ELEMENT=PhysicalSurface11\n1, 2000001, 1, 2, 3, 4, 5, 6, 7, 8, 9\n",
    11 => "*ELEMENT_SOLID\n\$#SET_ELEMENT=PhysicalVolume11\n1, 3000001, 1, 2, 3, 4, 5, 6, 7, 8, 10, \n9\n",
    29 => "*ELEMENT_SOLID\n\$#SET_ELEMENT=PhysicalVolume11\n1, 3000001, 1, 2, 3, 4, 5, 6, 7, 8, 9, \n10, 11, 12, 13, 14, 15, 16, 17, 18, 19, \n20\n",
    17 => "*ELEMENT_SOLID_H20\n\$#SET_ELEMENT=PhysicalVolume11\n1, 3000001, 1, 2, 3, 4, 5, 6, 7, 8, 9, \n12, 14, 10, 17, 19, 20, 18, 11, 13, 15, \n16\n",
    12 => "*ELEMENT_SOLID_H27\n\$#SET_ELEMENT=PhysicalVolume11\n1, 3000001, 1, 2, 3, 4, 5, 6, 7, 8, 9, \n12, 14, 10, 17, 19, 20, 18, 11, 13, 15, \n16, 27, 21, 26, 22, 24, 25, 23\n",
    6 => "*ELEMENT_SOLID\n\$#SET_ELEMENT=PhysicalVolume11\n1, 3000001, 1, 2, 3, 4, 5, 5, 6, 6\n",
    18 => "*ELEMENT_SOLID_P15\n\$#SET_ELEMENT=PhysicalVolume11\n1, 3000001, 1, 2, 3, 4, 5, 6, 7, 10, 8, \n9, 11, 12, 13, 15, 14\n",
    13 => "*ELEMENT_SOLID\n\$#SET_ELEMENT=PhysicalVolume11\n1, 3000001, 1, 2, 3, 4, 5, 6, 7, 8, 9, \n10, 11, 12, 13, 14, 15, 16, 17, 18\n",
    7 => "", 14 => "", 15 => "")
_sd_r(xs...) = join((lpad(x, 10) for x in xs), "")
const _SD_GMSH_RAD = Dict(
    8 => "/BEAM/1000001\n#SET_ELEMENT=PhysicalLine11\n" * _sd_r(1, 1, 3, 2) * "\n",
    9 => "/SH3N/2000001\n#SET_ELEMENT=PhysicalSurface11\n" * _sd_r(1, 1, 2, 3, 3, 4, 5, 6, 6) * "\n",
    11 => "/TETRA10/3000001\n#SET_ELEMENT=PhysicalVolume11\n" * _sd_r(1) * "\n" *
          _sd_r(1, 2, 3, 4, 5, 6, 7, 8, 10, 9) * "\n",
    29 => "/TETRA4/3000001\n#SET_ELEMENT=PhysicalVolume11\n" * _sd_r(1, 1:8...) * "\n" *
          _sd_r(9:16...) * "\n" * _sd_r(17:20...) * "\n",
    17 => "/BRIC20/3000001\n#SET_ELEMENT=PhysicalVolume11\n" * _sd_r(1, 1:8...) * "\n" *
          _sd_r(9, 12, 14, 10, 11, 13, 15, 16) * "\n" * _sd_r(17, 19, 20, 18) * "\n",
    12 => "/BRIC20/3000001\n#SET_ELEMENT=PhysicalVolume11\n" * _sd_r(1, 1:8...) * "\n" *
          _sd_r(9, 12, 14, 10, 11, 13, 15, 16) * "\n" * _sd_r(17, 19, 20, 18) * "\n",
    6 => "/BRICK/3000001\n#SET_ELEMENT=PhysicalVolume11\n" * _sd_r(1, 4, 1, 3, 6, 5, 2, 2, 5) * "\n",
    18 => "/BRICK/3000001\n#SET_ELEMENT=PhysicalVolume11\n" * _sd_r(1, 1:15...) * "\n",
    7 => "", 14 => "", 15 => "")

function _sd_one_element(msh)
    n = Tessella.Elements.msh_num_nodes(msh)
    return Tessella.Elements.MixedMesh(rand(3, n),
        [Tessella.Elements.ElementBlock(msh, reshape(Int32(1):Int32(n), n, 1), Int32[0])];
        elementary_entities=[Int32[1]])
end

# The text between the node table and the first set or end keyword.
function _sd_sections(text, rad)
    body = rad ? split(text, "\n/NODE\n")[2] : split(text, "\n*NODE\n")[2]
    lines = split(body, '\n')
    first = findfirst(l -> rad ? startswith(l, "/") && !startswith(l, "/END") &&
                                 !startswith(l, "/GR") : startswith(l, "*ELEMENT"), lines)
    first === nothing && return ""
    stop = findnext(l -> rad ? (startswith(l, "/END") || startswith(l, "/GR")) :
                         (startswith(l, "*SET") || startswith(l, "*END")), lines, first)
    return join(lines[first:stop-1], "\n") * "\n"
end

@testset "KEY/RAD element records match Gmsh 4.15.2" begin
    mktempdir() do dir
        for (table, rad, ext) in ((_SD_GMSH_KEY, false, "key"), (_SD_GMSH_RAD, true, "rad"))
            for (msh, expected) in table
                path = joinpath(dir, "t$msh.$ext")
                rad ? Tessella.IO.write_rad(path, _sd_one_element(msh)) :
                      Tessella.IO.write_key(path, _sd_one_element(msh))
                @test _sd_sections(read(path, String), rad) == expected
            end
        end
        # Cells of one block on two entities are both written, and element
        # records and set lists share one numbering across blocks.
        coords = rand(3, 7)
        mesh = Tessella.Elements.MixedMesh(coords,
            [Tessella.Elements.ElementBlock(2, Int32[1 2; 2 3; 3 4], Int32[5, 5]),
             Tessella.Elements.ElementBlock(3, reshape(Int32[4, 5, 6, 7], 4, 1), Int32[5])];
            elementary_entities=[Int32[1, 2], Int32[2]])
        key = joinpath(dir, "two.key")
        Tessella.IO.write_key(key, mesh)
        text = read(key, String)
        @test occursin("*ELEMENT_SHELL\n\$#SET_ELEMENT=PhysicalSurface11\n1, 2000001, 1, 2, 3, 3\n", text)
        @test occursin("*ELEMENT_SHELL\n\$#SET_ELEMENT=PhysicalSurface22\n2, 2000002, 2, 3, 4, 4\n", text)
        @test occursin("3, 2000002, 4, 5, 6, 7\n", text)
        @test occursin("*SET_SHELL_LIST\n\$# PhysicalSurface5\n1\n1, 2, 3\n", text)
        # The list of a group of points has their nodes. Lines without a group can stay out.
        points = Tessella.Elements.MixedMesh(coords,
            [Tessella.Elements.ElementBlock(15, reshape(Int32[7], 1, 1), Int32[9]),
             Tessella.Elements.ElementBlock(1, Int32[1 2; 2 3], Int32[0, 4])];
            elementary_entities=[Int32[1], Int32[1, 2]])
        Tessella.IO.write_key(key, points; ungrouped_lines=false)
        text = read(key, String)
        @test occursin("*SET_NODE_LIST\n\$# PhysicalLine9\n1\n7\n", text)
        @test count("*ELEMENT_BEAM", text) == 1 && occursin("\n3, 1000002, 2, 3\n", text)
        rad = joinpath(dir, "two.rad")
        Tessella.IO.write_rad(rad, mesh)
        rtext = read(rad, String)
        @test occursin("/SH3N/2000001\n#SET_ELEMENT=PhysicalSurface11\n" * _sd_r(1, 1, 2, 3) * "\n", rtext)
        @test occursin("/SH3N/2000002\n#SET_ELEMENT=PhysicalSurface22\n" * _sd_r(2, 2, 3, 4) * "\n", rtext)
        @test occursin("/SHELL/2000002\n#SET_ELEMENT=PhysicalSurface22\n" * _sd_r(3, 4, 5, 6, 7) * "\n", rtext)
        @test occursin("/GRSH3N/SH3N/1\nPhysicalSurface5\n" * _sd_r(1, 2) * "\n", rtext)
    end
end

@testset "Tochnog lists the nodes of a grid row by row" begin
    # As in the examples for -quad4, -quad9 and -hex8 in its manual. Gmsh goes around the faces.
    mktempdir() do dir
        path = joinpath(dir, "cell.dat");E = Tessella.Elements
        for (msh, name) in (8 => "-bar3", 3 => "-quad4", 10 => "-quad9", 5 => "-hex8", 12 => "-hex27")
            n = E.msh_num_nodes(msh);at = zeros(3, n)
            reference = E.lagrange_nodes(msh);at[axes(reference, 1), :] = reference
            Tessella.IO.write_dat(path, E.MixedMesh(at, [E.ElementBlock(msh, reshape(Int32[1:n;], n, 1), Int32[1])]))
            fields = split(only(filter(startswith("element "), readlines(path))))
            nodes = parse.(Int, fields[4:end])
            @test fields[3] == name && length(nodes) == n
            @test issorted([reverse(at[:, k]) .+ 0.0 for k in nodes])
        end
        @test_logs (:warn, r"no Quadrilateral 8 cells, 1 left out") Tessella.IO.write_dat(path, _sd_one_element(16))
        @test_logs (:warn, r"no Pyramid 5 cells, 1 left out") Tessella.IO.write_key(path, _sd_one_element(7))
    end
end

@testset "MATLAB section names match Gmsh 4.15.2 getMATLABName" begin
    mktempdir() do dir
        for (msh, name) in ((20, "TRIANGLES9"), (21, "TRIANGLES10"), (24, "TRIANGLES15I"),
                            (26, "LINES4"), (27, "LINES5"), (29, "TETS20"), (23, "TRIANGLES15"))
            path = joinpath(dir, "t$msh.m")
            Tessella.IO.write_m(path, _sd_one_element(msh))
            sections = [l for l in readlines(path) if startswith(l, "msh.") &&
                        !any(k -> startswith(l, "msh." * k), ("nbNod", "POS", "MAX", "MIN"))]
            @test sections == ["msh.$name =["]
        end
    end
end
