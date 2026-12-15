# Optional SDK comparisons, included by core/elements_test.jl with TESSELLA_LIVE_GMSH=true.
const GMSH_FAMILY_NAME = Dict(
    :pnt => "Point", :lin => "Line", :tri => "Triangle",
    :qua => "Quadrangle", :tet => "Tetrahedron", :hex => "Hexahedron",
    :pri => "Prism", :pyr => "Pyramid",
)
const PROPERTY_API_GAPS = Set([90,91,106,107,108,109,110,
                               111,112,113,114,115,116,117,140])
const PRISM_PROPERTY_GAPS = setdiff(PROPERTY_API_GAPS, Set([140]))

function gmsh_python_environment()
    python_name = get(ENV, "TESSELLA_PYTHON", "python3")
    python = Sys.which(python_name)
    # Windows CPython installs name the interpreter `python` rather than the
    # POSIX `python3`; fall back when the env var did not pin a name.
    if python === nothing && !haskey(ENV, "TESSELLA_PYTHON")
        python = Sys.which("python")
        python !== nothing && (python_name = "python")
    end
    python === nothing && error("Python executable '$python_name' was not found")

    paths = String[]
    explicit = get(ENV, "TESSELLA_GMSH_PYTHONPATH", "")
    if !isempty(explicit)
        push!(paths, explicit)
    else
        gmsh = Sys.which("gmsh")
        if gmsh !== nothing
            candidate = normpath(joinpath(dirname(realpath(gmsh)), "..", "lib"))
            isfile(joinpath(candidate, "gmsh.py")) && push!(paths, candidate)
        end
    end
    inherited = get(ENV, "PYTHONPATH", "")
    isempty(inherited) || push!(paths, inherited)
    return python, join(paths, Sys.iswindows() ? ';' : ':')
end

function run_gmsh_oracle()
    tags = join(sort!(collect(keys(EXPECTED_SPECS))), ",")
    shapes = String[]
    for tag in sort!(collect(keys(EXPECTED_SPECS)))
        spec = EXPECTED_SPECS[tag]
        spec.family === :trih && continue
        name = repr(GMSH_FAMILY_NAME[spec.family])
        serendipity = spec.serendipity ? "True" : "False"
        push!(shapes, "($tag,$name,$(spec.order),$serendipity)")
    end
    shape_table = join(shapes, ",")
    special_tags = join(sort!(collect(keys(EXPECTED_SPECIAL))), ",")

    script = """
import gmsh

TAGS = [$tags]
SHAPES = [$shape_table]
SPECIAL_TAGS = [$special_tags]

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
try:
    print("VERSION\\t" + gmsh.__version__)
    for element_type in TAGS:
        try:
            name, dim, order, nnodes, coords, nprimary = \\
                gmsh.model.mesh.getElementProperties(element_type)
            flat = ",".join(format(float(x), ".17g") for x in coords)
            print("PROP\\t{}\\tOK\\t{}\\t{}\\t{}\\t{}\\t{}\\t{}".format(
                element_type, name.replace("\\t", " "), dim, order,
                nnodes, nprimary, flat))
        except Exception:
            print("PROP\\t{}\\tERROR".format(element_type))

    for element_type in SPECIAL_TAGS:
        try:
            name, dim, order, nnodes, coords, nprimary = \\
                gmsh.model.mesh.getElementProperties(element_type)
            print("SPECIAL\\t{}\\tOK\\t{}\\t{}\\t{}\\t{}\\t{}".format(
                element_type, name.replace("\\t", " "), dim, order,
                nnodes, nprimary))
        except Exception:
            print("SPECIAL\\t{}\\tERROR".format(element_type))

    for expected, family, order, serendipity in SHAPES:
        actual = gmsh.model.mesh.getElementType(family, order, serendipity)
        print("TYPE\\t{}\\t{}".format(expected, actual))

    # getElementProperties currently throws while constructing high-order prism
    # closures. Generate a straight one-prism mesh instead: its global (x,y,z)
    # equal local (u,v,(w+1)/2), independently exposing every node in order.
    for order in range(3, 10):
        for incomplete in (False, True):
            expected = gmsh.model.mesh.getElementType("Prism", order, incomplete)
            gmsh.clear()
            gmsh.model.add("reference_prism")
            geo = gmsh.model.geo
            p = [geo.addPoint(0, 0, 0), geo.addPoint(1, 0, 0),
                 geo.addPoint(0, 1, 0)]
            lines = [geo.addLine(p[0], p[1]), geo.addLine(p[1], p[2]),
                     geo.addLine(p[2], p[0])]
            surface = geo.addPlaneSurface([geo.addCurveLoop(lines)])
            geo.extrude([(2, surface)], 0, 0, 1, numElements=[1],
                        recombine=True)
            geo.synchronize()
            for _, curve in gmsh.model.getEntities(1):
                gmsh.model.mesh.setTransfiniteCurve(curve, 2)
            gmsh.model.mesh.setTransfiniteSurface(surface)
            gmsh.model.mesh.generate(3)
            gmsh.option.setNumber("Mesh.SecondOrderIncomplete", int(incomplete))
            gmsh.model.mesh.setOrder(order)

            types, element_tags, connectivities = gmsh.model.mesh.getElements(3)
            volume = [(int(t), ts, ns) for t, ts, ns in
                      zip(types, element_tags, connectivities) if len(ts)]
            if len(volume) != 1 or volume[0][0] != expected or len(volume[0][1]) != 1:
                raise RuntimeError("did not generate the expected single prism")
            connectivity = volume[0][2]
            node_tags, node_coords, _ = gmsh.model.mesh.getNodes()
            node_index = {int(tag): i for i, tag in enumerate(node_tags)}
            flat = []
            for tag in connectivity:
                i = node_index[int(tag)]
                flat.extend(float(x) for x in node_coords[3*i:3*i+3])
            text = ",".join(format(x, ".17g") for x in flat)
            print("PRISM\\t{}\\t{}\\t{}".format(expected, len(connectivity), text))
finally:
    gmsh.finalize()
"""

    python, pythonpath = gmsh_python_environment()
    command = Cmd([python, "-c", script])
    isempty(pythonpath) || (command = addenv(command, "PYTHONPATH" => pythonpath))
    output = read(command, String)

    version = ""
    properties = Dict{Int,Any}()
    special_properties = Dict{Int,Any}()
    type_lookups = Dict{Int,Int}()
    prism_nodes = Dict{Int,Tuple{Int,Vector{Float64}}}()
    for line in eachline(IOBuffer(output))
        fields = split(line, '\t'; keepempty=true)
        if fields[1] == "VERSION"
            version = fields[2]
        elseif fields[1] == "PROP"
            tag = parse(Int, fields[2])
            if fields[3] == "ERROR"
                properties[tag] = nothing
            else
                coordinates = isempty(fields[9]) ? Float64[] :
                    parse.(Float64, split(fields[9], ','))
                properties[tag] = (
                    name=fields[4], dim=parse(Int, fields[5]),
                    order=parse(Int, fields[6]), nnodes=parse(Int, fields[7]),
                    nprimary=parse(Int, fields[8]), coordinates=coordinates,
                )
            end
        elseif fields[1] == "SPECIAL"
            tag = parse(Int, fields[2])
            if fields[3] == "ERROR"
                special_properties[tag] = nothing
            else
                special_properties[tag] = (
                    name=fields[4], dim=parse(Int, fields[5]),
                    order=parse(Int, fields[6]), nnodes=parse(Int, fields[7]),
                    nprimary=parse(Int, fields[8]),
                )
            end
        elseif fields[1] == "TYPE"
            type_lookups[parse(Int, fields[2])] = parse(Int, fields[3])
        elseif fields[1] == "PRISM"
            prism_nodes[parse(Int, fields[2])] = (
                parse(Int, fields[3]), parse.(Float64, split(fields[4], ',')))
        else
            error("unexpected Gmsh oracle output: $line")
        end
    end
    return (; version, properties, special_properties, type_lookups, prism_nodes)
end

function gmsh_check(path)
    executable = Sys.which("gmsh")
    executable === nothing && error("gmsh executable was not found")
    output = IOBuffer()
    process = run(pipeline(ignorestatus(
        `$executable $path -check -parse_and_exit -v 5`),
        stdout=output, stderr=output))
    return success(process), String(take!(output))
end

function gmsh_rewrite(input,output;version::Float64,binary::Bool)
    script = raw"""
import gmsh
import sys

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.option.setNumber("Mesh.IgnorePeriodicity", 0)
try:
    gmsh.open(sys.argv[1])
    if "Periodic" in gmsh.model.getAttributeNames():
        gmsh.model.removeAttribute("Periodic")
    gmsh.option.setNumber("Mesh.MshFileVersion", float(sys.argv[3]))
    gmsh.option.setNumber("Mesh.Binary", int(sys.argv[4]))
    gmsh.write(sys.argv[2])
    print(gmsh.__version__)
finally:
    gmsh.finalize()
"""
    python,pythonpath=gmsh_python_environment()
    command=Cmd([python,"-c",script,input,output,string(version),binary ? "1" : "0"])
    isempty(pythonpath) || (command=addenv(command,"PYTHONPATH"=>pythonpath))
    return strip(read(command,String))
end

function gmsh_element_summary_without_finalize(path;probe_tags=Int[])
    # Gmsh 4.15.2 constructs type 69 correctly but crashes while destroying it.
    # Exit the subprocess directly after the independent API has parsed and
    # enumerated the mesh. This is a parser probe only: normal Gmsh-compatible
    # output is rejected because a normal process lifecycle is unsafe.
    script = raw"""
import gmsh
import os
import sys

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.logger.start()
gmsh.open(sys.argv[1])
node_tags, _, _ = gmsh.model.mesh.getNodes()
types, element_blocks, _ = gmsh.model.mesh.getElements()
counts = {int(t): len(tags) for t, tags in zip(types, element_blocks)}
print("VERSION\t" + gmsh.__version__)
print("NODES\t{}".format(len(node_tags)))
print("ELEMENTS\t{}".format(sum(counts.values())))
for element_type, count in sorted(counts.items()):
    print("TYPE\t{}\t{}".format(element_type, count))
for tag in (int(x) for x in sys.argv[2].split(",") if x):
    element_type, nodes, _, _ = gmsh.model.mesh.getElement(tag)
    print("PROBE\t{}\t{}\t{}".format(tag, element_type, len(nodes)))
for message in gmsh.logger.get():
    print("LOG\t" + message.replace("\t", " "))
sys.stdout.flush()
os._exit(0)
"""
    python,pythonpath=gmsh_python_environment()
    probes=join(probe_tags,",")
    command=Cmd([python,"-c",script,path,probes])
    isempty(pythonpath) || (command=addenv(command,"PYTHONPATH"=>pythonpath))
    version=""; nodes=0; elements=0; counts=Dict{Int,Int}()
    probed=Dict{Int,Tuple{Int,Int}}(); messages=String[]
    for line in eachline(IOBuffer(read(command,String)))
        fields=split(line,'\t')
        if fields[1]=="VERSION"
            version=fields[2]
        elseif fields[1]=="NODES"
            nodes=parse(Int,fields[2])
        elseif fields[1]=="ELEMENTS"
            elements=parse(Int,fields[2])
        elseif fields[1]=="TYPE"
            counts[parse(Int,fields[2])]=parse(Int,fields[3])
        elseif fields[1]=="PROBE"
            probed[parse(Int,fields[2])]=(
                parse(Int,fields[3]),parse(Int,fields[4]))
        elseif fields[1]=="LOG"
            push!(messages,fields[2])
        else
            error("unexpected Gmsh summary output: $line")
        end
    end
    return (;version,nodes,elements,counts,probed,messages)
end

function gmsh_physical_element_counts(path)
    script = raw"""
import gmsh
import sys

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
try:
    gmsh.open(sys.argv[1])
    print("VERSION\t" + gmsh.__version__)
    for dim, physical in sorted(gmsh.model.getPhysicalGroups()):
        counts = {}
        for entity in gmsh.model.getEntitiesForPhysicalGroup(dim, physical):
            types, tags, _ = gmsh.model.mesh.getElements(dim, entity)
            for element_type, element_tags in zip(types, tags):
                counts[int(element_type)] = counts.get(int(element_type), 0) + len(element_tags)
        for element_type, count in sorted(counts.items()):
            print("COUNT\t{}\t{}\t{}\t{}".format(
                dim, physical, element_type, count))
finally:
    gmsh.finalize()
"""
    python, pythonpath = gmsh_python_environment()
    command = Cmd([python, "-c", script, path])
    isempty(pythonpath) || (command = addenv(command, "PYTHONPATH" => pythonpath))
    version = ""
    counts = Dict{NTuple{3,Int},Int}()
    for line in eachline(IOBuffer(read(command, String)))
        fields = split(line, '\t')
        if fields[1] == "VERSION"
            version = fields[2]
        elseif fields[1] == "COUNT"
            counts[(parse(Int, fields[2]), parse(Int, fields[3]),
                    parse(Int, fields[4]))] = parse(Int, fields[5])
        else
            error("unexpected Gmsh MSH oracle output: $line")
        end
    end
    return version, counts
end

function gmsh_physical_name(path, dimension, tag)
    script = raw"""
import gmsh
import sys

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
try:
    gmsh.open(sys.argv[1])
    print(gmsh.__version__)
    print(gmsh.model.getPhysicalName(int(sys.argv[2]), int(sys.argv[3])))
finally:
    gmsh.finalize()
"""
    python,pythonpath=gmsh_python_environment()
    command=Cmd([python,"-c",script,path,string(dimension),string(tag)])
    isempty(pythonpath) || (command=addenv(command,"PYTHONPATH"=>pythonpath))
    # Windows CPython print() emits CRLF: normalize before splitting.
    lines=split(chomp(replace(read(command,String),"\r\n"=>"\n")),'\n';
                keepempty=true)
    length(lines)==2 || error("unexpected Gmsh physical-name oracle output")
    return lines[1],lines[2]
end

function gmsh_physical_entities(path)
    script = raw"""
import gmsh
import sys

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
try:
    gmsh.open(sys.argv[1])
    print("VERSION\t" + gmsh.__version__)
    for dim, physical in sorted(gmsh.model.getPhysicalGroups()):
        entities = gmsh.model.getEntitiesForPhysicalGroup(dim, physical)
        print("ENTITY\t{}\t{}\t{}".format(
            dim, physical, ",".join(str(int(x)) for x in entities)))
finally:
    gmsh.finalize()
"""
    python,pythonpath=gmsh_python_environment()
    command=Cmd([python,"-c",script,path])
    isempty(pythonpath) || (command=addenv(command,"PYTHONPATH"=>pythonpath))
    version=""; groups=Dict{Tuple{Int,Int},Vector{Int}}()
    for line in eachline(IOBuffer(read(command,String)))
        fields=split(line,'\t';keepempty=true)
        if fields[1]=="VERSION"
            version=fields[2]
        elseif fields[1]=="ENTITY"
            entities=isempty(fields[4]) ? Int[] : parse.(Int,split(fields[4],','))
            groups[(parse(Int,fields[2]),parse(Int,fields[3]))]=entities
        else
            error("unexpected Gmsh physical-entity oracle output: $line")
        end
    end
    return version,groups
end

function gmsh_external_tags(path)
    script = raw"""
import gmsh
import sys

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
try:
    gmsh.open(sys.argv[1])
    nodes, _, _ = gmsh.model.mesh.getNodes()
    _, element_blocks, _ = gmsh.model.mesh.getElements()
    elements = [int(x) for block in element_blocks for x in block]
    print("VERSION\t" + gmsh.__version__)
    print("NODES\t" + ",".join(str(int(x)) for x in sorted(nodes)))
    print("ELEMENTS\t" + ",".join(str(x) for x in sorted(elements)))
finally:
    gmsh.finalize()
"""
    python,pythonpath=gmsh_python_environment()
    command=Cmd([python,"-c",script,path])
    isempty(pythonpath) || (command=addenv(command,"PYTHONPATH"=>pythonpath))
    lines=collect(eachline(IOBuffer(read(command,String))))
    length(lines)==3 || error("unexpected Gmsh external-tag oracle output")
    parse_tags(line)=begin
        fields=split(line,'\t';keepempty=true)
        isempty(fields[2]) ? Int[] : parse.(Int,split(fields[2],','))
    end
    return split(lines[1],'\t')[2],parse_tags(lines[2]),parse_tags(lines[3])
end

function write_gmsh_reference_mesh(directory)
    script = raw"""
import gmsh
import os
import sys

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
try:
    gmsh.model.add("mixed_reference")
    cases = [
        (1, 11, 6, 1, [101, 305],
         [0, 0, 0, 1, 0, 0]),
        (2, 22, 5, 2, [701, 702, 999],
         [3, 0, 0, 4, 0, 0, 3, 1, 0]),
        (3, 33, 7, 4, [1201, 1202, 1203, 1400],
         [6, 0, 0, 7, 0, 0, 6, 1, 0, 6, 0, 1]),
    ]
    for dim, entity, physical, element_type, nodes, coordinates in cases:
        gmsh.model.addDiscreteEntity(dim, entity)
        gmsh.model.mesh.addNodes(dim, entity, nodes, coordinates)
        gmsh.model.mesh.addElementsByType(
            entity, element_type, [2000 + entity], nodes)
        gmsh.model.addPhysicalGroup(dim, [entity], physical)
        gmsh.model.setPhysicalName(dim, physical, "group {}".format(physical))
    for binary in (0, 1):
        gmsh.option.setNumber("Mesh.Binary", binary)
        for version in (2.2, 4.1):
            gmsh.option.setNumber("Mesh.MshFileVersion", version)
            suffix = "-binary" if binary else ""
            gmsh.write(os.path.join(
                sys.argv[1], "gmsh-reference-{}{}.msh".format(version, suffix)))
    gmsh.clear()
    gmsh.model.add("empty_reference")
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    for binary in (0, 1):
        gmsh.option.setNumber("Mesh.Binary", binary)
        suffix = "-binary" if binary else ""
        gmsh.write(os.path.join(
            sys.argv[1], "gmsh-empty-4.1{}.msh".format(suffix)))
    print(gmsh.__version__)
finally:
    gmsh.finalize()
"""
    python,pythonpath=gmsh_python_environment()
    command=Cmd([python,"-c",script,directory])
    isempty(pythonpath) || (command=addenv(command,"PYTHONPATH"=>pythonpath))
    return strip(read(command,String))
end

@testset "installed Gmsh 4.15.2 differential" begin
    oracle = run_gmsh_oracle()
    @test oracle.version == "4.15.2"
    @test Set(keys(oracle.properties)) == Set(keys(EXPECTED_SPECS))
    @test Set(tag for (tag, value) in oracle.properties if value === nothing) ==
          PROPERTY_API_GAPS

    @test Set(keys(oracle.special_properties)) == Set(keys(EXPECTED_SPECIAL))
    @test Set(tag for (tag, value) in oracle.special_properties if value === nothing) ==
          Set([67,68,70,138,139])
    expected_special_properties = Dict(
        34 => ("Polygon", 2),
        35 => ("Polyhedron", 3),
        69 => ("Polygon Border", 2),
        133 => ("Point Xfem", 0),
        134 => ("Line Xfem", 1),
        135 => ("Triangle Xfem", 2),
        136 => ("Tetrahedron Xfem", 3),
    )
    for (tag, (name, dim)) in expected_special_properties
        actual = oracle.special_properties[tag]
        @test (actual.name, actual.dim, actual.order,
               actual.nnodes, actual.nprimary) == (name, dim, 1, 0, 0)
    end

    @test Set(keys(oracle.type_lookups)) == setdiff(Set(keys(EXPECTED_SPECS)), Set([140]))
    for (expected, actual) in oracle.type_lookups
        @test actual == expected
    end

    for tag in sort!(collect(setdiff(Set(keys(EXPECTED_SPECS)),
                                     PROPERTY_API_GAPS)))
        expected = EXPECTED_SPECS[tag]
        actual = oracle.properties[tag]
        ambiguous_incomplete_name=expected.serendipity && any(
            candidate.family===expected.family && !candidate.serendipity &&
            candidate.nnodes==expected.nnodes for candidate in
            values(EXPECTED_SPECS))
        expected_name=expected.family===:pnt ? "Point" :
            "$(GMSH_NAME_PREFIX[expected.family]) $(expected.nnodes)" *
            (ambiguous_incomplete_name ? "I" : "")
        @test actual.name==expected_name
        @test actual.dim == expected.dim
        @test actual.order == expected.order
        @test actual.nnodes == expected.nnodes
        @test actual.nprimary == PRIMARY_NODES[expected.family]

        coordinate_dimension = max(expected.dim, 1)
        coordinates = ElementsUnderTest.lagrange_nodes(tag)
        wanted = vec(coordinates[1:coordinate_dimension, :])
        @test length(actual.coordinates) == length(wanted)
        @test isapprox(actual.coordinates, wanted; atol=8eps(Float64),
                       rtol=8eps(Float64))

        tessella=ElementsUnderTest.msh_properties(tag)
        @test (tessella.name,tessella.dim,tessella.order,tessella.num_nodes,
               tessella.num_primary_nodes)==
              (actual.name,actual.dim,actual.order,actual.nnodes,actual.nprimary)
        @test isapprox(tessella.local_node_coordinates,actual.coordinates;
                       atol=8eps(Float64),rtol=8eps(Float64))
    end

    @test Set(keys(oracle.prism_nodes)) == PRISM_PROPERTY_GAPS
    for tag in sort!(collect(PRISM_PROPERTY_GAPS))
        expected = EXPECTED_SPECS[tag]
        nnodes, global_coordinates = oracle.prism_nodes[tag]
        @test nnodes == expected.nnodes
        coordinates = copy(ElementsUnderTest.lagrange_nodes(tag))
        coordinates[3, :] .= (coordinates[3, :] .+ 1) ./ 2
        @test length(global_coordinates) == length(coordinates)
        @test isapprox(global_coordinates, vec(coordinates); atol=2e-8, rtol=2e-8)
        properties=ElementsUnderTest.msh_properties(tag)
        @test properties.num_nodes==nnodes
        @test properties.local_node_coordinates==vec(
            ElementsUnderTest.lagrange_nodes(tag))
    end

    @test ElementsUnderTest.msh_properties(140).name=="Trihedron"

    for (tag,(name,dimension)) in expected_special_properties
        tessella=ElementsUnderTest.msh_properties(tag)
        @test (tessella.name,tessella.dim,tessella.order,tessella.num_nodes,
               tessella.num_primary_nodes)==(name,dimension,1,0,0)
        @test isempty(tessella.local_node_coordinates)
    end
end
