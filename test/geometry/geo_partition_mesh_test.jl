module GeoPartitionMeshFunctionalChecks
# Functional checks for the `.geo` `PartitionMesh(n)` statement: the native
# OCC box mesh is the smallest input whose lower-BRep transport exercises
# native topology normalization (OCC wire/shell use flags vs actual cell
# directions), the multi-sheet interface junction (one nonmanifold valence-4
# edge where two partition-2 wedges meet the same partition-1 carrier arc),
# junction seam chains and Point15 junction entities, ghost layers and the
# MSH 4.1 `$PartitionedEntities` writer that `.msh` Save upgrades into.
using Test, Tessella
const E = Tessella.Elements
const API = Tessella.API

const BOX = """
SetFactory("OpenCASCADE");
Box(1) = {0,0,0, 1,1,1};
Mesh 3;
"""

function _pm_execute(extra)
    mktempdir() do dir
        src = joinpath(dir,"pm_case.geo")
        write(src,BOX*extra)
        Tessella.GeoExec.execute_geo(src)
    end
end

function _pm_api_partitions()
    API.initialize()
    try
        API.model.occ.add_box(0.,0.,0.,1.,1.,1.;tag=1)
        API.model.occ.synchronize()
        API.mesh.generate(3)
        API.mesh.partition(3)
        parts = Dict{UInt64,Int32}()
        for (dim,tag) in API.model.get_entities(3)
            owners = API.model.get_partitions(dim,tag)
            isempty(owners) && continue
            kinds,tags,_ = API.mesh.get_elements(dim,tag)
            for (kind,ids) in zip(kinds,tags)
                kind==4 || continue
                for uid in ids
                    parts[uid] = only(owners)
                end
            end
        end
        return parts
    finally
        API.finalize()
    end
end

function _pm_cell_partitions(mesh)
    data = mesh.entity_data
    out = Dict{UInt64,Int32}()
    for (block,tags,owners) in zip(mesh.blocks,data.external_element_tags,
                                   data.block_entities),
        (uid,owner) in zip(tags,owners)
        block.msh==4 || continue
        entity = mesh.partition_data.entities[(3,Int(owner))]
        out[uid] = only(entity.partitions)
    end
    return out
end

_counts(mesh) = Dict(Int(block.msh)=>count(b->b.msh==block.msh,mesh.blocks) for
    block in mesh.blocks)
_ncells(mesh,msh) = sum(size(b.nodes,2) for b in mesh.blocks if b.msh==msh)

@testset "GEO PartitionMesh partitions an OCC box mesh" begin
    mktempdir() do directory
        out = joinpath(directory,"out.msh")
        ex = _pm_execute("PartitionMesh(3);\nSave \"$(replace(out,"\\"=>"/"))\";\n")
        mesh = ex.mesh
        @test mesh isa MixedMesh
        @test mesh.partition_data!==nothing
        @test mesh.partition_data.num_partitions == 3
        dim_counts = Dict(d=>count(k->k[1]==d,keys(mesh.partition_data.entities)) for d in 0:3)
        @test dim_counts[3]==3                       # one Region child per partition
        @test dim_counts[2]>0 && dim_counts[1]>0    # surface + interface/seam children
        # Compare every tetrahedron's owner to an independent run through
        # the public API with the same default partitioning options.
        geo = _pm_cell_partitions(mesh)
        refparts = _pm_api_partitions()
        @test keys(geo) == keys(refparts)
        @test geo == refparts
        @test all(k->count(==(k),values(geo))>0,Int32(1):Int32(3))
        # Saved file carries MSH 4.1 partition metadata even through `.msh`.
        txt = read(out,String)
        @test occursin("\$PartitionedEntities",txt)
        @test occursin("4.1",split(txt,'\n')[2])
        @test !occursin("\$GhostElements",txt)
        pe = split(txt[first(findfirst("\$PartitionedEntities",txt)):end],'\n')
        @test parse(Int,pe[2]) == 3                # numPartitions
    end
end

@testset "GEO PartitionMesh option combinations" begin
    seen = Dict{Tuple{Int,Int},NamedTuple}()
    for (topo,ghost) in ((0,0),(0,1),(1,0),(1,1))
        saved = mktempdir() do directory
            out = replace(joinpath(directory,"out.msh"),"\\"=>"/")
            ex = _pm_execute("Mesh.PartitionCreateTopology=$topo;\n" *
                             "Mesh.PartitionCreateGhostCells=$ghost;\n" *
                             "PartitionMesh(3);\nSave \"$out\";\n")
            (ex.mesh,read(out,String))
        end
        mesh,text = saved
        # Ghost entities are declared in $PartitionedEntities only.
        @test occursin("\$Entities\n8 12 6 1\n",text)
        @test mesh.partition_data.num_partitions == 3
        n_interface = count(keys(mesh.partition_data.entities)) do key
            key[1]==2 && length(mesh.partition_data.entities[key].partitions)>1
        end
        nghost = length(mesh.partition_data.ghost_elements)
        seen[(topo,ghost)] = (interfaces=n_interface,ghosts=nghost,
            tets=_ncells(mesh,4),seams=_ncells(mesh,1))
        @test (n_interface>0) == (topo==1)
        @test (nghost>0) == (ghost==1)
        @test _ncells(mesh,4) > 0
    end
    @test seen[(1,0)].seams > seen[(0,0)].seams    # topology emits seam cells
    @test seen[(1,0)].tets == seen[(0,0)].tets     # topology adds no cells
    @test seen[(0,1)].tets == seen[(0,0)].tets     # ghosts stay aliases
end

# What `generate` makes again after a partition: the new Surfaces count as
# meshed, the new Curves do not. Steps: p partitions, a digit generates. Nodes,
# segments and Point cells are Gmsh 4.15.2's.
@testset "generate after partition: $dim, $steps" for (dim,steps,expected) in (
        (2,"2p222",[(98,32,4),(98,42,6),(98,42,6),(139,74,10),(139,74,10)]),(2,"2p12",[(98,32,4),(98,42,6),(73,74,10),(139,74,10)]),
        (3,"3p23",[(339,72,8),(339,103,13),(294,103,13),(433,175,21)]),(3,"3p1",[(339,72,8),(339,103,13),(162,175,21)]))
    API.initialize()
    try
        API.option("General.Terminal",0)
        dim==2 ? API.model.occ.add_rectangle(0,0,0,1,1) : API.model.occ.add_box(0,0,0,1,1,1)
        API.model.occ.synchronize();API.option("Mesh.MeshSizeMax",dim==2 ? 0.25 : 0.5)
        found=map(collect(steps)) do step
            step=='p' ? API.mesh.partition(2) : API.mesh.generate(parse(Int,step))
            (length(API.mesh.get_nodes()[1]),(length(API.mesh.get_elements_by_type(t)[1]) for t in (1,15))...)
        end
        @test found==expected
    finally
        API.finalize()
    end
end

@testset "GEO PartitionMesh again, and on quadratic meshes" begin
    box = """
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Transfinite Curve {:} = 4;
        Transfinite Surface {:};
        Transfinite Volume {1};
        """
    ghosts = "Mesh.PartitionCreateGhostCells = 1;\n"
    quadratic = "Mesh.ElementOrder = 2;\nMesh 3;\nPartitionMesh 3;\n"
    # Nodes and cells by type are Gmsh 4.15.2's. Ghost cells count again.
    for (commands, parts, nodes, cells) in (
            ("Mesh 3;\nPartitionMesh 3;\nPartitionMesh 2;\n", 2, 64, Dict(1 => 48, 2 => 130, 4 => 162, 15 => 12)),
            (ghosts * "Mesh 3;\nPartitionMesh 3;\nPartitionMesh 2;\n", 2, 64,
             Dict(1 => 48, 2 => 130, 4 => 287, 15 => 12)),
            (quadratic, 3, 343, Dict(8 => 60, 9 => 140, 11 => 162, 15 => 17)),
            (ghosts * quadratic, 3, 343, Dict(8 => 60, 9 => 140, 11 => 359, 15 => 17)))
        API.initialize()
        try
            API.option("General.Terminal", 0)
            mktempdir() do directory
                path = joinpath(directory, "parts.geo")
                write(path, box * commands)
                API.open(path)
            end
            types, tags, _ = API.mesh.get_elements()
            @test API.model.get_number_of_partitions() == parts
            @test length(API.mesh.get_nodes()[1]) == nodes
            @test Dict(zip(types, length.(tags))) == cells
        finally
            API.finalize()
        end
    end
end

@testset "GEO PartitionMesh on absent meshes is a warning" begin
    # `GModel::partitionMesh(0)` is a silent no-op upstream.
    @test _pm_execute("PartitionMesh(0);\n") isa Tessella.GeoExec.GeoExecution
    # With no current mesh upstream emits `No mesh nodes were found` as a
    # `Msg::Warning` and continues.
    ex = _pm_execute("Delete Meshes;\nPartitionMesh(3);\n")
    @test isempty(ex.errors)
    @test ex.warnings==["No mesh nodes were found"]
end
end
