module CLIPartSplitFunctionalChecks
# Functional checks for `-part_split` and its aliases `-part_split_files` /
# `-oneFilePerPart` (upstream `Mesh.PartitionSplitMeshFiles`): one
# `<stem>_<p>.msh` per partition carrying the partition's own cells,
# shared interfaces and ghost copies on its ghost entity.
using Test, Tessella
const E=Tessella.Elements

const SQUARE="""
Point(1)={0,0,0,0.4};Point(2)={1,0,0,0.4};
Point(3)={1,1,0,0.4};Point(4)={0,1,0,0.4};
Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};
"""
# Two Tet4 sharing a face on volume entity 1 — the smallest ghost-producing
# partition: each side owns one tet and ghosts the other.
const TWO_TETS="""
\$MeshFormat
4.1 0 8
\$EndMeshFormat
\$Entities
0 0 0 1
1 0 0 0 1 1 0 0 0
\$EndEntities
\$Nodes
1 5 1 5
3 1 0 5
1
2
3
4
5
0 0 0
1 0 0
0 1 0
0 0 1
1 1 1
\$EndNodes
\$Elements
1 2 1 2
3 1 4 2
1 1 2 3 4
2 2 3 4 5
\$EndElements
"""

_block_ncells(block::E.ElementBlock)=size(block.nodes,2)
_block_ncells(block::E.SpecialElementBlock)=length(block.tags)
_block_nodes(block::E.ElementBlock,j)=block.nodes[:,j]
_block_nodes(block::E.SpecialElementBlock,j)=
    view(block.connectivity,Int(block.offsets[j]):Int(block.offsets[j+1])-1)
_block_dim(block::E.ElementBlock)=E.msh_dimension(block.msh)
_block_dim(block::E.SpecialElementBlock)=E.MSH_SPECIAL_TYPES[block.msh].dim
total_cells(m)=sum(_block_ncells,m.blocks)

# Cell identity across files: the sorted public node tags — independent of
# each file's node renumbering.
function cell_key(m,bi,j)
    tags=m.entity_data.external_node_tags
    return sort!([tags[Int(node)] for node in _block_nodes(m.blocks[bi],j)])
end

# Exclusive cells belong to one partition. Interfaces belong to all listed
# partitions, while ghost copies live on the receiving ghost entity.
function partition_sets(m,partition)
    data=m.entity_data;pdata=m.partition_data
    ghost_tags=Set(Int(tag) for (tag,part) in pdata.ghost_entities
                   if Int(part)==partition)
    own=Set{Vector{UInt64}}();ghost=Set{Vector{UInt64}}()
    shared=Set{Vector{UInt64}}()
    for (bi,block) in enumerate(m.blocks)
        entities=data.block_entities[bi];dim=_block_dim(block)
        for j in 1:_block_ncells(block)
            key=cell_key(m,bi,j);tag=Int(entities[j])
            record=get(pdata.entities,(dim,tag),nothing)
            if record!==nothing && Int32(partition) in record.partitions
                push!(length(record.partitions)==1 ? own : shared,key)
            elseif tag in ghost_tags
                push!(ghost,key)
            else
                error("split file cell on unexpected entity ($dim,$tag)")
            end
        end
    end
    return own,ghost,shared
end

cell_key_set(m)=Set(cell_key(m,bi,j) for (bi,block) in enumerate(m.blocks)
                    for j in 1:_block_ncells(block))

@testset "CLI partition files use the final destination stem" begin
    mktempdir() do directory
        source=joinpath(directory,"two_tets.msh")
        write(source,TWO_TETS)
        out=joinpath(directory,"sample.msh2")
        @test Tessella.CLI.main([source,"-part","2","-format","msh4",
            "-o",out,"-savePartTopology"])==out
        @test startswith(read(out,String),"\$MeshFormat\n4.1 ")
        @test occursin("D() = {1, 2};",read(joinpath(directory,"sample_topology.pro"),String))
        # A split requested through an option can also act on imported parts.
        out=mv(out,joinpath(directory,"sample.msh"))
        split=joinpath(directory,"parts.dat")
        flags=["-save","-setnumber","Mesh.PartitionSplitMeshFiles","1",
               "-o",split,"-format","msh4","-part_topo_pro"]
        first=joinpath(directory,"parts_1.msh")
        second=joinpath(directory,"parts_2.msh")
        write(first,"prior")
        @test_throws "require a .geo" Tessella.CLI.main([out,"-save","-string",
            "Mesh.PartitionSplitMeshFiles=1;","-o",split,"-format","msh4","-log",first])
        @test read(first,String)=="prior"
        @test_throws "alias" Tessella.CLI.main([out,flags...,"-log",first])
        @test read(first,String)=="prior"
        for (option,log) in (("Mesh[0].PartitionSplitMeshFiles",first),
                             ("Mesh[-1].PartitionTopologyFile",joinpath(directory,"parts_topology.pro")))
            write(log,"prior")
            @test_throws "alias" Tessella.CLI.main([out,"-save","-setnumber",option,"1",
                "-o",split,"-format","msh4","-log",log])
            @test read(log,String)=="prior"
        end
        rm(first)
        hardlink(out,second)
        saved=read(out)
        @test_throws "alias" Tessella.CLI.main([out,flags...])
        @test read(out)==saved
        @test !ispath(first)
        rm(second)
        flags[3]="Mesh[0].PartitionSplitMeshFiles"
        @test Tessella.CLI.main([out,flags...])==split
        @test !ispath(split)
        @test all(isfile,(first,second))
        @test occursin("D() = {1, 2};",read(joinpath(directory,"parts_topology.pro"),String))
    end
end

@testset "GEO partition options cannot clobber logs or statistics" begin
    mktempdir() do dir
        geo=joinpath(dir,"square.geo")
        first=joinpath(dir,"square_1.msh")
        topology=joinpath(dir,"square_topology.pro")
        for (option,path) in (("PartitionSplitMeshFiles",first),("PartitionTopologyFile",topology))
            assignment="Mesh.$option=1;"
            for injected in (true,false),flag in ("-log","-statreport","-append_statreport")
                write(geo,SQUARE*(injected ? "" : assignment))
                args=injected ? ["-string",assignment] : String[]
                write(path,"prior")
                @test_throws "alias" Tessella.CLI.main([geo,"-2","-part","3",args...,flag,path])
                @test read(path,String)=="prior"
                @test !isfile(joinpath(dir,"square.msh"))
            end
        end
        # With no CLI part count, the script can still issue PartitionMesh.
        # A hard link with an unrelated basename must also be protected.
        write(geo,SQUARE*"Mesh 2; Mesh.PartitionSplitMeshFiles=1; PartitionMesh(3);")
        alias=joinpath(dir,"report.txt")
        hardlink(first,alias)
        for action in ("-2","-save")
            @test_throws "alias" Tessella.CLI.main([geo,action,"-statreport",alias])
            @test read(first,String)=="prior"
        end
        # An explicit count limits which names a GEO option can select.
        write(geo,SQUARE*"Mesh.PartitionSplitMeshFiles=0; Printf(\"safe\");")
        outside=joinpath(dir,"square_4.msh")
        @test Tessella.CLI.main([geo,"-2","-part","3","-log",outside])==joinpath(dir,"square.msh")
        @test occursin("safe",read(outside,String))
    end
end

@testset "CLI -part_split/-oneFilePerPart/-part_split_files" begin
    mktempdir() do directory
        two_tets=joinpath(directory,"two_tets.msh");write(two_tets,TWO_TETS)
        original=E.read_mixed_msh(two_tets)
        second=joinpath(directory,"collision_2.msh")
        write(second,TWO_TETS)
        @test_throws ArgumentError Tessella.CLI.main([second,"-part","2",
            "-part_split","-o",joinpath(directory,"collision.msh")])
        @test read(second,String)==TWO_TETS
        @test !isfile(joinpath(directory,"collision_1.msh"))
        original_set=Set(cell_key(original,bi,j)
                         for (bi,block) in enumerate(original.blocks)
                         for j in 1:_block_ncells(block))
        @test length(original_set)==2

        # Gmsh 4.15.2 writes the interface triangle in both files in addition
        # to the owned tet and the neighbouring tet on its ghost entity.
        out=joinpath(directory,"split.msh")
        @test Tessella.CLI.main([two_tets,"-part","2","-part_ghosts",
            "-part_split","-o",out])==out
        @test !isfile(out)
        files=[joinpath(directory,"split_$p.msh") for p in 1:2]
        @test all(isfile,files)
        views=[E.read_mixed_msh(f) for f in files]
        sets=[partition_sets(v,p) for (p,v) in enumerate(views)]
        for (p,v) in enumerate(views)
            @test Tessella.validate(v).ok
            @test v.partition_data!==nothing
            @test Int(v.partition_data.num_partitions)==2
            own,ghost,shared=sets[p]
            @test total_cells(v)==3
            @test shared==Set([UInt64[2,3,4]])
            @test v.partition_data.entities[(2,1)].partitions==Int32[1,2]
            @test length(own)==1 && length(ghost)==1
            @test only(ghost)==only(sets[3-p][1])   # ghost = the other's own tet
            # One record per ghost copy: owner partition, single-destination
            # list naming this file's partition, index into this file's cells.
            records=v.partition_data.ghost_elements
            @test length(records)==1
            record=only(records)
            @test Int(record.partition)==3-p
            @test record.ghost_partitions==Int32[p]
            data=v.entity_data;index=0;ghost_entity_hit=false
            for (bi,block) in enumerate(v.blocks),j in 1:_block_ncells(block)
                index+=1
                index==Int(record.element) || continue
                tag=Int(data.block_entities[bi][j])
                ghost_entity_hit=any(
                    t==tag && Int(part)==p for (t,part) in
                    v.partition_data.ghost_entities)
            end
            @test ghost_entity_hit
            gtag=only(Int(tag) for (tag,part) in v.partition_data.ghost_entities
                      if Int(part)==p)
            @test haskey(data.entities,(3,gtag))
            # The file declares it in $PartitionedEntities only, as Gmsh's does.
            @test occursin("\$Entities\n0 0 0 1\n",read(files[p],String))
        end
        @test sets[1][1] ∪ sets[2][1] == original_set   # own cells partition the input

        # Both aliases produce identical split files.
        for (alias,stem) in (("-oneFilePerPart","al1"),("-part_split_files","al2"))
            Tessella.CLI.main([two_tets,"-part","2","-part_ghosts",
                alias,"-o",joinpath(directory,"$stem.msh")])
            for p in 1:2
                a=joinpath(directory,"$(stem)_$p.msh")
                @test isfile(a)
                @test cell_key_set(E.read_mixed_msh(a))==
                      cell_key_set(views[p])
            end
        end

        # Disable interface generation. MSH4 still declares the two volume
        # children, each with one owner and the original volume as parent.
        lab=joinpath(directory,"lab.msh")
        Tessella.CLI.main([two_tets,"-part","2","-part_no_topo","-part_split","-o",lab])
        @test !isfile(lab)
        label_views=[E.read_mixed_msh(joinpath(directory,"lab_$p.msh"))
                     for p in 1:2]
        @test all(v->Tessella.validate(v).ok,label_views)
        for (p,v) in enumerate(label_views)
            pdata=v.partition_data
            @test pdata!==nothing
            @test pdata.num_partitions==2
            @test isempty(pdata.ghost_entities) && isempty(pdata.ghost_elements)
            @test Set(keys(pdata.entities))==Set([(3,2),(3,3)])
            @test all(e->e.parent==(3,1) && isempty(e.boundaries),values(pdata.entities))
            @test pdata.entities[(3,4-p)].partitions==Int32[p]
            @test only(only(v.entity_data.block_entities))==4-p
        end
        label_union=union((Set(cell_key(v,bi,j)
            for (bi,block) in enumerate(v.blocks)
            for j in 1:_block_ncells(block)) for v in label_views)...)
        @test label_union==original_set
        @test sum(total_cells,label_views)==2

        # MSH2 has no partition entity table. Gmsh 4.15.2 writes just the
        # owned tet, with its original entity and negative ghost recipients.
        # The numbers run through all files. Gmsh does the same if the mesh has
        # groups; without groups it starts with 1 again in each file.
        for binary in (false,true), ghosts in (false,true)
            flags=["-part","2","-part_split","-format","msh2"]
            binary && push!(flags,"-bin")
            ghosts && push!(flags,"-part_ghosts")
            stem=joinpath(directory,"legacy-$(binary)-$(ghosts)")
            Tessella.CLI.main([two_tets,flags...,"-o",stem*".msh"])
            for p in 1:2
                path=stem*"_$p.msh"
                v=E.read_mixed_msh(path)
                @test Tessella.validate(v).ok
                @test only(v.blocks).msh==4 && total_cells(v)==1
                @test only(only(v.elementary_entities))==1
                expected=ghosts ? [0,1,2,p,-(3-p)] : [0,1,1,p]
                open(path) do io
                    readuntil(io,"\$Elements\n")
                    @test readline(io)=="1"
                    if binary
                        @test [read(io,Int32) for _ in 1:3]==[4,1,length(expected)]
                        @test read(io,Int32)==p
                        @test [read(io,Int32) for _ in expected]==expected
                    else
                        fields=parse.(Int,split(readline(io)))
                        @test fields[1:3]==[p,4,length(expected)]
                        @test fields[4:end-4]==expected
                    end
                end
            end
        end
        # Decorating the node section must preserve the partitioned records
        # (including the sign of the receiving partition) byte for byte.
        for binary in (false,true)
            flags=["-part","2","-part_split","-format","msh2","-part_ghosts",
                   "-save_parametric","-save_topology"]
            binary && push!(flags,"-bin")
            stem=joinpath(directory,"decorated-$binary")
            Tessella.CLI.main([two_tets,flags...,"-o",stem*".msh"])
            for p in 1:2
                raw=read(joinpath(directory,"legacy-$(binary)-true_$p.msh"))
                decorated=read(stem*"_$p.msh")
                @test occursin("\$ParametricNodes\n",String(copy(decorated)))
                @test occursin("\$Entities\n",String(copy(decorated)))
                section=codeunits("\$Elements\n")
                @test raw[first(findfirst(section,raw)):end]==
                      decorated[first(findfirst(section,decorated)):end]
            end
        end

        # .geo input without -o derives the stem from the input file.
        # Generated interface cells must occur exactly once per member.
        square_geo=joinpath(directory,"square.geo");write(square_geo,SQUARE)
        Tessella.CLI.main([square_geo,"-2","-part","3","-part_split"])
        @test !isfile(joinpath(directory,"square.msh"))
        square_files=[joinpath(directory,"square_$p.msh") for p in 1:3]
        @test all(isfile,square_files)
        square_views=[E.read_mixed_msh(f) for f in square_files]
        @test all(v->Tessella.validate(v).ok,square_views)
        locations=Dict{Vector{UInt64},Vector{Int32}}()
        members=Dict{Vector{UInt64},Vector{Int32}}()
        for (p,v) in enumerate(square_views)
            @test v.partition_data.num_partitions==3
            @test any(b->_block_dim(b)==2,v.blocks)
            for (bi,block) in enumerate(v.blocks),j in 1:_block_ncells(block)
                key=cell_key(v,bi,j)
                owner=(_block_dim(block),Int(v.entity_data.block_entities[bi][j]))
                parts=v.partition_data.entities[owner].partitions
                @test get!(members,key,parts)==parts
                _block_dim(block)==2 && @test parts==Int32[p]
                push!(get!(Vector{Int32},locations,key),p)
            end
        end
        @test any(parts->length(parts)>1,values(members))
        @test locations==members

        # A ghost surface can have the tag of a point or curve. Every ghost
        # triangle belongs to another part.
        ghosted=joinpath(directory,"ghosted.msh")
        Tessella.CLI.main([square_geo,"-2","-part","3","-part_ghosts","-part_split","-o",ghosted])
        ghost_sets=[partition_sets(E.read_mixed_msh(joinpath(directory,"ghosted_$p.msh")),p)
                    for p in 1:3]
        for p in 1:3
            others=union((ghost_sets[q][1] for q in 1:3 if q!=p)...)
            @test !isempty(ghost_sets[p][2]) && ghost_sets[p][2] ⊆ others
        end

        # Every split file keeps the parent's physical projection.
        phys_geo=joinpath(directory,"phys.geo")
        write(phys_geo,SQUARE*"""
            Physical Curve("bd",21)={1,2,3,4};
            Physical Surface("plate",22)={1};
            """)
        Tessella.CLI.main([phys_geo,"-2","-part","3","-part_split"])
        phys_views=[E.read_mixed_msh(joinpath(directory,"phys_$p.msh"))
                    for p in 1:3]
        for v in phys_views
            @test v.physical_names[(1,21)]=="bd" &&
                  v.physical_names[(2,22)]=="plate"
            @test all(name->!startswith(name,"_part{"),
                      values(v.physical_names))
            @test v.entity_data.entities[(2,1)].physical_tags==Int32[22]
            for (bi,block) in enumerate(v.blocks)
                _block_dim(block)==2 || continue
                @test all(==(Int32(22)),block.tags)
            end
        end

        # `-part_split` without `-part` is inert: the normal single output.
        plain=joinpath(directory,"plain.msh")
        @test Tessella.CLI.main([two_tets,"-save","-part_split","-o",plain])==plain
        @test isfile(plain)
        @test !isfile(joinpath(directory,"plain_1.msh"))
        @test !isfile(joinpath(directory,"plain_2.msh"))
        @test Tessella.validate(E.read_mixed_msh(plain)).ok

        # Flag contract: split flags conflict with each other like the other
        # partition toggles; -part alone still writes the combined file.
        @test_throws ArgumentError Tessella.CLI.main(
            [two_tets,"-part","2","-part_split","-oneFilePerPart","-o",lab])
        @test_throws ArgumentError Tessella.CLI.main(
            [two_tets,"-part","2","-part_split_files","-part_split","-o",lab])
        combined=joinpath(directory,"combined.msh")
        Tessella.CLI.main([two_tets,"-part","2","-o",combined])
        @test isfile(combined)
        @test !isfile(joinpath(directory,"combined_1.msh"))

        # A single partition degenerates to the normal write (upstream keeps
        # the unsuffixed name when there is nothing to split).
        single=joinpath(directory,"single.msh")
        Tessella.CLI.main([two_tets,"-part","1","-part_ghosts","-part_split",
            "-o",single])
        @test isfile(single)
        @test !isfile(joinpath(directory,"single_1.msh"))
    end
end
end
