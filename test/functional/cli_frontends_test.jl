module CLIFrontendsFunctionalChecks
using Test, Tessella
const A=Tessella.API
const E=Tessella.Elements
const LINE="Point(1)={0,0,0,0.25};Point(2)={1,0,0,0.25};Line(1)={1,2};"
const SQUARE="""
Point(1)={0,0,0,0.4};Point(2)={1,0,0,0.4};
Point(3)={1,1,0,0.4};Point(4)={0,1,0,0.4};
Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};
"""
dim_cells(m,d)=sum(size(b.nodes,2) for b in m.blocks if E.msh_dimension(Int(b.msh))==d;init=0)
total_cells(m)=sum(size(b.nodes,2) for b in m.blocks)

@testset "CLI session actions and conversion" begin
    mktempdir() do directory
        line_geo=joinpath(directory,"line.geo");write(line_geo,LINE)
        line_msh=joinpath(directory,"line.msh")
        Tessella.CLI.main([line_geo,"-1","-o",line_msh])
        baseline=E.read_mixed_msh(line_msh)

        # -refine on a loaded .msh routes through API.mesh.refine.
        refined=joinpath(directory,"refined.msh")
        @test Tessella.CLI.main([line_msh,"-refine","-o",refined])==refined
        product=E.read_mixed_msh(refined)
        @test Tessella.validate(product).ok
        @test dim_cells(product,1)==2*dim_cells(baseline,1)

        # .msh output of a session refinement requires -o (no in-place write).
        @test_throws ArgumentError Tessella.CLI.main([line_msh,"-refine"])
        @test_throws ArgumentError Tessella.CLI.main([line_msh,"-refine","-o",line_msh])

        # -save rewrites the loaded mesh through API.write.
        saved=joinpath(directory,"saved.msh")
        @test Tessella.CLI.main([line_msh,"-save","-o",saved])==saved
        @test Tessella.validate(E.read_mixed_msh(saved)).ok

        # -part assigns partition labels like API.mesh.partition (label mode
        # is session state and serializes no partition entities); the request
        # is real — `API.model.get_number_of_partitions()` reports it.
        square_geo=joinpath(directory,"square.geo");write(square_geo,SQUARE)
        partitioned=joinpath(directory,"partitioned.msh")
        @test Tessella.CLI.main([square_geo,"-2","-part","2","-o",partitioned])==
              partitioned
        product=E.read_mixed_msh(partitioned)
        @test Tessella.validate(product).ok

        # -part on a loaded .msh partitions without meshing.
        unpartitioned=joinpath(directory,"unpartitioned.msh")
        Tessella.CLI.main([square_geo,"-2","-o",unpartitioned])
        repartitioned=joinpath(directory,"repartitioned.msh")
        Tessella.CLI.main([unpartitioned,"-part","3","-o",repartitioned])
        @test Tessella.validate(E.read_mixed_msh(repartitioned)).ok

        # Partition topology on a loaded .msh, as `gmsh box.msh -part 2
        # -part_topo -save` does in Gmsh 4.15.2.
        box_geo=joinpath(directory,"box.geo")
        write(box_geo,"""lc=0.5;
Point(1)={0,0,0,lc};Point(2)={1,0,0,lc};Point(3)={1,1,0,lc};Point(4)={0,1,0,lc};
Point(5)={0,0,1,lc};Point(6)={1,0,1,lc};Point(7)={1,1,1,lc};Point(8)={0,1,1,lc};
Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
Line(5)={5,6};Line(6)={6,7};Line(7)={7,8};Line(8)={8,5};
Line(9)={1,5};Line(10)={2,6};Line(11)={3,7};Line(12)={4,8};
Curve Loop(1)={1,2,3,4};Curve Loop(2)={5,6,7,8};
Curve Loop(3)={1,10,-5,-9};Curve Loop(4)={2,11,-6,-10};
Curve Loop(5)={3,12,-7,-11};Curve Loop(6)={4,9,-8,-12};
Plane Surface(1)={1};Plane Surface(2)={2};Plane Surface(3)={3};
Plane Surface(4)={4};Plane Surface(5)={5};Plane Surface(6)={6};
Surface Loop(1)={1,2,3,4,5,6};Volume(1)={1};""")
        box_msh=joinpath(directory,"box.msh")
        Tessella.CLI.main([box_geo,"-3","-o",box_msh])
        @test Tessella.CLI.main(
            [box_msh,"-part","2","-part_topo","-o",partitioned])==partitioned
        @test occursin("\$PartitionedEntities
2
",read(partitioned,String))
        # Native (non-BRep-import) volume meshes carry complete entity
        # transport, so the partition-topology plan now publishes real
        # $PartitionedEntities children (gmsh 4.15.2 adds no `_part{...}`
        # physical groups) — the canonical upstream `-part_topo` use case.
        @test Tessella.CLI.main(
            [box_geo,"-3","-part","2","-part_topo","-o",partitioned])==
            partitioned
        partitioned_text=read(partitioned,String)
        @test occursin("\$PartitionedEntities",partitioned_text)
        @test !occursin("_part{",partitioned_text)

        # -merge combines sources before meshing.
        line2_geo=joinpath(directory,"line2.geo")
        write(line2_geo,
            "Point(11)={0,0,0,0.25};Point(12)={0,1,0,0.25};Line(11)={11,12};")
        merged=joinpath(directory,"merged.msh")
        @test Tessella.CLI.main([line_geo,"-merge",line2_geo,"-1","-o",merged])==
              merged
        merged_mesh=E.read_mixed_msh(merged)
        @test Tessella.validate(merged_mesh).ok
        @test dim_cells(merged_mesh,1)==2*dim_cells(baseline,1)

        # -new restarts the model list; -open replaces the current model.
        restarted=joinpath(directory,"restarted.msh")
        Tessella.CLI.main([line_geo,"-new",line2_geo,"-1","-o",restarted])
        @test dim_cells(E.read_mixed_msh(restarted),1)==dim_cells(baseline,1)
        @test Tessella.CLI.main([line_geo,line2_geo])==line_geo             # merged too
        # A trailing marker with no following file is a no-op.
        @test Tessella.CLI.main([line_geo,"-merge"])==line_geo

        # A bare .msh input parses through the session open (no output).
        @test Tessella.CLI.main([line_msh])==line_msh
        # -convert rewrites inputs into binary `_new` files.
        new_path=Tessella.CLI.main(["-convert",line_msh])
        @test new_path==line_msh*"_new" && isfile(new_path)
        product=E.read_mixed_msh(new_path)
        @test Tessella.validate(product).ok
        @test dim_cells(product,1)==dim_cells(baseline,1)

        pos_path=joinpath(directory,"view.pos")
        write(pos_path,"""View "v" {
SP(0,0,0){1};
SP(1,0,0){2};
};
""")
        pos_new=Tessella.CLI.main(["-convert",pos_path])
        @test pos_new==pos_path*"_new" && isfile(pos_new)
        # `-convert` serializes views in the binary `.pos` layout
        # (`$PostFormat /* Gmsh 1.3, binary */`, PView::write binary=1) —
        # verified against Gmsh 4.15.2's own `view.pos_new`; `read_pos`
        # only consumes the parsed `View{}` text format.
        @test startswith(read(pos_new,String),"\$PostFormat /* Gmsh 1.3, binary */") &&
              occursin("\$View",read(pos_new,String))

        # `.geo -convert` is `OpenProject` + `CreateOutputFile`: a
        # geometry-only script produces no `_new` at all (verified against
        # Gmsh 4.15.2 — there is no unrolled-script artifact), while a
        # script whose `Mesh` directives yield a product writes binary
        # MSH 4.1.
        geo_new=Tessella.CLI.main(["-convert",line_geo])
        @test geo_new==line_geo*"_new" && !isfile(geo_new)
        meshing_geo=joinpath(directory,"meshing.geo")
        write(meshing_geo,LINE*"\nMesh 1;")
        meshing_new=Tessella.CLI.main(["-convert",meshing_geo])
        @test meshing_new==meshing_geo*"_new" && isfile(meshing_new)
        @test startswith(read(meshing_new,String),"\$MeshFormat\n4.1 1 8")
        # Bare `-convert` converts nothing and exits successfully upstream.
        @test Tessella.CLI.main(["-convert"])==""
        @test_throws ArgumentError Tessella.CLI.main(
            ["-convert",joinpath(directory,"missing.msh")])

        # Option persistence: sizing/order flags are session options on the
        # session path and forced numeric options on the standalone path.
        sized=joinpath(directory,"sized.msh")
        Tessella.CLI.main([line_msh,"-refine","-save_all","-o",sized])
        @test Tessella.validate(E.read_mixed_msh(sized)).ok

        # -setnumber / -string inject parser input before the .geo source.
        injected_geo=joinpath(directory,"injected.geo")
        write(injected_geo,"Point(1)={0,0,0,0.25};Point(2)={x,0,0,0.25};Line(1)={1,2};")
        injected_out=joinpath(directory,"injected.msh")
        Tessella.CLI.main([injected_geo,"-setnumber","x","2","-1","-o",injected_out])
        injected_mesh=E.read_mixed_msh(injected_out)
        @test maximum(injected_mesh.coords[1,:])==2.0
        @test_throws ArgumentError Tessella.CLI.main(
            [injected_geo,"-setnumber","x","bad","-1"])

        option_geo=joinpath(directory,"opts.geo")
        write(option_geo,"Mesh.MeshSizeMin = 0.5;\n")
        option_out=joinpath(directory,"opts.msh")
        Tessella.CLI.main([injected_geo,"-setnumber","x","1","-option",option_geo,
                           "-1","-o",option_out])
        option_mesh=E.read_mixed_msh(option_out)
        @test Tessella.validate(option_mesh).ok

        string_out=joinpath(directory,"string.txt")
        Tessella.CLI.main([injected_geo,"-setnumber","x","7",
            "-string","Printf(\"%.17g\", x) > \"$(replace(string_out,'\\'=>'/'))\";"])
        @test parse(Float64,read(string_out,String))==7.0

        # A name with a slash is that of an ONELAB parameter.
        onelab_geo=joinpath(directory,"onelab.geo")
        write(onelab_geo,"DefineConstant[ x = {1, Name \"Parameters/1Length\"} s = {\"a\", Name \"Parameters/Text\"} ];"*
            "Point(1)={0,0,0,0.25};Point(2)={x+(StrCmp(s,\"b\") ? 0 : 1),0,0,0.25};Line(1)={1,2};")
        for (flags,length) in ((String[],1),(["-setnumber","Parameters/1Length","2"],2),
                (["-setnumber","/Parameters/1Length","2","-setstring","Parameters/Text","b"],3)),
                extra in (String[],["-part","2"])
            onelab_out=joinpath(directory,"onelab.msh")
            Tessella.CLI.main([onelab_geo,flags...,"-1",extra...,"-o",onelab_out])
            @test maximum(E.read_mixed_msh(onelab_out).coords[1,:])==length
        end

        list_geo=joinpath(directory,"list.geo")
        write(list_geo,"Point(1)={0,0,0,0.25};Point(2)={xs(1),0,0,0.25};Line(1)={1,2};")
        list_out=joinpath(directory,"list.msh")
        Tessella.CLI.main([list_geo,"-setlist","xs","2","0.5","1.5","-1","-o",list_out])
        @test maximum(E.read_mixed_msh(list_out).coords[1,:])==1.5

        # New numeric/algorithm flags have real mesh-time consumers.
        algo_out=joinpath(directory,"algo.msh")
        Tessella.CLI.main([square_geo,"-2","-algo","del2d","-o",algo_out])
        @test Tessella.validate(E.read_mixed_msh(algo_out)).ok
        Tessella.CLI.main([square_geo,"-2","-algo","front2d","-o",algo_out])
        Tessella.CLI.main([line_geo,"-1","-epslc1d","0.01","-edgelmin","0.001",
            "-clcurv","8","-clextend","1","-smooth","2","-tol","1e-6",
            "-optimize","-optimize_netgen","-optimize_threshold","0.5",
            "-degree","2","-v","3","-nt","1","-nopopup","-o",algo_out])
        @test Tessella.validate(E.read_mixed_msh(algo_out)).ok
        # The anisotropic and the quad-aligned surface algorithms (7 and 8).
        for name in ("bamg","delquad")
            named_out=joinpath(directory,name*".msh")
            Tessella.CLI.main([square_geo,"-2","-algo",name,"-o",named_out])
            @test Tessella.validate(E.read_mixed_msh(named_out)).ok
        end
        @test_throws ArgumentError Tessella.CLI.main([square_geo,"-2","-algo","nosuch"])

        # -bin/-vmsh/-f route through the writer.
        bin_out=joinpath(directory,"bin.msh")
        Tessella.CLI.main([line_geo,"-1","-bin","-o",bin_out])
        @test startswith(read(bin_out,String),"\$MeshFormat\n4.1 1 8")
        v2_out=joinpath(directory,"v2.msh")
        Tessella.CLI.main([line_geo,"-1","-vmsh","2.2","-o",v2_out])
        @test occursin("\$MeshFormat\n2.2",read(v2_out,String))
        f_out=joinpath(directory,"f.msh")
        Tessella.CLI.main([line_geo,"-1","-f","msh2","-o",f_out])
        @test occursin("\$MeshFormat\n2.2",read(f_out,String))

        # The version of the file: from the name of the output, a flag or the script,
        # which overrides the flag. Gmsh 4.15.2 writes the same versions.
        header(path)=(lines=readlines(path);lines[1]=="\$NOD" ? "1" : lines[2])
        script(name,text)=(path=joinpath(directory,name);write(path,LINE*text);path)
        old_geo,text_geo=script("old.geo","Mesh.MshFileVersion=2.2;"),script("text.geo","Mesh.Binary=0;")
        bits_geo=script("bits.geo","Mesh.Binary=1;Mesh.MshFileVersion=2;")
        for (input,flags,name,expected) in (
                (line_geo,[],"o.msh1","1"),(line_geo,[],"o.msh2","2.2 0 8"),(line_geo,[],"o.msh3","3 0 8"),
                (line_geo,[],"o.msh40","4 0 8"),(line_geo,[],"o.msh41","4.1 0 8"),
                (line_geo,["-vmsh","1"],"o.msh","1"),(line_geo,["-vmsh","2"],"o.msh","2.2 0 8"),
                (line_geo,["-vmsh","3"],"o.msh","3 0 8"),(line_geo,["-vmsh","4"],"o.msh","4 0 8"),
                (old_geo,[],"o.msh","2.2 0 8"),(old_geo,["-format","msh4"],"o.msh","2.2 0 8"),
                (old_geo,[],"o.msh4","4.1 0 8"),(bits_geo,[],"o.msh","2.2 1 8"),(text_geo,["-bin"],"o.msh","4.1 0 8"),
                (line_geo,["-setnumber","Mesh.MshFileVersion","2.2"],"o.msh","2.2 0 8"),
                (line_geo,["-string","Mesh.MshFileVersion=3;"],"o.msh","3 0 8")),
                session in ([],["-part","2"])
            session==["-part","2"] && startswith(expected,"3") && continue      # parts need MSH 4
            path=joinpath(directory,name)
            Tessella.CLI.main(String[input,"-1",flags...,session...,"-o",path]); @test header(path)==expected
        end
        @test_throws "-vmsh needs" Tessella.CLI.main([line_geo,"-1","-vmsh","5","-o",v2_out])
        # Further files are merged into the first.
        more_geo=joinpath(directory,"more.geo");write(more_geo,"Point(11)={0,1,0,1};Point(12)={3,1,0,1};Line(9)={11,12};")
        Tessella.CLI.main([line_geo,more_geo,"-1","-o",f_out])
        @test maximum(E.read_mixed_msh(f_out).coords[1,:])==3

        # Informational flags.
        @test occursin("tessella",Tessella.CLI.main(["-info"]))
        @test occursin("Mesh.MeshSizeMin",Tessella.CLI.main(["-help_options"]))
        pid_out=redirect_stdout(Base.devnull) do
            Tessella.CLI.main([line_geo,"-pid"])
        end
        @test pid_out==line_geo

        # -reclassify/-reparam route to API.mesh.classify_surfaces/create_geometry.
        # Gmsh 4.15.2 (`gmsh surface.msh -reclassify 40 -o classified.msh`)
        # writes one point, one closed curve (its end vertex negated) and one
        # surface boxed by its elements, 20 nodes and 39 elements tagged 17-202.
        surface_msh=joinpath(directory,"surface.msh")
        Tessella.CLI.main([square_geo,"-2","-o",surface_msh])
        classified=joinpath(directory,"classified.msh")
        reparamed=joinpath(directory,"reparamed.msh")
        @test Tessella.CLI.main([surface_msh,"-reclassify","40","-o",classified])==classified
        text=read(classified,String)
        @test occursin("\$Entities
1 1 1 0
5 0 0 0 0
7 0 0 0 1 1 0 0 2 5 -5
2 0 0 0 1 1 0 0 1 7
",text)
        @test occursin("\$Elements
3 39 17 202
",text)
        product=E.read_mixed_msh(classified)
        @test size(product.coords,2)==20
        # -reparam (forReparametrization) keeps its earlier cut: one entity of
        # each dimension, as Gmsh writes for this square.
        @test Tessella.CLI.main([surface_msh,"-reparam","40","-o",reparamed])==reparamed
        @test occursin("\$Entities
1 1 1 0
",read(reparamed,String))

        # Loud rejections: batch conflicts, unsupported and obsolete flags.
        @test_throws ArgumentError Tessella.CLI.main([square_geo,"-2","-refine"])
        @test_throws ArgumentError Tessella.CLI.main([line_msh,"-refine","-save","-o",classified])
        for flag in ("-rand","-ho_min",
                     "-camera","-newreg","-part_weight",
                     "-aniso_max","-numsubedges","-nodb",
                     "-post_pro","-min","-listnumber","-view","-clear")
            @test_throws ArgumentError Tessella.CLI.main([line_geo,"-1",flag])
        end
        # `-0`/`-barycentric_refine` conflict with `-1` as batch actions;
        # `-optimize_ho`/`-save_parametric` are implemented session flags.
        @test_throws ArgumentError Tessella.CLI.main([line_geo,"-1","-0"])
        @test_throws ArgumentError Tessella.CLI.main([line_geo,"-1","-barycentric_refine"])
        @test_throws ArgumentError Tessella.CLI.main([line_geo,"-1","-part"])
        @test_throws ArgumentError Tessella.CLI.main([line_geo,"-1","-part","0"])
        @test_throws ArgumentError Tessella.CLI.main([line_geo,"-1","-part_topo","-part_no_topo"])
        @test_throws ArgumentError Tessella.CLI.main([line_geo,"-1","-setstring","x"])
        @test_throws ArgumentError Tessella.CLI.main([line_geo,"-1","-setlist","xs","3","1","2"])
        @test_throws ArgumentError Tessella.CLI.main([line_geo,"-1","-option","missing.geo"])
        @test_throws ArgumentError Tessella.CLI.main([line_geo,"-1","-"])
        @test_throws ArgumentError Tessella.CLI.main([line_msh,"-setstring","s","v"])
    end
end

@testset "CLI log/cpu/statreport/switch-tags flags" begin
    mktempdir() do directory
        square_geo=joinpath(directory,"square.geo")
        write(square_geo,SQUARE*"Printf(\"cli-log-probe\");\n")
        square_msh=joinpath(directory,"square.msh")
        log_path=joinpath(directory,"run.log")
        rep_path=joinpath(directory,"stats.txt")

        # -log mirrors the Msg channels (Direct rows carry no prefix); -cpu
        # appends the upstream resource suffix to Info/Error rows — the
        # statreport tau index is the one Info this pipeline emits.
        @test Tessella.CLI.main([square_geo,"-2","-o",square_msh,
            "-log",log_path,"-cpu","-statreport",rep_path])==square_msh
        log_text=read(log_path,String)
        @test occursin("cli-log-probe",log_text)
        @test occursin(
            r"Info    : Efficiency index for surface mesh tau=0\s*\(From start: Wall [0-9.e+-]+s, CPU [0-9.e+-]+s, Mem [0-9.e+-]+Mb\)",
            log_text)

        # -statreport truncates with the header + one row; -append adds rows.
        rows=split(chomp(read(rep_path,String)),r"\r?\n")
        @test length(rows)==2 && startswith(rows[1],"2D stats\tname")
        nums=[strip(f) for f in split(rows[2],'\t') if !isempty(strip(f))]
        @test nums[1]=="square" && parse(Int,nums[2])==1 &&
              parse(Int,nums[3])==0 && parse(Int,nums[4])>0
        Tessella.CLI.main([square_geo,"-2","-o",square_msh,
                           "-append_statreport",rep_path])
        @test length(split(chomp(read(rep_path,String)),r"\r?\n"))==3
        # A pure .msh session run reports only non-discrete faces.
        session_rep=joinpath(directory,"session.txt")
        Tessella.CLI.main([square_msh,"-2","-o",
            joinpath(directory,"session.msh"),"-statreport",session_rep])
        session_rows=split(chomp(read(session_rep,String)),r"\r?\n")
        @test length(session_rows)==2

        # -preserve_numbering_msh2 emits the stored element numbering on MSH
        # 2.2 output; the same run without it renumbers sequentially.
        sparse_in=joinpath(directory,"sparse.msh")
        write(sparse_in,"""\$MeshFormat
2.2 0 8
\$EndMeshFormat
\$Nodes
4
1 0 0 0
2 1 0 0
3 0 1 0
4 1 1 0
\$EndNodes
\$Elements
2
5 2 2 9 3 1 2 3
17 2 2 9 3 2 4 3
\$EndElements
""")
        function elem_tags(path)
            lines=split(read(path,String),'\n')
            i=findfirst(==("\$Elements"),chomp.(lines))
            n=parse(Int,strip(lines[i+1]))
            return sort!([parse(Int,split(lines[i+1+j])[1]) for j in 1:n])
        end
        out_seq=joinpath(directory,"seq.msh2")
        out_pres=joinpath(directory,"pres.msh2")
        Tessella.CLI.main([sparse_in,"-save","-o",out_seq])
        Tessella.CLI.main([sparse_in,"-save","-o",out_pres,
                           "-preserve_numbering_msh2"])
        @test elem_tags(out_seq)==[1,2]
        @test elem_tags(out_pres)==[5,17]

        # -switch_tags swaps the MSH 2.2 physical/elementary fields on input:
        # the imported cell's owner entity follows the swapped elementary tag.
        function imported_owners(path,switch)
            A.initialize()
            A.option("Mesh.SwitchElementTags",switch ? 2.9 : 0.0)
            @test A.option("Mesh.SwitchElementTags")==Float64(switch)
            A.option("Mesh.PreserveNumberingMsh2",2.9)
            @test A.option("Mesh.PreserveNumberingMsh2")==2.0
            A.open(path)
            mesh=lock(A.STATE_LOCK) do
                A.LAST_MESH[]
            end
            A.finalize()
            return sort!(reduce(vcat,copy.(mesh.entity_data.block_entities)))
        end
        @test imported_owners(sparse_in,false)==Int32[3,3]
        @test imported_owners(sparse_in,true)==Int32[9,9]

        # `-4` is implemented (AdaptMesh) and composes with a dimension flag
        # upstream — `-2 -4` is accepted by Gmsh 4.15.2, not rejected as a
        # conflicting batch action. On this tet-free model the adaptive pass
        # simply has no region to adapt, like upstream's zero-region run.
        adapt_out=joinpath(directory,"adapted.msh")
        @test Tessella.CLI.main([square_geo,"-2","-4","-o",adapt_out])==adapt_out
        @test Tessella.validate(E.read_mixed_msh(adapt_out)).ok

        # `-part_weight` is implemented — it stores Mesh.Partition*Weight for
        # the partition solver — but a bare flag without family/weight pairs
        # keeps a loud usage rejection.
        @test_throws ArgumentError Tessella.CLI.main(
            [square_geo,"-2","-part_weight"])
        weighted=joinpath(directory,"weighted.msh")
        @test Tessella.CLI.main([square_geo,"-2","-part","2",
            "-part_weight","tri","2","-o",weighted])==weighted
        @test Tessella.validate(E.read_mixed_msh(weighted)).ok

        # Flags that stay rejected keep an informative upstream-accurate
        # message naming the absent producer. `-match` is implemented
        # (Geometry.MatchGeomAndMesh → GeomMeshMatcher::match).
        for (flag,fragment) in (("-watch","GUI"),
                                ("-debugSurface","debugSurface.brep"))
            err=try
                Tessella.CLI.main([square_geo,"-2","-o",square_msh,flag])
                nothing
            catch failure
                failure
            end
            @test err isa ArgumentError
            err isa ArgumentError &&
                @test occursin(fragment,sprint(showerror,err))
        end

        # `-match` grafts an opened .msh onto the current model's entities
        # (GeomMeshMatcher::match) — the merged square mesh re-keys to the
        # native square entities and saves through the session.
        matched_out=joinpath(directory,"matched.msh")
        @test Tessella.CLI.main([square_geo,"-merge",square_msh,"-match",
            "-save","-o",matched_out])==matched_out
        matched=E.read_mixed_msh(matched_out)
        @test Tessella.validate(matched).ok
        owners=sort!(collect(keys(matched.entity_data.entities)))
        @test (1,1) in owners && (2,1) in owners
        @test dim_cells(matched,1)>0 && dim_cells(matched,2)>0
    end
end
end
