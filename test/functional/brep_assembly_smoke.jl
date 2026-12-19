module BRepAssemblySmokeChecks
using Test, Tessella
let mesh=import_iges(joinpath(@__DIR__,"..","fixtures","brep_two_blocks.iges");fill=false)
    @test mesh isa Tessella.MixedMesh
    @test validate(mesh).ok
    @test Set(keys(mesh.entity_data.entities))==Set([(2,1),(3,1),(2,2),(3,2)]) &&
          all(mesh.entity_data.entities[(3,owner)].boundaries==[owner] for owner in 1:2)
    classified=mesh.entity_data.node_entities
    first_nodes=Set(mesh.entity_data.external_node_tags[row] for row in eachindex(classified) if classified[row]==(2,1))
    second_nodes=Set(mesh.entity_data.external_node_tags[row] for row in eachindex(classified) if classified[row]==(2,2))
    @test allunique(mesh.entity_data.external_node_tags) && isempty(intersect(first_nodes,second_nodes)) &&
          length(first_nodes)==8 && length(second_nodes)==8 && all(owner->owner[1]==2,classified)
end
# Overlapping bounding boxes admit genuinely disjoint solids; actual contact
# still rejects. Full geometric-certificate coverage lives in
# test/geometry/brep_assembly_functional_test.jl.
let source=read(joinpath(@__DIR__,"..","fixtures","brep_disjoint_overlap.step"),String)
    mesh=import_step(joinpath(@__DIR__,"..","fixtures","brep_disjoint_overlap.step");fill=false)
    @test mesh isa Tessella.MixedMesh && validate(mesh).ok &&
          Set(keys(mesh.entity_data.entities))==Set([(2,1),(3,1),(2,2),(3,2)])
    mktempdir() do directory
        path=joinpath(directory,"coincident.step")
        write(path,replace(source,"FACETED_BREP('box',#140)"=>"FACETED_BREP('box',#40)"))
        @test_throws ArgumentError import_step(path;fill=false)
    end
end
# Conforming coincident facets weld into one shared Surface bound by both
# Regions; the interface cell emits once and rim nodes deduplicate.
let mesh=import_step(joinpath(@__DIR__,"..","fixtures","brep_contact_twin.step");fill=false)
    @test mesh isa Tessella.MixedMesh && validate(mesh).ok
    data=mesh.entity_data
    @test Set(keys(data.entities))==Set([(2,1),(3,1),(2,2),(3,2),(2,3)]) &&
          sort(data.entities[(3,1)].boundaries)==Int32[1,3] &&
          sort(data.entities[(3,2)].boundaries)==Int32[2,3] &&
          allunique(eachcol(mesh.coords))
    counts=Dict{Int32,Int}()
    for (bi,block) in enumerate(mesh.blocks)
        for owner in data.block_entities[bi]
            counts[owner]=get(counts,owner,0)+1
        end
    end
    @test counts==Dict(Int32(1)=>3,Int32(2)=>3,Int32(3)=>1)
end
# Coincident vertex-only contact is conforming: admitted unwelded — both
# solids keep their own coincident boundary node (OCC import semantics).
let mesh=import_step(joinpath(@__DIR__,"..","fixtures","brep_contact_vertex.step");fill=false)
    @test mesh isa Tessella.MixedMesh && validate(mesh).ok &&
          Set(keys(mesh.entity_data.entities))==Set([(2,1),(3,1),(2,2),(3,2)]) &&
          !allunique(eachcol(mesh.coords))
end
# A solid strictly enclosed by another is a nested Region: under fill the
# enclosed boundary welds into a shared Surface bound by both Regions and
# the joint fill tiles each region exactly.
let mesh=import_step(joinpath(@__DIR__,"..","fixtures","brep_nested.step");fill=true)
    @test mesh isa Tessella.MixedMesh && validate(mesh).ok
    data=mesh.entity_data
    @test Set(keys(data.entities))==Set([(2,1),(3,1),(2,2),(3,2),(2,3)]) &&
          sort(data.entities[(3,1)].boundaries)==Int32[1,3] &&
          sort(data.entities[(3,2)].boundaries)==Int32[2,3] &&
          allunique(eachcol(mesh.coords))
end
# Transversally crossing boundaries fragment into three Regions welded at
# two shared interface Surfaces — A only, B only and the intersection.
let mesh=import_step(joinpath(@__DIR__,"..","fixtures","brep_crossing_boxes.step");fill=false)
    @test mesh isa Tessella.MixedMesh && validate(mesh).ok
    data=mesh.entity_data
    @test Set(keys(data.entities))==Set([(2,t) for t in 1:5] ∪ [(3,t) for t in 1:3]) &&
          sort(data.entities[(3,3)].boundaries)==Int32[3,4,5] &&
          allunique(eachcol(mesh.coords))
end
# Coplanar partial-face overlap imprints: box B moved onto A's x=1 face
# welds the exact overlap patch into a shared Surface bound by both Regions.
let source=read(joinpath(@__DIR__,"..","fixtures","brep_two_boxes.step"),String)
    partial=foldl(replace,["(3.,0.,0.)"=>"(1.,0.5,0.)","(4.,0.,0.)"=>"(2.,0.5,0.)",
                "(4.,2.,0.)"=>"(2.,1.5,0.)","(3.,2.,0.)"=>"(1.,1.5,0.)",
                "(3.,0.,1.)"=>"(1.,0.5,1.)","(4.,0.,1.)"=>"(2.,0.5,1.)",
                "(4.,2.,1.)"=>"(2.,1.5,1.)","(3.,2.,1.)"=>"(1.,1.5,1.)"];init=source)
    mktempdir() do directory
        path=joinpath(directory,"imprint.step");write(path,partial)
        mesh=import_step(path;fill=false)
        @test mesh isa Tessella.MixedMesh && validate(mesh).ok
        data=mesh.entity_data
        @test Set(keys(data.entities))==Set([(2,1),(3,1),(2,2),(3,2),(2,3)]) &&
              data.entities[(2,3)].bbox==(1.0,0.5,0.0,1.0,1.0,1.0) &&
              allunique(eachcol(mesh.coords))
    end
end
# An off-plane T-junction imprints: a tet vertex inside the box's top face
# retessellates the facet around a Steiner vertex, keeping the solids
# unwelded with their own coincident nodes.
let source=read(joinpath(@__DIR__,"..","fixtures","brep_disjoint_overlap.step"),String)
    junction=foldl(replace,[
        "#1 = CARTESIAN_POINT('',(0.,0.,0.));"=>"#1 = CARTESIAN_POINT('',(0.9,0.9,1.9));",
        "#2 = CARTESIAN_POINT('',(1.,0.,0.));"=>"#2 = CARTESIAN_POINT('',(1.4,0.9,1.6));",
        "#3 = CARTESIAN_POINT('',(0.,1.,0.));"=>"#3 = CARTESIAN_POINT('',(0.9,1.4,1.5));",
        "#4 = CARTESIAN_POINT('',(0.,0.,1.));"=>"#4 = CARTESIAN_POINT('',(0.9,0.9,1.2));"];init=source)
    mktempdir() do directory
        path=joinpath(directory,"junction.step");write(path,junction)
        mesh=import_step(path;fill=false)
        @test mesh isa Tessella.MixedMesh && validate(mesh).ok &&
              Set(keys(mesh.entity_data.entities))==Set([(2,1),(3,1),(2,2),(3,2)]) &&
              !allunique(eachcol(mesh.coords))
    end
end
# A same-pair crossing mixed with a chord imprint decomposes into
# {tet}, {box} and {tet∩box} Regions — the fragment classifier resolves
# every collected contact class spatially.
let source=read(joinpath(@__DIR__,"..","fixtures","brep_disjoint_overlap.step"),String)
    mixed=foldl(replace,[
        "#1 = CARTESIAN_POINT('',(0.,0.,0.));"=>"#1 = CARTESIAN_POINT('',(0.7,0.8,1.9));",
        "#2 = CARTESIAN_POINT('',(1.,0.,0.));"=>"#2 = CARTESIAN_POINT('',(0.9,0.9,1.0));",
        "#3 = CARTESIAN_POINT('',(0.,1.,0.));"=>"#3 = CARTESIAN_POINT('',(0.7,0.8,1.2));",
        "#4 = CARTESIAN_POINT('',(0.,0.,1.));"=>"#4 = CARTESIAN_POINT('',(1.05,0.75,1.2));"];init=source)
    mktempdir() do directory
        path=joinpath(directory,"mixed.step");write(path,mixed)
        mesh=import_step(path;fill=false)
        @test mesh isa Tessella.MixedMesh && validate(mesh).ok &&
              Set(keys(mesh.entity_data.entities))==Set(
                  [(2,t) for t in 1:5] ∪ [(3,t) for t in 1:3])
    end
end

# A CSG tree or a swept solid in a file was dropped without a word beside a
# recognized solid (a sphere minus a block came back as the sphere, a box
# with an extruded disk as the box): explicit blockers, as for several
# solids. Four nested boxes failed to fill for 10 of their 24 record orders:
# the nesting reduction deleted pairs from the set it tested against.
let B=Tessella.BRep
    function imported(text)
        path=tempname()*".step"
        write(path,text)
        try
            return import_step(path;fill=false)
        finally
            rm(path;force=true)
        end
    end
    csg="""ISO-10303-21;
        HEADER;
        ENDSEC;
        DATA;
        #1=CARTESIAN_POINT('',(0.,0.,0.));
        #2=DIRECTION('',(0.,0.,1.));
        #3=DIRECTION('',(1.,0.,0.));
        #4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
        #5=SPHERE('',#4,1.5);
        #6=BLOCK('',#4,3.,3.,3.);
        #7=BOOLEAN_RESULT('',.DIFFERENCE.,#5,#6);
        #8=CSG_SOLID('',#7);
        ENDSEC;
        END-ISO-10303-21;
        """
    @test_throws ArgumentError imported(csg)
    @test imported(replace(csg,r"#6=.*\n#7=.*\n#8=.*\n"=>"")) isa Tessella.Mesh
    box=read(joinpath(@__DIR__,"..","fixtures","brep_occ_box.step"),String)
    extruded="""#9001=CARTESIAN_POINT('',(20.,0.,0.));
        #9002=DIRECTION('',(0.,0.,1.));
        #9003=DIRECTION('',(1.,0.,0.));
        #9004=AXIS2_PLACEMENT_3D('',#9001,#9002,#9003);
        #9005=AXIS2_PLACEMENT_2D('',#9006,#9007);
        #9006=CARTESIAN_POINT('',(0.,0.));
        #9007=DIRECTION('',(1.,0.));
        #9008=CIRCLE_PROFILE_DEF(.AREA.,'',#9005,1.);
        #9009=EXTRUDED_AREA_SOLID('',#9008,#9004,#9002,5.);
        ENDSEC;"""
    @test occursin("ENDSEC;",box)
    @test_throws ArgumentError imported(replace(box,r"ENDSEC;(\s*END-ISO)"=>
                                                SubstitutionString(extruded*"\\1")))
    boxes=Dict(h=>B.box_surface(-h,h,-h,h,-h,h) for h in 1:4)
    perms(v)=length(v)<=1 ? [v] :
        [vcat(v[i],p) for i in eachindex(v) for p in perms(vcat(v[1:i-1],v[i+1:end]))]
    @test all(perms([1,2,3,4])) do order
        records=[(name="box$(h)",surface=boxes[h]) for h in order]
        B._brep_assembly(records,true,"test") isa Tessella.MixedMesh
    end
end
end
