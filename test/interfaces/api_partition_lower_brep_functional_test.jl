module PartitionLowerBRepFunctionalChecks
using Test, LinearAlgebra, Tessella
const A=Tessella.API
# Exercise the incidence-checked producer even on first-order meshes
# that also support the Gmsh-compatible partition construction.
partition_brep(n,tags,parts)=A.mesh.partition(n,tags,parts;strict_brep=true)
const E=Tessella.Elements
const CORNERS=[0. 1. 0. 0. 0.;0. 0. 1. 0. 0.;0. 0. 0. 1. -1.]
const EXTERIOR=UInt64[11 12 13 11 13 12;12 13 11 13 12 11;14 14 14 15 15 15]
const TETS=UInt64[11 11;12 13;13 12;14 15]
const FACES=((1,3,2),(1,2,4),(2,3,4),(3,1,4))
# Curve tag, actual Line2 cells (stored directions), declared begin and end Points.
const CURVES=[(41,[(11,12)],[1,2]),(42,[(12,13)],[2,3]),(43,[(13,11)],[3,1]),
    (44,[(11,14)],[1,4]),(45,[(12,14)],[2,4]),(46,[(13,14)],[3,4]),
    (47,[(11,15)],[1,5]),(48,[(12,15)],[2,5]),(49,[(13,15)],[3,5])]
# Surface tag, EXTERIOR column, declared signed Curve boundary.
const SURFACES=[(31,1,[41,45,-44]),(32,2,[42,46,-45]),(33,3,[43,44,-46]),
    (34,4,[-43,49,-47]),(35,5,[-42,48,-49]),(36,6,[-41,47,-48])]

function fixture!(;surfaces=SURFACES,curves=CURVES,points=1:5,point_cells=collect(points),
                  region_bounds=[31,32,33,34,35,36],physical=true)
    A.finalize();A.initialize();A.model.add("lower BRep")
    A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
    for tag in points
        A.model.add_discrete_entity(0,tag)
    end
    for (tag,_,bounds) in curves
        A.model.add_discrete_entity(1,tag,bounds)
    end
    for (tag,column,bounds) in surfaces
        A.model.add_discrete_entity(2,tag,bounds)
    end
    A.model.add_discrete_entity(3,11,region_bounds)
    if physical
        A.model.add_physical_group(1,[41,44];tag=210,name="weld")
        A.model.add_physical_group(0,[1];tag=110,name="ports")
    end
    for tag in unique(point_cells)
        A.mesh.add_nodes(0,tag,[10+tag],CORNERS[:,tag])
    end
    for (tag,column,_) in surfaces
        A.mesh.add_elements_by_type(tag,2,[630+column],EXTERIOR[:,column])
    end
    uid=701
    for (tag,cells,_) in curves
        for (a,b) in cells
            A.mesh.add_elements_by_type(tag,1,[uid],[a,b]);uid+=1
        end
    end
    for (position,tag) in enumerate(point_cells)
        A.mesh.add_elements_by_type(tag,15,[800+position],[10+tag])
    end
    A.mesh.add_elements_by_type(11,4,[501,502],vec(TETS))
    A.mesh.generate(3)
    A.option("Mesh.PartitionCreateTopology",1)
    return uid-1
end
# Tri3 parts follow their carrier Tet4; Line2/Point15 parts are ignored.
partition!(last_line=709,last_point=805)=partition_brep(2,
    [631:636...,701:last_line...,801:last_point...,501,502],
    vcat(Int32[1,1,1,2,2,2],fill(Int32(1),last_line-700),
         fill(Int32(1),last_point-800),Int32[1,2]))
snapshot()=(A.model.get_entities(),A.mesh.get_nodes(),A.mesh.get_elements(),
    A.mesh.get_max_node_tag(),A.mesh.get_max_element_tag(),
    A.model.get_number_of_partitions())
function child(dim,parent)
    matches=[tag for (_,tag) in A.model.get_entities(dim)
        if A.model.get_parent(dim,tag)==(dim,parent)]
    return only(matches)
end
function family(dim,owner,kind)
    types,ids,nodes=A.mesh.get_elements(dim,owner);index=findfirst(==(kind),types)
    index===nothing && return UInt64[],zeros(UInt64,E.msh_num_nodes(kind),0)
    return ids[index],reshape(nodes[index],E.msh_num_nodes(kind),length(ids[index]))
end
support(nodes)=Tuple(sort(collect(nodes)))
cycle_equal(a,b)=any(Tuple(a)==ntuple(i->b[mod1(i+shift,3)],3) for shift in 0:2)
function closed_region(tag)
    _,tets=family(3,tag,4)
    hits=Dict{Tuple,Vector{Tuple}}()
    for cell in eachcol(tets),face in FACES
        uids=ntuple(i->cell[face[i]],3);push!(get!(()->Tuple[],hits,support(uids)),uids)
    end
    exterior=Dict(key=>only(faces) for (key,faces) in hits if length(faces)==1)
    actual=Dict{Tuple,Tuple}()
    for (_,signed) in A.model.get_boundary([(3,tag)],false,true,false)
        _,tris=family(2,abs(signed),2)
        for cell in eachcol(tris)
            uids=signed>0 ? Tuple(cell) : (cell[1],cell[3],cell[2]);key=support(uids)
            haskey(actual,key) && return false
            actual[key]=uids
        end
    end
    keys(actual)==keys(exterior) && all(cycle_equal(actual[key],exterior[key]) for key in keys(actual))
end
function records(mesh)
    data=mesh.entity_data
    Dict(uid=>(Int(block.msh),Int(owner),Tuple(data.external_node_tags[block.nodes[:,column]]))
        for (block,ids,owners) in zip(mesh.blocks,data.external_element_tags,data.block_entities)
        for (column,(uid,owner)) in enumerate(zip(ids,owners)))
end
partition_records(mesh)=Dict(key=>(entity.parent,entity.partitions,entity.boundaries,entity.physical_tags)
    for (key,entity) in mesh.partition_data.entities)
function ghost_records(mesh)
    ids=reduce(vcat,mesh.entity_data.external_element_tags;init=UInt64[])
    [(ids[row.element],row.partition,row.ghost_partitions) for row in mesh.partition_data.ghost_elements]
end

@testset "lower BRep partition retains declared Curve and Point topology" begin
    try
        fixture!();original=A.mesh.get_elements()
        A.option("Mesh.PartitionCreateTopology",1);A.option("Mesh.PartitionCreateGhostCells",1)
        partition!()
        @test A.model.get_number_of_partitions()==2
        point_children=Dict(p=>child(0,p) for p in 1:5)
        curve_children=Dict(c=>child(1,c) for (c,_,_) in CURVES)
        surface_children=Dict(s=>child(2,s) for (s,_,_) in SURFACES)
        interface=only(tag for (_,tag) in A.model.get_entities(2)
            if A.model.get_parent(2,tag)==(3,11))
        region1=only(tag for (_,tag) in A.model.get_entities(3)
            if A.model.get_parent(3,tag)==(3,11) && A.model.get_partitions(3,tag)==[1])
        region2=only(tag for (_,tag) in A.model.get_entities(3)
            if A.model.get_parent(3,tag)==(3,11) && A.model.get_partitions(3,tag)==[2])
        @test A.model.get_partitions(0,point_children[1])==[1,2]
        @test A.model.get_partitions(0,point_children[2])==[1,2]
        @test A.model.get_partitions(0,point_children[3])==[1,2]
        @test A.model.get_partitions(0,point_children[4])==[1]
        @test A.model.get_partitions(0,point_children[5])==[2]
        for (curve,parts) in [(41,[1,2]),(42,[1,2]),(43,[1,2]),
                            (44,[1]),(45,[1]),(46,[1]),(47,[2]),(48,[2]),(49,[2])]
            @test A.model.get_partitions(1,curve_children[curve])==parts
        end
        @test Set(A.model.get_boundary([(1,curve_children[41])],false,true,false))==
            Set([(0,point_children[1]),(0,point_children[2])])
        @test Set(A.model.get_boundary([(1,curve_children[46])],false,true,false))==
            Set([(0,point_children[3]),(0,point_children[4])])
        @test Set(A.model.get_boundary([(2,surface_children[31])],false,true,false))==
            Set([(1,curve_children[41]),(1,curve_children[45]),(1,-curve_children[44])])
        @test Set(A.model.get_boundary([(2,surface_children[34])],false,true,false))==
            Set([(1,-curve_children[43]),(1,curve_children[49]),(1,-curve_children[47])])
        @test Set(abs.(last.(A.model.get_boundary([(2,interface)],false,true,false))))==
            Set([curve_children[41],curve_children[42],curve_children[43]])
        @test Set(A.model.get_boundary([(3,region1)],false,true,false))==
            Set([(2,surface_children[31]),(2,surface_children[32]),
                 (2,surface_children[33]),(2,interface)])
        @test Set(A.model.get_boundary([(3,region2)],false,true,false))==
            Set([(2,surface_children[34]),(2,surface_children[35]),
                 (2,surface_children[36]),(2,-interface)])
        @test closed_region(region1) && closed_region(region2)
        @test length(A.model.get_entities(0))==10 && length(A.model.get_entities(1))==18
        for (index,(curve,cells,_)) in enumerate(CURVES)
            ids,nodes=family(1,curve_children[curve],1)
            @test ids==UInt64[700+index] && Tuple(vec(nodes))==only(cells)
        end
        for point in 1:5
            ids,nodes=family(0,point_children[point],15)
            @test ids==UInt64[800+point] && vec(nodes)==UInt64[10+point]
            @test first(A.mesh.get_nodes(0,point_children[point]))==UInt64[10+point]
        end
        @test only(family(2,interface,2)[1])==UInt64(806)
        @test Set(A.model.get_entities_for_physical_group(1,210))==
            Set([41,44,curve_children[41],curve_children[44]])
        @test Set(A.model.get_entities_for_physical_group(0,110))==Set([1,point_children[1]])
        @test A.mesh.get_ghost_elements(3,14)==(UInt64[502],Int32[2])
        @test A.mesh.get_ghost_elements(3,15)==(UInt64[501],Int32[1])
        owned=A.mesh.get()
        @test Tessella.validate(owned).ok
        mktempdir() do directory
            for binary in (false,true)
                path=joinpath(directory,"lower-$(binary).msh")
                E.write_mixed_msh(path,owned;version=4.1,binary)
                imported=E.read_mixed_msh(path)
                @test records(imported)==records(owned)
                @test partition_records(imported)==partition_records(owned)
                @test ghost_records(imported)==ghost_records(owned)
            end
            A.option("Mesh.MshFileVersion",4.1);A.option("Mesh.Binary",1)
            A.option("Mesh.SaveAll",1)
            path=joinpath(directory,"public.msh");A.write(path)
            A.model.add("lower roundtrip");A.open(path)
            for point in 1:5
                @test A.model.get_parent(0,point_children[point])==(0,point)
            end
            @test A.model.get_parent(1,curve_children[43])==(1,43)
            @test A.model.get_partitions(1,curve_children[43])==[1,2]
            # Re-derived 2026-10-26: genuine partitioned MSH4 imports store
            # owned curve boundary point tags unsigned (f4bb0e8) — mesh
            # entities carry no orientation upstream; the signed last-endpoint
            # convention survives only on locally-produced children. The
            # signed dim-1 bounds below are unaffected.
            @test Set(A.model.get_boundary([(1,curve_children[43])],false,true,false))==
                Set([(0,point_children[3]),(0,point_children[1])])
            @test Set(A.model.get_boundary([(2,surface_children[35])],false,true,false))==
                Set([(1,-curve_children[42]),(1,curve_children[48]),(1,-curve_children[49])])
            @test closed_region(region1) && closed_region(region2)
            @test family(1,curve_children[47],1)==(UInt64[707],reshape(UInt64[11,15],2,1))
            @test family(0,point_children[4],15)==(UInt64[804],reshape(UInt64[14],1,1))
            A.model.set_current("lower BRep")
        end
        A.mesh.unpartition()
        @test A.model.get_entities()==[(0,1),(0,2),(0,3),(0,4),(0,5),
            (1,41),(1,42),(1,43),(1,44),(1,45),(1,46),(1,47),(1,48),(1,49),
            (2,31),(2,32),(2,33),(2,34),(2,35),(2,36),(3,11)]
        @test A.model.get_number_of_partitions()==0
        @test A.mesh.get_elements()==original
        @test Set(A.model.get_boundary([(1,44)],false,true,false))==Set([(0,1),(0,4)])
        @test Set(A.model.get_boundary([(2,31)],false,true,false))==Set([(1,41),(1,45),(1,-44)])
        @test A.model.get_entities_for_physical_group(1,210)==[41,44]
        @test A.model.get_entities_for_physical_group(0,110)==[1]
        @test closed_region(11)
    finally
        A.finalize()
    end
end

@testset "imported declared BRep retains signed bounds and partitions" begin
    try
        fixture!();original=A.mesh.get_elements()
        mktempdir() do directory
            A.option("Mesh.MshFileVersion",4.1);A.option("Mesh.SaveAll",1)
            A.option("Mesh.Binary",0)
            path=joinpath(directory,"declared.msh");A.write(path)
            A.model.add("imported lower BRep");A.open(path)
        end
        # Declared bounds survive the MSH4 transport: begin and end Points of a
        # Curve (never signed, as in Gmsh 4.15.2) and signed Curves and Surfaces.
        @test A.model.get_boundary([(1,41)],false,true,false)==[(0,1),(0,2)]
        @test A.model.get_boundary([(2,31)],false,true,false)==[(1,41),(1,45),(1,-44)]
        @test A.model.get_boundary([(3,11)],false,true,false)==
            [(2,31),(2,32),(2,33),(2,34),(2,35),(2,36)]
        # Unoriented queries still normalize the stored signs.
        @test Set(A.model.get_boundary([(1,41)],false,false,false))==
            Set([(0,1),(0,2)])
        # The imported declared topology partitions like the generated one.
        A.option("Mesh.PartitionCreateTopology",1)
        A.option("Mesh.PartitionCreateGhostCells",1)
        partition!()
        @test A.model.get_number_of_partitions()==2
        point_children=Dict(p=>child(0,p) for p in 1:5)
        curve_children=Dict(c=>child(1,c) for (c,_,_) in CURVES)
        surface_children=Dict(s=>child(2,s) for (s,_,_) in SURFACES)
        interface=only(tag for (_,tag) in A.model.get_entities(2)
            if A.model.get_parent(2,tag)==(3,11))
        region1=only(tag for (_,tag) in A.model.get_entities(3)
            if A.model.get_parent(3,tag)==(3,11) && A.model.get_partitions(3,tag)==[1])
        region2=only(tag for (_,tag) in A.model.get_entities(3)
            if A.model.get_parent(3,tag)==(3,11) && A.model.get_partitions(3,tag)==[2])
        @test Set(A.model.get_boundary([(1,curve_children[41])],false,true,false))==
            Set([(0,point_children[1]),(0,point_children[2])])
        @test Set(A.model.get_boundary([(2,surface_children[31])],false,true,false))==
            Set([(1,curve_children[41]),(1,curve_children[45]),(1,-curve_children[44])])
        @test Set(abs.(last.(A.model.get_boundary([(2,interface)],false,true,false))))==
            Set([curve_children[41],curve_children[42],curve_children[43]])
        @test closed_region(region1) && closed_region(region2)
        for (index,(curve,cells,_)) in enumerate(CURVES)
            ids,nodes=family(1,curve_children[curve],1)
            @test ids==UInt64[700+index] && Tuple(vec(nodes))==only(cells)
        end
        for point in 1:5
            ids,nodes=family(0,point_children[point],15)
            @test ids==UInt64[800+point] && vec(nodes)==UInt64[10+point]
        end
        A.mesh.unpartition()
        @test A.model.get_entities()==[(0,1),(0,2),(0,3),(0,4),(0,5),
            (1,41),(1,42),(1,43),(1,44),(1,45),(1,46),(1,47),(1,48),(1,49),
            (2,31),(2,32),(2,33),(2,34),(2,35),(2,36),(3,11)]
        @test A.mesh.get_elements()==original
        @test A.model.get_boundary([(1,44)],false,true,false)==[(0,1),(0,4)]
        @test closed_region(11)
    finally
        A.finalize()
    end
end

@testset "closed declared Curve bounds a partition interface" begin
    try
        A.finalize();A.initialize();A.model.add("closed curve")
        A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
        A.model.add_discrete_entity(1,41)
        A.model.add_discrete_entity(2,30,[41])
        A.model.add_discrete_entity(2,31,[-41])
        A.model.add_discrete_entity(3,11,[30,31])
        A.mesh.add_nodes(1,41,11:13,vec(CORNERS[:,1:3]))
        A.mesh.add_nodes(3,11,14:15,vec(CORNERS[:,4:5]))
        A.mesh.add_elements_by_type(30,2,[631,632,633],vec(EXTERIOR[:,1:3]))
        A.mesh.add_elements_by_type(31,2,[634,635,636],vec(EXTERIOR[:,4:6]))
        A.mesh.add_elements_by_type(41,1,[701,702,703],vec(UInt64[11 12 13;12 13 11]))
        A.mesh.add_elements_by_type(11,4,[501,502],vec(TETS))
        A.mesh.generate(3)
        A.option("Mesh.PartitionCreateTopology",1);A.option("Mesh.PartitionCreateGhostCells",1)
        partition_brep(2,[631:636...,701:703...,501,502],
            Int32[1,1,1,2,2,2,1,1,1,1,2])
        rim=child(1,41);top=child(2,30);bottom=child(2,31)
        interface=only(tag for (_,tag) in A.model.get_entities(2)
            if A.model.get_parent(2,tag)==(3,11))
        part1=only(tag for (_,tag) in A.model.get_entities(3)
            if A.model.get_parent(3,tag)==(3,11) && A.model.get_partitions(3,tag)==[1])
        part2=only(tag for (_,tag) in A.model.get_entities(3)
            if A.model.get_parent(3,tag)==(3,11) && A.model.get_partitions(3,tag)==[2])
        @test A.model.get_partitions(1,rim)==[1,2]
        @test isempty(A.model.get_boundary([(1,rim)],false,true,false))
        @test Set(first(A.mesh.get_nodes(1,rim)))==Set(UInt64[11,12,13])
        @test A.model.get_boundary([(2,top)],false,true,false)==[(1,rim)]
        @test A.model.get_boundary([(2,bottom)],false,true,false)==[(1,-rim)]
        @test A.model.get_boundary([(2,interface)],false,true,false)==[(1,-rim)]
        @test family(1,rim,1)==(UInt64[701,702,703],UInt64[11 12 13;12 13 11])
        @test family(2,top,2)[1]==UInt64[631,632,633]
        @test family(2,bottom,2)[1]==UInt64[634,635,636]
        @test closed_region(part1) && closed_region(part2)
        A.mesh.unpartition()
        @test A.model.get_entities()==[(1,41),(2,30),(2,31),(3,11)]
        @test A.model.get_boundary([(2,30)],false,true,false)==[(1,41)]
        @test A.model.get_boundary([(2,31)],false,true,false)==[(1,-41)]
        @test closed_region(11)
    finally
        A.finalize()
    end
end

@testset "lower BRep topology violations reject atomically" begin
    try
        # Missing declared Curve leaves a Surface border uncovered.
        fixture!(surfaces=[(31,1,[41,45]),SURFACES[2:end]...])
        before=snapshot()
        caught=try partition!();nothing catch error;error end
        @test caught isa ArgumentError &&
            occursin("do not cover its complete border",sprint(showerror,caught))
        @test snapshot()==before
        # A declared Curve cell that is not on the Surface border is foreign.
        fixture!(curves=[CURVES...,(50,[(14,15)],[4,5])],
            surfaces=[(31,1,[41,45,-44,50]),SURFACES[2:end]...])
        caught=try partition!(710);nothing catch error;error end
        @test caught isa ArgumentError &&
            occursin("must lie on the actual Surface border",sprint(showerror,caught))
        # An undeclared Curve is unbound.
        fixture!(curves=[CURVES...,(50,[(14,15)],[4,5])])
        caught=try partition!(710);nothing catch error;error end
        @test caught isa ArgumentError &&
            occursin("unbound lower Curves",sprint(showerror,caught))
        # A shared Line2 support is a duplicate role.
        fixture!(curves=[CURVES[1],(50,[(11,12)],[1,2]),CURVES[2:end]...])
        caught=try partition!(710);nothing catch error;error end
        @test caught isa ArgumentError &&
            occursin("repeats a Curve cell support",sprint(showerror,caught))
        # A Point bound whose cell is not on the Curve end is inconsistent.
        fixture!(curves=[(41,[(11,12)],[3,2]),CURVES[2:end]...])
        caught=try partition!();nothing catch error;error end
        @test caught isa ArgumentError &&
            occursin("does not lie on the actual Curve end",sprint(showerror,caught))
        # A declared boundary Point without its Point15 cell has no carrier.
        fixture!()
        A.model.add_discrete_entity(0,6)
        A._model_locked().discrete[(1,47)].boundary=NTuple{2,Int}[(0,1),(0,-6)]
        caught=try partition!();nothing catch error;error end
        @test caught isa ArgumentError &&
            occursin("has no actual Point15 cell",sprint(showerror,caught))
        # A Point carrying two cells is ambiguous.
        fixture!(point_cells=[1,2,3,4,5,5])
        caught=try partition!(709,806);nothing catch error;error end
        @test caught isa ArgumentError &&
            occursin("exactly one actual Point15 cell",sprint(showerror,caught))
        # A single Point bound is not a signed start/end pair.
        fixture!(curves=[(41,[(11,12)],[1]),CURVES[2:end]...])
        caught=try partition!();nothing catch error;error end
        @test caught isa ArgumentError &&
            occursin("signed start and end Point boundaries",sprint(showerror,caught))
        # A branched Curve chain cannot bind endpoints.
        fixture!(curves=[(41,[(11,12),(11,13),(12,13)],[1,3]),CURVES[4:end]...],
            surfaces=[(31,1,[41,45,-44]),(32,2,[46,-45]),(33,3,[44,-46]),
                (34,4,[49,-47]),(35,5,[48,-49]),(36,6,[47,-48])])
        caught=try partition!();nothing catch error;error end
        @test caught isa ArgumentError &&
            occursin("nonbranching directed chain",sprint(showerror,caught))
        # A closed loop cannot carry declared Point bounds.
        A.finalize();A.initialize();A.model.add("closed bound")
        A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
        A.model.add_discrete_entity(0,1)
        A.model.add_discrete_entity(1,41,[1])
        A.model.add_discrete_entity(2,30,[41])
        A.model.add_discrete_entity(2,31,[-41])
        A.model.add_discrete_entity(3,11,[30,31])
        A.mesh.add_nodes(0,1,[11],CORNERS[:,1])
        A.mesh.add_nodes(1,41,12:13,vec(CORNERS[:,2:3]))
        A.mesh.add_nodes(3,11,14:15,vec(CORNERS[:,4:5]))
        A.mesh.add_elements_by_type(30,2,[631,632,633],vec(EXTERIOR[:,1:3]))
        A.mesh.add_elements_by_type(31,2,[634,635,636],vec(EXTERIOR[:,4:6]))
        A.mesh.add_elements_by_type(41,1,[701,702,703],vec(UInt64[11 12 13;12 13 11]))
        A.mesh.add_elements_by_type(1,15,[801],[11])
        A.mesh.add_elements_by_type(11,4,[501,502],vec(TETS))
        A.mesh.generate(3)
        A.option("Mesh.PartitionCreateTopology",1)
        caught=try
            partition_brep(2,[631:636...,701:703...,801,501,502],
                Int32[1,1,1,2,2,2,1,1,1,1,1,2]);nothing
        catch error;error end
        @test caught isa ArgumentError &&
            occursin("cannot have Point boundaries",sprint(showerror,caught))
    finally
        A.finalize()
    end
end

const MTOP=Tessella.MeshEntityTopology
function mixed_facets(msh)
    out=Tuple{Int,Tuple{Vararg{Int}}}[]
    for pattern in MTOP._simplex_face_patterns(msh,3);push!(out,(2,pattern));end
    for pattern in MTOP._simplex_face_patterns(msh,4);push!(out,(3,pattern));end
    return out
end
# A child's closed boundary: every singly-carried volume facet appears exactly
# once, wound outward, among the cells of its signed boundary surfaces.
function closed_mixed_region(tag)
    types,ids,nodes=A.mesh.get_elements(3,tag)
    hits=Dict{Tuple{Vararg{UInt64}},Vector{Tuple{Vararg{UInt64}}}}()
    for (msh,flat) in zip(types,nodes)
        msh in (4,5,6,7) || continue
        cells=reshape(collect(UInt64,flat),E.msh_num_nodes(msh),:)
        for cell in eachcol(cells),(face_msh,pattern) in mixed_facets(Int(msh))
            uids=ntuple(i->cell[pattern[i]],length(pattern))
            push!(get!(()->Tuple{Vararg{UInt64}}[],hits,_partition_support(uids)),uids)
        end
    end
    exterior=Dict(key=>only(faces) for (key,faces) in hits if length(faces)==1)
    actual=Dict{Tuple{Vararg{UInt64}},Tuple{Vararg{UInt64}}}()
    for (_,signed) in A.model.get_boundary([(3,tag)],false,true,false)
        st,si,sn=A.mesh.get_elements(2,abs(signed))
        for (msh,flat) in zip(st,sn)
            cells=reshape(collect(UInt64,flat),E.msh_num_nodes(msh),:)
            for cell in eachcol(cells)
                uids=signed>0 ? Tuple(cell) :
                    ntuple(i->i==1 ? cell[1] : cell[length(cell)+2-i],length(cell))
                key=_partition_support(uids)
                haskey(actual,key) && return false
                actual[key]=uids
            end
        end
    end
    keys(actual)==keys(exterior) &&
        all(cycle_any(actual[key],exterior[key]) for key in keys(actual))
end
_partition_support(uids)=Tuple(sort(collect(uids)))
cycle_any(a,b)=length(a)==length(b) &&
    any(a==ntuple(i->b[mod1(i+shift,length(b))],length(b)) for shift in 0:length(b)-1)

# Unit cube Hex8 with a pyramid cap on its top quad; surfaces 31-35 are the cube
# sides (Quad4), 36-39 the pyramid laterals (Tri3). Curves 41-44 and points
# 1,2,5,6 declare the border of surface 32.
function mixed_fixture!(;region_bounds=[31,32,33,34,35,36,37,38,39],
                         hex_nodes=[1,2,3,4,5,6,7,8],extra_quad=nothing)
    A.finalize();A.initialize();A.model.add("mixed hex pyr")
    A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
    for tag in (1,2,5,6);A.model.add_discrete_entity(0,tag);end
    A.model.add_discrete_entity(1,41,[1,2]);A.model.add_discrete_entity(1,42,[2,6])
    A.model.add_discrete_entity(1,43,[6,5]);A.model.add_discrete_entity(1,44,[5,1])
    A.model.add_discrete_entity(2,31);A.model.add_discrete_entity(2,32,[41,42,43,44])
    for tag in 33:39;A.model.add_discrete_entity(2,tag);end
    A.model.add_discrete_entity(3,11,region_bounds)
    A.model.add_physical_group(2,[32];tag=220,name="plated")
    coords=[0. 1. 1. 0. 0. 1. 1. 0. .5;
            0. 0. 1. 1. 0. 0. 1. 1. .5;
            0. 0. 0. 0. 1. 1. 1. 1. 1.5]
    A.mesh.add_nodes(0,1,[1],coords[:,1]);A.mesh.add_nodes(0,2,[2],coords[:,2])
    A.mesh.add_nodes(0,5,[5],coords[:,5]);A.mesh.add_nodes(0,6,[6],coords[:,6])
    A.mesh.add_nodes(3,11,[3,4,7,8,9],vec(coords[:,[3,4,7,8,9]]))
    A.mesh.add_elements_by_type(31,3,[601],[1,4,3,2])
    A.mesh.add_elements_by_type(32,3,[602],[1,2,6,5])
    A.mesh.add_elements_by_type(33,3,[603],[1,5,8,4])
    A.mesh.add_elements_by_type(34,3,[604],[2,3,7,6])
    A.mesh.add_elements_by_type(35,3,[605],[3,4,8,7])
    A.mesh.add_elements_by_type(36,2,[606],[5,6,9])
    A.mesh.add_elements_by_type(37,2,[607],[6,7,9])
    A.mesh.add_elements_by_type(38,2,[608],[8,5,9])
    A.mesh.add_elements_by_type(39,2,[609],[7,8,9])
    extra_quad===nothing || A.mesh.add_elements_by_type(31,3,[610],extra_quad)
    for (tag,uid,edge) in ((41,701,[1,2]),(42,702,[2,6]),(43,703,[6,5]),(44,704,[5,1]))
        A.mesh.add_elements_by_type(tag,1,[uid],edge)
    end
    A.mesh.add_elements_by_type(1,15,[801],[1]);A.mesh.add_elements_by_type(2,15,[802],[2])
    A.mesh.add_elements_by_type(5,15,[805],[5]);A.mesh.add_elements_by_type(6,15,[806],[6])
    A.mesh.add_elements_by_type(11,5,[501],hex_nodes)
    A.mesh.add_elements_by_type(11,7,[502],[5,6,7,8,9])
    A.mesh.generate(3)
    A.option("Mesh.PartitionCreateTopology",1)
end
# Tet4 (A,B,C,D) plus a Prism6 (B',D',C',B,D,C) sharing the Tri3 face B,C,D.
function prism_fixture!()
    A.finalize();A.initialize();A.model.add("tet prism")
    A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
    for tag in 31:37;A.model.add_discrete_entity(2,tag);end
    A.model.add_discrete_entity(3,11,[31,32,33,34,35,36,37])
    coords=[0. 1. 0. 0. 2. 1. 1.;
            0. 0. 1. 0. 0. 0. 1.;
            0. 0. 0. 1. 0. 1. 0.]
    A.mesh.add_nodes(3,11,1:7,vec(coords))
    A.mesh.add_elements_by_type(31,2,[601],[1,3,2])
    A.mesh.add_elements_by_type(32,2,[602],[1,2,4])
    A.mesh.add_elements_by_type(33,2,[603],[1,4,3])
    A.mesh.add_elements_by_type(34,2,[604],[5,7,6])
    A.mesh.add_elements_by_type(35,3,[605],[5,6,4,2])
    A.mesh.add_elements_by_type(36,3,[606],[5,2,3,7])
    A.mesh.add_elements_by_type(37,3,[607],[6,7,3,4])
    A.mesh.add_elements_by_type(11,4,[501],[1,2,3,4])
    A.mesh.add_elements_by_type(11,6,[502],[5,6,7,2,4,3])
    A.mesh.generate(3)
    A.option("Mesh.PartitionCreateTopology",1)
end

@testset "mixed linear families partition declared BRep" begin
    try
        # Hex8 + Pyr5 over Quad4 and Tri3 surfaces, with a declared Curve
        # border on one Quad4 side and a Quad4 partition interface.
        mixed_fixture!();original=A.mesh.get_elements()
        A.option("Mesh.PartitionCreateGhostCells",1)
        partition_brep(2,[601:609...,701:704...,801,802,805,806,501,502],
            Int32[1,1,1,1,1,2,2,2,2,1,1,1,1,1,1,1,1,1,2])
        @test A.model.get_number_of_partitions()==2
        surface_children=Dict(s=>only(tag for (dim,tag) in A.model.get_entities()
            if dim==2 && A.model.get_parent(2,tag)==(2,s)) for s in 31:39)
        curve_children=Dict(c=>child(1,c) for c in 41:44)
        point_children=Dict(p=>child(0,p) for p in (1,2,5,6))
        interface=only(tag for (dim,tag) in A.model.get_entities()
            if dim==2 && A.model.get_parent(2,tag)==(3,11))
        region1=only(tag for (dim,tag) in A.model.get_entities()
            if dim==3 && A.model.get_parent(3,tag)==(3,11) && A.model.get_partitions(3,tag)==[1])
        region2=only(tag for (dim,tag) in A.model.get_entities()
            if dim==3 && A.model.get_parent(3,tag)==(3,11) && A.model.get_partitions(3,tag)==[2])
        @test A.model.get_partitions(2,interface)==[1,2]
        @test family(2,interface,3)==(UInt64[807],reshape(UInt64[5,6,7,8],4,1))
        @test isempty(family(2,interface,2)[1])
        # The interface border binds declared Curve 43 (shared by Quad4 and
        # Tri3 carriers) and three generated seams.
        interface_curves=Set(abs.(last.(A.model.get_boundary([(2,interface)],false,true,false))))
        @test curve_children[43] in interface_curves && length(interface_curves)==4
        seams=setdiff(interface_curves,[curve_children[43]])
        @test Set(A.model.get_parent.(1,collect(seams)))==Set([(2,33),(2,34),(2,35)])
        @test all(A.model.get_partitions(1,seam)==[1,2] for seam in seams)
        @test Set(A.model.get_boundary([(3,region1)],false,true,false))==
            Set((2,surface_children[s]) for s in 31:35) ∪ Set([(2,interface)])
        @test Set(A.model.get_boundary([(3,region2)],false,true,false))==
            Set((2,surface_children[s]) for s in 36:39) ∪ Set([(2,-interface)])
        @test Set(A.model.get_boundary([(2,surface_children[32])],false,true,false))==
            Set([(1,curve_children[41]),(1,curve_children[42]),
                 (1,curve_children[43]),(1,curve_children[44])])
        @test A.model.get_boundary([(2,surface_children[31])],false,true,false)==
            [(1,-curve_children[41])]
        @test A.model.get_boundary([(2,surface_children[36])],false,true,false)==
            [(1,-curve_children[43])]
        @test A.model.get_partitions(1,curve_children[43])==[1,2]
        @test A.model.get_partitions(1,curve_children[41])==[1]
        @test A.model.get_partitions(0,point_children[5])==[1,2]
        @test A.model.get_partitions(0,point_children[1])==[1]
        @test Set(A.model.get_boundary([(1,curve_children[43])],false,true,false))==
            Set([(0,point_children[6]),(0,point_children[5])])
        @test closed_mixed_region(region1) && closed_mixed_region(region2)
        for (tag,uid,edge) in ((41,701,[1,2]),(42,702,[2,6]),(43,703,[6,5]),(44,704,[5,1]))
            ids,nodes=family(1,curve_children[tag],1)
            @test ids==UInt64[uid] && Tuple(vec(nodes))==Tuple(edge)
        end
        for (point,uid,node) in ((1,801,1),(2,802,2),(5,805,5),(6,806,6))
            ids,nodes=family(0,point_children[point],15)
            @test ids==UInt64[uid] && vec(nodes)==UInt64[node]
        end
        @test A.model.get_entities_for_physical_group(2,220)==[32,surface_children[32]]
        ghost1=only(tag for (tag,part) in A.mesh.get().partition_data.ghost_entities if part==1)
        ghost2=only(tag for (tag,part) in A.mesh.get().partition_data.ghost_entities if part==2)
        @test A.mesh.get_ghost_elements(3,ghost1)==(UInt64[502],Int32[2])
        @test A.mesh.get_ghost_elements(3,ghost2)==(UInt64[501],Int32[1])
        owned=A.mesh.get()
        @test Tessella.validate(owned).ok
        mktempdir() do directory
            for binary in (false,true)
                path=joinpath(directory,"mixed-$(binary).msh")
                E.write_mixed_msh(path,owned;version=4.1,binary)
                imported=E.read_mixed_msh(path)
                @test records(imported)==records(owned)
                @test partition_records(imported)==partition_records(owned)
            end
            A.option("Mesh.MshFileVersion",4.1);A.option("Mesh.Binary",0)
            A.option("Mesh.SaveAll",1)
            path=joinpath(directory,"public.msh");A.write(path)
            A.model.add("mixed roundtrip");A.open(path)
            @test family(2,interface,3)==(UInt64[807],reshape(UInt64[5,6,7,8],4,1))
            @test Set(A.model.get_boundary([(3,region2)],false,true,false))==
                Set((2,surface_children[s]) for s in 36:39) ∪ Set([(2,-interface)])
            @test closed_mixed_region(region1) && closed_mixed_region(region2)
            A.model.set_current("mixed hex pyr")
        end
        A.mesh.unpartition()
        @test A.mesh.get_elements()==original
        @test A.model.get_entities()==[(0,1),(0,2),(0,5),(0,6),
            (1,41),(1,42),(1,43),(1,44),(2,31),(2,32),(2,33),(2,34),(2,35),
            (2,36),(2,37),(2,38),(2,39),(3,11)]
        @test A.model.get_boundary([(2,32)],false,true,false)==[(1,41),(1,42),(1,43),(1,44)]
        # Tet4 + Prism6 share a Tri3 face: a Tri3 interface between mixed
        # volume families, with Tri3 and Quad4 outer surfaces.
        prism_fixture!();original=A.mesh.get_elements()
        A.option("Mesh.PartitionCreateGhostCells",1)
        partition_brep(2,[601:607...,501,502],Int32[1,1,1,2,2,2,2,1,2])
        @test A.model.get_number_of_partitions()==2
        interface=only(tag for (dim,tag) in A.model.get_entities()
            if dim==2 && A.model.get_parent(2,tag)==(3,11))
        @test A.model.get_partitions(2,interface)==[1,2]
        @test family(2,interface,2)==(UInt64[608],reshape(UInt64[4,2,3],3,1))
        @test isempty(family(2,interface,3)[1])
        interface_curves=Set(abs.(last.(A.model.get_boundary([(2,interface)],false,true,false))))
        @test length(interface_curves)==3
        @test Set(A.model.get_parent.(1,collect(interface_curves)))==
            Set([(2,31),(2,32),(2,33)])
        @test all(A.model.get_partitions(1,seam)==[1,2] for seam in interface_curves)
        region1=only(tag for (dim,tag) in A.model.get_entities()
            if dim==3 && A.model.get_parent(3,tag)==(3,11) && A.model.get_partitions(3,tag)==[1])
        region2=only(tag for (dim,tag) in A.model.get_entities()
            if dim==3 && A.model.get_parent(3,tag)==(3,11) && A.model.get_partitions(3,tag)==[2])
        surface_children=Dict(s=>only(tag for (dim,tag) in A.model.get_entities()
            if dim==2 && A.model.get_parent(2,tag)==(2,s)) for s in 31:37)
        @test Set(A.model.get_boundary([(3,region1)],false,true,false))==
            Set((2,surface_children[s]) for s in 31:33) ∪ Set([(2,interface)])
        @test Set(A.model.get_boundary([(3,region2)],false,true,false))==
            Set((2,surface_children[s]) for s in 34:37) ∪ Set([(2,-interface)])
        @test closed_mixed_region(region1) && closed_mixed_region(region2)
        owned=A.mesh.get()
        @test Tessella.validate(owned).ok
        A.mesh.unpartition()
        @test A.mesh.get_elements()==original
        @test A.model.get_entities()==[(2,31),(2,32),(2,33),(2,34),(2,35),(2,36),(2,37),(3,11)]
    finally
        A.finalize()
    end
end

@testset "mixed family topology violations reject atomically" begin
    try
        # A reversed Hex8 fails the positive-volume certificate.
        mixed_fixture!(hex_nodes=[1,4,3,2,5,8,7,6])
        before=snapshot()
        caught=try
            partition_brep(2,[601:609...,701:704...,801,802,805,806,501,502],
                Int32[1,1,1,1,1,2,2,2,2,1,1,1,1,1,1,1,1,1,2]);nothing
        catch error;error end
        @test caught isa ArgumentError &&
            occursin("positive oriented volume cells",sprint(showerror,caught))
        @test snapshot()==before
        # A duplicated Quad4 support is a repeated Surface cell role.
        mixed_fixture!(extra_quad=[1,2,3,4])
        before=snapshot()
        caught=try
            partition_brep(2,[601:610...,701:704...,801,802,805,806,501,502],
                Int32[1,1,1,1,1,2,2,2,2,1,1,1,1,1,1,1,1,1,1,2]);nothing
        catch error;error end
        @test caught isa ArgumentError &&
            occursin("repeats a Surface cell support",sprint(showerror,caught))
        @test snapshot()==before
        # A Region boundary omitting a carried Quad4 leaves facets uncovered.
        mixed_fixture!(region_bounds=[31,32,33,34,35,36,37,38])
        before=snapshot()
        caught=try
            partition_brep(2,[601:609...,701:704...,801,802,805,806,501,502],
                Int32[1,1,1,1,1,2,2,2,2,1,1,1,1,1,1,1,1,1,2]);nothing
        catch error;error end
        @test caught isa ArgumentError &&
            occursin("omits Region facets",sprint(showerror,caught))
        @test snapshot()==before
        # A Prism6 wound backwards is equally rejected before any mutation.
        A.finalize();A.initialize();A.model.add("bad prism")
        A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
        for tag in 31:37;A.model.add_discrete_entity(2,tag);end
        A.model.add_discrete_entity(3,11,[31,32,33,34,35,36,37])
        coords=[0. 1. 0. 0. 2. 1. 1.;0. 0. 1. 0. 0. 0. 1.;0. 0. 0. 1. 0. 1. 0.]
        A.mesh.add_nodes(3,11,1:7,vec(coords))
        A.mesh.add_elements_by_type(31,2,[601],[1,3,2])
        A.mesh.add_elements_by_type(32,2,[602],[1,2,4])
        A.mesh.add_elements_by_type(33,2,[603],[1,4,3])
        A.mesh.add_elements_by_type(34,2,[604],[5,7,6])
        A.mesh.add_elements_by_type(35,3,[605],[5,6,4,2])
        A.mesh.add_elements_by_type(36,3,[606],[5,2,3,7])
        A.mesh.add_elements_by_type(37,3,[607],[6,7,3,4])
        A.mesh.add_elements_by_type(11,4,[501],[1,2,3,4])
        A.mesh.add_elements_by_type(11,6,[502],[5,7,6,2,3,4])
        A.mesh.generate(3)
        A.option("Mesh.PartitionCreateTopology",1)
        before=snapshot()
        caught=try
            partition_brep(2,[601:607...,501,502],Int32[1,1,1,2,2,2,2,1,2]);nothing
        catch error;error end
        @test caught isa ArgumentError &&
            occursin("positive oriented volume cells",sprint(showerror,caught))
        @test snapshot()==before
    finally
        A.finalize()
    end
end

# Second and higher order cells share one coordinate-keyed builder: node
# positions come from the monomial lattice - volume corners verbatim, edge
# nodes on the canonical edge table, face-interior slots through each facet's
# own frame so that declared Surface cells share the exact node set, and the
# remaining slots through the volume family's own map.
mutable struct _HONodes
    map::Dict{NTuple{3,Int64},Int32}
    coords::Vector{NTuple{3,Float64}}
end
_HONodes()=_HONodes(Dict{NTuple{3,Int64},Int32}(),NTuple{3,Float64}[])
function _ho_at!(p,c)
    key=ntuple(d->round(Int64,c[d]*1e9),3)
    get!(p.map,key) do;push!(p.coords,c);Int32(length(p.coords));end
end
function _ho_pos(family,order,m,c)
    if family==:tri
        x,y=m;w=(order-x-y,x,y)./order
        return ntuple(d->sum(w[k]*c[k][d] for k in 1:3),3)
    elseif family==:qua
        x,y=m;w=((order-x)*(order-y),x*(order-y),x*y,(order-x)*y)./(order*order)
        return ntuple(d->sum(w[k]*c[k][d] for k in 1:4),3)
    elseif family==:tet
        x,y,z=m;w=(order-x-y-z,x,y,z)./order
        return ntuple(d->sum(w[k]*c[k][d] for k in 1:4),3)
    elseif family==:hex
        x,y,z=m
        w=((order-x)*(order-y)*(order-z),x*(order-y)*(order-z),
           x*y*(order-z),(order-x)*y*(order-z),
           (order-x)*(order-y)*z,x*(order-y)*z,x*y*z,(order-x)*y*z)./(order^3)
        return ntuple(d->sum(w[k]*c[k][d] for k in 1:8),3)
    elseif family==:pri
        x,y,z=m;w=((order-x-y)*(order-z),x*(order-z),y*(order-z),
                  (order-x-y)*z,x*z,y*z)./(order*order)
        return ntuple(d->sum(w[k]*c[k][d] for k in 1:6),3)
    elseif family==:pyr
        x,y,z=m;t=z/order
        base=ntuple(d->(((order-x)*(order-y)*c[1][d]+x*(order-y)*c[2][d]+
                         x*y*c[3][d]+(order-x)*y*c[4][d])/(order*order)),3)
        return ntuple(d->c[5][d]+t*(base[d]-c[5][d]),3)
    end
    error("unknown family $family")
end
_ho_mono(fam,p)=fam==:tri ? E._tri_monomials(p) : fam==:qua ? E._qua_monomials(p) :
    fam==:tet ? E._tet_monomials(p) : fam==:hex ? E._hex_monomials(p) :
    fam==:pri ? E._pri_monomials(p) : E._pyr_monomials(p)
const _HO_TOP=Tessella.MeshEntityTopology
function _ho_volume!(p,lin,fam,order,c)
    monos=_ho_mono(fam,order);n=length(monos)
    tags=Vector{Int32}(undef,n)
    nc=length(c)
    for i in 1:nc;tags[i]=_ho_at!(p,c[i]);end
    edges=_HO_TOP._simplex_edge_patterns(lin);e=order-1
    for (ord,(a,b)) in enumerate(edges),i in 1:e
        pos=ntuple(d->(c[a][d]*(order-i)+c[b][d]*i)/order,3)
        tags[nc+(ord-1)*e+i]=_ho_at!(p,pos)
    end
    offset=nc+e*length(edges)
    for (ffam,patterns) in ((:tri,_HO_TOP._simplex_face_patterns(lin,3)),
                          (:qua,_HO_TOP._simplex_face_patterns(lin,4)))
        interior=ffam==:tri ? (order-1)*(order-2)÷2 : (order-1)^2
        nfc=ffam==:tri ? 3 : 4
        isempty(patterns) && continue
        fmonos=_ho_mono(ffam,order)
        for pat in patterns
            fc=ntuple(i->c[pat[i]],nfc)
            for i in 1:interior
                tags[offset+i]=_ho_at!(p,_ho_pos(ffam,order,fmonos[nfc+nfc*e+i],fc))
            end
            offset+=interior
        end
    end
    for i in offset+1:n
        tags[i]=_ho_at!(p,_ho_pos(fam,order,monos[i],c))
    end
    return tags
end
_ho_facet!(p,fam,order,fc)=
    Int32[_ho_at!(p,_ho_pos(fam,order,m,fc)) for m in _ho_mono(fam,order)]
_ho_line!(p,order,ca,cb)=
    Int32[_ho_at!(p,ntuple(d->(ca[d]*(order-m[1])+cb[d]*m[1])/order,3))
          for m in E._line_monomials(order)]
# UID in canonical facet order for a corner-position frame.
_ho_uid(p,pos)=UInt64(p.map[ntuple(d->round(Int64,pos[d]*1e9),3)])
_ho_facet_uids(p,fam,order,fc)=
    UInt64[_ho_uid(p,_ho_pos(fam,order,m,fc)) for m in _ho_mono(fam,order)]
function _ho_nodes!(p)
    tags=Int32[];xyz=Float64[]
    for (i,c) in enumerate(p.coords)
        push!(tags,Int32(i));append!(xyz,collect(c))
    end
    A.mesh.add_nodes(3,11,tags,xyz)
end
# Node positions behind an emitted UID connectivity, via the fixture map.
_ho_frame(p,uids)=ntuple(i->p.coords[Int(uids[i])],length(uids))

# Two volume cells (linear type, family, corners) that share one facet.
const CUBE=Dict(1=>(0.,0.,0.),2=>(1.,0.,0.),3=>(1.,1.,0.),4=>(0.,1.,0.),
    5=>(0.,0.,1.),6=>(1.,0.,1.),7=>(1.,1.,1.),8=>(0.,1.,1.),
    21=>(2.,0.,0.),22=>(2.,1.,0.),23=>(2.,0.,1.),24=>(2.,1.,1.))
const SIMPLEX=Dict(1=>(0.,0.,0.),2=>(1.,0.,0.),3=>(0.,1.,0.),
    4=>(0.,0.,1.),5=>(1.,0.,1.),6=>(0.,1.,1.),7=>(1.,1.,1.),
    8=>(1/3,1/3,-1.),9=>(0.,-1.,0.),10=>(0.,-1.,1.))
const APEXES=merge(CUBE,Dict(5=>(0.5,0.5,1.),6=>(0.5,0.5,-1.)))
const PAIRS=(
    tet=(SIMPLEX,((4,:tet,(1,2,3,4)),(4,:tet,(2,3,4,7)))),
    hex=(CUBE,((5,:hex,(1,2,3,4,5,6,7,8)),(5,:hex,(2,21,22,3,6,23,24,7)))),
    prism=(SIMPLEX,((6,:pri,(1,2,3,4,5,6)),(6,:pri,(2,1,9,5,4,10)))),
    pyramid=(APEXES,((7,:pyr,(1,2,3,4,5)),(7,:pyr,(4,3,2,1,6)))),
    prism_tet=(SIMPLEX,((6,:pri,(1,2,3,4,5,6)),(4,:tet,(1,3,2,8)))),
)
facets(lin,c)=[(fam,ntuple(i->c[pattern[i]],width)) for (fam,width) in ((:tri,3),(:qua,4))
    for pattern in _HO_TOP._simplex_face_patterns(lin,width)]
# Region 11 with cells 501 and 502; Surfaces 41 and 42 carry their free facets.
# `curve` declares Curve 46: around the shared facet of the tetrahedra
# (:interface), or around facet {1,2,3} on its own inward-wound Surface 45
# (:base), where one edge of the shared facet lies on it and two do not.
function pair!(shape,order;curve=nothing,corners=nothing,edge_node=nothing,extra=nothing)
    A.finalize();A.initialize();A.model.add("$shape $order")
    A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
    positions,cells=PAIRS[shape];p=_HONodes()
    at(c)=map(tag->positions[tag],c)
    shared=intersect(cells[1][3],cells[2][3])
    volumes=[_ho_volume!(p,lin,fam,order,at(something(k==2 ? corners : nothing,c)))
             for (k,(lin,fam,c)) in enumerate(cells)]
    surfaces=Dict(40+k=>[f for f in facets(lin,c) if !issubset(f[2],shared)]
                  for (k,(lin,_,c)) in enumerate(cells))
    bounds=Dict(41=>Int[],42=>Int[]);region=[41,42];chain=Tuple{Int,Int}[]
    if curve===:interface
        bounds=Dict(41=>[-46],42=>[46]);chain=[(2,3),(3,4),(4,2)]
    elseif curve===:base
        filter!(f->!issubset(f[2],(1,2,3)),surfaces[41])
        surfaces[45]=[(:tri,(1,2,3))];bounds[45]=[-46]
        region=[41,-45,42];chain=[(1,3),(3,2),(2,1)]
    end
    lines=[_ho_line!(p,order,at(edge)...) for edge in chain]
    edge_node===nothing || (lines[1][3]=_ho_at!(p,edge_node))
    blocks=[(tag,fam,[_ho_facet!(p,fam,order,at(c)) for (f,c) in surfaces[tag] if f===fam])
            for tag in sort!(collect(keys(surfaces))) for fam in (:tri,:qua)]
    isempty(chain) || A.model.add_discrete_entity(1,46,Int[])
    foreach(tag->A.model.add_discrete_entity(2,tag,bounds[tag]),sort!(collect(keys(bounds))))
    A.model.add_discrete_entity(3,11,region)
    isempty(chain) || A.model.add_physical_group(1,[46];tag=210,name="rim")
    _ho_nodes!(p)
    ids=[501,502];parts=Int32[1,2];uid=700
    for (tag,fam,connectivity) in blocks
        isempty(connectivity) && continue
        n=length(connectivity)
        A.mesh.add_elements_by_type(tag,E.msh_type(fam,order),uid.+(1:n),reduce(vcat,connectivity))
        append!(ids,uid.+(1:n));append!(parts,fill(Int32(tag==42 ? 2 : 1),n));uid+=n
    end
    if !isempty(chain)
        A.mesh.add_elements_by_type(46,E.msh_type(:lin,order),[801,802,803],reduce(vcat,lines))
        append!(ids,801:803);append!(parts,Int32[1,1,1])
    end
    for (k,(_,fam,_)) in enumerate(cells)
        A.mesh.add_elements_by_type(11,E.msh_type(fam,order),[500+k],volumes[k])
    end
    extra===nothing || (extra();push!(ids,900);push!(parts,Int32(1)))
    A.mesh.generate(3)
    A.option("Mesh.PartitionCreateTopology",1)
    return p,ids,parts
end
bounded(dim,tag)=Set(last.(A.model.get_boundary([(dim,tag)],false,true,false)))

@testset "order $order $shape cells partition declared BRep" for (shape,order,curve) in (
        (:tet,2,:base),(:tet,3,:interface),(:tet,4,:interface),(:tet,5,:interface),
        (:hex,2,nothing),(:hex,3,nothing),(:hex,4,nothing),
        (:prism,3,nothing),(:prism,4,nothing),(:pyramid,3,nothing),(:pyramid,4,nothing),
        (:prism_tet,2,nothing))
    try
        p,ids,parts=pair!(shape,order;curve)
        name=A.model.get_current();original=A.mesh.get_elements();entities=A.model.get_entities()
        A.option("Mesh.PartitionCreateGhostCells",1)
        partition_brep(2,ids,parts)
        @test A.model.get_number_of_partitions()==2
        # One interface cell, its nodes in the facet's own lattice order.
        interface=only(tag for (_,tag) in A.model.get_entities(2) if A.model.get_parent(2,tag)==(3,11))
        @test A.model.get_partitions(2,interface)==[1,2]
        types,_,connectivity=A.mesh.get_elements(2,interface)
        fam=shape in (:tet,:prism_tet) ? :tri : :qua;sides=fam===:tri ? 3 : 4
        uids=only(connectivity)
        @test types==[E.msh_type(fam,order)] && length(uids)==E.msh_num_nodes(only(types))
        @test uids==_ho_facet_uids(p,fam,order,_ho_frame(p,uids[1:sides]))
        # Its border: the declared Curve, a generated seam, or one of each.
        border=abs.(bounded(2,interface));declared=curve===nothing ? 0 : child(1,46)
        seams=setdiff(border,declared)
        @test length(seams)==(curve===:interface ? 0 : 1) && (curve===nothing || declared in border)
        @test all(tag->A.model.get_partitions(1,tag)==[1,2],border)
        line=E.msh_type(:lin,order)
        for seam in seams
            count=curve===:base ? 2 : sides
            nodes=family(1,seam,line)[2]
            @test size(nodes)==(order+1,count) && issubset(nodes,uids[1:sides*order])
            curve===:base && @test A.model.get_parent(1,seam)==(2,41)
        end
        if curve!==nothing
            uid,nodes=family(1,declared,line)
            @test uid==[801,802,803] && length(unique(nodes))==3order
            curve===:interface && @test Set(nodes)==Set(uids[1:3order])
            @test A.model.get_entities_for_physical_group(1,210)==[46,declared]
        end
        # Regions, ghosts, files.
        for (part,surface) in ((1,41),(2,42))
            region=only(tag for (_,tag) in A.model.get_entities(3)
                if A.model.get_parent(3,tag)==(3,11) && A.model.get_partitions(3,tag)==[part])
            walls=curve===:base && part==1 ? [child(2,41),-child(2,45)] : [child(2,surface)]
            signed=bounded(3,region)
            @test signed==Set([walls;interface]) || signed==Set([walls;-interface])
            _,cell,nodes=A.mesh.get_elements(3,region)
            @test only(cell)==[500+part]
            ghost=only(tag for (tag,p) in A.mesh.get().partition_data.ghost_entities if p==part)
            @test A.mesh.get_ghost_elements(3,ghost)==(UInt64[503-part],Int32[3-part])
        end
        owned=A.mesh.get()
        @test Tessella.validate(owned).ok
        mktempdir() do directory
            for binary in (false,true)
                path=joinpath(directory,"$binary.msh")
                E.write_mixed_msh(path,owned;version=4.1,binary)
                imported=E.read_mixed_msh(path)
                @test records(imported)==records(owned)
                @test partition_records(imported)==partition_records(owned)
            end
            curve===nothing && return
            A.option("Mesh.MshFileVersion",4.1);A.option("Mesh.Binary",0);A.option("Mesh.SaveAll",1)
            path=joinpath(directory,"public.msh");A.write(path)
            A.model.add("reopened");A.open(path)
            @test family(1,declared,line)[1]==[801,802,803]
            @test A.model.get_partitions(1,declared)==[1,2]
            A.model.set_current(name)
        end
        A.mesh.unpartition()
        @test A.mesh.get_elements()==original && A.model.get_entities()==entities
        curve===:base && @test A.model.get_boundary([(2,45)],false,true,false)==[(1,-46)]
    finally
        A.finalize()
    end
end

@testset "higher-order topology violations reject atomically" begin
    # Serendipity cells of type `msh` on otherwise valid tetrahedra.
    function serendipity(msh,owner)
        n=Int(E.msh_num_nodes(msh));last=Int(A.mesh.get_max_node_tag())
        fresh=last+1:n
        isempty(fresh) || A.mesh.add_nodes(3,11,fresh,[x for tag in fresh for x in (0.,0.,10.0+tag)])
        A.mesh.add_elements_by_type(owner,msh,[900],collect(1:n))
    end
    try
        for (order,options,message) in (
                (2,(;curve=:base,edge_node=(9.,9.,9.)),"edge node disagrees"),
                (2,(;curve=:base,corners=(2,4,3,7)),"positive oriented volume cells"),
                (2,(;extra=()->serendipity(16,41)),"complete cell families only"),
                (3,(;extra=()->serendipity(39,41)),"complete cell families only"),
                (3,(;extra=()->serendipity(22,41)),"complete cell families only"),
                (3,(;extra=()->serendipity(32,11)),"complete cell families only"))
            _,ids,parts=pair!(:tet,order;options...)
            before=snapshot()
            @test_throws message partition_brep(2,ids,parts)
            @test snapshot()==before
        end
    finally
        A.finalize()
    end
end

# Junction fixtures: tet1 shares face {1,2,3} with tet2 and {1,2,4} with tet3 —
# rim edge {1,2} closes a three-volume junction fan. The declared form splits
# the shared triangle {1,2,4} onto surfaces 30/31 and declares its edges as
# Curves 40-42 with Points 7-9 at its vertices.
const JCORNERS=Float64[0 0 1 0 -1 -0.5;0 0 0 1 -1 -1;0 1 0 0 0.2 0.2]
function junction_fixture!(;declared=false,fan=false)
    A.finalize();A.initialize();A.model.add("junction")
    A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
    if fan
        A.model.add_discrete_entity(2,30)
        A.model.add_discrete_entity(3,11,[30])
        fc=Float64[0 0 1 0 -1 0;0 0 0 1 0 -1;0 1 0 0 0 0]
        A.mesh.add_nodes(3,11,collect(1:6),vec(fc))
        A.mesh.add_elements_by_type(30,2,UInt64[601:608...],
            UInt64[1,4,3, 4,2,3, 1,5,4, 5,2,4, 1,6,5, 6,2,5, 1,3,6, 3,2,6])
        A.mesh.add_elements_by_type(11,4,UInt64[501:504...],
            UInt64[1,2,3,4, 1,2,4,5, 1,2,5,6, 1,2,6,3])
    else
        if declared
            for tag in (7,8,9);A.model.add_discrete_entity(0,tag);end
            A.model.add_discrete_entity(1,40,[7,8])
            A.model.add_discrete_entity(1,41,[8,9])
            A.model.add_discrete_entity(1,42,[9,7])
            A.model.add_discrete_entity(2,30,[-40,-41,-42])
            A.model.add_discrete_entity(2,31,[40,41,42])
            A.model.add_discrete_entity(3,11,[30,31])
            A.mesh.add_nodes(3,11,collect(1:6),vec(JCORNERS))
            A.mesh.add_elements_by_type(30,2,UInt64[601:605...],
                UInt64[1,4,3, 4,2,3, 1,5,2, 1,3,5, 5,3,2])
            A.mesh.add_elements_by_type(31,2,UInt64[606:608...],
                UInt64[1,6,4, 1,2,6, 6,2,4])
            A.mesh.add_elements_by_type(40,1,UInt64[701],UInt64[1,2])
            A.mesh.add_elements_by_type(41,1,UInt64[702],UInt64[2,4])
            A.mesh.add_elements_by_type(42,1,UInt64[703],UInt64[4,1])
            A.mesh.add_elements_by_type(7,15,UInt64[801],UInt64[1])
            A.mesh.add_elements_by_type(8,15,UInt64[802],UInt64[2])
            A.mesh.add_elements_by_type(9,15,UInt64[803],UInt64[4])
        else
            A.model.add_discrete_entity(2,30)
            A.model.add_discrete_entity(3,11,[30])
            A.mesh.add_nodes(3,11,collect(1:6),vec(JCORNERS))
            A.mesh.add_elements_by_type(30,2,UInt64[601:608...],
                UInt64[1,4,3, 4,2,3, 1,5,2, 1,3,5, 5,3,2, 1,6,4, 1,2,6, 6,2,4])
        end
        A.mesh.add_elements_by_type(11,4,UInt64[501:503...],
            UInt64[1,2,3,4, 1,3,2,5, 1,2,4,6])
    end
    A.mesh.generate(3);A.option("Mesh.PartitionCreateTopology",1)
end
junction_tags(;declared=false)=declared ?
    UInt64[601:608...;701:703...;801:803...;501:503...] :
    UInt64[601:608...;501:503...]
junction_parts(;declared=false)=declared ?
    Int32[1,1,2,2,2,3,3,3, 1,1,1, 1,1,1, 1,2,3] :
    Int32[1,1,2,2,2,3,3,3, 1,2,3]
bound_abs(dim,tag)=[abs(v) for (_,v) in A.model.get_boundary([(dim,tag)],false,true,false)]
# Same junction in complete second order: Tet10 volumes over Tri6 carriers —
# the emitted junction seam is a Line3 carrying the junction edge's mid node.
function p2_junction_fixture!()
    A.finalize();A.initialize();A.model.add("p2 junction")
    A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
    p=_HONodes()
    at(c)=map(tag->((0.,0.,0.),(0.,0.,1.),(1.,0.,0.),(0.,1.,0.),(-1.,-1.,0.2),(-0.5,-1.,0.2))[tag],c)
    volumes=[_ho_volume!(p,4,:tet,2,at(c)) for c in ((1,2,3,4),(1,3,2,5),(1,2,4,6))]
    s30=[_ho_facet!(p,:tri,2,at(c)) for c in
         ((1,4,3),(4,2,3),(1,5,2),(1,3,5),(5,3,2),(1,6,4),(1,2,6),(6,2,4))]
    A.model.add_discrete_entity(2,30)
    A.model.add_discrete_entity(3,11,[30])
    _ho_nodes!(p)
    A.mesh.add_elements_by_type(30,9,[601:608...],reduce(vcat,s30))
    A.mesh.add_elements_by_type(11,11,[501,502,503],reduce(vcat,volumes))
    A.mesh.generate(3)
    A.option("Mesh.PartitionCreateTopology",1)
    return p
end

@testset "partition junctions emit shared seams and junction points" begin
    try
        # Public Gmsh 4.15.2 emits one seam entity shared by every incident
        # interface on a junction edge plus dim-0 entities at seam-graph
        # junction vertices; the rim certificate only requires every incident
        # volume to contribute exactly two facets on the edge.
        junction_fixture!()
        partition_brep(3,junction_tags(),junction_parts())
        jpoints=sort!(collect(tag for (_,tag) in A.model.get_entities(0)
            if A.model.get_parent(0,tag)==(2,30)))
        @test length(jpoints)==2
        @test all(A.model.get_partitions(0,tag)==[1,2,3] for tag in jpoints)
        point_nodes=Set{UInt64}()
        for tag in jpoints
            _,nodes=family(0,tag,15);union!(point_nodes,vec(nodes))
        end
        @test point_nodes==Set(UInt64[1,2])
        jseam=only(tag for (_,tag) in A.model.get_entities(1)
            if length(A.model.get_partitions(1,tag))==3)
        @test A.model.get_parent(1,jseam)==(2,30)
        _,lines=family(1,jseam,1)
        @test Set(support(lines[:,column]) for column in axes(lines,2))==
            Set([Tuple(UInt64[1,2])])
        bounds=A.model.get_boundary([(1,jseam)],false,true,false)
        @test sort([abs(v) for (_,v) in bounds])==sort(jpoints)
        # Begin and end Point, unsigned as in Gmsh 4.15.2.
        @test length(bounds)==2 && all(v>0 for (_,v) in bounds)
        rims=sort!(collect(tag for (_,tag) in A.model.get_entities(1)
            if length(A.model.get_partitions(1,tag))==2))
        @test [A.model.get_partitions(1,tag) for tag in rims]==[[1,2],[1,3]]
        @test all(sort(bound_abs(1,tag))==sort(jpoints) for tag in rims)
        interfaces=sort!(collect(tag for (_,tag) in A.model.get_entities(2)
            if A.model.get_parent(2,tag)==(3,11)))
        @test length(interfaces)==2
        @test [A.model.get_partitions(2,tag) for tag in interfaces]==[[1,2],[1,3]]
        @test all(jseam in bound_abs(2,tag) for tag in interfaces)
        @test all(closed_region(tag) for (_,tag) in A.model.get_entities(3)
            if A.model.get_parent(3,tag)==(3,11))
        owned=A.mesh.get()
        @test Tessella.validate(owned).ok
        mktempdir() do directory
            for binary in (false,true)
                path=joinpath(directory,"junction-$(binary).msh")
                E.write_mixed_msh(path,owned;version=4.1,binary)
                imported=E.read_mixed_msh(path)
                @test records(imported)==records(owned)
                @test partition_records(imported)==partition_records(owned)
            end
        end
        A.mesh.unpartition()
        @test Set(A.model.get_entities())==Set([(2,30),(3,11)])
        # The four-volume fan has no exterior carriers on its junction edge —
        # the seam adopts the Region parent and the full partition membership.
        junction_fixture!(fan=true)
        partition_brep(4,UInt64[601:608...;501:504...],
            Int32[1,1,2,2,3,3,4,4,1,2,3,4])
        fseam=only(tag for (_,tag) in A.model.get_entities(1)
            if length(A.model.get_partitions(1,tag))==4)
        @test A.model.get_parent(1,fseam)==(3,11)
        fpoints=[tag for (_,tag) in A.model.get_entities(0)]
        @test length(fpoints)==2
        @test all(A.model.get_partitions(0,tag)==[1,2,3,4] for tag in fpoints)
        finterfaces=[tag for (_,tag) in A.model.get_entities(2)
            if A.model.get_parent(2,tag)==(3,11)]
        @test length(finterfaces)==4
        @test all(fseam in bound_abs(2,tag) for tag in finterfaces)
        @test Tessella.validate(A.mesh.get()).ok
        # A declared Curve can itself be the junction edge: every incident
        # interface binds it and its declared Point children serve as junctions.
        junction_fixture!(declared=true)
        partition_brep(3,junction_tags(declared=true),junction_parts(declared=true))
        @test Set(tag for (_,tag) in A.model.get_entities(0)
            if A.model.get_parent(0,tag)[1]==0)==Set([child(0,7),child(0,8),child(0,9)])
        @test A.model.get_partitions(0,child(0,7))==[1,2,3]
        @test A.model.get_partitions(0,child(0,9))==[1,3]
        jcurve=child(1,40)
        @test A.model.get_partitions(1,jcurve)==[1,2,3]
        dinterfaces=[tag for (_,tag) in A.model.get_entities(2)
            if A.model.get_parent(2,tag)==(3,11)]
        @test length(dinterfaces)==2
        @test all(jcurve in bound_abs(2,tag) for tag in dinterfaces)
        @test Tessella.validate(A.mesh.get()).ok
        A.mesh.unpartition()
        @test (0,7) in A.model.get_entities(0) && (1,40) in A.model.get_entities(1)
        # A second-order junction emits a Line3 junction seam carrying the
        # junction edge's actual mid node; junction points stay corner-only.
        p=p2_junction_fixture!()
        partition_brep(3,UInt64[501:503...;601:608...],
            Int32[1,2,3,1,1,2,2,2,3,3,3])
        pseam=only(tag for (_,tag) in A.model.get_entities(1)
            if length(A.model.get_partitions(1,tag))==3)
        types,_,pnodes=A.mesh.get_elements(1,pseam)
        @test types==Int32[8]
        seam_nodes=reshape(only(pnodes),3,1)
        @test support(seam_nodes[1:2])==Tuple(UInt64[1,2])
        @test seam_nodes[3]==_ho_uid(p,(0.,0.,0.5))
        @test length([tag for (_,tag) in A.model.get_entities(0)])==2
        @test Tessella.validate(A.mesh.get()).ok
        # Junction fixtures still reject atomically: an empty partition and a
        # Surface cell coinciding with a junction interface both hold.
        junction_fixture!()
        before=snapshot()
        caught=try
            partition_brep(4,junction_tags(),junction_parts());nothing
        catch error;error end
        @test caught isa ArgumentError && snapshot()==before
        junction_fixture!(declared=true)
        A.mesh.add_elements_by_type(31,2,UInt64[609],UInt64[1,2,4])
        A.mesh.generate(3)
        before=snapshot()
        coincident_parts=vcat(junction_parts(declared=true)[1:8],Int32(3),
                              junction_parts(declared=true)[9:end])
        caught=try
            partition_brep(3,UInt64[601:609...;701:703...;801:803...;501:503...],
                coincident_parts);nothing
        catch error;error end
        @test caught isa ArgumentError && snapshot()==before
    finally
        A.finalize()
    end
end

# Two Regions sharing a facet carried by declared Surface 30: T1=(1,2,3,4) in
# Region 11 and T2=(1,2,4,5) in Region 12 tile around node 5; surfaces 31-36
# close the exterior. With rim=true, declared Curves 40-42 and Points 1,2,4
# bound the shared surface.
function coincident_fixture!(;rim=false,one_sided=false)
    A.finalize();A.initialize();A.model.add("coincident")
    A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
    if rim
        for tag in (1,2,4);A.model.add_discrete_entity(0,tag);end
        A.model.add_discrete_entity(1,40,[1,2]);A.model.add_discrete_entity(1,41,[2,4])
        A.model.add_discrete_entity(1,42,[4,1])
        A.model.add_discrete_entity(2,30,[40,41,42])
    else
        A.model.add_discrete_entity(2,30)
    end
    for tag in 31:36;A.model.add_discrete_entity(2,tag);end
    A.model.add_discrete_entity(3,11,[30,31,32,33])
    A.model.add_discrete_entity(3,12,one_sided ? [34,35,36] : [-30,34,35,36])
    coords=[0. 1. 0. 0. .5;0. 0. 1. 0. -.5;0. 0. 0. 1. .2]
    A.mesh.add_nodes(3,11,1:5,vec(coords))
    A.mesh.add_elements_by_type(30,2,[601],[1,2,4])
    A.mesh.add_elements_by_type(31,2,[602],[1,3,2])
    A.mesh.add_elements_by_type(32,2,[603],[1,4,3])
    A.mesh.add_elements_by_type(33,2,[604],[4,2,3])
    A.mesh.add_elements_by_type(34,2,[605],[1,2,5])
    A.mesh.add_elements_by_type(35,2,[606],[1,5,4])
    A.mesh.add_elements_by_type(36,2,[607],[5,2,4])
    if rim
        for (tag,uid,edge) in ((40,701,[1,2]),(41,702,[2,4]),(42,703,[4,1]))
            A.mesh.add_elements_by_type(tag,1,[uid],edge)
        end
        for (tag,uid,node) in ((1,801,[1]),(2,802,[2]),(4,804,[4]))
            A.mesh.add_elements_by_type(tag,15,[uid],node)
        end
    end
    A.mesh.add_elements_by_type(11,4,[501],[1,2,3,4])
    A.mesh.add_elements_by_type(12,4,[502],[1,2,4,5])
    A.mesh.generate(3)
    A.option("Mesh.PartitionCreateTopology",1)
end
coincident_tags(;rim=false)=rim ? UInt64[601:607...;701:703...;801;802;804;501;502] :
    UInt64[601:607...;501;502]
coincident_parts(;rim=false)=rim ?
    Int32[1,1,1,1,2,2,2,1,1,1,1,1,1,1,2] : Int32[1,1,1,1,2,2,2,1,2]

@testset "coincident Surface partition keeps one cell with merged membership" begin
    try
        # A declared Surface cell on a cross-part facet already carries the
        # interface role: its partition child keeps the cell, merges the
        # incident partition membership and binds both Region children with
        # opposite signs. No duplicate interface entity or cell is emitted —
        # validate's duplicate-cell certificate stays intact.
        coincident_fixture!();original=A.mesh.get_elements()
        partition_brep(2,coincident_tags(),coincident_parts())
        @test A.model.get_number_of_partitions()==2
        shared=child(2,30)
        @test A.model.get_partitions(2,shared)==[1,2]
        @test family(2,shared,2)==(UInt64[601],reshape(UInt64[1,2,4],3,1))
        region1=only(tag for (_,tag) in A.model.get_entities(3)
            if A.model.get_parent(3,tag)==(3,11))
        region2=only(tag for (_,tag) in A.model.get_entities(3)
            if A.model.get_parent(3,tag)==(3,12))
        bound1=Set(A.model.get_boundary([(3,region1)],false,true,false))
        bound2=Set(A.model.get_boundary([(3,region2)],false,true,false))
        @test (2,shared) in bound1 && (2,-shared) in bound2
        @test closed_region(region1) && closed_region(region2)
        # No generated interface entity: every dim-2 entity is an original
        # surface child; no seam entities exist without real interfaces.
        @test isempty(A.model.get_entities(1))
        @test isempty([tag for (_,tag) in A.model.get_entities(2)
            if A.model.get_parent(2,tag)[1]==3])
        owned=A.mesh.get()
        @test Tessella.validate(owned).ok
        mktempdir() do directory
            for binary in (false,true)
                path=joinpath(directory,"coincident-$(binary).msh")
                E.write_mixed_msh(path,owned;version=4.1,binary)
                imported=E.read_mixed_msh(path)
                @test records(imported)==records(owned)
                @test partition_records(imported)==partition_records(owned)
            end
        end
        A.mesh.unpartition()
        @test A.mesh.get_elements()==original
        @test Set(A.model.get_entities())==Set([(2,s) for s in 30:36] ∪ [(3,11),(3,12)])
        # Declared Curves and Points on the coincident rim: the shared child
        # binds the declared Curve children, which merge the same [1,2]
        # membership their rim carriers imply.
        coincident_fixture!(rim=true)
        partition_brep(2,coincident_tags(rim=true),coincident_parts(rim=true))
        rshared=child(2,30)
        @test A.model.get_partitions(2,rshared)==[1,2]
        rcurves=[child(1,c) for c in 40:42]
        @test Set(A.model.get_boundary([(2,rshared)],false,true,false))==
            Set([(1,c) for c in rcurves])
        @test all(A.model.get_partitions(1,c)==[1,2] for c in rcurves)
        rpoints=[child(0,p) for p in (1,2,4)]
        @test all(length(A.model.get_partitions(0,p))==2 for p in rpoints)
        @test Tessella.validate(A.mesh.get()).ok
        A.mesh.unpartition()
        @test (1,40) in A.model.get_entities(1) && (0,1) in A.model.get_entities(0)
        # One-sided declaration still rejects atomically at coverage: the
        # shared facet must be covered by each Region's declared boundary.
        coincident_fixture!(one_sided=true)
        before=snapshot()
        caught=try
            partition_brep(2,coincident_tags(),coincident_parts());nothing
        catch error;error end
        @test caught isa ArgumentError &&
            occursin("omits Region facets",sprint(showerror,caught))
        @test snapshot()==before
    finally
        A.finalize()
    end
end

# Discrete prism: slave Surface 32 is the translated master Surface 31. All six
# boundary vertices carry Surface UV parameters so the fixture exercises both
# periodic-link and parametric-node transport at once.
function periodic_prism_fixture!()
    A.finalize();A.initialize();A.model.add("periodic prism")
    A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
    for tag in 31:35
        A.model.add_discrete_entity(2,tag)
    end
    A.model.add_discrete_entity(3,11,[31,32,33,34,35])
    A.mesh.add_nodes(2,31,[11,12,13],[0.,0.,0., 1.,0.,0., 0.,1.,0.],
        [0.,0., 1.,0., 0.,1.])
    A.mesh.add_nodes(2,32,[14,15,16],[0.,0.,1., 1.,0.,1., 0.,1.,1.],
        [0.,0., 1.,0., 0.,1.])
    A.mesh.add_elements_by_type(31,2,[631],[11,13,12])
    A.mesh.add_elements_by_type(32,2,[632],[14,15,16])
    A.mesh.add_elements_by_type(33,2,[633,634],[11,12,15, 11,15,14])
    A.mesh.add_elements_by_type(34,2,[635,636],[13,11,16, 11,14,16])
    A.mesh.add_elements_by_type(35,2,[637,638],[12,13,16, 12,16,15])
    A.mesh.add_elements_by_type(11,4,[501,502,503],
        [11,12,13,16, 11,12,16,15, 11,14,15,16])
    A.mesh.generate(3)
    A.option("Mesh.PartitionCreateTopology",1)
end

@testset "periodic links and parametric nodes survive lower BRep partition" begin
    try
        periodic_prism_fixture!()
        # MSH round-trip imports an actual `$Periodic` link slave 32 -> master 31.
        # The file keeps the surface parameters only with Mesh.SaveParametric.
        A.OPTIONS["Mesh.SaveParametric"]=1.0
        path=joinpath(mktempdir(),"prism.msh");A.write(path)
        section=["\$Periodic","1","2 32 31","16",
            "1.0 0.0 0.0 0.0 0.0 1.0 0.0 0.0 0.0 0.0 1.0 -1.0 0.0 0.0 0.0 1.0",
            "3","14 11","15 12","16 13","\$EndPeriodic"]
        lines=readlines(path);append!(lines,section);write(path,join(lines,"\n")*"\n")
        A.model.add("imported periodic prism");A.open(path);rm(path)
        cached=A._cached_mesh_locked("test")
        @test length(cached.periodic_links)==1
        link=only(cached.periodic_links)
        @test (link.dim,link.slave_entity,link.master_entity)==(2,32,31)
        slave_nodes=copy(link.slave_nodes);master_nodes=copy(link.master_nodes)
        @test length(slave_nodes)==3 && link.affine!==nothing
        @test count(!isnothing,cached.entity_data.node_parametric)==6
        # Surface cells follow their carrier Tet4; Tet 502 gets part 2.
        partition_brep(2,[631:638...,501,502,503],
            Int32[1,1,2,1,1,1,1,2,1,2,1])
        cached=A._cached_mesh_locked("test")
        # Periodic links stay bound to the original entities (Gmsh convention):
        # the slave/master parents persist alongside their partition children.
        @test length(cached.periodic_links)==1
        link=only(cached.periodic_links)
        @test (link.dim,link.slave_entity,link.master_entity)==(2,32,31)
        @test link.slave_nodes==slave_nodes && link.master_nodes==master_nodes
        @test link.affine!==nothing
        @test cached.partition_data.num_partitions==2
        @test Tessella.validate(cached).ok
        # Parametric rows keep their UVs and reclassify to same-parent children.
        data=cached.entity_data
        @test count(!isnothing,data.node_parametric)==6
        for row in 1:6
            parameters=data.node_parametric[row]
            @test parameters!==nothing && length(parameters)==data.node_entities[row][1]
            entity=data.node_entities[row]
            @test A.model.get_parent(entity[1],entity[2])==(2,row<=3 ? 31 : 32)
        end
        # `$Periodic` round-trips through the partitioned file.
        part=joinpath(mktempdir(),"prism-partitioned.msh");A.write(part)
        @test occursin("\$Periodic",read(part,String))
        A.model.add("partitioned periodic reread");A.open(part);rm(part)
        reread=A._cached_mesh_locked("test")
        @test length(reread.periodic_links)==1 &&
            reread.partition_data.num_partitions==2 &&
            Tessella.validate(reread).ok
        # Unpartition rebuilds the link against surviving node rows.
        A.mesh.unpartition()
        restored=A._cached_mesh_locked("test")
        @test restored.partition_data===nothing
        @test length(restored.periodic_links)==1 &&
            length(only(restored.periodic_links).slave_nodes)==3
        @test count(!isnothing,restored.entity_data.node_parametric)==6
    finally
        A.finalize()
    end
end

# `General.NumThreads` requests parallel workers for the O(cells) extraction
# stages in both partition producers; `Threads.@threads` caps actual
# concurrency at the runtime pool. Every parallel stage writes disjoint
# per-index slots and merges serially in traversal order, so any worker count
# must produce the identical partitioned mesh.
function bare_tet_fixture!()
    A.finalize();A.initialize();A.model.add("bare tets")
    A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
    A.model.add_discrete_entity(3,11);A.model.add_discrete_entity(3,22)
    A.mesh.add_nodes(3,11,[11,12,13,14,15],
        [0.,0.,0., 1.,0.,0., 0.,1.,0., 0.,0.,1., 0.,0.,-1.])
    A.mesh.add_elements_by_type(11,4,[501],[11,12,13,14])
    A.mesh.add_elements_by_type(22,4,[502],[11,13,12,15])
    A.mesh.generate(3)
    A.option("Mesh.PartitionCreateTopology",1)
    A.option("Mesh.PartitionCreateGhostCells",1)
end

@testset "parallel partition production stays deterministic" begin
    try
        last_line=fixture!()
        A.option("Mesh.PartitionCreateGhostCells",1)
        A.option("General.NumThreads",1)
        partition!(last_line)
        serial=A._cached_mesh_locked("test")
        @test Tessella.validate(serial).ok
        serial_records=partition_records(serial)
        serial_path=joinpath(mktempdir(),"serial.msh");A.write(serial_path)
        serial_bytes=read(serial_path);rm(serial_path)
        last_line=fixture!()
        A.option("Mesh.PartitionCreateGhostCells",1)
        A.option("General.NumThreads",3)
        partition!(last_line)
        threaded=A._cached_mesh_locked("test")
        @test Tessella.validate(threaded).ok
        @test partition_records(threaded)==serial_records
        threaded_path=joinpath(mktempdir(),"threaded.msh");A.write(threaded_path)
        @test read(threaded_path)==serial_bytes;rm(threaded_path)
        @test A.model.get_number_of_partitions()==2 &&
            !isempty(threaded.partition_data.ghost_elements)
        # The bare Tet4 producer follows the same determinism rule.
        bare_tet_fixture!()
        A.option("General.NumThreads",1)
        partition_brep(2,[501,502],Int32[1,2])
        bare_one=joinpath(mktempdir(),"bare-serial.msh");A.write(bare_one)
        one=A._cached_mesh_locked("test")
        @test Tessella.validate(one).ok
        bare_bytes=read(bare_one);rm(bare_one)
        bare_tet_fixture!()
        A.option("General.NumThreads",4)
        partition_brep(2,[501,502],Int32[1,2])
        bare_two=joinpath(mktempdir(),"bare-threaded.msh");A.write(bare_two)
        two=A._cached_mesh_locked("test")
        @test Tessella.validate(two).ok
        @test read(bare_two)==bare_bytes;rm(bare_two)
        @test two.partition_data.num_partitions==2 &&
            length(two.partition_data.ghost_elements)==2
    finally
        A.option("General.NumThreads",1)
        A.finalize()
    end
end
end
