module SurfaceConstructorReceiptTests
using Tessella,Test
const M=Tessella.Model
const E=Tessella.Elements
using Tessella.MeshTypes: Mesh
coords=Float64[0 1 1 0;0 0 1 1;0 0 0 0]
uv=Union{Nothing,E.NodeParameter}[[0.,0.],[1.,0.],[1.,1.],[0.,1.]]
tags=UInt64[10,20,30,40];owners=fill((2,Int32(7)),4)
cells=Int32[1 1;2 3;3 4]
metadata=E._native_mixed_entity_data(Dict{Tuple{Int,Int},E.MixedEntity}();
    node_entities=owners,node_parametric=uv,external_node_tags=tags,
    block_entities=[Int32[7,7]],external_element_tags=[UInt64[101,102]])
actual=E.MixedMesh(coords,[E.ElementBlock(2,cells)];entity_data=metadata,
    elementary_entities=[Int32[7,7]])
constructor=Mesh(copy(coords);tris=cells[[1,3,2],:])
production=M._ModelSurfaceProduction(Mesh(copy(coords);tris=copy(cells)),
    tags,owners,uv,falses(4),UInt64(40),UInt64[101,102],UInt64(102),
    Int32[1,2,3,4],constructor)
@testset "operation-owned Surface constructor receipt" begin
    receipt=M._model_surface_constructor_input(production,actual,"test")
    @test receipt.blocks[1].nodes==constructor.tris
    @test reinterpret(UInt64,vec(receipt.coords))==reinterpret(UInt64,vec(actual.coords))
    @test receipt.entity_data.node_entities==actual.entity_data.node_entities
    @test receipt.entity_data.node_parametric==actual.entity_data.node_parametric
    @test receipt.entity_data.external_node_tags==actual.entity_data.external_node_tags
    @test receipt.entity_data.external_element_tags==actual.entity_data.external_element_tags
    authority=M._model_mesh_authority(actual,[(2,7)])
    @test isempty(authority.surface_constructor_inputs)
    bound=M._model_mesh_with_surface_constructor_inputs(authority,Dict((2,Int32(7))=>receipt))
    @test bound.mesh===authority.mesh
    @test only(values(bound.surface_constructor_inputs))===receipt
    @test only(values(M._model_mesh_with_producer_rows(bound,bound.producer_rows).surface_constructor_inputs))===receipt
    @test_throws ArgumentError M._model_mesh_with_surface_constructor_inputs(authority,
        Dict((2,Int32(8))=>receipt))
    for mutation in (:xyz,:uv,:owner,:node_uid,:cell_uid,:cell_owner,:physical,:support)
        broken=deepcopy(receipt)
        if mutation===:xyz;broken.coords[1,1]=nextfloat(broken.coords[1,1])
        elseif mutation===:uv;uv=broken.entity_data.node_parametric[1];broken.entity_data.node_parametric[1]=[nextfloat(0.),uv[2]]
        elseif mutation===:owner;broken.entity_data.node_entities[1]=(1,Int32(7))
        elseif mutation===:node_uid;broken.entity_data.external_node_tags[1]=UInt64(11)
        elseif mutation===:cell_uid;broken.entity_data.external_element_tags[1][2]=UInt64(101)
        elseif mutation===:cell_owner;broken.entity_data.block_entities[1][1]=Int32(8)
        elseif mutation===:physical;broken.blocks[1].tags[1]=Int32(9)
        else;broken.blocks[1].nodes[2,1]=Int32(4)
        end
        @test_throws ArgumentError M._model_mesh_with_surface_constructor_inputs(authority,
            Dict((2,Int32(7))=>broken))
    end
    permutation=[4,3,2,1];inverse=Int32[4,3,2,1]
    remapped=M._ModelSurfaceProduction(production.mesh,
        tags[permutation],owners[permutation],uv[permutation],falses(4),UInt64(40),
        UInt64[101,102],UInt64(102),Int32[1,2,3,4],
        Mesh(coords[:,permutation];tris=inverse[constructor.tris]))
    reordered=M._model_surface_constructor_input(remapped,actual,"test")
    @test reordered.blocks[1].nodes==receipt.blocks[1].nodes
    @test reordered.coords==receipt.coords
    @test actual.blocks[1].nodes==cells
    @test actual.entity_data.external_element_tags==[UInt64[101,102]]
end

function owned_actual(;node_uid=UInt64(40),support=Int32[1 1;2 3;3 4],
        cell_uids=UInt64[201,202],point_shift=0.0)
    coordinates=Float64[0 1 1 0 .25;0 0 1 1 .25;0 0 0 0 0]
    coordinates[1,1]+=point_shift
    metadata=E._native_mixed_entity_data(Dict{Tuple{Int,Int},E.MixedEntity}();
        node_entities=fill((2,Int32(7)),5),
        node_parametric=Union{Nothing,Vector{Float64}}[[0.,0.],[1.,0.],[1.,1.],[0.,1.],[.25,.25]],
        external_node_tags=UInt64[10,20,30,node_uid,999],
        block_entities=[Int32[7,7]],external_element_tags=[cell_uids])
    E.MixedMesh(coordinates,[E.ElementBlock(2,support)];entity_data=metadata,
        elementary_entities=[Int32[7,7]])
end
@testset "Surface first-order transition retains only the verified producer receipt" begin
    original=owned_actual(cell_uids=UInt64[101,102])
    old=M._model_mesh_authority(original,[(2,7)])
    old=M._model_mesh_with_producer_rows(old,Dict((2,Int32(7))=>Int32[1,2,3,4]))
    actual=M._model_mesh_product(old,2,7;caller="transition test",producer_order=true)
    receipt=deepcopy(actual)
    old=M._model_mesh_with_surface_constructor_inputs(old,Dict((2,Int32(7))=>receipt))
    current=M._model_mesh_authority(owned_actual(),[(2,7)])
    mapping=Dict(UInt64(101)=>UInt64(201),UInt64(102)=>UInt64(202))
    before=deepcopy(current.mesh)
    rebound=M._model_mesh_first_order_surface_constructor_inputs(old,current,mapping)
    result=rebound[(2,Int32(7))]
    @test result.entity_data.external_node_tags==UInt64[10,20,30,40]
    @test result.entity_data.external_element_tags==[UInt64[201,202]]
    @test current.mesh.entity_data.external_node_tags==UInt64[10,20,30,40,999]
    @test current.mesh.coords==before.coords
    @test current.mesh.blocks[1].nodes==before.blocks[1].nodes
    @test isempty(current.producer_rows)
    @test old.surface_constructor_inputs[(2,Int32(7))]===receipt
    @test receipt.entity_data.external_element_tags==[UInt64[101,102]]
    @test_throws ArgumentError M._model_mesh_with_surface_constructor_inputs(current,
        Dict((2,Int32(7))=>result))
    for bad in (owned_actual(node_uid=UInt64(41)),
                owned_actual(support=Int32[1 1;2 3;3 5]),
                owned_actual(cell_uids=UInt64[201,203]),
                owned_actual(point_shift=nextfloat(0.0)))
        authority=M._model_mesh_authority(bad,[(2,7)])
        @test_throws ArgumentError M._model_mesh_first_order_surface_constructor_inputs(old,authority,mapping)
    end
    @test_throws ArgumentError M._model_mesh_first_order_surface_constructor_inputs(old,current,
        Dict(UInt64(101)=>UInt64(201)))
    @test_throws ArgumentError M._model_mesh_first_order_surface_constructor_inputs(old,current,
        Dict(UInt64(101)=>UInt64(201),UInt64(102)=>UInt64(201)))
    incomplete=deepcopy(old)
    incomplete.producer_rows[(2,Int32(7))]=Int32[1,2,3]
    @test_throws ArgumentError M._model_mesh_first_order_surface_constructor_inputs(incomplete,current,mapping)
end

@testset "Curve source keeps unused owned rows separate from its producer chain" begin
    model=M.GeoModel();model.curves[1]=(1,2)
    metadata=E._native_mixed_entity_data(Dict{Tuple{Int,Int},E.MixedEntity}();
        node_entities=[(0,Int32(1)),(0,Int32(2)),(1,Int32(1)),(1,Int32(1))],
        node_parametric=Union{Nothing,Vector{Float64}}[nothing,nothing,[.5],[.25]],
        external_node_tags=UInt64[1,2,5,999],block_entities=[Int32[1,1]],
        external_element_tags=[UInt64[1,2]])
    mesh=E.MixedMesh(Float64[0 1 .5 .25;0 0 0 0;0 0 0 0],
        [E.ElementBlock(1,Int32[1 3;3 2])];entity_data=metadata,
        elementary_entities=[Int32[1,1]])
    authority=M._model_mesh_authority(mesh,[(1,1)])
    authority=M._model_mesh_with_producer_rows(authority,
        Dict((1,Int32(1))=>Int32[1,3,2]))
    bound=M._model_mesh_curve_births(authority,model,1,"curve source")
    full=M._model_mesh_curve_births(authority,model,1,"curve source";
        used_only=true,producer_order=false)
    @test !(UInt64(999) in bound.mesh.entity_data.external_node_tags)
    @test UInt64(999) in full.mesh.entity_data.external_node_tags
    @test full.mesh.entity_data.external_node_tags[full.rows]==
          bound.mesh.entity_data.external_node_tags[bound.rows]
    @test_throws ArgumentError M._model_mesh_curve_births(authority,model,1,"curve source";
        producer_order=false)
    points,tags,orphans,orphan_tags=M._extrude_curve_source(model,1,authority,"curve source")
    @test tags==UInt64[1,5,2]
    @test orphans==[(.25,0.,0.)]
    @test orphan_tags==UInt64[999]
end

# Rebinding an authority to a replaced mesh kept only the last receipt that
# validated: each validation replaced the whole receipt table. A null edit of
# one Point node (its own coordinates written back) then left five of a
# recombined box's six Surfaces without receipts, and generate(3) threw
# "hybrid boundary lacks its owned Surface constructor vector".
@testset "rebinding an authority retains every receipt that still validates" begin
    api=Tessella.API
    function recombined_box()
        api.initialize()
        api.model.occ.add_box(0,0,0,1,1,1)
        api.model.occ.synchronize()
        api.option("Mesh.MeshSizeMax",0.3)
        api.option("Mesh.RecombineAll",1)
        api.mesh.generate(2)
        return api.CURRENT[].meshing.mesh_authority
    end
    counts()=begin
        types,tags,_=api.mesh.get_elements()
        Dict(type=>length(cells) for (type,cells) in zip(types,tags))
    end
    try
        authority=recombined_box()
        owners=sort!(collect(keys(authority.surface_constructor_inputs)))
        @test owners==[(2,Int32(surface)) for surface in 1:6]
        rebound=M._model_mesh_rebind_authority(authority,authority.mesh)
        @test sort!(collect(keys(rebound.surface_constructor_inputs)))==owners
        @test all(owner->rebound.surface_constructor_inputs[owner]===
            authority.surface_constructor_inputs[owner],owners)
        api.mesh.generate(3)
        expected=counts()
        recombined_box()
        node,coordinates,parameters=api.mesh.get_nodes(0,1)
        api.mesh.set_node(only(node),coordinates,parameters)
        @test sort!(collect(keys(api.CURRENT[].meshing.mesh_authority.surface_constructor_inputs)))==owners
        api.mesh.generate(3)
        @test counts()==expected
    finally
        api.finalize()
    end
end

# The `actual` above with Surface node 30 moved by `shift` (x) and
# `uv_shift` (parameters), and with one identity optionally changed.
function moved_actual(;shift=0.0,uv_shift=0.0,owner=(2,Int32(7)),node_uid=UInt64(30),
        cell_uids=UInt64[101,102],cell_owner=Int32(7),physical=Int32(0),support=cells)
    moved=copy(coords);moved[1,3]+=shift
    entities=Dict{Tuple{Int,Int},E.MixedEntity}()
    physical==0 || (entities[(2,7)]=E.MixedEntity(2,7,[0.,0.,0.,2.,2.,0.];physical_tags=[physical]))
    cell_owner==7 || (entities[(2,Int(cell_owner))]=E.MixedEntity(2,Int(cell_owner),[0.,0.,0.,2.,2.,0.]))
    metadata=E._native_mixed_entity_data(entities;
        node_entities=[(2,Int32(7)),(2,Int32(7)),owner,(2,Int32(7))],
        node_parametric=Union{Nothing,E.NodeParameter}[[0.,0.],[1.,0.],
            owner[1]==2 ? [1.,1.] .+ uv_shift : nothing,[0.,1.]],
        external_node_tags=UInt64[10,20,node_uid,40],
        block_entities=[Int32[7,cell_owner]],external_element_tags=[cell_uids])
    E.MixedMesh(moved,[E.ElementBlock(2,support,fill(physical,2))];entity_data=metadata,
        elementary_entities=[Int32[7,cell_owner]])
end
# Rebinding an authority to a mesh in which a bound node had only moved (new
# coordinates or parameters, every identity kept) dropped the node's Surface
# receipt, because a receipt's node coordinates are compared bitwise.
@testset "rebinding carries a receipt over its moved bound nodes" begin
    receipt=M._model_surface_constructor_input(production,actual,"test")
    owner=(2,Int32(7))
    bound=M._model_mesh_with_surface_constructor_inputs(M._model_mesh_authority(actual,[(2,7)]),
        Dict(owner=>receipt))
    original=deepcopy(receipt)
    @test M._model_mesh_rebind_authority(bound,moved_actual()).surface_constructor_inputs[owner]===receipt
    for (shift,uv_shift) in ((0.25,0.0),(0.0,0.125),(0.25,0.125))
        moved=moved_actual(;shift,uv_shift)
        carried=get(M._model_mesh_rebind_authority(bound,moved).surface_constructor_inputs,owner,nothing)
        @test carried!==nothing
        carried===nothing && continue
        # The moved node's values come from the edited mesh; the producer's
        # cell order, winding and labels stay those of the receipt.
        @test reinterpret(UInt64,vec(carried.coords))==reinterpret(UInt64,vec(moved.coords))
        @test isequal(carried.entity_data.node_parametric,moved.entity_data.node_parametric)
        @test carried.blocks[1].nodes==receipt.blocks[1].nodes==constructor.tris
        @test carried.blocks[1].tags==receipt.blocks[1].tags
        @test carried.entity_data.external_node_tags==receipt.entity_data.external_node_tags
        @test carried.entity_data.node_entities==receipt.entity_data.node_entities
        @test carried.entity_data.external_element_tags==receipt.entity_data.external_element_tags
        @test carried.entity_data.block_entities==receipt.entity_data.block_entities
        @test M._model_mesh_with_surface_constructor_inputs(M._model_mesh_authority(moved,[(2,7)]),
            Dict(owner=>carried)).surface_constructor_inputs[owner]===carried
        @test reinterpret(UInt64,vec(receipt.coords))==reinterpret(UInt64,vec(original.coords))
        @test isequal(receipt.entity_data.node_parametric,original.entity_data.node_parametric)
    end
    # Any change beyond bound coordinates and parameters still drops it.
    for changed in (moved_actual(shift=0.25,owner=(1,Int32(7))),
                    moved_actual(shift=0.25,node_uid=UInt64(31)),
                    moved_actual(shift=0.25,cell_uids=UInt64[101,103]),
                    moved_actual(shift=0.25,cell_owner=Int32(8)),
                    moved_actual(shift=0.25,physical=Int32(9)),
                    moved_actual(shift=0.25,support=Int32[1 2;2 3;4 4]),
                    moved_actual(owner=(1,Int32(7))),
                    moved_actual(support=Int32[1 2;2 3;4 4]))
        authority=M._model_mesh_authority(changed,[(2,7)])
        @test M._model_mesh_rebound_surface_constructor(authority,owner,receipt)===nothing
        # This hand-made carrier keeps its own cell tags: a full rebind is
        # checked for the changes that keep the physical groups.
        any(!iszero,changed.blocks[1].tags) && continue
        @test !haskey(M._model_mesh_rebind_authority(bound,changed).surface_constructor_inputs,owner)
    end
end

# Moving one node of a recombined box Surface with API `set_node` dropped the
# receipt of every Surface holding it, and generate(3) then threw "hybrid
# boundary lacks its owned Surface constructor vector". Gmsh 4.15.2 meshes the
# moved boundary for each of these edits: {1:72, 3:268, 4:1695, 7:268, 15:8}.
@testset "a moved recombined Surface node keeps its receipts and meshes the Volume" begin
    api=Tessella.API
    function recombined_box()
        api.initialize()
        api.model.occ.add_box(0,0,0,1,1,1)
        api.model.occ.synchronize()
        api.option("Mesh.MeshSizeMax",0.3)
        api.option("Mesh.RecombineAll",1)
        api.mesh.generate(2)
        return api.CURRENT[].meshing.mesh_authority
    end
    counts()=begin
        types,tags,_=api.mesh.get_elements()
        Dict(Int(type)=>length(cells) for (type,cells) in zip(types,tags))
    end
    owners=[(2,Int32(surface)) for surface in 1:6]
    try
        # (entity dimension, coordinate shift, parameter shift): a Surface node
        # moved in its plane, a parameter-only edit, a Curve node, a corner.
        for (dimension,shift,uv_shift) in ((2,[0.0,1e-3,1e-3],0.0),(2,zeros(3),1e-3),
                                          (1,[1e-3,1e-3,0.0],0.0),(0,fill(1e-3,3),0.0))
            before=recombined_box().surface_constructor_inputs
            surface=counts()
            nodes,coordinates,parameters=api.mesh.get_nodes(dimension,1)
            node=UInt64(nodes[1]);target=coordinates[1:3] .+ shift
            uv=dimension==0 ? Float64[] : parameters[1:dimension] .+ uv_shift
            api.mesh.set_node(node,target,uv)
            after=api.CURRENT[].meshing.mesh_authority.surface_constructor_inputs
            @test sort!(collect(keys(after)))==owners
            holders=0
            for owner in owners
                haskey(after,owner) || continue
                receipt=after[owner];old=before[owner]
                @test [block.nodes for block in receipt.blocks]==[block.nodes for block in old.blocks]
                @test receipt.entity_data.external_element_tags==old.entity_data.external_element_tags
                @test receipt.entity_data.external_node_tags==old.entity_data.external_node_tags
                row=findfirst(==(node),receipt.entity_data.external_node_tags)
                if row===nothing
                    @test receipt===old
                    continue
                end
                holders+=1
                @test receipt.coords[:,row]==target
                dimension==2 && @test receipt.entity_data.node_parametric[row]==uv
            end
            @test holders==(dimension==2 ? 1 : dimension==1 ? 2 : 3)
            api.mesh.generate(3)
            # The boundary is kept, with one Pyramid on each Quad.
            result=counts()
            @test all(type->get(result,type,0)==get(surface,type,0),(1,3,15))
            @test get(result,7,0)==get(surface,3,0)>0
            @test get(result,4,0)>0
            if Sys.iswindows() && Sys.ARCH===:x86_64
                @test result==Dict(1=>72,3=>268,4=>1695,7=>268,15=>8)
            end
            moved,_,_,_=api.mesh.get_node(node)
            @test moved==target
            _,_,volume_nodes=api.mesh.get_elements(3)
            @test any(cells->node in cells,volume_nodes)
        end
        # A changed cell set is not a move: the edited Surface loses its receipt.
        recombined_box()
        _,tags,_=api.mesh.get_elements(2,1)
        api.mesh.remove_elements(2,1,[tags[1][1]])
        @test sort!(collect(keys(api.CURRENT[].meshing.mesh_authority.surface_constructor_inputs)))==
            owners[2:end]
    finally
        api.finalize()
    end
end

# Reversing Surface cells changes their winding and nothing else, as Gmsh's
# reverseElements reverses each MElement in place in its face vector. The
# receipts stay bound (a binding compares cell supports), and the hybrid
# Volume reads each Quad's winding from the actual mesh. Gmsh 4.15.2 meshes
# the reversed recombined boxes: 1695 tetrahedra with one reversed Quad of
# Surface 1, 1686 with all of Surface 1 reversed, 268 Pyramids in both.
@testset "reversed recombined Surface cells keep their receipts and mesh the Volume" begin
    api=Tessella.API
    try
        for whole in (false,true)
            api.initialize()
            api.model.occ.add_box(0,0,0,1,1,1)
            api.model.occ.synchronize()
            api.option("Mesh.MeshSizeMax",0.3)
            api.option("Mesh.RecombineAll",1)
            api.mesh.generate(2)
            before=copy(api.CURRENT[].meshing.mesh_authority.surface_constructor_inputs)
            _,tags,_=api.mesh.get_elements(2,1)
            whole ? api.mesh.reverse([(2,1)]) : api.mesh.reverse_elements([tags[1][1]])
            after=api.CURRENT[].meshing.mesh_authority.surface_constructor_inputs
            @test length(before)==6 && keys(after)==keys(before) &&
                all(owner->after[owner]===before[owner],keys(before))
            types,cells,_=api.mesh.get_elements(2)
            quads=sum(length(list) for (type,list) in zip(types,cells) if type==3;init=0)
            api.mesh.generate(3)
            types,cells,_=api.mesh.get_elements(3)
            result=Dict(Int(type)=>length(list) for (type,list) in zip(types,cells))
            @test keys(result)==Set([4,7]) && result[7]==quads>0
            if Sys.iswindows() && Sys.ARCH===:x86_64
                @test result==Dict(4=>whole ? 1686 : 1695,7=>268)
            end
            @test Tessella.validate(api.mesh.get()).ok
        end
    finally
        api.finalize()
    end
end

# Rebinding the geometry carrier to an edited mesh built a table of every cell
# with a view of its nodes, a node vector per carrier cell, and three slices
# per node: 286,791 heap objects (26 MB) for a 13,885-node tetrahedral box
# with one moved node, almost all of the rebind's. A carrier without cell
# labels also sorted each cell key through a boxed closure: 29 million
# objects and 5 s. Both now allocate per block, and the keys nothing.
@testset "rebinding the geometry carrier allocates per block, not per cell" begin
    api=Tessella.API
    try
        api.initialize()
        api.option("General.Terminal",0)
        api.model.occ.add_box(0,0,0,1,1,1)
        api.model.occ.synchronize()
        api.option("Mesh.MeshSizeMax",0.1)
        api.mesh.generate(3)
        authority=api.CURRENT[].meshing.mesh_authority
        moved=deepcopy(authority.mesh);moved.coords[2,end]+=1e-6
        unlabeled=M._ModelMeshAuthority(authority.mesh,authority.products,authority.done,
            authority.private_rank,authority.native_inputs,authority.carrier,authority.carrier_rows,
            authority.producer_rows,Vector{Union{Nothing,UInt64}}[],authority.surface_constructor_inputs)
        @test authority.carrier isa Mesh && !isempty(authority.carrier_cells)
        for previous in (authority,unlabeled)
            carrier,rows=M._model_mesh_rebound_carrier(previous,moved)
            # The same cells over the same rows; the moved node's coordinates.
            @test carrier isa Mesh && rows==previous.carrier_rows
            @test (carrier.segs,carrier.tris,carrier.tets)==
                (previous.carrier.segs,previous.carrier.tris,previous.carrier.tets)
            @test carrier.coords==moved.coords[:,rows]
            if Base.JLOptions().compile_enabled!=3 && Base.JLOptions().code_coverage==0
                stats=@timed M._model_mesh_rebound_carrier(previous,moved)
                @test Base.gc_alloc_count(stats.gcstats)<=400
            end
        end
        if Base.JLOptions().compile_enabled!=3 && Base.JLOptions().code_coverage==0
            measure(f)=(f(); @allocated f())
            key=ntuple(i->UInt64(17-2i),8)
            @test M._model_mesh_sort8(key)==Tuple(sort!(collect(key)))
            @test measure(()->M._model_mesh_sort8(key))==0
        end
    finally
        api.finalize()
    end
end

end
