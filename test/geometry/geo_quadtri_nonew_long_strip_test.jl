using Test,Tessella
using Tessella.Elements:MixedMesh,ElementBlock,msh_spec
using Tessella.MeshTypes:Mesh,nnodes
using Tessella.Model:mesh_model_surface,mesh_model_volume,model_to_mixed
if !isdefined(@__MODULE__,:QuadTriNoNewLongStripCertificates)
    include("quadtri_nonew_long_strip_certificates.jl")
end
const _LQSC=QuadTriNoNewLongStripCertificates

function _lqsc_existing_factories(cert)
    templates=Tessella.Model._extrude_nonew_templates()
    for ((parent,layer),cells) in cert.domains
        corners=Tuple(cert.grid[row,node] for row in (layer,layer+1) for node in cert.source.cells[parent])
        all(cell->all(node->node in corners,cell.nodes),cells) || continue
        local_id=Dict(node=>slot for (slot,node) in enumerate(corners))
        actual=Set((cell.msh,Tuple(sort!([local_id[node] for node in cell.nodes]))) for cell in cells)
        # Compare actual typed supports against the complete existing-corner
        # relation, independently of the selected production template index.
        @test any(templates) do template
            expected=Set((Int(cell.msh),Tuple(sort!(Int.(collect(cell.nodes[1:msh_spec(cell.msh).nnodes])))))
                for cell in template.cells[1:template.ncells])
            actual==expected
        end
    end
end

function _lqsc_product(f;entry=false)
    geometry=_LQSC.execute(f.source;dim=0)
    out=Int.(geometry.lists["sweep"]);m=geometry.model
    source=mesh_model_surface(m,f.surface)
    volume=mesh_model_volume(m,out[2])
    cert=_LQSC.certify(volume,f,source)
    @test validate(volume).ok
    q=f.quads;nv=2q+2
    @test nnodes(source)==nv && length(cert.source.cells)==q
    @test sort(length.(collect(cert.source.adjacency)))==[1,1,fill(2,q-2)...]
    @test sort(length.(collect(cert.source.chains)))==[2,2,q+1,q+1]
    @test length(cert.source.shared)==q-1
    @test length(cert.centers)==(f.laterals ? q : 0)
    @test length(cert.boundary)==(f.laterals ? nv*f.intervals+3q : 2nv*f.intervals+3q)
    _lqsc_existing_factories(cert)
    projected=model_to_mixed(m,volume,3,out[2])
    @test validate(projected).ok
    @test _LQSC.Quad.typed_signature(projected)==_LQSC.Quad.typed_signature(volume)
    owners=projected.entity_data.node_entities
    @test [count(o->o[1]==d,owners) for d in 0:3]==[8,4f.intervals+4(q-2),2(q-1)*(f.intervals-1),f.laterals ? q : 0]
    parts=[(2,s,mesh_model_surface(m,s)) for s in (f.surface,out[1],out[3:end]...)]
    @test _LQSC.Quad.surface_faces(parts,volume)==Set(keys(cert.boundary))
    # Keep the original Model certificate/projection in its private row space.
    # Independently certify all actual GEO products and their complete shell;
    # copied native heap-pointer minima do not equal public dense-row minima.
    actual=_LQSC.execute(f.source;dim=3)
    @test Int.(actual.lists["sweep"])==out
    actual_source=geo_entity_mesh(actual,2,f.surface)
    actual_volume=geo_entity_mesh(actual,3,out[2])
    actual_cert=_LQSC.certify(actual_volume,f,actual_source;native_top=false)
    @test validate(actual_volume).ok
    @test _LQSC.Quad.surface_faces(actual.actual_mesh_parts,actual_volume)==Set(keys(actual_cert.boundary))
    @test Set(actual_source.entity_data.external_node_tags)<=Set(actual_volume.entity_data.external_node_tags)
    @test length(actual_cert.centers)==length(cert.centers)
    _lqsc_existing_factories(actual_cert)
    entry && @test actual.mesh!==nothing
    return_geometry=entry ? actual : geometry
    @test _LQSC.Quad.typed_signature(mesh_model_volume(m,out[2]))==_LQSC.Quad.typed_signature(volume)
    return (;geometry=return_geometry,source,volume,cert,projected)
end

function _lqsc_atomic(f,diagnostic)
    g=_LQSC.execute(f.source;dim=0);m=g.model;out=Int.(g.lists["sweep"])
    before=repr(m);params=deepcopy(m.curve_params)
    @test_throws diagnostic mesh_model_volume(m,out[2])
    @test repr(m)==before && m.curve_params==params
    context=Tessella.IO._GeoNumericContext();sentinel=Mesh(zeros(3,1))
    push!(context.mesh_parts,(0,9001,sentinel));parts=context.mesh_parts;options=copy(context.option_numbers)
    @test_throws diagnostic Tessella.GeoExec._geo_mesh_model(m,3,context)
    @test repr(m)==before && m.curve_params==params
    @test context.mesh_parts===parts && only(parts)[3]===sentinel
    @test context.option_numbers==options
end

function _lqsc_catalog_frames()
    M=Tessella.Model
    f=_LQSC.fixture("independent_frames";layers=:one,height=-1.)
    g=_LQSC.execute(f.source;dim=0);m=g.model;out=Int.(g.lists["sweep"]);t=out[2]
    original=mesh_model_surface(m,f.surface);nodes=only(_LQSC.blocks(original)).nodes
    params=M._extrude_gate(m,3,t);spec=m.meshing.extrude_specs[(3,t)]
    levels,refs=M._extrude_nonew_levels(params,"independent cyclic source frames";
        source_nodes=10,extra_nodes=0,cells_per_interval=24)
    for frame in Iterators.product(0:3,0:3,0:3,0:3)
        rotated=hcat((circshift(nodes[:,column],frame[column]) for column in 1:4)...)
        source=MixedMesh(original.coords,[ElementBlock(3,rotated)])
        independent=_LQSC.source_complex(source,f)
        catalog=M._extrude_nonew_four_quad_strip_catalog(m,f.surface,source,spec,
            levels,refs,false,"independent cyclic source frames")
        @test catalog.source_cells==Tuple(Tuple(cell) for cell in eachcol(rotated))
        @test independent.cells==Tuple(Tuple(Int.(cell)) for cell in eachcol(rotated))
        pairs=Set(Tuple(findall(cell->all(node->node in cell,edge),independent.cells))
            for edge in independent.shared)
        @test Set(Tuple(Int.(pair)) for pair in catalog.shared_cells)==pairs
        for (pair,sides) in zip(catalog.shared_cells,catalog.shared_sides)
            a,b=Int.(pair);first_side,second_side=Int.(sides)
            left=(rotated[first_side,a],rotated[mod1(first_side+1,4),a])
            right=(rotated[second_side,b],rotated[mod1(second_side+1,4),b])
            @test left==reverse(right)
        end
        @test size(catalog.template_indices)==(4,1)
    end
end

@testset "$quads actual quadrangles form a conforming NoNew strip" for quads in (3,4)
    @testset "Actual source, whole maps, typed shells and projected carriers" begin
        for plane in (:XY,:YZ,:ZX),height in (-1.,1.),laterals in (false,true),layers in (:one,:three,:graded)
            _lqsc_product(_LQSC.fixture("strip";quads,plane,height,laterals,layers))
        end
        for plane in (:XY,:YZ,:XZ),laterals in (false,true),shape in (:skew,:rounded)
            f=_LQSC.fixture("graded_frame";quads,plane,laterals,shape,height=-.75,layers=:nonbinary,
                winding=-1,pins=:opposite,curve_reverse=5,tags=:sparse,
                offset=(.2,-.3,.4),progression=4.)
            # Retain the represented interpolation of the declared group;
            # decimal .6 is a different Float64 from .2+(1-.2)/2.
            @test f.levels==[0.,.2,.2+(1.0-.2)/2,1.]
            _lqsc_product(f;entry=true)
        end
        for long_pair in ((1,3),(2,4)),laterals in (false,true)
            _lqsc_product(_LQSC.fixture("long_chain_identity";quads,long_pair,laterals,layers=:one,
                curve_reverse=15,pins=(4,3,2,1),winding=-1))
        end
    end

    @testset "Original cell order and cyclic local frames survive emission" begin
        M=Tessella.Model
        step(name)=getfield(M,Symbol(:_extrude_nonew_,quads==3 ? :three : :four,:_quad_strip_,name))
        orders=[order for order in Iterators.product(ntuple(_->1:quads,quads)...) if allunique(order)]
        for laterals in (false,true)
            f=_LQSC.fixture("source_order";quads,laterals,layers=:three,height=-1.)
            g=_LQSC.execute(f.source;dim=0);m=g.model;out=Int.(g.lists["sweep"]);t=out[2]
            original=mesh_model_surface(m,f.surface);nodes=only(_LQSC.blocks(original)).nodes
            params=M._extrude_gate(m,3,t);spec=m.meshing.extrude_specs[(3,t)]
            levels,refs=M._extrude_nonew_levels(params,"independent real source order";
                source_nodes=2quads+2,extra_nodes=laterals ? quads : 0,cells_per_interval=laterals ? 7quads : 6quads)
            for order in orders,rotation in 0:3
                permuted=hcat((circshift(nodes[:,order[column]],rotation+column-1) for column in 1:quads)...)
                source=MixedMesh(original.coords,[ElementBlock(3,permuted)])
                independent=_LQSC.source_complex(source,f)
                catalog=step(:catalog)(m,f.surface,source,spec,levels,refs,laterals,"source order")
                @test catalog.source_cells==Tuple(Tuple(cell) for cell in eachcol(permuted))
                @test independent.cells==Tuple(Tuple(Int.(cell)) for cell in eachcol(permuted))
                cols=M._extrude_volume_columns(m,t,f.surface,source,params,spec,levels,"source order")
                step(:product_certify)(cols,catalog,spec,"source order")
                plan=step(:finish)(m,t,params,f.surface,source,catalog,cols,out[1],out[3:end],"source order")
                cert=_LQSC.certify(plan.sweep.volume,f,source)
                @test validate(plan.sweep.volume).ok
                @test cert.total==1 && length(cert.centers)==(laterals ? quads : 0)
                _lqsc_existing_factories(cert)
            end
        end
    end

    quads==4 && @testset "All 256 independent cyclic source-catalog frames" begin
        _lqsc_catalog_frames()
    end

    @testset "Independent certificates reject corrupted source and volume" begin
        f=_LQSC.fixture("corruption";quads,layers=:one)
        p=_lqsc_product(f)
        nodes=copy(only(_LQSC.blocks(p.source)).nodes);nodes[:,2]=reverse(nodes[:,2])
        @test_throws r"CAD winding|equal cycles" _LQSC.source_complex(MixedMesh(p.source.coords,[ElementBlock(3,nodes)]),f)
        nodes[:,2]=nodes[:,1]
        @test_throws r"incidence|source|boundary|cycles" _LQSC.source_complex(MixedMesh(p.source.coords,[ElementBlock(3,nodes)]),f)
        coords=copy(p.volume.coords);coords[3,1]=.125
        @test_throws Exception _LQSC.certify(MixedMesh(coords,_LQSC.blocks(p.volume)),f,p.source)
    end

    @testset "Unsupported source and boundary changes reject atomically" begin
        f=_LQSC.fixture("guard";quads,layers=:one)
        long_tags=Tuple(f.curve_tags[i] for i in f.long_pair)
        larger=replace(f.source,"Transfinite Curve{$(join(long_tags,','))}=$(quads+1);"=>
            "Transfinite Curve{$(first(long_tags))}=6;Transfinite Curve{$(last(long_tags))}=7;")
        @test larger!=f.source
        # Gmsh 4.15.2 meshes the unequal sides (unstructured Source), the
        # tilted translation and the transfinite cap. Its QuadTri cells vary
        # with vertex addresses: the sets below are every result of 20 fresh
        # processes (nodes; surface and volume cells by type). Tessella's
        # result must be one of them.
        tilted=replace(f.source,"Extrude{0.0,0.0,1.0}"=>"Extrude{0.1,0.0,1.0}")
        @test tilted!=f.source
        cap=f.source*"Transfinite Surface{sweep[0]};"
        observed=quads==3 ? (
            (tilted,[(16,Dict(2=>22,3=>3,4=>12,7=>3)),(16,Dict(2=>22,3=>3,4=>8,7=>5))]),
            (cap,[(16,Dict(2=>22,3=>3,4=>12,7=>3)),(16,Dict(2=>22,3=>3,4=>8,7=>5)),
                (16,Dict(2=>22,3=>3,4=>7,6=>1,7=>4))])) : (
            (tilted,[(20,Dict(2=>28,3=>4,4=>16,7=>4)),(20,Dict(2=>28,3=>4,4=>12,7=>6)),
                (20,Dict(2=>28,3=>4,4=>11,6=>1,7=>5)),(20,Dict(2=>28,3=>4,4=>8,7=>8))]),
            (cap,[(20,Dict(2=>28,3=>4,4=>16,7=>4)),(20,Dict(2=>28,3=>4,4=>12,7=>6)),
                (20,Dict(2=>28,3=>4,4=>11,6=>1,7=>5))]))
        for (text,gmsh) in ((larger,[(62,Dict(2=>80,3=>20,4=>101,7=>20))]),observed...)
            mesh=_LQSC.execute(text).mesh
            counts=Dict{Int,Int}()
            for block in _LQSC.blocks(mesh)
                msh_dimension(block.msh) in (2,3) || continue
                counts[Int(block.msh)]=get(counts,Int(block.msh),0)+size(block.nodes,2)
            end
            @test (nnodes(mesh),counts) in gmsh
        end
        # Gmsh stops on a partial final layer ("Could not find extruded node").
        incomplete=replace(f.source,"Layers{1}"=>"Layers{{1},{0.5}}")
        @test incomplete!=f.source
        _lqsc_atomic(merge(f,(;source=incomplete)),r"height|normalized|1.0")
    end
end
