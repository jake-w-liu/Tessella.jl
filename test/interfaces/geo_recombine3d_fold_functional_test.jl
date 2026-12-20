module GeoRecombine3DFoldFunctionalChecks
using Test,LinearAlgebra,Tessella
const E=Tessella.Elements

const _GEO_CUBE=raw"""
Point(1)={0,0,0,1}; Point(2)={1,0,0,1};
Point(3)={1,1,0,1}; Point(4)={0,1,0,1};
Point(5)={0,0,1,1}; Point(6)={1,0,1,1};
Point(7)={1,1,1,1}; Point(8)={0,1,1,1};
Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
Line(9)={1,5}; Line(10)={2,6}; Line(11)={3,7}; Line(12)={4,8};
Curve Loop(1)={1,2,3,4}; Curve Loop(2)={-8,-7,-6,-5};
Curve Loop(3)={9,5,-10,-1}; Curve Loop(4)={10,6,-11,-2};
Curve Loop(5)={11,7,-12,-3}; Curve Loop(6)={12,8,-9,-4};
Plane Surface(1)={1}; Plane Surface(2)={2}; Plane Surface(3)={3};
Plane Surface(4)={4}; Plane Surface(5)={5}; Plane Surface(6)={6};
Surface Loop(1)={1,2,3,4,5,6}; Volume(1)={1};
Transfinite Curve{:}=3;
Transfinite Surface{:}; Recombine Surface{:};
"""

function _execute_recombine3d(source::AbstractString;mesh_dim=3)
    return mktemp() do path,io
        write(io,source)
        close(io)
        Tessella.execute_geo(path;mesh_dim=mesh_dim)
    end
end

function _cell_inventory(mesh)
    counts=Dict{Int,Int}()
    if mesh isa Tessella.MixedMesh
        for block in mesh.blocks
            block isa E.ElementBlock || continue
            counts[block.msh]=get(counts,block.msh,0)+size(block.nodes,2)
        end
    else
        size(mesh.segs,2)>0 && (counts[1]=size(mesh.segs,2))
        size(mesh.tris,2)>0 && (counts[2]=size(mesh.tris,2))
        size(mesh.tets,2)>0 && (counts[4]=size(mesh.tets,2))
    end
    return counts
end

function _surface_part(execution,tag)
    part=Tessella.geo_entity_mesh(execution,2,tag)
    part===nothing && return Dict{Int,Int}()
    # Restrict to facet families — part products also carry node/edge blocks.
    return Dict(k=>v for (k,v) in _cell_inventory(
        Tessella.Model.model_to_mixed(execution.model,part,2,tag)) if k in (2,3))
end

# Signed tet volumes sum to the unit cube — an independent certificate of the
# boundary fold (the fill sees only triangles, like upstream's
# `quadsToTriangles` before `MeshDelaunayVolume`).
function _check_tet_volume(mesh)
    tets=NTuple{4,Int32}[]
    if mesh isa Tessella.MixedMesh
        for block in mesh.blocks
            block isa E.ElementBlock && block.msh==4 || continue
            for column in axes(block.nodes,2)
                push!(tets,Tuple(block.nodes[:,column]))
            end
        end
    else
        for column in axes(mesh.tets,2)
            push!(tets,Tuple(mesh.tets[:,column]))
        end
    end
    @test !isempty(tets)
    total=0.0
    for (a,b,c,d) in tets
        pa,pb,pc,pd=(mesh.coords[:,row] for row in (a,b,c,d))
        total+=det(hcat(pb-pa,pc-pa,pd-pa))/6
    end
    @test total≈1.0 atol=1e-12
    return nothing
end

@testset "Recombine Volume folds boundary quads to triangles" begin
    folded=_execute_recombine3d(_GEO_CUBE * raw"""
        Recombine Volume{1};
        Mesh 3;
        """)
    mesh=folded.mesh
    counts=_cell_inventory(mesh)
    @test !haskey(counts,3) && !haskey(counts,7)
    @test counts[2]==48 && get(counts,4,0)>0
    for surface in 1:6
        part=_surface_part(folded,surface)
        @test part==Dict(2=>8)
    end
    @test Tessella.validate(mesh).ok
    _check_tet_volume(mesh)
end

@testset "Mesh.Recombine3DAll selects the same fold" begin
    folded=_execute_recombine3d(_GEO_CUBE * raw"""
        Mesh.Recombine3DAll=1;
        Mesh 3;
        """)
    mesh=folded.mesh
    counts=_cell_inventory(mesh)
    @test !haskey(counts,3) && !haskey(counts,7)
    @test counts[2]==48
    for surface in 1:6
        @test _surface_part(folded,surface)==Dict(2=>8)
    end
    @test Tessella.validate(mesh).ok
    _check_tet_volume(mesh)
end

@testset "Recombine3D reserves all split labels before assigning them" begin
    M=Tessella.Model
    m=GeoModel()
    m.volumes[1]=[1]
    m.surface_loops[1]=[1]
    m.meshing.recombine_3d_all=true
    quad=MixedMesh([0. 1. 1. 0.;0. 0. 1. 1.;0. 0. 0. 0.],
                   [E.ElementBlock(3,reshape(Int32[1,2,3,4],4,1))])
    function split_at(high)
        product=M._ModelSurfaceProduction(quad,UInt64[1,2,3,4],
            fill((2,Int32(1)),4),E.NodeParameterColumn(fill(nothing,4)),
            falses(4),UInt64(4),UInt64[1],high)
        return M._recombine3d_fold_production(m,1,product)
    end
    # Even a single quad reserves four labels for its two possible diagonals.
    last_split=split_at(typemax(UInt64)-4)
    @test last_split.element_high_water==typemax(UInt64)
    @test all(>(typemax(UInt64)-4),last_split.element_tags)
    @test_throws ArgumentError split_at(typemax(UInt64)-3)
end

@testset "A retained carrier block can span flagged and unflagged faces" begin
    M=Tessella.Model
    m=GeoModel()
    m.volumes[1]=[1]
    m.surface_loops[1]=[1]
    m.meshing.recombine_3d_all=true
    coords=[0. 1. 1. 0. 2. 3. 3. 2.;0. 0. 1. 1. 0. 0. 1. 1.;0. 0. 0. 0. 0. 0. 0. 0.]
    entities=Dict((2,i)=>E.MixedEntity(2,i,(2i-2,0,0,2i-1,1,0)) for i in 1:2)
    data=E._native_mixed_entity_data(entities;
        node_entities=[(2,Int32(cld(i,4))) for i in 1:8],
        node_parametric=fill(nothing,8),external_node_tags=UInt64.(1:8),
        block_entities=[Int32[1,2]],external_element_tags=[UInt64[7,8]])
    mesh=MixedMesh(coords,[E.ElementBlock(3,reshape(Int32.(1:8),4,2))];
        entity_data=data,elementary_entities=[Int32[1,2]])
    for bound in (UInt64(7),nothing)
        original=M._model_mesh_authority(mesh,[(2,1),(2,2)];carrier=deepcopy(mesh),
            carrier_cells=[Union{Nothing,UInt64}[bound,8]])
        @test_throws ArgumentError M._recombine3d_fold_authority(m,original;
            above=typemax(UInt64)-1)
        folded=M._recombine3d_fold_authority(m,original)
        for geometry in (folded.mesh,folded.carrier)
            @test [b.msh for b in geometry.blocks]==[2,3]
            @test geometry.entity_data.block_entities==[Int32[1,1],Int32[2]]
            @test geometry.elementary_entities==[Int32[1,1],Int32[2]]
            @test geometry.entity_data.external_element_tags==[UInt64[9,10],UInt64[8]]
            @test geometry.blocks[2].nodes==mesh.blocks[1].nodes[:,2:2]
        end
        @test folded.carrier_cells[1]==(bound===nothing ? [nothing,nothing] : UInt64[9,10])
        @test folded.carrier_cells[2]==UInt64[8]
    end
end

@testset "Recombine3D keeps a face already split by its quality threshold" begin
    A=Tessella.API
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.model.occ.add_cylinder(0.,0.,0.,0.,0.,2.,1.;tag=1)
        A.model.occ.synchronize()
        A.option("Mesh.RecombineMinimumQuality",1.0)
        A.option("Mesh.Recombine3DAll",1)
        A.mesh.set_recombine(2,1)
        @test Tessella.validate(A.mesh.generate(2)).ok
        types,labels,_=A.mesh.get_elements(2,1)
        @test types==[2] && !isempty(only(labels))
        @test allunique(only(labels))
    finally
        A.finalize()
    end
end

@testset "retained Mesh 2 products fold at Mesh 3 fill time" begin
    # Upstream `Mesh3D` splits the STORED boundary quadrangles of a
    # `recombine3D` Region before `MeshDelaunayVolume` — faces meshed before
    # `Recombine Volume` took effect still feed the fill an all-triangle PLC
    # and stay split in the published products and constructor receipts.
    retained=_execute_recombine3d(_GEO_CUBE * raw"""
        Mesh 2;
        Recombine Volume{1};
        Mesh 3;
        """)
    mesh=retained.mesh
    counts=_cell_inventory(mesh)
    @test !haskey(counts,3) && !haskey(counts,7)
    @test counts[2]==48 && get(counts,4,0)>0
    for surface in 1:6
        @test _surface_part(retained,surface)==Dict(2=>8)
    end
    @test Tessella.validate(mesh).ok
    _check_tet_volume(mesh)
    # The same fold honors `Mesh.Recombine3DAll` toggled between the two
    # meshing passes.
    late_global=_execute_recombine3d(_GEO_CUBE * raw"""
        Mesh 2;
        Mesh.Recombine3DAll=1;
        Mesh 3;
        """)
    counts=_cell_inventory(late_global.mesh)
    @test !haskey(counts,3) && !haskey(counts,7)
    @test counts[2]==48 && get(counts,4,0)>0
    for surface in 1:6
        @test _surface_part(late_global,surface)==Dict(2=>8)
    end
    @test Tessella.validate(late_global.mesh).ok
    _check_tet_volume(late_global.mesh)
end

@testset "unflagged volumes keep quads and Pyramid transitions" begin
    plain=_execute_recombine3d(_GEO_CUBE * "Mesh 3;\n")
    mesh=plain.mesh
    counts=_cell_inventory(mesh)
    # Quad boundary faces admit Pyramid tops feeding the tetrahedral fill —
    # the hybrid admission the recombine3D fold deliberately bypasses.
    @test counts[3]==24 && get(counts,7,0)>0 && get(counts,4,0)>0
    for surface in 1:6
        @test _surface_part(plain,surface)==Dict(3=>4)
    end
    @test Tessella.validate(mesh).ok
    mesh isa Tessella.MixedMesh &&
        @test Tessella.validate(mesh;certify_jacobians=true).ok
end

@testset "Transfinite and Layers volumes are not Delaunay-admitted" begin
    # `Transfinite Volume` never enters upstream's delaunay list, so its faces
    # keep their quadrangles even under the global recombine3D flag.
    structured=_execute_recombine3d(_GEO_CUBE * raw"""
        Transfinite Volume{1};
        Mesh.Recombine3DAll=1;
        Mesh 3;
        """)
    mesh=structured.mesh
    counts=_cell_inventory(mesh)
    @test get(counts,5,0)==8 && !haskey(counts,4)
    @test counts[3]==24
    for surface in 1:6
        @test _surface_part(structured,surface)==Dict(3=>4)
    end
    @test Tessella.validate(mesh).ok
    # A Layers-extruded volume is likewise outside the delaunay set — its
    # boundary quads are not split by `Recombine Volume` on other entities.
    extruded=_execute_recombine3d(raw"""
        Mesh.Recombine3DAll=1;
        Point(1)={0,0,0,1}; Point(2)={1,0,0,1};
        Point(3)={1,1,0,1}; Point(4)={0,1,0,1};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(1)={1,2,3,4};
        Plane Surface(1)={1};
        Transfinite Curve{:}=3;
        Transfinite Surface{1}; Recombine Surface{1};
        out[]=Extrude{0,0,1}{Surface{1};Layers{2};Recombine;};
        """)
    counts=_cell_inventory(extruded.mesh)
    @test !haskey(counts,4) && get(counts,5,0)+get(counts,6,0)>0
end

@testset "Algorithm3D=9 combines flagged volumes into hex-dominant output" begin
    # Upstream `Generator.cpp`: `meshCombine3D` runs only under
    # `Mesh.Algorithm3D=RTREE(9)` on a `recombine3D` Region — hexes, retained
    # tets, type-140 trihedron conformalization, and boundary quadrangles
    # written back onto their owning Surface.
    hexed=_execute_recombine3d(_GEO_CUBE * raw"""
        Mesh.Algorithm3D=9;
        Recombine Volume{1};
        Mesh 3;
        """)
    counts=_cell_inventory(hexed.mesh)
    @test get(counts,5,0)>0
    @test get(counts,4,0)>0
    @test get(counts,3,0)>0
    @test !haskey(counts,6) && !haskey(counts,7)
    @test Tessella.validate(hexed.mesh).ok
    # Every emitted quadrangle lands on an owning Surface product.
    total_quads=sum(get(_surface_part(hexed,s),3,0) for s in 1:6)
    @test total_quads==counts[3]
    # Each quadrangle covers two folded triangles of the original 48-triangle
    # boundary; triangles cover themselves.
    covered=sum(get(_surface_part(hexed,s),2,0)+2*get(_surface_part(hexed,s),3,0)
                for s in 1:6)
    @test covered==48
    # The global flag drives the same combination.
    global_hex=_execute_recombine3d(_GEO_CUBE * raw"""
        Mesh.Algorithm3D=9; Mesh.Recombine3DAll=1;
        Mesh 3;
        """)
    gcounts=_cell_inventory(global_hex.mesh)
    @test get(gcounts,5,0)>0 && get(gcounts,3,0)>0
    @test Tessella.validate(global_hex.mesh).ok
end

@testset "stored Recombine3D controls stay inert without RTREE admission" begin
    # `Recombine Volume` without `Mesh.Algorithm3D=9` only folds the
    # boundary (upstream requires the RTREE fill before `meshCombine3D`);
    # `Recombine3DLevel`/`Recombine3DConformity` have no consumer in the
    # 4.15.2 source and stay verbatim-stored.
    folded=_execute_recombine3d(_GEO_CUBE * "Recombine Volume{1};\nMesh 3;\n")
    fcounts=_cell_inventory(folded.mesh)
    @test !haskey(fcounts,5) && !haskey(fcounts,3) && get(fcounts,4,0)>0
    inert=_execute_recombine3d(_GEO_CUBE * raw"""
        Mesh.Recombine3DLevel=2; Mesh.Recombine3DConformity=1;
        Mesh 3;
        """)
    icounts=_cell_inventory(inert.mesh)
    @test !haskey(icounts,5) && !haskey(icounts,140)
end

@testset "session API exposes the stored Recombine3D controls" begin
    A=Tessella.API
    A.initialize()
    try
        @test A.option("Mesh.Recombine3DAll")==0.0
        @test A.option("Mesh.Recombine3DLevel")==0.0
        @test A.option("Mesh.Recombine3DConformity")==0.0
        @test A.option("Mesh.Recombine3DAll",1.0)==1.0
        @test A.option("Mesh.Recombine3DAll")==1.0
        @test A.option("Mesh.Recombine3DAll",0.0)==0.0
        @test A.option("Mesh.Recombine3DLevel",2.9)==2.0
        @test A.option("Mesh.Recombine3DConformity",1.0)==1.0
        # `API.mesh.set_recombine(3, tag)` records `GRegion::recombine3D`; the
        # delaunay-admission predicate folds that Region's boundary quads.
        box=A.model.add_box(0,0,0,1,1,1)
        m=A._model_locked()
        @test !Tessella.Model._model_volume_recombine3d(m,box)
        A.mesh.set_recombine(3,box)
        @test m.meshing.recombine[(3,box)]==45.0
        @test Tessella.Model._model_volume_recombine3d(m,box)
        # `Mesh.Recombine3DAll` selects every Delaunay-admitted Region —
        # transport is exercised end-to-end by the `.geo` testsets above.
        m.meshing.recombine_3d_all=true
        empty!(m.meshing.recombine)
        @test Tessella.Model._model_volume_recombine3d(m,box)
        m.meshing.recombine_3d_all=false
    finally
        A.finalize()
    end
end
end
