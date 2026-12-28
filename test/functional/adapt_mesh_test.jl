# Native adaptive remeshing — `AdaptMesh` (`.geo`) and CLI batch mode `-4`.
# Bounded Coupez-style loop: metric edge splits via `refine_to_size`, interior
# edge collapse, embedded-boundary-protected quality swaps — exercising the
# actual authority carrier, entity ownership and physical-tag transport.

using Test
using Tessella

const _ADAPT_BOX_GEO = """
lc = 1.3;
Point(1) = {0,0,0,lc}; Point(2) = {1,0,0,lc}; Point(3) = {1,1,0,lc}; Point(4) = {0,1,0,lc};
Point(5) = {0,0,1,lc}; Point(6) = {1,0,1,lc}; Point(7) = {1,1,1,lc}; Point(8) = {0,1,1,lc};
Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
Line(5)={5,6};Line(6)={6,7};Line(7)={7,8};Line(8)={8,5};
Line(9)={1,5};Line(10)={2,6};Line(11)={3,7};Line(12)={4,8};
Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
Curve Loop(2)={-7,-6,-5,-8}; Plane Surface(2)={2};
Curve Loop(3)={9,5,-10,-1}; Plane Surface(3)={3};
Curve Loop(4)={10,6,-11,-2}; Plane Surface(4)={4};
Curve Loop(5)={11,7,-12,-3}; Plane Surface(5)={5};
Curve Loop(6)={12,8,-9,-4}; Plane Surface(6)={6};
Surface Loop(1)={1,2,3,4,5,6}; Volume(1)={1};
Physical Surface(10)={1}; Physical Volume(20)={1};
Mesh 3;
Field[1] = MathEval;
Field[1].F = "0.35 + 0.3*x";
Background Field = 1;
"""

function _adapt_write_geo(body::AbstractString)
    path=joinpath(mktempdir(),"adapt.geo")
    open(path,"w") do io
        print(io,_ADAPT_BOX_GEO)
        print(io,body)
    end
    return path
end

# Physical bindings on the actual (authority) mesh product — per-entity tags.
_adapt_physical_tags(am)=Dict((d,t)=>copy(e.physical_tags)
    for ((d,t),e) in am.entity_data.entities)

@testset "adaptive remeshing" begin
    # ── mesh-level operators: split + collapse + swap preserve validity and tags ──
    r0=Tessella.execute_geo(_adapt_write_geo(""))
    carrier=r0.mesh
    field=Tessella.FunctionSize((x,y,z)->0.35+0.3*x)
    adapted,stats=Tessella.Mesh3D.adapt_mesh(carrier,field;niter=4)
    @test stats.splits>0
    @test stats.collapses+stats.swaps+stats.splits>0
    @test stats.unresolved_edges==0
    @test size(adapted.tets,2)>size(carrier.tets,2)
    @test Tessella.validate(adapted).ok
    # metric postcondition: no edge exceeds the field target
    @test all(eachcol(adapted.tets)) do v
        all(Tessella.metric_edge_length(
            field,(adapted.coords[1,a],adapted.coords[2,a],adapted.coords[3,a]),
            (adapted.coords[1,b],adapted.coords[2,b],adapted.coords[3,b]))<=1+1e-9
            for (a,b) in ((v[1],v[2]),(v[1],v[3]),(v[1],v[4]),(v[2],v[3]),(v[2],v[4]),(v[3],v[4])))
    end

    # ── .geo AdaptMesh: entity ownership + physical tags survive rebind ──
    r=Tessella.execute_geo(_adapt_write_geo("AdaptMesh {1} {} {{}} {2, 0};\n"))
    m=r.mesh
    @test m isa Tessella.Mesh
    @test size(m.tets,2)>0
    @test Tessella.validate(m).ok
    # owner tags bound per family: 12 curves, 6 surfaces, 1 volume
    @test sort!(unique(m.seg_tag))==Int32.(1:12)
    @test sort!(unique(m.tri_tag))==Int32.(1:6)
    @test sort!(unique(m.tet_tag))==Int32[1]
    auth=r.model.meshing.mesh_authority
    @test auth!==nothing && auth.mesh isa Tessella.MixedMesh
    @test auth.carrier===m
    @test length(keys(auth.mesh.entity_data.entities))==27
    phys=_adapt_physical_tags(auth.mesh)
    @test phys[(3,1)]==Int32[20]          # Physical Volume binding survives
    @test phys[(2,1)]==Int32[10]          # Physical Surface binding survives
    # graded output: tetrahedra grew where the field is fine
    @test size(m.tets,2)>size(carrier.tets,2)

    # ── loud bounded rejections: recorded `Error` diagnostics, mesh untouched ──
    for bad in ("AdaptMesh {2} {} {{}} {2, 0};\n",      # missing scalar and Hessian target
                "AdaptMesh {1} {} {{}} {2};\n",         # malformed `{niter, meshAll}`
                "AdaptMesh {1} {99} {{}} {2, 0};\n")    # undefined Field tag
        badr=Tessella.execute_geo(_adapt_write_geo(bad))
        @test !isempty(badr.errors)
        @test any(contains(e,"AdaptMesh") for e in badr.errors)
        # failure atomicity: the generated mesh is the pre-AdaptMesh product
        @test badr.mesh isa Tessella.Mesh
        @test size(badr.mesh.tets,2)==size(carrier.tets,2)
        @test badr.mesh.coords==carrier.coords
    end

    # ── CLI -4: session path adapts the loaded/generated mesh ──
    src=_adapt_write_geo("")
    out=joinpath(dirname(src),"adapted.msh")
    dest=Tessella.CLI.main([src,"-4","-o",out])
    @test dest==out && isfile(out)
    written=Tessella.read_mixed_msh(out)
    @test Tessella.validate(written).ok
    @test any(b->b.msh==4,written.blocks)
end

# A named levelset is a signed scalar, even when a sizing Field of the same
# tag exists. These formulas are independent of the final triangulation.
@testset "AdaptMesh levelset metrics" begin
    geo=Tessella.GeoExec
    ct=Tessella.IO._GeoNumericContext()
    geo._geo_exec_levelset!("Levelset Plane(1) = {1,0,0,-0.5};",ct)
    geo._geo_exec_levelset!("Levelset MathEval(2) = \"x*x-2*y*y\";",ct)
    geo._geo_exec_levelset!("Levelset Sphere(3) = {{0.5,0.5,0},0.4};",ct)
    mesh=Tessella.Mesh([0. 1 1 0; 0 0 1 1; 0 0 0 0];tris=Int32[1 1;2 3;3 4])
    field(t,id,p)=geo._adapt_levelset_field(mesh,ct,[t],[id],[p],"test")
    value(f,x,y=0.5)=Tessella.metric_at(f,x,y,0.0)
    bounds=[0.5,0.1,0.5]
    normal=field(1,1,bounds)
    @test value(normal,0.5).m11≈100
    @test value(normal,0.5).m22≈4
    @test value(normal,0.75).m11≈1/0.3^2
    # On a unit square, N = 4/sqrt(3)*sqrt(det(M)) before clipping.
    hessian=value(field(2,2,[48.0,0.01,1.0]),0.25)
    @test hessian.m22≈2*hessian.m11
    @test 4/sqrt(3)*sqrt(hessian.m11*hessian.m22-hessian.m12^2)≈48
    sphere=field(3,3,[bounds;6.0])
    @test value(sphere,0.9).m22≈(4+(6/(2pi*0.4))^2)/0.5
    eig=field(4,1,[bounds;12.0;-0.25])
    @test value(eig,0.75).m11≈52
    @test value(eig,0.25).m11≈4
    @test value(field(4,3,[bounds;12.0]),0.9).m22≈(12/(2pi*0.4))^2
    @test value(field(5,1,bounds),0.75).m11≈inv(0.1+0.25log(1.8))^2
    iso=value(field(6,1,bounds),0.75)
    @test iso.m11≈iso.m22≈1/0.3^2
    @test_throws ArgumentError field(1,1,[0.2,0.0,0.3])
    @test_throws ArgumentError field(2,2,[12.5,0.1,0.5])
    geo._geo_exec_levelset!("Levelset MathEval(4) = \"sqrt(-1)\";",ct)
    @test_throws ArgumentError value(field(1,4,bounds),0.5)
end

@testset "AdaptMesh supports, bounds and repeated refinement" begin
    m3=Tessella.Mesh3D
    tri=Tessella.Mesh([0. 1 1 0; 0 0 1 1; 0 0 0 0];
        segs=Int32[1 2 3 4;2 3 4 1],seg_tag=Int32[1,2,3,4],
        tris=Int32[1 1;2 3;3 4],tri_tag=Int32[11,12])
    fine=Tessella.ConstantSize(0.45)
    result,stats=m3.adapt_mesh(tri,fine;strict=true)
    @test Tessella.validate(result).ok
    @test stats.unresolved_edges==0 && stats.splits>0
    @test size(result.tris,2)==32
    @test count(==(11),result.tri_tag)==count(==(12),result.tri_tag)==16
    @test all(t->count(==(t),result.seg_tag)==4,1:4)
    @test_throws ArgumentError m3.adapt_mesh(tri,fine;max_nodes=5)
    @test_throws ArgumentError m3.adapt_mesh(tri,fine;max_triangles=3)
    # Only the diagonal is too long. No interface may be split on one side.
    split,_=m3.adapt_mesh(tri,Tessella.ConstantSize(1.1))
    @test size(split.tris,2)==4 && count(==(5),split.tris)==4
    @test split.segs==tri.segs
    # Exhaust the eight red/green edge patterns, including both choices of
    # diagonal and the three cyclic permutations of a partial split.
    single=Tessella.Mesh(tri.coords[:,1:3];tris=tri.tris[:,1:1])
    for mask in 0:7
        marks=Dict{Tuple{Int32,Int32},Int32}()
        for (bit,edge) in enumerate(((1,2),(2,3),(1,3)))
            isodd(mask>>(bit-1)) && (marks[edge]=4+length(marks))
        end
        child=m3._adapt_split_tris(single,marks,6,4,"test")
        @test size(child.tris,2)==1+count_ones(mask)
        x,y=@view(child.coords[1,:]),@view(child.coords[2,:])
        areas=map(eachcol(child.tris)) do (a,b,c)
            ((x[b]-x[a])*(y[c]-y[a])-(y[b]-y[a])*(x[c]-x[a]))/2
        end
        @test all(>(0),areas) && sum(areas)==0.5
    end
    tet=Tessella.Mesh([0. 1 0 0;0 0 1 0;0 0 0 1];
        tets=reshape(Int32[1,2,3,4],4,1),tet_tag=Int32[7])
    owners=Union{Nothing,Tuple{Int,Int}}[(0,1),nothing,nothing,nothing]
    refined,stats=m3.adapt_mesh(tet,Tessella.ConstantSize(0.8);
        vertex_entities=owners,niter=3)
    @test Tessella.validate(refined).ok && stats.splits>0
    @test length(owners)==4 && owners[1]==(0,1)
    # A volume-restricted field outside this region imposes no constraint.
    restricted=Tessella.SizeField.RestrictField(fine;volumes=[8])
    unchanged,stats=m3.adapt_mesh(tet,restricted;entity_resolver=(d,t)->(d,t))
    @test unchanged.tets==tet.tets && stats.unresolved_edges==0
    # Implicitly represented box faces cannot be coarsened away.
    bare=m3.mesh_box(0.,1.,0.,1.,0.,1.;hmax=1.0)
    # A zero-pass certification must honor the same resource limits as
    # refinement, even though it does not split any edges.
    @test_throws ArgumentError m3.adapt_mesh(bare,fine;niter=0,max_nodes=size(bare.coords,2)-1)
    @test_throws ArgumentError m3.adapt_mesh(bare,fine;niter=0,max_tets=size(bare.tets,2)-1)
    @test_throws ArgumentError m3.adapt_mesh(bare,fine;niter=0,max_tets=false)
    supported=Tessella.Mesh(tet.coords;tets=tet.tets,tris=reshape(Int32[1,3,2],3,1))
    @test_throws ArgumentError m3.adapt_mesh(supported,fine;niter=0,max_triangles=0)
    unchanged,stats=m3.adapt_mesh(bare,fine;niter=0,max_nodes=size(bare.coords,2),
        max_tets=size(bare.tets,2),max_triangles=size(bare.tris,2))
    @test unchanged.tets==bare.tets && stats.iterations==0
    # Untagged cells evaluate each edge once. With a resolver, the
    # stricter of two incident cells still controls their shared edge.
    simple=m3._adapt_scores(tri,fine,(nothing,nothing,nothing),nothing)
    @test length(simple)==5 && simple[(1,3)]≈sqrt(2)/0.45
    tagged=Tessella.SizeField.RestrictField(fine;surfaces=[12])
    resolved=m3._adapt_scores(tri,tagged,(nothing,Dict(11=>(2,11),12=>(2,12)),nothing),nothing)
    @test resolved[(1,3)]≈simple[(1,3)] && resolved[(1,2)]<1
    coarse,_=m3.adapt_mesh(bare,Tessella.ConstantSize(10.);niter=2)
    @test size(coarse.coords,2)==size(bare.coords,2)
    @test sum(t->m3._adapt_signed_volume(coarse.coords,t),eachcol(coarse.tets))≈1
    # An embedded point has no boundary cell in this volume. Its original
    # row changes when neighboring interior vertices disappear.
    box=m3.mesh_box(0.,1.,0.,1.,0.,1.;hmax=0.58)
    point=box.coords[:,43]
    compacted,stats=m3.adapt_mesh(box,Tessella.ConstantSize(3.0);
        vertex_entities=Dict(43=>(0,9)),niter=4)
    @test stats.collapses>0 && Tessella.validate(compacted).ok
    @test any(==(point),eachcol(compacted.coords))
    @test sum(t->m3._adapt_signed_volume(compacted.coords,t),eachcol(compacted.tets))≈1
    # The central edge of a bipyramid admits a quality-improving 3-to-2
    # exchange only when its full ring lies in the same region.
    x=[0. 0. 1. -0.5 -0.5;0. 0. 0. sqrt(3)/2 -sqrt(3)/2;-1. 1. 0. 0. 0.]
    cells=Int32[1 1 1;2 2 2;3 4 5;4 5 3]
    ring=Tessella.Mesh(x;tets=cells,tet_tag=Int32[3,4,3])
    unprotected=m3._gmsh_optimize_tetrahedra(Tessella.Mesh(x;tets=cells);
        relocate=false,threshold=1.0)
    @test unprotected.edge_swaps==1
    protected,stats=m3.adapt_mesh(ring,Tessella.ConstantSize(3.0);quality_threshold=1.0)
    @test stats.swaps==0 && protected.tet_tag==ring.tet_tag
end

@testset "AdaptMesh respects Float64 split limits" begin
    m3=Tessella.Mesh3D
    # At this offset the rounded midpoint of (1,2) is (x+2,x+2).
    # It reverses both children of the first face despite nonzero areas.
    # Reject the shared edge on both sides and refine the vertical face.
    x=2.0^52
    coords=[x x+5 x+3 x+2 0 6 3; x x+3 x+2 x 0 0 0; 0 0 0 0 0 0 3]
    faces=Int32[1 2 5;2 1 6;3 4 7]
    surface=Mesh(coords;tris=faces,tri_tag=Int32[3,4,5],
        segs=Int32[1 5;2 6],seg_tag=Int32[6,7])
    @test validate(surface).ok
    field=Tessella.ConstantSize(5.)
    @test_throws ArgumentError m3.adapt_mesh(surface,field;strict=true)
    split,stats=m3.adapt_mesh(surface,field)
    @test validate(split).ok
    @test stats.splits==1 && stats.unresolved_edges==1
    @test split.coords==hcat(coords,[3.,0.,0.])
    @test split.tris==Int32[1 2 5 8;2 1 8 6;3 4 7 7]
    @test split.tri_tag==[3,4,5,5]
    @test split.segs==Int32[1 5 8;2 8 6] && split.seg_tag==[6,7,7]
    # In three dimensions a target shorter than one ULP on a constrained
    # segment also leaves an unresolved edge in best-effort mode.
    volume=Mesh([x x+1 x x;0 0 1 0;0 0 0 1];
        tets=reshape(Int32[1,2,3,4],4,1),tet_tag=Int32[1],
        segs=reshape(Int32[1,2],2,1),seg_tag=Int32[7])
    limited=Tessella.SizeField.RestrictField(Tessella.ConstantSize(0.9);curves=[7])
    options=(;entity_resolver=(d,t)->(d,t),niter=1)
    @test_throws ErrorException m3.adapt_mesh(volume,limited;options...,strict=true)
    same,stats=m3.adapt_mesh(volume,limited;options...)
    @test stats.splits==0 && stats.unresolved_edges==1
    @test same.coords==volume.coords && same.tets==volume.tets && same.segs==volume.segs
end

const _ADAPT_SQUARE_GEO="""
Point(1)={0,0,0,0.45};Point(2)={1,0,0,0.45};
Point(3)={1,1,0,0.45};Point(4)={0,1,0,0.45};
Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
Physical Curve(17)={1}; Physical Surface(23)={1};
Mesh 2;
Levelset Plane(1) = {1,0,0,-0.5};
Levelset MathEval(2) = "x*x+2*y*y";
Levelset Sphere(3) = {{0.5,0.5,0},0.4};
"""

@testset "AdaptMesh GEO levelsets and publication" begin
    function square(command)
        mktempdir() do dir
            path=joinpath(dir,"square.geo")
            write(path,_ADAPT_SQUARE_GEO*command)
            return Tessella.execute_geo(path)
        end
    end
    initial=square("")
    @test isempty(initial.errors)
    for (t,id,params) in (("1","1","{0.3,0.12,0.3}"),
                           ("2","2","{100,0.12,0.3}"),
                           ("3","3","{0.3,0.12,0.3,10}"),
                           ("4","3","{0.3,0.12,0.3,10,-0.2}"),
                           ("5","1","{0.3,0.12,0.3,12,0.25}"),
                           ("6","1","{0.3,0.12,0.3}"),
                           ("1,6","1,3","{0.3,0.12,0.3},{0.25,0.16,0.4}"))
        r=square("AdaptMesh {$t} {$id} {$params} {1,0};")
        @test isempty(r.errors)
        m=r.mesh
        @test size(m.tris,2)>size(initial.mesh.tris,2)
        @test Tessella.validate(m).ok
        x,y=@view(m.coords[1,:]),@view(m.coords[2,:])
        area=sum(eachcol(m.tris)) do (a,b,c)
            abs((x[b]-x[a])*(y[c]-y[a])-(y[b]-y[a])*(x[c]-x[a]))/2
        end
        @test area≈1
        phys=_adapt_physical_tags(r.model.meshing.mesh_authority.mesh)
        @test phys[(1,1)]==Int32[17] && phys[(2,1)]==Int32[23]
    end
    for bad in ("AdaptMesh {1,2} {1} {{0.2,0.1,0.3}} {1,0};",
                "AdaptMesh {7} {1} {{0.2,0.1,0.3}} {1,0};",
                "AdaptMesh {4} {1} {{-1,0.1,0.3}} {1,0};",
                "AdaptMesh {4} {1} {{0.2,0.1,0.3}} {1,0} garbage;",
                "Levelset MathEval(4) = \"sqrt(-1)\"; AdaptMesh {6} {4} {{0.2,0.1,0.3}} {1,0};",
                "Levelset Plane(1) = {1,0,0,-0.25};")
        r=square(bad)
        @test !isempty(r.errors)
        @test r.mesh.coords==initial.mesh.coords && r.mesh.tris==initial.mesh.tris
    end
    r=Tessella.execute_geo(_adapt_write_geo("""
        Levelset MathEval(1) = "x*x+2*y*y+3*z*z";
        AdaptMesh {2} {1} {{110,0.3,0.6}} {2,0};
        """))
    @test isempty(r.errors)
    @test Tessella.validate(r.mesh).ok
    @test sum(t->Tessella.Mesh3D._adapt_signed_volume(r.mesh.coords,t),eachcol(r.mesh.tets))≈1
    @test _adapt_physical_tags(r.model.meshing.mesh_authority.mesh)[(3,1)]==Int32[20]
end

function _adapt_identities(result)
    actual=result.model.meshing.mesh_authority.mesh
    data=actual.entity_data
    uids=data.external_node_tags
    nodes=Dict((data.node_entities[i],Tuple(actual.coords[:,i]))=>uids[i] for i in eachindex(uids))
    cells=Dict((Int(b.msh),owners[i],Tuple(uids[b.nodes[:,i]]))=>ids[i]
        for (b,owners,ids) in zip(actual.blocks,data.block_entities,data.external_element_tags)
        for i in eachindex(ids))
    @test length(nodes)==size(result.mesh.coords,2)==size(actual.coords,2)
    @test allunique(values(nodes)) && allunique(values(cells))
    @test count(k->k[1]==2,keys(cells))==size(result.mesh.tris,2)
    return nodes,cells
end

@testset "Planar coarsening protects supports and rejects invalid changes" begin
    m3=Tessella.Mesh3D
    coarse=Tessella.ConstantSize(1.5)
    # Two square halves have different owners, with a common diagonal.
    # The shared curve, an embedded point and every outer vertex are fixed.
    square=Tessella.Mesh([0. 1 1 0;0 0 1 1;0 0 0 0];
        tris=Int32[1 1;2 3;3 4],tri_tag=Int32[11,12],
        segs=Int32[1 2 3 4 1;2 3 4 1 3],seg_tag=Int32[1,2,3,4,5])
    fine,_=m3.adapt_mesh(square,Tessella.ConstantSize(0.19))
    interior=only(i for i in axes(fine.coords,2) if fine.coords[:,i]==[0.5,0.25,0.0])
    preserved=Set(Tuple(fine.coords[:,i]) for i in fine.segs)
    push!(preserved,Tuple(fine.coords[:,interior]))
    owners=Dict(interior=>(0,9))
    result,stats=m3.adapt_mesh(fine,coarse;vertex_entities=owners,niter=6,strict=true)
    @test stats.collapses>0 && stats.unresolved_edges==0 && 1<stats.iterations<=6
    @test size(result.tris,2)==size(fine.tris,2)-2*stats.collapses
    @test Tessella.validate(result).ok && result.seg_tag==fine.seg_tag
    @test preserved ⊆ Set(Tuple(p) for p in eachcol(result.coords))
    @test result.coords[:,result.segs[:]]==fine.coords[:,fine.segs[:]]
    for tag in (11,12)
        x,y=@view(result.coords[1,:]),@view(result.coords[2,:])
        areas=map(eachcol(result.tris[:,result.tri_tag.==tag])) do (a,b,c)
            ((x[b]-x[a])*(y[c]-y[a])-(y[b]-y[a])*(x[c]-x[a]))/2
        end
        @test all(>(0),areas) && sum(areas)≈0.5
    end
    # No stored segments. Preserve outer boundary and inter-region vertices
    # inferred from connectivity alone, including in a vertical plane.
    vertical=Tessella.Mesh(fine.coords[[3,1,2],:];tris=fine.tris,tri_tag=fine.tri_tag)
    v,stats=m3.adapt_mesh(vertical,coarse;niter=3)
    @test stats.collapses>0 && Tessella.validate(v).ok
    @test all(i->vertical.coords[:,i] in eachcol(v.coords),fine.segs)
    folded=deepcopy(vertical)
    folded.coords[1,interior]=0.01
    unchanged,stats=m3.adapt_mesh(folded,coarse;niter=4)
    @test stats.collapses==0 && unchanged.tris==folded.tris
    none,stats=m3.adapt_mesh(fine,coarse;niter=0)
    @test stats.iterations==0 && none.tris==fine.tris
    # A coarse size bound contracts interior triangles while preserving GEO
    # classification through a second invocation, then a finer size resplits.
    mktempdir() do dir
        path=joinpath(dir,"coarsen.geo")
        source=replace(_ADAPT_SQUARE_GEO,"0.45"=>"0.1")
        write(path,source)
        before=Tessella.execute_geo(path)
        command="AdaptMesh {6} {1} {{0.5,0.8,0.8}} {4,0};\n"
        write(path,source*command)
        after=Tessella.execute_geo(path)
        @test isempty(after.errors) && size(after.mesh.tris,2)<size(before.mesh.tris,2)
        @test Tessella.validate(after.mesh).ok
        old_nodes,old_cells=_adapt_identities(before)
        new_nodes,new_cells=_adapt_identities(after)
        @test all(get(old_nodes,k,0)==v for (k,v) in new_nodes)
        @test all(get(new_cells,k,0)==v for (k,v) in old_cells if k[1] in (15,1))
        @test all(haskey(old_cells,k) ? old_cells[k]==v : v>maximum(values(old_cells))
                  for (k,v) in new_cells)
        @test _adapt_physical_tags(after.model.meshing.mesh_authority.mesh)[(2,1)]==Int32[23]
        write(path,source*command*"AdaptMesh {6} {1} {{0.5,0.08,0.08}} {1,0};\n")
        refined=Tessella.execute_geo(path)
        @test isempty(refined.errors) && size(refined.mesh.tris,2)>size(after.mesh.tris,2)
        @test Tessella.validate(refined.mesh).ok
        final_nodes,final_cells=_adapt_identities(refined)
        @test all(get(final_nodes,k,0)==v for (k,v) in new_nodes)
        @test all(get(final_cells,k,0)==v for (k,v) in old_cells if k[1]==15)
    end
end

# A tilted plane away from the origin is still a plane. The normal of the
# first triangle tilted by the coordinate rounding over its edge length, so
# these grids were reported folded and kept all their triangles.
@testset "AdaptMesh coarsens tilted planes away from the origin" begin
    m3=Tessella.Mesh3D
    n=20;h=1/n
    id(i,j)=(j-1)*(n+1)+i
    grid=zeros(3,(n+1)^2)
    for j in 1:n+1, i in 1:n+1
        grid[1,id(i,j)]=(i-1)*h;grid[2,id(i,j)]=(j-1)*h
    end
    cells=Int32[]
    for j in 1:n, i in 1:n
        append!(cells,(id(i,j),id(i+1,j),id(i+1,j+1),id(i,j),id(i+1,j+1),id(i,j+1)))
    end
    tris=reshape(cells,3,:)
    R=[cos(0.3) 0 sin(0.3);0 1 0;-sin(0.3) 0 cos(0.3)]*
      [1 0 0;0 cos(0.7) -sin(0.7);0 sin(0.7) cos(0.7)]
    # A first triangle 1e-5 of a cell wide, from a point near its corner.
    a,b,c=tris[:,1]
    q=grid[:,a]+1e-5*(grid[:,b]-grid[:,a])+1e-5*(grid[:,c]-grid[:,a])
    small=hcat(grid,q);s=Int32(size(small,2))
    fan=hcat(Int32[a,b,s],Int32[b,c,s],Int32[c,a,s],tris[:,2:end])
    for (coords,cells) in ((R*grid,tris),(R*grid.+[1e3,0,0],tris),
                           (R*grid.+[1e6,-2e6,3e6],tris),(R*small.+[0.3,0.7,0.2],fan))
        m=Tessella.Mesh(coords;tris=cells,tri_tag=ones(Int32,size(cells,2)))
        out,stats=m3.adapt_mesh(m,Tessella.ConstantSize(0.3);niter=4)
        @test Tessella.validate(out).ok
        @test stats.collapses>0 && size(out.tris,2)<size(cells,2)÷4
    end
    # A fold one hundredth of a cell high still stops the collapse.
    folded=R*grid.+[1e6,-2e6,3e6]
    folded[:,id(11,11)]+=R*[0,0,h/100]
    m=Tessella.Mesh(folded;tris,tri_tag=ones(Int32,size(tris,2)))
    out,stats=m3.adapt_mesh(m,Tessella.ConstantSize(0.3);niter=4)
    @test stats.collapses==0 && out.tris==tris
end

# A narrow stretched band is approached by bisection and metric edge flips.
# Bisection alone cascaded needles across the band: 90,576 triangles with
# quality 5e-16 and 1,846 rejected splits for this input. Gmsh's BAMG gives
# 122 triangles but leaves 13% of its edges above sqrt(2) in this metric;
# unit-length equilateral triangles would need about 47.
@testset "AdaptMesh resolves a narrow anisotropic band" begin
    function square(command)
        mktempdir() do dir
            path=joinpath(dir,"band.geo")
            write(path,replace(_ADAPT_SQUARE_GEO,"0.45"=>"0.1")*command)
            return Tessella.execute_geo(path)
        end
    end
    function qualities(m)
        map(eachcol(m.tris)) do (a,b,c)
            pa,pb,pc=(m.coords[:,i] for i in (a,b,c))
            u,v=pb-pa,pc-pa
            area=abs(u[1]*v[2]-u[2]*v[1])/2
            4sqrt(3)*area/(sum(abs2,u)+sum(abs2,v)+sum(abs2,pc-pb))
        end
    end
    r=square("AdaptMesh {1} {1} {{0.05,0.005,0.25}} {3,0};\n")
    @test isempty(r.errors) && isempty(r.warnings)
    m=r.mesh
    @test Tessella.validate(m).ok
    # Bisection overshoots: before the guarded coarsening after refinement,
    # 91% of the 552 triangles' edges were below 1/sqrt(2) in the metric.
    @test size(m.tris,2)<450
    @test minimum(qualities(m))>1e-3
    x,y=@view(m.coords[1,:]),@view(m.coords[2,:])
    @test sum(eachcol(m.tris)) do (a,b,c)
        abs((x[b]-x[a])*(y[c]-y[a])-(y[b]-y[a])*(x[c]-x[a]))/2
    end≈1
    # The band is resolved. A unit metric length bounds the extent of each
    # edge normal to the plane by the largest normal size along it.
    h(d)=d>=0.05 ? 0.25 : 0.005+0.245*d/0.05
    @test all(eachcol(m.tris)) do (a,b,c)
        all(abs(x[i]-x[j])<=h(max(abs(x[i]-0.5),abs(x[j]-0.5)))*(1+1e-6)
            for (i,j) in ((a,b),(b,c),(c,a)))
    end
    @test _adapt_physical_tags(r.model.meshing.mesh_authority.mesh)[(2,1)]==Int32[23]
end

# Flips never cross an embedded Curve. Rating candidates by lengths
# integrated edge by edge once flipped a band triangle into a sliver whose
# apex was a rounded midpoint; eight of its splits were then rejected.
@testset "AdaptMesh flips keep embedded curves resolvable" begin
    r=mktempdir() do dir
        path=joinpath(dir,"embedded.geo")
        embedded="""
            Point(10)={0.25,0.25,0,0.1}; Point(11)={0.75,0.75,0,0.1};
            Line(10)={10,11}; Line{10} In Surface{1};
            Physical Curve(7)={10};
            Mesh 2;
            """
        write(path,replace(_ADAPT_SQUARE_GEO,"0.45"=>"0.1","Mesh 2;"=>embedded)*
            "AdaptMesh {1} {1} {{0.2,0.02,0.25}} {3,0};\n")
        Tessella.execute_geo(path)
    end
    @test isempty(r.errors) && isempty(r.warnings)
    m=r.mesh
    @test Tessella.validate(m).ok
    wire=m.segs[:,m.seg_tag.==10]
    @test size(wire,2)>=4
    @test all(i->m.coords[1,i]==m.coords[2,i],wire)
    @test sum(c->hypot(m.coords[:,c[1]]-m.coords[:,c[2]]...),eachcol(wire))≈sqrt(0.5)
    @test _adapt_physical_tags(r.model.meshing.mesh_authority.mesh)[(1,10)]==Int32[7]
end

# Levelset metrics depend on relative position only. Translate the mesh and
# every levelset and compare the metric at corresponding points.
@testset "AdaptMesh levelset metrics are translation invariant" begin
    geo=Tessella.GeoExec
    base=nothing
    for offset in (0.0,1.0,100.0)
        ct=Tessella.IO._GeoNumericContext()
        o=offset
        geo._geo_exec_levelset!("Levelset Plane(1) = {1,0,0,$(-0.5-o)};",ct)
        geo._geo_exec_levelset!("Levelset MathEval(2) = \"(x-$o)*(x-$o)+2*(y-$o)*(y-$o)\";",ct)
        geo._geo_exec_levelset!("Levelset Sphere(3) = {{$(0.5+o),$(0.5+o),0},0.4};",ct)
        mesh=Tessella.Mesh([0. 1 1 0; 0 0 1 1; 0 0 0 0].+[o,o,0];tris=Int32[1 1;2 3;3 4])
        values=Float64[]
        for (t,id,p) in ((1,1,[0.5,0.1,0.5]),(2,2,[48.0,0.01,1.0]),(3,3,[0.5,0.1,0.5,6.0]),
                         (4,3,[0.5,0.1,0.5,12.0,0.25]),(5,1,[0.5,0.1,0.5]),(6,1,[0.5,0.1,0.5]))
            f=geo._adapt_levelset_field(mesh,ct,[t],[id],[p],"test")
            for (x,y) in ((0.25,0.5),(0.75,0.3),(0.9,0.6))
                g=Tessella.metric_at(f,x+o,y+o,0.0)
                append!(values,(g.m11,g.m22,g.m12))
            end
        end
        if base===nothing
            base=values
        else
            @test values≈base rtol=1e-4
        end
    end
end

const _ADAPT_ALL_GEO="""
Point(1)={0,0,0,0.2};Point(2)={1,0,0,0.2};
Point(3)={1,1,0,0.2};Point(4)={0,1,0,0.2};
Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
Physical Curve("bottom",17)={1}; Physical Surface("plate",23)={1};
Mesh.Algorithm=6;
Mesh 2;
"""

# Gmsh 4.15.2 regenerates every dimension from CAD with BAMG/MMG under the
# metric, then restores its options and renumbers. Tessella uses its native
# metric algorithm 7 in both dimensions. Compare invariants, not elements.
@testset "AdaptMesh meshAll regenerates the CAD mesh" begin
    function run(body)
        mktempdir() do dir
            path=joinpath(dir,"all.geo")
            write(path,_ADAPT_ALL_GEO*body)
            return Tessella.execute_geo(path)
        end
    end
    before=run("")
    plane="Levelset Plane(1) = {1,0,0,-0.5};\n"
    r=run(plane*"AdaptMesh {6} {1} {{0.2,0.04,0.2}} {2,1};\nalgo=Mesh.Algorithm;\n" *
          "lcp=Mesh.MeshSizeFromPoints;\n")
    @test isempty(r.errors) && isempty(r.warnings)
    m=r.mesh
    @test Tessella.validate(m).ok
    @test r.values["algo"]==6 && r.values["lcp"]==1
    x,y=@view(m.coords[1,:]),@view(m.coords[2,:])
    @test sum(eachcol(m.tris)) do (a,b,c)
        abs((x[b]-x[a])*(y[c]-y[a])-(y[b]-y[a])*(x[c]-x[a]))/2
    end≈1
    # The boundary curves were remeshed under the metric as well: the
    # bottom curve has more nodes near x = 0.5 than the coarse input.
    bottom(m)=sort!(m.coords[1,m.coords[2,:].==0])
    @test length(bottom(m))>length(bottom(before.mesh))
    @test minimum(diff(bottom(m)))<0.06
    @test maximum(diff(bottom(m)))>0.1
    @test size(m.tris,2)>size(before.mesh.tris,2)
    phys=_adapt_physical_tags(r.model.meshing.mesh_authority.mesh)
    @test phys[(1,1)]==Int32[17] && phys[(2,1)]==Int32[23]
    nodes,cells=_adapt_identities(r)
    @test sort!(collect(values(nodes)))==UInt64.(1:size(m.coords,2))
    # A failed regeneration restores the previous mesh and options.
    bad=run("Levelset MathEval(4) = \"sqrt(x-0.05)\";\n" *
            "AdaptMesh {6} {4} {{0.2,0.04,0.2}} {1,1};\nalgo=Mesh.Algorithm;\n")
    @test !isempty(bad.errors)
    @test bad.values["algo"]==6
    @test bad.mesh.coords==before.mesh.coords && bad.mesh.tris==before.mesh.tris
    @test bad.model.meshing.mesh_authority.carrier===bad.mesh
    @test _adapt_identities(bad)==_adapt_identities(before)
    # After rollback the original CAD, classification and mesh must still
    # support another regeneration in the same execution context.
    retry=run("Levelset MathEval(4) = \"sqrt(x-0.05)\";\n" *
              "AdaptMesh {6} {4} {{0.2,0.04,0.2}} {1,1};\n" * plane *
              "AdaptMesh {6} {1} {{0.2,0.04,0.2}} {2,1};\nalgo=Mesh.Algorithm;\n")
    @test retry.errors==bad.errors
    @test retry.values["algo"]==6
    @test retry.mesh.coords==m.coords && retry.mesh.tris==m.tris
    @test _adapt_identities(retry)==(nodes,cells)
    cube=Tessella.execute_geo(_adapt_write_geo(
        "Levelset Plane(1) = {1,0,0,-0.5};\nAdaptMesh {6} {1} {{0.3,0.25,0.6}} {1,1};\n"))
    @test isempty(cube.errors) && isempty(cube.warnings)
    @test Tessella.validate(cube.mesh).ok
    @test sum(t->Tessella.Mesh3D._adapt_signed_volume(cube.mesh.coords,t),
              eachcol(cube.mesh.tets))≈1
    @test _adapt_physical_tags(cube.model.meshing.mesh_authority.mesh)[(3,1)]==Int32[20]
    @test _adapt_physical_tags(cube.model.meshing.mesh_authority.mesh)[(2,1)]==Int32[10]
    # The Tessella form with the background sizing Field regenerates too.
    legacy=Tessella.execute_geo(_adapt_write_geo("AdaptMesh {1} {} {{}} {1,1};\n"))
    @test isempty(legacy.errors) && isempty(legacy.warnings)
    @test Tessella.validate(legacy.mesh).ok
    @test sum(t->Tessella.Mesh3D._adapt_signed_volume(legacy.mesh.coords,t),
              eachcol(legacy.mesh.tets))≈1
end

# Metric algorithm 7 certifies each boundary Curve cell against the tensor
# background. With a size slope of 0.8 the curve grader needed more than two
# tightenings; additive 2% steps stalled at a metric length of 1.0012 after
# eight attempts and the surface producer then threw.
@testset "Metric surfaces resolve steep tensor gradients on curves" begin
    # A scalar background had no curve certificate under algorithm 7 and
    # threw the same way, already at a slope of 0.32.
    for f in ("0.04+0.32*Fabs(x-0.5)","0.04+0.8*Fabs(x-0.5)")
        scalar=mktempdir() do dir
            path=joinpath(dir,"scalar.geo")
            write(path,"""
                Point(1)={0,0,0,0.2};Point(2)={1,0,0,0.2};Point(3)={1,1,0,0.2};Point(4)={0,1,0,0.2};
                Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
                Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
                Field[1]=MathEval;Field[1].F="$f";Background Field=1;Mesh.Algorithm=7;
                Mesh 2;
                """)
            Tessella.execute_geo(path)
        end
        @test isempty(scalar.errors) && Tessella.validate(scalar.mesh).ok
        xs,ys=@view(scalar.mesh.coords[1,:]),@view(scalar.mesh.coords[2,:])
        @test sum(eachcol(scalar.mesh.tris)) do (a,b,c)
            abs((xs[b]-xs[a])*(ys[c]-ys[a])-(ys[b]-ys[a])*(xs[c]-xs[a]))/2
        end≈1
    end
    f="1/(0.04+0.8*Fabs(x-0.5))^2"
    r=mktempdir() do dir
        path=joinpath(dir,"steep.geo")
        write(path,"""
            Point(1)={0,0,0,0.2};Point(2)={1,0,0,0.2};Point(3)={1,1,0,0.2};Point(4)={0,1,0,0.2};
            Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
            Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
            Field[1]=MathEvalAniso;Field[1].M11="$f";Field[1].M22="$f";Field[1].M33="1";
            Field[1].M12="0";Field[1].M13="0";Field[1].M23="0";
            Background Field=1;Mesh.Algorithm=7;
            Mesh 2;
            """)
        Tessella.execute_geo(path)
    end
    @test isempty(r.errors)
    m=r.mesh
    @test Tessella.validate(m).ok
    # Each bottom cell has unit metric length at most, so its extent is
    # bounded by the largest size along it.
    bottom=sort!(m.coords[1,m.coords[2,:].==0])
    h(x)=0.04+0.8*abs(x-0.5)
    @test all(i->bottom[i+1]-bottom[i]<=max(h(bottom[i]),h(bottom[i+1]))*(1+1e-9),
              1:length(bottom)-1)
    x,y=@view(m.coords[1,:]),@view(m.coords[2,:])
    @test sum(eachcol(m.tris)) do (a,b,c)
        abs((x[b]-x[a])*(y[c]-y[a])-(y[b]-y[a])*(x[c]-x[a]))/2
    end≈1
end
