# Warm allocation bounds for geometric kernels, including degenerate and extreme-scale inputs.

using Test
using Tessella
using Random: MersenneTwister
using Tessella.Predicates: orient2, orient3, diametral_sign
using Tessella.MeshTypes: tet_dihedral_extrema, tet_radius_edge, tet_circumradius,
                          triangle_area, tet_signed_volume
using Tessella.Mesh2D: _quality_frame2, _circumcenter2, _radius_edge2, _encroaches
using Tessella.Mesh3D: _rb_dedup_surface, _rb_build_regions, _rb_side_float,
                       _rb_edge_pierces
using Tessella.Geometry: box_surface

@testset "hot kernels allocate nothing after warm-up" begin
    # `measure` specializes on the closure type so the harness itself adds no
    # dynamic dispatch or return boxing to the measurement.
    measure(f)=(f(); @allocated f())
    # Scales inside the expansion magnitude guard (2^-230..2^300 for orient3);
    # beyond it the predicates deliberately use the allocating BigInt path.
    for scale in (1.0,1e-60,1e60,1e-20,1e20)
        a=(0.1,0.2,0.3).*scale;b=(0.9,0.2,0.3).*scale
        c=(0.1,0.7,0.3).*scale;d=(0.4,0.4,0.3).*scale  # exactly coplanar
        e=(0.4,0.4,0.9).*scale
        @test measure(()->orient3(a,b,c,d))==0
        @test measure(()->orient3(a,b,c,e))==0
        @test measure(()->tet_dihedral_extrema(a,b,c,e))==0
        @test measure(()->tet_radius_edge(a,b,c,e))==0
        @test measure(()->tet_circumradius(a,b,c,e))==0
        @test measure(()->triangle_area(a,b,c))==0
        @test measure(()->tet_signed_volume(a,b,c,e))==0
        p=(0.1,0.2).*scale;q=(0.9,0.2).*scale;r=(0.5,0.2).*scale;t=(0.5,0.6).*scale
        right=(0.1,0.6).*scale # right angle at p: exact zero diametral product
        @test measure(()->orient2(p,q,r))==0
        @test measure(()->orient2(p,q,t))==0
        @test measure(()->_quality_frame2(p,q,t))==0
        @test measure(()->_circumcenter2(p,q,t))==0
        @test measure(()->_radius_edge2(p,q,t))==0
        @test measure(()->_encroaches(p,q,t))==0
        @test measure(()->_encroaches(p,q,right))==0
    end
    # diametral test at a lattice right angle and at a grazing point
    @test measure(()->diametral_sign((1.0,0.0),(0.0,1.0),(0.0,0.0)))==0
    @test measure(()->diametral_sign((1.0,0.0),(0.0,1.0),(0.0,2^-60)))==0
    # conformity-gate decisions on a faceted box
    surface=box_surface(0,2,0,1,0,1)
    Px,Py,Pz,facets=_rb_dedup_surface(surface)
    regions=_rb_build_regions(Px,Py,Pz,facets)
    region=regions[1];probe=(0.3,0.4,0.6);on_plane=(Px[1],Py[1],Pz[1])
    @test measure(()->_rb_side_float(region.plane,probe))==0
    @test measure(()->_rb_side_float(region.plane,on_plane))==0
    Qx=vcat(Px,[0.5,0.7]);Qy=vcat(Py,[0.5,0.2]);Qz=vcat(Pz,[-0.5,0.4])
    # distinct names: reusing `p`/`q` here would make the loop closures above
    # capture reassigned (boxed) locals and measure the harness, not the kernel
    edge_p=Int32(length(Qx)-1);edge_q=Int32(length(Qx))
    @test measure(()->_rb_edge_pierces(region,Qx,Qy,Qz,edge_p,edge_q))==0
end

@testset "Planar triangulation temporary allocation budget" begin
    if Base.JLOptions().compile_enabled!=3
        rng=MersenneTwister(492145)
        xs=rand(rng,1024);ys=rand(rng,1024)
        mesh=Tessella.Mesh2D.triangulate(xs,ys)
        @test Tessella.MeshTypes.nnodes(mesh)==1024 && Tessella.MeshTypes.ntris(mesh)>0
        Tessella.Mesh2D.triangulate(xs,ys)
        @test (@allocated Tessella.Mesh2D.triangulate(xs,ys))<=1_000_000
    end
end

@testset "Model volume passes allocate per mesh, not per cell" begin
    # A cube of 8x8x8 cells, six tetrahedra each.
    n=8;point(i,j,k)=Int32(1+i+(n+1)*(j+(n+1)*k))
    coords=Matrix{Float64}(undef,3,(n+1)^3)
    for k in 0:n,j in 0:n,i in 0:n
        coords[:,point(i,j,k)].=(i/n,j/n,k/n)
    end
    # the six Kuhn tetrahedra around each cell's diagonal (0,0,0)-(1,1,1)
    tets=Matrix{Int32}(undef,4,6n^3)
    order=((1,0,0),(1,1,0),(0,1,0),(0,1,1),(0,0,1),(1,0,1))
    cell=0
    for k in 0:n-1,j in 0:n-1,i in 0:n-1
        corner(a,b,c)=point(i+a,j+b,k+c)
        for index in 1:6
            cell+=1
            tets[:,cell].=(corner(0,0,0),corner(order[index]...),
                           corner(order[mod1(index+1,6)]...),corner(1,1,1))
        end
    end
    M=Tessella.Model
    mixed=Tessella.Elements.MixedMesh(coords,[Tessella.Elements.ElementBlock(4,tets)])
    volume=M._model_mesh_volume(mixed,"warm")
    @test volume≈1 atol=1e-12
    @test (@allocations M._model_mesh_volume(mixed,"count"))<200
    # An interior face the fill already contains: the pass counts only it.
    counts=Dict{NTuple{3,Int32},Int}()
    for column in axes(tets,2),skip in 1:4
        key=M._tet_face_key(tets,column,skip);counts[key]=get(counts,key,0)+1
    end
    face=first(key for (key,count) in counts if count==2)
    constraints=(embedded_faces=[(0,0,face)],)
    mesh=Tessella.MeshTypes.Mesh(coords;tets=tets)
    @test M._model_native_embedded_face_graft(mesh,constraints,nothing)===mesh
    @test (@allocations M._model_native_embedded_face_graft(mesh,constraints,nothing))<200
end

@testset "Model bounds read each Curve's geometry once" begin
    M=Tessella.Model
    model=GeoModel()
    for (tag,xyz) in enumerate(((0,0,0),(1,0,0),(0,0,1),(0,-0.6,0.8)))
        add_point!(model,xyz...;tag=tag,mesh_size=1.0)
    end
    add_line!(model,1,2;tag=1)
    M.add_circle_arc!(model,2,1,4;tag=2)
    counts=map((11,2001)) do count
        for curve in (1,2)
            model.curve_params[curve]=collect(range(0.0,1.0;length=count))
        end
        M._model_mesh_bbox(model,"warm")
        @allocations M._model_mesh_bbox(model,"count")
    end
    @test counts[2]<=counts[1]+10
    # It is the box of the Points and of every stored node.
    nodes=reshape(vcat(M.model_value(model,1,1,model.curve_params[1]),
                       M.model_value(model,1,2,model.curve_params[2])),3,:)
    points=[collect(p) for p in values(model.points)]
    low=min.(minimum(nodes;dims=2)[:],reduce((a,b)->min.(a,b),points))
    high=max.(maximum(nodes;dims=2)[:],reduce((a,b)->max.(a,b),points))
    @test M._model_mesh_bbox(model,"box")==(low[1],high[1],low[2],high[2],low[3],high[3])
end

@testset "Curves of a Point follow the model's edits" begin
    M=Tessella.Model
    model=GeoModel()
    for tag in 1:4;add_point!(model,tag,tag^2,0;tag=tag,mesh_size=1.0);end
    add_line!(model,1,2;tag=1);add_line!(model,2,3;tag=2)
    @test sort(M._model_point_curves(model,2))==[1,2]
    add_line!(model,4,2;tag=3)
    @test sort(M._model_point_curves(model,2))==[1,2,3]
    delete!(model.curves,1)
    @test sort(M._model_point_curves(model,2))==[2,3]
    @test isempty(M._model_point_curves(model,1))
end
