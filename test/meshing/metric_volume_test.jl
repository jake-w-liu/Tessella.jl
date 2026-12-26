module MetricVolumeTest

using Test, Tessella
using Tessella.Elements: read_mixed_msh
const M=Tessella.Mesh3D
const MT=Tessella.MeshTypes
const S=Tessella.SizeField
const A=Tessella.API

struct Tensor{T} <: S.AbstractAnisoField
    metric::T
end
S.metric_at(field::Tensor,x,y,z)=field.metric

@testset "directional metric and fixed surface" begin
    block=M.mesh_box(0,1,0,1,0,1;hmax=1.8)
    original=mesh_crc(block)
    # The six-cell box has a single interior edge, the body diagonal.
    # Rotate the same eigenvalues so the short direction goes from
    # parallel to this diagonal to perpendicular to it.
    along=Tensor(S.Metric3(5.5,5.5,5.5,5.25,5.25,5.25))
    across=Tensor(S.Metric3(8.125,8.125,.25,-7.875,0.,0.))
    dense,stats=M._refine_metric3(block,along)
    coarse,other=M._refine_metric3(block,across)
    @test stats.splits>other.splits==0
    @test MT.ntets(dense)>MT.ntets(coarse)==6
    @test MT.validate(dense).ok
    @test dense.coords[:,1:8]==block.coords
    @test M._single_tet_faces(dense.tets)==M._single_tet_faces(block.tets)
    @test Tessella.Model._model_mesh_volume(dense,"adapted box")≈1
    fixed,protected=M._refine_metric3(block,along;protected_edges=[(1,8)])
    @test protected.splits==0
    @test (Int32(1),Int32(8)) in M._tet_edge_set(fixed)
    @test_throws ArgumentError M._refine_metric3(block,Tensor(ones(3,3)))
    @test_throws ArgumentError M._refine_metric3(block,S.FunctionSize((x,y,z)->NaN))
    @test_throws ArgumentError M._refine_metric3(block,along;max_nodes=8)
    @test_throws ArgumentError M._refine_metric3(block,along;max_tets=6)
    @test mesh_crc(block)==original
end

@testset "material interfaces, scale and translation" begin
    block=M.mesh_box(0,2,0,1,0,1;hmax=1.8)
    tags=repeat(Int32[3,5];inner=6)
    shared=intersect(M._single_tet_faces(block.tets[:,1:6]),
                     M._single_tet_faces(block.tets[:,7:end]))
    @test length(shared)==2
    for scale in (1e-3,1.,1e3)
        paired=Mesh((block.coords .+ 5).*scale;tets=block.tets,tet_tag=tags)
        adapted,stats=M._refine_metric3(paired,S.ConstantSize(.35scale))
        @test stats.splits>0
        @test MT.validate(adapted).ok
        @test adapted.coords[:,1:MT.nnodes(paired)]==paired.coords
        @test M._single_tet_faces(adapted.tets)==M._single_tet_faces(paired.tets)
        for tag in (3,5)
            cells=adapted.tets[:,adapted.tet_tag.==tag]
            @test all(f->f in M._single_tet_faces(cells),shared)
            volume=sum(M._adapt_signed_volume(adapted.coords,Tuple(c)) for c in eachcol(cells))
            @test volume≈scale^3
        end
    end
    fixed,_=M._refine_metric3(block,S.ConstantSize(.35);protected_faces=shared)
    @test all(f->M._tet_face_count(M._sorted_tet_faces(fixed.tets),f)==2,shared)
end

@testset "model dispatch retains the interior tensor" begin
    # Both fields have the same finest size, so a scalar-only route would
    # fill identical boundaries with the same cells.
    function tensor_box(transverse)
        model=GeoModel()
        Tessella.Model._model_occ_add_box!(model,0,0,0,1,1,1;tag=1)
        Tessella.Model._model_occ_synchronize!(model)
        model.meshing.algorithm_2d=6
        model.meshing.algorithm_3d=7
        field=S.MathEvalAnisoField(m11="25",m22=transverse,m33=transverse)
        mesh=Tessella.Model.mesh_model_volume(model,1;size_field=field)
        @test MT.validate(mesh).ok
        @test Tessella.Model._model_mesh_volume(mesh,"tensor box")≈1
        return mesh
    end
    uniform=tensor_box("25")
    stretched=tensor_box("2")
    @test M._single_tet_faces(uniform.tets)==M._single_tet_faces(stretched.tets)
    @test MT.ntets(uniform)>MT.ntets(stretched)
end

# The size inside grows from the surface next to a point, as MMG3D's gradation
# makes it. One mean size of the whole surface filled a box with one fine corner
# with that corner's size.
@testset "surface sizes grow into the volume" begin
    points=[(cos(3.0i),sin(5.0i),cos(7.0i)) for i in 1:200]
    sizes=[0.01+0.3*mod(0.618i,1) for i in 1:200]
    bound=M._AdaptSurfaceSize(points,sizes)
    for i in 1:50
        p=(1.5cos(11.0i),1.5sin(13.0i),1.5cos(17.0i))
        @test M._adapt_surface_size(bound,p,1,Inf)≈
            minimum(sizes[k]+log(1.3)*hypot((p.-points[k])...) for k in 1:200)
    end
    function cells(algorithm)
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.model.occ.add_box(0,0,0,1,1,1);A.model.occ.synchronize()
            A.mesh.set_size(A.model.get_entities(0),.3)
            A.mesh.set_size([(0,1)],.003)
            A.option("Mesh.Algorithm3D",algorithm)
            A.mesh.generate(3)
            return length(only(A.mesh.get_elements(3)[2]))
        finally
            A.finalize()
        end
    end
    @test cells(7)<3cells(1)
end

function generate(h;embed=false)
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.option("Mesh.Algorithm3D",7)
        A.option("Mesh.MeshSizeMin",h)
        A.option("Mesh.MeshSizeMax",h)
        A.model.occ.add_box(0,0,0,1,1,1)
        if embed
            p=A.model.occ.add_point(.2,.5,.5)
            q=A.model.occ.add_point(.8,.5,.5)
            line=A.model.occ.add_line(p,q)
        end
        A.model.occ.synchronize()
        embed && A.mesh.embed(1,[line],3,1)
        A.mesh.generate(3)
        types,ids,connectivity=A.mesh.get_elements(3)
        @test types==[4]
        @test allunique(only(ids))
        volumes=A.mesh.get_element_qualities(only(ids),"volume")
        @test minimum(volumes)>0
        @test sum(volumes)≈1 atol=1e-12
        gamma=A.mesh.get_element_qualities(only(ids),"gamma")
        @test minimum(gamma)>.04
        @test sum(gamma)/length(gamma)>.6
        cells=reshape(Int32.(only(connectivity)),4,:)
        tris=reshape(Int32.(only(A.mesh.get_elements(2)[3])),3,:)
        @test M._single_tet_faces(cells)==sort!([M._sort3t(f...) for f in eachcol(tris)])
        if embed
            chain=reshape(only(A.mesh.get_elements(1,line)[3]),2,:)
            @test size(chain,2)>1
            for e in eachcol(chain)
                @test any(t->all(i->i in t,e),eachcol(cells))
            end
        end
        return length(only(ids))
    finally
        A.finalize()
    end
end

@testset "volume metric adaptation from API and CLI" begin
    coarse=generate(.25)
    @test generate(.2)>coarse>0
    generate(.25;embed=true)
    mktempdir() do dir
        geo=joinpath(dir,"box.geo")
        write(geo,"""
            SetFactory("OpenCASCADE");
            Box(1) = {0,0,0,1,1,1};
            Mesh.MeshSizeMin = .25;
            Mesh.MeshSizeMax = .25;
            """)
        out=joinpath(dir,"adapted.msh")
        Tessella.CLI.main([geo,"-algo","mmg3d","-3","-o",out])
        mesh=read_mixed_msh(out)
        @test sum(size(b.nodes,2) for b in mesh.blocks if b.msh==4)==coarse
    end
end

end
