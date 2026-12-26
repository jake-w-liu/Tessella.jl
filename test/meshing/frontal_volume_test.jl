module FrontalVolumeTest

using Test, Tessella
using Tessella.Elements: read_mixed_msh
const A=Tessella.API
const M=Tessella.Mesh3D
const MT=Tessella.MeshTypes

@testset "advancing a triangular front" begin
    # The first open face is the unit equilateral triangle in z=0.
    # The fourth vertex leaves room for a regular tetrahedron over it.
    coords=[0. 1. 0.5 0.5; 0. 0. sqrt(3)/2 sqrt(3)/6; 0. 0. 0. 2.]
    mesh=Mesh(coords;tets=reshape(Int32[4,1,3,2],4,1),tet_tag=Int32[19])
    crc=mesh_crc(mesh)
    field=(x,y,z)->1.
    result=M._refine_frontal3(mesh,field;return_numbers=true,
        node_numbers=UInt64[12,15,14,13],node_high_water=UInt64(24),
        element_numbers=UInt64[33],element_high_water=UInt64(40))
    front=result.mesh
    @test MT.validate(front).ok
    @test front.coords[:,1:4]==coords
    @test front.coords[:,5]≈[.5,sqrt(3)/6,sqrt(2/3)]
    @test any(t->Set(t)==Set([1,2,3,5]),eachcol(front.tets))
    @test M._single_tet_faces(front.tets)==M._single_tet_faces(mesh.tets)
    @test all(==(19),front.tet_tag)
    @test result.node_numbers[1:5]==[12,15,14,13,25]
    @test minimum(result.element_numbers)>40
    @test allunique(result.element_numbers)
    @test length(result.element_numbers)==MT.ntets(front)
    @test_throws ArgumentError M._refine_frontal3(mesh,field;max_nodes=4)
    @test_throws ArgumentError M._refine_frontal3(mesh,field;max_tets=3)
    @test_throws ArgumentError M._refine_frontal3(mesh,(x,y,z)->NaN)
    @test_throws ArgumentError M._refine_frontal3(mesh,field;node_numbers=[1,2,3,3])
    @test_throws OverflowError M._refine_frontal3(mesh,field;node_high_water=typemax(UInt64))
    @test mesh_crc(mesh)==crc

    # The shared triangle starts two fronts, both when it separates
    # material tags and when it is protected inside a single material.
    paired=hcat(coords,[.5,sqrt(3)/6,-2.])
    faces=Set([(Int32(1),Int32(2),Int32(3))])
    for (tags,protected) in ((Int32[7,8],empty(faces)),(Int32[7,7],faces))
        both=Mesh(paired;tets=Int32[4 5; 1 1; 3 2; 2 3],tet_tag=tags)
        refined=M._refine_frontal3(both,field;protected_faces=protected)
        @test MT.validate(refined).ok
        @test M._single_tet_faces(refined.tets)==M._single_tet_faces(both.tets)
        sharing=findall(t->all(i->i in t,1:3),eachcol(refined.tets))
        @test sort(refined.tet_tag[sharing])==tags
        heights=[refined.coords[3,only(filter(>(3),cell))] for cell in eachcol(refined.tets[:,sharing])]
        @test sort(heights)≈[-sqrt(2/3),sqrt(2/3)]
    end
end

@testset "frontal size field around an interior void" begin
    block=M.mesh_box(0,3,0,3,0,3;hmax=1.8)
    in_void(m,t)=all(ax->1<sum(m.coords[ax,v] for v in t)/4<2,1:3)
    keep=[!in_void(block,t) for t in eachcol(block.tets)]
    domain=Mesh(block.coords;tets=block.tets[:,keep])
    result=M._refine_frontal3(domain,(x,y,z)->.4+.12x)
    @test MT.nnodes(result)>MT.nnodes(domain)
    @test !any(t->in_void(result,t),eachcol(result.tets))
    @test Tessella.Model._model_mesh_volume(result,"hollow box")≈26
    @test M._single_tet_faces(domain.tets)==M._single_tet_faces(result.tets)
end

function box(h;thickness=1.,embedded=false)
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.option("Mesh.MeshSizeMin",h)
        A.option("Mesh.MeshSizeMax",h)
        A.option("Mesh.Algorithm3D",4)
        A.model.occ.add_box(0,0,0,1,1,thickness)
        if embedded
            p=A.model.occ.add_point(.2,.5,.5)
            q=A.model.occ.add_point(.8,.5,.5)
            line=A.model.occ.add_line(p,q)
        end
        A.model.occ.synchronize()
        embedded && A.mesh.embed(1,[line],3,1)
        A.mesh.generate(3)
        types,elements,nodes=A.mesh.get_elements(3)
        @test types==[4]
        tags=only(elements)
        @test allunique(tags)
        volumes=A.mesh.get_element_qualities(tags,"volume")
        @test minimum(volumes)>0
        @test sum(volumes)≈thickness atol=1e-12
        quality=A.mesh.get_element_qualities(tags,"gamma")
        @test minimum(quality)>0.04
        @test sum(quality)/length(quality)>(thickness==1 ? .6 : .25)
        tets=reshape(Int32.(only(nodes)),4,:)
        tris=reshape(Int32.(only(A.mesh.get_elements(2)[3])),3,:)
        @test M._single_tet_faces(tets)==sort!([M._sort3t(f...) for f in eachcol(tris)])
        if embedded
            edges=reshape(only(A.mesh.get_elements(1,line)[3]),2,:)
            @test size(edges,2)>1
            for edge in eachcol(edges)
                @test any(t->all(v->v in t,edge),eachcol(tets))
            end
        end
        return length(tags),length(A.mesh.get_nodes(3,1)[1])
    finally
        A.finalize()
    end
end

@testset "frontal volume generation" begin
    coarse,inside=box(.25)
    fine,more=box(.2)
    @test fine>coarse>0
    @test more>inside>0
    box(.3;thickness=.05)
    box(.25;embedded=true)
end

# Fronts that meet close with cells of the scaffold. At this size one of them kept an
# edge of seven times the size; such cells now get points as with Algorithm3D = 1.
@testset "a closed front keeps the size" begin
    h=.07
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.option("Mesh.MeshSizeMin",h);A.option("Mesh.MeshSizeMax",h)
        A.option("Mesh.Algorithm3D",4)
        A.model.occ.add_box(0,0,0,1,1,1);A.model.occ.synchronize()
        A.mesh.generate(3)
        tags,xyz,_=A.mesh.get_nodes()
        at=Dict(t=>(xyz[3i-2],xyz[3i-1],xyz[3i]) for (i,t) in enumerate(tags))
        tets=reshape(only(A.mesh.get_elements(3)[3]),4,:)
        @test maximum(hypot((at[tets[i,t]].-at[tets[j,t]])...)
                      for t in axes(tets,2) for i in 2:4 for j in 1:i-1)<2.5h
        @test minimum(A.mesh.get_element_qualities(only(A.mesh.get_elements(3)[2]),"gamma"))>.1
    finally
        A.finalize()
    end
end

# Detached Surface and Volume production run on model copies. The faces
# whose mesh the orientation pass reverses are recorded per model object and
# decide the TetGen facets of each Volume fill. Frontal and metric generation
# keep the fill's cell order, and the initial and Delaunay fills of detached
# Regions read the record from their copy, so a lost record changed the mesh
# whenever General.NumThreads requested workers.
function parallel_mesh(build,algorithm,workers)
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.option("General.NumThreads",workers)
        A.option("Mesh.Algorithm3D",algorithm)
        A.option("Mesh.MeshSizeMin",.25)
        A.option("Mesh.MeshSizeMax",.25)
        build()
        A.model.occ.synchronize()
        adopted=Tessella.API._PARALLEL_ADOPTED[]
        A.mesh.generate(3)
        nodes=A.mesh.get_nodes()
        return (nodes[1],nodes[2],A.mesh.get_elements(2),A.mesh.get_elements(3)),
            Tessella.API._PARALLEL_ADOPTED[]-adopted
    finally
        A.finalize()
    end
end

function hollow_cube()
    A.model.occ.add_box(0,0,0,1,1,1)
    A.model.occ.add_sphere(.5,.5,.5,.3)
    A.model.occ.cut([(3,1)],[(3,2)])
end

function separate_bodies()
    A.model.occ.add_sphere(0,0,0,.6)
    A.model.occ.add_sphere(3,0,0,.6)
    A.model.occ.add_box(6,0,0,1,1,1)
end

@testset "General.NumThreads keeps detached volume production identical" begin
    for (build,algorithm) in ((hollow_cube,4),(hollow_cube,7),
                              (separate_bodies,1),(separate_bodies,3))
        serial,_=parallel_mesh(build,algorithm,1)
        detached,adopted=parallel_mesh(build,algorithm,4)
        @test adopted>0
        @test detached==serial
    end
end

@testset "CLI front3d and netgen select the same native front" begin
    mktempdir() do dir
        geo=joinpath(dir,"box.geo")
        write(geo,"""
            SetFactory("OpenCASCADE");
            Box(1) = {0,0,0,1,1,1};
            Mesh.MeshSizeMin = .25;
            Mesh.MeshSizeMax = .25;
            """)
        counts=map(("front3d","netgen","initial3d")) do algo
            out=joinpath(dir,algo*".msh")
            Tessella.CLI.main([geo,"-algo",algo,"-3","-o",out])
            mesh=read_mixed_msh(out)
            sum(size(b.nodes,2) for b in mesh.blocks if b.msh==4)
        end
        @test counts[1]==counts[2]>counts[3]>0
    end
end

end
