module GmshPeriodicSurfaceChecks
using Test,Tessella
const A=Tessella.API

# OpenCASCADE faces with a period or a seam go through Gmsh's
# meshGeneratorPeriodic: boundary points walked across the seam and the poles,
# perturbed by the CRT rand() of Mesh.RandomSeed, DocRecord's divide-and-
# conquer triangulation, edge recovery, delaunayizeBDS, bowyerWatsonFrontal
# inside true_boundary, the seam copies folded back, laplaceSmoothing.
# Gmsh 4.15.2 (2-D, one face each): sphere of radius 1 at Mesh.MeshSizeMax
# 0.5 has 149 nodes and 316 triangles; torus (2, 0.5) at 0.6 has 128 and 322.
# Node positions pass through x87 sin/cos and Newton solves: bit-exact pins
# on Windows x86-64 only (platform rule), counts within a band elsewhere.
const EXACT=Sys.iswindows() && Sys.ARCH===:x86_64

function periodic_face(build,h)
    A.initialize()
    try
        A.option("General.Terminal",0)
        build(A.model.occ);A.model.occ.synchronize()
        A.option("Mesh.MeshSizeMax",h)
        A.mesh.generate(2)
        tags,xyz,_=A.mesh.get_nodes(2,1)
        _,elements,nodes=A.mesh.get_elements(2,1)
        k=argmin(tags)
        return (length(tags),length(elements[1]),Int(tags[k]),
                (xyz[3k-2],xyz[3k-1],xyz[3k]),Int.(nodes[1][1:3]))
    finally
        A.finalize()
    end
end

@testset "Periodic cylinder keeps curve and surface parameters" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.model.occ.add_cylinder(0,0,0,0,0,1,0.5)
        A.model.occ.synchronize()
        A.option("Mesh.MeshSizeMin",0.35)
        A.option("Mesh.MeshSizeMax",0.35)
        A.mesh.generate(2)
        # The seam's retained nodes carry one parameter each. The inserted
        # face nodes have two. Both pass through the periodic face producer.
        seam,_,u=A.mesh.get_nodes(1,2)
        face,xyz,uv=A.mesh.get_nodes(2,1)
        @test length(seam)==length(u)==2
        @test !isempty(face) && length(uv)==2length(face)
        @test A.model.get_value(2,1,uv) ≈ xyz atol=1e-12
        @test all(in(A.mesh.get_elements(2,1)[3][1]),seam)
        if EXACT
            # Gmsh 4.15.2, Windows x86-64, one thread.
            @test length(A.mesh.get_nodes()[1])==54
            @test length(face)==26
            @test length(A.mesh.get_elements(2,1)[2][1])==74
            @test u==[0.33333333333333254,0.6666666666666647]
            @test uv[1:2]==[5.658697747485618,0.5001930983283165]
        end
    finally
        A.finalize()
    end
end

@testset "meshGeneratorPeriodic: sphere and torus as Gmsh 4.15.2" begin
    n,t,first,p,cell=periodic_face(occ->occ.add_sphere(0,0,0,1),0.5)
    if EXACT
        @test (n,t)==(149,316)
        @test first==12
        @test p==(0.39149654066242695,-0.3014462638232502,-0.8694024434497272)
        @test cell==[1,145,106]
    else
        @test abs(n-149)<=6 && abs(t-316)<=12
    end
    n,t,first,p,cell=periodic_face(occ->occ.add_torus(0,0,0,2,0.5),0.6)
    if EXACT
        @test (n,t)==(128,322)
        @test first==34
        @test p==(-2.2706278436840406,-0.013528576907826256,-0.42040308636042156)
        @test cell==[9,100,10]
    else
        @test abs(n-128)<=6 && abs(t-322)<=12
    end
end
# The DocRecord perturbation is 1e-9 of the chart diagonal while the BDS
# points keep exact parameters. On a cylinder of radius 5e-5 the perturbed
# triangulation joins three consecutive seam points into a face of zero
# area, which the insertion kernel refused ("real triangle 1 not CCW") from
# scale 1e-4 down; Gmsh meshes the drilled block at every scale (1e-4: 5,388
# nodes, 10,776 triangles; 1e-6: 5,385 and 10,770).
@testset "meshGeneratorPeriodic swaps zero-area seam faces at small scales" begin
    for (scale,gmsh_triangles) in ((1e-4,10_776),(1e-6,10_770))
        A.initialize()
        try
            A.option("General.Terminal",0)
            b=A.model.occ.add_box(0,0,0,2scale,2scale,2scale)
            d=A.model.occ.add_cylinder(scale,scale,-scale,0,0,4scale,0.5scale)
            A.model.occ.cut([(3,b)],[(3,d)]);A.model.occ.synchronize()
            A.option("Mesh.MeshSizeMin",0.08scale);A.option("Mesh.MeshSizeMax",0.08scale)
            A.mesh.generate(2)
            _,elements,_=A.mesh.get_elements(2)
            triangles=sum(length,elements)
            @test abs(triangles-gmsh_triangles)<=0.01gmsh_triangles
        finally
            A.finalize()
        end
    end
end
end
