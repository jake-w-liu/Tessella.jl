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
# Three boundary points in a row can also make a face that the rounding of the
# parameters turned over: the wall of a cylinder at 8e7 from the origin, trimmed by
# a Boolean, was refused ("edge mismatch"). The sweep joins the middle point to the
# neighbour across the long edge.
@testset "meshGeneratorPeriodic swaps faces without area and turned over" begin
    M=Tessella.Mesh2D
    for low in (0.0,-1e-16)
        m=M._GmshBDS()
        for (i,(u,v)) in enumerate(((0.0,0.0),(1.0,0.0),(2.0,low),(1.0,1.0)))
            M._gmsh_bds_add_point!(m,i,u,v,u,v,0.0;deg=Int8(1),tag=1)
        end
        M._gmsh_bds_add_triangle!(m,Int32(1),Int32(2),Int32(3))
        M._gmsh_bds_add_triangle!(m,Int32(1),Int32(3),Int32(4))
        @test M._gmsh_bds_swap_flat_faces!(m)
        @test sort!([sort!(collect(f)) for f in M._gmsh_bds_faces(m)])==[[1,2,4],[2,3,4]]
        @test !M._gmsh_bds_swap_flat_faces!(m)
    end
end
# meshGFace remeshes an OCC face whose Delaunay-family mesh fails isMeshValid
# with MeshAdapt (Mesh.AlgorithmSwitchOnFailure). A cone with top radius 1e-3
# at Mesh.MeshSizeMax 0.3 is such a face in Gmsh 4.15.2 (654 frontal
# triangles, then 460 from MeshAdapt). Tessella kept the face for an older
# producer whose mesh had 11 triangles facing inward, and generate(3) failed.
@testset "meshGeneratorPeriodic switches an invalid cone face to MeshAdapt" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.model.occ.add_cone(0,0,0,0,0,1,1,1e-3);A.model.occ.synchronize()
        A.option("Mesh.MeshSizeMax",0.3)
        A.mesh.generate(2)
        tags,xyz,_=A.mesh.get_nodes()
        position=Dict(Int(tags[i])=>(xyz[3i-2],xyz[3i-1],xyz[3i]) for i in eachindex(tags))
        _,_,nodes=A.mesh.get_elements(2,1)
        inward=0
        for k in 1:3:length(nodes[1])
            a,b,c=(position[Int(nodes[1][k+j])] for j in 0:2)
            center=(a.+b.+c)./3;r=hypot(center[1],center[2])
            normal=(center[1]/r,center[2]/r,1-1e-3)
            e1=b.-a;e2=c.-a
            n=(e1[2]*e2[3]-e1[3]*e2[2],e1[3]*e2[1]-e1[1]*e2[3],e1[1]*e2[2]-e1[2]*e2[1])
            sum(n.*normal)<0 && (inward+=1)
        end
        @test length(nodes[1])>0
        @test inward==0
        A.mesh.generate(3)
        _,tets,_=A.mesh.get_elements(3)
        @test sum(length,tets)>0
    finally
        A.finalize()
    end
end

# Mesh.AlgorithmSwitchOnFailure=0 keeps the Frontal-Delaunay mesh of that
# cone face: 654 triangles in Gmsh 4.15.2, some facing inward.
@testset "Mesh.AlgorithmSwitchOnFailure=0 keeps the frontal cone face" begin
    function face_triangles(open!)
        A.initialize()
        try
            A.option("General.Terminal",0)
            open!()
            return sum(length,A.mesh.get_elements(2,1)[2])
        finally
            A.finalize()
        end
    end
    api=face_triangles() do
        A.model.occ.add_cone(0,0,0,0,0,1,1,1e-3);A.model.occ.synchronize()
        A.option("Mesh.MeshSizeMax",0.3);A.option("Mesh.AlgorithmSwitchOnFailure",0)
        A.mesh.generate(2)
    end
    geo=face_triangles() do
        path=joinpath(mktempdir(),"cone.geo")
        write(path,"""SetFactory("OpenCASCADE");
            Cone(1)={0,0,0, 0,0,1, 1, 0.001};
            Mesh.MeshSizeMax=0.3; Mesh.AlgorithmSwitchOnFailure=0;
            Mesh 2;
            """)
        A.open(path)
        @test A.option("Mesh.AlgorithmSwitchOnFailure")==0
    end
    @test EXACT ? api==geo==654 : api==geo && abs(api-654)<=20
end

# An initial mesh (Mesh.Algorithm 3) is judged as well, also on a face without a seam.
# Counts of Gmsh 4.15.2: 80 triangles of the initial mesh, 972 of MeshAdapt.
@testset "Mesh.Algorithm=3 falls back to MeshAdapt on an open sheet" begin
    function sheet_triangles(keep)
        A.initialize()
        try
            A.option("General.Terminal",0)
            path=joinpath(mktempdir(),"sheet.geo")
            write(path,"""SetFactory("OpenCASCADE");
                For i In {0:8}
                  Point(i+1)={Cos(i*0.62), Sin(i*0.62), 0};
                EndFor
                Spline(1)={1:9};
                Extrude {0,0,9} { Curve{1}; }
                Mesh.MeshSizeMax=0.35; Mesh.Algorithm=3; Mesh.AlgorithmSwitchOnFailure=$(keep ? 0 : 1);
                """)
            A.open(path);A.mesh.generate(2)
            return sum(length,A.mesh.get_elements(2)[2])
        finally
            A.finalize()
        end
    end
    @test sheet_triangles(true)==80
    @test sheet_triangles(false)==972
end
end
