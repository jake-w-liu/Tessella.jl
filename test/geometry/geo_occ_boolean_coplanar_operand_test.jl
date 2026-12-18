module GeoOCCBooleanCoplanarOperandChecks
using Test,Tessella
const A=Tessella.API

function opened(f,text)
    path=tempname()*".geo"
    write(path,text)
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(path)
        f()
    finally
        A.finalize()
        rm(path;force=true)
    end
end

volumes()=[t for (_,t) in A.model.get_entities(3)]

# A `.geo` Boolean whose operand is itself a Boolean result resting on a
# coplanar box (Gmsh's examples/boolean/extend_field.geo). The operand
# snapshot for the analytic mesh path cannot be formed there: the
# triangle-soup Boolean refuses coplanar overlap. That must not stop the
# statement, since the conforming mesh never uses it. Gmsh 4.15.2: volumes 3, 10, 11.
@testset "Boolean of a Boolean operand on a coplanar box" begin
    opened("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,0.5};
        Sphere(2) = {1,1,0.5,0.4};
        BooleanDifference(3) = { Volume{1}; Delete; }{ Volume{2}; Delete; };
        Box(10) = {0.3,0.3,0.5, 0.1,0.1,0.05};
        BooleanFragments{ Volume{10}; Delete; }{ Volume{3}; Delete; }
        """) do
        @test volumes()==[3,10]
        @test Tuple(length(A.model.get_entities(d)) for d in 0:3)==(18,28,13,2)
    end
end

# Coaxial cylinders of equal radius share one carrier surface: a coax bore
# and the dielectric annuli lining it. Their lateral faces are imprinted
# with each other's circles and seams like coplanar faces (they were
# rejected as "coaxial cylinders (same-domain)" before). Expected volumes,
# masses and entity counts (points, curves, surfaces) are Gmsh 4.15.2's for
# the same `.geo` text; ASCENT's ref_coax_bend fixture fragments a pin, a
# bore and five such annuli.
const COAX_HEAD="SetFactory(\"OpenCASCADE\");\n"
const COAX_A="Cylinder(1)={0,0,0,0,0,0.02,0.0035};\n"
const COAX_CASES=[
    # b_coax_simple: a band of the bore — the middle lateral face is shared
    ("band", COAX_A*"Cylinder(2)={0,0,0.005,0,0,0.003,0.0035};\n"*
         "BooleanFragments{Volume{1,2};Delete;}{}",
     [2,3,4],[1.1545353002e-07,4.6181412008e-07,1.9242255003e-07],(4,7,7)),
    # the band's seam turned 0.5 rad: both seams split the shared face
    ("band, rotated seam", COAX_A*"Cylinder(2)={0,0,0.005,0,0,0.003,0.0035};\n"*
         "Rotate{{0,0,1},{0,0,0},0.5}{Volume{2};}\n"*
         "BooleanFragments{Volume{1,2};Delete;}{}",
     [2,3,4],[1.1545353002e-07,4.6181412008e-07,1.9242255003e-07],(6,10,8)),
    ("band, reversed axis", COAX_A*"Cylinder(2)={0,0,0.008,0,0,-0.003,0.0035};\n"*
         "BooleanFragments{Volume{1,2};Delete;}{}",
     [2,3,4],[1.1545353002e-07,4.6181412008e-07,1.9242255003e-07],(6,10,8)),
    ("band, operands reversed", COAX_A*"Cylinder(2)={0,0,0.005,0,0,0.003,0.0035};\n"*
         "Rotate{{0,0,1},{0,0,0},2.5}{Volume{2};}\n"*
         "BooleanFragments{Volume{2,1};Delete;}{}",
     [2,3,4],[1.1545353002e-07,4.6181412008e-07,1.9242255003e-07],(6,10,8)),
    ("partial overlap", COAX_A*"Cylinder(2)={0,0,0.015,0,0,0.01,0.0035};\n"*
         "BooleanFragments{Volume{1,2};Delete;}{}",
     [1,2,3],[1.9242255003e-07,5.7726765010e-07,1.9242255003e-07],(4,7,7)),
    ("touching end circles", COAX_A*"Cylinder(2)={0,0,0.02,0,0,0.01,0.0035};\n"*
         "BooleanFragments{Volume{1,2};Delete;}{}",
     [1,2],[7.6969020013e-07,3.8484510006e-07],(3,5,5)),
    ("shared base", COAX_A*"Cylinder(2)={0,0,0,0,0,0.005,0.0035};\n"*
         "BooleanFragments{Volume{1,2};Delete;}{}",
     [2,3],[1.9242255003e-07,5.7726765010e-07],(3,5,5)),
    ("identical, rotated seam", COAX_A*"Cylinder(2)={0,0,0,0,0,0.02,0.0035};\n"*
         "Rotate{{0,0,1},{0,0,0},0.5}{Volume{2};}\n"*
         "BooleanFragments{Volume{1,2};Delete;}{}",
     [1],[7.6969020013e-07],(4,6,4)),
    ("tilted axis far from the origin",
         "Cylinder(1)={100,1,1,1,2,3,0.5};\n"*
         "Cylinder(2)={100.5,2,2.5,1,2,3,0.5};\n"*
         "Rotate{{1,2,3},{100,1,1},0.7}{Volume{2};}\n"*
         "BooleanFragments{Volume{1,2};Delete;}{}",
     [1,2,3],[1.4693454198,1.4693454198,1.4693454198],(6,10,8)),
    ("annulus on the bore", COAX_A*"Cylinder(2)={0,0,0.005,0,0,0.003,0.005};\n"*
         "Cylinder(3)={0,0,0.005,0,0,0.003,0.0035};\n"*
         "BooleanDifference{Volume{2};Delete;}{Volume{3};Delete;}\n"*
         "BooleanFragments{Volume{1,2};Delete;}{}",
     [1,2],[7.6969020013e-07,1.2016591900e-07],(6,10,8)),
    ("union", COAX_A*"Cylinder(2)={0,0,0.015,0,0,0.01,0.0035};\n"*
         "BooleanUnion{Volume{1};Delete;}{Volume{2};Delete;}",
     [1],[9.6211275016e-07],(2,3,3)),
    ("difference", COAX_A*"Cylinder(2)={0,0,0.015,0,0,0.01,0.0035};\n"*
         "BooleanDifference{Volume{1};Delete;}{Volume{2};Delete;}",
     [1],[5.7726765010e-07],(2,3,3)),
    ("difference, reversed tool", COAX_A*"Cylinder(2)={0,0,0.025,0,0,-0.01,0.0035};\n"*
         "BooleanDifference{Volume{1};Delete;}{Volume{2};Delete;}",
     [1],[5.7726765010e-07],(3,4,3)),
    ("difference cuts the bore in two", COAX_A*
         "Cylinder(2)={0,0,0.005,0,0,0.003,0.0035};\n"*
         "Rotate{{0,0,1},{0,0,0},1}{Volume{2};}\n"*
         "BooleanDifference{Volume{1};Delete;}{Volume{2};Delete;}",
     [1,2],[4.6181412008e-07,1.9242255003e-07],(6,8,6)),
    ("intersection, rotated seam", COAX_A*"Cylinder(2)={0,0,0.015,0,0,0.01,0.0035};\n"*
         "Rotate{{0,0,1},{0,0,0},1}{Volume{2};}\n"*
         "BooleanIntersection{Volume{1};Delete;}{Volume{2};Delete;}",
     [1],[1.9242255003e-07],(4,6,4)),
    ("intersection, contained band", COAX_A*
         "Cylinder(2)={0,0,0.005,0,0,0.003,0.0035};\n"*
         "Rotate{{0,0,1},{0,0,0},1}{Volume{2};}\n"*
         "BooleanIntersection{Volume{1};Delete;}{Volume{2};Delete;}",
     [1],[1.1545353002e-07],(4,6,4)),
]

@testset "coaxial equal-radius cylinders — $name" for (name,body,tags,mass,counts) in COAX_CASES
    opened(COAX_HEAD*body) do
        @test volumes()==tags
        for (t,v) in zip(tags,mass)
            @test isapprox(A.model.occ.get_mass(3,t),v;rtol=1e-9)
        end
        @test Tuple(length(A.model.get_entities(d)) for d in 0:2)==counts
    end
end

# The band's partition: the two disks are shared walls, each bounding the
# band and one end piece, and with turned seams the band's lateral surface
# is two faces bounded by both seams.
@testset "coaxial fragments share their walls" begin
    opened(COAX_HEAD*COAX_A*"Cylinder(2)={0,0,0.005,0,0,0.003,0.0035};\n"*
           "Rotate{{0,0,1},{0,0,0},0.5}{Volume{2};}\n"*
           "BooleanFragments{Volume{1,2};Delete;}{}") do
        walls=[s for (_,s) in A.model.get_entities(2)
               if length(A.model.get_adjacencies(2,s)[1])==2]
        @test length(walls)==2
        @test all(s->A.model.get_type(2,s)=="Plane",walls)
        band=[s for (_,s) in A.model.get_entities(2)
              if A.model.get_adjacencies(2,s)[1]==[2]]
        @test length(band)==2
        @test all(s->A.model.get_type(2,s)=="Cylinder",band)
        @test sum(s->A.model.occ.get_mass(2,s),band)≈2π*0.0035*0.003 rtol=1e-9
    end
end

# A conforming tetrahedral mesh of the rotated-seam fragments: positive
# tetrahedra, each piece's mesh volume close to its exact volume, and every
# triangle of a shared wall a face of one tetrahedron on each side.
if Base.JLOptions().compile_enabled==1
    @testset "coaxial fragments mesh conformingly" begin
        opened(COAX_HEAD*COAX_A*"Cylinder(2)={0,0,0.005,0,0,0.003,0.0035};\n"*
               "Rotate{{0,0,1},{0,0,0},0.5}{Volume{2};}\n"*
               "BooleanFragments{Volume{1,2};Delete;}{}\n"*
               "Mesh.MeshSizeMax=0.0012;") do
            A.mesh.generate(3)
            tags,coords,_=A.mesh.get_nodes()
            X=Dict(Int(n)=>(coords[3k-2],coords[3k-1],coords[3k])
                   for (k,n) in enumerate(tags))
            owners=Dict{NTuple{3,Int},Vector{Int}}()
            nonpositive=0
            for v in volumes()
                et,_,en=A.mesh.get_elements(3,v)
                k=findfirst(==(4),et)
                @test k!==nothing
                nn=Int.(en[k]);vol=0.0
                for i in 1:4:length(nn)
                    a,b,c,d=(X[nn[i+j]] for j in 0:3)
                    u=b.-a;w=c.-a;z=d.-a
                    V=(u[1]*(w[2]*z[3]-w[3]*z[2])-u[2]*(w[1]*z[3]-w[3]*z[1])+
                       u[3]*(w[1]*z[2]-w[2]*z[1]))/6
                    V>0 || (nonpositive+=1)
                    vol+=V
                    q=nn[i:i+3]
                    for f in ((1,2,3),(1,2,4),(1,3,4),(2,3,4))
                        push!(get!(Vector{Int},owners,
                                   Tuple(sort([q[f[1]],q[f[2]],q[f[3]]]))),v)
                    end
                end
                @test isapprox(vol,A.model.occ.get_mass(3,v);rtol=0.03)
            end
            @test nonpositive==0
            @test all(o->length(o)<=2,values(owners))
            # each surface triangle is a face of the tetrahedra of exactly
            # the volumes the surface bounds
            nwall=0;mismatch=0
            for (_,s) in A.model.get_entities(2)
                up=sort(A.model.get_adjacencies(2,s)[1])
                et,_,en=A.mesh.get_elements(2,s)
                nn=Int.(en[findfirst(==(2),et)])
                for i in 1:3:length(nn)
                    key=Tuple(sort(nn[i:i+2]))
                    sort(get(owners,key,Int[]))==up || (mismatch+=1)
                    length(up)==2 && (nwall+=1)
                end
            end
            @test nwall>0
            @test mismatch==0
        end
    end
end
end
