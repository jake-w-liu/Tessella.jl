@testset "planar Face holes import" begin
    surface=Tessella.import_step(joinpath(@__DIR__,"..","fixtures","brep_occ_planar_through_hole.step");fill=false)
    @test Tessella.validate(surface).ok
    @test Tessella.MeshTypes.nnodes(surface)==16 && Tessella.MeshTypes.ntris(surface)==32
    signed_volume=sum(LinearAlgebra.dot(surface.coords[:,cell[1]],
        LinearAlgebra.cross(surface.coords[:,cell[2]],surface.coords[:,cell[3]]))/6
        for cell in eachcol(surface.tris);init=0.0)
    @test signed_volume≈.75 atol=1e-12
    # Both material caps retain the open square passage.
    cap_areas=zeros(2)
    for (index,height) in enumerate((0.,1.)),cell in eachcol(surface.tris)
        all(row->surface.coords[3,row]==height,cell) || continue
        cap_areas[index]+=LinearAlgebra.norm(LinearAlgebra.cross(
            surface.coords[:,cell[2]]-surface.coords[:,cell[1]],
            surface.coords[:,cell[3]]-surface.coords[:,cell[1]]))/2
    end
    @test all(area->isapprox(area,.75;atol=1e-12),cap_areas)
end

# Ear clipping took an ear whose diagonal runs through a reflex vertex: on an
# L-shaped face, whose notch corner lies on the diagonal of the first ear,
# one triangle covered the notch and another folded over (signed areas 2, 1,
# 0.5, -0.5), and the filled prism's boundary intersected itself.
@testset "planar Face ear clipping past a reflex vertex on a diagonal" begin
    B=Tessella.BRep
    pts=[(0.0,0.0,0.0),(2.0,0.0,0.0),(2.0,1.0,0.0),(1.0,1.0,0.0),(1.0,2.0,0.0),
         (0.0,2.0,0.0)]
    tris=NTuple{3,Int32}[]
    B._ear_clip!(tris,Int32[1,2,3,4,5,6],pts,"test")
    area(t)=((a,b,c)=(pts[t[1]],pts[t[2]],pts[t[3]]);
             ((b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1]))/2)
    @test length(tris)==4 && all(t->area(t)>0,tris) && sum(area,tris)≈3
    # the L-prism of height 1 as a FACETED_BREP, top loop from (0,0,1)
    L=[(0,0),(2,0),(2,1),(1,1),(1,2),(0,2)]
    io=IOBuffer()
    for (i,(x,y)) in enumerate(L)
        println(io,"#$(i)=CARTESIAN_POINT('',($(x).,$(y).,0.));")
        println(io,"#$(i+6)=CARTESIAN_POINT('',($(x).,$(y).,1.));")
    end
    loops=Vector{Int}[collect(7:12),[1,6,5,4,3,2]]
    for i in 1:6
        j=mod1(i+1,6)
        push!(loops,[i,j,j+6,i+6])
    end
    faces=Int[]
    for (k,l) in enumerate(loops)
        lid=100+3k
        println(io,"#$(lid)=POLY_LOOP('',(",join("#" .* string.(l),","),"));")
        println(io,"#$(lid+1)=FACE_OUTER_BOUND('',#$(lid),.T.);")
        println(io,"#$(lid+2)=FACE('',(#$(lid+1)));")
        push!(faces,lid+2)
    end
    println(io,"#500=CLOSED_SHELL('',(",join("#" .* string.(faces),","),"));")
    println(io,"#501=FACETED_BREP('',#500);")
    path=tempname()*".step"
    write(path,"ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n"*String(take!(io))*
               "ENDSEC;\nEND-ISO-10303-21;\n")
    try
        surface=Tessella.import_step(path;fill=false)
        C=surface.coords
        top=0.0;flipped=0;volume=0.0
        for t in axes(surface.tris,2)
            a,b,c=(C[:,surface.tris[k,t]] for k in 1:3)
            volume+=(a[1]*(b[2]*c[3]-b[3]*c[2])-a[2]*(b[1]*c[3]-b[3]*c[1])+
                     a[3]*(b[1]*c[2]-b[2]*c[1]))/6
            all(q->q[3]==1.0,(a,b,c)) || continue
            nz=((b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1]))/2
            flipped+=nz<0;top+=abs(nz)
        end
        @test flipped==0 && top≈3 && volume≈3
        filled=Tessella.import_step(path)
        corner(k,i)=Tuple(filled.coords[:,filled.tets[i,k]])
        @test sum(Tessella.MeshTypes.tet_volume((corner(k,i) for i in 1:4)...)
                  for k in axes(filled.tets,2))≈3
    finally
        rm(path;force=true)
    end
end
