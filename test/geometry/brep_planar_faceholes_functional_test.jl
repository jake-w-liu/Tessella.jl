module BRepPlanarFaceHoleFunctionalChecks
using Test,Tessella,LinearAlgebra
const M=Tessella.MeshTypes
const FIXTURES=joinpath(@__DIR__,"..","fixtures")

function shell_volume(mesh)
    sum(dot(mesh.coords[:,cell[1]],cross(mesh.coords[:,cell[2]],mesh.coords[:,cell[3]]))/6
        for cell in eachcol(mesh.tris);init=0.0)
end

function shell_topology(mesh)
    edges=Dict{Tuple,Int}()
    for (a,b,c) in eachcol(mesh.tris),edge in ((a,b),(b,c),(c,a))
        key=Tuple(sort(collect(edge)))
        edges[key]=get(edges,key,0)+1
    end
    return all(==(2),values(edges)),M.nnodes(mesh)-length(edges)+M.ntris(mesh)
end

function cap_area(mesh,height)
    area=0.0
    for cell in eachcol(mesh.tris)
        all(row->mesh.coords[3,row]==height,cell) || continue
        a,b,c=(mesh.coords[:,row] for row in cell)
        area+=norm(cross(b-a,c-a))/2
    end
    return area
end

function material_volume(mesh)
    values=[det(hcat(mesh.coords[:,cell[2]]-mesh.coords[:,cell[1]],
                     mesh.coords[:,cell[3]]-mesh.coords[:,cell[1]],
                     mesh.coords[:,cell[4]]-mesh.coords[:,cell[1]]))/6 for cell in eachcol(mesh.tets)]
    return sum(values),!isempty(values) && all(>(0),values)
end

function contains(mesh,point)
    for cell in eachcol(mesh.tets)
        a,b,c,d=(mesh.coords[:,row] for row in cell)
        weights=hcat(b-a,c-a,d-a)\(point-a)
        all(>=(-1e-12),weights) && sum(weights)<=1+1e-12 && return true
    end
    return false
end

function boundary_conformity(mesh)
    faces=Dict{Tuple,Int}()
    for cell in eachcol(mesh.tets),local_face in ((1,2,3),(1,2,4),(1,3,4),(2,3,4))
        key=Tuple(sort(cell[collect(local_face)]))
        faces[key]=get(faces,key,0)+1
    end
    exterior=[face for (face,count) in faces if count==1]
    positive=all(count->count in (1,2),values(faces)) && !isempty(exterior)
    caps=zeros(2)
    for face in exterior
        xyz=mesh.coords[:,collect(face)]
        a,b,c=eachcol(xyz)
        if all(==(0.),xyz[3,:]) || all(==(1.),xyz[3,:])
            center=(a+b+c)/3
            positive &= !(0.25<center[1]<0.75 && 0.25<center[2]<0.75)
            caps[xyz[3,1]==0. ? 1 : 2]+=norm(cross(b-a,c-a))/2
        else
            outer=any(axis->all(==(0.),xyz[axis,:]) || all(==(1.),xyz[axis,:]),1:2)
            inner=any(axis->(all(==(.25),xyz[axis,:]) || all(==(.75),xyz[axis,:])) &&
                              all(value->.25<=value<=.75,xyz[3-axis,:]),1:2)
            positive &= outer || inner
        end
    end
    return positive && all(area->isapprox(area,.75;atol=1e-12),caps)
end

@testset "planar BRep Face outer and inner wires" begin
    surfaces=M.Mesh[]
    for (importer,file) in ((import_step,"brep_planar_through_hole.step"),
                            (import_step,"brep_occ_planar_through_hole.step"),
                            (import_iges,"brep_planar_through_hole_msbo.igs"),
                            (import_iges,"brep_planar_through_hole_trimmed.igs"))
        println("Holed Face fixture: ",file);flush(stdout)
        surface=importer(joinpath(FIXTURES,file);fill=false)
        push!(surfaces,surface)
        @test surface isa M.Mesh && validate(surface).ok
        @test M.nnodes(surface)==16 && M.ntris(surface)==32
        closed,euler=shell_topology(surface)
        @test closed && euler==0
        @test shell_volume(surface)≈.75 atol=1e-12
        @test cap_area(surface,0.)≈.75 atol=1e-12
        @test cap_area(surface,1.)≈.75 atol=1e-12
        mesh=importer(joinpath(FIXTURES,file))
        volume,positive=material_volume(mesh)
        @test validate(mesh).ok && positive
        @test volume≈.75 atol=1e-12
        @test boundary_conformity(mesh)
        @test all(height->!contains(mesh,[.5,.5,height]),(.1,.5,.9))
        @test contains(mesh,[.1,.1,.5])
    end
    @test all(surface->surface.coords==first(surfaces).coords,surfaces)
    # Native CAD root traversal can select another valid planar diagonal.
    @test all(surface->Set(Tuple(sort(cell)) for cell in eachcol(surface.tris))==
                       Set(Tuple(sort(cell)) for cell in eachcol(first(surfaces).tris)),surfaces[[1,3,4]])
end

@testset "invalid Face wires reject without changing a valid import" begin
    source=read(joinpath(FIXTURES,"brep_planar_through_hole.step"),String)
    surface=import_step(joinpath(FIXTURES,"brep_planar_through_hole.step");fill=false)
    before=mesh_crc(surface)
    mutations=(
        "POLY_LOOP('',(#5,#6,#7,#8))"=>"POLY_LOOP('',(#5,#7,#6,#8))", # crossed inner loop
        "POLY_LOOP('',(#5,#6,#7,#8))"=>"POLY_LOOP('',(#8,#7,#6,#5))", # wrong winding
        "#5 = CARTESIAN_POINT('',(0.25,0.25,0.0))"=>"#5 = CARTESIAN_POINT('',(2.,0.25,0.0))", # outside
        "#5 = CARTESIAN_POINT('',(0.25,0.25,0.0))"=>"#5 = CARTESIAN_POINT('',(0.,0.25,0.0))", # touching
        "#5 = CARTESIAN_POINT('',(0.25,0.25,0.0))"=>"#5 = CARTESIAN_POINT('',(0.25,0.25,0.1))", # off plane
        "#300 = FACE('',(#201,#200))"=>"#300 = FACE('',(#201,#200,#201))", # duplicate wire
        "#201 = FACE_BOUND('',#101,.T.)"=>"#201 = FACE_OUTER_BOUND('',#101,.T.)")
    mktempdir() do directory
        path=joinpath(directory,"bad.step")
        for mutation in mutations
            write(path,replace(source,mutation))
            @test_throws ArgumentError import_step(path;fill=false)
        end
        unmarked=replace(source,"FACE_OUTER_BOUND"=>"FACE_BOUND")
        # Outer-role inference must still reject ambiguous or invalid domains.
        for mutation in (mutations[1],mutations[3],mutations[6])
            write(path,replace(unmarked,mutation))
            @test_throws ArgumentError import_step(path;fill=false)
        end
    end
    @test mesh_crc(surface)==before
end

@testset "unholed torus Face compatibility" begin
    surface=import_iges(joinpath(FIXTURES,"brep_occ_torus.igs");fill=false)
    @test surface isa M.Mesh && validate(surface).ok
    @test shell_volume(surface)≈π^2 rtol=.02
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
end
