module HigherPrimitiveCompatibilityTests
using Test,Tessella
using Tessella.MeshTypes: boundary_faces,mesh_crc,node,ntets,tet_signed_volume,
                          tet_volume,validate
const API=Tessella.API

function generate_primitive(kind)
    API.finalize()
    API.initialize()
    if kind===:sphere
        API.model.add_sphere(0,0,0,1;tag=1)
    elseif kind===:cylinder
        API.model.add_cylinder(0,0,0,0,0,2,1;tag=1)
    else
        API.model.add_cone(0,0,0,0,0,2,1,.5;tag=1)
    end
    return API.mesh.generate(3)
end

function on_boundary(kind,(x,y,z))
    r=hypot(x,y)
    kind===:sphere && return abs(hypot(r,z)-1)<1e-12
    radius=kind===:cylinder ? 1.0 : 1.0-z/4
    return -1e-12<=z<=2+1e-12 && r<=radius+1e-12 &&
           min(abs(z),abs(z-2),abs(r-radius))<1e-12
end

@testset "Higher generation preserves supported analytic native Volume encodings" begin
    try
        # Gmsh 4.15.2 gives 10, 44 and 35 curve elements respectively.
        # Its linear tetrahedra capture 96.45%, 98.66% and 97.76% of the
        # exact volumes. Allow half a percentage point for changes in the
        # boundary triangulation. The SHA fixes native Windows connectivity.
        cases=((:sphere,4π/3,0.964544,10,687,
                "a4fb5d267814d2ce20d1487fb5f1717bdfb7b9fc224ebea825277c85868701ee"),
               (:cylinder,2π,0.986582,44,905,
                "48baa43413704b3e35bf769d54c1285196acec589b3bda46e51034fa46e7d098"),
               (:cone,7π/6,0.977649,35,548,
                "aedc47599a422b54c4a05d42daa8f182674ec906da80b1ab801c8fa20bac6af2"))
        for (kind,exact,fraction,segments,tets,sha) in cases
            mesh=generate_primitive(kind)
            @test validate(mesh).ok
            crc=mesh_crc(mesh)
            if Sys.iswindows()
                @test ntets(mesh)==tets
                @test crc.sha==sha
            end
            faces,incidence=boundary_faces(mesh.tets)
            @test incidence==2
            @test all(i->on_boundary(kind,node(mesh,i)),Iterators.flatten(faces))
            volumes=[tet_signed_volume(node(mesh,a),node(mesh,b),node(mesh,c),node(mesh,d))
                     for (a,b,c,d) in eachcol(mesh.tets)]
            @test all(>(0),volumes)
            @test sum(volumes)/exact≈fraction atol=0.005
            center=kind===:sphere ? (0.0,0.0,0.0) : (0.0,0.0,1.0)
            shell=sum(tet_volume(center,node(mesh,a),node(mesh,b),node(mesh,c))
                      for (a,b,c) in faces)
            @test sum(volumes)≈shell atol=1e-12
            types,tags,connections=API.mesh.get_elements()
            nodes=API.mesh.get_nodes()[1]
            @test allunique(nodes) && allunique(vcat(tags...))
            @test Set(vcat(connections...)) ⊆ Set(nodes)
            counts=Dict(types .=> length.(tags))
            @test counts[1]==segments
            @test counts[2]==length(faces)
            @test counts[4]==ntets(mesh)
            tet_tags=tags[only(findall(==(4),types))]
            quality=API.mesh.get_element_qualities(tet_tags,"minSICN")
            @test length(quality)==ntets(mesh)
            @test all(q->0.2<q<=1+8eps(),quality)
            @test mesh_crc(generate_primitive(kind))==crc
        end
    finally
        API.finalize()
    end
end
end
