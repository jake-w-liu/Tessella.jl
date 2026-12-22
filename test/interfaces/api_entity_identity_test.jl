# The suite includes every test file into Main; this file keeps its names to itself.
module APIEntityIdentityTests
using Test
using Tessella
using Tessella.MeshTypes: mesh_crc

const _IDENTITY_API=Tessella.API

@testset "synchronized API entity identity lifecycle" begin
    _IDENTITY_API.finalize()
    try
        _IDENTITY_API.initialize()
        _IDENTITY_API.model.add_box(0,0,0,1,1,1;tag=1)
        generated=_IDENTITY_API.mesh.generate(3)
        generated_crc=mesh_crc(generated)
        # Regeneration must reproduce the public mesh exactly: Gmsh 4.15.2
        # returns identical node and element arrays from generate(3),
        # generate(3) again and generate(3) after setEntityName.
        statistics(mesh)=Base.structdiff(mesh_crc(mesh),(;sha=""))
        public()=(_IDENTITY_API.mesh.get_nodes(),_IDENTITY_API.mesh.get_elements())
        generated_statistics=statistics(generated)
        generated_public=public()
        cached=_IDENTITY_API.LAST_MESH[]

        @test _IDENTITY_API.model.get_entity_name(3,1)==""
        @test _IDENTITY_API.model.get_entity_name(3,99)==""
        @test _IDENTITY_API.LAST_MESH[]===cached
        @test _IDENTITY_API.model.set_entity_name(3,99,"missing")===nothing
        @test _IDENTITY_API.LAST_MESH[]===cached
        @test _IDENTITY_API.model.remove_entity_name("missing")===nothing
        @test _IDENTITY_API.LAST_MESH[]===cached
        @test_throws ArgumentError _IDENTITY_API.model.set_entity_name(3,1,7)
        @test _IDENTITY_API.LAST_MESH[]===cached

        @test _IDENTITY_API.model.set_entity_name(3,1,"domain")===nothing
        @test _IDENTITY_API.LAST_MESH[]===nothing
        @test _IDENTITY_API.model.get_entity_name(3,1)=="domain"
        regenerated=_IDENTITY_API.mesh.generate(3)
        # The returned Mesh lists its nodes in the order of the actual rows
        # they bind. It once kept the producers' emission order, which the
        # first generate(3) of a session and every later one (rebound from
        # the previous carrier) did not share.
        @test mesh_crc(regenerated)==generated_crc
        regenerated_crc=mesh_crc(regenerated)
        @test statistics(regenerated)==generated_statistics
        @test public()==generated_public
        cached=_IDENTITY_API.LAST_MESH[]
        @test _IDENTITY_API.model.set_entity_name(3,1,"domain")===nothing
        @test _IDENTITY_API.LAST_MESH[]===cached

        @test _IDENTITY_API.model.set_tag(3,1,10)===nothing
        @test _IDENTITY_API.LAST_MESH[]===nothing
        @test _IDENTITY_API.model.get_entities(3)==[(3,10)]
        @test _IDENTITY_API.model.get_entity_name(3,1)==""
        @test _IDENTITY_API.model.get_entity_name(3,10)=="domain"
        retagged=_IDENTITY_API.mesh.generate(3)
        @test mesh_crc(retagged)==regenerated_crc
        @test statistics(retagged)==generated_statistics
        @test public()==generated_public
        cached=_IDENTITY_API.LAST_MESH[]

        stable_model=deepcopy(_IDENTITY_API.CURRENT[])
        @test_throws ArgumentError _IDENTITY_API.model.set_tag(3,10,10)
        @test_throws ArgumentError _IDENTITY_API.model.set_tag(3,99,11)
        @test_throws ArgumentError _IDENTITY_API.model.set_tag(3,10,0)
        @test _IDENTITY_API.LAST_MESH[]===cached
        @test _IDENTITY_API.CURRENT[].volumes==stable_model.volumes
        @test _IDENTITY_API.CURRENT[].box_extents==stable_model.box_extents
        @test _IDENTITY_API.CURRENT[].entity_names==stable_model.entity_names
        @test _IDENTITY_API.CURRENT[].next_tag==stable_model.next_tag

        @test _IDENTITY_API.model.remove_entity_name("domain")===nothing
        @test _IDENTITY_API.LAST_MESH[]===nothing
        @test _IDENTITY_API.model.get_entity_name(3,10)==""
        renamed=_IDENTITY_API.mesh.generate(3)
        @test mesh_crc(renamed)==regenerated_crc
        @test statistics(renamed)==generated_statistics
        @test public()==generated_public
        cached=_IDENTITY_API.LAST_MESH[]
        @test _IDENTITY_API.model.remove_entity_name("")===nothing
        @test _IDENTITY_API.LAST_MESH[]===cached

        for binding in (:get_entity_name,:set_entity_name,
                        :remove_entity_name,:set_tag)
            @test (@doc getfield(_IDENTITY_API.model,binding))!==nothing
        end
    finally
        _IDENTITY_API.finalize()
    end
end


# The relation installed last on a Point names its master. Renaming that
# relation's Curve forgot when it was installed, and the corner (1,1) took its
# master from the other pair; Gmsh 4.15.2 keeps Point 2.
@testset "set_tag keeps the order of periodic relations" begin
    for renamed in (0,2,3)
        _IDENTITY_API.initialize()
        try
            _IDENTITY_API.option("General.Terminal",0)
            geo=_IDENTITY_API.model.geo
            for (tag,(x,y)) in enumerate(((0,0),(1,0),(1,1),(0,1)))
                geo.add_point(x,y,0,0.3;tag)
            end
            for (tag,(a,b)) in enumerate(((1,2),(2,3),(4,3),(1,4)))
                geo.add_line(a,b;tag)
            end
            geo.add_plane_surface([geo.add_curve_loop([1,2,-3,-4])];tag=1)
            geo.synchronize()
            shift(x,y)=Float64[1,0,0,x,0,1,0,y,0,0,1,0,0,0,0,1]
            _IDENTITY_API.mesh.set_periodic(1,[2],[4],shift(1,0))
            _IDENTITY_API.mesh.set_periodic(1,[3],[1],shift(0,1))
            renamed>0 && _IDENTITY_API.model.set_tag(1,renamed,renamed+10)
            _IDENTITY_API.mesh.generate(2)
            @test [_IDENTITY_API.mesh.get_periodic_nodes(0,p).master_entity for p in 2:4]==[1,2,1]
        finally
            _IDENTITY_API.finalize()
        end
    end
end

end
