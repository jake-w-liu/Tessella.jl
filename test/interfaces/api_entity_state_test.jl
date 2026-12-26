using Test
using Tessella

const _ENTITY_STATE_API=Tessella.API

@testset "OCC synchronization reconciles public edits to built-in box corners" begin
    A=_ENTITY_STATE_API
    A.initialize()
    try
        v=A.model.add_box(0,0,0,1,1,1)
        other=A.model.add_box(4,0,0,1,1,1)
        for t in 5:8
            _,y,z=A.model.get_value(0,t,Float64[])
            A.model.set_coordinates(t,2,y,z)
        end
        @test A.model.get_bounding_box(3,v)==(0.,0.,0.,2.,1.,1.)
        @test A.model.is_inside(3,v,[1.5,0.5,0.5])==1
        @test A.model.is_inside(3,v,[2.5,0.5,0.5])==0
        # Reading must not commit or discard a pending coordinate edit.
        @test A._with_model(m->m.box_extents[v])==(0.,0.,0.,1.,1.,1.)
        A.model.occ.synchronize()
        @test A.model.is_inside(3,v,[1.5,0.5,0.5])==1
        @test A.model.is_inside(3,v,[2.5,0.5,0.5])==0
        @test A._with_model(m->m.box_extents[v])==(0.,0.,0.,2.,1.,1.)
        @test A._with_model(m->m.box_extents[other])==(4.,0.,0.,1.,1.,1.)
        A.model.occ.synchronize()
        @test A.model.is_inside(3,v,[1.5,0.5,0.5])==1

        # A single edited corner genuinely breaks the box. Renaming that
        # point before synchronization must not hide the edit.
        _,y,z=A.model.get_value(0,5,Float64[])
        A.model.set_coordinates(5,2.5,y,z)
        A.model.set_tag(0,5,17)
        A.model.occ.synchronize()
        @test A._with_model(m->!haskey(m.box_extents,v))
        @test A.model.is_inside(3,other,[4.5,0.5,0.5])==1
    finally
        A.finalize()
    end
end

@testset "Containment uses the edited shell while a box is sheared" begin
    A=_ENTITY_STATE_API
    A.initialize()
    try
        v=A.model.add_box(0,0,0,1,1,1)
        for t in 5:8
            _,y,z=A.model.get_value(0,t,Float64[])
            A.model.set_coordinates(t,2,y+0.25,z)
        end
        @test A.model.is_inside(3,v,[1.5,0.5,0.5, 1.5,0.1,0.5])==1
        @test A.model.is_inside(3,v,[1.5,0.5,0.5])==1
        A.model.occ.synchronize()
        @test A.model.is_inside(3,v,[1.5,0.5,0.5, 1.5,0.1,0.5])==1
    finally
        A.finalize()
    end
end

@testset "A translation cannot turn a sheared volume into a box" begin
    A=_ENTITY_STATE_API
    for x0 in (0.,1e7,-1e7)
        A.initialize()
        try
            v=A.model.add_box(x0,0,0,1,1,1)
            for t in 5:8
                x,y,z=A.model.get_value(0,t,Float64[])
                A.model.set_coordinates(t,x,y+0.005,z)
            end
            for sync in (false,true)
                sync && A.model.occ.synchronize()
                @test A.model.is_inside(3,v,[x0+0.75,0.001,0.5])==0
                @test A.model.is_inside(3,v,[x0+0.75,0.006,0.5])==1
            end
        finally
            A.finalize()
        end
    end
end

@testset "synchronized API entity state" begin
    _ENTITY_STATE_API.finalize()
    try
        _ENTITY_STATE_API.initialize()
        for (tag,x,y) in ((1,0.0,0.0),(2,1.0,0.0),
                          (3,1.0,1.0),(4,0.0,1.0))
            _ENTITY_STATE_API.model.add_point(x,y,0;tag=tag)
        end
        for (tag,first_point,last_point) in
                ((1,1,2),(2,2,3),(3,3,4),(4,4,1))
            _ENTITY_STATE_API.model.add_line(first_point,last_point;tag=tag)
        end
        _ENTITY_STATE_API.model.add_curve_loop([1,2,3,4];tag=1)
        _ENTITY_STATE_API.model.add_plane_surface([1];tag=1)
        _ENTITY_STATE_API.mesh.generate(2)
        cached=_ENTITY_STATE_API.LAST_MESH[]

        @test _ENTITY_STATE_API.model.get_visibility(2,1)==1
        @test _ENTITY_STATE_API.model.get_color(2,1)==(0,0,255,0)
        @test _ENTITY_STATE_API.model.set_visibility([(2,1)],0,true)===nothing
        @test _ENTITY_STATE_API.model.get_visibility(0,1)==0
        @test _ENTITY_STATE_API.model.get_visibility(1,1)==0
        @test _ENTITY_STATE_API.model.get_visibility(2,1)==0
        @test _ENTITY_STATE_API.model.set_color(
            [(2,1)],10,20,30,40,true)===nothing
        @test _ENTITY_STATE_API.model.get_color(0,1)==(10,20,30,40)
        @test _ENTITY_STATE_API.model.get_color(1,1)==(10,20,30,40)
        @test _ENTITY_STATE_API.model.get_color(2,1)==(10,20,30,40)
        @test _ENTITY_STATE_API.LAST_MESH[]===cached

        @test _ENTITY_STATE_API.model.set_attribute("b",["2","x"])===nothing
        @test _ENTITY_STATE_API.model.set_attribute("a",["1"])===nothing
        @test _ENTITY_STATE_API.model.get_attribute_names()==["a","b"]
        values=_ENTITY_STATE_API.model.get_attribute("b")
        values[1]="changed"
        @test _ENTITY_STATE_API.model.get_attribute("b")==["2","x"]
        @test _ENTITY_STATE_API.model.get_attribute("missing")==String[]
        @test _ENTITY_STATE_API.model.remove_attribute("a")===nothing
        @test _ENTITY_STATE_API.model.get_attribute_names()==["b"]
        @test _ENTITY_STATE_API.LAST_MESH[]===cached

        @test_throws ArgumentError _ENTITY_STATE_API.model.set_coordinates(
            99,0,0,0)
        @test _ENTITY_STATE_API.LAST_MESH[]===cached
        point_uid=first(_ENTITY_STATE_API.mesh.get_nodes(0,1)[1])
        point_cells=_ENTITY_STATE_API.mesh.get_elements()
        @test _ENTITY_STATE_API.model.set_coordinates(1,-0.25,0,0)===nothing
        @test _ENTITY_STATE_API.LAST_MESH[]===cached
        @test _ENTITY_STATE_API.mesh.get_node(point_uid)[1]==[-0.25,0.0,0.0]
        @test _ENTITY_STATE_API.mesh.get_elements()==point_cells
        @test _ENTITY_STATE_API.model.get_value(0,1,[])==[-0.25,0.0,0.0]
        _ENTITY_STATE_API.mesh.generate(2)
        cached=_ENTITY_STATE_API.LAST_MESH[]

        _ENTITY_STATE_API.model.set_tag(2,1,10)
        @test _ENTITY_STATE_API.model.get_visibility(2,10)==0
        @test _ENTITY_STATE_API.model.get_color(2,10)==(10,20,30,40)
        @test_throws ArgumentError _ENTITY_STATE_API.model.get_visibility(2,1)
        @test _ENTITY_STATE_API.mesh.get_elements(2,10)[1]==[2]

        for function_name in (
            :set_visibility,:get_visibility,:set_color,:get_color,
            :set_coordinates,:set_attribute,:get_attribute,
            :get_attribute_names,:remove_attribute)
            @test (@doc getproperty(_ENTITY_STATE_API.model,function_name))!==nothing
        end
    finally
        _ENTITY_STATE_API.finalize()
    end

    _ENTITY_STATE_API.initialize()
    try
        @test _ENTITY_STATE_API.model.get_attribute_names()==String[]
    finally
        _ENTITY_STATE_API.finalize()
    end
end
