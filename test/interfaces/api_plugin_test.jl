# `plugin` module UI01: option registry validation plus real plugin
# computations on small session-view fixtures (list data and model data).
module PluginChecks
using Test, Tessella
const A=Tessella.API

function _errtext(f)
    try
        f()
    catch err
        return sprint(showerror,err)
    end
    return ""
end

@testset "plugin registry validation" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        # Unknown plugin names and options raise ArgumentError.
        @test_throws ArgumentError A.plugin.run("NoSuchPlugin")
        @test_throws ArgumentError A.plugin.set_number("MinMax","Bogus",1.0)
        @test_throws ArgumentError A.plugin.set_string("NewView","Bogus","x")
        @test occursin("unknown plugin",_errtext(()->A.plugin.run("NoSuchPlugin")))
        @test occursin("unknown numeric option",
            _errtext(()->A.plugin.set_number("MinMax","Bogus",1.0)))
        @test occursin("unknown string option",
            _errtext(()->A.plugin.set_string("NewView","Bogus","x")))
        # Numeric options reject set_string and vice versa.
        @test_throws ArgumentError A.plugin.set_string("MinMax","View","0")
        @test_throws ArgumentError A.plugin.set_number("NewView","Type",1.0)
        # Value type/range validation follows the API's numeric conventions.
        @test_throws ArgumentError A.plugin.set_number("MinMax","View","x")
        @test_throws ArgumentError A.plugin.set_number("MinMax","View",true)
        @test_throws ArgumentError A.plugin.set_number("MinMax","View",Inf)
        @test_throws ArgumentError A.plugin.set_string("NewView","Type",3)
        @test_throws ArgumentError A.plugin.run(3)
        @test_throws ArgumentError A.plugin.set_number("MinMax",3,1.0)
        @test_throws ArgumentError A.plugin.set_string("NewView","Type",1)
        # Running on an empty session reports the missing view.
        @test occursin("no views exist",_errtext(()->A.plugin.run("MinMax")))
        # Plugin options select a zero-based view index.
        A.plugin.set_number("MinMax","View",77)
        @test occursin("View[77] does not exist",_errtext(()->A.plugin.run("MinMax")))
    finally
        A.finalize()
    end
end

@testset "Plugin and GEO view indices follow creation order" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.clear()
        for tag in (9,3,1,4)
            @test A.view.add(string(tag),tag)==tag
            A.view.add_list_data(tag,"SP",1,[0.,0.,0.,Float64(tag)])
        end
        @test A.view.get_tags()==[9,3,1,4]
        @test A.view.get_index.(A.view.get_tags())==0:3
        # Gmsh 4.15.2 advances the automatic tag for each explicit add.
        A.plugin.set_number("MinMax","View",0)
        A.plugin.run("MinMax")
        @test A.view.get_tags()==[9,3,1,4,13,14]
        for tag in (13,14)
            @test last(only(last(A.view.get_list_data(tag))))==9.
        end
        @test A.view.add("replacement",3)==3
        @test A.view.get_tags()==[9,1,4,13,14,3]
        @test A.view.add_alias(9,false,1)==1
        @test A.view.get_tags()==[9,4,13,14,3,1]
        A.view.remove(9)
        @test A.view.get_index(9)==-1 && A.view.get_index(4)==0
        @test A.view.add("reuse",9)==9
        A.view.add_list_data(9,"SP",1,[0.,0.,0.,99.])
        @test first(A.view.probe(1,0.,0.,0.))==[9.]
        @test first(A.view.probe(9,0.,0.,0.))==[99.]
        @test A.view.add("next")==18
        @test A.view.get_tags()==[4,13,14,3,1,9,18]
        mktempdir() do dir
            file=joinpath(dir,"ordered.geo")
            before=A.view.get_tags()
            operation="Plugin(MinMax).View=0;Plugin(MinMax).Run;Alias View[0];"
            write(file,operation*"Delete View[0];Exit 2;")
            @test_throws ArgumentError A.merge(file)
            @test A.view.get_tags()==before
            write(file,operation)
            A.merge(file)
            @test A.view.get_tags()==vcat(before,[19,20,21])
            for tag in 19:21
                @test first(A.view.probe(tag,0.,0.,0.))==[4.]
            end
        end
    finally
        A.finalize()
    end
end

@testset "list-data plugins compute real output" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        # One scalar triangle: nodes (0,0,0),(1,0,0),(0,1,0), values 1,3,5.
        field=A.view.add("field")
        A.view.add_list_data(field,"ST",1,
            [0.,1.,0., 0.,0.,1., 0.,0.,0., 1.,3.,5.])
        latest()=last(A.view.get_tags())

        # MinMax produces *_Min and *_Max scalar-point views with the extrema.
        A.plugin.set_number("MinMax","View",A.view.get_index(field))
        A.plugin.run("MinMax")
        tags=A.view.get_tags()
        min_tag=tags[end-1];max_tag=tags[end]
        types,data=A.view.get_list_data(min_tag)
        @test types==["SP"]
        @test data[1][1:3]≈[0.5,0.5,0.0]
        @test data[1][4]≈1.0
        types,data=A.view.get_list_data(max_tag)
        @test types==["SP"]
        @test data[1][4]≈5.0
        # Argument=1 anchors each record at the extremum location.
        A.plugin.set_number("MinMax","Argument",1)
        A.plugin.run("MinMax")
        tags=A.view.get_tags()
        arg_min=tags[end-1];arg_max=tags[end]
        _,data=A.view.get_list_data(arg_min)
        @test data[1]≈[0.,0.,0.,1.]
        _,data=A.view.get_list_data(arg_max)
        @test data[1]≈[0.,1.,0.,5.]
        A.plugin.set_number("MinMax","Argument",0)

        # Probe interpolates at (0.25,0.25,0): N=(0.5,0.25,0.25).
        A.plugin.set_number("Probe","X",0.25)
        A.plugin.set_number("Probe","Y",0.25)
        A.plugin.set_number("Probe","Z",0.0)
        A.plugin.set_number("Probe","View",A.view.get_index(field))
        A.plugin.run("Probe")
        probe_tag=latest()
        types,data=A.view.get_list_data(probe_tag)
        @test types==["SP"]
        @test data[1]≈[0.25,0.25,0.0,2.5]

        # Integrate: mean(1,3,5)*area(0.5)=1.5.
        A.plugin.set_number("Integrate","View",A.view.get_index(field))
        A.plugin.run("Integrate")
        integ_tag=latest()
        types,data=A.view.get_list_data(integ_tag)
        @test types==["SP"]
        @test data[1][1:3]≈[0.5,0.5,0.0]
        @test data[1][4]≈1.5

        # Skin of a single triangle is its 3 edges (scalar line records).
        A.plugin.set_number("Skin","View",A.view.get_index(field))
        A.plugin.run("Skin")
        skin_tag=latest()
        types,data=A.view.get_list_data(skin_tag)
        @test types==["SL"]
        # Each SL record: x1 x2 y1 y2 z1 z2 v1 v2.
        @test length(data[1])==3*8
        @test sort([data[1][7],data[1][8],data[1][15],data[1][16],
                    data[1][23],data[1][24]])≈[1.,1.,3.,3.,5.,5.]

        # ExtractElements keeps the triangle when mean(1,3,5)=3 is inside
        # [0,4) and drops it for [4,10).
        A.plugin.set_number("ExtractElements","View",A.view.get_index(field))
        A.plugin.set_number("ExtractElements","MinVal",0.0)
        A.plugin.set_number("ExtractElements","MaxVal",4.0)
        A.plugin.run("ExtractElements")
        keep_tag=latest()
        types,data=A.view.get_list_data(keep_tag)
        @test types==["ST"]
        @test data[1]≈[0.,1.,0.,0.,0.,1.,0.,0.,0.,1.,3.,5.]
        A.plugin.set_number("ExtractElements","MinVal",4.0)
        A.plugin.set_number("ExtractElements","MaxVal",10.0)
        A.plugin.run("ExtractElements")
        drop_tag=latest()
        types,_=A.view.get_list_data(drop_tag)
        @test isempty(types)

        # Transform translates the element coordinates in place.
        movable=A.view.add("movable")
        A.view.add_list_data(movable,"ST",1,
            [0.,1.,0., 0.,0.,1., 0.,0.,0., 1.,3.,5.])
        A.plugin.set_number("Transform","Tx",10.0)
        A.plugin.set_number("Transform","View",A.view.get_index(movable))
        A.plugin.run("Transform")
        _,data=A.view.get_list_data(movable)
        @test data[1][1:3]≈[10.,11.,10.]
        @test data[1][10:12]≈[1.,3.,5.]

        # Remove drops the selected (shape, component) classes in place.
        mixed=A.view.add("mixed")
        A.view.add_list_data(mixed,"ST",1,
            [0.,1.,0., 0.,0.,1., 0.,0.,0., 1.,3.,5.])
        A.view.add_list_data(mixed,"SL",1,
            [0.,1., 0.,0., 0.,0., 2.,4.])
        A.plugin.set_number("Remove","Triangles",1.0)
        A.plugin.set_number("Remove","View",A.view.get_index(mixed))
        A.plugin.run("Remove")
        types,data=A.view.get_list_data(mixed)
        @test types==["SL"]
        @test data[1]≈[0.,1.,0.,0.,0.,0.,2.,4.]

        # Smooth averages coincident node values across elements.
        shared=A.view.add("shared")
        A.view.add_list_data(shared,"ST",2,
            [0.,1.,0., 0.,0.,1., 0.,0.,0., 0.,2.,4.,
             1.,1.,0., 0.,1.,1., 0.,0.,0., 10.,20.,30.])
        A.plugin.set_number("Smooth","View",A.view.get_index(shared))
        A.plugin.run("Smooth")
        _,data=A.view.get_list_data(shared)
        # Shared (1,0,0) node: (2+10)/2=6; shared (0,1,0): (4+30)/2=17.
        @test data[1][10:12]≈[0.,6.,17.]
        @test data[1][22:24]≈[6.,20.,17.]

        # The "Run" option executes the plugin immediately.
        A.plugin.set_number("MinMax","View",A.view.get_index(field))
        A.plugin.set_number("MinMax","Run",1)
        @test length(A.view.get_tags())>0
    finally
        A.finalize()
    end
end

@testset "model-data plugins and NewView" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        # A coarse unit-box surface mesh supplies real element geometry.
        A.model.add("box")
        A.model.add_box(0,0,0,1,1,1;tag=1)
        A.option("Mesh.MeshSizeMin",1.0)
        A.option("Mesh.MeshSizeMax",1.0)
        A.mesh.generate(2)
        node_ids,node_xyz,_=A.mesh.get_nodes()
        types,labels,_=A.mesh.get_elements(2,-1)
        @test !isempty(node_ids) && !isempty(labels)

        # NodeData view: MinMax + Probe vs the session probe.
        nodal=A.view.add("nodal")
        nodal_rows=[[Float64(i)] for (i,_) in enumerate(node_ids)]
        A.view.add_model_data(nodal,0,"box","NodeData",
            node_ids,nodal_rows)
        A.plugin.set_number("MinMax","View",A.view.get_index(nodal))
        A.plugin.run("MinMax")
        tags=A.view.get_tags()
        _,data=A.view.get_list_data(tags[end-1])
        @test data[1][4]≈1.0
        _,data=A.view.get_list_data(tags[end])
        @test data[1][4]≈Float64(length(node_ids))

        # Probe at a node position returns that node's value exactly.
        px,py,pz=node_xyz[1],node_xyz[2],node_xyz[3]
        expected=A.view.probe("box",nodal,px,py,pz)
        A.plugin.set_number("Probe","X",px)
        A.plugin.set_number("Probe","Y",py)
        A.plugin.set_number("Probe","Z",pz)
        A.plugin.set_number("Probe","View",A.view.get_index(nodal))
        A.plugin.run("Probe")
        types,data=A.view.get_list_data(last(A.view.get_tags()))
        @test types==["SP"]
        @test data[1][4:3+length(expected)]≈expected
        @test data[1][4]≈1.0

        # ElementData view: constant per-element value 2 integrates to
        # 2 * total surface area = 2 * 6.0 = 12.0.
        etags=UInt64[tag for block in labels for tag in block]
        elem=A.view.add("elemental")
        A.view.add_model_data(elem,0,"box","ElementData",
            etags,[Float64[2.0] for _ in etags])
        A.plugin.set_number("Integrate","View",A.view.get_index(elem))
        A.plugin.run("Integrate")
        types,data=A.view.get_list_data(last(A.view.get_tags()))
        @test types==["SP"]
        @test data[1][4]≈12.0

        # NewView fills a constant NodeData view over the mesh nodes.
        A.plugin.set_number("NewView","Value",2.5)
        A.plugin.run("NewView")
        new_tag=last(A.view.get_tags())
        dtype,ntags,ndata=A.view.get_model_data(new_tag,0)
        @test dtype==["NodeData"]
        @test sort(ntags)==sort(node_ids)
        @test Set(ndata)==Set([2.5])
        A.plugin.set_string("NewView","Type","ElementData")
        A.plugin.run("NewView")
        dtype,ids,values=A.view.get_model_data(last(A.view.get_tags()),0)
        @test dtype==["ElementData"]
        @test ids==sort(vcat(A.mesh.get_elements()[2]...))
        @test values==fill(2.5,length(ids))
        # The Type string option validates like upstream.
        A.plugin.set_string("NewView","Type","ElementNodeData")
        @test occursin("unknown data type",
            _errtext(()->A.plugin.run("NewView")))
        A.plugin.set_string("NewView","Type","NodeData")

        # clear() removes the views and keeps the plugin options, as Gmsh does;
        # a new session starts from the defaults (the last view).
        function minmax_names()
            for (name,value) in (("a",1.),("b",2.))
                A.view.add_list_data(A.view.add(name),"SP",1,[0.,0.,0.,value])
            end
            A.plugin.run("MinMax")
            return [Tessella.gmsh.view.option.getString(tag,"Name") for tag in A.view.get_tags()]
        end
        A.plugin.set_number("MinMax","View",0)
        A.clear()
        @test occursin("View[0] does not exist",_errtext(()->A.plugin.run("MinMax")))
        @test minmax_names()==["a","b","a_Min","a_Max"]
        A.finalize();A.initialize();A.option("General.Terminal",0)
        @test occursin("no views exist",_errtext(()->A.plugin.run("MinMax")))
        @test minmax_names()==["a","b","b_Min","b_Max"]
    finally
        A.finalize()
    end
end

@testset "NewView selects sparse elements across physical dimensions" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.model.add("source")
        for (dim,tag) in ((2,7),(2,8),(1,9))
            A.model.add_discrete_entity(dim,tag)
        end
        A.mesh.add_nodes(2,7,[11,21,31,41],[0.,0.,0.,1.,0.,0.,0.,1.,0.,1.,1.,0.])
        A.mesh.add_elements_by_type(7,2,[901],[11,21,31])
        A.mesh.add_elements_by_type(8,2,[301],[21,41,31])
        A.mesh.add_elements_by_type(9,1,[801],[11,21])
        A.model.add_physical_group(2,[7];tag=23)
        A.model.add_physical_group(2,[7,8];tag=24)
        A.model.add_physical_group(1,[9];tag=23)
        A.plugin.set_number("NewView","NumComp",3)
        A.plugin.set_number("NewView","Value",2.5)
        # Independently measured with Gmsh 4.15.2. Group 23 spans a line
        # and a triangle, while the two triangles share group 24.
        for (kind,group,expected) in (("ElementData",-1,[301,801,901]),
                                     ("ElementData",23,[801,901]),
                                     ("ElementData",24,[301,901]),
                                     ("NodeData",23,[11,21,31,41]))
            A.plugin.set_string("NewView","Type",kind)
            A.plugin.set_number("NewView","PhysicalGroup",group)
            A.plugin.run("NewView")
            result=A.view.get_model_data_full(last(A.view.get_tags()),0)
            @test result==(kind,UInt64.(expected),[fill(2.5,3) for _ in expected],-1.,3)
        end
        A.plugin.set_string("NewView","Type","ElementData")
        A.plugin.set_number("NewView","PhysicalGroup",400)
        A.plugin.run("NewView")
        empty_tag=last(A.view.get_tags())
        @test_throws ArgumentError A.view.get_model_data(empty_tag,0)
        before=A.view.get_tags()
        for (name,bad,restore) in (("NumComp",0,1),("NumComp",1.5,1),
                                   ("PhysicalGroup",1.5,-1),("ViewTag",1.5,-1))
            A.plugin.set_number("NewView",name,bad)
            @test_throws ArgumentError A.plugin.run("NewView")
            @test A.view.get_tags()==before
            A.plugin.set_number("NewView",name,restore)
        end
    finally
        A.finalize()
    end
end

end # module PluginChecks
