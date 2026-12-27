module GmshNamesTest
using Test
using Tessella: API, gmsh

# Public SDK fixtures from Gmsh 4.15.2. The tests only use Tessella.
@testset "OCC parameter-space and projected trim wires" begin
    gm=gmsh
    occ=gm.model.occ
    gm.initialize()
    try
        function square(a,b;clockwise=false)
            corners=[(a,a),(b,a),(b,b),(a,b)]
            clockwise && reverse!(corners)
            p=[occ.addPoint(x,y,0) for (x,y) in corners]
            return occ.addWire([occ.addLine(p[i],p[mod1(i+1,4)]) for i in 1:4])
        end
        outer=square(0.1,0.9)
        hole=square(0.3,0.7;clockwise=true)
        poles=[occ.addPoint(x,y,2) for y in (0,2) for x in (0,2)]
        base=occ.addBezierSurface(poles,2)
        band=occ.addTrimmedSurface(base,[outer,hole])
        patch=occ.addBezierSurface(poles,2;wireTags=[outer])
        spatial=occ.addBezierSurface(poles,2;wireTags=[outer],wire3D=true)
        spline=occ.addBSplineSurface(poles,2;degreeU=1,degreeV=1,wireTags=[outer])
        @test occ.getMass(2,band) ≈ 1.92
        @test occ.getMass(2,patch) ≈ 2.56
        @test occ.getMass(2,spline) ≈ 2.56
        @test occ.getMass(2,spatial) ≈ 0.64
        occ.synchronize()
        boundary=gm.model.getBoundary([(2,band)],false,false,false)
        @test length(boundary)==8
        for (_,edge) in boundary
            xyz=gm.model.getValue(1,edge,[0.0])
            @test xyz[3]≈2
        end
    finally
        gm.finalize()
    end
end

@testset "Gmsh mesh mutation return values" begin
    gmsh.initialize()
    try
        mesh = gmsh.model.mesh
        gmsh.model.addDiscreteEntity(0, 1)
        gmsh.model.addDiscreteEntity(2, 2)
        @test mesh.embed(0, [1], 2, 2) === nothing
        @test mesh.getEmbedded(2, 2) == [(0, 1)]
        mesh.addNodes(0, 1, [9], [1., 2., 3.])
        @test mesh.affineTransform([1.,0,0,1, 0,1,0,0, 0,0,1,0]) === nothing
        @test mesh.getNode(9)[1] == [2, 2, 3]

        gmsh.model.add("line")
        geo = gmsh.model.geo
        geo.addLine(geo.addPoint(0, 0, 0, 0.5), geo.addPoint(1, 0, 0, 0.5))
        geo.synchronize()
        @test mesh.generate(1) === nothing
        n = length(mesh.getNodes()[1])
        @test mesh.refine() === nothing
        @test length(mesh.getNodes()[1]) == 2n - 1
    finally
        gmsh.finalize()
    end
end

@testset "Gmsh session and logger" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("keep")
        @sync for _ in 1:4
            Threads.@spawn gmsh.initialize(["-noenv"])
        end
        @test gmsh.model.getCurrent() == "keep"
        @test gmsh.option.get_number("General.Terminal") == 0
        gmsh.model.remove()
        gmsh.model.remove()
        @test gmsh.is_initialized() == 1
        @test gmsh.model.list() == [""]
        @test abs(gmsh.logger.getWallTime()-time()) < 2.0
        @test gmsh.logger.get_cpu_time() >= 0.0
        @test gmsh.logger.getMemory() > 0.0
        @test gmsh.logger.get_total_memory() == Sys.total_memory()/1048576
        mktempdir() do dir
            path = joinpath(dir, "diagnostic.txt")
            write(path, "preserve")
            gmsh.logger.start()
            try
                @test gmsh.logger.write("starting") === nothing
                @test gmsh.logger.write(path, "warning") === nothing
                @test read(path, String) == "preserve"
                @test_throws ErrorException gmsh.logger.write("test failure", "error")
                @test gmsh.logger.getLastError() == "test failure"
                @test gmsh.logger.get() == ["Info: starting", "Warning: $path", "Error: test failure"]
            finally
                gmsh.logger.stop()
            end
        end
    finally
        gmsh.finalize()
    end
    @test gmsh.isInitialized() == 0
end

@testset "The logger holds the messages of a script" begin
    mktempdir() do dir
        path = joinpath(dir, "messages.geo")
        write(path, "Printf(\"hello %g\", 3);a = missing_name + 1;" *
            "Warning(\"careful\");Error(\"own error\");Printf(\"bye\");\n")
        for run in (gmsh.open, gmsh.merge, gmsh.parser.parse)
            gmsh.initialize()
            try
                gmsh.option.setNumber("General.AbortOnError", 0)
                gmsh.logger.start()
                run(path)
                log = gmsh.logger.get(); gmsh.logger.stop()
                @test log[[1,3,4,5]] == ["Direct: hello 3", "Warning: careful", "Error: own error", "Direct: bye"]
                @test startswith(log[2], "Error: ") && endswith(log[2], "line 1: Unknown variable 'missing_name'")
                @test gmsh.logger.getLastError() == "own error"
            finally
                gmsh.logger.stop()
                gmsh.finalize()
            end
        end
    end
end

# Values of Gmsh 4.15.2.
@testset "View options have Gmsh's defaults and describe the data" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal",0)
        option = gmsh.view.option
        names = ("Min","Max","MinVisible","MaxVisible","MinX","MinY","MinZ","MaxX","MaxY","MaxZ",
                 "NbTimeStep","TimeStep","Time")
        read_all(view) = [option.getNumber(view,name) for name in names]
        list = gmsh.view.add("list")
        gmsh.view.addListData(list,"ST",1,[0.,1,0,0,0,1,0,0,0, 1,2,3,4,5,6])
        gmsh.view.addListData(list,"SP",1,[9.,9,9, -20,30,40])
        @test read_all(list) == [-20,40,-20,3,0,0,0,9,9,9,2,0,0]
        option.setNumber(list,"TimeStep",1)
        @test read_all(list) == [-20,40,4,30,0,0,0,9,9,9,2,1,1]
        text = gmsh.view.add("text")
        gmsh.view.addListData(text,"SP",1,[1.,2,3,4])
        gmsh.view.addListDataString(text,[-10.,20,30],["a","b"]);gmsh.view.addListDataString(text,[500.,600],["c"])
        @test read_all(text) == [4,4,4,4,-10,2,3,1,20,30,1,0,0]
        blank = gmsh.view.add("blank")
        @test read_all(blank) == [1e200,-1e200,1e200,-1e200,fill(floatmax(),3)...,fill(-floatmax(),3)...,0,0,0]
        @test [option.getNumber(blank,name) for name in ("Visible","NbIso","RangeType","TensorType","TargetError")] ==
            [1,10,1,1,1e-4]
        @test option.getString(blank,"Format") == "%.3g" && option.getString(blank,"Name") == "blank"
        @test option.getColor(blank,"Points") == (0,0,0,255) && option.getColor(blank,"Normals") == (255,0,0,255)
        option.setNumber(blank,"RangeType",9);option.setNumber(blank,"Axes",2.7);option.setNumber(blank,"Max",3)
        option.setColor(blank,"Axes",1,2,3,4)
        @test [option.getNumber(blank,name) for name in ("RangeType","Axes","Max")] == [1,2,-1e200]
        @test option.getColor(blank,"Axes") == (1,2,3,4)
        for call in (()->option.getNumber(blank,"Foo"),()->option.setNumber(blank,"Foo",1),
                     ()->option.getString(blank,"Foo"),()->option.getColor(blank,"Foo"))
            @test_throws "option 'Foo' in view with tag $blank" call()
        end
        gmsh.option.setNumber("View[2].NbIso",4)
        @test option.getNumber(blank,"NbIso") == 4 && gmsh.option.getNumber("View[0].Max") == 40
        @test_throws "option 'View[0].Foo'" gmsh.option.getNumber("View[0].Foo")
        @test_throws "View[7].Max" gmsh.option.getNumber("View[7].Max")

        gmsh.model.add("m");mesh = gmsh.model.mesh
        for surface in 1:2;gmsh.model.addDiscreteEntity(2,surface);end
        mesh.addNodes(2,1,[1,2,3,4],[0.,0,0,1,0,0,1,1,0,0,1,0]);mesh.addNodes(2,2,[5,6],[2.,0,0,2,1,.5])
        mesh.addElements(2,1,[2],[[1,2]],[[1,2,3,1,3,4]]);mesh.addElements(2,2,[2],[[3,4]],[[2,5,6,2,6,3]])
        nodal = gmsh.view.add("nodal")
        gmsh.view.addModelData(nodal,0,"m","NodeData",collect(1:6),[[1.],[2.],[3.],[4.],[50.],[-6.]])
        gmsh.view.addModelData(nodal,3,"m","NodeData",[1,2,3],[[-100.],[7.],[8.]],2.5)
        @test read_all(nodal) == [-100,50,-6,50,0,0,0,2,1,.5,4,0,0]
        gmsh.model.setVisibility([(2,2)],0)
        @test read_all(nodal)[1:4] == [-100,50,1,4]
        gmsh.model.setVisibility([(2,2)],1);mesh.setVisibility([3],0)
        @test read_all(nodal)[1:4] == [-100,50,-6,4]
        mesh.setVisibility([3],1);option.setNumber(nodal,"TimeStep",3)
        @test read_all(nodal) == [-100,50,-100,8,0,0,0,2,1,.5,4,3,2.5]
        rows = gmsh.view.add("rows")
        gmsh.view.addModelData(rows,0,"m","ElementNodeData",[1,2,3,99],[[1.,2,3],[4.,5,6],[-7.],[800.,900,1000]])
        @test read_all(rows)[1:4] == [-7,6,-7,6]
        tensor = gmsh.view.add("tensor");tensors = [[1.,2,3,2,5,6,3,6,-9],[4.,.5,0,-.5,1,2,0,-2,3],[0.,1,0,1,0,0,0,0,7]]
        gmsh.view.addModelData(tensor,0,"m","NodeData",collect(1:6),[tensors;tensors])
        for (type,low,high) in ((1,4.4440972,17.406895),(2,3.9648412,8.4049689),(3,-11.589752,2.0175794),(4,-11.589752,8.4049689))
            option.setNumber(tensor,"TensorType",type)
            @test read_all(tensor)[1:4] ≈ [4.4440972,17.406895,low,high] rtol=1e-7
        end
        option.setNumber(tensor,"TensorType",1);option.setNumber(tensor,"ForceNumComponents",3)
        for (i,component) in enumerate((0,4,8));option.setNumber(tensor,"ComponentMap$(i-1)",component);end
        @test read_all(tensor)[3:4] ≈ [5.0990195,10.34408] rtol=1e-7
        mesh.clear() # a model without elements has no extent
        @test read_all(nodal)[5:10] == [fill(floatmax(),3);fill(-floatmax(),3)]
    finally
        gmsh.finalize()
    end
end

@testset "Gmsh ONELAB and parser names are regular expressions" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal",0)
        db = gmsh.onelab
        db.clear()
        db.setNumber("b",[1.]); db.setString("a",["s"])
        db.setNumber("Mesh/x",[2.]); db.setString("b",["t"])
        # Numbers precede strings; the two may share a name (Gmsh 4.15.2).
        @test db.getNames() == db.get_names("") == ["Mesh/x","b","a","b"]
        @test db.getNames("a") == ["a"]
        @test db.getNames("^b\$") == ["b","b"]
        @test db.getNames("M.*x") == ["Mesh/x"]
        @test db.getNames("*") == db.getNames("[") == String[]
        @test db.getNumber("nope") == Float64[]
        @test db.getString("Mesh/x") == String[]
        # `clear` takes one exact name, and the number of two parameters.
        db.clear("b")
        @test db.getNames() == ["Mesh/x","a","b"]
        @test db.getNumber("b") == Float64[]
        @test db.getString("b") == ["t"]
        db.clear("M*"); db.clear("missing")
        @test db.getNames() == ["Mesh/x","a","b"]
        db.clear("b")
        @test db.getNames() == ["Mesh/x","a"]
        # The native module keeps its globs and its error for missing names.
        @test API.onelab.get_names("*x") == ["Mesh/x"]
        @test_throws ArgumentError API.onelab.get_number("nope")
        db.clear()
        @test isempty(db.getNames())

        parser = gmsh.parser
        parser.setNumber("lc",[1.,2.]); parser.setString("name",["s"])
        parser.setNumber("zz",[3.]); parser.setString("la",["t"])
        @test parser.getNames("^l|zz") == ["lc","zz","la"]
        @test parser.getNames("^n") == parser.get_names("me\$") == ["name"]
        @test parser.getNames("(") == String[]
    finally
        gmsh.finalize()
    end
end

@testset "Gmsh ONELAB client levels and automatic discrete tags" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal",0)
        db = gmsh.onelab
        db.clear()
        db.setNumber("x",[1.])
        @test db.getChanged("Gmsh") == 31
        @test db.get_changed("x") == 0
        db.setChanged("Gmsh",9)
        db.setNumber("x",[1.])
        @test db.getChanged("") == 9
        db.setNumber("x",[2.])
        @test db.getChanged("") == 31
        db.set_changed("",0)
        @test !API.onelab.get_changed("Gmsh")
        @test db.getChanged("Gmsh") == 0
        db.setString("s",["value"])
        db.setChanged("unknown",1)
        @test db.getChanged("unknown") == 0
        @test db.getChanged("Gmsh") == 31
        db.clear()
        @test db.getChanged("") == 0

        mesh = gmsh.model.mesh
        surface = gmsh.model.addDiscreteEntity(2,-1)
        @test surface == 1
        mesh.addNodes(2,surface,[1,2,3],[0.,0,0,1,0,0,0,1,0])
        mesh.addElementsByType(surface,2,[1],[1,2,3])
        @test_throws ArgumentError mesh.classifySurfaces(1.,true,false,pi,"yes")
        @test mesh.classifySurfaces(1.,true,false,pi,true) === nothing
        points = gmsh.model.getEntities(0)
        @test !isempty(points)
        @test gmsh.model.geo.addPoint(2,2,0) > maximum(last,points)
        gmsh.clear()
        @test gmsh.model.addDiscreteEntity(2,9) == 9
        @test_throws ArgumentError gmsh.model.addDiscreteEntity(2,-1,[999])
        @test gmsh.model.geo.getMaxTag(2) == 9
        @test gmsh.model.addDiscreteEntity(2,-1) == 10
        @test gmsh.model.geo.getMaxTag(2) == 10
        @test gmsh.model.addDiscreteEntity(3,typemax(Int32)) == typemax(Int32)
        @test_throws ArgumentError gmsh.model.addDiscreteEntity(3,-1)
    finally
        gmsh.finalize()
    end
end

@testset "Gmsh GEO shells and pending Physical declarations" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal",0)
        m = gmsh.model
        geo = m.geo
        for (x,y,z) in ((0,0,0),(1,0,0),(0,1,0),(0,0,1))
            geo.addPoint(x,y,z,1)
        end
        for (a,b) in ((1,2),(2,3),(3,1),(1,4),(2,4),(3,4))
            geo.addLine(a,b)
        end
        for edges in ([1,2,3],[1,5,-4],[2,6,-5],[3,4,-6])
            geo.addPlaneSurface([geo.addCurveLoop(edges)])
        end
        @test_throws ArgumentError geo.addSurfaceLoop([1,2,3,999],7)
        shell = geo.addSurfaceLoop([-1,2,3,4],7)
        @test_throws ArgumentError geo.addVolume([999],8)
        volume = geo.add_volume([shell],8)
        @test [geo.getMaxTag(d) for d in -2:3] == [7,4,4,6,4,8]
        @test geo.addPhysicalGroup(3,[volume],-1,"interior") == 1
        members = [1,2,3,4]
        @test geo.add_physical_group(2,members;name="wall") == 2
        empty!(members)
        @test_throws ArgumentError geo.addPhysicalGroup(2,[1],2,"duplicate")
        @test m.getPhysicalName(3,1) == "interior"
        @test isempty(m.getPhysicalGroups())
        @test isempty(m.getEntities())
        geo.synchronize()
        geo.synchronize()
        @test m.getEntities(3) == [(3,8)]
        @test m.getBoundary([(3,8)],false,true) == [(2,-1),(2,2),(2,3),(2,4)]
        @test m.getPhysicalGroups() == [(2,2),(3,1)]
        @test m.getEntitiesForPhysicalGroup(2,2) == [1,2,3,4]
        @test m.getEntitiesForPhysicalName("interior") == [(3,8)]
        m.mesh.generate(3)
        @test m.mesh.getElementTypes(3) == [4]
        @test length(m.mesh.getNodes()[1]) == 7
        @test geo.addPhysicalGroup(2,[1],-1,"floor") == 3
        @test_throws ArgumentError m.addPhysicalGroup(2,[1],3)
        m.removePhysicalGroups([(2,3)])
        geo.synchronize()
        @test m.getPhysicalName(2,3) == ""
        @test m.getPhysicalGroups() == [(2,2),(3,1)]
        geo.removePhysicalGroups([(2,2)])
        @test m.getPhysicalGroups() == [(3,1)]
        geo.removePhysicalGroups()
        @test m.getPhysicalGroups() == [(3,1)]
        @test geo.addPhysicalGroup(2,[4],-1,"side") == 4
        geo.synchronize()
        @test m.getPhysicalGroups() == [(2,4)]
        @test m.getPhysicalName(3,1) == "interior"
        gmsh.clear()
        @test [geo.get_max_tag(d) for d in -2:3] == zeros(Int,6)
        geo.setMaxTag(0,42)
        @test geo.addPoint(0,0,0) == 43
        @test_throws ArgumentError geo.setMaxTag(4,1)
    finally
        gmsh.finalize()
    end
end

@testset "Gmsh literal zero tags and automatic name tags" begin
    gmsh.initialize()
    try
        m = gmsh.model
        geo = m.geo
        for (x,y) in ((0,0),(1,0),(0,1))
            geo.addPoint(x,y,0)
        end
        edges = [geo.addLine(i,mod1(i+1,3)) for i in 1:3]
        @test geo.addCurveLoop(edges,0) == 0
        @test geo.addCurveLoop(edges) == 1
        @test geo.addPlaneSurface([1],0) == 0
        @test geo.addPhysicalGroup(0,[1],0,"zero") == 0
        @test_throws ArgumentError m.addPhysicalGroup(0,[1],0)
        geo.synchronize()
        @test m.getEntities(2) == [(2,0)]
        @test m.getEntitiesForPhysicalGroup(0,0) == [1]
        @test m.getPhysicalName(0,0) == ""
        @test m.getPhysicalName(0,1) == "zero"
        @test m.add_physical_group(1,[1],0,"wire") == 0
        @test m.getPhysicalGroups() == [(0,0),(1,0)]
        @test m.getPhysicalName(1,0) == ""
        @test m.getPhysicalName(1,1) == "wire"
        @test m.addPhysicalGroup(2,[0]) == 1
        # Tessella's native convenience API retains its tag=0 default.
        @test API.model.add_physical_group(0,[2];tag=0) == 2
    finally
        gmsh.finalize()
    end
end

@testset "Gmsh built-in spline, Bézier and ellipse declarations" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal",0)
        m = gmsh.model
        geo = m.geo
        for (x,y) in ((0,0),(1,2),(2,2),(3,0),(2,0),(0,1))
            geo.addPoint(x,y,0,0.5)
        end
        ids = [1,2,3,5,4]
        @test_throws ArgumentError geo.addSpline([1,8],99)
        @test_throws ArgumentError geo.addBSpline([1])
        @test_throws ArgumentError geo.addEllipseArc(5,1,99,6)
        @test geo.getMaxTag(1) == 0
        @test geo.add_spline(ids) == 1
        @test geo.addBSpline(ids,2) == 2
        @test geo.add_bezier(ids;tag=3) == 3
        @test geo.add_ellipse_arc(5,1,5,6,-1,0,0,0) == 4
        @test_throws ArgumentError geo.addBezier(ids,1)
        empty!(ids)
        @test isempty(m.getEntities(1))
        geo.synchronize()
        @test [m.getType(1,i) for i in 1:4] == ["Nurb","Nurb","Nurb","Ellipse"]
        @test m.getValue(1,1,[0.25,0.5]) ≈ [1,2,0,2,2,0]
        @test m.getValue(1,2,[0.25,0.5]) ≈ [1.15625,1.6875,0,1.75,1.5,0]
        @test m.getValue(1,3,[0.25,0.5]) ≈ [0.94921875,1.265625,0,1.6875,1.25,0]
        @test m.getValue(1,4,[0.5]) ≈ [sqrt(2),sqrt(2)/2,0]
        @test m.getBoundary([(1,1)]) == [(0,1),(0,4)]
        @test m.getBoundary([(1,4)]) == [(0,5),(0,6)]
        m.mesh.generate(1)
        @test [length(only(m.mesh.getElements(1,i)[2])) for i in 1:4] == [13,10,9,5]
    finally
        gmsh.finalize()
    end
end

@testset "Gmsh built-in curve loop discovery" begin
    gmsh.initialize()
    try
        m = gmsh.model
        geo = m.geo
        for (x,y) in ((0,0),(1,0),(0,1),(2,0),(3,0),(2,1))
            geo.addPoint(x,y,0)
        end
        for (a,b) in ((1,2),(2,3),(3,1),(4,5),(5,6),(6,4),(3,4))
            geo.addLine(a,b)
        end
        @test isempty(geo.addCurveLoops(Int[]))
        @test isempty(geo.addCurveLoops([1,2]))
        @test_throws ArgumentError geo.addCurveLoops([1,2,3,7])
        @test_throws ArgumentError geo.addCurveLoops([1,2,3,99])
        @test geo.getMaxTag(-1) == 0
        loops = geo.add_curve_loops([3,4,1,6,5,2])
        @test loops == [1,2]
        surfaces = [geo.addPlaneSurface([t]) for t in loops]
        geo.synchronize()
        @test m.getBoundary([(2,surfaces[1])],false,true,false) == [(1,-3),(1,-2),(1,-1)]
        @test m.getBoundary([(2,surfaces[2])],false,true,false) == [(1,4),(1,5),(1,6)]
        periodic = geo.addSpline([4,5,6,4])
        @test geo.addCurveLoops([1,2,3,-periodic]) == [3,4]
        face = geo.addPlaneSurface([3])
        geo.synchronize()
        @test m.getBoundary([(2,face)],false,true,false) == [(1,-periodic)]
    finally
        gmsh.finalize()
    end
end

@testset "Gmsh built-in surface fillings" begin
    gmsh.initialize()
    try
        m = gmsh.model
        geo = m.geo
        for (x,y,z) in ((0,0,0),(1,0,0),(1,1,1),(0,1,0))
            geo.addPoint(x,y,z,0.5)
        end
        loop = geo.addCurveLoop([geo.addLine(i,mod1(i+1,4)) for i in 1:4])
        @test_throws ArgumentError geo.addSurfaceFilling([loop],19,99)
        @test geo.getMaxTag(2) == 0
        @test geo.addSurfaceFilling([loop]) == 1
        @test_throws ArgumentError geo.addPlaneSurface([loop],1)
        @test geo.copy([(2,1)]) == [(2,5)]
        @test isempty(m.getEntities(2))
        geo.synchronize()
        geo.synchronize()
        @test m.getEntities(2) == [(2,1),(2,5)]
        for tag in (1,5)
            @test m.getType(2,tag) == "Surface"
            @test m.getValue(2,tag,[0.25,0.25,0.5,0.5]) ≈ [0.25,0.25,0.0625,0.5,0.5,0.25]
        end
        gmsh.clear()
        @test geo.getMaxTag(2) == 0
        for (x,y,z) in ((1,0,0),(0,1,0),(0,0,1),(0,0,0))
            geo.addPoint(x,y,z,0.5)
        end
        arcs = [geo.addCircleArc(i,4,mod1(i+1,3);nz=0) for i in 1:3]
        wire = geo.addCurveLoop(arcs)
        @test geo.add_surface_filling([wire];tag=8,sphereCenterTag=4) == 8
        geo.synchronize()
        @test m.getValue(2,8,[0.25,0.25]) ≈ [cospi(0.125),0,sinpi(0.125)]
    finally
        gmsh.finalize()
    end
end

@testset "Gmsh view options, time steps and detached data" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("sample")
        v = gmsh.view
        a = v.add("A")
        b = v.add("B")
        v.option.setNumber(a, "Visible", 1)
        v.option.set_string(a, "Name", "field")
        v.option.set_color(a, "Points", 20, 30, 40)
        v.option.copy(a, b)
        v.option.setNumber(a, "Visible", 0)
        @test v.option.get_number(b, "Visible") == 1
        @test v.option.getString(a, "Name") == "field"
        @test v.option.get_string(b, "Name") == "B"
        @test v.option.getColor(b, "Points") == (20, 30, 40, 255)
        @test_throws ArgumentError v.option.setNumber(-1, "Visible", 1)
        @test_throws MethodError v.option.setNumber("General.Terminal", 1)
        @test gmsh.option.getNumber("General.Terminal") == 0

        v.addModelData(a, 2, "sample", "NodeData", [3, 1], [[4.], [2.]], 3.5, 1)
        @test v.option.getNumber(a, "NbTimeStep") == 3
        @test v.get_model_data(a, 0) == ("NodeData", UInt64[], Vector{Float64}[], 0., 1)
        @test v.getHomogeneousModelData(a, 1) == ("NodeData", UInt64[], Float64[], 0., 1)
        @test API.view.get_model_data(a, 2) == (["NodeData"], [1, 3], [2., 4.])
        @test API.view.get_homogeneous_model_data(a, 2, "sample") == (["NodeData"], [1, 3], [2., 4.])
        alias = v.addAlias(a)
        v.remove(a)
        data = v.getModelData(alias, 2)
        @test data == ("NodeData", [1, 3], [[2.], [4.]], 3.5, 1)
        data[2][1] = 99
        data[3][1][1] = 10
        flat = v.get_homogeneous_model_data(alias, 2)
        @test flat == ("NodeData", [1, 3], [2., 4.], 3.5, 1)
        flat[3][1] = 11
        @test v.getModelData(alias, 2)[3] == [[2.], [4.]]
        @test_throws ArgumentError v.getModelData(alias, 3)
        @test_throws ArgumentError v.getListData(alias)
        v.addModelData(b, 0, "sample", "ElementNodeData", [1, 2], [[1.,2.], [4.,5.,6.]], 1., 1)
        @test v.getHomogeneousModelData(b, 0) ==
            ("ElementNodeData", [1, 2], [1., 2., 0., 4., 5., 6.], 1., 1)

        t = v.add("text")
        @test v.getListData(t) == (String[], Int32[], Vector{Float64}[])
        v.addListDataString(t, [2.,3.], ["label"])
        v.add_list_data_string(t, [4.,5.,6.], ["a","b"], ["Font","Helvetica","FontSize","20"])
        @test v.get_list_data_strings(t, 2) == ([2.,3.,2.,3.], ["label","label"], ["",""])
        @test v.getListDataStrings(t, 3) == ([4.,5.,6.,4.,5.,6.], ["a","b"], ["",""])
        @test_throws ArgumentError v.addListDataString(t, [1,2], ["bad"], ["Font"])
        @test v.option.getNumber(t, "NbTimeStep") == 2
        line = [1.,2.,3.,4.,5.,6.,0.,1.]
        point = [1.,2.,3.,4.]
        v.addListData(t, "SL", 1, line)
        v.addListData(t, "SP", 1, point)
        lists = v.getListData(t)
        @test lists == (["SP","SL"], Int32[1,1], [point,line])
        lists[3][1][1] = 99
        @test v.get_list_data(t)[3][1] == point
        @test API.view.get_list_data(t) == (["SP","SL"], [point, line])
    finally
        gmsh.finalize()
    end
end

@testset "Gmsh GEO pending copies and loop orientation" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        geo = gmsh.model.geo
        p = [geo.addPoint(x,y,0) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
        c = [geo.addLine(p[1],p[2]), geo.addLine(p[3],p[2]),
             geo.addLine(p[3],p[4]), geo.addLine(p[4],p[1])]
        @test_throws ArgumentError geo.addCurveLoop(c, -1, false)
        loop = geo.addCurveLoop(c[[1,3,2,4]], -1, true)
        @test loop == 1
        face = geo.addPlaneSurface([loop])
        @test_throws ArgumentError geo.copy([(0,1),(1,999)])
        @test geo.copy([(0,1)]) == [(0,5)]
        @test geo.copy([(1,1)]) == [(1,5)]
        @test geo.copy([(2,face)]) == [(2,6)]
        @test isempty(gmsh.model.getEntities())
        geo.synchronize()
        @test gmsh.model.getEntities(0) == [(0,t) for t in 1:25]
        @test gmsh.model.getEntities(2) == [(2,1),(2,6)]
        @test gmsh.model.getBoundary([(1,5)],false) == [(0,8),(0,9)]
        @test gmsh.model.getBoundary([(2,1)],false,true) == [(1,1),(1,-2),(1,3),(1,4)]
        @test gmsh.model.getBoundary([(2,6)],false,true) == [(1,t) for t in 7:10]
        @test geo.addCurveLoop([1,-2,3,4]) == 2
        geo.mesh.setAlgorithm(2,face,6)
        geo.mesh.setSizeFromBoundary(2,face,0)
        geo.synchronize()
        @test gmsh.model.getBoundary([(2,6)],false,true) == [(1,t) for t in 7:10]
        @test API.CURRENT[].meshing.algorithm[(2,face)] == 6
        @test API.CURRENT[].meshing.size_from_boundary[(2,face)] == 0
        gmsh.clear()
        @test isempty(gmsh.model.getEntities())
        @test geo.addPoint(0,0,0) == 1
    finally
        gmsh.finalize()
    end
end

@testset "Gmsh GEO removal, duplicates and reversed group members" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        m = gmsh.model
        geo = m.geo
        function square(x)
            p = [geo.addPoint(x+a,b,0,0.5) for (a,b) in ((0,0),(1,0),(1,1),(0,1))]
            c = [geo.addLine(p[i],p[mod1(i+1,4)]) for i in 1:4]
            return geo.addPlaneSurface([geo.addCurveLoop(c)])
        end
        square(0)
        # A negative member is the reversed Curve.
        @test geo.addPhysicalGroup(1,[-1,2],7) == 7
        geo.synchronize()
        @test m.addPhysicalGroup(1,[-3,4]) == 8
        @test m.getEntitiesForPhysicalGroup(1,7) == [1,2]
        @test [m.getPhysicalGroupsForEntity(1,t) for t in 1:4] == [[-7],[7],[-8],[8]]
        geo.remove([(1,1)])                      # bounds the Surface
        geo.synchronize()
        @test length(m.getEntities()) == 9
        geo.remove([(2,1)])
        geo.remove([(1,1)],true)                 # its Points bound other Curves
        geo.synchronize()
        @test m.getEntities() == [[(0,t) for t in 1:4];[(1,t) for t in 2:4]]
        gmsh.clear()
        square(0)
        geo.remove([(2,1)],true)
        geo.synchronize()
        @test isempty(m.getEntities())
        gmsh.clear()
        square(0);square(1)
        geo.addPhysicalGroup(1,[8],3)
        geo.removeAllDuplicates()
        geo.synchronize()
        @test m.getEntities(0) == [(0,t) for t in (1,2,3,4,6,7)]
        @test m.getBoundary([(2,2)],false,true) == [(1,5),(1,6),(1,7),(1,-2)]
        @test m.getEntitiesForPhysicalGroup(1,3) == [2]
        gmsh.clear()
        square(0);square(1)
        geo.extrude([(2,1)],0,0,1)               # merges the shared Line too
        geo.synchronize()
        @test [length(m.getEntities(d)) for d in 0:3] == [10,15,7,1]
        @test m.getBoundary([(2,2)],false,true) == [(1,5),(1,6),(1,7),(1,-2)]
    finally
        gmsh.finalize()
    end
end

# A script draws a primitive without the kernel. The API and the next script
# find it there all the same. Tags and counts are Gmsh 4.15.2's.
@testset "The OpenCASCADE kernel holds the shapes of a script: $name" for (name, text, tags, added, copied, drilled) in (
        ("box", "Box(7)={0,0,0,1,1,1};", [8, 12, 6, 7], (8, 11, 8, 38), ([(3, 8)], [16, 24, 12, 2]), ([(3, 7)], [15, 21, 7, 1])),
        ("cylinder", "Cylinder(2)={0,0,0,0,0,1,.5};", [2, 3, 3, 2], (3, 5, 5, 20), ([(3, 3)], [4, 6, 6, 2]), ([(3, 2)], [8, 12, 6, 1])),
        ("line", "Point(1)={0,0,0};Point(2)={1,0,0};Line(1)={1,2};", [2, 1, 0, 0], (1, 5, 2, 14), ([(1, 2)], [4, 2, 0, 0]), nothing))
    G = gmsh
    occ = G.model.occ
    counts() = [length(G.model.getEntities(d)) for d in 0:3]
    function with_script(f)
        G.initialize()
        try
            G.option.setNumber("General.Terminal", 0)
            mktempdir() do directory
                write(joinpath(directory, "a.geo"), "SetFactory(\"OpenCASCADE\");\n$text\n")
                G.open(joinpath(directory, "a.geo")); f(directory)
            end
        finally
            G.finalize()
        end
    end
    top = findlast(>(0), tags) - 1
    with_script() do _
        @test sort(occ.getEntities()) == sort(G.model.getEntities()) && [occ.getMaxTag(d) for d in 0:3] == tags
        new = (occ.addSphere(.5, .5, .5, .4), occ.addPoint(2, 2, 2), occ.addDisk(3, 3, 3, 1, 1)); occ.synchronize()
        @test (new..., length(G.model.getEntities())) == added
    end
    with_script() do _
        made = occ.copy(occ.getEntities(top)); occ.synchronize()
        @test (made, counts()) == copied
    end
    drilled === nothing || with_script() do _
        left, _ = occ.cut(occ.getEntities(3), [(3, occ.addSphere(.5, .5, .5, .6))]); occ.synchronize()
        @test (left, counts()) == drilled
    end
    drilled === nothing || with_script() do directory
        # The second script moves the shape of the first and draws beside it.
        write(joinpath(directory, "b.geo"), "SetFactory(\"OpenCASCADE\");\nBox($(tags[4]+1))={5,0,0,1,1,1};\nTranslate{0,0,9}{Volume{$(tags[4])};}\n")
        G.merge(joinpath(directory, "b.geo"))
        @test last.(G.model.getEntities(3)) == [tags[4], tags[4] + 1] && G.model.getBoundingBox(3, tags[4])[3] == 9
    end
end

@testset "Empty and mixed lists do nothing, as in Gmsh" begin
    G = gmsh
    G.initialize()
    try
        G.option.setNumber("General.Terminal", 0)
        occ = G.model.occ
        occ.addBox(0, 0, 0, 1, 1, 1); occ.synchronize()
        none = Tuple{Int,Int}[]
        occ.translate(none, 1, 0, 0); occ.rotate(none, 0, 0, 0, 0, 0, 1, 1); occ.dilate(none, 0, 0, 0, 2, 2, 2)
        occ.mirror(none, 1, 0, 0, 0); occ.symmetrize(none, 1, 0, 0, 0); occ.affineTransform(none, [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0])
        occ.synchronize(); G.model.mesh.setSize(none, 1)
        @test G.model.getBoundingBox(-1, -1) == (0, 0, 0, 1, 1, 1)
        # A group without members reserves its tag and is not listed.
        @test (G.model.addPhysicalGroup(3, Int[]), G.model.addPhysicalGroup(3, Int[], 7), G.model.addPhysicalGroup(3, [1])) == (1, 7, 8)
        @test G.model.getPhysicalGroups() == [(3, 8)]
        # Only the Points take the size.
        G.model.mesh.setSize(G.model.getEntities(), 0.5); G.model.mesh.generate(1)
        @test length(G.model.mesh.getElementsByType(1)[1]) == 24
    finally
        G.finalize()
    end
end

# Expected tags, counters and coordinates are Gmsh 4.15.2's for the same calls.
@testset "Gmsh GEO transforms, copies of Volumes, splits and compound curves" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        m = gmsh.model;geo = m.geo
        points() = [m.getValue(d,t,Float64[]) for (d,t) in m.getEntities(0)]
        counters() = [geo.getMaxTag(d) for d in -2:3]
        function square(x=0;fresh=true)
            fresh && gmsh.clear()
            p = [geo.addPoint(x+a,b,0,0.3) for (a,b) in ((0,0),(1,0),(1,1),(0,1))]
            c = [geo.addLine(p[i],p[mod1(i+1,4)]) for i in 1:4]
            return geo.addPlaneSurface([geo.addCurveLoop(c)])
        end
        corners = [[0,0,0],[1,0,0],[1,1,0],[0,1,0]]
        turned = [[cos(0.7) -sin(0.7) 0;sin(0.7) cos(0.7) 0;0 0 1]*p for p in corners]
        for (move,expected) in (
                (s->geo.translate(s,1,2,3),[p+[1,2,3] for p in corners]),
                (s->geo.rotate(s,0,0,0,0,0,1,0.7),turned),
                (s->geo.dilate(s,0.5,0.5,0,2,3,4),[[2p[1]-0.5,3p[2]-1,0] for p in corners]),
                (s->geo.mirror(s,1,0,0,-2),[[4-p[1],p[2],0] for p in corners]),
                (s->geo.symmetrize(s,1,0,0,-2),[[4-p[1],p[2],0] for p in corners]))
            @test move([(2,square())]) === nothing
            geo.synchronize()
            @test points() ≈ expected
            # The signed boundary names the same Curves.
            square();geo.synchronize()
            move(m.getBoundary([(2,1)]));geo.synchronize()
            @test points() ≈ expected
        end
        # What coincides afterwards is one entity, and numbering goes on after it.
        square();geo.addLine(geo.addPoint(2,0,0),geo.addPoint(2,1,0))
        geo.translate([(1,5)],-1,0,0)
        @test counters() == [0,1,4,4,1,0]
        @test geo.addPoint(7,7,7) == 5 && geo.addLine(1,3) == 5
        geo.synchronize()
        @test length(m.getEntities()) == 11
        @test_throws ArgumentError geo.translate([(0,1),(0,99)],1,0,0)
        @test_throws ArgumentError geo.translate([(2,-1)],1,0,0)
        @test points()[1] == [0,0,0]
        # A swept Volume has no Surface Loop of its own, and can be copied.
        square();geo.extrude([(2,1)],0,0,1)
        @test geo.copy([(3,1)]) == [(3,27)]
        @test counters() == [0,1,110,57,53,27]
        geo.translate([(3,27)],0,0,1);geo.synchronize()
        @test [length(m.getEntities(d)) for d in 0:3] == [12,20,11,2]
        # The copy of a reversed Curve runs backwards.
        square();copy = only(geo.copy([(1,-2)]));geo.synchronize()
        @test [m.getValue(1,copy[2],[u]) for u in (0,1)] == [[1,1,0],[1,0,0]]
        # Splits at control points; a closed curve joins its first and last piece.
        gmsh.clear()
        for (x,y) in ((0,0),(2,0),(3,1),(2,2),(0,2));geo.addPoint(x,y,0,0.4);end
        geo.addSpline([1,2,3,4,5,1]);geo.addPlaneSurface([geo.addCurveLoop([1])])
        geo.addPhysicalGroup(1,[1],7)
        @test geo.splitCurve(1,[2,4]) == [8,9]
        geo.synchronize()
        @test m.getBoundary([(1,8)],false) == [(0,2),(0,4)]
        @test m.getBoundary([(2,1)]) == [(1,8),(1,9)]
        @test m.getEntitiesForPhysicalGroup(1,7) == [8,9]
        geo.addPolyline([1,2,3,4,5]);geo.addBezier([1,2,3])
        @test geo.split_curve(10,[3,3,99]) == [12,13]
        for curve in (11,99,-12);@test_throws ArgumentError geo.splitCurve(curve,[2]);end
        # Compound curves take points from their members.
        square()
        @test [geo.addCompoundSpline([1,2,3]),geo.addCompoundBSpline([1,2]),
               geo.addCompoundSpline([1,2],3),geo.addCompoundBSpline([1,-4],2,30)] == [5,6,7,30]
        geo.synchronize()
        @test counters()[3:4] == [60,30]
        for (curve,u,x,y) in ((5,0.13,0.39,0),(5,0.77,0.69,1),(6,0.5,0.9916666666666667,0.008333333333333333),
                (7,0.77,1,0.54),(30,0.13,0.337103,0.002197),(30,0.77,0.232231,0.456533))
            @test m.getValue(1,curve,[u]) ≈ [x,y,0] atol=1e-14
        end
        for (curves,intervals,tag) in (([],5,-1),([1,99],5,-1),([1],-1,-1),([1],5,2))
            @test_throws ArgumentError geo.addCompoundSpline(curves,intervals,tag)
        end
        @test counters()[3:4] == [60,30]
        # Without layers, too, a swept Surface is the exact sweep of its curve.
        gmsh.clear()
        for (x,z) in ((1,0),(2,0.4),(1.5,1));geo.addPoint(x,0,z,0.3);end
        geo.addSpline([1,2,3]);geo.revolve([(1,1)],0,0,0,0,0,1,1.1);geo.synchronize()
        x,y,z = m.getValue(2,5,[0.3,0.4])
        @test [hypot(x,y),0,z] ≈ m.getValue(1,1,[0.3])
    finally
        gmsh.finalize()
    end
end

@testset "Gmsh GEO calls continue what a script left" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        m = gmsh.model;geo = m.geo
        square = "Point(1)={0,0,0,.3};Point(2)={1,0,0,.3};Point(3)={1,1,0,.3};Point(4)={0,1,0,.3};\n"*
            "Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};\n"*
            "Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};\n"
        # Entities after the script, and after one more Point and a synchronization.
        for (edit,next,kept) in (
                ("Translate{1,2,3}{Surface{1};}",5,()->m.getValue(0,3,Float64[]) == [2,3,3]),
                ("Extrude{0,0,1}{Surface{1};}",15,()->m.getValue(0,5,Float64[]) == [0,0,1]),
                ("Symmetry{1,0,0,-1}{Duplicata{Surface{1};}}",15,()->m.getValue(0,5,Float64[]) == [2,0,0]),
                ("Point(11)={1,0,0};Point(12)={2,0,0};Line(11)={11,12};Coherence;",13,
                    ()->m.getBoundary([(1,11)],false) == [(0,2),(0,12)]),
                ("Delete{Surface{1};}Delete{Curve{1};}",5,()->isempty(m.getEntities(2))))
            mktempdir() do directory
                path = joinpath(directory,"start.geo");write(path,square*edit*"\n")
                gmsh.open(path)
                before = m.getEntities()
                @test geo.addPoint(9,9,9) == next
                geo.synchronize()
                @test m.getEntities() == sort([before;(0,next)])
                @test kept()
            end
        end
        mktempdir() do directory
            path = joinpath(directory,"compound.geo")
            write(path,square*"Compound Spline(10)={1,2} Using 4;\nCompound BSpline(11)={1,2} Using 2;\n")
            gmsh.open(path)
            @test length(m.getEntities(0)) == 4+6+2
            @test m.getValue(1,10,[0.5]) == [1,0,0]
            @test m.getValue(1,11,[0.5]) ≈ [0.875,0.125,0]
            # Its Curve Loops, Surfaces and Volumes can be built on. The second
            # Surface on Loop 1 merges with the first when the Volume moves.
            write(path,square*"Extrude{0,0,1}{Surface{1};}\n");gmsh.open(path)
            @test geo.addCurveLoop([1,2,3,4]) == 2 && geo.addPlaneSurface([1]) == 27
            geo.translate([(3,1)],0,0,5);geo.synchronize()
            @test [geo.getMaxTag(d) for d in -2:3] == [0,2,14,20,26,1]
            @test m.getBoundingBox(3,1)[3] ≈ 5 atol=1e-6
        end
    finally
        gmsh.finalize()
    end
end

# Points on a sphere or a parametric surface, and what is built on them. Coordinates,
# types and node counts are Gmsh 4.15.2's.
@testset "Gmsh GEO geometries that points lie on" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        m = gmsh.model;geo = m.geo
        function patch(kind,numbers,strings,places,size)
            surface = geo.addGeometry(kind,numbers,strings)
            p = [geo.addPointOnGeometry(surface,x,y,0,size) for (x,y) in places]
            l = [geo.addLine(p[i],p[mod1(i+1,length(p))]) for i in eachindex(p)]
            geo.addPlaneSurface([geo.addCurveLoop(l)]);geo.synchronize()
        end
        triangle = ((0.1,0.2),(0.5,0.2),(0.3,0.6))
        counts() = [length(m.mesh.getNodes(d)[1]) for d in 1:2]
        patch("PolarSphere",[0,0,0,2],[],triangle,0.2)
        @test m.getValue(0,1,[]) ≈ [-8/21,-16/21,38/21]
        @test m.getValue(1,1,[0.5]) ≈ [-1.0619469026548674,-0.7079646017699115,1.5398230088495575]
        @test (m.getType(1,1),m.getType(2,1)) == ("Line","Parametric surface")
        @test m.getValue(2,1,[0.2,0.3]) ≈ [-0.7079646017699116,-1.0619469026548674,1.5398230088495577]
        @test m.reparametrizeOnSurface(1,2,[0.5],1) ≈ [0.4,0.4]
        @test m.getParametrization(2,1,m.getValue(2,1,[0.2,0.3])) ≈ [0.2,0.3]
        @test vcat(m.getParametrizationBounds(2,1)...) ≈ [0.1,0.2,0.5,0.6]
        @test m.isInside(2,1,[m.getValue(2,1,[0.3,0.3]);m.getValue(2,1,[0.12,0.5])]) == 1
        @test m.getClosestPoint(2,1,1.5*m.getValue(2,1,[0.3,0.3]))[1] ≈ m.getValue(2,1,[0.3,0.3]) rtol=1e-6
        m.mesh.generate(2)
        @test counts() == [20,20]
        radii = [hypot(x...) for x in eachcol(reshape(m.mesh.getNodes()[2],3,:))]
        @test radii ≈ fill(2,43)
        gmsh.clear()
        patch("ParametricSurface",[],["u","v","u*u+v^2"],triangle,0.1)
        @test m.getValue(1,3,[0.5]) ≈ [0.2,0.4,0.2]
        m.mesh.generate(2)
        @test counts() == [14,10]
        # Splines keep their kind, in the parameters.
        gmsh.clear()
        surface = geo.addGeometry("PolarSphere",[0,0,0,1],[],5)
        p = [geo.addPointOnGeometry(surface,x,y) for (x,y) in
            ((0,0),(0.4,-0.1),(0.8,0.1),(1,0.5),(0.7,0.9),(0.2,0.8))]
        geo.addSpline(p[1:4]);geo.addBSpline(p[3:6]);geo.addBezier(p[2:5]);geo.addPolyline(p)
        geo.addSpline([p;p[1]]);geo.addBSpline([p;p[1]]);geo.addCircleArc(p[1],p[2],p[3])
        geo.synchronize()
        for (curve,x) in ((1,(-0.8901757075136961,0.04541712793437223,0.45334809389991193)),
                (2,(-0.7687484273966475,-0.6345529413174321,-0.07980238117109517)),
                (3,(-0.920272542252898,-0.3681090169011592,0.13264312892664368)),
                (4,(-0.9473684210526314,-0.31578947368421045,0.05263157894736852)),
                (5,(-8/9,-4/9,-1/9)),(6,(-0.8770764119601329,-0.47840531561461797,-0.043189368770764076)))
            @test m.getValue(1,curve,[0.5]) ≈ collect(x)
        end
        @test [m.getType(1,c) for c in 1:6] == ["Nurb","Nurb","Nurb","Line","Nurb","Nurb"]
        # What moves takes its geometry along; what stays behind is straight again.
        gmsh.clear()
        patch("Sphere",[0,0,0,1],[],((0,0),(1,0),(1,1),(0,1)),0.3)
        place = m.getValue(2,1,[0.5,0.4])
        copy = only(geo.copy([(2,1)]));geo.translate([copy],3,0,0);geo.dilate([copy],3,0,0,2,2,2)
        geo.synchronize()
        @test m.getValue(2,1,[0.5,0.4]) == place
        @test m.getValue(2,copy[2],[0.5,0.4]) ≈ [3,0,0]+2place
        m.mesh.generate(2)
        x = reshape(m.mesh.getNodes(2,copy[2])[2],3,:)
        @test [hypot(x[1,i]-3,x[2,i],x[3,i]) for i in axes(x,2)] ≈ fill(2,size(x,2))
        geo.translate([(0,1)],0,0,-1);geo.synchronize()
        @test (m.getType(2,1),m.getValue(1,1,[0.5])) == ("Plane",(m.getValue(0,1,[])+m.getValue(0,2,[]))/2)
        # A transfinite grid is laid out in the parameters.
        gmsh.clear()
        patch("PolarSphere",[0,0,0,1],[],((0,0),(1,0),(1,1),(0,1)),0.3)
        for c in 1:4;m.mesh.setTransfiniteCurve(c,5);end
        m.mesh.setTransfiniteSurface(1);m.mesh.generate(2)
        @test counts() == [12,9]
        # Tags, and what is refused.
        gmsh.clear()
        @test [geo.addGeometry("Sphere",[0,0,0,1]),geo.addGeometry("Sphere",[0,0,0,3],[],10),
               geo.addGeometry("PolarSphere",[0,0,0,3])] == [1,10,11]
        for (kind,numbers,strings,tag) in (("Sphere",[0,0,0,3],[],10),("Cube",[1],[],-1),("Sphere",[1,2],[],-1),
                ("ParametricSurface",[],["u"],-1),("ParametricSurface",[],["u","v","x"],-1))
            @test_throws ArgumentError geo.addGeometry(kind,numbers,strings,tag)
        end
        @test_throws ArgumentError geo.addPointOnGeometry(99,0,0)
        @test geo.addPointOnGeometry(1,0,0,7,0.1,5) == 5
        @test_throws ArgumentError geo.addPointOnGeometry(1,0,0,7,0.1,5)
        # The same numbers do not make two spheres one.
        geo.addGeometry("Sphere",[0,0,0,1],[],2)
        geo.addPointOnGeometry(2,1,0);geo.addLine(5,6);geo.synchronize()
        @test m.getValue(1,1,[0.5]) ≈ [(1+cos(1))/2,sin(1)/2,0]
        m.add("other");@test geo.addPointOnGeometry(2,0,0) == 1
        m.remove();@test_throws ArgumentError geo.addPointOnGeometry(2,0,0)
        # Scripts define them with their own statements, and calls go on with them.
        gmsh.clear()
        mktempdir() do directory
            path = joinpath(directory,"sphere.geo")
            body = "Point(3)={0.1,0.2,0,0.2};Point(4)={0.5,0.2,0,0.2};Point(5)={0.3,0.6,0,0.2};\n"*
                "Line(1)={3,4};Line(2)={4,5};Line(3)={5,3};Curve Loop(1)={1,2,3};Plane Surface(1)={1};\n"
            centers = "Point(1)={0,0,0};Point(2)={0,0,2};\n"
            for (head,x) in ((centers*"PolarSphere(1)={1,2};\n",[-8/21,-16/21,38/21]),
                    (centers*"Sphere(1)={1,2};\n",2*[cos(0.2)*cos(0.1),cos(0.2)*sin(0.1),sin(0.2)]),
                    ("Parametric Surface(1)=\"u\" \"v\" \"u*u+v*v\";\n",[0.1,0.2,0.05]))
                write(path,head*body*"Euclidian Coordinates;\nPoint(9)={0.1,0.2,0};\nCoordinates Surface 1;\nPoint(10)={0.1,0.2,0};\n")
                gmsh.open(path)
                @test m.getValue(0,3,[]) ≈ x && m.getValue(0,10,[]) ≈ x
                @test m.getValue(0,9,[]) == [0.1,0.2,0]
                @test m.getType(2,1) == "Parametric surface"
                @test geo.addPointOnGeometry(1,0.1,0.2) == 11
                geo.synchronize();@test m.getValue(0,11,[]) ≈ x
            end
        end
    finally
        gmsh.finalize()
    end
end

# Groups and names can be given before `synchronize`. Members, tags and results are
# Gmsh 4.15.2's.
@testset "groups and names of entities to come" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        m = gmsh.model
        groups() = [(d,t) => m.getEntitiesForPhysicalGroup(d,t) for (d,t) in m.getPhysicalGroups()]
        function square(x)
            p = [m.geo.addPoint(x+a,b,0) for (a,b) in ((0,0),(1,0),(1,1),(0,1))]
            m.geo.addPlaneSurface([m.geo.addCurveLoop([m.geo.addLine(p[i],p[mod1(i+1,4)]) for i in 1:4])])
        end
        square(0)
        @test (@test_logs (:warn,r"Unknown entity of dimension 2 and tag 2 in physical group 3") match_mode=:any m.addPhysicalGroup(2,[1,2],3,"plate")) == 3
        m.setEntityName(2,2,"second")
        m.geo.synchronize()
        @test groups() == [(2,3)=>[1]]
        square(2);m.geo.synchronize()
        @test groups() == [(2,3)=>[1,2]] && m.getPhysicalName(2,3) == "plate"
        @test (m.getEntityName(2,2),m.getEntityName(2,1)) == ("second","")
        @test_throws ArgumentError m.addPhysicalGroup(2,[2],3)
        @test m.addPhysicalGroup(2,[2]) == 4
        @test m.getPhysicalGroupsForEntity(2,2) == [3,4]
        # OpenCASCADE's synchronization leaves the groups alone.
        gmsh.clear();m.occ.addBox(0,0,0,1,1,1)
        m.addPhysicalGroup(3,[1],3,"body");m.setEntityName(3,1,"box");m.occ.synchronize()
        @test isempty(groups()) && m.getEntityName(3,1) == "box"
        m.occ.translate([(3,1)],1,0,0);m.occ.synchronize()
        @test m.getEntityName(3,1) == "box"
        m.geo.synchronize()
        @test groups() == [(3,3)=>[1]] && m.getPhysicalName(3,3) == "body"
        # Empty groups take a tag, unknown and repeated members are left out.
        gmsh.clear();m.occ.addBox(0,0,0,1,1,1);m.occ.synchronize()
        @test [m.addPhysicalGroup(2,members) for members in ([],[99],[1,1,2],[1,99,3])] == 1:4
        @test groups() == [(2,3)=>[1,2],(2,4)=>[1,3]]
        @test_throws ArgumentError m.addPhysicalGroup(2,[4],1)
        m.removePhysicalGroups([(2,1)])
        @test m.addPhysicalGroup(2,[4],1) == 1
        @test m.addPhysicalGroup(3,[1]) == 5
        gmsh.clear();square(0)
        @test m.geo.addPhysicalGroup(1,[1,99]) == 1
        @test m.geo.addPhysicalGroup(1,[]) == 2
        m.geo.synchronize()
        @test groups() == [(1,1)=>[1]]
    finally
        gmsh.finalize()
    end
end

# The functions of gmsh.model.mesh.field: types, tags, options and what they are before
# they are set. Values are Gmsh 4.15.2's.
@testset "field types, tags, options and defaults" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        F = gmsh.model.mesh.field
        @test_throws ArgumentError F.add("Foo")
        @test [F.add("Box"),F.add("Attractor",5),F.add("Ball"),F.add("Threshold",0)] == [1,5,2,0]
        @test F.list() == [0,1,2,5] && F.getType(5) == "Distance"
        F.remove(1);@test F.add("MathEval") == 1
        for (tag,option,value) in ((2,"VIn",1e22),(2,"Radius",0),(5,"Sampling",20),(0,"DistMin",1),
                (0,"LcMax",1),(0,"Sigmoid",0))
            @test F.getNumber(tag,option) == value
        end
        @test F.getString(1,"F") == "F2 + Sin(z)" && isempty(F.getNumbers(5,"PointsList"))
        for call in (()->F.getNumber(2,"Foo"),()->F.setNumber(2,"Foo",1),()->F.setNumbers(2,"PointsList",[1]),
                ()->F.setString(1,"G","x"),()->F.getNumber(9,"VIn"))
            @test_throws ArgumentError call()
        end
        # Several names for one variable, whole numbers and flags.
        F.setNumber(5,"Sampling",10.7);@test F.getNumber(5,"NumPointsPerCurve") == 10
        F.setNumber(5,"NNodesByEdge",50);F.setNumber(5,"Sampling",30)
        @test F.getNumber(5,"NNodesByEdge") == 30
        F.setNumbers(5,"NodesList",[4,2]);@test F.getNumbers(5,"PointsList") == [4,2]
        F.setNumber(0,"Sigmoid",5);@test F.getNumber(0,"Sigmoid") == 1
        # A value of another kind is reported and not stored.
        @test_logs (:warn,r"'F' is not a number") match_mode=:any F.setNumber(1,"F",3)
        @test F.getString(1,"F") == "F2 + Sin(z)"
        @test_logs (:warn,r"'VIn' is not a string") match_mode=:any F.setString(2,"VIn","3")
        @test F.getNumber(2,"VIn") == 1e22
        # The option that was set last counts for the mesh as well.
        mesh = gmsh.model.mesh
        gmsh.clear();gmsh.model.occ.addRectangle(0,0,0,1,1);gmsh.model.occ.synchronize()
        F.add("MathEval",1);F.setString(1,"F","5");F.add("Threshold",2)
        F.setNumber(2,"InField",1);F.setNumber(2,"DistMin",10);F.setNumber(2,"DistMax",20)
        F.setAsBackgroundMesh(2)
        for (option,value,nodes) in (("SizeMin",0.1,9),("LcMin",0.05,19),("SizeMin",0.1,9),("LcMin",0.05,19))
            F.setNumber(2,option,value);mesh.clear();mesh.generate(1)
            @test length(mesh.getNodes(1,1)[1]) == nodes
        end
        mktempdir() do directory
            path = joinpath(directory,"alias.geo")
            write(path,"SetFactory(\"OpenCASCADE\");Rectangle(1)={0,0,0,1,1};Field[1]=MathEval;Field[1].F=\"5\";\n"*
                "Field[2]=Threshold;Field[2].InField=1;Field[2].DistMin=10;Field[2].DistMax=20;Background Field=2;\n"*
                "Field[2].SizeMin=0.1;Field[2].LcMin=0.05;Field[2].SizeMin=0.1;\n")
            gmsh.open(path);mesh.generate(1);@test length(mesh.getNodes(1,1)[1]) == 9
        end
    finally
        gmsh.finalize()
    end
end

# Results are Gmsh 4.15.2's.
@testset "parser and ONELAB state" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        P = gmsh.parser;L = gmsh.onelab
        mktempdir() do directory
            script(name,text) = (path = joinpath(directory,name);write(path,text*"\n");path)
            gmsh.open(script("a.geo","q=7;s=\"t\";Point(1)={q,0,0};"))
            @test P.getNames() == ["q","s"] && P.getNumber("q") == [7]
            # The variables go with the models.
            gmsh.clear();@test isempty(P.getNames()) && isempty(P.getNumber("q"))
            @test_throws ArgumentError gmsh.merge(script("b.geo","Point(1)={q,0,0};"))
            # A file with an error raises, with its first error, and leaves nothing behind.
            for (text,message) in (("Point(3)={1,1,1};Point(3)={2,2,2};","GEO point with tag 3 already exists"),
                    ("x=1/0;","Division by zero"),("Point(3)={zz,0,0};","Unknown variable 'zz'"),("Error(\"mine\");","mine"))
                error = try P.parse(script("c.geo",text));"" catch e;sprint(showerror,e) end
                @test occursin(message,error) && occursin(message,gmsh.logger.getLastError())
                gmsh.model.geo.synchronize();@test isempty(gmsh.model.getEntities())
            end
            P.parse(script("d.geo","r=3;Point(3)={r,0,0};"))
            @test P.getNumber("r") == [3]
        end
        L.setNumber("A/x",[1,2]);L.setString("A/s",["a\"b\\c"])
        database = L.get()
        @test startswith(database,"{ \"onelab\":{") && occursin("\"parameters\":[",database)
        @test startswith(L.get("A/x"),"{") && occursin("\"values\": [1, 2]",L.get("A/x")) && L.get("nope") == ""
        L.clear();@test isempty(L.getNames())
        L.set(database)
        @test (L.getNames(),L.getNumber("A/x"),L.getString("A/s")) == (["A/x","A/s"],[1,2],["a\"b\\c"])
    finally
        gmsh.finalize()
    end
end

# Delaunay triangulations without a model. Tetrahedra are those of Gmsh 4.15.2 with
# Mesh.Algorithm3D = 10; its other results leave out thin cells at the hull.
@testset "gmsh.algorithm" begin
    A = gmsh.algorithm
    cells(list,n) = [Int.(list[i:i+n-1]) for i in 1:n:length(list)]
    points = [0.0,0, 3,0.1, 3.1,3, 0.05,3.2, 1,1, 2,1.1, 2.1,2, 1.05,2.2]   # a hull of area 9.23
    area(t) = let (a,b,c) = [points[2i-1:2i] for i in t];((b[1]-a[1])*(c[2]-a[2])-(c[1]-a[1])*(b[2]-a[2]))/2 end
    hole = [5,6,6,7,7,8,8,5];cut = [1,7]
    for edges in (Int[],hole,cut)
        triangles = cells(A.triangulate(points,edges),3)
        @test all(t->area(t) > 0,triangles) && sum(area,triangles) ≈ 9.23
        sides = Set(minmax(t[k],t[mod1(k+1,3)]) for t in triangles for k in 1:3)
        @test all(minmax(edges[i],edges[i+1]) in sides for i in 1:2:length(edges))
    end
    @test sort.(cells(A.triangulate([0.0,0,1,0,1,1,0,1.1]),3)) == [[1,2,3],[1,3,4]] ||
          sort(sort.(cells(A.triangulate([0.0,0,1,0,1,1,0,1.1]),3))) == [[1,2,4],[2,3,4]]
    @test isempty(A.triangulate([0,0,1,0,2,0])) && isempty(A.triangulate([]))
    @test maximum(A.triangulate([0,0,1,0,0,1,0,0])) == 3
    for (coordinates,edges) in (([0,0,1],[]),([0,0,1,0,0,1],[1]),([0,0,1,0,0,1],[1,4]),([0,0,1,0,0,NaN],[]))
        @test_throws ArgumentError A.triangulate(coordinates,edges)
    end
    # Schönhardt's prism needs a point inside.
    prism = Float64[]
    for (shift,z) in ((0,0),(pi/6,1)),k in 0:2
        append!(prism,(cos(2pi*k/3+shift),sin(2pi*k/3+shift),z))
    end
    walls = [1,3,2,4,5,6]
    for a in 1:3;b = a%3+1;append!(walls,(a,b,b+3,a,b+3,a+3));end
    volume(list,x) = sum(cells(list,4)) do t
        a,b,c,d = [x[3i-2:3i] for i in t];u,v,w = b-a,c-a,d-a
        (u[1]*(v[2]*w[3]-v[3]*w[2])-u[2]*(v[1]*w[3]-v[3]*w[1])+u[3]*(v[1]*w[2]-v[2]*w[1]))/6
    end
    hull = 1.6160254037844386
    tetrahedra,steiner = A.tetrahedralize(prism)
    @test isempty(steiner) && volume(tetrahedra,prism) ≈ hull
    tetrahedra,steiner = A.tetrahedralize(prism,walls)
    @test length(tetrahedra) == 44 && length(steiner) == 3 && volume(tetrahedra,[prism;steiner]) ≈ hull
    @test A.tetrahedralize([0,0,0,1,0,0,0,1,0,1,1,0]) == (UInt[],Float64[])
    @test_throws ArgumentError A.tetrahedralize(prism,[1,2,9])
end

# What `geo.synchronize`, a script and `removeConstraints` make of the attributes that
# `geo.mesh` declares and `mesh` sets. Element types are Gmsh 4.15.2's.
@testset "meshing attributes and synchronization" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        geo = gmsh.model.geo;mesh = gmsh.model.mesh
        function square()
            gmsh.clear()
            p = [geo.addPoint(x,y,0,0.3) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
            geo.addPlaneSurface([geo.addCurveLoop([geo.addLine(p[i],p[mod1(i+1,4)]) for i in 1:4])])
        end
        types() = (mesh.generate(2);result = Int.(mesh.getElementTypes(2));mesh.clear();result)
        # Set on the mesh, they last until the next synchronization.
        square();geo.synchronize();mesh.setRecombine(2,1);@test types() == [3]
        geo.synchronize();@test types() == [2]
        mesh.setTransfiniteSurface(1);mesh.setTransfiniteCurve(1,9);geo.synchronize()
        mesh.generate(2);@test length(mesh.getNodes(2)[1]) == 14
        # Declared, they come with it and come back.
        square();geo.mesh.setRecombine(2,1);geo.synchronize();@test types() == [3]
        mesh.removeConstraints();@test types() == [3]
        mesh.removeConstraints([(2,1)]);geo.synchronize();@test types() == [3]
        gmsh.model.setTag(2,1,7);mesh.removeConstraints();@test types() == [3]
        square();geo.synchronize();mesh.setRecombine(2,1);geo.mesh.setAlgorithm(2,1,8)
        @test types() == [3];geo.synchronize();@test types() == [2]
        # Copies take what is declared, with Geometry.CopyMeshingMethod.
        for (option,expected) in ((0,[2,3]),(1,[3]))
            square();gmsh.option.setNumber("Geometry.CopyMeshingMethod",option)
            geo.mesh.setRecombine(2,1);geo.translate(geo.copy([(2,1)]),3,0,0);geo.synchronize()
            @test types() == expected
        end
        # Every script synchronizes, and what it declares stays.
        mktempdir() do directory
            path = joinpath(directory,"a.geo");write(path,"a = 1;\n")
            square();geo.synchronize();mesh.setRecombine(2,1);gmsh.merge(path);@test types() == [2]
            write(path,"Recombine Surface{1};\n");gmsh.merge(path);@test types() == [3]
            geo.addPoint(5,5,5);geo.synchronize();@test types() == [3]
        end
    finally
        gmsh.finalize()
    end
end

# `clear` leaves an entity marked as meshed. A Volume with a hole in its boundary stays
# empty. Counts are Gmsh 4.15.2's.
@testset "generate after parts of the mesh are cleared" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        mesh = gmsh.model.mesh
        gmsh.model.occ.addBox(0,0,0,1,1,1);gmsh.model.occ.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMax",0.6)
        counts() = [length(mesh.getNodes(d)[1]) for d in 0:3]
        for algorithm in (1,4,10)
            gmsh.option.setNumber("Mesh.Algorithm3D",algorithm)
            mesh.clear();mesh.generate(2);full = counts();@test full == [8,60,204,0]
            mesh.clear([(2,1)])
            gmsh.logger.start();mesh.generate(3)
            @test any(contains("No elements in volume 1"),gmsh.logger.get());gmsh.logger.stop()
            @test counts() == [8,60,170,0]
            mesh.generate(2);@test counts() == full
            mesh.generate(3);@test counts()[1:3] == full[1:3] && counts()[4] > 0
        end
    finally
        gmsh.finalize()
    end
end

# An edit of one quadrangle of Surface 1, and the Volume meshed right after it. The numbers
# of tetrahedra and pyramids are Gmsh 4.15.2's.
@testset "generate(3) after an edit: $edit" for (edit, cells) in (:reversed => (1695, 268),
        :replaced => (1695, 268), :spare_node => (1695, 268), :removed => (0, 0))
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        mesh = gmsh.model.mesh
        gmsh.model.occ.addBox(0,0,0,1,1,1);gmsh.model.occ.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMax",0.3);gmsh.option.setNumber("Mesh.RecombineAll",1)
        mesh.generate(2)
        _,((tag,_),),((a,b,c,d),) = mesh.getElements(2,1)
        edit === :reversed && mesh.reverseElements([tag])
        edit === :spare_node && mesh.addNodes(2,1,[9001],[0,0.2,0.2],[0.2,0.2])
        edit in (:removed,:replaced) && mesh.removeElements(2,1,[tag])
        edit === :replaced && mesh.addElementsByType(1,3,[tag],[a,b,c,d])
        gmsh.logger.start();mesh.generate(3)
        @test any(contains("No elements in volume 1"),gmsh.logger.get()) == (edit === :removed)
        gmsh.logger.stop()
        counts = [length(mesh.getElementsByType(type)[1]) for type in (4,7)]
        if edit === :removed || Sys.iswindows() && Sys.ARCH === :x86_64
            @test counts == collect(cells)
        else
            @test counts[2] == cells[2] && counts[1] > 0
        end
    finally
        gmsh.finalize()
    end
end

# Queries by element type list the elements of one entity after the other, also those
# that were added last.
@testset "order of the elements of a type after a change" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        mesh = gmsh.model.mesh
        gmsh.model.occ.addBox(0,0,0,1,1,1);gmsh.model.occ.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMax",1);mesh.generate(2)
        _,(tags,),(nodes,) = mesh.getElements(2,1)
        mesh.removeElements(2,1,tags[1:1]);mesh.addElementsByType(1,2,tags[1:1],nodes[1:3])
        mesh.addNodes(2,1,[9001],[0,0.2,0.2],[0.2,0.2])
        all_tags,all_nodes = mesh.getElementsByType(2)
        @test all_tags[length(tags)] == tags[1] && all_tags == only(mesh.getElements(2)[2])
        corners = reshape(all_nodes,3,:)
        @test mesh.getElementEdgeNodes(2) == vec(corners[[1,2,2,3,3,1],:])
        @test mesh.getElementFaceNodes(2,3) == all_nodes
        node_tags,places,_ = mesh.getNodes()
        @test findfirst(==(9001),node_tags) == length(mesh.getNodes(0)[1]) + length(mesh.getNodes(1)[1]) + length(mesh.getNodes(2,1)[1])
        @test mesh.getNodes(2)[1] == node_tags[end-length(mesh.getNodes(2)[1])+1:end]
        place = Dict(zip(node_tags,eachcol(reshape(places,3,:))))
        centres = reduce(vcat,[sum(place[n] for n in column) ./ 3 for column in eachcol(corners)])
        @test mesh.getBarycenters(2,-1,false,true) ≈ centres && mesh.getJacobians(2,[1/3,1/3,0])[3] ≈ centres
        by_type = mesh.getNodesByElementType(2)
        @test by_type[1] == all_nodes && reshape(by_type[2],3,:) == reduce(hcat,[place[n] for n in all_nodes])
        # An empty task does not query unknown tags belonging to other tasks.
        @test mesh.getElementQualities([all_tags[1],maximum(all_tags)+10000],"gamma",0,3) == [0.0,0.0]
        # Compute the last task's starting position without overflowing Int.
        many = typemax(Int)
        tail = mesh.getElementsByType(2,-1,many-1,many)[1]
        @test tail[end] == all_tags[end] && count(!iszero,tail) == 1
        @test_throws ArgumentError mesh.getElementsByType(2,-1,-1,length(all_tags)+1)
        # Tasks take parts of the same arrays, which keep their length: zeros stand for the
        # rest. The sum over the tasks is the whole, also with more tasks than elements.
        for (n, part, whole) in ((3,1:length(all_tags)÷3,all_tags),(2length(all_tags),1:0,all_tags))
            first_task = mesh.getElementsByType(2,-1,0,n)[1]
            @test length(first_task) == length(whole) && first_task[part] == whole[part] && count(!iszero,first_task) == length(part)
            for f in ((t...) -> mesh.getElementsByType(2,-1,t...)[2], (t...) -> mesh.getJacobians(2,[1/3,1/3,0],-1,t...)[1],
                    (t...) -> mesh.getBarycenters(2,-1,false,true,t...), (t...) -> mesh.getElementEdgeNodes(2,-1,false,t...),
                    (t...) -> mesh.getElementFaceNodes(2,3,-1,false,t...), (t...) -> mesh.getElementQualities(all_tags,"gamma",t...),
                    (t...) -> mesh.getBasisFunctionsOrientation(2,"HcurlLegendre1",-1,t...))
                @test sum(f(task,n) for task in 0:n-1) ≈ f(0,1)
            end
        end
    finally
        gmsh.finalize()
    end
end

# Each Surface has elements of its own, also on the same three nodes of the boundary.
@testset "two Surfaces with one boundary, recombined $quads" for (quads, elements, nodes) in ((false,14,16),(true,6,14))
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0);gmsh.option.setNumber("Mesh.RecombineAll", Int(quads))
        geo = gmsh.model.geo;mesh = gmsh.model.mesh
        p = [geo.addPoint(x,y,0,0.5) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
        geo.addCurveLoop([geo.addLine(p[i],p[mod1(i+1,4)]) for i in 1:4],1)
        geo.addPlaneSurface([1],1);geo.addPlaneSurface([1],2);geo.synchronize()
        mesh.generate(2)
        @test [sum(length,mesh.getElements(2,s)[2]) for s in 1:2] == [elements,elements]
        @test length(mesh.getNodes()[1]) == nodes
    finally
        gmsh.finalize()
    end
end

# Unknown views and types of data are refused, as in Gmsh.
@testset "views that do not exist and unknown types of data" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.occ.addPoint(0,0,0);gmsh.model.occ.synchronize();gmsh.model.mesh.generate(0)
        v = gmsh.view.add("v")
        @test gmsh.view.getIndex(v) == 0
        @test_throws ArgumentError gmsh.view.getIndex(99)
        for type in ("FooData","nodedata","")
            @test_throws ArgumentError gmsh.view.addModelData(v,0,"",type,[1],[[1.0]])
        end
        gmsh.view.addModelData(v,0,"","NodeData",[1],[[1.0]])
        @test gmsh.view.getModelData(v,0)[1:3] == ("NodeData",[1],[[1.0]])
    finally
        gmsh.finalize()
    end
end

# Gmsh lists what it made, also when that is one solid.
@testset "occ.addThickSolid returns (dimension, tag) pairs" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.occ.addBox(0,0,0,1,1,1)
        @test gmsh.model.occ.addThickSolid(1,[1],-0.1) == [(3,2)]
        @test gmsh.model.occ.getMass(3,2) ≈ 1-0.9*0.8^2
    finally
        gmsh.finalize()
    end
end

# Elements that repeat have one centroid, which no octree can part. Gmsh 4.15.2
# finds tetrahedra 1 and n+1 for up to 100 of them and never ends for more.
@testset "search among $n equal tetrahedra" for n in (60, 100, 101, 350)
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.addDiscreteEntity(3, 1);mesh = gmsh.model.mesh
        mesh.addNodes(3, 1, 1:5, [0.,0,0, 1,0,0, 0,1,0, 0,0,1, 1,1,1])
        mesh.addElementsByType(1, 4, 1:n+1, [repeat([1,2,3,4], n);[2,3,4,5]])
        @test mesh.getElementByCoordinates(.1,.1,.1)[1] in 1:n
        @test mesh.getElementByCoordinates(.6,.6,.6)[1] == n+1
        @test sort(mesh.getElementsByCoordinates(.1,.1,.1)) == 1:n
    finally
        gmsh.finalize()
    end
end

# Curves of a compound are not joined yet, which a mesh must not hide.
@testset "a compound of curves is reported" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        geo = gmsh.model.geo;mesh = gmsh.model.mesh
        p = [geo.addPoint(x,0,0,0.3) for x in 0:2];geo.addLine(p[1],p[2]);geo.addLine(p[2],p[3]);geo.synchronize()
        warned() = (gmsh.logger.start();mesh.generate(1);l = gmsh.logger.get();gmsh.logger.stop();any(contains("compound"),l))
        mesh.setCompound(1,[1]);@test !warned()
        mesh.setCompound(1,[1,2]);@test warned()
    finally
        gmsh.finalize()
    end
end

# The view that a plugin made, or else changed: values of Gmsh 4.15.2.
@testset "plugin.run returns the tag of its view" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        V = gmsh.view;P = gmsh.plugin
        v = V.add("v");V.addListData(v,"ST",1,[0,1,0, 0,0,1, 0,0,0, 1,2,3])
        run(name;options...) = (foreach(((k,x),)->P.setNumber(name,String(k),x),pairs(options));P.run(name))
        P.setString("MathEval","Expression0","v0*2")
        made = run("MathEval";View=0)
        @test V.getTags() == [v,made] && V.getListData(made)[3] == [[0,1,0, 0,0,1, 0,0,0, 2,4,6]]
        @test run("Transform";View=0,A11=2) == v
        @test run("Isosurface";View=0,Value=99) == maximum(V.getTags())
        @test run("MinMax";View=0) == 0 && length(V.getTags()) == 5
        gmsh.model.occ.addRectangle(0,0,0,1,1);gmsh.model.occ.synchronize();gmsh.model.mesh.generate(2)
        @test run("AnalyseMeshQuality") == 0
    finally
        gmsh.finalize()
    end
end

@testset "Gmsh OCC positional arguments and retained solids" begin
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        occ = gmsh.model.occ
        for (op, mass) in ((:fillet,0.9865873852123405),(:chamfer,0.995))
            gmsh.clear()
            box = occ.addBox(0,0,0,1,1,1)
            before = occ.getEntities()
            @test_throws ArgumentError occ.fillet([box],[999],[0.25],false)
            @test_throws ArgumentError occ.chamfer([box],[1],[1],[2.],false)
            @test occ.getEntities() == before
            edited = op == :fillet ? occ.fillet([box],[1],[0.25],false) :
                                     occ.chamfer([box],[1],[1],[0.1],false)
            @test edited == [(3,2)]
            @test sort(occ.getEntities(3)) == [(3,1),(3,2)]
            @test occ.getMass(3,box) ≈ 1.0
            @test occ.getMass(3,2) ≈ mass
            occ.synchronize()
            @test gmsh.model.getEntities(3) == [(3,1),(3,2)]
            group = gmsh.model.addPhysicalGroup(3, [box], 10, "untouched")
            @test gmsh.model.getEntitiesForPhysicalGroup(3,group) == [box]
        end
        gmsh.clear()
        base = occ.addBox(0,0,0,1,1,1)
        boss = occ.addBox(.3,.3,1,.4,.4,.4)
        fused,_ = occ.fuse([(3,base)], [(3,boss)])
        volume = only(t for (d,t) in fused if d == 3)
        faces = [t for (_,t) in occ.getEntities(2) if occ.getCenterOfMass(2,t)[3] > 1.0001]
        @test occ.defeature([volume],faces,false) == [(3,2)]
        @test occ.getMass(3,volume) ≈ 1.064
        @test occ.getMass(3,2) ≈ 1.0

        gmsh.clear()
        @test_throws ArgumentError occ.addPoint(0,0,0,.5,1;tag=2)
        @test isempty(occ.getEntities())
        points = [occ.addPoint(x,y,0) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
        edges = [occ.addLine(points[i],points[mod1(i+1,4)]) for i in 1:4]
        wire = occ.addWire(edges)
        @test occ.addSurfaceFilling(wire,10) == 10
        @test occ.addBSplineFilling(wire,11,"Stretch") == 11
        @test_throws ArgumentError occ.addBSplineFilling(wire,14,"Coons")
        @test occ.addTrimmedSurface(10,[wire],true,12) == 12
        @test occ.getMass(2,12) ≈ 1.
        @test_throws ArgumentError occ.addSurfaceFilling(wire,13,[999])
        @test occ.addTrimmedSurface(10,[wire],false,16) == 16
        @test occ.getMass(2,16) ≈ 1.
        @test_throws ArgumentError occ.addTrimmedSurface(10,[wire,wire],false,17)
        grid = points[[1,2,4,3]]
        @test occ.addBSplineSurface(grid,2,13,1,1,[],[],[],[],[],[],false) == 13
        @test occ.addBSplineSurface(grid,2;tag=14,degreeU=1,degreeV=1) == 14
        @test occ.addBezierSurface(grid,2,15,Int[],false) == 15
        # Parametric trims allocate their own lifted boundary edges.
        @test occ.addSpline(points,40,[]) == 40

        for operation in (:fillet2D,:chamfer2D)
            gmsh.clear()
            a,b,c = (occ.addPoint(x,y,0) for (x,y) in ((0,0),(1,0),(1,1)))
            first_edge = occ.addLine(a,b)
            second_edge = occ.addLine(b,c)
            tag = operation == :fillet2D ? occ.fillet2D(first_edge,second_edge,0.2,41,-1,false) :
                                          occ.chamfer2_d(first_edge,second_edge,0.1,0.2,41)
            @test tag == 41
            @test (1,tag) in occ.getEntities(1)
        end
        gmsh.clear()
        profile = occ.addDisk(0,0,0,0.5,0.5)
        line = occ.addLine(occ.addPoint(0,0,0),occ.addPoint(0,0,1))
        pipe = occ.addPipe([(2,profile)],occ.addWire([line]),"")
        @test occ.getMass(3,only(t for (d,t) in pipe if d == 3)) ≈ pi/4
    finally
        gmsh.finalize()
    end
end

@testset "lists of entities and numbers of other types" begin
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
    m = gmsh.model; m.occ.addBox(0, 0, 0, 1, 1, 1); m.occ.synchronize()
    curves = m.getBoundary([(2, 1), (2, 2)])
    for list in ([[2, 1], [2, 2]], [2, 1, 2, 2], [2 => 1, 2 => 2], [2.0, 1.0, 2.0, 2.0], ((2, 1), (2, 2)))
        @test m.getBoundary(list) == curves
    end
    @test m.getBoundary((2, 1)) == m.getBoundary([(2, 1)])
    @test_throws ArgumentError m.getBoundary([2, 1, 2])
    m.mesh.setTransfiniteCurve(1, ceil(1 / 0.3)); m.mesh.setSize([[0, 1], [0, 2]], 0.5); m.mesh.generate(1)
    @test length(m.mesh.getNodes(1, 1)[1]) == 2
    @test_throws ArgumentError m.mesh.setTransfiniteCurve(1, 3.5)
    gmsh.option.setNumber("Mesh.RecombineAll", true); @test gmsh.option.getNumber("Mesh.RecombineAll") == 1
    gmsh.option.setNumber("Mesh.RecombineAll", false)
    gmsh.clear()
    m.addDiscreteEntity(2, 1); m.mesh.addNodes(2, 1, 1:4, [0., 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0])
    m.mesh.addElementsByType(1, 3, Int[], UInt64(1):UInt64(4))
    m.mesh.addElementsByType(1, 2, UInt64(5):UInt64(6), [1, 2, 3, 1, 3, 4])
    @test m.mesh.getElementQualities(UInt64(5):UInt64(6)) == m.mesh.getElementQualities([5, 6])
    @test m.mesh.getElements(2, 1)[3] == [[1, 2, 3, 1, 3, 4], [1, 2, 3, 4]]
    gmsh.finalize()
end

# Gmsh's Julia interface takes a flag as a C integer. Its tutorial t13 passes the
# state of a check box, which `gmsh.onelab.getNumber` returns as 0.0 or 1.0.
@testset "flags given as numbers: $yes and $no" for (yes, no) in ((true, false), (1, 0), (1.0, 0.0), (2, 0))
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); m = gmsh.model; occ = m.occ
    occ.addBox(0, 0, 0, 1, 1, 1); occ.addBox(0.5, 0, 0, 1, 1, 1)
    @test occ.cut([(3, 1)], [(3, 2)], -1, no, yes)[1] == [(3, 2)]   # the tag of the removed tool
    occ.synchronize(); @test m.getEntities(3) == [(3, 1), (3, 2)]
    @test length(m.getBoundary([(3, 1)], yes, no, yes)) == 8        # recursive: the Points
    @test all(>(0) ∘ last, m.getBoundary([(3, 1)], yes, no)) && any(<(0) ∘ last, m.getBoundary([(2, 1)], yes, yes))
    occ.remove([(3, 1)], yes); occ.synchronize(); @test length(m.getEntities(2)) == 6
    m.removeEntities([(3, 2)], yes); @test isempty(m.getEntities())
    m.add("strip"); g = m.geo; g.addPoint(0, 0, 0, 0.5); g.addPoint(1, 0, 0, 0.5); g.addLine(1, 2)
    g.extrude([(1, 1)], 0, 1, 0, [2], [1.0], yes); g.synchronize(); m.mesh.generate(2)
    @test m.mesh.getElementTypes(2) == [3]                          # quadrangles
    @test length(m.mesh.getNodes(2, -1, yes, no)[1]) > length(m.mesh.getNodes(2, -1, no, no)[1])
    @test length(m.mesh.getKeys(3, "Lagrange", -1, yes)[3]) == 3length(m.mesh.getKeys(3, "Lagrange", -1, no)[2]) > 0
    @test isempty(m.mesh.getKeysForElement(1, "Lagrange", no)[3])
    @test m.mesh.getElementEdgeNodes(3, -1, yes) == m.mesh.getElementEdgeNodes(3) && !isempty(m.mesh.getElementFaceNodes(3, 4, -1, yes))
    m.mesh.classifySurfaces(0.7, yes, no, 3.1); @test !isempty(m.getEntities(2))
    occ.addBox(0, 0, 0, 1, 1, 1); @test occ.healShapes(Tuple{Int,Int}[], 1e-8, yes, no, no, no, yes) isa Vector
    for flag in ("yes", 0.5, nothing)
        @test_throws "must be true or false" m.getBoundary([(2, 1)], flag)
        @test_throws "must be true or false" occ.remove([(3, 2)], flag)
    end
    gmsh.finalize()
end

# Gmsh's tutorial t6 sets a constraint on Curve 14, which does not exist.
@testset "mesh constraints on entities that the built-in kernel does not have" begin
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); g = gmsh.model.geo; gmsh.logger.start()
    g.addPoint(0, 0, 0, 1); g.addPoint(1, 0, 0, 1); g.addLine(1, 2)
    calls = (() -> g.mesh.setTransfiniteCurve(14, 10), () -> g.mesh.setTransfiniteSurface(9), () -> g.mesh.setTransfiniteVolume(9),
        () -> g.mesh.setRecombine(2, 9), () -> g.mesh.setSmoothing(2, 9, 3), () -> g.mesh.setReverse(1, 14),
        () -> g.mesh.setAlgorithm(2, 9, 5), () -> g.mesh.setSize([(0, 99)], 0.1))
    @test all(call -> call() === nothing, calls)
    @test count(contains("The built-in kernel has no"), gmsh.logger.get()) == length(calls)
    g.synchronize(); @test_throws "unknown entity" gmsh.model.mesh.setTransfiniteCurve(14, 10)      # an error in Gmsh too
    gmsh.finalize()
end

# Two flat tetrahedra beside the small rounding are folded by their curved nodes in Gmsh
# 4.15.2 (smallest scaled Jacobian -1.22). Here they give way to better ones before.
@testset "second order on a coarse mesh of a small rounding" begin
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); occ = gmsh.model.occ; gmsh.logger.start()
    occ.fillet([occ.addBox(0, 0, 0, 1, 1, 1)], [1], [0.05]); occ.synchronize(); gmsh.option.setNumber("Mesh.MeshSizeMax", 0.5)
    gmsh.model.mesh.generate(3); gmsh.model.mesh.setOrder(2)
    types, tags, _ = gmsh.model.mesh.getElements(3); @test types == [11]
    @test minimum(gmsh.model.mesh.getElementQualities(tags[1], "minSJ")) > 0.01
    @test !any(contains("folded"), gmsh.logger.get())
    gmsh.finalize()
end

# Gmsh's examples tube_boundary_layer.py and remesh_cavity.py do this.
@testset "layers counted in floats, and a geometry for Volumes" begin
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); m = gmsh.model
    m.occ.addRectangle(0, 0, 0, 1, 1); m.occ.synchronize(); gmsh.option.setNumber("Mesh.MeshSizeMax", 0.5)
    @test !isempty(m.geo.extrudeBoundaryLayer([(2, 1)], range(1, 1, 3), [0.1, 0.2, 0.3], true))
    @test_throws "positive integers" m.geo.extrudeBoundaryLayer([(2, 1)], [1.5], [0.1], true)
    m.add("cell"); m.addDiscreteEntity(3, 1); m.mesh.addNodes(3, 1, 1:4, [0.0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1])
    m.mesh.addElementsByType(1, 4, [1], 1:4); @test m.mesh.createGeometry([(3, 1)]) === nothing
    @test_throws "no discrete Volume" m.mesh.createGeometry([(3, 9)])
    @test_throws "only Points" m.geo.mesh.setSize([(2, 1)], 0.5)
    gmsh.logger.start(); view = gmsh.view.add("v"); gmsh.view.addListData(view, "SP", 1, [0.0, 0, 0, 1])
    @test gmsh.view.getListData(view, true) == gmsh.view.getListData(view)
    @test count(contains("not refined adaptively"), gmsh.logger.get()) == 1; gmsh.logger.stop()
    gmsh.finalize()
end

@testset "a Boolean with more Volumes than its tag can take" begin
    for abort in (0, 2)
        gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); occ = gmsh.model.occ
        gmsh.option.setNumber("General.AbortOnError", abort); gmsh.logger.start()
        occ.addBox(0, 0, 0, 1, 1, 1); occ.addBox(5, 0, 0, 1, 1, 1)
        fuse() = occ.fuse([(3, 1)], [(3, 2)], 7)
        abort == 2 ? @test_throws("Cannot bind multiple volumes to single tag 7", fuse()) : @test(fuse()[1] == [(3, 7)])
        @test "Error: Cannot bind multiple volumes to single tag 7" in gmsh.logger.get()
        occ.synchronize(); gmsh.logger.stop(); @test gmsh.model.getEntities(3) == [(3, 7)]
        gmsh.finalize()
    end
end

@testset "a script sees the views of a mesh file that it merges" begin
    dir = mktempdir(); file(name) = replace(joinpath(dir, name), '\\' => '/')
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add("m")
    gmsh.model.occ.addRectangle(0, 0, 0, 1, 1); gmsh.model.occ.synchronize(); gmsh.model.mesh.generate(2)
    nodes, x, _ = gmsh.model.mesh.getNodes(); view = gmsh.view.add("temperature")
    for step in 0:2
        gmsh.view.addHomogeneousModelData(view, step, "m", "NodeData", nodes, x[1:3:end] .+ step)
    end
    gmsh.view.write(view, file("views.msh"))
    write(file("script.geo"), """
        Merge "views.msh"; Printf(View[0].Name);
        Printf("steps %g min %g max %g", View[0].NbTimeStep, View[0].Min, View[0].Max);
        Plugin(MathEval).Expression0 = "2*v0"; Plugin(MathEval).View = 0; Plugin(MathEval).Run;
        View[0].Name = "renamed"; Printf("views %g max %g", PostProcessing.NbViews, View[1].Max);
        """)
    gmsh.clear(); gmsh.logger.start(); gmsh.open(file("script.geo"))
    log = gmsh.logger.get(); gmsh.logger.stop()
    @test all(line -> "Direct: " * line in log, ("temperature", "steps 3 min 0 max 3", "views 2 max 6"))
    views = gmsh.view.getTags()
    @test [gmsh.view.option.getString(v, "Name") for v in views] == ["renamed", "renamed_MathEval"] ||
          gmsh.view.option.getString(first(views), "Name") == "renamed"
    @test sort(gmsh.view.getModelData(first(views), 2)[2]) == sort(nodes)
    gmsh.finalize()
end

end
