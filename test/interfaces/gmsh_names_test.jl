module GmshNamesTest
using Test
using Tessella: API, gmsh

# Public SDK fixtures from Gmsh 4.15.2. The tests only use Tessella.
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
        @test API.view.get_list_data(t) == (["SL","SP"], [line, point])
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

end
