# The session around a mesh: tasks, models, options, and what stays of the mesh
# when the CAD changes.
module MeshLifecycleTests
using Test, Tessella
include("api_mesh_common.jl")
const occ = A.model.occ

message(call) = try call(); "" catch e; e isa TaskFailedException && (e = e.task.result); sprint(showerror, e) end
foreign(call) = occursin("ArgumentError", message(call)) && occursin("another task", message(call))

# There is one session. A task whose session another task replaced gets an error
# instead of the other one's model; tasks without a session use the open one.
@testset "sessions of several tasks" begin
    try
        A.initialize(); A.option("General.Terminal", 0)
        other = fetch(Threads.@spawn begin
            A.initialize(); A.option("General.Terminal", 0)
            A.model.add("other")
            occ.add_box(0, 0, 0, 2, 2, 2); occ.synchronize()
            A.model.get_bounding_box(3, 1)
        end)
        @test other[4] == 2
        @test all(foreign, (occ.synchronize, A.finalize, () -> A.model.add("stale"), A.model.list, () -> A.view.add("v")))
        @test fetch(Threads.@spawn (A.model.list(), A.model.get_current(), A.model.get_entities(3), A.view.get_tags())) == (["", "other"], "other", [(3, 1)], [])
        A.initialize()
        @test A.model.get_entities(3) == []
        A.finalize()
        # Gmsh's initialize keeps the open session. It joins it, also in a task that
        # had begun an earlier one.
        A.initialize(); wait(Threads.@spawn A.initialize())
        @test foreign(A.model.list)
        Tessella.gmsh.initialize()
        @test A.model.list() == [""]
        A.finalize()
        # Yields mix the tasks even on one thread: each gets its own box or the error.
        function own_box(k)
            A.initialize()
            try
                A.option("General.Terminal", 0); occ.add_box(0, 0, 0, k, 1, 1)
                yield(); occ.synchronize(); yield()
                A.model.get_bounding_box(3, 1)[4]
            finally
                A.finalize()
            end
        end
        for (k, task) in enumerate([Threads.@spawn own_box(k) for k in 1:4])
            text = message(() -> fetch(task))
            @test text == "" ? fetch(task) == k : occursin("another task", text)
        end
    finally
        A.initialize(); A.finalize()
    end
end

@testset "finalize does not end a session opened while it waits" begin
    ready, start, entering = Base.Event(), Base.Event(), Base.Event()
    old = @async begin
        A.initialize(); notify(ready); wait(start); notify(entering)
        A.finalize()
    end
    wait(ready)
    try
        # The old owner waits for the client registry; meanwhile a new session
        # starts an engine without any external process.
        engine, watchdog = lock(A._ONELAB_RUN_LOCK) do
            notify(start); wait(entering); yield()
            @test !istaskdone(old)
            A.initialize(); A.model.add("replacement")
            A._onelab_engine_start(A._ONELAB_SESSION_STORE; command_hook=nothing, log_hook=nothing, epoch=A._ONELAB_SESSION_EPOCH[])
        end
        try
            @test foreign(() -> fetch(old)) && !engine.cancelled[] && A.model.get_current() == "replacement"
        finally
            A._onelab_engine_finish!(engine, watchdog)
        end
    finally
        A.initialize(); A.finalize()
    end
end

@testset "parametric geometries end with the session" begin
    A.initialize()
    tag = A.model.geo.add_geometry("Sphere", [0, 0, 0, 1])
    A.finalize()
    try
        # model.add can start a model without a preceding initialize.
        A.model.add("fresh")
        @test_throws ArgumentError A.model.geo.add_point_on_geometry(tag, 0, 0)
        @test A.model.geo.add_geometry("Sphere", [0, 0, 0, 1]) == 1
    finally
        A.finalize()
    end
end

@testset "models of one name, and the model after a removal" begin
    session() do                                                    # Gmsh 4.15.2
        for (name, points) in (("A", 1), ("B", 2), ("C", 3), ("A", 4))
            A.model.add(name)
            foreach(i -> A.model.add_point(i, 0, 0), 1:points)
        end
        now() = (A.model.list(), A.model.get_current(), length(A.model.get_entities(0)))
        A.model.set_current("A")
        @test now() == (["", "A", "B", "C", "A"], "A", 4)           # the last one of the name
        A.model.set_current("B")
        for expected in ((["", "A", "C", "A"], "C", 3), (["", "A", "A"], "A", 4), (["", "A"], "A", 1))
            A.model.remove()
            @test now() == expected
        end
    end
end

@testset "integer options, also from a GEO file" begin
    session() do
        for name in ("Geometry.MatchGeomAndMesh", "Mesh.PartitionTopologyFile", "Mesh.MaxIterDelaunay3D")
            @test [A.option(name); [A.option(name, x) for x in (1, 0, 3.7, -1)]] == [0, 1, 0, 3, -1]     # (int)value in Gmsh
            Tessella.gmsh.option.setNumber(name, 0)
            @test Tessella.gmsh.option.getNumber(name) == 0
        end
        limit = "Mesh.MaxIterDelaunay3D"
        A.option(limit, 17)
        open_source("Point(1)={0,0,0};")
        @test A.option(limit) == 17
        open_source("$limit=42; Point(1)={0,0,0};")
        @test A.option(limit) == 42 && A.CURRENT[].meshing.native_max_iter_delaunay3d == 42
    end
end

@testset "GEO entities do not replace OCC ones, meshed: $meshed" for meshed in (false, true)
    session() do
        occ.add_rectangle(0, 0, 0, 1, 1); occ.synchronize()
        meshed && G.generate(2)
        before, geo = state(), A.model.geo
        @test (geo.add_point(5, 5, 0), geo.add_point(7, 7, 0), geo.add_line(1, 2)) == (1, 2, 1)
        geo.synchronize()
        @test A.model.get_value(0, 1, Float64[]) == [0, 0, 0] && A.model.get_value(1, 1, [0.5]) ≈ [0.5, 0, 0]
        @test state() == before
    end
end

@testset "the shell of a removed OCC box, synchronized between: $sync" for sync in (false, true)
    session() do
        occ.add_box(0, 0, 0, 1, 1, 1)
        sync && occ.synchronize()
        occ.remove([(2, 1)], true)
        @test (2, 1) in occ.get_entities(2)                         # the box still uses it
        occ.remove([(3, 1)])
        sync && occ.synchronize()
        occ.remove([(2, 1)], true); occ.synchronize()
        @test A.model.get_entities(2) == [(2, t) for t in 2:6]
        occ.add_volume([1]); occ.synchronize()                      # the shell has kept its face
        @test Set(A.model.get_entities(2)) == Set((2, t) for t in 2:7) && occ.get_mass(3, 1) ≈ 1
        occ.remove([(3, 1)], true)
        foreach(_ -> occ.remove([(3, occ.add_box(0, 0, 0, 1, 1, 1))], true), 1:10)
        @test A._with_model(m -> isempty(m.occ_kernel.shapes) && isempty(m.occ_kernel.explorer))
    end
end

@testset "synchronize drops the mesh of moved and removed OCC entities" begin
    closure(d, t) = (n = G.get_nodes(d, t, true); Dict(zip(n[1], Iterators.partition(n[2], 3))))
    session(("Mesh.MeshSizeMax", 0.6)) do
        foreach(x -> occ.add_box(x, 0, 0, 1, 1, 1), (0, 2)); occ.synchronize()
        G.generate(3)
        second() = (closure(3, 2), G.get_elements(3, 2))
        before = second()
        occ.add_point(9, 9, 9); occ.synchronize()
        @test second() == before && !isempty(closure(3, 1))
        occ.translate([(3, 1)], 0, 0, 5)
        @test !isempty(closure(3, 1))                               # until synchronize
        occ.synchronize()
        @test isempty(closure(3, 1)) && second() == before == (closure(-1, -1), G.get_elements(3))
        occ.rotate([(3, 2)], 0, 0, 0, 0, 0, 1, 0.3); occ.synchronize()
        @test isempty(nodes())
        G.generate(3)
        surfaces = G.get_elements(2)
        occ.remove([(3, 1), (3, 2)]); occ.synchronize()
        @test isempty(types(3)) && G.get_elements(2) == surfaces
    end
    session(("Mesh.MeshSizeMax", 0.6)) do
        occ.add_rectangle(0, 0, 0, 1, 1); occ.synchronize(); G.generate(2)
        count = types()
        occ.translate([(2, 1)], 1, 0, 0); occ.synchronize()
        @test isempty(nodes())
        G.generate(2)
        @test types() == count && minimum(G.get_nodes()[2][1:3:end]) == 1
    end
end
end
