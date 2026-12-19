module APIMeshLifecycleTest
using Test
using Tessella
using Tessella.MeshTypes: validate, nnodes, ntets

mesh_crc(mesh)=mesh isa Tessella.MeshTypes.Mesh ? Tessella.MeshTypes.mesh_crc(mesh) : mixed_crc(mesh)

const _MESH_LIFECYCLE_API=Tessella.API

@testset "atomic cached-mesh refinement and clearing through API" begin
    _MESH_LIFECYCLE_API.finalize()
    @test_throws ArgumentError _MESH_LIFECYCLE_API.mesh.refine()
    @test_throws ArgumentError _MESH_LIFECYCLE_API.mesh.clear()

    try
        _MESH_LIFECYCLE_API.initialize()
        @test _MESH_LIFECYCLE_API.mesh.clear()===nothing
        @test _MESH_LIFECYCLE_API.mesh.clear([])===nothing
        @test_throws ArgumentError _MESH_LIFECYCLE_API.mesh.refine()

        @test _MESH_LIFECYCLE_API.model.add_box(
            0,0,0,1,1,1;tag=1)==1
        generated=_MESH_LIFECYCLE_API.mesh.generate(3)
        generated_crc=mesh_crc(generated)
        counts()=Dict(Int(t)=>length(e) for (t,e) in
            zip(_MESH_LIFECYCLE_API.mesh.get_elements()...))
        base=counts()
        nodes=length(_MESH_LIFECYCLE_API.mesh.get_nodes()[1])
        edges=Set{Tuple{Int,Int}}()
        for (type,_,cells) in zip(_MESH_LIFECYCLE_API.mesh.get_elements()...)
            type==4 || continue
            for k in 0:4:length(cells)-4,(a,b) in ((1,2),(1,3),(1,4),(2,3),(2,4),(3,4))
                push!(edges,minmax(Int(cells[k+a]),Int(cells[k+b])))
            end
        end

        # Gmsh 4.15.2 refine(): every edge gets a midpoint and each cell splits
        # into 2, 4 or 8 (339 nodes / 1733 edges / 1125 tetrahedra become
        # 2072 nodes / 9000 tetrahedra there).
        refined=_MESH_LIFECYCLE_API.mesh.refine()
        refined_crc=mesh_crc(refined)
        @test validate(refined).ok
        after=counts()
        @test length(_MESH_LIFECYCLE_API.mesh.get_nodes()[1])==nodes+length(edges)
        @test after[4]==8base[4] && after[2]==4base[2] && after[1]==2base[1]

        stored=_MESH_LIFECYCLE_API.LAST_MESH[]
        @test stored!==nothing && stored!==refined
        @test !Base.mightalias(refined.coords,stored.coords)
        refined.coords[1,1]+=17.0
        @test mesh_crc(_MESH_LIFECYCLE_API.mesh.get())==refined_crc

        # Resource limits fail before anything changes.
        total=nodes+length(edges)
        @test_throws ArgumentError _MESH_LIFECYCLE_API.mesh.refine(max_nodes=total)
        @test mesh_crc(_MESH_LIFECYCLE_API.mesh.get())==refined_crc
        @test_throws ArgumentError _MESH_LIFECYCLE_API.mesh.refine(max_cells=8after[4])
        @test mesh_crc(_MESH_LIFECYCLE_API.mesh.get())==refined_crc
        @test_throws ArgumentError _MESH_LIFECYCLE_API.mesh.refine(max_nodes=true)
        @test mesh_crc(_MESH_LIFECYCLE_API.mesh.get())==refined_crc

        # Clearing the Volume keeps the refined boundary mesh; generate(3)
        # fills the Volume again from it, as in Gmsh (1082 nodes and 2160
        # triangles kept, then 1800 nodes / 7573 tetrahedra there).
        @test _MESH_LIFECYCLE_API.mesh.clear([(3,1)])===nothing
        leftover=counts()
        @test !haskey(leftover,4) && leftover[2]==after[2]
        @test isempty(_MESH_LIFECYCLE_API.mesh.get_nodes(3,1)[1])
        _MESH_LIFECYCLE_API.mesh.generate(3)
        again=counts()
        @test again[2]==after[2] && again[4]>after[4]÷2
        @test validate(_MESH_LIFECYCLE_API.mesh.get()).ok
        twice_crc=mesh_crc(_MESH_LIFECYCLE_API.mesh.get())
        @test_throws ArgumentError _MESH_LIFECYCLE_API.mesh.clear([(3,99)])
        @test mesh_crc(_MESH_LIFECYCLE_API.mesh.get())==twice_crc
        @test_throws ArgumentError _MESH_LIFECYCLE_API.mesh.clear(1)
        @test mesh_crc(_MESH_LIFECYCLE_API.mesh.get())==twice_crc

        @test _MESH_LIFECYCLE_API.mesh.clear(())===nothing
        @test_throws ArgumentError _MESH_LIFECYCLE_API.mesh.get()
        @test_throws ArgumentError _MESH_LIFECYCLE_API.mesh.refine()
        @test _MESH_LIFECYCLE_API.model.get_entities()==vcat(
            [(0,i) for i in 1:8],[(1,i) for i in 1:12],
            [(2,i) for i in 1:6],[(3,1)])

        regenerated=_MESH_LIFECYCLE_API.mesh.generate(3)
        @test mesh_crc(regenerated)==generated_crc
        @test _MESH_LIFECYCLE_API.mesh.clear(Int32[])===nothing
        @test _MESH_LIFECYCLE_API.model.get_entities()==vcat(
            [(0,i) for i in 1:8],[(1,i) for i in 1:12],
            [(2,i) for i in 1:6],[(3,1)])
    finally
        _MESH_LIFECYCLE_API.finalize()
    end

end

@testset "periodic maps follow cached refinement" begin
    _MESH_LIFECYCLE_API.finalize()
    try
        _MESH_LIFECYCLE_API.initialize()
        for (tag,(x,y)) in enumerate(((0.0,0.0),(1.0,0.0),
                                      (1.0,1.0),(0.0,1.0)))
            @test _MESH_LIFECYCLE_API.model.add_point(
                x,y,0;tag=tag,meshSize=0.5)==tag
        end
        for (tag,(first,last)) in enumerate(((1,2),(2,3),(3,4),(4,1)))
            @test _MESH_LIFECYCLE_API.model.add_line(
                first,last;tag=tag)==tag
        end
        @test _MESH_LIFECYCLE_API.model.add_curve_loop(
            [1,2,3,4];tag=1)==1
        @test _MESH_LIFECYCLE_API.model.add_plane_surface([1];tag=1)==1
        translate_x=(1.0,0.0,0.0,1.0,
                     0.0,1.0,0.0,0.0,
                     0.0,0.0,1.0,0.0,
                     0.0,0.0,0.0,1.0)
        @test _MESH_LIFECYCLE_API.mesh.set_periodic(
            1,[2],[4],translate_x)===nothing

        generated=_MESH_LIFECYCLE_API.mesh.generate(2)
        @test validate(generated).ok
        @test length(_MESH_LIFECYCLE_API.mesh.get_periodic_nodes(
            1,2).slave_nodes)==3

        refined=_MESH_LIFECYCLE_API.mesh.refine()
        @test validate(refined).ok
        mapping=_MESH_LIFECYCLE_API.mesh.get_periodic_nodes(1,2)
        @test length(mapping.slave_nodes)==length(mapping.master_nodes)==5
        # Node tags, as in Gmsh. The refined midpoints of the two curves are
        # their own 1-D nodes' midpoints, so y differs by rounding, with the
        # same values in Gmsh 4.15.2 (slave y, master y):
        gmsh_pairs=Set([(1.0,1.0),(0.0,0.0),(0.25000000000007233,0.2500000000010296),
            (0.5,0.500000000002059),(0.75,0.7500000000008381)])
        pairs=Set{Tuple{Float64,Float64}}()
        for (slave,master) in zip(mapping.slave_nodes,mapping.master_nodes)
            s=_MESH_LIFECYCLE_API.mesh.get_node(slave)[1]
            m=_MESH_LIFECYCLE_API.mesh.get_node(master)[1]
            @test (s[1],s[3])==(m[1]+1,m[3])
            push!(pairs,(s[2],m[2]))
        end
        if Sys.ARCH===:x86_64
            @test pairs==gmsh_pairs
        else
            @test all(p->any(q->all(isapprox.(p,q;atol=1e-12)),gmsh_pairs),pairs)
        end

        # Gmsh 4.15.2 keeps the periodic link and reports no nodes after clear().
        @test _MESH_LIFECYCLE_API.mesh.clear()===nothing
        cleared=_MESH_LIFECYCLE_API.mesh.get_periodic_nodes(1,2)
        @test isempty(cleared.slave_nodes) && isempty(cleared.master_nodes)
    finally
        _MESH_LIFECYCLE_API.finalize()
    end
end

# One process-global session: a task whose session another task reset or
# finalized gets a clear error instead of working on the other task's model.
# Tasks that never initialized (workers, callbacks) may use the open session.
@testset "interleaved API sessions across tasks fail clearly" begin
    A=_MESH_LIFECYCLE_API
    try
        A.initialize()
        A.option("General.Terminal",0)
        A.model.occ.add_box(0,0,0,1,1,1)
        other=fetch(Threads.@spawn begin
            A.initialize()
            A.option("General.Terminal",0)
            A.model.occ.add_box(0,0,0,2,2,2)
            A.model.occ.synchronize()
            A.model.get_bounding_box(3,1)
        end)
        @test other[4]==2
        stale=try A.model.occ.synchronize();nothing catch err;err end
        @test stale isa ArgumentError && occursin("another task",sprint(showerror,stale))
        @test_throws ArgumentError A.finalize()
        @test fetch(Threads.@spawn A.model.get_entities(3))==[(3,1)]
        A.initialize()
        @test A.model.get_entities(3)==Tuple{Int,Int}[]
        A.finalize()
        # Each task meshes its own box. Yields interleave them even on one
        # thread; every result is either its own box or a clear error.
        function own_box(k)
            A.initialize()
            try
                A.option("General.Terminal",0)
                A.model.occ.add_box(0,0,0,k,1,1)
                yield()
                A.model.occ.synchronize()
                yield()
                A.model.get_bounding_box(3,1)[4]
            finally
                A.finalize()
            end
        end
        for (k,task) in enumerate([Threads.@spawn own_box(k) for k in 1:4])
            result=try fetch(task) catch err;err end
            if result isa Exception
                cause=result isa TaskFailedException ? result.task.result : result
                @test occursin("another task",sprint(showerror,cause))
            else
                @test result==k
            end
        end
    finally
        A.initialize();A.finalize()
    end
end

# `model.add`, `model.list` and views are session calls like any other: a task
# whose session another task reset must not append a model (switching the
# other session's current model) or a view to it.
@testset "stale tasks cannot add models or views to another session" begin
    A=_MESH_LIFECYCLE_API
    try
        A.initialize()
        A.option("General.Terminal",0)
        fetch(Threads.@spawn begin
            A.initialize();A.option("General.Terminal",0);A.model.add("other");nothing
        end)
        for call in (()->A.model.add("stale"),()->A.model.list(),()->A.view.add("v"))
            stale=try call();nothing catch err;err end
            @test stale isa ArgumentError && occursin("another task",sprint(showerror,stale))
        end
        @test fetch(Threads.@spawn A.model.list())==["","other"]
        @test fetch(Threads.@spawn A.model.get_current())=="other"
        @test fetch(Threads.@spawn A.view.get_tags())==Int32[]
    finally
        A.initialize();A.finalize()
    end
end

# Gmsh 4.15.2 (Python SDK): `setCurrent` selects the last model of a name
# (`GModel::findByName` searches from the back) and `remove` leaves the model
# that followed the removed one current (`GModel::current` keeps its index).
@testset "duplicate model names and removal follow Gmsh's model list" begin
    gm=Tessella.gmsh
    try
        Tessella.API.finalize()
        gm.initialize()
        gm.option.setNumber("General.Terminal",0)
        for (name,points) in (("A",1),("B",2),("C",3),("A",4))
            gm.model.add(name)
            for i in 1:points;gm.model.geo.addPoint(i,0,0);end
            gm.model.geo.synchronize()
        end
        @test gm.model.list()==["","A","B","C","A"]
        gm.model.setCurrent("A")
        @test length(gm.model.getEntities(0))==4
        gm.model.setCurrent("B")
        gm.model.remove()
        @test gm.model.list()==["","A","C","A"]
        @test gm.model.getCurrent()=="C"
        @test length(gm.model.getEntities(0))==3
        gm.model.remove()
        @test gm.model.getCurrent()=="A"
        @test length(gm.model.getEntities(0))==4
        gm.model.remove()
        @test gm.model.list()==["","A"]
        @test gm.model.getCurrent()=="A"
        @test length(gm.model.getEntities(0))==1
    finally
        Tessella.API.finalize()
    end
end

# Gmsh 4.15.2 stores `(int)val` for these flags; their default 0 must remain
# settable after a nonzero value (the catch-all positivity check rejected it).
@testset "flag options with a zero default can be reset" begin
    A=_MESH_LIFECYCLE_API
    try
        A.initialize()
        for name in ("Geometry.MatchGeomAndMesh","Mesh.PartitionTopologyFile")
            @test A.option(name)==0.0
            @test A.option(name,1)==1.0
            @test A.option(name,0)==0.0
            @test A.option(name,3.7)==3.0
            @test A.option(name,-1)==-1.0
            @test Tessella.gmsh.option.setNumber(name,0)===nothing
            @test Tessella.gmsh.option.getNumber(name)==0.0
        end
    finally
        A.finalize()
    end
end

# `OCC_Internals::synchronize` deletes the entities the kernel no longer binds,
# and their mesh, while bound entities keep theirs. Gmsh 4.15.2 with two boxes
# at MeshSizeMax 0.3 (286 nodes): translating box 1 leaves box 2's 143 nodes
# and 387 tetrahedra; rotating box 2 leaves no mesh; removing a meshed volume
# keeps the mesh of its surfaces; a translated square has no mesh until it is
# generated again. The cache used to keep every cell, at the old positions.
@testset "OCC synchronize drops the mesh of unbound and moved entities" begin
    gm=Tessella.gmsh
    occ=gm.model.occ
    # Node tag => coordinates of an entity's closure (-1: every node).
    entity_mesh(dim,tag)=(result=gm.model.mesh.getNodes(dim,tag,dim>=0,false);
        Dict(t=>result[2][3i-2:3i] for (i,t) in enumerate(result[1])))
    try
        Tessella.API.finalize();gm.initialize();gm.option.setNumber("General.Terminal",0)
        occ.addBox(0,0,0,1,1,1);occ.addBox(2,0,0,1,1,1);occ.synchronize()
        gm.option.setNumber("Mesh.MeshSizeMax",0.3);gm.model.mesh.generate(3)
        box2=entity_mesh(3,2)
        box2_cells=gm.model.mesh.getElements(3,2)
        occ.addPoint(9,9,9);occ.synchronize()
        @test entity_mesh(3,2)==box2 && !isempty(entity_mesh(3,1))
        occ.translate([(3,1)],0,0,5)
        @test !isempty(entity_mesh(3,1))  # until synchronize
        occ.synchronize()
        @test isempty(entity_mesh(3,1))
        @test entity_mesh(-1,-1)==box2
        @test gm.model.mesh.getElements(3,-1)==box2_cells
        @test all(isempty(gm.model.mesh.getNodes(2,tag)[1]) for (_,tag) in
            gm.model.getBoundary([(3,1)],false))
        occ.rotate([(3,2)],0,0,0,0,0,1,0.3);occ.synchronize()
        @test isempty(gm.model.mesh.getNodes()[1])
        gm.finalize()

        gm.initialize();gm.option.setNumber("General.Terminal",0)
        occ.addBox(0,0,0,1,1,1);occ.synchronize()
        gm.option.setNumber("Mesh.MeshSizeMax",0.3);gm.model.mesh.generate(3)
        surfaces=gm.model.mesh.getElements(2,-1)
        occ.remove([(3,1)]);occ.synchronize()
        @test isempty(gm.model.mesh.getElements(3,-1)[1])
        @test gm.model.mesh.getElements(2,-1)==surfaces
        gm.finalize()

        gm.initialize();gm.option.setNumber("General.Terminal",0)
        occ.addRectangle(0,0,0,1,1);occ.synchronize()
        gm.option.setNumber("Mesh.MeshSizeMax",0.25);gm.model.mesh.generate(2)
        counts=length.(gm.model.mesh.getElements()[2])
        occ.translate([(2,1)],1,0,0);occ.synchronize()
        @test isempty(gm.model.mesh.getNodes()[1])
        gm.model.mesh.generate(2)
        @test length.(gm.model.mesh.getElements()[2])==counts
        @test minimum(gm.model.mesh.getNodes()[2][1:3:end])==1.0
    finally
        Tessella.API.finalize()
    end
end

# Gmsh 4.15.2 `removeElements(dim,tag,tags)`: `GEntity::removeElement` skips
# an element the entity does not hold, rejects one of another dimension
# ("unsupported element") and an unknown tag. Removing another surface's
# triangle threw and a mixed list removed nothing.
@testset "removeElements skips elements of other entities" begin
    gm=Tessella.gmsh
    try
        Tessella.API.finalize();gm.initialize();gm.option.setNumber("General.Terminal",0)
        gm.model.occ.addRectangle(0,0,0,1,1);gm.model.occ.addRectangle(2,0,0,1,1)
        gm.model.occ.synchronize();gm.option.setNumber("Mesh.MeshSizeMax",0.5)
        gm.model.mesh.generate(2)
        count(tag)=length(gm.model.mesh.getElements(2,tag)[2][1])
        before=(count(1),count(2))
        own=Int(gm.model.mesh.getElements(2,1)[2][1][1])
        other=Int(gm.model.mesh.getElements(2,2)[2][1][1])
        line=Int(gm.model.mesh.getElements(1,1)[2][1][1])
        gm.model.mesh.removeElements(2,1,[other])
        @test (count(1),count(2))==before
        gm.model.mesh.removeElements(2,1,[other,own])
        @test (count(1),count(2))==(before[1]-1,before[2])
        @test_throws ArgumentError gm.model.mesh.removeElements(2,1,[line])
        @test_throws ArgumentError gm.model.mesh.removeElements(2,1,[10^9])
        @test (count(1),count(2))==(before[1]-1,before[2])
        # After a built-in synchronize the mesh is read from the entity
        # records alone (Gmsh keeps it too); the selection threw "no mesh".
        Tessella.API.finalize();gm.initialize();gm.option.setNumber("General.Terminal",0)
        geo=gm.model.geo
        for (x,y) in ((0,0),(1,0),(1,1),(0,1),(2,0),(2,1));geo.addPoint(x,y,0,0.5);end
        for (a,b) in ((1,2),(2,3),(3,4),(4,1),(2,5),(5,6),(6,3));geo.addLine(a,b);end
        geo.addCurveLoop([1,2,3,4],1);geo.addPlaneSurface([1],1)
        geo.addCurveLoop([5,6,7,-2],2);geo.addPlaneSurface([2],2);geo.synchronize()
        gm.model.mesh.generate(2);geo.synchronize()
        @test Tessella.API.LAST_MESH[]===nothing
        before=(count(1),count(2))
        @test before==(14,14)
        other=Int(gm.model.mesh.getElements(2,2)[2][1][1])
        own=Int(gm.model.mesh.getElements(2,1)[2][1][1])
        line=Int(gm.model.mesh.getElements(1,1)[2][1][1])
        gm.model.mesh.removeElements(2,1,[other])
        @test (count(1),count(2))==before
        gm.model.mesh.removeElements(2,1,[other,own])
        @test (count(1),count(2))==(before[1]-1,before[2])
        @test_throws ArgumentError gm.model.mesh.removeElements(2,1,[line])
        @test_throws ArgumentError gm.model.mesh.removeElements(2,1,[999999])
        @test_throws ArgumentError gm.model.mesh.removeElements(2,77,[other])
        # Discrete entities: another entity's element is skipped, not
        # reported as "not classified on this entity".
        Tessella.API.finalize();gm.initialize();gm.option.setNumber("General.Terminal",0)
        gm.model.addDiscreteEntity(2,1);gm.model.addDiscreteEntity(2,2);gm.model.addDiscreteEntity(1,3)
        gm.model.mesh.addNodes(2,1,[1,2,3,4],[0.,0,0, 1,0,0, 1,1,0, 0,1,0])
        gm.model.mesh.addElementsByType(1,2,[10,11],[1,2,3, 1,3,4])
        gm.model.mesh.addElementsByType(2,2,[20],[2,3,4])
        gm.model.mesh.addElementsByType(3,1,[30],[1,2])
        gm.model.mesh.removeElements(2,1,[20])
        @test (count(1),count(2))==(2,1)
        gm.model.mesh.removeElements(2,1,[20,10])
        @test (count(1),count(2))==(1,1)
        @test_throws ArgumentError gm.model.mesh.removeElements(2,1,[30])
        @test_throws ArgumentError gm.model.mesh.removeElements(2,1,[999])
    finally
        Tessella.API.finalize()
    end
end

end
