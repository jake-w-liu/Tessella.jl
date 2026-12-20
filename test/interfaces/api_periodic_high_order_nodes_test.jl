module PeriodicHighOrderNodesTests
using Test, Tessella
const A = Tessella.API

pairs_of(link) = Dict(Int(s) => Int(m) for (s, m) in zip(link.slave_nodes, link.master_nodes))

# Two three-node transfinite Lines, the second periodic to the first, meshed at
# order 2. Gmsh 4.15.2 `getPeriodicNodes(1, 2)` returns the three primary pairs
# {3=>1, 4=>2, 8=>5}; with `includeHighOrderNodes` it adds the two mid-edge
# pairs {9=>6, 10=>7}. After the mesh is written as MSH 4.1 and read back,
# Gmsh returns all five pairs with or without the flag. The branch that answers
# for a loaded file used to answer for the generated mesh too, so the primary
# query returned five pairs.
@testset "getPeriodicNodes separates primary and high-order pairs of a generated mesh" begin
    A.finalize(); A.initialize()
    try
        A.option("General.Terminal", 0)
        A.option("Mesh.ElementOrder", 2)
        for (tag, x, y) in ((1, 0.0, 0.0), (2, 1.0, 0.0), (3, 0.0, 2.0), (4, 1.0, 2.0))
            A.model.add_point(x, y, 0; tag)
        end
        A.model.add_line(1, 2; tag=1); A.model.add_line(3, 4; tag=2)
        for curve in 1:2
            A.mesh.set_transfinite_curve(curve, 3)
        end
        A.mesh.set_periodic(1, [2], [1], [1.0, 0, 0, 0, 0, 1.0, 0, 2.0, 0, 0, 1.0, 0, 0, 0, 0, 1.0])
        A.mesh.generate(1)
        primary = A.mesh.get_periodic_nodes(1, 2)
        full = A.mesh.get_periodic_nodes(1, 2, true)
        @test primary.master_entity == 1 && full.master_entity == 1
        @test pairs_of(primary) == Dict(3 => 1, 4 => 2, 8 => 5)
        @test pairs_of(full) == Dict(3 => 1, 4 => 2, 8 => 5, 9 => 6, 10 => 7)
        @test pairs_of(A.mesh.get_periodic_nodes(0, 3)) == Dict(3 => 1)
        @test pairs_of(A.mesh.get_periodic_nodes(0, 4)) == Dict(4 => 2)
        mktempdir() do directory
            path = joinpath(directory, "periodic_p2.msh")
            A.write(path)
            A.finalize(); A.initialize()
            A.option("General.Terminal", 0)
            A.open(path)
            for high in (false, true)
                link = A.mesh.get_periodic_nodes(1, 2, high)
                @test link.master_entity == 1
                @test pairs_of(link) == Dict(3 => 1, 4 => 2, 8 => 5, 9 => 6, 10 => 7)
            end
        end
    finally
        A.finalize()
    end
end

# `GEdge::setMeshMaster` (Gmsh 4.15.2) matches the transformed endpoints within
# Geometry.Tolerance times the characteristic length and replaces the relation
# of a slave declared again. A rotation of radial lines 1e5 from the origin
# misses the endpoints by about 3e-11: Gmsh accepts it (11 node pairs at this
# size); an absolute default of 1e-12 rejected it, and the second declaration
# threw "already has a periodic master".
@testset "set_periodic uses Gmsh's relative tolerance and replaces a slave" begin
    try
        A.finalize();A.initialize();A.option("General.Terminal",0)
        g=A.model.geo
        P(r,angle)=(r*cos(angle),r*sin(angle),0.0)
        a=g.add_point(P(1e5,0.3)...,1e4);b=g.add_point(P(2e5,0.3)...,1e4)
        c=g.add_point(P(1e5,0.3+2pi/7)...,1e4);d=g.add_point(P(2e5,0.3+2pi/7)...,1e4)
        master=g.add_line(a,b);slave=g.add_line(c,d);g.synchronize()
        R=[cos(2pi/7),-sin(2pi/7),0,0, sin(2pi/7),cos(2pi/7),0,0, 0,0,1,0, 0,0,0,1]
        @test A.mesh.set_periodic(1,[slave],[master],R)===nothing
        @test A.mesh.set_periodic(1,[slave],[master],R)===nothing
        @test A.mesh.get_periodic(1,[slave])==[master]
        A.mesh.generate(1)
        @test length(A.mesh.get_periodic_nodes(1,slave).slave_nodes)==11
        # The tolerance scales with the model (Geometry.Tolerance 1e-8 times
        # lc 2.4e5): Gmsh accepts a translation that misses by 1e-5 here.
        e=g.add_point(P(1e5,0.3)[1]+1e-5,P(1e5,0.3)[2],1e5,1e4)
        f=g.add_point(P(2e5,0.3)[1]+1e-5,P(2e5,0.3)[2],1e5,1e4)
        lifted=g.add_line(e,f);g.synchronize()
        @test A.mesh.set_periodic(1,[lifted],[master],
            [1.0,0,0,0, 0,1,0,0, 0,0,1,1e5, 0,0,0,1])===nothing
        @test A.mesh.get_periodic(1,[lifted])==[master]
        # A map that misses by much more than the tolerance is still refused.
        @test_throws ArgumentError A.mesh.set_periodic(1,[slave],[master],
            [1.0,0,0,0, 0,1,0,1, 0,0,1,0, 0,0,0,1])
        @test A.mesh.get_periodic(1,[slave])==[master]
    finally
        A.finalize()
    end
end
end
