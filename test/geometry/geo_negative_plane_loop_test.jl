module GeoNegativePlaneLoopTest

using Test, Tessella

# `Plane Surface(1) = {-1}`: upstream `SetSurfaceGeneratrices` walks a
# negative exterior wire backwards with every curve negated, so the face runs
# the other way. Gmsh 4.15.2 on the counter-clockwise unit square below:
# normal (0,0,-1), oriented boundary {-1,-2,-3,-4}, and with a transfinite
# surface all 8 triangles facing -z (tutorial t6 uses the same form).
function face(extra::AbstractString, loop::AbstractString)
    path = joinpath(mktempdir(), "negative.geo")
    write(path, """
        Point(1)={0,0,0,0.5}; Point(2)={1,0,0,0.5}; Point(3)={1,1,0,0.5}; Point(4)={0,1,0,0.5};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(1)={1,2,3,4};
        Plane Surface(1)={$loop};
        $extra
        """)
    A = Tessella.API
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        A.mesh.generate(2)
        tags, xyz, _ = A.mesh.get_nodes()
        pos = Dict(tags[i] => (xyz[3i-2], xyz[3i-1]) for i in eachindex(tags))
        _, _, nodes = A.mesh.get_elements(2, 1)
        up = down = 0
        for c in 1:3:length(nodes[1])
            a, b, d = pos[nodes[1][c]], pos[nodes[1][c+1]], pos[nodes[1][c+2]]
            nz = (b[1]-a[1])*(d[2]-a[2]) - (b[2]-a[2])*(d[1]-a[1])
            nz > 0 ? (up += 1) : (down += 1)
        end
        return (normal = A.model.get_normal(1, [0.5, 0.5]),
                boundary = Set(t for (_, t) in A.model.get_boundary([(2, 1)], false, true)),
                up = up, down = down)
    finally
        A.finalize()
    end
end

@testset "a negative exterior loop reverses the plane surface" begin
    positive = face("", "1")
    @test positive.normal[3] ≈ 1.0
    @test positive.boundary == Set([1, 2, 3, 4])
    negative = face("", "-1")
    @test negative.normal[3] ≈ -1.0                  # Gmsh 4.15.2: (0,0,-1)
    @test negative.boundary == Set([-1, -2, -3, -4]) # Gmsh 4.15.2
    transfinite = face("Transfinite Curve{:}=3; Transfinite Surface{1};", "-1")
    @test (transfinite.up, transfinite.down) == (0, 8) # Gmsh 4.15.2: 8 facing -z
end

# The unstructured producers emitted the mean-plane frame's winding, which
# `computeMeanPlane` fits to Curve samples in each Curve's own direction, so a
# negative exterior loop kept the +z winding of the positive one while its
# normal is -z. orientMeshGFace reverses the cells: Gmsh 4.15.2 leaves every
# cell facing -z for algorithms 1, 3, 5, 6 and 7 on `Plane Surface(1)={-1}`
# and on a loop of negated Curves, recombined or not, and +z under
# `Reverse Surface{1}`.
function oriented_cells(extra::AbstractString, loop::AbstractString, curve_loop::AbstractString)
    path = joinpath(mktempdir(), "oriented.geo")
    write(path, """
        Point(1)={0,0,0,0.5}; Point(2)={1,0,0,0.5}; Point(3)={1,1,0,0.5}; Point(4)={0,1,0,0.5};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(1)={$curve_loop};
        Plane Surface(1)={$loop};
        $extra
        """)
    A = Tessella.API
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        A.mesh.generate(2)
        tags, xyz, _ = A.mesh.get_nodes()
        pos = Dict(tags[i] => (xyz[3i-2], xyz[3i-1]) for i in eachindex(tags))
        types, _, nodes = A.mesh.get_elements(2, 1)
        up = down = 0
        for (type, cells) in zip(types, nodes)
            width = type == 2 ? 3 : 4
            for c in 1:width:length(cells)
                a, b, d = pos[cells[c]], pos[cells[c+1]], pos[cells[c+2]]
                nz = (b[1]-a[1])*(d[2]-a[2]) - (b[2]-a[2])*(d[1]-a[1])
                nz > 0 ? (up += 1) : (down += 1)
            end
        end
        return (normal = A.model.get_normal(1, [0.5, 0.5]), up = up, down = down)
    finally
        A.finalize()
    end
end

@testset "unstructured cells of a negative exterior loop face its normal" begin
    for algorithm in (1, 3, 5, 6, 7),
        (loop, curve_loop) in (("-1", "1,2,3,4"), ("1", "-4,-3,-2,-1"))
        plain = oriented_cells("Mesh.Algorithm=$algorithm;", loop, curve_loop)
        @test plain.normal[3] ≈ -1.0
        @test plain.up == 0 && plain.down > 0
        quads = oriented_cells("Mesh.Algorithm=$algorithm; Recombine Surface{1};", loop, curve_loop)
        @test quads.up == 0 && quads.down > 0
        reversed = oriented_cells("Mesh.Algorithm=$algorithm; Reverse Surface{1};", loop, curve_loop)
        @test reversed.up > 0 && reversed.down == 0
    end
    positive = oriented_cells("", "1", "1,2,3,4")
    @test positive.up > 0 && positive.down == 0
end

@testset "Plane boundaries meeting at a declared point" begin
    # Two diamond-shaped holes meet at Point[5]. The two paths in its
    # triangle link are required by these four incident boundary curves.
    mktempdir() do dir
        source=joinpath(dir,"touching.geo")
        write(source,"""
            Point(1)={0,0,0,1}; Point(2)={6,0,0,1};
            Point(3)={6,4,0,1}; Point(4)={0,4,0,1};
            Point(5)={3,2,0,1}; Point(6)={2,3,0,1};
            Point(7)={1,2,0,1}; Point(8)={2,1,0,1};
            Point(9)={4,1,0,1}; Point(10)={5,2,0,1}; Point(11)={4,3,0,1};
            Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
            Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
            Line(9)={5,9}; Line(10)={9,10}; Line(11)={10,11}; Line(12)={11,5};
            Curve Loop(1)={1,2,3,4}; Curve Loop(2)={5,6,7,8};
            Curve Loop(3)={9,10,11,12}; Plane Surface(1)={1,2,3};
            Physical Surface("sheet", 17)={1}; Mesh.Algorithm = 3;
            """)
        model=execute_geo(source).model
        sheet=mesh_model_surface(model,1)
        @test !validate(sheet).ok
        projected=Tessella.Model.model_to_mixed(model,sheet,1)
        @test validate(projected).ok
        @test projected.physical_names[(2,17)]=="sheet"
        # The same geometry can be encoded as a single closed walk with
        # two visits to Point[5], as in a planar conductor cutout.
        walk=joinpath(dir,"walk.geo")
        write(walk,replace(read(source,String),
            "Curve Loop(2)={5,6,7,8};"=>"Curve Loop(2)={5,6,7,8,9,10,11,12};",
            "Curve Loop(3)={9,10,11,12}; Plane Surface(1)={1,2,3};"=>"Plane Surface(1)={1,2};"))
        other=execute_geo(walk).model
        @test Tessella.Model._model_boundary_fan_counts(other,1)==Dict(5=>2)
        patch=mesh_model_surface(other,1)
        @test validate(Tessella.Model.model_to_mixed(other,patch,1)).ok
        simple=joinpath(dir,"simple.geo")
        write(simple,replace(read(source,String),"Plane Surface(1)={1,2,3};"=>"Plane Surface(1)={1};"))
        @test_throws ArgumentError Tessella.Model.model_to_mixed(execute_geo(simple).model,sheet,1)
        A=Tessella.API
        A.initialize()
        try
            A.open(source)
            A.mesh.generate(2)
            tags,xyz,_=A.mesh.get_nodes()
            positions=Dict(tag=>(xyz[3i-2],xyz[3i-1]) for (i,tag) in enumerate(tags))
            @test count(==((3.,2.)),values(positions))==1
            types,_,cells=A.mesh.get_elements(2,1)
            @test types==[2]
            area=0.
            for (a,b,c) in eachcol(reshape(only(cells),3,:))
                x,y=positions[a]
                u,v=positions[b]
                r,s=positions[c]
                area+=abs((u-x)*(s-y)-(v-y)*(r-x))/2
            end
            @test area≈20.0 rtol=1e-12
        finally
            A.finalize()
        end
    end
    # A disconnected link is still invalid without precise CAD ownership.
    tris=Int32[1 1; 2 4; 3 5]
    plain=Mesh([0. 1 0 -1 0;0 0 1 0 -1;0 0 0 0 0];tris)
    @test !validate(plain).ok
    fans=Dict((Int32(0),Int32(1))=>2)
    @test validate(plain;_tri_boundary_fans=fans).ok
    @test !validate(plain;_tri_boundary_fans=Dict((Int32(0),Int32(1))=>3)).ok
    # Two open paths and a hidden extra cycle still give four endpoints.
    extra=hcat(tris,Int32[1 1 1;6 7 8;7 8 6])
    @test !first(Tessella.MeshTypes._tri_topology(extra,nothing,fans))
end

# Summed (b-a)×(c-a) over the triangles a classified projection assigns to
# one surface: twice the surface's area along the emitted winding's normal.
function projected_winding(mixed, surface)
    acc = [0.0, 0.0, 0.0]
    data = mixed.entity_data
    for (index, block) in enumerate(mixed.blocks)
        block isa Tessella.Elements.ElementBlock && block.msh == 2 || continue
        for cell in axes(block.nodes, 2)
            Int(data.block_entities[index][cell]) == surface || continue
            a, b, c = (mixed.coords[:, block.nodes[k, cell]] for k in 1:3)
            u = b .- a; v = c .- a
            acc .+= (u[2]*v[3]-u[3]*v[2], u[3]*v[1]-u[1]*v[3], u[1]*v[2]-u[2]*v[1])
        end
    end
    return acc
end

function projected_volume(source)
    path = joinpath(mktempdir(), "projected.geo")
    write(path, source)
    m = execute_geo(path).model
    return model_to_mixed(m, mesh_model_volume(m, 1), 3, 1)
end

const EXPLICIT_CUBE = """
    Point(1)={0,0,0,0.5}; Point(2)={1,0,0,0.5}; Point(3)={1,1,0,0.5}; Point(4)={0,1,0,0.5};
    Point(5)={0,0,1,0.5}; Point(6)={1,0,1,0.5}; Point(7)={1,1,1,0.5}; Point(8)={0,1,1,0.5};
    Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
    Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
    Line(9)={1,5}; Line(10)={2,6}; Line(11)={3,7}; Line(12)={4,8};
    Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
    Curve Loop(2)={5,6,7,8}; Plane Surface(2)={2};
    Curve Loop(3)={1,10,-5,-9}; Plane Surface(3)={3};
    Curve Loop(4)={2,11,-6,-10}; Plane Surface(4)={4};
    Curve Loop(5)={3,12,-7,-11}; Plane Surface(5)={5};
    Curve Loop(6)={4,9,-8,-12}; Plane Surface(6)={6};
    Surface Loop(1)={1,2,3,4,5,6}; Volume(1)={1};
    """

@testset "signed wires and shells are local to a built-in GEO use" begin
    A=Tessella.API
    mktempdir() do dir
        path=joinpath(dir,"signed.geo")
        # Both pairs below share the original loop. A later declaration
        # claims the internal slot initially used by the reversed copy.
        write(path,replace(EXPLICIT_CUBE,"Volume(1)={1};"=>"""
            Volume(1)={-1}; Volume(2)={1}; Surface Loop(2)={1,2,3,4,5,6};
            Point(9)={.2,.2,0}; Point(10)={.8,.2,0};
            Point(11)={.8,.8,0}; Point(12)={.2,.8,0};
            Line(13)={9,10}; Line(14)={10,11}; Line(15)={11,12}; Line(16)={12,9};
            Curve Loop(7)={13,14,15,16};
            Plane Surface(8)={1,-7}; Plane Surface(9)={1,7};
            Surface(10)={-1}; Curve Loop(8)={1,2,3,4};
            """))
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.open(path)
            boundary(d,t)=last.(A.model.get_boundary([(d,t)],false,true))
            @test boundary(3,1)==-(1:6)
            @test boundary(3,2)==1:6
            @test boundary(2,8)==[1,2,3,4,13,14,15,16]
            @test boundary(2,9)==[1,2,3,4,-16,-15,-14,-13]
            @test boundary(2,10)==[-4,-3,-2,-1]
        finally
            A.finalize()
        end
    end
    g=A.model.geo
    for make_surface in (g.add_plane_surface,g.add_surface_filling)
        A.initialize()
        try
            A.option("General.Terminal",0)
            for p in ((0,0),(1,0),(1,1),(0,1))
                g.add_point(p...,0)
            end
            for edge in ((1,2),(2,3),(3,4),(4,1))
                g.add_line(edge...)
            end
            g.add_curve_loop([1,2,3,4])
            make_surface([-1])
            g.add_surface_loop([1])
            g.add_volume([-1])
            g.synchronize()
            @test g.add_curve_loop([1,2,3,4])==2
            @test g.add_surface_loop([1])==2
            g.synchronize()
            @test last.(A.model.get_boundary([(2,1)],false,true))==[-4,-3,-2,-1]
            @test A.model.get_boundary([(3,1)],false,true)==[(2,-1)]
        finally
            A.finalize()
        end
    end
end

# The classified volume projection oriented each plane boundary face from the
# winding of an anchor triple chosen for its projected area, and never read
# `Reverse Surface`. Gmsh 4.15.2 (generate(3), summed cross products below)
# keeps the loop's own winding — an L-shaped face and its extruded copy face
# +z although the widest triple turns the other way — and reverses a face the
# model reverses.
@testset "volume projection winds plane faces by their loop and Reverse" begin
    expected = Dict(1=>[0,0,2], 2=>[0,0,2], 3=>[0,-2,0], 4=>[2,0,0],
                    5=>[0,2,0], 6=>[-2,0,0])
    plain = projected_volume(EXPLICIT_CUBE)
    for (surface, value) in expected
        @test projected_winding(plain, surface) ≈ value atol=1e-9
    end
    reversed = projected_volume(EXPLICIT_CUBE * "Reverse Surface{1,4};\n")
    for (surface, value) in expected
        sign = surface in (1, 4) ? -1 : 1                  # Gmsh 4.15.2
        @test projected_winding(reversed, surface) ≈ sign .* value atol=1e-9
    end
    prism = projected_volume("""
        Point(1)={0,0,0,0.5}; Point(2)={1,0,0,0.5}; Point(3)={1,-3,0,0.5};
        Point(4)={2,-3,0,0.5}; Point(5)={2,1,0,0.5}; Point(6)={0,1,0,0.5};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,5}; Line(5)={5,6}; Line(6)={6,1};
        Curve Loop(1)={1,2,3,4,5,6}; Plane Surface(1)={1};
        Extrude {0,0,1} { Surface{1}; }
        """)
    for (surface, value) in (1=>[0,0,10], 17=>[0,-2,0], 21=>[-6,0,0],
                             25=>[0,-2,0], 29=>[8,0,0], 33=>[0,4,0],
                             37=>[-2,0,0], 38=>[0,0,10])  # Gmsh 4.15.2
        @test projected_winding(prism, surface) ≈ value atol=1e-9
    end
end

# The surface projection audited every input node against the plane with an
# absolute 1e-12, while its sibling Point audits scale with the coordinates:
# an oblique face near x = 1e5 failed with "input node 3 is 5.56e-12 off the
# Surface[1] plane, outside the tolerance 1e-12" on its own generated mesh
# (Gmsh 4.15.2 meshes it). The node audit is now relative like the others,
# and a node really lifted off the plane is still rejected.
@testset "plane projection audits nodes relative to their coordinates" begin
    path = joinpath(mktempdir(), "far.geo")
    write(path, """
        Point(1)={100000,0,0,0.1}; Point(2)={100000.1,0,1,0.1};
        Point(3)={100000.1,1,1,0.1}; Point(4)={100000,1,0,0.1};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        """)
    m = execute_geo(path).model
    mesh = mesh_model_surface(m, 1)
    mixed = model_to_mixed(m, mesh, 1)
    @test Tessella.validate(mixed).ok
    @test count(owner -> owner == (2, Int32(1)), mixed.entity_data.node_entities) > 0
    boundary = falses(size(mesh.coords, 2))
    for cell in axes(mesh.tris, 2), (a, b) in ((1, 2), (2, 3), (3, 1))
        edge = minmax(mesh.tris[a, cell], mesh.tris[b, cell])
        count(c -> minmax(mesh.tris[1, c], mesh.tris[2, c]) == edge ||
                   minmax(mesh.tris[2, c], mesh.tris[3, c]) == edge ||
                   minmax(mesh.tris[3, c], mesh.tris[1, c]) == edge,
              axes(mesh.tris, 2)) == 1 && (boundary[edge[1]] = boundary[edge[2]] = true)
    end
    interior = findfirst(!, boundary)
    lifted = copy(mesh.coords)
    normal = [-1.0, 0.0, 0.1] ./ hypot(1.0, 0.1)
    lifted[:, interior] .+= 1e-6 .* normal
    @test_throws ArgumentError model_to_mixed(m, Tessella.Mesh(lifted; tris=mesh.tris), 1)
end

# Boundary-family actions in list expressions follow `GModel::getBoundaryTags`:
# inputs in their own order, signs only for the Oriented forms (a positive hole
# loop runs backwards and negated), per-dimension cancellation for the Combined
# forms, per-input PointsOf vertex sets (shared Points repeat, a negative Curve
# swaps its ends) and recoverable diagnostics for unknown entities. Tessella
# regrouped inputs by dimension, dropped the Oriented signs, never combined
# OrientedCombinedBoundary, sorted and deduplicated PointsOf and stopped on
# `PointsOf{Curve{-3};}`. Every expected list is Gmsh 4.15.2's.
@testset "boundary-family list actions follow getBoundaryTags" begin
    path = joinpath(mktempdir(), "boundary_family.geo")
    write(path, """
        Point(1)={0,0,0,1}; Point(2)={1,0,0,1}; Point(3)={1,1,0,1}; Point(4)={0,1,0,1};
        Point(5)={2,0,0,1}; Point(6)={2,1,0,1};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={4,3}; Line(4)={4,1};
        Line(5)={2,5}; Line(6)={5,6}; Line(7)={6,3};
        Curve Loop(1)={1,2,-3,4}; Plane Surface(1)={1};
        Curve Loop(2)={5,6,7,-2}; Plane Surface(2)={2};
        Point(21)={3,0,0,1}; Point(22)={4,0,0,1}; Point(23)={4,1,0,1}; Point(24)={3,1,0,1};
        Line(21)={21,22}; Line(22)={22,23}; Line(23)={23,24}; Line(24)={24,21};
        Curve Loop(4)={21,22,23,24};
        Point(31)={3.2,0.2,0,1}; Point(32)={3.4,0.2,0,1}; Point(33)={3.4,0.4,0,1};
        Line(31)={31,32}; Line(32)={32,33}; Line(33)={33,31}; Curve Loop(5)={31,32,33};
        Point(41)={3.6,0.6,0,1}; Point(42)={3.8,0.6,0,1}; Point(43)={3.8,0.8,0,1};
        Line(41)={41,42}; Line(42)={42,43}; Line(43)={43,41}; Curve Loop(6)={41,42,43};
        Plane Surface(3)={4,5,-6};
        ob[] = OrientedBoundary{Surface{1};};
        ob2[] = OrientedBoundary{Surface{1}; Surface{1};};
        ocb[] = OrientedCombinedBoundary{Surface{1}; Surface{2};};
        ocbc[] = OrientedCombinedBoundary{Curve{1}; Curve{2};};
        cb[] = CombinedBoundary{Surface{1}; Surface{2};};
        b2[] = Boundary{Surface{1}; Surface{2};};
        bmix[] = Boundary{Curve{3}; Surface{1};};
        cbmix[] = CombinedBoundary{Curve{3}; Surface{1};};
        brev[] = Boundary{Curve{-3};};
        bpt[] = Boundary{Point{1};};
        bh[] = Boundary{Surface{3};};
        obh[] = OrientedBoundary{Surface{3};};
        ph[] = PointsOf{Surface{3};};
        p12[] = PointsOf{Curve{1}; Curve{2};};
        p31[] = PointsOf{Curve{3}; Curve{1};};
        pm3[] = PointsOf{Curve{-3};};
        pv[] = PointsOf{Surface{1}; Curve{3};};
        pmix[] = PointsOf{Point{6}; Curve{1};};
        e[] = Extrude {0,0,1} { Surface{1}; };
        obv[] = OrientedBoundary{Volume{1};};
        obneg[] = OrientedBoundary{Surface{-1};};
        pvol[] = PointsOf{Volume{1};};
        Translate {0,0,5} { Point{ PointsOf{Curve{6}; Curve{7};} }; }
        c6() = Point{6};
        u1[] = Boundary{Curve{1}; Surface{99};};
        u2[] = PointsOf{Curve{77}; Curve{1};};
        u3[] = PointsOf{Point{55}; Point{1};};
        """)
    ex = execute_geo(path)
    l(name) = ex.lists[name]
    @test l("ob") == [1, 2, -3, 4]
    @test l("ob2") == [1, 2, -3, 4, 1, 2, -3, 4]
    @test l("ocb") == [1, -3, 4, 5, 6, 7]
    @test l("ocbc") == [1, 3]
    @test l("cb") == [1, 3, 4, 5, 6, 7]
    @test l("b2") == [1, 2, 3, 4, 5, 6, 7, 2]
    @test l("bmix") == [4, 3, 1, 2, 3, 4]
    @test l("cbmix") == [3, 4, 1, 2, 3, 4]
    @test l("brev") == [3, 4]
    @test isempty(l("bpt"))
    @test l("bh") == [21, 22, 23, 24, 33, 32, 31, 41, 42, 43]
    @test l("obh") == [21, 22, 23, 24, -33, -32, -31, 41, 42, 43]
    @test l("ph") == [21, 22, 23, 24, 31, 32, 33, 41, 42, 43]
    @test l("p12") == [1, 2, 2, 3]
    @test l("p31") == [4, 3, 1, 2]
    @test l("pm3") == [3, 4]
    @test l("pv") == [1, 2, 3, 4, 4, 3]
    @test l("pmix") == [6, 1, 2]
    @test l("e") == [65, 1, 52, 56, 60, 64]
    @test l("obv") == [-1, 65, 52, 56, -60, 64]
    @test l("obneg") == [1, 2, -3, 4]
    @test l("pvol") == [1, 2, 3, 4, 44, 45, 49, 53]
    # A Point listed twice by PointsOf still moves once (Gmsh: (2, 1, 5)).
    @test l("c6") == [2, 1, 5]
    # Unknown entities: diagnostics, and the query still runs on the rest.
    @test l("u1") == [1, 2]
    @test l("u2") == [1, 2]
    @test l("u3") == [1]
    @test any(e->occursin("Unknown model face with tag 99",e),ex.errors)
    @test any(e->occursin("Unknown model curve with tag 77",e),ex.errors)
    @test count(e->occursin("Could not apply operation on shapes",e),ex.errors) == 2
end

end # module
