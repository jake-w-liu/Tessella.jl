module OCCBooleanNurbsSliceChecks
using Test,Tessella
const A=Tessella.API

# A solid of free-form faces cut by a plane (examples/boolean/slicer.geo).
# The loft's four side faces are untrimmed patches. Two faults this checks:
# a piece of such a face kept the record of the whole patch (no `trimmed`),
# so it measured the whole face and both slabs held it; and a ray met no
# tensor face, so the plane face's use in each slab was decided by its own
# plane alone. Gmsh 4.15.2: slabs 4.553514 and 9.846486 (exact: the loft is
# the quadratic sweep of squares 2, 3, 2 wide, cut at z = 0.7), 20 points,
# 12 surfaces, 2 volumes.
@testset "OCC fragment of a loft by a plane" begin
  # the traced sections take about 30 s interpreted: compiled runs only
  if Base.JLOptions().compile_enabled==1
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        ws=Int[]
        for (z,s) in ((0.0,1.0),(1.0,1.5),(2.0,1.0))
            p=Int[occ.add_point(-s,-s,z),occ.add_point(s,-s,z),
                  occ.add_point(s,s,z),occ.add_point(-s,s,z)]
            l=Int[]
            for i in 1:4
                push!(l,occ.add_line(p[i],p[mod1(i+1,4)]))
            end
            push!(ws,occ.add_wire(l))
        end
        v=occ.add_thru_sections(ws)
        occ.synchronize()
        @test occ.get_mass(3,v[1][2])≈14.4 rtol=1e-12
        r=occ.add_rectangle(-3,-3,0.7,6,6)
        out,_=occ.fragment([(3,1)],[(2,r)])
        occ.synchronize()
        vols=A.model.get_entities(3)
        @test vols==[(3,1),(3,2)]
        @test occ.get_mass(3,1)≈4.553514 rtol=1e-9
        @test occ.get_mass(3,2)≈9.846486 rtol=1e-9
        @test length(A.model.get_entities(0))==20
        @test length(A.model.get_entities(2))==12
        # the cut face is the plane piece inside the loft
        areas=Float64[]
        for (_,t) in A.model.get_entities(2)
            push!(areas,occ.get_mass(2,t))
        end
        @test count(a->isapprox(a,8.4681;rtol=1e-9),areas)==1
    finally
        A.finalize()
    end
  end
end

# examples/boolean/baffles.geo: two boxes and four rectangles, two of them
# crossing a box wall. Gmsh 4.15.2 numbers the sheets' pieces 21-25 (each
# sheet's in its stored-edge order) before the rebuilt boxes' faces 26-36,
# embeds 17, 22, 24, 20 in Volume 1 and 25 in Volume 2 (not the piece
# outside, nor the wall-crossing pieces' joined cell), and keeps each cut
# line inside a box face as an internal edge of that face.
@testset "OCC fragment of boxes by baffles" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        occ.add_box(0,0,0,1,1,1;tag=1); occ.add_box(1,0,0,1,1,1;tag=2)
        occ.add_rectangle(0.4,0.7,0.2,0.3,0.3;tag=17)
        occ.add_rectangle(-0.2,0.3,0.5,0.3,0.3;tag=18)
        occ.add_rectangle(0.8,-0.2,0.5,0.3,0.3;tag=19)
        occ.add_rectangle(0.3,0.3,0.5,0.3,0.3;tag=20)
        out,map=occ.fragment([(3,1),(3,2)],[(2,17),(2,18),(2,19),(2,20)])
        occ.synchronize()
        @test out==[(3,1),(3,2),(2,17),(2,21),(2,22),(2,23),(2,24),(2,25),
                    (2,20),(2,26),(2,27),(2,28),(2,29),(2,30),(2,31),(2,17),
                    (2,20),(2,32),(2,33),(2,34),(2,35),(2,36)]
        @test map==[[(3,1)],[(3,2)],[(2,17)],[(2,21),(2,22)],
                    [(2,23),(2,24),(2,25)],[(2,20)]]
        @test [length(A.model.get_entities(d)) for d in 0:3]==[34,46,18,2]
        @test A.mesh.get_embedded(3,1)==[(2,17),(2,22),(2,24),(2,20)]
        @test A.mesh.get_embedded(3,2)==[(2,25)]
        c=occ.get_center_of_mass
        @test all(isapprox.(c(2,22),(0.05,0.45,0.5);atol=1e-12))
        @test all(isapprox.(c(2,24),(0.9,0.05,0.5);atol=1e-12))
        # five box faces carry a sheet's cut line (Gmsh: 26, 27, 30, 31, 32)
        n=0
        for t in 26:36
            n+=length(A.mesh.get_embedded(2,t))
        end
        @test n==5
        # The internal edge carries a pcurve on the wall as well as on
        # the split baffle. Projecting its world points back to this wall
        # drops the low bits that determine the frontal insertion order.
        @test A.mesh.get_embedded(2,32)==[(1,50)]
        @test A.model.reparametrize_on_surface(1,50,
            [0.058333333333333334,0.0916666666666667],32)==
            [0.5,0.03333333333333342,0.5,0.06666666666666679]
    finally
        A.finalize()
    end
end

# Two overlapping boxes fragmented: every piece of a box face keeps that
# face's OpenCASCADE frame (origin, X, Y), as Gmsh 4.15.2's
# getValue(2, s, [0,0]/[1,0]/[0,1]) reads it; Gmsh meshes a plane face in that
# frame, so a fitted frame mirrored the x = 0 face's mesh in z.
@testset "OCC fragment keeps the source plane frames" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        occ.fragment([(3,occ.add_box(0,0,0,1,1,1))],
                     [(3,occ.add_box(0.5,0,0,1,1,1))])
        occ.synchronize()
        # surface => (origin, X, Y) from Gmsh 4.15.2
        want=Dict(1=>((0,0,0),(0,0,1),(0,-1,0)),3=>((0,0,1),(1,0,0),(0,1,0)),
                  6=>((0.5,0,0),(0,0,1),(0,-1,0)),
                  12=>((0.5,0,0),(0,0,1),(1,0,0)),
                  16=>((0.5,1,0),(0,0,1),(1,0,0)))
        for (s,(O,X,Y)) in want
            p0=A.model.get_value(2,s,[0.0,0.0])
            pu=A.model.get_value(2,s,[1.0,0.0])
            pv=A.model.get_value(2,s,[0.0,1.0])
            @test maximum(abs.(p0.-O))<1e-12
            @test maximum(abs.((pu.-p0).-X))<1e-12
            @test maximum(abs.((pv.-p0).-Y))<1e-12
        end
        # the inner wall (box 2's x = 0.5 face) points out of the first
        # solid using it, the left region, as Gmsh's normal
        @test maximum(abs.(A.model.get_normal(6,[0.5,0.5]).-(1,0,0)))<1e-12
        @test maximum(abs.(A.model.get_normal(1,[0.5,0.5]).-(-1,0,0)))<1e-12
    finally
        A.finalize()
    end
end

# A square cut by a disk over its right edge. OpenCASCADE rebuilds the cut
# square from the last piece of its last edge, stored backwards: Gmsh
# 4.15.2 numbers the left edge Curve 1 from Point 1 = (0,1,0), and the
# disk's outer piece starts at the arc ending at the disk's origin.
@testset "OCC fragment numbering of a cut sheet" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        s=occ.add_rectangle(0,0,0,1,1)
        d=occ.add_disk(1.0,0.5,0,0.3,0.3)
        occ.fragment([(2,s)],[(2,d)])
        occ.synchronize()
        pts=NTuple{3,Float64}[]
        for (_,t) in A.model.get_entities(0)
            v=A.model.get_value(0,t,Float64[])
            push!(pts,(v[1],v[2],v[3]))
        end
        @test all(maximum(abs.(pts[k].-q))<1e-12 for (k,q) in
                  enumerate(((0.0,1.0,0.0),(0.0,0.0,0.0),(1.0,1.0,0.0))))
        bnd(t)=[c for (_,c) in A.model.get_boundary([(2,t)],false,true)]
        @test bnd(1)==[1,6,5,-4,3,2]
        @test bnd(3)==[8,9,-7]
    finally
        A.finalize()
    end
end

# extrude.geo's 2-D fragment: a rectangle, a square inside it and a disk
# over both. Gmsh 4.15.2's points and curves, and the wires of the pieces
# inside the disk, which OpenCASCADE rebuilds from the disk.
@testset "OCC 2-D fragment numbering of extrude.geo" begin
    src="""
    SetFactory("OpenCASCADE");
    Point(1) = {0,0,0}; Point(2) = {1,0,0}; Point(3) = {1,1,0}; Point(4) = {0,1,0};
    Line(1) = {1,2}; Line(2) = {2,3}; Line(3) = {3,4}; Line(4) = {4,1};
    Curve Loop(1) = {1,2,3,4}; Plane Surface(1) = {1};
    Point(5) = {0.2,0.2,0}; Point(6) = {0.5,0.2,0}; Point(7) = {0.5,0.5,0}; Point(8) = {0.2,0.5,0};
    Line(5) = {5,6}; Line(6) = {6,7}; Line(7) = {7,8}; Line(8) = {8,5};
    Curve Loop(2) = {5,6,7,8}; Plane Surface(2) = {2};
    Disk(3) = {0.6, 0.6, 0, 0.5, 0.3};
    BooleanFragments{ Surface{1:3}; Delete; }{}
    """
    path=tempname()*".geo"
    write(path,src)
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(path)
        first=NTuple{3,Float64}[]
        for (_,t) in A.model.get_entities(0)
            v=A.model.get_value(0,t,Float64[])
            push!(first,(v[1],v[2],v[3]))
        end
        want=((0,1,0),(0,0,0),(1,1,0),(1,0.78,0),(0.2,0.42,0),(0.2,0.2,0),
              (0.5,0.2,0),(0.5,0.30611,0),(1,0.42,0),(1,0,0),(0.5,0.5,0),
              (0.2,0.5,0),(1.1,0.6,0))
        @test length(first)==13
        @test all(maximum(abs.(first[k].-w))<1e-4 for (k,w) in enumerate(want))
        ends=Tuple{Int,Int}[]
        for (_,c) in A.model.get_entities(1)
            b=A.model.get_boundary([(1,c)],false,true)
            push!(ends,(b[1][2],b[2][2]))
        end
        @test ends==[(1,2),(3,1),(4,3),(4,5),(5,6),(6,7),(7,8),(8,9),(10,9),
                     (2,10),(8,11),(11,12),(12,5),(9,4),(5,8),(9,13),(13,4)]
        bnd(t)=[c for (_,c) in A.model.get_boundary([(2,t)],false,true)]
        @test bnd(1)==[1,10,9,-8,-7,-6,-5,-4,3,2]
        @test bnd(2)==[8,14,4,-13,-12,-11]
        @test bnd(3)==[15,11,12,13]
        @test bnd(5)==[16,17,-14]
    finally
        A.finalize()
        rm(path;force=true)
    end
end

# examples/boolean/simple5.geo: five tilted disks through a cylinder. A
# plane's ellipse on the cylinder is cut at the seam only; the vertex at the
# ellipse's own origin belongs to sections of two curved faces (crossed
# cylinders). Gmsh 4.15.2: 12/18/18/6.
@testset "OCC fragment of a cylinder by tilted disks" begin
  # five ellipse sections: compiled runs only (the file stays under 15 s
  # interpreted)
  if Base.JLOptions().compile_enabled==1
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        for i in 1:5
            occ.add_disk(0,0,0,1,1;tag=i)
            occ.rotate([(2,i)],0,0,0,1,0,0,π/6)
            occ.translate([(2,i)],0,0,i/5)
        end
        occ.add_cylinder(0,0,-0.5,0,0,2,0.5;tag=1)
        occ.fragment([(3,1)],[(2,i) for i in 1:5])
        occ.synchronize()
        @test [length(A.model.get_entities(d)) for d in 0:3]==[12,18,18,6]
    finally
        A.finalize()
    end
  end
end

# examples/boolean/slicer.geo itself (the STEP part sliced by nine planes),
# where the Gmsh source tree is at hand and compiled: Gmsh 4.15.2 gives
# 122/238/130/14 entities and the slab volumes in z order.
const SLICER=joinpath(dirname(dirname(@__DIR__)),"reference","gmsh_quadtri",
    "gmsh-4.15.2-source","examples","boolean","slicer.geo")
@testset "slicer.geo" begin
  if Base.JLOptions().compile_enabled==1 && isfile(SLICER)
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(SLICER)
        @test [length(A.model.get_entities(d)) for d in 0:3]==[122,238,130,14]
        occ=A.model.occ
        total=0.0
        for t in 1:14
            total+=occ.get_mass(3,t)
        end
        # the STEP part measures 18387.158943 (Gmsh's own integration
        # 18388.458, and 18384.4 summed over its slabs)
        @test total≈18387.158943 rtol=1e-8
        z=Float64[occ.get_center_of_mass(3,t)[3] for t in 1:14]
        @test issorted(round.(z;digits=1))
        # the cut faces are coplanar with their boundary (the section
        # curves are the planes' own lifts), so the model meshes
        A.mesh.generate(3)
        _,tets,_=A.mesh.get_elements(3)
        @test sum(length,tets)>0
    finally
        A.finalize()
    end
  end
end
end
