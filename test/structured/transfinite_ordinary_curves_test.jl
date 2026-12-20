module TransfiniteOrdinaryCurvesTest
# A Transfinite Surface or Volume bounded by curves without a transfinite
# record takes the nodes those curves carry, as Gmsh 4.15.2's
# MeshTransfiniteSurface / MeshTransfiniteVolume do (examples/api/square.geo).
# Counts are Gmsh's: nodes, then (element type, count).
using Test, Tessella

const _A=Tessella.API

function _mesh(source,dim)
    _A.initialize()
    try
        mktempdir() do directory
            path=joinpath(directory,"case.geo")
            write(path,source)
            _A.open(path)
            _A.mesh.generate(dim)
            types,tags,_=_A.mesh.get_elements(dim)
            return length(_A.mesh.get_nodes()[1]),
                [(Int(type),length(cells)) for (type,cells) in zip(types,tags)]
        end
    finally
        _A.finalize()
    end
end

const _BOX="""Point(1)={0,0,0,LC};Point(2)={1,0,0,LC};Point(3)={1,1,0,LC};Point(4)={0,1,0,LC};
Point(5)={0,0,1,LC};Point(6)={1,0,1,LC};Point(7)={1,1,1,LC};Point(8)={0,1,1,LC};
Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
Line(5)={5,6};Line(6)={6,7};Line(7)={7,8};Line(8)={8,5};
Line(9)={1,5};Line(10)={2,6};Line(11)={3,7};Line(12)={4,8};
Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};Curve Loop(2)={5,6,7,8};Plane Surface(2)={2};
Curve Loop(3)={1,10,-5,-9};Plane Surface(3)={3};Curve Loop(4)={2,11,-6,-10};Plane Surface(4)={4};
Curve Loop(5)={3,12,-7,-11};Plane Surface(5)={5};Curve Loop(6)={4,9,-8,-12};Plane Surface(6)={6};
Surface Loop(1)={1,2,3,4,5,6};Volume(1)={1};
Transfinite Curve{1,2,3,4,5,6,7,8,9,10,11}=N;Transfinite Surface{:};
Transfinite Volume{1}={1,2,3,4,5,6,7,8};
"""

@testset "transfinite on ordinarily meshed curves" begin
    @test _mesh("""SetFactory("OpenCASCADE");Rectangle(1)={0,0,0,1,1};
        Mesh.MeshSizeMin=1;Mesh.MeshSizeMax=1;Transfinite Surface{1};""",2)==(4,[(2,2)])
    @test _mesh("""SetFactory("OpenCASCADE");Rectangle(1)={0,0,0,2,1};
        Mesh.MeshSizeMax=0.3;Transfinite Surface{1};Recombine Surface{1};""",2)==(77,[(3,60)])
    # Curve 12 gets 4 nodes from the point sizes, matching the others.
    @test _mesh(replace(_BOX,"LC"=>"0.4","N"=>"4"),3)==(64,[(4,162)])
    @test _mesh(replace(_BOX,"LC"=>"0.5","N"=>"3"),3)==(27,[(4,48)])
    # With 3 and 4 nodes the opposite edges differ: Gmsh stops too
    # ("Incompatible surface 5 in transfinite volume 1").
    @test_throws ArgumentError _mesh(replace(_BOX,"LC"=>"0.4","N"=>"3"),3)
end

# A transfinite Plane Surface whose fourth corner sits 0.01 off the plane of
# the other three interpolates its interior on the declared mean plane, here
# z=0 (`computeMeanPlane`'s on-curve samples). Whether a sample triple spans
# that plane was bounded by 1e-9 times the squared coordinate magnitude, so
# the same square moved to x=1e5 found no plane and threw "Point[2] is not
# coplanar with Surface[1]". Gmsh 4.15.2 bounds the cross product by
# sqrt(Geometry.Tolerance)*lc and meshes every position alike: 25 nodes,
# 32 triangles, the 9 interior nodes at z=0.
@testset "transfinite Plane Surface mean plane does not depend on position" begin
    for x0 in (0,100000,-3e6)
        source="""x0=$x0;
            Point(1)={x0,0,0};Point(2)={x0+1,0,0};Point(3)={x0+1,1,0};Point(4)={x0,1,0.01};
            Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
            Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};
            Transfinite Curve{:}=5;Transfinite Surface{1};"""
        @test _mesh(source,2)==(25,[(2,32)])
        _A.initialize()
        try
            mktempdir() do directory
                path=joinpath(directory,"offset.geo")
                write(path,source)
                _A.open(path)
                _A.mesh.generate(2)
                tags,xyz,_=_A.mesh.get_nodes(2,1,false,false)
                @test length(tags)==9
                @test all(i->abs(xyz[3i])<=1e-12,eachindex(tags))
            end
        finally
            _A.finalize()
        end
    end
    # A 1e-5 square: no sample triple clears sqrt(Geometry.Tolerance)*lc, and
    # upstream falls back to the least-squares mean plane of the samples and
    # vertices; Tessella found no plane and threw. Gmsh 4.15.2's interior.
    tiny="""s=1e-5;
        Point(1)={0,0,0};Point(2)={s,0,0};Point(3)={s,s,0};Point(4)={0,s,0.01*s};
        Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
        Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};
        Transfinite Curve{:}=5;Transfinite Surface{1};"""
    expected=[
        (2.499968752922619e-06,7.500031247083921e-06,5.00006742115477e-08),
        (2.5000000009047182e-06,4.9999999991022336e-06,3.75001808590974e-08),
        (2.5000312488868173e-06,2.4999687511140018e-06,2.4999687506614375e-08),
        (4.999999999089144e-06,2.5000000009047165e-06,1.2499819140968037e-08),
        (4.999999999999999e-06,4.999999999999998e-06,2.5e-08),
        (5.000000000910851e-06,7.499999999095278e-06,3.750018085903196e-08),
        (7.499968749298017e-06,2.5000312506954325e-06,-4.9224711017397054e-14),
        (7.499999999095279e-06,5.000000000897763e-06,1.2499819140902605e-08),
        (7.500031248892537e-06,7.499968751106633e-06,2.4999687506548938e-08)]
    @test _mesh(tiny,2)==(25,[(2,32)])
    _A.initialize()
    try
        mktempdir() do directory
            path=joinpath(directory,"tiny.geo")
            write(path,tiny)
            _A.open(path)
            _A.mesh.generate(2)
            tags,xyz,_=_A.mesh.get_nodes(2,1,false,false)
            interior=sort([Tuple(xyz[3i-2:3i]) for i in eachindex(tags)])
            @test length(interior)==9
            @test all(maximum(abs.(p.-q))<=1e-18 for (p,q) in zip(interior,expected))
        end
    finally
        _A.finalize()
    end
end

end
