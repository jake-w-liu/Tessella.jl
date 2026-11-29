module OCCFragmentNumberingChecks
using Test,Tessella
const A=Tessella.API

# How OpenCASCADE rebuilds the pieces of a fragment, and so how Gmsh 4.15.2
# numbers them (`_multiBind` walks the result in OpenCASCADE's order):
#
# - A face with a section or internal edge is rebuilt by the face builder.
#   When its outer wire is a regular block (a dangling internal edge is set
#   aside first), the wire splitter stores the edges as it collected them:
#   level by level from the first stored vertex of the first input edge.
#   A box edge kept whole stores its end vertex first; an edge the
#   operation made stores its start first, and so does a box edge ending at
#   a vertex another operand shares.
# - The shell splitter walks a rebuilt solid's faces breadth first in that
#   stored edge order, from its first face in the draft solid (a wall the
#   lower box owns, where the higher box had its own face).
# - A sheet face split along a section is traced from the first vertex of
#   the block order with an unused outgoing edge and stored backwards.
#
# Every expected value below is Gmsh 4.15.2's (`getBoundary(combined=false,
# oriented=true)`, `getValue`); none depends on floating-point rounding.

function label(t)
    bb=A.model.get_bounding_box(2,t)
    for (a,n) in enumerate("xyz")
        if abs(bb[a+3]-bb[a])<1e-5
            c=(bb[a]+bb[a+3])/2
            return string(n,abs(c)<1e-5 ? "0" : abs(c-1)<1e-5 ? "1" : "m")
        end
    end
    return "?"
end

# Box [0,1]^3 fragmented with an axis-aligned rectangle in the plane
# `normal` = 0.5 spanning (u0,u1)x(v0,v1) over the next two axes.
function face_order(normal::Char,u0,u1,v0,v1)
    A.initialize()
    try
        A.option("General.Terminal",0)
        o=A.model.occ
        b=o.add_box(0,0,0,1,1,1)
        ax=findfirst(==(normal),"xyz");ua=mod1(ax+1,3);va=mod1(ax+2,3)
        function P(u,v)
            p=[0.0,0.0,0.0];p[ax]=0.5;p[ua]=u;p[va]=v
            return o.add_point(p[1],p[2],p[3])
        end
        ps=[P(u0,v0),P(u1,v0),P(u1,v1),P(u0,v1)]
        ls=[o.add_line(ps[i],ps[mod1(i+1,4)]) for i in 1:4]
        s=o.add_plane_surface([o.add_curve_loop(ls)])
        o.fragment([(3,b)],[(2,s)])
        o.synchronize()
        out=String[]
        for (_,v) in A.model.get_entities(3)
            push!(out,join([label(abs(f)) for (_,f) in
                            A.model.get_boundary([(3,v)],false,true)]," "))
        end
        return join(out," | ")
    finally
        A.finalize()
    end
end

@testset "Box face order after a fragment with a sheet" begin
    inside=(0.3,0.7);lo=(-0.2,0.6);hi=(0.4,1.2);full=(-0.2,1.2)
    # inside: the shell splitter's walk over the box's own edge order
    @test face_order('z',inside...,inside...)=="x0 y0 z1 y1 z0 x1"
    # crossing x = 0: that face's edges collected from (0,0,1)
    @test face_order('z',lo...,inside...)=="x0 y0 z1 z0 y1 x1"
    # crossing the x = 0, y = 0 edge: its pieces start at (0,0,0)
    @test face_order('z',lo...,lo...)=="x0 y0 z0 y1 z1 x1"
    @test face_order('z',lo...,hi...)=="x0 y0 z1 z0 y1 x1"
    @test face_order('z',hi...,lo...)=="x0 y0 z1 y1 z0 x1"
    @test face_order('z',full...,lo...)=="x0 y0 z0 y0 y1 z1 x1"
    @test face_order('z',full...,hi...)=="x0 y0 z1 z0 y1 y1 x1"
    @test face_order('z',full...,full...)==
        "x0 y0 zm y1 z0 x1 | x0 y0 z1 y1 zm x1"
    @test face_order('y',lo...,lo...)=="x0 y0 z1 z0 y1 x1"
    @test face_order('y',full...,lo...)=="x0 z1 x0 z0 y0 x1 y1"
    @test face_order('x',full...,full...)==
        "x0 y0 z1 y1 z0 xm | y0 z0 x1 z1 xm y1"
end

function listing(geo)
    path=joinpath(mktempdir(),"f.geo")
    write(path,geo)
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(path)
        bnd=Dict{Tuple{Int,Int},Vector{Int}}()
        for d in 2:3, (_,t) in A.model.get_entities(d)
            bnd[(d,t)]=[s for (_,s) in A.model.get_boundary([(d,t)],false,true)]
        end
        pts=Dict(t=>Tuple(A.model.get_value(0,t,Float64[]))
                 for (_,t) in A.model.get_entities(0))
        return bnd,pts
    finally
        A.finalize()
    end
end

@testset "Two boxes and a sheet across their wall (sheet2)" begin
    bnd,pts=listing("""
SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 1, 1, 1};
Box(2) = {1, 0, 0, 1, 1, 1};
Rectangle(20) = {0.3, 0.2, 0.5, 1.4, 0.6};
BooleanFragments{ Volume{1, 2}; Delete; }{ Surface{20}; Delete; }
""")
    gmsh=[[1,4,-3,2],[3,7,6,5],[-8,11,10,-9],[-12,8,14,-13],[-9,14,16,-15],
          [-17,10,15,-18],[-11,12,19,-17],[-13,19,18,-16],[-20,13,22,-21],
          [-19,20,24,-23],[-16,22,26,-25],[-23,18,25,-27],[-21,24,27,-26]]
    @test [bnd[(2,s)] for s in 1:13]==gmsh
    @test bnd[(3,1)]==[-3,-4,5,6,-7,8]
    @test bnd[(3,2)]==[-8,-9,-10,11,12,13]
    @test (pts[7],pts[8],pts[17],pts[18])==
        ((0.0,0.0,1.0),(0.0,0.0,0.0),(2.0,1.0,0.0),(2.0,1.0,1.0))
end

@testset "A sheet across a shared corner edge (vertex shared by two boxes)" begin
    bnd,pts=listing("""
SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 1, 1, 1};
Box(2) = {1, 0, 0, 1, 1, 1};
Rectangle(20) = {0.8, -0.2, 0.5, 0.3, 0.3};
BooleanFragments{ Volume{1, 2}; Delete; }{ Surface{20}; Delete; }
""")
    @test [bnd[(2,s)] for s in 1:5]==
        [[1,5,4,-3,-2],[6,2,-8,7],[3,10,9,8],[-11,14,13,-12],
         [-15,11,17,-18,-16]]
    @test (pts[9],pts[10],pts[13],pts[14])==
        ((0.0,0.0,1.0),(0.0,0.0,0.0),(1.0,0.0,0.0),(1.0,0.0,1.0))
end

# booleanOperator unbinds the box (replaced by one solid) and binds that
# solid at tag 1 before it unbinds the sphere, whose face the solid holds:
# the sphere keeps Surface 7, Curves 13-15 and Points 9-10, the box's faces
# number 8-13 in the rebuilt shell's order, its points 11-18.
@testset "Box cut by a sphere inside it" begin
    bnd,pts=listing("""
SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 2, 2, 2};
Sphere(2) = {1, 1, 1, 0.5};
BooleanDifference{ Volume{1}; Delete; }{ Volume{2}; Delete; }
""")
    @test sort(collect(keys(pts)))==[9:18;]
    @test (pts[9],pts[10],pts[11],pts[12])==
        ((1.0,1.0,1.5),(1.0,1.0,0.5),(0.0,0.0,2.0),(0.0,0.0,0.0))
    @test [bnd[(2,s)] for s in 7:13]==
        [[-13,-14,15,14],[-16,19,18,-17],[-20,16,22,-21],[-17,22,24,-23],
         [-25,18,23,-26],[-19,20,27,-25],[-21,27,26,-24]]
    @test abs.(bnd[(3,1)])==[8,9,10,11,12,13,7]
    @test bnd[(3,1)][1:6]==[-8,-9,10,11,-12,13]
    # Gmsh lists the cavity's face -7; the volume boundary query negates
    # every shell after the first (`_model_volume_boundary_surfaces`,
    # orient_cavities), and the OCC shell already uses the face reversed
    @test_broken bnd[(3,1)][7]==-7
end

@testset "Gmsh's baffles.geo" begin
    bnd,pts=listing("""
SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 1, 1, 1};
Box(2) = {1, 0, 0, 1, 1, 1};
Rectangle(17) = {0.4, 0.7, 0.2, 0.3, 0.3, 0};
Rectangle(18) = {-0.2, 0.3, 0.5, 0.3, 0.3, 0};
Rectangle(19) = {0.8, -0.2, 0.5, 0.3, 0.3, 0};
Rectangle(20) = {0.3, 0.3, 0.5, 0.3, 0.3, 0};
b() = BooleanFragments{ Volume{1, 2}; Delete; }{ Surface{17:20}; Delete; };
""")
    @test bnd[(3,1)]==[-26,-27,28,-29,30,31]
    @test bnd[(3,2)]==[-31,-32,-33,34,35,36]
    gmsh=[[43,47,46,45],[48,52,51,-50,-49],[53,49,-55,54],[50,57,56,55],
          [-58,60,61,-59],[-62,58,64,-65,-63],[-59,64,67,-66],
          [-60,62,69,-68],[-68,61,66,-70],[-63,69,70,-67,-65],
          [-71,63,65,73,-72],[-69,71,75,-74],[-74,70,77,-76],
          [-67,73,78,-77],[-72,75,76,-78]]
    @test [bnd[(2,s)] for s in 22:36]==gmsh
    @test (pts[47],pts[48],pts[57],pts[58])==
        ((0.0,0.0,1.0),(0.0,0.0,0.0),(2.0,1.0,0.0),(2.0,1.0,1.0))
end

end
