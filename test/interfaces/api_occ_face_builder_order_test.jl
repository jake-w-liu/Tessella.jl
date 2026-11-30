module OCCFaceBuilderOrderChecks
using Test,Tessella
const A=Tessella.API

# A face a section edge lies on is rebuilt by OpenCASCADE's face builder: its
# wire splitter walks the face's edges (source edges in stored order, each
# one's pieces by parameter, then every section edge both ways) from each
# vertex of the connexity block in level order, along each unused outgoing
# edge, and stores every loop backwards from the edge that closes it. The
# face's pieces come in the order their loops close and Gmsh lists each
# from the closing edge (`_brep_path_order`). Every expected value below is
# Gmsh 4.15.2's (`getBoundary(combined=false, oriented=true)`); none
# depends on floating-point rounding.

function listing(build)
    A.initialize()
    try
        A.option("General.Terminal",0)
        build(A.model.occ)
        A.model.occ.synchronize()
        bnd=Dict{Tuple{Int,Int},Vector{Int}}()
        for d in 1:3, (_,t) in A.model.get_entities(d)
            bnd[(d,t)]=Int[s for (_,s) in A.model.get_boundary([(d,t)],false,true)]
        end
        pts=Dict{Int,NTuple{3,Float64}}()
        for (_,t) in A.model.get_entities(0)
            x=A.model.get_value(0,t,Float64[])
            pts[t]=(round(x[1];digits=5),round(x[2];digits=5),round(x[3];digits=5))
        end
        return bnd,pts
    finally
        A.finalize()
    end
end

# The sphere's piece starts at the meridian that closes the walk at the pole;
# the equator is numbered before the pole's degenerate curve.
@testset "Sphere intersected with a box (octant)" begin
    bnd,pts=listing(o->begin
        b=o.add_box(0,0,0,2,2,2);s=o.add_sphere(0,0,0,1.5)
        o.intersect([(3,b)],[(3,s)])
    end)
    @test pts==Dict(1=>(0.0,0.0,0.0),2=>(0.0,0.0,1.5),3=>(0.0,1.5,0.0),
                    4=>(1.5,0.0,0.0))
    @test [bnd[(1,c)] for c in 1:7]==
        [[1,2],[3,2],[1,3],[1,4],[4,2],[4,3],[2,2]]
    @test [bnd[(2,s)] for s in 1:4]==[[-1,3,2],[-4,1,-5],[2,-7,-5,6],[-3,4,6]]
    @test bnd[(3,1)]==[-1,-2,3,-4]
end

# Tutorial t18's fragment: the box's faces are cut by the spheres at its
# corners; each face's pieces come corner (y,z)=(0,0), the rest, (0,1),
# (1,0), (1,1) on x=2, and the corner pieces of the box in the order the
# shell splitter meets them.
@testset "A box fragmented by spheres at its corners (t18)" begin
    bnd,_=listing(o->begin
        b=o.add_box(2,0,0,1,1,1)
        s=Int[]
        for (dx,dy,dz) in ((0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,1,0),(0,1,1),
                           (1,0,1),(1,1,1))
            push!(s,o.add_sphere(1.7+dx,dy,dz,0.35))
        end
        o.fragment([(3,b)],[(3,t) for t in s])
    end)
    gmsh=[[-1,-2,3,-4],
          [-5,-6,-7,8,-9,10,-11,-12,-3,-13,14,-15,-16,-17],
          [-18,-19,20,7],[-21,22,23,9],[-24,11,25,-26],[-27,-28,29,13],
          [-30,15,31,32],[33,34,35,16],[36,-37,38,17],[39,2,4,1],
          [40,27,-29,28],[41,24,26,-25],[42,19,18,-20],[43,-36,37,-38],
          [44,-22,21,-23],[45,30,-32,-31],[46,-35,-33,-34]]
    @test [bnd[(3,v)] for v in 1:17]==gmsh
end

# simple3.geo: a square, a smaller square inside it and an elliptic disk,
# fragmented. The pieces two sheets share are rebuilt from the first
# sheet's face, whose wire is stored as its chain: the small square's piece
# outside the disk starts at the edge before the disk's arc.
@testset "Overlapping sheets fragmented (simple3)" begin
    bnd,_=listing(o->begin
        function sq(x0,y0,x1,y1)
            p=[o.add_point(x0,y0,0),o.add_point(x1,y0,0),o.add_point(x1,y1,0),
               o.add_point(x0,y1,0)]
            l=[o.add_line(p[i],p[mod1(i+1,4)]) for i in 1:4]
            return o.add_plane_surface([o.add_curve_loop(l)])
        end
        a=sq(0,0,1,1);b=sq(0.2,0.2,0.5,0.5);d=o.add_disk(0.6,0.6,0,0.5,0.3)
        o.fragment([(2,a),(2,b),(2,d)],Tuple{Int,Int}[])
    end)
    @test [bnd[(2,s)] for s in 1:5]==
        [[1,10,9,-8,-7,-6,-5,-4,3,2],[8,14,4,-13,-12,-11],[15,11,12,13],
         [7,-15,5,6],[16,17,-14]]
    @test [bnd[(1,c)] for c in 1:17]==
        [[1,2],[3,1],[4,3],[4,5],[5,6],[6,7],[7,8],[8,9],[10,9],[2,10],
         [8,11],[11,12],[12,5],[9,4],[5,8],[9,13],[13,4]]
end

end
