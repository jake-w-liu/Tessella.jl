module APIOCCClosedBSplineSurfaceTest
using Test
using Tessella: gmsh

measure(tag)=sum(sum(gmsh.model.mesh.getElementQualities(cells,"volume"))
    for cells in gmsh.model.mesh.getElements(2,tag)[2])

# B-spline surfaces whose last points are their first ones. Entities, values and boxes
# are those of Gmsh 4.15.2. The areas are integrals over the surfaces, which Gmsh gives
# to about 1e-4.
@testset "closed B-spline surfaces" begin
    gmsh.initialize()
    try
        occ=gmsh.model.occ
        # A closed tube of 8 by 5 points, a torus of 8 by 8 points
        tube(a,b)=((1+0.3b)*cos(a),(1+0.3b)*sin(a),2b)
        torus(a,b)=((3+cos(b))*cos(a),(3+cos(b))*sin(a),sin(b))
        function face(place,turns;keywords...)
            gmsh.model.add("closed")
            rows=[[occ.addPoint(place(2π*i/8,b)...) for i in 0:7] for b in turns]
            foreach(row->push!(row,row[1]),rows)
            place===torus && push!(rows,rows[1])
            tag=occ.addBSplineSurface(reduce(vcat,rows),9;keywords...)
            occ.remove([(0,point) for row in rows for point in unique(row)])
            occ.synchronize()
            return tag
        end
        counts()=[length(gmsh.model.getEntities(dim)) for dim in 0:3]

        tag=face(tube,0:0.25:1)
        @test counts() == [2,3,1,0]
        @test gmsh.model.getType(2,tag) == "BSpline surface"
        @test gmsh.model.getBoundary([(2,tag)],false,true) == [(1,-1),(1,2),(1,1),(1,-3)]
        @test gmsh.model.getParametrizationBounds(2,tag) == ([0,0],[7,2])
        @test collect(gmsh.model.getBoundingBox(2,tag)) ≈ [-1.3,-1.3,0,1.3,1.3,2] atol=3e-6
        @test gmsh.model.getValue(2,tag,[0,0,0.7,0.4,3.5,1,7,2]) ≈
            [0.853553,0.353553,0, 0.357579,0.88181,0.496, -0.957628,-0.396663,1,
             1.109619,0.459619,2] atol=3e-6
        @test occ.getMass(2,tag) ≈ 13.119453 atol=3e-6
        @test [occ.getMass(1,curve) for curve in 1:3] ≈ [2.019114,5.652967,7.348857] atol=2e-5
        gmsh.option.setNumber("Mesh.MeshSizeMax",0.3)
        gmsh.model.mesh.generate(2)
        @test measure(tag) ≈ 13.119453 rtol=5e-3

        # Weights, knots and multiplicities of one period
        tag=face(tube,0:0.25:1;knotsU=[0,1,2,4,5,6,7],multiplicitiesU=[1,1,2,1,2,1,1])
        @test gmsh.model.getValue(2,tag,[0,0,0.7,0.4]) ≈
            [0.638071,0.638071,0, 0.204197,0.933018,0.496] atol=3e-6

        tag=face(torus,2π*(0:7)/8)
        @test counts() == [1,2,1,0]
        @test gmsh.model.getBoundary([(2,tag)],false,true) == [(1,-1),(1,2),(1,1),(1,-2)]
        @test gmsh.model.getValue(2,tag,[0,0,0.7,1.4]) ≈
            [3.289214,1.362437,0.353553, 0.910024,2.244171,0.852064] atol=3e-6
        @test occ.getMass(2,tag) ≈ 91.034687 atol=1e-5
        gmsh.model.mesh.generate(2)
        @test measure(tag) ≈ 91.034687 rtol=6e-3
        # Without an edge that belongs to one triangle only, the mesh is closed too.
        triangles=reshape(Int.(gmsh.model.mesh.getElementsByType(2)[2]),3,:)
        sides=Dict{Tuple{Int,Int},Int}()
        for cell in eachcol(triangles),(a,b) in ((1,2),(2,3),(3,1))
            key=minmax(cell[a],cell[b]);sides[key]=get(sides,key,0)+1
        end
        @test all(==(2),values(sides))
    finally
        gmsh.finalize()
    end
end

end
