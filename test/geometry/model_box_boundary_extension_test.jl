module ModelBoxBoundaryExtensionChecks
using Test, Tessella
const M=Tessella.Model
const N=Tessella.MeshTypes
const F=Tessella.SizeField

# A Box is filled from its six face meshes by Gmsh's Delaunay insertion, like
# any explicit Volume. Until 0.1.3 it was filled by bisecting every edge
# longer than twice the size, which this file asserted as `edge <= 2h` on
# every edge; Gmsh itself does not satisfy that (its longest edge on this
# model is 2.1 h) and the bisection gave several times its tetrahedra.
@testset "A Box extends boundary sizing without a selected field" begin
    model=GeoModel()
    M.add_box!(model,0.,0.,0.,1.,1.,1.;tag=1)
    model.meshing.algorithm_2d=6
    for point in keys(model.points)
        model.point_size[point]=.25
    end
    surface=M._model_explicit_volume_geometry(model,1,"boundary extension regression").surface
    field=M._volume_boundary_size_field(model,1,surface,"boundary extension regression")
    mesh=mesh_model_volume(model,1)
    @test validate(mesh).ok
    volume=sum(N.tet_volume(N.node(mesh,cell[1]),N.node(mesh,cell[2]),
                            N.node(mesh,cell[3]),N.node(mesh,cell[4]))
               for cell in eachcol(mesh.tets))
    @test volume≈1.0 atol=1e-12
    @test N.nnodes(mesh)>N.nnodes(surface)+1
    edges=Set(minmax(Int(cell[i]),Int(cell[j])) for cell in eachcol(mesh.tets)
              for i in 1:3 for j in i+1:4)
    ratios=map(collect(edges)) do (a,b)
        p=N.node(mesh,a);q=N.node(mesh,b)
        midpoint=ntuple(i->(p[i]+q[i])/2,3)
        h=minimum(F.size_at(field,r...) for r in (p,midpoint,q))
        return hypot((q[1]-p[1],q[2]-p[2],q[3]-p[3])...)/h
    end
    sort!(ratios)
    # The interior follows the size of the boundary: the typical edge is the
    # prescribed size and none is far from it (Gmsh 4.15.2 on the same Box:
    # median 1.03 h, longest 2.1 h, 386 tetrahedra on its own 264 triangles).
    @test 0.8<=ratios[end÷2]<=1.25
    @test ratios[end]<=3
    @test size(surface.tris,2)<size(mesh.tets,2)<2.5*size(surface.tris,2)
    actual=Set(Tuple(sort([N.node(mesh,v) for v in cell]))
               for cell in first(N.boundary_faces(mesh.tets)))
    expected=Set(Tuple(sort([N.node(surface,v) for v in cell]))
                 for cell in eachcol(surface.tris))
    @test actual==expected
end

# `add_curve_loop!`/`add_surface_loop!` with `tag=0` scanned every loop for
# the largest declared tag, so building n primitives cost O(n^2): 4000
# `add_box!` calls took 2.5 s. The largest tag is cached with the table size
# it was counted at, so allocations run off it; the automatic tag is still the
# largest live declared tag plus one through removals, direct insertions and
# derived (Extrude/Duplicata) loops.
@testset "automatic loop tags run off a cached maximum" begin
    m=GeoModel()
    for i in 1:40
        add_box!(m,2.0i,0,0,1,1,1)
        @test m.loop_tag_cache==(6i,length(m.loops))
        @test m.surface_loop_tag_cache==(i,length(m.surface_loops))
    end
    @test sort!(collect(keys(m.loops)))==collect(1:240)
    @test M.remove_entities!(m,[(3,40)],true)>0
    @test maximum(keys(m.loops))==234 && maximum(keys(m.surface_loops))==39
    p=[add_point!(m,x,y,0) for (x,y) in ((0,5),(1,5),(1,6))]
    c=[add_line!(m,p[1],p[2]),add_line!(m,p[2],p[3]),add_line!(m,p[3],p[1])]
    @test add_curve_loop!(m,c)==235
    m.loops[400]=copy(m.loops[235])          # a record inserted directly
    @test add_curve_loop!(m,c)==401
    m.loops[500]=copy(m.loops[235]);push!(m.derived_loops,500)
    @test add_curve_loop!(m,c)==402          # derived loops stay out
    @test add_curve_loop!(m,c;tag=450)==450
    @test add_curve_loop!(m,c)==451
    delete!(m.loops,451);delete!(m.loops,450)
    @test add_curve_loop!(m,c)==403
    @test add_surface_loop!(m,collect(1:6))==40
    m.surface_loops[70]=copy(m.surface_loops[40])
    @test add_surface_loop!(m,collect(7:12))==71
    @test add_surface_loop!(m,collect(13:18);tag=90)==90
    @test add_surface_loop!(m,collect(19:24))==91
    copied=deepcopy(m)
    @test add_curve_loop!(copied,c)==add_curve_loop!(m,c)==404
end
end
