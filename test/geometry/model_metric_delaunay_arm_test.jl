module ModelMetricDelaunayArmChecks
using Test,Tessella,LinearAlgebra
const K=Tessella.Model
const N=Tessella.MeshTypes

# Unit square with straight boundary Lines; transfinite N=6 fixes the
# boundary sampling so the only free output is the interior triangulation.
function rectangle(;counts=6)
    model=GeoModel()
    points=[add_point!(model,x,y,0.;mesh_size=.5) for (x,y) in
            ((0.,0.),(1.,0.),(1.,1.),(0.,1.))]
    curves=[add_line!(model,points[i],points[mod1(i+1,4)]) for i in 1:4]
    for curve in curves
        K.set_transfinite_curve!(model,curve,counts)
    end
    loop=add_curve_loop!(model,curves)
    tag=add_plane_surface!(model,[loop])
    return model,tag
end
function area(mesh)
    sum(norm(cross(mesh.coords[:,cell[2]]-mesh.coords[:,cell[1]],
                   mesh.coords[:,cell[3]]-mesh.coords[:,cell[1]]))/2 for cell in eachcol(mesh.tris))
end
# Mean |dx|/|dy| over unique edges. A tensor with a large M11 makes
# x-aligned chords expensive, so the ratio drops below one.
function edge_anisotropy(mesh)
    seen=Set{Tuple{Int32,Int32}}()
    dx=Float64[];dy=Float64[]
    for cell in eachcol(mesh.tris),(a,b) in ((1,2),(2,3),(3,1))
        key=minmax(cell[a],cell[b])
        key in seen && continue
        push!(seen,key)
        pa,pb=mesh.coords[:,key[1]],mesh.coords[:,key[2]]
        push!(dx,abs(pa[1]-pb[1]));push!(dy,abs(pa[2]-pb[2]))
    end
    return (sum(dx)/length(dx))/(sum(dy)/length(dy))
end

function sized_square(algorithm,field;counts=6)
    model,tag=rectangle(;counts)
    model.meshing.algorithm_2d=algorithm
    mesh=mesh_model_surface(model,tag;size_field=field)
    @test validate(mesh).ok && N.ntris(mesh)>0
    @test area(mesh)≈1.0 atol=1e-12
    return mesh
end

@testset "algorithm $algorithm uses the scalar MathEvalAniso value" for algorithm in (5,6)
    # Gmsh 4.15.2 Delaunay and Frontal-Delaunay sample M11 as a size.
    # Both values below exceed the spacing imposed by the boundary.
    base=sized_square(algorithm,nothing)
    xmesh=sized_square(algorithm,MathEvalAnisoField(m11="16",m22="1",m33="1"))
    ymesh=sized_square(algorithm,MathEvalAnisoField(m11="1",m22="16",m33="1"))
    @test xmesh.tris==ymesh.tris==base.tris
    @test xmesh.coords==ymesh.coords==base.coords

    # Set M11 below the boundary spacing. The field must refine the
    # interior exactly like MathEval, even if M22 or the shear changes.
    scalar=sized_square(algorithm,MathEvalField("0.09"))
    fine=sized_square(algorithm,MathEvalAnisoField(m11="0.09",m22="1",m33="1"))
    shear=sized_square(algorithm,MathEvalAnisoField(m11="0.09",m22="16",m33="1",m12="0.5"))
    @test N.ntris(scalar)>N.ntris(base)
    @test fine.tris==shear.tris==scalar.tris
    @test fine.coords==shear.coords==scalar.coords
end

@testset "algorithm 7 responds to the full tensor and its strength" begin
    xfield=MathEvalAnisoField(m11="16",m22="1",m33="1")
    yfield=MathEvalAnisoField(m11="1",m22="16",m33="1")
    xmesh=sized_square(7,xfield)
    ymesh=sized_square(7,yfield)
    @test xmesh.tris!=ymesh.tris || !isequal(xmesh.coords,ymesh.coords)
    xr=edge_anisotropy(xmesh);yr=edge_anisotropy(ymesh)
    @test xr<1<yr
    @test xr<0.75 && yr>1.5

    # Hold the boundary fixed at nine segments per side so even the
    # strongest metric admits every retained edge (8/9 < 1).
    coarse=sized_square(7,xfield;counts=10)
    strong=sized_square(7,MathEvalAnisoField(m11="64",m22="1",m33="1");counts=10)
    isotropic=sized_square(7,MathEvalField("0.25");counts=10)
    @test N.ntris(strong)>N.ntris(coarse)
    @test N.ntris(isotropic)>N.ntris(coarse)
end

end
