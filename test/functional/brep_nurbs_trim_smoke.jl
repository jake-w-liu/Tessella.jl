module BRepNurbsTrimSmokeChecks
using Test, Tessella
let surface=import_step(joinpath(@__DIR__,"..","fixtures","brep_occ_nurbs_bump_plate.step");fill=false)
    @test surface isa Tessella.Mesh && validate(surface).ok
    @test Tessella.MeshTypes.nnodes(surface)==85 && Tessella.MeshTypes.ntris(surface)==166
    @test vec(minimum(surface.coords,dims=2))≈[0.,0.,0.] atol=1e-12
    @test vec(maximum(surface.coords,dims=2))≈[2.,1.,1.125] atol=1e-12
end
let surface=import_step(joinpath(@__DIR__,"..","fixtures","brep_occ_nurbs_pipe.step");fill=false)
    @test surface isa Tessella.Mesh && validate(surface).ok
    @test Tessella.MeshTypes.nnodes(surface)==112 && Tessella.MeshTypes.ntris(surface)==220
end
let surface=import_step(joinpath(@__DIR__,"..","fixtures","brep_occ_nurbs_pillow.step");fill=false)
    @test surface isa Tessella.Mesh && validate(surface).ok
    @test Tessella.MeshTypes.nnodes(surface)==130 && Tessella.MeshTypes.ntris(surface)==256
end
# Full pillow recovery stays in geometry/brep_nurbs_trim_test.jl (opt-in).

# A 2-D B-spline pcurve was taken as written: eight knots for a quadratic
# with three poles made the de Boor evaluation read past the pole array
# (under `@inbounds`). It is checked like a 3-D `NURBSCurve` now.
let B=Tessella.BRep,
    src=read(joinpath(@__DIR__,"..","fixtures","brep_occ_nurbs_pcurve_plate.step"),String),
    old="#80 = B_SPLINE_CURVE_WITH_KNOTS('',2,(#77,#78,#79),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.);"
    @test occursin(old,src)
    ents=B.parse_step_entities(src)
    @test B._pcurve2d_curve(ents,ents[93],"test").degree==2
    bad=B.parse_step_entities(replace(src,old=>replace(old,"(3,3),(0.,1.)"=>"(4,4),(0.,1.)")))
    @test_throws ArgumentError B._pcurve2d_curve(bad,bad[93],"test")
end
end
