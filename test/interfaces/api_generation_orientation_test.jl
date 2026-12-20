module APIGenerationOrientationTest
using Test, Tessella
const G = Tessella.gmsh

function square()
    geo = G.model.geo
    points = [geo.addPoint(x,y,0,0.5) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
    edges = [geo.addLine(points[i],points[mod1(i+1,4)]) for i in 1:4]
    face = geo.addPlaneSurface([geo.addCurveLoop(edges)])
    geo.synchronize()
    return first(edges),face
end

@testset "Generation orients new and retained Curve and Surface cells" begin
    mesh = G.model.mesh
    for stages in ((2,3,3),(3,3,3),(1,2,3),(2,2,3))
        G.initialize()
        try
            G.option.setNumber("General.Terminal",0)
            line,face = square()
            mesh.setReverse(1,line)
            for (step,d) in enumerate(stages)
                mesh.generate(d)
                pairs = reshape(only(mesh.getElements(1,line)[3]),2,:)
                # Gmsh 4.15.2 reverses the current lines once per call,
                # including generate(3) on this surface-only model.
                @test size(pairs,2)==2
                @test all(eachcol(pairs)) do edge
                    a,b = (mesh.getNode(n)[1][1] for n in edge)
                    isodd(step) ? a>b : a<b
                end
            end
            initial = reshape(only(mesh.getElements(2,face)[3]),3,:)
            @test !isempty(initial)
            for flip in (true,true,false)
                mesh.setReverse(2,face,flip)
                mesh.generate(3)
                current = reshape(only(mesh.getElements(2,face)[3]),3,:)
                @test current==(flip ? initial[[1,3,2],:] : initial)
            end
        finally
            G.finalize()
        end
    end
end

@testset "Explicit reversal changes the orientation of a retained face" begin
    mesh=G.model.mesh
    for which in (:all,:first,:second)
        G.initialize()
        try
            G.option.setNumber("General.Terminal",0)
            G.option.setNumber("Mesh.MeshOnlyEmpty",1)
            _,face=square()
            mesh.generate(2)
            mesh.setReverse(2,face)
            mesh.generate(3)
            tags=only(mesh.getElements(2,face)[2])
            if which===:all
                mesh.reverse([(2,face)])
            else
                mesh.reverseElements([tags[which===:first ? 1 : 2]])
            end
            before=reshape(only(mesh.getElements(2,face)[3]),3,:)
            mesh.generate(3)
            after=reshape(only(mesh.getElements(2,face)[3]),3,:)
            # Gmsh uses the first surface element to decide whether to
            # reverse the entire face relative to its CAD normal.
            @test after==(which===:second ? before : before[[1,3,2],:])
            mesh.setReverse(2,face,false)
            mesh.generate(3)
            @test reshape(only(mesh.getElements(2,face)[3]),3,:)==after[[1,3,2],:]
        finally
            G.finalize()
        end
    end
end
end
