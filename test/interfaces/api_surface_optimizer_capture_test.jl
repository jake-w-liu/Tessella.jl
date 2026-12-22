module SurfaceOptimizerCaptureChecks
using Test,Tessella
const A=Tessella.API
call(f,args...;kwargs...)=Base.invokelatest(f,args...;kwargs...)


function _fixture()
    call(A.initialize)
    call(A.option,"General.Terminal",0)
    for (tag,point) in enumerate(((0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(0.,1.,0.)))
        call(A.model.add_point,point...;tag)
    end
    for tag in 1:4;call(A.model.add_line,tag,mod1(tag+1,4);tag);end
    call(A.model.add_curve_loop,collect(1:4);tag=1)
    call(A.model.add_plane_surface,[1];tag=1)
    coords=[0. 1. 1. 0. .35;0. 0. 1. 1. .4;0. 0. 0. 0. 0.]
    flat=call(A.model.get_parametrization,2,1,vec(coords))
    parameters=[collect(reshape(flat,2,:)[:,i]) for i in 1:5]
    cells=[(:tri,Int32[1,2,5]),(:tri,Int32[2,3,5]),
           (:tri,Int32[3,4,5]),(:tri,Int32[4,1,5])]
    return coords,parameters,cells,A.CURRENT[]
end

@testset "Surface optimizer preserves boundary and CAD coordinates" begin
    coords,parameters,cells,model=_fixture()
    try
        original=copy(coords)
        uv_for=node->parameters[node]
        trial=call(A.model.get_parametrization,2,1,[.5,.5,0.])
        star=call(A._surface_star!,A._SurfaceStarCell[],coords,uv_for,5,collect(1:4),cells)
        state=call(A._surface_star_state,star,(parameters[5]...,),(coords[:,5]...,))
        point=call(A._surface_optimize_lift,model,1,trial)
        @test call(A._surface_star_accepts,state,call(A._surface_star_state,star,(trial...,),point))
        @test coords==original
        for stored in (true,false)
            coords.=original
            lookup=stored ? uv_for : node->node==5 ? nothing : parameters[node]
            result=call(A._surface_relocate_vertex!,coords,lookup,5,collect(1:4),cells,model,1)
            @test stored ? result isa Vector{Float64} : result===true
            @test coords[:,1:4]==original[:,1:4]
            @test all(isfinite,coords[:,5])
            @test coords[3,5]==0.
            @test 0. <= coords[1,5] <= 1. && 0. <= coords[2,5] <= 1.
            if stored
                @test call(A.model.get_value,2,1,result)==coords[:,5]
            end
        end
    finally
        call(A.finalize)
    end
end

# Nodes and elements given through the API, on the CAD square and on a discrete
# surface, are optimized and numbered with the rest of the mesh. The positions
# and tags are those of Gmsh 4.15.2.
@testset "Surface optimizers take a mesh given through the API" begin
    gmsh=Tessella.gmsh
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal",0)
        for (method,centre) in (("Laplace2D",[.5,.5,0]),("Relocate2D",[11/15,.7,0]))
            gmsh.clear();gmsh.model.add("r")
            gmsh.model.occ.addRectangle(0,0,0,1,1);gmsh.model.occ.synchronize()
            mesh=gmsh.model.mesh
            for (tag,x) in ((10,[0,0,0]),(20,[1,0,0]),(30,[1,1,0]),(40,[0,1,0]))
                mesh.addNodes(0,tag÷10,[tag],x)
            end
            mesh.addNodes(2,1,[50],[.7,.6,0],[.7,.6])
            for t in 1:4
                mesh.addElements(0,t,[15],[[100+t]],[[10t]])
                mesh.addElements(1,t,[1],[[200+t]],[[10t,10mod1(t+1,4)]])
            end
            mesh.addElements(2,1,[2],[[311,312,313,314]],[[10,20,50,20,30,50,30,40,50,40,10,50]])
            gmsh.model.addDiscreteEntity(2,9)
            mesh.addNodes(2,9,[101,102,103],[2,0,0,3,0,0,2,1,0])
            mesh.addElements(2,9,[2],[[401]],[[101,102,103]])
            mesh.optimize(method)
            tags,x,_=mesh.getNodes()
            @test tags==1:8
            @test x[13:15]≈centre atol=1e-9
            @test x[[1:12;16:24]]==[0,0,0,1,0,0,1,1,0,0,1,0,2,0,0,3,0,0,2,1,0]
            @test mesh.getElements(2)[2]==[9:13]
        end
    finally
        gmsh.finalize()
    end
end

# A node in a star of triangles or quadrangles, some of them folded over in
# (u,v): the first corner of every cell is the node. Each trial position is
# compared with the last accepted one, not with the first. The parameters
# after one pass are those of Gmsh 4.15.2.
@testset "Surface optimizers unfold the cells of a node" begin
    gmsh=Tessella.gmsh
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal",0)
        triangles=[.5,.48, .76,.56, .56,.82, .33,.68, .33,.43, .56,.05]
        quadrangles=[2.04,.96, 2.2,.55, 2.42,.31, 3.3,.34, 3.7,.46, 3,.79,
                     2.14,.38, 2.88,.07, 3.88,.32, 3.56,.8, 2.32,.9]
        for (cylinder,uv,corners,smoothed) in (
                (false,triangles,3,[.508,.508, .76,.56, .5500388727,.7335082604,
                    .3783526327,.6352366692, .33,.43, .5404761905,.370952381]),
                (true,quadrangles,4,[2.8030724534,.473300011, 2.3508241426,.6051109807,
                    2.526869119,.3051195468, 3.3,.34, 3.4932898992,.5637013885,
                    2.9337591457,.7312944417, 2.2129844353,.4077458964,
                    2.8881180347,.1357169769, 3.5452455181,.4263300849,
                    3.4278653214,.7088224914, 2.4901831504,.7214373214]))
            gmsh.clear();gmsh.model.add("s")
            cylinder ? gmsh.model.occ.addCylinder(0,0,0,0,0,1,.5) :
                gmsh.model.occ.addRectangle(0,0,0,1,1)
            gmsh.model.occ.synchronize()
            nodes=length(uv)÷2;ring=(nodes-1)÷(corners-2);next(i)=2+mod(i,ring)
            gmsh.model.mesh.addNodes(2,1,1:nodes,gmsh.model.getValue(2,1,uv),uv)
            gmsh.model.mesh.addElements(2,1,[corners-1],[1:ring],[corners==3 ?
                [n for i in 1:ring for n in (1,1+i,next(i))] :
                [n for i in 1:ring for n in (1,1+i,1+ring+i,next(i))]])
            gmsh.model.mesh.optimize("Laplace2D")
            _,x,parameters=gmsh.model.mesh.getNodes(2,1)
            @test parameters≈smoothed atol=1e-9
            @test x≈gmsh.model.getValue(2,1,parameters)
        end
    finally
        gmsh.finalize()
    end
end

# A discrete surface without a parametrization keeps its nodes, as in Gmsh. It
# is left out as a whole: evaluating each node took a table of all of them.
@testset "Surface optimizers leave a discrete surface at once" begin
    gmsh=Tessella.gmsh
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal",0)
        gmsh.model.add("grid");gmsh.model.addDiscreteEntity(2,1)
        n=30;node(i,j)=1+i+(n+1)*j
        mesh=gmsh.model.mesh
        mesh.addNodes(2,1,1:(n+1)^2,Float64[c for j in 0:n for i in 0:n for c in (i,j,sin(i+2j)/4)])
        mesh.addElements(2,1,[2],[1:2n^2],[[k for j in 0:n-1 for i in 0:n-1 for k in
            (node(i,j),node(i+1,j),node(i,j+1),node(i+1,j),node(i+1,j+1),node(i,j+1))]])
        for method in ("Laplace2D","Relocate2D")
            before=mesh.getNodes()[2]
            mesh.optimize(method)
            @test mesh.getNodes()[2]==before
            @test (@allocated mesh.optimize(method))<2^22
        end
    finally
        gmsh.finalize()
    end
end
end
