# `plugin` module UI01: CutSphere sphere-levelset sections, Warp coordinate
# displacement, MathEval per-node expression evaluation and Scal2Vec scalar
# packing on small list/model view fixtures.
module PluginComputeChecks
using Test, Tessella
const A=Tessella.API

function _errtext(f)
    try
        f()
    catch err
        return sprint(showerror,err)
    end
    return ""
end

@testset "CutSphere plugin" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        latest()=last(A.view.get_tags())

        # One scalar tetrahedron (0,0,0),(1,0,0),(0,1,0),(0,0,1), values
        # 0,10,20,30. The r=0.5 sphere at the origin cuts the three edges
        # leaving node 1 at t = 0.25 -> points (0.25,0,0),(0,0.25,0),
        # (0,0,0.25) and one ST record; values interpolate to
        # (2.5, 5, 7.5) in angle order.
        tet=A.view.add("tet")
        A.view.add_list_data(tet,"SS",1,
            [0.,1.,0.,0., 0.,0.,1.,0., 0.,0.,0.,1., 0.,10.,20.,30.])
        for (opt,v) in (("Xc",0.0),("Yc",0.0),("Zc",0.0),("R",0.5),
                        ("View",Float64(tet)))
            A.plugin.set_number("CutSphere",opt,v)
        end
        A.plugin.run("CutSphere")
        types,data=A.view.get_list_data(latest())
        @test types==["ST"]
        rec=data[1]
        @test length(rec)==3*3+3
        pts=[(rec[node+1],rec[3+node+1],rec[6+node+1]) for node in 0:2]
        @test sort!([collect(p) for p in pts])≈
            sort!([[0.25,0.,0.],[0.,0.25,0.],[0.,0.,0.25]])
        @test sort(rec[10:12])≈[2.5,5.0,7.5]
        # Upstream faces the section's normal along the outward radial
        # direction (away from the sphere centre at the origin here), which
        # the (p2-p1)x(p3-p1) winding measures directly.
        e1=(pts[2][1]-pts[1][1],pts[2][2]-pts[1][2],pts[2][3]-pts[1][3])
        e2=(pts[3][1]-pts[1][1],pts[3][2]-pts[1][2],pts[3][3]-pts[1][3])
        n=(e1[2]*e2[3]-e1[3]*e2[2],e1[3]*e2[1]-e1[1]*e2[3],
           e1[1]*e2[2]-e1[2]*e2[1])
        @test n[1]+n[2]+n[3]>0

        # A line through a unit sphere emits one scalar point at the linear
        # interpolation position t = 0.25 -> (0.5,0,0), value 1.5.
        lin=A.view.add("lin")
        A.view.add_list_data(lin,"SL",1,[0.,2., 0.,0., 0.,0., 1.,3.])
        A.plugin.set_number("CutSphere","R",1.0)
        A.plugin.set_number("CutSphere","View",A.view.get_index(lin))
        A.plugin.run("CutSphere")
        types,data=A.view.get_list_data(latest())
        @test types==["SP"]
        @test data[1]≈[0.5,0.0,0.0,1.5]

        # A triangle entirely inside the sphere cuts nothing: the emitted
        # view stays empty.
        tri=A.view.add("tri")
        A.view.add_list_data(tri,"ST",1,
            [0.,0.1,0., 0.,0.,0.1, 0.,0.,0., 1.,2.,3.])
        A.plugin.set_number("CutSphere","View",A.view.get_index(tri))
        A.plugin.run("CutSphere")
        types,_=A.view.get_list_data(latest())
        @test isempty(types)

        # ExtractVolume=-1 keeps elements fully inside; +1 keeps outside.
        A.plugin.set_number("CutSphere","View",A.view.get_index(tri))
        A.plugin.set_number("CutSphere","ExtractVolume",-1)
        A.plugin.run("CutSphere")
        types,data=A.view.get_list_data(latest())
        @test types==["ST"]
        @test data[1][10:12]≈[1.,2.,3.]
        A.plugin.set_number("CutSphere","ExtractVolume",1)
        A.plugin.run("CutSphere")
        types,_=A.view.get_list_data(latest())
        @test isempty(types)
        A.plugin.set_number("CutSphere","ExtractVolume",0)

        # A tet with two steps: section values interpolate per step (back to
        # the r = 0.5 sphere).
        tet2=A.view.add("tet2")
        A.view.add_list_data(tet2,"SS",1,
            [0.,1.,0.,0., 0.,0.,1.,0., 0.,0.,0.,1.,
             0.,10.,20.,30., 0.,20.,40.,60.])
        A.plugin.set_number("CutSphere","R",0.5)
        A.plugin.set_number("CutSphere","View",A.view.get_index(tet2))
        A.plugin.run("CutSphere")
        types,data=A.view.get_list_data(latest())
        @test types==["ST"]
        rec=data[1]
        @test length(rec)==9+6
        @test sort(rec[10:12])≈[2.5,5.0,7.5]
        @test sort(rec[13:15])≈[5.0,10.0,15.0]
    finally
        A.finalize()
    end
end

@testset "Warp plugin" begin
    A.initialize()
    try
        A.option("General.Terminal",0)

        # Scalar triangle with both View and OtherView < 0: the smoothed
        # surface normal (0,0,1) times each node's value displaces z by the
        # node value.
        tri=A.view.add("warped")
        A.view.add_list_data(tri,"ST",1,
            [0.,1.,0., 0.,0.,1., 0.,0.,0., 1.,3.,5.])
        A.plugin.run("Warp")
        _,data=A.view.get_list_data(tri)
        @test data[1]≈[0.,1.,0., 0.,0.,1., 1.,3.,5., 1.,3.,5.]

        # A vector view warped by itself (View >= 0, OtherView < 0): each
        # node translates by its own vector at TimeStep, scaled by Factor.
        vec=A.view.add("vec")
        A.view.add_list_data(vec,"VT",1,
            [0.,1.,0., 0.,0.,1., 0.,0.,0.,
             1.,0.,0., 0.,1.,0., 0.,0.,1.])
        A.plugin.set_number("Warp","Factor",2.0)
        A.plugin.set_number("Warp","View",A.view.get_index(vec))
        A.plugin.run("Warp")
        _,data=A.view.get_list_data(vec)
        @test data[1]≈[2.,1.,0., 0.,2.,1., 0.,0.,2.,
                       1.,0.,0., 0.,1.,0., 0.,0.,1.]
        A.plugin.set_number("Warp","Factor",1.0)

        # A scalar view warped by a separate same-shape vector view.
        target=A.view.add("target")
        A.view.add_list_data(target,"ST",1,
            [0.,1.,0., 0.,0.,1., 0.,0.,0., 1.,3.,5.])
        field=A.view.add("field")
        A.view.add_list_data(field,"VT",1,
            [0.,1.,0., 0.,0.,1., 0.,0.,0.,
             1.,0.,0., 0.,1.,0., 0.,0.,1.])
        A.plugin.set_number("Warp","View",A.view.get_index(target))
        A.plugin.set_number("Warp","OtherView",A.view.get_index(field))
        A.plugin.run("Warp")
        _,data=A.view.get_list_data(target)
        @test data[1]≈[1.,1.,0., 0.,1.,1., 0.,0.,1., 1.,3.,5.]

        # TimeStep selects which step of OtherView supplies the field;
        # element coordinates still move once per target step.
        field2=A.view.add("field2")
        A.view.add_list_data(field2,"VT",1,
            [0.,1.,0., 0.,0.,1., 0.,0.,0.,
             1.,0.,0., 0.,0.,0., 0.,0.,0., 0.,1.,0., 0.,0.,0., 0.,0.,0.])
        target2=A.view.add("target2")
        A.view.add_list_data(target2,"ST",1,
            [0.,1.,0., 0.,0.,1., 0.,0.,0., 1.,3.,5.])
        A.plugin.set_number("Warp","View",A.view.get_index(target2))
        A.plugin.set_number("Warp","OtherView",A.view.get_index(field2))
        A.plugin.set_number("Warp","TimeStep",1)
        A.plugin.run("Warp")
        _,data=A.view.get_list_data(target2)
        @test data[1]≈[0.,1.,0., 1.,0.,1., 0.,0.,0., 1.,3.,5.]
        A.plugin.set_number("Warp","TimeStep",0)

        # A mismatched element count logs "Incompatible views" and leaves
        # the target unchanged. Upstream `Msg::Error` returns without
        # throwing only when `General.AbortOnError` is 0.
        A.option("General.AbortOnError",0)
        other=A.view.add("other")
        A.view.add_list_data(other,"VT",2,
            [0.,1.,0., 0.,0.,1., 0.,0.,0., 0.,1.,0., 0.,0.,1., 0.,0.,0.,
             0.,1.,0., 0.,0.,1., 0.,0.,0., 0.,1.,0., 0.,0.,1., 0.,0.,0.])
        target3=A.view.add("target3")
        A.view.add_list_data(target3,"ST",1,
            [0.,1.,0., 0.,0.,1., 0.,0.,0., 1.,3.,5.])
        A.plugin.set_number("Warp","View",A.view.get_index(target3))
        A.plugin.set_number("Warp","OtherView",A.view.get_index(other))
        A.plugin.run("Warp")
        @test A.logger.get_last_error()=="Incompatible views"
        _,data=A.view.get_list_data(target3)
        @test data[1]≈[0.,1.,0., 0.,0.,1., 0.,0.,0., 1.,3.,5.]

        # Invalid TimeStep (past OtherView's step count) also aborts
        # without touching the view.
        A.plugin.set_number("Warp","OtherView",A.view.get_index(field))
        A.plugin.set_number("Warp","TimeStep",4)
        A.plugin.run("Warp")
        _,data=A.view.get_list_data(target3)
        @test data[1]≈[0.,1.,0., 0.,0.,1., 0.,0.,0., 1.,3.,5.]
        A.plugin.set_number("Warp","TimeStep",0)

        # Fractional and out-of-range OtherView indices throw.
        A.plugin.set_number("Warp","OtherView",2.5)
        @test occursin("OtherView index must be an integer",
            _errtext(()->A.plugin.run("Warp")))
        A.plugin.set_number("Warp","OtherView",99)
        @test occursin("View[99] does not exist",
            _errtext(()->A.plugin.run("Warp")))
    finally
        A.finalize()
    end
end

@testset "MathEval plugin" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        latest()=last(A.view.get_tags())

        # Scalar triangle: v0*2 doubles each node value.
        tri=A.view.add("tri")
        A.view.add_list_data(tri,"ST",1,
            [0.,1.,0., 0.,0.,1., 0.,0.,0., 1.,3.,5.])
        A.plugin.set_string("MathEval","Expression0","v0*2")
        A.plugin.set_number("MathEval","View",A.view.get_index(tri))
        A.plugin.run("MathEval")
        types,data=A.view.get_list_data(latest())
        @test types==["ST"]
        @test data[1][10:12]≈[2.,6.,10.]

        # Coordinate variables evaluate per node.
        A.plugin.set_string("MathEval","Expression0","x+2*y")
        A.plugin.run("MathEval")
        _,data=A.view.get_list_data(latest())
        @test data[1][10:12]≈[0.,1.,2.]

        # Default expression on vector data: the Euclidean norm of each
        # node's (v0,v1,v2) -> scalar record.
        vec=A.view.add("vec")
        A.view.add_list_data(vec,"VT",1,
            [0.,1.,0., 0.,0.,1., 0.,0.,0.,
             3.,0.,0., 0.,4.,0., 0.,0.,12.])
        for i in 0:8
            A.plugin.set_string("MathEval","Expression$i","")
        end
        A.plugin.set_string("MathEval","Expression0",
                            "Sqrt(v0^2+v1^2+v2^2)")
        A.plugin.set_number("MathEval","View",A.view.get_index(vec))
        A.plugin.run("MathEval")
        types,data=A.view.get_list_data(latest())
        @test types==["ST"]
        @test data[1][10:12]≈[3.,4.,12.]

        # Expression1/2 -> a 3-component record; missing expressions are 0.
        A.plugin.set_string("MathEval","Expression0","v0")
        A.plugin.set_string("MathEval","Expression1","x")
        A.plugin.set_string("MathEval","Expression2","v0+v1")
        A.plugin.run("MathEval")
        types,data=A.view.get_list_data(latest())
        @test types==["VT"]
        @test data[1][10:18]≈[3.,0.,3., 0.,1.,4., 0.,0.,0.]

        # Expression3..8 -> a 9-component tensor record padded with zeros.
        for i in 1:3
            A.plugin.set_string("MathEval","Expression$i","")
        end
        A.plugin.set_string("MathEval","Expression0","v0")
        A.plugin.set_string("MathEval","Expression3","v1")
        A.plugin.set_string("MathEval","Expression8","v2")
        A.plugin.run("MathEval")
        types,data=A.view.get_list_data(latest())
        @test types==["TT"]
        @test data[1][10:36]≈[3.,0.,0.,0.,0.,0.,0.,0.,0.,
                              0.,0.,0.,4.,0.,0.,0.,0.,0.,
                              0.,0.,0.,0.,0.,0.,0.,0.,12.]

        # w-variables read OtherView at the same (element,node,step) slot
        # when grids match.
        other=A.view.add("other")
        A.view.add_list_data(other,"ST",1,
            [0.,1.,0., 0.,0.,1., 0.,0.,0., 10.,20.,30.])
        for i in 0:8
            A.plugin.set_string("MathEval","Expression$i","")
        end
        A.plugin.set_string("MathEval","Expression0","v0+w0")
        A.plugin.set_number("MathEval","View",A.view.get_index(tri))
        A.plugin.set_number("MathEval","OtherView",A.view.get_index(other))
        A.plugin.run("MathEval")
        types,data=A.view.get_list_data(latest())
        @test types==["ST"]
        @test data[1][10:12]≈[11.,23.,35.]

        # ForceInterpolation evaluates w through the containing element
        # instead — node coordinates coincide here, so the result matches.
        A.plugin.set_number("MathEval","ForceInterpolation",1)
        A.plugin.run("MathEval")
        _,data=A.view.get_list_data(latest())
        @test data[1][10:12]≈[11.,23.,35.]

        # Dimension > 0 restricts the interpolation search to that element
        # dimension: no line records exist in `other`, so w stays 0.
        A.plugin.set_string("MathEval","Expression0","w0")
        A.plugin.set_number("MathEval","Dimension",1)
        A.plugin.run("MathEval")
        _,data=A.view.get_list_data(latest())
        @test data[1][10:12]≈[0.,0.,0.]
        A.plugin.set_number("MathEval","Dimension",-1)
        A.plugin.set_number("MathEval","ForceInterpolation",0)
        A.plugin.set_string("MathEval","Expression0","v0+w0")

        # Two steps: TimeStep=-1 emits both, TimeStep=1 emits only step 1.
        tri2=A.view.add("tri2")
        A.view.add_list_data(tri2,"ST",1,
            [0.,1.,0., 0.,0.,1., 0.,0.,0., 1.,3.,5., 2.,4.,6.])
        A.plugin.set_string("MathEval","Expression0","v0*10")
        A.plugin.set_number("MathEval","View",A.view.get_index(tri2))
        A.plugin.set_number("MathEval","OtherView",-1)
        A.plugin.run("MathEval")
        _,data=A.view.get_list_data(latest())
        @test data[1][10:15]≈[10.,30.,50.,20.,40.,60.]
        A.plugin.set_number("MathEval","TimeStep",1)
        A.plugin.run("MathEval")
        _,data=A.view.get_list_data(latest())
        @test data[1][10:12]≈[20.,40.,60.]
        A.plugin.set_number("MathEval","TimeStep",-1)

        # PhysicalGroup > 0 on a list view (no entity tags) drops all
        # elements like the upstream entity-less `ge` path.
        A.plugin.set_number("MathEval","PhysicalGroup",2)
        A.plugin.run("MathEval")
        types,_=A.view.get_list_data(latest())
        @test isempty(types)
        A.plugin.set_number("MathEval","PhysicalGroup",-1)

        # Unknown identifiers and malformed expressions raise ArgumentError.
        A.plugin.set_string("MathEval","Expression0","v9")
        @test occursin("unknown identifier",_errtext(()->A.plugin.run("MathEval")))
        A.plugin.set_string("MathEval","Expression0","v0+*")
        @test_throws ArgumentError A.plugin.run("MathEval")
        A.plugin.set_string("MathEval","Expression0","F2")
        @test occursin("unknown identifier",_errtext(()->A.plugin.run("MathEval")))
    finally
        A.finalize()
    end
end

@testset "Scal2Vec plugin" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        latest()=last(A.view.get_tags())

        coords=[0.,1.,0., 0.,0.,1., 0.,0.,0.]
        vx=A.view.add("vx")
        A.view.add_list_data(vx,"ST",1,[coords;[1.,3.,5.]])
        vy=A.view.add("vy")
        A.view.add_list_data(vy,"ST",1,[coords;[10.,30.,50.]])
        vz=A.view.add("vz")
        A.view.add_list_data(vz,"ST",1,[coords;[100.,300.,500.]])

        # Three scalar views pack into one vector record.
        A.plugin.set_number("Scal2Vec","ViewX",A.view.get_index(vx))
        A.plugin.set_number("Scal2Vec","ViewY",A.view.get_index(vy))
        A.plugin.set_number("Scal2Vec","ViewZ",A.view.get_index(vz))
        A.plugin.set_string("Scal2Vec","NameNewView","packed")
        A.plugin.run("Scal2Vec")
        tag=latest()
        types,data=A.view.get_list_data(tag)
        @test types==["VT"]
        @test data[1]≈[coords;[1.,10.,100.,3.,30.,300.,5.,50.,500.]]
        @test A.view.get_string(tag,"Name")=="packed"

        # Unset components emit zeros; the first set view is the reference.
        A.plugin.set_number("Scal2Vec","ViewY",-1)
        A.plugin.set_number("Scal2Vec","ViewZ",-1)
        A.plugin.run("Scal2Vec")
        types,data=A.view.get_list_data(latest())
        @test types==["VT"]
        @test data[1]≈[coords;[1.,0.,0.,3.,0.,0.,5.,0.,0.]]

        # Two steps in the reference pack both steps.
        vx2=A.view.add("vx2")
        A.view.add_list_data(vx2,"ST",1,[coords;[1.,3.,5.,2.,4.,6.]])
        A.plugin.set_number("Scal2Vec","ViewX",A.view.get_index(vx2))
        A.plugin.run("Scal2Vec")
        _,data=A.view.get_list_data(latest())
        @test data[1][10:18]≈[1.,0.,0.,3.,0.,0.,5.,0.,0.]
        @test data[1][19:27]≈[2.,0.,0.,4.,0.,0.,6.,0.,0.]

        # No view selected -> upstream "could not find any view" failure.
        A.plugin.set_number("Scal2Vec","ViewX",-1)
        @test occursin("could not find any view",
            _errtext(()->A.plugin.run("Scal2Vec")))
        A.plugin.set_number("Scal2Vec","ViewX",88)
        @test occursin("View[88] does not exist",
            _errtext(()->A.plugin.run("Scal2Vec")))

        # A component view with fewer elements than the reference is a
        # structural mismatch (upstream would read out-of-range), not a
        # silent zero-fill.
        small=A.view.add("small")
        A.view.add_list_data(small,"ST",1,[coords;[2.,4.,6.]])
        big=A.view.add("big")
        A.view.add_list_data(big,"ST",2,
            [coords;[1.,3.,5.];coords;[2.,4.,6.]])
        A.plugin.set_number("Scal2Vec","ViewX",A.view.get_index(big))
        A.plugin.set_number("Scal2Vec","ViewY",A.view.get_index(small))
        @test occursin("incompatible element structure",
            _errtext(()->A.plugin.run("Scal2Vec")))
    finally
        A.finalize()
    end
end

@testset "MathEval and Scal2Vec on model data" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.model.add("box")
        A.model.add_box(0,0,0,1,1,1;tag=1)
        A.option("Mesh.MeshSizeMin",1.0)
        A.option("Mesh.MeshSizeMax",1.0)
        A.mesh.generate(2)
        node_ids,node_xyz,_=A.mesh.get_nodes()
        @test !isempty(node_ids)
        latest()=last(A.view.get_tags())

        # NodeData u = x+y+z evaluated through MathEval into a list view:
        # per element node, result = v0 (same data) so records echo x+y+z.
        field=A.view.add("modeldata")
        rows=[[node_xyz[3(i-1)+1]+node_xyz[3(i-1)+2]+node_xyz[3(i-1)+3]]
              for (i,_) in enumerate(node_ids)]
        A.view.add_model_data(field,0,"box","NodeData",node_ids,rows)
        for i in 0:8
            A.plugin.set_string("MathEval","Expression$i","")
        end
        A.plugin.set_string("MathEval","Expression0","v0")
        A.plugin.set_number("MathEval","View",A.view.get_index(field))
        A.plugin.run("MathEval")
        types,data=A.view.get_list_data(latest())
        # The generated surface mesh may embed corner point elements.
        @test sort(types)==["SL","SP","ST"]
        block=Dict(type=>data[i] for (i,type) in enumerate(types))
        for (type,arity) in (("SL",2),("SP",1),("ST",3))
            vec=block[type];stride=3arity+arity
            for element in 0:(length(vec)÷stride)-1
                base=element*stride
                for node in 0:arity-1
                    x,y,z=vec[base+node+1],vec[base+arity+node+1],
                          vec[base+2arity+node+1]
                    @test vec[base+3arity+node+1]≈x+y+z atol=1e-10
                end
            end
        end

        # w-variables on a model view interpolate through the mesh locator
        # when OtherView is list-based (different grid -> probe path).
        probe_view=A.view.add("probe_src")
        A.view.add_list_data(probe_view,"ST",1,
            [0.,1.,0., 0.,0.,1., 0.,0.,0., 100.,100.,100.])
        A.plugin.set_string("MathEval","Expression0","w0")
        A.plugin.set_number("MathEval","OtherView",A.view.get_index(probe_view))
        A.plugin.run("MathEval")
        types,data=A.view.get_list_data(latest())
        @test !isempty(types)
        A.plugin.set_number("MathEval","OtherView",-1)
        A.plugin.set_string("MathEval","Expression0","v0")

        # Scal2Vec packs two NodeData model views into a vector list view.
        ex=A.view.add("mx")
        A.view.add_model_data(ex,0,"box","NodeData",node_ids,
                              [[node_xyz[3(i-1)+1]] for i in eachindex(node_ids)])
        ey=A.view.add("my")
        A.view.add_model_data(ey,0,"box","NodeData",node_ids,
                              [[node_xyz[3(i-1)+2]] for i in eachindex(node_ids)])
        A.plugin.set_number("Scal2Vec","ViewX",A.view.get_index(ex))
        A.plugin.set_number("Scal2Vec","ViewY",A.view.get_index(ey))
        A.plugin.set_number("Scal2Vec","ViewZ",-1)
        A.plugin.run("Scal2Vec")
        types,data=A.view.get_list_data(latest())
        @test sort(types)==["VL","VP","VT"]
        block=Dict(type=>data[i] for (i,type) in enumerate(types))
        for (type,arity) in (("VL",2),("VP",1),("VT",3))
            vec=block[type];stride=3arity+3arity
            for element in 0:(length(vec)÷stride)-1
                base=element*stride
                for node in 0:arity-1
                    x,y=vec[base+node+1],vec[base+arity+node+1]
                    g=vec[base+3arity+3node+1:base+3arity+3node+3]
                    @test g≈[x,y,0.0] atol=1e-10
                end
            end
        end

        # PhysicalGroup filters by the element's owning entity: assign a
        # physical group to one surface and check only its triangles pass.
        # (Adding the group invalidates the current model slot, so this runs
        # last on the view's captured slot.)
        surfaces=A.model.get_entities(2)
        A.model.add_physical_group(2,[surfaces[1][2]];tag=7)
        A.plugin.set_number("MathEval","PhysicalGroup",7)
        A.plugin.set_number("MathEval","View",A.view.get_index(field))
        A.plugin.run("MathEval")
        types,data=A.view.get_list_data(latest())
        @test !isempty(types)
        A.plugin.set_number("MathEval","PhysicalGroup",-1)
    finally
        A.finalize()
    end
end

# Expected values are Gmsh 4.15.2's unless a comment says otherwise.
@testset "Whole cells, thin cells and model data" begin
    f(x,y,z)=1+x+2y+3z
    record(xs,ys,zs,value)=Float64[xs;ys;zs;value.(xs,ys,zs)]
    hexahedron=([0,1,1,0,0,1,1,0],[0,0,1,1,0,0,1,1],[0,0,0,0,1,1,1,1])
    prism=([0,1,0,0,1,0],[0,0,1,0,0,1],[0,0,0,1,1,1])
    pyramid=([0,1,1,0,0],[0,0,1,1,0],[0,0,0,0,1])
    # The records of the view that `plugin` creates.
    function records(plugin,options...)
        foreach(option->A.plugin.set_number(plugin,option...),options)
        A.plugin.run(plugin)
        return Dict(zip(A.view.get_list_data(last(A.view.get_tags()))...))
    end
    A.initialize()
    try
        A.option("General.Terminal",0)
        # Volume, and integral of a linear function. Gmsh returns 1.58333 for
        # the latter on the prism; 1.75 is exact.
        for (type,cell,volume,integral) in (("SH",hexahedron,1,4),
                ("SI",prism,1/2,1.75),("SY",pyramid,1/3,23/24))
            A.view.add_list_data(A.view.add("one"),type,1,record(cell...,(x,y,z)->1))
            @test records("Integrate")["SP"]≈[.5,.5,.5,volume]
            A.view.add_list_data(A.view.add("linear"),type,1,record(cell...,f))
            @test records("Integrate")["SP"]≈[.5,.5,.5,integral]
        end
        # Trapezoidal rule in time; Gmsh leaves out the last interval (7.5).
        mktempdir() do directory
            path=joinpath(directory,"steps.pos")
            write(path,"View \"v\" { ST(0,0,0,1,0,0,0,1,0)" *
                "{1,1,1,2,2,2,4,4,4,7,7,7}; TIME{0,1,3,4}; };")
            A.merge(path)
        end
        @test records("Integrate","OverTime"=>0)["ST"]≈[0,1,0, 0,0,1, 0,0,0, 13,13,13]
        A.plugin.set_number("Integrate","OverTime",-1)

        # The gradient of a cell of height 1e-6 is exact.
        h=1e-6
        A.view.add_list_data(A.view.add("thin"),"ST",1,record([0,1,0],[0,0,h],[0,0,0],f))
        @test records("Gradient")["VT"][10:end]≈repeat([1,2,0],3) rtol=1e-9
        A.view.add_list_data(A.view.add("thin"),"SS",1,record([0,1,0,0],[0,0,1,0],[0,0,0,h],f))
        @test records("Gradient")["VS"][13:end]≈repeat([1,2,3],4) rtol=1e-9

        # Two separate cells of different type sampled at three points, of which
        # the middle one lies in neither.
        two=A.view.add("two")
        A.view.add_list_data(two,"SH",1,record(hexahedron...,f))
        A.view.add_list_data(two,"SS",1,record([2,3,2,2],[0,0,1,0],[0,0,0,1],f))
        @test records("CutGrid","X0"=>.25,"Y0"=>.25,"Z0"=>.25,"X1"=>2.25,"Y1"=>.25,
            "Z1"=>.25,"X2"=>.25,"Y2"=>.25,"Z2"=>.25,"NumPointsU"=>3,"NumPointsV"=>1,
            "ConnectPoints"=>0)["SP"]≈[.25,.25,.25,2.5, 1.25,.25,.25,0, 2.25,.25,.25,4.5]

        # Skin and ExtractElements read model data; MeshVolume every cell type.
        A.model.add("two");A.model.add_discrete_entity(3,1)
        coords=[0.,0,0, 1,0,0, 0,1,0, 0,0,1, 1,1,1]
        A.mesh.add_nodes(3,1,1:5,coords)
        A.mesh.add_elements_by_type(1,4,[11,12],[1,2,3,4, 2,3,4,5])
        A.view.add_model_data(A.view.add("model"),0,"two","NodeData",1:5,
            [[f(coords[3i+1:3i+3]...)-1] for i in 0:4])
        view=A.view.get_index(last(A.view.get_tags()))
        skin=records("Skin","View"=>view)
        @test collect(keys(skin))==["ST"] && length(skin["ST"])==6*12
        @test sort([sum(skin["ST"][12i+10:12i+12]) for i in 0:5])≈[3,4,5,9,10,11]
        @test records("ExtractElements","View"=>view,"MinVal"=>2,"MaxVal"=>10)["SS"]≈
            [1,0,0,1, 0,1,0,1, 0,0,1,1, 1,2,3,6]
        for (index,(type,cell)) in enumerate((5=>hexahedron,6=>prism,7=>pyramid))
            entity=A.model.add_discrete_entity(3,10+index);count=length(cell[1])
            nodes=100index .+ (1:count)
            A.mesh.add_nodes(3,entity,nodes,
                Float64[c for k in 1:count for c in (cell[1][k]+5index,cell[2][k],cell[3][k])])
            A.mesh.add_elements_by_type(entity,type,[100index],nodes)
            A.model.add_physical_group(3,[entity];tag=index)
            @test records("MeshVolume","Dimension"=>3,"PhysicalGroup"=>index)["SP"][4]≈
                (1,1/2,1/3)[index]
        end
    finally
        A.finalize()
    end
end

# Expected values: Gmsh 4.15.2, except where a comment says that it fails.
@testset "Two views: elements, data types and steps that belong together" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        G=Tessella.gmsh.view.option
        nodes=Dict('P'=>1,'L'=>2,'T'=>3,'Q'=>4,'S'=>4)
        # The values of a list view per element type, without the coordinates.
        function values(tag)
            types,data=A.view.get_list_data(tag);counts=Tessella.gmsh.view.getListData(tag)[2]
            return Dict(type=>vec(reshape(d,:,n)[3nodes[type[2]]+1:end,:]) for (type,n,d) in zip(types,counts,data))
        end
        times(tag)=[(G.setNumber(tag,"TimeStep",s);G.getNumber(tag,"Time")) for s in 0:Int(G.getNumber(tag,"NbTimeStep"))-1]
        function set(plugin,options...)
            for (key,value) in options
                value isa String ? A.plugin.set_string(plugin,key,value) : A.plugin.set_number(plugin,key,value)
            end
        end
        run(plugin,options...)=(set(plugin,options...);A.plugin.run(plugin);last(A.view.get_tags()))
        both="Expression0"=>"v0*1000+w0"

        # List data: the elements pair in the order of the types SL, ST, SS, not
        # in the order in which the types were added.
        tets=([0,1,0,0,0,0,1,0,0,0,0,1],[1,0,0,1,0,1,0,1,0,0,1,1])
        tris=([0,1,0,0,0,1,5,5,5],[1,0,1,0,1,1,5,5,5])
        function list(name,blocks...)
            tag=A.view.add(name)
            for (type,cells...) in blocks
                A.view.add_list_data(tag,type,length(cells),Float64[x for (c,v) in cells for x in [c;v]])
            end
            return tag
        end
        solid=("SS",(tets[1],1:4),(tets[2],12:15));flat=("ST",(tris[1],1:3),(tris[2],[12,14,13]))
        scalar()=list("scalar",solid,flat)
        first_view=scalar();vector=list("vector",
            ("VT",(tris[1],[1,0,0,2,0,0,3,0,0]),(tris[2],[12,0,0,14,0,0,13,0,0])),
            ("VS",(tets[1],[1,0,1,2,0,1,3,0,1,4,0,1]),(tets[2],[12,0,1,13,0,1,14,0,1,15,0,1])))
        swapped=list("swapped",flat,solid)
        @test A.view.get_list_data(swapped)==A.view.get_list_data(first_view)
        index=A.view.get_index
        paired=Dict("SS"=>[1001.,2002,3003,4004,12012,13013,14014,15015],"ST"=>[1001.,2002,3003,12012,14014,13013])
        for other in (vector,swapped)
            @test values(run("MathEval","View"=>index(first_view),"OtherView"=>index(other),both))==paired
            target=scalar();set("ModifyComponents","View"=>index(target),"OtherView"=>index(other),both)
            A.plugin.run("ModifyComponents")
            @test values(target)==paired
        end
        moved=scalar();set("Warp","View"=>index(moved),"OtherView"=>index(vector),"Factor"=>1);A.plugin.run("Warp")
        blocks=Dict(zip(A.view.get_list_data(moved)...))
        @test blocks["SS"][1:4]==[1,3,3,4] && blocks["SS"][17:20]==[13,13,14,16]
        @test blocks["ST"][1:3]==[1,3,3] && blocks["ST"][13:15]==[13,14,14]
        packed=run("Scal2Vec","ViewX"=>index(first_view),"ViewY"=>index(swapped),"ViewZ"=>-1)
        @test values(packed)["VT"]==[1,1,0,2,2,0,3,3,0,12,12,0,14,14,0,13,13,0]
        packed=run("Scal2Tens","View0"=>index(first_view),"View1"=>index(swapped))
        @test values(packed)["TT"][[1:2;10:11;28:29]]==[1,1,2,2,12,12]
        total=run("Summation","View 0"=>index(first_view),"View 1"=>index(swapped))
        @test values(total)==Dict("SS"=>[2.,4,6,8,24,26,28,30],"ST"=>[2.,4,6,24,28,26])

        # Model data: the elements pair by mesh element, whatever part of the
        # mesh the other view covers and whatever its data belongs to.
        A.model.add("cells");A.model.add_discrete_entity(3,1)
        A.mesh.add_nodes(3,1,1:5,[0.,0,0,1,0,0,0,1,0,0,0,1,1,1,1])
        A.mesh.add_elements_by_type(1,4,[11,12],[1,2,3,4,2,3,4,5])
        model(name,kind,tags,rows)=(tag=A.view.add(name);A.view.add_model_data(tag,0,name[1:5],kind,tags,rows);tag)
        full=model("cells full","ElementData",[11,12],[[1.],[2.]]);part=model("cells part","ElementData",[12],[[10.]])
        @test values(run("Scal2Vec","ViewX"=>index(part),"ViewY"=>index(full)))==Dict("VS"=>repeat([10.,2,0],4))
        @test values(run("MathEval","View"=>index(part),"OtherView"=>index(full),both))==Dict("SS"=>fill(10002.,4))
        # Gmsh fails in the other direction, where an element lacks a value.
        @test values(run("Summation","View 0"=>index(full),"View 1"=>index(part)))==Dict("SS"=>[1.,1,1,1,12,12,12,12])
        @test occursin("incompatible element structure",_errtext(()->run("Scal2Vec","ViewX"=>index(full),"ViewY"=>index(part))))
        A.model.add("sheet");A.model.add_discrete_entity(2,1)
        A.mesh.add_nodes(2,1,1:4,[0.,0,0,1,0,0,1,1,.2,0,1,0]);A.mesh.add_elements_by_type(1,2,[11,12],[1,2,3,1,3,4])
        kinds=Dict("NodeData"=>(1:4,[[1.],[2.],[3.],[4.]]),"ElementData"=>([11,12],[[1.],[2.]]),
            "ElementNodeData"=>([11,12],[[1.,2,3],[4.,5,6]]))
        for (target,source,expected) in (("NodeData","ElementData",[[1001],[2001],[3001],[4002]]),
                ("NodeData","ElementNodeData",[[1001],[2002],[3003],[4006]]),
                ("ElementNodeData","ElementData",[[1001,2001,3001],[4002,5002,6002]]),
                ("ElementNodeData","NodeData",[[1001,2002,3003],[4001,5003,6004]]),
                ("ElementData","NodeData",[[1001002003],[2001003004]])) # once per node, as in Gmsh
            tag=model("sheet a",target,deepcopy(kinds[target])...);other=model("sheet b",source,kinds[source]...)
            set("ModifyComponents","View"=>index(tag),"OtherView"=>index(other),both);A.plugin.run("ModifyComponents")
            @test Tessella.gmsh.view.getModelData(tag,0)[3]==expected
        end

        # Steps pair by number; list data with fewer steps repeats its first.
        A.model.add("chain");A.model.add_discrete_entity(1,1)
        A.mesh.add_nodes(1,1,1:2,[0.,0,0,1,0,0]);A.mesh.add_elements_by_type(1,1,[11],[1,2])
        function stepped(steps,values)
            tag=A.view.add("steps")
            for step in steps;A.view.add_model_data(tag,step,"chain","NodeData",1:2,[[v] for v in values(step)],step+.5);end
            return tag
        end
        line=[0.,1,0,0,0,0]
        one=list("one",("SL",(line,1:2)));three=list("three",("SL",(line,10:10:60)))
        for (a,b) in ((one,three),(three,one))
            total=run("Summation","View 0"=>index(a),"View 1"=>index(b))
            @test values(total)==Dict("SL"=>[11.,22,30,40,50,60]) && times(total)==0:2
        end
        for plugin in (("Scal2Vec","ViewX"=>index(three),"ViewY"=>index(one)),
                       ("Scal2Tens","NumberOfComponents"=>3,"View0"=>index(three),"View1"=>index(one)))
            @test values(run(plugin...))==Dict("VL"=>[10.,1,0,20,2,0,30,1,0,40,2,0,50,1,0,60,2,0])
        end
        level(step)=[100step+1.,100step+2.]
        gap=stepped((0,2),level);every=stepped(0:2,level)
        for (a,b) in ((gap,every),(every,gap))
            total=run("Summation","View 0"=>index(a),"View 1"=>index(b))
            @test values(total)==Dict("SL"=>[2.,4,101,102,402,404]) && times(total)==[.5,1.5,2.5]
        end
        packed=run("Scal2Vec","ViewX"=>index(gap),"ViewY"=>index(every))
        @test values(packed)==Dict("VL"=>[1.,1,0,2,2,0,201,201,0,202,202,0]) && times(packed)==[.5,2.5]
        @test values(run("MathEval","View"=>index(gap),"OtherView"=>index(every),"OtherTimeStep"=>-1,both))==
            Dict("SL"=>[1001.,2002,201201,202202])
        @test occursin("has no time step 1",_errtext(()->run("Scal2Vec","ViewX"=>index(every),"ViewY"=>index(gap))))
    finally
        A.finalize()
    end
end

@testset "Views with a step without data" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        G=Tessella.gmsh.view.option
        A.model.add("m");A.model.add_discrete_entity(1,1)
        A.mesh.add_nodes(1,1,1:2,[0.,0,0,1,0,0]);A.mesh.add_elements_by_type(1,1,[11],[1,2])
        gap=A.view.add("gap")
        for step in (0,2);A.view.add_model_data(gap,step,"m","NodeData",1:2,[[step+1.],[step+2.]],step+.5);end
        function run(plugin,options...)
            A.plugin.set_number(plugin,"View",0)
            for (key,value) in options
                value isa String ? A.plugin.set_string(plugin,key,value) : A.plugin.set_number(plugin,key,value)
            end
            A.plugin.run(plugin)
            return only.(A.view.get_list_data(last(A.view.get_tags())))
        end
        # The sampled and integrated values keep their step, and that step's time.
        @test run("Integrate")==("SP",[.5,0,0,1.5,0,3.5])
        tag=last(A.view.get_tags())
        @test [(G.setNumber(tag,"TimeStep",s);G.getNumber(tag,"Time")) for s in 0:2]==[.5,0,2.5]
        @test run("CutGrid","X0"=>.5,"X1"=>1,"X2"=>.5,"Y2"=>0,"NumPointsU"=>3,"NumPointsV"=>1)==
            ("SL",[.5,.75,0,0,0,0,1.5,1.75,0,0,3.5,3.75, .75,1,0,0,0,0,1.75,2,0,0,3.75,4])
        # `v` runs first through the points of a parametric cut.
        kind,data=run("CutParametric","X"=>"u+v/4","Y"=>"0","Z"=>"0","MaxU"=>.5,"MaxV"=>1,"NumPointsU"=>2,"NumPointsV"=>3)
        @test kind=="SP" && data==[c for x in (0,.125,.25,.5,.625,.75) for c in (x,0,0,1+x,0,3+x)]
        # Steps are named by number, also where an earlier one is empty.
        kind,data=run("HarmonicToTime","RealPart"=>0,"ImaginaryPart"=>2,"NumSteps"=>4)
        @test kind=="SL" && data≈[0,1,0,0,0,0,1,2,-3,-4,-1,-2,3,4]
        @test_throws ErrorException run("HarmonicToTime","ImaginaryPart"=>1)
        for (step,expected) in ((0,["SL"]),(1,String[]),(2,["SL"]))
            A.plugin.set_number("ExtractElements","View",0);A.plugin.set_number("ExtractElements","TimeStep",step)
            A.plugin.run("ExtractElements")
            @test A.view.get_list_data(last(A.view.get_tags()))[1]==expected
        end
        A.plugin.set_number("ExtractElements","TimeStep",3)
        @test_throws ErrorException A.plugin.run("ExtractElements")
        A.plugin.set_number("ModulusPhase","View",0);A.plugin.set_number("ModulusPhase","ImaginaryPart",2);A.plugin.run("ModulusPhase")
        @test only.(Tessella.gmsh.view.getModelData(gap,0)[3])≈[sqrt(10),sqrt(20)]
        @test only.(Tessella.gmsh.view.getModelData(gap,2)[3])≈[atan(3),atan(2)]
    finally
        A.finalize()
    end
end

end # module PluginComputeChecks
