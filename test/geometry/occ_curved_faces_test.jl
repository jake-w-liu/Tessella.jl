# Curved OpenCASCADE faces, alone and as the boundary of a solid: every kind of
# face with every 2-D and 3-D algorithm, poles, trims, recombination, smoothing
# and embedded entities.
module OCCCurvedFaces
using Test
using Tessella
using LinearAlgebra: cross, dot, norm
const M=Tessella.Model
const MT=Tessella.MeshTypes

_error(f)=try;f();nothing catch err;err end
_coord_bits(mesh,j)=ntuple(i->reinterpret(UInt64,mesh.coords[i,j]),3)
_coord_set(mesh)=Set(_coord_bits(mesh,j) for j in axes(mesh.coords,2))

function solid(add!,args...;options...)
    m=GeoModel()
    add!(m,Float64.(args)...;tag=1,options...)
    M._model_occ_synchronize!(m)
    return m
end
cylinder(;options...)=solid(M._model_occ_add_cylinder!,0,0,0,0,0,2,1;options...)
sphere(;options...)=solid(M._model_occ_add_sphere!,0,0,0,1;options...)
face(m,kind)=findfirst(==(kind),m.surface_types)

on_cylinder(p;atol=1e-9)=abs(hypot(p[1],p[2])-1)<=atol && -atol<=p[3]<=2+atol
on_sphere(p)=abs(norm(p)-1)<=1e-9

cells(mesh::MT.Mesh)=collect(eachcol(mesh.tris))
cells(mesh)=[cell for block in mesh.blocks for cell in eachcol(block.nodes)]
function edges(mesh)
    count=Dict{NTuple{2,Int32},Int}()
    for cell in cells(mesh),i in eachindex(cell)
        edge=minmax(cell[i],cell[mod1(i+1,length(cell))])
        count[edge]=get(count,edge,0)+1
    end
    return count
end
# Nodes of the edges with one cell, and the Euler characteristic.
rim(mesh)=unique(Iterators.flatten(e for (e,n) in edges(mesh) if n==1))
euler(mesh)=size(mesh.coords,2)-length(edges(mesh))+length(cells(mesh))
# Every corner of every cell turns the way of `outward` at the cell's middle.
function faces_outward(mesh,outward)
    at(i)=mesh.coords[:,i]
    all(cells(mesh)) do cell
        middle=sum(at,cell)/length(cell)
        all(eachindex(cell)) do i
            a,b,c=(at(cell[mod1(i+k,length(cell))]) for k in 0:2)
            dot(cross(b-a,c-a),outward(middle))>0
        end
    end
end

@testset "every kind of face with every algorithm" begin
    away(p)=p;radial(p)=[p[1],p[2],0.]
    ring(p)=(r=hypot(p[1],p[2]);[p[1]*(1-2/r),p[2]*(1-2/r),p[3]])
    nurbs=cylinder()
    M._model_occ_convert_to_nurbs!(nurbs,[(3,1)],"test")
    M._model_occ_synchronize!(nurbs)
    # kind, model, on the surface, outward, Euler characteristic, height of the rims
    for (kind,m,on,outward,chi,heights) in (
            (:cylinder,cylinder(),on_cylinder,radial,0,(0.,2.)),
            (:cylinder,nurbs,on_cylinder,radial,0,(0.,2.)),
            (:cylinder,cylinder(;angle=1.),on_cylinder,radial,1,nothing),
            (:cone,solid(M._model_occ_add_cone!,0,0,0,0,0,2,1,0),
                p->abs(hypot(p[1],p[2])-(1-p[3]/2))<1e-9,p->[p[1],p[2],hypot(p[1],p[2])/2],1,(0.,)),
            (:sphere,sphere(),on_sphere,away,2,()),
            (:sphere,sphere(;angle3=1.),on_sphere,away,1,nothing),
            (:torus,solid(M._model_occ_add_torus!,0,0,0,2,.5),
                p->abs(hypot(hypot(p[1],p[2])-2,p[3])-.5)<1e-9,ring,0,()))
        t=1
        poles=[m.points[m.curves[c][1]] for (c,k) in m.curve_types if k===:degenerate]
        nodes=Int[]
        for algorithm in (1,2,5,6,7,8)
            M.set_algorithm!(m,2,t,algorithm)
            mesh=M.mesh_model_surface(m,t)
            @test validate(mesh).ok && all(on,eachcol(mesh.coords))
            @test faces_outward(mesh,outward)
            @test euler(mesh)==chi && maximum(values(edges(mesh)))==2
            heights===nothing ||
                @test Set(mesh.coords[3,i] for i in rim(mesh))==Set(heights)
            @test all(p->count(==(p),Tuple.(eachcol(mesh.coords)))==1,poles)
            push!(nodes,size(mesh.coords,2))
        end
        # Automatic is MeshAdapt on a curved face, whatever the size field.
        @test nodes[1]==nodes[2]
        # The initial mesh has the nodes of the boundary alone; that of the cone is not
        # valid, and MeshAdapt takes over, as in Gmsh.
        M.set_algorithm!(m,2,t,3)
        if kind!==:sphere
            mesh=M.mesh_model_surface(m,t)
            @test validate(mesh).ok &&
                (kind===:cone ? size(mesh.coords,2)==nodes[1] : size(mesh.coords,2)<minimum(nodes))
        end
        for algorithm in (9,11)
            M.set_algorithm!(m,2,t,algorithm)
            err=_error(()->M.mesh_model_surface(m,t))
            @test err isa ArgumentError
            message=sprint(showerror,err)
            @test occursin("Surface[$t]",message) && occursin("not implemented",message)
        end
        # A pole has no line; every other Curve has.
        @test all(haskey(m.curve_params,c)==(k!==:degenerate) for (c,k) in m.curve_types
                  if c in keys(m.surface_geometry[t].pcurves))
    end
end

@testset "a face and its neighbour share the nodes of their Curve" begin
    m=cylinder()
    wall=M.mesh_model_surface(m,face(m,:cylinder));cap=M.mesh_model_surface(m,face(m,:plane))
    @test length(intersect(_coord_set(wall),_coord_set(cap)))==length(rim(cap))
end

@testset "solids: every 2-D and 3-D algorithm" begin
    exact=2pi
    volume(mesh)=M._model_mesh_volume(mesh,"cylinder")
    good(mesh)=MT.validate(mesh;require_positive_tets=true).ok
    for algorithm in (1,2,3,5,6,8)
        m=cylinder();m.meshing.algorithm_2d=algorithm
        mesh=M.mesh_model_volume(m,1)
        @test good(mesh) && .9exact<volume(mesh)<exact
    end
    volumes=map((1,3,4,7,9,10)) do algorithm
        m=cylinder();m.meshing.algorithm_3d=algorithm
        mesh=M.mesh_model_volume(m,1)
        @test good(mesh)
        volume(mesh)
    end
    @test all(≈(volumes[1]),volumes)      # one boundary mesh, filled six ways
    m=cylinder();m.meshing.algorithm_3d=99
    @test_throws r"not implemented" M.mesh_model_volume(m,1)
    # a metric on the wall alone
    m=cylinder();M.set_algorithm!(m,2,face(m,:cylinder),7)
    @test good(M.mesh_model_volume(m,1;size_field=MathEvalAnisoField(m11="1",m22="1",m33="1")))
    # the nodes of a ball's boundary lie on the sphere, all others inside
    mesh=M.mesh_model_volume(sphere(),1)
    boundary=Set(Iterators.flatten(first(MT.boundary_faces(mesh.tets))))
    @test good(mesh) && !isempty(boundary)
    @test all(i->i in boundary ? on_sphere(mesh.coords[:,i]) : norm(mesh.coords[:,i])<1-1e-9,
              axes(mesh.coords,2))
end

@testset "direct HXT consumes generated boundary and embedded entities" begin
    # The synchronized OCC cylinder uses the padded OCC bounds for sizing.
    # Gmsh 4.15.2, one thread, Mesh.Algorithm=6 and Mesh.Algorithm3D=10.
    occ=cylinder()
    occ.meshing.algorithm_2d=6
    occ.meshing.algorithm_3d=10
    generated=M.mesh_model_volume(occ,1)
    @test MT.validate(generated;require_positive_tets=true).ok
    # OCC's trigonometric kernel differs between the Windows wheel and
    # other platforms, which can change Delaunay ties on a curved wall.
    if Sys.iswindows() && Sys.ARCH===:x86_64
        @test (MT.nnodes(generated),MT.ntets(generated))==(278,908)
        @test M._model_mesh_volume(generated,"OCC cylinder")≈6.198879758861886 atol=1e-12
    else
        @test abs(MT.nnodes(generated)-278)<=14
        @test abs(MT.ntets(generated)-908)<=55
        @test 0.98*2pi < M._model_mesh_volume(generated,"OCC cylinder") < 2pi
    end

    # Two disjoint boxes. The selected Region can require a master face
    # on the other box, or itself supply the master to an unmeshed slave.
    # Neither direction should try to generate the unrelated Surface 8.
    for (slave,master,dx) in ((2,7,-1.0),(7,2,1.0))
        box=GeoModel()
        add_box!(box,0.,0.,0.,1.,1.,1.;tag=1)
        add_box!(box,2.,0.,0.,1.,1.,1.;tag=2)
        box.meshing.algorithm_3d=10
        set_periodic!(box,2,[slave],[master],(1.,0.,0.,dx,0.,1.,0.,0.,
                                             0.,0.,1.,0.,0.,0.,0.,1.))
        M.set_algorithm!(box,2,8,85)
        point=(0.2,0.4,0.61)
        p=add_point!(box,point...;tag=20)
        embed!(box,0,[p],3,1)
        mesh=M.mesh_model_volume(box,1;size_field=MathEvalField("0.15"))
        @test MT.validate(mesh;require_positive_tets=true).ok
        @test M._model_mesh_volume(mesh,"box")≈1.0 atol=1e-12
        @test mesh_crc(mesh).bbox==((0.,0.,0.),(1.,1.,1.))
        @test any(x->Tuple(x)==point,eachcol(mesh.coords))
        @test haskey(box.periodic,(2,slave))
        @test box.meshing.mesh_authority===nothing
    end
end

@testset "trimmed cylinder band meshes standalone" begin
    m=GeoModel()
    M._model_occ_add_cylinder!(m,0.0,0.0,0.0,0.0,0.0,4.0,1.0;tag=1)
    M._model_occ_synchronize!(m)
    barrel=findfirst(==(:cylinder),m.surface_types)
    h=0.5
    a=M._model_occ_add_point!(m,1.0,0.0,2.0)
    b=M._model_occ_add_point!(m,cos(h),sin(h),2.0)
    c=M._model_occ_add_point!(m,1.0,0.0,2.5)
    d=M._model_occ_add_point!(m,cos(h),sin(h),2.5)
    l1=M._model_occ_add_line!(m,a,b)
    l2=M._model_occ_add_line!(m,b,d)
    l3=M._model_occ_add_line!(m,d,c)
    l4=M._model_occ_add_line!(m,c,a)
    w=M._model_occ_add_wire!(m,[l1,l2,l3,l4];check_closed=true)
    ft=M._model_occ_trimmed_surface(m,-1,w,barrel)
    M._model_occ_synchronize!(m)
    sg=m.surface_geometry[ft]
    @test get(sg,:trimmed,false) && hasproperty(sg,:pcurves)
    mesh=M.mesh_model_surface(m,ft)
    @test MT.validate(mesh).ok
    @test MT.ntris(mesh)>0
    # Every emitted node lies on the barrel inside the trimmed band.
    @test all(p->abs(hypot(p[1],p[2])-1)<1e-8 && 2-1e-8<=p[3]<=2.5+1e-8,eachcol(mesh.coords))
    # The source chords stay available to other shapes. The trim has its
    # own lifted edges whose 3-D evaluator agrees with the face chart.
    @test m.curve_types[l1]==m.curve_types[l3]==:line
    @test !haskey(sg.pcurves,l1) && !haskey(sg.pcurves,l3)
    @test haskey(sg.pcurves,l2) && haskey(sg.pcurves,l4)
    for (edge,entry) in sg.pcurves
        g=m.curve_geometry[edge]
        for f in (0.0,0.31,0.5,0.77,1.0)
            t=g.t0+f*(g.t1-g.t0)
            uv=M._occ_pcurve_d0(entry.fwd,t)
            exact=M._occ_surface_point(sg,uv...)
            @test maximum(abs,M._model_curve_point(m,edge,t,"trim").-exact)<1e-8
        end
    end
end

@testset "OCC smoothing preserves lower entities and the face chart" begin
    for kind in (:cylinder,:sphere)
        m=kind===:cylinder ? cylinder() : sphere()
        t=1
        m.meshing.native_smoothing=0
        direct=M.mesh_model_surface(m,t)
        production=M.mesh_model_surface(m,t;_return_surface_production=true)
        # Gmsh 4.15.2 uses per-face Smoother only in transfinite generation.
        M.set_smoothing!(m,2,t,3)
        @test isequal(M.mesh_model_surface(m,t).coords,direct.coords)
        @test isequal(M.mesh_model_surface(m,t;_return_surface_production=true).mesh.coords,
                      production.mesh.coords)
        m.meshing.native_smoothing=3
        moved=M.mesh_model_surface(m,t)
        smoothed=M.mesh_model_surface(m,t;_return_surface_production=true)
        @test MT.validate(moved).ok && MT.validate(smoothed.mesh).ok
        @test direct.tris==moved.tris && production.mesh.tris==smoothed.mesh.tris
        @test moved.coords!=direct.coords && smoothed.mesh.coords!=production.mesh.coords
        @test smoothed.node_tags==production.node_tags
        @test smoothed.node_owners==production.node_owners
        @test smoothed.retained_nodes==production.retained_nodes
        boundary=findall(owner->owner[1]<2,production.node_owners)
        @test all(smoothed.retained_nodes[boundary])
        @test all(i->isequal(smoothed.node_parameters[i],production.node_parameters[i]) &&
                     _coord_bits(smoothed.mesh,i)==_coord_bits(production.mesh,i),boundary)
        @test all(i->isequal(M._occ_surface_point(m.surface_geometry[t],
                            smoothed.node_parameters[i]...),Tuple(smoothed.mesh.coords[:,i])),
                  findall(owner->owner[1]==2,production.node_owners))
        rim=Set(_coord_bits(direct,i) for i in axes(direct.coords,2)
                if abs(direct.coords[2,i])<1e-12 && direct.coords[1,i]>=0 ||
                   kind===:cylinder && direct.coords[3,i] in (0.0,2.0))
        @test !isempty(rim) && rim ⊆ _coord_set(moved)
        @test all(kind===:cylinder ? on_cylinder : on_sphere,eachcol(moved.coords))
    end
end

@testset "OCC recombination on unparametrized imported nodes" begin
    m=cylinder()
    t=face(m,:cylinder)
    product=M.mesh_model_surface(m,t;_return_surface_production=true)
    curve=findfirst(owner->owner[1]==1,product.node_owners)
    inner=findfirst(owner->owner[1]==2,product.node_owners)
    product.node_parameters[curve]=nothing
    product.node_parameters[inner]=nothing
    geometry=m.surface_geometry[t]
    protected=M._occ_recombine_protected(m,t,product,geometry,1.0,"test")
    @test !isempty(protected)
    @test product.node_parameters[curve]===nothing && product.node_parameters[inner]===nothing
    product.mesh.coords[:,inner].=(2.0,0.0,1.0)
    err=_error(()->M._occ_recombine_protected(m,t,product,geometry,1.0,"test"))
    @test err isa ArgumentError
    @test occursin("cannot be projected onto OCC Surface[$t]",sprint(showerror,err))
end

@testset "recombination keeps the surface closed and turned" begin
    for kind in (:cylinder,:sphere),mode in (0,1),reversed in (false,true)
        m=kind===:cylinder ? cylinder() : sphere()
        t=1
        m.meshing.recombine_algo=mode
        M.set_recombine!(m,2,t)
        reversed && M.set_reverse!(m,2,t,true)
        result=M.mesh_model_surface(m,t;_return_surface_production=true)
        mesh=result.mesh
        @test validate(mesh).ok && Set(b.msh for b in mesh.blocks)⊆Set((2,3))
        @test any(b->b.msh==3 && size(b.nodes,2)>0,mesh.blocks)
        @test isequal(M.mesh_model_surface(m,t).coords,mesh.coords)
        count=edges(mesh)
        @test euler(mesh)==(kind===:sphere ? 2 : 0) && maximum(values(count))==2
        @test all(i->mesh.coords[3,i] in (0.,2.),rim(mesh))
        @test all(kind===:cylinder ? on_cylinder : on_sphere,eachcol(mesh.coords))
        sign=reversed ? -1 : 1
        @test faces_outward(mesh,p->sign*(kind===:sphere ? p : [p[1],p[2],0.]))
        @test allunique(result.node_tags) && allunique(result.element_tags)
        @test length(result.element_tags)==length(cells(mesh))
        inside=findall(owner->owner[1]==2,result.node_owners)
        @test all(i->isequal(M._occ_surface_point(m.surface_geometry[t],
            result.node_parameters[i]...),Tuple(mesh.coords[:,i])),inside)
        # The lines of the seam stay edges of the mesh.
        seam=only(c for (c,v) in m.curves if v[1]!=v[2])
        nodes=sort!(findall(==((1,Int32(seam))),result.node_owners);
                    by=i->result.node_parameters[i][1])
        @test all(i->get(count,minmax(nodes[i],nodes[i+1]),0)==2,1:length(nodes)-1)
    end
    # Full-quad modes need a face without period or seam.
    m=cylinder(;angle=1.);t=face(m,:cylinder)
    M.set_recombine!(m,2,t)
    for mode in (2,3,4)
        m.meshing.recombine_algo=mode
        @test_throws r"Mesh.RecombinationAlgorithm" M.mesh_model_surface(m,t)
    end
end

# `meshGeneratorPeriodic` keeps the points and curves embedded in a closed face.
# Nodes and triangles of the face are those of Gmsh 4.15.2.
@testset "embedded points and curves on closed faces" begin
    G=Tessella.gmsh
    cone(a,z)=((1-0.3z)*cos(a),(1-0.3z)*sin(a),z)
    ring=1.5+0.5cos(1)
    solids=(cylinder=o->o.addCylinder(0,0,0,0,0,2,1,1),sphere=o->o.addSphere(0,0,0,1,1),
        cone=o->o.addCone(0,0,0,0,0,2,1,0.4,1),torus=o->o.addTorus(0,0,0,1.5,0.5,1))
    point(p)=o->(0,o.addPoint(p...))
    line(p,q)=o->(1,o.addLine(o.addPoint(p...),o.addPoint(q...)))
    arc(z,r)=o->(1,o.addCircle(0,0,z,r,-1,0.8,2.1))
    for (kind,embedded,counts) in (
            (:cylinder,point((cos(1.3),sin(1.3),0.9)),((150,356),(160,376),(148,352))),
            (:cylinder,arc(1.1,1),((145,356),(160,386),(149,364))),
            (:sphere,arc(0.6,0.8),((182,394),(208,446),(195,420))),
            (:cone,line(cone(2.,0.5),cone(2.,1.5)),((112,276),(120,292),(116,284))),
            (:torus,point((ring*cos(2),ring*sin(2),0.5sin(1))),((381,868),(375,856),(348,802)))),
        (algorithm,count) in zip((1,5,6),counts)
        G.initialize()
        try
            G.option.setNumber("General.Terminal",0)
            occ=G.model.occ
            solids[kind](occ)
            d,t=embedded(occ)
            occ.synchronize()
            G.option.setNumber("Mesh.MeshSizeMax",0.3)
            G.option.setNumber("Mesh.Algorithm",algorithm)
            G.model.mesh.embed(d,[t],2,1)
            G.model.mesh.generate(3)
            _,cells,rows=G.model.mesh.getElements(2,1)
            @test (length(G.model.mesh.getNodes(2,1)[1]),length(only(cells)))==count
            triangles=reshape(only(rows),3,:)
            sides=Set(minmax(c[i],c[mod1(i+1,3)]) for c in eachcol(triangles) for i in 1:3)
            @test d==0 ? only(G.model.mesh.getNodes(0,t)[1]) in triangles :
                all(c->minmax(c...) in sides,eachcol(reshape(only(G.model.mesh.getElements(1,t)[3]),2,:)))
            @test sum(G.model.mesh.getElementQualities(only(G.model.mesh.getElements(3,1)[2]),"volume"))>0
        finally
            G.finalize()
        end
    end
end

# recombineIntoQuads runs RelocateVertices, the two-quad and diamond passes and
# quadsToTriangles after the pairing; on curved OCC faces only the pairing ran,
# so the OCC cylinder (r=1, height 2, MeshSizeMax 0.25) kept Gmsh's
# RecombineOptimizeTopology=0 counts: 230/56/225 (quads/triangles/face nodes)
# simple and 258/0/225 Blossom, where Gmsh 4.15.2 gives 228/56/223 and 256/0/223.
@testset "OCC recombination runs the topological and relocation passes" begin
    function cylinder(algo;topology=5,repositioning=1)
        A=Tessella.API
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.model.occ.add_cylinder(0.,0.,0.,0.,0.,2.,1.;tag=1)
            A.model.occ.synchronize()
            A.option("Mesh.MeshSizeMax",0.25)
            A.option("Mesh.RecombinationAlgorithm",algo)
            A.option("Mesh.RecombineOptimizeTopology",topology)
            A.option("Mesh.RecombineNodeRepositioning",repositioning)
            A.mesh.set_recombine(2,1)
            @test validate(A.mesh.generate(2)).ok
            ids,xyz,uv=A.mesh.get_nodes(2,1)
            @test A.model.get_value(2,1,uv) ≈ xyz atol=1e-12
            @test all(p->abs(hypot(p[1],p[2])-1)<1e-12 && 0<=p[3]<=2,
                      eachcol(reshape(xyz,3,:)))
            types,tags,flat=A.mesh.get_elements(2,1)
            counts=Dict(t=>length(v) for (t,v) in zip(types,tags))
            seam=Set(first(A.mesh.get_nodes(1,2)))
            fixed=Set{UInt64}()
            for (t,v) in zip(types,flat),cell in eachcol(reshape(v,t+1,:))
                isdisjoint(seam,cell) || union!(fixed,cell)
            end
            return (positions=Dict(i=>Tuple(x) for (i,x) in zip(ids,eachcol(reshape(xyz,3,:)))),
                    fixed=fixed,counts=(counts[3],get(counts,2,0),length(ids)))
        finally
            A.finalize()
        end
    end
    for algo in (0,1)
        plain=cylinder(algo;topology=0,repositioning=0)
        relocated=cylinder(algo;topology=0)
        final=cylinder(algo)
        # The topological passes remove face nodes (or none, where the last digits of
        # sin and cos differ: ARM); the relocations move them on the cylinder, but
        # none next to a seam Curve node.
        @test length(final.positions)<length(plain.positions)+(Sys.ARCH!==:x86_64)
        @test keys(plain.positions)==keys(relocated.positions)
        moved=[i for i in keys(plain.positions) if plain.positions[i]!=relocated.positions[i]]
        @test !isempty(moved) && !isempty(relocated.fixed)
        @test isdisjoint(moved,relocated.fixed)
        if Sys.iswindows() && Sys.ARCH===:x86_64
            @test final.counts==(algo==0 ? (228,56,223) : (256,0,223))
            @test plain.counts==(algo==0 ? (230,56,225) : (258,0,225))
        end
    end
end

@testset "Nonperiodic OCC charts preserve real lower chains through recombination" begin
    A=Tessella.API
    # Gmsh 4.15.2, degree-one saddle. Counts include both the coarse
    # recombination and the subdivision of its remaining triangles.
    for (algorithm,mode,embedded,count) in (
            (3,2,:none,32),(5,3,:none,64),(6,2,:none,98),(6,3,:none,92),
            (6,2,:curve,100),(6,3,:curve,96),(5,1,:curve,0),(6,0,:point,0),
            (3,-1,:curve,0),(6,3,:bezier,0),(5,2,:bezier,0),
            (1,2,:curve,0),(2,3,:point,0),(1,1,:curve,0),
            (7,-1,:curve,0),(7,2,:curve,0),(7,3,:point,0),(7,3,:bezier,0))
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.option("Mesh.Algorithm",algorithm)
            occ=A.model.occ
            f=if embedded===:bezier
                control=[occ.add_point(x,y,.2*(x^2+y^2))
                         for y in (-1.,0.,1.) for x in (-1.,0.,1.)]
                occ.add_bezier_surface(control,3)
            else
                control=[occ.add_point(x,y,.1*x*y) for y in (-1.,1.) for x in (-1.,1.)]
                occ.add_bspline_surface(control,2;degree_u=1,degree_v=1)
            end
            point=embedded in (:curve,:point) ? occ.add_point(-.5,.3,-.015) : 0
            curve=embedded===:curve ? occ.add_line(point,occ.add_point(.4,.3,.012)) : 0
            occ.synchronize()
            curve!=0 && A.mesh.embed(1,[curve],2,f)
            embedded===:point && A.mesh.embed(0,[point],2,f)
            if mode>=0
                A.option("Mesh.RecombinationAlgorithm",mode)
                A.mesh.set_recombine(2,f)
            end
            if algorithm==7
                field=A.mesh.field.add("MathEvalAniso")
                for (name,value) in zip(("M11","M22","M33","M12","M13","M23"),
                                        ("16","4","1","0","0","0"))
                    A.mesh.field.set_string(field,name,value)
                end
                A.mesh.field.set_as_background_mesh(field)
            end
            reverse=embedded===:bezier
            reverse && A.mesh.set_reverse(2,f,true)
            reverse && mode==2 && A.option("Mesh.RecombineNodeRepositioning",0)
            A.mesh.generate(1)
            curves=A.model.get_entities(1)
            lower=[A.mesh.get_nodes(d,t,true) for (d,t) in curves]
            @test validate(A.mesh.generate(2)).ok
            @test lower==[A.mesh.get_nodes(d,t,true) for (d,t) in curves]
            types,tags,connectivity=A.mesh.get_elements(2,f)
            @test !isempty(types) && allunique(vcat(tags...))
            @test all(>(0),A.mesh.get_element_qualities(vcat(tags...),"minSICN"))
            if mode in (2,3)
                @test types==[3]
                if count>0 && Sys.iswindows() && Sys.ARCH===:x86_64
                    @test length(only(tags))==count
                end
            end
            nodes,xyz,uv=A.mesh.get_nodes(2,f)
            @test length(uv)==2length(nodes)
            isempty(nodes) || @test A.model.get_value(2,f,uv)≈xyz atol=2e-12
            alltags,allxyz,_=A.mesh.get_nodes()
            @test allunique(alltags)
            positions=Dict(tag=>Tuple(p) for (tag,p) in zip(alltags,eachcol(reshape(allxyz,3,:))))
            edges=Dict{Tuple{UInt64,UInt64},Int}()
            for (kind,flat) in zip(types,connectivity),cell in eachcol(reshape(flat,kind+1,:))
                for i in eachindex(cell)
                    a,b,c=ntuple(k->cell[mod1(i+k-1,length(cell))],3)
                    edge=minmax(a,b)
                    edges[edge]=get(edges,edge,0)+1
                    p,q,r=positions[a],positions[b],positions[c]
                    determinant=(q[1]-p[1])*(r[2]-p[2])-(q[2]-p[2])*(r[1]-p[1])
                    @test reverse ? determinant<0 : determinant>0
                end
            end
            @test maximum(values(edges))==2
            @test length(unique(vcat(connectivity...)))-length(edges)+sum(length,tags)==1
            if algorithm==7 && mode<0
                @test types==[2] && !isempty(nodes)
                # BAMG splits an edge from the metric length 1.4.
                @test all(keys(edges)) do (a,b)
                    dx,dy,dz=positions[a].-positions[b]
                    16dx^2+4dy^2+dz^2<=2.5
                end
            end
            if point!=0
                @test only(A.mesh.get_nodes(0,point)[1]) in vcat(connectivity...)
            end
            for (d,t) in curves
                lines=reshape(only(A.mesh.get_elements(d,t)[3]),2,:)
                @test all(get(edges,minmax(line...),0)==(t==curve ? 2 : 1)
                          for line in eachcol(lines))
            end
        finally
            A.finalize()
        end
    end
end

@testset "Lifted OCC quadrangles keep positive corner Jacobians after relocation" begin
    A=Tessella.API
    # Heights 5 and 3 expose different failures. The steeper graphs can
    # have negative minSICN or minSJ. The shallower bowl has a concave
    # UV quadrangle even with positive 3D quality. MeshAdapt on the
    # steeper bowl also exercises a one-ULP-wide strip during refinement.
    cases=((1,5.,6,2),(2,5.,3,3),(2,3.,1,2),(2,5.,1,3))
    for (degree,height,algorithm,mode) in cases,reverse in (false,true)
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            coords=range(-1.,1.;length=degree+1)
            points=[occ.add_point(x,y,height*(degree==1 ? x*y : x^2+y^2))
                    for y in coords for x in coords]
            face=occ.add_bspline_surface(points,degree+1;degree_u=degree,degree_v=degree)
            occ.synchronize()
            A.option("Mesh.Algorithm",algorithm)
            A.option("Mesh.RecombinationAlgorithm",mode)
            A.mesh.set_recombine(2,face)
            A.mesh.set_reverse(2,face,reverse)
            @test validate(A.mesh.generate(2)).ok
            types,tags,connectivity=A.mesh.get_elements(2,face)
            @test 3 in types
            labels=vcat(tags...)
            @test allunique(labels)
            for name in ("minSICN","minSJ","eta")
                @test all(>(0),A.mesh.get_element_qualities(labels,name))
            end
            nodes,xyz,_=A.mesh.get_nodes(2,face,true)
            @test Set(nodes)==Set(vcat(connectivity...))
            # Both graphs project affinely to XY with positive determinant.
            xy=Dict(node=>(p[1],p[2]) for (node,p) in zip(nodes,eachcol(reshape(xyz,3,:))))
            for (kind,flat) in zip(types,connectivity)
                @test all(eachcol(reshape(flat,kind+1,:))) do cell
                    all(eachindex(cell)) do i
                        p,q,r=ntuple(k->xy[cell[mod1(i+k-1,length(cell))]],3)
                        turn=(q[1]-p[1])*(r[2]-p[2])-(q[2]-p[2])*(r[1]-p[1])
                        reverse ? turn<0 : turn>0
                    end
                end
            end
        finally
            A.finalize()
        end
    end
end

@testset "Invalid OCC patch embedding leaves the previous lower mesh intact" begin
    A=Tessella.API
    for dim in 0:1
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            control=[occ.add_point(x,y,.1*x*y) for y in (-1.,1.) for x in (-1.,1.)]
            f=occ.add_bspline_surface(control,2;degree_u=1,degree_v=1)
            # The line's endpoints both lie on the saddle. Its midpoint
            # does not, even when the 1D mesh consists of a single cell.
            entity=dim==0 ? occ.add_point(0.,0.,1.) :
                occ.add_line(occ.add_point(-.5,.3,-.015),occ.add_point(.4,-.3,-.012))
            occ.synchronize()
            A.mesh.embed(dim,[entity],2,f)
            dim==1 && A.mesh.set_transfinite_curve(entity,2)
            A.mesh.generate(1)
            before=A.mesh.get_nodes()
            err=_error(()->A.mesh.generate(2))
            @test err isa ArgumentError && occursin("embedded",sprint(showerror,err))
            @test before==A.mesh.get_nodes()
            @test isempty(first(A.mesh.get_elements(2,f)))
        finally
            A.finalize()
        end
    end
end
end
