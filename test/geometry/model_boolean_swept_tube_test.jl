module SweptTubeBooleanChecks

using Test, Tessella
const A=Tessella.API
const M=Tessella.Model
const MT=Tessella.MeshTypes

function tube(P,r)
    m=GeoModel()
    n=length(P)-1
    for i in 1:n
        add_cylinder!(m,P[i]...,(P[i+1].-P[i])...,r;tag=i)
    end
    for (i,p) in enumerate(P)
        add_sphere!(m,p...,r;tag=n+i)
    end
    return m
end

function radius_at(p,P)
    return minimum(1:length(P)-1) do i
        d=P[i+1].-P[i]
        v=p.-P[i]
        t=clamp(sum(d.*v)/sum(abs2,d),0.0,1.0)
        sqrt(sum(abs2,v.-t.*d))
    end
end

function check_tube_skin(mesh,P,r)
    @test MT.ntets(mesh)>0
    skin,incidence=MT.boundary_faces(mesh.tets)
    @test !isempty(skin)
    @test incidence<=2
    nodes=Set(j for face in skin for j in face)
    @test all(abs(radius_at(Tuple(mesh.coords[:,j]),P)-r)<1e-8 for j in nodes)
    # A connected closed skin with no handles has Euler characteristic two.
    edges=Dict{Tuple{Int,Int},Int}()
    adj=Dict(j=>Int[] for j in nodes)
    for (a,b,c) in skin, (i,j) in ((a,b),(b,c),(c,a))
        key=minmax(i,j)
        edges[key]=get(edges,key,0)+1
        push!(adj[i],j)
        push!(adj[j],i)
    end
    @test all(==(2),values(edges))
    @test length(nodes)-length(edges)+length(skin)==2
    isempty(nodes) && return
    todo=Int[first(nodes)]
    while !isempty(todo)
        i=pop!(todo)
        i in nodes || continue
        delete!(nodes,i)
        append!(todo,adj[i])
    end
    @test isempty(nodes)
end

@testset "The round sweep requires a clear open path" begin
    # A remote segment crosses an earlier one, turns back at a distance
    # below the diameter, or ends close enough for the end caps to meet.
    for P in (
        [(0.,0.,0.),(1.,1.,0.),(0.,1.,0.),(1.,0.,0.)],
        [(0.,0.,0.),(1.,0.,0.),(1.,0.15,0.),(0.,0.15,0.)],
        [(0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(0.,1.,0.),(0.,0.1,0.)],
        [(0.,0.,0.),(1.,0.,0.),(0.5,0.,0.)])
        m=tube(P,0.1)
        solids=[M._brep_extract(m,t,"tube check") for t in sort!(collect(keys(m.volumes)))]
        @test M._brep_swept_tube(solids)===nothing
    end
end

# The exact volume of an open round sweep whose remote parts stay clear.
# A bend turning by θ adds the exposed lune 2θr³/3 of its ball and loses the
# overlap 4r³tan(θ/2)/3 of the two half cylinders that meet at the miter.
function tube_volume(P,r)
    dot(a,b)=sum(a.*b)
    V=4π*r^3/3
    for i in 1:length(P)-1
        V+=π*r^2*sqrt(dot(P[i+1].-P[i],P[i+1].-P[i]))
    end
    for i in 2:length(P)-1
        t=P[i].-P[i-1];u=P[i+1].-P[i]
        θ=acos(clamp(dot(t,u)/sqrt(dot(t,t)*dot(u,u)),-1.0,1.0))
        V+=2θ*r^3/3-4r^3*tan(θ/2)/3
    end
    return V
end

# A rotated planar zigzag with coordinates rounded to ten digits. Its bend
# normals differ by 6e-10, too little for a ring of arcs between two
# frames, and the sweep fell through to the general kernel, which cannot
# fuse the tangent balls.
const TEN_DIGIT_WIRE=[(0.0,0.0,0.0),(0.9553364891,0.2955202067,0.0),
    (0.7293101679,1.026201857,0.6442176872),(1.616838761,1.540926558,0.8374829934),
    (1.559277105,2.403780415,1.546122449)]

@testset "Branches, loops and rounded planar wires" begin
    solids(m)=[M._brep_extract(m,t,"tube check") for t in sort!(collect(keys(m.volumes)))]
    @test M._brep_swept_tube(solids(tube(TEN_DIGIT_WIRE,0.1)))!==nothing
    # Three segments meeting at one ball, and a closed square, are no
    # open chain. They stay with the general kernel.
    for (P,E) in (([(0.,0.,0.),(1.,0.,0.),(2.,0.,0.),(1.,1.,0.)],[(1,2),(2,3),(2,4)]),
                  ([(0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(0.,1.,0.)],[(1,2),(2,3),(3,4),(4,1)]),
                  ([(0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(0.,1.,0.),(0.,0.,0.)],
                   [(1,2),(2,3),(3,4),(4,1)]))
        m=GeoModel()
        for (k,(i,j)) in enumerate(E)
            add_cylinder!(m,P[i]...,(P[j].-P[i])...,0.1;tag=k)
        end
        for (i,p) in enumerate(P)
            add_sphere!(m,p...,0.1;tag=length(E)+i)
        end
        @test M._brep_swept_tube(solids(m))===nothing
    end
end

@testset "Tangent tube primitives share a single boundary" begin
    P=[(0.,0.,0.),(1.,0.,0.),(1.,1.,0.)]
    r=0.1
    m=tube(P,r)
    tag=only(boolean_volumes_multi!(m,:union,[1],[2,3,4,5]))
    faces=m.surface_loops[only(m.volumes[tag])]
    @test count(t->m.surface_types[abs(t)]===:sphere,faces)==3
    @test count(t->m.surface_types[abs(t)]===:cylinder,faces)==2
    @test !M._implicit_volume_surface(m,tag)
    if Base.JLOptions().compile_enabled==1
        # Direct volume meshing must use the sewn shell, including vertices
        # on the miter where independently triangulated operands disagree.
        mesh=mesh_model_volume(m,tag)
        @test MT.validate(mesh).ok
        check_tube_skin(mesh,P,r)
    end
end

# The fitted ellipse traces are expensive in the interpreter.
if Base.JLOptions().compile_enabled==1
    @testset "Exact hemisphere and elbow measures" begin
        r=0.1
        A.initialize()
        try
            occ=A.model.occ
            occ.add_cylinder(0,0,0,1,0,0,r;tag=1)
            occ.add_cylinder(1,0,0,0,1,0,r;tag=2)
            occ.add_sphere(0,0,0,r;tag=3)
            occ.add_sphere(1,0,0,r;tag=4)
            occ.add_sphere(1,1,0,r;tag=5)
            occ.synchronize()
            out,_=occ.fuse([(3,1)],[(3,2),(3,3),(3,4),(3,5)])
            occ.synchronize()
            # The miter removes one quarter of a Steinmetz solid from
            # two cylinders. The three sphere patches add 5/4 of a ball.
            @test occ.get_mass(only(out)...)≈2π*r^2+(5π-4)*r^3/3 rtol=1e-8
            areas=sort([occ.get_mass(2,t) for (_,t) in occ.get_entities(2)])
            @test areas≈[π*r^2,2π*r^2,2π*r^2,2π*r-2r^2,2π*r-2r^2] rtol=1e-8
            A.option("Mesh.MeshSizeMax",0.2)
            A.option("Mesh.MeshSizeMin",0.025)
            A.mesh.generate(3)
            @test 4 in first(A.mesh.get_elements(3,only(out)[2]))
        finally
            A.finalize()
        end
    end

    # The miter trace was fitted to an absolute 1e-10, which cost a 30 μm
    # elbow 1e-7 of its volume. 30 segments and 31 balls are the most one
    # Boolean takes.
    @testset "Round sweeps at micro scale, rounded input and the operand bound" begin
        zigzag(n)=[(Float64(i),Float64(isodd(i)),0.1*i) for i in 0:n]
        for (P,r) in (([(0.,0.,0.),(3e-4,0.,0.),(3e-4,3e-4,0.)],3e-5),
                      (TEN_DIGIT_WIRE,0.1),(zigzag(30),0.05),(zigzag(31),0.05))
            A.initialize()
            try
                occ=A.model.occ
                n=length(P)-1
                for i in 1:n
                    occ.add_cylinder(P[i]...,(P[i+1].-P[i])...,r;tag=i)
                end
                for (i,p) in enumerate(P)
                    occ.add_sphere(p...,r;tag=n+i)
                end
                tools=[(3,k) for k in 2:2n+1]
                if n>30
                    @test_throws ArgumentError occ.fuse([(3,1)],tools)
                else
                    out,_=occ.fuse([(3,1)],tools)
                    @test length(out)==1
                    @test occ.get_mass(only(out)...)≈tube_volume(P,r) rtol=1e-9
                end
            finally
                A.finalize()
            end
        end
        @test tube_volume([(0.,0.,0.),(1.,0.,0.),(1.,1.,0.)],0.1)≈
            2π*0.1^2+(5π-4)*0.1^3/3 rtol=1e-14
    end

    @testset "3D swept wire and sampled coaxial centre pin" begin
        pin=[(0.,0.,0.),(0.,0.,0.01448),(0.,0.00019577,0.01571607),
             (0.,0.00076393,0.01683114),(0.,0.00164886,0.01771607),
             (0.,0.00276393,0.01828423),(0.,0.004,0.01848),(0.,0.00836,0.01848)]
        for (P,r,h) in ((pin,0.00152,0.002),
                        ([(1.,0.,0.),(0.,0.,0.)],0.1,0.15),
                        ([(0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(1.5,1.2,0.6)],0.1,0.15),
                        ([(0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(2.,1.,0.)],0.1,0.15),
                        ([(0.,0.,0.),(1.,0.,0.),(2.,0.,0.)],0.1,0.15))
            geo=mktemp() do path,io
                println(io,"SetFactory(\"OpenCASCADE\"); Mesh.MeshSizeMax=$h;")
                n=length(P)-1
                for i in 1:n
                    row=(P[i]...,(P[i+1].-P[i])...,r)
                    println(io,"Cylinder($i) = {",join(row,","),"};")
                end
                for (i,p) in enumerate(P)
                    println(io,"Sphere($(n+i)) = {",join((p...,r),","),"};")
                end
                println(io,"wire[] = BooleanUnion{ Volume{1}; Delete; }{ Volume{",
                        join(reverse(2:2n+1),","),"}; Delete; };")
                println(io,"Physical Volume(\"wire\",1) = {wire[]};")
                close(io)
                execute_geo(path;mesh_dim=3)
            end
            @test isempty(geo.errors)
            @test length(geo.model.volumes)==1
            @test geo.model.physical[(3,1)]==[only(keys(geo.model.volumes))]
            @test geo.mesh!==nothing
            @test MT.validate(geo.mesh).ok
            part=geo_entity_mesh(geo,3,only(keys(geo.model.volumes)))
            volume=part isa MixedMesh ?
                Tessella.GeoExec._geo_mixed_simplex_mesh(part,"sweep") : part
            check_tube_skin(volume,P,r)
        end
    end
end
end
