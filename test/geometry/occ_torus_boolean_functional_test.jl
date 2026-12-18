module OccTorusBooleanFunctionalChecks
using Test, Tessella
let api=Tessella.API
    api.initialize()
    try
        occ=api.model.occ
        # torus × box — the doubly-periodic torus chart needs both u and
        # v seam unwrapping at the operand PLC (a raw v wrap retraces the
        # wire into an insert_segment! overlap), and the solid-side ray
        # parity needs a line × torus solver or every containment test
        # reports "outside" and kept-region classification drops the
        # section arcs off the plane wires. The box's vertical edges dip
        # inside the tube near its inner wall, so intersect returns the
        # four contact slivers; the kept torus-face wires bound a
        # non-canonical sub-domain, so their volumes integrate through
        # the trimmed divergence path. intersect+cut anchor the mass
        # path by inclusion–exclusion against the analytic torus volume.
        function build()
            t=occ.add_torus(0.0,0.0,0.0,1.0,0.3)
            b=occ.add_box(-0.5,-0.5,-0.5,1.0,1.0,1.0)
            occ.synchronize()
            return t,b
        end
        torus_vol=2*pi^2*1.0*0.09
        masses=Dict{Symbol,Float64}()
        counts=Dict{Symbol,Int}()
        for op in (:cut,:intersect)
            t,b=build()
            out,_=getfield(occ,op)([(3,t)],[(3,b)];
                                  removeObject=false,removeTool=false)
            occ.synchronize()
            counts[op]=count(e->e[1]==3,out)
            masses[op]=sum(occ.get_mass(3,t2) for (d,t2) in out if d==3;
                           init=0.0)
            occ.remove([out...,(3,t),(3,b)],true)
            occ.synchronize()
        end
        @test counts==Dict(:cut=>1,:intersect=>4)
        @test all(>(0.0),values(masses))
        # inclusion–exclusion: the cut remainder plus the four shared
        # slivers must reassemble the torus volume.
        @test masses[:cut]+masses[:intersect]≈torus_vol atol=1e-3
    finally
        api.finalize()
    end
end

# Coax centre-pin bend (ASCENT's dielectric-loaded coax bend): a cylinder
# whose radius equals the tube radius and whose axis is tangent to the spine
# circle meets the torus along an end meridian with a common tangent plane.
# The level-set tracer cannot follow that double root ("section
# self-intersects at a grid vertex"), the cylinder's end circle imprinted on
# a rotated torus crossed the tube-angle seam ("uv trace is neither line nor
# circle"), and a full-circle imprint whose edge ran against the section
# came out mirrored.
const R_BEND=0.004
const R_TUBE=0.00152

function bend_geo(body;mesh_dim=0,h=0.0)
    return mktempdir() do dir
        path=joinpath(dir,"bend.geo")
        write(path,"SetFactory(\"OpenCASCADE\");\n"*
              (h>0 ? "Mesh.MeshSizeMax = $h;\n" : "")*body*
              "\nmass = Mass Volume{v[0]};\n")
        execute_geo(path;mesh_dim=mesh_dim)
    end
end

const PIN_TORUS="""
    Cylinder(1) = {0,0,0,0,0,0.01448,$R_TUBE};
    Torus(2) = {0,$R_BEND,0.01448,$R_BEND,$R_TUBE,Pi/2};
    Rotate { {0,1,0}, {0,$R_BEND,0.01448}, Pi/2 } { Volume{2}; }
    Rotate { {1,0,0}, {0,$R_BEND,0.01448}, Pi } { Volume{2}; }
    """
const PIN_LEG="Cylinder(3) = {0,$R_BEND,0.01848,0,0.00436,0,$R_TUBE};\n"
bend_volume(sweep,L)=pi^2*R_BEND*R_TUBE^2*sweep/pi+pi*R_TUBE^2*L

@testset "Cylinder tangent to a torus end meridian" begin
    plain="Torus(1) = {0,0,0,$R_BEND,$R_TUBE,Pi/2};\n"
    leg0="Cylinder(2) = {$R_BEND,-0.005,0,0,0.005,0,$R_TUBE};\n"
    fuse(a,b)="v[] = BooleanUnion{ Volume{$a}; Delete; }{ Volume{$b}; Delete; };"
    # (body, analytic volume, surfaces, curves) — Gmsh 4.15.2 reports the
    # same volume and entity counts for each union
    cases=(
        (plain*leg0*fuse(1,2),bend_volume(pi/2,0.005),4,6),
        (plain*leg0*fuse(2,1),bend_volume(pi/2,0.005),4,6),
        # the leg at the other end of the bend
        (plain*"Cylinder(2) = {0,$R_BEND,0,-0.005,0,0,$R_TUBE};\n"*fuse(1,2),
         bend_volume(pi/2,0.005),4,6),
        (PIN_TORUS*fuse(1,2),bend_volume(pi/2,0.01448),4,6),
        (PIN_TORUS*PIN_LEG*fuse(1,"2,3"),bend_volume(pi/2,0.01448+0.00436),5,8),
        # both legs on a 3π/4 bend under an arbitrary rigid motion
        ("Torus(1) = {0,0,0,$R_BEND,$R_TUBE,3*Pi/4};\n"*leg0*"""
         Cylinder(3) = {$R_BEND*Cos(3*Pi/4),$R_BEND*Sin(3*Pi/4),0,
                        -0.003*Sin(3*Pi/4),0.003*Cos(3*Pi/4),0,$R_TUBE};
         Rotate { {1,2,3}, {0.001,-0.002,0.0005}, 0.7 } { Volume{1,2,3}; }
         Translate {0.01,0.02,-0.003} { Volume{1,2,3}; }
         """*fuse(3,"1,2"),bend_volume(3pi/4,0.008),5,9))
    for (body,vol,ns,nc) in cases
        ex=bend_geo(body)
        @test isempty(ex.errors)
        @test length(ex.model.volumes)==1
        @test ex.values["mass"]≈vol rtol=1e-9
        @test length(ex.model.surfaces)==ns
        @test length(ex.model.curves)==nc
    end
end

@testset "Tangent cylinder×torus section certificate" begin
    M=Tessella.Model
    function faces(cyl)
        m=GeoModel()
        add_torus!(m,0.0,0.0,0.0,R_BEND,R_TUBE;tag=1,angle=pi/2)
        add_cylinder!(m,cyl...;tag=2)
        T=M._brep_extract(m,1,"t");C=M._brep_extract(m,2,"t")
        ft=only(f for f in T.faces if f.sg.occ===:torus)
        fc=only(f for f in C.faces if f.sg.occ===:cylinder)
        return C,fc,T,ft
    end
    # touching leg: the shared meridian, exact on both charts
    C,fc,T,ft=faces((R_BEND,-0.005,0.0,0.0,0.005,0.0,R_TUBE))
    s=only(M._brep_sec_cylinder_torus_tangent(C,fc,T,ft,true))
    @test s.closed && s.curve.kind===:circle && s.curve.r≈R_TUBE
    @test all(isapprox.(s.curve.c,(R_BEND,0.0,0.0);atol=1e-15))
    for θ in range(0,2pi;length=9)
        p=M._brep_curve_eval(s.curve,θ)
        @test all(isapprox.(M._brep_surface_eval(fc.sg,M._brep_pc_eval(s.pcA,θ)...),
                            p;atol=1e-15))
        @test all(isapprox.(M._brep_surface_eval(ft.sg,M._brep_pc_eval(s.pcB,θ)...),
                            p;atol=1e-15))
    end
    # a leg reaching past the meridian overlaps the bend and the faces
    # cross along further curves; an off-tangent axis or a different
    # radius is not this contact
    for cyl in ((R_BEND,-0.005,0.0,0.0,0.006,0.0,R_TUBE),
                (R_BEND+1e-4,-0.005,0.0,0.0,0.005,0.0,R_TUBE),
                (R_BEND,-0.005,0.0,0.0,0.005,0.0,0.002))
        @test M._brep_sec_cylinder_torus_tangent(faces(cyl)...,true)===nothing
    end
end

@testset "Closed traces of imprinted circles" begin
    M=Tessella.Model
    m=GeoModel()
    add_torus!(m,0.0,0.0,0.0,R_BEND,R_TUBE;tag=1,angle=pi/2)
    add_cylinder!(m,R_BEND,-0.005,0.0,0.0,0.005,0.0,R_TUBE;tag=2)
    sg=only(f for f in M._brep_extract(m,1,"t").faces if f.sg.occ===:torus).sg
    cy=only(f for f in M._brep_extract(m,2,"t").faces if f.sg.occ===:cylinder).sg
    # a meridian circle whose parameter starts at tube angle 2 crosses the
    # torus's v seam
    u=0.3;v0=2.0
    x=(cos(u),sin(u),0.0);z=(0.0,0.0,1.0)
    X=(cos(v0) .* x) .+ (sin(v0) .* z);Y=(-sin(v0) .* x) .+ (cos(v0) .* z)
    crv=(kind=:circle,c=(R_BEND*cos(u),R_BEND*sin(u),0.0),
         n=M._b3cross(X,Y),x=X,y=Y,r=R_TUBE)
    pc,neg=M._brep_pc_on_surface(sg,crv,0.0,2pi,1e-9,"t")
    @test !neg && hasproperty(pc,:lin2d)
    for t in range(0,2pi;length=13)
        @test all(isapprox.(M._brep_surface_eval(sg,M._brep_pc_eval(pc,t)...),
                            M._brep_curve_eval(crv,t);atol=1e-15))
    end
    # a full circle on a plane returns to its first sample
    pl=(occ=:plane,center=(0.0,0.0,0.0),axis=(0.0,0.0,1.0),
        X=(1.0,0.0,0.0),Y=(0.0,1.0,0.0))
    circ=(kind=:circle,c=(0.1,0.2,0.0),n=(0.0,0.0,1.0),x=(0.6,0.8,0.0),
          y=(-0.8,0.6,0.0),r=0.5)
    pc,neg=M._brep_pc_on_surface(pl,circ,0.0,2pi,1e-9,"t")
    @test hasproperty(pc,:circ2d)
    for t in range(0,2pi;length=13)
        q=M._brep_pc_eval(pc,neg ? -t : t)
        @test all(isapprox.((q...,0.0),M._brep_curve_eval(circ,t);atol=1e-15))
    end
    # a circle running against the cylinder axis, starting off the seam
    a=0.9
    xr=(cos(a) .* cy.X) .+ (sin(a) .* cy.Y)
    n=(-1.0) .* cy.axis
    c=cy.center .+ 0.003 .* cy.axis
    pc=M._brep_pc_circ_on_cylinder(cy,c,n,xr,R_TUBE)
    for t in range(0,2pi;length=13)
        p=c .+ R_TUBE .* (cos(t) .* xr .+ sin(t) .* M._b3cross(n,xr))
        @test all(isapprox.(M._brep_surface_eval(cy,M._brep_pc_eval(pc,t)...),p;
                            atol=1e-15))
    end
end

if Base.JLOptions().compile_enabled==1
    # A larger cylinder around the same tangent axis (the coax fill) is
    # pierced by the tube near the far end of the bend. The pierce outline
    # is a narrow oval in the cylinder's (angle, length) chart; comparing
    # its uv tangents between samples reversed half of them and the fitted
    # section never converged. Gmsh 4.15.2 volumes.
    @testset "Torus tube piercing a coaxial fill cylinder" begin
        ex=bend_geo("""
            Torus(1) = {0,0,0,$R_BEND,$R_TUBE,Pi/2};
            Cylinder(2) = {$R_BEND,-0.01,0,0,0.02,0,0.00351};
            v[] = BooleanFragments{ Volume{1}; Delete; }{ Volume{2}; Delete; };
            """)
        @test isempty(ex.errors)
        m=ex.model
        masses=sort([Tessella.Model._model_occ_get_mass(m,3,t)
                     for t in keys(m.volumes)])
        @test masses≈[4.1858e-9,4.1419608e-8,7.32675149e-7] rtol=1e-4
        # the pieces reassemble each operand: inner+outer bend pieces the
        # quarter torus, inner bend piece+remaining fill the cylinder
        @test masses[1]+masses[2]≈bend_volume(pi/2,0.0) rtol=1e-6
        @test masses[2]+masses[3]≈pi*0.00351^2*0.02 rtol=1e-6
    end

    @testset "Meshed coax centre pin" begin
        exact=bend_volume(pi/2,0.01448+0.00436)
        cross3(a,b)=(a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],a[1]*b[2]-a[2]*b[1])
        dot3(a,b)=sum(a.*b)
        function seg(p,a,b)
            d=b.-a;w=p.-a
            t=clamp(dot3(w,d)/dot3(d,d),0.0,1.0)
            return sqrt(dot3(w.-t.*d,w.-t.*d))
        end
        # quarter arc of the spine: centre C, from C+R·a0 to C+R·a1
        function arc(p,C,a0,a1)
            n=cross3(a0,a1);w=p.-C;h=dot3(w,n);q=w.-h.*n
            dot3(cross3(a0,q),n)>=0 && dot3(cross3(q,a1),n)>=0 ||
                return Inf
            return sqrt((sqrt(dot3(q,q))-R_BEND)^2+h^2)
        end
        axis_distance(p)=min(seg(p,(0.,0.,0.),(0.,0.,0.01448)),
            arc(p,(0.,R_BEND,0.01448),(0.,-1.,0.),(0.,0.,1.)),
            seg(p,(0.,R_BEND,0.01848),(0.,0.00836,0.01848)))
        MT=Tessella.MeshTypes
        errs=Float64[]
        for h in (0.001,0.0005)
            ex=bend_geo(PIN_TORUS*PIN_LEG*
                "v[] = BooleanUnion{ Volume{1}; Delete; }{ Volume{2,3}; Delete; };";
                mesh_dim=3,h=h)
            @test isempty(ex.errors)
            tag=only(keys(ex.model.volumes))
            part=geo_entity_mesh(ex,3,tag)
            mesh=part isa MixedMesh ?
                Tessella.GeoExec._geo_mixed_simplex_mesh(part,"pin") : part
            @test MT.validate(mesh).ok
            X=mesh.coords
            vols=map(1:MT.ntets(mesh)) do k
                a,b,c,d=(Tuple(X[:,mesh.tets[i,k]]) for i in 1:4)
                dot3(b.-a,cross3(c.-a,d.-a))/6
            end
            @test minimum(vols)>0
            push!(errs,abs(sum(vols)-exact)/exact)
            # skin nodes lie on the tube around the pin centreline, or on
            # the two end disks inside it
            skin,_=MT.boundary_faces(mesh.tets)
            off=0.0
            for j in Set(j for f in skin for j in f)
                p=Tuple(X[:,j]);d=axis_distance(p)
                cap=p[3]<=1e-12 || p[2]>=0.00836-1e-12
                off=max(off,cap ? d-R_TUBE : abs(d-R_TUBE))
            end
            @test off<1e-12
        end
        @test errs[2]<0.02 && errs[2]<errs[1]/2
    end
end
end
