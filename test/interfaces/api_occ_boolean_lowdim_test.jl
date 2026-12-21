module OCCBooleanLowDimChecks
using Test,Tessella
const A=Tessella.API

# OCC fragments with curve and point operands (ASCENT embeds its port probe
# lines this way). Every expected value is Gmsh 4.15.2's (Python wheel),
# with getBoundary(combined=false, oriented=true); `out` is compared without
# the repeated entries Gmsh lists once per explorer visit.
bnd(d,t)=Int[s for (_,s) in A.model.get_boundary([(d,t)],false,true)]
tags(d)=Int[t for (_,t) in A.model.get_entities(d)]
uniq(v)=unique(Tuple{Int,Int}[(Int(a),Int(b)) for (a,b) in v])
cyc(a,b)=length(a)==length(b) &&
    any(k->vcat(a[k:end],a[1:k-1])==b,1:length(a))

@testset "OCC fragment with curves and points" begin
    @testset "a line inside a box (ASCENT repro frag_curve.geo)" begin
        path=tempname()*".geo"
        write(path,"""SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 1, 1, 1};
Point(100) = {0.5, 0.5, 0.2, 0.1};
Point(101) = {0.5, 0.5, 0.8, 0.1};
Line(100) = {100, 101};
out() = BooleanFragments{ Volume{1}; Delete; }{ Curve{100}; Point{100, 101}; Delete; };
Physical Volume("air", 1) = {1};
Physical Curve("feed_line", 2) = {100};
""")
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.open(path)
            @test tags(0)==collect(100:109)
            @test tags(1)==collect(100:112)
            @test tags(2)==collect(1:6)
            @test tags(3)==[1]
            @test A.model.get_value(0,102,Float64[])==[0.0,0.0,1.0]
            @test A.model.get_value(0,103,Float64[])==[0.0,0.0,0.0]
            @test bnd(1,100)==[100,101]
            @test bnd(1,101)==[103,102]
            @test bnd(1,112)==[104,108]
            @test bnd(2,1)==[-101,104,103,-102]
            @test bnd(2,6)==[-102,110,106,-112]
            @test bnd(3,1)==[-1,2,-3,4,-5,6]
            emb=A.mesh.get_embedded(3,1)
            @test (1,100) in emb
            # Gmsh also lists the edge's vertices (and the point operands)
            # as embedded in the volume; Tessella keeps them on the edge only
            @test emb==[(1,100)]
            @test bnd(1,only(emb)[2])==[100,101]
            @test A.model.get_entities_for_physical_group(1,2)==[100]
            if Base.JLOptions().compile_enabled==1
                A.mesh.generate(3)
                nn=length(A.mesh.get_nodes()[1])
                ntet=sum(length,A.mesh.get_elements(3)[2])
                ntri=sum(length,A.mesh.get_elements(2)[2])
                nseg=sum(length,A.mesh.get_elements(1)[2])
                # the line is meshed inside the volume: 78 segments (Gmsh's)
                @test nseg==78
                if Sys.ARCH===:x86_64
                    @test (nn,ntri,ntet)==(304,540,892)
                else
                    @test abs(nn-304)<=15 && abs(ntet-892)<=60
                end
            end
        finally
            A.finalize()
            rm(path;force=true)
        end
    end

    @testset "a line lying in a box face" begin
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_box(0,0,0,1,1,1;tag=1)
            occ.add_point(0.2,0.5,0;tag=100);occ.add_point(0.8,0.5,0;tag=101)
            occ.add_line(100,101;tag=100)
            out,mp=occ.fragment([(3,1)],[(1,100),(0,100),(0,101)])
            occ.synchronize()
            # the curve is rebound at its tag, its vertices numbered last
            @test uniq(out)==[(3,1),(2,1),(2,2),(2,3),(2,4),(2,5),(2,6),
                              (1,100),(0,9),(0,10)]
            @test mp==[[(3,1)],[(1,100)],Tuple{Int,Int}[],Tuple{Int,Int}[]]
            @test tags(0)==collect(1:10)
            @test bnd(1,100)==[9,10]
            @test bnd(1,101)==[2,1]
            @test bnd(2,5)==[-104,109,108,-111]
            @test A.mesh.get_embedded(2,5)==[(1,100)]
            @test isempty(A.mesh.get_embedded(3,1))
        finally
            A.finalize()
        end
    end

    @testset "a rectangle cut by three lines" begin
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_rectangle(0,0,0,4,1;tag=1)
            for (k,x) in enumerate((1,2,3))
                occ.add_point(x,0,0;tag=8+2k);occ.add_point(x,1,0;tag=9+2k)
                occ.add_line(8+2k,9+2k;tag=9+k)
            end
            out,mp=occ.fragment([(2,1)],[(1,10),(1,11),(1,12)])
            occ.synchronize()
            @test uniq(out)==[(2,1),(2,2),(2,3),(2,4),(1,10),(1,11),(1,12)]
            @test mp==[[(2,1),(2,2),(2,3),(2,4)],[(1,10)],[(1,11)],[(1,12)]]
            @test tags(0)==collect(1:10)
            @test tags(1)==collect(10:22)
            # four edges a piece, each line between two pieces with opposite
            # signs; where Gmsh starts a piece's wire (and so how it numbers
            # the piece's fresh edges) is not reproduced: piece 1 starts on
            # the rectangle's left edge there
            @test all(s->length(bnd(2,s))==4,1:4)
            for (k,l) in enumerate((10,11,12))
                @test l in bnd(2,k+1) && -l in bnd(2,k) ||
                      -l in bnd(2,k+1) && l in bnd(2,k)
            end
            @test cyc(bnd(2,2),[-10,17,11,16])
            @test cyc(bnd(2,3),[-11,19,12,18])
            @test bnd(2,1)==[13,15,14,10]
            @test bnd(2,4)==[20,22,21,-12]
            for s in 1:4
                @test occ.get_mass(2,s)≈1.0 rtol=1e-12
            end
        finally
            A.finalize()
        end
    end

    @testset "overlapping lines cannot publish an earlier solid split" begin
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_box(0,0,0,1,1,1;tag=1)
            occ.add_box(0.5,0,0,1,1,1;tag=2)
            p=[occ.add_point(x,0.5,0.5) for x in (0.15,0.75,0.25,0.6)]
            lines=[occ.add_line(p[1],p[2]),occ.add_line(p[3],p[4])]
            before=sort(occ.get_entities())
            @test_throws "overlapping" occ.fragment([(3,1),(3,2)],[(1,t) for t in lines])
            @test sort(occ.get_entities())==before
            @test all(t->isapprox(occ.get_mass(3,t),1;rtol=1e-12),1:2)
            occ.synchronize()
            @test tags(3)==[1,2]
        finally
            A.finalize()
        end
    end

    @testset "a crossing close to an endpoint and a short overlap" begin
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            p=[occ.add_point(x,y,0) for (x,y) in
               ((0,0),(1,0),(0.001,-0.5),(0.001,0.5))]
            a=occ.add_line(p[1],p[2])
            b=occ.add_line(p[3],p[4])
            out,mp=occ.fragment([(1,a)],[(1,b)])
            @test out==[(1,1),(1,2),(1,3),(1,4)]
            @test mp==[[(1,1),(1,2)],[(1,3),(1,4)]]
            occ.synchronize()
            v=only(intersect((bnd(1,t) for t in tags(1))...))
            @test A.model.get_value(0,v,Float64[])≈[0.001,0,0] atol=1e-15
        finally
            A.finalize()
        end
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            p=[occ.add_point(x,0,0) for x in (0,1,0.002,0.004)]
            a=occ.add_line(p[1],p[2])
            b=occ.add_line(p[3],p[4])
            before=sort(occ.get_entities())
            @test_throws "overlapping" occ.fragment([(1,a)],[(1,b)])
            @test sort(occ.get_entities())==before
            occ.synchronize()
            @test bnd(1,a)==p[1:2] && bnd(1,b)==p[3:4]
        finally
            A.finalize()
        end
    end

    @testset "edge results at a shared endpoint or a T junction" begin
        for x in (0.0,0.5)
            A.initialize()
            try
                A.option("General.Terminal",0)
                occ=A.model.occ
                p=[occ.add_point(a,b,0;tag=t) for (a,b,t) in
                   ((0,0,10),(1,0,11),(x,0,100),(x,1,101))]
                a=occ.add_line(p[1],p[2])
                b=occ.add_line(p[3],p[4])
                out,mp=occ.fragment([(1,a)],[(1,b)])
                occ.synchronize()
                @test out==(x==0 ? [(1,1),(1,2)] : [(1,3),(1,4),(1,2)])
                @test out==vcat(mp...)
                @test tags(0)==(x==0 ? [1,2,3] : [100,101,102,103])
                @test length(intersect((bnd(1,t) for (_,t) in out)...))==1
            finally
                A.finalize()
            end
        end
    end

    @testset "a second fragment splits an already embedded line" begin
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            v=occ.add_box(0,0,0,1,1,1)
            a=occ.add_point(0.5,0.5,0.2)
            b=occ.add_point(0.5,0.5,0.8)
            c=occ.add_line(a,b)
            occ.fragment([(3,v)],[(1,c)])
            occ.synchronize()
            @test A.mesh.get_embedded(3,v)==[(1,c)]
            p=occ.add_point(0.5,0.5,0.5)
            out,mp=occ.fragment([(3,v)],[(0,p)])
            occ.synchronize()
            @test mp==[[(3,v)],[(0,p)]]
            pieces=filter(e->first(e)==1,out)
            @test pieces==[(1,26),(1,27)]
            @test filter(e->first(e)==1,A.mesh.get_embedded(3,v))==pieces
            @test bnd(1,26)==[a,p] && bnd(1,27)==[p,b]
            @test occ.get_mass(3,v)≈1.0
        finally
            A.finalize()
        end
    end

    @testset "coincident point operands share an image" begin
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            p=occ.add_point(0,0,0;tag=3)
            q=occ.add_point(0,0,0;tag=2)
            occ.synchronize()
            out,mp=occ.fragment([(0,p)],[(0,q)])
            @test out==[(0,p)]
            @test mp==[[(0,p)],[(0,p)]]
            @test occ.get_entities(0)==out
            occ.synchronize()
            @test tags(0)==[p]
        finally
            A.finalize()
        end
        # A point named explicitly keeps its tag when incident curves
        # with coincident endpoints are both rebound.
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_point(0,0,0;tag=10)
            occ.add_point(1,0,0;tag=11)
            occ.add_point(0,0,0;tag=100)
            occ.add_point(0,1,0;tag=101)
            a=occ.add_line(10,11)
            b=occ.add_line(100,101)
            out,mp=occ.fragment([(1,a)],[(1,b),(0,100)])
            occ.synchronize()
            @test out==[(1,a),(1,b),(0,100),(0,101),(0,102)]
            @test mp==[[(1,a)],[(1,b)],[(0,100)]]
            @test bnd(1,a)==[100,101] && bnd(1,b)==[100,102]
            @test tags(0)==[100,101,102]
        finally
            A.finalize()
        end
    end

    @testset "a closed interior cut cannot be published as embedded edges" begin
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            f=occ.add_rectangle(0,0,0,1,1)
            p=[occ.add_point(x,y,0) for (x,y) in
               ((0.2,0.2),(0.8,0.2),(0.8,0.8),(0.2,0.8))]
            edges=[(1,occ.add_line(p[i],p[mod1(i+1,4)])) for i in 1:4]
            before=sort(occ.get_entities())
            @test_throws "closed chain" occ.fragment([(2,f)],edges)
            @test sort(occ.get_entities())==before
            occ.synchronize()
            @test isempty(A.mesh.get_embedded(2,f))
            @test occ.get_mass(2,f)≈1.0
        finally
            A.finalize()
        end
    end

    @testset "two crossing lines; a radial line across an annulus" begin
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_point(0,0,0;tag=1);occ.add_point(1,1,0;tag=2)
            occ.add_point(0,1,0;tag=3);occ.add_point(1,0,0;tag=4)
            occ.add_line(1,2;tag=1);occ.add_line(3,4;tag=2)
            out,mp=occ.fragment([(1,1)],[(1,2)])
            @test out==[(1,1),(1,2),(1,3),(1,4)]
            @test mp==[[(1,1),(1,2)],[(1,3),(1,4)]]
            occ.synchronize()
            @test bnd(1,1)==[1,2] && bnd(1,2)==[2,3]
            @test bnd(1,3)==[4,2] && bnd(1,4)==[2,5]
            @test A.model.get_value(0,2,Float64[])≈[0.5,0.5,0.0] atol=1e-15
        finally
            A.finalize()
        end
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_disk(0,0,0,2,2;tag=1);occ.add_disk(0,0,0,1,1;tag=2)
            occ.cut([(2,1)],[(2,2)])
            occ.add_point(2,0,0;tag=100);occ.add_point(1,0,0;tag=101)
            occ.add_line(100,101;tag=100)
            out,mp=occ.fragment([(2,1)],[(1,100),(0,100),(0,101)])
            occ.synchronize()
            @test uniq(out)==[(2,1),(1,100),(1,101),(1,102),(0,100),(0,101)]
            @test mp==[[(2,1)],[(1,100)],[(0,100)],[(0,101)]]
            @test tags(0)==[100,101]
            @test tags(1)==[100,101,102]
            @test bnd(1,101)==[100,100] && bnd(1,102)==[101,101]
            @test bnd(2,1)==[101,-102]
            @test A.mesh.get_embedded(2,1)==[(1,100)]
        finally
            A.finalize()
        end
    end

    @testset "a line through two boxes sharing a face" begin
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_box(0,0,0,1,1,1;tag=1);occ.add_box(1,0,0,1,1,1;tag=2)
            occ.add_point(0.5,0.5,0.5;tag=100);occ.add_point(1.5,0.5,0.5;tag=101)
            occ.add_line(100,101;tag=100)
            out,mp=occ.fragment([(3,1),(3,2)],[(1,100),(0,100),(0,101)])
            occ.synchronize()
            @test mp==[[(3,1)],[(3,2)],[(1,21),(1,22)],Tuple{Int,Int}[],
                       Tuple{Int,Int}[]]
            @test tags(1)[end-1:end]==[21,22]
            @test tags(0)==collect(1:15)
            @test A.model.get_value(0,14,Float64[])==[1.0,0.5,0.5]
            @test bnd(1,21)==[13,14] && bnd(1,22)==[14,15]
            @test (1,21) in A.mesh.get_embedded(3,1)
            @test (1,22) in A.mesh.get_embedded(3,2)
            @test A.mesh.get_embedded(2,2)==[(0,14)]
            @test occ.get_mass(3,1)≈1.0 rtol=1e-12
        finally
            A.finalize()
        end
    end
end

@testset "Point and curve fragments reach B-spline host faces" begin
    # The hit and piercing tests once took analytic faces only: a line
    # through a B-spline surface came back uncut and unembedded, and a line
    # through a cylinder converted to NURBS was embedded whole in the
    # volume, which then failed to mesh; a stopgap refused both. Gmsh
    # 4.15.2 splits the lines (in 2 and 3 pieces); operands clear of the
    # face are left alone.
    function bsurf(occ)
        tags=Int[]
        for j in 0:3, i in 0:3
            push!(tags,occ.add_point(Float64(i),Float64(j),0.3*sin(i)*cos(j)))
        end
        return occ.add_bspline_surface(tags,4)
    end
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        s=bsurf(occ)
        l=occ.add_line(occ.add_point(1.5,1.5,-1.0),occ.add_point(1.5,1.5,2.0))
        occ.synchronize()
        out,mp=occ.fragment([(2,s)],[(1,l)])
        @test mp==[[(2,1)],[(1,1),(1,2)]]
        far=occ.add_line(occ.add_point(10.0,10.0,-1.0),occ.add_point(10.0,10.0,2.0))
        out,mp=occ.fragment([(2,s)],[(1,far)])
        @test (1,far) in out && (2,s) in out && mp==[[(2,s)],[(1,far)]]
        A.model.add("converted")
        v=occ.add_cylinder(0,0,0,0,0,2,1.0); occ.convert_to_nurbs([(3,v)])
        l=occ.add_line(occ.add_point(-2,0.3,1.0),occ.add_point(2,0.3,1.0))
        occ.synchronize()
        out,mp=occ.fragment([(3,v)],[(1,l)])
        @test mp==[[(3,1)],[(1,4),(1,5),(1,6)]]
    finally
        A.finalize()
    end
end

@testset "Point and curve fragments with B-spline and natural host faces" begin
    # Gmsh 4.15.2 (Python wheel) cuts and embeds on tensor patches as on
    # analytic faces: the piercing point of a line splits it and is embedded
    # in the face, whose boundary is renumbered after the pieces; a point on
    # the patch is embedded, one 1e-3 off it stays free, one on a boundary
    # edge splits that edge. A face without wires (a BREP natural face) is
    # bounded by its surface's natural domain.
    function bsurf(occ;z=(i,j)->0.3*sin(i)*cos(j))
        ts=Int[]
        for j in 0:3, i in 0:3
            push!(ts,occ.add_point(Float64(i),Float64(j),z(i,j)))
        end
        return occ.add_bspline_surface(ts,4)
    end
    fixture(name)=joinpath(@__DIR__,"..","fixtures",name)
    # boundary edge lengths of the patch, its sides x=0, y=0, x=3, y=3
    sides=[3.0,3.029193265,3.001197183,3.028616796]
    @testset "a line piercing a B-spline surface" begin
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            s=bsurf(occ)
            l=occ.add_line(occ.add_point(1.5,1.5,-1.0),occ.add_point(1.5,1.5,2.0);
                           tag=100)
            occ.synchronize()
            out,mp=occ.fragment([(2,s)],[(1,l)])
            occ.synchronize()
            @test uniq(out)==[(2,1),(1,1),(1,2),(1,3),(1,4),(1,5),(1,6)]
            @test mp==[[(2,1)],[(1,1),(1,2)]]
            @test tags(0)==collect(1:23) && tags(1)==collect(1:6)
            @test bnd(1,1)==[17,18] && bnd(1,2)==[18,19]
            @test sort(abs.(bnd(2,1)))==[3,4,5,6]
            @test sort([occ.get_mass(1,t) for t in 3:6])≈sort(sides) rtol=1e-9
            @test A.mesh.get_embedded(2,1)==[(0,18)]
            @test A.model.get_value(0,18,Float64[])≈
                [1.5,1.5,0.0096695833514841567] atol=1e-12
            @test occ.get_mass(1,1)+occ.get_mass(1,2)≈3.0 rtol=1e-14
            # the face's parameters at its renumbered corners moved with
            # them: the piercing vertex took the tag of an old corner
            @test A.model.reparametrize_on_surface(0,18,Float64[],1)≈
                [0.5,0.5] atol=1e-12
            if Base.JLOptions().compile_enabled==1
                A.option("Mesh.MeshSizeMax",0.3)
                A.mesh.generate(2)
                nn=length(A.mesh.get_nodes()[1])
                ntri=sum(length,A.mesh.get_elements(2)[2])
                # Gmsh 4.15.2: 176 nodes, 254 triangles
                if Sys.ARCH===:x86_64
                    @test (nn,ntri)==(176,254)
                else
                    @test abs(nn-176)<=10 && abs(ntri-254)<=20
                end
                _,_,enodes=A.mesh.get_elements(2,1)
                @test only(A.mesh.get_nodes(0,18)[1]) in vcat(enodes...)
            end
        finally
            A.finalize()
        end
    end
    @testset "points on, off and on the boundary of a B-spline surface" begin
        for (case,uv,dz) in ((:on,(0.4,0.6),0.0),(:off,(0.4,0.6),1e-3),
                             (:edge,(0.3,0.0),0.0))
            A.initialize()
            try
                A.option("General.Terminal",0)
                occ=A.model.occ
                s=bsurf(occ)
                occ.synchronize()
                xyz=A.model.get_value(2,s,collect(uv))
                p=occ.add_point(xyz[1],xyz[2],xyz[3]+dz;tag=100)
                occ.synchronize()
                out,mp=occ.fragment([(2,s)],[(0,p)])
                occ.synchronize()
                @test mp==[[(2,1)],[(0,100)]]
                if case===:on
                    @test uniq(out)==[(2,1),(1,1),(1,2),(1,3),(1,4),(0,100)]
                    @test tags(0)==vcat(1:16,100:104)
                    @test A.mesh.get_embedded(2,1)==[(0,100)]
                    @test sort([occ.get_mass(1,t) for t in 1:4])≈sort(sides) rtol=1e-9
                    if Base.JLOptions().compile_enabled==1
                        A.option("Mesh.MeshSizeMax",0.3)
                        A.mesh.generate(2)
                        # Gmsh 4.15.2: 168 nodes, 260 triangles
                        nn=length(A.mesh.get_nodes()[1])
                        ntri=sum(length,A.mesh.get_elements(2)[2])
                        @test Sys.ARCH===:x86_64 ? (nn,ntri)==(168,260) :
                            abs(nn-168)<=10 && abs(ntri-260)<=20
                    end
                elseif case===:off
                    @test uniq(out)==[(2,1),(0,100)]
                    @test tags(0)==vcat(1:20,100)
                    @test isempty(A.mesh.get_embedded(2,1))
                else
                    @test uniq(out)==[(2,1),(1,1),(1,2),(1,3),(1,4),(1,5),(0,100)]
                    @test length(bnd(2,1))==5
                    halves=[t for t in 1:5 if 100 in bnd(1,t)]
                    @test sort([occ.get_mass(1,t) for t in halves])≈
                        [0.9155339041,2.113659361] rtol=1e-9
                    @test isempty(A.mesh.get_embedded(2,1))
                end
            finally
                A.finalize()
            end
        end
    end
    @testset "a line through a cylinder converted to NURBS" begin
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_cylinder(0,0,0,0,0,2,1.0;tag=1)
            occ.convert_to_nurbs([(3,1)])
            occ.add_point(-2,0.3,1.0;tag=100);occ.add_point(2,0.3,1.0;tag=101)
            occ.add_line(100,101;tag=100)
            out,mp=occ.fragment([(3,1)],[(1,100)])
            occ.synchronize()
            @test uniq(out)==[(3,1),(2,1),(2,2),(2,3),(1,4),(1,5),(1,6)]
            @test mp==[[(3,1)],[(1,4),(1,5),(1,6)]]
            @test bnd(1,4)==[3,4] && bnd(1,5)==[4,5] && bnd(1,6)==[5,6]
            @test A.mesh.get_embedded(2,1)==[(0,4),(0,5)]
            @test A.mesh.get_embedded(3,1)==[(1,5)]
            x=sqrt(1-0.3^2)
            @test A.model.get_value(0,4,Float64[])≈[-x,0.3,1.0] atol=1e-12
            @test A.model.get_value(0,5,Float64[])≈[x,0.3,1.0] atol=1e-12
            @test occ.get_mass(1,5)≈2x rtol=1e-12
        finally
            A.finalize()
        end
    end
    @testset "a line through a sphere converted to NURBS" begin
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_sphere(0,0,0,1.0;tag=1)
            occ.convert_to_nurbs([(3,1)])
            occ.add_point(-2,0.2,0.1;tag=100);occ.add_point(2,0.2,0.1;tag=101)
            occ.add_line(100,101;tag=100)
            out,mp=occ.fragment([(3,1)],[(1,100)])
            occ.synchronize()
            @test uniq(out)==[(3,1),(2,1),(1,4),(1,5),(1,6)]
            @test mp==[[(3,1)],[(1,4),(1,5),(1,6)]]
            @test A.mesh.get_embedded(2,1)==[(0,4),(0,5)]
            @test A.mesh.get_embedded(3,1)==[(1,5)]
            @test occ.get_mass(1,5)≈2*sqrt(1-0.2^2-0.1^2) rtol=1e-9
        finally
            A.finalize()
        end
    end
    @testset "a natural plane face is bounded by its domain" begin
        for (xyz,inside) in (((0.3,0.4,0.0),true),((5.0,0.4,0.0),false),
                             ((0.5,1.5,0.0),false),((1.0,0.5,0.0),true))
            A.initialize()
            try
                A.option("General.Terminal",0)
                occ=A.model.occ
                occ.import_shapes(fixture("brep_native_natural_plane.brep"))
                occ.synchronize()
                s=only(tags(2))
                p=occ.add_point(xyz...;tag=100)
                out,mp=occ.fragment([(2,s)],[(0,p)])
                occ.synchronize()
                @test uniq(out)==[(2,1),(0,100)] && mp==[[(2,1)],[(0,100)]]
                @test A.mesh.get_embedded(2,1)==(inside ? [(0,100)] : Tuple{Int,Int}[])
            finally
                A.finalize()
            end
        end
        for (x,pierce) in ((0.3,true),(3.3,false))
            A.initialize()
            try
                A.option("General.Terminal",0)
                occ=A.model.occ
                occ.import_shapes(fixture("brep_native_natural_plane.brep"))
                occ.synchronize()
                s=only(tags(2))
                l=occ.add_line(occ.add_point(x,0.4,-1.0;tag=100),
                               occ.add_point(x,0.4,1.0;tag=101);tag=100)
                out,mp=occ.fragment([(2,s)],[(1,l)])
                occ.synchronize()
                if pierce
                    @test uniq(out)==[(2,1),(1,1),(1,2)]
                    @test mp==[[(2,1)],[(1,1),(1,2)]]
                    @test bnd(1,1)==[1,2] && bnd(1,2)==[2,3]
                    @test A.mesh.get_embedded(2,1)==[(0,2)]
                    @test A.model.get_value(0,2,Float64[])≈[0.3,0.4,0.0] atol=1e-14
                else
                    @test uniq(out)==[(2,1),(1,100)] && mp==[[(2,1)],[(1,100)]]
                    @test isempty(A.mesh.get_embedded(2,1))
                end
            finally
                A.finalize()
            end
        end
    end
    @testset "a curve cutting a B-spline face apart is refused unchanged" begin
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            s=bsurf(occ;z=(i,j)->0.0)
            l=occ.add_line(occ.add_point(1,-1,0),occ.add_point(1,4,0))
            occ.synchronize()
            m=A.CURRENT[]; k0=deepcopy(m.occ_kernel)
            # Gmsh splits the flat patch in two (areas 3 and 6)
            @test_throws "non-planar" occ.fragment([(2,s)],[(1,l)])
            @test m.occ_kernel==k0
        finally
            A.finalize()
        end
    end
end

@testset "Curve-curve crossings the sampled search missed" begin
    # Gmsh 4.15.2 splits both curves at every crossing. The search sampled
    # one curve 64 times against the other and refined interior local
    # minima of the distance closer than twice the first sample's chord: a
    # crossing in the first or last sample interval, a B-spline whose
    # parameter speed varies along it, a small loop crossed twice between
    # two samples of a long line, and the extreme of a rotated ellipse
    # outside its sampled box were left uncut. Where Gmsh's numbers are off
    # the exact ones, the exact ones are pinned.
    P(occ,x,y)=occ.add_point(x,y,0.0)
    L(occ,a,b)=occ.add_line(P(occ,a...),P(occ,b...))
    function fragged(build)
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            a,b=build(occ)
            occ.synchronize()
            out,mp=occ.fragment([(1,a)],[(1,b)])
            occ.synchronize()
            # the vertices the two curves' pieces share
            shared=sort(collect(intersect(
                Set(v for (_,t) in mp[1] for v in bnd(1,t)),
                Set(v for (_,t) in mp[2] for v in bnd(1,t)))))
            pts=[A.model.get_value(0,v,Float64[]) for v in shared]
            return uniq(out),mp,pts,
                [occ.get_mass(1,t) for (_,t) in vcat(mp...)]
        finally
            A.finalize()
        end
    end
    two=[[(1,1),(1,2)],[(1,3),(1,4)]]
    three=[[(1,1),(1,2),(1,3)],[(1,4),(1,5),(1,6)]]
    @testset "a crossing 0.005 rad from an arc's start or end" begin
        out,mp,pts,_=fragged(occ->(occ.add_circle_arc(P(occ,1,0),P(occ,0,0),
            P(occ,0,1)),L(occ,(cos(0.005),-0.5),(cos(0.005),0.5))))
        @test mp==two && length(out)==4
        # on the line x=x0: y=sqrt((1-x0)(1+x0)) (Gmsh's y is 3.7e-14 off it)
        x0=cos(0.005)
        @test only(pts)≈[x0,sqrt((1-x0)*(1+x0)),0.0] atol=1e-13
        out,mp,pts,_=fragged(occ->(occ.add_circle_arc(P(occ,1,0),P(occ,0,0),
            P(occ,0,1)),L(occ,(-0.5,cos(0.005)),(0.5,cos(0.005)))))
        @test mp==two
        @test only(pts)≈[sin(0.005),cos(0.005),0.0] atol=1e-14
        # an arc crossing a line 0.003 from the line's end
        out,mp,pts,_=fragged(occ->(L(occ,(0.0,0.0),(1.0,0.0)),
            occ.add_circle(1.497,0,0,0.5;angle1=2.0,angle2=4.0)))
        @test mp==two
        @test only(pts)≈[0.997,0.0,0.0] atol=1e-14
        # an ellipse arc crossed near both of its ends by one line
        out,mp,pts,_=fragged(occ->(occ.add_ellipse(0,0,0,2.0,1.0;angle1=0.0,
            angle2=pi),L(occ,(-2.2,0.01),(2.2,0.01))))
        @test mp==three && length(pts)==2
        @test all(p->abs(p[2]-0.01)<=1e-14 && abs(p[1]^2/4+p[2]^2-1)<=1e-13,pts)
    end
    @testset "a B-spline with uneven parameter speed" begin
        out,mp,pts,m=fragged(occ->(occ.add_bspline([occ.add_point(p...) for p in
            ((0,0,0),(0.01,0.01,0),(0.02,0,0),(3,0.5,0),(3.01,0.51,0),(3.02,0.5,0))]),
            L(occ,(1.5,-1),(1.5,2))))
        @test mp==two
        @test only(pts)≈[1.5,0.24895010786692884,0.0] atol=1e-12
        # the pieces' lengths by 16-point Gauss-Legendre on 3000 panels:
        # 1.52126349601186 and 1.54245109524419 (Gmsh's getMass reads
        # 1.521263479656485 and 1.5424509575905883)
        @test m[1:2]≈[1.52126349601186,1.54245109524419] rtol=1e-12
    end
    @testset "a small circle crossed twice between two samples of a line" begin
        out,mp,pts,m=fragged(occ->(L(occ,(-5,0.003),(5,0.003)),
            occ.add_circle(0.37,0,0,0.01)))
        @test mp==three
        x=sqrt(1e-4-0.003^2)
        @test sort(pts)≈[[0.37-x,0.003,0.0],[0.37+x,0.003,0.0]] atol=1e-14
        @test sum(m[4:6])≈2pi*0.01 rtol=1e-12
    end
    @testset "a line across a rotated ellipse's extreme" begin
        out,mp,pts,_=fragged(occ->begin
            e=occ.add_ellipse(0,0,0,2.0,1.0)
            occ.rotate([(1,e)],0,0,0,0,0,1,deg2rad(10))
            xm=sqrt((2cos(deg2rad(10)))^2+sin(deg2rad(10))^2)
            (e,L(occ,(xm-0.001,-0.3),(xm-0.001,0.6)))
        end)
        @test mp==three && length(pts)==2
    end
    @testset "B-spline crossings polished to the intersection" begin
        out,mp,pts,m=fragged(occ->(
            occ.add_bspline([P(occ,x,y) for (x,y) in ((0,0),(1,1),(2,-0.5),(3,0.5))]),
            occ.add_bspline([P(occ,x,y) for (x,y) in ((0.2,1),(1,-1),(2.2,1.2),(2.8,-0.6))])))
        @test mp==[[(1,1),(1,2),(1,3),(1,4)],[(1,5),(1,6),(1,7),(1,8)]]
        # the intersections of the two cubic Bezier curves by Newton in
        # 200-bit arithmetic (Gmsh's points are up to 4.0e-8 off them)
        @test sort(pts)≈[[0.59942107479887707,0.33988404734664979,0.0],
                         [1.8730619091230576,0.16634951556223901,0.0],
                         [2.2208899469299905,0.13915413491608139,0.0]] atol=1e-13
    end
    @testset "tangency, near miss and overlap" begin
        # a line tangent to a circle touches it at one vertex
        out,mp,pts,_=fragged(occ->(occ.add_circle(0,0,0,1.0),L(occ,(-2,1),(2,1))))
        @test mp==two
        @test only(pts)≈[0.0,1.0,0.0] atol=1e-7
        out,mp,pts,_=fragged(occ->(occ.add_circle(0,0,0,1.0),
            L(occ,(-2,1+1e-6),(2,1+1e-6))))
        @test mp==[[(1,1)],[(1,2)]] && isempty(pts)
        # a line tangent to a circle at the circle's own vertex: that vertex
        # splits the line and leaves the circle whole (the tangency stays
        # within the tolerance 4.5e-4 along the circle, and a contact
        # refined 1.0e-7 off the vertex once split off a 1e-7 edge)
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_circle(0,0,0,1.0;tag=10)
            occ.add_line(occ.add_point(1,-1,0;tag=100),occ.add_point(1,1,0;tag=101);
                         tag=20)
            out,mp=occ.fragment([(1,10)],[(1,20)])
            occ.synchronize()
            @test out==[(1,10),(1,11),(1,12)]
            @test mp==[[(1,10)],[(1,11),(1,12)]]
            @test occ.get_mass(1,10)≈2pi rtol=1e-14
            @test occ.get_mass(1,11)≈1.0 && occ.get_mass(1,12)≈1.0
            @test bnd(1,11)==[2,1] && bnd(1,12)==[1,3]
        finally
            A.finalize()
        end
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            a=occ.add_circle(0,0,0,1.0;angle1=0.0,angle2=1.5)
            b=occ.add_circle(0,0,0,1.0;angle1=1.0,angle2=2.5)
            occ.synchronize()
            before=sort(occ.get_entities())
            # Gmsh shares the common arc; not supported here
            @test_throws "overlapping" occ.fragment([(1,a)],[(1,b)])
            @test sort(occ.get_entities())==before
        finally
            A.finalize()
        end
    end
end

@testset "Split closed curves and rebuilt sheets numbered like Gmsh" begin
    # Gmsh 4.15.2 numbers the pieces of a split closed curve in parameter
    # order from the curve's own vertex (OpenCASCADE's pave blocks): a point
    # at angle 4.0 on a unit circle makes [0,4] Curve 1. A sheet that only
    # gains vertices or split boundary edges keeps its wire (the draft face):
    # its fresh edges number in that order, each split edge's pieces in
    # parameter order, each edge's vertices in its own direction. The pieces
    # were numbered from the first cut, and such sheets first, last,
    # second, ... over the wire.
    function frag(build)
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            out,mp=build(occ)
            occ.synchronize()
            return uniq(out),mp,
                Dict(t=>occ.get_mass(1,t) for t in tags(1)),
                Dict(t=>bnd(2,t) for t in tags(2)),
                Dict(t=>bnd(1,t) for t in tags(1))
        finally
            A.finalize()
        end
    end
    @testset "free circles and ellipses" begin
        out,mp,m,_,b=frag(occ->begin
            occ.add_circle(0,0,0,1.0;tag=10)
            occ.add_point(cos(4.0),sin(4.0),0;tag=100)
            occ.fragment([(1,10)],[(0,100)])
        end)
        @test mp==[[(1,1),(1,2)],[(0,100)]]
        @test [m[1],m[2]]≈[4.0,2pi-4] rtol=1e-12
        @test b[1]==[101,100] && b[2]==[100,101]
        for order in ((1.0,4.0),(4.0,1.0))
            out,mp,m,_,_=frag(occ->begin
                occ.add_circle(0,0,0,1.0;tag=10)
                occ.add_point(cos(order[1]),sin(order[1]),0;tag=100)
                occ.add_point(cos(order[2]),sin(order[2]),0;tag=101)
                occ.fragment([(1,10)],[(0,100),(0,101)])
            end)
            @test mp==[[(1,1),(1,2),(1,3)],[(0,100)],[(0,101)]]
            @test [m[1],m[2],m[3]]≈[1.0,3.0,2pi-4] rtol=1e-12
        end
        # the circle's own vertex is the first one bound
        out,mp,m,_,b=frag(occ->begin
            occ.add_circle(0,0,0,1.0;tag=10)
            occ.add_point(-2,0.5,0;tag=100);occ.add_point(2,0.5,0;tag=101)
            occ.add_line(100,101;tag=20)
            occ.fragment([(1,10)],[(1,20)])
        end)
        @test mp==[[(1,1),(1,2),(1,3)],[(1,4),(1,5),(1,6)]]
        @test [m[1],m[2],m[3]]≈[pi/6,2pi/3,7pi/6] rtol=1e-12
        @test b[1]==[1,2] && b[2]==[2,3] && b[3]==[3,1]
        @test b[4]==[4,3] && b[5]==[3,2] && b[6]==[2,5]
        out,mp,m,_,_=frag(occ->begin
            occ.add_ellipse(0,0,0,2.0,1.0;tag=10)
            occ.add_point(2cos(2.5),sin(2.5),0;tag=100)
            occ.fragment([(1,10)],[(0,100)])
        end)
        @test mp==[[(1,1),(1,2)],[(0,100)]]
        # Gmsh 4.095897993 and 5.592596576: its ellipse lengths are 1e-8
        # and 8e-6 relative long; 9.688448220547675 is the perimeter
        @test m[1]≈4.0958979355 rtol=1e-9
        @test m[1]+m[2]≈9.688448220547675 rtol=1e-12
        # a point object and a circle tool; a line ending on the circle
        out,mp,m,_,_=frag(occ->begin
            occ.add_circle(0,0,0,1.0;tag=10,angle1=0.0,angle2=2pi)
            occ.add_point(cos(2.0),sin(2.0),0;tag=100)
            occ.fragment([(0,100)],[(1,10)])
        end)
        @test mp==[[(0,100)],[(1,1),(1,2)]]
        @test m[1]≈2.0 rtol=1e-12
        out,mp,m,_,b=frag(occ->begin
            occ.add_circle(0,0,0,1.0;tag=10)
            occ.add_point(cos(1.0),sin(1.0),0;tag=100);occ.add_point(0.0,0.0,0;tag=101)
            occ.add_line(100,101;tag=20)
            occ.fragment([(1,10)],[(1,20)])
        end)
        @test out==[(1,21),(1,22),(1,20)] && mp==[[(1,21),(1,22)],[(1,20)]]
        @test m[21]≈1.0 rtol=1e-12
        @test b[21]==[102,100]
        # two crossing circles, and two circles crossed by one line
        out,mp,m,_,_=frag(occ->begin
            occ.add_circle(0,0,0,1.0;tag=10);occ.add_circle(1.2,0.4,0,0.9;tag=11)
            occ.fragment([(1,10)],[(1,11)])
        end)
        @test [m[t] for t in 1:6]≈[1.106508093,4.713670231,0.4630069838,
                                   2.304334312,1.62534915,1.725183314] rtol=1e-8
        out,mp,m,_,_=frag(occ->begin
            occ.add_circle(0,0,0,1.0;tag=10);occ.add_circle(3,0,0,1.0;tag=11)
            occ.add_line(occ.add_point(-2,0.3,0;tag=100),
                         occ.add_point(5,0.3,0;tag=101);tag=20)
            occ.fragment([(1,10),(1,11)],[(1,20)])
        end)
        @test [m[t] for t in 1:6]≈[0.304692654,2.532207346,3.446285308,
                                   0.304692654,2.532207346,3.446285308] rtol=1e-8
    end
    @testset "sheets that only gain vertices or split boundary edges" begin
        out,mp,m,s,_=frag(occ->begin
            occ.add_disk(0,0,0,1,1;tag=1)
            occ.add_point(cos(2.0),sin(2.0),0;tag=100)
            occ.fragment([(2,1)],[(0,100)])
        end)
        @test mp==[[(2,1)],[(0,100)]]
        @test [m[1],m[2]]≈[2.0,2pi-2] rtol=1e-12
        # the disk's wire runs from the circle's vertex: [0,2] then [2,2pi]
        @test s[1]==[1,2]
        out,mp,m,s,_=frag(occ->begin
            occ.add_disk(0,0,0,1,1;tag=1)
            occ.add_point(cos(4.0),sin(4.0),0;tag=100)
            occ.add_point(cos(1.0),sin(1.0),0;tag=101)
            occ.fragment([(2,1)],[(0,100),(0,101)])
        end)
        @test [m[1],m[2],m[3]]≈[1.0,3.0,2pi-4] rtol=1e-12
        @test s[1]==[1,2,3]
        # a hole circle split at angle 1: [0,1] first, its wire from the cut
        out,mp,m,s,_=frag(occ->begin
            occ.add_disk(0,0,0,2,2;tag=1);occ.add_disk(0,0,0,1,1;tag=2)
            occ.cut([(2,1)],[(2,2)])
            occ.add_point(cos(1.0),sin(1.0),0;tag=100)
            occ.fragment([(2,1)],[(0,100)])
        end)
        @test mp==[[(2,1)],[(0,100)]] && s[1]==[1,-2,-3]
        @test [m[2],m[3]]≈[1.0,2pi-1] rtol=1e-12
        out,mp,m,s,b=frag(occ->begin
            occ.add_rectangle(0,0,0,3,2;tag=1)
            occ.add_point(3.0,1.2,0;tag=100);occ.add_point(1.0,0,0;tag=101)
            occ.fragment([(2,1)],[(0,100),(0,101)])
        end)
        @test s[1]==[1,2,3,4,5,6]
        @test [m[t] for t in 1:6]≈[1,2,1.2,0.8,3,2] rtol=1e-12
        @test b[1]==[102,101] && b[3]==[103,100]
        # a B-spline patch: its sides keep their wire order and direction
        out,mp,m,s,b=frag(occ->begin
            ts=Int[]
            for j in 0:3, i in 0:3
                push!(ts,occ.add_point(Float64(i),Float64(j),0.3*sin(i)*cos(j)))
            end
            f=occ.add_bspline_surface(ts,4)
            occ.synchronize()
            xyz=A.model.get_value(2,f,[0.45,0.55])
            occ.fragment([(2,f)],[(0,occ.add_point(xyz...;tag=100))])
        end)
        @test s[1]==[-1,2,3,-4] && b[1]==[101,102] && b[4]==[102,104]
        @test [m[t] for t in 1:4]≈[3.0,3.029193265,3.001197183,3.028616796] rtol=1e-9
    end
    @testset "a chord cutting a disk" begin
        out,mp,_,s,_=frag(occ->begin
            occ.add_disk(0,0,0,1,1;tag=1)
            occ.add_point(-2,0.5,0;tag=100);occ.add_point(2,0.5,0;tag=101)
            occ.add_line(100,101;tag=100)
            occ.fragment([(2,1)],[(1,100)])
        end)
        @test mp==[[(2,1),(2,2)],[(1,5),(1,2),(1,6)]]
        @test s[1]==[1,3,-2]
    end
end

end
