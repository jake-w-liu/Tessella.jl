using Test, Tessella
using Tessella.MeshTypes: Mesh, nnodes
using Tessella.RecoverCDT: recover_constrained_cdt

# The embedded entities must be present exactly, whatever the size and place of the body.
@testset "exact recovery of entities inside a volume" begin
    function box(s,o)
        X=[0 1 1 0 0 1 1 0;0 0 1 1 0 0 1 1;0 0 0 0 1 1 1 1]
        T=[1 1 5 5 1 1 2 2 3 3 4 4;3 4 6 7 2 6 3 7 4 8 1 5;2 3 7 8 6 5 7 6 8 7 5 8]
        return Mesh(o .+ s .* Float64.(X);tris=Int32.(T))
    end
    exact(p)=Rational{BigInt}.(p)
    sub(a,b)=a.-b
    cross3(a,b)=(a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],a[1]*b[2]-a[2]*b[1])
    dot3(a,b)=sum(a.*b)
    node(m,i)=exact(Tuple(m.coords[:,i]))
    volume(m)=sum(axes(m.tets,2)) do t
        a,b,c,d=(node(m,i) for i in m.tets[:,t])
        dot3(sub(b,a),cross3(sub(c,a),sub(d,a)))//6
    end
    # Length of the edges on a segment, as a part of the segment.
    function covered(m,a,b)
        a,b=exact(a),exact(b);d=sub(b,a);dd=dot3(d,d)
        at=Dict{Int32,Rational{BigInt}}()
        for i in 1:nnodes(m)
            q=sub(node(m,i),a);s=dot3(q,d)//dd
            0<=s<=1 && q==s.*d && (at[i]=s)
        end
        edges=Set(minmax(m.tets[i,t],m.tets[j,t]) for t in axes(m.tets,2) for i in 1:4 for j in i+1:4)
        return sum((abs(at[i]-at[j]) for (i,j) in edges if haskey(at,i) && haskey(at,j));init=0//1)
    end
    s0=[((0.2,0.3,0.4),(0.7,0.6,0.5))]
    f0=[((0.2,0.2,0.5),(0.8,0.2,0.5),(0.5,0.8,0.5)),((0.2,0.2,0.5),(0.8,0.2,0.5),(0.5,0.3,0.9))]
    for s in (2.0^-30,1.0,2.0^30),o in (0.0,1024s)
        move(p)=o .+ s .* p
        surface=box(s,o)
        m=recover_constrained_cdt(surface;points=[move((0.9,0.9,0.9))],
                                  segments=[move.(e) for e in s0])
        @test volume(m)==exact(s)^3
        @test move((0.9,0.9,0.9)) in Tuple.(eachcol(m.coords))
        # Nodes added on the segment are rounded once; test it on exact input only.
        nnodes(m)==11 && @test covered(m,move.(s0[1])...)==1
        m=recover_constrained_cdt(surface;facets=[move.(f) for f in f0])
        @test volume(m)==exact(s)^3
        @test all(p->move(p) in Tuple.(eachcol(m.coords)),Iterators.flatten(f0))
    end
    unit=box(1.0,0.0)
    # A segment through two given points is a chain of three edges.
    line=[(0.25,0.5,0.5),(0.375,0.5,0.5),(0.625,0.5,0.5),(0.75,0.5,0.5)]
    m=recover_constrained_cdt(unit;points=line[2:3],segments=[(line[1],line[4])])
    @test covered(m,line[1],line[4])==1
    # Side on the surface, corner of the surface shared.
    m=recover_constrained_cdt(unit;facets=[((0.0,0.0,0.0),(1.0,1.0,0.0),(0.5,0.5,0.5))])
    @test volume(m)==1 && covered(m,(0.0,0.0,0.0),(0.5,0.5,0.5))==1
    # A facet of the surface itself changes nothing.
    @test volume(recover_constrained_cdt(unit;facets=[((0.0,0.0,0.0),(1.0,1.0,0.0),(1.0,0.0,0.0))]))==1
    @test_throws ArgumentError recover_constrained_cdt(unit;points=[(2.0,0.5,0.5)])
    @test_throws ArgumentError recover_constrained_cdt(unit;points=[(NaN,0.5,0.5)])
    @test_throws ArgumentError recover_constrained_cdt(unit;segments=[((0.5,0.5,0.5),(0.5,0.5,0.5))])
    @test_throws ArgumentError recover_constrained_cdt(unit;segments=[((0.5,0.5,0.5),(1.5,0.5,0.5))])
    @test_throws ArgumentError recover_constrained_cdt(unit;
        facets=[f0[1],((0.5,0.4,0.2),(0.5,0.4,0.9),(0.6,0.5,0.9))])
end
