using Test
using Tessella

@testset "NURBS De Boor vs Bernstein and circle" begin
    # Quadratic Bézier = NURBS with knots [0,0,0,1,1,1].
    P=[(0.0,0.0,0.0),(1.0,1.0,0.0),(2.0,0.0,0.0)]
    c=NURBSCurve(2,[0,0,0,1,1,1],P)
    bernstein(t)=((1-t)^2 .* P[1] .+ 2(1-t)*t .* P[2] .+ t^2 .* P[3])
    for t in (0.0,0.25,0.5,0.75,1.0)
        q=nurbs_eval(c,t); b=bernstein(t)
        @test hypot(q[1]-b[1],q[2]-b[2],q[3]-b[3])<=1e-14
    end
    # Independent Cox–de Boor partition of unity on the same knot vector.
    U=Float64[0,0,0,1,1,1]
    for t in (0.1,0.5,0.9)
        s=sum(bspline_basis(i,2,U,t) for i in 1:3)
        @test s≈1.0 atol=1e-14
    end
    for t in (0.0,0.1,0.5,0.9,1.0)
        @test bspline_basis(1,2,U,t)≈(1-t)^2 atol=1e-14
        @test bspline_basis(2,2,U,t)≈2t*(1-t) atol=1e-14
        @test bspline_basis(3,2,U,t)≈t^2 atol=1e-14
    end
    @test bspline_basis(1,2,U,-1.0)==0.0
    @test bspline_basis(3,2,U,2.0)==0.0
    nonclamped=collect(0.0:6.0)
    for t in (2.0,2.5,3.5,4.0)
        @test sum(bspline_basis(i,2,nonclamped,t) for i in 1:4)≈1.0 atol=1e-14
    end
    @test bspline_basis(1,0,[0.0,1.0,2.0],0.5)==1.0
    @test bspline_basis(2,0,[0.0,1.0,2.0],1.5)==1.0
    @test bspline_basis(2,0,[0.0,1.0,2.0],2.0)==1.0
    @test nurbs_eval(c,-1.0)==P[1]
    @test nurbs_eval(c,2.0)==P[3]
    @test_throws ArgumentError NURBSCurve(2,[0,1],P)
    @test_throws ArgumentError NURBSCurve(true,[0,0,1,1],P[1:2])
    @test_throws ArgumentError NURBSCurve(1.0,[0,0,1,1],P[1:2])
    @test_throws ArgumentError NURBSCurve(big(2)^100,[0,0,1,1],P[1:2])
    @test_throws ArgumentError NURBSCurve(1,[0,0,0,0],P[1:2])
    @test_throws ArgumentError bspline_basis(1,-1,U,0.5)
    @test_throws ArgumentError bspline_basis(1,true,U,0.5)
    @test_throws ArgumentError bspline_basis(true,2,U,0.5)
    @test_throws ArgumentError bspline_basis(1,2,[0,1,0,1,1,1],0.5)
    @test_throws ArgumentError bspline_basis(1,2,[0,0,0,Inf,1,1],0.5)
    @test_throws ArgumentError bspline_basis(1,2,U,NaN)

    # Homogeneous weights are globally scale invariant. Normalizing them before
    # multiplication keeps a mathematically finite result finite at Float64 limits.
    xmax=floatmax(Float64)
    extreme=NURBSCurve(1,[0,0,1,1],[(xmax,0.0,0.0),(xmax,0.0,0.0)],[2.0,2.0])
    @test nurbs_eval(extreme,0.5)==(xmax,0.0,0.0)
    unrepresentable=NURBSCurve(1,[0,0,1,1],P[1:2],[nextfloat(0.0),xmax])
    @test_throws ArgumentError nurbs_eval(unrepresentable,0.5)

    # Quadratic NURBS circle of radius 1 in the xy-plane (9 controls, standard
    # square-to-circle weights). Evaluate at the four axis points.
    w=1/sqrt(2)
    ctrls=[(1.0,0.0,0.0),(1.0,1.0,0.0),(0.0,1.0,0.0),(-1.0,1.0,0.0),
           (-1.0,0.0,0.0),(-1.0,-1.0,0.0),(0.0,-1.0,0.0),(1.0,-1.0,0.0),(1.0,0.0,0.0)]
    knots=[0,0,0,1,1,2,2,3,3,4,4,4]./4
    weights=[1,w,1,w,1,w,1,w,1]
    circle=NURBSCurve(2,knots,ctrls,weights)
    for (u,target) in ((0.0,(1.0,0.0,0.0)),(0.25,(0.0,1.0,0.0)),
                       (0.5,(-1.0,0.0,0.0)),(0.75,(0.0,-1.0,0.0)),(1.0,(1.0,0.0,0.0)))
        q=nurbs_eval(circle,u)
        @test hypot(q[1]-target[1],q[2]-target[2],q[3]-target[3])<=1e-12
        @test hypot(q[1],q[2],q[3])≈1.0 atol=1e-12
    end

    # Bilinear NURBS patch equals bilinear interpolation of four corners.
    S=NURBSSurface(1,1,[0,0,1,1],[0,0,1,1],
                   [(0.0,0.0,0.0) (0.0,1.0,0.0); (1.0,0.0,0.0) (1.0,1.0,2.0)])
    q=nurbs_eval(S,0.5,0.5)
    @test q[1]≈0.5 && q[2]≈0.5 && q[3]≈0.5
    @test_throws ArgumentError NURBSSurface(true,1,[0,0,1,1],[0,0,1,1],S.controls)
    @test_throws ArgumentError NURBSSurface(1,1,[0,0,0,0],[0,0,1,1],S.controls)
end

@testset "Repeated knots at the ends of an unclamped active interval" begin
    # Only the first three poles support [0,1]. At its right endpoint
    # the last nonempty span is the quadratic Bezier on those poles.
    for U in ([0,0,0,1,1,2,2], [0,0,0,1,1,1,2])
        c=NURBSCurve(2,U,[(i,i*i,0) for i in 1:4])
        @test nurbs_eval(c,1.0)==nurbs_eval(c,2.0)==(3.0,9.0,0.0)
        @test [bspline_basis(i,2,U,1.0) for i in 1:4]==[0,0,1,0]
        s=NURBSSurface(2,2,U,U,[(i,j,i*j) for i in 1:4,j in 1:4])
        @test nurbs_eval(s,1.0,1.0)==(3.0,3.0,9.0)
        @test nurbs_eval(s,0.5,1.5)==(2.0,3.0,6.0)
    end
end

# `nurbs_eval` reads only the controls of the point's span: p+1 for a curve,
# (p_u+1)×(p_v+1) for a surface, in one work list per task. It used to build
# every control row's homogeneous list: 44.6 kB and 101 μs per point on a
# 33×33 net. The evaluator as it was first written is the reference here,
# with the weights normalized by the span's largest instead of the net's:
# the arithmetic is the same, so the results are the same to the last bit.
@testset "nurbs_eval reads the span's controls only and allocates nothing" begin
    let
        span(p,U,u)=begin
            u>=U[end-p] && return length(U)-p-2
            low=p; high=length(U)-p-1; mid=(low+high)÷2
            while u<U[mid+1] || u>=U[mid+2]
                u<U[mid+1] ? (high=mid) : (low=mid)
                mid=(low+high)÷2
            end
            mid
        end
        deboor_h(p,U,Pw,u)=begin
            i=span(p,U,u)
            d=[Pw[i-p+j+1] for j in 0:p]
            for r in 1:p, j in p:-1:r
                ulo=U[i-p+j+1]; uhi=U[i+j-r+2]
                α=(u-ulo)/(uhi-ulo)
                a=d[j]; b=d[j+1]
                d[j+1]=((1-α)*a[1]+α*b[1],(1-α)*a[2]+α*b[2],
                        (1-α)*a[3]+α*b[3],(1-α)*a[4]+α*b[4])
            end
            d[p+1]
        end
        cartesian(h)=(h[1]/h[4],h[2]/h[4],h[3]/h[4])
        homogeneous(point,w,scale)=(w/scale*point[1],w/scale*point[2],w/scale*point[3],w/scale)
        # The weights are normalized by the largest weight of the span's
        # controls (the rational form is invariant under a common scale).
        reference_curve(c,u)=begin
            U=c.knots;p=c.degree
            u=clamp(Float64(u),U[p+1],U[end-p]);i=span(p,U,u)
            scale=maximum(c.weights[i-p+1:i+1])
            cartesian(deboor_h(p,U,[homogeneous(c.controls[k],c.weights[k],scale)
                                    for k in eachindex(c.controls)],u))
        end
        reference_surface(s,u,v)=begin
            pu,pv=s.degree_u,s.degree_v
            u=clamp(Float64(u),s.knots_u[pu+1],s.knots_u[end-pu])
            v=clamp(Float64(v),s.knots_v[pv+1],s.knots_v[end-pv])
            iu=span(pu,s.knots_u,u);iv=span(pv,s.knots_v,v)
            scale=maximum(s.weights[iu-pu+1:iu+1,iv-pv+1:iv+1])
            rows=[deboor_h(pv,s.knots_v,[homogeneous(s.controls[i,j],s.weights[i,j],scale)
                                         for j in axes(s.controls,2)],v) for i in axes(s.controls,1)]
            cartesian(deboor_h(pu,s.knots_u,rows,u))
        end
        # The exact point, in 256-bit arithmetic, without normalization.
        exact_surface(s,u,v)=setprecision(BigFloat,256) do
            pu,pv=s.degree_u,s.degree_v
            U=big.(s.knots_u);V=big.(s.knots_v)
            u=clamp(big(u),U[pu+1],U[end-pu]);v=clamp(big(v),V[pv+1],V[end-pv])
            H=[(big(s.weights[i,j])*big(s.controls[i,j][1]),big(s.weights[i,j])*big(s.controls[i,j][2]),
                big(s.weights[i,j])*big(s.controls[i,j][3]),big(s.weights[i,j]))
               for i in axes(s.controls,1), j in axes(s.controls,2)]
            h=deboor_h(pu,U,[deboor_h(pv,V,[H[i,j] for j in axes(H,2)],v) for i in axes(H,1)],u)
            Float64.(cartesian(h))
        end
        state=UInt64(0x9e3779b97f4a7c15)
        next()=(state=state*6364136223846793005+1442695040888963407; (state>>11)/9007199254740992.0)
        # Clamped knots whose first interior knot repeats up to the degree,
        # or an unclamped uniform vector, over a domain away from [0,1].
        function knots(n,p,clamped)
            clamped || return Float64[-3.0+0.7k for k in 0:n+p]
            interior=sort!([-2.0+5.0*next() for _ in 1:n-p-1])
            repeat=min(p,length(interior))
            repeat>0 && (interior[1:repeat].=interior[1])
            return vcat(fill(-2.0,p+1),interior,fill(3.0,p+1))
        end
        same=true;count=0;worst=0.0
        for (p,n,rational,clamped) in ((1,2,false,true),(1,5,true,true),(2,6,true,true),(3,9,false,true),
                                       (3,12,true,true),(4,8,true,true),(5,11,true,false),(2,7,false,false))
            controls=[(10*next()-5,10*next()-5,next()) for _ in 1:n]
            weights=rational ? [0.2+3*next() for _ in 1:n] : ones(n)
            curve=NURBSCurve(p,knots(n,p,clamped),controls,weights)
            lo,hi=curve.knots[p+1],curve.knots[end-p]
            for u in vcat([lo+(hi-lo)*next() for _ in 1:40],unique(curve.knots),lo-1,hi+1,lo,hi)
                same&=nurbs_eval(curve,u)===reference_curve(curve,u);count+=1
            end
        end
        for (pu,pv,nu,nv,rational,clamped) in ((1,1,2,2,false,true),(3,3,4,4,false,true),(3,3,11,11,true,true),
                                               (2,3,7,9,true,true),(5,2,15,6,true,true),(3,3,33,33,true,true),
                                               (4,1,8,3,false,false),(2,2,6,6,true,false))
            controls=[(10*next()-5,10*next()-5,next()) for _ in 1:nu, _ in 1:nv]
            weights=rational ? [0.2+3*next() for _ in 1:nu, _ in 1:nv] : ones(nu,nv)
            surface=NURBSSurface(pu,pv,knots(nu,pu,clamped),knots(nv,pv,clamped),controls,weights)
            ulo,uhi=surface.knots_u[pu+1],surface.knots_u[end-pu]
            vlo,vhi=surface.knots_v[pv+1],surface.knots_v[end-pv]
            size_=maximum(maximum(abs.(c)) for c in controls)
            for k in 1:60
                u=ulo+(uhi-ulo)*next();v=vlo+(vhi-vlo)*next()
                point=nurbs_eval(surface,u,v)
                same&=point===reference_surface(surface,u,v);count+=1
                # Normalizing per span is as accurate as the whole net's was.
                k<=8 && (worst=max(worst,maximum(abs.(point.-exact_surface(surface,u,v)))/size_))
            end
            for u in (ulo-1,ulo,uhi,uhi+1,surface.knots_u[pu+2]),v in (vlo-1,vlo,vhi,vhi+1,surface.knots_v[pv+2])
                same&=nurbs_eval(surface,u,v)===reference_surface(surface,u,v);count+=1
            end
            probe(s,a,b)=@allocated nurbs_eval(s,a,b)
            probe(surface,0.3,0.4)
            @test probe(surface,0.3,0.4)==0
        end
        @test same && count>1000
        @test worst<=4e-15
        curve=NURBSCurve(3,[0,0,0,0,0.5,1,1,1,1],[(1.0,0,0),(2.0,1,0),(3.0,0,0),(4.0,1,0),(5.0,0,0)])
        probe(c,a)=@allocated nurbs_eval(c,a)
        probe(curve,0.3)
        @test probe(curve,0.3)==0
    end
end

# A knot repeated more than degree+1 times leaves a span of zero width at an
# end of the domain or a control without influence: U=[0,0,1,1,1] with p=1
# was accepted and its evaluation threw at u=1. OpenCASCADE rejects such a
# vector, as Gmsh's addBSpline does ("BSpline end knot multiplicities should
# be <= degree + 1"). An interior knot of multiplicity p+1, a break in the
# curve, still evaluates on both of its sides.
@testset "NURBS knot multiplicities stop at degree+1" begin
    points(n)=[(Float64(i),0.0,0.0) for i in 1:n]
    for (p,U,n) in ((1,[0,0,1,1,1],3),(1,[0,0,0,1,1],3),(2,[0,0,0,1,1,1,1],4),
                    (2,[0,0,0,0,1,1,1],4),(2,[0,0,0,0.5,0.5,0.5,0.5,1,1,1],7),
                    (3,[-1,-1,-1,-1,-1,2,2,2,2],5))
        @test_throws ArgumentError NURBSCurve(p,U,points(n))
    end
    message=try
        NURBSCurve(1,[0,0,1,1,1],points(3));""
    catch err
        sprint(showerror,err)
    end
    @test occursin("multiplicity",message) && occursin("degree+1",message)
    controls=[(Float64(i),Float64(j),0.0) for i in 1:3, j in 1:2]
    @test_throws ArgumentError NURBSSurface(1,1,[0,0,1,1,1],[0,0,1,1],controls)
    @test_throws ArgumentError NURBSSurface(1,1,[0,0,0.5,1,1],[0,0,0,1],controls)
    @test_throws ArgumentError bspline_basis(1,1,[0,0,1,1,1],0.5)
    # Multiplicity degree+1 stays valid, at the ends and inside.
    broken=NURBSCurve(1,[0,0,0.5,0.5,1,1],[(0.0,0.0,0.0),(1.0,0.0,0.0),(2.0,1.0,0.0),(3.0,1.0,0.0)])
    @test nurbs_eval(broken,0.25)==(0.5,0.0,0.0)
    @test nurbs_eval(broken,0.75)==(2.5,1.0,0.0)
    @test nurbs_eval(broken,1.0)==(3.0,1.0,0.0)
    @test nurbs_eval(NURBSCurve(2,[0,0,0,1,1,1],points(3)),1.0)==(3.0,0.0,0.0)
end
