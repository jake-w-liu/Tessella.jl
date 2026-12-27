# The point of a spline curve nearest to a point, for the many questions of a Boolean where
# a point lies on an edge. The curve is divided once, while the operation runs, into pieces
# that are nearly straight; the poles of a piece bound its distance, so that only pieces
# next to the point are searched. (The projector of ModelOCCCurves.jl finds every extremum
# as OpenCASCADE's does.)

struct _BrepCurvePiece
    a::Float64
    b::Float64
    p::NTuple{3,Float64}
    q::NTuple{3,Float64}
    bulge::Float64                       # how far the piece can be from the segment pq
end
struct _BrepCurvePieces
    pieces::Vector{_BrepCurvePiece}
    groups::Vector{Tuple{UnitRange{Int},NTuple{3,Float64},NTuple{3,Float64}}}   # and their boxes
end

function _brep_segment_near3(P,p,q)
    d=_b3(q,p);r=_b3(P,p);n=_b3dot(d,d)
    x=n>0 ? clamp(_b3dot(r,d)/n,0.0,1.0) : 0.0
    return _b3norm(_b3(r,_b3mul(d,x))),x
end

# The pieces of a NURBS curve between two knots: halved until the poles are near the line
# between the ends and follow each other along it.
function _brep_nurbs_pieces!(out,curve,at,a,b,row,poles,depth=0)
    p=curve.degree;U=curve.knots
    for r in 0:p                                           # blossoms of the poles times weights
        for i in 0:p
            c=curve.controls[at-p+i];w=curve.weights[at-p+i];row[i+1]=(w*c[1],w*c[2],w*c[3],w)
        end
        for l in 1:p, i in p:-1:l
            u=l<=p-r ? a : b;lo=U[at-p+i];hi=U[at+1+i-l];x=hi>lo ? (u-lo)/(hi-lo) : 0.0
            row[i+1]=(1-x).*row[i].+x.*row[i+1]
        end
        h=row[p+1];poles[r+1]=(h[1]/h[4],h[2]/h[4],h[3]/h[4])
    end
    first,last=poles[1],poles[p+1];chord=_b3(last,first)
    bulge=maximum(q->_brep_segment_near3(q,first,last)[1],poles)
    folded=any(r->_b3dot(chord,_b3(poles[r+1],poles[r]))<0,1:p)
    if (folded || bulge>0.2_b3norm(chord)) && depth<10
        m=(a+b)/2
        _brep_nurbs_pieces!(out,curve,at,a,m,row,poles,depth+1)
        _brep_nurbs_pieces!(out,curve,at,m,b,row,poles,depth+1)
    else
        push!(out,_BrepCurvePiece(a,b,first,last,bulge))
    end
    return out
end

function _brep_make_curve_pieces(crv)
    lo,hi=_model_occ_curve_bounds(crv.curve);pieces=_BrepCurvePiece[]
    if crv.curve isa _ModelOCCNURBSCurve && all(>(0.0),crv.curve.curve.weights)
        c=crv.curve.curve;p=c.degree
        row=Vector{NTuple{4,Float64}}(undef,p+1);poles=Vector{NTuple{3,Float64}}(undef,p+1)
        for at in p+1:length(c.knots)-p-1
            a,b=max(c.knots[at],lo),min(c.knots[at+1],hi)
            a<b && _brep_nurbs_pieces!(pieces,c,at,a,b,row,poles)
        end
    else
        # known by its points only
        ts=unique!(_brep_curve_grid(crv,lo,hi;subs=4));points=[_brep_curve_eval(crv,t) for t in ts]
        for k in 2:length(ts)
            a,b=ts[k-1],ts[k];ends=points[k-1],points[k]
            bulge=maximum(x->_brep_segment_near3(_brep_curve_eval(crv,a+x*(b-a)),ends...)[1],(0.25,0.5,0.75))
            push!(pieces,_BrepCurvePiece(a,b,ends...,1.5bulge))
        end
    end
    groups=map(1:16:length(pieces)) do k
        r=k:min(k+15,length(pieces))
        r,reduce((x,y)->min.(x,y),(min.(c.p,c.q).-c.bulge for c in view(pieces,r))),
          reduce((x,y)->max.(x,y),(max.(c.p,c.q).+c.bulge for c in view(pieces,r)))
    end
    return _BrepCurvePieces(pieces,groups)
end

function _brep_curve_pieces(crv)::_BrepCurvePieces
    layouts=_BREP_SPL_SPAN_LAYOUTS[]
    layouts===nothing && return _brep_make_curve_pieces(crv)
    return lock(()->get!(()->_brep_make_curve_pieces(crv),layouts.feet,crv.curve),layouts.lock)
end

# The nearest point between `a` and `b` from `t` on, and its squared distance: Newton's
# method, halving the interval where a step leaves it.
function _brep_curve_descend(curve,P,t,a,b)
    lo,hi=a,b;S=(NaN,NaN,NaN)
    for _ in 1:80
        S,D,A=_model_occ_curve_d2(curve,t);r=_b3(S,P);g=_b3dot(r,D)
        g==0.0 && break
        g>0 ? (hi=t) : (lo=t)
        slope=_b3dot(D,D)+_b3dot(r,A);next=slope>0 ? t-g/slope : NaN
        if !(lo<next<hi)
            finish=g>0 ? a : b                             # nearest at an end?
            if (g>0 ? lo : hi)==finish && t!=finish
                E,D,_=_model_occ_curve_d2(curve,finish);g2=_b3dot(_b3(E,P),D)
                (g>0 ? g2>=0 : g2<=0) && (t=finish;S=E;break)
            end
            next=(lo+hi)/2
        end
        moved=abs(next-t);t=next
        moved<=2eps(Float64)*max(1.0,abs(t)) && (S=_model_occ_curve_point(curve,t);break)
    end
    r=_b3(S,P)
    return t,S,_b3dot(r,r)
end

# The point of the spline curve `crv` between `lo` and `hi` nearest to P: its parameter,
# the point and the distance. One that is not nearer than `within` is not searched for;
# then that is the distance.
function _brep_curve_nearest(crv,P,lo=-Inf,hi=Inf,within=Inf)
    (;pieces,groups)=_brep_curve_pieces(crv);best=(NaN,(NaN,NaN,NaN),Float64(within)^2)
    # the groups by the distance of their boxes, the nearest first
    reach(g)=(d=max.(g[2].-P,P.-g[3],0.0);_b3dot(d,d))
    order=length(groups)==1 ? [1] : sortperm([reach(g) for g in groups])
    enough=(4eps(max(1.0,maximum(abs,P))))^2
    for k in order
        reach(groups[k])<best[3] && best[3]>enough || break
        for i in groups[k][1]
            c=pieces[i];a,b=max(c.a,lo),min(c.b,hi)
            a<b || a==b==lo || a==b==hi || continue
            d,x=_brep_segment_near3(P,c.p,c.q);d-=c.bulge
            d>0 && d*d>=best[3] && continue
            found=_brep_curve_descend(crv.curve,P,clamp(c.a+x*(c.b-c.a),a,b),a,b)
            found[3]<best[3] && (best=found)
        end
    end
    return best[1],best[2],sqrt(best[3])
end
