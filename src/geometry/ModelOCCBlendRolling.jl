# Blends along edges where the section of the two faces changes: where round bodies cross.
#
# A fillet is what a ball leaves that rolls along both faces. Its centre runs along the curve
# at the distance r from both, it touches each face in a curve, and in every section it leaves
# the arc between the two contacts. A chamfer has the straight line between the points at the
# given distances from the edge in the plane across it. Both are found station by station along
# the edge, exactly, and joined by quintic splines that take the first two derivatives too;
# stations are added until the splines are true between them. The contact curves are drawn in
# the charts of the faces, which lose the strip beside the edge. Where a contour ends, the blend
# runs on beyond the end and is cut by the face there.

# An edge of a contour: its number, whether the contour runs along its parameter, and its two
# faces in the order of the distances.
struct _OCCRoll
    edge::Int
    along::Bool
    faces::NTuple{2,Int}
end

# The outward normal of a face at a point of it.
function _occ_outward(S,f,P)
    face=S.faces[f];n=_occ_sense(face.sg,_brep_surface_uv(face.sg,P))
    return _b3mul(_b3unit(n),Float64(face.orev))
end

# The unit direction in which an edge leaves its vertex v.
function _occ_leaving(S,e,v)
    ed=S.edges[e];first_end=ed.v1==v
    return _b3mul(_b3unit(last(_brep_curve_d1(ed.curve,first_end ? ed.t0 : ed.t1))),first_end ? 1.0 : -1.0)
end

# The edge in which `e` goes on at its vertex v: the only other one there with an angle
# between its faces, in the same direction. 0 if there is none.
function _occ_goes_on(S,around,e,v)
    P=S.pts[v];found=0
    for (g,ed) in enumerate(S.edges)
        (g==e || !(v in (ed.v1,ed.v2)) || ed.curve.kind===:degenerate || length(around[g])!=2) && continue
        a,b=(_occ_outward(S,f,P) for f in around[g])
        _b3norm(_b3cross(a,b))<=1e-6 && _b3dot(a,b)>0 && continue
        found==0 || return 0
        found=g
    end
    found==0 && return 0
    return _b3dot(_occ_leaving(S,e,v),_occ_leaving(S,found,v))< -1+1e-8 ? found : 0
end

# The contour of edges that go on in one another from `e`, whose faces are `faces`, and where it
# does not close the faces across its two ends.
function _occ_contour(S,around,e,faces,caller)
    function follow!(contour,v,stop)
        while v!=stop
            last=contour[end];g=_occ_goes_on(S,around,last.edge,v);g==0 && return v
            P=S.pts[v];n=_occ_outward(S,last.faces[1],P);a,b=around[g]
            first_is=_b3dot(n,_occ_outward(S,a,P))>_b3dot(n,_occ_outward(S,b,P))
            push!(contour,_OCCRoll(g,S.edges[g].v1==v,first_is ? (a,b) : (b,a)))
            v=S.edges[g].v1==v ? S.edges[g].v2 : S.edges[g].v1
        end
        return 0
    end
    contour=[_OCCRoll(e,true,faces)];v2=follow!(contour,S.edges[e].v2,S.edges[e].v1)
    v2==0 && return contour,Int[]
    back=[_OCCRoll(e,false,faces)];v1=follow!(back,S.edges[e].v1,0)
    contour=vcat([_OCCRoll(c.edge,!c.along,c.faces) for c in reverse!(back[2:end])],contour)
    ends=map(((contour[1],v1),(contour[end],v2))) do (c,v)
        across=setdiff(unique(f for (g,ed) in enumerate(S.edges) if v in (ed.v1,ed.v2) for f in around[g]),c.faces)
        length(across)==1 || throw(ArgumentError(
            "$caller: Curve[$(S.ctags[c.edge])], where the section of its faces changes, ends in a corner of several edges"))
        only(across)
    end
    return contour,Int[ends...]
end

# ── stations ────────────────────────────────────────────────────────────────

# Newton steps in the plane through E across T, from `start` on, to the point where two
# functions vanish; `conditions` gives both with their gradients.
function _occ_plane_root(E,T,start,conditions,fail)
    a=_b3unit(_b3(start,_b3add(E,_b3mul(T,_b3dot(_b3(start,E),T)))));b=_b3cross(T,a)
    x,y=_b3dot(_b3(start,E),a),0.0;size=hypot(x,y);least=4eps(size+maximum(abs,E))
    for step in 1:50
        P=_b3add(E,_b3add(_b3mul(a,x),_b3mul(b,y)));(f,df),(g,dg)=conditions(P)
        fx,fy,gx,gy=_b3dot(df,a),_b3dot(df,b),_b3dot(dg,a),_b3dot(dg,b);det=fx*gy-fy*gx
        abs(det)>1e-9*hypot(fx,fy)*hypot(gx,gy) || fail()
        dx,dy=(g*fy-f*gy)/det,(f*gx-g*fx)/det;l=hypot(dx,dy)
        l>size && ((dx,dy)=(dx,dy).*(size/l))
        x+=dx;y+=dy
        hypot(x,y)<=20size || fail()
        step>1 && l<=least && break
        step==50 && l>1e4least && fail()
    end
    return _b3add(E,_b3add(_b3mul(a,x),_b3mul(b,y)))
end
# The point that two surfaces share in the plane through P across T.
_occ_shared_point(fields,P,T,near,fail)=_occ_plane_root(P,T,_b3add(P,_b3mul(fields[1][2](P),near)),
    Q->map(f->(f[1](Q),f[2](Q)),fields),fail)

# A smooth curve along a contour: a quintic spline with equal knots through points of it, by its
# length. The sections of the blend lie across it. The vertices of the contour lie at `stops`,
# from 0 on; a contour that ends runs on beyond them, from `from` over the length `len`.
struct _OCCRollGuide
    poles::Vector{NTuple{3,Float64}}
    from::Float64
    len::Float64
    stops::Vector{Float64}
    closed::Bool
end
function _occ_roll_guide(S,contour,before,after)
    points=copy(before);along=Float64[0.0];stops=Float64[]
    for k in 2:length(points);push!(along,along[end]+_b3dist(points[k-1],points[k]));end
    add!(P)=(isempty(points) || push!(along,along[end]+_b3dist(points[end],P));push!(points,P))
    for (k,c) in enumerate(contour)
        ed=S.edges[c.edge]
        for x in 0:200
            P=_brep_curve_eval(ed.curve,c.along ? ed.t0+x/200*(ed.t1-ed.t0) : ed.t1-x/200*(ed.t1-ed.t0))
            x==0 && k>1 || add!(P)
            x==0 && push!(stops,along[end])
        end
    end
    push!(stops,along[end]);foreach(add!,after);closed=isempty(before)
    n=max(64,24length(contour));len=along[end];from=-stops[1]
    nodes=map(0:(closed ? n-1 : n)) do k
        u=k*len/n;j=clamp(searchsortedlast(along,u),1,length(along)-1)
        # between two samples the contour is nearly an arc: a cubic through four of them
        i=clamp(j,2,length(points)-2);at=along[i-1:i+2]
        w=ntuple(a->prod((u-at[b])/(at[a]-at[b]) for b in 1:4 if b!=a),4)
        ntuple(q->sum(w[a]*points[i-2+a][q] for a in 1:4),3)
    end
    row=((-2,1/120),(-1,26/120),(0,66/120),(1,26/120),(2,1/120));count=closed ? n : n+5
    # Adjacent equations use at most four diagonals on either side.
    # For a ring, number alternately from the start and the end so
    # the two equations across the seam also stay in this band.
    index(i)=closed ? min(2i-1,2(count+1-i)) : i
    width=4
    band=zeros(3width+1,count);right=zeros(count,3)
    put(r,c,value)=(band[2width+1+index(r)-index(c),index(c)]=value)
    for (i,P) in enumerate(nodes)
        r=closed ? i : i+2
        right[index(r),:].=P
        for (d,w) in row
            put(r,closed ? mod1(i+d,n) : r+d,w)
        end
    end
    # At the ends of an open guide the fourth differences vanish.
    if !closed
        for (r,c) in ((1,1),(2,2),(count-1,count-5),(count,count-4)), (d,w) in enumerate((1,-4,6,-4,1))
            put(r,c+d-1,w)
        end
    end
    factors,pivots=LinearAlgebra.LAPACK.gbtrf!(width,width,count,band)
    X=LinearAlgebra.LAPACK.gbtrs!('N',width,width,count,factors,pivots,right)
    poles=[(X[index(i),1],X[index(i),2],X[index(i),3]) for i in 1:count]
    return _OCCRollGuide(poles,from,len,stops.+from,closed)
end
# Its point and direction at the length s.
function _occ_guide_at(g::_OCCRollGuide,s)
    n=g.closed ? length(g.poles) : length(g.poles)-5;y=(s-g.from)/g.len
    y=(g.closed ? mod(y,1.0) : clamp(y,0.0,1.0))*n;j=min(floor(Int,y),n-1);x=y-j
    spline(d,m)=sum((-1)^k*binomial(d+1,k)*max(m-k,0.0)^d for k in 0:d+1)/factorial(d)
    P=D=(0.0,0.0,0.0)
    for i in -2:3
        m=x-i+3;q=g.poles[g.closed ? mod1(j+1+i,n) : j+3+i]
        P=_b3add(P,_b3mul(q,spline(5,m)));D=_b3add(D,_b3mul(q,spline(4,m)-spline(4,m-1)))
    end
    return P,_b3unit(D)
end

# The foot of the ball centre on a supporting face. On a spline patch
# the squared distance can round to its minimum while the error in
# the foot is still of order sqrt(eps()). Refine the two tangency
# equations themselves before interpolating the contacts.
function _occ_roll_contact(sg,field,C,fail)
    P=_b3(C,_b3mul(field[2](C),field[1](C)))
    _model_nurbs_surface(sg) || return P
    u,v=_brep_surface_uv(sg,P)
    for _ in 1:12
        S,Su,Sv,Suu,Svv,Suv=_occ_surface_d2(sg,u,v)
        d=_b3(C,S)
        a=_b3dot(Su,Su)-_b3dot(Suu,d)
        b=_b3dot(Su,Sv)-_b3dot(Suv,d)
        c=_b3dot(Sv,Sv)-_b3dot(Svv,d)
        det=a*c-b*b
        a>0 && c>0 && det>1e-12*a*c || fail()
        x,y=_b3dot(Su,d),_b3dot(Sv,d)
        du,dv=(x*c-y*b)/det,(y*a-x*b)/det
        hypot(du*_b3norm(Su),dv*_b3norm(Sv))<=32eps(maximum(abs,C)+_b3norm(d)) && return S
        u+=du;v+=dv
    end
    fail()
end

# What rolls along a contour with the faces `ends` across its ends: `at(k,s)` is the station at
# the length s with the places of its contacts in the charts of the faces of the k-th edge.
# Returns it with whether the contour is convex, and the guide.
function _occ_roll_stations(S,contour,ends,amount,caller)
    n=length(contour);faces=[map(f->S.faces[f],c.faces) for c in contour]
    fields=[map(f->_brep_partner_field(f.sg),fs) for fs in faces]
    names()="Curve[$(S.ctags[contour[1].edge])]"
    fail()=throw(ArgumentError("$caller: the blend does not fit along $(names())"))
    # is the contour convex? Seen in the middle of each edge
    signs=map(1:n) do k
        c=contour[k];ed=S.edges[c.edge];P,D=_brep_curve_d1(ed.curve,(ed.t0+ed.t1)/2)
        normals=map(f->_occ_outward(S,f,P),c.faces);T=_b3mul(_b3unit(D),c.along ? 1.0 : -1.0)
        convex=_b3dot(_occ_into_face(S,c,P,T,normals[1],caller),normals[2])<0
        convex,map((field,m)->_b3dot(field[2](P),m)>0 ? 1.0 : -1.0,fields[k],normals)
    end
    convex=first(signs[1])
    all(x->first(x)==convex,signs) || throw(ArgumentError(
        "$caller: the contour of $(names()) is convex in one part and concave in another"))
    # the contacts, and the centre of the ball, in the section across T at the point E of the edge
    function touch(k,E,T)
        field,side=fields[k],last(signs[k]);out=map((f,g)->_b3mul(f[2](E),g),field,side)
        if length(amount)==1
            r=amount[1];want=map(g->(convex ? -g : g)*r,side)
            start=_b3add(E,_b3mul(_b3add(out[1],out[2]),(convex ? -r : r)/(1+_b3dot(out[1],out[2]))))
            C=_occ_plane_root(E,T,start,P->map((f,w)->(f[1](P)-w,f[2](P)),field,want),fail)
            A,B=map((face,f)->_occ_roll_contact(face.sg,f,C,fail),faces[k],field)
            return A,B,C
        end
        A,B=map((1,2)) do i
            across=_b3cross(T,out[i]);(_b3dot(across,out[3-i])<0)==convex || (across=_b3mul(across,-1.0))
            d=amount[i]
            _occ_plane_root(E,T,_b3add(E,_b3mul(across,d)),P->((field[i][1](P),field[i][2](P)),
                (v=_b3(P,E);l=_b3norm(v);(l-d,_b3mul(v,1/l)))),fail)
        end
        return A,B,E
    end
    # the direction there of the curve that two surfaces share, along D
    tangent(field,P,D)=(T=_b3unit(_b3cross(field[1][2](P),field[2][2](P)));_b3dot(D,T)>0 ? T : _b3mul(T,-1.0))
    # beyond an end the surfaces go on, until all of the blend has passed the face there
    beyond=map(eachindex(ends)) do j
        k=j==1 ? 1 : n;c=contour[k];ed=S.edges[c.edge];v=(j==1)==c.along ? ed.v1 : ed.v2
        P=S.pts[v];T=_b3mul(_occ_leaving(S,c.edge,v),-1.0);field=fields[k]
        A,B,C=touch(k,P,T);size=max(_b3dist(A,P),_b3dist(B,P));slope=abs(_b3dot(T,_occ_outward(S,ends[j],P)))
        slope>=0.05 || throw(ArgumentError("$caller: $(names()) meets Surface[$(S.faces[ends[j]].stag)] at too flat an angle"))
        reach=size*(0.6+1.2*sqrt(1-min(slope,1.0)^2)/slope);h=reach/40
        map(1:40) do _
            P=_occ_shared_point(field,_b3add(P,_b3mul(T,h)),T,h,fail);T=tangent(field,P,T);P
        end
    end
    guide=isempty(ends) ? _occ_roll_guide(S,contour,NTuple{3,Float64}[],NTuple{3,Float64}[]) :
        _occ_roll_guide(S,contour,reverse(beyond[1]),beyond[2])
    traces=[map(f->only(pc for w in f.wires for (e,_,pc) in w if e==c.edge),fs) for (c,fs) in zip(contour,faces)]
    function at(k,s)
        G,D=_occ_guide_at(guide,s);E=_occ_shared_point(fields[k],G,D,guide.len/100,fail)
        A,B,C=touch(k,E,tangent(fields[k],E,D))
        # charts are laid out like the traces of the edge
        c=contour[k];ed=S.edges[c.edge];x=clamp((s-guide.stops[k])/(guide.stops[k+1]-guide.stops[k]),0.0,1.0)
        t=c.along ? ed.t0+x*(ed.t1-ed.t0) : ed.t1-x*(ed.t1-ed.t0)
        function chart(i,P)
            sg=faces[k][i].sg;uv=_brep_surface_uv(sg,P);near=_brep_pc_eval(traces[k][i],t);turn=(_brep_uperiod(sg),_brep_vperiod(sg))
            return ntuple(j->turn[j]>0 ? uv[j]+turn[j]*round((near[j]-uv[j])/turn[j]) : uv[j],2)
        end
        return (;A,B,C,a=chart(1,A),b=chart(2,B))
    end
    return at,convex,guide
end

# Where the parts of a blend begin and end along the contour. An edge between two faces beside
# the contour, or a cut of a face's chart, ends on the blend where a section touches it.
function _occ_roll_stops(S,contour,guide,at,caller)
    n=length(contour);uses(f,e)=count(x->x[1]==e,Iterators.flatten(S.faces[f].wires))
    # the length near s0 where the k-th part touches its i-th face in the edge e from the vertex v
    function touches(k,s0,i,e,v)
        ed=S.edges[e];t=ed.v1==v ? ed.t0 : ed.t1;face=S.faces[contour[k].faces[i]]
        pc=first(pc for w in face.wires for (g,_,pc) in w if g==e);turn=(_brep_uperiod(face.sg),_brep_vperiod(face.sg))
        off(s,t)=(d=getproperty(at(k,s),i==1 ? :a : :b).-_brep_pc_eval(pc,t);
            ntuple(j->turn[j]>0 ? d[j]-turn[j]*round(d[j]/turn[j]) : d[j],2))
        s=s0;hs,ht=1e-5guide.len,1e-5*(ed.t1-ed.t0)*(ed.v1==v ? 1 : -1)
        for _ in 1:30
            f=off(s,t);fs=(off(s+hs,t).-f)./hs;ft=(off(s,t+ht).-f)./ht;det=fs[1]*ft[2]-fs[2]*ft[1]
            abs(det)>1e-9*hypot(fs...)*hypot(ft...) || return NaN
            ds,dt=(f[2]*ft[1]-f[1]*ft[2])/det,(f[1]*fs[2]-f[2]*fs[1])/det;s+=ds;t+=dt
            abs(s-s0)<=0.2guide.len || return NaN
            abs(ds)<=1e-14guide.len && return s
        end
        return hypot(off(s,t)...)<=1e-11 ? s : NaN
    end
    from=guide.stops[1:n];to=guide.stops[2:n+1]
    guide.closed || (from[1]=guide.from;to[n]=guide.from+guide.len)
    for k in (guide.closed ? 1 : 2):n
        c=contour[k];j=mod1(k-1,n);v=c.along ? S.edges[c.edge].v1 : S.edges[c.edge].v2
        beside=[(i,e) for i in 1:2 for w in S.faces[c.faces[i]].wires for (e,_,_) in w if e!=c.edge && v in (S.edges[e].v1,S.edges[e].v2)]
        between=filter(((i,e),)->contour[j].faces[i]!=c.faces[i] && uses(contour[j].faces[i],e)>0,beside)
        for (i,e) in (isempty(between) ? filter(((i,e),)->uses(c.faces[i],e)==2,beside) : between)
            x,y=touches(k,guide.stops[k],i,e,v),touches(j,guide.stops[j+1],i,e,v)
            isnan(x) || isnan(y) || (from[k]=x;to[j]=y;break)
        end
    end
    return from,to
end

# The direction across the edge at its point P into the first face of the roll.
function _occ_into_face(S,roll,P,T,normal,caller)
    f=roll.faces[1];face=S.faces[f];across=_b3cross(normal,T)
    for (k,w) in enumerate(face.wires), (e,s,_) in w
        e==roll.edge || continue
        # with the face to the left of its way around the outside
        along=((s>0)==_occ_runs_left(S,face,k))==roll.along
        return _b3mul(across,Float64(_occ_turn(face.sg,face.orev,along)))
    end
    throw(ErrorException("$caller: a face without its edge"))
end

# ── splines ─────────────────────────────────────────────────────────────────

# The weights of seven values one step apart, from three before to three after or from one end
# on, that give the first and the second derivative.
const _OCC_ROLL_MIDDLE=((-1/60,3/20,-3/4,0.0,3/4,-3/20,1/60),(1/90,-3/20,3/2,-49/18,3/2,-3/20,1/90))
const _OCC_ROLL_START=((-49/20,6.0,-15/2,20/3,-15/4,6/5,-1/6),(203/45,-87/5,117/4,-254/9,33/2,-27/5,137/180))

# A quintic spline through the tuples `f(u)` for u in [0,len], with their derivatives by
# differences: knots and poles. Pieces are halved until `good(u,value)` holds between them.
function _occ_spline_through(good,f,len,caller)
    step=len/400;known=Dict{Float64,typeof(f(0.0))}();value(u)=get!(()->f(u),known,u)
    function node(u)
        from,(w1,w2),sense=u<3step ? (0,_OCC_ROLL_START,1) : u>len-3step ? (0,_OCC_ROLL_START,-1) : (-3,_OCC_ROLL_MIDDLE,1)
        y=[value(u+sense*(from+i)*step) for i in 0:6]
        combine(w,h)=ntuple(j->sum(w[i]*y[i][j] for i in 1:7)/h,length(y[1]))
        return y[1-from],combine(w1,sense*step),combine(w2,step^2)
    end
    nodes=Dict{Float64,Any}();count=4
    while true
        ts=[len*k/count for k in 0:count];ends=[get!(()->node(t),nodes,t) for t in ts]
        fits=all(1:count) do k
            piece=_quintic_poles(ts[k+1]-ts[k],ends[k]...,ends[k+1]...)
            all(x->good(ts[k]+x*(ts[k+1]-ts[k]),_quintic_point(piece,x)),(0.27,0.5,0.73))
        end
        fits && return _quintic_spline(ts,first.(ends),(x->x[2]).(ends),last.(ends))
        count*=2
        count<=1024 || throw(ArgumentError("$caller: the blend is too winding to be followed"))
    end
end

# The rows of poles of a station across the blend, with their weights, times the weights.
function _occ_roll_rows(s,r)
    r==0 && return ((s.A...,1.0),(s.B...,1.0))
    a,b=_b3(s.A,s.C),_b3(s.B,s.C);w=sqrt((1+clamp(_b3dot(a,b)/r^2,-1.0,1.0))/2)
    m=_b3add(_b3mul(s.C,w),_b3mul(_b3unit(_b3add(a,b)),r))
    return ((s.A...,1.0),(m...,w),(s.B...,1.0))
end

# The blend along a part of a contour, whose stations are `at(u)` for u in [0,len]: the traces of
# the contact curves in the charts of the faces and the patch between them, each within `fit`
# of what it stands for.
function _occ_roll_spline(at,len,r,sgs,fit,caller)
    rows=r==0 ? 2 : 3;weights=r==0 ? (0.5,0.5) : (0.25,0.5,0.25);row(j)=4j+1:4j+4;near(P,Q)=_b3dist(P,Q)<=fit
    # all that is splined, as one tuple: both chart places and the rows
    values(u)=(s=at(u);(s.a...,s.b...,Iterators.flatten(_occ_roll_rows(s,r))...))
    knots,poles=_occ_spline_through(values,len,caller) do u,v
        s=at(u);q=map(j->v[row(j)],1:rows);sum_=ntuple(i->sum(weights[j]*q[j][i] for j in 1:rows),4)
        middle=r==0 ? _b3mul(_b3add(s.A,s.B),0.5) : _b3add(s.C,_b3mul(_b3unit(_b3add(_b3(s.A,s.C),_b3(s.B,s.C))),r))
        near(_brep_surface_eval(sgs[1],v[1],v[2]),s.A) && near(_brep_surface_eval(sgs[2],v[3],v[4]),s.B) &&
            near(q[1][1:3],s.A) && near(q[rows][1:3],s.B) && near(sum_[1:3]./sum_[4],middle)
    end
    net=[p[row(j)] for p in poles, j in 1:rows]
    patch=NURBS.NURBSSurface(5,rows-1,knots,rows==2 ? Float64[0,0,1,1] : Float64[0,0,0,1,1,1],
        NTuple{3,Float64}[q[1:3]./q[4] for q in net],Float64[q[4] for q in net])
    return (;a=(spl2d=(knots,5,NTuple{2,Float64}[p[1:2] for p in poles]),),
        b=(spl2d=(knots,5,NTuple{2,Float64}[p[3:4] for p in poles]),),sg=(occ=:tensor_bspline,patch=_ModelNURBSSurface(:bspline,patch)))
end

# Where the blend `sg` is cut between u0 and u1 by the face across the end of its contour: the
# traces of the cut on both, over [0,1] from the first contact curve to the second.
function _occ_roll_end(sg,u0,u1,face,near,fit,caller)
    field=_brep_partner_field(face.sg);last_u=Ref((u0+u1)/2);turn=(_brep_uperiod(face.sg),_brep_vperiod(face.sg))
    none()=throw(ArgumentError("$caller: the blend does not end on Surface[$(face.stag)]"))
    side(v)=(field[1](_brep_surface_eval(sg,u0,v)),field[1](_brep_surface_eval(sg,u1,v)))
    function place(v)
        lo,hi=u0,u1;a,b=side(v);a*b<0 || none();u=last_u[]
        for _ in 1:100
            P,du,_=_occ_surface_d1(sg,u,v);f=field[1](P);abs(f)<=eps(maximum(abs,P)) && break
            (f<0)==(a<0) ? (lo=u) : (hi=u)
            next=u-f/_b3dot(field[2](P),du);step=(lo<next<hi ? next : (lo+hi)/2)-u;u+=step
            abs(step)<=2eps(u1) && break
        end
        last_u[]=u;uv=_brep_surface_uv(face.sg,_brep_surface_eval(sg,u,v))
        return (u,v,ntuple(j->turn[j]>0 ? uv[j]+turn[j]*round((near[j]-uv[j])/turn[j]) : uv[j],2)...)
    end
    knots,poles=_occ_spline_through(place,1.0,caller) do v,x
        P=_brep_surface_eval(sg,x[1],x[2]);abs(field[1](P))<=fit && _b3dist(P,_brep_surface_eval(face.sg,x[3],x[4]))<=fit
    end
    return (;ends=(first(place(0.0)),first(place(1.0))),on_blend=(spl2d=(knots,5,NTuple{2,Float64}[p[1:2] for p in poles]),),
        on_face=(spl2d=(knots,5,NTuple{2,Float64}[p[3:4] for p in poles]),))
end

# The curve with the trace `pc` on a surface, as an edge of the engine.
function _occ_traced_curve(sg,pc,len)
    n=max(8,length(unique(pc.spl2d[1])));stops=[len*k/n for k in 0:n]
    guide=NURBS.NURBSCurve(1,[stops[1];stops;stops[end]],NTuple{3,Float64}[_brep_surface_eval(sg,_brep_pc_eval(pc,t)...) for t in stops])
    curve=_ModelOCCSectionCurve(:bspline,sg,pc,guide)
    return (kind=:bspline,curve=curve,g=(occ=:copied_curve,curve=curve),ctype=:copied_curve)
end

# ── the solid with its blends ───────────────────────────────────────────────

# The solid S with the contours blended that hold the edges of `wanted`: (Curve, its Surfaces in
# the order of the amounts, radius or distances).
function _occ_rolled(S,wanted,fresh,tol,caller)
    unit=(f=_OCC_BOOLEAN_FRAME[];f===nothing ? 1.0 : f.unit);done=Dict{Int,Float64}()
    for (curve,surfaces,amount) in wanted
        if haskey(done,curve)
            # Chamfers use the first distances given for a smooth contour.
            length(amount)==1 && only(amount)!=done[curve] && throw(ArgumentError(
                "$caller: the rolling fillet along Curve[$curve] needs a constant radius on its contour"))
            continue
        end
        around=_occ_faces_around(S);e=findfirst(==(curve),S.ctags)
        e===nothing && throw(ArgumentError("$caller: Curve[$curve] meets another blend in a corner"))
        faces=map(s->findfirst(f->f.stag==s,S.faces),surfaces)
        contour,ends=_occ_contour(S,around,e,faces,caller)
        for c in contour;done[S.ctags[c.edge]]=first(amount);end
        S=_occ_roll(S,contour,ends,amount.*unit,fresh,tol,caller)
    end
    return S
end

function _occ_roll(S,contour,ends,amount,fresh,tol,caller)
    n=length(contour);r=length(amount)==1 ? amount[1] : 0.0;closed=isempty(ends)
    name(k)="Curve[$(S.ctags[contour[k].edge])]"
    x0,y0,z0,x1,y1,z1=_brep_points_box(S);fit=1e-9*max(hypot(x1-x0,y1-y0,z1-z0),maximum(abs,(x0,y0,z0,x1,y1,z1)))
    pts=copy(S.pts);ptags=copy(S.ptags);edges=copy(S.edges);ctags=copy(S.ctags)
    vertex!(p)=(push!(pts,p);push!(ptags,-length(pts));length(pts))
    function edge!(curve,t0,t1,a,b)
        push!(edges,_BrepEdge(curve,t0,t1,a,b));push!(ctags,fresh.last+=1);return length(edges)
    end
    at,convex,guide=_occ_roll_stations(S,contour,ends,amount,caller)
    stops,last_stops=_occ_roll_stops(S,contour,guide,at,caller);lens=last_stops.-stops
    all(>(1e-6guide.len),lens) || throw(ArgumentError("$caller: the blend of $(name(1)) is too large for its contour"))
    sg(k,i)=S.faces[contour[k].faces[i]].sg
    blends=[_occ_roll_spline(u->at(k,stops[k]+u),lens[k],r,(sg(k,1),sg(k,2)),fit,caller) for k in 1:n]
    # The lines across the blend: from[k] where the k-th part begins, to[k] where it ends, as
    # (edge, trace on this part, places on the two contact curves).
    from=Vector{Any}(undef,n);to=Vector{Any}(undef,n);joints=Dict{Int,Vector{NamedTuple}}()
    for k in (closed ? 1 : 2):n
        s=at(k,stops[k]);A,B=vertex!(s.A),vertex!(s.B);q=at(mod1(k-1,n),last_stops[mod1(k-1,n)])
        max(_b3dist(q.A,s.A),_b3dist(q.B,s.B))<=10fit || throw(ArgumentError(
            "$caller: the blend of $(name(k)) goes over to other faces on its two sides at different places"))
        e=if r==0
            edge!((kind=:line,o=s.A,d=_b3unit(_b3(s.B,s.A))),0.0,_b3dist(s.A,s.B),A,B)
        else
            X=_b3unit(_b3(s.A,s.C));b=_b3(s.B,s.C);Y=_b3unit(_b3(b,_b3mul(X,_b3dot(b,X))))
            edge!((kind=:circle,c=s.C,n=_b3cross(X,Y),x=X,y=Y,r=r),0.0,acos(clamp(_b3dot(X,b)/r,-1.0,1.0)),A,B)
        end
        turn=edges[e].t1
        across(u)=r==0 ? (lin2d=((u,0.0),(0.0,1/turn)),) : (tan2dv=(_ModelOCCConicReparam(Float64[0.0,turn],Float64[tan(turn/4)]),u,0.0,1/turn),)
        from[k]=(e,across(0.0),(0.0,0.0));before=mod1(k-1,n);to[before]=(e,across(lens[before]),(lens[before],lens[before]))
    end
    for (j,f) in enumerate(ends)
        k=j==1 ? 1 : n;c=contour[k];P=S.pts[(j==1)==c.along ? S.edges[c.edge].v1 : S.edges[c.edge].v2]
        # laid out like the face's own trace there
        near=first(_brep_pc_eval(pc,_b3dist(_brep_curve_eval(S.edges[e].curve,S.edges[e].t0),P)<=_b3dist(_brep_curve_eval(S.edges[e].curve,S.edges[e].t1),P) ? S.edges[e].t0 : S.edges[e].t1)
            for w in S.faces[f].wires for (e,_,pc) in w if S.pts[S.edges[e].v1]==P || S.pts[S.edges[e].v2]==P)
        # an edge with both ends has one in each half
        cut=_occ_roll_end(blends[k].sg,j==2 && n==1 ? lens[k]/2 : 0.0,j==1 && n==1 ? lens[k]/2 : lens[k],S.faces[f],near,fit,caller)
        curve=_occ_traced_curve(blends[k].sg,cut.on_blend,1.0)
        e=edge!(curve,0.0,1.0,vertex!(_brep_curve_eval(curve,0.0)),vertex!(_brep_curve_eval(curve,1.0)))
        (j==1 ? from : to)[k]=(e,cut.on_blend,cut.ends);push!(get!(()->NamedTuple[],joints,f),(edge=e,pc=cut.on_face))
    end
    # The contact curves, cut where they cross the cuts of their charts. Each piece is an edge.
    pieces=Dict{NTuple{2,Int},Vector{Int}}();on_face=Dict{Int,Vector{NamedTuple}}();cuts=Dict{Int,Vector{Float64}}()
    rolled=Set(c.edge for c in contour)
    for k in 1:n, i in 1:2
        f=contour[k].faces[i];face=S.faces[f];pc=i==1 ? blends[k].a : blends[k].b;curve=_occ_traced_curve(face.sg,pc,lens[k])
        x0,x1=from[k][3][i],to[k][3][i];least=1e-6lens[k]
        x1-x0>least || throw(ArgumentError("$caller: the blend of $(name(k)) is too large for its contour"))
        _occ_within_face(S,f,pc,curve,x0,x1,tol) || throw(ArgumentError(
            "$caller: the blend of $(name(k)) runs over an edge of Surface[$(face.stag)]"))
        parts=[x0;filter(x->x0+least<x<x1-least,sort!(unique!(_brep_pc_seam_cuts(S.edges,face,pc,x0,x1,tol))));x1]
        corner(y)=(e=edges[y[1]];i==1 ? e.v1 : e.v2)
        stations=[x==x0 ? corner(from[k]) : x==x1 ? corner(to[k]) : vertex!(_brep_curve_eval(curve,x)) for x in parts]
        pieces[(k,i)]=map(1:length(parts)-1) do j
            e=edge!(curve,parts[j],parts[j+1],stations[j],stations[j+1])
            push!(get!(()->NamedTuple[],on_face,f),(se=e,span=(parts[j],parts[j+1]),pc=pc,crv=curve));e
        end
        # the edges that end there: cuts of the chart, edges to the next face, the end face's
        pu,pv=_brep_uperiod(face.sg),_brep_vperiod(face.sg)
        for x in parts, (e,_,epc) in Iterators.flatten(face.wires), i in (pu>0 ? (0,-1,1) : 0), j in (pv>0 ? (0,-1,1) : 0)
            e in rolled && continue
            uv=_brep_wrap_uv(_brep_pc_eval(pc,x),S.edges,face).+(i*pu,j*pv)
            lo,hi=minmax(S.edges[e].t0,S.edges[e].t1);t=_brep_pc_param(epc,uv,lo,hi,100tol)
            t===nothing && continue
            turn=_brep_pc_param_period(epc);turn>0 && !(lo<=t<=hi) && (t+=turn*round(((lo+hi)/2-t)/turn))
            any(y->abs(y-t)<=1e-6*(hi-lo),get(cuts,e,())) || push!(get!(()->Float64[],cuts,e),t)
        end
    end
    faces=_BrepFace[];number=Dict{Any,Int}()
    for (f,face) in enumerate(S.faces)
        haskey(on_face,f) || haskey(joints,f) || (push!(faces,face);continue)
        haskey(on_face,f) || continue
        haskey(joints,f) && throw(ArgumentError("$caller: the blend of $(name(1)) ends on one of its own faces"))
        append!(faces,_occ_without_strip(S,f,rolled,on_face[f],cuts,edges,number,edge!,tol,caller))
    end
    for (f,list) in joints
        push!(faces,_occ_with_ends(S,f,list,cuts,number,edges,name(1),tol,caller))
    end
    # the blend itself, one face for each edge of the contour
    for k in 1:n
        s=at(k,stops[k]+lens[k]/2);P,du,dv=_occ_surface_d1(blends[k].sg,lens[k]/2,0.5)
        # away from the ball inside the solid, towards the one outside; a chamfer to the edge's side
        away=r==0 ? _b3(s.C,P) : _b3(P,s.C);orev=(_b3dot(_b3cross(du,dv),away)>0)==convex ? 1 : -1
        line(v)=(lin2d=((0.0,v),(1.0,0.0)),)
        wire=Tuple{Int,Int,NamedTuple}[(e,1,line(0.0)) for e in pieces[(k,1)]];push!(wire,(to[k][1],1,to[k][2]))
        append!(wire,Tuple{Int,Int,NamedTuple}[(e,-1,line(1.0)) for e in reverse(pieces[(k,2)])]);push!(wire,(from[k][1],-1,from[k][2]))
        push!(faces,_BrepFace(merge(blends[k].sg,(pcurves=Dict{Int,NamedTuple}(),vertex_uv=Dict{Int,NTuple{2,Float64}}(),reversed=false)),0,orev,[wire]))
    end
    T=_BrepSolid(pts,ptags,edges,ctags,faces,false,S.listing,nothing)
    beside=Set(S.faces[f].stag for f in [Int[f for c in contour for f in c.faces];ends]);made=length(faces)-n+1:length(faces)
    others=Int[f for f in eachindex(T.faces) if !(f in made) && !(T.faces[f].stag in beside)]
    _occ_refuse_crossings(_occ_part(T,T.faces[made]),T,others,tol,caller)
    return T
end

# Whether the trace `pc` stays inside the face `f` over [x0,x1], clear of its edges but the cuts
# of its chart. Its ends can lie on edges.
function _occ_within_face(S,f,pc,curve,x0,x1,tol)
    face=S.faces[f];inside=_brep_trim_section(S,face,pc,false,tol;scrv=curve)
    sum(max(0.0,min(b,x1)-max(a,x0)) for (a,b) in inside;init=0.0)>=(x1-x0)*(1-1e-6) || return false
    uses=Dict{Int,Int}();foreach(((e,_,_),)->uses[e]=get(uses,e,0)+1,Iterators.flatten(face.wires))
    pu,pv=_brep_uperiod(face.sg),_brep_vperiod(face.sg);least=1e-6*(x1-x0)
    return all(Iterators.flatten(face.wires)) do (e,_,epc)
        ed=S.edges[e]
        uses[e]>1 || ed.curve.kind===:degenerate ||
            !any(x->x0+least<x<x1-least,_brep_pc_intersect(pc,epc,ed.t0,ed.t1,tol;pu,pv))
    end
end

# The face across which a contour ends: its edges `cuts` are shorter, and the ends of the blend
# (their edges with the traces on the face) close the gaps.
function _occ_with_ends(S,f,joints,cuts,number,edges,name,tol,caller)
    face=S.faces[f];fail()=throw(ArgumentError("$caller: the blend of $name does not end within Surface[$(face.stag)]"))
    short(e)=haskey(cuts,e) ? (known=[x for (key,x) in number if key[2]==S.ctags[e]];length(known)==1 ? known[1] : fail()) : e
    pu,pv=_brep_uperiod(face.sg),_brep_vperiod(face.sg)
    for x in joints, (e,_,pc) in Iterators.flatten(face.wires)
        # a fillet leaves the edges at its ends smoothly
        any(t->1e-3<t<1-1e-3,_brep_pc_intersect(x.pc,pc,S.edges[e].t0,S.edges[e].t1,tol;pu,pv)) && fail()
    end
    left=Set(eachindex(joints))
    wires=map(face.wires) do w
        now=Tuple{Int,Int,NamedTuple}[(short(e),s,pc) for (e,s,pc) in w];wire=Tuple{Int,Int,NamedTuple}[]
        for (k,(e,s,pc)) in enumerate(now)
            push!(wire,(e,s,pc));g,t,_=now[mod1(k+1,length(now))]
            a=s>0 ? edges[e].v2 : edges[e].v1;b=t>0 ? edges[g].v1 : edges[g].v2;a==b && continue
            j=findfirst(x->(a,b) in ((edges[x.edge].v1,edges[x.edge].v2),(edges[x.edge].v2,edges[x.edge].v1)),joints)
            j===nothing && fail()
            delete!(left,j);push!(wire,(joints[j].edge,edges[joints[j].edge].v1==a ? 1 : -1,joints[j].pc))
        end
        wire
    end
    isempty(left) || fail()
    return _BrepFace(face.sg,face.stag,face.orev,wires)
end

# The face `f` of S without the strip between the blended edges and the curves `lines` on it.
function _occ_without_strip(S,f,rolled,lines,cuts,edges,number,edge!,tol,caller)
    face=S.faces[f];gone=Set(S.ctags[e] for e in rolled)
    splits=Dict{Int,Vector{Float64}}(e=>sort(ts) for (e,ts) in cuts)
    regions,arcs,cycles=_brep_face_regions(S,face,1,splits,lines,NamedTuple[],tol,caller)
    old(ar)=ar.key[1]===:e
    strip(q)=any(c->any(((a,_),)->old(arcs[a]) && arcs[a].key[2] in gone,cycles[c]),q)
    length(regions)>count(strip,regions)>0 || throw(ArgumentError(
        "$caller: the blend covers Surface[$(face.stag)] or does not divide it"))
    # numbers of the arcs' edges: a cut of the chart can have become shorter
    at=Dict(c=>e for (e,c) in enumerate(S.ctags))
    function edge(ar)
        old(ar) || return ar.key[2]
        e=at[ar.key[2]];ed=S.edges[e];lo,hi=ar.key[3],ar.key[4]
        (lo,hi)==minmax(ed.t0,ed.t1) && return e
        get!(number,ar.key) do
            ends=map((lo,hi)) do t
                t==ed.t0 && return ed.v1
                t==ed.t1 && return ed.v2
                P=_brep_curve_eval(ed.curve,t)
                # the end of the contact curve that lies there
                near=[v for x in lines for v in (edges[x.se].v1,edges[x.se].v2)]
                Q=[_brep_curve_eval(x.crv,s) for x in lines for s in x.span]
                k=argmin([_b3dist(P,q) for q in Q]);return near[k]
            end
            edge!(ed.curve,lo,hi,ends...)
        end
    end
    left=_occ_runs_left(S,face,1)
    return [_BrepFace(face.sg,face.stag,face.orev,map(q) do c
        wire=Tuple{Int,Int,NamedTuple}[(edge(arcs[a]),(fwd⊻arcs[a].neg)==left ? 1 : -1,arcs[a].pc) for (a,fwd) in cycles[c]]
        left ? wire : reverse!(wire)
    end) for q in regions if !strip(q)]
end

# Blend the edges `wanted` of the volume `vid` (tag vt): those where the section of the faces
# changes by rolling, the others with tools.
function _occ_blend_edges!(m::GeoModel,kernel,vid,vt,wanted,caller)
    B=_occ_blend_body(kernel,vid);rolls=Set{UInt64}()
    # a contour in which one section changes rolls as a whole
    for (id,_,_) in wanted
        id in rolls && continue
        contour=UInt64[id]
        for e in contour, v in kernel.shapes[e].children
            next=_occ_blend_next(kernel,B,e,v,caller);next===nothing || next in contour || push!(contour,next)
        end
        any(contour) do e
            try
                _occ_blend_edge(kernel,B,e,B.around[e]...,caller);false
            catch refusal
                refusal isa _OCCBlendRefusal || rethrow()
                true
            end
        end && union!(rolls,contour)
    end
    isempty(rolls) && return _occ_blend_with_tools!(m,kernel,vid,vt,wanted,caller)
    middle(id)=(g=kernel.shapes[id].geometry.geometry;(g.t0+g.t1)/2)
    rest=[(id,amount,_occ_blend_normal(kernel,B,f,id,middle(id),caller)) for (id,(f,_),amount) in wanted if !(id in rolls)]
    _occ_blend_by_rolling!(m,kernel,vid,vt,[x for x in wanted if x[1] in rolls],caller)
    isempty(rest) && return nothing
    # the faces beside the others can be new
    B=_occ_blend_body(kernel,vid)
    now=map(rest) do (id,amount,n)
        haskey(B.around,id) || throw(ArgumentError("$caller: two blends meet in a corner where the section of one changes"))
        f,g=B.around[id];x,y=(_dot3(n,_occ_blend_normal(kernel,B,h,id,middle(id),caller)) for h in (f,g))
        (id,x>y ? (f,g) : (g,f),amount)
    end
    return _occ_blend_with_tools!(m,kernel,vid,vt,now,caller)
end
function _occ_blend_by_rolling!(m::GeoModel,kernel,vid,vt,wanted,caller)
    tag(id)=_model_occ_shape_tag(kernel,id,caller)
    named=map(wanted) do (id,faces,amount)
        _occ_blend_varies(amount) && throw(ArgumentError(
            "$caller: two radii are taken for straight edges between planes, not for Curve[$(tag(id))]"))
        (tag(id),map(tag,faces),amount)
    end
    before=Set(values(kernel.bindings));old=_model_occ_closure(kernel,UInt64[vid]);in_dt=[(3,vt)]
    out,_=_occ_in_boolean_frame(m,in_dt) do
        plan=_occ_rework_plan(m,in_dt,caller) do S,fresh,tol
            _occ_rolled(S,named,fresh,tol,caller)
        end
        _occ_finish_boolean!(m,plan,in_dt,[1],1,0,(false,false),caller;preserve=false)
    end
    return _occ_blend_replace!(m,kernel,vid,vt,last(only(e for e in out if e[1]==3)),before,old)
end
