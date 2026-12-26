# ── addThruSections ─────────────────────────────────────────────────────────
#
# `BRepOffsetAPI_ThruSections` as Gmsh 4.15.2 calls it: edges pair in the order of
# their wires; nothing is turned or split to fit, but for closed sections of different
# numbers of edges, which Gmsh leaves open (`_loft_match!`). Two sections, or `makeRuled`,
# join each pair of edges by straight lines: a cylinder, a cone or a rectangle where the
# edges allow it, else a ruled B-spline surface over the longer parameter range of the
# two. Three sections or more are approximated across by one surface per edge, whose
# outer edges are new. Parameters, orientation, tags and the order of faces and edges
# are Gmsh's. Unlike there, ruled walls keep the section curves (OpenCASCADE's conics
# are up to 1e-7 off, whatever their size), flat walls are planes, and a solid whose
# ends are not flat is refused instead of left open.

# A section's edge in the direction of its wire: its curve over its own parameters,
# `flip` minus them where the wire runs against it, as OpenCASCADE reverses a curve.
# `chart` maps the parameter of an edge to that of its curve where the two differ.
struct _LoftEdge{G,C}
    id::UInt64
    reversed::Bool
    geometry::G
    chart::C
    lo::Float64
    hi::Float64
    flip::Float64
end

function _loft_edge(kernel,id,reversed,caller)
    g=_model_occ_splined(kernel.shapes[id].geometry.geometry)
    a,b=Float64(g.t0),Float64(g.t1);chart=nothing
    flip=if g.occ===:line
        0.0
    elseif g.occ in (:circle,:ellipse)
        _OCC_TWO_PI
    elseif get(g,:curve,nothing) isa _ModelOCCNURBSCurve
        first(g.curve.curve.knots)+last(g.curve.curve.knots)
    elseif get(g,:curve,nothing) isa _ModelOCCReparamCurve
        chart=g.curve.reparam
        a,b=first(_occ_conic_reparam(chart,a)),first(_occ_conic_reparam(chart,b))
        first(g.curve.curve.knots)+last(g.curve.curve.knots)
    else
        throw(ArgumentError("$caller: unsupported edge curve kind $(g.occ)"))
    end
    lo,hi=reversed ? (flip-b,flip-a) : (a,b)
    hi>lo || throw(ArgumentError("$caller: a section edge has no length"))
    return _LoftEdge(id,reversed,g,chart,lo,hi,flip)
end

# Point and derivative at `x` of the edge in the wire's direction.
function _loft_edge_d1(e::_LoftEdge,x)
    g=e.geometry;t=e.reversed ? e.flip-x : Float64(x)
    p,d=if g.occ===:line
        _occ_line_point(g,t),NTuple{3,Float64}(g.dir)
    elseif g.occ===:circle
        _occ_circle_point(g,t),_occ_circle_derivative(g,t)
    elseif g.occ===:ellipse
        _occ_ellipse_point(g,t),_occ_ellipse_derivative(g,t)
    else
        _model_occ_curve_d2(g.curve isa _ModelOCCNURBSCurve ? g.curve : _ModelOCCNURBSCurve(:bspline,g.curve.curve),t)
    end
    return p,e.reversed ? .-d : d
end
_loft_is(e,kinds...)=e.geometry.occ in kinds

# The conic's centre and the axes of its circle: C + cos(x)·U + sin(x)·V.
function _loft_conic_frame(e::_LoftEdge)
    p(x)=first(_loft_edge_d1(e,x))
    a,b=p(0.0),p(Float64(π))
    return _occ3_scale(_occ3_add(a,b),0.5),_occ3_scale(_occ3_sub(a,b),0.5),
        _occ3_scale(_occ3_sub(p(π/2),p(1.5π)),0.5)
end

# The trace on a wall of an edge that spans u from `u0` at the given rate, at `v`.
function _loft_edge_trace(e::_LoftEdge,u0,rate,v)
    o=e.reversed ? u0+rate*(e.flip-e.lo) : u0-rate*e.lo
    d=e.reversed ? -rate : rate
    return e.chart===nothing ? (lin2d=((o,v),(d,0.0)),) : (tan2d=(e.chart,o,d,v),)
end

# ── sections with different numbers of edges ────────────────────────────────
#
# Cut to one number of edges as BRepFill_CompatibleWires does by its polar method: each
# corner is seen from the centre of its section, and every other section is cut at that
# angle unless a corner of its own stands within a tenth of an edge. The start of a
# circle or an ellipse is no corner. Sections that run the other way are turned, and all
# start at the first corner of the first one that has any.

# The part [a,b] of an edge in the direction of its wire.
function _loft_part(e::_LoftEdge,a,b)
    t0,t1=e.reversed ? (e.flip-b,e.flip-a) : (a,b);flip=e.flip
    if t0<0 && _loft_is(e,:circle,:ellipse)
        t0+=_OCC_TWO_PI;t1+=_OCC_TWO_PI;flip+=_OCC_TWO_PI
    end
    return _LoftEdge(zero(UInt64),e.reversed,merge(e.geometry,(t0=t0,t1=t1)),nothing,a,b,flip)
end

# A section's centre and the frame in which its angles count, carried from the section
# before by the least turn (`nothing` where the section runs the other way).
function _loft_view(section,old,caller)
    c=(0.0,0.0,0.0);len=0.0
    for e in section, panel in 0:3, i in 1:4, side in (-1,1)
        h=(e.hi-e.lo)/8;p,d=_loft_edge_d1(e,e.lo+(2panel+1+side*_OCC_GL_T[i])*h)
        w=_OCC_GL_W[i]*h*_occ_modulus(d);c=_occ3_add(c,_occ3_scale(p,w));len+=w
    end
    c=_occ3_scale(c,1/len);area=_loft_area_vector(section,c)
    _occ_modulus(area)>1e-3*len^2 || throw(ArgumentError(
        "$caller: sections with different numbers of edges must enclose an area"))
    z=_occ_dir(area)
    if old===nothing
        x=_occ3_sub(first(_loft_edge_d1(section[1],section[1].lo)),c)
    else
        n=_occ_cross(old.X,old.Y);k=_dot3(n,z)
        k<0 && return nothing
        v=_occ_cross(n,z);turned=_occ_cross(v,old.X)
        x=_occ3_add(_occ3_add(old.X,turned),_occ3_scale(_occ_cross(v,turned),1/(1+k)))
    end
    x=_occ_dir(_occ3_sub(x,_occ3_scale(z,_dot3(x,z))))
    return (centre=c,X=x,Y=_occ_cross(z,x))
end
function _loft_angle(view,p,near)
    d=_occ3_sub(p,view.centre)
    a=atan(_dot3(d,view.Y),_dot3(d,view.X))
    return a+2π*round((near-a)/2π)
end

function _loft_match!(edges,corners,turn,vertex!,edge!,caller)
    smooth=[length(s)==1 && _loft_is(s[1],:circle,:ellipse) for s in edges]
    views=[];angles=Vector{Float64}[]
    for j in eachindex(edges)
        view=_loft_view(edges[j],j==1 ? nothing : views[end],caller)
        if view===nothing
            edges[j]=turn.(reverse(edges[j]));corners[j]=reverse(corners[j])
            view=_loft_view(edges[j],views[end],caller)
        end
        push!(views,view)
        a=Float64[];near=0.0                          # the angle where each edge starts
        for e in edges[j], i in 0:16
            near=_loft_angle(view,first(_loft_edge_d1(e,e.lo+i*(e.hi-e.lo)/16)),near)
            i==0 && push!(a,near)
        end
        push!(a,near)
        all(>(1e-6),diff(a)) && abs(a[end]-a[1]-2π)<1e-6 || throw(ArgumentError(
            "$caller: sections with different numbers of edges must be seen whole from their centres"))
        push!(angles,a)
    end
    base=angles[something(findfirst(!,smooth),1)][1]
    turned(a)=(x=mod(a-base,2π);x>2π-1e-9 ? x-2π : x)
    corner=sort!([(turned(angles[j][k]),j,k) for j in eachindex(edges) if !smooth[j] for k in eachindex(edges[j])])
    # corners of different sections that are close to one another are one place
    near=0.1*2π/maximum(length,edges);places=Vector{NTuple{3,Real}}[]
    joins(g,p)=p[1]-g[1][1]<=near && all(q->q[2]!=p[2],g)
    for p in corner
        !isempty(places) && joins(places[end],p) ? push!(places[end],p) : push!(places,[p])
    end
    if length(places)>1 && all(p->joins([(q[1]-2π,q[2],q[3]) for q in places[end]],p),places[1])
        append!(places[1],[(q[1]-2π,q[2],q[3]) for q in pop!(places)])
    end
    for (j,section) in enumerate(edges)
        a=angles[j]
        cuts=map(places) do g                           # edge, parameter and vertex
            i=findfirst(q->q[2]==j,g)
            i===nothing || (k=Int(g[i][3]);return (k,section[k].lo,corners[j][k]))
            target=a[1]+mod(base+sum(first,g)/length(g)-a[1],2π)
            k=clamp(searchsortedlast(a,target),1,length(section));e=section[k];lo,hi=e.lo,e.hi
            for _ in 1:60
                x=(lo+hi)/2
                _loft_angle(views[j],first(_loft_edge_d1(e,x)),target)<target ? (lo=x) : (hi=x)
            end
            (k,(lo+hi)/2,vertex!(first(_loft_edge_d1(e,(lo+hi)/2))))
        end
        edges[j]=map(eachindex(cuts)) do i
            (k,x,u),(l,y,v)=cuts[i],cuts[mod1(i+1,end)];e=section[k]
            smooth[j] ? y<=x && (y+=2π) : (l==k && y>x) || (y=e.hi)
            !smooth[j] && x==e.lo && y==e.hi ? e : edge!(_loft_part(e,x,y),u,v)
        end
        corners[j]=[c[3] for c in cuts[[1:end;1]]]
    end
    return nothing
end

# ── conics as polynomials ───────────────────────────────────────────────────
#
# `GeomConvert_ApproxCurve` (`AdvApprox_SimpleApprox`, C1, degree ≤ 14): the cubic
# with both ends and their derivatives, plus the rest expanded in the L²-orthonormal
# J_k(x) = c·(1-x²)²·P_k^(4,4)(x) on [-1,1] up to degree 23. The degree is the lowest
# whose left-out terms, each at its largest value, stay within the tolerance; a piece
# where degree 14 does not is halved.
const _LOFT_J_TERMS=20
const _LOFT_J=Base.OncePerProcess{@NamedTuple{x::Vector{Float64},w::Vector{Float64},
        J::Matrix{Float64},peak::Vector{Float64},scale::Vector{Float64}}}() do
    x=Float64[];w=Float64[]
    for panel in 0:31, i in 1:4, side in (-1.0,1.0)
        push!(x,(2panel+1)/32-1+side*_OCC_GL_T[i]/32);push!(w,_OCC_GL_W[i]/32)
    end
    values(points)=begin
        out=Matrix{Float64}(undef,length(points),_LOFT_J_TERMS)
        for (r,t) in enumerate(points)
            a,b=0.0,1.0;e=(1-t*t)^2           # e·(5)_k/(9)_k times the Gegenbauer C_k^(9/2)
            for k in 0:_LOFT_J_TERMS-1
                k>0 && (e*=(k+4)/(k+8))
                out[r,k+1]=e*b
                a,b=b,(2(k+4.5)*t*b-(k+8)*a)/(k+1)
            end
        end
        out
    end
    J=values(x)
    scale=Float64[1/sqrt(sum(w.*J[:,k].^2)) for k in 1:_LOFT_J_TERMS]
    fine=values(range(-1,1;length=4001))
    peak=Float64[maximum(abs,@view fine[:,k])*scale[k] for k in 1:_LOFT_J_TERMS]
    return (;x,w,J=J.*scale',peak,scale)
end

# Bernstein poles of J_k, of degree k+4.
function _loft_j_poles(k,scale)
    m=k+4;out=zeros(Float64,m+1)
    for j in 0:k
        out[j+3]=(iseven(k-j) ? 16.0 : -16.0)*scale*binomial(k+4,j)*binomial(k+4,k-j)/binomial(m,j+2)
    end
    return out
end
function _loft_elevate(poles,n)
    while length(poles)<=n
        q=length(poles)
        poles=[i==0 ? poles[1] : i==q ? poles[q] : (i/q).*poles[i].+(1-i/q).*poles[i+1] for i in 0:q]
    end
    return poles
end

# Bernstein poles of (cos, sin)(Δs), s in [0,1], for the vectors U and V that will
# carry them, and whether the tolerance is met.
function _loft_arc_poles(Δ,U,V,tol)
    basis=_LOFT_J()
    ends=((1.0,0.0),(0.0,Δ),(cos(Δ),sin(Δ)),(-Δ*sin(Δ),Δ*cos(Δ)))
    cubic=[ends[1],ends[1].+ends[2]./3,ends[3].-ends[4]./3,ends[3]]
    terms=[(0.0,0.0) for _ in 1:_LOFT_J_TERMS]
    for (r,x) in enumerate(basis.x)
        s=(1+x)/2;q=1-s
        rest=(cos(Δ*s),sin(Δ*s)).-(q^3 .*cubic[1].+3s*q*q.*cubic[2].+3s*s*q.*cubic[3].+s^3 .*cubic[4])
        for k in 1:_LOFT_J_TERMS
            terms[k]=terms[k].+(basis.w[r]*basis.J[r,k]).*rest
        end
    end
    left=(0.0,0.0,0.0);n=3;met=true
    for k in _LOFT_J_TERMS:-1:1
        more=left.+abs.(terms[k][1].*U.+terms[k][2].*V).*basis.peak[k]
        _occ_modulus(more)>tol && k+3<=14 && (n=k+3;met=_occ_modulus(left)<=tol;break)
        left=more
    end
    poles=_loft_elevate(cubic,n)
    for k in 0:n-4
        poles=map((p,b)->p.+terms[k+1].*b,poles,_loft_elevate(_loft_j_poles(k,basis.scale[k+1]),n))
    end
    return poles,met
end

# A conic edge as a polynomial B-spline over its own parameters, within `tol` and a
# millionth of its radius (OpenCASCADE's 1e-7 spoils small ones).
function _loft_conic(e::_LoftEdge,tol)
    C,U,V=_loft_conic_frame(e)
    tol=min(tol,1e-6*max(_occ_modulus(U),_occ_modulus(V)))
    pieces=1
    while true
        Δ=(e.hi-e.lo)/pieces
        parts=map(0:pieces-1) do i
            s,c=sincos(e.lo+i*Δ)
            u=_occ3_add(_occ3_scale(U,c),_occ3_scale(V,s))
            v=_occ3_sub(_occ3_scale(V,c),_occ3_scale(U,s))
            (u,v,_loft_arc_poles(Δ,u,v,tol)...)
        end
        if !all(last,parts) && pieces<16
            pieces*=2;continue
        end
        n=maximum(length(p[3])-1 for p in parts)
        poles=NTuple{3,Float64}[];knots=fill(e.lo,n+1)
        for (i,(u,v,q,_)) in enumerate(parts)
            q=_loft_elevate(q,n)
            # pieces join with one derivative: the pole between two is left out
            for r in (i==1 ? 1 : 2):(i==pieces ? n+1 : n)
                push!(poles,_occ3_add(C,_occ3_add(_occ3_scale(u,q[r][1]),_occ3_scale(v,q[r][2]))))
            end
            i<pieces && append!(knots,fill(e.lo+i*Δ,n-1))
        end
        poles[1]=first(_loft_edge_d1(e,e.lo));poles[end]=first(_loft_edge_d1(e,e.hi))
        append!(knots,fill(e.hi,n+1))
        return NURBS.NURBSCurve(n,knots,poles,ones(length(poles)))
    end
end

# The part [a,b] of a spline.
function _loft_nc_segment(c::NURBS.NURBSCurve,a,b)
    p=c.degree
    for u in (a,b)
        first(c.knots)<u<last(c.knots) || continue
        for _ in count(==(u),c.knots)+1:p
            c=_loft_nc_insert(c,u)
        end
    end
    U=c.knots
    range=searchsortedlast(U,a)-p:searchsortedfirst(U,b)-1
    return NURBS.NURBSCurve(p,vcat(fill(a,p+1),filter(k->a<k<b,U),fill(b,p+1)),
        c.controls[range],c.weights[range])
end

# The edge as a B-spline over [0,1], conics within `tol`.
function _loft_edge_curve(e::_LoftEdge,tol)
    c=if _loft_is(e,:line)
        NURBS.NURBSCurve(1,Float64[0,0,1,1],[first(_loft_edge_d1(e,x)) for x in (e.lo,e.hi)],[1.0,1.0])
    elseif _loft_is(e,:circle,:ellipse)
        _loft_conic(e,tol)
    elseif e.reversed
        _loft_nc_reverse(_loft_nc_segment(e.geometry.curve.curve,e.flip-e.hi,e.flip-e.lo))
    else
        _loft_nc_segment(e.geometry.curve.curve,e.lo,e.hi)
    end
    return _loft_nc_rescale01(c)
end

# Curves over [0,1] with one degree and one knot vector; knots that differ by rounding
# are one.
function _loft_common(curves)
    seen=Float64[0.0,1.0]
    curves=map(curves) do c
        knots=map(c.knots) do k
            i=findfirst(s->abs(s-k)<=1e-9,seen)
            i===nothing ? (push!(seen,k);k) : seen[i]
        end
        NURBS.NURBSCurve(c.degree,knots,c.controls,c.weights)
    end
    return _loft_nc_unify(curves)
end

# ── walls ───────────────────────────────────────────────────────────────────

# The wall between two edges: its record without traces, its range of u, its largest v,
# and the weights of the two sections at both ends of u where they are not all 1.
function _loft_ruled_wall(a::_LoftEdge,b::_LoftEdge)
    A,B=_loft_edge_d1(a,a.lo)[1],_loft_edge_d1(b,b.lo)[1]
    size=max(_b3dist(A,B),_b3dist(A,_loft_edge_d1(a,a.hi)[1]),_b3dist(B,_loft_edge_d1(b,b.hi)[1]))
    round(e)=_loft_is(e,:circle) || _loft_is(e,:ellipse) && e.geometry.rx==e.geometry.ry      # `addDisk`
    if round(a) && round(b)
        wall=_loft_quadric_wall(a,b)
        wall===nothing || return wall
    elseif _loft_is(a,:line) && _loft_is(b,:line)
        d,e=(_occ3_sub(first(_loft_edge_d1(q,q.hi)),p) for (q,p) in ((a,A),(b,B)))
        n=_occ_cross(d,_occ3_sub(B,A))
        flat=abs(_dot3(n,e))<=1e-11*_occ_modulus(n)*size
        # where the two run against each other, the sides cross
        if flat && _dot3(d,e)>0 && _occ_modulus(n)>1e-9*size^2
            rectangle=_occ_modulus(_occ3_sub(d,e))<=1e-9*size &&
                abs(_dot3(d,_occ3_sub(B,A)))<=1e-12*size*_occ_modulus(d)
            return (kind=:plane,rectangle)
        end
    end
    lo,hi=b.hi-b.lo>a.hi-a.lo ? (b.lo,b.hi) : (a.lo,a.hi)
    size=max(size,(q->_loft_is(q,:circle,:ellipse) ?
        maximum(_occ_modulus,_loft_conic_frame(q)[2:3]) : 0.0).((a,b))...)
    p,q=_loft_common([_loft_edge_curve(e,1e-13*size) for e in (a,b)])
    knots=map(k->k==1 ? hi : lo+k*(hi-lo),p.knots)
    patch=NURBS.NURBSSurface(p.degree,1,knots,Float64[0,0,1,1],hcat(p.controls,q.controls),hcat(p.weights,q.weights))
    return (kind=:tensor_bspline,record=(occ=:tensor_bspline,patch=_ModelNURBSSurface(:bspline,patch),
        ruled_bounds=true),u=(lo,hi),v=1.0,
        ends=((p.weights[1],q.weights[1]),(p.weights[end],q.weights[end])))
end

# A cylinder or a cone between two arcs around one axis that start and end side by side.
function _loft_quadric_wall(a,b)
    (C1,U1,V1),(C2,U2,V2)=_loft_conic_frame(a),_loft_conic_frame(b)
    r1,r2=_occ_modulus(U1),_occ_modulus(U2)
    X,Y=_occ3_scale(U1,1/r1),_occ3_scale(V1,1/r1)
    axis=_occ_cross(X,Y);d=_occ3_sub(C2,C1);h=_dot3(d,axis)
    abs(h)>1e-9*max(r1,r2) || return nothing
    _occ_modulus(_occ3_sub(d,_occ3_scale(axis,h)))<=1e-11*max(r1,r2,abs(h)) || return nothing
    abs((a.hi-a.lo)-(b.hi-b.lo))<=1e-11 || return nothing
    direction(e,U,V,r)=(s=sincos(e.lo);_occ3_scale(_occ3_add(_occ3_scale(U,s[2]),_occ3_scale(V,s[1])),1/r))
    side(e,U,V,r)=(s=sincos(e.lo);_occ3_scale(_occ3_sub(_occ3_scale(V,s[2]),_occ3_scale(U,s[1])),1/r))
    all(((f,)->_occ_modulus(_occ3_sub(f(a,U1,V1,r1),f(b,U2,V2,r2)))<=1e-11),(direction,side)) || return nothing
    h<0 && (axis=.-axis;h=-h)
    whole=a.lo==0.0 && a.hi==_OCC_TWO_PI
    extra=whole ? (;) : (trimmed=true,)
    record=abs(r1-r2)<=1e-11*r1 ?
        (occ=:cylinder,center=C1,axis=axis,X=X,Y=Y,radius=r1,height=h,extra...) :
        (occ=:cone,center=C1,axis=axis,X=X,Y=Y,r1=r1,r2=r2,height=h,extra...)
    return (kind=record.occ,record=record,u=(a.lo,a.hi),v=record.occ===:cylinder ? h : hypot(h,r2-r1),
        ends=((1.0,1.0),(1.0,1.0)))
end

# The smooth walls: one surface per edge over u in [k-1,k], v in [0,1].
function _loft_smooth_walls(edges,parametrization,continuity,max_degree,caller)
    nsec,ne=length(edges),length(edges[1])
    nets=[[_loft_edge_curve(e,_OCC_CONFUSION) for e in section] for section in edges]
    X,W,scale=_loft_occ_sections(nets)
    v=_loft_occ_params(X,W,parametrization,caller)
    # `AppBlend_AppSurf::SetContinuity`: C1 is 1, C2 (the default) 2, all others 3;
    # maxDegree is never below 2
    order=continuity in ("","C2") ? 2 : continuity=="C1" ? 1 : 3
    degree,knots,fit=_loft_occ_vfit(X,W,v,max(max_degree>0 ? Int(max_degree) : 8,2),order,caller)
    # with equal weights the poles themselves are fitted: fitted weights would come
    # back 1±ulp, a rational surface to every later evaluator
    polynomial=all(==(first(W)),W)
    return map(1:ne) do k
        columns=_loft_common([net[k] for net in nets])
        homogeneous=_loft_hcurve.(columns);nu=length(columns[1].controls);nv=size(fit,1)
        controls=Matrix{NTuple{3,Float64}}(undef,nu,nv);weights=ones(Float64,nu,nv)
        for i in 1:nu, r in 1:nv
            if polynomial
                controls[i,r]=reduce(_occ3_add,_occ3_scale(columns[j].controls[i],fit[r,j]) for j in 1:nsec)
                continue
            end
            p=reduce((x,y)->x.+y,(fit[r,j]*scale[j,k]).*homogeneous[j][i] for j in 1:nsec)
            isfinite(p[4]) && p[4]>0 || throw(ArgumentError("$caller: loft produced a non-positive control weight"))
            controls[i,r]=(p[1]/p[4],p[2]/p[4],p[3]/p[4]);weights[i,r]=p[4]
        end
        NURBS.NURBSSurface(columns[1].degree,degree,columns[1].knots.+(k-1),knots,controls,weights)
    end
end

# ── orientation ─────────────────────────────────────────────────────────────

# Three times the volume that a ruled wall sees from `c`, by its normal du×dv.
function _loft_ruled_flux(a::_LoftEdge,b::_LoftEdge,c)
    flux=0.0
    for panel in 0:3, i in 1:4, si in (-1,1)
        s=(2panel+1+si*_OCC_GL_T[i])/8;w=_OCC_GL_W[i]/8
        p,dp=_loft_edge_d1(a,a.lo+s*(a.hi-a.lo));q,dq=_loft_edge_d1(b,b.lo+s*(b.hi-b.lo))
        dp=_occ3_scale(dp,a.hi-a.lo);dq=_occ3_scale(dq,b.hi-b.lo);L=_occ3_sub(q,p)
        for (v,g) in ((0.5-sqrt(0.15),5/18),(0.5,4/9),(0.5+sqrt(0.15),5/18))
            r=_occ3_add(p,_occ3_scale(L,v));du=_occ3_add(dp,_occ3_scale(_occ3_sub(dq,dp),v))
            flux+=w*g*_dot3(_occ3_sub(r,c),_occ_cross(du,L))
        end
    end
    return flux
end

# The area vector of a section as seen from `c`.
function _loft_area_vector(section,c)
    area=(0.0,0.0,0.0)
    for e in section, panel in 0:3, i in 1:4, side in (-1,1)
        h=(e.hi-e.lo)/8
        p,d=_loft_edge_d1(e,e.lo+(2panel+1+side*_OCC_GL_T[i])*h)
        area=_occ3_add(area,_occ3_scale(_occ_cross(_occ3_sub(p,c),d),_OCC_GL_W[i]*h/2))
    end
    return area
end

# The frame BRepBuilderAPI_FindPlane gives the plane of an end, from its edges in the
# order of the wire: that of the first conic; else X runs from the first point to the
# farthest one, and the first point farthest from that line sets the normal.
function _loft_end_frame(records)
    points=NTuple{3,Float64}[]
    for g in records
        g.occ in (:circle,:ellipse) &&
            return NTuple{3,Float64}(g.center),_occ_dir(NTuple{3,Float64}(g.X)),_occ_dir(NTuple{3,Float64}(g.n))
        n=g.occ===:line ? 3 : length(g.curve.curve.controls)
        for i in 0:n-1
            x=g.t0+(g.t1-g.t0)*i/(n-1)
            push!(points,g.occ===:line ? _occ_line_point(g,x) :
                first(_model_occ_curve_d2(g.curve isa _ModelOCCNURBSCurve ? g.curve : _ModelOCCNURBSCurve(:bspline,g.curve.curve),x)))
        end
    end
    p=points[1]
    d=_occ3_sub(points[argmax([_dot3(_occ3_sub(q,p),_occ3_sub(q,p)) for q in points])],p)
    n=[_occ_cross(d,_occ3_sub(q,p)) for q in points]
    return p,_occ_dir(d),_occ_dir(n[argmax([_dot3(v,v) for v in n])])
end

# ── shapes ──────────────────────────────────────────────────────────────────

function _model_occ_thru_sections!(m::GeoModel,tag,wire_tags;make_solid=true,make_ruled=false,
        max_degree=-1,continuity="",parametrization="",smoothing=false)
    caller="OCC.addThruSections"
    kernel=m.occ_kernel
    requested=_model_occ_requested_tag(tag,caller)
    make_solid=_flag(make_solid,caller,"makeSolid")
    make_ruled=_flag(make_ruled,caller,"makeRuled")
    smoothing=_flag(smoothing,caller,"smoothing")
    dim=make_solid ? 3 : 2
    nsec=length(wire_tags)
    nsec>=2 || throw(ArgumentError("$caller: ThruSections require at least 2 wires"))
    smoothing && throw(ArgumentError("$caller: smoothing loft is not implemented"))
    max_degree isa Integer && !(max_degree isa Bool) ||
        throw(ArgumentError("$caller: maxDegree must be an integer"))
    continuity in ("","C0","C1","C2","C3","CN","G1","G2") ||
        throw(ArgumentError("$caller: unknown continuity '$continuity'"))
    parametrization in ("","ChordLength","Centripetal","IsoParametric") ||
        throw(ArgumentError("$caller: unknown parametrization '$parametrization'"))
    requested>=0 && haskey(kernel.bindings,(dim,requested)) && throw(ArgumentError(
        "$caller: OCC $(dim==3 ? "Volume" : "Surface")[$requested] already exists"))
    requested==0 && (requested=-1)
    # Stage 1: the sections, nothing is changed before all surfaces are made
    wires=map(wire_tags) do t
        t isa Integer || throw(ArgumentError("$caller: wire tags must be integers"))
        id=get(kernel.bindings,(-1,Int(t)),nothing)
        id===nothing && throw(ArgumentError("$caller: Unknown OpenCASCADE wire or curve loop with tag $t"))
        isempty(kernel.shapes[id].geometry.uses) && throw(ArgumentError("$caller: wire tag $t has no edges"))
        id
    end
    edges=[[_loft_edge(kernel,id,rev,caller) for (id,rev) in kernel.shapes[w].geometry.uses] for w in wires]
    ends(e)=(c=kernel.shapes[e.id].children;e.reversed ? (c[2],c[1]) : (c[1],c[2]))
    corners=[push!([ends(e)[1] for e in s],ends(s[end])[2]) for s in edges]     # vertices, ne+1 per section
    closed=[c[1]==c[end] for c in corners]
    make_solid && !all(closed) && throw(ArgumentError("$caller: Making solid requires closed wires"))
    allequal(closed) || throw(ArgumentError("$caller: cannot loft mixed open and closed sections"))
    ring=wires[1]==wires[end] && nsec>2
    ruled=make_ruled || nsec==2
    # new shapes are numbered here and bound when all are made
    sw=_model_occ_sweep_setup((0.0,0.0,0.0),caller,kernel)
    function shape!(d,record,children=())
        id=_model_occ_sweep_id!(sw,kernel)
        _model_occ_sweep_bind!(sw,d,_model_occ_sweep_tag!(sw,kernel,d),id,_ModelOCCShape(d,record,UInt64[children...]))
        return id
    end
    edge!(record,kind,children)=shape!(1,(kind=kind,geometry=record),children)
    matched=!allequal(length.(edges))
    if matched
        closed[1] && !ring || throw(ArgumentError(
            "$caller: sections with different numbers of edges must be closed and end apart"))
        edges=Vector{_LoftEdge}[s for s in edges]
        _loft_match!(edges,corners,e->_loft_edge(kernel,e.id,!e.reversed,caller),
            p->shape!(0,(point=p,mesh_size=0.0)),
            (e,u,v)->ruled ? _LoftEdge(edge!(e.geometry,_loft_is(e,:line,:circle,:ellipse) ? e.geometry.occ : :tensor_bspline,
                e.reversed ? (v,u) : (u,v)),e.reversed,e.geometry,nothing,e.lo,e.hi,e.flip) : e,caller)
    end
    ne=length(edges[1])
    gaps=ruled ? nsec-1 : 1
    # `_multiBind` refuses the second face of one requested tag
    !make_solid && requested>0 && gaps*ne>1 && throw(ArgumentError(
        "$caller: Cannot bind multiple surfaces to single tag $requested"))
    walls=ruled ? [_loft_ruled_wall(edges[j][k],edges[j+1][k]) for k in 1:ne, j in 1:gaps] :
        _loft_smooth_walls(edges,parametrization,continuity,max_degree,caller)

    # Stage 2: new edges, met as each face runs around: first section, the side at its
    # end, second section, the side at its start
    shape_of=id->_model_occ_sweep_shape_of(sw,kernel,id)
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
    place(v)=shape_of(v).geometry.point
    iso(knots,degree,controls,weights)=(cv=_ModelOCCNURBSCurve(:bspline,NURBS.NURBSCurve(degree,knots,controls,weights));
        (occ=:copied_curve,curve=cv,t0=first(knots),t1=last(knots)))
    column(k)=k>ne && closed[1] ? 1 : k
    sides=Dict{Tuple{Int,Int},UInt64}();outer=Dict{Tuple{Int,Int},UInt64}()
    function side!(j,k,wall,last_u)
        get!(sides,(j,column(k))) do
            if ruled
                a,b=corners[j][k],corners[j+1][k];p,q=place(a),place(b)
                _b3dist(p,q)>0 || throw(ArgumentError("$caller: loft collapsed on coincident section vertices"))
                return edge!((occ=:line,origin=p,dir=_occ3_sub(q,p),t0=0.0,t1=1.0,
                    native_type=wall.kind===:tensor_bspline ? "BSpline" : "Bezier"),:line,(a,b))
            end
            i=last_u ? size(wall.controls,1) : 1
            edge!(iso(wall.knots_v,wall.degree_v,wall.controls[i,:],wall.weights[i,:]),:tensor_bspline,
                (corners[1][k],corners[end][k]))
        end
    end
    function outer!(j,k,wall)
        if ruled
            # a curve that was moved or removed after its wire was made has no number
            id=edges[j][k].id
            for part in (id,shape_of(id).children...)
                (haskey(kernel.shape_tags,part) || haskey(sw.tags,part)) && continue
                d=shape_of(part).dimension
                _model_occ_sweep_bind!(sw,d,_model_occ_sweep_tag!(sw,kernel,d),part,shape_of(part))
            end
            return id
        end
        get!(outer,(ring ? 1 : j,k)) do
            i=j==1 ? 1 : size(wall.controls,2);e=edges[j][k]
            record=iso(wall.knots_u,wall.degree_u,wall.controls[:,i],wall.weights[:,i])
            # a blend takes the rim for the circle it approximates, whose angle x is
            # at a+b·x of the rim
            if _loft_is(e,:circle) && corners[j][k]==corners[j][k+1]
                b=(e.reversed ? -1 : 1)/(e.hi-e.lo)
                record=merge(record,(approx_of=e.geometry,approx_map=(k-1+(e.reversed ? e.flip-e.lo : -e.lo)*abs(b),b)))
            end
            edge!(record,:tensor_bspline,(corners[j][k],corners[j][k+1]))
        end
    end

    # Stage 3: which way the walls face. By du×dv they face out of a section that runs
    # counterclockwise about the loft's direction, the first end against it
    turned=false;areas=nothing
    if make_solid
        c=place(corners[1][1])
        flux=ruled ? sum(_loft_ruled_flux(edges[j][k],edges[j+1][k],c) for k in 1:ne, j in 1:gaps) :
            sum(_loft_patch_flux(w,c) for w in walls)
        if !ring
            areas=(_occ3_scale(_loft_area_vector(edges[1],c),-1.0),_loft_area_vector(edges[end],c))
            flux+=_dot3(_occ3_sub(place(corners[end][1]),c),areas[2])
        end
        turned=flux<0
    end

    # Stage 4: faces
    faces=Tuple{UInt64,Bool}[]
    function face!(kind,record,wire_id,reversed)
        id=_model_occ_sweep_id!(sw,kernel)
        t=!make_solid && isempty(faces) && requested>0 ? requested : _model_occ_sweep_tag!(sw,kernel,2)
        t==requested && !make_solid && (sw.cursor[5]=max(sw.cursor[5],t))
        _model_occ_sweep_bind!(sw,2,t,id,_ModelOCCShape(2,(kind=kind,geometry=record),UInt64[wire_id]))
        push!(faces,(id,reversed))
    end
    wire!(uses)=shape!(-1,(uses=uses,),first.(uses))
    for j in 1:gaps, k in 1:ne
        wall=ruled ? walls[k,j] : walls[k];top=ruled ? j+1 : nsec
        low=outer!(j,k,wall);right=side!(j,k+1,wall,true);high=outer!(top,k,wall);left=side!(j,k,wall,false)
        uses=ruled ? Tuple{UInt64,Bool}[(low,edges[j][k].reversed),(right,false),(high,!edges[top][k].reversed),(left,true)] :
            Tuple{UInt64,Bool}[(low,false),(right,false),(high,true),(left,true)]
        wire=wire!(uses)
        if ruled && wall.kind===:plane
            plane=_model_occ_plane_face_geometry(shape_of,tag_of,[uses],caller)
            if wall.rectangle
                e=edges[top][k];x=_occ_dir(_loft_edge_d1(e,e.lo)[2])
                plane=_occ_plane_reframe(plane,shape_of,tag_of,[uses],NTuple{3,Float64}(e.geometry.origin),
                    x,_occ_cross(plane.axis,x))
            end
            face!(:plane,merge(plane,(reversed=turned,)),wire,turned)
            continue
        end
        record,u,vtop=ruled ? (wall.record,wall.u,wall.v) :
            ((occ=:tensor_bspline,patch=_ModelNURBSSurface(:bspline,wall)),(k-1.0,Float64(k)),1.0)
        traces=Dict{Int,NamedTuple}()
        function trace!(id,pc,reversed)
            e=get(traces,tag_of(id),(fwd=nothing,rev=nothing))
            traces[tag_of(id)]=reversed ? (fwd=e.fwd,rev=pc) : (fwd=pc,rev=e.rev)
        end
        for (id,j,v,back) in ((low,j,0.0,false),(high,top,vtop,ring && !ruled))
            e=edges[j][k]
            trace!(id,ruled ? _loft_edge_trace(e,u[1],(u[2]-u[1])/(e.hi-e.lo),v) : (lin2d=((0.0,v),(1.0,0.0)),),back)
        end
        for (id,x,w,back) in ((left,u[1],ruled ? wall.ends[1] : (1.0,1.0),true),(right,u[2],ruled ? wall.ends[2] : (1.0,1.0),false))
            trace!(id,_loft_ruled_seam_pcurve(x,0.0,1.0,0.0,vtop,w...),back && left==right)
        end
        if haskey(record,:patch)
            uv=Dict{Int,NTuple{2,Float64}}(tag_of(corners[i][c])=>(x,y)
                for (i,y) in ((j,0.0),(top,vtop)) for (c,x) in ((k,u[1]),(k+1,u[2])))
            record=merge(record,(vertex_uv=uv,))
        end
        face!(wall isa NURBS.NURBSSurface ? :tensor_bspline : wall.kind,
            merge(record,(pcurves=_brep_pc_slots(traces),reversed=turned)),wire,turned)
    end
    loose=UInt64[];stored=Dict{UInt64,Vector{UInt64}}()
    # the wire as BRepBuilderAPI_MakeFace takes it: new edges run backwards at the first end
    end_uses(n,j)=ruled ? Tuple{UInt64,Bool}[(e.id,e.reversed) for e in edges[j]] :
        Tuple{UInt64,Bool}[(outer[(j,n==1 ? mod1(2-k,ne) : k)],n==1) for k in 1:ne]
    # OpenCASCADE closes a loft between two flat ends. If one of them is not flat, the walls
    # alone make the solid, and it stays open.
    if make_solid && !ring && all(((n,j),)->_model_occ_wire_plane_geometry(shape_of,tag_of,[end_uses(n,j)],caller)!==nothing,
            enumerate((1,nsec)))
        for (n,j) in enumerate((1,nsec))
            # a wire clockwise about the plane's normal is turned
            uses=end_uses(n,j)
            origin,X,normal=_loft_end_frame([shape_of(id).geometry.geometry for (id,_) in uses])
            inside=(_dot3(normal,areas[n])>0)⊻(ruled && n==1)
            wire=if inside
                ruled && !matched ? wires[j] : wire!(uses)
            else
                # a turned wire starts at the edge it stores last
                last_edge=ruled ? edges[j][ne].id : outer[(j,ne)]
                uses=[(id,!r) for (id,r) in reverse(uses)]
                uses=circshift(uses,1-findfirst(u->u[1]==last_edge,uses))
                if ruled && !matched
                    # the section's own wire, held backwards by this face alone
                    id=_model_occ_sweep_id!(sw,kernel);push!(loose,id)
                    sw.shapes[id]=_ModelOCCShape(-1,(uses=uses,held=wires[j]),first.(uses))
                    id
                else
                    wire!(uses)
                end
            end
            plane=_model_occ_wire_plane_geometry(shape_of,tag_of,[uses],caller;orient=normal)
            plane=_occ_plane_reframe(plane,shape_of,tag_of,[uses],origin,X,_occ_cross(plane.axis,X))
            inward=(_dot3(plane.axis,areas[n])<0)⊻turned
            face!(:plane,merge(plane,(reversed=inward,)),wire,inward)
            # its explorer meets the edges as the wire stores them
            stored[faces[end][1]]=UInt64[ruled ? edges[j][k].id : outer[(j,k)] for k in 1:ne]
        end
    end
    out=Tuple{Int,Int}[]
    if make_solid
        shell=shape!(-2,(uses=faces,),first.(faces))
        t=_model_occ_next_tag(kernel,3,requested,caller)
        _model_occ_sweep_bind!(sw,3,t,_model_occ_sweep_id!(sw,kernel),_ModelOCCShape(3,(kind=:solid,),UInt64[shell]))
        push!(out,(3,t))
    else
        append!(out,((2,tag_of(f)) for (f,_) in faces))
    end
    for id in loose
        kernel.shapes[id]=sw.shapes[id]
    end
    for (dimension,t,id,shape) in sw.pending
        _model_occ_bind_shape!(kernel,dimension,t,id,shape)
    end
    merge!(kernel.explorer,stored)
    kernel.next_shape=max(kernel.next_shape,sw.next_id)
    return out
end
