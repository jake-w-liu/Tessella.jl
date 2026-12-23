# The cross field of Mesh.Algorithm 8 (Frontal-Delaunay for Quads): the
# direction the quadrangles follow at a point of the parameter plane. With
# Mesh.CrossFieldClosestPoint, the default, `backgroundMesh::getAngle` averages
# the directions at the two boundary nodes closest to the point
# (`propagateCrossFieldByDistance`). A direction is an angle modulo a quarter
# turn, so it is stored as the cosine and sine of four times the angle.
# One cut of the search tree: the points below `value` on `axis` and those above, each
# the number of a cut or, negative, of a node, in a box from `low` to `high` on `axis`.
struct _GmshCrossCut
    axis::Int
    value::Float64
    low::Float64
    high::Float64
    below::Int32
    above::Int32
end
struct _GmshCrossField
    u::Vector{Float64}
    v::Vector{Float64}
    cos4::Vector{Float64}
    sin4::Vector{Float64}
    # The k-d tree of ANN, the search library of Gmsh. It decides which of the
    # nodes at the same distance counts as closest.
    cuts::Vector{_GmshCrossCut}
    root::Int32
    low::NTuple{2,Float64}
    high::NTuple{2,Float64}
end

# `lines` holds the lines of the boundary Curves with the angle of each against
# ∂u: `((node, uv), (node, uv), angle)`. A node averages its lines in this order
# and lies where the first of them has it.
function _gmsh_cross_field(lines)
    place=Dict{UInt64,Int}();u=Float64[];v=Float64[];cos4=Float64[];sin4=Float64[]
    for (first,last,angle) in lines
        s,c=_gm87_sincos(4*_gmsh_quarter_turn(angle))
        for (node,uv) in (first,last)
            k=get(place,node,0)
            if k==0
                push!(u,uv[1]);push!(v,uv[2]);push!(cos4,c);push!(sin4,s)
                place[node]=length(u)
            else
                cos4[k]=0.5*(cos4[k]+c);sin4[k]=0.5*(sin4[k]+s)
            end
        end
    end
    order=Int[place[node] for node in sort!(collect(keys(place)))]
    u=u[order];v=v[order]
    points=Int32.(eachindex(u));cuts=_GmshCrossCut[]
    low,high=isempty(u) ? ((0.0,0.0),(0.0,0.0)) :
        ((minimum(u),minimum(v)),(maximum(u),maximum(v)))
    root=isempty(u) ? Int32(0) : _gmsh_cross_tree!(cuts,points,(u,v),1,length(u),low,high)
    return _GmshCrossField(u,v,cos4[order],sin4[order],cuts,root,low,high)
end

# `rkd_tree` with one point per leaf over the box from `low` to `high`, and
# `sl_midpt_split`: the middle of the longest side of the box cuts it, or, if all
# points lie beyond, the first of them.
function _gmsh_cross_tree!(cuts,points,x,from,to,low,high)
    from==to && return -points[from]
    sides=high.-low
    longest=maximum(sides);spread=-1.0;axis=1;least=0.0;most=0.0
    for d in 1:2
        sides[d]>=(1-0.001)*longest || continue
        lo,hi=extrema(i->x[d][points[i]],from:to)
        hi-lo>spread && ((spread,axis,least,most)=(hi-lo,d,lo,hi))
    end
    middle=(low[axis]+high[axis])/2
    value=clamp(middle,least,most)
    first,last=_gmsh_cross_partition!(points,x[axis],from,to,value)
    count=to-from+1
    left=middle<least ? 1 : middle>most ? count-1 :
        first>count÷2 ? first : last<count÷2 ? last : count÷2
    push!(cuts,_GmshCrossCut(axis,value,low[axis],high[axis],0,0))
    node=length(cuts)
    a=_gmsh_cross_tree!(cuts,points,x,from,from+left-1,low,Base.setindex(high,value,axis))
    b=_gmsh_cross_tree!(cuts,points,x,from+left,to,Base.setindex(low,value,axis),high)
    cuts[node]=_GmshCrossCut(axis,value,low[axis],high[axis],a,b)
    return Int32(node)
end

# `annPlaneSplit`: the points below `value`, then those at it, then the others.
# Returns the numbers of points below and of those not above.
function _gmsh_cross_partition!(points,x,from,to,value)
    l=from;r=to
    while true
        while l<=to && x[points[l]]<value; l+=1; end
        while r>=from && x[points[r]]>=value; r-=1; end
        l>r && break
        points[l],points[r]=points[r],points[l]
        l+=1;r-=1
    end
    first=l;r=to
    while true
        while l<=to && x[points[l]]<=value; l+=1; end
        while r>=first && x[points[r]]>value; r-=1; end
        l>r && break
        points[l],points[r]=points[r],points[l]
        l+=1;r-=1
    end
    return first-from,l-from
end

const _GMSH_NO_NODE=(Inf,Int32(0))
# `annkSearch` for the two closest nodes `(squared distance, node)`, the closer one
# first; of equal ones that which it visits first. `box` is the squared distance to
# the box of `node`.
function _gmsh_cross_nearest(field,p,node::Int32,box::Float64,best)
    if node<0
        du=p[1]-field.u[-node];dv=p[2]-field.v[-node]
        d=du*du+dv*dv
        return d<best[1][1] ? ((d,-node),best[1]) : d<best[2][1] ? (best[1],(d,-node)) : best
    end
    cut=field.cuts[node]
    x=p[cut.axis];offset=x-cut.value
    near,far,outside=offset<0 ? (cut.below,cut.above,cut.low-x) :
        (cut.above,cut.below,x-cut.high)
    best=_gmsh_cross_nearest(field,p,near,box,best)
    outside<0 && (outside=0.0)
    box+=offset*offset-outside*outside
    return box<best[2][1] ? _gmsh_cross_nearest(field,p,far,box,best) : best
end

function _gmsh_cross_angle(field::_GmshCrossField,u,v)
    length(field.u)<2 && return 0.0
    du=max(field.low[1]-u,u-field.high[1],0.0);dv=max(field.low[2]-v,v-field.high[2],0.0)
    (_,a),(_,b)=_gmsh_cross_nearest(field,(u,v),field.root,du*du+dv*dv,
        (_GMSH_NO_NODE,_GMSH_NO_NODE))
    return _gmsh_quarter_turn(_gm87_atan2(field.sin4[a]+field.sin4[b],
        field.cos4[a]+field.cos4[b])/4.0)
end

# `crossField2d::normalizeAngle`: the angle modulo a quarter turn.
function _gmsh_quarter_turn(angle)
    while angle<0
        angle+=0.5pi
    end
    while angle>=0.5pi
        angle-=0.5pi
    end
    return angle
end

# Width of the box around `points`, aligned with the direction of this sine and cosine.
@inline function _gmsh_cross_width(points,(s,c))
    x=map(p->p[1]*c+p[2]*s,points);y=map(p->-p[1]*s+p[2]*c,points)
    return max(maximum(x)-minimum(x),maximum(y)-minimum(y))
end

# Radius of a cell in this norm over its size `lc` (`MTri3`, `radiusNorm=-1`).
function _gmsh_cross_radius(trace,T,nodes,lc)
    a,b,c=map(row->_pt(T,row),nodes)
    middle=((a[1]+b[1]+c[1])*_GMSH_ONE_THIRD,(a[2]+b[2]+c[2])*_GMSH_ONE_THIRD)
    angle=_gmsh_cross_angle(trace.cross,middle...)
    return _gmsh_cross_width((a,b,c),_gm87_sincos(angle))/(_gmsh_metric_ratio(trace,middle)*lc)
end

# The metric at one point of the plane, and the length of a parameter step for
# a unit step on the surface.
@inline _gmsh_metric_at(metric::NTuple{3,Float64},p)=metric
@inline _gmsh_metric_at(metric::_GmshFirstFundamental,p)=metric.form(p[1],p[2])
@inline function _gmsh_metric_ratio(trace,p)
    E,F,G=_gmsh_metric_at(trace.metric,p)
    return _gm87_pow(E*G-F*F,-0.25)
end

# `optimalPointFrontalQuad`: the corner of the right isosceles triangle on the
# active edge whose legs follow the cross field.
function _gmsh_frontal_quad_point(T,t,slot,gsizes,extend_boundary)
    trace=gsizes.trace
    a,b,c=map(row->_pt(T,row),_gmsh_surface_triangle_nodes(T,t,trace))
    i,j=_edge(T,t,slot)
    P=_pt(T,i);Q=_pt(T,j);O=_pt(T,_vert(T,t,slot))
    middle=(0.5*(P[1]+Q[1]),0.5*(P[2]+Q[2]))
    angle=_gmsh_cross_angle(trace.cross,middle...)
    s,co=direction=_gm87_sincos(angle)
    # `circumCenterInfinite` returns half the extents of the triangle, in the
    # frame turned the other way; it takes them as a point.
    x=map(p->p[1]*co-p[2]*s,(a,b,c));y=map(p->p[1]*s+p[2]*co,(a,b,c))
    center=(0.5*(maximum(x)-minimum(x)),0.5*(maximum(y)-minimum(y)))
    dx=0.5*(Q[1]-P[1]);dy=0.5*(Q[2]-P[2])
    xp=dx*co+dy*s;yp=-dx*s+dy*co
    exchange=abs(xp)<abs(yp)
    exchange && ((xp,yp)=(yp,xp))
    ratio=_gmsh_metric_ratio(trace,middle)
    p=0.5*_gmsh_cross_width((P,Q),direction)
    q=_gmsh_cross_width((center,middle),direction)
    background=0.5*ratio*(gsizes.vbgm[i]+gsizes.vbgm[j])/sqrt(3.0)
    rho=extend_boundary ?
        min(0.5*ratio*(gsizes.vsize[i]+gsizes.vsize[j])/sqrt(3.0),background) : background
    rho=min(max(rho,p),(p*p+q*q)/(2*q))
    factor=(rho+sqrt(max(rho*rho-p*p,0.0)))/(sqrt(3.0)*p)
    npx=xp*yp>0 ? -abs(xp)*factor : abs(xp)*factor
    npy=abs(xp)*(1.0+factor)-abs(yp)
    exchange && ((npx,npy)=(npy,npx))
    point=(middle[1]+co*npx-s*npy,middle[2]+s*npx+co*npy)
    # towards the third vertex
    (middle[1]-point[1])*(middle[1]-O[1])+(middle[2]-point[2])*(middle[2]-O[2])<0 || return point
    return (middle[1]-co*npx+s*npy,middle[2]-s*npx-co*npy)
end
