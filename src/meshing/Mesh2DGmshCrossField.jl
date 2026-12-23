# The cross field of Mesh.Algorithm 8 (Frontal-Delaunay for Quads): the
# direction the quadrangles follow at a point of the parameter plane. With
# Mesh.CrossFieldClosestPoint, the default, `backgroundMesh::getAngle` averages
# the directions at the two boundary nodes closest to the point
# (`propagateCrossFieldByDistance`). A direction is an angle modulo a quarter
# turn, so it is stored as the cosine and sine of four times the angle.
struct _GmshCrossField
    u::Vector{Float64}
    v::Vector{Float64}
    cos4::Vector{Float64}
    sin4::Vector{Float64}
    # the nodes in the order of a balanced k-d tree: the middle of each range
    # splits it, along the axis stored for it
    tree::Vector{Int32}
    axis::Vector{Int8}
end

# `lines` holds the lines of the boundary Curves with the angle of each against
# ∂u: `((node, uv), (node, uv), angle)`. A node averages its lines in this order
# and lies where the first of them has it.
function _gmsh_cross_field(lines)
    place=Dict{Int,Int}();u=Float64[];v=Float64[];cos4=Float64[];sin4=Float64[]
    for (first,last,angle) in lines
        c=cos(4*angle);s=sin(4*angle)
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
    field=_GmshCrossField(u,v,cos4,sin4,Int32.(eachindex(u)),zeros(Int8,length(u)))
    _gmsh_cross_split!(field,1,length(u))
    return field
end

function _gmsh_cross_split!(field,low,high)
    high<=low && return nothing
    part=view(field.tree,low:high)
    extent(x)=(e=extrema(i->x[i],part);e[2]-e[1])
    axis=extent(field.u)>=extent(field.v) ? 1 : 2
    middle=(low+high)>>1
    x=axis==1 ? field.u : field.v
    partialsort!(part,middle-low+1;by=i->(x[i],i))
    field.axis[middle]=axis
    _gmsh_cross_split!(field,low,middle-1)
    _gmsh_cross_split!(field,middle+1,high)
    return nothing
end

const _GMSH_NO_NODE=(Inf,Int32(0))
# The two closest nodes `(squared distance, node)`, the closer one first.
function _gmsh_cross_nearest(field,p,low,high,best)
    low>high && return best
    middle=(low+high)>>1;node=field.tree[middle]
    du=p[1]-field.u[node];dv=p[2]-field.v[node]
    d=du*du+dv*dv
    best=d<best[1][1] ? ((d,node),best[1]) : d<best[2][1] ? (best[1],(d,node)) : best
    low==high && return best
    offset=field.axis[middle]==1 ? du : dv
    near,far=(low,middle-1),(middle+1,high)
    offset>0 && ((near,far)=(far,near))
    best=_gmsh_cross_nearest(field,p,near...,best)
    offset*offset<=best[2][1] && (best=_gmsh_cross_nearest(field,p,far...,best))
    return best
end

function _gmsh_cross_angle(field::_GmshCrossField,u,v)
    length(field.u)<2 && return 0.0
    (_,a),(_,b)=_gmsh_cross_nearest(field,(u,v),1,length(field.tree),
        (_GMSH_NO_NODE,_GMSH_NO_NODE))
    return _gmsh_quarter_turn(atan(field.sin4[a]+field.sin4[b],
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

# Width of the box around `points`, aligned with the direction `angle`.
@inline function _gmsh_cross_width(points,angle)
    s,c=sincos(angle)
    x=map(p->p[1]*c+p[2]*s,points);y=map(p->-p[1]*s+p[2]*c,points)
    return max(maximum(x)-minimum(x),maximum(y)-minimum(y))
end

# Radius of a cell in this norm over its size `lc` (`MTri3`, `radiusNorm=-1`).
function _gmsh_cross_radius(trace,T,nodes,lc)
    a,b,c=map(row->_pt(T,row),nodes)
    middle=((a[1]+b[1]+c[1])*_GMSH_ONE_THIRD,(a[2]+b[2]+c[2])*_GMSH_ONE_THIRD)
    angle=_gmsh_cross_angle(trace.cross,middle...)
    return _gmsh_cross_width((a,b,c),angle)/(_gmsh_metric_ratio(trace,middle)*lc)
end

# The metric at one point of the plane, and the length of a parameter step for
# a unit step on the surface.
@inline _gmsh_metric_at(metric::NTuple{3,Float64},p)=metric
@inline _gmsh_metric_at(metric::_GmshFirstFundamental,p)=metric.form(p[1],p[2])
@inline function _gmsh_metric_ratio(trace,p)
    E,F,G=_gmsh_metric_at(trace.metric,p)
    return (E*G-F*F)^-0.25
end

@inline _gmsh_edge_metric(trace,a,b)=
    _gmsh_metric_at(trace.metric,(0.5*(a[1]+b[1]),0.5*(a[2]+b[2])))

# `optimalPointFrontalQuad`: the corner of the right isosceles triangle on the
# active edge whose legs follow the cross field.
function _gmsh_frontal_quad_point(T,t,slot,gsizes,extend_boundary)
    trace=gsizes.trace
    a,b,c=map(row->_pt(T,row),_gmsh_surface_triangle_nodes(T,t,trace))
    i,j=_edge(T,t,slot)
    P=_pt(T,i);Q=_pt(T,j);O=_pt(T,_vert(T,t,slot))
    middle=(0.5*(P[1]+Q[1]),0.5*(P[2]+Q[2]))
    angle=_gmsh_cross_angle(trace.cross,middle...)
    s,co=sincos(angle)
    # `circumCenterInfinite` returns half the extents of the triangle, in the
    # frame turned the other way; it takes them as a point.
    x=map(p->p[1]*co-p[2]*s,(a,b,c));y=map(p->p[1]*s+p[2]*co,(a,b,c))
    center=(0.5*(maximum(x)-minimum(x)),0.5*(maximum(y)-minimum(y)))
    dx=0.5*(Q[1]-P[1]);dy=0.5*(Q[2]-P[2])
    xp=dx*co+dy*s;yp=-dx*s+dy*co
    exchange=abs(xp)<abs(yp)
    exchange && ((xp,yp)=(yp,xp))
    ratio=_gmsh_metric_ratio(trace,middle)
    p=0.5*_gmsh_cross_width((P,Q),angle)
    q=_gmsh_cross_width((center,middle),angle)
    background=0.5*ratio*(gsizes.vbgm[i]+gsizes.vbgm[j])/sqrt(3.0)
    rho=extend_boundary ?
        min(0.5*ratio*(gsizes.vsize[i]+gsizes.vsize[j])/sqrt(3.0),background) : background
    rho=min(max(rho,p),(p*p+q*q)/(2*q))
    factor=(rho+sqrt(max(rho*rho-p*p,0.0)))/(sqrt(3.0)*p)
    npx=xp*yp>0 ? -abs(xp)*factor : abs(xp)*factor
    npy=abs(xp)*(1.0+factor)-abs(yp)
    exchange && ((npx,npy)=(npy,npx))
    step=(co*npx-s*npy,s*npx+co*npy)
    # towards the third vertex
    -step[1]*(middle[1]-O[1])-step[2]*(middle[2]-O[2])<0 && (step=.-step)
    return (middle[1]+step[1],middle[2]+step[2])
end
