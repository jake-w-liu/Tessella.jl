# Fillets whose radius changes along a straight edge between two planes. The radius runs
# from one value to the other as OpenCASCADE 7.8.1 lets it: a cubic along the edge. In every
# section across the edge the blend is an arc that touches both planes, so its poles are the
# two feet and the point of the edge, and the blend is a rational spline of degree 2 by 3,
# exact like the curves on the planes where it ends.

# The radii of an edge with two of them, from its first to its last vertex.
_occ_blend_varies(amount)=length(amount)==3

# The law of the radius as the Bezier poles of a cubic along the edge. Its slope at a free end
# is 3/7 of the mean one, or 4/5 where the blend goes on beyond the other end; it is 0 there.
function _occ_blend_law((r1,r2,_),free1::Bool,free2::Bool)
    slope(free,other)=free ? (other ? 3/7 : 4/5) : 0.0
    d=r2-r1
    return (r1,r1+d*slope(free1,free2)/3,r2-d*slope(free2,free1)/3,r2)
end
function _occ_blend_radius(law,x)                   # x runs from 0 to 1 along the edge
    b0,b1,b2,b3=law
    x<0 && return b0+3x*(b1-b0)
    x>1 && return b3+3(x-1)*(b3-b2)
    y=1-x;return y^3*b0+3y^2*x*b1+3y*x^2*b2+x^3*b3
end

# The knots and the poles of the law over [lo,hi], which holds the edge [0,l]: beyond the
# edge the radius goes on in a straight line.
function _occ_blend_law_spline(law,l,lo,hi)
    before,after=lo<0,hi>l
    poles=Float64[];knots=Float64[]
    if before
        append!(poles,_occ_blend_radius(law,x/l) for x in (lo,2lo/3,lo/3));append!(knots,fill(lo,4));append!(knots,(0.0,0.0))
    else
        push!(poles,law[1]);append!(knots,fill(0.0,4))
    end
    append!(poles,(law[2],law[3]))
    if after
        append!(poles,_occ_blend_radius(law,x/l) for x in (l+(hi-l)/3,l+2(hi-l)/3,hi));append!(knots,(l,l));append!(knots,fill(hi,4))
    else
        push!(poles,law[4]);append!(knots,fill(l,4))
    end
    return knots,poles
end

# The sliver of the edge `e` between the parameters lo and hi as a solid, for a blend whose
# radius follows the law. Returns its tag.
function _occ_blend_ramp!(m::GeoModel,e::_OCCBlendEdge,law,lo,hi,caller)
    kernel=m.occ_kernel;l=e.range[2]
    unit=_occ_blend_section(e,(1.0,),caller)       # everything grows with the radius
    knots,radii=_occ_blend_law_spline(law,l,lo,hi)
    minimum(radii)>0 || throw(ArgumentError("$caller: the radius of the blend of Curve[$(e.tag)] falls to nothing beside its end"))
    at(q,r,s)=_occ_blend_place(e,_fillet_add2(e.rim,_fillet_sc2(_fillet_sub2(q,e.rim),r)),s)
    # the abscissas of the poles, which give the length itself
    along=[sum(@view knots[i+1:i+3])/3 for i in eachindex(radii)]
    row(q)=NTuple{3,Float64}[at(q,r,s) for (r,s) in zip(radii,along)]
    rows=(row(unit.feet[1]),row(e.rim),row(unit.feet[2]))
    ends=(lo,hi);r_at=(radii[1],radii[end])
    point!(p)=(t=_model_occ_add_point!(m,p...);kernel.bindings[(0,t)])
    rim=map(s->point!(_occ_blend_place(e,e.rim,s)),ends)
    feet=map(k->map((s,r)->point!(at(unit.feet[k],r,s)),ends,r_at),(1,2))
    function bind!(d,geometry,children)
        tag=_model_occ_next_tag(kernel,d,-1,caller);id=only(_model_occ_reserve_shapes(kernel,1,caller))
        _model_occ_bind_shape!(kernel,d,tag,id,_ModelOCCShape(d,geometry,children));kernel.next_shape=id+UInt64(1)
        return id,tag
    end
    tag_of(id)=_model_occ_shape_tag(kernel,id,caller)
    line(a,b)=_model_occ_add_line!(m,tag_of(a),tag_of(b))
    spine=line(rim...)
    flanks=map((1,2)) do k
        curve=_ModelOCCNURBSCurve(:bspline,NURBS.NURBSCurve(3,knots,rows[2k-1],ones(length(radii))))
        bind!(1,(kind=:copied_curve,geometry=(occ=:copied_curve,curve=curve,t0=lo,t1=hi)),UInt64[feet[k]...])[2]
    end
    legs=map(k->map(i->line(rim[i],feet[k][i]),(1,2)),(1,2))
    turn=let a=_fillet_sub2(unit.feet[1],unit.center),b=_fillet_sub2(unit.feet[2],unit.center)
        acos(clamp(_fillet_dot2(a,b),-1.0,1.0))
    end
    arcs=map((1,2)) do i
        r,s=r_at[i],ends[i];C=at(unit.center,r,s)
        X=_occ_dir(_occ3_sub(at(unit.feet[1],r,s),C));b=_occ3_sub(at(unit.feet[2],r,s),C)
        Y=_occ_dir(_occ3_sub(b,_occ3_scale(X,_dot3(b,X))))
        bind!(1,(kind=:circle,geometry=(occ=:circle,center=C,n=_occ_cross(X,Y),X=X,Y=Y,r=r,t0=0.0,t1=turn)),
            UInt64[feet[1][i],feet[2][i]])[2]
    end
    uses=Tuple{UInt64,Bool}[]
    function flat!(curves,outward)
        face=kernel.bindings[(2,_model_occ_add_plane_surface!(m,[_model_occ_add_wire!(m,curves;check_closed=true)]))]
        push!(uses,(face,_dot3(kernel.shapes[face].geometry.geometry.axis,outward)<0))
    end
    # the sliver lies inside the solid at a convex edge, and outside it at a concave one
    away(k)=(n=e.sides[k].out;d=_occ3_add(_occ3_scale(e.x,n[1]),_occ3_scale(e.y,n[2]));e.convex ? d : _occ3_scale(d,-1.0))
    foreach(k->flat!([spine,legs[k][2],flanks[k],legs[k][1]],away(k)),(1,2))
    flat!([legs[1][1],arcs[1],legs[2][1]],_occ3_scale(e.axis,-1.0))
    flat!([legs[1][2],arcs[2],legs[2][2]],e.axis)
    n=length(radii);weights=[1.0,cos(turn/2),1.0]
    controls=NTuple{3,Float64}[rows[i][j] for i in 1:3, j in 1:n]
    surface=NURBS.NURBSSurface(2,3,Float64[0,0,0,1,1,1],knots,controls,Float64[weights[i] for i in 1:3, _ in 1:n])
    bend=_ModelOCCConicReparam(Float64[0.0,turn],Float64[tan(turn/4)])
    traces=Dict{Int,NamedTuple}(flanks[1]=>(fwd=(lin2d=((0.0,0.0),(0.0,1.0)),),rev=nothing),
        flanks[2]=>(fwd=(lin2d=((1.0,0.0),(0.0,1.0)),),rev=nothing),
        arcs[1]=>(fwd=(tan2d=(bend,0.0,1/turn,lo),),rev=nothing),arcs[2]=>(fwd=(tan2d=(bend,0.0,1/turn,hi),),rev=nothing))
    patch=(patch=_ModelNURBSSurface(:bspline,surface),)
    P,du,dv=_occ_surface_d1(patch,0.5,(lo+hi)/2)
    against=_dot3(_occ_cross(du,dv),_occ3_sub(at(unit.center,_occ_blend_radius(law,(lo+hi)/2l),(lo+hi)/2),P))<0
    corner(i,j)=(Float64(i-1),ends[j])
    corners=Dict{Int,NTuple{2,Float64}}(tag_of(feet[k][i])=>corner(k,i) for k in 1:2 for i in 1:2)
    wire=_model_occ_add_wire!(m,[arcs[1],flanks[2],arcs[2],flanks[1]];check_closed=true)
    face,_=bind!(2,(kind=:tensor_bspline,geometry=(occ=:tensor_bspline,patch=patch.patch,pcurves=traces,vertex_uv=corners,
        reversed=against)),UInt64[kernel.bindings[(-1,wire)]])
    push!(uses,(face,against))
    return _model_occ_add_volume!(m,[_occ_shell_from_uses!(m,uses,caller)];autofix=false)
end
