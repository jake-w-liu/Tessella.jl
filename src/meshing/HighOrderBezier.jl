# Float64 Bernstein coefficients of the Jacobian polynomials of the quadratic
# families, included by HighOrder.jl. They decide the exact certificate of an
# element without BigInt arithmetic whenever rounding cannot change a sign,
# and give upstream's `scaledJacRange` for Mesh.HighOrderThresholdMin/Max.
#
# A polynomial is evaluated on the lattice of its degree and converted to the
# Bernstein basis, the one of the exact certificates: det J of degree 3 on
# the tetrahedron, 5 per direction on the hexahedron and 4 (triangle) by 5
# (line) on the prism; |x_r × x_s|² of degree 4 on the triangle and 6 per
# direction on the quadrangle; and n·(x_r × x_s) for the straight element's
# normal n, of degree 2 and 3.

# One conversion factor per tensor direction (a single one on simplices).
struct _P2BezierTable
    derivatives::NTuple{3,Matrix{Float64}}  # ∂N/∂(r,s,t) by lattice point and node
    conversion::Vector{Matrix{Float64}}     # lattice values -> Bernstein coefficients
    gradient::Float64                       # largest Σ_node |∂N_node| of a point
    growth::Float64                         # product of the factors' row-sum norms
end

# Lattice of a `degree` simplex in `dim` reference coordinates and the exact
# inverse of its Bernstein collocation matrix.
function _p2_simplex_bezier(dim::Int,degree::Int)
    exponents=[Tuple(e) for e in Iterators.product(ntuple(_->0:degree,dim)...) if sum(e)<=degree]
    points=[map(i->big(i)//degree,e) for e in exponents]
    value(e,x)=begin
        rest=degree-sum(e)
        multinomial=factorial(big(degree))÷(factorial(big(rest))*prod(k->factorial(big(k)),e))
        multinomial*(1-sum(x))^rest*prod(x.^e)
    end
    return points,Float64.(inv([value(e,x) for x in points,e in exponents]))
end

# `factors`: (directions, degree, box) per tensor factor; a box direction runs
# over [-1,1], a simplex over the unit simplex.
function _p2_bezier_table(kind,factors)
    lattice=NTuple{3,BigFloat}[ntuple(_->big(0.0),3)]
    conversion=Matrix{Float64}[]
    for (directions,degree,box) in factors
        points,matrix=_p2_simplex_bezier(length(directions),degree)
        push!(conversion,matrix)
        lattice=[ntuple(3) do axis
                     at=findfirst(==(axis),directions)
                     at===nothing ? base[axis] :
                         BigFloat(box ? 2point[at]-1 : point[at])
                 end for point in points for base in lattice]
    end
    gradients=[_p2opt_grads(kind,point...) for point in lattice]
    derivatives=ntuple(3) do axis
        Float64[axis<=length(g[node]) ? g[node][axis] : 0.0
                for g in gradients,node in eachindex(first(gradients))]
    end
    return _P2BezierTable(derivatives,conversion,
        maximum(d->maximum(point->sum(abs,point),eachrow(d)),derivatives),
        prod(matrix->maximum(row->sum(abs,row),eachrow(matrix)),conversion))
end

const _P2_BEZIER_TET=_p2_bezier_table(Val(11),(((1,2,3),3,false),))
const _P2_BEZIER_HEX=_p2_bezier_table(Val(12),(((1,),5,true),((2,),5,true),((3,),5,true)))
const _P2_BEZIER_PRISM=_p2_bezier_table(Val(13),(((1,2),4,false),((3,),5,true)))
const _P2_BEZIER_TRI_GRAM=_p2_bezier_table(Val(9),(((1,2),4,false),))
const _P2_BEZIER_QUAD_GRAM=_p2_bezier_table(Val(10),(((1,),6,true),((2,),6,true)))
const _P2_BEZIER_TRI_SIGNED=_p2_bezier_table(Val(9),(((1,2),2,false),))
const _P2_BEZIER_QUAD_SIGNED=_p2_bezier_table(Val(10),(((1,),3,true),((2,),3,true)))

_p2_certificate_table(::Val{9})=_P2_BEZIER_TRI_GRAM
_p2_certificate_table(::Val{10})=_P2_BEZIER_QUAD_GRAM
_p2_certificate_table(::Val{11})=_P2_BEZIER_TET
_p2_certificate_table(::Val{12})=_P2_BEZIER_HEX
_p2_certificate_table(::Val{13})=_P2_BEZIER_PRISM
_p2_range_table(::Val{9})=_P2_BEZIER_TRI_SIGNED
_p2_range_table(::Val{10})=_P2_BEZIER_QUAD_SIGNED
_p2_range_table(kind)=_p2_certificate_table(kind)

# The sums, values and coefficients of one element. A task keeps them for the next one.
struct _P2BezierScratch
    sums::Matrix{Float64}
    values::Vector{Float64}
    converted::Vector{Float64}
end
const _P2_BEZIER_POINTS=maximum(table->size(table.derivatives[1],1),(_P2_BEZIER_TET,_P2_BEZIER_HEX,
    _P2_BEZIER_PRISM,_P2_BEZIER_TRI_GRAM,_P2_BEZIER_QUAD_GRAM,_P2_BEZIER_TRI_SIGNED,_P2_BEZIER_QUAD_SIGNED))
_p2_bezier_scratch()=get!(task_local_storage(),:tessella_p2_bezier) do
    _P2BezierScratch(zeros(_P2_BEZIER_POINTS,9),zeros(_P2_BEZIER_POINTS),zeros(_P2_BEZIER_POINTS))
end::_P2BezierScratch

# Smallest and largest coefficient of `value(x_r,x_s,x_t)` over the element,
# and the largest node offset. The loops run over the lattice points inside those over
# the nodes, so that they vectorize; each sum keeps the order of the nodes.
function _p2_bezier_coefficients(value::F,table::_P2BezierTable,coords,conn,t) where {F}
    scratch=_p2_bezier_scratch()
    sums=scratch.sums
    extent=_p2_bezier_sums!(sums,table,coords,conn,t)
    points=size(table.derivatives[1],1)
    coefficients=scratch.values
    @inbounds begin
        @simd ivdep for point in 1:points
            coefficients[point]=value((sums[point,1],sums[point,2],sums[point,3]),
                (sums[point,4],sums[point,5],sums[point,6]),(sums[point,7],sums[point,8],sums[point,9]))
        end
        coefficients=_p2_bezier_convert!(table,coefficients,scratch.converted)
        low=high=coefficients[1]
        for point in 2:points
            low=min(low,coefficients[point]);high=max(high,coefficients[point])
        end
    end
    return low,high,extent
end

function _p2_bezier_sums!(sums,table,coords,conn,t)
    dr,ds,dt=table.derivatives
    points,nodes=size(dr)
    extent=0.0
    @inbounds begin
        first_node=conn[1,t]
        x0=coords[1,first_node];y0=coords[2,first_node];z0=coords[3,first_node]
        for k in 1:9;@simd for point in 1:points;sums[point,k]=0.0;end;end
        for node in 1:nodes
            v=conn[node,t]
            x=coords[1,v]-x0;y=coords[2,v]-y0;z=coords[3,v]-z0
            extent=max(extent,abs(x),abs(y),abs(z))
            for (k,derivative) in ((0,dr),(3,ds),(6,dt))
                @simd ivdep for point in 1:points
                    g=derivative[point,node]
                    sums[point,k+1]+=g*x;sums[point,k+2]+=g*y;sums[point,k+3]+=g*z
                end
            end
        end
    end
    return extent
end

function _p2_bezier_convert!(table,coefficients,converted)
    points=size(table.derivatives[1],1)
    @inbounds begin
        inner=1
        for matrix in table.conversion
            n=size(matrix,1)
            for outer in 0:points÷(n*inner)-1,low in 1:inner
                base=low+inner*n*outer
                for row in 1:n;converted[base+inner*(row-1)]=0.0;end
                for column in 1:n
                    c=coefficients[base+inner*(column-1)]
                    @simd ivdep for row in 1:n
                        converted[base+inner*(row-1)]+=matrix[row,column]*c
                    end
                end
            end
            coefficients,converted=converted,coefficients;inner*=n
        end
    end
    return coefficients
end

@inline _p2_cross(a,b)=(a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],a[1]*b[2]-a[2]*b[1])
@inline _p2_dot(a,b)=a[1]*b[1]+a[2]*b[2]+a[3]*b[3]

# Whether every exact coefficient is positive, or `nothing` when rounding
# leaves it open. With B = gradient*extent bounding every entry of the
# Jacobian matrix and n ≤ 27 nodes, an entry is off by at most (n+3)uB, a
# determinant (6 products of 3 entries) by 570uB³, a Gram determinant by
# 2300uB⁴, and the at most 216 terms of a coefficient add 217·6u (50·18u)
# more, all times `growth`: 8192u is over twice either total.
function _p2_bezier_positive(kind,coords,conn,t)
    table=_p2_certificate_table(kind)
    volume=!(kind isa Union{Val{9},Val{10}})
    low,_,extent=volume ?
        _p2_bezier_coefficients((r,s,w)->_p2_dot(r,_p2_cross(s,w)),table,coords,conn,t) :
        _p2_bezier_coefficients((r,s,_)->_p2_dot(r,r)*_p2_dot(s,s)-_p2_dot(r,s)^2,
                                table,coords,conn,t)
    # Products of four entries stay clear of overflow and underflow.
    1e-70<extent<1e70 || return nothing
    bound=table.gradient*extent
    error=8192*(eps(Float64)/2)*table.growth*bound^(volume ? 3 : 4)
    return low>error ? true : low< -error ? false : nothing
end

# Upstream's `scaledJacRange`: the coefficient range of the Jacobian over the
# straight element's |Jacobian| at its barycentre (surfaces: along its
# normal). An element without a straight Jacobian is unboundedly bad.
function _p2_scaled_range(fam,coords,conn,t)
    primary=_p2_straight_columns(fam,coords,conn,t)
    length_scale=maximum(c->maximum(abs,c),primary)
    if !(1e-70 < length_scale < 1e70)
        return _p2_rescaled_range(fam,coords,conn,t)
    end
    return _p2_range_from_columns(fam,coords,conn,t,primary)
end

# A change of length units cancels between numerator and denominator.
# Outside the ordinary range, normalize before forming any area or volume.
# Use one exponent for the whole element so anisotropy is preserved.
function _p2_rescaled_range(fam,coords,conn,t)
    nodes=size(conn,1)
    local_coords=Matrix{Float64}(undef,3,nodes)
    for k in 1:nodes, d in 1:3
        local_coords[d,k]=coords[d,conn[k,t]]-coords[d,conn[1,t]]
    end
    extent=maximum(abs,local_coords)
    if !isfinite(extent)
        # Subtracting two finite coordinates of opposite sign can overflow.
        for k in 1:nodes, d in 1:3
            local_coords[d,k]=0.5*coords[d,conn[k,t]]-0.5*coords[d,conn[1,t]]
        end
        extent=maximum(abs,local_coords)
    end
    (isfinite(extent) && extent>0) || return (-Inf,Inf)
    shift=-exponent(extent)
    for i in eachindex(local_coords)
        local_coords[i]=ldexp(local_coords[i],shift)
    end
    indices=reshape(1:nodes,nodes,1)
    primary=_p2_straight_columns(fam,local_coords,indices,1)
    return _p2_range_from_columns(fam,local_coords,indices,1,primary)
end

function _p2_range_from_columns(fam,coords,conn,t,primary)
    area=_p2_cross(primary[1],primary[2])
    if !fam.volume
        scale=hypot(area...)
        (isfinite(scale) && scale>0) || return (-Inf,Inf)
        normal=area./scale
        low,high,_=_p2_bezier_coefficients((r,s,_)->_p2_dot(normal,_p2_cross(r,s)),
            _p2_range_table(fam.kind),coords,conn,t)
        return (low/scale,high/scale)
    end
    scale=abs(_p2_dot(area,primary[3]))
    (isfinite(scale) && scale>0) || return (-Inf,Inf)
    if fam.kind isa Val{14}
        # The pyramid's Jacobian is no polynomial: its values at the
        # interpolation points stand for the range.
        low=Inf;high=-Inf
        for point in fam.samples
            value=_p2_dot(_p2_columns(fam,coords,conn,t,point)...)
            low=min(low,value);high=max(high,value)
        end
        return (low/scale,high/scale)
    end
    low,high,_=_p2_bezier_coefficients((r,s,w)->_p2_dot(r,_p2_cross(s,w)),
        _p2_range_table(fam.kind),coords,conn,t)
    return (low/scale,high/scale)
end

function _p2_columns(fam,coords,conn,t,point)
    columns=_p2_local_columns(_p2opt_grads(fam.kind,point...),coords,conn,t)
    return columns[1],_p2_cross(columns[2],columns[3])
end

# x_r, x_s, x_t of the straight (primary) element at its barycentre.
function _p2_straight_columns(fam,coords,conn,t)
    gradients=_P2_STRAIGHT_GRADIENTS[fam.primary==4 && !fam.volume ? 1 : fam.primary+1]
    return _p2_local_columns(gradients,coords,conn,t)
end

# The shape gradients sum to zero. Subtract the same origin as the
# Bernstein numerator before summing, even for an exactly straight cell.
function _p2_local_columns(gradients,coords,conn,t)
    first_node=conn[1,t]
    x0=coords[1,first_node];y0=coords[2,first_node];z0=coords[3,first_node]
    return ntuple(3) do axis
        x=y=z=0.0
        for (node,g) in enumerate(gradients)
            v=conn[node,t]
            x+=g[axis]*(coords[1,v]-x0)
            y+=g[axis]*(coords[2,v]-y0)
            z+=g[axis]*(coords[3,v]-z0)
        end
        (x,y,z)
    end
end
# One list for each number of corners plus one, that of the quadrangle first.
const _P2_STRAIGHT_GRADIENTS=[get(()->NTuple{3,Float64}[],Dict{Int,Vector{NTuple{3,Float64}}}(
    0=>[(-.25,-.25,0.),(.25,-.25,0.),(.25,.25,0.),(-.25,.25,0.)],
    3=>[(-1.,-1.,0.),(1.,0.,0.),(0.,1.,0.)],
    4=>[(-1.,-1.,-1.),(1.,0.,0.),(0.,1.,0.),(0.,0.,1.)],
    5=>[(-.25,-.25,-.25),(.25,-.25,-.25),(.25,.25,-.25),(-.25,.25,-.25),(0.,0.,1.)],
    6=>[(-.5,-.5,-1/6),(.5,0.,-1/6),(0.,.5,-1/6),(-.5,-.5,1/6),(.5,0.,1/6),(0.,.5,1/6)],
    8=>[(a/8,b/8,c/8) for (a,b,c) in ((-1,-1,-1),(1,-1,-1),(1,1,-1),(-1,1,-1),
                                       (-1,-1,1),(1,-1,1),(1,1,1),(-1,1,1))]),primary)
    for primary in 0:8]

# Moving one non-corner node by d changes J by d * grad(N)'. Its
# determinant is therefore affine in d. Convert the constant and the three
# cofactor terms once per incident Hex27, then reuse them for all forward
# differences at this node. The trial move, its strict improvement and the
# positivity gate are still evaluated directly at the proposed coordinates.
struct _P2HexProbe
    terms::Vector{Float64}
    node::Int
    origin::NTuple{3,Float64}
    upper::Float64
end

function (probe::_P2HexProbe)(coords,fams,conns,inc)
    v=probe.node
    x=coords[1,v]-probe.origin[1]
    y=coords[2,v]-probe.origin[2]
    z=coords[3,v]-probe.origin[3]
    c=probe.terms
    n=length(c)÷4
    low=Inf;high=-Inf
    @inbounds for i in 1:n
        value=c[i]+x*c[n+i]+y*c[2n+i]+z*c[3n+i]
        low=min(low,value);high=max(high,value)
    end
    return high>probe.upper ? min(low,probe.upper/high) : low
end

function _p2_hex_probe!(terms,coords,conns,inc,v,upper,fallback)
    # Cap this reusable buffer at 216 KiB for unusually large edge fans.
    length(inc)<=32 || return fallback
    table=_P2_BEZIER_HEX
    dr,ds,dt=table.derivatives
    points=size(dr,1)
    n=points*length(inc)
    resize!(terms,4n)
    scratch=_p2_bezier_scratch()
    sums=scratch.sums
    gradients=_P2_STRAIGHT_GRADIENTS[8+1]  # eight primary corners
    for (i,(b,t)) in enumerate(inc)
        conn=conns[b]
        slot=findfirst(==(v),view(conn,:,t))
        (slot!==nothing && slot>8) || return fallback
        r,s,w=_p2_local_columns(gradients,coords,conn,t)
        scale=abs(_p2_dot(_p2_cross(r,s),w))
        extent=_p2_bezier_sums!(sums,table,coords,conn,t)
        (1e-70<extent<1e70 && scale>1e-8*extent^3) || return fallback
        offset=(i-1)*points
        @inbounds for p in 1:points
            a=(sums[p,1],sums[p,2],sums[p,3])
            d=(sums[p,4],sums[p,5],sums[p,6])
            e=(sums[p,7],sums[p,8],sums[p,9])
            u1=_p2_cross(d,e);u2=_p2_cross(e,a);u3=_p2_cross(a,d)
            terms[offset+p]=_p2_dot(a,u1)
            for axis in 1:3
                terms[axis*n+offset+p]=dr[p,slot]*u1[axis]+ds[p,slot]*u2[axis]+dt[p,slot]*u3[axis]
            end
        end
        for axis in 0:3
            first=axis*n+offset+1
            copyto!(scratch.values,1,terms,first,points)
            coeffs=_p2_bezier_convert!(table,scratch.values,scratch.converted)
            @inbounds for p in 1:points
                terms[first+p-1]=coeffs[p]/scale
            end
        end
    end
    return _P2HexProbe(terms,v,(coords[1,v],coords[2,v],coords[3,v]),upper)
end
