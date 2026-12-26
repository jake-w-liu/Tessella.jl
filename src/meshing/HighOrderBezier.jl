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
    dr,ds,dt=table.derivatives
    points,nodes=size(dr)
    scratch=_p2_bezier_scratch()
    sums=scratch.sums;coefficients=scratch.values;converted=scratch.converted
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
        @simd ivdep for point in 1:points
            coefficients[point]=value((sums[point,1],sums[point,2],sums[point,3]),
                (sums[point,4],sums[point,5],sums[point,6]),(sums[point,7],sums[point,8],sums[point,9]))
        end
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
        low=high=coefficients[1]
        for point in 2:points
            low=min(low,coefficients[point]);high=max(high,coefficients[point])
        end
    end
    return low,high,extent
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
    normal=_p2_cross(primary[1],primary[2])
    if !fam.volume
        scale=hypot(normal...)
        (isfinite(scale) && scale>0) || return (-Inf,Inf)
        normal=normal./scale
        low,high,_=_p2_bezier_coefficients((r,s,_)->_p2_dot(normal,_p2_cross(r,s)),
            _p2_range_table(fam.kind),coords,conn,t)
        return (low/scale,high/scale)
    end
    scale=abs(_p2_dot(normal,primary[3]))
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
    columns=ntuple(3) do axis
        x=y=z=0.0
        for (node,g) in enumerate(_p2opt_grads(fam.kind,point...))
            v=conn[node,t];x+=g[axis]*coords[1,v];y+=g[axis]*coords[2,v];z+=g[axis]*coords[3,v]
        end
        (x,y,z)
    end
    return columns[1],_p2_cross(columns[2],columns[3])
end

# x_r, x_s, x_t of the straight (primary) element at its barycentre.
function _p2_straight_columns(fam,coords,conn,t)
    gradients=_P2_STRAIGHT_GRADIENTS[fam.primary==4 && !fam.volume ? 1 : fam.primary+1]
    return ntuple(3) do axis
        x=y=z=0.0
        for (node,g) in enumerate(gradients)
            v=conn[node,t];x+=g[axis]*coords[1,v];y+=g[axis]*coords[2,v];z+=g[axis]*coords[3,v]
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
