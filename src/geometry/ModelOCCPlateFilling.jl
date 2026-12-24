# ── `addSurfaceFilling` ───────────────────────────────────────────────────────
#
# OpenCASCADE's `BRepOffsetAPI_MakeFilling`: a surface through a closed wire of
# any number of edges, and through given points. It is a thin-plate spline over
# the mean plane of the wire: among all surfaces through chosen points of the
# wire the one with the least bending energy, taken in the derivatives of order
# `degree`. Where the wire leaves it by more than `tol3d` between the points,
# the next of the `iterations` passes takes more of them. A bicubic B-spline
# stores the result, and its parameters are lengths in the mean plane.

# Heights over a plane: `sum(w*r^(2k-2)*log(r^2)) + polynomial of degree k-1`,
# with the two directions measured in half widths of the box of `nodes`.
struct _ThinPlate
    order::Int
    unit::NTuple{2,Float64}
    nodes::Vector{NTuple{2,Float64}}
    weights::Vector{Float64}
    polynomial::Vector{Float64}
end

@inline _thin_plate_kernel(r2::Float64,order::Int)=r2==0.0 ? 0.0 : r2^(order-1)*log(r2)
_thin_plate_powers(order::Int)=((i,j) for i in 0:order-1 for j in 0:order-1-i)

function _thin_plate(points::Vector{NTuple{2,Float64}},heights::Vector{Float64},order::Int,caller)
    lo=(minimum(first,points),minimum(last,points));hi=(maximum(first,points),maximum(last,points))
    all(hi.>lo) || throw(ArgumentError("$caller: the wire of a filling must enclose an area"))
    unit=2 ./(hi.-lo)
    nodes=[p.*unit for p in points]
    n=length(nodes);powers=collect(_thin_plate_powers(order));q=length(powers)
    n>=q || throw(ArgumentError("$caller: a filling of degree $order needs at least $q points"))
    A=zeros(n+q,n+q)
    for j in 1:n
        x,y=nodes[j]
        for i in 1:j-1
            A[i,j]=A[j,i]=_thin_plate_kernel((nodes[i][1]-x)^2+(nodes[i][2]-y)^2,order)
        end
        for (k,(a,b)) in enumerate(powers)
            A[n+k,j]=A[j,n+k]=x^a*y^b
        end
    end
    factors=LinearAlgebra.lu!(A;check=false)
    LinearAlgebra.issuccess(factors) || throw(ArgumentError("$caller: the wire of a filling meets itself in the mean plane"))
    solution=LinearAlgebra.ldiv!(factors,[heights;zeros(q)])
    return _ThinPlate(order,unit,nodes,solution[1:n],solution[n+1:end])
end

function (plate::_ThinPlate)(u::Float64,v::Float64)
    x=u*plate.unit[1];y=v*plate.unit[2];order=plate.order
    height=0.0
    @inbounds @simd for i in eachindex(plate.nodes)
        a,b=plate.nodes[i]
        height+=plate.weights[i]*_thin_plate_kernel((a-x)^2+(b-y)^2,order)
    end
    for (k,(a,b)) in enumerate(_thin_plate_powers(order))
        height+=plate.polynomial[k]*x^a*y^b
    end
    return height
end

# The mean plane: the vector area of the polygon through 20 points of each edge
# is its normal, or with inner points the axis of least extent of all points.
# Its axes are the principal ones, the longer first.
function _fill_mean_plane(border,inner,caller)
    points=[border;inner];n=length(points)
    center=ntuple(k->sum(p[k] for p in points)/n,3)
    spread(ps)=[sum((p[i]-center[i])*(p[j]-center[j]) for p in ps) for i in 1:3,j in 1:3]
    axis(V,k)=(V[1,k],V[2,k],V[3,k])
    if isempty(inner)
        area=(0.0,0.0,0.0)
        for k in 3:length(border)
            area=area.+_occ_cross(_occ3_sub(border[k-1],border[1]),_occ3_sub(border[k],border[1]))
        end
        size=maximum(_occ_modulus(_occ3_sub(p,border[1])) for p in border)
        _occ_modulus(area)>1e-12*size^2 || throw(ArgumentError(
            "$caller: the wire of a filling encloses no area"))
        normal=_occ_dir(area)
        points=[p.-_dot3(_occ3_sub(p,center),normal).*normal for p in points]
    end
    V=_symmetric_jacobi(spread(points))
    X=_occ_dir(axis(V,1));Y=axis(V,2)
    return (center=center,X=X,Y=_occ_dir(Y.-_dot3(X,Y).*X))
end

# The eigenvectors of a symmetric 3x3 matrix, largest eigenvalue first (of
# equal ones the later), by cyclic Jacobi rotations from the unit matrix,
# which fix their signs.
function _symmetric_jacobi(A::Matrix{Float64})
    V=Float64[i==j for i in 1:3,j in 1:3]
    for _ in 1:50
        off=abs(A[1,2])+abs(A[1,3])+abs(A[2,3])
        off<=eps(Float64)*(abs(A[1,1])+abs(A[2,2])+abs(A[3,3])) && break
        for (p,q) in ((1,2),(1,3),(2,3))
            A[p,q]==0.0 && continue
            theta=(A[q,q]-A[p,p])/(2A[p,q])
            t=copysign(1.0,theta)/(abs(theta)+sqrt(theta^2+1.0))
            c=1/sqrt(t^2+1.0);s=t*c
            R=Float64[i==j for i in 1:3,j in 1:3];R[p,p]=R[q,q]=c;R[p,q]=s;R[q,p]=-s
            A=R'*A*R;V=V*R
        end
    end
    return V[:,reverse!(sortperm([A[k,k] for k in 1:3]))]
end

# One edge of the wire in the direction of travel, over a fraction of its
# parameter range, with its length and the fraction at a share of the length
# that its image in the plane has.
struct _FillEdge{F}
    point::F
    length::Float64
    share::Vector{Float64}
end
function _fill_edge(point)
    chords(n)=(p=point(0.0);total=0.0;for k in 1:n
        q=point(k/n);total+=_b3dist(p,q);p=q
    end;total)
    fine=chords(512)
    return _FillEdge(point,fine+(fine-chords(256))/3,Float64[])
end
function _fill_edge_shares!(edge,uv)
    share=edge.share;push!(share,0.0);p=uv(edge.point(0.0))
    for k in 1:256
        q=uv(edge.point(k/256));push!(share,share[end]+hypot(q[1]-p[1],q[2]-p[2]));p=q
    end
    share[end]>0 && (share./=share[end])
    return edge
end
function _fill_edge_fraction(edge,s)
    s>=1 && return 1.0
    share=edge.share
    share[end]>0 || return s
    k=searchsortedlast(share,s);width=share[k+1]-share[k]
    return (k-1+(width>0 ? (s-share[k])/width : 0.0))/(length(share)-1)
end

# The plate through the edges and the inner points, with the largest distance
# of the wire from it.
function _fill_plate(edges,inner,uv,height,degree,count,iterations,tol3d,caller)
    total=sum(edge.length for edge in edges)
    counts=[max(3,floor(Int,1.2*count*length(edges)*edge.length/total*(1+4eps()))) for edge in edges]
    for pass in 1:iterations
        fractions=[[_fill_edge_fraction(edge,(1-cospi((k-1)/(n-1)))/2) for k in 1:n]
                   for (edge,n) in zip(edges,counts)]
        # the end of an edge is the start of the next
        points=[edge.point(s) for (edge,row) in zip(edges,fractions) for s in @view row[1:end-1]]
        places=[uv(p) for p in points]
        size=maximum(hypot(p...) for p in places)
        for p in inner
            q=uv(p)
            # one that is on the wire already asks for nothing more
            any(x->hypot(x[1]-q[1],x[2]-q[2])<=1e-6*size,places) && continue
            push!(points,p);push!(places,q)
        end
        plate=_thin_plate(places,[height(p) for p in points],degree,caller)
        gap=0.0;refined=copy(counts)
        for (e,(edge,row)) in enumerate(zip(edges,fractions))
            worst=0.0
            for k in 1:min(length(row),30)-1
                p=edge.point((row[k]+row[k+1])/2)
                worst=max(worst,abs(plate(uv(p)...)-height(p)))
            end
            gap=max(gap,worst);excess=worst/tol3d-1
            excess>0 || continue
            factor=pass>1 && excess>2 ? 1.6 : min(3.0,0.6log(excess+7.4))
            grown=floor(Int,counts[e]*factor)
            refined[e]=grown>counts[e] ? grown : 2counts[e]
        end
        (refined==counts || pass==iterations) && return plate,gap
        counts=refined
    end
end

# The bicubic spline through the plate on a uniform grid, refined until it
# leaves the plate by no more than `tolerance` at `probes`.
function _fill_spline_patch(plate,plane,lo,hi,probes,tolerance)
    exact=[plate(p...) for p in probes]
    patch=nothing
    for intervals in (16,32,64,128)
        knots,sites=zip(map(1:2) do k
            grid=range(lo[k],hi[k];length=intervals+1)
            # no knot at the second and the last but one site
            inner=grid[3:end-2]
            Float64[fill(lo[k],4);inner;fill(hi[k],4)],collect(Float64,grid)
        end...)
        heights=[plate(u,v) for u in sites[1],v in sites[2]]
        rows=map(1:2) do k
            n=intervals+1;B=zeros(n,n)
            for (i,x) in enumerate(sites[k])
                s=clamp(searchsortedlast(knots[k],x),4,length(knots[k])-4)
                B[i,:].=_loft_basis_row(knots[k],3,s,x,n)
            end
            LinearAlgebra.lu(B)
        end
        poles=rows[1]\heights
        poles=permutedims(rows[2]\permutedims(poles))
        # the parameters themselves, at the mean of the knots of each pole
        places=[[sum(@view knots[k][i+1:i+3])/3 for i in 1:intervals+1] for k in 1:2]
        normal=_occ_cross(plane.X,plane.Y)
        net=[plane.center.+places[1][i].*plane.X.+places[2][j].*plane.Y.+poles[i,j].*normal
             for i in 1:intervals+1,j in 1:intervals+1]
        patch=NURBS.NURBSSurface(3,3,knots[1],knots[2],net,ones(size(net)))
        geometry=_ModelNURBSSurface(:bspline,patch)
        intervals==128 && return geometry
        surface=(patch=geometry,)
        miss=maximum(zip(probes,exact)) do (p,h)
            q=_occ3_sub(_model_nurbs_surface_point(surface,p...),plane.center)
            abs(_dot3(q,normal)-h)
        end
        miss<=tolerance && return geometry
    end
end

# `OCC_Internals::addSurfaceFilling` — the filling surface's tag binds dim 2;
# sub-entities stay owned by the input wire (no recursive rebind).
_model_occ_surface_filling(m::GeoModel,tag,wire_tag;kwargs...)=
    _model_occ_with_wires(()->_model_occ_surface_filling_build(m,tag,wire_tag;kwargs...),m,(wire_tag,))
function _model_occ_surface_filling_build(m::GeoModel,tag,wire_tag;points=Int[],degree=2,
        points_on_curves=15,iterations=2,tol3d=1e-4,caller="OCC.addSurfaceFilling")
    kernel=m.occ_kernel
    allocated,wid=_model_occ_filling_slots(kernel,tag,wire_tag,caller)
    2<=degree<=9 || throw(ArgumentError("$caller: the degree of a filling must be in 2:9"))
    points_on_curves>=1 && iterations>=1 && tol3d>0 || throw(ArgumentError(
        "$caller: the number of points and passes and the tolerance must be positive"))
    uses=kernel.shapes[wid].geometry.uses
    shape_of=id->kernel.shapes[id]
    tag_of=id->_model_occ_shape_tag(kernel,id,caller)
    inner=NTuple{3,Float64}[map(points) do p
        id=get(kernel.bindings,(0,abs(_model_occ_requested_tag(p,caller))),nothing)
        id===nothing && throw(ArgumentError("$caller: unknown OCC Point[$p]"))
        kernel.shapes[id].geometry.point
    end;]
    geometry=_model_occ_wire_plane_geometry(shape_of,tag_of,[uses],caller)
    if geometry!==nothing && all(p->abs(_dot3(_occ3_sub(p,geometry.center),
            _occ_cross(geometry.X,geometry.Y)))<=_OCC_CONFUSION,inner)
        kind=:plane
    else
        kind=:tensor_bspline
        geometry=_fill_plate_geometry(m,uses,inner,tag_of,degree,points_on_curves,
            iterations,Float64(tol3d),caller)
    end
    id=only(_model_occ_reserve_shapes(kernel,1,caller))
    _model_occ_bind_shape!(kernel,2,allocated,id,
        _ModelOCCShape(2,(kind=kind,geometry=geometry),UInt64[wid]))
    kernel.next_shape=id+UInt64(1)
    return allocated
end

function _fill_plate_geometry(m,uses,inner,tag_of,degree,count,iterations,tol3d,caller)
    kernel=m.occ_kernel
    edges=map(uses) do (id,rev)
        g=kernel.shapes[id].geometry.geometry;etag=tag_of(id)
        _fill_edge(s->_model_occ_edge_point(m,g,etag,s>=1 ? (rev ? g.t0 : g.t1) :
            s<=0 ? (rev ? g.t1 : g.t0) : (rev ? g.t1+s*(g.t0-g.t1) : g.t0+s*(g.t1-g.t0)),caller))
    end
    plane=_fill_mean_plane([edge.point(k/20) for edge in edges for k in 0:19],inner,caller)
    normal=_occ_cross(plane.X,plane.Y)
    uv(p)=(d=_occ3_sub(p,plane.center);(_dot3(d,plane.X),_dot3(d,plane.Y)))
    height(p)=_dot3(_occ3_sub(p,plane.center),normal)
    foreach(edge->_fill_edge_shares!(edge,uv),edges)
    plate,gap=_fill_plate(edges,inner,uv,height,degree,count,iterations,tol3d,caller)
    pcurves=Dict{Int,NamedTuple}();corners=Dict{Int,NTuple{2,Float64}}()
    lo=(Inf,Inf);hi=(-Inf,-Inf)
    for (id,_) in uses
        g=kernel.shapes[id].geometry.geometry
        # a conic oblique to the plane has no conic of the same parameter there
        oblique=g.occ in (:circle,:ellipse) &&
            abs(_dot3(_occ_dir(_occ_cross(g.X,g.Y)),normal))<1-1e-14
        pcurve=oblique ? (brep_plane2d=(g,plane),) : _occ_brep_plane_pcurve(g,plane)
        pcurves[tag_of(id)]=(fwd=pcurve,rev=nothing)
        a,b=_occ_pcurve_fillbndbox(pcurve,g.t0,g.t1)
        lo=min.(lo,Tuple(a));hi=max.(hi,Tuple(b))
        for vertex in kernel.shapes[id].children
            corners[tag_of(vertex)]=uv(kernel.shapes[vertex].geometry.point)
        end
    end
    border=[uv(edge.point(k/64)) for edge in edges for k in 0:63]
    probes=copy(border)
    for i in 1:23,j in 1:23
        p=lo.+(hi.-lo).*(i/24,j/24)
        _fill_inside(border,p) && push!(probes,p)
    end
    patch=_fill_spline_patch(plate,plane,lo,hi,probes,max(tol3d,gap))
    area=sum(border[k][1]*border[mod1(k+1,end)][2]-border[mod1(k+1,end)][1]*border[k][2]
             for k in eachindex(border))
    return (occ=:tensor_bspline,patch=patch,pcurves=pcurves,vertex_uv=corners,
        reversed=area<0,trimmed=true,uvb=(collect(lo),collect(hi)))
end

# Even-odd rule for a closed polygon.
function _fill_inside(polygon,p)
    inside=false;a=polygon[end]
    for b in polygon
        (a[2]>p[2])!=(b[2]>p[2]) &&
            p[1]<a[1]+(p[2]-a[2])*(b[1]-a[1])/(b[2]-a[2]) && (inside=!inside)
        a=b
    end
    return inside
end
