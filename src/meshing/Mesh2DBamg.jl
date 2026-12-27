# Mesh.Algorithm=7: BAMG, F. Hecht's anisotropic remesher, as Gmsh 4.15.2 runs it
# (meshGFaceBamg.cpp, contrib/bamg). A face is remeshed in its parameter plane
# under a metric given at the vertices of the previous mesh, the background:
# the boundary is triangulated, background vertices and points along edges longer
# than 1.5 are inserted unless a vertex lies closer than 0.707, edges are swapped
# by the Delaunay criterion of the metric, and interior vertices are smoothed.
#
# BAMG rounds the vertices to an integer grid of 2^30 cells and compares integer
# areas. Here they keep their Float64 coordinates and every orientation is an
# exact predicate, so two vertices closer than a grid cell stay apart.

# ── metrics of the plane: [a b; b c] ─────────────────────────────────────────
struct _BamgMetric
    a::Float64
    b::Float64
    c::Float64
end
@inline _bamg_dot(m::_BamgMetric,x,y,X,Y)=m.a*x*X+m.b*(x*Y+y*X)+m.c*y*Y
@inline _bamg_length(m::_BamgMetric,x,y)=sqrt(max(_bamg_dot(m,x,y,x,y),0.0))
@inline _bamg_scale(m::_BamgMetric,s)=_BamgMetric(m.a*s,m.b*s,m.c*s)
@inline _bamg_isotropic(h)=(l=1/(h*h);_BamgMetric(l,0.0,l))
# The metric with eigenvalue `first` along the unit vector (x,y), `second` across.
@inline _bamg_compose(x,y,first,second)=_BamgMetric(x*x*first+y*y*second,
    x*y*(first-second),x*x*second+y*y*first)

# Eigenvalues, largest first, and the unit eigenvector of the largest.
@inline function _bamg_axes(m::_BamgMetric)
    mean=(m.a+m.c)/2;half=(m.a-m.c)/2;radius=hypot(half,m.b)
    largest=mean+radius
    smallest=largest>0 ? max((m.a*m.c-m.b*m.b)/largest,0.0) : 0.0
    radius<=1e-3*mean && return largest,smallest,1.0,0.0
    x,y=half>=0 ? (radius+half,m.b) : (m.b,radius-half)
    norm=hypot(x,y)
    return largest,smallest,x/norm,y/norm
end

# Interpolation: sizes are averaged along the axes of the averaged metric.
@inline function _bamg_blend(weights::NTuple{N,Float64},metrics::NTuple{N,_BamgMetric}) where {N}
    a=0.0;b=0.0;c=0.0
    for i in 1:N
        a+=weights[i]*metrics[i].a;b+=weights[i]*metrics[i].b;c+=weights[i]*metrics[i].c
    end
    _,_,x,y=_bamg_axes(_BamgMetric(a,b,c))
    along=0.0;across=0.0
    for i in 1:N
        weights[i]==0 && continue
        along+=weights[i]/_bamg_length(metrics[i],x,y)
        across+=weights[i]/_bamg_length(metrics[i],-y,x)
    end
    return _bamg_compose(x,y,1/(along*along),1/(across*across))
end

# The metric that asks for the smaller size of `m` and `n` in every direction, and
# whether it differs from the positive definite `m`.
function _bamg_intersection(m::_BamgMetric,n::_BamgMetric)
    l11=sqrt(m.a);l21=m.b/l11;l22=sqrt((m.a*m.c-m.b*m.b)/m.a)
    a=n.a/(l11*l11)
    b=(n.b-n.a*l21/l11)/(l11*l22)
    c=(n.c-2*n.b*l21/l11+n.a*(l21/l11)^2)/(l22*l22)
    largest,smallest,x,y=_bamg_axes(_BamgMetric(a,b,c))
    largest>1+1e-12 || return m,false
    k=_bamg_compose(x,y,largest,max(smallest,1.0))
    return _BamgMetric(l11*l11*k.a,l11*(l21*k.a+l22*k.b),
        l21*l21*k.a+2*l21*l22*k.b+l22*l22*k.c),true
end

# Length of (dx,dy) under a metric that varies from `first` to `last`, whose own
# lengths of the vector are `l1` and `l2` (LengthInterpole). `table` receives the
# position in [0,1] and the length so far at the end of every piece.
function _bamg_measure!(table,first,l1,last,l2,dx,dy,from,to,sum,depth=0)
    piece=(l1+l2)*(to-from)/2
    if piece>0.1 && depth<30
        middle=_bamg_blend((0.5,0.5),(first,last));l=_bamg_length(middle,dx,dy)
        if abs(l1+l2-2l)>0.001*l1
            at=(from+to)/2
            sum=_bamg_measure!(table,first,l1,middle,l,dx,dy,from,at,sum,depth+1)
            return _bamg_measure!(table,middle,l,last,l2,dx,dy,at,to,sum,depth+1)
        end
    end
    table===nothing || push!(table,(to,sum+piece))
    return sum+piece
end
_bamg_measure!(table,first,last,dx,dy)=_bamg_measure!(table,first,
    _bamg_length(first,dx,dy),last,_bamg_length(last,dx,dy),dx,dy,0.0,1.0,0.0)

# The position at which the length in `table` reaches `value`.
function _bamg_position(table,value)
    i=searchsortedfirst(table,value;by=last,lt=(a,b)->last(a)<b)
    i>length(table) && return 1.0
    from,low=i==1 ? (0.0,0.0) : table[i-1]
    to,high=table[i]
    return high>low ? from+(to-from)*(value-low)/(high-low) : to
end

# ── the triangulation ────────────────────────────────────────────────────────
# The convex hull of the vertices, closed by triangles with the vertex 0 at
# infinity. Triangles wind counterclockwise; `next[t][i]` is the neighbour across
# the edge opposite vertex i of t. Edges with a set bit in `fixed` are lines of
# the boundary or of embedded curves; `inside` marks the triangles of the face.
struct _BamgMesh
    x::Vector{Float64}
    y::Vector{Float64}
    metric::Vector{_BamgMetric}
    of::Vector{Int32}               # a triangle of each vertex
    cells::Vector{NTuple{3,Int32}}
    next::Vector{NTuple{3,Int32}}
    fixed::Vector{UInt8}
    inside::Vector{Bool}
end
Base.copy(m::_BamgMesh)=_BamgMesh(copy(m.x),copy(m.y),copy(m.metric),copy(m.of),
    copy(m.cells),copy(m.next),copy(m.fixed),copy(m.inside))

@inline _bamg_point(m::_BamgMesh,v)=@inbounds (m.x[v],m.y[v])
@inline _bamg_side(m::_BamgMesh,a,b,c)=
    orient2(_bamg_point(m,a),_bamg_point(m,b),_bamg_point(m,c))
@inline _bamg_slot(cell,v)=cell[1]==v ? 1 : cell[2]==v ? 2 : 3
@inline _bamg_slot(cell,p,q)=cell[1]!=p && cell[1]!=q ? 1 : cell[2]!=p && cell[2]!=q ? 2 : 3
@inline _bamg_fixed(m::_BamgMesh,t,i)=(@inbounds m.fixed[t]>>(i-1))&0x01!=0
@inline _bamg_turn(i,k)=mod1(i+k,3)
@inline _bamg_area2(ax,ay,bx,by,cx,cy)=(bx-ax)*(cy-ay)-(by-ay)*(cx-ax)

function _bamg_mesh(x,y,boundary,internal)
    T=constrained_delaunay(x,y,boundary;internal_segments=internal)
    T.nreal==length(x) && T.x==x && T.y==y || throw(ArgumentError(
        "the boundary of the face crosses or touches itself in the parameter plane"))
    interior=_classify_interior(T)
    rows=zeros(Int32,length(T.alive));n=0
    for t in eachindex(rows)
        T.alive[t] && (rows[t]=(n+=1))
    end
    mesh=_BamgMesh(T.x,T.y,fill(_BamgMetric(1.0,0.0,1.0),length(x)),zeros(Int32,length(x)),
        Vector{NTuple{3,Int32}}(undef,n),Vector{NTuple{3,Int32}}(undef,n),zeros(UInt8,n),
        Vector{Bool}(undef,n))
    for t in eachindex(rows)
        row=rows[t];row==0 && continue
        cell=ntuple(k->_vert(T,t,k),3)
        mesh.cells[row]=cell
        mesh.next[row]=ntuple(k->rows[_nbr(T,t,k)],3)
        mesh.inside[row]=interior[t]
        for k in 1:3
            cell[k]==0 || (mesh.of[cell[k]]=row)
            _constrained_edge(T,_skey(_edge(T,t,k)...)) && (mesh.fixed[row]|=0x01<<(k-1))
        end
    end
    return mesh
end

# Store the triangle `t`: its vertices, neighbours and fixed edges.
@inline function _bamg_store!(m::_BamgMesh,t,cell,next,fixed)
    @inbounds begin
        m.cells[t]=cell;m.next[t]=next
        m.fixed[t]=UInt8(fixed[1])|UInt8(fixed[2])<<1|UInt8(fixed[3])<<2
        for v in cell
            v==0 || (m.of[v]=t)
        end
    end
end
# Make `t` the neighbour of `s` across the edge between p and q.
@inline function _bamg_link!(m::_BamgMesh,s,p,q,t)
    @inbounds m.next[s]=Base.setindex(m.next[s],Int32(t),_bamg_slot(m.cells[s],p,q))
end

# The Delaunay criterion for the edge pq between the triangles apq and dqp: swap
# it if, on average over the metrics of a and d, d lies in the circle of apq. An
# almost flat apq has no such circle; then the angles at a and p decide.
function _bamg_improves(m::_BamgMesh,a,p,q,d)
    @inbounds begin
        ox=m.x[p];oy=m.y[p]
        bx=m.x[q]-ox;by=m.y[q]-oy;ax=m.x[a]-ox;ay=m.y[a]-oy;dx=m.x[d]-ox;dy=m.y[d]-oy
        sum=0.0
        for g in (m.metric[a],m.metric[d])
            ux=-(g.b*bx+g.c*by);uy=g.a*bx+g.b*by
            vx=-(g.b*ax+g.c*ay);vy=g.a*ax+g.b*ay
            det=2*(ux*vy-uy*vx)
            if !(abs(det)>1e-3*(abs(ux*vy)+abs(uy*vx)))
                cosine_a=(bx-ax)*(dx-ax)+(by-ay)*(dy-ay)
                cosine_p=bx*dx+by*dy
                return cosine_a*(dx*by-dy*bx)<
                    cosine_p*((dx-ax)*(by-ay)-(dy-ay)*(bx-ax))
            end
            s=((ax-bx)*vy-(ay-by)*vx)/det
            cx=bx/2+ux*s;cy=by/2+uy*s
            sum+=_bamg_length(g,cx-dx,cy-dy)/_bamg_length(g,cx-ax,cy-ay)
        end
        return sum<2
    end
end

# Swap the edge opposite vertex i of t if that is allowed and an improvement.
function _bamg_swap!(m::_BamgMesh,t,i)
    @inbounds begin
        m.inside[t] && !_bamg_fixed(m,t,i) || return false
        cell=m.cells[t];a=cell[i];p=cell[_bamg_turn(i,1)];q=cell[_bamg_turn(i,2)]
        s=m.next[t][i];other=m.cells[s];j=_bamg_slot(other,p,q);d=other[j]
        _bamg_side(m,a,p,d)>0 && _bamg_side(m,a,d,q)>0 || return false
        _bamg_improves(m,a,p,q,d) || return false
        j1=_bamg_turn(j,1);j2=_bamg_turn(j,2);i1=_bamg_turn(i,1);i2=_bamg_turn(i,2)
        pd=m.next[s][j1];dq=m.next[s][j2];qa=m.next[t][i1];ap=m.next[t][i2]
        fixed=(_bamg_fixed(m,s,j1),_bamg_fixed(m,s,j2),_bamg_fixed(m,t,i1),_bamg_fixed(m,t,i2))
        _bamg_store!(m,t,(a,p,d),(pd,s,ap),(fixed[1],false,fixed[4]))
        _bamg_store!(m,s,(a,d,q),(dq,qa,Int32(t)),(fixed[2],fixed[3],false))
        _bamg_link!(m,pd,p,d,t);_bamg_link!(m,qa,q,a,s)
        return true
    end
end

# Swap the edges opposite v while that improves them. Every swap adds an edge at
# v and none is taken from it, so this ends.
function _bamg_improve!(m::_BamgMesh,v)
    first=t=@inbounds m.of[v]
    while true
        i=@inbounds _bamg_slot(m.cells[t],v)
        _bamg_swap!(m,t,i) && continue
        t=@inbounds m.next[t][_bamg_turn(i,1)]
        t==first && return nothing
    end
end

# ── walks along a straight line ──────────────────────────────────────────────
# A vertex on the line counts as left of it, so the line leaves each triangle
# through one edge, from a vertex r on its right to a vertex l on its left, and
# the walk moves strictly forward.
@inline _bamg_right(m::_BamgMesh,a,b,v)=orient2(a,b,_bamg_point(m,v))<0

# The triangle at vertex v that the line from v to b enters, with r and l.
function _bamg_enter(m::_BamgMesh,v,b)
    a=_bamg_point(m,v);first=t=@inbounds m.of[v]
    while true
        cell=@inbounds m.cells[t];i=_bamg_slot(cell,v)
        r=cell[_bamg_turn(i,1)];l=cell[_bamg_turn(i,2)]
        r!=0 && l!=0 && _bamg_right(m,a,b,r) && !_bamg_right(m,a,b,l) && return t,r,l
        t=@inbounds m.next[t][_bamg_turn(i,1)]
        t==first && return Int32(0),r,l
    end
end

# The next triangle across the edge from r to l; 0 outside the convex hull.
@inline function _bamg_cross(m::_BamgMesh,t,r,l,a,b)
    @inbounds begin
        s=m.next[t][_bamg_slot(m.cells[t],r,l)]
        cell=m.cells[s];w=cell[_bamg_slot(cell,r,l)]
        w==0 && return Int32(0),r,l
        return _bamg_right(m,a,b,w) ? (s,w,l) : (s,r,w)
    end
end

# The triangle that contains the point b, by a walk from the vertex v.
function _bamg_locate(m::_BamgMesh,v,b)
    a=_bamg_point(m,v)
    a==b && return @inbounds m.of[v]
    t,r,l=_bamg_enter(m,v,b)
    while t!=0 && orient2(_bamg_point(m,r),_bamg_point(m,l),b)<0
        t,r,l=_bamg_cross(m,t,r,l,a,b)
    end
    return t
end

# The metric of the triangle t at its point p.
function _bamg_metric_at(m::_BamgMesh,t,p)
    a,b,c=@inbounds m.cells[t]
    A=_bamg_point(m,a);B=_bamg_point(m,b);C=_bamg_point(m,c)
    u=max(_bamg_area2(B...,C...,p...),0.0);v=max(_bamg_area2(C...,A...,p...),0.0)
    w=max(_bamg_area2(A...,B...,p...),0.0);sum=u+v+w
    sum>0 || return @inbounds m.metric[a]
    return @inbounds _bamg_blend((u/sum,v/sum,w/sum),(m.metric[a],m.metric[b],m.metric[c]))
end

# A point of the new mesh in the background: a triangle, or a vertex (negative).
@inline _bamg_place(m::_BamgMesh,v,p)=_bamg_place(m,_bamg_locate(m,v,p),p,nothing)
function _bamg_place(m::_BamgMesh,t,p,::Nothing)
    t==0 && return Int32(0)
    for v in @inbounds m.cells[t]
        v!=0 && _bamg_point(m,v)==p && return -v
    end
    return t
end
@inline _bamg_near(m::_BamgMesh,place)=place<0 ? -place : @inbounds first(m.cells[place])
@inline _bamg_metric_of(m::_BamgMesh,place,p)=
    place<0 ? (@inbounds m.metric[-place]) : _bamg_metric_at(m,place,p)

# Where an edge of the new mesh meets the background: the points, their metrics,
# and the background triangle before each point.
struct _BamgLine
    points::Vector{NTuple{2,Float64}}
    metrics::Vector{_BamgMetric}
    cells::Vector{Int32}
    lengths::Vector{Float64}
    table::Vector{NTuple{2,Float64}}
end
_BamgLine()=_BamgLine(NTuple{2,Float64}[],_BamgMetric[],Int32[],Float64[],NTuple{2,Float64}[])
@inline function _bamg_push!(line::_BamgLine,p,metric,t)
    !isempty(line.points) && line.points[end]==p && return
    push!(line.points,p);push!(line.metrics,metric);push!(line.cells,t)
    return
end

function _bamg_trace!(line::_BamgLine,m::_BamgMesh,a,place,b,place_b)
    empty!(line.points);empty!(line.metrics);empty!(line.cells)
    _bamg_push!(line,a,_bamg_metric_of(m,place,a),max(place,Int32(0)))
    if place<0
        t,r,l=_bamg_enter(m,-place,b)
    else
        t=Int32(place);r=l=Int32(0)
        while r==0
            cell=@inbounds m.cells[t]
            right=map(v->_bamg_right(m,a,b,v),cell)
            for i in 1:3
                right[i] && !right[_bamg_turn(i,1)] && ((r,l)=(cell[i],cell[_bamg_turn(i,1)]))
            end
            r!=0 && break
            # the line runs along an edge of t, which lies on its left
            i=findfirst(i->all(k->orient2(a,b,_bamg_point(m,cell[_bamg_turn(i,k)]))==0,1:2),1:3)
            t=@inbounds m.next[t][i]
        end
    end
    while t!=0 && orient2(_bamg_point(m,r),_bamg_point(m,l),b)<0
        R=_bamg_point(m,r);L=_bamg_point(m,l)
        right=abs(_bamg_area2(a...,b...,R...));left=abs(_bamg_area2(a...,b...,L...))
        s=right+left>0 ? right/(right+left) : 0.5
        _bamg_push!(line,(R[1]+(L[1]-R[1])*s,R[2]+(L[2]-R[2])*s),
            _bamg_blend((1-s,s),(@inbounds(m.metric[r]),@inbounds(m.metric[l]))),t)
        t,r,l=_bamg_cross(m,t,r,l,a,b)
    end
    _bamg_push!(line,b,_bamg_metric_of(m,place_b,b),t)
    return line
end

# ── vertices close to a point ────────────────────────────────────────────────
# A quadtree with one vertex per node: the root's cell is the box of the mesh and
# a child's cell is a quarter of its parent's.
struct _BamgTree
    vertices::Vector{Int32}
    children::Vector{NTuple{4,Int32}}
    middle::NTuple{2,Float64}
    half::Float64
    stack::Vector{Tuple{Int32,Float64,Float64,Float64}}
end
@inline function _bamg_child(cx,cy,half,x,y)
    right=x>=cx;top=y>=cy
    return 1+right+2top,cx+(right ? half : -half),cy+(top ? half : -half)
end
# Descend to the last node on the way to p. Returns its row, the free child there
# and nothing else: every node holds a vertex, so the way ends.
function _bamg_descend(tree::_BamgTree,p)
    node=1;cx,cy=tree.middle;half=tree.half
    while true
        half/=2
        slot,cx,cy=_bamg_child(cx,cy,half,p...)
        child=tree.children[node][slot]
        child==0 && return node,slot
        node=Int(child)
    end
end
function _bamg_insert!(tree::_BamgTree,v,p)
    if !isempty(tree.vertices)
        node,slot=_bamg_descend(tree,p)
        tree.children[node]=Base.setindex(tree.children[node],Int32(length(tree.vertices)+1),slot)
    end
    push!(tree.vertices,Int32(v));push!(tree.children,(Int32(0),Int32(0),Int32(0),Int32(0)))
    return nothing
end
function _bamg_tree(m::_BamgMesh)
    x0,x1=extrema(m.x);y0,y1=extrema(m.y)
    tree=_BamgTree(Int32[],NTuple{4,Int32}[],((x0+x1)/2,(y0+y1)/2),
        max(x1-x0,y1-y0)/2,Tuple{Int32,Float64,Float64,Float64}[])
    for v in eachindex(m.x)
        _bamg_insert!(tree,v,_bamg_point(m,v))
    end
    return tree
end

# Length between a point and a vertex from their two lengths of the way.
@inline _bamg_mean_length(a,b)=abs(a-b)<1e-6*max(a,b) ? (a+b)/2 : a*b*log(a/b)/(a-b)

# Whether a vertex lies within 0.707 of the point p with metric g.
function _bamg_crowded(tree::_BamgTree,m::_BamgMesh,p,g::_BamgMetric)
    det=g.a*g.c-g.b*g.b
    hx=sqrt(g.c/det);hy=sqrt(g.a/det);limit=1.414/2
    stack=tree.stack;empty!(stack)
    push!(stack,(Int32(1),tree.middle...,tree.half))
    @inbounds while !isempty(stack)
        node,cx,cy,half=pop!(stack)
        v=tree.vertices[node];dx=m.x[v]-p[1];dy=m.y[v]-p[2]
        if abs(dx)<hx && abs(dy)<hy
            here=_bamg_length(g,dx,dy);there=_bamg_length(m.metric[v],dx,dy)
            (here==0 || there==0 || _bamg_mean_length(here,there)<limit) && return true
        end
        half/=2
        for (slot,child) in enumerate(tree.children[node])
            child==0 && continue
            x=cx+(isodd(slot-1) ? half : -half);y=cy+(slot>2 ? half : -half)
            abs(x-p[1])<=half+hx && abs(y-p[2])<=half+hy && push!(stack,(child,x,y,half))
        end
    end
    return false
end

# ── insertion ────────────────────────────────────────────────────────────────
function _bamg_vertex!(m::_BamgMesh,p,g)
    length(m.x)<typemax(Int32) || throw(ArgumentError("a surface mesh has at most 2^31-1 nodes"))
    push!(m.x,p[1]);push!(m.y,p[2]);push!(m.metric,g);push!(m.of,Int32(0))
    return Int32(length(m.x))
end
function _bamg_cell!(m::_BamgMesh)
    push!(m.cells,(Int32(0),Int32(0),Int32(0)));push!(m.next,(Int32(0),Int32(0),Int32(0)))
    push!(m.fixed,0x00);push!(m.inside,true)
    return Int32(length(m.cells))
end

# Put the vertex v on the edge opposite vertex i of t (four triangles).
function _bamg_split_edge!(m::_BamgMesh,t,i,v)
    @inbounds begin
        i1=_bamg_turn(i,1);i2=_bamg_turn(i,2)
        cell=m.cells[t];a=cell[i];p=cell[i1];q=cell[i2]
        s=m.next[t][i];other=m.cells[s];j=_bamg_slot(other,p,q);d=other[j]
        j1=_bamg_turn(j,1);j2=_bamg_turn(j,2)
        qa=m.next[t][i1];ap=m.next[t][i2];pd=m.next[s][j1];dq=m.next[s][j2]
        fqa=_bamg_fixed(m,t,i1);fap=_bamg_fixed(m,t,i2)
        fpd=_bamg_fixed(m,s,j1);fdq=_bamg_fixed(m,s,j2)
        t2=_bamg_cell!(m);s2=_bamg_cell!(m)
        _bamg_store!(m,t,(a,p,v),(s2,t2,ap),(false,false,fap))
        _bamg_store!(m,t2,(a,v,q),(s,qa,Int32(t)),(false,fqa,false))
        _bamg_store!(m,s,(d,q,v),(t2,s2,dq),(false,false,fdq))
        _bamg_store!(m,s2,(d,v,p),(Int32(t),pd,s),(false,fpd,false))
        _bamg_link!(m,qa,q,a,t2);_bamg_link!(m,pd,p,d,s2)
        return nothing
    end
end

# Insert the point p, found by a walk from the vertex `near`, as a vertex with
# metric g. Points that are not strictly inside the face, or lie on a fixed
# line, are not inserted; the result is then 0.
function _bamg_add!(m::_BamgMesh,near,p,g)
    t=_bamg_locate(m,near,p)
    t!=0 && @inbounds(m.inside[t]) || return Int32(0)
    a,b,c=cell=@inbounds m.cells[t]
    A=_bamg_point(m,a);B=_bamg_point(m,b);C=_bamg_point(m,c)
    on=(orient2(B,C,p)==0,orient2(C,A,p)==0,orient2(A,B,p)==0)
    if any(on)
        count(on)==1 || return Int32(0)
        i=findfirst(on)::Int
        _bamg_fixed(m,t,i) && return Int32(0)
        v=_bamg_vertex!(m,p,g)
        _bamg_split_edge!(m,t,i,v)
    else
        v=_bamg_vertex!(m,p,g)
        @inbounds begin
            bc,ca,ab=m.next[t]
            fixed=ntuple(k->_bamg_fixed(m,t,k),3)
            t2=_bamg_cell!(m);t3=_bamg_cell!(m)
            _bamg_store!(m,t,(a,b,v),(t2,t3,ab),(false,false,fixed[3]))
            _bamg_store!(m,t2,(b,c,v),(t3,Int32(t),bc),(false,false,fixed[1]))
            _bamg_store!(m,t3,(c,a,v),(Int32(t),t2,ca),(false,false,fixed[2]))
            _bamg_link!(m,bc,b,c,t2);_bamg_link!(m,ca,c,a,t3)
        end
    end
    _bamg_improve!(m,v)
    return v
end

# A step coprime to n that spreads the visits 1:n (AGoodNumberPrimeWith).
function _bamg_step(n)
    best=0;step=1
    for prime in (567890359,567890431,567890437,567890461,567890471,567890483,567890489,
            567890497,567890507,567890591,567890599,567890621,567890629)
        r=prime%n;spread=min(r,n-r,abs(n-2r),abs(n-3r))
        spread>best && ((best,step)=(spread,prime))
    end
    return step
end

# Points waiting for insertion: position, metric, place in the background and a
# vertex of the new mesh from which to look for them.
struct _BamgQueue
    points::Vector{NTuple{2,Float64}}
    metrics::Vector{_BamgMetric}
    places::Vector{Int32}
    near::Vector{Int32}
end
_BamgQueue()=_BamgQueue(NTuple{2,Float64}[],_BamgMetric[],Int32[],Int32[])
function _bamg_queue!(q::_BamgQueue,p,g,place,near)
    push!(q.points,p);push!(q.metrics,g);push!(q.places,place);push!(q.near,near)
    return nothing
end

function _bamg_insert_all!(m::_BamgMesh,tree,places,queue::_BamgQueue)
    n=length(queue.points);old=length(m.x)
    n==0 && return false
    step=gcd(_bamg_step(n),n)==1 ? _bamg_step(n) : 1
    k=0
    for _ in 1:n
        k=(k+step)%n
        p=queue.points[k+1];g=queue.metrics[k+1]
        _bamg_crowded(tree,m,p,g) && continue
        near=queue.near[k+1]
        near==0 && (near=tree.vertices[first(_bamg_descend(tree,p))])
        v=_bamg_add!(m,near,p,g)
        v==0 && continue
        push!(places,queue.places[k+1]);_bamg_insert!(tree,v,p)
    end
    for v in old+1:length(m.x)
        _bamg_improve!(m,v)
    end
    return length(m.x)>old
end

# Points at equal distances along an edge from `from` to `to`, if it is longer
# than 1.5 (ListofIntersectionTriangles::NewPoints).
function _bamg_edge_points!(queue,line::_BamgLine,m::_BamgMesh,background,places,from,to,room)
    _bamg_trace!(line,background,_bamg_point(m,from),places[from],_bamg_point(m,to),places[to])
    n=length(line.points)
    lengths=empty!(line.lengths);push!(lengths,0.0)
    for i in 2:n
        d=line.points[i].-line.points[i-1]
        push!(lengths,lengths[end]+
            _bamg_measure!(nothing,line.metrics[i-1],line.metrics[i],d...))
    end
    total=lengths[end]
    total<1.5 && return nothing
    parts=max(2,floor(total+0.5))
    parts<=room-length(queue.points) || throw(ArgumentError(
        "the mesh size asks for more than the allowed number of nodes"))
    i=1;measured=0
    for k in 1:Int(parts)-1
        at=total*k/parts
        while i<n && (i==1 || lengths[i]<=at)
            i+=1
        end
        a=line.points[i-1];b=line.points[i];d=b.-a
        if measured!=i
            _bamg_measure!(empty!(line.table),line.metrics[i-1],line.metrics[i],d...)
            measured=i
        end
        s=_bamg_position(line.table,at-lengths[i-1])
        p=a.*(1-s).+b.*s
        place=_bamg_place(background,_bamg_near(background,line.cells[i]),p)
        _bamg_queue!(queue,p,_bamg_blend((1-s,s),(line.metrics[i-1],line.metrics[i])),place,from)
    end
    return nothing
end

# Insert points along the long edges until no edge gives a new one.
function _bamg_refine!(m::_BamgMesh,tree,background,places,max_nodes)
    line=_BamgLine();queue=_BamgQueue()
    active=Int32.(eachindex(m.cells));mark=zeros(Int,length(m.cells));round=0
    while !isempty(active)
        round+=1
        foreach(empty!,(queue.points,queue.metrics,queue.places,queue.near))
        for t in active
            mark[t]=round
            m.inside[t] || continue
            cell=m.cells[t]
            for i in 1:3
                (_bamg_fixed(m,t,i) || mark[m.next[t][i]]==round) && continue
                _bamg_edge_points!(queue,line,m,background,places,
                    cell[_bamg_turn(i,1)],cell[_bamg_turn(i,2)],max_nodes-length(m.x))
            end
        end
        old=length(m.x);empty!(active)
        _bamg_insert_all!(m,tree,places,queue) || return nothing
        append!(mark,zeros(Int,length(m.cells)-length(mark)))
        # a triangle of a new vertex enters the next round once
        for v in old+1:length(m.x)
            first=t=m.of[v]
            while true
                mark[t]>=0 && (mark[t]=-1;push!(active,t))
                t=m.next[t][_bamg_turn(_bamg_slot(m.cells[t],v),1)]
                t==first && break
            end
        end
    end
    return nothing
end

# Halve every edge that crosses the face between two vertices of its lines.
function _bamg_split_chords!(m::_BamgMesh,background,places,online)
    chords=NTuple{2,Int32}[]
    for t in eachindex(m.cells)
        m.inside[t] || continue
        for i in 1:3
            p=m.cells[t][_bamg_turn(i,1)];q=m.cells[t][_bamg_turn(i,2)]
            t<m.next[t][i] && !_bamg_fixed(m,t,i) && p<=length(online) && q<=length(online) &&
                online[p] && online[q] && push!(chords,(p,q))
        end
    end
    for (p,q) in chords
        at=(_bamg_point(m,p).+_bamg_point(m,q))./2
        v=_bamg_add!(m,p,at,_bamg_blend((0.5,0.5),(m.metric[p],m.metric[q])))
        v==0 || push!(places,_bamg_place(background,_bamg_near(background,places[p]),at))
    end
    return nothing
end

# Move the vertex v so that its edges get length one (Vertex::Smoothing). A move
# that would turn a triangle over or halve its area is not made.
function _bamg_smooth!(m::_BamgMesh,background,places,v)
    p=_bamg_point(m,v);g=m.metric[v];x=0.0;y=0.0;n=0
    first=t=m.of[v]
    while true
        cell=m.cells[t];i=_bamg_slot(cell,v);q=cell[_bamg_turn(i,1)]
        d=p.-_bamg_point(m,q)
        l=max(_bamg_measure!(nothing,g,m.metric[q],d...),1e-20)
        x+=m.x[q]+d[1]/l;y+=m.y[q]+d[2]/l;n+=1
        t=m.next[t][_bamg_turn(i,1)]
        t==first && break
    end
    n<4 && return nothing
    new=(x/n,y/n)
    while true
        cell=m.cells[t];i=_bamg_slot(cell,v)
        a=_bamg_point(m,cell[_bamg_turn(i,1)]);b=_bamg_point(m,cell[_bamg_turn(i,2)])
        orient2(new,a,b)>0 && 2*_bamg_area2(new...,a...,b...)>=_bamg_area2(p...,a...,b...) ||
            return nothing
        t=m.next[t][_bamg_turn(i,1)]
        t==first && break
    end
    place=_bamg_place(background,_bamg_near(background,places[v]),new)
    m.x[v],m.y[v]=new;places[v]=place;m.metric[v]=_bamg_metric_of(background,place,new)
    return nothing
end

# ── the metric at the background vertices ────────────────────────────────────
# Call f(w) for each neighbour w of the vertex v.
@inline function _bamg_each_neighbor(f::F,m::_BamgMesh,v) where {F}
    first=t=m.of[v]
    while true
        i=_bamg_slot(m.cells[t],v);w=m.cells[t][_bamg_turn(i,1)]
        w==0 || f(w)
        t=m.next[t][_bamg_turn(i,1)]
        t==first && return nothing
    end
end

# Limit the growth of the size along the edges by `ratio` (SmoothMetric).
function _bamg_grade!(m::_BamgMesh,ratio)
    ratio<1.1 && return nothing
    growth=log(ratio);n=length(m.x)
    current=Int32.(1:n);following=Int32[];queued=falses(n)
    for _ in 1:100
        isempty(current) && return nothing
        for v in current
            queued[v]=false
        end
        for v in current
            _bamg_grade_from!(m,v,growth,queued,following)
        end
        current,following=following,empty!(current)
    end
    return nothing
end
function _bamg_grade_from!(m::_BamgMesh,v,growth,queued,following)
    _bamg_each_neighbor(m,v) do w
        l=_bamg_length(m.metric[v],m.x[w]-m.x[v],m.y[w]-m.y[v])
        g,changed=_bamg_intersection(m.metric[w],
            _bamg_scale(m.metric[v],1/(1+growth*l)^2))
        changed || return
        m.metric[w]=g
        queued[w] || (queued[w]=true;push!(following,w))
    end
end

# Give no edge of the background more than ten parts (MaxSubDivision): the length
# along the edge becomes ten, the length across it is kept.
function _bamg_limit_parts!(m::_BamgMesh)
    for v in eachindex(m.x)
        _bamg_each_neighbor(m,v) do w
            g=m.metric[v];x=m.x[w]-m.x[v];y=m.y[w]-m.y[v]
            _bamg_dot(g,x,y,x,y)>100 || return
            X=-(g.b*x+g.c*y);Y=g.a*x+g.b*y      # conjugate to the edge in g
            across=_bamg_dot(g,X,Y,X,Y);det=x*Y-y*X
            ux=Y/det;uy=-X/det;vx=-y/det;vy=x/det
            m.metric[v]=_BamgMetric(100ux*ux+across*vx*vx,100ux*uy+across*vx*vy,
                100uy*uy+across*vy*vy)
        end
    end
    return nothing
end

# Raise the smaller eigenvalue until the sizes differ by at most `ratio`.
function _bamg_limit_anisotropy(g::_BamgMetric,ratio)
    largest,smallest,x,y=_bamg_axes(g)
    bound=largest/ratio/ratio
    return smallest<bound ? _bamg_compose(x,y,largest,bound) : g
end

# `start` bounded by the metric [a b; b c] that a size asks for at (u,v).
function _bamg_bound(start::_BamgMetric,a,b,c,u,v)
    isfinite(a) && isfinite(b) && isfinite(c) && a>=0 && c>=0 || throw(ArgumentError(
        "the mesh size has no finite metric at the parameters ($u, $v)"))
    return first(_bamg_intersection(start,_BamgMetric(a,b,c)))
end

function _bamg_metrics!(m::_BamgMesh,metric::F,ratio,aniso_max) where {F}
    x0,x1=extrema(m.x);y0,y1=extrema(m.y)
    # 0.3 of the box, which BAMG widens by 5 % on each side
    coarsest=_bamg_isotropic(0.33*max(x1-x0,y1-y0))
    for v in eachindex(m.x)
        m.metric[v]=metric(coarsest,m.x[v],m.y[v])
    end
    _bamg_grade!(m,ratio)
    _bamg_limit_parts!(m)
    limit=max(aniso_max,1.0)
    map!(g->_bamg_limit_anisotropy(g,limit),m.metric,m.metric)
    return nothing
end

"""
    _bamg_remesh(x,y,fixed,boundary,internal,online,metric;kwargs...) -> mesh

Remesh the face of the plane bounded by the lines `boundary`, pairs of the first
`fixed` points of `(x,y)`. `metric(start,u,v)` bounds the metric `start` by the
sizes at (u,v). The fixed points and the lines `internal` stay; the other points
only start the iteration. `online` marks the fixed points that lie on a line.
"""
function _bamg_remesh(x::Vector{Float64},y::Vector{Float64},fixed::Int,boundary,internal,
                      online,metric::F;ratio=1.8,aniso_max=1e33,max_nodes=typemax(Int32)) where {F}
    frame=_bamg_mesh(x[1:fixed],y[1:fixed],boundary,internal)
    background=length(x)==fixed ? copy(frame) : _bamg_mesh(x,y,boundary,internal)
    # meshGFaceBamg repeats this until the number of triangles settles
    for _ in 1:41
        _bamg_metrics!(background,metric,ratio,aniso_max)
        mesh=copy(frame);places=Int32[-v for v in 1:fixed]
        copyto!(mesh.metric,1,background.metric,1,fixed)
        tree=_bamg_tree(mesh);queue=_BamgQueue()
        for v in fixed+1:length(background.x)
            _bamg_queue!(queue,_bamg_point(background,v),background.metric[v],Int32(-v),Int32(0))
        end
        _bamg_insert_all!(mesh,tree,places,queue)
        _bamg_refine!(mesh,tree,background,places,max_nodes)
        foreach(v->_bamg_improve!(mesh,v),eachindex(mesh.x))
        _bamg_split_chords!(mesh,background,places,online)
        for _ in 1:3
            foreach(v->_bamg_smooth!(mesh,background,places,v),fixed+1:length(mesh.x))
            foreach(v->_bamg_improve!(mesh,v),fixed+1:length(mesh.x))
        end
        old=count(background.inside);new=count(mesh.inside)
        background=mesh
        abs(new-old)<0.01*old && break
    end
    return background
end

# Halve the longest edge under `edge_length(v,w)` until none is longer than
# `limit`. In a constant metric each half and each new edge to an opposite vertex
# is shorter than 0.87 of the halved edge, so this ends.
function _bamg_shorten!(m::_BamgMesh,edge_length::F,limit,max_nodes,max_cells) where {F}
    heap=Tuple{Float64,Int32,Int32,Int32}[]
    order=Base.Order.By(entry->(-entry[1],entry[2],entry[3]))
    function add(t)
        for i in 1:3
            p=m.cells[t][_bamg_turn(i,1)];q=m.cells[t][_bamg_turn(i,2)]
            l=edge_length(p,q)
            l<=limit && continue
            _bamg_fixed(m,t,i) && throw(ArgumentError("a given line is longer than " *
                "max_metric_edge; provide finer Curve cells"))
            _bamg_heap_push!(heap,(l,Int32(t),p,q),order)
        end
    end
    foreach(t->m.inside[t] && add(t),eachindex(m.cells))
    free=count(m.inside)
    while !isempty(heap)
        _,t,p,q=_bamg_heap_pop!(heap,order)
        cell=m.cells[t]
        i=findfirst(i->cell[_bamg_turn(i,1)]==p && cell[_bamg_turn(i,2)]==q,1:3)
        i===nothing && continue
        a=cell[i];s=m.next[t][i];d=m.cells[s][_bamg_slot(m.cells[s],p,q)]
        length(m.x)<max_nodes && free+2<=max_cells || throw(ArgumentError(
            "max_metric_edge needs more than max_nodes or max_triangles"))
        at=(_bamg_point(m,p).+_bamg_point(m,q))./2
        v=_bamg_vertex!(m,at,_bamg_blend((0.5,0.5),(m.metric[p],m.metric[q])))
        _bamg_side(m,a,p,v)>0 && _bamg_side(m,a,v,q)>0 && _bamg_side(m,d,q,v)>0 &&
            _bamg_side(m,d,v,p)>0 || throw(ArgumentError(
            "max_metric_edge is below the resolution of the coordinates"))
        _bamg_split_edge!(m,t,i,v);free+=2
        foreach(add,(t,s,length(m.cells)-1,length(m.cells)))
    end
    return m
end
function _bamg_heap_push!(heap,entry,order)
    push!(heap,entry);i=length(heap)
    while i>1 && Base.Order.lt(order,entry,heap[i>>1])
        heap[i]=heap[i>>1];i>>=1
    end
    heap[i]=entry
    return nothing
end
function _bamg_heap_pop!(heap,order)
    top=heap[1];entry=pop!(heap);n=length(heap)
    n==0 && return top
    i=1
    while 2i<=n
        k=2i;k<n && Base.Order.lt(order,heap[k+1],heap[k]) && (k+=1)
        Base.Order.lt(order,heap[k],entry) || break
        heap[i]=heap[k];i=k
    end
    heap[i]=entry
    return top
end

# The same mesh as a `Triangulation`, and which of its triangles are inside.
function _bamg_triangulation(m::_BamgMesh,boundary,internal)
    T=Triangulation(copy(m.x),copy(m.y))
    for cell in m.cells
        _newtri!(T,cell...)
    end
    for (t,next) in enumerate(m.next),k in 1:3
        _setn!(T,t,k,next[k])
    end
    union!(T.seg,boundary);union!(T.internal,internal)
    T.last=Int32(1)
    _assert_consistent(T,"BAMG mesh")
    return T,copy(m.inside)
end
