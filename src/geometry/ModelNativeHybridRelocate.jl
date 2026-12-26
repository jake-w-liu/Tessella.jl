# Native old Pyramid relocation uses v2t_cont's immutable-UID comparator.
# Pointer order only serves membership queries in this operation.
module ModelNativeHybridRelocate
using LinearAlgebra: det
const M=parentmodule(@__MODULE__)
point(coords,row)=ntuple(axis->coords[axis,row],3)
sub(a,b)=ntuple(axis->a[axis]-b[axis],3)
dot(a,b)=a[1]*b[1]+a[2]*b[2]+a[3]*b[3]
cross(a,b)=(a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],a[1]*b[2]-a[2]*b[1])
function unit(a)
    length=sqrt(dot(a,a));length==0.0 && return a
    factor=1.0/length
    return ntuple(axis->a[axis]*factor,3)
end

function condition(a,b,c)
    x1,y1,z1=a;x2,y2,z2=b;x3,y3,z3=c
    determinant=x1*(y2*z3-z2*y3)-x2*(y1*z3-z1*y3)+x3*(y1*z2-z1*y2)
    determinant==0.0 && return 0.0
    i11=y2*z3-y3*z2;i12=x3*z2-x2*z3;i13=x2*y3-x3*y2
    i21=y3*z1-y1*z3;i22=x1*z3-x3*z1;i23=x3*y1-x1*y3
    i31=y1*z2-y2*z1;i32=x2*z1-x1*z2;i33=x1*y2-x2*y1
    normj=x1*x1+x2*x2+x3*x3+y1*y1+y2*y2+y3*y3+z1*z1+z2*z2+z3*z3
    norminv=i11*i11+i12*i12+i13*i13+i21*i21+i22*i22+i23*i23+i31*i31+i32*i32+i33*i33
    return 3.0*determinant/sqrt(normj*norminv)
end

function pyramid_condition(points)
    signs=((-1.0,-1.0),(1.0,-1.0),(1.0,1.0),(-1.0,1.0))
    minimum_value=0.0
    for (sample,(u,v)) in enumerate(((-1.0,-1.0),(1.0,-1.0),(-1.0,1.0),(1.0,1.0)))
        derivatives=ntuple(3) do axis
            ntuple(3) do world
                result=0.0
                for node in 1:5
                    gradient=if node==5
                        axis==3 ? sqrt(2.0) : 0.0
                    else
                        sx,sy=signs[node]
                        axis==1 ? (sx*(1.0+sy*v)*0.25)*2.0 : axis==2 ?
                            (sy*(1.0+sx*u)*0.25)*2.0 :
                            (-0.25+sx*sy*u*v*0.25)*sqrt(2.0)
                    end
                    result+=gradient*points[node][world]
                end
                result
            end
        end
        value=condition(derivatives...)
        sample==1 && (minimum_value=value)
        value<minimum_value && (minimum_value=value)
    end
    return minimum_value
end

function objective(coords,node,incident,target,xi;only_tets=false)
    original=point(coords,node)
    trial=ntuple(axis->(1.0-xi)*original[axis]+xi*target[axis],3)
    minimum_quality=1.0
    for cell in incident
        points=map(row->row==node ? trial : point(coords,row),cell)
        value=if length(cell)==4
            quality,_=M._gopt_gamma(points...)
            M.orient3(points...)>0 ? -quality : quality
        elseif only_tets
            continue
        else
            abs(pyramid_condition(points))*0.2
        end
        minimum_quality=minimum_quality<value ? minimum_quality : value
    end
    return minimum_quality
end

function center_sum(coords,incident;exclude_pyramids=false)
    x=0.0;y=0.0;z=0.0;count=0
    for cell in incident
        exclude_pyramids && length(cell)==5 && continue
        sx=0.0;sy=0.0;sz=0.0
        for row in cell
            sx+=coords[1,row];sy+=coords[2,row];sz+=coords[3,row]
        end
        x+=sx;y+=sy;z+=sz;count+=length(cell)
    end
    count>0 || throw(ArgumentError("hybrid relocation has no current incident Tet constructor"))
    return (x,y,z),count
end

function normal_step!(coords,node,incident,relax)
    sum,count=center_sum(coords,incident;exclude_pyramids=true)
    target=ntuple(axis->sum[axis]/count,3)
    pyramid=last(incident)
    # Native's normal pass visits every movable vertex in the recorded
    # neighborhood; a vertex without a Pyramid is left for the golden pass.
    length(pyramid)==5 || return false
    pyramid[5]==node || throw(ArgumentError(
        "hybrid relocation loses its owned apex Pyramid incidence"))
    rows=(pyramid[1],pyramid[4],pyramid[3],pyramid[2])
    points=map(row->point(coords,row),rows)
    area=M._gopt_area(points[1],points[2],points[3])+
        M._gopt_area(points[1],points[3],points[4])
    unit_normal=unit(unit(cross(sub(points[2],points[1]),sub(points[3],points[1]))))
    center=ntuple(3) do axis
        value=0.0
        for point in points;value+=point[axis];end
        value/4.0
    end
    normal=dot(unit_normal,sub(target,center))<0.0 ?
        (-unit_normal[1],-unit_normal[2],-unit_normal[3]) : unit_normal
    height=0.5*sqrt(abs(area))
    candidate=ntuple(axis->center[axis]+relax*height*normal[axis],3)
    objective(coords,node,incident,candidate,1.0;only_tets=true)>1e-6 || return false
    coords[:,node].=candidate
    return true
end

function golden(coords,node,incident,target,tolerance)
    lambda=0.5*(sqrt(5.0)-1.0);mu=0.5*(3.0-sqrt(5.0))
    a=0.0;b=2.0
    x1=b-lambda*(b-a);x2=a+lambda*(b-a)
    f1=objective(coords,node,incident,target,x1);f2=objective(coords,node,incident,target,x2)
    while !(abs(b-a)<tolerance)
        if f1<f2
            a=x1
            abs(b-a)<tolerance && break
            x1=x2;f1=f2;x2=b-mu*(b-a)
            f2=objective(coords,node,incident,target,x2)
        else
            b=x2
            abs(b-a)<tolerance && break
            x2=x1;f2=f1;x1=a+mu*(b-a)
            f1=objective(coords,node,incident,target,x1)
        end
    end
    return a
end

function golden_step!(coords,node,incident,tolerance)
    sum,count=center_sum(coords,incident)
    target=ntuple(axis->sum[axis]/count,3)
    before=objective(coords,node,incident,target,0.0)
    after=objective(coords,node,incident,target,1.0)
    after>before && (coords[:,node].=target)
    xi=golden(coords,node,incident,target,tolerance)
    original=point(coords,node)
    coords[:,node].=ntuple(axis->(1.0-xi)*original[axis]+xi*sum[axis]/count,3)
    return nothing
end

function relocate(plan,mesh,caller;birth_order=eachindex(plan.births),iterations=3,tolerance=1e-2,
                  node_uids=plan.node_uids)
    length(node_uids)==M.nnodes(mesh) && length(node_uids)>=length(plan.node_uids) &&
        node_uids[1:length(plan.node_uids)]==plan.node_uids && allunique(node_uids) &&
        all(!iszero,node_uids) &&
        isequal(mesh.coords[:,1:length(plan.source_uids)],plan.source_coordinates) &&
        size(mesh.tets,1)==4 && all(row->0<row<=M.nnodes(mesh),mesh.tets) || throw(ArgumentError(
        "$caller: hybrid relocation lacks its exact actual Source and born apex rows"))
    length(birth_order)==length(plan.births) && allunique(birth_order) &&
        all(index->1<=index<=length(plan.births),birth_order) || throw(ArgumentError(
        "$caller: hybrid relocation omits or aliases an owned Pyramid constructor"))
    iterations==3 && tolerance==1e-2 || throw(ArgumentError(
        "$caller: hybrid relocation requires the native generation iteration/tolerance contract"))
    apexes=Set(birth.apex_row for birth in plan.births)
    neighborhood=Set{Int32}()
    for cell in eachcol(mesh.tets)
        any(row->row in apexes,cell) || continue
        union!(neighborhood,cell)
    end
    movable=Set{Int32}()
    for cell in eachcol(mesh.tets)
        any(row->row in neighborhood,cell) || continue
        for row in cell
            # Retained lower nodes keep their actual ownership. Extra rows
            # are the insertion driver's explicitly bound Region births.
            row in apexes || row>length(plan.node_uids) || continue
            push!(movable,row)
        end
    end
    # The relocation objective inspects only `incident` cells, so the native
    # v2t star must be complete: a movable row that also sits in a cell with
    # no neighborhood vertex would otherwise fold that cell unseen.
    adjacency=Dict{Int32,Vector{Tuple}}()
    for cell in eachcol(mesh.tets)
        key=Tuple(cell)
        for row in cell
            row in movable && push!(get!(()->Tuple[],adjacency,row),key)
        end
    end
    for ordinal in birth_order
        birth=plan.births[ordinal]
        haskey(adjacency,birth.apex_row) || throw(ArgumentError(
            "$caller: hybrid apex has no actual current Tet carrier"))
        push!(adjacency[birth.apex_row],(birth.base_rows...,birth.apex_row))
    end
    coords=copy(mesh.coords)
    # meshGFaceOptimize.h v2t_cont explicitly uses MVertexPtrLessThan::getNum.
    order=sort!(collect(keys(adjacency));by=row->node_uids[row])
    for step in 0:9,row in order
        normal_step!(coords,row,adjacency[row],Float64(step)/10.0+1e-6)
    end
    for _ in 1:(iterations+2),row in order
        golden_step!(coords,row,adjacency[row],tolerance)
    end
    all(isfinite,coords) && isequal(coords[:,1:length(plan.source_uids)],plan.source_coordinates) ||
        throw(ArgumentError("$caller: hybrid relocation changes retained Source coordinates"))
    raise_tips!(coords,plan,adjacency,birth_order)
    return M.Mesh(coords;tets=copy(mesh.tets),tet_tag=copy(mesh.tet_tag))
end

# Gmsh rates a pyramid by the size of its shape number, whatever the sign, and
# can leave its tip on the wrong side of a bent quadrangle: a torus of
# quadrangles gets four inverted pyramids. Such a tip moves to the place that
# is furthest inside all the planes it has to be on one side of: those of the
# four triangles of its base and of the opposite faces of the tetrahedra around
# it. Neighbouring tips change those planes, hence the passes.
function raise_tips!(coords,plan,adjacency,order)
    sides=[volume_side(birth,adjacency[birth.apex_row]) for birth in plan.births]
    for _ in 1:10
        settled=true
        for ordinal in order
            birth=plan.births[ordinal];tip=birth.apex_row
            planes=tip_planes(coords,tip,birth.base_rows,sides[ordinal],adjacency[tip])
            here=point(coords,tip)
            all(((n,d),)->dot(n,here)>d,planes) && continue
            settled=false
            place,depth=deepest_place(planes,here)
            depth>0 && (coords[:,tip].=place)
        end
        settled && break
    end
    return coords
end

# Where the tips have to start whose pyramids are not valid in the end. A tip starts in
# the middle of its quadrangle, and the tetrahedra around it can leave no valid place for
# it when the quadrangle is bent. The pyramid is valid from the start at the place next to
# the middle that lies inside the four triangles of its base by a tenth of its size.
function starts_inside(plan,mesh)
    apexes=Dict(birth.apex_row=>ordinal for (ordinal,birth) in enumerate(plan.births))
    incident=[Tuple[] for _ in plan.births]
    for cell in eachcol(mesh.tets), row in cell
        ordinal=get(apexes,row,0)
        ordinal==0 || push!(incident[ordinal],Tuple(cell))
    end
    starts=Dict{Int,NTuple{3,Float64}}()
    for (ordinal,birth) in enumerate(plan.births)
        planes=tip_planes(mesh.coords,birth.apex_row,birth.base_rows,volume_side(birth,incident[ordinal]),())
        here=point(mesh.coords,birth.apex_row)
        all(((n,d),)->dot(n,here)>d,planes) && continue
        corners=map(row->point(mesh.coords,row),birth.base_rows)
        middle=ntuple(k->sum(p[k] for p in corners)/4,3)
        area=M._gopt_area(corners[1],corners[2],corners[3])+M._gopt_area(corners[1],corners[3],corners[4])
        depth=0.1sqrt(area)
        place=nearest_place([(n,d+depth) for (n,d) in planes],middle)
        place===nothing || (starts[ordinal]=place)             # folded: there is no valid place
    end
    return starts
end

# The point nearest to `from` on the inner side of all `planes`, `nothing` if there is none.
# It lies on up to three of the planes, each of which pushes it inwards.
function nearest_place(planes,from)
    m=length(planes);best=nothing;least=Inf
    inside(p)=all(((n,d),)->dot(n,p)>=d-1e-9*max(1.0,abs(d)),planes)
    inside(from) && return from
    for on in Iterators.filter(on->1<=count(!iszero,on)<=3,Iterators.product(ntuple(_->0:1,m)...))
        held=findall(!iszero,collect(on))
        N=[planes[i][1][k] for k in 1:3, i in held]
        gram=N'N
        abs(det(gram))>1e-12 || continue
        push_in=gram\[planes[i][2]-dot(planes[i][1],from) for i in held]
        all(>=(0),push_in) || continue
        step=N*push_in;p=(from[1]+step[1],from[2]+step[2],from[3]+step[3])
        distance=sum(abs2,step)
        distance<least && inside(p) && (best=p;least=distance)
    end
    return best
end

# 1.0 when the volume lies on the side of the normal of the pyramid's base, else -1.0:
# the side of the tetrahedron on its first triangle, whose corners tell it by their
# order. Every quadrangle has its own answer, as one of them can be reversed.
function volume_side(birth,incident)
    a,b=birth.base_rows[1],birth.base_rows[2];tip=birth.apex_row
    for cell in incident
        length(cell)==4 && a in cell && b in cell || continue
        rows=(a,b,tip,only(row for row in cell if row!=a && row!=b && row!=tip))
        places=map(row->findfirst(==(row),cell)::Int,rows)
        turned=count(places[i]>places[j] for i in 1:3 for j in i+1:4)
        return iseven(turned) ? 1.0 : -1.0
    end
    throw(ArgumentError("hybrid pyramid lacks the tetrahedron on its side"))
end

# Unit normals `n` and offsets `d` of the planes with `dot(n,x)>d` on the side
# of the tip, which is `side` as seen along the normal of the base.
function tip_planes(coords,tip,base,side,incident)
    planes=Tuple{NTuple{3,Float64},Float64}[]
    function plane!(a,b,c,turn)
        n=unit(cross(sub(b,a),sub(c,a)))
        n=ntuple(k->turn*n[k],3)
        push!(planes,(n,dot(n,a)))
    end
    a,b,c,d=map(row->point(coords,row),Tuple(base))
    for (p,q,r) in ((a,b,c),(a,c,d),(a,b,d),(b,c,d))
        plane!(p,q,r,side)
    end
    for cell in incident
        length(cell)==4 || continue
        k=findfirst(==(tip),cell)
        others=ntuple(j->point(coords,cell[mod1(k+j,4)]),3)
        # The fourth corner of a tetrahedron is on the side of the normal of
        # the first three; each step round the four corners turns that over.
        plane!(others...,iseven(k) ? 1.0 : -1.0)
    end
    return planes
end

# The point with the largest distance inside all `planes`, and that distance,
# from the feasible start `(here, least distance there)` by an active-set
# method: up as far as the planes met so far allow, and off a plane that holds
# it back.
function deepest_place(planes,here)
    m=length(planes)
    A=Matrix{Float64}(undef,4,m);d=Vector{Float64}(undef,m)
    for (i,(n,offset)) in enumerate(planes)
        A[:,i].=(n...,-1.0);d[i]=offset
    end
    y=Float64[here...,minimum(((n,offset),)->dot(n,here)-offset,planes)]
    scale=maximum(abs,y);up=[0.0,0.0,0.0,1.0];active=Int[]
    for _ in 1:20m
        B=A[:,active]
        weights=isempty(active) ? Float64[] : B\up
        climb=isempty(active) ? up : up.-B*weights
        if sum(abs2,climb)>1e-18
            reach=Inf;next=0
            for i in 1:m
                i in active && continue
                rate=sum(A[k,i]*climb[k] for k in 1:4)
                rate<-1e-12 || continue
                slack=max(0.0,sum(A[k,i]*y[k] for k in 1:4)-d[i])
                slack/-rate<reach && (reach=slack/-rate;next=i)
            end
            next==0 && break
            y.+=reach.*climb;push!(active,next)
        else
            # `up` is a sum of the planes' normals: one with a positive part
            # may be left
            held=argmax(weights)
            weights[held]>1e-12 || break
            deleteat!(active,held)
        end
    end
    return (y[1],y[2],y[3]),y[4]
end
end
