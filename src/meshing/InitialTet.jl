# Gmsh's Delaunay tetrahedralization of a point set (`delaunayMeshIn3D`,
# meshGRegionDelaunayInsertion.cpp): points in Hilbert order, moved by at most
# `factor` of their distance from the origin, inside a box whose eight corners
# follow them.
module InitialTet
using ..Predicates: orient3,insphere
include("HilbertIntervals.jl")

const FACE=((1,2,3),(2,4,3),(3,4,1),(2,1,4))
# Immutable, so `Kernel.cells` stores the records inline rather than one heap
# object per cell; the setters replace a record in place.
struct Cell
    vertices::NTuple{4,Int32}
    neighbors::NTuple{4,Int32}
    marked::Bool
end
@inline function set_neighbor!(k,t,s,value)
    c=k.cells[t];k.cells[t]=Cell(c.vertices,Base.setindex(c.neighbors,Int32(value),s),c.marked)
    return nothing
end
@inline function set_marked!(k,t,value)
    c=k.cells[t];k.cells[t]=Cell(c.vertices,c.neighbors,value)
    return nothing
end
mutable struct Kernel
    points::Vector{NTuple{3,Float64}}
    cells::Vector{Cell}
    count::Int
    random_state::UInt32
    touched::Vector{Int32}
    # The working lists of one insertion. Each is emptied and refilled by the
    # next insertion instead of being allocated for it.
    investigated::Set{Int32}
    queue::Vector{Int32}
    cavity_cells::Vector{Int32}
    cavity_boundary::Vector{Tuple{NTuple{3,Int32},Int32,Int32}}
    cavity_stack::Vector{NTuple{3,Int32}}
end
@inline face(k,t,s)=ntuple(i->k.cells[t].vertices[FACE[s][i]],3)
@inline function key(f)
    a,b,c=f
    a>b && ((a,b)=(b,a));b>c && ((b,c)=(c,b));a>b && ((a,b)=(b,a))
    return (a,b,c)
end
@inline orientation(k,f,p)=orient3(k.points[f[1]],k.points[f[2]],k.points[f[3]],p)
@inline function determinant(a,b,c,d)
    ax=a[1]-d[1];bx=b[1]-d[1];cx=c[1]-d[1]
    ay=a[2]-d[2];by=b[2]-d[2];cy=c[2]-d[2]
    az=a[3]-d[3];bz=b[3]-d[3];cz=c[3]-d[3]
    return ax*(by*cz-bz*cy)+bx*(cy*az-cz*ay)+cx*(ay*bz-az*by)
end
function value(k,f,p)
    a=k.points[f[1]];b=k.points[f[2]];c=k.points[f[3]]
    v=determinant(a,b,c,p);sign=orient3(a,b,c,p)
    sign==0 && return 0.0
    signbit(v)==(sign<0) && !iszero(v) && return v
    R=Rational{BigInt}
    exact=determinant(ntuple(i->R(a[i]),3),ntuple(i->R(b[i]),3),
                      ntuple(i->R(c[i]),3),ntuple(i->R(p[i]),3))
    return Float64(exact)
end
function inside(k,t,node)
    f=k.cells[t].vertices;p=k.points
    sign=insphere(p[f[1]],p[f[2]],p[f[3]],p[f[4]],p[node])
    sign!=0 && return sign>0
    rows=(f...,Int32(node));swaps=0
    for last in 4:-1:1
        for i in 1:last
            if rows[i]>rows[i+1]
                a=rows[i];b=rows[i+1]
                rows=Base.setindex(Base.setindex(rows,b,i),a,i+1);swaps+=1
            end
        end
    end
    sign=orient3(p[rows[2]],p[rows[3]],p[rows[4]],p[rows[5]])
    if sign==0
        sign=-orient3(p[rows[1]],p[rows[3]],p[rows[4]],p[rows[5]])
        sign==0 && throw(ArgumentError("native initial tetrahedralization: unresolved symbolic orientation"))
    end
    return (isodd(swaps) ? -sign : sign)>0
end
@inline function rand!(k)
    k.random_state=k.random_state*UInt32(214013)+UInt32(2531011)
    return (k.random_state>>16)&UInt32(32767)
end
function bounds(points,scale)
    lo=ntuple(k->minimum(p->p[k],points),3)
    hi=ntuple(k->maximum(p->p[k],points),3)
    center=ntuple(k->(lo[k]+hi[k])*.5,3)
    return ntuple(k->(lo[k]-center[k])*scale+center[k],3),
           ntuple(k->(hi[k]-center[k])*scale+center[k],3)
end
function hilbert(points,count)
    order=collect(Int32,1:count)
    lo,hi=bounds(@view(points[1:count]),1.01)
    return HilbertIntervals.order!(order,points,lo,hi)
end
function connect!(k,t,s,pending)
    f=key(face(k,t,s));index=findfirst(c->c[1]==f,pending)
    if index===nothing
        push!(pending,(f,Int32(t),Int32(s)))
    else
        _,other,os=pending[index];deleteat!(pending,index)
        set_neighbor!(k,t,s,other)
        set_neighbor!(k,other,os,t)
    end
    return nothing
end
function Kernel(original;seed=1,factor=1e-12)
    points=NTuple{3,Float64}[Tuple(p) for p in original];count=length(points)
    4<=count<=typemax(Int32)-8 || throw(ArgumentError("native initial tetrahedralization: invalid point count"))
    all(p->all(isfinite,p),points) || throw(ArgumentError("native initial tetrahedralization: nonfinite input"))
    k=Kernel(points,Cell[],count,UInt32(seed),Int32[],Set{Int32}(),Int32[],Int32[],
        Tuple{NTuple{3,Int32},Int32,Int32}[],NTuple{3,Int32}[]);sizehint!(k.cells,10count)
    magnitude=ntuple(i->maximum(p->abs(p[i]),points),3)
    distance=sqrt(magnitude[1]^2+magnitude[2]^2+magnitude[3]^2)
    for i in eachindex(points)
        p=points[i]
        points[i]=ntuple(axis->p[axis]+distance*factor*Float64(rand!(k))/32767.,3)
    end
    lo,hi=bounds(points,1.3)
    corners=((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))
    append!(points,[ntuple(axis->corner[axis]==1 ? hi[axis] : lo[axis],3) for corner in corners])
    for row in ((8,3,4,2),(8,1,2,4),(2,7,8,3),(2,1,8,5),(5,2,6,8),(8,2,6,7))
        v=ntuple(i->Int32(count+row[i]),4)
        s=orient3(points[v[1]],points[v[2]],points[v[3]],points[v[4]])
        s<0 && (v=(v[2],v[1],v[3],v[4]))
        s==0 && throw(ArgumentError("native initial tetrahedralization: degenerate enclosing cube"))
        push!(k.cells,Cell(v,(0,0,0,0),false))
    end
    pending=Tuple{NTuple{3,Int32},Int32,Int32}[]
    for s in 1:4,t in 1:6
        connect!(k,t,s,pending)
    end
    return k
end
function walk(k,t,node)
    investigated=empty!(k.investigated);push!(investigated,t)
    queue=empty!(k.queue);position=1
    for _ in 1:100length(k.cells)
        t==0 && return Int32(0)
        minimum=0.;neighbor=0;count=0
        for s in 1:4
            v=value(k,face(k,t,s),k.points[node]);count+=v>=0
            if v<minimum
                other=k.cells[t].neighbors[s]
                if !(other in investigated)
                    neighbor=s;minimum=v
                else
                    push!(queue,other)
                end
            end
        end
        count==4 && inside(k,t,node) && return Int32(t)
        if neighbor!=0
            t=k.cells[t].neighbors[neighbor];push!(investigated,t)
        elseif position<=length(queue)
            t=queue[position];position+=1
        else
            return Int32(0)
        end
    end
    throw(ArgumentError("native initial tetrahedralization: walk did not terminate"))
end
@inline function mark!(k,t)
    if !k.cells[t].marked
        set_marked!(k,t,true);push!(k.touched,Int32(t))
    end
    return nothing
end
# The returned lists are the kernel's own and hold until the next call.
function cavity(k,start,node)
    cells=empty!(k.cavity_cells);boundary=empty!(k.cavity_boundary)
    stack=empty!(k.cavity_stack);push!(stack,(0,start,1))
    for t in k.touched
        set_marked!(k,t,false)
    end
    empty!(k.touched)
    while !isempty(stack)
        previous,t,first=pop!(stack)
        if first==1
            mark!(k,t);push!(cells,t)
        end
        for s in first:4
            other=k.cells[t].neighbors[s]
            if other==0
                push!(boundary,(face(k,t,s),Int32(s),other))
            elseif other==previous
                continue
            elseif !inside(k,other,node)
                push!(boundary,(face(k,t,s),Int32(s),other));mark!(k,other)
            elseif !k.cells[other].marked
                push!(stack,(previous,t,Int32(s+1)));push!(stack,(t,other,1));break
            end
        end
    end
    return cells,boundary
end
function repair!(k,cells,boundary,node)
    # Nearly every cavity is star-shaped: look before listing.
    sound=true
    for i in eachindex(boundary)
        orientation(k,boundary[i][1],k.points[node])<=0 && (sound=false;break)
    end
    sound && return true
    negatives=[i for i in eachindex(boundary) if orientation(k,boundary[i][1],k.points[node])<=0]
    containing=findfirst(t->all(s->orientation(k,face(k,t,s),k.points[node])>=0,1:4),cells)
    containing===nothing && return false
    root=cells[containing]
    while !isempty(negatives)
        for i in negatives
            bad_key=key(boundary[i][1]);index=findfirst(t->any(s->key(face(k,t,s))==bad_key,1:4),cells)
            index===nothing || deleteat!(cells,index)
        end
        root in cells || return false
        connected=Int32[root];stack=Int32[root]
        while !isempty(stack)
            t=pop!(stack)
            for other in k.cells[t].neighbors
                if other!=0 && other in cells && !(other in connected)
                    push!(connected,other);push!(stack,other)
                end
            end
        end
        if length(connected)!=length(cells)
            empty!(cells);append!(cells,connected)
        end
        empty!(boundary)
        for t in cells,s in 1:4
            f=face(k,t,s);index=findfirst(c->key(c[1])==key(f),boundary)
            if index===nothing
                push!(boundary,(f,Int32(s),k.cells[t].neighbors[s]))
            else
                deleteat!(boundary,index)
            end
        end
        negatives=[i for i in eachindex(boundary) if orientation(k,boundary[i][1],k.points[node])<=0]
    end
    return true
end
function random_cell!(k)
    while true
        t=Int(rand!(k)%UInt32(length(k.cells)))+1
        k.cells[t].vertices[1]!=0 && return Int32(t)
    end
end
function run!(k)
    choice=random_cell!(k)
    pending=Tuple{NTuple{3,Int32},Int32,Int32}[]
    for node in hilbert(k.points,k.count)
        k.cells[choice].vertices[1]==0 && (choice=random_cell!(k))
        seed=walk(k,choice,node)
        while seed==0
            choice=random_cell!(k);seed=walk(k,choice,node)
        end
        cells,boundary=cavity(k,seed,node)
        repair!(k,cells,boundary,node) || throw(ArgumentError("native initial tetrahedralization: invalid cavity"))
        choice=cells[1];empty!(pending)
        for i in eachindex(boundary)
            f,_,other=boundary[i]
            t=i<=length(cells) ? cells[i] : Int32(length(k.cells)+1)
            if t>length(k.cells)
                push!(k.cells,Cell((0,0,0,0),(0,0,0,0),false))
            end
            k.cells[t]=Cell((f...,node),(other,0,0,0),k.cells[t].marked)
            if other!=0
                os=findfirst(s->key(face(k,other,s))==key(f),1:4)
                os===nothing && throw(ArgumentError("native initial tetrahedralization: inconsistent cavity incidence"))
                set_neighbor!(k,other,os,t)
            end
            for s in 2:4
                connect!(k,t,s,pending)
            end
        end
        for i in length(boundary)+1:length(cells)
            c=k.cells[cells[i]];k.cells[cells[i]]=Cell((0,0,0,0),c.neighbors,c.marked)
        end
    end
    output=NTuple{4,Int32}[c.vertices for c in k.cells if c.vertices[1]!=0 && all(i->i<=k.count,c.vertices)]
    result=Matrix{Int32}(undef,4,length(output))
    for (column,cell) in enumerate(output),axis in 1:4
        result[axis,column]=cell[axis]
    end
    return result
end
end
