# Points filed by the cells of a uniform grid, to find those near a place
# without a look at all of them.
struct _PointIndex{T}
    cell::Float64
    items::Dict{NTuple{3,Int64},Vector{Tuple{NTuple{3,Float64},T}}}
end
_PointIndex{T}(cell::Float64) where {T}=
    _PointIndex{T}(cell,Dict{NTuple{3,Int64},Vector{Tuple{NTuple{3,Float64},T}}}())
Base.:(==)(a::_PointIndex,b::_PointIndex)=a.cell==b.cell && a.items==b.items
Base.copy(index::_PointIndex{T}) where {T}=
    _PointIndex{T}(index.cell,Dict(place=>copy(found) for (place,found) in index.items))

# Cells for points that lie within `scale` of the origin, wide against the
# distances asked for and narrow against those between different points.
_point_index_cell(scale::Float64)=max(1e-5*scale,floatmin(Float64)*1e20)

_point_index_place(index::_PointIndex,p)=
    ntuple(k->floor(Int64,clamp(p[k]/index.cell,-9e18,9e18)),Val(3))

function _point_index_add!(index::_PointIndex{T},p::NTuple{3,Float64},value) where {T}
    push!(get!(Vector{Tuple{NTuple{3,Float64},T}},index.items,_point_index_place(index,p)),(p,value))
    return index
end

function _point_index_delete!(index::_PointIndex,p::NTuple{3,Float64},reach::Float64)
    lo=_point_index_place(index,p.-reach);hi=_point_index_place(index,p.+reach)
    for i in lo[1]:hi[1],j in lo[2]:hi[2],k in lo[3]:hi[3]
        found=get(index.items,(i,j,k),nothing)
        found===nothing || filter!(((q,_),)->maximum(abs,q.-p)>reach,found)
    end
    return index
end

# The points no further than `reach` from `p` along each axis, as `f(point,value)`.
function _point_index_near(f,index::_PointIndex,p::NTuple{3,Float64},reach::Float64)
    lo=_point_index_place(index,p.-reach);hi=_point_index_place(index,p.+reach)
    visit(found)=for (q,value) in found
        abs(q[1]-p[1])<=reach && abs(q[2]-p[2])<=reach && abs(q[3]-p[3])<=reach && f(q,value)
    end
    # a reach of many cells: the cells in use are fewer
    if prod(k->Float64(hi[k]-lo[k])+1,1:3)>length(index.items)
        foreach(visit,values(index.items))
        return nothing
    end
    for i in lo[1]:hi[1],j in lo[2]:hi[2],k in lo[3]:hi[3]
        found=get(index.items,(i,j,k),nothing)
        found===nothing || visit(found)
    end
    return nothing
end

# Boxes filed by all the cells of a uniform grid that they reach into, to find
# those around a place.
struct _BoxIndex
    lo::NTuple{3,Float64}
    width::NTuple{3,Float64}
    count::NTuple{3,Int}
    cells::Dict{NTuple{3,Int},Vector{Int}}
end

function _BoxIndex(boxes,reach::Float64)
    low=(Inf,Inf,Inf);high=(-Inf,-Inf,-Inf)
    for (a,b) in boxes;low=min.(low,a.-reach);high=max.(high,b.+reach);end
    lo,hi=low,high
    n=clamp(ceil(Int,cbrt(length(boxes))),1,64)
    count=ntuple(k->isfinite(hi[k]-lo[k]) && hi[k]>lo[k] ? n : 1,Val(3))
    width=ntuple(k->count[k]==1 ? Inf : (hi[k]-lo[k])/n,Val(3))
    index=_BoxIndex(lo,width,count,Dict{NTuple{3,Int},Vector{Int}}())
    for (i,(a,b)) in enumerate(boxes)
        p=_box_index_place(index,a.-reach);q=_box_index_place(index,b.+reach)
        for x in p[1]:q[1],y in p[2]:q[2],z in p[3]:q[3]
            push!(get!(Vector{Int},index.cells,(x,y,z)),i)
        end
    end
    return index
end

_box_index_place(index::_BoxIndex,p)=ntuple(Val(3)) do k
    index.count[k]==1 ? 1 : clamp(floor(Int,(p[k]-index.lo[k])/index.width[k])+1,1,index.count[k])
end

# The boxes that may hold `p`, in their order.
_box_index_at(index::_BoxIndex,p)=get(index.cells,_box_index_place(index,p),())

# Numbers places: `table(p)` is the first of `points` closer than `reach` to `p`,
# which is added if there is none.
struct _PlaceTable
    points::Vector{NTuple{3,Float64}}
    index::_PointIndex{Int}
    reach::Float64
end
_PlaceTable(scale::Float64,reach::Float64)=
    _PlaceTable(NTuple{3,Float64}[],_PointIndex{Int}(max(_point_index_cell(scale),2reach)),reach)
function (table::_PlaceTable)(p::NTuple{3,Float64})
    first=0
    _point_index_near(table.index,p,table.reach) do q,i
        d=p.-q
        (first==0 || i<first) && sqrt(sum(abs2,d))<table.reach && (first=i)
    end
    first==0 || return first
    push!(table.points,p)
    _point_index_add!(table.index,p,length(table.points))
    return length(table.points)
end
