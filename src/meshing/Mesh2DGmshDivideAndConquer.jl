# `DocRecord::MakeMeshWithPoints` (DivideAndConquer.cpp): the divide-and-
# conquer Delaunay triangulation `meshGeneratorPeriodic` builds its initial
# mesh from, and the C runtime `rand()` that perturbs its points.
#
# Points are sorted by (h, v) with `comparePoints`, triangulated recursively
# and merged along their common tangents; each point keeps its neighbours in a
# circular doubly-linked list ordered by angle. Indices below are the C code's
# 0-based positions in the sorted array, so `(left + right) >> 1` and the
# `r2 < vr.begin` / `l2 > vl.end` tests read exactly as there.

# Gmsh 4.15.2's Windows build calls the CRT's `rand()`: the linear congruence
# `holdrand = holdrand * 214013 + 2531011`, returning bits 16..30. `srand` at
# the start of every `GenerateMesh` sets `holdrand` to `Mesh.RandomSeed`.
mutable struct _GmshCrtRand
    state::UInt32
end
_GmshCrtRand()=_GmshCrtRand(UInt32(1))
const _GMSH_RAND_MAX=32767.0
@inline function _gmsh_crt_rand!(r::_GmshCrtRand)
    r.state=r.state*UInt32(214013)+UInt32(2531011)
    return Int((r.state>>16)&0x7fff)
end

struct _GmshDocRecord
    h::Vector{Float64}
    v::Vector{Float64}
    data::Vector{Int}
    adjacent::Vector{Int32}
    # The DListRecord pool: point number, predecessor and successor records.
    point::Vector{Int32}
    prev::Vector{Int32}
    next::Vector{Int32}
end

@inline _doc_where(d::_GmshDocRecord,i)=(d.h[i+1],d.v[i+1])

@inline _doc_is_left_of(d::_GmshDocRecord,x,y,check)=
    Predicates.orient2(_doc_where(d,x),_doc_where(d,y),_doc_where(d,check))>0
@inline _doc_is_right_of(d::_GmshDocRecord,x,y,check)=_doc_is_left_of(d,y,x,check)

function _doc_predecessor(d::_GmshDocRecord,a,b)
    start=d.adjacent[a+1];p=start
    while true
        p==0 && return -1
        d.point[p]==b && return Int(d.point[d.prev[p]])
        p=d.prev[p]
        p==start && break
    end
    return -1
end

function _doc_successor(d::_GmshDocRecord,a,b)
    start=d.adjacent[a+1];p=start
    while true
        p==0 && return -1
        d.point[p]==b && return Int(d.point[d.next[p]])
        p=d.next[p]
        p==start && break
    end
    return -1
end

function _doc_fix_first!(d::_GmshDocRecord,x,f)
    p=d.adjacent[x+1]
    p==0 && return false
    copy=p
    while true
        if d.point[p]==f
            d.adjacent[x+1]=p
            return true
        end
        p=d.next[p]
        p==copy && return false
    end
end

@inline _doc_first(d::_GmshDocRecord,x)=Int(d.point[d.adjacent[x+1]])

# Qtest: 1 when k is NOT inside the circumcircle of (h, i, j).
function _doc_qtest(d::_GmshDocRecord,h,i,j,k)
    (h==i && h==j && h==k) && throw(ErrorException(
        "Identical points in triangulation: increase element size or Mesh.RandomFactor"))
    pa=_doc_where(d,h);pb=_doc_where(d,i);pc=_doc_where(d,j);pd=_doc_where(d,k)
    return Predicates.incircle(pa,pb,pc,pd)*Predicates.orient2(pa,pb,pc)<0
end

function _doc_new_record!(d::_GmshDocRecord,point)
    push!(d.point,Int32(point));push!(d.prev,0);push!(d.next,0)
    return Int32(length(d.point))
end

function _doc_dlist_insert!(d::_GmshDocRecord,center_point,new_point)
    newp=_doc_new_record!(d,new_point)
    head=d.adjacent[center_point+1]
    if head==0
        d.adjacent[center_point+1]=newp
        d.prev[newp]=newp;d.next[newp]=newp
        return true
    end
    if d.next[head]==head
        d.prev[head]=newp;d.next[head]=newp
        d.prev[newp]=head;d.next[newp]=head
        return true
    end
    p=head
    first=Int(d.point[p])
    ch,cv=_doc_where(d,center_point)
    fh,fv=_doc_where(d,first)
    alpha1=_gm87_atan2(fv-cv,fh-ch)
    nh,nv=_doc_where(d,new_point)
    beta=_gm87_atan2(nv-cv,nh-ch)-alpha1
    beta<=0 && (beta+=2.0*pi)
    while true
        s=d.next[p];sp=Int(d.point[s])
        sh,sv=_doc_where(d,sp)
        alpha=_gm87_atan2(sv-cv,sh-ch)-alpha1
        if alpha<=-1.e-15 || sp==first
            alpha+=2.0*pi
        elseif abs(alpha)<=1e-15 && _doc_is_right_of(d,center_point,first,sp)
            alpha+=2.0*pi
        end
        if alpha>=beta+1e-15
            d.next[newp]=d.next[p];d.next[p]=newp
            d.prev[newp]=p;d.prev[d.next[newp]]=newp
            return true
        elseif alpha>=beta-1e-15
            if _doc_is_right_of(d,center_point,sp,new_point)
                d.next[newp]=d.next[p];d.next[p]=newp
                d.prev[newp]=p;d.prev[d.next[newp]]=newp
            else
                d.next[newp]=d.next[d.next[p]];d.next[d.next[p]]=newp
                d.prev[newp]=d.next[p];d.prev[d.next[newp]]=newp
            end
            return true
        end
        p=d.next[p]
        p==head && break
    end
    return false
end

_doc_insert!(d::_GmshDocRecord,a,b)=
    _doc_dlist_insert!(d,a,b) & _doc_dlist_insert!(d,b,a)

function _doc_dlist_delete!(d::_GmshDocRecord,owner,old_point)
    head=d.adjacent[owner+1]
    head==0 && return false
    if d.next[head]==head
        if d.point[head]==old_point
            d.adjacent[owner+1]=0
            return true
        end
        return false
    end
    p=head
    while true
        if d.point[p]==old_point
            d.next[d.prev[p]]=d.next[p]
            d.prev[d.next[p]]=d.prev[p]
            p==head && (d.adjacent[owner+1]=d.next[p])
            return true
        end
        p=d.next[p]
        p==head && break
    end
    return false
end

_doc_delete!(d::_GmshDocRecord,a,b)=
    _doc_dlist_delete!(d,a,b) & _doc_dlist_delete!(d,b,a)

function _doc_lower_tangent(d::_GmshDocRecord,vl,vr)
    x=vl[2];y=vr[1]
    z=_doc_first(d,y)
    z1=_doc_first(d,x)
    z2=_doc_predecessor(d,x,z1)
    while true
        if _doc_is_right_of(d,x,y,z)
            temp=z;z=_doc_successor(d,z,y);y=temp
        elseif _doc_is_right_of(d,x,y,z2)
            temp=z2;z2=_doc_predecessor(d,z2,x);x=temp
        else
            return (x,y)
        end
    end
end

function _doc_upper_tangent(d::_GmshDocRecord,vl,vr)
    x=vl[2];y=vr[1]
    z=_doc_first(d,y)
    z1=_doc_first(d,x)
    z2=_doc_predecessor(d,y,z)
    while true
        if _doc_is_left_of(d,x,y,z2)
            temp=z2;z2=_doc_predecessor(d,z2,y);y=temp
        elseif _doc_is_left_of(d,x,y,z1)
            temp=z1;z1=_doc_successor(d,z1,x);x=temp
        else
            return (x,y)
        end
    end
end

function _doc_merge!(d::_GmshDocRecord,vl,vr)
    bt=_doc_lower_tangent(d,vl,vr)
    ut=_doc_upper_tangent(d,vl,vr)
    l=bt[1];r=bt[2]
    while l!=ut[1] || r!=ut[2]
        a=false;b=false
        _doc_insert!(d,l,r) || return false
        r1=_doc_predecessor(d,r,l)
        r1==-1 && return false
        if _doc_is_right_of(d,l,r,r1)
            a=true
        else
            out=false
            while !out
                r2=_doc_predecessor(d,r,r1)
                r2==-1 && return false
                if r2<vr[1]
                    out=true
                elseif _doc_qtest(d,l,r,r1,r2)
                    out=true
                else
                    _doc_delete!(d,r,r1) || return false
                    r1=r2
                    _doc_is_right_of(d,l,r,r1) && (out=a=true)
                end
            end
        end
        l1=_doc_successor(d,l,r)
        l1==-1 && return false
        if _doc_is_left_of(d,r,l,l1)
            b=true
        else
            out=false
            while !out
                l2=_doc_successor(d,l,l1)
                l2==-1 && return false
                if l2>vl[2]
                    out=true
                elseif _doc_qtest(d,r,l,l1,l2)
                    out=true
                else
                    _doc_delete!(d,l,l1) || return false
                    l1=l2
                    _doc_is_left_of(d,r,l,l1) && (out=b=true)
                end
            end
        end
        if a
            l=l1
        elseif b
            r=r1
        else
            _doc_qtest(d,l,r,r1,l1) ? (r=r1) : (l=l1)
        end
    end
    _doc_insert!(d,l,r) || return false
    _doc_fix_first!(d,ut[2],ut[1]) || return false
    _doc_fix_first!(d,bt[1],bt[2]) || return false
    return true
end

function _doc_recur!(d::_GmshDocRecord,left::Int,right::Int)
    n=right-left+1
    if n==2
        _doc_insert!(d,left,right)
        _doc_fix_first!(d,left,right)
        _doc_fix_first!(d,right,left)
    elseif n==3
        _doc_insert!(d,left,right)
        _doc_insert!(d,left,left+1)
        _doc_insert!(d,left+1,right)
        if _doc_is_right_of(d,left,right,left+1)
            _doc_fix_first!(d,left,left+1)
            _doc_fix_first!(d,left+1,right)
            _doc_fix_first!(d,right,left)
        else
            _doc_fix_first!(d,left,right)
            _doc_fix_first!(d,left+1,left)
            _doc_fix_first!(d,right,left+1)
        end
    elseif n>3
        m=(left+right)>>1
        _doc_merge!(d,_doc_recur!(d,left,m),_doc_recur!(d,m+1,right))
    end
    return (left,right)
end

function _doc_successor_on_hull(d::_GmshDocRecord)
    d.adjacent[1]==0 && return 0
    n=length(d.h)
    i=1;p=0
    p2=_doc_first(d,0)
    while p2!=0 && i<n
        i+=1
        temp=p2
        p2=_doc_successor(d,p2,p)
        p=temp
    end
    return i<=n ? i : -1
end

"""
    _gmsh_doc_triangulate(h, v, data)

`DocRecord::MakeMeshWithPoints` on the points `(h[i], v[i])` carrying
`data[i]`: returns the triangles as triples of `data` values, in the order
`ConvertDListToTriangles` creates them, or `nothing` when that conversion would
leave triangles unset (Gmsh then reads uninitialized slots).
"""
function _gmsh_doc_triangulate(h::Vector{Float64},v::Vector{Float64},data::Vector{Int})
    n=length(h)
    n<3 && return NTuple{3,Int}[]
    # qsort with comparePoints: by h, then by v. comparePoints never answers
    # "equal", so distinct points are totally ordered and any sort agrees.
    order=sortperm(1:n;lt=(i,j)->begin
        x=h[i]-h[j]
        x==0.0 ? (v[i]-v[j]<0.0) : (x<0.0)
    end)
    d=_GmshDocRecord(h[order],v[order],data[order],zeros(Int32,n),Int32[],Int32[],Int32[])
    _doc_recur!(d,0,n-1)
    any(==(0),d.adjacent) && throw(ErrorException("DocRecord: adjacent nullptrs found"))
    hull=_doc_successor_on_hull(d)
    expected=2*(n-1)-hull
    lists=Vector{Vector{Int}}(undef,n)
    for i in 0:n-1
        # ConvertDlistToArray walks predecessors from the list head.
        head=d.adjacent[i+1];p=head;list=Int[]
        while true
            push!(list,Int(d.point[p]))
            p=d.prev[p]
            p==head && break
        end
        push!(list,list[1])
        lists[i+1]=list
    end
    triangles=NTuple{3,Int}[]
    for i in 0:n-1
        t=lists[i+1]
        for j in 1:length(t)-1
            if t[j]>i && t[j+1]>i && _doc_is_right_of(d,i,t[j],t[j+1])
                push!(triangles,(d.data[i+1],d.data[t[j]+1],d.data[t[j+1]+1]))
            end
        end
    end
    length(triangles)==expected || return nothing
    return triangles
end
