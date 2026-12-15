# SPDX-FileCopyrightText: 1997-2025 C. Geuzaine, J.-F. Remacle
# SPDX-FileCopyrightText: Joachim Schoeberl (NETGEN)
# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT AND GPL-2.0-or-later AND LGPL-2.1-or-later
# Contains Gmsh 4.15.2 adaptations: src/mesh/meshGRegionNetgen.cpp (optimizeMeshGRegionNetgen,
# buildNetgenStructure, TransferVolumeMesh) and the NETGEN sources Gmsh 4.15.2 ships in
# contrib/Netgen (svn r469): nglib_gmsh.cpp Ng_OptimizeVolumeMesh; libsrc/meshing/meshfunc.cpp
# OptimizeVolume, RemoveIllegalElements; improve3.cpp CombineImprove, SplitImprove, SwapImprove,
# SwapImprove2; smoothing3.cpp ImproveMesh, PointFunction, PointFunction1, CalcTotalBad,
# WrongOrientation; meshtool.cpp CalcTetBadness(Grad); meshclass.cpp Compress, CalcLocalH,
# CalcSurfacesOfNode, LegalTet2, MarkIllegalElements, BuildBoundaryEdges; localh.cpp LocalH;
# findip.hpp FindInnerPoint; linalg/bfgs.cpp, linsearch.cpp BFGS and lines.
# Julia adaptation/changes: Tessella contributors, 2026.
# Licenses apply to their respective portions; see LICENSES/README.md.

# Gmsh's `optimize("Netgen")` hands each tetrahedral region to NETGEN: the region's
# boundary vertices (sorted by vertex number) and its volume vertices become NETGEN
# points, the boundary triangles its surface elements and the tetrahedra (turned to
# NETGEN's negative orientation) its volume elements. NETGEN then runs
# RemoveIllegalElements and OptimizeVolume ("cmdmustm", three times), which collapses
# edges, splits edges, swaps 3-2, 4-4, n-2(n-2) and 2-3 and moves every inner point by
# BFGS. Gmsh deletes the region's old vertices and tetrahedra and creates new ones from
# NETGEN's result. Everything below follows that code operation by operation, including
# NETGEN's element and point numbering (Compress moves the last element into each hole),
# its append-only node-to-element tables, its cached illegal flags and the arithmetic
# order of every floating-point expression, so the result equals Gmsh's.

const _NG_TETEDGES=((1,2),(1,3),(1,4),(2,3),(2,4),(3,4))
# Element::GetFace's gftetfacesa, 1-based.
const _NG_TETFACES=((2,3,4),(3,1,4),(1,2,4),(2,1,3))
const _NG_PI3MAP=((-1,2,1,1),(2,-1,0,0),(1,0,-1,0),(1,0,0,-1))
const _NG_PI4MAP=((-1,3,3,2),(3,-1,3,2),(3,3,-1,1),(2,2,1,-1))

const _NG_DELETED=0x01
const _NG_ILLEGAL=0x02
const _NG_VALID=0x04

const _NG_QUALITY=0
const _NG_REST=3
const _NG_LEGAL=4

const _NgPoint=NTuple{3,Float64}

struct _NgAbort <: Exception end

# NETGEN's TABLE<ElementIndex>: one row per point, filled in element order and only
# ever appended to. The initial fill is a CSR block; later appends go to a per-row
# linked list, so a row is read in the same insertion order without a vector per row.
mutable struct _NgTable
    start::Vector{Int32}
    count::Vector{Int32}
    data::Vector{Int32}
    head::Vector{Int32}
    tail::Vector{Int32}
    value::Vector{Int32}
    next::Vector{Int32}
end
_NgTable()=_NgTable(Int32[],Int32[],Int32[],Int32[],Int32[],Int32[],Int32[])

# Membership of point pairs (INDEX_2_HASHTABLE / INDEX_2_CLOSED_HASHTABLE uses here
# only test and set). Open addressing; key 0 is the empty slot.
mutable struct _NgPairSet
    keys::Vector{UInt64}
    mask::Int
    count::Int
end
_NgPairSet()=_NgPairSet(zeros(UInt64,16),15,0)

# LocalH: the octree of mesh-size boxes, as structure of arrays. GradingBox stores its
# centre and half size as float (hopt as double); every comparison and child box is
# computed from those rounded values.
mutable struct _NgLocalH
    mid::Vector{NTuple{3,Float32}}
    h2::Vector{Float32}
    hopt::Vector{Float64}
    child::Vector{Int32}
    grading::Float64
end

mutable struct _NgBfgsWork
    d::Vector{Float64}
    g::Vector{Float64}
    p::Vector{Float64}
    bs::Vector{Float64}
    xneu::Vector{Float64}
    y::Vector{Float64}
    s::Vector{Float64}
    x0::Vector{Float64}
    v::Vector{Float64}
    l::Matrix{Float64}
end
_NgBfgsWork()=_NgBfgsWork(zeros(3),zeros(3),zeros(3),zeros(3),zeros(3),zeros(3),zeros(3),
    zeros(3),zeros(3),zeros(3,3))

mutable struct _NgMesh
    points::Vector{_NgPoint}
    nb::Int32                       # points 1:nb are surface points, the rest inner points
    elements::Vector{NTuple{4,Int32}}
    flags::Vector{UInt8}
    triangles::Vector{NTuple{3,Int32}}
    edge_start::Vector{Int32}       # boundary edges (lo,hi), CSR over lo
    edge_hi::Vector{Int32}
    face_start::Vector{Int32}       # boundary faces (a<b<c), CSR over a
    face_b::Vector{Int32}
    face_c::Vector{Int32}
    localh::_NgLocalH
    table::_NgTable
    pairs::_NgPairSet
    errors::Vector{Float64}
    marks::BitVector
    flags2::BitVector
    list1::Vector{Int32}
    list2::Vector{Int32}
    errors2::Vector{Float64}
    faces::Vector{NTuple{3,Int32}}
    remap::Vector{Int32}
    bfgs::_NgBfgsWork
    inner_point_searches::Int
end

# ---------------------------------------------------------------- small helpers

@inline _ng_sub(a::_NgPoint,b::_NgPoint)=(a[1]-b[1],a[2]-b[2],a[3]-b[3])
@inline _ng_max2(a,b)=a>b ? a : b
# C++ sqrt of a negative number is NaN; Julia's throws.
@inline _ng_sqrt(x::Float64)=x<0 ? NaN : sqrt(x)
@inline _ng_min2(a,b)=a<b ? a : b
@inline _ng_center(a::_NgPoint,b::_NgPoint)=(0.5*(a[1]+b[1]),0.5*(a[2]+b[2]),0.5*(a[3]+b[3]))
@inline _ng_dist2(a::_NgPoint,b::_NgPoint)=(a[1]-b[1])*(a[1]-b[1])+(a[2]-b[2])*(a[2]-b[2])+
    (a[3]-b[3])*(a[3]-b[3])
@inline _ng_has(e::NTuple{4,Int32},p)=e[1]==p || e[2]==p || e[3]==p || e[4]==p
@inline _ng_inner(m::_NgMesh,p)=p>m.nb

@inline function _ng_det(c1,c2,c3)
    return c1[1]*(c2[2]*c3[3]-c2[3]*c3[2])+
           c1[2]*(c2[3]*c3[1]-c2[1]*c3[3])+
           c1[3]*(c2[1]*c3[2]-c2[2]*c3[1])
end

# meshtool.cpp CalcTetBadness with h <= 0 and opterrpow 2.
function _ng_tet_badness(p1::_NgPoint,p2::_NgPoint,p3::_NgPoint,p4::_NgPoint)
    v1=_ng_sub(p2,p1);v2=_ng_sub(p3,p1);v3=_ng_sub(p4,p1)
    vol=_ng_det(v1,v2,v3)*(-0.166666666666666)
    ll1=v1[1]*v1[1]+v1[2]*v1[2]+v1[3]*v1[3]
    ll2=v2[1]*v2[1]+v2[2]*v2[2]+v2[3]*v2[3]
    ll3=v3[1]*v3[1]+v3[2]*v3[2]+v3[3]*v3[3]
    ll4=_ng_dist2(p2,p3);ll5=_ng_dist2(p2,p4);ll6=_ng_dist2(p3,p4)
    ll=ll1+ll2+ll3+ll4+ll5+ll6
    l=sqrt(ll);lll=l*ll
    vol<=1e-24*lll && return 1e24
    err=0.0080187537*lll/vol
    return err*err
end

@inline function _ng_bad(m::_NgMesh,e::NTuple{4,Int32})
    P=m.points
    return _ng_tet_badness(P[e[1]],P[e[2]],P[e[3]],P[e[4]])
end

# meshtool.cpp CalcTetBadnessGrad, h = -1, opterrpow 2: badness and its gradient with
# respect to vertex `pi` (1..4).
function _ng_tet_badness_grad(q1::_NgPoint,q2::_NgPoint,q3::_NgPoint,q4::_NgPoint,pi::Int)
    if pi==2
        p1=q2;p2=q1;p3=q4;p4=q3
    elseif pi==3
        p1=q3;p2=q4;p3=q1;p4=q2
    elseif pi==4
        p1=q4;p2=q3;p3=q2;p4=q1
    else
        p1=q1;p2=q2;p3=q3;p4=q4
    end
    v1=_ng_sub(p2,p1);v2=_ng_sub(p3,p1);v3=_ng_sub(p4,p1)
    v4=_ng_sub(p3,p2);v5=_ng_sub(p4,p2);v6=_ng_sub(p4,p3)
    vol=_ng_det(v1,v2,v3)*(-0.166666666666666)
    # Cross(v5,v4) *= -1/6
    s6=-1.0/6.0
    gv=((v5[2]*v4[3]-v5[3]*v4[2])*s6,(v5[3]*v4[1]-v5[1]*v4[3])*s6,
        (v5[1]*v4[2]-v5[2]*v4[1])*s6)
    ll1=v1[1]*v1[1]+v1[2]*v1[2]+v1[3]*v1[3]
    ll2=v2[1]*v2[1]+v2[2]*v2[2]+v2[3]*v2[3]
    ll3=v3[1]*v3[1]+v3[2]*v3[2]+v3[3]*v3[3]
    ll4=v4[1]*v4[1]+v4[2]*v4[2]+v4[3]*v4[3]
    ll5=v5[1]*v5[1]+v5[2]*v5[2]+v5[3]*v5[3]
    ll6=v6[1]*v6[1]+v6[2]*v6[2]+v6[3]*v6[3]
    ll=ll1+ll2+ll3+ll4+ll5+ll6
    l=sqrt(ll);lll=l*ll
    vol<=1e-24*lll && return 1e24,(0.0,0.0,0.0)
    g1=_ng_sub(p1,p2);g2=_ng_sub(p1,p3);g3=_ng_sub(p1,p4)
    g1=(g1[1]*2,g1[2]*2,g1[3]*2);g2=(g2[1]*2,g2[2]*2,g2[3]*2);g3=(g3[1]*2,g3[2]*2,g3[3]*2)
    gll=(g1[1]+g2[1],g1[2]+g2[2],g1[3]+g2[3])
    gll=(gll[1]+g3[1],gll[2]+g3[2],gll[3]+g3[3])
    err=0.0080187537*lll/vol
    s=0.0080187537*1.5*l/vol
    gll=(gll[1]*s,gll[2]*s,gll[3]*s)
    t=-0.0080187537*lll/(vol*vol)
    gv=(gv[1]*t,gv[2]*t,gv[3]*t)
    ge=(gll[1]+gv[1],gll[2]+gv[2],gll[3]+gv[3])
    e2=2*err
    return err*err,(e2*ge[1],e2*ge[2],e2*ge[3])
end

@inline function _ng_wrong_orientation(m::_NgMesh,e::NTuple{4,Int32})
    P=m.points
    p1=P[e[1]]
    v1=_ng_sub(P[e[2]],p1);v2=_ng_sub(P[e[3]],p1);v3=_ng_sub(P[e[4]],p1)
    n=(v1[2]*v2[3]-v1[3]*v2[2],v1[3]*v2[1]-v1[1]*v2[3],v1[1]*v2[2]-v1[2]*v2[1])
    return n[1]*v3[1]+n[2]*v3[2]+n[3]*v3[3]>0
end

# ---------------------------------------------------------------- pair set

function _ng_pairs_reset!(s::_NgPairSet,n::Integer)
    size=16
    while size<2*n
        size<<=1
    end
    if length(s.keys)<size
        resize!(s.keys,size)
    else
        size=length(s.keys)
    end
    fill!(s.keys,UInt64(0));s.mask=size-1;s.count=0
    return s
end

# The initial edge estimate can be too small, especially for disconnected
# components. Keep an empty slot for the terminating probe in every table.
function _ng_pairs_grow!(s::_NgPairSet)
    old=s.keys
    s.keys=zeros(UInt64,2*length(old));s.mask=length(s.keys)-1;s.count=0
    for key in old
        key==0 || _ng_pairs_insert!(s,key)
    end
    return nothing
end

function _ng_pairs_insert!(s::_NgPairSet,key::UInt64)
    h=Int((key*0x9e3779b97f4a7c15)>>33)&s.mask
    keys=s.keys
    while true
        k=keys[h+1]
        k==key && return true
        if k==0
            keys[h+1]=key
            s.count+=1
            s.count>=length(keys)-length(keys)÷4 && _ng_pairs_grow!(s)
            return false
        end
        h=(h+1)&s.mask
    end
end

# Returns true when the pair was already present; inserts it otherwise.
@inline function _ng_pairs_test_set!(s::_NgPairSet,a::Int32,b::Int32)
    lo,hi=a<b ? (a,b) : (b,a)
    return _ng_pairs_insert!(s,(UInt64(UInt32(lo))<<32)|UInt64(UInt32(hi)))
end

# ---------------------------------------------------------------- table

function _ng_table_build!(t::_NgTable,m::_NgMesh,np::Int,skip_deleted::Bool)
    resize!(t.start,np);resize!(t.count,np);resize!(t.head,np);resize!(t.tail,np)
    fill!(t.count,Int32(0));fill!(t.head,Int32(0));fill!(t.tail,Int32(0))
    empty!(t.value);empty!(t.next)
    E=m.elements;F=m.flags
    for i in eachindex(E)
        skip_deleted && F[i]&_NG_DELETED!=0 && continue
        e=E[i]
        for j in 1:4
            t.count[e[j]]+=Int32(1)
        end
    end
    total=Int32(0)
    for p in 1:np
        t.start[p]=total+Int32(1);total+=t.count[p]
    end
    resize!(t.data,total)
    fill!(t.count,Int32(0))
    for i in eachindex(E)
        skip_deleted && F[i]&_NG_DELETED!=0 && continue
        e=E[i]
        for j in 1:4
            p=e[j];c=t.count[p]
            t.data[t.start[p]+c]=Int32(i);t.count[p]=c+Int32(1)
        end
    end
    return t
end

function _ng_table_add!(t::_NgTable,p::Integer,value::Integer)
    push!(t.value,Int32(value));push!(t.next,Int32(0))
    k=Int32(length(t.value))
    if t.tail[p]==0
        t.head[p]=k
    else
        t.next[t.tail[p]]=k
    end
    t.tail[p]=k
    return nothing
end

# Iteration state: (index into CSR, end of CSR, linked node).
@inline _ng_row(t::_NgTable,p)=(t.start[p],t.start[p]+t.count[p],t.head[p])
@inline function _ng_row_next(t::_NgTable,state)
    k,kend,x=state
    if k<kend
        return t.data[k],(k+Int32(1),kend,x)
    elseif x!=0
        return t.value[x],(k,kend,t.next[x])
    end
    return Int32(0),state
end

# ---------------------------------------------------------------- boundary lookups

function _ng_boundary_build!(m::_NgMesh)
    nb=Int(m.nb)
    # edges: collect (lo,hi) per lo, dedup
    es=zeros(Int32,nb+1);fs=zeros(Int32,nb+1)
    for t in m.triangles
        a,b,c=_ng_sort3(t)
        es[a]+=Int32(2);es[b]+=Int32(1)
        fs[a]+=Int32(1)
    end
    m.edge_start=_ng_prefix(es);m.face_start=_ng_prefix(fs)
    hi=zeros(Int32,m.edge_start[end]-1);fb=zeros(Int32,m.face_start[end]-1)
    fc=zeros(Int32,m.face_start[end]-1)
    ecount=zeros(Int32,nb);fcount=zeros(Int32,nb)
    for t in m.triangles
        a,b,c=_ng_sort3(t)
        hi[m.edge_start[a]+ecount[a]]=b;ecount[a]+=Int32(1)
        hi[m.edge_start[a]+ecount[a]]=c;ecount[a]+=Int32(1)
        hi[m.edge_start[b]+ecount[b]]=c;ecount[b]+=Int32(1)
        fb[m.face_start[a]+fcount[a]]=b;fc[m.face_start[a]+fcount[a]]=c;fcount[a]+=Int32(1)
    end
    m.edge_hi=hi;m.face_b=fb;m.face_c=fc
    return m
end

@inline function _ng_sort3(t)
    a,b,c=Int32(t[1]),Int32(t[2]),Int32(t[3])
    a>b && ((a,b)=(b,a))
    b>c && ((b,c)=(c,b))
    a>b && ((a,b)=(b,a))
    return a,b,c
end

function _ng_prefix(counts::Vector{Int32})
    start=similar(counts)
    total=Int32(1)
    for i in eachindex(counts)
        c=counts[i];start[i]=total;total+=c
    end
    start[end]=total
    return start
end

@inline function _ng_bedge(m::_NgMesh,a::Int32,b::Int32)
    lo,hi=a<b ? (a,b) : (b,a)
    (lo<1 || hi>m.nb) && return false
    for k in m.edge_start[lo]:m.edge_start[lo+1]-1
        m.edge_hi[k]==hi && return true
    end
    return false
end

@inline function _ng_bface(m::_NgMesh,x::Int32,y::Int32,z::Int32)
    a,b,c=_ng_sort3((x,y,z))
    (a<1 || c>m.nb) && return false
    for k in m.face_start[a]:m.face_start[a+1]-1
        m.face_b[k]==b && m.face_c[k]==c && return true
    end
    return false
end

# meshclass.cpp LegalTet2 with one face descriptor and no segments: every boundary
# point is a SURFACEPOINT, every other point an INNERPOINT.
function _ng_legal2(m::_NgMesh,e::NTuple{4,Int32})
    cnti=0
    for j in 1:4
        if _ng_inner(m,e[j])
            cnti+=1
            cnti>=2 && return true
        end
    end
    bf1=_ng_bface(m,e[2],e[3],e[4]);bf2=_ng_bface(m,e[3],e[1],e[4])
    bf3=_ng_bface(m,e[1],e[2],e[4]);bf4=_ng_bface(m,e[2],e[1],e[3])
    bface=(bf1,bf2,bf3,bf4)
    b12=_ng_bedge(m,e[1],e[2]);b13=_ng_bedge(m,e[1],e[3]);b14=_ng_bedge(m,e[1],e[4])
    b23=_ng_bedge(m,e[2],e[3]);b24=_ng_bedge(m,e[2],e[4]);b34=_ng_bedge(m,e[3],e[4])
    bedge=((false,b12,b13,b14),(b12,false,b23,b24),(b13,b23,false,b34),(b14,b24,b34,false))
    # two boundary faces and no (segment) edge between them
    for i in 1:3,j in i+1:4
        bface[i] && bface[j] && return false
    end
    # three boundary edges meeting in a surface point
    for i in 1:4
        _ng_inner(m,e[i]) && continue
        alledges=true
        for j in 1:4
            if j!=i && !bedge[i][j]
                alledges=false;break
            end
        end
        alledges && return false
    end
    for fnr in 1:4
        bface[fnr] && continue
        for i in 1:4
            i==fnr && continue
            _ng_inner(m,e[i]) && continue
            q1=_NG_PI3MAP[i][fnr]+1;q2=_NG_PI4MAP[i][fnr]+1
            bedge[i][q1] && bedge[i][q2] && return false
        end
    end
    return true
end

# Mesh::LegalTet on a stored element: the cached flag when valid.
function _ng_legal!(m::_NgMesh,i::Integer)
    f=m.flags[i]
    f&_NG_VALID!=0 && return f&_NG_ILLEGAL==0
    legal=_ng_legal2(m,m.elements[i])
    m.flags[i]=(f&~(_NG_ILLEGAL|_NG_VALID))|_NG_VALID|(legal ? 0x00 : _NG_ILLEGAL)
    return legal
end

@inline _ng_invalidate!(m::_NgMesh,i)=(m.flags[i]&=~_NG_VALID;nothing)

function _ng_mark_illegal!(m::_NgMesh)
    cnt=0
    for i in eachindex(m.elements)
        _ng_legal!(m,i)
        m.flags[i]&_NG_ILLEGAL!=0 && (cnt+=1)
    end
    return cnt
end

# meshclass.cpp Compress: deleted elements are replaced by the last element, unused
# points are dropped and the rest renumbered in order. Surface points stay 1:nb.
function _ng_compress!(m::_NgMesh)
    E=m.elements;F=m.flags
    i=1
    while i<=length(E)
        if E[i][1]<=0 || F[i]&_NG_DELETED!=0
            E[i]=E[end];F[i]=F[end]
            pop!(E);pop!(F)
        else
            i+=1
        end
    end
    np=length(m.points)
    used=m.flags2;resize!(used,np);fill!(used,false)
    for k in 1:Int(m.nb)
        used[k]=true
    end
    for e in E,j in 1:4
        used[e[j]]=true
    end
    remap=m.remap;resize!(remap,np)
    n=0
    for p in 1:np
        if used[p]
            n+=1;remap[p]=Int32(n);m.points[n]=m.points[p]
        else
            remap[p]=Int32(-1)
        end
    end
    resize!(m.points,n)
    for k in eachindex(E)
        e=E[k]
        E[k]=(remap[e[1]],remap[e[2]],remap[e[3]],remap[e[4]])
    end
    return m
end

# ---------------------------------------------------------------- LocalH

function _ng_localh(pmin::_NgPoint,pmax::_NgPoint,grading::Float64)
    val=0.0879
    x1=ntuple(i->(1+val*i)*pmin[i]-val*i*pmax[i],3)
    x2=ntuple(i->1.1*pmax[i]-0.1*pmin[i],3)
    hmax=x2[1]-x1[1]
    for i in 2:3
        x2[i]-x1[i]>hmax && (hmax=x2[i]-x1[i])
    end
    x2=(x1[1]+hmax,x1[2]+hmax,x1[3]+hmax)
    h=_NgLocalH(NTuple{3,Float32}[],Float32[],Float64[],Int32[],grading)
    _ng_localh_box!(h,x1,x2)
    return h
end

function _ng_localh_box!(h::_NgLocalH,x1,x2)
    h2=Float32(0.5*(x2[1]-x1[1]))
    push!(h.mid,(Float32(0.5*(x1[1]+x2[1])),Float32(0.5*(x1[2]+x2[2])),
                 Float32(0.5*(x1[3]+x2[3]))))
    push!(h.h2,h2);push!(h.hopt,Float64(2*h2))
    for _ in 1:8
        push!(h.child,Int32(0))
    end
    return Int32(length(h.h2))
end

@inline function _ng_childnr(mid::NTuple{3,Float32},p::_NgPoint)
    c=0
    p[1]>mid[1] && (c+=1)
    p[2]>mid[2] && (c+=2)
    p[3]>mid[3] && (c+=4)
    return c
end

function _ng_localh_get(h::_NgLocalH,p::_NgPoint)
    box=Int32(1)
    while true
        c=_ng_childnr(h.mid[box],p)
        child=h.child[8*(box-1)+c+1]
        child==0 && return h.hopt[box]
        box=child
    end
end

function _ng_localh_set!(h::_NgLocalH,p::_NgPoint,hh::Float64)
    rm=h.mid[1];rh=h.h2[1]
    (abs(p[1]-Float64(rm[1]))>rh || abs(p[2]-Float64(rm[2]))>rh ||
        abs(p[3]-Float64(rm[3]))>rh) && return nothing
    _ng_localh_get(h,p)<=1.2*hh && return nothing
    box=Int32(1);nbox=Int32(1)
    while nbox!=0
        box=nbox
        c=_ng_childnr(h.mid[box],p)
        nbox=h.child[8*(box-1)+c+1]
    end
    while 2*h.h2[box]>hh
        mid=h.mid[box]
        c=_ng_childnr(mid,p)
        h2=Float64(h.h2[box])
        if c&1!=0
            a1=Float64(mid[1]);a2=a1+h2
        else
            a2=Float64(mid[1]);a1=a2-h2
        end
        if c&2!=0
            b1=Float64(mid[2]);b2=b1+h2
        else
            b2=Float64(mid[2]);b1=b2-h2
        end
        if c&4!=0
            c1=Float64(mid[3]);c2=c1+h2
        else
            c2=Float64(mid[3]);c1=c2-h2
        end
        nb=_ng_localh_box!(h,(a1,b1,c1),(a2,b2,c2))
        h.child[8*(box-1)+c+1]=nb
        box=nb
    end
    h.hopt[box]=hh
    hbox=Float64(2*h.h2[box])
    hnp=hh+h.grading*hbox
    _ng_localh_set!(h,(p[1]+hbox,p[2],p[3]),hnp)
    _ng_localh_set!(h,(p[1]-hbox,p[2],p[3]),hnp)
    _ng_localh_set!(h,(p[1],p[2]+hbox,p[3]),hnp)
    _ng_localh_set!(h,(p[1],p[2]-hbox,p[3]),hnp)
    _ng_localh_set!(h,(p[1],p[2],p[3]+hbox),hnp)
    _ng_localh_set!(h,(p[1],p[2],p[3]-hbox),hnp)
    return nothing
end

# Mesh::CalcLocalH(grading) on a mesh without a size tree: GetBox over all points,
# SetLocalH's cube, then the largest edge of every surface triangle at its centroid.
function _ng_calc_localh!(m::_NgMesh,grading::Float64)
    pmin=(1e10,1e10,1e10);pmax=(-1e10,-1e10,-1e10)
    for p in m.points
        x1=p[1]<pmin[1] ? p[1] : pmin[1];y1=p[2]<pmin[2] ? p[2] : pmin[2]
        z1=p[3]<pmin[3] ? p[3] : pmin[3]
        x2=p[1]>pmax[1] ? p[1] : pmax[1];y2=p[2]>pmax[2] ? p[2] : pmax[2]
        z2=p[3]>pmax[3] ? p[3] : pmax[3]
        pmin=(x1,y1,z1);pmax=(x2,y2,z2)
    end
    if isempty(m.points) || pmin[1]>0.5e10
        pmin=pmax=(0.0,0.0,0.0)
    end
    c=_ng_center(pmin,pmax)
    d=pmax[1]-pmin[1];dy=pmax[2]-pmin[2];dz=pmax[3]-pmin[3]
    d=d>dy ? (d>dz ? d : dz) : (dy>dz ? dy : dz)
    d/=2
    m.localh=_ng_localh((c[1]-d,c[2]-d,c[3]-d),(c[1]+d,c[2]+d,c[3]+d),grading)
    P=m.points
    for t in m.triangles
        hel=-1.0
        for j in 1:3
            hedge=sqrt(_ng_dist2(P[t[j]],P[t[j%3+1]]))
            hedge>hel && (hel=hedge)
        end
        if hel>0
            p1=P[t[1]];p2=P[t[2]];p3=P[t[3]]
            ctr=(1.0/3.0*(p1[1]+p2[1]+p3[1]),1.0/3.0*(p1[2]+p2[2]+p3[2]),
                 1.0/3.0*(p1[3]+p2[3]+p3[3]))
            _ng_localh_set!(m.localh,ctr,hel)
        end
    end
    return m
end

@inline function _ng_geth(m::_NgMesh,p::_NgPoint)
    hl=_ng_localh_get(m.localh,p)
    return hl<1e10 ? hl : 1e10
end

# ---------------------------------------------------------------- minimisation

# PointFunction + Opti3FreeMinFunction: the badness of the tetrahedra around `point`
# with that point at sp + x.
mutable struct _NgFreeMin
    mesh::_NgMesh
    start::Vector{Int32}
    data::Vector{Int32}
    point::Int32
    sp::_NgPoint
    h::Float64
end

# PointFunction1: tetrahedra over `faces` (I1, I3, I2) and the free point x, h = -1.
mutable struct _NgFaceMin
    mesh::_NgMesh
    h::Float64
    hx::Vector{Float64}
end

@inline function _ng_point_of(F::_NgFreeMin,q::Int32,pp::_NgPoint)
    return q==F.point ? pp : F.mesh.points[q]
end

function _ng_func(F::_NgFreeMin,x::Vector{Float64})
    sp=F.sp
    pp=(sp[1]+x[1],sp[2]+x[2],sp[3]+x[3])
    badness=0.0
    E=F.mesh.elements
    for k in F.start[F.point]:F.start[F.point+1]-1
        e=E[F.data[k]]
        badness+=_ng_tet_badness(_ng_point_of(F,e[1],pp),_ng_point_of(F,e[2],pp),
            _ng_point_of(F,e[3],pp),_ng_point_of(F,e[4],pp))
    end
    return badness
end

function _ng_value_grad(F::_NgFreeMin,pp::_NgPoint)
    f=0.0;g1=0.0;g2=0.0;g3=0.0
    E=F.mesh.elements
    for k in F.start[F.point]:F.start[F.point+1]-1
        e=E[F.data[k]]
        for j in 1:4
            if e[j]==F.point
                b,g=_ng_tet_badness_grad(_ng_point_of(F,e[1],pp),_ng_point_of(F,e[2],pp),
                    _ng_point_of(F,e[3],pp),_ng_point_of(F,e[4],pp),j)
                f+=b
                g1+=g[1];g2+=g[2];g3+=g[3]
            end
        end
    end
    return f,(g1,g2,g3)
end

function _ng_funcgrad!(F::_NgFreeMin,x::Vector{Float64},g::Vector{Float64})
    sp=F.sp
    f,gr=_ng_value_grad(F,(sp[1]+x[1],sp[2]+x[2],sp[3]+x[3]))
    g[1]=gr[1];g[2]=gr[2];g[3]=gr[3]
    return f
end

function _ng_funcderiv(F::_NgFreeMin,x::Vector{Float64},dir::Vector{Float64})
    sp=F.sp
    f,gr=_ng_value_grad(F,(sp[1]+x[1],sp[2]+x[2],sp[3]+x[3]))
    deriv=0.0
    deriv+=dir[1]*gr[1];deriv+=dir[2]*gr[2];deriv+=dir[3]*gr[3]
    return f,deriv
end

_ng_gradstop(F::_NgFreeMin,x::Vector{Float64})=1e-3*_ng_func(F,x)/F.h

function _ng_func(F::_NgFaceMin,x::Vector{Float64})
    pp=(x[1],x[2],x[3])
    badness=0.0
    P=F.mesh.points
    for f in F.mesh.faces
        badness+=_ng_tet_badness(P[f[1]],P[f[3]],P[f[2]],pp)
    end
    return badness
end

function _ng_funcgrad!(F::_NgFaceMin,x::Vector{Float64},g::Vector{Float64})
    hx=F.hx;eps=1e-6
    hx[1]=x[1];hx[2]=x[2];hx[3]=x[3]
    for i in 1:3
        hx[i]=x[i]+eps*F.h
        fr=_ng_func(F,hx)
        hx[i]=x[i]-eps*F.h
        fl=_ng_func(F,hx)
        hx[i]=x[i]
        g[i]=(fr-fl)/(2*eps*F.h)
    end
    return _ng_func(F,x)
end

function _ng_funcderiv(F::_NgFaceMin,x::Vector{Float64},dir::Vector{Float64})
    hx=F.hx;eps=1e-6;h=F.h
    s=0.0
    s+=dir[1]*dir[1];s+=dir[2]*dir[2];s+=dir[3]*dir[3]
    dirlen=sqrt(s)
    dirlen<1e-14 && return _ng_func(F,x),0.0
    a=eps*h/dirlen
    for i in 1:3
        hx[i]=1*x[i]
    end
    for i in 1:3
        hx[i]+=a*dir[i]
    end
    fr=_ng_func(F,hx)
    b=-eps*h/dirlen
    for i in 1:3
        hx[i]=1*x[i]
    end
    for i in 1:3
        hx[i]+=b*dir[i]
    end
    fl=_ng_func(F,hx)
    deriv=(fr-fl)/(2*eps*h)*dirlen
    return _ng_func(F,x),deriv
end

function _ng_gradstop(F::_NgFaceMin,x::Vector{Float64})
    f=_ng_func(F,x)
    return 1e-8*f*f
end

@inline function _ng_dot(a::Vector{Float64},b::Vector{Float64})
    s=0.0
    for i in 1:3
        s+=a[i]*b[i]
    end
    return s
end

function _ng_solve_ldlt!(l,d,g,p)
    n=3
    for i in 1:n
        p[i]=g[i]
    end
    for i in 1:n
        val=0.0
        for j in 1:i-1
            val+=p[j]*l[i,j]
        end
        p[i]-=val
    end
    for i in 1:n
        p[i]/=d[i]
    end
    for i in n:-1:1
        val=0.0
        for j in i+1:n
            val+=p[j]*l[j,i]
        end
        p[i]-=val
    end
    return p
end

function _ng_mult_ldlt!(l,d,g,p)
    n=3
    for i in 1:n
        p[i]=g[i]
    end
    for i in 1:n
        val=0.0
        for j in i:n
            val+=p[j]*l[j,i]
        end
        p[i]=val
    end
    for i in 1:n
        p[i]*=d[i]
    end
    for i in n:-1:1
        val=0.0
        for j in 1:i
            val+=p[j]*l[i,j]
        end
        p[i]=val
    end
    return p
end

function _ng_ldlt_update!(l,d,a,u,v)
    n=3
    told=1.0
    for i in 1:n
        v[i]=u[i]
    end
    for j in 1:n
        t=told+a*(v[j]*v[j])/d[j]
        t<=0 && return 1
        xi=a*v[j]/(d[j]*t)
        d[j]*=t/told
        for i in j+1:n
            v[i]-=v[j]*l[i,j]
            l[i,j]+=xi*v[i]
        end
        told=t
    end
    return 0
end

# linsearch.cpp `lines`; returns (f, ifail). xneu and g are outputs.
function _ng_lines!(F,x,xneu,p,f,g,maxit,alphahat,fmin,mu1,sigma,xi1,xi2,tau,tau1,tau2)
    eps0=1e-15
    alpha1=0.0;alpha2=1e50
    phi0=f;phi1=f
    phi0prime=_ng_dot(g,p)
    phi0prime>0 && return f,1,false
    ifail=1
    phi1prime=phi0prime
    flag=true
    it=0
    while true
        it+=1
        it-1<=maxit || break
        for i in 1:3
            xneu[i]=1*x[i]+alphahat*p[i]
        end
        f,phihatprime=_ng_funcderiv(F,xneu,p)
        if f<fmin
            ifail=-1;break
        end
        if alpha2-alpha1<eps0*alpha2
            ifail=0;break
        end
        if f-phi0>mu1*alphahat*phi1prime+eps0*abs(phi0)
            flag=false
            alpha2=alphahat
            c=(f-phi1-phi1prime*(alphahat-alpha1))/((alphahat-alpha1)*(alphahat-alpha1))
            alphahat=alpha1-0.5*phi1prime/c
            if alphahat>alpha2
                q=phi1prime-mu1*phi0prime
                alphahat=alpha1+1/(4*c)*((sigma+mu1)*phi0prime-2*phi1prime+
                    _ng_sqrt(q*q-4*(phi1-phi0-mu1*alpha1*phi0prime)*c))
            end
            alphahat=_ng_max2(alphahat,alpha1+tau*(alpha2-alpha1))
            alphahat=_ng_min2(alphahat,alpha2-tau*(alpha2-alpha1))
        else
            # the second FuncDeriv at xneu repeats the first exactly
            if phihatprime<sigma*phi0prime*(1+eps0)
                alphaincr=phi1prime<phihatprime ?
                    (alphahat-alpha1)*phihatprime/(phi1prime-phihatprime) : 1e99
                if flag
                    alphaincr=_ng_max2(alphaincr,xi1*(alphahat-alpha1))
                    alphaincr=_ng_min2(alphaincr,xi2*(alphahat-alpha1))
                else
                    alphaincr=_ng_max2(alphaincr,tau1*(alpha2-alphahat))
                    alphaincr=_ng_min2(alphaincr,tau2*(alpha2-alphahat))
                end
                alpha1=alphahat
                alphahat+=alphaincr
                phi1=f
                phi1prime=phihatprime
            else
                ifail=0;break
            end
        end
    end
    _ng_funcgrad!(F,xneu,g)
    return f,ifail,true
end

# bfgs.cpp BFGS (eps = 1e-8) for n = 3, typx and typf scalar.
function _ng_bfgs!(F,W::_NgBfgsWork,x::Vector{Float64},maxit_linsearch::Int,maxit_bfgs::Int,
                   typx::Float64,typf::Float64)
    n=3;eps=1e-8
    d=W.d;g=W.g;p=W.p;bs=W.bs;xneu=W.xneu;y=W.y;s=W.s;x0=W.x0;l=W.l
    mu1=0.1;sigma=0.1;xi1=1.0;xi2=10.0;tau=0.1;tau1=0.1;tau2=0.6
    fmin=-1e5;tauf=0.1
    ifail=0
    fill!(l,0.0)
    for i in 1:n
        l[i,i]=1
    end
    f=_ng_funcgrad!(F,x,g)
    f0=f
    for i in 1:n
        x0[i]=x[i]
    end
    it=0
    while true
        if it%(5*n)==0
            for i in 1:n
                d[i]=typf/(typx*typx)
            end
            for i in 2:n,j in 1:i-1
                l[i,j]=0
            end
        end
        it+=1
        if it>maxit_bfgs
            ifail=2;break
        end
        _ng_solve_ldlt!(l,d,g,p)
        for i in 1:n
            p[i]*=-1
        end
        for i in 1:n
            y[i]=g[i]
        end
        fold=f
        f,ifail,ran=_ng_lines!(F,x,xneu,p,f,g,maxit_linsearch,1.0,fmin,mu1,sigma,xi1,xi2,
            tau,tau1,tau2)
        # An early return of `lines` leaves xneu as it was (NETGEN does the same).
        for i in 1:n
            s[i]=1*xneu[i]+(-1)*x[i]
        end
        for i in 1:n
            y[i]*=-1
        end
        for i in 1:n
            y[i]+=1*g[i]
        end
        for i in 1:n
            x[i]=xneu[i]
        end
        _ng_mult_ldlt!(l,d,s,bs)
        a1=_ng_dot(y,s)
        a2=_ng_dot(s,bs)
        if a1>0 && a2>0
            if _ng_ldlt_update!(l,d,1/a1,y,W.v)!=0
                ifail=1;break
            end
            if _ng_ldlt_update!(l,d,-1/a2,bs,W.v)!=0
                ifail=1;break
            end
        end
        hd=eps*_ng_max2(typf,abs(f))
        a1crit=true
        for i in 1:n
            if abs(g[i])*_ng_max2(typx,abs(x[i]))>hd
                a1crit=false
            end
        end
        a3acrit=fold-f<=tauf*_ng_max2(typf,abs(f))
        gn=0.0
        for i in 1:n
            gn+=g[i]*g[i]
        end
        sqrt(gn)<_ng_gradstop(F,x) && break
        (!a1crit || !a3acrit) || break
    end
    if f0<f || ifail==1
        f=f0
        for i in 1:n
            x[i]=x0[i]
        end
    end
    return f
end

# ---------------------------------------------------------------- FindInnerPoint

function _ng_find_inner_point(P::Vector{_NgPoint},faces::Vector{NTuple{3,Int32}})
    nf=length(faces)
    a=Vector{_NgPoint}(undef,nf+4);c=Vector{Float64}(undef,nf+4)
    for i in 1:nf
        f=faces[i];p1=P[f[1]]
        u=_ng_sub(P[f[2]],p1);w=_ng_sub(P[f[3]],p1)
        n=(u[2]*w[3]-u[3]*w[2],u[3]*w[1]-u[1]*w[3],u[1]*w[2]-u[2]*w[1])
        len=sqrt(n[1]*n[1]+n[2]*n[2]+n[3]*n[3])
        len!=0 && (n=(n[1]/len,n[2]/len,n[3]/len))
        a[i]=n
        c[i]=-(n[1]*p1[1]+n[2]*p1[2]+n[3]*p1[3])
    end
    cx=0.0;cy=0.0;cz=0.0
    for f in faces,j in 1:3
        q=P[f[j]];cx+=q[1];cy+=q[2];cz+=q[3]
    end
    den=3*nf
    cx/=den;cy/=den;cz/=den
    hmax=0.0
    for f in faces,j in 1:3
        hi=sqrt(_ng_dist2(P[f[j]],P[f[j%3+1]]))
        hi>hmax && (hmax=hi)
    end
    a[nf+1]=(1.0,0.0,0.0);c[nf+1]=-cx-hmax
    a[nf+2]=(0.0,1.0,0.0);c[nf+2]=-cy-hmax
    a[nf+3]=(0.0,0.0,1.0);c[nf+3]=-cz-hmax
    a[nf+4]=(-1.0,-1.0,-1.0);c[nf+4]=cx+cy+cz-3*hmax
    act=[0,nf,nf+1,nf+2,nf+3]
    sol=[0,0,0,0]
    x=(0.0,0.0,0.0);f=1e99
    while true
        f=1e99
        act1=[0,0,0,0]
        for j in 0:4
            k=0
            for hk in 0:3
                hk==j && (k+=1)
                act1[hk+1]=act[k+1]
                k+=1
            end
            A=a[act1[1]+1]
            m=zeros(3,3);rs=zeros(3)
            for k in 0:2
                B=a[act1[k+2]+1]
                m[k+1,1]=A[1]-B[1];m[k+1,2]=A[2]-B[2];m[k+1,3]=A[3]-B[3]
                rs[k+1]=c[act1[k+2]+1]-c[act1[1]+1]
            end
            det=m[1,1]*m[2,2]*m[3,3]+m[2,1]*m[3,2]*m[1,3]+m[3,1]*m[1,2]*m[2,3]-
                m[1,1]*m[3,2]*m[2,3]-m[2,1]*m[1,2]*m[3,3]-m[3,1]*m[2,2]*m[1,3]
            if abs(det)>1e-10
                idet=1.0/det
                inv=zeros(3,3)
                inv[1,1]=idet*(m[2,2]*m[3,3]-m[2,3]*m[3,2])
                inv[2,1]=-idet*(m[2,1]*m[3,3]-m[2,3]*m[3,1])
                inv[3,1]=idet*(m[2,1]*m[3,2]-m[2,2]*m[3,1])
                inv[1,2]=-idet*(m[1,2]*m[3,3]-m[1,3]*m[3,2])
                inv[2,2]=idet*(m[1,1]*m[3,3]-m[1,3]*m[3,1])
                inv[3,2]=-idet*(m[1,1]*m[3,2]-m[1,2]*m[3,1])
                inv[1,3]=idet*(m[1,2]*m[2,3]-m[1,3]*m[2,2])
                inv[2,3]=-idet*(m[1,1]*m[2,3]-m[1,3]*m[2,1])
                inv[3,3]=idet*(m[1,1]*m[2,2]-m[1,2]*m[2,1])
                xm=ntuple(r->begin
                        v=0.0
                        for q in 1:3
                            v+=inv[r,q]*rs[q]
                        end
                        v
                    end,3)
                fmax=-1e10
                for k in 0:4
                    q=a[act[k+1]+1]
                    hd=xm[1]*q[1]+xm[2]*q[2]+xm[3]*q[3]+c[act[k+1]+1]
                    hd>fmax && (fmax=hd)
                end
                if fmax<f
                    f=fmax;x=xm
                    for k in 1:4
                        sol[k]=act1[k]
                    end
                end
            end
        end
        for j in 1:4
            act[j]=sol[j]
        end
        found=false
        maxval=f
        for j in 0:nf-1
            q=a[j+1]
            val=x[1]*q[1]+x[2]*q[2]+x[3]*q[3]+c[j+1]
            if val>maxval+hmax*1e-6
                found=true;maxval=val;act[5]=j
            end
        end
        found || break
    end
    return f<-1e-5*hmax,x
end

# ---------------------------------------------------------------- CombineImprove

function _ng_combine!(m::_NgMesh)
    E=m.elements;F=m.flags;P=m.points
    np=length(P);ne=length(E)
    elerrs=m.errors;resize!(elerrs,ne)
    for i in 1:ne
        elerrs[i]=_ng_bad(m,E[i])
    end
    T=_ng_table_build!(m.table,m,np,true)
    _ng_pairs_reset!(m.pairs,ne+ne÷2+8)
    hasone=m.list1;hasboth=m.list2;oneperr=m.errors2
    for ei in 1:ne
        for j in 1:6
            elemi=E[ei]
            F[ei]&_NG_DELETED!=0 && continue
            pi1=elemi[_NG_TETEDGES[j][1]];pi2=elemi[_NG_TETEDGES[j][2]]
            pi2<pi1 && ((pi1,pi2)=(pi2,pi1))
            # A collapse requires at least one inner point. Both the point
            # order and the set of boundary points are fixed during this pass.
            _ng_inner(m,pi2) || continue
            _ng_pairs_test_set!(m.pairs,pi1,pi2) && continue
            empty!(hasone);empty!(hasboth)
            state=_ng_row(T,pi1)
            while true
                idx,state=_ng_row_next(T,state)
                idx==0 && break
                F[idx]&_NG_DELETED!=0 && continue
                if _ng_has(E[idx],pi2)
                    push!(hasboth,idx)
                else
                    push!(hasone,idx)
                end
            end
            state=_ng_row(T,pi2)
            while true
                idx,state=_ng_row_next(T,state)
                idx==0 && break
                F[idx]&_NG_DELETED!=0 && continue
                _ng_has(E[idx],pi1) || push!(hasone,idx)
            end
            bad1=0.0
            for k in hasone
                bad1+=elerrs[k]
            end
            for k in hasboth
                bad1+=elerrs[k]
            end
            p1=P[pi1];p2=P[pi2]
            pnew=_ng_inner(m,pi1) ? _ng_center(p1,p2) : p1
            P[pi1]=pnew;P[pi2]=pnew
            resize!(oneperr,length(hasone))
            bad2=0.0
            for k in eachindex(hasone)
                err=_ng_bad(m,E[hasone[k]])
                bad2+=err;oneperr[k]=err
            end
            P[pi1]=p1;P[pi2]=p2
            if !_ng_inner(m,pi1)
                for k in eachindex(hasone)
                    idx=hasone[k];e=E[idx]
                    l=0
                    for q in 1:4
                        if e[q]==pi2
                            l=q;break
                        end
                    end
                    l!=0 && (E[idx]=Base.setindex(e,pi1,l))
                    _ng_invalidate!(m,idx)
                    _ng_legal!(m,idx) || (bad2+=1e4)
                    if l!=0
                        _ng_invalidate!(m,idx)
                        E[idx]=e
                    end
                end
            end
            if bad2/length(hasone)<bad1/(length(hasone)+length(hasboth))
                P[pi1]=pnew
                state=_ng_row(T,pi2)
                while true
                    idx,state=_ng_row_next(T,state)
                    idx==0 && break
                    F[idx]&_NG_DELETED!=0 && continue
                    _ng_table_add!(T,pi1,idx)
                    e=E[idx]
                    E[idx]=(e[1]==pi2 ? pi1 : e[1],e[2]==pi2 ? pi1 : e[2],
                            e[3]==pi2 ? pi1 : e[3],e[4]==pi2 ? pi1 : e[4])
                    _ng_invalidate!(m,idx)
                    _ng_legal!(m,idx)
                end
                for k in eachindex(hasone)
                    elerrs[hasone[k]]=oneperr[k]
                end
                for k in hasboth
                    _ng_invalidate!(m,k)
                    F[k]|=_NG_DELETED
                end
            end
        end
    end
    _ng_compress!(m)
    _ng_mark_illegal!(m)
    return m
end

# ---------------------------------------------------------------- SplitImprove

function _ng_split!(m::_NgMesh,goal::Int)
    E=m.elements;F=m.flags;P=m.points
    np=length(P);ne=length(E)
    T=_ng_table_build!(m.table,m,np,false)
    origpoint=m.flags2;resize!(origpoint,np);fill!(origpoint,true)
    elerrs=m.errors;resize!(elerrs,ne)
    badmax=0.0
    for i in 1:ne
        elerrs[i]=_ng_bad(m,E[i])
        elerrs[i]>badmax && (badmax=elerrs[i])
    end
    badlimit=0.5*badmax
    _ng_mark_illegal!(m)
    illegal=m.marks;resize!(illegal,ne)
    for i in 1:ne
        illegal[i]=F[i]&_NG_ILLEGAL!=0
    end
    _ng_pairs_reset!(m.pairs,ne+ne÷2+8)
    hasboth=m.list2;faces=m.faces
    W=m.bfgs
    pf=_NgFaceMin(m,-1.0,zeros(3))
    px=zeros(3)
    for ei in 1:ne
        elerrs[ei]<badlimit && !illegal[ei] && continue
        goal==_NG_LEGAL && !illegal[ei] && _ng_bad(m,E[ei])<1e3 && continue
        for j in 1:6
            elem=E[ei]
            pi1=elem[_NG_TETEDGES[j][1]];pi2=elem[_NG_TETEDGES[j][2]]
            pi2<pi1 && ((pi1,pi2)=(pi2,pi1))
            pi2>np && continue
            (origpoint[pi1] && origpoint[pi2]) || continue
            _ng_bedge(m,pi1,pi2) && continue
            used=_ng_pairs_test_set!(m.pairs,pi1,pi2)
            used && !illegal[ei] && continue
            empty!(hasboth)
            state=_ng_row(T,pi1)
            while true
                idx,state=_ng_row_next(T,state)
                idx==0 && break
                e=E[idx]
                if _ng_has(e,pi1) && _ng_has(e,pi2)
                    idx in hasboth || push!(hasboth,idx)
                end
            end
            bad1=0.0
            for k in hasboth
                bad1+=_ng_bad(m,E[k])
            end
            p1=P[pi1];p2=P[pi2]
            empty!(faces)
            for k in hasboth
                e=E[k]
                for l in 1:4
                    if e[l]==pi1 || e[l]==pi2
                        fc=_NG_TETFACES[l]
                        push!(faces,(e[fc[1]],e[fc[2]],e[fc[3]]))
                    end
                end
            end
            pnew=_ng_center(p1,p2)
            px[1]=pnew[1];px[2]=pnew[2];px[3]=pnew[3]
            if elerrs[ei]>0.1*badmax
                _ng_bfgs!(pf,W,px,50,20,1.0,1.0)
            end
            bad2=_ng_func(pf,px)
            pnew=(px[1],px[2],px[3])
            hp=Int32(length(P)+1)
            for k in hasboth
                old=E[k]
                _ng_invalidate!(m,k)
                n1=(old[1]==pi2 ? hp : old[1],old[2]==pi2 ? hp : old[2],
                    old[3]==pi2 ? hp : old[3],old[4]==pi2 ? hp : old[4])
                n2=(old[1]==pi1 ? hp : old[1],old[2]==pi1 ? hp : old[2],
                    old[3]==pi1 ? hp : old[3],old[4]==pi1 ? hp : old[4])
                _ng_legal!(m,k) || (bad1+=1e6)
                _ng_legal2(m,n1) || (bad2+=1e6)
                _ng_legal2(m,n2) || (bad2+=1e6)
            end
            if bad2<bad1
                push!(P,pnew)
                pinew=hp
                for k in hasboth
                    old=E[k]
                    _ng_invalidate!(m,k)
                    for l in 1:4
                        q=old[l]
                        q<=np && (origpoint[q]=false)
                    end
                    E[k]=(old[1]==pi2 ? pinew : old[1],old[2]==pi2 ? pinew : old[2],
                          old[3]==pi2 ? pinew : old[3],old[4]==pi2 ? pinew : old[4])
                    push!(E,(old[1]==pi1 ? pinew : old[1],old[2]==pi1 ? pinew : old[2],
                             old[3]==pi1 ? pinew : old[3],old[4]==pi1 ? pinew : old[4]))
                    push!(F,F[k]&~_NG_VALID)
                end
                break
            end
        end
    end
    _ng_compress!(m)
    return m
end

# ---------------------------------------------------------------- SwapImprove

@inline function _ng_other_two(e::NTuple{4,Int32},pi1,pi2,pi3::Int32,pi4::Int32)
    for l in 1:4
        if e[l]!=pi1 && e[l]!=pi2
            pi4=pi3;pi3=e[l]
        end
    end
    return pi3,pi4
end

function _ng_swap!(m::_NgMesh,goal::Int)
    E=m.elements;F=m.flags
    np=length(m.points);ne=length(E)
    T=_ng_table_build!(m.table,m,np,false)
    _ng_pairs_reset!(m.pairs,ne+ne÷2+8)
    hasboth=m.list2;sur=m.list1
    pi3=Int32(0);pi4=Int32(0)
    for ei in 1:ne
        F[ei]&_NG_DELETED!=0 && continue
        goal==_NG_LEGAL && _ng_legal!(m,ei) && _ng_bad(m,E[ei])<1e3 && continue
        for j in 1:6
            elemi=E[ei]
            F[ei]&_NG_DELETED!=0 && continue
            pi1=elemi[_NG_TETEDGES[j][1]];pi2=elemi[_NG_TETEDGES[j][2]]
            pi2<pi1 && ((pi1,pi2)=(pi2,pi1))
            _ng_bedge(m,pi1,pi2) && continue
            _ng_pairs_test_set!(m.pairs,pi1,pi2) && continue
            empty!(hasboth)
            state=_ng_row(T,pi1)
            while true
                idx,state=_ng_row_next(T,state)
                idx==0 && break
                F[idx]&_NG_DELETED!=0 && continue
                e=E[idx]
                if _ng_has(e,pi1) && _ng_has(e,pi2)
                    idx in hasboth || push!(hasboth,idx)
                end
            end
            nsuround=length(hasboth)
            if nsuround==3
                pi3,pi4=_ng_other_two(E[hasboth[1]],pi1,pi2,pi3,pi4)
                el31=(pi1,pi2,pi3,pi4)
                if _ng_wrong_orientation(m,el31)
                    pi3,pi4=pi4,pi3
                    el31=(pi1,pi2,pi3,pi4)
                end
                pi5=Int32(0)
                for k in 2:3
                    ek=E[hasboth[k]]
                    if _ng_has(ek,pi4)
                        for l in 1:4
                            q=ek[l]
                            (q!=pi1 && q!=pi2 && q!=pi4) && (pi5=q)
                        end
                    end
                end
                pi5==0 && throw(_NgAbort())
                el32=(pi1,pi2,pi4,pi5);el33=(pi1,pi2,pi5,pi3)
                _ng_table_add!(T,pi4,hasboth[2])
                _ng_table_add!(T,pi3,hasboth[3])
                bad1=_ng_bad(m,el31)+_ng_bad(m,el32)+_ng_bad(m,el33)
                (_ng_legal2(m,el31) && _ng_legal2(m,el32) && _ng_legal2(m,el33)) || (bad1+=1e4)
                el21=(pi3,pi4,pi5,pi2);el22=(pi5,pi4,pi3,pi1)
                bad2=_ng_bad(m,el21)+_ng_bad(m,el22)
                (_ng_legal2(m,el21) && _ng_legal2(m,el22)) || (bad2+=1e4)
                if bad2<bad1
                    E[hasboth[1]]=el21;F[hasboth[1]]=0x00
                    E[hasboth[2]]=el22;F[hasboth[2]]=0x00
                    E[hasboth[3]]=(Int32(0),Int32(0),Int32(0),Int32(0))
                    F[hasboth[3]]|=_NG_DELETED
                    for k in 1:2,l in 1:4
                        _ng_table_add!(T,E[hasboth[k]][l],hasboth[k])
                    end
                end
            end
            if nsuround==4
                pi3,pi4=_ng_other_two(E[hasboth[1]],pi1,pi2,pi3,pi4)
                if _ng_wrong_orientation(m,(pi1,pi2,pi3,pi4))
                    pi3,pi4=pi4,pi3
                end
                pi5=Int32(0)
                for k in 2:4
                    ek=E[hasboth[k]]
                    if _ng_has(ek,pi4)
                        for l in 1:4
                            q=ek[l]
                            (q!=pi1 && q!=pi2 && q!=pi4) && (pi5=q)
                        end
                    end
                end
                pi6=Int32(0)
                for k in 2:4
                    ek=E[hasboth[k]]
                    if _ng_has(ek,pi3)
                        for l in 1:4
                            q=ek[l]
                            (q!=pi1 && q!=pi2 && q!=pi3) && (pi6=q)
                        end
                    end
                end
                (pi5==0 || pi6==0) && throw(_NgAbort())
                el1=(pi1,pi2,pi3,pi4);el2=(pi1,pi2,pi4,pi5)
                el3=(pi1,pi2,pi5,pi6);el4=(pi1,pi2,pi6,pi3)
                bad1=_ng_bad(m,el1)+_ng_bad(m,el2)+_ng_bad(m,el3)+_ng_bad(m,el4)
                (_ng_legal2(m,el1) && _ng_legal2(m,el2) && _ng_legal2(m,el3) &&
                    _ng_legal2(m,el4)) || (bad1+=1e4)
                el1=(pi3,pi5,pi2,pi4);el2=(pi3,pi5,pi4,pi1)
                el3=(pi3,pi5,pi1,pi6);el4=(pi3,pi5,pi6,pi2)
                bad2=_ng_bad(m,el1)+_ng_bad(m,el2)+_ng_bad(m,el3)+_ng_bad(m,el4)
                (_ng_legal2(m,el1) && _ng_legal2(m,el2) && _ng_legal2(m,el3) &&
                    _ng_legal2(m,el4)) || (bad2+=1e4)
                el1b=(pi4,pi6,pi3,pi2);el2b=(pi4,pi6,pi2,pi5)
                el3b=(pi4,pi6,pi5,pi1);el4b=(pi4,pi6,pi1,pi3)
                bad3=_ng_bad(m,el1b)+_ng_bad(m,el2b)+_ng_bad(m,el3b)+_ng_bad(m,el4b)
                (_ng_legal2(m,el1b) && _ng_legal2(m,el2b) && _ng_legal2(m,el3b) &&
                    _ng_legal2(m,el4b)) || (bad3+=1e4)
                swap2=bad2<bad1 && bad2<bad3
                swap3=!swap2 && bad3<bad1
                if swap2 || swap3
                    news=swap2 ? (el1,el2,el3,el4) : (el1b,el2b,el3b,el4b)
                    for k in 1:4
                        E[hasboth[k]]=news[k];F[hasboth[k]]=0x00
                    end
                    for k in 1:4,l in 1:4
                        _ng_table_add!(T,E[hasboth[k]][l],hasboth[k])
                    end
                end
            end
            if nsuround>=5
                pi3,pi4=_ng_other_two(E[hasboth[1]],pi1,pi2,pi3,pi4)
                if _ng_wrong_orientation(m,(pi1,pi2,pi3,pi4))
                    pi3,pi4=pi4,pi3
                end
                resize!(sur,nsuround)
                sur[1]=pi3;sur[2]=pi4
                used=m.marks;resize!(used,nsuround);fill!(used,false);used[1]=true
                for l in 3:nsuround
                    oldpi=sur[l-1];newpi=Int32(0)
                    k=1
                    while k<=nsuround && newpi==0
                        if !used[k]
                            nel=E[hasboth[k]]
                            k2=1
                            while k2<=4 && newpi==0
                                if nel[k2]==oldpi
                                    newpi=nel[1]+nel[2]+nel[3]+nel[4]-pi1-pi2-oldpi
                                    used[k]=true
                                    sur[l]=newpi
                                end
                                k2+=1
                            end
                        end
                        k+=1
                    end
                end
                bad1=0.0
                for k in 0:nsuround-1
                    bad1+=_ng_bad(m,(pi1,pi2,sur[k+1],sur[(k+1)%nsuround+1]))
                end
                bestl=-1;badopt=bad1
                for l in 0:nsuround-1
                    bad2=0.0
                    for k in l+1:nsuround+l-2
                        hel=(sur[l+1],sur[k%nsuround+1],sur[(k+1)%nsuround+1],pi2)
                        bad2+=_ng_bad(m,hel)
                        _ng_legal2(m,hel) || (bad2+=1e4)
                        hel=(sur[l+1],sur[(k+1)%nsuround+1],sur[k%nsuround+1],pi1)
                        bad2+=_ng_bad(m,hel)
                        _ng_legal2(m,hel) || (bad2+=1e4)
                    end
                    if bad2<badopt
                        bestl=l;badopt=bad2
                    end
                end
                if bestl!=-1
                    for k in bestl+1:nsuround+bestl-2
                        hel=(sur[bestl+1],sur[k%nsuround+1],sur[(k+1)%nsuround+1],pi2)
                        push!(E,hel);push!(F,0x00)
                        for q in 1:4
                            _ng_table_add!(T,hel[q],length(E))
                        end
                        hel=(sur[bestl+1],sur[(k+1)%nsuround+1],sur[k%nsuround+1],pi1)
                        push!(E,hel);push!(F,0x00)
                        for q in 1:4
                            _ng_table_add!(T,hel[q],length(E))
                        end
                    end
                    for k in 1:nsuround
                        F[hasboth[k]]|=_NG_DELETED
                        E[hasboth[k]]=(Int32(0),Int32(0),Int32(0),Int32(0))
                    end
                end
            end
        end
    end
    _ng_compress!(m)
    return m
end

# ---------------------------------------------------------------- SwapImprove2

function _ng_swap2!(m::_NgMesh,goal::Int)
    E=m.elements;F=m.flags
    np=length(m.points);ne=length(E)
    T=_ng_table_build!(m.table,m,np,false)
    for eli1 in 1:ne
        goal==_NG_LEGAL && _ng_legal!(m,eli1) && _ng_bad(m,E[eli1])<1e3 && continue
        for j in 0:3
            F[eli1]&_NG_DELETED!=0 && continue
            elem=E[eli1]
            if j==0
                pi1=elem[1];pi2=elem[2];pi3=elem[3];pi4=elem[4]
            elseif j==1
                pi1=elem[1];pi2=elem[4];pi3=elem[2];pi4=elem[3]
            elseif j==2
                pi1=elem[1];pi2=elem[3];pi3=elem[4];pi4=elem[2]
            else
                pi1=elem[2];pi2=elem[4];pi3=elem[3];pi4=elem[1]
            end
            _ng_bface(m,pi1,pi2,pi3) && continue
            state=_ng_row(T,pi1)
            while true
                eli2,state=_ng_row_next(T,state)
                eli2==0 && break
                eli1==eli2 && continue
                F[eli2]&_NG_DELETED!=0 && continue
                elem2=E[eli2]
                comnodes=0;pi5=Int32(0)
                for l in 1:4
                    q=elem2[l]
                    if q==pi1 || q==pi2 || q==pi3
                        comnodes+=1
                    else
                        pi5=q
                    end
                end
                comnodes==3 || continue
                bad1=_ng_bad(m,E[eli1])+_ng_bad(m,elem2)
                (_ng_legal!(m,eli1) && _ng_legal!(m,eli2)) || (bad1+=1e4)
                el31=(pi1,pi2,pi5,pi4);el32=(pi2,pi3,pi5,pi4);el33=(pi3,pi1,pi5,pi4)
                bad2=_ng_bad(m,el31)+_ng_bad(m,el32)+_ng_bad(m,el33)
                (_ng_legal2(m,el31) && _ng_legal2(m,el32) && _ng_legal2(m,el33)) ||
                    (bad2+=1e4)
                do_swap=bad2<bad1
                ((bad2<1e6 || bad2<10*bad1) && _ng_bedge(m,pi4,pi5)) && (do_swap=true)
                if do_swap
                    E[eli1]=el31;F[eli1]=0x00
                    E[eli2]=el32;F[eli2]=0x00
                    push!(E,el33);push!(F,0x00)
                    neli=length(E)
                    for l in 1:4
                        _ng_table_add!(T,el31[l],eli1)
                        _ng_table_add!(T,el32[l],eli2)
                        _ng_table_add!(T,el33[l],neli)
                    end
                    break
                end
            end
        end
    end
    return m
end

# ---------------------------------------------------------------- ImproveMesh

function _ng_improve!(m::_NgMesh)
    P=m.points
    np=length(P)
    np==m.nb && return m
    # PointFunction reads this static CSR until the next table build.
    # Append its end offset directly to the existing row starts.
    T=_ng_table_build!(m.table,m,np,false)
    start=resize!(T.start,np+1)
    start[np+1]=Int32(length(T.data)+1)
    W=m.bfgs
    F=_NgFreeMin(m,start,T.data,Int32(0),(0.0,0.0,0.0),0.0)
    x=zeros(3)
    for i in Int(m.nb)+1:np
        # Earlier moves touch only their own point. Query the fixed size
        # tree at this point's original position, once per interior vertex.
        lh=_ng_geth(m,P[i])
        F.h=lh
        F.sp=P[i];F.point=Int32(i)
        x[1]=0.0;x[2]=0.0;x[3]=0.0
        pok=_ng_func(F,x)<1e10
        if !pok
            pok=_ng_move_point_to_inner!(m,F,i)
            F.sp=P[i]
        end
        if pok
            _ng_bfgs!(F,W,x,20,20,lh,1.0)
            p=P[i]
            P[i]=(p[1]+x[1],p[2]+x[2],p[3]+x[3])
        end
    end
    return m
end

function _ng_move_point_to_inner!(m::_NgMesh,F::_NgFreeMin,i::Int)
    m.inner_point_searches+=1
    E=m.elements
    faces=NTuple{3,Int32}[]
    for k in F.start[i]:F.start[i+1]-1
        e=E[F.data[k]]
        for q in 1:4
            if e[q]==i
                fc=_NG_TETFACES[q]
                push!(faces,(e[fc[1]],e[fc[3]],e[fc[2]]))
            end
        end
    end
    found,x=_ng_find_inner_point(m.points,faces)
    found && (m.points[i]=x)
    return found
end

# ---------------------------------------------------------------- driver

function _ng_mesh(points::Vector{_NgPoint},nb::Integer,triangles::Vector{NTuple{3,Int32}},
                  elements::Vector{NTuple{4,Int32}})
    m=_NgMesh(points,Int32(nb),elements,zeros(UInt8,length(elements)),triangles,
        Int32[],Int32[],Int32[],Int32[],Int32[],
        _NgLocalH(NTuple{3,Float32}[],Float32[],Float64[],Int32[],0.3),_NgTable(),_NgPairSet(),
        Float64[],falses(0),falses(0),Int32[],Int32[],Float64[],NTuple{3,Int32}[],
        Int32[],_NgBfgsWork(),0)
    _ng_boundary_build!(m)
    return m
end

# Ng_OptimizeVolumeMesh: CalcLocalH, RemoveIllegalElements, OptimizeVolume. A NETGEN
# exception ends the run with the mesh as it stands, which Gmsh then transfers.
function _ng_optimize_volume!(m::_NgMesh)
    try
        _ng_calc_localh!(m,0.3)
        it=10
        nillegal=_ng_mark_illegal!(m)
        while nillegal!=0
            it-=1
            it+1>0 || break
            _ng_split!(m,_NG_LEGAL)
            _ng_mark_illegal!(m)
            _ng_swap!(m,_NG_LEGAL)
            _ng_mark_illegal!(m)
            _ng_swap2!(m,_NG_LEGAL)
            oldn=nillegal
            nillegal=_ng_mark_illegal!(m)
            oldn!=nillegal && (it=10)
        end
        for _ in 1:3
            _ng_combine!(m)
            _ng_improve!(m)
            _ng_split!(m,_NG_QUALITY)
            _ng_improve!(m)
            _ng_swap!(m,_NG_QUALITY)
            _ng_swap2!(m,_NG_QUALITY)
            _ng_improve!(m)
        end
    catch err
        err isa _NgAbort || rethrow()
    end
    return m
end

# MTetrahedron::getVolume: det3x3 of the edge matrix over 6.
@inline function _ng_gmsh_volume(a::_NgPoint,b::_NgPoint,c::_NgPoint,d::_NgPoint)
    m00=b[1]-a[1];m01=c[1]-a[1];m02=d[1]-a[1]
    m10=b[2]-a[2];m11=c[2]-a[2];m12=d[2]-a[2]
    m20=b[3]-a[3];m21=c[3]-a[3];m22=d[3]-a[3]
    return (m00*(m11*m22-m12*m21)-m01*(m10*m22-m12*m20)+m02*(m10*m21-m11*m20))*
        0.166666666666666666
end

"""
    _netgen_optimize_region(points, nb, triangles, tets) -> (new_points, tets)

`optimizeMeshGRegionNetgen` on one region given as buildNetgenStructure sees it:
`points[1:nb]` are the boundary vertices sorted by vertex number, the rest the
region's vertices in `mesh_vertices` order; `triangles` are the boundary triangles
face by face; `tets` the region's tetrahedra in Gmsh's vertex order (turned here to
NETGEN's orientation when their volume is not negative). Returns the vertices
TransferVolumeMesh creates (NETGEN points after `nb` that some tetrahedron uses, in
order) and NETGEN's tetrahedra with indices `1:nb` for boundary vertices and
`nb+k` for `new_points[k]`, in NETGEN's orientation (negative Gmsh volume).
"""
function _netgen_optimize_region(points::Vector{_NgPoint},nb::Integer,
        triangles::Vector{NTuple{3,Int32}},tets::Vector{NTuple{4,Int32}})
    elements=Vector{NTuple{4,Int32}}(undef,length(tets))
    for i in eachindex(tets)
        t=tets[i]
        if _ng_gmsh_volume(points[t[1]],points[t[2]],points[t[3]],points[t[4]])>=0
            t=(t[2],t[1],t[3],t[4])
        end
        elements[i]=t
    end
    m=_ng_mesh(points,nb,triangles,elements)
    _ng_optimize_volume!(m)
    np=length(m.points)
    remap=zeros(Int32,np)
    for q in 1:Int(nb)
        remap[q]=Int32(q)
    end
    for e in m.elements,q in e
        q>nb && (remap[q]=Int32(-1))
    end
    new_points=_NgPoint[]
    for q in Int(nb)+1:np
        if remap[q]!=0
            push!(new_points,m.points[q]);remap[q]=Int32(nb+length(new_points))
        end
    end
    out=Vector{NTuple{4,Int32}}(undef,length(m.elements))
    for i in eachindex(m.elements)
        e=m.elements[i]
        out[i]=(remap[e[1]],remap[e[2]],remap[e[3]],remap[e[4]])
    end
    return new_points,out
end

# The result of `_netgen_optimize_tetrahedra`.
struct _NetgenProduct
    mesh::Mesh
    element_numbers::Vector{UInt64}
    element_high_water::UInt64
    rows::Vector{Int32}
end

# A segment or triangle can run through the interior even if all of its
# vertices lie on the skin. NETGEN sees only the skin and can remove that
# edge or face in a swap. Ignore cells that belong only to other regions.
function _ng_interior_constraint(mesh,sub,allfaces,faces,referenced,isboundary,
                                 embedded_faces,embedded_edges)
    for triangles in (eachcol(mesh.tris),embedded_faces),t in triangles
        for q in t
            referenced[q] && !isboundary[q] && return true
        end
        _tet_face_count(allfaces,_ng_sort3(t))>1 && return true
    end
    isempty(mesh.segs) && isempty(embedded_edges) && return false
    edges=Set{Tuple{Int32,Int32}}()
    for segments in (eachcol(mesh.segs),embedded_edges),e in segments
        a,b=e
        (referenced[a] && !isboundary[a] || referenced[b] && !isboundary[b]) && return true
        referenced[a] && referenced[b] && push!(edges,minmax(a,b))
    end
    isempty(edges) && return false
    for (a,b,c) in faces
        delete!(edges,(a,b));delete!(edges,(a,c));delete!(edges,(b,c))
        isempty(edges) && return false
    end
    for c in axes(sub,2),(i,j) in _NG_TETEDGES
        minmax(sub[i,c],sub[j,c]) in edges && return true
    end
    return false
end

"""
    _netgen_optimize_tetrahedra(mesh; element_numbers, element_high_water, movable,
                                embedded_faces, embedded_edges, positive=true)

`OptimizeMesh(m, "Netgen")` on a tetrahedral `Mesh`: every group of tetrahedra with
one `tet_tag` is a region, bounded by its faces that belong to one tetrahedron.
Boundary vertices are ordered by row
(the vertex number order of the rows), the
region's other vertices are dropped and NETGEN's vertices appended after the rows
that remain; all tetrahedra of an optimized region are new elements. A region with
an immovable interior vertex or an embedded edge or face is left as it is,
since NETGEN only receives the region's boundary triangles. Returns a
`_NetgenProduct`: the mesh, the element
numbers and high-water mark, and `rows`, where `rows[i]` is the input row of output
row `i` (0 for a new vertex).
"""
function _netgen_optimize_tetrahedra(mesh::Mesh;
        element_numbers=collect(UInt64,1:size(mesh.tets,2)),
        element_high_water=maximum(element_numbers;init=UInt64(0)),
        movable=nothing,embedded_faces=Set{NTuple{3,Int32}}(),
        embedded_edges=Set{Tuple{Int32,Int32}}(),positive=true,rounds=1)
    nrows=size(mesh.coords,2)
    tags=mesh.tet_tag
    regions=sort!(unique(tags))
    keep=trues(nrows)
    region_out=Tuple{Int32,Vector{_NgPoint},Vector{NTuple{4,Int32}},Vector{Int32}}[]
    unchanged=Int[]
    for region in regions
        columns=length(regions)==1 ? eachindex(tags) : findall(==(region),tags)
        sub=length(regions)==1 ? mesh.tets : mesh.tets[:,columns]
        allfaces=_sorted_tet_faces(sub)
        faces=_single_tet_faces(allfaces)
        isboundary=falses(nrows)
        for f in faces,q in f
            isboundary[q]=true
        end
        referenced=falses(nrows)
        for q in sub
            referenced[q]=true
        end
        # Constrained faces, edges and points on the boundary stay where they are;
        # an immovable vertex inside is an embedded entity NETGEN would not keep.
        supported=true
        for q in 1:nrows
            if referenced[q] && !isboundary[q] && movable!==nothing && !movable[q]
                supported=false
            end
        end
        if !supported || _ng_interior_constraint(mesh,sub,allfaces,faces,referenced,
                                                 isboundary,embedded_faces,embedded_edges)
            append!(unchanged,columns)
            continue
        end
        index=zeros(Int32,nrows);rows=Int32[]
        points=_NgPoint[]
        for q in 1:nrows
            if isboundary[q]
                push!(points,(mesh.coords[1,q],mesh.coords[2,q],mesh.coords[3,q]))
                push!(rows,Int32(q));index[q]=Int32(length(points))
            end
        end
        nb=length(points)
        for q in 1:nrows
            if referenced[q] && !isboundary[q]
                push!(points,(mesh.coords[1,q],mesh.coords[2,q],mesh.coords[3,q]))
                index[q]=Int32(length(points));keep[q]=false
            end
        end
        triangles=Vector{NTuple{3,Int32}}(undef,length(faces))
        for (k,f) in enumerate(faces)
            triangles[k]=(index[f[1]],index[f[2]],index[f[3]])
        end
        tets=Vector{NTuple{4,Int32}}(undef,size(sub,2))
        for c in axes(sub,2)
            tets[c]=(index[sub[1,c]],index[sub[2,c]],index[sub[3,c]],index[sub[4,c]])
        end
        new_points,out=_netgen_optimize_region(points,nb,triangles,tets)
        push!(region_out,(region,new_points,out,rows))
    end
    # Rows that stay, then each region's new vertices.
    rowmap=zeros(Int32,nrows);source=Int32[]
    for q in 1:nrows
        keep[q] || continue
        push!(source,Int32(q));rowmap[q]=Int32(length(source))
    end
    total=length(source)+sum(r->length(r[2]),region_out;init=0)
    coords=Matrix{Float64}(undef,3,total)
    for (i,q) in enumerate(source)
        coords[1,i]=mesh.coords[1,q];coords[2,i]=mesh.coords[2,q];coords[3,i]=mesh.coords[3,q]
    end
    rows=copy(source);next=length(source)
    newtets=Matrix{Int32}(undef,4,length(unchanged)+sum(r->length(r[3]),region_out;init=0))
    newtags=Int32[];numbers=UInt64[];column=0
    for c in unchanged
        column+=1
        for s in 1:4
            newtets[s,column]=rowmap[mesh.tets[s,c]]
        end
        push!(newtags,tags[c]);push!(numbers,element_numbers[c])
    end
    high=UInt64(element_high_water)
    for (region,new_points,out,brows) in region_out
        first=next
        for p in new_points
            next+=1
            coords[1,next]=p[1];coords[2,next]=p[2];coords[3,next]=p[3]
            push!(rows,Int32(0))
        end
        nb=length(brows)
        for t in out
            column+=1
            v=ntuple(s->t[s]<=nb ? rowmap[brows[t[s]]] : Int32(first+t[s]-nb),4)
            for s in 1:4
                newtets[s,column]=v[s]
            end
            push!(newtags,region);high+=UInt64(1);push!(numbers,high)
        end
    end
    # setAllVolumesPositive also visits unmodified regions. Use the exact
    # sign here: cancellation can reverse the Float64 volume of a sliver.
    if positive
        for c in axes(newtets,2)
            p=ntuple(s->(coords[1,newtets[s,c]],coords[2,newtets[s,c]],
                         coords[3,newtets[s,c]]),4)
            if orient3(p...)>0
                newtets[1,c],newtets[2,c]=newtets[2,c],newtets[1,c]
            end
        end
    end
    tris=similar(mesh.tris)
    for i in eachindex(mesh.tris)
        tris[i]=rowmap[mesh.tris[i]]
    end
    segs=similar(mesh.segs)
    for i in eachindex(mesh.segs)
        segs[i]=rowmap[mesh.segs[i]]
    end
    product=Mesh(coords;segs=segs,seg_tag=mesh.seg_tag,tris=tris,tri_tag=mesh.tri_tag,
        tets=newtets,tet_tag=newtags)
    return _NetgenProduct(product,numbers,high,rows)
end
