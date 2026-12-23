# The surface mesh of tetgenBR.cxx when it changes: flip22, flip31, lawsonflip,
# sinsertvertex and sremovevertex, the shell primitives only they and the
# Steiner-point routines need, and the floating-point tests they use. A facet
# is planar only up to rounding, so TetGen decides here with incircle3d and a
# tolerance; the tetrahedra around the facet are still decided exactly.

@inline smarktest!(p,s)=(p.flag[s.sh]|=Int32(2))
@inline smarktest2!(p,s)=(p.flag[s.sh]|=Int32(4))
@inline smarktest2ed(p,s)=(p.flag[s.sh]&Int32(4))!=0
@inline function sbond!(p,s1,s2)
    sbond1!(p,s1,s2);sbond1!(p,s2,s1)
end
@inline isshtet(p,s)=sw(p,s,9+(s.shver&1))!=0
@inline ssdissolve!(m,s)=setsw!(m.subfaces,s,6+(s.shver>>1),0)
@inline sstdissolve1!(m,e)=setsw!(m.subsegs,e,9,0)
@inline tssdissolve1!(m,t)=(m.tseg[_segi(t)]=0)
@inline tsdissolve!(m,t)=(m.tsub[_subi(t)]=0)
@inline function stdissolve!(m,s)
    setsw!(m.subfaces,s,9,0);setsw!(m.subfaces,s,10,0)
end
# The facet (or segment) that holds a Steiner point.
@inline setpoint2sh!(m,p,s)=(m.p2sh[p]=senc(s))
@inline _facetpoint!(m,p,s)=(pointtype(m,p)==FREEFACETVERTEX && setpoint2sh!(m,p,s))

# circumsphere(pa, pb, pc, NULL): the smallest sphere through three points.
function _circumcircle(pa,pb,pc)
    A1=(pb[1]-pa[1],pb[2]-pa[2],pb[3]-pa[3])
    A2=(pc[1]-pa[1],pc[2]-pa[2],pc[3]-pa[3])
    ok,rows,ps=_lu3(A1,A2,_cross(A1,A2))
    ok || return pa,0.0
    x=_lusolve3(rows,ps,(0.5*dot3(A1,A1),0.5*dot3(A2,A2),0.0))
    return (pa[1]+x[1],pa[2]+x[2],pa[3]+x[3]),sqrt(x[1]*x[1]+x[2]*x[2]+x[3]*x[3])
end
# incircle3d(): negative when `pd` is inside the circle of [pa,pb,pc].
function incircle3d(m,a,b,c,d)
    pa=m.xyz[a];pb=m.xyz[b];pc=m.xyz[c];pd=m.xyz[d]
    n1=facenormal(pa,pb,pc);n2=facenormal(pb,pa,pd)
    area1=dot3(n1,n1);area2=dot3(n2,n2)
    if area1>area2
        cent,r=_circumcircle(pa,pb,pc);d=distance(cent,pd)
    elseif area2>0
        cent,r=_circumcircle(pb,pa,pd);d=distance(cent,pc)
    else
        return 0.0
    end
    r==0 && return 0.0
    sign=d-r
    return abs(sign)/r<m.epsilon ? 0.0 : sign
end
# calculateabovepoint4(): a point above the facet of [pa,pb,pc] and [pa,pb,pd].
function _abovepoint4(m,a,b,c,d)
    pa=m.xyz[a];pb=m.xyz[b]
    n1=facenormal(pa,pb,m.xyz[c]);len1=sqrt(dot3(n1,n1))
    n2=facenormal(pa,pb,m.xyz[d]);len2=sqrt(dot3(n2,n2))
    n,len=len1>len2 ? (n1,len1) : (n2,len2)
    n=(n[1]/len,n[2]/len,n[3]/len)
    len=distance(pa,pb)
    return (pa[1]+len*n[1],pa[2]+len*n[2],pa[3]+len*n[3])
end

# Whether `p` and `q` are strictly on the two sides of the plane [a,b,x].
@inline function _sidesof(m,a,b,x::NTuple{3,Float64},p,q)
    return orient3(m.xyz[a],m.xyz[b],x,m.xyz[p])*orient3(m.xyz[a],m.xyz[b],x,m.xyz[q])<0
end

@inline flipshpush!(m,s)=push!(m.shflipstack,(s,sorg(m.subfaces,s),sdest(m.subfaces,s)))

# The outer neighbour of the subface edge `edge`, and the last subface before
# `edge` in the ring of a segment (the neighbour itself without a segment).
function _outerfaces(m,edge)
    F=m.subfaces
    out=spivot(F,edge);seg=sspivot(F,edge)
    before=out
    if out.sh!=0 && seg.sh!=0
        next=spivot(F,before)
        while next.sh!=edge.sh
            before=next;next=spivot(F,before)
        end
    end
    return out,before,seg
end
# Put `edge` of a new subface in the place that _outerfaces describes.
function _bondouter!(m,edge,(out,before,seg))
    F=m.subfaces
    if out.sh!=0
        if seg.sh!=0
            seg=Sh(seg.sh,0)
            sorg(F,edge)!=sorg(m.subsegs,seg) && (edge=sesym(edge))
        end
        sbond1!(F,edge,out);sbond1!(F,before,edge)
    end
    seg.sh!=0 && ssbond!(m,edge,seg)
    return edge
end

# flip22(): [a,b,c],[b,a,d] become [c,d,b],[d,c,a]; returns both subfaces.
function flip22!(m,f0,f1,flipflag)
    F=m.subfaces
    pa=sorg(F,f0);pb=sdest(F,f0);pc=sapex(F,f0);pd=sapex(F,f1)
    sorg(F,f1)!=pb && (f1=sesym(f1))
    edges=(senext(f0),senext2(f0),senext(f1),senext2(f1))
    outer=map(e->_outerfaces(m,e),edges)
    setshvertices!(F,f0,pc,pd,pb);setshvertices!(F,f1,pd,pc,pa)
    _facetpoint!(m,pa,f1);_facetpoint!(m,pb,f0);_facetpoint!(m,pc,f0);_facetpoint!(m,pd,f0)
    for i in 1:4
        edge=edges[i];from=outer[mod(i-2,4)+1]
        from[1].sh==0 && sdissolve!(F,edge)
        from[3].sh==0 && ssdissolve!(m,edge)
        edge=_bondouter!(m,edge,from)
        edges=Base.setindex(edges,edge,i)
    end
    flipflag && foreach(e->flipshpush!(m,e),edges)
    return f0,f1
end

# flip31(): the subfaces [p,a,*],[p,b,*],[p,c,*] become [a,b,c], returned. The
# caller frees the three.
function flip31!(m,old,flipflag)
    F=m.subfaces
    pa=sdest(F,old[1]);pb=sdest(F,old[2]);pc=sdest(F,old[3])
    outer=map(f->_outerfaces(m,senext(f)),old)
    new=makeshellface!(F)
    setshvertices!(F,new,pa,pb,pc)
    F.mark[new.sh]=F.mark[old[1].sh]
    _facetpoint!(m,pa,new);_facetpoint!(m,pb,new);_facetpoint!(m,pc,new)
    edges=(new,senext(new),senext2(new))
    for i in 1:3
        edge=_bondouter!(m,edges[i],outer[i])
        edges=Base.setindex(edges,edge,i)
    end
    flipflag && foreach(e->flipshpush!(m,e),edges)
    return new
end

# lawsonflip(): make the queued edges of the facets locally Delaunay.
function lawsonflip!(m)
    F=m.subfaces
    while !isempty(m.shflipstack)
        f0,pa,pb=pop!(m.shflipstack)
        shdead(F,f0) && continue
        (sorg(F,f0)!=pa || sdest(F,f0)!=pb) && continue
        isshsubseg(m,f0) && continue
        f1=spivot(F,f0)
        f1.sh==0 && continue
        incircle3d(m,pa,pb,sapex(F,f0),sapex(F,f1))<0 && flip22!(m,f0,f1,true)
    end
end

# The open edge of the new subfaces at `point`, seen from the edge `s` of the
# cavity: turn around `point` through cavity subfaces to the next cavity edge.
# `step` is senext for the destination of `s` and senext2 for its origin.
function _facetedgeend(m,s,point,step,back,endof)
    F=m.subfaces
    n=s
    while true
        n=spivot(F,step(n))
        (n.sh==0 || !smarktested(F,n)) && break
        endof(F,n)!=point && (n=sesym(n))
    end
    n.sh==0 && return SNULL
    (step===senext ? sorg(F,n) : sdest(F,n))!=point && (n=sesym(n))
    return back(n)
end

# sinsertvertex(): insert `p` in the subface `searchsh` (iloc LOC_ONFACE), in its
# edge (LOC_ONEDGE), or in the segment `splitseg` with all its facets. The new
# subfaces are the ones bonded to m.caveshbdlist; the replaced ones stay in
# m.caveshlist, and m.cavesegshlist returns the two new segments. The caller
# frees what was replaced. `bowywat` allows flips inside a facet.
function sinsertvertex!(m,p,searchsh,splitseg,iloc,bowywat)
    F=m.subfaces;S=m.subsegs
    cave=m.caveshlist;bound=m.caveshbdlist;segsh=m.cavesegshlist
    if splitseg.sh!=0
        searchsh=spivot(S,splitseg);iloc=LOC_ONEDGE
        splitseg=Sh(splitseg.sh,0)
    end
    if iloc==LOC_ONFACE
        smarktest!(F,searchsh);push!(cave,searchsh)
    else
        pa=splitseg.sh!=0 ? sorg(S,splitseg) : sorg(F,searchsh)
        n=searchsh
        while n.sh!=0
            sorg(F,n)!=pa && (n=sesym(n))
            smarktest!(F,n);push!(cave,n);push!(segsh,n)
            n=spivot(F,n)
            n.sh==searchsh.sh && break
        end
    end
    i=1
    while i<=length(cave)
        s=cave[i]
        for _ in 1:3
            boundary=true
            n=isshsubseg(m,s) ? SNULL : spivot(F,s)
            if n.sh!=0
                if smarktested(F,n)
                    boundary=false
                elseif bowywat && !isshtet(F,n) &&
                        incircle3d(m,sorg(F,n),sdest(F,n),sapex(F,n),p)<0
                    # A subface already in the mesh of tetrahedra is kept.
                    smarktest!(F,n);push!(cave,n)
                    boundary=false
                end
            end
            boundary && push!(bound,s)
            s=senext(s)
        end
        i+=1
    end
    new=SNULL
    for i in eachindex(bound)
        s=bound[i]
        isodd(s.shver) && (s=sesym(s))
        pa=sorg(F,s);pb=sdest(F,s)
        outer=_outerfaces(m,s)
        new=makeshellface!(F)
        setshvertices!(F,new,pa,pb,p)
        F.mark[new.sh]=F.mark[s.sh]
        _facetpoint!(m,pa,new);_facetpoint!(m,pb,new)
        bonded=_bondouter!(m,new,outer)
        # The old edge must be seen from the same side as the new one.
        bonded!=new && (s=sesym(s);new=bonded)
        sbond1!(F,s,new)
        bound[i]=s
    end
    _facetpoint!(m,p,new)
    for s in bound
        new=senext(spivot(F,s))
        if spivot(F,new).sh==0
            n=_facetedgeend(m,s,sdest(F,s),senext,senext2,sdest)
            n.sh!=0 && sbond!(F,new,n)
        end
        new=senext2(spivot(F,s))
        if spivot(F,new).sh==0
            n=_facetedgeend(m,s,sorg(F,s),senext2,senext,sorg)
            n.sh!=0 && sbond!(F,new,n)
        end
    end
    isempty(segsh) && splitseg.sh==0 && return nothing
    # The edge that holds `p` gave each facet a degenerate subface [a,b,p]:
    # bond its two neighbours to the next facet instead.
    for i in eachindex(segsh)
        s=spivot(F,segsh[i])
        sapex(F,s)==p || continue
        if length(segsh)>1
            n=spivot(F,segsh[mod(i,length(segsh))+1])
            sorg(F,n)!=sorg(F,s) && (n=sesym(n))
            for _ in 1:2
                s=senext(s);n=senext(n)
                new=spivot(F,s)
                sbond1!(F,new,spivot(F,n))
            end
        else
            for _ in 1:2
                s=senext(s)
                new=spivot(F,s)
                sdissolve!(F,new)
            end
        end
        _facetpoint!(m,p,new)
    end
    aseg=bseg=SNULL
    if splitseg.sh!=0
        smarktest!(S,splitseg)
        pa=sorg(S,splitseg);pb=sdest(S,splitseg)
        aseg=makeshellface!(S);bseg=makeshellface!(S)
        setshvertices!(S,aseg,pa,p,0);setshvertices!(S,bseg,p,pb,0)
        S.mark[aseg.sh]=S.mark[bseg.sh]=S.mark[splitseg.sh]
        n=spivot(S,senext2(splitseg));n.sh!=0 && sbond!(S,n,senext2(aseg))
        n=spivot(S,senext(splitseg));n.sh!=0 && sbond!(S,senext(bseg),n)
        sbond!(S,senext(aseg),senext2(bseg))
        for s in segsh
            n=spivot(F,s)
            sorg(F,n)!=pa && (n=sesym(n))
            ssbond!(m,spivot(F,senext2(n)),aseg)
            ssbond!(m,spivot(F,senext(n)),bseg)
        end
        pointtype(m,p)==FREESEGVERTEX && setpoint2sh!(m,p,aseg)
        pointtype(m,pa)==FREESEGVERTEX && setpoint2sh!(m,pa,aseg)
        pointtype(m,pb)==FREESEGVERTEX && setpoint2sh!(m,pb,bseg)
    end
    for s in segsh
        n=spivot(F,s)
        sapex(F,n)==p && shellfacedealloc!(F,n.sh)
    end
    empty!(segsh)
    splitseg.sh!=0 && push!(segsh,aseg,bseg)
    return nothing
end

# sremovevertex(): take `p` out of the surface mesh. With a segment
# `parentseg` (origin `p`) its two halves become one segment, returned, and
# every facet at them is repaired; without one, `parentsh` is a subface with
# origin `p`. The new subfaces are listed in m.caveshbdlist.
function sremovevertex!(m,p,parentsh,parentseg,lawson)
    F=m.subfaces;S=m.subsegs
    star=m.caveshlist;segsh=m.cavesegshlist
    if parentseg.sh!=0
        prevseg=Sh(spivot(S,senext2(parentseg)).sh,0)
        pa=sorg(S,prevseg);pb=sdest(S,parentseg)
        abseg=makeshellface!(S)
        setshvertices!(S,abseg,pa,pb,0)
        S.mark[abseg.sh]=S.mark[parentseg.sh]
        n=spivot(S,senext2(prevseg))
        n.sh!=0 && sbond!(S,senext(Sh(n.sh,0)),senext2(abseg))
        n=spivot(S,senext(parentseg))
        n.sh!=0 && sbond!(S,senext2(Sh(n.sh,0)),senext(abseg))
        setpoint2sh!(m,pa,abseg);setpoint2sh!(m,pb,abseg)
        parentsh=spivot(S,parentseg)
        n=parentsh
        while n.sh!=0
            push!(star,n)
            n=spivot(F,n)
            n.sh==parentsh.sh && break
        end
        for start in star
            sorg(F,start)!=p && (start=sesym(start))
            n=start
            while true
                n=senext2(n)
                sspivot(F,n).sh!=0 && break
                n=spivot(F,n)
                sorg(F,n)!=p && (n=sesym(n))
            end
            if n.sh!=start.sh
                # Close the fan around `p` with the flat subface [a,b,p]; the
                # flips below remove it together with `p`.
                ssdissolve!(m,start);ssdissolve!(m,n)
                fake=makeshellface!(F)
                setshvertices!(F,fake,pa,pb,p)
                F.mark[fake.sh]=F.mark[start.sh]
                ssbond!(m,fake,abseg)
                sbond!(F,senext(fake),start);sbond!(F,senext2(fake),n)
                smarktest!(F,fake)
            else
                # One subface held both halves: it is flat, and its neighbour
                # takes the whole segment.
                n=senext2(n)
                fake=spivot(F,n)
                sorg(F,fake)!=pa && (fake=sesym(fake))
                sdissolve!(F,fake)
                ssbond!(m,fake,abseg)
                shellfacedealloc!(F,n.sh)
            end
            push!(segsh,fake)
        end
        empty!(star)
        if length(segsh)>1
            for i in eachindex(segsh)
                sbond1!(F,segsh[i],segsh[mod(i,length(segsh))+1])
            end
        end
        shellfacedealloc!(S,parentseg.sh);shellfacedealloc!(S,prevseg.sh)
        parentseg=abseg
    else
        push!(segsh,senext(parentsh))
    end
    for s in segsh
        parentsh=spivot(F,senext(s))
        parentsh.sh==0 && continue
        sorg(F,parentsh)!=p && (parentsh=sesym(parentsh))
        sorg(F,parentsh)!=p && continue
        while true
            n=parentsh
            while true
                push!(star,n)
                n=spivot(F,senext2(n))
                n.sh==parentsh.sh && break
                sorg(F,n)!=p && (n=sesym(n))
            end
            if length(star)==3
                old=(star[1],star[2],star[3])
                push!(m.caveshbdlist,flip31!(m,old,lawson))
                for f in old;shellfacedealloc!(F,f.sh);end
                empty!(star)
                break
            end
            # Reduce the star of `p` by a flip of an edge at `p`: one whose
            # two subfaces form a convex quadrilateral, else the first.
            f0=star[1]
            for f in star
                f1=spivot(F,f)
                (smarktested(F,f) || smarktested(F,f1)) && continue
                pa=sorg(F,f);pb=sdest(F,f);pc=sapex(F,f);pd=sapex(F,f1)
                above=_abovepoint4(m,pa,pb,pc,pd)
                if _sidesof(m,pc,pd,above,pa,pb)
                    f0=f;break
                end
            end
            f1=spivot(F,f0)
            sorg(F,f0)!=sdest(F,f1) && (f1=sesym(f1))
            f0,f1=flip22!(m,f0,f1,lawson)
            parentsh=senext2(f1)
            push!(m.caveshbdlist,f0)
            empty!(star)
        end
    end
    empty!(segsh)
    lawson && lawsonflip!(m)
    return parentseg
end
