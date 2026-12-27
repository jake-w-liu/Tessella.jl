# Steiner points of tetgenBR.cxx: insertpoint for the two uses of boundary
# recovery (in the star of an edge, on a missing segment or subface), the
# routines that place them (add_steinerpt_in_schoenhardtpoly,
# add_steinerpt_in_segment, addsteiner4recoversegment) and the ones that take
# them off the boundary or out of the mesh again (removevertexbyflips,
# suppressbdrysteinerpoint, suppresssteinerpoints).

# The value of TetGen's orient3d, where a size is ranked; its sign is exact.
@inline orient3v(a,b,c,d)=_orient3_value(a,b,c,d)
@inline _lerp3(p,q,t)=(p[1]+t*(q[1]-p[1]),p[2]+t*(q[2]-p[2]),p[3]+t*(q[3]-p[3]))

const LOC_OUTSIDE=1;const LOC_INTET=2;const LOC_ONFACE=3;const LOC_ONEDGE=4;const LOC_ONVERTEX=5

# locate(): walk from `t` to the tetrahedron, face, edge or vertex that holds `p`.
function locate!(m,p,t)
    first=ishulltet(m,t) ? fsym(m,Tri(t.tet,3)) : t
    start=findfirst(v->(f=Tri(first.tet,v);orient3d(m,org(m,f),dest(m,f),apex(m,f),p)<0),0:3)
    start===nothing && throw(Unsupported("locate: a flat tetrahedron"))
    t=Tri(first.tet,start-1)
    for _ in 1:1_000_000
        o=org(m,t);d=dest(m,t);a=apex(m,t);top=oppo(m,t)
        top==p && return LOC_ONVERTEX,eprev(esym(t))
        so=orient3d(m,d,a,top,p);sd=orient3d(m,a,o,top,p);sa=orient3d(m,o,d,top,p)
        # The faces that see `p` outside; one of them is crossed, at random.
        go=so<0;gd=sd<0;ga=sa<0
        move=if go && gd && ga
            randomnation!(m,3)
        elseif go && (gd || ga)
            randomnation!(m,2)!=0 ? 0 : gd ? 1 : 2
        elseif gd && ga
            randomnation!(m,2)!=0 ? 1 : 2
        elseif go
            0
        elseif gd
            1
        elseif ga
            2
        else
            if so==0
                t=enextesym(t)
                if sd==0
                    t=eprev(t)
                    return (sa==0 ? LOC_ONVERTEX : LOC_ONEDGE),t
                end
                sa==0 && return LOC_ONEDGE,enext(t)
                return LOC_ONFACE,t
            elseif sd==0
                t=eprevesym(t)
                sa==0 && return LOC_ONEDGE,eprev(t)
                return LOC_ONFACE,t
            end
            sa==0 && return LOC_ONFACE,esym(t)
            return LOC_INTET,t
        end
        t=fsym(m,move==0 ? enextesym(t) : move==1 ? eprevesym(t) : esym(t))
        oppo(m,t)==DUMMY && return LOC_OUTSIDE,t
    end
    throw(Unsupported("locate did not terminate"))
end

@inline _pushbdry!(m,raw)=push!(m.cavebdrylist,Tri(raw.tet,EPIVOT[raw.ver+1]))
@inline function _pushold!(m,t)
    infect!(m,t);push!(m.caveoldtetlist,t)
end

# The tetrahedra that hold `p` at the place `loc`, and the faces around them.
function _initialcavity!(m,t,loc)
    if loc==LOC_OUTSIDE || loc==LOC_INTET
        for i in 0:3;_pushbdry!(m,rawnb(m,t.tet,i));end
        _pushold!(m,t)
    elseif loc==LOC_ONFACE
        n=rawnb(m,t.tet,t.ver&3)
        for f in (t,n),i in 1:3
            _pushbdry!(m,rawnb(m,f.tet,((f.ver&3)+i)&3))
        end
        _pushold!(m,n);_pushold!(m,t)
    else
        s=t
        while true
            _pushbdry!(m,rawnb(m,s.tet,eorgoppo(s).ver&3))
            _pushbdry!(m,rawnb(m,s.tet,edestoppo(s).ver&3))
            _pushold!(m,s)
            s=fnext(m,s)
            s.tet==t.tet && break
        end
    end
end

@inline function _incavity(m,slot,p)
    insphere_s(m,tvert(m,slot,4),tvert(m,slot,5),tvert(m,slot,6),tvert(m,slot,7),p)<0
end
# Bowyer-Watson: add every tetrahedron next to the cavity with `p` in its
# circumsphere. A hull tetrahedron counts as the side of its face's plane, or
# as its neighbour when the plane holds `p` or the mesh is not convex.
function _growcavity!(m,p)
    m.cavetetlist,m.cavebdrylist=m.cavebdrylist,m.cavetetlist
    list=m.cavetetlist
    i=1
    while i<=length(list)
        t=list[i];i+=1
        infected(m,t) && continue
        inside=false
        if !marktested(m,t)
            if !ishulltet(m,t)
                inside=_incavity(m,t.tet,p)
            else
                ori=m.nonconvex ? 0.0 :
                    orient3d(m,tvert(m,t.tet,4),tvert(m,t.tet,5),tvert(m,t.tet,6),p)
                if ori<0
                    inside=true
                elseif ori==0
                    n=rawnb(m,t.tet,3)
                    inside=infected(m,n) || (!marktested(m,n) && _incavity(m,n.tet,p))
                end
            end
            marktest!(m,t)
        end
        if inside
            for j in 1:3;push!(list,rawnb(m,t.tet,((t.ver&3)+j)&3));end
            _pushold!(m,t)
        else
            _pushbdry!(m,t)
        end
    end
    empty!(list)
end

# The segments and subfaces of the cavity's tetrahedra, each once.
function _cavityshells!(m)
    S=m.subsegs;F=m.subfaces
    if m.checksubsegflag
        for cavetet in m.caveoldtetlist,j in 1:6
            x=m.tseg[6*(cavetet.tet-1)+j]
            x==0 && continue
            seg=sdec(x)
            if !sinfected(S,seg)
                sinfect!(S,seg);push!(m.cavetetseglist,seg)
            end
        end
        for seg in m.cavetetseglist;suninfect!(S,seg);end
    end
    if m.checksubfaceflag
        for cavetet in m.caveoldtetlist,j in 1:4
            x=m.tsub[4*(cavetet.tet-1)+j]
            x==0 && continue
            sh=sdec(x)
            if !sinfected(F,sh)
                sinfect!(F,sh);push!(m.cavetetshlist,sh)
            end
        end
        for sh in m.cavetetshlist;suninfect!(F,sh);end
    end
end

# Take the tetrahedron at `t` out of the cavity; its four faces become
# candidates for the boundary of the cavity.
function _cuttet!(m,t)
    uninfect!(m,t);unmarktest!(m,t)
    t=Tri(t.tet,EPIVOT[t.ver+1])
    push!(m.cavebdrylist,t)
    for _ in 1:3
        n=esym(t)
        push!(m.cavebdrylist,Tri(n.tet,EPIVOT[n.ver+1]))
        t=enext(t)
    end
end

# insertpoint() with validflag and respectbdflag: shrink the cavity until no
# recovered segment or subface is inside it and every new tetrahedron is
# positively oriented. False when nothing is left of it.
function _validcavity!(m,p)
    cut=false
    for sh in m.cavetetshlist
        t=stpivot(m,sh)
        infected(m,t) || continue
        t=fsym(m,t)
        infected(m,t) || continue
        # Keep the side of the subface that `p` sees.
        oppo(m,t)!=DUMMY && (t=fsym(m,t))
        if oppo(m,t)!=DUMMY && orient3d(m,org(m,t),dest(m,t),apex(m,t),p)<0
            t=fsym(m,t)
        end
        _cuttet!(m,t);cut=true
    end
    for seg in m.cavetetseglist
        t=sstpivot1(m,seg);s=t
        while infected(m,s)
            s=fnext(m,s)
            s.tet==t.tet && break
        end
        infected(m,s) || continue
        # Take out a tetrahedron at the segment with two faces that do not see `p`.
        a=org(m,t);b=dest(m,t);found=false
        s=t
        while true
            c=apex(m,s);d=apex(m,esym(s))
            if c!=DUMMY && d!=DUMMY && orient3d(m,a,b,c,p)>=0 && orient3d(m,b,a,d,p)>=0
                found=true;break
            end
            s=fnext(m,s)
            s.tet==t.tet && break
        end
        found || throw(Unsupported("insertpoint: a segment cannot leave the cavity"))
        _cuttet!(m,s);cut=true
    end
    i=1
    while i<=length(m.cavebdrylist)
        t=m.cavebdrylist[i];i+=1
        n=fsym(m,t)
        if !infected(m,n)
            unmarktest!(m,t);continue
        end
        a=org(m,t);b=dest(m,t);c=apex(m,t)
        valid=true
        if c!=DUMMY
            if oppo(m,n)==DUMMY
                valid=false
            else
                valid=orient3d(m,a,b,c,p)>0
                if valid && issubface(m,n)
                    # Too close to the plane of a subface counts as on it.
                    pa=m.xyz[a];pb=m.xyz[b];pc=m.xyz[c]
                    volume=orient3dfast(pa,pb,pc,m.xyz[p])
                    size=distance(pa,pb)*distance(pb,pc)*distance(pc,pa)
                    valid=!(abs(volume)/size<m.epsilon)
                end
            end
        end
        if valid
            push!(m.cavetetlist,t)
        else
            uninfect!(m,n);unmarktest!(m,n)
            cut=true
            for _ in 1:3
                f=esym(n)
                push!(m.cavebdrylist,Tri(f.tet,EPIVOT[f.ver+1]))
                n=enext(n)
            end
            unmarktest!(m,t)
        end
    end
    if cut
        empty!(m.cavebdrylist)
        for t in m.cavetetlist
            infected(m,fsym(m,t)) ? push!(m.cavebdrylist,t) : unmarktest!(m,t)
        end
        empty!(m.cavetetlist)
        filter!(t->infected(m,t),m.caveoldtetlist)
        isempty(m.caveoldtetlist) && return false
    end
    empty!(m.cavetetlist)
    return true
end

# insertpoint(): a vertex of the place `loc` closer than minedgelength.
function _nearvertex(m,p,t,loc)
    near(q)=q!=DUMMY && distance(m.xyz[q],m.xyz[p])<m.minedgelength
    any(k->near(tvert(m,t.tet,k)),4:7) && return true
    loc==LOC_ONFACE && return near(oppo(m,fsym(m,t)))
    loc==LOC_ONEDGE || return false
    s=t
    while true
        near(apex(m,s)) && return true
        s=fnext(m,s)
        s.tet==t.tet && return false
    end
end

function _abortcavity!(m)
    for t in m.caveoldtetlist
        uninfect!(m,t);unmarktest!(m,t)
    end
    for t in m.cavebdrylist;unmarktest!(m,t);end
    empty!(m.cavetetlist);empty!(m.cavebdrylist);empty!(m.caveoldtetlist)
    empty!(m.cavetetseglist);empty!(m.cavetetshlist)
    return false
end

# insertpoint() for a Steiner point whose cavity is the given infected star
# (ivf.iloc = INSTAR, no Bowyer-Watson growth, no boundary splitting).
function insertpoint_instar!(m,insertpt,chkencflag)
    for cavetet in m.caveoldtetlist,j in 0:3
        neightet=rawnb(m,cavetet.tet,j)
        infected(m,neightet) || _pushbdry!(m,neightet)
    end
    _cavityshells!(m)
    _fillcavity!(m,insertpt,chkencflag,SNULL,SNULL)
    return true
end

# insertpoint() for a Steiner point on the missing segment `splitseg` or in
# the missing subface `splitsh` (in its edge when `sloc` is ONEDGE): locate it
# from `t`, grow and validate its cavity, fill it, and split the surface mesh.
# The pieces, and what the cavity held, go back to the recovery stacks.
function insertpoint_onshell!(m,insertpt,t,splitsh,splitseg,sloc)
    loc,t=locate!(m,insertpt,t)
    loc==LOC_ONVERTEX && return false
    _initialcavity!(m,t,loc)
    _growcavity!(m,insertpt)
    _cavityshells!(m)
    _validcavity!(m,insertpt) || return _abortcavity!(m)
    _nearvertex(m,insertpt,t,loc) && return _abortcavity!(m)
    _fillcavity!(m,insertpt,0,splitsh,splitseg,sloc)
    return true
end

# The last part of insertpoint(): the cavity (m.caveoldtetlist inside
# m.cavebdrylist) is filled by the tetrahedra at `insertpt`.
function _fillcavity!(m,insertpt,chkencflag,splitsh,splitseg,sloc=LOC_ONEDGE)
    S=m.subsegs;F=m.subfaces
    if m.checksubsegflag
        i=1
        while i<=length(m.cavetetseglist)
            seg=m.cavetetseglist[i]
            j=0;k=0;neineitet=TNULL
            neightet=sstpivot1(m,seg);spintet=neightet
            while true
                j+=1
                if !infected(m,spintet)
                    neineitet=spintet
                else
                    k+=1
                end
                spintet=fnext(m,spintet)
                spintet.tet==neightet.tet && break
            end
            if k==0
                m.cavetetseglist[i]=m.cavetetseglist[end];pop!(m.cavetetseglist)
                continue
            elseif k<j
                sstbond1!(m,seg,neineitet)
            else
                # Inside the cavity: it is lost and must be recovered again.
                sinfect!(S,seg);push!(m.caveencseglist,seg)
            end
            i+=1
        end
    end
    if m.checksubfaceflag
        i=1
        while i<=length(m.cavetetshlist)
            sh=m.cavetetshlist[i]
            k=0;checksh=SNULL
            for _ in 1:2
                neightet=stpivot(m,sh)
                if !infected(m,neightet)
                    checksh=sh
                else
                    k+=1
                end
                sh=sesym(sh)
            end
            if k==0
                m.cavetetshlist[i]=m.cavetetshlist[end];pop!(m.cavetetshlist)
                continue
            elseif k==1
                m.cavetetshlist[i]=checksh
            else
                sinfect!(F,sh);push!(m.caveencshlist,sh)
            end
            i+=1
        end
    end
    newtet=TNULL
    for i in eachindex(m.cavebdrylist)
        neightet=m.cavebdrylist[i]
        unmarktest!(m,neightet)
        oldtet=fsym(m,neightet)
        newtet=maketetrahedron!(m)
        if apex(m,neightet)!=DUMMY
            setorg!(m,newtet,dest(m,neightet));setdest!(m,newtet,org(m,neightet))
            setapex!(m,newtet,apex(m,neightet));setoppo!(m,newtet,insertpt)
        else
            setorg!(m,newtet,org(m,neightet));setdest!(m,newtet,dest(m,neightet))
            setapex!(m,newtet,insertpt);setoppo!(m,newtet,DUMMY)
            newtet=esym(newtet)
        end
        bond!(m,newtet,neightet)
        m.cavebdrylist[i]=oldtet
    end
    setpoint2tet!(m,insertpt,Tri(newtet.tet,0))
    empty!(m.cavetetlist)
    for i in eachindex(m.cavebdrylist)
        oldtet=m.cavebdrylist[i]
        neightet=fsym(m,oldtet)
        newtet=fsym(m,neightet)
        for _ in 1:3
            neightet=esym(newtet)
            if m.nb[_nbi(neightet)]==0
                spintet=oldtet
                while true
                    spintet=fnext(m,spintet)
                    infected(m,spintet) || break
                end
                newneitet=esym(fsym(m,spintet))
                bond!(m,neightet,newneitet)
            end
            setpoint2tet!(m,org(m,newtet),Tri(newtet.tet,0))
            newtet=enext(newtet);oldtet=enext(oldtet)
        end
        m.cavebdrylist[i]=newtet
    end
    if m.checksubfaceflag
        for i in eachindex(m.cavetetshlist)
            sh=m.cavetetshlist[i]
            sinfected(F,sh) && continue
            neightet=stpivot(m,sh)
            spintet=fsym(m,neightet)
            sh=sesym(sh);m.cavetetshlist[i]=sh
            tsbond!(m,spintet,sh)
        end
    end
    if m.checksubsegflag
        for seg in m.cavetetseglist
            sinfected(S,seg) && continue
            _bondring!(m,seg,sstpivot1(m,seg))
        end
    end
    split=splitsh.sh!=0 || splitseg.sh!=0
    split && sinsertvertex!(m,insertpt,splitsh,splitseg,sloc,true)
    if m.checksubfaceflag
        split && _queuenewsubfaces!(m)
        for sh in m.caveencshlist
            # sinsertvertex marks the subfaces it replaced.
            smarktested(F,sh) && continue
            suninfect!(F,sh);stdissolve!(m,sh)
            push!(m.subfacstack,sh)
        end
    end
    if m.checksubsegflag
        for seg in m.cavesegshlist;_queuesegment!(m,seg);end
        for seg in m.caveencseglist
            smarktested(S,seg) && continue
            suninfect!(S,seg);sstdissolve1!(m,seg)
            _queuesegment!(m,seg)
        end
    end
    if (chkencflag&4)!=0
        for t in m.cavebdrylist;enqueuetetrahedron!(m,t);end
    end
    for t in m.caveoldtetlist;tetrahedrondealloc!(m,t.tet);end
    if split
        for sh in m.caveshlist
            t=m.checksubfaceflag ? stpivot(m,sh) : TNULL
            if !isdeadtet(m,t)
                tsdissolve!(m,t);tsdissolve!(m,fsym(m,t))
            end
            shellfacedealloc!(F,sh.sh)
        end
        splitseg.sh!=0 && shellfacedealloc!(S,splitseg.sh)
        empty!(m.caveshlist);empty!(m.caveshbdlist);empty!(m.cavesegshlist)
    end
    empty!(m.caveoldtetlist);empty!(m.cavebdrylist);empty!(m.cavetetlist)
    empty!(m.cavetetseglist);empty!(m.caveencseglist)
    empty!(m.cavetetshlist);empty!(m.caveencshlist)
    return nothing
end

# The new subfaces of sinsertvertex() are missing in the tetrahedra.
function _queuenewsubfaces!(m)
    for s in m.caveshbdlist
        n=spivot(m.subfaces,s)
        shdead(m.subfaces,n) || push!(m.subfacstack,n)
    end
end
# A missing segment goes to a random place of the stack.
function _queuesegment!(m,seg)
    stack=m.subsegstack
    s=randomnation!(m,length(stack)+1)+1
    push!(stack,seg)
    stack[end]=stack[s];stack[s]=seg
end
# Give the tetrahedra around the edge of `t` the segment `seg`, or none.
function _bondring!(m,seg,t)
    s=t
    while true
        tssbond1!(m,s,seg)
        s=fnext(m,s)
        s.tet==t.tet && break
    end
end
function _clearring!(m,t)
    s=t
    while true
        tssdissolve1!(m,s)
        s=fnext(m,s)
        s.tet==t.tet && break
    end
end

# add_steinerpt_in_schoenhardtpoly(): the `n` tetrahedra abtets[o+1..o+n] at
# the edge [a,b] fill the polyhedron [a,b,p_0,...,p_n] (Schoenhardt's for n = 3)
# where [p_0,p_n] is missing. Put a vertex near [p_0,p_n] that sees all of it,
# as far from its faces as smoothing gets, and connect it.
function add_steinerpt_in_schoenhardtpoly!(m,abtets,o,n)
    list=m.cavetetlist
    a=org(m,abtets[o+1]);b=dest(m,abtets[o+1])
    c=apex(m,abtets[o+1]);d=oppo(m,abtets[o+n])
    pc=m.xyz[c];pd=m.xyz[d]
    for i in 1:n
        push!(list,edestoppo(abtets[o+i]));push!(list,eorgoppo(abtets[o+i]))
    end
    vcd=(pd[1]-pc[1],pd[2]-pc[2],pd[3]-pc[3])
    sample(it)=(pc[1]+(0.01*it)*vcd[1],pc[2]+(0.01*it)*vcd[2],pc[3]+(0.01*it)*vcd[3])
    best=0.0;start=pc
    for it in 1:99
        x=sample(it);low=Inf
        for t in list
            v=orient3v(m.xyz[dest(m,t)],m.xyz[org(m,t)],m.xyz[apex(m,t)],x)
            v<low && (low=v)
            low<=best && break
        end
        if low>best
            best=low;start=x
        end
    end
    if best<=0
        empty!(list);return false
    end
    # The two open faces [p_n,p_0,a] and [p_0,p_n,b], as temporary tetrahedra.
    fake1=maketetrahedron!(m);setvertices!(m,fake1,d,c,a,DUMMY);push!(list,fake1)
    fake2=maketetrahedron!(m);setvertices!(m,fake2,c,d,b,DUMMY);push!(list,fake2)
    opm=Opt()
    opm.max_min_volume=true;opm.numofsearchdirs=20;opm.searchstep=0.001;opm.maxiter=100
    success,x=smoothpoint!(m,start,list,true,opm)
    if success>0
        while opm.smthiter==100
            opm.searchstep*=10.0;opm.initval=opm.imprval;opm.smthiter=0
            it,y=smoothpoint!(m,x,list,true,opm)
            it>0 && (x=y)
        end
    end
    tetrahedrondealloc!(m,fake1.tet);tetrahedrondealloc!(m,fake2.tet)
    empty!(list)
    success>0 || return false
    # TetGen takes for granted that the vertex also sees [a,b,p_0] and [b,a,p_n].
    (orient3d(m,a,b,c,x)<0 && orient3d(m,b,a,d,x)<0) || return false
    steinerpt=makepoint!(m,FREEVOLVERTEX)
    m.xyz[steinerpt]=x
    for i in 1:n;_pushold!(m,abtets[o+i]);end
    insertpoint_instar!(m,steinerpt,0)
    m.st_volref+=1
    return true
end

# linelineint(): the parameters of the closest points of the lines [A,B] and
# [C,D] and their distance, or `nothing` for parallel lines.
function _linelineint(m,A,B,C,D)
    vab=(B[1]-A[1],B[2]-A[2],B[3]-A[3]);vcd=(D[1]-C[1],D[2]-C[2],D[3]-C[3])
    vca=(A[1]-C[1],A[2]-C[2],A[3]-C[3])
    ab=dot3(vab,vab);cd=dot3(vcd,vcd);x=dot3(vab,vcd)
    det=ab*cd-x*x
    det/(abs(ab*cd)+abs(x*x))<m.epsilon && return nothing
    ca=dot3(vca,vab);cc=dot3(vca,vcd)
    tp=(cd*(-ca)+x*cc)/det;tq=(x*(-ca)+ab*cc)/det
    P=(A[1]+tp*vab[1],A[2]+tp*vab[2],A[3]+tp*vab[3])
    Q=(C[1]+tq*vcd[1],C[2]+tq*vcd[2],C[3]+tq*vcd[3])
    return tp,tq,distance(P,Q)
end

# add_steinerpt_in_segment(): try to flip the edges that cross the missing
# segment, and split it where it passes closest to a segment that forbids it.
function add_steinerpt_in_segment!(m,misseg,searchlevel)
    S=m.subsegs
    startpt=sorg(S,misseg);endpt=sdest(S,misseg)
    fc=Flip()
    fc.seg=(startpt,endpt);fc.checkflipeligibility=true;fc.collectencsegflag=true
    t,dir=finddirection!(m,point2tetorg(m,startpt),endpt)
    t=enextesym(t)
    bak=m.fliplinklevel;m.fliplinklevel=searchlevel
    if dir===:acrossface
        removefacebyflips!(m,t,fc)
    elseif dir===:acrossedge
        removeedgebyflips!(m,t,fc)
    end
    m.fliplinklevel=bak
    A=m.xyz[startpt];B=m.xyz[endpt]
    tol=m.epsilon*1e+3
    snap(t)=t<tol ? 0.0 : 1.0-t<tol ? 1.0 : t
    split=0.0;smlen=0.0
    for seg in m.caveencseglist
        suninfect!(S,seg)
        found=_linelineint(m,A,B,m.xyz[sorg(S,seg)],m.xyz[sdest(S,seg)])
        found===nothing && continue
        tp,tq,len=found
        (0<snap(tp)<1 && 0<snap(tq)<1) || continue
        if split==0 || len<smlen
            smlen=len;split=tp
        end
    end
    empty!(m.caveencseglist)
    split==0 && return false
    steinerpt=makepoint!(m,FREESEGVERTEX)
    m.xyz[steinerpt]=_lerp3(A,B,split)
    t=point2tetorg(m,split<0.5 ? startpt : endpt)
    if !insertpoint_onshell!(m,steinerpt,t,spivot(S,misseg),misseg,LOC_ONEDGE)
        pointdealloc!(m,steinerpt)
        return false
    end
    push!(m.subvertstack,steinerpt)
    m.st_segref+=1
    return true
end

# addsteiner4recoversegment(): recover `misseg` with a vertex inside the
# polyhedron around the first edge it crosses, and look for it again; or, with
# `splitsegflag`, split it. Also returns `misseg` from the end it was tried from.
function addsteiner4recoversegment!(m,misseg,splitsegflag)
    S=m.subsegs
    startpt=sorg(S,misseg)
    if pointtype(m,startpt)==FREESEGVERTEX
        misseg=sesym(misseg);startpt=sorg(S,misseg)
    end
    endpt=sdest(S,misseg)
    t,dir=finddirection!(m,point2tetorg(m,startpt),endpt)
    t=enext(t)
    if dir===:acrossface
        # The edge of the crossed face whose other side the segment also crosses.
        t=esym(t)
        s=fsym(m,t);pd=oppo(m,s)
        for _ in 1:3
            tri_edge_test(m,org(m,s),dest(m,s),pd,startpt,endpt,0,1)[1]!=0 && break
            s=enext(s);t=eprev(t)
        end
        t=esym(t)
    end
    n=0;endi=-1;s=t
    while true
        apex(m,s)==endpt && (endi=n)
        n+=1
        s=fnext(m,s)
        s.tet==t.tet && break
    end
    if endi>0
        abtets=_acquire!(m,n)
        for i in 1:n
            abtets[i]=s;s=fnext(m,s)
        end
        success=false
        if dir===:acrossface
            success=add_steinerpt_in_schoenhardtpoly!(m,abtets,0,endi)
        else
            dir===:acrossedge || throw(Unsupported("a vertex lies on a segment"))
            issubseg(m,t) && throw(Unsupported("two segments intersect"))
            n>4 || throw(Unsupported("a segment crosses an edge that must flip"))
            endi>2 && add_steinerpt_in_schoenhardtpoly!(m,abtets,0,endi) && (success=true)
            n-endi>2 && add_steinerpt_in_schoenhardtpoly!(m,abtets,endi,n-endi) && (success=true)
        end
        push!(m.pool,abtets)
        if success
            push!(m.subsegstack,misseg)
            return true,misseg
        end
    end
    splitsegflag || return false,misseg
    add_steinerpt_in_segment!(m,misseg,3) && return true,misseg
    add_steinerpt_in_segment!(m,sesym(misseg),3) && return true,misseg
    steinerpt=makepoint!(m,FREESEGVERTEX)
    m.xyz[steinerpt]=_midpoint(m.xyz[startpt],m.xyz[endpt])
    isdeadtet(m,t) && (t=point2tetorg(m,startpt))
    insertpoint_onshell!(m,steinerpt,t,spivot(S,misseg),misseg,LOC_ONEDGE) ||
        throw(Unsupported("a segment cannot be split at its middle"))
    push!(m.subvertstack,steinerpt)
    m.st_segref+=1
    return true,misseg
end
@inline _midpoint(p,q)=(0.5*(p[1]+q[1]),0.5*(p[2]+q[2]),0.5*(p[3]+q[3]))

# getvertexstar(): the tetrahedra at `searchpt` (their faces opposite to it),
# or, with `fullstar` false, those on one side of the subfaces at it. Also the
# vertices of its link and the subfaces met. A subface with both sides in the
# star is listed twice, once for each side: suppressbdrysteinerpoint needs both.
function getvertexstar!(m,searchpt,tetlist,fullstar=true,vertlist=nothing,shlist=nothing)
    t=enextesym(point2tetorg(m,searchpt))
    infect!(m,t);push!(tetlist,t)
    dummy=Ref(false)                           # is the outer vertex in the link?
    function vertex!(p)
        if p==DUMMY
            dummy[] && return nothing
            dummy[]=true
        else
            (m.pflag[p]&Int32(1))!=0 && return nothing
            m.pflag[p]|=Int32(1)
        end
        push!(vertlist,p)
        return nothing
    end
    if vertlist!==nothing
        for i in 1:3;vertex!(tvert(m,t.tet,4+(((t.ver&3)+i)&3)));end
    end
    function neighbor!(n)
        if issubface(m,n)
            shlist===nothing || push!(shlist,tspivot(m,n))
            fullstar || return nothing
        end
        n=fsym(m,n)
        infected(m,n) && return nothing
        n=esym(n)
        infect!(m,n);push!(tetlist,n)
        vertlist===nothing || vertex!(apex(m,n))
        return nothing
    end
    neighbor!(esym(t))
    i=1
    while i<=length(tetlist)
        t=tetlist[i];i+=1
        for _ in 1:2
            t=enext(t)
            neighbor!(esym(t))
        end
    end
    for t in tetlist;uninfect!(m,t);end
    if vertlist!==nothing
        for p in vertlist;p!=DUMMY && (m.pflag[p]&=~Int32(1));end
    end
    return length(tetlist)
end

# reduceedgesatvertex(): flip away edges at `startpt` while any can be; the
# ends of those that stay remain in `ends`.
function reduceedgesatvertex!(m,startpt,ends)
    fc=Flip()
    fc.remvert=startpt;fc.checkflipeligibility=true
    t=TNULL
    while true
        count=0;i=1
        while i<=length(ends)
            q=ends[i]
            if q==DUMMY
                i+=1;continue
            end
            if m.nonconvex
                there,t=getedge!(m,startpt,q,t)
            else
                t,dir=finddirection!(m,point2tetorg(m,startpt),q)
                there=dir===:acrossvert
            end
            gone=!there
            if there && dest(m,t)==q && !issubseg(m,t)
                nn,t=removeedgebyflips!(m,t,fc)
                gone=nn==2
            end
            if gone
                count+=1
                ends[i]=ends[end];pop!(ends)
            else
                i+=1
            end
        end
        count==0 && return length(ends)
    end
end

# The two halves of the segment at a FREESEGVERTEX, both with version 0.
function _segmenthalves(m,p)
    S=m.subsegs
    left=Sh(sdec(m.p2sh[p]).sh,0)
    if sdest(S,left)==p
        return left,Sh(spivot(S,senext(left)).sh,0)
    end
    return Sh(spivot(S,senext2(left)).sh,0),left
end

# removevertexbyflips(): flip away the edges of a Steiner point until its star
# is one that a 4-to-1, 6-to-2 or 2n-to-n flip replaces. A point on a segment
# whose whole edge exists already becomes free inside the volume.
function removevertexbyflips!(m,p)
    vt=pointtype(m,p)
    leftseg=rightseg=SNULL;lpt=rpt=Int32(0)
    if vt==FREESEGVERTEX
        leftseg,rightseg=_segmenthalves(m,p)
        lpt=sorg(m.subsegs,leftseg);rpt=sdest(m.subsegs,rightseg)
    elseif !(vt in (FREEFACETVERTEX,FREEVOLVERTEX,VOLVERTEX))
        return false
    end
    ends=m.cavetetvertlist
    getvertexstar!(m,p,m.cavetetlist,true,ends)
    empty!(m.cavetetlist)
    valence=length(ends)>3 ? reduceedgesatvertex!(m,p,ends) : length(ends)
    empty!(ends)
    loc=0;t=TNULL
    if valence==4
        t=point2tetorg(m,p);loc=LOC_INTET
    elseif valence==5
        if vt==FREESEGVERTEX
            t=_edgeat(m,leftseg,p)
            n=0;face=TNULL;s=t
            while true
                n+=1
                apex(m,s)==rpt && (face=s)
                s=fnext(m,s)
                s.tet==t.tet && break
            end
            if n==4 && face.tet!=0
                t=enext(esym(face))
                s=fnext(m,fnext(m,t))
                apex(m,t)==oppo(m,s) && (loc=LOC_ONFACE)
            end
        elseif vt==FREEFACETVERTEX
            # The edge at `p` with three tetrahedra joins the two apexes.
            t0=point2tetorg(m,p)
            for e in (t0,enext(esym(t0)),esym(eprev(t0)))
                n=0;s=e
                while true
                    n+=1;s=fnext(m,s)
                    s.tet==e.tet && break
                end
                if n==3
                    t=e;loc=LOC_ONFACE;break
                end
            end
        end
    end
    if loc==0 && vt==FREESEGVERTEX
        # Is the star of `p` two fans around [lpt,p] and [p,rpt] alone?
        t=_edgeat(m,leftseg,p)
        s=t
        while true
            oppo(m,fsym(m,esym(eprev(s))))==rpt || break
            s=fnext(m,s)
            if s.tet==t.tet
                loc=LOC_ONEDGE;break
            end
        end
        if loc==0
            there,t=getedge!(m,lpt,rpt,TNULL)
            (there && !m.checksubfaceflag) || return false
            for seg in (leftseg,rightseg)
                _clearring!(m,sstpivot1(m,seg));sstdissolve1!(m,seg)
            end
            rightseg=sremovevertex!(m,p,SNULL,rightseg,true)
            empty!(m.caveshbdlist)
            _bondsegment!(m,rightseg,t)
            setpointtype!(m,p,FREEVOLVERTEX)
            m.st_segref-=1;m.st_volref+=1
            return true
        end
    end
    loc==0 && return false
    F=_vertexflipstar(m,t,loc,vt)
    if vt==FREESEGVERTEX
        for seg in (leftseg,rightseg)
            _clearring!(m,sstpivot1(m,seg));sstdissolve1!(m,seg)
            m.checksubfaceflag && _detachfacets!(m,seg)
        end
    end
    fc=Flip()
    if loc==LOC_INTET
        flip41!(m,F,0,1)
    elseif loc==LOC_ONFACE
        flip32!(m,F,3,1,fc)
        flip41!(m,F,0,1)
    else
        _flip2nton!(m,F,length(F)÷2,fc)
    end
    if vt==FREESEGVERTEX
        rightseg=sremovevertex!(m,p,SNULL,rightseg,!m.checksubfaceflag)
        rightseg=Sh(rightseg.sh,0)
        t,_=finddirection!(m,point2tetorg(m,lpt),rpt)
        _bondsegment!(m,rightseg,t)
        m.checksubfaceflag && _attachfacets!(m,rightseg,t,lpt)
        empty!(m.caveshbdlist)
    end
    setpointtype!(m,p,UNUSEDVERTEX)
    if vt==FREESEGVERTEX
        m.st_segref-=1
    elseif vt==FREEFACETVERTEX
        m.st_facref-=1
    elseif vt==FREEVOLVERTEX
        m.st_volref-=1
    end
    return true
end

# The tetrahedron edge at the segment `seg`, with origin `p`.
function _edgeat(m,seg,p)
    t=sstpivot1(m,seg)
    return org(m,t)==p ? t : esym(t)
end

# The tetrahedra around `p` in the order of the flip that removes it. As
# rounding puts a point of a segment beside it, a new tetrahedron can be flat
# or inverted by that much; later flips repair it, and the final check of the
# mesh finds one that stays.
function _vertexflipstar(m,t,loc,vt)
    loc==LOC_ONEDGE && return _edgeflipstar(m,t)
    F=Vector{Tri}(undef,loc==LOC_INTET ? 4 : 6)
    F[1]=t;F[2]=fnext(m,t);F[3]=fnext(m,F[2])      # [p,d,a,b],[p,d,b,c],[p,d,c,a]
    s=fnext(m,eprev(t))
    if loc==LOC_INTET
        F[4]=esym(eprev(s))                        # [a,b,c,p]
        return F
    end
    F[4]=eprev(esym(s))                            # [e,p,a,b],[e,p,b,c],[e,p,c,a]
    F[5]=fnext(m,F[4]);F[6]=fnext(m,F[5])
    if vt==FREEFACETVERTEX && any(i->issubface(m,F[i]),4:6)
        # The facet at `p` holds [p,e]: exchange d and e, so that the 3-to-2
        # flip finds no subfaces and flip41 merges those of the facet.
        for i in 1:3
            F[i],F[i+3]=esym(F[i+3]),esym(F[i])
        end
        F[2],F[3]=F[3],F[2];F[5],F[6]=F[6],F[5]
    end
    return F
end

# The same for a point on an edge: both fans around the edge.
function _edgeflipstar(m,t)
    n=0;s=t
    while true
        n+=1;s=fnext(m,s)
        s.tet==t.tet && break
    end
    F=Vector{Tri}(undef,2n)
    F[1]=t                                     # [p,d,p_0,p_1]
    for i in 2:n;F[i]=fnext(m,F[i-1]);end
    F[n+1]=eprev(esym(fnext(m,eprev(t))))      # [e,p,p_0,p_1]
    for i in n+2:2n;F[i]=fnext(m,F[i-1]);end
    return F
end

# The 2n-to-n flip: the fans [p,d,p_i,p_i+1] and [e,p,p_i,p_i+1] become
# [e,d,p_i,p_i+1]. One 2-to-3 flip, n-2 3-to-2 flips and a 4-to-1 flip, with
# flat tetrahedra between them.
function _flip2nton!(m,F,n,fc)
    W=Vector{Tri}(undef,4)
    W[1]=enext(esym(eprev(F[1])))
    W[2]=eprev(esym(enext(F[n+1])))
    flip23!(m,W,0,1,fc)
    F[n+1]=W[3]
    for i in 2:n-1
        W[1]=eprev(esym(enext(W[2])))
        W[2]=enext(F[n+i])
        W[3]=esym(eprev(F[i]))
        flip32!(m,W,0,1,fc)
    end
    W[4]=W[2]
    W[1]=enext(esym(eprev(F[n+1])))
    W[2]=enext(esym(F[n]))
    W[3]=enext(esym(enext(F[2n])))
    flip41!(m,W,0,1)
end

# The facets at the segment `seg` leave the tetrahedra, or come back to those
# around the edge of `t`.
function _detachfacets!(m,seg)
    F=m.subfaces
    first=spivot(m.subsegs,seg);s=first
    while s.sh!=0
        for side in (s,sesym(s))
            t=stpivot(m,side)
            t.tet!=0 && tsdissolve!(m,t)
        end
        stdissolve!(m,s)
        s=spivot(F,s)
        s.sh==first.sh && break
    end
end
function _attachfacets!(m,seg,t,origin)
    F=m.subfaces
    first=spivot(m.subsegs,seg);s=first
    while s.sh!=0
        sorg(F,s)!=origin && (s=sesym(s))
        q=sapex(F,s);n=t
        while apex(m,n)!=q
            n=fnext(m,n)
            n.tet==t.tet && throw(Unsupported("removevertexbyflips: a facet is lost"))
        end
        tsbond!(m,n,s);tsbond!(m,fsym(m,n),sesym(s))
        s=spivot(F,s)
        s.sh==first.sh && break
    end
end

# planelineint(): where the line [e1,e2] meets the plane of [pa,pb,pc].
function _planelineint(pa,pb,pc,e1,e2)
    n=facenormal(pa,pb,pc)
    det=n[1]*(e2[1]-e1[1])+n[2]*(e2[2]-e1[2])+n[3]*(e2[3]-e1[3])
    det==0 && return nothing
    det1=n[1]*(pa[1]-e1[1])+n[2]*(pa[2]-e1[2])+n[3]*(pa[3]-e1[3])
    return _lerp3(e1,e2,det1/det)
end
@inline function _unitnormal(pa,pb,pc)
    n=facenormal(pa,pb,pc);len=sqrt(dot3(n,n))
    return (n[1]/len,n[2]/len,n[3]/len)
end

# suppressbdrysteinerpoint(): move a Steiner point off its segment or facet.
# Each side of the facets at it gets its own vertex inside the volume, placed
# where it sees the whole star of that side; then the facets drop the point,
# and a tetrahedron on each side of every new subface fills the gap.
function suppressbdrysteinerpoint!(m,p)
    F=m.subfaces;S=m.subsegs
    vt=pointtype(m,p)
    sides=Sh[]                       # one subface side per sector at `p`
    leftseg=rightseg=SNULL;lpt=Int32(0)
    if vt==FREESEGVERTEX
        leftseg,rightseg=_segmenthalves(m,p)
        lpt=sorg(S,leftseg)
        first=spivot(S,leftseg);s=first
        while s.sh!=0
            push!(sides,sorg(F,s)==sorg(F,first) ? s : sesym(s))
            s=spivot(F,s)
            s.sh==first.sh && break
        end
        # A dangling segment or a single facet has no sectors.
        length(sides)<2 && return false
    else
        first=sdec(m.p2sh[p])
        push!(sides,first,sesym(first))
    end
    n=length(sides)
    new=_sectorpoints!(m,p,sides)
    new===nothing && return false
    tets=m.cavetetlist;shells=m.caveshlist
    if vt==FREESEGVERTEX
        _clearring!(m,sstpivot1(m,leftseg));_clearring!(m,sstpivot1(m,rightseg))
    end
    # The new vertices take the stars; the stars leave the facets.
    for i in 1:n
        t=stpivot(m,sides[i])
        m.p2tet[p]=tenc(t)
        getvertexstar!(m,p,tets,false,nothing,shells)
        if !ishulltet(m,t)
            for t in tets;setoppo!(m,t,new[i]);end
            setpoint2tet!(m,new[i],Tri(tets[1].tet,0))
            m.st_volref+=1
        end
        for s in shells
            t=stpivot(m,s)
            m.nb[_nbi(t)]=0
            tsdissolve!(m,t)
        end
        empty!(tets);empty!(shells)
    end
    if vt==FREESEGVERTEX
        rightseg=Sh(sremovevertex!(m,p,SNULL,rightseg,false).sh,0)
    else
        s=sides[1]
        sdest(F,s)==p ? (s=senext(s)) : sapex(F,s)==p && (s=senext2(s))
        sremovevertex!(m,p,s,SNULL,false)
    end
    bound=m.caveshbdlist
    for s in bound
        sinfect!(F,s)
        pa=sorg(F,s);pb=sdest(F,s);pc=sapex(F,s)
        t=maketetrahedron!(m);u=maketetrahedron!(m)
        setvertices!(m,t,pa,pb,pc,DUMMY);setvertices!(m,u,pb,pa,pc,DUMMY)
        bond!(m,t,u)
        tsbond!(m,t,s);tsbond!(m,u,sesym(s))
    end
    if vt==FREESEGVERTEX
        # The tetrahedra of neighbouring facets meet at the segment. A facet
        # that had only a flat subface at `p` has no new tetrahedra: there the
        # gap between the old ones closes.
        first=spivot(S,rightseg);s=first;u=TNULL
        while true
            sorg(F,s)!=lpt && (s=sesym(s))
            t=stpivot(m,s);t=sinfected(F,s) ? esym(t) : _openface!(m,p,t)
            q=spivot(F,s)
            sorg(F,q)!=lpt && (q=sesym(q))
            u=stpivot(m,sesym(q));u=sinfected(F,q) ? esym(u) : _openface!(m,p,u)
            bond!(m,t,u)
            s=spivot(F,s)
            s.sh==first.sh && break
        end
        _bondsegment!(m,rightseg,esym(u))
    end
    for f in bound,side in (f,sesym(f))
        s=side;t=stpivot(m,s)
        for _ in 1:3
            face=esym(t)
            m.nb[_nbi(face)]==0 && _joinhull!(m,p,s,t,face)
            t=enext(t);s=senext(s)
        end
    end
    for s in bound;suninfect!(F,s);end
    empty!(bound)
    for t in m.caveoldtetlist;tetrahedrondealloc!(m,t.tet);end
    empty!(m.caveoldtetlist)
    setpointtype!(m,p,UNUSEDVERTEX)
    vt==FREESEGVERTEX ? (m.st_segref-=1) : (m.st_facref-=1)
    bak=m.fliplinklevel;m.fliplinklevel=100000
    for q in new
        q!=0 && !removevertexbyflips!(m,q) && push!(m.subvertstack,q)
    end
    m.fliplinklevel=bak
    return true
end

# Three points of the facet at the side `s`, whose edge ends at `p`. When both
# halves of the segment of `p` belong to one subface, that one is flat, and its
# neighbour at the undivided edge tells the plane.
function _facetcorners(m,s,p)
    F=m.subfaces
    a=sorg(F,s);b=sdest(F,s);c=sapex(F,s)
    if pointtype(m,p)==FREESEGVERTEX && sspivot(F,senext(s)).sh!=0
        n=spivot(F,senext2(s))
        if n.sh!=0
            sorg(F,n)!=a && (n=sesym(n))
            b=c;c=sapex(F,n)
        end
    end
    return m.xyz[a],m.xyz[b],m.xyz[c]
end

# The new vertex of each side in `sides` of the facets at `p` (0 outside the
# volume), or `nothing` when a side has no place for one.
function _sectorpoints!(m,p,sides)
    F=m.subfaces
    tets=m.cavetetlist;shells=m.caveshlist
    n=length(sides);new=zeros(Int32,n)
    x=m.xyz[p];start=(0.0,0.0,0.0)
    for i in 1:n
        s=sides[i]
        m.p2tet[p]=tenc(stpivot(m,s))
        getvertexstar!(m,p,tets,false,nothing,shells)
        hull=count(t->ishulltet(m,t),tets)
        cand=nothing
        # A side that is partly outside (only in a mesh that still fills its
        # convex hull) has no star to see.
        if hull==0
            pa=m.xyz[sorg(F,s)];pb=m.xyz[sdest(F,s)]
            v=_unitnormal(_facetcorners(m,s,p)...)
            if pointtype(m,p)==FREESEGVERTEX
                a,b,c=_facetcorners(m,sides[mod(i,n)+1],p)
                w=_unitnormal(b,a,c)
                v=(0.5*(v[1]+w[1]),0.5*(v[2]+w[2]),0.5*(v[3]+w[3]))
            end
            len=distance(pa,pb)
            e=(x[1]+len*v[1],x[2]+len*v[2],x[3]+len*v[3])
            # Where the direction into the sector leaves the star.
            for t in tets
                a=m.xyz[org(m,t)];b=m.xyz[dest(m,t)];c=m.xyz[apex(m,t)]
                if orient3(x,a,b,e)>=0 && orient3(x,b,c,e)>=0 && orient3(x,c,a,e)>=0
                    hit=_planelineint(a,b,c,x,e)
                    hit===nothing || (start=hit)
                    break
                end
            end
            for s in shells;push!(tets,stpivot(m,s));end
            cand=_starsample(m,tets,start,x)
        end
        outside=hull==length(tets)
        empty!(tets);empty!(shells)
        outside && continue
        if cand===nothing
            for k in i-1:-1:1;new[k]!=0 && pointdealloc!(m,new[k]);end
            return nothing
        end
        new[i]=makepoint!(m,FREEVOLVERTEX)
        m.xyz[new[i]]=cand
    end
    return new
end

# The point on ]start,x[ that sees all faces of the star `tets` and has the
# largest smallest tetrahedron, `nothing` when no sample sees all of them.
function _starsample(m,tets,start,x)
    best=0.0;cand=nothing
    v=(x[1]-start[1],x[2]-start[2],x[3]-start[3])
    for samples in (100,1000,10000)
        for j in 1:samples-2
            r=j/samples
            y=(start[1]+r*v[1],start[2]+r*v[2],start[3]+r*v[3])
            low=Inf
            for t in tets
                ori=orient3v(m.xyz[dest(m,t)],m.xyz[org(m,t)],m.xyz[apex(m,t)],y)
                low=min(low,ori)
                low<=0 && break
            end
            low<=0 && continue
            low>best || break
            best=low;cand=y
        end
        cand===nothing || return cand
    end
    return nothing
end

# Bond the open face `face` of a new tetrahedron at a subface (its edge `t` on
# the subface edge `s`) to the tetrahedron across that edge.
function _joinhull!(m,p,s,t,face)
    F=m.subfaces
    seg=sspivot(F,s)
    if seg.sh!=0
        tssbond1!(m,t,seg);sstbond1!(m,seg,t)
    end
    q=spivot(F,s)
    if q.sh!=0
        sorg(F,q)!=sdest(F,s) && (q=sesym(q))
        n=stpivot(m,q)
        if sinfected(F,q)
            bond!(m,face,esym(n))
            return nothing
        end
    else
        seg.sh==0 && throw(Unsupported("a facet edge without a segment or a neighbour"))
        n=sstpivot1(m,seg)
        org(m,n)!=sdest(F,s) && (n=esym(n))
    end
    n=_openface!(m,p,n)
    apex(m,face)==DUMMY && apex(m,n)!=DUMMY && setapex!(m,face,apex(m,n))
    bond!(m,face,n)
    return nothing
end
# Turn around the edge of `t` to the face without a neighbour. A hull
# tetrahedron at `p` ends with it; its neighbour takes its place.
function _openface!(m,p,t)
    start=t.tet
    while true
        t=esym(t);n=fsym(m,t)
        n.tet==0 && break
        n.tet==start && throw(Unsupported("suppressbdrysteinerpoint: no open face at an edge"))
        t=n
    end
    apex(m,t)==p || return t
    push!(m.caveoldtetlist,t)
    return fnext(m,t)
end

# suppresssteinerpoints(): with -Y/2, take the Steiner points off the
# boundary, remove the ones flips can remove, and smooth the rest.
function _suppresssteinerpoints!(m)
    stack=m.subvertstack
    bak=m.fliplinklevel;m.fliplinklevel=100000
    i=1
    while i<=length(stack)             # it grows while points are suppressed
        pointtype(m,stack[i]) in (FREESEGVERTEX,FREEFACETVERTEX) &&
            suppressbdrysteinerpoint!(m,stack[i])
        i+=1
    end
    for p in stack
        pointtype(m,p)==FREEVOLVERTEX && removevertexbyflips!(m,p)
    end
    m.fliplinklevel=bak
    filter!(p->pointtype(m,p)==FREEVOLVERTEX,stack)
    opm=Opt()
    opm.max_min_volume=true;opm.numofsearchdirs=20;opm.searchstep=0.001;opm.maxiter=30
    star=m.cavetetlist
    while true
        inverted=0
        for _ in 1:3
            moved=0;inverted=0
            for p in stack
                getvertexstar!(m,p,star)
                opm.initval=minimum(t->orient3dfast(m.xyz[tvert(m,t.tet,5)],m.xyz[tvert(m,t.tet,4)],
                    m.xyz[tvert(m,t.tet,6)],m.xyz[tvert(m,t.tet,7)]),star)
                it,x=smoothpoint!(m,m.xyz[p],star,true,opm)
                if it>0
                    m.xyz[p]=x;moved+=1
                end
                opm.imprval<=0 && (inverted+=1)
                empty!(star)
            end
            moved==0 && break
        end
        (inverted>0 && opm.maxiter>0) || break
        opm.numofsearchdirs=30;opm.searchstep=0.0001;opm.maxiter=-1
    end
    empty!(stack)
    return nothing
end
