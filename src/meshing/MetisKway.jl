# SPDX-FileCopyrightText: 1995-2013 Regents of the University of Minnesota
# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT AND Apache-2.0
# Julia adaptation of METIS from Gmsh 4.15.2, 2026.
# See LICENSES/NOTICES.md and LICENSES/Apache-2.0.txt.

# METIS_PartGraphKway with its default options (kmetis.c, kwayrefine.c and
# kwayfm.c; rtype GREEDY, objtype CUT, niter 10, ncuts 1, no minconn, no
# contig) for a single constraint. Coarsening, the recursive bisection of the
# coarsest graph, the queue and the random numbers are those of
# MetisBisection.jl.

# The outside parts of each vertex (ckrinfo_t and the cnbr pool). Vertex `i`
# has room for one part per edge and one more, from `xadj[i]+i` on; the order
# of its parts decides ties, so removal moves the last one, as in METIS.
struct _MGNeighbours
    count::Vector{Int}
    part::Vector{Int}
    ed::Vector{Int}
end
_MGNeighbours(g::_MGGraph)=_MGNeighbours(zeros(Int,g.nvtxs),
    Vector{Int}(undef,g.nedges+g.nvtxs),Vector{Int}(undef,g.nedges+g.nvtxs))

@inline function _mg_neighbour_add!(info::_MGNeighbours,first::Int,i::Int,part::Int,weight::Int)
    @inbounds for k in first:first+info.count[i]-1
        if info.part[k]==part
            info.ed[k]+=weight
            return nothing
        end
    end
    @inbounds k=first+info.count[i]
    @inbounds info.part[k]=part; info.ed[k]=weight; info.count[i]+=1
    return nothing
end

@inline function _mg_neighbour_drop!(info::_MGNeighbours,first::Int,i::Int,k::Int)
    @inbounds last=first+info.count[i]-1
    @inbounds info.part[k]=info.part[last]; info.ed[k]=info.ed[last]
    @inbounds info.count[i]-=1
    return nothing
end

# The degrees and the boundary of ComputeKWayPartitionParams and
# ProjectKWayPartition for the parts in `g.where`.
function _mg_kway_degrees!(g::_MGGraph)
    n=g.nvtxs; xadj=g.xadj; adjncy=g.adjncy; adjwgt=g.adjwgt; where=g.where
    g.id=zeros(Int,n); g.ed=zeros(Int,n)
    g.bndptr=fill(-1,n); g.bndind=Vector{Int}(undef,n)
    info=_MGNeighbours(g)
    nbnd=0
    @inbounds for i in 1:n
        me=where[i]
        for j in xadj[i]+1:xadj[i+1]
            other=where[adjncy[j]]
            if other==me
                g.id[i]+=adjwgt[j]
            else
                g.ed[i]+=adjwgt[j]
                _mg_neighbour_add!(info,xadj[i]+i,i,other,adjwgt[j])
            end
        end
        g.ed[i]>0 && g.ed[i]>=g.id[i] && (nbnd=_mg_bnd_insert!(g,nbnd,i))
    end
    g.nbnd=nbnd
    return info
end

# ComputeKWayBoundary
function _mg_kway_boundary!(g::_MGGraph,balance::Bool)
    fill!(g.bndptr,-1)
    nbnd=0
    @inbounds for i in 1:g.nvtxs
        (balance ? g.ed[i]>0 : g.ed[i]>=g.id[i]) && (nbnd=_mg_bnd_insert!(g,nbnd,i))
    end
    g.nbnd=nbnd
    return nothing
end

function _mg_kway_balanced(ctrl::_MGCtrl,g::_MGGraph,slack::Float32)
    worst=-1.0f0
    for (weight,factor) in zip(g.pwgts,ctrl.pijbm)
        worst=max(worst,Float32(weight)*factor-ctrl.ubfactor)
    end
    return worst<=slack
end

# Greedy_KWayCutOptimize
function _mg_kway_optimize!(ctrl::_MGCtrl,g::_MGGraph,info::_MGNeighbours,
                            tpwgts::Vector{Float32},niter::Int,ffactor::Float32,balance::Bool)
    n=g.nvtxs; xadj=g.xadj; adjncy=g.adjncy; adjwgt=g.adjwgt; vwgt=g.vwgt
    where=g.where; pwgts=g.pwgts; id=g.id; ed=g.ed
    nbrs=info.count; pid=info.part; ned=info.ed
    total=Float32(g.tvwgt)
    itpwgts=Int[trunc(Int,t*total) for t in tpwgts]
    maxwgt=Int[trunc(Int,t*total*ctrl.ubfactor) for t in tpwgts]
    minwgt=Int[trunc(Int,Float64(t*total)*(1.0/Float64(ctrl.ubfactor))) for t in tpwgts]
    perm=Vector{Int}(undef,n)
    # 1: in the queue, 2: taken out of it, 3: neither. `touched` lists the
    # vertices whose status goes back to 3 after a pass.
    status=fill(3,n); touched=Int[]
    queue=_MGPQ(n)
    border(v)=balance ? ed[v]>0 : ed[v]>=id[v]
    gain_key(v)=Float32((nbrs[v]>0 ? Float64(ed[v])/sqrt(Float64(nbrs[v])) : 0.0)-Float64(id[v]))
    for _ in 1:niter
        balance && all(p->pwgts[p]<=maxwgt[p],eachindex(pwgts)) && break
        oldcut=g.mincut
        nbnd=g.nbnd
        _mg_rand_permute!(ctrl.rng,perm,nbnd,nbnd÷4)
        for ii in 1:nbnd
            i=g.bndind[perm[ii]]
            _mg_pq_insert!(queue,i,gain_key(i))
            status[i]=1; push!(touched,i)
        end
        moves=0; turn=-1
        while (i=_mg_pq_gettop!(queue))!=-1
            turn+=1
            status[i]=2
            from=where[i]; w=vwgt[i]; first=xadj[i]+i
            (balance || id[i]>0) && pwgts[from+1]-w<minwgt[from+1] && continue
            k=first+nbrs[i]-1
            if balance
                while k>=first
                    to=pid[k]
                    (pwgts[to+1]+w<=maxwgt[to+1] ||
                        itpwgts[from+1]*(pwgts[to+1]+w)<=itpwgts[to+1]*pwgts[from+1]) && break
                    k-=1
                end
                k<first && continue
                for j in k-1:-1:first
                    to=pid[j]; best=pid[k]
                    itpwgts[best+1]*pwgts[to+1]<itpwgts[to+1]*pwgts[best+1] && (k=j)
                end
                to=pid[k]
                pwgts[from+1]<maxwgt[from+1] && pwgts[to+1]>minwgt[to+1] &&
                    ned[k]<id[i] && continue
            else
                fits(to,gain)=Float32(pwgts[to+1]+w)<=Float32(maxwgt[to+1])+ffactor*Float32(gain)
                while k>=first
                    gain=ned[k]-id[i]
                    gain>=0 && fits(pid[k],gain) && break
                    k-=1
                end
                k<first && continue
                for j in k-1:-1:first
                    to=pid[j]; best=pid[k]
                    if (ned[j]>ned[k] && fits(to,ned[j]-id[i])) ||
                            (ned[j]==ned[k] &&
                             itpwgts[best+1]*pwgts[to+1]<itpwgts[to+1]*pwgts[best+1])
                        k=j
                    end
                end
                to=pid[k]
                gain=ned[k]-id[i]
                (gain>0 || (gain==0 && (pwgts[from+1]>=maxwgt[from+1] ||
                    itpwgts[to+1]*pwgts[from+1]>itpwgts[from+1]*(pwgts[to+1]+w) ||
                    iseven(turn)))) || continue
            end
            g.mincut-=ned[k]-id[i]
            moves+=1
            pwgts[to+1]+=w; pwgts[from+1]-=w
            # UpdateMovedVertexInfoAndBND
            where[i]=to
            ed[i]+=id[i]-ned[k]
            id[i],ned[k]=ned[k],id[i]
            if ned[k]==0
                _mg_neighbour_drop!(info,first,i,k)
            else
                pid[k]=from
            end
            if g.bndptr[i]!=-1
                border(i) || (nbnd=_mg_bnd_delete!(g,nbnd,i))
            else
                border(i) && (nbnd=_mg_bnd_insert!(g,nbnd,i))
            end
            for j in xadj[i]+1:xadj[i+1]
                v=adjncy[j]; me=where[v]; weight=adjwgt[j]; start=xadj[v]+v
                oldcount=nbrs[v]
                # UpdateAdjacentVertexInfoAndBND
                if me==from
                    ed[v]+=weight; id[v]-=weight
                    border(v) && g.bndptr[v]==-1 && (nbnd=_mg_bnd_insert!(g,nbnd,v))
                elseif me==to
                    id[v]+=weight; ed[v]-=weight
                    !border(v) && g.bndptr[v]!=-1 && (nbnd=_mg_bnd_delete!(g,nbnd,v))
                end
                if me!=from
                    for q in start:start+nbrs[v]-1
                        pid[q]==from || continue
                        ned[q]==weight ? _mg_neighbour_drop!(info,start,v,q) : (ned[q]-=weight)
                        break
                    end
                end
                me!=to && _mg_neighbour_add!(info,start,v,to,weight)
                # UpdateQueueInfo
                (me==to || me==from || oldcount!=nbrs[v]) || continue
                if status[v]==1
                    if border(v)
                        _mg_pq_update!(queue,v,gain_key(v))
                    else
                        _mg_pq_delete!(queue,v); status[v]=3
                    end
                elseif status[v]==3 && border(v)
                    _mg_pq_insert!(queue,v,gain_key(v))
                    status[v]=1; push!(touched,v)
                end
            end
        end
        g.nbnd=nbnd
        for v in touched
            status[v]=3
        end
        empty!(touched)
        (moves==0 || (!balance && g.mincut==oldcut)) && break
    end
    return nothing
end

# RefineKWay
function _mg_kway_refine!(ctrl::_MGCtrl,original::_MGGraph,g::_MGGraph,tpwgts::Vector{Float32})
    levels=0;level=g
    while level!==original
        level=level.finer; levels+=1
    end
    info=_mg_kway_degrees!(g)
    g.pwgts=zeros(Int,length(tpwgts))
    for i in 1:g.nvtxs
        g.pwgts[g.where[i]+1]+=g.vwgt[i]
    end
    g.mincut=sum(g.ed;init=0)÷2
    step=0
    while true
        if 2step>=levels && !_mg_kway_balanced(ctrl,g,0.02f0)
            _mg_kway_boundary!(g,true)
            _mg_kway_optimize!(ctrl,g,info,tpwgts,1,0f0,true)
            _mg_kway_boundary!(g,false)
        end
        _mg_kway_optimize!(ctrl,g,info,tpwgts,ctrl.niter,5f0,false)
        g===original && break
        coarse=g
        g=coarse.finer; step+=1
        g.where=Int[coarse.where[c] for c in g.cmap]
        info=_mg_kway_degrees!(g)
        g.mincut=coarse.mincut; g.pwgts=coarse.pwgts
        g.coarser=nothing
    end
    if !_mg_kway_balanced(ctrl,g,0f0)
        _mg_kway_boundary!(g,true)
        _mg_kway_optimize!(ctrl,g,info,tpwgts,10,0f0,true)
        _mg_kway_boundary!(g,false)
        _mg_kway_optimize!(ctrl,g,info,tpwgts,ctrl.niter,0f0,false)
    end
    return nothing
end

"""
    _mg_part_graph_kway(xadj, adjncy, vwgt, adjwgt, nparts, tolerance; random=false) -> Vector{Int64}

METIS_PartGraphKway with default options, uniform target weights and the load
imbalance `tolerance`. `xadj`/`adjncy` are the 0-based CSR arrays; the result
holds 0-based parts. `random` takes the random matching.
"""
function _mg_part_graph_kway(xadj::Vector{Int64},adjncy::Vector{Int64},vwgt::Vector{Int64},
                             adjwgt::Vector{Int64},nparts::Int,tolerance::Float32;
                             random::Bool=false)::Vector{Int64}
    nvtxs=length(xadj)-1
    rng=_MGRand(UInt32(4321))
    ubf=Float32(Float64(tolerance)+0.0000499)
    tpwgts=fill(Float32(1.0/nparts),nparts)
    g=_MGGraph(nvtxs,copy(xadj),copy(vwgt),adjncy.+1,copy(adjwgt))
    pijbm=Float32[g.invtvwgt/t for t in tpwgts]
    coarsen_to=max(nvtxs÷(20*(ndigits(nparts;base=2)-1)),30nparts)
    ctrl=_MGCtrl(rng,10,coarsen_to,0,ubf,pijbm,false,1,random)
    coarse=_mg_coarsen(ctrl,g)
    # InitKWayPartitioning: recursive bisection of the coarsest graph, with
    # the random numbers started again and several cuts to choose from.
    rng.state=UInt32(4321)
    ncuts=coarsen_to==30nparts ? 4 : 5
    inner=Float32(Float64(ubf)^(1.0/log(Float64(nparts))))
    bisection=_MGCtrl(rng,10,20,0,Float32(Float64(inner)+0.0000499),zeros(Float32,2),false,ncuts,false)
    top=_MGGraph(coarse.nvtxs,coarse.xadj,coarse.vwgt,coarse.adjncy,coarse.adjwgt)
    top.label=collect(1:coarse.nvtxs)
    part=zeros(Int,coarse.nvtxs)
    _mg_rb!(bisection,top,nparts,part,copy(tpwgts),0,0)
    coarse.where=part
    _mg_kway_refine!(ctrl,g,coarse,tpwgts)
    return g.where
end
