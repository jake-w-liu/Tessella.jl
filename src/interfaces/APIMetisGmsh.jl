# SPDX-FileCopyrightText: 1997-2025 C. Geuzaine, J.-F. Remacle
# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT AND GPL-2.0-or-later
# Julia adaptation of Gmsh 4.15.2 src/mesh/meshPartition.cpp, 2026.
# See LICENSES/README.md and LICENSES/NOTICES.md.
using ..MetisBisection: _mg_part_graph_recursive, _MGRand, _mg_crand!

# ---------------------------------------------------------------------------
# Gmsh's element graph (meshPartition.cpp)
# ---------------------------------------------------------------------------

# Families: 0 point, 1 line, 2 triangle, 3 quadrangle, 4 tetrahedron,
# 5 hexahedron, 6 prism, 7 pyramid, 8 trihedron.
function _mg_family(etype::Integer)
    name=lowercase(first(mesh.get_element_properties(etype)))
    for (p,f) in (("point",0),("line",1),("triangle",2),("quadrilateral",3),
                  ("tetrahedron",4),("hexahedron",5),("prism",6),("pyramid",7),
                  ("trihedron",8))
        startswith(name,p) && return f
    end
    error("Gmsh's partitioner graph does not include element type $etype ($name)")
end
const _MG_NPRIMARY=(1,2,3,4,4,8,6,5,4)
const _MG_DIM=(0,1,2,2,3,3,3,3,3)

# MElement::numCommonNodesInDualGraph(this = fi, other = fj)
function _mg_common_nodes(fi::Int,fj::Int)
    fi==0 && return 1
    fj==0 && return 1
    fi==1 && return fj==1 ? 1 : 2
    fj==1 && return 2
    if fi==2 || fi==3
        (fj==2 || fj==3) && return 2
        return fi==2 ? 3 : 4
    end
    fi==4 && return fj==3 ? 4 : 3
    fi==5 && return fj==2 ? 3 : 4
    (fi==6 || fi==7) && return (fj==3 || fj==5) ? 4 : 3
    return (fj==3 || fj==5) ? 4 : (fj==8 ? 2 : 3)          # trihedron
end

"""
    _mg_gmsh_partition(nparts) -> Dict{Int,Int}

Partition the current session mesh as `gmsh.model.mesh.partition(nparts)` does
with the default options, and return each element tag's 1-based partition.
"""
function _mg_gmsh_partition(nparts::Int)
    # makeGraph(model, graph, -1): volumes (tet, hex, prism, pyramid, trihedron),
    # surfaces (triangle, quadrangle), curves, points; entities by tag.
    order_in_dim=((0,),(1,),(2,3),(4,5,6,7,8))
    etags=Int[]; fams=Int[]; eptr=Int[0]; eind=Int[]
    nodeid=Dict{Int,Int}()
    for d in 3:-1:0
        for (_,tag) in model.get_entities(d)
            types,tags,ntags=mesh.get_elements(d,tag)
            fam=[_mg_family(t) for t in types]
            for f in order_in_dim[d+1]
                for b in eachindex(types)
                    fam[b]==f || continue
                    np=_MG_NPRIMARY[f+1]
                    nn=length(ntags[b])÷max(length(tags[b]),1)
                    for e in eachindex(tags[b])
                        push!(etags,Int(tags[b][e])); push!(fams,f)
                        for q in 1:np
                            nt=Int(ntags[b][(e-1)*nn+q])
                            push!(eind,get!(nodeid,nt,length(nodeid)+1))
                        end
                        push!(eptr,length(eind))
                    end
                end
            end
        end
    end
    return _mg_partition_graph_elements(etags,fams,eptr,eind,length(nodeid),nparts)
end

# makeGraph's element list (tags, families, CSR primary nodes) → Gmsh's
# partitions, METIS plus the topology correction.
function _mg_partition_graph_elements(etags,fams,eptr,eind,nnodes::Int,nparts::Int)
    ne=length(etags)
    ne==0 && return Dict{Int,Int}()
    meshdim=maximum(f->_MG_DIM[f+1],fams)
    nparts<=1 && return Dict(t=>1 for t in etags)
    # Graph::createDualGraph(false)
    nn=nnodes
    nptr=zeros(Int,nn+1)
    for j in 1:eptr[end]; nptr[eind[j]+1]+=1; end
    for i in 2:nn+1; nptr[i]+=nptr[i-1]; end
    nind=Vector{Int}(undef,eptr[end])
    fillp=copy(nptr)
    for i in 1:ne, j in eptr[i]+1:eptr[i+1]
        n=eind[j]; fillp[n]+=1; nind[fillp[n]]=i
    end
    xadj=zeros(Int64,ne+1); adj=Int64[]
    marker=zeros(Int,ne); nbrs=Int[]
    for i in 1:ne
        empty!(nbrs)
        for j in eptr[i]+1:eptr[i+1]
            n=eind[j]
            for k in nptr[n]+1:nptr[n+1]
                e=nind[k]
                e==i && continue
                marker[e]==0 && push!(nbrs,e)
                marker[e]+=1
            end
        end
        for e in nbrs
            marker[e]>=_mg_common_nodes(fams[i],fams[e]) && push!(adj,e-1)
            marker[e]=0
        end
        xadj[i+1]=length(adj)
    end
    # fillDefaultWeights with the default -1 weights
    vwgt=Int64[_MG_DIM[f+1]==meshdim ? 1 : 0 for f in fams]
    epart=_mg_part_graph_recursive(xadj,adj,vwgt,nparts)
    # Check and correct the topology
    for i in 1:3, j in 1:ne
        dj=_MG_DIM[fams[j]+1]
        dj==meshdim && continue
        for k in xadj[j]+1:xadj[j+1]
            e=adj[k]+1
            if dj==_MG_DIM[fams[e]+1]-i && epart[j]!=epart[e]
                epart[j]=epart[e]
                break
            end
        end
    end
    return Dict(etags[i]=>Int(epart[i])+1 for i in 1:ne)
end

# The partitioner settings this port covers: Gmsh's defaults (recursive
# bisection, sorted heavy-edge matching, default imbalance, min-cut).
function _mg_gmsh_default_options()
    get(OPTIONS,"Mesh.MetisAlgorithm",1.0)==1 || return false
    get(OPTIONS,"Mesh.MetisEdgeMatching",2.0)==2 || return false
    get(OPTIONS,"Mesh.MetisMaxLoadImbalance",-1.0)<0 || return false
    get(OPTIONS,"Mesh.MetisObjective",1.0)==1 || return false
    return true
end

# The same partition for a classified model mesh (a `.geo` PartitionMesh):
# makeGraph's order from the classification's cell owners, returned as the
# dense assignment (`_cache_catalog` element order) the producers consume.
function _mg_gmsh_partition_assignment(mesh,class,nparts::Int)
    order_in_dim=((0,),(1,),(2,3),(4,5,6,7,8))
    catalog=_cache_catalog(mesh,class)
    total=sum((size(cells,2) for (_,_,_,cells,_) in catalog);init=0)
    etags=Int[]; fams=Int[]; eptr=Int[0]; eind=Int[]
    nodeid=Dict{Int,Int}()
    for d in 3:-1:0
        owners=Set{Int32}()
        for (msh,dim,_,_,own) in catalog
            dim==d && union!(owners,own)
        end
        for entity in sort!(collect(owners)), f in order_in_dim[d+1]
            for (msh,dim,offset,cells,own) in catalog
                (dim==d && _mg_family(msh)==f) || continue
                np=_MG_NPRIMARY[f+1]
                for column in axes(cells,2)
                    own[column]==entity || continue
                    push!(etags,offset+column); push!(fams,f)
                    for q in 1:np
                        push!(eind,get!(nodeid,Int(cells[q,column]),length(nodeid)+1))
                    end
                    push!(eptr,length(eind))
                end
            end
        end
    end
    parts=_mg_partition_graph_elements(etags,fams,eptr,eind,length(nodeid),nparts)
    assignment=zeros(Int32,total)
    for (index,part) in parts; assignment[index]=Int32(part); end
    return assignment
end
