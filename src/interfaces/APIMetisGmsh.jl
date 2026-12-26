# SPDX-FileCopyrightText: 1997-2025 C. Geuzaine, J.-F. Remacle
# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT AND GPL-2.0-or-later
# Julia adaptation of Gmsh 4.15.2 src/mesh/meshPartition.cpp, 2026.
# See LICENSES/README.md and LICENSES/NOTICES.md.
using ..MetisBisection: _mg_part_graph_recursive, _mg_part_graph_kway, _MGRand, _mg_crand!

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
const _MG_NAMES=(:pnt,:lin,:tri,:qua,:tet,:hex,:pri,:pyr,:trih)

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

# makeGraph's element list (families, CSR primary nodes) → the partition of
# each element, METIS plus the topology correction.
function _mg_partition_graph_elements(fams,eptr,eind,nnodes::Int,nparts::Int;
                                      options=_gp_options((;)))
    ne=length(fams)
    nparts<=1 && return ones(Int32,ne)
    ne==0 && return Int32[]
    meshdim=maximum(f->_MG_DIM[f+1],fams)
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
    # fillDefaultWeights
    vwgt=Int64.(_gp_element_weights(Symbol[_MG_NAMES[f+1] for f in fams],options.weights))
    random=options.edge_matching==1
    ufactor=options.ufactor<0 ? _gp_default_ufactor(options.algorithm) : options.ufactor
    epart=options.algorithm==2 ?
        _mg_part_graph_kway(xadj,adj,vwgt,ones(Int64,length(adj)),nparts,Float32(1.0+0.001*ufactor);random) :
        _mg_part_graph_recursive(xadj,adj,vwgt,nparts;ufactor,random)
    _mg_correct_topology!(epart,Int[_MG_DIM[f+1] for f in fams],meshdim,
        j->(adj[k]+1 for k in xadj[j]+1:xadj[j+1]))
    return Int32[part+1 for part in epart]
end

# "Check and correct the topology" of meshPartition.cpp: a cell below the mesh dimension
# takes the part of a cell that it bounds. `neighbours(j)` gives the cells that share
# a side with the cell `j`.
function _mg_correct_topology!(part,dims,meshdim::Int,neighbours::F) where {F}
    for i in 1:3, j in eachindex(part)
        dims[j]==meshdim && continue
        for e in neighbours(j)
            if dims[j]==dims[e]-i && part[j]!=part[e]
                part[j]=part[e]
                break
            end
        end
    end
    return part
end

# The part of each element of a mesh. Gmsh's partitioner runs on a mesh whose elements
# belong to entities; Mesh.MetisAlgorithm = -1, a value of Tessella, takes a cheaper one.
function _mg_partition_assignment(mesh,class,nparts::Int;options=nothing)
    opts=_gp_options(options)
    class!==nothing && opts.algorithm>=0 &&
        return _mg_gmsh_partition_assignment(mesh,class,nparts;options=opts)
    return _partition_lower_inherit(_partition_elements(mesh,nparts;options),mesh)
end

# Partition a classified mesh as `gmsh.model.mesh.partition(nparts)` does: the 1-based
# partition of each element, in the order of `_cache_catalog`. makeGraph lists volumes
# (tet, hex, prism, pyramid, trihedron), surfaces (triangle, quadrangle), curves and
# points, entities by tag.
function _mg_gmsh_partition_assignment(mesh,class,nparts::Int;options=_gp_options((;)))
    catalog=_cache_catalog(mesh,class)
    assignment=zeros(Int32,sum((size(row[4],2) for row in catalog);init=0))
    order=Int[];fams=Int[];eptr=Int[0];eind=Int[]
    nodeid=zeros(Int,nnodes(mesh));used=0
    foreach(list->sizehint!(list,length(assignment)),(order,fams))
    sizehint!(eptr,length(assignment)+1)
    for d in 3:-1:0
        blocks=sort!([(_mg_family(row[1]),i) for (i,row) in enumerate(catalog)
            if row[2]==d && !isempty(row[4])])
        members=Dict{Int32,Vector{NTuple{3,Int32}}}()
        for (family,i) in blocks,(column,entity) in enumerate(catalog[i][5])
            push!(get!(()->NTuple{3,Int32}[],members,entity),(family,i,column))
        end
        for entity in sort!(collect(keys(members))),(family,i,column) in members[entity]
            _,_,offset,cells,_=catalog[i]
            push!(order,offset+column);push!(fams,family)
            for q in 1:_MG_NPRIMARY[family+1]
                row=cells[q,column]
                nodeid[row]==0 && (nodeid[row]=(used+=1))
                push!(eind,nodeid[row])
            end
            push!(eptr,length(eind))
        end
    end
    assignment[order]=_mg_partition_graph_elements(fams,eptr,eind,used,nparts;options)
    return assignment
end
