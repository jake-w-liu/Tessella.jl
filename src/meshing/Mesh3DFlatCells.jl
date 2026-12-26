# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT

# Flat tetrahedra that swaps and smoothing leave: four nodes of the boundary almost in
# one plane, as between the two sides of a plate. Such a cell and the cells around it
# are replaced by a star of cells around a new node.

const _FLAT_TARGETS=(0.05,0.1,0.2,0.3)     # a cavity takes in what a new cell this bad stands on
const _FLAT_CAVITY=80                      # cells of a cavity at most
const _FLAT_STEPS=ntuple(k->(d=((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),(1,1,1),(-1,-1,-1),
    (1,-1,1),(-1,1,-1),(1,1,-1),(-1,-1,1),(-1,1,1),(1,-1,-1))[k];n=sqrt(sum(abs2,d));Float64.(d)./n),14)

# The least quality of the cells between the faces `(cell,face)` of a cavity and the
# node `P`, or -1 where one of them is turned over.
function _flat_star_quality(state,shell,P)
    worst=1.0
    for (index,face) in shell
        v=state.cells[index].vertices;apex=_GOPT_FACE_APEX[face]
        p=ntuple(k->k==apex ? P : _gopt_point(state,v[k]),Val(4))
        old=_orient3_value(ntuple(k->_gopt_point(state,v[k]),Val(4))...);new=_orient3_value(p...)
        (old>0.0)==(new>0.0) && old!=0.0 && new!=0.0 || return -1.0
        worst=min(worst,_gopt_gamma(p...)[1])
    end
    return worst
end

# The cells that the star around `P` replaces, from those in `cavity` on, and the faces
# around them. A cell is taken in where the new one on its face would be worse than
# `target`. `nothing` if the border of the mesh or a constraint is in the way.
function _flat_cavity(state,start,P,target)
    cavity=copy(start);shell=Tuple{Int32,Int}[];k=1
    while k<=length(cavity)
        index=cavity[k];k+=1;cell=state.cells[index]
        for face in 1:4
            next=cell.neighbors[face]
            next!=0 && next in cavity && continue
            next!=0 && _flat_star_quality(state,((index,face),),P)<target || continue
            length(cavity)<_FLAT_CAVITY || return nothing
            push!(cavity,next)
        end
    end
    for index in cavity, face in 1:4
        next=state.cells[index].neighbors[face]
        next!=0 && next in cavity || push!(shell,(index,face))
    end
    # nothing may vanish inside the cavity: no node, no embedded edge or face
    kept=Set{Int32}();edges=Set{Tuple{Int32,Int32}}()
    for (index,face) in shell
        a,b,c=(state.cells[index].vertices[s] for s in _GOPT_FACES[face])
        push!(kept,a,b,c);push!(edges,_gopt_edge(a,b),_gopt_edge(b,c),_gopt_edge(c,a))
    end
    for index in cavity
        v=state.cells[index].vertices
        all(in(kept),v) || return nothing
        isempty(state.embedded_edges) || all(_GOPT_EDGES) do (i,j)
            e=_gopt_edge(v[i],v[j]);!(e in state.embedded_edges) || e in edges
        end || return nothing
    end
    return cavity,shell
end

# The place for the new node near `P` where the worst cell of its star is best.
function _flat_best_place(state,shell,P)
    best=_flat_star_quality(state,shell,P);best>0.0 || return P,best
    size=minimum(shell) do (index,face)
        v=state.cells[index].vertices;s=_GOPT_FACES[face]
        minimum(_gopt_norm(_gopt_subtract(_gopt_point(state,v[s[i]]),_gopt_point(state,v[s[j]]))) for (i,j) in ((1,2),(2,3),(1,3)))
    end
    step=0.25size
    while step>0.01size
        moved=false
        for d in _FLAT_STEPS
            Q=P.+step.*d;quality=_flat_star_quality(state,shell,Q)
            quality>best && ((P,best,moved)=(Q,quality,true))
        end
        moved || (step/=2)
    end
    return P,best
end

# The best star that replaces the cell `index`: `(quality,cavity,shell,place)`. It starts
# at the middle of the cell or at the middle of one of its edges, with all cells around it.
function _flat_best_star(state,index,scratch)
    cell=state.cells[index];old=cell.quality;best=(old,Int32[],Tuple{Int32,Int}[],(0.0,0.0,0.0))
    middle(rows)=reduce((a,b)->a.+b,(_gopt_point(state,r) for r in rows))./length(rows)
    starts=Tuple{Vector{Int32},NTuple{3,Float64}}[(Int32[index],middle(cell.vertices))]
    for edge in 1:6
        found=_gopt_edge_cavity!(scratch,state,index,edge)
        found===nothing || _gopt_edge(found...) in state.embedded_edges && continue
        found===nothing || push!(starts,(copy(scratch.cavity),middle(found)))
    end
    for (start,P) in starts, target in _FLAT_TARGETS
        grown=_flat_cavity(state,start,P,target);grown===nothing && continue
        cavity,shell=grown
        Q,quality=_flat_best_place(state,shell,P)
        worst=minimum(k->state.cells[k].quality,cavity)
        worst>=old && quality>best[1] && (best=(quality,cavity,shell,Q))
    end
    return best
end

"""
Replace the tetrahedra of quality (gamma) below `limit` by stars around new nodes, the
worst first, where that makes the worst cell half as good again. Returns the mesh,
the row of the input for each node (0 for a new one) and the numbers of the cells.
"""
function _replace_flat_tetrahedra(mesh::Mesh;movable=nothing,limit::Float64=0.2,
        element_numbers=collect(UInt64,1:size(mesh.tets,2)),
        element_high_water=maximum(element_numbers;init=UInt64(0)),
        embedded_faces=Set{NTuple{3,Int32}}(),embedded_edges=Set{Tuple{Int32,Int32}}())
    state,active=_gopt_ingest(mesh,element_numbers,element_high_water,movable,embedded_faces,embedded_edges)
    flat=sort!([(state.cells[k].quality,k) for k in active if state.cells[k].quality<limit])
    nodes=size(mesh.coords,2);used=nodes;scratch=_GoptSwapScratch()
    isempty(flat) || (state.coords=hcat(state.coords,zeros(3,2length(flat)));append!(state.movable,trues(2length(flat))))
    for (_,index) in flat
        state.cells[index].deleted && continue
        old=state.cells[index].quality
        quality,cavity,shell,P=_flat_best_star(state,index,scratch)
        quality>=max(1.5old,1e-3) || continue
        used+=1;state.coords[:,used].=P
        fresh=Int32[];around=Int32[]
        for (k,face) in shell
            cell=state.cells[k];cell.neighbors[face]==0 || push!(around,cell.neighbors[face])
            vertices=Base.setindex(cell.vertices,Int32(used),_GOPT_FACE_APEX[face])
            push!(fresh,_gopt_new_cell!(state,vertices,_gopt_quality(state,vertices)[1],cell.physical))
        end
        for k in cavity
            _gopt_delete!(state.cells,k);_gopt_note_carriers!(state,state.cells[k].vertices,-1)
        end
        _gopt_connect!(state,vcat(unique!(around),fresh));append!(active,fresh)
    end
    state.coords=state.coords[:,1:used]
    product=_gopt_finish(state,mesh,active,0,0)
    return (;product.mesh,rows=[1:nodes;zeros(Int,used-nodes)],product.element_numbers,product.element_high_water)
end
