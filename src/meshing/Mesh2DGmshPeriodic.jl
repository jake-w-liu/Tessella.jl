# The initial mesh `meshGeneratorPeriodic` (meshGFace.cpp) builds for an
# OpenCASCADE face with a period or a seam: the boundary points in the
# parameter plane (a seam node once per side, a pole once per position on its
# degenerate edge), perturbed by `randFactor·LC2D·rand()/RAND_MAX`, with a
# four-point box, triangulated by `DocRecord::MakeMeshWithPoints`, loaded into
# a BDS mesh face by face, the boundary recovered by swaps
# (`BDS_Mesh::recover_edge`), the exterior removed and the rest made Delaunay
# in the first fundamental form (`delaunayizeBDS`, which refuses a new edge
# between two seam points).

# `sys2x2` with its singularity answer.
@inline function _gmsh_sys2x2_solve(a,b,c,d,u,v)
    magnitude=a*a+d*d+b*b+c*c
    determinant=a*d-c*b
    (magnitude==0.0 || abs(determinant)/magnitude<1e-16) && return false,(0.0,0.0)
    reciprocal=1.0/determinant
    return true,((u*d-b*v)*reciprocal,(a*v-c*u)*reciprocal)
end

# `Intersect_Edges_2d`.
@inline function _gmsh_intersect_edges_2d(x1,y1,x2,y2,x3,y3,x4,y4)
    ok,x=_gmsh_sys2x2_solve(x2-x1,-(x4-x3),y2-y1,-(y4-y3),x3-x1,y3-y1)
    ok || return false
    return x[1]>=0.0 && x[1]<=1.0 && x[2]>=0.0 && x[2]<=1.0
end

# `BDS_Mesh::recover_edge`: swap the edges crossing (a, b) until it exists.
# Returns the edge, or 0 when it cannot be recovered.
function _gmsh_bds_recover_edge!(m::_GmshBDS,a::Int32,b::Int32)
    e=_gmsh_bds_find_edge(m,a,b)
    e!=0 && return e
    intersected=Int32[]
    ix=0
    while true
        empty!(intersected)
        for e in m.edges
            m.edge_deleted[e] && continue
            q1=m.edge_p1[e];q2=m.edge_p2[e]
            (q1==a || q1==b || q2==a || q2==b) && continue
            _gmsh_intersect_edges_2d(m.u[q1],m.v[q1],m.u[q2],m.v[q2],
                m.u[a],m.v[a],m.u[b],m.v[b]) && push!(intersected,e)
        end
        (isempty(intersected) || ix>300) && return _gmsh_bds_find_edge(m,a,b)
        success=false
        for e in intersected
            success=_gmsh_bds_swap!(m,e,false;recover=true)
            success && break
        end
        success || return Int32(0)
        ix+=1
    end
end

# `recur_tag`: flood `class` over faces joined by unclassified edges.
function _gmsh_bds_recur_tag!(m::_GmshBDS,classes::Vector{Int8},start::Int32,class::Int8)
    stack=Int32[start]
    while !isempty(stack)
        t=pop!(stack)
        classes[t]==0 || continue
        classes[t]=class
        for e in m.face_edges[t]
            faces=m.edge_faces[e]
            if m.edge_deg[e]<0 && length(faces)==2
                push!(stack,faces[1]==t ? faces[2] : faces[1])
            end
        end
    end
    return nothing
end

"""
    _gmsh_periodic_initial_bds(u, v, ids, deg, tag, loops, counterpart,
                               doc_h, doc_v, doc_data, box, embedded)

The BDS mesh of `meshGeneratorPeriodic` after edge recovery and exterior
removal. Points `1:length(u)` are the boundary BDS points (`ids` their BDS
numbers, `deg`/`tag` their model entity), `box` the four box corners; the
DocRecord points `(doc_h, doc_v)` carry the BDS point `doc_data` each. The
segments `embedded` lie inside the face and are kept as edges. When an
edge cannot be recovered, the segments that the triangulation lacked are
returned instead of the mesh: Gmsh halves those and tries again.
"""
function _gmsh_periodic_initial_bds(u::Vector{Float64},v::Vector{Float64},
        ids::Vector{Int},deg::Vector{Int8},tag::Vector{Int},
        loops::Vector{Vector{Int32}},counterpart::Vector{Int32},
        doc_h::Vector{Float64},doc_v::Vector{Float64},doc_data::Vector{Int},
        box::NTuple{4,NTuple{2,Float64}},embedded=NTuple{2,Int32}[])
    m=_GmshBDS()
    n=length(u)
    for p in 1:n
        _gmsh_bds_add_point!(m,ids[p],u[p],v[p],0.0,0.0,0.0;deg=deg[p],tag=tag[p])
    end
    copyto!(m.counterpart,counterpart)
    for ip in 1:4
        _gmsh_bds_add_point!(m,-ip,box[ip][1],box[ip][2],0.0,0.0,0.0;deg=Int8(2),tag=0)
    end
    triangles=_gmsh_doc_triangulate(doc_h,doc_v,doc_data)
    lost=NTuple{2,Int32}[]
    triangles===nothing && return lost
    for (a,b,c) in triangles
        _gmsh_bds_add_triangle!(m,Int32(a),Int32(b),Int32(c))
    end
    # The edge of a segment, 0 if swaps cannot make it.
    function edge!(a,b)
        e=_gmsh_bds_find_edge(m,a,b)
        if e==0
            push!(lost,(a,b))
            e=_gmsh_bds_recover_edge!(m,a,b)
        end
        e==0 || (m.edge_deg[e]=1)
        return e
    end
    inner=[edge!(a,b) for (a,b) in embedded]
    around=[edge!(loop[j],loop[mod1(j+1,length(loop))]) for loop in loops for j in eachindex(loop)]
    (any(iszero,inner) || any(iszero,around)) && return lost
    # both sides of an embedded edge belong to the face
    for e in inner;m.edge_deg[e]=-1;end
    classes=zeros(Int8,length(m.face_edges))
    for t in m.triangles
        m.face_deleted[t] && continue
        if any(p->m.id[p]<0,_gmsh_bds_nodes(m,t))
            _gmsh_bds_recur_tag!(m,classes,t,Int8(1))
            break
        end
    end
    for e in m.edges
        faces=m.edge_faces[e]
        (m.edge_deg[e]>=0 && length(faces)==2) || continue
        if classes[faces[1]]==1
            _gmsh_bds_recur_tag!(m,classes,faces[2],Int8(2))
            break
        elseif classes[faces[2]]==1
            _gmsh_bds_recur_tag!(m,classes,faces[1],Int8(2))
            break
        end
    end
    for e in inner;m.edge_deg[e]=1;end
    for t in m.triangles
        if classes[t]==2
            m.face_g[t]=true
        else
            _gmsh_bds_del_face!(m,t)
        end
    end
    _gmsh_bds_cleanup!(m)
    for e in m.edges
        if isempty(m.edge_faces[e])
            _gmsh_bds_del_edge!(m,e)
        else
            m.edge_deg[e]<0 && (m.edge_deg[e]=2)
            for q in (m.edge_p1[e],m.edge_p2[e])
                (m.pdeg[q]<0 || m.pdeg[q]>m.edge_deg[e]) && (m.pdeg[q]=m.edge_deg[e];
                    m.ptag[q]=1)
            end
        end
    end
    _gmsh_bds_cleanup!(m)
    _gmsh_bds_swap_flat_faces!(m)
    for ip in 1:4
        m.pdeleted[n+ip]=true
    end
    return m
end

# The DocRecord points carry a perturbation of 1e-9 times the chart diagonal
# while the BDS points keep their exact parameters. The perturbed Delaunay
# triangulation can therefore join three points in a row of the boundary: a face
# without area in the parameter plane, or one that is turned over by the rounding
# of the parameters (a cylinder wall far from the origin). The insertion kernel's
# orientation invariant refuses both; Gmsh keeps them until a cavity removes them.
# Each one is swapped here across its long edge when the swap gives two proper
# faces: a flat face has its third point between the ends of that edge, and a
# face that is turned over lies on the same side of it as its neighbour. Seam runs
# make fans of such faces whose long edges border one another, so the sweep
# repeats while a swap succeeds.
function _gmsh_bds_swap_flat_faces!(m::_GmshBDS)
    swapped=false
    for _ in 1:length(m.triangles)
        changed=false
        for f in copy(m.triangles)
            m.face_deleted[f] && continue
            a,b,c=_gmsh_bds_nodes(m,f)
            at(p)=(m.u[p],m.v[p])
            side=Predicates.orient2(at(a),at(b),at(c))
            for (p,q,r) in ((a,b,c),(b,c,a),(c,a,b))
                side==0 && !_strictly_between(at(p),at(q),at(r)) && continue
                e=_gmsh_bds_find_edge(m,p,q)
                (e!=0 && m.edge_deg[e]!=1 && length(m.edge_faces[e])==2) || continue
                if side!=0
                    f0,f1=m.edge_faces[e]
                    s=_gmsh_bds_opposite(m,f0==f ? f1 : f0,p,q)
                    side*Predicates.orient2(at(p),at(q),at(s))>0 || continue
                end
                _gmsh_bds_swap!(m,e,false;recover=true) || continue
                changed=true
                break
            end
        end
        changed || break
        swapped=true
        _gmsh_bds_cleanup!(m)
    end
    return swapped
end

# `pointInsideParametricDomain(true_boundary, p, FAR)`: odd crossings of the
# segment (p, FAR) with the sampled boundary segments.
function _gmsh_point_inside_parametric_domain(boundary::Vector{NTuple{2,Float64}},
                                              p::NTuple{2,Float64},far::NTuple{2,Float64})
    count=0
    # A segment whose box misses the box of (p, FAR) cannot cross it
    # properly, so the two exact tests below would not count it.
    xlo=min(p[1],far[1]);xhi=max(p[1],far[1])
    ylo=min(p[2],far[2]);yhi=max(p[2],far[2])
    @inbounds for i in 1:2:length(boundary)
        p1=boundary[i];p2=boundary[i+1]
        (max(p1[1],p2[1])<xlo || min(p1[1],p2[1])>xhi ||
         max(p1[2],p2[2])<ylo || min(p1[2],p2[2])>yhi) && continue
        a=Predicates.orient2(p1,p2,p);b=Predicates.orient2(p1,p2,far)
        if a*b<0
            a=Predicates.orient2(p,far,p1);b=Predicates.orient2(p,far,p2)
            a*b<0 && (count+=1)
        end
    end
    return isodd(count)
end

"""
    _gmsh_cells_triangulation(x, y, cells, boundaries, internals=())

A `Triangulation` holding exactly `cells` (counter-clockwise rows in `x, y`),
closed by hull ghosts, with `boundaries` as its constrained segments and
`internals` as segments kept inside the domain.
"""
function _gmsh_cells_triangulation(x::Vector{Float64},y::Vector{Float64},
                                   cells::Vector{NTuple{3,Int32}},boundaries,internals=())
    T=Triangulation(copy(x),copy(y))
    for (a,b,c) in cells
        _newtri!(T,a,b,c)
    end
    unmatched=Dict{NTuple{2,Int32},Tuple{Int32,Int32}}()
    real_count=length(T.alive)
    for t in 1:real_count,k in 1:3
        a,b=_edge(T,t,k);key=_skey(a,b)
        if haskey(unmatched,key)
            previous,slot=pop!(unmatched,key)
            _setn!(T,t,k,previous);_setn!(T,previous,slot,t)
        else
            unmatched[key]=(Int32(t),Int32(k))
        end
    end
    for t in 1:real_count,k in 1:3
        _nbr(T,t,k)==0 || continue
        a,b=_edge(T,t,k)
        ghost=_newtri!(T,b,a,GHOST)
        _setn!(T,t,k,ghost);_setn!(T,ghost,3,t)
    end
    empty!(unmatched)
    for t in real_count+1:length(T.alive),k in 1:2
        a,b=_edge(T,t,k);key=_skey(a,b)
        if haskey(unmatched,key)
            previous,slot=pop!(unmatched,key)
            _setn!(T,t,k,previous);_setn!(T,previous,slot,t)
        else
            unmatched[key]=(Int32(t),Int32(k))
        end
    end
    isempty(unmatched) || throw(ArgumentError(
        "periodic initial mesh: cells do not form a closed hull"))
    for (a,b) in boundaries
        push!(T.seg,_skey(Int32(a),Int32(b)))
    end
    for (a,b) in internals
        key=_skey(Int32(a),Int32(b))
        key in T.seg || push!(T.internal,key)
    end
    T.last=Int32(1)
    _assert_consistent(T,"periodic initial mesh conversion")
    return T
end
