# SPDX-FileCopyrightText: 1997-2025 C. Geuzaine, J.-F. Remacle
# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT AND GPL-2.0-or-later
# Contains Gmsh 4.15.2 adaptations: geo/discreteFace.cpp (createGeometry,
# _createGeometryFromSTL, param::checkPlanar, point, closestPoint, firstDer,
# normal, intersectionWithCircle), geo/GModelParametrize.cpp
# (computeParametrization), geo/MEdge.cpp (SortEdgeConsecutive),
# numeric/Numeric.cpp (signedDistancePointTriangle, inv3x3, sys2x2).
# Julia adaptation/changes: Tessella contributors, 2026.
# Licenses apply to their respective portions; see LICENSES/README.md and NOTICES.md#gmsh.

# ---- discreteFace parametrization ------------------------------------------
#
# `discreteFace::createGeometry` maps the surface's triangulation harmonically
# onto the unit disk (`computeParametrization`, Floater's mean-value weights,
# the longest boundary loop fixed on the circle) and keeps the result apart
# from the mesh in `discreteFace::_param`: its own copy of the triangles in
# parameter space (`t2d`) and in space (`t3d`), a parameter-space locator
# (`oct`) and a spatial one (`rtree3d`). A planar patch replaces the disk by
# its mean-plane coordinates (`param::checkPlanar`). Every geometric query of
# the face — point, derivatives, normal, closest point, bounding box — reads
# this record, so the face mesh itself can be deleted and regenerated.
#
# Tessella stores the record as `m.surface_geometry[tag]` with the property
# `discrete_surface=true`, beside the discrete Curve snapshots that live in
# `m.curve_geometry`.

# Uniform bucket grid over triangle bounding boxes: the parameter-space
# `MElementOctree` (2-D, `dims[3]==1`) and the spatial `rtree3d`.
struct _DiscreteFaceGrid
    lo::NTuple{3,Float64}
    scale::NTuple{3,Float64}
    dims::NTuple{3,Int}
    start::Vector{Int32}
    items::Vector{Int32}
end

struct _DiscreteFaceParam
    # `stl_vertices_uv`: the harmonic map before the planar simplification.
    stl_uv::Vector{NTuple{2,Float64}}
    # `_param.v2d` (parameter vertices actually meshed) and `_param.v3d`.
    uv::Vector{NTuple{2,Float64}}
    xyz::Vector{NTuple{3,Float64}}
    triangles::Vector{NTuple{3,Int32}}
    bbox::NTuple{6,Float64}
    # `parBounds`: `param()`'s (-1,1) defaults unless `checkPlanar` set them.
    bounds::NTuple{4,Float64}
    planar::Bool
    grid2::_DiscreteFaceGrid
    grid3::_DiscreteFaceGrid
    # `stl_curvatures`: the two principal curvature vectors at every vertex;
    # empty when the surface was not classified before `createGeometry`.
    curvatures::Vector{NTuple{2,NTuple{3,Float64}}}
end

function _discrete_face_param(m::GeoModel,tag::Integer)
    geometry=get(m.surface_geometry,Int(tag),nothing)
    geometry!==nothing && hasproperty(geometry,:discrete_surface) &&
        geometry.discrete_surface || return nothing
    haskey(m.discrete,(2,Int(tag))) || return nothing
    return geometry.param::_DiscreteFaceParam
end

# ---- bucket grids ----------------------------------------------------------

function _discrete_face_grid(boxes::Vector{NTuple{6,Float64}},dimension::Int)
    lo=[Inf,Inf,Inf];hi=[-Inf,-Inf,-Inf]
    for box in boxes,axis in 1:3
        lo[axis]=min(lo[axis],box[axis]);hi[axis]=max(hi[axis],box[axis+3])
    end
    count=max(length(boxes),1)
    per_axis=max(1,round(Int,dimension==2 ? sqrt(count) : cbrt(count)))
    dims=ntuple(axis->axis<=dimension ? per_axis : 1,3)
    scale=ntuple(axis->begin
        span=hi[axis]-lo[axis]
        isfinite(span) && span>0 ? dims[axis]/span : 0.0
    end,3)
    origin=ntuple(axis->isfinite(lo[axis]) ? lo[axis] : 0.0,3)
    cell(axis,value)=clamp(floor(Int,(value-origin[axis])*scale[axis])+1,1,dims[axis])
    ncell=dims[1]*dims[2]*dims[3]
    counts=zeros(Int32,ncell+1)
    linear(i,j,k)=i+(j-1)*dims[1]+(k-1)*dims[1]*dims[2]
    for box in boxes
        for k in cell(3,box[3]):cell(3,box[6]),j in cell(2,box[2]):cell(2,box[5]),
                i in cell(1,box[1]):cell(1,box[4])
            counts[linear(i,j,k)+1]+=1
        end
    end
    start=Vector{Int32}(undef,ncell+1);start[1]=1
    for c in 1:ncell
        start[c+1]=start[c]+counts[c+1]
    end
    items=Vector{Int32}(undef,start[end]-1)
    fill_at=copy(start)
    for (index,box) in enumerate(boxes)
        for k in cell(3,box[3]):cell(3,box[6]),j in cell(2,box[2]):cell(2,box[5]),
                i in cell(1,box[1]):cell(1,box[4])
            c=linear(i,j,k)
            items[fill_at[c]]=Int32(index);fill_at[c]+=1
        end
    end
    return _DiscreteFaceGrid(origin,scale,dims,start,items)
end

@inline _discrete_face_grid_cell(grid::_DiscreteFaceGrid,axis,value)=
    clamp(floor(Int,(value-grid.lo[axis])*grid.scale[axis])+1,1,grid.dims[axis])

@inline function _discrete_face_grid_linear(grid::_DiscreteFaceGrid,i,j,k)
    return i+(j-1)*grid.dims[1]+(k-1)*grid.dims[1]*grid.dims[2]
end

# ---- computeParametrization -----------------------------------------------

# `SortEdgeConsecutive` over `MEdge`s given as (getVertex(0), getVertex(1));
# the adjacency map is ordered by node number (`MVertexPtrLessThan`).
function _discrete_face_sort_edge_consecutive(edges::Vector{NTuple{2,UInt64}})
    chains=Vector{UInt64}[]
    isempty(edges) && return chains
    adjacency=Dict{UInt64,Tuple{UInt64,UInt64}}()   # 0 is "nullptr"
    for (v0,v1) in edges
        for (a,b) in ((v0,v1),(v1,v0))
            pair=get(adjacency,a,nothing)
            if pair===nothing
                adjacency[a]=(b,UInt64(0))
            elseif pair[2]==0
                adjacency[a]=(pair[1],b)
            else
                return nothing
            end
        end
    end
    order=sort!(collect(keys(adjacency)))
    while !isempty(adjacency)
        start=UInt64(0)
        for key in order
            pair=get(adjacency,key,nothing)
            pair===nothing && continue
            start==0 && (start=key)
            if pair[2]==0
                start=key
                break
            end
        end
        pair=adjacency[start]
        previous=pair[2]==start ? pair[1] : pair[2]
        current=start
        chain=UInt64[]
        while true
            push!(chain,current)
            pair=get(adjacency,current,nothing)
            pair===nothing && return nothing
            delete!(adjacency,current)
            temp=current
            if pair[1]==previous
                current=pair[2]
            elseif pair[2]==previous
                current=pair[1]
            else
                break
            end
            previous=temp
            current==start && push!(chain,current)
            (current!=start && current!=0) || break
        end
        length(chain)>2 && chain[end-1]==chain[end] && pop!(chain)
        push!(chains,chain)
    end
    return chains
end

@inline _discrete_face_distance(a,b)=
    sqrt((a[1]-b[1])^2+(a[2]-b[2])^2+(a[3]-b[3])^2)

# `computeParametrization(triangles, ...)`: returns (nodes, uv, stl triangles)
# or `nothing` with the reason, as upstream's `Msg::Error` branches.
function _discrete_face_compute_parametrization(
        triangles::Vector{NTuple{3,UInt64}},coords::Dict{UInt64,NTuple{3,Float64}})
    isempty(triangles) && return nothing,"no triangles"
    node_index=Dict{UInt64,Int}();nodes=UInt64[]
    # std::map<MEdge, std::vector<MTriangle*>, MEdgeLessThan>: the key keeps
    # the vertex order of the first triangle that inserted it.
    edge_slot=Dict{NTuple{2,UInt64},Int}()
    edge_vertices=NTuple{2,UInt64}[];edge_tris=Vector{Int}[]
    for (t,tri) in enumerate(triangles)
        for j in 1:3
            v=tri[j]
            haskey(node_index,v) || (push!(nodes,v);node_index[v]=length(nodes))
            a=tri[j];b=tri[mod1(j+1,3)]
            key=a<b ? (a,b) : (b,a)
            slot=get(edge_slot,key,0)
            if slot==0
                push!(edge_vertices,(a,b));push!(edge_tris,Int[t])
                edge_slot[key]=length(edge_vertices)
            else
                push!(edge_tris[slot],t)
            end
        end
    end
    order=sortperm(edge_vertices;by=e->e[1]<e[2] ? e : (e[2],e[1]))
    boundary=NTuple{2,UInt64}[]
    for slot in order
        count=length(edge_tris[slot])
        if count==1
            push!(boundary,edge_vertices[slot])
        elseif count!=2
            return nothing,"Wrong topology of triangulation for parametrization: "*
                "one edge is incident to $count triangles"
        end
    end
    loops=_discrete_face_sort_edge_consecutive(boundary)
    loops===nothing && return nothing,"Wrong topology of boundary mesh for parametrization"
    (isempty(loops) || length(loops[1])<2) &&
        return nothing,"Invalid exterior boundary mesh for parametrization"
    point(v)=coords[v]
    loop=1;longest=0.0
    for (i,chain) in enumerate(loops)
        l=0.0
        for j in 2:length(chain)
            l+=_discrete_face_distance(point(chain[j]),point(chain[j-1]))
        end
        l>longest && (longest=l;loop=i)
    end
    reverse=true
    ref=(loops[loop][1],loops[loop][2])
    for tri in triangles
        for j in 1:3
            if tri[j]==ref[1] && tri[mod1(j+1,3)]==ref[2]
                reverse=false
                break
            end
        end
        reverse || break
    end
    # Upstream reverses `vs[0]`, not `vs[loop]`.
    reverse && reverse!(loops[1])
    n=length(nodes)
    u=zeros(n);v=zeros(n);bc=falses(n)
    outer=loops[loop]
    index=node_index[outer[1]]
    bc[index]=true;u[index]=1.0;v[index]=0.0
    current_length=0.0
    for i in 2:length(outer)-1
        current_length+=_discrete_face_distance(point(outer[i]),point(outer[i-1]))
        angle=2*pi*current_length/longest
        index=node_index[outer[i]]
        bc[index]=true;u[index]=cos(angle);v[index]=sin(angle)
    end
    rows=Int[];columns=Int[];values=Float64[]
    third(t,a,b)=begin
        tri=triangles[t]
        w=tri[1]
        (w==a || w==b) && (w=tri[2])
        (w==a || w==b) && (w=tri[3])
        w
    end
    nnz=0
    for slot in order
        e0,e1=edge_vertices[slot]
        for ij in 0:1
            v0=ij==0 ? e0 : e1;v1=ij==0 ? e1 : e0
            index0=node_index[v0]
            bc[index0] && continue
            index1=node_index[v1]
            p0=point(v0);p1=point(v1)
            e=(p1[1]-p0[1],p1[2]-p0[2],p1[3]-p0[3])
            ne=sqrt(e[1]*e[1]+e[2]*e[2]+e[3]*e[3])
            left=point(third(edge_tris[slot][1],v0,v1))
            a=(left[1]-p0[1],left[2]-p0[2],left[3]-p0[3])
            na=sqrt(a[1]*a[1]+a[2]*a[2]+a[3]*a[3])
            # The quotient can pass 1 by rounding in a needle triangle, where
            # C++'s acos gives NaN and Julia's throws.
            thetaL=acos(clamp((a[1]*e[1]+a[2]*e[2]+a[3]*e[3])/(na*ne),-1.0,1.0))
            thetaR=0.0
            if length(edge_tris[slot])==2
                right=point(third(edge_tris[slot][2],v0,v1))
                b=(right[1]-p0[1],right[2]-p0[2],right[3]-p0[3])
                nb=sqrt(b[1]*b[1]+b[2]*b[2]+b[3]*b[3])
                thetaR=acos(clamp((b[1]*e[1]+b[2]*e[2]+b[3]*e[3])/(nb*ne),-1.0,1.0))
            end
            c=(tan(0.5*thetaL)+tan(0.5*thetaR))/ne
            push!(rows,index0);push!(columns,index1);push!(values,-c)
            push!(rows,index0);push!(columns,index0);push!(values,c)
            nnz+=2
        end
    end
    if nnz>0
        for i in 1:length(outer)-1
            row=node_index[outer[i]]
            push!(rows,row);push!(columns,row);push!(values,1.0)
        end
        rhs_u=zeros(n);rhs_v=zeros(n)
        for i in 1:length(outer)-1
            row=node_index[outer[i]]
            rhs_u[row]+=u[row];rhs_v[row]+=v[row]
        end
        solved=_discrete_face_linear_solve(n,rows,columns,values,rhs_u,rhs_v)
        solved===nothing && return nothing,"parametrization linear solve failed"
        u,v=solved
    end
    return (nodes,[(u[i],v[i]) for i in 1:n],
            [NTuple{3,Int32}(Int32(node_index[w]) for w in tri) for tri in triangles]),""
end

# Upstream solves with PETSc's direct LU (`-ksp_type preonly -pc_type lu`).
# Dense LU reproduces that solution to rounding for the patch sizes STL
# classification produces; large patches use a sparse elimination.
function _discrete_face_linear_solve(n,rows,columns,values,rhs_u,rhs_v)
    n<=2000 || return _discrete_face_sparse_solve(n,rows,columns,values,rhs_u,rhs_v)
    A=zeros(n,n)
    for k in eachindex(values)
        A[rows[k],columns[k]]+=values[k]
    end
    factor=LinearAlgebra.lu(A;check=false)
    LinearAlgebra.issuccess(factor) || return nothing
    return factor\rhs_u,factor\rhs_v
end

# Gaussian elimination of the rows with the fewest entries first, which keeps the
# matrix of a surface mesh sparse. No pivoting is needed: a row has a positive
# diagonal and negative weights that add up to it, or it is that of a node on the
# boundary, with a diagonal alone. (Restarted GMRES did not converge on patches of
# some thousand nodes, and their Surfaces were refused.)
function _discrete_face_sparse_solve(n,rows,columns,values,rhs_u,rhs_v)
    u=Vector{Float64}(rhs_u);v=Vector{Float64}(rhs_v);diagonal=zeros(n)
    index=[Int32[] for _ in 1:n];entry=[Float64[] for _ in 1:n]
    for k in sortperm([(rows[k]-1)*n+columns[k] for k in eachindex(rows)])
        row,column,value=rows[k],columns[k],values[k]
        if row==column
            diagonal[row]+=value
        elseif !isempty(index[row]) && last(index[row])==column
            entry[row][end]+=value
        else
            push!(index[row],column);push!(entry[row],value)
        end
    end
    known=isempty.(index)
    for row in 1:n
        known[row] && (u[row]/=diagonal[row];v[row]/=diagonal[row])
    end
    for row in 1:n
        kept=0
        for (k,column) in enumerate(index[row])
            if known[column]
                u[row]-=entry[row][k]*u[column];v[row]-=entry[row][k]*v[column]
            else
                kept+=1;index[row][kept]=column;entry[row][kept]=entry[row][k]
            end
        end
        resize!(index[row],kept);resize!(entry[row],kept)
    end
    # Entry (i,j) needs room for (j,i).
    for row in 1:n,column in copy(index[row])
        place=searchsortedfirst(index[column],row)
        place<=length(index[column]) && index[column][place]==row && continue
        insert!(index[column],place,row);insert!(entry[column],place,0.0)
    end
    waiting=Vector{Int}[]                       # rows by their number of entries
    enqueue(row)=(count=length(index[row])+1;
        while length(waiting)<count;push!(waiting,Int[]);end;push!(waiting[count],row))
    foreach(row->known[row] || enqueue(row),1:n)
    done=copy(known);sequence=Int[];new_index=Int32[];new_entry=Float64[];least=1
    while least<=length(waiting)
        isempty(waiting[least]) && (least+=1;continue)
        pivot=pop!(waiting[least])
        (done[pivot] || length(index[pivot])+1!=least) && continue
        d=diagonal[pivot];isfinite(d) && d!=0 || return nothing
        done[pivot]=true;push!(sequence,pivot)
        across,weights=index[pivot],entry[pivot]
        for row in across
            own,held=index[row],entry[row]
            factor=held[searchsortedfirst(own,pivot)]/d
            u[row]-=factor*u[pivot];v[row]-=factor*v[pivot]
            empty!(new_index);empty!(new_entry);a=b=1
            while a<=length(own) || b<=length(across)
                left=a<=length(own) ? own[a] : typemax(Int32)
                right=b<=length(across) ? across[b] : typemax(Int32)
                if left<right
                    left==pivot || (push!(new_index,left);push!(new_entry,held[a]));a+=1
                elseif right<left
                    right==row ? (diagonal[row]-=factor*weights[b]) :
                        (push!(new_index,right);push!(new_entry,-factor*weights[b]))
                    b+=1
                else
                    push!(new_index,left);push!(new_entry,held[a]-factor*weights[b]);a+=1;b+=1
                end
            end
            index[row],new_index=new_index,own;entry[row],new_entry=new_entry,held
            enqueue(row);least=min(least,length(index[row])+1)
        end
    end
    for pivot in Iterators.reverse(sequence)
        for (column,weight) in zip(index[pivot],entry[pivot])
            u[pivot]-=weight*u[column];v[pivot]-=weight*v[column]
        end
        u[pivot]/=diagonal[pivot];v[pivot]/=diagonal[pivot]
    end
    return all(isfinite,u) && all(isfinite,v) ? (u,v) : nothing
end

# ---- _createGeometryFromSTL ------------------------------------------------

# `discreteFace::param::checkPlanar`: the mean plane of the t3d corners (one
# sample per corner, as upstream collects them), the `matchMeshTolerance`
# test, then plane coordinates for every parameter vertex.
function _discrete_face_check_planar(xyz,triangles,tolerance)
    samples=NTuple{3,Float64}[]
    sizehint!(samples,3*length(triangles))
    lo=(Inf,Inf,Inf);hi=(-Inf,-Inf,-Inf)
    for tri in triangles,j in 1:3
        p=xyz[tri[j]]
        push!(samples,p)
        lo=min.(lo,p);hi=max.(hi,p)
    end
    length(samples)>=3 || return nothing
    frame=_gmsh_native_plane_small_svd_frame(samples)
    center=zeros(3)
    for point in samples,axis in 1:3
        center[axis]+=point[axis]
    end
    for axis in 1:3;center[axis]/=length(samples);end
    a,b,c=frame.normal
    d=Mesh2D._gmsh_dot3((center[1],center[2],center[3]),frame.normal)
    diagonal=_discrete_face_distance(lo,hi)
    for p in samples
        F=a*p[1]+b*p[2]+c*p[3]-d
        abs(F)>tolerance*diagonal && return nothing
    end
    uv=Vector{NTuple{2,Float64}}(undef,length(xyz))
    origin=frame.origin
    for (index,p) in enumerate(xyz)
        t0=-(a*p[1]+b*p[2]+c*p[3]+d)/(a*a+b*b+c*c)
        projected=(p[1]+a*t0,p[2]+b*t0,p[3]+c*t0)
        offset=Mesh2D._gmsh_sub3(projected,origin)
        uv[index]=(Mesh2D._gmsh_dot3(offset,frame.first),
                   Mesh2D._gmsh_dot3(offset,frame.second))
    end
    return uv
end

function _discrete_face_build_param(stl_uv,xyz,triangles;tolerance=1e-6,
        curvatures=NTuple{2,NTuple{3,Float64}}[])
    lo=(Inf,Inf,Inf);hi=(-Inf,-Inf,-Inf)
    for p in xyz
        lo=min.(lo,p);hi=max.(hi,p)
    end
    planar_uv=_discrete_face_check_planar(xyz,triangles,tolerance)
    planar=planar_uv!==nothing
    uv=planar ? planar_uv : copy(stl_uv)
    bounds=(-1.0,1.0,-1.0,1.0)
    if planar
        umin=Inf;umax=-Inf;vmin=Inf;vmax=-Inf
        for tri in triangles,j in 1:3
            q=uv[tri[j]]
            umin=min(umin,q[1]);vmin=min(vmin,q[2])
            umax=max(umax,q[1]);vmax=max(vmax,q[2])
        end
        bounds=(umin,umax,vmin,vmax)
    end
    boxes2=NTuple{6,Float64}[]
    boxes3=NTuple{6,Float64}[]
    for tri in triangles
        a,b,c=uv[tri[1]],uv[tri[2]],uv[tri[3]]
        push!(boxes2,(min(a[1],b[1],c[1]),min(a[2],b[2],c[2]),0.0,
                      max(a[1],b[1],c[1]),max(a[2],b[2],c[2]),0.0))
        p,q,r=xyz[tri[1]],xyz[tri[2]],xyz[tri[3]]
        push!(boxes3,(min(p[1],q[1],r[1]),min(p[2],q[2],r[2]),min(p[3],q[3],r[3]),
                      max(p[1],q[1],r[1]),max(p[2],q[2],r[2]),max(p[3],q[3],r[3])))
    end
    return _DiscreteFaceParam(stl_uv,uv,xyz,triangles,(lo...,hi...),bounds,
        planar,_discrete_face_grid(boxes2,2),_discrete_face_grid(boxes3,3),curvatures)
end

# `discreteFace::createGeometry` for one record; `nothing` when upstream
# leaves `_param` empty.
function _discrete_face_create_geometry(record::DiscreteEntity,
        coords::Dict{UInt64,NTuple{3,Float64}};arguments...)
    triangles=NTuple{3,UInt64}[]
    for (index,msh) in enumerate(record.element_types)
        msh==2 || continue
        nodes=record.element_nodes[index]
        push!(triangles,(nodes[1],nodes[2],nodes[3]))
    end
    isempty(triangles) && return nothing
    for tri in triangles,node in tri
        haskey(coords,node) || return nothing
    end
    return _discrete_face_create_geometry(triangles,coords;arguments...)
end

function _discrete_face_create_geometry(triangles::Vector{NTuple{3,UInt64}},
        coords::Dict{UInt64,NTuple{3,Float64}};tolerance=1e-6,
        curvatures=Dict{NTuple{3,Float64},NTuple{2,NTuple{3,Float64}}}())
    result,_=_discrete_face_compute_parametrization(triangles,coords)
    result===nothing && return nothing
    nodes,stl_uv,stl_triangles=result
    xyz=NTuple{3,Float64}[coords[node] for node in nodes]
    known=!isempty(curvatures) && all(point->haskey(curvatures,point),xyz)
    return _discrete_face_build_param(stl_uv,xyz,stl_triangles;tolerance,
        curvatures=NTuple{2,NTuple{3,Float64}}[curvatures[point] for point in xyz if known])
end

# On a parametrized discrete face the curvature is that of the triangle at (u,v).
function (background::_GmshRuledSurfaceBackground{C,B,_DiscreteFaceParam})(u,v) where {C,B}
    curvature=maximum(_discrete_face_curvatures(background.triangle,Float64(u),Float64(v))[1:2])
    return _model_algorithm_size(background.background,
        _surface_metric_lift(background.chart,u,v)...,curvature)
end

# The geometry of a discrete Surface or Curve goes with an MSH 4.1 file in its
# `$Parametrizations` section (`Elements._MshParametrizations`), so a reopened
# file can be meshed again. `nothing` when no entity has one.
function _model_parametrizations(m::GeoModel)
    curves=Pair{Int32,Matrix{Float64}}[]
    surfaces=Pair{Int32,Tuple{Matrix{Float64},Matrix{Int32}}}[]
    for (dimension,tag) in sort!(collect(keys(m.discrete)))
        if dimension==1
            geometry=_model_discrete_curve_geometry(m,tag)
            geometry===nothing && continue
            push!(curves,Int32(tag)=>vcat(stack(geometry.points),geometry.parameters'))
        elseif dimension==2
            P=_discrete_face_param(m,tag)
            P===nothing && continue
            values=zeros(11,length(P.xyz))
            for column in axes(values,2)
                values[1:3,column].=P.xyz[column];values[4:5,column].=P.stl_uv[column]
                isempty(P.curvatures) && continue
                values[6:8,column].=P.curvatures[column][1]
                values[9:11,column].=P.curvatures[column][2]
            end
            push!(surfaces,Int32(tag)=>(values,stack(P.triangles).-Int32(1)))
        end
    end
    isempty(curves) && isempty(surfaces) && return nothing
    return Elements._MshParametrizations((curves,surfaces))
end

function _model_import_parametrizations!(m::GeoModel,data)
    for (tag,values) in data.curves
        record=get(m.discrete,(1,Int(tag)),nothing)
        (record===nothing || size(values,2)<2) && continue
        m.curve_geometry[Int(tag)]=_model_discrete_curve_snapshot(
            NTuple{3,Float64}[(p[1],p[2],p[3]) for p in eachcol(values)],values[4,:])
        record.geometry_parametrized=true
    end
    coords=nothing
    for (tag,(values,cells)) in data.surfaces
        record=get(m.discrete,(2,Int(tag)),nothing)
        (record===nothing || isempty(cells)) && continue
        curvatures=NTuple{2,NTuple{3,Float64}}[((p[6],p[7],p[8]),(p[9],p[10],p[11]))
            for p in eachcol(values)]
        # Zeros stand for curvatures that were not known.
        all(pair->all(iszero,pair[1]) && all(iszero,pair[2]),curvatures) && empty!(curvatures)
        param=_discrete_face_build_param(NTuple{2,Float64}[(p[4],p[5]) for p in eachcol(values)],
            NTuple{3,Float64}[(p[1],p[2],p[3]) for p in eachcol(values)],
            NTuple{3,Int32}[(c[1]+1,c[2]+1,c[3]+1) for c in eachcol(cells)];curvatures)
        m.surface_geometry[Int(tag)]=(discrete_surface=true,param=param)
        coords===nothing && (coords=Dict{UInt64,NTuple{3,Float64}}(
            node=>ntuple(axis->part.node_coords[axis,column],3)
            for part in Base.values(m.discrete) for (column,node) in enumerate(part.node_tags)))
        _discrete_face_store_parameters!(record,param,coords)
    end
    return nothing
end

# The parameters of the Surface's nodes: of a vertex of its triangles where the
# node is one, else of the closest point.
function _discrete_face_store_parameters!(record::DiscreteEntity,P::_DiscreteFaceParam,coords)
    vertices=Dict(point=>uv for (point,uv) in zip(P.xyz,P.uv))
    parameter(node)=(point=coords[node];collect(get(()->Tuple(
        _discrete_face_par_from_point(P,point)),vertices,point)))
    record.node_params=zeros(2,length(record.node_tags))
    for (column,node) in enumerate(record.node_tags)
        record.node_params[:,column].=parameter(node)
    end
    seen=Set(record.node_tags)
    for nodes in record.element_nodes,node in nodes
        node in seen && continue
        push!(seen,node)
        haskey(coords,node) && (record.aux_params[node]=parameter(node))
    end
    record.geometry_parametrized=true
    return nothing
end

# `computeDiscreteCurvatures`: the principal curvatures at the nodes of every
# discrete Surface, each Surface by itself.
function _find_discrete_curvatures!(m::GeoModel)
    curvatures=empty!(m.meshing.discrete_curvatures)
    records=_discrete_mesh_records_model(m)
    place=Dict{UInt64,NTuple{3,Float64}}()
    for (_,record) in records,(column,node) in enumerate(record.node_tags)
        place[node]=ntuple(axis->record.node_coords[axis,column],3)
    end
    for (key,record) in sort!(filter(pair->pair[1][1]==2,collect(records));by=first)
        rows=Dict{UInt64,Int32}();points=NTuple{3,Float64}[];corners=Int32[]
        for (type,nodes) in zip(record.element_types,record.element_nodes)
            type==2 && all(node->haskey(place,node),nodes) || continue
            for node in nodes
                push!(corners,get!(rows,node) do
                    push!(points,place[node]);Int32(length(points))
                end)
            end
        end
        found=triangle_mesh_curvatures(reshape(reinterpret(Float64,points),3,:),
            reshape(corners,3,:))
        for (point,value) in zip(points,found)
            curvatures[point]=value
        end
    end
    return nothing
end

# ---- queries -----------------------------------------------------------------

# `MYxyz2uvw` on a parameter triangle.
@inline function _discrete_face_local_uv(P::_DiscreteFaceParam,t,u,v)
    tri=P.triangles[t]
    p0=P.uv[tri[1]];p1=P.uv[tri[2]];p2=P.uv[tri[3]]
    m00=p1[1]-p0[1];m01=p2[1]-p0[1];m10=p1[2]-p0[2];m11=p2[2]-p0[2]
    r0=u-p0[1];r1=v-p0[2]
    det=m00*m11-m10*m01
    return (r0*m11-m01*r1)/det,(m00*r1-m10*r0)/det
end

# `_param.oct->find(u, v, 0, -1, true)`: a parameter triangle containing
# `(u,v)` within the reference-element tolerance, or 0.
function _discrete_face_locate(P::_DiscreteFaceParam,u::Float64,v::Float64)
    grid=P.grid2
    (isfinite(u) && isfinite(v)) || return 0
    i=_discrete_face_grid_cell(grid,1,u);j=_discrete_face_grid_cell(grid,2,v)
    c=_discrete_face_grid_linear(grid,i,j,1)
    tolerance=1e-6
    best=0;best_value=-Inf
    @inbounds for k in grid.start[c]:grid.start[c+1]-1
        t=grid.items[k]
        a,b=_discrete_face_local_uv(P,t,u,v)
        (isfinite(a) && isfinite(b)) || continue
        lowest=min(a,b,1.0-a-b)
        lowest>=0.0 && return Int(t)
        if a>=-tolerance && b>=-tolerance && a<=(1.0+tolerance)-b && lowest>best_value
            best=Int(t);best_value=lowest
        end
    end
    return best
end

# `discreteFace::point`: (x,y,z) and whether the triangle was found.
function _discrete_face_point(P::_DiscreteFaceParam,u::Float64,v::Float64)
    t=_discrete_face_locate(P,u,v)
    t==0 && return (1.e21,1.e21,1.e21),false
    a,b=_discrete_face_local_uv(P,t,u,v)
    tri=P.triangles[t]
    eval=(1.0-a-b,a,b)
    X=0.0;Y=0.0;Z=0.0
    for io in 1:3
        p=P.xyz[tri[io]]
        X+=p[1]*eval[io];Y+=p[2]*eval[io];Z+=p[3]*eval[io]
    end
    return (X,Y,Z),true
end

# `discreteFace::firstDer`.
function _discrete_face_first_derivatives(P::_DiscreteFaceParam,u::Float64,v::Float64)
    t=_discrete_face_locate(P,u,v)
    t==0 && return (1.0,0.0,0.0),(0.0,1.0,0.0)
    tri=P.triangles[t]
    x1=P.xyz[tri[1]];x2=P.xyz[tri[2]];x3=P.xyz[tri[3]]
    M3D=((x2[1]-x1[1],x3[1]-x1[1]),(x2[2]-x1[2],x3[2]-x1[2]),(x2[3]-x1[3],x3[3]-x1[3]))
    q1=P.uv[tri[1]];q2=P.uv[tri[2]];q3=P.uv[tri[3]]
    M2D=(((q3[2]-q1[2]),-(q3[1]-q1[1])),(-(q2[2]-q1[2]),(q2[1]-q1[1])))
    det=1.0/(M2D[1][1]*M2D[2][2]-M2D[2][1]*M2D[1][2])
    d(i,j)=begin
        s=0.0
        for k in 1:2
            s+=det*M3D[i][k]*M2D[k][j]
        end
        s
    end
    return (d(1,1),d(2,1),d(3,1)),(d(1,2),d(2,2),d(3,2))
end

# `discreteFace::normal`.
function _discrete_face_normal(P::_DiscreteFaceParam,u::Float64,v::Float64)
    t=_discrete_face_locate(P,u,v)
    t==0 && return (0.0,0.0,1.0)
    tri=P.triangles[t]
    x1=P.xyz[tri[1]];x2=P.xyz[tri[2]];x3=P.xyz[tri[3]]
    return Mesh2D._gmsh_normalize3(Mesh2D._gmsh_cross3(
        Mesh2D._gmsh_sub3(x2,x1),Mesh2D._gmsh_sub3(x3,x1)))
end

# `signedDistancePointTriangle`: (distance, closest point), or `nothing` for
# a degenerate triangle (upstream returns with `d` unset).
function _discrete_face_signed_distance(p1,p2,p3,p)
    t1=Mesh2D._gmsh_sub3(p2,p1);t2=Mesh2D._gmsh_sub3(p3,p1);t3=Mesh2D._gmsh_sub3(p3,p2)
    n=Mesh2D._gmsh_normalize3(Mesh2D._gmsh_cross3(t1,t2))
    n2t1=Mesh2D._gmsh_dot3(t1,t1);n2t2=Mesh2D._gmsh_dot3(t2,t2)
    n2t3=Mesh2D._gmsh_dot3(t3,t3)
    m=((t1[1],t2[1],-n[1]),(t1[2],t2[2],-n[2]),(t1[3],t2[3],-n[3]))
    det=m[1][1]*(m[2][2]*m[3][3]-m[2][3]*m[3][2])-
        m[1][2]*(m[2][1]*m[3][3]-m[2][3]*m[3][1])+
        m[1][3]*(m[2][1]*m[3][2]-m[2][2]*m[3][1])
    det==0.0 && return nothing
    ud=1.0/det
    i00=(m[2][2]*m[3][3]-m[2][3]*m[3][2])*ud
    i10=-(m[2][1]*m[3][3]-m[2][3]*m[3][1])*ud
    i20=(m[2][1]*m[3][2]-m[2][2]*m[3][1])*ud
    i01=-(m[1][2]*m[3][3]-m[1][3]*m[3][2])*ud
    i11=(m[1][1]*m[3][3]-m[1][3]*m[3][1])*ud
    i21=-(m[1][1]*m[3][2]-m[1][2]*m[3][1])*ud
    i02=(m[1][2]*m[2][3]-m[1][3]*m[2][2])*ud
    i12=-(m[1][1]*m[2][3]-m[1][3]*m[2][1])*ud
    i22=(m[1][1]*m[2][2]-m[1][2]*m[2][1])*ud
    pp1=Mesh2D._gmsh_sub3(p,p1)
    u=i00*pp1[1]+i01*pp1[2]+i02*pp1[3]
    v=i10*pp1[1]+i11*pp1[2]+i12*pp1[3]
    d=i20*pp1[1]+i21*pp1[2]+i22*pp1[3]
    sign=d>0 ? 1.0 : -1.0
    d==0.0 && (sign=1.0)
    along(a,e,t)=(a[1]+e[1]*t,a[2]+e[2]*t,a[3]+e[3]*t)
    if u>=0.0 && v>=0.0 && 1.0-u-v>=0.0
        close=(p1[1]+t1[1]*u+t2[1]*v,p1[2]+t1[2]*u+t2[2]*v,p1[3]+t1[3]*u+t2[3]*v)
        return d,close
    end
    t12=Mesh2D._gmsh_dot3(pp1,t1)/n2t1
    t13=Mesh2D._gmsh_dot3(pp1,t2)/n2t2
    pp2=Mesh2D._gmsh_sub3(p,p2)
    t23=Mesh2D._gmsh_dot3(pp2,t3)/n2t3
    d=1.e10;close=p1
    if t12>=0 && t12<=1.0
        q=along(p1,t1,t12)
        d=sign*min(abs(d),_discrete_face_distance(p,q));close=q
    end
    if t13>=0 && t13<=1.0
        q=along(p1,t2,t13)
        _discrete_face_distance(p,q)<abs(d) && (close=q)
        d=sign*min(abs(d),_discrete_face_distance(p,q))
    end
    if t23>=0 && t23<=1.0
        q=along(p2,t3,t23)
        _discrete_face_distance(p,q)<abs(d) && (close=q)
        d=sign*min(abs(d),_discrete_face_distance(p,q))
    end
    for q in (p1,p2,p3)
        if _discrete_face_distance(p,q)<abs(d)
            close=q
            d=sign*min(abs(d),_discrete_face_distance(p,q))
        end
    end
    return d,close
end

# `discreteFace::closestPoint(p, maxDistance)`: (xyz, uv, triangle).
function _discrete_face_closest_point(P::_DiscreteFaceParam,p::NTuple{3,Float64},
                                      max_distance::Float64=1e-6)
    grid=P.grid3
    candidates=Int32[]
    best=0;best_distance=1.e22;best_point=p
    radius=max_distance
    for _ in 1:2000
        lo=(p[1]-radius,p[2]-radius,p[3]-radius)
        hi=(p[1]+radius,p[2]+radius,p[3]+radius)
        empty!(candidates)
        for k in _discrete_face_grid_cell(grid,3,lo[3]):_discrete_face_grid_cell(grid,3,hi[3]),
                j in _discrete_face_grid_cell(grid,2,lo[2]):_discrete_face_grid_cell(grid,2,hi[2]),
                i in _discrete_face_grid_cell(grid,1,lo[1]):_discrete_face_grid_cell(grid,1,hi[1])
            c=_discrete_face_grid_linear(grid,i,j,k)
            for s in grid.start[c]:grid.start[c+1]-1
                push!(candidates,grid.items[s])
            end
        end
        sort!(candidates);unique!(candidates)
        best_distance=1.e22
        for t in candidates
            tri=P.triangles[t]
            a=P.xyz[tri[1]];b=P.xyz[tri[2]];c=P.xyz[tri[3]]
            # RTree overlap test on the triangle's bounding box.
            (min(a[1],b[1],c[1])<=hi[1] && max(a[1],b[1],c[1])>=lo[1] &&
             min(a[2],b[2],c[2])<=hi[2] && max(a[2],b[2],c[2])>=lo[2] &&
             min(a[3],b[3],c[3])<=hi[3] && max(a[3],b[3],c[3])>=lo[3]) || continue
            result=_discrete_face_signed_distance(a,b,c,p)
            result===nothing && continue
            d,close=result
            if abs(d)<best_distance
                best_distance=abs(d);best=Int(t);best_point=close
            end
        end
        best!=0 && break
        radius*=2.0
    end
    best==0 && return p,(0.0,0.0),0
    tri=P.triangles[best]
    x0=P.xyz[tri[1]];x1=P.xyz[tri[2]];x2=P.xyz[tri[3]]
    # `MElement::xyz2uvw` of the closest point on the linear triangle.
    e1=Mesh2D._gmsh_sub3(x1,x0);e2=Mesh2D._gmsh_sub3(x2,x0)
    r=Mesh2D._gmsh_sub3(best_point,x0)
    a11=Mesh2D._gmsh_dot3(e1,e1);a12=Mesh2D._gmsh_dot3(e1,e2);a22=Mesh2D._gmsh_dot3(e2,e2)
    b1=Mesh2D._gmsh_dot3(r,e1);b2=Mesh2D._gmsh_dot3(r,e2)
    det=a11*a22-a12*a12
    V=det==0 ? 0.0 : (b1*a22-a12*b2)/det
    W=det==0 ? 0.0 : (a11*b2-a12*b1)/det
    U=1.0-V-W
    q0=P.uv[tri[1]];q1=P.uv[tri[2]];q2=P.uv[tri[3]]
    uv=(U*q0[1]+V*q1[1]+W*q2[1],U*q0[2]+V*q1[2]+W*q2[2])
    xyz=(U*x0[1]+V*x1[1]+W*x2[1],U*x0[2]+V*x1[2]+W*x2[2],U*x0[3]+V*x1[3]+W*x2[3])
    return xyz,uv,best
end

# `discreteFace::parFromPoint`.
_discrete_face_par_from_point(P::_DiscreteFaceParam,p)=
    _discrete_face_closest_point(P,(Float64(p[1]),Float64(p[2]),Float64(p[3])),1e-6)[2]

# `discreteFace::intersectionWithCircle`: the frontal point on the circle of
# radius `R` about `p` in the plane normal to `n1 x n2`, searched in the
# parameter triangle at `uv` first and then in every triangle in order.
function _discrete_face_intersection_with_circle(P::_DiscreteFaceParam,n1,n2,p,R,uv)
    start=_discrete_face_locate(P,uv[1],uv[2])
    n=Mesh2D._gmsh_normalize3(Mesh2D._gmsh_cross3(n1,n2))
    N=length(P.triangles)
    first=start==0 ? 1 : 0
    for i in first:N
        t=i==0 ? start : i
        tri=P.triangles[t]
        v0=P.xyz[tri[1]];v1=P.xyz[tri[2]];v2=P.xyz[tri[3]]
        q0=P.uv[tri[1]];q1=P.uv[tri[2]];q2=P.uv[tri[3]]
        t1=Mesh2D._gmsh_sub3(v1,v0);t2=Mesh2D._gmsh_sub3(v2,v0)
        tn=Mesh2D._gmsh_normalize3(Mesh2D._gmsh_cross3(t1,t2))
        d=Mesh2D._gmsh_cross3(n,tn)
        Mesh2D._gmsh_norm3(d)<1.e-12 && continue
        d=Mesh2D._gmsh_normalize3(d)
        rhs=(Mesh2D._gmsh_dot3(n,p),Mesh2D._gmsh_dot3(v0,tn))
        x0=(0.0,0.0,0.0)
        m=((n[2],n[3]),(tn[2],tn[3]))
        if abs(m[1][1]*m[2][2]-m[2][1]*m[1][2])>1.e-12
            r=something(_discrete_face_sys2x2(m,rhs),(0.0,0.0))
            x0=(0.0,r[1],r[2])
        else
            m=((n[1],n[3]),(tn[1],tn[3]))
            if abs(m[1][1]*m[2][2]-m[2][1]*m[1][2])>1.e-12
                r=something(_discrete_face_sys2x2(m,rhs),(0.0,0.0))
                x0=(r[1],0.0,r[2])
            else
                m=((n[1],n[2]),(tn[1],tn[2]))
                r=_discrete_face_sys2x2(m,rhs)
                r===nothing && continue
                x0=(r[1],r[2],0.0)
            end
        end
        px=Mesh2D._gmsh_sub3(p,x0)
        a=1.0
        b=-2*Mesh2D._gmsh_dot3(d,px)
        c=Mesh2D._gmsh_dot3(px,px)-R*R
        delta=b*b-4*a*c
        delta>=0 || continue
        sign=Mesh2D._gmsh_dot3(n2,d)>0 ? 1.0 : -1.0
        ta=(-b+sign*sqrt(delta))/(2.0*a)
        tb=(-b-sign*sqrt(delta))/(2.0*a)
        for s in ((x0[1]+d[1]*ta,x0[2]+d[2]*ta,x0[3]+d[3]*ta),
                  (x0[1]+d[1]*tb,x0[2]+d[2]*tb,x0[3]+d[3]*tb))
            mat=((Mesh2D._gmsh_dot3(t1,t1),Mesh2D._gmsh_dot3(t1,t2)),
                 (Mesh2D._gmsh_dot3(t1,t2),Mesh2D._gmsh_dot3(t2,t2)))
            sv=Mesh2D._gmsh_sub3(s,v0)
            local_uv=_discrete_face_sys2x2(mat,(Mesh2D._gmsh_dot3(sv,t1),
                                                 Mesh2D._gmsh_dot3(sv,t2)))
            local_uv===nothing && (local_uv=(0.0,0.0))
            lu1,lu2=local_uv
            if lu1>=-1.e-6 && lu2>=-1.e-6 && 1.0-lu1-lu2>=-1.e-6
                w=1.0-lu1-lu2
                return (q0[1]*w+q1[1]*lu1+q2[1]*lu2,q0[2]*w+q1[2]*lu1+q2[2]*lu2)
            end
        end
    end
    return nothing
end

# `sys2x2`; `nothing` for the singular branch (upstream zeroes `res`).
function _discrete_face_sys2x2(m,b)
    norm=m[1][1]^2+m[2][2]^2+m[1][2]^2+m[2][1]^2
    det=m[1][1]*m[2][2]-m[2][1]*m[1][2]
    (norm==0.0 || abs(det)/norm<1.e-16) && return nothing
    ud=1.0/det
    return ((b[1]*m[2][2]-m[1][2]*b[2])*ud,(m[1][1]*b[2]-m[2][1]*b[1])*ud)
end

# `discreteFace::curvatures`. `_createGeometryFromSTL` lists the vectors of a
# triangle's corners as max, min, max, min, max, min and this function reads
# the second one at position 4 of the list: the value of the second corner.
function _discrete_face_curvatures(P::_DiscreteFaceParam,u::Float64,v::Float64)
    zero3=(0.0,0.0,0.0)
    isempty(P.curvatures) && return 0.0,0.0,zero3,zero3
    t=_discrete_face_locate(P,u,v)
    t==0 && return 0.0,0.0,zero3,zero3
    first_vector=P.curvatures[P.triangles[t][1]][1]
    second_vector=P.curvatures[P.triangles[t][2]][2]
    sizes=(hypot(first_vector...),hypot(second_vector...))
    direction(vector,size)=size>0 ? vector./size : vector
    return sizes...,direction(first_vector,sizes[1]),direction(second_vector,sizes[2])
end

# `query(u,v)` of every parameter pair, one after the other.
function _discrete_face_values(P::_DiscreteFaceParam,values,query)
    output=Float64[]
    for index in 1:2:length(values),part in query(values[index],values[index+1])
        append!(output,part)
    end
    return output
end

# ---- the chart the native surface producer meshes on -------------------------

struct _DiscreteFaceLift
    param::_DiscreteFaceParam
end
(lift::_DiscreteFaceLift)(u,v)=_discrete_face_point(lift.param,Float64(u),Float64(v))[1]
Mesh2D._gmsh_surface_point_succeeded(lift::_DiscreteFaceLift,u,v)=
    _discrete_face_locate(lift.param,Float64(u),Float64(v))!=0

# `buildMetric`: `firstDer` dot products.
struct _DiscreteFaceForm
    param::_DiscreteFaceParam
end
function (form::_DiscreteFaceForm)(u,v)
    du,dv=_discrete_face_first_derivatives(form.param,Float64(u),Float64(v))
    return (Mesh2D._gmsh_dot3(du,du),Mesh2D._gmsh_dot3(dv,du),Mesh2D._gmsh_dot3(dv,dv))
end
_gmsh_chart_du(form::_DiscreteFaceForm,u,v)=
    first(_discrete_face_first_derivatives(form.param,Float64(u),Float64(v)))

const _DiscreteFaceChart=_GmshRuledChart{_DiscreteFaceLift,_DiscreteFaceForm}

_discrete_face_chart(m::GeoModel,tag::Int,P::_DiscreteFaceParam)=
    _GmshRuledChart(_DiscreteFaceLift(P),_DiscreteFaceForm(P),tag,_model_lc(m),false)

# `reparamMeshVertexOnFace` on a DiscreteSurface: `parFromPoint` of the
# node's coordinates, whatever entity holds it.
function _gmsh_ruled_source_parameters(m::GeoModel,chart::_DiscreteFaceChart,
                                       owner,parameter,point,caller)
    return _discrete_face_par_from_point(chart.lift.param,point)
end

# `optimalPointFrontalB` on a DiscreteSurface (HXT build):
# `intersectionWithCircle` replaces `intersectCurveSurface`. Upstream's
# solution lands in a local `uv[2]` that shadows the caller's `newPoint`
# (discreteFace.cpp), so a successful intersection inserts the fast point
# itself and a failed one inserts nothing. A degenerate seed cell keeps the
# fast point. The generic method's trailing Newton workspace is accepted and
# unused, so the native insertion loop, which passes one, still dispatches here.
Mesh2D._gmsh_frontal_surface_point(fast,lift::_DiscreteFaceLift,v1,v2,v3,d,
                                   ::Mesh2D._GmshNewtonWorkspace)=
    Mesh2D._gmsh_frontal_surface_point(fast,lift,v1,v2,v3,d)
function Mesh2D._gmsh_frontal_surface_point(fast,lift::_DiscreteFaceLift,v1,v2,v3,d)
    middle=((v1[1]+v2[1])*0.5,(v1[2]+v2[2])*0.5,(v1[3]+v2[3])*0.5)
    edge=Mesh2D._gmsh_sub3(v2,v1)
    toward=Mesh2D._gmsh_sub3(v3,middle)
    n1=Mesh2D._gmsh_cross3(edge,toward)
    Mesh2D._gmsh_norm3(n1)<1e-12 && return fast
    n2=Mesh2D._gmsh_cross3(n1,edge)
    n1=Mesh2D._gmsh_normalize3(n1);n2=Mesh2D._gmsh_normalize3(n2)
    found=_discrete_face_intersection_with_circle(lift.param,n1,n2,middle,d,fast)
    return found===nothing ? nothing : (fast[1],fast[2])
end

# ---- discreteFace::mesh --------------------------------------------------------

# Boundary Curves in `gf->edges()` order: the classification's bound edges.
function _discrete_face_curves(m::GeoModel,tag::Int)
    record=m.discrete[(2,tag)]
    curves=Int[];seen=Set{Int}()
    for (dimension,curve) in record.boundary
        dimension==1 || continue
        curve=abs(curve)
        curve in seen && continue
        push!(curves,curve);push!(seen,curve)
    end
    return curves
end

# `orientMeshGFace` for a parametrized discrete face: the first cell with a
# vertex the face owns compares its normal with `discreteFace::normal` there.
function _discrete_face_orientation(P::_DiscreteFaceParam,mesh,owners,parameters,tag)
    owner=(2,Int32(tag))
    for (_,cells) in _surface_dim2_blocks(mesh),column in axes(cells,2)
        for slot in axes(cells,1)
            row=cells[slot,column]
            owners[row]==owner || continue
            uv=parameters[row]
            (uv===nothing || length(uv)<2) && continue
            nf=_discrete_face_normal(P,uv[1],uv[2])
            a=ntuple(k->mesh.coords[k,cells[1,column]],3)
            b=ntuple(k->mesh.coords[k,cells[2,column]],3)
            c=ntuple(k->mesh.coords[k,cells[3,column]],3)
            ne=Mesh2D._gmsh_cross3(Mesh2D._gmsh_sub3(b,a),Mesh2D._gmsh_sub3(c,a))
            return Mesh2D._gmsh_dot3(ne,nf)>0 ? 1 : -1
        end
    end
    return 0
end

# `isMeshValid`: the nodes' normals, each at `parFromPoint` of its position,
# against every triangle's; valid when no triangle or all of them disagree.
function _discrete_face_mesh_valid(P::_DiscreteFaceParam,mesh)
    points=[(mesh.coords[1,row],mesh.coords[2,row],mesh.coords[3,row]) for row in 1:nnodes(mesh)]
    normals=[_discrete_face_normal(P,_discrete_face_par_from_point(P,p)...) for p in points]
    invalid=0;count=0
    for (msh,cells) in _surface_dim2_blocks(mesh)
        msh==2 || continue
        for (a,b,c) in eachcol(cells)
            count+=1
            n=Mesh2D._gmsh_normalize3(normals[a].+normals[b].+normals[c])
            p1=points[a];p2=points[b];p3=points[c]
            Mesh2D._gmsh_dot3(n,Mesh2D._gmsh_cross3(Mesh2D._gmsh_sub3(p2,p1),
                Mesh2D._gmsh_sub3(p3,p1)))<0 && (invalid+=1)
        end
    end
    return invalid==0 || invalid==count
end

# `discreteFace::closestPoint(p, guess)`: (u, v, x, y, z).
struct _DiscreteFaceProjection
    param::_DiscreteFaceParam
end
function (projection::_DiscreteFaceProjection)(x,_)
    # The centroid of a ring without area: no place, the point stays.
    all(isfinite,x) || return (NaN,NaN,x...)
    xyz,uv,_=_discrete_face_closest_point(projection.param,x,1e-1)
    return (uv[1],uv[2],xyz[1],xyz[2],xyz[3])
end

function _discrete_face_meshadapt(m,tag,P,source,chart,limit,options,caller;
                                  size_field,element_high_water)
    return _gmsh_meshadapt_production(m,tag,source,limit,options,caller;
        lift=chart.lift,form=chart.form,plane=false,discrete=true,
        normal=_GmshSurfaceNormal((u,v)->_discrete_face_first_derivatives(P,u,v)),
        background=_GmshMeshAdaptBackground(
            _ModelAlgorithmBackgroundSize(m,2,tag,options,size_field,caller)),
        projection=_DiscreteFaceProjection(P),size_field,element_high_water)
end

# `recombineIntoQuads`, and the nodes at their places in space.
function _discrete_face_place(m,tag,source,chart,product,physical,recombine,caller)
    if recombine
        product,physical=_gmsh_native_surface_recombine(m,tag,product,physical,
            _embedded_protected_edges(product.mesh,source.x,source.y,source.internals),chart,caller;
            parametric=false)
    end
    nnodes(product.mesh)==length(product.node_tags) || throw(ArgumentError(
        "$caller: Surface[$tag] postprocessing changed the actual producer node set"))
    copyto!(product.mesh.coords,physical)
    return product
end

# `discreteFace::mesh` → `GFace::mesh` → `meshGenerator` on the stored
# parametrization: the ruled-chart producer with the discrete lift, metric,
# boundary reparametrization and frontal point.
function _discrete_face_surface_production(m::GeoModel,tag::Int,options,input,
        high_water,caller;algorithm=6,size_field=nothing,element_high_water=UInt64(0))
    P=_discrete_face_param(m,tag)
    P===nothing && throw(ArgumentError(
        "$caller: discrete Surface[$tag] has no parametrization"))
    algorithm in (1,3,5,6,7,8) || throw(ArgumentError(
        "$caller: mesh algorithm $algorithm on parametrized discrete Surface[$tag] " *
        "is not implemented; supported: 1 (MeshAdapt), 3 (initial mesh only), " *
        "5 (Delaunay), 6 (Frontal-Delaunay), 7 (BAMG), 8 (Frontal-Delaunay for Quads)"))
    recombine=_model_surface_recombined(m,tag)
    recombine && !(m.meshing.recombine_algo in (0,1)) && throw(ArgumentError(
        "$caller: Mesh.RecombinationAlgorithm=$(m.meshing.recombine_algo) on parametrized " *
        "discrete Surface[$tag] is not implemented; supported: 0 (simple) and 1 (blossom)"))
    authority,limit=_gmsh_native_surface_lower_input(m,options,input,high_water,caller)
    chart=_discrete_face_chart(m,tag,P)
    source=_gmsh_native_surface_source(m,tag,authority,chart,caller)
    embedded_points,_=_model_surface_embedding_tags(m,tag,caller)
    isempty(source.tags) && throw(ArgumentError(
        "$caller: discrete Surface[$tag] has no boundary mesh"))
    if algorithm==1
        product,physical=_discrete_face_meshadapt(m,tag,P,source,chart,limit,options,caller;
            size_field,element_high_water)
        product=_discrete_face_place(m,tag,source,chart,product,physical,recombine,caller)
        return _discrete_face_finish(m,tag,P,product,
            _gmsh_native_surface_curve_chains(source),caller)
    end
    ground=chart.form
    T,inside,initial=_gmsh_native_ruled_initial(source,tag,ground)
    curve_chains=_gmsh_native_surface_curve_chains(source)
    numbers=source.tags
    trace=nothing
    if length(source.tags)!=3 && algorithm!=3
        sizes=_gmsh_native_surface_vertex_sizes(T,inside,source,m,embedded_points)
        background=algorithm==7 ? Returns(GMSH_MAX_SIZE) : _GmshRuledSurfaceBackground(chart,
            _ModelAlgorithmBackgroundSize(m,2,tag,options,size_field,caller),
            options.from_curvature>0 ? P : nothing)
        background_sizes=copy(sizes)
        model_vertices=Int32[]
        for point in embedded_points
            row=source.point_positions[point]
            background_sizes[row]=algorithm==7 ? background(source.x[row],source.y[row]) :
                background.background(source.world[row]...)
            push!(model_vertices,Int32(row))
        end
        extend=algorithm==7 ? 1 : _resolved_extend_from_boundary(m,2,tag)
        trace=Mesh2D._gmsh_surface_trace(T,inside,source.world,chart.lift,
            element_high_water,sizes,background_sizes,extend>0 || extend==-2;
            temporary_cells=count(inside),
            metric=Mesh2D._GmshFirstFundamental(ground),initial,
            cross=_gmsh_source_cross_field(m,algorithm,source,
                (u,v)->_gmsh_chart_du(ground,u,v),caller))
        insertion=refine!(T;min_angle_deg=0,gmsh_insertion=true,
            gmsh_algorithm=_gmsh_refine_mode(algorithm),
            gmsh_extend_boundary=extend>0 || extend==-2,
            vertex_sizes=sizes,vertex_bgm=background_sizes,bgm_size=background,
            model_vertices=model_vertices,
            gmsh_vertex_numbers=source.tags,gmsh_vertex_high_water=limit,
            return_vertex_numbers=true,_gmsh_surface_trace=trace)
        algorithm==7 && ((T,insertion)=_gmsh_bamg_remesh!(m,tag,T,trace,source.tags,
            insertion.vertex_high_water,length(source.tags),ground,options,size_field,caller))
        inside=insertion.interior;numbers=insertion.vertex_numbers
        limit=insertion.vertex_high_water
    end
    product=_gmsh_native_surface_export(T,inside,numbers,source,chart,tag,limit;
        projected=true,trace)
    if trace===nothing
        cells=ntris(product.mesh)
        births=UInt64[element_high_water+UInt64(column) for column in 1:cells]
        product=_ModelSurfaceProduction(product.mesh,product.node_tags,
            product.node_owners,product.node_parameters,product.retained_nodes,
            product.node_high_water,births,element_high_water+UInt64(cells),
            product.birth_rows)
    end
    mesh=product.mesh
    physical=Matrix{Float64}(undef,3,nnodes(mesh))
    for row in axes(physical,2)
        original=get(source.positions,product.node_tags[row],0)
        physical[:,row].=original>0 ? source.world[original] :
            _surface_metric_lift(chart,mesh.coords[1,row],mesh.coords[2,row])
    end
    if trace!==nothing && !(algorithm==8 && recombine)
        product,physical=_gmsh_native_surface_smooth(m,tag,product,physical,chart,caller)
    end
    product=_discrete_face_place(m,tag,source,chart,product,physical,recombine,caller)
    # meshGFace::operator() re-meshes a face whose Delaunay mesh fails
    # `isMeshValid` with MeshAdapt.
    if algorithm!=3 && m.meshing.algorithm_switch_on_failure &&
            !_discrete_face_mesh_valid(P,product.mesh)
        product,physical=_discrete_face_meshadapt(m,tag,P,source,chart,product.node_high_water,
            options,caller;size_field,element_high_water=product.element_high_water)
        curve_chains=product.curve_chains
        product=_discrete_face_place(m,tag,source,chart,product,physical,recombine,caller)
    end
    return _discrete_face_finish(m,tag,P,product,curve_chains,caller)
end

# `orientMeshGFace`, the Reverse constraint and the certificate of a finished
# discrete-face mesh.
function _discrete_face_finish(m,tag,P,product,curve_chains,caller)
    mesh=product.mesh
    _discrete_face_orientation(P,mesh,product.node_owners,product.node_parameters,tag)<0 &&
        (mesh=_reversed_surface_mesh(mesh,caller,tag))
    get(m.meshing.reverse,(2,tag),false) &&
        (mesh=_reversed_surface_mesh(mesh,caller,tag))
    diagnostic=validate(mesh)
    diagnostic.ok || throw(ErrorException(
        "$caller: invalid discrete Surface[$tag] — "*join(diagnostic.messages,"; ")))
    return _ModelSurfaceProduction(mesh,product.node_tags,product.node_owners,
        product.node_parameters,product.retained_nodes,product.node_high_water,
        product.element_tags,product.element_high_water,product.birth_rows,nothing,
        product.source_node_updates,product.native_recombine_events,curve_chains)
end

function _discrete_face_mesh_model_surface(m::GeoModel,tag::Int,caller;
        size_field=nothing,_mesh_input=nothing,_mesh_node_high_water=nothing,
        _mesh_element_high_water=UInt64(0),_mesh1d_options=nothing,
        _return_surface_production=false)
    options=_model_algorithm_size_options(m,_mesh1d_options,caller)
    algorithm=_surface_mesh_algorithm(m,tag)
    production=_discrete_face_surface_production(m,tag,options,_mesh_input,
        _mesh_node_high_water,caller;algorithm,size_field,
        element_high_water=_mesh_element_high_water)
    return _return_surface_production ? production : production.mesh
end
