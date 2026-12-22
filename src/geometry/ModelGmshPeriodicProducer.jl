# ── OpenCASCADE face with a period or a seam: `meshGeneratorPeriodic` ───────
#
# `meshGFace` sends an OpenCASCADE face whose surface is periodic or which is
# bounded by a seam to `meshGeneratorPeriodic` (meshGFace.cpp): sphere,
# cylinder, cone and torus faces among them. Its boundary in the parameter
# plane comes from `buildConsecutiveListOfVertices`, which walks each curve
# loop and picks, curve by curve, the forward or reversed node list and the
# `reparamOnFace` side (1 or -1) that continues the previous one; a seam node
# therefore appears once per side and a pole once per end of its degenerate
# curve. Those BDS points, perturbed by the C runtime's `rand()`, and a box are
# triangulated by `DocRecord`, the boundary recovered by swaps, the exterior
# removed and the rest made Delaunay (`Mesh2D._gmsh_periodic_initial_bds`).
# Every second copy of a node becomes a temporary vertex (it takes a node
# number), `bowyerWatsonFrontal` refines with frontal points inside
# `true_boundary`, the copies are folded onto their nodes (cells that collapse
# at a pole disappear) and `laplaceSmoothing` moves the interior nodes,
# reading a seam neighbour at the copy nearest the moving node.

# The MVertex table of one face: boundary nodes as the lower products hold them.
struct _GmshPeriodicNodes
    tags::Vector{UInt64}
    owners::Vector{Tuple{Int,Int32}}
    parameters::NodeParameterColumn
    world::Vector{NTuple{3,Float64}}
    index::Dict{UInt64,Int}
    points::Dict{Int,Int}
end
_GmshPeriodicNodes()=_GmshPeriodicNodes(UInt64[],Tuple{Int,Int32}[],
    NodeParameterColumn(),NTuple{3,Float64}[],Dict{UInt64,Int}(),Dict{Int,Int}())

function _gmsh_periodic_node!(nodes::_GmshPeriodicNodes,mesh,row,caller)
    data=mesh.entity_data
    tag=data.external_node_tags[row]
    previous=get(nodes.index,tag,0)
    previous!=0 && return previous
    point=(Float64(mesh.coords[1,row]),Float64(mesh.coords[2,row]),Float64(mesh.coords[3,row]))
    all(isfinite,point) || throw(ArgumentError("$caller: actual lower node $tag is not finite"))
    owner=data.node_entities[row]
    parameter=data.node_parametric[row]
    push!(nodes.tags,tag);push!(nodes.owners,owner);push!(nodes.world,point)
    push!(nodes.parameters,parameter)
    position=length(nodes.tags);nodes.index[tag]=position
    owner[1]==0 && (nodes.points[Int(owner[2])]=position)
    return position
end

# One curve of a loop as `buildConsecutiveListOfVertices` reads it: the node
# rows from its begin vertex through its mesh vertices to its end vertex, their
# curve parameters, and their parameters on the face from both sides.
struct _GmshPeriodicCurve
    rows::Vector{Int}
    p::Vector{NTuple{2,Float64}}
    p_alt::Vector{NTuple{2,Float64}}
    seam::Bool
end

_gmsh_periodic_seam(geometry,curve::Int)=(e=get(geometry.pcurves,curve,nothing);
    e!==nothing && e.rev!==nothing)

function _gmsh_periodic_curve(nodes::_GmshPeriodicNodes,m::GeoModel,geometry,input,
                              curve::Int,lc::Float64,caller)
    a,b=m.curves[curve]
    rec=m.curve_geometry[curve]
    t0=Float64(rec.t0);t1=Float64(rec.t1)
    rows=Int[];params=Float64[]
    if get(rec,:occ,nothing)===:degenerate
        pa=get(nodes.points,a,0)
        if pa==0
            mesh=_model_mesh_product(input,0,a;caller)
            mesh!==nothing && mesh.entity_data!==nothing || return nothing
            pa=_gmsh_periodic_node!(nodes,mesh,1,caller)
        end
        append!(rows,(pa,pa));append!(params,(t0,t1))
    else
        mesh,curve_rows,blocks=_gmsh_native_surface_curve_rows(input,curve,caller)
        mesh.entity_data===nothing && return nothing
        visited=Int32[]
        for block in blocks
            block.msh==1 || return nothing
            append!(visited,vec(block.nodes))
        end
        unique!(visited)
        first_row=0;last_row=0
        interior=Tuple{Float64,Int}[]
        for node in visited
            row=curve_rows[node]
            position=_gmsh_periodic_node!(nodes,mesh,row,caller)
            owner=nodes.owners[position]
            if owner[1]==0
                Int(owner[2])==a && (first_row=position)
                Int(owner[2])==b && (last_row=position)
            elseif owner==(1,Int32(curve))
                parameter=nodes.parameters[position]
                (parameter===nothing || isempty(parameter)) && return nothing
                push!(interior,(parameter[1],position))
            else
                return nothing
            end
        end
        (first_row==0 || last_row==0) && return nothing
        sort!(interior;by=first)
        push!(rows,first_row);push!(params,t0)
        for (t,position) in interior
            push!(rows,position);push!(params,t)
        end
        push!(rows,last_row);push!(params,t1)
    end
    seam=_gmsh_periodic_seam(geometry,curve)
    p=NTuple{2,Float64}[_occ_edge_reparam_on_face(m,geometry,curve,t,1,lc,caller)
                        for t in params]
    p_alt=seam ? NTuple{2,Float64}[_occ_edge_reparam_on_face(m,geometry,curve,t,0,lc,caller)
                                   for t in params] : NTuple{2,Float64}[]
    return _GmshPeriodicCurve(rows,p,p_alt,seam)
end

@inline _gmsh_periodic_distance(a,b)=(x=a[1]-b[1];y=a[2]-b[2];sqrt(x*x+y*y))

# `buildConsecutiveListOfVertices` without the BDS part: the parameters and
# node rows of one loop, or `nothing` when the curves do not join within `tol`.
function _gmsh_periodic_consecutive(curves::Vector{_GmshPeriodicCurve},tol::Float64,
                                    seam_the_first::Bool)
    coords=NTuple{2,Float64}[];verts=Int[]
    for initial_dir in 0:1
        isempty(coords) || break
        for (i,c) in enumerate(curves)
            p=c.p;v=c.rows
            if i==1
                if initial_dir==0
                    coords=copy(c.seam && seam_the_first ? c.p_alt : p)
                    verts=copy(v)
                else
                    coords=reverse(c.seam && seam_the_first ? c.p_alt : p)
                    verts=reverse(v)
                end
                continue
            end
            p_rev=reverse(p);v_rev=reverse(v)
            back=coords[end]
            dist1=_gmsh_periodic_distance(back,p[1])
            dist2=_gmsh_periodic_distance(back,p_rev[1])
            choice=0
            if !c.seam
                if dist1<dist2 && dist1<tol
                    choice=1
                elseif dist2<dist1 && dist2<tol
                    choice=2
                end
            else
                p_alt_rev=reverse(c.p_alt)
                dist3=_gmsh_periodic_distance(back,c.p_alt[1])
                dist4=_gmsh_periodic_distance(back,p_alt_rev[1])
                if dist1<dist2 && dist1<dist3 && dist1<dist4 && dist1<tol
                    choice=1
                elseif dist2<dist1 && dist2<dist3 && dist2<dist4 && dist2<tol
                    choice=2
                elseif dist3<dist1 && dist3<dist2 && dist3<dist4 && dist3<tol
                    choice=3
                elseif dist4<dist1 && dist4<dist2 && dist4<dist3 && dist4<tol
                    choice=4
                end
            end
            if choice==0
                initial_dir==0 || return nothing
                empty!(coords);empty!(verts)
                break
            end
            pop!(coords);pop!(verts)
            append!(coords,choice==1 ? p : choice==2 ? p_rev :
                           choice==3 ? c.p_alt : reverse(c.p_alt))
            append!(verts,(choice==1 || choice==3) ? v : v_rev)
        end
    end
    length(verts)==length(coords) || return nothing
    isempty(verts) && return coords,verts
    _gmsh_periodic_distance(coords[end],coords[1])<tol || return nothing
    pop!(coords);pop!(verts)
    return coords,verts
end

# `SBoundingBox3d` arithmetic of the box: `makeCube` (unless the parameter
# box is very elongated) then `*= 3.5`, on (x, y, 0) points.
function _gmsh_periodic_box(lo::NTuple{3,Float64},hi::NTuple{3,Float64},du,dv)
    if du/dv<1200 && dv/du<1200
        len=(hi[1]-lo[1],hi[2]-lo[2],hi[3]-lo[3])
        cc=((lo[1]+hi[1])*0.5,(lo[2]+hi[2])*0.5,(lo[3]+hi[3])*0.5)
        hi=(cc[1]+1.0,cc[2]+1.0,cc[3]+1.0);lo=(cc[1]-1.0,cc[2]-1.0,cc[3]-1.0)
        sc=sqrt(len[1]*len[1]+len[2]*len[2]+len[3]*len[3])*0.5
        lo,hi=_gmsh_periodic_box_scale(lo,hi,sc)
    end
    lo,hi=_gmsh_periodic_box_scale(lo,hi,3.5)
    return ((lo[1],lo[2]),(lo[1],hi[2]),(hi[1],lo[2]),(hi[1],hi[2]))
end
function _gmsh_periodic_box_scale(lo,hi,s)
    c=((lo[1]+hi[1])*0.5,(lo[2]+hi[2])*0.5,(lo[3]+hi[3])*0.5)
    hi=ntuple(i->(hi[i]-c[i])*s+c[i],3);lo=ntuple(i->(lo[i]-c[i])*s+c[i],3)
    return lo,hi
end

# The chart `laplaceSmoothing` reads on such a face: a seam node's neighbour
# parameters are the copy nearest the moving node (`reparamMeshEdgeOnFace`).
struct _GmshPeriodicChart{C}
    chart::C
    alternates::Vector{Vector{NTuple{2,Float64}}}
end
_native_frame_lift(c::_GmshPeriodicChart)=_native_frame_lift(c.chart)
_native_smoothing_metric(c::_GmshPeriodicChart)=_native_smoothing_metric(c.chart)
@inline _surface_metric_lift(c::_GmshPeriodicChart,u,v)=_surface_metric_lift(c.chart,u,v)
function _native_smoothing_neighbor(c::_GmshPeriodicChart,s,neighbor,here)
    list=c.alternates[neighbor]
    isempty(list) && return (s.uv[1,neighbor],s.uv[2,neighbor])
    best=list[1]
    d=(best[1]-here[1])*(best[1]-here[1])+(best[2]-here[2])*(best[2]-here[2])
    for q in list
        d1=(q[1]-here[1])*(q[1]-here[1])+(q[2]-here[2])*(q[2]-here[2])
        d1<d && (best=q;d=d1)
    end
    return best
end

function _gmsh_native_periodic_admitted(m::GeoModel,tag::Int,algorithm)
    algorithm in (1,5,6) || return false
    geometry=get(m.surface_geometry,tag,nothing)
    (geometry!==nothing && hasproperty(geometry,:occ) && hasproperty(geometry,:pcurves) &&
     geometry.occ in (:sphere,:cylinder,:cone,:torus,:tensor_bspline,:tensor_bezier)) ||
        return false
    # A patch without period and seam belongs to `meshGenerator`.
    _model_nurbs_surface(geometry) && _brep_uperiod(geometry)==0 &&
        _brep_vperiod(geometry)==0 && !_gmsh_periodic_has_seam(m,tag) && return false
    # A natural face (no bounding wire) has no boundary to walk.
    hasproperty(geometry,:natural_bounds) && return false
    isempty(geometry.pcurves) && return false
    haskey(m.periodic,(2,tag)) && return false
    any(pair->first(pair)[1]==2 && abs(Int(last(pair).master_entity))==tag,
        m.periodic) && return false
    isempty(get(m.embeds,(2,tag),NTuple{2,Int}[])) || return false
    return true
end

# Whether the loops of Surface `tag` pass a Curve twice.
_gmsh_periodic_has_seam(m,tag)=
    !allunique(abs(c) for loop in m.surfaces[tag] for c in m.loops[loop])

# `trueBoundary`'s 300 samples of Curve `c` on one side of the face, as
# consecutive segment pairs. A function barrier: the face record arrives
# untyped, and every sample's parameter pair was boxed.
function _gmsh_periodic_true_boundary!(domain,m::GeoModel,geometry,c::Int,
                                       r0::Float64,r1::Float64,side::Int,lc,caller)
    previous=(0.0,0.0)
    for k in 0:299
        t=Float64(k)/299.0
        point=_occ_edge_reparam_on_face(m,geometry,c,r0+(r1-r0)*t,side,lc,caller)
        p=(Float64(point[1]),Float64(point[2]))
        k>0 && (push!(domain,previous);push!(domain,p))
        previous=p
    end
    return nothing
end

# The parameters `getAllParameters` lists for node `row` when it lies on a
# seam (both sides), or none.
function _gmsh_periodic_alternates(m::GeoModel,tag::Int,geometry,nodes,row,lc,caller)
    owner=nodes.owners[row]
    list=NTuple{2,Float64}[]
    if owner[1]==1
        curve=Int(owner[2])
        if _gmsh_periodic_seam(geometry,curve)
            t=nodes.parameters[row][1]
            push!(list,_occ_edge_reparam_on_face(m,geometry,curve,t,1,lc,caller))
            push!(list,_occ_edge_reparam_on_face(m,geometry,curve,t,0,lc,caller))
        end
    elseif owner[1]==0
        point=Int(owner[2])
        incident=Int[]
        for (ct,(a,b)) in m.curves
            (a==point || b==point) && push!(incident,ct)
        end
        sort!(incident)
        for ct in incident
            _gmsh_periodic_seam(geometry,ct) || continue
            a,b=m.curves[ct];rec=m.curve_geometry[ct]
            if a==point
                push!(list,_occ_edge_reparam_on_face(m,geometry,ct,Float64(rec.t0),0,lc,caller))
                push!(list,_occ_edge_reparam_on_face(m,geometry,ct,Float64(rec.t0),1,lc,caller))
            end
            if b==point
                push!(list,_occ_edge_reparam_on_face(m,geometry,ct,Float64(rec.t1),0,lc,caller))
                push!(list,_occ_edge_reparam_on_face(m,geometry,ct,Float64(rec.t1),1,lc,caller))
            end
        end
    end
    return list
end

# `reparamMeshVertexOnFace(v, gf, param)` with its default side.
function _gmsh_periodic_default_parameters(m::GeoModel,tag::Int,geometry,nodes,row,lc,caller)
    owner=nodes.owners[row]
    if owner[1]==1
        return _occ_edge_reparam_on_face(m,geometry,Int(owner[2]),
            nodes.parameters[row][1],1,lc,caller)
    end
    return _occ_vertex_reparam_on_face(m,tag,geometry,Int(owner[2]),1,lc)
end

# `isMeshValid` / `TRIANGLE_VALIDITY`: the sum of the surface normals at the
# three nodes' parameters against the triangle's normal.
function _gmsh_periodic_mesh_valid(geometry,mesh,physical)
    invalid=0
    for column in axes(mesh.tris,2)
        rows=(mesh.tris[1,column],mesh.tris[2,column],mesh.tris[3,column])
        N=(0.0,0.0,0.0)
        for row in rows
            N=N.+_occ_surface_normal(geometry,mesh.coords[1,row],mesh.coords[2,row])
        end
        N=Mesh2D._gmsh_normalize3(N)
        p=ntuple(k->ntuple(i->physical[i,rows[k]],3),3)
        c=Mesh2D._gmsh_cross3(Mesh2D._gmsh_sub3(p[2],p[1]),Mesh2D._gmsh_sub3(p[3],p[1]))
        Mesh2D._gmsh_dot3(N,c)<0 && (invalid+=1)
    end
    return invalid==0 || invalid==ntris(mesh)
end

# `orientMeshGFace`: the first triangle with a node inside the face (or, if
# none, the barycentre of the first triangle's parameters) compares its normal
# with `GFace::normal` there; a disagreement reverses the face mesh. Gmsh does
# this after Mesh3D, so the flip is recorded for the volume pass as the plane
# producer does.
function _gmsh_periodic_orientation(m,tag,geometry,mesh,physical,owners,caller)
    ntris(mesh)==0 && return mesh
    function element_normal(column)
        a,b,c=mesh.tris[1,column],mesh.tris[2,column],mesh.tris[3,column]
        p0=ntuple(i->physical[i,a],3);p1=ntuple(i->physical[i,b],3)
        p2=ntuple(i->physical[i,c],3)
        return Mesh2D._gmsh_cross3(Mesh2D._gmsh_sub3(p1,p0),Mesh2D._gmsh_sub3(p2,p0))
    end
    orient=0
    for column in axes(mesh.tris,2)
        for slot in 1:3
            row=mesh.tris[slot,column]
            owners[row]==(2,Int32(tag)) || continue
            nf=_occ_surface_normal(geometry,mesh.coords[1,row],mesh.coords[2,row])
            orient=Mesh2D._gmsh_dot3(element_normal(column),nf)>0.0 ? 1 : -1
            break
        end
        orient==0 || break
    end
    if orient==0
        u=0.0;v=0.0
        for slot in 1:3
            row=mesh.tris[slot,1]
            u+=mesh.coords[1,row];v+=mesh.coords[2,row]
        end
        nf=_occ_surface_normal(geometry,u*(1.0/3.0),v*(1.0/3.0))
        orient=Mesh2D._gmsh_dot3(element_normal(1),nf)>0.0 ? 1 : -1
    end
    orient>0 && return mesh
    _model_record_orientation_flip!(m,tag)
    return _reversed_surface_mesh(mesh,caller,tag)
end

"""
    _gmsh_native_periodic_surface(m, tag, options, input, high_water, caller; ...)

`meshGeneratorPeriodic` with Frontal-Delaunay (or Delaunay) on the OCC face
`tag`, or with MeshAdapt (`algorithm` 1); `nothing` when its boundary cannot be walked or recovered here (the
caller then keeps its previous producer), and `:invalid` when the mesh fails
`isMeshValid` (the caller then remeshes the face with MeshAdapt, as
`meshGFace` does under Mesh.AlgorithmSwitchOnFailure).
"""
function _gmsh_native_periodic_surface(m::GeoModel,tag::Int,options,input,high_water,
                                       caller;algorithm=6,size_field=nothing,
                                       element_high_water=UInt64(0))
    authority,limit=_gmsh_native_surface_lower_input(m,options,input,high_water,caller)
    geometry=m.surface_geometry[tag]
    chart=_GmshOCCChart(geometry,_GmshOCCLift(geometry),_GmshOCCFirstForm(geometry),tag,true)
    lc=Float64(options.ctx_lc)
    lo,hi=_occ_face_uv_bounds(m,geometry)
    du=hi[1]-lo[1];dv=hi[2]-lo[2]
    LC2D=sqrt(du*du+dv*dv)
    nodes=_GmshPeriodicNodes()
    # Non-degenerate curves first, so a pole finds its node among their ends.
    loop_curves=Vector{Vector{Int}}()
    for loop in m.surfaces[tag]
        push!(loop_curves,Int[abs(c) for c in m.loops[loop]])
    end
    curves=Dict{Int,_GmshPeriodicCurve}()
    for pass in 1:2,sequence in loop_curves,c in sequence
        haskey(curves,c) && continue
        degenerate=get(m.curve_geometry[c],:occ,nothing)===:degenerate
        (pass==1)==degenerate && continue
        record=_gmsh_periodic_curve(nodes,m,geometry,authority,c,lc,caller)
        record===nothing && return nothing
        curves[c]=record
    end
    # buildConsecutiveListOfVertices per loop, with growing tolerances.
    u=Float64[];v=Float64[];ids=Int[];deg=Int8[];etag=Int[];bds_node=Int[]
    loops=Vector{Vector{Int32}}()
    box_lo=(typemax(Float64),typemax(Float64),typemax(Float64))
    box_hi=(-typemax(Float64),-typemax(Float64),-typemax(Float64))
    total=0
    for sequence in loop_curves
        list=_GmshPeriodicCurve[curves[c] for c in sequence]
        found=nothing;tol=0.0
        for fact in (1.e-12,1.e-9,1.e-6,1.e-3,1.e-2,1.e-1)
            tol=fact*LC2D
            found=_gmsh_periodic_consecutive(list,tol,false)
            found===nothing || break
            found=_gmsh_periodic_consecutive(list,tol,true)
            found===nothing || break
        end
        found===nothing && return nothing
        coords,verts=found
        result=Int32[];count=0
        for i in eachindex(verts)
            node=verts[i];pp=0
            if nodes.owners[node][1]==0
                # A point already placed by an earlier loop of this face.
                for q in sortperm(ids)
                    bds_node[q]==node || continue
                    if _gmsh_periodic_distance(coords[i],(u[q],v[q]))<tol
                        pp=q;break
                    end
                end
            end
            if pp==0
                U,V=coords[i]
                push!(u,U);push!(v,V);push!(ids,count+total)
                owner=nodes.owners[node]
                push!(deg,Int8(owner[1]));push!(etag,Int(owner[2]));push!(bds_node,node)
                pp=length(u)
                box_lo=(min(box_lo[1],U),min(box_lo[2],V),min(box_lo[3],0.0))
                box_hi=(max(box_hi[1],U),max(box_hi[2],V),max(box_hi[3],0.0))
            end
            push!(result,Int32(pp))
            count+=1
        end
        total+=count
        push!(loops,result)
    end
    n=length(u)
    total<=3 && return nothing
    # _periodicCounterpart: consecutive BDS points (by number) of one node.
    by_id=sortperm(ids)
    counterpart=zeros(Int32,n)
    last_point=Dict{Int,Int}()
    for p in by_id
        q=get(last_point,bds_node[p],0)
        q==0 || (counterpart[p]=Int32(q);counterpart[q]=Int32(p))
        last_point[bds_node[p]]=p
    end
    # DocRecord points, perturbed in loop order, and the box.
    random=Mesh2D._GmshCrtRand(options.random_state[])
    factor=1e-9
    doc_h=Float64[];doc_v=Float64[];doc_data=Int[]
    for loop in loops,p in loop
        XX=factor*LC2D*Float64(Mesh2D._gmsh_crt_rand!(random))/Mesh2D._GMSH_RAND_MAX
        YY=factor*LC2D*Float64(Mesh2D._gmsh_crt_rand!(random))/Mesh2D._GMSH_RAND_MAX
        push!(doc_h,u[p]+XX);push!(doc_v,v[p]+YY);push!(doc_data,Int(p))
    end
    options.random_state[]=random.state
    box=_gmsh_periodic_box(box_lo,box_hi,du,dv)
    for ip in 1:4
        push!(doc_h,box[ip][1]);push!(doc_v,box[ip][2]);push!(doc_data,n+ip)
    end
    bds=Mesh2D._gmsh_periodic_initial_bds(u,v,ids,deg,etag,loops,counterpart,
        doc_h,doc_v,doc_data,box)
    bds===nothing && return nothing
    ground=chart.form
    background=_gmsh_chart_background(chart,m,tag,options,size_field,caller)
    # trueBoundary: 300 samples of every curve, both sides of a seam.
    domain=NTuple{2,Float64}[]
    if algorithm!=5
        for c in sort!(unique!(reduce(vcat,loop_curves)))
            rec=m.curve_geometry[c]
            r0=Float64(rec.t0);r1=Float64(rec.t1)
            for side in (_gmsh_periodic_seam(geometry,c) ? (0,1) : (0,))
                _gmsh_periodic_true_boundary!(domain,m,geometry,c,r0,r1,side,lc,caller)
            end
        end
    end
    if algorithm==1
        for q in 1:n
            bds.X[q],bds.Y[q],bds.Z[q]=chart.lift(u[q],v[q])
        end
        node=[bds_node;zeros(Int,4)]
        cells=_gmsh_meshadapt_cells!(m,tag,bds,node,q->nodes.owners[node[q]],
            q->nodes.world[node[q]],Int[],options,caller;lift=chart.lift,form=ground,
            background=_GmshMeshAdaptChartBackground(background),
            projection=_gmsh_meshadapt_projection(chart,m,tag,lc,caller),
            plane=false,size_field,domain,far=(hi[1]+1.21982512,hi[2]+1.8635436432))
        rows=[(tag=nodes.tags[r],owner=nodes.owners[r],parameter=nodes.parameters[r],
            retained=true,uv=_gmsh_periodic_default_parameters(m,tag,geometry,nodes,r,lc,caller),
            world=nodes.world[r]) for r in eachindex(nodes.tags)]
        product,physical=_gmsh_meshadapt_product(tag,bds,node,cells,rows,limit,
            element_high_water)
        return _gmsh_periodic_finish(m,tag,geometry,product,physical,caller)
    end
    Mesh2D._gmsh_bds_delaunayize!(bds,ground)
    faces=Mesh2D._gmsh_bds_faces(bds)
    # Equivalence: the first BDS point (by number) of a node keeps it; every
    # later one is a temporary vertex with a node number of its own.
    numbers=Vector{UInt64}(undef,n)
    real_row=collect(1:n)
    first_row=Dict{Int,Int}()
    next_number=limit
    for p in by_id
        node=bds_node[p]
        q=get(first_row,node,0)
        if q==0
            first_row[node]=p
            numbers[p]=nodes.tags[node]
        else
            real_row[p]=q
            next_number+=UInt64(1)
            numbers[p]=next_number
        end
    end
    world=NTuple{3,Float64}[nodes.world[bds_node[p]] for p in 1:n]
    cells=NTuple{3,Int32}[]
    for (a,b,c) in faces
        pa=(u[a],v[a]);pb=(u[b],v[b]);pc=(u[c],v[c])
        push!(cells,orient2(pa,pb,pc)>0 ? (a,b,c) : (a,c,b))
    end
    boundaries=Tuple{Int32,Int32}[]
    for loop in loops,j in eachindex(loop)
        push!(boundaries,(loop[j],loop[mod1(j+1,length(loop))]))
    end
    T=Mesh2D._gmsh_cells_triangulation(u,v,cells,boundaries)
    inside=trues(length(T.alive))
    for t in eachindex(T.alive)
        Mesh2D._is_ghost_tri(T,t) && (inside[t]=false)
    end
    # setLcs: shortest incident edge, skipping a node's own copy; then the
    # half-length floor of the 1-D mesh on each node's first copy.
    sizes=fill(-1.0,n)
    for (a,b,c) in faces,(i,j) in ((a,b),(a,c),(b,c))
        (real_row[j]==i && j!=i) && continue
        (real_row[i]==j && i!=j) && continue
        d=Mesh2D._gmsh_norm3(Mesh2D._gmsh_sub3(world[i],world[j]))
        (sizes[i]<0 || sizes[i]>d) && (sizes[i]=d)
        (sizes[j]<0 || sizes[j]>d) && (sizes[j]=d)
    end
    for (c,record) in curves
        get(m.curve_geometry[c],:occ,nothing)===:degenerate && continue
        rows=record.rows
        for k in 1:length(rows)-1
            ra=first_row[rows[k]];rb=first_row[rows[k+1]]
            half=0.5*Mesh2D._gmsh_norm3(Mesh2D._gmsh_sub3(world[ra],world[rb]))
            sizes[ra]<half && (sizes[ra]=half)
            sizes[rb]<half && (sizes[rb]=half)
        end
    end
    all(s->isfinite(s) && s>0,sizes) || return nothing
    far=(hi[1]+(hi[1]-lo[1]),hi[2]+(hi[2]-lo[2]))
    extend=_resolved_extend_from_boundary(m,2,tag)
    extend_boundary=extend>0 || extend==-2
    initial=Tuple{Int32,NTuple{3,Int32}}[(Int32(i),faces[i]) for i in eachindex(faces)]
    trace=Mesh2D._gmsh_surface_trace(T,inside,world,chart.lift,element_high_water,
        sizes,copy(sizes),extend_boundary;temporary_cells=0,
        metric=Mesh2D._GmshFirstFundamental(ground),initial,
        domain,far)
    insertion=refine!(T;min_angle_deg=0,gmsh_insertion=true,
        gmsh_algorithm=algorithm==5 ? :delaunay : :frontal,
        gmsh_extend_boundary=extend_boundary,
        vertex_sizes=sizes,vertex_bgm=copy(sizes),bgm_size=background,
        model_vertices=Int32[],
        gmsh_vertex_numbers=numbers,gmsh_vertex_high_water=next_number,
        return_vertex_numbers=true,_gmsh_surface_trace=trace)
    interior=insertion.interior;labels=insertion.vertex_numbers
    node_high_water=insertion.vertex_high_water
    # transferDataStructure: AllTris order, one orientation in the parameter
    # plane, then computeEquivalences folds the copies and renumbers.
    order=Int[t for t in eachindex(T.alive) if t<=length(interior) && interior[t]]
    radius=trace.radii
    priority=Vector{NTuple{3,UInt64}}(undef,length(T.alive))
    for t in order
        priority[t]=Mesh2D._gmsh_triangle_priority_numbers(labels,T,t)
    end
    sort!(order;lt=(a,b)->begin
        radius[a]>radius[b] && return true
        radius[a]<radius[b] && return false
        return priority[a]<priority[b]
    end)
    triangles=NTuple{3,Int32}[]
    reference=0.0
    for (k,t) in enumerate(order)
        a,b,c=Mesh2D._gmsh_surface_triangle_nodes(T,t,trace)
        z=(T.x[b]-T.x[a])*(T.y[c]-T.y[a])-(T.y[b]-T.y[a])*(T.x[c]-T.x[a])
        s=z>0 ? 1.0 : z<0 ? -1.0 : 0.0
        if k==1
            reference=s
        elseif reference*s<0
            b,c=c,b
        end
        a=a<=n ? Int32(real_row[a]) : a
        b=b<=n ? Int32(real_row[b]) : b
        c=c<=n ? Int32(real_row[c]) : c
        (a!=b && a!=c && b!=c) && push!(triangles,(a,b,c))
    end
    element_max=trace.element_high_water
    births=UInt64[element_max+UInt64(k) for k in eachindex(triangles)]
    element_max+=UInt64(length(triangles))
    # The product: retained boundary nodes and the inserted interior ones.
    used=falses(T.nreal)
    for t in triangles,q in t
        used[q]=true
    end
    rows=findall(used);mapping=zeros(Int32,T.nreal)
    mapping[rows]=Int32.(1:length(rows))
    N=length(rows)
    coords=Matrix{Float64}(undef,3,N);physical=Matrix{Float64}(undef,3,N)
    owners=Vector{Tuple{Int,Int32}}(undef,N)
    parameters=NodeParameterColumn(undef,N)
    tags=Vector{UInt64}(undef,N);retained=falses(N)
    alternates=Vector{Vector{NTuple{2,Float64}}}(undef,N)
    # Interior nodes have no seam copy; they share one empty list (the lists
    # are only read, by `_native_smoothing_neighbor`).
    no_alternates=NTuple{2,Float64}[]
    for (k,row) in enumerate(rows)
        if row<=n
            node=bds_node[row]
            uv=_gmsh_periodic_default_parameters(m,tag,geometry,nodes,node,lc,caller)
            coords[1,k]=uv[1];coords[2,k]=uv[2];coords[3,k]=0.0
            physical[:,k].=nodes.world[node]
            owners[k]=nodes.owners[node];parameters[k]=nodes.parameters[node]
            tags[k]=nodes.tags[node];retained[k]=true
            alternates[k]=_gmsh_periodic_alternates(m,tag,geometry,nodes,node,lc,caller)
        else
            coords[1,k]=T.x[row];coords[2,k]=T.y[row];coords[3,k]=0.0
            physical[:,k].=trace.world[row]
            owners[k]=(2,Int32(tag));parameters[k]=NodeParameter(T.x[row],T.y[row])
            tags[k]=labels[row]
            alternates[k]=no_alternates
        end
    end
    cells_matrix=Matrix{Int32}(undef,3,length(triangles))
    for (column,t) in enumerate(triangles),slot in 1:3
        cells_matrix[slot,column]=mapping[t[slot]]
    end
    product=_ModelSurfaceProduction(Mesh(coords;tris=cells_matrix),tags,owners,
        parameters,retained,UInt64(node_high_water),births,element_max)
    smoothing_chart=_GmshPeriodicChart(chart,alternates)
    product,physical=_gmsh_native_surface_smooth(m,tag,product,physical,smoothing_chart,caller)
    # meshGFace's isMeshValid: Gmsh remeshes the face with MeshAdapt when some,
    # but not all, triangles face against the surface normal (a torus at a
    # size above its tube, a cone with a small top radius). Without
    # Mesh.AlgorithmSwitchOnFailure it keeps the mesh.
    m.meshing.algorithm_switch_on_failure &&
        !_gmsh_periodic_mesh_valid(geometry,product.mesh,physical) && return :invalid
    return _gmsh_periodic_finish(m,tag,geometry,product,physical,caller)
end

# orientMeshGFace and the nodes' places in space.
function _gmsh_periodic_finish(m::GeoModel,tag::Int,geometry,product,physical,caller)
    # The record holds the parity of every reversal orientMeshGFace applies
    # after Mesh3D — the normal's flip and the Reverse constraint — for this
    # production of the face only.
    _model_clear_orientation_flip!(m,tag)
    mesh=_gmsh_periodic_orientation(m,tag,geometry,product.mesh,physical,
        product.node_owners,caller)
    if get(m.meshing.reverse,(2,tag),false)
        mesh=_reversed_surface_mesh(mesh,caller,tag)
        _model_record_orientation_flip!(m,tag)
    end
    nnodes(mesh)==length(product.node_tags) || throw(ArgumentError(
        "$caller: Surface[$tag] postprocessing changed the actual producer node set"))
    for row in axes(mesh.coords,2)
        mesh.coords[1,row]=physical[1,row];mesh.coords[2,row]=physical[2,row]
        mesh.coords[3,row]=physical[3,row]
    end
    diagnostic=validate(mesh)
    diagnostic.ok || throw(ErrorException(
        "$caller: invalid native periodic Surface[$tag] — "*join(diagnostic.messages,"; ")))
    return _ModelSurfaceProduction(mesh,product.node_tags,product.node_owners,
        product.node_parameters,product.retained_nodes,product.node_high_water,
        product.element_tags,product.element_high_water,product.birth_rows,nothing,
        product.source_node_updates,product.native_recombine_events,
        Dict{Int32,Vector{UInt64}}())
end
