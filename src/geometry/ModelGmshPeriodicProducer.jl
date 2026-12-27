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
            mesh!==nothing && mesh.entity_data!==nothing || throw(ArgumentError(
                "$caller: Point[$a] has no mesh"))
            pa=_gmsh_periodic_node!(nodes,mesh,1,caller)
        end
        append!(rows,(pa,pa));append!(params,(t0,t1))
    else
        mesh,curve_rows,blocks=_gmsh_native_surface_curve_rows(input,curve,caller)
        mesh.entity_data===nothing && throw(ArgumentError(
            "$caller: the mesh of Curve[$curve] does not say which entity owns each node"))
        visited=Int32[]
        for block in blocks
            block.msh==1 || throw(ArgumentError(
                "$caller: the mesh of Curve[$curve] has elements that are not two-node lines"))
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
                (parameter===nothing || isempty(parameter)) && throw(ArgumentError(
                    "$caller: a node of Curve[$curve] has no parameter"))
                push!(interior,(parameter[1],position))
            else
                throw(ArgumentError(
                    "$caller: the mesh of Curve[$curve] has a node of entity $owner"))
            end
        end
        (first_row==0 || last_row==0) && throw(ArgumentError(
            "$caller: the mesh of Curve[$curve] does not reach its ends"))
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

# Whether `meshGeneratorPeriodic` meshes the OpenCASCADE face `tag`; a patch
# without period and seam belongs to `meshGenerator`. A face without a wire has
# the sides of its parameter rectangle as its boundary.
function _gmsh_periodic_face(m::GeoModel,tag::Int)
    geometry=m.surface_geometry[tag]
    return hasproperty(geometry,:natural_bounds) || !_model_nurbs_surface(geometry) ||
        _model_occ_angular_chart(geometry) || _brep_uperiod(geometry)>0 ||
        _brep_vperiod(geometry)>0 || _gmsh_periodic_has_seam(m,tag)
end

# `Geom_Surface::IsUPeriodic`/`IsVPeriodic` of a swept surface: a parameter
# that is an angle is periodic, however little of the turn the face covers.
function _model_occ_angular_chart(geometry)
    maps=get(geometry,:reparam,nothing)
    maps===nothing && return false
    angular(map)=map isa _ModelOCCScaledReparam ? angular(map.base) :
        map isa _ModelOCCConicReparam
    return angular(maps.u) || angular(maps.v)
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
function _gmsh_periodic_alternates(m::GeoModel,tag::Int,geometry,sheet,row,lc,caller)
    nodes=sheet.nodes;owner=nodes.owners[row]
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
    else
        # on a side of a face without a wire: every copy of the node
        copies=findall(==(row),sheet.node)
        length(copies)>1 && append!(list,((sheet.u[q],sheet.v[q]) for q in copies))
    end
    return list
end

# `reparamMeshVertexOnFace(v, gf, param)` with its default side.
function _gmsh_periodic_default_parameters(m::GeoModel,tag::Int,geometry,nodes,row,lc,caller)
    owner=nodes.owners[row]
    if owner[1]==1
        return _occ_edge_reparam_on_face(m,geometry,Int(owner[2]),
            nodes.parameters[row][1],1,lc,caller)
    elseif owner[1]==2
        p=nodes.parameters[row]
        return (p[1],p[2])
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
function _gmsh_periodic_orientation(m,tag,geometry,mesh,physical,inside,caller)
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
            inside(row) || continue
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

# A line of the 1-D mesh around a face: its two nodes, their parameters on the
# face as the line's Curve gives them, and whether that Curve is a seam.
const _GmshPeriodicLine=@NamedTuple{curve::Int,nodes::NTuple{2,Int},uv::NTuple{2,NTuple{2,Float64}},seam::Bool}

# The boundary of face `tag` in the parameter plane and the triangulation that
# `meshGeneratorPeriodic` starts from. Point `p` of the plane is a copy of node
# `node[p]`: a seam node has one per side, a pole one per end of its curve.
struct _GmshPeriodicSheet
    nodes::_GmshPeriodicNodes
    u::Vector{Float64}
    v::Vector{Float64}
    ids::Vector{Int}
    node::Vector{Int}
    loops::Vector{Vector{Int32}}
    lines::Vector{_GmshPeriodicLine}  # each once, Curve by Curve
    embedded::Vector{NTuple{2,Int32}} # the segments of embedded Curves
    vertices::Dict{Int,Int32}         # embedded Point => its point of the plane
    chains::Dict{Int32,Vector{UInt64}} # embedded Curve => its node tags in order
    bds::Mesh2D._GmshBDS
    lo::NTuple{2,Float64}
    hi::NTuple{2,Float64}
    boundary_tag::UInt64              # largest node tag so far
end

# buildConsecutiveListOfVertices per loop, with growing tolerances: the points
# of the plane, their nodes and the loops.
function _gmsh_periodic_walk(m::GeoModel,tag::Int,geometry,nodes,authority,LC2D,lc,caller)
    # Non-degenerate curves first, so a pole finds its node among their ends.
    loop_curves=[Int[abs(c) for c in m.loops[loop]] for loop in m.surfaces[tag]]
    curves=Dict{Int,_GmshPeriodicCurve}()
    degenerate(c)=get(m.curve_geometry[c],:occ,nothing)===:degenerate
    for pass in 1:2,sequence in loop_curves,c in sequence
        haskey(curves,c) || (pass==1)==degenerate(c) ||
            (curves[c]=_gmsh_periodic_curve(nodes,m,geometry,authority,c,lc,caller))
    end
    u=Float64[];v=Float64[];ids=Int[];node_of=Int[]
    loops=Vector{Vector{Int32}}()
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
        found===nothing && throw(ArgumentError(
            "$caller: the Curves of Surface[$tag] do not form a closed loop in its parameter plane"))
        coords,verts=found
        result=Int32[]
        for (i,node) in enumerate(verts)
            pp=0
            if nodes.owners[node][1]==0
                # A point already placed by an earlier loop of this face.
                pp=something(findfirst(q->node_of[q]==node &&
                    _gmsh_periodic_distance(coords[i],(u[q],v[q]))<tol,eachindex(node_of)),0)
            end
            if pp==0
                push!(u,coords[i][1]);push!(v,coords[i][2]);push!(ids,total+i-1);push!(node_of,node)
                pp=length(u)
            end
            push!(result,Int32(pp))
        end
        total+=length(verts)
        push!(loops,result)
    end
    lines=_GmshPeriodicLine[]
    for c in unique(reduce(vcat,loop_curves))
        (;rows,p,seam)=curves[c]
        degenerate(c) || append!(lines,((curve=c,nodes=(rows[k],rows[k+1]),uv=(p[k],p[k+1]),seam)
            for k in 1:length(rows)-1))
    end
    return u,v,ids,node_of,loops,lines,total
end

# The same for a face without a wire. Its nodes belong to the face; two points
# of the plane at one place in space are copies of one node.
function _gmsh_periodic_natural_walk(m::GeoModel,tag::Int,geometry,nodes,options,limit,caller)
    u=Float64[];v=Float64[];node_of=Int[]
    at=Dict{NTuple{3,Float64},Int}()
    _occ_natural_surface_scaffold!(m,tag,geometry,options,caller) do uv,world
        push!(u,uv[1]);push!(v,uv[2])
        push!(node_of,get!(at,world) do
            push!(nodes.tags,limit+UInt64(length(nodes.tags)+1))
            push!(nodes.owners,(2,Int32(tag)));push!(nodes.parameters,NodeParameter(uv...))
            push!(nodes.world,world)
            length(nodes.tags)
        end)
    end
    n=length(u)
    copies=Dict{NTuple{2,Int},Int}()
    around=[(p,mod1(p+1,n)) for p in 1:n]
    edge((p,q))=minmax(node_of[p],node_of[q])
    for line in around
        copies[edge(line)]=get(copies,edge(line),0)+1
    end
    lines=_GmshPeriodicLine[(curve=0,nodes=(node_of[p],node_of[q]),uv=((u[p],v[p]),(u[q],v[q])),
        seam=copies[edge((p,q))]>1) for (p,q) in unique(edge,around) if node_of[p]!=node_of[q]]
    return u,v,collect(0:n-1),node_of,[Int32.(1:n)],lines,n
end

# The lines on Curves as `_CrossedCurves` names them.
_gmsh_periodic_segments(nodes,lines)=Tuple{Int32,NTuple{2,UInt64}}[
    (Int32(line.curve),map(k->nodes.tags[k],line.nodes)) for line in lines if line.curve>0]

# The embedded entities of the face, added to the points of the plane: a node on
# the boundary is there already, on a seam once per side. The new points are
# classified on their entity with its tag negated, which keeps their size and
# their place in MeshAdapt. Returns the segments and the node tags of the
# embedded Curves and the points of the embedded Points.
function _gmsh_periodic_embed!(u,v,ids,node_of,class,entity,nodes,m::GeoModel,tag::Int,
                               geometry,authority,lo,hi,lc,caller)
    points,curves=_model_surface_embedding_tags(m,tag,caller)
    segments=NTuple{2,Int32}[];vertices=Dict{Int,Int32}();chains=Dict{Int32,Vector{UInt64}}()
    isempty(points) && isempty(curves) && return segments,vertices,chains
    periods=(_brep_uperiod(geometry),_brep_vperiod(geometry))
    # the copy of a chart point inside the parameters of the face
    into(p)=ntuple(k->periods[k]>0 ?
        p[k]-periods[k]*round((p[k]-(lo[k]+hi[k])/2)/periods[k]) : Float64(p[k]),2)
    lift=_GmshOCCLift(geometry);after=maximum(ids;init=-1)
    function place(node,uv,toward,owner)
        copies=findall(==(node),node_of)
        isempty(copies) || return Int32(argmin(q->_gmsh_periodic_distance((u[q],v[q]),toward),copies))
        world=nodes.world[node]
        _b3dist(lift(uv...),world)<=max(_OCC_CONFUSION,128eps(maximum(abs,world))) ||
            throw(ArgumentError("$caller: embedded node $(nodes.tags[node]) is off Surface[$tag]"))
        push!(u,uv[1]);push!(v,uv[2]);push!(ids,after+=1);push!(node_of,node)
        push!(class,Int8(owner[1]));push!(entity,-owner[2])
        return Int32(length(u))
    end
    for point in points
        mesh=_model_mesh_product(authority,0,point;caller)
        mesh!==nothing && mesh.entity_data!==nothing || throw(ArgumentError(
            "$caller: Point[$point] has no mesh"))
        node=_gmsh_periodic_node!(nodes,mesh,1,caller)
        uv=into(_occ_vertex_reparam_on_face(m,tag,geometry,point,1,lc))
        vertices[point]=place(node,uv,uv,(0,point))
    end
    for curve in curves
        get(m.curve_geometry[curve],:occ,nothing)===:degenerate && continue
        (;rows,p)=_gmsh_periodic_curve(nodes,m,geometry,authority,curve,lc,caller)
        # a boundary node on a seam is taken on the side that the Curve comes from
        rec=m.curve_geometry[curve];t0=Float64(rec.t0);t1=Float64(rec.t1)
        inner(s)=into(_occ_edge_reparam_on_face(m,geometry,curve,t0+s*(t1-t0),1,lc,caller))
        n=length(rows)
        row=[place(rows[k],into(p[k]),k==1 ? inner(1e-3) : k==n ? inner(1-1e-3) : into(p[k]),
                   (1,curve)) for k in 1:n]
        append!(segments,((row[k],row[k+1]) for k in 1:n-1))
        chains[curve]=nodes.tags[rows]
    end
    return segments,vertices,chains
end

function _gmsh_periodic_sheet(m::GeoModel,tag::Int,geometry,options,authority,limit,caller)
    lc=Float64(options.ctx_lc)
    lo,hi=NTuple{2,Float64}.(_occ_face_uv_bounds(m,geometry))
    du=hi[1]-lo[1];dv=hi[2]-lo[2]
    LC2D=sqrt(du*du+dv*dv)
    nodes=_GmshPeriodicNodes()
    natural=hasproperty(geometry,:natural_bounds)
    u,v,ids,node_of,loops,lines,total=natural ?
        _gmsh_periodic_natural_walk(m,tag,geometry,nodes,options,limit,caller) :
        _gmsh_periodic_walk(m,tag,geometry,nodes,authority,LC2D,lc,caller)
    total>=3 || throw(ArgumentError(
        "$caller: Surface[$tag] has only $total nodes on its boundary"))
    boundary=length(u)
    # the class of a point (on a Point or on a line) and its entity
    class=Int8[min(nodes.owners[k][1],1) for k in node_of]
    entity=Int[Int(nodes.owners[k][2]) for k in node_of]
    embedded,vertices,chains=_gmsh_periodic_embed!(u,v,ids,node_of,class,entity,nodes,m,tag,
        geometry,authority,lo,hi,lc,caller)
    n=length(u)
    # _periodicCounterpart: consecutive BDS points (by number) of one node.
    counterpart=zeros(Int32,n)
    last_point=Dict{Int,Int}()
    for p in sortperm(ids)
        q=get(last_point,node_of[p],0)
        q==0 || (counterpart[p]=Int32(q);counterpart[q]=Int32(p))
        last_point[node_of[p]]=p
    end
    # DocRecord points, perturbed in loop order, and the box. Gmsh scales the
    # perturbation, which is there to decide ties, by the diagonal alone: on a
    # face of 2π by 1e9 it then moves a point by up to a radian. It stays small
    # against the extent along each axis here.
    random=Mesh2D._GmshCrtRand(options.random_state[])
    factor=options.random_factor
    noise=map(extent->min(factor*LC2D,max(factor,1e-6)*extent),(du,dv))
    doc_h=Float64[];doc_v=Float64[];doc_data=Int[]
    for p in Iterators.flatten((boundary+1:n,Iterators.flatten(loops)))
        XX=noise[1]*Float64(Mesh2D._gmsh_crt_rand!(random))/Mesh2D._GMSH_RAND_MAX
        YY=noise[2]*Float64(Mesh2D._gmsh_crt_rand!(random))/Mesh2D._GMSH_RAND_MAX
        push!(doc_h,u[p]+XX);push!(doc_v,v[p]+YY);push!(doc_data,Int(p))
    end
    options.random_state[]=random.state
    box=_gmsh_periodic_box((minimum(u),minimum(v),0.0),(maximum(u),maximum(v),0.0),du,dv)
    for ip in 1:4
        push!(doc_h,box[ip][1]);push!(doc_v,box[ip][2]);push!(doc_data,n+ip)
    end
    bds=Mesh2D._gmsh_periodic_initial_bds(u,v,ids,class,entity,
        loops,counterpart,doc_h,doc_v,doc_data,box,embedded)
    if bds isa Vector
        lost=Set(minmax(nodes.tags[node_of[a]],nodes.tags[node_of[b]]) for (a,b) in bds)
        segments=filter(segment->minmax(segment[2]...) in lost,_gmsh_periodic_segments(nodes,lines))
        for (curve,chain) in chains,k in 1:length(chain)-1
            minmax(chain[k],chain[k+1]) in lost && push!(segments,(curve,(chain[k],chain[k+1])))
        end
        isempty(segments) && throw(ArgumentError("$caller: the boundary mesh of Surface[$tag] " *
            "crosses itself in the parameter plane; use a smaller mesh size"))
        throw(_CrossedCurves(tag,segments,false))
    end
    return _GmshPeriodicSheet(nodes,u,v,ids,node_of,loops,lines,embedded,vertices,chains,bds,lo,hi,
        natural ? limit+UInt64(length(nodes.tags)) : limit)
end

# The Delaunay triangles of the sheet: as the BDS mesh lists them, and turned
# counterclockwise in the plane.
function _gmsh_periodic_sheet_cells!(sheet::_GmshPeriodicSheet,metric)
    Mesh2D._gmsh_bds_delaunayize!(sheet.bds,metric)
    # Its test of a swap compares areas and lets rounding turn a flat face over.
    Mesh2D._gmsh_bds_swap_flat_faces!(sheet.bds)
    faces=Mesh2D._gmsh_bds_faces(sheet.bds)
    at(p)=(sheet.u[p],sheet.v[p])
    return faces,NTuple{3,Int32}[orient2(at(a),at(b),at(c))>0 ? (a,b,c) : (a,c,b)
                                 for (a,b,c) in faces]
end

# At the pole the angular coordinate spans a full turn at a single point.
# Triangulating that rectangle in (u,v) connects even the shortest segments
# on the seam to the far rim. With curvature sizes this creates an expanding
# fan of nearly coincident splits. A complete cone admits a nonsingular
# construction: sweep the meshed generator around the axis, then connect
# adjacent rings in angular order. Reuse every node of the seam and rim.
function _gmsh_cone_rings(m,tag,geometry,sheet,chart,background,lc,element_high_water,caller)
    (;nodes,u,v,lo,hi,node)=sheet
    length(sheet.loops)==1 && isempty(sheet.embedded) && isempty(sheet.vertices) || return nothing
    bottom=geometry.r1<geometry.r2
    small,large=minmax(geometry.r1,geometry.r2)
    span=hi[1]-lo[1]
    abs(span-2π)<=64eps(2π) || return nothing
    length_v=hypot(geometry.height,geometry.r2-geometry.r1)
    tol=64eps(length_v)
    abs(lo[2])<=tol && abs(hi[2]-length_v)<=tol || return nothing
    tip=bottom ? lo[2] : hi[2]
    rim=bottom ? hi[2] : lo[2]
    left=sort!(findall(x->abs(x-lo[1])<=64eps(2π),u);by=i->abs(v[i]-tip))
    right=sort!(findall(x->abs(x-hi[1])<=64eps(2π),u);by=i->abs(v[i]-tip))
    base=sort!(findall(x->abs(x-rim)<=tol,v);by=i->u[i])
    inner=sort!(findall(x->abs(x-tip)<=tol,v);by=i->u[i])
    length(left)>=2 && length(base)>=4 && node[left]==node[right] &&
        (iszero(small) ? length(inner)==2 : length(inner)>=4) &&
        first(inner)==first(left) && last(inner)==first(right) &&
        first(base)==last(left) && last(base)==last(right) &&
        length(u)==length(base)+2length(left)+length(inner)-4 || return nothing
    # All angular edges of one ring have the same length in space. The
    # generator fixes the radial spacing and the field sets the target arc.
    # Reserve the diagonal of a square cell when sizing the angular edges.
    rows=[(tag=nodes.tags[r],owner=nodes.owners[r],parameter=nodes.parameters[r],
        retained=nodes.owners[r][1]<2,uv=_gmsh_periodic_default_parameters(m,tag,geometry,nodes,r,lc,caller),
        world=nodes.world[r]) for r in eachindex(nodes.tags)]
    bds=sheet.bds
    cells=NTuple{3,Int32}[]
    previous=iszero(small) ? Int32[first(left)] : Int32.(inner)
    angles=u[previous]
    for k in 2:length(left)
        q=left[k]
        if k==length(left)
            ring=Int32.(base)
            next_angles=u[base]
        else
            level=v[q]
            radius=small+(large-small)*(abs(level-tip)/length_v)
            step=abs(level-v[left[k-1]])
            step>0 || return nothing
            size=min(background(lo[1],level),step)
            n=max(3,ceil(Int,sqrt(2.0)*span*radius/size))
            ring=Int32[q]
            next_angles=collect(range(lo[1],hi[1];length=n+1))
            for j in 2:n
                a=next_angles[j]
                p=Mesh2D._gmsh_bds_add_point!(bds,bds.maxpoint+1,a,level,chart.lift(a,level)...)
                push!(ring,p)
            end
            push!(ring,right[k])
        end
        # Choose the shorter diagonal. At the tip the previous ring is
        # just the apex, and each step adds one triangle of its fan.
        i=j=1
        while i<length(previous) || j<length(ring)
            if j==length(ring) || (i<length(previous) &&
                    abs(angles[i+1]-next_angles[j])<=abs(next_angles[j+1]-angles[i]))
                push!(cells,(previous[i],ring[j],previous[i+1]))
                i+=1
            else
                push!(cells,(previous[i],ring[j],ring[j+1]))
                j+=1
            end
        end
        previous=ring
        angles=next_angles
    end
    product,physical=_gmsh_meshadapt_product(tag,bds,node,cells,rows,sheet.boundary_tag,element_high_water)
    return _gmsh_periodic_finish(m,tag,geometry,product,physical,sheet.boundary_tag,sheet.chains,caller)
end

"""
    _gmsh_native_periodic_surface(m, tag, options, input, high_water, caller; ...)

`meshGeneratorPeriodic` with Frontal-Delaunay (or Delaunay) on the OCC face
`tag`, or with MeshAdapt (`algorithm` 1); `:invalid` when the mesh fails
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
    sheet=_gmsh_periodic_sheet(m,tag,geometry,options,authority,limit,caller)
    (;nodes,u,v,loops,bds,lo,hi)=sheet
    bds_node=sheet.node;limit=sheet.boundary_tag
    by_id=sortperm(sheet.ids);n=length(u)
    # Gmsh takes three boundary nodes as the one triangle of the face
    n==3 && (algorithm=3)
    ground=chart.form
    background=_gmsh_chart_background(chart,m,tag,options,size_field,caller)
    # The cross field for right triangles also spans the narrow rim of
    # a frustum. Use its parallel circles and straight generators directly.
    # MeshAdapt can repeatedly halve the boundary at a cone's pole before
    # recombination. Sweep the existing seam instead of refining the cap too.
    if get(geometry,:occ,nothing)===:cone && algorithm in (1,5,6,8) &&
            (options.from_curvature>0 || (algorithm==1 && _model_surface_recombined(m,tag))) &&
            (algorithm==8 || iszero(geometry.r1) || iszero(geometry.r2)) &&
            options.inner_field===nothing && options.callback===nothing && size_field===nothing
        rings=_gmsh_cone_rings(m,tag,geometry,sheet,chart,background,lc,element_high_water,caller)
        rings===nothing || return rings
    end
    # trueBoundary: 300 samples of every curve, both sides of a seam.
    domain=NTuple{2,Float64}[]
    if algorithm in (1,6)
        for c in sort!(unique!(Int[abs(c) for loop in m.surfaces[tag] for c in m.loops[loop]]))
            rec=m.curve_geometry[c]
            r0=Float64(rec.t0);r1=Float64(rec.t1)
            for side in (_gmsh_periodic_seam(geometry,c) ? (0,1) : (0,))
                _gmsh_periodic_true_boundary!(domain,m,geometry,c,r0,r1,side,lc,caller)
            end
        end
        # without a wire: the parameter rectangle
        hasproperty(geometry,:natural_bounds) && append!(domain,
            (lo,(hi[1],lo[2]),(hi[1],lo[2]),hi,hi,(lo[1],hi[2]),(lo[1],hi[2]),lo))
    end
    if algorithm==1
        for q in 1:n
            bds.X[q],bds.Y[q],bds.Z[q]=chart.lift(u[q],v[q])
        end
        node=[bds_node;zeros(Int,4)]
        cells,folded=_gmsh_meshadapt_cells!(m,tag,bds,node,q->nodes.owners[node[q]],
            q->nodes.world[node[q]],q->nodes.parameters[node[q]],Int[],options,caller;
            lift=chart.lift,form=ground,
            background=_GmshMeshAdaptChartBackground(background),
            projection=_gmsh_meshadapt_projection(chart,m,tag,lc,caller),
            plane=false,normal=_gmsh_meshadapt_normal(chart),size_field,domain,
            far=(hi[1]+1.21982512,hi[2]+1.8635436432))
        # meshGeneratorPeriodic halves the whole boundary of a face that fails
        # here. That makes the face finer if the sizes extend from its boundary;
        # otherwise only the boundary would get finer, without end. A direct call
        # has no one to halve it and keeps the mesh.
        extend=_resolved_extend_from_boundary(m,2,tag)
        segments=_gmsh_periodic_segments(nodes,sheet.lines)
        folded && (extend>0 || extend==-2) && input!==nothing && options.max_retries>0 &&
            !isempty(segments) && throw(_CrossedCurves(tag,segments,true))
        rows=[(tag=nodes.tags[r],owner=nodes.owners[r],parameter=nodes.parameters[r],
            retained=nodes.owners[r][1]<2,uv=_gmsh_periodic_default_parameters(m,tag,geometry,nodes,r,lc,caller),
            world=nodes.world[r]) for r in eachindex(nodes.tags)]
        product,physical=_gmsh_meshadapt_product(tag,bds,node,cells,rows,limit,
            element_high_water)
        return _gmsh_periodic_finish(m,tag,geometry,product,physical,limit,sheet.chains,caller)
    end
    faces,cells=_gmsh_periodic_sheet_cells!(sheet,ground)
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
    boundaries=Tuple{Int32,Int32}[]
    for loop in loops,j in eachindex(loop)
        push!(boundaries,(loop[j],loop[mod1(j+1,length(loop))]))
    end
    initial_mesh=Mesh2D._gmsh_cells_triangulation(u,v,cells,boundaries,sheet.embedded)
    inside=[!Mesh2D._is_ghost_tri(initial_mesh,t) for t in eachindex(initial_mesh.alive)]
    # setLcs: shortest incident edge, skipping one between two copies of a node
    # (Gmsh only skips the first copy, and fails on a face that passes a pole
    # twice); then the
    # half-length floor of the 1-D mesh on each node's first copy.
    sizes=fill(-1.0,n)
    for (a,b,c) in faces,(i,j) in ((a,b),(a,c),(b,c))
        real_row[i]==real_row[j] && continue
        d=Mesh2D._gmsh_norm3(Mesh2D._gmsh_sub3(world[i],world[j]))
        (sizes[i]<0 || sizes[i]>d) && (sizes[i]=d)
        (sizes[j]<0 || sizes[j]>d) && (sizes[j]=d)
    end
    for (point,row) in sheet.vertices
        sizes[row]=min(sizes[row],_model_vertex_lc(m,point))
    end
    for line in sheet.lines
        ra,rb=map(node->first_row[node],line.nodes)
        half=0.5*Mesh2D._gmsh_norm3(Mesh2D._gmsh_sub3(world[ra],world[rb]))
        sizes[ra]<half && (sizes[ra]=half)
        sizes[rb]<half && (sizes[rb]=half)
    end
    all(s->isfinite(s) && s>0,sizes) || throw(ArgumentError(
        "$caller: the boundary mesh of Surface[$tag] has an edge without length"))
    far=(hi[1]+(hi[1]-lo[1]),hi[2]+(hi[2]-lo[2]))
    extend=_resolved_extend_from_boundary(m,2,tag)
    extend_boundary=extend>0 || extend==-2
    initial=Tuple{Int32,NTuple{3,Int32}}[(Int32(i),faces[i]) for i in eachindex(faces)]
    cross=nothing
    if algorithm==8
        cross=_gmsh_surface_cross_field(m,[tuple.(line.nodes,line.uv,
                map(node->nodes.world[node],line.nodes)) for line in sheet.lines if !line.seam],
            (p,q)->_gmsh_chart_du(ground,p,q),caller)
    end
    # Embedded points take the background size, all others that of their edges.
    background_sizes=copy(sizes);model_vertices=sort!(collect(Int32,values(sheet.vertices)))
    for row in model_vertices
        background_sizes[row]=background(u[row],v[row])
    end
    trace=Mesh2D._gmsh_surface_trace(initial_mesh,inside,world,chart.lift,element_high_water,
        sizes,background_sizes,extend_boundary;temporary_cells=0,
        metric=Mesh2D._GmshFirstFundamental(ground),initial,
        domain,far,cross)
    # Algorithm 3 keeps the initial mesh and BAMG starts from it.
    T,insertion=algorithm==3 ? (initial_mesh,(interior=inside,vertex_numbers=numbers,
        vertex_high_water=next_number)) :
      algorithm==7 ? _gmsh_bamg_remesh!(m,tag,initial_mesh,trace,numbers,next_number,n,ground,
        options,size_field,caller) :
      (initial_mesh,refine!(initial_mesh;min_angle_deg=0,gmsh_insertion=true,
        gmsh_algorithm=_gmsh_refine_mode(algorithm),
        gmsh_extend_boundary=extend_boundary,
        vertex_sizes=sizes,vertex_bgm=background_sizes,bgm_size=background,
        model_vertices,
        gmsh_vertex_numbers=numbers,gmsh_vertex_high_water=next_number,
        return_vertex_numbers=true,_gmsh_surface_trace=trace))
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
        push!(triangles,(a,b,c))
    end
    # vertices `_gmsh_fold_simple!` adds, numbered after those of `T`
    added=NTuple{2,Float64}[];added_world=NTuple{3,Float64}[]
    place(q)=q<=T.nreal ? (T.x[q],T.y[q]) : added[q-T.nreal]
    point(q)=q<=T.nreal ? NTuple{3,Float64}(trace.world[q]) : added_world[q-T.nreal]
    folded(q)=q<=n ? Int32(real_row[q]) : q
    # Interior nodes have no seam copy; they share one empty list (the lists
    # are only read, by `_native_smoothing_neighbor`).
    no_alternates=NTuple{2,Float64}[]
    # The smoothed product: retained boundary nodes and the interior ones.
    function assemble(plane)
        welded=filter!(allunique,[folded.(t) for t in plane])
        used=falses(T.nreal+length(added))
        for t in welded,q in t
            used[q]=true
        end
        rows=findall(used);mapping=zeros(Int32,length(used))
        mapping[rows]=Int32.(1:length(rows))
        N=length(rows);high=UInt64(node_high_water)
        coords=Matrix{Float64}(undef,3,N);world_rows=Matrix{Float64}(undef,3,N)
        owners=Vector{Tuple{Int,Int32}}(undef,N)
        parameters=NodeParameterColumn(undef,N)
        tags=Vector{UInt64}(undef,N);retained=falses(N)
        alternates=Vector{Vector{NTuple{2,Float64}}}(undef,N)
        for (k,row) in enumerate(rows)
            if row<=n
                node=bds_node[row]
                uv=_gmsh_periodic_default_parameters(m,tag,geometry,nodes,node,lc,caller)
                world_rows[:,k].=nodes.world[node]
                owners[k]=nodes.owners[node];parameters[k]=nodes.parameters[node]
                tags[k]=nodes.tags[node];retained[k]=owners[k][1]<2
                alternates[k]=_gmsh_periodic_alternates(m,tag,geometry,sheet,node,lc,caller)
            else
                uv=place(row)
                world_rows[:,k].=point(row)
                owners[k]=(2,Int32(tag));parameters[k]=NodeParameter(uv...)
                tags[k]=row<=T.nreal ? labels[row] : (high+=UInt64(1))
                alternates[k]=no_alternates
            end
            coords[1,k]=uv[1];coords[2,k]=uv[2];coords[3,k]=0.0
        end
        cells_matrix=Matrix{Int32}(undef,3,length(welded))
        for (column,t) in enumerate(welded),slot in 1:3
            cells_matrix[slot,column]=mapping[t[slot]]
        end
        births=UInt64[trace.element_high_water+UInt64(k) for k in eachindex(welded)]
        folded_product=_ModelSurfaceProduction(Mesh(coords;tris=cells_matrix),tags,owners,
            parameters,retained,high,births,
            trace.element_high_water+UInt64(length(welded)))
        algorithm==3 && return folded_product,world_rows
        return _gmsh_native_surface_smooth(m,tag,folded_product,world_rows,
            _GmshPeriodicChart(chart,alternates),caller)
    end
    product,physical=assemble(triangles)
    # meshGFace's isMeshValid: Gmsh remeshes the face with MeshAdapt when some,
    # but not all, triangles face against the surface normal (a torus at a
    # size above its tube, a cone with a small top radius). Without
    # Mesh.AlgorithmSwitchOnFailure it keeps the mesh. An initial mesh
    # (Mesh.Algorithm 3) is judged as well.
    m.meshing.algorithm_switch_on_failure &&
        !_gmsh_periodic_mesh_valid(geometry,product.mesh,physical) && return :invalid
    _gmsh_fold_simple!(triangles,folded,(a,b)->begin
        push!(added,0.5 .*(place(a).+place(b)))
        push!(added_world,chart.lift(added[end]...))
        Int32(T.nreal+length(added))
    end,(a,b)->_gmsh_fold_deviation(chart.lift,place(a),place(b),point(a),point(b)))
    isempty(added) || ((product,physical)=assemble(triangles))
    return _gmsh_periodic_finish(m,tag,geometry,product,physical,limit,sheet.chains,caller)
end

# The triangles `cells` of the parameter plane become a surface mesh once the
# copies of each seam node are one node (`node(q)` of vertex `q`). That mesh is
# valid only if no two of its edges join the same nodes. A face coarser than its
# own girth, such as a torus with a tube thinner than the mesh size, breaks this:
# two edges between one pair of nodes run along either side of the tube, and two
# triangles can cover the same three nodes. Gmsh 4.15.2 returns such meshes. Here
# every edge too many is split at its middle, the one that leaves the straight
# line farthest first (`deviation`), so the mesh is refined only where the size
# cannot represent the face. `middle!(a,b)` adds the new vertex, a node of its own.
function _gmsh_fold_simple!(cells::Vector{NTuple{3,Int32}},node,middle!,deviation)
    first_copy=Dict{Int,Int32}();copied=Set{Int}()
    for c in cells,q in c
        get!(first_copy,Int(node(q)),q)==q || push!(copied,Int(node(q)))
    end
    isempty(copied) && return cells
    Edge=NTuple{2,Int32}
    users=Dict{Edge,Vector{Int}}();groups=Dict{NTuple{2,Int},Vector{Edge}}()
    pair(e)=minmax(Int(node(e[1])),Int(node(e[2])))
    watched(e)=node(e[1]) in copied || node(e[2]) in copied
    function use!(a,b,t)
        e=minmax(a,b);watched(e) || return
        list=get!(users,e) do
            push!(get!(Vector{Edge},groups,pair(e)),e)
            Int[]
        end
        push!(list,t)
        return
    end
    for (t,c) in enumerate(cells),i in 1:3
        use!(c[i],c[mod1(i+1,3)],t)
    end
    # a side of the plane whose ends are one node is a pole; every edge between
    # its copies has no length
    poles=Set{Int}(pair(e)[1] for (e,ts) in users if length(ts)==1 && allequal(pair(e)))
    area(t)=allunique(node.(cells[t]))
    function split!(e)
        a,b=e;m=middle!(a,b)
        filter!(!=(e),groups[pair(e)])
        touched=NTuple{2,Int}[]
        for t in pop!(users,e)
            c=cells[t];o=only(q for q in c if q!=a && q!=b)
            cells[t]=map(q->q==b ? m : q,c)
            push!(cells,map(q->q==a ? m : q,c));s=length(cells)
            far=get(users,minmax(b,o),nothing)
            far===nothing || replace!(far,t=>s)
            use!(a,m,t);use!(m,b,s);use!(m,o,t);use!(m,o,s)
            # splitting an edge between two copies of a node turns a cell
            # without area into two with one, which now count on these edges
            push!(touched,pair((m,o)),pair((a,o)),pair((b,o)))
        end
        push!(touched,pair((a,m)),pair((m,b)))
        return touched
    end
    queue=sort!(collect(keys(groups)))
    while !isempty(queue)
        key=popfirst!(queue)
        allequal(key) && key[1] in poles && continue
        while true
            group=get(groups,key,Edge[])
            inner=filter(e->length(users[e])==2,group)
            if !allequal(key)
                sum(e->count(area,users[e]),group;init=0)>2 || break
                filter!(e->any(area,users[e]),inner)
            end
            isempty(inner) && break
            append!(queue,split!(argmax(e->(deviation(e...),e),inner)))
        end
    end
    return cells
end

# How far the surface leaves the straight line between two of its points,
# measured at the middle of the parameter segment.
_gmsh_fold_deviation(lift,uva,uvb,a,b)=Mesh2D._gmsh_norm3(Mesh2D._gmsh_sub3(
    lift(0.5*(uva[1]+uvb[1]),0.5*(uva[2]+uvb[2])),0.5 .*(a.+b)))

# orientMeshGFace and the nodes' places in space. The nodes up to `boundary_tag`
# are those of the boundary.
function _gmsh_periodic_finish(m::GeoModel,tag::Int,geometry,product,physical,
                               boundary_tag::UInt64,chains,caller)
    # The record holds the parity of every reversal orientMeshGFace applies
    # after Mesh3D — the normal's flip and the Reverse constraint — for this
    # production of the face only.
    _model_clear_orientation_flip!(m,tag)
    constructor_mesh=_gmsh_constructor_mesh(m,tag,product.mesh,physical)
    mesh=_gmsh_periodic_orientation(m,tag,geometry,product.mesh,physical,
        row->product.node_tags[row]>boundary_tag,caller)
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
    diagnostic=_model_validate_surface(m,tag,mesh,product.node_owners)
    diagnostic.ok || throw(ErrorException(
        "$caller: invalid native periodic Surface[$tag] — "*join(diagnostic.messages,"; ")))
    return _ModelSurfaceProduction(mesh,product.node_tags,product.node_owners,
        product.node_parameters,product.retained_nodes,product.node_high_water,
        product.element_tags,product.element_high_water,product.birth_rows,constructor_mesh,
        product.source_node_updates,product.native_recombine_events,chains)
end
