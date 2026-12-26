# ── Built-in ruled `Surface`: the plane producer on the ruled chart ─────────
#
# `meshGenerator` meshes a non-plane built-in face exactly as it meshes a
# plane — PolyMesh initial mesh of the boundary parameters, recovered edges,
# BDS2GMSH, `bowyerWatsonFrontal` (or `bowyerWatson`), `laplaceSmoothing` —
# except that the parameters come from `reparamOnFace` on the ruled patch,
# `delaunayizeBDS` swaps the initial mesh in the first fundamental form, and
# the frontal points are put on the surface (`optimalPointFrontalB`).

# The initial mesh: PolyMesh of the source parameters, then the BDS swap
# pass. Returns the triangulation with the swaps applied, its interior and
# the initial cells in BDS2GMSH order with their MTriangle node order.
# The data `meshGenerator` builds its BDS mesh from: the PolyMesh initial
# mesh of the source, its triangulation and interior, the BDS number and model
# entity of each PolyMesh vertex, which faces are in the domain and the
# recovered model edges.
function _gmsh_native_bds_input(source::_ModelSurfaceSource,tag::Int)
    _gmsh_native_surface_split_constraints!(source)
    rows=Mesh2D._gmsh_initial_uid_order(source.occurrence)
    order=Int[source.positions[label] for label in source.occurrence[rows]]
    product=Mesh2D._gmsh_poly_initial(source.x,source.y,source.segments,order;
        vertex_labels=1:length(source.tags),surface_tag=tag)
    _gmsh_native_recover_segments!(product,source,tag)
    T=Mesh2D._gmsh_poly_triangulation(product,source.boundaries,source.internals)
    inside=classify_interior(T)
    p=product.mesh;n=length(source.tags)
    row_of=zeros(Int32,length(p.x));row_of[product.source_rows]=Int32.(1:n)
    # `_gmsh_poly_triangulation` creates one slot per non-box face, in face order.
    interior_faces=falses(length(p.face_edge));slot=0
    for f in eachindex(p.face_edge)
        h=p.face_edge[f]
        (row_of[p.origin[h]]==0 || row_of[p.origin[p.next[h]]]==0 ||
         row_of[p.origin[p.next[p.next[h]]]]==0) && continue
        slot+=1
        interior_faces[f]=inside[slot]
    end
    # BDS point numbers: the rank of each node in `all_vertices` (ordered by
    # node number); the four box points are -1..-4.
    rank=zeros(Int,n);rank[sortperm(source.tags)]=0:n-1
    ids=Int[v<=4 ? -v : rank[row_of[v]] for v in eachindex(p.x)]
    constrained=Tuple{Int32,Int32}[(product.source_rows[a],product.source_rows[b])
                                   for (a,b,_) in source.segments]
    owners=Tuple{Int,Int}[v<=4 ? (2,0) : (Int(source.owners[row_of[v]][1]),
        Int(source.owners[row_of[v]][2])) for v in eachindex(p.x)]
    return (;T,inside,p,row_of,ids,interior_faces,constrained,owners)
end

function _gmsh_native_ruled_initial(source::_ModelSurfaceSource,tag::Int,ground)
    (;T,inside,p,row_of,ids,interior_faces,constrained,owners)=
        _gmsh_native_bds_input(source,tag)
    bds=Mesh2D._gmsh_bds_delaunayize(p,ids,interior_faces,constrained,ground;owners)
    # Each swap flips the lowest-numbered interior triangle carrying its edge.
    # The interior triangles are kept by undirected edge through the replay:
    # scanning every triangle per swap made it quadratic (a 20 x 1 ruled patch
    # at size 0.01: 469,598 swaps over 8,400 triangles, 4.2 s of 6.6 s).
    replayed(t)=T.alive[t] && inside[t] && !Mesh2D._is_ghost_tri(T,t)
    carriers=Dict{NTuple{2,Int32},NTuple{2,Int32}}()
    function attach!(t)
        for k in 1:3
            key=minmax(Mesh2D._edge(T,t,k)...)
            pair=get(carriers,key,(Int32(0),Int32(0)))
            carriers[key]=pair[1]==0 ? (Int32(t),pair[2]) : (pair[1],Int32(t))
        end
    end
    function detach!(t)
        for k in 1:3
            key=minmax(Mesh2D._edge(T,t,k)...)
            pair=carriers[key]
            carriers[key]=pair[1]==t ? (Int32(0),pair[2]) : (pair[1],Int32(0))
        end
    end
    for t in eachindex(T.alive)
        replayed(t) && attach!(t)
    end
    for (a,b,c,d) in bds.swaps
        ra=row_of[a];rb=row_of[b];rc=row_of[c];rd=row_of[d]
        pair=get(carriers,minmax(Int32(ra),Int32(rb)),(Int32(0),Int32(0)))
        t=pair[1]==0 ? pair[2] : pair[2]==0 ? pair[1] : min(pair[1],pair[2])
        t==0 && throw(ErrorException("native initial mesh: BDS swap edge not found"))
        k=findfirst(k->minmax(Mesh2D._edge(T,t,k)...)==minmax(ra,rb),1:3)
        apex=Mesh2D._vert(T,t,k)
        (apex==rc || apex==rd) || throw(ErrorException(
            "native initial mesh: BDS swap does not match the triangulation"))
        other=Mesh2D._nbr(T,t,k)
        tracked=other!=0 && replayed(other)
        detach!(t);tracked && detach!(other)
        Mesh2D._flip!(T,t,k)
        attach!(t);tracked && attach!(other)
    end
    slots=Dict{NTuple{3,Int32},Int32}()
    for t in eachindex(T.alive)
        (T.alive[t] && inside[t] && !Mesh2D._is_ghost_tri(T,t)) || continue
        slots[Mesh2D._gmsh_triangle_key(T,t)]=Int32(t)
    end
    initial=Tuple{Int32,NTuple{3,Int32}}[]
    for nodes in bds.faces
        mapped=(row_of[nodes[1]],row_of[nodes[2]],row_of[nodes[3]])
        push!(initial,(slots[Mesh2D._gmsh_sorted_key(mapped...)],mapped))
    end
    length(initial)==length(slots) || throw(ErrorException(
        "native initial mesh: BDS faces do not cover the interior"))
    return T,inside,initial
end

# `BGM_MeshSize` at the lifted point of `(u,v)`. `triangle` says over which
# domain a built-in patch's curvature is read there for MeshSizeFromCurvature
# (`_ruled_principal_curvatures`), or holds the triangles of a discrete face;
# `nothing` leaves it to the background,
# which would project the lifted point back first.
struct _GmshRuledSurfaceBackground{C,B,T}
    chart::C
    background::B
    triangle::T
end
_GmshRuledSurfaceBackground(chart,background)=
    _GmshRuledSurfaceBackground(chart,background,nothing)
(background::_GmshRuledSurfaceBackground)(u,v)=
    background.background(_surface_metric_lift(background.chart,u,v)...)
function (background::_GmshRuledSurfaceBackground{C,B,T})(u,v) where {C,B,T<:Union{Bool,_OpenDomain}}
    _,curvature,_,_,_=_ruled_principal_curvatures(background.chart.lift,
        Float64(u),Float64(v),background.triangle)
    return _model_algorithm_size(background.background,
        _surface_metric_lift(background.chart,u,v)...,curvature)
end

_gmsh_chart_background(chart::_GmshRuledChart,m,tag,options,size_field,caller)=
    _GmshRuledSurfaceBackground(chart,
        _ModelAlgorithmBackgroundSize(m,2,tag,options,size_field,caller),
        options.from_curvature>0 ? _ruled_triangle_domain(m,tag,caller) : nothing)

# ── OpenCASCADE parametric face without seam or period ─────────────────────
# `meshGenerator` (not `meshGeneratorPeriodic`) serves an OCC face that is
# neither periodic nor bounded by a seam: a trimmed B-spline or Bezier patch.
# Its chart is the OCC surface: `GFace::point`, `firstDer` (D1), and the
# boundary parameters from the edges' pcurves (`reparamOnFace`).
struct _GmshOCCChart{G,L,F}
    geometry::G
    lift::L
    form::F
    tag::Int
    occ::Bool
end
struct _GmshOCCLift{G}
    geometry::G
end
(lift::_GmshOCCLift)(u,v)=_occ_surface_point(lift.geometry,Float64(u),Float64(v))
struct _GmshOCCFirstForm{G}
    geometry::G
end
function (form::_GmshOCCFirstForm)(u,v)
    _,du,dv=_occ_surface_d1(form.geometry,Float64(u),Float64(v))
    return (Mesh2D._gmsh_dot3(du,du),Mesh2D._gmsh_dot3(dv,du),
            Mesh2D._gmsh_dot3(dv,dv))
end
_gmsh_chart_du(form::_GmshOCCFirstForm,u,v)=_occ_surface_d1(form.geometry,u,v)[2]
@inline _surface_metric_lift(chart::_GmshOCCChart,u,v)=chart.lift(u,v)
_native_frame_lift(chart::_GmshOCCChart)=chart.lift
_native_smoothing_metric(chart::_GmshOCCChart)=chart.form
struct _GmshOCCChartBackground{B}
    background::B
end
(background::_GmshOCCChartBackground)(u,v)=background.background(u,v)
_gmsh_chart_background(chart::_GmshOCCChart,m,tag,options,size_field,caller)=
    _GmshOCCChartBackground(_OCCSurfaceParamBackgroundSize(m,tag,chart.geometry,
        options,size_field,String(caller)))

function _gmsh_native_occ_surface(m::GeoModel,tag::Int,options,input,high_water,
                                  caller;algorithm=6,size_field=nothing,
                                  element_high_water=UInt64(0))
    geometry=m.surface_geometry[tag]
    chart=_GmshOCCChart(geometry,_GmshOCCLift(geometry),_GmshOCCFirstForm(geometry),
        tag,true)
    return _gmsh_native_chart_surface(m,tag,chart,options,input,high_water,caller,
        algorithm,size_field,element_high_water,nothing,nothing)
end

function _gmsh_native_ruled_surface(m::GeoModel,tag::Int,options,input,
                                    high_water,caller;algorithm=6,size_field=nothing,
                                    element_high_water=UInt64(0),forced=nothing,
                                    _periodic_positions=nothing)
    run()=_gmsh_native_ruled_surface_run(m,tag,options,input,high_water,
        caller,algorithm,size_field,element_high_water,forced,_periodic_positions)
    haskey(task_local_storage(),:_ruled_eval_cache) && return run()
    return task_local_storage(run,:_ruled_eval_cache,Dict{Tuple{Symbol,Int},Any}())
end

function _gmsh_native_ruled_surface_run(m::GeoModel,tag::Int,options,input,
                                        high_water,caller,algorithm,size_field,
                                        element_high_water,forced,_periodic_positions)
    return _gmsh_native_chart_surface(m,tag,_gmsh_ruled_chart(m,tag,caller),options,
        input,high_water,caller,algorithm,size_field,element_high_water,forced,
        _periodic_positions)
end

# Projecting a point supplies plausible UVs even if it is off the surface.
# Check both the retained lower vertices and each embedded CAD segment's
# midpoint. A single straight line joining two points on a saddle need not
# lie on the saddle, even when its two endpoints are the only mesh nodes.
function _occ_chart_validate_embeds(m,chart,source,points,curves,lc,caller)
    function check(row)
        xyz=source.world[row]
        _b3dist(chart.lift(source.x[row],source.y[row]),xyz)<=
            max(_OCC_CONFUSION,128eps(maximum(abs,xyz))) || throw(ArgumentError(
            "$caller: embedded node $(source.tags[row]) is off OCC Surface[$(chart.tag)]"))
    end
    for point in points
        check(source.point_positions[point])
    end
    isempty(curves) && return nothing
    bounds=Dict(curve=>_model_curve_param_bounds(m,curve,caller) for curve in curves)
    for (a,b,curve) in source.segments
        haskey(bounds,curve) || continue
        check(a);check(b)
        t0,t1=bounds[curve]
        first=_gmsh_native_surface_forced_endpoint(source,m,a,curve,t0,t1,true)
        last=_gmsh_native_surface_forced_endpoint(source,m,b,curve,t0,t1,false)
        first!==nothing && last!==nothing || throw(ArgumentError(
            "$caller: embedded Curve[$curve] lacks its endpoint parameters"))
        t=0.5*(first+last)
        uv=_occ_edge_reparam_on_face(m,chart.geometry,curve,t,1,lc,caller)
        xyz=_gmsh_native_curve_sample(m,curve,t,caller)
        _b3dist(chart.lift(uv...),xyz)<=max(_OCC_CONFUSION,128eps(maximum(abs,xyz))) ||
            throw(ArgumentError(
                "$caller: embedded Curve[$curve] leaves OCC Surface[$(chart.tag)]"))
    end
    return nothing
end

# The meshGenerator path on a parametric chart: `chart` gives `lift(u,v)`,
# the first fundamental form `form(u,v)` and the source parameters.
function _gmsh_native_chart_surface(m::GeoModel,tag::Int,chart,options,input,
                                    high_water,caller,algorithm,size_field,
                                    element_high_water,forced,_periodic_positions)
    authority,limit=_gmsh_native_surface_lower_input(m,options,input,high_water,caller)
    recombine=_model_surface_recombined(m,tag)
    fullquad=recombine && m.meshing.recombine_algo in (2,3)
    quad_input=fullquad ? _gmsh_fullquad_input(m,tag,authority,
        element_high_water,options,caller) : nothing
    if quad_input!==nothing
        quad_input.admitted || throw(ArgumentError(
            "$caller: full-quad Surface[$tag] requires divisible Curve cells"))
        authority=quad_input.authority
        limit=max(limit,quad_input.node_high_water)
        element_high_water=quad_input.element_high_water
        options=_gmsh_fullquad_size_options(options)
        # the middles come back later, at their parameters
        forced===nothing || (forced=_gmsh_fullquad_forced(forced,quad_input))
    end
    next_tag=Ref{UInt64}(limit)
    source=_gmsh_native_surface_source(m,tag,authority,chart,caller;
        ctx_lc=options.ctx_lc,forced,next_tag,_periodic_positions)
    limit=next_tag[]
    ground=chart.form
    embedded_points,embedded_curves=_model_surface_embedding_tags(m,tag,caller)
    if chart isa _GmshOCCChart && (!isempty(embedded_points) || !isempty(embedded_curves))
        _occ_chart_validate_embeds(m,chart,source,embedded_points,embedded_curves,
            Float64(options.ctx_lc),caller)
    end
    adapt=algorithm==1 && length(source.tags)!=3
    if adapt
        _gmsh_native_surface_split_constraints!(source)
    else
        T,inside,initial=_gmsh_native_ruled_initial(source,tag,ground)
    end
    curve_chains=_gmsh_native_surface_curve_chains(source)
    if quad_input!==nothing
        curve_chains=_gmsh_fullquad_restored_chains(m,source,curve_chains,quad_input,caller)
    end
    numbers=source.tags
    trace=nothing
    if algorithm in (5,6,7,8) && length(source.tags)!=3
        sizes=_gmsh_native_surface_vertex_sizes(T,inside,source,m,embedded_points)
        background=algorithm==7 ? Returns(GMSH_MAX_SIZE) :
            _gmsh_chart_background(chart,m,tag,options,size_field,caller)
        background_sizes=copy(sizes)
        model_vertices=Int32[]
        for point in embedded_points
            row=source.point_positions[point]
            background_sizes[row]=algorithm==7 || chart isa _GmshOCCChart ?
                background(source.x[row],source.y[row]) : background.background(source.world[row]...)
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
    if adapt
        product,physical=_gmsh_meshadapt_production(m,tag,source,limit,options,caller;
            lift=chart.lift,form=ground,plane=false,size_field,element_high_water,
            normal=_gmsh_meshadapt_normal(chart),
            background=_GmshMeshAdaptChartBackground(
                _gmsh_chart_background(chart,m,tag,options,size_field,caller)),
            projection=_gmsh_meshadapt_projection(chart,m,tag,Float64(options.ctx_lc),caller))
        mesh=product.mesh
    else
        product=_gmsh_native_surface_export(T,inside,numbers,source,chart,tag,limit;
            projected=true,trace,initial=algorithm==3 ? initial : nothing)
        if trace===nothing
            # Initial-only builds the temporary and final BDS cells. The
            # three-vertex shortcut constructs just one public triangle.
            cells=ntris(product.mesh)
            temporary=length(source.tags)==3 ? 0 : cells
            UInt64(temporary)+UInt64(cells)<=typemax(UInt64)-element_high_water ||
                throw(ArgumentError("$caller: initial Surface element births exhaust UInt64 labels"))
            element_high_water+=UInt64(temporary)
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
    end
    if trace!==nothing && !(algorithm==8 && recombine)
        product,physical=_gmsh_native_surface_smooth(m,tag,product,physical,chart,caller)
        mesh=product.mesh
    end
    # meshGFace's isMeshValid, for an initial mesh as well: the caller then takes MeshAdapt.
    !adapt && chart isa _GmshOCCChart && m.meshing.algorithm_switch_on_failure &&
        !_gmsh_periodic_mesh_valid(chart.geometry,mesh,physical) && return :invalid
    if quad_input!==nothing
        protected=_embedded_protected_edges(mesh,source.x,source.y,source.internals)
        # meshGFace creates a face vertex at the chord midpoint with the
        # averaged UV. The second relocation pass then evaluates the exact
        # CAD position. Lifting before that pass changes its quality tests.
        # If relocation is disabled, lift during subdivision instead.
        relocate=!iszero(m.meshing.recombine_node_repositioning) &&
            m.meshing.native_smoothing>0
        product,physical=_gmsh_native_surface_fullquad(m,tag,product,physical,protected,
            chart,quad_input,caller;point_lift=relocate ? nothing : chart.lift)
        mesh=product.mesh
    end
    if recombine && !fullquad && chart isa _GmshRuledChart
        # an OpenCASCADE face is recombined by `_finish_occ_surface`
        m.meshing.recombine_algo in (0,1) || throw(ArgumentError(
            "$caller: Mesh.RecombinationAlgorithm=$(m.meshing.recombine_algo) " *
            "is not implemented on ruled Surface[$tag]"))
        product,physical=_gmsh_native_surface_recombine(m,tag,product,physical,
            _embedded_protected_edges(mesh,source.x,source.y,source.internals),chart,caller)
        mesh=product.mesh
    end
    constructor_mesh=_gmsh_constructor_mesh(m,tag,mesh,physical)
    reverse=get(m.meshing.reverse,(2,tag),false)
    cells=mesh isa Mesh ? mesh.tris : first(mesh.blocks).nodes
    if !isempty(cells)
        # Recovered BDS triangles wind clockwise in UV, while the
        # three-vertex shortcut can wind counterclockwise. A single chart
        # follows du × dv, negated by a reversed OCC face. Apply the user
        # reversal independently of this constructor winding.
        uv(i)=(mesh.coords[1,i],mesh.coords[2,i])
        a,b,c=cells[1,1],cells[2,1],cells[3,1]
        reverse ⊻= orient2(uv(a),uv(b),uv(c))<0
        chart isa _GmshOCCChart && (reverse ⊻= get(chart.geometry,:reversed,false))
        # orientMeshGFace runs after Mesh3D for every chart: a Volume meshed in
        # the same generate() sees the cells as the mesher left them.
        _model_clear_orientation_flip!(m,tag)
        reverse && _model_record_orientation_flip!(m,tag)
    end
    reverse && (mesh=_reversed_surface_mesh(mesh,caller,tag))
    nnodes(mesh)==length(product.node_tags) || throw(ArgumentError(
        "$caller: Surface[$tag] postprocessing changed the actual producer node set"))
    for row in axes(mesh.coords,2)
        mesh.coords[1,row]=physical[1,row];mesh.coords[2,row]=physical[2,row]
        mesh.coords[3,row]=physical[3,row]
    end
    diagnostic=_model_validate_surface(m,tag,mesh,product.node_owners)
    diagnostic.ok || throw(ErrorException(
        "$caller: invalid native ruled Surface[$tag] — "*join(diagnostic.messages,"; ")))
    return _ModelSurfaceProduction(mesh,product.node_tags,product.node_owners,
        product.node_parameters,product.retained_nodes,product.node_high_water,
        product.element_tags,product.element_high_water,product.birth_rows,constructor_mesh,
        product.source_node_updates,product.native_recombine_events,curve_chains)
end
