# ── MeshAdapt (Mesh.Algorithm 1): `refineMeshBDS` ──────────────────────────
#
# Every face starts from the BDS mesh that Delaunay and Frontal-Delaunay start
# from: PolyMesh and `meshGenerator`, or DocRecord and `meshGeneratorPeriodic`
# for a face with a period or a seam. Then `refineMeshBDS` runs twice, first
# with the nodal size field computed from the 1-D mesh, and BDS2GMSH gives the
# cells. There is no Bowyer-Watson insertion and no Laplace smoothing.

# BGM_MeshSize on a face whose sizes depend on the place in space only, and on
# one whose curvature is read at the parameters.
struct _GmshMeshAdaptBackground{B}
    background::B
end
(background::_GmshMeshAdaptBackground)(u,v,x,y,z)=background.background(x,y,z)

# `gmshFace::closestPoint` of a plane: the normal equations of the mean
# plane's basis.
struct _GmshPlaneProjection
    frame::_GmshNativePlaneFrame
end
function (projection::_GmshPlaneProjection)(x,_)
    f=projection.frame
    B=(x[1]-f.origin[1],x[2]-f.origin[2],x[3]-f.origin[3])
    M=((f.first[1],f.second[1]),(f.first[2],f.second[2]),(f.first[3],f.second[3]))
    BN=ntuple(i->begin
        value=0.0
        for k in 1:3
            value+=B[k]*M[k][i]
        end
        value
    end,2)
    MN=ntuple(i->ntuple(j->begin
        value=0.0
        for k in 1:3
            value+=M[k][i]*M[k][j]
        end
        value
    end,2),2)
    return Mesh2D._gmsh_sys2x2(MN[1][1],MN[1][2],MN[2][1],MN[2][2],BN[1],BN[2])
end
struct _GmshMeshAdaptChartBackground{B}
    background::B
end
(background::_GmshMeshAdaptChartBackground)(u,v,x,y,z)=background.background(u,v)

# `closestPoint` of an OpenCASCADE face: (u, v, x, y, z).
struct _GmshOCCProjection{G}
    geometry::G
    lc::Float64
end
function (projection::_GmshOCCProjection)(x,_)
    all(isfinite,x) || return (NaN,NaN,x...)
    u,v,xyz=_occ_surface_closest(projection.geometry,x,projection.lc)
    return (u,v,xyz...)
end
# `GFace::closestPoint` of a built-in patch.
struct _GmshRuledProjection
    model::GeoModel
    tag::Int
    caller::String
    cache::Dict{Tuple{Symbol,Int},Any}
end
_GmshRuledProjection(m,tag,caller)=_GmshRuledProjection(m,tag,caller,Dict{Tuple{Symbol,Int},Any}())
function (projection::_GmshRuledProjection)(x,guess)
    all(isfinite,x) || return (NaN,NaN,x...)
    xyz,uv,_=task_local_storage(:_ruled_eval_cache,projection.cache) do
        _model_closest_ruled_native(projection.model,projection.tag,x,
            projection.caller;initial=guess)
    end
    return (uv...,xyz...)
end

# `GFace::normal`, up to its sign. Built-in surfaces have no use for it.
struct _GmshSurfaceNormal{D}
    derivatives::D
end
function (normal::_GmshSurfaceNormal)(u,v)
    du,dv=normal.derivatives(u,v)
    n=_occ_cross(du,dv);l=sqrt(Mesh2D._gmsh_dot3(n,n))
    return l==0 ? n : n./l
end
_gmsh_meshadapt_normal(frame::_GmshNativePlaneFrame)=
    frame.occ ? _GmshSurfaceNormal((u,v)->(frame.first,frame.second)) : nothing
_gmsh_meshadapt_normal(::_GmshRuledChart)=nothing
_gmsh_meshadapt_normal(chart::_GmshOCCChart)=
    _GmshSurfaceNormal((u,v)->_occ_surface_d1(chart.geometry,Float64(u),Float64(v))[2:3])

# How `minimizeTutteEnergyProj` puts a point on the face: it samples B-spline,
# Bezier and unknown surfaces, and projects on every other one.
_gmsh_meshadapt_projection(frame::_GmshNativePlaneFrame,m,tag,lc,caller)=
    frame.occ ? _GmshOCCProjection(m.surface_geometry[tag],lc) : _GmshPlaneProjection(frame)
_gmsh_meshadapt_projection(::_GmshRuledChart,m,tag,lc,caller)=
    _GmshRuledProjection(m,tag,String(caller))
_gmsh_meshadapt_projection(chart::_GmshOCCChart,m,tag,lc,caller)=
    _model_nurbs_surface(chart.geometry) &&
        get(chart.geometry,:native_type,nothing)!="Surface of Revolution" ?
        Mesh2D._GmshKernelProjection() :
        _GmshOCCProjection(chart.geometry,lc)

# `refineMeshBDS` twice on the BDS mesh `bds`, whose point `v` is the model
# node `node[v]` (0 for none) on the entity `owner(v)` at `world(v)`, on a Curve
# at its `parameter(v)`, and BDS2GMSH. Returns the cells as BDS points, in the mesher's order and
# winding, and whether some of them stayed turned against the face's normal;
# `embedded` are the embedded Points' BDS points.
function _gmsh_meshadapt_cells!(m::GeoModel,tag::Int,bds,node::Vector{Int},owner,world,
        parameter,embedded,options,caller;lift,form,background,projection,plane::Bool,
        discrete::Bool=false,normal=nothing,size_field=nothing,
        domain=NTuple{2,Float64}[],far=(0.0,0.0))
    # The characteristic lengths of the model's nodes. The nodal size field
    # replaces them but on embedded points, which have the size of their Point
    # or, on a face with a period, of their Curve.
    for v in eachindex(node)
        node[v]==0 && continue
        dim,entity=Int(owner(v)[1]),Int(owner(v)[2])
        value=if dim<2 && (bds.ptag[v]<0 || v in embedded)
            _model_node_bgm(m,dim,entity,parameter(v),world(v),options,caller)
        else
            _ModelAlgorithmBackgroundSize(m,dim,entity,options,size_field,caller)(world(v)...)
        end
        bds.lcbgm[v]=value;bds.lc[v]=value
    end
    isempty(domain) || Mesh2D._gmsh_bds_remove_degeneracies!(bds,node)
    Mesh2D._gmsh_bds_delaunayize!(bds,form)
    for v in embedded
        bds.pdeg[v]=2;bds.ptag[v]=-1
    end
    extend=_resolved_extend_from_boundary(m,2,tag)
    face=Mesh2D._GmshMeshAdaptFace(;lift,bgm=background,project=projection,plane,discrete,
        extend=extend>0 || extend==-2,curvature=options.from_curvature>0,
        from_points=options.from_points,domain,far,
        swap_angle=m.meshing.allow_swap_angle,
        normal=m.meshing.check_surface_normal_validity ? normal : nothing)
    steps=m.meshing.refine_steps
    Mesh2D._gmsh_bds_refine!(bds,face,steps,true)
    folded=Mesh2D._gmsh_bds_refine!(bds,face,steps,false)>0
    # Folding the copies of a seam or pole node leaves cells without area.
    image(q)=q<=length(node) && node[q]!=0 ? node[q] : -Int(q)
    cells=NTuple{3,Int32}[c for c in Mesh2D._gmsh_bds_faces(bds)]
    isempty(domain) || _gmsh_fold_simple!(cells,image,(a,b)->begin
        U=0.5*(bds.u[a]+bds.u[b]);V=0.5*(bds.v[a]+bds.v[b])
        Int32(Mesh2D._gmsh_bds_add_point!(bds,bds.maxpoint+1,U,V,lift(U,V)...))
    end,(a,b)->_gmsh_fold_deviation(lift,(bds.u[a],bds.v[a]),(bds.u[b],bds.v[b]),
        (bds.X[a],bds.Y[a],bds.Z[a]),(bds.X[b],bds.Y[b],bds.Z[b])))
    return filter!(c->allunique(image.(c)),cells),folded
end

# The product of those cells in the parameter plane, and its nodes in space.
# `rows` holds the model's nodes: tag, owner, parameters, retained, (u,v),
# (x,y,z). A BDS point without one becomes a face node when a cell first names
# it; a node no cell uses is left out.
function _gmsh_meshadapt_product(tag::Int,bds,node::Vector{Int},cells,rows,limit::UInt64,
                                 births_start::UInt64)
    number=Dict{Int,Int32}();used=falses(length(rows))
    for c in cells,q in c
        q<=length(node) && node[q]!=0 && (used[node[q]]=true)
    end
    place=cumsum(used)
    tags=UInt64[];owners=Tuple{Int,Int32}[];parameters=NodeParameterColumn()
    retained=Bool[];uv=NTuple{2,Float64}[];world=NTuple{3,Float64}[]
    for r in findall(used)
        row=rows[r]
        push!(tags,row.tag);push!(owners,row.owner);push!(parameters,row.parameter)
        push!(retained,row.retained);push!(uv,row.uv);push!(world,row.world)
    end
    index(q)=q<=length(node) && node[q]!=0 ? Int32(place[node[q]]) : get!(number,Int(q)) do
        limit+=UInt64(1)
        push!(tags,limit);push!(owners,(2,Int32(tag)))
        push!(parameters,NodeParameter(bds.u[q],bds.v[q]));push!(retained,false)
        push!(uv,(bds.u[q],bds.v[q]));push!(world,(bds.X[q],bds.Y[q],bds.Z[q]))
        Int32(length(tags))
    end
    triangles=Matrix{Int32}(undef,3,length(cells))
    for (column,c) in enumerate(cells),slot in 1:3
        triangles[slot,column]=index(c[slot])
    end
    coords=Matrix{Float64}(undef,3,length(tags));physical=similar(coords)
    for k in eachindex(tags)
        coords[1,k]=uv[k][1];coords[2,k]=uv[k][2];coords[3,k]=0.0
        physical[1,k]=world[k][1];physical[2,k]=world[k][2];physical[3,k]=world[k][3]
    end
    births=UInt64[births_start+UInt64(k) for k in 1:length(cells)]
    return _ModelSurfaceProduction(Mesh(coords;tris=triangles),tags,owners,parameters,
        BitVector(retained),limit,births,births_start+UInt64(length(cells)),
        Int32.(1:length(tags)),nothing,Dict{UInt64,NTuple{3,Float64}}(),
        Tuple{Symbol,String}[]),physical
end

# The MeshAdapt branch of `meshGenerator` on a face given by its boundary
# `source`.
function _gmsh_meshadapt_production(m::GeoModel,tag::Int,source,limit::UInt64,options,
        caller;lift,form,background,projection,plane::Bool,discrete::Bool=false,
        normal=nothing,
        size_field=nothing,element_high_water=UInt64(0))
    (;inside,p,row_of,ids,interior_faces,constrained,owners)=
        _gmsh_native_bds_input(source,tag)
    bds=Mesh2D._gmsh_bds_build(p,ids,interior_faces,constrained;lift,owners)
    temporary=count(!,bds.face_deleted)
    embedded_points,_=_model_surface_embedding_tags(m,tag,caller)
    embedded_rows=Set{Int}(source.point_positions[point] for point in embedded_points)
    node=Int[ids[v]<0 ? 0 : Int(row_of[v]) for v in eachindex(p.x)]
    # As in Gmsh, only a periodic face is refined for turned triangles.
    cells,_=_gmsh_meshadapt_cells!(m,tag,bds,node,v->source.owners[node[v]],
        v->source.world[node[v]],v->source.parameters[node[v]],[v for v in eachindex(node) if node[v] in embedded_rows],
        options,caller;lift,form,background,projection,plane,discrete,normal,size_field)
    rows=[(tag=source.tags[r],owner=source.owners[r],parameter=source.parameters[r],
        retained=!(r in source.forced_rows),uv=(source.x[r],source.y[r]),
        world=source.world[r]) for r in eachindex(source.tags)]
    return _gmsh_meshadapt_product(tag,bds,node,cells,rows,limit,
        element_high_water+UInt64(temporary))
end
