# A ruled transfinite Surface interpolates boundary parameters before its CAD
# evaluation. Its logical grid order is separate from public node birth order.
# `occ` is the record of a curved OpenCASCADE face, which is gridded in its own
# parameters in the same way, or `nothing` for a built-in ruled Surface.
struct _ModelTransfiniteRuledGrid
    model::GeoModel
    surface::Int
    occ::Any
    sides::NTuple{4,Vector{NTuple{2,Float64}}}
    parameters::Dict{Tuple{Int,Int},NTuple{2,Float64}}
    # The surface point each interior (u,v) was evaluated to: the binding of
    # an emitted coordinate to its parameters, without evaluating it again.
    points::Dict{Tuple{Int,Int},NTuple{3,Float64}}
    u::Vector{Float64}
    v::Vector{Float64}
    caller::String
end

function _model_transfinite_ruled_chords(first,opposite,caller)
    length(first)==length(opposite) || throw(ArgumentError("$caller: ruled TF opposite side counts differ"))
    result=zeros(Float64,length(first));total=0.0
    for i in 1:length(first)-1
        a=ntuple(axis->first[i+1][axis]-first[i][axis],3)
        b=ntuple(axis->opposite[i+1][axis]-opposite[i][axis],3)
        d1=sqrt(a[1]*a[1]+a[2]*a[2]+a[3]*a[3])
        d2=sqrt(b[1]*b[1]+b[2]*b[2]+b[3]*b[3])
        step=0.5*(d1+d2)
        next=total+step
        isfinite(next) && next>total || throw(ArgumentError("$caller: ruled TF chord is not representable"))
        total=next;result[i+1]=total
    end
    total>0 || throw(ArgumentError("$caller: ruled TF side is empty"))
    result./=total
    all(i->isfinite(result[i]) && result[i-1]<result[i],2:length(result)) ||
        throw(ArgumentError("$caller: ruled TF chord parameters do not increase"))
    return result
end

function _model_transfinite_grid_point(grid::_ModelTransfiniteRuledGrid,uv)
    point=grid.occ===nothing ?
        _ruled_surface_point(grid.model,grid.surface,uv[1],uv[2],grid.caller) :
        _occ_surface_point(grid.occ,uv[1],uv[2])
    return (Float64(point[1]),Float64(point[2]),Float64(point[3]))
end

# The record of a curved OpenCASCADE face or spline patch, else `nothing`.
function _model_transfinite_occ_record(m,t)
    _surface_type(m,t)===:plane && return nothing
    record=get(m.surface_geometry,t,nothing)
    return record!==nothing && hasproperty(record,:occ) ? record : nothing
end

# The chord parameters of the grid. A side with fewer nodes than the opposite one
# repeats its first node (`Mesh.QuasiTransfinite`).
function _model_transfinite_ruled_sides!(sides,points,caller)
    counts=ntuple(k->max(length(points[k]),length(points[mod1(k+2,4)])),4)
    for k in 1:4
        prepend!(sides[k],fill(sides[k][1],counts[k]-length(sides[k])))
    end
    whole=ntuple(k->Transfinite._repeat_first(points[k],counts[k]),4)
    return _model_transfinite_ruled_chords(whole[1],reverse(whole[3]),caller),
        _model_transfinite_ruled_chords(whole[2],reverse(whole[4]),caller)
end

# (u,v) of a boundary Curve's nodes on an OpenCASCADE face, in the Curve's
# direction: its parameter curve on the face at the nodes' own parameters.
function _model_transfinite_occ_side(m,t,record,curve,input,caller)
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    source=_model_mesh_curve_births(input,m,curve,caller)
    parameters=if source!==nothing
        data=source.mesh.entity_data
        map(eachindex(source.rows)) do index
            index==1 && return t0
            index==length(source.rows) && return t1
            raw=data.node_parametric[source.rows[index]]
            return raw!==nothing && length(raw)==1 ? Float64(only(raw)) :
                only(model_parametrization(m,1,curve,source.mesh.coords[:,source.rows[index]]))
        end
    elseif haskey(m.curve_params,curve)
        Float64.(m.curve_params[curve])
    else
        _model_curve_transfinite_native_params(m,curve,t0,t1,
            get(m.meshing.transfinite_curves,curve,nothing),caller)
    end
    entry=hasproperty(record,:pcurves) ? get(record.pcurves,curve,nothing) : nothing
    pcurve=entry===nothing ? nothing : entry.fwd===nothing ? entry.rev : entry.fwd
    pcurve===nothing || return NTuple{2,Float64}[_occ_pcurve_d0(pcurve,p) for p in parameters]
    uv=model_reparametrize_on_surface(m,1,curve,parameters,t)
    return NTuple{2,Float64}[(uv[2k-1],uv[2k]) for k in eachindex(parameters)]
end

function _model_transfinite_occ_grid(m,t,record,side_curves,points,input,caller)
    sides=ntuple(4) do side
        chain=NTuple{2,Float64}[]
        for signed in side_curves[side]
            uv=_model_transfinite_occ_side(m,t,record,abs(signed),input,caller)
            signed<0 && reverse!(uv)
            append!(chain,isempty(chain) ? uv : @view uv[2:end])
        end
        length(chain)==length(points[side]) || throw(ArgumentError(
            "$caller: transfinite Surface[$t] side parameters disagree with its nodes"))
        chain
    end
    for side in 1:4, axis in 1:2
        last_uv=sides[side][end][axis];next_uv=sides[mod1(side+1,4)][1][axis]
        abs(last_uv-next_uv)<=1e-6*max(1.0,abs(last_uv)) || throw(ArgumentError(
            "$caller: the boundary of transfinite Surface[$t] is not closed in the " *
            "parameters of its OpenCASCADE surface"))
    end
    u,v=_model_transfinite_ruled_sides!(sides,points,caller)
    return _ModelTransfiniteRuledGrid(m,t,record,sides,
        Dict{Tuple{Int,Int},NTuple{2,Float64}}(),Dict{Tuple{Int,Int},NTuple{3,Float64}}(),
        u,v,String(caller))
end

# Whatever its sides are: blending the side points in space instead leaves the
# grid off the Surface as soon as two opposite arcs are divided differently
# (up to 1.4 % of the radius inside a quarter cylinder). `curved` names a
# spherical patch; every patch is evaluated alike.
function _model_transfinite_ruled_grid(m,t,curves,frame,points,input,caller;
                                       curved::Bool=false,composite=nothing)
    record=_model_transfinite_occ_record(m,t)
    record===nothing || return _model_transfinite_occ_grid(m,t,record,
        composite===nothing ? map(tuple,_model_transfinite_side_keys(m,curves,frame,caller)) :
        composite.curves,points,input,caller)
    _surface_type(m,t)===:ruled && !_occ_surface_entity(m,t) || return nothing
    length(curves)==4 || return nothing
    gens=m.loops[only(m.surfaces[t])]
    length(gens)==4 && allunique(abs.(gens)) || return nothing
    geometry=_surface_on_geometry(m,t)
    keys=_model_transfinite_side_keys(m,curves,frame,caller)
    sides=ntuple(4) do side
        signed=keys[side];curve=abs(signed)
        natural=findfirst(gen->abs(gen)==curve,gens)
        natural===nothing && throw(ArgumentError(
            "$caller: ruled Surface[$t] grid loses its CAD generatrix"))
        source=_model_mesh_curve_births(input,m,curve,caller)
        params=if source===nothing
            t0,t1=_model_curve_param_bounds(m,curve,caller)
            spec=get(m.meshing.transfinite_curves,curve,nothing)
            stored=get(m.curve_params,curve,nothing)
            # A swept connector (an Extrude with Layers) is not a Transfinite
            # Curve: its nodes are the layer heights it already holds.
            spec===nothing && stored!==nothing ? (stored.-t0)./(t1-t0) :
            _model_curve_transfinite_native_params(m,curve,t0,t1,spec,caller)
        else
            data=source.mesh.entity_data
            map(enumerate(source.rows)) do entry
                index,row=entry
                index==1 && return 0.0
                index==length(source.rows) && return 1.0
                raw=data.node_parametric[row]
                return raw!==nothing && length(raw)==1 ? only(raw) :
                    only(model_parametrization(m,1,curve,source.mesh.coords[:,row]))
            end
        end
        all(isfinite,params) || throw(ArgumentError(
            "$caller: ruled Surface[$t] boundary has non-finite Curve parameters"))
        uv=NTuple{2,Float64}[]
        if geometry!==nothing
            append!(uv,_geometry_curve_uv(m,curve,raw,caller) for raw in params)
            signed<0 && reverse!(uv)
            return uv
        end
        for raw in params
            p=gens[natural]>0 ? raw : 1.0-raw
            push!(uv,natural==1 ? (p,0.0) : natural==2 ? (1.0,p) :
                natural==3 ? (1.0-p,1.0) : (0.0,1.0-p))
        end
        signed<0 && reverse!(uv)
        uv
    end
    u,v=_model_transfinite_ruled_sides!(sides,points,caller)
    return _ModelTransfiniteRuledGrid(m,t,nothing,sides,
        Dict{Tuple{Int,Int},NTuple{2,Float64}}(),Dict{Tuple{Int,Int},NTuple{3,Float64}}(),
        u,v,String(caller))
end

function Transfinite._interpolate_point(grid::_ModelTransfiniteRuledGrid,u,v,i::Int,j::Int)
    bottom,right,back_top,back_left=grid.sides
    L=length(bottom)-1;H=length(right)-1
    length(back_top)==L+1 && length(back_left)==H+1 && 0<i<L && 0<j<H ||
        throw(ArgumentError("$(grid.caller): ruled Surface grid interpolation loses its side rows"))
    u=grid.u[i+1];v=grid.v[j+1]
    left=back_left[H-j+1];top=back_top[L-i+1]
    s1=bottom[1];s2=bottom[end];s3=right[end];s4=back_top[end]
    uv=ntuple(2) do axis
        (1.0-u)*left[axis]+u*right[j+1][axis]+(1.0-v)*bottom[i+1][axis]+v*top[axis]-
        ((1.0-u)*(1.0-v)*s1[axis]+u*(1.0-v)*s2[axis]+
         u*v*s3[axis]+(1.0-u)*v*s4[axis])
    end
    grid.parameters[(i,j)]=uv
    return grid.points[(i,j)]=_model_transfinite_grid_point(grid,uv)
end

# Upstream smooths a ruled transfinite face in its (u,v) chart: boundary
# rows keep their Curve parameters, interior rows start from the Coons UV
# the grid evaluated, and the smoothed UV is re-evaluated on the surface.
function Transfinite._smooth_interpolated!(grid::_ModelTransfiniteRuledGrid,coords,
                                           width::Int,L::Int,H::Int,n::Int)
    bottom,right,back_top,back_left=grid.sides
    length(bottom)==L+1 && length(right)==H+1 && length(back_top)==L+1 &&
        length(back_left)==H+1 && length(grid.parameters)==(L-1)*(H-1) ||
        throw(ArgumentError("$(grid.caller): ruled Surface smoothing loses its UV rows"))
    uv=Matrix{Float64}(undef,2,size(coords,2))
    for j in 0:H,i in 0:L
        p=j==0 ? bottom[i+1] : i==L ? right[j+1] : j==H ? back_top[L-i+1] :
            i==0 ? back_left[H-j+1] : grid.parameters[(i,j)]
        row=i+1+j*width
        uv[1,row]=p[1];uv[2,row]=p[2]
    end
    Transfinite._elliptic_smooth!(uv,width,L,H,n)
    for j in 1:H-1,i in 1:L-1
        row=i+1+j*width
        grid.parameters[(i,j)]=(uv[1,row],uv[2,row])
        point=grid.points[(i,j)]=_model_transfinite_grid_point(grid,(uv[1,row],uv[2,row]))
        coords[1,row]=point[1];coords[2,row]=point[2];coords[3,row]=point[3]
    end
    return true
end

_model_transfinite_ruled_parameters(grid,mesh,L,H,rows,caller)=nothing
function _model_transfinite_ruled_parameters(grid::_ModelTransfiniteRuledGrid,mesh,L,H,rows,caller)
    length(grid.parameters)==(L-1)*(H-1) || throw(ArgumentError(
        "$caller: ruled Surface[$(grid.surface)] lacks its emitted UV rows"))
    parameters=Dict{Int32,Vector{Float64}}()
    for ((i,j),uv) in grid.parameters
        0<i<L && 0<j<H || throw(ArgumentError("$caller: ruled Surface UV row is outside its interior"))
        row=Int32(rows[i+1+j*(L+1)])
        point=grid.points[(i,j)]
        all(axis->isequal(point[axis],mesh.coords[axis,row]),1:3) || throw(ArgumentError(
            "$caller: ruled Surface[$(grid.surface)] emitted UV no longer binds its actual coordinate"))
        parameters[row]=collect(uv)
    end
    return parameters
end

# A triangular ruled Surface retains the UV returned by its projection. Public
# metadata uses that operation's parameters, rather than inverting its XYZ again.
struct _ModelTransfiniteRuledTriProjection
    model::GeoModel
    surface::Int
    lc::Float64
    caller::String
    parameters::Dict{Int32,NTuple{2,Float64}}
end

function _model_transfinite_ruled_tri_uv(project::_ModelTransfiniteRuledTriProjection,point)
    silent=Returns(nothing)
    u,v=_ruled_xyz_to_uv(project.model,project.surface,point,1.0,project.lc,
        false,silent,silent,project.caller;on_surface=false)
    return (u,v)
end

function (project::_ModelTransfiniteRuledTriProjection)(point)
    u,v=_model_transfinite_ruled_tri_uv(project,point)
    return _ruled_surface_point(project.model,project.surface,u,v,project.caller)
end

function TransfiniteTriangle._project_point(project::_ModelTransfiniteRuledTriProjection,
                                          point,row::Int32)
    row>0 || throw(ArgumentError("$(project.caller): ruled triangular projection lacks its grid row"))
    uv=_model_transfinite_ruled_tri_uv(project,point)
    haskey(project.parameters,row) && throw(ArgumentError(
        "$(project.caller): ruled triangular projection repeats its grid row"))
    project.parameters[row]=uv
    return _ruled_surface_point(project.model,project.surface,uv[1],uv[2],project.caller)
end

_model_transfinite_projection_parameters(::Nothing,mesh,caller)=nothing
_model_transfinite_triangle_point(project::_ModelTransfiniteRuledTriProjection,uv,caller)=
    _ruled_surface_point(project.model,project.surface,uv[1],uv[2],caller)
function _model_transfinite_projection_parameters(project,mesh,caller)
    parameters=Dict{Int32,Vector{Float64}}()
    for (row,uv) in project.parameters
        1<=row<=nnodes(mesh) || throw(ArgumentError("$caller: ruled triangular UV row is outside its grid"))
        point=_model_transfinite_triangle_point(project,uv,caller)
        all(axis->isequal(point[axis],mesh.coords[axis,row]),1:3) || throw(ArgumentError(
            "$caller: ruled Surface[$(project.surface)] projected UV no longer binds its actual coordinate"))
        parameters[row]=collect(uv)
    end
    return parameters
end

# A triangular grid on a curved OpenCASCADE face blends the parameters of the nodes on
# its sides, as Gmsh does. The first corner is the collapsed one, so that it can be the
# pole of a sphere or the tip of a cone, where the parameters of two sides differ.
struct _ModelTransfiniteOccTriangle
    model::GeoModel
    surface::Int
    record::Any
    sides::NTuple{3,Vector{NTuple{2,Float64}}}
    corners::NTuple{2,NTuple{2,Float64}}    # the second and the third
    compact::Bool                   # rows as in `mesh_transfinite_triangle`
    along::Vector{Float64}          # chord parameters of the first and last side
    across::Vector{Float64}         # and of the second one
    caller::String
    parameters::Dict{Int32,NTuple{2,Float64}}
end

function _model_transfinite_occ_triangle(m,t,signed_curves,junctions,points,composite,input,rotates,caller)
    record=_model_transfinite_occ_record(m,t)
    curves=composite===nothing ? map(tuple,_model_transfinite_side_keys(m,signed_curves,junctions,caller)) :
        composite.curves
    sides=Tuple(map(curves) do side
        chain=NTuple{2,Float64}[]
        for signed in side
            uv=_model_transfinite_occ_side(m,t,record,abs(signed),input,caller)
            signed<0 && reverse!(uv)
            append!(chain,isempty(chain) ? uv : @view uv[2:end])
        end
        chain
    end)
    compact=m.meshing.transfinite_tri==1 && allequal(length.(points))
    # Without given corners the sides are turned until the first and the last one agree.
    turn=rotates && !compact && length(points[1])!=length(points[3])
    order=turn ? (2,3,1) : (1,2,3)
    sides=map(k->sides[k],order);points=map(k->points[k],order)
    corners=map(order[2:3]) do k
        uv=model_reparametrize_on_surface(m,0,junctions[k],Float64[],t)
        (uv[1],uv[2])
    end
    chords(first,last)=begin
        total=cumsum([0.0;[(hypot((first[i+1].-first[i])...)+hypot((last[i+1].-last[i])...))/2 for i in 1:length(first)-1]])
        total./total[end]
    end
    return _ModelTransfiniteOccTriangle(m,t,record,sides,corners,compact,chords(points[1],reverse(points[3])),
        chords(points[2],points[2]),String(caller),Dict{Int32,NTuple{2,Float64}}())
end

function TransfiniteTriangle._project_point(grid::_ModelTransfiniteOccTriangle,point,row::Int32)
    first_,second_,third_=grid.sides;L=length(first_)-1;H=length(second_)-1
    if grid.compact
        i=(isqrt(8*(row-1)+1)-1)÷2;j=row-1-(i*(i+1))÷2;v=j/i
        k=clamp(searchsortedfirst(grid.across,v),2,H+1)
        a=(v-grid.across[k-1])/(grid.across[k]-grid.across[k-1])
        side=second_[k-1].+a.*(second_[k].-second_[k-1])
    else
        i=(row-2)÷(H+1)+1;j=(row-2)%(H+1);v=grid.across[j+1];side=second_[j+1]
    end
    u=grid.along[i+1]
    uv=u.*side.+(1-v).*first_[i+1].+v.*third_[L-i+1].-(u*(1-v)).*grid.corners[1].-(u*v).*grid.corners[2]
    grid.parameters[row]=uv
    return _model_transfinite_triangle_point(grid,uv,grid.caller)
end
_model_transfinite_triangle_point(grid::_ModelTransfiniteOccTriangle,uv,caller)=
    Tuple(Float64.(_occ_surface_point(grid.record,uv[1],uv[2])))

# A place that smoothing found goes back to the face.
(grid::_ModelTransfiniteOccTriangle)(point)=
    Tuple(first(model_closest_point(grid.model,2,grid.surface,collect(Float64,point))))

