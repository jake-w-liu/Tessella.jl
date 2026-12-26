# General affine entity transforms, `Duplicata` copies, and post-transform
# coherence for the native `GeoModel`.
#
# Semantics mirror the Gmsh built-in kernel's `ApplicationOnShapes` +
# `ReplaceAllDuplicates` pipeline (`Geo.cpp`): a transform mutates the shared
# vertices of each listed entity in place, recursively through boundary
# topology, with every vertex moved at most once per statement; a coincident
# entity merge then restores coherence. `Duplicata` deep-copies entities at
# their current positions (fresh tags allocated through Gmsh's shared
# `Geometry.OldNewReg` counter) and is merge-free on its own — the copies are
# normally collapsed or spread by the enclosing transform statement.

const _COHERENCE_RTOL = 1e-8

# A fused affine map plus the exact sequence of 4×4 Gmsh `ApplicationOnShapes`
# matrices that realize it. `linear`/`offset` describe the map semantically
# (encoding representability checks); `steps` are the per-pass matrices Gmsh
# applies to each owned vertex, in order — `Rotate` is three passes
# (translate by -origin, rotate, translate by +origin), so coordinates match
# Gmsh's rounding bit-for-bit. Each step's fourth row also rewrites the
# vertex's hidden `w` (Geo.cpp `Vertex::w` → `m.point_w`): every built-in
# matrix except `Symmetry` has row 3 = (0,0,0,1), so only `Symmetry` lets w
# drift — and the drifted w then scales the homogeneous column of every later
# step on that vertex. `occ` carries the gp_Trsf/gp_GTrsf equivalent —
# (linear, loc) applied as M·p + loc — used for OCC-geometry records and
# OCC-owned vertices, where `occ.rotate`'s Rodrigues matrix rounds
# differently from Gmsh's SetRotationMatrix.
struct _AffineTransform
    linear::NTuple{9,Float64}   # row-major 3×3
    offset::NTuple{3,Float64}
    steps::Vector{NTuple{16,Float64}}  # row-major 4×4, homogeneous last column
    occ::@NamedTuple{linear::NTuple{9,Float64},loc::NTuple{3,Float64}}
end

# `gp_XYZ::Multiplied(gp_Mat)` row — x·M(i,1) unrounded into the rounded
# y·M(i,2), then z·M(i,3) unrounded into the partial (verified against the
# compiled libTKMath `fmadd` chain).
@inline _occ_matvec(L::NTuple{9,Float64}, v::NTuple{3,Float64}) =
    (fma(L[3],v[3],fma(L[1],v[1],L[2]*v[2])),
     fma(L[6],v[3],fma(L[4],v[1],L[5]*v[2])),
     fma(L[9],v[3],fma(L[7],v[1],L[8]*v[2])))

# `gp_Trsf::Transforms`: (M·p)·scale + loc. The uniform-scale factor is
# already folded into `occ.linear` for gp_GTrsf paths (dilate/affine), so the
# application is one M·p followed by the componentwise loc add.
@inline _occ_trsf_apply(t::_AffineTransform, p::NTuple{3,Float64}) =
    _occ_matvec(t.occ.linear,p) .+ t.occ.loc

@inline _occ_linear_apply(t::_AffineTransform, v::NTuple{3,Float64}) =
    _occ_matvec(t.occ.linear,v)

# `gp_Mat::SetRotation` — Rodrigues form I + sin·K + (1−cos)·K² with K the
# cross matrix of the normalized axis, built through OCCT's own pass order
# (K·s, += I, += K²·(1−cos)). The diagonal of K² contracts as
# −fma(X,X,Y·Y), and the libm calls go through the platform libm shims.
function _occ_rotation_matrix(axis::NTuple{3,Float64}, angle::Float64)
    axis=_rotation_axis_scaled(axis)
    mod=sqrt(fma(axis[3],axis[3],fma(axis[1],axis[1],axis[2]*axis[2])))
    A,B,C=axis[1]/mod,axis[2]/mod,axis[3]/mod
    s,c=_gm_sincos(angle)
    K=((0.0,-C,B),(C,0.0,-A),(-B,A,0.0))
    K2=((-fma(C,C,B*B),A*B,A*C),
        (A*B,-fma(A,A,C*C),B*C),
        (A*C,B*C,-fma(A,A,B*B)))
    omc=1.0-c
    return ntuple(9) do k
        i=(k-1)÷3+1; j=(k-1)%3+1
        (K[i][j]*s + (i==j ? 1.0 : 0.0)) + K2[i][j]*omc
    end
end

# `vecmat4x4` from Geo.cpp: res[i] = Σ_j mat[i][j]·vec[j] with vec=(x,y,z,1),
# accumulated in order. The shipped Gmsh binary rounds each product-add
# separately here (the `+=` loop does not fuse), while `SetRotationMatrix`'s
# matrix products do fuse — verified against the 4.15.2 binary.
@inline function _gmsh_matvec4x4(mat::NTuple{16,Float64}, p::NTuple{3,Float64})
    v=(p[1],p[2],p[3],1.0)
    return ntuple(3) do i
        acc=0.0
        for j in 1:4
            acc+=mat[4*(i-1)+j]*v[j]
        end
        acc
    end
end

# The same `vecmat4x4` pass threading the vertex's hidden homogeneous
# coordinate: vec=(x,y,z,w), all four output rows are computed, and pos[3]
# becomes the new w — exactly Geo.cpp's `v->w() = pos[3]` writeback.
@inline function _gmsh_matvec4x4_w(mat::NTuple{16,Float64},
                                   p::NTuple{3,Float64}, w::Float64)
    v=(p[1],p[2],p[3],w)
    pos=ntuple(4) do i
        acc=0.0
        for j in 1:4
            acc+=mat[4*(i-1)+j]*v[j]
        end
        acc
    end
    return (pos[1],pos[2],pos[3]),pos[4]
end

@inline function _affine_apply_steps(t::_AffineTransform, p::NTuple{3,Float64})
    for step in t.steps
        p=_gmsh_matvec4x4(step,p)
    end
    return p
end

@inline function _affine_apply_steps_w(t::_AffineTransform,
                                       p::NTuple{3,Float64}, w::Float64)
    for step in t.steps
        p,w=_gmsh_matvec4x4_w(step,p,w)
    end
    return p,w
end

@inline _dot(a::NTuple{3,Float64},b::NTuple{3,Float64}) =
    fma(a[3],b[3],fma(a[1],b[1],a[2]*b[2]))

@inline function _entity_label(dim::Int)
    dim==0 && return "Point"
    return _model_periodic_entity_label(dim)
end

@inline _gmsh_translation_step(d::NTuple{3,Float64}) =
    (1.0,0.0,0.0,d[1], 0.0,1.0,0.0,d[2], 0.0,0.0,1.0,d[3], 0.0,0.0,0.0,1.0)

function _affine_translation(delta, caller)
    d=_finite_vector3(delta,caller,"translation delta")
    return _AffineTransform((1.0,0.0,0.0,0.0,1.0,0.0,0.0,0.0,1.0),d,
                            [_gmsh_translation_step(d)],
                            (linear=(1.0,0.0,0.0,0.0,1.0,0.0,0.0,0.0,1.0),
                             loc=d))
end

function _affine_dilation(center, scale, caller)
    c=_finite_vector3(center,caller,"dilation center")
    scales=scale isa Real ?
        let s=_finite_scalar(scale,caller,"dilation scale"); (s,s,s) end :
        _finite_vector3(scale,caller,"dilation scales")
    (sx,sy,sz)=scales
    # SetDilatationMatrix: mat[i][3] = T[i]*(1-scale_i).
    step=(sx,0.0,0.0,c[1]*(1.0-sx),
          0.0,sy,0.0,c[2]*(1.0-sy),
          0.0,0.0,sz,c[3]*(1.0-sz),
          0.0,0.0,0.0,1.0)
    return _AffineTransform((sx,0.0,0.0,0.0,sy,0.0,0.0,0.0,sz),
                            (c[1]*(1-sx),c[2]*(1-sy),c[3]*(1-sz)),[step],
                            (linear=(sx,0.0,0.0,0.0,sy,0.0,0.0,0.0,sz),
                             loc=(c[1]*(1-sx),c[2]*(1-sy),c[3]*(1-sz))))
end

# `norme`/`prodve` from Gmsh's Numeric.h: normalization multiplies by the
# reciprocal; the cross product uses Gmsh's component order. `fma` replicates
# the fused multiply-add the compiled sum-of-products expressions produce
# (`norm3`/`prosca`: `fma(c,c,fma(a,a,b*b))`; `prodve`: the first product of
# each component fused, the second rounded).
@inline function _gmsh_norme(v::NTuple{3,Float64})
    v=_rotation_axis_scaled(v)
    mod=sqrt(fma(v[1],v[1],fma(v[2],v[2],v[3]*v[3])))
    mod==0.0 && return v
    inv=1.0/mod
    return (v[1]*inv,v[2]*inv,v[3]*inv)
end

@inline _gmsh_prodve(a::NTuple{3,Float64},b::NTuple{3,Float64}) =
    (fma(a[2],b[3],-(a[3]*b[2])),fma(-a[1],b[3],a[3]*b[1]),
     fma(a[1],b[2],-(a[2]*b[1])))

# Rescale only when squaring the finite direction would overflow or lose
# relative precision in the subnormal range. Ordinary axes retain the
# upstream normalization arithmetic and its bitwise output.
@inline function _rotation_axis_scaled(axis::NTuple{3,Float64})
    squared=fma(axis[1],axis[1],fma(axis[2],axis[2],axis[3]*axis[3]))
    isfinite(squared) && squared>=floatmin(Float64) && return axis
    scale=max(abs(axis[1]),abs(axis[2]),abs(axis[3]))
    scale==0.0 && return axis
    return (axis[1]/scale,axis[2]/scale,axis[3]/scale)
end

# SetRotationMatrix from Geo.cpp: orthonormal basis (axis, t1, t2) built by
# Gmsh's GramSchmidt, an in-basis rotation about the axis, then
# plan'·rot·plan with Gmsh's triple-loop order.
function _gmsh_rotation_matrix(axis::NTuple{3,Float64}, angle::Float64)
    axe=_rotation_axis_scaled(axis)
    if axe[1]!=0.0
        t1=(0.0,1.0,0.0);t2=(0.0,0.0,1.0)
    elseif axe[2]!=0.0
        t1=(1.0,0.0,0.0);t2=(0.0,0.0,1.0)
    else
        t1=(1.0,0.0,0.0);t2=(0.0,1.0,0.0)
    end
    # GramSchmidt(axe, t1, t2): v1=axis, v2=t1, v3=t2.
    axe=_gmsh_norme(axe)
    t1=_gmsh_norme(_gmsh_prodve(t2,axe))
    t2=_gmsh_norme(_gmsh_prodve(axe,t1))
    plan=(axe,t1,t2)   # rows
    s,c=_gm87_sincos(angle)
    rot=((1.0,0.0,0.0),(0.0,c,-s),(0.0,s,c))
    interm=ntuple(3) do i
        ntuple(3) do j
            acc=0.0
            for k in 1:3
                acc=fma(plan[k][i],rot[k][j],acc)   # invplan[i][k] = plan[k][i]
            end
            acc
        end
    end
    mat=ntuple(3) do i
        ntuple(3) do j
            acc=0.0
            for k in 1:3
                acc=fma(interm[i][k],plan[k][j],acc)
            end
            acc
        end
    end
    return (mat[1][1],mat[1][2],mat[1][3],0.0,
            mat[2][1],mat[2][2],mat[2][3],0.0,
            mat[3][1],mat[3][2],mat[3][3],0.0,
            0.0,0.0,0.0,1.0)
end

# Built-in sweep evaluations need only Gmsh's three matrix applications.
# Tuple steps avoid allocating a general affine/OCC record for every
# connector node, while preserving each rounded intermediate coordinate.
@inline function _extrude_rotation_steps(axis::NTuple{3,Float64},
                                         origin::NTuple{3,Float64},
                                         angle::Float64)
    return (_gmsh_translation_step((-origin[1],-origin[2],-origin[3])),
            _gmsh_rotation_matrix(axis,angle),_gmsh_translation_step(origin))
end

@inline function _extrude_rotate_point(axis::NTuple{3,Float64},
                                       origin::NTuple{3,Float64},
                                       angle::Float64,p::NTuple{3,Float64})
    # An exact multiple of 2π is the identity — snapping keeps a full-turn
    # sweep's closing row bitwise on its source row so the seam welds.
    mod(angle,2π)==0.0 && return p
    for step in _extrude_rotation_steps(axis,origin,angle)
        p=_gmsh_matvec4x4(step,p)
    end
    return p
end

function _affine_rotation(axis, origin, angle, caller)
    a=_rotation_axis_scaled(_finite_vector3(axis,caller,"rotation axis"))
    o=_finite_vector3(origin,caller,"rotation origin")
    θ=_finite_scalar(angle,caller,"rotation angle")
    max(abs(a[1]),abs(a[2]),abs(a[3]))>0 ||
        throw(ArgumentError("$caller: rotation axis must be nonzero"))
    rstep=_gmsh_rotation_matrix(a,θ)
    L=(rstep[1],rstep[2],rstep[3],rstep[5],rstep[6],rstep[7],
       rstep[9],rstep[10],rstep[11])
    Ro=_gmsh_matvec4x4(rstep,o)
    # gp_Trsf::SetRotation: loc = A1.Location − M·A1.Location with the
    # Rodrigues-built M.
    Mo=_occ_rotation_matrix(a,θ)
    Mo_o=_occ_matvec(Mo,o)
    return _AffineTransform(L,(o[1]-Ro[1],o[2]-Ro[2],o[3]-Ro[3]),
                            [_gmsh_translation_step((-o[1],-o[2],-o[3])),
                             rstep,
                             _gmsh_translation_step(o)],
                            (linear=Mo,
                             loc=(o[1]-Mo_o[1],o[2]-Mo_o[2],o[3]-Mo_o[3])))
end

# The twist (rotate-then-translate) rigid motion of Gmsh's `TRANSLATE_ROTATE`
# extrusions: the revolved affine plus a final translation step. The OCC
# `gp_Trsf` record gains the same displacement in `loc` so the composed map
# stays a single rigid transform.
function _affine_translate_rotate(axis, origin, angle, delta, caller)
    rot=_affine_rotation(axis,origin,angle,caller)
    T=_finite_vector3(delta,caller,"translation delta")
    return _AffineTransform(rot.linear,
        (rot.offset[1]+T[1],rot.offset[2]+T[2],rot.offset[3]+T[3]),
        vcat(rot.steps,[_gmsh_translation_step(T)]),
        (linear=rot.occ.linear,
         loc=(rot.occ.loc[1]+T[1],rot.occ.loc[2]+T[2],
              rot.occ.loc[3]+T[3])))
end

# Reflection across the plane `A*x + B*y + C*z + D = 0` (Gmsh `Symmetry`). A
# degenerate zero normal takes Gmsh's `p -> 1e-12` floor and acts as identity.
function _affine_symmetry(a, b, c, d, caller)
    A=_finite_scalar(a,caller,"symmetry plane coefficient A")
    B=_finite_scalar(b,caller,"symmetry plane coefficient B")
    C=_finite_scalar(c,caller,"symmetry plane coefficient C")
    D=_finite_scalar(d,caller,"symmetry plane coefficient D")
    # The shipped binary does not fma-contract `SetSymmetryMatrix`: plain
    # rounded ops in the source's left-assoc order. Row 3 carries Gmsh's
    # upstream quirk `matrix[3][0] = B*C*F` (instead of 0) — it rewrites the
    # vertex's hidden w on every application.
    p=A*A+B*B+C*C
    p==0.0 && (p=1e-12)
    F=-2.0/p
    step=(1.0+A*A*F, A*B*F, A*C*F, A*D*F,
          A*B*F, 1.0+B*B*F, B*C*F, B*D*F,
          A*C*F, B*C*F, 1.0+C*C*F, C*D*F,
          B*C*F, 0.0, 0.0, 1.0)
    L=(step[1],step[2],step[3],step[5],step[6],step[7],step[9],step[10],step[11])
    # occ.symmetrize routes through gp_GTrsf with the identical vectorial
    # part and translation column.
    return _AffineTransform(L,(step[4],step[8],step[12]),[step],
                            (linear=L,loc=(step[4],step[8],step[12])))
end

"""
    transform_entities!(model, transform::_AffineTransform, entities; caller) -> entities

Apply an affine transform in place to the shared vertices of each listed
`(dimension, tag)` entity. Boundary topology is traversed recursively —
surfaces contribute their loops' curves' endpoints and volumes their shells' —
and each point is moved at most once per call, matching Gmsh's per-statement
transformed-point set. Compact volume encodings are updated when the transform
is representable (isotropic for spheres; axis-perpendicular isotropic for
cylinders and cones; recomputed corners for materialized `add_box!` volumes)
and are discarded with the shell topology preserved otherwise. A
coincident-entity coherence merge runs afterwards. The call is atomic:
non-representable transforms and non-finite results leave the model unchanged.
"""
function transform_entities!(m::GeoModel, t::_AffineTransform,
                             entities::AbstractVector{<:Tuple{Integer,Integer}};
                             caller::AbstractString="transform_entities!",
                             auto_coherence::Integer=true)
    normalized=NTuple{2,Int}[]
    for (dim,tag) in entities
        d=_dimension(dim,caller); tg=_tag(tag,caller,d)
        haskey(m.discrete,(d,tg)) && throw(ArgumentError(
            "$caller: discrete $(_entity_label(d))[$tg] is not transformable"))
        push!(normalized,(d,tg))
    end
    move=Int[]; seen=Set{Int}(); volumes=Int[]
    for (d,tg) in normalized
        for p in _entity_point_tags(m,d,tg,caller)
            haskey(m.discrete,(0,p)) && throw(ArgumentError("$caller: $(_entity_label(d))[$tg] " *
                "ends at the discrete Point[$p], which is not transformable"))
            p in seen || (push!(seen,p); push!(move,p))
        end
        d==3 && push!(volumes,tg)
    end
    plans=[_plan_volume_transform(m,tg,t,caller) for tg in volumes]
    geometry_plans=_plan_occ_geometry_transforms(m,normalized,t,caller)
    # Vertices on OCC-geometried edges transform through the gp_Trsf path
    # (one M·p + loc pass) rather than Gmsh's ApplicationOnShapes steps.
    occ_pts=Set{Int}()
    for (ct,g) in m.curve_geometry
        hasproperty(g,:occ) || continue
        a,b=m.curves[ct]
        push!(occ_pts,a); push!(occ_pts,b)
    end
    coords=[if tag in occ_pts
                (tag,_finite_result(_occ_trsf_apply(t,m.points[tag]),caller),
                 nothing)
            else
                # `vecmat4x4` threads the vertex's hidden w through every step
                # and writes row 3 back — `Symmetry`'s (B·C·F,0,0,1) row is
                # what lets it drift off 1 upstream.
                w=get(m.point_w,tag,1.0)
                p,nw=_affine_apply_steps_w(t,m.points[tag],w)
                (tag,_finite_result(p,caller),nw)
            end
            for tag in move]
    _occ_detach_curves!(m,Set(tag for (tag,p,_) in coords if p!=m.points[tag]);
        along=Set(curve for (curve,_) in geometry_plans[1]))
    for (tag,p,nw) in coords
        m.points[tag]=p
        nw===nothing && continue   # OCC-geometry vertices keep w untouched
        nw==1.0 ? delete!(m.point_w,tag) : (m.point_w[tag]=nw)
    end
    _geometry_moved!(m,move,t)
    for plan in plans
        _apply_volume_plan!(m,plan)
    end
    _apply_occ_geometry_plans!(m,geometry_plans)
    _reconcile_box_encodings!(m,seen)
    _reconcile_curved_encodings!(m,seen)
    # OCC_Internals::_transform rebinds transformed shapes without the
    # built-in GEO global duplicate pass. Only a complete OCC volume
    # selection takes that route; mixed selections keep their existing path.
    occ_volumes_only=!isempty(normalized) && all(entity->
        entity[1]==3 && _transform_complete_occ_volume(m,entity[2]),normalized)
    occ_volumes_only || iszero(auto_coherence) ||
        coherence!(m;remove_degenerated=auto_coherence>1)
    return normalized
end

# The duplication predicate `_occ_volume_entity` intentionally accepts any
# OCC boundary record. Transform routing needs every face and boundary curve
# to belong to the OCC representation; one OCC member of a built-in shell is
# insufficient. Empty/encoding-only volumes keep their existing route.
function _transform_complete_occ_volume(m::GeoModel,tag::Int)
    isempty(m.volumes[tag]) && return false
    for shell in m.volumes[tag], signed_surface in m.surface_loops[shell]
        surface=abs(signed_surface)
        geometry=get(m.surface_geometry,surface,nothing)
        (geometry!==nothing && hasproperty(geometry,:occ)) || return false
        for loop in m.surfaces[surface], curve in m.loops[loop]
            _occ_geometry(m,abs(curve))!==nothing || return false
        end
    end
    return true
end

# Curves and surfaces owned by one entity — the closure that carries OCC
# geometry records under a transform.
function _entity_closure_geometry(m::GeoModel, d::Int, tag::Int)
    curves=Int[]; surfaces=Int[]
    if d==1
        push!(curves,tag)
    elseif d==2
        push!(surfaces,tag)
        for l in m.surfaces[tag], c in m.loops[l]
            push!(curves,abs(c))
        end
    elseif d==3
        for shell in m.volumes[tag], signed_surface in m.surface_loops[shell]
            surface=abs(signed_surface)
            push!(surfaces,surface)
            for l in m.surfaces[surface], c in m.loops[l]
                push!(curves,abs(c))
            end
        end
    end
    return curves,surfaces
end

# Stage OCC curve/surface geometry record updates for the transformed entities.
# An OCC circle can only stay circular under an in-plane similarity; anything
# else is rejected atomically like the compact volume encodings.
function _plan_occ_geometry_transforms(m::GeoModel, normalized, t,
                                       caller::AbstractString)
    curve_plans=Tuple{Int,NamedTuple}[]
    surface_plans=Tuple{Int,NamedTuple}[]
    seen_curves=Set{Int}(); seen_surfaces=Set{Int}()
    tensor_cache=IdDict{_ModelNURBSSurface,_ModelNURBSSurface}()
    for (d,tag) in normalized
        curves,surfaces=_entity_closure_geometry(m,d,tag)
        for curve in curves
            curve in seen_curves && continue
            push!(seen_curves,curve)
            g=_occ_geometry(m,curve)
            g===nothing && continue
            what="Curve[$curve]"
            moved=_transform_occ_curve_record(m,curve,g,t,caller,what;tensor_cache)
            hasproperty(g,:detached) && (moved=merge(moved,(detached=true,)))
            push!(curve_plans,(curve,moved))
        end
        for surface in surfaces
            surface in seen_surfaces && continue
            push!(seen_surfaces,surface)
            g=get(m.surface_geometry,surface,nothing)
            (g===nothing || !hasproperty(g,:occ)) && continue
            push!(surface_plans,(surface,
                _transform_occ_surface_record(g,t,caller,"Surface[$surface]";tensor_cache)))
        end
    end
    return (curve_plans,surface_plans)
end

# Reflected conic shadow on the same parameter domain. A nonuniform
# reflection of a circle is an ellipse; a sheared frame is not representable
# by an axis-aligned ellipse and is rejected before publication.
function _reflect_occ_conic_shadow(source,t,caller,what)
    center=_finite_result(_occ_trsf_apply(t,source.center),caller)
    Xra=_occ_linear_apply(t,source.X)
    Yra=_occ_linear_apply(t,source.Y)
    sx=hypot(Xra...);sy=hypot(Yra...)
    (sx>0 && sy>0) || throw(ArgumentError(
        "$caller: reflection collapses $what"))
    X=(Xra[1]/sx,Xra[2]/sx,Xra[3]/sx)
    Y=(Yra[1]/sy,Yra[2]/sy,Yra[3]/sy)
    abs(_dot(X,Y))<=1e-12 || throw(ArgumentError(
        "$caller: sheared conic reflection is not representable on $what"))
    # The image-plane normal is X×Y, not a similarity-only image of n.
    cross=_occ_cross(X,Y)
    cross_norm=hypot(cross...)
    cross_norm>0 || throw(ArgumentError(
        "$caller: reflection collapses $what"))
    handedness=_dot(source.n,_occ_cross(source.X,source.Y))<0 ? -1.0 : 1.0
    n=ntuple(axis->handedness*cross[axis]/cross_norm,3)
    axis_tol=1e-12*max(sx,sy)
    reflected=if source.occ===:circle
        if abs(sx-sy)<=axis_tol
            merge(source,(center=center,X=X,Y=Y,n=n,r=source.r*sx,
                t0=source.t0,t1=source.t1))
        else
            # The exact NURBS poles form an ellipse; keep that analytic form
            # consistent instead of storing one circular radius.
            merge(source,(occ=:ellipse,center=center,X=X,Y=Y,n=n,
                rx=source.r*sx,ry=source.r*sy,
                t0=source.t0,t1=source.t1))
        end
    elseif source.occ===:ellipse
        merge(source,(center=center,X=X,Y=Y,n=n,
            rx=source.rx*sx,ry=source.ry*sy,t0=source.t0,t1=source.t1))
    else
        return source
    end
    if hasproperty(reflected,:native_geometry)
        native=_reflect_occ_conic_shadow(reflected.native_geometry,t,caller,what)
        reflected=merge(reflected,(native_geometry=native,))
    end
    return reflected
end

# The transformed OCC curve record for `curve`, or `g` unchanged when the
# record carries no coordinates.
function _transform_occ_curve_record(m::GeoModel, curve::Int, g,
                                     t::_AffineTransform, caller, what;tensor_cache=nothing)
    if hasproperty(g,:native_type) && g.occ in (:line,:circle,:ellipse)
        # a moved curve keeps the type that Gmsh gives it
        moved=_transform_occ_curve_record(m,curve,Base.structdiff(g,(native_type=nothing,)),
            t,caller,what;tensor_cache)
        return merge(moved,(native_type=g.native_type,))
    end
    if g.occ===:surface_iso
        return merge(g,(face=_transform_occ_surface_record(g.face,t,caller,what;tensor_cache),))
    end
    if g.occ===:degenerate
        # The bound face record embedded in the degenerate edge moves with
        # the surface transform; its pcurves are re-keyed/re-scaled by the
        # caller. A bare range-only record has no coordinates to update.
        hasproperty(g,:face) || return g
        return merge(g,(face=_transform_occ_surface_record(
            g.face,t,caller,what;tensor_cache),))
    end
    if g.occ===:copied_curve && hasproperty(g,:curve)
        new_curve=_model_occ_transform_nurbs_curve(g.curve,t,caller)
        if hasproperty(g, :approx_of)
            # A polynomial loft rim keeps its parameter under reflection.
            # Its fillet seed stays circular exactly when the transform is
            # a similarity in the circle's plane, regardless of axial scale.
            source = g.approx_of
            x = _occ_linear_apply(t, source.X)
            y = _occ_linear_apply(t, source.Y)
            sx, sy = hypot(x...), hypot(y...)
            if sx > 0 && sy > 0 && abs(sx-sy) <= 1e-12 * max(sx, sy) &&
                    abs(_dot(x, y)) <= 1e-12 * sx * sy
                shadow = _reflect_occ_conic_shadow(source, t, caller, what)
                return merge(g, (curve=new_curve, approx_of=shadow))
            end
            return merge(Base.structdiff(g, (approx_of=nothing,)), (curve=new_curve,))
        end
        source_kind=get(g,:converted_from,nothing)
        source_kind===nothing && return merge(g,(curve=new_curve,))
        # NURBS-converted analytic record: keep the inert analytic
        # metadata consistent with the transformed poles.
        source=merge(
            Base.structdiff(g,(occ=nothing,curve=nothing,
                converted_from=nothing)),
            (occ=source_kind,))
        if _linear_det(t.linear)<0 && source_kind in (:circle,:ellipse)
            # Reflection preserves the rational curve parameter: the poles
            # satisfy p'(t)=T·p(t), so the analytic shadow uses the reflected
            # frame with the SAME [t0,t1] domain (no traversal flip).
            shadow=_reflect_occ_conic_shadow(source,t,caller,what)
            return merge(shadow,(occ=:copied_curve,
                converted_from=source_kind,curve=new_curve))
        end
        shadow=_transform_occ_curve_record(m,curve,source,t,caller,what;
                                           tensor_cache=tensor_cache)
        return merge(shadow,(occ=:copied_curve,
            converted_from=source_kind,curve=new_curve))
    end
    if g.occ===:circle
        return _transform_occ_circle(g,t,caller,what)
    elseif g.occ===:ellipse
        return _transform_occ_ellipse(g,t,caller,what)
    elseif g.occ===:line
        # Geom_TrimmedCurve::Transformed keeps its [t0,t1] bounds; the basis
        # gp_Lin moves as Location' = M·P + loc, Direction' = M·D — the
        # direction is not renormalized, so arc-length parameters stay
        # consistent under the same stretch as the endpoints.
        dir=_finite_result(_occ_linear_apply(t,g.dir),caller)
        record=(occ=:line,origin=_occ_trsf_apply(t,g.origin),dir=dir,
                t0=g.t0,t1=g.t1)
        return hasproperty(g,:primitive) ?
            merge(record,(primitive=g.primitive,)) : record
    end
    return g
end

# Partial-sweep domain fields (`angle` on cylinders/cones/spheres,
# `lat1`/`lat2` on spheres) measure against the record's own axis/X/Y
# frame — since that frame transforms with the record, the domain
# intervals carry over verbatim.
function _occ_partial_face_fields(g)
    out=(;)
    haskey(g,:angle) && (out=merge(out,(angle=g.angle,)))
    haskey(g,:lat1) && (out=merge(out,(lat1=g.lat1,)))
    haskey(g,:lat2) && (out=merge(out,(lat2=g.lat2,)))
    return out
end

# The image `new` of the face record `old`, pointing where the image of the old
# normal points. A reflection turns ∂u×∂v against it, and OpenCASCADE reverses the
# face for that: a mirrored solid still points outwards.
function _occ_carry_orientation(new,old,t::_AffineTransform)
    reversed=xor(get(old,:reversed,false),_linear_det(t.linear)<0)
    return reversed==get(new,:reversed,false) ? new : merge(new,(reversed=reversed,))
end

function _transform_occ_surface_record(g, t::_AffineTransform, caller, what;tensor_cache=nothing)
    if hasproperty(g,:native_type) && !_model_nurbs_surface(g)
        moved=_transform_occ_surface_record(Base.structdiff(g,(native_type=nothing,)),
            t,caller,what;tensor_cache)
        return merge(moved,(native_type=g.native_type,))
    end
    if hasproperty(g,:natural_bounds)
        source=Base.structdiff(g,(natural_bounds=nothing,natural_collapsed=nothing))
        out=_transform_occ_surface_record(source,t,caller,what;tensor_cache)
        scale=_model_occ_pcurve_vscale(source,out,t)
        lo,hi=g.natural_bounds
        bounds=((lo[1],min(lo[2]*scale,hi[2]*scale)),(hi[1],max(lo[2]*scale,hi[2]*scale)))
        out=merge(out,(natural_bounds=bounds,reversed=get(g,:reversed,false),
            trimmed=get(g,:trimmed,false)))
        return merge(out,(natural_collapsed=_occ_natural_collapsed_sides(out),))
    end
    if _model_nurbs_surface(g)
        transform_patch=function()
            surface=g.patch.surface
            controls=map(point->_finite_result(_occ_trsf_apply(t,point),caller),surface.controls)
            updated=NURBS.NURBSSurface(surface.degree_u,surface.degree_v,
                surface.knots_u,surface.knots_v,controls,surface.weights)
            return _ModelNURBSSurface(g.patch.family,updated)
        end
        patch=tensor_cache===nothing ? transform_patch() : get!(transform_patch,tensor_cache,g.patch)
        out=if hasproperty(g,:analytic_chart)
            source=Base.structdiff(g,(patch=nothing,analytic_chart=nothing))
            analytic=_transform_occ_surface_record(source,t,caller,what;tensor_cache)
            maps=g.analytic_chart
            scale=_model_occ_pcurve_vscale(source,analytic,t)
            changed=scale==1. ? maps :
                (u=maps.u,v=_ModelOCCScaledReparam(maps.v,scale))
            merge(analytic,(patch=patch,analytic_chart=changed))
        elseif hasproperty(g,:reparam)
            # NURBS-converted analytic record: reflections negate a conic
            # parameter on spheres/tori, which the separable axis reparam
            # cannot represent — keep det>0 transforms exact on both
            # channels and reject mirrors loudly.
            # A generic tensor has no analytic shadow: its pole image
            # preserves the same source parameter map under reflection.
            generic_tensor=get(g,:occ,nothing) in (:tensor_bezier,:tensor_bspline)
            _linear_det(t.linear)<0 && !generic_tensor && throw(ArgumentError(
                "$caller: reflection of a NURBS-converted $what is " *
                    "not implemented"))
            analytic=_transform_occ_surface_record(Base.structdiff(
                g,(patch=nothing,reparam=nothing)),t,caller,what;
                tensor_cache=tensor_cache)
            merge(analytic,(patch=patch,reparam=g.reparam))
        elseif g.occ===:plane
            # a converted plane keeps its plane beside the patch, over the same u and v
            merge(g,_transform_occ_surface_record(Base.structdiff(g,(patch=nothing,)),
                t,caller,what;tensor_cache),(patch=patch,))
        else
            merge(g,(patch=patch,))
        end
        # A reclassified cap keeps its fitted plane in `plane_rec` —
        # the nested frame is a surface record too and must take the
        # same transform (the plane branch absorbs the stretch in its
        # basis, so its pcurves carry over verbatim like the parent's).
        hasproperty(g,:plane_rec) && (out=merge(out,
            (plane_rec=_transform_occ_surface_record(
                g.plane_rec,t,caller,what),)))
        return out
    end
    if g.occ===:sphere
        s2=_linear_isotropy(t.linear)
        s2===nothing && throw(ArgumentError(
            "$caller: transform is not representable on $what — " *
            "it requires an isotropic linear part"))
        axis=_occ_linear_apply(t,g.axis)
        X=_occ_linear_apply(t,g.X)
        Y=_occ_linear_apply(t,g.Y)
        return merge((occ=:sphere,
                center=_finite_result(
                    _occ_trsf_apply(t,g.center),caller),
                radius=g.radius*sqrt(s2),
                axis=_finite_result(axis./sqrt(_dot(axis,axis)),caller),
                X=_finite_result(X./sqrt(_dot(X,X)),caller),
                Y=_finite_result(Y./sqrt(_dot(Y,Y)),caller),
                pcurves=g.pcurves),_occ_partial_face_fields(g))
    elseif g.occ in (:cylinder,:cone)
        axis_vector=g.axis .* g.height
        tr=_transform_axis_encoding(
            t,g.center,axis_vector,caller,what)
        n=(tr.axis[1]/tr.height,tr.axis[2]/tr.height,
           tr.axis[3]/tr.height)
        X=_occ_linear_apply(t,g.X)
        X=_finite_result(X./sqrt(_dot(X,X)),caller)
        Y=_occ_linear_apply(t,g.Y)
        Y=_finite_result(Y./sqrt(_dot(Y,Y)),caller)
        out = merge(g.occ===:cylinder ?
            (occ=:cylinder,center=tr.center,axis=n,X=X,Y=Y,
             radius=g.radius*tr.perp,height=tr.height,
             pcurves=g.pcurves) :
            (occ=:cone,center=tr.center,axis=n,X=X,Y=Y,
             r1=g.r1*tr.perp,r2=g.r2*tr.perp,height=tr.height,
             pcurves=g.pcurves),_occ_partial_face_fields(g))
        if hasproperty(g, :v_bounds)
            scale = tr.height / g.height
            out = merge(out, (v_bounds=g.v_bounds .* scale,
                reversed=xor(g.reversed, _linear_det(t.linear) < 0)))
        end
        return out
    elseif g.occ===:torus
        # A torus only survives a similarity: the equator and the tube
        # must stay circular, which needs an isotropic linear part.
        s2=_linear_isotropy(t.linear)
        s2===nothing && throw(ArgumentError(
            "$caller: transform is not representable on $what — " *
            "it requires an isotropic linear part"))
        axis=_occ_linear_apply(t,g.axis)
        X=_occ_linear_apply(t,g.X)
        Y=_occ_linear_apply(t,g.Y)
        return (occ=:torus,
                center=_finite_result(
                    _occ_trsf_apply(t,g.center),caller),
                axis=_finite_result(axis./sqrt(_dot(axis,axis)),caller),
                X=_finite_result(X./sqrt(_dot(X,X)),caller),
                Y=_finite_result(Y./sqrt(_dot(Y,Y)),caller),
                r1=g.r1*sqrt(s2),r2=g.r2*sqrt(s2),angle=g.angle,
                pcurves=g.pcurves)
    elseif g.occ===:plane
        # `gp_Ax3::Transformed` — every direction takes the raw vectorial
        # part (unrenormalized: a `gp_GTrsf` scale stretches the frame and
        # the parametrization absorbs it, so the pcurves — and therefore
        # `uvb` — carry over verbatim). A `primitive` provenance marker
        # (materialized OCC Box face) survives the same way: the transform
        # keeps the record a parametrized plane, so the encoding that routed
        # the source face still applies to the image.
        # The axis stays the natural normal, which a reflection turns.
        axis=_occ_linear_apply(t,g.axis)
        record=(occ=:plane,
                center=_finite_result(
                    _occ_trsf_apply(t,g.center),caller),
                axis=_linear_det(t.linear)<0 ? .-axis : axis,
                X=_occ_linear_apply(t,g.X),
                Y=_occ_linear_apply(t,g.Y),
                reversed=g.reversed,pcurves=g.pcurves)
        # a plane of the Boolean engine has no `uvb`
        kept=NamedTuple{filter(k->hasproperty(g,k),(:uvb,:primitive))}(g)
        return merge(record,kept)
    end
    return g
end

function _apply_occ_geometry_plans!(m::GeoModel, plans)
    curve_plans,surface_plans=plans
    for (tag,record) in curve_plans
        m.curve_geometry[tag]=record
    end
    for (tag,record) in surface_plans
        m.surface_geometry[tag]=record
    end
    return nothing
end

# Transform an OCC circle record: the frame must remain orthonormal, which is
# exactly the condition that the transformed curve is still a circle.
function _transform_occ_circle(g, t::_AffineTransform, caller, what)
    center=_finite_result(_occ_trsf_apply(t,g.center),caller)
    X=_occ_linear_apply(t,g.X)
    Y=_occ_linear_apply(t,_occ_circle_y(g))
    sx=sqrt(_dot(X,X)); sy=sqrt(_dot(Y,Y))
    (sx>0 && sy>0) || throw(ArgumentError(
        "$caller: transform collapses $what"))
    tol=1e-12*max(sx*sx,sy*sy)
    (abs(sx*sx-sy*sy)<=tol && abs(_dot(X,Y))<=tol) || throw(ArgumentError(
        "$caller: transform is not representable on $what — " *
        "it would warp the circle into an ellipse"))
    n=_occ_linear_apply(t,g.n)
    nl=sqrt(_dot(n,n))
    nl>0 || throw(ArgumentError("$caller: transform collapses $what"))
    # Every transform keeps the parameter, p'(t) = T·p(t), a reflection too: it
    # turns the derived Y = n×X, so the image is stored with −T·n.
    _linear_det(t.linear)<0 && (n=.-n)
    transformed=(occ=:circle,center=center,
            n=(n[1]/nl,n[2]/nl,n[3]/nl),
            X=(X[1]/sx,X[2]/sx,X[3]/sx),
            Y=(Y[1]/sy,Y[2]/sy,Y[3]/sy),r=g.r*sx,
            t0=g.t0,t1=g.t1)
    if hasproperty(g,:native_geometry)
        native=_transform_occ_circle(g.native_geometry,t,caller,what)
        return merge(transformed,(native_geometry=native,))
    elseif hasproperty(g,:native_arithmetic)
        return merge(transformed,(native_arithmetic=true,))
    end
    return transformed
end

# `Geom_Ellipse::Transformed` — the same conformal-perpendicularity
# constraint as the circle, with independent semi-axis stretches
# rx′ = rx·|T·X|, ry′ = ry·|T·Y|, and the same rule for reflections.
function _transform_occ_ellipse(g, t::_AffineTransform, caller, what)
    center=_finite_result(_occ_trsf_apply(t,g.center),caller)
    X=_occ_linear_apply(t,g.X)
    Y=_occ_linear_apply(t,g.Y)
    sx=sqrt(_dot(X,X)); sy=sqrt(_dot(Y,Y))
    (sx>0 && sy>0) || throw(ArgumentError(
        "$caller: transform collapses $what"))
    tol=1e-12*max(sx*sx,sy*sy)
    abs(_dot(X,Y))<=tol || throw(ArgumentError(
        "$caller: transform is not representable on $what — " *
        "it would warp the ellipse off its axes"))
    n=_occ_linear_apply(t,g.n)
    nl=sqrt(_dot(n,n))
    nl>0 || throw(ArgumentError("$caller: transform collapses $what"))
    _linear_det(t.linear)<0 && (n=.-n)
    return (occ=:ellipse,center=center,
            n=(n[1]/nl,n[2]/nl,n[3]/nl),
            X=(X[1]/sx,X[2]/sx,X[3]/sx),
            Y=(Y[1]/sy,Y[2]/sy,Y[3]/sy),
            rx=g.rx*sx,ry=g.ry*sy,t0=g.t0,t1=g.t1)
end

# After independent sub-entity moves, keep a materialized curved primitive's
# encoding only while its boundary entities still satisfy it — the same
# reconcile-or-drop contract as `_reconcile_box_encodings!`.
function _reconcile_curved_encodings!(m::GeoModel, moved::Set{Int})
    for dict in (:cylinders,:spheres,:cones)
        store=getfield(m,dict)
        for tag in collect(keys(store))
            isempty(m.volumes[tag]) && continue
            owned=_model_volume_owned_points(m,tag)
            any(p->p in moved,owned) || continue
            _materialized_curved_consistent(m,tag) && continue
            delete!(store,tag)
        end
    end
    return nothing
end

# Point tags owned by one entity — the transform's atomic unit. Parent entities
# recurse through boundary topology; duplicate endpoints are deduplicated by the
# caller's per-statement set.
function _entity_point_tags(m::GeoModel, d::Int, tag::Int, caller)
    if d==0
        haskey(m.points,tag) || throw(ArgumentError("$caller: unknown Point[$tag]"))
        return (tag,)
    elseif d==1
        haskey(m.curves,tag) || throw(ArgumentError("$caller: unknown Curve[$tag]"))
        a,b=m.curves[tag]
        cps=get(m.curve_control_points,tag,Int[])
        return (a,b,cps...)
    elseif d==2
        haskey(m.surfaces,tag) || throw(ArgumentError(
            "$caller: unknown Surface[$tag]"))
        pts=Int[]
        for l in m.surfaces[tag]
            for c in m.loops[l]
                a,b=m.curves[abs(c)]
                push!(pts,a,b)
                append!(pts,get(m.curve_control_points,abs(c),Int[]))
            end
        end
        return pts
    else
        haskey(m.volumes,tag) || throw(ArgumentError("$caller: unknown Volume[$tag]"))
        pts=collect(_model_volume_owned_points(m,tag))
        for shell in m.volumes[tag], signed_surface in m.surface_loops[shell],
            loop in m.surfaces[abs(signed_surface)], signed_curve in m.loops[loop]
            append!(pts,get(m.curve_control_points,abs(signed_curve),Int[]))
        end
        return pts
    end
end

# A staged volume-encoding update, validated against pre-transform state and
# applied only after every point move commits.
function _plan_volume_transform(m::GeoModel, tag::Int, t::_AffineTransform,
                                caller)
    if haskey(m.cylinders,tag)
        rec=m.cylinders[tag]
        tr=_transform_axis_encoding(t,rec.center,rec.axis,caller,"Cylinder[$tag]")
        return (dict=:cylinders,tag=tag,
                record=(center=tr.center,axis=tr.axis,radius=rec.radius*tr.perp,
                        height=tr.height))
    elseif haskey(m.spheres,tag)
        rec=m.spheres[tag]
        s2=_linear_isotropy(t.linear)
        s2===nothing && throw(ArgumentError(
            "$caller: transform is not representable on implicit Sphere[$tag] — " *
            "it requires an isotropic linear part"))
        return (dict=:spheres,tag=tag,
                record=(center=_finite_result(
                            _occ_trsf_apply(t,rec.center),caller),
                        radius=rec.radius*sqrt(s2)))
    elseif haskey(m.cones,tag)
        rec=m.cones[tag]
        tr=_transform_axis_encoding(t,rec.center,rec.axis,caller,"Cone[$tag]")
        return (dict=:cones,tag=tag,
                record=(center=tr.center,axis=tr.axis,r1=rec.r1*tr.perp,
                        r2=rec.r2*tr.perp,height=tr.height))
    else
        return (dict=nothing,tag=tag,record=nothing)
    end
end

function _apply_volume_plan!(m::GeoModel, plan)
    plan.dict===nothing && return nothing
    getfield(m,plan.dict)[plan.tag]=plan.record
    return nothing
end

function _linear_det(L::NTuple{9,Float64})
    return L[1]*(L[5]*L[9]-L[6]*L[8])-L[2]*(L[4]*L[9]-L[6]*L[7])+
           L[3]*(L[4]*L[8]-L[5]*L[7])
end

# Squared isotropic scale of the linear part, or `nothing` when its Gram matrix
# is not a scaled identity.
function _linear_isotropy(L::NTuple{9,Float64})
    cols=((L[1],L[4],L[7]),(L[2],L[5],L[8]),(L[3],L[6],L[9]))
    d=(_dot(cols[1],cols[1]),_dot(cols[2],cols[2]),_dot(cols[3],cols[3]))
    s2=sum(d)/3
    s2>0 || return nothing
    tol=1e-12*s2
    (abs(d[1]-s2)<=tol && abs(d[2]-s2)<=tol && abs(d[3]-s2)<=tol &&
     abs(_dot(cols[1],cols[2]))<=tol && abs(_dot(cols[1],cols[3]))<=tol &&
     abs(_dot(cols[2],cols[3]))<=tol) || return nothing
    return s2
end

# Transform an axis-encoded primitive: the axis is a free vector (linear part
# only, length = height) and the cross-section radii scale by the transform's
# stretch perpendicular to it — representable only when that stretch is
# isotropic.
function _transform_axis_encoding(t::_AffineTransform, center, axis, caller, what)
    a=_occ_linear_apply(t,axis)
    n=sqrt(_dot(a,a))
    n>0 || throw(ArgumentError("$caller: transform collapses the axis of $what"))
    (u,v)=_perp_basis(a ./ n)
    uL=_occ_linear_apply(t,u); vL=_occ_linear_apply(t,v)
    g=(_dot(uL,uL),_dot(uL,vL),_dot(vL,vL))
    s2=(g[1]+g[3])/2
    s2>0 || throw(ArgumentError("$caller: transform collapses $what"))
    tol=1e-12*s2
    (abs(g[1]-s2)<=tol && abs(g[3]-s2)<=tol && abs(g[2])<=tol) || throw(ArgumentError(
        "$caller: transform is not representable on $what — it would warp the cross-section"))
    return (center=_finite_result(_occ_trsf_apply(t,center),caller),
            axis=_finite_result(a,caller),perp=sqrt(s2),height=n)
end

function _perp_basis(n::NTuple{3,Float64})
    ax,ay,az=abs.(n)
    seed=ax<=ay ? (ax<=az ? (1.0,0.0,0.0) : (0.0,0.0,1.0)) :
                  (ay<=az ? (0.0,1.0,0.0) : (0.0,0.0,1.0))
    u=(n[2]*seed[3]-n[3]*seed[2],n[3]*seed[1]-n[1]*seed[3],
       n[1]*seed[2]-n[2]*seed[1])
    u=u ./ sqrt(_dot(u,u))
    v=(n[2]*u[3]-n[3]*u[2],n[3]*u[1]-n[1]*u[3],n[1]*u[2]-n[2]*u[1])
    return (u,v)
end

# Compare each axis on its local span. A large origin on another axis
# must not hide a shear. Allow one rounding step at a translated corner,
# bounded so that opposite sides remain distinguishable.
@inline function _box_corner_matches(p,corner,spans)
    return all(1:3) do k
        d=abs(spans[k])
        abs(p[k]-corner[k])<=min(d/4,max(1e-9*d,eps(corner[k])))
    end
end

# Materialized `add_box!` volumes keep their `box_extents` encoding only while
# the shell still owns exactly the encoded corners (`_model_volume_bounds`
# validates this). After a point move, re-derive extents when the moved corners
# still form an axis-aligned box; otherwise drop the encoding so queries and
# meshing fall back to the explicit shell rather than reading stale bounds.
# `_volume_box_extents` is the keep-side: `owned` corner tags still on the
# per-axis extrema product yield re-derived extents, anything else `nothing`.
function _volume_box_extents(m::GeoModel,owned)
    # Built-in Duplicata gives each edge its own endpoint tags until
    # coherence. The eight distinct corner positions are what matter.
    length(owned)>=8 || return nothing
    mapped=[m.points[p] for p in owned]
    lo=ntuple(k->minimum(getindex.(mapped,k)),3)
    hi=ntuple(k->maximum(getindex.(mapped,k)),3)
    ext2=hi .- lo
    corners=[(x,y,z) for x in (lo[1],hi[1]),y in (lo[2],hi[2]),z in (lo[3],hi[3])]
    (all(e->e>0,ext2) && length(unique(mapped))==8 && all(
        c->any(p->_box_corner_matches(p,c,ext2),mapped),corners)) || return nothing
    return (lo[1],lo[2],lo[3],ext2[1],ext2[2],ext2[3])
end

# Public Point setters are immediate. Readers must see the edited shell
# without changing the cached encoding while a face is being moved.
function _current_box_extents(m::GeoModel,tag::Int,ext)
    moved=m.occ_kernel.moved_points
    isempty(moved) && return ext
    _model_volume_has_point(m,tag,moved) || return ext
    return _volume_box_extents(m,_model_volume_owned_points(m,tag))
end

function _reconcile_box_encodings!(m::GeoModel, moved::Set{Int})
    for tag in collect(keys(m.box_extents))
        owned=sort!(collect(_model_volume_owned_points(m,tag)))
        any(p->p in moved,owned) || continue
        new=_volume_box_extents(m,owned)
        new===nothing ? delete!(m.box_extents,tag) :
            (m.box_extents[tag]=new)
    end
    return nothing
end

"""
    coherence!(model; tol) -> Bool

Merge coincident entities the way Gmsh's `ReplaceAllDuplicates` does after a
transform: points within `tol` times the local bounding-box diagonal fuse
into the lowest tag, then curves sharing an endpoint pair, then surfaces whose
flattened boundary-curve sequences match. References are rewired through
physical groups, embeddings, periodic relations, discrete boundaries, compound
members, and transfinite corner lists. Automatic tag counters reset to the
largest surviving tag per merged dimension, matching `Geometry.OldNewReg`.
"""
function coherence!(m::GeoModel; tol::Real=_COHERENCE_RTOL,
                    remove_degenerated::Bool=false)
    maps=_coherence_merge!(m,tol;remove_degenerated=remove_degenerated)
    return !isempty(maps.points) || !isempty(maps.curves) ||
           !isempty(maps.surfaces) || !isempty(maps.removed)
end

# GEO's in-operation characteristic length (`AddToTemporaryBoundingBox`) is
# the unpadded bounding-box diagonal, with one as the zero-extent fallback.
# In particular, translating a model must not change which Points coincide.
# OCC circles can store just one seam Point; include their active curve bounds
# so that a closed circle's scale does not become its closing-roundoff error.
function _coherence_eps(m::GeoModel, tol::Real=_COHERENCE_RTOL)
    factor=Float64(tol)
    factor==0.0 && return 0.0
    isempty(m.points) && return factor
    lo=first(values(m.points)); hi=lo
    for p in values(m.points)
        lo=(min(lo[1],p[1]),min(lo[2],p[2]),min(lo[3],p[3]))
        hi=(max(hi[1],p[1]),max(hi[2],p[2]),max(hi[3],p[3]))
    end
    for tag in keys(m.curves)
        geometry=_occ_geometry(m,tag)
        (geometry===nothing || geometry.occ!==:circle) && continue
        bounds=_occ_circle_bounding_box(geometry)
        lo=(min(lo[1],bounds[1]),min(lo[2],bounds[2]),min(lo[3],bounds[3]))
        hi=(max(hi[1],bounds[4]),max(hi[2],bounds[5]),max(hi[3],bounds[6]))
    end
    scale=hypot(hi[1]-lo[1],hi[2]-lo[2],hi[3]-lo[3])
    scale==0.0 && return factor
    isfinite(scale) && return factor*scale
    # The coordinate differences or even their norm can overflow although
    # tol times that length is finite. Scale first on this exceptional path.
    isfinite(factor) || return factor
    magnitude=abs(factor)
    return copysign(hypot(magnitude*hi[1]-magnitude*lo[1],
        magnitude*hi[2]-magnitude*lo[2],magnitude*hi[3]-magnitude*lo[3]),factor)
end

# Two-tolerance-wide relative bins leave a half-bin margin for rounded
# subtraction/division. Cap their indices well below Float64's integer
# precision limit as well as Int's limit; otherwise near Points can round two
# bins apart when an explicitly tiny tolerance gives a quotient near 2^53.
# Saturation only coarsens candidate buckets: actual distance decides merging.
const _COHERENCE_BIN_LIMIT=Int(1)<<45
@inline function _coherence_spatial_component(value::Float64,origin::Float64,
                                               tolerance::Float64)
    difference=value-origin
    quotient=isfinite(difference) ? 0.5*(difference/tolerance) :
             0.5*(value/tolerance-origin/tolerance)
    quotient>=Float64(_COHERENCE_BIN_LIMIT) && return _COHERENCE_BIN_LIMIT
    quotient<=-Float64(_COHERENCE_BIN_LIMIT) && return -_COHERENCE_BIN_LIMIT
    return floor(Int,quotient)
end
@inline function _coherence_spatial_cell(p::NTuple{3,Float64},
        origin::NTuple{3,Float64},tolerance::Float64)
    tolerance==0.0 && return (0,0,0)
    return (_coherence_spatial_component(p[1],origin[1],tolerance),
            _coherence_spatial_component(p[2],origin[2],tolerance),
            _coherence_spatial_component(p[3],origin[3],tolerance))
end

# The entities that built-in coherence compares: OpenCASCADE has its own.
_coherence_tags(m::GeoModel,dim::Int,store)=
    sort!([tag for tag in keys(store) if !haskey(m.occ_kernel.bindings,(dim,tag)) &&
                                         !((dim,tag) in m.occ_kernel.unbound)])

# Run the three merge passes and return each dimension's dropped=>survivor
# tag map so callers can resolve post-merge entity tags.
function _coherence_merge!(m::GeoModel, tol::Real=_COHERENCE_RTOL;
                          enabled::Bool=true,remove_degenerated::Bool=false,
                          keep_points=nothing)
    enabled || return (points=Dict{Int,Int}(),curves=Dict{Int,Int}(),
                       surfaces=Dict{Int,Int}(),removed=Tuple{Int,Int}[])
    eps=_coherence_eps(m,tol)
    points=_merge_points!(m,eps;keep_points)
    curves=_merge_curves!(m)
    surfaces=_merge_surfaces!(m)
    removed=remove_degenerated ? _coherence_remove_degenerated!(m) :
                                Tuple{Int,Int}[]
    return (;points,curves,surfaces,removed)
end

# Mode 2 removes explicitly flagged built-in curves after duplicate merging.
# Native controls distinguish this from geometric collapse: unflagged closed
# or coincident-endpoint curves remain. Boundary entries disappear with each
# curve; a surface needs at least two entries, and a volume needs one surface.
# Points and unrelated native/imported mesh records retain their identities.
function _coherence_remove_degenerated!(m::GeoModel)
    curves=Set(tag for tag in m.meshing.degenerated
               if haskey(m.curves,tag) && _occ_geometry(m,tag)===nothing)
    for entries in values(m.loops)
        filter!(curve->!(abs(curve) in curves),entries)
    end
    surfaces=Set(tag for (tag,loops) in m.surfaces
                 if !(haskey(m.surface_geometry,tag) &&
                      hasproperty(m.surface_geometry[tag],:occ)) &&
                    all(_occ_geometry(m,abs(curve))===nothing
                        for loop in loops for curve in m.loops[loop]) &&
                    sum(length(m.loops[loop]) for loop in loops;init=0)<2)
    for entries in values(m.surface_loops)
        filter!(surface->!(abs(surface) in surfaces),entries)
    end
    volumes=Set(tag for (tag,shells) in m.volumes
                if !isempty(shells) && !_occ_volume_entity(m,tag) &&
                   all(shell->isempty(m.surface_loops[shell]),shells))
    removed=Tuple{Int,Int}[]
    for (dimension,tags) in ((1,curves),(2,surfaces),(3,volumes))
        for tag in sort!(collect(tags))
            push!(removed,(dimension,tag))
            tag==m.next_tag[dimension+1] && (m.next_tag[dimension+1]-=1)
        end
    end
    isempty(removed) && return removed
    _model_remove_records!(m,Set(removed);keep_stale_physical=true)
    _native_geo_kernel_forget!(m,removed)
    # Derived loops only carry a removed face's stored generatrices. Dropping
    # its unused loop mirrors the existing surface-duplicate cleanup.
    referenced=Set{Int}()
    for loops in values(m.surfaces);union!(referenced,loops);end
    for loop in collect(keys(m.loops))
        isempty(m.loops[loop]) && !(loop in referenced) && delete!(m.loops,loop)
    end
    return removed
end

"""
    merge_vertices!(model, tags; caller)

Gmsh's `Coherence Point{...}` / `mergeVertices`: snap every listed point to
the first tag's coordinates, then run the global coherence merge. Unknown
tags raise an error before any position is changed.
"""
function merge_vertices!(m::GeoModel, tags;
                         caller::AbstractString="merge_vertices!",
                         remove_degenerated::Bool=false)
    length(tags)<2 && return nothing
    haskey(m.points,tags[1]) || throw(ArgumentError(
        "$caller: unknown Point[$(tags[1])]"))
    for t in tags[2:end]
        haskey(m.points,t) || throw(ArgumentError("$caller: unknown Point[$t]"))
    end
    target=m.points[tags[1]]
    _occ_detach_curves!(m,Set(t for t in tags if m.points[t]!=target))
    for t in tags[2:end]
        m.points[t]=target
    end
    coherence!(m;remove_degenerated=remove_degenerated)
    return nothing
end

# Returns the dropped=>survivor tag map; empty when nothing merged.
# `Vertex` merge class — `(Typ != MSH_POINT, boundaryLayerIndex)` upstream;
# absent entries are ordinary `(false, 0)` records. `CompareTwoPoints` tests
# the class before position, so boundary-layer copies weld only within their
# own type+index class and an ordinary copy carrying a nonzero index stays
# coincident with — never folded into — the index-0 source it duplicated.
_point_bl_class(m::GeoModel,tag::Int)=
    get(m.meshing.point_bl,tag,(false,0))

function _merge_points!(m::GeoModel,eps;keep_points=nothing)
    mapping=Dict{Int,Int}()
    isempty(m.points) && return mapping
    # `keep_points` records created before this merge's class-aware form still
    # name `MSH_POINT_BND_LAYER` copies; fold them into the boundary-layer
    # class so both callers see one rule.
    if keep_points!==nothing
        for tag in keep_points
            haskey(m.meshing.point_bl,tag) ||
                (m.meshing.point_bl[tag]=(true,0))
        end
    end
    order=_coherence_tags(m,0,m.points)
    isempty(order) && return mapping
    if eps==0.0
        seen=Dict{Tuple{Bool,Int},Dict{NTuple{3,Float64},Int}}()
        for tag in order
            cls=_point_bl_class(m,tag)
            tab=get!(seen,cls,Dict{NTuple{3,Float64},Int}())
            p=m.points[tag]
            key=(p[1]==0.0 ? 0.0 : p[1],p[2]==0.0 ? 0.0 : p[2],
                 p[3]==0.0 ? 0.0 : p[3])
            keep=get(tab,key,0)
            keep==0 ? (tab[key]=tag) : (mapping[tag]=keep)
        end
    else
        origin=m.points[first(order)]
        grid=Dict{NTuple{3,Int},Vector{Int}}()
        for tag in order
            cls=_point_bl_class(m,tag)
            p=m.points[tag]
            cell=_coherence_spatial_cell(p,origin,eps)
            keep=0
            for dx in -1:1, dy in -1:1, dz in -1:1
                bucket=get(grid,(cell[1]+dx,cell[2]+dy,cell[3]+dz),nothing)
                bucket===nothing && continue
                for other in bucket
                    _point_bl_class(m,other)==cls || continue
                    if _points_close(p,m.points[other],eps)
                        keep=other; break
                    end
                end
                keep!=0 && break
            end
            if keep==0
                push!(get!(grid,cell,Int[]),tag)
            else
                mapping[tag]=keep
            end
        end
    end
    isempty(mapping) && return mapping
    # Every dropped tag maps to a survivor, so one pass over each store
    # rewires them all; a pass per dropped entity made this quadratic.
    _rewire_entity_refs!(m,0,mapping)
    for (c,(a,b)) in collect(m.curves)
        (haskey(mapping,a) || haskey(mapping,b)) &&
            (m.curves[c]=(get(mapping,a,a),get(mapping,b,b)))
    end
    for (c,cps) in collect(m.curve_control_points)
        any(p->haskey(mapping,p),cps) &&
            (m.curve_control_points[c]=[get(mapping,p,p) for p in cps])
    end
    for drop in sort!(collect(keys(mapping)))
        delete!(m.points,drop); delete!(m.point_size,drop)
        # The merge survivor keeps its own w; the dropped vertex's dies with it.
        delete!(m.point_w,drop)
        _drop_entity_state!(m,0,drop)
    end
    # `ReplaceDuplicatePoints` resets the counter only under `OldNewReg`.
    m.old_newreg &&
        (m.next_tag[1]=isempty(m.points) ? 0 : maximum(keys(m.points)))
    return mapping
end

function _merge_curves!(m::GeoModel)
    # Gmsh keeps signed records: `+c` and its reversed record `-c` are
    # distinct entries, and `CompareTwoCurves` compares them directed
    # (beg/end, or the control-point list when present). A copy created in
    # the reversed direction therefore merges into the surviving *reversed*
    # record, so the dropped tag maps to `-keep`. Group by the canonical
    # undirected key, then resolve each drop's sign from its direction.
    seen=Dict{Tuple{Symbol,Int,Vector{Int},Any,Int},Int}()
    dir=Dict{Int,Tuple{Vector{Int},Int}}()
    mapping=Dict{Int,Int}()
    for tag in _coherence_tags(m,1,m.curves)
        cps=get(m.curve_control_points,tag,Int[])
        a,b=m.curves[tag]
        dkey=isempty(cps) ? Int[a,b] : copy(cps)
        # `CompareTwoCurves` distinguishes by record type (Line/Circle/Ellipse
        # — Gmsh's CIRC and CIRC_INV records are equivalent, which Tessella's
        # unsigned types already express) and control-point count first, so
        # both are part of the undirected key. A plain built-in line stores
        # its endpoint controls implicitly, while DuplicateCurve materializes
        # them: compare the effective directed list so a fixed-edge copy
        # still merges with its source. The vector is canonicalized against
        # its own reversal. OCC curves fold their stored
        # geometry in too: two coincident closed circles sharing a seam vertex
        # only describe the same edge when center, axis, and radius agree.
        occ=_occ_geometry(m,tag)
        ctype=_curve_type(m,tag)
        # A layer's Curve is known by its source below: the copies of a circle that two
        # faces grow in opposite directions are one Curve.
        ctype===:boundary_layer && (occ=nothing)
        # An OCC ellipse's identity needs its major-axis direction as an
        # unsigned axis (rx≥ry → X) plus, for trimmed arcs, the parameter
        # span — complementary arcs on the same conic share both endpoints.
        signature=occ===nothing ? nothing :
                  occ.occ===:circle ? (occ.center,occ.n,occ.r) :
                  occ.occ===:ellipse ?
                      (occ.center,occ.n,occ.rx,occ.ry,
                       occ.rx>occ.ry ? min(occ.X,ntuple(i->-occ.X[i],3)) :
                       occ.ry>occ.rx ? min(occ.Y,ntuple(i->-occ.Y[i],3)) :
                       nothing,
                       occ.t1-occ.t0<_OCC_TWO_PI ? (occ.t0,occ.t1) : nothing) :
                  occ.occ===:line ? (occ.t0,occ.t1) : nothing
        # `CompareTwoCurves` separates `MSH_SEGM_BND_LAYER` records by
        # `abs(Extrude->geo.Source)` after the geometric comparison: two
        # boundary-layer duplicates with coincident controls stay distinct
        # when they name different source edges.
        source=ctype===:boundary_layer ? get(m.meshing.extrude_sources,(1,tag),(1,0))[2] : 0
        ukey=(ctype,length(dkey),min(dkey,reverse(dkey)),
              signature,abs(source))
        # The ends of a closed Curve do not tell its direction, the sign of its source does.
        directed=(dkey,a==b ? sign(source) : 0)
        if haskey(seen,ukey)
            keep=seen[ukey]
            mapping[tag]=directed==dir[keep] ? keep : -keep
        else
            seen[ukey]=tag
            dir[tag]=directed
        end
    end
    isempty(mapping) && return mapping
    _rewire_entity_refs!(m,1,mapping)
    _rewire_signed_members!(m.loops,mapping)
    for drop in sort!(collect(keys(mapping)))
        delete!(m.curves,drop)
        # The dropped curve's control points stay behind as unreferenced
        # vertices, matching Gmsh's destroyed-copy behavior.
        delete!(m.curve_control_points,drop)
        _drop_entity_state!(m,1,drop)
    end
    m.old_newreg &&
        (m.next_tag[2]=isempty(m.curves) ? 0 : maximum(keys(m.curves)))
    return mapping
end

function _merge_surfaces!(m::GeoModel)
    # `CompareTwoSurfaces` runs `Compare2Lists` over the generatrices with
    # `CompareAbsCurve`: both lists are sorted first and compared by
    # `abs(num)`, so equality is a multiset of absolute curve tags —
    # insensitive to loop order, starting edge, and orientation. A
    # boundary-layer surface additionally never welds with a non-layer record
    # (`Typ` mismatch) and separates from another boundary-layer surface when
    # `abs(Extrude->geo.Source)` differs — the chapeau's surface source and a
    # lateral's curve source keep their own classes.
    seen=Dict{Tuple{Vector{Int},Int},Int}()
    mapping=Dict{Int,Int}()
    for tag in _coherence_tags(m,2,m.surfaces)
        flat=Int[]
        for l in m.surfaces[tag]; append!(flat,abs.(m.loops[l])); end
        sort!(flat)
        spec=get(m.meshing.extrude_specs,(2,tag),nothing)
        bltype=spec isa NamedTuple &&
               get(spec,:type,nothing) in (:boundary_layer,:bl_surface)
        # `MSH_SURF_BND_LAYER` records compare `abs(Extrude->geo.Source)` —
        # a single integer space regardless of the source's dimension.
        blsrc=bltype ?
            begin
                link=get(m.meshing.extrude_sources,(2,tag),nothing)
                link===nothing ? 0 : abs(link[2])
            end : 0
        skey=(flat,bltype ? max(blsrc,1) : 0)
        haskey(seen,skey) ? (mapping[tag]=seen[skey]) : (seen[skey]=tag)
    end
    isempty(mapping) && return mapping
    _rewire_entity_refs!(m,2,mapping)
    _rewire_signed_members!(m.surface_loops,mapping)
    orphan_loops=Set{Int}()
    for drop in sort!(collect(keys(mapping)))
        union!(orphan_loops,m.surfaces[drop])
        delete!(m.surfaces,drop)
        _drop_entity_state!(m,2,drop)
    end
    for loops in values(m.surfaces); setdiff!(orphan_loops,loops); end
    for l in orphan_loops; delete!(m.loops,l); end
    m.old_newreg &&
        (m.next_tag[3]=isempty(m.surfaces) ? 0 : maximum(keys(m.surfaces)))
    return mapping
end

# Curve loops and surface loops hold signed tags, and a dropped Curve can map
# to the reversed record of its survivor.
function _rewire_signed_members!(loops,mapping::Dict{Int,Int})
    for (loop,members) in collect(loops)
        any(v->haskey(mapping,abs(v)),members) || continue
        loops[loop]=[haskey(mapping,abs(v)) ? sign(v)*mapping[abs(v)] : v
                     for v in members]
    end
    return nothing
end

# Replace references to the dropped entities (the keys of `mapping`) in every
# `(dim, tag)`-indexed or member-list store. Signed topology memberships
# (curve loops, surface loops) are rewired by the dedicated merge passes
# above. Homology requests name physical groups and chain dimensions, so an
# entity merge leaves them alone.
function _rewire_entity_refs!(m::GeoModel, dim::Int, mapping::Dict{Int,Int})
    m.meshing.mesh_authority=_model_mesh_without_entities(m.meshing.mesh_authority,
        Set((dim,tag) for tag in keys(mapping)))
    dropped(tag)=haskey(mapping,tag)
    survivor(tag)=haskey(mapping,tag) ? abs(mapping[tag]) : tag
    moved(key)=key[1]==dim && dropped(key[2]) ? (dim,survivor(key[2])) : key
    for (key,members) in collect(m.physical)
        key[1]==dim && any(dropped,members) &&
            (m.physical[key]=unique!(map(survivor,members)))
    end
    # A member of a declared group and a group of an entity are signed. Unlike
    # Gmsh 4.15.2, a merge keeps the minus sign that the user gave.
    for (key,members) in m.raw_physicals
        key[1]==dim && map!(v->haskey(mapping,abs(v)) ? sign(v)*mapping[abs(v)] : v,
                            members,members)
    end
    for tag in sort!(collect(keys(mapping)))
        groups=pop!(m.entity_physicals,(dim,tag),nothing)
        groups===nothing && continue
        keep=mapping[tag]
        joined=union!(get!(() -> Int[],m.entity_physicals,(dim,abs(keep))),sign(keep).*groups)
        sort!(joined;by=abs)
    end
    embeds=Dict{Tuple{Int,Int},Vector{NTuple{2,Int}}}()
    for (key,entities) in m.embeds
        new_key=moved(key)
        merged=unique!([moved(e) for e in entities])
        if haskey(embeds,new_key)
            append!(embeds[new_key],merged); unique!(embeds[new_key])
        else
            embeds[new_key]=merged
        end
    end
    m.embeds=embeds
    periodic=Dict{Tuple{Int,Int},ModelPeriodicConstraint}()
    for (key,c) in m.periodic
        c.dim==dim || (periodic[key]=c; continue)
        dropped(Int(c.slave_entity)) && continue   # slave entity is gone
        periodic[key]=ModelPeriodicConstraint(c.dim,c.slave_entity,
                                              Int32(survivor(Int(c.master_entity))),
                                              c.affine,c.reversed,c.atol,c.derived)
    end
    m.periodic=periodic
    m.discrete=_rewire_discrete_refs(m.discrete,dim,dropped,survivor,moved)
    m.meshing.attached=
        _rewire_discrete_refs(m.meshing.attached,dim,dropped,survivor,moved)
    m.meshing.compounds=Pair{Int,Vector{Int}}[
        cdim==dim ? cdim=>unique!(map(survivor,ctags)) : cdim=>copy(ctags)
        for (cdim,ctags) in m.meshing.compounds]
    if dim==0
        for (s,a) in collect(m.meshing.transfinite_surfaces)
            any(dropped,a.corners) && (m.meshing.transfinite_surfaces[s]=
                (arrangement=a.arrangement,corners=map(survivor,a.corners)))
        end
        for (v,corners) in collect(m.meshing.transfinite_volumes)
            any(dropped,corners) &&
                (m.meshing.transfinite_volumes[v]=map(survivor,corners))
        end
    end
    return nothing
end

# Only an entity bounded by a dropped one changes: a closed discrete Curve
# names its Point twice and must keep both ends.
function _rewire_discrete_refs(source,dim::Int,dropped,survivor,moved)
    result=Dict{Tuple{Int,Int},DiscreteEntity}()
    for (key,ent) in source
        if any(b->b[1]==dim && dropped(abs(b[2])),ent.boundary)
            ent.boundary=unique!([b[1]==dim ?
                (dim,sign(b[2])*survivor(abs(b[2]))) : b for b in ent.boundary])
        end
        result[moved(key)]=ent
    end
    return result
end

function _drop_entity_state!(m::GeoModel, dim::Int, tag::Int)
    key=(dim,tag)
    delete!(m.entity_names,key)
    delete!(m.entity_visibility,key)
    delete!(m.entity_colors,key)
    delete!(m.meshing.recombine,key)
    delete!(m.meshing.extrude,key)
    delete!(m.meshing.extrude_sources,key)
    delete!(m.meshing.extrude_specs,key)
    delete!(m.meshing.smoothing,key)
    delete!(m.meshing.reverse,key)
    delete!(m.meshing.algorithm,key)
    delete!(m.meshing.size_at_params,key)
    delete!(m.meshing.size_from_boundary,key)
    delete!(m.meshing.attached,key)
    if dim==0
        delete!(m.point_w,tag)
        delete!(m.meshing.point_bl,tag)
    elseif dim==1
        delete!(m.meshing.transfinite_curves,tag)
        delete!(m.meshing.degenerated,tag)
        delete!(m.curve_control_points,tag)
        delete!(m.curve_types,tag)
        delete!(m.curve_geometry,tag)
        delete!(m.curve_params,tag)
    elseif dim==2
        delete!(m.meshing.transfinite_surfaces,tag)
        delete!(m.meshing.orientation_stl,tag)
        delete!(m.meshing.orientation_geo_reverse,tag)
        delete!(m.meshing.applied_surface_reverse,tag)
        delete!(m.meshing.layer_nodes,tag)
        delete!(m.surface_types,tag)
        delete!(m.surface_geometry,tag)
    elseif dim==3
        delete!(m.meshing.transfinite_volumes,tag)
        delete!(m.meshing.outward_orientation,tag)
        delete!(m.meshing.quad_tri,tag)
    end
    return nothing
end

# ── Duplicata ────────────────────────────────────────────────────────────────

# Gmsh's shared `Geometry.OldNewReg` tag source: the maximum of the
# curve/surface/volume counters plus every live curve loop, surface loop,
# physical, and non-point discrete tag.
function _geo_newreg_tag(m::GeoModel)
    mx=max(m.next_tag[2],m.next_tag[3],m.next_tag[4],m.physical_tag_max)
    for t in keys(m.loops); t in m.derived_loops || (mx=max(mx,t)); end
    for (d,t) in keys(m.discrete); d>0 && (mx=max(mx,t)); end
    for t in keys(m.surface_loops); t in m.derived_surface_loops || (mx=max(mx,t)); end
    return mx+1
end

# `NEWCURVE()`/`NEWSURFACE()`/`NEWVOLUME()`: `NEWREG()` under
# `Geometry.OldNewReg`, the dimension's own `getMaxTag(dim) + 1` otherwise.
_geo_newreg_alloc!(m::GeoModel,dim::Int,caller) =
    m.old_newreg ? _alloc_tag!(m,dim,_geo_newreg_tag(m),caller) :
        _alloc_tag!(m,dim,0,caller)

"""
    duplicate_entities!(model, entities; caller) -> copies

Deep-copy each listed native entity at its current position, mirroring Gmsh's
`Duplicata`: copies carry no physical memberships or names, curve copies
allocate their two coincident endpoint vertices plus Gmsh's transient beg/end
vertex pair, and surface/volume copies recurse through boundary topology with
tags drawn from the `OldNewReg` counter. Coincident results stay unmerged —
an enclosing transform's coherence pass collapses them exactly like Gmsh.
"""
function duplicate_entities!(m::GeoModel,
                             entities::AbstractVector{<:Tuple{Integer,Integer}};
                             caller::AbstractString="duplicate_entities!")
    out=NTuple{2,Int}[]
    # One copy map per call, consulted only by OCC-geometry entities: like
    # `OCC_Internals.copy`, a duplicated edge/vertex is shared by every copied
    # face that references it, keeping periodic wires consistent.
    memo=(Dict{Int,Int}(),Dict{Int,Int}(),Dict{Int,Int}())
    for (dim,tag) in entities
        d=_dimension(dim,caller)
        # A negative tag is the Curve run backwards, and so is its copy.
        reversed=d==1 && tag<0
        tg=_tag(reversed ? -tag : tag,caller,d)
        haskey(m.discrete,(d,tg)) && !(d==0 && _use_discrete_point!(m,tg)) && throw(ArgumentError(
            "$caller: discrete $(_entity_label(d))[$tg] cannot be duplicated"))
        push!(out,(d,_duplicate_entity!(m,d,tg,caller,memo;reversed)))
    end
    return out
end

function _duplicate_entity!(m::GeoModel, d::Int, tag::Int, caller, memo;reversed::Bool=false)
    if d==0
        haskey(m.points,tag) || throw(ArgumentError("$caller: unknown Point[$tag]"))
        return _fresh_point_copy!(m,tag,caller)
    elseif d==1
        return _duplicate_curve!(m,tag,caller;memo=memo,reversed)
    elseif d==2
        return _duplicate_surface!(m,tag,caller,memo)
    else
        return _duplicate_volume!(m,tag,caller,memo)
    end
end

# Why Gmsh's `SplitCurve` refuses a curve, or `nothing`. The numbers are its
# codes of the curve types.
function _geo_split_curve_refusal(m::GeoModel,tag::Int)
    haskey(m.curves,tag) || return "Unknown curve $tag to split"
    kind=_declared_curve_type(m,tag)
    kind in (:line,:spline,:bspline) && return nothing
    code=kind===:circle ? 202 : kind===:ellipse ? 204 : kind===:nurbs ? 208 :
        kind===:bezier ? 209 : 0
    return "Cannot split curve $tag with type $code"
end

"""
    split_curve!(model, curve, points; caller) -> tags

Break a built-in line, spline or B-spline at those of `points` that are control
points of it. Each run of control points becomes a curve of the same type, which
replaces the original in curve loops and Physical groups. A closed curve joins
its first and last runs. Returns the new tags in order; the original is deleted.
"""
function split_curve!(m::GeoModel,curve::Int,points;caller::AbstractString="split_curve!")
    reason=_geo_split_curve_refusal(m,curve)
    reason===nothing || throw(ArgumentError("$caller: $reason"))
    # A Line of more than two points is a polyline and breaks at any of them.
    controls=haskey(m.curve_control_points,curve) ?
        copy(m.curve_control_points[curve]) : collect(m.curves[curve])
    breaks=Set{Int}(points)
    a,b=m.curves[curve]
    periodic=a==b;first_run=true;wrapped=false
    runs=Vector{Int}[];run=Int[]
    i=1;n=length(controls)
    while i<=n
        point=controls[i]
        push!(run,point)
        if point in breaks && length(run)>1
            wrapped && break
            (periodic && first_run) || push!(runs,copy(run))
            first_run=false
            run=[point]
        end
        if i==n && periodic && !first_run
            # The first control point repeats the last: go on after it.
            i=1;wrapped=true
        end
        i+=1
    end
    length(run)>1 && push!(runs,run)
    kind=_declared_curve_type(m,curve)
    pieces=Int[]
    for nodes in runs
        tag=_geo_newreg_alloc!(m,1,caller)
        m.curves[tag]=(first(nodes),last(nodes))
        (kind!==:line || length(nodes)>2) && (m.curve_control_points[tag]=nodes)
        kind===:line || (m.curve_types[tag]=kind)
        _geometry_bind_curve!(m,tag)
        push!(pieces,tag)
    end
    # Gmsh 4.15.2 loses the pieces of a reversed member of a Physical group.
    replaced(members)=reduce(vcat,[member==curve ? pieces : member==-curve ?
        -reverse(pieces) : [member] for member in members];init=Int[])
    for (loop,members) in m.loops
        any(c->abs(c)==curve,members) && (m.loops[loop]=replaced(members))
    end
    carried=get(m.entity_physicals,(1,curve),Int[])
    for groups in (m.raw_physicals,m.physical),(key,members) in groups
        key[1]==1 && any(c->abs(c)==curve,members) && (groups[key]=replaced(members))
    end
    for tag in pieces
        m.entity_physicals[(1,tag)]=copy(carried)
    end
    _geo_delete_entities!(m,[(1,curve)])
    return pieces
end

# Why Gmsh's compound splines refuse their input, or `nothing`.
function _geo_compound_curve_refusal(m::GeoModel,curves,intervals::Integer)
    isempty(curves) && return "Compound spline curve requires at least 1 input curve"
    intervals<0 && return "Negative number of intervals in compound spline"
    for curve in curves
        haskey(m.curves,abs(curve)) || return "Unknown GEO curve with tag $curve"
    end
    return nothing
end

"""
    compound_curve!(model, curves, intervals, kind, tag; caller) -> tag

Add the `:spline` or `:bspline` curve `tag` through the end points of `curves`
and `intervals-1` new Points inside each of them, at equal steps of the
parameter. A negative tag runs its curve backwards.
"""
function compound_curve!(m::GeoModel,curves,intervals::Integer,kind::Symbol,tag::Int;
                         caller::AbstractString="compound_curve!")
    reason=_geo_compound_curve_refusal(m,curves,intervals)
    reason===nothing || throw(ArgumentError("$caller: $reason"))
    size(point)=get(m.point_size,point,0.0)
    controls=Int[]
    for (i,signed) in enumerate(curves)
        curve=abs(signed)
        a,b=signed<0 ? reverse(m.curves[curve]) : m.curves[curve]
        i==1 && push!(controls,a)
        for j in 1:intervals-1
            u=j/intervals
            place=_model_curve_point(m,curve,signed<0 ? 1-u : u,caller)
            point=_alloc_tag!(m,0,0,caller)
            m.points[point]=Tuple(place)
            # A size is unset at 0, and so is one interpolated from it.
            m.point_size[point]=size(a)>0 && size(b)>0 ? (1-u)*size(a)+u*size(b) : 0.0
            push!(controls,point)
        end
        push!(controls,b)
    end
    m.curves[tag]=(first(controls),last(controls))
    m.curve_control_points[tag]=controls
    m.curve_types[tag]=kind
    _geometry_bind_curve!(m,tag)
    m.next_tag[2]=max(m.next_tag[2],tag)
    return tag
end

function _fresh_point_copy!(m::GeoModel, src::Int, caller, pmemo=nothing)
    pmemo!==nothing && haskey(pmemo,src) && return pmemo[src]
    t=_alloc_tag!(m,0,0,caller)
    m.points[t]=m.points[src]
    haskey(m.point_size,src) && (m.point_size[t]=m.point_size[src])
    places=m.meshing.native_geo_kernel.point_geometry
    haskey(places,src) && (places[t]=places[src])
    pmemo!==nothing && (pmemo[src]=t)
    return t
end

# True when the surface's own geometry or any boundary curve is an OCC record —
# such copies must share edge/vertex copies across the whole operation.
function _occ_surface_entity(m::GeoModel, src::Int)
    haskey(m.surface_geometry,src) && return true
    for l in m.surfaces[src], c in m.loops[l]
        _occ_geometry(m,abs(c))!==nothing && return true
    end
    return false
end

function _occ_volume_entity(m::GeoModel, src::Int)
    for sl in m.volumes[src], s in m.surface_loops[sl]
        _occ_surface_entity(m,abs(s)) && return true
    end
    return false
end

# `Surface::Generatrices` — upstream's canonical signed traversal of a face's
# wires, built by `SetSurfaceGeneratrices`. Each wire's stored entries fold
# the wire reference's sign with a hole flip, and the traversal order
# reverses whenever the wire sign differs from its position's canonical
# sign: `curve = entry * sign(wire) * (i>1 ? -1 : 1)`, iterated forward on
# `(i==1)==(wire>0)` and reversed otherwise. Since the `.geo` parser stores
# positive wire references only, the reachable forms reduce to the
# exterior's declared entries and each hole's `-reverse(entries)`. Product
# builders (`ExtrudeSurface` laterals, `DuplicateSurface` copies, the
# `geo.Source` links pairing them) iterate this canonical sequence — tag
# allocation and orientation both follow it, so iterating the raw declared
# loops mis-orders every holed face. The per-wire layout is returned so a
# caller can still group products back under Tessella's one-loop-per-wire
# storage.
function _geo_surface_generatrices(m::GeoModel, tag::Int)
    # Gmsh lists the Curves of a discrete Surface forward, all wires in one.
    record=get(m.discrete,(2,tag),nothing)
    record===nothing || return [Int[abs(curve) for (dim,curve) in record.boundary if dim==1]]
    canon=Vector{Int}[]
    for (i,l) in enumerate(m.surfaces[tag])
        entries=m.loops[abs(l)]
        xor(l<0,i>1) &&
            (entries=Int[-e for e in Iterators.reverse(entries)])
        push!(canon,entries)
    end
    return canon
end

# The inverse of `_geo_surface_generatrices`'s per-wire canonicalization:
# given the canonical product list for one wire (copies traversing the
# canonical direction, positive tags), produce the entries the stored loop
# must carry so the next canonicalization pass reconstructs that same list.
# A positive exterior reference stores its products forward; every hole
# wire stores the reversed-and-negated list — the same relation the source
# surface's declared `{5,6,7,8}` bears to its canonical `{-8,-7,-6,-5}`.
# Negative wire references flip the convention, matching the upstream
# `iLoop<0` branch.
_geo_surface_loop_stored(copies::AbstractVector{Int},i::Int,wire_sign::Int=1) =
    xor(wire_sign<0,i>1) ? Int[-c for c in Iterators.reverse(copies)] :
                         copies

# Gmsh's `DuplicateCurve` allocates the curve tag first (shared `NEWREG`
# counter), then one coincident copy per control point — stored on the copy as
# its `curve_control_points` — and finally the wired beg/end vertex copies.
# For a plain line the source control list is its endpoint pair, so each
# curve copy burns four point tags: two orphans, then the wired pair.
# `reversed=true` mirrors `DuplicateCurve` applied to Gmsh's reversed-curve
# record: control points copy in reversed order and the copy is wired
# end-to-begin (beg copy = copy of the source's end vertex).
function _duplicate_curve!(m::GeoModel, src::Int, caller; reversed::Bool=false,
                           memo=nothing)
    _curve_known(m,src) || throw(ArgumentError("$caller: unknown Curve[$src]"))
    a,b=_model_curve_ends(m,src)
    all(point->haskey(m.points,point) || _use_discrete_point!(m,point),(a,b)) || throw(ArgumentError(
        "$caller: Curve[$src] has no begin or end Point"))
    occ=_occ_geometry(m,src)
    # OCC copies share through `memo`; a reversed copy is a distinct edge.
    !reversed && occ!==nothing && memo!==nothing && haskey(memo[2],src) &&
        return memo[2][src]
    # OCC curves carry their parametrization in `curve_geometry`, not control
    # points — duplicating must not invent any.
    source_cps=occ===nothing ? get(m.curve_control_points,src,Int[a,b]) : Int[]
    geometry=haskey(m.curve_geometry,src) ? m.curve_geometry[src] : nothing
    if reversed
        (a,b)=(b,a)
        # Gmsh's `CreateReversedCurve` inverts the control list except for
        # ellipses, where the center and major-axis points keep their
        # positions: [end, center, major, start].
        source_cps=_curve_type(m,src)==:ellipse && !isempty(source_cps) ?
            Int[source_cps[4],source_cps[2],source_cps[3],source_cps[1]] :
            reverse(source_cps)
        # A reversed OCC circle traverses its forward image at -t, so the
        # second in-plane direction flips sign: p_rev(t) = p_fwd(-t) =
        # center + r(cos t·X - sin t·Y).
        occ!==nothing && occ.occ===:circle &&
            (geometry=(occ=:circle,center=occ.center,
                       n=(-occ.n[1],-occ.n[2],-occ.n[3]),X=occ.X,
                       Y=(-occ.Y[1],-occ.Y[2],-occ.Y[3]),r=occ.r,
                       t0=-occ.t1,t1=-occ.t0))
        # A reversed OCC ellipse uses the same p_rev(t) = p_fwd(−t) frame
        # flip: X stays, Y and n negate.
        occ!==nothing && occ.occ===:ellipse &&
            (geometry=(occ=:ellipse,center=occ.center,
                       n=(-occ.n[1],-occ.n[2],-occ.n[3]),X=occ.X,
                       Y=(-occ.Y[1],-occ.Y[2],-occ.Y[3]),rx=occ.rx,ry=occ.ry,
                       t0=-occ.t1,t1=-occ.t0))
        # `CreateReversedCurve` mirrors the Nurbs knot vector in place
        # (k'[deg+N-i] = k[i]) and stores `ubeg' = 1-uend`, `uend' = 1-ubeg`.
        geometry!==nothing && hasproperty(geometry,:knots) &&
            (geometry=(knots=reverse(geometry.knots),deg=geometry.deg,
                       ubeg=1.0-geometry.uend,uend=1.0-geometry.ubeg))
        geometry!==nothing && hasproperty(geometry,:uv) &&
            (geometry=merge(geometry,(uv=reverse(geometry.uv),)))
    end
    t=_geo_newreg_alloc!(m,1,caller)
    isempty(source_cps) || (m.curve_control_points[t]=
        [_fresh_point_copy!(m,c,caller) for c in source_cps])
    pmemo=occ===nothing || memo===nothing ? nothing : memo[1]
    pa=_fresh_point_copy!(m,a,caller,pmemo)
    # A closed OCC edge's endpoints are one shared vertex, not two copies.
    pb=a==b ? pa : _fresh_point_copy!(m,b,caller,pmemo)
    m.curves[t]=(pa,pb)
    src in m.meshing.degenerated && push!(m.meshing.degenerated,t)
    haskey(m.curve_types,src) && (m.curve_types[t]=m.curve_types[src])
    geometry===nothing || (m.curve_geometry[t]=geometry)
    occ===nothing && _copy_meshing_method!(m,1,src,t;reversed)
    !reversed && occ!==nothing && memo!==nothing && (memo[2][src]=t)
    return t
end

function _duplicate_surface!(m::GeoModel, src::Int, caller, memo=nothing)
    haskey(m.surfaces,src) || throw(ArgumentError("$caller: unknown Surface[$src]"))
    occ=_occ_surface_entity(m,src)
    occ && memo!==nothing && haskey(memo[3],src) && return memo[3][src]
    t=_geo_newreg_alloc!(m,2,caller)
    loops=Int[];copies=Dict{Int,Int}()
    gen_loops=occ ? nothing : _geo_surface_generatrices(m,src)
    for (i,l) in enumerate(m.surfaces[src])
        # OCC copies share each memoized edge and keep the orientation sign in
        # the loop (`BRepBuilderAPI_Copy` preserves the wire's orientation
        # flags). The built-in `DuplicateSurface` instead resolves each
        # generatrix record first: a `-c` member duplicates the reversed
        # record (reversed data — mirrored Nurbs knots, `[1-uend,1-ubeg]`)
        # and the copy enters the new loop under a positive tag. Iterating
        # `ps->Generatrices` means the canonical signed traversal: a hole
        # wire's copies allocate in reversed-negated order like upstream.
        curves=occ ?
            [sign(c)*_duplicate_curve!(m,abs(c),caller;memo=memo)
             for c in m.loops[l]] :
            [_duplicate_curve!(m,abs(c),caller;reversed=c<0)
             for c in gen_loops[i]]
        occ && for (c,copy) in zip(m.loops[l],curves)
            copies[abs(c)]=abs(copy)
        end
        lt=(i==1 && !haskey(m.loops,t)) ? t :
           ((isempty(m.loops) ? 0 : maximum(keys(m.loops)))+1)
        m.loops[lt]=occ ? curves :
            _geo_surface_loop_stored(curves,i,sign(l))
        push!(m.derived_loops,lt)
        push!(loops,lt)
    end
    m.surfaces[t]=loops
    haskey(m.surface_types,src) && (m.surface_types[t]=m.surface_types[src])
    geometry=get(m.surface_geometry,src,nothing)
    if geometry!==nothing
        # the parameter curves are filed under the tags of the face's Curves
        hasproperty(geometry,:pcurves) && (geometry=merge(geometry,
            (pcurves=Dict{Int,NamedTuple}(get(copies,c,c)=>pc
                for (c,pc) in geometry.pcurves),)))
        m.surface_geometry[t]=geometry
    end
    occ || _copy_meshing_method!(m,2,src,t)
    occ && memo!==nothing && (memo[3][src]=t)
    return t
end

function _duplicate_volume!(m::GeoModel, src::Int, caller, memo=nothing)
    haskey(m.volumes,src) || throw(ArgumentError("$caller: unknown Volume[$src]"))
    occ=_occ_volume_entity(m,src)
    t=_geo_newreg_alloc!(m,3,caller)
    if !isempty(m.volumes[src])
        shells=Int[]
        for (i,sl) in enumerate(m.volumes[src])
            surfs=[sign(s)*_duplicate_surface!(m,abs(s),caller,
                                               occ ? memo : nothing)
                   for s in m.surface_loops[sl]]
            slt=(i==1 && !haskey(m.surface_loops,t)) ? t :
                ((isempty(m.surface_loops) ? 0 : maximum(keys(m.surface_loops)))+1)
            m.surface_loops[slt]=surfs
            push!(m.derived_surface_loops,slt)
            push!(shells,slt)
        end
        m.volumes[t]=shells
    else
        m.volumes[t]=Int[]
    end
    if haskey(m.box_extents,src)
        ext=_current_box_extents(m,src,m.box_extents[src])
        ext===nothing || (m.box_extents[t]=ext)
    end
    haskey(m.cylinders,src) && (m.cylinders[t]=m.cylinders[src])
    haskey(m.spheres,src) && (m.spheres[t]=m.spheres[src])
    haskey(m.cones,src) && (m.cones[t]=m.cones[src])
    haskey(m.booleans,src) && (m.booleans[t]=m.booleans[src])
    occ || _copy_meshing_method!(m,3,src,t)
    return t
end

# With `Geometry.CopyMeshingMethod` a copy in the built-in kernel takes the
# meshing method of its original as in Gmsh's `CopyCurve`, `CopySurface` and
# `CopyVolume`: not the corners, the arrangement and the smoothing of a
# transfinite entity.
function _copy_meshing_method!(m::GeoModel,dim::Int,src::Int,copy::Int;reversed::Bool=false)
    meshing=m.meshing
    meshing.copy_method || return nothing
    if dim==1
        law=get(meshing.transfinite_curves,src,nothing)
        # Gmsh refines the copy of a reversed Curve at the wrong end. Here the
        # nodes of the copy are the copies of the nodes.
        law===nothing || (meshing.transfinite_curves[copy]=
            reversed ? merge(law,(reversed=!law.reversed,)) : law)
        reversed || _copy_entry!(meshing.reverse,(1,src),(1,copy))
    elseif dim==2
        law=get(meshing.transfinite_surfaces,src,nothing)
        if law!==nothing
            isempty(law.corners) ||
                @warn "Only automatic transfinite surface specifications can be copied"
            meshing.transfinite_surfaces[copy]=(arrangement=:left,corners=Int[])
        end
        for entries in (meshing.recombine,meshing.reverse,meshing.algorithm,
                        meshing.size_from_boundary)
            _copy_entry!(entries,(2,src),(2,copy))
        end
    else
        corners=get(meshing.transfinite_volumes,src,nothing)
        if corners!==nothing
            isempty(corners) ||
                @warn "Only automatic transfinite volume specifications can be copied"
            meshing.transfinite_volumes[copy]=Int[]
        end
        src in meshing.quad_tri && push!(meshing.quad_tri,copy)
        _copy_entry!(meshing.recombine,(3,src),(3,copy))
    end
    return nothing
end

function _copy_entry!(entries,src,copy)
    haskey(entries,src) && (entries[copy]=entries[src])
    return nothing
end

# ── Extrude ────────────────────────────────────────────────────────────────
#
# Gmsh built-in translational `Extrude {dx,dy,dz} { ... }` (`ExtrudeShapes`
# plus `ExtrudePoint`/`ExtrudeCurve`/`ExtrudeSurface` in Geo.cpp). Every
# listed entity is deep-copied and translated; the copy is the "top" and the
# swept topology is the "body": a point yields a connecting curve, a curve a
# ruled lateral surface, and a surface a volume bounded by the source
# (orientation -1), the top (+1), and one lateral surface per generatrix
# (signed by the generatrix's sign). The flat result list holds `[top, body]`
# per input entity.
#
# Tag allocation follows Gmsh's counter order exactly. A curve copy burns one
# shared `NEWREG` tag plus four point tags (two control-point orphans, then
# the wired pair); a generatrix extrusion burns its own curve copy, the two
# endpoint copies, the connecting curves, and the lateral surface; a surface
# extrusion additionally burns one transient surface tag (Gmsh's
# backward-compatible re-tag of the top surface) and allocates the volume
# from the dedicated volume counter (the `oldNewreg=0` hack). Coincident
# copies collapse in a single `ReplaceAllDuplicates` pass at the end of each
# top-level entity's extrusion; a fully coincident point or curve extrusion
# returns the source tag and leaves the unmerged copies behind, exactly like
# Gmsh.

# Gmsh's `ExtrudeParams::geo`: the kernel `type` plus its operands. `:translate`
# carries the displacement `T`; `:rotate` carries the revolved `axis`/`origin`/
# `angle` and `rot`, the precomputed Gmsh rotation transform (three sequential
# 4×4 applications, bit-identical to `ApplyTransformationToPoint`);
# `:translate_rotate` carries the same plus the post-rotation displacement
# `T` folded into `rot`'s fourth step, and the `spline_points` generatrix
# subdivision count from `Geometry.ExtrudeSplinePoints`.
_extrude_spec_translate(delta::NTuple{3,Float64}) = (type=:translate,T=delta)
function _extrude_spec_rotate(axis, origin, angle, caller)
    a=_rotation_axis_scaled(_finite_vector3(axis,caller,"rotation axis"))
    o=_finite_vector3(origin,caller,"rotation origin")
    θ=_finite_scalar(angle,caller,"rotation angle")
    return (type=:rotate,rot=_affine_rotation(a,o,θ,caller),
            axis=a,origin=o,angle=θ)
end
function _extrude_spec_translate_rotate(axis, origin, angle, delta,
                                        spline_points::Integer, caller)
    a=_rotation_axis_scaled(_finite_vector3(axis,caller,"rotation axis"))
    o=_finite_vector3(origin,caller,"rotation origin")
    θ=_finite_scalar(angle,caller,"rotation angle")
    T=_finite_vector3(delta,caller,"translation delta")
    return (type=:translate_rotate,
            rot=_affine_translate_rotate(a,o,θ,T,caller),
            T=T,axis=a,origin=o,angle=θ,
            spline_points=trunc(Int,spline_points))
end

# The copy transform applied to chapeau points: the displacement for
# `:translate`, the translate/rotate/translate matrix sequence for `:rotate`,
# and the same plus the final `T` step for `:translate_rotate`.
_extrude_move(spec,p) = spec.type===:translate ? p .+ spec.T :
    _affine_apply_steps(spec.rot,p)

"""
    extrude_entities!(model, entities, delta; params=nothing, caller) -> tags

Translate-extrude every listed `(dim, tag)` entity — Points, Curves, and
Surfaces only — returning the flat `[top, body]` tag list Gmsh's built-in
`Extrude` produces. `params` is a `_GeoExtrudeParams` record (or `nothing`)
attached to every created entity. All inputs are validated before any entity
is created, so unknown or unsupported entities leave the model unchanged.
"""
function extrude_entities!(m::GeoModel,
                           entities::AbstractVector{<:Tuple{Integer,Integer}},
                           delta::NTuple{3,Float64};
                           params::Union{Nothing,_GeoExtrudeParams}=nothing,
                           return_lateral::Bool=true,
                           caller::AbstractString="extrude_entities!",
                           auto_coherence::Integer=true,
                           out_dims::Union{Nothing,Vector{Int}}=nothing)
    all(isfinite,delta) || throw(ArgumentError(
        "$caller: extrusion delta must be finite"))
    return _extrude_entities!(m,entities,_extrude_spec_translate(delta);
                             params=params,return_lateral=return_lateral,
                             caller=caller,auto_coherence=auto_coherence,
                             out_dims=out_dims)
end

"""
    revolve_entities!(model, entities, axis, origin, angle; ...) -> tags

Rotate-extrude every listed `(dim, tag)` entity by `angle` radians about the
axis through `origin` with direction `axis` — Gmsh's `revolve` (`Extrude
{{axis}, {point}, angle}`) with built-in-kernel semantics: swept vertices
produce `Circle` arcs wired `[start, axis-center, end]`, curve extrusions
produce ruled (or triangular) lateral surfaces, and surface extrusions
produce volumes. Tag allocation, signed-generatrix rules, `out` list layout,
and merge semantics match `ExtrudeShapes(ROTATE, ...)`.
"""
function revolve_entities!(m::GeoModel,
                           entities::AbstractVector{<:Tuple{Integer,Integer}},
                           axis, origin, angle;
                           params::Union{Nothing,_GeoExtrudeParams}=nothing,
                           return_lateral::Bool=true,
                           caller::AbstractString="revolve_entities!",
                           auto_coherence::Integer=true,
                           out_dims::Union{Nothing,Vector{Int}}=nothing)
    spec=_extrude_spec_rotate(axis,origin,angle,caller)
    return _extrude_entities!(m,entities,spec;
                             params=params,return_lateral=return_lateral,
                             caller=caller,auto_coherence=auto_coherence,
                             out_dims=out_dims)
end

"""
    twist_entities!(model, entities, axis, origin, delta, angle; ...) -> tags

Twist-extrude every listed `(dim, tag)` entity — Gmsh's `TRANSLATE_ROTATE`
(`Extrude {{dx,dy,dz}, {axis}, {point}, angle}`) with built-in-kernel
semantics: swept vertices produce `Spline` helices through
`spline_points` rotate-translate steps (`Geometry.ExtrudeSplinePoints`,
default 5), curve extrusions produce ruled lateral surfaces, and surface
extrusions produce volumes. Tag allocation, output lists, and merge
semantics match `ExtrudeShapes(TRANSLATE_ROTATE, ...)`.
"""
function twist_entities!(m::GeoModel,
                         entities::AbstractVector{<:Tuple{Integer,Integer}},
                         axis, origin, delta, angle;
                         spline_points::Integer=5,
                         params::Union{Nothing,_GeoExtrudeParams}=nothing,
                         return_lateral::Bool=true,
                         caller::AbstractString="twist_entities!",
                         auto_coherence::Integer=true,
                         out_dims::Union{Nothing,Vector{Int}}=nothing)
    spec=_extrude_spec_translate_rotate(axis,origin,angle,delta,
                                        spline_points,caller)
    return _extrude_entities!(m,entities,spec;
                             params=params,return_lateral=return_lateral,
                             caller=caller,auto_coherence=auto_coherence,
                             out_dims=out_dims)
end

# `ExtrudeShapes` output entry; `dims` (when requested) records each
# entry's dimension in parallel, the `outDimTags` of the API.
function _extrude_out!(out::Vector{Int},dims,tag,dim::Int)
    push!(out,tag)
    dims===nothing || push!(dims,dim)
    return nothing
end

function _extrude_entities!(m::GeoModel,
                            entities::AbstractVector{<:Tuple{Integer,Integer}},
                            spec;
                            params::Union{Nothing,_GeoExtrudeParams}=nothing,
                            return_lateral::Bool=true,
                            caller::AbstractString="extrude_entities!",
                            auto_coherence::Integer=true,
                            out_dims::Union{Nothing,Vector{Int}}=nothing)
    normalized=NTuple{2,Int}[]
    for (dim,tag) in entities
        d=_dimension(dim,caller)
        t=Int(tag)
        t==0 && throw(ArgumentError(
            "$caller: $(_entity_label(d)) tags must be nonzero"))
        tg=_tag(abs(t),caller,d)
        haskey(m.discrete,(d,tg)) && !(d==0 && _use_discrete_point!(m,tg)) && throw(ArgumentError(
            "$caller: discrete $(_entity_label(d))[$tg] cannot be extruded"))
        d==3 && throw(ArgumentError(
            "$caller: impossible to extrude Volume[$tg]"))
        store=d==0 ? m.points : d==1 ? m.curves : m.surfaces
        haskey(store,tg) || throw(ArgumentError(
            "$caller: unknown $(_entity_label(d))[$tg]"))
        # Gmsh keys the signed curve/surface records on the absolute tag; the
        # sign selects the reversed record for curves and feeds extrusion
        # metadata for surfaces. Point signs resolve to the absolute tag.
        push!(normalized,(d,d==0 ? tg : t))
    end
    out=Int[]
    for (d,tg) in normalized
        if d==0
            _extrude_point!(m,tg,spec,out,params,caller,auto_coherence,out_dims)
        elseif d==1
            _extrude_curve!(m,tg,spec,out,params,return_lateral,caller,auto_coherence,out_dims)
        else
            _extrude_surface!(m,tg,spec,out,params,return_lateral,caller,auto_coherence,out_dims)
        end
    end
    return out
end

# `ExtrudePoint`: copy the vertex, transform the copy, and wire a connecting
# curve — unless the copy still coincides with the source, in which case the
# source tag is returned and the orphan copy stays unmerged (the coherence
# pass is skipped entirely). `final=false` suppresses the merge for the
# nested endpoint extrusions inside `ExtrudeCurve`.
function _extrude_point_copy!(m::GeoModel, src::Int, spec,
                              params, caller)
    # Keep the operation's source characteristic length: a full-turn copy's
    # closing residue must not replace a zero-extent source's fallback scale.
    tolerance=_coherence_eps(m)
    chapeau=_fresh_point_copy!(m,src,caller)
    spec.type===:translate_rotate &&
        return _extrude_point_twist!(m,src,chapeau,spec,params,caller)
    m.points[chapeau]=_finite_result(
        _extrude_move(spec,m.points[chapeau]),caller)
    _geometry_moved!(m,chapeau,spec)
    _points_close(m.points[chapeau],m.points[src],tolerance) &&
        return (nothing,chapeau)
    curve=_geo_newreg_alloc!(m,1,caller)
    m.curves[curve]=(src,chapeau)
    if spec.type===:rotate
        # `MSH_SEGM_CIRC`: the swept arc is a three-point circle
        # [start, axis-center, end]; the center is the source's orthogonal
        # projection onto the axis, allocated *after* the curve tag exactly
        # like `DuplicateVertex` inside `ExtrudePoint`. `CreateCurve` seeds
        # `Circle.n=(0,0,1)` — the `EndCurve` fallback normal for degenerate
        # (half-turn) arcs.
        m.curve_types[curve]=:circle
        ax=_arc_norme(spec.axis)
        o=spec.origin;p=m.points[src]
        d=_arc_dot((p[1]-o[1],p[2]-o[2],p[3]-o[3]),ax)
        center=_alloc_tag!(m,0,0,caller)
        m.points[center]=(fma(d,ax[1],o[1]),fma(d,ax[2],o[2]),fma(d,ax[3],o[3]))
        m.curve_control_points[curve]=Int[src,center,chapeau]
        m.curve_geometry[curve]=(n=(0.0,0.0,1.0),)
    end
    if params!==nothing
        m.meshing.extrude[(1,curve)]=params
        m.meshing.extrude_sources[(1,curve)]=(0,src)
        m.meshing.extrude_specs[(1,curve)]=spec
    end
    return (curve,chapeau)
end

function _extrude_point!(m::GeoModel, src::Int, spec,
                         out::Vector{Int}, params, caller,auto_coherence::Integer,
                         dims=nothing)
    (curve,chapeau)=_extrude_point_copy!(m,src,spec,params,caller)
    if curve===nothing
        _extrude_out!(out,dims,src,0)
        return nothing
    end
    maps=_coherence_merge!(m;enabled=!iszero(auto_coherence),
                           remove_degenerated=auto_coherence>1)
    _extrude_out!(out,dims,get(maps.points,chapeau,chapeau),0)
    haskey(m.curves,curve) && _extrude_out!(out,dims,curve,1)
    return nothing
end

# `ExtrudePoint` TRANSLATE_ROTATE: the generatrix is a `MSH_SEGM_SPLN`
# through `extrudeSplinePoints` control points — each generated vertex is a
# fresh `DuplicateVertex` of the previous one, stepped by `angle/d` about the
# axis and `T/d` along the displacement (upstream divides by `d` but loops
# `extrudeSplinePoints` times, so a nonpositive count leaves the untransformed
# copy and a one-control-point "spline"). Unlike translate/rotate there is
# no `ComparePosition` early return — the curve is always created.
function _extrude_point_twist!(m::GeoModel, src::Int, chapeau::Int, spec,
                               params, caller)
    curve=_geo_newreg_alloc!(m,1,caller)
    m.curve_types[curve]=:spline
    d=spec.spline_points
    if d>0
        step=_affine_translate_rotate(spec.axis,spec.origin,
            spec.angle/d,spec.T./d,caller)
        m.points[chapeau]=_finite_result(
            _affine_apply_steps(step,m.points[chapeau]),caller)
        cps=Int[src,chapeau]
        prev=chapeau
        for i in 2:d
            np=_fresh_point_copy!(m,prev,caller)
            m.points[np]=_finite_result(
                _affine_apply_steps(step,m.points[np]),caller)
            push!(cps,np)
            prev=np
        end
        m.curves[curve]=(src,prev)
        m.curve_control_points[curve]=cps
        if params!==nothing
            m.meshing.extrude[(1,curve)]=params
            m.meshing.extrude_sources[(1,curve)]=(0,src)
            m.meshing.extrude_specs[(1,curve)]=spec
        end
        return (curve,prev)
    end
    m.curves[curve]=(src,chapeau)
    m.curve_control_points[curve]=Int[src]
    if params!==nothing
        m.meshing.extrude[(1,curve)]=params
        m.meshing.extrude_sources[(1,curve)]=(0,src)
        m.meshing.extrude_specs[(1,curve)]=spec
    end
    return (curve,chapeau)
end

# `ExtrudeCurve`: duplicate the curve, transform the copy's point set, extrude
# the (possibly signed) endpoints into connecting curves, and wire the lateral
# surface. Returns `(surf, chapeau)` or `nothing` when both connecting curves
# collapsed — Gmsh's `if(!CurveBeg && !CurveEnd) return ic` path.
function _extrude_curve_lateral!(m::GeoModel, c::Int, spec,
                                 params, caller)
    src=abs(c)
    a,b=m.curves[src]
    # For a negative generatrix Gmsh extrudes the reversed-curve record:
    # begin/end swap and the copy is wired end-to-begin.
    sbeg,send=c>0 ? (a,b) : (b,a)
    chapeau=_duplicate_curve!(m,src,caller;reversed=c<0)
    if params!==nothing
        m.meshing.extrude[(1,chapeau)]=params
        # `geo.Source = ic` — the signed generatrix tag drives `copyMesh`'s
        # direction like upstream.
        m.meshing.extrude_sources[(1,chapeau)]=(1,c)
        m.meshing.extrude_specs[(1,chapeau)]=spec
    end
    _transform_curve_points!(m,chapeau,spec,caller)
    _extrude_occ_transform!(m,1,chapeau,spec,caller)
    (cbeg,_)=_extrude_point_copy!(m,sbeg,spec,params,caller)
    (cend,_)=_extrude_point_copy!(m,send,spec,params,caller)
    (cbeg===nothing && cend===nothing) && return nothing
    return (_extrude_lateral_surface!(m,c,chapeau,cbeg,cend,spec,params,
                                     caller),
            chapeau)
end

function _extrude_curve!(m::GeoModel, c::Int, spec,
                         out::Vector{Int}, params, return_lateral::Bool,
                         caller,auto_coherence::Integer,dims=nothing)
    result=_extrude_curve_lateral!(m,c,spec,params,caller)
    if result===nothing
        # `if(!CurveBeg && !CurveEnd) return ic` — Gmsh returns the signed
        # input tag and leaves the unmerged copy behind.
        _extrude_out!(out,dims,c,1)
        return nothing
    end
    (surf,chapeau)=result
    maps=_coherence_merge!(m;enabled=!iszero(auto_coherence),
                           remove_degenerated=auto_coherence>1)
    top=get(maps.curves,chapeau,chapeau)
    haskey(m.curves,abs(top)) && _extrude_out!(out,dims,top,1)
    if haskey(m.surfaces,surf)
        _extrude_out!(out,dims,surf,2)
        # `Geometry.ExtrudeReturnLateralEntities` (default on) appends the
        # lateral generatrices besides the source and top curves. Gmsh's
        # filter compares `abs(record tag)` against the *signed* input, so a
        # negative generatrix keeps its own `-tag` in the result list.
        return_lateral || return nothing
        for g in m.loops[only(m.surfaces[surf])]
            (abs(g)==c || abs(g)==abs(top)) || _extrude_out!(out,dims,g,1)
        end
    end
    return nothing
end

# The lateral surface of a curve extrusion — generatrices `pc, CurveEnd,
# -chapeau, -CurveBeg`, or Gmsh's triangular three-edge variants when one
# connecting curve collapsed (`MSH_SURF_TRIC`).
function _extrude_lateral_surface!(m::GeoModel, src::Int, chapeau::Int,
                                   cbeg, cend, spec, params, caller)
    surf=_geo_newreg_alloc!(m,2,caller)
    # `src` is the signed generatrix record: `pc` for `ic>0`, the reversed
    # record for `ic<0` — the loop carries the source with its sign.
    generatrices=if cbeg===nothing
        Int[src,cend,-chapeau]
    elseif cend===nothing
        Int[-chapeau,-cbeg,src]
    else
        Int[src,cend,-chapeau,-cbeg]
    end
    lt=_geo_derived_loop_tag(m,surf)
    m.loops[lt]=generatrices
    push!(m.derived_loops,lt)
    m.surfaces[surf]=Int[lt]
    # `ExtrudeCurve`: a collapsed side gives a three-edge `MSH_SURF_TRIC`
    # patch, otherwise the four-generatrix `MSH_SURF_REGL` ruled surface.
    m.surface_types[surf]=length(generatrices)==4 ? :ruled : :tric
    if params!==nothing
        m.meshing.extrude[(2,surf)]=params
        # `geo.Mode = EXTRUDED_ENTITY` / `geo.Source = ic` — the signed
        # generatrix the sweep kernel sweeps.
        m.meshing.extrude_sources[(2,surf)]=(1,src)
        m.meshing.extrude_specs[(2,surf)]=spec
    end
    return surf
end

# `ExtrudeSurface`: burn the transient duplicate-surface tag, duplicate every
# generatrix into the top copy, allocate the volume on the dedicated volume
# counter, sweep each generatrix into a lateral surface, transform the top,
# re-tag it through a fresh `NEWSURFACE`, and wire the shell.
function _extrude_surface!(m::GeoModel, is::Int, spec,
                           out::Vector{Int}, params, return_lateral::Bool,
                           caller,auto_coherence::Integer,dims=nothing)
    tag=abs(is)   # `ps = FindSurface(std::abs(is))`; the sign is metadata-only
    _geo_newreg_alloc!(m,2,caller)   # transient chapeau tag — burned
    # `DuplicateSurface` and the lateral sweep both iterate
    # `ps->Generatrices` — the canonical signed wire traversal rather than
    # the declared loop order — so chapeau copies, `geo.Source` pairs, and
    # lateral tag allocation follow the source face's canonical sequence.
    gen_loops=_geo_surface_generatrices(m,tag)
    top_loops=[Int[_duplicate_curve!(m,abs(c),caller;reversed=c<0)
                   for c in entries] for entries in gen_loops]
    if params!==nothing
        for (i,copies) in enumerate(top_loops)
            # `geo.Source = c2num` — the signed source generatrix entry,
            # positionally paired with the duplicated top loop.
            source_loop=gen_loops[i]
            for (j,c) in enumerate(copies)
                m.meshing.extrude[(1,c)]=params
                m.meshing.extrude_sources[(1,c)]=(1,source_loop[j])
                m.meshing.extrude_specs[(1,c)]=spec
            end
        end
    end
    vol=_alloc_tag!(m,3,0,caller)
    if params!==nothing
        m.meshing.extrude[(3,vol)]=params
        # `geo.Mode = EXTRUDED_ENTITY` / `geo.Source = is` — the signed
        # source surface `meshGRegionExtruded` sweeps.
        m.meshing.extrude_sources[(3,vol)]=(2,is)
        m.meshing.extrude_specs[(3,vol)]=spec
    end
    laterals=Int[]
    for entries in gen_loops, c in entries
        result=_extrude_curve_lateral!(m,c,spec,params,caller)
        result===nothing && continue
        push!(laterals,c<0 ? -result[1] : result[1])
    end
    for copies in top_loops, c in copies
        _transform_curve_points!(m,c,spec,caller)
        _extrude_occ_transform!(m,1,c,spec,caller)
    end
    top=_geo_newreg_alloc!(m,2,caller)
    loop_tags=Int[]
    for (i,copies) in enumerate(top_loops)
        lt=i==1 ? _geo_derived_loop_tag(m,top) : _geo_next_loop_tag(m)
        # The stored wire keeps the declared-traversal convention — a hole
        # loop lists its copies reversed and negated — so a later generatrix
        # pass reconstructs this canonical order back out of `m.loops[lt]`.
        m.loops[lt]=_geo_surface_loop_stored(copies,i,
                                             sign(m.surfaces[tag][i]))
        push!(m.derived_loops,lt)
        push!(loop_tags,lt)
    end
    m.surfaces[top]=loop_tags
    # The top is `DuplicateSurface` output: it inherits the source's record
    # type (`Plane Surface` extrudes to a `Plane` cap) and geometry metadata.
    # OCC geometry records move with the copy — an unmodified record would
    # answer queries at the source's coordinates.
    haskey(m.surface_types,tag) && (m.surface_types[top]=m.surface_types[tag])
    haskey(m.surface_geometry,tag) &&
        (m.surface_geometry[top]=_extrude_occ_surface_transform(
            m.surface_geometry[tag],spec,caller,"Surface[$top]"))
    _geometry_bind_surface!(m,top)
    _occ_surface_entity(m,tag) || _copy_meshing_method!(m,2,tag,top)
    if params!==nothing
        m.meshing.extrude[(2,top)]=params
        # `geo.Mode = COPIED_ENTITY` / `geo.Source = is` — the copy path
        # `MeshExtrudedSurface` takes for top surfaces.
        m.meshing.extrude_sources[(2,top)]=(2,is)
        m.meshing.extrude_specs[(2,top)]=spec
    end
    slt=haskey(m.surface_loops,vol) ? _geo_next_surface_loop_tag(m) : vol
    # A swept or copied Volume holds its faces itself: no Surface Loop has a tag.
    m.surface_loops[slt]=vcat(-tag,top,laterals)
    push!(m.derived_surface_loops,slt)
    m.volumes[vol]=Int[slt]
    maps=_coherence_merge!(m;enabled=!iszero(auto_coherence),
                           remove_degenerated=auto_coherence>1)
    top_out=get(maps.surfaces,top,top)
    haskey(m.surfaces,top_out) && _extrude_out!(out,dims,top_out,2)
    haskey(m.volumes,vol) && _extrude_out!(out,dims,vol,3)
    # `Geometry.ExtrudeReturnLateralEntities` (default on) appends the
    # volume's boundary surfaces besides the source and top — the same
    # signed comparison Gmsh applies, so `is<0` keeps the `+tag` source
    # record in the result list. Boundary entries carry orientation signs;
    # the appended record tags are positive.
    return_lateral || return nothing
    for s in m.surface_loops[slt]
        side=get(maps.surfaces,abs(s),abs(s))
        (side==is || side==top_out) || _extrude_out!(out,dims,side,2)
    end
    return nothing
end

# Derived curve loops are keyed by the owning surface's tag when it is free,
# else the next unused loop tag — matching the `Curve Loop(N)` numbering in
# Gmsh's unrolled `.geo` output.
_geo_derived_loop_tag(m::GeoModel, surface_tag::Int) =
    haskey(m.loops,surface_tag) ? _geo_next_loop_tag(m) : surface_tag
_geo_next_loop_tag(m::GeoModel) =
    (isempty(m.loops) ? 0 : maximum(keys(m.loops)))+1
_geo_next_surface_loop_tag(m::GeoModel) =
    (isempty(m.surface_loops) ? 0 : maximum(keys(m.surface_loops)))+1

# Transform every vertex a curve owns — the wired endpoints plus its
# `curve_control_points` copies (Gmsh's `ApplyTransformationToCurve` reaches
# both).
function _transform_curve_points!(m::GeoModel, curve::Int, spec, caller)
    a,b=m.curves[curve]
    pts=Int[a,b]
    append!(pts,get(m.curve_control_points,curve,Int[]))
    for p in unique!(pts)
        m.points[p]=_finite_result(_extrude_move(spec,m.points[p]),caller)
    end
    _geometry_moved!(m,pts,spec)
    return nothing
end

# A duplicated OCC curve record moves with its copy: a translate/rotate
# extrusion is always rigid, so the transform stays representable. Built-in
# arc records carry only a fallback normal and need no update.
function _extrude_occ_transform!(m::GeoModel, dim::Int, tag::Int, spec, caller)
    if dim==1
        g=_occ_geometry(m,tag)
        g===nothing && return nothing
        m.curve_geometry[tag]=_transform_occ_curve_record(
            m,tag,g,_extrude_affine(spec,caller),caller,"Curve[$tag]")
    else
        g=get(m.surface_geometry,tag,nothing)
        (g===nothing || !hasproperty(g,:occ)) && return nothing
        m.surface_geometry[tag]=_transform_occ_surface_record(
            g,_extrude_affine(spec,caller),caller,"Surface[$tag]")
    end
    return nothing
end

# The `_AffineTransform` equivalent of the extrusion's copy transform —
# only OCC geometry records read it (chapeau points use `_extrude_move`).
_extrude_affine(spec, caller) = spec.type===:translate ?
    _affine_translation(spec.T,caller) : spec.rot

_extrude_occ_surface_transform(g, spec, caller, what) =
    (g===nothing || !hasproperty(g,:occ)) ? g :
    _transform_occ_surface_record(g,_extrude_affine(spec,caller),caller,what)
