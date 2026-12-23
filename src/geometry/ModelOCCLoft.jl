# ============================================================================
# `occ.addThruSections` — `OCC_Internals::addThruSections`:
# `BRepOffsetAPI_ThruSections` lofting through a sequence of bound wire
# sections (dim −1 shapes). Wires are consumed verbatim — gmsh calls
# `CheckCompatibility(false)`, so edges pair strictly in traversal order
# (no origin/orientation normalization); mismatched member counts reject
# like `BRepFill`'s inconsistent-profile check, and `makeSolid` requires
# closed wires exactly like `ts.AddWire`'s `wire.Closed()` gate.
#
# Every member edge is canonicalized to a directed NURBS curve on the
# normalized internal parameter ũ ∈ [0,1] (knot rescale is affine, hence
# exact; traversal-reversed members are pole/knot-reversed). `makeRuled`
# builds the v-degree-1 ruled patch between each pair of consecutive
# unified nets — the `GeomFill_Generator` construction — producing
# (nsec−1)·ne lateral faces; two sections always loft ruled. The default
# smooth path through three sections or more approximates the section nets
# in v in homogeneous coordinates the way `BRepOffsetAPI_ThruSections::
# TotalSurf` does (`Approx_BSplComputeLine`: ChordLength/Centripetal/
# IsoParametric parameters over the compatible section poles, one Bézier of
# degree nsec−1 when maxDegree — 8 by default, at least 2 — allows it, else
# knots at fractional-index parameters or the C2 cubic through every
# section), producing one face per edge column. Unification elevates
# lower-degree members and merges knot vectors through exact homogeneous
# knot insertion, so every lateral patch interpolates its boundary edges
# exactly.
#
# Seam edges join corresponding section vertices: straight line records on
# ruled faces, the surface's v-direction boundary interpolant (a
# `copied_curve` B-spline) on smooth faces. `makeSolid` caps the first/last
# sections through `_model_occ_plane_face_geometry` — the upstream
# `BRepBuilderAPI_MakeFace` contract, so nonplanar caps reject — and binds
# the whole shell as a volume. Section edges keep their own t→ũ pcurves:
# affine `lin2d` for line/B-spline members, the `tan2d` record for conics
# whose t→ũ map is the normalized tangent half-angle reparam. The loft
# never mutates the registry before every patch and record has staged.
# ============================================================================

# ── homogeneous-pole helpers ────────────────────────────────────────────────

function _loft_hcurve(c::NURBS.NURBSCurve)
    n=length(c.controls)
    Pw=Vector{NTuple{4,Float64}}(undef,n)
    @inbounds for i in 1:n
        w=c.weights[i]
        Pw[i]=(w*c.controls[i][1],w*c.controls[i][2],w*c.controls[i][3],w)
    end
    return Pw
end

function _loft_dehom(Pw,caller)
    n=length(Pw)
    controls=Vector{NTuple{3,Float64}}(undef,n)
    weights=Vector{Float64}(undef,n)
    @inbounds for i in 1:n
        w=Pw[i][4]
        (isfinite(w) && w>0.0) || throw(ArgumentError(
            "$caller: loft produced a non-positive control weight"))
        controls[i]=(Pw[i][1]/w,Pw[i][2]/w,Pw[i][3]/w)
        weights[i]=w
    end
    return controls,weights
end

# ── NURBS curve parameter surgery (all locus-exact) ─────────────────────────

# Same curve, reversed traversal direction, unchanged parameter range.
function _loft_nc_reverse(c::NURBS.NURBSCurve)
    s0=c.knots[1]; s1=c.knots[end]; n=length(c.controls)
    knots=Float64[s0+s1-c.knots[end+1-k] for k in 1:length(c.knots)]
    controls=NTuple{3,Float64}[c.controls[n+1-i] for i in 1:n]
    weights=Float64[c.weights[n+1-i] for i in 1:n]
    return NURBS.NURBSCurve(c.degree,knots,controls,weights)
end

# Affine rescale of the knot domain to [0,1] — exact reparametrization.
function _loft_nc_rescale01(c::NURBS.NURBSCurve)
    s0=c.knots[1]; s1=c.knots[end]
    Δ=s1-s0
    Δ>0.0 || throw(ArgumentError("addThruSections: degenerate knot range"))
    knots=Float64[(k-s0)/Δ for k in c.knots]
    return NURBS.NURBSCurve(c.degree,knots,c.controls,c.weights)
end

# Boehm single-knot insertion on the homogeneous pole net — the curve (as a
# parametrized locus) is unchanged; the knot vector gains `u` once.
function _loft_nc_insert(c::NURBS.NURBSCurve,u::Float64)
    p=c.degree; U=c.knots; n=length(c.controls)
    Pw=_loft_hcurve(c)
    # Span index: U[k] <= u < U[k+1] with k in [p+1, n].
    k=clamp(searchsortedlast(U,u),p+1,n)
    U2=Vector{Float64}(undef,length(U)+1)
    copyto!(U2,1,U,1,k); U2[k+1]=u; copyto!(U2,k+2,U,k+1,length(U)-k)
    P2=Vector{NTuple{4,Float64}}(undef,n+1)
    @inbounds for i in 1:k-p
        P2[i]=Pw[i]
    end
    @inbounds for i in k-p+1:k
        den=U[i+p]-U[i]
        α=den>0.0 ? (u-U[i])/den : 0.0
        a,b=Pw[i-1],Pw[i]
        P2[i]=(fma(α,b[1],fma(-α,a[1],a[1])),
               fma(α,b[2],fma(-α,a[2],a[2])),
               fma(α,b[3],fma(-α,a[3],a[3])),
               fma(α,b[4],fma(-α,a[4],a[4])))
    end
    @inbounds for i in k+1:n+1
        P2[i]=Pw[i-1]
    end
    controls,weights=_loft_dehom(P2,"addThruSections")
    return NURBS.NURBSCurve(p,U2,controls,weights)
end

# Raise one degree: drive interior knots to full multiplicity (Bézier split),
# elevate each segment (Prautzsch Q_i = (i/q)·P_{i−1} + (1−i/q)·P_i), rejoin
# at multiplicity q. Exact — the curve locus is unchanged.
function _loft_nc_elevate1(c::NURBS.NURBSCurve)
    p=c.degree
    # Drive every distinct interior knot to multiplicity p.
    interior = unique(@view c.knots[p+2:end-p-1])
    for u in interior
        mult=count(==(u),c.knots)
        for _ in mult+1:p
            c=_loft_nc_insert(c,u)
        end
    end
    U=c.knots; Pw=_loft_hcurve(c)
    # Full-multiplicity interior knots split the pole net into Bézier
    # segments of p+1 poles each.
    nseg = length(interior) + 1
    nseg*p+1==length(Pw) || throw(ArgumentError(
        "addThruSections: inconsistent Bézier decomposition"))
    q=p+1
    H=Vector{NTuple{4,Float64}}(undef,nseg*q+1)
    @inbounds for s in 0:nseg-1
        base=s*p; dst=s*q
        H[dst+1]=Pw[base+1]
        for i in 1:p
            α=i/q
            # Q_i = α·P_{i−1} + (1−α)·P_i
            a=Pw[base+i]; b=Pw[base+i+1]
            H[dst+i+1]=(fma(α,a[1],fma(-α,b[1],b[1])),
                        fma(α,a[2],fma(-α,b[2],b[2])),
                        fma(α,a[3],fma(-α,b[3],b[3])),
                        fma(α,a[4],fma(-α,b[4],b[4])))
        end
        s==nseg-1 && (H[dst+q+1]=Pw[base+p+1])
    end
    # Knots: ends at multiplicity q+1, each distinct interior knot at q.
    U2=Vector{Float64}(undef,2*(q+1)+(nseg-1)*q)
    U2[1:q+1].=U[1]; U2[end-q:end].=U[end]
    o=q+1
    # The input still has degree p. Reuse its distinct breaks so no knot
    # is lost to the extra endpoint multiplicity of the elevated curve.
    for u in interior
        U2[o+1:o+q].=u; o+=q
    end
    controls,weights=_loft_dehom(H,"addThruSections")
    return NURBS.NURBSCurve(q,U2,controls,weights)
end

function _loft_nc_elevate_to(c::NURBS.NURBSCurve,degree)
    while c.degree<degree
        c=_loft_nc_elevate1(c)
    end
    return c
end

# Elevate all curves to the common maximum degree, then insert knots until
# every curve carries the merged knot vector (max multiplicity per distinct
# value). All surgery is locus-preserving, so the returned curves coincide
# pointwise with the inputs on the shared [0,1] domain.
function _loft_nc_unify(curves)
    pmax=maximum(c.degree for c in curves)
    cs=[c.degree<pmax ? _loft_nc_elevate_to(c,pmax) : c for c in curves]
    mults=Dict{Float64,Int}()
    for c in cs
        seen=Dict{Float64,Int}()
        for u in @view c.knots[pmax+2:length(c.knots)-pmax-1]
            seen[u]=get(seen,u,0)+1
        end
        for (u,m) in seen
            mults[u]=max(get(mults,u,0),m)
        end
    end
    out=Vector{NURBS.NURBSCurve}(undef,length(cs))
    for (i,c) in pairs(cs)
        for (u,m) in mults
            have=count(==(u),c.knots)
            for _ in have+1:m
                c=_loft_nc_insert(c,u)
            end
        end
        out[i]=c
    end
    return out
end

# ── section edge canonicalization ───────────────────────────────────────────
#
# `_loft_edge_nc(geometry, rev, caller)` → (nc, umap) with `nc` the directed
# NURBS curve on ũ∈[0,1] and `umap` describing the edge's own t→ũ map:
#   (:lin,o,d)          — ũ = o + d·t
#   (:tan,inner,u0,us)  — ũ = u0 + us·inner(t),  inner a _ModelOCCConicReparam

function _loft_edge_nc(geometry,rev,caller)
    if geometry.occ===:line
        cv=_model_occ_nurbs_line(geometry,caller)
        nc=cv.curve; inner=nothing; tan=false
    elseif geometry.occ===:circle || geometry.occ===:ellipse
        # the converted conic is a plain rational quadratic; its knot
        # parameter relates to the edge's angle through the per-span chart
        cv=_model_occ_nurbs_conic(geometry,caller)
        nc=cv.curve
        inner=_model_occ_conic_chart(geometry.t0,geometry.t1); tan=true
    elseif hasproperty(geometry,:curve)
        cv=geometry.curve
        if cv isa _ModelOCCReparamCurve
            nc=cv.curve; inner=cv.reparam; tan=true
        elseif cv isa _ModelOCCNURBSCurve
            nc=cv.curve; inner=nothing; tan=false
        else
            throw(ArgumentError(
                "$caller: unsupported edge curve kind $(geometry.occ)"))
        end
    else
        throw(ArgumentError(
            "$caller: unsupported edge curve kind $(geometry.occ)"))
    end
    s0,s1=nc.knots[1],nc.knots[end]
    inv=1.0/(s1-s0)
    if rev
        nc=_loft_nc_reverse(nc)
        # traversal position of edge-t: ũ = (s1 − s(t))/Δs
        umap=tan ? (:tan,inner,s1*inv,-inv) : (:lin,s1*inv,-inv)
    else
        umap=tan ? (:tan,inner,-s0*inv,inv) : (:lin,-s0*inv,inv)
    end
    return _loft_nc_rescale01(nc),umap,(s0,s1)
end

# ── v-direction skinning (BRepOffsetAPI_ThruSections::TotalSurf) ────────────
#
# A smooth loft through three sections or more approximates the compatible
# section poles in v with `GeomFill_AppSurf` → `AppDef_BSplineCompute`
# (`Approx_BSplComputeLine`: degrees 2 … max(maxDegree, 2) with maxDegree 8
# by default, tolerance 1e-6, no parameter iterations, cutting, least
# squares). Its data (the `AppDef_MultiLine`) holds per section every pole of
# the whole section curve times its weight as a 3-D point and the weight as a
# 2-D point (w, 0). `_loft_occ_sections` builds that data,
# `_loft_occ_params` its section parameters, `_loft_occ_vfit` the knots,
# degree and the linear map from section data to v-poles; the map applied to
# each column's homogeneous poles gives the column's patch (the v-fit is
# linear, so it commutes with the degree elevation and knot insertion that
# relate a column's net to the concatenated section).

# The compatible sections: every section edge raised to the largest degree of
# all section edges (`GeomConvert_CompCurveToBSplineCurve` within a section,
# `GeomFill_Profiler` across them; `Geom_BSplineCurve::IncreaseDegree` adds
# one multiplicity per degree to every interior knot), each column's knots
# merged across the sections, the edges of a section joined C0 into one curve
# whose next edge's weights continue the previous edge's last weight, and a
# rational section's weights scaled to mean 1 (`GeomFill_Profiler`). Returns
# the MultiLine's homogeneous poles X (nsec × 3np) and weights W (nsec × np),
# and per section and column the factor scaling that column's homogeneous
# poles the same way. (OpenCASCADE also lowers a junction knot where two edges
# meet C1 in their [0,1] parameters; such sections are not matched.)
function _loft_occ_sections(nets)
    nsec=length(nets); ne=length(nets[1])
    pglob=maximum(c.degree for net in nets for c in net)
    cols=[_loft_nc_unify([_loft_nc_raise(nets[j][k],pglob) for j in 1:nsec])
          for k in 1:ne]
    np=sum(length(cols[k][1].controls) for k in 1:ne)-(ne-1)
    X=Matrix{Float64}(undef,nsec,3np); W=Matrix{Float64}(undef,nsec,np)
    scale=Matrix{Float64}(undef,nsec,ne)
    P=Vector{NTuple{3,Float64}}(undef,np)
    for j in 1:nsec
        o=0; r=1.0; wlast=1.0
        for k in 1:ne
            # a junction pole comes from the next edge, as the concatenation
            # keeps the first curve's poles but its last
            c=cols[k][j]
            k>1 && (r=wlast/c.weights[1])
            scale[j,k]=r
            for i in 1:(k==ne ? length(c.controls) : length(c.controls)-1)
                o+=1
                W[j,o]=r*c.weights[i]; P[o]=c.controls[i]
            end
            wlast=r*c.weights[end]
        end
        w1=W[j,1]
        if any(w->w!=w1,@view W[j,:])
            sigma=0.0
            for i in 1:np
                sigma+=W[j,i]
            end
            sigma/=np
            for i in 1:np
                W[j,i]/=sigma
            end
            for k in 1:ne
                scale[j,k]/=sigma
            end
        end
        for i in 1:np, d in 1:3
            X[j,3(i-1)+d]=P[i][d]*W[j,i]
        end
    end
    return X,W,scale
end

# `Geom_BSplineCurve::IncreaseDegree`: the same curve at degree q with every
# interior knot q−p times more multiple. Bézier nets elevate in closed form;
# otherwise the target net interpolates the curve at the Greville abscissae
# of the target knots (a square collocation, exact for a curve of that
# space). A polynomial curve keeps its weights exactly (collocating the
# constant weight would leave it 1±ulp, a rational section to OpenCASCADE).
function _loft_nc_raise(c::NURBS.NURBSCurve,q)
    p=c.degree
    p==q && return c
    p<q || throw(ArgumentError("addThruSections: cannot lower a degree"))
    length(c.knots)==2*(p+1) && return _loft_nc_elevate_to(c,q)
    U=c.knots
    knots=Float64[]
    append!(knots,fill(U[1],q+1))
    i=p+2
    while i<=length(U)-p-1
        u=U[i]; m=0
        while i<=length(U)-p-1 && U[i]==u
            m+=1; i+=1
        end
        append!(knots,fill(u,m+q-p))
    end
    append!(knots,fill(U[end],q+1))
    n=length(knots)-q-1
    A=Matrix{Float64}(undef,n,n); R=Matrix{Float64}(undef,n,4)
    for r in 1:n
        g=0.0
        for k in r+1:r+q
            g+=knots[k]
        end
        g/=q
        s=clamp(searchsortedlast(knots,g),q+1,n)
        A[r,:]=_loft_basis_row(knots,q,s,g,n)
        h=_fill_nc_eval(c,g)
        R[r,1]=h[1]; R[r,2]=h[2]; R[r,3]=h[3]; R[r,4]=h[4]
    end
    H=A\R
    all(isfinite,H) || throw(ArgumentError(
        "addThruSections: degree elevation is singular"))
    w1=c.weights[1]
    if all(==(w1),c.weights)
        controls=NTuple{3,Float64}[(H[r,1]/w1,H[r,2]/w1,H[r,3]/w1) for r in 1:n]
        return NURBS.NURBSCurve(q,knots,controls,fill(w1,n))
    end
    controls,weights=_loft_dehom(
        NTuple{4,Float64}[(H[r,1],H[r,2],H[r,3],H[r,4]) for r in 1:n],
        "addThruSections")
    return NURBS.NURBSCurve(q,knots,controls,weights)
end

# `Approx_BSplComputeLine::Parameters`: ChordLength sums the squared
# distances of every 3-D point and then every 2-D point of consecutive
# sections; Centripetal takes the square root of each chord; IsoParametric
# is uniform.
function _loft_occ_params(X,W,parametrization,caller)
    n=size(X,1)
    parametrization=="IsoParametric" &&
        return Float64[(i-1)/(n-1) for i in 1:n]
    centripetal=parametrization=="Centripetal"
    v=zeros(Float64,n)
    for j in 2:n
        d=0.0
        for c in 1:3:size(X,2)
            dx=X[j,c]-X[j-1,c]; dy=X[j,c+1]-X[j-1,c+1]; dz=X[j,c+2]-X[j-1,c+2]
            d+=dx*dx+dy*dy+dz*dz
        end
        for i in 1:size(W,2)
            dw=W[j,i]-W[j-1,i]
            d+=dw*dw
        end
        d=sqrt(d)
        v[j]=v[j-1]+(centripetal ? sqrt(d) : d)
    end
    total=v[n]
    total>0.0 || throw(ArgumentError("$caller: through sections coincide"))
    for j in 2:n
        v[j]/=total
    end
    return v
end

# Basis matrix of the clamped spline (flat knots, degree q, N poles) at the
# section parameters.
function _loft_occ_basis(knots,q,vbar,N)
    A=Matrix{Float64}(undef,length(vbar),N)
    for (j,v) in enumerate(vbar)
        s=clamp(searchsortedlast(knots,v),q+1,N)
        A[j,:]=_loft_basis_row(knots,q,s,v,N)
    end
    return A
end

# `AppParCurves_LeastSquare` with both ends `PassPoint`: the first and last
# poles are the end sections, the others fit the interior sections in least
# squares. Returns the N×n map from section data to poles, `nothing` when the
# system is singular.
function _loft_occ_lsq(A)
    n,N=size(A)
    M=zeros(Float64,N,n)
    M[1,1]=1.0; M[N,n]=1.0
    N==2 && return M
    S=zeros(Float64,n-2,n)
    for i in 2:n-1
        S[i-1,i]=1.0; S[i-1,1]-=A[i,1]; S[i-1,n]-=A[i,N]
    end
    B=A[2:n-1,2:N-1]
    Xi=try
        B\S
    catch err
        err isa LinearAlgebra.SingularException || rethrow()
        return nothing
    end
    all(isfinite,Xi) || return nothing
    M[2:N-1,:]=Xi
    return M
end

# The Bézier `Approx_BSplComputeLine::Interpol` fits for its end tangents: as
# many poles as points, the first and last pole pinned to the first and last
# point although their parameters need not be 0 and 1, the interior points
# interpolated at their raw parameters.
function _loft_occ_bezier_fit(ts)
    m=length(ts); deg=m-1
    coefficients=[binomial(deg,k) for k in 0:deg]
    b=Vector{Float64}(undef,m)
    A=Matrix{Float64}(undef,m,m)
    for (r,t) in enumerate(ts)
        A[r,:]=_loft_bernstein!(b,coefficients,deg,t)
    end
    return _loft_occ_lsq(A)
end

# `Approx_BSplComputeLine::Interpol` (five points or more): the C2 cubic with
# knots at every section parameter through every section, its end derivatives
# those of Bézier fits through the first and last min(n, 9) sections.
function _loft_occ_interpol(vbar,caller)
    n=length(vbar)
    n>=5 || throw(ArgumentError(
        "$caller: through-sections interpolation needs five sections"))
    N=n+2
    knots=Float64[0.0,0.0,0.0,0.0]
    append!(knots,@view vbar[2:n-1])
    append!(knots,(1.0,1.0,1.0,1.0))
    nnp=min(n,9)
    T1=_loft_occ_bezier_fit(vbar[1:nnp])
    V1=zeros(Float64,n); V2=zeros(Float64,n)
    T1===nothing && throw(ArgumentError(
        "$caller: through-sections interpolation is singular"))
    for c in 1:nnp
        V1[c]=(nnp-1)*(T1[2,c]-T1[1,c])
    end
    if nnp==n
        for c in 1:n
            V2[c]=(nnp-1)*(T1[nnp,c]-T1[nnp-1,c])
        end
    else
        first=n-nnp+1
        T2=_loft_occ_bezier_fit(vbar[first:n])
        T2===nothing && throw(ArgumentError(
            "$caller: through-sections interpolation is singular"))
        for c in 1:nnp
            V2[first+c-1]=(nnp-1)*(T2[nnp,c]-T2[nnp-1,c])
        end
    end
    lambda1=1.0/3; lambda1=lambda1*(knots[5]-knots[1])/(knots[end]-knots[1])
    lambda2=1.0/3; lambda2=lambda2*(knots[end]-knots[end-4])/(knots[end]-knots[1])
    M=zeros(Float64,N,n)
    M[1,1]=1.0; M[N,n]=1.0
    for c in 1:n
        M[2,c]=lambda1*V1[c]; M[N-1,c]=-lambda2*V2[c]
    end
    M[2,1]+=1.0; M[N-1,n]+=1.0
    A=_loft_occ_basis(knots,3,vbar,N)
    S=zeros(Float64,n-2,n)
    for i in 2:n-1
        S[i-1,i]=1.0
        for (r,coef) in ((1,A[i,1]),(2,A[i,2]),(N-1,A[i,N-1]),(N,A[i,N]))
            for c in 1:n
                S[i-1,c]-=coef*M[r,c]
            end
        end
    end
    Xi=try
        A[2:n-1,3:N-2]\S
    catch err
        err isa LinearAlgebra.SingularException || rethrow()
        throw(ArgumentError(
            "$caller: through-sections interpolation is singular"))
    end
    all(isfinite,Xi) || throw(ArgumentError(
        "$caller: through-sections interpolation is singular"))
    M[3:N-2,:]=Xi
    return 3,knots,M
end

# `Approx_BSplComputeLine::Perform` with cutting: knots at fractional-index
# section parameters, two at first and one more per pass; per pass the
# degrees from 2 up, interior multiplicity max(1, degree − continuity); the
# first least-squares fit within 1e-6 of every 3-D and 2-D point wins, and a
# candidate with more poles than sections hands over to `Interpol`. Returns
# (degree, flat knots, the map from section data to poles).
function _loft_occ_vfit(X,W,vbar,degmax,cont,caller)
    n=length(vbar)
    K=2
    while true
        dk=Vector{Float64}(undef,K)
        dk[1]=0.0; dk[K]=1.0
        for i in 2:K-1
            l=(n-1)*Float64(i-1)/Float64(K-1)
            ll=trunc(Int,l); a=l-ll
            dk[i]=(1.0-a)*vbar[ll+1]+a*vbar[ll+2]
        end
        for deg in 2:degmax
            mult=max(1,deg-cont)
            N=deg+1+(K-2)*mult
            N>n && return _loft_occ_interpol(vbar,caller)
            knots=fill(0.0,deg+1)
            for i in 2:K-1
                append!(knots,fill(dk[i],mult))
            end
            append!(knots,fill(1.0,deg+1))
            A=_loft_occ_basis(knots,deg,vbar,N)
            M=_loft_occ_lsq(A)
            M===nothing && continue
            _loft_occ_fit_error(A*M,X,W)<=1e-6 && return deg,knots,M
        end
        K+=1
    end
end

# Largest 3-D and 2-D (weight) error of the fit `F = A·M` at the interior
# sections (`AppParCurves_LeastSquare::Error`).
function _loft_occ_fit_error(F,X,W)
    n=size(X,1)
    e3=0.0; e2=0.0
    for i in 2:n-1
        for c in 1:3:size(X,2)
            fx=fy=fz=0.0
            for j in 1:n
                f=F[i,j]
                fx+=f*X[j,c]; fy+=f*X[j,c+1]; fz+=f*X[j,c+2]
            end
            dx=fx-X[i,c]; dy=fy-X[i,c+1]; dz=fz-X[i,c+2]
            e3=max(e3,dx*dx+dy*dy+dz*dz)
        end
        for c in 1:size(W,2)
            fw=0.0
            for j in 1:n
                fw+=F[i,j]*W[j,c]
            end
            e2=max(e2,(fw-W[i,c])^2)
        end
    end
    return max(sqrt(e3),sqrt(e2))
end

# Section parameters of a ruled loft's faces: normalized cumulative chord
# lengths between section barycenters (IsoParametric: uniform; Centripetal:
# square-rooted chords).
function _loft_vparams(centers,parametrization,caller)
    n=length(centers)
    if parametrization=="" || parametrization=="ChordLength"
        power=1.0
    elseif parametrization=="Centripetal"
        power=0.5
    elseif parametrization=="IsoParametric"
        return Float64[(i-1)/(n-1) for i in 1:n]
    else
        throw(ArgumentError(
            "$caller: unknown parametrization '$parametrization'"))
    end
    v=Float64[0.0]
    for j in 2:n
        d2=0.0
        for k in 1:3
            d2+=(centers[j][k]-centers[j-1][k])^2
        end
        push!(v,last(v)+sqrt(d2)^power)
    end
    total=last(v)
    total>0.0 || throw(ArgumentError(
        "$caller: through sections have coincident centers"))
    return v./total
end

# Bernstein basis of degree n at s. Reuse the binomial coefficients and
# scratch vector throughout the projection and error check.
function _loft_bernstein!(b, coefficients, n, s)
    for k in 0:n
        b[k+1] = coefficients[k+1] * s^k * (1-s)^(n-k)
    end
    return b
end

# The unit circle (cos 2πs, sin 2πs), s ∈ [0,1], as the degree-n Bézier
# curve OpenCASCADE's skinning uses (measured on Gmsh 4.15.2's lofts: poles
# equal to 1e-12): value and first derivative interpolated at both ends, the
# remaining poles the L²([0,1]) projection. Returns the poles and the curve's
# largest distance from the circle.
function _loft_unit_circle_bezier(n)
    # 32 panels of the 8-point Gauss rule: exact well past the integrands'
    # degree
    ts=Float64[]; ws=Float64[]
    for p in 0:31, i in 1:4, sg in (-1.0,1.0)
        h=1/64
        push!(ts,(2p+1)*h+sg*h*_OCC_GL_T[i]); push!(ws,_OCC_GL_W[i]*h)
    end
    τ=_OCC_TWO_PI
    coefficients = [binomial(n, k) for k in 0:n]
    b = Vector{Float64}(undef, n+1)
    Q=zeros(n+1,2)
    Q[1,1]=1.0; Q[1,2]=0.0; Q[2,1]=1.0; Q[2,2]=τ/n
    Q[n+1,1]=1.0; Q[n+1,2]=0.0; Q[n,1]=1.0; Q[n,2]=-τ/n
    nf=n-3
    if nf>0
        A=zeros(length(ts),nf); R=zeros(length(ts),2)
        for (r,s) in enumerate(ts)
            _loft_bernstein!(b, coefficients, n, s)
            w = sqrt(ws[r])
            for c in 1:nf
                A[r,c]=w*b[c+2]
            end
            for c in 1:2
                f=c==1 ? cos(τ*s) : sin(τ*s)
                fx=b[1]*Q[1,c]+b[2]*Q[2,c]+b[n]*Q[n,c]+b[n+1]*Q[n+1,c]
                R[r,c]=w*(f-fx)
            end
        end
        X=A\R
        for c in 1:2, i in 1:nf
            Q[i+2,c]=X[i,c]
        end
    end
    err=0.0
    for i in 0:_LOFT_CIRCLE_INTERVALS
        s = i / _LOFT_CIRCLE_INTERVALS
        _loft_bernstein!(b, coefficients, n, s)
        x=0.0; y=0.0
        for k in 1:n+1
            x+=b[k]*Q[k,1]; y+=b[k]*Q[k,2]
        end
        err=max(err,hypot(x-cos(τ*s),y-sin(τ*s)))
    end
    return Q,err
end

# The projection and its error depend only on degree. Fit each degree at
# most once, leaving the shared poles read-only even for concurrent lofts.
const _LOFT_CIRCLE_INTERVALS = 2000
const _LOFT_UNIT_CIRCLES = ntuple(11) do i
    Base.OncePerProcess{Tuple{Matrix{Float64},Float64}}(
        () -> _loft_unit_circle_bezier(i + 3))
end

# A full circle edge as OpenCASCADE skins it: the lowest-degree polynomial
# approximation (`_loft_unit_circle_bezier`, degree ≤ 14) within 9e-8 of the
# circle, scaled onto the edge, in the edge's direction on [0,1]. The
# tolerance fits every radius measured (1e-3 … 10: degrees 10 … 14);
# `nothing` past degree 14 (OpenCASCADE splits the span there).
function _loft_circle_poly(g)
    C=g.center; r=g.r
    P0=_occ_circle_point(g,g.t0)
    X=_occ3_scale(_occ3_sub(P0,C),1.0/r)
    Y=_occ_dir(_occ_circle_derivative(g,g.t0))
    for n in 4:14
        # A difference of order k = n+1 annihilates a degree-n polynomial.
        # For exp(2πis) the same difference has modulus (2sin(πh))^k,
        # while differences of errors bounded by ε are at most 2^k ε.
        # Use a step on the actual sample grid to skip impossible degrees.
        k = n + 1
        h = div(_LOFT_CIRCLE_INTERVALS, k) / _LOFT_CIRCLE_INTERVALS
        r * sinpi(h)^k > 9e-8 && continue
        Q, err = _LOFT_UNIT_CIRCLES[n-3]()
        err*r<=9e-8 || continue
        poles=NTuple{3,Float64}[]
        for k in 1:n+1
            push!(poles,_occ3_add(C,_occ3_add(_occ3_scale(X,r*Q[k,1]),
                _occ3_scale(Y,r*Q[k,2]))))
        end
        knots=vcat(zeros(n+1),ones(n+1))
        return NURBS.NURBSCurve(n,knots,poles,ones(n+1))
    end
    return nothing
end

# All degree-q basis values at v ∈ [knots[s], knots[s+1]) — The NURBS Book
# A2.2 BasisFuns — scattered into an n-length row (active indices s−q..s).
function _loft_basis_row(knots,q,s,v,n)
    left=Vector{Float64}(undef,q+1)
    right=Vector{Float64}(undef,q+1)
    N=zeros(Float64,q+1); N[1]=1.0
    @inbounds for j in 1:q
        left[j]=v-knots[s-j+1]
        right[j]=knots[s+j]-v
        saved=0.0
        for r in 0:j-1
            den=right[r+1]+left[j-r]
            tmp=den>0.0 ? N[r+1]/den : 0.0
            N[r+1]=saved+right[r+1]*tmp
            saved=left[j-r]*tmp
        end
        N[j+1]=saved
    end
    row=zeros(Float64,n)
    for r in 0:q
        idx=s-q+r
        1<=idx<=n && (row[idx]=N[r+1])
    end
    return row
end

# ── edge/face record builders ───────────────────────────────────────────────

# `tan2d` pcurve: u(t) = u0 + us·inner(t) where `inner` is the edge's conic
# tangent half-angle reparam; v is constant `vv`.
_loft_tan2d(inner,u0,us,vv)=(tan2d=(inner,u0,us,vv),)
_loft_lin2d(o,d)=(lin2d=(o,d),)

function _loft_umap_pcurve(umap,vv)
    if umap[1]===:lin
        return _loft_lin2d((umap[2],vv),(umap[3],0.0))
    end
    return _loft_tan2d(umap[2],umap[3],umap[4],vv)
end

# Seam pcurve: edge-t → (u_side, v_lo + t·Δv/L) — `t` is the seam edge's own
# parameter over [t0,t1]; the face's v runs [v_lo, v_lo+Δv].
function _loft_seam_pcurve(u_side,t0,t1,v_lo,Δv)
    scale=Δv/(t1-t0)
    return _loft_lin2d((u_side,v_lo-t0*scale),(0.0,scale))
end

# A ruled face's iso at `u_side` is its straight seam run at a rational pace
# when the ruling's end weights a (at v_lo) and b (at v_hi) differ: at seam
# fraction s the face's v-fraction is s·a/((1−s)·b + s·a), the rational
# degree-1 Bézier from (u_side, v_lo) to (u_side, v_hi) with weights (b, a).
# A linear pcurve put the midpoint of a seam between weights 2 and 1 a sixth
# of its length off the surface.
function _loft_ruled_seam_pcurve(u_side,t0,t1,v_lo,v_hi,a,b)
    a==b && return _loft_seam_pcurve(u_side,t0,t1,v_lo,v_hi-v_lo)
    nc=NURBS.NURBSCurve(1,Float64[t0,t0,t1,t1],
        NTuple{3,Float64}[(u_side,v_lo,0.0),(u_side,v_hi,0.0)],Float64[b,a])
    return (brep_nurbs2d=_ModelOCCNURBSCurve(:bspline,nc),)
end

# ── driver ──────────────────────────────────────────────────────────────────
#
# `_model_occ_thru_sections!(m, tag, wire_tags; make_solid, make_ruled,
#   max_degree, continuity, parametrization, smoothing)` → outDimTags.
# Publication is staged: every shape rides one pending vector and binds only
# after all geometry has been constructed, so a failure leaves the kernel
# untouched.

function _model_occ_thru_sections!(m::GeoModel,tag,wire_tags;
                                   make_solid=true,make_ruled=false,
                                   max_degree=-1,continuity="",
                                   parametrization="",smoothing=false)
    caller="OCC.addThruSections"
    kernel=m.occ_kernel
    requested=_model_occ_requested_tag(tag,caller)
    dim=make_solid ? 3 : 2
    nsec=length(wire_tags)
    nsec>=2 || throw(ArgumentError(
        "$caller: ThruSections require at least 2 wires"))
    make_solid isa Bool && make_ruled isa Bool ||
        throw(ArgumentError("$caller: makeSolid/makeRuled must be Bool"))
    smoothing isa Bool || throw(ArgumentError(
        "$caller: smoothing must be Bool"))
    smoothing && throw(ArgumentError(
        "$caller: smoothing loft is not implemented"))
    max_degree isa Integer && !(max_degree isa Bool) || throw(ArgumentError(
        "$caller: maxDegree must be an integer"))
    continuity in ("","C0","C1","C2","C3","CN","G1","G2") ||
        throw(ArgumentError("$caller: unknown continuity '$continuity'"))
    parametrization in ("","ChordLength","Centripetal","IsoParametric") ||
        throw(ArgumentError(
            "$caller: unknown parametrization '$parametrization'"))
    # `OCC_Internals::addThruSections` refuses a bound tag ≥ 0; `_multiBind`
    # then allocates for any tag ≤ 0, so tag 0 means "next free".
    if requested>=0 && haskey(kernel.bindings,(dim,requested))
        throw(ArgumentError("$caller: OCC $(dim==3 ? "Volume" : "Surface")" *
            "[$requested] already exists"))
    end
    requested==0 && (requested=-1)
    allocated=dim==3 ?
        _model_occ_next_tag(kernel,3,requested,caller) :
        -1   # surface mode: every face gets its own tag; `tag` binds the first
    dim==3 && haskey(kernel.bindings,(3,allocated)) && throw(ArgumentError(
        "$caller: OCC Volume[$allocated] already exists"))

    # ── Stage 1: resolve wires, read member uses (no mutation) ──
    uses_per_wire=Vector{Vector{Tuple{UInt64,Bool}}}(undef,nsec)
    for j in 1:nsec
        wt=wire_tags[j]
        wt isa Integer || throw(ArgumentError(
            "$caller: wire tags must be integers"))
        id=get(kernel.bindings,(-1,Int(wt)),nothing)
        id===nothing && throw(ArgumentError(
            "$caller: Unknown OpenCASCADE wire or curve loop with tag $wt"))
        uses=kernel.shapes[id].geometry.uses
        isempty(uses) && throw(ArgumentError(
            "$caller: wire tag $wt has no edges"))
        uses_per_wire[j]=uses
    end
    ne=length(uses_per_wire[1])
    for j in 2:nsec
        length(uses_per_wire[j])==ne || throw(ArgumentError(
            "$caller: inconsistent number of edges in through sections"))
    end

    # Traversal-start vertex of each member edge; the traversal-end vertex of
    # the last edge detects closedness by shared shape identity (an OCC wire
    # is closed exactly when its end vertex IS the start vertex).
    vstart=[Vector{UInt64}(undef,ne) for _ in 1:nsec]
    vend=Vector{UInt64}(undef,nsec)
    closed=Vector{Bool}(undef,nsec)
    for j in 1:nsec
        for k in 1:ne
            eid,rev=uses_per_wire[j][k]
            a,b=kernel.shapes[eid].children
            vstart[j][k]=rev ? b : a
        end
        eid,rev=uses_per_wire[j][ne]
        a,b=kernel.shapes[eid].children
        vend[j]=rev ? a : b
        closed[j]=vend[j]==vstart[j][1]
    end
    if make_solid
        all(closed) || throw(ArgumentError(
            "$caller: Making solid requires closed wires"))
    end
    all(closed) || all(.!closed) || throw(ArgumentError(
        "$caller: cannot loft mixed open and closed sections"))
    ncols=closed[1] ? ne : ne+1
    vcol(j,c)= c<=ne ? vstart[j][c] : vend[j]

    # ── Stage 2: canonical directed nets + pcurve descriptors ──
    nets=[Vector{NURBS.NURBSCurve}(undef,ne) for _ in 1:nsec]
    umaps=[Vector{Any}(undef,ne) for _ in 1:nsec]
    centers=Vector{NTuple{3,Float64}}(undef,nsec)
    for j in 1:nsec
        cx=cy=cz=0.0; cnt=0
        for k in 1:ne
            eid,rev=uses_per_wire[j][k]
            g=kernel.shapes[eid].geometry.geometry
            nc,um=_loft_edge_nc(g,rev,caller)
            nets[j][k]=nc; umaps[j][k]=um
            for vid in kernel.shapes[eid].children
                p=kernel.shapes[vid].geometry.point
                cx+=p[1]; cy+=p[2]; cz+=p[3]; cnt+=1
            end
        end
        cnt>0 || throw(ArgumentError("$caller: wire has no vertices"))
        centers[j]=(cx/cnt,cy/cnt,cz/cnt)
    end

    # A smooth loft through full circles: OpenCASCADE replaces each circle by
    # a non-rational polynomial approximation before skinning and measures
    # the section parameters on those poles (`_loft_circle_poly`).
    polys=NURBS.NURBSCurve[]
    if !make_ruled && nsec>=3 && ne==1
        for j in 1:nsec
            eid,rev=uses_per_wire[j][1]
            g=kernel.shapes[eid].geometry.geometry
            get(g,:occ,nothing)===:circle &&
                abs(g.t1-g.t0-_OCC_TWO_PI)<=1e-12 || break
            pc=_loft_circle_poly(g)
            pc===nothing && break
            push!(polys,pc)
        end
        length(polys)==nsec || empty!(polys)
        for j in eachindex(polys)
            rev=uses_per_wire[j][1][2]
            nets[j][1]=rev ? _loft_nc_reverse(polys[j]) : polys[j]
            # the section edge keeps its circle's angle parameter t:
            # ũ = (t − t0)/2π along the edge
            g=kernel.shapes[uses_per_wire[j][1][1]].geometry.geometry
            umaps[j][1]=rev ? (:lin,g.t1/_OCC_TWO_PI,-1/_OCC_TWO_PI) :
                (:lin,-g.t0/_OCC_TWO_PI,1/_OCC_TWO_PI)
        end
    end

    # ── Stage 3: column unification + patches ──
    # Two sections always loft ruled (`BRepOffsetAPI_ThruSections::Build`);
    # maxDegree only bounds the smooth approximation, never below 2.
    ruled=make_ruled || nsec==2
    # `_multiBind` binds one requested tag to the first face and refuses the
    # second ("Cannot bind multiple surfaces to single tag"), so a surface
    # loft with several faces takes no positive tag.
    !make_solid && requested>0 && (ruled ? (nsec-1)*ne : ne)>1 &&
        throw(ArgumentError(
            "$caller: Cannot bind multiple surfaces to single tag $requested"))
    if ruled
        vbar=_loft_vparams(centers,parametrization,caller)
    else
        X,W,hscale=_loft_occ_sections(nets)
        vbar=_loft_occ_params(X,W,parametrization,caller)
        # `AppBlend_AppSurf::SetContinuity`: C1 → 1, C2 (the default) → 2,
        # and every other value (C0 included) → 3.
        cont=continuity in ("","C2") ? 2 : continuity=="C1" ? 1 : 3
        degmax=max(max_degree>0 ? Int(max_degree) : 8,2)
        qv,vknots,vmap=_loft_occ_vfit(X,W,vbar,degmax,cont,caller)
    end
    # col_patches[k]: ruled → Vector of per-gap patches; smooth → single patch
    col_patches=Vector{Any}(undef,ne)
    for k in 1:ne
        unified=_loft_nc_unify([nets[j][k] for j in 1:nsec])
        pu=unified[1].degree
        knotsU=unified[1].knots
        nu=length(unified[1].controls)
        if ruled
            patches=Vector{NURBS.NURBSSurface}(undef,nsec-1)
            for j in 1:nsec-1
                A=_loft_hcurve(unified[j]); B=_loft_hcurve(unified[j+1])
                ctrl=Matrix{NTuple{3,Float64}}(undef,nu,2)
                wts=Matrix{Float64}(undef,nu,2)
                for i in 1:nu
                    wa=A[i][4]; wb=B[i][4]
                    ctrl[i,1]=(A[i][1]/wa,A[i][2]/wa,A[i][3]/wa)
                    ctrl[i,2]=(B[i][1]/wb,B[i][2]/wb,B[i][3]/wb)
                    wts[i,1]=wa; wts[i,2]=wb
                end
                patches[j]=NURBS.NURBSSurface(pu,1,knotsU,
                    Float64[vbar[j],vbar[j],vbar[j+1],vbar[j+1]],ctrl,wts)
            end
            col_patches[k]=patches
        else
            # the column's homogeneous nets, scaled like the concatenated
            # section's, through the section-data → v-pole map. Equal weights
            # throughout fit the poles themselves: the weights' fit would
            # come back 1±ulp, a rational patch to every later evaluator.
            polynomial=all(==(first(W)),W)
            columns=[_loft_hcurve(unified[j]) for j in 1:nsec]
            nv=size(vmap,1)
            ctrl=Matrix{NTuple{3,Float64}}(undef,nu,nv)
            wts=Matrix{Float64}(undef,nu,nv)
            for i in 1:nu, r in 1:nv
                if polynomial
                    x=y=z=0.0
                    for j in 1:nsec
                        f=vmap[r,j]; c=unified[j].controls[i]
                        x+=f*c[1]; y+=f*c[2]; z+=f*c[3]
                    end
                    ctrl[i,r]=(x,y,z); wts[i,r]=1.0
                    continue
                end
                x=y=z=w=0.0
                for j in 1:nsec
                    f=vmap[r,j]*hscale[j,k]; h=columns[j][i]
                    x+=f*h[1]; y+=f*h[2]; z+=f*h[3]; w+=f*h[4]
                end
                (isfinite(w) && w>0.0) || throw(ArgumentError(
                    "$caller: loft produced a non-positive control weight"))
                ctrl[i,r]=(x/w,y/w,z/w); wts[i,r]=w
            end
            col_patches[k]=NURBS.NURBSSurface(pu,qv,knotsU,vknots,ctrl,wts)
        end
    end

    # ── Stage 4: allocation (ids + tags through the sweep cursor) ──
    sw=_model_occ_sweep_setup((0.0,0.0,0.0),caller,kernel)
    # Seam edges: ruled → one per (gap, column); smooth → one per column.
    nseams=ruled ? (nsec-1)*ncols : ncols
    nfaces=ruled ? (nsec-1)*ne : ne
    # A smooth loft through three sections or more bounds its faces with new
    # edges at the first and last sections (B-splines in Gmsh 4.15.2, the
    # section edges themselves stay free); `_multiBind` meets each face's
    # edges as first section, seam at its end, last section, seam at its
    # start.
    fresh=!ruled && nsec>=3
    sec_ids=Dict{Tuple{Int,Int},UInt64}(); sec_tags=Dict{Tuple{Int,Int},Int}()
    seam_ids=zeros(UInt64,nseams); seam_tags=zeros(Int,nseams)
    if fresh
        for k in 1:ne
            for (j,c) in ((1,k==ne ? (closed[1] ? 1 : ne+1) : k+1),(nsec,k))
                sec_ids[(j,k)]=_model_occ_sweep_id!(sw,kernel)
                sec_tags[(j,k)]=_model_occ_sweep_tag!(sw,kernel,1)
                if seam_ids[c]==0
                    seam_ids[c]=_model_occ_sweep_id!(sw,kernel)
                    seam_tags[c]=_model_occ_sweep_tag!(sw,kernel,1)
                end
            end
        end
    else
        for i in 1:nseams
            seam_ids[i]=_model_occ_sweep_id!(sw,kernel)
        end
        for i in 1:nseams
            seam_tags[i]=_model_occ_sweep_tag!(sw,kernel,1)
        end
    end
    wire_ids=UInt64[_model_occ_sweep_id!(sw,kernel) for _ in 1:nfaces+2]
    wire_tags=Int[_model_occ_sweep_tag!(sw,kernel,-1) for _ in 1:nfaces+2]
    face_ids=UInt64[_model_occ_sweep_id!(sw,kernel) for _ in 1:nfaces+2]
    face_tags=Vector{Int}(undef,nfaces+2)
    # `tag` binds the solid (makeSolid) or the first lateral face. Bump the
    # dim-2 cursor past a requested face tag so later draws cannot collide.
    first_face_slot=1
    if !make_solid && requested>=0
        face_tags[1]=requested
        sw.cursor[5]=max(sw.cursor[5],requested)
        first_face_slot=2
    end
    for i in first_face_slot:nfaces+2
        face_tags[i]=_model_occ_sweep_tag!(sw,kernel,2)
    end
    if make_solid
        shell_id=_model_occ_sweep_id!(sw,kernel)
        shell_tag=_model_occ_sweep_tag!(sw,kernel,-2)
        solid_id=_model_occ_sweep_id!(sw,kernel)
        solid_tag=allocated
    end

    # ── Stage 5: records ──
    # seam_at(j,c): seam edge (id,tag) at gap j (ruled) or column c (smooth).
    seam_at(j,c)=ruled ? ((j-1)*ncols+c) : c
    # v-span helpers
    v_lo_of(j)=ruled ? vbar[j] : 0.0
    v_hi_of(j)=ruled ? vbar[j+1] : 1.0

    # Seam edge records.
    if ruled
        for j in 1:nsec-1, c in 1:ncols
            va=vcol(j,c); vb=vcol(j+1,c)
            pa=kernel.shapes[va].geometry.point
            pb=kernel.shapes[vb].geometry.point
            rec=_loft_line_record(pa,pb,caller)
            idx=seam_at(j,c)
            _model_occ_sweep_bind!(sw,1,seam_tags[idx],seam_ids[idx],
                _ModelOCCShape(1,(kind=:line,geometry=rec),UInt64[va,vb]))
        end
    else
        for c in 1:ncols
            va=vcol(1,c); vb=vcol(nsec,c)
            # The v-boundary interpolant of the adjacent column's patch:
            # vertex column c is ũ=0 of edge-column c (c<=ne) or ũ=1 of
            # edge-column ne (open wire's last column).
            if c<=ne
                patch=col_patches[c]; iu=1
            else
                patch=col_patches[ne]; iu=size(patch.controls,1)
            end
            nv=size(patch.controls,2)
            poles=[patch.controls[iu,j] for j in 1:nv]
            wts=[patch.weights[iu,j] for j in 1:nv]
            nc=NURBS.NURBSCurve(patch.degree_v,patch.knots_v,poles,wts)
            cv=_ModelOCCNURBSCurve(:bspline,nc)
            lo,hi=_model_occ_curve_bounds(cv)
            rec=(occ=:copied_curve,curve=cv,t0=lo,t1=hi)
            idx=seam_at(1,c)
            _model_occ_sweep_bind!(sw,1,seam_tags[idx],seam_ids[idx],
                _ModelOCCShape(1,(kind=:tensor_bspline,geometry=rec),
                               UInt64[va,vb]))
        end
    end
    # The new end-section edges: the section's curve and vertices (exact —
    # OpenCASCADE's are approximations within 1e-7 of it), typed BSpline.
    if fresh
        for j in (1,nsec)
            for k in 1:ne
                eid,_=uses_per_wire[j][k]
                sh=kernel.shapes[eid]
                if !isempty(polys)
                    # the polynomial section, in the section edge's direction
                    cg=sh.geometry.geometry
                    pj=polys[j]
                    kn=Float64[]
                    for x in pj.knots
                        push!(kn,cg.t0+x*(cg.t1-cg.t0))
                    end
                    cv=_ModelOCCNURBSCurve(:bspline,
                        NURBS.NURBSCurve(pj.degree,kn,pj.controls,pj.weights))
                    rec=(occ=:copied_curve,curve=cv,t0=cg.t0,t1=cg.t1,
                         approx_of=cg)
                    _model_occ_sweep_bind!(sw,1,sec_tags[(j,k)],
                        sec_ids[(j,k)],_ModelOCCShape(1,(kind=:tensor_bspline,
                            geometry=rec),copy(sh.children)))
                    continue
                end
                _model_occ_sweep_bind!(sw,1,sec_tags[(j,k)],sec_ids[(j,k)],
                    _ModelOCCShape(1,merge(sh.geometry,(geometry=merge(
                        sh.geometry.geometry,(native_type="BSpline",)),)),
                        copy(sh.children)))
            end
            uses_per_wire[j]=Tuple{UInt64,Bool}[(sec_ids[(j,k)],r)
                for (k,(_,r)) in enumerate(uses_per_wire[j])]
        end
    end

    # Lateral faces.
    shape_of=id->_model_occ_sweep_shape_of(sw,kernel,id)
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
    # Orientation. Every lateral runs u along its section edge's traversal
    # t and v from section to section (local loft direction L), so all of
    # them share the natural normal t × L; it points away from the section
    # interior exactly when the section winds counterclockwise about L
    # (Newell normal N with L·N > 0), whatever the section's shape. With
    # that normal the caps face −N at the first section and +N at the last
    # (each cap edge is traversed against its lateral). A per-face test
    # against the section centres' mean flipped the notch faces of a
    # concave section and every face of a loft bent past 180°. A smooth
    # loft can leave an end section backwards (OpenCASCADE's IsoParametric
    # skin of five squares does, z falling just above the first one): when
    # the two ends disagree, the sign of the shell's natural signed volume
    # decides, as OpenCASCADE classifies the finished solid.
    lat_flip=false; N_first=N_last=nothing; L_first=L_last=(0.0,0.0,0.0)
    if make_solid
        function loft_dir(j,v)
            patch=ruled ? col_patches[1][j] : col_patches[1]
            _,_,dv=_occ_surface_d1(
                (patch=_ModelNURBSSurface(:bspline,patch),),0.5,v)
            return dv
        end
        L_first=loft_dir(1,v_lo_of(1))
        L_last=loft_dir(ruled ? nsec-1 : 1,v_hi_of(ruled ? nsec-1 : 1))
        ends=Any[]
        for (j,L) in ((1,L_first),(nsec,L_last))
            samples=_model_occ_wire_samples(shape_of,uses_per_wire[j],caller)
            N=_model_occ_wire_axis(samples)
            j==1 ? (N_first=N) : (N_last=N)
            N===nothing && continue
            push!(ends,(samples,_dot3(L,N)/max(_occ_modulus(L),floatmin())))
        end
        isempty(ends) && throw(ArgumentError(
            "$caller: cannot orient a loft without a planar end section"))
        windings=[w for (_,w) in ends]
        if length(ends)==2 && !(all(>(1e-9),windings) || all(<(-1e-9),windings))
            # 3·volume = ∮ (r−c)·n dA with the laterals' natural normals and
            # the caps consistent with them (a closed shell's flux does not
            # depend on c, taken on the first section against cancellation);
            # a planar cap's flux is (r₀−c)·(vector area)
            (s1,_),(sn,_)=ends
            c=s1[1]
            vecarea(ps)=begin
                a=(0.0,0.0,0.0)
                for i in eachindex(ps)
                    a=_occ3_add(a,_occ_cross(_occ3_sub(ps[i],c),
                        _occ3_sub(ps[mod1(i+1,length(ps))],c)))
                end
                _occ3_scale(a,0.5)
            end
            flux=0.0
            for k in 1:ne, patch in (ruled ? col_patches[k] : (col_patches[k],))
                flux+=_loft_patch_flux(patch,c)
            end
            flux-=_dot3(_occ3_sub(s1[1],c),vecarea(s1))
            flux+=_dot3(_occ3_sub(sn[1],c),vecarea(sn))
            lat_flip=flux<0
        else
            lat_flip=first(windings)<0
        end
    end
    face_of=Dict{Tuple{Int,Int},Int}()   # (gap_or_0, col) -> face_ids index
    lat_rev=Dict{Int,Bool}()             # face_ids index -> outward flip
    fi=0
    lat_order=Tuple{Int,Int}[]
    for k in 1:ne
        ngaps=ruled ? nsec-1 : 1
        for j in 1:ngaps
            fi+=1
            patch=ruled ? col_patches[k][j] : col_patches[k]
            ulo,ulo2=v_lo_of(j),v_hi_of(j)
            # Wire: bottom edge (ũ inc), right seam up, top edge reversed,
            # left seam down — CCW in (ũ,v).
            eid_lo,rev_lo=uses_per_wire[j][k]
            jhi=ruled ? j+1 : nsec
            eid_hi,rev_hi=uses_per_wire[jhi][k]
            kR= k==ne ? (closed[1] ? 1 : ne+1) : k+1
            seamR=ruled ? seam_at(j,kR) : seam_at(1,kR)
            seamL=ruled ? seam_at(j,k) : seam_at(1,k)
            uses=Tuple{UInt64,Bool}[(eid_lo,rev_lo),
                (seam_ids[seamR],false),(eid_hi,!rev_hi),
                (seam_ids[seamL],true)]
            # Coplanar straight-section laterals classify as planes — OCCT
            # likewise emits Geom_Plane for coplanar ruled sections, and
            # plane faces mesh through the standard (Delaunay-conforming)
            # planar path instead of the curved-patch tessellator. The
            # degree-1×1 gate is exact: a bilinear patch is planar iff its
            # boundary is, and higher-degree patches can bow out of a
            # coplanar boundary's plane.
            plangeo=patch.degree_u==1 && patch.degree_v==1 ?
                _model_occ_wire_plane_geometry(shape_of,tag_of,[uses],caller) : nothing
            if plangeo!==nothing
                planar_rev=false
                if make_solid
                    # Same mechanism as the caps: `reversed` flips the stored
                    # normal; reversing the wire uses would be cancelled by
                    # conic axis normalization.
                    # The plane's axis is its traversal's normal, the
                    # patch's t × L; follow the laterals' common flip
                    # relative to it.
                    _,pdu,pdv=_occ_surface_d1(
                        (patch=_ModelNURBSSurface(:bspline,patch),),
                        0.5,(ulo+ulo2)/2)
                    planar_rev=xor(lat_flip,
                        _dot3(plangeo.axis,_occ_cross(pdu,pdv))<0)
                    planar_rev && (plangeo=(;plangeo...,reversed=true))
                end
                _model_occ_sweep_bind!(sw,-1,wire_tags[fi],wire_ids[fi],
                    _ModelOCCShape(-1,(uses=uses,),UInt64[u[1] for u in uses]))
                _model_occ_sweep_bind!(sw,2,face_tags[fi],face_ids[fi],
                    _ModelOCCShape(2,(kind=:plane,geometry=plangeo),
                                   UInt64[wire_ids[fi]]))
                face_of[(ruled ? j : 0,k)]=fi
                lat_rev[fi]=planar_rev
                push!(lat_order,(ruled ? j : 0,k))
                continue
            end
            # pcurves: bottom edge t→(ũ(t),v_lo), top t→(ũ(t),v_hi),
            # seams t→(u_side, v(t)).
            pc=Dict{Int,NamedTuple}()
            etag_lo=tag_of(eid_lo)
            etag_hi=tag_of(eid_hi)
            pc[etag_lo]=(fwd=_loft_umap_pcurve(umaps[j][k],ulo),rev=nothing)
            pc[etag_hi]=(fwd=_loft_umap_pcurve(umaps[jhi][k],ulo2),rev=nothing)
            for (sidx,u_side,reversed_use) in
                    ((seamL,0.0,true),(seamR,1.0,false))
                rec=sw.shapes[seam_ids[sidx]].geometry.geometry
                iu=u_side==0.0 ? 1 : size(patch.controls,1)
                pcv=ruled ? _loft_ruled_seam_pcurve(u_side,rec.t0,rec.t1,
                        ulo,ulo2,patch.weights[iu,1],patch.weights[iu,2]) :
                    _loft_seam_pcurve(u_side,rec.t0,rec.t1,ulo,ulo2-ulo)
                stag=seam_tags[sidx]
                # Closed sections reuse one seam edge on both uv columns —
                # `fwd`/`rev` are selected by the use sign, like the swept
                # cylinder's two-sided seam encoding.
                ent=get(pc,stag,(fwd=nothing,rev=nothing))
                pc[stag]=reversed_use ? (fwd=ent.fwd,rev=pcv) :
                                        (fwd=pcv,rev=ent.rev)
            end
            # vertex_uv for `_occ_vertex_reparam_on_face` on patch faces.
            vuv=Dict{Int,NTuple{2,Float64}}()
            kR_=kR
            for (vid,uv) in ((vcol(j,k),(0.0,ulo)),
                             (vcol(j,kR_),(1.0,ulo)),
                             (vcol(jhi,k),(0.0,ulo2)),
                             (vcol(jhi,kR_),(1.0,ulo2)))
                vuv[_model_occ_shape_tag(kernel,vid,caller)]=uv
            end
            # Bake the outward normal into the record: volume assembly uses
            # `abs(signed_surface)`, so shell use-signs cannot reorient the
            # PLC — the stored `reversed` flag is what the curved mesher's
            # winding alignment (via `_brep_surface_normal`) honors.
            face_reversed=make_solid && lat_flip
            # Each ruling joins two section points by a straight segment.
            # Its extrema lie on the section edges, even when their rational
            # control points extend beyond the curves. Polynomial section
            # approximations do not share that exact boundary.
            ruled_bounds=ruled && isempty(polys) &&
                shape_of(eid_lo).geometry.geometry.occ in (:line,:circle,:ellipse) &&
                shape_of(eid_hi).geometry.geometry.occ in (:line,:circle,:ellipse)
            geometry=(occ=:tensor_bspline,
                      patch=_ModelNURBSSurface(:bspline,patch),
                      pcurves=_brep_pc_slots(pc),vertex_uv=vuv,reversed=face_reversed,
                      ruled_bounds=ruled_bounds)
            _model_occ_sweep_bind!(sw,-1,wire_tags[fi],wire_ids[fi],
                _ModelOCCShape(-1,(uses=uses,),UInt64[u[1] for u in uses]))
            _model_occ_sweep_bind!(sw,2,face_tags[fi],face_ids[fi],
                _ModelOCCShape(2,(kind=:tensor_bspline,geometry=geometry),
                               UInt64[wire_ids[fi]]))
            face_of[(ruled ? j : 0,k)]=fi
            lat_rev[fi]=face_reversed
            push!(lat_order,(ruled ? j : 0,k))
        end
    end

    # Caps + shell + solid when makeSolid.
    out=Tuple{Int,Int}[]
    if make_solid
        # Cap faces bind the section wires verbatim; each must be planar.
        cap_uses=[uses_per_wire[1],uses_per_wire[nsec]]
        caps=Tuple{Int,UInt64,Bool}[]
        for (which,uses) in enumerate(cap_uses)
            geo=_model_occ_plane_face_geometry(shape_of,tag_of,[uses],caller)
            # −N at the first section and +N at the last face the laterals'
            # natural side; the loft's flip turns both
            N=which==1 ? N_first : N_last
            outward=N===nothing ?
                (which==1 ? _occ3_scale(L_first,-1.0) : L_last) :
                _occ3_scale(N,xor(which==1,lat_flip) ? -1.0 : 1.0)
            # `_model_occ_plane_face_geometry` normalizes `axis` back to the
            # boundary conics' intrinsic normal, so reversing the wire uses
            # cannot bake an outward normal — the `reversed` record flag is
            # the mechanism (`_occ_surface_normal` and the winding alignment
            # honor it), matching `_model_box_plane_geometry`'s convention.
            cap_rev=_dot3(geo.axis,outward)<0
            fi+=1
            _model_occ_sweep_bind!(sw,-1,wire_tags[fi],wire_ids[fi],
                _ModelOCCShape(-1,(uses=uses,),UInt64[u[1] for u in uses]))
            # The planar mesher admits a cap only when its boundary is
            # BITWISE coplanar (`orient3 == 0` on every sample — a rotated
            # transport frame leaves ~ulp residuals the exact predicate
            # rejects even though the cap is genuinely planar).  When the
            # fit plane leaves any residual, publish the same disk as a
            # trimmed degree-1 tensor patch over the identical (X,Y) frame
            # so the curved mesher lifts its pcurve boundary instead — the
            # geometry is truthful, just classified differently.
            cap_samples=_model_occ_wire_samples(shape_of,uses,caller)
            bitwise=all(
                p->_dot3(_arc_sub(p,geo.center),geo.axis)==0.0,cap_samples)
            if bitwise
                cap_rev && (geo=(;geo...,reversed=true))
                _model_occ_sweep_bind!(sw,2,face_tags[fi],face_ids[fi],
                    _ModelOCCShape(2,(kind=:plane,geometry=geo),
                                   UInt64[wire_ids[fi]]))
            else
                ulo,uhi=geo.uvb[1][1],geo.uvb[2][1]
                vlo,vhi=geo.uvb[1][2],geo.uvb[2][2]
                ctrl=Matrix{NTuple{3,Float64}}(undef,2,2)
                wts=ones(Float64,2,2)
                for (i,uu) in enumerate((ulo,uhi)),
                        (j,vv) in enumerate((vlo,vhi))
                    p=geo.center .+ uu.*geo.X .+ vv.*geo.Y
                    ctrl[i,j]=(p[1],p[2],p[3])
                end
                patch=NURBS.NURBSSurface(1,1,Float64[ulo,ulo,uhi,uhi],
                    Float64[vlo,vlo,vhi,vhi],ctrl,wts)
                vuv=Dict{Int,NTuple{2,Float64}}()
                for (eid,_) in uses, vid in shape_of(eid).children
                    o=_arc_sub(shape_of(vid).geometry.point,geo.center)
                    vuv[tag_of(vid)]=(_dot3(o,geo.X),_dot3(o,geo.Y))
                end
                # `plane_rec` keeps the exact fitted-plane record for the
                # measures path — the trimmed-CDT quadrature cannot reach
                # plane-shoelace precision on conic wires, and the
                # reclassification is a meshing admission, not a geometry
                # claim.
                tgeo=(occ=:tensor_bspline,
                      patch=_ModelNURBSSurface(:bspline,patch),
                      pcurves=geo.pcurves,vertex_uv=vuv,reversed=cap_rev,
                      trimmed=true,plane_rec=geo,native_type="Plane")
                _model_occ_sweep_bind!(sw,2,face_tags[fi],face_ids[fi],
                    _ModelOCCShape(2,(kind=:tensor_bspline,geometry=tgeo),
                                   UInt64[wire_ids[fi]]))
            end
            push!(caps,(fi,face_ids[fi],cap_rev))
        end
        # The measure path orients each face's canonical normal by the shell
        # use-sign alone (σ·axis / σ·(du×dv)), so every use carries that
        # face's outward flip — `rev` equals the record's `reversed` flag
        # here, the same pairing `occ.extrude` emits on its source cap.
        shell_uses=Tuple{UInt64,Bool}[]
        for (fi_,fid,cap_rev) in caps
            push!(shell_uses,(fid,cap_rev))
        end
        for (j,k) in lat_order
            fid=face_ids[face_of[(j,k)]]
            push!(shell_uses,(fid,lat_rev[face_of[(j,k)]]))
        end
        _model_occ_sweep_bind!(sw,-2,shell_tag,shell_id,
            _ModelOCCShape(-2,(uses=shell_uses,),
                           UInt64[u[1] for u in shell_uses]))
        _model_occ_sweep_bind!(sw,3,solid_tag,solid_id,
            _ModelOCCShape(3,(kind=:solid,),UInt64[shell_id]))
        push!(out,(3,solid_tag))
    else
        # Surface mode: `_multiBind` explores FACE — one (2,tag) per lateral,
        # in creation order; `tag` already bound to the first face.
        for (j,k) in lat_order
            push!(out,(2,face_tags[face_of[(j,k)]]))
        end
    end

    for (dimension,t,id,shape) in sw.pending
        _model_occ_bind_shape!(kernel,dimension,t,id,shape)
    end
    isempty(sw.pending) ||
        (kernel.next_shape=max(kernel.next_shape,sw.next_id))
    return out
end

# ∬ (r−c)·(∂u×∂v) du dv over a tensor patch with the 8-point Gauss rule per
# knot span: three times its share of a closed shell's signed volume, enough
# to tell the shell's orientation (not a measure).
function _loft_patch_flux(patch::NURBS.NURBSSurface,c)
    rec=(patch=_ModelNURBSSurface(:bspline,patch),)
    spans(U)=[(a,b) for (a,b) in zip(@view(U[1:end-1]),@view(U[2:end])) if b>a]
    flux=0.0
    for (ua,ub) in spans(patch.knots_u), (va,vb) in spans(patch.knots_v)
        hu=(ub-ua)/2; mu=(ua+ub)/2; hv=(vb-va)/2; mv=(va+vb)/2
        for i in 1:4, si in (-1,1), j in 1:4, sj in (-1,1)
            p,du,dv=_occ_surface_d1(rec,mu+si*hu*_OCC_GL_T[i],
                                    mv+sj*hv*_OCC_GL_T[j])
            flux+=_OCC_GL_W[i]*_OCC_GL_W[j]*hu*hv*
                _dot3(_occ3_sub(p,c),_occ_cross(du,dv))
        end
    end
    return flux
end

function _loft_line_record(a,b,caller)
    d=_arc_sub(b,a)
    len=_occ_modulus(d)
    len>0.0 || throw(ArgumentError(
        "$caller: loft collapsed on coincident section vertices"))
    return (occ=:line,origin=a,dir=_occ_dir(d),t0=0.0,t1=len)
end

# ── `addSurfaceFilling` ───────────────────────────────────────────────────────
#
# `BRepOffsetAPI_MakeFilling` contract: a bounded surface whose border is the
# given wire. Planar wires publish the exact `:plane` record — upstream's
# filling degenerates to the containing plane likewise. Non-planar 4-edge
# wires become a Coons/Gordon-blended tensor B-spline patch: the two ruled
# families plus the corner bilinear interpolant, sampled on the unified
# boundary Greville grid and re-interpolated in the same knot spaces so the
# boundary is reproduced exactly. Member edges keep `lin2d`/`tan2d`/`tan2dv`
# pcurves on the patch rectangle.

# Homogeneous evaluation of a rescaled NURBSCurve at u ∈ [0,1] via
# `_loft_basis_row` — returns (xw,yw,zw,w) so the Coons blend below stays
# exact for rational boundaries (conic arcs).
function _fill_nc_eval(nc,u)
    knots=nc.knots; p=nc.degree; n=length(nc.controls)
    u=clamp(u,knots[1],knots[end])
    s=clamp(searchsortedlast(knots,u),p+1,length(knots)-p-1)
    row=_loft_basis_row(knots,p,s,u,n)
    X=Y=Z=W=0.0
    @inbounds for i in 1:n
        b=row[i]
        b==0.0 && continue
        w=nc.weights[i]; c=nc.controls[i]
        X+=b*w*c[1]; Y+=b*w*c[2]; Z+=b*w*c[3]; W+=b*w
    end
    W!=0.0 || throw(ArgumentError(
        "OCC.addSurfaceFilling: degenerate filling boundary"))
    return (X,Y,Z,W)
end

# u/v edge umap flip: t ↦ 1−ū(t) — `(:lin,off,sc)` → `(:lin,1−off,−sc)` and
# the conic `(:tan,inner,off,sc)` flips identically in the outer map.
_fill_flip_umap(um)=um[1]===:lin ? (:lin,1.0-um[2],-um[3]) :
                                    (:tan,um[2],1.0-um[3],-um[4])

# v-side pcurve for edge with umap `um` on column `uu`: t ↦ (uu, v0+vs·t)
# for linear edges, (uu, v0+vs·inner(t)) for conic edges.
function _fill_vmap_pcurve(um,uu)
    if um[1]===:lin
        return _loft_lin2d((uu,um[2]),(0.0,um[3]))
    end
    return (tan2dv=(um[2],uu,um[3],um[4]),)
end

# Unify helper: Greville abscissae of a clamped knot vector.
function _fill_greville(knots,p,n)
    out=Vector{Float64}(undef,n)
    for i in 1:n
        s=0.0
        for k in 1:p
            s+=knots[i+k]
        end
        out[i]=s/p
    end
    return out
end

# Coons tensor patch for a 4-edge closed wire. Edges in traversal order:
# e1 bottom (u fwd), e2 right (v fwd), e3 top (u bwd), e4 left (v bwd).
function _fill_coons_geometry(kernel,uses,tag_of,caller)
    ncs=Vector{NURBS.NURBSCurve}(undef,4); ums=Vector{Any}(undef,4)
    for k in 1:4
        eid,rev=uses[k]
        g=kernel.shapes[eid].geometry.geometry
        ncs[k],ums[k]=_loft_edge_nc(g,rev,caller)
    end
    nc_bot,nc_top=ncs[1],_loft_nc_reverse(ncs[3])
    nc_rgt,nc_lft=ncs[2],_loft_nc_reverse(ncs[4])
    uc=_loft_nc_unify([nc_bot,nc_top]); vc=_loft_nc_unify([nc_lft,nc_rgt])
    pu=uc[1].degree; knotsU=uc[1].knots; nu=length(uc[1].controls)
    qv=vc[1].degree; knotsV=vc[1].knots; nv=length(vc[1].controls)
    û=_fill_greville(knotsU,pu,nu); v̂=_fill_greville(knotsV,qv,nv)
    cb=u->_fill_nc_eval(nc_bot,u); ct=u->_fill_nc_eval(nc_top,u)
    cl=v->_fill_nc_eval(nc_lft,v); cr=v->_fill_nc_eval(nc_rgt,v)
    P00=cb(0.0); P10=cb(1.0); P01=ct(0.0); P11=ct(1.0)
    # Coons blend in homogeneous space — the corner bilinear term subtracts
    # the doubly-counted corner patch in (xw,yw,zw,w) too, keeping the
    # boundary curves' rational parametrization exactly representable.
    G=Matrix{NTuple{4,Float64}}(undef,nu,nv)
    for i in 1:nu, j in 1:nv
        u=û[i]; v=v̂[j]
        pb=cb(u); pt=ct(u); pl=cl(v); pr=cr(v)
        w00=(1-u)*(1-v); w10=u*(1-v); w01=(1-u)*v; w11=u*v
        G[i,j]=ntuple(d->(1-v)*pb[d]+v*pt[d]+(1-u)*pl[d]+u*pr[d]-
                (w00*P00[d]+w10*P10[d]+w01*P01[d]+w11*P11[d]),4)
    end
    # Tensor interpolation: C = A_u⁻¹·G·A_v⁻ᵀ with basis rows at Greville pts.
    Au=Matrix{Float64}(undef,nu,nu); Av=Matrix{Float64}(undef,nv,nv)
    for i in 1:nu
        s=clamp(searchsortedlast(knotsU,û[i]),pu+1,length(knotsU)-pu-1)
        Au[i,:].=_loft_basis_row(knotsU,pu,s,û[i],nu)
    end
    for j in 1:nv
        s=clamp(searchsortedlast(knotsV,v̂[j]),qv+1,length(knotsV)-qv-1)
        Av[j,:].=_loft_basis_row(knotsV,qv,s,v̂[j],nv)
    end
    # Interpolate the homogeneous grid; dehomogenize into poles+weights.
    ctrl=Matrix{NTuple{3,Float64}}(undef,nu,nv)
    wts=Matrix{Float64}(undef,nu,nv)
    H=[(Au\Float64[G[i,j][d] for i in 1:nu, j in 1:nv])/transpose(Av)
        for d in 1:4]                     # per-dim A_u⁻¹·G·A_v⁻ᵀ
    for i in 1:nu, j in 1:nv
        w=H[4][i,j]
        w>0.0 || throw(ArgumentError(
            "OCC.addSurfaceFilling: degenerate filling patch"))
        ctrl[i,j]=(H[1][i,j]/w,H[2][i,j]/w,H[3][i,j]/w)
        wts[i,j]=w
    end
    patch=NURBS.NURBSSurface(pu,qv,knotsU,knotsV,ctrl,wts)
    # pcurves — bottom e1 u-trace at v=0, right e2 v-trace at u=1, top e3
    # u-trace at v=1 with flipped direction, left e4 v-trace at u=0 flipped.
    pc=Dict{Int,NamedTuple}()
    eids=[uses[k][1] for k in 1:4]
    pc[tag_of(eids[1])]=(fwd=_loft_umap_pcurve(ums[1],0.0),rev=nothing)
    pc[tag_of(eids[2])]=(fwd=_fill_vmap_pcurve(ums[2],1.0),rev=nothing)
    pc[tag_of(eids[3])]=(fwd=_loft_umap_pcurve(
        _fill_flip_umap(ums[3]),1.0),rev=nothing)
    pc[tag_of(eids[4])]=(fwd=_fill_vmap_pcurve(
        _fill_flip_umap(ums[4]),0.0),rev=nothing)
    # vertex_uv: traversal corners.
    vuv=Dict{Int,NTuple{2,Float64}}()
    for (k,uv) in ((1,(0.0,0.0)),(2,(1.0,0.0)),(3,(1.0,1.0)),(4,(0.0,1.0)))
        eid,rev=uses[k]
        a,b=kernel.shapes[eid].children
        vid=rev ? b : a
        vuv[_model_occ_shape_tag(kernel,vid,caller)]=uv
    end
    return (occ=:tensor_bspline,
            patch=_ModelNURBSSurface(:bspline,patch),
            pcurves=pc,vertex_uv=vuv,reversed=false)
end

# ── `addBSplineFilling` / `addBezierFilling` ──────────────────────────────────
#
# OpenCASCADE's `GeomFill` patches. The border poles are those of the boundary
# curves, brought to one degree and one knot vector on opposite sides, and the
# inner poles follow from the border poles alone: "Stretch" is their bilinear
# Coons patch, "Coons" blends with 3t²-2t³ instead of t, and any other style is
# "Curved", the mean of the two ruled patches. Inner weights are the mean of the
# ruled ones in every style. OpenCASCADE's own weights for rational "Coons" sides
# leave the boundary curves, so these are used there as well.

# Weight of the first of two opposite sides at each of `n` poles between them.
function _fill_blend(n::Int,cubic::Bool)
    d=n-1
    cubic || return Float64[1-i/d for i in 0:d]
    # 1-3t²+2t³ in the Bernstein basis of degree d
    return Float64[(d-i)*(d-i-1)*(d+2i-2)/(d*(d-1)*(d-2)) for i in 0:d]
end

function _fill_patch_net(bottom,right,top,left,style::Symbol)
    nu,nv=length(bottom.controls),length(right.controls)
    a,b=_fill_blend(nu,style===:coons),_fill_blend(nv,style===:coons)
    la,lb=_fill_blend(nu,false),_fill_blend(nv,false)
    P1,P2,P3,P4=bottom.controls,right.controls,top.controls,left.controls
    W1,W2,W3,W4=bottom.weights,right.weights,top.weights,left.weights
    poles=Matrix{NTuple{3,Float64}}(undef,nu,nv);weights=Matrix{Float64}(undef,nu,nv)
    for j in 1:nv,i in 1:nu
        if j==1
            poles[i,j]=P1[i];weights[i,j]=W1[i]
        elseif j==nv
            poles[i,j]=P3[i];weights[i,j]=W3[i]
        elseif i==1
            poles[i,j]=P4[j];weights[i,j]=W4[j]
        elseif i==nu
            poles[i,j]=P2[j];weights[i,j]=W2[j]
        else
            sum=b[j].*P1[i].+(1-b[j]).*P3[i].+a[i].*P4[j].+(1-a[i]).*P2[j]
            poles[i,j]=style===:curved ? sum./2 :
                sum.-(a[i]*b[j]).*P1[1].-((1-a[i])*b[j]).*P1[nu].-
                    ((1-a[i])*(1-b[j])).*P3[nu].-(a[i]*(1-b[j])).*P3[1]
            weights[i,j]=(lb[j]*W1[i]+(1-lb[j])*W3[i]+la[i]*W4[j]+(1-la[i])*W2[j])/2
        end
    end
    return poles,weights
end

# A map of an edge parameter onto [0,1], stretched to `range`.
_fill_stretch_umap(um,range)=(um[1:end-2]...,range[1]+(range[2]-range[1])*um[end-1],
    (range[2]-range[1])*um[end])

# The patch over a wire of three or four edges. Its first direction is that of the
# first curve, whichever way the wire runs through it, and each direction has the
# parameters of the longer range of its two curves. Between three curves the side
# opposite the second one is a point, closed by a degenerate edge. The face has a
# wire of its own.
function _model_occ_patch_filling(m::GeoModel,tag,wire_tag,family::Symbol,style::AbstractString="";
        caller=family===:bezier ? "OCC.addBezierFilling" : "OCC.addBSplineFilling")
    kernel=m.occ_kernel
    allocated,wid=_model_occ_filling_slots(kernel,tag,wire_tag,caller)
    given=kernel.shapes[wid].geometry.uses
    n=length(given)
    if family===:bezier
        all(use->get(kernel.shapes[use[1]].geometry,:kind,nothing) in (:bezier,:tensor_bezier),given) ||
            throw(ArgumentError("$caller: bounding curves of a Bezier filling must be Bezier curves"))
    end
    2<=n<=4 || throw(ArgumentError(
        "$caller: a filling requires between 2 and 4 boundary curves"))
    # Gmsh's surface between two curves crosses itself or has no closed border.
    n==2 && throw(ArgumentError("$caller: a filling between two curves is not supported"))
    backwards=given[1][2]
    uses=backwards ? [(id,!rev) for (id,rev) in vcat(given[1:1],reverse(given[2:end]))] : given
    curves=NURBS.NURBSCurve[];maps=Any[];ranges=NTuple{2,Float64}[]
    for (id,rev) in uses
        curve,map,range=_loft_edge_nc(kernel.shapes[id].geometry.geometry,rev,caller)
        push!(curves,curve);push!(maps,map);push!(ranges,range)
    end
    kind=style=="Stretch" ? :stretch : style=="Coons" ? :coons : :curved
    start=curves[1].controls[1]
    left=n==4 ? _loft_nc_reverse(curves[4]) :
        NURBS.NURBSCurve(1,[0.0,0.0,1.0,1.0],[start,start],[1.0,1.0])
    lifted(c)=kind===:coons && family===:bezier && c.degree<3 ? _loft_nc_elevate_to(c,3) : c
    bottom,top=_loft_nc_unify(lifted.([curves[1],_loft_nc_reverse(curves[3])]))
    left,right=_loft_nc_unify(lifted.([left,curves[2]]))
    kind===:coons && min(length(bottom.controls),length(right.controls))<4 && throw(ArgumentError(
        "$caller: the Coons style needs curves of at least four control points"))
    poles,weights=_fill_patch_net(bottom,right,top,left,kind)
    longer(p,q)=q[2]-q[1]>p[2]-p[1] ? q : p
    U=longer(ranges[1],ranges[3]);V=n==4 ? longer(ranges[2],ranges[4]) : ranges[2]
    spread(knots,range)=Float64[k==0 ? range[1] : k==1 ? range[2] :
        range[1]+(range[2]-range[1])*k for k in knots]
    patch=NURBS.NURBSSurface(bottom.degree,right.degree,spread(bottom.knots,U),
        spread(right.knots,V),poles,weights)
    pcurves=Dict{Int,NamedTuple}();vertices=Dict{Int,NTuple{2,Float64}}()
    geometry=(occ=:tensor_bspline,patch=_ModelNURBSSurface(family,patch),
        pcurves=pcurves,vertex_uv=vertices,reversed=backwards)
    traces=(()->_loft_umap_pcurve(_fill_stretch_umap(maps[1],U),V[1]),
        ()->_fill_vmap_pcurve(_fill_stretch_umap(maps[2],V),U[2]),
        ()->_loft_umap_pcurve(_fill_stretch_umap(_fill_flip_umap(maps[3]),U),V[2]),
        ()->_fill_vmap_pcurve(_fill_stretch_umap(_fill_flip_umap(maps[4]),V),U[1]))
    corners=((U[1],V[1]),(U[2],V[1]),(U[2],V[2]),(U[1],V[2]))
    for (k,(id,rev)) in enumerate(uses)
        curve=_model_occ_shape_tag(kernel,id,caller);trace=traces[k]()
        seam=get(pcurves,curve,nothing)
        # An edge on two sides is a seam: one trace for each direction of use.
        pcurves[curve]=seam===nothing ? (fwd=trace,rev=nothing) :
            rev ? (fwd=seam.fwd,rev=trace) : (fwd=trace,rev=seam.fwd)
        children=kernel.shapes[id].children
        n==3 && k==1 && continue            # the point side has no one place
        vertices[_model_occ_shape_tag(kernel,children[rev ? 2 : 1],caller)]=corners[k]
    end
    if n==3
        first_edge=kernel.shapes[uses[1][1]]
        apex=first_edge.children[uses[1][2] ? 2 : 1]
        edge_tag=_model_occ_next_tag(kernel,1,-1,caller)
        edge=only(_model_occ_reserve_shapes(kernel,1,caller))
        _model_occ_bind_shape!(kernel,1,edge_tag,edge,_ModelOCCShape(1,(kind=:degenerate,
            geometry=(occ=:degenerate,t0=V[1],t1=V[2],face=geometry)),UInt64[apex,apex]))
        kernel.next_shape=edge+UInt64(1)
        pcurves[edge_tag]=(fwd=_loft_lin2d((U[1],0.0),(0.0,1.0)),rev=nothing)
        given=backwards ? [given;(edge,false)] : [(edge,true);given]
    end
    wid=kernel.bindings[(-1,_occ_wire_from_uses!(m,given,caller))]
    id=only(_model_occ_reserve_shapes(kernel,1,caller))
    _model_occ_bind_shape!(kernel,2,allocated,id,_ModelOCCShape(2,
        (kind=family===:bezier ? :tensor_bezier : :tensor_bspline,geometry=geometry),UInt64[wid]))
    kernel.next_shape=id+UInt64(1)
    return allocated
end

# The free tag of a filling and the shape of its wire.
function _model_occ_filling_slots(kernel,tag,wire_tag,caller)
    requested=_model_occ_requested_tag(tag,caller)
    allocated=_model_occ_next_tag(kernel,2,requested,caller)
    haskey(kernel.bindings,(2,allocated)) && throw(ArgumentError(
        "$caller: OCC Surface[$allocated] already exists"))
    wt=abs(_model_occ_requested_tag(wire_tag,caller))
    wid=get(kernel.bindings,(-1,wt),nothing)
    wid===nothing && throw(ArgumentError("$caller: unknown OCC Wire[$wt]"))
    return allocated,wid
end

# `OCC_Internals::addSurfaceFilling` — the filling surface's tag binds dim 2;
# sub-entities stay owned by the input wire (no recursive rebind).
function _model_occ_surface_filling(m::GeoModel,tag,wire_tag;
                                    caller="OCC.addSurfaceFilling")
    kernel=m.occ_kernel
    allocated,wid=_model_occ_filling_slots(kernel,tag,wire_tag,caller)
    uses=kernel.shapes[wid].geometry.uses
    length(uses)>=3 || throw(ArgumentError(
        "$caller: filling wire must have at least 3 edges"))
    shape_of=id->kernel.shapes[id]
    tag_of=id->_model_occ_shape_tag(kernel,id,caller)
    geometry=_model_occ_wire_plane_geometry(shape_of,tag_of,[uses],caller)
    if geometry===nothing
        # Of the three styles this one is closest to Gmsh's optimized plate.
        length(uses)==3 && return _model_occ_patch_filling(m,tag,wire_tag,:bspline,"Curved";caller)
        length(uses)==4 || throw(ArgumentError(
            "$caller: non-planar filling requires a wire of three or four edges"))
        geometry=_fill_coons_geometry(kernel,uses,tag_of,caller)
    end
    kind=haskey(geometry,:patch) ? :tensor_bspline : :plane
    shape=_ModelOCCShape(2,(kind=kind,geometry=geometry),UInt64[wid])
    id=only(_model_occ_reserve_shapes(kernel,1,caller))
    _model_occ_bind_shape!(kernel,2,allocated,id,shape)
    kernel.next_shape=id+UInt64(1)
    return allocated
end

# ── `addPipe` ─────────────────────────────────────────────────────────────────
#
# `BRepOffsetAPI_MakePipe` semantics: a wire or face profile swept along a
# spine wire. Upstream sweeps the profile exactly; here the profile is
# transported rigidly along discrete parallel-transport frames — stations
# densify with spine curvature (π/16 on conics, 16 spans on free-form) —
# and the transported section wires loft through `addThruSections`. The
# approximation converges to the true pipe under station refinement and is
# exact for straight spines (two-circle stations yield an exact ruled
# rational cylinder).

function _pipe_edge_point(m,g,etag,u)
    g.occ===:line && return g.origin .+ u .* g.dir
    g.occ===:circle && return _occ_circle_point(g,u)
    g.occ===:ellipse && return _occ_ellipse_point(g,u)
    g.occ===:copied_curve && return _model_occ_curve_d2(g.curve,u)[1]
    g.occ===:surface_iso && return _model_surface_iso_point(g,u)
    throw(ArgumentError(
        "OCC.addPipe: unsupported spine edge kind $(g.occ)"))
end

# Station parameter cuts on one spine edge, ends included.
function _pipe_edge_stations(g)
    if g.occ===:line
        return Float64[g.t0,g.t1]
    elseif g.occ in (:circle,:ellipse)
        k=max(4,ceil(Int,abs(g.t1-g.t0)/(π/16)))
        return Float64[g.t0+(g.t1-g.t0)*i/k for i in 0:k]
    end
    return Float64[g.t0+(g.t1-g.t0)*i/16 for i in 0:16]
end

# Row-major 3×3 product A·B over NTuple{9} layouts.
_pipe_matmul(A,B)=ntuple(k->begin
    r=(k-1)÷3; c=(k-1)%3
    A[3r+1]*B[c+1]+A[3r+2]*B[c+4]+A[3r+3]*B[c+7]
end,9)

# Minimal rotation taking unit a → unit b (axis = a×b, 180° fallback to any
# perpendicular). Row-major NTuple{9}.
function _pipe_min_rotation(a,b)
    ax=_occ_cross(a,b); c=_dot3(a,b)
    s=_occ_modulus(ax)
    if s<1e-12
        c>0.0 && return (1.0,0.0,0.0, 0.0,1.0,0.0, 0.0,0.0,1.0)
        # anti-parallel: rotate π about any perpendicular
        p=abs(a[1])<0.9 ? (1.0,0.0,0.0) : (0.0,1.0,0.0)
        ax=_occ_dir(_occ_cross(a,p))
        x,y,z=ax
        return (1-2*(y*y+z*z), 2*x*y, 2*x*z,
                2*x*y, 1-2*(x*x+z*z), 2*y*z,
                2*x*z, 2*y*z, 1-2*(x*x+y*y))
    end
    x,y,z=ax./s
    return _occ_rotation_matrix((x,y,z),atan(s,c))
end

# The pipe binds its transported sections before the loft can refuse them.
_model_occ_add_pipe!(m::GeoModel,tag,profile,wire_tag)=_model_occ_transaction(
    ()->_model_occ_add_pipe_build!(m,tag,profile,wire_tag),m)

function _model_occ_add_pipe_build!(m::GeoModel,tag,profile,wire_tag)
    caller="OCC.addPipe"
    kernel=m.occ_kernel
    make_solid=false
    profile_uses=Vector{Tuple{UInt64,Bool}}()
    # A (dim, tag) profile names an entity as in Gmsh's addPipe (a face or
    # a curve); a bare tag is a wire, a Tessella extension.
    if profile isa Tuple
        length(profile)==2 || throw(ArgumentError(
            "$caller: a profile is a (dim, tag) pair"))
        pd=_model_occ_requested_tag(profile[1],caller)
        pt=abs(_model_occ_requested_tag(profile[2],caller))
        pd in (1,2) || throw(ArgumentError(
            "$caller: cannot sweep an entity of dimension $pd along a pipe"))
        pid=get(kernel.bindings,(pd,pt),nothing)
        pid===nothing && throw(ArgumentError(
            "$caller: unknown OCC $(pd==2 ? "Surface" : "Curve")[$pt]"))
        if pd==2
            wires=kernel.shapes[pid].children
            isempty(wires) && throw(ArgumentError(
                "$caller: profile face has no boundary"))
            # The sections loft the outer wire only: a hole would silently
            # fill (an annulus 1/0.5 swept by 1 measured π, not 3π/4).
            length(wires)==1 || throw(ArgumentError(
                "$caller: pipes of faces with holes are not supported"))
            profile_uses=kernel.shapes[wires[1]].geometry.uses
            make_solid=true
        else
            push!(profile_uses,(pid,false))
        end
    else
        wt=abs(Int(profile))
        wid=get(kernel.bindings,(-1,wt),nothing)
        wid===nothing && throw(ArgumentError(
            "$caller: unknown OCC Wire[$wt]"))
        profile_uses=kernel.shapes[wid].geometry.uses
    end
    isempty(profile_uses) && throw(ArgumentError(
        "$caller: profile has no edges"))
    wt=abs(_model_occ_requested_tag(wire_tag,caller))
    swid=get(kernel.bindings,(-1,wt),nothing)
    swid===nothing && throw(ArgumentError("$caller: unknown OCC Wire[$wt]"))
    suses=kernel.shapes[swid].geometry.uses
    isempty(suses) && throw(ArgumentError("$caller: spine wire has no edges"))
    # ── spine stations (position + unit tangent), traversal order ──
    P=NTuple{3,Float64}[]; T=NTuple{3,Float64}[]
    for (eid,rev) in suses
        g=kernel.shapes[eid].geometry.geometry
        etag=_model_occ_shape_tag(kernel,eid,caller)
        params=_pipe_edge_stations(g)
        rev && reverse!(params)
        for u in params
            p=_pipe_edge_point(m,g,etag,u)
            d=_occ_curve_first_der(m,g,etag,u,caller)
            tn=_occ_modulus(d)
            tn>_OCC_CONFUSION || continue
            dir=_occ_dir(rev ? (.-d) : d)
            # A station coincident with the previous (shared edge end)
            # only refreshes the outgoing tangent for frame transport.
            if !isempty(P) && _model_occ_vertices_coincide(p,last(P))
                T[end]=dir
                continue
            end
            push!(P,p); push!(T,dir)
        end
    end
    nsec=length(P)
    nsec>=2 || throw(ArgumentError(
        "$caller: spine yields fewer than 2 sections"))
    # ── cumulative parallel-transport frames ──
    R=Vector{NTuple{9,Float64}}(undef,nsec)
    R[1]=(1.0,0.0,0.0, 0.0,1.0,0.0, 0.0,0.0,1.0)
    for i in 2:nsec
        Ri=_pipe_min_rotation(T[i-1],T[i])
        R[i]=_pipe_matmul(Ri,R[i-1])
    end
    P0=P[1]
    # ── transported section wires ──
    ne=length(profile_uses)
    # Per section the loft binds one shape per profile edge, one per DISTINCT
    # profile vertex (a closed wire shares `ne`; an open chain carries `ne+1`)
    # plus the section wire itself — the old `2ne+1` budget only covered the
    # closed case.
    nverts=length(Set{UInt64}(vid for (peid,_) in profile_uses
                            for vid in kernel.shapes[peid].children))
    base=copy(kernel.maxima)   # the pipe numbers from here
    ids=_model_occ_reserve_shapes(kernel,nsec*(nverts+ne+1),caller)
    next=1
    section_tags=Int[]
    ecache=Dict{UInt64,UInt64}()   # profile vertex id → station vertex id
    for i in 1:nsec
        off=(P[i][1]-_occ_matvec(R[i],P0)[1],
             P[i][2]-_occ_matvec(R[i],P0)[2],
             P[i][3]-_occ_matvec(R[i],P0)[3])
        t=_AffineTransform(R[i],off,NTuple{16,Float64}[],
                           (linear=R[i],loc=off))
        empty!(ecache)
        uses=Vector{Tuple{UInt64,Bool}}(undef,ne)
        for (k,(peid,prev)) in enumerate(profile_uses)
            pshape=kernel.shapes[peid]
            newg=_model_occ_transform_geometry(m,pshape,t,caller,
                                               "profile edge")
            kids=UInt64[]
            for vid in pshape.children
                nv_id=get!(ecache,vid) do
                    vshape=kernel.shapes[vid]
                    vg=_model_occ_transform_geometry(m,vshape,t,caller,
                                                     "profile vertex")
                    t0=_model_occ_next_tag(kernel,0,-1,caller)
                    _model_occ_bind_shape!(kernel,0,t0,ids[next],
                        _ModelOCCShape(0,vg,UInt64[]))
                    next+=1
                    ids[next-1]
                end
                push!(kids,nv_id)
            end
            etag=_model_occ_next_tag(kernel,1,-1,caller)
            _model_occ_bind_shape!(kernel,1,etag,ids[next],
                _ModelOCCShape(1,newg,kids))
            next+=1
            uses[k]=(ids[next-1],prev)
        end
        wtag=_model_occ_next_tag(kernel,-1,-1,caller)
        _model_occ_bind_shape!(kernel,-1,wtag,ids[next],
            _ModelOCCShape(-1,(uses=uses,),UInt64[u[1] for u in uses]))
        next+=1
        push!(section_tags,wtag)
    end
    kernel.next_shape=ids[next-1]+UInt64(1)
    out=_model_occ_thru_sections!(m,tag,section_tags;
        make_solid=make_solid,make_ruled=false)
    return _occ_pipe_number!(kernel,out,base,
                             _model_occ_requested_tag(tag,caller),caller)
end

# `BRepOffsetAPI_MakePipe` binds the pipe alone, in `BRepFill_Pipe`'s order:
# the start cap, the laterals in profile order and the end cap (a face
# profile; a wire profile has the laterals only), each face's wire, then the
# face's new edges — a lateral's seams at its start and end vertex, its
# start and its end section edge — each with its vertices. Gmsh 4.15.2: a
# disk swept along a quarter circle adds points 5,6, curves 3-5 and faces
# 2-4 to the profile's and spine's. The stations only staged the loft (the
# smooth one keeps the end vertices and nothing else of them): release
# every shape the pipe created — none was synchronized — and bind what the
# result uses back in that order above the maxima the pipe started from.
# Returns the result's dimTags.
function _occ_pipe_number!(kernel,out,base,requested,caller)
    solid=first(first(out))==3
    faces=UInt64[]; shell=UInt64(0)
    if solid
        vid=kernel.bindings[first(out)]
        shell=only(kernel.shapes[vid].children)
        uses=kernel.shapes[shell].geometry.uses
        # the loft's shell lists its two caps first
        push!(faces,uses[1][1])
        for u in @view uses[3:end]
            push!(faces,u[1])
        end
        push!(faces,uses[2][1])
    else
        for dt in out
            push!(faces,kernel.bindings[dt])
        end
    end
    order=UInt64[]; seen=Set{UInt64}()
    visit(id)=(id in seen || (push!(seen,id); push!(order,id)); nothing)
    solid && visit(shell)
    for (i,fid) in enumerate(faces)
        visit(fid)
        wid=only(kernel.shapes[fid].children)
        visit(wid)
        uses=kernel.shapes[wid].geometry.uses
        # a lateral's wire runs start edge, end-side seam, end edge,
        # start-side seam
        edges=solid && (i==1 || i==length(faces)) ? first.(uses) :
            UInt64[uses[4][1],uses[2][1],uses[1][1],uses[3][1]]
        for e in edges
            visit(e)
            foreach(visit,kernel.shapes[e].children)
        end
    end
    released(d,t)=-2<=d<=2 && t>base[d+3] && !(d==2 && t==requested)
    old=Dict{UInt64,Int}()
    for ((d,t),id) in collect(kernel.bindings)
        released(d,t) || continue
        old[id]=t
        _model_occ_entity_map_unbind!(kernel.entity_maps[d+3],t)
        delete!(kernel.bindings,(d,t)); delete!(kernel.shape_tags,id)
    end
    for d in -2:2
        kernel.maxima[d+3]=maximum((t for (dd,t) in keys(kernel.bindings)
                                    if dd==d);init=base[d+3])
    end
    tagmap=Dict{Int,Int}(); tagmap0=Dict{Int,Int}()
    for id in order
        haskey(old,id) || continue
        sh=kernel.shapes[id]; d=sh.dimension
        t=_model_occ_next_tag(kernel,d,-1,caller)
        _model_occ_bind_shape!(kernel,d,t,id,sh)
        d==1 && (tagmap[old[id]]=t)
        d==0 && (tagmap0[old[id]]=t)
    end
    _model_occ_rekey_pcurves!(kernel,Dict{UInt64,_ModelOCCShape}(id=>kernel.shapes[id]
        for id in order if kernel.shapes[id].dimension in (1,2)),tagmap;
        tagmap0)
    # nothing references the unused stations; left behind they would count
    # as users of the pipe's end vertices when it is later released
    for id in keys(old)
        haskey(kernel.shape_tags,id) || delete!(kernel.shapes,id)
    end
    kernel.changed=true
    return solid ? out : Tuple{Int,Int}[(2,kernel.shape_tags[f][2]) for f in faces]
end

# ── `addTrimmedSurface` ───────────────────────────────────────────────────────
#
# `BRepBuilderAPI_MakeFace(surface, wire)` semantics: the wire's edges are
# projected onto the base surface's canonical domain, producing a bounded
# face on that surface. Edges projecting linearly in uv collapse to exact
# `lin2d` pcurves; the rest become `spl2d` — cubic B-spline interpolants
# through unwrapped (period-corrected) projection samples. Without a
# surfaceTag the wire resolves through the plane path.

# (u,v) parameter periods of a trim support: the torus additionally wraps
# in v, and tensor patches report their knot-domain width in whichever
# direction the seam is geometrically closed (`_brep_uperiod` covers u).
function _trim_uv_periods(face_g)
    face_g.occ===:plane && return 0.0,0.0
    uperiod=_brep_uperiod(face_g)
    vperiod=if face_g.occ===:torus
        _OCC_TWO_PI
    elseif face_g.occ in (:tensor_bspline,:tensor_bezier)
        _model_nurbs_patch_seam_period(face_g,2)
    else
        0.0
    end
    return uperiod,vperiod
end

# Parameter-domain limits used to detect off-domain trim projections:
# tensor patches are defined only over their knot domain (a trimmed base
# face's own box is not that limit); bounded OCC faces carry `uvb`.
# Returns `(lo,hi)` or `nothing` when unknown.
function _trim_domain_bounds(face_g)
    face_g.occ in (:tensor_bspline,:tensor_bezier) &&
        return _model_nurbs_patch_bounds(face_g)
    return get(face_g,:uvb,nothing)
end

# The point and tangent of trim edge `g` at `t`.
function _trim_edge_d1(m,g,etag,t)
    point=_pipe_edge_point(m,g,etag,t)
    g.occ===:line && return point,g.dir
    g.occ===:circle && return point,_occ_circle_derivative(g,t)
    g.occ===:ellipse && return point,_occ_ellipse_derivative(g,t)
    g.occ===:copied_curve && return point,_model_occ_curve_d2(g.curve,t)[2]
    g.occ===:surface_iso && return point,_model_surface_iso_d1(g,t)
    throw(ArgumentError("OCC.addTrimmedSurface: unsupported trim edge kind $(g.occ)"))
end

# The tangent (du/dt, dv/dt) of the projected trace at its foot `uv` of the
# edge point `P` with tangent `dP`: the normal equations (S-P)·Su = (S-P)·Sv
# = 0 differentiated along the edge. On the surface (S = P) this is the
# first fundamental form solve. `nothing` where the system is singular (a
# pole of the parametrization).
function _trim_trace_tangent(face_g,uv,P,dP)
    S,Su,Sv,Suu,Svv,Suv=_occ_surface_d2(face_g,uv[1],uv[2])
    r=_arc_sub(S,P)
    a=_dot3(Su,Su)+_dot3(r,Suu); b=_dot3(Su,Sv)+_dot3(r,Suv)
    c=_dot3(Sv,Sv)+_dot3(r,Svv)
    e1=_dot3(dP,Su); e2=_dot3(dP,Sv)
    det=a*c-b*b
    (isfinite(det) && abs(det)>1e-12*abs(a*c)) || return nothing
    tangent=((c*e1-b*e2)/det,(a*e2-b*e1)/det)
    all(isfinite,tangent) || return nothing
    return tangent
end

# The foot of `P` on the surface of a trim. On a tensor patch
# `_occ_surface_closest` stops where OpenCASCADE's projector does, at an absolute
# error: 1e-7 of the size of a body of 1e-6 and 3e-4 of one of 6e-8. Newton steps
# on the normal equations go on until they no longer shrink.
function _trim_foot(face_g,P)
    foot=_occ_surface_closest(face_g,P,1.0)
    (foot===nothing || !_model_nurbs_surface(face_g)) && return foot
    bounds=_trim_domain_bounds(face_g)
    lo,hi=bounds===nothing ? ((-Inf,-Inf),(Inf,Inf)) : bounds
    u,v,S=foot
    last=Inf
    while true
        step=_trim_trace_tangent(face_g,(u,v),P,_arc_sub(P,S))
        step===nothing && break
        a,b=u+step[1],v+step[2]
        # a foot on the edge of the patch is no root of the normal equations
        lo[1]<=a<=hi[1] && lo[2]<=b<=hi[2] || break
        Q=_occ_surface_point(face_g,a,b)
        moved=_b3dist(Q,S)
        moved<0.5last || break
        u,v,S=a,b,Q
        last=moved
    end
    return u,v,S
end

# The size of a trim edge, from 17 of its points, and the distance within which
# a point of an edge of that size lies on the surface. An absolute 1e-10 let
# a trim of a body of 1e-6 lie a ten-thousandth of its size off the surface.
function _trim_edge_size(point,t0,t1)
    lo=(Inf,Inf,Inf);hi=(-Inf,-Inf,-Inf)
    for i in 0:16
        p=point(t0+(t1-t0)*i/16)
        lo=min.(lo,p);hi=max.(hi,p)
    end
    return _b3dist(lo,hi)
end
_trim_tolerance(size,p)=max(1e-10*size,64eps(maximum(abs,p)))

# Project edge `eid` onto base record `face_g`; returns a lin2d or spl2d
# pcurve over the edge's own parameter range. A trace that is not linear in
# the edge parameter becomes a cubic Hermite spline through projected
# samples with the trace's own tangents, each span refined until the lifted
# pcurve stays within 1e-7 of the edge's size from the edge (from its
# projection where the edge leaves the surface). A monotone fit through 17
# fixed samples was 1.8e-4 off on an elliptic trim of a cylinder and 5.7e-3
# on a tilted circle of a sphere (OpenCASCADE's projection in Gmsh: 2.6e-6
# and 5.8e-4).
function _trim_project_pcurve(m,kernel,face_g,eid,caller;displaced=nothing)
    g=kernel.shapes[eid].geometry.geometry
    etag=_model_occ_shape_tag(kernel,eid,caller)
    t0,t1=g.t0,g.t1
    period,period_v=_trim_uv_periods(face_g)
    off_surface=false
    size=_trim_edge_size(u->_pipe_edge_point(m,g,etag,u),t0,t1)
    # One projected sample: the foot's uv, continued across a periodic seam
    # from `near`, the edge point and the foot point.
    function project(u,near)
        P=_pipe_edge_point(m,g,etag,u)
        pr=_trim_foot(face_g,P)
        pr===nothing && throw(ArgumentError(
            "$caller: Curve[$etag] does not project onto the surface"))
        uv=(pr[1],pr[2])
        if _b3dist(pr[3],P)>_trim_tolerance(size,P)
            off_surface=true
            displaced!==nothing && push!(displaced,eid)
        end
        # Off-surface edges legitimately project (3-D chords between
        # on-surface points become spl2d traces), but a wire whose
        # projection misses the domain must not silently clamp onto its
        # boundary: reject only when the closest uv is pinned at a
        # NON-periodic domain bound while the edge point stays off the
        # surface. Planes are unbounded — their `uvb` is a sampling box,
        # never a trim limit.
        if face_g.occ!==:plane &&
           _occ_modulus(_arc_sub(pr[3],P))>1e-7*max(1.0,maximum(abs,P))
            db=_trim_domain_bounds(face_g)
            if db!==nothing
                dlo,dhi=db
                for d in 1:2
                    (d==1 ? period : period_v)>0.0 && continue
                    span=dhi[d]-dlo[d]; span>0 || continue
                    (uv[d]-dlo[d]<1e-9*span || dhi[d]-uv[d]<1e-9*span) &&
                        throw(ArgumentError(
                            "$caller: Curve[$etag] does not project within the surface domain"))
                end
            end
        end
        if near!==nothing
            period>0.0 && (uv=(uv[1]+period*round((near[1]-uv[1])/period),
                               uv[2]))
            period_v>0.0 && (uv=(uv[1],
                uv[2]+period_v*round((near[2]-uv[2])/period_v)))
        end
        return uv,P,pr[3]
    end
    ns=17
    ts=Float64[t0+(t1-t0)*i/(ns-1) for i in 0:ns-1]
    uvs=Vector{NTuple{2,Float64}}(undef,ns)
    lo=(Inf,Inf,Inf);hi=(-Inf,-Inf,-Inf)
    prev=nothing
    for (i,u) in enumerate(ts)
        uv,P,_=project(u,prev)
        lo=min.(lo,P);hi=max.(hi,P)
        prev=uv; uvs[i]=uv
    end
    tolerance=max(1e-7*_b3dist(lo,hi),64eps(max(maximum(abs,lo),maximum(abs,hi))))
    # The distance of the lifted pcurve value `uv` from the edge's trace at `t`.
    function deviation(t,uv)
        point=_occ_surface_point(face_g,uv[1],uv[2])
        P=_pipe_edge_point(m,g,etag,t)
        off_surface || return _b3dist(point,P)
        pr=_trim_foot(face_g,P)
        pr===nothing && return Inf
        return _b3dist(point,pr[3])
    end
    # Exact linear reduction: every sample must sit on the t-interpolated
    # chord — a straight uv trace needs d·t linear in the edge parameter.
    u0,uN=uvs[1],uvs[end]
    du=(uN[1]-u0[1])/(t1-t0),(uN[2]-u0[2])/(t1-t0)
    scale=max(maximum(abs(u[1]-u0[1]) for u in uvs),
              maximum(abs(u[2]-u0[2]) for u in uvs))
    lin=true
    for i in 2:ns-1
        pu=u0[1]+du[1]*(ts[i]-t0); pv=u0[2]+du[2]*(ts[i]-t0)
        (abs(uvs[i][1]-pu)>1e-9*scale || abs(uvs[i][2]-pv)>1e-9*scale) &&
            (lin=false; break)
    end
    # Between the samples too.
    if lin
        for i in 1:ns-1
            t=0.5*(ts[i]+ts[i+1])
            deviation(t,(u0[1]+du[1]*(t-t0),u0[2]+du[2]*(t-t0)))<=tolerance ||
                (lin=false; break)
        end
    end
    # `lin2d` evaluates `o+d·t` at the ABSOLUTE edge parameter — store
    # the uv at t=0, not at t0 (imported edges can start at t0<0).
    lin && return (lin2d=((u0[1]-du[1]*t0,u0[2]-du[2]*t0),du),)
    # The trace's tangent at each sample; at a pole of the parametrization
    # the centred secant of the samples beside it.
    function tangent(i,t,uv)
        P,dP=_trim_edge_d1(m,g,etag,t)
        d=_trim_trace_tangent(face_g,uv,P,dP)
        d===nothing || return d
        a=max(i-1,1);b=min(i+1,length(ts))
        h=ts[b]-ts[a]
        return ((uvs[b][1]-uvs[a][1])/h,(uvs[b][2]-uvs[a][2])/h)
    end
    tangents=NTuple{2,Float64}[tangent(i,ts[i],uvs[i]) for i in eachindex(ts)]
    # The cubic of span `k` at fraction `s`: the Bezier form
    # `_hermite_bspline_layout` stores.
    function cubic(k,s)
        h=ts[k+1]-ts[k]
        p0=uvs[k];p3=uvs[k+1];m0=tangents[k];m3=tangents[k+1]
        p1=(p0[1]+m0[1]*h/3,p0[2]+m0[2]*h/3);p2=(p3[1]-m3[1]*h/3,p3[2]-m3[2]*h/3)
        r=1-s
        return ntuple(i->r^3*p0[i]+3r*s*(r*p1[i]+s*p2[i])+s^3*p3[i],2)
    end
    accurate(k)=all(s->deviation(ts[k]+s*(ts[k+1]-ts[k]),cubic(k,s))<=tolerance,
                    (0.25,0.5,0.75))
    k=1
    while k<length(ts)
        if accurate(k)
            k+=1
            continue
        end
        length(ts)<4097 && ts[k]<0.5*(ts[k]+ts[k+1])<ts[k+1] || throw(ArgumentError(
            "$caller: the projection of Curve[$etag] has no pcurve within $(tolerance) of it"))
        t=0.5*(ts[k]+ts[k+1])
        uv,_,_=project(t,uvs[k])
        insert!(ts,k+1,t);insert!(uvs,k+1,uv)
        insert!(tangents,k+1,(NaN,NaN))
        tangents[k+1]=tangent(k+1,t,uv)
    end
    return (spl2d=_hermite_bspline_2d(ts,uvs,tangents),)
end

# Monotone (Fritsch–Carlson) piecewise-cubic Hermite interpolant through
# (ts[i], uvs[i]) converted to a C1 cubic B-spline: interior knots carry
# multiplicity 2, the three Bezier poles per segment collapse the shared
# endpoint. Monotonicity keeps the trace inside the sampled uv range — a
# global interpolant can overshoot past the surface's v-window.
function _pchip_bspline_2d(ts,uvs)
    n=length(ts)
    us=[p[1] for p in uvs]; vs=[p[2] for p in uvs]
    function slopes(ys)
        m=Vector{Float64}(undef,n)
        d=[(ys[i+1]-ys[i])/(ts[i+1]-ts[i]) for i in 1:n-1]
        # PCHIP endpoints: one-sided extrapolation clamped to the first
        # secant sign, capped at 3|d1| when the secants disagree.
        function end_slope(h1,h2,d1,d2)
            e=((2*h1+h2)*d1-h1*d2)/(h1+h2)
            sign(e)!=sign(d1) && return 0.0
            (sign(d1)!=sign(d2) && abs(e)>3*abs(d1)) && return 3*d1
            return e
        end
        if n==2
            m[1]=d[1]; m[2]=d[1]
        else
            m[1]=end_slope(ts[2]-ts[1],ts[3]-ts[2],d[1],d[2])
            m[n]=end_slope(ts[n]-ts[n-1],ts[n-1]-ts[n-2],
                           d[n-1],d[n-2])
        end
        for i in 2:n-1
            if d[i-1]*d[i]<=0.0
                m[i]=0.0
            else
                w1=2*(ts[i+1]-ts[i])+(ts[i]-ts[i-1])
                w2=(ts[i+1]-ts[i])+2*(ts[i]-ts[i-1])
                m[i]=(w1+w2)/(w1/d[i-1]+w2/d[i])
            end
        end
        return m
    end
    mu=slopes(us); mv=slopes(vs)
    return _hermite_bspline_layout(ts,us,vs,mu,mv)
end

# Shared piecewise-Bezier layout for Hermite-family 2-D interpolants:
# interior knots at full multiplicity p=3 (C0 in the B-spline
# parameterization, tangent-continuous in geometry), junction pole stored
# once per side.
function _hermite_bspline_layout(ts,us,vs,mu,mv)
    n=length(ts)
    knots=Float64[]; cps=NTuple{2,Float64}[]
    for i in 1:n-1
        h=ts[i+1]-ts[i]
        p0=(us[i],vs[i]); p3=(us[i+1],vs[i+1])
        p1=(us[i]+mu[i]*h/3,vs[i]+mv[i]*h/3)
        p2=(us[i+1]-mu[i+1]*h/3,vs[i+1]-mv[i+1]*h/3)
        i>1 && append!(knots,[ts[i],ts[i],ts[i]])
        i==1 && append!(knots,[ts[1],ts[1],ts[1],ts[1]])
        push!(cps,p0); push!(cps,p1); push!(cps,p2)
        i==n-1 && (push!(cps,p3);
                   append!(knots,[ts[end],ts[end],ts[end],ts[end]]))
    end
    return (knots,3,cps)
end

# Cubic Hermite interpolant through (ts[i], uvs[i]) with PRESCRIBED
# per-knot derivatives `duv[i]=(du/dt,dv/dt)` — a NaN entry falls back to
# the centred secant slope so callers can mark points where the exact
# tangent is unavailable (e.g. a vanishing level gradient). Exact
# tangents converge several orders faster than the estimated pchip
# slopes on a strongly curved trace.
function _hermite_bspline_2d(ts,uvs,duv)
    n=length(ts)
    us=[p[1] for p in uvs]; vs=[p[2] for p in uvs]
    function fallback(i)
        lo=i==1 ? 1 : i-1
        hi=i==n ? n : i+1
        h=ts[hi]-ts[lo]
        return h>0.0 ? ((us[hi]-us[lo])/h,(vs[hi]-vs[lo])/h) : (0.0,0.0)
    end
    mu=Vector{Float64}(undef,n); mv=Vector{Float64}(undef,n)
    for i in 1:n
        d=duv[i]
        if isnan(d[1]) || isnan(d[2])
            mu[i],mv[i]=fallback(i)
        else
            mu[i],mv[i]=d
        end
    end
    return _hermite_bspline_layout(ts,us,vs,mu,mv)
end

# The 3-D edge of a projected trim follows the lifted pcurve. Meshing the
# input chord would pull boundary nodes off the face. Keep its parameter
# interval and fit cubic Hermite spans, splitting first at pcurve knots.
function _trim_lift_curve(g,pc,t0,t1,caller)
    function sample(t)
        uv,d=_occ_pcurve_d1(pc,t)
        p,du,dv=_occ_surface_d1(g,uv...)
        return p,ntuple(i->du[i]*d[1]+dv[i]*d[2],3)
    end
    size=_trim_edge_size(first∘sample,t0,t1)
    a=sample(t0)
    controls=NTuple{3,Float64}[a[1]]
    knots=fill(t0,4)
    function span(lo,hi,left,right,depth)
        p,dp=left
        q,dq=right
        h=(hi-lo)/3
        b=ntuple(i->p[i]+h*dp[i],3)
        c=ntuple(i->q[i]-h*dq[i],3)
        tol=max(_trim_tolerance(size,p),_trim_tolerance(size,q))
        for f in (0.5,0.25,0.75)
            r=1-f
            fit=ntuple(i->r^3*p[i]+3r*f*(r*b[i]+f*c[i])+f^3*q[i],3)
            uv=_occ_pcurve_d0(pc,lo+f*(hi-lo))
            _b3dist(fit,_occ_surface_point(g,uv...))<=tol && continue
            mid=lo+0.5*(hi-lo)
            depth<18 && lo<mid<hi || throw(ArgumentError(
                "$caller: projected trim does not converge on the surface"))
            center=sample(mid)
            span(lo,mid,left,center,depth+1)
            span(mid,hi,center,right,depth+1)
            return
        end
        push!(controls,b,c,q)
        push!(knots,hi,hi,hi)
        return
    end
    lo=t0
    if hasproperty(pc,:spl2d)
        for hi in first(pc.spl2d)
            lo<hi<t1 || continue
            right=sample(hi)
            span(lo,hi,a,right,0)
            lo=hi
            a=right
        end
    end
    span(lo,t1,a,sample(t1),0)
    push!(knots,t1)
    curve=_ModelOCCNURBSCurve(:bspline,NURBS.NURBSCurve(3,knots,controls))
    return (occ=:copied_curve,curve=curve,t0=t0,t1=t1),size
end

# Publish the face and any projected boundary together. Other faces and
# callers can continue using the original wire and its unprojected curves.
function _trim_bind_face!(kernel,allocated,face,displaced,caller)
    if isempty(displaced)
        id=only(_model_occ_reserve_shapes(kernel,1,caller))
        _model_occ_bind_shape!(kernel,2,allocated,id,face)
        kernel.next_shape=id+UInt64(1)
        return allocated
    end
    g=face.geometry.geometry
    sw=_model_occ_sweep_setup((0.0,0.0,0.0),caller,kernel)
    function vertex(vid,size)
        source=kernel.shapes[vid].geometry
        tag=_model_occ_shape_tag(kernel,vid,caller)
        uv=g.vertex_uv[tag]
        p=_occ_surface_point(g,uv...)
        _b3dist(p,source.point)<=_trim_tolerance(size,p) && return vid
        id=_model_occ_sweep_id!(sw,kernel)
        vt=_model_occ_sweep_tag!(sw,kernel,0)
        _model_occ_sweep_bind!(sw,0,vt,id,
            _ModelOCCShape(0,merge(source,(point=p,)),UInt64[]))
        g.vertex_uv[vt]=uv
        return id
    end
    function edge(eid)
        source=kernel.shapes[eid]
        rec=source.geometry.geometry
        tag=_model_occ_shape_tag(kernel,eid,caller)
        entry=g.pcurves[tag]
        lifted,size=_trim_lift_curve(g,entry.fwd,rec.t0,rec.t1,caller)
        kids=UInt64[get!(() -> vertex(v,size),sw.vmap,v) for v in source.children]
        id=_model_occ_sweep_id!(sw,kernel)
        et=_model_occ_sweep_tag!(sw,kernel,1)
        _model_occ_sweep_bind!(sw,1,et,id,
            _ModelOCCShape(1,(kind=:tensor_bspline,geometry=lifted),kids))
        delete!(g.pcurves,tag)
        g.pcurves[et]=entry
        return id
    end
    wires=UInt64[]
    for wid in face.children
        uses=kernel.shapes[wid].geometry.uses
        if !any(u->first(u) in displaced,uses)
            push!(wires,wid)
            continue
        end
        mapped=Tuple{UInt64,Bool}[]
        for (eid,rev) in uses
            id=eid in displaced ? get!(() -> edge(eid),sw.emap,eid) : eid
            push!(mapped,(id,rev))
        end
        id=_model_occ_sweep_id!(sw,kernel)
        wt=_model_occ_sweep_tag!(sw,kernel,-1)
        _model_occ_sweep_bind!(sw,-1,wt,id,
            _ModelOCCShape(-1,(uses=mapped,),UInt64[first(e) for e in mapped]))
        push!(wires,id)
    end
    for (old,new) in sw.vmap
        old==new || delete!(g.vertex_uv,_model_occ_shape_tag(kernel,old,caller))
    end
    fid=_model_occ_sweep_id!(sw,kernel)
    for (dim,tag,id,shape) in sw.pending
        _model_occ_bind_shape!(kernel,dim,tag,id,shape)
    end
    _model_occ_bind_shape!(kernel,2,allocated,fid,_ModelOCCShape(2,face.geometry,wires))
    kernel.next_shape=sw.next_id
    return allocated
end

function _trim_wire_ids(kernel,wire_tags,caller)
    trim_wids=UInt64[]
    for raw in wire_tags
        wt=abs(_model_occ_requested_tag(raw,caller))
        wid=get(kernel.bindings,(-1,wt),nothing)
        wid===nothing && throw(ArgumentError("$caller: unknown OCC Wire[$wt]"))
        wid in trim_wids && throw(ArgumentError(
            "$caller: OCC Wire[$wt] listed twice"))
        isempty(kernel.shapes[wid].geometry.uses) && throw(ArgumentError(
            "$caller: OCC Wire[$wt] has no edges"))
        push!(trim_wids,wid)
    end
    return trim_wids
end

# A parametric wire lives in the XY plane of the support's (u,v) chart.
# Its exact line, conic or spline parameterization is also the edge parameter
# on the resulting face. A spatial wire instead needs closest-point projection.
const _TRIM_UV_PLANE=(center=(0.0,0.0,0.0),X=(1.0,0.0,0.0),Y=(0.0,1.0,0.0))

function _trim_on_surface!(m,allocated,wids,base,wire_3d,caller)
    kernel=m.occ_kernel
    g=base.geometry
    # The wire bounds a face of the base's surface (`BRep_Tool::Surface`):
    # a trimmed tensor base projects onto its whole patch, not into its box.
    tensor=g.occ in (:tensor_bspline,:tensor_bezier)
    tensor && (g=Base.structdiff(g,(uvb=nothing,)))
    pc=Dict{Int,NamedTuple}()
    vuv=Dict{Int,NTuple{2,Float64}}()
    displaced=Set{UInt64}()
    own=get(g,:pcurves,nothing)
    umin=vmin=Inf; umax=vmax=-Inf
    for wid in wids, (eid,_) in kernel.shapes[wid].geometry.uses
        etag=_model_occ_shape_tag(kernel,eid,caller)
        haskey(pc,etag) && continue
        edge=kernel.shapes[eid]
        eg=edge.geometry.geometry
        if !wire_3d
            push!(displaced,eid)
            pc[etag]=(fwd=_occ_brep_plane_pcurve(eg,_TRIM_UV_PLANE),rev=nothing)
        elseif own!==nothing && haskey(own,etag)
            pc[etag]=own[etag]
        else
            pc[etag]=(fwd=_trim_project_pcurve(m,kernel,g,eid,caller;displaced),rev=nothing)
        end
        if g.occ===:plane || tensor
            for pcurve in (pc[etag].fwd,pc[etag].rev)
                pcurve===nothing && continue
                lo,hi=_occ_pcurve_fillbndbox(pcurve,eg.t0,eg.t1)
                umin=min(umin,lo[1]); vmin=min(vmin,lo[2])
                umax=max(umax,hi[1]); vmax=max(vmax,hi[2])
            end
        end
        for vid in edge.children
            vtag=_model_occ_shape_tag(kernel,vid,caller)
            haskey(vuv,vtag) && continue
            pt=kernel.shapes[vid].geometry.point
            pr=wire_3d ? _trim_foot(g,pt) : pt
            pr===nothing && throw(ArgumentError(
                "$caller: trim wire vertex does not project onto the surface"))
            vuv[vtag]=(pr[1],pr[2])
        end
    end
    geometry=merge(g,(pcurves=pc,vertex_uv=vuv,trimmed=true))
    # `ShapeAnalysis::GetFaceUVBounds`, the box of the pcurves: a plane's
    # sampling domain, and a tensor face's parametrization bounds and the
    # box its projector searches (`OCCFace::_setup`).
    if g.occ===:plane || tensor
        geometry=merge(geometry,(uvb=([umin,vmin],[umax,vmax]),))
    end
    face=_ModelOCCShape(2,merge(base,(geometry=geometry,)),wids)
    return _trim_bind_face!(kernel,allocated,face,displaced,caller)
end

function _model_occ_trimmed_surface(m::GeoModel,tag,wire_tag,surface_tag;
                                    wire_3d=true,caller="OCC.addTrimmedSurface")
    kernel=m.occ_kernel
    requested=_model_occ_requested_tag(tag,caller)
    allocated=_model_occ_next_tag(kernel,2,requested,caller)
    haskey(kernel.bindings,(2,allocated)) && throw(ArgumentError(
        "$caller: OCC Surface[$allocated] already exists"))
    wire_3d isa Bool || throw(ArgumentError("$caller: wire_3d must be Bool"))
    wires=wire_tag isa Integer ? (wire_tag,) : wire_tag
    wids=_trim_wire_ids(kernel,wires,caller)
    isempty(wids) && throw(ArgumentError("$caller: a bounded trim requires a wire"))
    if surface_tag isa Integer && surface_tag>=0
        st=Int(surface_tag)
        fid=get(kernel.bindings,(2,st),nothing)
        fid===nothing && throw(ArgumentError(
            "$caller: unknown OCC Surface[$st]"))
        base=kernel.shapes[fid].geometry
        base.geometry.occ in (:cylinder,:sphere,:cone,:torus,:plane,
                       :tensor_bspline,:tensor_bezier) ||
            throw(ArgumentError(
                "$caller: Surface[$st] has no parametric OCC record"))
        return _trim_on_surface!(m,allocated,wids,base,wire_3d,caller)
    end
    shape_of=id->kernel.shapes[id]
    tag_of=id->_model_occ_shape_tag(kernel,id,caller)
    loops=[kernel.shapes[wid].geometry.uses for wid in wids]
    geometry=_model_occ_plane_face_geometry(shape_of,tag_of,loops,caller)
    shape=_ModelOCCShape(2,(kind=:plane,geometry=geometry),wids)
    return _trim_bind_face!(kernel,allocated,shape,(),caller)
end

# Bind a closed wire from a precomputed `uses` list — same storage as
# `_model_occ_add_wire!` but the caller already knows each edge's `rev`
# flag (shared-edge assemblies where forced-forward chaining cannot
# traverse the loop).
function _occ_wire_from_uses!(m::GeoModel,uses,caller)
    kernel=m.occ_kernel
    allocated=_model_occ_next_tag(kernel,-1,-1,caller)
    shape=_ModelOCCShape(-1,(uses=uses,),UInt64[id for (id,_) in uses])
    id=only(_model_occ_reserve_shapes(kernel,1,caller))
    _model_occ_bind_shape!(kernel,-1,allocated,id,shape)
    kernel.next_shape=id+UInt64(1)
    return allocated
end

# ── `addThickSolid` ───────────────────────────────────────────────────────────
#
# `BRepOffsetAPI_MakeThickSolid::MakeThickSolidByJoin` (GeomAbs_Arc joins,
# as Gmsh calls it) on convex planar-faced solids, built directly as
# boundary shells from the half-space bodies:
#
#   no face excluded  the offset solid itself (Gmsh 4.15.2: a 2-box offset
#                     by −0.2 is the 1.6-box, 4.096)
#   offset < 0        outer wall = original kept faces, inner wall =
#                     offset-body faces wound CW about n̂ (wall outward =
#                     −n̂), rim = original excluded wire + offset-body
#                     polygon as hole
#
# An outward offset opens every convex edge and corner of the kept faces,
# which the arc joins close with cylinders and spheres (an open 2-box offset
# by +0.2 is 4.51941 in Gmsh, not the sharp walls' 4.672; with no face
# excluded Gmsh's rounded solid comes out inside-out, −13.5875): refused.
# Curved faces reject loudly too (analytic curved offsets remain with the
# 3-D fillet backlog). The offset solid's points, faces and shells bind
# before `add_volume` can refuse the requested tag.
_model_occ_thick_solid(m::GeoModel,args...;kwargs...)=_model_occ_transaction(
    ()->_model_occ_thick_solid_build(m,args...;kwargs...),m)

function _model_occ_thick_solid_build(m::GeoModel,tag,volume_tag,exclude_tags,
                                offset;caller="OCC.addThickSolid")
    kernel=m.occ_kernel
    # Gmsh refuses a bound tag ≥ 0 before building; `_multiBind` allocates
    # for any tag ≤ 0.
    requested=_model_occ_requested_tag(tag,caller)
    requested>=0 && haskey(kernel.bindings,(3,requested)) && throw(
        ArgumentError("$caller: OCC Volume[$requested] already exists"))
    requested==0 && (requested=-1)
    vt=abs(_model_occ_requested_tag(volume_tag,caller))
    vid=get(kernel.bindings,(3,vt),nothing)
    vid===nothing && throw(ArgumentError("$caller: unknown OCC Volume[$vt]"))
    offset==0.0 && throw(ArgumentError("$caller: offset must be non-zero"))
    excl=Set(abs(_model_occ_requested_tag(t,caller)) for t in exclude_tags)
    # Per-face-use outward planes n̂·x ≤ b. Plane duplicates (two uses of
    # the same face tag can only appear once in a closed shell, so fuses
    # of distinct faces sharing a plane stay separate entries) keep the
    # full face-use bookkeeping for shell reuse.
    planes=NTuple{3,Float64}[]; bs=Float64[]; kept=Bool[]
    fuses=Tuple{UInt64,Bool}[]; ftags=Int[]
    in_volume=Set{Int}()
    for shell_id in kernel.shapes[vid].children
        for (fid,rev) in kernel.shapes[shell_id].geometry.uses
            fg=kernel.shapes[fid].geometry
            get(fg.geometry,:occ,nothing)!==:plane && throw(ArgumentError(
                "$caller: addThickSolid needs planar faces (got occ=" *
                "$(get(fg.geometry,:occ,nothing)))"))
            ftag=_model_occ_shape_tag(kernel,fid,caller)
            push!(in_volume,ftag)
            σ=rev ? -1.0 : 1.0
            n=_occ3_scale(fg.geometry.axis,σ)
            n=_occ3_scale(n,1.0/_occ_modulus(n))
            push!(planes,n); push!(bs,_dot3(n,fg.geometry.center))
            push!(kept,!(ftag in excl))
            push!(fuses,(fid,rev)); push!(ftags,ftag)
        end
    end
    for t in excl
        t in in_volume || throw(ArgumentError(
            "$caller: Surface[$t] is not a face of Volume[$vt]"))
    end
    offset>0 && throw(ArgumentError(
        "$caller: an outward offset rounds the convex edges and corners of " *
        "the kept faces (MakeThickSolidByJoin's arc joins: cylinders and " *
        "spheres), which is not implemented"))
    # Offset half-spaces: kept planes shift outward by `offset`; excluded
    # planes stay and bound the opening.
    bb=Float64[kept[i] ? bs[i]+offset : bs[i] for i in eachindex(bs)]
    P=length(planes)
    P<4 && throw(ArgumentError("$caller: offset body degenerates"))
    # Orientation sanity: the claimed-original halfspace body must be
    # non-empty — a flipped face normal empties or inverts it.
    # Boolean-produced shells store faces inside-out wholesale
    # (rev+reversed bookkeeping), so a fully empty body retries once
    # with every plane flipped.
    orig_verts=_occ_halfspace_verts(planes,bs)
    flipped=false
    if isempty(orig_verts)
        planes=[(.-n) for n in planes]; bs=(.-bs)
        bb=Float64[kept[i] ? bs[i]+offset : bs[i] for i in eachindex(bs)]
        orig_verts=_occ_halfspace_verts(planes,bs)
        flipped=true
    end
    isempty(orig_verts) && throw(ArgumentError(
        "$caller: Volume[$vt] is not oriented outward"))
    # Offset-body vertices: triple intersections inside every shifted
    # half-space, deduplicated within Confusion (4+ planes can share a
    # corner).
    verts=_occ_halfspace_verts(planes,bb)
    isempty(verts) && throw(ArgumentError(
        "$caller: offset produces an empty body"))
    # Halfspace-intersection offsets are exact only for convex bodies —
    # a nonconvex input leaves phantom corners in the halfspace body.
    # Reject any enumerated corner that is not a real vertex of the
    # source solid (collected from its wire endpoints).
    realv=NTuple{3,Float64}[]
    for (fid,_) in fuses
        for wid in kernel.shapes[fid].children
            for (eid,_) in kernel.shapes[wid].geometry.uses
                for vid2 in kernel.shapes[eid].children
                    push!(realv,kernel.shapes[vid2].geometry.point)
                end
            end
        end
    end
    for x in orig_verts
        any(v->_model_occ_vertices_coincide(v,x),realv) || throw(
            ArgumentError("$caller: needs a convex planar solid — " *
                          "nonconvex offsets are not supported"))
    end
    for x in verts, q in 1:P
        _dot3(planes[q],x)>bs[q]+1e-6 && throw(ArgumentError(
            "$caller: Volume[$vt] is not oriented outward"))
    end
    # No face excluded: the thick solid is the offset solid itself.
    if isempty(excl)
        shell=_occ_solid_from_planes!(m,planes,bb,verts,caller)
        return _model_occ_add_volume!(m,[shell];tag=requested,autofix=false)
    end
    # Per-plane polygon (member vertices sorted CCW about n̂); shared
    # points/lines publish once so every curve lands on two surfaces.
    ptags=[_model_occ_add_point!(m,x[1],x[2],x[3]) for x in verts]
    edge_of=Dict{NTuple{2,Int},Tuple{UInt64,Int}}()  # (a,b)→(line id, stored stop vert)
    polygon(i)=begin
        on=Int[]
        for (vi,x) in enumerate(verts)
            abs(_dot3(planes[i],x)-bb[i])<1e-7 && push!(on,vi)
        end
        length(on)<3 && return on
        n=planes[i]
        ax=abs(n[1])<0.9 ? (1.0,0.0,0.0) : (0.0,1.0,0.0)
        e1=_occ3_scale(_occ_cross(n,ax),1.0)
        e1=_occ3_scale(e1,1.0/_occ_modulus(e1))
        e2=_occ_cross(n,e1)
        c=_occ3_scale(reduce(_occ3_add,(verts[v] for v in on)),
                      1.0/length(on))
        sort!(on,by=v->atan(
            _dot3(_occ3_sub(verts[v],c),e2),
            _dot3(_occ3_sub(verts[v],c),e1)))
        on
    end
    function poly_wire(on,flip)   # CCW-about-n̂ `on`; flip winds it CW
        uses=Tuple{UInt64,Bool}[]
        K=length(on)
        for j in 1:K
            a,b=on[j],on[mod1(j+1,K)]
            key=a<b ? (a,b) : (b,a)
            eu=get(edge_of,key,nothing)
            if eu===nothing
                et=_model_occ_add_line!(m,ptags[a],ptags[b])
                eu=(kernel.bindings[(1,et)],b)   # stored stop = verts[b]
                edge_of[key]=eu
            end
            # traversal must END at verts[b]; rev when the stored stop is
            # the other end. `flip` reverses both order and orientation.
            rev=eu[2]!=b
            push!(uses,flip ? (eu[1],!rev) : (eu[1],rev))
        end
        flip && (uses=reverse(uses))
        _occ_wire_from_uses!(m,uses,caller)
    end
    polys=[polygon(i) for i in 1:P]
    # Winding rule: outer-wall/rim outer wires run CCW about n̂, cavity
    # walls CW — all of it mirrored when the input read inside-out (the
    # result then carries the same convention as its source).
    sgn=flipped ? -1 : 1
    cw(role)=role*sgn<0
    off_face=Dict{Int,Int}()        # plane index -> new face tag
    for i in 1:P
        length(polys[i])<3 && continue
        kept[i] || continue
        w=poly_wire(polys[i],cw(-1))
        off_face[i]=_model_occ_add_plane_surface!(m,[w])
    end
    # Rim faces on excluded planes: the reused original outer wire and the
    # offset-body polygon as its hole. The plane takes its axis from the
    # reused wire, which winds about the excluded face's own record axis:
    # when that face's use was reversed (a box's x-min face) the rim axis
    # points into the wall, so the rim is reversed to face sgn·n̂ like the
    # rest of the shell (unreversed, an open 2x3x4 box offset by -0.25
    # measured 4.35417 for Gmsh's 8.6875).
    rim_face=Tuple{Int,Int}[]
    for i in 1:P
        kept[i] && continue
        fid,_=fuses[i]
        outer0=kernel.shapes[fid].children[1]          # original outer wire
        length(polys[i])>=3 || throw(ArgumentError(
            "$caller: excluded Surface[$(ftags[i])] does not meet " *
            "the offset body"))
        # hole wound opposite the (reused) original outer wire — CW about
        # n̂ normally, CCW when the source read inside-out
        w=poly_wire(polys[i],!flipped)
        ft=_model_occ_add_plane_surface!(m,
            [_model_occ_shape_tag(kernel,outer0,caller),w])
        rid=kernel.bindings[(2,ft)]; rim=kernel.shapes[rid]
        if _dot3(rim.geometry.geometry.axis,_occ3_scale(planes[i],sgn))<0
            kernel.shapes[rid]=_ModelOCCShape(2,merge(rim.geometry,
                (geometry=merge(rim.geometry.geometry,(reversed=true,)),)),
                rim.children)
        end
        push!(rim_face,(i,ft))
    end
    # Shell assembly: the kept original faces, the offset faces (axis
    # already −n̂) and the rims form one shell. `add_surface_loop` bakes
    # rev=false, so the uses are bound directly.
    shell_uses=Tuple{UInt64,Bool}[]
    for i in 1:P
        kept[i] && push!(shell_uses,fuses[i])
    end
    for (_,ft) in off_face
        push!(shell_uses,(kernel.bindings[(2,ft)],false))
    end
    for (_,ft) in rim_face
        rid=kernel.bindings[(2,ft)]
        push!(shell_uses,(rid,get(kernel.shapes[rid].geometry.geometry,
                                  :reversed,false)))
    end
    length(shell_uses)<4 && throw(ArgumentError(
        "$caller: thick shell has too few faces"))
    shell_tags=Int[_occ_shell_from_uses!(m,shell_uses,caller)]
    _model_occ_add_volume!(m,shell_tags;tag=requested,autofix=false)
end

# Vertices of a half-space intersection {x : n̂ᵢ·x ≤ bᵢ} — triple-plane
# intersections kept inside every half-space, deduplicated within
# Confusion.
function _occ_halfspace_verts(planes,bs)
    P=length(planes)
    verts=NTuple{3,Float64}[]
    for i in 1:P-2, j in i+1:P-1, k in j+1:P
        n1,n2,n3=planes[i],planes[j],planes[k]
        d=_dot3(n1,_occ_cross(n2,n3))
        abs(d)<1e-14 && continue
        x=_occ3_scale(
            _occ3_add(_occ3_add(
                _occ3_scale(_occ_cross(n2,n3),bs[i]),
                _occ3_scale(_occ_cross(n3,n1),bs[j])),
                _occ3_scale(_occ_cross(n1,n2),bs[k])),
            1.0/d)
        all(isfinite,x) || continue
        all(_dot3(planes[q],x)<=bs[q]+1e-7 for q in 1:P) || continue
        any(v->_occ_modulus(_occ3_sub(v,x))<=1e-7,verts) && continue
        push!(verts,(x[1],x[2],x[3]))
    end
    return verts
end

# ── `defeature` ───────────────────────────────────────────────────────────────
#
# `BRepAlgoAPI_Defeature`: remove the listed faces of a planar-faced
# solid and refill the gap — the classic use is dropping a boss or
# pocket's faces so the surrounding face planes close over it. The
# defeatured body is the half-space intersection of the *kept* faces'
# outward planes: exact whenever that result is convex (boss-on-box →
# the plain box; the pocket case likewise). Newly intersected corners
# are published through the same shared-edge path `addThickSolid` uses;
# kept faces are re-bound fresh from their polygons (half-space
# membership can grow their extent past the original wire), numbered
# after the source volume is released, and the healed solid takes the
# next free volume tag. The transaction restores the source volume when
# the kept planes close no solid.
_model_occ_defeature(m::GeoModel,args...;kwargs...)=_model_occ_transaction(
    ()->_model_occ_defeature_build(m,args...;kwargs...),m)

function _model_occ_defeature_build(m::GeoModel,volume_tag,remove_tags;
                              caller="OCC.defeature")
    kernel=m.occ_kernel
    vt=abs(_model_occ_requested_tag(volume_tag,caller))
    vid=get(kernel.bindings,(3,vt),nothing)
    vid===nothing && throw(ArgumentError("$caller: unknown OCC Volume[$vt]"))
    rem=Set(abs(_model_occ_requested_tag(t,caller)) for t in remove_tags)
    isempty(rem) && throw(ArgumentError(
        "$caller: no faces given to remove"))
    planes=NTuple{3,Float64}[]; bs=Float64[]; in_volume=Set{Int}()
    for shell_id in kernel.shapes[vid].children
        for (fid,rev) in kernel.shapes[shell_id].geometry.uses
            fg=kernel.shapes[fid].geometry
            get(fg.geometry,:occ,nothing)!==:plane && throw(ArgumentError(
                "$caller: defeature needs planar faces (got occ=" *
                "$(get(fg.geometry,:occ,nothing)))"))
            ftag=_model_occ_shape_tag(kernel,fid,caller)
            push!(in_volume,ftag)
            ftag in rem && continue
            σ=rev ? -1.0 : 1.0
            n=_occ3_scale(fg.geometry.axis,σ)
            n=_occ3_scale(n,1.0/_occ_modulus(n))
            push!(planes,n); push!(bs,_dot3(n,fg.geometry.center))
        end
    end
    for t in rem
        t in in_volume || throw(ArgumentError(
            "$caller: Surface[$t] is not a face of Volume[$vt]"))
    end
    P=length(planes)
    P<4 && throw(ArgumentError(
        "$caller: removing $(length(rem)) faces leaves no closed body"))
    verts=_occ_halfspace_verts(planes,bs)
    if isempty(verts)
        # Boolean-produced shells store faces inside-out (rev+reversed
        # bookkeeping): retry with every plane flipped.
        planes=[(.-n) for n in planes]; bs=(.-bs)
        verts=_occ_halfspace_verts(planes,bs)
        isempty(verts) && throw(ArgumentError(
            "$caller: kept faces bound an empty body"))
    end
    # `OCC_Internals::defeature` unbinds the volume with its sub-shapes
    # (removeVolume) before `_multiBind` binds the healed solid above the
    # maxima that remain: Gmsh 4.15.2 numbers a healed box 1-6 in faces and,
    # next to a second box, makes it Volume 3. Shapes another bound shape
    # still uses keep their tags.
    old_ids=UInt64[vid]
    stack=copy(kernel.shapes[vid].children)
    while !isempty(stack)
        x=pop!(stack); x in old_ids && continue
        push!(old_ids,x); append!(stack,kernel.shapes[x].children)
        hasproperty(kernel.shapes[x].geometry,:uses) &&
            append!(stack,(u for (u,_) in
                           kernel.shapes[x].geometry.uses))
    end
    _occ_unbind_orphans!(kernel,Set(old_ids))
    _occ_invalidate_volume_tables!(m,vt)
    shell=_occ_solid_from_planes!(m,planes,bs,verts,caller)
    return _model_occ_add_volume!(m,[shell];autofix=false)
end

# A volume whose shell was rebuilt in place keeps its kernel binding
# but its imported model records — the `m.volumes` surface-loop list
# plus any primitive or Boolean encodings — still describe the
# pre-rebuild boundary.  Drop them so the next `synchronize`
# re-imports the actual shell instead of serving stale topology to
# `get_boundary` or the analytic mesh paths.
function _occ_invalidate_volume_tables!(m::GeoModel,tag::Int)
    delete!(m.volumes,tag)
    for tab in (m.cylinders,m.spheres,m.cones,m.box_extents,
                m.booleans)
        delete!(tab,tag)
    end
    return nothing
end

# Unbind entities in `dead` that nothing outside `dead` references —
# safe post-rebind cleanup for consumed sub-shapes.
function _occ_unbind_orphans!(kernel,dead::Set{UInt64})
    referenced=Set{UInt64}()
    for (sid,sh) in kernel.shapes
        sid in dead && continue
        union!(referenced,sh.children)
        hasproperty(sh.geometry,:uses) &&
            union!(referenced,(u for (u,_) in sh.geometry.uses))
    end
    # A dead-listed shape still referenced by a survivor (e.g. a wire
    # shared with a face that was not rebuilt) keeps protecting its
    # own references — propagate to a fixpoint.
    grown=true
    while grown
        grown=false
        for sid in intersect(dead,referenced)
            sh=kernel.shapes[sid]
            for x in sh.children
                x in referenced || (push!(referenced,x); grown=true)
            end
            hasproperty(sh.geometry,:uses) && for (u,_) in sh.geometry.uses
                u in referenced || (push!(referenced,u); grown=true)
            end
        end
    end
    for id in dead
        id in referenced && continue
        entry=get(kernel.shape_tags,id,nothing)
        entry===nothing && continue
        _model_occ_entity_map_unbind!(
            kernel.entity_maps[first(entry)+3],last(entry))
        delete!(kernel.bindings,entry);delete!(kernel.shape_tags,id)
        push!(kernel.removed,entry)
    end
    # Gmsh's `_unbind` recomputes the highest tag of each dimension, so a
    # later shape reuses released tags.
    for d in -2:3
        kernel.maxima[d+3]=maximum((t for (dd,t) in keys(kernel.bindings)
                                    if dd==d);init=0)
    end
    kernel.changed=true
    return nothing
end

# `_fillet` unbinds the volume with its sub-shapes and `_multiBind`s the
# result: every face, curve and point of the new solid takes a fresh tag
# above the highest one left, in the order `_bind` meets them (faces in shell
# order, each face's edges, each edge's vertices). Shapes another bound
# shape still uses keep their tags. Face pcurve and vertex tables are
# re-keyed; the old tags go to `removed` so the next synchronize replaces
# the model's records.
function _occ_retag_result!(kernel,vid,caller;order=nothing)
    # the solid itself takes the next free volume tag as well
    vt=kernel.shape_tags[vid][2]
    _model_occ_entity_map_unbind!(kernel.entity_maps[6],vt)
    delete!(kernel.bindings,(3,vt)); delete!(kernel.shape_tags,vid)
    push!(kernel.removed,(3,vt))
    nvt=maximum((t for (d,t) in keys(kernel.bindings) if d==3);init=0)+1
    kernel.maxima[6]=nvt-1
    _model_occ_bind_shape!(kernel,3,nvt,vid,kernel.shapes[vid])
    closure=_model_occ_closure(kernel,UInt64[vid])
    inside=Set(closure)
    # `order` (faces, edges and vertices as `TopExp_Explorer` meets them)
    # replaces the closure's order where the builder's is known
    order=order===nothing ? closure :
        vcat(order,UInt64[x for x in closure if !(x in order)])
    used_outside=Set{UInt64}()
    for ((d,_),id) in kernel.bindings
        id in inside && continue
        for x in _model_occ_closure(kernel,UInt64[id])
            push!(used_outside,x)
        end
    end
    keep(id)=id!=vid && haskey(kernel.shape_tags,id) && !(id in used_outside)
    tagmap=Dict{Int,Int}(); tagmap0=Dict{Int,Int}()
    for d in (2,1,0)
        moved=_occ_rebind_in_order!(kernel,d,UInt64[id for id in order
            if kernel.shapes[id].dimension==d && keep(id)])
        d==1 && (tagmap=moved); d==0 && (tagmap0=moved)
    end
    # its shells and wires as well, as `_bind` meets them: the solid's
    # shells, then each face's wires in face order (a box fillet's next
    # curve loop was 12 where Gmsh gives 8)
    _occ_rebind_in_order!(kernel,-2,UInt64[s for s in kernel.shapes[vid].children
                                           if keep(s)])
    _occ_rebind_in_order!(kernel,-1,_occ_face_wires(kernel,UInt64[id for id in order
        if kernel.shapes[id].dimension==2],keep))
    faces=Dict{UInt64,_ModelOCCShape}(id=>kernel.shapes[id] for id in closure
        if kernel.shapes[id].dimension in (1,2))
    _model_occ_rekey_pcurves!(kernel,faces,tagmap;tagmap0)
    kernel.changed=true
    return nvt
end

# Release the tags of `shapes` (all of dimension `d`) and bind the shapes
# again in that order above the highest tag of that dimension left (Gmsh's
# `_bind` after `_unbind`). Returns old tag => new tag.
function _occ_rebind_in_order!(kernel,d,shapes)
    moved=Dict{Int,Int}()
    isempty(shapes) && return moved
    olds=Int[kernel.shape_tags[id][2] for id in shapes]
    for (id,t) in zip(shapes,olds)
        _model_occ_entity_map_unbind!(kernel.entity_maps[d+3],t)
        delete!(kernel.bindings,(d,t)); delete!(kernel.shape_tags,id)
        push!(kernel.removed,(d,t))
        d==0 && delete!(kernel.mirrored_points,t)
    end
    base=maximum((t for (dd,t) in keys(kernel.bindings) if dd==d);init=0)
    kernel.maxima[d+3]=base
    for (i,(id,t)) in enumerate(zip(shapes,olds))
        _model_occ_bind_shape!(kernel,d,base+i,id,kernel.shapes[id])
        moved[t]=base+i
    end
    return moved
end

# The wires of `faces`, in face order, that `keep` accepts (each once).
function _occ_face_wires(kernel,faces,keep)
    out=UInt64[]
    for f in faces, w in kernel.shapes[f].children
        kernel.shapes[w].dimension==-1 && keep(w) && !(w in out) && push!(out,w)
    end
    return out
end

# Build a closed solid from an outward half-space set: per-plane
# polygons of the enumerated body vertices, shared point/line
# entities, one shell. Returns the surface-loop tag.
function _occ_solid_from_planes!(m::GeoModel,planes,bs,verts,caller)
    kernel=m.occ_kernel
    ptags=[_model_occ_add_point!(m,x[1],x[2],x[3]) for x in verts]
    edge_of=Dict{NTuple{2,Int},Tuple{UInt64,Int}}()
    face_tags=Int[]
    for i in eachindex(planes)
        on=Int[]
        for (vi,x) in enumerate(verts)
            abs(_dot3(planes[i],x)-bs[i])<1e-7 && push!(on,vi)
        end
        length(on)<3 && continue
        n=planes[i]
        ax=abs(n[1])<0.9 ? (1.0,0.0,0.0) : (0.0,1.0,0.0)
        e1=_occ3_scale(_occ_cross(n,ax),1.0)
        e1=_occ3_scale(e1,1.0/_occ_modulus(e1))
        e2=_occ_cross(n,e1)
        c=_occ3_scale(reduce(_occ3_add,(verts[v] for v in on)),
                      1.0/length(on))
        sort!(on,by=v->atan(
            _dot3(_occ3_sub(verts[v],c),e2),
            _dot3(_occ3_sub(verts[v],c),e1)))
        uses=Tuple{UInt64,Bool}[]
        for j in eachindex(on)
            a,b=on[j],on[mod1(j+1,length(on))]
            key=a<b ? (a,b) : (b,a)
            eu=get(edge_of,key,nothing)
            if eu===nothing
                et=_model_occ_add_line!(m,ptags[a],ptags[b])
                eu=(kernel.bindings[(1,et)],b)
                edge_of[key]=eu
            end
            push!(uses,(eu[1],eu[2]!=b))
        end
        w=_occ_wire_from_uses!(m,uses,caller)
        push!(face_tags,_model_occ_add_plane_surface!(m,[w]))
    end
    length(face_tags)<4 && throw(ArgumentError(
        "$caller: kept faces do not close a solid"))
    return _model_occ_add_surface_loop!(m,face_tags;autofix=false)
end

# Bind a surface loop from precomputed `(face id, rev)` uses — parallel to
# `_model_occ_add_surface_loop!` for shells whose member faces need
# explicit orientation flags (cavity walls reusing source faces).
function _occ_shell_from_uses!(m::GeoModel,uses,caller)
    kernel=m.occ_kernel
    allocated=_model_occ_next_tag(kernel,-2,-1,caller)
    shape=_ModelOCCShape(-2,(uses=uses,),UInt64[id for (id,_) in uses])
    id=only(_model_occ_reserve_shapes(kernel,1,caller))
    _model_occ_bind_shape!(kernel,-2,allocated,id,shape)
    kernel.next_shape=id+UInt64(1)
    return allocated
end

# ── `chamfer` ─────────────────────────────────────────────────────────────────
#
# `BRepFilletAPI_MakeChamfer` on planar-faced solids: each chamfered
# edge contributes one new half-space — the plane through the lines
# parallel to the edge at distances d1/d2 inside its two adjacent
# faces — so the chamfered body is exactly the original half-space
# intersection plus those planes (same enumeration as `defeature`).
# The plane must clip only the edge's corner region: its midpoint is
# forced onto the removed side, and any *other* original vertex on the
# removed side means the chamfer overruns a neighboring corner — a
# loud rejection like upstream's "chamfer could not be computed".
# Indices of the first occurrence of each curve tag (sign ignored).
function _occ_first_occurrences(curve_tags,caller)
    keep=Int[]; seen=Set{Int}()
    for (i,t) in enumerate(curve_tags)
        k=abs(_model_occ_requested_tag(t,caller))
        k in seen && continue
        push!(seen,k); push!(keep,i)
    end
    return keep
end

# `OCC_Internals::_fillet` blends one compound of every listed volume: each
# curve goes to the volume that owns it, and a curve of no listed volume is
# ignored (`BRepFilletAPI_MakeFillet::Add` does nothing for an edge outside
# the shape). Returns the volume tags and ids in request order and, per
# volume, the indices of its curves in `curve_tags`. A volume listed twice,
# an edge of two listed volumes (Gmsh: "ChFi3d_Builder:only 2 faces") and a
# request without an edge of any listed volume are refused.
function _occ_blend_groups(kernel,volume_tags,curve_tags,caller)
    vts=Int[]; vids=UInt64[]
    for t in volume_tags
        vt=abs(_model_occ_requested_tag(t,caller))
        vid=get(kernel.bindings,(3,vt),nothing)
        vid===nothing && throw(ArgumentError(
            "$caller: unknown OCC Volume[$vt]"))
        vid in vids && throw(ArgumentError(
            "$caller: Volume[$vt] is listed twice"))
        push!(vts,vt); push!(vids,vid)
    end
    owner=Dict{UInt64,Int}(); shared=Set{UInt64}()
    for (k,vid) in enumerate(vids), sh in kernel.shapes[vid].children
        g=kernel.shapes[sh].geometry
        hasproperty(g,:uses) || continue
        for (fid,_) in g.uses, wid in kernel.shapes[fid].children
            wg=kernel.shapes[wid].geometry
            hasproperty(wg,:uses) || continue
            for (u,_) in wg.uses
                get!(owner,u,k)==k || push!(shared,u)
            end
        end
    end
    groups=[Int[] for _ in vids]
    foreign=0
    for (i,ct) in enumerate(curve_tags)
        et=abs(_model_occ_requested_tag(ct,caller))
        eid=get(kernel.bindings,(1,et),nothing)
        eid===nothing && throw(ArgumentError(
            "$caller: unknown OCC Curve[$et]"))
        eid in shared && throw(ArgumentError(
            "$caller: Curve[$et] is an edge of more than one listed " *
            "volume — a blend needs an edge of two faces only"))
        k=get(owner,eid,0)
        k==0 ? (foreign==0 && (foreign=et)) : push!(groups[k],i)
    end
    all(isempty,groups) && throw(ArgumentError(foreign==0 ?
        "$caller: no valid edges (no curve given)" :
        "$caller: Curve[$foreign] is not an edge shared by two faces of " *
        "the listed volumes — no suitable edges for chamfer or fillet"))
    return vts,vids,groups
end

# Number the blended compound as `_multiBind` meets its solids: `_fillet`
# released every listed volume first; the blended solids come in the order
# of their first blended edge (`firsts`), the untouched ones after them in
# request order, each with its own explorer order (`orders`; nothing keeps
# the closure order). A single volume takes the shared one-solid path.
function _occ_blend_retag!(m::GeoModel,kernel,vts,vids,firsts,orders,caller)
    if length(vids)==1
        return [(3,_occ_retag_result!(kernel,vids[1],caller;
                                      order=orders[1]))]
    end
    for vt in vts
        _occ_invalidate_volume_tables!(m,vt)
    end
    seq=sortperm(collect(eachindex(vids)),
                 by=i->firsts[i]==0 ? (1,i) : (0,firsts[i]))
    for i in seq
        firsts[i]==0 || continue
        rank=_model_occ_walk_rank(kernel,vids[i])
        orders[i]=sort!(collect(keys(rank)),by=x->rank[x])
    end
    return [(3,t) for t in _occ_retag_results!(kernel,vids[seq],orders[seq],
                                              caller)]
end

# `_occ_retag_result!` for the solids of one compound result: the volume
# tags and the sub-shapes no other bound shape uses are released for all of
# them, then each solid in turn takes the next tags of every dimension (its
# faces, edges and vertices in `orders[k]`, then the rest of its closure).
function _occ_retag_results!(kernel,vids,orders,caller)
    for vid in vids
        vt=kernel.shape_tags[vid][2]
        _model_occ_entity_map_unbind!(kernel.entity_maps[6],vt)
        delete!(kernel.bindings,(3,vt)); delete!(kernel.shape_tags,vid)
        push!(kernel.removed,(3,vt))
    end
    closures=[_model_occ_closure(kernel,UInt64[vid]) for vid in vids]
    inside=Set{UInt64}()
    for c in closures
        union!(inside,c)
    end
    used_outside=Set{UInt64}()
    for ((d,_),id) in kernel.bindings
        id in inside && continue
        union!(used_outside,_model_occ_closure(kernel,UInt64[id]))
    end
    seqs=[o===nothing ? c : vcat(o,UInt64[x for x in c if !(x in o)])
          for (o,c) in zip(orders,closures)]
    keep(id)=!(id in vids) && haskey(kernel.shape_tags,id) && !(id in used_outside)
    tagmap=Dict{Int,Int}(); tagmap0=Dict{Int,Int}()
    for d in (2,1,0)
        shapes=UInt64[]; taken=Set{UInt64}()
        for seq in seqs, id in seq
            (id in taken || kernel.shapes[id].dimension!=d || !keep(id)) && continue
            push!(taken,id); push!(shapes,id)
        end
        moved=_occ_rebind_in_order!(kernel,d,shapes)
        d==1 && (tagmap=moved); d==0 && (tagmap0=moved)
    end
    # shells and wires, solid by solid as `_multiBind` binds them
    _occ_rebind_in_order!(kernel,-2,UInt64[s for vid in vids
        for s in kernel.shapes[vid].children if keep(s)])
    _occ_rebind_in_order!(kernel,-1,_occ_face_wires(kernel,UInt64[id for seq in seqs
        for id in seq if kernel.shapes[id].dimension==2],keep))
    nvt=maximum((t for (d,t) in keys(kernel.bindings) if d==3);init=0)
    kernel.maxima[6]=nvt
    tags=Int[]
    for (k,vid) in enumerate(vids)
        _model_occ_bind_shape!(kernel,3,nvt+k,vid,kernel.shapes[vid])
        push!(tags,nvt+k)
    end
    faces=Dict{UInt64,_ModelOCCShape}()
    for c in closures, id in c
        kernel.shapes[id].dimension in (1,2) && (faces[id]=kernel.shapes[id])
    end
    _model_occ_rekey_pcurves!(kernel,faces,tagmap;tagmap0)
    kernel.changed=true
    return tags
end

function _model_occ_chamfer(m::GeoModel,volume_tags,curve_tags,
                            distance1::Real,distance2::Real;
                            caller="OCC.chamfer")
    n=length(curve_tags)
    _model_occ_chamfer(m,volume_tags,curve_tags,fill(0,n),
                       repeat(Float64[distance1,distance2],n);caller)
end

# Gmsh's `chamfer(volumeTags, curveTags, surfaceTags, distances)`
# (`OCC_Internals::_fillet`, mode 1): one surface per curve, on which the
# first distance of the curve is measured; `distances` holds one value for
# every curve, one per curve, or a pair per curve (on the given surface,
# then on the other face of the edge). A surface tag 0 leaves the choice
# to the first face that uses the edge.
_model_occ_chamfer(m::GeoModel,volume_tags,curve_tags,
                   surface_tags::AbstractVector,distances::AbstractVector;
                   kwargs...)=_model_occ_transaction(
    ()->_model_occ_chamfer_build(m,volume_tags,curve_tags,surface_tags,
                                 distances;kwargs...),m)

function _model_occ_chamfer_build(m::GeoModel,volume_tags,curve_tags,
                            surface_tags::AbstractVector,
                            distances::AbstractVector;
                            caller="OCC.chamfer")
    kernel=m.occ_kernel
    ncurve=length(curve_tags)
    length(surface_tags)==ncurve || throw(ArgumentError(
        "$caller: Different number of curves and surfaces for chamfer"))
    nd=length(distances)
    (nd==1 || nd==ncurve || nd==2ncurve) || throw(ArgumentError(
        "$caller: distances must hold one value, one per curve or two " *
        "per curve"))
    dist=Float64[Float64(d) for d in distances]
    pairs=[nd==1 ? (dist[1],dist[1]) :
           nd==ncurve ? (dist[i],dist[i]) : (dist[2i-1],dist[2i])
           for i in 1:ncurve]
    # Each edge is chamfered once, with its first surface and distances
    # (Gmsh 4.15.2 ignores a repeat; a repeat added a duplicate face and a
    # solid larger than the box).
    keep=_occ_first_occurrences(curve_tags,caller)
    curve_tags=curve_tags[keep]; surface_tags=surface_tags[keep]
    pairs=pairs[keep]
    # Every volume is planned before any is rebuilt (the transaction
    # restores the model if a rebuild still refuses).
    vts,vids,groups=_occ_blend_groups(kernel,volume_tags,curve_tags,caller)
    plans=Any[]
    for (vt,vid,g) in zip(vts,vids,groups)
        push!(plans,isempty(g) ? nothing : _occ_chamfer_plan(kernel,vid,vt,
            curve_tags[g],surface_tags[g],pairs[g],caller))
    end
    orders=Any[]
    for p in plans
        push!(orders,p===nothing ? nothing : _occ_chamfer_apply!(m,kernel,p,caller))
    end
    firsts=Int[isempty(g) ? 0 : first(g) for g in groups]
    return _occ_blend_retag!(m,kernel,vts,vids,firsts,orders,caller)
end

# One volume's chamfer: its planes, the chamfer half-space of each of its
# edges (`pairs` holds the two distances of each), the corner planes and
# the vertices of the result. Reads the kernel only.
function _occ_chamfer_plan(kernel,vid,vt,curve_tags,surface_tags,pairs,caller)
    dist_of(i)=pairs[i]
    # Planes + edge→adjacent-face map. The half-space intersection is
    # exact for a convex planar solid, so every plane is oriented by
    # the solid's own vertices (all on its inner side) rather than by
    # face-use flags.
    planes=NTuple{3,Float64}[]; bs=Float64[]
    fnormals=Dict{UInt64,NTuple{3,Float64}}()
    edge_faces=Dict{UInt64,Vector{UInt64}}()
    corner_pts=NTuple{3,Float64}[]
    face_ids=UInt64[]
    for shell_id in kernel.shapes[vid].children
        for (fid,_) in kernel.shapes[shell_id].geometry.uses
            fg=kernel.shapes[fid].geometry
            get(fg.geometry,:occ,nothing)!==:plane &&
                throw(ArgumentError(
                    "$caller: chamfer needs planar faces (got " *
                    "occ=$(get(fg.geometry,:occ,nothing)))"))
            push!(face_ids,fid)
            for wid in kernel.shapes[fid].children
                wsh=kernel.shapes[wid]
                hasproperty(wsh.geometry,:uses) || continue
                for (u,_) in wsh.geometry.uses
                    push!(get!(edge_faces,u,UInt64[]),fid)
                    for c in kernel.shapes[u].children
                        push!(corner_pts,kernel.shapes[c].geometry.point)
                    end
                end
            end
        end
    end
    # Tolerances are relative to the solid's size: an absolute 1e-7 cut
    # nothing off a 1e-6 cube chamfered by 1e-7 (volume 1.0 for 0.995) and
    # broke its corners.
    c0=_occ3_scale(reduce(_occ3_add,corner_pts),1.0/length(corner_pts))
    L=maximum(x->_occ_modulus(_occ3_sub(x,c0)),corner_pts)
    tol=1e-7*L
    for fid in face_ids
        fg=kernel.shapes[fid].geometry.geometry
        n=_occ3_scale(fg.axis,1.0/_occ_modulus(fg.axis))
        b=_dot3(n,fg.center)
        hi=maximum(x->_dot3(n,x)-b,corner_pts)
        lo=minimum(x->_dot3(n,x)-b,corner_pts)
        if hi>tol
            lo< -tol && throw(ArgumentError(
                "$caller: chamfer needs a convex solid (Volume[$vt])"))
            n=(.-n); b=-b
        end
        fnormals[fid]=n
        push!(planes,n); push!(bs,b)
    end
    overs=_occ_chamfer_verts(planes,bs,L)
    isempty(overs) && throw(ArgumentError(
        "$caller: Volume[$vt] faces bound an empty body"))
    # Chamfer half-space per requested edge.
    nplanes=copy(planes); nbs=copy(bs)
    # chamfers at each vertex: (edge, its plane's index, its two faces)
    vchamfers=Dict{UInt64,Vector{Tuple{UInt64,Int,UInt64,UInt64}}}()
    for (ci,curve_tag) in enumerate(curve_tags)
        distance1,distance2=dist_of(ci)
        et=abs(_model_occ_requested_tag(curve_tag,caller))
        eid=get(kernel.bindings,(1,et),nothing)
        eid===nothing && throw(ArgumentError(
            "$caller: unknown OCC Curve[$et]"))
        fids=get(edge_faces,eid,nothing)
        (fids===nothing || length(fids)!=2) && throw(ArgumentError(
            "$caller: Curve[$et] is not an edge shared by two " *
            "faces of Volume[$vt]"))
        eg=kernel.shapes[eid].geometry.geometry
        get(eg,:occ,nothing)==:line || throw(ArgumentError(
            "$caller: chamfer edge must be a line " *
            "(Curve[$et] is occ=$(get(eg,:occ,nothing)))"))
        t=_occ3_scale(eg.dir,1.0/_occ_modulus(eg.dir))
        em=_occ3_add(eg.origin,
                     _occ3_scale(eg.dir,(eg.t0+eg.t1)/2))
        fA,fB=fids
        st=abs(Int(surface_tags[ci]))
        if st!=0
            sid=get(kernel.bindings,(2,st),nothing)
            (sid===nothing || !(sid in fids)) && throw(ArgumentError(
                "$caller: Surface[$st] is not a face of Curve[$et]"))
            sid==fB && ((fA,fB)=(fB,fA))
        end
        nA,nB=fnormals[fA],fnormals[fB]
        # In-face inward directions perpendicular to the edge.
        uA=_occ_cross(t,nA); uB=_occ_cross(t,nB)
        uA=_occ3_scale(uA,1.0/_occ_modulus(uA))
        uB=_occ3_scale(uB,1.0/_occ_modulus(uB))
        # inward along a face = away from the other (outward) face
        _dot3(uA,nB)>0 && (uA=(.-uA))
        _dot3(uB,nA)>0 && (uB=(.-uB))
        qA=_occ3_add(em,_occ3_scale(uA,distance1))
        qB=_occ3_add(em,_occ3_scale(uB,distance2))
        w=_occ3_sub(qB,qA)
        nc=_occ_cross(t,w)
        nl=_occ_modulus(nc)
        nl<=1e-9*_occ_modulus(w) && throw(ArgumentError(
            "$caller: degenerate chamfer on Curve[$et]"))
        nc=_occ3_scale(nc,1.0/nl)
        bc=_dot3(nc,qA)
        # Corner side must violate the kept half-space.
        _dot3(nc,em)>bc || (nc=(.-nc); bc=-bc)
        # No original vertex other than the edge's own endpoints
        # may cross the cut — else the chamfer overruns a corner.
        ends=[kernel.shapes[c].geometry.point
              for c in kernel.shapes[eid].children]
        for x in overs
            _dot3(nc,x)>bc+tol || continue
            any(e->_occ_modulus(_occ3_sub(e,x))<=tol,ends) &&
                continue
            throw(ArgumentError(
                "$caller: chamfer on Curve[$et] overruns a " *
                "neighboring corner of Volume[$vt]"))
        end
        push!(nplanes,nc); push!(nbs,bc)
        for c in kernel.shapes[eid].children
            push!(get!(vchamfers,c,Tuple{UInt64,Int,UInt64,UInt64}[]),
                  (eid,length(nplanes),fA,fB))
        end
    end
    face_plane=Dict{UInt64,Int}(f=>i for (i,f) in enumerate(face_ids))
    vert_degree=Dict{UInt64,Int}()
    for u in keys(edge_faces), c in unique(kernel.shapes[u].children)
        vert_degree[c]=get(vert_degree,c,0)+1
    end
    patches=_occ_chamfer_corners!(kernel,vchamfers,face_plane,vert_degree,
                                  nplanes,nbs,caller)
    verts=_occ_chamfer_verts(nplanes,nbs,L)
    isempty(verts) && throw(ArgumentError(
        "$caller: chamfer leaves an empty body"))
    snap=_occ_explorer_snapshot(kernel,vid)
    blended=UInt64[kernel.bindings[(1,abs(_model_occ_requested_tag(c,
        caller)))] for c in curve_tags]
    # The reference face determines the direction across the chamfer
    # even for equal setbacks. The two faces are in shell order here.
    for (edge, surface) in zip(blended, surface_tags)
        surface == 0 && continue
        sides = snap.efaces[edge]
        if sides[2] == kernel.bindings[(2, abs(Int(surface)))]
            reverse!(sides)
        end
    end
    return (vid=vid,vt=vt,nplanes=nplanes,nbs=nbs,verts=verts,snap=snap,
            blended=blended,patches=patches,tol=tol)
end

# `_occ_halfspace_verts` on the solid's own scale: the plane offsets are
# divided by the power of two S at or below the solid's size, so its 1e-7
# tolerances are relative to the solid while every vertex stays bitwise the
# one the unscaled enumeration gives (scaling by a power of two is exact; a
# shift to the centroid moved the vertices' last bits and changed meshes).
function _occ_chamfer_verts(planes,bs,L)
    S=ldexp(1.0,exponent(L))
    return NTuple{3,Float64}[_occ3_scale(y,S) for y in
                             _occ_halfspace_verts(planes,Float64[b/S for b in bs])]
end

# Rebuild one planned chamfer: the solid is replaced by the half-space
# intersection (with its bilinear corner patches); returns its explorer
# order for the numbering.
function _occ_chamfer_apply!(m::GeoModel,kernel,plan,caller)
    (; vid,vt,nplanes,nbs,verts,snap,blended,patches,tol)=plan
    # `_fillet` unbinds the volume with its sub-shapes before binding
    # the result (`removeVolume`), so the new faces, curves and points
    # take the lowest free tags as in Gmsh: the old sub-shapes nothing
    # else uses are released first.
    old_ids=UInt64[]
    stack=copy(kernel.shapes[vid].children)
    while !isempty(stack)
        x=pop!(stack); x in old_ids && continue
        push!(old_ids,x); append!(stack,kernel.shapes[x].children)
        hasproperty(kernel.shapes[x].geometry,:uses) &&
            append!(stack,(u for (u,_) in
                           kernel.shapes[x].geometry.uses))
    end
    kernel.shapes[vid]=_ModelOCCShape(3,(kind=:solid,),UInt64[])
    _occ_unbind_orphans!(kernel,Set(old_ids))
    shell=_occ_chamfer_solid!(m,nplanes,nbs,verts,patches,tol,caller)
    sid=kernel.bindings[(-2,shell)]
    kernel.shapes[vid]=_ModelOCCShape(3,(kind=:solid,),UInt64[sid])
    _occ_invalidate_volume_tables!(m,vt)
    kernel.changed=true
    return _occ_explorer_rebuild!(kernel,snap,vid,blended)
end

# The chamfered solid as a B-rep: one face per plane on the enumerated body
# vertices (each polygon counterclockwise about its outward normal, its
# edges shared), except that the four faces around each bilinear corner
# patch are cut back along its sides (a vertex beyond a side, on the corner
# side, leaves that face) and the patch closes the corner. `tol` is the
# on-plane and coincidence tolerance. Returns the shell tag.
function _occ_chamfer_solid!(m::GeoModel,planes,bs,verts,patches,tol,caller)
    kernel=m.occ_kernel
    pts=collect(NTuple{3,Float64},verts)
    on=[Int[] for _ in planes]
    for (i,n) in enumerate(planes), (k,x) in enumerate(pts)
        abs(_dot3(n,x)-bs[i])<=tol && push!(on[i],k)
    end
    function vertex!(x)
        for (k,y) in enumerate(pts)
            _occ_modulus(_occ3_sub(x,y))<=tol && return k
        end
        push!(pts,x)
        return length(pts)
    end
    drop=[Set{Int}() for _ in planes]
    quads=NTuple{4,Int}[]
    for pt in patches
        ks=(vertex!(pt.A),vertex!(pt.B),vertex!(pt.C),vertex!(pt.D))
        length(unique(ks))==4 || throw(ArgumentError(
            "$caller: degenerate chamfer corner patch"))
        push!(quads,ks)
        for (pl,i0,i1) in ((pt.fp,ks[1],ks[2]),(pt.cf,ks[2],ks[3]),
                           (pt.cp,ks[3],ks[4]),(pt.cd,ks[4],ks[1]))
            P=pts[i0]
            w=_occ_cross(planes[pl],_occ3_sub(pts[i1],P))
            _dot3(w,_occ3_sub(pt.pv,P))<0 && (w=_occ3_scale(w,-1.0))
            wl=_occ_modulus(w)
            for k in on[pl]
                (k==i0 || k==i1) && continue
                _dot3(w,_occ3_sub(pts[k],P))>tol*wl && push!(drop[pl],k)
            end
            i0 in on[pl] || push!(on[pl],i0)
            i1 in on[pl] || push!(on[pl],i1)
        end
    end
    polys=Vector{Int}[]
    for (i,n) in enumerate(planes)
        ks=Int[k for k in on[i] if !(k in drop[i])]
        if length(ks)<3
            push!(polys,Int[]); continue
        end
        ax=abs(n[1])<0.9 ? (1.0,0.0,0.0) : (0.0,1.0,0.0)
        e1=_occ_dir(_occ_cross(n,ax)); e2=_occ_cross(n,e1)
        c=_occ3_scale(reduce(_occ3_add,(pts[k] for k in ks)),1.0/length(ks))
        sort!(ks,by=k->atan(_dot3(_occ3_sub(pts[k],c),e2),
                            _dot3(_occ3_sub(pts[k],c),e1)))
        push!(polys,ks)
    end
    # every vertex left must close at least three faces
    nface=zeros(Int,length(pts))
    for ks in polys, k in ks
        nface[k]+=1
    end
    for q in quads, k in q
        nface[k]+=1
    end
    all(n->n==0 || n>=3,nface) || throw(ArgumentError(
        "$caller: chamfer corner patch does not close the solid"))
    # an edge below Precision::Confusion cannot be built (OpenCASCADE's
    # vertices coincide there; Gmsh crashes on such parts)
    for ks in polys, j in eachindex(ks)
        a=pts[ks[j]]; b=pts[ks[mod1(j+1,length(ks))]]
        _occ_modulus(_occ3_sub(a,b))>_OCC_CONFUSION || throw(ArgumentError(
            "$caller: the chamfer makes an edge shorter than " *
            "Precision::Confusion (1e-7) — scale the model up"))
    end
    ptags=Dict{Int,Int}()
    for k in eachindex(pts)
        nface[k]>0 && (ptags[k]=_model_occ_add_point!(m,pts[k]...))
    end
    ptag(k)=ptags[k]
    edge_of=Dict{NTuple{2,Int},Tuple{UInt64,Int}}()
    function use(a,b)
        key=a<b ? (a,b) : (b,a)
        eu=get!(edge_of,key) do
            et=_model_occ_add_line!(m,ptag(a),ptag(b))
            (kernel.bindings[(1,et)],b)
        end
        return (eu[1],eu[2]!=b)
    end
    shell_uses=Tuple{UInt64,Bool}[]
    for ks in polys
        isempty(ks) && continue
        uses=Tuple{UInt64,Bool}[use(ks[j],ks[mod1(j+1,length(ks))])
                                for j in eachindex(ks)]
        w=_occ_wire_from_uses!(m,uses,caller)
        ft=_model_occ_add_plane_surface!(m,[w])
        push!(shell_uses,(kernel.bindings[(2,ft)],false))
    end
    count(!isempty,polys)+length(quads)>=4 || throw(ArgumentError(
        "$caller: kept faces do not close a solid"))
    for (pt,(iA,iB,iC,iD)) in zip(patches,quads)
        A,B,C,D=pts[iA],pts[iB],pts[iC],pts[iD]
        ctrl=Matrix{NTuple{3,Float64}}(undef,2,2)
        ctrl[1,1]=A; ctrl[2,1]=B; ctrl[1,2]=D; ctrl[2,2]=C
        surf=NURBS.NURBSSurface(1,1,Float64[0,0,1,1],Float64[0,0,1,1],ctrl,
                                ones(Float64,2,2))
        pc=Dict{Int,NamedTuple}()
        wuses=Tuple{UInt64,Bool}[]
        # sides v=0 (A→B), u=1 (B→C), v=1 (D→C), u=0 (A→D): (u,v) is
        # affine in each line's own parameter
        for (a,b,P0,P1,fixed,val) in ((iA,iB,A,B,2,0.0),(iB,iC,B,C,1,1.0),
                                      (iC,iD,D,C,2,1.0),(iD,iA,A,D,1,0.0))
            eid,rv=use(a,b)
            push!(wuses,(eid,rv))
            g=kernel.shapes[eid].geometry.geometry
            dv=_occ3_sub(P1,P0); l2=_dot3(dv,dv)
            s0=_dot3(_occ3_sub(g.origin,P0),dv)/l2
            ds=_dot3(g.dir,dv)/l2
            pc[_model_occ_shape_tag(kernel,eid,caller)]=(fwd=(lin2d=
                fixed==2 ? ((s0,val),(ds,0.0)) : ((val,s0),(0.0,ds)),),
                rev=nothing)
        end
        vuv=Dict{Int,NTuple{2,Float64}}(ptag(iA)=>(0.0,0.0),
            ptag(iB)=>(1.0,0.0),ptag(iC)=>(1.0,1.0),ptag(iD)=>(0.0,1.0))
        Su=_occ3_scale(_occ3_add(_occ3_sub(B,A),_occ3_sub(C,D)),0.5)
        Sv=_occ3_scale(_occ3_add(_occ3_sub(D,A),_occ3_sub(C,B)),0.5)
        mid=_occ3_scale(_occ3_add(_occ3_add(A,B),_occ3_add(C,D)),0.25)
        frev=_dot3(_occ_cross(Su,Sv),_occ3_sub(pt.pv,mid))<0
        wt=_occ_wire_from_uses!(m,wuses,caller)
        nft=_model_occ_next_tag(kernel,2,-1,caller)
        nfid=only(_model_occ_reserve_shapes(kernel,1,caller))
        _model_occ_bind_shape!(kernel,2,nft,nfid,
            _ModelOCCShape(2,(kind=:tensor_bspline,
                geometry=(occ=:tensor_bspline,
                    patch=_ModelNURBSSurface(:bspline,surf),
                    pcurves=pc,vertex_uv=vuv,reversed=frev)),
                UInt64[kernel.bindings[(-1,wt)]]))
        kernel.next_shape=nfid+UInt64(1)
        push!(shell_uses,(nfid,frev))
    end
    return _occ_shell_from_uses!(m,shell_uses,caller)
end


# ── circle-edge fillets (ChFi3d on coaxial surfaces of revolution) ────────────
#
# A full-circle fillet edge shared by two faces of revolution that share the
# edge's axis gets a rolling-ball fillet which is itself a surface of
# revolution: the torus whose meridian is the 2-D fillet of the two faces'
# meridian profiles in the (r,z) half-plane — r = distance from the edge
# axis, z = height along +axis measured from the edge centre. Plane,
# cylinder and cone faces give line profiles; sphere and torus faces give
# circle profiles. The tube centre is the intersection of the two profiles
# offset by the fillet radius toward the material; the feet of
# perpendiculars are the two tangent circles that replace the rim on each
# kept face.

@inline _fillet_dot2(a,b)=a[1]*b[1]+a[2]*b[2]
@inline _fillet_sub2(a,b)=(a[1]-b[1],a[2]-b[2])
@inline _fillet_sc2(a,s)=(a[1]*s,a[2]*s)
@inline _fillet_add2(a,b)=(a[1]+b[1],a[2]+b[2])
@inline _fillet_perp(v)=(-v[2],v[1])
@inline _fillet_norm2(v)=sqrt(_fillet_dot2(v,v))
@inline _fillet_cross(a,b)=a[1]*b[2]-a[2]*b[1]

# Point of a kernel edge record at parameter t (strip-overrun sampling).
function _occ_fillet_edge_point(g,t)
    k=get(g,:occ,nothing)
    k===:line && return _occ_line_point(g,t)
    k===:circle && return _occ_circle_point(g,t)
    k===:copied_curve && return first(_model_occ_curve_d2(g.curve,t))
    throw(ArgumentError(
        "OCC.fillet: fillet strip sampling needs line or circle boundary " *
        "edges (got $k)"))
end

# Meridian profile of the face record `sg` along its rim with the filleted
# circle edge. `σ` is the shell-outward orientation of the stored record
# (use-rev × `reversed` flag). All coordinates live in the rim's (r,z)
# half-plane where the rim sits at (R,0): `:line` profiles carry the
# profile tangent `d`, `:circ` profiles carry centre `O` and `rad`; `nin`
# is the material-inward unit normal of the profile at the rim.
function _occ_fillet_rim_profile(sg,σ,axis,o,R,et,caller)
    rim=(R,0.0)
    tol=1e-7*R
    function onaxis(p)
        d=_arc_sub(p,o)
        _occ_modulus(_arc_sub(d,_occ3_scale(axis,_dot3(d,axis))))<tol
    end
    k=get(sg,:occ,nothing)
    if k===:plane
        abs(_dot3(sg.axis,axis))>1-1e-9 || throw(ArgumentError(
            "$caller: Curve[$et] rim lies in a plane not perpendicular " *
            "to the edge axis"))
        abs(_dot3(_arc_sub(o,sg.center),sg.axis))<tol || throw(
            ArgumentError(
                "$caller: Curve[$et] rim does not lie in its incident " *
                "plane"))
        nz=σ*_dot3(sg.axis,axis)
        return (kind=:line,P=rim,d=(1.0,0.0),nin=(0.0,-nz),sg=sg,σ=σ)
    elseif k===:cylinder
        (abs(_dot3(sg.axis,axis))>1-1e-9 && onaxis(sg.center)) || throw(
            ArgumentError("$caller: Curve[$et] touches a cylinder that " *
                          "is not coaxial with the edge"))
        abs(sg.radius-R)<tol || throw(ArgumentError(
            "$caller: Curve[$et] is not a rim of its incident cylinder"))
        return (kind=:line,P=rim,
                d=(0.0,sign(_dot3(sg.axis,axis))),nin=(-σ,0.0),sg=sg,σ=σ)
    elseif k===:cone
        (abs(_dot3(sg.axis,axis))>1-1e-9 && onaxis(sg.center)) || throw(
            ArgumentError("$caller: Curve[$et] touches a cone that is " *
                          "not coaxial with the edge"))
        hr=_dot3(_arc_sub(o,sg.center),sg.axis)
        sa=atan((sg.r2-sg.r1)/sg.height)
        σc=sign(_dot3(sg.axis,axis))
        abs(sg.r1+hr*tan(sa)-R)<tol || throw(ArgumentError(
            "$caller: Curve[$et] is not a rim of its incident cone"))
        cs,ss=cos(sa),sin(sa)
        return (kind=:line,P=rim,d=(ss,σc*cs),nin=(-σ*cs,σ*σc*ss),
                sg=sg,σ=σ)
    elseif k===:sphere
        onaxis(sg.center) || throw(ArgumentError(
            "$caller: Curve[$et] touches a sphere that is not coaxial " *
            "with the edge"))
        hz=_dot3(_arc_sub(sg.center,o),axis)
        abs(R*R+hz*hz-sg.radius*sg.radius)<1e-7*sg.radius*sg.radius ||
            throw(ArgumentError(
                "$caller: Curve[$et] is not a rim of its incident sphere"))
        return (kind=:circ,P=rim,O=(0.0,hz),rad=sg.radius,
                nin=(-σ*R/sg.radius,σ*hz/sg.radius),sg=sg,σ=σ)
    elseif k===:torus
        onaxis(sg.center) || throw(ArgumentError(
            "$caller: Curve[$et] touches a torus that is not coaxial " *
            "with the edge"))
        hc=_dot3(_arc_sub(sg.center,o),axis); dr=R-sg.r1
        abs(dr*dr+hc*hc-sg.r2*sg.r2)<1e-7*sg.r2*sg.r2 || throw(
            ArgumentError(
                "$caller: Curve[$et] is not a rim of its incident torus"))
        return (kind=:circ,P=rim,O=(sg.r1,hc),rad=sg.r2,
                nin=(-σ*dr/sg.r2,σ*hc/sg.r2),sg=sg,σ=σ)
    end
    throw(ArgumentError(
        "$caller: Curve[$et] is a circle edge shared by an occ=$k face " *
        "— only coaxial plane/cylinder/cone/sphere/torus rims are " *
        "supported"))
end

# Offset-intersection solve: the tube centre C of the radius-ρ fillet is a
# point at inward distance ρ from both profiles, inside the notch (the
# wedge where both inward normals apply) and with its tangent feet on the
# domain side of each rim. Nearest valid candidate to the rim wins.
function _occ_fillet_meridian(pA,pB,R,ρ,et,caller)
    rim=(R,0.0); tol=1e-9*max(R,ρ)
    nA,nB=pA.nin,pB.nin
    cands=NTuple{2,Float64}[]
    if pA.kind===:line && pB.kind===:line
        det=_fillet_cross(nA,nB)
        abs(det)>1e-12 || throw(ArgumentError(
            "$caller: Curve[$et] has parallel rim profiles — no " *
            "fillet centre"))
        b1=_fillet_dot2(nA,rim)+ρ; b2=_fillet_dot2(nB,rim)+ρ
        push!(cands,((b1*nB[2]-b2*nA[2])/det,
                     (nA[1]*b2-nB[1]*b1)/det))
    else
        offs=Tuple{NTuple{2,Float64},Float64}[]
        for p in (pA,pB)
            p.kind===:line && continue
            er=_fillet_sc2(_fillet_sub2(p.P,p.O),1.0/p.rad)
            s=_fillet_dot2(p.nin,er)>=0 ? 1.0 : -1.0
            Rp=p.rad+s*ρ
            Rp>tol || throw(ArgumentError(
                "$caller: fillet radius $ρ swallows the profile circle " *
                "on Curve[$et]"))
            push!(offs,(p.O,Rp))
        end
        if pA.kind!==:circ || pB.kind!==:circ
            L=pA.kind===:line ? pA : pB
            Oc,Rp=only(offs)
            Q=_fillet_add2(rim,_fillet_sc2(L.nin,ρ))
            rel=_fillet_sub2(Q,Oc)
            b=_fillet_dot2(rel,L.d); c=_fillet_dot2(rel,rel)-Rp*Rp
            disc=b*b-c
            disc>=-tol || throw(ArgumentError(
                "$caller: Curve[$et] fillet radius $ρ does not reach " *
                "the profile circle"))
            for sgn in (1.0,-1.0)
                h=sqrt(max(0.0,disc))
                push!(cands,_fillet_add2(Q,_fillet_sc2(L.d,-b+sgn*h)))
            end
        else
            (O1,Rp1),(O2,Rp2)=offs
            dv=_fillet_sub2(O2,O1); d=_fillet_norm2(dv)
            d>1e-12 || throw(ArgumentError(
                "$caller: Curve[$et] has concentric rim profiles — no " *
                "isolated fillet centre"))
            a=(d*d+Rp1*Rp1-Rp2*Rp2)/(2d)
            h2=Rp1*Rp1-a*a
            h2>=-tol || throw(ArgumentError(
                "$caller: Curve[$et] profile circles cannot reach a " *
                "radius-$ρ fillet"))
            h=sqrt(max(0.0,h2))
            e=_fillet_sc2(dv,1.0/d)
            base=_fillet_add2(O1,_fillet_sc2(e,a))
            m=_fillet_perp(e)
            push!(cands,_fillet_add2(base,_fillet_sc2(m,h)),
                         _fillet_add2(base,_fillet_sc2(m,-h)))
        end
    end
    best=nothing; bestd=Inf
    for C in cands
        (_fillet_dot2(_fillet_sub2(C,rim),nA)>tol &&
         _fillet_dot2(_fillet_sub2(C,rim),nB)>tol) || continue
        Ts=NTuple{2,Float64}[]; legs=Float64[]; ok=true
        for (p,nother) in ((pA,nB),(pB,nA))
            local T,leg
            if p.kind===:line
                T=_fillet_add2(p.P,_fillet_sc2(p.d,
                    _fillet_dot2(_fillet_sub2(C,p.P),p.d)))
                leg=_fillet_dot2(_fillet_sub2(T,p.P),p.d)*
                    sign(_fillet_dot2(p.d,nother))
            else
                rel=_fillet_sub2(C,p.O); l=_fillet_norm2(rel)
                l>tol || (ok=false; break)
                T=_fillet_add2(p.O,_fillet_sc2(rel,p.rad/l))
                er=_fillet_sc2(_fillet_sub2(p.P,p.O),1.0/p.rad)
                s=sign(_fillet_dot2(_fillet_perp(er),nother))
                leg=atan(_fillet_cross(er,_fillet_sc2(rel,1.0/l)),
                         _fillet_dot2(er,_fillet_sc2(rel,1.0/l)))*s*p.rad
            end
            leg>tol || (ok=false; break)
            push!(Ts,T); push!(legs,leg)
        end
        ok || continue
        dd=_fillet_dot2(_fillet_sub2(C,rim),_fillet_sub2(C,rim))
        dd<bestd && (best=(C,Ts[1],Ts[2],legs[1],legs[2]); bestd=dd)
    end
    best===nothing && throw(ArgumentError(
        "$caller: Curve[$et] fillet radius $ρ does not fit the rim " *
        "notch — concave or over-running fillets are unsupported"))
    return best
end

# (domain-arclength s, inward distance δ) of meridian point `m` against
# profile `p`'s rim — `nother` is the companion face's inward normal
# (the domain side of the profile keeps inside the other's inward side).
function _occ_fillet_strip_coords(p,rim,nother,m)
    if p.kind===:line
        s=_fillet_dot2(_fillet_sub2(m,rim),p.d)*
            sign(_fillet_dot2(p.d,nother))
        return s,_fillet_dot2(_fillet_sub2(m,rim),p.nin)
    end
    er=_fillet_sc2(_fillet_sub2(rim,p.O),1.0/p.rad)
    rel=_fillet_sub2(m,p.O); l=_fillet_norm2(rel)
    em=l>0 ? _fillet_sc2(rel,1.0/l) : er
    s=sign(_fillet_dot2(_fillet_perp(er),nother))*
        atan(_fillet_cross(er,em),_fillet_dot2(er,em))*p.rad
    δ=sign(_fillet_dot2(p.nin,er))*(l-p.rad)
    return s,δ
end

# Strip-overrun certificate for one kept face: every other boundary of the
# face must stay strictly outside the strip the fillet removes — the
# domain-arclength interval (0, leg) from the rim to its tangent point.
# `rim_eid` is the edge being replaced (its own original position sits at
# s=0 by construction); `extra_ms` carries the tangent meridian points of
# other filleted rims on the same face so colliding fillets reject.
# Parametric seam edges (two uses inside the same face) are interior to
# the parametrization, not material boundaries — skipped. A boundary
# landing exactly on the tangent circle would leave a degenerate remnant.
function _occ_fillet_overrun(kernel,fid,rim_eid,p,rim,nother,leg,extra_ms,
                             axis,o,face_wires,et,caller)
    tol=1e-8*leg
    counts=Dict{UInt64,Int}()
    for wid in face_wires[fid], (u,_) in kernel.shapes[wid].geometry.uses
        counts[u]=get(counts,u,0)+1
    end
    ftag=_model_occ_shape_tag(kernel,fid,caller)
    function check(m)
        s,δ=_occ_fillet_strip_coords(p,rim,nother,m)
        abs(s-leg)<=tol && throw(ArgumentError(
            "$caller: Curve[$et] fillet tangent lands on another " *
            "boundary of Surface[$ftag]"))
        (tol<s<leg-tol && δ>-tol) && throw(ArgumentError(
            "$caller: Curve[$et] fillet overruns a boundary of " *
            "Surface[$ftag]"))
    end
    for m in extra_ms
        check(m)
    end
    for wid in face_wires[fid], (u,_) in kernel.shapes[wid].geometry.uses
        u==rim_eid && continue
        get(counts,u,0)>=2 && continue
        g2=kernel.shapes[u].geometry.geometry
        if get(g2,:occ,nothing)===:degenerate
            # a pole: the face's boundary there is its single point (a
            # hemisphere's equator was refused: "needs line or circle
            # boundary edges (got degenerate)")
            d=_arc_sub(kernel.shapes[first(kernel.shapes[u].children)].geometry.point,o)
            check((_occ_modulus(_arc_sub(d,_occ3_scale(axis,_dot3(d,axis)))),
                   _dot3(d,axis)))
            continue
        end
        coaxial=get(g2,:occ,nothing)===:circle &&
            abs(_dot3(g2.n,axis))>1-1e-9 && begin
            dc=_arc_sub(g2.center,o)
            _occ_modulus(_arc_sub(dc,_occ3_scale(axis,_dot3(dc,axis))))<
                1e-7*max(leg,_occ_modulus(dc))
        end
        if coaxial
            check((g2.r,_dot3(_arc_sub(g2.center,o),axis)))
        else
            for i in 0:12
                t=g2.t0+(g2.t1-g2.t0)*i/12
                pt=_occ_fillet_edge_point(g2,t)
                d=_arc_sub(pt,o)
                check((_occ_modulus(_arc_sub(d,
                    _occ3_scale(axis,_dot3(d,axis)))),_dot3(d,axis)))
            end
        end
    end
    return nothing
end

# Plan one circle-edge fillet: rim profiles → meridian offset solve.
# Returns the spec the rebuild consumes; every fallible step precedes any
# kernel mutation (overrun certificates run in a separate pass once every
# filleted rim is known).
function _occ_fillet_circle_plan(kernel,eg,eid,fids,frev_of,vert_pos,
                                 et,r,caller)
    abs(eg.t1-eg.t0-_OCC_TWO_PI)<1e-6 || throw(ArgumentError(
        "$caller: fillet Curve[$et] must be a full 2π circle edge — " *
        "partial rims are unsupported"))
    axis=_occ_dir(eg.n); o=eg.center; R=eg.r
    fA,fB=fids
    sgA=kernel.shapes[fA].geometry.geometry
    sgB=kernel.shapes[fB].geometry.geometry
    # Outward normals through the shell-use sign alone — the measure path
    # (`_model_occ_get_mass`) certifies σ·axis/σ·(du×dv); the record's
    # `reversed` flag mirrors the same TopAbs orientation and must not be
    # multiplied in a second time.
    σA=frev_of[fA] ? -1.0 : 1.0
    σB=frev_of[fB] ? -1.0 : 1.0
    pA=_occ_fillet_rim_profile(sgA,σA,axis,o,R,et,caller)
    pB=_occ_fillet_rim_profile(sgB,σB,axis,o,R,et,caller)
    C2,TA,TB,legA,legB=_occ_fillet_meridian(pA,pB,R,r,et,caller)
    r_c,z_c=C2
    sc=max(R,r)
    r_c>1e-7*sc || throw(ArgumentError(
        "$caller: fillet on Curve[$et] has its tube centre on the " *
        "axis — spindle fillets are unsupported"))
    TA[1]>1e-7*sc && TB[1]>1e-7*sc || throw(ArgumentError(
        "$caller: fillet on Curve[$et] tangent collapses to a pole " *
        "on the axis — unsupported"))
    rimvid=kernel.shapes[eid].children[1]
    return (axis=axis,o=o,R=R,C2=C2,rho=r,rim=(R,0.0),
            rimvid=rimvid,rim_vpos=vert_pos[rimvid],
            fA=fA,fB=fB,sgA=sgA,sgB=sgB,pA=pA,pB=pB,
            TA=TA,TB=TB,legA=legA,legB=legB)
end

# Torus frame/v-range for one planned circle fillet: X_t is the seam
# azimuth (the rim vertex's radial direction); the v interval spans the
# two tangent meridians through the rim direction, canonicalized into the
# [0,2π] period when it fits.
function _occ_fillet_circle_frames(s)
    d=_arc_sub(s.rim_vpos,s.o)
    X_t=_occ_dir(_arc_sub(d,_occ3_scale(s.axis,_dot3(d,s.axis))))
    r_c,z_c=s.C2
    vof(T)=atan(T[2]-z_c,T[1]-r_c)
    vA,vB=vof(s.TA),vof(s.TB); vrim=atan(-z_c,s.R-r_c)
    al,ah=minmax(vA,vB)
    I=al<=vrim<=ah ? (al,ah) : (ah,al+_OCC_TWO_PI)
    mid=(I[1]+I[2])/2
    k=round((π-mid)/_OCC_TWO_PI)
    lo,hi=I[1]+k*_OCC_TWO_PI,I[2]+k*_OCC_TWO_PI
    function repv(T)
        v=vof(T)
        for q in (v,v+_OCC_TWO_PI,v-_OCC_TWO_PI)
            lo-1e-9<=q<=hi+1e-9 && return q
        end
        return v
    end
    vA,vB=repv(s.TA),repv(s.TB)
    vlo,vhi=minmax(vA,vB)
    # Spindle certificate: r_c + ρ·cos v must stay positive over the
    # fillet meridian — otherwise the torus tube self-intersects on the
    # axis and the patch folds through its own normal.
    cmin=min(cos(vlo),cos(vhi))
    for q in (π,π+_OCC_TWO_PI,π-_OCC_TWO_PI)
        vlo<q<vhi && (cmin=-1.0)
    end
    r_c+s.rho*cmin>1e-9*s.rho || throw(ArgumentError(
        "OCC.fillet: fillet tube radius swallows its own axis — " *
        "spindle fillets are unsupported"))
    return merge(s,(X_t=X_t,vlo=vlo,vhi=vhi,vA=vA,vB=vB))
end

# (u0, du, v_t) of a fresh tangent-circle edge `nc_eid` on face record `sg`:
# u0 lands on the [0,2π] period boundary for the seam azimuth, du is the
# azimuth direction sign, v_t the face's own v-coordinate at the tangent.
function _occ_fillet_face_uv(sg,nc_eid,kernel,caller)
    ng=kernel.shapes[nc_eid].geometry.geometry
    u0=atan(_dot3(ng.X,sg.Y),_dot3(ng.X,sg.X))
    du=sign(_dot3(ng.n,sg.axis))
    u0n=mod(u0,_OCC_TWO_PI)
    cen=ng.center; rt=ng.r
    vt=if sg.occ===:cone
        h=_dot3(_arc_sub(cen,sg.center),sg.axis)
        L=sqrt(sg.height*sg.height+(sg.r2-sg.r1)*(sg.r2-sg.r1))
        h*L/sg.height
    elseif sg.occ===:sphere
        atan(_dot3(_arc_sub(cen,sg.center),sg.axis),rt)
    elseif sg.occ===:torus
        atan(_dot3(_arc_sub(cen,sg.center),sg.axis),rt-sg.r1)
    else
        _dot3(_arc_sub(cen,sg.center),sg.axis)
    end
    return u0n,du,vt
end

# Publish every planned circle fillet: tangent circles replace the rims on
# the kept faces (wires/pcurves/vertex_uv re-bound on fresh face shapes,
# plane faces regenerated through `add_plane_surface`), meridian seam arcs
# and torus fillet faces bound directly. `new_face2` collects
# fid ⇒ (new fid, shell-rev) for the shell rewrite.
function _occ_fillet_circle_rebuild!(m,kernel,circ_specs,wires_of,frev_of,
                                    fnormals,new_face2,shell_uses,caller)
    isempty(circ_specs) && return nothing
    rim_repl=Dict{Tuple{UInt64,UInt64},NamedTuple}()
    vmap=Dict{Tuple{UInt64,UInt64},UInt64}()
    for (eid,s0) in circ_specs
        s=_occ_fillet_circle_frames(s0)
        circ_specs[eid]=s
        for (fid,T,sg) in ((s.fA,s.TA,s.sgA),(s.fB,s.TB,s.sgB))
            cen3=_occ3_add(s.o,_occ3_scale(s.axis,T[2]))
            nct=_model_occ_add_circle!(m,cen3[1],cen3[2],cen3[3],T[1];
                zaxis=collect(s.axis),
                xaxis=collect(_arc_sub(s.rim_vpos,cen3)))
            nc_eid=kernel.bindings[(1,nct)]
            nc_vid=kernel.shapes[nc_eid].children[1]
            u0,du,vt=sg.occ===:plane ? (0.0,1.0,0.0) :
                _occ_fillet_face_uv(sg,nc_eid,kernel,caller)
            rim_repl[(fid,eid)]=(eid_new=nc_eid,etag=nct,vid=nc_vid,
                vtag=_model_occ_shape_tag(kernel,nc_vid,caller),
                u0=u0,du=du,vt=vt)
            vmap[(fid,s.rimvid)]=nc_vid
        end
    end
    # Kept faces: replace rim edges in their wires, retarget edges that
    # shared the rim vertex (meridian seams), swap rim pcurve/vertex_uv
    # entries, then rebind each face under a fresh tag.
    dirty=Set{UInt64}(fid for (fid,_) in keys(rim_repl))
    for fid in dirty
        fgsh=kernel.shapes[fid]; fg=fgsh.geometry.geometry
        ispl=fg.occ===:plane
        ftag=_model_occ_shape_tag(kernel,fid,caller)
        if !ispl
            hasproperty(fg,:pcurves) || throw(ArgumentError(
                "$caller: Surface[$ftag] carries no pcurves"))
        end
        pco=ispl ? nothing : copy(fg.pcurves)
        vuvo=hasproperty(fg,:vertex_uv) ? copy(fg.vertex_uv) : nothing
        new_wtags=Int[]; new_wids=UInt64[]
        # A seam is used twice by its face's wire: both uses must take the
        # same truncated edge, the one its pcurve moves to (a second copy
        # had no pcurve, and get_mass of a rim-filleted cylinder threw).
        truncated=Dict{UInt64,UInt64}()
        for wid in wires_of[fid]
            uses=kernel.shapes[wid].geometry.uses
            changed=false; nuses=Tuple{UInt64,Bool}[]
            for (u,rev) in uses
                repl=get(rim_repl,(fid,u),nothing)
                if repl!==nothing
                    push!(nuses,(repl.eid_new,rev)); changed=true
                    continue
                end
                ch=kernel.shapes[u].children
                c1=get(vmap,(fid,ch[1]),ch[1])
                c2=get(vmap,(fid,ch[2]),ch[2])
                if c1==ch[1] && c2==ch[2]
                    push!(nuses,(u,rev)); continue
                end
                changed=true
                if haskey(truncated,u)
                    push!(nuses,(truncated[u],rev)); continue
                end
                g2=kernel.shapes[u].geometry.geometry
                tA=_occ_2df_param(g2,kernel.shapes[c1].geometry.point)
                tB=_occ_2df_param(g2,kernel.shapes[c2].geometry.point)
                tA<tB-1e-12 || throw(ArgumentError(
                    "$caller: fillet truncation inverts an edge of " *
                    "Surface[$ftag]"))
                rec=merge(g2,(t0=tA,t1=tB))
                hasproperty(rec,:native_geometry) && (rec=merge(rec,
                    (native_geometry=merge(rec.native_geometry,
                        (t0=tA,t1=tB)),)))
                neid=only(_model_occ_reserve_shapes(kernel,1,caller))
                netag=_model_occ_next_tag(kernel,1,-1,caller)
                _model_occ_bind_shape!(kernel,1,netag,neid,
                    _ModelOCCShape(1,(kind=kernel.shapes[u].geometry.kind,
                                    geometry=rec),UInt64[c1,c2]))
                kernel.next_shape=neid+UInt64(1)
                truncated[u]=neid
                push!(nuses,(neid,rev))
                if pco!==nothing
                    oldt=_model_occ_shape_tag(kernel,u,caller)
                    haskey(pco,oldt) && (pco[netag]=pop!(pco,oldt))
                end
            end
            if changed
                wt=_occ_wire_from_uses!(m,nuses,caller)
                push!(new_wtags,wt); push!(new_wids,kernel.bindings[(-1,wt)])
            else
                push!(new_wtags,_model_occ_shape_tag(kernel,wid,caller))
                push!(new_wids,wid)
            end
        end
        if pco!==nothing
            for ((ffid,ueid),repl) in rim_repl
                ffid===fid || continue
                delete!(pco,_model_occ_shape_tag(kernel,ueid,caller))
                pco[repl.etag]=(fwd=(lin2d=((repl.u0,repl.vt),
                                            (repl.du,0.0)),),rev=nothing)
            end
        end
        if vuvo!==nothing
            for ((ffid,ueid),repl) in rim_repl
                ffid===fid || continue
                ovt=_model_occ_shape_tag(kernel,
                    kernel.shapes[ueid].children[1],caller)
                haskey(vuvo,ovt) && delete!(vuvo,ovt)
                vuvo[repl.vtag]=(repl.u0,repl.vt)
            end
        end
        if ispl
            nft=_model_occ_add_plane_surface!(m,new_wtags)
            nfid=kernel.bindings[(2,nft)]
            nga=kernel.shapes[nfid].geometry.geometry.axis
            # Outward use-sign σ·axis (rev only) — same convention the
            # measure path certifies.
            σo=frev_of[fid] ? -1.0 : 1.0
            new_face2[fid]=(nfid,_dot3(nga,fg.axis)*σo<0)
        else
            newgeo=merge(fg,(pcurves=pco,))
            vuvo!==nothing && (newgeo=merge(newgeo,(vertex_uv=vuvo,)))
            nft=_model_occ_next_tag(kernel,2,-1,caller)
            nfid=only(_model_occ_reserve_shapes(kernel,1,caller))
            _model_occ_bind_shape!(kernel,2,nft,nfid,
                _ModelOCCShape(2,(kind=fgsh.geometry.kind,geometry=newgeo),
                               new_wids))
            kernel.next_shape=nfid+UInt64(1)
            new_face2[fid]=(nfid,frev_of[fid])
        end
    end
    # Torus fillet faces — one per circle edge, 4-edge periodic wire like
    # the canonical cylinder lateral.
    for (eid,s) in circ_specs
        a=s.axis; X_t=s.X_t; ρ=s.rho; r_c,z_c=s.C2
        flo,fhi=s.vA<=s.vB ? (s.fA,s.fB) : (s.fB,s.fA)
        rlo=rim_repl[(flo,eid)]; rhi=rim_repl[(fhi,eid)]
        Y_t=_occ_cross(a,X_t)
        C3=_occ3_add(s.o,_occ3_scale(a,z_c))
        Cm=_occ3_add(C3,_occ3_scale(X_t,r_c))
        seid=only(_model_occ_reserve_shapes(kernel,1,caller))
        setag=_model_occ_next_tag(kernel,1,-1,caller)
        _model_occ_bind_shape!(kernel,1,setag,seid,
            _ModelOCCShape(1,(kind=:circle,
                geometry=(occ=:circle,center=Cm,n=_occ_cross(X_t,a),
                          X=X_t,Y=a,r=ρ,t0=s.vlo,t1=s.vhi)),
                UInt64[rlo.vid,rhi.vid]))
        kernel.next_shape=seid+UInt64(1)
        pc=Dict{Int,NamedTuple}(
            rlo.etag=>(fwd=(lin2d=((0.0,s.vlo),(1.0,0.0)),),rev=nothing),
            rhi.etag=>(fwd=(lin2d=((0.0,s.vhi),(1.0,0.0)),),rev=nothing),
            setag=>(fwd=(lin2d=((_OCC_TWO_PI,0.0),(0.0,1.0)),),
                    rev=(lin2d=((0.0,0.0),(0.0,1.0)),)))
        wuses=Tuple{UInt64,Bool}[(rhi.eid_new,true),(seid,true),
                                 (rlo.eid_new,false),(seid,false)]
        wt=_occ_wire_from_uses!(m,wuses,caller)
        wid2=kernel.bindings[(-1,wt)]
        nft=_model_occ_next_tag(kernel,2,-1,caller)
        nfid=only(_model_occ_reserve_shapes(kernel,1,caller))
        _model_occ_bind_shape!(kernel,2,nft,nfid,
            _ModelOCCShape(2,(kind=:torus,
                geometry=(occ=:torus,center=C3,axis=a,X=X_t,Y=Y_t,
                          r1=r_c,r2=ρ,angle=_OCC_TWO_PI,pcurves=pc)),
                UInt64[wid2]))
        kernel.next_shape=nfid+UInt64(1)
        push!(shell_uses,(nfid,false))
    end
    return nothing
end

# ── circle-edge fillets on general faces (ChFi3d pipe blends) ────────────
#
# A full-circle rim that fails the coaxial-revolution profile test — a
# `tensor_bspline` loft wall, a trimmed cap patch, an off-axis analytic
# face — still admits the rolling-ball fillet whenever the ball centre
# stays azimuth-monotone: at rim azimuth θ the meridian section carries
# one tube centre C(θ) = o + r̂(θ)·r_b + axis·z_b solving, per incident
# face k ∈ {A,B},
#   (C − S_k(u_k,v_k))·S_u = 0,   (C − S_k(u_k,v_k))·S_v = 0,
#   |C − S_k| = ρ,
# the ChFi3d walking-section equations. The fillet face is the pipe
# surface between the two tangent curves, stored as a rational
# `tensor_bspline` patch: periodic cubic in the rim azimuth, one
# degree-2 rational span across the meridian arc — the station
# iso-arcs are exact circle arcs, the tangent boundary curves are
# interpolated exactly (they are the shared edges), and the interior
# approximates the true canal surface like OCC's own B-spline fillet.

# Number of azimuth stations for the swept fillet net (doubled, up to 384,
# while `_occ_fillet_sweep_gap` exceeds its tolerance).
const _OCC_FILLET_SWEEP_N = 24

# Periodic cubic B-spline interpolation: solve the circulant system
# (Q_{i−1} + 4Q_i + Q_{i+1})/6 = D_i for homogeneous poles `data`
# sampled at uniformly spaced knots over one period.
function _fillet_periodic_poles(data::Vector{NTuple{4,Float64}},caller)
    n=length(data)
    n>=4 || throw(ArgumentError(
        "$caller: too few stations for the fillet sweep"))
    A=zeros(Float64,n,n)
    for i in 1:n
        A[i,i]=4.0/6
        A[i,i==1 ? n : i-1]=1.0/6
        A[i,i==n ? 1 : i+1]=1.0/6
    end
    F=try
        LinearAlgebra.lu(A)
    catch err
        err isa LinearAlgebra.SingularException || rethrow()
        throw(ArgumentError(
            "$caller: fillet sweep interpolation is singular"))
    end
    R=Matrix{Float64}(undef,n,4)
    for i in 1:n
        d=data[i]
        R[i,1]=d[1]; R[i,2]=d[2]; R[i,3]=d[3]; R[i,4]=d[4]
    end
    X=F\R
    all(isfinite,X) || throw(ArgumentError(
        "$caller: fillet sweep interpolation is singular"))
    return NTuple{4,Float64}[(X[i,1],X[i,2],X[i,3],X[i,4]) for i in 1:n]
end

# Non-clamped uniform knot vector reproducing a degree-3 periodic
# B-spline on [0,2π] with `n` distinct poles wrapped 3 deep: knots
# (j−3)·2π/n for j = 0..n+6, active domain [0,2π].
_fillet_periodic_knots(n::Int)=[(j-3)*(2π/n) for j in 0:n+6]

# Rim pcurve evaluation on the edge's own periodic parameter: the rim
# is a closed 2π circle, so the uv trace is defined mod the edge span
# (analytic pcurves extrapolate harmlessly, spl2d ones must stay in
# range).
_rim_pc_uv(pc,eg,θ)=_occ_pcurve_d0(pc,
    eg.t0+mod(θ-eg.t0,eg.t1-eg.t0))

# Incident-face descriptor for one swept fillet. `perdim`/`period` name
# the periodic parameter direction (1=u, 2=v, 0=none); `seam_uv` is the
# iso value of the face's parametric seam edge in that direction when a
# doubled wire use exists; `seam_raw` keeps the stored (fwd-slot) iso
# value for vertex_uv bookkeeping.
function _occ_fillet_sweep_face(kernel,sg,fid,σ,et,wires_of,caller)
    k=get(sg,:occ,nothing)
    (_model_nurbs_surface(sg) ||
     k in (:plane,:cylinder,:cone,:sphere,:torus)) || throw(ArgumentError(
        "$caller: Curve[$et] is a circle edge shared by an occ=$k " *
        "face — only coaxial plane/cylinder/cone/sphere/torus rims " *
        "and faces carrying surface evaluators are supported"))
    hasproperty(sg,:pcurves) || throw(ArgumentError(
        "$caller: Curve[$et] rim face has no pcurves — surface " *
        "blends are unsupported"))
    ent=get(sg.pcurves,et,nothing)
    ent===nothing && throw(ArgumentError(
        "$caller: Curve[$et] carries no pcurve on its rim face — " *
        "surface blends are unsupported"))
    pc=ent.fwd===nothing ? ent.rev : ent.fwd
    lo,hi=_occ_surface_bounds(sg)
    perdim=0; period=0.0
    if _model_nurbs_surface(sg)
        for (d,p) in ((1,_model_nurbs_patch_seam_period(sg,1)),
                      (2,_model_nurbs_patch_seam_period(sg,2)))
            p>0.0 && (perdim=d; period=p)
        end
    elseif k in (:cylinder,:cone,:sphere,:torus)
        perdim=1; period=get(sg,:angle,_OCC_TWO_PI)
    end
    # Parametric seams: edge records used twice inside this face's
    # wires bound the periodic parametrization, not the material.
    counts=Dict{UInt64,Int}()
    for wid in wires_of[fid], (u,_) in kernel.shapes[wid].geometry.uses
        counts[u]=get(counts,u,0)+1
    end
    seam_uv=NaN; seam_raw=NaN
    if perdim!=0
        for wid in wires_of[fid], (u,_) in kernel.shapes[wid].geometry.uses
            get(counts,u,0)>=2 || continue
            ug=kernel.shapes[u].geometry.geometry
            uetag=_model_occ_shape_tag(kernel,u,caller)
            pent=get(sg.pcurves,uetag,nothing)
            pent===nothing && continue
            ppc=pent.fwd===nothing ? pent.rev : pent.fwd
            ppc===nothing && continue
            uv=_occ_pcurve_d0(ppc,ug.t0)
            seam_raw=perdim==1 ? uv[1] : uv[2]
            seam_uv=seam_raw - period*floor(seam_raw/period)
            seam_uv>period-1e-12 && (seam_uv=0.0)
            break
        end
    end
    return (sg=sg,fid=fid,σ=σ,pc=pc,lo=lo,hi=hi,
            ctr=((lo[1]+hi[1])/2,(lo[2]+hi[2])/2),
            perdim=perdim,period=period,seam_uv=seam_uv,
            seam_raw=seam_raw)
end

# Meridional inward-normal projection at rim azimuth θ on face `info`:
# the 3-D inward normal at the rim point projected ⊥ rim tangent —
# seeds the 2-D profile solve and certifies the tangent leg direction.
function _occ_fillet_sweep_frame(info,uv,th,rh,axis)
    _,Su,Sv=_occ_surface_d1(info.sg,uv[1],uv[2])
    fn=_occ_cross(Su,Sv)
    fl=_occ_modulus(fn)
    fl>1e-12 || return nothing
    fn=_occ3_scale(fn,1.0/fl)
    n_in=_occ3_scale(fn,-info.σ)
    nin3=_arc_sub(n_in,_occ3_scale(th,_dot3(n_in,th)))
    l=_occ_modulus(nin3)
    l>1e-9 || return nothing
    nin3=_occ3_scale(nin3,1.0/l)
    d3=_occ_dir(_occ_cross(th,nin3))
    iud=_fillet_sub2(info.ctr,uv)
    i3=_occ3_add(_occ3_scale(Su,iud[1]),_occ3_scale(Sv,iud[2]))
    _dot3(d3,i3)<0 && (d3=(.-d3))
    return nin3,d3
end

# One rolling-ball section at rim azimuth θ: Newton on
# x = (r_b−R, z_b, u_A, v_A, u_B, v_B). `x0` is the previous station's
# solution (continuation) or the profile seed.
function _occ_fillet_sweep_station(o,axis,rh,R,ρ,infoA,infoB,x,et,caller)
    s,z,uA,vA,uB,vB=x
    ftol=1e-11*max(R,ρ)
    for it in 1:80
        P1,Su1,Sv1,Suu1,Svv1,Suv1=_occ_surface_d2(infoA.sg,uA,vA)
        P2,Su2,Sv2,Suu2,Svv2,Suv2=_occ_surface_d2(infoB.sg,uB,vB)
        C=_occ3_add(_occ3_add(o,_occ3_scale(rh,R+s)),
                    _occ3_scale(axis,z))
        rv1=_arc_sub(C,P1); rv2=_arc_sub(C,P2)
        f1=_dot3(rv1,Su1); f2=_dot3(rv1,Sv1)
        f3=_dot3(rv1,rv1)-ρ*ρ
        f4=_dot3(rv2,Su2); f5=_dot3(rv2,Sv2)
        f6=_dot3(rv2,rv2)-ρ*ρ
        max(abs(f1),abs(f2),abs(f3),abs(f4),abs(f5),abs(f6))<ftol &&
            return (s,z,uA,vA,uB,vB)
        J=Float64[
            _dot3(rh,Su1)  _dot3(axis,Su1)  (-_dot3(Su1,Su1)+_dot3(rv1,Suu1))  (-_dot3(Sv1,Su1)+_dot3(rv1,Suv1))  0.0  0.0;
            _dot3(rh,Sv1)  _dot3(axis,Sv1)  (-_dot3(Su1,Sv1)+_dot3(rv1,Suv1))  (-_dot3(Sv1,Sv1)+_dot3(rv1,Svv1))  0.0  0.0;
            2*_dot3(rv1,rh)  2*_dot3(rv1,axis)  (-2*_dot3(rv1,Su1))  (-2*_dot3(rv1,Sv1))  0.0  0.0;
            _dot3(rh,Su2)  _dot3(axis,Su2)  0.0  0.0  (-_dot3(Su2,Su2)+_dot3(rv2,Suu2))  (-_dot3(Sv2,Su2)+_dot3(rv2,Suv2));
            _dot3(rh,Sv2)  _dot3(axis,Sv2)  0.0  0.0  (-_dot3(Su2,Sv2)+_dot3(rv2,Suv2))  (-_dot3(Sv2,Sv2)+_dot3(rv2,Svv2));
            2*_dot3(rv2,rh)  2*_dot3(rv2,axis)  0.0  0.0  (-2*_dot3(rv2,Su2))  (-2*_dot3(rv2,Sv2))]
        δ=try
            J\-[f1,f2,f3,f4,f5,f6]
        catch err
            err isa LinearAlgebra.SingularException || rethrow()
            throw(ArgumentError(
                "$caller: Curve[$et] fillet section solve is singular"))
        end
        # Damped step: retry with halved increments while the combined
        # residual grows.
        scale=1.0
        accepted=false
        for _ in 1:12
            s2=s+scale*δ[1]; z2=z+scale*δ[2]
            uA2=uA+scale*δ[3]; vA2=vA+scale*δ[4]
            uB2=uB+scale*δ[5]; vB2=vB+scale*δ[6]
            uA2=_fillet_sweep_wrapdim(infoA,1,uA2)
            vA2=_fillet_sweep_wrapdim(infoA,2,vA2)
            uB2=_fillet_sweep_wrapdim(infoB,1,uB2)
            vB2=_fillet_sweep_wrapdim(infoB,2,vB2)
            Q1,Qu1,Qv1=_occ_surface_d1(infoA.sg,uA2,vA2)
            Q2,Qw1,Qw2=_occ_surface_d1(infoB.sg,uB2,vB2)
            C2=_occ3_add(_occ3_add(o,_occ3_scale(rh,R+s2)),
                         _occ3_scale(axis,z2))
            rw1=_arc_sub(C2,Q1); rw2=_arc_sub(C2,Q2)
            res=max(abs(_dot3(rw1,Qu1)),abs(_dot3(rw1,Qv1)),
                    abs(_dot3(rw1,rw1)-ρ*ρ),
                    abs(_dot3(rw2,Qw1)),abs(_dot3(rw2,Qw2)),
                    abs(_dot3(rw2,rw2)-ρ*ρ))
            if res<max(abs(f1),abs(f2),abs(f3),abs(f4),abs(f5),abs(f6)) ||
               scale<1e-4
                s,z,uA,vA,uB,vB=s2,z2,uA2,vA2,uB2,vB2
                accepted=true
                break
            end
            scale*=0.5
        end
        accepted || throw(ArgumentError(
            "$caller: Curve[$et] fillet section solve diverged — " *
            "no rolling-ball fit"))
    end
    throw(ArgumentError(
        "$caller: Curve[$et] fillet section solve did not converge — " *
        "no rolling-ball fit"))
end

# Wrap/clamp a surface parameter inside the face's active domain:
# periodic directions wrap by whole periods, others clamp to the
# stored bounds padded by half a span so seeds can recover.
function _fillet_sweep_wrapdim(info,dim,x)
    lo,hi=info.lo[dim],info.hi[dim]
    if info.perdim==dim
        return lo+mod(x-lo,info.period)
    end
    span=max(hi-lo,1e-12)
    return clamp(x,lo-0.5*span,hi+0.5*span)
end

# Profile-seed for the station solve: the local 2-D line-profile
# meridian solve plus a linear surface projection of each tangent.
function _occ_fillet_sweep_seed(o,axis,X,Y,eg,R,ρ,infoA,infoB,θ,et,
                                caller)
    rh=_occ3_add(_occ3_scale(X,cos(θ)),_occ3_scale(Y,sin(θ)))
    th=_occ3_add(_occ3_scale(X,-sin(θ)),_occ3_scale(Y,cos(θ)))
    profs=Any[]; uvs=NTuple{2,Float64}[]; tans=Any[]
    for info in (infoA,infoB)
        uv=_rim_pc_uv(info.pc,eg,θ)
        fr=_occ_fillet_sweep_frame(info,uv,th,rh,axis)
        fr===nothing && throw(ArgumentError(
            "$caller: Curve[$et] rim face is tangent-degenerate — " *
            "no fillet section"))
        nin3,d3=fr
        nin2=(_dot3(nin3,rh),_dot3(nin3,axis))
        d2=(_dot3(d3,rh),_dot3(d3,axis))
        push!(profs,(kind=:line,P=(R,0.0),
            d=_fillet_sc2(d2,1.0/_fillet_norm2(d2)),
            nin=_fillet_sc2(nin2,1.0/_fillet_norm2(nin2))))
        Pr,Su,Sv=_occ_surface_d1(info.sg,uv[1],uv[2])
        push!(uvs,uv); push!(tans,(Pr,Su,Sv))
    end
    C2,TA2,TB2,_,_=_occ_fillet_meridian(profs[1],profs[2],R,ρ,et,caller)
    out=[C2[1]-R,C2[2]]
    for k in 1:2
        uv=uvs[k]; T_2=(TA2,TB2)[k]; (Pr,Su,Sv)=tans[k]
        T3=_occ3_add(_occ3_add(o,_occ3_scale(rh,T_2[1])),
                     _occ3_scale(axis,T_2[2]))
        rel=_arc_sub(T3,Pr)
        a11=_dot3(Su,Su); a12=_dot3(Su,Sv); a22=_dot3(Sv,Sv)
        det=a11*a22-a12*a12
        du=dv=0.0
        if abs(det)>1e-24
            du=(_dot3(rel,Su)*a22-_dot3(rel,Sv)*a12)/det
            dv=(_dot3(rel,Sv)*a11-_dot3(rel,Su)*a12)/det
        end
        push!(out,uv[1]+du,uv[2]+dv)
    end
    return (out[1],out[2],out[3],out[4],out[5],out[6])
end

# Station record assembled per azimuth: ball centre, tangent points,
# tangent uv, meridian arc angle, and the tangent leg in uv.
function _occ_fillet_sweep_stations(kernel,o,axis,X,Y,eg,R,ρ,infoA,
                                  infoB,phis,et,caller)
    n=length(phis)
    out=Vector{NamedTuple}(undef,n)
    x=nothing; uwa=nothing; uwb=nothing
    for (i,θ) in enumerate(phis)
        rh=_occ3_add(_occ3_scale(X,cos(θ)),_occ3_scale(Y,sin(θ)))
        th=_occ3_add(_occ3_scale(X,-sin(θ)),_occ3_scale(Y,cos(θ)))
        x===nothing &&
            (x=_occ_fillet_sweep_seed(o,axis,X,Y,eg,R,ρ,infoA,infoB,θ,
                                      et,caller))
        s,z,uA,vA,uB,vB=_occ_fillet_sweep_station(o,axis,rh,R,ρ,
                                                infoA,infoB,x,et,
                                                caller)
        # Unwrap the periodic tangent coordinates along the sweep so the
        # series stay continuous across the face seam.
        for (info,u,v,sym) in ((infoA,uA,vA,:A),(infoB,uB,vB,:B))
            info.perdim==0 && continue
            raw=info.perdim==1 ? u : v
            prev=sym===:A ? uwa : uwb
            unw=prev===nothing ? raw :
                raw+info.period*round((prev-raw)/info.period)
            sym===:A ? (uwa=unw) : (uwb=unw)
        end
        C=_occ3_add(_occ3_add(o,_occ3_scale(rh,R+s)),
                    _occ3_scale(axis,z))
        TA=_occ_surface_point(infoA.sg,uA,vA)
        TB=_occ_surface_point(infoB.sg,uB,vB)
        uvA=uwa===nothing ? (uA,vA) :
            (infoA.perdim==1 ? (uwa,vA) : (uA,uwa))
        uvB=uwb===nothing ? (uB,vB) :
            (infoB.perdim==1 ? (uwb,vB) : (uB,uwb))
        # Validity: ball on the material-inward side of each face,
        # tangent inside the domain on the rim's interior side, tube
        # centre off the axis, and a nondegenerate meridian arc.
        for (info,P,u,v) in ((infoA,TA,uA,vA),(infoB,TB,uB,vB))
            _,Su,Sv=_occ_surface_d1(info.sg,u,v)
            n_in=_occ3_scale(_occ_cross(Su,Sv),-info.σ)
            _dot3(_arc_sub(C,P),n_in)>0.0 || throw(ArgumentError(
                "$caller: Curve[$et] fillet centre sits outside the " *
                "material notch — concave fillets are unsupported"))
        end
        for (info,uvT,rawu,rawv) in
                ((infoA,uvA,uA,vA),(infoB,uvB,uB,vB))
            uvR=_rim_pc_uv(info.pc,eg,θ)
            info.perdim==1 && (uvR=(uvT[1],uvR[2]))
            info.perdim==2 && (uvR=(uvR[1],uvT[2]))
            iud=_fillet_sub2(info.ctr,uvR)
            leg=_fillet_dot2(_fillet_sub2(uvT,uvR),iud)
            leg>1e-9*_fillet_norm2(iud) || throw(ArgumentError(
                "$caller: Curve[$et] fillet tangent leaves the face " *
                "domain — no rolling-ball fit"))
            (info.lo[1]-1e-9<=rawu<=info.hi[1]+1e-9 &&
             info.lo[2]-1e-9<=rawv<=info.hi[2]+1e-9) || throw(
                ArgumentError(
                    "$caller: Curve[$et] fillet tangent overruns the " *
                    "face domain"))
        end
        sc=max(R,ρ)
        R+s>1e-7*sc || throw(ArgumentError(
            "$caller: fillet on Curve[$et] has its tube centre on " *
            "the axis — spindle fillets are unsupported"))
        e1=_arc_sub(TA,C); e2=_arc_sub(TB,C)
        dφ=acos(clamp(_dot3(e1,e2)/(ρ*ρ),-1.0,1.0))
        (dφ>0.05 && dφ<π-0.05) || throw(ArgumentError(
            "$caller: fillet on Curve[$et] has a degenerate meridian " *
            "arc — unsupported"))
        out[i]=(θ=θ,s=s,z=z,C=C,TA=TA,TB=TB,uvA=uvA,uvB=uvB,
                uA=uA,vA=vA,uB=uB,vB=vB,dφ=dφ)
        x=(s,z,uA,vA,uB,vB)
    end
    return out
end


# Strip-overrun certificate for one swept face: the uv strip between
# the rim pcurve and the tangent pcurve must contain no other material
# boundary, and no other filleted rim's tangent may enter it.
function _occ_fillet_sweep_overrun(kernel,fid,eid,spec,others,wires_of,
                                 et,caller)
    info=fid==spec.infoA.fid ? spec.infoA : spec.infoB
    sg=info.sg
    rim_uv=spec.rim_uv[fid]; tan_uv=spec.tan_uv[fid]
    # Strip polygon in unwrapped uv: rim trace forward, tangent back.
    poly=NTuple{2,Float64}[]
    append!(poly,rim_uv)
    for i in length(tan_uv):-1:1
        push!(poly,tan_uv[i])
    end
    ftag=_model_occ_shape_tag(kernel,fid,caller)
    counts=Dict{UInt64,Int}()
    for wid in wires_of[fid], (u,_) in kernel.shapes[wid].geometry.uses
        counts[u]=get(counts,u,0)+1
    end
    function inside(q)
        # Even-odd ray cast at v→+∞ against the closed polyline.
        c=false
        n=length(poly)
        for i in 1:n
            a=poly[i]; b=poly[i==n ? 1 : i+1]
            ((a[2]>q[2]) != (b[2]>q[2])) || continue
            xin=a[1]+(q[2]-a[2])*(b[1]-a[1])/(b[2]-a[2])
            xin>q[1] && (c=!c)
        end
        return c
    end
    function stripd(q)
        d=Inf
        for i in 1:length(tan_uv)-1
            a=tan_uv[i]; b=tan_uv[i+1]
            e=_fillet_sub2(b,a); t=_fillet_dot2(_fillet_sub2(q,a),e)
            L=_fillet_dot2(e,e)
            t=L>0 ? clamp(t/L,0.0,1.0) : 0.0
            p=_fillet_add2(a,_fillet_sc2(e,t))
            d=min(d,_fillet_norm2(_fillet_sub2(q,p)))
        end
        return d
    end
    function check(q,what)
        qq=q
        if info.perdim!=0
            uv=info.perdim==1 ? qq[1] : qq[2]
            ref=info.perdim==1 ? rim_uv[1][1] : rim_uv[1][2]
            uv+=info.period*round((ref-uv)/info.period)
            qq=info.perdim==1 ? (uv,qq[2]) : (qq[1],uv)
        end
        inside(qq) && throw(ArgumentError(
            "$caller: Curve[$et] fillet overruns $what of " *
            "Surface[$ftag]"))
        stripd(qq)<=1e-9*spec.R && throw(ArgumentError(
            "$caller: Curve[$et] fillet tangent lands on $what of " *
            "Surface[$ftag]"))
    end
    for wid in wires_of[fid], (u,_) in kernel.shapes[wid].geometry.uses
        u==eid && continue
        get(counts,u,0)>=2 && continue
        uetag=_model_occ_shape_tag(kernel,u,caller)
        pent=get(sg.pcurves,uetag,nothing)
        pent===nothing && continue
        ppc=pent.fwd===nothing ? pent.rev : pent.fwd
        ppc===nothing && continue
        ug=kernel.shapes[u].geometry.geometry
        for i in 0:16
            t=ug.t0+(ug.t1-ug.t0)*i/16
            check(_occ_pcurve_d0(ppc,t),"a boundary")
        end
    end
    for (eid2,s2) in others
        eid2===eid && continue
        for (ofid,tan2) in ((s2.infoA.fid,s2.tan_uv[s2.infoA.fid]),
                          (s2.infoB.fid,s2.tan_uv[s2.infoB.fid]))
            ofid==fid || continue
            for q in tan2
                check(q,"another fillet tangent")
            end
        end
    end
    return nothing
end

# Build one closed tangent edge from the unwrapped periodic stations:
# degree-3 periodic interpolation wrapped into the non-clamped uniform
# knot convention, parameter domain [0,2π] starting at the seam
# crossing `φ_s`.
function _occ_fillet_sweep_edge(points)
    n=length(points)
    poles=_fillet_periodic_poles(
        NTuple{4,Float64}[(p[1],p[2],p[3],1.0) for p in points],
        "OCC.fillet")
    controls=NTuple{3,Float64}[]
    # Same abscissa convention as the fillet face: controls[k] is
    # interpolated at t=(k−2)·h, so rotate the net one pole to put
    # station 1 at t=0 (the minted seam vertex).
    for i in 0:n+2
        q=poles[mod(i-1,n)+1]
        w=q[4]
        push!(controls,(q[1]/w,q[2]/w,q[3]/w))
    end
    curve=_ModelOCCNURBSCurve(:bspline,NURBS.NURBSCurve(
        3,_fillet_periodic_knots(n),controls,
        ones(Float64,length(controls))))
    return (occ=:copied_curve,curve=curve,t0=0.0,t1=2π)
end

# Plan one swept circle fillet: stations → tangent curves → the seam
# crossing and the raw rebuild data.  Everything stays a pure
# computation until the caller's rebuild phase mutates the kernel.
function _occ_fillet_sweep_plan(kernel,eg,eid,fids,frev_of,vert_pos,
                                wires_of,et,r,caller;N=_OCC_FILLET_SWEEP_N)
    abs(eg.t1-eg.t0-_OCC_TWO_PI)<1e-6 || throw(ArgumentError(
        "$caller: fillet Curve[$et] must be a full 2π circle edge — " *
        "partial rims are unsupported"))
    axis=_occ_dir(eg.n); o=eg.center; R=eg.r
    X=eg.X; Y=_occ_circle_y(eg)
    fA,fB=fids
    σA=frev_of[fA] ? -1.0 : 1.0
    σB=frev_of[fB] ? -1.0 : 1.0
    infoA=_occ_fillet_sweep_face(kernel,kernel.shapes[fA].geometry.geometry,
                                 fA,σA,et,wires_of,caller)
    infoB=_occ_fillet_sweep_face(kernel,kernel.shapes[fB].geometry.geometry,
                                 fB,σB,et,wires_of,caller)
    # Detection pass: stations over the rim period, seam-crossing
    # azimuths per face, and the unwrapped tangent traces.
    phis=ntuple(i->(i-1)*_OCC_TWO_PI/N,N)
    sts=_occ_fillet_sweep_stations(kernel,o,axis,X,Y,eg,R,r,
                                   infoA,infoB,phis,et,caller)
    tan_uv=Dict{UInt64,Vector{NTuple{2,Float64}}}()
    rim_uv=Dict{UInt64,Vector{NTuple{2,Float64}}}()
    for info in (infoA,infoB)
        ser=NTuple{2,Float64}[]
        rser=NTuple{2,Float64}[]
        for (i,st) in enumerate(sts)
            uv=info.fid==fA ? st.uvA : st.uvB
            push!(ser,uv)
            ruv=_rim_pc_uv(info.pc,eg,st.θ)
            # Unwrap the rim's periodic coordinate into the tangent's
            # frame so the strip polygon is well-defined.
            if info.perdim==1
                uu=ruv[1]+info.period*round((uv[1]-ruv[1])/info.period)
                ruv=(uu,ruv[2])
            elseif info.perdim==2
                vv=ruv[2]+info.period*round((uv[2]-ruv[2])/info.period)
                ruv=(ruv[1],vv)
            end
            push!(rser,ruv)
        end
        tan_uv[info.fid]=ser; rim_uv[info.fid]=rser
        # Winding certificate: on a periodic face the unwrapped trace
        # must wind monotonically and close onto itself after one
        # period — the stations cover N−1 of N hops, so the check adds
        # the virtual closing hop back to the first sample one period
        # along.
        if info.perdim!=0
            d=info.perdim
            vals=[q[d] for q in ser]
            span=vals[end]-vals[1]
            sgn=sign(span)
            sgn==0.0 && throw(ArgumentError(
                "$caller: Curve[$et] fillet tangent does not wrap " *
                "the periodic face — unsupported"))
            for i in 2:length(vals)
                (vals[i]-vals[i-1])*sgn>-1e-9*info.period || throw(
                    ArgumentError(
                        "$caller: Curve[$et] fillet tangent winds " *
                        "non-monotonically on the periodic face"))
            end
            close=vals[1]+sgn*info.period-vals[end]
            close*sgn>-1e-9*info.period || throw(ArgumentError(
                "$caller: Curve[$et] fillet tangent overshoots one " *
                "period — unsupported"))
            abs(close)<0.75*info.period || throw(ArgumentError(
                "$caller: Curve[$et] fillet tangent does not wind " *
                "once around the periodic face — unsupported"))
        end
    end
    # Seam crossing azimuth φ_s: any face with a parametric seam fixes
    # the edge's start parameter; two seams must agree.
    φs=0.0; have_s=false
    for info in (infoA,infoB)
        (info.perdim==0 || isnan(info.seam_uv)) && continue
        d=info.perdim
        ser=tan_uv[info.fid]
        a=[q[d] for q in ser]
        # target ≡ seam_uv (mod period) interior to [a[1], a[1]+span]
        span=a[end]-a[1]
        sgn=sign(span)
        k=round((a[1]+0.5*sgn*info.period-info.seam_uv)/info.period)
        target=info.seam_uv+k*info.period
        sgn*(target-a[1])>0 && sgn*(a[end]-target)>0 ||
            (target-=sgn*info.period)
        sgn*(target-a[1])>=0 && sgn*(a[end]-target)>=0 ||
            throw(ArgumentError(
                "$caller: Curve[$et] fillet tangent misses the face " *
                "seam"))
        # locate the bracketing interval
        ib=findfirst(i->(a[i]-target)*sgn<=0 &&
                        (a[i+1]-target)*sgn>=0,1:length(a)-1)
        ib===nothing && throw(ArgumentError(
            "$caller: Curve[$et] fillet tangent misses the face " *
            "seam"))
        φlo=sts[ib].θ; φhi=sts[ib+1].θ
        # tighten the crossing on the raw (wrapped) coordinate by
        # bisection against the mod-period value
        info_r=info.fid==fA ? infoB : infoA
        function gapf(θ)
            st2=_occ_fillet_sweep_stations(kernel,o,axis,X,Y,eg,R,r,
                                           info,info_r,(θ,),et,caller)
            # `info` is the first argument, so uvA is its tangent uv.
            uv=st2[1].uvA
            raw=info.perdim==1 ? uv[1] : uv[2]
            uvw=raw+info.period*round((target-raw)/info.period)
            return (uvw-target)*sgn
        end
        for _ in 1:60
            φm=(φlo+φhi)/2; gm=gapf(φm)
            abs(gm)<1e-11 && break
            gm<0 ? (φlo=φm) : (φhi=φm)
        end
        φloc=(φlo+φhi)/2
        if !have_s
            φs=φloc; have_s=true
        else
            δ=mod(φloc-φs+π,_OCC_TWO_PI)-π
            abs(δ)<1e-6 || throw(ArgumentError(
                "$caller: Curve[$et] fillet tangents cross " *
                "misaligned face seams — unsupported"))
        end
    end
    # Build pass: stations on the seam-aligned grid, shared by the edge
    # interpolation and the fillet net.
    phis2=ntuple(i->φs+(i-1)*_OCC_TWO_PI/N,N)
    sts2=_occ_fillet_sweep_stations(kernel,o,axis,X,Y,eg,R,r,
                                    infoA,infoB,phis2,et,caller)
    rimvid=kernel.shapes[eid].children[1]
    return (axis=axis,o=o,R=R,rho=r,rim=(R,0.0),X=X,Y=Y,
            rimvid=rimvid,rim_vpos=vert_pos[rimvid],
            fA=fA,fB=fB,infoA=infoA,infoB=infoB,phs=φs,
            sts=sts2,tan_uv=tan_uv,rim_uv=rim_uv)
end

# One knot insertion (Boehm) into a degree-p B-spline: knots `U`, 2-D poles
# `P`; returns the refined knots and poles of the same curve.
function _fillet_insert_knot(U,p,P,u)
    k=searchsortedlast(U,u)
    # at the domain's right end take the span to its left (same curve)
    k>length(P) && (k=searchsortedfirst(U,u)-1)
    Q=Vector{NTuple{2,Float64}}(undef,length(P)+1)
    for i in eachindex(Q)
        Q[i]=if i<=k-p
            P[i]
        elseif i>=k+1
            P[i-1]
        else
            α=(u-U[i])/(U[i+p]-U[i])
            ((1-α)*P[i-1][1]+α*P[i][1],(1-α)*P[i-1][2]+α*P[i][2])
        end
    end
    return vcat(U[1:k],u,U[k+1:end]),Q
end

# The trace of a swept fillet's tangent curve on its kept face `fid`: the
# periodic cubic through the station uv values on the knots of the tangent
# curve itself (`_occ_fillet_sweep_edge`), so on a plane (affine chart) its
# image is that curve exactly. On a periodic face the trace winds once: the
# wind is carried linearly (cubic B-splines reproduce it from its values at
# the Greville abscissae (k−2)·h) and only the periodic remainder is
# interpolated. The curve is clamped at 0 and 2π by knot insertion, its end
# poles set to the trace's end values (the start on the domain bound the
# winding leaves from, one period further at the end), so the wire's
# corners on the face stay exact. (A pchip through the same values left the
# caps of the t19 loft 2.4e-3 off the tangent curves.)
function _occ_fillet_sweep_trace(s,fid,caller)
    info=fid==s.fA ? s.infoA : s.infoB
    N=length(s.sts)
    ser=NTuple{2,Float64}[fid==s.fA ? st.uvA : st.uvB for st in s.sts]
    h=_OCC_TWO_PI/N; d=info.perdim; wind=0.0
    qe=ser[1]
    if d!=0
        sgn=sign(ser[end][d]-ser[1][d])
        u0=sgn>=0 ? info.lo[d] : info.hi[d]
        q0=ser[1][d]
        ser=[d==1 ? (u0+q[1]-q0,q[2]) : (q[1],u0+q[2]-q0) for q in ser]
        qe=d==1 ? (ser[1][1]+sgn*info.period,ser[1][2]) :
                  (ser[1][1],ser[1][2]+sgn*info.period)
        wind=sgn*info.period/_OCC_TWO_PI
    else
        qe=ser[1]
    end
    base=d==0 ? 0.0 : ser[1][d]
    lin(t)=d==1 ? (base+wind*t,0.0) : d==2 ? (0.0,base+wind*t) : (0.0,0.0)
    res=NTuple{4,Float64}[]
    for (i,q) in enumerate(ser)
        L=lin((i-1)*h)
        push!(res,(q[1]-L[1],q[2]-L[2],0.0,0.0))
    end
    poles=_fillet_periodic_poles(res,caller)
    cps=NTuple{2,Float64}[]
    for k in 1:N+3
        q=poles[mod(k-2,N)+1]; L=lin((k-2)*h)
        push!(cps,(q[1]+L[1],q[2]+L[2]))
    end
    U=_fillet_periodic_knots(N)
    a,b=U[4],U[N+4]               # the domain ends, 0 and N·(2π/N)
    for u in (a,a,a,b,b,b)
        U,cps=_fillet_insert_knot(U,3,cps,u)
    end
    # keep the clamped part: knots a⁴ … b⁴, poles 4 … N+6
    i0=findfirst(==(a),U); i1=findlast(==(b),U)
    U=U[i0:i1]; cps=cps[4:N+6]
    length(U)==length(cps)+4 || throw(ArgumentError(
        "$caller: fillet trace clamping failed"))
    cps[1]=ser[1]; cps[end]=qe
    return (spl2d=(U,3,cps),)
end

# Largest distance between a swept fillet's tangent curves and their traces
# on the kept faces, sampled at quarter steps between the stations.
function _occ_fillet_sweep_gap(s,caller)
    gap=0.0
    for (fid,key,info) in ((s.fA,:TA,s.infoA),(s.fB,:TB,s.infoB))
        curve=_occ_fillet_sweep_edge(NTuple{3,Float64}[getproperty(st,key)
                                     for st in s.sts]).curve
        pc=_occ_fillet_sweep_trace(s,fid,caller)
        N=length(s.sts)
        for i in 1:N, f in (0.25,0.5,0.75)
            t=(i-1+f)*_OCC_TWO_PI/N
            uv=_occ_pcurve_d0(pc,t)
            P=_occ_surface_point(info.sg,uv[1],uv[2])
            gap=max(gap,_occ_modulus(_occ3_sub(P,first(_model_occ_curve_d2(curve,t)))))
        end
    end
    return gap
end

# `_occ_fillet_sweep_plan` with the accuracy certificate: each tangent curve
# must lie on its trace within 1e-7 of the rim's size. The gap falls as N⁻⁴
# (cubic interpolation of a smooth trace: t19 rim of radius 0.5, 1.2e-5 at
# 24 stations, 4.5e-8 at 96), so the station count goes straight to the one
# that should reach the tolerance, at most 384; beyond, the fillet is
# refused (a gapped solid is never returned).
function _occ_fillet_sweep_certified(kernel,eg,eid,fids,frev_of,vert_pos,
                                     wires_of,et,r,caller)
    tol=1e-7*max(eg.r,r)
    N=_OCC_FILLET_SWEEP_N; Nmax=16*_OCC_FILLET_SWEEP_N
    while true
        spec=_occ_fillet_sweep_plan(kernel,eg,eid,fids,frev_of,vert_pos,
                                    wires_of,et,r,caller;N)
        gap=_occ_fillet_sweep_gap(spec,caller)
        gap<=tol && return spec
        N>=Nmax && throw(ArgumentError(
            "$caller: fillet on Curve[$et]: its tangent curves stay $gap " *
            "off their faces with $N stations (tolerance $tol) — refused"))
        N=min(Nmax,N*2^max(1,ceil(Int,log2(gap/tol)/4)))
    end
end

# A loft seam is affine in one parameter and has two traces on the
# periodic face. Recover the cut parameter directly from the tangent's
# UV coordinate. Reprojecting the same vertex in 3D introduces a second,
# slightly different corner and a backtracking segment in the UV wire.
function _occ_fillet_seam_param(g,point,traces,uv)
    if traces!==nothing && traces.fwd!==nothing && traces.rev!==nothing &&
            traces.fwd!==traces.rev && hasproperty(traces.fwd,:lin2d)
        o,d=traces.fwd.lin2d
        if iszero(d[1]) != iszero(d[2])
            k=iszero(d[1]) ? 2 : 1
            t=(uv[k]-o[k])/d[k]
            g.t0<=t<=g.t1 && return t
        end
    end
    return _occ_2df_param(g,point)
end

# Publish the swept fillets: tangent NURBS edges replace the rims on
# the kept faces (wires/pcurves/vertex_uv re-bound on fresh shapes —
# plane records demote to their trimmed-tensor form so the curved
# boundary keeps a surface parametrization), meridian seam arcs and
# tensor pipe faces bound like the torus path.
function _occ_fillet_sweep_rebuild!(m,kernel,specs,wires_of,frev_of,
                                   new_face2,shell_uses,caller)
    isempty(specs) && return nothing
    vmap=Dict{Tuple{UInt64,UInt64},Tuple{UInt64,NTuple{2,Float64}}}()
    sweep_faces=Dict{Tuple{UInt64,UInt64},NamedTuple}()
    for (eid,s) in specs
        # Tangent edge records, one per incident face; both are
        # parameterized t ∈ [0,2π] starting at the seam azimuth φ_s.
        st0=s.sts[1]
        for (fid,key) in ((s.fA,:TA),(s.fB,:TB))
            pts=NTuple{3,Float64}[getproperty(st,key) for st in s.sts]
            rec=_occ_fillet_sweep_edge(pts)
            # Mint the vertex first — add_point internally reserves its
            # shape id against kernel.next_shape, which must already be
            # past every edge bound so far.
            vtx=getproperty(st0,key)
            vtag=_model_occ_add_point!(m,vtx[1],vtx[2],vtx[3])
            vnid=kernel.bindings[(0,vtag)]
            eidn=only(_model_occ_reserve_shapes(kernel,1,caller))
            etag=_model_occ_next_tag(kernel,1,-1,caller)
            _model_occ_bind_shape!(kernel,1,etag,eidn,
                _ModelOCCShape(1,(kind=:tensor_bspline,geometry=rec),
                               UInt64[vnid,vnid]))
            kernel.next_shape=eidn+UInt64(1)
            info=fid==s.fA ? s.infoA : s.infoB
            uv0=getproperty(st0,fid==s.fA ? :uvA : :uvB)
            # Vertex uv on this face: the seam vertex sits at both ends
            # of the closed tangent trace — store the trailing domain
            # bound like the loft's u=hi convention, or the raw uv when
            # the face is not periodic.
            vuv=uv0
            if info.perdim!=0
                d=info.perdim
                ser=s.tan_uv[fid]
                sgn=sign(ser[end][d]-ser[1][d])
                uend=sgn>=0 ? info.hi[d] : info.lo[d]
                vuv=d==1 ? (uend,uv0[2]) : (uv0[1],uend)
            end
            sweep_faces[(fid,eid)]=(eid_new=eidn,etag=etag,vid=vnid,
                                    vtag=vtag,vuv=vuv)
            vmap[(fid,s.rimvid)]=(vnid,vuv)
        end
    end
    # Kept faces: swap rim uses for the tangent edges, truncate seam
    # edges at the tangent vertices, rekey pcurves/vertex_uv, rebind.
    dirty=Set{UInt64}(fid for (fid,_) in keys(sweep_faces))
    for fid in dirty
        fgsh=kernel.shapes[fid]; fg=fgsh.geometry.geometry
        ftag=_model_occ_shape_tag(kernel,fid,caller)
        ispl=fg.occ===:plane
        pco=hasproperty(fg,:pcurves) ? copy(fg.pcurves) :
            Dict{Int,NamedTuple}()
        vuvo=hasproperty(fg,:vertex_uv) ? copy(fg.vertex_uv) :
            Dict{Int,NTuple{2,Float64}}()
        new_wids=UInt64[]
        # A parametric seam appears twice in the same wire — both uses
        # must reference the ONE truncated edge entity.
        truncmap=Dict{UInt64,UInt64}()
        for wid in wires_of[fid]
            uses=kernel.shapes[wid].geometry.uses
            changed=false; nuses=Tuple{UInt64,Bool}[]
            for (u,rev) in uses
                repl=get(sweep_faces,(fid,u),nothing)
                if repl!==nothing
                    push!(nuses,(repl.eid_new,rev)); changed=true
                    continue
                end
                ch=kernel.shapes[u].children
                start=get(vmap,(fid,ch[1]),nothing)
                stop=get(vmap,(fid,ch[2]),nothing)
                if start===nothing && stop===nothing
                    push!(nuses,(u,rev)); continue
                end
                changed=true
                neid=get(truncmap,u,nothing)
                if neid===nothing
                    g2=kernel.shapes[u].geometry.geometry
                    oldt=_model_occ_shape_tag(kernel,u,caller)
                    traces=get(pco,oldt,nothing)
                    c1=start===nothing ? ch[1] : start[1]
                    c2=stop===nothing ? ch[2] : stop[1]
                    tA=start===nothing ? g2.t0 : _occ_fillet_seam_param(g2,
                        kernel.shapes[c1].geometry.point,traces,start[2])
                    tB=stop===nothing ? g2.t1 : _occ_fillet_seam_param(g2,
                        kernel.shapes[c2].geometry.point,traces,stop[2])
                    tA<tB-1e-12 || throw(ArgumentError(
                        "$caller: fillet truncation inverts an edge " *
                        "of Surface[$ftag]"))
                    rec=merge(g2,(t0=tA,t1=tB))
                    hasproperty(rec,:native_geometry) && (rec=merge(rec,
                        (native_geometry=merge(rec.native_geometry,
                            (t0=tA,t1=tB)),)))
                    neid=only(_model_occ_reserve_shapes(kernel,1,caller))
                    netag=_model_occ_next_tag(kernel,1,-1,caller)
                    _model_occ_bind_shape!(kernel,1,netag,neid,
                        _ModelOCCShape(1,
                            (kind=kernel.shapes[u].geometry.kind,
                             geometry=rec),UInt64[c1,c2]))
                    kernel.next_shape=neid+UInt64(1)
                    truncmap[u]=neid
                    haskey(pco,oldt) && (pco[netag]=pop!(pco,oldt))
                end
                push!(nuses,(neid,rev))
            end
            if changed
                wt=_occ_wire_from_uses!(m,nuses,caller)
                push!(new_wids,kernel.bindings[(-1,wt)])
            else
                push!(new_wids,wid)
            end
        end
        # Tangent-edge pcurves: the periodic trace on the tangent curve's
        # own knots (`_occ_fillet_sweep_trace`).
        for ((ffid,ueid),repl) in sweep_faces
            ffid===fid || continue
            s=specs[ueid]
            pc=_occ_fillet_sweep_trace(s,fid,caller)
            delete!(pco,_model_occ_shape_tag(kernel,ueid,caller))
            pco[repl.etag]=(fwd=pc,rev=nothing)
            ovt=_model_occ_shape_tag(kernel,
                kernel.shapes[ueid].children[1],caller)
            haskey(vuvo,ovt) && delete!(vuvo,ovt)
            vuvo[repl.vtag]=repl.vuv
        end
        # Rebind: planes demote to the trimmed degree-1 tensor patch
        # over the stored frame (the loft cap fallback), other records
        # keep their geometry with the new pcurve/vertex_uv tables.
        if ispl
            ulo,uhi=fg.uvb[1][1],fg.uvb[2][1]
            vlo,vhi=fg.uvb[1][2],fg.uvb[2][2]
            ctrl=Matrix{NTuple{3,Float64}}(undef,2,2)
            wts=ones(Float64,2,2)
            for (i,uu) in enumerate((ulo,uhi)),
                    (j,vv) in enumerate((vlo,vhi))
                p=fg.center .+ uu.*fg.X .+ vv.*fg.Y
                ctrl[i,j]=(p[1],p[2],p[3])
            end
            patch=NURBS.NURBSSurface(1,1,Float64[ulo,ulo,uhi,uhi],
                Float64[vlo,vlo,vhi,vhi],ctrl,wts)
            # plane_rec keeps the analytic frame for the measure fast
            # path, but its pcurve table must be the rebuilt one — the
            # wire's new tangent edges carry fresh tags.
            newgeo=(occ=:tensor_bspline,
                patch=_ModelNURBSSurface(:bspline,patch),
                pcurves=pco,vertex_uv=vuvo,
                reversed=get(fg,:reversed,false),
                trimmed=true,
                plane_rec=merge(fg,(pcurves=pco,)))
            nft=_model_occ_next_tag(kernel,2,-1,caller)
            nfid=only(_model_occ_reserve_shapes(kernel,1,caller))
            _model_occ_bind_shape!(kernel,2,nft,nfid,
                _ModelOCCShape(2,(kind=:tensor_bspline,geometry=newgeo),
                               new_wids))
            kernel.next_shape=nfid+UInt64(1)
            new_face2[fid]=(nfid,frev_of[fid])
        else
            # The rebuilt wire bounds a sub-region of the patch's knot
            # domain (the strip between the two tangent traces, split by
            # the truncated seam) — the measure and uv-mesher paths must
            # take the trimmed-CDT route, not the full-domain integral.
            newgeo=merge(fg,(pcurves=pco,trimmed=true))
            newgeo=merge(newgeo,(vertex_uv=vuvo,))
            # An already-demoted cap carries `plane_rec` for the measure
            # fast path; its nested pcurve table is keyed by the same
            # edge tags and must be rebuilt alongside the face's own.
            if hasproperty(newgeo,:plane_rec) &&
                    hasproperty(newgeo.plane_rec,:pcurves)
                newgeo=merge(newgeo,(plane_rec=
                    merge(newgeo.plane_rec,(pcurves=pco,)),))
            end
            nft=_model_occ_next_tag(kernel,2,-1,caller)
            nfid=only(_model_occ_reserve_shapes(kernel,1,caller))
            _model_occ_bind_shape!(kernel,2,nft,nfid,
                _ModelOCCShape(2,(kind=fgsh.geometry.kind,
                                  geometry=newgeo),new_wids))
            kernel.next_shape=nfid+UInt64(1)
            new_face2[fid]=(nfid,frev_of[fid])
        end
    end
    # Pipe fillet faces — one per swept rim, 4-use periodic wire like
    # the torus fillet face.
    for (eid,s) in specs
        N=length(s.sts)
        h=_OCC_TWO_PI/N
        # Meridian arc control rows in homogeneous space.
        rows=[NTuple{4,Float64}[],NTuple{4,Float64}[],
              NTuple{4,Float64}[]]
        dphi0=s.sts[1].dφ
        for st in s.sts
            w=cos(st.dφ/2)
            e1=_occ_dir(_arc_sub(st.TA,st.C))
            e2=_occ_dir(_arc_sub(st.TB,st.C))
            mid=_occ_dir(_occ3_add(e1,e2))
            cp=_occ3_add(st.C,_occ3_scale(mid,s.rho/w))
            push!(rows[1],(st.TA[1],st.TA[2],st.TA[3],1.0))
            push!(rows[2],(cp[1]*w,cp[2]*w,cp[3]*w,w))
            push!(rows[3],(st.TB[1],st.TB[2],st.TB[3],1.0))
        end
        nets=[_fillet_periodic_poles(rows[j],caller) for j in 1:3]
        # Abscissa convention: S(u) interpolates controls[k] at
        # u=(k−2)·h, so the net is rotated one pole to put station 1 —
        # the seam azimuth φ_s — at u=0, where the seam arc's pcurve
        # claims it.
        controls=Matrix{NTuple{3,Float64}}(undef,N+3,3)
        wmat=Matrix{Float64}(undef,N+3,3)
        for i in 0:N+2, j in 1:3
            q=nets[j][mod(i-1,N)+1]
            controls[i+1,j]=(q[1]/q[4],q[2]/q[4],q[3]/q[4])
            wmat[i+1,j]=q[4]
        end
        surf=NURBS.NURBSSurface(3,2,_fillet_periodic_knots(N),
            Float64[0,0,0,1,1,1],controls,wmat)
        rA=sweep_faces[(s.fA,eid)]; rB=sweep_faces[(s.fB,eid)]
        # Meridian seam arc at φ_s: circle centred on the ball with the
        # tangent direction frame.
        B0=s.sts[1].C
        xa=_occ_dir(_arc_sub(s.sts[1].TA,B0))
        ya_raw=_arc_sub(s.sts[1].TB,B0)
        ya=_occ_dir(_arc_sub(ya_raw,
            _occ3_scale(xa,_dot3(ya_raw,xa))))
        seam_rec=(occ=:circle,center=B0,n=_occ_cross(xa,ya),
                  X=xa,Y=ya,r=s.rho,t0=0.0,t1=dphi0)
        seid=only(_model_occ_reserve_shapes(kernel,1,caller))
        setag=_model_occ_next_tag(kernel,1,-1,caller)
        _model_occ_bind_shape!(kernel,1,setag,seid,
            _ModelOCCShape(1,(kind=:circle,geometry=seam_rec),
                           UInt64[rA.vid,rB.vid]))
        kernel.next_shape=seid+UInt64(1)
        etagA=rA.etag; etagB=rB.etag
        seam_map=_ModelOCCConicReparam(Float64[0.0,dphi0],
                                       Float64[tan(dphi0/4)])
        pc=Dict{Int,NamedTuple}(
            etagA=>(fwd=(lin2d=((0.0,0.0),(1.0,0.0)),),rev=nothing),
            etagB=>(fwd=(lin2d=((0.0,1.0),(1.0,0.0)),),rev=nothing),
            # the seam is the station arc, whose rational parameter is
            # the tangent half-angle map of its angle (a linear v was up
            # to 3e-3 off along the arc)
            setag=>(fwd=(tan2dv=(seam_map,_OCC_TWO_PI,0.0,1.0/dphi0),),
                    rev=(tan2dv=(seam_map,0.0,0.0,1.0/dphi0),)))
        wuses=Tuple{UInt64,Bool}[(rB.eid_new,true),(seid,true),
                                 (rA.eid_new,false),(seid,false)]
        wt=_occ_wire_from_uses!(m,wuses,caller)
        wid2=kernel.bindings[(-1,wt)]
        # Outward sign: the raw Su×Sv should point away from the ball
        # centre — the pipe surface's material side faces the tube.
        bare=(patch=_ModelNURBSSurface(:bspline,surf),)
        pmid=_occ_surface_point(bare,Float64(π),0.5)
        _,fdu,fdv=_occ_surface_d1(bare,Float64(π),0.5)
        fn=_occ_cross(fdu,fdv)
        Bout=s.sts[div(N,2)+1].C
        frev=_dot3(fn,_arc_sub(pmid,Bout))<0
        vuv=Dict{Int,NTuple{2,Float64}}(
            rA.vtag=>(_OCC_TWO_PI,0.0),rB.vtag=>(_OCC_TWO_PI,1.0))
        nft=_model_occ_next_tag(kernel,2,-1,caller)
        nfid=only(_model_occ_reserve_shapes(kernel,1,caller))
        _model_occ_bind_shape!(kernel,2,nft,nfid,
            _ModelOCCShape(2,(kind=:tensor_bspline,
                geometry=(occ=:tensor_bspline,
                    patch=_ModelNURBSSurface(:bspline,surf),
                    pcurves=pc,vertex_uv=vuv,reversed=frev)),
                UInt64[wid2]))
        kernel.next_shape=nfid+UInt64(1)
        push!(shell_uses,(nfid,frev))
    end
    return nothing
end

# A fillet rebuilds faces and releases the old shell before its later
# checks (mixed rim kinds, corner blends) can still refuse the request.
_model_occ_fillet(m::GeoModel,args...;kwargs...)=_model_occ_transaction(
    ()->_model_occ_fillet_build(m,args...;kwargs...),m)

function _model_occ_fillet_build(m::GeoModel,volume_tags,curve_tags,radii;
                           caller="OCC.fillet")
    kernel=m.occ_kernel
    rs=radii isa AbstractVector ? Float64[Float64(r) for r in radii] :
        fill(Float64(radii),length(curve_tags))
    # `OCC_Internals::_fillet`: one radius serves every curve
    length(rs)==1 && (rs=fill(rs[1],length(curve_tags)))
    length(rs)==2length(curve_tags) && throw(ArgumentError(
        "$caller: two radii per curve (a radius that varies along the curve) are not supported"))
    length(rs)==length(curve_tags) || throw(ArgumentError(
        "$caller: radii and curveTags must have the same length"))
    all(>(0.0),rs) || throw(ArgumentError(
        "$caller: fillet radii must be positive"))
    # The builder takes each edge once (Gmsh 4.15.2 ignores a repeat); a
    # repeated curve registered twice at its corners and failed.
    keep=_occ_first_occurrences(curve_tags,caller)
    curve_tags=curve_tags[keep]; rs=rs[keep]
    # Every volume is planned before any is rebuilt (the transaction
    # restores the model when a rebuild still refuses).
    vts,vids,groups=_occ_blend_groups(kernel,volume_tags,curve_tags,caller)
    plans=Any[]
    for (vt,vid,g) in zip(vts,vids,groups)
        push!(plans,isempty(g) ? nothing :
            _occ_fillet_plan(kernel,vid,vt,curve_tags[g],rs[g],g,caller))
    end
    # A same-face seam edge is skipped per-edge (OCC `Add` treats it as
    # unsuitable); when nothing requested was suitable, OCC reports "no
    # suitable edges for chamfer or fillet".
    all(isnothing,plans) && throw(ArgumentError(
        "$caller: no valid edges to fillet"))
    orders=Any[]
    for p in plans
        push!(orders,p===nothing ? nothing :
            _occ_fillet_apply!(m,kernel,p,caller))
    end
    firsts=Int[p===nothing ? 0 : p.first for p in plans]
    return _occ_blend_retag!(m,kernel,vts,vids,firsts,orders,caller)
end

# One volume's fillet: the face, edge and vertex maps of the solid, the blend
# of each of its edges (`ranks`: their indices in the request), the corners,
# the strip-overrun certificates and the explorer snapshot. Reads the kernel
# only; nothing when every edge is a parametric seam.
function _occ_fillet_plan(kernel,vid,vt,curve_tags,rs,ranks,caller)
    fnormals=Dict{UInt64,NTuple{3,Float64}}()
    fcenters=Dict{UInt64,NTuple{3,Float64}}()
    edge_faces=Dict{UInt64,Vector{UInt64}}()
    vert_edges=Dict{UInt64,Vector{UInt64}}()
    vert_pos=Dict{UInt64,NTuple{3,Float64}}()
    wire_of=Dict{UInt64,UInt64}()
    wires_of=Dict{UInt64,Vector{UInt64}}()
    frev_of=Dict{UInt64,Bool}()
    planes=NTuple{3,Float64}[]; bs=Float64[]
    shell_uses=copy(kernel.shapes[
        kernel.shapes[vid].children[1]].geometry.uses)
    isplane=Dict{UInt64,Bool}()
    for (fid,rev) in shell_uses
        frev_of[fid]=rev
        fg=kernel.shapes[fid].geometry
        isplane[fid]=get(fg.geometry,:occ,nothing)===:plane
        if isplane[fid]
            σ=rev ? -1.0 : 1.0
            n=_occ3_scale(fg.geometry.axis,σ)
                n=_occ3_scale(n,1.0/_occ_modulus(n))
            fnormals[fid]=n; fcenters[fid]=fg.geometry.center
            push!(planes,n); push!(bs,_dot3(n,fg.geometry.center))
        end
        wlist=kernel.shapes[fid].children
        wires_of[fid]=wlist
        wire_of[fid]=wlist[1]
        for wid in wlist, (u,_) in kernel.shapes[wid].geometry.uses
            push!(get!(edge_faces,u,UInt64[]),fid)
            for c in kernel.shapes[u].children
                push!(get!(vert_edges,c,UInt64[]),u)
                vert_pos[c]=kernel.shapes[c].geometry.point
            end
        end
    end
    # The half-space boundedness/orientation certificate needs every
    # face planar — a curved shell's planar subset needn't bound a
    # region, so the check (and the inward-flip retry) stays limited
    # to the all-planar case it was designed for.
    if all(values(isplane))
        overs=_occ_halfspace_verts(planes,bs)
        if isempty(overs)
            planes=[(.-n) for n in planes]; bs=(.-bs)
            fnormals=Dict(k=>(.-v) for (k,v) in fnormals)
            overs=_occ_halfspace_verts(planes,bs)
            isempty(overs) && throw(ArgumentError(
                "$caller: Volume[$vt] faces bound an empty body"))
        end
    end
    fil_verts=Set{UInt64}()
    circ_verts=Set{UInt64}()
    # Requested straight edges (and their request rank): two or three
    # of them meeting at a vertex make a corner blend.
    line_req=Dict{UInt64,Float64}()
    line_rank=Dict{UInt64,Int}()
    for (k,(ct,r)) in enumerate(zip(curve_tags,rs))
        eid=get(kernel.bindings,(1,abs(_model_occ_requested_tag(ct,
            caller))),nothing)
        eid===nothing && continue
        fids=get(edge_faces,eid,nothing)
        (fids===nothing || length(fids)!=2 || fids[1]==fids[2]) && continue
        get(kernel.shapes[eid].geometry.geometry,:occ,nothing)===:line ||
            continue
        haskey(line_req,eid) && continue
        line_req[eid]=r; line_rank[eid]=ranks[k]
    end
    corners=Dict{UInt64,_OCCFilletCorner}()
    # oblique ends: the plane sections a gap on an end face takes
    ell_gap=Dict{Tuple{UInt64,UInt64},Tuple{NTuple{3,Float64},
        NTuple{3,Float64},Float64}}()
    plane_ends=Dict{Tuple{UInt64,UInt64},_OCCFilletPlaneEnd}()
    trunc=Dict{Tuple{UInt64,UInt64},NTuple{3,Float64}}()
    tangent=Dict{Tuple{UInt64,UInt64},Dict{UInt64,NTuple{3,Float64}}}()
    arc_at=Dict{Tuple{UInt64,UInt64},NTuple{3,Float64}}()
    fillet_of=Dict{UInt64,NamedTuple}()
    circ_specs=Dict{UInt64,NamedTuple}()
    sweep_specs=Dict{UInt64,NamedTuple}()
    first_used=0
    for (k,(ct,r)) in enumerate(zip(curve_tags,rs))
        et=abs(_model_occ_requested_tag(ct,caller))
        eid=get(kernel.bindings,(1,et),nothing)
        eid===nothing && throw(ArgumentError(
            "$caller: unknown OCC Curve[$et]"))
        fids=get(edge_faces,eid,nothing)
        (fids===nothing || length(fids)!=2) && throw(ArgumentError(
            "$caller: Curve[$et] is not an edge shared by two " *
            "faces of Volume[$vt]"))
        eg=kernel.shapes[eid].geometry.geometry
        # a loft's polynomial section stands for the circle it
        # approximates (within 9e-8)
        hasproperty(eg,:approx_of) && (eg=eg.approx_of)
        eocc=get(eg,:occ,nothing)
        # Parametric seams bound the same face twice — a periodic
        # parametrization line or a degenerate meridian arc, not a
        # material edge. OCC's fillet builder skips them silently
        # (a smooth G1 edge carries no blend); mirror that for any
        # curve kind.
        if fids[1]==fids[2]
            continue
        end
        first_used==0 && (first_used=ranks[k])
        if eocc===:circle
            for vv in unique(kernel.shapes[eid].children)
                vv in fil_verts && throw(ArgumentError(
                    "$caller: filleted edges share a vertex — " *
                    "corner blends are unsupported"))
                push!(fil_verts,vv); push!(circ_verts,vv)
            end
            # Coaxial revolution faces get the exact torus path;
            # anything else with evaluators/pcurves (tensor
            # lofts, trimmed caps, off-axis analytics) takes the
            # swept rolling-ball path.
            anal(k)=k in (:plane,:cylinder,:cone,:sphere,:torus)
            kA=get(kernel.shapes[fids[1]].geometry.geometry,:occ,
                   nothing)
            kB=get(kernel.shapes[fids[2]].geometry.geometry,:occ,
                   nothing)
            if anal(kA) && anal(kB)
                circ_specs[eid]=_occ_fillet_circle_plan(
                    kernel,eg,eid,fids,frev_of,vert_pos,et,r,
                    caller)
            else
                sweep_specs[eid]=_occ_fillet_sweep_certified(
                    kernel,eg,eid,fids,frev_of,vert_pos,
                    wires_of,et,r,caller)
            end
            continue
        end
        eocc===:line || throw(ArgumentError(
            "$caller: fillet edge must be a line or a full circle " *
            "on coaxial revolution faces (Curve[$et] is occ=$eocc)"))
        t=_occ3_scale(eg.dir,1.0/_occ_modulus(eg.dir))
        va,vb=kernel.shapes[eid].children
        pa,pb=vert_pos[va],vert_pos[vb]
        em=_occ3_scale(_occ3_add(pa,pb),0.5)
        L=_occ_modulus(_occ3_sub(pb,pa))
        fA,fB=fids
        for f in (fA,fB)
            focc=get(kernel.shapes[f].geometry.geometry,:occ,nothing)
            isplane[f] || throw(ArgumentError(
                "$caller: Curve[$et] touches a non-planar face " *
                "(occ=$focc) — surface blends (ChFi3d) are unsupported"))
        end
        nA,nB=fnormals[fA],fnormals[fB]
        φ=acos(clamp(_dot3(nA,nB),-1.0,1.0))
        δ=π-φ
        (δ>0.05 && δ<π-0.05) || throw(ArgumentError(
            "$caller: degenerate dihedral on Curve[$et]"))
        leg=r/tan(δ/2)
        h=r/sin(δ/2)
        # A face's material lies left of its wire walked about the
        # face axis, so its interior at the edge is axis × (the edge's
        # direction in that wire). The edge is convex when each face's
        # interior runs below the other face's outward plane. (A probe
        # on the bisector of the outward normals passed for every edge,
        # and a concave edge was filleted as a convex one.)
        for (f,o) in ((fA,fB),(fB,fA))
            used=nothing
            for w in wires_of[f], (u,urev) in kernel.shapes[w].geometry.uses
                u==eid && (used=urev; break)
            end
            used===nothing && continue
            inward=_occ_cross(kernel.shapes[f].geometry.geometry.axis,
                              used ? _occ3_scale(t,-1.0) : t)
            _dot3(inward,fnormals[o])<0.0 || throw(ArgumentError(
                "$caller: Curve[$et] is a concave edge — " *
                "concave fillets are unsupported"))
        end
        nb=_occ3_add(nA,nB)
        bdir=_occ3_scale(nb,-1.0/_occ_modulus(nb))
        uA=_occ_cross(t,nA); uB=_occ_cross(t,nB)
        uA=_occ3_scale(uA,1.0/_occ_modulus(uA))
        uB=_occ3_scale(uB,1.0/_occ_modulus(uB))
        # Move into the other plane's material half-space. The origin
        # of a plane trimmed by an earlier chamfer can lie on the
        # edge or even outside the face.
        _dot3(uA, nB) > 0 && (uA = .-uA)
        _dot3(uB, nA) > 0 && (uB = .-uB)
        for vv in (va,vb)
            vv in circ_verts && throw(ArgumentError(
                "$caller: filleted edges share a vertex — " *
                "corner blends are unsupported"))
        end
        push!(fil_verts,va); push!(fil_verts,vb)
        ends=_OCCFilletEnd[]
        for vv in (va,vb)
            pv=vert_pos[vv]
            sibs=UInt64[]
            for s in vert_edges[vv]
                s!=eid && !(s in sibs) && push!(sibs,s)
            end
            length(sibs)>=2 || throw(ArgumentError(
                "$caller: Curve[$et] endpoint is not a simple " *
                "corner ($(length(sibs)) sibling edges)"))
            iA=findfirst(s->fA in edge_faces[s],sibs)
            iB=findfirst(s->fB in edge_faces[s],sibs)
            (iA===nothing || iB===nothing || iA==iB) && throw(
                ArgumentError(
                "$caller: broken corner topology on Curve[$et]"))
            sA=sibs[iA]; sB=sibs[iB]
            fC=only(f for f in edge_faces[sA] if f!=fA)
            isplane[fC] || throw(ArgumentError(
                "$caller: Curve[$et] corner touches a non-planar " *
                "face — surface blends (ChFi3d) are unsupported"))
            nC=fnormals[fC]
            if length(sibs)>2 || abs(_dot3(t,nC))<=1-1e-6
                # the blend ends on oblique end faces: plane sections
                # of its cylinder (`ChFi3d` trims the stripe there)
                ue=vv==va ? t : _occ3_scale(t,-1.0)
                s=_occ3_add(pv,_occ3_scale(bdir,h))
                pe=_occ_fillet_plane_end(kernel,vv,pv,eid,fA,fB,sA,sB,
                    ue,s,r,leg,uA,uB,edge_faces,vert_edges,fnormals,
                    isplane,line_req,et,caller)
                trunc[(sA,vv)]=pe.tA; trunc[(sB,vv)]=pe.tB
                for (x,q) in pe.cuts
                    trunc[(x,vv)]=q
                end
                for f in pe.faces
                    ell_gap[(f,vv)]=(s,ue,r)
                end
                plane_ends[(eid,vv)]=pe
                push!(ends,_OCCFilletEnd(vv,pe.tA,pe.tB,s,s,:planes,fC,
                    sA,sB))
                continue
            end
            oA=only(c for c in kernel.shapes[sA].children
                    if c!=vv)
            oB=only(c for c in kernel.shapes[sB].children
                    if c!=vv)
            dA=_occ3_sub(vert_pos[oA],pv)
            dB=_occ3_sub(vert_pos[oB],pv)
            lA=_occ_modulus(dA); lB=_occ_modulus(dB)
            dA=_occ3_scale(dA,1.0/lA); dB=_occ3_scale(dB,1.0/lB)
            (leg<lA-1e-9 && leg<lB-1e-9) || throw(ArgumentError(
                "$caller: fillet on Curve[$et] overruns an " *
                "adjacent edge"))
            filA=haskey(line_req,sA); filB=haskey(line_req,sB)
            ue=vv==va ? t : _occ3_scale(t,-1.0)
            s=_occ3_add(pv,_occ3_scale(bdir,h))
            if filA || filB
                # `ChFi3d` corner of two or three blends: the orthogonal,
                # equal-radius corner of a box-like solid (ellipse
                # between two cylinders, sphere among three)
                for (sx,fx) in ((sA,filA),(sB,filB))
                    fx || continue
                    line_req[sx]==r || throw(ArgumentError(
                        "$caller: corner blend of different radii at " *
                        "Curve[$et] is unsupported"))
                end
                (abs(_dot3(dA,dB))<1e-9 && abs(_dot3(dA,ue))<1e-9 &&
                 abs(_dot3(dB,ue))<1e-9) || throw(ArgumentError(
                    "$caller: corner blend at a non-orthogonal corner " *
                    "of Curve[$et] is unsupported"))
                kind=filA && filB ? :triple : :pair
                tA=filA ? _occ_fillet_corner_point(pv,dA,ue,r) :
                    _occ3_add(pv,_occ3_scale(dA,leg))
                tB=filB ? _occ_fillet_corner_point(pv,dB,ue,r) :
                    _occ3_add(pv,_occ3_scale(dB,leg))
                cen=_occ3_add(pv,_occ3_scale(_occ3_add(_occ3_add(dA,dB),
                    ue),r))
                filA || (trunc[(sA,vv)]=tA)
                filB || (trunc[(sB,vv)]=tB)
                c=get!(corners,vv) do
                    _OCCFilletCorner(vv,cen,UInt64[],
                        NTuple{3,Float64}[])
                end
                push!(c.edges,eid); push!(c.dirs,ue)
            else
                kind=:free
                tA=_occ3_add(pv,_occ3_scale(dA,leg))
                tB=_occ3_add(pv,_occ3_scale(dB,leg))
                cen=s
                trunc[(sA,vv)]=tA; trunc[(sB,vv)]=tB
                arc_at[(fC,vv)]=s
            end
            push!(ends,_OCCFilletEnd(vv,tA,tB,s,cen,kind,fC,sA,sB))
        end
        # Meeting corners can consume both ends of a tangent line.
        # Check before allocating points or edges for the new shell.
        for (p, q) in ((ends[1].tA, ends[2].tA), (ends[1].tB, ends[2].tB))
            _dot3(_occ3_sub(q, p), t) > _OCC_CONFUSION || throw(ArgumentError(
                "$caller: fillet on Curve[$et] collapses or inverts a tangent edge"))
        end
        tA_of=Dict{UInt64,NTuple{3,Float64}}()
        tB_of=Dict{UInt64,NTuple{3,Float64}}()
        for e in ends
            tA_of[e.v]=e.tA; tB_of[e.v]=e.tB
        end
        tangent[(fA,eid)]=tA_of
        tangent[(fB,eid)]=tB_of
        fillet_of[eid]=(t=t,pa=pa,pb=pb,va=va,vb=vb,r=r,
                        bdir=bdir,fA=fA,fB=fB,ends=ends)
    end
    # only parametric seams: this volume stays as it is
    isempty(fillet_of) && isempty(circ_specs) &&
        isempty(sweep_specs) && return nothing
    # Strip-overrun certificates for the circle fillets, now that
    # every filleted rim on each face is known.
    for (eid,s) in circ_specs
        et=_model_occ_shape_tag(kernel,eid,caller)
        for (fid,p,other,T,leg) in ((s.fA,s.pA,s.pB,s.TA,s.legA),
                                    (s.fB,s.pB,s.pA,s.TB,s.legB))
            extra=NTuple{2,Float64}[]
            for (eid2,s2) in circ_specs
                eid2===eid && continue
                s2.fA===fid && push!(extra,s2.TA)
                s2.fB===fid && push!(extra,s2.TB)
            end
            _occ_fillet_overrun(kernel,fid,eid,p,s.rim,other.nin,leg,
                extra,s.axis,s.o,wires_of,et,caller)
        end
    end
    # uv-strip overruns for the swept fillets: every other boundary
    # of each kept face and every other tangent trace on it must
    # stay clear of the strip the fillet removes.
    for (eid,s) in sweep_specs
        et=_model_occ_shape_tag(kernel,eid,caller)
        for fid in (s.fA,s.fB)
            _occ_fillet_sweep_overrun(kernel,fid,eid,s,sweep_specs,
                wires_of,et,caller)
        end
    end
    snap=_occ_explorer_snapshot(kernel,vid)
    # the blended edges in request order (a corner's pivot is its first)
    blended=sort!(collect(keys(fillet_of)),by=e->line_rank[e])
    append!(blended,keys(circ_specs)); append!(blended,keys(sweep_specs))
    return (vid=vid,vt=vt,first=first_used,snap=snap,blended=blended,
            vert_pos=vert_pos,corners=corners,plane_ends=plane_ends,
            fillet_of=fillet_of,line_req=line_req,line_rank=line_rank,
            fnormals=fnormals,tangent=tangent,trunc=trunc,arc_at=arc_at,
            ell_gap=ell_gap,shell_uses=shell_uses,wires_of=wires_of,
            isplane=isplane,frev_of=frev_of,circ_specs=circ_specs,
            sweep_specs=sweep_specs)
end

# Rebuild one planned fillet: the new points, edges and faces, the shell
# and the explorer order the numbering takes (nothing without straight
# blends, which keeps the closure order).
function _occ_fillet_apply!(m::GeoModel,kernel,plan,caller)
    (; vid,vt,snap,blended,vert_pos,corners,plane_ends,fillet_of,
       line_req,line_rank,fnormals,tangent,trunc,arc_at,ell_gap,
       shell_uses,wires_of,isplane,frev_of,circ_specs,sweep_specs)=plan
    # ── rebuild geometry ─────────────────────────────────────────
    # Kept corners and edges stay the solid's own: the rebuilt faces
    # use them instead of coincident copies (a copy left the shell open
    # along every kept edge of a rebuilt face).
    ptag=Dict{NTuple{3,Float64},Int}(
        vert_pos[v]=>_model_occ_shape_tag(kernel,v,caller)
        for v in keys(vert_pos))
    arc_centers=Set{Int}()
    function _pt(p)
        haskey(ptag,p) && return ptag[p]
        if !isempty(corners) || !isempty(plane_ends)
            # corner points reached from two blends may differ in the
            # last bit
            for (q,tg) in ptag
                _occ_modulus(_occ3_sub(p,q))<=1e-12 && return tg
            end
        end
        ptag[p]=_model_occ_add_point!(m,p[1],p[2],p[3])
    end
    line_id=Dict{NTuple{2,UInt64},UInt64}()
    function _line(p0,p1)
        i0=kernel.bindings[(0,_pt(p0))]
        i1=kernel.bindings[(0,_pt(p1))]
        key=i0<i1 ? (i0,i1) : (i1,i0)
        id=get!(line_id,key) do
            lt=_model_occ_add_line!(m,_pt(p0),_pt(p1))
            kernel.bindings[(1,lt)]
        end
        # rev: stored children order vs requested traversal
        id, kernel.shapes[id].children[1]!=i0
    end
    arc_id=Dict{Tuple{UInt64,UInt64,UInt64},UInt64}()
    function _arc(p0,p1,cen)
        i0=kernel.bindings[(0,_pt(p0))]
        i1=kernel.bindings[(0,_pt(p1))]
        ic=kernel.bindings[(0,_pt(cen))]
        key=i0<i1 ? (i0,i1,ic) : (i1,i0,ic)
        id=get!(arc_id,key) do
            push!(arc_centers,_pt(cen))
            at=_model_occ_add_circle_arc!(m,_pt(p0),_pt(cen),
                                          _pt(p1))
            kernel.bindings[(1,at)]
        end
        id, kernel.shapes[id].children[1]!=i0
    end
    # the intersection of two blends at a two-blend corner: a quarter
    # ellipse from the corner point P on their common face to the point
    # Q on the unblended edge (`IntAna_QuadQuadGeo` of the cylinders)
    function _ell(P,Q,cen)
        i0=kernel.bindings[(0,_pt(P))]
        i1=kernel.bindings[(0,_pt(Q))]
        key=i0<i1 ? (i0,i1,UInt64(0)) : (i1,i0,UInt64(0))
        id=get!(arc_id,key) do
            _occ_fillet_add_ellipse!(kernel,
                kernel.shapes[i0].geometry.point,
                kernel.shapes[i1].geometry.point,cen,i0,i1,caller)
        end
        id, kernel.shapes[id].children[1]!=i0
    end
    # a plane section of a blend's cylinder (an oblique end face)
    function _pell(P,Q,s,t,r,n)
        i0=kernel.bindings[(0,_pt(P))]
        i1=kernel.bindings[(0,_pt(Q))]
        key=i0<i1 ? (i0,i1,UInt64(1)) : (i1,i0,UInt64(1))
        id=get!(arc_id,key) do
            _occ_fillet_plane_ellipse!(kernel,
                kernel.shapes[i0].geometry.point,
                kernel.shapes[i1].geometry.point,i0,i1,s,t,r,n,caller)
        end
        id, kernel.shapes[id].children[1]!=i0
    end
    end_edge=Dict{Tuple{UInt64,UInt64},UInt64}()
    # Bind the boundary of each cylinder in its own directions before
    # the adjacent planes reuse these edges in either direction.
    for eid in blended
        haskey(fillet_of, eid) || continue
        spec = fillet_of[eid]
        e0, e1 = spec.ends
        lidA, _ = _line(e0.tA, e1.tA)
        lidB, _ = _line(e0.tB, e1.tB)
        for lid in (lidA, lidB)
            _occ_fillet_tangent!(kernel, lid, e0.s, spec.t)
        end
        end_uses = Vector{Tuple{UInt64,Bool}}[]
        for e in (e0, e1)
            eu = Tuple{UInt64,Bool}[]
            if e.kind === :pair
                if haskey(line_req, e.sA)
                    push!(eu, _ell(e.tA, e.tB, e.cen))
                else
                    i, d = _ell(e.tB, e.tA, e.cen)
                    push!(eu, (i, !d))
                end
            elseif e.kind === :planes
                for (f, P, Q) in plane_ends[(eid, e.v)].segs
                    push!(eu, _pell(P, Q, e.s,
                        e.v == spec.va ? spec.t : _occ3_scale(spec.t, -1.0),
                        spec.r, fnormals[f]))
                end
            else
                push!(eu, _arc(e.tA, e.tB, e.cen))
            end
            push!(end_uses, eu)
            end_edge[(eid, e.v)] = eu[1][1]
        end
        fillet_of[eid] = merge(spec, (; lidA, lidB, end_uses))
    end
    new_face=Dict{UInt64,Int}()
    # Each wire of a face is rebuilt only when a fillet touches it; the
    # face keeps its other wires (holes) as they are. Rebuilding the
    # first wire alone dropped the holes of every face it remade.
    function wire_dirty(fid,uses)
        for (u,_) in uses
            haskey(tangent,(fid,u)) && return true
            for c in kernel.shapes[u].children
                (haskey(trunc,(u,c)) || haskey(arc_at,(fid,c)) ||
                 haskey(ell_gap,(fid,c))) && return true
            end
        end
        return false
    end
    for (fid,_) in shell_uses
        any(wid->wire_dirty(fid,kernel.shapes[wid].geometry.uses),
            wires_of[fid]) || continue
        focc=get(kernel.shapes[fid].geometry.geometry,:occ,nothing)
        isplane[fid] || throw(ArgumentError(
            "$caller: fillet truncates an edge of a non-planar face " *
            "(occ=$focc) — surface blends are unsupported"))
        face_wires=Int[]
        for wid in wires_of[fid]
            uses=kernel.shapes[wid].geometry.uses
            if !wire_dirty(fid,uses)
                push!(face_wires,_model_occ_shape_tag(kernel,wid,caller))
                continue
            end
            segs=Any[]
            prev_end=nothing
            for (u,rev) in uses
                ch=kernel.shapes[u].children
                oa,ob=rev ? (ch[2],ch[1]) : (ch[1],ch[2])
                kept=false
                if haskey(tangent,(fid,u))
                    p0=tangent[(fid,u)][oa]
                    p1=tangent[(fid,u)][ob]
                else
                    kept=!haskey(trunc,(u,oa)) && !haskey(trunc,(u,ob))
                    p0=get(trunc,(u,oa),vert_pos[oa])
                    p1=get(trunc,(u,ob),vert_pos[ob])
                end
                if prev_end!==nothing &&
                        _occ_modulus(_occ3_sub(p0,prev_end))>1e-9
                    if haskey(ell_gap,(fid,oa))
                        push!(segs,(:ell,prev_end,p0,ell_gap[(fid,oa)],fid))
                    else
                        s=arc_at[(fid,oa)]
                        push!(segs,(:arc,prev_end,p0,s))
                    end
                end
                # an edge an oblique blend end cuts back to its far vertex
                # is gone
                (!kept && !isempty(plane_ends) &&
                    _occ_modulus(_occ3_sub(p1,p0))<=1e-9) && (prev_end=p1; continue)
                push!(segs,kept ? (:kept,u,rev) : (:line,p0,p1))
                prev_end=p1
            end
            # Wrap-around gap: last segment end → first segment start.
            # The junction vertex is the endpoint shared by the first
            # and last wire edges.
            if length(segs)>1 && (segs[1][1]==:line || (segs[1][1]==:kept &&
                    !isempty(ell_gap)))
                p0=if segs[1][1]==:line
                    segs[1][2]
                else
                    ch=kernel.shapes[segs[1][2]].children
                    vert_pos[segs[1][3] ? ch[2] : ch[1]]
                end
                if _occ_modulus(_occ3_sub(p0,prev_end))>1e-9
                    c1=kernel.shapes[uses[1][1]].children
                    cN=kernel.shapes[uses[end][1]].children
                    vj=only(v for v in c1 if v in cN)
                    if haskey(ell_gap,(fid,vj))
                        pushfirst!(segs,(:ell,prev_end,p0,ell_gap[(fid,vj)],fid))
                    else
                        s=arc_at[(fid,vj)]
                        pushfirst!(segs,(:arc,prev_end,p0,s))
                    end
                end
            end
            wuses=Tuple{UInt64,Bool}[]
            for seg in segs
                if seg[1]==:kept
                    push!(wuses,(seg[2],seg[3]))
                elseif seg[1]==:line
                    lid,lr=_line(seg[2],seg[3])
                    push!(wuses,(lid,lr))
                elseif seg[1]==:ell
                    sp=seg[4]
                    eid2,er=_pell(seg[2],seg[3],sp[1],sp[2],sp[3],
                        fnormals[seg[5]])
                    push!(wuses,(eid2,er))
                else
                    aid,ar=_arc(seg[2],seg[3],seg[4])
                    push!(wuses,(aid,ar))
                end
            end
            push!(face_wires,_occ_wire_from_uses!(m,wuses,caller))
        end
        new_face[fid]=_model_occ_add_plane_surface!(m,face_wires)
    end
    # Circle-edge fillets: conflict with the planar line-edge rebuild
    # is a shared dirty face — reject loudly rather than tangle.
    for (eid,s) in circ_specs, fid in (s.fA,s.fB)
        haskey(new_face,fid) && throw(ArgumentError(
            "$caller: fillet mixes line and circle edges on one " *
            "face — unsupported"))
    end
    for (eid,s) in sweep_specs, fid in (s.fA,s.fB)
        haskey(new_face,fid) && throw(ArgumentError(
            "$caller: fillet mixes line and circle edges on one " *
            "face — unsupported"))
    end
    new_face2=Dict{UInt64,Tuple{UInt64,Bool}}()
    _occ_fillet_circle_rebuild!(m,kernel,circ_specs,wires_of,
        frev_of,fnormals,new_face2,shell_uses,caller)
    _occ_fillet_sweep_rebuild!(m,kernel,sweep_specs,wires_of,
        frev_of,new_face2,shell_uses,caller)
    for (eid,spec) in fillet_of
        e0,e1=spec.ends
        (; lidA, lidB, end_uses) = spec
        s0=e0.s
        # (a corner end's tangent points sit off the axis plane at s0)
        X=e0.kind===:free ? _occ3_scale(_occ3_sub(e0.tA,s0),1.0/spec.r) :
            _occ_fillet_radial(e0.tA,s0,spec.t,spec.r)
        # u runs from the first face to the second. v always follows
        # the source edge. A left-handed chart reverses the shell use.
        axisc=spec.t
        Y=_occ_crossed(axisc,X)
        db=e0.kind===:free ? _occ3_sub(e0.tB,s0) :
            _occ_fillet_radial(e0.tB,s0,spec.t,1.0)
        θB=atan(_dot3(db,Y),_dot3(db,X))
        reversed = θB < 0
        if reversed
            Y = .-Y
            θB=-θB
        end
        L=_occ_modulus(_occ3_sub(spec.pb,spec.pa))
        v_bounds = _occ_fillet_axial_bounds(kernel, end_uses, s0, axisc)
        pc=Dict{Int,NamedTuple}()
        # Tangent lines carry the same axial parameter as the face.
        for (lid,u_c) in ((lidA,0.0),(lidB,θB))
            ltag=_model_occ_shape_tag(kernel,lid,caller)
            pc[ltag] = (fwd=(lin2d=((u_c, 0.0), (0.0, 1.0)),), rev=nothing)
        end
        # Arc edge parameters are global circle angles — affine-remap
        # u so the t_A endpoint sits at u=0 and t_B at u=θB.
        for (ei,e) in enumerate((e0,e1)), (aid,_) in end_uses[ei]
            tA,tB=e.tA,e.tB
            ag=kernel.shapes[aid].geometry.geometry
            if ag.occ===:ellipse
                pc[_model_occ_shape_tag(kernel,aid,caller)]=
                    (fwd=_occ_fillet_cyl_trace(ag,s0,X,Y,axisc),
                     rev=nothing)
                continue
            end
            p0c=_occ_circle_point(ag,ag.t0)
            a_off=_occ_modulus(_occ3_sub(p0c,tA))<
                  _occ_modulus(_occ3_sub(p0c,tB)) ? ag.t0 : ag.t1
            a_op=ag.t0+ag.t1-a_off
            du=a_op>a_off ? 1.0 : -1.0
            vv=_dot3(_occ3_sub(tA,s0),axisc)
            atag=_model_occ_shape_tag(kernel,aid,caller)
            pc[atag]=(fwd=(lin2d=((-du*a_off,vv),(du,0.0)),),
                      rev=nothing)
        end
        # Counterclockwise in the cylinder chart, from the first end.
        wuses = copy(end_uses[1])
        push!(wuses, (lidB, false))
        for (a, d) in Iterators.reverse(end_uses[2])
            push!(wuses, (a, !d))
        end
        push!(wuses, (lidA, true))
        wt=_occ_wire_from_uses!(m,wuses,caller)
        wid2=kernel.bindings[(-1,wt)]
        ftag=_model_occ_next_tag(kernel,2,-1,caller)
        fid2=only(_model_occ_reserve_shapes(kernel,1,caller))
        _model_occ_bind_shape!(kernel,2,ftag,fid2,
            _ModelOCCShape(2,(kind=:cylinder,
                geometry=(occ=:cylinder,center=s0,axis=axisc,
                          X=X,Y=Y,radius=spec.r,height=L,
                          angle=θB, pcurves=pc, v_bounds=v_bounds,
                          reversed=reversed)),
                UInt64[wid2]))
        kernel.next_shape=fid2+UInt64(1)
        push!(shell_uses, (fid2, reversed))
    end
    for c in values(corners)
        length(c.edges)==3 || continue
        _occ_fillet_sphere_corner!(m,kernel,c,line_rank,line_req,
            end_edge,_pt,shell_uses,caller)
    end
    old_ids=UInt64[]
    stack=copy(kernel.shapes[vid].children)
    while !isempty(stack)
        x=pop!(stack); x in old_ids && continue
        push!(old_ids,x); append!(stack,kernel.shapes[x].children)
        hasproperty(kernel.shapes[x].geometry,:uses) &&
            append!(stack,(u for (u,_) in
                           kernel.shapes[x].geometry.uses))
    end
    sus=Tuple{UInt64,Bool}[]
    for (fid,rev) in shell_uses
        if haskey(new_face,fid)
            nf=kernel.bindings[(2,new_face[fid])]
            na=kernel.shapes[nf].geometry.geometry.axis
            push!(sus,(nf,_dot3(na,fnormals[fid])<0))
        elseif haskey(new_face2,fid)
            nf,rv=new_face2[fid]
            push!(sus,(nf,rv))
        else
            push!(sus,(fid,rev))
        end
    end
    shell=_occ_shell_from_uses!(m,sus,caller)
    sid=kernel.bindings[(-2,shell)]
    kernel.shapes[vid]=_ModelOCCShape(3,(kind=:solid,),UInt64[sid])
    _occ_unbind_orphans!(kernel,Set(old_ids))
    # the arcs' centre points were construction points, not vertices
    for t in arc_centers
        cid=get(kernel.bindings,(0,t),nothing)
        cid===nothing || _model_occ_unbind!(kernel,cid,false)
    end
    _occ_invalidate_volume_tables!(m,vt)
    kernel.changed=true
    return isempty(fillet_of) ? nothing :
        _occ_explorer_rebuild!(kernel,snap,vid,blended)
end
