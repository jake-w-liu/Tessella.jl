# ══════════════════════════════════════════════════════════════════════════════
# Mesh.HighOrderOptimize — bounded interior high-order-node relocation
# (OPT01 slice).
#
# Upstream semantics (gmsh 4.15.2, GenerateMesh): 1 optimizes (relocates
# interior high-order nodes to improve the minimum scaled Jacobian while
# keeping boundary/geometry supports fixed), 2 smooths elastically and then
# optimizes, 3 smooths elastically only, 4 runs fast curving, which is not
# implemented here; every other value does nothing.  The optimization stage
# works on the elements whose Jacobian over the straight element's leaves
# [Mesh.HighOrderThresholdMin, Mesh.HighOrderThresholdMax].
#
# Elastic smoothing solves the isotropic Navier finite-element equations on
# a straight-sided reference mesh with the curved boundary as its Dirichlet
# displacement. Mesh.HighOrderPoissonRatio controls the Lamé coefficients.
# Interior primary and high-order nodes participate; CAD face nodes are
# projected back to their support. Whole-element positivity certificates
# gate publication, with bounded displacement backtracking when necessary.
# The separate banded relocation stage uses optimize_p2_interior! and its
# geometric parameter sliders. Both operate on unpublished plan coordinates
# and commit accepted parameters atomically with the mesh.
# ══════════════════════════════════════════════════════════════════════════════

_high_order_optimize_level() = begin
    v = get(OPTIONS, "Mesh.HighOrderOptimize", 0.0)
    (v isa Real && isfinite(v)) || return 0
    return clamp(round(Int, v), typemin(Int32), typemax(Int32))
end

# Stage gates: the Navier FEM elastic stage runs for upstream modes 2
# (elastic then optimize) and 3 (elastic only); the banded optimization
# stage runs for modes 1 and 2.
_high_order_optimize_elastic() =
    (l = _high_order_optimize_level(); l == 2 || l == 3)
_high_order_optimize_optimize() =
    (l = _high_order_optimize_level(); l == 1 || l == 2)
_high_order_optimize_relocation() =
    _high_order_optimize_elastic() || _high_order_optimize_optimize()

function _high_order_optimize_int_option(name::AbstractString, default::Integer)
    v = get(OPTIONS, name, Float64(default))
    (v isa Real && isfinite(v)) || return Int(default)
    return clamp(round(Int, v), 0, typemax(Int32))
end

function _high_order_optimize_num_option(name::AbstractString, default::Real)
    v = get(OPTIONS, name, Float64(default))
    (v isa Real && isfinite(v)) || return Float64(default)
    return Float64(v)
end

# Candidate mask: a node may move freely only when it is owned by a surface
# or volume entity and carries no stored parametric coordinates (curve, point
# and parametric-surface supports keep their projected parameters).  Curve
# and surface owners instead enter through the `sliders` map built by
# `_high_order_optimize_sliders`, which relocates them in the owning entity's
# parameter space.  When the classification does not cover the mesh,
# ownership cannot be proven and the mask stays permissive — the engine's own
# mid-slot, single-family and boundary-support rules still keep corners and
# boundary supports fixed.
function _high_order_optimize_movable(mesh::MixedMesh, class)
    nn = size(mesh.coords, 2)
    movable = falses(nn)
    classified = class !== nothing &&
        length(class.node_entities) == nn &&
        length(class.node_parametric) == nn
    for v in 1:nn
        movable[v] = !classified ||
            (class.node_entities[v][1] in (2, 3) &&
             class.node_parametric[v] === nothing)
    end
    return movable
end

# Parametric sliders for `optimize_p2_interior!`: every node with owner
# dimension 1 and a stored finite `[u]` parameter gets a
# `_P2ParametricSupport` whose lift is the same
# `Model._model_high_order_curve_geometry`/`_model_high_order_curve_point`
# evaluator that produced the node's coordinates, clamped to the curve's
# native parameter bounds; every node with owner dimension 2 and a stored
# finite `[u,v]` pair gets a support whose lift is `model_value` — the
# same surface evaluation family `model_parametrization` inverted when the
# parameter was stored — clamped to `model_parametrization_bounds`.
# Returns `Dict{Int32,_P2ParametricSupport}` or nothing.
function _high_order_optimize_sliders(mesh::MixedMesh, class, model, caller)
    (class === nothing || model === nothing) && return nothing
    nn = size(mesh.coords, 2)
    entities = class.node_entities
    parameters = class.node_parametric
    (length(entities) == nn && length(parameters) == nn) || return nothing
    sliders = Dict{Int32,HighOrder._P2ParametricSupport}()
    for v in 1:nn
        stored = parameters[v]
        stored === nothing && continue
        owner = entities[v]
        # A Curve or Surface of a boundary layer has no geometry to slide on.
        owner[1] in (1, 2) && Model._model_boundary_layer_entity(
            model, Int(owner[1]), Int(owner[2])) && continue
        if owner[1] == 1
            stored isa AbstractVector{Float64} || continue
            length(stored) == 1 || continue
            isfinite(stored[1]) || continue
            tag = Int(owner[2])
            curve = try
                Model._model_high_order_curve_geometry(model, tag, caller)
            catch err
                (err isa InterruptException || err isa OutOfMemoryError) &&
                    rethrow()
                nothing
            end
            curve === nothing && continue
            (isfinite(curve.lower) && isfinite(curve.upper) &&
             curve.lower <= stored[1] <= curve.upper) || continue
            support = HighOrder._P2ParametricSupport(
                stored,                      # shared: replaced, never mutated
                let geo = curve
                    u -> begin
                        p = Model._model_high_order_curve_point(
                            geo, u[1], caller)
                        (p[1], p[2], p[3])
                    end
                end,
                Float64[curve.lower], Float64[curve.upper])
            sliders[Int32(v)] = support
        elseif owner[1] == 2
            support = _high_order_optimize_surface_support(
                model, Int(owner[2]), stored)
            support === nothing || (sliders[Int32(v)] = support)
        end
    end
    return isempty(sliders) ? nothing : sliders
end

# Surface-owned parametric slider: a node classified on a dim-2 entity with
# a stored finite `[u,v]` parameter inside the face's native parameter
# bounds gets a `_P2ParametricSupport` whose lift re-evaluates the face
# through `model_value` — the same evaluator family that produced the
# stored parameter via `model_parametrization`/`model_closest_point`
# (OCC analytic and NURBS patch records, built-in ruled surfaces honoring
# the `Geometry.OldRuledSurface` runtime selector, native plane frames and
# discrete surfaces).  A face that cannot supply finite bounds — or whose
# evaluator cannot lift the stored parameter to a finite point — leaves
# the node fixed.
function _high_order_optimize_surface_support(model, tag::Int, stored)
    stored isa AbstractVector{Float64} || return nothing
    length(stored) == 2 || return nothing
    (isfinite(stored[1]) && isfinite(stored[2])) || return nothing
    _surface_optimize_discrete(model, tag) === missing && return nothing
    lower, upper = Model.model_parametrization_bounds(model, 2, tag)
    for i in 1:2
        (isfinite(lower[i]) && isfinite(upper[i]) &&
         lower[i] <= stored[i] <= upper[i]) || return nothing
    end
    lift = let m = model, face = tag
        function (u)
            values = Model.model_value(m, 2, face, u;
                old_ruled_surface = !iszero(OPTIONS["Geometry.OldRuledSurface"]))
            all(isfinite, values) || return nothing
            return (values[1], values[2], values[3])
        end
    end
    # The stored parameter must already lift to a finite surface point —
    # an evaluator that cannot produce one leaves the node fixed.
    lift(stored) === nothing && return nothing
    return HighOrder._P2ParametricSupport(
        stored,                            # shared: replaced, never mutated
        lift,
        Float64[lower[1], lower[2]], Float64[upper[1], upper[2]])
end

# Write accepted slider parameters back into the plan-local stores: the mesh
# `entity_data` (rebuilt — the MixedMesh constructor revalidates each stored
# parameter vector against its owner dimension) and the classification's
# `node_parametric` (a fresh vector so a shared rebind can never mutate the
# published class).  `slid` maps node index to the accepted `Vector{Float64}`.
function _high_order_optimize_commit_sliders(mesh, class, slid)
    nn = size(mesh.coords, 2)
    data = mesh.entity_data
    if data !== nothing && length(data.node_parametric) == nn
        updated = collect(data.node_parametric)
        for (v, u) in slid
            updated[v] = u
        end
        mesh = _mixed_rebuild_metadata(mesh, mesh.blocks;
            node_parametric=updated, keep_empty_blocks=true)
    end
    if class !== nothing && length(class.node_parametric) == nn
        updated = collect(class.node_parametric)
        for (v, u) in slid
            updated[v] = u
        end
        pclass = class
        class = _mixed_rebind_class(class, mesh; node_parametric=updated)
        if class !== nothing
            # The rebind rebuilds classification vectors only; the
            # edge-keyed mid-support tables survive the identical-index
            # copy — carry them over and refresh the entries of the nodes
            # whose parameter state was just accepted.
            merge!(class.mid_parametric, pclass.mid_parametric)
            merge!(class.mid_keys, pclass.mid_keys)
            for (v, u) in slid
                key = get(class.mid_keys, Int32(v), nothing)
                key === nothing || (class.mid_parametric[key] = u)
            end
        end
    end
    return mesh, class
end

# Per-owner-group boundary supports of every certified family: primary edges
# on a group's boundary facet whose mid nodes stay fixed, plus the sorted
# facet keys for the face-center test.  Grouping by element owner makes
# faces shared between two owners (internal interfaces of a conformal
# multi-entity mesh) count as each group's boundary even though they are
# interior to the combined complex — those mids carry interface supports.
# For surface families the facets are element edges, so the same loop marks
# the owner-group boundary wires.  Returns `(edges, facet_keys)`.
function _high_order_optimize_fixed_supports(mesh::MixedMesh, class)
    edges = Set{NTuple{2,Int32}}()
    facets = Set{Tuple{Vararg{Int32}}}()
    # Facet incidence per (family, owner) group across all blocks — blocks of
    # the same type and owner belong to the same entity group, so faces
    # between them are interior while faces between two owners stay fixed.
    # The sorted key is only the identity: facet edges come from the
    # connectivity's own cycle order.
    inc = Dict{Tuple{Int32,Int32,Tuple{Vararg{Int32}}},Int}()
    cycleof = Dict{Tuple{Vararg{Int32}},Tuple{Vararg{Int32}}}()
    for (msh, _, _, cells, owners) in _cache_catalog(mesh, class)
        fam = HighOrder._p2opt_family(msh)
        fam === nothing && continue
        @inbounds for t in axes(cells, 2)
            owner = t <= length(owners) ? owners[t] : Int32(0)
            for facet in fam.facets
                key = HighOrder._p2opt_facet_key(cells, t, facet)
                group = (msh, owner, key)
                inc[group] = get(inc, group, 0) + 1
                haskey(cycleof, key) ||
                    (cycleof[key] = Tuple(cells[facet[i], t]
                                          for i in eachindex(facet)))
            end
        end
    end
    for ((_, _, f), c) in inc
        c == 1 || continue
        push!(facets, f)
        cycle = cycleof[f]
        n = length(cycle)
        for i in 1:n
            a, b = cycle[i], cycle[i==n ? 1 : i+1]
            push!(edges, minmax(a, b))
        end
    end
    return edges, facets
end

# Elastic FEM uses ownership to constrain geometric boundaries, and projects
# accepted face-interior displacements through the owning CAD evaluator.
function _high_order_elastic_mixed!(mesh, class, model; itermax, passes)
    classified = class !== nothing && length(class.node_entities) == size(mesh.coords,2)
    ownership = classified ? [owner[1] for owner in class.node_entities] : nothing
    project = if classified && model !== nothing
        function (v, point)
            owner = class.node_entities[v]
            stored = class.node_parametric[v]
            (owner[1] == 2 && stored !== nothing) || return (point,nothing)
            closest,parameters = Model.model_closest_point(model,2,Int(owner[2]),point)
            length(closest) == 3 && all(isfinite,closest) &&
                length(parameters) == 2 && all(isfinite,parameters) ||
                throw(ArgumentError("invalid elastic CAD projection"))
            return (closest,parameters)
        end
    else
        nothing
    end
    catalog = _cache_catalog(mesh,class)
    # Volumes are smoothed as a whole. Of a Surface, Gmsh smooths the cells below
    # Mesh.HighOrderThresholdMin and Mesh.HighOrderNumLayers rings around them, but all
    # cells of a discrete one.
    discrete = Dict{Int32,Bool}()
    whole = [[model === nothing || t > length(owners) || get!(discrete,owners[t]) do
                  _dim01_fully_discrete(model,(2,Int(owners[t])))
              end for t in axes(cells,2)] for (_,_,_,cells,owners) in catalog]
    # one lookup of each ruled face for all its closest points
    return Model._with_ruled_cache(()->HighOrder.elastic_p2!(mesh.coords,[(msh,cells) for (msh,_,_,cells,_) in catalog];
        poisson=_high_order_optimize_num_option("Mesh.HighOrderPoissonRatio",0.33),
        ownership=ownership,project=project,itermax=itermax,passes=passes,
        surface_threshold=_high_order_optimize_num_option("Mesh.HighOrderThresholdMin",0.1),
        surface_layers=_high_order_optimize_int_option("Mesh.HighOrderNumLayers",6),
        surface_always=whole))
end

# Relocate interior high-order nodes of an unpublished MixedMesh in place —
# every certified family present in the cache — and slide curve-owned
# parametric mids along their owning curve.  `elastic`/`banded` select the
# two stages explicitly: `Mesh.HighOrderOptimize` derives them from its level
# (1/2/3) while `API.mesh.optimize("HighOrderElastic")`/(`"HighOrder"`)
# request exactly one.  Returns `(stats, slid)` where `slid` maps node index
# to the accepted parameter vector, or nothing when no stage is enabled or
# the mesh carries no certified P2 block.
function _high_order_optimize_mixed_stages!(mesh::MixedMesh, class, model,
        caller::AbstractString; elastic::Bool, banded::Bool)
    (elastic || banded) || return nothing
    catalog = _cache_catalog(mesh, class)
    blocks = Tuple{Int32,Matrix{Int32}}[
        (msh, cells) for (msh, _, _, cells, _) in catalog]
    any(blk -> HighOrder._p2opt_family(blk[1]) !== nothing, blocks) ||
        return nothing
    band = (_high_order_optimize_num_option("Mesh.HighOrderThresholdMin", 0.1),
            _high_order_optimize_num_option("Mesh.HighOrderThresholdMax", 2.0))
    !elastic && HighOrder._p2_blocks_in_band(mesh.coords, blocks, band...) && return nothing
    fixed_edges, fixed_facets = _high_order_optimize_fixed_supports(mesh, class)
    sliders = _high_order_optimize_sliders(mesh, class, model, caller)
    movable = _high_order_optimize_movable(mesh, class)
    itermax = _high_order_optimize_int_option("Mesh.HighOrderIterMax", 100)
    passes = _high_order_optimize_int_option("Mesh.HighOrderPassMax", 25)
    # Stage order follows upstream: elastic smoothing first (mode 3 and the
    # first half of mode 2, no threshold band), then the banded optimization
    # stage (modes 1 and 2 honoring Mesh.HighOrderThresholdMin/Max).
    moved = 0
    stats = (0, NaN, NaN, 0, 0)
    if elastic
        s, elastic_parameters = _high_order_elastic_mixed!(mesh,class,model;
            itermax=itermax,passes=passes)
        if sliders !== nothing
            for (v,parameters) in elastic_parameters
                haskey(sliders,Int32(v)) && (sliders[Int32(v)].u=parameters)
            end
        end
        moved += s[1]
        stats = (moved, s[2], s[3], stats[4] + s[4], stats[5] + s[5])
        s[1] > 0 &&
            _native_diagnostic_emit_locked(:info,
                "High-order elastic smoothing moved $(s[1]) node(s) " *
                "(min scaled Jacobian $(round(s[2];sigdigits=4)) -> " *
                "$(round(s[3];sigdigits=4)))")
    end
    if banded
        s = HighOrder.optimize_p2_interior!(mesh.coords, blocks, movable;
            itermax=itermax, passes=passes,
            fixed_edges=fixed_edges, fixed_facets=fixed_facets,
            sliders=sliders, threshold_min=band[1], threshold_max=band[2])
        base = isnan(stats[2]) ? s[2] : stats[2]
        moved += s[1]
        stats = (moved, base, s[3], stats[4] + s[4], stats[5] + s[5])
        s[1] > 0 &&
            _native_diagnostic_emit_locked(:info,
                "High-order optimize moved $(s[1]) interior node(s) " *
                "(min scaled Jacobian $(round(s[2];sigdigits=4)) -> " *
                "$(round(s[3];sigdigits=4)))")
    end
    # Accepted slider parameter states — the engine replaced `support.u` only
    # where a move was committed, so a bitwise compare identifies them.
    slid = Dict{Int,Vector{Float64}}()
    if sliders !== nothing && stats[1] > 0 && class !== nothing
        for (v, support) in sliders
            isequal(support.u, class.node_parametric[Int(v)]) ||
                (slid[Int(v)] = support.u)
        end
    end
    return stats, slid
end

# Option-gated entry used by the generation and set_order commit sites.
function _high_order_optimize_mixed!(mesh::MixedMesh, class, model,
                                     caller::AbstractString)
    _high_order_optimize_relocation() || return nothing
    return _high_order_optimize_mixed_stages!(mesh, class, model, caller;
        elastic=_high_order_optimize_elastic(),
        banded=_high_order_optimize_optimize())
end

# Same pass for a legacy-cache P2 overlay. `mids[i]` is the owning entity of
# mid node `nnodes_linear + i`; only same-dimension-owned mids can move
# (volume mids for a Tet10 overlay, surface mids for a Tri6 overlay — the
# engine's own wire/interior rules still fix the actual boundary supports).
# The overlay has a single owner group, so the combined complex boundary
# already covers every geometric support — no extra fixed edges are needed.
function _high_order_optimize_overlay_stages!(p2::Union{P2Mesh,P2TriMesh},
        mids::AbstractVector{<:Tuple{Int,Int32}}; elastic::Bool, banded::Bool,
        class=nothing)
    (elastic || banded) || return nothing
    dim = p2 isa P2Mesh ? 3 : 2
    cells = p2 isa P2Mesh ? p2.tet10 : p2.tri6
    size(cells, 2) == 0 && return nothing
    nlin = nnodes(p2) - length(mids)
    movable = falses(nnodes(p2))
    for i in eachindex(mids)
        mids[i][1] == dim && (movable[nlin + i] = true)
    end
    ownership=fill(dim,nnodes(p2))
    if class !== nothing && length(class.node_entities)>=nlin
        for v in 1:nlin
            ownership[v]=class.node_entities[v][1]
        end
    end
    for i in eachindex(mids)
        ownership[nlin+i]=mids[i][1]
    end
    msh = p2 isa P2Mesh ? Int32(11) : Int32(9)
    itermax = _high_order_optimize_int_option("Mesh.HighOrderIterMax", 100)
    passes = _high_order_optimize_int_option("Mesh.HighOrderPassMax", 25)
    moved = 0
    stats = (0, NaN, NaN, 0, 0)
    if elastic
        s, _ = HighOrder.elastic_p2!(p2.coords,((msh,cells),);
            poisson=_high_order_optimize_num_option("Mesh.HighOrderPoissonRatio",0.33),
            ownership=ownership,itermax=itermax,passes=passes)
        moved += s[1]
        stats = (moved, s[2], s[3], stats[4] + s[4], stats[5] + s[5])
        s[1] > 0 &&
            _native_diagnostic_emit_locked(:info,
                "High-order elastic smoothing moved $(s[1]) node(s) " *
                "(min scaled Jacobian $(round(s[2];sigdigits=4)) -> " *
                "$(round(s[3];sigdigits=4)))")
    end
    if banded
        s = HighOrder.optimize_p2_interior!(p2.coords, ((msh, cells),),
            movable; itermax=itermax, passes=passes,
            threshold_min=_high_order_optimize_num_option(
                "Mesh.HighOrderThresholdMin", 0.1),
            threshold_max=_high_order_optimize_num_option(
                "Mesh.HighOrderThresholdMax", 2.0))
        base = isnan(stats[2]) ? s[2] : stats[2]
        moved += s[1]
        stats = (moved, base, s[3], stats[4] + s[4], stats[5] + s[5])
        s[1] > 0 &&
            _native_diagnostic_emit_locked(:info,
                "High-order optimize moved $(s[1]) interior node(s) " *
                "(min scaled Jacobian $(round(s[2];sigdigits=4)) -> " *
                "$(round(s[3];sigdigits=4)))")
    end
    return stats
end

function _high_order_optimize_overlay!(p2::Union{P2Mesh,P2TriMesh},
                                       mids::AbstractVector{<:Tuple{Int,Int32}};class=nothing)
    _high_order_optimize_relocation() || return nothing
    return _high_order_optimize_overlay_stages!(p2, mids;
        elastic=_high_order_optimize_elastic(),
        banded=_high_order_optimize_optimize(),class=class)
end

# Retained overlays are live published state: relocate on a deep copy so a
# failure cannot mutate the mesh the session still exposes.
function _high_order_optimize_overlay(p2::Union{P2Mesh,P2TriMesh},
                                      mids::AbstractVector{<:Tuple{Int,Int32}};
                                      fresh::Bool,class=nothing)
    if fresh
        _high_order_optimize_overlay!(p2, mids;class=class)
        return p2
    end
    _high_order_optimize_relocation() || return p2
    copy_p2 = p2 isa P2Mesh ?
        P2Mesh(copy(p2.coords), copy(p2.tet10); tet_tag=copy(p2.tet_tag),
               require_positive_tets=false) :
        P2TriMesh(copy(p2.coords), copy(p2.tri6); tri_tag=copy(p2.tri_tag),
                  _check_geometry=false)
    _high_order_optimize_overlay!(copy_p2, mids;class=class)
    return copy_p2
end

# Plan-level entry used by the generation and set_order commit sites. Runs the
# pass on an unpublished `plan.mesh`/`plan.preserved_overlay`. A plan may carry
# the *live* cache object unchanged (e.g. `set_order(2)` on an already
# quadratic mesh, or a retained overlay): those are detached into copies first
# so the relocation can never mutate published session state, and the plan is
# rebound so the commit stays atomic.
_high_order_finish_plan!(plan, caller::AbstractString) =
    _periodic_relocate_plan(_high_order_optimize_plan!(plan, caller))

# `Mesh.HighOrderPeriodic`: the nodes of a periodic curve or surface move to the images
# of their partners, brought back to the entity by its parametrization (1) or by the
# closest point (2).
function _periodic_relocate_plan(plan)
    mode = Int(OPTIONS["Mesh.HighOrderPeriodic"])
    mesh = get(plan, :mesh, nothing)
    mode != 0 && mesh isa MixedMesh || return plan
    class = plan.class; model = plan.model
    coords = copy(mesh.coords); moved = Dict{Int,Vector{Float64}}()
    for dim in 1:2, link in mesh.periodic_links
        tag = Int(link.slave_entity); affine = link.affine
        link.dim == dim && affine !== nothing || continue
        for (slave, master) in zip(link.slave_nodes, link.master_nodes)
            class.node_entities[slave] == (dim, link.slave_entity) || continue
            x, y, z = coords[:, master]
            image = [affine[4i-3]*x + affine[4i-2]*y + affine[4i-1]*z + affine[4i] for i in 1:3]
            u = mode > 1 ? last(Model.model_closest_point(model, dim, tag, image)) :
                Model.model_parametrization(model, dim, tag, image)
            coords[:, slave] = Model.model_value(model, dim, tag, u)
            moved[Int(slave)] = collect(Float64, u)
        end
    end
    isempty(moved) && return plan
    mesh = _mixed_rebuild_metadata(mesh, mesh.blocks; coords=coords, keep_empty_blocks=true)
    rebound = _mixed_rebind_class(class, mesh)
    merge!(rebound.mid_parametric, class.mid_parametric)
    merge!(rebound.mid_keys, class.mid_keys)
    mesh, class = _high_order_optimize_commit_sliders(mesh, rebound, moved)
    return merge(plan, (mesh=mesh, class=class))
end

function _high_order_optimize_plan!(plan, caller::AbstractString)
    _high_order_optimize_relocation() || return plan
    return Base.inferencebarrier(_high_order_optimize_enabled_plan!)(plan, caller)
end

function _high_order_optimize_enabled_plan!(plan, caller::AbstractString)
    if get(plan, :mesh, nothing) isa MixedMesh
        mesh = plan.mesh
        if mesh === LAST_MESH[]
            # `set_order(2)` on an already-quadratic cache carries the live
            # mesh object — detach into a copy and rebind the classification
            # so the published `class.mesh` still matches `plan.mesh`
            # (`_cached_classification_locked` rejects any other pairing).
            mesh = MixedMesh(mesh.coords, mesh.blocks;
                physical_names=mesh.physical_names,
                entity_data=mesh.entity_data,
                elementary_entities=mesh.elementary_entities,
                periodic_links=mesh.periodic_links,
                ancillary_sections=mesh.ancillary_sections,
                data_sections=mesh.data_sections,
                partition_data=mesh.partition_data)
            pclass = get(plan, :class, nothing)
            class = pclass === nothing ? pclass :
                _mixed_rebind_class(pclass, mesh)
            if pclass !== nothing && class !== nothing
                # The rebind rebuilds classification vectors only; mid-support
                # parametric tables are keyed by primary edge and survive the
                # identical-index copy — carry them over explicitly.
                merge!(class.mid_parametric, pclass.mid_parametric)
                merge!(class.mid_keys, pclass.mid_keys)
            end
            plan = merge(plan, (mesh=mesh, class=class))
        end
        result = _high_order_optimize_mixed!(mesh, get(plan, :class, nothing),
            get(plan, :model, nothing), caller)
        if result !== nothing
            slid = result[2]
            if !isempty(slid)
                # Commit the accepted curve parameters atomically with the
                # relocated coordinates: entity_data and class each get a
                # plan-local copy carrying the new values.
                class = get(plan, :class, nothing)
                mesh, class = _high_order_optimize_commit_sliders(
                    mesh, class, slid)
                updates = NamedTuple()
                mesh === get(plan, :mesh, nothing) ||
                    (updates = (mesh=mesh,))
                class === get(plan, :class, nothing) ||
                    (updates = merge(updates, (class=class,)))
                isempty(keys(updates)) || (plan = merge(plan, updates))
            end
        end
    end
    overlay = get(plan, :preserved_overlay, nothing)
    if overlay isa Union{P2Mesh,P2TriMesh}
        mids = get(plan, :preserved_mid_owners, Tuple{Int,Int32}[])
        optimized = _high_order_optimize_overlay(
            overlay, mids; fresh = overlay !== LAST_MESH_HIGH_ORDER[],
            class=get(plan,:class,nothing))
        optimized === overlay ||
            (plan = merge(plan, (preserved_overlay=optimized,)))
    end
    return plan
end

# ══════════════════════════════════════════════════════════════════════════════
# API.mesh.optimize — quadratic-simplex arms (OPT01).
#
# Upstream `OptimizeMesh` (src/mesh/Generator.cpp) never checks element order
# for the region kernels: the default/`Relocate3D` native entries already
# ingest the actual order-2 cells.  For the 2-D methods it iterates every
# model face — `laplaceSmoothing` refuses order > 1 faces (its Msg::Error
# precedes the niter early-return), while `RelocateVertices` has no order
# gate and relocates each face-owned vertex through the face's (u,v)
# parameters (`relocateVertex` + `Maximize_Quality_Golden_Section`,
# re-lifted by `GFace::point`).  The bounded arms below accept the curved
# quadratic-simplex class for `Relocate2D`: face-owned mid nodes slide in
# the owning surface's parameters through the certificate-gated
# `optimize_p2_interior!` pass — the same (u,v) sliding that
# Mesh.HighOrderOptimize commits — while corner vertices and curve-owned
# supports keep their positions (the engine relocates certified-family
# interior slots only).  `"HighOrder"`/`"HighOrderElastic"` are the dedicated
# upstream method names for the same two stages this module stages for
# `Mesh.HighOrderOptimize`; both are routed here — `"HighOrderElastic"` to
# the Navier FEM elastic stage, `"HighOrder"` to the
# Mesh.HighOrderThresholdMin/Max-banded stage.  Every arm works on detached
# coordinate copies and commits atomically through the standard cache
# replacement path, so a failure leaves the published mesh untouched.
# ══════════════════════════════════════════════════════════════════════════════

# Does the mesh carry an order>1 surface element anywhere? — the exact gate
# upstream's laplaceSmoothing applies per face (`getPolynomialOrder() > 1`,
# a pure order test — curvature is irrelevant).  For a MixedMesh that is any
# dim-2 block of order > 1, or any dim-3 block of order > 1: upstream keeps
# the order-2 boundary faces of a quadratic volume mesh on its GFaces, so a
# Tet10 volume still trips the gate even though the cache stores no
# materialized surface block (RelocateVertices reaches those same faces and
# relocates their face-owned mids).  For a legacy simplex cache the retained
# order-2 overlay implies the actual surface (Tri6 surface cells, or the
# order-2 boundary faces of a Tet10 elevation).
_optimize_order2_surface(cached::MixedMesh) = begin
    for block in cached.blocks
        block isa ElementBlock || continue
        dim = msh_dimension(block.msh)
        dim >= 2 && Elements.msh_order(block.msh) > 1 && return true
    end
    return false
end
_optimize_order2_surface(cached::Mesh) = _high_order_overlay(cached) !== nothing

# `RelocateVertices(GFace, niter)` on an order-2 surface inside a MixedMesh:
# face-owned mid nodes slide in their owning surface's parameters.  `pairs`
# keeps the same entity-scoping the linear kernel applies through
# `_optimize_movable_mask` (upstream ignores dimTags entirely, emitting only
# a warning — the session already warns through the native methods).
function _optimize_relocate2d_mixed!(cached::MixedMesh, class, model, pairs,
                                     iterations, caller::AbstractString)
    classified = class !== nothing &&
        length(class.node_entities) == nnodes(cached) &&
        length(class.node_parametric) == nnodes(cached)
    classified || return nothing
    selected = Set{Tuple{Int,Int32}}(
        (dim, Int32(tag)) for (dim, tag) in pairs)
    in_scope(owner) = owner[1] == 2 &&
        (isempty(selected) || (2, owner[2]) in selected)
    nn = nnodes(cached)
    movable = falses(nn)
    for v in 1:nn
        movable[v] = in_scope(class.node_entities[v])
    end
    sliders_all = _high_order_optimize_sliders(cached, class, model, caller)
    sliders = sliders_all === nothing ? nothing :
        Dict{Int32,HighOrder._P2ParametricSupport}(
            v => support for (v, support) in sliders_all
            if in_scope(class.node_entities[Int(v)]))
    sliders === nothing && !any(movable) && return nothing
    coords = copy(cached.coords)
    blocks = Tuple{Int32,Matrix{Int32}}[
        (block.msh, block.nodes) for block in cached.blocks
        if block isa ElementBlock]
    stats = HighOrder.optimize_p2_interior!(coords, blocks, movable;
        itermax=_high_order_optimize_int_option("Mesh.HighOrderIterMax", 100),
        passes=iterations, sliders=sliders,
        threshold_min=Inf, threshold_max=Inf)
    stats[1] == 0 && return nothing
    slid = Dict{Int,Vector{Float64}}()
    if sliders !== nothing
        for (v, support) in sliders
            stored = class.node_parametric[Int(v)]
            isequal(support.u, stored) || (slid[Int(v)] = support.u)
        end
    end
    mesh = _mixed_rebuild_metadata(cached, cached.blocks; coords=coords)
    new_class = _mixed_rebind_class(class, mesh)
    if !isempty(slid)
        mesh, new_class = _high_order_optimize_commit_sliders(
            mesh, new_class, slid)
    end
    _replace_mesh_cache_with_overlay_locked!(mesh, new_class, caller;
        preserve_visibility=true)
    return nothing
end

# ══════════════════════════════════════════════════════════════════════════════
# Linear-MixedMesh surface kernels (OPT01): upstream `laplaceSmoothing(GFace)`
# / `RelocateVertices(GFace)` — per-face parametric relocation.
#
# For each model face's classified linear `:tri`/`:qua` cells, face-owned
# vertices (owner dim 2, matching tag) are moved in the owning surface's
# (u,v) parameter space and re-lifted through `model_value` — the same
# evaluator family that produced their stored parameters
# (reparamMeshVertexOnFace maps every incident vertex onto the face; stored
# node_parametric covers face-owned vertices and `model_parametrization`
# projects edge/point-owned neighbours).  `"Laplace2D"` is upstream's
# `_relocate`: a metric-weighted centroid of edge neighbours (first
# fundamental form from `model_derivative`, mirroring `buildMetric`), then
# up to five damped trials accepted only when `_isItAGoodIdeaToMoveThatVertex`
# passes — parametric-space cell area may not grow and the minimum
# etaShapeMeasure may not drop.  `"Relocate2D"` is `relocateVertex`: the
# (u,v) centroid of every incident cell vertex gives the target, then
# `Maximize_Quality_Golden_Section` on [0,1] (tol 1e-6, the GFace default)
# against the worst incident shape measure — eta for 4-node cells,
# |gamma| otherwise.  A vertex without a stored parameter takes upstream's
# `relocateVertex2` real-space arm: golden search along the segment to the
# incident-vertex centroid with positions re-projected by
# `model_closest_point`.
#
# On a periodic surface a neighbour on a seam curve (`GEdge::isSeam`) takes
# the side of the seam next to the moving vertex (`reparamMeshEdgeOnFace`),
# and Relocate2D leaves every vertex with a seam node in its cells where it
# is (`relocateVertex` returns before moving) — the seam semantics of GEO
# `OptimizeMesh`, through the same GeoExec helpers.  Bounded-scope
# deviation from upstream, kept truthful: Tessella does not track per-face
# boundary-layer column marks, so `getAllBoundaryLayerVertices` is an empty
# set and every eligible face-owned vertex participates.
# ══════════════════════════════════════════════════════════════════════════════

# The parametrization of a discrete face, `missing` for one without, `nothing`
# for a CAD face.
function _surface_optimize_discrete(model,tag)
    haskey(model.discrete,(2,Int(tag))) || return nothing
    return something(Model._discrete_face_param(model,tag),missing)
end

# (u,v) of `node` on face `tag`: stored parameters when face-owned, else a
# `model_parametrization` projection — `reparamMeshVertexOnFace` upstream.
function _surface_optimize_uv(model,class,tag,node,coords,params)
    stored=params[node]
    owner=class.node_entities[node]
    if owner[1]==2 && Int(owner[2])==tag && stored!==nothing &&
            length(stored)>=2 && isfinite(stored[1]) && isfinite(stored[2])
        return NodeParameter(stored[1],stored[2])
    end
    point=(coords[1,node],coords[2,node],coords[3,node])
    discrete=_surface_optimize_discrete(model,tag)
    discrete===missing && return nothing
    value=discrete===nothing ? Model.model_parametrization(model,2,tag,collect(point)) :
        Model._discrete_face_par_from_point(discrete,point)
    (value===nothing||length(value)<2||!isfinite(value[1])||!isfinite(value[2]))&&
        return nothing
    return NodeParameter(value[1],value[2])
end

# `gf->point(uv)`: lift through `model_value`; nothing without a parametrization.
function _surface_optimize_lift(model,tag,uv)
    discrete=_surface_optimize_discrete(model,tag)
    discrete===missing && return nothing
    if discrete!==nothing
        point,found=Model._discrete_face_point(discrete,Float64(uv[1]),Float64(uv[2]))
        return found ? point : nothing
    end
    values=Model.model_value(model,2,tag,Float64[uv[1],uv[2]];
        old_ruled_surface=!iszero(OPTIONS["Geometry.OldRuledSurface"]))
    all(isfinite,values)||return nothing
    return (values[1],values[2],values[3])
end

# `buildMetric(gf,uv)`: first fundamental form E,F,G from `model_derivative`.
function _surface_optimize_metric(model,tag,uv)
    discrete=_surface_optimize_discrete(model,tag)
    discrete===missing && return nothing
    if discrete!==nothing
        du,dv=Model._discrete_face_first_derivatives(discrete,Float64(uv[1]),Float64(uv[2]))
    else
        values=Model.model_derivative(model,2,tag,Float64[uv[1],uv[2]];
            old_ruled_surface=!iszero(OPTIONS["Geometry.OldRuledSurface"]))
        du=(values[1],values[2],values[3]);dv=(values[4],values[5],values[6])
    end
    e=du[1]^2+du[2]^2+du[3]^2
    f=du[1]*dv[1]+du[2]*dv[2]+du[3]*dv[3]
    g=dv[1]^2+dv[2]^2+dv[3]^2
    (isfinite(e)&&isfinite(f)&&isfinite(g))||return nothing
    return (e,f,g)
end

# MTriangle::etaShapeMeasure — 1-|60°-a_min|/60 over interior angles.
function _surface_optimize_tri_eta(a,b,c)
    angle(p,q,r)=begin
        u=_native_cell_difference(p,q);v=_native_cell_difference(r,q)
        180.0*atan(_native_cell_norm(_native_cell_cross(u,v)),
            _native_cell_dot(u,v))/pi
    end
    amin=min(angle(a,b,c),angle(b,c,a),angle(c,a,b))
    return 1.0-abs(60.0-amin)*(1.0/60.0)
end

@inline _surface_uv_tri_area(u1,u2,u3)=0.5*abs(
    (u2[1]-u1[1])*(u3[2]-u1[2])-(u3[1]-u1[1])*(u2[2]-u1[2]))

# surfaceFaceUV(t,gf,false) of a quadrangle: min over the two diagonal split
# sums.
@inline function _surface_uv_quad_area(u)
    a1=_surface_uv_tri_area(u[1],u[2],u[3])+_surface_uv_tri_area(u[3],u[4],u[1])
    a2=_surface_uv_tri_area(u[2],u[3],u[4])+_surface_uv_tri_area(u[4],u[1],u[2])
    return min(a1,a2)
end

# A cell of a vertex, with the parameters and the positions of its corners.
# `moving` marks the corner (both of a degenerate cell) that is the vertex.
struct _SurfaceStarCell
    uv::NTuple{4,NTuple{2,Float64}}
    xyz::NTuple{4,NTuple{3,Float64}}
    moving::NTuple{4,Bool}
    corners::Int8
    parametrized::Bool
end

@inline _surface_position(coords,node)=(coords[1,node],coords[2,node],coords[3,node])

function _surface_star_cell(coords,uv_for,node,nodes)
    count=length(nodes);parametrized=true
    uv=((0.0,0.0),(0.0,0.0),(0.0,0.0),(0.0,0.0))
    xyz=((0.0,0.0,0.0),(0.0,0.0,0.0),(0.0,0.0,0.0),(0.0,0.0,0.0))
    moving=(false,false,false,false)
    for i in 1:count
        slot=Int(nodes[i]);parameters=uv_for(slot)
        parameters===nothing ? (parametrized=false) :
            (uv=Base.setindex(uv,(parameters[1],parameters[2]),i))
        xyz=Base.setindex(xyz,_surface_position(coords,slot),i)
        moving=Base.setindex(moving,slot==node,i)
    end
    return _SurfaceStarCell(uv,xyz,moving,Int8(count),parametrized)
end

# `where {F}`: a function that is only passed on is not specialized otherwise.
function _surface_star!(star,coords,uv_for::F,node,incident,cells) where {F}
    empty!(star)
    for index in incident
        push!(star,_surface_star_cell(coords,uv_for,node,cells[index][2]))
    end
    return star
end

@inline _surface_star_corners(values,cell,value)=
    ntuple(i->@inbounds(cell.moving[i]) ? value : @inbounds(values[i]),Val(4))

# The parametric area and the least etaShapeMeasure of the cells with the
# vertex at `uv` and `xyz`: the measures of `_isItAGoodIdeaToMoveThatVertex`.
function _surface_star_state(star,uv,xyz)
    area=0.0;quality=1.0
    for cell in star
        cell.parametrized || continue
        u=_surface_star_corners(cell.uv,cell,uv);p=_surface_star_corners(cell.xyz,cell,xyz)
        if cell.corners==3
            area+=_surface_uv_tri_area(u[1],u[2],u[3])
            quality=min(quality,_surface_optimize_tri_eta(p[1],p[2],p[3]))
        else
            area+=_surface_uv_quad_area(u)
            quality=min(quality,MeshElementQuality._quadrangle_native_eta(p))
        end
    end
    return area,quality
end

# A move may not enlarge the parametric area (1e-10 slack) nor lower the least
# quality.
_surface_star_accepts((area,quality),(new_area,new_quality))=
    !((1.0+1e-10)*area<new_area) && !(new_quality<quality)

# The objective of `relocateVertex`: the least etaShapeMeasure of quadrangles
# and |gammaShapeMeasure| of triangles with the vertex at `xyz`.
function _surface_star_quality(star,xyz)
    quality=1.0
    for cell in star
        p=_surface_star_corners(cell.xyz,cell,xyz)
        quality=min(quality,cell.corners==4 ? MeshElementQuality._quadrangle_native_eta(p) :
            abs(_native_cell_triangle_gamma(p[1],p[2],p[3])))
    end
    return quality
end

# The nodes joined to `node` by an edge and their parameters, each once and in
# the order of the nodes.
function _surface_star_neighbours!(neighbours,uv_for::F,node,incident,cells,edges_of) where {F}
    empty!(neighbours)
    for index in incident
        family,nodes=cells[index]
        for (i,j) in edges_of[family]
            # Element edge tables are 0-based vertex slots.
            other=Int(nodes[i+1]==node ? nodes[j+1] : nodes[j+1]==node ? nodes[i+1] : 0)
            (other in (0,node) || any(entry->entry[1]==other,neighbours)) && continue
            uv=uv_for(other)
            uv===nothing || push!(neighbours,(other,(uv[1],uv[2])))
        end
    end
    return sort!(neighbours;by=first,alg=InsertionSort)
end

# Upstream `_relocate` (laplaceSmoothing): metric-weighted neighbour
# centroid in (u,v), five damped trials, each compared with the last accepted
# position. Returns the accepted (u,v), or `nothing` when no move was taken.
function _surface_laplace_vertex!(coords,uv_for::F,node,incident,cells,edges_of,model,tag;
        star=_SurfaceStarCell[],neighbours=Tuple{Int,NTuple{2,Float64}}[]) where {F}
    stored=uv_for(node)
    stored===nothing && return nothing
    before=(stored[1],stored[2])
    _surface_star_neighbours!(neighbours,uv_for,node,incident,cells,edges_of)
    after=(0.0,0.0);weight=0.0
    for (_,adjacent) in neighbours
        du=adjacent[1]-before[1];dv=adjacent[2]-before[2]
        norm=sqrt(du*du+dv*dv)
        norm>0 || continue
        du/=norm;dv/=norm
        metric=_surface_optimize_metric(model,tag,adjacent)
        metric===nothing && continue
        f=sqrt(metric[1]*du*du+2*metric[2]*du*dv+metric[3]*dv*dv)
        isfinite(f) || continue
        after=(after[1]+adjacent[1]*f,after[2]+adjacent[2]*f);weight+=f
    end
    weight>0 || return nothing
    after=(after[1]/weight,after[2]/weight)
    _surface_star!(star,coords,uv_for,node,incident,cells)
    actual=before;position=_surface_position(coords,node)
    state=_surface_star_state(star,actual,position)
    factor=1.0;moved=false
    for _ in 1:5
        trial=(after[1]*factor+before[1]*(1.0-factor),
               after[2]*factor+before[2]*(1.0-factor))
        point=_surface_optimize_lift(model,tag,trial)
        if point!==nothing
            trial_state=_surface_star_state(star,trial,point)
            if _surface_star_accepts(state,trial_state)
                actual=trial;position=point;state=trial_state;moved=true
            end
        end
        factor/=1.4
    end
    moved || return nothing
    coords[1,node],coords[2,node],coords[3,node]=position
    return Float64[actual[1],actual[2]]
end

# Parametric golden section on ξ∈[0,1] — mirrors
# Maximize_Quality_Golden_Section including its `worst` bookkeeping: the
# caller records f(0) first, accepts the full move when it already beats
# 0.5, and falls back to it when the refined best does not improve on it.
function _surface_golden_search(objective,tol,worst)
    lambda=0.5*(sqrt(5.0)-1.0);mu=0.5*(3.0-sqrt(5.0))
    a=0.0;b=1.0
    x1=b-lambda*(b-a);x2=a+lambda*(b-a)
    fx1=objective(x1);fx2=objective(x2)
    while abs(b-a)>=tol
        if fx1<fx2
            a=x1;abs(b-a)<tol&&break
            x1=x2;fx1=fx2;x2=b-mu*(b-a);fx2=objective(x2)
        else
            b=x2;abs(b-a)<tol&&break
            x2=x1;fx2=fx1;x1=a+mu*(b-a);fx1=objective(x1)
        end
    end
    final=objective(a)
    final<worst && return 0.0
    return a
end

# Upstream `relocateVertex(gf,ver,lt)`: parametric centroid + golden
# search; `relocateVertex2` real-space arm when the vertex stores no (u,v).
# Returns the accepted (u,v), `true` for the real-space arm (upstream
# leaves the vertex's stored parameters untouched there), or `nothing`.
function _surface_relocate_vertex!(coords,uv_for::F,node,incident,cells,
                                   model,tag;star=_SurfaceStarCell[]) where {F}
    _surface_star!(star,coords,uv_for,node,incident,cells)
    stored=uv_for(node)
    if stored===nothing
        # relocateVertex2 — real-space centroid + closestPoint projection.
        counter=0;cx=0.0;cy=0.0;cz=0.0
        for cell in star, i in 1:cell.corners
            cx+=cell.xyz[i][1];cy+=cell.xyz[i][2];cz+=cell.xyz[i][3]
            counter+=1
        end
        counter==0 && return nothing
        position=_surface_golden_move(star,(cx/counter,cy/counter,cz/counter),
            _surface_position(coords,node),
            point->_surface_optimize_closest(model,tag,point))
        position===nothing && return nothing
        coords[1,node],coords[2,node],coords[3,node]=position[2]
        return true
    end
    counter=0;cu=0.0;cv=0.0
    for index in incident, slot in cells[index][2]
        uv=uv_for(slot)
        uv===nothing || (cu+=uv[1];cv+=uv[2];counter+=1)
    end
    counter==0 && return nothing
    position=_surface_golden_move(star,(cu/counter,cv/counter),(stored[1],stored[2]),
        uv->_surface_optimize_lift(model,tag,uv))
    position===nothing && return nothing
    coords[1,node],coords[2,node],coords[3,node]=position[2]
    return Float64[position[1]...]
end

# The best place on the segment from `centre` to `origin`, as its parameter and
# its point on the surface; `nothing` if `place` finds none there.
function _surface_golden_move(star,centre,origin,place::P) where {P}
    at(xi)=map((a,b)->a*(1.0-xi)+b*xi,centre,origin)
    full=at(0.0);point=place(full)
    worst=point===nothing ? -1.0 : _surface_star_quality(star,point)
    if !(worst>0.5)
        xi=_surface_golden_search(1e-6,worst) do xi
            trial=place(at(xi))
            trial===nothing ? -1.0 : _surface_star_quality(star,trial)
        end
        xi==0.0 || (full=at(xi);point=place(full))
    end
    return point===nothing ? nothing : (full,point)
end

function _surface_optimize_closest(model,tag,point)
    discrete=_surface_optimize_discrete(model,tag)
    discrete===missing && return nothing
    if discrete!==nothing
        closest,_,triangle=Model._discrete_face_closest_point(discrete,point)
        return triangle==0 ? nothing : closest
    end
    closest,_=Model.model_closest_point(model,2,tag,collect(point))
    return (closest[1],closest[2],closest[3])
end

# Linear MixedMesh driver for Laplace2D/Relocate2D: per-face vertex→cell
# adjacency over the classified dim-2 linear cells, per-face niter passes
# over the face-owned vertices in deterministic tag order, then the same
# atomic coordinate/parameter commit as the quadratic arm.
function _optimize_surface_mixed_linear!(cached::MixedMesh,class,model,pairs,
                                         iterations,caller::AbstractString,
                                         relocate::Bool)
    class===nothing && return nothing
    nn=nnodes(cached)
    (length(class.node_entities)==nn &&
     length(class.node_parametric)==nn) || return nothing
    selected=Set{Tuple{Int,Int32}}(
        (dim,Int32(tag)) for (dim,tag) in pairs)
    faces=Dict{Int32,Vector{Tuple{Symbol,Vector{Int32}}}}()
    for block in cached.blocks
        block isa ElementBlock || continue
        spec=msh_spec(block.msh)
        (spec.dim==2&&spec.order==1&&spec.family in (:tri,:qua))||continue
        owners=get(class.cell_entities,block.msh,Int32[])
        length(owners)==size(block.nodes,2) || return nothing
        for column in axes(block.nodes,2)
            tag=owners[column]
            (isempty(selected)||(2,tag) in selected)||continue
            push!(get!(Vector{Tuple{Symbol,Vector{Int32}}},faces,tag),
                (spec.family,block.nodes[:,column]))
        end
    end
    isempty(faces) && return nothing
    coords=copy(cached.coords)
    params=copy(class.node_parametric)
    # The model is fixed while vertices move: each Plane frame is built once
    # (`_model_frame_scope`), not at every lifted trial position.
    moved=Model._model_frame_scope() do
        any_moved=false
        star=_SurfaceStarCell[];neighbours=Tuple{Int,NTuple{2,Float64}}[]
        for tag in sort!(collect(keys(faces)))
            # A discrete face without a parametrization has no place to move to.
            _surface_optimize_discrete(model,tag)===missing && continue
            any_moved|=_optimize_surface_face!(coords,params,class,model,tag,faces[tag],
                GeoExec._geo_seam_curves(model,Int(tag)),iterations,relocate,star,neighbours)
        end
        any_moved
    end
    moved || return nothing
    data=cached.entity_data
    mesh=_mixed_rebuild_metadata(cached,cached.blocks;coords,node_parametric=
        data!==nothing && length(data.node_parametric)==nn ? params : nothing)
    new_class=_mixed_rebind_class(class,mesh;node_parametric=params)
    _replace_mesh_cache_with_overlay_locked!(mesh,new_class,caller;
        preserve_visibility=true)
    return nothing
end

# The passes over the vertices of one face; whether one of them moved.
function _optimize_surface_face!(coords,params,class,model,tag,cells,seams,
                                 iterations,relocate,star,neighbours)
    # The cells of each node, by node: runs of the sorted (node, cell).
    corners=Tuple{Int32,Int32}[]
    sizehint!(corners,sum(cell->length(cell[2]),cells))
    for (index,(_,nodes)) in enumerate(cells),slot in nodes
        push!(corners,(slot,index))
    end
    sort!(corners)
    incidence=last.(corners)
    edges_of=Dict(:tri=>Elements._TRI_EDGES,:qua=>Elements._QUA_EDGES)
    uvmap=Dict{Int,Union{Nothing,NodeParameter}}()
    on_seam(node)=(owner=class.node_entities[node];
        owner[1]==1 && Int(owner[2]) in seams)
    # Every (u,v) a curve or point node has on this face: one per side of
    # a seam, else one.
    sides=Dict{Int,Vector{NodeParameter}}()
    here=Ref{Union{Nothing,NodeParameter}}(nothing)
    # Per-face (u,v) lookup: stored parameters for face-owned nodes,
    # `model_parametrization` projections for edge/point-owned
    # neighbours — `reparamMeshVertexOnFace` upstream — and, for a node
    # on a seam, its side next to the moving vertex.  Accepted moves
    # are written back so later vertices see the updated parametric
    # position just like upstream's setParameter.
    uv_for=function(node)
        owner=class.node_entities[node]
        if !isempty(seams) && owner[1] in (0,1)
            images=get!(sides,node) do
                GeoExec._geo_surface_images(model,Int(tag),seams,owner,params[node],
                    Base.view(coords,:,node);
                    old_ruled_surface=!iszero(OPTIONS["Geometry.OldRuledSurface"]))
            end
            if length(images)>1
                centre=here[]
                centre===nothing && return first(images)
                return argmin(side->abs2(side[1]-centre[1])+
                    abs2(side[2]-centre[2]),images)
            end
        end
        return get!(uvmap,node) do
            _surface_optimize_uv(model,class,tag,node,coords,params)
        end
    end
    layer=get(model.meshing.layer_nodes,Int(tag),nothing)
    any_moved=false
    for _ in 1:iterations
        stop=0
        while stop<length(corners)
            start=stop+1;vertex=Int(first(corners[start]));stop=start
            while stop<length(corners) && first(corners[stop+1])==vertex;stop+=1;end
            class.node_entities[vertex]==(2,Int32(tag)) || continue
            layer!==nothing && _surface_position(coords,vertex) in layer && continue
            incident=@view incidence[start:stop]
            relocate && !isempty(seams) &&
                any(index->any(on_seam,cells[index][2]),incident) && continue
            here[]=uv_for(vertex)
            result=relocate ?
                _surface_relocate_vertex!(coords,uv_for,vertex,incident,
                    cells,model,tag;star) :
                _surface_laplace_vertex!(coords,uv_for,vertex,incident,
                    cells,edges_of,model,tag;star,neighbours)
            result===nothing && continue
            any_moved=true
            result===true || (uvmap[vertex]=params[vertex]=NodeParameter(result))
        end
    end
    return any_moved
end

# Same arm for a legacy simplex cache's retained curved overlay.  The linear
# skeleton and its corner vertices stay untouched; each face-owned mid with a
# stored surface parameter gets a slider like upstream's parametric
# relocateVertex.  Accepted parameter states are written into a plan-local
# copy of `class.mid_parametric` so the publish step keeps actual midpoint
# geometry and its parametric support together.
function _optimize_relocate2d_overlay!(cached::Mesh, class, overlay, pairs,
                                       iterations, caller::AbstractString)
    model = _model_locked()
    base = nnodes(cached)
    mids = LAST_MESH_HIGH_ORDER_MIDS[]
    cells = _p2_cells(overlay)
    selected = Set{Tuple{Int,Int32}}(
        (dim, Int32(tag)) for (dim, tag) in pairs)
    sliders = Dict{Int32,HighOrder._P2ParametricSupport}()
    for column in axes(cells, 2), (slot, i, j) in _p2_edge_slots(overlay)
        v = cells[slot, column]
        haskey(sliders, v) && continue
        index = v - base
        (1 <= index <= length(mids)) || continue
        owner = mids[index]
        owner[1] == 2 || continue
        (isempty(selected) || (2, owner[2]) in selected) || continue
        key = minmax(cells[i, column], cells[j, column])
        stored = class === nothing ? nothing :
            get(class.mid_parametric, key, nothing)
        stored === nothing && continue
        support = _high_order_optimize_surface_support(
            model, Int(owner[2]), stored)
        support === nothing || (sliders[v] = support)
    end
    isempty(sliders) && return nothing
    coords = copy(overlay.coords)
    stats = HighOrder.optimize_p2_interior!(coords,
        ((_p2_etype(overlay), cells),), falses(nnodes(overlay));
        itermax=_high_order_optimize_int_option("Mesh.HighOrderIterMax", 100),
        passes=iterations, sliders=sliders,
        threshold_min=Inf, threshold_max=Inf)
    stats[1] == 0 && return nothing
    updated_mids = class === nothing ? nothing : copy(class.mid_parametric)
    if updated_mids !== nothing
        for (v, support) in sliders
            key = get(class.mid_keys, v, nothing)
            key === nothing && continue
            isequal(support.u, get(updated_mids, key, nothing)) ||
                (updated_mids[key] = copy(support.u))
        end
    end
    new_class = class === nothing || isequal(updated_mids, class.mid_parametric) ?
        class :
        _MeshClassification(cached, class.entity, class.entities,
            class.node_entities, class.boundaries, class.seg_entities,
            class.tri_entities, class.tet_entities, class.cell_entities,
            class.public_tags, class.edge_entities, class.face_entities,
            class.quad_entities, class.node_parametric, updated_mids,
            class.mid_keys)
    edited = overlay isa P2Mesh ?
        P2Mesh(coords, overlay.tet10; tet_tag=overlay.tet_tag,
               require_positive_tets=false, _check_geometry=false) :
        P2TriMesh(coords, overlay.tri6; tri_tag=overlay.tri_tag,
                  _check_geometry=false)
    _replace_mesh_cache_with_overlay_locked!(cached, new_class, caller;
        prepared_overlay=(edited, copy(mids)), preserve_visibility=true)
    return nothing
end

# `API.mesh.optimize("HighOrder")` and `("HighOrderElastic")` — the dedicated
# upstream method names for the staged interior relocation.  `niter` is not
# consulted upstream (Mesh.HighOrderIterMax/PassMax drive the engine) and
# `force`/`dimTags` are ignored like the native entries; a mesh without any
# certified quadratic block draws upstream's "linear elements" warning.
function _optimize_high_order_locked!(method, pairs, caller::AbstractString)
    model = _model_locked()
    cached = _cached_mesh_locked(caller)
    class = _cached_classification_locked(cached)
    isempty(pairs) ||
        @warn "Entity selection in the mesh optimizer is ignored"
    elastic = method == "HighOrderElastic"
    _native_diagnostic_emit_locked(:info, elastic ?
        "Applying elastic analogy to high-order mesh..." :
        "Optimizing high-order mesh...")
    if cached isa MixedMesh
        work = MixedMesh(copy(cached.coords), cached.blocks;
            physical_names=cached.physical_names,
            entity_data=cached.entity_data,
            elementary_entities=cached.elementary_entities,
            periodic_links=cached.periodic_links,
            ancillary_sections=cached.ancillary_sections,
            data_sections=cached.data_sections,
            partition_data=cached.partition_data)
        result = _high_order_optimize_mixed_stages!(work, class, model,
            caller; elastic=elastic, banded=!elastic)
        result === nothing && return _optimize_high_order_linear_notice()
        stats, slid = result
        stats[1] == 0 && return nothing
        mesh = work
        new_class = class === nothing ? nothing :
            _mixed_rebind_class(class, mesh)
        if !isempty(slid)
            mesh, new_class = _high_order_optimize_commit_sliders(
                mesh, new_class, slid)
        end
        _replace_mesh_cache_with_overlay_locked!(mesh, new_class, caller;
            preserve_visibility=true)
        return nothing
    end
    overlay = _high_order_overlay(cached)
    if overlay !== nothing
        edited = overlay isa P2Mesh ?
            P2Mesh(copy(overlay.coords), copy(overlay.tet10);
                tet_tag=copy(overlay.tet_tag), require_positive_tets=false,
                _check_geometry=false) :
            P2TriMesh(copy(overlay.coords), copy(overlay.tri6);
                tri_tag=copy(overlay.tri_tag), _check_geometry=false)
        stats = _high_order_optimize_overlay_stages!(edited,
            LAST_MESH_HIGH_ORDER_MIDS[]; elastic=elastic, banded=!elastic,class=class)
        stats === nothing && return _optimize_high_order_linear_notice()
        stats[1] == 0 && return nothing
        _replace_mesh_cache_with_overlay_locked!(cached, class, caller;
            prepared_overlay=(edited, copy(LAST_MESH_HIGH_ORDER_MIDS[])),
            preserve_visibility=true)
        return nothing
    end
    return _optimize_high_order_linear_notice()
end

function _optimize_high_order_linear_notice()
    # `HighOrderMeshOptimizer`/`HighOrderMeshElasticAnalogy` report this exact
    # warning and return the mesh untouched.
    _native_diagnostic_emit_locked(:warning,
        "Applying high-order mesh optimizer to mesh with linear elements")
    return nothing
end
