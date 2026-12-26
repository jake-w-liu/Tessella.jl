# Periodic entity maps may contain just the primary nodes. Recover each
# interpolation pair by transporting its integer barycentric coordinates,
# including reversed edges and permuted triangular faces.
function _check_periodic_point(coords, slave, master, transform, tolerance)
    transform === nothing && return
    point = Tessella.Model._model_affine_point(transform..., view(coords,:,master),
        "gridap_model", Int(master))
    for axis in 1:3
        x, y = coords[axis,slave], point[axis]
        abs(x-y) <= max(tolerance, 8eps(max(abs(x),abs(y)))) || throw(ArgumentError(
            "periodic nodes $slave and $master disagree with their affine map"))
    end
end

function _check_periodic_geometry(mesh, traces)
    x = mesh.coords
    # Use the native periodic matching tolerance relative to the mesh size.
    # Scale before taking the norm. Even a single axis can span more
    # than floatmax, in which case scale its endpoints before subtracting.
    spans = ntuple(3) do axis
        lo, hi = extrema(view(x,axis,:))
        span = hi - lo
        isfinite(span) ? 1e-8 * span : 1e-8 * hi - 1e-8 * lo
    end
    tolerance = hypot(spans...)
    owners = Dict{Int32,Vector{Int}}()
    transforms = map(mesh.periodic_links) do link
        link.affine === nothing ? nothing : Tessella.Transform._periodic_affine_3x4(link.affine)
    end
    maps = [Dict(zip(link.slave_nodes,link.master_nodes)) for link in mesh.periodic_links]
    for (i,mapping) in enumerate(maps)
        for (slave,master) in mapping
            _check_periodic_point(x,slave,master,transforms[i],tolerance)
            isempty(traces) || push!(get!(Vector{Int},owners,slave),i)
        end
    end
    isempty(owners) && return
    for (key,slave) in traces
        # The sorted zero padding is first, so the last vertex is active.
        for i in get(owners,key[3][1],())
            mapping = maps[i]
            all(p -> iszero(p[1]) || haskey(mapping,p[1]),key) || continue
            target = _sorted(map(key) do (vertex,weight)
                (iszero(vertex) ? vertex : mapping[vertex], weight)
            end)
            master = get(traces,target,Int32(0))
            iszero(master) && continue
            get(mapping,slave,master) == master || throw(ArgumentError(
                "periodic node $slave does not match its interpolation position"))
            _check_periodic_point(x,slave,master,transforms[i],tolerance)
        end
    end
end

# The mixed-mesh Jacobian certificate covers dimensions two and three.
# For a standalone high-order line, bound the tangent in Bernstein form.
# A rotated or bent line need only have one nonzero component locally.
#
# Expand L_i(t) = product((p-j)t - j(1-t), j != i) / product(i-j, j != i).
# Clearing (p!)^2 from the Bernstein denominators gives integer controls.
# Consecutive differences give the derivative up to one positive scale.
function _line_derivative_weights(p)
    controls = Matrix{BigInt}(undef,p+1,p+1)
    for i in 0:p
        coeff = zeros(BigInt,p+1)
        coeff[1] = 1
        for j in 0:p
            j == i && continue
            for k in p:-1:1
                coeff[k+1] = (p-j)*coeff[k] - j*coeff[k+1]
            end
            coeff[1] *= -j
        end
        # MSH lists both endpoints first, then the interior nodes.
        column = i == 0 ? 1 : i == p ? 2 : i+2
        factor = (-1)^(p-i) * binomial(p,i)
        for k in 0:p
            controls[k+1,column] = coeff[k+1] * factor * factorial(k) * factorial(p-k)
        end
    end
    return diff(controls; dims=1)
end

function _regular_tangent(controls, depth)
    any(c -> all(>(0),c) || all(<(0),c),eachcol(controls)) && return true
    (depth == 0 || all(iszero,view(controls,1,:)) ||
        all(iszero,view(controls,size(controls,1),:))) && return false
    # Exact de Casteljau subdivision at 1/2, clearing powers of two.
    left, right = similar(controls), similar(controls)
    n = size(controls,1)
    for k in 1:n, axis in 1:3
        left[k,axis] = controls[1,axis] << (n-k)
        right[n-k+1,axis] = controls[n-k+1,axis] << (n-k)
        for i in 1:n-k
            controls[i,axis] += controls[i+1,axis]
        end
    end
    return _regular_tangent(left,depth-1) && _regular_tangent(right,depth-1)
end

function _check_lines(mesh, spec)
    weights = _line_derivative_weights(spec.order)
    controls = Matrix{BigInt}(undef,spec.order,3)
    for block in mesh.blocks
        block.msh == spec.msh || continue
        for cell in eachcol(block.nodes)
            for axis in 1:3
                x = Tessella.Predicates._common_ints(Tuple(view(mesh.coords,axis,cell)))
                for k in axes(controls,1)
                    controls[k,axis] = sum(j -> weights[k,j] * x[j],eachindex(cell))
                end
            end
            _regular_tangent(controls,48) || throw(ArgumentError(
                "cannot certify a nonzero tangent on high-order line $cell"))
        end
    end
end

function _check_gridap_geometry(mesh, spec)
    if spec.dim == 1
        spec.order > 1 && _check_lines(mesh,spec)
        traces = ()
    else
        traces = _check_traces(mesh,spec)
    end
    isempty(mesh.periodic_links) || _check_periodic_geometry(mesh,traces)
    return
end
