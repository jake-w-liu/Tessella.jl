"""Internal sparse finite-element linear solvers, with no external solver runtime."""
module FEMLinearSolvers

using LinearAlgebra: norm, dot

# The positions `candidates` ordered by `keys`, which lie in 1:n; equal keys keep their order.
function _fem_counting_order(keys::Vector{Int}, candidates, n::Int)
    start = zeros(Int,n+1)
    for k in candidates
        start[keys[k]+1] += 1
    end
    start[1] = 1
    for i in 2:n+1
        start[i] += start[i-1]
    end
    order = Vector{Int}(undef,length(candidates))
    for k in candidates
        order[start[keys[k]]] = k
        start[keys[k]] += 1
    end
    return order
end

# Assemble duplicate COO entries deterministically, then equilibrate symmetrically.
# Dirichlet unknowns must already have been eliminated by the caller.
function _fem_solve_spd(n::Int, rows::Vector{Int}, columns::Vector{Int},
        values::Vector{Float64}, rhs::Vector{Float64};
        rtol::Real=1e-11, maxiter::Int=max(200, 4n))
    n >= 0 || throw(ArgumentError("FEM system size must be nonnegative"))
    length(rhs) == n || throw(DimensionMismatch("FEM right-hand side"))
    length(rows) == length(columns) == length(values) ||
        throw(DimensionMismatch("FEM sparse triplets"))
    isfinite(rtol) && 0 < rtol < 1 || throw(ArgumentError("invalid FEM tolerance"))
    maxiter >= 0 || throw(ArgumentError("negative FEM iteration limit"))
    all(isfinite, rhs) || throw(ArgumentError("nonfinite FEM right-hand side"))
    for k in eachindex(values)
        1 <= rows[k] <= n && 1 <= columns[k] <= n ||
            throw(ArgumentError("FEM sparse index out of range"))
        isfinite(values[k]) || throw(ArgumentError("nonfinite FEM matrix entry"))
    end
    n == 0 && return Float64[]
    # Sort by column, then by row. Both passes are stable, so equal positions are
    # added in the order of the input.
    bycolumn = _fem_counting_order(columns,eachindex(columns),n)
    order = _fem_counting_order(rows,bycolumn,n)
    rowptr = ones(Int,n+1)
    cols = Int[]; coefficients = Float64[]
    sizehint!(cols,length(order)÷2); sizehint!(coefficients,length(order)÷2)
    row = 0
    for k in order
        i, j, v = rows[k], columns[k], values[k]
        if i == row && cols[end] == j
            coefficients[end] += v
        else
            while row < i
                row += 1
                rowptr[row] = length(cols)+1
            end
            push!(cols,j); push!(coefficients,v)
        end
    end
    while row <= n
        row += 1
        rowptr[row] = length(cols)+1
    end
    all(isfinite,coefficients) || throw(ArgumentError("FEM matrix accumulation overflow"))
    entry(i,j) = begin
        k = searchsortedfirst(cols,j,rowptr[i],rowptr[i+1]-1,Base.Order.Forward)
        k < rowptr[i+1] && cols[k] == j ? coefficients[k] : 0.0
    end
    diagonal = [entry(i,i) for i in 1:n]
    all(v -> isfinite(v) && v > 0, diagonal) ||
        throw(ArgumentError("FEM matrix needs positive diagonal entries"))
    # An asymmetric assembly is an error, rather than input for a different solver.
    for i in 1:n, k in rowptr[i]:rowptr[i+1]-1
        v = coefficients[k]; w = entry(cols[k],i)
        abs(v-w) <= 32eps(Float64)*max(abs(v),abs(w),floatmin(Float64)) ||
            throw(ArgumentError("FEM matrix is not symmetric"))
    end
    roots = sqrt.(diagonal)
    for i in 1:n, k in rowptr[i]:rowptr[i+1]-1
        j = cols[k]
        coefficients[k] = i == j ? 1.0 : (coefficients[k]/roots[i])/roots[j]
        isfinite(coefficients[k]) || throw(ArgumentError("FEM equilibration overflow"))
    end
    b = rhs ./ roots
    all(isfinite,b) || throw(ArgumentError("FEM right-hand-side equilibration overflow"))
    scale = maximum(abs,b)
    scale == 0 && return zeros(n)
    b ./= scale
    target = Float64(rtol)*norm(b)
    x = zeros(n)
    residual = copy(b)
    direction = copy(b)
    product = zeros(n)
    rr = dot(residual,residual)
    # The assembly checked every index.
    function multiply!(out, input)
        @inbounds for i in 1:n
            s = 0.0
            for k in rowptr[i]:rowptr[i+1]-1
                s = muladd(coefficients[k],input[cols[k]],s)
            end
            out[i] = s
        end
    end
    converged = false
    for iteration in 1:maxiter
        multiply!(product,direction)
        curvature = dot(direction,product)
        isfinite(curvature) && curvature > 0 ||
            throw(ArgumentError("FEM matrix is not positive definite"))
        alpha = rr/curvature
        for i in 1:n
            x[i] += alpha*direction[i]
            residual[i] -= alpha*product[i]
        end
        next_rr = dot(residual,residual)
        if sqrt(next_rr) <= target
            # Recurrence residuals can drift; acceptance uses the actual operator.
            multiply!(product,x)
            for i in 1:n
                residual[i] = b[i]-product[i]
            end
            next_rr = dot(residual,residual)
            if sqrt(next_rr) <= target
                converged = true
                break
            end
            copyto!(direction,residual)
        else
            beta = next_rr/rr
            for i in 1:n
                direction[i] = residual[i]+beta*direction[i]
            end
        end
        isfinite(next_rr) || throw(ArgumentError("nonfinite FEM solver residual"))
        rr = next_rr
    end
    converged || throw(ArgumentError("FEM conjugate-gradient solve did not converge"))
    for i in 1:n
        x[i] = (x[i]*scale)/roots[i]
    end
    all(isfinite,x) || throw(ArgumentError("FEM solution is not representable"))
    return x
end

end # module
