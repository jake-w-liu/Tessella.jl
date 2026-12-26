# Small-strain isotropic elasticity on the straight-sided reference mesh.
# All interior degrees of freedom participate, including primary vertices.
# The original curved boundary is the Dirichlet displacement; a candidate
# is published only after the existing whole-element positivity certificates.
using LinearAlgebra: qr, dot
using ..FEMLinearSolvers: _fem_solve_spd
using ..MeshFunctionSpaces: mesh_basis_functions
using ..Elements: msh_dimension

function _elastic_reference(coords, blocks)
    reference = copy(coords)
    primary = falses(size(coords,2))
    for (msh,cells) in blocks
        fam = _p2opt_family(msh)
        for t in axes(cells,2), k in 1:fam.primary
            primary[cells[k,t]] = true
        end
    end
    for (msh,cells) in blocks
        fam = _p2opt_family(msh)
        for t in axes(cells,2)
            for (k,a,b) in fam.edge_slots
                v = cells[k,t]
                primary[v] && continue
                for d in 1:3
                    reference[d,v] = _midpoint_coordinate(
                        coords[d,cells[a,t]],coords[d,cells[b,t]])
                end
            end
            for (k,slots) in fam.face_slots
                v = cells[k,t]
                primary[v] && continue
                for d in 1:3
                    reference[d,v] = sum(coords[d,cells[a,t]]/length(slots) for a in slots)
                end
            end
            for k in fam.interior_slots
                v = cells[k,t]
                for d in 1:3
                    reference[d,v] = sum(coords[d,cells[a,t]]/fam.primary for a in 1:fam.primary)
                end
            end
        end
    end
    return reference
end

function _elastic_boundary_nodes(blocks)
    facets = Dict{Tuple,Tuple{Int,Vector{Int}}}()
    for (msh,cells) in blocks
        fam = _p2opt_family(msh)
        for t in axes(cells,2), facet in fam.facets
            key = Tuple(sort!([Int(cells[a,t]) for a in facet]))
            nodes = [Int(cells[a,t]) for a in facet]
            for (k,a,b) in fam.edge_slots
                a in facet && b in facet && push!(nodes,Int(cells[k,t]))
            end
            for (k,slots) in fam.face_slots
                all(a -> a in facet,slots) && push!(nodes,Int(cells[k,t]))
            end
            previous = get(facets,key,(0,Int[]))
            facets[key] = (previous[1]+1,nodes)
        end
    end
    boundary = Set{Int}()
    for (count,nodes) in values(facets)
        count == 1 && union!(boundary,nodes)
    end
    return boundary
end

function _elastic_component_root!(parent::Dict{Int,Int}, node::Int)
    root = node
    while parent[root] != root
        root = parent[root]
    end
    while node != root
        following = parent[node]
        parent[node] = root
        node = following
    end
    return root
end

# Disconnected domains have independent linear systems. A local coordinate and
# displacement scale for each prevents a distant large component from erasing
# small finite geometry or underflowing its Dirichlet load.
function _elastic_components(domain)
    parent = Dict{Int,Int}()
    for (_,cells) in domain, t in axes(cells,2)
        firstnode = Int(cells[1,t])
        get!(parent,firstnode,firstnode)
        for node in Base.view(cells,:,t)
            v = Int(node)
            get!(parent,v,v)
            a = _elastic_component_root!(parent,firstnode)
            b = _elastic_component_root!(parent,v)
            parent[b] = a
        end
    end
    groups = Dict{Int,Dict{Int,Vector{Int}}}()
    for (b,(_,cells)) in enumerate(domain), t in axes(cells,2)
        root = _elastic_component_root!(parent,Int(cells[1,t]))
        byblock = get!(groups,root,Dict{Int,Vector{Int}}())
        push!(get!(byblock,b,Int[]),t)
    end
    length(groups) == 1 && return [domain]
    return [[(domain[b][1],domain[b][2][:,byblock[b]])
             for b in sort!(collect(keys(byblock)))]
            for (_,byblock) in sort!(collect(groups);by=first)]
end

# The Jacobian's columns as an orthonormal basis times an upper triangle, by Gram-Schmidt
# with a second projection. Forming J'J instead would square the aspect ratio.
@inline function _elastic_frame(columns::NTuple{D,NTuple{3,Float64}}) where D
    dot3(a,b) = a[1]*b[1]+a[2]*b[2]+a[3]*b[3]
    zero3 = (0.0,0.0,0.0)
    q1 = q2 = q3 = zero3
    r12 = r13 = r23 = 0.0
    r11 = hypot(columns[1]...)
    q1 = columns[1]./r11
    v = columns[2]
    for _ in 1:2
        c = dot3(q1,v); r12 += c; v = v.-c.*q1
    end
    r22 = hypot(v...)
    q2 = v./r22
    r33 = 1.0
    if D == 3
        v = columns[3]
        for _ in 1:2
            c = dot3(q1,v); r13 += c; v = v.-c.*q1
            c = dot3(q2,v); r23 += c; v = v.-c.*q2
        end
        r33 = hypot(v...)
        q3 = v./r33
    end
    return (q1,q2,q3),(r11,r22,r33),(r12,r13,r23)
end

# Add the stiffness of `cells` on the `normalized` reference positions to the triplets of
# the unknown nodes (`indices`); known displacements go to the right-hand side.
function _elastic_assemble!(rows::Vector{Int},columns::Vector{Int},values::Vector{Float64},
        rhs::Vector{Float64},cells::Matrix{Int32},normalized::Matrix{Float64},
        displacement::Matrix{Float64},indices::Dict{Int,Int},gradients::Array{Float64,3},
        weights::Vector{Float64},::Val{D},mu::Float64,lambda::Float64) where D
    nn = size(cells,1)
    products = zeros(3nn,3nn)      # integral of the products of the gradients' components
    slope = zeros(3nn)
    unknown = zeros(Int,nn)
    entries = 9*nn*nn*size(cells,2)
    sizehint!(rows,length(rows)+entries);sizehint!(columns,length(columns)+entries)
    sizehint!(values,length(values)+entries)
    @inbounds for t in axes(cells,2)
        fill!(products,0.0)
        for i in 1:nn;unknown[i] = get(indices,Int(cells[i,t]),0);end
        for q in eachindex(weights)
            jacobian = ntuple(Val(D)) do axis
                x = y = z = 0.0
                for i in 1:nn
                    v = cells[i,t]; g = gradients[axis,i,q]
                    x += normalized[1,v]*g; y += normalized[2,v]*g; z += normalized[3,v]*g
                end
                (x,y,z)
            end
            (q1,q2,q3),(r11,r22,r33),(r12,r13,r23) = _elastic_frame(jacobian)
            all(v -> isfinite(v) && v > 0,(r11,r22,r33)) ||
                throw(ArgumentError("degenerate elastic reference element"))
            # Weight the gradients before division: multiplying the determinant by
            # squared unweighted gradients can underflow or overflow separately.
            root = sqrt(r11)*sqrt(r22)*sqrt(r33)
            isfinite(root) && root > 0 ||
                throw(ArgumentError("unrepresentable elastic reference measure"))
            for i in 1:nn
                y1 = gradients[1,i,q]*root/r11
                y2 = (gradients[2,i,q]*root-r12*y1)/r22
                y3 = D == 3 ? (gradients[3,i,q]*root-r13*y1-r23*y2)/r33 : 0.0
                for a in 1:3
                    slope[3(i-1)+a] = q1[a]*y1+q2[a]*y2+q3[a]*y3
                end
            end
            weight = weights[q]
            for column in 1:3nn
                factor = weight*slope[column]
                @simd for row in 1:column
                    products[row,column] += slope[row]*factor
                end
            end
        end
        for j in 1:nn, i in 1:j
            ii = unknown[i]; jj = unknown[j]
            ii == 0 && jj == 0 && continue
            value(a,b) = (r = 3(i-1)+a; c = 3(j-1)+b; products[min(r,c),max(r,c)])
            trace = value(1,1)+value(2,2)+value(3,3)
            for b in 1:3, a in 1:3
                entry = (a == b ? mu*trace : 0.0)+mu*value(b,a)+lambda*value(a,b)
                iszero(entry) && continue
                # Both halves of the symmetric matrix take the same rounded value.
                if ii != 0 && jj != 0
                    push!(rows,3(ii-1)+a);push!(columns,3(jj-1)+b);push!(values,entry)
                    if i != j
                        push!(rows,3(jj-1)+b);push!(columns,3(ii-1)+a);push!(values,entry)
                    end
                elseif ii != 0
                    rhs[3(ii-1)+a] -= entry*displacement[b,cells[j,t]]
                else
                    rhs[3(jj-1)+b] -= entry*displacement[a,cells[i,t]]
                end
            end
        end
    end
    return nothing
end

# The surface cells that the elastic analogy moves. As in Gmsh, these are the cells whose
# scaled Jacobian falls below `threshold` and `layers` rings of cells around them; the
# cells flagged in `always` (faces without a geometry) take part in any case.
function _elastic_surface_cells(coords, blocks, threshold::Float64, layers::Int, always)
    taken = [BitVector(fam.volume || (always !== nothing && always[b][t]) ||
                       _p2_scaled_range(fam,coords,cells,t)[1] < threshold for t in axes(cells,2))
             for (b,(msh,cells)) in enumerate(blocks) for fam in (_p2opt_family(msh),)]
    reached = falses(size(coords,2))
    for _ in 1:layers
        for (b,(msh,cells)) in enumerate(blocks)
            fam = _p2opt_family(msh)
            fam.volume && continue
            for t in findall(taken[b]), i in 1:fam.primary
                reached[cells[i,t]] = true
            end
        end
        any(reached) || break
        for (b,(msh,cells)) in enumerate(blocks)
            fam = _p2opt_family(msh)
            fam.volume && continue
            for t in axes(cells,2)
                taken[b][t] |= any(i -> reached[cells[i,t]],1:fam.primary)
            end
        end
    end
    return taken
end

function elastic_p2!(coords, allblocks; poisson::Real=0.33,
        ownership=nothing, project=nothing, itermax::Int=100,
        passes::Int=25, surface_threshold::Float64=Inf, surface_layers::Int=0,
        surface_always=nothing)
    isfinite(poisson) && -1 < poisson < 0.5 ||
        throw(ArgumentError("High-order elastic Poisson ratio must lie in (-1, 0.5)"))
    itermax >= 0 && passes >= 0 || throw(ArgumentError("negative elastic iteration limit"))
    allblocks = collect(allblocks)
    original = copy(coords)
    optimized = [b for (b,(msh,cells)) in enumerate(allblocks)
                 if _p2opt_family(msh) !== nothing && size(cells,2)>0]
    blocks = [(Int32(allblocks[b][1]),allblocks[b][2]) for b in optimized]
    isempty(blocks) && return ((0,NaN,NaN,0,0),Dict{Int,Vector{Float64}}())
    before = minimum(_p2opt_elem_jac(coords,_p2opt_family(msh),cells,t)
                     for (msh,cells) in blocks for t in axes(cells,2))
    (itermax == 0 || passes == 0) &&
        return ((0,before,before,0,0),Dict{Int,Vector{Float64}}())
    taken = _elastic_surface_cells(coords,blocks,surface_threshold,surface_layers,
        surface_always === nothing ? nothing : surface_always[optimized])
    any(any,taken) || return ((0,before,before,0,0),Dict{Int,Vector{Float64}}())
    reference = _elastic_reference(coords,blocks)
    used = sort!(unique!([Int(v) for (_,cells) in blocks for v in cells]))
    target = copy(original)
    normalized = zeros(size(reference))
    displacement = zeros(size(reference))
    mu = 1/(2*(1+Float64(poisson)))
    lambda = Float64(poisson)/((1+Float64(poisson))*(1-2*Float64(poisson)))
    higher_nodes = Set{Int}()
    accepted_parameters = Dict{Int,Vector{Float64}}()
    for dimension in (3,2)
        domain = [(msh,all(flags) ? cells : cells[:,flags]) for ((msh,cells),flags) in zip(blocks,taken)
                  if (_p2opt_family(msh).volume ? 3 : 2) == dimension && any(flags)]
        isempty(domain) && continue
        active = Set{Int}(Int(v) for (_,cells) in domain for v in cells)
        if dimension == 2
            # Surface blocks attached to a volume are its Dirichlet boundary.
            domain = [(msh,cells[:,[all(v -> !(Int(v) in higher_nodes),cells[:,t])
                       for t in axes(cells,2)]]) for (msh,cells) in domain]
            filter!(block -> size(block[2],2)>0,domain)
            isempty(domain) && continue
            active = Set{Int}(Int(v) for (_,cells) in domain for v in cells)
        else
            union!(higher_nodes,active)
        end
        for domain in _elastic_components(domain)
            component_nodes = sort!(unique!([Int(v) for (_,cells) in domain for v in cells]))
            active = Set(component_nodes)
            origin = copy(reference[:,first(component_nodes)])
            scale = maximum(abs(reference[d,v]-origin[d]) for v in component_nodes for d in 1:3)
            isfinite(scale) && scale > 0 ||
                throw(ArgumentError("invalid elastic reference extent"))
            for v in component_nodes, d in 1:3
                normalized[d,v] = (reference[d,v]-origin[d])/scale
                displacement[d,v] = (original[d,v]-reference[d,v])/scale
            end
            boundary = _elastic_boundary_nodes(domain)
            # A node also used by an unoptimized family cannot move without a
            # positivity certificate for that other element.
            foreign = Set{Int}()
            for (msh,cells) in allblocks
                if _p2opt_family(msh) === nothing && msh_dimension(msh) >= dimension
                    union!(foreign,Int(v) for v in cells)
                end
            end
            unknown = sort!([v for v in active if !(v in boundary) && !(v in foreign) &&
                (ownership === nothing || ownership[v] == dimension)])
            isempty(unknown) && continue
            indices = Dict(v=>i for (i,v) in enumerate(unknown))
            ndofs = 3length(unknown)
            rows=Int[]; columns=Int[]; values=Float64[]; rhs=zeros(ndofs)
            for (msh,cells) in domain
                points,weights = mesh_integration_points(msh,"Gauss6")
                _,flat,_ = mesh_basis_functions(msh,points,"GradLagrange")
                _elastic_assemble!(rows,columns,values,rhs,convert(Matrix{Int32},cells),normalized,displacement,
                    indices,reshape(Vector{Float64}(flat),3,size(cells,1),:),
                    Vector{Float64}(weights),Val(dimension),mu,lambda)
            end
            solution = _fem_solve_spd(ndofs,rows,columns,values,rhs)
            for (i,v) in enumerate(unknown), d in 1:3
                target[d,v] = reference[d,v]+scale*solution[3(i-1)+d]
            end
        end
    end
    all(isfinite,target) || throw(ArgumentError("nonfinite elastic target"))
    trials = 0
    candidate = copy(original)
    for step in 0:24
        trials += 1
        factor = 2.0^(-step)
        empty!(accepted_parameters)
        copyto!(candidate,original)
        for v in used
            all(d -> target[d,v] == original[d,v],1:3) && continue
            point = [original[d,v]+factor*(target[d,v]-original[d,v]) for d in 1:3]
            if project !== nothing
                projected = project(v,point)
                projected === nothing && continue
                point,parameter = projected
                parameter === nothing || (accepted_parameters[v]=parameter)
            end
            candidate[:,v] .= point
        end
        if all(_p2opt_certify(_p2opt_family(msh).kind,candidate,cells,t)
               for (msh,cells) in blocks for t in axes(cells,2))
            copyto!(coords,candidate)
            moved = count(v -> any(d -> coords[d,v] != original[d,v],1:3),used)
            after = minimum(_p2opt_elem_jac(coords,_p2opt_family(msh),cells,t)
                            for (msh,cells) in blocks for t in axes(cells,2))
            return ((moved,before,after,1,trials),accepted_parameters)
        end
    end
    copyto!(coords,original)
    return ((0,before,before,1,trials),Dict{Int,Vector{Float64}}())
end
