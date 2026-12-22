# SPDX-FileCopyrightText: 1997-2025 C. Geuzaine, J.-F. Remacle
# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT AND GPL-2.0-or-later
# Julia adaptation of Gmsh 4.15.2 src/mesh/qualityMeasuresJacobian.cpp, 2026.
# See LICENSES/README.md and LICENSES/NOTICES.md.

# Inverse gradient error (IGE) of one element: the minimum over the element of
# det(J) divided by the lengths of the edge directions, 1 for the ideal shape.
# Port of `jacobianBasedQuality::minIGEMeasure` of Gmsh 4.15.2: a lower bound from
# Bernstein coefficients, refined by subdivision. `Plugin(AnalyseMeshQuality)` uses
# it; the public "minSIGE" samples a related quantity at a few points instead.

# Bernstein coefficients on the grid of their exponents. Multiplied by the binomial
# factors of the degree they are those of an ordinary polynomial, so a product is a
# convolution. The two sides of a quotient carry the same factors.
struct _PluginBernsteinGrid
    position::Vector{CartesianIndex{3}}
    factor::Vector{Float64}
    size::NTuple{3,Int}
end

function _plugin_bernstein_grid(space)
    family=space.family;degree=space.degree
    orders=family===:pyr ? (space.nij,space.nij,space.nk) :
        (degree,degree,family in (:tri,:qua) ? 0 : degree)
    simplex=family===:tet ? 3 : family in (:tri,:pri) ? 2 : 0
    factor=map(space.exponents) do exponent
        value=1.0;left=orders[1]
        for axis in 1:3
            value*=binomial(axis<=simplex ? left : orders[axis],exponent[axis])
            left-=exponent[axis]
        end
        value
    end
    return _PluginBernsteinGrid([CartesianIndex(e.+1) for e in space.exponents],
        factor,orders.+1)
end

function _plugin_bernstein_fill!(out,grid,coefficients)
    fill!(out,0.0)
    @inbounds for i in eachindex(coefficients)
        out[grid.position[i]]=coefficients[i]*grid.factor[i]
    end
    return out
end

function _plugin_convolve!(out::Array{Float64,3},a::Array{Float64,3},b::Array{Float64,3})
    all(size(out).==size(a).+size(b).-1) || throw(DimensionMismatch("polynomial degrees"))
    fill!(out,0.0)
    @inbounds for j in CartesianIndices(b)
        factor=b[j];factor==0.0 && continue
        p,q,r=Tuple(j).-1
        for k in axes(a,3),l in axes(a,2)
            @simd for i in axes(a,1)
                out[i+p,l+q,k+r]+=a[i,l,k]*factor
            end
        end
    end
    return out
end

# What the IGE bound of one element type needs: the gradient and determinant
# samples, and work arrays for products of up to two, three and six lengths.
struct _PluginIGERule
    family::Symbol
    gradient::_NativeBezierJacobianRule
    determinant::_NativeBezierJacobianRule
    gradient_grid::_PluginBernsteinGrid
    determinant_grid::_PluginBernsteinGrid
    lengths::Matrix{Float64}
    edges::Vector{Array{Float64,3}}
    sum::Array{Float64,3}
    two::Array{Float64,3}
    three::NTuple{4,Array{Float64,3}}
    six::NTuple{2,Array{Float64,3}}
end

const _PLUGIN_IGE_RULES=Dict{Int,_PluginIGERule}()

function _plugin_gradient_rule(msh,space,caller)
    spec=msh_spec(msh);family=spec.family
    function sample(type,points)
        data=family===:pyr ? _native_bezier_pyramid_reference(type,caller) :
            _native_cell_polynomial(type,caller)
        gradients=ntuple(_->Matrix{Float64}(undef,length(points),Elements.msh_num_nodes(type)),3)
        for (row,point) in enumerate(points)
            _,shape=family===:pyr ? _native_bezier_pyramid_shape(data,point) :
                _native_cell_query_shape(type,point,data,caller)
            for node in eachindex(shape),axis in 1:3
                gradients[axis][row,node]=shape[node][axis]
            end
        end
        return gradients
    end
    origin=sample(msh_type(family,1),((0.0,0.0,0.0),))
    primary=[origin[axis][1,node] for axis in 1:3,node in axes(origin[1],2)]
    return _NativeBezierJacobianRule(space,sample(msh,space.points),primary,spec.dim)
end

function _plugin_ige_rule(msh,caller)
    return get!(_PLUGIN_IGE_RULES,Int(msh)) do
        spec=msh_spec(msh);family=spec.family
        gradspace,detspace=_native_cell_isotropy_spaces(spec)
        edges=family===:qua ? 2 : family in (:tri,:hex) ? 3 : family===:pri ? 4 : 6
        g=_plugin_bernstein_grid(gradspace);d=_plugin_bernstein_grid(detspace)
        grid(n)=Array{Float64,3}(undef,n)
        _PluginIGERule(family,_plugin_gradient_rule(msh,gradspace,caller),
            _plugin_gradient_rule(msh,detspace,caller),g,d,
            Matrix{Float64}(undef,length(gradspace.exponents),edges),
            [grid(g.size) for _ in 1:edges],grid(g.size),grid(2 .*g.size.-1),
            ntuple(_->grid(d.size),4),
            ntuple(_->grid(edges==6 ? 2 .*d.size.-1 : (0,0,0)),2))
    end
end

# Lengths of the edge directions of the reference element
# (`_computeCoeffLengthVectors`), one row per gradient coefficient.
function _plugin_ige_lengths!(lengths,family,m)
    @inbounds for i in axes(m,1)
        a=(m[i,1],m[i,2],m[i,3]);b=(m[i,4],m[i,5],m[i,6])
        c=size(m,2)==9 ? (m[i,7],m[i,8],m[i,9]) : (0.0,0.0,0.0)
        len(v)=sqrt(v[1]*v[1]+v[2]*v[2]+v[3]*v[3])
        if family===:pyr
            lengths[i,1]=len(2.0.*a);lengths[i,2]=len(2.0.*b)
            lengths[i,3]=len(c.+a.+b);lengths[i,4]=len(c.-a.+b)
            lengths[i,5]=len(c.-a.-b);lengths[i,6]=len(c.+a.-b)
            continue
        end
        lengths[i,1]=len(a);lengths[i,2]=len(b)
        family===:tri && (lengths[i,3]=len(b.-a))
        family in (:hex,:pri,:tet) && (lengths[i,3]=len(c))
        family in (:pri,:tet) && (lengths[i,4]=len(b.-a))
        family===:tet && (lengths[i,5]=len(c.-a);lengths[i,6]=len(c.-b))
    end
    return lengths
end

const _PLUGIN_IGE_TRIANGLE=2/sqrt(3.0)
const _PLUGIN_IGE_TETRAHEDRON=sqrt(2.0)
const _PLUGIN_IGE_PYRAMID=4*sqrt(2.0)

# The measure at one point (`_computeIGE`).
function _plugin_ige_value(family,det,v,i)
    v1=v[i,1];v2=v[i,2]
    family===:qua && return det/v1/v2
    v3=v[i,3]
    family===:hex && return det/v1/v2/v3
    family===:tri && return _PLUGIN_IGE_TRIANGLE*det*(1/v1/v2+1/v1/v3+1/v2/v3)/3
    v4=v[i,4]
    family===:pri && return _PLUGIN_IGE_TRIANGLE*det*
        (1/v1/v2/v3+1/v1/v4/v3+1/v2/v4/v3)/3
    v5=v[i,5];v6=v[i,6]
    family===:pyr && return _PLUGIN_IGE_PYRAMID*det*
        ((1/v3+1/v4+1/v5+1/v6)/v1/v2+(1/v5+1/v6)/v3/v4+(1/v3+1/v4)/v5/v6)/8
    return _PLUGIN_IGE_TETRAHEDRON*det*((1/v2+1/v3+1/v4+1/v5)/v1/v6+
        (1/v1+1/v3+1/v4+1/v6)/v2/v5+(1/v1+1/v2+1/v5+1/v6)/v3/v4)/12
end

# Lower bound from the Bernstein coefficients (`_coeffDataIGE::_computeLowerBound`).
function _plugin_ige_lower(rule,det)
    family=rule.family;edges=rule.edges
    for i in eachindex(edges)
        _plugin_bernstein_fill!(edges[i],rule.gradient_grid,@view(rule.lengths[:,i]))
    end
    numerator,first,second,third=rule.three
    _plugin_bernstein_fill!(numerator,rule.determinant_grid,det)
    pair(a,b)=_plugin_convolve!(rule.two,edges[a],edges[b])
    if family===:qua
        return _native_bezier_rational_lower(numerator,pair(1,2))
    elseif family===:tri
        return _PLUGIN_IGE_TRIANGLE/3*(_native_bezier_rational_lower(numerator,pair(1,2))+
            _native_bezier_rational_lower(numerator,pair(1,3))+
            _native_bezier_rational_lower(numerator,pair(2,3)))
    end
    triple(out,a,b,c)=_plugin_convolve!(out,pair(a,b),c)
    if family===:hex
        return _native_bezier_rational_lower(numerator,triple(first,1,2,edges[3]))
    elseif family===:pri
        return _PLUGIN_IGE_TRIANGLE/3*(
            _native_bezier_rational_lower(numerator,triple(first,1,2,edges[3]))+
            _native_bezier_rational_lower(numerator,triple(first,1,4,edges[3]))+
            _native_bezier_rational_lower(numerator,triple(first,2,4,edges[3])))
    end
    # Tetrahedra and pyramids: the total over the product of all six lengths.
    terms=family===:tet ? ((1,6,(2,3,4,5)),(2,5,(1,3,4,6)),(3,4,(1,2,5,6))) :
        ((1,2,(3,4,5,6)),(3,4,(5,6)),(5,6,(3,4)))
    fill!(first,0.0)
    for (a,b,others) in terms
        fill!(rule.sum,0.0)
        for other in others
            rule.sum.+=edges[other]
        end
        first.+=triple(second,a,b,rule.sum)
    end
    above=_plugin_convolve!(rule.six[1],first,numerator)
    below=_plugin_convolve!(rule.six[2],triple(second,1,2,edges[3]),triple(third,4,5,edges[6]))
    scale=family===:tet ? _PLUGIN_IGE_TETRAHEDRON/12 : _PLUGIN_IGE_PYRAMID/8
    return scale*_native_bezier_rational_lower(above,below)
end

function _plugin_ige_domain(rule,det,matrix)
    lengths=_plugin_ige_lengths!(rule.lengths,rule.family,matrix)
    minL=floatmax(Float64);maxL=-minL
    for (detrow,gradrow) in zip(rule.determinant.space.corners,rule.gradient.space.corners)
        value=_plugin_ige_value(rule.family,det[detrow],lengths,gradrow)
        minL=_native_bezier_min(minL,value);maxL=_native_bezier_max(maxL,value)
    end
    lower=minL<1.e-3 || any(<(0.0),det) ? 0.0 : _plugin_ige_lower(rule,det)
    return _NativeBezierICNDomain(det,matrix,minL,maxL,lower,0.0)
end

# The IGE measure of an element whose Jacobian does not change sign.
function _plugin_cell_ige(mesh,cells,cell,msh,caller)
    rule=_plugin_ige_rule(msh,caller)
    detspace=rule.determinant.space;gradspace=rule.gradient.space
    samples=_native_bezier_sample_jacobian(mesh,cells,cell,rule.determinant,false)
    samples[1]<0.0 && (samples.*=-1.0)
    coordinates=[_mixed_node(mesh,cells,cell,node)[axis] for node in axes(cells,1),axis in 1:3]
    gradients=reduce(hcat,[_native_bezier_product!(zeros(Float64,length(gradspace.points),3),
        rule.gradient.gradients[axis],coordinates) for axis in 1:rule.gradient.dimension])
    domains=[_plugin_ige_domain(rule,_native_bezier_coefficients(detspace,samples),
        _native_bezier_matrix_coefficients(gradspace,gradients))]
    minL=domains[1].minL;maxL=domains[1].maxL
    for _ in 2:1000
        _native_bezier_icn_ready(domains[1],minL,maxL) && break
        parent=domains[1];tail=pop!(domains)
        isempty(domains) || _native_bezier_heap_adjust!(domains,1,length(domains),tail,false)
        determinants=_native_bezier_split(detspace,parent.determinant)
        columns=[_native_bezier_split(gradspace,parent.matrix[:,k]) for k in axes(parent.matrix,2)]
        for child in eachindex(determinants)
            matrix=Matrix{Float64}(undef,size(parent.matrix)...)
            for k in axes(matrix,2)
                matrix[:,k].=columns[k][child]
            end
            domain=_plugin_ige_domain(rule,determinants[child],matrix)
            minL=_native_bezier_min(minL,domain.minL);maxL=_native_bezier_max(maxL,domain.maxL)
            push!(domains,domain);_native_bezier_heap_push!(domains,domain,false)
        end
    end
    minB=minimum(domain->domain.minB,domains);minL=minimum(domain->domain.minL,domains)
    factor=0.5*(minB+minL)
    return factor*minL+(1.0-factor)*minB
end
