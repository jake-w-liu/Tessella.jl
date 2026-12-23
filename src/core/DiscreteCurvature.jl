# SPDX-FileCopyrightText: 1997-2025 C. Geuzaine, J.-F. Remacle
# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT AND GPL-2.0-or-later
# Contains Gmsh 4.15.2 adaptations: numeric/curvature.cpp
# (CurvatureRusinkiewicz, computeLocalFrame, solveEig).
# Julia adaptation/changes: Tessella contributors, 2026.
# Licenses apply to their respective portions; see LICENSES/README.md and NOTICES.md#gmsh.

"""
    DiscreteCurvature

Principal curvatures at the nodes of a triangulated surface.
"""
module DiscreteCurvature

export triangle_mesh_curvatures

const _Vec3=NTuple{3,Float64}
@inline _cross(a,b)=(a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],a[1]*b[2]-a[2]*b[1])
@inline _dot(a,b)=a[1]*b[1]+a[2]*b[2]+a[3]*b[3]
# The zero vector has no direction and stays zero.
@inline function _unit(a::NTuple{N,Float64}) where N
    d=sqrt(sum(abs2,a))
    return d>0 ? a./d : a
end

# Two directions normal to the unit vector `n`.
function _tangent_frame(n::_Vec3)
    axis=abs(n[1])>abs(n[2]) && abs(n[1])>abs(n[3]) ? (0.0,0.0,1.0) : (1.0,0.0,0.0)
    v=_unit(_cross(n,axis))
    return _cross(v,n),v
end

# Eigenvalues of [A B;B D] with their unit eigenvectors, the larger first
# unless the matrix is diagonal.
function _symmetric_eigen(A::Float64,B::Float64,D::Float64)
    abs(B)<=sqrt(1e-21)*max(abs(A),abs(D)) && return A,(1.0,0.0),D,(0.0,1.0)
    half=(A-D)/2;S=hypot(half,B);mean=(A+D)/2
    v1,v2=half<0 ? ((B,S-half),(half-S,B)) : ((half+S,B),(B,-half-S))
    return mean+S,_unit(v1),mean-S,_unit(v2)
end

"""
    triangle_mesh_curvatures(coords, tris) -> Vector{NTuple{2,NTuple{3,Float64}}}

The two principal curvature vectors at every node of the triangles `tris` (3×T
node positions) over `coords` (3×N): along the principal direction, as long as
the size of the curvature. S. Rusinkiewicz, "Estimating curvatures and their
derivatives on triangle meshes" (3DPVT 2004), averaged over the triangles of
a node with equal weights, as in Gmsh. A node without a triangle that has an
area gets zero vectors.
"""
function triangle_mesh_curvatures(coords::AbstractMatrix{Float64},
                                  tris::AbstractMatrix{<:Integer})
    nodes=size(coords,2)
    point(i)=(coords[1,i],coords[2,i],coords[3,i])
    normals=fill((0.0,0.0,0.0),nodes)
    frames=Vector{NTuple{3,_Vec3}}(undef,size(tris,2))
    scales=Vector{Float64}(undef,size(tris,2))
    for t in axes(tris,2)
        a,b,c=point(tris[1,t]),point(tris[2,t]),point(tris[3,t])
        # A power of two brings the edges to about 1, so that products of
        # their lengths neither overflow nor vanish.
        longest=max(maximum(abs,b.-a),maximum(abs,c.-a))
        scale=longest>0 && isfinite(longest) ? exp2(min(-exponent(longest),1023)) : 0.0
        ab=(b.-a).*scale;ac=(c.-a).*scale
        n=_unit(_cross(ab,ac));u=_unit(ab)
        frames[t]=(n,u,_cross(n,u));scales[t]=scale
        for i in 1:3
            normals[tris[i,t]]=normals[tris[i,t]].+n
        end
    end
    normals=_unit.(normals)
    tangents=_tangent_frame.(normals)
    sums=fill((0.0,0.0,0.0),nodes);counts=zeros(Int,nodes)
    for t in axes(tris,2)
        n,u,v=frames[t]
        n==(0.0,0.0,0.0) && continue
        # Least squares for the second fundamental tensor: along each edge it
        # gives the change of the normal.
        uu=uv=vv=0.0;right=(0.0,0.0,0.0,0.0)
        for i in 1:3
            from,to=tris[mod1(i+2,3),t],tris[mod1(i+1,3),t]
            edge=(point(to).-point(from)).*scales[t]
            change=normals[to].-normals[from]
            eu,ev=_dot(edge,u),_dot(edge,v)
            cu,cv=_dot(change,u),_dot(change,v)
            uu+=eu*eu;uv+=eu*ev;vv+=ev*ev
            right=right.+(eu*cu,ev*cu,eu*cv,ev*cv)
        end
        determinant=uu*vv-uv*uv
        determinant>0 || continue
        factor=scales[t]/determinant
        c1=(vv*right[1]-uv*right[2])*factor
        c4=(uu*right[4]-uv*right[3])*factor
        c2=((uu*right[2]-uv*right[1])+(vv*right[3]-uv*right[4]))*factor/2
        for i in 1:3
            node=tris[i,t]
            p,q=tangents[node]
            a=_unit((_dot(p,u),_dot(p,v)));b=_unit((_dot(q,u),_dot(q,v)))
            sums[node]=sums[node].+(
                a[1]*a[1]*c1+2a[1]*a[2]*c2+a[2]*a[2]*c4,
                b[1]*a[1]*c1+(b[2]*a[1]+b[1]*a[2])*c2+b[2]*a[2]*c4,
                b[1]*b[1]*c1+2b[1]*b[2]*c2+b[2]*b[2]*c4)
            counts[node]+=1
        end
    end
    return map(sums,counts,tangents) do sum,count,(p,q)
        count==0 && return ((0.0,0.0,0.0),(0.0,0.0,0.0))
        first_value,first,second_value,second=_symmetric_eigen((sum./count)...)
        (abs(first_value).*(first[1].*p.+first[2].*q),
         abs(second_value).*(second[1].*p.+second[2].*q))
    end
end

end
