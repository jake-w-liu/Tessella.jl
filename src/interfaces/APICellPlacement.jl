# SPDX-FileCopyrightText: 1997-2025 C. Geuzaine, J.-F. Remacle
# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT AND GPL-2.0-or-later
# Contains Gmsh 4.15.2 source adaptations: numeric/InnerVertexPlacement.cpp; boundary-to-interior placement.
# Julia adaptation/changes: Tessella contributors, 2026; notices corrected 2026-11-14.
# Licenses apply to their respective portions; see LICENSES/README.md and NOTICES.md#gmsh.

function _native_inner_boundary_count(family,order,complete)
    family===:tri && return 3order
    family===:qua && return 4order
    family===:tet && return complete-max(0,(order-3)*(order-2)*(order-1)÷6)
    family===:hex && return complete-(order-1)^3
    family===:pri && return complete-(order-1)^2*(order-2)÷2
    family===:pyr && return complete-max(0,(order-2)*(order-1)*(2order-3)÷6)
    throw(ArgumentError("unsupported native interior placement family $family"))
end

function _native_inner_rows(family,order)
    coordinates=getfield(Elements,Symbol("_",family,"_monomials"))(order,false)
    boundary=_native_inner_boundary_count(family,order,length(coordinates))
    length(coordinates)<=boundary && return Vector{Pair{Int,Float64}}[]
    indices=Dict((family===:pyr ? (q[1],q[2],order-q[3]) : q)=>i
        for (i,q) in enumerate(@view coordinates[1:boundary]))
    build=getfield(@__MODULE__,Symbol("_native_inner_",family,"_row!"))
    rows=Vector{Pair{Int,Float64}}[]
    for coordinate in @view coordinates[boundary+1:end]
        row=Dict{Int,Float64}()
        build(row,indices,coordinate,order)
        push!(rows,sort!(collect(row);by=first))
    end
    return rows
end
