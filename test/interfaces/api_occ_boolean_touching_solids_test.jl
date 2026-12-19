module OCCBooleanTouchingSolidsChecks
using Test,Tessella
const A=Tessella.API

# Solids that touch only at a vertex or along an edge share that vertex or
# edge after a fragment, as OpenCASCADE's General Fuse makes them: Gmsh
# 4.15.2 gives 15 points for two unit boxes meeting at a corner (not 16) and
# 14 points, 23 curves for two meeting along an edge. Their volume meshes
# then meet at one node, and each volume's tetrahedra stay a manifold.
@testset "OCC fragment of boxes touching at a corner or an edge" begin
    for (p2,counts) in (((1,1,1),(15,24,12,2)),((1,1,0),(14,23,12,2)),
                        ((1,0.5,0),(16,26,13,2)))
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_box(0,0,0,1,1,1)
            occ.add_box(p2...,1,1,1)
            out,images=occ.fragment([(3,1)],[(3,2)])
            occ.synchronize()
            @test out==[(3,1),(3,2)]
            @test images==[[(3,1)],[(3,2)]]
            @test Tuple(length(A.model.get_entities(d)) for d in 0:3)==counts
            @test occ.get_mass(3,1)≈1 && occ.get_mass(3,2)≈1
            corner=[t for (_,t) in A.model.get_entities(0)
                    if A.model.get_value(0,t,Float64[])==[1.0,1.0,1.0]]
            @test length(corner)==1
            if p2==(1,1,1)
                A.option("Mesh.MeshSizeMax",0.5)
                A.mesh.generate(3)
                tags,xyz=A.mesh.get_nodes()
                at_corner=count(i->xyz[3i-2:3i]==[1.0,1.0,1.0],eachindex(tags))
                @test at_corner==1
                # Gmsh 4.15.2: 159 nodes on the surfaces at this size
                for d in 2:3
                    @test !isempty(A.mesh.get_elements(d)[2])
                end
            end
        finally
            A.finalize()
        end
    end
end

# Two kernels behind a cylinder inscribed in a box (its Booleans run
# compiled, in api_occ_boolean_crossed_cylinders_test.jl). A line missing a unit circle
# by 4e-16 is a tangent contact as much as one cutting it 4e-16 deep:
# rounding decides the sign of the discriminant.
@testset "tangent line and circle within rounding" begin
    M=Tessella.Model
    circle=((0.0,0.0),(1.0,0.0),1.0)
    ptol=M._brep_position_tol(nothing,circle)
    for δ in (4e-16,0.0,-4e-16)
        line=((-2.0,1.0+δ),(1.0,0.0))
        @test length(M._brep_ix_circ_lin(circle,line,0.0,4.0,1e-9;ptol))==2
        hits=M._brep_ix_lin_circ(line,circle,-3.0,3.0,1e-9;ptol)
        @test length(hits)==2 && hits[1]≈2.0 && hits[2]≈2.0
    end
    @test isempty(M._brep_ix_circ_lin(circle,((-2.0,1.0+1e-9),(1.0,0.0)),
                                      0.0,4.0,1e-9;ptol))
end

# A face traced around a circle touching each of its sides: at a tangent
# point the corner region continues along the circle, which leaves the point
# along the way back. The traversal took that for running straight back and
# walked the square and the circle as two loops.
@testset "face wiring around a circle tangent to its sides" begin
    M=Tessella.Model
    line(o,d,t0,t1,k)=(pc=(lin2d=(o,d),),t0=t0,t1=t1,key=(:e,k,t0,t1))
    raw=Any[line((0.0,0.0),(1.0,0.0),0.0,1.0,1),line((0.0,0.0),(1.0,0.0),1.0,2.0,1),
            line((2.0,0.0),(0.0,1.0),0.0,1.0,2),line((2.0,0.0),(0.0,1.0),1.0,2.0,2),
            line((2.0,2.0),(-1.0,0.0),0.0,1.0,3),line((2.0,2.0),(-1.0,0.0),1.0,2.0,3),
            line((0.0,2.0),(0.0,-1.0),0.0,1.0,4),line((0.0,2.0),(0.0,-1.0),1.0,2.0,4)]
    circle=(circ2d=((1.0,1.0),(1.0,0.0),1.0),)
    for (k,(a,b)) in enumerate(((-pi/2,0.0),(0.0,pi/2),(pi/2,Float64(pi)),
                                (Float64(pi),3pi/2)))
        push!(raw,(pc=circle,t0=a,t1=b,key=(:s,k)))
    end
    ends=NTuple{2,Float64}[]
    for ar in raw
        push!(ends,M._brep_pc_eval(ar.pc,ar.t0),M._brep_pc_eval(ar.pc,ar.t1))
    end
    nodes,idx=M._brep_uv_nodes(ends,1e-9)
    arcs=[merge(ar,(a=idx[2i-1],b=idx[2i])) for (i,ar) in enumerate(raw)]
    cycles=M._brep_uv_arrange(arcs,length(nodes),1e-9,"test")
    areas=sort([M._brep_cycle_area(arcs,cy) for cy in cycles])
    @test length(areas)==6
    @test areas≈[-4.0,1-pi/4,1-pi/4,1-pi/4,1-pi/4,pi]
end
end
