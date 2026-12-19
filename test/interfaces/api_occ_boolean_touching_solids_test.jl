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

# A cylinder inscribed in a box touches four of its side faces along a line
# each and the sides of its top and bottom faces at a point each. The cut
# leaves four corner solids that meet only along the tangent lines; it
# failed ("Curve[25] must occur once on each of two distinct surfaces (found
# 4 occurrences on 4 surfaces)"), and so did the fragments. The fuse came
# back with the four corners of the top face as one face pinched at the
# tangent points. Counts (points, curves, surfaces, volumes), output tags
# and masses are Gmsh 4.15.2's for the same calls.
@testset "OCC Booleans of a cylinder inscribed in a box" begin
    q=1-pi/4
    for (op,counts,masses) in ((:cut,(16,32,20,4),fill(q,4)),
                               (:fuse,(18,32,16,1),[4+pi]),
                               (:intersect,(8,12,6,1),[pi]),
                               (:fragment,(18,36,26,7),[q,q,pi,q,q,pi/2,pi/2]))
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_box(0,0,0,2,2,1)
            occ.add_cylinder(1,1,-0.5,0,0,2,1)
            out,_=getproperty(occ,op)([(3,1)],[(3,2)])
            occ.synchronize()
            @test out==[(3,k) for k in eachindex(masses)]
            @test Tuple(length(A.model.get_entities(d)) for d in 0:3)==counts
            @test [occ.get_mass(3,t) for (_,t) in out]≈masses rtol=1e-12
            # each result solid is closed by its own faces
            for v in out
                faces=A.model.get_boundary([v],false,true,false)
                @test isempty(A.model.get_boundary(faces,true,true,false))
            end
        finally
            A.finalize()
        end
    end
end

# A ball inscribed in a box touches each face at one point, among them the
# ends and the middle of its seam: the containment vote over those three
# points took the cavity for a solid outside the box (the cut returned
# volumes 8 and −4.19). A ball inside a cylinder tangent at its equator cuts
# it into two halves meeting along that circle, which joined into one solid
# with a cavity touching its wall: the four faces on the circle pair by
# their order around it. Outputs, masses and (for the cylinder) entity
# counts are Gmsh 4.15.2's.
@testset "OCC Booleans of a ball touching its container" begin
    ball=4pi/3
    box(occ)=(occ.add_box(-1,-1,-1,2,2,2),occ.add_sphere(0,0,0,1))
    tube(occ)=(occ.add_cylinder(0,0,-2,0,0,4,1),occ.add_sphere(0,0,0,1))
    for (build,op,expected,masses,counts) in (
            (box,:cut,[(3,1)],[8-ball],nothing),
            (box,:fragment,[(3,3),(3,2)],[8-ball,ball],nothing),
            (tube,:cut,[(3,1),(3,2)],[ball,ball],(5,9,6,2)),
            (tube,:fragment,[(3,3),(3,4),(3,2)],[ball,ball,ball],(5,9,6,3)))
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            a,b=build(occ)
            out,_=getproperty(occ,op)([(3,a)],[(3,b)])
            occ.synchronize()
            @test out==expected
            @test [occ.get_mass(3,t) for (_,t) in out]≈masses rtol=1e-9
            counts===nothing ||
                @test Tuple(length(A.model.get_entities(d)) for d in 0:3)==counts
            # closed but for the ball's pole edges (length 4e-16 here as in
            # Gmsh), which its face uses once
            for v in out
                faces=A.model.get_boundary([v],false,true,false)
                open=A.model.get_boundary(faces,true,true,false)
                @test all(c->occ.get_mass(1,abs(c[2]))<1e-12,open)
            end
        finally
            A.finalize()
        end
    end
end

# Two kernels behind the inscribed cylinder. A line missing a unit circle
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
