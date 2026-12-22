module MeshAdaptClosedChecks
using Test, Tessella, LinearAlgebra
const A=Tessella.API
const M=Tessella.Model

function nodes()
    tags,xyz,_=A.mesh.get_nodes()
    Dict(uid=>Tuple(xyz[3i-2:3i]) for (i,uid) in enumerate(tags))
end

function closed_primitive(kind,h;algorithm=1,volume=false,extend=0,edit_parameter=false,
                          drop_receipt=false)
    A.initialize()
    try
        for (name,value) in (("General.Terminal",0),("Mesh.Renumber",0),
                ("Mesh.Algorithm",algorithm),("Mesh.Smoothing",0),
                ("Mesh.MeshSizeMin",h),("Mesh.MeshSizeMax",h),
                ("Mesh.MeshSizeExtendFromBoundary",extend))
            A.option(name,value)
        end
        solid=if kind===:sphere
            A.model.occ.add_sphere(0.,0.,0.,.3)
        elseif kind===:cone
            A.model.occ.add_cone(0.,0.,0.,0.,0.,.4,.3,0.)
        elseif kind===:box
            A.model.add_box(0.,0.,0.,.4,.4,.4)
        else
            A.model.occ.add_torus(0.,0.,0.,.4,.15)
        end
        A.model.occ.synchronize()
        face=kind===:box ? last(first(A.model.get_entities(2))) :
            first(t for (t,k) in A.CURRENT[].surface_types if k===kind)
        @test A.option("Mesh.Algorithm")==algorithm
        selected=deepcopy(A.CURRENT[])
        selected.meshing.algorithm_2d=algorithm
        @test M._normal_surface_mesh_algorithm(selected,face,"test")==1
        A.mesh.generate(1)
        lower=nodes()
        curves=Dict(tag=>(records[1],records[3]) for (_,tag) in A.model.get_entities(1)
            for records in (A.mesh.get_elements(1,tag),))
        A.mesh.generate(2)
        points=nodes()
        @test all(points[uid]==p for (uid,p) in lower)
        labels,connected=A.mesh.get_elements_by_type(2)
        cells=collect(eachcol(reshape(connected,3,length(labels))))
        @test !isempty(cells)
        incidence=Dict{Tuple{UInt64,UInt64},Int}()
        for cell in cells,i in 1:3
            edge=minmax(cell[i],cell[mod1(i+1,3)])
            incidence[edge]=get(incidence,edge,0)+1
        end
        @test all(==(2),values(incidence))
        used=Set(uid for cell in cells for uid in cell)
        @test length(used)-length(incidence)+length(cells)==(kind===:torus ? 0 : 2)
        @test all(keys(incidence)) do (a,b)
            norm(collect(points[a]).-collect(points[b]))<=h+128eps(Float64)
        end
        @test all(cells) do cell
            p,q,r=(collect(points[uid]) for uid in cell)
            norm(cross(q-p,r-p))>0
        end
        @test all(used) do uid
            x,y,z=points[uid];rho=hypot(x,y)
            if kind===:sphere
                isapprox(hypot(x,y,z),.3;atol=1e-11)
            elseif kind===:cone
                -1e-12<=z<=.4+1e-12 &&
                    (isapprox(rho,.3*(1-z/.4);atol=1e-11) ||
                     (abs(z)<=1e-12 && rho<=.3+1e-12))
            elseif kind===:box
                all(v->-1e-12<=v<=.4+1e-12,(x,y,z)) &&
                    any(v->abs(v)<=1e-12 || abs(v-.4)<=1e-12,(x,y,z))
            else
                isapprox(hypot(rho-.4,z),.15;atol=1e-11)
            end
        end
        boundary=Set(Tuple(sort!(collect(cell))) for cell in cells)
        area(cells,points)=sum(cells) do cell
            p,q,r=(collect(points[uid]) for uid in cell)
            norm(cross(q-p,r-p))/2
        end
        old_area=area(cells,points)
        if volume
            if edit_parameter
                uid=first(A.mesh.get_nodes(2,face,false)[1])
                xyz,uv,_,_=A.mesh.get_node(uid)
                uv=copy(uv);uv[1]+=2pi
                A.mesh.set_node(uid,xyz,uv)
                # The edit keeps every node and cell identity: the face's
                # receipt follows the node's new parameters.
                inputs=A.CURRENT[].meshing.mesh_authority.surface_constructor_inputs
                receipt=get(inputs,(2,Int32(face)),nothing)
                @test receipt!==nothing && receipt.entity_data.node_parametric[
                    findfirst(==(UInt64(uid)),receipt.entity_data.external_node_tags)]==uv
                # An edit that changes an identity drops the receipt: the
                # Volume then adopts the edited actual source itself.
                drop_receipt && delete!(inputs,(2,Int32(face)))
            end
            A.option("Mesh.MeshOnlyEmpty",1)
            A.mesh.generate(3)
            after=nodes()
            @test all(after[uid]==p for (uid,p) in points)
            @test all(curves) do (curve,(kinds,connected))
                current=A.mesh.get_elements(1,curve)
                current[1]==kinds && current[3]==connected
            end
            @test Tessella.validate(A.mesh.get()).ok
            kinds,tags,connected=A.mesh.get_elements(3,solid)
            @test kinds==Int32[4] && !isempty(only(tags))
            face_counts=Dict{NTuple{3,UInt64},Int}()
            volumes=Float64[]
            for cell in eachcol(reshape(only(connected),4,:))
                push!(volumes,Tessella.MeshTypes.tet_signed_volume((after[uid] for uid in cell)...))
                for slots in ((1,2,3),(1,4,2),(1,3,4),(2,4,3))
                    key=Tuple(sort!(UInt64[cell[i] for i in slots]))
                    face_counts[key]=get(face_counts,key,0)+1
                end
            end
            @test all(>(0),volumes)
            @test sum(volumes)>0
            @test all(in((1,2)),values(face_counts))
            # Volume recovery can retriangulate a coplanar Surface region.
            # It must publish those actual cells with valid label bindings;
            # the retained node coordinates, Curve edges and surface area
            # remain fixed even when a flat cap's diagonals change.
            published_labels,published_nodes=A.mesh.get_elements_by_type(2)
            published=collect(eachcol(reshape(published_nodes,3,length(published_labels))))
            @test Set(key for (key,count) in face_counts if count==1)==
                Set(Tuple(sort!(collect(cell))) for cell in published)
            if kind===:sphere
                @test Set(Tuple(sort!(collect(cell))) for cell in published)==boundary
            end
            @test area(published,after)≈old_area atol=1e-11 rtol=1e-11
            @test all(A.model.get_entities(2)) do (_,surface)
                kinds,labels,connected=A.mesh.get_elements(2,surface)
                all(zip(kinds,labels,connected)) do (kind,uids,flat)
                    all(zip(uids,eachcol(reshape(flat,3,:)))) do (uid,cell)
                        A.mesh.get_element(uid)==(kind,collect(cell),2,surface)
                    end
                end
            end
            @test all(A.model.get_entities(2)) do (_,surface)
                M._model_mesh_product(A.CURRENT[].meshing.mesh_authority,2,surface;
                    producer_order=true,first_order=true,caller="actual recovered source")!==nothing
            end
        end
        return length(cells)
    finally
        A.finalize()
    end
end

function second_order_torus()
    A.initialize()
    try
        for (name,value) in (("General.Terminal",0),("Mesh.Renumber",0),
                ("Mesh.Algorithm",1),("Mesh.Smoothing",0),
                ("Mesh.MeshSizeMin",.5),("Mesh.MeshSizeMax",.5),
                ("Mesh.MeshSizeExtendFromBoundary",0))
            A.option(name,value)
        end
        solid=A.model.occ.add_torus(0.,0.,0.,.4,.15)
        A.model.occ.synchronize();A.mesh.generate(2)
        before=nodes()
        A.option("Mesh.MeshOnlyEmpty",1);A.option("Mesh.ElementOrder",2)
        A.option("Mesh.SecondOrderLinear",1)
        for iteration in 1:2
            iteration==1 || A.mesh.clear([(3,solid)])
            A.mesh.generate(3)
            @test Tessella.validate(A.mesh.get()).ok
            after=nodes()
            @test all(after[uid]==point for (uid,point) in before)
            @test A.mesh.get_elements(3,solid)[1]==Int32[11]
            # Recovery-born primary boundary vertices must belong to the
            # actual source vector after elevation, so clearing the Region
            # can consume the retained Face again through its linear view.
            model=A.CURRENT[]
            face=first(t for (t,kind) in model.surface_types if kind===:torus)
            source=M._model_mesh_product(model.meshing.mesh_authority,2,face;
                producer_order=true,first_order=true,caller="retained P2 torus")
            @test source!==nothing && any(block->!isempty(block.nodes),source.blocks)
        end
    finally
        A.finalize()
    end
end

@testset "Surface quotient vertex links" begin
    tetra=NTuple{3,Int32}[(1,2,3),(1,4,2),(1,3,4),(2,4,3)]
    coordinates=[(0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(0.,0.,1.),
        (-1.,0.,0.),(0.,-1.,0.),(0.,0.,-1.)]
    empty_rim=Set{NTuple{2,Int32}}()
    @test M._metric_surface_quotient_ok(tetra,coordinates,empty_rim)
    pinched=vcat(tetra,NTuple{3,Int32}[(1,5,6),(1,7,5),(1,6,7),(5,7,6)])
    @test !M._metric_surface_quotient_ok(pinched,coordinates,empty_rim)
    @test !M._metric_surface_quotient_ok(vcat(tetra,[tetra[1]]),coordinates,empty_rim)
end

@testset "MeshAdapt closed periodic and pole charts" begin
    counts=Dict{Symbol,Int}()
    for kind in (:sphere,:cone,:torus)
        @testset "$kind" begin
            coarse=closed_primitive(kind,.5;volume=true)
            fine=closed_primitive(kind,.2)
            @test fine>coarse
            counts[kind]=coarse
        end
    end
    @test closed_primitive(:sphere,.5;algorithm=2)==counts[:sphere]
    # Pole-row preimages have zero physical span, which supplies no initial
    # inherited size. Ordinary positive incident edges still extend sizes.
    closed_primitive(:cone,.5;extend=1)
end

@testset "MeshAdapt Box consumes its actual faces" begin
    closed_primitive(:box,.3;volume=true)
end

@testset "MeshAdapt retained second-order recovery" begin
    second_order_torus()
end

@testset "MeshAdapt adopts an edited actual source" begin
    closed_primitive(:torus,.5;volume=true,edit_parameter=true)
    closed_primitive(:torus,.5;volume=true,edit_parameter=true,drop_receipt=true)
end

# MeshAdapt certifies each collapse and flip on the welded sheet. The
# per-operation answer must be the whole-complex certificate of the result:
# compare them on random operations, valid and not, over a cylinder whose two
# seam columns share world positions, with operations that never ask
# (`split!`) in between and a complex broken behind the state's back at last.
@testset "incremental quotient certificate equals the whole-complex one" begin
    nu,nv=8,6
    row(i,j)=Int32((nu+1)*j+i+1)
    world(i,j)=(cospi(2mod(i,nu)/nu),sinpi(2mod(i,nu)/nu),Float64(j))
    coordinates=NTuple{3,Float64}[world(i,j) for j in 0:nv for i in 0:nu]
    cells=NTuple{3,Int32}[]
    for j in 0:nv-1,i in 0:nu-1
        push!(cells,(row(i,j),row(i+1,j),row(i+1,j+1)),(row(i,j),row(i+1,j+1),row(i,j+1)))
    end
    boundary=Set{NTuple{2,Int32}}()
    for i in 0:nu-1,j in (0,nv);push!(boundary,minmax(row(i,j),row(i+1,j)));end
    for j in 0:nv-1,i in (0,nu);push!(boundary,minmax(row(i,j),row(i,j+1)));end
    aliases=Set(world(0,j) for j in 0:nv)
    fixed=Set(r for edge in boundary for r in edge)
    alive=trues(length(cells))
    state=M._MetricQuotientState(coordinates,boundary)
    seed=UInt64(20261222)
    draw(n)=(seed=seed*0x5851f42d4c957f2d+0x14057b7ef767814f;Int((seed>>33)%n)+1)
    live()=findall(alive)
    function whole(removed,added,future)
        born=Int32(length(coordinates)+1)
        result=[cells[c] for c in live() if !(c in removed)]
        append!(result,[map(r->r<0 ? born : r,cell) for cell in added])
        M._metric_surface_quotient_ok(result,
            future===nothing ? coordinates : [coordinates;[future]],boundary)
    end
    function apply!(removed,added,future)
        born=Int32(length(coordinates)+1)
        future===nothing || push!(coordinates,future)
        for c in removed;alive[c]=false;end
        for cell in added;push!(cells,map(r->r<0 ? born : r,cell));push!(alive,true);end
    end
    others(c,a,b)=only(r for r in cells[c] if r!=a && r!=b)
    sharing(a,b)=[c for c in live() if a in cells[c] && b in cells[c]]
    middle(a,b)=(coordinates[a].+coordinates[b])./2 .+ (0.0,0.0,1e-3*length(coordinates))
    asked=refused=0
    function ask!(removed,added,future)
        any(r->r>0 && coordinates[r] in aliases,Iterators.flatten(added)) ||
            any(c->any(r->coordinates[r] in aliases,cells[c]),removed) || return
        expected=whole(removed,added,future)
        answer=M._metric_quotient_answer!(state,cells,alive,coordinates,aliases,
            boundary,removed,added,future)
        answer==expected || error("incremental $answer, whole complex $expected")
        asked+=1;refused+=!expected
        expected && draw(3)>1 && apply!(removed,added,future)
    end
    function split!(a,b)
        hits=sharing(a,b);length(hits)==2 || return
        added=NTuple{3,Int32}[]
        for c in hits
            cell=cells[c]
            push!(added,map(r->r==a ? Int32(-1) : r,cell),map(r->r==b ? Int32(-1) : r,cell))
        end
        apply!(hits,added,middle(a,b))
    end
    for _ in 1:1500
        chosen=live()[draw(count(alive))];cell=cells[chosen]
        k=draw(3);a,b,c=cell[k],cell[mod1(k+1,3)],cell[mod1(k+2,3)]
        choice=draw(8)
        if choice<=3
            hits=sharing(a,b);length(hits)==2 || continue
            r,s=others(hits[1],a,b),others(hits[2],a,b)
            ask!(hits,((r,s,b),(s,r,a)),nothing)
        elseif choice<=5
            star=[c for c in live() if a in cells[c]]
            ask!(star,[map(r->r==a ? b : r,cells[c]) for c in star if !(b in cells[c])],nothing)
        elseif choice==6
            ask!([chosen],((a,b,Int32(-1)),(b,c,Int32(-1)),(c,a,Int32(-1))),
                draw(4)==1 ? world(0,draw(nv+1)-1) : middle(a,b))
        elseif choice==7
            ask!([chosen],((a,b,row(0,draw(nv+1)-1)),),nothing)
        else
            minmax(a,b) in boundary || length(coordinates)>400 || split!(a,b)
        end
    end
    @test asked>400 && 50<refused<asked-50
    @test state.mode==1
    # A cell removed next to the seam without an announcement.
    seam=first(c for c in live() if any(r->coordinates[r] in aliases,cells[c]))
    apply!([seam],[map(r->r,cells[seam]),map(r->r,cells[seam])],nothing)
    for _ in 1:40
        chosen=live()[draw(count(alive))];cell=cells[chosen]
        ask!([chosen],((cell[1],cell[2],Int32(-1)),(cell[2],cell[3],Int32(-1)),
            (cell[3],cell[1],Int32(-1))),middle(cell[1],cell[2]))
    end
    @test state.mode==2
end

# The whole-complex certificate per collapse and flip allocated 3.3 GiB on
# this torus face (4.3 s; 54 MiB and 0.14 s with the per-operation answer).
@testset "MeshAdapt certifies a coarse torus without quadratic allocation" begin
    function coarse_torus()
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.model.occ.add_torus(0,0,0,3,0.2);A.model.occ.synchronize()
            A.option("Mesh.MeshSizeMax",1.0)
            return @allocated A.mesh.generate(2)
        finally
            A.finalize()
        end
    end
    coarse_torus()
    @test coarse_torus()<2^29
end

# Two square holes with one common corner: the boundary passes that Point
# twice, so its triangles are not a disk with holes and the topology check
# refused the finished mesh.
@testset "MeshAdapt on a Plane whose holes touch at a point, recombine $recombine" for recombine in (false,true)
    A.initialize()
    try
        A.option("General.Terminal",0)
        for (tag,p) in enumerate(((0,0),(6,0),(6,4),(0,4),(3,2),(2,3),(1,2),(2,1),(4,1),(5,2),(4,3)))
            A.model.geo.add_point(p...,0,1;tag)
        end
        for (tag,(a,b)) in enumerate(((1,2),(2,3),(3,4),(4,1),(5,6),(6,7),(7,8),(8,5),
                                      (5,9),(9,10),(10,11),(11,5)))
            A.model.geo.add_line(a,b;tag)
        end
        loops=[A.model.geo.add_curve_loop(collect(k:k+3)) for k in (1,5,9)]
        surface=A.model.geo.add_plane_surface(loops);A.model.geo.synchronize()
        A.option("Mesh.Algorithm",1)
        recombine && A.mesh.set_recombine(2,surface)
        A.mesh.generate(2)
        areas=A.mesh.get_element_qualities(reduce(vcat,A.mesh.get_elements(2)[2]),"volume")
        # Gmsh 4.15.2; a recombined Plane takes Tessella's own MeshAdapt.
        recombine || @test (length(areas),length(A.mesh.get_nodes()[1]))==(72,53)
        @test all(>(0),areas)
        @test sum(areas)≈20
    finally
        A.finalize()
    end
end
end
