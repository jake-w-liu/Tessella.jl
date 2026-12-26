# Repair of imported shapes (`Geometry.OCCFixSmallEdges`, `OCCFixSmallFaces`,
# `OCCSewFaces`, `OCCMakeSolids`). Vertices and curves within the tolerance become one,
# and what loses its length or width goes. This changes only which curve or face lists
# which part. The result is written as STEP text and read again, which gives the new
# shapes their parameter curves and the numbers of an imported file.

struct _Repair
    tolerance::Float64
    small::Bool         # leave out curves and faces without size
    sew::Bool           # join vertices and curves of different faces
    solids::Bool        # make solids of closed shells
end

# Repair the shapes of a model in place, and return the wires as they run now.
function _repaired!(m::Model.GeoModel,repair::_Repair)
    kernel=m.occ_kernel;tol=max(repair.tolerance,1e-7)
    roots=Model._model_occ_export_roots(m,"OCC healing")
    reach(dim)=sort!([id for id in Model._model_occ_closure(kernel,roots) if kernel.shapes[id].dimension==dim])
    faces=reach(2);curves=reach(1);vertices=reach(0)
    record(id)=kernel.shapes[id].geometry.geometry
    solid_edge=filter(e->record(e).occ!==:degenerate,curves)
    ends(e)=(shape=kernel.shapes[e];(shape.children[1],shape.children[end]))
    place(v)=kernel.shapes[v].geometry.point
    # the wires as they run, before anything changes
    w=Model._BrepWriter(m,1)
    for face in faces
        Model._brep_orient_wires!(w,record(face),kernel.shapes[face].children)
    end
    at=Dict(e=>Model._brep_edge_d2(kernel,e) for e in solid_edge)
    walk(e,n)=(g=record(e);[at[e](g.t0+(g.t1-g.t0)*i/n)[1] for i in 0:n])
    len(points)=sum(i->hypot((points[i+1].-points[i])...),1:length(points)-1)
    # 1. vertices that become one
    parent=Dict(v=>v for v in vertices)
    find(v)=(while parent[v]!=v;v=parent[v]=parent[parent[v]];end;v)
    join!(a,b)=(a=find(a);b=find(b);a==b || (parent[max(a,b)]=min(a,b)))
    if repair.sew
        cell(p)=map(x->floor(Int,x/tol),p);grid=Dict{NTuple{3,Int},Vector{UInt64}}()
        for v in vertices
            for shift in Iterators.product(-1:1,-1:1,-1:1), other in get(grid,cell(place(v)).+shift,())
                hypot((place(v).-place(other))...)<=tol && join!(v,other)
            end
            push!(get!(()->UInt64[],grid,cell(place(v))),v)
        end
    end
    short=Set(e for e in solid_edge if (repair.small || repair.sew) && len(walk(e,16))<tol)
    foreach(e->join!(ends(e)...),short)
    # 2. curves that become one: those with the same ends and the same course
    function near(p,e)
        g=record(e);points=walk(e,32);k=argmin([hypot((q.-p)...) for q in points])
        low,high=g.t0+(g.t1-g.t0)*max(k-2,0)/32,g.t0+(g.t1-g.t0)*min(k,32)/32
        for _ in 1:60
            a,b=low+(high-low)/3,high-(high-low)/3
            hypot((at[e](a)[1].-p)...)<hypot((at[e](b)[1].-p)...) ? (high=b) : (low=a)
        end
        return hypot((at[e]((low+high)/2)[1].-p)...)
    end
    one=Dict{UInt64,Tuple{UInt64,Bool}}()        # curve => the one it becomes, and whether backwards
    owner=Dict{UInt64,Set{UInt64}}()
    for face in faces, wire in kernel.shapes[face].children, (e,_) in w.uses[wire]
        push!(get!(()->Set{UInt64}(),owner,e),face)
    end
    groups=Dict{NTuple{2,UInt64},Vector{UInt64}}()
    for e in solid_edge
        e in short && continue
        a,b=find.(ends(e));one[e]=(e,false)
        for other in get!(()->UInt64[],groups,minmax(a,b))
            repair.sew || repair.small && !isdisjoint(get(owner,e,Set()),get(owner,other,Set())) || continue
            points=walk(e,8)
            all(p->near(p,other)<=tol,points) && abs(len(walk(e,32))-len(walk(other,32)))<=4tol || continue
            first_,second_=walk(other,8)[2],walk(other,8)[8]
            backwards=a==b ? hypot((points[2].-first_)...)>hypot((points[2].-second_)...) : find(ends(other)[1])!=a
            one[e]=(other,backwards);break
        end
        first(one[e])==e && push!(groups[minmax(a,b)],e)
    end
    # 3. the new lists
    drop!(id)=(entry=pop!(kernel.shape_tags,id,nothing);entry===nothing || delete!(kernel.bindings,entry))
    gone=Set{UInt64}();outlines=Set{Vector{UInt64}}()
    for face in faces
        kept=UInt64[];tally=Dict{UInt64,Int}();before=Dict{UInt64,Int}()
        for wire in kernel.shapes[face].children
            uses=Tuple{UInt64,Bool}[]
            for (e,reversed) in w.uses[wire]
                record(e).occ===:degenerate && (push!(uses,(e,reversed));continue)
                before[e]=get(before,e,0)+(reversed ? -1 : 1)
                e in short && continue
                target,backwards=one[e];push!(uses,(target,xor(reversed,backwards)))
                tally[target]=get(tally,target,0)+(xor(reversed,backwards) ? -1 : 1)
            end
            w.uses[wire]=uses
            all(use->record(first(use)).occ===:degenerate,uses) || push!(kept,wire)
        end
        # a strip runs along one curve and back; the seam of a tube did so before
        flat=!isempty(before) && !all(iszero,values(before)) && all(iszero,values(tally))
        # the same plane face once more
        outline=record(face).occ===:plane ? sort!([first(use) for wire in kept for use in w.uses[wire]]) : UInt64[]
        again=repair.sew && !isempty(outline) && outline in outlines
        isempty(kept) || flat || again ? push!(gone,face) :
            (kernel.shapes[face]=Model._ModelOCCShape(2,kernel.shapes[face].geometry,kept);push!(outlines,outline))
    end
    for e in solid_edge
        (e in short || first(one[e])!=e) && (drop!(e);continue)
        a,b=find.(ends(e));(a,b)==ends(e) && continue
        g=record(e)
        # a line runs between its new ends
        g.occ===:line && (d=place(b).-place(a);l=hypot(d...);g=merge(g,(origin=place(a),dir=d./l,t0=0.0,t1=l)))
        kernel.shapes[e]=Model._ModelOCCShape(1,merge(kernel.shapes[e].geometry,(geometry=g,)),[a,b])
    end
    foreach(v->find(v)==v || drop!(v),vertices);foreach(drop!,gone)
    for id in reach(3), shell in kernel.shapes[id].children
        uses=[use for use in kernel.shapes[shell].geometry.uses if !(first(use) in gone)]
        kernel.shapes[shell]=Model._ModelOCCShape(-2,merge(kernel.shapes[shell].geometry,(uses=uses,)),first.(uses))
    end
    return w.uses
end

# The shapes of a model after repair as the text of a STEP file.
function repaired_shapes(m::Model.GeoModel,repair::_Repair)
    io=Base.IOBuffer()
    _write_shapes(io,m,Returns(""),Returns(true);oriented=_repaired!(m,repair))
    return String(take!(io))
end
