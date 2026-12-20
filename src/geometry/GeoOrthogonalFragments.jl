# Orthogonal arrangements for destructive mixed-dimensional GEO fragments.
# Work in a lattice of *input coordinates*, never a meshing-size grid.
# Flood connected cells of equal volume membership, stopping at tool sheets.
# Only their interfaces become CAD faces. Thus adding a feed point does not
# force a row of small elements across the surrounding air domain.
const _OrthoIndex = NTuple{3,Int}
const _OrthoFace = Tuple{Int,_OrthoIndex}

_ortho_move(q,d,step) = Base.setindex(q,q[d]+step,d)
_ortho_axes(d) = (mod1(d+1,3),mod1(d+2,3))

function _ortho_panels(m,xyz)
    panels=Dict{Int,Tuple{Int,Int,Vector{Vector{NTuple{2,Int}}}}}()
    for (t,loops) in m.surfaces
        isempty(loops) && return nothing
        Model._surface_type(m,t)===:plane || return nothing
        rings=[[xyz[p] for p in Model._loop_points(m,l)] for l in loops]
        all(r->length(r)>=4,rings) || return nothing
        origin=first(first(rings))
        axes=[d for d in 1:3 if all(q->q[d]==origin[d],Iterators.flatten(rings))]
        length(axes)==1 || return nothing
        d=only(axes)
        u,v=_ortho_axes(d)
        panels[t]=(d,origin[d],[[(q[u],q[v]) for q in ring] for ring in rings])
    end
    return panels
end

# A cell centre is never on a panel edge. One positive-axis ray therefore
# gives a parity certificate even for cavities and nonconvex outer shells.
function _ortho_covers(panel,q)
    d,_,rings=panel
    u,v=_ortho_axes(d)
    inside=false
    for ring in rings
        prev=last(ring)
        for pt in ring
            if (prev[2]>q[v])!=(pt[2]>q[v]) && pt[1]>q[u]
                inside=!inside
            end
            prev=pt
        end
    end
    return inside
end

function _ortho_regions(dims,m,panels,solids,sheets)
    signatures=Dict{Tuple{Int,Int},Int}()
    # The solids enclosing the cells of each membership signature.
    members=Dict{Int,Vector{Int}}()
    mask=zeros(Int,dims)
    for tag in solids
        faces=Int[abs(t) for l in m.volumes[tag] for t in m.surface_loops[l]
                  if first(panels[abs(t)])==1]
        isempty(faces) && return nothing
        for I in CartesianIndices(mask)
            q=Tuple(I)
            inside=false
            for t in faces
                panel=panels[t]
                panel[2]>q[1] && _ortho_covers(panel,q) && (inside=!inside)
            end
            if inside
                previous=mask[I]
                mask[I]=get!(signatures,(previous,tag)) do
                    id=length(signatures)+1
                    members[id]=vcat(get(members,previous,Int[]),tag)
                    id
                end
            end
        end
    end
    walls=Dict{_OrthoFace,Vector{Int}}()
    for tag in sheets
        panel=panels[tag]
        d,k,_=panel
        for I in CartesianIndices(Base.setindex(dims,1,d))
            q=Base.setindex(Tuple(I),k,d)
            _ortho_covers(panel,q) || continue
            push!(get!(Vector{Int},walls,(d,q)),tag)
        end
    end
    labels=zeros(Int,dims)
    n=0
    stack=_OrthoIndex[]
    for I in CartesianIndices(mask)
        (mask[I]==0 || labels[I]!=0) && continue
        n+=1
        labels[I]=n
        push!(stack,Tuple(I))
        while !isempty(stack)
            q=pop!(stack)
            for d in 1:3, step in (-1,1)
                p=_ortho_move(q,d,step)
                checkbounds(Bool,mask,p...) || continue
                labels[p...]==0 && mask[p...]==mask[I] || continue
                haskey(walls,(d,step==1 ? p : q)) && continue
                labels[p...]=n
                push!(stack,p)
            end
        end
    end
    # A flooded region never crosses a membership change.
    region_members=[Int[] for _ in 1:n]
    for I in CartesianIndices(labels)
        r=labels[I]
        r>0 && isempty(region_members[r]) && (region_members[r]=members[mask[I]])
    end
    return labels,n,walls,region_members
end

# Rectangle coalescing is local to one plane, pair of regions and sheet
# membership. Do not merge across explicit lower-dimensional constraints.
function _ortho_rectangles(labels,walls,lines)
    faces=Tuple{Int,_OrthoIndex,_OrthoIndex,Int,Int}[]
    cuts=Set{Tuple{Int,Int,Int,Int}}()
    for (a,b) in lines, d in 1:3
        a[d]==b[d] || continue
        for k in _ortho_axes(d)
            a[k]==b[k] && push!(cuts,(d,a[d],k,a[k]))
        end
    end
    dims=size(labels)
    for d in 1:3
        u,v=_ortho_axes(d)
        plane=zeros(Int,dims[u],dims[v])
        for k in 1:dims[d]+1
            fill!(plane,0)
            keys=Dict{Tuple{Int,Int,Vector{Int}},Int}()
            owners=Tuple{Int,Int}[]
            origin=Base.setindex((1,1,1),k,d)
            for j in axes(plane,2), i in axes(plane,1)
                q=Base.setindex(Base.setindex(origin,i,u),j,v)
                lo=k==1 ? 0 : labels[_ortho_move(q,d,-1)...]
                hi=k>dims[d] ? 0 : labels[q...]
                sheet=get(walls,(d,q),nothing)
                lo==hi && sheet===nothing && continue
                key=(lo,hi,sheet===nothing ? Int[] : sheet)
                plane[i,j]=get!(keys,key) do
                    push!(owners,(lo,hi))
                    length(owners)
                end
            end
            for j in axes(plane,2), i in axes(plane,1)
                id=plane[i,j]
                id==0 && continue
                a=i
                while a<dims[u] && plane[a+1,j]==id && !((d,k,u,a+1) in cuts)
                    a+=1
                end
                b=j
                while b<dims[v] && !((d,k,v,b+1) in cuts) &&
                        all(x->plane[x,b+1]==id,i:a)
                    b+=1
                end
                plane[i:a,j:b].=0
                low=Base.setindex(Base.setindex(origin,i,u),j,v)
                high=Base.setindex(Base.setindex(origin,a+1,u),b+1,v)
                push!(faces,(d,low,high,owners[id]...))
            end
        end
    end
    return faces
end

function _ortho_shells!(out,sides;tag::Int=0)
    # Each shell is stored oriented out of its own solid. The signs here
    # already point out of the region, so cavity shells need reversing.
    incidence=Dict{Int,Vector{Int}}()
    for t in sides, l in out.surfaces[abs(t)], c in out.loops[l]
        push!(get!(Vector{Int},incidence,abs(c)),t)
    end
    remaining=Set(sides)
    shells=Int[]
    while !isempty(remaining)
        stack=[minimum(remaining)]
        faces=Int[]
        while !isempty(stack)
            t=pop!(stack)
            t in remaining || continue
            delete!(remaining,t)
            push!(faces,t)
            for l in out.surfaces[abs(t)], c in out.loops[l]
                append!(stack,incidence[abs(c)])
            end
        end
        # The leftmost face of an exterior shell points towards -x.
        left=Inf
        exterior=false
        for t in faces
            points=Model._loop_points(out,only(out.surfaces[abs(t)]))
            x=out.points[first(points)][1]
            if x<left && all(p->out.points[p][1]==x,points)
                left=x
                exterior=t<0
            end
        end
        if exterior
            pushfirst!(shells,add_surface_loop!(out,faces))
        else
            push!(shells,add_surface_loop!(out,-faces))
        end
    end
    return add_volume!(out,shells;tag=tag)
end

function _ortho_model(m,coords,xyz,labels,n,walls,lines,points,panels,
                      region_members,solids,sheets,curves)
    out=GeoModel()
    out.name=m.name
    out.old_newreg=m.old_newreg
    out.meshing=m.meshing
    # Group names, the global physical tag counter and model attributes are
    # model state, not geometry this edit replaces. Groups declared before
    # the fragment synchronize onto the kept tags afterwards.
    out.physical_names=copy(m.physical_names)
    out.physical_tag_max=m.physical_tag_max
    out.attributes=Dict(key=>copy(value) for (key,value) in m.attributes)
    rects=_ortho_rectangles(labels,walls,lines)
    node=Dict{_OrthoIndex,Int}()
    edges=Dict{Tuple{Int,Int},Int}()
    # `OCC_Internals::booleanOperator` with Geometry.OCCBooleanPreserveNumbering
    # keeps the tag of an input that is unchanged or replaced by one piece;
    # a split input releases its tag and new pieces take the largest kept
    # tag plus one. Every kept entity of a dimension is created before any
    # numbered automatically: tool operands first, then the other inputs.
    for p in Iterators.flatten((sort(points),sort!(collect(keys(m.points)))))
        q=xyz[p]
        haskey(node,q) && continue
        node[q]=add_point!(out,ntuple(d->coords[d][q[d]],3)...;tag=p)
        delete!(out.point_size,p)
    end
    function vertex(q)
        get!(node,q) do
            id=add_point!(out,ntuple(d->coords[d][q[d]],3)...)
            delete!(out.point_size,id)
            id
        end
    end
    function segment(a,b)
        i=vertex(a)
        j=vertex(b)
        id=get!(edges,minmax(i,j)) do
            add_line!(out,minmax(i,j)...)
        end
        # A kept input curve retains its own orientation.
        return first(out.curves[id])==i ? id : -id
    end
    # Split each long edge at every incident corner before creating loops.
    corners=NTuple{4,_OrthoIndex}[]
    for (d,a,c,_,_) in rects
        u,v=_ortho_axes(d)
        ring=(a,Base.setindex(a,c[u],u),c,Base.setindex(a,c[v],v))
        push!(corners,ring)
        foreach(vertex,ring)
    end
    for (a,b) in lines
        vertex(a);vertex(b)
    end
    candidates=Set(keys(node))
    # Perpendicular tool lines may also cross inside the same volume.
    for (i,(a,b)) in enumerate(lines), j in 1:i-1
        lo,hi=lines[j]
        q=ntuple(d->max(min(a[d],b[d]),min(lo[d],hi[d])),3)
        all(d->q[d]<=min(max(a[d],b[d]),max(lo[d],hi[d])),1:3) && push!(candidates,q)
    end
    # A line crossing an interface has to share the exact interface vertex.
    for (a,b) in lines
        k=only(d for d in 1:3 if a[d]!=b[d])
        for (d,lo,hi,_,_) in rects
            d==k && min(a[k],b[k])<=lo[k]<=max(a[k],b[k]) || continue
            q=Base.setindex(a,lo[k],k)
            all(j->lo[j]<=q[j]<=hi[j],1:3) && push!(candidates,q)
        end
    end
    # Every output curve is one lattice run between consecutive candidates.
    function runs(a,b)
        pieces=Tuple{_OrthoIndex,_OrthoIndex}[]
        k=only(d for d in 1:3 if a[d]!=b[d])
        step=sign(b[k]-a[k])
        from=a
        for t in a[k]+step:step:b[k]
            q=Base.setindex(a,t,k)
            q in candidates || continue
            push!(pieces,(from,q))
            from=q
        end
        return pieces
    end
    rect_runs=[collect(Iterators.flatten(runs(ring[j],ring[mod1(j+1,4)]) for j in 1:4))
               for ring in corners]
    line_runs=[runs(a,b) for (a,b) in lines]
    # An input curve that is exactly one run is unchanged and keeps its tag.
    used=Set(minmax(from,q) for pieces in Iterators.flatten((rect_runs,line_runs))
             for (from,q) in pieces)
    for c in Iterators.flatten((curves,sort!(collect(keys(m.curves)))))
        a,b=m.curves[c]
        minmax(xyz[a],xyz[b]) in used || continue
        i,j=node[xyz[a]],node[xyz[b]]
        haskey(edges,minmax(i,j)) && continue
        edges[minmax(i,j)]=add_line!(out,i,j;tag=c)
    end
    loops=[Int[segment(from,q) for (from,q) in pieces] for pieces in rect_runs]
    rect_edges=Set{Int}(abs(e) for loop in loops for e in loop)
    # An input face keeps its tag when exactly one rectangle tiles it.
    dims=size(labels)
    tiles=Dict{Int,Int}()
    function tile_count(t)
        get!(tiles,t) do
            panel=panels[t]
            u,v=_ortho_axes(panel[1])
            count(Iterators.product(1:dims[u],1:dims[v])) do (i,j)
                _ortho_covers(panel,Base.setindex(Base.setindex((1,1,1),i,u),j,v))
            end
        end
    end
    face_tags=zeros(Int,length(rects))
    claimed=Set{Int}()
    face_order=collect(Iterators.flatten((sheets,sort!(collect(keys(m.surfaces))))))
    for (index,(d,low,high,_,_)) in enumerate(rects)
        u,v=_ortho_axes(d)
        area=(high[u]-low[u])*(high[v]-low[v])
        for t in face_order
            t in claimed && continue
            panel=panels[t]
            panel[1]==d && panel[2]==low[d] || continue
            tile_count(t)==area || continue
            covered=all(Iterators.product(low[u]:high[u]-1,low[v]:high[v]-1)) do (i,j)
                _ortho_covers(panel,Base.setindex(Base.setindex(low,i,u),j,v))
            end
            covered || continue
            face_tags[index]=t
            push!(claimed,t)
            break
        end
    end
    faces=zeros(Int,length(rects))
    for keep in (true,false),index in eachindex(rects)
        (face_tags[index]!=0)==keep || continue
        faces[index]=add_plane_surface!(out,[add_curve_loop!(out,loops[index])];
            tag=face_tags[index])
    end
    sides=[Int[] for _ in 1:n]
    embedded=Tuple{Int,Int}[]
    for (index,(_,_,_,lo,hi)) in enumerate(rects)
        tag=faces[index]
        if lo==hi
            lo>0 && push!(embedded,(lo,tag))
        else
            lo>0 && push!(sides[lo],tag)
            hi>0 && push!(sides[hi],-tag)
        end
    end
    # A solid inside exactly one region keeps its tag, in operand order.
    # Regions shared by several solids and pieces of split solids are new.
    volume_tags=zeros(Int,n)
    for s in solids
        regions=[r for r in 1:n if s in region_members[r]]
        length(regions)==1 && volume_tags[only(regions)]==0 &&
            (volume_tags[only(regions)]=s)
    end
    volumes=zeros(Int,n)
    for keep in (true,false),r in 1:n
        (volume_tags[r]!=0)==keep || continue
        volumes[r]=_ortho_shells!(out,sides[r];tag=volume_tags[r])
    end
    for (i,t) in embedded
        embed!(out,2,[t],3,volumes[i])
    end
    # Points of a sheet interior are embedded there. They must have one
    # vertex identity both on the surface and in any crossing tool lines.
    function container(q)
        for (i,(_,lo,hi,_,_)) in enumerate(rects)
            all(d->lo[d]<=q[d]<=hi[d],1:3) && return (2,faces[i])
        end
        cell=ntuple(d->min(size(labels,d),floor(Int,q[d])),3)
        checkbounds(Bool,labels,cell...) || return (0,0)
        region=labels[cell...]
        return region==0 ? (0,0) : (3,volumes[region])
    end
    boundary=Set(Iterators.flatten(out.curves[e] for e in rect_edges))
    for q in sort!(collect(candidates))
        id=vertex(q)
        id in boundary && continue
        d,t=container(q)
        if d==2
            embed!(out,0,[id],d,t)
        elseif d==3 && !any(line->all(j->min(line[1][j],line[2][j])<=q[j]<=
                                                 max(line[1][j],line[2][j]),1:3),lines)
            embed!(out,0,[id],d,t)
        end
    end
    # Tool line pieces off every rectangle are embedded in their container.
    placed=Set{Int}()
    for pieces in line_runs,(from,q) in pieces
        tag=abs(segment(from,q))
        (tag in rect_edges || tag in placed) && continue
        push!(placed,tag)
        d,owner=container(ntuple(j->(q[j]+from[j])/2,3))
        d>0 && embed!(out,1,[tag],d,owner)
    end
    # Preserve positive size constraints on surviving and welded points.
    for (p,h) in m.point_size
        h>0 && haskey(xyz,p) || continue
        id=get(node,xyz[p],0)
        id==0 || (out.point_size[id]=min(get(out.point_size,id,Inf),h))
    end
    return out
end

function _geo_orthogonal_fragments(m,objects,tools;capture=false)
    # All solids and their topology must be accounted for. Leave partially
    # selected models, classified meshes and other geometry to the BREP path.
    # A declined arrangement returns the reason, for a precise diagnostic.
    allunique(objects) && allunique(tools) || return "an operand lists an entity twice"
    m.meshing.mesh_authority===nothing || return "the model is already meshed"
    isempty(m.physical) && isempty(m.embeds) && isempty(m.discrete) &&
        isempty(m.periodic) && isempty(m.entity_names) && isempty(m.entity_colors) &&
        isempty(m.entity_visibility) || return "physical groups, embedded entities, " *
        "periodicity, discrete entities and entity attributes must be applied afterwards"
    for key in (:transfinite_curves,:transfinite_surfaces,:transfinite_volumes,
                :recombine,:extrude,:smoothing,:reverse,:algorithm,:size_at_params,
                :size_from_boundary,:compounds,:outward_orientation,:orientation_stl,
                :orientation_geo_reverse,:degenerated,:quad_tri,:point_bl)
        isempty(getproperty(m.meshing,key)) ||
            return "mesh constraints must be applied afterwards"
    end
    # Curves can be objects as well as tools. Point, curve and surface
    # hosts use the CAD kernel directly, without a volume arrangement.
    ncurves=count(e->first(e)==1,Iterators.flatten((objects,tools)))
    ncurves<=512 || return "there are $ncurves fragment curves; the limit is 512"
    all(e->first(e)==3,objects) && all(e->0<=first(e)<=2,tools) || return nothing
    solids=last.(objects)
    Set(solids)==keys(m.volumes) || return "every volume of the model must be an object"
    sheets=Int[t for (d,t) in tools if d==2]
    curves=Int[t for (d,t) in tools if d==1]
    points=Int[t for (d,t) in tools if d==0]
    all(p->haskey(m.points,p) && p>0,points) || return "a tool point does not exist"
    faces=Set(sheets)
    for v in solids, l in m.volumes[v]
        shell=m.surface_loops[l]
        Model._validate_surface_loop(m,shell,"BooleanFragments")
        union!(faces,abs.(shell))
    end
    faces==keys(m.surfaces) ||
        return "every surface must bound an object volume or be a tool sheet"
    edges=Set(curves)
    for f in faces, l in m.surfaces[f], c in m.loops[l]
        push!(edges,abs(c))
    end
    edges==keys(m.curves) || return "every curve must bound a face or be a tool curve"
    all(t->Model._curve_type(m,t)===:line,edges) ||
        return "curves must be straight lines; arcs and splines need the BREP kernel"
    union(Set(points),Set(Iterators.flatten(values(m.curves))))==keys(m.points) ||
        return "every point must be a curve endpoint or a tool point"
    coords=ntuple(3) do d
        axis=sort!([x[d] for x in values(m.points)])
        keep=Float64[]
        tol=16eps(maximum(abs,axis))
        for x in axis
            (isempty(keep) || x-last(keep)>tol) && push!(keep,x)
        end
        keep
    end
    dims=length.(coords).-1
    all(>(0),dims) || return "the solids have no extent along an axis"
    maximum(dims)<=256 && prod(dims)<=100000 || return "the coordinates form " *
        "$(join(dims,"×")) intervals; the limits are 256 per axis and 100,000 cells"
    prod(dims)*(length(edges)+length(faces)+length(solids))<=10_000_000 ||
        return "the arrangement exceeds the work limit of 10,000,000 cell-entity checks"
    xyz=Dict(k=>ntuple(d->searchsortedlast(coords[d],v[d]),3) for (k,v) in m.points)
    # A captured expression needs the OCC shape map. A diagonal line
    # also needs the BREP path. Both still respect the work limits above.
    capture && return nothing
    all(p->count(d->xyz[p[1]][d]!=xyz[p[2]][d],1:3)==1,values(m.curves)) ||
        return nothing
    panels=_ortho_panels(m,xyz)
    panels===nothing && return "every surface must be a plane polygon normal to an axis"
    result=_ortho_regions(dims,m,panels,solids,sheets)
    result===nothing && return "every solid must have faces normal to the x axis"
    labels,n,walls,region_members=result
    n>0 || return "the solids enclose no volume"
    lines=[(xyz[a],xyz[b]) for t in curves for (a,b) in (m.curves[t],)]
    return _ortho_model(m,coords,xyz,labels,n,walls,lines,points,panels,
                        region_members,solids,sheets,curves)
end
