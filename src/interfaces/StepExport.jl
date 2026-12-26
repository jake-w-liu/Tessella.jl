"""
    StepExport

Write the OpenCASCADE shapes of a model with their exact curves and surfaces as
STEP, BREP or XAO files, or the planar volumes of the built-in kernel as faceted
STEP solids. The API, GEO and command-line writers share this module.
"""
module StepExport
import ..FilePublish

import ..Model, ..BRep
using ..IO: _foreign_target

const EXTENSIONS=(".step",".stp",".brep",".xao")
const _Point=NTuple{3,Float64}
const _Face=Vector{Vector{Int}}
const _caller="CAD export"

# GEO supplies this method for shapes that a script has yet to bind.
function _bound_script_model end

# Keep the original corner identities. Distinct occurrences of a point
# in neighbouring faces must reference the same CARTESIAN_POINT.
function _face(m,tag)
    # A side of an extrusion is a ruled surface; `_shell` checks that it is flat.
    get(m.surface_types,tag,:plane) in (:plane,:ruled,:tric) ||
        throw(ArgumentError("$_caller: Surface[$tag] is not planar"))
    wires=_Face()
    for loop in m.surfaces[tag]
        ids=Int[]
        for signed in m.loops[loop]
            edge=abs(signed)
            Model._curve_type(m,edge)===:line &&
                get(get(m.curve_geometry,edge,(;)),:occ,:line)===:line ||
                throw(ArgumentError("$_caller: Curve[$edge] is not straight"))
            a,b=m.curves[edge]
            push!(ids,signed>0 ? a : b)
        end
        length(ids)>=3 && allunique(ids) || throw(ArgumentError(
            "$_caller: Loop[$loop] needs at least three distinct corners"))
        for (i,signed) in pairs(m.loops[loop])
            a,b=m.curves[abs(signed)]
            (signed>0 ? b : a)==ids[mod1(i+1,length(ids))] || throw(
                ArgumentError("$_caller: Loop[$loop] is not a single closed wire"))
        end
        push!(wires,ids)
    end
    isempty(wires) && throw(ArgumentError("$_caller: Surface[$tag] has no wires"))
    return wires
end

# A GEO Surface Loop can list every face with a positive sign. Derive
# outward directions from actual wire traversal and enclosed volume.
function _shell(m,volume)
    shells=m.volumes[volume]
    length(shells)==1 || throw(ArgumentError(
        "$_caller: Volume[$volume] must have one exterior shell without void shells"))
    tags=abs.(Model._model_volume_boundary_surfaces(m,volume,_caller))
    # Name a curved face before counting, as cylinders and spheres have few.
    faces=[_face(m,t) for t in tags]
    length(tags)>=4 || throw(ArgumentError("$_caller: Volume[$volume] has too few faces"))
    vertices=sort!(unique!([i for face in faces for wire in face for i in wire]))
    points=_Point[m.points[i] for i in vertices]
    all(p->all(isfinite,p),points) && allunique(points) ||
        throw(ArgumentError("$_caller: shell vertices must be distinct and finite"))
    scale=BRep._poly_scale(points)
    isfinite(scale) && scale>0 || throw(ArgumentError("$_caller: invalid shell extent"))
    # Certify the wire geometry in a local frame. Emit unscaled coordinates.
    localpoints=Dict(i=>Model._b3(m.points[i],first(points))./scale for i in vertices)
    neighbours=[Tuple{Int,Bool}[] for _ in faces]
    owners=Dict{Tuple{Int,Int},Tuple{Int,Bool}}()
    signed=Float64[]
    for (i,face) in pairs(faces)
        rings=[_Point[localpoints[j] for j in wire] for wire in face]
        n=BRep._newell_normal(first(rings))
        flat=maximum(ring->maximum(p->abs(Model._b3dot(n,Model._b3(p,rings[1][1]))),ring),rings)
        flat<=1e-9*sqrt(Model._b3dot(n,n)) || throw(ArgumentError("$_caller: Surface[$(tags[i])] is not planar"))
        for k in 2:length(face)
            if Model._b3dot(n,BRep._newell_normal(rings[k]))>0
                reverse!(face[k])
                reverse!(rings[k])
            end
        end
        # The triangulator below performs this check for faces with holes.
        length(rings)==1 && BRep._brep_planar_wire_domain(rings,_caller)
        # Six times signed volume, including the opposite winding of holes.
        push!(signed,sum(r->Model._b3dot(first(r),BRep._newell_normal(r)),rings))
        for wire in face, k in eachindex(wire)
            a=wire[k];b=wire[mod1(k+1,length(wire))]
            key=minmax(a,b)
            if haskey(owners,key)
                other,forward=owners[key]
                other>0 && other!=i || throw(ArgumentError(
                    "$_caller: non-manifold edge $key"))
                flip=forward==(a<b)
                push!(neighbours[i],(other,flip))
                push!(neighbours[other],(i,flip))
                owners[key]=(0,false)
            else
                owners[key]=(i,a<b)
            end
        end
    end
    all(v->iszero(first(v)),values(owners)) ||
        throw(ArgumentError("$_caller: shell has an open edge"))
    seen=falses(length(faces));seen[1]=true
    reverse_face=falses(length(faces))
    todo=[1]
    while !isempty(todo)
        i=pop!(todo)
        for (j,flip) in neighbours[i]
            reversed=xor(reverse_face[i],flip)
            if seen[j]
                reverse_face[j]==reversed || throw(ArgumentError(
                    "$_caller: inconsistent shell orientation"))
            else
                reverse_face[j]=reversed
                seen[j]=true
                push!(todo,j)
            end
        end
    end
    all(seen) || throw(ArgumentError("$_caller: disconnected shell"))
    total=sum(i->reverse_face[i] ? -signed[i] : signed[i],eachindex(faces))
    isfinite(total) && !iszero(total) || throw(ArgumentError(
        "$_caller: shell encloses no finite volume"))
    for (i,face) in pairs(faces)
        xor(reverse_face[i],total<0) && foreach(reverse!,face)
    end
    # Reuse the importer's polygon and edge checks. The triangles here
    # certify the solid only. The STEP faces retain their original wires.
    polygons=[[_Point[localpoints[i] for i in wire] for wire in face] for face in faces]
    skin=BRep._polyhedral_surface_faces(polygons,ones(Int,length(faces)),_caller)
    size(skin.coords,2)==length(vertices) || throw(ArgumentError(
        "$_caller: insufficient separation between distinct vertices"))
    Model._plc_self_intersection3(skin)===nothing || throw(ArgumentError(
        "$_caller: Volume[$volume] has intersecting faces"))
    return faces,vertices,localpoints
end

# Text in a STEP file, as OpenCASCADE writes it.
_text(value)="'"*replace(value,"'"=>"''","\\"=>"\\\\","\n"=>"\\N\\","\t"=>"\\T\\")*"'"

# The header and the product that every file starts with. Returns the function
# that writes a record and its number, the product shape and the context.
function _begin(io,header,description)
    println(io,"ISO-10303-21;\nHEADER;")
    text(member,default)=(value=header(member);_text(isempty(value) ? default : value))
    println(io,"FILE_DESCRIPTION((",text("OCCSTEPDescription",description),"),",
        text("OCCSTEPImplementationLevel","2;1"),");")
    println(io,"FILE_NAME(",text("OCCSTEPModelName",""),",",
        text("OCCSTEPTimeStamp",Libc.strftime("%Y-%m-%dT%H:%M:%S",time())),",(",
        text("OCCSTEPAuthor","Tessella"),"),(",text("OCCSTEPOrganization","Tessella"),"),",
        text("OCCSTEPPreprocessorVersion","Tessella.jl"),",",
        text("OCCSTEPOriginatingSystem","Tessella.jl"),",",text("OCCSTEPAuthorization",""),");")
    println(io,"FILE_SCHEMA((",text("OCCSTEPSchemaIdentifier","AUTOMOTIVE_DESIGN"),"));\nENDSEC;\nDATA;")
    counter=Ref(0)
    function emit(body)
        id=(counter[]+=1)
        println(io,"#$id = $body;")
        return id
    end
    context=emit("APPLICATION_CONTEXT('automotive design')")
    emit("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#$context)")
    pc=emit("PRODUCT_CONTEXT('',#$context,'mechanical')")
    dc=emit("PRODUCT_DEFINITION_CONTEXT('part definition',#$context,'design')")
    product=emit("PRODUCT('Tessella','Tessella','',(#$pc))")
    formation=emit("PRODUCT_DEFINITION_FORMATION('','',#$product)")
    definition=emit("PRODUCT_DEFINITION('design','',#$formation,#$dc)")
    shape=emit("PRODUCT_DEFINITION_SHAPE('','',#$definition)")
    emit("PRODUCT_RELATED_PRODUCT_CATEGORY('part',\$,(#$product))")
    mm=emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))")
    rad=emit("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT(\$,.RADIAN.))")
    sr=emit("(NAMED_UNIT(*) SI_UNIT(\$,.STERADIAN.) SOLID_ANGLE_UNIT())")
    near=emit("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.0E-7),#$mm,'distance_accuracy_value','confusion accuracy')")
    ctx=emit("(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#$near)) " *
        "GLOBAL_UNIT_ASSIGNED_CONTEXT((#$mm,#$rad,#$sr)) REPRESENTATION_CONTEXT('','3D'))")
    return emit,shape,ctx
end
_xyz(p)=replace(join(p,","),'e'=>'E')
_refs(ids)=join(("#$id" for id in ids),",")

function _write(io,m,header)
    isempty(m.volumes) && throw(ArgumentError("$_caller: no solid geometry to export"))
    isempty(m.discrete) || throw(ArgumentError(
        "$_caller: discrete entities have no planar CAD representation"))
    # AP214 faceted solids use FACE_SURFACE on PLANE, one outer bound,
    # and POLY_LOOP boundaries. Declare the model unit explicitly.
    emit,shape,ctx=_begin(io,header,"Faceted solids")
    xyz,refs=_xyz,_refs
    solids=Int[]
    for volume in sort!(collect(keys(m.volumes)))
        faces,vertices,localpoints=_shell(m,volume)
        ids=Dict(i=>emit("CARTESIAN_POINT('',($(xyz(m.points[i]))))") for i in vertices)
        members=Int[]
        for face in faces
            bounds=Int[]
            for (k,wire) in pairs(face)
                loop=emit("POLY_LOOP('',($(refs(ids[j] for j in wire))))")
                kind=k==1 ? "FACE_OUTER_BOUND" : "FACE_BOUND"
                push!(bounds,emit("$kind('',#$loop,.T.)"))
            end
            outer=first(face)
            corners=_Point[localpoints[j] for j in outer]
            normal=BRep._brep_vunit(BRep._newell_normal(corners),_caller)
            x=BRep._brep_vunit(Model._b3(corners[2],corners[1]),_caller)
            zdir=emit("DIRECTION('',($(xyz(normal))))")
            xdir=emit("DIRECTION('',($(xyz(x))))")
            frame=emit("AXIS2_PLACEMENT_3D('',#$(ids[first(outer)]),#$zdir,#$xdir)")
            plane=emit("PLANE('',#$frame)")
            push!(members,emit("FACE_SURFACE('',($(refs(bounds))),#$plane,.T.)"))
        end
        shell=emit("CLOSED_SHELL('',($(refs(members))))")
        push!(solids,emit("FACETED_BREP('Volume $volume',#$shell)"))
    end
    representation=emit("FACETED_BREP_SHAPE_REPRESENTATION('',($(refs(solids))),#$ctx)")
    emit("SHAPE_DEFINITION_REPRESENTATION(#$shape,#$representation)")
    println(io,"ENDSEC;\nEND-ISO-10303-21;")
end

# The multiplicities and the values of the distinct knots of each list.
function _knots(lists...)
    distinct=map(Model._brep_knots,lists)
    return join([["($(join(last.(d),",")))" for d in distinct];["($(_xyz(first.(d))))" for d in distinct]],",")
end

# The shapes of the OpenCASCADE kernel. A face is written for each solid that it
# bounds, with the side that this solid sees, as OpenCASCADE writes it.
function _write_shapes(io,m,header,visible;oriented=nothing)
    kernel=m.occ_kernel
    roots=Model._model_occ_export_roots(m,_caller;visible)
    # STEP has no place for what lies inside a solid or a face: it follows as free
    # faces, curves and points.
    seen=Set{UInt64}()
    function inside(id)
        id in seen && return
        push!(seen,id);s=kernel.shapes[id]
        append!(roots,get(s.geometry,:internal,()))
        foreach(inside,Model._model_occ_parts(s))
    end
    foreach(inside,copy(roots));unique!(roots)
    isempty(roots) && throw(ArgumentError("$_caller: no geometry to export"))
    emit,shape,ctx=_begin(io,header,"Tessella geometry")
    w=Model._BrepWriter(m,1)
    oriented===nothing || merge!(w.uses,oriented)       # the wires after a repair
    point(p)=emit("CARTESIAN_POINT('',($(_xyz(p))))")
    direction(d)=emit("DIRECTION('',($(_xyz(d))))")
    frame(center,axis,X)=emit("AXIS2_PLACEMENT_3D('',#$(point(center)),#$(direction(axis)),#$(direction(X)))")
    function curve(id)
        c=Model._model_occ_export_curve(kernel.shapes[id].geometry.geometry,Model._brep_edge_d2(kernel,id))
        c.kind===:line && return emit("LINE('',#$(point(c.origin)),#$(emit("VECTOR('',#$(direction(c.dir)),1.0)")))")
        c.kind===:circle && return emit("CIRCLE('',#$(frame(c.center,c.n,c.X)),$(_xyz(c.radii[1])))")
        c.kind===:ellipse && return emit("ELLIPSE('',#$(frame(c.center,c.n,c.X)),$(_xyz(c.radii)))")
        poles=_refs([point(p) for p in c.poles]);knots=_knots(c.knots)
        all(==(c.weights[1]),c.weights) && return emit("B_SPLINE_CURVE_WITH_KNOTS('',$(c.degree),($poles)," *
            ".UNSPECIFIED.,.F.,.F.,$knots,.UNSPECIFIED.)")
        return emit("(BOUNDED_CURVE() B_SPLINE_CURVE($(c.degree),($poles),.UNSPECIFIED.,.F.,.F.) " *
            "B_SPLINE_CURVE_WITH_KNOTS($knots,.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() " *
            "RATIONAL_B_SPLINE_CURVE(($(_xyz(c.weights)))) REPRESENTATION_ITEM(''))")
    end
    function surface(g)
        if Model._model_nurbs_surface(g)
            s=g.patch.surface;rows(f)=join(("($(f(i)))" for i in axes(s.controls,1)),",")
            poles=rows(i->_refs([point(p) for p in s.controls[i,:]]))
            degrees="$(s.degree_u),$(s.degree_v)"
            knots=_knots(s.knots_u,s.knots_v)
            all(==(s.weights[1]),s.weights) && return emit("B_SPLINE_SURFACE_WITH_KNOTS('',$degrees,($poles)," *
                ".UNSPECIFIED.,.F.,.F.,.F.,$knots,.UNSPECIFIED.)")
            return emit("(BOUNDED_SURFACE() B_SPLINE_SURFACE($degrees,($poles),.UNSPECIFIED.,.F.,.F.,.F.) " *
                "B_SPLINE_SURFACE_WITH_KNOTS($knots,.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() " *
                "RATIONAL_B_SPLINE_SURFACE(($(rows(i->_xyz(s.weights[i,:]))))) REPRESENTATION_ITEM('') SURFACE())")
        end
        at=frame(g.center,g.axis,g.X)
        g.occ===:plane && return emit("PLANE('',#$at)")
        g.occ===:cylinder && return emit("CYLINDRICAL_SURFACE('',#$at,$(_xyz(g.radius)))")
        g.occ===:sphere && return emit("SPHERICAL_SURFACE('',#$at,$(_xyz(g.radius)))")
        g.occ===:torus && return emit("TOROIDAL_SURFACE('',#$at,$(_xyz(g.r1)),$(_xyz(g.r2)))")
        g.occ===:cone || throw(ArgumentError("$_caller: surface kind $(g.occ) has no STEP record"))
        # The half angle of a STEP cone is positive: a cone that narrows along
        # its axis is written from its other end.
        g.r2>=g.r1 && return emit("CONICAL_SURFACE('',#$at,$(_xyz(g.r1)),$(_xyz(atan(g.r2-g.r1,g.height))))")
        turned=frame(g.center,.-g.axis,g.X)
        return emit("CONICAL_SURFACE('',#$turned,$(_xyz(g.r1)),$(_xyz(atan(g.r1-g.r2,g.height))))")
    end
    vertices=Dict{UInt64,Int}();edges=Dict{UInt64,Int}();surfaces=Dict{UInt64,Int}()
    vertex(id)=get!(()->emit("VERTEX_POINT('',#$(point(kernel.shapes[id].geometry.point)))"),vertices,id)
    edge(id)=get!(edges,id) do
        ends=kernel.shapes[id].children
        a,b=vertex(ends[1]),vertex(ends[end])
        emit("EDGE_CURVE('',#$a,#$b,#$(curve(id)),.T.)")
    end
    function face(id,reversed)
        g=kernel.shapes[id].geometry.geometry;wires=kernel.shapes[id].children
        if !haskey(surfaces,id)
            oriented===nothing && Model._brep_orient_wires!(w,g,wires)
            surfaces[id]=surface(g)
        end
        # A loop runs counterclockwise around the side that the face shows.
        bounds=map(wires) do wire
            uses=[(e,turned!=reversed) for (e,turned) in w.uses[wire]
                if kernel.shapes[e].geometry.geometry.occ!==:degenerate]
            reversed && reverse!(uses)
            isempty(uses) && return 0
            loop=emit("EDGE_LOOP('',($(_refs([emit("ORIENTED_EDGE('',*,*,#$(edge(e)),$(turned ? ".F." : ".T."))") for (e,turned) in uses]))))")
            emit("FACE_BOUND('',#$loop,.T.)")
        end
        # A STEP frame is right-handed. The surface of a mirrored shape can have
        # a left-handed one, whose normal is the opposite.
        left=!Model._model_nurbs_surface(g) && !Model._brep_right(g.axis,g.X,g.Y)
        return emit("ADVANCED_FACE('',($(_refs(filter(!=(0),bounds)))),#$(surfaces[id]),$(reversed==left ? ".T." : ".F."))")
    end
    shell(id,turned)=(uses=kernel.shapes[id].geometry.uses;emit("CLOSED_SHELL('',($(_refs([face(f,r!=turned) for (f,r) in uses]))))"))
    solids=Int[];free=UInt64[];lines=Int[]
    for id in roots
        s=kernel.shapes[id];name=_text(get(m.entity_names,get(kernel.shape_tags,id,(-1,0)),""))
        if s.dimension==3
            outer=shell(s.children[1],false)
            voids=[emit("ORIENTED_CLOSED_SHELL('',*,#$(shell(hole,true)),.F.)") for hole in s.children[2:end]]
            push!(solids,isempty(voids) ? emit("MANIFOLD_SOLID_BREP($name,#$outer)") :
                emit("BREP_WITH_VOIDS($name,#$outer,($(_refs(voids))))"))
        elseif s.dimension==2
            push!(free,id)
        elseif s.dimension==1
            g=s.geometry.geometry;g.occ===:degenerate && continue
            a,b=(point(kernel.shapes[v].geometry.point) for v in (s.children[1],s.children[end]))
            push!(lines,emit("TRIMMED_CURVE('',#$(curve(id)),(#$a,PARAMETER_VALUE($(_xyz(g.t0)))),(#$b,PARAMETER_VALUE($(_xyz(g.t1)))),.T.,.PARAMETER.)"))
        else
            push!(lines,point(s.geometry.point))
        end
    end
    sheets=[emit("OPEN_SHELL('',(#$(face(id,get(kernel.shapes[id].geometry.geometry,:reversed,false)))))") for id in free]
    representations=Int[]
    isempty(solids) || push!(representations,emit("ADVANCED_BREP_SHAPE_REPRESENTATION('',($(_refs(solids))),#$ctx)"))
    isempty(sheets) || push!(representations,emit("MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#$(
        emit("SHELL_BASED_SURFACE_MODEL('',($(_refs(sheets))))"))),#$ctx)"))
    isempty(lines) || push!(representations,emit("GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',(#$(
        emit("GEOMETRIC_CURVE_SET('',($(_refs(lines))))"))),#$ctx)"))
    if length(representations)==1
        emit("SHAPE_DEFINITION_REPRESENTATION(#$shape,#$(only(representations)))")
    else
        whole=emit("SHAPE_REPRESENTATION('',(#$(frame((0.0,0.0,0.0),(0.0,0.0,1.0),(1.0,0.0,0.0)))),#$ctx)")
        emit("SHAPE_DEFINITION_REPRESENTATION(#$shape,#$whole)")
        foreach(r->emit("SHAPE_REPRESENTATION_RELATIONSHIP('','',#$whole,#$r)"),representations)
    end
    println(io,"ENDSEC;\nEND-ISO-10303-21;")
end

# The shapes as BREP text, or in an XAO file with the names, mesh sizes and
# physical groups of the entities.
function _write_brep(io,m,extension,name,version,visible)
    text,references=Model._model_occ_brep(m,extension==".brep" ? "BREP export" : "XAO export";visible,version)
    extension==".brep" && return print(io,"DBRep_DrawableShape\n\n",text)
    quoted(name)=replace(name,"&"=>"&amp;","<"=>"&lt;",">"=>"&gt;","\""=>"&quot;")
    kinds=(("vertices","vertex"),("edges","edge"),("faces","face"),("solids","solid"))
    println(io,"<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<XAO version=\"1.0\" author=\"Tessella\">")
    println(io,"  <geometry name=\"",quoted(name),"\">\n    <shape format=\"BREP\"><![CDATA[\n",
        text,"]]></shape>\n    <topology>")
    groups=ntuple(_->Dict{Int,Vector{Int}}(),4)
    for dim in 0:3
        entities=sort!([number=>key[2] for (key,number) in references if key[1]==dim])
        println(io,"      <",kinds[dim+1][1]," count=\"",length(entities),"\">")
        for (index,(number,tag)) in enumerate(entities)
            print(io,"        <",kinds[dim+1][2]," index=\"",index-1,"\" name=\"",
                quoted(get(m.entity_names,(dim,tag),"")),"\" reference=\"",number,"\"")
            size=dim==0 ? Model._model_vertex_lc(m,tag) : Model.GMSH_MAX_SIZE
            size<Model.GMSH_MAX_SIZE && print(io," meshsize=\"",size,"\"")
            println(io,"/>")
            for group in get(m.entity_physicals,(dim,tag),Int[])
                push!(get!(()->Int[],groups[dim+1],abs(group)),index-1)
            end
        end
        println(io,"      </",kinds[dim+1][1],">")
    end
    println(io,"    </topology>\n  </geometry>\n  <groups count=\"",sum(length,groups),"\">")
    for dim in 0:3,tag in sort!(collect(keys(groups[dim+1])))
        members=groups[dim+1][tag];group=get(m.physical_names,(dim,tag),"")
        println(io,"    <group name=\"",isempty(group) ? "G_$(dim)D_$tag" : quoted(group),"\" dimension=\"",
            kinds[dim+1][2],"\" tag=\"",tag,"\" count=\"",length(members),"\">")
        foreach(index->println(io,"      <element index=\"",index,"\"/>"),members)
        println(io,"    </group>")
    end
    println(io,"  </groups>\n  <fields count=\"0\"/>\n</XAO>")
end

"""
    write_shapes(path, model, extension; name, header, version=1, only_visible=false)

Save the geometry of a model as `.step` (`.stp`), `.brep` or `.xao`, without a
mesh. The file is replaced only when all is written.

A model with OpenCASCADE shapes is written as Gmsh writes it: volumes, and the
faces, curves and points that belong to nothing else, with their exact curves
and surfaces; `only_visible` leaves hidden entities out. An XAO file also has
the names, mesh sizes and physical groups of the entities, and `name`. `version`
is the BREP format 1, 2 or 3. STEP files are in millimetres; `header(member)`
gives the value of the option `Geometry.<member>` of Gmsh, such as
`OCCSTEPAuthor`, and an empty one stands for the default.

A model of the built-in kernel can be saved as STEP only. Its volumes need one
connected shell of planar faces and straight edges, which can have polygonal
through-holes.
"""
function write_shapes(path,m::Model.GeoModel,extension;name=m.name,header=Returns(""),
                      version=1,only_visible::Bool=false)
    m.occ_kernel.changed && throw(ArgumentError(
        "$_caller: call model.occ.synchronize() before exporting changed OCC geometry"))
    if extension in (".brep",".xao") && !isempty(m.occ_kernel.unbound)
        m=Base.invokelatest(_bound_script_model,m)
    end
    visible=only_visible ? ((dim,tag)->Model.model_entity_visibility(m,dim,tag)!=0) : Returns(true)
    target,parent=_foreign_target(path,_caller)
    FilePublish.writer_mktemp(parent) do temporary,io
        if extension in (".brep",".xao")
            Base.invokelatest(_write_brep,io,m,extension,name,version,visible)
        elseif isempty(m.occ_kernel.bindings)
            _write(io,m,header)
        else
            Base.invokelatest(_write_shapes,io,m,header,visible)
        end
        close(io)
        Base.Filesystem.rename(temporary,target)
    end
    return nothing
end

"""
    only_shapes(model) -> Bool

Whether a model has OpenCASCADE entities only, so that an XAO file holds it.
"""
only_shapes(m::Model.GeoModel)=!isempty(m.points) && isempty(m.discrete) &&
    all(tag->haskey(m.occ_kernel.bindings,(0,tag)) || (0,tag) in m.occ_kernel.unbound,
        keys(m.points))

include("StepRepair.jl")

end
