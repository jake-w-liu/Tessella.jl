"""
    StepExport

Write a model's planar volumes as faceted STEP solids. The API, GEO
and command-line writers share the same geometry checks and units.
"""
module StepExport
import ..FilePublish

import ..Model, ..BRep
using ..IO: _foreign_target

const EXTENSIONS=(".step",".stp")
const _Point=NTuple{3,Float64}
const _Face=Vector{Vector{Int}}
const _caller="STEP export"

# Keep the original corner identities. Distinct occurrences of a point
# in neighbouring faces must reference the same CARTESIAN_POINT.
function _face(m,tag)
    get(m.surface_types,tag,:plane)===:plane &&
        get(get(m.surface_geometry,tag,(;)),:occ,:plane)===:plane ||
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

function _write(io,m,header)
    m.occ_kernel.changed && throw(ArgumentError(
        "$_caller: call model.occ.synchronize() before exporting changed OCC geometry"))
    isempty(m.volumes) && throw(ArgumentError("$_caller: no solid geometry to export"))
    isempty(m.discrete) || throw(ArgumentError(
        "$_caller: discrete entities have no planar CAD representation"))
    # AP214 faceted solids use FACE_SURFACE on PLANE, one outer bound,
    # and POLY_LOOP boundaries. Declare the model unit explicitly.
    println(io,"ISO-10303-21;\nHEADER;")
    text(member,default)=(value=header(member);_text(isempty(value) ? default : value))
    println(io,"FILE_DESCRIPTION((",text("OCCSTEPDescription","Faceted solids"),"),",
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
    xyz(p)=replace(join(p,","),'e'=>'E')
    refs(ids)=join(("#$id" for id in ids),",")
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
    ctx=emit("(GEOMETRIC_REPRESENTATION_CONTEXT(3) " *
        "GLOBAL_UNIT_ASSIGNED_CONTEXT((#$mm,#$rad,#$sr)) REPRESENTATION_CONTEXT('','3D'))")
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

"""
    write_step(path, model; header=name->"") -> nothing

Save each synchronized volume and its boundary in millimetres.
`header(name)` gives the value of the option `Geometry.<name>` of Gmsh, such as
`OCCSTEPAuthor`; an empty one stands for the default. Each
volume must have one connected shell with planar faces and straight
edges. A shell can have polygonal through-holes. Free entities, groups
and mesh data are omitted. Validate all solids before replacing the file.
"""
function write_step(path,m::Model.GeoModel;header=Returns(""))
    target,parent=_foreign_target(path,_caller)
    FilePublish.writer_mktemp(parent) do temporary,io
        _write(io,m,header)
        close(io)
        Base.Filesystem.rename(temporary,target)
    end
    return nothing
end

end
