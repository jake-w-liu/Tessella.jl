# `addThickSolid` with a positive offset. Moving the faces of a convex solid outwards
# opens its edges and corners. MakeThickSolidByJoin closes them with cylinders and
# spheres around the edges and corners of the solid: that is the solid between the moved
# planes with each edge between two moved faces rounded by the offset. A plane of an
# excluded face stays and cuts the wall.

# `planes` are the outward normals of the faces and `places` where the planes are after
# the offset, `verts` the corners of the solid between them. `moved` tells which faces
# are not excluded.
function _model_occ_thick_outward!(m::GeoModel,requested::Int,source::Int,planes,places,
                                   verts,moved,offset::Float64,caller)
    kernel=m.occ_kernel
    # The steps use up tags of their own, so they run beside the model.
    work=GeoModel()
    work.occ_kernel=_model_occ_kernel_copy(kernel)
    single=findall(i->!any(j->planes[j]==planes[i] && places[j]==places[i],1:i-1),eachindex(planes))
    shell=_occ_solid_from_planes!(work,planes[single],places[single],verts,caller)
    body=_model_occ_add_volume!(work,[shell];tag=-1,autofix=false)
    rounded=Int[]
    for shell_id in work.occ_kernel.shapes[work.occ_kernel.bindings[(3,body)]].children,
            (face,_) in work.occ_kernel.shapes[shell_id].geometry.uses,
            wire in work.occ_kernel.shapes[face].children,
            (edge,_) in work.occ_kernel.shapes[wire].geometry.uses
        tag=_model_occ_shape_tag(work.occ_kernel,edge,caller)
        tag in rounded && continue
        a,b=(work.occ_kernel.shapes[id].geometry.point for id in work.occ_kernel.shapes[edge].children)
        middle=(a.+b)./2
        sides=filter(i->abs(_dot3(planes[i],middle)-places[i])<1e-7,single)
        all(i->moved[i],sides) && push!(rounded,tag)
    end
    isempty(rounded) || (body=only(_model_occ_fillet(work,[body],rounded,[offset];caller))[2])
    if !all(moved)
        parts,_=_model_occ_boolean(work,:difference,[(3,body)],[(3,source)],-1,true,false,caller)
        length(parts)==1 || throw(ArgumentError(
            "$caller: the walls do not hold together as one solid"))
        body=parts[1][2]
    end
    made=work.occ_kernel
    out=_occ_bind_result!(m,made,[made.bindings[(3,body)]],[UInt64[]],[false],[(3,source)],1,
        requested,(false,false),caller)
    return only(tag for (dim,tag) in first(out) if dim==3)
end
