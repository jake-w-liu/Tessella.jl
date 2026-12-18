# Both session and file interfaces use the same optional HDF5 extension.
export read_med, write_med, read_cgns, write_cgns

const _HDF_MESH_EXTENSIONS=(".med",".mmed",".omm",".cgns")

function _hdf_mesh_backend(format)
    ext=Base.get_extension(parentmodule(@__MODULE__),:TessellaHDF5Ext)
    ext===nothing && throw(ArgumentError(
        "$format mesh files require HDF5.jl. Install HDF5 and run `using HDF5, Tessella`."))
    return ext
end

"""
    read_med(path; node_groups=true) -> MixedMesh

Read a single, static MED 3 or 4 unstructured mesh with nodal connectivity.
Load HDF5.jl alongside Tessella. The result contains discrete entity owners,
element groups and explicit node and cell numbers when present. Grouped
nodes become point elements unless `node_groups=false`. The session API uses
`Mesh.MedImportGroupsOfNodes` (off by default). Solution fields, profiles,
several meshes or time steps and unsupported element types raise an
`ArgumentError` instead of being dropped.
"""
read_med(path::AbstractString;node_groups::Bool=true)=
    _hdf_mesh_backend("MED").read_mesh(path,:med;node_groups)

"""
    write_med(path, mesh)

Write a static MED 4.1 mesh with nodal connectivity, element families and
physical group names. Accepts a `Mesh` or `MixedMesh`. Requires HDF5.jl.
"""
write_med(path::AbstractString,mesh)=_hdf_mesh_backend("MED").write_mesh(path,mesh,:med)

"""
    read_cgns(path) -> MixedMesh

Read an unstructured, single-zone CGNS/HDF5 mesh with fixed-size element
sections and Cartesian coordinates. Requires HDF5.jl. Several bases or zones,
zone connectivity, flow solutions, discrete data, subregions, grid motion,
boundary data values, vertex-located boundary conditions and mixed or
polyhedral sections raise an `ArgumentError` instead of being dropped.
"""
read_cgns(path::AbstractString)=_hdf_mesh_backend("CGNS").read_mesh(path,:cgns)

"""
    write_cgns(path, mesh)

Write a single unstructured CGNS/HDF5 zone with element sections and
family-based groups. Accepts a `Mesh` or `MixedMesh`. Requires HDF5.jl.
"""
write_cgns(path::AbstractString,mesh)=_hdf_mesh_backend("CGNS").write_mesh(path,mesh,:cgns)

_read_hdf_mesh(path;node_groups=true)=lowercase(splitext(path)[2])==".cgns" ?
    read_cgns(path) : read_med(path;node_groups)
_write_hdf_mesh(path,mesh)=lowercase(splitext(path)[2])==".cgns" ?
    write_cgns(path,mesh) : write_med(path,mesh)
