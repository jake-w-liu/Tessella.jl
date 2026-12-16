# Run after loading HDF5 and the local Tessella checkout in one environment.
using Tessella, HDF5

function triangle_grid(n)
    xyz = Matrix{Float64}(undef, 3, (n + 1)^2)
    for i in 0:n, j in 0:n
        xyz[:, i*(n+1) + j + 1] .= (i/n, j/n, 0.)
    end
    tris = Matrix{Int32}(undef, 3, 2*n*n)
    for i in 1:n, j in 1:n
        a = (i-1)*(n+1) + j
        q = 2*((i-1)*n + j) - 1
        tris[:, q] .= (a, a+n+1, a+1)
        tris[:, q+1] .= (a+1, a+n+1, a+n+2)
    end
    return MixedMesh(xyz, [ElementBlock(2, tris, fill(11, size(tris,2)))])
end

function measure_exchange(file, mesh, reader, writer)
    writer(file, mesh)
    result = reader(file)
    @assert result.coords == mesh.coords
    @assert only(result.blocks).nodes == only(mesh.blocks).nodes
    @assert only(result.blocks).tags == only(mesh.blocks).tags
    save = minimum(@elapsed(writer(file, mesh)) for _ in 1:5)
    load = minimum(@elapsed(reader(file)) for _ in 1:5)
    println((format=splitext(file)[2], triangles=size(only(mesh.blocks).nodes,2),
        write_seconds=save, read_seconds=load,
        write_bytes=(@allocated writer(file, mesh)),
        read_bytes=(@allocated reader(file))))
end

println((julia=VERSION, tessella=pkgversion(Tessella), hdf5=pkgversion(HDF5),
         cpu=Sys.CPU_NAME, threads=Threads.nthreads()))
mktempdir() do dir
    for n in (16,128)
        mesh = triangle_grid(n)
        measure_exchange(joinpath(dir,"surface.med"), mesh,
                         Tessella.IO.read_med, Tessella.IO.write_med)
        measure_exchange(joinpath(dir,"surface.cgns"), mesh,
                         Tessella.IO.read_cgns, Tessella.IO.write_cgns)
    end
end
