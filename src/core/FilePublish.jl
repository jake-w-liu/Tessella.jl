"""
    FilePublish

Files that writers stage under a temporary name and then rename over their
destination. Two things keep `mktemp` from this use. It creates its file with
mode `0600`, so a renamed output could be read only by its owner, while Gmsh
writes with `fopen`, which gives `0666` without the umask bits. And on Windows
its names come back into use as soon as the file is renamed, so the cleanup
under the old name could delete the file another writer had just staged. The
names here are never used twice, and the files are created like any other.
"""
module FilePublish

const _COUNT = Threads.Atomic{Int}(0)

"""
    staging_file(parent) -> path, io

A new empty file in `parent`, open for reading and writing, for an output that
is renamed over its destination.
"""
function staging_file(parent::AbstractString)
    flags = Base.Filesystem.JL_O_CREAT | Base.Filesystem.JL_O_EXCL | Base.Filesystem.JL_O_RDWR
    name = string("tessella_", getpid(), "_", Threads.atomic_add!(_COUNT, 1), "_",
        string(Libc.rand(UInt32); base=36), ".tmp")
    path = joinpath(parent, name)
    close(Base.Filesystem.open(path, flags, 0o666))
    return path, open(path, "r+")
end

"""
    writer_mktemp(f, parent)

`f(path, io)` with a [`staging_file`](@ref); a file that `f` did not rename is
removed.
"""
function writer_mktemp(f, parent::AbstractString)
    temporary, io = staging_file(parent)
    try
        return f(temporary, io)
    finally
        close(io)
        rm(temporary; force=true)
    end
end

end # module FilePublish
