"""
    FilePublish

Mode handling for files that writers stage under a temporary name and then
rename over their destination. `mktemp` creates its file with mode `0600`,
so a renamed output could be read only by its owner. Gmsh writes outputs
with `fopen`, which gives the ordinary creation mode `0666` masked by the
process umask (`0644` under the usual umask). `writer_mktemp` gives the
staging file that mode before any data is written, so the published file
has the same permissions as one created in place.
"""
module FilePublish

# `mode_t` is 16 bits on macOS and 32 bits on Linux and the BSDs.
const _MODE_T = Sys.isapple() ? Cushort : Cuint

# The process umask, read once at load. `umask` can only be read by setting
# it, so this sets a value and immediately restores the original.
const _UMASK = Ref{UInt32}(0o022)

function __init__()
    Sys.iswindows() && return nothing
    previous = ccall(:umask, _MODE_T, (_MODE_T,), _MODE_T(0o022))
    ccall(:umask, _MODE_T, (_MODE_T,), previous)
    _UMASK[] = UInt32(previous) & 0o777
    return nothing
end

"""
    default_mode!(path)

Give `path` the mode a newly created file gets (`0666` without the umask
bits). Windows keeps its default access control.
"""
function default_mode!(path::AbstractString)
    Sys.iswindows() || chmod(path, 0o666 & ~_UMASK[])
    return path
end

"""
    writer_mktemp(f, parent)

`mktemp(f, parent)` whose file already has the ordinary creation mode, for
outputs that are renamed over their destination.
"""
writer_mktemp(f, parent::AbstractString) = mktemp(parent) do temporary, io
    default_mode!(temporary)
    return f(temporary, io)
end

end # module FilePublish
