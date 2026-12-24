# Optional persistent on-disk cache for recoupling symbols.
#
# F- and R-symbols (their raw form: the array and the vertex norms, for every scalar
# type, exact ones included) are serialized to a directory so that they survive
# across sessions.  Disabled by default; turn it on with `enable_disk_cache!`.
#
# * Keys are strings built from the algebra (series and rank), the Dynkin labels,
#   the basis and the scalar type, plus `_DISK_CACHE_FORMAT`; a file is named by the
#   SHA-1 of its key and stores the key, so a collision reads as a miss.  Bump
#   `_DISK_CACHE_FORMAT` whenever a basis or multiplicity convention changes, so that
#   old entries are ignored rather than mixed with new ones.
# * Writes go to a temporary file that is then renamed, so concurrent processes can
#   share a directory.
# * A corrupt or unreadable file is treated as a miss.

const _DISK_CACHE_FORMAT = 1
const _DISK_CACHE_ON = Ref(false)
const _DISK_CACHE_DIR = Ref{String}("")

_default_disk_cache_dir() =
    get(ENV, "LIEKIWI_CACHE_DIR", joinpath(first(DEPOT_PATH), "scratchspaces", "liekiwi-recoupling"))

"""
    enable_disk_cache!(; dir = <default>) -> String

Turn on the persistent on-disk cache of recoupling symbols ([`fsymbol`](@ref),
[`rsymbol`](@ref), for every scalar type and basis) under `dir`, created if needed.
The default directory is a scratch space in the Julia depot, overridable with the
`LIEKIWI_CACHE_DIR` environment variable.  The cache is off by default; several processes
may share a directory.  Returns the directory.

See also [`disable_disk_cache!`](@ref), [`clear_disk_cache!`](@ref),
[`disk_cache_info`](@ref).
"""
function enable_disk_cache!(; dir::AbstractString = _default_disk_cache_dir())
    _DISK_CACHE_DIR[] = abspath(String(dir))
    mkpath(_DISK_CACHE_DIR[])
    _DISK_CACHE_ON[] = true
    return _DISK_CACHE_DIR[]
end

"""
    disable_disk_cache!()

Turn off the on-disk cache.  The files are left in place.
"""
disable_disk_cache!() = (_DISK_CACHE_ON[] = false; nothing)

_disk_cache_files(dir) = (isempty(dir) || !isdir(dir)) ? String[] :
    [joinpath(root, f) for (root, _, fs) in walkdir(dir) for f in fs if endswith(f, ".jls")]

"""
    disk_cache_info() -> NamedTuple

`(; enabled, dir, files, bytes)` for the on-disk cache.
"""
function disk_cache_info()
    dir = _DISK_CACHE_DIR[]
    files = _disk_cache_files(dir)
    return (enabled = _DISK_CACHE_ON[], dir = dir, files = length(files),
            bytes = sum(filesize, files; init = 0))
end

"""
    clear_disk_cache!()

Delete every cached file in the on-disk cache directory.
"""
function clear_disk_cache!()
    for f in _disk_cache_files(_DISK_CACHE_DIR[])
        rm(f; force = true)
    end
    return nothing
end

_algebra_key(g::LieAlgebra) = string(g.series, g.rank)

function _disk_key(kind::Symbol, g::LieAlgebra, labels, basis::Symbol, ::Type{T}) where {T}
    io = IOBuffer()
    # "kiwi-v" predates the rename to LieKiwi; changing it would invalidate every entry
    print(io, "kiwi-v", _DISK_CACHE_FORMAT, "|", kind, "|", _algebra_key(g))
    for λ in labels
        print(io, "|", join(λ, ","))
    end
    print(io, "|", basis, "|", T)
    return String(take!(io))
end

function _disk_file(key::String)
    h = bytes2hex(sha1(key))
    return joinpath(_DISK_CACHE_DIR[], h[1:2], h[3:end] * ".jls")
end

# (hit, value)
function _disk_get(key::String)
    _DISK_CACHE_ON[] || return (false, nothing)
    f = _disk_file(key)
    isfile(f) || return (false, nothing)
    try
        stored_key, val = open(deserialize, f)
        stored_key == key && return (true, val)
    catch
        # corrupt, truncated or written by an incompatible version: a miss
    end
    return (false, nothing)
end

function _disk_put(key::String, value)
    _DISK_CACHE_ON[] || return value
    f = _disk_file(key)
    try
        mkpath(dirname(f))
        tmp, io = mktemp(dirname(f); cleanup = false)
        try
            serialize(io, (key, value))
        finally
            close(io)
        end
        mv(tmp, f; force = true)
    catch
        # the cache is best effort; a failed write only costs a recomputation later
    end
    return value
end

# in-memory memo backed by the disk cache (when enabled)
function _persistent_memo(diskkey::Function, f, key)
    found = lock(() -> get(_MEMO, key, nothing), _MEMO_LOCK)
    found === nothing || return found
    if _DISK_CACHE_ON[]
        dk = diskkey()
        hit, val = _disk_get(dk)
        if !hit
            val = f()
            _disk_put(dk, val)
        end
    else
        val = f()
    end
    lock(() -> get!(_MEMO, key, val), _MEMO_LOCK)
end
