# StaticHDF5 backend implementation of the CGNS file contract.
#
# `StaticHDF5.jl` (v0.1.0) only exposes a high-level API for files, groups and
# datasets (`open_file`, `create_file`, `write_object`, `read_object`, ...).
# Everything CGNS needs for attributes, fixed-length strings, link creation
# order and dataset replacement is missing at that level, so this file drives
# the raw `StaticHDF5.API` C wrappers directly (plan §3.1, decision #5: no fork
# of StaticHDF5; the gaps are lifted into `docs/statichdf5-proposals.md`).
#
# Two invariants keep the on-disk layout identical to the HDF5.jl backend:
#
# 1. Dimensions are reversed before `h5s_create_simple` and reversed back after
#    `h5s_get_simple_extent_dims`, because HDF5 stores C-order (last dimension
#    varies fastest) while Julia arrays are column-major. This is the same
#    convention as `StaticHDF5.write_object`/`read_object`.
# 2. Every group (including the file root group) is created with *both* link and
#    attribute creation order tracked and indexed, exactly like HDF5.jl's
#    `set_track_order!` (see `CRT_ORDER_FLAGS` below for why both are needed).
#
# The backend creates files (`create_cgns_file`) and updates them in place
# (`open_cgns_file(mode = :rw)` for `collection_append`, plan §6 J7). Replacing a
# dataset always goes through `delete_cgns_dataset` first (`update_cgns_data` in
# the core), exactly like the HDF5.jl backend: `HDF5.jl` refuses to create over an
# existing name ("object already exists"), so both writers delete the link and
# create a new dataset. The recreated link therefore moves to the end of its group
# in creation order, in both backends, while the datatype of a rewritten dataset
# is the one the core writes again (not inherited from the deleted one).

#: Track and index creation order, for links *and* attributes.
#:
#: HDF5.jl's `set_track_order!` sets both, and its reader (`HDF5.get_track_order`,
#: used by `HDF5.idx_type`) only selects `H5_INDEX_CRT_ORDER` when *both*
#: `h5p_get_link_creation_order` and `h5p_get_attr_creation_order` are non-zero.
#: Files written here must satisfy that check, otherwise the HDF5.jl backend
#: would list their members in name order while this backend lists them in
#: creation order, and the same file would decode into differently ordered trees.
#:
#: Note that tracking *does* affect reads: `H5Literate` in `H5_INDEX_CRT_ORDER`
#: mode does not fail on an untracked group, it silently returns name order. So a
#: file written by another tool with link-only tracking (several committed
#: fixtures for instance) is read in name order by both backends, while a file
#: written here is read in creation order by both.
const CRT_ORDER_FLAGS =
    UInt32(StaticHDF5.API.H5P_CRT_ORDER_TRACKED | StaticHDF5.API.H5P_CRT_ORDER_INDEXED)

"""
    set_track_order!(plist)

Enable creation-order tracking on the group/file creation property list
`plist`, for links *and* attributes.

Mirrors `HDF5.set_track_order!`, so a file written here reports
`track_order == true` to the HDF5.jl backend and is read back in creation order.
"""
function set_track_order!(plist)
    StaticHDF5.API.h5p_set_link_creation_order(plist, CRT_ORDER_FLAGS)
    StaticHDF5.API.h5p_set_attr_creation_order(plist, CRT_ORDER_FLAGS)
    return plist
end

"""
    StaticHDF5IoHandler <: BcubeCGNS.CGNS.AbstractCGNSIoHandler

Stateless backend handler for the `StaticHDF5.jl` backend.

Every contract method below dispatches on this type, so the implementation
lives in this extension (the handler is owned by the extension). The single
instance `STATIC_HDF5_HANDLER` is registered with Bcube for `.cgns`/`.h5`/`.hdf`
files. The backend creates files, reads them, and updates them in place
(`collection_append`, plan §6 J7).
"""
struct StaticHDF5IoHandler <: CGNS.AbstractCGNSIoHandler end

const STATIC_HDF5_HANDLER = StaticHDF5IoHandler()

# CGNS files are HDF5 files (`.cgns`) or raw HDF5 (`.h5`, `.hdf`). This method
# covers the *same* extensions as the HDF5 backend; which one answers depends on
# the single backend loaded (exclusivity is enforced in `__init__`).
Bcube._filename_to_handler(::Union{Val{:cgns}, Val{:hdf5}, Val{:hdf}}) = STATIC_HDF5_HANDLER

# Reject loading alongside the HDF5 backend (see the plan, decision #3): both
# bind `libhdf5`. `Base.get_extension` returns the *other* extension only if it
# already loaded; if this one loads first, the HDF5 `__init__` rejects the pair.
function __init__()
    other = Base.get_extension(BcubeCGNS, :BcubeCGNSHDF5Ext)
    CGNS.check_backend_exclusivity("StaticHDF5", other !== nothing)
    return nothing
end

#####
##### Low-level helpers (thin `StaticHDF5.API` wrappers, all id-safe)
#####

"""
    cgns_libversion() -> VersionNumber

Return the libhdf5 version (`H5get_libversion`, plan §3.1).

`StaticHDF5.jl` has no public `libversion()`, so this is the extension's own
wrapper. The version is what `set_cgns_root!` writes in the `" hdf5version"`
dataset, so a StaticHDF5-written file reports the same libhdf5 version as a
HDF5.jl-written one when both link the same HDF5_jll artifact.
"""
function cgns_libversion()
    major = Ref{Cuint}(0)
    minor = Ref{Cuint}(0)
    release = Ref{Cuint}(0)
    StaticHDF5.API.h5_get_libversion(major, minor, release)
    return VersionNumber(major[], minor[], release[])
end

"""
    fixed_string_datatype(length) -> hit

Create a fixed-length ASCII `H5T_C_S1` datatype of `length` bytes.

CGNS stores `label`/`name`/`type` attributes as fixed-length ASCII strings,
whereas `StaticHDF5._get_h5_datatype(String)` builds a *variable* UTF-8 string.
`H5Tset_size` + `H5Tset_cset(ASCII)` reproduce the datatype HDF5.jl writes
(`h5t_copy` + `h5t_set_size` + `h5t_set_cset`) so both backends agree on disk.
The caller owns the returned id and must `h5t_close` it.
"""
function fixed_string_datatype(length::Integer)
    datatype = StaticHDF5.API.h5t_copy(StaticHDF5.API.H5T_C_S1)
    StaticHDF5.API.h5t_set_size(datatype, length)
    StaticHDF5.API.h5t_set_cset(datatype, StaticHDF5.API.H5T_CSET_ASCII)
    return datatype
end

"""
    unpad_string(buf::AbstractVector{UInt8}) -> String

Decode a fixed-length string buffer, dropping everything from the first NUL byte.

Mirrors HDF5.jl's `FixedString` decoding (`unpad`) used by the HDF5 backend, so
both backends return the same `String` for `label`/`name`/`type` attributes.
"""
function unpad_string(buf::AbstractVector{UInt8})
    nulpos = findfirst(==(0x00), buf)
    nulpos === nothing && return String(buf)
    return String(buf[1:(nulpos - 1)])
end

"""
    is_string_datatype(datatype) -> Bool

Return whether `datatype` is an HDF5 string type (fixed- or variable-length).
"""
function is_string_datatype(datatype)
    StaticHDF5.API.h5t_get_class(datatype) == StaticHDF5.API.H5T_STRING
end

"""
    julia_datatype(::Type{T}) -> hit

Return an owned HDF5 native datatype id for a scalar Julia `T` supported by CGNS.

Only the types CGNS stores are mapped (`Int8`, `Int32`, `Int64`, `Float32`,
`Float64`, `UInt8`); anything else raises an error rather than writing data with
a wrong datatype. The caller owns the returned id.
"""
function julia_datatype(::Type{T}) where {T}
    if T === Float64
        return StaticHDF5.API.h5t_copy(StaticHDF5.API.H5T_NATIVE_DOUBLE)
    elseif T === Float32
        return StaticHDF5.API.h5t_copy(StaticHDF5.API.H5T_NATIVE_FLOAT)
    elseif T === Int64
        return StaticHDF5.API.h5t_copy(StaticHDF5.API.H5T_NATIVE_INT64)
    elseif T === Int32
        return StaticHDF5.API.h5t_copy(StaticHDF5.API.H5T_NATIVE_INT32)
    elseif T === Int8
        return StaticHDF5.API.h5t_copy(StaticHDF5.API.H5T_NATIVE_INT8)
    elseif T === UInt8
        return StaticHDF5.API.h5t_copy(StaticHDF5.API.H5T_NATIVE_UINT8)
    end
    error(
        "StaticHDF5 backend: unsupported dataset element type $(T). " *
        "CGNS data must be Int8, Int32, Int64, Float32 or Float64.",
    )
end

"""
    julia_type(datatype) -> Type

Map a stored HDF5 datatype id to the Julia scalar type it holds.

Strings (`H5T_STRING`, fixed or variable) map to `String`; integers and floats
map to the native Julia type of the same signedness and byte size; bitfields map
to `Bool` when their precision is 1 (how `StaticHDF5.write_object` stores
`Bool`) and to the matching unsigned integer otherwise. This is the read-side
twin of `julia_datatype` and mirrors HDF5.jl's `get_mem_compatible_jl_type`.
"""
function julia_type(datatype)
    class = StaticHDF5.API.h5t_get_class(datatype)
    nbytes = StaticHDF5.API.h5t_get_size(datatype)

    if class == StaticHDF5.API.H5T_STRING
        return String
    elseif class == StaticHDF5.API.H5T_INTEGER
        signed = StaticHDF5.API.h5t_get_sign(datatype) == StaticHDF5.API.H5T_SGN_2
        return _integer_type(signed, nbytes)
    elseif class == StaticHDF5.API.H5T_FLOAT
        nbytes == 4 && return Float32
        nbytes == 8 && return Float64
        error("StaticHDF5 backend: unsupported floating-point size $(nbytes) bytes")
    elseif class == StaticHDF5.API.H5T_BITFIELD
        StaticHDF5.API.h5t_get_precision(datatype) == 1 && return Bool
        return _integer_type(false, nbytes)
    end
    error(
        "StaticHDF5 backend: unsupported HDF5 datatype class $(class) " *
        "(only strings, integers, floats and bitfields are handled).",
    )
end

function _integer_type(signed::Bool, nbytes)
    if signed
        nbytes == 1 && return Int8
        nbytes == 2 && return Int16
        nbytes == 4 && return Int32
        nbytes == 8 && return Int64
    else
        nbytes == 1 && return UInt8
        nbytes == 2 && return UInt16
        nbytes == 4 && return UInt32
        nbytes == 8 && return UInt64
    end
    error("StaticHDF5 backend: unsupported integer size $(nbytes) bytes")
end

"""
    link_exists(parent_id, name) -> Bool

Return whether `name` is a link (child group or dataset) of `parent_id`.
"""
function link_exists(parent_id, name::AbstractString)
    return StaticHDF5.API.h5l_exists(parent_id, name, StaticHDF5.API.H5P_DEFAULT)
end

"""
    open_child(parent_id, name; required = true) -> hit or nothing

Open the link `name` of the group/file `parent_id` for random access (`H5Oopen`).

The returned id must be released with `close_object`. With `required = false`
an absent link returns `nothing` instead of raising `KeyError`.
"""
function open_child(parent_id, name::AbstractString; required::Bool = true)
    if !link_exists(parent_id, name)
        required && throw(KeyError(name))
        return nothing
    end
    return StaticHDF5.API.h5o_open(parent_id, name, StaticHDF5.API.H5P_DEFAULT)
end

"""
    close_object(id)

Close an `H5Oopen` id according to its identifier class (group or dataset).

File ids are never closed here: `open_path` returns the file id unchanged for the
root group (`"/"`), and closing it would invalidate the backend handle the
contract is using. Invalid ids are ignored so `try`/`finally` blocks can close
unconditionally.
"""
function close_object(id)
    class = StaticHDF5.API.h5i_get_type(id)
    if class == StaticHDF5.API.H5I_DATASET
        StaticHDF5.API.h5d_close(id)
    elseif class == StaticHDF5.API.H5I_GROUP
        StaticHDF5.API.h5g_close(id)
    end
    return nothing
end

"""
    create_group_with_order(parent_id, name) -> hit

Create the group `name` below `parent_id` with creation order tracked and
indexed (links *and* attributes, see `set_track_order!`). The returned id must be
closed with `h5g_close`.
"""
function create_group_with_order(parent_id, name::AbstractString)
    gcpl = StaticHDF5.API.h5p_create(StaticHDF5.API.H5P_GROUP_CREATE)
    set_track_order!(gcpl)
    return try
        StaticHDF5.API.h5g_create(
            parent_id,
            name,
            StaticHDF5.API.H5P_DEFAULT,
            gcpl,
            StaticHDF5.API.H5P_DEFAULT,
        )
    finally
        StaticHDF5.API.h5p_close(gcpl)
    end
end

#####
##### Shared read/write primitives on raw object ids (used by the contract methods)
#####

"""
    write_string_attribute!(object_id, name, value, length)

Create a fixed-length ASCII string attribute `name` of `length` bytes on
`object_id` (`H5Acreate` + `H5Awrite`).

The value is encoded as its UTF-8 bytes, zero-padded to `length` (which NUL
terminates it), so a 33-byte CGNS `label` is stored exactly like HDF5.jl stores
it. `length` must be large enough for `value`.
"""
function write_string_attribute!(object_id, name::AbstractString, value, length::Integer)
    bytes = collect(codeunits(String(value)))
    length >= sizeof(bytes) || error(
        "StaticHDF5 backend: attribute $(name) value of $(sizeof(bytes)) bytes " *
        "does not fit in the requested $(length)-byte fixed length.",
    )
    buffer = zeros(UInt8, length)
    buffer[1:(sizeof(bytes))] .= bytes

    datatype = fixed_string_datatype(length)
    space = StaticHDF5.API.h5s_create(StaticHDF5.API.H5S_SCALAR)
    attribute = try
        StaticHDF5.API.h5a_create(
            object_id,
            name,
            datatype,
            space,
            StaticHDF5.API.H5P_DEFAULT,
            StaticHDF5.API.H5P_DEFAULT,
        )
    finally
        StaticHDF5.API.h5s_close(space)
    end
    try
        StaticHDF5.API.h5a_write(attribute, datatype, buffer)
    finally
        StaticHDF5.API.h5a_close(attribute)
        StaticHDF5.API.h5t_close(datatype)
    end
    return nothing
end

"""
    write_array_attribute!(object_id, name, value::AbstractArray)

Create a numeric (or `C1` byte) attribute `name` on `object_id` holding `value`.

The datatype comes from `julia_datatype(eltype(value))` and the dataspace from
`size(value)` with reversed (C-order) dimensions, the same layout the dataset
writer uses. This is the generic path `write_cgns_attribute` takes for the
`flags` attribute (`Int32[1]`) and any future numeric attribute.
"""
function write_array_attribute!(object_id, name::AbstractString, value::AbstractArray)
    datatype = julia_datatype(eltype(value))
    space = array_dataspace(value)
    attribute = try
        StaticHDF5.API.h5a_create(
            object_id,
            name,
            datatype,
            space,
            StaticHDF5.API.H5P_DEFAULT,
            StaticHDF5.API.H5P_DEFAULT,
        )
    finally
        StaticHDF5.API.h5s_close(space)
    end
    try
        StaticHDF5.API.h5a_write(attribute, datatype, value)
    finally
        StaticHDF5.API.h5a_close(attribute)
        StaticHDF5.API.h5t_close(datatype)
    end
    return nothing
end

"""
    read_attribute(object_id, name)

Read the attribute `name` of `object_id` and return a decoded Julia value.

Fixed- and variable-length strings decode to `String` (NUL padding trimmed);
numeric and byte arrays decode to a `Vector`/`Array` of the matching Julia type
(fixed-size attributes of rank `n` are returned with Julia's reversed dimension
order, like datasets). Scalar numerics come back as 1-element arrays because
CGNS attributes are always written as length-1 arrays. This reproduces what the
core expects from `HDF5.read(attributes(obj)[name])` in the HDF5 backend.

The element type is selected by an explicit `(class, size)` branch instead of
`julia_type(datatype)` followed by `Vector{T}`: with a runtime `T` the buffer
allocation, the read and the reshape are all unresolved calls that
`--trim=safe` rejects (plan §6 J4 step 3).
"""
function read_attribute(object_id, name::AbstractString)
    attribute = StaticHDF5.API.h5a_open(object_id, name, StaticHDF5.API.H5P_DEFAULT)
    datatype = StaticHDF5.API.h5a_get_type(attribute)
    space = StaticHDF5.API.h5a_get_space(attribute)
    try
        nbytes = StaticHDF5.API.h5t_get_size(datatype)
        if is_string_datatype(datatype)
            buffer = Vector{UInt8}(undef, nbytes)
            StaticHDF5.API.h5a_read(attribute, datatype, buffer)
            return unpad_string(buffer)
        end
        dims = reversed_dimensions(space)
        return read_numeric_attribute(attribute, datatype, dims, nbytes)
    finally
        StaticHDF5.API.h5s_close(space)
        StaticHDF5.API.h5t_close(datatype)
        StaticHDF5.API.h5a_close(attribute)
    end
end

"""
    read_numeric_attribute(attribute, datatype, dims, nbytes)

Read the values of a numeric/bitfield attribute into a shaped Julia array.

One branch per stored element type: each allocates its own concrete buffer and
reshapes it with `shape_buffer`.
"""
function read_numeric_attribute(attribute, datatype, dims, nbytes)
    class = StaticHDF5.API.h5t_get_class(datatype)
    if class == StaticHDF5.API.H5T_FLOAT
        nbytes == 4 && return read_attribute_elements(attribute, datatype, dims, Float32)
        nbytes == 8 && return read_attribute_elements(attribute, datatype, dims, Float64)
        error("StaticHDF5 backend: unsupported floating-point size $(nbytes) bytes")
    elseif class == StaticHDF5.API.H5T_INTEGER
        signed = StaticHDF5.API.h5t_get_sign(datatype) == StaticHDF5.API.H5T_SGN_2
        return if signed
            read_signed_attribute(attribute, datatype, dims, nbytes)
        else
            read_unsigned_attribute(attribute, datatype, dims, nbytes)
        end
    elseif class == StaticHDF5.API.H5T_BITFIELD
        if StaticHDF5.API.h5t_get_precision(datatype) == 1
            return read_attribute_elements(attribute, datatype, dims, Bool)
        end
        return read_unsigned_attribute(attribute, datatype, dims, nbytes)
    end
    error(
        "StaticHDF5 backend: unsupported HDF5 datatype class $(class) " *
        "(only strings, integers, floats and bitfields are handled).",
    )
end

function read_signed_attribute(attribute, datatype, dims, nbytes)
    if nbytes == 1
        return read_attribute_elements(attribute, datatype, dims, Int8)
    elseif nbytes == 2
        return read_attribute_elements(attribute, datatype, dims, Int16)
    elseif nbytes == 4
        return read_attribute_elements(attribute, datatype, dims, Int32)
    elseif nbytes == 8
        return read_attribute_elements(attribute, datatype, dims, Int64)
    end
    error("StaticHDF5 backend: unsupported integer size $(nbytes) bytes")
end

function read_unsigned_attribute(attribute, datatype, dims, nbytes)
    if nbytes == 1
        return read_attribute_elements(attribute, datatype, dims, UInt8)
    elseif nbytes == 2
        return read_attribute_elements(attribute, datatype, dims, UInt16)
    elseif nbytes == 4
        return read_attribute_elements(attribute, datatype, dims, UInt32)
    elseif nbytes == 8
        return read_attribute_elements(attribute, datatype, dims, UInt64)
    end
    error("StaticHDF5 backend: unsupported integer size $(nbytes) bytes")
end

"""
    read_attribute_elements(attribute, datatype, dims, ::Type{T}) -> Array{T}

Read the whole attribute into a buffer of concrete element type `T`.
"""
function read_attribute_elements(attribute, datatype, dims, ::Type{T}) where {T}
    nelements = element_count(dims)
    buffer = Vector{T}(undef, nelements)
    if nelements > 0
        StaticHDF5.API.h5a_read(attribute, datatype, buffer)
    end
    return shape_buffer(buffer, dims)
end

#####
##### Dataspace helpers (Julia column-major <-> HDF5 C-order)
#####

"""
    reversed_dimensions(space) -> Vector{Int}

Return the dimensions of the dataspace `space` in Julia order.

HDF5 reports dimensions in C order (last one varies fastest); Julia arrays are
column-major, so the vector is reversed. A scalar dataspace yields `[1]` (one
element) and a null dataspace yields `Int[]`.

A `Vector{Int}` (not a tuple) is returned on purpose: a tuple built from a
runtime-length vector has type `NTuple{N, Int} where N`, and splatting it into
`reshape` is an unresolved call under `--trim=safe` (plan §6 J4 step 3).
`element_count`/`shape_buffer` then work on this vector.
"""
function reversed_dimensions(space)
    kind = StaticHDF5.API.h5s_get_simple_extent_type(space)
    kind == StaticHDF5.API.H5S_SCALAR && return Int[1]
    kind == StaticHDF5.API.H5S_NULL && return Int[]
    rank = Int(StaticHDF5.API.h5s_get_simple_extent_ndims(space))
    dims = Vector{UInt64}(undef, rank)
    StaticHDF5.API.h5s_get_simple_extent_dims(space, dims, C_NULL)
    out = Vector{Int}(undef, rank)
    for i in 1:rank
        out[i] = Int(dims[rank - i + 1])
    end
    return out
end

"""
    element_count(dims::Vector{Int}) -> Int

Number of elements of a dataspace of dimensions `dims`.
"""
function element_count(dims::Vector{Int})
    n = 1
    for d in dims
        n *= d
    end
    return n
end

"""
    shape_buffer(buffer::Vector{T}, dims::Vector{Int}) -> Array{T}

Give `buffer` the shape `dims` (Julia order), for ranks 0 to 3.

The rank is dispatched explicitly so each `reshape` call has literal integer
arguments; `reshape(buffer, dims...)` would be an unresolved call.
"""
function shape_buffer(buffer::Vector{T}, dims::Vector{Int}) where {T}
    n = length(dims)
    if n == 0
        return buffer
    elseif n == 1
        return reshape(buffer, dims[1])
    elseif n == 2
        return reshape(buffer, dims[1], dims[2])
    elseif n == 3
        return reshape(buffer, dims[1], dims[2], dims[3])
    end
    error("StaticHDF5 backend: dataspaces of rank $(n) are not handled")
end

"""
    array_dataspace(value::AbstractArray) -> hit

Create a simple dataspace for `value`, reversing the dimensions to HDF5 order.

`zeros(size(value))` is already in HDF5 (C) order after the reversal, so it can
be passed straight to `h5s_create_simple`. The caller owns the returned id.
"""
function array_dataspace(value::AbstractArray)
    dims = collect(reverse(size(value)))
    return StaticHDF5.API.h5s_create_simple(length(dims), dims, C_NULL)
end

#####
##### Dataset write/read primitives (used by the contract methods)
#####

"""
    write_dataset!(loc_id, name, value::AbstractArray) -> nothing

Create the dataset `name` below `loc_id` and write `value` into it.

The datatype follows `julia_datatype(eltype(value))` and the dataspace follows
`array_dataspace(value)` (HDF5 C order). CGNS `C1` data written as `Int8`
bytes is stored with an `UInt8` datatype, because byte data must be unsigned;
`read_data` reinterprets it back to `UInt8`/`String` on read.
"""
function write_dataset!(loc_id, name::AbstractString, value::AbstractArray)
    datatype = julia_datatype(eltype(value))
    space = array_dataspace(value)
    dataset = try
        StaticHDF5.API.h5d_create(
            loc_id,
            name,
            datatype,
            space,
            StaticHDF5.API.H5P_DEFAULT,
            StaticHDF5.API.H5P_DEFAULT,
            StaticHDF5.API.H5P_DEFAULT,
        )
    finally
        StaticHDF5.API.h5s_close(space)
    end
    try
        StaticHDF5.API.h5d_write(
            dataset,
            datatype,
            StaticHDF5.API.H5S_ALL,
            StaticHDF5.API.H5S_ALL,
            StaticHDF5.API.H5P_DEFAULT,
            value,
        )
    finally
        StaticHDF5.API.h5d_close(dataset)
        StaticHDF5.API.h5t_close(datatype)
    end
    return nothing
end

"""
    read_dataset(dataset_id)

Read the whole dataset `dataset_id` and return it as a Julia array.

The element type is selected by an explicit `(class, size)` branch (strings
decode to `String`, bytes to `UInt8`, numbers to their native type) and the shape
comes from `reversed_dimensions`, so the result has the same `Array` shape the
HDF5 backend returns for the same file. A scalar dataset yields a 1-element
array and an empty array is returned as a `Vector{T}(undef, 0)` rather than an
error.

As in `read_attribute`, a runtime element type would make the allocation, the
read and the reshape unresolved under `--trim=safe` (plan §6 J4 step 3).
"""
function read_dataset(dataset_id)
    datatype = StaticHDF5.API.h5d_get_type(dataset_id)
    space = StaticHDF5.API.h5d_get_space(dataset_id)
    try
        dims = reversed_dimensions(space)
        if is_string_datatype(datatype)
            return read_string_dataset(dataset_id, datatype, dims)
        end
        nbytes = StaticHDF5.API.h5t_get_size(datatype)
        return read_numeric_dataset(dataset_id, datatype, dims, nbytes)
    finally
        StaticHDF5.API.h5s_close(space)
        StaticHDF5.API.h5t_close(datatype)
    end
end

"""
    read_numeric_dataset(dataset_id, datatype, dims, nbytes)

Read a numeric/bitfield dataset into a shaped Julia array, one branch per
stored element type.
"""
function read_numeric_dataset(dataset_id, datatype, dims, nbytes)
    class = StaticHDF5.API.h5t_get_class(datatype)
    if class == StaticHDF5.API.H5T_FLOAT
        nbytes == 4 && return read_dataset_elements(dataset_id, datatype, dims, Float32)
        nbytes == 8 && return read_dataset_elements(dataset_id, datatype, dims, Float64)
        error("StaticHDF5 backend: unsupported floating-point size $(nbytes) bytes")
    elseif class == StaticHDF5.API.H5T_INTEGER
        signed = StaticHDF5.API.h5t_get_sign(datatype) == StaticHDF5.API.H5T_SGN_2
        return if signed
            read_signed_dataset(dataset_id, datatype, dims, nbytes)
        else
            read_unsigned_dataset(dataset_id, datatype, dims, nbytes)
        end
    elseif class == StaticHDF5.API.H5T_BITFIELD
        if StaticHDF5.API.h5t_get_precision(datatype) == 1
            return read_dataset_elements(dataset_id, datatype, dims, Bool)
        end
        return read_unsigned_dataset(dataset_id, datatype, dims, nbytes)
    end
    error(
        "StaticHDF5 backend: unsupported HDF5 datatype class $(class) " *
        "(only strings, integers, floats and bitfields are handled).",
    )
end

function read_signed_dataset(dataset_id, datatype, dims, nbytes)
    if nbytes == 1
        return read_dataset_elements(dataset_id, datatype, dims, Int8)
    elseif nbytes == 2
        return read_dataset_elements(dataset_id, datatype, dims, Int16)
    elseif nbytes == 4
        return read_dataset_elements(dataset_id, datatype, dims, Int32)
    elseif nbytes == 8
        return read_dataset_elements(dataset_id, datatype, dims, Int64)
    end
    error("StaticHDF5 backend: unsupported integer size $(nbytes) bytes")
end

function read_unsigned_dataset(dataset_id, datatype, dims, nbytes)
    if nbytes == 1
        return read_dataset_elements(dataset_id, datatype, dims, UInt8)
    elseif nbytes == 2
        return read_dataset_elements(dataset_id, datatype, dims, UInt16)
    elseif nbytes == 4
        return read_dataset_elements(dataset_id, datatype, dims, UInt32)
    elseif nbytes == 8
        return read_dataset_elements(dataset_id, datatype, dims, UInt64)
    end
    error("StaticHDF5 backend: unsupported integer size $(nbytes) bytes")
end

"""
    read_dataset_elements(dataset_id, datatype, dims, ::Type{T}) -> Array{T}

Read the whole dataset into a buffer of concrete element type `T`.
"""
function read_dataset_elements(dataset_id, datatype, dims, ::Type{T}) where {T}
    nelements = element_count(dims)
    buffer = Vector{T}(undef, nelements)
    if nelements > 0
        StaticHDF5.API.h5d_read(
            dataset_id,
            datatype,
            StaticHDF5.API.H5S_ALL,
            StaticHDF5.API.H5S_ALL,
            StaticHDF5.API.H5P_DEFAULT,
            buffer,
        )
    end
    return shape_buffer(buffer, dims)
end

"""
    read_string_dataset(dataset_id, datatype, dims) -> Array{String}

Decode a string dataset into an `Array{String}` of shape `dims`.

Variable-length strings are read as pointers and reclaimed; fixed-length strings
are read as raw bytes and decoded like HDF5.jl does (`unpad`). Byte buffers are
laid out element-contiguously in HDF5 order and reshaped to `dims`.
"""
function read_string_dataset(dataset_id, datatype, dims)
    nelements = isempty(dims) ? 1 : element_count(dims)
    if StaticHDF5.API.h5t_is_variable_str(datatype)
        pointers = Vector{Ptr{Cchar}}(undef, nelements)
        fill!(pointers, C_NULL)
        StaticHDF5.API.h5d_read(
            dataset_id,
            datatype,
            StaticHDF5.API.H5S_ALL,
            StaticHDF5.API.H5S_ALL,
            StaticHDF5.API.H5P_DEFAULT,
            pointers,
        )
        values = String[ptr == C_NULL ? "" : unsafe_string(ptr) for ptr in pointers]
        space = StaticHDF5.API.h5d_get_space(dataset_id)
        try
            StaticHDF5.API.h5d_vlen_reclaim(
                datatype,
                space,
                StaticHDF5.API.H5P_DEFAULT,
                pointers,
            )
        finally
            StaticHDF5.API.h5s_close(space)
        end
        return shape_buffer(values, dims)
    end

    nbytes = StaticHDF5.API.h5t_get_size(datatype)
    buffer = Vector{UInt8}(undef, nbytes * nelements)
    StaticHDF5.API.h5d_read(
        dataset_id,
        datatype,
        StaticHDF5.API.H5S_ALL,
        StaticHDF5.API.H5S_ALL,
        StaticHDF5.API.H5P_DEFAULT,
        buffer,
    )
    values = String[
        unpad_string(@view buffer[((i - 1) * nbytes + 1):(i * nbytes)]) for i in 1:nelements
    ]
    return shape_buffer(values, dims)
end

#####
##### Path resolution
#####

"""
    walk_path(root_id, path; required = true) -> (parent_id, name)

Resolve the abstract CGNS `path` (`"/"`, `"/Base"`, `"/Base/Zone/ data"`) to the
group/file holding its last component and that component's name.

`root_id` is the file id (the root group). Intermediate components are opened
with `H5Oopen` and closed immediately, so only the returned `parent_id` stays
open: it is `root_id` itself when the path has a single component, otherwise a
freshly opened group the caller must close with `close_object`.

The leaf component is *not* tested for existence here: writers create it, so
existence is checked by `open_path` (readers) instead. Components may contain
spaces (`" data"`, `" hdf5version"`, `" format"`) but never `/`. With
`required = false`, an absent intermediate component returns
`(nothing, nothing)` instead of raising `KeyError`.
"""
function walk_path(root_id, path::AbstractString; required::Bool = true)
    path == "/" && return (root_id, "")
    components = split(path, '/')
    @assert isempty(components[1]) "CGNS paths must be absolute (start with '/')"
    names = components[2:end]

    length(names) == 1 && return (root_id, names[1])

    current = root_id
    owned = false
    try
        for index in 1:(length(names) - 1)
            child = open_child(current, names[index]; required)
            if child === nothing
                return (nothing, nothing)
            end
            owned && close_object(current)
            current = child
            owned = true
        end
        return (current, names[end])
    catch
        # Don't leak the intermediate group on the error path.
        owned && close_object(current)
        rethrow()
    end
end

"""
    open_path(root_id, path; required = true) -> hit or nothing

Open the object addressed by `path` (`H5Oopen`), returning `nothing` when absent
and `required = false`. The caller must close the result with `close_object`.

The root group (`path == "/"`) is the file id itself, returned unchanged;
`H5Oopen`/`H5Oclose` on a file id would not be balanced, so callers must not
close it (see `close_object`).
"""
function open_path(root_id, path::AbstractString; required::Bool = true)
    path == "/" && return root_id
    parent_id, name = walk_path(root_id, path; required)
    parent_id === nothing && return nothing
    opened = open_child(parent_id, name; required)
    parent_id === root_id || close_object(parent_id)
    return opened
end

#####
##### Contract: lifecycle
#####

# Reading opens an existing file read-only (`mode = :r`); `collection_append`
# reopens it for random-access update (`mode = :rw`). Any other mode raises
# instead of silently falling back, since it would change the file contract the
# caller expects (`append_to_cgns_file` deletes and recreates datasets).
function CGNS.open_cgns_file(::StaticHDF5IoHandler, path::AbstractString; mode::Symbol = :r)
    flags = if mode === :r
        StaticHDF5.READ_ONLY
    elseif mode === :rw
        StaticHDF5.READ_WRITE
    else
        error("StaticHDF5 backend: unsupported CGNS open mode: $(mode)")
    end
    return StaticHDF5.open_file(String(path), flags)
end

function CGNS.close_cgns_file(::StaticHDF5IoHandler, handle)
    StaticHDF5.close_file(handle)
    return nothing
end

# The file root group itself is created with creation order tracked (links *and*
# attributes, like HDF5.jl's `track_order`), so top-level members
# (`CGNSLibraryVersion`, `Base`, `" hdf5version"`, ...) keep their insertion order
# when read back by either backend.
function CGNS.create_cgns_file(
    ::StaticHDF5IoHandler,
    path::AbstractString;
    track_order::Bool = true,
)
    fcpl = StaticHDF5.API.h5p_create(StaticHDF5.API.H5P_FILE_CREATE)
    track_order && set_track_order!(fcpl)
    try
        flags = StaticHDF5.API.H5F_ACC_TRUNC
        file_id =
            StaticHDF5.API.h5f_create(String(path), flags, fcpl, StaticHDF5.API.H5P_DEFAULT)
        return StaticHDF5.HDF5File(file_id)
    finally
        StaticHDF5.API.h5p_close(fcpl)
    end
end

#####
##### Contract: navigation
#####

# `H5_INDEX_CRT_ORDER` returns links in creation order, which CGNS decoding
# depends on (`track_order = true` in the HDF5 backend). Groups in a file
# written without the GCPL fall back to name order, as in HDF5.jl.
#
# Names are collected by index (`H5Gget_info` + `H5Lget_name_by_idx`) instead of
# `StaticHDF5.API.h5l_iterate(f, ...)`: that helper passes the Julia callback
# through an `op_data::Any` C trampoline, whose call is a dynamic dispatch that
# `--trim=safe` rejects (plan §6 J4 step 3, `docs/statichdf5-proposals.md`).
function CGNS.list_cgns_members(::StaticHDF5IoHandler, handle, path::AbstractString)
    object = open_path(StaticHDF5.get_hid(handle), path)
    members = String[]
    try
        info = StaticHDF5.API.h5g_get_info(object)
        nlinks = Int(info.nlinks)
        for index in 0:(nlinks - 1)
            push!(
                members,
                StaticHDF5.API.h5l_get_name_by_idx(
                    object,
                    ".",
                    StaticHDF5.API.H5_INDEX_CRT_ORDER,
                    StaticHDF5.API.H5_ITER_INC,
                    index,
                    StaticHDF5.API.H5P_DEFAULT,
                ),
            )
        end
    finally
        close_object(object)
    end
    return members
end

# The `H5I_*` class of an existing path decides whether it is a group or a
# dataset; both methods treat an absent path as "no" (not an error).
function CGNS.is_cgns_group(::StaticHDF5IoHandler, handle, path::AbstractString)
    return open_object_class(handle, path) == StaticHDF5.API.H5I_GROUP
end

function CGNS.has_cgns_dataset(::StaticHDF5IoHandler, handle, path::AbstractString)
    return open_object_class(handle, path) == StaticHDF5.API.H5I_DATASET
end

# Attributes only exist on files, groups and datasets. A named datatype would
# legally answer `H5Aexists`, but CGNS never writes one, so other classes are
# reported as "absent" instead of being queried.
function CGNS.has_cgns_attribute(
    ::StaticHDF5IoHandler,
    handle,
    path::AbstractString,
    name::AbstractString,
)
    object = open_path(StaticHDF5.get_hid(handle), path; required = false)
    object === nothing && return false
    try
        StaticHDF5.API.h5i_get_type(object) in
        (StaticHDF5.API.H5I_FILE, StaticHDF5.API.H5I_GROUP, StaticHDF5.API.H5I_DATASET) ||
            return false
        return StaticHDF5.API.h5a_exists(object, name)
    finally
        close_object(object)
    end
end

"""
    open_object_class(handle, path) -> Int

Return the `H5I_*` class of `path`, or `H5I_DATATYPE`/`0` when the path is absent.

The object is opened and closed internally, so callers only see its class. An
absent path maps to `H5I_GROUP - 2` (`0`), which is neither `H5I_GROUP` nor
`H5I_DATASET`: the two predicates then answer `false` without erroring.
"""
function open_object_class(handle, path::AbstractString)
    object = open_path(StaticHDF5.get_hid(handle), path; required = false)
    object === nothing && return 0
    try
        return StaticHDF5.API.h5i_get_type(object)
    finally
        close_object(object)
    end
end

#####
##### Contract: reading
#####

function CGNS.read_cgns_attribute(
    ::StaticHDF5IoHandler,
    handle,
    path::AbstractString,
    name::AbstractString,
)
    object = open_path(StaticHDF5.get_hid(handle), path)
    try
        return read_attribute(object, name)
    finally
        close_object(object)
    end
end

function CGNS.read_cgns_dataset(::StaticHDF5IoHandler, handle, path::AbstractString)
    object = open_path(StaticHDF5.get_hid(handle), path)
    try
        return read_dataset(object)
    finally
        close_object(object)
    end
end

#####
##### Contract: writing
#####

function CGNS.create_cgns_group(
    ::StaticHDF5IoHandler,
    handle,
    path::AbstractString;
    track_order::Bool = true,
)
    parent_id, name = walk_path(StaticHDF5.get_hid(handle), path)
    try
        group_id = if track_order
            create_group_with_order(parent_id, name)
        else
            StaticHDF5.API.h5g_create(
                parent_id,
                name,
                StaticHDF5.API.H5P_DEFAULT,
                StaticHDF5.API.H5P_DEFAULT,
                StaticHDF5.API.H5P_DEFAULT,
            )
        end
        StaticHDF5.API.h5g_close(group_id)
    finally
        parent_id == StaticHDF5.get_hid(handle) || close_object(parent_id)
    end
    return nothing
end

# Datasets are created by name: an existing link (a re-run of `update_cgns_data`
# that skipped the delete, or a duplicated CGNS section) would make `H5Dcreate`
# fail. HDF5.jl's `parent[name] = data` overwrites instead, so this deletes the
# link first to keep the two backends equivalent.
function CGNS.write_cgns_dataset(::StaticHDF5IoHandler, handle, path::AbstractString, data)
    parent_id, name = walk_path(StaticHDF5.get_hid(handle), path)
    try
        remove_link(parent_id, name)
        write_dataset!(parent_id, name, data isa AbstractArray ? data : [data])
    finally
        parent_id == StaticHDF5.get_hid(handle) || close_object(parent_id)
    end
    return nothing
end

function CGNS.write_cgns_attribute(
    ::StaticHDF5IoHandler,
    handle,
    path::AbstractString,
    name::AbstractString,
    value,
    datatype::AbstractString,
    length::Integer,
)
    object = open_path(StaticHDF5.get_hid(handle), path)
    try
        if datatype == "C1" && value isa AbstractString
            write_string_attribute!(object, name, value, length)
        else
            # Numeric attributes (`flags`, future integer metadata) are stored as
            # a plain array; scalars become a 1-element array first, exactly like
            # `write_cgns_dataset`.
            write_array_attribute!(object, name, value isa AbstractArray ? value : [value])
        end
    finally
        close_object(object)
    end
    return nothing
end

function CGNS.delete_cgns_dataset(::StaticHDF5IoHandler, handle, path::AbstractString)
    parent_id, name = walk_path(StaticHDF5.get_hid(handle), path)
    try
        remove_link(parent_id, name)
    finally
        parent_id == StaticHDF5.get_hid(handle) || close_object(parent_id)
    end
    return nothing
end

"""
    remove_link(parent_id, name)

Delete the link `name` of `parent_id` if it exists (`H5Ldelete`), else no-op.
"""
function remove_link(parent_id, name::AbstractString)
    link_exists(parent_id, name) || return nothing
    StaticHDF5.API.h5l_delete(parent_id, name, StaticHDF5.API.H5P_DEFAULT)
    return nothing
end

#####
##### Contract: file metadata
#####

CGNS.cgns_libversion(::StaticHDF5IoHandler) = cgns_libversion()

# Literal port of the HDF5.jl backend's `cgns_native_float_format`: it compares
# `H5T_NATIVE_FLOAT` against the predefined IEEE datatypes and falls back to
# `NATIVE_<precision>`. This matters for output identity: with HDF5_jll 2.x,
# `H5T_NATIVE_FLOAT != H5T_IEEE_F32LE`, so HDF5.jl writes `NATIVE_32` into the
# `" format"` dataset, and the StaticHDF5 backend must write the very same
# string (checked by the cross-backend written-file comparison in
# `test/static_hdf5/`).
function CGNS.cgns_native_float_format(::StaticHDF5IoHandler)
    native = StaticHDF5.API.H5T_NATIVE_FLOAT
    if native == StaticHDF5.API.H5T_IEEE_F32BE
        return "IEEE_BIG_32"
    elseif native == StaticHDF5.API.H5T_IEEE_F32LE
        return "IEEE_LITTLE_32"
    elseif native == StaticHDF5.API.H5T_IEEE_F64BE
        return "IEEE_BIG_64"
    elseif native == StaticHDF5.API.H5T_IEEE_F64LE
        return "IEEE_LITTLE_64"
    else
        precision = Int(StaticHDF5.API.h5t_get_precision(native))
        return "NATIVE_$precision"
    end
end
