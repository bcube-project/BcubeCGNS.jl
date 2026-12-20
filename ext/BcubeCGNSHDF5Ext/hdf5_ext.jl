"""
    HDF5IoHandler <: BcubeCGNS.CGNS.AbstractCGNSIoHandler

Stateless backend handler for the `HDF5.jl` backend.

Every contract method below dispatches on this type, so the implementation
lives in this extension (the handler is owned by the extension). The single
instance `HDF5_HANDLER` is registered with Bcube for `.cgns`/`.h5`/`.hdf`
files.
"""
struct HDF5IoHandler <: CGNS.AbstractCGNSIoHandler end

const HDF5_HANDLER = HDF5IoHandler()

# CGNS files are HDF5 files (`.cgns`) or raw HDF5 (`.h5`, `.hdf`).
Bcube._filename_to_handler(::Union{Val{:cgns}, Val{:hdf5}, Val{:hdf}}) = HDF5_HANDLER

# Reject loading alongside the StaticHDF5 backend (see the plan, decision #3).
# `Base.get_extension` returns the *other* extension only if it already loaded.
function __init__()
    other = Base.get_extension(BcubeCGNS, :BcubeCGNSStaticHDF5Ext)
    CGNS.check_backend_exclusivity("HDF5", other !== nothing)
    return nothing
end

"""
    node_from_path(handle, path; required = true)

Resolve a CGNS path (`"/"`, `"/Base"`, `"/Base/Zone/ data"`) to the matching
HDF5 object (`HDF5.File` for the root, then `HDF5.Group`/`HDF5.Dataset`).

Path components may contain spaces (the `" data"`, `" hdf5version"` and
`" format"` names rely on this), but never `/`. With `required = true` (the
default) a missing member raises the underlying `KeyError`; with
`required = false` the function returns `nothing` instead for an absent path or
intermediate component.
"""
function node_from_path(handle, path::AbstractString; required::Bool = true)
    path == "/" && return handle
    components = split(path, '/')
    @assert isempty(components[1]) "CGNS paths must be absolute (start with '/')"
    obj = handle
    for name in components[2:end]
        if !(obj isa HDF5.File || obj isa HDF5.Group) || !haskey(obj, name)
            required && throw(KeyError(name))
            return nothing
        end
        obj = obj[name]
    end
    return obj
end

# --- Lifecycle -------------------------------------------------------------

function CGNS.open_cgns_file(::HDF5IoHandler, path::AbstractString; mode::Symbol = :r)
    h5mode =
        mode === :r ? "r" : mode === :rw ? "r+" : error("Unsupported CGNS open mode: $mode")
    return h5open(path, h5mode)
end

CGNS.close_cgns_file(::HDF5IoHandler, handle) = close(handle)

function CGNS.create_cgns_file(
    ::HDF5IoHandler,
    path::AbstractString;
    track_order::Bool = true,
)
    fcpl = HDF5.FileCreateProperties(; track_order)
    return h5open(path, "w"; fcpl)
end

# --- Navigation ------------------------------------------------------------

function CGNS.is_cgns_group(::HDF5IoHandler, handle, path::AbstractString)
    node_from_path(handle, path; required = false) isa HDF5.Group
end

function CGNS.list_cgns_members(::HDF5IoHandler, handle, path::AbstractString)
    return String.(keys(node_from_path(handle, path)))
end

function CGNS.has_cgns_dataset(::HDF5IoHandler, handle, path::AbstractString)
    node_from_path(handle, path; required = false) isa HDF5.Dataset
end

function CGNS.has_cgns_attribute(
    ::HDF5IoHandler,
    handle,
    path::AbstractString,
    name::AbstractString,
)
    obj = node_from_path(handle, path; required = false)
    obj isa HDF5.Group || obj isa HDF5.File || return false
    return haskey(attributes(obj), name)
end

# --- Reading ---------------------------------------------------------------

"""
    read_attribute_value(attr)

Decode an HDF5 attribute value: fixed-length/`String` attributes to `String`,
numeric attributes to their array, others left as `read` returns them.
"""
read_attribute_value(attr) = read(attr)

function CGNS.read_cgns_attribute(
    ::HDF5IoHandler,
    handle,
    path::AbstractString,
    name::AbstractString,
)
    obj = node_from_path(handle, path)
    return read_attribute_value(attributes(obj)[name])
end

function CGNS.read_cgns_dataset(::HDF5IoHandler, handle, path::AbstractString)
    return read(node_from_path(handle, path))
end

# --- Writing ---------------------------------------------------------------

function CGNS.create_cgns_group(
    ::HDF5IoHandler,
    handle,
    path::AbstractString;
    track_order::Bool = true,
)
    parent_path = dirname(String(path))
    name = basename(String(path))
    parent = node_from_path(handle, parent_path)
    return create_group(parent, name; track_order)
end

function CGNS.write_cgns_dataset(::HDF5IoHandler, handle, path::AbstractString, data)
    parent_path = dirname(String(path))
    name = basename(String(path))
    parent = node_from_path(handle, parent_path)
    parent[name] = data
    return nothing
end

"""
    build_cgns_string_dtype(length)

Build a fixed-length ASCII string datatype of `length` bytes via the HDF5 API.

Matching the exact datatype for CGNS string attributes requires care:
https://discourse.julialang.org/t/hdf5-jl-variable-length-string/98808/11
"""
function build_cgns_string_dtype(length)
    type_id = HDF5.API.h5t_copy(HDF5.hdf5_type_id(String))
    HDF5.API.h5t_set_size(type_id, length)
    HDF5.API.h5t_set_cset(type_id, HDF5.API.H5T_CSET_ASCII)
    return HDF5.Datatype(type_id)
end

function CGNS.write_cgns_attribute(
    ::HDF5IoHandler,
    handle,
    path::AbstractString,
    name::AbstractString,
    value,
    datatype::AbstractString,
    length::Integer,
)
    obj = node_from_path(handle, path)
    if datatype == "C1" && value isa AbstractString
        dtype = build_cgns_string_dtype(length)
        attr = create_attribute(obj, name, dtype, HDF5.dataspace(value))
        try
            write_attribute(attr, dtype, value)
        catch exc
            delete_attribute(obj, name)
            rethrow(exc)
        finally
            close(attr)
            close(dtype)
        end
    else
        attributes(obj)[name] = value
    end
    return nothing
end

function CGNS.delete_cgns_dataset(::HDF5IoHandler, handle, path::AbstractString)
    parent_path = dirname(String(path))
    name = basename(String(path))
    parent = node_from_path(handle, parent_path)
    delete_object(parent, name)
    return nothing
end

# --- File metadata ---------------------------------------------------------

CGNS.cgns_libversion(::HDF5IoHandler) = HDF5.libversion

function CGNS.cgns_native_float_format(::HDF5IoHandler)
    if HDF5.API.H5T_NATIVE_FLOAT == HDF5.API.H5T_IEEE_F32BE
        return "IEEE_BIG_32"
    elseif HDF5.API.H5T_NATIVE_FLOAT == HDF5.API.H5T_IEEE_F32LE
        return "IEEE_LITTLE_32"
    elseif HDF5.API.H5T_NATIVE_FLOAT == HDF5.API.H5T_IEEE_F64BE
        return "IEEE_BIG_64"
    elseif HDF5.API.H5T_NATIVE_FLOAT == HDF5.API.H5T_IEEE_F64LE
        return "IEEE_LITTLE_64"
    else
        d = Int(HDF5.API.h5t_get_precision(HDF5.API.H5T_NATIVE_FLOAT))
        return "NATIVE_$d"
    end
end
