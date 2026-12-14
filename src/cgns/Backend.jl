"""
Backend contract for the CGNS file layer.

`BcubeCGNS` keeps all CGNS decoding/encoding logic in the core module and
delegates every access to the physical file (an HDF5-like on-disk tree) to a
backend. Backends are provided as Julia package extensions
(`BcubeCGNSHDF5Ext`, `BcubeCGNSStaticHDF5Ext`, `BcubeCGNSJLD2Ext`) and are the
only place that imports a concrete HDF5/JLD2 library.

The core drives the backend through the primitives below, using a backend
`handler` (`AbstractCGNSIoHandler`), an opaque `handle` (returned by
`open_cgns_file`/`create_cgns_file`) and a `path` addressing a group or dataset
inside that file. `handler` is the dispatch anchor, so backend methods dispatch
on a type owned by the extension. This split keeps the CGNS tree<->Bcube
conversion (`hdf5_to_node`, `node_to_hdf5`) fully generic and shareable across
backends, and lets `BcubeCGNS` compile with JuliaC when a trim-friendly backend
(`StaticHDF5`) is loaded.

All names here are private to `BcubeCGNS` (no `export`).

## Lifecycle

    open_cgns_file(handler, path; mode = :r)              # -> handle
    close_cgns_file(handler, handle)
    create_cgns_file(handler, path; track_order = true)   # -> handle

## Navigation

    is_cgns_group(handler, handle, path)          # true for a group, false for a dataset
    list_cgns_members(handler, handle, path)      # child names, in stored file order
    has_cgns_dataset(handler, handle, path)
    has_cgns_attribute(handler, handle, path, name)

## Reading

    read_cgns_attribute(handler, handle, path, name)   # decoded value (fixed string -> String)
    read_cgns_dataset(handler, handle, path)           # Array / scalar

## Writing

    create_cgns_group(handler, handle, path)
    write_cgns_dataset(handler, handle, path, data)
    write_cgns_attribute(handler, handle, path, name, value, datatype, length)
    delete_cgns_dataset(handler, handle, path)

## File metadata

    cgns_libversion(handler)               # e.g. VersionNumber(1, 14, 5)
    cgns_native_float_format(handler)      # "IEEE_LITTLE_64", "IEEE_BIG_32", ...

Each primitive is a generic function whose methods are supplied by the active
backend extension and dispatch on that extension's `AbstractCGNSIoHandler`
subtype. The core never imports a concrete backend.
"""

#####
##### IO handlers
#####

"""
    AbstractCGNSIoHandler <: Bcube.AbstractIoHandler

Common supertype of every CGNS backend handler.

Each concrete backend extension declares its own (stateless) handler subtype and
registers it with Bcube, so the core never names a concrete backend type: HDF5
and StaticHDF5 handlers are declared in their respective extensions, while
JLD2's handler is declared in `BcubeCGNSJLD2Ext`. Bcube's `read_file`/
`write_file` dispatch selects the active handler for a `.cgns`/`.h5` file
through `Bcube._filename_to_handler`, which the loaded extension defines.

The handler is the dispatch anchor for the whole file contract below: every
primitive takes an `AbstractCGNSIoHandler` as first argument, so the backend
methods live in the extension that owns the handler type (no type piracy).
"""
abstract type AbstractCGNSIoHandler <: Bcube.AbstractIoHandler end

#####
##### Primitive declarations (implemented by backend extensions)
#####

# Every primitive dispatches on the backend handler (`handler::AbstractCGNSIoHandler`)
# and then operates on the opaque `handle` returned by `open_cgns_file`.
# Lifecycle
function open_cgns_file end
function close_cgns_file end
function create_cgns_file end

# Navigation
function is_cgns_group end
function list_cgns_members end
function has_cgns_dataset end
function has_cgns_attribute end

# Reading
function read_cgns_attribute end
function read_cgns_dataset end

# Writing
function create_cgns_group end
function write_cgns_dataset end
function write_cgns_attribute end
function delete_cgns_dataset end

# File metadata
function cgns_libversion end
function cgns_native_float_format end

"""
    check_backend_exclusivity(loaded_name, other_loaded::Bool)

Raise an `ArgumentError` when a second, incompatible HDF5 backend is loaded.

`HDF5.jl` and `StaticHDF5.jl` both bind `libhdf5`; loading both in one process
risks double `H5close` at exit, distinct locks and incompatible handles.
Backend extensions call this at load time with their own package name and
whether the other backend is loaded, so only one file backend is ever active.
"""
function check_backend_exclusivity(loaded_name::AbstractString, other_loaded::Bool)
    other_loaded || return nothing
    other = loaded_name == "HDF5" ? "StaticHDF5" : "HDF5"
    throw(
        ArgumentError(
            "BcubeCGNS: cannot load both `HDF5` and `StaticHDF5` in the same " *
            "process (currently loading the `$(loaded_name)` backend while " *
            "`$(other)` is already loaded). Keep only one HDF5 backend in the " *
            "project environment, and load `BcubeCGNS` plus that single backend.",
        ),
    )
end
