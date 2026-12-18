module BcubeCGNS
using Bcube
using LinearAlgebra: cross
using SparseArrays
using UnPack

include("./common.jl")

# CGNS tree, backend contract and encoding/decoding (backend-agnostic).
# The concrete file access (HDF5, StaticHDF5, JLD2) is provided by the package
# extensions in `ext/`, so this module does not import any HDF5/JLD2 library.
include("./cgns/CGNS.jl")
import .CGNS:
    get_child,
    get_value,
    get_children,
    get_name,
    has_child,
    get_child_from_name_and_label,
    get_child_from_labels,
    get_child_from_predicate

# Typed value accessors (`accessors.jl`): the decode code reads node values only
# through these, so that the payload stored as `Any` in the tree is narrowed to
# a concrete type at every use (`--trim=safe`, plan §6 J4 step 2).
import .CGNS:
    get_floats,
    get_float_matrix,
    get_ints,
    get_int_matrix,
    get_string,
    get_strings,
    get_string_matrix,
    get_sizes3,
    value_as_int,
    value_as_float,
    value_as_string,
    value_first,
    value_length,
    value_plain

# Backend contract primitives and path helper, imported so the CGNS encoding
# (which also needs Bcube names) can live in the main module and stay unqualified.
import .CGNS:
    open_cgns_file,
    close_cgns_file,
    create_cgns_file,
    is_cgns_group,
    list_cgns_members,
    has_cgns_dataset,
    has_cgns_attribute,
    read_cgns_attribute,
    read_cgns_dataset,
    read_string_attribute,
    create_cgns_group,
    write_cgns_dataset,
    write_cgns_attribute,
    delete_cgns_dataset,
    cgns_libversion,
    cgns_native_float_format,
    cgns_child_path

# IO handler umbrella (defined in Backend.jl) needed by the encoding and tests.
import .CGNS: AbstractCGNSIoHandler

# CGNS writer: encodes a Bcube mesh/data into a CGNS tree through the contract
include("./cgns/encode.jl")

# CGNS reader: decodes the in-memory tree into Bcube (backend-agnostic)
include("./cgns/decode.jl")

# Eclipps surface extraction (operates on the in-memory tree)
include("./cgns/eclipps.jl")

# (Bcube) CGNS Mesh
include("./mesh/mesh.jl")
include("./mesh/domain.jl")

end
