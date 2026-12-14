# HDF5.jl side of the cross-backend check for the StaticHDF5 suite.
#
# Run by `test/static_hdf5/runtests.jl` in a *separate* process, in an environment
# that has `HDF5` but not `StaticHDF5`, because the two cannot be loaded together
# (plan decision #3).
#
# Usage: julia --project=<hdf5-env> hdf5_crosscheck.jl <static-file> <hdf5-file> <output-file>
#
# `<static-file>` is a file written by the StaticHDF5 backend (this checkout) and
# `<hdf5-file>` the same mesh written by the HDF5.jl backend. The script writes
# four lines to `<output-file>`:
#   1. `<digest> <nodes>` of the tree HDF5.jl decodes from the StaticHDF5 file;
#   2. `<digest> <nodes>` of the tree HDF5.jl decodes from its own file;
#   3. `format=<value>` of the `" format"` root dataset of the StaticHDF5 file;
#   4. `hdf5-format=<value>` of the same dataset in the HDF5.jl file.
# Equal line 1/line 2 means the two writers produce files the HDF5.jl reader
# decodes identically; equal lines 3/4 mean both agree on the float format tag.
# `runtests.jl` additionally compares the digests against what the StaticHDF5
# reader sees.
#
# Sibling order is normalised (see `sort_siblings` in `tree_dump.jl`), so this is
# about node content and datatypes, not about link iteration order. The root-level
# `" hdf5version"` dataset is not part of the compared tree: `read_cgns_file`
# returns the `CGNSBase_t`, and the value is the libhdf5 version each environment
# resolved, not CGNS data.
using Bcube
using BcubeCGNS
using HDF5
using SHA

# `CGNS` is a submodule of `BcubeCGNS` and is not exported, so it is aliased here.
const CGNS = BcubeCGNS.CGNS

include(joinpath(@__DIR__, "tree_dump.jl"))

static_file, hdf5_file, output_file = ARGS

foreign = sort_siblings(CGNS.read_cgns_file(static_file))
own = sort_siblings(CGNS.read_cgns_file(hdf5_file))

# The `" format"` tag is a fixed-length (`C1`, 33 bytes) string dataset, so it is
# NUL-padded on disk; trim it for a readable line. It is read back rather than
# recomputed so this is an independent check of what the file actually says.
format_of(path) = h5open(path) do fid
    rstrip(String(UInt8.(read(fid, " format"))), '\0')
end

open(output_file, "w") do io
    println(io, bytes2hex(tree_digest(foreign)), " ", count_nodes(foreign))
    println(io, bytes2hex(tree_digest(own)), " ", count_nodes(own))
    println(io, "format=", format_of(static_file))
    println(io, "hdf5-format=", format_of(hdf5_file))
end
