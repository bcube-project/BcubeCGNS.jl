module BcubeCGNSStaticHDF5Ext

# StaticHDF5.jl backend for BcubeCGNS.
#
# This extension is the only place where `StaticHDF5.jl` is imported. It
# declares the `StaticHDF5IoHandler` backend handler and implements the backend
# contract declared in `BcubeCGNS.CGNS.Backend` (`open_cgns_file`,
# `read_cgns_attribute`, `write_cgns_dataset`, ...) on top of the low-level
# `StaticHDF5.API` C wrappers, because `StaticHDF5.jl` exposes no high-level
# attribute / fixed-string / link-order API yet (plan §3.1, §10).
#
# All contract methods dispatch on `::StaticHDF5IoHandler`, so they live in
# this extension (no type piracy). The core never names this handler type: it is
# registered with Bcube through `Bcube._filename_to_handler`.
#
# `HDF5` and `StaticHDF5` both bind `libhdf5`; loading both in one process is
# rejected at load time to avoid double `H5close` and incompatible handles.
# Consequence: this backend can never be tested in the same Julia process as
# `HDF5.jl` (see `test/static_hdf5/`).

using Bcube
using BcubeCGNS
using StaticHDF5

const CGNS = BcubeCGNS.CGNS

include(joinpath(@__DIR__, "BcubeCGNSStaticHDF5Ext", "static_hdf5_ext.jl"))

end
