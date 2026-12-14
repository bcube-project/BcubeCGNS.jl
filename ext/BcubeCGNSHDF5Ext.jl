module BcubeCGNSHDF5Ext

# HDF5.jl backend for BcubeCGNS.
#
# This extension is the only place where `HDF5.jl` is imported. It declares the
# `HDF5IoHandler` backend handler and implements the backend contract declared
# in `BcubeCGNS.CGNS.Backend` (`open_cgns_file`, `read_cgns_attribute`,
# `write_cgns_dataset`, ...) on top of the exact HDF5.jl calls previously used
# inline by BcubeCGNS, so on-disk output is unchanged.
#
# All contract methods dispatch on `::HDF5IoHandler`, so they live in this
# extension (no type piracy). The core never names this handler type: it is
# registered with Bcube through `Bcube._filename_to_handler`, which resolves
# `.cgns`/`.h5`/`.hdf` files to `HDF5_HANDLER`.
#
# `HDF5` and `StaticHDF5` both bind `libhdf5`; loading both in one process is
# rejected at load time to avoid double `H5close` and incompatible handles.

using Bcube
using BcubeCGNS
using HDF5

const CGNS = BcubeCGNS.CGNS

include(joinpath(@__DIR__, "BcubeCGNSHDF5Ext", "hdf5_ext.jl"))

end
