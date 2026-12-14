module BcubeCGNSJLD2Ext

# JLD2.jl backend for BcubeCGNS.
#
# JLD2 stores the CGNS tree as a native JLD2 file (not HDF5), so this backend
# does not implement the HDF5 path contract; it decodes/encodes a JLD2 tree
# directly. Reading is functional; writing remains a stub (`error("not
# implemented yet")`, plan decision #6). This extension is the only place where
# `JLD2.jl` is imported.

using Bcube
using BcubeCGNS
using JLD2

const CGNS = BcubeCGNS.CGNS

import BcubeCGNS: cgns_entity_to_bcube_entity

include(joinpath(@__DIR__, "BcubeCGNSJLD2Ext", "jld2_common.jl"))
include(joinpath(@__DIR__, "BcubeCGNSJLD2Ext", "jld2_read.jl"))
include(joinpath(@__DIR__, "BcubeCGNSJLD2Ext", "jld2_write.jl"))

end
