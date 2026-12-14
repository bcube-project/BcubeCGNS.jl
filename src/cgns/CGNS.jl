module CGNS

using Bcube

# Backend contract: file primitives shared by every HDF5/JLD2 backend.
# The concrete methods are provided by the package extensions, so this module
# does not import any HDF5/JLD2 library and stays trimmable with JuliaC.
include(joinpath(@__DIR__, "Backend.jl"))

include(joinpath(@__DIR__, "utils.jl"))
include(joinpath(@__DIR__, "tree.jl"))
include(joinpath(@__DIR__, "searching.jl"))
include(joinpath(@__DIR__, "io.jl"))
end
