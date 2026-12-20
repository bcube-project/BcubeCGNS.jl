using Test
using Bcube, BcubeCGNS, BcubeVTK
# Load the HDF5 backend explicitly: BcubeCGNS no longer depends on HDF5, so the
# `BcubeCGNSHDF5Ext` extension is triggered by `using HDF5` here. The literal
# ECLIPPS fixture helper also serializes directly with `HDF5.h5open`.
using HDF5
using SHA
using DelimitedFiles

"""
    custom_include(path)

Include a test file and print its progress.
"""
function custom_include(path)
    filename = split(path, "/")[end]
    print("Running test file " * filename * "...")
    include(path)
    println("done.")
end

# Assets
const assets_path = joinpath(@__DIR__, "assets")

# This dir will be removed at the end of the tests
tempdir = mktempdir()

# Reading sha1 checksums.
#
# The sha1 of the VTU files produced by the "Read" tests depends on the Julia
# version: e.g. Julia 1.12 and Julia 1.13 (current CI target)
# produce different bytes through the WriteVTK/BcubeVTK writing chain, with
# the same inputs (this has been checked on the same machine, only switching
# the Julia version). The checksum file corresponding to the Julia version
# running the tests is therefore selected:
#   - checksums-1.12.sha1 : retained reference for Julia 1.12
#   - checksums-1.13.sha1 : reference for Julia 1.13 (current CI target)
version = "$(VERSION.major).$(VERSION.minor)"
filename = "checksums-$(version)"
filepath = joinpath(@__DIR__, "$(filename).sha1")
if !isfile(filepath)
    error(
        "No sha1 checksum file for Julia $(version): expected \"$(filename).sha1\" " *
        "in the test directory. Use a supported Julia runtime, or compare actual " *
        "VTU content against an accepted baseline before recording new references.",
    )
end
f = readdlm(filepath, String)
fname2sum = Dict(r[2] => r[1] for r in eachrow(f))

@testset "BcubeGmsh.jl" begin
    custom_include("./test_read.jl")
    custom_include("./test_searching.jl")
    custom_include("./test_reader_semantics.jl")
    custom_include("./test_reader_structured.jl")
    custom_include("./test_reader_mixed.jl")
    custom_include("./test_reader_timestep.jl")
    custom_include("./test_reader_poly.jl")
    custom_include("./test_reader_eclipps.jl")
    custom_include("./test_write.jl")
    custom_include("./test_cgns_mesh.jl")
end
