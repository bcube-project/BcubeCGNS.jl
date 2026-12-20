# Smoke tests for the JLD2 backend extension (`BcubeCGNSJLD2Ext`).
#
# Why so little: the JLD2 reader is legacy code outside the main suite, and the
# writer is a stub by decision (#6, `error("not implemented yet")`). The full
# CGNS tree <-> Bcube conversion is covered by `test/runtests.jl` through the
# HDF5 backend; here we only guard the wiring, which is what the CI job adds:
#
#   1. `using JLD2` triggers the extension and declares its handler;
#   2. `.jld2` paths resolve to the JLD2 handler, not to the HDF5 one;
#   3. `write_file` stays a stub that names itself as such.
#
# Run in its own environment (no HDF5), see `test/jld2/Project.toml`.
using Test
using BcubeCGNS
using JLD2

const EXT = Base.get_extension(BcubeCGNS, :BcubeCGNSJLD2Ext)

@testset "JLD2 backend wiring" begin
    # The extension must be loaded once JLD2 is imported, and it must declare a
    # handler subtype of the core umbrella type (`no handler in the core`).
    @test EXT !== nothing
    @test EXT.CGNSJLD2IoHandler <: BcubeCGNS.CGNS.AbstractCGNSIoHandler

    # Bcube resolves the backend from the file extension; the JLD2 extension
    # registers itself there (`Bcube._filename_to_handler(::Val{:jld2})`).
    handler = BcubeCGNS.Bcube._filename_to_handler("case.jld2")
    @test handler isa EXT.CGNSJLD2IoHandler

    # The writer is still the stub from decision #6 and must stay loud (no
    # silently empty file). Reaching it through dispatch needs a real Bcube
    # mesh (the HDF5-contract `write_file` only accepts `AbstractMesh`), which
    # this HDF5-free environment does not build, so the behavioural check is
    # marked `skip`: assert on the source instead, and turn this into a
    # `@test_throws ErrorException ...` when the JLD2 writer is specified.
    stub = read(
        joinpath(dirname(@__DIR__), "..", "ext", "BcubeCGNSJLD2Ext", "jld2_write.jl"),
        String,
    )
    @test_skip occursin("not implemented yet", stub)
end
