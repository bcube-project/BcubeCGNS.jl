# JuliaC case (plan §6 J6): extract one named Eclipps BC from a single-zone CGNS
# file through the StaticHDF5 backend and print the canonical surface dump.
#
# The call is handler-first and dimension-typed:
# `extract_surf_from_eclipps_dim(handler, path, bcname, Val(3))`. The public
# `extract_surf_from_eclipps(filepath, bcname)` builds a `Val` from a runtime
# `Symbol` (`Bcube._filename_to_handler`), which `--trim=safe` refuses (plan
# §11.8), and its runtime zone-dimension branch leaves the patch mesh abstract
# (§11.16). The BC name stays a runtime `String`: the extraction selects it by
# node name in the decoded tree.
include(joinpath(@__DIR__, "cases.jl"))

"""
    dump_eclipps(mesh, data, refState)

Print the canonical dump of an Eclipps extraction.

The mesh and the field payload go through the shared `dump_mesh`, so the patch
is compared with the same text as a whole-file read. `refState` only reports
whether reference quantities are present: it is a heterogeneous dictionary
built by the recursive parser, and printing its values (or even its length,
which is a different method per union member) would reintroduce the dynamic
dispatch this case exists to check.

The three fields are passed separately instead of the returned NamedTuple: the
patch mesh is a `Union` over the zone space dimension (2D or 3D coordinates),
and JuliaC cannot verify a call whose argument type embeds that union.
"""
function dump_eclipps(mesh, data, refState)
    dump_mesh(mesh, data)
    report("refstate present", (isnothing(refState) ? 0 : 1,))
    return nothing
end

function @main(args::Vector{String})
    length(args) == 2 || error("usage: extract_eclipps <fixture.cgns> <bcname>")
    # The four ECLIPPS fixtures are 3D zones and store linear surface cells
    # (Tri3/Quad4). Declaring both the zone dimension and the patch order is what
    # keeps the returned patch mesh concrete: the zone dimension would otherwise
    # be a runtime branch over 1D/2D patches (`--trim=safe`, plan §6 J6).
    result = BcubeCGNS.extract_surf_from_eclipps_dim(
        HANDLER,
        args[1],
        args[2],
        Val(3);
        geometric_order = Val(1),
    )
    dump_eclipps(result.mesh, result.data, result.refState)
    return 0
end
