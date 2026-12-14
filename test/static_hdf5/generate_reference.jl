# Regenerate the reference tree digests used by `test/static_hdf5/runtests.jl`.
#
# MUST run in the HDF5.jl environment (`test/Project.toml`), never alongside
# StaticHDF5: this process loads `BcubeCGNSHDF5Ext`. The digests become the
# committed baseline `test/static_hdf5/reference_trees.sha1`, so the StaticHDF5
# suite can check tree equality without HDF5.jl in its own process.
#
# The decoded ECLIPPS trees are tens of megabytes, so the reference stores a
# SHA-1 of the canonical rendering (node name, label, value type and value)
# plus the node count, not the rendering itself. `runtests.jl` recomputes the
# same digest with its own `tree_dump.jl` helpers.
#
# `read_cgns_file` returns the `CGNSBase_t`, so the informational root-level
# `" hdf5version"` dataset (whose value is the libhdf5 version, not CGNS data) is
# not part of the tree being compared.
#
# Usage (from the repository root), in the HDF5.jl environment:
#   julia --project=. test/static_hdf5/generate_reference.jl
using BcubeCGNS
using HDF5
using SHA

include(joinpath(@__DIR__, "tree_dump.jl"))

const ASSETS = joinpath(@__DIR__, "..", "assets")
const REFERENCE = joinpath(@__DIR__, "reference_trees.sha1")

lines = String[]
for name in sort(readdir(ASSETS))
    endswith(name, ".cgns") || continue
    # Sibling order is normalised: see `sort_siblings` in `tree_dump.jl`.
    tree = sort_siblings(BcubeCGNS.CGNS.read_cgns_file(joinpath(ASSETS, name)))
    digest = bytes2hex(tree_digest(tree))
    push!(lines, string(digest, " ", count_nodes(tree), " ", name))
    println(name, " ", digest, " nodes=", count_nodes(tree))
end
write(REFERENCE, join(lines, "\n") * "\n")
println("wrote ", relpath(REFERENCE, dirname(@__DIR__)))
