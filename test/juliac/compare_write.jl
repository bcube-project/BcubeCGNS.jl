# Compare the CGNS files written by Julia and by the trimmed binary (plan §6 J5).
#
# Both files come from the same encode path, so the StaticHDF5 decode must give
# identical trees: same node names, labels, value types and values. The dump
# helpers are the backend-independent ones used to compare StaticHDF5 against
# HDF5.jl (`test/static_hdf5/tree_dump.jl`), reused here so the write path is
# checked on disk and not only through the printed values.
#
# Run in the JuliaC test environment (StaticHDF5 only, never HDF5.jl):
#   julia --project=test/juliac compare_write.jl <julia.cgns> <compiled.cgns>
using BcubeCGNS
using StaticHDF5

include(joinpath(@__DIR__, "..", "static_hdf5", "tree_dump.jl"))

length(ARGS) == 2 || error("usage: compare_write <julia.cgns> <compiled.cgns>")
trees = map(ARGS) do path
    isfile(path) || error("Missing file $path")
    sort_siblings(BcubeCGNS.CGNS.read_cgns_file(path))
end
renderings = map(canonical_lines, trees)
for (path, rendering) in zip(ARGS, renderings)
    println(basename(path), ": ", length(rendering), " lines")
end
renderings[1] == renderings[2] || error("Written files decode to different trees")
println("written trees match")
