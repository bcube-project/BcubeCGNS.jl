# JuliaC case: MIXED sections with quads, triangles and boundary bars
# (`mixed-quads-tris.cgns`). Detects regressions in the MIXED offset handling
# and in the original-ID cell ordering, which the trimmed binary must reproduce.
include("cases.jl")

function @main(args::Vector{String})
    return main_case(args)
end
