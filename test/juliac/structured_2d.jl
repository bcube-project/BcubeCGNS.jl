# JuliaC case: structured 2D zone (`structured-2d.cgns`). Detects regressions in
# the structured-to-unstructured connectivity generation and in the PointRange
# boundary decoding, which the trimmed binary must reproduce.
include("cases.jl")

function @main(args::Vector{String})
    return main_case(args)
end
