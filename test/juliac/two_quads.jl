# JuliaC case: plain quads, node- and cell-centered fields, one boundary
# (`two-quads.cgns`, see `test/assets/README.md`). Detects regressions in the
# basic unstructured decode path.
include("cases.jl")

function @main(args::Vector{String})
    return main_case(args)
end
