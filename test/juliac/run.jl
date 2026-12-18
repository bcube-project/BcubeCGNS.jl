# JuliaC driver: compile a few read-only BcubeCGNS cases and compare the binary
# with the same script run by Julia (plan §6 J4, §9.1).
#
# JuliaC is installed in a throwaway project, so the test environment itself
# (`test/juliac/Project.toml`) keeps only what the case scripts need. The
# compiled binary bundles its own depot; the fixture path is passed as an
# argument so nothing environment-specific is baked into the executable.
#
# Everything runs serially (`JULIA_NUM_PRECOMPILE_TASKS=1`), one process at a
# time. `StaticHDF5` is the only HDF5 library loaded: the driver never imports
# `HDF5.jl`, and the compiled binary must not embed it (plan decision #3).
const SUITE = @__DIR__

# Representative cases (plan §9.1): plain quads, MIXED sections and a structured
# 2D zone. They cover the three decode paths without compiling the whole suite.
ALL_CASES = (
    "two_quads" => "two-quads.cgns",
    "mixed_quads_tris" => "mixed-quads-tris.cgns",
    "structured_2d" => "structured-2d.cgns",
)

# Iterating on one case is the common loop while fixing trim errors, so
# `BCUBECGNS_JULIAC_CASES=two_quads,mixed_quads_tris` restricts the run. Empty
# (the default, and what CI uses) keeps every case.
function selected_cases()
    select = strip(get(ENV, "BCUBECGNS_JULIAC_CASES", ""))
    isempty(select) && return ALL_CASES
    wanted = String.(split(select, ','))
    unknown = setdiff(wanted, first.(ALL_CASES))
    isempty(unknown) || error("Unknown JuliaC case(s): $(join(unknown, ", "))")
    return Tuple(case for case in ALL_CASES if first(case) in wanted)
end

"""
    canonical(output)

Split a process output into its exact lines. Blank lines are rejected because the
dump never emits any, so a formatting change is reported instead of ignored.
"""
function canonical(output)
    lines = String[]
    for line in eachline(IOBuffer(output))
        isempty(strip(line)) && error("Unexpected blank output line")
        push!(lines, line)
    end
    return lines
end

"""
    compare(reference, compiled)

Check that the binary printed exactly the lines Julia printed. Return the number
of matched lines; raise with the first differing line otherwise.
"""
function compare(reference, compiled)
    common = min(length(reference), length(compiled))
    for i in 1:common
        reference[i] == compiled[i] && continue
        error("line $i differs:\n  Julia:  $(reference[i])\n  JuliaC: $(compiled[i])")
    end
    length(reference) == length(compiled) || error(
        "Different line counts: Julia $(length(reference)), JuliaC $(length(compiled))",
    )
    return length(reference)
end

function @main(args::Vector{String})
    # JuliaC 0.3.12 targets the Julia 1.13 line; refuse other versions instead
    # of failing later inside the compiler.
    (VERSION.major == 1 && VERSION.minor == 13) ||
        error("Expected Julia 1.13.x, got $VERSION")
    ENV["JULIA_NUM_PRECOMPILE_TASKS"] = "1"
    # Drop any user load path: the comparison must only see this project.
    ENV["JULIA_LOAD_PATH"] = "@:@stdlib"

    julia = `$(Base.julia_cmd()) --startup-file=no`
    reference_julia = `$julia --project=$SUITE`
    run(`$reference_julia -e 'using Pkg; Pkg.instantiate()'`)

    mktempdir(; prefix = "bcubecgns-juliac-") do compiler_project
        compiler_julia = `$julia --project=$compiler_project`
        run(
            `$compiler_julia -e 'using Pkg; Pkg.add(PackageSpec(name="JuliaC", version=v"0.3.12"))'`,
        )

        for (case, fixture) in selected_cases()
            println("Checking $case")
            flush(stdout)
            script = joinpath(SUITE, "$case.jl")
            asset = abspath(joinpath(SUITE, "..", "assets", fixture))
            isfile(asset) || error("Missing fixture $asset")

            # Reference: the same script, same project, plain Julia.
            reference = canonical(read(`$reference_julia $script $asset`, String))

            compiled = mktempdir(compiler_project; prefix = "$case-") do work
                command = `$compiler_julia -e 'using JuliaC; JuliaC.main(ARGS)' --
                    --trim=safe --output-exe $case --bundle bundle --project $SUITE $script`
                run(Cmd(command; dir = work))

                # The bundle layout used by Bcube's `test/juliac/run.jl`.
                bundle = joinpath(work, "bundle")
                executable = joinpath(bundle, "bin", case)
                depot = joinpath(bundle, "share", "julia")
                canonical(
                    read(addenv(`$executable $asset`, "JULIA_DEPOT_PATH" => depot), String),
                )
            end

            count = compare(reference, compiled)
            println("$case: $count lines matched")
            flush(stdout)
        end
    end
    return 0
end
