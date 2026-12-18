# JuliaC driver: compile a few BcubeCGNS cases and compare the binary with the
# same script run by Julia (plan §6 J4 read cases, §6 J5 write case, §6 J7 append
# case).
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

# Write cases (J5): the script writes the CGNS file named by its only argument,
# reads it back and prints the same canonical dump. `run.jl` also decodes the
# reference and the compiled file with `compare_write.jl` (StaticHDF5 in a third
# process), so the on-disk layout is compared node by node.
ALL_WRITE_CASES = (("write_rectangle" => "rectangle.cgns"),)

# Append case (J7): the script writes iteration 1, reopens the same file in
# update mode (`collection_append = true`) to write iteration 2, then dumps both
# iterations. It is handled like a write case: each side writes its own file and
# `compare_write.jl` compares the two appended trees.
ALL_APPEND_CASES = (("append_rectangle" => "append_rectangle.cgns"),)

# Eclipps extraction case (J6): one compiled script, run on several fixtures and
# BC names. `extract_surf_from_eclipps` needs the BC name as a second argument,
# which is why these cases carry their own argument list.
const ECLIPPS_CASE = "extract_eclipps"
const ALL_ECLIPPS_CASES = (
    "naca12-eclipps-unstructured.cgns" => "WALL",
    "naca12-eclipps-structured.cgns" => "WALL1",
    "RG-15-eclipps-unstructured.cgns" => "AEROFOIL",
    "naca12-eclipps-unstructured-multielts.cgns" => "WALL",
)

# Iterating on one case is the common loop while fixing trim errors, so
# `BCUBECGNS_JULIAC_CASES=two_quads,mixed_quads_tris` restricts the run. Empty
# (the default, and what CI uses) keeps every case.
function selected_cases()
    select = strip(get(ENV, "BCUBECGNS_JULIAC_CASES", ""))
    isempty(select) && return ALL_CASES
    wanted = String.(split(select, ','))
    known = String[
        first(case) for case in (ALL_CASES..., ALL_WRITE_CASES..., ALL_APPEND_CASES...)
    ]
    push!(known, ECLIPPS_CASE)
    unknown = setdiff(wanted, known)
    isempty(unknown) || error("Unknown JuliaC case(s): $(join(unknown, ", "))")
    return Tuple(case for case in ALL_CASES if first(case) in wanted)
end

# Same selection rule for the write cases, so
# `BCUBECGNS_JULIAC_CASES=write_rectangle` skips the read cases.
function selected_write_cases()
    select = strip(get(ENV, "BCUBECGNS_JULIAC_CASES", ""))
    isempty(select) && return ALL_WRITE_CASES
    wanted = String.(split(select, ','))
    return Tuple(case for case in ALL_WRITE_CASES if first(case) in wanted)
end

# Same selection rule for the append cases
# (`BCUBECGNS_JULIAC_CASES=append_rectangle`).
function selected_append_cases()
    select = strip(get(ENV, "BCUBECGNS_JULIAC_CASES", ""))
    isempty(select) && return ALL_APPEND_CASES
    wanted = String.(split(select, ','))
    return Tuple(case for case in ALL_APPEND_CASES if first(case) in wanted)
end

# The Eclipps family is selected by its single case name; every fixture is then
# extracted by the same binary, so the compile cost is paid once.
function selected_eclipps_cases()
    select = strip(get(ENV, "BCUBECGNS_JULIAC_CASES", ""))
    isempty(select) && return Tuple(ALL_ECLIPPS_CASES)
    wanted = String.(split(select, ','))
    return ECLIPPS_CASE in wanted ? Tuple(ALL_ECLIPPS_CASES) : ()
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

"""
    with_compiled(f, case, script, compiler_julia, compiler_project)

Compile `script` with `--trim=safe` in a throwaway directory and call
`f(executable, depot)` with the bundled binary.

The binary gets its own depot (`bundle/share/julia`); no path is baked into the
executable, so the same compiled case can be run on any file. Compiling once and
calling `f` repeatedly is what lets the Eclipps family pay the compile cost once
for all its fixtures.
"""
function with_compiled(f, case, script, compiler_julia, compiler_project)
    return mktempdir(compiler_project; prefix = "$case-") do work
        command = `$compiler_julia -e 'using JuliaC; JuliaC.main(ARGS)' --
            --trim=safe --output-exe $case --bundle bundle --project $SUITE $script`
        run(Cmd(command; dir = work))

        # The bundle layout used by Bcube's `test/juliac/run.jl`.
        bundle = joinpath(work, "bundle")
        return f(joinpath(bundle, "bin", case), joinpath(bundle, "share", "julia"))
    end
end

"""
    run_binary(executable, depot, arguments)

Run the bundled binary with `arguments` and return its canonical output lines.
"""
function run_binary(executable, depot, arguments)
    command = addenv(`$executable $arguments`, "JULIA_DEPOT_PATH" => depot)
    return canonical(read(command, String))
end

"""
    compare_written_case(case, filename, reference_julia, compiler_julia, compiler_project)

Compile `case`, run it with Julia and with the binary, and compare what they wrote.

Each side writes its own `<filename>`, reads it back and dumps the values, so the
stdout lines are compared first. `compare_write.jl` then decodes both files node
by node in a third process (StaticHDF5, never HDF5.jl), which covers the on-disk
layout that the dump does not print (iterative metadata, datatypes, link order).
Shared by the write (J5) and append (J7) families.
"""
function compare_written_case(
    case,
    filename,
    reference_julia,
    compiler_julia,
    compiler_project,
)
    script = joinpath(SUITE, "$case.jl")
    compare_script = joinpath(SUITE, "compare_write.jl")

    mktempdir(; prefix = "bcubecgns-juliac-$case-") do work
        reference_file = joinpath(work, "julia-$filename")
        compiled_file = joinpath(work, "compiled-$filename")

        # Reference: writes its file, reads it back, dumps the values.
        reference = canonical(read(`$reference_julia $script $reference_file`, String))
        compiled = with_compiled(
            case,
            script,
            compiler_julia,
            compiler_project,
        ) do executable, depot
            run_binary(executable, depot, [compiled_file])
        end
        count = compare(reference, compiled)

        # Both files must decode to the same tree: same children, labels,
        # value types and values. Decoding happens in a third process, so
        # the check does not depend on the binary's own reader.
        for file in (reference_file, compiled_file)
            isfile(file) || error("Expected $file to be written")
        end
        summary =
            read(`$reference_julia $compare_script $reference_file $compiled_file`, String)
        print(summary)

        println("$case: $count lines matched, written CGNS identical on disk")
        flush(stdout)
        return nothing
    end
end

function @main(args::Vector{String})
    # JuliaC 0.3.12 targets the Julia 1.13 line; refuse other versions instead
    # of failing later inside the compiler.
    (VERSION.major == 1 && VERSION.minor == 13) ||
        error("Expected Julia 1.13.x, got $VERSION")
    ENV["JULIA_NUM_PRECOMPILE_TASKS"] = "1"
    # Drop any user load path: the comparison must only see this project. The
    # separator is platform specific: `@:@stdlib` is POSIX and fails on Windows,
    # where `using Pkg` cannot be found in the subprocesses.
    ENV["JULIA_LOAD_PATH"] = string("@", Sys.iswindows() ? ";" : ":", "@stdlib")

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
            compiled = with_compiled(
                case,
                script,
                compiler_julia,
                compiler_project,
            ) do executable, depot
                run_binary(executable, depot, [asset])
            end

            count = compare(reference, compiled)
            println("$case: $count lines matched")
            flush(stdout)
        end

        for (case, filename) in selected_write_cases()
            println("Checking $case")
            flush(stdout)
            compare_written_case(
                case,
                filename,
                reference_julia,
                compiler_julia,
                compiler_project,
            )
        end

        for (case, filename) in selected_append_cases()
            println("Checking $case")
            flush(stdout)
            compare_written_case(
                case,
                filename,
                reference_julia,
                compiler_julia,
                compiler_project,
            )
        end

        eclipps = selected_eclipps_cases()
        if !isempty(eclipps)
            println("Checking $ECLIPPS_CASE")
            flush(stdout)
            script = joinpath(SUITE, "$ECLIPPS_CASE.jl")

            # One binary for the whole family: `extract_surf_from_eclipps` picks
            # the fixture and the BC name at run time.
            with_compiled(
                ECLIPPS_CASE,
                script,
                compiler_julia,
                compiler_project,
            ) do executable, depot
                for (fixture, bcname) in eclipps
                    asset = abspath(joinpath(SUITE, "..", "assets", fixture))
                    isfile(asset) || error("Missing fixture $asset")
                    arguments = [asset, bcname]

                    # Reference: the same script, same project, plain Julia.
                    reference =
                        canonical(read(`$reference_julia $script $arguments`, String))
                    compiled = run_binary(executable, depot, arguments)

                    count = compare(reference, compiled)
                    println("$ECLIPPS_CASE ($fixture, $bcname): $count lines matched")
                    flush(stdout)
                end
            end
        end
    end
    return 0
end
