# JuliaC case (plan §6 J7): write iteration 1 through the StaticHDF5 backend, then
# append iteration 2 by reopening the same file in update mode
# (`collection_append = true`), read both iterations back and print the same
# canonical dump as the other cases. `run.jl` additionally compares the reference
# and the compiled file with `compare_write.jl`, so the appended on-disk layout
# (rewritten iterative metadata and both `FlowSolution`s) is checked node by node.
#
# The call is handler-first for the same reason as `write_rectangle.jl`: the `Val`
# built by `Bcube.write_file(filepath, ...)` from a runtime `Symbol` is an
# unresolved call under `--trim=safe` (plan §11.8).
include(joinpath(@__DIR__, "cases.jl"))

function @main(args::Vector{String})
    length(args) == 1 || error("usage: append_rectangle <output.cgns>")
    path = args[1]

    mesh = Bcube.rectangle_mesh(3, 2)
    U = Bcube.TrialFESpace(Bcube.FunctionSpace(Bcube.Lagrange(), 1), mesh)
    # Same field as `test/test_write.jl`: values 1..ndofs on the P1 space, so
    # iteration 1 stores [1.0, 2.0, 5.0, 3.0, 4.0, 6.0] and iteration 2 twice that.
    u1 = Bcube.FEFunction(U, 1.0 * collect(1:Bcube.get_ndofs(U)))
    u2 = Bcube.FEFunction(U, 2.0 * collect(1:Bcube.get_ndofs(U)))

    Bcube.write_file(HANDLER, path, mesh, U, Dict("Temperature" => u1), 1, 0.5)
    Bcube.write_file(
        HANDLER,
        path,
        mesh,
        U,
        Dict("Temperature" => u2),
        2,
        1.0;
        collection_append = true,
    )

    # Both iterations must be selectable by the timestep pointers written by the
    # append path.
    dump_case(path; timestep = 1)
    dump_case(path; timestep = 2)
    return 0
end
