# JuliaC case (plan §6 J5): write a mesh and one field through the StaticHDF5
# backend, then read the file back and print the same canonical dump as the read
# cases. `run.jl` additionally compares the reference and the compiled file with
# `compare_write.jl`, so the on-disk layout is checked node by node and not only
# through stdout.
#
# The call is handler-first: `Bcube.write_file(filepath, ...)` builds a `Val`
# from a runtime `Symbol` (`_filename_to_handler`), which `--trim=safe` refuses
# (plan §11.8).
include(joinpath(@__DIR__, "cases.jl"))

function @main(args::Vector{String})
    length(args) == 1 || error("usage: write_rectangle <output.cgns>")
    path = args[1]

    mesh = Bcube.rectangle_mesh(3, 2)
    U = Bcube.TrialFESpace(Bcube.FunctionSpace(Bcube.Lagrange(), 1), mesh)
    # Same field as `test/test_write.jl`: values 1..ndofs on the P1 space, so the
    # written values are [1.0, 2.0, 5.0, 3.0, 4.0, 6.0] in mesh node order.
    u = Bcube.FEFunction(U, 1.0 * collect(1:Bcube.get_ndofs(U)))
    Bcube.write_file(HANDLER, path, mesh, U, Dict("Temperature" => u), 1)

    dump_case(path; timestep = 1)
    return 0
end
