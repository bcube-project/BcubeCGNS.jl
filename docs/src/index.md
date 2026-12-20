# BcubeCGNS

BcubeCGNS implements Bcube's file I/O interface for single-zone CGNS files.
Load `HDF5` for Julia programs or use `StaticHDF5` for the
[JuliaC workflow](juliac.md). Each process loads one HDF5 backend.

## Quick start

In a Julia environment with `Bcube`, `BcubeCGNS`, and `HDF5` installed, write
a mesh and a nodal field, then read them back.

```@example quickstart
using Bcube, BcubeCGNS, HDF5

mesh = rectangle_mesh(3, 2)
space = TrialFESpace(FunctionSpace(:Lagrange, 1), mesh)
temperature = FEFunction(space)
projection_l2!(temperature, PhysicalFunction(x -> x[1]), Measure(CellDomain(mesh), 2))

mktempdir() do directory
    path = joinpath(directory, "rectangle.cgns")
    write_file(path, mesh, Dict("Temperature" => temperature), 1)
    result = read_file(path; timestep = 1, varnames = "*")
    (cells = ncells(result.mesh), fields = sort!(collect(keys(result.data))))
end
```

See [reader support](reader-coverage.md) for supported zones, solutions, and
timestep selection. The [API reference](api.md) includes the explicit
handler methods and typed entry points for compiled programs.
