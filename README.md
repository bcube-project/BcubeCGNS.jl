# BcubeCGNS.jl

[![Documentation](https://img.shields.io/badge/docs-BcubeCGNS-blue.svg)](docs/src/index.md)

Implementation of [`Bcube`](https://github.com/bcube-project/Bcube.jl) IO interface for CGNS format. Checkout the relative `Bcube` [documentation](https://bcube-project.github.io/Bcube.jl/stable/api/io/io_interface/) for more infos.

## Basic usage
```julia
using Bcube
using BcubeCGNS
using HDF5

mesh = rectangle_mesh(10, 20)
U = TrialFESpace(FunctionSpace(:Lagrange, 1), mesh)
u = FEFunction(U)
projection_l2!(u, PhysicalFunction(x -> sum(x)), Measure(CellDomain(mesh), 2))

write_file("output.cgns", mesh, Dict("u" => u, "grad_u" => ∇(u)))

result = read_file("output.cgns"; varnames = "*")
mesh = result.mesh
data = result.data # Dict of variable name (String) to MeshData
```

Install and load `HDF5` to activate the HDF5.jl backend. For a program
compiled with JuliaC, load `StaticHDF5` and follow the
[JuliaC guide](docs/src/juliac.md). Each process can load one HDF5 backend.

## Limitations

Not all CGNS representations are implemented.
Reading NGON, NFACE (polyhedral), or MIXED elements has been implemented with AI assistance and has not been extensively validated yet. Use it with caution.
See the [reader support and limitations](docs/src/reader-coverage.md).

## Development instructions

To run the tests, `git lfs` must be present on your system, and you must `fetch` the concerned files:
```bash
git checkout foo
git lfs install
git lfs pull
```

## Documentation

Build the Documenter site with Julia 1.13 from the repository root.

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
```

Open `docs/build/index.html` to browse the manual and API reference.
