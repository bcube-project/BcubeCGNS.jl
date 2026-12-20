# Compiling BcubeCGNS with JuliaC

Use Julia 1.13, JuliaC 0.3.12 and StaticHDF5. Load `Bcube`, `BcubeCGNS`
and `StaticHDF5` in the program's environment. Use one HDF5 backend per process.

## Compile a program using CGNS I/O

Use an `@main` entry point and pass the backend handler explicitly. The
following program reads a 2D CGNS mesh with linear elements and prints its
cell count.

```julia
using Bcube, BcubeCGNS, StaticHDF5

const CGNS_HANDLER = Bcube._filename_to_handler(Val(:cgns))

function @main(args)
    result = BcubeCGNS.read_file_dim(
        CGNS_HANDLER, only(args), Val(2); geometric_order = Val(1)
    )
    println(ncells(result.mesh))
    return 0
end
```

Run JuliaC from an environment containing JuliaC and point `--project` at
the environment containing the program's dependencies.

```sh
julia --project=/path/to/compiler -e 'using JuliaC; JuliaC.main(ARGS)' -- \
    --trim=safe --output-exe read-cgns --bundle bundle --project /path/to/project read-cgns.jl
JULIA_DEPOT_PATH="$PWD/bundle/share/julia" ./bundle/bin/read-cgns mesh.cgns
```

Pass a stored timestep when reading iterative files. For compiled Eclipps
extraction, use `BcubeCGNS.extract_surf_from_eclipps_dim` with the zone's
topological dimension. See the [API reference](api.md) for the corresponding
signatures.
