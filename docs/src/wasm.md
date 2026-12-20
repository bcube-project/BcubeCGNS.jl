# Reading CGNS in WebAssembly

The experimental `BcubeCGNSWasmExt` backend uses [h5wasm](https://github.com/usnistgov/h5wasm)
for HDF5 I/O. It handles read-only files. BcubeCGNS decodes the CGNS tree and
calls Bcube to construct the mesh.

Load BcubeCGNS and WasmCodegen in the build environment and select the handler
explicitly. The extension leaves the native filename handlers available.

```julia
using Bcube, BcubeCGNS, WasmCodegen

const HANDLER = Base.get_extension(BcubeCGNS, :BcubeCGNSWasmExt).WASM_HDF5_HANDLER

function cell_count()
    mesh = Bcube.read_mesh(
        HANDLER, "/mesh.cgns", Val(2); geometric_order = Val(1)
    )
    return Int32(Bcube.ncells(mesh))
end

config = WasmCodegen.Config(import_libraries = ["cgns_hdf5"])
compiled = WasmCodegen.compile([(cell_count, ())]; config)
```

Serve the compiled module, WasmCodegen's `julia.mjs`, and the backend's
`ext/BcubeCGNSWasmExt/host.mjs` as JavaScript modules. In the browser, stage the
selected file in h5wasm's in-memory filesystem before calling the Julia export.
Pass `host => ({ cgns_hdf5: createHdf5Imports(hdf5, host) })` as the
`imports` option to WasmCodegen's JavaScript `instantiate` helper. Remove the
staged file after each call.

The backend transfers fixed-length strings and the numeric array types used by
the CGNS reader, with ranks up to three. The browser demo targets single-zone
files with topological dimension 2 and linear elements.

## Integration smoke test

Run this from the BcubeCGNS checkout root with a Julia environment that contains
the packages above. The test compares the fixture's coordinates, connectivity
and Left boundary with the expectations in the native reader suite.

```sh
julia --project=/path/to/environment test/wasm/build.jl tmp/wasm
npm install --prefix test/wasm --no-save --no-package-lock h5wasm@0.10.3
node test/wasm/check.mjs tmp/wasm
```

With Node.js 24, pass `--experimental-wasm-exnref` to Node.

`Bcube.read_mesh(handler, filepath, Val(D))` returns the Bcube mesh directly. The full `read_file_dim` result
still triggers a WasmCodegen limit for this fixture when constructing
`(; mesh, data, refState)`. The native API remains available for applications
that require the additional fields.
