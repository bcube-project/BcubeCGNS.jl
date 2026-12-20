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
    result = BcubeCGNS.read_file_dim(
        HANDLER, "/mesh.cgns", Val(2); geometric_order = Val(1)
    )
    return Int32(Bcube.ncells(result.mesh))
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

The first integration fixture uses a two-dimensional, linear mesh.
The backend transfers fixed-length strings and the numeric array types used by
the CGNS reader, with ranks up to three. Test coverage for other files, element
types and higher-order meshes is pending.

## Integration smoke test

With the same Julia environment, run the following at the BcubeCGNS checkout
root. The smoke test checks the cell count of the native reader fixture.
Coordinates, connectivity and boundary tags still need end-to-end validation.

```sh
julia --project=/path/to/environment test/wasm/build.jl tmp/wasm
npm install --prefix test/wasm --no-save --no-package-lock h5wasm@0.10.3
node test/wasm/check.mjs tmp/wasm
```

The HDF5 bridge has opened and traversed `two-quads.cgns` in Chromium.
The full mesh check is currently blocked with the tested WasmCodegen checkout.
The module compiles, but execution raises
`typeof of a tuple whose concrete type the module does not have` before
returning the mesh.

A split probe verified that `BcubeCGNS.read_cgns_tree` returns the CGNS tree.
The failure occurs in `read_tree_dim` when constructing its final
`(; mesh, data, refState)` result. For this fixture, setting `spacedim = 2`
does not prevent the error. A separate result constructor specialized on
its argument types exposed an unresolved dynamic dispatch at the same site
during compilation.

A follow-up diagnostic specialized the result within each space-dimension
branch and fixed `data` and `refState` to `nothing` for `two-quads.cgns`.
That variant built a Bcube mesh with two cells in Node.js and Chromium. It
used the existing CGNS decoder and Bcube constructor. The restriction was
specific to the probe. The public reader still returns the complete result.
