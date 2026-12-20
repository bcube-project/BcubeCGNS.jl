using Bcube, BcubeCGNS, WasmCodegen

const HANDLER = Base.get_extension(BcubeCGNS, :BcubeCGNSWasmExt).WASM_HDF5_HANDLER

function check_mesh()
    mesh =
        BcubeCGNS.read_file_dim(HANDLER, "/mesh.cgns", Val(2); geometric_order = Val(1)).mesh
    return Int32(Bcube.ncells(mesh))
end

config = WasmCodegen.Config(; import_libraries = ["cgns_hdf5"], progress = true)
compiled = WasmCodegen.compile([(check_mesh, ())]; config)
output = only(ARGS)
mkpath(output)
write(joinpath(output, "check_mesh.wasm"), compiled.bytes)
cp(WasmCodegen.JS_HOST, joinpath(output, "julia.mjs"); force = true)
