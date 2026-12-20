using Bcube, BcubeCGNS, WasmCodegen

const HANDLER = Base.get_extension(BcubeCGNS, :BcubeCGNSWasmExt).WASM_HDF5_HANDLER

function check_mesh()
    mesh =
        BcubeCGNS.read_file_dim(HANDLER, "/mesh.cgns", Val(2); geometric_order = Val(1)).mesh
    Bcube.nnodes(mesh) == 6 && Bcube.ncells(mesh) == 2 || return Int32(1)
    points = ((0.0, 0.0), (1.0, 0.0), (3.0, 0.0), (0.0, 2.0), (1.0, 2.0), (3.0, 2.0))
    for (node, point) in zip(Bcube.get_nodes(mesh), points)
        Tuple(Bcube.get_coords(node)) == point || return Int32(2)
    end
    c2n = Bcube.connectivities_indices(mesh, :c2n)
    for (cell, nodes) in enumerate(((1, 2, 5, 4), (2, 3, 6, 5)))
        length(c2n[cell]) == length(nodes) || return Int32(3)
        all(index -> c2n[cell][index] == nodes[index], eachindex(nodes)) || return Int32(3)
    end
    f2n = Bcube.connectivities_indices(mesh, :f2n)
    face = only(Bcube.boundary_faces(mesh, "Left"))
    a, b = f2n[face]
    minmax(a, b) == (1, 4) || return Int32(4)
    return Int32(0)
end

config = WasmCodegen.Config(; import_libraries = ["cgns_hdf5"], progress = true)
compiled = WasmCodegen.compile([(check_mesh, ())]; config)
output = only(ARGS)
mkpath(output)
write(joinpath(output, "check_mesh.wasm"), compiled.bytes)
cp(WasmCodegen.JS_HOST, joinpath(output, "julia.mjs"); force = true)
