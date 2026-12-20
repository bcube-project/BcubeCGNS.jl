# Canonical dump shared by every JuliaC case script.
#
# Why text: the compiled binary runs in its own process, so `run.jl` can only
# compare what crosses stdout. Each case prints exactly the values that a reader
# regression would change: counts, coordinates, cell types, connectivity,
# absolute indices, boundary groups and the full field payload. Both code paths
# (Julia interpreter and trimmed binary) execute this same file, so the two
# outputs are comparable line by line.
#
# `using StaticHDF5` is what loads `BcubeCGNSStaticHDF5Ext`. It must stay in the
# compiled entry script (directly or through this include), otherwise the
# extension is not bundled and `read_file` finds no handler (plan §3.3).
using Bcube
using BcubeCGNS
using StaticHDF5

include(joinpath(@__DIR__, "report.jl"))

# The backend handler is resolved once from the extension registration rather
# than from the file extension: `Bcube._filename_to_handler(::String)` builds a
# `Val` from a runtime `Symbol`, which is an unresolved call under
# `--trim=safe`. The compiled binary has a single backend by construction.
const HANDLER = Bcube._filename_to_handler(Val(:cgns))

# The three J4 fixtures are single-zone 2D meshes, so the dimension is a
# constant here. `read_file_dim` *checks* it instead of branching on it, which
# keeps the decoded `Mesh` type concrete (plan §6 J4 step 4).
const DIM = Val(2)

# `nameof.(typeof.(cells))` cannot be resolved by JuliaC: `cells` has a `Union`
# element type, and broadcasting `nameof` over it is a dynamic call
# (`nameof(::UnionAll)`). One method per entity type keeps every call concrete.
entity_type_name(::Bcube.Node_t) = "Node_t"
entity_type_name(::Bcube.Bar2_t) = "Bar2_t"
entity_type_name(::Bcube.Bar3_t) = "Bar3_t"
entity_type_name(::Bcube.Tri3_t) = "Tri3_t"
entity_type_name(::Bcube.Tri6_t) = "Tri6_t"
entity_type_name(::Bcube.Tri9_t) = "Tri9_t"
entity_type_name(::Bcube.Tri10_t) = "Tri10_t"
entity_type_name(::Bcube.Quad4_t) = "Quad4_t"
entity_type_name(::Bcube.Quad8_t) = "Quad8_t"
entity_type_name(::Bcube.Quad9_t) = "Quad9_t"
entity_type_name(::Bcube.Tetra4_t) = "Tetra4_t"
entity_type_name(::Bcube.Tetra10_t) = "Tetra10_t"
entity_type_name(::Bcube.Pyra5_t) = "Pyra5_t"
entity_type_name(::Bcube.Penta6_t) = "Penta6_t"
entity_type_name(::Bcube.Hexa8_t) = "Hexa8_t"

"""
    dump_mesh(mesh, data)

Print the canonical dump of one decoded mesh and its field payload.

Shared by `dump_case` (whole-file reads) and the Eclipps case (a surface patch
extracted from a 3D zone, plan §6 J6), so both families are compared with the
same text on the Julia and JuliaC sides. `data` may be `nothing` for a mesh-only
read.

Boundary groups are listed in Bcube's order (names sorted when the mesh is
built), so the dump also pins the J3 naming/order decision. Names are read
position by position: `Bcube.boundary_names(mesh)` converts a tuple of runtime
length and is not trimmable (plan §11.8).
"""
function dump_mesh(mesh, data)
    c2n = Bcube.connectivities_indices(mesh, :c2n)

    report("ncells", (ncells(mesh),))
    report("nnodes", (nnodes(mesh),))
    report("nboundaries", (Bcube.nboundaries(mesh),))

    for (i, node) in enumerate(Bcube.get_nodes(mesh))
        report("node $i", Bcube.get_coords(node))
    end
    report("celltypes", [entity_type_name(cell) for cell in Bcube.cells(mesh)])

    for i in 1:ncells(mesh)
        report("cell $i", c2n[i])
    end
    report("absolute node indices", Bcube.get_absolute_node_indices(mesh))
    report("absolute cell indices", Bcube.get_absolute_cell_indices(mesh))

    for i in 1:Bcube.nboundaries(mesh)
        name = String(mesh.bc_names[i])
        report("boundary $i name", (name,))
        report("boundary $i nodes", Bcube.boundary_nodes(mesh, i))
        report("boundary $i faces", Bcube.boundary_faces(mesh, i))
    end

    isnothing(data) && return nothing

    # `data` is a `Dict`; sort everything so the output is deterministic
    # and does not depend on hash iteration order.
    for solution in sort!(collect(keys(data)))
        report("solution $solution", ())
        for variable in sort!(collect(keys(data[solution])))
            values = Bcube.get_values(data[solution][variable])
            report("$solution/$variable", values)
        end
    end
    return nothing
end

"""
    dump_case(filepath; timestep = nothing)

Read one single-zone CGNS file through the StaticHDF5 backend and print the
canonical dump described above. `timestep` is forwarded to `read_file_dim`; the
write case needs it because writing iteration 1 makes the file time-dependent.
"""
function dump_case(filepath; timestep = nothing)
    result = BcubeCGNS.read_file_dim(
        HANDLER,
        filepath,
        DIM;
        geometric_order = Val(1),
        varnames = "*",
        timestep = timestep,
    )
    dump_mesh(result.mesh, result.data)
    return nothing
end

"""
    main_case(args)

Entry point shared by the case scripts: the single argument is the fixture path
passed by `run.jl`, so no path is baked into the compiled binary.
"""
function main_case(args)
    length(args) == 1 || error("usage: <case script> <fixture.cgns>")
    dump_case(args[1])
    return 0
end
