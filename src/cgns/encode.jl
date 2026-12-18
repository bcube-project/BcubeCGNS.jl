"""
CGNS encoding: `Bcube` mesh/data -> on-disk CGNS tree.

This file holds all the structural CGNS knowledge needed to *write* a
single-zone CGNS file (base, zone, grid coordinates, elements, boundary
conditions, flow solutions, iterative data). It never imports a concrete HDF5
library: every on-disk access goes through the backend contract declared in
`Backend.jl` (`create_cgns_group`, `write_cgns_dataset`, `write_cgns_attribute`,
`delete_cgns_dataset` and, for append, the read primitives).

Keeping the encoding here (rather than in the extension) means the exact same
CGNS layout is produced by every backend, which is what lets a single VTK
checksum reference cover the HDF5 and StaticHDF5 writers alike.
"""

"""
    Bcube.write_file(
        ::AbstractCGNSIoHandler,
        basename,
        mesh,
        U_export,
        data = nothing,
        it = -1,
        time = 0.0;
        collection_append = false,
        verbose = false,
        update_mesh = false,
        skip_iterative_data = false,
        kwargs...,
    )

Write `mesh` and optional solution data to a single-zone CGNS/HDF5 file.

With `collection_append = false` (default) the file is created from scratch
with link creation order tracked. With `collection_append = true` the existing
file is opened for update and the solution for iteration `it` is appended.
Unsupported FESpaces and mesh updates are rejected. Extra keywords are ignored.
"""
function Bcube.write_file(
    handler::AbstractCGNSIoHandler,
    basename::String,
    mesh::Bcube.AbstractMesh,
    U_export::Bcube.AbstractFESpace,
    data = nothing,
    it::Integer = -1,
    time::Real = 0.0;
    collection_append = false,
    verbose = false,
    update_mesh = false,
    skip_iterative_data = false,
    kwargs...,
)
    @assert is_fespace_supported(U_export) "Export FESpace not supported yet"

    handle = if collection_append
        open_cgns_file(handler, basename; mode = :rw)
    else
        create_cgns_file(handler, basename; track_order = true)
    end
    try
        if collection_append
            append_to_cgns_file(
                handler,
                handle,
                mesh,
                data,
                U_export,
                it,
                time;
                verbose,
                update_mesh,
                skip_iterative_data,
            )
        else
            create_cgns_file(
                handler,
                handle,
                mesh,
                data,
                U_export,
                it,
                time;
                verbose,
                skip_iterative_data,
            )
        end
    finally
        close_cgns_file(handler, handle)
    end
    return nothing
end

"""
    cgns_member_name(path::AbstractString)

Return the final component of a CGNS path (used as the node name).
"""
cgns_member_name(path::AbstractString) = String(last(split(path, '/')))

"""
    verbose_print(message)

Print one progress line of the writer.

`print(Core.stdout, ...)` rather than `println(message)`: the one-argument
`println` reaches `print(::IO, ::String, ::String)` through the `stdout` global,
whose binding JuliaC cannot resolve under `--trim=safe` (same reason as
`test/juliac/report.jl`). Call sites keep the `verbose && ` guard, so the
message is only built when it is printed.
"""
verbose_print(message) = print(Core.stdout, message, "\n")

"""
    get_cgns_label(handler, handle, path)

Return the `label` attribute (a `String`) at `path`, or `nothing` if absent.
"""
function get_cgns_label(handler, handle, path::AbstractString)
    if has_cgns_attribute(handler, handle, path, "label")
        read_cgns_attribute(handler, handle, path, "label")
    else
        nothing
    end
end

"""
    get_cgns_integer_data(handler, handle, path) -> Vector{<:Integer}

Return the integer values of the `" data"` dataset at `path`, preserving the
stored width (`I4` stays `Int32`, `I8` stays `Int64`).

The append path pushes one entry into these arrays and rewrites them, so the
width must survive the round trip: `IterationValues` and `NumberOfZones` stay
`I4` (plan §6 J7). The `type` attribute is validated like the previous generic
reader did, and the element type is selected by an explicit `isa` chain: the
contract returns a union over every type a backend can decode, and broadcasting
over that runtime element type is an unresolved call under `--trim=safe` (same
motif as the writer, plan §11.15/§11.16).
"""
function get_cgns_integer_data(handler, handle, path::AbstractString)
    data_type = read_string_attribute(handler, handle, path, "type")
    data_type in ("I4", "I8") ||
        error("Integer iterative data must have type I4 or I8, got '$(data_type)'")
    data = read_cgns_dataset(handler, handle, cgns_child_path(path, " data"))
    if data isa Vector{Int32}
        return data
    elseif data isa Vector{Int64}
        return data
    end
    error("Integer iterative data must be stored as Int32 or Int64, got $(typeof(data))")
end

"""
    get_cgns_real_data(handler, handle, path) -> Vector{<:AbstractFloat}

Return the real values of the `" data"` dataset at `path`, preserving the stored
width (`R4` stays `Float32`, `R8` stays `Float64`). Same typing rationale as
`get_cgns_integer_data`.
"""
function get_cgns_real_data(handler, handle, path::AbstractString)
    data_type = read_string_attribute(handler, handle, path, "type")
    data_type in ("R4", "R8") ||
        error("Real iterative data must have type R4 or R8, got '$(data_type)'")
    data = read_cgns_dataset(handler, handle, cgns_child_path(path, " data"))
    if data isa Vector{Float64}
        return data
    elseif data isa Vector{Float32}
        return data
    end
    error("Real iterative data must be stored as Float64 or Float32, got $(typeof(data))")
end

"""
    read_c1_data(handler, handle, path) -> Array{Int8}

Read the `" data"` dataset of the `C1` node at `path` as an `Int8` byte array.

`C1` data is byte-addressed, so a backend may hand it back as `UInt8`; the
reinterpretation is exact and keeps the shape (`32 x n` for
`FlowSolutionPointers`, `32 x 1 x n` for `ZonePointers`). `Int8` is what the
writer stores, so rewriting a pointer keeps the datatype and the layout of the
initial write (plan §6 J7).

Both shapes are handled explicitly: returning `Array{Int8,N} where N` would
leave `size` and the slice assignments on the caller side unresolved under
`--trim=safe` (plan §11.15/§11.16).
"""
function read_c1_data(handler, handle, path::AbstractString)
    data = read_cgns_dataset(handler, handle, cgns_child_path(path, " data"))
    if data isa Array{Int8, 2}
        return data
    elseif data isa Array{Int8, 3}
        return data
    elseif data isa Array{UInt8, 2}
        return copy(reinterpret(Int8, data))
    elseif data isa Array{UInt8, 3}
        return copy(reinterpret(Int8, data))
    end
    error("C1 data must be stored as Int8 or UInt8 bytes, got $(typeof(data))")
end

"""
    child_match(handler, handle, path, name, type)

Return whether the child at `path` matches the requested `name` and/or `type`.

An empty `name`/`type` is a wildcard. When both are given, either the name or
the label may satisfy the match (name-first, then label), mirroring the legacy
`get_hdf5_child` behaviour.
"""
function child_match(handler, handle, path, name, type)
    if cgns_member_name(path) == name
        if length(name) > 0 && length(type) > 0
            (get_cgns_label(handler, handle, path) == type) && (return true)
        elseif length(name) > 0
            return true
        end
    end

    if get_cgns_label(handler, handle, path) == type
        if length(name) > 0 && length(type) > 0
            (cgns_member_name(path) == name) && (return true)
        elseif length(type) > 0
            return true
        end
    end

    return false
end

"""
    get_cgns_child(handler, handle, parent; name = "", type = "")

Return the path of the first child of `parent` matching `name` and/or `type`,
or `nothing`.
"""
function get_cgns_child(handler, handle, parent::AbstractString; name = "", type = "")
    for member in list_cgns_members(handler, handle, parent)
        path = cgns_child_path(parent, member)
        child_match(handler, handle, path, name, type) && (return path)
    end
    return nothing
end

"""
    get_cgns_children(handler, handle, parent; name = "", type = "")

Return the paths of all children of `parent` matching `name` and/or `type`, in
stored file order.
"""
function get_cgns_children(handler, handle, parent::AbstractString; name = "", type = "")
    return String[
        cgns_child_path(parent, member) for
        member in list_cgns_members(handler, handle, parent) if
        child_match(handler, handle, cgns_child_path(parent, member), name, type)
    ]
end

"""
    get_cgns_base(handler, handle, path)

Return the unique `CGNSBase_t` below `path` (or `path` itself), erroring on
missing or multiple bases.
"""
function get_cgns_base(handler, handle, path::AbstractString)
    get_cgns_label(handler, handle, path) == "CGNSBase_t" && return path
    cgnsBases = get_cgns_children(handler, handle, path; type = "CGNSBase_t")
    if length(cgnsBases) == 0
        error("Could not find any CGNSBase_t node in the file")
    elseif length(cgnsBases) > 1
        error("The file contains several CGNSBase_t nodes, only one base is supported")
    end
    return first(cgnsBases)
end

"""
    append_to_cgns_file(handler, handle, mesh, data, U_export, it, time;
                        verbose = false, update_mesh = false, skip_iterative_data)

Append the solution for iteration `it` to an existing single-zone CGNS file.

The unique base and zone are located through the contract, `BaseIterativeData`
and `FlowSolution#it` are created or completed, then `ZoneIterativeData` is
updated. Mesh update is not implemented.
"""
function append_to_cgns_file(
    handler,
    handle,
    mesh,
    data,
    U_export,
    it,
    time;
    verbose = false,
    update_mesh = false,
    skip_iterative_data,
)
    @assert !update_mesh "Mesh update not implemented yet"

    # Read (unique) CGNS base
    cgnsBase = get_cgns_base(handler, handle, "/")

    # Find the list of Zone_t
    zones = get_cgns_children(handler, handle, cgnsBase; type = "Zone_t")
    if length(zones) == 0
        error("Could not find any Zone_t node in the file")
    elseif length(zones) > 1
        error("The file contains several Zone_t nodes, only one zone is supported for now")
    end
    zone = first(zones)

    # If it >= 0, update/create BaseIterativeData
    if it >= 0 && !skip_iterative_data
        append_to_base_iterative_data(
            handler,
            handle,
            cgnsBase,
            cgns_member_name(zone),
            it,
            time;
            verbose,
        )
    else
        verbose &&
            verbose_print("Skipping BaseIterativeData: iteration < 0 or asked to skip it")
    end

    # Append solution
    create_flow_solutions(handler, handle, mesh, zone, data, U_export, it, true; verbose)

    # Append to ZoneIterativeData
    if it >= 0 && !skip_iterative_data
        append_to_zone_iterative_data(handler, handle, zone, it; verbose)
    end
    return nothing
end

"""
    create_cgns_file(handler, handle, mesh, data, U_export, it, time; verbose, skip_iterative_data)

Create a CGNS file containing the supplied mesh and data.

The root attributes/metadata are set (`set_cgns_root!`), then the library
version, base, zone, `ZoneType`, grid coordinates, elements, BCs, optional flow
solutions and optional iterative data are written through the contract.
"""
function create_cgns_file(
    handler,
    handle,
    mesh,
    data,
    U_export,
    it,
    time;
    verbose,
    skip_iterative_data,
)
    # Root element
    set_cgns_root!(handler, handle)

    # Library version
    create_cgns_node(
        handler,
        handle,
        "/CGNSLibraryVersion",
        "CGNSLibraryVersion_t";
        type = "R4",
        value = Float32[3.2],
    )

    # Base
    cgnsBase = create_cgns_node(
        handler,
        handle,
        "/Base",
        "CGNSBase_t";
        value = Int32[Bcube.topodim(mesh), Bcube.spacedim(mesh)],
    )

    # Zone
    zone = create_cgns_node(
        handler,
        handle,
        cgns_child_path(cgnsBase, "Zone"),
        "Zone_t";
        value = reshape(Int32[nnodes(mesh), ncells(mesh), 0], 1, 3),
    )

    # ZoneType
    create_cgns_node(
        handler,
        handle,
        cgns_child_path(zone, "ZoneType"),
        "ZoneType_t";
        value = Int8.(Vector{UInt8}("Unstructured")),
        type = "C1",
    )

    # GridCoordinates
    gridCoordinates = create_cgns_node(
        handler,
        handle,
        cgns_child_path(zone, "GridCoordinates"),
        "GridCoordinates_t";
        type = "MT",
    )
    suffixes = ("X", "Y", "Z")
    for idim in 1:Bcube.spacedim(mesh)
        create_cgns_node(
            handler,
            handle,
            cgns_child_path(gridCoordinates, "Coordinate$(suffixes[idim])"),
            "DataArray_t";
            type = "R8",
            value = [get_coords(node, idim) for node in get_nodes(mesh)],
        )
    end

    # Write elements
    create_cgns_elements(handler, handle, mesh, zone; write_bnd_faces = false, verbose)

    # Write BCs
    create_cgns_bcs(handler, handle, mesh, zone; verbose)

    # Write solution
    if !isnothing(data)
        create_flow_solutions(
            handler,
            handle,
            mesh,
            zone,
            data,
            U_export,
            it,
            false;
            verbose,
        )
    end

    # Base and zone iterative data
    if it >= 0 && !skip_iterative_data
        verbose && verbose_print("Creating BaseIterativeData and ZoneIterativeData")
        create_cgns_base_iterative_data(
            handler,
            handle,
            cgnsBase,
            cgns_member_name(zone),
            it,
            time,
        )
        create_cgns_zone_iterative_data(handler, handle, zone, it; verbose)
    end
    return nothing
end

"""
    set_cgns_root!(handler, handle)

Set the root node attributes and metadata of a newly created CGNS file.

Writes the root `label`/`name`/`type` string attributes, a `" hdf5version"`
dataset and a `" format"` dataset describing the library version and native
float format, both obtained from the backend (`cgns_libversion`,
`cgns_native_float_format`).

Adapted from Maia :
https://github.com/onera/Maia/blob/3a5030aa3b0696cdbae0c9dd08ac641842be33a3/maia/io/hdf/_hdf_cgns.py#L95
"""
function set_cgns_root!(handler, handle)
    write_cgns_attribute(handler, handle, "/", "label", "Root Node of HDF5 File", "C1", 33)
    write_cgns_attribute(handler, handle, "/", "name", "HDF5 MotherNode", "C1", 33)
    write_cgns_attribute(handler, handle, "/", "type", "MT", "C1", 3)

    v = cgns_libversion(handler)
    version = "HDF5 Version $(v.major).$(v.minor).$(v.patch)"
    write_cgns_dataset(
        handler,
        handle,
        "/ hdf5version",
        str2int8_with_fixed_length(version, 33),
    )

    # From Cassiopee : https://github.com/onera/Cassiopee/blob/dev/Cassiopee/Converter/Converter/IO/GenIO_hdfcgns.cpp
    write_cgns_dataset(
        handler,
        handle,
        "/ format",
        str2int8_with_fixed_length(cgns_native_float_format(handler), 33),
    )
    return nothing
end

"""
    create_cgns_elements(handler, handle, mesh, zone; write_bnd_faces = false, verbose = false)

Write one `Elements_t` node per cell type present in `mesh` below `zone`.

Cells are grouped by `Bcube` cell type; each section stores its element range
and a flat Int32 connectivity. Boundary faces as elements are not supported.
"""
function create_cgns_elements(
    handler,
    handle,
    mesh,
    zone;
    write_bnd_faces = false,
    verbose = false,
)
    @assert !write_bnd_faces "not implemented yet"

    verbose && verbose_print("Writing elements")

    # Sections are driven by `Val` instances of the concrete cell types present
    # in the mesh. The mesh holds a `Union` of at most four cell types (plan
    # §11.12), so iterating that tuple of `Val`s splits the union and every
    # per-type call below is specialized. Type-keyed dictionaries are avoided on
    # purpose: a `Dict{DataType, ...}` hashing a runtime type object is a dynamic
    # call that `--trim=safe` refuses (plan §11.6).
    sections = map(Val, union_types(eltype(Bcube.entities(mesh, :cell))))
    cells = Bcube.cells(mesh)
    c2n = Bcube.connectivities_indices(mesh, :c2n)

    # Count the cells of each section. Cells keep their relative order inside a
    # section, so the element ranges below are contiguous and ordered like the
    # mesh, exactly as the previous per-type grouping did.
    counts = Vector{Int}(undef, length(sections))
    for (i, section) in enumerate(sections)
        counts[i] = count_cells_of_type(section, cells)
    end

    # Create Elements nodes
    row = 0
    for (i, section) in enumerate(sections)
        eltsName = entity_section_name(section)
        verbose && verbose_print("Writing $eltsName")
        elts = create_cgns_node(
            handler,
            handle,
            cgns_child_path(zone, eltsName),
            "Elements_t";
            value = Int32[cgns_element_code_of(section), 0],
        )
        create_cgns_node(
            handler,
            handle,
            cgns_child_path(elts, "ElementRange"),
            "IndexRange_t";
            value = Int32[row + 1, row + counts[i]],
        )
        create_cgns_node(
            handler,
            handle,
            cgns_child_path(elts, "ElementConnectivity"),
            "DataArray_t";
            value = section_connectivity(section, cells, c2n, counts[i]),
        )
        row += counts[i]
    end
    return nothing
end

"""
    count_cells_of_type(::Val{T}, cells)

Number of cells of type `T`. `Val` keeps `T` a type parameter, so the `isa`
test and the count are compiled for that very type.
"""
count_cells_of_type(::Val{T}, cells) where {T} = count(cell -> cell isa T, cells)

"""
    entity_section_name(::Val{T})

Name of the `Elements_t` section of entity type `T`: the Bcube type name without
its module and `_t` suffix (`Bcube.Quad4_t` becomes `Quad4`), as before.
"""
entity_section_name(::Val{T}) where {T} = chop(String(nameof(T)); tail = 2)

"""
    cgns_element_code_of(::Val{T})

CGNS element code of entity type `T` (see `cgns_element_code`).
"""
cgns_element_code_of(::Val{T}) where {T} = cgns_element_code(T)

"""
    section_connectivity(::Val{T}, cells, c2n, nrows)

Flat, row-major `Int32` connectivity of the `nrows` cells of type `T`, taken from
the mesh `c2n` connectivity (cell node indices in cell order).

The subset selection is a static `isa` test inside a union-split loop, so no
`Dict{DataType, ...}` of per-type buffers is needed.
"""
function section_connectivity(::Val{T}, cells, c2n, nrows) where {T}
    conn = zeros(Int, nrows, nnodes(T))
    row = 1
    for i in eachindex(cells)
        cells[i] isa T || continue
        conn[row, :] .= c2n[i]
        row += 1
    end
    return Int32.(vec(transpose(conn)))
end

"""
    create_cgns_bcs(handler, handle, mesh, zone; verbose = false)

Create the `ZoneBC` node and one `BC_t` node per mesh boundary.

BCs are defined by a list of nodes (`PointList`) at the `Vertex` location. A
face-based encoding would require faces elements and is not implemented.
"""
function create_cgns_bcs(handler, handle, mesh, zone; verbose = false)
    zoneBC = create_cgns_node(
        handler,
        handle,
        cgns_child_path(zone, "ZoneBC"),
        "ZoneBC_t";
        type = "MT",
    )
    for position in 1:Bcube.nboundaries(mesh)
        # Names are read position by position: `Bcube.boundary_names(mesh)` is a
        # tuple of runtime length whose element type is `Any` here, which makes
        # every downstream call (path, node name, attribute) dynamic
        # (`--trim=safe`, plan §11.8).
        name = String(mesh.bc_names[position])
        bcnodes = Bcube.boundary_nodes(mesh, position)
        bc = create_cgns_node(
            handler,
            handle,
            cgns_child_path(zoneBC, name),
            "BC_t";
            type = "C1",
            value = str2int8("BCWall"),
        )
        create_grid_location(handler, handle, bc, "Vertex")
        create_cgns_node(
            handler,
            handle,
            cgns_child_path(bc, "PointList"),
            "IndexArray_t";
            type = "I4",
            value = Int32.(transpose(bcnodes)),
        )
    end
    return nothing
end

"""
    create_flow_solutions(handler, handle, mesh, zone, data, U_export, it, append;
                          verbose = false)

Create named or default FlowSolutions from exported data.

A `Dict`-valued `data` is interpreted as named solutions (one per key); any
other value is written as a single default solution. `append` indicates whether
existing FlowSolutions may be completed.
"""
function create_flow_solutions(
    handler,
    handle,
    mesh,
    zone,
    data,
    U_export,
    it,
    append;
    verbose = false,
)
    if valtype(data) <: Dict
        verbose && verbose_print("Named FlowSolution(s) detected")
        for (fname, _data) in data
            create_flow_solutions(
                handler,
                handle,
                mesh,
                zone,
                _data,
                U_export,
                fname,
                it,
                append;
                verbose,
            )
        end
    else
        create_flow_solutions(
            handler,
            handle,
            mesh,
            zone,
            data,
            U_export,
            "",
            it,
            append;
            verbose,
        )
    end
    return nothing
end

"""
    create_flow_solutions(handler, handle, mesh, zone, data, U_export, fname, it, append;
                          verbose = false)

Create cell-centered and vertex-centered FlowSolutions for one named dataset.

The solution name is suffixed with `#it` when `it >= 0`.
"""
function create_flow_solutions(
    handler,
    handle,
    mesh,
    zone,
    data,
    U_export,
    fname,
    it,
    append;
    verbose = false,
)
    cellCenter = filter(((name, var),) -> var isa Bcube.MeshData{Bcube.CellData}, data)
    _fname = isempty(fname) ? "FlowSolutionCell" : fname
    (it >= 0) && (_fname *= iteration_to_string(it))
    create_flow_solution(
        handler,
        handle,
        zone,
        cellCenter,
        _fname,
        false,
        Base.Fix2(var_on_centers, mesh),
        append;
        verbose,
    )

    nodeCenter = filter(((name, var),) -> !(var isa Bcube.MeshData{Bcube.CellData}), data)
    _fname = isempty(fname) ? "FlowSolutionVertex" : fname
    (it >= 0) && (_fname *= iteration_to_string(it))
    create_flow_solution(
        handler,
        handle,
        zone,
        nodeCenter,
        _fname,
        true,
        Base.Fix2(var_on_vertices, mesh),
        append;
        verbose,
    )
    return nothing
end

"""
    create_flow_solution(handler, handle, zone, data, fname, isVertex, projection, append;
                         verbose)

Create or complete one FlowSolution with projected scalar variables.

Scalar fields become one `DataArray_t`; vector fields are split per component
suffixed X/Y/Z. Vector variables with more than three components are rejected.
"""
function create_flow_solution(
    handler,
    handle,
    zone,
    data,
    fname,
    isVertex,
    projection,
    append;
    verbose,
)
    isempty(data) && return nothing

    verbose && verbose_print("Writing FlowSolution '$fname'")

    # Try to get an existing node. If it exists and append=true,
    # an error is raised.
    # Otherwise, a new node is created.
    fnode = get_cgns_child(handler, handle, zone; name = fname, type = "FlowSolution_t")
    if !isnothing(fnode) && !append
        error("The node '$fname' already exists")
    else
        fnode = create_cgns_node(
            handler,
            handle,
            cgns_child_path(zone, fname),
            "FlowSolution_t";
            type = "MT",
        )
        gdValue = isVertex ? "Vertex" : "CellCenter"
        create_grid_location(handler, handle, fnode, gdValue)
    end

    for (name, var) in data
        y = projection(var)

        if ndims(y) == 1
            # Scalar field
            create_cgns_node(
                handler,
                handle,
                cgns_child_path(fnode, name),
                "DataArray_t";
                type = "R8",
                value = y,
            )

        elseif ndims(y) == 2 && size(y, 2) <= 3
            # Vector field
            for (col, suffix) in zip(eachcol(y), ("X", "Y", "Z"))
                create_cgns_node(
                    handler,
                    handle,
                    cgns_child_path(fnode, name * suffix),
                    "DataArray_t";
                    type = "R8",
                    value = col,
                )
            end
        else
            error("wrong dimension for y")
        end
    end
    return fnode
end

"""
    create_cgns_node(handler, handle, path, label; type = "I4", value = nothing)

Create a CGNS group at `path` with the standard `name`/`label`/`type`/`flags`
attributes and, if provided, the `" data"` dataset.

Link creation order is tracked so children stay in insertion order.
"""
function create_cgns_node(handler, handle, path, label; type = "I4", value = nothing)
    create_cgns_group(handler, handle, path; track_order = true)
    set_cgns_attr!(handler, handle, path, cgns_member_name(path), label, type)
    if !isnothing(value)
        append_cgns_data(handler, handle, path, value)
    end
    return path
end

"""
    create_grid_location(handler, handle, parent, value)

Create the `GridLocation_t` child with a `C1` string value.
"""
function create_grid_location(handler, handle, parent, value)
    return create_cgns_node(
        handler,
        handle,
        cgns_child_path(parent, "GridLocation"),
        "GridLocation_t";
        type = "C1",
        value = str2int8(value),
    )
end

"""
    is_fespace_supported(U)

Return whether the FESpace can be exported to CGNS.

Only continuous Lagrange degree ≤ 1 and Taylor degree 0 spaces are supported.
"""
function is_fespace_supported(U)
    Bcube.is_discontinuous(U) && return false

    fs = Bcube.get_function_space(U)
    if Bcube.get_type(fs) <: Bcube.Lagrange && Bcube.get_degree(fs) <= 1
        return true
    elseif Bcube.get_type(fs) <: Bcube.Taylor && Bcube.get_degree(fs) <= 0
        return true
    end
    return false
end

"""
    create_cgns_base_iterative_data(handler, handle, parent, zonename, it, time)

Create a `BaseIterativeData_t` node recording one iteration/time and its zone.
"""
function create_cgns_base_iterative_data(handler, handle, parent, zonename, it, time)
    bid = create_cgns_node(
        handler,
        handle,
        cgns_child_path(parent, "BaseIterativeData"),
        "BaseIterativeData_t";
        type = "I4",
        value = Int32(1),
    )
    create_cgns_node(
        handler,
        handle,
        cgns_child_path(bid, "NumberOfZones"),
        "DataArray_t";
        type = "I4",
        value = Int32(1),
    )
    create_cgns_node(
        handler,
        handle,
        cgns_child_path(bid, "TimeValues"),
        "DataArray_t";
        type = "R8",
        value = time,
    )
    create_cgns_node(
        handler,
        handle,
        cgns_child_path(bid, "IterationValues"),
        "DataArray_t";
        type = "I4",
        value = Int32(it),
    )
    str = str2int8_with_fixed_length(zonename, 32)
    create_cgns_node(
        handler,
        handle,
        cgns_child_path(bid, "ZonePointers"),
        "DataArray_t";
        type = "C1",
        value = reshape(str, 32, 1, 1),
    )

    return bid
end

"""
    append_to_base_iterative_data(handler, handle, cgnsBase, zonename, it, time; verbose)

Append an iteration/time entry to `BaseIterativeData`, creating it if absent.

# Warnings
* CGNS also allows for a "TimeDurations" node instead of "IterationValues"
* a unique zone is assumed
"""
function append_to_base_iterative_data(
    handler,
    handle,
    cgnsBase,
    zonename,
    it,
    time;
    verbose,
)
    bid = get_cgns_child(handler, handle, cgnsBase; type = "BaseIterativeData_t")

    # Check if node exists, if not -> create it
    if isnothing(bid)
        verbose && verbose_print("BaseIterativeData not found, creating it")
        return create_cgns_base_iterative_data(
            handler,
            handle,
            cgnsBase,
            zonename,
            it,
            time,
        )
    end

    # First, we check if the given iteration is not already known from the
    # BaseIterativeData. If it is the case, we don't do anything.
    # Note that in the maia example, the node IterationValues does not exist,
    # hence we skip this part if the node is not found.
    iterationValues = get_cgns_child(handler, handle, bid; name = "IterationValues")
    if !isnothing(iterationValues)
        iterations = get_cgns_integer_data(handler, handle, iterationValues)
        (it ∈ iterations) && return

        # Append iteration to the list of iteration values
        push!(iterations, it)
        update_cgns_data(handler, handle, iterationValues, iterations)

        # Increase the number of iterations stored in this BaseIterativeData.
        # `Int32` keeps the `I4` datatype of the initial write: `length` returns an
        # `Int`, and writing that back would silently turn the `" data"` dataset
        # into `I8` on the first append (plan §6 J7, point d'attention).
        update_cgns_data(handler, handle, bid, Int32(length(iterations)))
    end

    numberOfZones = get_cgns_child(handler, handle, bid; name = "NumberOfZones")
    data = get_cgns_integer_data(handler, handle, numberOfZones)
    nsteps = length(data)
    push!(data, 1)
    update_cgns_data(handler, handle, numberOfZones, data)

    timeValues = get_cgns_child(handler, handle, bid; name = "TimeValues")
    data = push!(get_cgns_real_data(handler, handle, timeValues), time)
    update_cgns_data(handler, handle, timeValues, data)

    zonePointers = get_cgns_child(handler, handle, bid; name = "ZonePointers")
    data = read_c1_data(handler, handle, zonePointers)
    new_data = zeros(Int8, 32, 1, nsteps + 1)
    str = str2int8_with_fixed_length(zonename, 32)
    for i in 1:nsteps
        new_data[:, 1, i] .= data[:, 1, i]
    end
    new_data[:, 1, end] .= str
    update_cgns_data(handler, handle, zonePointers, new_data)
    return nothing
end

"""
    create_cgns_zone_iterative_data(handler, handle, zone, it; verbose)

Create `ZoneIterativeData` pointing to the FlowSolution of iteration `it`.

Call to this function must be performed AFTER the FlowSolution creation.
"""
function create_cgns_zone_iterative_data(handler, handle, zone, it; verbose)
    # Find the FlowSolution name that matches the iteration
    fsname = "NotFound"
    for fs in get_cgns_children(handler, handle, zone; type = "FlowSolution_t")
        _fsname = cgns_member_name(fs)
        if endswith(_fsname, iteration_to_string(it))
            fsname = _fsname
            break
        end
    end
    verbose && verbose_print("Attaching iteration $it to FlowSolution '$fsname'")

    # Create node
    zid = create_cgns_node(
        handler,
        handle,
        cgns_child_path(zone, "ZoneIterativeData"),
        "ZoneIterativeData_t";
        type = "MT",
    )
    str = str2int8_with_fixed_length(fsname, 32)
    create_cgns_node(
        handler,
        handle,
        cgns_child_path(zid, "FlowSolutionPointers"),
        "DataArray_t";
        type = "C1",
        value = reshape(str, 32, 1),
    )

    return zid
end

"""
    append_to_zone_iterative_data(handler, handle, zone, it; verbose)

Append the FlowSolution of iteration `it` to `ZoneIterativeData`.

Call to this function must be performed AFTER the FlowSolution creation.

# Warning
CGNS does seem to allow multiple FlowSolution nodes for one time step in a Zone.
"""
function append_to_zone_iterative_data(handler, handle, zone, it; verbose)
    # Find the FlowSolution name that matches the iteration
    fsname = "NotFound"
    for fs in get_cgns_children(handler, handle, zone; type = "FlowSolution_t")
        _fsname = cgns_member_name(fs)
        if endswith(_fsname, iteration_to_string(it))
            fsname = _fsname
            break
        end
    end
    verbose && verbose_print("Attaching iteration $it to FlowSolution '$fsname'")

    # Get ZoneIterativeData node (or create it)
    zid = get_cgns_child(handler, handle, zone; type = "ZoneIterativeData_t")
    isnothing(zid) &&
        (return create_cgns_zone_iterative_data(handler, handle, zone, it; verbose))

    # Append to FlowSolutionPointers
    fsPointers = get_cgns_child(handler, handle, zid; name = "FlowSolutionPointers")
    data = read_c1_data(handler, handle, fsPointers)
    n = size(data, 2)
    new_data = zeros(Int8, 32, n + 1)
    str = str2int8_with_fixed_length(fsname, 32)
    for i in 1:n
        new_data[:, i] .= data[:, i]
    end
    new_data[:, end] .= str
    update_cgns_data(handler, handle, fsPointers, new_data)
    return nothing
end

"""
    append_cgns_data(handler, handle, path, data)

Write (or overwrite) the `" data"` dataset at `path`; scalars are stored as a
one-element array.
"""
function append_cgns_data(handler, handle, path, data)
    _data = data isa AbstractArray ? data : [data]
    write_cgns_dataset(handler, handle, cgns_child_path(path, " data"), _data)
    return nothing
end

"""
    update_cgns_data(handler, handle, path, data)

Replace the `" data"` dataset at `path` (delete then write).
"""
function update_cgns_data(handler, handle, path, data)
    delete_cgns_dataset(handler, handle, cgns_child_path(path, " data"))
    append_cgns_data(handler, handle, path, data)
    return nothing
end

"""
    set_cgns_attr!(handler, handle, path, name, label, type)

Write the standard CGNS attributes (`flags`, `label`, `name`, `type`) at `path`.
"""
function set_cgns_attr!(handler, handle, path, name, label, type)
    write_cgns_attribute(handler, handle, path, "flags", Int32[1], "I4", -1)
    add_cgns_string_attr!(handler, handle, path, "label", label, 33)
    add_cgns_string_attr!(handler, handle, path, "name", name, 33)
    add_cgns_string_attr!(handler, handle, path, "type", type, 3)
    return nothing
end

"""
    add_cgns_string_attr!(handler, handle, path, name, value, length = sizeof(value))

Write a fixed-length CGNS string attribute with its explicit datatype.

The fixed-length `C1` string encoding is handled by the backend
`write_cgns_attribute` contract; `length` defaults to the value size.
"""
function add_cgns_string_attr!(handler, handle, path, name, value, length = sizeof(value))
    write_cgns_attribute(handler, handle, path, name, value, "C1", length)
    return nothing
end

"""
    str2int8(str)

Convert a string to an `Int8` vector of its UTF-8 bytes.
"""
str2int8(str) = return Int8.(Vector{UInt8}(str))

"""
    str2int8_with_fixed_length(str, n)

Return the UTF-8 bytes of `str` as an `Int8` vector zero-padded to `n` bytes.
"""
function str2int8_with_fixed_length(str, n)
    buffer = zeros(UInt8, n)
    buffer[1:length(str)] .= Vector{UInt8}(str)
    return Int8.(buffer)
end

union_types(x::Union) = (x.a, union_types(x.b)...)
union_types(x::Type) = (x,)

iteration_to_string(it) = "#$it"
