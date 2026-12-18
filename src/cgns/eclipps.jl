"""
    extract_surf_from_eclipps(
        filepath::String,
        bcnames;
        verbose = false,
        timestep = nothing,
        geometric_order = nothing,
    )

Extract one named BC from a single-zone CGNS-ECLIPPS file as
`(; mesh, data, refState)`.

A string or singleton collection selects the BC by
node name. `timestep` follows the CGNS/HDF5 `Bcube.read_file` contract, including
`:latest` selection and its warning when iterative metadata is absent.
No complete solver-input set is required:
reference quantities and all named Dirichlet/Neumann arrays retain their values.

Surface cells follow `SurfacicElementList/List` order and stored orientation.
Unstructured lists contain original element IDs; structured lists contain
IndexDimension-tuples for each Bar2/Quad4 corner (2D/3D respectively).
Structured corners must form an elementary exterior logical edge/face with a
valid cyclic order; both orientations are retained independently of embedding.
These encodings are compatibility assumptions from existing files, not a
complete specification in Montreuil et al. (2009), Figures 3–5.
Vertex BC nodes retain PointList/expanded PointRange order, including unused
and repeated nodes (connectivity uses the last occurrence, for compatibility); all surface vertices must be present. FaceCenter BCs compact referenced
vertices (sorted for unstructured, first occurrence for structured).

`data[dataset][variable]` contains MeshPointData or MeshCellData according to
the dataset location (inherited from the BC when absent), never guessed from
array length. Explicit dataset selections must cover the complete extracted
node/cell set and are remapped to mesh order; partial datasets are unsupported.
Scalar BC arrays broadcast over that set. Structured FaceCenter indices identify
the minimum connecting vertex tuple of each surface-list face; ambiguous keys
are rejected. Different locations require an explicit selection. Duplicate names across Dirichlet
and Neumann groups, invalid lengths/indices and unsupported locations raise
errors. General face-centered FlowSolutions and multizone assembly are outside
this API.

`geometric_order = Val(O)` declares the order of the extracted surface cells and
specializes the patch decoder, exactly like `Bcube.read_file`; it is what makes
the extraction compilable (JuliaC, plan §6 J6). The default detects the order
from the selected cells.
"""
function extract_surf_from_eclipps(
    filepath::String,
    bcnames;
    verbose = false,
    timestep = nothing,
    geometric_order = nothing,
)
    handler = Bcube._filename_to_handler(filepath)
    return extract_surf_from_eclipps(
        handler,
        filepath,
        bcnames;
        verbose,
        timestep,
        geometric_order,
    )
end

"""
    extract_surf_from_eclipps(handler, filepath::String, bcnames; kwargs...)

Extract one named BC with an explicit backend `handler`; see
`extract_surf_from_eclipps`.

This is the compiled entry point (plan §6 J6): the two-argument form resolves
`handler` through `Bcube._filename_to_handler`, which builds a `Val` from a
runtime `Symbol` and is therefore an unresolved call under `--trim=safe`. The
file is opened through the backend contract and always closed.
"""
function extract_surf_from_eclipps(
    handler,
    filepath::String,
    bcnames;
    verbose = false,
    timestep = nothing,
    geometric_order = nothing,
)
    handle = CGNS.open_cgns_file(handler, filepath)
    tree = try
        CGNS.hdf5_to_node(handler, handle)
    finally
        CGNS.close_cgns_file(handler, handle)
    end
    return extract_eclipps_tree(tree, bcnames; verbose, timestep, geometric_order)
end

"""
    extract_surf_from_eclipps(filepath::String, bcname::String; kwargs...)

Extract one BC selected by a string; see `extract_surf_from_eclipps`.
"""
function extract_surf_from_eclipps(filepath::String, bcname::String; kwargs...)
    extract_surf_from_eclipps(filepath, (bcname,); kwargs...)
end

"""
    extract_surf_from_eclipps_dim(handler, filepath, bcnames, ::Val{D}; kwargs...)

Extract one named BC from a zone whose topological dimension is exactly `D`.

Compiled entry point (plan §6 J6), the Eclipps counterpart of `read_file_dim`:
`D` is a type parameter, so the patch mesh, the structured index tuples and the
dataset selections are decoded for a single dimension, and `D` is *checked*
against the file instead of selecting a branch at run time.

`kwargs` (`verbose`, `timestep`, `geometric_order`) are forwarded to
`extract_eclipps_tree_dim`.
"""
function extract_surf_from_eclipps_dim(
    handler,
    filepath::String,
    bcnames,
    ::Val{D};
    verbose = false,
    timestep = nothing,
    geometric_order = nothing,
) where {D}
    names = bcnames isa AbstractString ? [bcnames] : collect(bcnames)
    handle = CGNS.open_cgns_file(handler, filepath)
    tree = try
        CGNS.hdf5_to_node(handler, handle)
    finally
        CGNS.close_cgns_file(handler, handle)
    end
    dims = get_ints(get_cgns_base(tree))
    length(dims) == 2 ||
        error("Eclipps extraction: the base must store (CellDimension, PhysicalDimension)")
    dims[1] == D ||
        error("Eclipps extraction: expected a $(D)D zone, found $(dims[1])D zone")
    return extract_eclipps_tree_dim(
        tree,
        Val(D),
        names,
        dims[2],
        verbose,
        timestep,
        geometric_order,
    )
end

"""
    eclipps_location(node, default = "Vertex")

Return the GridLocation string, inheriting `default` when absent.
"""
function eclipps_location(node, default = "Vertex")
    loc = get_child(node; label = CGNS.GridLocation_t)
    return isnothing(loc) ? default : value_as_string(loc)
end

"""
    eclipps_selection(node; required = true)

Return the sole PointList/PointRange child, or nothing for an optional missing
selection.

Reject ambiguous selections; nested user-defined lists are ignored.
"""
function eclipps_selection(node; required = true)
    return get_child_from_predicate(
        node,
        n -> get_name(n) in ("PointList", "PointRange");
        unique = true,
        required = required,
    )
end

"""
    eclipps_integer_array(node, message)

Return the node value as an integer vector or matrix, or raise `message`.

Keeps `eclipps_indices` free of `get_value` so the stored type is checked once:
`CGNSNode.value` is `Any`, and comparing its `eltype` at the call site makes the
whole extraction dynamic (`--trim=safe`, plan §11.6).
"""
function eclipps_integer_array(node, message)
    value = get_value(node)
    if value isa Vector{Int32} ||
       value isa Vector{Int64} ||
       value isa Vector{Int} ||
       value isa Matrix{Int32} ||
       value isa Matrix{Int64} ||
       value isa Matrix{Int}
        return value
    end
    error(message)
end

"""
    eclipps_concatenate(cells) -> Vector{Int}

Concatenate the corner lists of `cells` into one vector.

`vcat(cells...)` splats a vector of runtime length, which is the
`_apply_iterate` dynamic call `--trim=safe` rejects (plan §11.10); the explicit
loop keeps the element type concrete.
"""
function eclipps_concatenate(cells)
    total = 0
    for cell in cells
        total += length(cell)
    end
    result = Vector{Int}(undef, total)
    position = 0
    for cell in cells
        copyto!(result, position + 1, cell, 1, length(cell))
        position += length(cell)
    end
    return result
end

"""
    eclipps_index_map(ids) -> Dict{Int, Int}

First-occurrence position of each entry of `ids`.

A `Dict(id => i for ...)` comprehension goes through `grow_to!`/`Pair` and is a
dynamic call under `--trim=safe`; the explicit loop builds the same dictionary
concretely.
"""
function eclipps_index_map(ids)
    positions = Dict{Int, Int}()
    for (i, id) in enumerate(ids)
        positions[id] = i
    end
    return positions
end

"""
    eclipps_indices(selection, dims, ::Val{D}; allow_repeated = false)

Resolve ordered positive integer IDs, expanding inclusive descending
ranges.

`dims === nothing` means unstructured IDs; otherwise validate structured
`D`-row IndexDimension tuples and convert them to i-fastest linear vertex IDs.
Repeated IDs are rejected unless `allow_repeated=true` for historical Vertex BC
lists.

`D` is the zone topological dimension (and therefore the structured row count),
passed as a type parameter so `structured_bc_indices` and
`linear_vertex_index` stay concrete.

The stored element type is checked once by `eclipps_integer_array`; shape,
bounds and range expansion are validated by `read_index` /
`structured_bc_indices`, which read the selection again.
"""
function eclipps_indices(selection, dims, ::Val{D}; allow_repeated = false) where {D}
    eclipps_integer_array(selection, "Eclipps indices must be integer arrays")

    ids = if isnothing(dims)
        collect(read_index(selection))
    else
        [
            linear_vertex_index(Val(D), dims, p) for
            p in structured_bc_indices(selection, dims, get_name(selection), Val(D))
        ]
    end

    (!isempty(ids) && all(>(0), ids) && (allow_repeated || allunique(ids))) ||
        error("Eclipps selection must contain distinct positive indices")

    return ids
end

"""
    extract_eclipps_tree(
        tree,
        bcnames;
        verbose = false,
        timestep = nothing,
        geometric_order = nothing,
    )

Entry point for one named BC.

Validate the entire unstructured connectivity before selecting surface cells, retaining whole-MIXED
rejection. Local mesh IDs are artificial contiguous one-based IDs, as in the
historical public API. BC point order and surface-list order are independent.

Return `(; mesh, data, refState)` with the same wrappers, association and
limitations as `extract_surf_from_eclipps`. For `verbose`, `timestep` and
`geometric_order`, see `Bcube.read_file`.

The zone topological dimension is read here and turned into the `Val(D)` of
`extract_eclipps_tree_dim`; calling that method directly with a known `Val`
skips the branch (compiled entry point, `extract_surf_from_eclipps_dim`).

Missing/ambiguous base, zone, BC or surface lists, unsupported dimensions/locations and invalid
surface connectivity raise errors; no writer or solver completeness is required.
"""
function extract_eclipps_tree(
    tree,
    bcnames;
    verbose = false,
    timestep = nothing,
    geometric_order = nothing,
)
    # The argument `bcnames` can be either an AbstractString or a collection,
    # but for now only one bcname is supported
    names = bcnames isa AbstractString ? [bcnames] : collect(bcnames)
    length(names) == 1 ||
        throw(ArgumentError("Eclipps extraction requires exactly one BC name"))

    # Read the base and dispatch once on the topological dimension. Every step
    # below (structured index tuples, patch mesh, dataset selections) takes it as
    # a type parameter, which keeps them concrete for `--trim=safe`; the same
    # "one Val branch per dimension" shape is used by `read_tree` (plan §11.7).
    base = get_cgns_base(tree)
    topodim, spacedim = get_ints(base)
    if topodim == 3
        return extract_eclipps_tree_dim(
            tree,
            Val(3),
            names,
            spacedim,
            verbose,
            timestep,
            geometric_order,
        )
    elseif topodim == 2
        return extract_eclipps_tree_dim(
            tree,
            Val(2),
            names,
            spacedim,
            verbose,
            timestep,
            geometric_order,
        )
    end
    error("Eclipps extraction supports 2D/3D zones")
end

"""
    extract_eclipps_tree_dim(tree, ::Val{D}, names, spacedim, verbose, timestep, geometric_order)

`D`-typed body of `extract_eclipps_tree`; `D` is the zone topological dimension
(the extracted patch has dimension `D - 1`).

Called by `extract_eclipps_tree` (runtime dimension, i.e. one `Val` branch) and
by `extract_surf_from_eclipps_dim` (checked dimension, the compiled entry point);
it is not exported. `geometric_order` is forwarded to `cgns_mesh_to_bcube_mesh`,
so passing `Val(O)` keeps the patch cell type concrete too.
"""
function extract_eclipps_tree_dim(
    tree,
    ::Val{D},
    names,
    spacedim,
    verbose,
    timestep,
    geometric_order,
) where {D}
    base = get_cgns_base(tree)

    # Select the zone : only one zone supported for now
    zone_node = get_child(base; label = CGNS.Zone_t, unique = true)
    isnothing(zone_node) && error("Eclipps extraction: no Zone_t node in the base")
    zone = select_timestep(base, zone_node, timestep)

    # Read bcs matching the name, only one supported for now
    bcname = only(names)
    zonebc = get_child(zone; label = CGNS.ZoneBC_t, required = true, unique = true)
    isnothing(zonebc) && error("Zone '$(get_name(zone))': missing ZoneBC_t node")
    bcs = CGNS.CGNSNode[]
    for node in get_children(zonebc; label = CGNS.BC_t)
        get_name(node) == bcname && push!(bcs, node)
    end
    length(bcs) == 1 || throw(ArgumentError("Selected BC '$(bcname)' not found uniquely"))
    bc = only(bcs)

    # Grid location
    location = eclipps_location(bc)
    location in ("Vertex", "FaceCenter") ||
        error("Unsupported Eclipps BC GridLocation '$location'")

    # Read SurfacicElementList
    surfacicEltList = get_child(
        bc;
        name = "SurfacicElementList",
        label = CGNS.UserDefinedData_t,
        required = true,
        unique = true,
    )
    isnothing(surfacicEltList) && error("BC '$(bcname)': missing SurfacicElementList node")
    list = get_child(
        surfacicEltList;
        name = "List",
        label = CGNS.DataArray_t,
        required = true,
        unique = true,
    )
    isnothing(list) && error("BC '$(bcname)': missing SurfacicElementList/List node")
    raw = get_ints(list)
    isempty(raw) && error("SurfacicElementList must be a nonempty integer array")

    is_structured = read_zone_type(zone) == "Structured"
    dims = is_structured ? get_int_matrix(zone)[:, 1] : nothing
    geometry = if is_structured
        read_eclipps_struct_geometry(
            zone,
            raw,
            dims,
            Val(D),
            spacedim,
            location,
            bcname,
            verbose,
        )
    else
        read_eclipps_unstr_geometry(zone, raw, Val(D), spacedim, verbose)
    end
    (; coords, c2t, cells, cellids) = geometry

    # Checks
    all(allunique, cells) || error("Surface element repeats a vertex")
    allunique(sort.(cells)) || error("SurfacicElementList repeats an element")

    # Every corner of every surface element, in supplied order.
    corners = eclipps_concatenate(cells)

    selection = eclipps_selection(bc)
    pointids = if location == "Vertex"
        eclipps_indices(selection, dims, Val(D); allow_repeated = true)
    elseif is_structured
        # Preserve the historical first-occurrence structured node compaction.
        unique(corners)
    else
        sort!(unique(corners))
    end
    all(<=(size(coords, 1)), pointids) || error("BC vertex index outside zone")

    node_map = eclipps_index_map(pointids)
    all(id -> haskey(node_map, id), corners) ||
        error("BC vertex selection omits surface vertices")

    if location == "FaceCenter"
        ids = eclipps_indices(selection, dims, Val(D))
        Set(ids) == Set(cellids) ||
            error("BC face selection differs from SurfacicElementList")
    end

    zoneCGNS = (;
        coords = coords[pointids, :],
        c2t,
        c2n = [node_map[id] for id in corners],
        bcs = nothing,
        fSols = nothing,
        vtx_ln_to_gn = 1:length(pointids),
        cell_ln_to_gn = 1:length(cells),
    )

    # Build the Bcube mesh: the extracted patch is one topological dimension
    # below the zone (surface of a 3D zone, edge of a 2D zone), and
    # `cgns_mesh_to_bcube_mesh` takes that dimension as a type parameter so that
    # the decoded `Mesh` type stays concrete (plan §6 J4 step 1). `D` is a static
    # parameter, so `Val(D - 1)` is one of the two literal `Val`s. A declared
    # `geometric_order` is what fixes the patch cell type in the compiled case.
    mesh = cgns_mesh_to_bcube_mesh(zoneCGNS, Val(D - 1), geometric_order)

    # Read the dataset
    data = eclipps_datasets(bc, location, pointids, cellids, dims, Val(D))

    # `read_ref_state` returns the recursive parser's union
    # (`Dict`/scalar/array/string for a `ReferenceState_t`, `nothing` when
    # absent), which `JuliaC` prints as an abstract union. Spelling it out keeps
    # the returned NamedTuple concrete, so the compiled case can resolve
    # `dump_eclipps` (`--trim=safe`). This is the exact inferred union, measured
    # with `Core.Compiler.return_type`; a wider one would be a `convert` call.
    refState::Union{Nothing, Dict{String, Any}, Real, String, Array} = read_ref_state(base)

    return (; mesh, data, refState)
end

"""
    read_eclipps_struct_geometry(
        zone,
        raw,
        dims,
        ::Val{D},
        spacedim,
        location,
        bcname,
        verbose,
    )

Decode structured surface corner tuples from `SurfacicElementList`.

Return `(; coords, c2t, cells, cellids)` in supplied surface order and orientation.
`dims` contains vertex dimensions; face IDs use minimum connecting vertex tuples.
`D` is the zone topological dimension (structured row count), so the index
tuples, the linear indices and the patch cell type stay concrete.
Validate elementary exterior topology before constructing the mesh.
"""
function read_eclipps_struct_geometry(
    zone,
    raw,
    dims,
    ::Val{D},
    spacedim,
    location,
    bcname,
    verbose,
) where {D}
    length(dims) == D || error("Structured IndexDimension does not match base")

    coords = read_grid_coordinates(zone, D, spacedim, verbose)

    # Number of nodes by elements : quadrangles (4 nodes) in 3D, lines (2 nodes) in 2D
    n_nodes_by_elt = D == 3 ? 4 : 2
    length(raw) % (n_nodes_by_elt * D) == 0 ||
        error("Malformed structured SurfacicElementList length")

    tuples = reshape(vec(raw), D, :)
    indexnode = CGNS.CGNSNode("PointList", tuples, CGNS.CGNSNode[], "IndexArray_t")

    # Corners shared by adjacent elements may repeat, unlike point selections.
    points = structured_bc_indices(indexnode, dims, bcname, Val(D))
    validate_structured_surface(points, dims, bcname, Val(D))
    conn =
        reshape([linear_vertex_index(Val(D), dims, p) for p in points], n_nodes_by_elt, :)
    cells = [collect(c) for c in eachcol(conn)]
    ctype = bcube_entity_to_cgns_entity(D == 3 ? Bcube.Quad4_t() : Bcube.Bar2_t())
    c2t = fill(ctype, length(cells))
    # The corner tuples identify each structured face by its minimum connecting
    # vertex index; reject patches where that key is ambiguous.
    cellids = [minimum_corner_linear_index(Val(D), dims, c) for c in cells]

    (location != "FaceCenter" || allunique(cellids)) ||
        error("Ambiguous structured surface face indices")
    return (; coords, c2t, cells, cellids)
end

"""
    read_eclipps_unstr_geometry(zone, raw, ::Val{D}, spacedim, verbose)

Decode surface element IDs from `SurfacicElementList` after full zone validation.

Return `(; coords, c2t, cells, cellids)` in requested order, using original zone
IDs rather than optional Maia global numbering. The input tree is not mutated.
`D` is the zone topological dimension: `read_zone_unstr` is called for the
`D - 1` patch, and the shift is a compile-time constant.
"""
function read_eclipps_unstr_geometry(zone, raw, ::Val{D}, spacedim, verbose) where {D}
    # Generic FaceCenter structured BC conventions must not leak into the
    # full-zone BC reader. Unstructured sections are all decoded here.
    # Surface lists refer to zone element IDs, never Maia global IDs.
    # A shallow zone view omits that optional metadata without mutating input.
    # The children are copied by an explicit loop: a predicate closure reaching
    # `get_children_from_predicate` keeps a concrete type here, but the copy has
    # to stay a `Vector{CGNSNode}` for `read_zone_unstr` to infer the zone.
    children = CGNS.CGNSNode[]
    for child in get_children(zone)
        get_name(child) == ":CGNS#GlobalNumbering" && continue
        push!(children, child)
    end
    local_zone = CGNS.CGNSNode(get_name(zone), get_value(zone), children, "Zone_t")
    z = read_zone_unstr(local_zone, nothing, D - 1, spacedim, verbose; zone_dim = D)
    coords = z.coords
    cellids = vec(raw)
    c2t, cells = select_eclipps_cells(z, cellids)
    return (; coords, c2t, cells, cellids)
end

"""
    eclipps_node_count(code) -> Int

Number of nodes of the CGNS element `code`.

Explicit branches rather than `nnodes(cgns_entity_to_bcube_entity(code))`: a
runtime `code` turns that call into a `Union` of every supported entity (15
members), above Julia's union-splitting limit, hence a dynamic dispatch that
`--trim=safe` rejects (same reason as `_match_poly_shell`, plan §11.10). Keep the
list in sync with `cgns_entity_to_bcube_entity` (`src/common.jl`).
"""
function eclipps_node_count(code)
    code == 2 && return 1
    code == 3 && return 2
    code == 4 && return 3
    code == 5 && return 3
    code == 6 && return 6
    code == 25 && return 9
    code == 26 && return 10
    code == 7 && return 4
    code == 8 && return 8
    code == 9 && return 9
    code == 10 && return 4
    code == 11 && return 10
    code == 12 && return 5
    code == 14 && return 6
    code == 17 && return 8
    error("Unsupported CGNS element code $code")
end

"""
    select_eclipps_cells(zone, cellids)

Return types and corner lists for the requested original surface element IDs.

`zone` comes from complete `read_zone_unstr` validation with optional global
numbering omitted, so its original cell IDs are sorted. Binary search preserves
the requested order without materializing corner lists for unrequested faces.
Duplicate or absent selections raise errors.
"""
function select_eclipps_cells(zone, cellids)
    positions = map(id -> searchsortedfirst(zone.cell_ln_to_gn, id), cellids)
    (
        allunique(cellids) && all(
            j <= length(zone.cell_ln_to_gn) && zone.cell_ln_to_gn[j] == id for
            (j, id) in zip(positions, cellids)
        )
    ) || error("SurfacicElementList contains duplicate or unknown surface element IDs")

    offsets = Vector{Int}(undef, length(zone.c2t) + 1)
    offsets[1] = 0
    for j in eachindex(zone.c2t)
        offsets[j + 1] = offsets[j] + eclipps_node_count(zone.c2t[j])
    end
    cells = [collect(view(zone.c2n, (offsets[j] + 1):offsets[j + 1])) for j in positions]

    return zone.c2t[positions], cells
end

"""
    linear_components(::Val{D}, dims, id) -> NTuple{D, Int}

Inverse of `linear_vertex_index`: the structured index tuple of linear vertex
`id`.

Written per dimension because `CartesianIndices(Dims(dims))[id]` and the splat
lose the tuple length at compile time (`--trim=safe`, plan §11.10).
"""
linear_components(::Val{1}, dims, id) = (id,)
function linear_components(::Val{2}, dims, id)
    rest = id - 1
    return (mod(rest, dims[1]) + 1, div(rest, dims[1]) + 1)
end
function linear_components(::Val{3}, dims, id)
    rest = id - 1
    i = mod(rest, dims[1]) + 1
    rest = div(rest, dims[1])
    return (i, mod(rest, dims[2]) + 1, div(rest, dims[2]) + 1)
end

"""
    minimum_corner_linear_index(::Val{D}, dims, nodes) -> Int

Linear index of the minimum connecting vertex of one structured surface element.

`nodes` holds the linear vertex IDs of the element corners; a structured face is
identified by the component-wise minimum of its corners (the same key the reader
uses for `FaceCenter` selections).
"""
function minimum_corner_linear_index(::Val{D}, dims, nodes) where {D}
    minimums = ntuple(
        k -> minimum(tuple_at(linear_components(Val(D), dims, id), k) for id in nodes),
        Val(D),
    )
    return linear_vertex_index(Val(D), dims, minimums)
end

"""
    validate_structured_surface(points, dims, bcname, ::Val{D})

Validate ordered structured Bar2/Quad4 corners in logical index space.

Each
element must have distinct complete corners of one elementary exterior edge
or face: exactly one axis fixed at an exterior plane and unit tangential spans.
Consecutive quad corners must share an edge, rejecting crossed cycles. Both
orientations are accepted unchanged; embedding coordinates are irrelevant.
`points` are already bounds-checked `NTuple{D, Int}` corners, `dims` are vertex
dimensions.
Return nothing or raise a contextual error before building a mesh.

The dimension is a type parameter so that indexing a corner tuple at a
structured axis (`tuple_at`) stays concrete.
"""
function validate_structured_surface(points, dims, bcname, ::Val{D}) where {D}
    arity = D == 2 ? 2 : 4
    for (i, corners) in enumerate(Iterators.partition(points, arity))
        low = ntuple(k -> minimum(tuple_at(p, k) for p in corners), Val(D))
        high = ntuple(k -> maximum(tuple_at(p, k) for p in corners), Val(D))
        # Exactly one axis must be fixed: that is the direction of the face.
        fixed = Int[]
        for k in 1:D
            tuple_at(high, k) - tuple_at(low, k) == 0 && push!(fixed, k)
        end
        valid = allunique(corners) && length(fixed) == 1
        if valid
            normal = fixed[1]
            valid = tuple_at(low, normal) in (1, dims[normal])
            for k in 1:D
                k == normal && continue
                valid = valid && (tuple_at(high, k) - tuple_at(low, k) == 1)
            end
            for j in 1:arity
                valid || break
                current = corners[j]
                following = corners[mod1(j + 1, arity)]
                distance = 0
                for k in 1:D
                    distance += abs(tuple_at(current, k) - tuple_at(following, k))
                end
                valid = valid && distance == 1
            end
        end
        valid || error(
            "BC '$bcname': structured surface element $i must be an elementary exterior edge/face with cyclic corners",
        )
    end
    return nothing
end

"""
    eclipps_numeric_values(node, message) -> Vector{Float64}

Return the node value as a flat `Vector{Float64}`, or raise `message`.

Same reasoning as `eclipps_integer_array`: the stored type is matched once, so
the length check and the permutation below stay concrete. `R4`/`I4`/`I8` values
are promotion-converted, the same convention as `get_floats` for coordinates, so
one read yields one concrete mesh-data element type (`--trim=safe`).
"""
function eclipps_numeric_values(node, message)
    value = get_value(node)
    if value isa Vector{Float64}
        return value
    elseif value isa Vector{Float32}
        return Float64.(value)
    elseif value isa Vector{Int32}
        return Float64.(value)
    elseif value isa Vector{Int64}
        return Float64.(value)
    elseif value isa Vector{Int}
        return Float64.(value)
    elseif value isa Matrix{Float64}
        return vec(value)
    elseif value isa Matrix{Float32}
        return Float64.(vec(value))
    elseif value isa Matrix{Int32}
        return Float64.(vec(value))
    elseif value isa Matrix{Int64}
        return Float64.(vec(value))
    elseif value isa Matrix{Int}
        return Float64.(vec(value))
    end
    error(message)
end

"""
    eclipps_datasets(bc, location, pointids, cellids, dims, ::Val{D})

Read named Dirichlet/Neumann arrays into the historical flat dataset dictionaries.

Resolve inherited or explicit locations; explicit selections must be permutations
of the complete target set. Scalar arrays broadcast, local arrays must match
selection length. Preserve numeric values (`R4`/`I4`/`I8` are promoted to
`Float64`, see `eclipps_numeric_values`) and reject name collisions rather than
silently losing one equation group. `location` is the parent BC location;
`pointids` and `cellids` give original IDs in extracted mesh order. `dims` is
`nothing` for unstructured IDs or the structured vertex dimensions. Return
`Dict{String,Dict{String,CGNSFieldData}}`, with flat MeshPointData/MeshCellData
vectors at Vertex/FaceCenter respectively. Changed locations require explicit
selections. Invalid/non-numeric arrays, incomplete selections, unsupported
locations and duplicate dataset/variable names raise errors. Empty groups
are allowed. No solver completeness checks are imposed.
"""
function eclipps_datasets(bc, location, pointids, cellids, dims, ::Val{D}) where {D}
    data = Dict{String, Dict{String, CGNSFieldData}}()
    for dataset in get_children(bc; label = CGNS.BCDataSet_t)
        name = get_name(dataset)
        haskey(data, name) && error("Duplicate BC dataset '$name'")
        loc = eclipps_location(dataset, location)
        loc in ("Vertex", "FaceCenter") ||
            error("Dataset '$name': unsupported GridLocation '$loc'")
        target = loc == "Vertex" ? pointids : cellids
        (loc != "FaceCenter" || allunique(cellids)) ||
            error("Dataset '$name': ambiguous structured surface face indices")
        selection = eclipps_selection(dataset; required = false)
        source = if !isnothing(selection)
            eclipps_indices(selection, dims, Val(D))
        elseif loc != location
            error("Dataset '$name': changed location requires explicit point selection")
        elseif loc == "Vertex"
            target
        else
            eclipps_indices(eclipps_selection(bc), dims, Val(D))
        end
        (length(source) == length(target) && Set(source) == Set(target)) ||
            error("Dataset '$name': selection must cover the complete extracted $(loc) set")
        positions = eclipps_index_map(source)
        permutation =
            source == target ? collect(eachindex(target)) : [positions[id] for id in target]
        # Bcube/VTK dispatches on dictionary value types, not just contents.
        # `CGNSFieldData` is the same concrete union the full-file reader uses,
        # so `get_values` stays statically resolved in the compiled case.
        variables = Dict{String, CGNSFieldData}()
        for groupname in ("DirichletData", "NeumannData")
            group =
                get_child(dataset; name = groupname, label = CGNS.BCData_t, unique = true)
            isnothing(group) && continue
            for array in get_children(group; label = CGNS.DataArray_t)
                variable = get_name(array)
                haskey(variables, variable) && error(
                    "Dataset '$name': duplicate variable '$variable' across BC data groups",
                )
                values = eclipps_numeric_values(
                    array,
                    "Dataset '$name/$variable': expected numeric array",
                )
                n = length(values)
                n in (1, length(source)) || error(
                    "Dataset '$name/$variable': array length $n does not match selection length $(length(source))",
                )
                ordered = n == 1 ? fill(only(values), length(target)) : values[permutation]
                variables[variable] =
                    loc == "Vertex" ? MeshPointData(ordered) : MeshCellData(ordered)
            end
        end
        data[name] = variables
    end
    return data
end
