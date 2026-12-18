"""
    cgns_child_path(path::AbstractString, name::AbstractString)

Join a parent CGNS path and a child name into a normalized absolute path.

The root is represented by `"/"`; a child of the root is `"/name"` and deeper
children are `"parent/name"`. No path component may contain `/`.
"""
function cgns_child_path(path::AbstractString, name::AbstractString)
    path == "/" ? "/" * name : path * "/" * name
end

"""
    node_to_hdf5(handler, handle, path, node::CGNSNode)

Write a decoded `CGNSNode` tree below `path` through the backend contract.

The node name becomes a group, its label becomes the fixed-length `label`
attribute, its value (if any) becomes the `" data"` dataset, and children are
written recursively. This mirrors the on-disk CGNS/HDF5 layout and is shared
by every backend.
"""
function node_to_hdf5(handler, handle, path::AbstractString, node::CGNSNode)
    child_path = cgns_child_path(path, get_name(node))
    path !== "/" && create_cgns_group(handler, handle, child_path)
    write_cgns_attribute(
        handler,
        handle,
        child_path,
        "label",
        enum_to_string(get_label(node)),
        "C1",
        33,
    )

    if node.data !== nothing
        write_cgns_dataset(
            handler,
            handle,
            cgns_child_path(child_path, " data"),
            get_value(node),
        )
    end

    for child in get_children(node)
        node_to_hdf5(handler, handle, child_path, child)
    end
    return nothing
end

"""
    hdf5_to_node(handler, handle, path = "/")

Decode the CGNS tree stored at `path` through the backend contract.

The node name and label come from the `name`/`label` attributes, the value from
the `" data"` dataset (decoded by `read_data`), and children are the members
that carry a known CGNS `label`, in stored file order. The root node (`path ==
"/"`) receives the special `CGNSTree`/`CGNSTree_t` identity.
"""
function hdf5_to_node(handler, handle, path::AbstractString = "/")
    name = read_string_attribute(handler, handle, path, "name")
    label = read_string_attribute(handler, handle, path, "label")

    data = read_data(handler, handle, path)

    # Children keep the stored file order. The container is a plain
    # `Vector{CGNSNode}` (one concrete element type), which is what makes the
    # recursive decode and every later tree walk statically typed.
    children = CGNSNode[]
    for member in list_cgns_members(handler, handle, path)
        child_path = cgns_child_path(path, member)
        is_cgns_node(handler, handle, child_path) || continue
        push!(children, hdf5_to_node(handler, handle, child_path))
    end

    # Root node get a special treatment
    if path == "/"
        name = "CGNSTree"
        label = CGNS.enum_to_string(CGNS.CGNSTree_t)
    end
    return CGNSNode(name, data, children, label)
end

"""
    read_string_attribute(handler, handle, path, name) -> String

Read a CGNS attribute that must decode to a `String` (`name`, `label`, `type`).

The backend contract returns any decoded attribute value (`String` for the
fixed-length CGNS strings, numeric arrays for `flags`), so the result is
narrowed here; `read_data` and `hdf5_to_node` then work on a concrete `String`
(`--trim=safe`, plan §6 J4 step 2).
"""
function read_string_attribute(handler, handle, path::AbstractString, name::AbstractString)
    value = read_cgns_attribute(handler, handle, path, name)
    value isa String ||
        error("Attribute '$name' of node '$path' must be a string, got $(typeof(value))")
    return value::String
end

"""
    read_data(handler, handle, path)

Decode the `" data"` dataset at `path` according to the node `type` attribute.

`C1` data is interpreted as bytes: a vector becomes a `String`, a matrix loses
trailing zero padding and yields an array of `String`. Numeric `I4`/`I8`/`R4`/
`R8` data is returned unchanged. A missing `" data"` dataset yields `nothing`.
"""
function read_data(handler, handle, path::AbstractString)
    data_path = cgns_child_path(path, " data")
    has_cgns_dataset(handler, handle, data_path) || return nothing
    data_type = read_string_attribute(handler, handle, path, "type")
    data = read_cgns_dataset(handler, handle, data_path)
    if data_type == "C1"
        # `C1` data is a byte payload: a single vector of bytes is a string and a
        # `(length, n)` matrix is an array of strings. Step-dependent character
        # data such as `ZonePointers` is stored as `(length, n, nsteps)` (CGNS
        # SIDS) and decodes to a `(n, nsteps)` string matrix. The branches narrow
        # the decoded value to a concrete array type before any call on it.
        if data isa Vector{UInt8}
            return String(data)
        elseif data isa Matrix{UInt8}
            return extract_strings(data)
        elseif data isa Array{UInt8, 3}
            return extract_string_matrix(data)
        elseif data isa Vector{Int8}
            return String(UInt8.(data))
        elseif data isa Matrix{Int8}
            return extract_strings(UInt8.(data))
        elseif data isa Array{Int8, 3}
            return extract_string_matrix(UInt8.(data))
        end
        error("C1 node '$path' decoded to $(typeof(data)), expected a byte array")
    elseif data_type in ("I4", "I8", "R4", "R8")
        return data
    else
        error("Datatype '$(data_type)' with shape '$(typeof(data))' not handled")
    end
end

"""
    extract_strings(array::Matrix{UInt8}) -> Vector{String}

Decode a `(length, n)` byte matrix into one `String` per column, dropping
everything from the first NUL byte (CGNS pads `C1` names with NULs).

The result is a `Vector{String}` so that every consumer works on a concrete
element type; the previous implementation built an `Array{String}` whose rank
came from `size(array)[2:end]`, which is not inferable.
"""
function extract_strings(array::Matrix{UInt8})
    result = Vector{String}(undef, size(array, 2))
    for j in axes(array, 2)
        bytes = @view array[:, j]

        # Find first 0x00
        pos = findfirst(==(0x00), bytes)

        if pos === nothing
            result[j] = String(bytes)
        else
            result[j] = String(@view bytes[1:(pos - 1)])
        end
    end

    return result
end

"""
    extract_string_matrix(bytes::Array{UInt8, 3}) -> Matrix{String}

Decode a `(length, n, nsteps)` step-dependent `C1` payload into one string per
`(slot, step)` pair, i.e. an `(n, nsteps)` string matrix.

CGNS stores step-dependent character data with an explicit step axis
(`ZonePointers` is written as `(32, 1, nsteps)`), so the step axis is folded
into the columns of the byte matrix before decoding, then restored by reshaping
the decoded strings (column-major order keeps `(slot, step)` indexing).
"""
function extract_string_matrix(bytes::Array{UInt8, 3})
    folded = reshape(bytes, size(bytes, 1), size(bytes, 2) * size(bytes, 3))
    strings = extract_strings(folded)
    return reshape(strings, size(bytes, 2), size(bytes, 3))
end

"""
    write_cgns_file(filename::String, root::CGNSNode)

Write a decoded CGNS tree to a new HDF5 file for debugging.

The output is not yet CGNS compliant. The file is created through the backend
contract (`create_cgns_file`) and populated by `node_to_hdf5`.
"""
function write_cgns_file(filename::String, root::CGNSNode)
    handler = Bcube._filename_to_handler(filename)
    handle = create_cgns_file(handler, filename)
    try
        node_to_hdf5(handler, handle, "/", root)
    finally
        close_cgns_file(handler, handle)
    end
    return nothing
end

"""
    read_cgns_file(filename::String)

Read a CGNS/HDF5 file and return the decoded tree for its single base or zone.

The active backend handler is resolved from the file extension through
`Bcube._filename_to_handler`, so this convenience entry point works with any
loaded backend.
"""
function read_cgns_file(filename::String)
    handler = Bcube._filename_to_handler(filename)
    return read_cgns_file(handler, filename)
end

"""
    read_cgns_file(handler, filename::String)

Read a CGNS/HDF5 file with an explicit `handler` and return the decoded tree for
its single base or zone.

The unique `CGNSBase_t` is returned, or the unique `Zone_t` when no base is
present (and, if several of either are present, a vector of trees). An error is
raised when neither can be found. Access goes exclusively through the backend
contract, so this helper works with any active backend.
"""
function read_cgns_file(handler, filename::String)
    handle = open_cgns_file(handler, filename)
    try
        return read_cgns_file_root(handler, handle)
    finally
        close_cgns_file(handler, handle)
    end
end

function read_cgns_file_root(handler, handle)
    members = list_cgns_members(handler, handle, "/")
    # Find CGNSBase
    baseKeys = filter(members) do name
        path = cgns_child_path("/", name)
        is_cgns_node(handler, handle, path) &&
            (read_string_attribute(handler, handle, path, "label") == "CGNSBase_t")
    end
    bases = map(key -> hdf5_to_node(handler, handle, cgns_child_path("/", key)), baseKeys)
    if length(bases) == 1
        return first(bases)
    elseif length(baseKeys) > 1
        return bases
    end

    # Find Zone
    zoneKeys = filter(members) do name
        path = cgns_child_path("/", name)
        is_cgns_node(handler, handle, path) &&
            (read_string_attribute(handler, handle, path, "label") == "Zone_t")
    end
    zones = map(key -> hdf5_to_node(handler, handle, cgns_child_path("/", key)), zoneKeys)
    if length(zones) == 1
        return first(zones)
    elseif length(zones) > 1
        return zones
    end

    error("Could not find any CGNSBase or Zone")
end

"""
    is_cgns_node(handler, handle, path)

Return whether the member at `path` is a CGNS node, i.e. it is a group that
carries a `label` attribute whose value is a known CGNS label.

Datasets, groups without `label`, and unknown labels are rejected, which lets
the tree decoder skip the `" data"`/`" hdf5version"` datasets and non-CGNS
metadata stored alongside the CGNS nodes.
"""
function is_cgns_node(handler, handle, path::AbstractString)
    is_cgns_group(handler, handle, path) || return false
    has_cgns_attribute(handler, handle, path, "label") || return false
    return haskey(
        STRING_TO_CGNS_LABEL,
        read_string_attribute(handler, handle, path, "label"),
    )
end

"""
    parse_tree_as_list(tree_as_list)

Construct a CGNS tree from a recursive list of nodes.

Each node is defined by four entries:

- the node name
- the node value
- a list of child nodes
- the node label
"""
function parse_tree_as_list(tree_as_list)
    @assert length(tree_as_list) == 4
    name = tree_as_list[1]
    value = tree_as_list[2]
    children = tree_as_list[3]
    label = tree_as_list[4]
    _children = if length(children) > 0
        map(parse_tree_as_list, children)
    else
        CGNSNode[]
    end
    return CGNSNode(name, value, _children, label)
end

print_tree(tree) = print_tree(stdout, tree)

function print_tree(io, node::CGNSNode, indent::Int = 0)
    pad = "  "^indent
    colorSupported = get(io, :color, false)

    if colorSupported
        print(io, pad)
        printstyled(io, get_name(node); color = :blue)
        print(io, " ")
        printstyled(io, enum_to_string(get_label(node)); color = 0)
    else
        println(io, pad, get_name(node), " ", enum_to_string(get_label(node)))
    end
    if !isnothing(get_value(node))
        print(io, " ", get_value(node))
    end
    print(io, "\n")

    # if node.data !== nothing
    #     print(io, "  data=", summary(node.data))
    # end
    # println(io)

    for child in get_children(node)
        print_tree(io, child, indent + 1)
    end
end
