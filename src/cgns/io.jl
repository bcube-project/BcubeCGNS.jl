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
function node_to_hdf5(handler, handle, path::AbstractString, node::CGNSNode{L}) where {L}
    child_path = cgns_child_path(path, get_name(node))
    path !== "/" && create_cgns_group(handler, handle, child_path)
    write_cgns_attribute(handler, handle, child_path, "label", enum_to_string(L), "C1", 33)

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
    name = read_cgns_attribute(handler, handle, path, "name")
    label = read_cgns_attribute(handler, handle, path, "label")

    data = read_data(handler, handle, path)

    cgnsChildrenNames = filter(
        k -> is_cgns_node(handler, handle, cgns_child_path(path, k)),
        list_cgns_members(handler, handle, path),
    )
    children = if length(cgnsChildrenNames) > 0
        map(k -> hdf5_to_node(handler, handle, cgns_child_path(path, k)), cgnsChildrenNames)
    else
        CGNSNode{Empty, Nothing, Nothing}[]
    end

    # Root node get a special treatment
    if path == "/"
        name = "CGNSTree"
        label = CGNS.enum_to_string(CGNS.CGNSTree_t)
    end
    return CGNSNode(name, data, children, label)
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
    data_type = read_cgns_attribute(handler, handle, path, "type")
    data = read_cgns_dataset(handler, handle, data_path)
    if (data_type == "C1") && (data isa AbstractVector)
        return String(UInt8.(data))
    elseif (data_type == "C1") && (data isa AbstractArray)
        x = extract_strings(data)
        return x
    elseif data_type in ("I4", "I8", "R4", "R8")
        return data
    else
        error("Datatype '$(data_type)' with shape '$(typeof(data))' not handled")
    end
end

function extract_strings(array)
    dims = size(array)
    tail_dims = dims[2:end]
    result = Array{String}(undef, tail_dims...)

    for I in CartesianIndices(tail_dims)
        full_index = (Colon(), Tuple(I)...)
        bytes = UInt8.(array[full_index...])

        # Find first 0x00
        pos = findfirst(==(0x00), bytes)

        if pos === nothing
            result[I] = String(bytes)
        else
            result[I] = String(@view bytes[1:(pos - 1)])
        end
    end

    return result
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
            (read_cgns_attribute(handler, handle, path, "label") == "CGNSBase_t")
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
            (read_cgns_attribute(handler, handle, path, "label") == "Zone_t")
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
    return haskey(STRING_TO_CGNS_LABEL, read_cgns_attribute(handler, handle, path, "label"))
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
        CGNSNode{Empty, Nothing, Nothing}[]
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
