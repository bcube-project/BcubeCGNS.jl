"""
    CGNSJLD2IoHandler <: BcubeCGNS.CGNS.AbstractCGNSIoHandler

Stateless backend handler for the `JLD2.jl` backend.

The JLD2 backend decodes/encodes a JLD2-encoded CGNS tree directly (it does not
use the HDF5 path contract), so it dispatches on its own handler type.
"""
struct CGNSJLD2IoHandler <: BcubeCGNS.CGNS.AbstractCGNSIoHandler end

Bcube._filename_to_handler(::Val{:jld2}) = CGNSJLD2IoHandler()

"""
    Node{T}

Wrap a JLD2 group together with its name and CGNS attributes.

The wrapper provides attribute access without retaining the parent group.
"""
struct Node{T}
    node::T
    name::String
    attrs::Dict{Symbol, String}
end

get_wrapped_node(n::Node) = n.node

get_attribute(n::Node, name::Symbol) = haskey(n.attrs, name) ? n.attrs[name] : nothing

# `label`, `name` and `type` are the three CGNS attributes kept by
# `parse_attributes`.
get_cgns_type(n::Node) = get_attribute(n, :label)
get_data_type(n::Node) = get_attribute(n, :type)
get_cgns_name(n::Node) = get_attribute(n, :name)
get_name(n::Node) = n.name

"""
    Node(root::JLD2.JLDFile)

Wrap the root of an open JLD2 file, with the attributes stored on the file.
"""
function Node(root::JLD2.JLDFile)
    attrs = parse_attributes(root, "")
    return Node{typeof(root)}(root, "root", attrs)
end

"""
    Node(parent, node_name::String)

Wrap the child group `node_name` of `parent` (a JLD2 file/group) and its
attributes.
"""
function Node(parent, node_name::String)
    attrs = parse_attributes(parent, node_name)
    node = parent[node_name]
    return Node{typeof(node)}(parent[node_name], node_name, attrs)
end

Node(parent::Node, node_name::String) = Node(get_wrapped_node(parent), node_name)

"""
    parse_attributes(parent, node_name)

Return the CGNS `name`/`label`/`type` attributes of `node_name` under `parent`.

Only these three keys are kept, and the value is cut at the first NUL byte,
because JLD2 may keep the CGNS fixed-length string padding.
"""
function parse_attributes(parent, node_name)
    raw_attrs = JLD2.load_attributes(parent, node_name)
    attrs = Dict{Symbol, String}()
    attrs_keys = (:name, :label, :type)
    for (key, val) in raw_attrs
        if key in attrs_keys
            attrs[key] = first(split(val, "\0"))
        end
    end
    return attrs
end

"""
    jld2_get_value(n::Node)

Read a JLD2 node's `" data"` dataset using its CGNS datatype attribute.

The runtime `type` attribute (`C1`, `I4`, `I8`, `R4`, `R8`) determines whether
the result is a `String` or a numeric array. Any other datatype is an error.
"""
function jld2_get_value(n::Node)
    data_type = get_data_type(n)
    data = get_wrapped_node(n)[" data"]
    if data_type == "C1"
        return String(UInt8.(data))
    elseif data_type in ("I4", "I8", "R4", "R8")
        return data
    else
        error("Datatype '$(data_type)' not handled")
    end
end

function jld2_get_child(parent; name = "", type = "")
    for child_name in keys(get_wrapped_node(parent))
        child = Node(parent, child_name)
        child_match(child, name, type) && (return child)
    end
    return nothing
end

function jld2_get_children(parent; name = "", type = "")
    filtered = filter(
        child_name -> child_match(Node(parent, child_name), name, type),
        keys(get_wrapped_node(parent)),
    )
    map(child_name -> Node(parent, child_name), filtered)
end

"""
    child_match(node::Node, name_filter = "", type_filter = "")

Return whether `node` satisfies the filters used by `jld2_get_child` and
`jld2_get_children`.

This name was missing from the extension (`CGNS.child_match`, left over after
the JLD2 code moved out of the core, did not resolve, so every JLD2 group
enumeration raised `UndefVarError`). An empty filter means "no constraint":

- `name`: matches the JLD2 group name `get_name(node)`;
- `type`: matches the CGNS `label` attribute `get_cgns_type(node)`.
"""
function child_match(node::Node, name_filter = "", type_filter = "")
    (name_filter == "" || get_name(node) == name_filter) &&
        (type_filter == "" || get_cgns_type(node) == type_filter)
end
