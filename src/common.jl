# CGNS ElementType_t codes for variable-arity sections.
const CGNS_MIXED = 20
const CGNS_NGON_n = 22
const CGNS_NFACE_n = 23

const BCUBE_ENTITY_TO_CGNS_ENTITY = Dict(
    Bcube.Node_t => 2,
    Bcube.Bar2_t => 3,
    Bcube.Bar3_t => 4,
    Bcube.Tri3_t => 5,
    Bcube.Tri6_t => 6,
    Bcube.Tri9_t => 25,
    Bcube.Tri10_t => 26,
    Bcube.Quad4_t => 7,
    Bcube.Quad8_t => 8,
    Bcube.Quad9_t => 9,
    Bcube.Tetra4_t => 10,
    Bcube.Tetra10_t => 11,
    Bcube.Pyra5_t => 12,
    Bcube.Penta6_t => 14,
    Bcube.Hexa8_t => 17,
)
const CGNS_ENTITY_TO_BCUBE_ENTITY = Dict(v => k for (k, v) in BCUBE_ENTITY_TO_CGNS_ENTITY)

function bcube_entity_to_cgns_entity(::T) where {T <: Bcube.AbstractEntityType}
    cgns_element_code(T)
end

"""
    cgns_element_code(::Type{T})

CGNS element code of the Bcube entity type `T`.

An explicit branch chain rather than the `BCUBE_ENTITY_TO_CGNS_ENTITY` lookup:
the dictionary stays for the reverse mapping and for literal types, but a
`Dict{DataType, Int}` lookup on a runtime type object is a dynamic call that
`--trim=safe` refuses (plan §11.6). The writer reaches this function with `T`
bound as a type parameter (see `cgns_element_code_of`).
"""
cgns_element_code(::Type{Bcube.Node_t}) = 2
cgns_element_code(::Type{Bcube.Bar2_t}) = 3
cgns_element_code(::Type{Bcube.Bar3_t}) = 4
cgns_element_code(::Type{Bcube.Tri3_t}) = 5
cgns_element_code(::Type{Bcube.Tri6_t}) = 6
cgns_element_code(::Type{Bcube.Tri9_t}) = 25
cgns_element_code(::Type{Bcube.Tri10_t}) = 26
cgns_element_code(::Type{Bcube.Quad4_t}) = 7
cgns_element_code(::Type{Bcube.Quad8_t}) = 8
cgns_element_code(::Type{Bcube.Quad9_t}) = 9
cgns_element_code(::Type{Bcube.Tetra4_t}) = 10
cgns_element_code(::Type{Bcube.Tetra10_t}) = 11
cgns_element_code(::Type{Bcube.Pyra5_t}) = 12
cgns_element_code(::Type{Bcube.Penta6_t}) = 14
cgns_element_code(::Type{Bcube.Hexa8_t}) = 17

"""
    cgns_entity_to_bcube_entity(code::Integer)

Return the Bcube entity instance matching a CGNS element code.

The mapping is an explicit branch chain rather than a `Dict` lookup followed by
a constructor call: a dictionary lookup yields `DataType`, whose call is a
dynamic dispatch that `--trim=safe` refuses (plan §11.6). With branches the
return type is a closed `Union` of the concrete entity types, from which Julia
can determine every consumer statically.

Unsupported codes raise an error, exactly like the `Dict` lookup did.
"""
function cgns_entity_to_bcube_entity(code::Integer)
    code == 2 && return Bcube.Node_t()
    code == 3 && return Bcube.Bar2_t()
    code == 4 && return Bcube.Bar3_t()
    code == 5 && return Bcube.Tri3_t()
    code == 6 && return Bcube.Tri6_t()
    code == 25 && return Bcube.Tri9_t()
    code == 26 && return Bcube.Tri10_t()
    code == 7 && return Bcube.Quad4_t()
    code == 8 && return Bcube.Quad8_t()
    code == 9 && return Bcube.Quad9_t()
    code == 10 && return Bcube.Tetra4_t()
    code == 11 && return Bcube.Tetra10_t()
    code == 12 && return Bcube.Pyra5_t()
    code == 14 && return Bcube.Penta6_t()
    code == 17 && return Bcube.Hexa8_t()
    error("Unsupported CGNS element code $code")
end

"""
    cgns_cell_entity(code::Integer, ::Val{D})

Return the Bcube cell type matching a CGNS element code known to be a cell of
topological dimension `D`.

The dimension-restricted mapping is used when constructing a typed vector of
cells of one geometric order. Codes of another dimension raise an error.
"""
function cgns_cell_entity(code::Integer, ::Val{1})
    code == 3 && return Bcube.Bar2_t()
    code == 4 && return Bcube.Bar3_t()
    error("CGNS element code $code is not a 1D cell")
end

function cgns_cell_entity(code::Integer, ::Val{2})
    code == 5 && return Bcube.Tri3_t()
    code == 6 && return Bcube.Tri6_t()
    code == 25 && return Bcube.Tri9_t()
    code == 26 && return Bcube.Tri10_t()
    code == 7 && return Bcube.Quad4_t()
    code == 8 && return Bcube.Quad8_t()
    code == 9 && return Bcube.Quad9_t()
    error("CGNS element code $code is not a 2D cell")
end

function cgns_cell_entity(code::Integer, ::Val{3})
    code == 10 && return Bcube.Tetra4_t()
    code == 11 && return Bcube.Tetra10_t()
    code == 12 && return Bcube.Pyra5_t()
    code == 14 && return Bcube.Penta6_t()
    code == 17 && return Bcube.Hexa8_t()
    error("CGNS element code $code is not a 3D cell")
end

"""
    cgns_geometric_order(code::Integer)

Return the geometric order of a supported CGNS cell code.
"""
function cgns_geometric_order(code::Integer)
    code in (3, 5, 7, 10, 12, 14, 17) && return 1
    code in (4, 6, 8, 9, 11) && return 2
    code in (25, 26) && return 3
    throw(ArgumentError("Unsupported CGNS cell code $code"))
end

"""
    check_cgns_cell_order(codes, order)

Require every selected CGNS cell to have the requested geometric order.
"""
function check_cgns_cell_order(codes, order)
    for code in codes
        cell_order = cgns_geometric_order(code)
        cell_order == order || throw(
            ArgumentError(
                "Expected geometric order $order, found CGNS cell code $code of order $cell_order",
            ),
        )
    end
end

cgns_cell_type(::Val{1}, ::Val{1}) = Bcube.Bar2_t
cgns_cell_type(::Val{1}, ::Val{2}) = Bcube.Bar3_t
cgns_cell_type(::Val{2}, ::Val{1}) = Union{Bcube.Tri3_t, Bcube.Quad4_t}
cgns_cell_type(::Val{2}, ::Val{2}) = Union{Bcube.Tri6_t, Bcube.Quad8_t, Bcube.Quad9_t}
cgns_cell_type(::Val{2}, ::Val{3}) = Union{Bcube.Tri9_t, Bcube.Tri10_t}
function cgns_cell_type(::Val{3}, ::Val{1})
    Union{Bcube.Tetra4_t, Bcube.Pyra5_t, Bcube.Penta6_t, Bcube.Hexa8_t}
end
cgns_cell_type(::Val{3}, ::Val{2}) = Bcube.Tetra10_t
function cgns_cell_type(::Val{D}, ::Val{O}) where {D, O}
    throw(ArgumentError("Unsupported geometric order $O for CGNS cells of dimension $D"))
end

"""
    cgns_cell_entities(codes, dim, ::Val{O})

Check that the selected cells have geometric order `O`, then build a vector
whose element type contains only that order and the given topological dimension.
"""
function cgns_cell_entities(
    codes::AbstractVector{<:Integer},
    dim::Val,
    order::Val{O},
) where {O}
    cell_type = cgns_cell_type(dim, order)
    check_cgns_cell_order(codes, O)
    return cell_type[cgns_cell_entity(code, dim) for code in codes]
end

"""
    cgns_cell_entities(codes, dim, ::Nothing)

Select the geometric order from the first cell and validate the rest of the zone.
An empty selection uses the first-order cell type for the given dimension.
"""
function cgns_cell_entities(codes::AbstractVector{<:Integer}, dim::Val, ::Nothing)
    order = isempty(codes) ? 1 : cgns_geometric_order(first(codes))
    order == 1 && return cgns_cell_entities(codes, dim, Val(1))
    order == 2 && return cgns_cell_entities(codes, dim, Val(2))
    return cgns_cell_entities(codes, dim, Val(3))
end

function is_volumic_entity(code::Integer, topo_dim)
    Bcube.topodim(cgns_entity_to_bcube_entity(code)) == topo_dim
end

"""
    is_volumic_entity(obj, topo_dim)

Return whether an Elements node contains entities of dimension `topo_dim`.
"""
function is_volumic_entity(obj, topo_dim)
    get_label(obj) == Elements_t || error("Expected an Elements_t node")
    code = first(get_ints(obj))
    return is_volumic_entity(code, topo_dim)
end

"""
    get_cgns_base(obj)

Return the unique CGNSBase_t node from a decoded tree or base `obj`.

Missing or multiple bases raise an error.
"""
function get_cgns_base(obj)
    get_label(obj) == CGNS.CGNSBase_t && return obj
    cgnsBases = get_children_from_label(obj, CGNS.CGNSBase_t)
    if length(cgnsBases) == 0
        error("Could not find any CGNSBase_t node in the file")
    elseif length(cgnsBases) > 1
        error("The file contains several CGNSBase_t nodes, only one base is supported")
    end
    return first(cgnsBases)
end
