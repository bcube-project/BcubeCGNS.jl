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
    BCUBE_ENTITY_TO_CGNS_ENTITY[T]
end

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

`cgns_mesh_to_bcube_mesh` uses this dimension-restricted mapping instead of
`cgns_entity_to_bcube_entity` so that `map(cgns_cell_entity, c2t)` produces a
vector whose element type is a `Union` of entities *of the same dimension*.
That element type satisfies `E <: Bcube.AbstractEntityType{D}`, so Bcube's `Mesh`
constructor resolves and the decoded mesh type is concrete (plan §6 J4 step 1).
Codes of another dimension are rejected: the zone reader has already selected
only the cells of `D`.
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

# Cell entities of a single topological dimension. `cgns_mesh_to_bcube_mesh`
# builds `Vector{CellEntityD}` (one of these aliases) instead of a `map` result,
# because `map` over a `cgns_cell_entity` `Union` is inferred as
# `Vector{T} where T<:AbstractEntityType{D}`: the element type would stay
# abstract and every `Mesh` component abstract with it (plan §6 J4 step 1).
const CellEntity1D = Union{Bcube.Bar2_t, Bcube.Bar3_t}
const CellEntity2D = Union{
    Bcube.Tri3_t,
    Bcube.Tri6_t,
    Bcube.Tri9_t,
    Bcube.Tri10_t,
    Bcube.Quad4_t,
    Bcube.Quad8_t,
    Bcube.Quad9_t,
}
const CellEntity3D = Union{
    Bcube.Tetra4_t,
    Bcube.Tetra10_t,
    Bcube.Pyra5_t,
    Bcube.Penta6_t,
    Bcube.Hexa8_t,
}

"""
    cgns_cell_entities(codes, ::Val{D})

Map CGNS cell codes of topological dimension `D` to the typed cell-type vector
`Vector{CellEntityD}` used by Bcube's `Mesh` constructor.
"""
function cgns_cell_entities(codes::AbstractVector{<:Integer}, ::Val{1})
    return CellEntity1D[cgns_cell_entity(code, Val(1)) for code in codes]
end

function cgns_cell_entities(codes::AbstractVector{<:Integer}, ::Val{2})
    return CellEntity2D[cgns_cell_entity(code, Val(2)) for code in codes]
end

function cgns_cell_entities(codes::AbstractVector{<:Integer}, ::Val{3})
    return CellEntity3D[cgns_cell_entity(code, Val(3)) for code in codes]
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
