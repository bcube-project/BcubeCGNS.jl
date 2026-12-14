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

cgns_entity_to_bcube_entity(code::Integer) = CGNS_ENTITY_TO_BCUBE_ENTITY[code]()

function is_volumic_entity(code::Integer, topo_dim)
    Bcube.topodim(cgns_entity_to_bcube_entity(code)) == topo_dim
end

"""
    is_volumic_entity(obj, topo_dim)

Return whether an Elements node contains entities of dimension `topo_dim`.
"""
function is_volumic_entity(obj, topo_dim)
    @assert get_cgns_type(obj) == "Elements_t"
    code, _ = get_value(obj)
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
