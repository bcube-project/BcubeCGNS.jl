"""
    AbstractCGNSType

Represent the root of the CGNS type hierarchy.
"""
abstract type AbstractCGNSType end

abstract type AbstractCGNSNode <: AbstractCGNSType end

# Note : I'm not sure the @enum is the good solution. Maybe an `AbstractCGNSLabel` and several `struct`
# would be better?
@enum CGNSLabel begin
    AdditionalExponents_t
    AdditionalFamilyName_t
    AdditionalUnits_t
    ArbitraryGridMotion_t
    Area_t
    AverageInterface_t
    Axisymmetry_t
    BaseIterativeData_t
    BC_t
    BCData_t
    BCDataSet_t
    BCProperty_t
    CGNSBase_t
    CGNSLibraryVersion_t
    CGNSTree_t
    ChemicalKineticsModel_t
    ConvergenceHistory_t
    DataArray_t
    DataConversion_t
    DataClass_t
    DimensionalExponents_t
    DimensionalUnits_t
    DiscreteData_t
    Descriptor_t
    Elements_t
    EMConductivityModel_t
    EMElectricFieldModel_t
    EMMagneticFieldModel_t
    Family_t
    FamilyBC_t
    FamilyBCDataSet_t
    FamilyName_t
    FlowEquationSet_t
    FlowSolution_t
    GasModel_t
    GeometryEntity_t
    GeometryFile_t
    GeometryFormat_t
    GeometryReference_t
    GoverningEquations_t
    Gravity_t
    GridConnectivity_t
    GridConnectivity1to1_t
    GridConnectivityProperty_t
    GridConnectivityType_t
    GridCoordinates_t
    GridLocation_t
    IndexArray_t
    IndexRange_t
    IntegralData_t
    ParticleBreakupModel_t
    ParticleCollisionModel_t
    ParticleCoordinates_t
    ParticleEquationSet_t
    ParticleForceModel_t
    ParticleGoverningEquations_t
    ParticlePhaseChangeModel_t
    ParticleSolution_t
    ParticleWallInteractionModel_t
    ParticleZone_t
    Periodic_t
    PointList_t
    Ordinal_t
    OversetHoles_t
    ReferenceState_t
    RigidGridMotion_t
    RotatingCoordinates_t
    Rind_t
    SimulationType_t
    ThermalConductivityModel_t
    ThermalRelaxationModel_t
    TurbulenceClosure_t
    TurbulenceModel_t
    UserDefinedData_t
    ViscosityModel_t
    WallFunction_t
    Zone_t
    ZoneBC_t
    ZoneGridConnectivity_t
    ZoneIterativeData_t
    ZoneSubRegion_t
    ZoneType_t
    Empty
end

const STRING_TO_CGNS_LABEL = Dict(
    "AdditionalExponents_t" => AdditionalExponents_t,
    "AdditionalFamilyName_t" => AdditionalFamilyName_t,
    "AdditionalUnits_t" => AdditionalUnits_t,
    "ArbitraryGridMotion_t" => ArbitraryGridMotion_t,
    "Area_t" => Area_t,
    "AverageInterface_t" => AverageInterface_t,
    "Axisymmetry_t" => Axisymmetry_t,
    "BaseIterativeData_t" => BaseIterativeData_t,
    "BC_t" => BC_t,
    "BCData_t" => BCData_t,
    "BCDataSet_t" => BCDataSet_t,
    "BCProperty_t" => BCProperty_t,
    "CGNSBase_t" => CGNSBase_t,
    "CGNSLibraryVersion_t" => CGNSLibraryVersion_t,
    "CGNSTree_t" => CGNSTree_t,
    "ChemicalKineticsModel_t" => ChemicalKineticsModel_t,
    "ConvergenceHistory_t" => ConvergenceHistory_t,
    "DataArray_t" => DataArray_t,
    "DataConversion_t" => DataConversion_t,
    "DataClass_t" => DataClass_t,
    "DimensionalExponents_t" => DimensionalExponents_t,
    "DimensionalUnits_t" => DimensionalUnits_t,
    "DiscreteData_t" => DiscreteData_t,
    "Descriptor_t" => Descriptor_t,
    "Elements_t" => Elements_t,
    "EMConductivityModel_t" => EMConductivityModel_t,
    "EMElectricFieldModel_t" => EMElectricFieldModel_t,
    "EMMagneticFieldModel_t" => EMMagneticFieldModel_t,
    "Family_t" => Family_t,
    "FamilyBC_t" => FamilyBC_t,
    "FamilyBCDataSet_t" => FamilyBCDataSet_t,
    "FamilyName_t" => FamilyName_t,
    "FlowEquationSet_t" => FlowEquationSet_t,
    "FlowSolution_t" => FlowSolution_t,
    "GasModel_t" => GasModel_t,
    "GeometryEntity_t" => GeometryEntity_t,
    "GeometryFile_t" => GeometryFile_t,
    "GeometryFormat_t" => GeometryFormat_t,
    "GeometryReference_t" => GeometryReference_t,
    "GoverningEquations_t" => GoverningEquations_t,
    "Gravity_t" => Gravity_t,
    "GridConnectivity_t" => GridConnectivity_t,
    "GridConnectivity1to1_t" => GridConnectivity1to1_t,
    "GridConnectivityProperty_t" => GridConnectivityProperty_t,
    "GridConnectivityType_t" => GridConnectivityType_t,
    "GridCoordinates_t" => GridCoordinates_t,
    "GridLocation_t" => GridLocation_t,
    "IndexArray_t" => IndexArray_t,
    "IndexRange_t" => IndexRange_t,
    "IntegralData_t" => IntegralData_t,
    "ParticleBreakupModel_t" => ParticleBreakupModel_t,
    "ParticleCollisionModel_t" => ParticleCollisionModel_t,
    "ParticleCoordinates_t" => ParticleCoordinates_t,
    "ParticleEquationSet_t" => ParticleEquationSet_t,
    "ParticleForceModel_t" => ParticleForceModel_t,
    "ParticleGoverningEquations_t" => ParticleGoverningEquations_t,
    "ParticlePhaseChangeModel_t" => ParticlePhaseChangeModel_t,
    "ParticleSolution_t" => ParticleSolution_t,
    "ParticleWallInteractionModel_t" => ParticleWallInteractionModel_t,
    "ParticleZone_t" => ParticleZone_t,
    "Periodic_t" => Periodic_t,
    "PointList_t" => PointList_t,
    "Ordinal_t" => Ordinal_t,
    "OversetHoles_t" => OversetHoles_t,
    "ReferenceState_t" => ReferenceState_t,
    "RigidGridMotion_t" => RigidGridMotion_t,
    "RotatingCoordinates_t" => RotatingCoordinates_t,
    "Rind_t" => Rind_t,
    "SimulationType_t" => SimulationType_t,
    "ThermalConductivityModel_t" => ThermalConductivityModel_t,
    "ThermalRelaxationModel_t" => ThermalRelaxationModel_t,
    "TurbulenceClosure_t" => TurbulenceClosure_t,
    "TurbulenceModel_t" => TurbulenceModel_t,
    "UserDefinedData_t" => UserDefinedData_t,
    "ViscosityModel_t" => ViscosityModel_t,
    "WallFunction_t" => WallFunction_t,
    "Zone_t" => Zone_t,
    "ZoneBC_t" => ZoneBC_t,
    "ZoneGridConnectivity_t" => ZoneGridConnectivity_t,
    "ZoneIterativeData_t" => ZoneIterativeData_t,
    "ZoneSubRegion_t" => ZoneSubRegion_t,
    "ZoneType_t" => ZoneType_t,
)

"""
    CGNSNode <: AbstractCGNSNode

Store a named CGNS node with its label, value and children.

The node type is deliberately **not** parameterized by its label, value or child
container, so that every node of a decoded tree has the same concrete type
`CGNSNode` and `get_children(node)` returns a `Vector{CGNSNode}` of concrete
elements. This is what makes every tree walk statically typed: with the label as
a type parameter (`CGNSNode{L, V, C}`) the children container is an abstract
`Vector{CGNSNode}`, every access is a dynamic dispatch, and `--trim=safe`
refuses the whole decoder (plan §11.6 cause 2, §6 J4 step 2).

The price is that the label and the value are runtime properties:

- `label` is a `CGNSLabel` field (`get_label`), compared at runtime by the
  child lookups instead of selected by dispatch;
- `value` stays `Any` so that a backend can store whatever it decodes, and the
  readers narrow it with the typed accessors of `accessors.jl`
  (`get_floats`, `get_ints`, `get_string`, ...). Typed accessors keep the
  values concrete at every use site without constraining what the tree accepts.
"""
struct CGNSNode <: AbstractCGNSNode
    name::String
    value::Any
    children::Vector{CGNSNode}
    label::CGNSLabel
end

get_name(node::CGNSNode) = node.name
get_label(node::CGNSNode) = node.label
get_label_as_string(node::CGNSNode) = string(node.label)
get_children(node::CGNSNode) = node.children
get_value(node::CGNSNode) = node.value

"""
    CGNSNode(name, value, children, label)

Build a node from a label name (`"DataArray_t"`, `"Zone_t"`, ...) or a
`CGNSLabel`, and from any iterable of children (converted to a
`Vector{CGNSNode}`). An unknown label name raises a `KeyError`, as before.
"""
function CGNSNode(
    name::AbstractString,
    value,
    children,
    label::Union{AbstractString, CGNSLabel},
)
    _label = label isa CGNSLabel ? label : STRING_TO_CGNS_LABEL[String(label)]
    return CGNSNode(String(name), value, convert(Vector{CGNSNode}, children), _label)
end
