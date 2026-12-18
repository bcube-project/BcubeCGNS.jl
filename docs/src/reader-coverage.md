# Reader support and limitations

The HDF5 `Bcube.read_file` reader supports one CGNS base and one zone.

| Area | Supported inputs and limits |
| --- | --- |
| Base and zone | One CGNS base and one zone. Domain selection is unavailable. |
| Coordinates | Cartesian axes with consecutive axis names and matching array lengths. |
| Unstructured zones | Fixed-arity elements and MIXED sections with modern offsets or legacy streams. |
| Structured zones | BAR_2, QUAD_4 and HEXA_8 meshes with Vertex and directional boundary lists or ranges. |
| Solution fields | Full-zone Vertex and CellCenter fields. Use `varnames` to select fields. Vertex is the default location. |
| Unstructured boundaries | Vertex lists and ranges, 2D EdgeCenter selections, and FaceCenter or legacy CellCenter element selections. |
| Polyhedral sections | NGON/NFACE encodings for the supported shapes listed below. |
| Eclipps | Extract one boundary from a structured or unstructured zone. See [Eclipps conventions](eclipps-conventions.md). |

Fixed-arity element codes include NODE, BAR_2/3, TRI_3/6/9/10, QUAD_4/8/9,
TETRA_4/10, PYRA_5, PENTA_6 and HEXA_8.

Selected cells in a zone must use a single geometric order. A zone can
mix, for example, TRI_3 and QUAD_4 in 2D, but mixing TRI_3 and QUAD_8 is
rejected. Pass `geometric_order = Val(O)` to check the selected cells against
an expected order. A face shared by more than two cells is rejected.
Exterior faces may be untagged. Hanging nodes are outside the conformity
check.

## Field and boundary association

Full-zone Vertex and CellCenter arrays must match the zone's vertex/cell count.
Cells follow increasing original element IDs; structured arrays flatten with i
fastest. Compact cell-field ordering for boundary-first or interspersed element
numbering preserves the existing reader's compatibility convention.

Lower-dimensional unstructured extraction supports mesh-only reads and full-zone
Vertex arrays. Requested CellCenter arrays are rejected because they belong to
the original zone cells; no volume-to-surface projection is performed. Partial
solutions, rind and general face-centered FlowSolutions are unsupported.

Vertex BCs use per-patch node-set semantics. Explicit element selections must
match exterior mesh faces exactly. Patches sharing a family produce one public
boundary name; each patch resolves independently before its faces are unioned.
Reported nodes retain first occurrence in the decoded patches. Overlapping
boundary names retain Bcube's first-boundary precedence. Empty ZoneBC containers
are accepted.

## Stored timesteps

`timestep=k` selects the kth stored step, one-based, independently of physical
time values and child order. `timestep=:latest` selects the last stored step.
Files with iterative metadata require a selection, including mesh-only reads.
Without iterative metadata, `timestep=nothing` reads all present FlowSolutions;
`:latest` does the same with a warning, and integer indices are rejected.
Malformed metadata never uses this fallback.

Grid and solution pointers resolve exact names. Without a pointer, at most one
grid/solution can be treated as constant. Null solution pointers yield no fields;
Null grids cannot yield a mesh. Bare and base-qualified zone names are supported;
activation counts and pointers must agree. Inactive zones, motion transforms,
selected grid-connectivity pointers and changing topology are unsupported.

## NGON/NFACE limits

Modern zero-based ElementStartOffset arrays are required. NGON loops must form
convex planar TRI/QUAD faces. Signed NFACE references must form oriented,
convex, nonzero-volume TETRA/PYRA/PENTA/HEXA shells.
Arbitrary polygons/polyhedra, concave cells, warped faces, open or inconsistent
shells, nonmanifold reuse and legacy count-prefixed streams are rejected.
MIXED sections reject embedded NGON/NFACE and unsupported codes, including in
unselected records. Ordinary fixed-arity cells do not receive these polyhedral
geometry checks.

## StaticHDF5 backend

Load `StaticHDF5` to read, write or append CGNS files, including from
[JuliaC programs](juliac.md). Use one HDF5 backend per process.
