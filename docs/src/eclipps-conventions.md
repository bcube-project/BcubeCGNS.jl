# Eclipps surface extraction

Use `BcubeCGNS.extract_surf_from_eclipps` to extract a named boundary from a
single-zone CGNS-ECLIPPS file. Pass the boundary node name as it appears
under `ZoneBC`.

```julia
using BcubeCGNS, HDF5

result = BcubeCGNS.extract_surf_from_eclipps("icing.cgns", "Wall#01")
surface = result.mesh
datasets = result.data
reference_state = result.refState
```

For iterative files, select a stored step with `timestep=1` or
`timestep=:latest`. See [stored timesteps](reader-coverage.md#Stored-timesteps)
for selection rules.

## Supported inputs

- Structured and unstructured surfaces with a `SurfacicElementList`.
- Vertex and FaceCenter datasets. An omitted dataset location inherits the
  boundary location.
- Dirichlet and Neumann quantities. A one-entry array applies to the whole
  selection. Explicit selections must cover the entire extracted set of
  vertices or faces.
- One geometric order per extracted surface. Pass `geometric_order=Val(O)`
  to require order `O`.

## Returned data

Surface cells follow the order and orientation recorded in the file.
`result.data[dataset][variable]` is a `MeshPointData` for Vertex data or a
`MeshCellData` for FaceCenter data. Values are aligned with the extracted
mesh and returned as `Float64`, with the original units. Dirichlet and Neumann
variables within a dataset must have distinct names.
