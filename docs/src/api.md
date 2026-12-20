# API reference

## CGNS file I/O

Load a backend before calling Bcube's filename-based I/O interface. These
methods document the arguments specific to the CGNS backend.

```@docs
Bcube.read_file(::BcubeCGNS.AbstractCGNSIoHandler, ::String)
Bcube.write_file(::BcubeCGNS.AbstractCGNSIoHandler, ::String, ::Bcube.AbstractMesh, ::Bcube.AbstractFESpace, ::Any, ::Integer, ::Real)
```

## Eclipps surface extraction

```@docs
BcubeCGNS.extract_surf_from_eclipps(::String, ::Any)
```

## Typed entry points for JuliaC

See the [JuliaC guide](juliac.md) for backend selection and regression cases.

```@docs
BcubeCGNS.read_file_dim
Bcube.read_mesh(::BcubeCGNS.CGNS.AbstractCGNSIoHandler, ::String, ::Val)
BcubeCGNS.extract_surf_from_eclipps_dim
```
