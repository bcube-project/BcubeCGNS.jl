"""
    Bcube.write_file(::CGNSJLD2IoHandler, basename, mesh, ... ; collection_append, kwargs...)

Stub for the JLD2 writer (plan decision #6).

Always raises `error("not implemented yet")`: the JLD2 backend is read-only.
Ordinary CGNS output must go through an HDF5 backend (`.cgns`/`.h5`/`.hdf`).
"""
function Bcube.write_file(
    ::CGNSJLD2IoHandler,
    basename::String,
    mesh::Bcube.AbstractMesh,
    vars::Dict{String, F} = Dict{String, Bcube.AbstractLazy}(),
    U_export::Bcube.AbstractFESpace = SingleFESpace(FunctionSpace(:Lagrange, 1), mesh),
    it::Integer = -1,
    time::Real = 0.0;
    collection_append = false,
    kwargs...,
) where {F <: Bcube.AbstractLazy}
    error("not implemented yet")
end
