module BcubeCGNSWasmExt

using BcubeCGNS

const CGNS = BcubeCGNS.CGNS

struct WasmHDF5IoHandler <: CGNS.AbstractCGNSIoHandler end

# Explicit handler selection allows native backends to keep their file associations.
const WASM_HDF5_HANDLER = WasmHDF5IoHandler()

function request(operation::Int32, path::AbstractString, name::AbstractString = "")
    size = ccall(
        (:request, "cgns_hdf5"),
        Int32,
        (Int32, String, String),
        operation,
        String(path),
        String(name),
    )
    bytes = Vector{UInt8}(undef, abs(size))
    # One scalar import per eight response bytes. No C pointers cross module boundaries.
    for offset in 0:8:(length(bytes) - 1)
        word = ccall((:reply_word, "cgns_hdf5"), UInt64, (Int32,), Int32(offset))
        for index in 0:min(7, length(bytes) - offset - 1)
            bytes[offset + index + 1] = (word >> (8 * index)) % UInt8
        end
    end
    size < 0 && error(String(bytes))
    return bytes
end

function CGNS.open_cgns_file(::WasmHDF5IoHandler, path::AbstractString; mode::Symbol = :r)
    mode === :r || throw(ArgumentError("The Wasm HDF5 backend is read-only"))
    request(Int32(0), path)
    return nothing
end

CGNS.close_cgns_file(::WasmHDF5IoHandler, ::Nothing) = (request(Int32(1), ""); nothing)

function CGNS.is_cgns_group(::WasmHDF5IoHandler, ::Nothing, path::AbstractString)
    only(request(Int32(2), path)) != 0
end

function CGNS.list_cgns_members(::WasmHDF5IoHandler, ::Nothing, path::AbstractString)
    bytes = request(Int32(3), path)
    members = String[]
    start = firstindex(bytes)
    for index in eachindex(bytes)
        if bytes[index] == 0
            push!(members, String(bytes[start:(index - 1)]))
            start = index + 1
        end
    end
    return members
end

function CGNS.has_cgns_dataset(::WasmHDF5IoHandler, ::Nothing, path::AbstractString)
    only(request(Int32(4), path)) != 0
end

function CGNS.has_cgns_attribute(
    ::WasmHDF5IoHandler,
    ::Nothing,
    path::AbstractString,
    name::AbstractString,
)
    only(request(Int32(5), path, name)) != 0
end

function read_array(::Type{T}, bytes, ::Val{N}) where {T, N}
    # The host sends dimensions in Julia order, followed by little-endian data.
    dimensions = ntuple(Val(N)) do index
        offset = 3 + 4 * (index - 1)
        Int(reinterpret(UInt32, bytes[offset:(offset + 3)])[1])
    end
    values = reinterpret(T, bytes[(3 + 4 * N):end])
    return reshape(collect(values), dimensions)
end

function read_array(::Type{T}, bytes) where {T}
    rank = bytes[2]
    rank == 0 && return read_array(T, bytes, Val(0))[]
    rank == 1 && return read_array(T, bytes, Val(1))
    rank == 2 && return read_array(T, bytes, Val(2))
    rank == 3 && return read_array(T, bytes, Val(3))
    throw(ArgumentError("Unsupported HDF5 array rank: $rank"))
end

function read_value(bytes)
    kind = first(bytes)
    kind == 0 && return String(bytes[2:end])
    kind == 1 && return read_array(UInt8, bytes)
    kind == 2 && return read_array(Int8, bytes)
    kind == 3 && return read_array(Int32, bytes)
    kind == 4 && return read_array(Int64, bytes)
    kind == 5 && return read_array(Float32, bytes)
    kind == 6 && return read_array(Float64, bytes)
    throw(ArgumentError("Unsupported HDF5 datatype: $kind"))
end

function CGNS.read_cgns_attribute(
    ::WasmHDF5IoHandler,
    ::Nothing,
    path::AbstractString,
    name::AbstractString,
)
    read_value(request(Int32(6), path, name))
end

function CGNS.read_cgns_dataset(::WasmHDF5IoHandler, ::Nothing, path::AbstractString)
    read_value(request(Int32(7), path))
end

end
