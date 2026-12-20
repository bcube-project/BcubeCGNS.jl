# Typed value accessors for the decoded CGNS tree.
#
# `CGNSNode.value` is `Any` (see `tree.jl`), so a reader that touched it directly
# would be type-unstable: any operation on the extracted value (`length`, `vec`,
# comparisons, arithmetic) would be a dynamic dispatch, which `--trim=safe`
# refuses (plan §11.6). Every reader therefore goes through one of the accessors
# below, which check the stored type once and return a concrete Julia value.
#
# The accepted types are exactly those the HDF5 and StaticHDF5 backends produce
# for the committed fixtures: `String`, string vectors, `Int32`/`Int64`/`Int`
# vectors and matrices, and `Float64` arrays of rank 1 to 3 (the structured
# fixtures store solution arrays with trailing singleton dimensions). Numeric
# integer arrays are converted to `Int` once, which is the type the decoder
# already used for connectivity, indices and numbering.

"""
    _value_error(node, expected)

Raise an explicit type error for `node`, naming the expected and stored types.

Kept separate so that a failed access is a normal (resolved) `error` call
instead of a dynamic dispatch, and so every accessor reports the node name and
label.
"""
function _value_error(node, expected)
    error(
        "Node '$(get_name(node))' ($(get_label_as_string(node))): expected " *
        "$expected, got $(typeof(get_value(node)))",
    )
end

"""
    get_floats(node) -> Vector{Float64}

Return the node value as a flat `Vector{Float64}`.

Accepts rank 1 to 3 `Float64` arrays and flattens them in column-major order
(the CGNS/structured i-fastest order used by `flatten_struct_to_unstr`).
`Float32` (`R4`) arrays are promotion-converted, so a decoded mesh and its
fields are always `Float64`; this is exact and keeps a single concrete element
type for the whole decode path. Any other stored type is an error.
"""
function get_floats(node)
    value = get_value(node)
    if value isa Vector{Float64}
        return value
    elseif value isa Matrix{Float64}
        return vec(value)
    elseif value isa Array{Float64, 3}
        return vec(value)
    elseif value isa Vector{Float32}
        return Float64.(value)
    elseif value isa Matrix{Float32}
        return Float64.(vec(value))
    elseif value isa Array{Float32, 3}
        return Float64.(vec(value))
    end
    _value_error(node, "a floating-point array")
end

"""
    get_float_matrix(node) -> Matrix{Float64}

Return the node value as a `Matrix{Float64}` (rank-2 `Float64` data only).
"""
function get_float_matrix(node)
    value = get_value(node)
    value isa Matrix{Float64} || _value_error(node, "a Float64 matrix")
    return value::Matrix{Float64}
end

"""
    get_ints(node) -> Vector{Int}

Return the node value as a flat `Vector{Int}`.

Accepts `Int32`/`Int64`/`Int` vectors and matrices (matrices are flattened in
column-major order, which is the stored order; CGNS stores some index arrays as
one-column or one-row matrices) and converts them to `Int`. The conversion is
done here (and not by each caller) so that connectivity, element ranges, offsets
and numbering share a single element type.
"""
function get_ints(node)
    value = get_value(node)
    if value isa Vector{Int32}
        return Int.(value)
    elseif value isa Vector{Int64}
        return Int.(value)
    elseif value isa Vector{Int}
        return value
    elseif value isa Matrix{Int32}
        return Int.(vec(value))
    elseif value isa Matrix{Int64}
        return Int.(vec(value))
    elseif value isa Matrix{Int}
        return vec(value)
    end
    _value_error(node, "an integer vector")
end

"""
    get_int_matrix(node) -> Matrix{Int}

Return the node value as a `Matrix{Int}` (`Int32`/`Int64`/`Int` matrices only).
"""
function get_int_matrix(node)
    value = get_value(node)
    if value isa Matrix{Int32}
        return Int.(value)
    elseif value isa Matrix{Int64}
        return Int.(value)
    elseif value isa Matrix{Int}
        return value
    end
    _value_error(node, "an integer matrix")
end

"""
    get_string(node) -> String

Return the node value as a `String` (CGNS `C1` data decoded by `read_data`).
"""
function get_string(node)
    value = get_value(node)
    value isa String || _value_error(node, "a String")
    return value::String
end

"""
    get_strings(node) -> Vector{String}

Return the node value as a `Vector{String}`.

CGNS `C1` arrays (for instance the `(32, nsteps)` iterative pointer arrays) are
decoded to a string vector by `read_data`; single strings are rejected so a
scalar/array confusion is reported instead of silently reshaped.
"""
function get_strings(node)
    value = get_value(node)
    value isa Vector{String} || _value_error(node, "a vector of strings")
    return value::Vector{String}
end

"""
    value_as_int(node) -> Int

Return a node value that may be stored either as a scalar or as a one-element
array (CGNS stores `NumberOfSteps` and similar scalars as length-1 datasets).
"""
function value_as_int(node)
    value = get_value(node)
    if value isa Integer && !(value isa Bool)
        return Int(value)
    elseif value isa Vector{Int32} && length(value) == 1
        return Int(value[1])
    elseif value isa Vector{Int64} && length(value) == 1
        return Int(value[1])
    elseif value isa Vector{Int} && length(value) == 1
        return value[1]
    end
    _value_error(node, "an integer scalar")
end

"""
    value_as_float(node) -> Float64

Return a node value stored as a scalar or a one-element `Float64` array.
"""
function value_as_float(node)
    value = get_value(node)
    if value isa Real
        return Float64(value)
    elseif value isa Vector{Float64} && length(value) == 1
        return value[1]
    elseif value isa Vector{Float32} && length(value) == 1
        return Float64(value[1])
    end
    _value_error(node, "a floating-point scalar")
end

"""
    value_as_string(node) -> String

Return a node value stored as a `String`, rejecting other representations.

The `HDF5`/`StaticHDF5` backends decode fixed-length `C1` data to `String`
already, so no byte-level decoding is needed here. Use this for the
`ZoneType_t`/`GridLocation_t` single-value nodes.
"""
value_as_string(node) = get_string(node)

"""
    value_plain(node)

Return a node value as one of a small set of concrete scalar/array types, for
the few places that must accept any CGNS value (the `ReferenceState` parsing).

Values keep their stored element type and shape: only the *outer* type is
narrowed, so the result can be stored in a heterogeneous `Dict` without making
the whole function type-unstable.
"""
function value_plain(node)
    value = get_value(node)
    if value === nothing
        return nothing
    elseif value isa String
        return value
    elseif value isa Real
        return value
    elseif value isa Vector{Float64} || value isa Vector{Float32}
        return value
    elseif value isa Vector{Int32} || value isa Vector{Int64} || value isa Vector{Int}
        return value
    elseif value isa Vector{String}
        return value
    elseif value isa Matrix{Float64} || value isa Matrix{Float32}
        return value
    elseif value isa Matrix{Int32} || value isa Matrix{Int64} || value isa Matrix{Int}
        return value
    end
    error(
        "Node '$(get_name(node))' ($(get_label_as_string(node))): " *
        "unsupported stored value type $(typeof(value))",
    )
end

"""
    get_string_matrix(node) -> Matrix{String}

Return the node value as a `Matrix{String}`.

Used for the `(MaxNumberOfZones, nsteps)` iterative pointer arrays, which are
multi-dimensional `C1` datasets decoded by `extract_strings`.
"""
function get_string_matrix(node)
    value = get_value(node)
    value isa Matrix{String} || _value_error(node, "a matrix of strings")
    return value::Matrix{String}
end

"""
    get_sizes3(node) -> NTuple{3, Int}

Return the three `Zone_t` sizes `(nvertices, ncells, nbnd)`.

CGNS stores them as a three-integer vector or as a one-row matrix
(`Matrix{Int32}` of shape `(1, 3)` in most committed fixtures); both layouts are
accepted and flattened in column-major order, which is the stored order.
"""
function get_sizes3(node)
    value = get_value(node)
    if value isa Vector{Int32} && length(value) == 3
        return (Int(value[1]), Int(value[2]), Int(value[3]))
    elseif value isa Vector{Int64} && length(value) == 3
        return (Int(value[1]), Int(value[2]), Int(value[3]))
    elseif value isa Vector{Int} && length(value) == 3
        return (value[1], value[2], value[3])
    elseif value isa Matrix{Int32} && length(value) == 3
        v = vec(value)
        return (Int(v[1]), Int(v[2]), Int(v[3]))
    elseif value isa Matrix{Int64} && length(value) == 3
        v = vec(value)
        return (Int(v[1]), Int(v[2]), Int(v[3]))
    elseif value isa Matrix{Int} && length(value) == 3
        v = vec(value)
        return (v[1], v[2], v[3])
    end
    _value_error(node, "three integer sizes")
end

"""
    value_length(node) -> Int

Return the number of stored values of an array-valued node.

Used where only the length is validated (`TimeValues`/`IterationValues` against
`NumberOfSteps`), without committing to the element type.

Every stored array type is handled by its own branch: a single `Array` match
would leave `length`/`prod(size(...))` unresolvable for JuliaC (`--trim=safe`).
"""
function value_length(node)
    value = get_value(node)
    if value isa Vector{Float64}
        return length(value)
    elseif value isa Vector{Float32}
        return length(value)
    elseif value isa Vector{Int32}
        return length(value)
    elseif value isa Vector{Int64}
        return length(value)
    elseif value isa Vector{Int}
        return length(value)
    elseif value isa Vector{String}
        return length(value)
    elseif value isa Matrix{Float64}
        return length(value)
    elseif value isa Matrix{Float32}
        return length(value)
    elseif value isa Matrix{Int32}
        return length(value)
    elseif value isa Matrix{String}
        return length(value)
    elseif value isa Array{Float64, 3}
        return length(value)
    end
    _value_error(node, "an array")
end

"""
    value_first(node)

Return the first stored value of a non-empty array-valued node.

Companion of `value_length` for `ReferenceState` scalars, with one branch per
stored array type so the element access is resolved statically.
"""
function value_first(node)
    value = get_value(node)
    if value isa Vector{Float64}
        return value[1]
    elseif value isa Vector{Float32}
        return value[1]
    elseif value isa Vector{Int32}
        return value[1]
    elseif value isa Vector{Int64}
        return value[1]
    elseif value isa Vector{Int}
        return value[1]
    elseif value isa Vector{String}
        return value[1]
    elseif value isa Matrix{Float64}
        return value[1]
    elseif value isa Matrix{Float32}
        return value[1]
    elseif value isa Matrix{Int32}
        return value[1]
    elseif value isa Matrix{String}
        return value[1]
    elseif value isa Array{Float64, 3}
        return value[1]
    end
    _value_error(node, "an array")
end
