# Backend-independent textual dump of a decoded CGNS tree.
#
# Shared by `test/static_hdf5/runtests.jl` (StaticHDF5 backend) and the HDF5
# cross-check driver (`test/static_hdf5/hdf5_crosscheck.jl`, run in a separate
# process with HDF5.jl). The dump prints every node's name, label, value type and
# value, one line per fact, so `==` on the resulting vectors proves that two
# backends decoded the same file into the same tree.
#
# Fixture layouts are documented in `test/assets/README.md`; the expected values
# below (cell/node counts, written field values) are the ones already asserted by
# the HDF5 suite (`test/test_write.jl`), reused here so the two backends are
# compared against a single reference.

const CGNS = BcubeCGNS.CGNS

"""
    canonical_lines(tree) -> Vector{String}

Return a canonical, line-based textual rendering of a decoded `CGNSNode` tree.

One line per fact (node name, label, value type, value) in depth-first order,
values formatted with `repr` so the element type stays visible (e.g. `Int32[...]`
vs `Vector{Float64}`). Children are delimited by `begin`/`end` lines rather than
indentation, so the rendering is cheap to stream and needs no depth tracking.
Two backends agree if and only if their `canonical_lines` are equal.
"""
function canonical_lines(tree)
    lines = String[]
    canonical_node!(lines, tree)
    return lines
end

"""
    tree_digest(tree)

SHA-1 of the canonical rendering of `tree` (see `canonical_lines`).

The decoded trees of the large ECLIPPS fixtures are tens of megabytes, so the
committed reference stores this digest (with the node count) rather than the full
rendering. The digest is computed by streaming the very same lines
`canonical_lines` returns, so the two can never drift apart; callers that need a
readable diff call `canonical_lines` directly.
"""
function tree_digest(tree)
    sha = SHA.SHA1_CTX()
    digest_node!(sha, tree)
    return SHA.digest!(sha)
end

# Push one line plus its `\n` into the digest context.
function digest_line!(sha, line)
    (SHA.update!(sha, Vector{UInt8}(line)); SHA.update!(sha, UInt8[0x0a]))
end

# Stream a node (then its children) into `sha`, one line at a time, without ever
# materialising the whole rendering: the large fixtures have millions of lines.
function digest_node!(sha, node)
    digest_line!(sha, string("begin ", repr(CGNS.get_name(node))))
    for line in node_value_lines(node)
        digest_line!(sha, line)
    end
    for child in CGNS.get_children(node)
        digest_node!(sha, child)
    end
    digest_line!(sha, "end")
    return nothing
end

# The label/type/value facts of a single node (name and children handled by the
# walkers, so `canonical_lines` and `tree_digest` share this exact formatting).
function node_value_lines(node)
    value = CGNS.get_value(node)
    lines = [string("label=", repr(string(CGNS.get_label(node))))]
    if value !== nothing
        push!(lines, string("type=", typeof(value)))
        push!(lines, string("value=", repr(value)))
    end
    return lines
end

"""
    sort_siblings(tree) -> tree

Recursively sort each node's children by name.

The two backends can legitimately return the same children in different orders:
`HDF5.jl` only iterates in creation order when a group tracks *both* link and
attribute creation order (`HDF5.get_track_order`), and the committed fixtures
were written by other tools with link-only tracking, so `HDF5.jl` reads them in
name order. `StaticHDF5` drives `H5_INDEX_CRT_ORDER` directly and falls back to
name order per group, but a group that *does* track both is read in creation order
by both. Sorting siblings makes the comparison independent of that difference
while still comparing every node, its label, its value type and its value.
"""
function sort_siblings(tree)
    children = map(sort_siblings, CGNS.get_children(tree))
    sorted = sort(children; by = CGNS.get_name)
    label = string(CGNS.get_label(tree))
    return CGNS.CGNSNode(CGNS.get_name(tree), CGNS.get_value(tree), sorted, label)
end

"""
    count_nodes(tree) -> Int

Return the number of nodes in the tree (root included).
"""
count_nodes(tree) = 1 + sum(count_nodes, CGNS.get_children(tree); init = 0)

function canonical_node!(lines, node)
    push!(lines, string("begin ", repr(CGNS.get_name(node))))
    append!(lines, node_value_lines(node))
    for child in CGNS.get_children(node)
        canonical_node!(lines, child)
    end
    push!(lines, "end")
    return lines
end
