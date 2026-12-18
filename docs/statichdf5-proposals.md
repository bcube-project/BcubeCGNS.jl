# StaticHDF5.jl: issues found while porting a CGNS backend

Findings from implementing `BcubeCGNSStaticHDF5Ext` (a CGNS-1.2-style reader and
writer on top of `StaticHDF5`, with read/write parity against `HDF5.jl` checked
by `test/static_hdf5/`). The first two items are defects or missing bindings that
cost real debugging time; the third block is a wish list of high-level helpers
whose absence forced a large amount of low-level `ccall` code in the extension.

Versions used: `StaticHDF5` `0.1.0` (rev `main`), `HDF5_jll` `1.14.6+0`,
Julia 1.13.

## 1. Defects and missing bindings

### 1.1 `H5I_UNINIT` is not exposed

`StaticHDF5.API` exposes the `H5I_*` type-class constants but not
`H5I_UNINIT` (`-1`), the sentinel returned by `H5Oopen`/`H5Dopen` on failure and
the value `H5I_type` guards compare against. The extension uses `0` as a
sentinel, which works only because `HDF5_jll` is built with assertions disabled.

Suggestion: export `H5I_UNINIT`, or provide an `is_valid_id(id)` helper.

### 1.2 Creation-order tracking is not reachable from the high-level API

`H5Literate`/`H5Lget_info` in `H5_INDEX_CRT_ORDER` mode only work on groups
created with `H5P_SET_LINK_CREATION_ORDER` (and, for `H5_INDEX_CRT_ORDER`
iteration over attributes, `H5P_SET_ATTR_CREATION_ORDER`). `StaticHDF5` has
`h5p_set_link_creation_order`, so the low-level path works, but
`create_file`/`create_group` offer no `track_order` keyword, so every caller has
to reach into `StaticHDF5.API` and set it on the FCPL *and* on the GCPL of every
group it creates.

Also worth documenting, because it is the configuring detail that a caller is
most likely to get wrong:

- HDF5's own default is **link tracking without indexing**
  (`H5P_CRT_ORDER_TRACKED` but not `H5P_CRT_ORDER_INDEXED`), which is not enough
  for ordered iteration.
- `HDF5_jll`'s `H5Literate` in `H5_INDEX_CRT_ORDER` mode does **not** error on a
  group that lacks the index; it silently returns name order. A caller comparing
  two backends therefore sees identical content in a different order, with no
  diagnostic. (`HDF5.jl` fails loudly in the same situation, through
  `H5Pget_link_creation_order`/`H5Pget_attr_creation_order`.)
- Both link **and** attribute creation order must be tracked for `HDF5.jl` to
  read a group in creation order (`HDF5.get_track_order` returns `0` unless both
  bits are set).

Suggestion: `create_file(path; track_order = false)` and
`create_group(obj, name; track_order = false)`, both setting the link *and*
attribute bits on the plist they already build, plus a `get_track_order(obj)`
mirror of `HDF5.get_track_order`.

## 2. High-level API gaps that forced low-level code

Each of these is implemented in the extension with raw `StaticHDF5.API` calls.
They are all thin wrappers over functions `StaticHDF5` already binds.

| Need | Low-level pieces currently used | Suggested helper |
| --- | --- | --- |
| Fixed-length string datatype (`C1`, size `n`) | `h5t_copy`, `h5t_set_size`, `h5t_set_strpad`, `h5t_set_cset` | `fixed_string_datatype(n)` |
| Attribute lifecycle | `h5a_create`, `h5a_open`, `h5a_read`, `h5a_write`, `h5a_get_space`, `h5a_get_type`, `h5a_close`, `H5Aexists` | `create_attribute`/`read_attribute`/`has_attribute`/`delete_attribute`, including fixed-string values |
| Shapes and types of an open dataset | `h5s_get_simple_extent_dims`, `h5t_get_class`, `h5t_get_size`, `h5t_get_cset` | an `H5DatasetInfo` struct |
| Reading a dataset as a Julia array | as above, plus `h5d_read` | extend `read_object` (it currently covers only what the tests exercised) |
| Removing a member | `H5Ldelete` via `h5l_delete` plus a type check | `delete_object(obj, name)` |
| Scoped closing | manual `try`/`finally` on every id | `do`-block `open_file`/`open_group` |

One behavioural note on `write_object`: a `Vector{String}` is written as
**variable-length** strings. CGNS needs fixed-length (`C1`) string datasets, so
the extension builds the datatype by hand; a `fixed_length_strings` option on
`write_object` would remove that duplication.

Random-access update works with what is already exported: `open_file(path,
READ_WRITE)` plus `h5l_delete`/`h5d_create` cover the CGNS `collection_append`
path (BcubeCGNS, plan J7), which deletes a dataset and recreates it with the same
name. The only thing still hand-rolled there is the open/close pairing, which the
`do`-block `open_file` suggested above would remove.

## 3. Documentation suggestions

- State which `HDF5_jll` version range is supported: `HDF5_jll = "1"` is very
  permissive, and `H5Oget_info`/`H5Oget_info1` differ across the 1.x line.
- Note that the native float datatype's equality with the IEEE predefined types
  depends on the libhdf5 build. `H5T_NATIVE_FLOAT == H5T_IEEE_F32LE` is **false**
  with `HDF5_jll 1.14`, so "is this file IEEE or native" cannot be answered by
  identity alone; a small `native_float_format()` helper returning
  `:IEEE_LITTLE_32`/`:NATIVE_32`-style tags would make the answer portable.
