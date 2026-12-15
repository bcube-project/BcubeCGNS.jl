"""
    Bcube.read_file(::CGNSJLD2IoHandler, filepath; domains, varnames, topodim, spacedim, verbose)

Read a single-zone CGNS tree stored in a native JLD2 file (plan decision #17).

This is the legacy JLD2 reader, kept outside the main test suite: it returns
`(; mesh, data)` (no reference state and no timestep selection) and only
supports one `CGNSBase_t` with one unstructured `Zone_t`. Domain selection is
not supported. `varnames` is handed to `jld2_read_zone` (`nothing` means "no
flow solution", `"*"` means "all variables").
"""
function Bcube.read_file(
    ::CGNSJLD2IoHandler,
    filepath::String;
    domains = String[],
    varnames = nothing,
    topodim = 0,
    spacedim = 0,
    verbose = false,
)
    @assert length(domains) == 0 "Reading only some domains is not supported yet (but easy to implement)"

    # Open the file
    f = jldopen(filepath, "r")
    root = Node(f)

    # Find the list of CGNSBase_t
    cgnsBases = jld2_get_children(root; type = "CGNSBase_t")
    if length(cgnsBases) == 0
        error("Could not find any CGNSBase_t node in the file")
    elseif length(cgnsBases) > 1
        error("The file contains several CGNSBase_t nodes, only one base is supported")
    end
    cgnsBase = first(cgnsBases)

    # Read base dimensions (topo and space)
    dims = jld2_get_value(cgnsBase)
    topodim = topodim > 0 ? topodim : dims[1]
    spacedim = spacedim > 0 ? spacedim : dims[2]
    verbose && println("topodim = $topodim, spacedim = $spacedim")

    # Find the list of Zone_t
    zones = jld2_get_children(cgnsBase; type = "Zone_t")
    if length(zones) == 0
        error("Could not find any Zone_t node in the file")
    elseif length(zones) > 1
        error("The file contains several Zone_t nodes, only one zone is supported for now")
    end
    zone = first(zones)

    # Read zone
    zoneCGNS = jld2_read_zone(zone, varnames, topodim, spacedim, verbose)

    # Close the file
    close(f)

    # Build Bcube Mesh
    mesh = jld2_cgns_mesh_to_bcube_mesh(zoneCGNS)

    # Build Bcube MeshCellData & MeshPointData
    if !isnothing(varnames)
        data = jld2_flow_solutions_to_bcube_data(zoneCGNS.fSols)
    else
        data = nothing
    end

    # Should we return something when pointData and/or cellData is nothing? Or remove it completely from the returned Tuple?
    return (; mesh, data)
end

"""
    jld2_cgns_mesh_to_bcube_mesh(zoneCGNS)

Build a Bcube `Mesh` from a decoded JLD2 zone (see `jld2_read_zone`).
"""
function jld2_cgns_mesh_to_bcube_mesh(zoneCGNS)
    nodes = [Bcube.Node(zoneCGNS.coords[i, :]) for i in 1:size(zoneCGNS.coords, 1)]
    # nodes = map(row -> Bcube.Node(row), eachrow(zoneCGNS.coords)) # problem with Node + Slice

    c2n = Int.(zoneCGNS.c2n)
    c2t = map(cgns_entity_to_bcube_entity, zoneCGNS.c2t)
    c2nnodes = map(nnodes, c2t)
    # Name-keyed groups: same non-deprecated `Mesh` entry point as the core
    # decoder (docs/juliac-plan.md, J3).
    bc_nodes = Dict{String, Vector{Int}}(
        name => unique(
            Int[v for bc in zoneCGNS.bcs if bc.bcname == name for v in bc.bcnodes],
        ) for name in unique(bc.bcname for bc in zoneCGNS.bcs)
    )

    return Bcube.Mesh(nodes, c2t, Bcube.Connectivity(c2nnodes, c2n); bc_nodes)
end

"""
    jld2_flow_solutions_to_bcube_data(fSols)

Convert named JLD2 FlowSolutions to dictionaries of Bcube mesh data.

The input maps FlowSolution names to grid locations and variable arrays.

The output maps FlowSolution names to dictionaries of variable names and MeshData.
"""
function jld2_flow_solutions_to_bcube_data(fSols)
    # length(fSols) == 0 && (return Dict(), Dict())

    # pointSols = filter(fs -> fs.gridLocation == "Vertex", fSols)
    # cellSols = filter(fs -> fs.gridLocation == "CellCenter", fSols)

    # pointDicts = [fs.data for fs in pointSols]
    # cellDicts = [fs.data for fs in cellSols]

    # pointDict = merge(pointDicts)
    # cellDict = merge(cellDicts)

    # pointDict = Dict(key => MeshPointData(val) for (key, val) in pointDict)
    # cellDict = Dict(key => MeshCellData(val) for (key, val) in cellDict)

    # return pointDict, cellDict

    return Dict(
        fname => Dict(
            varname =>
                t.gridLocation == "Vertex" ? MeshPointData(array) : MeshCellData(array)
            for (varname, array) in t.data
        ) for (fname, t) in fSols
    )
end

"""
    jld2_read_zone(zone, varnames, topo_dim, space_dim, verbose)

Read a CGNS Zone node.

Return a NamedTuple with node coordinates, cell-to-type connectivity (type is a integer),
cell-to-node connectivity, boundaries (see `jld2_read_zoneBC`), and a dictionnary of flow solutions (see `jld2_read_solutions`)

-> (; coords, c2t, c2n, bcs, fSols)
"""
function jld2_read_zone(zone, varnames, topo_dim, space_dim, verbose)
    # Preliminary check
    zoneType = jld2_get_value(jld2_get_child(zone; type = "ZoneType_t"))
    @assert zoneType == "Unstructured" "Only unstructured zone are supported"

    # Number of elements
    nvertices, ncells, nbnd = jld2_get_value(zone)
    verbose && println("nvertices = $nvertices, ncells = $ncells")

    # Read GridCoordinates
    gridCoordinates = jld2_get_child(zone; type = "GridCoordinates_t")
    coordXNode = jld2_get_child(gridCoordinates; name = "CoordinateX")
    X = jld2_get_value(coordXNode)
    coords = zeros(eltype(X), nvertices, space_dim)
    coords[:, 1] .= X
    suffixes = ["X", "Y", "Z"]
    for (idim, suffix) in enumerate(suffixes[1:space_dim])
        node = jld2_get_child(gridCoordinates; name = "Coordinate" * suffix)
        coords[:, idim] .= jld2_get_value(node)
    end

    # Read all elements
    elts = map(jld2_read_connectivity, jld2_get_children(zone; type = "Elements_t"))

    # Filter "volumic" elements to build the volumic connectivities arrays
    volumicElts = filter(elt -> is_volumic_entity(first(elt.c2t), topo_dim), elts)
    c2t = mapreduce(elt -> elt.c2t, vcat, volumicElts)
    c2n = mapreduce(elt -> elt.c2n, vcat, volumicElts)

    # Read all BCs and then keep only the ones whose topo dim is equal to the base topo dim minus 1
    bcs = jld2_read_zoneBC(zone, elts, verbose)
    filter!(bc -> (bc.bcdim == topo_dim - 1) || (bc.bcdim == -1), bcs)

    # Read FlowSolutions
    if !isnothing(varnames)
        fSols = jld2_read_solutions(zone, varnames, verbose)
    else
        fSols = nothing
    end

    return (; coords, c2t, c2n, bcs, fSols)
end

"""
    jld2_read_zoneBC(zone, elts, verbose)

Read a zone's `"ZoneBC_t"` child and decode every `BC_t` node in it.

`elts` is the list returned by `jld2_read_connectivity` for the zone (used to
translate element ranges of `CellCenter`/`FaceCenter` BCs to node lists). The
result is a vector of `(; bcname, bcnodes, bcdim)` named tuples (see
`jld2_read_BC`).
"""
function jld2_read_zoneBC(zone, elts, verbose)
    zoneBC = jld2_get_child(zone; type = "ZoneBC_t")
    bcs =
        map(bc -> jld2_read_BC(bc, elts, verbose), jld2_get_children(zoneBC; type = "BC_t"))
    return bcs
end

"""
    jld2_read_BC(bc, elts, verbose)

Read one `BC_t` node and return `(; bcname, bcnodes, bcdim)`.

`bcname` is the `FamilyName_t` value when present, else the BC group name.
`bcnodes` is the sorted, de-duplicated list of nodes on the boundary, built from
an `IndexRange_t`/`IndexArray_t` (element or point indices) through the zone
connectivities `elts`. `bcdim` is the boundary topological dimension, or `-1`
when it cannot be inferred (vertex-located BCs).
"""
function jld2_read_BC(bc, elts, verbose)
    # BC name
    familyName = jld2_get_child(bc; type = "FamilyName_t")
    bcname = isnothing(familyName) ? get_name(bc) : jld2_get_value(familyName)
    verbose && println("Reading BC '$bcname'")

    # BC connectivity
    bc_type = jld2_get_value(jld2_get_child(bc; type = "GridLocation_t"))
    indexRange = jld2_get_child(bc; type = "IndexRange_t")
    pointList = jld2_get_child(bc; type = "IndexArray_t")

    # BC topodim : it's not always possible to determine it, so it's negative by default
    bcdim = -1

    if bc_type in ["CellCenter", "FaceCenter"]
        if !isnothing(indexRange)
            verbose && println("GridLocation is $(bc_type) with IndexRange")

            # This is a bit complex because nothing prevents an IndexRange to span over multiples Elements_t
            erange = jld2_get_value(indexRange)

            # Allocate the array of node indices corresponding to the BC
            nelts_bc = erange[2] - erange[1] + 1
            T = eltype(first(elts).c2n[1])
            bcnodes = T[]
            sizehint!(bcnodes, nelts_bc * 4) # we assume 4 nodes by elements

            nelts_found = 0

            # Loop over all the Elements_t 'nodes'
            for elt in elts
                # verbose && println("Searching for elements in Elements_t '$(elt.name)'")
                i1, i2 = elt.erange
                etype = cgns_entity_to_bcube_entity(first(elt.c2t))
                nnodes_by_elt = nnodes(etype)

                if i1 <= erange[1] <= i2
                    # Compute how many nodes are concerned in this Elements_t,
                    # and the offset in the connectivity
                    nelts_concerned = min(i2, erange[2]) - erange[1] + 1
                    nnodes_concerned = nelts_concerned * nnodes_by_elt
                    offset = (erange[1] - i1) * nnodes_by_elt

                    push!(bcnodes, elt.c2n[(1 + offset):(offset + nnodes_concerned)]...)

                    nelts_found += nelts_concerned
                    verbose && println("$(nelts_concerned) elts found in '$(elt.name)'")

                    bcdim = Bcube.topodim(etype)

                    # Check if we've found all the elements in this connectivity
                    (erange[2] <= i2) && break
                end

                if i1 <= erange[2] <= i2
                    # Compute how many nodes are concerned in this Elements_t,
                    # and the offset in the connectivity
                    nelts_concerned = erange[2] - max(i1, erange[1]) + 1
                    nnodes_concerned = nelts_concerned * nnodes_by_elt
                    offset = (max(i1, erange[1]) - i1) * nnodes_by_elt

                    push!(bcnodes, elt.c2n[(1 + offset):(offset + nnodes_concerned)]...)

                    nelts_found += nelts_concerned
                    verbose && println("$(nelts_concerned) elts found in '$(elt.name)'")

                    bcdim = Bcube.topodim(etype)
                end
            end

            @assert nelts_found == nelts_bc "Missing elements for BC"

            # Once we've found all the nodes, we must remove duplicates
            # Note : using sort! + unique! is much more efficient than calling "unique"
            sort!(bcnodes)
            unique!(bcnodes)

        elseif !isnothing(pointList)
            # Elements indices
            elts_ind = vec(jld2_get_value(pointList))
            sort!(elts_ind)

            # Allocate the array of node indices corresponding to the BC
            nelts_bc = length(elts_ind)
            T = eltype(first(elts).c2n[1])
            bcnodes = T[]
            sizehint!(bcnodes, nelts_bc * 4) # we assume 4 nodes by elements

            icurr = 1
            for elt in elts
                verbose && println("Searching for elements in Elements_t '$(elt.name)'")
                i1, i2 = elt.erange
                etype = cgns_entity_to_bcube_entity(first(elt.c2t))
                nnodes_by_elt = nnodes(etype)

                (icurr < i1) && continue
                (icurr > i2) && continue

                if elts_ind[end] >= i2
                    iEnd = i2
                else
                    iEnd = findfirst(i -> i > i2, view(elts_ind, icurr:nelts_bc)) - 1
                end
                offset = (elts_ind[icurr] - i1) * nnodes_by_elt
                push!(bcnodes, elt.c2n[(1 + offset):(nnodes_by_elt * (iEnd - i1 + 1))]...)
                icurr = iEnd + 1

                (icurr > nelts_bc) && break

                # Element-wise version (OK, but very slow)
                # while i1 <= elts_ind[icurr] <= i2
                #     offset = (elts_ind[icurr] - i1) * nnodes_by_elt
                #     push!(bcnodes, elt.c2n[(1 + offset):(offset + nnodes_by_elt)]...)
                #     (icurr == nelts_bc) && break
                #     icurr += 1
                # end
            end

            @assert icurr >= nelts_bc
        else
            error("Could not find either the PointRange nor the PointList")
        end
    elseif bc_type == "Vertex"
        if !isnothing(pointList)
            bcnodes = jld2_get_value(pointList)
        elseif !isnothing(indexRange)
            erange = jld2_get_value(indexRange)
            bcnodes = collect(erange[1]:erange[2])
        else
            error("Could not find either the PointRange nor the PointList")
        end

        # TODO : we could try to guess `bcdim` by search the Elements_t containing
        # the points of the PointList
    else
        error("BC GridLocation '$(bc_type)' not implemented")
    end

    return (; bcname, bcnodes, bcdim)
end

"""
    jld2_read_solutions(zone, varnames, verbose)

Read all the flow solutions in the Zone, filtering data arrays whose name is not in the `varnames` list.

Each `FlowSolution_t` child becomes one entry of the returned dictionary, keyed
by its group name (see `jld2_read_solution`).

# TODO : check if all varnames have been found
"""
function jld2_read_solutions(zone, varnames, verbose)
    # fSols =
    #     map(fs -> jld2_read_solution(fs, varnames), jld2_get_children(zone; type = "FlowSolution_t"))

    # n_vertex_fsol = count(fs -> fs.gridLocation == "Vertex", fSols)
    # n_cell_fsol = count(fs -> fs.gridLocation == "CellCenter", fSols)

    # if verbose
    #     (n_vertex_fsol > 1) && println(
    #         "WARNING : found more than one Vertex FlowSolution, reading them all...",
    #     )
    #     (n_cell_fsol > 1) && println(
    #         "WARNING : found more than one CellCenter FlowSolution, reading them all...",
    #     )
    # end

    fSols = Dict(
        get_name(fs) => jld2_read_solution(fs, varnames) for
        fs in jld2_get_children(zone; type = "FlowSolution_t")
    )

    return fSols
end

"""
    jld2_read_solution(fs, varnames)

Read a FlowSolution node.

Return a NamedTuple with flow solution name, grid location and array of vectors.
"""
function jld2_read_solution(fs, varnames)
    # Read GridLocation : we could deal with a missing GridLocation node, by later comparing
    # the length of the DataArray to the number of cells / nodes of the zone. Let's do this
    # later.
    node = jld2_get_child(fs; type = "GridLocation_t")
    @assert !isnothing(node) "Missing GridLocation in FlowSolution '$(get_name(fs))'"
    gridLocation = jld2_get_value(node)

    # Read variables matching asked "varnames"
    dArrays = jld2_get_children(fs; type = "DataArray_t")
    if varnames != "*"
        # filter to obtain only the desired variables names
        filter!(dArray -> get_name(dArray) in varnames, dArrays)
    end
    data = Dict(get_name(dArray) => jld2_get_value(dArray) for dArray in dArrays)

    # Flow solution name
    name = get_name(fs)

    return (; name, gridLocation, data)
end

"""
    jld2_read_connectivity(node, reshape = false)

Read an "Elements_t" node and returns a named Tuple of three elements:
* `erange`, the content of the `ElementRange` node
* `c2t`, the cell -> entity_type connectivity
* `c2n`, the cell -> node connectivity, flattened if `reshape = false`, as an array (nelts, nnodes_by_elt) if `reshape = true`
* `name`, only for dbg
"""
function jld2_read_connectivity(node, reshape = false)
    @assert get_cgns_type(node) == "Elements_t"

    # Build cell to (cgns) type
    code, _ = jld2_get_value(node)
    erange = jld2_get_value(jld2_get_child(node; name = "ElementRange"))
    nelts = erange[2] - erange[1] + 1
    c2t = fill(code, nelts)

    # Build cell to node and reshapce
    c2n = jld2_get_value(jld2_get_child(node; name = "ElementConnectivity"))

    nnodes_by_elt = nnodes(cgns_entity_to_bcube_entity(code))
    reshape && (c2n = reshape(c2n, nelts, nnodes_by_elt))

    return (; erange, c2t, c2n, name = get_name(node))
end
