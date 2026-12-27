# Gmsh 4.15.2 names and argument order for the supported Tessella.API operations.
# Keep the adapters here when the two interfaces use different conventions.
"""
    Tessella.gmsh

Gmsh 4.15.2's Julia API layout over [`Tessella.API`](@ref): `gmsh.initialize`,
`gmsh.isInitialized`, `gmsh.option.*`, `gmsh.model.*`,
`gmsh.model.mesh.*` (Tessella's `API.mesh`), `gmsh.model.mesh.field.*`,
`gmsh.model.geo.*`, `gmsh.model.occ.*`, `gmsh.view.*`, `gmsh.plugin.*`,
`gmsh.logger.*`, ... with Gmsh's camelCase names (`getNodes`) and their
snake_case aliases (`get_nodes`). Support is limited to Tessella's implemented
operations and options. Code written against Gmsh's Julia
module, such as GridapGmsh's `GmshDiscreteModel(gmsh::Module)`, can be given
this module instead.
"""
module gmsh
    import ..API
    # Gmsh passes optional arguments by position where Tessella takes some as
    # keywords: positionals beyond `npos` become the keywords `names`, in order.
    function _forward(f, npos::Int, names::Tuple, args::Tuple, kwargs)
        length(args) <= npos && return f(args...; kwargs...)
        length(args) - npos <= length(names) ||
            throw(ArgumentError("gmsh: too many arguments for $f"))
        for i in 1:length(args)-npos
            haskey(kwargs,names[i]) && throw(ArgumentError(
                "gmsh: $(names[i]) supplied both positionally and by keyword"))
        end
        extra = ntuple(i -> names[i] => args[npos + i], length(args) - npos)
        return f(args[1:npos]...; extra..., kwargs...)
    end
    # Gmsh gives each of several tasks arrays of full length, with zeros outside its part of
    # the `count(args...)` elements. `API` gives the part alone. The task and the number of
    # tasks are the last two of `all` arguments.
    function _task_part(f, all::Int, count, args...; kwargs...)
        length(args) == all && args[end] > 1 || return f(args...; kwargs...)
        task, tasks = API._mesh_query_tasks(args[end-1], args[end], string(f))
        n = count(args...)
        slots = API._mesh_task_range(n, task, tasks)
        if isempty(slots)
            # Qualities take one slot per input tag. Query only the selected
            # slice, since an unknown tag on another task must stay untouched.
            if f === API.mesh.get_element_qualities
                return zeros(eltype(f(args...; kwargs...)), n)
            end
            return map(zero, f(args[1:end-2]...; kwargs...))
        end
        function pad(part)
            width = length(part) ÷ length(slots)
            return copyto!(zeros(eltype(part), width * n), width * (first(slots) - 1) + 1, part, 1, length(part))
        end
        part = f(args...; kwargs...)
        return part isa Tuple ? map(pad, part) : pad(part)
    end
    _count_by_type(type, tag, _...) = length(API.mesh.get_elements_by_type(type, tag)[1])
    _count_by_third(type, _, tag, _...) = _count_by_type(type, tag)
    """
        initialize(argv=String[], readConfigFiles=true, run=false; interruptible=true)

    Start a session or keep the current session if already initialized.
    The command-line, configuration and GUI arguments are accepted for
    compatibility. Tessella does not process them through this entry point.
    """
    function initialize(argv=String[], readConfigFiles=true, run=false; interruptible=true)
        return API._initialize_session(true)
    end
    """Gmsh's `gmsh.isInitialized`: 1 while a session is active, else 0."""
    isInitialized()=lock(API.STATE_LOCK) do
        Int32(API.CURRENT[]!==nothing)
    end
    const is_initialized = isInitialized
    """Gmsh's `gmsh.finalize`: ends the session."""
    finalize()=API.finalize()
    open(args...; kwargs...) = API.open(args...; kwargs...)
    merge(args...; kwargs...) = API.merge(args...; kwargs...)
    write(args...; kwargs...) = API.write(args...; kwargs...)
    clear(args...; kwargs...) = API.clear(args...; kwargs...)
    module option
        import ..API
        """Gmsh's `gmsh.option.setNumber(name, value)`; see [`Tessella.API.option`](@ref)."""
        setNumber(name,value)=(API.option(name,value isa Bool ? Int(value) : value);nothing)
        const set_number = setNumber
        """Gmsh's `gmsh.option.getNumber(name)`."""
        getNumber(name)=API.option(name)
        const get_number = getNumber
        """Gmsh's `gmsh.option.setString(name, value)`."""
        setString(name,value)=(API.option_string(name,value);nothing)
        const set_string = setString
        """Gmsh's `gmsh.option.getString(name)`."""
        getString(name)=API.option_string(name)
        const get_string = getString
        """Gmsh's `gmsh.option.setColor(name, r, g, b, a=255)`."""
        setColor(name,r,g,b,a=255)=(API.option_color(name,r,g,b,a);nothing)
        const set_color = setColor
        """Gmsh's `gmsh.option.getColor(name)`: red, green, blue and alpha."""
        getColor(name)=API.option_color(name)
        const get_color = getColor
        """Gmsh's `gmsh.option.restoreDefaults()`: the options of a new session."""
        restoreDefaults()=API.restore_default_options()
        const restore_defaults = restoreDefaults
    end # module option
    module model
        import ..API
        import .._forward, .._task_part, .._count_by_type, .._count_by_third
        add(args...; kwargs...) = API.model.add(args...; kwargs...)
        remove() = API._model_remove(;keep_empty=true)
        list(args...; kwargs...) = API.model.list(args...; kwargs...)
        getCurrent(args...; kwargs...) = API.model.get_current(args...; kwargs...)
        const get_current = getCurrent
        setCurrent(args...; kwargs...) = API.model.set_current(args...; kwargs...)
        const set_current = setCurrent
        getFileName(args...; kwargs...) = API.model.get_file_name(args...; kwargs...)
        const get_file_name = getFileName
        setFileName(args...; kwargs...) = API.model.set_file_name(args...; kwargs...)
        const set_file_name = setFileName
        getEntities(args...; kwargs...) = API.model.get_entities(args...; kwargs...)
        const get_entities = getEntities
        setEntityName(args...; kwargs...) = API.model.set_entity_name(args...; kwargs...)
        const set_entity_name = setEntityName
        getEntityName(args...; kwargs...) = API.model.get_entity_name(args...; kwargs...)
        const get_entity_name = getEntityName
        removeEntityName(args...; kwargs...) = API.model.remove_entity_name(args...; kwargs...)
        const remove_entity_name = removeEntityName
        getPhysicalGroups(args...; kwargs...) = API.model.get_physical_groups(args...; kwargs...)
        const get_physical_groups = getPhysicalGroups
        getPhysicalGroupsEntities(args...; kwargs...) = API.model.get_physical_groups_entities(args...; kwargs...)
        const get_physical_groups_entities = getPhysicalGroupsEntities
        getEntitiesForPhysicalGroup(args...; kwargs...) = API.model.get_entities_for_physical_group(args...; kwargs...)
        const get_entities_for_physical_group = getEntitiesForPhysicalGroup
        getEntitiesForPhysicalName(args...; kwargs...) = API.model.get_entities_for_physical_name(args...; kwargs...)
        const get_entities_for_physical_name = getEntitiesForPhysicalName
        getPhysicalGroupsForEntity(args...; kwargs...) = API.model.get_physical_groups_for_entity(args...; kwargs...)
        const get_physical_groups_for_entity = getPhysicalGroupsForEntity
        """Add a Physical group, allocating a tag for negative values and retaining an explicit zero."""
        addPhysicalGroup(args...; kwargs...) = _forward(API.model._gmsh_add_physical_group, 2, (:tag,:name,), args, kwargs)
        const add_physical_group = addPhysicalGroup
        removePhysicalGroups(args...; kwargs...) = API.model.remove_physical_groups(args...; kwargs...)
        const remove_physical_groups = removePhysicalGroups
        setPhysicalName(args...; kwargs...) = API.model.set_physical_name(args...; kwargs...)
        const set_physical_name = setPhysicalName
        getPhysicalName(args...; kwargs...) = API.model.get_physical_name(args...; kwargs...)
        const get_physical_name = getPhysicalName
        removePhysicalName(args...; kwargs...) = API.model.remove_physical_name(args...; kwargs...)
        const remove_physical_name = removePhysicalName
        setTag(args...; kwargs...) = API.model.set_tag(args...; kwargs...)
        const set_tag = setTag
        getBoundary(args...; kwargs...) = API.model.get_boundary(args...; kwargs...)
        const get_boundary = getBoundary
        getAdjacencies(args...; kwargs...) = API.model.get_adjacencies(args...; kwargs...)
        const get_adjacencies = getAdjacencies
        isEntityOrphan(args...; kwargs...) = API.model.is_entity_orphan(args...; kwargs...)
        const is_entity_orphan = isEntityOrphan
        getEntitiesInBoundingBox(args...; kwargs...) = API.model.get_entities_in_bounding_box(args...; kwargs...)
        const get_entities_in_bounding_box = getEntitiesInBoundingBox
        getBoundingBox(args...; kwargs...) = API.model.get_bounding_box(args...; kwargs...)
        const get_bounding_box = getBoundingBox
        getDimension(args...; kwargs...) = API.model.get_dimension(args...; kwargs...)
        const get_dimension = getDimension
        """Allocate a discrete entity. Negative tags request automatic numbering."""
        addDiscreteEntity(dim,tag=-1,boundary=()) =
            API.model.add_discrete_entity(dim,tag isa Integer && tag<0 ? 0 : tag,boundary)
        const add_discrete_entity = addDiscreteEntity
        removeEntities(args...; kwargs...) = API.model.remove_entities(args...; kwargs...)
        const remove_entities = removeEntities
        getEntityType(args...; kwargs...) = API.model.get_entity_type(args...; kwargs...)
        const get_entity_type = getEntityType
        getType(args...; kwargs...) = API.model.get_type(args...; kwargs...)
        const get_type = getType
        getEntityProperties(args...; kwargs...) = API.model.get_entity_properties(args...; kwargs...)
        const get_entity_properties = getEntityProperties
        getParent(args...; kwargs...) = API.model.get_parent(args...; kwargs...)
        const get_parent = getParent
        getNumberOfPartitions(args...; kwargs...) = API.model.get_number_of_partitions(args...; kwargs...)
        const get_number_of_partitions = getNumberOfPartitions
        getPartitions(args...; kwargs...) = API.model.get_partitions(args...; kwargs...)
        const get_partitions = getPartitions
        getValue(args...; kwargs...) = API.model.get_value(args...; kwargs...)
        const get_value = getValue
        getDerivative(args...; kwargs...) = API.model.get_derivative(args...; kwargs...)
        const get_derivative = getDerivative
        getSecondDerivative(args...; kwargs...) = API.model.get_second_derivative(args...; kwargs...)
        const get_second_derivative = getSecondDerivative
        getCurvature(args...; kwargs...) = API.model.get_curvature(args...; kwargs...)
        const get_curvature = getCurvature
        getPrincipalCurvatures(args...; kwargs...) = API.model.get_principal_curvatures(args...; kwargs...)
        const get_principal_curvatures = getPrincipalCurvatures
        getNormal(args...; kwargs...) = API.model.get_normal(args...; kwargs...)
        const get_normal = getNormal
        getParametrization(args...; kwargs...) = API.model.get_parametrization(args...; kwargs...)
        const get_parametrization = getParametrization
        getParametrizationBounds(args...; kwargs...) = API.model.get_parametrization_bounds(args...; kwargs...)
        const get_parametrization_bounds = getParametrizationBounds
        isInside(args...; kwargs...) = API.model.is_inside(args...; kwargs...)
        const is_inside = isInside
        getClosestPoint(args...; kwargs...) = API.model.get_closest_point(args...; kwargs...)
        const get_closest_point = getClosestPoint
        reparametrizeOnSurface(args...; kwargs...) = API.model.reparametrize_on_surface(args...; kwargs...)
        const reparametrize_on_surface = reparametrizeOnSurface
        setVisibility(args...; kwargs...) = API.model.set_visibility(args...; kwargs...)
        const set_visibility = setVisibility
        getVisibility(args...; kwargs...) = API.model.get_visibility(args...; kwargs...)
        const get_visibility = getVisibility
        setVisibilityPerWindow(args...; kwargs...) = API.model.set_visibility_per_window(args...; kwargs...)
        const set_visibility_per_window = setVisibilityPerWindow
        setColor(args...; kwargs...) = API.model.set_color(args...; kwargs...)
        const set_color = setColor
        getColor(args...; kwargs...) = API.model.get_color(args...; kwargs...)
        const get_color = getColor
        setCoordinates(args...; kwargs...) = API.model.set_coordinates(args...; kwargs...)
        const set_coordinates = setCoordinates
        setAttribute(args...; kwargs...) = API.model.set_attribute(args...; kwargs...)
        const set_attribute = setAttribute
        getAttribute(args...; kwargs...) = API.model.get_attribute(args...; kwargs...)
        const get_attribute = getAttribute
        getAttributeNames(args...; kwargs...) = API.model.get_attribute_names(args...; kwargs...)
        const get_attribute_names = getAttributeNames
        removeAttribute(args...; kwargs...) = API.model.remove_attribute(args...; kwargs...)
        const remove_attribute = removeAttribute
        module mesh
            import ..API
            import .._forward, .._task_part, .._count_by_type, .._count_by_third
            generate(dim=3) = (API.mesh.generate(dim); nothing)
            partition(args...; kwargs...) = API.mesh.partition(args...; kwargs...)
            unpartition(args...; kwargs...) = API.mesh.unpartition(args...; kwargs...)
            optimize(args...; kwargs...) = API.mesh.optimize(args...; kwargs...)
            recombine(args...; kwargs...) = API.mesh.recombine(args...; kwargs...)
            refine(args...; kwargs...) = (API.mesh.refine(args...; kwargs...); nothing)
            setOrder(args...; kwargs...) = API.mesh.set_order(args...; kwargs...)
            const set_order = setOrder
            getLastEntityError(args...; kwargs...) = API.mesh.get_last_entity_error(args...; kwargs...)
            const get_last_entity_error = getLastEntityError
            getLastNodeError(args...; kwargs...) = API.mesh.get_last_node_error(args...; kwargs...)
            const get_last_node_error = getLastNodeError
            clear(args...; kwargs...) = API.mesh.clear(args...; kwargs...)
            removeElements(args...; kwargs...) = API.mesh.remove_elements(args...; kwargs...)
            const remove_elements = removeElements
            reverse(args...; kwargs...) = API.mesh.reverse(args...; kwargs...)
            reverseElements(args...; kwargs...) = API.mesh.reverse_elements(args...; kwargs...)
            const reverse_elements = reverseElements
            affineTransform(args...; kwargs...) = (API.mesh.affine_transform(args...; kwargs...); nothing)
            const affine_transform = affineTransform
            getNodes(args...; kwargs...) = API.mesh.get_nodes(args...; kwargs...)
            const get_nodes = getNodes
            getNodesByElementType(args...; kwargs...) = API.mesh.get_nodes_by_element_type(args...; kwargs...)
            const get_nodes_by_element_type = getNodesByElementType
            getNode(args...; kwargs...) = API.mesh.get_node(args...; kwargs...)
            const get_node = getNode
            setNode(args...; kwargs...) = API.mesh.set_node(args...; kwargs...)
            const set_node = setNode
            rebuildNodeCache(args...; kwargs...) = API.mesh.rebuild_node_cache(args...; kwargs...)
            const rebuild_node_cache = rebuildNodeCache
            rebuildElementCache(args...; kwargs...) = API.mesh.rebuild_element_cache(args...; kwargs...)
            const rebuild_element_cache = rebuildElementCache
            getNodesForPhysicalGroup(args...; kwargs...) = API.mesh.get_nodes_for_physical_group(args...; kwargs...)
            const get_nodes_for_physical_group = getNodesForPhysicalGroup
            getMaxNodeTag(args...; kwargs...) = API.mesh.get_max_node_tag(args...; kwargs...)
            const get_max_node_tag = getMaxNodeTag
            addNodes(args...; kwargs...) = API.mesh.add_nodes(args...; kwargs...)
            const add_nodes = addNodes
            reclassifyNodes(args...; kwargs...) = API.mesh.reclassify_nodes(args...; kwargs...)
            const reclassify_nodes = reclassifyNodes
            relocateNodes(args...; kwargs...) = API.mesh.relocate_nodes(args...; kwargs...)
            const relocate_nodes = relocateNodes
            getElements(args...; kwargs...) = API.mesh.get_elements(args...; kwargs...)
            const get_elements = getElements
            getElement(args...; kwargs...) = API.mesh.get_element(args...; kwargs...)
            const get_element = getElement
            getElementByCoordinates(args...; kwargs...) = API.mesh.get_element_by_coordinates(args...; kwargs...)
            const get_element_by_coordinates = getElementByCoordinates
            getElementsByCoordinates(args...; kwargs...) = API.mesh.get_elements_by_coordinates(args...; kwargs...)
            const get_elements_by_coordinates = getElementsByCoordinates
            getLocalCoordinatesInElement(args...; kwargs...) = API.mesh.get_local_coordinates_in_element(args...; kwargs...)
            const get_local_coordinates_in_element = getLocalCoordinatesInElement
            getElementTypes(args...; kwargs...) = API.mesh.get_element_types(args...; kwargs...)
            const get_element_types = getElementTypes
            getElementType(args...; kwargs...) = API.mesh.get_element_type(args...; kwargs...)
            const get_element_type = getElementType
            getElementProperties(args...; kwargs...) = API.mesh.get_element_properties(args...; kwargs...)
            const get_element_properties = getElementProperties
            getElementsByType(args...; kwargs...) = _task_part(API.mesh.get_elements_by_type, 4, _count_by_type, args...; kwargs...)
            const get_elements_by_type = getElementsByType
            getMaxElementTag(args...; kwargs...) = API.mesh.get_max_element_tag(args...; kwargs...)
            const get_max_element_tag = getMaxElementTag
            getElementQualities(args...; kwargs...) = _task_part(API.mesh.get_element_qualities, 4, (tags, _...) -> length(tags), args...; kwargs...)
            const get_element_qualities = getElementQualities
            addElements(args...; kwargs...) = API.mesh.add_elements(args...; kwargs...)
            const add_elements = addElements
            addElementsByType(args...; kwargs...) = API.mesh.add_elements_by_type(args...; kwargs...)
            const add_elements_by_type = addElementsByType
            getIntegrationPoints(args...; kwargs...) = API.mesh.get_integration_points(args...; kwargs...)
            const get_integration_points = getIntegrationPoints
            getJacobians(args...; kwargs...) = _task_part(API.mesh.get_jacobians, 5, _count_by_third, args...; kwargs...)
            const get_jacobians = getJacobians
            getJacobian(args...; kwargs...) = API.mesh.get_jacobian(args...; kwargs...)
            const get_jacobian = getJacobian
            getBasisFunctions(args...; kwargs...) = API.mesh.get_basis_functions(args...; kwargs...)
            const get_basis_functions = getBasisFunctions
            getBasisFunctionsOrientation(args...; kwargs...) = _task_part(API.mesh.get_basis_functions_orientation, 5, _count_by_third, args...; kwargs...)
            const get_basis_functions_orientation = getBasisFunctionsOrientation
            getBasisFunctionsOrientationForElement(args...; kwargs...) = API.mesh.get_basis_functions_orientation_for_element(args...; kwargs...)
            const get_basis_functions_orientation_for_element = getBasisFunctionsOrientationForElement
            getNumberOfOrientations(args...; kwargs...) = API.mesh.get_number_of_orientations(args...; kwargs...)
            const get_number_of_orientations = getNumberOfOrientations
            getEdges(args...; kwargs...) = API.mesh.get_edges(args...; kwargs...)
            const get_edges = getEdges
            getFaces(args...; kwargs...) = API.mesh.get_faces(args...; kwargs...)
            const get_faces = getFaces
            createEdges(args...; kwargs...) = API.mesh.create_edges(args...; kwargs...)
            const create_edges = createEdges
            createFaces(args...; kwargs...) = API.mesh.create_faces(args...; kwargs...)
            const create_faces = createFaces
            getAllEdges(args...; kwargs...) = API.mesh.get_all_edges(args...; kwargs...)
            const get_all_edges = getAllEdges
            getAllFaces(args...; kwargs...) = API.mesh.get_all_faces(args...; kwargs...)
            const get_all_faces = getAllFaces
            addEdges(args...; kwargs...) = API.mesh.add_edges(args...; kwargs...)
            const add_edges = addEdges
            addFaces(args...; kwargs...) = API.mesh.add_faces(args...; kwargs...)
            const add_faces = addFaces
            getKeys(args...; kwargs...) = API.mesh.get_keys(args...; kwargs...)
            const get_keys = getKeys
            getKeysForElement(args...; kwargs...) = API.mesh.get_keys_for_element(args...; kwargs...)
            const get_keys_for_element = getKeysForElement
            getNumberOfKeys(args...; kwargs...) = API.mesh.get_number_of_keys(args...; kwargs...)
            const get_number_of_keys = getNumberOfKeys
            getKeysInformation(args...; kwargs...) = API.mesh.get_keys_information(args...; kwargs...)
            const get_keys_information = getKeysInformation
            getBarycenters(args...; kwargs...) = _task_part(API.mesh.get_barycenters, 6, _count_by_type, args...; kwargs...)
            const get_barycenters = getBarycenters
            getElementEdgeNodes(args...; kwargs...) = _task_part(API.mesh.get_element_edge_nodes, 5, _count_by_type, args...; kwargs...)
            const get_element_edge_nodes = getElementEdgeNodes
            getElementFaceNodes(args...; kwargs...) = _task_part(API.mesh.get_element_face_nodes, 6, _count_by_third, args...; kwargs...)
            const get_element_face_nodes = getElementFaceNodes
            getGhostElements(args...; kwargs...) = API.mesh.get_ghost_elements(args...; kwargs...)
            const get_ghost_elements = getGhostElements
            setSize(args...; kwargs...) = API.mesh.set_size(args...; kwargs...)
            const set_size = setSize
            getSizes(args...; kwargs...) = API.mesh.get_sizes(args...; kwargs...)
            const get_sizes = getSizes
            setSizeAtParametricPoints(args...; kwargs...) = API.mesh.set_size_at_parametric_points(args...; kwargs...)
            const set_size_at_parametric_points = setSizeAtParametricPoints
            setSizeCallback(args...; kwargs...) = API.mesh.set_size_callback(args...; kwargs...)
            const set_size_callback = setSizeCallback
            removeSizeCallback(args...; kwargs...) = API.mesh.remove_size_callback(args...; kwargs...)
            const remove_size_callback = removeSizeCallback
            setTransfiniteCurve(args...; kwargs...) = API.mesh.set_transfinite_curve(args...; kwargs...)
            const set_transfinite_curve = setTransfiniteCurve
            setTransfiniteSurface(args...; kwargs...) = API.mesh.set_transfinite_surface(args...; kwargs...)
            const set_transfinite_surface = setTransfiniteSurface
            setTransfiniteVolume(args...; kwargs...) = API.mesh.set_transfinite_volume(args...; kwargs...)
            const set_transfinite_volume = setTransfiniteVolume
            setTransfiniteAutomatic(args...; kwargs...) = API.mesh.set_transfinite_automatic(args...; kwargs...)
            const set_transfinite_automatic = setTransfiniteAutomatic
            setRecombine(args...; kwargs...) = API.mesh.set_recombine(args...; kwargs...)
            const set_recombine = setRecombine
            setSmoothing(args...; kwargs...) = API.mesh.set_smoothing(args...; kwargs...)
            const set_smoothing = setSmoothing
            setReverse(args...; kwargs...) = API.mesh.set_reverse(args...; kwargs...)
            const set_reverse = setReverse
            setAlgorithm(args...; kwargs...) = API.mesh.set_algorithm(args...; kwargs...)
            const set_algorithm = setAlgorithm
            setSizeFromBoundary(args...; kwargs...) = API.mesh.set_size_from_boundary(args...; kwargs...)
            const set_size_from_boundary = setSizeFromBoundary
            setCompound(args...; kwargs...) = API.mesh.set_compound(args...; kwargs...)
            const set_compound = setCompound
            setOutwardOrientation(args...; kwargs...) = API.mesh.set_outward_orientation(args...; kwargs...)
            const set_outward_orientation = setOutwardOrientation
            removeConstraints(args...; kwargs...) = API.mesh.remove_constraints(args...; kwargs...)
            const remove_constraints = removeConstraints
            embed(args...; kwargs...) = (API.mesh.embed(args...; kwargs...); nothing)
            removeEmbedded(args...; kwargs...) = API.mesh.remove_embedded(args...; kwargs...)
            const remove_embedded = removeEmbedded
            getEmbedded(args...; kwargs...) = API.mesh.get_embedded(args...; kwargs...)
            const get_embedded = getEmbedded
            reorderElements(args...; kwargs...) = API.mesh.reorder_elements(args...; kwargs...)
            const reorder_elements = reorderElements
            computeRenumbering(args...; kwargs...) = API.mesh.compute_renumbering(args...; kwargs...)
            const compute_renumbering = computeRenumbering
            renumberNodes(args...; kwargs...) = API.mesh.renumber_nodes(args...; kwargs...)
            const renumber_nodes = renumberNodes
            renumberElements(args...; kwargs...) = API.mesh.renumber_elements(args...; kwargs...)
            const renumber_elements = renumberElements
            setPeriodic(args...; kwargs...) = API.mesh.set_periodic(args...; kwargs...)
            const set_periodic = setPeriodic
            getPeriodic(args...; kwargs...) = API.mesh.get_periodic(args...; kwargs...)
            const get_periodic = getPeriodic
            getPeriodicNodes(args...; kwargs...) = API.mesh.get_periodic_nodes(args...; kwargs...)
            const get_periodic_nodes = getPeriodicNodes
            getPeriodicKeys(args...; kwargs...) = API.mesh.get_periodic_keys(args...; kwargs...)
            const get_periodic_keys = getPeriodicKeys
            importStl(args...; kwargs...) = API.mesh.import_stl(args...; kwargs...)
            const import_stl = importStl
            getDuplicateNodes(args...; kwargs...) = API.mesh.get_duplicate_nodes(args...; kwargs...)
            const get_duplicate_nodes = getDuplicateNodes
            removeDuplicateNodes(args...; kwargs...) = API.mesh.remove_duplicate_nodes(args...; kwargs...)
            const remove_duplicate_nodes = removeDuplicateNodes
            removeDuplicateElements(args...; kwargs...) = API.mesh.remove_duplicate_elements(args...; kwargs...)
            const remove_duplicate_elements = removeDuplicateElements
            splitQuadrangles(args...; kwargs...) = API.mesh.split_quadrangles(args...; kwargs...)
            const split_quadrangles = splitQuadrangles
            setVisibility(args...; kwargs...) = API.mesh.set_visibility(args...; kwargs...)
            const set_visibility = setVisibility
            getVisibility(args...; kwargs...) = API.mesh.get_visibility(args...; kwargs...)
            const get_visibility = getVisibility
            classifySurfaces(args...; kwargs...) = API.mesh.classify_surfaces(args...; kwargs...)
            const classify_surfaces = classifySurfaces
            createGeometry(args...; kwargs...) = API.mesh.create_geometry(args...; kwargs...)
            const create_geometry = createGeometry
            createTopology(args...; kwargs...) = API.mesh.create_topology(args...; kwargs...)
            const create_topology = createTopology
            addHomologyRequest(args...; kwargs...) = API.mesh.add_homology_request(args...; kwargs...)
            const add_homology_request = addHomologyRequest
            clearHomologyRequests(args...; kwargs...) = API.mesh.clear_homology_requests(args...; kwargs...)
            const clear_homology_requests = clearHomologyRequests
            computeHomology(args...; kwargs...) = API.mesh.compute_homology(args...; kwargs...)
            const compute_homology = computeHomology
            computeCrossField(args...; kwargs...) = API.mesh.compute_cross_field(args...; kwargs...)
            const compute_cross_field = computeCrossField
            module field
                import ..API
                import .._forward
                add(args...; kwargs...) = API.mesh.field.add(args...; kwargs...)
                remove(args...; kwargs...) = API.mesh.field.remove(args...; kwargs...)
                list(args...; kwargs...) = API.mesh.field.list(args...; kwargs...)
                getType(args...; kwargs...) = API.mesh.field.get_type(args...; kwargs...)
                const get_type = getType
                setNumber(args...; kwargs...) = API.mesh.field.set_number(args...; kwargs...)
                const set_number = setNumber
                getNumber(args...; kwargs...) = API.mesh.field.get_number(args...; kwargs...)
                const get_number = getNumber
                setString(args...; kwargs...) = API.mesh.field.set_string(args...; kwargs...)
                const set_string = setString
                getString(args...; kwargs...) = API.mesh.field.get_string(args...; kwargs...)
                const get_string = getString
                setNumbers(args...; kwargs...) = API.mesh.field.set_numbers(args...; kwargs...)
                const set_numbers = setNumbers
                getNumbers(args...; kwargs...) = API.mesh.field.get_numbers(args...; kwargs...)
                const get_numbers = getNumbers
                setAsBackgroundMesh(args...; kwargs...) = API.mesh.field.set_as_background_mesh(args...; kwargs...)
                const set_as_background_mesh = setAsBackgroundMesh
                setAsBoundaryLayer(args...; kwargs...) = API.mesh.field.set_as_boundary_layer(args...; kwargs...)
                const set_as_boundary_layer = setAsBoundaryLayer
            end # module field
        end # module mesh
        module geo
            import ..API
            import .._forward
            addPoint(args...; kwargs...) = API.model.geo.add_point(args...; kwargs...)
            const add_point = addPoint
            addGeometry(args...; kwargs...) = API.model.geo.add_geometry(args...; kwargs...)
            const add_geometry = addGeometry
            addPointOnGeometry(args...; kwargs...) = API.model.geo.add_point_on_geometry(args...; kwargs...)
            const add_point_on_geometry = addPointOnGeometry
            addLine(args...; kwargs...) = API.model.geo.add_line(args...; kwargs...)
            const add_line = addLine
            addCircleArc(args...; kwargs...) = API.model.geo.add_circle_arc(args...; kwargs...)
            const add_circle_arc = addCircleArc
            addEllipseArc(args...; kwargs...) = API.model.geo.add_ellipse_arc(args...; kwargs...)
            const add_ellipse_arc = addEllipseArc
            addSpline(args...; kwargs...) = API.model.geo.add_spline(args...; kwargs...)
            const add_spline = addSpline
            addBSpline(args...; kwargs...) = API.model.geo.add_bspline(args...; kwargs...)
            const add_bspline = addBSpline
            addBezier(args...; kwargs...) = API.model.geo.add_bezier(args...; kwargs...)
            const add_bezier = addBezier
            addPolyline(args...; kwargs...) = API.model.geo.add_polyline(args...; kwargs...)
            const add_polyline = addPolyline
            addCompoundSpline(args...; kwargs...) = API.model.geo.add_compound_spline(args...; kwargs...)
            const add_compound_spline = addCompoundSpline
            addCompoundBSpline(args...; kwargs...) = API.model.geo.add_compound_bspline(args...; kwargs...)
            const add_compound_bspline = addCompoundBSpline
            addCurveLoop(args...; kwargs...) = API.model.geo.add_curve_loop(args...; kwargs...)
            const add_curve_loop = addCurveLoop
            addCurveLoops(curves) = API.model.geo.add_curve_loops(curves)
            const add_curve_loops = addCurveLoops
            addPlaneSurface(args...; kwargs...) = API.model.geo.add_plane_surface(args...; kwargs...)
            const add_plane_surface = addPlaneSurface
            addSurfaceFilling(args...; kwargs...) = API.model.geo.add_surface_filling(args...; kwargs...)
            const add_surface_filling = addSurfaceFilling
            addSurfaceLoop(args...; kwargs...) = API.model.geo.add_surface_loop(args...; kwargs...)
            const add_surface_loop = addSurfaceLoop
            addVolume(args...; kwargs...) = API.model.geo.add_volume(args...; kwargs...)
            const add_volume = addVolume
            addPhysicalGroup(args...; kwargs...) = API.model.geo.add_physical_group(args...; kwargs...)
            const add_physical_group = addPhysicalGroup
            removePhysicalGroups(dimTags=()) = API.model.geo.remove_physical_groups(dimTags)
            const remove_physical_groups = removePhysicalGroups
            getMaxTag(dim) = API.model.geo.get_max_tag(dim)
            const get_max_tag = getMaxTag
            setMaxTag(dim,tag) = API.model.geo.set_max_tag(dim,tag)
            const set_max_tag = setMaxTag
            extrude(args...; kwargs...) = _forward(API.model.geo.extrude, 4, (:numElements,:heights,:recombine,), args, kwargs)
            revolve(args...; kwargs...) = _forward(API.model.geo.revolve, 8, (:numElements,:heights,:recombine,), args, kwargs)
            twist(args...; kwargs...) = _forward(API.model.geo.twist, 11, (:numElements,:heights,:recombine,), args, kwargs)
            extrudeBoundaryLayer(args...; kwargs...) = API.model.geo.extrude_boundary_layer(args...; kwargs...)
            const extrude_boundary_layer = extrudeBoundaryLayer
            translate(args...; kwargs...) = API.model.geo.translate(args...; kwargs...)
            rotate(args...; kwargs...) = API.model.geo.rotate(args...; kwargs...)
            dilate(args...; kwargs...) = API.model.geo.dilate(args...; kwargs...)
            mirror(args...; kwargs...) = API.model.geo.mirror(args...; kwargs...)
            symmetrize(args...; kwargs...) = API.model.geo.symmetrize(args...; kwargs...)
            splitCurve(args...; kwargs...) = API.model.geo.split_curve(args...; kwargs...)
            const split_curve = splitCurve
            copy(args...; kwargs...) = API.model.geo.copy(args...; kwargs...)
            remove(args...; kwargs...) = API.model.geo.remove(args...; kwargs...)
            removeAllDuplicates(args...; kwargs...) = API.model.geo.remove_all_duplicates(args...; kwargs...)
            const remove_all_duplicates = removeAllDuplicates
            synchronize(args...; kwargs...) = API.model.geo.synchronize(args...; kwargs...)
            module mesh
                import ..API
                import .._forward
                setSize(args...; kwargs...) = API.model.geo.mesh.set_size(args...; kwargs...)
                const set_size = setSize
                setTransfiniteCurve(args...; kwargs...) = API.model.geo.mesh.set_transfinite_curve(args...; kwargs...)
                const set_transfinite_curve = setTransfiniteCurve
                setTransfiniteSurface(args...; kwargs...) = API.model.geo.mesh.set_transfinite_surface(args...; kwargs...)
                const set_transfinite_surface = setTransfiniteSurface
                setTransfiniteVolume(args...; kwargs...) = API.model.geo.mesh.set_transfinite_volume(args...; kwargs...)
                const set_transfinite_volume = setTransfiniteVolume
                setRecombine(args...; kwargs...) = API.model.geo.mesh.set_recombine(args...; kwargs...)
                const set_recombine = setRecombine
                setSmoothing(args...; kwargs...) = API.model.geo.mesh.set_smoothing(args...; kwargs...)
                const set_smoothing = setSmoothing
                setReverse(args...; kwargs...) = API.model.geo.mesh.set_reverse(args...; kwargs...)
                const set_reverse = setReverse
                setAlgorithm(dim,tag,val) = API.model.geo.mesh.set_algorithm(dim,tag,val)
                const set_algorithm = setAlgorithm
                setSizeFromBoundary(dim,tag,val) = API.model.geo.mesh.set_size_from_boundary(dim,tag,val)
                const set_size_from_boundary = setSizeFromBoundary
            end # module mesh
        end # module geo
        module occ
            import ..API
            import .._forward
            addPoint(args...; kwargs...) = _forward(API.model.occ.add_point, 3, (:meshSize,:tag,), args, kwargs)
            const add_point = addPoint
            addLine(args...; kwargs...) = _forward(API.model.occ.add_line, 2, (:tag,), args, kwargs)
            const add_line = addLine
            addCircleArc(args...; kwargs...) = _forward(API.model.occ.add_circle_arc, 3, (:tag,:center,), args, kwargs)
            const add_circle_arc = addCircleArc
            addCircle(args...; kwargs...) = _forward(API.model.occ.add_circle, 4, (:tag,:angle1,:angle2,:zAxis,:xAxis,), args, kwargs)
            const add_circle = addCircle
            addEllipseArc(args...; kwargs...) = _forward(API.model.occ.add_ellipse_arc, 4, (:tag,), args, kwargs)
            const add_ellipse_arc = addEllipseArc
            addEllipse(args...; kwargs...) = _forward(API.model.occ.add_ellipse, 5, (:tag,:angle1,:angle2,:zAxis,:xAxis,), args, kwargs)
            const add_ellipse = addEllipse
            """
            Interpolate a spline through points. `tangents` gives the directions at the two
            ends, or one for each point, where a zero vector leaves the point free.
            """
            addSpline(points,id=-1,values=Float64[];tag=id,tangents=values)=
                API.model.occ.add_spline(points;tag,tangents)
            const add_spline = addSpline
            addBSpline(args...; kwargs...) = _forward(API.model.occ.add_bspline, 1, (:tag,:degree,:weights,:knots,:multiplicities,), args, kwargs)
            const add_bspline = addBSpline
            addBezier(args...; kwargs...) = _forward(API.model.occ.add_bezier, 1, (:tag,), args, kwargs)
            const add_bezier = addBezier
            addWire(args...; kwargs...) = _forward(API.model.occ.add_wire, 1, (:tag,:checkClosed,), args, kwargs)
            const add_wire = addWire
            addCurveLoop(args...; kwargs...) = _forward(API.model.occ.add_curve_loop, 1, (:tag,), args, kwargs)
            const add_curve_loop = addCurveLoop
            addRectangle(args...; kwargs...) = _forward(API.model.occ.add_rectangle, 5, (:tag,:roundedRadius,), args, kwargs)
            const add_rectangle = addRectangle
            addDisk(args...; kwargs...) = _forward(API.model.occ.add_disk, 5, (:tag,:zAxis,:xAxis,), args, kwargs)
            const add_disk = addDisk
            addPlaneSurface(args...; kwargs...) = _forward(API.model.occ.add_plane_surface, 1, (:tag,), args, kwargs)
            const add_plane_surface = addPlaneSurface
            """
            Fill a wire with the smoothest surface through it and through the points `pointTags`.
            As in OpenCASCADE, `anisotropic` has no effect, and `tol2d`, `tolAng` and `tolCurv` have
            none without tangent faces. The surface is stored exactly enough for `tol3d`, so
            `maxDegree` and `maxSegments` do not limit it.
            """
            addSurfaceFilling(args...; kwargs...) = _forward(_surface_filling, 1, (:tag,:pointTags,:degree,
                :numPointsOnCurves,:numIter,:anisotropic,:tol2d,:tol3d,:tolAng,:tolCurv,:maxDegree,:maxSegments,), args, kwargs)
            _surface_filling(wireTag;tag=-1,pointTags=Int[],degree=2,numPointsOnCurves=15,numIter=2,
                    anisotropic=false,tol2d=1e-5,tol3d=1e-4,tolAng=0.01,tolCurv=0.1,maxDegree=8,maxSegments=9)=
                API.model.occ.add_surface_filling(wireTag;tag,points=pointTags,degree,
                    points_on_curves=numPointsOnCurves,iterations=numIter,tol3d)
            const add_surface_filling = addSurfaceFilling
            addBSplineFilling(args...; kwargs...) = _forward(API.model.occ.add_bspline_filling, 1, (:tag,:type,), args, kwargs)
            const add_bspline_filling = addBSplineFilling
            addBezierFilling(args...; kwargs...) = _forward(API.model.occ.add_bezier_filling, 1, (:tag,:type,), args, kwargs)
            const add_bezier_filling = addBezierFilling
            const _surface_keys=(degreeU=:degree_u,degreeV=:degree_v,knotsU=:knots_u,
                knotsV=:knots_v,multiplicitiesU=:multiplicities_u,multiplicitiesV=:multiplicities_v,
                wireTags=:wire_tags,wire3D=:wire_3d)
            _surface_kwargs(kwargs)=(; (get(_surface_keys,k,k)=>v for (k,v) in kwargs)...)
            function _surface_args(args,kwargs,n)
                kw=_surface_kwargs(kwargs)
                return length(args)<n && !haskey(kw,:wire_3d) ? (;kw...,wire_3d=false) : kw
            end
            addBSplineSurface(args...; kwargs...) = _forward(API.model.occ.add_bspline_surface, 2,
                (:tag,:degree_u,:degree_v,:weights,:knots_u,:knots_v,:multiplicities_u,
                 :multiplicities_v,:wire_tags,:wire_3d), args, _surface_args(args,kwargs,12))
            const add_bspline_surface = addBSplineSurface
            addBezierSurface(args...; kwargs...) = _forward(API.model.occ.add_bezier_surface, 2,
                (:tag,:wire_tags,:wire_3d), args, _surface_args(args,kwargs,5))
            const add_bezier_surface = addBezierSurface
            """Trim by an outer wire and optional holes in UV or 3-D space."""
            function addTrimmedSurface(surface,wires=Int[],spatial=false,id=-1;
                                       tag=id,wire3D=spatial)
                API.model.occ.add_trimmed_surface(wires,surface;tag,wire_3d=wire3D)
            end
            addTrimmedSurface(wire,surface::Integer;tag=-1) =
                API.model.occ.add_trimmed_surface(wire,surface;tag)
            const add_trimmed_surface = addTrimmedSurface
            addSurfaceLoop(args...; kwargs...) = _forward(API.model.occ.add_surface_loop, 1, (:tag,:sewing,), args, kwargs)
            const add_surface_loop = addSurfaceLoop
            addVolume(args...; kwargs...) = _forward(API.model.occ.add_volume, 1, (:tag,), args, kwargs)
            const add_volume = addVolume
            addSphere(args...; kwargs...) = _forward(API.model.occ.add_sphere, 4, (:tag,:angle1,:angle2,:angle3,), args, kwargs)
            const add_sphere = addSphere
            addBox(args...; kwargs...) = _forward(API.model.occ.add_box, 6, (:tag,), args, kwargs)
            const add_box = addBox
            addCylinder(args...; kwargs...) = _forward(API.model.occ.add_cylinder, 7, (:tag,:angle,), args, kwargs)
            const add_cylinder = addCylinder
            addCone(args...; kwargs...) = _forward(API.model.occ.add_cone, 8, (:tag,:angle,), args, kwargs)
            const add_cone = addCone
            addWedge(args...; kwargs...) = _forward(API.model.occ.add_wedge, 6, (:tag,:ltx,:zAxis,), args, kwargs)
            const add_wedge = addWedge
            addTorus(args...; kwargs...) = _forward(API.model.occ.add_torus, 5, (:tag,:angle,:zAxis,), args, kwargs)
            const add_torus = addTorus
            addThruSections(args...; kwargs...) = _forward(API.model.occ.add_thru_sections, 1, (:tag,:makeSolid,:makeRuled,:maxDegree,:continuity,:parametrization,:smoothing,), args, kwargs)
            const add_thru_sections = addThruSections
            addThickSolid(args...; kwargs...) = [(3,_forward(API.model.occ.add_thick_solid, 3, (:tag,), args, kwargs))]
            const add_thick_solid = addThickSolid
            extrude(args...; kwargs...) = _forward(API.model.occ.extrude, 4, (:numElements,:heights,:recombine,), args, kwargs)
            revolve(args...; kwargs...) = _forward(API.model.occ.revolve, 8, (:numElements,:heights,:recombine,), args, kwargs)
            """Sweep curves or surfaces along a wire; neighbours share their walls."""
            addPipe(dimTags,wire,trihedron=""; kwargs...) =
                API.model.occ.add_pipe(dimTags,wire;trihedron,kwargs...)
            const add_pipe = addPipe
            """Round edges of solid volumes. Pass `false` as the fourth argument to keep the source."""
            fillet(args...; kwargs...) = _forward(API.model.occ.fillet, 3, (:removeVolume,), args, kwargs)
            chamfer(args...; kwargs...) = _forward(API.model.occ.chamfer, 4, (:removeVolume,), args, kwargs)
            """Trim two meeting edges and insert a fillet arc."""
            fillet2D(args...; kwargs...) = _forward(API.model.occ.fillet_2d, 3, (:tag,:pointTag,:reverse), args, kwargs)
            const fillet2_d = fillet2D
            """Trim two meeting edges and insert a chamfer line."""
            chamfer2D(args...; kwargs...) = _forward(API.model.occ.chamfer_2d, 4, (:tag,), args, kwargs)
            const chamfer2_d = chamfer2D
            defeature(args...; kwargs...) = _forward(API.model.occ._defeature_volumes, 2, (:removeVolume,), args, kwargs)
            offsetCurve(args...; kwargs...) = API.model.occ.offset_curve(args...; kwargs...)
            const offset_curve = offsetCurve
            getDistance(args...; kwargs...) = API.model.occ.get_distance(args...; kwargs...)
            const get_distance = getDistance
            getClosestEntities(args...; kwargs...) = API.model.occ.get_closest_entities(args...; kwargs...)
            const get_closest_entities = getClosestEntities
            fuse(args...; kwargs...) = _forward(API.model.occ.fuse, 2, (:tag,:removeObject,:removeTool,), args, kwargs)
            intersect(args...; kwargs...) = _forward(API.model.occ.intersect, 2, (:tag,:removeObject,:removeTool,), args, kwargs)
            cut(args...; kwargs...) = _forward(API.model.occ.cut, 2, (:tag,:removeObject,:removeTool,), args, kwargs)
            fragment(args...; kwargs...) = _forward(API.model.occ.fragment, 2, (:tag,:removeObject,:removeTool,), args, kwargs)
            translate(args...; kwargs...) = API.model.occ.translate(args...; kwargs...)
            rotate(args...; kwargs...) = API.model.occ.rotate(args...; kwargs...)
            dilate(args...; kwargs...) = API.model.occ.dilate(args...; kwargs...)
            mirror(args...; kwargs...) = API.model.occ.mirror(args...; kwargs...)
            symmetrize(args...; kwargs...) = API.model.occ.symmetrize(args...; kwargs...)
            affineTransform(args...; kwargs...) = API.model.occ.affine_transform(args...; kwargs...)
            const affine_transform = affineTransform
            copy(args...; kwargs...) = API.model.occ.copy(args...; kwargs...)
            remove(args...; kwargs...) = API.model.occ.remove(args...; kwargs...)
            removeAllDuplicates(args...; kwargs...) = API.model.occ.remove_all_duplicates(args...; kwargs...)
            const remove_all_duplicates = removeAllDuplicates
            healShapes(args...; kwargs...) = _forward(API.model.occ.heal_shapes, 1, (:tolerance,:fixDegenerated,:fixSmallEdges,:fixSmallFaces,:sewFaces,:makeSolids,), args, kwargs)
            const heal_shapes = healShapes
            convertToNURBS(args...; kwargs...) = API.model.occ.convert_to_nurbs(args...; kwargs...)
            const convert_to_nurbs = convertToNURBS
            importShapes(args...; kwargs...) = _forward(API.model.occ.import_shapes, 1, (:highestDimOnly,:format,), args, kwargs)
            const import_shapes = importShapes
            """Not available: Gmsh takes a pointer to an OpenCASCADE C++ object here."""
            importShapesNativePointer(shape,highestDimOnly=true) = throw(ArgumentError(
                "importShapesNativePointer: Tessella has no OpenCASCADE objects; "*
                "write the shape to a BREP file and read it with importShapes"))
            const import_shapes_native_pointer = importShapesNativePointer
            getEntities(args...; kwargs...) = API.model.occ.get_entities(args...; kwargs...)
            const get_entities = getEntities
            getEntitiesInBoundingBox(args...; kwargs...) = _forward(API.model.occ.get_entities_in_bounding_box, 6, (:dim,), args, kwargs)
            const get_entities_in_bounding_box = getEntitiesInBoundingBox
            getBoundingBox(args...; kwargs...) = API.model.occ.get_bounding_box(args...; kwargs...)
            const get_bounding_box = getBoundingBox
            getCurveLoops(args...; kwargs...) = API.model.occ.get_curve_loops(args...; kwargs...)
            const get_curve_loops = getCurveLoops
            getSurfaceLoops(args...; kwargs...) = API.model.occ.get_surface_loops(args...; kwargs...)
            const get_surface_loops = getSurfaceLoops
            getMass(args...; kwargs...) = API.model.occ.get_mass(args...; kwargs...)
            const get_mass = getMass
            getCenterOfMass(args...; kwargs...) = API.model.occ.get_center_of_mass(args...; kwargs...)
            const get_center_of_mass = getCenterOfMass
            getMatrixOfInertia(args...; kwargs...) = API.model.occ.get_matrix_of_inertia(args...; kwargs...)
            const get_matrix_of_inertia = getMatrixOfInertia
            getMaxTag(args...; kwargs...) = API.model.occ.get_max_tag(args...; kwargs...)
            const get_max_tag = getMaxTag
            setMaxTag(args...; kwargs...) = API.model.occ.set_max_tag(args...; kwargs...)
            const set_max_tag = setMaxTag
            synchronize(args...; kwargs...) = API.model.occ.synchronize(args...; kwargs...)
            module mesh
                import ..API
                import .._forward
                setSize(args...; kwargs...) = API.model.occ.mesh.set_size(args...; kwargs...)
                const set_size = setSize
            end # module mesh
        end # module occ
    end # module model
    module view
        import ..API
        import .._forward
        add(args...; kwargs...) = API.view.add(args...; kwargs...)
        remove(args...; kwargs...) = API.view.remove(args...; kwargs...)
        function getIndex(tag)
            index = API.view.get_index(tag)
            index < 0 && throw(ArgumentError("gmsh.view.getIndex: Unknown view with tag $tag"))
            return index
        end
        const get_index = getIndex
        getTags(args...; kwargs...) = API.view.get_tags(args...; kwargs...)
        const get_tags = getTags
        addModelData(args...; kwargs...) = API.view.add_model_data(args...; kwargs...)
        const add_model_data = addModelData
        addHomogeneousModelData(args...; kwargs...) = API.view.add_homogeneous_model_data(args...; kwargs...)
        const add_homogeneous_model_data = addHomogeneousModelData
        getModelData(tag,step) = API.view.get_model_data_full(tag,step)
        const get_model_data = getModelData
        getHomogeneousModelData(args...; kwargs...) = API.view.get_homogeneous_model_data(args...; kwargs...)
        const get_homogeneous_model_data = getHomogeneousModelData
        addListData(args...; kwargs...) = API.view.add_list_data(args...; kwargs...)
        const add_list_data = addListData
        getListData(tag,returnAdaptive=false) = API._view_get_list_data(tag,returnAdaptive;with_counts=true)
        const get_list_data = getListData
        addListDataString(tag,coord,data,style=String[]) = API._view_append_text(tag,coord,data,style)
        const add_list_data_string = addListDataString
        getListDataStrings(tag,dim) = API._view_get_text(tag,dim)
        const get_list_data_strings = getListDataStrings
        setInterpolationMatrices(args...; kwargs...) = API.view.set_interpolation_matrices(args...; kwargs...)
        const set_interpolation_matrices = setInterpolationMatrices
        addAlias(args...; kwargs...) = API.view.add_alias(args...; kwargs...)
        const add_alias = addAlias
        # `API.view.combine` reports a group that cannot be combined and goes
        # on; Gmsh's API raises the error (General.AbortOnError 2, the default).
        function combine(args...; kwargs...)
            return lock(API.STATE_LOCK) do
                errors = API.NATIVE_LOOKUP_QUERY_ERRORS[]
                API.view.combine(args...; kwargs...)
                API.NATIVE_LOOKUP_QUERY_ERRORS[] > errors &&
                    API.OPTIONS["General.AbortOnError"] in (2, 3) &&
                    throw(ErrorException(API.NATIVE_MSG_LAST_ERROR[]))
                return nothing
            end
        end
        probe(args...; kwargs...) = API.view.probe(args...; kwargs...)
        write(args...; kwargs...) = API.view.write(args...; kwargs...)
        setVisibilityPerWindow(args...; kwargs...) = API.view.set_visibility_per_window(args...; kwargs...)
        const set_visibility_per_window = setVisibilityPerWindow
        module option
            import ..API
            _require(args...) = API._view_require_option(args...)
            setNumber(tag,name,value) = (_require(:number,"set",tag,name);API.view.set_number(tag,name,value))
            const set_number = setNumber
            getNumber(tag,name) = (_require(:number,"get",tag,name);API.view.get_number(tag,name))
            const get_number = getNumber
            setString(tag,name,value) = (_require(:string,"set",tag,name);API.view.set_string(tag,name,value))
            const set_string = setString
            getString(tag,name) = (_require(:string,"get",tag,name);API.view.get_string(tag,name))
            const get_string = getString
            setColor(tag,name,r,g,b,a=255) = (_require(:color,"set",tag,name);API.view.set_color(tag,name,r,g,b,a))
            const set_color = setColor
            getColor(tag,name) = (_require(:color,"get",tag,name);API.view.get_color(tag,name))
            const get_color = getColor
            copy(refTag,tag) = API.view.copy_options(refTag,tag)
        end # module option
    end # module view
    module plugin
        import ..API
        import .._forward
        setNumber(args...; kwargs...) = API.plugin.set_number(args...; kwargs...)
        const set_number = setNumber
        setString(args...; kwargs...) = API.plugin.set_string(args...; kwargs...)
        const set_string = setString
        run(args...; kwargs...) = API.plugin.run(args...; kwargs...)
    end # module plugin
    module graphics
        import ..API
        import .._forward
        draw(args...; kwargs...) = API.graphics.draw(args...; kwargs...)
    end # module graphics
    module fltk
        import ..API
        import .._forward
        initialize(args...; kwargs...) = API.fltk.initialize(args...; kwargs...)
        finalize(args...; kwargs...) = API.fltk.finalize(args...; kwargs...)
        wait(args...; kwargs...) = API.fltk.wait(args...; kwargs...)
        update(args...; kwargs...) = API.fltk.update(args...; kwargs...)
        awake(args...; kwargs...) = API.fltk.awake(args...; kwargs...)
        lock(args...; kwargs...) = API.fltk.lock(args...; kwargs...)
        unlock(args...; kwargs...) = API.fltk.unlock(args...; kwargs...)
        run(args...; kwargs...) = API.fltk.run(args...; kwargs...)
        isAvailable(args...; kwargs...) = API.fltk.is_available(args...; kwargs...)
        const is_available = isAvailable
        selectEntities(args...; kwargs...) = API.fltk.select_entities(args...; kwargs...)
        const select_entities = selectEntities
        selectElements(args...; kwargs...) = API.fltk.select_elements(args...; kwargs...)
        const select_elements = selectElements
        selectViews(args...; kwargs...) = API.fltk.select_views(args...; kwargs...)
        const select_views = selectViews
        splitCurrentWindow(args...; kwargs...) = API.fltk.split_current_window(args...; kwargs...)
        const split_current_window = splitCurrentWindow
        setCurrentWindow(args...; kwargs...) = API.fltk.set_current_window(args...; kwargs...)
        const set_current_window = setCurrentWindow
        setStatusMessage(args...; kwargs...) = API.fltk.set_status_message(args...; kwargs...)
        const set_status_message = setStatusMessage
        showContextWindow(args...; kwargs...) = API.fltk.show_context_window(args...; kwargs...)
        const show_context_window = showContextWindow
        openTreeItem(args...; kwargs...) = API.fltk.open_tree_item(args...; kwargs...)
        const open_tree_item = openTreeItem
        closeTreeItem(args...; kwargs...) = API.fltk.close_tree_item(args...; kwargs...)
        const close_tree_item = closeTreeItem
    end # module fltk
    module parser
        import ..API
        import .._forward
        "Names of the parser's numbers, then strings, that match the regular expression `search`."
        getNames(search="") = API._parser_search_names(search)
        const get_names = getNames
        setNumber(args...; kwargs...) = API.parser.set_number(args...; kwargs...)
        const set_number = setNumber
        setString(args...; kwargs...) = API.parser.set_string(args...; kwargs...)
        const set_string = setString
        getNumber(args...; kwargs...) = API.parser.get_number(args...; kwargs...)
        const get_number = getNumber
        getString(args...; kwargs...) = API.parser.get_string(args...; kwargs...)
        const get_string = getString
        clear(args...; kwargs...) = API.parser.clear(args...; kwargs...)
        parse(args...; kwargs...) = API.parser.parse(args...; kwargs...)
    end # module parser
    module onelab
        import ..API
        import .._forward
        set(data,format="json") = API._onelab_set(data,format;client="Gmsh")
        "The database as JSON, or the parameter `name`, empty if there is none."
        get(name="",format="json") = API._onelab_get_database(name,format)
        "Names of the numbers, then strings, that match the regular expression `search`."
        getNames(search="") = API._onelab_search_names(search)
        const get_names = getNames
        setNumber(name,value) = API._onelab_set_number(name,value;client="Gmsh")
        const set_number = setNumber
        setString(name,value) = API._onelab_set_string(name,value;client="Gmsh")
        const set_string = setString
        "Values of a number; empty if there is none of this name."
        getNumber(name) = API._onelab_values(:number,name)
        const get_number = getNumber
        "Values of a string; empty if there is none of this name."
        getString(name) = API._onelab_values(:string,name)
        const get_string = getString
        """Get the maximum ONELAB change level for a client, or all clients with an empty name."""
        getChanged(name) = API._onelab_client_level(name)
        const get_changed = getChanged
        """Set the integer change level on all parameters registered by the named client."""
        setChanged(name,value::Integer) = API._onelab_client_level(name,value)
        const set_changed = setChanged
        "Remove the parameter `name`, or all parameters if it is empty."
        clear(name="") = API._onelab_clear_parameter(name)
        run(args...; kwargs...) = API.onelab.run(args...; kwargs...)
    end # module onelab
    module logger
        import ..API
        import .._forward
        write(args...; kwargs...) = API.logger.write(args...; kwargs...)
        start(args...; kwargs...) = API.logger.start(args...; kwargs...)
        get(args...; kwargs...) = API.logger.get(args...; kwargs...)
        stop(args...; kwargs...) = API.logger.stop(args...; kwargs...)
        getLastError(args...; kwargs...) = API.logger.get_last_error(args...; kwargs...)
        const get_last_error = getLastError
        """Return wall-clock time in seconds since the Unix epoch."""
        getWallTime() = time()
        const get_wall_time = getWallTime
        """Return process user CPU time in seconds."""
        getCpuTime() = API.IO._geo_cpu_time()
        const get_cpu_time = getCpuTime
        """Return the process's peak resident memory in MiB."""
        getMemory() = API.IO._geo_memory_mb()
        const get_memory = getMemory
        """Return total system memory in MiB."""
        getTotalMemory() = API.IO._geo_total_memory_mb()
        const get_total_memory = getTotalMemory
    end # module logger
    module algorithm
        import ..API
        const triangulate = API.algorithm.triangulate
        const tetrahedralize = API.algorithm.tetrahedralize
    end # module algorithm
end # module gmsh
