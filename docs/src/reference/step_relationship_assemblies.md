# Direct STEP product-usage assemblies

The importer stages literal direct placements through
`CONTEXT_DEPENDENT_SHAPE_REPRESENTATION`, its placement
`PRODUCT_DEFINITION_SHAPE`, and `NEXT_ASSEMBLY_USAGE_OCCURRENCE`. Each usage
binds the actual parent and child product definitions to their own
`SHAPE_DEFINITION_REPRESENTATION` and supported shape representation.

The transformed shape relationship must name child representation first and
parent representation second. Its `ITEM_DEFINED_TRANSFORMATION` binds an
actual `AXIS2_PLACEMENT_3D` item in each corresponding representation. The
proper rigid transform uses the retained coordinate-frame law
`R = AᵀB`. Both representation contexts must be distinct three-dimensional
instances with verified actual SI declarations. Source geometry and each frame
origin now use their own declared length factor; output coordinates use
millimetres. [SI length transport](step_relationship_si_units.md) documents
`t = Aᵀ(s_parent*b − s_child*a)` and the source-row conversion. Angular declarations and uncertainty-unit aliases follow the same
[SI unit rules](step_relationship_si_units.md).

Every root product may have direct or nested leaf usages, including repeated
uses of the same solid or intermediate definition. The usage graph must
be acyclic, and each `PRODUCT_DEFINITION` must be reachable from a root.
Independent roots, including assemblies and standalone products, expand in
identifier order after the same reachability and cycle checks. Any definition,
whether root, intermediate or leaf, may also place literal closed solids and
`MAPPED_ITEM` occurrences next to its placement frames. A leaf must carry at
least one solid-bearing item. Each placement binds the child and parent
representations, their unit contexts and their local frames. Transforms
compose in parent-to-child order. Each definition scales its own solid
coordinates and placement origins once using its declared length unit.
A `MAPPED_ITEM` inside a product
representation binds an actual `REPRESENTATION_MAP` whose source representation
carries its own declared SI context, expands transitively through nested maps,
and uses `R = AᵀB, t = Aᵀ(s_target*b − s_map*a)` for an axis-placement
target. A [Cartesian operator](step_cartesian_rigid_targets.md) instead
applies its own scaled basis directly and converts its origin using the
length factor of the containing representation. Every
root-to-leaf usage path emits a separate occurrence, so a DAG can emit more
occurrences than its usage count. The importer consumes the complete product,
shape, usage, relationship, transform, map and solid inventories before
emission. Missing, ambiguous or orphan bindings, cyclic usages or mapped
representations, unreached definitions, unselected maps/items/representations,
unplaced solids, geometry-free leaves, reversed relationships, nonmember
transform frames and unsupported contexts or transforms reject explicitly.
Conversion-based units, prefixed angular
declarations, uncertainty aliases and ordinary/mapped root unit conversion are
covered by the [SI unit doc](step_relationship_si_units.md).

Disjoint occurrences have separate mesh rows, UIDs and discrete Surface/Region
owners. When bounding boxes overlap, the importer checks the actual shells
and applies the [CAD assembly rules](cad_mesh_imports.md) for shared
interfaces, containment and fragmentation. Names retain the root product
and the literal usage/product/solid path in path order. Deeper paths compact
product labels and identifier segments to fit MSH physical names.
Definitions are not emitted at their original placement as extra solids.
This mesh import does not reconstruct analytic CAD parameterization.

The [STEP relationship schema](https://downloads.steptools.com/docs/stp_aim/html/t_representation_relationship_with_transformation.html)
declares the distinct-context and transform-item membership requirements.
The [CDSR schema](https://downloads.steptools.com/docs/stp_aim/html/t_context_dependent_shape_representation.html)
binds the represented product relation; the
[NAUO schema](https://downloads.steptools.com/docs/stp_aim/html/t_next_assembly_usage_occurrence.html)
provides parent and child definitions. Public nonmatching
[OCCT assembly construction](https://raw.githubusercontent.com/Open-Cascade-SAS/OCCT/V7_8_0/src/STEPConstruct/STEPConstruct_Assembly.cxx)
builds this literal child-to-parent representation and usage chain.
