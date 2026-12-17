# Cartesian targets in STEP mapped occurrences

`import_step` accepts a proper eight-field `CARTESIAN_TRANSFORMATION_OPERATOR_3D`
as a mapped-item target with a finite nonzero uniform scale. Omitting the
scale gives a factor of one. The explicit inherited fields
are two names and an optional description, followed by axis1, axis2, local origin, scale,
and axis3, as specified by the [STEP entity schema](https://downloads.steptools.com/docs/stp_aim/html/t_cartesian_transformation_operator_3d.html).
The [inherited description is optional](https://downloads.steptools.com/docs/stp_aim/html/t_functionally_defined_transformation.html);
it may be omitted. The actual
mapping origin remains a validated `AXIS2_PLACEMENT_3D`.

A Cartesian target applies its own scaled basis and origin directly to the
source coordinates. Its transform does not subtract or rotate through the
mapping-origin placement. This is the distinct Cartesian-target branch in the
public [OCCT mapped-item translator](https://raw.githubusercontent.com/Open-Cascade-SAS/OCCT/V7_8_0/src/StepToTopoDS/StepToTopoDS_MakeTransformed.cxx).
It differs from the retained AXIS2-to-AXIS2 coordinate-frame rule.

Missing axis1/axis2 use X/Y defaults. If axis3 is absent, the actual first and
second directions determine it by their cross product. X is projected
perpendicular to the resulting Z, and Y is Z crossed with X. The
[public OCCT transform conversion](https://raw.githubusercontent.com/Open-Cascade-SAS/OCCT/V7_8_0/src/StepToGeom/StepToGeom.cxx)
establishes this rigid frame. Supplied directions must be finite and nonzero.
The first axis must be nonparallel to the third axis if supplied, or to
the second axis when the importer derives the third. Each nested transform
must have orthogonal columns of equal norm. This excludes shear and
nonuniform scaling. The resulting shells undergo the usual
[CAD assembly checks](cad_mesh_imports.md).

Nonzero scale applies `scale × R_axes` about the local origin. A negative
scale mirrors the occurrence and reverses emitted winding; zero scale is
singular and rejects. Gmsh 4.15.2 can ignore this scale field, so scaled imports
need not have identical bounds. Multiple product roots and general assembly
relationships are outside this mapped-target interface; a separate
[direct product-usage producer](step_relationship_assemblies.md) now admits
complete rigid NAUO/CDSR/IDT paths with actual
[SI source/placement length conversion](step_relationship_si_units.md).
