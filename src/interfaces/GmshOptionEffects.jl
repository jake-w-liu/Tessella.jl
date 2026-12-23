# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT

# Every option of Gmsh can be set and read. The options below change meshes,
# geometry or files in Gmsh 4.15.2 and nothing here, for the reason given; the
# first value other than the default prints a warning.
# test/interfaces/option_rules_test.jl checks that src reads all other options
# of the Mesh and Geometry tables, or that `_SILENT_OPTIONS` has them.
const _OPTIONS_WITHOUT_EFFECT=Dict{String,String}(
    "General.ExpertMode"=>"circle and ellipse arcs greater than Pi are refused",
    "Geometry.CopyMeshingMethod"=>"copies do not take the meshing constraints of their originals",
    "Geometry.ExactExtrusion"=>"extruded entities follow the extrusion",
    "Geometry.OCCAutoEmbed"=>"internal entities are always embedded",
    "Geometry.OCCAutoFix"=>"new entities are always oriented",
    "Geometry.OCCBooleanPreserveNumbering"=>"Booleans always keep the tags of unchanged entities",
    "Geometry.OCCBooleanSimplify"=>"unions are always simplified, other results never",
    "Geometry.OCCBoundsUseStl"=>"bounds come from the exact geometry",
    "Geometry.OCCBrepFormatVersion"=>"there is no BREP or XAO writer",
    "Geometry.OCCExportOnlyVisible"=>"STEP files get all shapes",
    "Geometry.OCCFixDegenerated"=>"imported shapes are not repaired",
    "Geometry.OCCFixSmallEdges"=>"imported shapes are not repaired",
    "Geometry.OCCFixSmallFaces"=>"imported shapes are not repaired",
    "Geometry.OCCImportLabels"=>"the names of solids are always imported, colors never",
    "Geometry.OCCMakeSolids"=>"imported shells are not made into solids",
    "Geometry.OCCScaling"=>"imported shapes keep their size",
    "Geometry.OCCSewFaces"=>"imported faces are not sewn",
    "Geometry.OCCSTEPAuthor"=>"STEP files get a fixed header",
    "Geometry.OCCSTEPAuthorization"=>"STEP files get a fixed header",
    "Geometry.OCCSTEPDescription"=>"STEP files get a fixed header",
    "Geometry.OCCSTEPImplementationLevel"=>"STEP files get a fixed header",
    "Geometry.OCCSTEPModelName"=>"STEP files get a fixed header",
    "Geometry.OCCSTEPOrganization"=>"STEP files get a fixed header",
    "Geometry.OCCSTEPOriginatingSystem"=>"STEP files get a fixed header",
    "Geometry.OCCSTEPPreprocessorVersion"=>"STEP files get a fixed header",
    "Geometry.OCCSTEPSchemaIdentifier"=>"STEP files get a fixed header",
    "Geometry.OCCSTEPTimeStamp"=>"STEP files get a fixed header",
    "Geometry.OCCTargetUnit"=>"imported lengths are always in millimetres",
    "Geometry.OCCThruSectionsDegree"=>"the sections set the degree",
    "Geometry.OCCUseGenericClosestPoint"=>"there is one projection algorithm",
    "Geometry.OldCircle"=>"the old description of circles is not supported",
    "Geometry.PipeDefaultTrihedron"=>"pipes always use the discrete trihedron",
    "Geometry.ReparamOnFaceRobust"=>"there is one projection algorithm",
    "Geometry.ToleranceBoolean"=>"Booleans have their own tolerances",
    "Mesh.AllowSwapAngle"=>"MeshAdapt always swaps edges up to 10 degrees",
    "Mesh.AngleToleranceFacetOverlap"=>"boundary recovery always uses the default",
    "Mesh.CgnsConstructTopology"=>"call create_topology after reading",
    "Mesh.CgnsExportCPEX0045"=>"high-order CGNS files use the standard layout",
    "Mesh.CgnsExportStructured"=>"CGNS files are unstructured",
    "Mesh.CgnsImportIgnoreBC"=>"boundary conditions always become physical groups",
    "Mesh.CgnsImportIgnoreSolution"=>"CGNS files with solutions are refused",
    "Mesh.CgnsImportOrder"=>"structured CGNS zones are refused",
    "Mesh.CompoundClassify"=>"elements of a compound belong to its original Surfaces",
    "Mesh.CompoundMeshSizeFactor"=>"the parts of a compound keep their mesh size",
    "Mesh.CreateTopologyMsh2"=>"call create_topology after reading",
    "Mesh.CrossFieldClosestPoint"=>"no surface algorithm here builds a cross field",
    "Mesh.FirstElementTag"=>"element tags start at 1",
    "Mesh.FirstNodeTag"=>"node tags start at 1",
    "Mesh.HighOrderCurveOuterBL"=>"there is no fast curving",
    "Mesh.HighOrderDistCAD"=>"the optimizer has no such setting",
    "Mesh.HighOrderFixBoundaryNodes"=>"the optimizer has no such setting",
    "Mesh.HighOrderMaxAngle"=>"there is no fast curving",
    "Mesh.HighOrderMaxInnerAngle"=>"there is no fast curving",
    "Mesh.HighOrderMaxRho"=>"there is no fast curving",
    "Mesh.HighOrderNumLayers"=>"the optimizer has no such setting",
    "Mesh.HighOrderPeriodic"=>"periodic high-order nodes take equal parameters",
    "Mesh.HighOrderPrimSurfMesh"=>"the optimizer has no such setting",
    "Mesh.HighOrderSavePeriodic"=>"files get the corner nodes of periodic entities",
    "Mesh.IgnoreParametrization"=>"the parametrizations stored in files are never used",
    "Mesh.IgnoreUnknownSections"=>"unknown sections are always kept",
    "Mesh.MedFileMinorVersion"=>"MED files have version 4.1",
    "Mesh.MedSingleModel"=>"MED files with several meshes are refused",
    "Mesh.MeshSizeFromCurvatureIsotropic"=>"curvature is always isotropic",
    "Mesh.MeshSizeFromParametricPoints"=>"control points do not set the mesh size",
    "Mesh.OldInitialDelaunay2D"=>"there is one initial triangulation",
    "Mesh.PartitionConvertMsh2"=>"partitioned MSH 2.2 files always get partition entities",
    "Mesh.PartitionOldStyleMsh2"=>"MSH 2.2 files have the original entities",
    "Mesh.QuadqsScalingOnTriangulation"=>"there is no quasi-structured quadrangle mesher",
    "Mesh.QuadqsSizemapMethod"=>"there is no quasi-structured quadrangle mesher",
    "Mesh.QuadqsTopologyOptimizationMethods"=>"there is no quasi-structured quadrangle mesher",
    "Mesh.QuasiTransfinite"=>"opposite sides need the same number of nodes",
    "Mesh.RandomFactor"=>"points of plane meshes are not perturbed",
    "Mesh.RefineSteps"=>"MeshAdapt always takes at most 10 steps",
    "Mesh.ReparamMaxTriangles"=>"patches have no limit",
    "Mesh.SaveWithoutOrphans"=>"MSH files keep entities that bound nothing",
    "Mesh.StlRemoveBadTriangles"=>"STL files are read as they are",
    "Mesh.ToleranceInitialDelaunay"=>"the initial tetrahedra always use the default",
    "Mesh.ToleranceReferenceElement"=>"points are always located with the default",
    "PostProcessing.ForceElementData"=>"views keep their type of data",
    "PostProcessing.ForceNodeData"=>"views keep their type of data",
    "PostProcessing.HorizontalScales"=>"views are not written as X3D",
    "Print.GeoLabels"=>"unrolled scripts always have labels",
    "Print.GeoOnlyPhysicals"=>"unrolled scripts have all entities",
    "Print.X3dColorize"=>"X3D files have no colors",
    "Print.X3dCompatibility"=>"views are not written as X3D",
    "Print.X3dPrecision"=>"views are not written as X3D",
    "Print.X3dRemoveInnerBorders"=>"views are not written as X3D",
    "Print.X3dTransparency"=>"views are not written as X3D",
    "Print.X3dVolumes"=>"X3D files have no separate volumes",
    "Solver.AutoArchiveOutputFiles"=>"output files of solvers are not archived",
    "Solver.AutoMergeFile"=>"files that a solver sends are always merged",
    "Solver.AutoMesh"=>"a solver run does not mesh the geometry")

# Options of the Mesh and Geometry tables that change only what Gmsh shows or
# prints, its speed, or nothing in Gmsh 4.15.2. The other values of
# CheckSurfaceNormalValidity, Reproducible and SnapPoints ask for what is
# always done here: surface meshes are not checked against the normals of the
# geometry, meshes are reproducible, and Points are not moved onto Curves.
const _SILENT_OPTIONS=Dict{String,Vector{String}}(
    "Geometry"=>split("""
        Clip CurveLabels CurveSelectWidth CurveType CurveWidth Curves
        DoubleClickedCurveCommand DoubleClickedEntityTag DoubleClickedPointCommand
        DoubleClickedSurfaceCommand DoubleClickedVolumeCommand HighlightOrphans LabelType
        Light LightTwoSide Normals NumSubEdges OffsetX OffsetY OffsetZ PointLabels
        PointSelectSize PointSize PointType Points SnapX SnapY SnapZ SurfaceLabels SurfaceType
        Surfaces Tangents Transform TransformXX TransformXY TransformXZ TransformYX TransformYY
        TransformYZ TransformZX TransformZY TransformZZ VolumeLabels VolumeType Volumes
        OCCBooleanCheckInverted OCCBooleanGlue OCCBooleanNonDestructive OCCDisableStl
        OCCFastUnbind OCCParallel SnapPoints"""),
    "Mesh"=>split("""
        AngleSmoothNormals Clip ColorCarousel DrawSkinOnly Dual Explode Hexahedra LabelSampling
        LabelType Light LightLines LightTwoSide LineLabels LineWidth Lines NodeLabels NodeSize
        NodeType Nodes Normals NumSubEdges Prisms Pyramids Quadrangles QualityInf QualitySup
        QualityType RadiusInf RadiusSup SmoothNormals StlAngularDeflection StlLinearDeflection
        StlLinearDeflectionRelative SurfaceEdges SurfaceFaces SurfaceLabels Tangents Tetrahedra
        Triangles Trihedra VolumeEdges VolumeFaces VolumeLabels Voronoi
        CheckSurfaceNormalValidity HighOrderSkipQualityCheck Reproducible
        HighOrderFastCurvingNewAlgo QuadqsRemeshingBoldness SmoothCrossField ZoneDefinition"""))
