# Native interior quality policy, evaluated with an independently derived
# fixed-size Gaussian/barycentric-gradient kernel. Pool topology and birth
# decisions remain in the bounded arena pass below.
include("ModelNativeTetrahedronQualityFactors.jl")
const QUALITY_EDGE_VERSIONS=(0,1,2,3,8,5)
const QUALITY_NORMAL_PAIRS=((1,2),(2,3),(3,4),(1,4),(3,1),(2,4))
const QUALITY_MAX_COS=cos(179.0/180.0*pi)

struct QualityWorkspace end
@inline quality_dihedrals(points,::QualityWorkspace) = QualityFactors.tetrahedron_cosines(points)
