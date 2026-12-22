# Plugins that read list data: the views that each one makes or changes.
module PluginListChecks
using Test, LinearAlgebra, Tessella
include("api_plugin_common.jl")

# Coordinates of one element: P a point, L a line, T and U the halves of a square, Q that
# square, S a tetrahedron, H a cube, I a prism, Y a pyramid.
const P = [.5, .25, 2]
const L = [0, 2, 0, 0, 0, 0]
const T = [0, 1, 0, 0, 0, 1, 0, 0, 0]
const U = [1, 1, 0, 0, 1, 1, 0, 0, 0]
const Q = [0, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0]
const S = [0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]
const LOW = [0, 1, 0, 0, 0, 0, 1, 0, -2, -2, -2, -1]
const HIGH = [0, 1, 0, 0, 0, 0, 1, 0, 1, 1, 1, 2]
const H = [0, 1, 1, 0, 0, 1, 1, 0, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 1, 1]
const I = [0, 1, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 1, 1, 1]
const Y = [0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 1]
const AXES = [1, 0, 0, 0, 2, 0, 0, 0, 3]
const RIGHT = [1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1]
const WEST = [-.999, .999, 0, .045, .045, -1, 0, 0, .1]
const S4 = [1, 1, 1]
const S5 = [.5, .5, .5]
const S6 = [0, 0, 0]
const S1 = [1, 0, 0]
const S2 = [0, 1, 0]
const S3 = [0, 0, 3]
const FLAT = [0, 2, 1, 0, 0, 0, 0, 0, 0]
const WIDE = [-1, 3, 3, -1, -1, -1, 1, 1, 0, 0, 0, 0]

# A view of elements (type, coordinates, values).
function list_of(name, elements)
    tag = V.add(name)
    for type in unique(first.(elements))
        same = filter(e -> e[1] == type, elements)
        V.add_list_data(tag, type, length(same), reduce(vcat, [[Float64.(c); v] for (_, c, v) in same]))
    end
    return tag
end
# The elements of scalar data, each one as a set of nodes.
nodes_of(d) = Dict(t => sort([sort([round.(e[k:NODES[t[2]]:end]; digits=10) .+ 0.0 for k in 1:NODES[t[2]]]) for e in eachcol(reshape(b, 4NODES[t[2]], :))]) for (t, b) in d)
function changed(views, plugin, options)
    foreach(list_of, ("a", "b", "c"), views); old = Dict(t => data(t) for t in V.get_tags())
    set(plugin, options...); A.plugin.run(plugin)
    return [title(t) => data(t) for t in V.get_tags() if get(old, t, nothing) != data(t)]
end

# (plugin, elements of the views a, b, c, options, new or changed views), from Gmsh 4.15.2.
# Skin gives its records in another order than Gmsh, Isosurface starts some quadrangles at another node.
const CASES = [
# sampling and integrals
    ("MinMax", [[("ST", T, [1, 3, 5]), ("SL", L, [2, 7])]], (), ["a_Min" => ("SP" => [1, .5, 0, 1],), "a_Max" => ("SP" => [1, .5, 0, 7],)]),
    ("MinMax", [[("ST", T, [1, 3, 5]), ("SL", L, [2, 7])]], ("Argument" => 1,), ["a_Min" => ("SP" => [0, 0, 0, 1],), "a_Max" => ("SP" => [2, 0, 0, 7],)]),
    ("Probe", [[("ST", T, [1, 3, 5])]], ("X" => .25, "Y" => .25,), ["a_Probe" => ("SP" => [.25, .25, 0, 2.5],)]),
    ("Probe", [[("ST", T, [1, 3, 5])]], ("X" => 5,), ["a_Probe" => ()]),
    ("Integrate", [[("ST", T, [1, 3, 5])]], (), ["a_Integrate" => ("SP" => [.5, .5, 0, 1.5],)]),
    ("Integrate", [[("SQ", Q, [1, 2, 3, 4])]], (), ["a_Integrate" => ("SP" => [.5, .5, 0, 2.5],)]),
    ("Integrate", [[("SS", S, [1, 2, 3, 4])]], (), ["a_Integrate" => ("SP" => [.5, .5, .5, .416666666667],)]),
    ("Integrate", [[("SL", L, [1, 2])]], (), ["a_Integrate" => ("SP" => [1, 0, 0, 3],)]),
    ("Integrate", [[("SH", H, [1, 2, 4, 3, 4, 5, 7, 6])]], (), ["a_Integrate" => ("SP" => [.5, .5, .5, 4],)]),
    ("Integrate", [[("SY", Y, [1, 2, 4, 3, 4])]], (), ["a_Integrate" => ("SP" => [.5, .5, .5, .958333333333],)]),
    ("Integrate", [[("SI", I, [1, 1, 1, 1, 1, 1])]], (), ["a_Integrate" => ("SP" => [.5, .5, .5, .5],)]),
    ("Integrate", [[("VT", T, [1, 0, 0, 1, 0, 0, 1, 0, 0])]], (), ["a_Integrate" => ("SP" => [.5, .5, 0, 0],)]),
    ("CutGrid", [[("ST", T, [0, 1, 1]), ("ST", U, [1, 2, 1])]], ("NumPointsU" => 3, "NumPointsV" => 2,), ["a_CutGrid" => ("SQ" => [0, .5, .5, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0,
        .5, 1.5, 1, .5, 1, 1, .5, 0, 0, 1, 1, 0, 0, 0, 0, .5, 1, 2, 1.5],)]),
    ("CutGrid", [[("ST", T, [0, 1, 1]), ("ST", U, [1, 2, 1])]], ("NumPointsU" => 3, "NumPointsV" => 2, "ConnectPoints" => 0,), ["a_CutGrid" => ("SP" => [0, 0, 0, 0, 0, 1, 0,
        1, .5, 0, 0, .5, .5, 1, 0, 1.5, 1, 0, 0, 1, 1, 1, 0, 2],)]),
    ("CutBox", [[("SS", S, [0, 1, 2, 3])]], ("X1" => .5, "Y2" => .5, "Z3" => .5, "NumPointsU" => 3, "NumPointsV" => 2, "NumPointsW" => 2, "Boundary" => 0,),
        ["a_CutBox" => ("SH" => [0, .25, .25, 0, 0, .25, .25, 0, 0, 0, .5, .5, 0, 0, .5, .5, 0, 0, 0, 0, .5, .5, .5, .5, 0, .25, 1.25, 1, 1.5, 1.75, 0, 2.5, .25, .5, .5, .25,
        .25, .5, .5, .25, 0, 0, .5, .5, 0, 0, .5, .5, 0, 0, 0, 0, .5, .5, .5, .5, .25, .5, 1.5, 1.25, 1.75, 2, 0, 0],)]),
    ("CutBox", [[("SS", S, [0, 1, 2, 3])]], ("X1" => .5, "Y2" => .5, "Z3" => .5, "NumPointsU" => 2, "NumPointsV" => 2, "NumPointsW" => 2, "Boundary" => 1,),
        ["a_CutBox" => ("SQ" => [0, 0, .5, .5, 0, .5, .5, 0, 0, 0, 0, 0, 0, 1, 1.5, .5, 0, .5, .5, 0, 0, 0, .5, .5, .5, .5, .5, .5, 1.5, 2, 0, 2.5, 0, .5, .5, 0, 0, 0, 0, 0,
        0, 0, .5, .5, 0, .5, 2, 1.5, 0, 0, .5, .5, .5, .5, .5, .5, 0, .5, .5, 0, 1, 2.5, 0, 1.5, 0, 0, 0, 0, 0, 0, .5, .5, 0, .5, .5, 0, 0, 1.5, 2.5, 1, .5, .5, .5, .5, 0,
        .5, .5, 0, 0, 0, .5, .5, .5, 1.5, 0, 2],)]),
    ("CutBox", [[("SS", S, [0, 1, 2, 3])]], ("X1" => .5, "Y2" => .5, "Z3" => .5, "NumPointsU" => 2, "NumPointsV" => 2, "NumPointsW" => 2, "Boundary" => 1,
        "ConnectPoints" => 0,), ["a_CutBox" => ("SP" => [0, 0, 0, 0, 0, 0, .5, 1.5, 0, .5, 0, 1, 0, .5, .5, 2.5, .5, 0, 0, .5, .5, 0, .5, 2, .5, .5, 0, 1.5, .5, .5, .5, 0, 0,
        0, 0, 0, 0, .5, 0, 1, 0, 0, .5, 1.5, 0, .5, .5, 2.5, .5, 0, 0, .5, .5, .5, 0, 1.5, .5, 0, .5, 2, .5, .5, .5, 0, 0, 0, 0, 0, .5, 0, 0, .5, 0, 0, .5, 1.5, .5, 0, .5, 2,
        0, .5, 0, 1, .5, .5, 0, 1.5, 0, .5, .5, 2.5, .5, .5, .5, 0],)]),
    ("CutParametric", [[("ST", T, [0, 1, 1]), ("ST", U, [1, 2, 1])]], ("X" => "u", "Y" => "v", "Z" => "0", "MinU" => 0, "MaxU" => 1, "NumPointsU" => 3, "MinV" => 0,
        "MaxV" => 1, "NumPointsV" => 2, "ConnectPoints" => 1,), ["a_CutParametric" => ("SQ" => [0, 0, .5, .5, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1.5, .5, .5, .5, 1, 1, 0, 1, 1, 0,
        0, 0, 0, 0, .5, 1.5, 2, 1],)]),
    ("CutParametric", [[("ST", T, [0, 1, 1]), ("ST", U, [1, 2, 1])]], ("X" => "u", "Y" => "u/2", "Z" => "0", "MinU" => 0, "MaxU" => 1, "NumPointsU" => 3, "NumPointsV" => 1,
        "ConnectPoints" => 1,), ["a_CutParametric" => ("SL" => [0, .5, 0, .25, 0, 0, 0, .75, .5, 1, .25, .5, 0, 0, .75, 1.5],)]),
    ("StreamLines", [[("VS", S, [1, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0]), ("VS", RIGHT, [1, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0])]], ("X0" => .25, "Y0" => .25, "Z0" => .1,
        "X1" => .5, "Y1" => .25, "Z1" => .1, "X2" => .25, "Y2" => .5, "Z2" => .1, "NumPointsU" => 2, "NumPointsV" => 1, "MaxIter" => 5,), ["a_StreamLines" => ("VP" => [.25,
        .25, .1, .1, 0, 0, .2, 0, 0, .3, 0, 0, .4, 0, 0, .45, 0, 0, .5, .25, .1, .1, 0, 0, .183333333333, 0, 0, .183333333333, 0, 0, .183333333333, 0, 0, .183333333333, 0,
        0],)]),
    ("Particles", [[("VS", S, [1, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0]), ("VS", RIGHT, [1, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0])]], ("X0" => .25, "Y0" => .25, "Z0" => .1, "X1" => .5,
        "Y1" => .25, "Z1" => .1, "X2" => .25, "Y2" => .5, "Z2" => .1, "NumPointsU" => 2, "NumPointsV" => 1, "A2" => 1, "A1" => 0, "A0" => 0, "MaxIter" => 5,),
        ["a_Particles" => ("VP" => [.25, .25, .1, .01, 0, 0, .03, 0, 0, .06, 0, 0, .1, 0, 0, .15, 0, 0, .5, .25, .1, .01, 0, 0, .03, 0, 0, .06, 0, 0, .1, 0, 0, .15, 0, 0],)]),
# elements
    ("Skin", [[("ST", T, [1, 3, 5])]], (), ["a_Skin" => ("SL" => [1, 0, 0, 1, 0, 0, 3, 5, 0, 1, 0, 0, 0, 0, 1, 3, 0, 0, 1, 0, 0, 0, 5, 1],)]),
    ("Skin", [[("SS", S, [1, 2, 3, 4])]], (), ["a_Skin" => ("ST" => [1, 0, 0, 0, 1, 0, 0, 0, 1, 2, 3, 4, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1, 3, 2, 0, 1, 0, 0, 0, 0, 0, 0, 1, 1, 2,
        4, 0, 0, 0, 0, 0, 1, 0, 1, 0, 1, 4, 3],)]),
    ("Skin", [[("ST", T, [0, 1, 1]), ("ST", U, [1, 2, 1])]], (), ["a_Skin" => ("SL" => [1, 1, 0, 1, 0, 0, 1, 2, 1, 0, 1, 1, 0, 0, 2, 1, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 0,
        0, 1, 0],)]),
    ("ExtractElements", [[("ST", T, [0, 1, 1]), ("ST", U, [1, 2, 1]), ("SL", L, [8, 9])]], ("MinVal" => 0, "MaxVal" => 1,), ["a_ExtractElements" => ("ST" => [0, 1, 0, 0, 0,
        1, 0, 0, 0, 0, 1, 1],)]),
    ("ExtractElements", [[("ST", T, [0, 1, 1]), ("ST", U, [1, 2, 1])]], ("MinVal" => 4, "MaxVal" => 9,), ["a_ExtractElements" => ()]),
    ("ExtractElements", [[("ST", T, [0, 1, 1]), ("ST", U, [1, 2, 1]), ("SL", L, [0, 1])]], ("MinVal" => 0, "MaxVal" => 9, "Dimension" => 1,),
        ["a_ExtractElements" => ("SL" => [0, 2, 0, 0, 0, 0, 0, 1],)]),
    ("Transform", [[("ST", T, [1, 3, 5])]], ("Tx" => 10,), ["a" => ("ST" => [10, 11, 10, 0, 0, 1, 0, 0, 0, 1, 3, 5],)]),
    ("Transform", [[("VT", T, [1, 0, 0, 0, 1, 0, 0, 0, 1])]], ("A11" => 0, "A12" => -1, "A21" => 1, "A22" => 0, "Tz" => 1,), ["a" => ("VT" => [0, 0, -1, 0, 1, 0, 1, 1, 1, 1,
        0, 0, 0, 1, 0, 0, 0, 1],)]),
    ("Transform", [[("ST", T, [1, 3, 5])]], ("A11" => -1,), ["a" => ("ST" => [0, -1, 0, 0, 0, 1, 0, 0, 0, 1, 3, 5],)]),
    ("Remove", [[("ST", T, [1, 3, 5]), ("SL", L, [2, 4])]], ("Triangles" => 1,), ["a" => ("SL" => [0, 2, 0, 0, 0, 0, 2, 4],)]),
    ("Remove", [[("ST", T, [1, 3, 5]), ("VT", T, [0, 1, 2, 3, 4, 5, 6, 7, 8])]], ("Scalar" => 0, "Triangles" => 1,), ["a" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 3, 5],)]),
    ("Smooth", [[("ST", T, [0, 2, 4]), ("ST", U, [10, 20, 30])]], (), ["a" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 6, 17, 1, 1, 0, 0, 1, 1, 0, 0, 0, 6, 20, 17],)]),
    ("MakeSimplex", [[("SQ", Q, [1, 3, 5, 7])]], (), ["a" => ("ST" => [0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 3, 5, 0, 1, 0, 0, 1, 1, 0, 0, 0, 1, 5, 7],)]),
    ("MakeSimplex", [[("VQ", Q, [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11])]], (), ["a" => ("VT" => [0, 1, 1, 0, 0, 1, 0, 0, 0, 0, 1, 2, 3, 4, 5, 6, 7, 8, 0, 1, 0, 0, 1, 1, 0, 0,
        0, 0, 1, 2, 6, 7, 8, 9, 10, 11],)]),
    ("MakeSimplex", [[("SL", L, [2, 4])]], (), []),
    ("MakeSimplex", [[("ST", T, [1, 2, 3]), ("SH", H, [1, 2, 3, 4, 5, 6, 7, 8])]], (), ["a" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 2, 3], "SS" => [0, 1, 0, 0, 0, 0, 1, 1,
        0, 0, 0, 1, 1, 2, 4, 8, 0, 0, 1, 0, 0, 0, 0, 1, 0, 1, 0, 1, 1, 5, 2, 8, 1, 0, 1, 0, 0, 0, 0, 1, 0, 1, 1, 1, 2, 5, 6, 8, 1, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 2, 3, 4,
        8, 1, 1, 1, 0, 0, 1, 1, 1, 0, 1, 0, 1, 2, 7, 3, 8, 1, 1, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 2, 6, 7, 8],)]),
    ("MakeSimplex", [[("SI", I, [1, 2, 3, 4, 5, 6]), ("SY", Y, [1, 2, 3, 4, 5])]], (), ["a" => ("SS" => [0, 1, 0, 1, 0, 0, 1, 0, 0, 0, 0, 1, 1, 2, 3, 5, 0, 0, 1, 0, 0, 1, 0,
        1, 0, 0, 1, 1, 1, 3, 5, 6, 0, 0, 1, 0, 0, 0, 0, 1, 0, 1, 1, 1, 1, 4, 5, 6, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 2, 4, 5, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 2, 3,
        4, 5],)]),
    ("NearestNeighbor", [[("SP", P, [1]), ("SP", S1, [2]), ("SP", S2, [3]), ("SP", S3, [4]), ("SP", S4, [5]), ("SP", S5, [6]), ("SP", S6, [7])]], (),
        ["a_NearestNeighbor" => ("SP" => [.5, .25, 2, 1.145643923739, 1, 0, 0, .866025403784, 0, 1, 0, .866025403784, 0, 0, 3, 1.145643923739, 1, 1, 1, .866025403784, .5, .5,
        .5, .866025403784, 0, 0, 0, .866025403784],)]),
    ("LongitudeLatitude", [[("ST", AXES, [1, 2, 3]), ("ST", WEST, [4, 5, 6]), ("VT", AXES, [0, 0, 1, 1, 0, 0, 0, 1, 0])]], (), ["a" => ("ST" => [0, 90, 0, 0, 0, 90, 0, 0, 0,
        1, 2, 3, 177.420852499717, 2.579147500283, 270, 0, 0, 5.7105931375, 0, 0, 0, 4, 5, 6], "VT" => [0, 90, 0, 0, 0, 90, 0, 0, 0, 0, 1, 0, -1, 0, 0, 1, 0, 0],)]),
    ("SphericalRaise", [[("ST", AXES, [1, 2, 3])]], (), ["a" => ("ST" => [2, 0, 0, 0, 4, 0, 0, 0, 6, 1, 2, 3],)]),
    ("SphericalRaise", [[("ST", AXES, [1, 2, 3])]], ("Raise" => -1, "Offset" => 1,), ["a" => ("ST" => [1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 2, 3],)]),
    ("Warp", [[("ST", T, [1, 3, 5])]], (), ["a" => ("ST" => [0, 1, 0, 0, 0, 1, 1, 3, 5, 1, 3, 5],)]),
    ("Warp", [[("VT", T, [1, 0, 0, 0, 1, 0, 0, 0, 1])]], ("View" => 0, "Factor" => 2,), ["a" => ("VT" => [2, 1, 0, 0, 2, 1, 0, 0, 2, 1, 0, 0, 0, 1, 0, 0, 0, 1],)]),
    ("Warp", [[("ST", T, [1, 3, 5])], [("VT", T, [1, 0, 0, 0, 1, 0, 0, 0, 1])]], ("View" => 0, "OtherView" => 1,), ["a" => ("ST" => [1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 3, 5],)]),
    ("Warp", [[("ST", T, [1, 3, 5])], [("VT", T, [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0])]], ("View" => 0, "OtherView" => 1, "TimeStep" => 1,),
        ["a" => ("ST" => [0, 1, 0, 1, 0, 1, 0, 0, 0, 1, 3, 5],)]),
# derivatives
    ("Gradient", [[("ST", T, [5, 6, 7])]], (), ["a_Gradient" => ("VT" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 2, 0, 1, 2, 0, 1, 2, 0],)]),
    ("Gradient", [[("SL", L, [0, 6])]], (), ["a_Gradient" => ("VL" => [0, 2, 0, 0, 0, 0, 3, 0, 0, 3, 0, 0],)]),
    ("Gradient", [[("SS", S, [0, 1, 2, 3])]], (), ["a_Gradient" => ("VS" => [0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3],)]),
    ("Gradient", [[("SQ", Q, [0, 0, 1, 0])]], (), ["a_Gradient" => ("VQ" => [0, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 1, 0, 1, 0, 0],)]),
    ("Gradient", [[("ST", T, [0, 1, 0, 0, 0, 2])]], (), ["a_Gradient" => ("VT" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0, 0, 2, 0, 0, 2, 0, 0, 2, 0],)]),
    ("Gradient", [[("VT", T, [1, 0, 0, 0, 1, 0, 0, 0, 1])]], (), ["a_Gradient" => ("TT" => [0, 1, 0, 0, 0, 1, 0, 0, 0, -1, -1, 0, 1, 0, 0, 0, 1, 0, -1, -1, 0, 1, 0, 0, 0, 1,
        0, -1, -1, 0, 1, 0, 0, 0, 1, 0],)]),
    ("Gradient", [[("SP", P, [7])]], (), ["a_Gradient" => ("VP" => [.5, .25, 2, 0, 0, 0],)]),
    ("Gradient", [[("SI", I, [0, 1, 2, 3, 4, 5])]], (), ["a_Gradient" => ("VI" => [0, 1, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3,
        1, 2, 3, 1, 2, 3],)]),
    ("Gradient", [[("SH", H, [0, 1, 3, 2, 3, 4, 6, 5])]], (), ["a_Gradient" => ("VH" => [0, 1, 1, 0, 0, 1, 1, 0, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 3, 1,
        2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3],)]),
    ("Gradient", [[("SY", Y, [0, 1, 3, 2, 3])]], (), ["a_Gradient" => ("VY" => [0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 1, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3],)]),
    ("Divergence", [[("VT", T, [0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 2, 0, 0, 0, 2, 0])]], (), ["a_Divergence" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 2, 2, 2, 4, 4, 4],)]),
    ("Divergence", [[("VS", S, [0, 0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 3])]], (), ["a_Divergence" => ("SS" => [0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 6, 6, 6, 6],)]),
    ("Divergence", [[("VL", L, [0, 0, 0, 2, 0, 0])]], (), ["a_Divergence" => ("SL" => [0, 2, 0, 0, 0, 0, 1, 1],)]),
    ("Divergence", [[("VP", P, [4, 5, 6]), ("ST", T, [1, 2, 3])]], (), ["a_Divergence" => ("SP" => [.5, .25, 2, 0],)]),
    ("Curl", [[("VT", T, [0, 0, 0, 0, 1, 0, -1, 0, 0])]], (), ["a_Curl" => ("VT" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 0, 2, 0, 0, 2],)]),
    ("Curl", [[("VS", S, [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0])]], (), ["a_Curl" => ("VS" => [0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0],)]),
    ("Curl", [[("VS", S, [0, 0, 0, 0, 3, 5, 0, 0, 0, 1, 0, 0])]], (), ["a_Curl" => ("VS" => [0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, -4, 3, 0, -4, 3, 0, -4, 3, 0, -4, 3],)]),
    ("Curl", [[("ST", T, [1, 2, 3])]], (), ["a_Curl" => ()]),
    ("Lambda2", [[("TP", P, [1, 0, 0, 0, 4, 0, 0, 0, 9])]], (), ["a_Lambda2" => ("SP" => [.5, .25, 2, 16],)]),
    ("Lambda2", [[("TP", P, [1, 0, 0, 0, 4, 0, 0, 0, 9])]], ("Eigenvalue" => 1,), ["a_Lambda2" => ("SP" => [.5, .25, 2, 81],)]),
    ("Lambda2", [[("TP", P, [1, 0, 0, 0, 4, 0, 0, 0, 9])]], ("Eigenvalue" => 3,), ["a_Lambda2" => ("SP" => [.5, .25, 2, 1],)]),
    ("Eigenvalues", [[("TP", P, [1, 0, 0, 0, 4, 0, 0, 0, 9])]], (), ["a_MinEigenvalues" => ("SP" => [.5, .25, 2, 1],), "a_MidEigenvalues" => ("SP" => [.5, .25, 2, 4],),
        "a_MaxEigenvalues" => ("SP" => [.5, .25, 2, 9],)]),
    ("Eigenvalues", [[("TL", L, [2, 1, 0, 1, 2, 0, 0, 0, 5, 2, 1, 0, 1, 2, 0, 0, 0, 5, 1, 0, 0, 0, 4, 0, 0, 0, 9, 1, 0, 0, 0, 4, 0, 0, 0, 9])]], (),
        ["a_MinEigenvalues" => ("SL" => [0, 2, 0, 0, 0, 0, 1, 1, 1, 1],), "a_MidEigenvalues" => ("SL" => [0, 2, 0, 0, 0, 0, 3, 3, 4, 4],), "a_MaxEigenvalues" => ("SL" => [0,
        2, 0, 0, 0, 0, 5, 5, 9, 9],)]),
    ("Eigenvalues", [[("ST", T, [1, 2, 3])]], (), ["a_MinEigenvalues" => (), "a_MidEigenvalues" => (), "a_MaxEigenvalues" => ()]),
# values
    ("ModulusPhase", [[("ST", T, [3, -3, 0, 4, 0, -1])]], (), ["a_ModulusPhase" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 5, 3, 1, .927295218002, 3.14159265359,
        -1.570796326795],)]),
    ("ModulusPhase", [[("VP", P, [3, 0, 4, 4, 0, -3])]], (), ["a_ModulusPhase" => ("VP" => [.5, .25, 2, 5, 0, 5, .927295218002, 0, -.643501108793],)]),
    ("HarmonicToTime", [[("ST", T, [1, 1, 2, 0, 1, 1])]], ("NumSteps" => 4,), ["a_HarmonicToTime" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 2, 0, -1, -1, -1, -1, -2, 0,
        1, 1],)]),
    ("HarmonicToTime", [[("ST", T, [1, 1, 2, 0, 1, 1])]], ("NumSteps" => 4, "TimeSign" => 1,), ["a_HarmonicToTime" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 2, 0, 1, 1,
        -1, -1, -2, 0, -1, -1],)]),
    ("HarmonicToTime", [[("ST", T, [1, 1, 2, 0, 1, 1])]], ("NumSteps" => 3, "Frequency" => 0,), ["a_HarmonicToTime" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 2, 1, 1, 2,
        1, 1, 2],)]),
    ("ModifyComponents", [[("ST", T, [1, 3, 5])]], (), ["a" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 2.524412954424, 0],)]),
    ("ModifyComponents", [[("VT", T, [1, 2, 3, 4, 5, 6, 7, 8, 9])]], ("Expression0" => "w0 * v1", "OtherView" => 0,), ["a" => ("VT" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 2, 2, 3,
        20, 5, 6, 56, 8, 9],)]),
    ("ModifyComponents", [[("ST", T, [1, 3, 5, 2, 4, 6])]], ("Expression0" => "w0", "OtherView" => 0, "OtherTimeStep" => 0, "TimeStep" => 1,), ["a" => ("ST" => [0, 1, 0, 0,
        0, 1, 0, 0, 0, 1, 3, 5, 1, 3, 5],)]),
    ("ModifyComponents", [[("ST", T, [1, 3, 5, 2, 4, 6])]], ("Expression0" => "TimeStep+Time", "TimeStep" => 1,), ["a" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 3, 5, 2, 2,
        2],)]),
    ("ModifyComponents", [[("SL", L, [8, 9])], [("VQ", WIDE, [2, 4, 6, 2, 4, 6, 2, 4, 6, 2, 4, 6])]], ("Expression0" => "v0+w1", "OtherView" => 1,), ["b" => ("VQ" => [-1, 3,
        3, -1, -1, -1, 1, 1, 0, 0, 0, 0, 6, 4, 6, 6, 4, 6, 6, 4, 6, 6, 4, 6],)]),
    ("MathEval", [[("ST", T, [1, 3, 5])]], ("Expression0" => "v0*2+x+2*y",), ["a_MathEval" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 2, 7, 12],)]),
    ("MathEval", [[("VT", T, [3, 0, 0, 0, 4, 0, 0, 0, 12])]], (), ["a_MathEval" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 3, 4, 12],)]),
    ("MathEval", [[("VT", T, [3, 0, 0, 0, 4, 0, 0, 0, 12])]], ("Expression0" => "v0", "Expression1" => "x", "Expression2" => "v0+v1",), ["a_MathEval" => ("VT" => [0, 1, 0, 0,
        0, 1, 0, 0, 0, 3, 0, 3, 0, 1, 4, 0, 0, 0],)]),
    ("MathEval", [[("VT", T, [3, 0, 0, 0, 4, 0, 0, 0, 12])]], ("Expression0" => "v0", "Expression3" => "v1", "Expression8" => "v2",), ["a_MathEval" => ("TT" => [0, 1, 0, 0,
        0, 1, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 12],)]),
    ("MathEval", [[("ST", T, [1, 3, 5])], [("ST", T, [10, 20, 30])]], ("Expression0" => "v0+w0", "OtherView" => 1,), ["b_MathEval" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 20,
        40, 60],)]),
    ("MathEval", [[("ST", T, [1, 3, 5])], [("ST", T, [10, 20, 30])]], ("Expression0" => "v0+w0", "OtherView" => 1, "ForceInterpolation" => 1,), ["b_MathEval" => ("ST" => [0,
        1, 0, 0, 0, 1, 0, 0, 0, 20, 40, 60],)]),
    ("MathEval", [[("ST", T, [1, 3, 5])], [("ST", T, [10, 20, 30])]], ("Expression0" => "v0+w0", "OtherView" => 1, "ForceInterpolation" => 1, "Dimension" => 1,),
        ["b_MathEval" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 10, 20, 30],)]),
    ("MathEval", [[("ST", T, [1, 3, 5, 2, 4, 6])]], ("Expression0" => "v0*10",), ["a_MathEval" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 10, 30, 50, 20, 40, 60],)]),
    ("MathEval", [[("ST", T, [1, 3, 5, 2, 4, 6])]], ("Expression0" => "v0*10", "TimeStep" => 1,), ["a_MathEval" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 20, 40, 60],)]),
    ("Scal2Vec", [[("ST", T, [1, 3, 5])], [("ST", T, [10, 30, 50])], [("ST", T, [100, 300, 500])]], ("ViewX" => 0, "ViewY" => 1, "ViewZ" => 2, "NameNewView" => "packed",),
        ["packed" => ("VT" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 10, 100, 3, 30, 300, 5, 50, 500],)]),
    ("Scal2Vec", [[("ST", T, [1, 3, 5, 2, 4, 6])]], ("ViewX" => 0,), ["NewView" => ("VT" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 3, 0, 0, 5, 0, 0, 2, 0, 0, 4, 0, 0, 6, 0,
        0],)]),
    ("Scal2Tens", [[("ST", T, [1, 3, 5])], [("ST", T, [10, 30, 50])]], ("NumberOfComponents" => 9, "View0" => 0, "View4" => 1,), ["NewView" => ("TT" => [0, 1, 0, 0, 0, 1, 0,
        0, 0, 1, 0, 0, 0, 10, 0, 0, 0, 0, 3, 0, 0, 0, 30, 0, 0, 0, 0, 5, 0, 0, 0, 50, 0, 0, 0, 0],)]),
    ("Scal2Tens", [[("ST", T, [1, 3, 5])], [("ST", T, [10, 30, 50])]], ("NumberOfComponents" => 3, "View0" => 0, "View1" => 1,), ["NewView" => ("VT" => [0, 1, 0, 0, 0, 1, 0,
        0, 0, 1, 10, 0, 3, 30, 0, 5, 50, 0],)]),
    ("Summation", [[("ST", T, [1, 3, 5])], [("ST", T, [10, 30, 50])]], ("View 0" => 0, "View 1" => 1, "Resuling View Name" => "sum",), ["sum" => ("ST" => [0, 1, 0, 0, 0, 1,
        0, 0, 0, 11, 33, 55],)]),
# sections
    ("CutPlane", [[("ST", T, [1, 3, 5])]], ("A" => 1, "B" => 0, "C" => 0, "D" => -.5,), ["a_Levelset" => ("SL" => [.5, .5, 0, .5, 0, 0, 2, 4],)]),
    ("CutPlane", [[("SS", S, [1, 2, 3, 4])]], ("A" => 0, "B" => 0, "C" => 1, "D" => -.5,), ["a_Levelset" => ("ST" => [0, .5, 0, 0, 0, .5, .5, .5, .5, 2.5, 3, 3.5],)]),
    ("CutPlane", [[("SH", H, [0, 0, 0, 0, 1, 1, 1, 1])]], ("A" => 0, "B" => 0, "C" => 1, "D" => -.5,), ["a_Levelset" => ("ST" => [0, .5, 0, .5, .5, 1, .5, .5, .5, .5, .5, .5,
        .5, 1, .5, 0, 0, .5, .5, .5, .5, .5, .5, .5, .5, .5, 0, .5, 1, 1, .5, .5, .5, .5, .5, .5, 1, 1, .5, 0, .5, .5, .5, .5, .5, .5, .5, .5], "SQ" => [.5, .5, 0, 0, 0, .5,
        .5, 0, .5, .5, .5, .5, .5, .5, .5, .5, 1, .5, .5, 1, 1, 1, .5, .5, .5, .5, .5, .5, .5, .5, .5, .5],)]),
    ("CutPlane", [[("ST", T, [9, 3, 5])]], ("A" => 1, "B" => 1, "C" => 0, "D" => 0,), ["a_Levelset" => ()]),
    ("CutPlane", [[("ST", T, [4, 5, 6])]], ("A" => 0, "B" => 0, "C" => 1, "D" => 0,), ["a_Levelset" => ("SL" => [0, 1, 0, 0, 0, 0, 4, 5],)]),
    ("CutPlane", [[("ST", T, [2, 6, 4, 20, 60, 40])]], ("A" => 1, "B" => 0, "C" => 0, "D" => -.5,), ["a_Levelset" => ("SL" => [.5, .5, 0, .5, 0, 0, 4, 5, 40, 50],)]),
    ("CutPlane", [[("SS", S, [1, 2, 3, 4]), ("SS", LOW, [1, 2, 3, 4])]], ("A" => 0, "B" => 0, "C" => 1, "D" => -.5, "ExtractVolume" => -1,), ["a_Levelset" => ("SS" => [0, 1,
        0, 0, 0, 0, 1, 0, -2, -2, -2, -1, 1, 2, 3, 4], "SI" => [0, .5, 0, 0, 1, 0, 0, 0, .5, 0, 0, 1, .5, .5, .5, 0, 0, 0, 2.5, 3, 3.5, 1, 2, 3],)]),
    ("CutPlane", [[("SS", S, [1, 2, 3, 4]), ("SS", LOW, [1, 2, 3, 4])]], ("A" => 0, "B" => 0, "C" => 1, "D" => -.5, "ExtractVolume" => 1,), ["a_Levelset" => ("SS" => [0, .5,
        0, 0, 0, 0, .5, 0, .5, .5, .5, 1, 2.5, 3, 3.5, 4],)]),
    ("CutPlane", [[("SS", S, [1, 2, 3, 4])]], ("View" => 0, "RecurLevel" => 0, "TargetError" => 0, "Visible" => 0,), ["a_Levelset" => ("ST" => [.01, .01, .01, 0, .99, 0, 0,
        0, .99, 1.01, 2.99, 3.98],)]),
    ("CutSphere", [[("SS", S, [0, 10, 20, 30, 0, 20, 40, 60])]], ("R" => .5,), ["a_Levelset" => ("ST" => [.25, 0, 0, 0, .25, 0, 0, 0, .25, 2.5, 5, 7.5, 5, 10, 15],)]),
    ("CutSphere", [[("SL", L, [1, 3])]], ("R" => 1,), ["a_Levelset" => ("SP" => [.5, 0, 0, 1.5],)]),
    ("CutSphere", [[("ST", T, [1, 2, 3])]], ("R" => 2,), ["a_Levelset" => ()]),
    ("CutSphere", [[("ST", T, [1, 2, 3])]], ("R" => 2, "ExtractVolume" => -1,), ["a_Levelset" => ("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 2, 3],)]),
    ("CutSphere", [[("ST", T, [1, 2, 3])]], ("R" => 2, "ExtractVolume" => 1,), ["a_Levelset" => ()]),
    ("Isosurface", [[("SS", S, [0, 1, 2, 3])]], ("Value" => 1.5,), ["a_Levelset_0" => ("SQ" => [0, 0, .75, .5, .75, 0, 0, .5, 0, .5, .25, 0, 1.5, 1.5, 1.5, 1.5],)]),
    ("Isosurface", [[("SS", S, [0, 1, 1, 1])]], ("Value" => .5,), ["a_Levelset_0" => ("ST" => [.5, 0, 0, 0, .5, 0, 0, 0, .5, .5, .5, .5],)]),
    ("Isosurface", [[("SH", H, [0, 0, 0, 0, 1, 1, 1, 1])]], ("Value" => .5,), ["a_Levelset_0" => ("ST" => [0, .5, 0, .5, .5, 1, .5, .5, .5, .5, .5, .5, .5, 1, .5, 0, 0, .5,
        .5, .5, .5, .5, .5, .5, .5, .5, 0, .5, 1, 1, .5, .5, .5, .5, .5, .5, 1, 1, .5, 0, .5, .5, .5, .5, .5, .5, .5, .5], "SQ" => [0, 0, .5, .5, 0, .5, .5, 0, .5, .5, .5,
        .5, .5, .5, .5, .5, 1, .5, .5, 1, .5, .5, 1, 1, .5, .5, .5, .5, .5, .5, .5, .5],)]),
    ("Isosurface", [[("ST", T, [0, 1, 0, 0, 0, 1])]], ("Value" => .5,), ["a_Levelset_0" => ("SL" => [.5, .5, 0, .5, 0, 0, .5, .5],), "a_Levelset_1" => ("SL" => [0, .5, .5,
        .5, 0, 0, .5, .5],)]),
    ("Isosurface", [[("SQ", Q, [0, 1, 2, 1])]], ("Value" => .5,), ["a_Levelset_0" => ("SL" => [.5, .25, 0, .25, 0, 0, .5, .5, .25, 0, .25, .5, 0, 0, .5, .5],)]),
    ("Isosurface", [[("SL", L, [0, 1])]], ("Value" => .5,), ["a_Levelset_0" => ("SP" => [1, 0, 0, .5],)]),
    ("Isosurface", [[("ST", T, [4, 5, 6])]], ("Value" => 0,), ["a_Levelset_0" => ()]),
    ("Isosurface", [[("ST", T, [0, 0, 0])]], ("Value" => 0,), ["a_Levelset_0" => ("SL" => [0, 1, 0, 0, 0, 0, 0, 0],)]),
    ("Isosurface", [[("SS", S, [0, 1, 1, 1]), ("SS", HIGH, [1, 1, 1, 1]), ("SS", LOW, [0, 0, 0, -1])]], ("Value" => .5, "ExtractVolume" => 1,),
        ["a_Levelset_0" => ("SS" => [0, 1, 0, 0, 0, 0, 1, 0, 1, 1, 1, 2, 1, 1, 1, 1], "SI" => [.5, 0, 0, 1, 0, 0, 0, .5, 0, 0, 1, 0, 0, 0, .5, 0, 0, 1, .5, .5, .5, 1, 1,
        1],)]),
    ("Isosurface", [[("SS", S, [0, 1, 1, 1]), ("SS", HIGH, [1, 1, 1, 1]), ("SS", LOW, [0, 0, 0, -1])]], ("Value" => .5, "ExtractVolume" => -1,),
        ["a_Levelset_0" => ("SS" => [0, 0, 0, .5, 0, 0, .5, 0, 0, .5, 0, 0, 0, .5, .5, .5, 0, 1, 0, 0, 0, 0, 1, 0, -2, -2, -2, -1, 0, 0, 0, -1],)]),
    ("Isosurface", [[("SI", I, [0, 0, 0, 1, 1, 1]), ("SY", Y, [0, 0, 0, 0, 1])]], ("Value" => .25,), ["a_Levelset_0" => ("ST" => [.25, 1, .25, 0, 0, .75, .25, .25, .25, .25,
        .25, .25, 0, .25, 0, 0, 0, .25, .25, .25, .25, .25, .25, .25, 0, .75, 0, 0, 0, .75, .25, .25, .25, .25, .25, .25, .75, .75, 0, 0, .75, .75, .25, .25, .25, .25, .25,
        .25], "SQ" => [.25, 0, 0, .25, .75, 1, .25, 0, .25, .25, .25, .25, .25, .25, .25, .25],)]),
    ("Isosurface", [[("SS", S, [1, 2, 3, 4, 2, 4, 6, 8])], [("SS", S, [0, 10, -5, 1, 100, 110, 95, 101])]], ("View" => 0, "Value" => 2, "OtherView" => 1,),
        ["a_Levelset_0" => ("ST" => [1, 0, 0, 0, .5, 0, 0, 0, .333333333333, 10, -2.5, .333333333333],), "a_Levelset_1" => ()]),
    ("Isosurface", [[("SS", S, [1, 2, 3, 4, 2, 4, 6, 8])], [("SS", S, [0, 10, -5, 1, 100, 110, 95, 101])]], ("View" => 0, "Value" => 2, "OtherView" => 1,
        "OtherTimeStep" => 1,), ["a_Levelset_0" => ("ST" => [1, 0, 0, 0, .5, 0, 0, 0, .333333333333, 110, 97.5, 100.333333333333],), "a_Levelset_1" => ()]),
    ("Isosurface", [[("SS", S, [1, 2, 3, 4, 2, 4, 6, 8])], [("VS", S, [0, 1, 2, 10, 1, 2, -5, 1, 2, 1, 1, 2])]], ("View" => 0, "Value" => 2, "OtherView" => 1,
        "OtherTimeStep" => -1,), ["a_Levelset_0" => ("VT" => [1, 0, 0, 0, .5, 0, 0, 0, .333333333333, 10, 1, 2, -2.5, 1, 2, .333333333333, 1, 2],), "a_Levelset_1" => ()]),
]
@testset "views made by a plugin" begin
    for (plugin, views, options, expected) in CASES
        session() do
            found = changed(views, plugin, options)
            @test first.(found) == first.(expected) && all(near(last(a), Dict(last(b))) || plugin in ("Skin", "Isosurface") && nodes_of(last(a)) == nodes_of(Dict(last(b))) for (a, b) in zip(found, expected)) || (plugin, options, found)
        end
    end
end

@testset "views beyond those of Gmsh" begin
    session() do
        flow = ("VT", T, [0, 0, 0, 0, 1, 0, -1, 0, 0])
        for (plugin, views, options, expected) in [
            ("Vorticity", [[flow]], (), ["a_Vorticity" => ("VT" => [T; 0; 0; 2; 0; 0; 2; 0; 0; 2],)]), ("Vorticity", [[("ST", T, [1, 2, 3])]], (), ["a_Vorticity" => ()]),
            # The number of elements at each node.
            ("Density", [[("ST", T, [9, 9, 9]), ("ST", U, [8, 8, 8]), ("SL", L, [1, 2])]], (), ["a_Density" => ("ST" => [T; 2; 2; 2; U; 2; 1; 2], "SL" => [L; 2; 1])]),
            # Gmsh gives no value for the first two, and raises by the values of step 0 in the third.
            ("Lambda2", [[flow]], (), ["a_Lambda2" => ("ST" => [T; -1; -1; -1],)]), ("Lambda2", [[("VT", T, [0, 0, 0, 1, 0, 0, 0, -1, 0])]], (), ["a_Lambda2" => ("ST" => [T; 1; 1; 1],)]),
            ("SphericalRaise", [[("ST", AXES, [1, 2, 3, 10, 20, 30])]], ("TimeStep" => 1,), ["a" => ("ST" => [11, 0, 0, 0, 22, 0, 0, 0, 33, 1, 2, 3, 10, 20, 30],)]),
            # Gmsh ends on these two.
            ("Gradient", [[("ST", FLAT, [1, 2, 3])]], (), ["a_Gradient" => ()]), ("MathEval", [[("ST", T, [1, 3, 5])]], ("Expression0" => "v0", "PhysicalGroup" => 2), ["a_MathEval" => ()]),
            # The gradient of a cell of height 1e-6, and a mean over the last interval of time too.
            ("Gradient", [[("ST", [0, 1, 0, 0, 0, 1e-6, 0, 0, 0], [1, 2, 1 + 2e-6])]], (), ["a_Gradient" => ("VT" => [0; 1; 0; 0; 0; 1e-6; 0; 0; 0; repeat([1, 2, 0], 3)],)])]
            A.clear(); found = changed(views, plugin, options)
            @test first.(found) == first.(expected) && all(near(last(a), Dict(last(b)); atol=1e-9) for (a, b) in zip(found, expected)) || (plugin, options, found)
        end
    end
end

@testset "points become triangles and tetrahedra, principal directions" begin
    session() do
        points = [0 1 0 0 .25 .4 .15; 0 0 1 0 .25 .2 .2; 0 0 0 1 .25 .15 .45]; value = 10.0:10:70
        source = V.add("points"); V.add_list_data(source, "SP", 7, vec([points; value']))
        for (plugin, type, n) in (("Triangulate", "ST", 3), ("Tetrahedralize", "SS", 4))
            cells = reshape(made(plugin, "View" => 0)[type], 4n, :); total = 0.0
            for c in eachcol(cells)
                corners = reshape(c, n, 4); total += n == 4 ? abs(det(corners[2:4, 1:3] .- corners[1:1, 1:3])) / 6 : 0
                @test all(r -> any(k -> r == [points[:, k]; value[k]], 1:7), eachrow(corners))
            end
            # The tetrahedra fill the hull.
            @test n == 3 ? size(cells, 2) >= 5 : isapprox(total, 1 / 6; atol=1e-12)
        end
        tensor = [2.0 1 0; 1 3 1; 0 1 4]; list_view(("TP", [P; vec(tensor')]); name="tensor")
        # The vectors of Gmsh 4.15.2; the sign is free.
        for (tag, name, vector) in zip(run_plugin("Eigenvectors"), ("Min", "Mid", "Max"), ([1, 1 - √3, 2 - √3], [√3, √3, -√3], [1, 1 + √3, 2 + √3]))
            direction = data(tag)["VP"][4:6]; @test title(tag) == "tensor_$(name)Eigenvectors" && min(norm(direction - vector), norm(direction + vector)) < 1e-12
        end
    end
end

@testset "steps without data, times, and text" begin
    session() do
        mktempdir() do directory
            path = joinpath(directory, "steps.pos"); write(path, "View \"v\" { ST(0,0,0,1,0,0,0,1,0){1,1,1,2,2,2,4,4,4,7,7,7}; TIME{0,1,3,4}; };"); A.merge(path)
        end
        # From step 0 and from step 1. Gmsh leaves out the last interval and gives 7.5 and 6.
        for (first, sum) in ((0, 13), (1, 11.5)); @test near(made("Integrate", "View" => 0, "OverTime" => first), Dict("ST" => [T; sum; sum; sum])); end; set("Integrate", "View" => -1, "OverTime" => -1)
        a = list_view(("ST", [T; 1; 2; 3])); strings(k) = V.get_list_data_strings(a, k, -1, true)
        set("Annotate", "Text" => "hello", "ThreeD" => 1, "X" => 1, "Y" => 2, "Z" => 3); A.plugin.run("Annotate"); @test strings(1) == (["T3"], ["hello"], [1, 2, 3, 0])
        set("Annotate", "Text" => "again"); A.plugin.run("Annotate"); @test strings(2) == (["T3"], ["hello", "again"], [1, 2, 3, 0, 1, 2, 3, 0])
        set("Annotate", "ThreeD" => 0); A.plugin.run("Annotate"); @test strings(1) == (["T2"], ["again"], [1, 2, 0, 0])
    end
end

# ------------------------------------------------------------------ options
@testset "unknown names, options and views" begin
    session() do
        number, string = A.plugin.set_number, A.plugin.set_string; run_with(plugin, options...) = (set(plugin, options...); A.plugin.run(plugin))
        for (message, table) in ("unknown plugin" => [(A.plugin.run, ("None",)), (number, ("None", "View", 1))], "unknown numeric option" => [(number, (p, "Bogus", 1.0)) for p in ("MinMax", "Gradient", "CutPlane", "Isosurface", "CutMesh")],
                "unknown string option" => [(string, ("NewView", "Bogus", "x")), (string, ("MinMax", "View", "0")), (string, ("CutMesh", "Filename", "x"))], "no views exist" => [(A.plugin.run, ("MinMax",))],
                ArgumentError => [(number, ("NewView", "Type", 1.0)), (number, ("MinMax", "View", "x")), (number, ("MinMax", "View", true)), (number, ("MinMax", "View", Inf)),
                    (number, ("MinMax", 3, 1.0)), (string, ("NewView", "Type", 3)), (A.plugin.run, (3,))])
            @test accepted(message, Any[table...]; kept=V.get_tags) == []
        end
        foreach(k -> list_view(("ST", [T; k; 3k; 5k])), 1:2); list_view(("ST", [T; 1:3; U; 1:3], 2)); both = () -> data.(V.get_tags())
        for (message, table) in ("View[77] does not exist" => [(run_with, (p, "View" => 77)) for p in ("MinMax", "CutPlane", "Isosurface")], "plane normal" => [(run_with, ("CutPlane", "View" => 0, "A" => 0, "B" => 0, "C" => 0))],
                "unknown identifier" => [(run_with, ("MathEval", "View" => 0, "Expression0" => e)) for e in ("v9", "F2")], ArgumentError => [(run_with, ("MathEval", "Expression0" => "v0+*"))],
                ErrorException => [(run_with, ("Lambda2", "View" => 0, "Eigenvalue" => 4))], ErrorException => [(run_with, ("SphericalRaise", "View" => 0, "TimeStep" => 5))],
                ErrorException => [(run_with, ("HarmonicToTime", "View" => 0, "NumSteps" => 0)), (run_with, ("HarmonicToTime", "NumSteps" => 4, "ImaginaryPart" => 5)), (run_with, ("ModulusPhase", "View" => 0, "ImaginaryPart" => 2))],
                "could not find any view" => [(run_with, ("Scal2Vec",))], "View[88] does not exist" => [(run_with, ("Scal2Vec", "ViewX" => 88))], "incompatible element structure" => [(run_with, ("Scal2Vec", "ViewX" => 2, "ViewY" => 0))],
                ErrorException => [(run_with, ("Warp", "View" => 0, "OtherView" => 2))], "OtherView index must be an integer" => [(run_with, ("Warp", "OtherView" => 2.5))], "View[99] does not exist" => [(run_with, ("Warp", "OtherView" => 99))])
            @test accepted(message, Any[table...]; kept=both) == []
        end
        # A step that does not exist: the first one is taken, with an error message.
        A.option("General.AbortOnError", 0); run_with("ModifyComponents", "View" => 0, "Expression0" => "9.", "TimeStep" => 4)
        @test near(data(0), Dict("ST" => [T; 9; 9; 9])) && occursin("Invalid time step (4)", A.logger.get_last_error())
    end
end

@testset "numbers and tags of views, options after clear" begin
    session() do
        scalar(tag, value) = (V.add(string(tag), tag); V.add_list_data(tag, "SP", 1, [0.0, 0, 0, value])); at(tag) = first(V.probe(tag, 0, 0, 0))
        foreach(tag -> scalar(tag, tag), (9, 3, 1, 4)); @test V.get_tags() == [9, 3, 1, 4] && V.get_index.(V.get_tags()) == 0:3
        # A tag given by the caller moves the automatic ones on, as in Gmsh.
        @test run_plugin("MinMax", "View" => 0) == [13, 14] && at.((13, 14)) == ([9], [9])
        V.add("replacement", 3); V.add_alias(9, false, 1); @test V.get_tags() == [9, 4, 13, 14, 3, 1]
        V.remove(9); @test V.get_index.((9, 4)) == (-1, 0); scalar(9, 99)
        @test at.((1, 9)) == ([9], [99]) && V.add("next") == 18 && V.get_tags() == [4, 13, 14, 3, 1, 9, 18]; before = V.get_tags()
        mktempdir() do directory
            path = joinpath(directory, "ordered.geo"); text = "Plugin(MinMax).View=0;Plugin(MinMax).Run;Alias View[0];"
            write(path, text * "Delete View[0];Exit 2;"); @test_throws ArgumentError A.merge(path); @test V.get_tags() == before
            write(path, text); A.merge(path); @test V.get_tags() == [before; 19:21] && all(==([4]), at.(19:21))
        end
        names() = (foreach((n, x) -> V.add_list_data(V.add(n), "SP", 1, [0.0, 0, 0, x]), ("a", "b"), (1, 2)); A.plugin.run("MinMax"); title.(V.get_tags()))
        # `clear` keeps the options, as in Gmsh; a new session starts with the last view.
        A.clear(); @test names() == ["a", "b", "a_Min", "a_Max"]; set("MinMax", "Run" => 1); @test length(V.get_tags()) == 6
        A.finalize(); A.initialize(); A.option("General.Terminal", 0); @test names() == ["a", "b", "b_Min", "b_Max"]
    end
end
end
