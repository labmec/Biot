SetFactory("OpenCASCADE");

// ==================================================
// PARAMETERS
// ==================================================

lc = 50.0;

// Half thickness of the weak zone
d = 5.0;

// Original fault coordinates
xb = 50.0;
xt = 90.0;
H  = 200.0;

// Horizontal offset for a perpendicular distance d
slope = (xt - xb)/H;
dx = d*Sqrt(1 + slope*slope);

// ==================================================
// POINTS
// ==================================================

// Main domain corners
Point(1) = {0,   0,   0, lc};
Point(2) = {200, 0,   0, lc};
Point(3) = {0,   200, 0, lc};
Point(4) = {200, 200, 0, lc};

// Weak zone endpoints - bottom
Point(1001) = {xb-dx, 0, 0, lc};
Point(1002) = {xb+dx, 0, 0, lc};

// Weak zone endpoints - top
Point(1003) = {xt-dx, H, 0, lc};
Point(1004) = {xt+dx, H, 0, lc};

// Additional bottom and top regions
Point(21) = {0,   -20, 0, lc};
Point(22) = {200, -20, 0, lc};
Point(23) = {0,   220, 0, lc};
Point(24) = {200, 220, 0, lc};

// ==================================================
// LINES
// ==================================================

// Bottom interface
Line(1) = {1, 1001};
Line(2) = {1001, 1002};
Line(3) = {1002, 2};

// Top interface
Line(4) = {3, 1003};
Line(5) = {1003, 1004};
Line(6) = {1004, 4};

// Left and right boundaries
Line(7) = {1, 3};
Line(8) = {2, 4};

// Additional bottom region
Line(9)  = {1, 21};
Line(10) = {21, 22};
Line(11) = {22, 2};

// Additional top region
Line(12) = {3, 23};
Line(13) = {23, 24};
Line(14) = {24, 4};

// Weak zone boundaries
Line(100) = {1001, 1003};
Line(101) = {1002, 1004};

// ==================================================
// SURFACES
// ==================================================

// Left domain
Curve Loop(1) = {1, 100, -4, -7};
Plane Surface(1) = {1};

// Right domain
Curve Loop(2) = {3, 8, -6, -101};
Plane Surface(2) = {2};

// Weak zone
Curve Loop(3) = {2, 101, -5, -100};
Plane Surface(3) = {3};

// Additional bottom region
Curve Loop(4) = {9, 10, 11, -3, -2, -1};
Plane Surface(4) = {4};

// Additional top region
Curve Loop(5) = {4, 5, 6, -14, -13, -12};
Plane Surface(5) = {5};

// ==================================================
// PHYSICAL GROUPS
// ==================================================

// Entire computational domain
Physical Surface("domain") = {1, 2, 4, 5};

// Individual regions
Physical Surface("left_domain") = {1};
Physical Surface("right_domain") = {2};
Physical Surface("Fault_zone") = {3};
Physical Surface("extra_bottom") = {4};
Physical Surface("extra_top") = {5};

// Weak zone interfaces
Physical Curve("weak_left") = {100};
Physical Curve("weak_right") = {101};

// External boundaries
Physical Curve("bottom") = {10};
Physical Curve("top") = {13};
Physical Curve("left") = {9, 7, 12};
Physical Curve("right") = {11, 8, 14};

// Internal horizontal interfaces
Physical Curve("interface_bottom") = {1, 2, 3};
Physical Curve("interface_top") = {4, 5, 6};

// ==================================================
// MESH OPTIONS
// ==================================================

lcWeak = d;

Mesh.MeshSizeMin = lcWeak;
Mesh.MeshSizeMax = lc;

// Distance from weak zone boundaries
Field[1] = Distance;
Field[1].CurvesList = {100, 101};
Field[1].Sampling = 100;

// Refinement near the weak zone
Field[2] = Threshold;
Field[2].InField = 1;
Field[2].SizeMin = lcWeak;
Field[2].SizeMax = lc;
Field[2].DistMin = d/2;
Field[2].DistMax = 5*d;

// Background mesh field
Background Field = 2;

Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;

Mesh.Algorithm = 6;