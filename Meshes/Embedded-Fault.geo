SetFactory("OpenCASCADE");

// ==================================================
// PARAMETERS
// ==================================================

lc = 50.0;

// ==================================================
// POINTS
// ==================================================

// Main domain corners
Point(1) = {0,   0,   0, lc};
Point(2) = {200, 0,   0, lc};
Point(3) = {0,   200, 0, lc};
Point(4) = {200, 200, 0, lc};

// Fault endpoints
Point(1001) = {50, 0,   0, lc}; //50
Point(1002) = {80, 200, 0, lc}; //90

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
Line(2) = {1001, 2};

// Top interface
Line(3) = {3, 1002};
Line(4) = {1002, 4};

// Left and right boundaries
Line(5) = {1, 3};
Line(6) = {2, 4};

// Additional bottom region
Line(7) = {1, 21};
Line(8) = {21, 22};
Line(9) = {22, 2};

// Additional top region
Line(10) = {3, 23};
Line(11) = {23, 24};
Line(12) = {24, 4};

// Fault
Line(100) = {1001, 1002};

// ==================================================
// SURFACES
// ==================================================

// Left side of the fault
Curve Loop(1) = {1, 100, -3, -5};
Plane Surface(1) = {1};

// Right side of the fault
Curve Loop(2) = {2, 6, -4, -100};
Plane Surface(2) = {2};

// Additional bottom region
Curve Loop(3) = {7, 8, 9, -2, -1};
Plane Surface(3) = {3};

// Additional top region
Curve Loop(4) = {3, 4, -12, -11, -10};
Plane Surface(4) = {4};

// ==================================================
// PHYSICAL GROUPS
// ==================================================

// Entire computational domain
Physical Surface("domain") = {1, 2, 3, 4};

// Individual regions
Physical Surface("left_domain") = {1};
Physical Surface("right_domain") = {2};
Physical Surface("extra_bottom") = {3};
Physical Surface("extra_top") = {4};

// Fault
Physical Curve("Fault") = {100};

// External boundaries
Physical Curve("bottom") = {8};
Physical Curve("top") = {11};
Physical Curve("left") = {7, 5, 10};
Physical Curve("right") = {9, 6, 12};

// Internal horizontal interfaces
Physical Curve("interface_bottom") = {1, 2};
Physical Curve("interface_top") = {3, 4};

/ ==================================================
// MESH OPTIONS
// ==================================================

Mesh.MeshSizeMin = lc/12;
Mesh.MeshSizeMax = lc;

// Refinement along the fault
Field[1] = Distance;
Field[1].CurvesList = {100};

Field[2] = Threshold;
Field[2].InField = 1;
Field[2].SizeMin = lc/4;
Field[2].SizeMax = lc;
Field[2].DistMin = 5;
Field[2].DistMax = 25;

// Refinement at the fault endpoints
Field[3] = Distance;
Field[3].PointsList = {1001, 1002};

Field[4] = Threshold;
Field[4].InField = 3;
Field[4].SizeMin = lc/12;
Field[4].SizeMax = lc;
Field[4].DistMin = 2;
Field[4].DistMax = 10;

// Combine refinement fields
Field[5] = Min;
Field[5].FieldsList = {2, 4};

Background Field = 5;

Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;

Mesh.Algorithm = 6;