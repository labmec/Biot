SetFactory("OpenCASCADE");

// ==================================================
// PARAMETERS
// ==================================================

lc = 50.0;

// ==================================================
// LAYER POINTS - 3 LAYERS
// ==================================================

Point(1)  = {0,   0,   0, lc};
Point(2)  = {200, 0,   0, lc};

// Interface between bottom and middle layers
Point(7)  = {0,   95,  0, lc};
Point(8)  = {69,  95,  0, lc};
Point(9)  = {200, 75,  0, lc};
Point(10) = {65,  75,  0, lc};

// Interface between middle and top layers
Point(15) = {0,  135, 0, lc};
Point(16) = {77, 135, 0, lc};
Point(17) = {200,115, 0, lc};
Point(18) = {73, 115, 0, lc};

Point(19) = {0,   200, 0, lc};
Point(20) = {200, 200, 0, lc};

// Fault endpoints
Point(1001) = {50, 0,   0, lc};
Point(1002) = {90, 200, 0, lc};

// Extra
Point(21) = {0,   -20,   0, lc};
Point(22) = {200,   -20,   0, lc};
Point(23) = {0,   220,   0, lc};
Point(24) = {200,   220,   0, lc};

// ==================================================
// OUTER BOUNDARY AND LAYER INTERFACES
// ==================================================

// Bottom boundary
Line(1)   = {1,1001};
Line(2)   = {1001,2};

// Bottom/middle interface
Line(3)   = {7,8};
Line(4)   = {9,10};

// Middle/top interface
Line(5)   = {15,16};
Line(6)   = {17,18};

// Top boundary
Line(7)   = {19,1002};
Line(8)   = {1002,20};

// Left boundary
Line(9)   = {1,7};
Line(10)  = {7,15};
Line(11)  = {15,19};

// Right boundary
Line(12)  = {2,9};
Line(13)  = {9,17};
Line(14)  = {17,20};

// Extra Lines
Line(15) = {1, 21};
Line(16) = {21, 22};
Line(17) = {22, 2};
Line(18) = {19, 23};
Line(19) = {23, 24};
Line(20) = {24, 20};

// ==================================================
// FAULT GEOMETRY
// ==================================================

// The fault is split at each geological interface.
// No Plot Line/PostProc geometry is generated.
Line(100) = {1001,10};
Line(101) = {10,8};
Line(102) = {8,18};
Line(103) = {18,16};
Line(104) = {16,1002};

// ==================================================
// LAYER SURFACES
// ==================================================

// -------------------------
// Layer 1 (bottom)
// -------------------------
ll = newreg;
Curve Loop(ll) = {1,100,101,-3,-9};
Plane Surface(1) = {ll};

ll = newreg;
Curve Loop(ll) = {2,12,4,-100};
Plane Surface(2) = {ll};

// -------------------------
// Layer 2 (middle)
// -------------------------
ll = newreg;
Curve Loop(ll) = {3,102,103,-5,-10};
Plane Surface(3) = {ll};

ll = newreg;
Curve Loop(ll) = {-4,13,6,-102,-101};
Plane Surface(4) = {ll};

// -------------------------
// Layer 3 (top)
// -------------------------
ll = newreg;
Curve Loop(ll) = {5,104,-7,-11};
Plane Surface(5) = {ll};

ll = newreg;
Curve Loop(ll) = {-6,14,-8,-104,-103};
Plane Surface(6) = {ll};

ll = newreg;
Curve Loop(ll) = {15, 16, 17, -2, -1};
Plane Surface(7) = {ll};

ll = newreg;
Curve Loop(ll) = {18, 19, 20, -8, -7};
Plane Surface(8) = {ll};

// ==================================================
// PHYSICAL GROUPS
// ==================================================

// Entire domain
Physical Surface("domain") = {1,2,3,4,5,6,7,8};

// Geological layers
Physical Surface("layer_11") = {1};
Physical Surface("layer_12") = {2};

Physical Surface("layer_21") = {3};
Physical Surface("layer_22") = {4};

Physical Surface("layer_31") = {5};
Physical Surface("layer_32") = {6};

// Fault
// Middle-layer fault segment kept separate as ResFault,
// following the intent of the original mesh.
Physical Curve("Fault") = {100,101,104};
Physical Curve("ResFault") = {102,103};

// External boundaries
Physical Curve("bottom") = {16};
Physical Curve("top")    = {19};
Physical Curve("left")   = {15,9,10,11,18};
Physical Curve("right")  = {17,12,13,14,20};

// Horizontal geological interfaces
Physical Curve("interface_1") = {3,4};
Physical Curve("interface_2") = {5,6};

// Point boundary conditions
Physical Point("dirY") = {1};
Physical Point("dirX") = {2};

// ==================================================
// MESH OPTIONS
// ==================================================

Mesh.MeshSizeMin = lc/10;
Mesh.MeshSizeMax = lc;

// Distance field from the fault
Field[1] = Distance;
Field[1].CurvesList = {100,101,102,103,104};

Field[2] = Threshold;
Field[2].InField = 1;
Field[2].SizeMin = lc/4;
Field[2].SizeMax = lc;
Field[2].DistMin = 5;
Field[2].DistMax = 25;

// Extra refinement at the fault tips
Field[3] = Distance;
Field[3].PointsList = {1001,1002};

Field[4] = Threshold;
Field[4].InField = 3;
Field[4].SizeMin = lc/12;
Field[4].SizeMax = lc/4;
Field[4].DistMin = 2;
Field[4].DistMax = 10;

// Combine both fields
Field[5] = Min;
Field[5].FieldsList = {2,4};

Background Field = 5;

Mesh.Algorithm = 6;