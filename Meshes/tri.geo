SetFactory("OpenCASCADE");

// ==================================================
// PARAMETERS
// ==================================================

Lx = 10.0;
Ly = 10.0;

lc = 5.0;

// ==================================================
// POINTS
// ==================================================

Point(1) = {0,  0,  0, lc};
Point(2) = {Lx, 0,  0, lc};
Point(3) = {Lx, Ly, 0, lc};
Point(4) = {0,  Ly, 0, lc};

// ==================================================
// BOUNDARY LINES
// ==================================================

Line(1) = {1, 2}; // bottom
Line(2) = {2, 3}; // right
Line(3) = {3, 4}; // top
Line(4) = {4, 1}; // left

// ==================================================
// SURFACE
// ==================================================

Curve Loop(10) = {1, 2, 3, 4};
Plane Surface(10) = {10};

// ==================================================
// PHYSICAL GROUPS
// ==================================================

Physical Surface("domain") = {10};

Physical Curve("bottom") = {1};
Physical Curve("right")  = {2};
Physical Curve("top")    = {3};
Physical Curve("left")   = {4};
Physical Point("dxy")   = {1};

// ==================================================
// MESH OPTIONS
// ==================================================

// Unstructured triangular mesh
Mesh.Algorithm = 6; // Frontal-Delaunay

Mesh.MeshSizeMin = lc;
Mesh.MeshSizeMax = lc;

// Keep triangular elements
Mesh.RecombineAll = 0;