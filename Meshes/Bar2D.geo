// 2D bar L x H for the dynamic convergence studies (Inputs/Dynamic-Bar2D.json, targets/dynamicsBar2D.cpp).
// Structured quadrilaterals, square elements: nx elements along x, ny = nx/4 along y.
// Generate a mesh with, e.g.:  gmsh -2 -setnumber nx 8 -format msh41 Bar2D.geo -o Bar2D-nx8.msh
// nx must be a multiple of 4.
If (!Exists(nx))
    nx = 8;
EndIf
L = 1.0;
H = 0.25;
ny = nx / 4;

Point(1) = {0, 0, 0};
Point(2) = {L, 0, 0};
Point(3) = {L, H, 0};
Point(4) = {0, H, 0};

Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

// Gmsh transfinite counts are numbers of nodes, hence elements + 1.
Transfinite Curve {1, 3} = nx + 1;
Transfinite Curve {2, 4} = ny + 1;
Transfinite Surface {1} = {1, 2, 3, 4};
Recombine Surface {1};
Mesh.ElementOrder = 1;

Physical Curve("bottom") = {1};
Physical Curve("right") = {2};
Physical Curve("top") = {3};
Physical Curve("left") = {4};
Physical Surface("domain") = {1};
