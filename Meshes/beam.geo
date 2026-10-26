// Structured quadrilateral mesh of [0, 8] x [0, 4].
// Change nx and ny independently (positive integers).
DefineConstant[
  nx = {16, Min 1, Step 1, Name "Mesh/Elements in x"},
  ny = {8, Min 1, Step 1, Name "Mesh/Elements in y"}
];

Point(1) = {0, 0, 0};
Point(2) = {10, 0, 0};
Point(3) = {10, 4, 0};
Point(4) = {0, 4, 0};

Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

// Gmsh transfinite counts are numbers of nodes, hence elements + 1.
Transfinite Curve {1, 3} = nx + 1 Using Progression 1;
Transfinite Curve {2, 4} = ny + 1 Using Progression 1;
Transfinite Surface {1} = {1, 2, 3, 4};
Recombine Surface {1};
Mesh.ElementOrder = 1;

Physical Curve("bottom") = {1};
Physical Curve("right") = {2};
Physical Curve("top") = {3};
Physical Curve("left") = {4};
Physical Surface("domain") = {1};