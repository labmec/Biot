// Unit disk split into four transfinite triangular sectors.
// All sectors meet at the center; there is no central square.

n = 10;
R = 1;
Point(1) = {0, 0, 0};
Point(2) = {R, 0, 0};
Point(3) = {0, R, 0};
Point(4) = {-R, 0, 0};
Point(5) = {0, -R, 0};
Line(1) = {1, 2};
Line(2) = {1, 3};
Line(3) = {1, 4};
Line(4) = {1, 5};
Circle(5) = {2, 1, 3};
Circle(6) = {3, 1, 4};
Circle(7) = {4, 1, 5};
Circle(8) = {5, 1, 2};
Curve Loop(1) = {1, 5, -2};
Curve Loop(2) = {2, 6, -3};
Curve Loop(3) = {3, 7, -4};
Curve Loop(4) = {4, 8, -1};
For s In {1:4}
  Plane Surface(s) = {s};
EndFor
// Transfinite counts specify nodes, hence n + 1.
Transfinite Curve {1:8} = n + 1 Using Progression 1;
Transfinite Surface {1} = {1, 2, 3};
Transfinite Surface {2} = {1, 3, 4};
Transfinite Surface {3} = {1, 4, 5};
Transfinite Surface {4} = {1, 5, 2};
Mesh.ElementOrder = 1;
Mesh.MshFileVersion = 2.2;
Physical Curve("boundary") = {5:8};
Physical Surface("domain") = {1:4};
