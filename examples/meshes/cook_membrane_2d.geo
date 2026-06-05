lc = 2.0;

Point(1) = {0, 0, 0, lc};
Point(2) = {48, 44, 0, lc};
Point(3) = {48, 60, 0, lc};
Point(4) = {0, 44, 0, lc};

Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};

Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

Physical Curve("fixed", 10) = {4}; 
Physical Curve("loaded", 11) = {2};
Physical Surface("body", 100) = {1};

Mesh.Algorithm = 8; 
Mesh.RecombinationAlgorithm = 3;
Recombine Surface {1};