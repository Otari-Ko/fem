// Quarter-cylinder mesh — abdominal-aorta-like vessel segment.
//
// Units: mm-MPa-tonne-s system.
//   length  [mm],   stress  [MPa = N/mm^2],   force [N],
//   density [tonne/mm^3 = 1e-12 * (kg/m^3)],   time [s].
//
//   inner radius a = 10 mm
//   outer radius b = 12 mm  (wall thickness 2 mm)
//   length      L  = 30 mm  (3 * a)
//   sector       0 <= theta <= pi/2 (one quarter; symmetry on the two cuts)
//
// Element layout: 4 through wall thickness (radial, 0.5 mm/elem),
//                30 along the axis (z, 1 mm/elem),
//                12 around the 90 deg arc (~7.5 deg per element,
//                                          ~1.4 mm at the mid-radius).
// Total Hex8: 4 * 30 * 12 = 1440.
//
// Physical groups (consumed by the FEM solver via the gmsh reader):
//
//   Volume "body"        — every Hex8 element
//   Surface "clamped"    — BOTH z=0 and z=L faces (rigid clamp on both
//                          ends: fix x, y, z)
//   Surface "symY0"      — theta=0 cut (symmetry: fix y)
//   Surface "symX0"      — theta=pi/2 cut (symmetry: fix x)
//   Surface "innerWall"  — r=a cylinder (internal pressure load)

a = 10.0;
b = 12.0;
L = 30.0;

Nr   = 4;
Nphi = 12;
Nz   = 30;

// ---------------------------------------------------------------------------
// 2D quarter-annulus on the z = 0 plane.
// ---------------------------------------------------------------------------
Point(99) = {0, 0, 0};      // arc center
Point(1)  = {a, 0, 0};
Point(2)  = {b, 0, 0};
Point(3)  = {0, b, 0};
Point(4)  = {0, a, 0};

Circle(1) = {1, 99, 4};      // inner arc, point 1 -> point 4 (CCW from +z)
Circle(2) = {2, 99, 3};      // outer arc, point 2 -> point 3 (CCW from +z)
Line(3)   = {1, 2};          // radial cut at y = 0 (theta = 0)
Line(4)   = {4, 3};          // radial cut at x = 0 (theta = pi/2)

// CCW from +z: line 3 (radial out) -> arc 2 (outer CCW) -> -line 4 (radial in)
// -> -arc 1 (inner CW). Surface normal points in +z.
Curve Loop(1) = {3, 2, -4, -1};
Plane Surface(1) = {1};

Transfinite Curve {1, 2} = Nphi + 1;
Transfinite Curve {3, 4} = Nr + 1;
Transfinite Surface {1};
Recombine Surface {1};

// ---------------------------------------------------------------------------
// Extrude in +z. The Extrude command returns:
//   out[0]   = top surface (z = L)
//   out[1]   = volume
//   out[2..] = lateral surfaces, one per curve of the bottom loop, in the
//              same order as Curve Loop above:
//   out[2]   = side from line 3   (y = 0 cut, theta = 0)
//   out[3]   = side from arc 2    (outer cylinder, r = b)
//   out[4]   = side from line -4  (x = 0 cut, theta = pi/2)
//   out[5]   = side from arc -1   (inner cylinder, r = a)
// ---------------------------------------------------------------------------
out[] = Extrude {0, 0, L} {
  Surface{1};
  Layers{Nz};
  Recombine;
};

Physical Volume("body")        = {out[1]};
Physical Surface("clamped")    = {1, out[0]};        // z=0 and z=L
Physical Surface("symY0")      = {out[2]};
Physical Surface("symX0")      = {out[4]};
Physical Surface("innerWall")  = {out[5]};

// Outer cylinder (out[3]) is free — no physical group.

Mesh.RecombineAll = 1;
Mesh.Algorithm    = 6;
Mesh.MshFileVersion = 4.1;
