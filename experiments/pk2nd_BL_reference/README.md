# Pk2nd · B_L reference implementation (archived)

This directory holds the previous implementation of `Quad4` and `Hex8` that
assembled the internal force as

```
f_int = ∫ B_L^T · Pk2nd_voigt · det(J_e) · w · multiplier   (Wriggers 4.97)
```

with an explicit nonlinear strain-displacement matrix `B_L` (3×8 for Quad4
PlaneStrain/PlaneStress, 4×8 for Quad4 Axisymmetric, 6×24 for Hex8) and the
2nd Piola-Kirchhoff stress in Voigt form.

The active code (since 2026-04-29) uses the **first Piola-Kirchhoff
formulation** instead:

```
f^A_i = ∫ Pk1st_{iJ} · ∂N_A/∂X_J · det(J_e) · w · multiplier
Pk1st = F · Pk2nd                                           (Wriggers 3.83)
```

which collapses the assembly to a single matrix product `dNdX · Pk1st^T`
with no Voigt unpacking, no per-row B_L population, and a single code path
shared by PlaneStrain / PlaneStress / Axisymmetric / 3D (the axisymmetric
hoop term reduces to a one-line addition).

## Why archive this?

The Pk1st form is faster for explicit time integration (~30–50% fewer
operations on the per-Gauss-point stress postlude) and structurally
cleaner. Pk2nd · B_L, however, is *not* obsolete in general:

- **Implicit / Newton-Raphson tangent stiffness (Iter 5 and beyond).**
  K_mat = ∫ B_L^T · D · B_L dV₀ with D = ∂Pk2nd/∂E uses the symmetry
  of E and Pk2nd to halve the work versus the analogous Pk1st form.
  When Iter 5 lands, the B_L assembly will return — but only inside the
  K_T routines, in dedicated files, not in the explicit residual.
- **Analytic / pedagogical reference.** The Voigt-B_L form is the
  textbook presentation in Wriggers Ch. 4 and most FEM courses;
  keeping the implementation handy is useful for reviewers and for
  derivative re-derivations.
- **Verification.** If a future regression makes the Pk1st implementation
  diverge numerically from textbook results, this archive is the obvious
  cross-check oracle: run both, compare residuals to machine precision.

## Status

These files are **not built** (not listed in the root `CMakeLists.txt`
sources). They are a frozen snapshot of the implementation at commit
preceding the Pk1st refactor on 2026-04-29. They reflect the architecture
just before the switch:

- Templated `GaussPoint<NumNodes, Dim>` and `ElementBase<NumNodes, Dim>`
  inheritance — already in place.
- Reference cache (`dN/dX`, `det(J_e)`) on each Gauss point — already in
  place.
- `F = I + Grad u` formulation — already in place.

The only thing that changed in the live code after this snapshot is the
**stress-postlude** assembly: from `B_L^T · Pk2nd_voigt` to
`dNdX · Pk1st^T`.

## Related archive

- `experiments/spatial_reference/` — yet another alternative formulation
  (Kirchhoff τ + B_0 in the *current* configuration). That one was
  rejected for a different reason (push-forward of the constitutive
  tangent breaks the MCT material adapter). The Pk1st form lives in
  the reference configuration just like Pk2nd · B_L, so it preserves
  MCT compatibility while removing the B-matrix machinery.
