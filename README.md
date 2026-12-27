# sheaf-persistence

Persistent cohomology of a **cellular sheaf** over a filtration, over
exact rationals. Stalks on simplices, restriction maps on face relations;
cohomology detects global (in)consistency of local data, and the barcode
tracks which obstructions live at which filtration stages.

SCOUTING gap #14 (2026-12-27): sheaf/spectral beyond the fleet's own
float crates; `persistent-homology` was 75 downloads, `sheaf` a hierarchy
sketch. Exact persistent sheaf cohomology was the open cell. (Name note:
`persistent-sheaf` on crates.io is someone else's 0.1.0 — hence this name.)

## Conventions (no hidden choices)

Cohomology is contravariant: growing the complex gives restriction maps
Hᵏ(F_t) → Hᵏ(F_s). The barcode is computed on the reversed persistence
module via Möbius inversion of the restriction-rank invariant and reported
as inclusive stage intervals `[first_stage, last_stage]` with multiplicity.
Constant sheaf ⇒ ordinary persistent cohomology intervals. Arithmetic is
exact i128 rationals; overflow errors instead of approximating. δ² = 0 is
verified exactly (`verify_cochain_complex`) before Betti numbers are
believed — inconsistent restriction maps are caught, not averaged over.

## What's inside

- `Rational` exact arithmetic; RREF rank/kernel.
- `Sheaf::constant` builder; general `Sheaf` with stalk dims + rational
  restriction matrices, validated (faces, births, shapes, exactly one map
  per codim-1 relation).
- `coboundary`, `betti`, `betti_curve`, `restriction_rank`, `barcode`.

## Not this? Look next

- Point-cloud persistence at scale → ripser/Gudhi.
- Sheaf Laplacians / NN layers (float, spectral) → `sheaf-spectral`.
- ℤ-cohomology with torsion → not here (rationals kill torsion by
  design); `exact-int-linalg` SNF is the foundation for that sequel.

## Goes with

`sheaf-spectral`, `exact-int-linalg`, `certified-spectral-gap`,
`sensor-geometry` (local readings, global consistency).

## Limits (honest)

- Dense exact matrices: small complexes (reference implementation, not a
  ripser-scale engine). i128 overflow is an error, so huge restriction
  entries will refuse rather than lie.
- No torsion, no zigzag, no multiparameter persistence.

## Help improve

ℤ-coefficients via SNF (torsion barcodes); sparse exact reduction;
sheaf morphism induced maps. A fixture where float rank and exact rank
disagree is exactly the contribution wanted.

## Proving ground

`cargo run --release --example proving_ground` — square cycle → diagonal →
filled: Betti curves + barcodes, checksum for Thor/ProArt comparison.

MIT. Zero dependencies.
