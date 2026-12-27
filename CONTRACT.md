# CONTRACT — sheaf-persistence

## Guarantees
- Exact rational arithmetic; overflow is `Error::Overflow`, never wrap.
- `verify_cochain_complex` checks δ²=0 exactly at the final stage.
- Betti numbers are exact ranks: b_k = dim ker δ_k − rank δ_{k−1}.
- Barcode interval multiplicities reproduce the Betti curve at every
  stage (tested invariant).
- Invalid sheaves (missing/duplicate restriction, face born after
  coface, shape mismatch) are rejected at construction.

## Non-guarantees
- No torsion (ℚ coefficients), no large-scale sparse performance.
- Barcode convention is stage intervals on the reversed module, as
  documented; not birth/death pairs in homology convention.

## Invariants
- Restriction rank Hᵏ(F_t)→Hᵏ(F_s) ≤ min(b_k(t), b_k(s)).
