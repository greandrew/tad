## Review: roe_flux_adj — APPROVE

**The adjoint of `roe_flux` passes review: no rule violations, and V1, V2 and V3 all pass when I ran them.**

**My SSA/TBR agrees with the adjoint:** yes. There is one difference, on my side. From the forward code alone I classified `qL` and `qR` as private. The registry lists them as `shared`, which makes sense because each cell state is read by the two interfaces on either side of it. I accept that, and the adjoint's ARGS line matches it: `qL shared-scattered; qR shared-scattered; F private`, in signature order, with no scalar return output. Everything else matches my step-1 conclusions:
- **SSA:** the same 36 statements.
- **Storage:** every local is SSA and stays live, so nothing needs storing or snapshotting.
- **Branches:** two recorded branch flags (`b1`, `b2`).
- **Outputs:** `F[0..2]` are pure outputs, each written once and never read.
- **Math:** only `sqrt` and `abs`, both in partials.md. `sqrt` never sees 0 because ρ > 0 and the Roe sound speed is positive. The `abs` kinks are covered by the test points below.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** I checked all 36 reverse statements. They are the forward statements in exact reverse order with identical expression text, and both branches mirror the same recorded flags.
- **R4:** `b1` and `b2` are computed once from `.v` and never re-evaluated.
- **R7:** the `constexpr double roe_gamma/roe_eps` locals are allowed. DESIGN §9 permits `constexpr` scalars, and `T(roe_gamma - 1.0)` reproduces the forward's `S(roe_gamma - 1.0)` exactly, including the 1-ulp rounding of 1.4 − 1.0.
- **R8:** the grep for bare copies found no code hits; value copies are written `+x`.
- **R9:** no forbidden tokens. `qL[i]` and `qR[i]` are wrapped in `aad::shared` at every use (lines 18–23 and 91–96), and `F` is not wrapped.
- **Signature:** `ad<T> (&qL)[3], ad<T> (&qR)[3], ad<T> (&F)[3]`, following DESIGN §4.
- **Body shape:** the TBR line, the ARGS line, the forward-sweep marker and the reverse-sweep marker, with nothing else. Both comment lines are single lines, and the TBR line names locals only.

**Tests (as run by me):**
- **V1:** max relative error 1.22e-10 over 23 points and 3 outputs.
- **V2:** max absolute error 1.33e-15.
- **V3:** ok. Doctest reports 1115 of 1115 assertions passed.
- **Registry:** `check_stale.py` reports roe_flux OK. V4 (device) was not run.

On the test itself:
- It includes `verify.hpp`, whose tolerances match DESIGN §9 (1e-6, 1e-12, 1e-14, 1e-14), and sets no tolerance of its own.
- The random domain keeps ρ and p positive, and keeps every branch threshold at least 0.27 away.
- It has hand-chosen points for:
  - both sides of the contact kink at ut = 0 (ut = ±0.0057);
  - both arms of each Harten switch at ut = ±0.8c̃ and ±1.2c̃;
  - supersonic cases with λ₁ > 0 and λ₃ < 0.
- I recomputed the switch thresholds myself (c̃ = 1.1991, switches at u = 0.9593 and 1.4389). The points sit about 0.02 from them, far more than 10h (about 6e-5).
- V2 and V3 add points exactly on the kinks.
- No aliasing case is needed because no indices are parameters.

**Findings:** none.

**Blocked action:** one read-only grep (combining DESIGN.md with other adjoints' headers) was denied because it needed approval. I read DESIGN.md §4–§5 with the Read tool instead; the part I skipped, comparing header comments with other adjoints, doesn't affect the verdict.

**Summary for reviewer_notes:** Independent SSA/TBR matches; R1–R9 satisfied (qL/qR wrapped in aad::shared in both sweeps, per registry); V1 1.2e-10, V2 1.3e-15, V3 ok, with test points covering the contact kink and both Harten arms on λ₁ and λ₃.