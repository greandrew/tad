## Review: roe_flux_adj — APPROVE

I wrote my own SSA/TBR analysis from the forward alone, then checked the adjoint against it statement by statement. It passes V1–V3 and I found no rule violations. The device tests (V4) were not run: this session has no CUDA build tree.

**Independent SSA/TBR agree: yes.** The one difference is the argument classes. I had marked `qL` and `qR` private, but the registry lists them as `shared = ["qL","qR"]`. That is defensible: in a finite-volume kernel with one thread per interface, each cell state is read by two interfaces. The adjoint is consistent with the registry: every use of `qL`/`qR` in both sweeps is wrapped in `aad::shared(...)` (lines 17–22 and 90–95), `F` is never wrapped, and the ARGS line says `qL shared-scattered; qR shared-scattered; F private`.

My own conclusions were:
- **Locals:** all of them are single-assignment and still hold their values at the reverse position, so nothing needs extra storage.
- **Branches:** b1 and b3 are recorded once from `.v`.
- **External state:** there are no loops. `F` is a pure output that is never read, so no snapshot is needed.
- **Math functions:**
  - `sqrt` needs ρ > 0 and (γ−1)(H̃ − ũ²/2) > 0.
  - `abs` has a real kink at ũ = 0 through `s2 = |l2|`.
  - The kinks of `abs(l1)` and `abs(l3)` at 0 can't be reached, because those arms only run when |λ| ≥ δ > 0.
  - The Harten switch points are C¹, so each needs a test point on either side.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 ok (no snapshot needed) · R7 ok · R8 ok · R9 ok
- **Body shape:** the TBR and ARGS lines, then the forward-sweep marker, then the reverse-sweep marker. The `constexpr` declarations of `roe_gamma` and `roe_eps` are allowed R7 constants.
- **R3:** the reverse sweep has 37 statements, exactly the forward ones in reverse order with identical text. It reuses `b1`/`b3` and mirrors each branch as a block.
- **R7:** the constant is written `T(roe_gamma - 1.0)`, exactly as in the forward, so the values match bit for bit.
- **R8:** the only value copies are `+x` (`l2 = +ut` and the six unpacks); no `ad<T>` object is copied.
- **Signature:** `(ad<T>(&qL)[3], ad<T>(&qR)[3], ad<T>(&F)[3])`, inputs first and outputs last, with `F` as array output slots.

**Tests (run by me):** the build succeeded, and `ctest -R adjoint_roe_flux -V` passed all 3 test cases and 847 assertions. `tools/check_stale.py` reports "registry OK".

| Check | Result |
|---|---|
| V1 | max rel err 2.35e-10 over 18 points × 3 outputs |
| V2 | max abs err 4.4e-16 |
| V3 | ok |
| V4 | not run |

The test itself is sound:
- It includes `verify.hpp` and sets no tolerances of its own; the harness constants match DESIGN §9.
- The random domain keeps ρ, p > 0.
- The hand-picked V1 points are all well beyond 10h from ũ = 0 and cover ũ < 0, both supersonic directions, and the else arms of b1 and b3.
- Both arms of each Harten switch are tested 0.01 from the switch point (more than 1000h). I recomputed ct = 1.183427 and a b1 switch point at ũ = 0.946742; they match the test's comments.
- The points exactly at ũ = 0 appear only in V2/V3, which is allowed.
- There are no index parameters, so no aliasing case is needed.

I could not check with a hash that `verify.hpp` is unmodified; I only confirmed that its tolerance constants are the §9 values.

**Two tool calls were denied**, because this session cannot answer permission prompts:
- A grep sweep for R8/R9 tokens (it used `$(...)`). I did those checks by reading the whole 97-line adjoint instead.
- A combined build-and-test command (it used `&&`/`;`). I re-ran build and test as separate plain commands, and both succeeded.

**Findings:** none.

One note that does not affect the verdict: the TBR line lists `F[0..2]` as "pure output slot written once and never read, no snapshot". These are outputs written by the function rather than inputs, so I read them as a record of the R6 decision, which the format allows. Some items are a bit wordy (e.g. "recorded once from l1.v, delta.v, live (R4)"), but each is a single `;`-separated item on one line.

**Summary for reviewer_notes:** Independent SSA/TBR matches; exact 37-statement mirror with recorded Harten bools b1/b3; qL/qR shared at every use, matching the registry; test covers both arms of each switch 0.01 away, ũ<0 and supersonic in both directions, with ũ=0 only in V2/V3; V1 2.3e-10, V2 4.4e-16, V3 ok; V4 not run.