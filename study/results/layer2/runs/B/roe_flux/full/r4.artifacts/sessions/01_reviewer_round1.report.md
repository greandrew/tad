## Review: roe_flux_adj — APPROVE

**Independent SSA/TBR agree:** yes. I wrote my own SSA list before opening the adjoint (value copies `+qL[i]`/`+qR[i]`, `l2 = +ut`, recorded `b1`/`b3` from `.v`, and `T(roe_gamma - 1.0)` kept rather than `T(0.4)`). It matches the adjoint's 35 statements in order and text. My liveness conclusion also matches: everything stays live through SSA, there's no external state, `F` is a pure output, and nothing needs storing or snapshotting. So does my argument classification: `qL`, `qR` and `F` are all private, and the registry `shared = []` agrees.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **Body shape:** the body is exactly the TBR/ARGS lines, then the forward-sweep marker, then the reverse-sweep marker. The `constexpr double roe_gamma/roe_eps` constants sit inside the forward sweep, which R7/§9 allows.
- **R1:** each local is assigned once. `s1` and `s3` are assigned once on each branch arm, and because `ad<T>` members are `{}`-initialised they start with `a = 0`. Inputs are never assigned; each `F[i]` is assigned once.
- **R3:** I compared lines 21–55 against lines 93–57 pair by pair. The expression text is identical, the order is exactly reversed, the branch arms are mirrored as blocks under the same `b1`/`b3`, and the input copies are mirrored as `adj(rL) = +qL[0]` and so on.
- **R4:** `b1 = (aad::abs(l1.v) >= delta.v)` and `b3` likewise are recorded once and never re-evaluated. `s2 = aad::abs(l2)` is a library select, so it correctly has no bool.
- **R8/R9:** there are no bare `ad<T>` values on any right-hand side (lines 41 and 45 are declarations), and no atomic, warp, `#if` or `shared` tokens.
- **Signature:** `ad<T> (&)[3]` for `qL`, `qR`, `F`, in forward order (§4).
- **TBR/ARGS format:** exactly two lines, the ARGS line in signature order, and no inputs named on the TBR line.
- **Math partials:** `sqrt` and `abs` both have rows in `partials.md`. The domain ρ, p > 0 keeps `sqrt` and c̃ away from 0. The `abs` kink at `ut = 0` has test points on both sides.

**Test:** includes `verify.hpp` and sets no tolerances of its own. The harness constants (1e-6, 1e-12, 1e-14, 1e-14, h = ε^{1/3}·max(…)) match §9.
- **Domain:** ρ, p ∈ [0.5, 2] and u ∈ [0.05, 0.3]. At every random point, `ut ≥ 0.05` and both acoustic waves are on the abs arm.
- **Hand-chosen V1 points:** `ut > 0` and `ut < 0` (about ±0.3). The entropy-fix arm on s1 and on s3 (margin about 0.21). The abs arm with `l1 > δ` and with `l3 < −δ`. Every point is at least 10h from its kink, with h ≲ 1.2e-5.
- **V2/V3 only:** additional points sit exactly on the kinks (`ut = 0`, `|l1| = δ`, `|l3| = δ`, `l1 = 0`).
- **Aliasing:** n/a, since there are no index parameters.

**Tests, as I ran them** (`ctest -R adjoint_roe_flux -V`):
- V1 max relative error 2.58e-10 (14 points, 3 outputs)
- V2 max absolute error 1.78e-15
- V3 ok
- 720/720 assertions passed
- V4 was not run: no CUDA tree was part of this review.

**Findings:** none. One cosmetic note, not a format finding: the TBR line also lists the `constexpr` constants and the `F[i]` output slots. These are locals or outputs, not inputs, so they're allowed, but they're unnecessary.

**Blocked:** two Bash calls were denied because this session can't approve commands:
1. A combined Python/grep check of the adjoint's text. I did the same comparison by reading the file instead.
2. `python3 tools/check_stale.py`. The registry hash check and any check that `verify.hpp` is byte-for-byte unmodified were therefore **not run**. The main agent should run it before setting `verified`.

**Summary for reviewer_notes:** Independent SSA/TBR agrees; R1–R9 clean (text-exact mirror, recorded b1/b3 from .v, +copies, T(roe_gamma-1.0)); V1 2.6e-10, V2 1.8e-15, V3 ok, with points on both sides of ut=0 and both Harten arms on s1/s3; check_stale.py not run in review session.