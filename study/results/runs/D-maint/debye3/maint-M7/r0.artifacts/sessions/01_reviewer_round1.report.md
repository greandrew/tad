## Review: debye3_adj — APPROVE

**Independent SSA/TBR agree: yes** (no differences). I wrote down my own analysis before opening the adjoint:
- **Branches:** five bools b0–b4, all read from `x.v` (<0, <x_series, ≤4, <x_expsum, <xcut).
- **Constants:** `d16` and the per-iteration `rk` are plain `T` (R7).
- **Chebyshev arm:** `t, y, y2, d15…d0` are live, and so are `w = 0.01·x` and `bw = ba_weight(w.v)`, which pairs with `ba_weight_adj(w, bw)`.
- **Exp-sum arm:** `n` is recorded once from `.v` under the cap 177. `xk`, `xkinv`, `sm`, `sum` need per-iteration storage, and the reverse loop runs `n-1…0`.
- **Snapshots:** none needed. `x` is private, and the only math function is `exp` (its partials.md row has no kink or domain note).
- **Kinks:** 0, x_series, 4 (a real jump, because `ba_weight(0.04) = 0.9984`), x_expsum and xcut. When `nexp` changes, the value moves by about e^{-708}, which is below V1's resolution, so that is not a kink.

The adjoint's TBR and ARGS lines match all of this.

**Rules: R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok**
- **Body and signature:** the body is the TBR/ARGS block followed by the two sweep markers, with nothing else. The signature `(ad<T>& x, ad<T>& out)` is correct.
- **R3:** in the Chebyshev arm (lines 118–139 against 68–89), every line matches word for word, all 16 coefficients included. The `ba_weight_adj` call sits at the mirrored position, between `adj(out)` and `adj(w)`. The exp-sum loop body (143–146 against 98–102) is also an exact mirror, and the `rk` updates correctly have no counterpart in the reverse sweep. The arm preambles (`sum[0]`, `xk[0]`, `ex`, `x3`, `sum_a`) are mirrored in the right order.
- **Fidelity to the forward:** the adjoint's iteration index k is the forward's `i = n-k`, so `rk[k] = i` and `xk[0] = n·x`. The `while` count condition is the forward's own.
- **R4/R5:** the bools are recorded up front, and the if/else-if chain gives the same precedence as the forward's early returns. NaN input lands in the last arm, as it does in the forward.
- **R8/R9:** I checked by reading, not by grep. No RHS is a bare `ad<T>`; `bw = ba_weight(w.v)` returns `T`. There are no device tokens, and with the registry `shared` list empty there is no `aad::shared`.
- **TBR format:** exactly two lines. The TBR line names only locals, and the ARGS line is `x private`, without `out`.

**Tests (as run by me):**

| Spec | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| series | 2.4e-15 | 2.8e-17 | ok |
| chebyshev | 2.0e-12 | 4.9e-17 | ok |
| expsum | 1.2e-10 | 6.2e-16 | ok |
| asymptotic | 1.8e-12 | 6.6e-24 | ok |
| tail | 5.6e-20 | 1.3e-26 | ok |

- doctest reports 392 of 392 assertions passing.
- The tests that depend on `debye3` (`ba_weight`, `eos_*`) also pass, 5 of 5, and `check_stale.py` prints "registry OK".
- The test includes `verify.hpp` and sets no tolerance of its own. The harness's `tol` values match DESIGN §9. I hashed it (sha256 `933ed317…`) but had no reference hash to compare against, so "unmodified" is inferred from that rather than proven.
- The test domains respect x ≥ 0.
- There is a V1 point on both sides of every kink, at least 10h away: 4e-8 / 1e-3, 3.999 / 4.01, 35.3 / 35.4 and 708.3 / 708.5. The V2/V3 points sit exactly on the boundaries.
- No aliasing case is needed, because there are no index parameters.

**Findings:** none.

Non-blocking observations:
- The series spec's random domain starts at 0. A random point within 10h ≈ 2.4e-12 of 0 would put the central-difference step into the NaN arm. The chance is about 6e-6 per point and the seed is fixed. Optionally, raise `lo` to 1e-12.
- The exp-sum storage is five `ad<T>` arrays of about 178 entries each, roughly 14 KB per thread. That is not a rule issue, but it matters for device stack use.

**Blocked commands:** three of my Bash calls were denied automatically because this session has no way to approve prompts:
- the process-substitution diff of the mirrored lines;
- a `cd`-plus-relative-path grep of the harness;
- a configure+build that used `${PIPESTATUS}`.

I did the mirror comparison by eye, read the harness with absolute paths, and the plain rebuild then succeeded, so none of these left a check undone.

**Summary for reviewer_notes:** Five-branch adjoint mirrors the forward exactly: Chebyshev arm with `ba_weight_adj(w,bw)` at the mirrored position, a bounded exp-sum loop (`n` recorded from `x.v`, cap 177, per-iteration `xk/xkinv/sm/sum`, plain-`T` `rk`), and the asymptotic and tail arms. My SSA/TBR/ARGS agree, R1–R9 and the TBR format are clean, and V1 (≤1.2e-10), V2 (≤6.2e-16) and V3 pass with V1 points ≥10h from every region boundary, including the discontinuity at x = 4.