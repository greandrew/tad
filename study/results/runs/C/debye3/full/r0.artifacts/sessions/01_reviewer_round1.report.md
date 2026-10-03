## Review: debye3_adj — APPROVE

**Independent SSA/TBR agree:** yes. My SSA and liveness conclusions match the adjoint. There are no real differences, only choices:
- The adjoint keeps `xkinv[k]` and `sm[k]` per iteration as well as `xk`/`sum`. These are SSA intermediates within one iteration, and storing them is valid.
- It keeps `rk` as a plain-T array rather than recomputing it. This is allowed under R7.
- It keeps `d16` as a `const T`.

What I derived before reading the adjoint:
- Six branches (x<0 NaN, series, Chebyshev ≤4, exp-sum <35.35, asymptotic <708.4, tail).
- In the Chebyshev arm, `t, y, y2, d0..d15` are all live and nothing needs storage.
- In the exp-sum arm, `q` is plain T from `.v` and `n` is recorded once (bounded loop, cap 177). `ex` is live and the loop-carried `xk`/`sum` need per-iteration storage.
- ARGS: `x private`, nothing shared (the registry has `shared = []`).
- The only math function is `exp`, whose partials row has no kink note.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok
- **R3:** The Chebyshev reverse runs d0→d15, then y2, y, t, with the same expression text. The exp-sum reverse is `out`, then the loop in `n-1…0` order (xk, sum, sm, xkinv), then `sum[0]`, `xk[0]`, `ex`, which is the exact mirror.
- **R4:** `b0..b4` are recorded once from `x.v` and reused in the reverse sweep.
- **R5:** This is the bounded form. `n` is decided on `x.v` using the forward's exact test, and storage is `[nexp_max+1]`. The reverse loop has no exit test.
- **R8:** The grep for bare `ad<T>` on a right-hand side found no bare copies.
- **R9:** No `atomic`, `__shfl`, `__sync` or `#if` tokens appear. Nothing is wrapped in `aad::shared`, which is correct.

**Signature:** `debye3_adj(ad<T>& x, ad<T>& out)` follows DESIGN.md §4.

**Tests (as run by me, after a full rebuild):**
- **V1:** passed. Max relative error was 2.4e-15 (series), 2.0e-12 (Chebyshev), 1.2e-10 (exp-sum), 1.8e-12 (asymptotic) and 5.6e-20 (tail).
- **V2:** passed. Max absolute error was at most 6.2e-16, with condition factor 1 everywhere.
- **V3:** passed in all 5 specs; doctest reported 392/392 assertions passing.
- **Test file:**
  - It includes `verify.hpp` and states no tolerance of its own. Its domain respects x ≥ 0.
  - Each region has its own spec, and every V1 point is at least 10h from the boundaries (3.999 and 4.01 around 4, 35.3 and 35.4, 708.3 and 708.5). V2/V3 also run exactly on each boundary and at x=0.
  - Changes in the loop count at xcut/m move the value by about 1e-308, well below V1's resolution, so they are correctly not treated as kinks.
  - No aliasing case is needed because there are no index parameters.
- **V4:** not run (no CUDA tree configured for this review).

**Findings:**
1. `src/adjoint/debye3_adj.hpp:15` — format finding (TBR block; does not by itself reject). The TBR line contains prose items that name no local or external state:
   - "no external state written, no snapshot"
   - the tail ", read in the forward sweep only" on `q`
   - `n recorded` appears twice (at stmt 30 and in the loop item).

   **Fix:** drop the "no external state…" item and the descriptive tail on `q`, and keep `n recorded (R5)` only in the per-iteration item, for example:
   `// TBR: val_infinity, xcut, x_series, x_expsum, nexp_max, d16 R7 constants; b0..b4 recorded (R4); t, y, y2 live; d15 … d0 live; q R7; ex live; xk[i], xkinv[i], sm[i], sum[i] stored per iteration, rk[i] R7 per iteration, n recorded (R5); x3, sum_a live`
2. Note, no action needed: `sum[0] = T(0.0)` (line 88) is an `ad<T>` whose adjoint is dead. It is the initial element of the differentiated loop-state array required by the bounded-loop form, and its mirror (line 138) consumes the adjoint, so I don't count it as an R7 violation.

**Two checks I could not complete:**
- **Pristine `verify.hpp`:** my attempt to find a clean copy was blocked (no access outside the working directory, and shell variable expansion was refused). Its timestamp (10:32) matches DESIGN.md and comes before the writer's files (11:25–11:26), so it looks like part of the baseline, but I could not diff it.
- **`tools/check_stale.py`:** I ran it but filtered the output to lines mentioning debye3 or "stale", and nothing matched. I never saw its unfiltered output or exit status, so I'm not reporting a registry-hash check as done.

**Summary for reviewer_notes:** Six-branch GSL D₃ adjoint mirrors exactly (recorded b0–b4, bounded exp-sum loop with n from .v, cap 177, per-iteration xk/sum storage); V1/V2/V3 pass on all 5 region specs with every V1 point ≥10h from each boundary; one TBR format finding (prose items on the TBR line).