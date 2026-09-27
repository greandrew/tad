## Review: rkf45_hnew_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived the same thing:
- **SSA:** `D0..D2`, `r0..r2`, `rmax`, recorded `b1`/`b2`, then one local `r` that each arm assigns at most once, and `out` assigned once per path.
- **TBR:** every local stays live because of SSA. There is no external state and no snapshot.
- **ARGS:** `h`, `y`, `err` are private. `eps_rel` is an R7 constant, so it gets no accumulation and isn't listed. The return output isn't listed.
- **Math functions:** `abs`, `max`, `min`, `pow(u,c)`, `/`. Each has a row in `partials.md`, and each kink appears as a test point (see below).

The only difference is harmless: the adjoint computes `b2` unconditionally, while the forward only evaluates it when `!b1`. It is a pure test on `.v` and is only read in the `else if` arm, so behaviour is the same.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok (`shared = []`, no wrappers)
- **R1:** `aad::ad<T> r;` is declared at function scope and each arm assigns it once. `ad.hpp:25` sets `a{}`, so `adj(r)` reads 0 on paths that never assign it. Inputs are never assigned.
- **R3:** each reverse statement has the same text as its forward one, in reverse order, with the `if (b1) … else if (b2) … else` chain mirrored as blocks. `out = +h` is mirrored as `adj(out) = +h`.
- **R4:** `b1` and `b2` are recorded once from `rmax.v`. The thresholds are never re-evaluated in the reverse sweep.
- **R7:** constants are wrapped as `T(...)`. `T(1.0 / ord)` and `T(1.0 / (ord + 1.0))` match the forward's `S(...)` exactly. The `constexpr` double/int locals are allowed under §9.
- **R8:** the grep for bare `ad<T>` on a right-hand side only matched `constexpr int ord = 5;`, which is not an `ad<T>`.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens.

**Signature:** `(ad& h, ad (&y)[3], ad (&err)[3], T eps_rel, ad& out)`. This matches DESIGN §4: inputs in order, the R7 parameter kept in place, and the return value as the trailing output.

**Body:** exactly the TBR/ARGS lines, `// ---- forward sweep ----` and `// ---- reverse sweep ----`. The file-level comments (lines 1–5) are outside the function.

**Tests:** I ran `ctest -R adjoint_rkf45_hnew -V`; all 1562 assertions pass.
- **Test file:** it includes `verify.hpp`, states no tolerance of its own, and `verify.hpp` contains nothing specific to this function. I could not diff it against a pristine copy because this directory isn't a git repo.
- **Domains:** h > 0 and eps_rel > 0 in every case.
- **Hand-picked points:** every point I listed is covered:
  - the 1.1 and 0.5 branch jumps (V1 points at rmax 1.2, 1.0, 0.6 and 0.45; V2/V3 points exactly at 0.5 and near 1.1);
  - the `max(r, 0.2)` kink at about 1845 (points at 1500 and 2500);
  - the `min(r, 5)` kink at about 3.4e-5 (points at 6e-5 and 1.5e-5);
  - the abs kinks at y = 0 and err = 0 (V2/V3 only);
  - ties between the ratios `r_i` (V2/V3 only);
  - rmax = DBL_MIN when all errors are zero.
- **Aliasing:** n/a, since no argument is an index.

| Test | Result per case |
|---|---|
| V1 max relative error | decrease 3.2e-11, decrease clipped 5.6e-16, hold 2.1e-11, increase 2.2e-10, increase clipped 2.7e-12, abs tol 1.4e-11 |
| V2 | passes on all 6 cases (the abs tol case has condition factor 92.8) |
| V3 | ok on all 6 cases |

**Findings:**
1. `src/adjoint/rkf45_hnew_adj.hpp:11` is a format finding, not a reason to reject. The TBR line contains two items that aren't locals or external state:
   - `eps_abs, safety, dbl_min, ord R7 constexpr constants` — these have no TBR status.
   - `no external state written, no snapshot` — this is prose.
   
   **Fix:** reduce the line to `// TBR: D0 (stmt 1) live; D1 (stmt 2) live; D2 (stmt 3) live; r0 (stmt 4) live; r1 (stmt 5) live; r2 (stmt 6) live; rmax (stmt 7) live; b1, b2 recorded once from rmax.v (R4); r (stmt 8) live`.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 ok (branch chain mirrored with b1/b2 recorded from rmax.v, shared r local starts with a=0); V1/V2/V3 pass across 6 cases covering both branch jumps, the 0.2 and 5 clamps, abs zeros, ties and DBL_MIN; one format finding: TBR line lists R7 constants and a prose item.