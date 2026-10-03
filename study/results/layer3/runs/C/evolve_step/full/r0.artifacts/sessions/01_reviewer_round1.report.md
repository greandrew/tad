## Review: evolve_step_adj — APPROVE

**Independent SSA/TBR agree:** yes. The only difference is naming: I had one `hs[i]` per attempt, and the adjoint splits it into `hs[i]` (step before the clip) and `hc[i]` (step after the clip, recorded in `fs[i]`). The two are equivalent.
- **My signature:** `(t0, y0[3], h, t1, dydt_in[3], int reuse, rho_guess, Mtot, T eps_rel, int dir, int phase, y[3], dydt_out[3], t, T& h_next, int& status, out)`. It matches the adjoint exactly (DESIGN §4). `AAD_HOST` and `<deque>` are present.
- **My TBR:** `dt`, `k1`, `rho1` and `g0` are live. `hs`, `g`, `y1`, `d1`, `tn` and the per-attempt bools are stored per iteration in deques. `n` is recorded. Nothing needs a snapshot because y, dydt_out and t are pure outputs.
- **My ARGS:** t0, y0, h, t1, dydt_in, rho_guess, Mtot, y, dydt_out and t are all private. Nothing is shared, which matches the registry's `shared = []`.
- **Math:** only `+` and `−` are differentiated. `abs` is applied to plain `T` values in the step-size control, so it has no partial to check. The kinks come from the forward's own branches: the clip at `h = t1 − t0` on both signs of dt, the retry count `n`, the choice of `t` (t1 or t0+hs), and the accept/reject test.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** every output is written once on each of the four exit paths. `rho1` is written only when `reuse == 0`, and nothing reads it otherwise.
- **R3:** the reverse sweep is a line-by-line mirror of the forward sweep:
  - The start early-exit block, the loop-exit block and the per-attempt body `{hc; rkf45_step; [fin]{tn; [rt] hs[i+1]}}` are all reversed in order.
  - `rkf45_step_adj` and `hydro_rhs_adj` are called at the mirrored positions with the forward's argument order.
  - `rkf45_hnew` runs on values only, so it correctly has no mirror.
- **R4:** every predicate is recorded from `.v`: `rs`, `b1`, `sb`, and per attempt `fs[i]`, `fin[i]`, `rj[i]`, `rt[i]`. None is re-evaluated in the reverse sweep. The deques that are only appended when `fin[i]` is true still line up by index, because `fin` can only be false on the last attempt.
- **R5:** the retry loop uses the host-only form: `emplace_back()` before each assignment, `n` recorded, and the reverse loop runs `n-1 … 0` with no exit test.
- **R7:** `eps_rel` is `T`, and `h_next` and `status` are set from `.v` with no reverse statement. `hs[i+1] = T(hn[i])` stores a constant in an `ad<T>`. That can't be avoided, because `rkf45_step_adj` needs an `ad<T>&` step. It mirrors the forward's `S(hn)` and follows the approved `piecewise_mix` precedent for a constant arm.
- **R8:** all copies between `ad<T>` objects go through `+x`. The bare right-hand sides `k1h_v[j]`, `y1_v[j]` and `d1_v[j]` are plain-`T` value views, not `ad<T>` copies.
- **R9:** no atomics, warp intrinsics or `#if` inside the body.

**Tests (as I ran them):** `ctest -R adjoint_evolve_step` passed: 3/3 test cases, 15,732 assertions. There are 8 cases (dir ± × reset/reuse × phase 0 and 5).
- **V1:** maximum relative error between 4.97e-10 and 1.58e-9.
- **V2:** maximum absolute error between 6.7e-16 and 1.07e-14, condition factor 1.
- **V3:** ok on all 8 cases.

The test includes `verify.hpp` and declares no tolerance of its own. The harness constants match DESIGN §9, but I could not hash-check that `verify.hpp` is unmodified, because there is no git repo or manifest to compare against.

V1 has hand points on both sides of the clip in both signs of dt, each at least ~200h from the kink. It also has a point on the negative-step failure exit, whose differentiated outputs equal those of an acceptance, so it is not a kink. The domains are physical per phase, and no index argument is a parameter, so no aliasing case is needed.

**Findings:**
1. **Format finding, `src/adjoint/evolve_step_adj.hpp:33`:** the TBR line breaks the normative format in three ways (this does not by itself block approval):
   - It names output slots (`y[j], dydt_out[j], t`) and the non-differentiated outputs (`h_next, status`).
   - It carries prose items: "plain-T value views (R7), forward sweep only", "values recomputed identically by …", "no external state updated, no snapshot".
   - It groups several locals into one item (`fs[i], fin[i], rj[i], rt[i]`; `hs[i], hc[i], g[i], …`).

   **Fix:** list only locals, one per `;`-separated item, e.g. `// TBR: g0 (stmt 1) live; dt (stmt 2) live; k1[j] (stmt 4) live; rho1 (stmt 4) live; g[0] (stmt 6) live; hs[i] stored per iteration (R5); hc[i] stored per iteration (R5); …; n recorded (R5)`, and drop the output and prose items. The ARGS line (line 34) is correct.

**Not covered, but documented in the test and consistent with policy (not findings):**
- **The two bad-function (`GSL_EBADFUNC`) exits.** Their outputs are non-finite, or the reverse sweep sends zero seeds through infinite partials in `hydro_rhs_adj`. partials.md says to document this and not guard it.
- **Retries in V1.** By the forward's contract the retried step `S(hn)` carries no derivative, so a difference quotient would disagree. Retries are checked in V2 and V3 only.
- **Whether the V2/V3 points really retry.** The test comment says the `dt = 4h` and `dt = 0.75h` points run retries. I did not instrument this, because Bash was limited to building and running tests.

**Blocked:** my first two shell commands used compound operators or variable expansion, which were auto-denied here. One was a grep of callee signatures and registry entries; I read those files with Read instead. The other was a chained configure-and-build; I reran it as separate commands. Nothing was left unverified except the `verify.hpp` hash noted above.

**Summary for reviewer_notes:** Host-only RKF45 evolve adjoint matches independent SSA/TBR; exact mirror with deque per-attempt storage (hs/hc/g/y1/d1/tn, recorded fs/fin/rj/rt, n), `hydro_rhs_adj`/`rkf45_step_adj` at mirrored positions, control on values only; R1–R9 ok; V1 ≤1.6e-9, V2 ≤1.1e-14, V3 ok on 8 cases incl. both clip arms; one TBR format finding (outputs and prose on line 33).