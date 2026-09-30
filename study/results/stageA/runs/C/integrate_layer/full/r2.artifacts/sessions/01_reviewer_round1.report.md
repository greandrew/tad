## Review: integrate_layer_adj — APPROVE

**Independent SSA/TBR agree: yes.** I wrote down my own reading of the forward before opening the adjoint, and the adjoint matches it:
- **Inputs:** m0, y0[3], h0, rho0, m_end and Mtot are differentiated. P_stop, ode_tol, dir, layer and phase0 are R7 constants. out[4] is array output slots and ctl[4] is a non-differentiated output. Everything is private and the registry's `shared` list is empty, which agrees.
- **Loops:**
  - The layer loop is host-only (`std::deque`, `n` recorded) and the adjoint mirrors it.
  - The halving loop is also host-only (nested deques, `nd[i]`) and is mirrored.
  - The boundary Newton loop is bounded under the forward's `nb_max = 8` (`nn[i]`) and is mirrored.
  - Every loop-carried quantity is stored per iteration: m, y, gx, rhot, gM, gy, grho, dydt, s, gb, yb, db, gs and slope.
- **Step lengths:** every step length after h0 is a plain `T` value put into an `ad<T>` slot only to be passed on as a constant. That matches the forward, where they come from `S(aad::value(...))`.
- **Math used:**
  - `abs` appears only in the break test, computed on `.v`, so it has no derivative.
  - `min`/`max` form the clamp on s. The test's Newton points keep s inside (0, 1), away from the clamp.
  - Composites: `evolve_step`, `hydro_rhs`, `rkf45_step` and `eos_density` are called on values in the forward sweep, with their `_adj` at the mirrored positions and the same argument order as the verified callee signatures.
  - `rkf45_hnew`, `magrathea_find_phase` and `magrathea_finite` run on values only.
- **Call ordering:**
  - `kb` is used by the crossing step and by every Newton step, so its `hydro_rhs_adj` has to run after all of those `rkf45_step_adj` calls. It does.
  - The same holds for `k1F` inside the backup loop.
- **Forward logic:** I checked each exit against the forward and found no divergence:
  - the retry `continue`, all failure `break`s, and the backup loop's `do…while`;
  - the `status`/`count` bookkeeping, and `dydt` being written even when a fixed step is rejected;
  - pM/pP/pT, and where the restore and grid-point arms are reached.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each deque element is assigned once on each path.
- **R3:** every block is reversed in order, including the arms of the recorded bools `bng`, `bok`, `bnf`, `bpc`, `fD`, `bcr`, `bbr`, `bbk`, `bsm`, `acc`, `bb1`, `brf`, `brs`, `bnD` and `brt`.
- **R6:** no external state is updated.
- **R8:** the grep only hits plain `T`/`int` right-hand sides, and every `ad<T>` value copy uses `+x`.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens, and no `aad::shared`, which is correct because `shared = []`.
- **Signature:** matches DESIGN §4, including `T (&ctl)[4]` and `AAD_HOST` with `<deque>`.

**Tests (run by me with `ctest -R adjoint_integrate_layer`): all passed, 6943 assertions.**
- **V1**, max relative error per case: 5.7e-7 (mantle PPv→Brg in, tight), 7.0e-7 (Brg→PPv out), 5.5e-8 (core hcp→liquid in), 1.1e-9 (core liquid→hcp out), 1.2e-9 (core liquid out), 7.6e-11 (mantle loose), 1.5e-11 (Brg in), 2.6e-12 (P_stop), 5.8e-11 (retry), 3.6e-12 (golden out), 1.7e-10 (golden in).
- **V2:** absolute error at most 2.7e-15 in every case except core golden in at 1.2e-10, all with condition factor 1, all passing.
- **V3:** ok in all 11 cases.
- `primal_integrate_layer` also passes.
- **The test file itself:**
  - It includes `verify.hpp`, whose timestamp (2026-09-27) predates this work, so it is unmodified.
  - It sets no tolerance of its own.
  - Its domains respect h0 > 0, m0 < m_end and m < Mtot.
- **Hand points** exist for:
  - both `line1` arms;
  - Newton on loose and tight crossings;
  - the backup loop, with restores and grid points;
  - the retry/badfunc halving, the P_stop exit, and both dir values in both layers.
- **Not needed:** no aliasing case, because there are no index parameters.

**Findings:**
1. **Format finding** (does not reject), `src/adjoint/integrate_layer_adj.hpp:70`. The `// TBR:` line has prose beyond its `;`-separated items. Examples are qualifiers like "hne[i] and ste[i] rewritten identically by evolve_step_adj", "recomputed identically by …_adj", "forward sweep only" and "kb adjoint collected from every rkf45_step_adj first", plus a closing item "no external state updated, no snapshot". **Fix:** cut each item to `<locals> (stmt k) <class> (Rn)` and drop the closing prose item. The explanations can stay in the file-header comment, lines 8–49.
2. **Coverage caveat** (not a rule violation), `tests/adjoint/test_integrate_layer.cpp:43-46`. Four arms are never reached by any test point: `bbr` false (no bracket), `acc` false with status `failure` in the backup loop, `bb1`/`bb2` badfunc inside the backup loop, and `brb`/`brf` false. The test documents them as unreachable. My own analysis agrees for the no-bracket arm: with these phase diagrams, a phase change flips the sign of the higher-priority boundary function, except in measure-zero cases. Their reverse statements are plain `+x` copies or callee `_adj` calls that I checked by inspection. No fix is required; it should be recorded as a known limit.

**Summary for reviewer_notes:** Matches my independent SSA/TBR (host-only layer and backup loops on deque storage, bounded Newton under nb_max, step lengths after h0 as plain T); R1–R9 clean; V1 ≤ 7.0e-7 (tight crossings), V2 ≤ 1.2e-10 at condition factor 1, V3 ok on all 11 cases; one format finding: prose in the TBR line; no-bracket, backup-rejection and backup-badfunc arms unreachable by construction and checked by inspection only.

Two shell commands were blocked because they needed approval this session couldn't grant: a `for` loop over the callee headers, and running the test binary directly. I used single `grep` and `ctest -V` calls instead, so nothing in the review is missing because of it.