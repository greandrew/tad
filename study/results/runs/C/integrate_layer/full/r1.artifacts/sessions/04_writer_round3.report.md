## integrate_layer_adj
Files: none written or changed. I stopped before derive-adjoint step 4 because the fix the reviewer asked for can't be made within R3 or within this run's scope. `/tmp/aad-study/C-integrate_layer-full-r1/src/adjoint/integrate_layer_adj.hpp`, `/tmp/aad-study/C-integrate_layer-full-r1/tests/adjoint/test_integrate_layer.cpp` and `/tmp/aad-study/C-integrate_layer-full-r1/adjoints.toml` are exactly as the rejected run left them.
SSA: not re-derived. The reviewer's own SSA agreed with the file, and nothing in `integrate_layer` needs to change (see below).
TBR: unchanged (line 59 of the adjoint).
Args: m0: private, y0: private, h0: private, rho0: private, m_end: private, Mtot: private, out: private
Depends on: evolve_step, hydro_rhs, rkf45_step, rkf45_hnew, eos_density
Tests (current build, reproduced): V1 max rel err 5.26e-7 (all 6 V1 cases pass) | V2 max abs err ≤ 1.8e-12 on 7 cases, **NaN on all 8 points of "mantle in badfunc"** (`<xbar,xdot>=nan`) | V3 ok on 6 cases, **fail on "mantle in badfunc"** (xbar1 = xbar2 = NaN)
Status: failed (left unchanged; I did not set `review` because the test still fails)
Judgement calls: I stopped instead of improvising. Details below.

### Where the NaN comes from
- `integrate_layer_adj` is correct on the retry path (lines 707–731). The discarded `y1[i]`, `d1[i]` and `tn[i]` go to `evolve_step_adj` with zero adjoints. `gxI[i][0]` carries the live adjoint of the density guess, because the forward keeps `gx = evolve_step(...)` even when the step returns badfunc.
- `evolve_step_adj` (line 153) calls `rkf45_step_adj` for every attempt. It must: the forward calls `rkf45_step` before its finiteness guard, and the returned `g` is live on the badfunc exit.
- `rkf45_step_adj` calls `hydro_rhs_adj` on every stage (lines 124–151). It must: the forward `rkf45_step` calls `hydro_rhs` on every stage with no guard around the call. The only guards (`if finite(rho_k) g = rho_k`) are already recorded in b2..b7 and mirrored.
- So on the NaN stage, `hydro_rhs_adj` gets zero output seeds but NaN partials inside, and 0·NaN = NaN reaches `yt_k`, `h`, `t`, `Mtot` and `g_{k-1}`. From there it spreads to every input.

### Why the reviewer's fix can't be done here
1. **It breaks R3.** Skipping a stage's `hydro_rhs_adj` on a recorded bool adds a branch to the reverse sweep that the forward doesn't have. The forward runs `hydro_rhs` whatever the finiteness. The same applies to skipping `rkf45_step_adj` in `evolve_step_adj` when `fin[i]` is false. That would also drop the real dependence of the returned density guess on the inputs through the finite stages.
2. **It's outside this run.** `rkf45_step` and `evolve_step` are verified and their forwards haven't changed. Re-running derive-adjoint on either would give the same exact mirror, and hand-editing `src/adjoint/` outside that workflow isn't allowed.
3. **The evolve_step badfunc test can't pass under the current harness.** On the badfunc exit the forward sets `dydt_out[i] = d1[i]` before its guard, so that output's value is NaN. V3's value check (NaN != NaN) fails whatever the adjoint does, the same as `integrate_layer`'s failure exits.
4. **Changing the forward doesn't fix it either.** Even if `rkf45_step` stopped at the first non-finite stage (as GSL does), the stage that produces the NaN still gets its `hydro_rhs_adj` with zero seeds and NaN partials inside.

### What's needed (a decision for you or the library owner)
- **Option A, library + DESIGN §3 change (the one fix that covers every NaN path):** in `ref<T, rev>::operator=` (`include/aad/ad.hpp:67–71`), skip `e.propagate(bar)` when `bar == T(0)`. That makes 0·NaN = 0 for adjoints that are exactly zero, with `aad-semantics` updated in the same change. Finite results are unaffected except possibly the sign of a zero. This also covers `integrate_layer`'s own b1F / !fnF arms, which would hit the same 0·NaN. I couldn't test this, because the scratch copy outside the repo needed permission I don't have.
- **Option B, DESIGN change:** define a canonical form for a reverse-only "dead outputs" guard on a recorded finiteness bool. Then re-derive rkf45_step, then evolve_step, then integrate_layer, in that order.
- After either option: re-verify `rkf45_step`, `evolve_step` and `integrate_layer`, and run the badfunc test unchanged. The "mantle in badfunc" case stays as is.

### Reviewer item 2 (coverage, informational)
Not attempted. b1F and !fnF are badfunc arms inside the halving loop, so they would hit the same 0·NaN blocker even if a point reached them. rjF and the s → 1 clamp were found unreachable in 400 runs by the previous derivation (documented in the test header). Worth revisiting after option A or B.

### Registry check
`check_stale.py` reports `FAILED: integrate_layer` (unchanged) and `PENDING: shot_residual`. There are no STALE (transitive) entries.