## evolve_step_adj
Files: written `/tmp/aad-study/C-evolve_step-full-r0/src/adjoint/evolve_step_adj.hpp` and `/tmp/aad-study/C-evolve_step-full-r0/tests/adjoint/test_evolve_step.cpp`; changed `/tmp/aad-study/C-evolve_step-full-r0/adjoints.toml` (evolve_step entry; hash recorded with `check_stale.py --update evolve_step`)
SSA:
1. `g0 = +rho_guess`
2. `dt = t1 - t0`
3. `b0 = (reuse == 0)`
4. `y0_v[j] = y0[j].v`; `if (b0) { r = hydro_rhs(t0.v, y0_v, Mtot.v, g0.v, dir, phase, kr_v); k1[j] = kr_v[j]; } else { k1[j] = +dydt_in[j]; }`
5. `f0 = b0 && finite(r.v)`
6. `if (f0) g1 = +r; else g1 = +g0`
7. `bad0 = b0 && !(f0 && finite(k1[0].v) && finite(k1[1].v) && (dir > 0 || finite(k1[2].v)))`
8. `k1_v[j] = k1[j].v`
9. `if (!bad0) { gl[0] = +g1; hs[0] = +h;` then a host-only loop, i = 0, 1, … (deque storage):
   - 10. `fs[i]` = the clip predicate, computed on `hs[i].v` and `dt.v`
   - 11. `if (fs[i]) hc[i] = +dt; else hc[i] = +hs[i]`
   - 12. `gl[i+1] = rkf45_step(t0.v, hc[i].v, y0_v, k1_v, Mtot.v, gl[i].v, dir, phase, y1_v, e[i], d1_v)`, then `y1[i][j] = y1_v[j]`, `d1[i][j] = d1_v[j]`
   - 13. `fin[i]` = the finiteness test
   - 14. `if (fin[i]) { if (fs[i]) tn[i] = +t1; else tn[i] = t0 + hc[i];` then `hn[i] = rkf45_hnew(...)`, `rej[i]` and `retry[i]`, all on values `}`
   - 15. `if (retry[i]) hs[i+1] = hn[i]` (the constant retried step)
   - 16. `if (!retry[i]) { n = i+1; break; } }`
17. Outputs, assigned once per exit path:
   - bad0: `y = +y0`, `dydt_out = +dydt_in`, `t = +t0`, `out = +g1`
   - otherwise: `dydt_out = +d1[n-1]`; if `fin[n-1]`, `y = +y1[n-1]` and `t = +tn[n-1]`, else `y = +y0` and `t = +t0`; then `out = +gl[n]`
   - `h_next` and `status` are set from `.v` on each path, with no reverse statement.

Reverse sweep: the same statements mirrored. Statement 12 becomes `rkf45_step_adj(t0, hc[i], y0, k1, Mtot, gl[i], dir, phase, y1[i], e[i], d1[i], gl[i+1])`, statement 4 becomes `hydro_rhs_adj(t0, y0, Mtot, g0, dir, phase, k1, r)`, and the loop runs n-1 … 0.

TBR: all locals are SSA and stay live. `gl, hs, hc, y1, d1, tn` are stored per iteration in `std::deque`; `e` and `hn` are plain-T values stored per iteration. The bools `b0, f0, bad0` are recorded once, and `fs, fin, rej, retry` once per iteration; `n` is recorded. No external state is written, so no snapshot is needed.
Args: t0: private, y0: private, h: private, t1: private, dydt_in: private, rho_guess: private, Mtot: private, y: private, dydt_out: private, t: private
Depends on: hydro_rhs, rkf45_step, rkf45_hnew
Tests: V1 max rel err 3.53e-10 (worst case; planet cases ≤ 2.7e-11) | V2 max abs err 3.78e+11 in the worst case ("5 Brg retry mixed all", condition factor 1.33), within its bound | V3 ok
- **V2:** the absolute errors look large only because the V2 bound is relative to the size of the dot product, which is huge in cgs units (derivatives up to ~1e24). Every V2 check passed. Accepted-path cases are ≤ 4.3e-4 absolute with condition factor 1.
- **Run:** ctest passed in 14.3 s: 4/4 test cases, 51903/51903 assertions.
- **Coverage:** the test covers five exits:
  - accepted at the first try, with and without the final-step clip
  - rejected and not retryable (status 1)
  - start derivative non-finite (status 2)
  - attempt non-finite (status 2)
  - rejected with 1 to about 7 constant-step retries, including a retry after a clipped final step
- **Registry:** `check_stale.py` reports "registry OK" and no STALE (transitive) dependents; integrate_layer and shot_residual are still PENDING.
Status: review
Judgement calls:
1. **One exit test per iteration.** The forward's three mid-loop exits became one exit test at the end of the loop body. The statements after the finiteness test sit under the recorded `fin[i]`. Outputs the forward writes several times (`y`, `dydt_out`, `t`, `h_next`, `status`) are assigned once, after the loop, on each exit path.
2. **Start-derivative tests moved out of the branch.** `f0` and `bad0` are computed after the reuse branch as `b0 && …` (the forward tests them inside it), and the `g1` merge gets a `+g0` arm.
3. **Deque of arrays.** Per-iteration arrays are stored as `std::deque<aad::ad<T>[3]>` and `std::deque<T[3]>`, because `rkf45_step_adj` takes `ad<T>(&)[3]`. The canonical form only shows `std::deque<ad<T>>`. The non-differentiated error estimate `e[i]` is passed in the same position in both sweeps; the reverse call rewrites the same values.
4. **Retried step as a constant.** A retried step is an `ad<T>` that holds a constant (`hs[i+1] = hn[i]`). Its mirror, `adj(hs[i+1]) = hn[i]`, only clears the adjoint and pushes nothing.
5. **`t` on the ARGS line.** `t` is a scalar output parameter, not the trailing return value, so I listed it as private, the same way array output slots are listed.
6. **`rkf45_hnew` in depends_on.** It is only called on values (no adjoint call), but the adjoint body calls it.
7. **Retry cases skip V1.** They run V2 and V3 only. The forward declares the retried step non-differentiated, but a central difference on `f<long double>` retries with a step that moves with h. So V1 would measure a different derivative by design.
8. **Extra test case.** The test has an extra "exit paths" case with no tolerance. It checks that every random point takes the exit its case is meant to cover.
9. **Possible forward mismatch (not acted on).**
   - The forward detects a rejection with `hn < hv`, which only works for h > 0.
   - Its "still moves t" check uses `tv` = the attempt's end time rather than t0. My recollection is that GSL's `evolve_apply` uses the control's DEC status and `t0 + h0 != t0`, but I have not checked that.
   - The two differ only at ulp scale or for h < 0; the adjoint mirrors the forward as written.