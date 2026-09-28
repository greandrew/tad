## integrate_layer_adj

**Not ready for review: V1 fails on the core crossing where line 1 binds (`line1`), and I could not fix that from the test side.** Finding 2 (the TBR line) is done. Finding 1 is half done: the core crossing where line 2 binds (`!line1`) now has a test that passes, but the `line1` crossing fails V1 at every ode_tol I tried. I did not register `review`; the entry is still `failed` and I left the hash alone (the forward is unchanged).

Files:
- `/tmp/aad-study/C-integrate_layer-full-r2/src/adjoint/integrate_layer_adj.hpp`: TBR line only. I removed the two "values recomputed identically by …" clauses, the `out[k]` / `ctl[k]` items and "no external state updated, no snapshot". The body is unchanged: it was checked against R1–R9 last round, and I re-checked the layer-0 `line1` / CP / C0 selection against the forward.
- `/tmp/aad-study/C-integrate_layer-full-r2/tests/adjoint/test_integrate_layer.cpp`: two core crossing cases added (below). The exploration scratch files under `build/` are deleted.

SSA: unchanged from last round, numbered 1–71 in the adjoint's header. 1–13 set up the outer state. 14–16 are `evolve_step` and the `eo` branch. 17–20 set up the halving-loop state. 21–37 are the halving loop (fixed steps via `hydro_rhs` / `rkf45_step`, recorded branches `ha rs lo fr f1 f2 sk so nq`). 38–48 are the crossing set-up (`CP CT CTT C0`, `MB HC G0`, `hydro_rhs`, `rkf45_step`, `G1`, `br`). 49–57 are the chord and the bounded Newton loop (`KN`). 58–67 are the new state and grid point. 68–69 are the retry arm. 70–71 are the outputs.

TBR: outer, halving and Newton loop values are stored per iteration (R5 host-only `std::deque`, plus `nb_max` for Newton). Branches are recorded per iteration (R4) and counts `n`, `ND`, `HF`, `KN` are recorded (R5). Control and non-differentiated values are plain (R7). There is no external state and no snapshot.

Args: m0 private, y0 private, h0 private, rho0 private, m_end private, Mtot private, out private.

Depends on: evolve_step, hydro_rhs, rkf45_step, rkf45_hnew, eos_density.

New test cases:
- **core out melt (`!line1`)**: Earth core outside-in, started liquid 105–237 K above the melting line; it freezes at a grid-point P of 173–190 GPa. ode_tol 1e-10.
- **core out melt Mars (`line1`)**: Mars-like core outside-in from the core-mantle boundary at 13.3–13.8 GPa, started solid; it melts at a grid-point P of 15–20 GPa. ode_tol 5e-12.

At every domain corner of both cases the layer crosses once, the ends of the crossing step bracket the boundary, and nothing fails. Both grid-point pressures stay more than 70 GPa from the 106.7 GPa line switch, so there is one V1 hand point on each side of it.

Tests:

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| core out | 4.5e-9 | 2.6e-15 | ok |
| core in | 4.2e-9 | 1.7e-10 | ok |
| core out melt (`!line1`) | 9.6e-7 (passes, at 96% of the bound) | 6.2e-15 | ok |
| core out melt Mars (`line1`) | **2.6e-6, fail (13 of 432 checks)** | 2.8e-14 | ok |
| mantle out | 9.4e-7 | 1.4e-14 | ok |
| mantle in PPv | 8.2e-11 | 4.4e-16 | ok |
| mantle in PPv-Brg | 4.2e-8 | 1.1e-15 | ok |

All V2 condition factors are 1.

Status: failed (unchanged). `check_stale.py` reports only this FAILED entry and PENDING shot_residual; no transitive staleness.

Why V1 fails: two properties of the forward, not of the adjoint. V2 shows the adjoint equals f<dual>, and at the failing point both give 1.565213 to 12 digits.
- **Dense kinks from the step control.** Near the melting line the halving loop bisects towards the boundary on a grid anchored at the last regular grid point, which moves with every input. After the cut, the next step reuses the old phase's derivative. So the output jumps by about ode_tol × the jump in the right-hand side whenever the bisection outcome flips. Scanning h0 in steps of 1e-6 relative shows T_out flipping between two values (4.9e-12 relative at 1e-10, 2.6e-11 at 3e-10); the case with no crossing is flat. No point can sit 10h from these kinks, and they grow with ode_tol.
- **Cancellation in the boundary function.** g = cP·P + T + c0 cancels from terms around 3000 K down to about 1e-9 K, because the crossing step is at most M⊕·ode_tol. The chord fraction's tangent therefore carries rounding that grows as ode_tol shrinks. At 5e-12 the long-double FD converges smoothly to 1.565216 while the tangent is 1.565213; at 1e-10 they agree.

These two trade off. For `line1` I measured 1.7–4.3× the bound across ode_tol 1e-10 … 2e-12, in both directions (a Mars core inside-out from the centre and outside-in from the core-mantle boundary). Changing the case name reseeds the random points, and the result moved from one failing check to 13. The `!line1` pass at 96% of the bound comes from the same noise.

Decision for you: this needs your call or a separate change, not more test tuning. The options are:
- change the forward, for example build g1 − g0 from the step's state increment rather than two large cancelling values;
- add a DESIGN.md §9 / harness rule for V1 on paths with dense step-sequence kinks;
- accept `line1` covered by V2/V3 only. This goes against reviewer finding 1, so it needs the reviewer's agreement.

Judgement calls:
- The golden core layers are at 450–620 K, far below the melting line, so both crossing starts are synthetic hot states.
- The Mars case runs at ode_tol 5e-12, the best I measured, following the precedent of the mantle case at 1e-12.
- I did not act on reviewer note 3 (retry paths with a non-finite trial value); none of the new cases takes those paths.