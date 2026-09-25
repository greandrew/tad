## Review: gmm_log_wishart_adj — APPROVE

The adjoint matches the canonical forms statement by statement, and V1, V2 and V3 all pass at every point I ran.

**Independent SSA/TBR agree:** yes. Before opening the adjoint, I worked out the following from the forward function alone:
- **SSA:** `e[j] = exp(q[kD+j])`. `frob` is carried through both loops. `sumq[j+1] = sumq[j] + q[kD+j]`. `n` is an int. The output is `T(nD)·log(γ/√2) − T(0.5)·γ·γ·frob + T(m)·sumq`.
- **TBR:** each `e[j]` is needed at the reverse position, because the `e*e` partial reads `e.v`. `frob` and `sumq` are loop-carried, so they are stored per iteration (R5). No external state is written, so nothing needs a snapshot.
- **ARGS:** `q` and `l` are private, since only row `k` is read. `k`, `gamma` and `m` are R7; the forward doc comment explicitly says gamma is not differentiated, so `S gamma` becomes `T gamma`.
- **Math functions:** `exp` has no kink or domain note. `log` and `sqrt` only act on plain-`T` constants (`gamma`, `2`), so they have no differentiated argument and need no test point.

The writer's version combines the two `frob` chains into one array, `frob[D+L+1]`. That is equivalent to what I had.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `q` and `l` are never assigned, `out` is assigned once, and every `frob`, `sumq` and `e` element is assigned once.
- **R3:** the output statement is mirrored first, then the `t` loop in reverse, then the `j` loop in reverse with its body in the order `sumq`, `frob`, `e`, then `sumq[0]` and `frob[0]`. The expression text is identical to the forward sweep.
- **R5:** both trip counts are template or `constexpr` values.
- **R7:** `T(0)`, `T(0.5)`, `T(m)` and `T(n * D)` are all plain constants.
- **R8:** the grep hits at lines 22, 23, 26, 33, 36 and 37 are false positives: each RHS is an expression, not a bare `ad<T>`.
- **R9:** none of the forbidden tokens appear. The registry `shared` list is `[]` and nothing is wrapped in `aad::shared`.
- **Body and signature:** the body has exactly the TBR/ARGS lines and the two sweep markers. The signature keeps `k`, `gamma` and `m` in their forward positions, with `out` trailing (DESIGN §4).
- **TBR/ARGS format:** exactly two lines. The TBR line lists only locals, and the ARGS line reads `q private; l private`, with no output and no R7 arguments.

**Tests (run by me):** `ctest -R adjoint_gmm_log_wishart` passed 4 cases with 2320/2320 assertions.

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| D=3, K=2, k=0 | 1.58e-10 | 1.8e-15 | ok |
| D=3, K=2, k=1 | 2.47e-10 | 4.4e-16 | ok |
| D=2, K=1, k=0 | 2.17e-10 | 8.9e-16 | ok |
| D=5, K=3, k=1 | 6.71e-10 | 7.1e-15 | ok |

- The test includes `verify.hpp`, whose tolerances match DESIGN §9, and declares no tolerance of its own. I checked the file by reading it, not against a reference hash; the command to look for one was not permitted.
- The domain is valid (`gamma > 0` in every case).
- Rows cover the first, a middle and the last `k`, so the tests also confirm that the rows not read get no adjoint.
- No kink points are needed. No aliasing case is needed either: `k` only indexes reads, and nothing external is written.
- `check_stale.py` reports "registry OK".
- My first combined build-and-test command was denied because it chained commands with shell operators. I re-ran the build and the test as separate plain commands, and the results above come from those runs.

**Findings:** none.
- Minor, not a rule violation: the TBR item `n (stmt 7) R7 int, not differentiated` names a plain-int local that has no TBR significance. It is allowed, but it could be left out.

**Summary for reviewer_notes:** Mirror, SSA, R5 per-iteration storage and R7 gamma/k/m handling all correct; TBR/ARGS agree with independent analysis; V1 ≤6.7e-10, V2 ≤7.1e-15, V3 ok on 4 (D,K,k) cases.