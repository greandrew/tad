## Review: burgers_steps_adj — APPROVE

I recommend approving: the adjoint follows every rule and all tests pass. There are no findings, only two minor notes below.

**Independent SSA/TBR agree:** yes, with one difference. I expected the sum `J` to start from a stored zero (`js[0] = T(0)`). The adjoint instead starts it from the first term, `js[0] = u[N][0]*u[N][0]`. That gives the same value exactly (`0 + x² == x²`, and x² is never −0). It avoids storing a constant in an `ad<T>`, which fits R7, and the reverse sweep mirrors it exactly. Everything else matches what I wrote down before reading the adjoint:
- the state `u[N+1][M]` is stored per step;
- `F[N][M]` is stored per step;
- `b[N][M]` records each branch decision from `.v`, and the wave speed `a` is never an `ad<T>`;
- no external state is written, so no snapshots are needed;
- ARGS is `u0 private`, and the return output `J` is correctly left off;
- the only math is `+ - *`, so no partials.md rows or domain notes apply.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok (the registry lists no `shared` arguments and nothing is wrapped).
- **Body shape:** the body is exactly the TBR/ARGS lines followed by the forward and reverse sweep markers.
- **R3:** each reverse statement repeats its forward text exactly (lines 19↔40, 23↔37, 25↔35, 27↔33, 28↔32, 29↔31). Within each step, the update loop is undone before the flux loop, and all loops run backwards.
- **R4:** the reverse sweep uses the recorded `b[n][i]` and never re-evaluates the predicate.
- **R8:** the only value copies are `+u0[i]` and `+js[M-1]`; there are no bare `ad<T>` copies.
- **Signature:** `<int N, int M, class T>`, `ad<T> (&u0)[M]`, trailing `ad<T>& J`. This matches DESIGN.md §4.
- **Format:** exactly two lines, `// TBR:` and `// ARGS:`, both in the normative format.

**Test file:** it includes `verify.hpp` and sets no tolerance of its own. The random domains are [0.2, 0.9] and [−0.9, −0.2]. Within these the upwind scheme stays in range and |a| ≥ 0.2 at every step, which also respects the stability limit |u| ≤ 1.
- **V1 points in both branches:** a mixed-sign point and its mirror image, plus period-2 data that takes the `a ≥ 0` branch with a negative `u_i` and the `a < 0` branch with a positive `u_{i+1}`. I hand-checked step 0 and step 1 of the mixed-sign point; the smallest |a| is 0.1 and then 0.075, far above 10h ≈ 5.5e-5.
- **V2/V3 points on the kink:** points with `a == 0` exactly at every interface, one with it at a single interface, and all zeros.
- **Periodic index overlap:** M = 2 (neighbour indices `ip == im`) and M = 1 (`i == ip == im`). The indices are not parameters, so these cases cover it.

**Tests (as run by me, host build):**
| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| N=5 M=6 positive | 2.2e-10 | 4.4e-16 | ok |
| N=5 M=6 negative | 1.6e-10 | 1.4e-16 | ok |
| N=3 M=2 positive | 7.9e-11 | 2.8e-16 | ok |
| N=3 M=2 negative | 1.6e-11 | 2.2e-16 | ok |
| N=2 M=1 | 3.3e-12 | 2.8e-17 | ok |

All 729 assertions pass, and `check_stale.py` reports the registry OK with burgers_steps not stale. I did not run V4 (the device tests) because there is no CUDA tree.

**Could not check:** comparing `verify.hpp` against other study copies was blocked by the permission system, so I could not prove it is byte-for-byte unmodified. The tolerances in it match DESIGN.md §9 (1e-6, 1e-12, 1e-14, 1e-14), and the test uses them without overrides.

**Findings:** none. Two notes that don't block approval:
1. `src/adjoint/burgers_steps_adj.hpp:16`: `F[N][M]` is a zero-size array when N = 0, so the adjoint only compiles for N ≥ 1, while the forward function accepts N = 0. The header comment (line 5) documents this; no current use has N = 0.
2. `src/adjoint/burgers_steps_adj.hpp:11`: the TBR item "u[0][i] value copy of u0[i]" mentions the input `u0`, but only to say where the local came from. It does not list `u0` as a TBR item, so I don't count it as a format finding.

**Summary for reviewer_notes:** Independent SSA/TBR agree (u, F, b stored per step; J sum starts from the first term); R1–R9 and TBR/ARGS format ok; V1 ≤ 2.3e-10, V2 ≤ 4.5e-16, V3 ok across M=6/2/1 including a == 0 tie points; N ≥ 1 required (documented).