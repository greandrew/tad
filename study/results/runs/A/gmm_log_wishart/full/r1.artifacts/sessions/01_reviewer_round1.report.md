## Review: gmm_log_wishart_adj — APPROVE

The adjoint of `gmm_log_wishart` passes review: my SSA/TBR analysis (done before opening the adjoint) matches the file, no rules are broken, and all six tests pass when I run them. One check was only partly done: I couldn't confirm `verify.hpp` is unmodified (details under Tests).

**Independent SSA/TBR agree:** yes. No differences. My analysis:
- **SSA:**
  - `e[j] = exp(q[kD+j])`, one per iteration.
  - The `frob` running sum is one array across both source loops: `fr[D+L+1]`.
  - The `sumq` running sum is `sq[D+1]`.
  - `n` is a plain `int`.
- **TBR:** `e[j]` must be stored per iteration because the partial of `e*e` reads e. `fr` and `sq` are stored per iteration (R5). Inputs stay live by R1, and nothing external is written, so nothing needs a snapshot.
- **Arguments:**
  - q and l are private, which matches `ARGS: q private; l private`.
  - k, gamma and m are R7 constants, kept as `int`/`T`/`int` in their original positions, as the forward documentation says.
  - `shared = []`, and nothing is wrapped in `aad::shared`.
- **Math functions:**
  - `exp` has no kink.
  - `log` is only called on the constant `gamma/sqrt(2)`, so the test only needs gamma > 0, and both test cases (1.3 and 0.7) satisfy that.
  - `sqrt` is only called on `T(2)`.

**Rules:** R1 ok, R2 ok, R3 ok, R4 n/a, R5 ok, R6 n/a, R7 ok, R8 ok, R9 ok.
- **R3 (mirror):**
  - The reverse sweep processes `out` first, then the `l` loop backwards, then the `q` loop backwards with its body in reverse order (sq, fr, e), then `sq[0]` and `fr[0]`.
  - Every expression's text is identical to the forward sweep.
- **R8 (no bare copies):** the grep found six matches. They are false positives: each one starts a larger expression (`fr[j] + …`, `sq[j] + …`, `fr[D + t] + …`) rather than copying an object.
- **R9:** none of the forbidden tokens (`atomic`, `__shfl`, `__sync`, `#if`) appear.
- **Signature:** matches DESIGN.md §4 (inputs in order, R7 parameters in place, one trailing `ad<T>& out`).
- **Format:** the TBR and ARGS lines are exactly two lines, list no inputs and no output, and are in signature order. Listing the R7 locals `L` and `n` on the TBR line is allowed, since they are locals. The comment lines at the top of the file follow the pattern already used in `ring_fractions_adj.hpp` and `sf_substeps_adj.hpp`.

**Tests** (`cmake --build build -j`, then `ctest -R adjoint_gmm_log_wishart -V`, all run by me):

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| k=1 (m=2, γ=1.3), 8 points | 2.01e-10 | 3.55e-15 | ok |
| k=0 (m=0, γ=0.7), 8 points | 1.09e-10 | 2.22e-16 | ok |

- All 6 test cases and all 640 assertions passed, and `check_stale.py` prints `registry OK`.
- The test includes `verify.hpp`, sets no tolerance of its own, and uses a valid input range (q in [-1.5, 1], l in [-2, 2]).
- Both values of k are covered, and V1 checks that entries outside row k get a zero adjoint.
- No kink points or aliasing case are needed: there are no kinks, and nothing is written through the index parameter.
- **Not checked:** the repo has no git history, so I couldn't confirm `verify.hpp` is byte-for-byte unmodified. It is included directly and its hard-coded tolerances are the ones being used.

**Findings:** none.

**Blocked commands (no approval available):** two commands were auto-denied; each was replaced with a simpler one, so nothing was left unchecked.
- A combined command to read the test and list the other adjoint file headers. I read the test with the Read tool and ran `head` separately.
- A configure step that redirected output to `/tmp/cfg.log`, outside the working directory. `build/` already existed, so I just ran the build and test commands.

**Summary for reviewer_notes:** SSA/TBR match independent derivation (e[j], fr[D+L+1], sq[D+1] per-iteration; q,l private; k,gamma,m R7); R1–R9 clean; V1 ≤2.0e-10, V2 ≤3.6e-15, V3 ok for k=0 (m=0) and k=1.