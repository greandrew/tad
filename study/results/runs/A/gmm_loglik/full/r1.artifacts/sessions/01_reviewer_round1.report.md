## Review: gmm_loglik_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived the same SSA: `beta[K]` from the composite call, `bmax`/`amax[K]` for the running maxes, `bsum`/`asum[K+1]` for the running sums, and a single `out` statement. I also reached the same TBR and ARGS conclusions: nothing external is written, so there are no snapshots, and alpha, mu, q and l are all uniform (one parameter set read by every data-point thread). The adjoint has one thing I hadn't written out: plain-`T` copies `alpha_v`/`mu_v`/`q_v`/`l_v` (lines 18–21, 27–38). They extend the `g(a.v, …)` composite form to array arguments, since arrays have no `.v`. They are R7 locals that receive no adjoint, so they correctly have no mirror.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each array element is assigned once. `out` is assigned once. Inputs are never assigned.
- **R2:** no statement has its LHS on its own RHS.
- **R3:** the reverse sweep mirrors lines 39–54 exactly:
  - line 56 mirrors 54;
  - loop 57–60 is 50–53 reversed, with `asum` before `bsum`;
  - 61–62 mirror 48–49;
  - loop 63–66 is 44–47 reversed;
  - 67–68 mirror 42–43;
  - loop 69–71 calls `gmm_beta_adj` with the same argument order as `gmm_beta`.
- **R4 n/a:** there is no source-level `if`. `aad::max` does its select inside the node.
- **R5:** trip counts are template parameters, and every loop-carried value is stored per iteration.
- **R7:** the literals are `T(0)` and `T(0.5 * D * 1.8378770664093453)`, and `x` stays `const T (&)[D]`.
- **R8:** the grep hits are only `.v` reads and expression RHSs. The copies are `+beta[0]` and `+alpha[0]`.
- **R9:** no forbidden tokens. The registry `shared` list is `[]` and nothing is wrapped in `aad::shared`.
- **Signature (§4):** the adjoint keeps the forward parameter order, `x` keeps its forward type, and the scalar return becomes the trailing `ad<T>& out`.

**Math functions:** `gmm_beta` (registered, verified), `max` (a tie goes to the first argument), `exp` and `log`. `log` is safe because each sum is ≥ 1.

**Tests:** the test includes `verify.hpp` and sets no tolerance of its own. The domains are in line with the function (it has no constraints). The hand-chosen points cover the `max` ties:
- an exact bitwise tie of beta and alpha (V2/V3);
- `last`: the second arm of both maxes, 1e-3 from the tie, which is more than 10h ≈ 6e-5 to 9e-5 (V1);
- `split`: alpha's max at index 0 and beta's at index K−1 (V1).

It runs three sizes: D3 K2, D4 K3, and D2 K1, where the max loop is empty. No index is a parameter, so an aliasing case doesn't apply.

**Tests as run by me** (`cmake --build build -j`, then `ctest -R adjoint_gmm_loglik -V`): all 2404 assertions passed. `tools/check_stale.py` reports the registry OK and `gmm_loglik` not stale.

| Check | D3 K2 | D4 K3 | D2 K1 |
|---|---|---|---|
| V1 (max rel err) | 3.5e-10 | 1.9e-10 | 8.4e-11 |
| V2 (max abs err) | 8.9e-16 | 1.3e-15 | 5.3e-16 |
| V3 | ok | ok | ok |

**Blocked:** two commands were denied because they needed approval and nobody could grant it in this session:
- A checksum comparison of `tests/adjoint/verify.hpp` against the other study trees. I wanted it to prove the file is unmodified. Evidence I did have: its mtime is Sep 23, before this function was written, and the test includes it without changes.
- My first compound build-and-run command. I then ran the build and the test as separate simple commands, and both worked.

**Findings:**
1. `src/adjoint/gmm_loglik_adj.hpp:15`, TBR-line format finding (this does not cause rejection). The line should be only `;`-separated items naming locals and external state.
   - Its last item, "no external state written, no snapshot", is prose. With no external state, that item should simply be left out.
   - The first item has extra prose: "plain-T value copies for the composite call (R7), no adjoint".
   - Suggested fix: `// TBR: alpha_v[i], mu_v[i], q_v[i], l_v[i] plain-T value copies (R7); beta[k] (stmt 1) live; bmax[k], amax[k] stored per iteration (R5); bsum[k], asum[k] stored per iteration (R5)`.
   - Line 16, the ARGS line, is correct: it covers all four differentiated inputs in signature order and leaves out `x` (never accumulated) and `out`.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 ok (array composite via plain-T value copies, running max/sum stored per iteration, all four parameter arrays uniform); V1 ≤3.5e-10, V2 ≤1.3e-15, V3 ok on D3K2/D4K3/D2K1; one TBR-line format finding (trailing prose item at line 15).