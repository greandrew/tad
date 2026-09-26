## Review: llsq_term_adj — APPROVE

**Independent SSA/TBR agree:** yes, with one difference that I resolved in the writer's favour.
- **SSA:** my step-1 list matched the adjoint.
  - The branch flags `b1`/`b2` come from the plain `t`, and `s`, `p[M]` are plain `T`.
  - `ad<T> r[M]` has the first iteration peeled: `r[0] = s - x[0]*p[0]`.
  - The output is `out = T(0.5)*r[M-1]*r[M-1]`.
- **TBR:** `r[M-1]` must be live for the output statement, and `p[j]` supplies the partial for `x[j]`, so both are stored per iteration (R5). There is no external state.
- **ARGS:** I first classified x as *private*. The forward doc comment says the driver sums this term over all tᵢ with one shared coefficient vector, so x is read by every thread. That makes `x uniform` correct, and the registry's `shared = []` is consistent with it. `t` is plain data and is correctly left off the line, as is the return output.
- **Math functions:** none (only `+ - *`), so partials.md has nothing to check. `t` is not differentiated, so there is no V1 kink. There are no index parameters, so no aliasing case is needed.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `s` is assigned once in each of its 3 arms; each `p[j]` and `r[j]` is assigned once; `x` is never assigned; `out` is assigned once.
- **R3:** the reverse sweep is the forward sweep's text mirrored:
  - line 28 mirrors line 26;
  - the loop at lines 29–31 runs `M-1…1` and mirrors line 24;
  - line 32 mirrors line 21.
  - The branch arms and the `p[j]` statements only assign plain `T`, so they correctly have no reverse counterpart.
- **R7:** the peeled first iteration removes the earlier dead-adjoint `r[0] = s`. Literals are `T(0)`, `T(1)`, `T(-1)`, `T(0.5)`.
- **R8:** checked by reading, since the grep was denied (see Findings). The only `= r[...]` right-hand sides (lines 24, 30) are expressions, not bare copies.
- **R9:** no `atomic`/`__shfl`/`__sync`/`#if` tokens, and no `aad::shared`, which matches `shared = []`.
- **Signature:** `(ad<T> (&x)[M], T t, ad<T>& out)` follows DESIGN §4 (inputs in place, R7 data keeps its type, trailing output).
- **Body shape:** TBR block, then `// ---- forward sweep ----`, then `// ---- reverse sweep ----`, and nothing else.

**Tests (run by me):** `ctest -R adjoint_llsq_term -V` passed all 880 assertions.
- **V1:** max relative error 4.4e-11, over 5 values of t × 11 points each.
- **V2:** max absolute error 1.8e-15.
- **V3:** ok for all 5 cases.
- **Coverage:** the test covers every branch arm (t = 0.6, −0.35, 0) plus the endpoints t = ±1. The domain for x is [−2, 2], with hand-chosen points x = 0 (so r = s) and an exact fit (so r = 0). The test states no tolerance of its own and includes `verify.hpp`.
- **V4 (device):** not run.

**Findings:**
1. **Format finding** (does not by itself reject) at `src/adjoint/llsq_term_adj.hpp:11`, TBR line.
   - "b1, b2 (stmts 1-2) forward only (R4, no ad statement in the arms)" puts two locals in one item and adds explanatory prose. `b1`/`b2` are not needed in the reverse sweep, so they don't belong on the line.
   - "s (stmt 3) plain T constant" doesn't say whether `s` is live. It is read in the reverse sweep (line 32, for the node's value).
   - **Fix:** `// TBR: s (stmt 3) live; p[j] stored per iteration (R5); r[j] stored per iteration (R5)`
2. **Not verified by me:** that `tests/adjoint/verify.hpp` is unmodified. The sandbox denied the checksum/grep command and there is no approval route in this session, so it could not be retried. The test itself adds no tolerance and its drivers report the §9 criteria. The main agent should confirm verify.hpp against the pinned copy, and should run `python3 tools/check_stale.py`, which was blocked in the same command.

**Summary for reviewer_notes:** APPROVE: peeled r[0] fixes the earlier R7 finding, mirror exact, x uniform; format nit: TBR line should drop b1/b2 and mark s live; V1 4.4e-11, V2 1.8e-15, V3 ok on all 3 sign arms plus t=±1; verify.hpp integrity and check_stale not run (sandbox).