## Review: llsq_term_adj — REJECT

The tests all pass, but I'm rejecting on one rule violation (R7). It doesn't change any result; the fix is a small restructure of the loop start.

**Independent SSA/TBR agree:** mostly (differences listed below).
- My own analysis before reading the adjoint:
  - `b1 = t > T(0)` and `b2 = t < T(0)` are plain bools, and the sign `s` is a plain `T`.
  - The powers `p[j+1] = p[j]*t` are plain `T`, stored per iteration.
  - The running residual `r[j+1] = r[j] - x[j]*p[j]` is `ad`, loop-carried and stored per iteration (R5).
  - The result is `y = T(0.5)*r[M]*r[M]`.
  - The reverse sweep needs `p[j]`, `r[M].v` and the `r[j]` chain; there's nothing external to snapshot.
  - Argument classes: `x` is uniform (every point reads it); `t` is data (R7) and receives nothing.
  - No math functions are used, so there are no rows to check in partials.md.
- **Difference 1:** I would never start the residual from an `ad<T>` holding a constant. The adjoint does (`r[0] = s`); see Finding 1.
- **Difference 2:** the TBR line calls `b1`/`b2` "live", but the reverse sweep never reads them.
- ARGS (`x uniform`) and the signature `(ad<T> (&x)[M], T t, ad<T>& out)` agree with mine.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · **R7 FAIL** · R8 ok · R9 ok (the registry's shared list is empty and nothing is wrapped).
- R3: plain-`T` statements (the `s` branch, the `p` updates) are correctly left out of the reverse sweep. Everything that is `ad` is mirrored exactly.
- R8: `r[0] = s;` has a plain `T` on the right, so it is not an object copy.

**Tests (as run by me):** `adjoint_llsq_term` passes, 880/880 assertions, on 5 values of t (0.6, −0.35, 0, ±1) with 11 V1 points each.
- V1: max relative error 4.4e-11.
- V2: max absolute error 1.8e-15.
- V3: ok in all 5 cases.
- The test includes `verify.hpp` and declares no tolerance of its own. I couldn't check that `verify.hpp` is unmodified: I have no pristine copy to compare against, and my checksum/diff command was denied.
- The domain is fine and every sign arm is covered. There is no derivative kink in `x`, and no index parameters, so no aliasing case is needed.

**Findings:**
1. **R7 violation**, `src/adjoint/llsq_term_adj.hpp:18` and `:30`. `r[0] = s;` creates an `ad<T>` holding the constant sign, so its adjoint is dead. `adj(r[0]) = s;` only consumes and throws that adjoint away. DESIGN §5 R7 says a non-differentiated quantity is "never an `ad<T>` with a dead adjoint", and no verified adjoint starts a loop from a constant `ad`.
   **Fix:** peel the first iteration so `s` appears only as a plain `T` constant inside an expression. Declare `ad<T> r[M]`, where `r[j]` is the residual after j+1 terms:
   - Forward sweep: `r[0] = s - x[0] * p[0];`, then `for (int j = 1; j < M; ++j) { r[j] = r[j - 1] - x[j] * p[j]; }`, then `out = T(0.5) * r[M - 1] * r[M - 1];`.
   - Reverse sweep: the exact mirror, with the loop running `j = M-1 … 1`, followed by `adj(r[0]) = s - x[0] * p[0];`.
   - Update the TBR line to match.
2. **TBR format/content finding**, `src/adjoint/llsq_term_adj.hpp:9` (does not by itself reject). The line says `b1`/`b2` are "live", but the reverse sweep never reads them. The `r` item also packs two claims into one comma-joined item.
   **Fix:** e.g. `// TBR: b1, b2 (stmts 1–2) forward only (R4, no ad statement in the arms); s (stmt 3) plain T constant; p[j] plain T stored per iteration (R5); r[j] stored per iteration (R5)`. The ARGS line (`x uniform`) is correct.

**Summary for reviewer_notes:** REJECT: R7, `r[0] = s` makes an ad<T> with a dead adjoint (llsq_term_adj.hpp:18,30); peel the first iteration (`r[0] = s - x[0]*p[0]`), fix the TBR wording that calls b1/b2 live. V1 4.4e-11, V2 1.8e-15 and V3 all pass.