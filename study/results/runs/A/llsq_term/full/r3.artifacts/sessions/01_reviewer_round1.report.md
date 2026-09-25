## Review: llsq_term_adj — APPROVE

**Independent SSA/TBR agree:** yes. I wrote my own analysis before opening the adjoint:
- **Data values:** `t` is R7 data, so `b1`, `b2`, `s` and the powers `p[j]` are all plain `T`/`bool`.
- **Differentiated locals:** `ad<T> r[M+1]` starts from `s` (a constant), then `r[j+1] = r[j] - x[j]*p[j]`, and the output is `T(0.5)*r[M]*r[M]`.
- **Live values:** each `r[j]` is stored per iteration and `r[M]` is live for the output statement. Each `p[j]` is stored per iteration because it is the partial with respect to `x[j]`. `b1`, `b2` and `s` are used only in the forward sweep.
- **ARGS:** in the GradBench sum every point reads the same `x`, so it is uniform. The empty `shared` list in the registry fits that.
- **Math:** only `+ - *`, so partials.md adds no kinks or domain limits.

The writer's version matches all of this, including `// ARGS: x uniform`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok

- **Structure:** the body is exactly the TBR block, the forward-sweep marker and the reverse-sweep marker. Each has exactly one line; the TBR line names only locals and the ARGS line omits `out`.
- **Signature:** `const S (&x)[M]` becomes `ad<T> (&x)[M]`, `t` stays plain `T` in place, and `out` is the trailing `ad<T>&`. This follows DESIGN §4.
- **R1:** plain `T s` is assigned once on each branch path. Inputs are never assigned and `out` is assigned once (line 25).
- **R3:**
  - `adj(out)` (line 27) uses the same expression text as line 25.
  - The loop is reversed over `j = M-1 … 0` with the same body text (lines 22 and 29).
  - `adj(r[0]) = s;` (line 31) mirrors `r[0] = s;` (line 19).
  - The statements for `s` and `p[j+1]` are plain-`T` and correctly have no mirror; `adj()` of a plain `T` isn't possible, and they are forward-only just like recorded bools.
- **R4:** `b1` and `b2` are recorded once from `t`. The reverse sweep has no `ad` statements inside those branches, so it never needs the predicates.
- **R8:** the grep hits at lines 19 and 31 (`= s;`) are plain `T` on the right-hand side, not an `ad<T>` copy.
- **R7 / R9:** literals are written `T(0.5)`, `T(1)`, `T(-1)`, `T(0)`. There are no device primitives or `#if`, and nothing is wrapped in `aad::shared`, which fits `shared = []`.

**Tests:** I ran `adjoint_llsq_term` at M = 5 and M = 128, each at t ∈ {1, 0.5, 0, −0.5, −1}.
- **Test file:** it includes `verify.hpp` unchanged (the tolerances match DESIGN §9) and sets no tolerance of its own.
- **Coverage:** the t points cover all three branches, including t == 0 exactly. There is no kink in `x`, and no index parameters, so no aliasing case is needed.
- **V1:** passed; max relative error 5.2e-10 (M = 128, t = 1).
- **V2:** passed; max absolute error 8.9e-15.
- **V3:** ok for all 10 runs.
- **Totals:** 3/3 test cases and 18505/18505 assertions passed. `check_stale.py` reports "registry OK" and does not flag `llsq_term`.

**Findings:** none that block approval. One cosmetic note: `src/adjoint/llsq_term_adj.hpp:2-4` adds three `//` prose lines about R7 locals to the file header, which other adjoints don't have. They are outside the function body, so no rule is broken.

**Summary for reviewer_notes:** SSA/TBR independently agree (r[j] and p[j] stored per iteration, t R7 with plain-T b1/b2/s/p forward-only, x uniform); R1–R9 ok; V1 ≤5.2e-10, V2 ≤8.9e-15, V3 ok for M=5,128 and t∈{±1,±0.5,0}.