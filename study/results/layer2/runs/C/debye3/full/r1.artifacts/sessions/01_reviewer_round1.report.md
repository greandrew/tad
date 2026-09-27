## Review: debye3_adj — APPROVE

I found no rule violations and all tests pass, so the registry entry can move to `verified`.

**Independent SSA/TBR agree: yes.** I wrote down my own analysis before opening the adjoint, and it matches the writer's:
- **Branches:** five predicates are each recorded once from `x.v`: `x<0`, `x<x_series`, `x≤4`, `x<x_expsum`, `x<xcut`.
- **Chebyshev arm:**
  - `t`, `y`, `y2` and `d15…d0` are SSA locals and stay live.
  - `d16` is a plain `T` constant (R7).
- **Exp-sum arm:**
  - `q` and `n` are control values, computed from `.v`; `n` is between 20 and 177 in this arm.
  - `rk[i]` does not depend on `x`, so it is a plain `T` array.
  - `xk[i]`, `xki[i]`, `sm[i]` and `s[i]` are stored per iteration, and `ex` stays live.
- **Asymptotic arm:** `x3` and `sum` stay live.
- **Arguments and math:** `x` is private and `shared = []`. The only math function is `exp`, which has no kink note in `partials.md`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok (checked by reading the listing, since the grep was blocked)
- **Branch arms:** every arm mirrors the forward statement by statement with the same text, and all predicates are recorded bools.
- **Iteration 0 of the exp-sum loop is peeled out.** This is not one of the textual canonical forms, but it is forced by R7: the running sum starts at the constant 0, which may not live in an `ad<T>`.
  - The reverse runs `n-1 … 1` and then the peeled step, so the executed iterations run backwards as R5 requires.
  - The peeled reverse order `xk[1]`, `s[0]`, `sm[0]`, `xki[0]`, `xk[0]`, `ex` is correct.
  - The last `xk[n]` is written and never read, as in the forward, and its mirror is harmless.
  - Array bounds hold: `n` ≤ 177 < 178.
- **Signature:** `debye3_adj(ad<T>& x, ad<T>& out)`, which matches DESIGN §4.
- **TBR/ARGS block:** exactly two lines. The ARGS line reads `x private` and correctly leaves out `out`.

**Tests (run by me after `cmake --build build -j`, `ctest -R adjoint_debye3 -V`):** 456 of 456 assertions passed.

| Domain | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| small | 8.3e-8 | 5.6e-17 | ok |
| cheb | 5.8e-12 | 5.6e-17 | ok |
| expsum | 1.5e-10 | 6.1e-15 | ok |
| asym | 1.7e-12 | 1.7e-21 | ok |
| far | 5.6e-20 | 1.3e-26 | ok |

- **Harness:** the test includes `verify.hpp` and sets no tolerance of its own.
- **Kink distances:** each boundary has its own domain so the V1 step h is small enough. I recomputed the distances: 2.1e-8 from `x_series` against 10h = 1.5e-8; 4.0022 is 10.3h above 4; 35.0 and 35.3 are ≥ 10h below 35.35; 35.5 is 0.15 above it against 10h = 0.042; 708.5 is 17h above `xcut`.
- **V2/V3 points:** they sit exactly on every switch, on the `n` cap, and on changes of `n`.
- **Changes of `n`:** a change adds or drops a term of about 1e-308, so it is correctly not treated as a V1 kink.
- **Aliasing case:** n/a, since the function has no index parameters.

**Findings (none of them reject):**
1. `src/adjoint/debye3_adj.hpp:12` (TBR line, accuracy): the item "n … plain T (R5, R7)" is wrong. `n` is declared `int n` at line 45. Fix: change it to "n … plain int, recorded (R5)".
2. `tests/adjoint/test_debye3.cpp:11`: the `x < 0` → NaN arm has no test point. That is because V3 cannot compare NaN values. The arm's reverse is `adj(out) = T(NAN)`, which has no leaves and only consumes the seed, so I accept this. It is noted here for the record.
3. Process: I could not confirm that `verify.hpp` is unmodified. Git commands were denied in this session (this directory is not a git repository), and so was a grep that combined `cd` with a relative path. By reading, its tolerances and drivers match DESIGN §9.

**Summary for reviewer_notes:** Five-arm if/else-if mirrored exactly with recorded bools; exp-sum bounded loop (NMAX = 177, n recorded from plain q) with iteration 0 peeled so the zero start stays a plain `T` (R7); V1 ≤ 8.3e-8, V2 ≤ 6.1e-15, V3 ok on 5 per-region domains; minor TBR wording nit: n is `int`, not "plain T".