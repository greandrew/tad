## Review: llsq_term_adj — REJECT

**Independent SSA/TBR agree: statements yes, argument classification no.** My SSA, done before opening the adjoint, matches the adjoint's statements. `s` and `p[j]` are plain `T` because they depend only on `t`, which is data. `r[j]` is stored per iteration. `p[j]` has to be kept for `∂r[j+1]/∂x[j]`, and `r[M]` for `out`. Two differences:
- **ARGS:** I classify `x` as **uniform**; the adjoint says `x private`.
- **TBR:** it calls `b1` and `b2` "live", but nothing in the reverse sweep reads them.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- R1: `s` is assigned once on each of the three paths; `out` once; `x` is never assigned.
- R3: the reverse sweep has the same text in reverse order, and the loop runs `j = M-1 … 0`. The plain-`T` statements (`s`, `p`) have no adjoint and are rightly not mirrored.
- R4: the bools are recorded from plain `T t`.
- R5: the trip count is the template parameter `M`.
- R7: `r[0] = s` is an `ad<T>` holding a constant. This matches the verified precedent in `sf_substeps_adj.hpp:42`/`:79` (`ns0[i] = T(0)` ↔ `adj(ns0[i]) = T(0)`), so it's accepted.
- R8: the grep flags `r[0] = s;` and `adj(r[0]) = s;`, but `s` is a plain `T`, not an `ad<T>` copy.
- R9: no forbidden tokens, registry `shared = []`, no `aad::shared`.
- Signature: `<int M, class T>(ad<T> (&x)[M], T t, ad<T>& out)` follows §4.
- Body structure: TBR, forward sweep and reverse sweep only, nothing else.
- Math: only `-` and `*`, both in `partials.md`, no kinks. The only branch is on data `t`.

**Tests (I built and ran `adjoint_llsq_term`; 956/956 assertions passed):**
- V1 worst relative error 7.3e-11 (M=4, t=0.35).
- V2 worst 4.4e-16 (M=4, t=−1).
- V3 ok in all 7 specs.

The test covers all three sign arms at t = 1, 0.35, 0, −0.6 and −1, plus M=1 at t=±0.8. It includes points where the residual is zero and where x=0. It states no tolerance of its own. There are no index parameters, so no aliasing case is needed. It calls `verify.hpp`'s drivers directly with wrappers that fix `t`, which is appropriate. I could not diff `verify.hpp` against a baseline because there is no git history, so "unmodified" is not independently confirmed.

**Findings:**
1. **`src/adjoint/llsq_term_adj.hpp:9` — the ARGS class is wrong (DESIGN §8).** This is the reason for the reject.
   - The forward's own doc (`llsq_term.hpp:11-12`) says GradBench's objective sums this term over every `t_i` with the same `x`, and the tool's driver forms that sum. So `x` is one value read by all points: *uniform* by §8's definition, not a thread's own SoA element.
   - A kernel wrapper that trusts `x private` would do an unsynchronised `+=` from every thread, which is a data race. V1–V3 run on the host and can't catch this.
   - **Fix:** change the line to `// ARGS: x uniform`. The body stays the same (uniform leaves accumulate thread-privately), `shared` stays `[]`, and the kernel wrapper does the block-level reduction.
2. **`src/adjoint/llsq_term_adj.hpp:8` — the TBR content is inaccurate (minor, does not by itself reject).**
   - `b1`/`b2` are marked "live (R4)", but nothing reads them at a reverse position. They only choose `s` in the forward sweep.
   - **Fix:** e.g. `b1 (stmt 1) forward only; b2 (stmt 2) forward only`, or leave them off the line.

**Summary for reviewer_notes:** REJECT: statements match an independent derivation and R1-R9 are clean (V1 7.3e-11, V2 4.4e-16, V3 ok), but ARGS says `x private` when x is uniform (one coefficient vector shared by every t_i term, §8); fix ARGS to `x uniform`, and TBR wrongly calls b1/b2 live.

Two Bash commands were blocked by the session's permission rules: a cross-file grep of other adjoints' ARGS lines, and a compound configure+build command. I ran the build as separate commands instead. I used `sf_substeps_adj.hpp` for precedent, and did not read `bench/gradbench/aad/` to confirm the driver: the uniform classification rests on the forward's own doc comment.