## Review: f_example_adj — APPROVE

**Step 1 (forward only, before reading the adjoint) — my own derivation**

SSA (canonical "straight line" form):
1. `ad<T> t = x1 * x2;`
2. `y = aad::sin(t) + x1;`

TBR liveness: reverse stmt 2 `adj(y) = aad::sin(t) + x1` needs `t.v` (partial `cos t`); `x1` enters with partial 1. Reverse stmt 1 `adj(t) = x1 * x2` needs `x1.v`, `x2.v` — inputs, never assigned, live by R1, so they must *not* appear on the TBR line. `t` is assigned once and never overwritten ⇒ live, **nothing stored or snapshotted** (no loop, no branch, no external state, no composite call). Expected: `// TBR: t (stmt 1) live`.

Argument classification: `x1`, `x2` scalar per-thread inputs ⇒ private; `y` the trailing output slot ⇒ private. No shared-scattered, no uniform ⇒ registry `shared = []`.

Math used: `aad::sin` (row present in `partials.md`: `cos u`, no kink/domain note), plus `*` and `+` (rows present, no notes). No kink, no domain constraint ⇒ no mandated kink test point, no index parameters ⇒ no aliasing case required.

**Independent SSA/TBR agree: yes** (statement text, TBR line, and ARGS classes match what I derived; the only difference is the ARGS finding below).

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 n/a

- Body is exactly TBR block + `// ---- forward sweep ----` + `// ---- reverse sweep ----`, nothing before/between/after (`f_example_adj.hpp:7-14`).
- R1: `t` and `y` assigned once, `x1`/`x2` never assigned. R2: no LHS on its own RHS. R3: reverse is stmt 2 then stmt 1, character-identical expression text with `adj()` on the LHS.
- R7: no constants in this body, no bare literals. R8: `grep -nE "= [a-z_]*;|= [a-z_]*\["` → no match. R9: `grep -nE "atomic|__shfl|__sync|#if"` → no match; registry `shared = []` and no argument is wrapped in `aad::shared`, which is correct.
- Signature `f_example_adj(aad::ad<T>& x1, aad::ad<T>& x2, aad::ad<T>& y)`: differentiated params in place, return value as one trailing `ad<T>&`, inputs first — DESIGN.md §4 exactly.
- TBR format: exactly two comment lines, no continuation, no prose, no input named. Clean.

**Tests:** `tests/adjoint/test_f_example.cpp` includes `verify.hpp` unmodified and declares no tolerance of its own (`grep` for `1e-`/`CHECK`/`Approx` → no match); domain ±2 is unconstrained, correct for `sin`/`*`. Results as run by me: **V1 8.64e-11** over 12 points (8 random + 4 hand-chosen) vs 1e-6 · **V2 5.55e-17** vs 1e-12 · **V3 ok** (zeroed `y.a`, value, inputs unchanged, doubling). 120/120 assertions, `adjoint_f_example` Passed. `python3 tools/check_stale.py` → `registry OK` (hash current).

**Findings:**
1. `src/adjoint/f_example_adj.hpp:8` — DESIGN §8 ("every adjoint argument is classified ... in the TBR block and the registry"): the ARGS line classifies `x1` and `x2` but omits the output slot `y`. Format finding only — non-blocking, and it does not affect any rule check or the device accumulation policy (`y` is a thread-private output). Fix: `// ARGS: x1 private; x2 private; y private`, matching `poly`, `chain`, `attenuate`, `clamp_pow`, `rational` and `ring_fractions`. Note the same omission exists in the already-verified `exponential_tail_adj.hpp:8`, so the convention is worth settling repo-wide rather than treated as a defect of this entry.

**Tooling note:** my first Bash call (a compound configure-and-build line) was auto-denied for lack of an approval surface; I re-ran the build as a single `cmake --build build -j --target adjoint_f_example`, which succeeded, so no verification step was skipped.

Summary for reviewer_notes: Matches an independent derivation exactly (t live, nothing stored, x1/x2 private, shared=[]); R1-R9 clean, exact two-statement mirror; V1 8.6e-11, V2 5.6e-17, V3 ok; minor non-blocking ARGS finding — output slot y not classified (same as exponential_tail).