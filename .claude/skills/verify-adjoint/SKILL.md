---
name: verify-adjoint
description: Run and interpret the adjoint verification protocol (finite difference V1, dot-product V2, contract V3, device V4) for one function or the whole registry. Use when asked to verify, check, test, or validate an adjoint, after any change under include/aad/ or src/, before approving a review, and when check_stale.py reports stale entries. Invoked as /verify-adjoint [<name>|all].
---

# Verify adjoints

Target `$ARGUMENTS`: a function name, or `all` (default when empty).

## Run
- Build first: `cmake --build build -j`.
- One function: `ctest --test-dir build -R adjoint_<name> --output-on-failure`
- All: `ctest --test-dir build -R 'adjoint_' --output-on-failure`, then `python3 tools/check_stale.py`.
- Use `-V` instead of `--output-on-failure` to see the harness summary lines `V1 max rel err`,
  `V2 max abs err`, `V3 ok|fail` (hidden on pass otherwise); the writer quotes them in its report.
- Device (Session 3+): two build trees configured with `-DAAD_CUDA=ON`, one with
  `-DAAD_CUDA_FMAD=OFF` (bitwise check) and one with defaults (tolerance check);
  `ctest --test-dir <tree> -R 'cuda_'` in each.

## What each test means (tolerances are hard-coded in `tests/adjoint/verify.hpp`, DESIGN §9)
- V1: central FD on `f<long double>` (the reference; the adjoint is `double`), scale `max(1, |fd|, |f(x)|/D_i)`, bound `max(1e-6·scale, 10·r_i)` with r_i the tangent's same-path rounding, `h_i = ε^{1/3}·max(|x_i|, max(|lo_i|,|hi_i|))` (domain magnitude, not 1), `|fd − ad| ≤ 1e-6·max(1,|fd|)`; kink points ≥ 10h from the kink; a change of a loop's recorded count (R5) counts as a kink unless it moves the value below V1's resolution.
- V2: `⟨ȳ,ẏ⟩ = ⟨x̄,ẋ⟩` with `ẏ` from `f<dual>`, `≤ max(1e-12, 10·d)·scale`, `scale = max(1,|⟨ȳ,ẏ⟩|,|⟨x̄,ẋ⟩|)`, d = the
  tangent's own rounding, the linearity defect ⟨ȳ, ẏ(ẋ) − ẏ(u) − ẏ(ẋ−u)⟩/scale on the same execution path
  (condition-aware, like V4). The harness prints the condition factor per spec.
- V3: seed `y.a = ȳ`, call → `y.a == 0`, `y.v` matches `f<double>` to `1e-14·max(1,|y|)`, input
  values unchanged; **reseed**, call again → `x̄` doubled to `1e-14·max(1,|x̄|)`.
- V4 (not for host-only `profile = "host"` functions): V2+V3 in a kernel; private leaves bitwise (`--fmad=false`, arithmetic-only)
  / ≤ max(1e-14, 10·d_s) (functions calling §7 math; d_s the largest host V2 split defect over the test points); shared leaves
  ≤ 1e-12·scale·√(contributors) against the host serial run. With default FMA contraction every
  V4 bound × c = max(1, 10·d/1e-14), d = device-vs-host deviation of the `f<dual>` tangent.

## Interpret
| Symptom | Likely cause | Where to look |
|---|---|---|
| V1 fails, V2 passes | forward function differs from what the adjoint mirrors, or FD step hits a kink | forward source; move test points |
| V2 fails, V1 passes | wrong partial, TBR/aliasing error, `+=` vs `=` in a leaf, or an `ad<T>` object copy (R8) | reverse sweep statement order, R1/R2/R8 |
| V3 `y.a != 0` after call | reverse assignment bypassed (hand-written push instead of `adj(y) = …`) | R3 |
| V3 second call ≠ 2× | input adjoints overwritten instead of accumulated, or the test forgot to reseed `ȳ` | contract §4; test |
| V3 input `.v` changed | an input argument assigned in the forward sweep | R1 |
| V2 passes on host, V4 fails on private leaves | FMA contraction or `float` intrinsic; if error ≫ 1e-12, a `__host__`-only path was hit | build with `--fmad=false` first |
| V4 differs only on shared leaves, within tolerance | atomic accumulation order — expected | nothing |
| V4 differs on shared leaves beyond tolerance, or on a leaf not listed `shared` | a leaf several threads write without `aad::shared` | R9, registry `shared` list |
| ctest passes but `check_stale.py` reports stale | forward edited after derivation | run `/derive-adjoint` |

## Report
Return a table: function, V1, V2, V3, V4 (or n/a), max error observed, pass/fail. This skill
**reports only**; it never changes `status` in `adjoints.toml` — status moves only on the
reviewer's verdict (see `adjoint-registry`). Never call an adjoint verified on the strength of V1 alone.
