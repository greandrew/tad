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
- Device (only if `build/` was configured with `-DAAD_CUDA=ON`): `ctest --test-dir build -R 'cuda_'`.

## Interpret
| Symptom | Likely cause | Where to look |
|---|---|---|
| V1 fails, V2 passes | forward function differs from what the adjoint mirrors, or FD step hits a kink | forward source; move test points |
| V2 fails, V1 passes | wrong partial, TBR/aliasing error, `+=` vs `=` in a leaf | reverse sweep statement order, R1/R2 |
| V3 `y.a != 0` after call | reverse assignment bypassed (hand-written push instead of `adj(y) = …`) | R3 |
| V3 second call ≠ 2× | input adjoints being overwritten instead of accumulated | contract §4 |
| V2 passes on host, V4 fails | FMA contraction or `float` intrinsic; if error ≫ 1e-12, a `__host__`-only path was hit | build with `--fmad=false` first |
| ctest passes but `check_stale.py` reports stale | forward edited after verification | run `/derive-adjoint` |

## Report
Return a table: function, V1, V2, V3, V4 (or n/a), max error observed, status. Update
`status` in `adjoints.toml` to `verified` or `failed` accordingly. Never mark `verified`
on the strength of V1 alone.
