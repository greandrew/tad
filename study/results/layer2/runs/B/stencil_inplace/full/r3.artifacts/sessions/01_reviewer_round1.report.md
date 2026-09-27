## Review: stencil_inplace_adj — APPROVE

**Independent SSA/TBR agree: yes.** Before reading the adjoint, I worked out the same structure it uses:
- `h2` is a plain `T` constant (R7).
- Each `u[k]` is snapshotted into `U[0][k]` (R6), and each sweep writes `U[s+1][k] = T(0.25)*(…)`.
  - The west and south neighbours read `U[s+1]` (already updated this sweep).
  - The east and north neighbours read `U[s]`.
  - Neighbours outside the grid read the boundary arrays.
- `u[k] = +U[K][k]` once at the end.
- The function uses no math-library calls (only `+ − *`), so there are no partials.md rows to check and no kinks.
- The conditions on `c`/`r` depend only on loop indices, never on values, so no bool needs to be recorded from `.v`.
- ARGS: every argument is private, which matches the registry's `shared = []`.

The adjoint also keeps value copies `uw/ue/us/un[s][k]` of the forward's `const S uw…` locals. That is redundant but faithful to the forward text. Every statement is linear, so no value is actually needed in the reverse sweep. The TBR line's "stored per iteration" items describe the SSA storage correctly.

**Rules:** R1 ok R2 ok R3 ok R4 n/a R5 ok R6 ok R7 ok R8 ok R9 ok
- **R1:** every `U`, `uw`, `ue`, `us`, `un` element is assigned once. Inputs are never assigned. The in-out `u[k]` is written once (line 38).
- **R2:** no statement has its left-hand side on its right-hand side (`uw[s][k]` reads `U[s+1][k-1]`, never `U[s+1][k]`).
- **R3:** the reverse is an exact mirror.
  - The per-cell order U, un, us, ue, uw reverses the forward order uw, ue, us, un, U, with identical expression text (lines 48–52 against 29–33).
  - All three loops run backwards.
  - The snapshot and the final write are mirrored at lines 42 and 57.
- **R4:** not applicable. The only conditions are the forward's `?:` on the loop indices `c`/`r`, repeated textually in the reverse. They can't be computed from `.v`, and like loop indices they are control integers.
- **R5:** fixed trip counts `K` and `n` (template parameters). Per-sweep storage is `U[K+1][n*n]`. Reverse loops run `K-1…0`, `n-1…0`.
- **R6:** `u[k]` appears on a right-hand side only in the snapshot (line 23) and its mirror (line 57).
- **R7:** `T(0.25)`, `T(1)` and `h2` are plain `T`.
- **R8:** the grep for `= [a-z_]*;` and `= [a-z_]*\[` finds nothing. The `?:` gives an `ad<T>&` lvalue that is always wrapped in `+( )`.
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `shared` tokens. `shared = []` and nothing is wrapped.

**Other structure checks:**
- **Signature** (DESIGN §4): parameters are `<int K, int n, class T>`, and each array keeps its position as `ad<T> (&)[…]`.
- **Body shape:** the body is exactly the TBR/ARGS lines, `// ---- forward sweep ----` and `// ---- reverse sweep ----`.
- **TBR/ARGS format:** exactly two lines. The TBR line names locals plus the snapshotted in-out state and no inputs. The ARGS line lists u, west, east, south, north, f in signature order, all private.

**Tests** (I ran `ctest -R adjoint_stencil_inplace -V`; `check_stale.py` reports "registry OK"):

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| K3 n4 | 2.74e-11 | 1.11e-16 | ok |
| K2 n3 | 3.28e-11 | 1.25e-16 | ok |
| K1 n1 | 6.87e-12 | 1.11e-16 | ok |

All 11106 doctest assertions pass. V4 was not run: I only have the host build.

On the test itself:
- It includes `verify.hpp` and states no tolerance of its own.
- It calls `v1_io`, `v2_io` and `v3_io` directly through packing lambdas, because the macro can't name the template function.
- The domain is [-1,1] for every argument, which is fine for a linear function.
- Hand-chosen points are the zero state and the harmonic fixed point. Since there are no kinks, none are required.
- n=4 and n=3 cover corner, edge and interior cells. n=1 covers the case where every neighbour is a boundary.
- No aliasing case is needed, because no index is a function parameter.

**Findings:** none that block approval.
1. I couldn't confirm that `tests/adjoint/verify.hpp` is unmodified. The permission layer blocked the `sha256sum`/`ls` I ran against sibling copies under `/tmp/aad-study/`, which is outside this session's allowed directory. Its header says the writer never edits it, and the test has no local tolerance override.
2. Also blocked: a grep combining DESIGN.md with R8/R9 tokens, denied because it contained a `$?` expansion. I re-ran both checks separately without it.

**Summary for reviewer_notes:** Independent SSA agrees: in-out u snapshotted, per-sweep U[K+1][n²] plus uw/ue/us/un copies, exact mirror, index-only conditions (R4 n/a), all args private; R1–R9 clean; V1 ≤3.3e-11, V2 ≤1.3e-16, V3 ok for K3n4/K2n3/K1n1.