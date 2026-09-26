## Review: stencil_inplace_adj — APPROVE

I found no rule violations and all tests passed when I ran them. You can record this as `verified`.

**Independent SSA/TBR agree:** yes. One difference in approach:
- **My plan:** snapshot `u` into version 0, keep one stored version of the grid per sweep (`v[K+1][n][n]`), and write `u[k] = +v[K][r][c]` once at the end. The update is linear with constant partials (0.25 and −0.25·h2), so no values need storing. What does need per-iteration storage is the adjoint: each version is read by up to 4 later cells (W/S neighbours in the same sweep, E/N in the next), and its adjoint has to collect all of those.
- **The writer's version:** it also turns each neighbour choice into its own local (`uw/ue/us/un[s][r][c]`) and records the four index-only predicates in bool arrays (`bw/be/bs/bn`). That is valid SSA and uses the storage R5 asks for. It costs 4·K·n² extra `ad<T>`, but it is not a violation.
- **Everything else matches:** argument classes (all private, `shared = []`, which agrees with the registry) and math functions (none; only `+ - *`, so there are no kink or domain rows in partials.md and no kink test points are needed).

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **R1:** Each `v[s+1][r][c]`, neighbour local and bool is assigned once. `u[k]` is written once (adj:47), and no input is assigned.
- **R2:** No left-hand side appears on its own right-hand side.
- **R3:** The reverse sweep mirrors the forward exactly:
  - The three phases run in reverse order: write-back (adj:51–55), sweeps (56–66), snapshot (67–71).
  - Every loop runs backwards.
  - Within a cell, the order is reversed (the `v` update first, then `un, us, ue, uw`), with the same expression text and the arms mirrored as blocks.
  - Every value read by `v[s+1][r][c]` is read only later in the forward sweep, so its adjoint is complete when its mirrored statement runs.
- **R4:** The predicates depend only on loop indices. They are recorded once in bools and never re-evaluated.
- **R5:** `K` and `n` are template parameters, and loop-carried state has per-iteration storage.
- **R6:** `u[k]` appears on a right-hand side only in its snapshot (adj:27) and the mirror of that snapshot (adj:69).
- **R7:** `h2` is a plain `T`, and the literals are written `T(0.25)` and `T(1)`.
- **R8:** The two greps (`= [a-z_]*;` and `= [a-z_]*\[`) found no matches. All copies use `+x`, and the default `ad<T>` constructor sets `.a` to 0, so the default-constructed arrays start clean.
- **R9:** No `atomic`, `__shfl`, `__sync`, `#if` or `shared` tokens, which is correct since `shared` is empty.
- **Signature:** matches DESIGN.md §4. Template parameters and array arguments are in forward order, each as `ad<T> (&)[N]`, with `u` in-out.
- **TBR/ARGS block:** exactly two lines. The TBR line names only locals and external state, not inputs. The ARGS line lists `u` and the five inputs in signature order.

**Tests (as run by me):** I rebuilt the full tree and ran `ctest -R adjoint_stencil_inplace`: 6/6 test cases and 9568/9568 assertions passed.
| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| K=3, n=3 | 1.22e-11 | 4.4e-16 | ok |
| K=2, n=4 | 1.03e-11 | 4.4e-16 | ok |

- The test includes `verify.hpp` and sets no tolerance of its own.
- The domains are fine: `u` and the boundary values in [-1, 1], `f` in [-10, 10]; the function has no domain constraints.
- K=3, n=3 exercises every arm of every neighbour choice and keeps state across sweeps.
- No aliasing case is needed because the indices are not parameters.
- `python3 tools/check_stale.py` reports "registry OK" (the only other output is PENDING lines for five unrelated functions).

**Findings:** none that affect the verdict. Two notes:
1. **Unconfirmed check:** I could not prove `verify.hpp` is unmodified. My first check compared it against copies in the other study folders, and it was blocked because the command used shell variable expansion, which needed an approval nobody could give. The repo also pins no hash for it. Its current sha256 is `c47eefa0…96bc`; if you have a reference copy, compare against that.
2. **Optional test case:** you could add an n=1 case (every neighbour on the boundary). It isn't required, because n=3 already covers every arm.

**Summary for reviewer_notes:** Independent SSA/TBR agree (per-sweep state v[K+1][n][n], u snapshot/write-once, index-only selects recorded); R1–R9 clean; V1 ≤1.2e-11, V2 4.4e-16, V3 ok for K=3/n=3 and K=2/n=4.