## Review: stencil_inplace_adj — APPROVE

I approve this adjoint. All three tests pass with my own build, and I found no errors in the code, the signature, the TBR/ARGS block or the test.

**Independent SSA/TBR agree: yes**, with one difference that doesn't matter for correctness.

My own analysis, done from the forward function before I opened the adjoint:
- **Math functions:** only `+`, `-`, `*` and a constant division (`h2`, a plain `T`). There are no §7 math calls, so there are no partials.md rows or kinks to test.
- **Branches:** the four neighbour selects depend only on the loop indices `r` and `c`, which are fixed at compile time. Nothing depends on data, so nothing needs to be recorded.
- **Statement:** `u[k] = 0.25·(uw+ue+us+un − h2·f[k])` is linear, and `u[k]` itself is not on the right-hand side. The partials are the constants 0.25 and −0.25·h2.
- **Liveness:** no value is strictly needed in the reverse sweep. Overwriting `u[k]` in place would be safe, because the old value never feeds its own update.
- **Read order:** at cell (s,r,c), the west and south neighbours already hold sweep s+1 values and the east and north neighbours still hold sweep s values.
- **Arguments:** `u` is in-out; `west`, `east`, `south`, `north` and `f` are pure inputs. All are private: one call owns the whole grid, and the forward function writes it serially.

Where the writer differs: it stores everything in full SSA form (`U[K+1][n²]` and `uw/ue/us/un[K][n²]`) and snapshots `u` into `U[0]`, as §4 prescribes for in-out slots. That uses more storage than this linear function needs, but it is correct and follows the spec. The writer's read order matches mine: `U[s+1][k-1]`, `U[s][k+1]`, `U[s+1][k-n]`, `U[s][k+n]`.

Statement-by-statement check of the adjoint:
- **Body:** exactly the TBR and ARGS lines, `// ---- forward sweep ----`, then `// ---- reverse sweep ----`. The header comments above the function match existing adjoints such as `burgers_steps_adj.hpp`.
- **Reverse order:**
  - `adj(u[k]) = +U[K][k]` comes first. It consumes the post-state seed and leaves `u[k].a` at 0.
  - The (s,r,c) loops run fully reversed, and within each cell the statements run in the order U, un, us, ue, uw.
  - `adj(U[0][k]) = +u[k]` comes last. It writes the pre-state adjoint into the now-empty slot, so the slot is replaced rather than added to, as the in-out contract requires.
- **Signature:** template parameters `<int K, int n, class T>`; every array becomes `ad<T>(&)[N]` in its original position. Dropping `const` on the input arrays is required, because the adjoint accumulates into them.
- **TBR/ARGS format:** exactly two lines, `;`-separated items, no inputs named (`u[k]` appears as in-out external state, which §4 allows). ARGS lists all six arguments in signature order, all `private`, matching my classification; there is no scalar return output.

**Tests: all pass (run by me after a full rebuild; ctest `adjoint_stencil_inplace`, 13,324 assertions)**

| Case (K, n) | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| 3, 3 | 1.23e-14 | 2.2e-16 | ok |
| 2, 4 | 1.49e-14 | 5.0e-16 | ok |
| 5, 2 | 1.15e-14 | 2.5e-16 | ok |
| 1, 1 | 2.2e-15 | 5.6e-17 | ok |

All V2 condition factors are 1.

About the test file:
- It includes `verify.hpp`, which is dated Sep 27, before this task, so I take it as unmodified; it is not a git repo, so I couldn't diff it. The test sets no tolerance of its own.
- The domains are valid for every input, since the function is linear.
- The four (K, n) cases reach every neighbour select, both interior cells and each edge, plus the 1×1 grid where all four neighbours come from the boundary.
- An aliasing case isn't needed, because the indices are not parameters.

**Findings:** none.

Two optional points that are not findings:
1. `src/adjoint/stencil_inplace_adj.hpp:12`: the TBR item "h2 (stmt 1) plain constant, live" names a non-differentiated `T` constant. That is harmless and has precedent (`burgers_lambda` in `burgers_steps_adj`).
2. The full SSA storage puts about 6·K·n² `ad<T>` (16 bytes each) on the stack. That is fine at the tested sizes, but could press the device stack limit for large K·n². Because the function is linear, an in-place reverse sweep would be valid if that ever matters.

**Summary for reviewer_notes:** Linear GS stencil: SSA per sweep with in-out snapshot/replace contract is correct, all args private, TBR/ARGS well-formed; V1 ≤1.5e-14, V2 ≤5e-16, V3 ok on <3,3>,<2,4>,<5,2>,<1,1>.