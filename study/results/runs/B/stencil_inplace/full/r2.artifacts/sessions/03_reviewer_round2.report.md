## Review: stencil_inplace_adj — APPROVE

The adjoint is correct and follows all nine rules. It builds cleanly (including the n=1 case, which failed to compile last round), and every test passes at about 1e-14. The only finding is a small wording problem in the TBR comment line; it doesn't block approval.

**My analysis matches the writer's: yes.** Before opening the adjoint I worked out the structure on my own; it is sketched below, and the writer's matches it.
- **Copying the grid first:** `u` is updated in place, so its starting values are copied into `U[0][k]` first. Each sweep then writes a fresh layer `U[s+1][k]`: west and south neighbours come from `U[s+1]` or the boundary, east and north from `U[s]` or the boundary. `u[k]` is written once at the end, as `+U[K][k]`.
- **What must be kept:** the stencil is linear, so its partials are constants (0.25, and −0.25·h2 for `f`). No values have to be saved for the reverse sweep. The per-sweep layers are still needed so each value is assigned only once.
- **Branches:** the boundary checks depend only on the cell indices (r, c), never on values, so there are no kinks and no aliasing case is needed.
- **Math:** only `+`, `-` and `*`, all of which have rows in partials.md.
- **Argument classes:** all six arguments are private, which agrees with the ARGS line and the registry (`shared = []`).

The writer's only difference is extra storage for the neighbour values (`uw/ue/us/un[s][k]`), which mirror the forward's `const S uw…` locals. The boundary checks are recorded once per cell in `bw/be/bs/bn`; that is equivalent, since they don't change between sweeps.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok (conditions recorded once, from indices only) · R5 ok (fixed loops; storage per sweep; reverse loops run s, r, c and k backwards) · R6 ok (`u[k]` appears on a right-hand side only at the initial copy, lines 36/70, and is written once, lines 51/55) · R7 ok (`h2` is a plain `T`; the literal is `T(0.25)`) · R8 ok (every copy is `+x`; no bare `ad<T>` on any right-hand side) · R9 ok (no device primitives, no `aad::shared`, which is correct for an empty `shared` list).

The signature and argument order follow DESIGN.md §4. The body is exactly the TBR/ARGS lines, the forward-sweep marker and the reverse-sweep marker. The reverse sweep mirrors the forward in text, in reverse statement order, using the same recorded conditions.

**Tests (run by me after forcing a rebuild of this target):** the build passed with `-O3 -Wall -Wextra -Werror`, including the `<2,1>` (n=1) instantiation.
- **V1 (finite difference):** max relative error 1.21e-14 (K3 n3), 1.74e-14 (K2 n4), 7.67e-15 (K1 n2), 6.53e-15 (K2 n1); 11 points each.
- **V2 (dot product):** max absolute error ≤ 5.0e-16 in every case, condition factor 1.
- **V3 (contract):** ok in all four cases.
- 14432/14432 assertions passed; `primal_stencil_inplace` also passes.

The test includes `verify.hpp` and sets no tolerance of its own. The domain is fine because the function places no constraints on its inputs. I could not confirm that `verify.hpp` is byte-for-byte unmodified, because the repo has no git history and my attempt to look for a reference hash was denied.

**Findings:**
1. `src/adjoint/stencil_inplace_adj.hpp:13`, TBR format (non-blocking). The first item contains `(R4; index-only predicates, identical in every sweep)`. The `;` inside the parentheses splits it into a second, prose-only item. **Fix:** make the item `bw[k], be[k], bs[k], bn[k] recorded once per cell (R4)` and move the explanation into the file header comment (lines 1–6), which already says it.

Observation, not a finding: the `laplace` hand point in `tests/adjoint/test_stencil_inplace.cpp:87` has boundary values up to 1.6, outside the declared [-1, 1]. `verify.hpp` uses the domain only to draw random points and sizes the finite-difference step from max(|x|, D), and the function is linear, so this does no harm. The test comment only claims the `mixed` point is inside the domain, which is true.

**Summary for reviewer_notes:** R1–R9 are clean (in-out grid copied up front, one layer per sweep, index-only conditions recorded once) and V1/V2/V3 pass at ≤1.7e-14 for <3,3>, <2,4>, <1,2> and <2,1>, with n=1 now building under -Werror; one non-blocking format finding: a `;` inside the parenthetical on TBR line 13.

The main agent should now record `verified` in `adjoints.toml`. I haven't edited any file.