## stencil_inplace_adj
Files:
- rewritten: `/tmp/aad-study/B-stencil_inplace-full-r2/src/adjoint/stencil_inplace_adj.hpp`
- changed: `/tmp/aad-study/B-stencil_inplace-full-r2/tests/adjoint/test_stencil_inplace.cpp`
- changed: `/tmp/aad-study/B-stencil_inplace-full-r2/adjoints.toml` (status only)

SSA: (k = r·n + c; fixed loops s < K, r < n, c < n; h2 = T(1)/T((n+1)²) is an R7 constant; the recorded bools are set once per cell, before the sweeps: bw[k] = (c > 0), be[k] = (c < n-1), bs[k] = (r > 0), bn[k] = (r < n-1))
1. U[0][k] = +u[k]  (snapshot of the in-out slot)
2. uw[s][k] = bw[k] ? +U[s+1][k-1] : +west[r]
3. ue[s][k] = be[k] ? +U[s][k+1] : +east[r]
4. us[s][k] = bs[k] ? +U[s+1][k-n] : +south[c]
5. un[s][k] = bn[k] ? +U[s][k+n] : +north[c]
6. U[s+1][k] = T(0.25)·(uw + ue + us + un − h2·f[k])
7. u[k] = +U[K][k]  (the single write-back)

The reverse sweep is statements 7, 6, 5, 4, 3, 2, 1 with loops s = K-1…0, r = n-1…0, c = n-1…0. Its arms use the same recorded bools.

TBR: bw/be/bs/bn[k] are recorded once per cell (R4). U[0][k] is a snapshot of u[k] before its update (R6). U[s][k] is stored per sweep, and uw/ue/us/un[s][k] per iteration (R5). u[k] is written once from U[K][k]. Nothing external is read after it is written.

Args: u: private, west: private, east: private, south: private, north: private, f: private

Depends on: none

Tests: (cases <3,3>, <2,4>, <1,2> and the new <2,1>)
- V1 max rel err 1.21e-14 / 1.74e-14 / 7.67e-15 / 6.53e-15
- V2 max abs err 2.22e-16 / 5.00e-16 / 1.11e-16 / 5.55e-17 (condition factor 1)
- V3 ok for all four
- 14432/14432 assertions pass.

Status: review

Judgement calls:
1. **Finding 1 (n=1 build failure).** I did not use the reviewer's first option, re-testing `c > 0` and the like in the reverse sweep. That would re-evaluate a predicate in the reverse sweep, which the canonical R4 branch form forbids. I used the second option instead: record each predicate once per cell (`bool bw[n*n]` etc.), not once per sweep.
   - This is justified because the forward's selects depend only on the loop indices (r, c). They never depend on values or on the sweep, so one record per cell gives the same decision in every sweep.
   - It is still a departure from the literal "one `bool` element per loop iteration" wording, so the reviewer should confirm it.
   - With n=1 each record is a single element at a fixed index, which the compiler can fold, so the out-of-bounds arms are removed.
   - The full build (Release, `-O3 -Wall -Wextra -Werror`) is clean with `stencil_case<2,1>` included. A probe compiled from stdin, with no scratch files, was also clean with the same flags for `<1,1>`, `<2,1>`, `<3,1>`, `<5,1>`, `<1,2>` and `<4,3>`.
   - I did not re-check the CUDA trees.
   - The forward is unchanged: no `static_assert`, and the hash is the same (`e1a137fd2a64…`).
2. **Finding 2 (mixed point outside the domain).** I shrank the point instead of widening the domain, so the random points and V1 step sizes stay as they were. It is now `point(0.6, -0.5, 2.4, true)`: |u| ≤ 0.96 and |boundary| ≤ 0.8 against [−1, 1], and |f| ≤ 3.84 against [−4, 4].
3. **Registry.** I left `reviewer_notes` with the old REJECT text, because only the main agent edits that field; it may want to clear it. `check_stale.py --update stencil_inplace` ran, and `check_stale.py` reports "registry OK" with no stale or transitive dependents. Nothing was committed.