## Review: lorenz_rk4_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived the same structure from the forward alone:
- **State per step:** `x/y/z[N+1]` with `x[0] = +x0` and the same for y and z.
- **Stage locals:** all 21 (k1x…k4z, x2…z4) stored per iteration as `[N]` arrays. Reverse partials such as `x2[n]*(rho - z2[n])` need that step's values.
- **Constants:** `h` is a plain `T`. There are no branches, no snapshots and no shared leaves.
- **Math functions:** none (only `+ - * /`), so partials.md needs no rows and there are no kink test points.
- **ARGS:** x0/y0/z0 private. I had sigma/rho/beta as either private or uniform; the writer chose uniform, which fits §8's "one value read by all threads". The registry `shared` list is `[]` and the body has no `aad::shared`, which agree.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** every array element is assigned once. Inputs are never assigned and `out` is assigned once (line 68).
- **R2:** each left-hand side is a distinct element, e.g. `x[n + 1]` computed from `x[n]`.
- **R3:** I compared all 24 loop statements (lines 43–66 against 72–95) plus `out` and x0/y0/z0 (lines 38–40, 68 against 70, 97–99). The text is identical, the order is exactly reversed, and the reverse loop runs `N-1 … 0`.
- **R5:** the trip count is the template parameter `N` and the loop index is an `int`.
- **R7:** literals are `T(0.5)`, `T(2)` and `T(6)`. `h` is `const T`, and `lorenz_dt` is a `constexpr` scalar, which §8 allows.
- **R8:** no bare `ad<T>` on any right-hand side; copies are written `+x0` and `+z[N]`.
- **R9:** none of `atomic`, `__shfl`, `__sync` or `#if` appear.
- **Initial adjoints:** default-constructed arrays start with `.a == 0`, because `T a{}` is set in `ad.hpp:25`.
- **Body shape:** the TBR block, then `// ---- forward sweep ----`, then `// ---- reverse sweep ----`, with nothing else.
- **Signature:** six `ad<T>&` inputs in forward order, then the trailing `ad<T>& out` (DESIGN.md §4).
- **TBR/ARGS format:** exactly two lines. TBR names only locals (`lorenz_dt`, `h`, the stored arrays) and no inputs. ARGS lists the six inputs in signature order and leaves out `out`.

**Tests (run by me, `ctest -R adjoint_lorenz_rk4 -V`, 440/440 assertions passed):**
- **V1:** max relative error 6.67e-7 for N=32 and 6.3e-11 for N=1, on 10 points each.
- **V2:** max absolute error 2.2e-15 for N=32 and 1.1e-16 for N=1.
- **V3:** ok for both N=32 and N=1.
- **Registry:** `check_stale.py` reports "registry OK" and lists lorenz_rk4 neither as stale nor as pending.
- **Test file:** it includes `verify.hpp` unmodified (last changed 2026-09-23, before this session) and states no tolerance of its own. Its domain is the chaotic regime, where RK4 with dt = 0.025 is stable. There are no kinks, and it needs no aliasing case because no argument is an index. It adds two hand-chosen points: the classical parameters from (1, 1, 1), and a point on the attractor.

**Findings:** none.

One non-blocking observation: V1 for N=32 passes at 6.67e-7 against a 1e-6 limit, only about a 1.5× margin. V2 agrees to 2e-15, so the gap is finite-difference truncation error along the chaotic trajectory, not an adjoint error. If the domain is widened or N is raised, this is the first check likely to fail.

**Access note:** two read-only commands were blocked by permissions: a DESIGN.md section extract and a `sha256sum` of `verify.hpp`. I read DESIGN.md with the Read tool instead, and used the file timestamp in place of the hash.

**Summary for reviewer_notes:** Independent SSA/TBR match; mirror verified line by line (per-iteration storage for x/y/z and all 21 RK4 stage locals, R7 h); R1–R9 clean; V1 6.7e-7 (N=32, FD-limited), V2 2.2e-15, V3 ok for N=32 and N=1.