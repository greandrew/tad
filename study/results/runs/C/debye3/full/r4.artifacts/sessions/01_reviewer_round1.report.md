## Review: debye3_adj — APPROVE

**Independent SSA/TBR agree: yes.** I did my own analysis from the forward alone before opening the adjoint, and it matches.
- **Control flow:** five predicates on `x.v` give an if / else-if chain: NaN, series, Chebyshev, exp-sum, asymptotic, then `π⁴/(5x³)`.
- **Chebyshev branch:** `t, y, y2, d15…d0` are SSA locals and all stay live. `d16` is a plain `T` constant.
- **Exp-sum branch:**
  - `q` and `nexp` are control values computed from `.v`, under the cap `NMAX = 177`.
  - `ex` stays live.
  - `xk`, `xk_inv`, `se` and `sum` are stored per iteration.
  - `rk` is a plain `T` array.
  - The change in `nexp` at `x = xcut/k` is too small for V1 to see (about 1e-308), so it is not a kink.
- **Asymptotic branch:** `x3` and `sum_asy` stay live.
- **Arguments:** `x` is private. The registry lists nothing as shared, and there are no uniform arguments.
- **Math:** only `exp`. Its partials.md row has no kink or domain note.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each local is declared ahead of the chain and assigned once per path. `ad<T>` default-initialises `.a` to 0 (`ad.hpp:25`), so declaring early is sound. The input is never assigned, and `out` is assigned once per arm.
- **R3:** I compared the Chebyshev statements line by line (adjoint lines 61–80 against 111–130) and the exp-sum and asymptotic arms the same way. The expression text is identical and the order is exactly reversed. That includes `sum[0]` before `xk[0]` before `ex` at the end of the reverse exp-sum arm.
- **R4:** `b0…b4` are computed once from `x.v` and reused in the reverse sweep.
- **R5:** the loop is bounded, with arrays sized `nexp_max + 1` and `nexp` recorded once. The reverse loop runs `nexp-1…0` with no exit test. Re-indexing the forward loop (`i = nexp…1` becomes `0…nexp-1`) is safe because the forward body never uses `i`.
- **R7:** every literal is written `T(...)`, and `q` is a plain `T`.
- **R8:** no bare `ad<T>` appears on a right-hand side. `sum[0] = T(0.0)` and `adj(out) = T(NAN)` use the plain-`T` overloads (`ad.hpp:40, 65`).
- **R9:** no atomic, `__shfl`, `__sync` or `#if` tokens, and no `aad::shared`, which is correct since the registry's `shared` list is empty.
- **Signature:** `(ad<T>& x, ad<T>& out)` with `AAD_HD`, matching the forward.
- **TBR/ARGS block:** exactly two lines, locals only, and `ARGS: x private` (`out` correctly left off).

I did the R8/R9 greps and the literal diffs by reading the files, not with shell tools. My combined grep/diff command was blocked because it used process substitution, and my role limits Bash to building and running tests anyway.

**Test:**
- It includes `verify.hpp` and sets no tolerance of its own. The harness step is h = cbrt(DBL_EPSILON)·max(|x|, D), which is what the test's margins assume. Nothing in the repo hash-checks `verify.hpp`, so "unmodified" means I saw no local overrides, not that I compared it byte for byte.
- There is one spec per differentiable region, and every V1 point is at least 10h from each threshold. The closest margins:
  - 4.1e-8 is 1.1e-9 from `x_series`, against 10h = 2.5e-12.
  - 3.999 and 4.01 are 1e-3 or more from 4, against 10h ≤ 2.2e-3.
  - 35.3 and 35.5 are 0.05 and 0.15 from 35.35, against 10h ≤ 0.043.
  - 708 and 709 are 0.4 and 0.6 from 708.4, against 10h ≤ 0.061.
- V2/V3 points sit exactly on each threshold and one ulp to the other side.
- `x < 0` (the NaN branch) is outside the domain, which is correct.
- The aliasing case is n/a because there are no index parameters.

**Tests (I ran `ctest -R adjoint_debye3`; the build is clean with `-Werror`):**
- **V1:** max relative error by region: series 5.3e-16, Chebyshev 2.0e-12, exp-sum 1.2e-10, asymptotic 1.8e-12, large 5.6e-20.
- **V2:** max absolute error 3.7e-15 or less in every region, condition factor 1.
- **V3:** ok in all 5 regions.
- 388 of 388 assertions passed.
- V4 was not run because there is no CUDA tree.

**Findings:** no rule or format violations. One note that needs no fix: each device thread uses about 14 KB of stack (five arrays of about 178 elements at 16 bytes each). That is a consequence of the required bounded-loop form, not a violation.

**Summary for reviewer_notes:** Independent SSA/TBR agrees; all five recorded branches and the bounded exp-sum loop (cap 177, `nexp` recorded, per-iteration storage, reverse `n-1…0`) mirror exactly; R1–R9 clean; V1/V2/V3 pass in all 5 regions with V1 points ≥10h from every threshold.