## Review: gmm_beta_adj — APPROVE

Independent SSA/TBR agree: **yes** (no differences). I wrote down my own SSA and TBR before opening the adjoint: `d[j]` stored per element; `z` (inner loop), `sq` and `sumq` (outer loop) stored per iteration because each carries a value from one iteration to the next (R5); no external state written, so no snapshots. For arguments, `alpha`/`mu`/`q`/`l` are uniform, `k`/`x` are R7, and the registry's `shared = []` matches. The only math function is `exp`; its row in partials.md has no kink or domain note, so no kink test points are needed.

Rules: R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok

- **Body shape:** the TBR and ARGS lines, then the forward sweep, then the reverse sweep, with nothing else inside the body. The `constexpr int L` and the array declarations come after the forward marker, which is correct.
- **R1/R2:** every SSA local is assigned exactly once, inputs are never assigned, `out` is assigned once, and no assignment's left-hand side appears on its right-hand side (`z[i][j+1]` depends on `z[i][j]`).
- **R3:** the reverse sweep mirrors the forward sweep exactly:
  - forward order is `d` loop, `sumq[0]`, `sq[0]`, outer loop {`z[i][0]`, inner loop, `sq`, `sumq`}, `out`;
  - reverse order is `out`, outer loop reversed {`sumq`, `sq`, inner loop reversed, `z[i][0]`}, `sq[0]`, `sumq[0]`, `d` loop reversed;
  - every expression's text is identical between the two sweeps (lines 21↔47, 26↔42, 28↔40, 30↔38, 31↔37, 33↔35).
- **R5:** trip counts come from template parameters; `z[D][D]` is big enough for the largest index `z[D-1][D-1]`.
- **R7:** the constant is written `T(0.5)`, and the zero initialisations are `T(0)`.
- **R8:** the grep hits at lines 21, 28, 30, 31, 33 and 35–47 are all binary expressions, not bare copies of an `ad<T>`.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens, and no `aad::shared` (registry `shared = []`).
- **Signature (DESIGN §4):** matches `<int D, int K, class T>(int k, ad<T>(&alpha)[K], ad<T>(&mu)[K*D], ad<T>(&q)[K*D], ad<T>(&l)[K*L], const T(&x)[D], ad<T>& out)`. `k` and `x` keep their forward types and positions; the output is last.
- **ARGS line:** `alpha uniform; mu uniform; q uniform; l uniform` is in signature order, leaves out the R7 arguments and the scalar output `out`, and agrees with my classification.

Tests (run by me with `ctest -R adjoint_gmm_beta -V`, all four cases):
- **V1** max rel err: 6.2e-11 (D2K1), 2.1e-10 (D3K2 k1), 6.1e-10 (D4K3 k0), 6.1e-10 (D4K3 k2). All pass.
- **V2** max abs err: 2.2e-16, 1.3e-15, 1.1e-14, 4.4e-16. All pass.
- **V3**: ok ×4.
- **V4**: n/a (no CUDA trees in this review).
- `check_stale.py` reports "registry OK"; the other gmm and bench entries are only pending.

The test includes `verify.hpp` and sets no tolerance of its own. The declared domains respect the function (`q` in [−0.5, 0.5], and every `x` lies inside the `mu` domain [−1.5, 1.5]). It has hand-chosen "centred" and "extreme" points, and it tests `k` = 0, 1 and K−1 (edge rows). `k` is the only index, so there is no pair of indices to alias.

**Not done:** I could not confirm that `verify.hpp` is unmodified. The directory is not a git repo, and my search for a reference copy was denied. The build and ctest commands ran.

Findings:
1. **Format finding (not a reason to reject):** `src/adjoint/gmm_beta_adj.hpp:12`, TBR line format. The last item, `no external state written, no snapshot`, names no local or external state; it is prose beyond the `;`-separated items. The qualifier `, one local per element` on the `d[j]` item is prose too. Fix: `// TBR: d[j] (stmt 1) live; sumq[i], sq[i] stored per iteration (R5); z[i][j] stored per iteration of both loops (R5)`.

Summary for reviewer_notes: `APPROVE: SSA/TBR match an independent derivation, R1–R9 clean, V1 ≤6.2e-10, V2 ≤1.1e-14, V3 ok (D2K1, D3K2 k1, D4K3 k0/k2); minor TBR-line format nit (extra prose item, line 12).`