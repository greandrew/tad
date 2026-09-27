## Review: eos_dP_adj — APPROVE

**Independent SSA/TBR agree:** yes. The SSA list, the recorded branches and the two debye3 call sites are the ones I wrote down before opening the adjoint. Two small differences, both fine:
- **SSA renaming:** the two in-place updates under `electronic` are renamed (`dPth_dx0` → `dPth_dx1`, and `result0` → `out`), with `+x` in the non-electronic arm. That is the same φ handling I expected.
- **Hoisted constants:** `c`, `a` and `Kinfp` are computed ahead of the branches instead of inside their arms. They are plain constants (R7), so this is allowed.

There are no loops or outside state at this level, so nothing needs storing or snapshotting. ARGS `rho private; Temp private` matches my classification, and the registry's `shared = []` agrees.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok

- **Body shape:** exactly the TBR/ARGS lines, `// ---- forward sweep ----` and `// ---- reverse sweep ----`.
- **R3:** I compared every reverse statement (lines 142–187) with its forward statement (75–137) and with the forward source (86–135). The expression text is identical apart from S→T and T→Temp, and the order is exactly reversed.
  - The nested `bw` / `b0`/`b1` / `b2` blocks are mirrored as blocks.
  - `debye3_adj(y0, D0)` and `debye3_adj(y, Dy)` come after every use of `D0` and `Dy` has been reversed, and before `adj(y0)` / `adj(y)`.
- **Declared-then-assigned locals:** `ad<T>` defaults to `a{}`, and `operator=(T)` / `operator=(expr)` only set `.v`. So these locals start with a zero adjoint.
- **R7:** the phase table is plain `double`/`int`/`bool`, and every switch arm, default included, assigns each entry exactly once.
- **R8/R9:** no bare `ad<T>` appears on a right-hand side, and there are no atomics, warp intrinsics, `#if` or `aad::shared`.
- **Signature:** `(ad& rho, ad& Temp, int phase, int wrt, ad& out)` follows DESIGN.md §4.
- **TBR/ARGS format:** two lines, one item per local. The return output is not listed and no inputs are on the TBR line.

**Tests:** I ran `ctest -R adjoint_eos_dP`, and `cmake --build --target adjoint_eos_dP` confirmed the binary was already up to date with the current sources.
- **V1:** passes on all 14 cases (7 phases × wrt 0/1). Max relative error is 8.5e-10 (PPv, ∂/∂ρ); the ∂/∂T cases are at or below 4.9e-12.
- **V2:** passes on all 14 cases, max absolute error 2.1e-14, condition factor 1.
- **V3:** passes on all 14 cases.
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. The domain keeps ρ at or above ρ₀ > 0 and T ≥ 300 K.
- **Branch coverage:** every wrt × eqn (BM3/Vinet/Keane) × electronic combination is exercised.
- **Kink points:** the V1 points sit on both sides of debye3's y=4 and y0=4 boundary. By my estimate the margin is about 0.5 g/cm³ in ρ, against 10h of about 1e-3. The other debye3 boundaries (y = 4.2e-8 and 35.35) can't be reached: y ≤ ~26 in this domain.
- **Aliasing:** no index parameters, so no aliasing case is needed.
- **Not tested:** the unknown-phase (NaN) path, which the test file says V3 cannot compare.

**Findings:** none.

**Blocked commands:** two commands were denied because nobody can approve them in this session. Neither affected the verdict.
1. A grep script to check the mirror mechanically. I did that check by reading instead.
2. Re-running `cmake` configure. The existing build tree was current, so I didn't need it.

I also didn't byte-compare `verify.hpp` against a reference copy. I only confirmed the test includes it and adds no tolerance.

**Summary for reviewer_notes:** Seven-phase analytic ∂P/∂ρ|_T and ∂P/∂T|_ρ adjoint is an exact mirror (phase table in single-assignment R7 form, wrt/eqn/electronic branches recorded in bw, b0–b2, electronic updates renamed to dPth_dx0→dPth_dx1 and result0→out, two debye3_adj calls at mirrored positions). V1/V2/V3 pass on all 14 cases (7 phases × wrt 0/1), with V1 points on both sides of debye3's y=4 and y0=4 boundary well beyond 10h. No format findings.