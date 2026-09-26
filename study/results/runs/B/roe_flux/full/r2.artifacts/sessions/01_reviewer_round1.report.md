## Review: roe_flux_adj — APPROVE

Two of my Bash commands were blocked by the permission system: a Python script to compare the two sweeps line by line, and a single chained build/test/stale-check command. I did the sweep comparison by reading the file, and ran the build, test and stale check as separate commands, which all went through.

Independent SSA/TBR agree: yes. I found the same 32 SSA locals plus 3 output slots and the same two recorded bools; the adjoint calls the λ₃ bool `b2` where I had `b3`, which doesn't matter. Nothing needs storing or snapshotting, and every local stays live. ARGS matches mine: `qL`, `qR` and `F` are all private, and nothing is shared (registry `shared = []`, no `aad::shared` in the file).

Rules: R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok
- **R1:** `ad<T> s1;` / `s3;` zero-initialise both members (`include/aad/ad.hpp:24-27`) and are assigned once in each branch. Inputs are never assigned and each output is assigned once.
- **R2:** no left-hand side appears on its own right-hand side.
- **R3:**
  - I compared reverse lines 55–89 with forward lines 53→15, and every expression is textually identical.
  - Both branch arms are mirrored as blocks using the same `b1`/`b2`.
  - The forward sweep matches `roe_flux.hpp:27-77` expression for expression.
- **R4:** `b1`/`b2` are computed from `.v` (lines 41, 45) and not re-evaluated in the reverse sweep. The `abs` selects need no bool (partials.md conventions).
- **R7:** constants are `T(roe_gamma - 1.0)`, `T(0.5)`, `T(2)`, `T(roe_eps)`, with `constexpr double` for the two named constants.
- **R8:** there are no bare `ad<T>` right-hand sides; the value copies use `+` (`+qL[k]`, `+ut`).
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens.
- **Signature:** `(ad<T>(&qL)[3], ad<T>(&qR)[3], ad<T>(&F)[3])` follows DESIGN.md §4 (inputs first, array output slots last). The body contains only the two comment lines and the two sweep markers.

Math functions:
- `sqrt`: the domain ρ, p > 0 keeps both ρ and the Roe c̃² away from 0.
- `abs`: sign(0) = +1 is tested exactly at the Sod point, where ũ = 0.

Tests (as run by me: build up to date, `ctest -R adjoint_roe_flux -V`):
- **V1:** pass, max relative error 8.24e-11 over 14 points and 3 outputs.
- **V2:** pass, max absolute error 8.88e-16.
- **V3:** ok. 701/701 assertions passed.
- **Stale check:** `check_stale.py` reports "registry OK".
- **V4:** not run; this function has no shared leaves and I didn't use a CUDA tree.
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. I couldn't diff `verify.hpp` against a reference because this is not a git repo.
- **Hand-chosen points:** they cover ũ > 0 and ũ < 0, the fix arm on wave 1 and on wave 3, and supersonic flow in both directions.
  - I recomputed point `test_roe_flux.cpp:32` by hand: λ₁ ≈ 0.0054 and δ ≈ 0.234, so the fix arm is taken with a margin far above 10h.
  - V2/V3 also run exactly on the ũ = 0 tie and exactly on the |λ₁| = δ and |λ₃| = δ switches.
- There is no aliasing case, and none is needed: no index is a parameter.

Findings:
1. `src/adjoint/roe_flux_adj.hpp:10` — TBR-block format finding (does not reject). The last item, `F[k] pure output slots, written once and never read, no snapshot`, names output arguments, which are neither locals nor external state, and adds prose. **Fix:** drop that item so the line ends at `w3 (stmt 34) live`. `F` is already correctly listed on the ARGS line.
2. Note only, not a rule violation: the random V1 domain u ∈ [−0.5, 0.5] contains the kink where ũ = 0 (from `abs(l2)`), and the test comment at lines 16–17 only claims margins for the Harten switches. The 8 random points are deterministically seeded, and they pass. If the seed or the domain changes, one point could land within 10h of ũ = 0.
   - **Suggested fix:** add that to the comment, or keep ũ bounded away from 0, e.g. u ∈ [0.1, 0.5]. The hand-chosen points already cover both signs of ũ.

Summary for reviewer_notes: Independent SSA/TBR agree; R1–R9 clean, the reverse sweep mirrors the forward text exactly with recorded b1/b2; V1 8.2e-11 / V2 8.9e-16 / V3 ok, with both Harten arms, both signs of ũ and the exact switch/tie points tested; one format nit: the TBR line lists output F with prose.