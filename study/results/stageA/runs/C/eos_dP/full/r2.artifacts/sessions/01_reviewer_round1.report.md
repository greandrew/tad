## Review: eos_dP_adj — NO VERDICT (blocked before step 4)

I couldn't run the tests. The sandbox auto-denied the cmake configure/build/`ctest` command because this session has no way to approve it, and I was told not to retry. The rules say to approve only after I've run `verify-adjoint` myself, so I'm not issuing APPROVE. REJECT would also be wrong, because the static review found no violations. The registry entry should stay at `review`, neither `verified` nor `failed`, until someone runs `ctest --test-dir build -R adjoint_eos_dP -V` in a session where builds are allowed. If V1/V2/V3 pass there, this becomes APPROVE with no findings.

Independent SSA/TBR agree: yes (differences: none). I predicted before opening the adjoint that it would need:
- the `Temp` rename;
- SSA renames `dPth_dx` → `dPth_dx0`/`dPth_dx1` and `result` → `res0`/`out`, with `+x` value copies on the non-electronic arms;
- `debye3` as a composite call, mirrored as `debye3_adj(y, Dy)` and `debye3_adj(y0, D0)`;
- branches recorded from ints or constants in `bw`, `b0`, `b1`, `b2`;
- no loop, no external state, nothing stored;
- ARGS `rho private; Temp private`.

The adjoint has all of these.

Rules: R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok
- **R1:** Each switch arm, including `default`, assigns every table local once. I checked all 7 phases' parameters and the defaults against the forward (for example `e0 = g = NAN` and `T0 = 300`). `c`, `a` and `Kinfp` are computed ahead of the branches as plain constants so both sweeps can see them. Every `ad<T>` local is assigned once on each path, and `out` is assigned once in each of its four arms.
- **R3:** Every reverse statement has the same text as its forward statement, in reversed order, with the branch arms mirrored as blocks. `debye3_adj` sits at the mirrored position, after all uses of `Dy`/`D0` have been reversed and before `adj(y)`/`adj(y0)`.
- **R8:** The grep hits are only plain R7 assignments. `ad<T> Dy = debye3(y.v)` is the standard composite-call form.
- **R9:** The grep finds no `atomic`, `__shfl`, `__sync`, `#if` or `shared` tokens, which matches `shared = []`.
- **Body and format:** The body is exactly TBR block + forward marker + reverse marker. The TBR and ARGS comments are exactly two lines, the ARGS line omits `out`, and the TBR line names locals only.
- **Signature:** Order follows §4 (`rho, Temp, phase, wrt, out`).
- **Math used:** `pow(u,c)`, `exp`, `expm1` and the `debye3` composite. The only domain constraint is u > 0 for `pow`, which ρ > 0 and T > 0 guarantee.

Tests: **not run — blocked.** Static check of `tests/adjoint/test_eos_dP.cpp`:
- It includes `verify.hpp` and defines no tolerance of its own.
- Every domain has ρ > 0 and T ≥ 300.
- It covers all 7 phases × `wrt` 0/1. That is every `bw`/`b0`/`b1`/`b2` combination: BM3, Vinet and Keane, plus the electronic path in both `wrt` arms.
- Its V1 hand points sit on both sides of the y0 = 4 `debye3` boundary with wide margins. By my hand estimate the crossings are at ρ≈4.36 (Fo) and ρ≈22.4 (Fe hcp), and the nearest V1 points are ≥0.14 g/cm³ away, far more than 10h ≈ 2e-4.
- V2/V3 add points on the y0 = 4 and y = 4 crossings, plus the reference state (ρ₀, T₀).
- No aliasing case is needed because there are no index parameters.

Findings: none.

Summary for reviewer_notes: No verdict yet: static review is clean (R1–R4, R7–R9 ok; all 7 phases × wrt mirrored exactly with recorded bw/b0/b1/b2; debye3 composite at the mirrored position; TBR/ARGS format ok), but V1/V2/V3 were not run because the sandbox blocked the build. Leave at `review` and re-run the reviewer.