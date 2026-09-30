## Review: eos_press_adj — APPROVE

**Independent SSA/TBR agree:** yes. My SSA list from step 1 matches the adjoint statement for statement: `V`, `eta`, `Pcold` (3 arms), `x`, `xb`, `gamma`, `Theta`, `r1`/`D1`/`Eth`, `r0`/`D0`/`Eth0`, `Pth` (2 arms), `out`. Every local is SSA and stays live, with no snapshot or external state. `phase` is an R7 int, and ARGS is `rho private; Temp private`. The math used is `pow(u,c)`, `exp` and `log` (with `eta > 0` and `x > 0` guaranteed by `rho > 0`), plus the composite `debye3`. Its region boundaries at arguments 4, ≈35.35 and 708.4 apply to both `Theta/T` and `Theta/T0`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok (the registry `shared` list is empty and nothing is wrapped).
- **R1:** every forward default for the constants is written out in each `case`, so each constant is assigned once per path.
- **R3:** the reverse sweep runs `out`, `Pth`, `Eth0`, `debye3_adj(r0, D0)`, `r0`, `Eth`, `debye3_adj(r1, D1)`, `r1`, `Theta`, `gamma`, `xb`, `x`, `Pcold`, `eta`, `V`. Each expression is textually identical to its forward statement, and the arms use the same `b0`/`b1`/`b2`.
- **R4:** the branches are recorded in bools from int and bool constants.
- **Composite calls:** both follow the canonical form `ad<T> u = debye3<T>(r.v)` ↔ `debye3_adj(r, u)`.
- **Hoisted `Kinfp`:** it is a pure R7 constant, so computing it on every path is harmless.
- **R8:** the grep only hits plain `double`/`int`/`bool` constant assignments.
- **Signature:** `(rho, Temp, phase, out)` keeps the forward's order. The rename from `T` to `Temp` is forced by the template parameter's name.

**Tests** (`ctest -R adjoint_eos_press -V`, run by me, 998/998 assertions passed):
- **V1** max relative error by spec: 3.2e-10 (Fe hcp), 4.3e-10 (Fe liquid), 4.9e-11 (Fo), 5.0e-11 (Wds), 4.0e-11 (Rwd), 6.3e-11 (Brg), 5.4e-11 (PPv), 5.9e-11 (Fo cold), 5.9e-11 (Fo very cold).
- **V2** max absolute error 1.4e-14 to 4.3e-14, condition factor 1 in all nine specs.
- **V3** ok in all nine specs.
- **`check_stale.py`:** registry OK.
- **Test file:** it includes `verify.hpp`, which is older than both test files, so it was not modified in this run. The test sets no tolerance of its own.
- **Branch coverage:**
  - Every phase 0–6 has a spec, so all three cold-curve forms and both `electronic` arms are covered.
  - `r0 = 4` is bracketed by Fo points at rho 4.30 and 4.40, which are far more than 10h away.
  - The two low-T Fo specs cover the exp-sum region and the asymptotic region above 35.35.
- **Aliasing:** n/a, since there are no index parameters.

**Findings:**
1. **Format finding** at `src/adjoint/eos_press_adj.hpp:19` (TBR block). The TBR line breaks the "locals and external state only, one `;`-separated item each" format:
   - The last item, "no external state written, no snapshot", is prose rather than a local.
   - The first two items bundle many names with prose tails ("… Kinfp R7 constants", "b0, b1, b2 recorded once (R4)").

   Fix: drop the trailing prose item and list one local per item, e.g. `// TBR: V (stmt 1) live; eta (stmt 2) live; …; Pth (stmt 14) live`. The R7 constants and recorded bools can go, or be listed one per item. This does not block approval.
2. Observation, not a rule violation: no test point puts `Theta/T` above 708.4 (that needs T ≲ 1.3 K), and none reaches `debye3`'s series region (T ≳ 1e10 K). Neither is physical. `debye3_adj` is separately verified on every region, and at 708.4 the value difference is about e^-708. An optional extra spec with T in [0.5, 1] K would close this gap.
3. Observation: the phase constants are `double`, the forward's own type, rather than `T`. This keeps `T(1.5*K0)` etc. bitwise identical to the forward's `S(...)` when T is `float`, and the approved `debye3_adj` uses `constexpr double` the same way. I accept it under R7.

Two of my read-only commands were blocked because this session can't answer permission prompts: a `grep` of `DESIGN.md` through a relative path (I re-ran it with an absolute path) and a search of the `study/` notes for a reference copy of `verify.hpp`. So instead of a reference comparison, I relied on the timestamps to judge that `verify.hpp` is unmodified.

**Summary for reviewer_notes:** Exact mirror across all seven phases (recorded b0/b1/b2, both debye3 composite calls in canonical form, R7 phase table as the forward's own double constants); V1/V2/V3 pass on 9 specs, including both sides of the r0=4 crossing and the exp-sum and asymptotic debye3 regions at low T; one TBR format finding (a prose item and grouped names on the TBR line).