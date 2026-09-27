## Review: eos_press_adj — APPROVE

The adjoint follows every rule R1–R9 and passes V1, V2 and V3 for all seven phases. The only finding is a formatting problem in the TBR comment line, which doesn't block approval.

**Independent SSA/TBR agree:** yes. The only differences are harmless:
- **Local names:** the adjoint uses `th/D/th0/D0` where I had `a1/D1/a2/D2`.
- **Temperature argument:** it is renamed `T` → `Temp`. This is unavoidable because `T` is also the name of the scalar type parameter. The type and position are unchanged (DESIGN §4), and the header comment explains the rename.
- **Phase table:** the forward's default values are written out in every `case`, so each constant is assigned exactly once on every path.
- **`Kinfp`:** this plain `double` constant is computed once before the branches instead of inside the Keane branch, so both sweeps can see it. It is not a differentiated statement.

Nothing needs to be stored or snapshotted: every local is assigned once and stays live, and there is no external state and no loop at this level. The ARGS line (`rho private; Temp private`) matches mine. `phase` receives no adjoint, so it is correctly left off, as in other adjoints with `int` arguments, and the registry `shared = []` is correct. Every math function used (`pow(u,c)`, `exp`, `log`, and the `debye3` call) has a row in `partials.md`; `log` needs η > 0, which holds because ρ > 0.

**Rules:** R1 ok, R2 ok, R3 ok, R4 ok, R5 n/a, R6 n/a, R7 ok, R8 ok, R9 ok
- **R1:** the phase table is assigned once per `case`, including `default`. Each `ad<T>` local, including `Pcold` and `Pth` in each branch, is assigned once, and `out` is assigned once.
- **R3:** the reverse sweep is exactly the forward in reverse order: out, Pth, Eth0, `debye3_adj(th0,D0)`, th0, Eth, `debye3_adj(th,D)`, th, Theta, gamma, xb, x, Pcold, eta, V. I compared each expression text, including every branch, and they are identical.
- **R4:** the branch conditions are recorded once as `b1`/`b2` (from `eqn`) and `b3` (from `electronic`) and never re-evaluated. The `if / else if / else` chain is mirrored as-is.
- **Composite call:** `debye3` is called on `th.v` and `th0.v` in the forward sweep, and `debye3_adj` at the matching reverse positions.
- **R7:** the constants are plain `double`, the same as in the forward, so they round the same way. Literals are written `T(...)`.
- **R8/R9:** grepping for bare `ad<T>` copies and for `atomic`, `__shfl`, `__sync`, `#if` and `aad::shared` found nothing.

**Tests:** I rebuilt everything, then ran `ctest -R adjoint_eos_press -V` (840/840 assertions passed):

| Check | Result |
|---|---|
| V1 max relative error | Between 3.5e-11 (Rwd) and 2.9e-10 (Fe liquid), all 7 phases, 12 points each |
| V2 max absolute error | 7.1e-15 or less up to 5.7e-14 (PPv) |
| V3 | ok for all 7 phases |

- **Harness:** the test includes `verify.hpp` and sets no tolerance of its own. I couldn't confirm the file is byte-identical, because there is no git and no hash reference I'm allowed to read.
- **Coverage:** one spec per phase covers every cold-curve branch (BM3, Vinet, Keane) and the electronic-term branch (phase 1). The D₁ = D₃(Θ/T) argument lands in all three debye3 regions that are reachable when T > 0.
- **Aliasing case:** not needed, since there are no index parameters.
- **Registry:** `check_stale.py` reports "registry OK".

**Findings:**
1. **`src/adjoint/eos_press_adj.hpp:14` — TBR line format (format finding, does not block).** The line ends with the prose item `no external state written, no snapshot`, and it lists plain constants (`R, mFe, …`, the phase table, `Kinfp`) as TBR items, with commas inside those items. **Fix:** drop the prose item. Keep only live `ad<T>` locals and recorded bools, e.g. `// TBR: b1, b2, b3 recorded (R4); V (stmt 1) live; …; Pth (stmt 14) live`. The verified `debye3_adj` has the same issue.
2. **`tests/adjoint/test_eos_press.cpp:40-41` — test note, no violation.**
   - **Hand points outside the domain:** points with T = 20, 50 and 8000 lie outside the declared T range [200, 6000]. The harness allows this, because `domain` only controls the random points.
   - **Unguarded region switch:** for Fo and Brg, Θ/T₀ passes the debye3 region switch at x = 4 inside the declared ρ range. The test relies on D₃ being continuous there, and V1 at around 1e-10 is consistent with that, but it has no point placed deliberately near the switch.
   - **Comment line 16:** it says T = 20 puts Θ/T in debye3's asymptotic region. That is only true for some phases; for Fe hcp it lands in the exponential-sum region.
   - **Optional fix:** add a Brg V2/V3 point where Θ/T₀ = 4 exactly, and correct the comment on line 16.

**Summary for reviewer_notes:** Seven-phase table with recorded bools b1/b2/b3 and two debye3 composite calls, mirrored exactly (T renamed Temp, Kinfp constant computed before the branches); V1 ≤ 2.9e-10, V2 ≤ 5.7e-14, V3 ok on all 7 phases; one TBR format nit (prose item and constants listed at line 14).