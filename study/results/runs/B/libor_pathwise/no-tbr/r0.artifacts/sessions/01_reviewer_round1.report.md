## Review: libor_pathwise_adj — APPROVE

I found no rule violations, and V1, V2 and V3 pass for all three test cases (Nmat = 1, 4, 40) with errors near round-off.

**Independent SSA agrees: yes.** Before opening the adjoint I worked out my own version from the forward. It has per-step rate storage starting from `+L0`, a running drift sum before each rate update, and each rate read at its frozen version (`L[min(i,Nmat)][i]`: `L[Nmat][j]` for the payoff, `L[n][n]` for the discount). The rest is the chain `B[j+1] = B[j]/(1+δL)`, a running `V` per swaption with a recorded `bool` and both arms assigning `P[k+1]`, the discount chain, and `out = D·P`. My arguments were `L0 uniform; lam uniform`, with Z kept as a plain `T` (R7). The math is:
- `exp`: no domain issue.
- `sqrt`: only of the constant δ, so its v = 0 note doesn't apply.
- `/`: needs 1+δL ≠ 0.
- The comparison `V_k > 0`: 15 kinks.

The adjoint matches all of this, apart from naming (`s`, `D`, `P`).

**Rules:** R1 ok, R2 ok, R3 ok, R4 ok, R5 ok, R6 n/a, R7 ok, R8 ok, R9 ok
- **R1:** every element is assigned once. Inputs `L0` and `lam` are never written, and `out` is written once.
- **R3:** each forward/reverse pair has the same expression text: lines 37↔82, 38↔81, 43↔76, 51↔70, 54↔68, 58↔64, 60↔62 and 32↔87. Constant initialisations pair as 35/41/45/49/56 ↔ 84/78/74/72/66. Every loop is reversed, and within one `i` the order "drift sum, then rate" becomes "rate, then drift sum".
- **R4:** the bool `b[k]` comes from `.v` and is reused in the reverse sweep, never recomputed.
- **R5:** all trip counts are fixed (`constexpr` or `Nmat`; `len[k]` depends only on `k`), with per-iteration storage.
- **R7:** `double strike[]` and `constexpr double libor_delta` keep the forward's own non-`S` constant types and are only used through `T(...)`, as in other adjoints (`eos_press`, `debye3`).
- **R8:** the grep hits are all compound expressions; there is no bare `ad<T>` on any right-hand side.
- **R9:** none of the device tokens appear, `shared = []`, and nothing is wrapped in `aad::shared`.
- **Shape and signature:** the body has exactly the ARGS line plus the two sweep markers. The signature follows DESIGN §4: `ad<T>(&)[]` for L0 and lam, `const T (&Z)[Nmat]`, and the trailing `ad<T>& out`.
- **ARGS line:** `// ARGS: L0 uniform; lam uniform` is one line, in signature order, and does not list the output. It agrees with my classification.

**Tests (run by me after a fresh build, `ctest -R adjoint_libor_pathwise -V`):**

| Nmat | V1 max rel err (10 points) | V2 max abs err (condition factor 1) | V3 |
|---|---|---|---|
| 1 | 3.9e-14 | 8.9e-16 | ok |
| 4 | 6.6e-14 | 8.9e-15 | ok |
| 40 | 9.1e-14 | 5.3e-15 | ok |

That is 10,596 of 10,596 assertions passing.
- The test includes `verify.hpp` and sets no tolerance of its own.
- The domains are L0 ∈ [0.03, 0.07] and lam ∈ [0.1, 0.3], which keeps 1+δL > 0.
- The kink cases are covered:
  - V1 uses the paper point and a sloped curve. The test comment states that every V1 point is at least 4e-5 from the kink, which is about 20 times the 10h shift.
  - V2/V3 add an exact-tie point (lam = 0, where V_k = 0 exactly), which checks that the strict `>` tie takes the not-taken arm.
- No index parameters, so no aliasing case is needed.
- V4 (device) was not run: this tree has no CUDA build.

**Findings:** none that reject. Three things I could not check or that you may want to know:
1. **verify.hpp unmodified:** not confirmed by checksum. The command comparing it with sibling checkouts needed approval and was denied in this session. The test does include it and adds no tolerance.
2. **Both arms of each swaption branch at V1 points:** the "at least 4e-5 from the kink" figure is a comment in the test, not an assertion, and I didn't re-measure it (Bash was for builds and tests only). This is advisory: the test could check the smallest |V_k| itself.
3. **Device memory:** at Nmat = 40, each thread keeps about 126 KB of `ad<double>` storage. This is not a rule issue but could matter for V4 and device occupancy.

**Summary for reviewer_notes:** SSA by step with frozen-rate versions; exact mirror with recorded b[k]; ARGS L0/lam uniform; V1 ≤ 9.1e-14, V2 ≤ 8.9e-15, V3 ok for Nmat = 1/4/40; tie point lam = 0 covered; V4 not run.