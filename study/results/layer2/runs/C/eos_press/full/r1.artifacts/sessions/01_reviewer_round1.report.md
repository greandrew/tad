## Review: eos_press_adj — REJECT

**Independent SSA/TBR agree:** yes. My own list before reading the adjoint:
- **Differentiated locals, in order:** V, eta, Pcold (three arms), x, xb, gamma, Theta, then z = Theta/T with D = debye3(z.v), Eth, then z0 = Theta/T0 with D0 = debye3(z0.v), Eth0, Pth (two arms), and out.
- **Branch predicates:** they come from the int `phase` through `eqn` and `electronic`, never from `.v`.
- **Liveness:** every differentiated local is live. Nothing needs storing or snapshotting: there are no loops and no external state.
- **Arguments:** rho and T are private. `phase` is an int, not differentiated. Shared list is empty.
- **Math functions:** `pow(u, c)` (all exponents are constants), `exp`, `log`, `/`, `*`, plus the registered composite `debye3`. `pow` and `log` only see eta, x > 0 when rho > 0. The only kinks are inside debye3: its arm switch at z = 4 and z0 = 4. The 35.35 and 708 switches are never reached in the test domains, and the change in debye3's term count is far below what V1 can resolve.

The adjoint matches all of this: `Temp` is renamed to avoid clashing with the template parameter `T`, the arm switches are recorded in b1/b2/b3, and the `debye3_adj` calls sit at the mirrored positions.

**Rules:** R1 **violation** · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok (see note) · R8 ok · R9 ok

- **R3:** I compared the text of all 15 reverse statements with the forward ones. They are identical and in exactly reversed order; the branch chain uses the same recorded bools, and `debye3<T>(z.v)` ↔ `debye3_adj(z, D)` follows the canonical composite form.
- **R8:** there are no bare `ad<T>` values on any right-hand side.
- **R9:** there are no `atomic`, `__shfl`, `__sync` or `#if` tokens, and nothing is wrapped in `aad::shared`, which is correct because `shared = []`.
- **Signature:** `(ad<T>& rho, ad<T>& Temp, int phase, ad<T>& out)` follows DESIGN §4.

**Tests (run by me, Release build):**
- `adjoint_eos_press` passes: 786 assertions.
  - **V1:** maximum relative error ranges from 4.1e-11 (Brg) to 1.4e-10 (Fe liquid), with 11 points per phase.
  - **V2:** maximum absolute error is at most 2.1e-14 for all 7 phases.
  - **V3:** ok for all 7 phases.
- The dependency `adjoint_debye3` also passes.
- The test includes `verify.hpp` and sets no tolerance of its own. The input domains keep rho > 0 and T > 0, and every cold-curve arm plus the electronic term is covered. I recomputed z0 by hand for the phase 2–6 V1 points: all are at least about 0.05 from 4, which is far more than 10h. The z = 4 point (phase 0, T = 80.5) is used only for V2/V3, which is correct. There are no index parameters, so no aliasing case is needed.
- The first build command was blocked by the permission sandbox because it used a shell variable (`$?`). I re-ran it as plain `cmake`/`ctest` commands and those ran normally.

**Findings:**
1. **R1 (blocking)** — `src/adjoint/eos_press_adj.hpp:25-29` together with `:30-61`. On every path, the plain locals `eqn`, `n`, `electronic`, `V0`, `K0`, `K0p`, `mmol`, `P0`, `Theta0`, `gamma0`, `beta`, `gammainf`, `e0`, `g` and `T0` are given an initial value and then assigned again in the `switch`. DESIGN §5 R1 says "every local is assigned exactly once on every control path". The only exemption is loop indices and recorded counts; phase constants are not covered. It has no numerical effect, since every reassignment happens before the first use, but it breaks the rule.
   - **Fix:** declare these locals without initialisers and assign each one exactly once in every `case`, including `default:`. The `default:` arm should use the forward's defaults (NaN for the parameters, `P0 = 0.0`, `T0 = 300.0`, `n = 1`, `eqn = 0`, `electronic = false`). Alternatively, initialise each as a `const` from an `AAD_HD constexpr` helper. The forward itself can stay as it is.
2. **Format** — `src/adjoint/eos_press_adj.hpp:17`. The last TBR item, "no external state written, no snapshot", is prose rather than a local or external state.
   - **Fix:** delete that item. The TBR line should list only locals.
3. **Test comment (non-blocking)** — `tests/adjoint/test_eos_press.cpp:17-18`. The comment says "Random points are not placed", but `verify::points` adds random points: V1 reports 11 points per phase against 3 hand-chosen ones.
   - **Fix:** reword it to say the random points could land within 10h of z = 4 with probability about 1e-4, and that debye3's arms agree there to rounding. That argument is correct; only the wording is wrong.
4. **Note (non-blocking, R7)** — the phase constants are `double`, not `T`. I accept this because it reproduces the forward's own `double` constants, and so its rounding of `S(1.5 * K0)` and the like, including when T = float. No change needed.

**Summary for reviewer_notes:** REJECT: mirror, composite debye3_adj, TBR/ARGS and V1–V3 (7 phases) all ok, but the plain phase constants are initialised then reassigned in the switch (R1, adj.hpp:25-61; assign once per case including default); also drop the prose TBR item and fix the test comment about random points.