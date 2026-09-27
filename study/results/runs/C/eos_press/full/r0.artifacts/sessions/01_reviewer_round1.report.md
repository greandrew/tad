## Review: eos_press_adj — APPROVE

The adjoint is correct and all tests pass for all seven phases. The only finding is a formatting problem in the `// TBR:` comment line, which does not block approval.

**Independent SSA/TBR agree:** yes, no differences.
- **My SSA list from the forward:** V, eta, then Pcold as one of three arms chosen by `eqn`, then x, xb, gamma, Theta. The Theta/T argument of `debye3` becomes its own SSA local (th). Then D = debye3(th.v), Eth, th0, D0, Eth0, Pth (two arms chosen by `electronic`), and out. That is 15 statements, which is what the adjoint has.
- **Storage:** none needed. There are no loops, no in-place updates and no external state. Every value the reverse sweep reads is an SSA local that is never overwritten.
- **Arguments:** `rho` and `T` are private. `phase` is a non-differentiated int. The registry's `shared` list is empty, which is correct.
- **Branches:** they depend only on `phase`, so there is no kink in (ρ, T).
- **Math used:** pow with a constant exponent, exp and log. Their partials.md rows have no kink or domain issue here because ρ, T > 0 keeps eta and x positive. The composite callee `debye3` is verified. Its arm switch at x=4 and its exp-sum count steps are the only interior kinks, and they only matter through Theta/T and Theta/T0.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** the reverse sweep is the exact mirror. Lines 98–126 repeat lines 62–96 in reverse order with identical expression text, and both branch chains use the same recorded bools `b1`, `b2`, `b3`. The two composite calls map correctly: `ad<T> D = debye3(th.v)` ↔ `debye3_adj(th, D)`, and likewise for `th0`/`D0`.
- **R8/R9:** the greps for bare `ad<T>` on a right-hand side and for device primitives only matched plain int/double constant assignments. No `aad::shared` is used, which matches `shared = []`.
- **Signature:** matches DESIGN §4: `(ad<T>& rho, ad<T>& Temp, int phase, ad<T>& out)`. Renaming the forward's `T` to `Temp` is necessary because `T` is the adjoint's template parameter, and position and type are what the mapping requires.
- **Structure:** the body is the two comment lines, the forward-sweep marker and statements, then the reverse-sweep marker and statements, with nothing else. Moving the Keane-only constant `Kinfp` ahead of the branch chain is correct: recomputing it inside the reverse arm would put an extra statement in the reverse sweep.

**Tests:** I built the test and ran it with `ctest --test-dir build -R adjoint_eos_press -V`.
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. The input domains are physical and keep ρ, T > 0. There is one spec per phase 0–6, so every cold-curve arm and the electronic arm are covered. The Brg and PPv hand-chosen points sit on both sides of debye3's x=4 switch and well beyond 10h from it. There are no index parameters, so no aliasing case is needed.
- **V1:** passes on all 7 phases (12–13 points each). The largest relative error is 1.8e-10, on phase 1 (Fe liquid).
- **V2:** passes on all 7 phases. The largest absolute error is 1.8e-14.
- **V3:** passes on all 7 phases.
- **Totals and registry:** 820 of 820 assertions passed. `check_stale.py` reports the registry OK and `eos_press` is not stale.

**Findings:**
1. `src/adjoint/eos_press_adj.hpp:17`, TBR line format (a format finding only, not a reason to reject). The line breaks the normative format in three ways:
   - it groups several locals into one item (`R, mFe, mSi, mMg, mO R7 constexpr constants`, and `eqn, n, electronic, V0, … T0 R7 phase constants`);
   - it contains prose (`never reassigned after the switch`);
   - it ends with a non-local item (`no external state written, no snapshot`).

   **Fix:** use one `;`-separated item per local and drop the prose, e.g.
   `// TBR: b1 recorded (R4); b2 recorded (R4); V (stmt 1) live; eta (stmt 2) live; Pcold (stmt 3) live; x (stmt 4) live; xb (stmt 5) live; gamma (stmt 6) live; Theta (stmt 7) live; th (stmt 8) live; D (stmt 9) live; Eth (stmt 10) live; th0 (stmt 11) live; D0 (stmt 12) live; Eth0 (stmt 13) live; b3 recorded (R4); Pth (stmt 14) live`.
   The ARGS line (`rho private; Temp private`) is correct.

I also considered R1 and decided it is not a violation. The switch at lines 25–61 assigns the plain phase constants (`eqn`, `V0`, …) twice: once when declared, once in the `case`. DESIGN R1 literally says "every local". But these are non-differentiated plain `double`/`int` values set entirely before the first `ad<T>` statement and never changed afterwards. The adjoint copies the forward's text exactly, and the reverse sweep reads exactly the values the forward sweep used. It would be worth stating in DESIGN §5 that a constant-setup block like this is outside R1.

**Summary for reviewer_notes:** Two recorded-bool branch chains (3-arm cold curve, electronic Pth) and two composite debye3 calls on SSA leaves th/th0 mirror exactly; V1/V2/V3 pass on all 7 phase specs, with points on both sides of debye3's x=4 switch; one TBR format nit (line 17: grouped locals and prose items).