## eos_dP_fd_adj

**Blocked: finding 1 needs a change to DESIGN §9 and the test harness, and I'm not allowed to make it.** I fixed findings 2, 3 and 4, but V1 and V2 still fail with exactly the same numbers as in the rejected run. So I left the registry status at `failed` instead of setting `review`. Setting `review` with known V1/V2 failures would say the adjoint passed its checks when it hasn't.

**What's missing (finding 1):** §9 and `tests/adjoint/verify.hpp` have one fixed V1 bound (`v1_rel = 1e-6`) and one fixed V2 bound (`v2_abs = 1e-12`). There is no condition-aware factor and no per-spec setting. A V1/V2 analogue of the V4 factor c would mean changing `/tmp/aad-study/C-eos_dP_fd-full-r0/DESIGN.md` §9, `/tmp/aad-study/C-eos_dP_fd-full-r0/tests/adjoint/verify.hpp` and `/tmp/aad-study/C-eos_dP_fd-full-r0/.claude/skills/aad-semantics/SKILL.md` together. I may not edit any of these, so someone else has to decide on it and make it. The evidence still supports the reviewer's reading (noise, not an adjoint error):
- **V1:** on the ρ component, the finite difference and the adjoint agree to about 1e-5 relative (e.g. fd=47.2991 vs ad=47.2988).
- **V1, P component:** fd is about ±1.3e-6 while ad is about 1e-12 (the true ∂y/∂P is zero up to rounding). The finite difference is picking up noise from the forward function.
- **V2:** errors of 2e-10 to 1e-9 occur only where wrt = 0, which matches rule weights of about 3/h with h = 1e-4 multiplying rounding in `eos_press`.

Files: `/tmp/aad-study/C-eos_dP_fd-full-r0/src/adjoint/eos_dP_fd_adj.hpp` (changed), `/tmp/aad-study/C-eos_dP_fd-full-r0/tests/adjoint/test_eos_dP_fd.cpp` (changed). `adjoints.toml` is unchanged.

SSA: 1 `Pc = +P`; b1 = (wrt == 0), recorded; 2 `x = +rho`, `Tc = +Temp` (b1 arm) | `x = +Temp`, `rc = +rho` (other arm); 3 `xm1 = x - h`; 4 `pm1 = eos_press(..)`; 5 `fm1 = pm1 - Pc`; 6–8 the same at x + h (xp1, pp1, fp1); 9–11 at x - h/2 (xmh, pmh, fmh); 12–14 at x + h/2 (xph, pph, fph); 15 r3; 16 r5; 17 e3; 18 e5; 19 dy; 20 r_0; 21 trunc; 22 round; b2 recorded; [b2 arm: 23 h_opt; 24–35 xg*/pg*/g* (four evaluations at ±h_opt, ±h_opt/2); 36 q3; 37 q5; 38 r_opt; b3 = inner predicate from `.v`] else b3 = false; 39 `out = +r_opt` (b3) | `+r_0`. The plain-T values that only feed predicates (error, f3, f5, dy_opt, trunc_opt, round_opt, error_opt) stay in the forward sweep only (R7).

TBR:
- The line now lists only values live in the reverse sweep, one short item each: `Pc (stmt 1) live; b1 recorded (R4); x (stmt 2) live; … r_opt (stmt 38, b2 arm) live`.
- The constexpr constants, h, and the predicate-only plain-T values are gone (finding 2).
- There is no external state and there are no loops, so nothing needs a snapshot.

Args: rho: private, Temp: private, P: private (phase and wrt are R7).

Depends on: eos_press

Tests: V1 max rel err 5.41e-6 (fails in all 7 d/dρ specs; d/dT ≤ 2.63e-7) | V2 max abs err 1.03e-9 (d/dρ 2.2e-10 to 1.03e-9; d/dT ≤ 2.36e-12) | V3 ok (all 14 specs)

The new branch-coverage test case passes:
- **wrt=0:** b2=0 at 9 points, (b2=1, b3=0) at 17, (b2=1, b3=1) at 37.
- **wrt=1:** 28, 17 and 11 points respectively.

In total, 145 of 2918 assertions fail, all of them V1/V2.

Status: failed (unchanged; see above). `python3 tools/check_stale.py` reports only the existing `FAILED: eos_dP_fd` plus the PENDING entries. The hash is not stale, since the forward function is unchanged.

Judgement calls:
1. **Status left at `failed`, not `review`.** This goes against the task's instruction. Finding 1 needs a harness change I can't make, and my rules don't allow reporting success without passing V1/V2.
2. **Finding 3:** b3 is now declared `bool b3;` and assigned exactly once on each arm of b2, with an `else { b3 = false; }` in the forward sweep. Recorded bools have no mirror, so the reverse sweep is unchanged. It compiles clean under `-Werror`.
3. **Finding 4 needed test code beyond the declarations §9 describes.** I added a "branch coverage" test case with a test-only double-precision replica of the two predicates:
   - Its result is checked bitwise against `eos_dP_fd<double>` at every hand-chosen point, which proves the replica matches the forward.
   - It asserts that every adjoint control path, b1 arm × {b2=0; b2=1 b3=0; b2=1 b3=1}, is reached, rather than fixing each point's branch. b3 at the kink points is decided by rounding noise, so a per-point table would be brittle.
   - Running it showed the old test comments were partly wrong: P = 0 gives b2 = 0 for d/dρ in phases 0, 1 and 5, and d/dT in phases 3, 4 and 5 never reaches the b2 arm. I corrected the comments. The points themselves are unchanged.
4. **Leftover scratch file:** `/tmp/aad-study/C-eos_dP_fd-full-r0/build/probe/probe.cpp`, in the build tree and never run because the command needed approval. It can be deleted.