## Review: eos_density_adj — APPROVE

**Independent SSA/TBR agree:** yes. There are two differences from my derivation, and both are sound:
- **Dead evaluations dropped (l.111–148):** at the Newton point, the forward computes `f`/`df` even when a step limit applies, then overwrites them unread. The adjoint evaluates them only in the unlimited arm (`pn`/`fn`/`dfn`), so values and derivatives are the same.
- **Start test rewritten (l.86–88):** the forward's check on the starting slope is folded into `b_guess`/`d_guess`/`reset`, computed from values only. It covers the same cases as the forward.

Everything else matches my own derivation:
- the NaN arms, `Pg` live, the recorded bools, and the bounded loop (R5) with `max_iter = 100`, `n` recorded once;
- per-iteration storage of `r`, `f`, `df`, `rn`, `pe`/`pn`, `fn`, `dfn`;
- `df` differentiated through `eos_dP_adj`;
- ARGS `P private; Temp private; rho_guess private`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok (shared = [], no `aad::shared`)
- **R1:** `below_P0`, `reset` and `bfail` are declared without initialiser and assigned once in each arm of the chain. Each element of the bool arrays is assigned once per iteration.
- **R3:** I checked the mirror statement by statement. That covers the output branch, both clamped arms (dP_adj, then f, then press_adj, then r), the unlimited arm, the Newton step, the `f[0]`/`df[0]` branch, `r[0]` and `Pg`.
- **Calls:** `eos_press_adj(rho, Temp, phase, out)` and `eos_dP_adj(rho, Temp, phase, wrt, out)` are both `verified` and take arguments in the forward's order.
- **Signature:** `T` is renamed `Temp` so it doesn't clash with the template parameter. Otherwise it follows the DESIGN §4 mapping.
- **R8 grep:** the hits (`pe[i+1] - Pg` and similar) are all subtractions, not bare copies.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens.
- **Invalid points:** `eos_*_adj` is only called at points the forward actually evaluated, all of which have ρ > 0. The NaN·0 case a previous review note raised can't happen on valid inputs.

**Tests (as I ran them):** `adjoint_eos_density` passed, 1816/1816 assertions, 16 specs.
- **V1:** max relative error 2.5e-14, with 1.8e-11 on the "Fe liquid above P0" spec (bound 1e-6).
- **V2:** max absolute error 8.7e-19, condition factor 1 throughout.
- **V3:** ok on all 16 specs.
- **Harness:** the test uses `verify.hpp` unchanged (last modified before this test) and sets no tolerance of its own.
- **Domains and hand-picked points:** the domains respect P ≥ 0 and T > 0, and there are hand-picked points for:
  - both sides of `below_P0`, at least 1e3 µbar from the switch where h ≤ 12, with V2/V3 exactly on it;
  - `rho_guess` 0.49 / 0.51 around the 0.5 start switch, with V2/V3 at 0.5;
  - the default start triggered by a negative slope (guess 5 on Fe hcp, and 0.51);
  - df = 0 (the below-P0 path);
  - P = 0.
- **Aliasing:** not applicable, since no index is a parameter.
- **Untested paths:** the NaN arms can't be checked by V3. They are trivial by inspection.

**Findings:**
1. `src/adjoint/eos_density_adj.hpp:33`, TBR format: the last item, "no external state written, no snapshot", is prose rather than a local or external state. Fix: delete that trailing item. This does not cause the rejection.

Two points are not findings. First, the adjoint keeps the table constants `mmol`/`V0`/`P0` as `double`, which mirrors the forward's own `double` table. Second, in the test, hand points 9.99e5 and 1.001e6 lie just outside their specs' declared P ranges, deliberately close to the switch. Neither breaks a rule.

**Summary for reviewer_notes:** APPROVE: SSA/mirror/bounded-loop (NMAX=100, n recorded) and eos_press_adj/eos_dP_adj calls correct, R1 double-assignments of the previous round fixed; V1 ≤1.8e-11, V2 ≤8.7e-19, V3 ok on 16 specs; minor TBR format finding (trailing prose item on l.33).

Two of my Bash calls were blocked because this session can't answer approval prompts: a directory listing after `cd`, and a chained grep. I re-ran each check as a separate single command, so no check was skipped.