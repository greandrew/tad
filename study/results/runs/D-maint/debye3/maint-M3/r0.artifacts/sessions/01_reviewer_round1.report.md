## Review: debye3_adj — APPROVE

**Independent SSA/TBR agree: yes.** My analysis of the forward, done before opening the adjoint, matches it:
- **Branches:** five branch bools, b0–b4, recorded up front from `x.v`.
- **Chebyshev arm:** `t`, `y`, `y2` and `d15…d0` are each assigned once. `d16` is a plain-`T` constant.
- **Loop arm:** the count `n` comes from `q = xcut/x.v` (plain `T`), capped at `nexp_max = 177`. `xk`, `xkinv`, `sm` and `sum` are stored per iteration. `rk` is a plain-`T` array. `ex` is assigned once.
- **Asymptotic arm:** `x3`, `x4` and `sum_a` are each assigned once.
- **Arguments:** only `x`, private. The only math function is `exp`, whose partials.md row has no kink or domain note.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `out` is assigned once per arm and `x` is never written.
- **R2:** the recurrences write to a different array element than they read (`xk[k+1]` from `xk[k]`, `sum[k+1]` from `sm[k]`).
- **R3:** every arm is the exact reverse mirror with identical expression text. In the loop the order is `xk[k+1]`, `sum[k+1]`, `sm[k]`, `xkinv[k]`, then `sum[0]`, `xk[0]`, `ex`. The `rk` updates are plain `T` and correctly have no mirror.
- **R4:** the reverse sweep reuses b0–b4 and never re-evaluates them.
- **R5:** `n` is recorded once from `.v` under the cap of 177, and the reverse loop runs `n-1…0` with no exit test.
- **R7:** constants are `T(...)` and `q` is plain `T`.
- **R8:** no bare `ad<T>` on any right-hand side. I checked this by reading the file; my grep was blocked because it needed approval this session can't grant.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens in the body, and the registry `shared` list is empty.
- **Signature and markers:** the signature is `(ad<T>& x, ad<T>& out)`. The body is exactly the TBR block plus the two sweep markers.
- **TBR/ARGS block:** it is two lines, the TBR line names only locals, and the ARGS line reads `x private` without the return output. This is normative format.
- **The `x4 = 0.01·x³·x` term:** the forward added it to the asymptotic branch, and the adjoint mirrors it.

**Tests (as run by me after a full rebuild, `ctest -R adjoint_debye3 -V`):** the test includes `verify.hpp` and states no tolerance of its own. The harness tolerances match DESIGN §9.

| Region | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| series | 2.4e-15 | 2.8e-17 | ok |
| chebyshev | 2.0e-12 | 5.6e-17 | ok |
| expsum | 1.2e-10 | 6.2e-16 | ok |
| asymptotic | 1.8e-12 | 6.6e-24 | ok |
| tail | 5.6e-20 | 1.3e-26 | ok |

All 392 assertions pass, and V2's condition factor is 1 in every region. V4 (device) was not run.

Each region has its own domain, and every V1 point is at least 10h from the boundaries at x_series, 4, 35.35 and 708.4. On a long-double h this margin is much larger than the test comments claim, which is harmless. The V2/V3 points sit exactly on each boundary. The xcut/100 point sits where the loop count changes; the value jump there is about e^-708, below V1's resolution, which DESIGN §9 accepts. No aliasing case is needed because there are no index parameters. The input domain respects x ≥ 0.

**Findings:** none against the adjoint. Two notes for the main agent; neither blocks approval:
1. `src/forward/tierC/debye3.hpp:93-94` and the doc comment at `:25` disagree, and this is a forward-side issue. The forward's asymptotic sum includes `x4 = 0.01·x³·x`, but the doc comment says it is GSL's `6 + 6x + 3x² + x³`. GSL 2.7.1 has no x⁴ term, so the change may be unintended. The adjoint correctly differentiates the code as written. If the term is a mistake, fix the forward and re-derive; otherwise update the doc comment above the BEGIN marker.
2. The `debye3` entry in `adjoints.toml` still carries `verified_at` and `reviewer_notes` from an earlier run while its status is `review`. Overwrite both when you record this verdict.

**Summary for reviewer_notes:** Re-derived adjoint is an exact mirror of all six arms including the new asymptotic x4 = 0.01·x³·x term (b0–b4 recorded, bounded exp-sum loop with n from .v under cap 177, per-iteration xk/xkinv/sm/sum storage, rk plain T); TBR/ARGS normative; V1 ≤ 1.2e-10, V2 ≤ 6.2e-16, V3 ok on 5 region specs; forward doc comment omits the x4 term (forward-side note).