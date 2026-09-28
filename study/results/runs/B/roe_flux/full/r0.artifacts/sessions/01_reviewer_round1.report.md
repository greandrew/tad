## Review: roe_flux_adj — APPROVE

**Independent SSA/TBR agree: yes.** The statements, order, recorded bools and liveness match what I wrote down before opening the adjoint: 6 value copies, EL…w3, and three output slots each written once. All locals stay live, there are no loops, the input arrays are never written, and nothing needs storing or snapshotting. There is one difference in argument classification:
- I first called `qL` and `qR` private. The registry lists them as `shared`, and the adjoint treats them as shared-scattered. On reflection the registry is right: in a face-based kernel, neighbouring faces read the same cell, so their adjoints would collide. `F` is private in both.
- Math functions used are `sqrt` and `abs`. Both have rows in `partials.md`. `sqrt` is only called on positive arguments over the test domain (ρ > 0, and the Roe sound-speed squared is always positive for an ideal gas). For `abs`, the only real kink is s2 = |ũ| at ũ = 0. The Harten switches at |λ| = δ are C¹, but they are source-level branches, so each side still needs a test point.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **Shape and R1:** the body is the TBR block, then the forward-sweep marker (lines 14–55), then the reverse-sweep marker (56–91). `s1`/`s3` are declared once and assigned once on each branch. Inputs are never assigned, and each `F[i]` is written once (lines 53–55).
- **R3 (mirror):** checked by reading each pair: 23↔85, 24↔84, … 45↔65 (same `b1`), 49↔63 (same `b2`), 53↔59, 54↔58, 55↔57, and the copies 17–22 ↔ 91–86 in reverse order. The text is identical and nothing extra appears in the reverse sweep. The scripted text-diff I tried was blocked (Bash needed approval and nobody could give it here), so this check was done by reading only.
- **R4:** `b1` and `b2` are computed from `.v` using the scalar `aad::abs`, which matches the forward's `aad::abs(l) >= delta`. They are not re-evaluated in the reverse sweep.
- **R7:** `T(roe_gamma - 1.0)` uses the same constant as the forward's `S(roe_gamma - 1.0)`, as a function-local `constexpr` scalar. That is allowed, and it keeps the primal result bitwise equal. Literals are written `T(2)`, `T(0.5)`.
- **R8:** every value copy uses `+` (`+aad::shared(q..)`, `l2 = +ut`). No bare `ad<T>` appears on any right-hand side.
- **R9:** no atomic, warp-intrinsic, sync or `#if` tokens. Every use of `qL`/`qR` (lines 17–22 and 86–91) is wrapped in `aad::shared(...)`, and `F` never is.
- **Signature:** `(ad<T>(&qL)[3], ad<T>(&qR)[3], ad<T>(&F)[3])`, matching DESIGN.md §4 in forward order.
- **ARGS line:** `qL shared-scattered; qR shared-scattered; F private` — in signature order and complete. There is no scalar return value.

**Test:**
- It includes `verify.hpp` and sets no tolerance of its own. I can't prove `verify.hpp` is unmodified, because this is not a git repo and there is nothing to diff against. It is consistent with the documented tolerances.
- The domain (ρ, p ∈ [0.1, 2], u ∈ [−1.5, 1.5]) respects the constraints.
- There are hand-chosen V1 points on both arms of `b1` (pts 1, 7 / 2, 3) and of `b2` (fix arm pt 4; the abs arm at most points), and on both sides of the ũ = 0 kink. The near-kink point has ũ ≈ 2.9e-3, which is well beyond 10h (a ±10h shift moves ũ by about 6e-5).
- V2/V3 points sit exactly on the kinks, which is fine for those checks.
- No aliasing case is needed because no indices are parameters.

**Tests (run by me):** build OK; `ctest -R adjoint_roe_flux -V`:
- V1 max rel err 4.67e-09 (16 points, 3 outputs)
- V2 max abs err 1.78e-15 (condition factor 1)
- V3 ok
- 774/774 assertions passed; `check_stale.py`: registry OK
- V4 not run: the only build tree has `AAD_CUDA=OFF`, so there are no `cuda_` tests. The shared leaves still need V4 once a device tree is configured.

**Findings:**
1. src/adjoint/roe_flux_adj.hpp:12 — format finding (does not by itself reject). The final TBR item `F[0], F[1], F[2] pure output slots written once and never read (§4 array parameters), no snapshot` names output arguments. They are not locals, and they are not in-place external state under R6, so there is no liveness or recording to state. The explanatory wording belongs in the file header, which already says it at lines 2–3. Fix: drop the item; the TBR line then ends at `w1, w2, w3 (stmts 32-34) live`.

**Summary for reviewer_notes:** Exact SSA mirror with recorded Harten-fix bools b1/b2 and qL/qR wrapped in aad::shared as the registry lists; V1 4.7e-9, V2 1.8e-15, V3 ok; one minor format note (drop the F item from the TBR line); V4 still pending a CUDA tree.