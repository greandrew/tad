# Decisions log

Append-only. One line per decision: date, what, why, alternative rejected.

- 2026-09-22 — Mode on assignment proxy not storage — one storage type for kernels; sweeps are textual mirrors — rejected `ad<T,Mode>` on storage (needs views/reinterpret between modes).
- 2026-09-22 — Reverse assignment leaves `.v` untouched — aliasing errors surface in V2 instead of being masked — rejected "recompute value in reverse".
- 2026-09-22 — Eager node values — O(n) propagate, register-resident on device — rejected lazy `value()` (recomputes subtrees per partial).
- 2026-09-22 — Adjoints recompute their own forward sweep — no caller-side state, composable — rejected caller-managed checkpoints (v0.x scope).
- 2026-09-22 — Verification is V1 FD + V2 dot-product + V3 contract, all mandatory — V2 catches TBR errors V1 misses.
- 2026-09-22 — Registry state machine `pending → review → verified | failed`, `stale` derived by tooling — reviewer stays read-only, main agent transcribes the verdict — rejected reviewer editing adjoints.toml (no scoped Edit tool) and writer self-marking `verified`.
- 2026-09-22 — Identity node `+x` and rule R8 (never copy an `ad<T>` object in an adjoint body) — trivially-copyable `ad<T>` copies `.a`, so naive snapshots/loop-init double-count the seed — rejected value-only copy assignment (loses trivial copyability, needed for SoA device arrays).
- 2026-09-22 — Device accumulation policy lives on the leaf access (`aad::shared`, atomicAdd under `__CUDA_ARCH__`), rule R9 keeps atomics/warp intrinsics out of adjoint bodies; uniform parameters reduced by the kernel wrapper — keeps R3 textual mirroring and host/device-identical adjoints — rejected `ad<T,Policy>` storage tags and in-body warp shuffles (unsafe under R4 divergence).
- 2026-09-22 — OPEN: forward-signature conventions for multi-output and array/in-out parameters (decide with the first Session 4 function); warp-level vs block-level reduction for uniform parameters and a single-writer fallback for `shared()` (decide in Session 3 with measurements).
- 2026-09-23 — Phase-1 operators return `lin<T,N>` (value + leaf/partial/shared entries) instead of `ad<T>` temporaries — an `ad<T>` temporary cannot propagate into leaves, so `adj(y) = x1*x2` would be impossible; `ad.hpp` constrains the RHS on `IsExpr` so Session 2 swaps `ops.hpp` only — rejected returning `ad<T>`; rejected building the §6 CRTP nodes early.
- 2026-09-23 — V3 doubling tolerance `1e-14·max(1,|x̄|)` replaces "exact" — the second call accumulates onto a nonzero sum and ≥ 2 contributions per leaf round differently (~5 % of points) — rejected zeroing inputs before the second call (would no longer test accumulation).
