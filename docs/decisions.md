# Decisions log

Append-only. One line per decision: date, what, why, alternative rejected.

- 2026-09-22 — Mode on assignment proxy not storage — one storage type for kernels; sweeps are textual mirrors — rejected `ad<T,Mode>` on storage (needs views/reinterpret between modes).
- 2026-09-22 — Reverse assignment leaves `.v` untouched — aliasing errors surface in V2 instead of being masked — rejected "recompute value in reverse".
- 2026-09-22 — Eager node values — O(n) propagate, register-resident on device — rejected lazy `value()` (recomputes subtrees per partial).
- 2026-09-22 — Adjoints recompute their own forward sweep — no caller-side state, composable — rejected caller-managed checkpoints (v0.x scope).
- 2026-09-22 — Verification is V1 FD + V2 dot-product + V3 contract, all mandatory — V2 catches TBR errors V1 misses.
