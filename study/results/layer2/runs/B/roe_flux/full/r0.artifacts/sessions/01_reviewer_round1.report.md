## Review: roe_flux_adj — APPROVE

The adjoint of `roe_flux` passes all three tests I ran and breaks none of rules R1–R9. The only issue is one minor, non-blocking format point in the `// TBR:` comment line.

**Independent SSA/TBR agree:** yes, with one difference. I had classified `qL` and `qR` as private. The registry lists them as `shared`, and the adjoint's ARGS line says shared-scattered, which is right: in a finite-volume sweep each cell state is read by the interfaces on both sides, so two threads add into its adjoint. Everything else matches my step-1 analysis:
- It is 35 straight-line SSA statements with two recorded branch bools, `b1` and `b3`.
- Every local is still needed on the reverse sweep. No loops, no per-iteration storage, and no snapshots.
- `F[3]` is three output slots that are written but never read.
- The math functions are `sqrt` and `abs`, both in `partials.md`. `sqrt` stays finite because ρ>0 and c̃²>0 on the domain. `abs` has a kink at ut=0 (contact wave), and each Harten switch at |λ|=δ is a branch point where the flux is C¹.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 ok · R7 ok · R8 ok · R9 ok
- **R1:** `s1` and `s3` are declared first, then assigned once in each arm. Their `.a` starts at 0 because `ad.hpp:25` has `T a{}`. Inputs are never assigned and each `F[k]` is written once.
- **R3:** I compared lines 59–95 against 17–57 line by line. The expression text is identical, the order is exactly reversed, and the recorded `b3`/`b1` are reused.
- **R4:** `b1` and `b3` are computed once from `.v` at lines 44 and 48 and never re-evaluated.
- **R6:** `F` never appears on a right-hand side, and `qL`/`qR` are never written.
- **R7:** constants are written as `T(...)`, and the `constexpr` constants mirror the forward.
- **R8:** grep for bare copies found nothing, and `l2 = +ut` is written correctly as a value copy.
- **R9:** grep found no atomics, warp intrinsics or `#if`. Every use of `qL`/`qR` goes through `aad::shared(...)` (lines 17–22 and 90–95), and `F` is not wrapped.

The signature `(ad<T>(&qL)[3], ad<T>(&qR)[3], ad<T>(&F)[3])` follows DESIGN.md §4 and carries `AAD_HD`, matching the forward. The body is exactly the TBR block, then the forward sweep, then the reverse sweep. The ARGS line is in signature order and lists `F private`.

**Tests (run by me):** I rebuilt the target `adjoint_roe_flux` and ran it with ctest.
- **V1:** max relative error 8.82e-09 over 19 points and 3 outputs.
- **V2:** max absolute error 1.78e-15.
- **V3:** ok.
- Overall 893/893 assertions passed.

The test declares no tolerance of its own. Its hand-picked points cover both arms of both Harten edges (±2e-3 away), deep in the fix region for waves 1 and 3, and both sides of the contact kink at ut=±1e-3, about 110h. It also puts points exactly on the kinks, but only in the V2/V3 set, which is correct. The indices are fixed, so no aliasing case is needed.

I couldn't confirm that `tests/adjoint/verify.hpp` is unmodified. My command to look for a reference hash was denied, so I kept Bash to building and running tests.

**Findings:**
1. `src/adjoint/roe_flux_adj.hpp:12` — format finding in the `// TBR:` line (non-blocking). The final item, "F[0], F[1], F[2] pure output slots written once and never read (§4 array parameters), no snapshot", names output arguments. The TBR line should list only locals and external state, and this item also adds prose. Pure output slots need no liveness or snapshot entry. **Fix:** drop that item. Optionally, trim the extra commentary inside the `b1`/`b3` items to "b1 (stmt 27) recorded (R4)".

**Summary for reviewer_notes:** Exact mirror of the forward with recorded Harten bools `b1`/`b3` and `qL`/`qR` wrapped in `aad::shared` as the registry requires; V1 8.8e-9, V2 1.8e-15, V3 ok, with test points on both arms of both Harten edges and at the contact kink ut=±1e-3; minor TBR format point: the `F` item should be dropped.