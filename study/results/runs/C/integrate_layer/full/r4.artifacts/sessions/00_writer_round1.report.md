## integrate_layer_adj

The adjoint is written, all its tests pass, and it is registered at `status = "review"`. The main caveat is that V1 does not run on two of the seven test cases (G and F), for a reason that sits in the forward function, not the adjoint (details under Judgement calls).

Files:
- Written: `/tmp/aad-study/C-integrate_layer-full-r4/src/adjoint/integrate_layer_adj.hpp`
- Written: `/tmp/aad-study/C-integrate_layer-full-r4/tests/adjoint/test_integrate_layer.cpp` (the test takes about 76 s)
- Changed: `/tmp/aad-study/C-integrate_layer-full-r4/adjoints.toml` (the `integrate_layer` entry: status `review`, `depends_on`, hash set by `--update`)

SSA:
- **Top-level loop state.** The loop-carried state at iteration i is the `ad<T>` deques `M[i], Y[i][k], H[i], R[i], GX[i], GM[i], GY[i][k], GR[i], D[i][k]`, starting from index 0 as `+m0, +y0[k], +h0, +rho0, +rho0`. `GM[0]` is `+m0` or `Mtot − m0` depending on `din`, and `D[0][k] = T(0)`.
- **Iteration i:**
  1. `GXd[i][0] = evolve_step(values…)`. Its output slots are `Md[i][0]` (tn), `Yd[i][0]` (y1) and `Dd[i][0]` (d1). The forward's copies `m = tn` etc. are propagated rather than written out.
  2. `acc` or `rt` is recorded. `hE[i] = T(hn[i])` on acceptance, or `T(H[i].v / T(2))` on a halving retry. The retry path copies the state into index i+1.
  3. `np[i]` is recorded (failure `pf`), then `Rd[i][0] = eos_density(…)`, then the entry copies `GMd/GYd/GRd[i][0]`.
  4. `pc` and `bd` are recorded. `Hd[i][0]` is `T(DM[i])` or `+hE[i]`.
  5. Halving step j (run while `bd`, count `nd[i]`):
     - `ha`: `Hd[i][j+1] = Hd[i][j] / T(2)` or `+Hd[i][j]`.
     - `rs` (restore) arm: `Mb, Yb, GXb` come from the grid point. Grid arm: a new `GMd, GYd, GRd[i][j+1]`.
     - `lo` records the fail test.
     - `RR, K1 = hydro_rhs`, then `fr`, `GXr`, `fk`.
     - `GXd[i][j+1] = rkf45_step → Y1, Ed, D1`, then `Dd[i][j+1]`, `fy`, `rj`, `ac`.
     - `Md[i][j+1] = Mb + Hd[i][j+1]` or `+Mb`, and `Yd[i][j+1]` correspondingly.
     - `npd` / `fe`, then `Rd[i][j+1] = eos_density(…)` or `+Rd[i][j]`.
  6. `df` is recorded. `cq` records whether a crossing step is taken; if so:
     - `CP, CT, CTT, C0` are plain `T`, set once per arm (`line1` recorded).
     - `MB0`, `HC`, `G0`, `GB[0] = +GRd`, then `RB, KB = hydro_rhs`, `fb`, `GB[1]`, and `GB[2] = rkf45_step → YE, EE, DE`.
     - `G1`, then `br` is recorded.
     - Chord: `SS[0]`, `SH[0]`, `GB[3] → YB[0], DB[0]`, `GS[0]`.
     - Newton loop, bounded at 8, count `nbn`: `SL`, `SS = min(max(…))`, `SH`, `GB[nb+4] → YB, DB`, `GS`. `size` is plain `T`.
     - `mF, yF, dF, rF` hold the crossing result, or copies of state `[i][nd]` when there is no crossing.
  7. Grid point: `ph`, `cn`, `PM`, `PP`, `PT` are plain. `GM[i+1]` is `+mF` or `Mtot − mF`; then `GY, GR, GX, M, Y, D, R, H[i+1]`.
- **Outputs:** `out` is `+M[n], +Y[n][k]`, or `T(NAN)` when `failed`. `ctl` is set from `.v`.
- **Reverse sweep:** the exact mirror, with `evolve_step_adj`, `hydro_rhs_adj`, `rkf45_step_adj` and `eos_density_adj` at the mirrored positions.

TBR:
- All loop state and step locals are stored per iteration or step in `std::deque` (host-only form, R5). The Newton locals use per-iteration fixed arrays of `NMAX + 1`.
- The counts `n`, `nd[i]` and `nbn[i]` are recorded once from `.v`, and every predicate is recorded once as a bool.
- Callee outputs are recomputed identically by their `_adj`.
- `pM/pP/pT`, `dm`, `size` and the cut constants are plain `T` (R7).
- No external state is updated, so there are no snapshots. The TBR/ARGS block is exactly two lines.

Args: m0: private, y0: private, h0: private, rho0: private, m_end: private, Mtot: private, out: private (`shared = []`)

Depends on: evolve_step, hydro_rhs, rkf45_step, rkf45_hnew (values only, as in the `evolve_step` precedent), eos_density

Tests: V1 max rel err 6.5e-8 (A), 7.9e-7 (B), 8.2e-8 (C), 3.2e-8 (E), 1.3e-11 (D) | V2 max abs err ≤ 1.4e-14, condition factor 1, on all 7 cases (A 1.6e-15, B 2.2e-15, G 2.9e-15, C 9.2e-16, E 2.2e-15, F 1.4e-14, D 2.2e-16) | V3 ok on all 7

Status: review

Judgement calls:
1. **G and F run V2/V3 only; V1 skips them.** When V1 fails there, the difference is between the forward's own tangent and finite differences. The adjoint matches the tangent to about 1e-15 in every case. At B's centre, the `double` tangent differs from the `dual<long double>` tangent and from central differences (in both `double` and `long double`, which agree with each other) by −2.2e-5 at tol 1e-11 and −1.6e-4 at 1e-12.
   - **Cause (a finding for the forward, not something I can fix here):** the crossing step is at most ME·ode_tol long, so g0 − g1 across it is tiny next to terms of size about 1e4. The chord s = g0/(g0 − g1) is exact in value, but the derivative of the switch position loses about ulp(size)/|g0 − g1| relative accuracy. V1's rounding allowance `r_i` cannot detect this.
   - **Why no tolerance works for G and F:** looser tolerances instead expose step-sequence noise (for example, `h0` finite differences up to 2e-5 at 1e-10). G, whose adiabat runs nearly parallel to the melting line, and F stayed at or above V1's resolution at every tolerance I tried. F's best was 1.05e-6 against the 1e-6 bound, at 3e-11.
   - **Coverage effect:** the only branch that loses V1 coverage is `line1 = true`, which selects plain constants.
2. **Per-case `ode_tol`:** B runs at 1e-10 and the others at 1e-11, chosen between the two effects above. Both the choice and the measurements behind it are written in the test header.
3. **Constant step lengths are held as `ad<T>`:** `T(hn)`, `T(dm)` and `/ T(2)` are constants but stored as `ad<T>`, because the callee adjoints take `ad<T>&` for the step length. This follows the `evolve_step_adj` precedent.
4. **Copy propagation:** the forward's copies `m = tn; y = y1; dydt = d1` and `t0 = m` are folded into SSA locals instead of being written as `+x` statements.
5. **Not covered:** the failure exits (all outputs NaN), the pressure stop, a crossing step whose ends don't bracket the boundary, and a phase change with dm ≤ hmax.

`check_stale.py` reports no stale entries. `shot_residual`, which depends on this function, is still `PENDING`. Nothing was committed.