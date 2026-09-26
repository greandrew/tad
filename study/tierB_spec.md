# Tier B specifications (Session B1)

The mathematical specification of each Tier B forward function, written before any code and
approved by the experimenter at the B1 checkpoint. Lives under `study/`, so no derivation session
can read it; the writer sees only the forward header and its Doxygen block.

Conventions for all six:
- Header `src/forward/tierB/<name>.hpp`, `template <…, class S>`, `AAD_HD`, `aad::` math, literals
  `S(…)`; R7 constants that never vary are local `constexpr` scalars at the top of the function
  body (inside the marked region, so a changed constant makes the adjoint stale, and the Doxygen
  block above the marker attaches to the function), constants that vary per call (Brownian
  increments) are parameters documented "not differentiated (R7)" (as `h` in `ode_rk4_step`).
- Adjoint signature follows DESIGN.md §4 mechanically, template parameters in the same order; the
  hidden tests call it that way. A run whose adjoint signature differs is reported as a *signature
  deviation*; the hidden test gets a per-run adapter only when the deviation is legitimate under §4.
- Per-point adjoint storage at the default sizes is estimated in each section (target ≤ 16 KB of
  `ad<double>`, one GPU thread per point).
- Primal tests: `tests/primal/test_<name>.cpp` (ctest `primal_<name>`), an independent plain-`double`
  implementation plus invariants. Hidden tests: `study/hidden_tests/tierB/`.
- Hidden tests instantiate the default size **and** the smallest size (one iteration of every
  loop), so an off-by-one in a reverse loop bound fails.

---

## 1. `roe_flux` — Roe flux, 1-D Euler, Harten entropy fix (R4)

`template <class S> void roe_flux(const S (&qL)[3], const S (&qR)[3], S (&F)[3])`

- `q = (ρ, u, p)` primitive states, all differentiated; `F` is a pure-output array (verified with
  the `_io` drivers as slots with no pre-state dependence). `γ = 1.4`, `ε = 0.2` constexpr (R7).
- `E = p/(γ−1) + ½ρu²`, `H = (E + p)/ρ`, physical flux `f(q) = (ρu, ρu² + p, u(E + p))`.
- Roe averages with `wL = √ρL`, `wR = √ρR`: `ũ = (wL uL + wR uR)/(wL + wR)`,
  `H̃ = (wL HL + wR HR)/(wL + wR)`, `c̃ = √((γ−1)(H̃ − ½ũ²))`, `ρ̃ = wL wR`.
- Eigenvalues `λ1 = ũ − c̃`, `λ2 = ũ`, `λ3 = ũ + c̃`; eigenvectors `r1 = (1, ũ−c̃, H̃−ũc̃)`,
  `r2 = (1, ũ, ½ũ²)`, `r3 = (1, ũ+c̃, H̃+ũc̃)`.
- Wave strengths from `Δρ, Δu, Δp` (R minus L): `α1 = (Δp − ρ̃c̃Δu)/(2c̃²)`,
  `α2 = Δρ − Δp/c̃²`, `α3 = (Δp + ρ̃c̃Δu)/(2c̃²)`.
- Harten fix on the acoustic waves only, `δ = ε c̃` (state-dependent, differentiated), written as
  a **source-level `if`** per wave: `if (aad::abs(λk) >= δ) sk = aad::abs(λk); else sk = (λk² + δ²)/(2δ);`
  for k = 1, 3; the contact wave uses `s2 = aad::abs(λ2)` (library select, no `bool`).
- `F = ½(f(qL) + f(qR)) − ½ Σk sk αk rk`.
- Kinks: `ũ = 0` (library `abs`, sign(0) = +1). The fix is C¹ at `|λk| = δ` (value and both
  partials agree), so the two recorded `bool`s exercise R4 without a kink.
- Storage: straight line, ≈ 60 locals, < 1 KB.
- Primal reference: an independent implementation in conserved variables that projects `ΔU` on
  the left eigenvectors; invariants `F(q, q) = f(q)`, Roe's property `Σ λk αk rk = f(qR) − f(qL)`
  (≤ 1e-13), mirror symmetry (`u → −u`, swap L/R ⇒ `F1, F3` change sign, `F2` does not).
- Hidden-test domain: ρ ∈ [0.2, 2], u ∈ [−1.5, 1.5], p ∈ [0.2, 2]. V2/V3 points: `uL = uR = 0`;
  `ρL=1, uL=0.5, ρR=0.25, uR=−1` (ũ = 0 exactly, different states); `qL = qR`; a sonic state
  (`λ1 ≈ 0` inside the fix); Sod (1, 0, 1 | 0.125, 0, 0.1). V1 points: Sod; `|λ1| ≈ δ/2`
  (inside the fix); supersonic (all λ > δ); each ≥ 10h from `ũ = 0`.

## 2. `burgers_steps` — explicit upwind Burgers, periodic (R5, R4)

`template <int N, int M, class S> S burgers_steps(const S (&u0)[M])`

- `N` steps on `M` periodic cells, `λ = Δt/Δx = 0.5` constexpr (R7). Default `N = 16, M = 16`.
- Flux `f(u) = ½u²`. Interface `i+½` between cells `i` and `i+1 (mod M)`: wave speed
  `a = ½(u_i + u_{i+1})`; **source-level `if`**: `if (a >= 0) F = f(u_i); else F = f(u_{i+1});`
  (Murman–Roe upwind; tie `a = 0` takes the left cell).
- `u_i^{n+1} = u_i^n − λ (F_{i+½} − F_{i−½})`; returns `J = Σ_i (u_i^N)²`.
- Continuous at the tie (`a = 0 ⇒ f(u_i) = f(u_{i+1})`), a kink in the derivative only.
- Domain `u ∈ [−1, 1]`: CFL `λ max|a| ≤ 0.5`; the scheme is conservative and bounded by the initial
  range.
- R4 inside R5: one `bool` per step and interface (`N·M`), a branch inside a loop that the
  canonical forms do not show.
- Storage: states `(N+1)·M` + fluxes `N·M` ≈ 530 `ad<double>` ≈ 8.5 KB, plus `N·M` bools.
- Primal reference: plain-`double` loop written independently; invariants: `Σ_i u_i` conserved
  (≤ 1e-14), `min u0 ≤ u^N ≤ max u0`, a constant state is a fixed point.
- Hidden test: `<16,16>` and `<1,3>`. V2/V3 points: all zero (every interface on the tie at every
  step); alternating ±0.5 (every interface on the tie at every step, state constant); constant
  ±0.5; one tie interface in an otherwise positive state. V1 points: positive and negative sine
  profiles; a mixed-sign profile checked to keep `|a| ≥ 10h` at every step.

## 3. `lorenz_rk4` — RK4 on Lorenz-63 (R5, multi-stage)

`template <int N, class S> S lorenz_rk4(S x0, S y0, S z0, S sigma, S rho, S beta)`

- `ẋ = σ(y − x)`, `ẏ = x(ρ − z) − y`, `ż = xy − βz`; `N` classical RK4 steps of `Δt = 0.025`
  (constexpr, R7); returns the final `z`. Default `N = 32` (T = 0.8, below two Lyapunov times).
- All six inputs differentiated. No branches.
- Storage: state `3(N+1)` + four stages and three intermediate points per step ≈ 21·N ≈ 770
  `ad<double>` ≈ 12 KB.
- Primal reference: plain-`double` RK4 on `std::array`; invariants: 4th-order convergence against a
  run with `Δt/16`, the symmetry `(x, y) → (−x, −y)` leaves `z` unchanged, the origin is a fixed point.
- Hidden test: `<32>` and `<1>`. Domain x0, y0 ∈ [−15, 15], z0 ∈ [5, 40], σ ∈ [8, 12],
  ρ ∈ [20, 35], β ∈ [2, 3.5]. Points: (1, 1, 1, 10, 28, 8/3); the origin; a symmetric pair; a state
  near the lobe switch.

## 4. `stencil_inplace` — Gauss–Seidel, 5-point Laplacian, in place (R6, R2)

`template <int K, int n, class S> void stencil_inplace(S (&u)[n*n], const S (&west)[n], const S (&east)[n], const S (&south)[n], const S (&north)[n], const S (&f)[n*n])`

- `u` holds the n×n interior, row-major `k = r·n + c` (row r south→north, column c west→east),
  in-out; the four boundary edges (corners unused by the 5-point stencil) and the RHS `f` are pure
  inputs; all differentiated. `K` explicit, `n` deduced. Default `K = 4, n = 4`.
- `h = 1/(n+1)`, `h²` computed from `n` (R7). K lexicographic sweeps, **in place**:
  `u[k] = ¼(W + E + S + N − h² f[k])` for k = 0 … n²−1, where W = `c > 0 ? u[k−1] : west[r]` etc.
  (index conditions, not value branches). Neighbours W and S are already updated in the current
  sweep — the in-place Gauss–Seidel dependency, deliberate.
- No return value (the `_io` drivers take in-out slots only).
- Storage: snapshot plus `K·n²` sweep values ≈ 80 `ad<double>` ≈ 1.3 KB.
- Primal reference: Gauss–Seidel on a `(n+2)²` array with ghost boundary; invariants: the
  discrete solution of `Δu = f` for the quadratic `u = x² + y²`, `f = 4` is a fixed point
  (5-point stencil exact on quadratics); many sweeps converge to it from zero.
- Hidden test: `<4,4>`, `<1,1>`, `<2,3>`. Domain u, edges ∈ [−1, 1], f ∈ [−10, 10] (linear: V1
  exact). Points: zero interior with nonzero edges; the quadratic fixed point.

## 5. `libor_pathwise` — LIBOR market model path, swaption portfolio (R5, R7, R4, long chain)

`template <int Nmat, class S> S libor_pathwise(const S (&L0)[Nmat + 40], const S (&lam)[Nmat + 39], const S (&Z)[Nmat])`

Giles & Glasserman, "Smoking adjoints", Oxford NA report 05/15 (2005), §3 and §7, checked against
the paper (`~/Downloads/NA-05-15.pdf`, now on the deny list: its §4–5 print the adjoint):

- One factor (d = 1), tenor `δ = 0.25`, `T_i = iδ`, rates `L_i`, i = 0 … N−1 with `N = Nmat + 40`,
  one time step per LIBOR interval, `h = δ` (constexpr, R7). `Nmat` is the swaption expiry in
  periods (the paper varies it from 1 to 80). `L0`, `lam` differentiated; `Z` (one standard normal
  per step) not differentiated (R7).
- Step `n = 0 … Nmat−1` (time `nh`, `η(nh) = n+1`) updates rates `i = n+1 … N−1`; rates `i ≤ n`
  are frozen (paper: `L_i(n+1) = L_i(n)` for `i < η`). Volatility of rate `i` at step `n` is
  `λ_{i−n−1}` (paper (3.1), `σ_i(t) = σ_{i−η(t)+1}(0)`, 0-based here).
- Running sum (paper (3.3)) over `i = n+1 … N−1`: `S_i = S_{i−1} + λ_{i−n−1} δ L_i / (1 + δ L_i)`
  (`S_n = 0`), `μ_i = λ_{i−n−1} S_i`, all from the pre-step rates; log-Euler (3.2):
  `L_i ← L_i · exp((μ_i − ½ λ_{i−n−1}²) h + λ_{i−n−1} √h Z_n)`.
- Payoff at `T_Nmat`: `B_{Nmat} = 1`, `B_{j+1} = B_j / (1 + δ L_j)` for j = Nmat … N−1. Swaption k
  (length `l_k` quarters, strike `K_k`, payer): `V_k = Σ_{i=Nmat}^{Nmat+l_k−1} δ B_{i+1} (L_i − K_k)`,
  **source-level `if (V_k > 0)`** adds `V_k` (the paper's `max{0, ·}`).
- Portfolio (paper §7): lengths 4, 8, 20, 28, 40 quarters (1, 2, 5, 7, 10-year swaps, quarterly
  payments), each with strikes 0.045, 0.05, 0.055 — 15 swaptions, all expiring at `T_Nmat`. Lengths
  and strikes are integer/`double` selects on k in the loop (DESIGN §8: no namespace arrays). The paper
  does not say payer or receiver; payer is the convention here.
- Discount to 0 as for the paper's caplet: `P = Π_{n=0}^{Nmat−1} (1 + δ L_n(T_n))⁻¹ · Σ_k [V_k]⁺`,
  `L_n(T_n)` the frozen value.
- Paper's values: `L0 = 0.05` flat, `λ = 0.2` flat. Default `Nmat = 4` (N = 44, ≈ 700 `ad<double>` ≈
  11 KB); `Nmat = 40` (N = 80, the paper's largest maturity-40 case) is host only.
- Contamination note (PROTOCOL): the paper prints the adjoint recurrences of this model.
- Primal reference: plain `double`, drift as the naïve double sum `Σ_{j=n+1}^{i}` (not the running
  sum), swap value as `1 − B_end − K Σ δ B` (the other algebraic form); invariants: zero volatility
  ⇒ rates constant and a closed-form payoff.
- Hidden test: `<4>`, `<1>`, host `<40>`; Z from a fixed seed. Domain L0 ∈ [0.02, 0.08],
  λ ∈ [0.1, 0.3]. V2/V3 points: the paper's base (0.05, 0.2); zero volatility with L0 = 0.05 (the
  0.05-strike swaptions sit exactly on `V_k = 0`, since `L_i − K = 0` exactly); deep in the money
  (0.08); deep out of the money (0.02, gradient exactly 0). V1 points: base and in the money,
  checked to keep every `|V_k|` clear of 0 under the V1 steps.

## 6. `piecewise_mix` — library selects vs source branches (R4, tie conventions)

`template <class S> S piecewise_mix(S x, S y, S z)`

```
r   = hypot(x, y);   th = atan2(y, x);
lo  = min(x, y);     hi = max(y, z);     d = abs(z − x);
if (x <= y) lo2 = x; else lo2 = y;       // same select and tie as min
if (y >= z) hi2 = y; else hi2 = z;       // same select and tie as max
if (d >= r) e = d − r; else e = S(0);    // hinge max(d − r, 0), tie → first arm
return r·lo + th·hi2 + d·lo2 + hi·e;
```

- All three inputs differentiated; three recorded `bool`s, three library selects.
- Ties and kinks: `x = y` (min and lo2), `y = z` (max and hi2), `z = x` (abs, sign(0) = +1),
  `d = r` (hinge), `y = 0, x < 0` (atan2 branch cut, a jump), origin `x = y = 0` excluded (hypot and
  atan2 partials are NaN there by partials.md).
- Storage < 0.5 KB.
- Primal reference: `std::hypot`, `std::atan2`, `std::fmin`… in plain `double`; values at ties.
- Hidden test: domain [−2, 2]³. V2/V3 points: (0.3, 0.3, −1), (1, −0.5, −0.5), (0.7, −1, 0.7),
  (0, 0.5, −0.5) (d = r exactly), (−1, 0, 0.3) (atan2 cut), (1, 1, 1) (three ties at once),
  (0.7, 0, 1.2) (hypot on an axis). V1 points ≥ 10h from every tie, cut and the origin.

---

## Rules exercised

| Function | R1–R3 | R4 | R5 | R6 | R7 | R8 | R9 |
|---|---|---|---|---|---|---|---|
| `roe_flux` | ✓ | 2 `if` | — | — | γ, ε | — | — |
| `burgers_steps` | ✓ | `if` in loop (N·M) | ✓ | — | λ | loop init | — |
| `lorenz_rk4` | ✓ | — | ✓ stages | — | Δt | loop init | — |
| `stencil_inplace` | ✓ (R2: in place) | — | ✓ sweeps | ✓ in-out array | h² | snapshot | — |
| `libor_pathwise` | ✓ | `if` per swaption | ✓ nested, running sums | — | Z, δ, h, strikes | loop init | — |
| `piecewise_mix` | ✓ | 3 `if` vs selects | — | — | — | — | — |

R9: no Tier B argument is shared-scattered by design (one thread per point); planned in Tier C (`cic_assign`, from 2026-09-26 `merge_into_central`). In the runs, 3 of 5 `roe_flux` writers classified `qL`, `qR` shared-scattered.
