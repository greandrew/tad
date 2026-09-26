<!-- Repository assessment of MAGRATHEA at 4c560f36 (2026-09-26), by an experimenter-side agent; scratch paths refer to that session's working files, not kept. Lives under study/, stripped from every snapshot. -->

# MAGRATHEA — experimenter's repository assessment for the AD study

Clone: `~/Downloads/Magrathea` at `4c560f36d2734f6b63ae5118d4074e0c255b59f0` (2026-09-15, "Paper update editorial
changes"), not modified. Everything built and run is in this scratch directory:

- `orig/` — clean clone, built with the repo Makefile (`g++ 13.4 -std=c++0x -O3`, GSL 2.7.1).
- `instr/` — instrumented copy (counters in `src/instr.h`; diff in `instrumentation.patch`, whole-file because Python
  normalised the CRLF files); `INSTR_STAGE=1` prints per-stage counts.
- `cfg/` — run configs; `fdscan*.sh` + `fdscan_*.txt` — finite-difference scans; `mcmc_L{2,3}_stage.log` — Mode 8 logs;
  `loc.txt` — function LOC table; `rice2025.pdf/.txt` — Rice et al. 2025 (arXiv 2504.16201).

Timings were taken while another benchmark batch ran on the machine (load average ≈ 3 on 24 cores). Treat them as ±10 %.

---

## 1. Call path from parameters to planet radius and to the Mode 8 log-likelihood

### 1a. Mode 0, default Earth-like two-layer planet (`run/mode0.cfg`: 0.325 M⊕ core, 0.675 M⊕ mantle, 300 K surface, P_surface = 1e5 µbar = 100 mbar)

```
main                                     src/main.cpp:180
 ├─ parse cfg → globals rho_eps_rel … fit_eps_rel, verbose, P_surface   main.cpp:12-25, 239-249
 ├─ Comp = {core, mant, water, atm} (global PhaseDgm objects)            main.cpp:358, phase.cpp:669-680
 └─ fitting_method(Comp, Mcomp, Tgap, ave_rho, P0, iso=false)            main.cpp:405 → hydro.cpp:1731
     ├─ Mfit = 0.2·Mtot, moved off layer boundaries                       hydro.cpp:1743-1766
     ├─ Rloop(...)  ── ROUND 1: 1-D Brent on Rp                           hydro.cpp:1774 → 1539
     │   ├─ Rp guess = cbrt(3 Σ M_i/ρ̄_i / 4π); bracket [0.8,1.2]·Rp      1553-1566
     │   ├─ gsl_root_fsolver_set(brent) / _iterate / test_interval        1577, 1660, 1677
     │   │    └─ R_hydro(Rp)                                              1482
     │   │         └─ hydro::hydro(Rp, …, ode_eps_rel0, P0, iso) outside-in shot   1498 → 160
     │   │              ├─ PhaseDgm::find_phase(P,T)                      phase.cpp:69
     │   │              │    └─ find_phase_Si_default / find_phase_Fe_default  phase.cpp:309 / 252
     │   │              ├─ EOS::density(P,T,guess)  (Newton)              EOS.cpp:1051 (branch 1221-1302)
     │   │              ├─ gsl_odeiv2_evolve_apply (RKF45, control_y)      hydro.cpp:292 (setup 237-241)
     │   │              │    └─ derivs_m2 (dr, dP, dT / d(Mtot−m))         hydro.cpp:57
     │   │              │         ├─ EOS::density                          EOS.cpp:1051
     │   │              │         └─ EOS::dTdm                             EOS.cpp:1708
     │   │              │              ├─ EOS::dTdV_S → EOS::gamma          1619 → 1461
     │   │              │              ├─ EOS::pPprho_T (gsl_deriv_central) 1680 → P_T 1658 → Press
     │   │              │              └─ EOS::pPpT_rho (gsl_deriv_central) 1693 → P_rho 1669 → Press
     │   │              ├─ phase change → step-halving refinement,         hydro.cpp:358-427
     │   │              │    gsl_odeiv2_evolve_apply_fixed_step            413
     │   │              └─ layer loop i = n_Comp-1 … 0, Tgap added         247-466
     │   └─ final outside-in shot at R_hi → Pc = P(0)·sqrt(1+r0/Rp), Tc = T(0)   1690-1694
     ├─ gsl_multiroot_fsolver_hybrids on x = (Rp, Pc, Tc) ── ROUND 2      1792, set 1806, iterate 1824, test 1851
     │    └─ fitting_error(x)                                             1699
     │         └─ hydro::hydro(Rp,Pc,Tc, …, Mfit, ode_eps_rel1, …) two-sided shot   1718 → 659
     │              ├─ centre ball: M1 = min(1e14 g, 0.9 M_core), Taylor P, 733-747
     │              │    EOS::density(P1,T1,ρ,P2,T2) → EOS::dTdP_S    EOS.cpp:1854 → 1757
     │              ├─ inside-out RKF45 to Mfit: derivs_m3              hydro.cpp:823 → 109
     │              ├─ outside-in RKF45 from Rp to Mfit: derivs_m2      1129 → 57
     │              └─ returns Ri,Pi,Ti / Ro,Po,To (with extrapolation fixes 1009-1023, 1306-1320)
     │         F = ((Ri−Ro)/(Ri+Ro), (Pi−Po)/(Pi+Po), (Ti−To)/(Ti+To))  1723-1725
     └─ return params.model  (the model of the LAST fitting_error call)   1874
 planet->getRs().back()  = rb.back()/RE = the Rp component of the last trial x   hydro.cpp:1434-1443
```

EOS kernel reached from `Press` (EOS.cpp:1525): `Vinet` 872 (Fe hcp Smith, Brg Oganov), `BM3` 839 (Fo, Wds, Rwd
Dorogokupets), `Keane` 903 (PPv Sakai) + `Pth` 963 → `DebyeT` 936 + `gsl_sf_debye_3` ×2 (all these phases are
`thermal_type` 6 = Debye with Θ0; Fe liquid is type 7, Si liquid Wolf is RTpress type 8 — both on the phase diagram but not
reached at 300 K surface / ≈610 K centre). Newton residual `P_EOS` 1376, derivative `dP_EOS` 1394 = `gsl_deriv_central`.

**Key structural fact:** the returned radius is simply x₀ of the converged 3-vector root of the fitting residual F(x; M_comp) = 0
(`rb.back()` of the two-sided model is the trial `Rp`, EOS/hydro.cpp:1027, 1323-1328). Round 1 only supplies the initial guess.

### 1b. Mode 8 (`src/compfind.cpp`)

```
main.cpp:533 mcmcsample 332 → metropolis_hastings 384 (per chain, `steps` proposals)
   → log_likelihood(Comp, priors, Tgap, ave_rho, P0, iso, Mass, fCore, fMantle, fWater)  493 (called 455, 473)
        MC=fCore·M, MM=fMantle·M, MW=fWater·M, MG=M−(MC+MM+MW) (→0 if <1e-14)          498-503
        fitting_method(Comp, {MC,MM,MW,MG}, …)  (the path of 1a)                           504
        Rs = getRs(); lnL = −½[((M−M_obs)/σ_M)² + ((R−R_obs)/σ_R)²]                        509-515
```
num_layers 2: fMantle = 1−fCore, fWater = 0 (hydrosphere and atmosphere massless → skipped by `M_Comp[i]*ME<1` tests,
hydro.cpp:190, 446, 692, 982, 1034, 1283). num_layers 3: fWater = 1−fCore−fMantle.

### 1c. Three-layer (core/mantle/hydrosphere, no atmosphere)
Same call graph; the hydrosphere layer adds `find_phase_water_default` (phase.cpp:406-535, 25 branch regions) and, depending
on phase: SeaFreeze/IAPWS/Brown **2-D tabulated** EOS (`thermal_type 10`, EOS.cpp:1069-1108 density via
`gsl_spline2d_eval_e` bilinear; adiabat dT/dP from a second table, `dTdP_S` 1778-1813, used in derivs_m2:88 / derivs_m3:139);
Ice VII Bezacier (BM3 + thermal-expansion type 9, `dTdm` 1729-1738, `alpha` 1497, `cp` 1485); Ice VII Fei, Ice X Grande
(Vinet, isothermal); Mazevet supercritical water (`density_extern` = `H2OSC` EOSlist.cpp:1152 → `density_solver` EOS.cpp:1970,
and `dTdP_S_H2OSC` via `modify_dTdP`, main.cpp:231) only above 1280 K — not reached in any run here.
`water_legacy` (phase.cpp:540-626; the Huang+22 / Rice+25 hydrosphere) is fully analytic: Water (Valencia, BM3,
isothermal), Ice Ih (BM3, isothermal), Ice VI/VII Bezacier (type 9), Ice X Grande (Vinet), and `Ice_Dummy` for II/III/V.

---

## 2. Source files and LOC

Total file sizes (lines): hydro.cpp 2091, EOS.cpp 2047, EOSlist.cpp 1390, phase.cpp 764, main.cpp 655, compfind.cpp 518,
EOSmodify.cpp 295, EOS.h 192, parser.cpp 121, phase.h 85, hydro.h 84, define.h 82, parser.h 79, compfind.h 57,
EOSmodify.h 43, EOSlist.h 27 — **8530 total**. EOSmodify.cpp and most of compfind.cpp (modes 3, 4) are off-path; parser.cpp
and main.cpp only configure.

Files the Stage A path needs: `define.h` (constants), `hydro.{h,cpp}`, `EOS.{h,cpp}`, `phase.{h,cpp}`, `EOSlist.cpp`
(only the parameter arrays of the 6–9 phases used), `compfind.cpp::log_likelihood` for Mode 8.

Active-path functions (non-blank, non-comment lines; second number excludes `cout`/`verbose`/cleanup/`free`/lone-brace lines):

| function | file:lines | LOC | core |
|---|---|---|---|
| derivs_m2 / derivs_m3 | hydro.cpp:57-107 / 109-158 | 42 / 41 | 24 / 23 |
| hydro::hydro outside-in | hydro.cpp:160-472 | 264 | 130 |
| hydro::hydro two-sided | hydro.cpp:659-1339 | 579 | 284 |
| R_hydro | 1482-1525 | 36 | 24 |
| Rloop | 1539-1697 | 131 | 71 |
| fitting_error | 1699-1728 | 23 | 21 |
| fitting_method | 1731-1916 | 160 | 85 |
| getRs | 1434-1454 | 20 | 11 |
| PhaseDgm::find_phase, find_phase_Fe_default, find_phase_Si_default | phase.cpp:69-109, 252-271, 309-329 | 39+17+20 | 56 |
| EOS::BM3, Vinet, Keane | EOS.cpp:839-918 | 13+11+12 | 21 |
| DebyeT, Pth | 936-1003 | 19+27 | 36 |
| EOS::density(P,T,guess) (preamble + Newton branch) | 1051-1068, 1221-1303 | 78 | 47 |
| P_EOS/dP_EOS/PdP_EOS | 1376-1409 | 28 | 18 |
| gamma, Press, dTdV_S | 1461-1483, 1525-1567, 1619-1656 | 18+38+31 | 62 |
| P_T, P_rho, pPprho_T, pPpT_rho | 1658-1705 | 34 | 26 |
| dTdm, dTdP_S, density(P1,T1,ρ,P2,T2) | 1708-1755, 1757-1819, 1854-1932 | 42+59+64 | 95 |
| log_likelihood | compfind.cpp:493-518 | 22 | 19 |
| **Stage A total** | | **1868** | **1053** |

The 1053 "core" lines contain heavy duplication: the adaptive layer-integration loop with phase-boundary step halving is written
three times (outside-in round 1, inside-out and outside-in round 2; ≈90 core lines each). Unique logic is ≈ 600 lines.
Stage B adds `find_phase_water_default` 122/91, tabulated density branch 55/33, alpha+cp 33/21, tabulated `dTdP_S` 54/34
(or `find_phase_water_legacy`, 87 lines, analytic). Setup-only code on the path: EOS constructors (EOS.cpp:12-170,
172-304, 355-496; 155/115/136 LOC) and the `new EOS(...)` globals in EOSlist.cpp. RTpress helpers (Si liquid, ≈40 LOC)
are on the phase diagram but unreached at Earth-like temperatures.

---

## 3. Where GSL enters

| GSL routine | where | role | templated replacement, same algorithm |
|---|---|---|---|
| `gsl_odeiv2_step_rkf45` + `gsl_odeiv2_control_y_new(1e-15, tol)` + `gsl_odeiv2_evolve_apply` | hydro.cpp:237-241, 292; 767-771, 823; 1074-1076, 1129 | adaptive RKF45 integration in mass | ≈150 LOC: Fehlberg 4(5) tableau from GSL `rkf45.c` (GSL propagates the 5th-order solution, weights 16/135…, error = difference); standard control with a_y=1, a_dydt=0: D_i = ε_abs + ε_rel·|y_i|, r = max|err_i|/D_i; r>1.1 → h·max(0.2, 0.9 r^(−1/5)) and retry; r<0.5 → h·min(5, max(1, 0.9 r^(−1/6))); evolve: final-step clipping h = t1−t0, restore-y-and-retry on DEC, GSL_FAILURE when h underflows relative to t, dydt_in re-use. Port `evolve.c`/`cstd.c` literally (verify constants against GSL 2.7 source). |
| `gsl_odeiv2_evolve_apply_fixed_step` | 413, 943, 1249 | phase-boundary refinement steps | same step routine + one control check (returns failure on DEC) |
| `gsl_odeiv2_step_reset`, `evolve_reset` | 310/311, 372/373, 462/463, … | restarts at layer / phase boundaries | trivial (clears FSAL/dydt cache and counters) |
| `gsl_root_fsolver_brent` + `gsl_root_test_interval(lo,hi,1e-10,R_eps_rel)` | hydro.cpp:1570-1679 | Round 1 radius | ≈120 LOC port of GSL `brent.c` (bisection / secant / inverse-quadratic with the usual acceptance tests) |
| `gsl_multiroot_fsolver_hybrids` + `gsl_multiroot_test_residual(f, fit_eps_rel)` | hydro.cpp:1792-1853 | Round 2 (Rp,Pc,Tc) | Powell hybrid (scaled dogleg trust region, **forward-difference Jacobian** with step √ε·|x_j| = 3 extra shots at `set`, Broyden rank-1 QR updates, Jacobian refresh on slow progress). Port = `hybrid.c`+`dogleg.c`+`fdjac.c`+`enorm.c` ≈ 600-700 LOC at n = 3. Not recommended for AD (see §9). |
| `gsl_root_fdfsolver_newton` + `gsl_root_test_delta(ρ, ρ0, 1e-16, rho_eps_rel)` | EOS.cpp:1243-1276 (also 1163-1196 vdW, 1991-2024 extern) | density inversion P(ρ,T)=P | 10 LOC Newton; the code already clamps each step to [0.95, 1.05]·ρ_prev and re-`set`s the solver |
| `gsl_deriv_central(f, x, h0, …)` | EOS.cpp:1401 (dP/dρ for Newton), 1689 (∂P/∂ρ\|T), 1702 (∂P/∂T\|ρ), 1601/1614/1844/1957 off-path | numerical EOS partials | ≈40 LOC: 5-point central difference at ±h, ±h/2 with round-off/truncation estimates; if round<trunc re-evaluate at h_opt = h·(round/(2 trunc))^(1/3) and keep it if its error is smaller and |r_opt−r_0| < 4·err. 4 or 8 evaluations, one data-dependent branch. |
| `gsl_sf_debye_3` | EOS.cpp:995-996 (Pth), 1361 (entropy, off-path) | Debye thermal energy | ≈50 LOC: small-x series; Chebyshev series (adeb3_cs) for x ≤ 2; exp-sum Σ_{k≤nexp} e^{−kx}(…) for x < −ln(ε)+ln2 with nexp = ⌊xcut/x⌋ (bounded, ≤ ~37); asymptotic π⁴/15·… beyond. Analytic derivative available: D₃′(x) = 3/(eˣ−1) − 3D₃(x)/x. |
| `gsl_spline2d` bilinear (`gsl_interp2d_bilinear`) | EOS.cpp:266-269, 1075-1102, 1782-1807 | Stage B tables (SeaFreeze, IAPWS, Brown) | ≈40 LOC bilinear with binary search; C⁰ only (kinks at nodes) |
| `gsl_spline` Steffen | EOS.cpp:293, 1112 | 2-column tables | not on either path (tab1d count = 0 in every run) |
| `gsl_root_fsolver_bisection` | phase.cpp:145 (`find_phase_boundary`) | — | **dead code**: never called |
| `gsl_integration` header, `gsl_multiroots` for mode 1 `P_hydro` | hydro.cpp:3, 1918-2080 | mode 1 only | not needed |

---

## 4. Differentiability audit (Stage A path; Stage B additions marked [B])

| item | location | class | count / tolerance / cap |
|---|---|---|---|
| Rp initial guess, `cbrt`, bracket 0.8/1.2 | hydro.cpp:1553-1566 | smooth arithmetic (branch on i==3 atmosphere) | — |
| bracket expansion `R_hi*=1.4` / `R_lo*=0.7` | 1584-1634 | shooting bracket search | capped (max_iter 100, R_hi ≤ 100 R⊕); 0 expansions in all runs |
| Round 1 Brent | 1657-1679 | root solve (shooting) | tol \|hi−lo\| < 1e-10 + 2e-5·min; cap 100; observed 10-16 iterations (16 residual evaluations incl. 2 at set) |
| Rloop returns **R_hi**, not the root; Pc = P(0)·√(1+r0/Rp) | 1690-1694 | discrete selection | bracket end moves only in bisection/interp steps → derivative of Brent's output is piecewise and meaningless |
| R_hydro residual | 1495-1524 | branch: target mass reached (return r0) vs centre reached (−cbrt(3m/4π − r0³), ρ=1 then ρ(0) fallback) | kink at the root by construction |
| Round 2 hybrids | 1794-1908 | 3-D root solve (shooting to fitting point) | test Σ\|F_i\| < fit_eps_rel = 1e-4; cap 15 iterations × 4 rounds (ode_tol ÷3 per round on ENOPROG/EBADFUNC/CONTINUE); observed 1 iteration, 5 residual evaluations (1 + 3 FD-Jacobian + 1); Mode 8 L=3: 1-3 iterations |
| returned model = last trial evaluation | 1718, 1874 | discrete | radius = x₀ of the last evaluated trial point |
| Mfit = 0.2 Mtot, shifted if within 1e-4·Mtot of a layer boundary | 1743-1766 | discrete transition (affects numerics, not the exact root) | |
| layer loop `for i` over components, massless-layer skip `M_Comp[i]*ME<1` | 190, 247, 446, 692, 777, 982, 1034, 1084, 1283 | fixed loop (≤4) + parameter-dependent branch (layer disappears at f=0) | |
| per-layer ODE `while (m < mmax && P < 1e15)` / `(m < mmax && P > P0)` | 290, 821, 1127 | ODE integration, adaptive RKF45 (see §3), ε_abs 1e-15, ε_rel ode_eps_rel0=1e-7 (round 1) / ode_eps_rel1=1e-10 (round 2) | **uncapped** in the source; observed ≤ 698 grid points per shot (default), 1506 (tight 2-L), 7380 (tight 3-L) |
| initial step `h = r⁴P/(10 G M)` or `/(1000 G M)`; `h = min(h, 2 r³ ρ)` | 245, 464, 775, 995, 1082, 1294, 436 | smooth + min | |
| final-step clipping to layer mass `mmax` | inside evolve_apply | smooth dependence of last h on M, f | |
| EBADFUNC retry `h/=2; continue` while h/ME > 1e-13 | 303-313, 832-843, 1138-1149 | error recovery loop | bounded by log₂; not triggered in the runs |
| step failure `GSL_FAILURE` near centre → treat as finished | 295-302 | early exit | |
| phase selection after each step `find_phase(P,T)`; if phase changed and last step > hmax=ME·ode_tol: restore state, halve h, `apply_fixed_step` until h ≤ hmax (fail if h < hmax/10) | 332-427, 864-957, 1170-1263 | phase selection with **backtracking to the boundary** (step halving, not a root solve) | bounded (log₂ of step/hmax); default run: 136 phase switches, 1783 fixed refinement steps |
| phase diagrams `find_phase_Fe_default`, `find_phase_Si_default` | phase.cpp:252-329 | discrete transitions: linear/power-law Clapeyron curves in (P,T), returns an EOS* | density jumps at boundaries → R is C⁰/C¹ in parameters only through boundary positions |
| high-P override in `PhaseDgm::find_phase` (string compare of phase names, `start_P` table) | phase.cpp:69-109 | discrete | n = 0 for all default diagrams (only mode 5 uses it) |
| `EOS::density` Newton | EOS.cpp:1236-1276 | root solve | tol \|Δρ\| < 1e-16 + 1e-11·\|ρ\|; cap 100; observed 2.8 iterations/call mean; step clamp to [0.95,1.05]ρ₀ (max/min); guess reset if ρ<0.5, non-finite, or dP/dρ<0 |
| `P_EOS` P below phase P0 → returns P0−P | 1384-1389 | clamp | |
| `dP_EOS`, `pPprho_T`, `pPpT_rho` via `gsl_deriv_central` | 1401, 1689, 1702 | numerical differentiation inside forward model; one error-driven branch | 4 or 8 Press evaluations each |
| `BM3` K0p default `K0p=4` if NaN; `DebyeT`/`gamma` set `gammainf`, `beta` defaults | 847, 949-952, 1477-1480 | **mutating member state on first evaluation** | |
| `Pth`: branches on thermal_type; `gsl_sf_debye_3` | 963-1003 | smooth + special function (branches on x) | 2 calls per Press |
| `dTdm`: r<1 → 0 (centre 0/0) | 1748-1753 | branch | |
| centre Taylor ball `M1 = min(1e14, 0.9 M_core)` | hydro.cpp:733 | min | |
| inner/outer extrapolation fixes when a branch undershoots Mfit | 1009-1023, 1306-1320 | branch + linear interpolation | not triggered in converged runs |
| `Tcor` when T drops below 0 after a Tgap | 975-979 | clamp | |
| convergence checks `gsl_finite`, `status` codes, `return` with cleared vectors (`getsize()==0`) | throughout | failure paths | signalled by empty model / NULL / lnL = −1e9 (compfind.cpp:507) |
| [B] 2-D bilinear tables + out-of-range end-point clamps | EOS.cpp:1075-1107, 1782-1813 | table interpolation (C⁰), clamps | |
| [B] Ice VII Bezacier `alpha`: T>T0 branch, `pow(1+K0p P/K0, −xi)` | 1497-1523 | smooth + branch | |
| [B] water phase diagram: 25 regions with polynomial/log melting curves | phase.cpp:406-535 | discrete transitions | 106-257 phase switches per solve |
| Mode 8 `lnL` | compfind.cpp:513-515 | smooth | `MG<1e-14 → 0` clamp |
| MCMC proposal clamps fCore to [0,1] (L=2), rejection loop (L=3) | compfind.cpp:420-438 | sampler, not model | |

---

## 5. Obstacles to templating on the scalar type

- **Global mutable state:** tolerances and flags (`rho_eps_rel`, `T_eps_rel`, `ode_eps_rel0/1/2`, `R_eps_rel`, `P_eps_rel`,
  `fit_eps_rel`, `verbose`, `P_surface`) set from the cfg (main.cpp:12-25); counters `fit_iter`, `count_shoot`, `count_step`
  mutated inside the solvers; ≈100 `EOS*` created with `new` at namespace scope in EOSlist.cpp (static-initialisation order;
  table files opened by relative path `./tabulated/...` at load, so the binary must run from the repo root) and 12 global
  `PhaseDgm` objects (phase.cpp:669-680); `Water_sc_Mazevet->modify_dTdP(...)` in `main`.
- **EOS class:** one fat struct, no virtuals; dispatch by `int eqntype` (0-13) and `int thermal_type` (0-10) switches; three
  function-pointer members (`density_extern`, `entropy_extern`, `dTdP`); ~35 `double` parameters, raw `new[]` arrays (`b`,
  `rhotable`, `Ptable`, …), GSL spline/accelerator handles (accelerators are mutable caches); evaluation methods are
  non-const and some **write member defaults during evaluation** (K0p, gammainf, beta). `EOS_params`/`mass_params` hold
  `std::vector<double>`; `derivs_m2/m3` copy `vector<double> M` on every RHS call (heap allocation per RHS evaluation).
- **Phase identity by pointer and by string:** `new_Phase != Phase` pointer comparison drives refinement; `PhaseDgm::find_phase`
  compares `getEOS()` substrings; `checkdummy` compares names.
- **Dynamic allocation:** `hydro` grids are `std::vector` with `insert(begin(), …)` for every outside-in step (O(n²)); GSL
  allocs/frees per shot; `new hydro` per fitting_error; `PhaseDgm` copies allocate.
- **C callback interfaces:** `void* params` structs for GSL (`loop_params`, `mass_params`, `EOS_params`, `double_params`).
- **Exceptions / exit:** `SettingsParserException` (parser), `std::invalid_argument` in `init_params` (compfind.cpp:414),
  `exit(1)` in BM3/BM4/Vinet/Keane/Press/density/constructors and `hydro::setstatus`.
- **Printing:** `cout` in >100 places, many unconditional (Rloop/fitting_method errors, `checkdummy` warning).
- **Static tables:** EOS parameter arrays in EOSlist.cpp are namespace-scope `double[][2]` (§8 forbids reading such arrays in
  device code; use `constexpr` functions per phase instead); Mazevet coefficients are local `constexpr` (fine).
- **Latent bugs seen while reading** (relevant to any port): hydro.cpp:205 and 251/781/1088 dereference a null `Phase`
  before/inside the null check; hydro.cpp:333 evaluates `new_Phase->density(P[0], …)` with the *previous* grid pressure
  and before the null check (the inside-out and second-round copies use `y[1]`); hydro.cpp:808 uses `Tt` (centre value) rather
  than `y[2]` for the density guess at later layer starts; hydro.cpp:1756 `accumulate(…, 0)` sums with an `int` initial value.
- **Mode 8 sampler (not the model):** the mass proposal is an independence draw from N(M_obs, σ_M) (compfind.cpp:390, 420)
  accepted with the plain likelihood ratio (479), so the chain's stationary density is L·N(M_obs,σ_M): the mass constraint is
  counted twice. The fCore clamp to 0/1 (L=2) and the truncated proposal (L=3) are also non-symmetric. Relevant if the study
  compares against Mode 8 posteriors.

---

## 6. Build and runs (GSL 2.7.1 present; g++ 13.4)

Build: `make -j8` in `orig/` — clean, no warnings in the error filter; `./planet --test` passes (Vinet inversion,
constant-density planet).

### Mode 0 default (0.325 / 0.675 M⊕, 300 K)
- **R = 0.98427109930933709 R⊕** (Pc = 434.354 GPa, Tc = 610.03 K; phases Fe hcp, PPv, Brg, Rwd, Wds, Fo).
- Wall time per forward evaluation: **0.85 s** (3 runs: 0.847, 0.850, 0.878 s); Round 1 (Rloop) 0.52 s, Round 2 0.33 s.

| counter (per forward evaluation) | default 2-L | tight 2-L (fit 1e-9, ode1 1e-12) |
|---|---|---|
| shots (`count_shoot`) | 22 = 16 Brent residuals + 1 final + 5 fitting | 24 |
| Brent iterations / bracket expansions | 14 / 0 | 14 / 0 |
| hybrids iterations / residual evaluations | 1 / 5 | 3 / 7 |
| RKF45 step attempts (evolve count) / rejected | 7971 / 1035 | 15227 / 1064 |
| of which fixed-step phase-boundary refinements | 1783 | 2141 |
| RHS evaluations (derivs_m2/m3) | 49,657 | 93,557 |
| grid points stored (sum over shots) / max per shot | 6057 / 698 | 13,081 / 1506 |
| phase switches | 136 | 150 |
| `EOS::density` calls / Newton iterations | 56,677 / 158,942 | 107,818 / 271,411 |
| `EOS::Press` evaluations | 2,450,289 | 4,229,423 |
| `gsl_deriv_central` calls | 372,778 | 675,513 |
| `gsl_sf_debye_3` calls | 4,900,578 | 8,458,846 |
| `dTdm` calls | 49,657 | 93,557 |
| wall time | 0.85 s | 1.43 s |

Cost is dominated by `Press` (≈43 per density call: Newton f + 5-point FD derivative, plus two FD partials per dTdm), each
with two Debye-function evaluations.

### Other configurations (default tolerances unless noted)
| config | R (R⊕) | shots | Brent it. | hybrids it. | step attempts | RHS | density calls (2-D table) | time |
|---|---|---|---|---|---|---|---|---|
| TRAPPIST-1 f-like 2-L (M 1.039, fc 0.30) | 1.0014815 | 22 | 14 | 1 | 8212 | 51,106 | 58,244 (0) | 0.87-0.90 s |
| 3-L core .26 / mantle .52 / water .259 M⊕, 300 K | 1.1376101 | 21 | 13 | 1 | 8843 | 54,303 | 61,556 (19,115) | 0.65 s |
| same, 220 K | 1.1307738 | 23 | 15 | 1 | 10,106 | 62,711 | 71,211 (25,484) | 0.68 s |
| Rice+25 median T1-f (M 1.039; 30.7/62.4/6.9 %, 218 K), `water_legacy` | 1.0425047 (paper: "Rp = 1.04") | 22 | 14 | 1 | 9773 | 61,585 | 70,426 (0) | 0.91 s |
| same, `water_default` | 1.0426292 | 22 | 14 | 1 | 11,291 | 70,889 | 80,756 (24,794) | 0.83 s |
| 3-L 300 K, tight (fit 1e-12, ode1 1e-14, ode0 1e-9, R_eps 1e-7) | 1.13760946 | 88 | 19 | 42 (3 rounds) | 576,884 | 3,470,363 | 3.88 M (1.81 M) | 23 s |

`water_legacy` passes through `Ice_Dummy` (II/III/V region) and the solution is flagged status 1 ("not reliable") — that is
also true of the Rice+25 setup.

### Mode 8 (TRAPPIST-1 f priors from `run/mode8.cfg`, 1 chain)
- L=2, 10 steps: 9.17 s for 11 likelihood evaluations (0.83 s each); L=3, 10 steps: 6.47 s (0.59 s each).
- 41-step chains with per-evaluation counters (`mcmc_L*_stage.log`): every evaluation converged in round 0; Brent 11-16
  iterations (L=2) / 10-15 (L=3); hybrids 1 iteration (L=2), 1-3 (L=3); Rloop 0.34-0.62 s.

### Smoothness of R(parameters) — measured by finite differences (`fdscan_*.txt`)
- Default tolerances, 2-L, M = 1, fc = 0.325: fine grid of 13 points at Δfc = 2e-7 shows **noise ≈ 3e-9 (relative) in R**;
  central differences give dR/dfc = −0.25237 ± ~1e-4 (h = 1e-2…1e-5), −0.2503 at h = 1e-6, −0.54 at h = 1e-8.
  The default solution is also biased: R = 0.98427110 vs converged 0.98427090 (2e-7 relative).
- Tight tolerances (fit_eps_rel 1e-9, ode_eps_rel1 1e-12): R smooth to ≈1e-15; **dR/dfc = −0.25236501**
  (h = 1e-4…6e-6 agree to 1e-9), **dR/dM|fc = 0.28226969**. V1 (1e-6) is feasible only at these tolerances.
- 3-L (300 K, fw = 0.249, mantle absorbs): with fit 1e-9/ode 1e-12 the noise is ≈1e-10 absolute (dR/dfw = 0.40540 ± 5e-6);
  it needs fit 1e-12/ode 1e-14 (≈17-23 s per evaluation, hybrids restarts) to become smooth (diffs constant to 1e-13).
  220 K (many ice phases): dR/dfw = 0.38690 ± 1e-5 at fit 1e-9.

---

## 7. Existing parameter-derivative work

`grep -rniI` over the pinned tree: `autodiff` 0, `automatic differentiation` 0, `adjoint` 0, `parameter gradient` 0,
`variational` 0, `dM/d` 0, `jacobian` 0; `sensitivit` 2 (paper.md:114, run-modes.md:209 — both mean re-running with
modified EOS parameters, modes 5-7); `dR/d` 3 (hydro.cpp:43, 83, 134 — the ODE right-hand side dr/dm); `gradient` 24 and
`derivative` 25 — all physical (adiabatic dT/dP, dT/dm, bulk-modulus derivative K0′, `gsl_deriv_central` of P(ρ)).
The only derivative machinery is (a) physical ODE right-hand sides, (b) numerical EOS partials by `gsl_deriv_central`,
(c) the internal forward-difference Jacobian of GSL hybrids. No parameter sensitivities; git history (230 commits) has no
related commit messages. Web: no JAX/Julia/PyTorch/Stan port or gradient implementation of MAGRATHEA found (searches for
MAGRATHEA + JAX/autodiff/gradient/port; `Magrathea.jl` is an unrelated rotating-convection package). Differentiable
exoplanet codes found are atmospheric (ExoJAX).
Licence: **MIT**, © 2022 Huang-CL (`LICENSE`). Citation: Huang, Rice & Steffen 2022, MNRAS 513, 5256 (`CITATION.md`);
v2 paper in `docs/paper.md` (JOSS draft; arXiv 2510.23733). `citations.md` lists 12 journal articles using MAGRATHEA,
including Rice et al. 2025 (ApJ 986, 2).

---

## 8. TRAPPIST-1 f configuration (Rice et al. 2025)

Not present as such. What exists:
- `run/mode8.cfg` priors are T1-f's Agol et al. 2021 values (M = 1.039 ± 0.031 M⊕, R = 1.045 ± 0.013 R⊕) but with
  `num_layers=4`, surface 300 K, `water_default`, 3 chains × 1000 steps.
- `input/inputplanetMR.txt` (mode 4): 9 (M, R) pairs near 1.04/1.04, apparently a small sample; the Agol et al. posterior
  samples Rice et al. used (github.com/ericagol/TRAPPIST1_Spitzer) are not in the repo.
- `input/PosteriorsPPv.txt` (Sakai PPv V0/K0/K0′ draws) and `input/PosteriorsVinet.txt` (Grande Ice VII/VII′/X) are the EOS
  uncertainty sets of the kind used in Rice+25's EOS section.

Rice et al. 2025 method (from the paper): **Mode 4 composition finder** (not Mode 8) over refractory cmf with wmf solved to
match (M, R) samples; default model hcp-Fe Smith + liquid Fe Dorogokupets core; Fo/Wds/Rwd (Dorogokupets) + Brg (Oganov) +
PPv (Sakai) mantle — identical to the v2 `Si_default`; hydrosphere with Dunaeva et al. phase boundaries, Valencia water,
Feistel & Wagner Ice Ih, Bezacier Ice VI/VII, Grande Ice X, isothermal Ice X — i.e. v2's **`water_legacy`**; **218 K surface**,
no temperature jumps, adiabatic, 100 mbar radius. Differences from v2 defaults: hydrosphere `water_default` (SeaFreeze/IAPWS/
Brown tables, Mazevet) vs `water_legacy`; surface 300 K vs 218 K; Mode 8 MCMC with Gaussian priors vs Mode 4 on posterior
samples. Result reproduced approximately: Rice's median model (30.7/62.4/6.9 %) gives R = 1.0425 R⊕ with `water_legacy` at
218 K (paper figure: 1.04).

---

## 9. Recommended Stage A decomposition

Differentiable inputs: M (M⊕) and fc (f_mantle = 1 − fc); EOS parameters are R7 constants supplied by `AAD_HD constexpr`
functions of an integer phase id (no namespace arrays, §8). Control integers (phase id, layer index, thermal type) are
decided on `.v` and recorded (R4/R5).

| # | forward function | signature (template `S`) | loops / branches |
|---|---|---|---|
| 1 | `debye3` | `S debye3(S x)` | branches on x (series / Chebyshev fixed 17 terms / exp-sum *bounded* NMAX≈40, count ⌊xcut/x⌋ / asymptote) |
| 2 | `eos_press` | `S eos_press(S rho, S T, int phase)` → GPa: cold curve (Vinet/BM3/Keane by phase) + Debye Pth | branches only; calls `debye3` twice |
| 3 | `eos_dP_fd` | `void eos_dP_fd(S rho, S T, int phase, int wrt, S (&d)[1])` or `S` return: `gsl_deriv_central` port | fixed 4 evaluations + one recorded branch to 4 more (h_opt) |
| 4 | `eos_density` | `S eos_density(S P, S T, T rho_guess, int phase)` | Newton, *bounded* NMAX = 100 (observed mean 2.8 iterations per call; maximum not measured), clamp branches recorded; guess passed as a constant (R7) |
| 5 | `eos_dTdm` | `S eos_dTdm(S m, S r, S rho, S P, S T, int phase)` | smooth + two calls to 3; centre branch |
| 6 | `hydro_rhs` | `void hydro_rhs(S m, S r, S P, S T, S Mtot, int dir, int phase, T rho_guess, S (&dydm)[3])` | calls 4, 5 |
| 7 | `rkf45_step` | `void rkf45_step(S m, S h, S r, S P, S T, …, S (&y1)[3], S (&err)[3])` | fixed 6 stages |
| 8 | `rkf45_control` | `S rkf45_hnew(S h, S r0,S r1,S r2, S e0,S e1,S e2, T eps_rel)` | branches (>1.1, <0.5), min/max, pow |
| 9 | `integrate_layer` (host-only) | `AAD_HOST void integrate_layer(S m0, S r0, S P0, S T0, S h0, S m_end, int dir, …, S (&out)[5])` (m,r,P,T,h at exit) | *host-only* uncapped adaptive loop (or *bounded* with NMAX ≈ 4096: observed ≤ 1506 grid points per whole shot at tight tolerance) incl. rejected-step retries, phase switch detection and step-halving refinement, final-step clipping; per-step state in `std::deque` in the adjoint |
| 10 | `shot_residual` | `void shot_residual(S Rp, S Pc, S Tc, S M, S fc, T Tsurf, T P0, S (&F)[3])` | centre Taylor ball, ≤2 inside-out + ≤2 outside-in `integrate_layer` calls in SSA (fixed ≤ 4 layers), Tgap, normalised mismatch |
| 11 | `planet_radius` (host-only) | `S planet_radius(S M, S fc)` | Round 1 + Round 2 solvers (see below) |
| 12 | `log_likelihood` | `S log_likelihood(S M, S fc, T Mobs, T sM, T Robs, T sR)` | smooth; calls 11 |

In-out state: pass layer-to-layer state (m, r, P, T, h) as **pure outputs** of `integrate_layer` (array output slots) into the
next call's pure inputs, so no in-out argument crosses a composite call (§4 leaves that unspecified). Inside
`integrate_layer` the per-step state is loop-carried storage under R5, not in-out arguments.

Things that cannot be expressed under DESIGN.md without a change or a decision:
1. **The shooting solves.** Under R5 the derivative is "of the iterations executed". For Round 2 that means templating GSL
   hybrids (≈650 LOC incl. dogleg/QR/Broyden) and differentiating its three forward-difference Jacobian shots; for Round 1 it
   means differentiating Brent, whose returned `R_hi` has a piecewise (often zero) derivative. The resulting derivative is
   not the implicit-function derivative: with default tolerances R itself is noisy at 3e-9 and biased by 2e-7. Recommend a
   DESIGN addition — an **implicit-solve canonical form**: forward records the converged root x* of F(x; p) = 0; the adjoint
   solves Jᵀλ = x̄ (J = ∂F/∂x, 3×3, from three `dual` tangents or three `shot_residual_adj` calls) and pushes −λᵀ∂F/∂p through
   one `shot_residual_adj`. This is not a mirrored sweep (R3), so it needs a spec change; Round 1 then needs no derivative at
   all. Alternatively (no DESIGN change) replace Round 2 by a templated bounded Newton with a fixed iteration count after
   convergence, still an algorithm change.
2. **Tolerances for V1.** V1 (1e-6) cannot pass on R(M, fc) at default tolerances (FD noise ≈ 5e-4 relative at h ≈ 6e-6).
   Use fit_eps_rel = 1e-9, ode_eps_rel1 = 1e-12 for Stage A (1.4 s/evaluation). Stage B needs 1e-12/1e-14 (≈20 s).
3. **Multi-way branches.** Phase selection is a switch over up to 6 (Stage A) / 25 (Stage B) regions; R4 names a recorded
   `bool`. Recording an `int` phase id is the natural extension — needs one sentence in R4.
4. **Numerical differentiation inside the model.** Keep the `gsl_deriv_central` port (same algorithm): its adjoint only needs
   `eos_press_adj` at the stencil points, whereas analytic ∂P/∂ρ, ∂P/∂T would require second derivatives in the adjoint.
5. **Special function.** `gsl_sf_debye_3` is not in the §7 math set; a registered `debye3` forward function built from
   `exp`, `log`, `pow` and a Chebyshev loop suffices (no library change).
6. **Tables (Stage B).** `water_default` needs 2-D tables in memory; §8 forbids namespace-scope arrays in device code and the
   bilinear interpolation is only C⁰. Use `water_legacy` for Stage B (analytic, and it is Rice+25's model); if the
   default hydrosphere is required, make those functions host-only with table pointers as R7 constants.
7. **Massless layers / f = 0.** Stage A with f_water = 0 and Stage B at f_water → 0 cross the `M_Comp*ME<1` switch; treat as a
   recorded branch (R4) and keep V1 points away from it.
8. **Adaptive step storage.** Per shot ≈ 700-1500 accepted steps × 6 stages; host-only `std::deque` storage is fine, a
   device version would need NMAX ≈ 4096 steps × state — not a Stage A goal.
