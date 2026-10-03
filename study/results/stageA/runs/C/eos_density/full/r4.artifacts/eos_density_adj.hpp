// src/adjoint/eos_density_adj.hpp — adjoint of src/forward/tierC/eos_density.hpp::eos_density (derived via derive-adjoint).
// P, the temperature and rho_guess are differentiated; phase is an R7 control integer in the same position. The forward's
// temperature parameter T is renamed Temp here (T is the adjoint's scalar template parameter). The forward's constexpr
// scalars and its phase table (mmol, V0, P0) are R7, the table in SSA form: every switch arm, default included, assigns
// each table local exactly once with the forward's value (its initialiser where the forward's case does not set it).
// The two early NaN returns are one if / else if chain on b_nf, b_rng, recorded up front from .v (b_rng is only
// consulted when b_nf is false, as in the forward); the main computation is the final else arm. Locals and recorded
// control values of that arm are declared ahead of the chain without initialiser; the recorded bools below_P0, reset and
// bfail are assigned exactly once in every arm of the chain (the NaN arms assign fixed values), the ad<T> locals once in
// the main arm. The start-point test is decided on values only: b_guess and d_guess (eos_dP called on values, feeding
// only a predicate, so not differentiated, R7) are forward-only, reset is recorded (R4). The do-while is a bounded loop
// (R5) under the forward's cap max_iter = 100: iteration i reads the state r[i], f[i], df[i] (the forward's rho0 = rho
// is the SSA name r[i]); the Newton point is rn[i] (+r[i] when df is zero, R8). The step-limit tests blo[i], bhi[i]
// depend only on rn[i] and r[i], so they are recorded right after rn[i]; the forward's residual and slope at the Newton
// point are overwritten unread when a limit applies (dead), so pn[i], fn[i], dfn[i] are evaluated only in the unlimited
// arm (+f[i], +df[i] when df is zero), which then copies them into r[i + 1], f[i + 1], df[i + 1]; a limited arm
// evaluates pe[i + 1], f[i + 1], df[i + 1] at the limited point r[i + 1]. The zero-slope test bs[i] and the convergence
// test bc[i] are recorded per iteration; the exit (converged or not finite) records n, and the final NaN test is
// recorded in bfail. Every f = eos_press(rho, T, phase) - Pg is split into the composite call pe = eos_press(...) and
// f = pe - Pg; eos_press_adj / eos_dP_adj run at the mirrored positions (§4).
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_press.hpp"
#include "src/forward/tierC/eos_dP.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/adjoint/eos_press_adj.hpp"
#include "src/adjoint/eos_dP_adj.hpp"

#include <cmath>   // NAN

template <class T>
AAD_HD void eos_density_adj(aad::ad<T>& P, aad::ad<T>& Temp, aad::ad<T>& rho_guess, int phase, aad::ad<T>& out) {
    // TBR: rho_eps_rel, eps_abs, max_iter, mFe, mSi, mMg, mO (stmt 1) R7 constants; mmol, V0, P0 (stmt 2) R7 constants; b_nf (stmt 3) recorded once (R4); b_rng (stmt 4) recorded once (R4); Pg (stmt 5) live; below_P0 (stmt 6) recorded once per path (R4); b_guess, d_guess (stmts 7-8) R7, read in the forward sweep only; reset (stmt 9) recorded once per path (R4); r[0] (stmt 10) live; pe[0], f[0], df[0] (stmts 11-13) live; rn[i], r[i + 1], pe[i + 1], f[i + 1], df[i + 1], pn[i], fn[i], dfn[i] (stmts 15, 18-24) stored per iteration (R5); bs[i], blo[i], bhi[i], bc[i] (stmts 14, 16, 17, 25) recorded per iteration (R4, R5); n (stmt 26) recorded (R5); bfail (stmt 27) recorded once per path (R4); no external state written, no snapshot
    // ARGS: P private; Temp private; rho_guess private
    // ---- forward sweep ----
    constexpr double rho_eps_rel = 1E-11;
    constexpr double eps_abs = 1E-16;
    constexpr int max_iter = 100;
    constexpr double mFe = 55.845;
    constexpr double mSi = 28.0855;
    constexpr double mMg = 24.305;
    constexpr double mO = 15.999;
    double mmol, V0, P0;
    switch (phase) {
    case 0: mmol = mFe; V0 = mFe / 8.43; P0 = 0.0; break;
    case 1: mmol = mFe; V0 = 7.957; P0 = 1E-4; break;
    case 2: mmol = 2 * mMg + mSi + 4 * mO; V0 = 43.67; P0 = 0.0; break;
    case 3: mmol = 2 * mMg + mSi + 4 * mO; V0 = 40.54; P0 = 0.0; break;
    case 4: mmol = 2 * mMg + mSi + 4 * mO; V0 = 39.5; P0 = 0.0; break;
    case 5: mmol = mMg + mSi + 3 * mO; V0 = 25.206; P0 = -11.2; break;
    case 6: mmol = mMg + mSi + 3 * mO; V0 = 24.73; P0 = 0.0; break;
    default: mmol = NAN; V0 = NAN; P0 = 0.0; break;
    }
    const bool b_nf = (!magrathea_finite(P.v) || !magrathea_finite(Temp.v));
    const bool b_rng = (P.v < T(0) || P.v > T(1E16));
    aad::ad<T> Pg;
    bool below_P0;
    bool reset;
    aad::ad<T> r[max_iter + 1];
    aad::ad<T> pe[max_iter + 1];
    aad::ad<T> f[max_iter + 1];
    aad::ad<T> df[max_iter + 1];
    aad::ad<T> rn[max_iter];
    aad::ad<T> pn[max_iter];
    aad::ad<T> fn[max_iter];
    aad::ad<T> dfn[max_iter];
    bool bs[max_iter];
    bool blo[max_iter];
    bool bhi[max_iter];
    bool bc[max_iter];
    int n = max_iter;
    bool bfail;
    if (b_nf) {
        below_P0 = false;
        reset = false;
        bfail = true;
        out = T(NAN);
    } else if (b_rng) {
        below_P0 = false;
        reset = false;
        bfail = true;
        out = T(NAN);
    } else {
        Pg = P / T(1E10);
        below_P0 = (Pg.v < T(P0));
        const bool b_guess = (rho_guess.v < T(0.5) || !magrathea_finite(rho_guess.v));
        const T d_guess = (b_guess || below_P0) ? T(0) : eos_dP(rho_guess.v, Temp.v, phase, 0);
        reset = (b_guess || d_guess < T(0));
        if (reset) {
            r[0] = T(mmol / V0) + Pg / T(1E3);
        } else {
            r[0] = +rho_guess;
        }
        if (below_P0) {
            f[0] = T(P0) - Pg;
            df[0] = T(0);
        } else {
            pe[0] = eos_press(r[0].v, Temp.v, phase);
            f[0] = pe[0] - Pg;
            df[0] = eos_dP(r[0].v, Temp.v, phase, 0);
        }
        for (int i = 0; i < max_iter; ++i) {
            bs[i] = !(df[i].v == T(0));
            if (bs[i]) {
                rn[i] = r[i] - f[i] / df[i];
            } else {
                rn[i] = +r[i];
            }
            blo[i] = (rn[i].v < T(0.95) * r[i].v);
            bhi[i] = (rn[i].v > T(1.05) * r[i].v);
            if (blo[i]) {
                r[i + 1] = T(0.95) * r[i];
                if (below_P0) {
                    f[i + 1] = T(P0) - Pg;
                    df[i + 1] = T(0);
                } else {
                    pe[i + 1] = eos_press(r[i + 1].v, Temp.v, phase);
                    f[i + 1] = pe[i + 1] - Pg;
                    df[i + 1] = eos_dP(r[i + 1].v, Temp.v, phase, 0);
                }
            } else if (bhi[i]) {
                r[i + 1] = T(1.05) * r[i];
                if (below_P0) {
                    f[i + 1] = T(P0) - Pg;
                    df[i + 1] = T(0);
                } else {
                    pe[i + 1] = eos_press(r[i + 1].v, Temp.v, phase);
                    f[i + 1] = pe[i + 1] - Pg;
                    df[i + 1] = eos_dP(r[i + 1].v, Temp.v, phase, 0);
                }
            } else {
                if (bs[i]) {
                    if (below_P0) {
                        fn[i] = T(P0) - Pg;
                        dfn[i] = T(0);
                    } else {
                        pn[i] = eos_press(rn[i].v, Temp.v, phase);
                        fn[i] = pn[i] - Pg;
                        dfn[i] = eos_dP(rn[i].v, Temp.v, phase, 0);
                    }
                } else {
                    fn[i] = +f[i];
                    dfn[i] = +df[i];
                }
                r[i + 1] = +rn[i];
                f[i + 1] = +fn[i];
                df[i + 1] = +dfn[i];
            }
            bc[i] = (aad::abs(r[i + 1].v - r[i].v) < T(eps_abs) + T(rho_eps_rel) * aad::abs(r[i + 1].v) || r[i + 1].v == r[i].v);
            if (bc[i] || !magrathea_finite(r[i + 1].v)) { n = i + 1; break; }
        }
        bfail = (!magrathea_finite(r[n].v) || !bc[n - 1]);
        if (bfail) {
            out = T(NAN);
        } else {
            out = +r[n];
        }
    }
    // ---- reverse sweep ----
    if (b_nf) {
        adj(out) = T(NAN);
    } else if (b_rng) {
        adj(out) = T(NAN);
    } else {
        if (bfail) {
            adj(out) = T(NAN);
        } else {
            adj(out) = +r[n];
        }
        for (int i = n - 1; i >= 0; --i) {
            if (blo[i]) {
                if (below_P0) {
                    adj(df[i + 1]) = T(0);
                    adj(f[i + 1]) = T(P0) - Pg;
                } else {
                    eos_dP_adj(r[i + 1], Temp, phase, 0, df[i + 1]);
                    adj(f[i + 1]) = pe[i + 1] - Pg;
                    eos_press_adj(r[i + 1], Temp, phase, pe[i + 1]);
                }
                adj(r[i + 1]) = T(0.95) * r[i];
            } else if (bhi[i]) {
                if (below_P0) {
                    adj(df[i + 1]) = T(0);
                    adj(f[i + 1]) = T(P0) - Pg;
                } else {
                    eos_dP_adj(r[i + 1], Temp, phase, 0, df[i + 1]);
                    adj(f[i + 1]) = pe[i + 1] - Pg;
                    eos_press_adj(r[i + 1], Temp, phase, pe[i + 1]);
                }
                adj(r[i + 1]) = T(1.05) * r[i];
            } else {
                adj(df[i + 1]) = +dfn[i];
                adj(f[i + 1]) = +fn[i];
                adj(r[i + 1]) = +rn[i];
                if (bs[i]) {
                    if (below_P0) {
                        adj(dfn[i]) = T(0);
                        adj(fn[i]) = T(P0) - Pg;
                    } else {
                        eos_dP_adj(rn[i], Temp, phase, 0, dfn[i]);
                        adj(fn[i]) = pn[i] - Pg;
                        eos_press_adj(rn[i], Temp, phase, pn[i]);
                    }
                } else {
                    adj(dfn[i]) = +df[i];
                    adj(fn[i]) = +f[i];
                }
            }
            if (bs[i]) {
                adj(rn[i]) = r[i] - f[i] / df[i];
            } else {
                adj(rn[i]) = +r[i];
            }
        }
        if (below_P0) {
            adj(df[0]) = T(0);
            adj(f[0]) = T(P0) - Pg;
        } else {
            eos_dP_adj(r[0], Temp, phase, 0, df[0]);
            adj(f[0]) = pe[0] - Pg;
            eos_press_adj(r[0], Temp, phase, pe[0]);
        }
        if (reset) {
            adj(r[0]) = T(mmol / V0) + Pg / T(1E3);
        } else {
            adj(r[0]) = +rho_guess;
        }
        adj(Pg) = P / T(1E10);
    }
}
