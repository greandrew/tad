// src/adjoint/eos_density_adj.hpp — adjoint of src/forward/tierC/eos_density.hpp::eos_density (derived via derive-adjoint).
// P, the temperature and rho_guess are differentiated; phase is an R7 control integer in the same position. The forward's
// temperature parameter T is renamed Temp here (T is the adjoint's scalar template parameter). The phase table (mmol, V0,
// P0) is R7 in SSA form: every switch arm, default included, assigns each table local once with the forward's value (its
// initialiser where the forward's case does not override it). The two early NaN returns are the recorded chain b_nf,
// b_rng (decided on the input values up front, each consulted only when the preceding one is false, as in the forward);
// everything after them is the third arm, whose locals are declared ahead of the chain and assigned once in that arm.
// below_P0, reset and bfail are recorded once in that arm (R4); as control values declared ahead of the chain they carry
// a false initialiser (as the recorded count carries n = max_iter), so no compiler sees a read of an uninitialised bool
// on the NaN arms, where they are never read; d_guess and bg only decide reset and are R7 (plain T /
// bool, eos_dP called on values, no adjoint). The do-while is a bounded loop (R5) under the forward's cap max_iter: the
// forward's per-iteration rho0 is the loop-carried SSA value rho[i] (no copy statement); inside iteration i the state
// (rho, f, df) passes through the Newton version rhoN[i], fN[i], dfN[i] (a skipped step, df == 0, copies with +x, R8)
// and the step-limited version rho[i+1], f[i+1], df[i+1]; the branches are recorded per iteration in bn[i], blo[i],
// bhi[i] and the stopping test in cv[i]; the executed count is n. eos_press / eos_dP are called on values in the forward
// sweep and eos_press_adj / eos_dP_adj at the mirrored positions (composite call, §4); the eos_press results are the
// SSA locals p0, pN[i], pL[i].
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
    // TBR: rho_eps_rel, eps_abs, max_iter, mFe, mSi, mMg, mO R7 constants (stmt 0); mmol, V0, P0 R7 constants (stmt 1); b_nf, b_rng (stmts 2-3) recorded once from P.v, Temp.v (R4); Pg (stmt 4) live; below_P0 (stmt 5) recorded once (R4); reset (stmt 6) recorded once (R4); rho[0] (stmt 7) live; p0, f[0], df[0] (stmt 8) live; rho[i], f[i], df[i], rhoN[i], fN[i], dfN[i], pN[i], pL[i] stored per iteration, bn[i], blo[i], bhi[i], cv[i] recorded per iteration, n recorded (R5); bfail (stmt 12) recorded once (R4); no external state written, no snapshot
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
    bool below_P0 = false;
    bool reset = false;
    aad::ad<T> rho[max_iter + 1];
    aad::ad<T> f[max_iter + 1];
    aad::ad<T> df[max_iter + 1];
    aad::ad<T> p0;
    aad::ad<T> rhoN[max_iter];
    aad::ad<T> fN[max_iter];
    aad::ad<T> dfN[max_iter];
    aad::ad<T> pN[max_iter];
    aad::ad<T> pL[max_iter];
    bool bn[max_iter];
    bool blo[max_iter];
    bool bhi[max_iter];
    bool cv[max_iter];
    int n = max_iter;
    bool bfail = false;
    if (b_nf) {
        out = T(NAN);
    } else if (b_rng) {
        out = T(NAN);
    } else {
        Pg = P / T(1E10);
        below_P0 = (Pg.v < T(P0));
        const bool bg = (rho_guess.v < T(0.5) || !magrathea_finite(rho_guess.v));
        const T d_guess = (bg || below_P0) ? T(0) : eos_dP(rho_guess.v, Temp.v, phase, 0);
        reset = (bg || d_guess < T(0));
        if (reset) {
            rho[0] = T(mmol / V0) + Pg / T(1E3);
        } else {
            rho[0] = +rho_guess;
        }
        if (below_P0) {
            f[0] = T(P0) - Pg;
            df[0] = T(0);
        } else {
            p0 = eos_press(rho[0].v, Temp.v, phase);
            f[0] = p0 - Pg;
            df[0] = eos_dP(rho[0].v, Temp.v, phase, 0);
        }
        for (int i = 0; i < max_iter; ++i) {
            bn[i] = !(df[i].v == T(0));
            if (bn[i]) {
                rhoN[i] = rho[i] - f[i] / df[i];
                if (below_P0) {
                    fN[i] = T(P0) - Pg;
                    dfN[i] = T(0);
                } else {
                    pN[i] = eos_press(rhoN[i].v, Temp.v, phase);
                    fN[i] = pN[i] - Pg;
                    dfN[i] = eos_dP(rhoN[i].v, Temp.v, phase, 0);
                }
            } else {
                rhoN[i] = +rho[i];
                fN[i] = +f[i];
                dfN[i] = +df[i];
            }
            blo[i] = (rhoN[i].v < T(0.95) * rho[i].v);
            bhi[i] = (rhoN[i].v > T(1.05) * rho[i].v);
            if (blo[i]) {
                rho[i + 1] = T(0.95) * rho[i];
                if (below_P0) {
                    f[i + 1] = T(P0) - Pg;
                    df[i + 1] = T(0);
                } else {
                    pL[i] = eos_press(rho[i + 1].v, Temp.v, phase);
                    f[i + 1] = pL[i] - Pg;
                    df[i + 1] = eos_dP(rho[i + 1].v, Temp.v, phase, 0);
                }
            } else if (bhi[i]) {
                rho[i + 1] = T(1.05) * rho[i];
                if (below_P0) {
                    f[i + 1] = T(P0) - Pg;
                    df[i + 1] = T(0);
                } else {
                    pL[i] = eos_press(rho[i + 1].v, Temp.v, phase);
                    f[i + 1] = pL[i] - Pg;
                    df[i + 1] = eos_dP(rho[i + 1].v, Temp.v, phase, 0);
                }
            } else {
                rho[i + 1] = +rhoN[i];
                f[i + 1] = +fN[i];
                df[i + 1] = +dfN[i];
            }
            cv[i] = (aad::abs(rho[i + 1].v - rho[i].v) < T(eps_abs) + T(rho_eps_rel) * aad::abs(rho[i + 1].v)
                     || rho[i + 1].v == rho[i].v);
            if (cv[i] || !magrathea_finite(rho[i + 1].v)) { n = i + 1; break; }
        }
        bfail = (!magrathea_finite(rho[n].v) || !cv[n - 1]);
        if (bfail) {
            out = T(NAN);
        } else {
            out = +rho[n];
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
            adj(out) = +rho[n];
        }
        for (int i = n - 1; i >= 0; --i) {
            if (blo[i]) {
                if (below_P0) {
                    adj(df[i + 1]) = T(0);
                    adj(f[i + 1]) = T(P0) - Pg;
                } else {
                    eos_dP_adj(rho[i + 1], Temp, phase, 0, df[i + 1]);
                    adj(f[i + 1]) = pL[i] - Pg;
                    eos_press_adj(rho[i + 1], Temp, phase, pL[i]);
                }
                adj(rho[i + 1]) = T(0.95) * rho[i];
            } else if (bhi[i]) {
                if (below_P0) {
                    adj(df[i + 1]) = T(0);
                    adj(f[i + 1]) = T(P0) - Pg;
                } else {
                    eos_dP_adj(rho[i + 1], Temp, phase, 0, df[i + 1]);
                    adj(f[i + 1]) = pL[i] - Pg;
                    eos_press_adj(rho[i + 1], Temp, phase, pL[i]);
                }
                adj(rho[i + 1]) = T(1.05) * rho[i];
            } else {
                adj(df[i + 1]) = +dfN[i];
                adj(f[i + 1]) = +fN[i];
                adj(rho[i + 1]) = +rhoN[i];
            }
            if (bn[i]) {
                if (below_P0) {
                    adj(dfN[i]) = T(0);
                    adj(fN[i]) = T(P0) - Pg;
                } else {
                    eos_dP_adj(rhoN[i], Temp, phase, 0, dfN[i]);
                    adj(fN[i]) = pN[i] - Pg;
                    eos_press_adj(rhoN[i], Temp, phase, pN[i]);
                }
                adj(rhoN[i]) = rho[i] - f[i] / df[i];
            } else {
                adj(dfN[i]) = +df[i];
                adj(fN[i]) = +f[i];
                adj(rhoN[i]) = +rho[i];
            }
        }
        if (below_P0) {
            adj(df[0]) = T(0);
            adj(f[0]) = T(P0) - Pg;
        } else {
            eos_dP_adj(rho[0], Temp, phase, 0, df[0]);
            adj(f[0]) = p0 - Pg;
            eos_press_adj(rho[0], Temp, phase, p0);
        }
        if (reset) {
            adj(rho[0]) = T(mmol / V0) + Pg / T(1E3);
        } else {
            adj(rho[0]) = +rho_guess;
        }
        adj(Pg) = P / T(1E10);
    }
}
