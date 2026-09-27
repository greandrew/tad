// src/adjoint/eos_density_adj.hpp — adjoint of src/forward/tierC/eos_density.hpp::eos_density (derived via derive-adjoint).
// P, the temperature and rho_guess are differentiated; phase is an R7 control integer in the same position. The forward's
// temperature parameter T is renamed Temp here (T is the adjoint's scalar template parameter). The phase table (mmol, V0,
// P0) is R7 in SSA form: every switch arm, default included, assigns each of them once with the forward's value. The two
// early NaN returns are one if / else if / else chain on b0, b1; below_P0 (Pg.v < P0, taken as P.v / T(1E10), the value of
// Pg bitwise) and the start-point decision reset are recorded up front from .v (R4). d_guess feeds only the predicate reset,
// so it is a plain T (R7) evaluated with eos_dP on values and has no reverse statement. The Newton loop is bounded (R5, cap
// max_iter = 100): per iteration i, (r[i], f[i], df[i]) is the state entering it, (rn[i], fn[i], dfn[i]) the state after
// the Newton block (value copies +x when df == 0, R8), and (r[i+1], f[i+1], df[i+1]) the state after the step limit
// (copies when no limit applies). The branch decisions bn, blo, bhi and the convergence flag cv are recorded per iteration;
// n records the executed count, and bf the final NaN decision. bf is declared ahead of the chain so both sweeps see it.
// eos_press and eos_dP are called on values in the forward sweep and eos_press_adj / eos_dP_adj at the mirrored
// positions, on the SSA locals that hold their arguments (composite call, §4).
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
    // TBR: rho_eps_rel, eps_abs, max_iter, mFe, mSi, mMg, mO R7 constants (stmt 0); mmol, V0, P0 R7 constants (stmt 1); b0, b1, below_P0, b_rg, reset recorded once (R4); d_guess R7, forward sweep only (stmt 2); Pg (stmt 3) live; p0 (stmt 5) live; r[i], f[i], df[i], rn[i], fn[i], dfn[i], pn[i], pc[i] stored per iteration, bn[i], blo[i], bhi[i], cv[i] recorded per iteration, n recorded (R5); bf recorded once (R4)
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
    const bool b0 = (!magrathea_finite(P.v) || !magrathea_finite(Temp.v));
    const bool b1 = (P.v < T(0) || P.v > T(1E16));
    const bool below_P0 = (P.v / T(1E10) < T(P0));
    const bool b_rg = (rho_guess.v < T(0.5) || !magrathea_finite(rho_guess.v));
    const T d_guess = (b_rg || below_P0) ? T(0) : eos_dP(rho_guess.v, Temp.v, phase, 0);
    const bool reset = (b_rg || d_guess < T(0));
    aad::ad<T> Pg;
    aad::ad<T> p0;
    aad::ad<T> r[max_iter + 1];
    aad::ad<T> f[max_iter + 1];
    aad::ad<T> df[max_iter + 1];
    aad::ad<T> rn[max_iter];
    aad::ad<T> fn[max_iter];
    aad::ad<T> dfn[max_iter];
    aad::ad<T> pn[max_iter];
    aad::ad<T> pc[max_iter];
    bool bn[max_iter];
    bool blo[max_iter];
    bool bhi[max_iter];
    bool cv[max_iter];
    int n = max_iter;
    bool bf = false;
    if (b0) {
        out = T(NAN);
    } else if (b1) {
        out = T(NAN);
    } else {
        Pg = P / T(1E10);
        if (reset) {
            r[0] = T(mmol / V0) + Pg / T(1E3);
        } else {
            r[0] = +rho_guess;
        }
        if (below_P0) {
            f[0] = T(P0) - Pg;
            df[0] = T(0);
        } else {
            p0 = eos_press(r[0].v, Temp.v, phase);
            f[0] = p0 - Pg;
            df[0] = eos_dP(r[0].v, Temp.v, phase, 0);
        }
        for (int i = 0; i < max_iter; ++i) {
            bn[i] = !(df[i].v == T(0));
            if (bn[i]) {
                rn[i] = r[i] - f[i] / df[i];
                if (below_P0) {
                    fn[i] = T(P0) - Pg;
                    dfn[i] = T(0);
                } else {
                    pn[i] = eos_press(rn[i].v, Temp.v, phase);
                    fn[i] = pn[i] - Pg;
                    dfn[i] = eos_dP(rn[i].v, Temp.v, phase, 0);
                }
            } else {
                rn[i] = +r[i];
                fn[i] = +f[i];
                dfn[i] = +df[i];
            }
            blo[i] = (rn[i].v < T(0.95) * r[i].v);
            bhi[i] = (rn[i].v > T(1.05) * r[i].v);
            if (blo[i]) {
                r[i + 1] = T(0.95) * r[i];
                if (below_P0) {
                    f[i + 1] = T(P0) - Pg;
                    df[i + 1] = T(0);
                } else {
                    pc[i] = eos_press(r[i + 1].v, Temp.v, phase);
                    f[i + 1] = pc[i] - Pg;
                    df[i + 1] = eos_dP(r[i + 1].v, Temp.v, phase, 0);
                }
            } else if (bhi[i]) {
                r[i + 1] = T(1.05) * r[i];
                if (below_P0) {
                    f[i + 1] = T(P0) - Pg;
                    df[i + 1] = T(0);
                } else {
                    pc[i] = eos_press(r[i + 1].v, Temp.v, phase);
                    f[i + 1] = pc[i] - Pg;
                    df[i + 1] = eos_dP(r[i + 1].v, Temp.v, phase, 0);
                }
            } else {
                r[i + 1] = +rn[i];
                f[i + 1] = +fn[i];
                df[i + 1] = +dfn[i];
            }
            cv[i] = (aad::abs(r[i + 1].v - r[i].v) < T(eps_abs) + T(rho_eps_rel) * aad::abs(r[i + 1].v) || r[i + 1].v == r[i].v);
            if (cv[i] || !magrathea_finite(r[i + 1].v)) { n = i + 1; break; }
        }
        bf = (!magrathea_finite(r[n].v) || !cv[n - 1]);
        if (bf) {
            out = T(NAN);
        } else {
            out = +r[n];
        }
    }
    // ---- reverse sweep ----
    if (b0) {
        adj(out) = T(NAN);
    } else if (b1) {
        adj(out) = T(NAN);
    } else {
        if (bf) {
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
                    adj(f[i + 1]) = pc[i] - Pg;
                    eos_press_adj(r[i + 1], Temp, phase, pc[i]);
                }
                adj(r[i + 1]) = T(0.95) * r[i];
            } else if (bhi[i]) {
                if (below_P0) {
                    adj(df[i + 1]) = T(0);
                    adj(f[i + 1]) = T(P0) - Pg;
                } else {
                    eos_dP_adj(r[i + 1], Temp, phase, 0, df[i + 1]);
                    adj(f[i + 1]) = pc[i] - Pg;
                    eos_press_adj(r[i + 1], Temp, phase, pc[i]);
                }
                adj(r[i + 1]) = T(1.05) * r[i];
            } else {
                adj(df[i + 1]) = +dfn[i];
                adj(f[i + 1]) = +fn[i];
                adj(r[i + 1]) = +rn[i];
            }
            if (bn[i]) {
                if (below_P0) {
                    adj(dfn[i]) = T(0);
                    adj(fn[i]) = T(P0) - Pg;
                } else {
                    eos_dP_adj(rn[i], Temp, phase, 0, dfn[i]);
                    adj(fn[i]) = pn[i] - Pg;
                    eos_press_adj(rn[i], Temp, phase, pn[i]);
                }
                adj(rn[i]) = r[i] - f[i] / df[i];
            } else {
                adj(dfn[i]) = +df[i];
                adj(fn[i]) = +f[i];
                adj(rn[i]) = +r[i];
            }
        }
        if (below_P0) {
            adj(df[0]) = T(0);
            adj(f[0]) = T(P0) - Pg;
        } else {
            eos_dP_adj(r[0], Temp, phase, 0, df[0]);
            adj(f[0]) = p0 - Pg;
            eos_press_adj(r[0], Temp, phase, p0);
        }
        if (reset) {
            adj(r[0]) = T(mmol / V0) + Pg / T(1E3);
        } else {
            adj(r[0]) = +rho_guess;
        }
        adj(Pg) = P / T(1E10);
    }
}
