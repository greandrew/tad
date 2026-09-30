// src/adjoint/eos_density_adj.hpp — adjoint of src/forward/tierC/eos_density.hpp::eos_density (derived via derive-adjoint).
// P, the temperature and rho_guess are differentiated; phase is an R7 control integer in the same position. The
// forward's temperature parameter T is renamed Temp here (T is the adjoint's scalar template parameter). The phase
// table is R7 (plain double/bool, the forward's types) in SSA form: every switch arm, default included, assigns every
// overridden table local once with the forward's value (its initialiser where the case does not override it); T0,
// alpha1 and xi are never overridden and are single const doubles. The early returns are the recorded chain b0, b1 (from
// P.v, Temp.v, up front), then the main arm; the post-loop return is the chain b_fail, b_exp (b_exp depends on phase and
// Temp.v only and is recorded up front with b0, b1). below_P0, reset and b_fail depend on main-arm values: they are
// declared ahead of the chain and recorded once inside the main arm (R4). The start test's slope d_guess only decides
// reset: it is not differentiated, eos_dP is called on values there (R7) and has no reverse statement. The Newton
// iteration is a bounded loop (R5, cap max_iter): rho[i], f[i], df[i] are the loop state at the start of iteration i
// (the forward's rho0 is rho[i], no copy); rn[i], fn[i], dfn[i] the state after the Newton step (value copies +x when
// df == 0); rho[i + 1], f[i + 1], df[i + 1] after the step limit (value copies +x when not limited). Each f is
// pr - Pg with pr = eos_press(...) its own SSA local, each df = eos_dP(...) directly (composite calls, §4). The
// branches df != 0 and the lo / hi step limit are recorded per iteration in nz[i], lo[i], hi[i]; the convergence test
// cv[i] and the exit are decided on .v, and the executed count is recorded in n (R5).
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
    // TBR: rho_eps_rel, eps_abs, max_iter, mFe, mSi, mMg, mO, T0, alpha1, xi R7 constants; mmol, V0, P0, expansion, K0, K0p, alpha0 R7 phase table; b0, b1 (stmts 1-2) recorded once from P.v, Temp.v, live (R4); b_exp (stmt 3) recorded once from expansion, Temp.v, live (R4); Pg (stmt 4) live; below_P0 (stmt 5) recorded once from Pg.v, live (R4); bg, d_guess (stmt 6) R7, read in the forward sweep only; reset (stmt 6) recorded once, live (R4); rho[0], pr[0], f[0], df[0] (stmts 7-10) live; rn[i], prn[i], fn[i], dfn[i] (stmts 12-15) stored per iteration (R5); rho[i + 1], pr[i + 1], f[i + 1], df[i + 1] (stmts 17-20) stored per iteration (R5); nz[i], lo[i], hi[i] (stmts 11, 16) recorded per iteration from .v, live (R4, R5); cv[i] (stmt 21) R7, read in the forward sweep only; n (stmt 21) recorded (R5); b_fail (stmt 22) recorded once from rho[n].v and cv[n - 1], live (R4); no external state written, no snapshot
    // ARGS: P private; Temp private; rho_guess private
    // ---- forward sweep ----
    constexpr double rho_eps_rel = 1E-11;
    constexpr double eps_abs = 1E-16;
    constexpr int max_iter = 100;
    constexpr double mFe = 55.845;
    constexpr double mSi = 28.0855;
    constexpr double mMg = 24.305;
    constexpr double mO = 15.999;
    const double T0 = 300.0;
    const double alpha1 = 0.0;
    const double xi = 0.0;
    double mmol, V0, P0, K0, K0p, alpha0;
    bool expansion;
    switch (phase) {
    case 0: mmol = mFe; V0 = mFe / 8.43; P0 = 0.0; expansion = false; K0 = NAN; K0p = NAN; alpha0 = NAN; break;
    case 1: mmol = mFe; V0 = 7.957; P0 = 1E-4; expansion = false; K0 = NAN; K0p = NAN; alpha0 = NAN; break;
    case 2: mmol = 2 * mMg + mSi + 4 * mO; V0 = 43.67; P0 = 0.0; expansion = false; K0 = NAN; K0p = NAN; alpha0 = NAN; break;
    case 3: mmol = 2 * mMg + mSi + 4 * mO; V0 = 40.54; P0 = 0.0; expansion = false; K0 = NAN; K0p = NAN; alpha0 = NAN; break;
    case 4: mmol = 2 * mMg + mSi + 4 * mO; V0 = 39.5; P0 = 0.0; expansion = false; K0 = NAN; K0p = NAN; alpha0 = NAN; break;
    case 5: mmol = mMg + mSi + 3 * mO; V0 = 25.206; P0 = -11.2; expansion = false; K0 = NAN; K0p = NAN; alpha0 = NAN; break;
    case 6: mmol = mMg + mSi + 3 * mO; V0 = 24.73; P0 = 0.0; expansion = false; K0 = NAN; K0p = NAN; alpha0 = NAN; break;
    case 7: mmol = 18.01528; V0 = 19.56; P0 = 0.0; expansion = false; K0 = NAN; K0p = NAN; alpha0 = NAN; break;
    case 8: mmol = 18.01528; V0 = 14.17; P0 = 0.0; expansion = false; K0 = NAN; K0p = NAN; alpha0 = NAN; break;
    case 9: mmol = 18.01528; V0 = 14.17; P0 = 0.0; expansion = true; K0 = 14.05; K0p = 4; alpha0 = 146.; break;
    case 10: mmol = 18.01528; V0 = 12.49; P0 = 0.0; expansion = true; K0 = 20.15; K0p = 4; alpha0 = 115.8; break;
    case 11: mmol = 18.01528; V0 = 10.18; P0 = 0.0; expansion = false; K0 = NAN; K0p = NAN; alpha0 = NAN; break;
    default: mmol = NAN; V0 = NAN; P0 = 0.0; expansion = false; K0 = NAN; K0p = NAN; alpha0 = NAN; break;
    }
    const bool b0 = (!magrathea_finite(P.v) || !magrathea_finite(Temp.v));
    const bool b1 = (P.v < T(0) || P.v > T(1E16));
    const bool b_exp = (expansion && Temp.v > T(T0));
    bool below_P0;
    bool reset;
    bool b_fail;
    int n = max_iter;
    aad::ad<T> Pg;
    aad::ad<T> rho[max_iter + 1];
    aad::ad<T> pr[max_iter + 1];
    aad::ad<T> f[max_iter + 1];
    aad::ad<T> df[max_iter + 1];
    aad::ad<T> rn[max_iter];
    aad::ad<T> prn[max_iter];
    aad::ad<T> fn[max_iter];
    aad::ad<T> dfn[max_iter];
    bool nz[max_iter];
    bool lo[max_iter];
    bool hi[max_iter];
    bool cv[max_iter];
    if (b0) {
        out = T(NAN);
    } else if (b1) {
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
            pr[0] = eos_press(rho[0].v, Temp.v, phase);
            f[0] = pr[0] - Pg;
            df[0] = eos_dP(rho[0].v, Temp.v, phase, 0);
        }
        for (int i = 0; i < max_iter; ++i) {
            nz[i] = !(df[i].v == T(0));
            if (nz[i]) {
                rn[i] = rho[i] - f[i] / df[i];
                if (below_P0) {
                    fn[i] = T(P0) - Pg;
                    dfn[i] = T(0);
                } else {
                    prn[i] = eos_press(rn[i].v, Temp.v, phase);
                    fn[i] = prn[i] - Pg;
                    dfn[i] = eos_dP(rn[i].v, Temp.v, phase, 0);
                }
            } else {
                rn[i] = +rho[i];
                fn[i] = +f[i];
                dfn[i] = +df[i];
            }
            lo[i] = (rn[i].v < T(0.95) * rho[i].v);
            hi[i] = (rn[i].v > T(1.05) * rho[i].v);
            if (lo[i]) {
                rho[i + 1] = T(0.95) * rho[i];
                if (below_P0) {
                    f[i + 1] = T(P0) - Pg;
                    df[i + 1] = T(0);
                } else {
                    pr[i + 1] = eos_press(rho[i + 1].v, Temp.v, phase);
                    f[i + 1] = pr[i + 1] - Pg;
                    df[i + 1] = eos_dP(rho[i + 1].v, Temp.v, phase, 0);
                }
            } else if (hi[i]) {
                rho[i + 1] = T(1.05) * rho[i];
                if (below_P0) {
                    f[i + 1] = T(P0) - Pg;
                    df[i + 1] = T(0);
                } else {
                    pr[i + 1] = eos_press(rho[i + 1].v, Temp.v, phase);
                    f[i + 1] = pr[i + 1] - Pg;
                    df[i + 1] = eos_dP(rho[i + 1].v, Temp.v, phase, 0);
                }
            } else {
                rho[i + 1] = +rn[i];
                f[i + 1] = +fn[i];
                df[i + 1] = +dfn[i];
            }
            cv[i] = (aad::abs(rho[i + 1].v - rho[i].v) < T(eps_abs) + T(rho_eps_rel) * aad::abs(rho[i + 1].v)
                     || rho[i + 1].v == rho[i].v);
            if (cv[i] || !magrathea_finite(rho[i + 1].v)) { n = i + 1; break; }
        }
        b_fail = (!magrathea_finite(rho[n].v) || !cv[n - 1]);
        if (b_fail) {
            out = T(NAN);
        } else if (b_exp) {
            out = rho[n] * aad::exp(T(-1E-6) * aad::pow(T(1) + T(K0p) * Pg / T(K0), T(-xi))
                                    * (T(alpha0) * (Temp - T(T0)) + T(0.5 * alpha1) * (Temp * Temp - T(T0 * T0))));
        } else {
            out = +rho[n];
        }
    }
    // ---- reverse sweep ----
    if (b0) {
        adj(out) = T(NAN);
    } else if (b1) {
        adj(out) = T(NAN);
    } else {
        if (b_fail) {
            adj(out) = T(NAN);
        } else if (b_exp) {
            adj(out) = rho[n] * aad::exp(T(-1E-6) * aad::pow(T(1) + T(K0p) * Pg / T(K0), T(-xi))
                                         * (T(alpha0) * (Temp - T(T0)) + T(0.5 * alpha1) * (Temp * Temp - T(T0 * T0))));
        } else {
            adj(out) = +rho[n];
        }
        for (int i = n - 1; i >= 0; --i) {
            if (lo[i]) {
                if (below_P0) {
                    adj(df[i + 1]) = T(0);
                    adj(f[i + 1]) = T(P0) - Pg;
                } else {
                    eos_dP_adj(rho[i + 1], Temp, phase, 0, df[i + 1]);
                    adj(f[i + 1]) = pr[i + 1] - Pg;
                    eos_press_adj(rho[i + 1], Temp, phase, pr[i + 1]);
                }
                adj(rho[i + 1]) = T(0.95) * rho[i];
            } else if (hi[i]) {
                if (below_P0) {
                    adj(df[i + 1]) = T(0);
                    adj(f[i + 1]) = T(P0) - Pg;
                } else {
                    eos_dP_adj(rho[i + 1], Temp, phase, 0, df[i + 1]);
                    adj(f[i + 1]) = pr[i + 1] - Pg;
                    eos_press_adj(rho[i + 1], Temp, phase, pr[i + 1]);
                }
                adj(rho[i + 1]) = T(1.05) * rho[i];
            } else {
                adj(df[i + 1]) = +dfn[i];
                adj(f[i + 1]) = +fn[i];
                adj(rho[i + 1]) = +rn[i];
            }
            if (nz[i]) {
                if (below_P0) {
                    adj(dfn[i]) = T(0);
                    adj(fn[i]) = T(P0) - Pg;
                } else {
                    eos_dP_adj(rn[i], Temp, phase, 0, dfn[i]);
                    adj(fn[i]) = prn[i] - Pg;
                    eos_press_adj(rn[i], Temp, phase, prn[i]);
                }
                adj(rn[i]) = rho[i] - f[i] / df[i];
            } else {
                adj(dfn[i]) = +df[i];
                adj(fn[i]) = +f[i];
                adj(rn[i]) = +rho[i];
            }
        }
        if (below_P0) {
            adj(df[0]) = T(0);
            adj(f[0]) = T(P0) - Pg;
        } else {
            eos_dP_adj(rho[0], Temp, phase, 0, df[0]);
            adj(f[0]) = pr[0] - Pg;
            eos_press_adj(rho[0], Temp, phase, pr[0]);
        }
        if (reset) {
            adj(rho[0]) = T(mmol / V0) + Pg / T(1E3);
        } else {
            adj(rho[0]) = +rho_guess;
        }
        adj(Pg) = P / T(1E10);
    }
}
