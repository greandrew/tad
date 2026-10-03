// src/adjoint/eos_density_adj.hpp — adjoint of src/forward/tierC/eos_density.hpp::eos_density (derived via derive-adjoint).
// P, the temperature and rho_guess are differentiated; phase is an R7 control integer in the same position. The forward's
// temperature parameter T is renamed Temp here (T is the adjoint's scalar template parameter). The phase table
// (mmol, V0, P0) is R7 in SSA form: every switch arm, default included, assigns each once with the forward's value (its
// initialiser where the forward's case does not override it). The two early NaN returns are the arms b0, b1 of one
// if / else if chain recorded up front from input values; the rest of the body is the final else arm, and its locals
// are declared ahead of the chain (control locals below_P0, reset, bfail are assigned once, in that arm). The start-point
// slope d_guess only feeds the reset predicate: it is R7, eos_dP on values, with no reverse statement. The Newton
// do-while is a bounded loop (R5) with the forward's cap max_iter: the forward's iterate rho, residual f and slope df are
// the per-iteration arrays rho[i], f[i], df[i] (state at the start of iteration i, the forward's rho0 = rho[i]); the
// Newton step's result is rn[i], fn[i], dfn[i] (value copies +rho[i], +f[i], +df[i] when the slope is zero, R8), and the
// step-limited result is rho[i + 1], f[i + 1], df[i + 1] (copies of rn[i], fn[i], dfn[i] when not limited). The branches
// on df == 0, the two limits and the convergence test are recorded per iteration in bn[i], bl[i], bh[i], cv[i] (R4),
// below_P0 once; the executed count n replaces the forward's iter, and cv[n - 1] its converged. eos_press and eos_dP
// are called on values in the forward sweep and eos_press_adj / eos_dP_adj at the mirrored positions, on the SSA locals
// rho[0], rn[i], rho[i + 1] that hold their arguments (composite call, §4); pe, pn[i], pl[i] hold eos_press's value.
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
    // TBR: rho_eps_rel (stmt 1) R7 constant; eps_abs (stmt 2) R7 constant; max_iter (stmt 3) R7 constant; mFe (stmt 4) R7 constant; mSi (stmt 5) R7 constant; mMg (stmt 6) R7 constant; mO (stmt 7) R7 constant; mmol (stmt 8) R7 constant; V0 (stmt 8) R7 constant; P0 (stmt 8) R7 constant; b0 (stmt 9) recorded once (R4); b1 (stmt 10) recorded once (R4); Pg (stmt 11) live; below_P0 (stmt 12) recorded once (R4); bg (stmt 13) recorded once (R4); d_guess (stmt 14) R7, read in the forward sweep only; reset (stmt 15) recorded once (R4); rho[0] (stmt 16) live; pe (stmt 17) live; f[0] (stmt 18) live; df[0] (stmt 19) live; bn[i] (stmt 20) recorded per iteration (R4); rn[i], pn[i], fn[i], dfn[i] (stmts 21-24) stored per iteration (R5); bl[i], bh[i] (stmts 25-26) recorded per iteration (R4); rho[i + 1], pl[i], f[i + 1], df[i + 1] (stmts 27-30) stored per iteration (R5); cv[i] (stmt 31) recorded per iteration (R4); n (stmt 32) recorded (R5); bfail (stmt 33) recorded once (R4)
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
    bool below_P0;
    bool bg;
    T d_guess;
    bool reset;
    aad::ad<T> Pg;
    aad::ad<T> pe;
    aad::ad<T> rho[max_iter + 1];
    aad::ad<T> f[max_iter + 1];
    aad::ad<T> df[max_iter + 1];
    aad::ad<T> rn[max_iter];
    aad::ad<T> pn[max_iter];
    aad::ad<T> fn[max_iter];
    aad::ad<T> dfn[max_iter];
    aad::ad<T> pl[max_iter];
    bool bn[max_iter];
    bool bl[max_iter];
    bool bh[max_iter];
    bool cv[max_iter];
    int n = max_iter;
    bool bfail;
    if (b0) {
        out = T(NAN);
    } else if (b1) {
        out = T(NAN);
    } else {
        Pg = P / T(1E10);
        below_P0 = (Pg.v < T(P0));
        bg = (rho_guess.v < T(0.5) || !magrathea_finite(rho_guess.v));
        d_guess = (bg || below_P0) ? T(0) : eos_dP(rho_guess.v, Temp.v, phase, 0);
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
            pe = eos_press(rho[0].v, Temp.v, phase);
            f[0] = pe - Pg;
            df[0] = eos_dP(rho[0].v, Temp.v, phase, 0);
        }
        for (int i = 0; i < max_iter; ++i) {
            bn[i] = !(df[i].v == T(0));
            if (bn[i]) {
                rn[i] = rho[i] - f[i] / df[i];
                if (below_P0) {
                    fn[i] = T(P0) - Pg;
                    dfn[i] = T(0);
                } else {
                    pn[i] = eos_press(rn[i].v, Temp.v, phase);
                    fn[i] = pn[i] - Pg;
                    dfn[i] = eos_dP(rn[i].v, Temp.v, phase, 0);
                }
            } else {
                rn[i] = +rho[i];
                fn[i] = +f[i];
                dfn[i] = +df[i];
            }
            bl[i] = (rn[i].v < T(0.95) * rho[i].v);
            bh[i] = (rn[i].v > T(1.05) * rho[i].v);
            if (bl[i]) {
                rho[i + 1] = T(0.95) * rho[i];
                if (below_P0) {
                    f[i + 1] = T(P0) - Pg;
                    df[i + 1] = T(0);
                } else {
                    pl[i] = eos_press(rho[i + 1].v, Temp.v, phase);
                    f[i + 1] = pl[i] - Pg;
                    df[i + 1] = eos_dP(rho[i + 1].v, Temp.v, phase, 0);
                }
            } else if (bh[i]) {
                rho[i + 1] = T(1.05) * rho[i];
                if (below_P0) {
                    f[i + 1] = T(P0) - Pg;
                    df[i + 1] = T(0);
                } else {
                    pl[i] = eos_press(rho[i + 1].v, Temp.v, phase);
                    f[i + 1] = pl[i] - Pg;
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
        bfail = (!magrathea_finite(rho[n].v) || !cv[n - 1]);
        if (bfail) {
            out = T(NAN);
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
        if (bfail) {
            adj(out) = T(NAN);
        } else {
            adj(out) = +rho[n];
        }
        for (int i = n - 1; i >= 0; --i) {
            if (bl[i]) {
                if (below_P0) {
                    adj(df[i + 1]) = T(0);
                    adj(f[i + 1]) = T(P0) - Pg;
                } else {
                    eos_dP_adj(rho[i + 1], Temp, phase, 0, df[i + 1]);
                    adj(f[i + 1]) = pl[i] - Pg;
                    eos_press_adj(rho[i + 1], Temp, phase, pl[i]);
                }
                adj(rho[i + 1]) = T(0.95) * rho[i];
            } else if (bh[i]) {
                if (below_P0) {
                    adj(df[i + 1]) = T(0);
                    adj(f[i + 1]) = T(P0) - Pg;
                } else {
                    eos_dP_adj(rho[i + 1], Temp, phase, 0, df[i + 1]);
                    adj(f[i + 1]) = pl[i] - Pg;
                    eos_press_adj(rho[i + 1], Temp, phase, pl[i]);
                }
                adj(rho[i + 1]) = T(1.05) * rho[i];
            } else {
                adj(df[i + 1]) = +dfn[i];
                adj(f[i + 1]) = +fn[i];
                adj(rho[i + 1]) = +rn[i];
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
            adj(f[0]) = pe - Pg;
            eos_press_adj(rho[0], Temp, phase, pe);
        }
        if (reset) {
            adj(rho[0]) = T(mmol / V0) + Pg / T(1E3);
        } else {
            adj(rho[0]) = +rho_guess;
        }
        adj(Pg) = P / T(1E10);
    }
}
