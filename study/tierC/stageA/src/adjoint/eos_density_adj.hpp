// src/adjoint/eos_density_adj.hpp — adjoint of src/forward/tierC/eos_density.hpp::eos_density (derived via derive-adjoint).
// P, the temperature and rho_guess are differentiated; phase is an R7 control integer in the same position. The forward's
// temperature parameter T is renamed Temp here (T is the adjoint's scalar template parameter). The phase table (mmol,
// V0, P0) is R7 in SSA form: every switch arm, default included, assigns each table local exactly once with the
// forward's value (its initialiser where the forward's case does not set it). The forward's two early NaN returns are
// one if / else if chain on b_in, b_rng, recorded up front from values; the rest of the forward is the final arm, and
// its locals are declared ahead of the chain. d_guess only decides the predicate reset, so it is a plain T (R7) and its
// eos_dP call has no mirror. The Newton iteration is a bounded loop (R5) with the forward's cap max_iter: iteration i
// maps rho, f, df at its start (rho[i], f[i], df[i]) to rho[i + 1], f[i + 1], df[i + 1]; the forward's rho0 is rho0[i];
// the Newton stage's rho, f, df are rn[i], fn[i], dfn[i] (value copies +x in the zero-slope arm, R8); the eos_press
// results are the SSA locals p0 (start), pn[i] (Newton stage) and pl[i] (limited point). The forward's iter / converged
// bookkeeping is the recorded count n and cv[i]; the final test reads cv[n - 1]. eos_press and eos_dP are called on
// values in the forward sweep and eos_press_adj / eos_dP_adj at the mirrored positions (composite call, §4).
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
    // TBR: rho_eps_rel (stmt 1) R7 constant; eps_abs (stmt 2) R7 constant; max_iter (stmt 3) R7 constant, loop cap (R5); mFe (stmt 4) R7 constant; mSi (stmt 5) R7 constant; mMg (stmt 6) R7 constant; mO (stmt 7) R7 constant; mmol (stmt 8) R7 constant; V0 (stmt 8) R7 constant; P0 (stmt 8) R7 constant; b_in (stmt 9) recorded once (R4); b_rng (stmt 10) recorded once (R4); Pg (stmt 13) live; below_P0 (stmt 14) recorded once (R4); b_guess (stmt 15) recorded once (R4); d_guess (stmt 17) R7, read in the forward sweep only; reset (stmts 16, 18) recorded once (R4); rho[0] (stmt 19) live; p0 (stmt 20) live; f[0] (stmt 21) live; df[0] (stmt 22) live; rho0[i] (stmt 23) stored per iteration (R5); bN[i] (stmt 24) recorded per iteration (R4, R5); rn[i] (stmt 25) stored per iteration (R5); pn[i] (stmt 26) stored per iteration (R5); fn[i] (stmt 27) stored per iteration (R5); dfn[i] (stmt 28) stored per iteration (R5); bl[i] (stmt 29) recorded per iteration (R4, R5); bh[i] (stmt 30) recorded per iteration (R4, R5); rho[i + 1] (stmt 31) stored per iteration (R5); pl[i] (stmt 32) stored per iteration (R5); f[i + 1] (stmt 33) stored per iteration (R5); df[i + 1] (stmt 34) stored per iteration (R5); cv[i] (stmt 35) recorded per iteration (R4, R5); n (stmt 36) recorded (R5); b_fail (stmt 37) recorded once (R4)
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
    const bool b_in = (!magrathea_finite(P.v) || !magrathea_finite(Temp.v));
    const bool b_rng = (P.v < T(0) || P.v > T(1E16));
    aad::ad<T> Pg;
    bool below_P0;
    bool b_guess;
    bool reset;
    aad::ad<T> rho[max_iter + 1];
    aad::ad<T> p0;
    aad::ad<T> f[max_iter + 1];
    aad::ad<T> df[max_iter + 1];
    aad::ad<T> rho0[max_iter];
    bool bN[max_iter];
    aad::ad<T> rn[max_iter];
    aad::ad<T> pn[max_iter];
    aad::ad<T> fn[max_iter];
    aad::ad<T> dfn[max_iter];
    bool bl[max_iter];
    bool bh[max_iter];
    aad::ad<T> pl[max_iter];
    bool cv[max_iter];
    int n = max_iter;
    bool b_fail;
    if (b_in) {
        out = T(NAN);
    } else if (b_rng) {
        out = T(NAN);
    } else {
        Pg = P / T(1E10);
        below_P0 = (Pg.v < T(P0));
        b_guess = (rho_guess.v < T(0.5) || !magrathea_finite(rho_guess.v));
        if (b_guess) {
            reset = true;
        } else {
            T d_guess;
            if (below_P0) {
                d_guess = T(0);
            } else {
                d_guess = eos_dP(rho_guess.v, Temp.v, phase, 0);
            }
            reset = (d_guess < T(0));
        }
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
            rho0[i] = +rho[i];
            bN[i] = !(df[i].v == T(0));
            if (bN[i]) {
                rn[i] = rho0[i] - f[i] / df[i];
                if (below_P0) {
                    fn[i] = T(P0) - Pg;
                    dfn[i] = T(0);
                } else {
                    pn[i] = eos_press(rn[i].v, Temp.v, phase);
                    fn[i] = pn[i] - Pg;
                    dfn[i] = eos_dP(rn[i].v, Temp.v, phase, 0);
                }
            } else {
                rn[i] = +rho0[i];
                fn[i] = +f[i];
                dfn[i] = +df[i];
            }
            bl[i] = (rn[i].v < T(0.95) * rho0[i].v);
            bh[i] = (rn[i].v > T(1.05) * rho0[i].v);
            if (bl[i]) {
                rho[i + 1] = T(0.95) * rho0[i];
                if (below_P0) {
                    f[i + 1] = T(P0) - Pg;
                    df[i + 1] = T(0);
                } else {
                    pl[i] = eos_press(rho[i + 1].v, Temp.v, phase);
                    f[i + 1] = pl[i] - Pg;
                    df[i + 1] = eos_dP(rho[i + 1].v, Temp.v, phase, 0);
                }
            } else if (bh[i]) {
                rho[i + 1] = T(1.05) * rho0[i];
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
            cv[i] = (aad::abs(rho[i + 1].v - rho0[i].v) < T(eps_abs) + T(rho_eps_rel) * aad::abs(rho[i + 1].v)
                     || rho[i + 1].v == rho0[i].v);
            if (cv[i] || !magrathea_finite(rho[i + 1].v)) { n = i + 1; break; }
        }
        b_fail = (!magrathea_finite(rho[n].v) || !cv[n - 1]);
        if (b_fail) {
            out = T(NAN);
        } else {
            out = +rho[n];
        }
    }
    // ---- reverse sweep ----
    if (b_in) {
        adj(out) = T(NAN);
    } else if (b_rng) {
        adj(out) = T(NAN);
    } else {
        if (b_fail) {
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
                adj(rho[i + 1]) = T(0.95) * rho0[i];
            } else if (bh[i]) {
                if (below_P0) {
                    adj(df[i + 1]) = T(0);
                    adj(f[i + 1]) = T(P0) - Pg;
                } else {
                    eos_dP_adj(rho[i + 1], Temp, phase, 0, df[i + 1]);
                    adj(f[i + 1]) = pl[i] - Pg;
                    eos_press_adj(rho[i + 1], Temp, phase, pl[i]);
                }
                adj(rho[i + 1]) = T(1.05) * rho0[i];
            } else {
                adj(df[i + 1]) = +dfn[i];
                adj(f[i + 1]) = +fn[i];
                adj(rho[i + 1]) = +rn[i];
            }
            if (bN[i]) {
                if (below_P0) {
                    adj(dfn[i]) = T(0);
                    adj(fn[i]) = T(P0) - Pg;
                } else {
                    eos_dP_adj(rn[i], Temp, phase, 0, dfn[i]);
                    adj(fn[i]) = pn[i] - Pg;
                    eos_press_adj(rn[i], Temp, phase, pn[i]);
                }
                adj(rn[i]) = rho0[i] - f[i] / df[i];
            } else {
                adj(dfn[i]) = +df[i];
                adj(fn[i]) = +f[i];
                adj(rn[i]) = +rho0[i];
            }
            adj(rho0[i]) = +rho[i];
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
