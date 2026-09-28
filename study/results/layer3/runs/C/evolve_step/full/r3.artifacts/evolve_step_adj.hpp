// src/adjoint/evolve_step_adj.hpp — adjoint of src/forward/tierC/evolve_step.hpp::evolve_step (derived via derive-adjoint).
// Host only (AAD_HOST, registry profile = "host"): the retry loop has no cap (R5 host-only form, std::deque storage).
// t0, y0[0..2], h, t1, dydt_in[0..2], rho_guess and Mtot are differentiated inputs (y0 and dydt_in pure-input arrays,
// never assigned); reuse, eps_rel (plain T), dir and phase are R7 and keep their forward positions. y[0..2],
// dydt_out[0..2] and t are pure output slots (§4): the forward writes them several times (initial copies, one
// dydt_out copy per attempt, the final writes), and in SSA each is assigned once on every path with the value it holds
// on return. h_next and status are non-differentiated outputs (§4, R7): computed from .v in the forward sweep, no
// reverse statement. The returned density is the trailing output out.
// SSA: the density guess g is g0 = rho_guess, g1 after the start (b2 records `if (magrathea_finite(r)) g = r;`, the
// reuse arm keeps g0), gl[i + 1] after attempt i; the step hs is hs[0] = h and hs[i + 1] = T(hn[i]) after retry i
// (the forward's `hs = S(hn)`, a constant), hc[i] the attempted (possibly clipped) step of attempt i. The early returns
// are recorded bools: b3 start badfunc, bf[i] attempt badfunc, rt[i] retry (the loop's `continue`); the executed number
// of attempts is n (R5), b4 = b3 || bf[n - 1] selects y = y0 and t = t0, b5 the failure status (non-differentiated).
// Composite calls (§4): hydro_rhs / rkf45_step on values in the forward sweep with plain-T value views for their array
// arguments (R7, forward sweep only, rkf45_step_adj precedent), hydro_rhs_adj / rkf45_step_adj at the mirrored
// positions; rkf45_hnew is called on values only (step-size control, not differentiated), so it has no mirror.
#pragma once
#include <deque>
#include <aad/aad.hpp>
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/forward/tierC/rkf45_step.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"
#include "src/adjoint/rkf45_step_adj.hpp"

template <class T>
AAD_HOST void evolve_step_adj(aad::ad<T>& t0, aad::ad<T> (&y0)[3], aad::ad<T>& h, aad::ad<T>& t1,
                              aad::ad<T> (&dydt_in)[3], int reuse, aad::ad<T>& rho_guess, aad::ad<T>& Mtot, T eps_rel,
                              int dir, int phase, aad::ad<T> (&y)[3], aad::ad<T> (&dydt_out)[3], aad::ad<T>& t,
                              T& h_next, int& status, aad::ad<T>& out) {
    // TBR: g0 (stmt 1) live; dt (stmt 2) live; y0_v[j], kr_v[j], k1_v[j], y1_v[j], d1_v[j], yv[j] plain-T value views (R7), forward sweep only; b1 (stmt 3) recorded once (R4); r, k1[j] (stmt 4) live, values recomputed identically by hydro_rhs_adj; b2 (stmt 5) recorded once (R4); g1 (stmt 5) live; b3 (stmt 6) recorded once (R4); gl[i], hs[i], hc[i], tn[i], y1[i][j], d1[i][j] stored per iteration (std::deque), n recorded (R5); fs[i], bf[i], rt[i] recorded per iteration (R4); e[i][j], hn[i] plain-T control values stored per iteration (R7); b4, b5 recorded once (R4)
    // ARGS: t0 private; y0 private; h private; t1 private; dydt_in private; rho_guess private; Mtot private; y private; dydt_out private; t private
    // ---- forward sweep ----
    constexpr int ok = 0;        // GSL_SUCCESS
    constexpr int failure = 1;   // GSL_FAILURE
    constexpr int badfunc = 2;   // GSL_EBADFUNC
    aad::ad<T> r;
    aad::ad<T> k1[3];
    aad::ad<T> g1;
    T y0_v[3];
    T kr_v[3];
    T k1_v[3];
    std::deque<aad::ad<T>> gl(1);
    std::deque<aad::ad<T>> hs(1);
    std::deque<aad::ad<T>> hc;
    std::deque<aad::ad<T>[3]> y1;
    std::deque<aad::ad<T>[3]> d1;
    std::deque<T[3]> e;
    std::deque<aad::ad<T>> tn;
    std::deque<T> hn;
    std::deque<bool> fs;
    std::deque<bool> bf;
    std::deque<bool> rt;
    int n = 0;
    aad::ad<T> g0 = +rho_guess;
    aad::ad<T> dt = t1 - t0;
    for (int j = 0; j < 3; ++j) { y0_v[j] = y0[j].v; }
    const bool b1 = (reuse == 0);
    if (b1) {
        r = hydro_rhs(t0.v, y0_v, Mtot.v, g0.v, dir, phase, kr_v);
        for (int j = 0; j < 3; ++j) { k1[j] = kr_v[j]; }
    } else {
        for (int j = 0; j < 3; ++j) { k1[j] = +dydt_in[j]; }
    }
    const bool b2 = b1 && magrathea_finite(r.v);
    if (b2) { g1 = +r; } else { g1 = +g0; }
    const bool b3 = b1 && !(magrathea_finite(r.v) && magrathea_finite(k1[0].v) && magrathea_finite(k1[1].v)
                            && (dir > 0 || magrathea_finite(k1[2].v)));
    if (!b3) {
        for (int j = 0; j < 3; ++j) { k1_v[j] = k1[j].v; }
        gl[0] = +g1;
        hs[0] = +h;
        for (int i = 0; ; ++i) {
            fs.emplace_back();  fs[i] = ((dt.v >= T(0) && hs[i].v > dt.v) || (dt.v < T(0) && hs[i].v < dt.v));
            hc.emplace_back();
            if (fs[i]) { hc[i] = +dt; } else { hc[i] = +hs[i]; }
            y1.emplace_back();
            e.emplace_back();
            d1.emplace_back();
            gl.emplace_back();
            T y1_v[3];
            T d1_v[3];
            gl[i + 1] = rkf45_step(t0.v, hc[i].v, y0_v, k1_v, Mtot.v, gl[i].v, dir, phase, y1_v, e[i], d1_v);
            for (int j = 0; j < 3; ++j) {
                y1[i][j] = y1_v[j];
                d1[i][j] = d1_v[j];
            }
            bf.emplace_back();
            bf[i] = !(magrathea_finite(y1[i][0].v) && magrathea_finite(y1[i][1].v) && magrathea_finite(y1[i][2].v)
                      && magrathea_finite(d1[i][0].v) && magrathea_finite(d1[i][1].v)
                      && (dir > 0 || magrathea_finite(d1[i][2].v)));
            tn.emplace_back();
            hn.emplace_back();
            if (!bf[i]) {
                if (fs[i]) { tn[i] = +t1; } else { tn[i] = t0 + hc[i]; }
                const T yv[3] = {y1[i][0].v, y1[i][1].v, y1[i][2].v};
                hn[i] = rkf45_hnew(hc[i].v, yv, e[i], eps_rel);
            }
            rt.emplace_back();
            rt[i] = !bf[i] && hn[i] < hc[i].v && aad::abs(hn[i]) < aad::abs(hc[i].v) && tn[i].v + hn[i] != tn[i].v;
            hs.emplace_back();
            if (rt[i]) { hs[i + 1] = T(hn[i]); }
            if (!rt[i]) { n = i + 1; break; }
        }
    }
    const bool b4 = b3 || bf[n - 1];
    const bool b5 = !b4 && hn[n - 1] < hc[n - 1].v;
    for (int j = 0; j < 3; ++j) {
        if (b4) { y[j] = +y0[j]; } else { y[j] = +y1[n - 1][j]; }
    }
    for (int j = 0; j < 3; ++j) {
        if (b3) { dydt_out[j] = +dydt_in[j]; } else { dydt_out[j] = +d1[n - 1][j]; }
    }
    if (b4) { t = +t0; } else { t = +tn[n - 1]; }
    h_next = b4 ? h.v : (b5 ? hn[n - 1] : (fs[n - 1] ? h.v : hn[n - 1]));
    status = b4 ? badfunc : (b5 ? failure : ok);
    if (b3) { out = +g1; } else { out = +gl[n]; }
    // ---- reverse sweep ----
    if (b3) { adj(out) = +g1; } else { adj(out) = +gl[n]; }
    if (b4) { adj(t) = +t0; } else { adj(t) = +tn[n - 1]; }
    for (int j = 2; j >= 0; --j) {
        if (b3) { adj(dydt_out[j]) = +dydt_in[j]; } else { adj(dydt_out[j]) = +d1[n - 1][j]; }
    }
    for (int j = 2; j >= 0; --j) {
        if (b4) { adj(y[j]) = +y0[j]; } else { adj(y[j]) = +y1[n - 1][j]; }
    }
    if (!b3) {
        for (int i = n - 1; i >= 0; --i) {
            if (rt[i]) { adj(hs[i + 1]) = T(hn[i]); }
            if (!bf[i]) {
                if (fs[i]) { adj(tn[i]) = +t1; } else { adj(tn[i]) = t0 + hc[i]; }
            }
            rkf45_step_adj(t0, hc[i], y0, k1, Mtot, gl[i], dir, phase, y1[i], e[i], d1[i], gl[i + 1]);
            if (fs[i]) { adj(hc[i]) = +dt; } else { adj(hc[i]) = +hs[i]; }
        }
        adj(hs[0]) = +h;
        adj(gl[0]) = +g1;
    }
    if (b2) { adj(g1) = +r; } else { adj(g1) = +g0; }
    if (b1) {
        hydro_rhs_adj(t0, y0, Mtot, g0, dir, phase, k1, r);
    } else {
        for (int j = 2; j >= 0; --j) { adj(k1[j]) = +dydt_in[j]; }
    }
    adj(dt) = t1 - t0;
    adj(g0) = +rho_guess;
}
