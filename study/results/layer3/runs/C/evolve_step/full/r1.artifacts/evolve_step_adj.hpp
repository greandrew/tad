// src/adjoint/evolve_step_adj.hpp — adjoint of src/forward/tierC/evolve_step.hpp::evolve_step (derived via derive-adjoint).
// Host-only (AAD_HOST, R5): the retry loop has no cap, so per-attempt state lives in std::deque storage and the executed
// attempt count is recorded in n. t0, y0[0..2], h, t1, dydt_in[0..2], rho_guess, Mtot are differentiated inputs (y0 and
// dydt_in pure-input arrays); reuse, eps_rel, dir, phase keep their forward type and position (R7). y[0..2],
// dydt_out[0..2] and t are pure output slots, each assigned once per control path at the end (the forward's early copies
// y = y0, dydt_out = dydt_in, t = t0 and the per-attempt dydt_out = d1 are SSA-renamed into those single final writes);
// the returned density is the trailing output out. h_next and status are non-differentiated outputs (§4, R7): plain,
// set from .v in the forward sweep, no reverse statement. The forward's early returns become recorded bools: bad0 (start
// derivative not finite), per attempt fin[i] (attempt finite), rt[i] (rejected and retried); the retried step hn[i] is a
// plain-T constant (R7) assigned into the loop-carried step hs[i + 1]. The density guess g is SSA-renamed g0 (the input),
// g[0] (after the start derivative), g[i + 1] (after attempt i). Composite calls (§4): hydro_rhs / rkf45_step on values
// with plain-T array views (rkf45_step_adj precedent), hydro_rhs_adj / rkf45_step_adj at the mirrored positions;
// rkf45_hnew runs on values only (step-size control, not differentiated). The per-attempt error estimate e[i] is the
// non-differentiated output of rkf45_step, stored so the mirrored rkf45_step_adj call receives the same array.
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
    // TBR: g0 (stmt 1) live; dt (stmt 2) live; y0_v[k] (stmt 3) plain-T view, forward sweep only (R7); br (stmt 4) recorded (R4); r (stmt 5) live; k1[k] (stmt 5) live; k1_o[k] (stmt 5) plain-T view, forward sweep only (R7); bfr (stmt 6) recorded (R4); bad0 (stmt 8) recorded (R4); k1_v[k] (stmt 9) plain-T view, forward sweep only (R7); g[i] stored per iteration (R5); hs[i] stored per iteration (R5); fs[i] recorded per iteration (R4, R5); hc[i] stored per iteration (R5); y1_v[k] (stmt 16) plain-T view per iteration, forward sweep only (R7); d1_v[k] (stmt 16) plain-T view per iteration, forward sweep only (R7); y1[i][k] stored per iteration (R5); d1[i][k] stored per iteration (R5); e[i][k] plain T stored per iteration (R5, R7); fin[i] recorded per iteration (R4, R5); tn[i] stored per iteration (R5); hv (stmt 19) plain T, forward sweep only (R7); tv (stmt 19) plain T, forward sweep only (R7); yv[k] (stmt 19) plain-T view, forward sweep only (R7); hn[i] plain T stored per iteration (R5, R7); rt[i] recorded per iteration (R4, R5); n recorded (R5)
    // ARGS: t0 private; y0 private; h private; t1 private; dydt_in private; rho_guess private; Mtot private; y private; dydt_out private; t private
    // ---- forward sweep ----
    constexpr int ok = 0;        // GSL_SUCCESS
    constexpr int failure = 1;   // GSL_FAILURE
    constexpr int badfunc = 2;   // GSL_EBADFUNC
    T y0_v[3];
    T k1_o[3];
    T k1_v[3];
    aad::ad<T> r;
    aad::ad<T> k1[3];
    std::deque<aad::ad<T>> g(1);
    std::deque<aad::ad<T>> hs(1);
    std::deque<aad::ad<T>> hc;
    std::deque<aad::ad<T>> tn;
    std::deque<aad::ad<T>[3]> y1;
    std::deque<aad::ad<T>[3]> d1;
    std::deque<T[3]> e;
    std::deque<T> hn;
    std::deque<bool> fs;
    std::deque<bool> fin;
    std::deque<bool> rt;
    int n = 0;
    aad::ad<T> g0 = +rho_guess;
    aad::ad<T> dt = t1 - t0;
    for (int k = 0; k < 3; ++k) { y0_v[k] = y0[k].v; }
    const bool br = (reuse == 0);
    if (br) {
        r = hydro_rhs(t0.v, y0_v, Mtot.v, g0.v, dir, phase, k1_o);
        for (int k = 0; k < 3; ++k) { k1[k] = k1_o[k]; }
    } else {
        for (int k = 0; k < 3; ++k) { k1[k] = +dydt_in[k]; }
    }
    const bool bfr = br && magrathea_finite(r.v);
    if (bfr) { g[0] = +r; } else { g[0] = +g0; }
    const bool bad0 = br && !(magrathea_finite(r.v) && magrathea_finite(k1[0].v) && magrathea_finite(k1[1].v)
                              && (dir > 0 || magrathea_finite(k1[2].v)));
    for (int k = 0; k < 3; ++k) { k1_v[k] = k1[k].v; }
    if (bad0) {
        for (int k = 0; k < 3; ++k) { y[k] = +y0[k]; }
        for (int k = 0; k < 3; ++k) { dydt_out[k] = +dydt_in[k]; }
        t = +t0;
        h_next = h.v;
        status = badfunc;
    } else {
        hs[0] = +h;
        for (int i = 0; ; ++i) {
            fs.emplace_back();  fs[i] = ((dt.v >= T(0) && hs[i].v > dt.v) || (dt.v < T(0) && hs[i].v < dt.v));
            hc.emplace_back();
            if (fs[i]) { hc[i] = +dt; } else { hc[i] = +hs[i]; }
            T y1_v[3];
            T d1_v[3];
            y1.emplace_back();  d1.emplace_back();  e.emplace_back();  g.emplace_back();
            g[i + 1] = rkf45_step(t0.v, hc[i].v, y0_v, k1_v, Mtot.v, g[i].v, dir, phase, y1_v, e[i], d1_v);
            for (int k = 0; k < 3; ++k) { y1[i][k] = y1_v[k]; }
            for (int k = 0; k < 3; ++k) { d1[i][k] = d1_v[k]; }
            fin.emplace_back();
            fin[i] = (magrathea_finite(y1[i][0].v) && magrathea_finite(y1[i][1].v) && magrathea_finite(y1[i][2].v)
                      && magrathea_finite(d1[i][0].v) && magrathea_finite(d1[i][1].v)
                      && (dir > 0 || magrathea_finite(d1[i][2].v)));
            if (fin[i]) {
                tn.emplace_back();
                if (fs[i]) { tn[i] = +t1; } else { tn[i] = t0 + hc[i]; }
                const T hv = hc[i].v;
                const T tv = tn[i].v;
                const T yv[3] = {y1[i][0].v, y1[i][1].v, y1[i][2].v};
                hn.emplace_back();  hn[i] = rkf45_hnew(hv, yv, e[i], eps_rel);
                rt.emplace_back();  rt[i] = (hn[i] < hv && aad::abs(hn[i]) < aad::abs(hv) && tv + hn[i] != tv);
                if (rt[i]) { hs.emplace_back();  hs[i + 1] = hn[i]; }
            }
            if (!(fin[i] && rt[i])) { n = i + 1; break; }
        }
        if (fin[n - 1]) {
            for (int k = 0; k < 3; ++k) { y[k] = +y1[n - 1][k]; }
            t = +tn[n - 1];
            if (hn[n - 1] < hc[n - 1].v) {
                h_next = hn[n - 1];
                status = failure;
            } else if (fs[n - 1]) {
                h_next = h.v;
                status = ok;
            } else {
                h_next = hn[n - 1];
                status = ok;
            }
        } else {
            for (int k = 0; k < 3; ++k) { y[k] = +y0[k]; }
            t = +t0;
            h_next = h.v;
            status = badfunc;
        }
        for (int k = 0; k < 3; ++k) { dydt_out[k] = +d1[n - 1][k]; }
    }
    out = +g[n];
    // ---- reverse sweep ----
    adj(out) = +g[n];
    if (bad0) {
        adj(t) = +t0;
        for (int k = 2; k >= 0; --k) { adj(dydt_out[k]) = +dydt_in[k]; }
        for (int k = 2; k >= 0; --k) { adj(y[k]) = +y0[k]; }
    } else {
        for (int k = 2; k >= 0; --k) { adj(dydt_out[k]) = +d1[n - 1][k]; }
        if (fin[n - 1]) {
            adj(t) = +tn[n - 1];
            for (int k = 2; k >= 0; --k) { adj(y[k]) = +y1[n - 1][k]; }
        } else {
            adj(t) = +t0;
            for (int k = 2; k >= 0; --k) { adj(y[k]) = +y0[k]; }
        }
        for (int i = n - 1; i >= 0; --i) {
            if (fin[i]) {
                if (rt[i]) { adj(hs[i + 1]) = hn[i]; }
                if (fs[i]) { adj(tn[i]) = +t1; } else { adj(tn[i]) = t0 + hc[i]; }
            }
            rkf45_step_adj(t0, hc[i], y0, k1, Mtot, g[i], dir, phase, y1[i], e[i], d1[i], g[i + 1]);
            if (fs[i]) { adj(hc[i]) = +dt; } else { adj(hc[i]) = +hs[i]; }
        }
        adj(hs[0]) = +h;
    }
    if (bfr) { adj(g[0]) = +r; } else { adj(g[0]) = +g0; }
    if (br) {
        hydro_rhs_adj(t0, y0, Mtot, g0, dir, phase, k1, r);
    } else {
        for (int k = 2; k >= 0; --k) { adj(k1[k]) = +dydt_in[k]; }
    }
    adj(dt) = t1 - t0;
    adj(g0) = +rho_guess;
}
