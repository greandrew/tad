// src/adjoint/evolve_step_adj.hpp — adjoint of src/forward/tierC/evolve_step.hpp::evolve_step (derived via derive-adjoint).
// Host only (AAD_HOST, registry profile = "host"): the attempt loop has no cap (R5 host-only form, std::deque storage).
// t0, y0[0..2], h, t1, dydt_in[0..2], rho_guess and Mtot are differentiated inputs (y0 and dydt_in pure-input arrays,
// never assigned); reuse, dir, phase are R7 control integers and eps_rel an R7 plain T, all in their forward positions.
// y[0..2], dydt_out[0..2] and t are pure output slots (§4), each written exactly once, at the end of the path taken;
// h_next and status are the non-differentiated outputs (§4, R7): plain T& / int&, set from .v, no reverse statement.
// The returned density is the trailing output out. SSA of the forward: the guess g is g0 = rho_guess, g1 after the
// start derivative (r when it was computed and is finite, b_rf, else g0), gl[i] at the start of attempt i
// (gl[i + 1] = rkf45_step's return); the step hs is hs[0] = h and, after a rejection, hs[i + 1] = hn[i] (a plain
// value: the retried step is not differentiated, R7); hc[i] is the attempt's step after the final-step clip (bc[i] =
// the forward's final_step). The forward's early copies of y0, dydt_in and t0 into the outputs and its per-attempt
// copy of d1 into dydt_out are overwrites of which only the last survives, so each output is assigned once per exit
// path: b_bad0 (start derivative not finite; the attempt loop does not run), or, after the loop, b_bad (the last
// attempt is not finite), b_fail (rejected and cannot shrink) or accepted; every branch bool is a const recorded
// once (R4). Composite calls (§4): hydro_rhs and rkf45_step on values in the forward sweep with plain-T value views of
// their array arguments (R7, forward sweep only, no mirror; rkf45_step_adj precedent), hydro_rhs_adj / rkf45_step_adj
// at the mirrored positions; rkf45_hnew runs on values only (step-size control, not differentiated) and has no mirror.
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
    // TBR: ok (stmt 1) R7 constant; failure (stmt 2) R7 constant; badfunc (stmt 3) R7 constant; g0 (stmt 4) live; dt (stmt 5) live; y0_v[k] (stmt 6) plain-T value view (R7), forward sweep only; b_rhs (stmt 7) recorded once (R4); r (stmt 8) live, value recomputed identically by hydro_rhs_adj; k1r_v[k] (stmt 8) plain-T value view (R7), forward sweep only; k1[k] (stmt 8) live; b_rf (stmt 9) recorded once (R4); g1 (stmt 10) live; b_bad0 (stmt 11) recorded once (R4); k1_v[k] (stmt 12) plain-T value view (R7), forward sweep only; hs[i] (stmts 12, 21) stored per iteration (std::deque, R5); gl[i] (stmts 12, 15) stored per iteration (std::deque, R5); bc[i] (stmt 13) recorded per iteration (R4, R5); hc[i] (stmt 14) stored per iteration (std::deque, R5); y1_v[k] (stmt 15) plain-T value view (R7), forward sweep only, per iteration; d1_v[k] (stmt 15) plain-T value view (R7), forward sweep only, per iteration; e[i][k] (stmt 15) non-differentiated (R7), stored per iteration for the mirrored rkf45_step_adj call; y1[i][k] (stmt 15) stored per iteration (std::deque, R5), values recomputed identically by rkf45_step_adj; d1[i][k] (stmt 15) stored per iteration (std::deque, R5), values recomputed identically by rkf45_step_adj; bad[i] (stmt 16) recorded per iteration (R4, R5); tn[i] (stmt 17) stored per iteration (std::deque, R5); hn[i] (stmt 18) non-differentiated (R7), stored per iteration for the mirror of stmt 21; rj[i] (stmt 19) recorded per iteration (R4, R5); rt[i] (stmt 20) recorded per iteration (R4, R5); n (stmt 12) recorded (R5); b_bad (stmt 22) recorded once (R4); b_fail (stmt 23) recorded once (R4)
    // ARGS: t0 private; y0 private; h private; t1 private; dydt_in private; rho_guess private; Mtot private; y private; dydt_out private; t private
    // ---- forward sweep ----
    constexpr int ok = 0;
    constexpr int failure = 1;
    constexpr int badfunc = 2;
    T y0_v[3];
    T k1r_v[3];
    T k1_v[3];
    aad::ad<T> r;
    aad::ad<T> k1[3];
    aad::ad<T> g1;
    std::deque<aad::ad<T>> hs(1);
    std::deque<aad::ad<T>> gl(1);
    std::deque<bool> bc;
    std::deque<aad::ad<T>> hc;
    std::deque<T[3]> e;
    std::deque<aad::ad<T>[3]> y1;
    std::deque<aad::ad<T>[3]> d1;
    std::deque<bool> bad;
    std::deque<aad::ad<T>> tn;
    std::deque<T> hn;
    std::deque<bool> rj;
    std::deque<bool> rt;
    int n = 0;
    aad::ad<T> g0 = +rho_guess;
    aad::ad<T> dt = t1 - t0;
    for (int k = 0; k < 3; ++k) { y0_v[k] = y0[k].v; }
    const bool b_rhs = (reuse == 0);
    if (b_rhs) {
        r = hydro_rhs(t0.v, y0_v, Mtot.v, g0.v, dir, phase, k1r_v);
        for (int k = 0; k < 3; ++k) { k1[k] = k1r_v[k]; }
    } else {
        for (int k = 0; k < 3; ++k) { k1[k] = +dydt_in[k]; }
    }
    const bool b_rf = (b_rhs && magrathea_finite(r.v));
    if (b_rf) { g1 = +r; } else { g1 = +g0; }
    const bool b_bad0 = (b_rhs && !(magrathea_finite(r.v) && magrathea_finite(k1[0].v) && magrathea_finite(k1[1].v)
                                    && (dir > 0 || magrathea_finite(k1[2].v))));
    if (!b_bad0) {
        for (int k = 0; k < 3; ++k) { k1_v[k] = k1[k].v; }
        hs[0] = +h;
        gl[0] = +g1;
        for (int i = 0; ; ++i) {
            bc.emplace_back();  bc[i] = ((dt.v >= T(0) && hs[i].v > dt.v) || (dt.v < T(0) && hs[i].v < dt.v));
            hc.emplace_back();
            if (bc[i]) { hc[i] = +dt; } else { hc[i] = +hs[i]; }
            T y1_v[3];
            T d1_v[3];
            e.emplace_back();
            gl.emplace_back();  gl[i + 1] = rkf45_step(t0.v, hc[i].v, y0_v, k1_v, Mtot.v, gl[i].v, dir, phase, y1_v, e[i], d1_v);
            y1.emplace_back();  for (int k = 0; k < 3; ++k) { y1[i][k] = y1_v[k]; }
            d1.emplace_back();  for (int k = 0; k < 3; ++k) { d1[i][k] = d1_v[k]; }
            bad.emplace_back();
            bad[i] = !(magrathea_finite(y1[i][0].v) && magrathea_finite(y1[i][1].v) && magrathea_finite(y1[i][2].v)
                       && magrathea_finite(d1[i][0].v) && magrathea_finite(d1[i][1].v)
                       && (dir > 0 || magrathea_finite(d1[i][2].v)));
            tn.emplace_back();
            hn.emplace_back();
            rj.emplace_back();
            rt.emplace_back();
            if (!bad[i]) {
                if (bc[i]) { tn[i] = +t1; } else { tn[i] = t0 + hc[i]; }
                hn[i] = rkf45_hnew(hc[i].v, y1_v, e[i], eps_rel);
                rj[i] = (hn[i] < hc[i].v);
                rt[i] = (rj[i] && aad::abs(hn[i]) < aad::abs(hc[i].v) && tn[i].v + hn[i] != tn[i].v);
                if (rt[i]) { hs.emplace_back();  hs[i + 1] = hn[i]; }
            }
            if (bad[i] || !rt[i]) { n = i + 1; break; }
        }
    }
    const bool b_bad = (!b_bad0 && bad[n - 1]);
    const bool b_fail = (!b_bad0 && !b_bad && rj[n - 1]);
    if (b_bad0) {
        for (int k = 0; k < 3; ++k) { y[k] = +y0[k]; }
        for (int k = 0; k < 3; ++k) { dydt_out[k] = +dydt_in[k]; }
        t = +t0;
        h_next = h.v;
        status = badfunc;
        out = +g1;
    } else if (b_bad) {
        for (int k = 0; k < 3; ++k) { y[k] = +y0[k]; }
        for (int k = 0; k < 3; ++k) { dydt_out[k] = +d1[n - 1][k]; }
        t = +t0;
        h_next = h.v;
        status = badfunc;
        out = +gl[n];
    } else if (b_fail) {
        for (int k = 0; k < 3; ++k) { y[k] = +y1[n - 1][k]; }
        for (int k = 0; k < 3; ++k) { dydt_out[k] = +d1[n - 1][k]; }
        t = +tn[n - 1];
        h_next = hn[n - 1];
        status = failure;
        out = +gl[n];
    } else {
        for (int k = 0; k < 3; ++k) { y[k] = +y1[n - 1][k]; }
        for (int k = 0; k < 3; ++k) { dydt_out[k] = +d1[n - 1][k]; }
        t = +tn[n - 1];
        if (bc[n - 1]) { h_next = h.v; } else { h_next = hn[n - 1]; }
        status = ok;
        out = +gl[n];
    }
    // ---- reverse sweep ----
    if (b_bad0) {
        adj(out) = +g1;
        adj(t) = +t0;
        for (int k = 2; k >= 0; --k) { adj(dydt_out[k]) = +dydt_in[k]; }
        for (int k = 2; k >= 0; --k) { adj(y[k]) = +y0[k]; }
    } else if (b_bad) {
        adj(out) = +gl[n];
        adj(t) = +t0;
        for (int k = 2; k >= 0; --k) { adj(dydt_out[k]) = +d1[n - 1][k]; }
        for (int k = 2; k >= 0; --k) { adj(y[k]) = +y0[k]; }
    } else if (b_fail) {
        adj(out) = +gl[n];
        adj(t) = +tn[n - 1];
        for (int k = 2; k >= 0; --k) { adj(dydt_out[k]) = +d1[n - 1][k]; }
        for (int k = 2; k >= 0; --k) { adj(y[k]) = +y1[n - 1][k]; }
    } else {
        adj(out) = +gl[n];
        adj(t) = +tn[n - 1];
        for (int k = 2; k >= 0; --k) { adj(dydt_out[k]) = +d1[n - 1][k]; }
        for (int k = 2; k >= 0; --k) { adj(y[k]) = +y1[n - 1][k]; }
    }
    if (!b_bad0) {
        for (int i = n - 1; i >= 0; --i) {
            if (!bad[i]) {
                if (rt[i]) { adj(hs[i + 1]) = hn[i]; }
                if (bc[i]) { adj(tn[i]) = +t1; } else { adj(tn[i]) = t0 + hc[i]; }
            }
            rkf45_step_adj(t0, hc[i], y0, k1, Mtot, gl[i], dir, phase, y1[i], e[i], d1[i], gl[i + 1]);
            if (bc[i]) { adj(hc[i]) = +dt; } else { adj(hc[i]) = +hs[i]; }
        }
        adj(gl[0]) = +g1;
        adj(hs[0]) = +h;
    }
    if (b_rf) { adj(g1) = +r; } else { adj(g1) = +g0; }
    if (b_rhs) {
        hydro_rhs_adj(t0, y0, Mtot, g0, dir, phase, k1, r);
    } else {
        for (int k = 2; k >= 0; --k) { adj(k1[k]) = +dydt_in[k]; }
    }
    adj(dt) = t1 - t0;
    adj(g0) = +rho_guess;
}
