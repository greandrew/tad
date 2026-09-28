// src/adjoint/evolve_step_adj.hpp — adjoint of src/forward/tierC/evolve_step.hpp::evolve_step (derived via derive-adjoint).
// Host only (AAD_HOST, registry profile = "host"): the retries form an uncapped loop (R5 host-only form), per-iteration
// state in std::deque, the executed count recorded in n. t0, y0[0..2], h, t1, dydt_in[0..2], rho_guess and Mtot are
// differentiated inputs (y0, dydt_in pure-input arrays, never assigned); reuse, dir, phase are R7 control integers and
// eps_rel an R7 T in the same positions. y[0..2], dydt_out[0..2] and t are pure output slots (§4): the forward writes
// them before any read and never reads them, and every write but the last on a path is dead, so each is assigned once
// per path in the final arm. h_next and status are the non-differentiated outputs (§4, R7): plain T& / int&, set from
// .v as the forward sets them, no reverse statement. The returned density is the trailing output out (value copy, R8).
// SSA: g0 = rho_guess; gs[0] = the guess at loop entry (after the start derivative), gs[i + 1] = the guess after
// attempt i; hs[i] = the step before the clip of attempt i (hs[0] = h, hs[i + 1] = the retried step hn[i], an R7
// constant, as the forward's hs = S(hn)); hc[i] = the step after the clip (dt or hs[i], recorded in bf[i]); tn[i] the
// attempt's end t. The forward's early returns are the recorded chain b_bad0 (start derivative not finite), then the
// loop exit kinds read from the last iteration: bb[n - 1] (attempt not finite), brej[n - 1] (failure, differs from
// acceptance only in the non-differentiated outputs). The forward's in-loop return / continue is the exit test
// bb[i] || !bre[i] at the end of the body, with the statements after the finiteness test in an if (!bb[i]) block.
// Composite calls (§4): hydro_rhs and rkf45_step on values in the forward sweep, hydro_rhs_adj and rkf45_step_adj on
// the ad<T> objects at the mirrored positions; array arguments go through plain-T value views (R7, forward sweep only,
// rkf45_step_adj precedent): y0_v, k1_v in, k1_v / y1_v[i] / d1_v[i] out, assigned to the ad<T> slots k1[j] / y1[i][j]
// / d1[i][j] that the _adj calls consume. e[i] is rkf45_step's non-differentiated error output, stored per iteration
// (read by rkf45_hnew) and passed to rkf45_step_adj, which recomputes it identically. rkf45_hnew is the step control,
// called on values only (R7, not differentiated): no mirror.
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
    // TBR: ok, failure, badfunc (stmt 1) R7 constants; g0 (stmt 2) live; y0_v[j] (stmt 3) plain-T value view (R7), forward sweep only; dt (stmt 4) live; b_r0 (stmt 5) recorded once (R4); r (stmt 6) live; k1[j] (stmts 6, 10) live; k1_v[j] (stmts 6, 10) plain-T value view (R7), forward sweep only; b_rf (stmt 7) recorded once (R4); gs[0] (stmts 8, 11) live; b_bad0 (stmts 9, 12) recorded once (R4); hs[i] (stmts 14, 22) stored per iteration (std::deque, R5); bf[i] (stmt 15) recorded per iteration (R4, R5); hc[i] (stmt 16) stored per iteration (R5); gs[i + 1] (stmt 17) stored per iteration (R5); y1[i][j], d1[i][j] (stmt 17) stored per iteration (R5); y1_v[i][j], d1_v[i][j] (stmt 17) plain-T value views (R7), forward sweep only; e[i][j] (stmt 17) R7 stored per iteration, recomputed identically by rkf45_step_adj; bb[i] (stmt 18) recorded per iteration (R4, R5); tn[i] (stmt 19) stored per iteration (R5); hn[i] (stmt 20) R7 stored per iteration (R5); brej[i], bre[i] (stmt 21) recorded per iteration (R4, R5); n (stmt 23) recorded (R5)
    // ARGS: t0 private; y0 private; h private; t1 private; dydt_in private; rho_guess private; Mtot private; y private; dydt_out private; t private
    // ---- forward sweep ----
    constexpr int ok = 0;
    constexpr int failure = 1;
    constexpr int badfunc = 2;
    aad::ad<T> g0 = +rho_guess;
    T y0_v[3];
    for (int j = 0; j < 3; ++j) { y0_v[j] = y0[j].v; }
    aad::ad<T> dt = t1 - t0;
    const bool b_r0 = (reuse == 0);
    aad::ad<T> r;
    aad::ad<T> k1[3];
    T k1_v[3];
    bool b_rf;
    bool b_bad0;
    std::deque<aad::ad<T>> gs(1);
    std::deque<aad::ad<T>> hs(1);
    std::deque<bool> bf;
    std::deque<aad::ad<T>> hc;
    std::deque<aad::ad<T>[3]> y1;
    std::deque<aad::ad<T>[3]> d1;
    std::deque<T[3]> y1_v;
    std::deque<T[3]> d1_v;
    std::deque<T[3]> e;
    std::deque<bool> bb;
    std::deque<aad::ad<T>> tn;
    std::deque<T> hn;
    std::deque<bool> brej;
    std::deque<bool> bre;
    int n = 0;
    if (b_r0) {
        r = hydro_rhs(t0.v, y0_v, Mtot.v, g0.v, dir, phase, k1_v);
        for (int j = 0; j < 3; ++j) { k1[j] = k1_v[j]; }
        b_rf = magrathea_finite(r.v);
        if (b_rf) { gs[0] = +r; } else { gs[0] = +g0; }
        b_bad0 = !(magrathea_finite(r.v) && magrathea_finite(k1[0].v) && magrathea_finite(k1[1].v)
                   && (dir > 0 || magrathea_finite(k1[2].v)));
    } else {
        for (int j = 0; j < 3; ++j) { k1[j] = +dydt_in[j]; }
        for (int j = 0; j < 3; ++j) { k1_v[j] = k1[j].v; }
        gs[0] = +g0;
        b_bad0 = false;
    }
    if (b_bad0) {
        for (int j = 0; j < 3; ++j) { y[j] = +y0[j]; }
        for (int j = 0; j < 3; ++j) { dydt_out[j] = +dydt_in[j]; }
        t = +t0;
        h_next = h.v;
        status = badfunc;
        out = +gs[0];
    } else {
        hs[0] = +h;
        for (int i = 0; ; ++i) {
            bf.emplace_back();  bf[i] = ((dt.v >= T(0) && hs[i].v > dt.v) || (dt.v < T(0) && hs[i].v < dt.v));
            hc.emplace_back();
            if (bf[i]) { hc[i] = +dt; } else { hc[i] = +hs[i]; }
            gs.emplace_back();  y1_v.emplace_back();  e.emplace_back();  d1_v.emplace_back();
            gs[i + 1] = rkf45_step(t0.v, hc[i].v, y0_v, k1_v, Mtot.v, gs[i].v, dir, phase, y1_v[i], e[i], d1_v[i]);
            y1.emplace_back();  d1.emplace_back();
            for (int j = 0; j < 3; ++j) { y1[i][j] = y1_v[i][j]; }
            for (int j = 0; j < 3; ++j) { d1[i][j] = d1_v[i][j]; }
            bb.emplace_back();
            bb[i] = !(magrathea_finite(y1[i][0].v) && magrathea_finite(y1[i][1].v) && magrathea_finite(y1[i][2].v)
                      && magrathea_finite(d1[i][0].v) && magrathea_finite(d1[i][1].v)
                      && (dir > 0 || magrathea_finite(d1[i][2].v)));
            if (!bb[i]) {
                tn.emplace_back();
                if (bf[i]) { tn[i] = +t1; } else { tn[i] = t0 + hc[i]; }
                hn.emplace_back();  hn[i] = rkf45_hnew(hc[i].v, y1_v[i], e[i], eps_rel);
                brej.emplace_back();  brej[i] = (hn[i] < hc[i].v);
                bre.emplace_back();
                bre[i] = (brej[i] && aad::abs(hn[i]) < aad::abs(hc[i].v) && tn[i].v + hn[i] != tn[i].v);
                if (bre[i]) { hs.emplace_back();  hs[i + 1] = hn[i]; }
            }
            if (bb[i] || !bre[i]) { n = i + 1; break; }
        }
        if (bb[n - 1]) {
            for (int j = 0; j < 3; ++j) { y[j] = +y0[j]; }
            for (int j = 0; j < 3; ++j) { dydt_out[j] = +d1[n - 1][j]; }
            t = +t0;
            h_next = h.v;
            status = badfunc;
            out = +gs[n];
        } else {
            for (int j = 0; j < 3; ++j) { y[j] = +y1[n - 1][j]; }
            for (int j = 0; j < 3; ++j) { dydt_out[j] = +d1[n - 1][j]; }
            t = +tn[n - 1];
            if (brej[n - 1]) {
                h_next = hn[n - 1];
                status = failure;
            } else {
                h_next = bf[n - 1] ? h.v : hn[n - 1];
                status = ok;
            }
            out = +gs[n];
        }
    }
    // ---- reverse sweep ----
    if (b_bad0) {
        adj(out) = +gs[0];
        adj(t) = +t0;
        for (int j = 2; j >= 0; --j) { adj(dydt_out[j]) = +dydt_in[j]; }
        for (int j = 2; j >= 0; --j) { adj(y[j]) = +y0[j]; }
    } else {
        if (bb[n - 1]) {
            adj(out) = +gs[n];
            adj(t) = +t0;
            for (int j = 2; j >= 0; --j) { adj(dydt_out[j]) = +d1[n - 1][j]; }
            for (int j = 2; j >= 0; --j) { adj(y[j]) = +y0[j]; }
        } else {
            adj(out) = +gs[n];
            adj(t) = +tn[n - 1];
            for (int j = 2; j >= 0; --j) { adj(dydt_out[j]) = +d1[n - 1][j]; }
            for (int j = 2; j >= 0; --j) { adj(y[j]) = +y1[n - 1][j]; }
        }
        for (int i = n - 1; i >= 0; --i) {
            if (!bb[i]) {
                if (bre[i]) { adj(hs[i + 1]) = hn[i]; }
                if (bf[i]) { adj(tn[i]) = +t1; } else { adj(tn[i]) = t0 + hc[i]; }
            }
            rkf45_step_adj(t0, hc[i], y0, k1, Mtot, gs[i], dir, phase, y1[i], e[i], d1[i], gs[i + 1]);
            if (bf[i]) { adj(hc[i]) = +dt; } else { adj(hc[i]) = +hs[i]; }
        }
        adj(hs[0]) = +h;
    }
    if (b_r0) {
        if (b_rf) { adj(gs[0]) = +r; } else { adj(gs[0]) = +g0; }
        hydro_rhs_adj(t0, y0, Mtot, g0, dir, phase, k1, r);
    } else {
        adj(gs[0]) = +g0;
        for (int j = 2; j >= 0; --j) { adj(k1[j]) = +dydt_in[j]; }
    }
    adj(dt) = t1 - t0;
    adj(g0) = +rho_guess;
}
