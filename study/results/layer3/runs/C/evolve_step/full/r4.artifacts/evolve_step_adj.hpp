// src/adjoint/evolve_step_adj.hpp — adjoint of src/forward/tierC/evolve_step.hpp::evolve_step (derived via derive-adjoint).
// Host only (AAD_HOST, registry profile = "host"): the retry loop has no cap (R5 host-only form, std::deque storage).
// t0, y0[0..2], h, t1, dydt_in[0..2], rho_guess and Mtot are differentiated inputs (y0, dydt_in pure-input arrays, never
// assigned); reuse, eps_rel, dir and phase are R7 in their forward types and positions (eps_rel is read only through
// aad::value in the forward, so it is a plain T). y[0..2], dydt_out[0..2] and t are pure output slots (§4), h_next and
// status are non-differentiated outputs (plain T& / int&, computed from .v, no reverse statement); the returned density
// is the trailing output out. SSA: the forward's provisional output writes at the top (y = y0, dydt_out = dydt_in,
// t = t0, h_next, status) and the per-attempt dydt_out = d1 are the values the outputs hold at each return, so every
// output slot is written exactly once per path at its exit (R1); the forward's two return points inside the loop and
// the prelude's return become the recorded exits bbad0 (prelude) and bbad[n - 1] (last attempt), the rest of the
// forward is the final arm. The density guess g is gr = +rho_guess, g[0] after the prelude (bg0 records the
// `if (finite(r)) g = r`), g[i + 1] after attempt i. The step hs is renamed per attempt: hs[i] at the start of attempt i
// (hs[0] = +h; a retry sets hs[i + 1] = T(hn[i]), the forward's S(hn): a constant, R7), hc[i] after the final-step clip
// recorded in bf[i]; tn[i] the attempt's end. rkf45_step / hydro_rhs are called on values in the forward sweep and
// rkf45_step_adj / hydro_rhs_adj at the mirrored positions (composite call, §4) with plain-T value views for their array
// arguments (y0_v, kr_v, k1_v, y1_v, d1_v, forward sweep only; rkf45_step_adj precedent) and the ad<T> output slots
// k1[j], y1[i][j], d1[i][j]; e[i] is rkf45_step's non-differentiated error output, reused by rkf45_step_adj. The
// step-size control rkf45_hnew runs on values only (R7): hn[i], brej[i] (hn < hv), bret[i] (retry) recorded per attempt.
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
    // TBR: ok (stmt 1) R7 constant; failure (stmt 2) R7 constant; badfunc (stmt 3) R7 constant; gr (stmt 4) live; dt (stmt 5) live; br (stmt 6) recorded once (R4); y0_v[j] (stmt 7) plain-T value view (R7), forward sweep only; kr_v[j] (stmt 8) plain-T value view (R7), forward sweep only; k1[j], r0 (stmts 8, 12) live, values recomputed identically by hydro_rhs_adj; bg0 (stmt 9) recorded once (R4); g[0] (stmts 10, 13) live; bbad0 (stmts 11, 14) recorded once (R4); k1_v[j] (stmt 21) plain-T value view (R7), forward sweep only; hs[i] (stmts 22, 32) stored per iteration (R5); bf[i] (stmt 23) recorded per iteration (R4, R5); hc[i] (stmt 24) stored per iteration (R5); y1_v[j], d1_v[j] (stmt 25) plain-T value views (R7), forward sweep only; y1[i][j], d1[i][j], g[i + 1] (stmt 25) stored per iteration (R5), values recomputed identically by rkf45_step_adj; e[i] (stmt 25) non-differentiated, stored per iteration (R5, R7); bbad[i] (stmt 26) recorded per iteration (R4, R5); tn[i] (stmt 27) stored per iteration (R5); yv[j] (stmt 28) plain-T value view (R7), forward sweep only; hn[i] (stmt 29) R7, stored per iteration (R5); brej[i] (stmt 30) recorded per iteration (R4, R5); bret[i] (stmt 31) recorded per iteration (R4, R5); n (stmt 33) recorded (R5); h_next, status (stmts 18, 19, 37, 40) non-differentiated outputs (R7), no reverse statement
    // ARGS: t0 private; y0 private; h private; t1 private; dydt_in private; rho_guess private; Mtot private; y private; dydt_out private; t private
    // ---- forward sweep ----
    constexpr int ok = 0;
    constexpr int failure = 1;
    constexpr int badfunc = 2;
    aad::ad<T> gr = +rho_guess;
    aad::ad<T> dt = t1 - t0;
    const bool br = (reuse == 0);
    T y0_v[3];
    T kr_v[3];
    T k1_v[3];
    aad::ad<T> k1[3];
    aad::ad<T> r0;
    bool bg0;
    bool bbad0;
    std::deque<aad::ad<T>> g(1);
    std::deque<aad::ad<T>> hs(1);
    std::deque<bool> bf;
    std::deque<aad::ad<T>> hc;
    std::deque<aad::ad<T>[3]> y1;
    std::deque<T[3]> e;
    std::deque<aad::ad<T>[3]> d1;
    std::deque<bool> bbad;
    std::deque<aad::ad<T>> tn;
    std::deque<T> hn;
    std::deque<bool> brej;
    std::deque<bool> bret;
    int n = 0;
    for (int j = 0; j < 3; ++j) { y0_v[j] = y0[j].v; }
    if (br) {
        r0 = hydro_rhs(t0.v, y0_v, Mtot.v, gr.v, dir, phase, kr_v);
        for (int j = 0; j < 3; ++j) { k1[j] = kr_v[j]; }
        bg0 = magrathea_finite(r0.v);
        if (bg0) { g[0] = +r0; } else { g[0] = +gr; }
        bbad0 = !(magrathea_finite(r0.v) && magrathea_finite(k1[0].v) && magrathea_finite(k1[1].v)
                  && (dir > 0 || magrathea_finite(k1[2].v)));
    } else {
        for (int j = 0; j < 3; ++j) { k1[j] = +dydt_in[j]; }
        g[0] = +gr;
        bbad0 = false;
    }
    if (bbad0) {
        for (int j = 0; j < 3; ++j) { dydt_out[j] = +dydt_in[j]; }
        for (int j = 0; j < 3; ++j) { y[j] = +y0[j]; }
        t = +t0;
        h_next = h.v;
        status = badfunc;
        out = +g[0];
    } else {
        for (int j = 0; j < 3; ++j) { k1_v[j] = k1[j].v; }
        hs[0] = +h;
        for (int i = 0; ; ++i) {
            T y1_v[3];
            T d1_v[3];
            bf.emplace_back();  bf[i] = ((dt.v >= T(0) && hs[i].v > dt.v) || (dt.v < T(0) && hs[i].v < dt.v));
            hc.emplace_back();  if (bf[i]) { hc[i] = +dt; } else { hc[i] = +hs[i]; }
            y1.emplace_back();  e.emplace_back();  d1.emplace_back();  g.emplace_back();
            g[i + 1] = rkf45_step(t0.v, hc[i].v, y0_v, k1_v, Mtot.v, g[i].v, dir, phase, y1_v, e[i], d1_v);
            for (int j = 0; j < 3; ++j) { y1[i][j] = y1_v[j]; }
            for (int j = 0; j < 3; ++j) { d1[i][j] = d1_v[j]; }
            bbad.emplace_back();
            bbad[i] = !(magrathea_finite(y1[i][0].v) && magrathea_finite(y1[i][1].v) && magrathea_finite(y1[i][2].v)
                        && magrathea_finite(d1[i][0].v) && magrathea_finite(d1[i][1].v)
                        && (dir > 0 || magrathea_finite(d1[i][2].v)));
            if (!bbad[i]) {
                tn.emplace_back();  if (bf[i]) { tn[i] = +t1; } else { tn[i] = t0 + hc[i]; }
                const T yv[3] = {y1[i][0].v, y1[i][1].v, y1[i][2].v};
                hn.emplace_back();  hn[i] = rkf45_hnew(hc[i].v, yv, e[i], eps_rel);
                brej.emplace_back();  brej[i] = (hn[i] < hc[i].v);
                bret.emplace_back();
                bret[i] = (brej[i] && aad::abs(hn[i]) < aad::abs(hc[i].v) && tn[i].v + hn[i] != tn[i].v);
                if (bret[i]) { hs.emplace_back();  hs[i + 1] = T(hn[i]); }
            }
            if (bbad[i] || !bret[i]) { n = i + 1; break; }
        }
        for (int j = 0; j < 3; ++j) { dydt_out[j] = +d1[n - 1][j]; }
        if (bbad[n - 1]) {
            for (int j = 0; j < 3; ++j) { y[j] = +y0[j]; }
            t = +t0;
            h_next = h.v;
            status = badfunc;
        } else {
            for (int j = 0; j < 3; ++j) { y[j] = +y1[n - 1][j]; }
            t = +tn[n - 1];
            if (brej[n - 1]) {
                h_next = hn[n - 1];
                status = failure;
            } else {
                h_next = bf[n - 1] ? h.v : hn[n - 1];
                status = ok;
            }
        }
        out = +g[n];
    }
    // ---- reverse sweep ----
    if (bbad0) {
        adj(out) = +g[0];
        adj(t) = +t0;
        for (int j = 2; j >= 0; --j) { adj(y[j]) = +y0[j]; }
        for (int j = 2; j >= 0; --j) { adj(dydt_out[j]) = +dydt_in[j]; }
    } else {
        adj(out) = +g[n];
        if (bbad[n - 1]) {
            adj(t) = +t0;
            for (int j = 2; j >= 0; --j) { adj(y[j]) = +y0[j]; }
        } else {
            adj(t) = +tn[n - 1];
            for (int j = 2; j >= 0; --j) { adj(y[j]) = +y1[n - 1][j]; }
        }
        for (int j = 2; j >= 0; --j) { adj(dydt_out[j]) = +d1[n - 1][j]; }
        for (int i = n - 1; i >= 0; --i) {
            if (!bbad[i]) {
                if (bret[i]) { adj(hs[i + 1]) = T(hn[i]); }
                if (bf[i]) { adj(tn[i]) = +t1; } else { adj(tn[i]) = t0 + hc[i]; }
            }
            rkf45_step_adj(t0, hc[i], y0, k1, Mtot, g[i], dir, phase, y1[i], e[i], d1[i], g[i + 1]);
            if (bf[i]) { adj(hc[i]) = +dt; } else { adj(hc[i]) = +hs[i]; }
        }
        adj(hs[0]) = +h;
    }
    if (br) {
        if (bg0) { adj(g[0]) = +r0; } else { adj(g[0]) = +gr; }
        hydro_rhs_adj(t0, y0, Mtot, gr, dir, phase, k1, r0);
    } else {
        adj(g[0]) = +gr;
        for (int j = 2; j >= 0; --j) { adj(k1[j]) = +dydt_in[j]; }
    }
    adj(dt) = t1 - t0;
    adj(gr) = +rho_guess;
}
