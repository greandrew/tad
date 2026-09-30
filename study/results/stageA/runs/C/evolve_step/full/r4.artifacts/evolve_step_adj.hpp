// src/adjoint/evolve_step_adj.hpp — adjoint of src/forward/tierC/evolve_step.hpp::evolve_step (derived via derive-adjoint).
// Host only (AAD_HOST, registry profile = "host"): the retry loop has no cap, so its per-attempt state lives in
// std::deque storage (R5, host-only form), one value-initialised element appended before it is assigned; the number
// of attempts is recorded in n. t0, y0[0..2], h, t1, dydt_in[0..2], rho_guess and Mtot are differentiated inputs (y0
// and dydt_in pure-input arrays, never assigned); reuse, eps_rel, dir and phase are R7 and keep their forward type and
// position (eps_rel a plain T). y[0..2], dydt_out[0..2] and t are pure output slots: the forward writes them several
// times and never reads them, so in SSA each is assigned once, at the exit of its control path; h_next and status are
// non-differentiated outputs (§4, R7), computed from .v with no reverse statement. The returned density is out.
// The forward's early returns are the recorded chain bad0 (start derivative not finite, exit A) and, after the loop,
// bad[n-1] (attempt not finite, exit B) or neither (failure or acceptance, exit C/D: the same differentiated outputs,
// only h_next and status differ). Density guess renamed g0 = rho_guess, gl[0] = the guess entering the loop,
// gl[i + 1] = rkf45_step's return in attempt i. Step renamed hs[i] = the step entering attempt i (hs[0] = h, hs[i + 1]
// = the control's hn[i], a constant: retried steps carry no derivative) and hc[i] = the attempted step after the
// final-step clip (recorded in bf[i], which also selects tn[i]). Per attempt the loop exits at the non-finite test
// bad[i] or when the retry test rt[i] fails; the reverse loop mirrors the statements the attempt executed under the
// same recorded bools. Composite calls (§4): hydro_rhs and rkf45_step on values with plain-T array views (R7, forward
// sweep only; the rkf45_step_adj precedent), hydro_rhs_adj / rkf45_step_adj on the ad<T> objects at the mirrored
// positions; rkf45_step's non-differentiated error e[i] is stored per attempt and passed to both. rkf45_hnew is
// step-size control on values (R7): no adjoint call.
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
    // TBR: ok, failure, badfunc R7 constexpr constants; g0 (stmt 1) live; dt (stmt 2) live; b0 (stmt 3) recorded once (R4); r, k1[j] (stmt 4) live, values recomputed identically by hydro_rhs_adj; fr (stmt 5), bad0 (stmt 7) recorded once on every path (R4); gl[0] (stmts 6, 9) live; k1[j] (stmt 8) live; hs[i], hc[i], gl[i + 1], y1[i][j], d1[i][j], tn[i] stored per iteration (std::deque, R5); e[i][j], hn[i] non-differentiated values (R7) stored per iteration; bf[i], bad[i], rt[i] recorded per iteration (R4); n recorded (R5); y0_v, ks_v, k1_v, y1_v, d1_v, hv, tv, yv, fl plain-T value views (R7), forward sweep only; no external state updated, no snapshot
    // ARGS: t0 private; y0 private; h private; t1 private; dydt_in private; rho_guess private; Mtot private; y private; dydt_out private
    // ---- forward sweep ----
    constexpr int ok = 0;
    constexpr int failure = 1;
    constexpr int badfunc = 2;
    aad::ad<T> k1[3];
    aad::ad<T> r;
    T y0_v[3];
    T ks_v[3];
    T k1_v[3];
    bool fr;
    bool bad0;
    std::deque<aad::ad<T>> gl(1);
    std::deque<aad::ad<T>> hs(1);
    std::deque<aad::ad<T>> hc;
    std::deque<aad::ad<T>[3]> y1;
    std::deque<aad::ad<T>[3]> d1;
    std::deque<aad::ad<T>> tn;
    std::deque<T[3]> e;
    std::deque<T> hn;
    std::deque<bool> bf;
    std::deque<bool> bad;
    std::deque<bool> rt;
    int n = 0;
    aad::ad<T> g0 = +rho_guess;
    aad::ad<T> dt = t1 - t0;
    const bool b0 = (reuse == 0);
    for (int j = 0; j < 3; ++j) { y0_v[j] = y0[j].v; }
    if (b0) {
        r = hydro_rhs(t0.v, y0_v, Mtot.v, g0.v, dir, phase, ks_v);
        for (int j = 0; j < 3; ++j) { k1[j] = ks_v[j]; }
        fr = magrathea_finite(r.v);
        if (fr) { gl[0] = +r; } else { gl[0] = +g0; }
        bad0 = !(magrathea_finite(r.v) && magrathea_finite(k1[0].v) && magrathea_finite(k1[1].v)
                 && (dir > 0 || magrathea_finite(k1[2].v)));
    } else {
        for (int j = 0; j < 3; ++j) { k1[j] = +dydt_in[j]; }
        gl[0] = +g0;
        fr = false;
        bad0 = false;
    }
    if (bad0) {
        for (int j = 0; j < 3; ++j) {
            y[j] = +y0[j];
            dydt_out[j] = +dydt_in[j];
        }
        t = +t0;
        h_next = h.v;
        status = badfunc;
        out = +gl[0];
    } else {
        for (int j = 0; j < 3; ++j) { k1_v[j] = k1[j].v; }
        hs[0] = +h;
        for (int i = 0; ; ++i) {
            bf.emplace_back();  bf[i] = (dt.v >= T(0) && hs[i].v > dt.v) || (dt.v < T(0) && hs[i].v < dt.v);
            hc.emplace_back();
            if (bf[i]) { hc[i] = +dt; } else { hc[i] = +hs[i]; }
            T y1_v[3];
            T d1_v[3];
            y1.emplace_back();
            d1.emplace_back();
            e.emplace_back();
            gl.emplace_back();
            gl[i + 1] = rkf45_step(t0.v, hc[i].v, y0_v, k1_v, Mtot.v, gl[i].v, dir, phase, y1_v, e[i], d1_v);
            for (int j = 0; j < 3; ++j) {
                y1[i][j] = y1_v[j];
                d1[i][j] = d1_v[j];
            }
            bad.emplace_back();
            bad[i] = !(magrathea_finite(y1[i][0].v) && magrathea_finite(y1[i][1].v) && magrathea_finite(y1[i][2].v)
                       && magrathea_finite(d1[i][0].v) && magrathea_finite(d1[i][1].v)
                       && (dir > 0 || magrathea_finite(d1[i][2].v)));
            if (bad[i]) { n = i + 1; break; }
            tn.emplace_back();
            if (bf[i]) { tn[i] = +t1; } else { tn[i] = t0 + hc[i]; }
            const T hv = hc[i].v;
            const T tv = tn[i].v;
            const T yv[3] = {y1[i][0].v, y1[i][1].v, y1[i][2].v};
            hn.emplace_back();  hn[i] = rkf45_hnew(hv, yv, e[i], eps_rel);
            rt.emplace_back();  rt[i] = (hn[i] < hv) && (aad::abs(hn[i]) < aad::abs(hv) && tv + hn[i] != tv);
            if (!rt[i]) { n = i + 1; break; }
            hs.emplace_back();  hs[i + 1] = hn[i];
        }
        if (bad[n - 1]) {
            for (int j = 0; j < 3; ++j) {
                y[j] = +y0[j];
                dydt_out[j] = +d1[n - 1][j];
            }
            t = +t0;
            h_next = h.v;
            status = badfunc;
            out = +gl[n];
        } else {
            for (int j = 0; j < 3; ++j) {
                y[j] = +y1[n - 1][j];
                dydt_out[j] = +d1[n - 1][j];
            }
            t = +tn[n - 1];
            const bool fl = hn[n - 1] < hc[n - 1].v;
            h_next = fl ? hn[n - 1] : (bf[n - 1] ? h.v : hn[n - 1]);
            status = fl ? failure : ok;
            out = +gl[n];
        }
    }
    // ---- reverse sweep ----
    if (bad0) {
        adj(out) = +gl[0];
        adj(t) = +t0;
        for (int j = 2; j >= 0; --j) {
            adj(dydt_out[j]) = +dydt_in[j];
            adj(y[j]) = +y0[j];
        }
    } else {
        if (bad[n - 1]) {
            adj(out) = +gl[n];
            adj(t) = +t0;
            for (int j = 2; j >= 0; --j) {
                adj(dydt_out[j]) = +d1[n - 1][j];
                adj(y[j]) = +y0[j];
            }
        } else {
            adj(out) = +gl[n];
            adj(t) = +tn[n - 1];
            for (int j = 2; j >= 0; --j) {
                adj(dydt_out[j]) = +d1[n - 1][j];
                adj(y[j]) = +y1[n - 1][j];
            }
        }
        for (int i = n - 1; i >= 0; --i) {
            if (!bad[i]) {
                if (rt[i]) { adj(hs[i + 1]) = hn[i]; }
                if (bf[i]) { adj(tn[i]) = +t1; } else { adj(tn[i]) = t0 + hc[i]; }
            }
            rkf45_step_adj(t0, hc[i], y0, k1, Mtot, gl[i], dir, phase, y1[i], e[i], d1[i], gl[i + 1]);
            if (bf[i]) { adj(hc[i]) = +dt; } else { adj(hc[i]) = +hs[i]; }
        }
        adj(hs[0]) = +h;
    }
    if (b0) {
        if (fr) { adj(gl[0]) = +r; } else { adj(gl[0]) = +g0; }
        hydro_rhs_adj(t0, y0, Mtot, g0, dir, phase, k1, r);
    } else {
        adj(gl[0]) = +g0;
        for (int j = 2; j >= 0; --j) { adj(k1[j]) = +dydt_in[j]; }
    }
    adj(dt) = t1 - t0;
    adj(g0) = +rho_guess;
}
