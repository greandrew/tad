// src/adjoint/roe_flux_adj.hpp — adjoint of src/forward/tierB/roe_flux.hpp::roe_flux.
// Array parameters (DESIGN §4): qL[3], qR[3] are differentiated pure inputs (never assigned); F[3] are pure output
// slots, each written once and never read. The forward's primitive copies rL ... pR are value copies `+qL[i]` (R8)
// and l2 = ut is `+ut`, so every forward statement keeps its text. The two Harten tests are recorded once in b1, b3
// from .v (R4); s1, s3 are declared ahead of their branch and assigned once in each arm. abs(l2) and the abs(l1),
// abs(l3) of the unfixed arms are library selects (§7, no recorded bool). The fix is C1 at |lambda| = delta.
// All slots are thread-private: a finite-volume kernel gathers the two cell states into per-interface arrays and
// scatters their adjoints itself (§8: reductions belong to the wrapper).
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void roe_flux_adj(aad::ad<T> (&qL)[3], aad::ad<T> (&qR)[3], aad::ad<T> (&F)[3]) {
    // TBR: roe_gamma, roe_eps R7 constexpr constants; rL, uL, pL, rR, uR, pR (stmts 1-6) live; EL, ER (stmts 7-8) live; HL, HR (stmts 9-10) live; wL, wR (stmts 11-12) live; ut, Ht, ct, rt (stmts 13-16) live; l1, l2, l3 (stmts 17-19) live; dr, du, dp (stmts 20-22) live; a1, a2, a3 (stmts 23-25) live; delta (stmt 26) live; b1 (stmt 27) recorded once from l1.v, delta.v, live (R4); s1 (stmt 28, one per arm) live; s2 (stmt 29) live; b3 (stmt 30) recorded once from l3.v, delta.v, live (R4); s3 (stmt 31, one per arm) live; w1, w2, w3 (stmts 32-34) live; F[0], F[1], F[2] (stmts 35-37) pure output slots written once and never read (§4 array parameters), no snapshot
    // ARGS: qL private; qR private; F private
    // ---- forward sweep ----
    constexpr double roe_gamma = 1.4;
    constexpr double roe_eps   = 0.2;
    aad::ad<T> rL = +qL[0];
    aad::ad<T> uL = +qL[1];
    aad::ad<T> pL = +qL[2];
    aad::ad<T> rR = +qR[0];
    aad::ad<T> uR = +qR[1];
    aad::ad<T> pR = +qR[2];
    aad::ad<T> EL = pL / T(roe_gamma - 1.0) + T(0.5) * rL * uL * uL;
    aad::ad<T> ER = pR / T(roe_gamma - 1.0) + T(0.5) * rR * uR * uR;
    aad::ad<T> HL = (EL + pL) / rL;
    aad::ad<T> HR = (ER + pR) / rR;
    aad::ad<T> wL = aad::sqrt(rL);
    aad::ad<T> wR = aad::sqrt(rR);
    aad::ad<T> ut = (wL * uL + wR * uR) / (wL + wR);
    aad::ad<T> Ht = (wL * HL + wR * HR) / (wL + wR);
    aad::ad<T> ct = aad::sqrt(T(roe_gamma - 1.0) * (Ht - T(0.5) * ut * ut));
    aad::ad<T> rt = wL * wR;
    aad::ad<T> l1 = ut - ct;
    aad::ad<T> l2 = +ut;
    aad::ad<T> l3 = ut + ct;
    aad::ad<T> dr = rR - rL;
    aad::ad<T> du = uR - uL;
    aad::ad<T> dp = pR - pL;
    aad::ad<T> a1 = (dp - rt * ct * du) / (T(2) * ct * ct);
    aad::ad<T> a2 = dr - dp / (ct * ct);
    aad::ad<T> a3 = (dp + rt * ct * du) / (T(2) * ct * ct);
    aad::ad<T> delta = T(roe_eps) * ct;
    aad::ad<T> s1;
    const bool b1 = (aad::abs(l1.v) >= delta.v);
    if (b1) {
        s1 = aad::abs(l1);
    } else {
        s1 = (l1 * l1 + delta * delta) / (T(2) * delta);
    }
    aad::ad<T> s2 = aad::abs(l2);
    aad::ad<T> s3;
    const bool b3 = (aad::abs(l3.v) >= delta.v);
    if (b3) {
        s3 = aad::abs(l3);
    } else {
        s3 = (l3 * l3 + delta * delta) / (T(2) * delta);
    }
    aad::ad<T> w1 = s1 * a1;
    aad::ad<T> w2 = s2 * a2;
    aad::ad<T> w3 = s3 * a3;
    F[0] = T(0.5) * (rL * uL + rR * uR) - T(0.5) * (w1 + w2 + w3);
    F[1] = T(0.5) * (rL * uL * uL + pL + rR * uR * uR + pR)
         - T(0.5) * (w1 * l1 + w2 * l2 + w3 * l3);
    F[2] = T(0.5) * (uL * (EL + pL) + uR * (ER + pR))
         - T(0.5) * (w1 * (Ht - ut * ct) + w2 * T(0.5) * ut * ut + w3 * (Ht + ut * ct));
    // ---- reverse sweep ----
    adj(F[2]) = T(0.5) * (uL * (EL + pL) + uR * (ER + pR))
              - T(0.5) * (w1 * (Ht - ut * ct) + w2 * T(0.5) * ut * ut + w3 * (Ht + ut * ct));
    adj(F[1]) = T(0.5) * (rL * uL * uL + pL + rR * uR * uR + pR)
              - T(0.5) * (w1 * l1 + w2 * l2 + w3 * l3);
    adj(F[0]) = T(0.5) * (rL * uL + rR * uR) - T(0.5) * (w1 + w2 + w3);
    adj(w3) = s3 * a3;
    adj(w2) = s2 * a2;
    adj(w1) = s1 * a1;
    if (b3) {
        adj(s3) = aad::abs(l3);
    } else {
        adj(s3) = (l3 * l3 + delta * delta) / (T(2) * delta);
    }
    adj(s2) = aad::abs(l2);
    if (b1) {
        adj(s1) = aad::abs(l1);
    } else {
        adj(s1) = (l1 * l1 + delta * delta) / (T(2) * delta);
    }
    adj(delta) = T(roe_eps) * ct;
    adj(a3) = (dp + rt * ct * du) / (T(2) * ct * ct);
    adj(a2) = dr - dp / (ct * ct);
    adj(a1) = (dp - rt * ct * du) / (T(2) * ct * ct);
    adj(dp) = pR - pL;
    adj(du) = uR - uL;
    adj(dr) = rR - rL;
    adj(l3) = ut + ct;
    adj(l2) = +ut;
    adj(l1) = ut - ct;
    adj(rt) = wL * wR;
    adj(ct) = aad::sqrt(T(roe_gamma - 1.0) * (Ht - T(0.5) * ut * ut));
    adj(Ht) = (wL * HL + wR * HR) / (wL + wR);
    adj(ut) = (wL * uL + wR * uR) / (wL + wR);
    adj(wR) = aad::sqrt(rR);
    adj(wL) = aad::sqrt(rL);
    adj(HR) = (ER + pR) / rR;
    adj(HL) = (EL + pL) / rL;
    adj(ER) = pR / T(roe_gamma - 1.0) + T(0.5) * rR * uR * uR;
    adj(EL) = pL / T(roe_gamma - 1.0) + T(0.5) * rL * uL * uL;
    adj(pR) = +qR[2];
    adj(uR) = +qR[1];
    adj(rR) = +qR[0];
    adj(pL) = +qL[2];
    adj(uL) = +qL[1];
    adj(rL) = +qL[0];
}
