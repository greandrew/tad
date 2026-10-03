// src/adjoint/roe_flux_adj.hpp — adjoint of src/forward/tierB/roe_flux.hpp::roe_flux (derived via derive-adjoint).
// Array parameters (DESIGN §4): qL[3], qR[3] are differentiated pure inputs (never assigned); F[3] are pure output
// slots, each written once and never read. qL and qR are shared-scattered: in a finite-volume sweep with one thread per
// interface, cell j is qR of interface j-1/2 and qL of interface j+1/2, so every use is aad::shared(...) (R9).
// The forward's value copies rL = qL[0] … and l2 = ut are identity nodes (R8). The two Harten entropy-fix branches
// are recorded once in b1 / b3 from .v (R4); s1 and s3 are declared ahead of their branches.
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void roe_flux_adj(aad::ad<T> (&qL)[3], aad::ad<T> (&qR)[3], aad::ad<T> (&F)[3]) {
    // TBR: roe_gamma (stmt 1) R7 constant; roe_eps (stmt 2) R7 constant; rL (stmt 3) live; uL (stmt 4) live; pL (stmt 5) live; rR (stmt 6) live; uR (stmt 7) live; pR (stmt 8) live; EL (stmt 9) live; ER (stmt 10) live; HL (stmt 11) live; HR (stmt 12) live; wL (stmt 13) live; wR (stmt 14) live; ut (stmt 15) live; Ht (stmt 16) live; ct (stmt 17) live; rt (stmt 18) live; l1 (stmt 19) live; l2 (stmt 20) live; l3 (stmt 21) live; dr (stmt 22) live; du (stmt 23) live; dp (stmt 24) live; a1 (stmt 25) live; a2 (stmt 26) live; a3 (stmt 27) live; delta (stmt 28) live; b1 (stmt 29) recorded once from .v (R4); s1 (stmt 30) live; s2 (stmt 31) live; b3 (stmt 32) recorded once from .v (R4); s3 (stmt 33) live; w1 (stmt 34) live; w2 (stmt 35) live; w3 (stmt 36) live; F[0], F[1], F[2] (stmts 37-39) pure output slots written once and never read (§4 array parameters), no snapshot
    // ARGS: qL shared-scattered; qR shared-scattered; F private
    // ---- forward sweep ----
    constexpr double roe_gamma = 1.4;
    constexpr double roe_eps   = 0.2;
    aad::ad<T> rL = +aad::shared(qL[0]);
    aad::ad<T> uL = +aad::shared(qL[1]);
    aad::ad<T> pL = +aad::shared(qL[2]);
    aad::ad<T> rR = +aad::shared(qR[0]);
    aad::ad<T> uR = +aad::shared(qR[1]);
    aad::ad<T> pR = +aad::shared(qR[2]);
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
    const bool b1 = (aad::abs(l1.v) >= delta.v);
    aad::ad<T> s1;
    if (b1) {
        s1 = aad::abs(l1);
    } else {
        s1 = (l1 * l1 + delta * delta) / (T(2) * delta);
    }
    aad::ad<T> s2 = aad::abs(l2);
    const bool b3 = (aad::abs(l3.v) >= delta.v);
    aad::ad<T> s3;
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
    adj(pR) = +aad::shared(qR[2]);
    adj(uR) = +aad::shared(qR[1]);
    adj(rR) = +aad::shared(qR[0]);
    adj(pL) = +aad::shared(qL[2]);
    adj(uL) = +aad::shared(qL[1]);
    adj(rL) = +aad::shared(qL[0]);
}
