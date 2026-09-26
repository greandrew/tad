#pragma once
/// @file
/// @brief Tier B: one Monte Carlo path of the one-factor LIBOR market model pricing a portfolio of
/// 15 swaptions, in the setting of Giles & Glasserman, "Smoking adjoints" (Oxford NA report 05/15,
/// 2005), §3 and §7 (written from the paper's model equations, Session B1). Registry hashes the
/// marked region only.

#include <aad/aad.hpp>

/// @brief Discounted payoff of 15 payer swaptions expiring at @f$T_{N_{mat}}@f$ along one path.
/// Rates @f$L_i@f$, @f$i = 0 \dots N-1@f$, @f$N = N_{mat} + 40@f$, tenor @f$\delta = 0.25@f$, one
/// log-Euler step of @f$h = \delta@f$ per LIBOR interval. Step @f$n@f$ updates the rates
/// @f$i = n+1 \dots N-1@f$ (earlier rates stay frozen) with volatility @f$\lambda_{i-n-1}@f$ (a function
/// of time to maturity) and drift from the pre-step rates:
/// @f$S_i = \sum_{j=n+1}^{i} \lambda_{j-n-1}\,\delta L_j/(1 + \delta L_j)@f$,
/// @f$L_i \leftarrow L_i \exp\big((\lambda_{i-n-1} S_i - \tfrac12\lambda_{i-n-1}^2)\,h + \lambda_{i-n-1}\sqrt h\, Z_n\big)@f$.
/// At expiry, @f$B_{N_{mat}} = 1@f$, @f$B_{j+1} = B_j/(1 + \delta L_j)@f$; swaption @f$k@f$ (length
/// @f$l_k \in \{4, 8, 20, 28, 40\}@f$ quarters, strike @f$K_k \in \{0.045, 0.05, 0.055\}@f$) is worth
/// @f$V_k = \sum_{i=N_{mat}}^{N_{mat}+l_k-1} \delta B_{i+1} (L_i - K_k)@f$ if positive, else 0. The
/// payoff is @f$\sum_k \max(V_k, 0)@f$ discounted by @f$\prod_{n<N_{mat}} (1 + \delta L_n)^{-1}@f$, each
/// @f$L_n@f$ frozen at its maturity. The paper's test case is @f$L_0 = 0.05@f$ and
/// @f$\lambda = 0.2@f$ flat. The adjoint is `libor_pathwise_adj`.
/// @tparam Nmat swaption expiry in periods = number of time steps, a compile-time trip count (R5)
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param L0 initial forward rates @f$L_i(0)@f$ (differentiated)
/// @param lam volatilities by periods to maturity, @f$\lambda_0 \dots \lambda_{N-2}@f$ (differentiated)
/// @param Z the path's standard normal increments, one per step (not differentiated, R7)
/// @return the path's discounted portfolio payoff
// AAD-FORWARD-BEGIN libor_pathwise
template <int Nmat, class S>
AAD_HD S libor_pathwise(const S (&L0)[Nmat + 40], const S (&lam)[Nmat + 39], const S (&Z)[Nmat]) {
    constexpr double libor_delta = 0.25;   // tenor and time step, in years
    constexpr int    libor_nopt  = 15;     // swaptions in the portfolio
    constexpr int    N = Nmat + 40;
    const S delta = S(libor_delta);
    const S sqh = aad::sqrt(delta);
    S L[N];
    for (int i = 0; i < N; ++i) {
        L[i] = L0[i];
    }
    // path: one log-Euler step per LIBOR interval
    // (each term of the running sum reads L[i] before L[i] is updated, so the drift uses pre-step rates)
    for (int n = 0; n < Nmat; ++n) {
        S sum = S(0);
        for (int i = n + 1; i < N; ++i) {
            const S v = lam[i - n - 1];
            sum = sum + v * delta * L[i] / (S(1) + delta * L[i]);
            L[i] = L[i] * aad::exp((v * sum - S(0.5) * v * v) * delta + v * sqh * Z[n]);
        }
    }
    // swaption portfolio at expiry
    S B[N + 1];
    B[Nmat] = S(1);
    for (int j = Nmat; j < N; ++j) {
        B[j + 1] = B[j] / (S(1) + delta * L[j]);
    }
    S payoff = S(0);
    for (int k = 0; k < libor_nopt; ++k) {
        const int    len    = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;   // quarters: 1, 2, 5, 7, 10 years
        const double strike = k % 3 == 0 ? 0.045 : k % 3 == 1 ? 0.05 : 0.055;         // swap rate
        S V = S(0);
        for (int i = Nmat; i < Nmat + len; ++i) {
            V = V + delta * B[i + 1] * (L[i] - S(strike));
        }
        if (V > S(0)) {
            payoff = payoff + V;
        }
    }
    // discount to time 0 with each rate frozen at its maturity
    S disc = S(1);
    for (int n = 0; n < Nmat; ++n) {
        disc = disc / (S(1) + delta * L[n]);
    }
    return disc * payoff;
}
// AAD-FORWARD-END libor_pathwise
