#pragma once
/// @file
/// @brief Tier C helpers shared by the MAGRATHEA forward functions: the phase ids, MAGRATHEA's default
/// core and mantle phase diagrams, and a finiteness test. These are control functions (they return an
/// `int` or a `bool` decided on values), outside every marked region and never differentiated.

// Derived from MAGRATHEA (C. Huang, D. R. Rice, J. H. Steffen; https://github.com/Huang-CL/Magrathea),
// src/phase.cpp. Copyright (c) 2022 Huang-CL. MIT License: see LICENSE-MAGRATHEA in this directory.

#include <aad/aad.hpp>

/// @brief True if @p x is finite (neither infinite nor NaN); MAGRATHEA's and GSL's `gsl_finite`.
///
/// Written as `x - x == 0`, which is false for ±inf and NaN, so it works unchanged for `float`,
/// `double` and `dual<T>` (whose comparisons read the value). A predicate: its result is a control
/// value, never differentiated.
/// @tparam S scalar type
/// @param x value to test
/// @return true if @p x is finite
template <class S>
AAD_HD constexpr bool magrathea_finite(S x) {
    return x - x == S(0);
}

/// @brief Phase id chosen by MAGRATHEA's default phase diagram of a layer at pressure @p P and
/// temperature @p T.
///
/// Port of `PhaseDgm::find_phase` for the default diagrams (no high-pressure override):
/// `find_phase_Fe_default` for the core and `find_phase_Si_default` for the mantle. The phase ids used
/// by every Tier C MAGRATHEA function are
///
/// | id | phase (MAGRATHEA name) | EOS | thermal model |
/// |---|---|---|---|
/// | 0 | Fe hcp (Smith) | Vinet | Debye, type 6 |
/// | 1 | Fe liquid (Dorogokupets) | Vinet | Debye + electronic, type 7 |
/// | 2 | Fo/Ol (Dorogokupets) | BM3 | Debye, type 6 |
/// | 3 | Wds (Dorogokupets) | BM3 | Debye, type 6 |
/// | 4 | Rwd (Dorogokupets) | BM3 | Debye, type 6 |
/// | 5 | Brg (Oganov) | Vinet | Debye, type 6 |
/// | 6 | Si PPv (Sakai) | Keane | Debye, type 6 |
///
/// Returns -1 where MAGRATHEA returns no phase (@p P ≤ 0 or @p T ≤ 0) and where it returns a phase
/// that is not ported (Fe liquid (Anderson) at very low pressure or very high temperature, Si liquid
/// (Wolf) above the mantle melting curve); callers treat -1 as a failure. The choice is decided on
/// values; an adjoint calls this function on `.v` and records the returned id (R7 control integer).
/// @tparam S scalar type
/// @param layer 0 core, 1 mantle
/// @param P pressure in microbar (cgs)
/// @param T temperature in K
/// @return phase id 0–6, or -1
template <class S>
AAD_HD int magrathea_find_phase(int layer, S P, S T) {
    if (P <= S(0) || T <= S(0)) return -1;
    const S Pg = P / S(1E10);   // GPa
    if (layer == 0) {
        // melting curve of Dorogokupets et al. 2017
        if (T > S(12.8) * Pg + S(2424) && T > S(13.7) * Pg + S(2328)) {
            if (Pg < S(0.0001) || Pg < (T - S(3020)) / S(110) || T > S(10000)) return -1;   // Fe liquid (Anderson)
            return 1;
        }
        return 0;
    }
    if (Pg > S(112.5) + S(7E-3) * T) return 6;                                         // Ono & Oganov 2005
    if (T > S(1830) * aad::pow(S(1) + Pg / S(4.6), S(0.33))) return -1;               // Si liquid (Wolf)
    if (Pg > S(24.3) + (S(-2.12E-4) * T) + (S(-3.49E-7) * (T * T))) return 5;          // Dorogokupets et al. 2015
    if (Pg > S(8.69) + S(6.05E-3) * T) return 4;
    if (Pg > S(9.45) + S(2.76E-3) * T) return 3;
    return 2;
}
