#pragma once
/// @file
/// @brief Tier C helpers shared by the MAGRATHEA forward functions: the phase ids, MAGRATHEA's default
/// core and mantle phase diagrams and its legacy hydrosphere diagram, and a finiteness test. These are control functions (they return an
/// `int` or a `bool` decided on values), outside every marked region and never differentiated.

// Derived from MAGRATHEA (C. Huang, D. R. Rice, J. H. Steffen; https://github.com/Huang-CL/Magrathea),
// src/phase.cpp. Copyright (c) 2022 Huang-CL. MIT License: see LICENSE-MAGRATHEA in this directory.

#include <aad/aad.hpp>

#include <cmath>   // NAN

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

/// @brief MAGRATHEA's `dunaeva_phase_curve`: a water/ice phase-boundary temperature in K at pressure
/// @p Pg in GPa, @f$T = a + bP' + c\ln P' + d/P' + e\sqrt{P'}@f$ with @f$P'@f$ in bar (Dunaeva et al. 2010).
///
/// NaN for @p Pg ≤ 0, as in MAGRATHEA. Evaluated on values by `magrathea_find_phase`; a control helper,
/// never differentiated (the boundary solve of `integrate_layer` writes its own differentiated copy).
/// @tparam S scalar type
/// @param Pg pressure in GPa
/// @param a,b,c,d,e the curve's coefficients
/// @return the boundary temperature in K, or NaN
template <class S>
AAD_HD S magrathea_dunaeva(S Pg, double a, double b, double c, double d, double e) {
    const S Pb = Pg * S(1E4);   // GPa -> bar
    if (Pb <= S(0)) return S(NAN);
    return S(a) + S(b) * Pb + S(c) * aad::log(Pb) + S(d) / Pb + S(e) * aad::sqrt(Pb);
}

/// @brief Phase id chosen by MAGRATHEA's default phase diagram of a layer at pressure @p P and
/// temperature @p T.
///
/// Port of `PhaseDgm::find_phase` for the default diagrams (no high-pressure override):
/// `find_phase_Fe_default` for the core, `find_phase_Si_default` for the mantle and
/// `find_phase_water_legacy` for the hydrosphere. The phase ids used by every Tier C MAGRATHEA
/// function are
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
/// | 7 | Ice Ih | BM3 | none (isothermal), type 0 |
/// | 8 | Ice Dummy (Ice VI ExoPlex parameters, filling the Ice II/III/V region) | BM3 | none, type 0 |
/// | 9 | Ice VI (Bezacier) | BM3 | thermal expansion, type 9 |
/// | 10 | Ice VII (Bezacier) | BM3 | thermal expansion, type 9 |
/// | 11 | Ice X (Grande) | Vinet | none, type 0 |
///
/// Returns -1 where MAGRATHEA returns no phase (@p P ≤ 0 or @p T ≤ 0, or a Dunaeva curve that is not
/// finite) and where it returns a phase that is not ported (Fe liquid (Anderson) at very low pressure or
/// very high temperature, Si liquid (Wolf) above the mantle melting curve, liquid water (Valencia) above
/// the ice melting curves, supercritical water (Mazevet)); callers treat -1 as a failure. The choice is
/// decided on values; an adjoint calls this function on `.v` and records the returned id (R7 control
/// integer).
/// @tparam S scalar type
/// @param layer 0 core, 1 mantle, 2 hydrosphere
/// @param P pressure in microbar (cgs)
/// @param T temperature in K
/// @return phase id 0–11, or -1
template <class S>
AAD_HD int magrathea_find_phase(int layer, S P, S T) {
    if (P <= S(0) || T <= S(0)) return -1;
    const S Pg = P / S(1E10);   // GPa
    if (layer == 2) {
        // find_phase_water_legacy: boundaries primarily from Dunaeva et al. 2010
        if (Pg < S(0.208566)) {   // liquid water or Ice Ih
            const S Tt1 = magrathea_dunaeva(Pg, 273.0159, -0.0132, -0.1577, 0, 0.1516);
            if (!magrathea_finite(Tt1)) return -1;
            if (T > Tt1) return -1;   // Water (Valencia), not ported
            return 7;
        } else if (Pg < S(0.6324)) {   // liquid water or Ice II, III, V
            const S Tt1 = magrathea_dunaeva(Pg, 10.277, 0.0265, 50.1624, 0.5868, -4.3288);
            const S Tt2 = magrathea_dunaeva(Pg, 5.0321, -0.0004, 30.9482, 1.0018, 0);
            if (!magrathea_finite(Tt1) || !magrathea_finite(Tt2)) return -1;
            if ((Pg < S(0.3501) && T > Tt1) || (Pg >= S(0.3501) && T > Tt2)) return -1;   // Water (Valencia)
            return 8;
        } else if (Pg < S(2.216)) {   // liquid water or Ice VI, VII
            const S Tt1 = magrathea_dunaeva(Pg, 4.2804, -0.0013, 21.8756, 1.0018, 1.0785);
            const S Tt2 = magrathea_dunaeva(Pg, -47.8507, 0, -389.006, 0.9932, 28.8539);
            if (!magrathea_finite(Tt1) || !magrathea_finite(Tt2)) return -1;
            if (T > Tt1) return -1;   // Water (Valencia)
            if (T > Tt2) return 9;
            return 10;
        } else if (Pg < S(5.10)) {   // liquid water or Ice VII
            if (T > S(1200)) return -1;   // Water SC (Mazevet), not ported
            return 10;
        } else if (Pg < S(30.9)) {   // liquid water or Ice VII'
            if (T > S(1200)) return -1;
            return 10;
        } else if (Pg < S(700)) {   // Ice X below 2250 K
            if (T < S(2250)) return 11;
            return -1;
        }
        return -1;
    }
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
