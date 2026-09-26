// src/adjoint/ba_weight_adj.hpp — adjoint of src/forward/gradbench/ba_weight.hpp::ba_weight (derived via derive-adjoint).
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void ba_weight_adj(aad::ad<T>& w, aad::ad<T>& out) {
    // TBR: none
    // ARGS: w private
    // ---- forward sweep ----
    out = T(1) - w * w;
    // ---- reverse sweep ----
    adj(out) = T(1) - w * w;
}
