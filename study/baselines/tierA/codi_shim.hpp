// study/baselines/tierA/codi_shim.hpp — route the aad:: math the Tier A (GradBench) forwards call to CoDiPack
// for CoDiPack scalar types (as study/baselines/tierB/codi_shim.hpp does for Tier B), so the forward headers
// are differentiated by CoDiPack unchanged. CoDiPack's own conventions apply at ties (max in gmm_loglik).
#pragma once
#include <aad/aad.hpp>
#include <codi.hpp>

namespace aad {
template <class C>
concept codi_like = requires(const C& c) { c.getValue(); } && !IsExpr<C>;
template <codi_like C> auto sqrt(const C& x) { return codi::sqrt(x); }
template <codi_like C> auto exp(const C& x)  { return codi::exp(x); }
template <codi_like C> auto log(const C& x)  { return codi::log(x); }
template <codi_like C> auto sin(const C& x)  { return codi::sin(x); }
template <codi_like C> auto cos(const C& x)  { return codi::cos(x); }
template <codi_like A, codi_like B> auto max(const A& x, const B& y) { return codi::max(x, y); }
}  // namespace aad
