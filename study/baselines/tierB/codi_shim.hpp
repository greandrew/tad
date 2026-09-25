// study/baselines/tierB/codi_shim.hpp — route the aad:: math the Tier B forwards call to CoDiPack for
// CoDiPack scalar types (as bench/adjoint_bench.cpp does for the development fixtures), so the forward
// headers are differentiated by CoDiPack unchanged. CoDiPack's own derivative conventions apply at
// kinks and ties (they may differ from partials.md there; the cross-check uses random points).
#pragma once
#include <aad/aad.hpp>
#include <codi.hpp>

namespace aad {
template <class C>
concept codi_like = requires(const C& c) { c.getValue(); } && !IsExpr<C>;
template <codi_like C> auto sqrt(const C& x) { return codi::sqrt(x); }
template <codi_like C> auto exp(const C& x)  { return codi::exp(x); }
template <codi_like C> auto abs(const C& x)  { return codi::abs(x); }
template <codi_like A, codi_like B> auto min(const A& x, const B& y)   { return codi::min(x, y); }
template <codi_like A, codi_like B> auto max(const A& x, const B& y)   { return codi::max(x, y); }
template <codi_like A, codi_like B> auto atan2(const A& y, const B& x) { return codi::atan2(y, x); }
template <codi_like A, codi_like B> auto hypot(const A& x, const B& y) { return codi::hypot(x, y); }
}  // namespace aad
