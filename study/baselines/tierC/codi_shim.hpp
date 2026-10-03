// study/baselines/tierC/codi_shim.hpp — route the aad:: math and traits the Tier C (MAGRATHEA) forwards use
// to CoDiPack for CoDiPack scalar types, so the forward headers are differentiated by CoDiPack unchanged
// (Session C3; the Tier B shim extended). Non-differentiated outputs (DESIGN §4, R7: scalar_t<S>, assigned
// from aad::value) become passive doubles, as they are for dual<T>. CoDiPack 3.1 has no expm1: it is recorded
// as exp(x) − 1 (partial exp(x), exact) with the value then set to std::expm1(x), so the primal is unchanged.
// codi_adapt.hpp (after the forward headers) handles expression arguments between Tier C functions.
#pragma once
#include <aad/aad.hpp>
#include <codi.hpp>
#include <cmath>

namespace aad {
template <class C>
concept codi_like = requires(const C& c) { c.getValue(); } && !IsExpr<C>;
template <class C>
    requires codi_like<C>
struct scalar_of<C> { using type = double; };
template <codi_like C> double value(const C& x) { return x.getValue(); }
template <codi_like C> auto sqrt(const C& x) { return codi::sqrt(x); }
template <codi_like C> auto exp(const C& x)  { return codi::exp(x); }
template <codi_like C> auto log(const C& x)  { return codi::log(x); }
template <codi_like C> auto cbrt(const C& x) { return codi::cbrt(x); }
template <codi_like C> auto abs(const C& x)  { return codi::abs(x); }
template <codi_like C> C expm1(const C& x) {
    C y = codi::exp(x) - 1.0;
    y.setValue(std::expm1(x.getValue()));
    return y;
}
template <codi_like A, codi_like B> auto pow(const A& x, const B& y)   { return codi::pow(x, y); }
template <codi_like A, codi_like B> auto min(const A& x, const B& y)   { return codi::min(x, y); }
template <codi_like A, codi_like B> auto max(const A& x, const B& y)   { return codi::max(x, y); }
}  // namespace aad

