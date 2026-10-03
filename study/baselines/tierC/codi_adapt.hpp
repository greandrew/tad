// study/baselines/tierC/codi_adapt.hpp — CoDiPack adapters for the Tier C forwards (Session C3); include after
// codi_shim.hpp and the forward headers.
// Expression templates: the Tier C forwards pass arithmetic straight into other templated forwards
// (debye3(Theta / T), eos_dTdm(m - x, ...)), so on CoDiPack S is deduced as an expression type, or
// inconsistently across arguments, and the headers do not compile as they do for double and dual<T>.
// Namespace codi (found by ADL at instantiation) therefore gets one adapter per Tier C forward: it
// materialises every expression argument into a codi::RealReverse and calls the forward with
// S = codi::RealReverse. Expression templates stay in force inside each function; only the arguments of
// calls between Tier C functions are evaluated first, as they are for double. Single-argument forwards
// (debye3, magrathea_finite) get a constrained by-value overload, which outranks the unconstrained template.
#pragma once
#include <type_traits>
#include <utility>

namespace codi {
using tierc_real = RealReverse;
template <class T>
concept tierc_expr = requires(const std::remove_cvref_t<T>& t) { t.getValue(); } && !std::is_same_v<std::remove_cvref_t<T>, tierc_real>;
template <class A>
decltype(auto) tierc_conv(A&& a) {
    if constexpr (tierc_expr<A>) return tierc_real(a);
    else return std::forward<A>(a);
}
template <class E>
    requires tierc_expr<E>
tierc_real debye3(E x) { return ::debye3<tierc_real>(tierc_real(x)); }
template <class E>
    requires tierc_expr<E>
constexpr bool magrathea_finite(E x) { return ::magrathea_finite<tierc_real>(tierc_real(x)); }
#define TIERC_CODI_ADAPT(NAME)                                                              \
    template <class... A>                                                                   \
        requires(tierc_expr<A> || ...)                                                      \
    decltype(auto) NAME(A&&... a) { return ::NAME<tierc_real>(tierc_conv(std::forward<A>(a))...); }
TIERC_CODI_ADAPT(rkf45_hnew)
TIERC_CODI_ADAPT(mode8_loglik)
TIERC_CODI_ADAPT(eos_press)
TIERC_CODI_ADAPT(eos_dP)
TIERC_CODI_ADAPT(eos_density)
TIERC_CODI_ADAPT(eos_dTdm)
TIERC_CODI_ADAPT(hydro_rhs)
TIERC_CODI_ADAPT(rkf45_step)
TIERC_CODI_ADAPT(evolve_step)
TIERC_CODI_ADAPT(integrate_layer)
TIERC_CODI_ADAPT(shot_residual)
TIERC_CODI_ADAPT(magrathea_find_phase)
#undef TIERC_CODI_ADAPT
}  // namespace codi
