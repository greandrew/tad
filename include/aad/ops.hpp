// aad/ops.hpp — arithmetic operators returning expression nodes (DESIGN.md §6). The statement
// text `y = a*b + c;` / `adj(y) = a*b + c;` is the public API; the node types are the mechanism.
#pragma once
#include <aad/ad.hpp>
#include <aad/expr.hpp>
#include <concepts>
#include <type_traits>

namespace aad {

// Leaf wrappers. Leaves are non-const lvalues only: a reference to a temporary would dangle.
template <class T>
AAD_HD constexpr pos<ad<T>&> leaf(ad<T>& x) { return pos<ad<T>&>{x}; }
template <class T>
AAD_HD constexpr shared_leaf<T> shared(ad<T>& x) { return shared_leaf<T>{x}; }
template <class T> void leaf(ad<T>&&)   = delete;
template <class T> void shared(ad<T>&&) = delete;

// Eight operand shapes per binary function FN (an operator or a math function) plus three deleted
// rvalue catch-alls. Nodes are taken
// as `const E&` and copied by value into the parent; an ad<T> binds to non-const ad<T>& only, so
// the only reference a node ever stores is to an lvalue leaf. The scalar parameter is
// std::type_identity_t<T> (non-deduced): `2*x` and `x*2.0` convert the literal to T; ad<T> and
// nodes never convert to T, so there is no ambiguity and `ad op ad` never falls back to ad(T).
#define AAD_BINARY_EXPR(FN, OP)                                                                              \
    template <IsExpr E, IsExpr F>                                                                             \
        requires std::same_as<typename E::value_type, typename F::value_type>                                 \
    AAD_HD constexpr binary<E, F, OP> FN(const E& l, const F& r) { return {l, r}; }                 \
    template <IsExpr E>                                                                                       \
    AAD_HD constexpr binary<E, typename E::value_type, OP>                                                    \
    FN(const E& l, std::type_identity_t<typename E::value_type> c) { return {l, c}; }               \
    template <IsExpr E>                                                                                       \
    AAD_HD constexpr binary<typename E::value_type, E, OP>                                                    \
    FN(std::type_identity_t<typename E::value_type> c, const E& r) { return {c, r}; }               \
    template <class T>                                                                                        \
    AAD_HD constexpr binary<ad<T>&, ad<T>&, OP> FN(ad<T>& l, ad<T>& r) { return {l, r}; }           \
    template <class T, IsExpr E>                                                                              \
        requires std::same_as<typename E::value_type, T>                                                      \
    AAD_HD constexpr binary<ad<T>&, E, OP> FN(ad<T>& l, const E& r) { return {l, r}; }              \
    template <IsExpr E, class T>                                                                              \
        requires std::same_as<typename E::value_type, T>                                                      \
    AAD_HD constexpr binary<E, ad<T>&, OP> FN(const E& l, ad<T>& r) { return {l, r}; }              \
    template <class T>                                                                                        \
    AAD_HD constexpr binary<ad<T>&, T, OP> FN(ad<T>& l, std::type_identity_t<T> c) { return {l, c}; } \
    template <class T>                                                                                        \
    AAD_HD constexpr binary<T, ad<T>&, OP> FN(std::type_identity_t<T> c, ad<T>& r) { return {c, r}; } \
    template <class T, class R> void FN(ad<T>&&, R&&) = delete;     /* rvalue leaf would dangle */ \
    template <class L, class T> void FN(L&&, ad<T>&&) = delete;                                      \
    template <class T> void FN(ad<T>&&, ad<T>&&) = delete;          /* resolves (&&, &&) */

AAD_BINARY_EXPR(operator+, detail::op_add)
AAD_BINARY_EXPR(operator-, detail::op_sub)
AAD_BINARY_EXPR(operator*, detail::op_mul)
AAD_BINARY_EXPR(operator/, detail::op_div)
// AAD_BINARY_EXPR stays defined: math.hpp uses it for pow, min, max, atan2, hypot.

// Unary minus.
template <IsExpr E>
AAD_HD constexpr unary<E, detail::op_neg> operator-(const E& e) { return unary<E, detail::op_neg>{e}; }
template <class T>
AAD_HD constexpr unary<ad<T>&, detail::op_neg> operator-(ad<T>& x) { return unary<ad<T>&, detail::op_neg>{x}; }
template <class T> void operator-(ad<T>&&) = delete;

// Unary plus: the identity node `pos`. `+x` is the only sanctioned value copy of an ad<T> (R8).
template <IsExpr E>
AAD_HD constexpr pos<E> operator+(const E& e) { return pos<E>{e}; }
template <class T>
AAD_HD constexpr pos<ad<T>&> operator+(ad<T>& x) { return pos<ad<T>&>{x}; }
template <class T> void operator+(ad<T>&&) = delete;

}  // namespace aad
