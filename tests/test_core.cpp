// tests/test_core.cpp — DESIGN.md §3 semantics of ad<T>, ref<T,Mode>, adj(), the §6 expression
// nodes and their storage policy, dual<T>, and a self-test of the tests/adjoint/verify.hpp harness.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "adjoint/verify.hpp"

#include <type_traits>
#include <utility>

using T = double;
using aad::ad;
using aad::adj;
using aad::dual;

TEST_CASE("forward assignment sets v only") {
    ad<T> x(3), y;
    y.a = 7;
    y = x * x;
    CHECK(y.v == 9.0);
    CHECK(y.a == 7.0);
    y = T(2);
    CHECK(y.v == 2.0);
    CHECK(y.a == 7.0);
}

TEST_CASE("declarations start with a == 0") {
    ad<T> x(3);
    x.a = 4;
    ad<T> t = x * x;
    CHECK(t.v == 9.0);
    CHECK(t.a == 0.0);
    ad<T> c = T(2);
    CHECK(c.v == 2.0);
    CHECK(c.a == 0.0);
    ad<T> d;
    CHECK(d.v == 0.0);
    CHECK(d.a == 0.0);
}

TEST_CASE("struct copy carries .a (§3: copies are not assignments)") {
    ad<T> x(3);
    x.a = 5;
    ad<T> t = x;
    CHECK(t.v == 3.0);
    CHECK(t.a == 5.0);
    ad<T> u;
    u = x;
    CHECK(u.a == 5.0);
}

TEST_CASE("consequence 1: output adjoints are seeded by the caller") {
    ad<T> x(3), y;
    y = x * x;
    y.a = 3;
    adj(y) = x * x;
    CHECK(x.a == 18.0);   // 2x * ybar = 6 * 3

    ad<T> z;
    z = x * x;            // z.a == 0: nothing flows
    x.a = 0;
    adj(z) = x * x;
    CHECK(x.a == 0.0);
}

TEST_CASE("consequence 2: input adjoints accumulate") {
    ad<T> x(3), y, z;
    y = x * x;
    z = 2 * x;
    x.a = 5;
    y.a = 1;
    adj(y) = x * x;
    CHECK(x.a == 11.0);   // 5 + 6
    z.a = 1;
    adj(z) = 2 * x;
    CHECK(x.a == 13.0);   // 11 + 2
}

TEST_CASE("consequence 3: y.a == 0 after reverse assignment; second call pushes zero; reseed doubles") {
    ad<T> x(3), y;
    y = x * x;
    y.a = 1;
    adj(y) = x * x;
    CHECK(y.a == 0.0);
    CHECK(x.a == 6.0);
    adj(y) = x * x;       // not idempotent: pushes zero
    CHECK(y.a == 0.0);
    CHECK(x.a == 6.0);
    y.a = 1;              // reseed
    adj(y) = x * x;
    CHECK(x.a == 12.0);
}

TEST_CASE("consequence 4: adj(x) = 2*x is correct, adj(x) = x*x is not (why R2 exists)") {
    {
        ad<T> x(3);
        x = 2 * x;
        CHECK(x.v == 6.0);
        x.a = 1;
        adj(x) = 2 * x;
        CHECK(x.a == 2.0);
    }
    {
        ad<T> x(3);
        x = x * x;        // x.v is now 9
        x.a = 1;
        adj(x) = x * x;   // partial evaluated at the overwritten value: 2 * 9
        CHECK(x.a == 18.0);
        CHECK(x.a != 6.0);
    }
}

TEST_CASE("reverse assignment leaves y.v alone") {
    ad<T> x(3), y;
    y.v = 42;
    y.a = 1;
    adj(y) = x * x;
    CHECK(y.v == 42.0);
}

TEST_CASE("unary + is the identity node: the only value copy") {
    ad<T> x(3);
    x.a = 5;
    ad<T> t = +x;
    CHECK(t.v == 3.0);
    CHECK(t.a == 0.0);
    t.a = 2;
    adj(t) = +x;
    CHECK(x.a == 7.0);
    CHECK(t.a == 0.0);
}

TEST_CASE("duplicate leaf occurrences accumulate") {
    ad<T> x(3), y;
    y.a = 1;
    adj(y) = x * x;
    CHECK(x.a == 6.0);
    x.a = 0; y.a = 1;
    adj(y) = x * x * x;
    CHECK(x.a == 27.0);
    x.a = 0; y.a = 1;
    adj(y) = x / x;
    CHECK(x.a == doctest::Approx(0.0));
}

TEST_CASE("plain T operands are constants") {
    ad<T> x(2), y;
    auto run = [&](auto make) { x.a = 0; y.a = 1; adj(y) = make(); return x.a; };
    CHECK(run([&] { return x + T(2); }) == 1.0);
    CHECK(run([&] { return T(3) * x; }) == 3.0);
    CHECK(run([&] { return x * T(3); }) == 3.0);
    CHECK(run([&] { return T(1) / x; }) == doctest::Approx(-0.25));
    CHECK(run([&] { return x / T(2); }) == 0.5);
    CHECK(run([&] { return T(2) - x; }) == -1.0);
    CHECK(run([&] { return x - T(2); }) == 1.0);
    CHECK(run([&] { return 2 * x; }) == 2.0);      // int literal converts to T
    CHECK(run([&] { return x * 2.5; }) == 2.5);
    x.a = 4; y.a = 3;
    adj(y) = T(2);
    CHECK(y.a == 0.0);
    CHECK(x.a == 4.0);
}

TEST_CASE("every operator, both orders, nesting") {
    ad<T> x(2), y(5), z;
    auto grad = [&](auto make) {
        x.a = 0; y.a = 0; z.a = 1;
        z = make();
        adj(z) = make();
        return std::pair{x.a, y.a};
    };
    CHECK(grad([&] { return x + y; }) == std::pair{1.0, 1.0});
    CHECK(grad([&] { return x - y; }) == std::pair{1.0, -1.0});
    CHECK(grad([&] { return x * y; }) == std::pair{5.0, 2.0});
    auto d = grad([&] { return x / y; });
    CHECK(d.first == doctest::Approx(0.2));
    CHECK(d.second == doctest::Approx(-2.0 / 25.0));
    CHECK(grad([&] { return -x; }) == std::pair{-1.0, 0.0});
    // r = (x*y + 1)/(x + 2): dr/dx = (y*w - u)/w^2, dr/dy = x/w with u = 11, w = 4
    auto r = grad([&] { return (x * y + T(1)) / (x + T(2)); });
    CHECK(r.first == doctest::Approx((5.0 * 4.0 - 11.0) / 16.0));
    CHECK(r.second == doctest::Approx(2.0 / 4.0));
    CHECK(z.v == doctest::Approx(11.0 / 4.0));
    CHECK(grad([&] { return (x * y) + (x - y); }) == std::pair{6.0, 1.0});   // lin op lin
}

TEST_CASE("nodes store lvalue leaves by reference, nodes and scalars by value, values eagerly (§6)") {
    using aad::binary;
    using aad::detail::op_add;
    using aad::detail::op_mul;
    ad<T> x(2), y(5);
    auto e = x * y;
    static_assert(std::is_same_v<decltype(e), binary<ad<T>&, ad<T>&, op_mul>>);
    CHECK(e.value() == 10.0);
    CHECK(&e.l == &x);
    CHECK(&e.r == &y);
    auto f = (x * y) * x;                       // inner node copied by value, x by reference
    static_assert(std::is_same_v<decltype(f), binary<binary<ad<T>&, ad<T>&, op_mul>, ad<T>&, op_mul>>);
    CHECK(f.value() == 20.0);
    CHECK(&f.r == &x);
    CHECK(&f.l.l == &x);
    auto c = T(2) * x;                          // scalar by value
    static_assert(std::is_same_v<decltype(c), binary<T, ad<T>&, op_mul>>);
    CHECK(c.l == 2.0);
    CHECK(c.value() == 4.0);
    x.v = 3;                                    // eager: cached values do not follow the leaf
    CHECK(e.value() == 10.0);
    CHECK(c.value() == 4.0);
    auto s = e + T(1);
    static_assert(std::is_same_v<decltype(s), binary<decltype(e), T, op_add>>);
    static_assert(std::is_same_v<decltype(+x), aad::pos<ad<T>&>>);
    static_assert(std::is_same_v<decltype(-x), aad::unary<ad<T>&, aad::detail::op_neg>>);
    static_assert(std::is_same_v<decltype(aad::sin(x)), aad::unary<ad<T>&, aad::detail::op_sin>>);
    static_assert(std::is_same_v<decltype(aad::pow(x, T(2))), binary<ad<T>&, T, aad::detail::op_pow>>);
}

TEST_CASE("shared(x) accumulates on host and is its own leaf node") {
    ad<T> x(2), y(5), z;
    z.a = 1;
    adj(z) = aad::shared(x) * y;
    CHECK(x.a == 5.0);
    CHECK(y.a == 2.0);
    CHECK(z.a == 0.0);
    static_assert(std::is_same_v<decltype(aad::shared(x)), aad::shared_leaf<T>>);
    static_assert(std::is_same_v<decltype(aad::leaf(x)), aad::pos<ad<T>&>>);
    auto e = aad::shared(x) * y + x;
    static_assert(std::is_same_v<decltype(e),
                  aad::binary<aad::binary<aad::shared_leaf<T>, ad<T>&, aad::detail::op_mul>, ad<T>&, aad::detail::op_add>>);
    CHECK(&e.l.l.x == &x);
    CHECK(&e.r == &x);
}

TEST_CASE("dual arithmetic and comparisons") {
    dual<T> x(3, 1);
    auto r = x * x + 2.0 * x - 1.0 / x;
    CHECK(r.v == doctest::Approx(9.0 + 6.0 - 1.0 / 3.0));
    CHECK(r.d == doctest::Approx(8.0 + 1.0 / 9.0));
    dual<T> two = dual<T>(2);
    CHECK(two.v == 2.0);
    CHECK(two.d == 0.0);
    CHECK((-x).d == -1.0);
    CHECK((+x).d == 1.0);
    dual<T> q = x / dual<T>(3, 2);   // (3 + e)/(3 + 2e): d = (1 - 1*2)/3
    CHECK(q.v == 1.0);
    CHECK(q.d == doctest::Approx(-1.0 / 3.0));
    CHECK(x > dual<T>(0));
    CHECK(x > 0.0);
    CHECK(0.0 < x);
    CHECK(x == 3.0);
    CHECK(x != dual<T>(4));
    CHECK(x <= 3.0);
    CHECK(x >= 3.0);
    CHECK(!(x < 3.0));
}

// Compile-time contract. Each check is a dependent requires-expression, so a deleted or
// missing overload yields false instead of a hard error.
template <class A> constexpr bool mul_rvalue_leaf   = requires(A a, A b) { std::move(a) * b; };
template <class A> constexpr bool mul_temp_leaf     = requires(A a) { a * A(1); };
template <class A> constexpr bool both_temp         = requires { A(1) * A(2); };
template <class A> constexpr bool compare_ad        = requires(A a, A b) { a < b; };
template <class A> constexpr bool adj_bare_copy     = requires(A x, A y) { aad::adj(y) = x; };
template <class A> constexpr bool adj_of_temp       = requires { aad::adj(A{}); };
template <class A> constexpr bool neg_temp          = requires { -A{}; };
template <class A> constexpr bool shared_temp       = requires { aad::shared(A{}); };
template <class A> constexpr bool nested_ok         = requires(A x) { (x * x) * x; };
template <class A> constexpr bool int_scalar_ok     = requires(A x) { 2 * x; };
template <class A> constexpr bool value_copy_ok     = requires(A x) { A(+x); };
template <class A> constexpr bool struct_copy_ok    = requires(A x, A y) { y = x; };
template <class A> constexpr bool fwd_assign_ok     = requires(A x, A y) { y = x * x; };
template <class A> constexpr bool rev_assign_ok     = requires(A x, A y) { aad::adj(y) = x * x; };
template <class A> constexpr bool rev_const_ok      = requires(A y) { aad::adj(y) = 2.0; };
// §6: a node holding a reference to a temporary cannot be formed — neither through the operators
// and math functions (rvalue ad<T> operands) nor by naming the node type directly.
template <class A> constexpr bool leaf_temp         = requires { aad::leaf(A{}); };
template <class A> constexpr bool sin_temp          = requires { aad::sin(A{}); };
template <class A> constexpr bool pow_temp          = requires(A x) { aad::pow(A{}, x); };
template <class A> constexpr bool max_temp          = requires(A x) { aad::max(x, A{}); };
template <class A> constexpr bool node_rvalue_ref   = requires { typename aad::binary<A&&, A&, aad::detail::op_mul>; };
template <class A> constexpr bool node_const_ref    = requires { typename aad::binary<const A&, A&, aad::detail::op_mul>; };
template <class A> constexpr bool node_node_ref     = requires { typename aad::binary<aad::pos<A&>&, A&, aad::detail::op_mul>; };
template <class A> constexpr bool unary_rvalue_ref  = requires { typename aad::unary<A&&, aad::detail::op_neg>; };
template <class A> constexpr bool node_from_temp    = std::is_constructible_v<aad::binary<A&, A&, aad::detail::op_mul>, A, A>;
template <class A> constexpr bool pos_from_temp     = std::is_constructible_v<aad::pos<A&>, A>;
template <class A> constexpr bool shared_from_temp  = std::is_constructible_v<aad::shared_leaf<double>, A>;
template <class A> constexpr bool math_nested_ok    = requires(A x) { aad::sin(x * x); aad::pow(x, 2.0); aad::max(x, x * x); aad::hypot(x * x, x); };

TEST_CASE("compile-time contract") {
    static_assert(std::is_trivially_copyable_v<ad<double>> && std::is_standard_layout_v<ad<double>>);
    static_assert(std::is_trivially_copyable_v<ad<float>> && std::is_standard_layout_v<ad<float>>);
    static_assert(std::is_trivially_copyable_v<dual<double>> && std::is_standard_layout_v<dual<double>>);
    static_assert(std::is_trivially_copyable_v<aad::binary<ad<double>&, ad<double>&, aad::detail::op_mul>>);
    static_assert(std::is_trivially_copyable_v<aad::unary<ad<double>&, aad::detail::op_sin>>);
    static_assert(std::is_trivially_copyable_v<aad::shared_leaf<double>>);
    static_assert(!std::is_convertible_v<ad<double>, double>);
    static_assert(!std::is_convertible_v<dual<double>, double>);
    static_assert(!mul_rvalue_leaf<ad<double>>);
    static_assert(!mul_temp_leaf<ad<double>>);
    static_assert(!both_temp<ad<double>>);
    static_assert(!compare_ad<ad<double>>);
    static_assert(!adj_bare_copy<ad<double>>);
    static_assert(!adj_of_temp<ad<double>>);
    static_assert(!neg_temp<ad<double>>);
    static_assert(!shared_temp<ad<double>>);
    static_assert(nested_ok<ad<double>>);
    static_assert(int_scalar_ok<ad<double>>);
    static_assert(value_copy_ok<ad<double>>);
    static_assert(struct_copy_ok<ad<double>>);
    static_assert(fwd_assign_ok<ad<double>>);
    static_assert(rev_assign_ok<ad<double>>);
    static_assert(rev_const_ok<ad<double>>);
    static_assert(!leaf_temp<ad<double>>);
    static_assert(!sin_temp<ad<double>>);
    static_assert(!pow_temp<ad<double>>);
    static_assert(!max_temp<ad<double>>);
    static_assert(!node_rvalue_ref<ad<double>>);
    static_assert(!node_const_ref<ad<double>>);
    static_assert(!node_node_ref<ad<double>>);
    static_assert(!unary_rvalue_ref<ad<double>>);
    static_assert(!node_from_temp<ad<double>>);
    static_assert(!pos_from_temp<ad<double>>);
    static_assert(!shared_from_temp<ad<double>>);
    static_assert(math_nested_ok<ad<double>>);
    CHECK(true);
}

// Harness self-test: an inline forward function and its hand-mirrored adjoint (no markers, not
// registered) so the V1/V2/V3 drivers, the macro and the summary lines are proven before the
// adjoint-writer depends on them.
template <class S>
AAD_HD S sq(S x, S y) {
    return x * y + y;
}
template <class U>
AAD_HD void sq_adj(ad<U>& x, ad<U>& y, ad<U>& out) {
    // ---- forward sweep ----
    out = x * y + y;
    // ---- reverse sweep ----
    adj(out) = x * y + y;
}
namespace {
const aad::verify::spec<2> sq_spec{
    .name = "sq",
    .domain = {{-2.0, 2.0}, {-2.0, 2.0}},
};
}
AAD_VERIFY_ADJOINT(sq, sq_spec)

// Harness self-test for state functions (DESIGN §4 in-out): a two-step in-place update with a
// pure input, hand-mirrored per the "In-out slot" canonical form.
template <class S>
AAD_HD void bump(S& s, S x) {
    s = s * x + x;
    s = s * s;
}
template <class U>
AAD_HD void bump_adj(ad<U>& s, ad<U>& x) {
    // TBR: s0 (snapshot) live; s1 (stmt 2) live
    // ARGS: s private; x private
    // ---- forward sweep ----
    ad<U> s0 = +s;
    ad<U> s1 = s0 * x + x;
    ad<U> s2 = s1 * s1;
    s = +s2;
    // ---- reverse sweep ----
    adj(s) = +s2;
    adj(s2) = s1 * s1;
    adj(s1) = s0 * x + x;
    adj(s0) = +s;
}
namespace {
const aad::verify::io_spec<2> bump_spec{
    .name = "bump",
    .io = {true, false},
    .domain = {{-2.0, 2.0}, {-2.0, 2.0}},
};
}
AAD_VERIFY_ADJOINT_IO(bump, bump_spec)

TEST_CASE("in-out contract: seed consumed, pre-state adjoint replaces it, pure input accumulates") {
    ad<T> s(2), x(3);
    x.a = 10;                    // pre-existing accumulator on the pure input
    s.a = 1;                     // seed for the post-state
    bump_adj(s, x);
    // s1 = 2*3+3 = 9, s2 = 81; ds2/ds0 = 2*s1*x = 54, ds2/dx = 2*s1*(s0+1) = 54
    CHECK(s.v == 81.0);
    CHECK(s.a == 54.0);          // replaced: 0 + 54, the seed is gone
    CHECK(x.a == 64.0);          // accumulated: 10 + 54
    CHECK(x.v == 3.0);
}
