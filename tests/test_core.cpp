// tests/test_core.cpp — DESIGN.md §3 semantics of ad<T>, ref<T,Mode>, adj(), the §6 expression
// nodes and their storage policy, dual<T>, and a self-test of the tests/adjoint/verify.hpp harness.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "adjoint/verify.hpp"

#include <span>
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
template <class A> constexpr bool io_temp_post      = requires(A a) { aad::io(A(1), a); };
template <class A> constexpr bool io_temp_pre       = requires(A a) { aad::io(a, A(1)); };
template <class A> constexpr bool io_value_pre      = requires(A a, A b) { aad::io(a, b.v); };
template <class A> constexpr bool io_array_mismatch = requires(A (&p)[3], A (&q)[2]) { aad::io(p, q); };
template <class A> constexpr bool io_array_scalar   = requires(A (&p)[3], A q) { aad::io(p, q); };
template <class A> constexpr bool io_bounded_mismatch = requires(A (&p)[3], A (&q)[2]) { aad::io(p, q, 1); };
template <class A> constexpr bool io_array_ok       = requires(A (&p)[3], A (&q)[3]) { aad::io(p, q); aad::io(p, q, 2); aad::first(p, 2); };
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
    static_assert(!io_temp_post<ad<double>>);   // aad::io takes lvalues only (§4)
    static_assert(!io_temp_pre<ad<double>>);
    static_assert(!io_value_pre<ad<double>>);   // aad::io(post, pre.v) would drop the pre-state adjoint
    static_assert(!io_array_mismatch<ad<double>>);   // array in-out: post and pre have the same extent (§4)
    static_assert(!io_array_scalar<ad<double>>);
    static_assert(!io_bounded_mismatch<ad<double>>);
    static_assert(io_array_ok<ad<double>>);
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

// A composite that passes its own in-out slot through two calls of the in-out leaf `bump`, written per
// the "Composite call with in-out arguments" canonical form (DESIGN §4): each call's post-state is a new
// local, and the reverse sweep's only mirror of each call group is aad::call_io.
template <class S>
AAD_HD void bump2(S& s, S x) {
    bump(s, x);
    bump(s, x);
}
template <class U>
AAD_HD void bump2_adj(ad<U>& s, ad<U>& x) {
    // TBR: s0 (snapshot) live; s1 (stmts 2-3, in-out call) live; s2 (stmts 4-5, in-out call) live
    // ARGS: s private; x private
    // ---- forward sweep ----
    ad<U> s0 = +s;
    ad<U> s1 = +s0;
    bump(s1.v, x.v);
    ad<U> s2 = +s1;
    bump(s2.v, x.v);
    s = +s2;
    // ---- reverse sweep ----
    adj(s) = +s2;
    aad::call_io(bump_adj<U>, aad::io(s2, s1), x);
    aad::call_io(bump_adj<U>, aad::io(s1, s0), x);
    adj(s0) = +s;
}
namespace {
const aad::verify::io_spec<2> bump2_spec{
    .name = "bump2",
    .io = {true, false},
    .domain = {{-1.0, 1.0}, {-1.0, 1.0}},
};
}
AAD_VERIFY_ADJOINT_IO(bump2, bump2_spec)

TEST_CASE("call_io: seed consumed, pre-state adjoint ACCUMULATES into pre, pure input accumulates, scratch only") {
    ad<T> pre(2), post(2), x(3);
    bump(post.v, x.v);           // forward: post = bump(pre)
    const T postValue = post.v;
    pre.a = 5;                   // pre is an ordinary local: its adjoint accumulates
    post.a = 1;                  // seed for the post-state
    x.a = 10;
    aad::call_io(bump_adj<T>, aad::io(post, pre), x);
    // as the in-out test below: d post/d pre = 54, d post/d x = 54
    CHECK(post.a == 0.0);        // consumed
    CHECK(pre.a == 59.0);        // 5 + 54
    CHECK(x.a == 64.0);          // 10 + 54
    CHECK(pre.v == 2.0);         // values untouched: the restore ran on the scratch slot
    CHECK(post.v == postValue);
    CHECK(x.v == 3.0);
}

TEST_CASE("call_io: a zero seed pushes nothing") {
    ad<T> pre(2), post(2), x(3);
    bump(post.v, x.v);
    aad::call_io(bump_adj<T>, aad::io(post, pre), x);
    CHECK(pre.a == 0.0);
    CHECK(x.a == 0.0);
}

TEST_CASE("call_io: the composite equals the hand-chained leaf adjoints") {
    ad<T> s(0.5), x(0.7);
    s.a = 1;
    bump2_adj(s, x);
    // chain the leaf by hand: two calls of bump_adj on restored slots
    ad<T> a(0.5), b(0.5), y(0.7);
    bump(b.v, y.v);              // b = post-state of call 1
    ad<T> c = +b;
    bump(c.v, y.v);              // c = post-state of call 2
    ad<T> r2(b.v);               // call 2 restored to its pre-state, seeded with 1
    r2.a = 1;
    bump_adj(r2, y);
    ad<T> r1(a.v);               // call 1 restored to its pre-state, seeded with call 2's pre-state adjoint
    r1.a = r2.a;
    bump_adj(r1, y);
    CHECK(s.v == c.v);
    CHECK(s.a == r1.a);
    CHECK(x.a == y.a);
}

// A two-slot in-out leaf (the agnEddingtonAccretion m/g pattern), hand-mirrored per the "In-out slot" form, and a
// composite running it three times in a fixed loop through aad::call_io with two io arguments per call.
template <class S>
AAD_HD void transfer(S& a, S& b, S k) {
    const S t = a * k;
    a = a - t;
    b = b + t;
}
template <class U>
AAD_HD void transfer_adj(ad<U>& a, ad<U>& b, ad<U>& k) {
    // TBR: a0 (snapshot) live; b0 (snapshot) live; t (stmt 3) live; a1 (stmt 4) live; b1 (stmt 5) live
    // ARGS: a private; b private; k private
    // ---- forward sweep ----
    ad<U> a0 = +a;
    ad<U> b0 = +b;
    ad<U> t = a0 * k;
    ad<U> a1 = a0 - t;
    ad<U> b1 = b0 + t;
    a = +a1;
    b = +b1;
    // ---- reverse sweep ----
    adj(b) = +b1;
    adj(a) = +a1;
    adj(b1) = b0 + t;
    adj(a1) = a0 - t;
    adj(t) = a0 * k;
    adj(b0) = +b;
    adj(a0) = +a;
}
template <class S>
AAD_HD void transfer3(S& a, S& b, S k) {
    for (int i = 0; i < 3; ++i) {
        transfer(a, b, k);
    }
}
template <class U>
AAD_HD void transfer3_adj(ad<U>& a, ad<U>& b, ad<U>& k) {
    // TBR: as[i] (in-out call, stored per iteration, R5) live; bs[i] (in-out call, stored per iteration, R5) live
    // ARGS: a private; b private; k private
    // ---- forward sweep ----
    ad<U> as[4];
    ad<U> bs[4];
    as[0] = +a;
    bs[0] = +b;
    for (int i = 0; i < 3; ++i) {
        as[i + 1] = +as[i];
        bs[i + 1] = +bs[i];
        transfer(as[i + 1].v, bs[i + 1].v, k.v);
    }
    a = +as[3];
    b = +bs[3];
    // ---- reverse sweep ----
    adj(b) = +bs[3];
    adj(a) = +as[3];
    for (int i = 2; i >= 0; --i) {
        aad::call_io(transfer_adj<U>, aad::io(as[i + 1], as[i]), aad::io(bs[i + 1], bs[i]), k);
    }
    adj(bs[0]) = +b;
    adj(as[0]) = +a;
}
namespace {
const aad::verify::io_spec<3> transfer_spec{
    .name = "transfer",
    .io = {true, true, false},
    .domain = {{-2.0, 2.0}, {-2.0, 2.0}, {-1.0, 1.0}},
};
const aad::verify::io_spec<3> transfer3_spec{
    .name = "transfer3",
    .io = {true, true, false},
    .domain = {{-2.0, 2.0}, {-2.0, 2.0}, {-1.0, 1.0}},
};
}
AAD_VERIFY_ADJOINT_IO(transfer, transfer_spec)
AAD_VERIFY_ADJOINT_IO(transfer3, transfer3_spec)

TEST_CASE("call_io: the same pre-state in two io arguments sums both pre-state adjoints") {
    ad<T> p0(0.8), k(0.3);
    ad<T> p1 = +p0;
    ad<T> q1 = +p0;
    transfer(p1.v, q1.v, k.v);
    p1.a = 0.7;
    q1.a = -1.1;
    aad::call_io(transfer_adj<T>, aad::io(p1, p0), aad::io(q1, p0), k);
    ad<T> sa(0.8), sb(0.8), kk(0.3);       // the reference: the leaf on fresh slots, the two pre adjoints summed
    sa.a = 0.7;
    sb.a = -1.1;
    transfer_adj(sa, sb, kk);
    CHECK(p0.a == doctest::Approx(sa.a + sb.a).epsilon(1e-15));
    CHECK(k.a == kk.a);
    CHECK(p1.a == 0.0);
    CHECK(q1.a == 0.0);
}

TEST_CASE("call_io: a pure input that is also the pre-state reads the pre-state") {
    ad<T> m0(0.6);
    ad<T> m1 = +m0;
    bump(m1.v, m0.v);                      // source g(m, m): the pure input reads the pre-state
    m1.a = 1.0;
    aad::call_io(bump_adj<T>, aad::io(m1, m0), m0);
    ad<T> s(0.6), x(0.6);                  // reference: the leaf on separate slots, adjoints summed
    s.a = 1.0;
    bump_adj(s, x);
    CHECK(m0.a == doctest::Approx(s.a + x.a).epsilon(1e-15));
    CHECK(m0.v == 0.6);
}

TEST_CASE("call_io: nested (the callee is itself a call_io composite)") {
    ad<T> t0(0.5), x(0.7);
    ad<T> t1 = +t0;
    bump2(t1.v, x.v);
    t1.a = 1.0;
    aad::call_io(bump2_adj<T>, aad::io(t1, t0), x);
    ad<T> s(0.5), y(0.7);
    s.a = 1.0;
    bump2_adj(s, y);
    CHECK(t0.a == s.a);
    CHECK(x.a == y.a);
    CHECK(t1.a == 0.0);
}

TEST_CASE("call_io: a constant pre-state accumulates nothing and still runs the callee on its value") {
    ad<T> m1(T(2)), x(3);
    bump(m1.v, x.v);
    m1.a = 1.0;
    aad::call_io(bump_adj<T>, aad::io(m1, T(2)), x);
    CHECK(m1.a == 0.0);
    CHECK(x.a == 54.0);                    // d post / d x at pre = 2, x = 3 (see the in-out contract test)
}

// ---- Arrays through composite calls (DESIGN §4: fixed-size and bounded array parameters, aad::call_io_fwd) ----------

// A bounded-span leaf: the first n = src.size() <= NMAX elements move the fraction k from src to dst (the
// transferMaterial shape of a merger, element by element), hand-mirrored per the bounded-array form.
template <int NMAX, class S>
AAD_HD void transfer_n(std::span<S> src, std::span<S> dst, S k) {
    const int n = aad::bounded_size<NMAX>(src);
    for (int i = 0; i < n; ++i) {
        const S t = src[i] * k;
        src[i] = src[i] - t;
        dst[i] = dst[i] + t;
    }
}
template <int NMAX, class U>
AAD_HD void transfer_n_adj(std::span<ad<U>> src, std::span<ad<U>> dst, ad<U>& k) {
    // TBR: n recorded from src (control); s0[i] (snapshot, R6) live; d0[i] (snapshot, R6) live; t[i] (stmt 3) live; s1[i] (stmt 4) live; d1[i] (stmt 5) live
    // ARGS: src private; dst private; k private
    // ---- forward sweep ----
    const int n = aad::bounded_size<NMAX>(src);
    ad<U> s0[NMAX];
    ad<U> d0[NMAX];
    ad<U> t[NMAX];
    ad<U> s1[NMAX];
    ad<U> d1[NMAX];
    for (int i = 0; i < n; ++i) {
        s0[i] = +src[i];
        d0[i] = +dst[i];
        t[i] = s0[i] * k;
        s1[i] = s0[i] - t[i];
        d1[i] = d0[i] + t[i];
        src[i] = +s1[i];
        dst[i] = +d1[i];
    }
    // ---- reverse sweep ----
    for (int i = n - 1; i >= 0; --i) {
        adj(dst[i]) = +d1[i];
        adj(src[i]) = +s1[i];
        adj(d1[i]) = d0[i] + t[i];
        adj(s1[i]) = s0[i] - t[i];
        adj(t[i]) = s0[i] * k;
        adj(d0[i]) = +dst[i];
        adj(s0[i]) = +src[i];
    }
}

// A two-galaxy composite: a -> b, then b -> a, through two calls of the bounded leaf with two bounded io arguments
// each (aad::io(post, pre, n)); the forward calls are aad::call_io_fwd with the reverse's argument list.
template <int NMAX, class S>
AAD_HD void transfer2_n(std::span<S> a, std::span<S> b, S k) {
    transfer_n<NMAX>(a, b, k);
    transfer_n<NMAX>(b, a, k);
}
template <int NMAX, class U>
AAD_HD void transfer2_n_adj(std::span<ad<U>> a, std::span<ad<U>> b, ad<U>& k) {
    // TBR: n recorded from a (control); a0[i] (snapshot, R6) live; b0[i] (snapshot, R6) live; a1[i] (stmt 3, in-out call) live; b1[i] (stmt 3, in-out call) live; a2[i] (stmt 4, in-out call) live; b2[i] (stmt 4, in-out call) live
    // ARGS: a private; b private; k private
    // ---- forward sweep ----
    const int n = aad::bounded_size<NMAX>(a);
    ad<U> a0[NMAX];
    ad<U> b0[NMAX];
    for (int i = 0; i < n; ++i) {
        a0[i] = +a[i];
        b0[i] = +b[i];
    }
    ad<U> a1[NMAX];
    ad<U> b1[NMAX];
    aad::call_io_fwd(transfer_n<NMAX, U>, aad::io(a1, a0, n), aad::io(b1, b0, n), k);
    ad<U> a2[NMAX];
    ad<U> b2[NMAX];
    aad::call_io_fwd(transfer_n<NMAX, U>, aad::io(b2, b1, n), aad::io(a2, a1, n), k);
    for (int i = 0; i < n; ++i) {
        a[i] = +a2[i];
        b[i] = +b2[i];
    }
    // ---- reverse sweep ----
    for (int i = n - 1; i >= 0; --i) {
        adj(b[i]) = +b2[i];
        adj(a[i]) = +a2[i];
    }
    aad::call_io(transfer_n_adj<NMAX, U>, aad::io(b2, b1, n), aad::io(a2, a1, n), k);
    aad::call_io(transfer_n_adj<NMAX, U>, aad::io(a1, a0, n), aad::io(b1, b0, n), k);
    for (int i = n - 1; i >= 0; --i) {
        adj(b0[i]) = +b[i];
        adj(a0[i]) = +a[i];
    }
}

// Flat wrappers for the io drivers (DESIGN §4: the test flattens arrays), cap NMAX = 3 at n = 1, 2, 3. The adjoint
// wrappers copy whole ad<double> slots in and out (harness code, not an adjoint body): the seed travels in .a.
template <class S> AAD_HD void transfer_n3(S& a0, S& a1, S& a2, S& b0, S& b1, S& b2, S k) {
    S a[3] = {a0, a1, a2}, b[3] = {b0, b1, b2};
    transfer_n<3>(std::span<S>(a, 3), std::span<S>(b, 3), k);
    a0 = a[0]; a1 = a[1]; a2 = a[2]; b0 = b[0]; b1 = b[1]; b2 = b[2];
}
template <class U> void transfer_n3_adj(ad<U>& a0, ad<U>& a1, ad<U>& a2, ad<U>& b0, ad<U>& b1, ad<U>& b2, ad<U>& k) {
    ad<U> a[3] = {a0, a1, a2}, b[3] = {b0, b1, b2};
    transfer_n_adj<3, U>(std::span<ad<U>>(a, 3), std::span<ad<U>>(b, 3), k);
    a0 = a[0]; a1 = a[1]; a2 = a[2]; b0 = b[0]; b1 = b[1]; b2 = b[2];
}
template <class S> AAD_HD void transfer2_n1(S& a0, S& b0, S k) {
    S a[3] = {a0}, b[3] = {b0};
    transfer2_n<3>(std::span<S>(a, 1), std::span<S>(b, 1), k);
    a0 = a[0]; b0 = b[0];
}
template <class U> void transfer2_n1_adj(ad<U>& a0, ad<U>& b0, ad<U>& k) {
    ad<U> a[3] = {a0}, b[3] = {b0};
    transfer2_n_adj<3, U>(std::span<ad<U>>(a, 1), std::span<ad<U>>(b, 1), k);
    a0 = a[0]; b0 = b[0];
}
template <class S> AAD_HD void transfer2_n2(S& a0, S& a1, S& b0, S& b1, S k) {
    S a[3] = {a0, a1}, b[3] = {b0, b1};
    transfer2_n<3>(std::span<S>(a, 2), std::span<S>(b, 2), k);
    a0 = a[0]; a1 = a[1]; b0 = b[0]; b1 = b[1];
}
template <class U> void transfer2_n2_adj(ad<U>& a0, ad<U>& a1, ad<U>& b0, ad<U>& b1, ad<U>& k) {
    ad<U> a[3] = {a0, a1}, b[3] = {b0, b1};
    transfer2_n_adj<3, U>(std::span<ad<U>>(a, 2), std::span<ad<U>>(b, 2), k);
    a0 = a[0]; a1 = a[1]; b0 = b[0]; b1 = b[1];
}
template <class S> AAD_HD void transfer2_n3(S& a0, S& a1, S& a2, S& b0, S& b1, S& b2, S k) {
    S a[3] = {a0, a1, a2}, b[3] = {b0, b1, b2};
    transfer2_n<3>(std::span<S>(a, 3), std::span<S>(b, 3), k);
    a0 = a[0]; a1 = a[1]; a2 = a[2]; b0 = b[0]; b1 = b[1]; b2 = b[2];
}
template <class U> void transfer2_n3_adj(ad<U>& a0, ad<U>& a1, ad<U>& a2, ad<U>& b0, ad<U>& b1, ad<U>& b2, ad<U>& k) {
    ad<U> a[3] = {a0, a1, a2}, b[3] = {b0, b1, b2};
    transfer2_n_adj<3, U>(std::span<ad<U>>(a, 3), std::span<ad<U>>(b, 3), k);
    a0 = a[0]; a1 = a[1]; a2 = a[2]; b0 = b[0]; b1 = b[1]; b2 = b[2];
}

// A fixed-size array leaf (S (&)[3]) and a plain-array leaf with a pure-input array and an output array, and a
// composite using the fixed io form, a plain input array and a plain output array through call_io_fwd / call_io.
template <class S>
AAD_HD void transfer_a3(S (&src)[3], S (&dst)[3], S k) {
    for (int i = 0; i < 3; ++i) {
        const S t = src[i] * k;
        src[i] = src[i] - t;
        dst[i] = dst[i] + t;
    }
}
template <class U>
AAD_HD void transfer_a3_adj(ad<U> (&src)[3], ad<U> (&dst)[3], ad<U>& k) {
    // TBR: s0[i] (snapshot, R6) live; d0[i] (snapshot, R6) live; t[i] (stmt 3) live; s1[i] (stmt 4) live; d1[i] (stmt 5) live
    // ARGS: src private; dst private; k private
    // ---- forward sweep ----
    ad<U> s0[3];
    ad<U> d0[3];
    ad<U> t[3];
    ad<U> s1[3];
    ad<U> d1[3];
    for (int i = 0; i < 3; ++i) {
        s0[i] = +src[i];
        d0[i] = +dst[i];
        t[i] = s0[i] * k;
        s1[i] = s0[i] - t[i];
        d1[i] = d0[i] + t[i];
        src[i] = +s1[i];
        dst[i] = +d1[i];
    }
    // ---- reverse sweep ----
    for (int i = 2; i >= 0; --i) {
        adj(dst[i]) = +d1[i];
        adj(src[i]) = +s1[i];
        adj(d1[i]) = d0[i] + t[i];
        adj(s1[i]) = s0[i] - t[i];
        adj(t[i]) = s0[i] * k;
        adj(d0[i]) = +dst[i];
        adj(s0[i]) = +src[i];
    }
}
template <class S>
AAD_HD void scale_a3(const S (&x)[3], S (&y)[3], S k) {
    for (int i = 0; i < 3; ++i) { y[i] = x[i] * k + x[i] * x[i]; }
}
template <class U>
AAD_HD void scale_a3_adj(ad<U> (&x)[3], ad<U> (&y)[3], ad<U>& k) {
    // TBR: none
    // ARGS: x private; y private; k private
    // ---- forward sweep ----
    for (int i = 0; i < 3; ++i) { y[i] = x[i] * k + x[i] * x[i]; }
    // ---- reverse sweep ----
    for (int i = 2; i >= 0; --i) { adj(y[i]) = x[i] * k + x[i] * x[i]; }
}
template <class S>
AAD_HD void mix_a3(S (&b)[3], const S (&x)[3], S k) {
    S y[3];
    scale_a3(x, y, k);
    transfer_a3(y, b, k);
}
template <class U>
AAD_HD void mix_a3_adj(ad<U> (&b)[3], ad<U> (&x)[3], ad<U>& k) {
    // TBR: b0[i] (snapshot, R6) live; y0[i] (stmt 2, array output of a call) live; y1[i] (stmt 3, in-out call) live; b1[i] (stmt 3, in-out call) live
    // ARGS: b private; x private; k private
    // ---- forward sweep ----
    ad<U> b0[3];
    for (int i = 0; i < 3; ++i) { b0[i] = +b[i]; }
    ad<U> y0[3];
    aad::call_io_fwd(scale_a3<U>, x, y0, k);
    ad<U> y1[3];
    ad<U> b1[3];
    aad::call_io_fwd(transfer_a3<U>, aad::io(y1, y0), aad::io(b1, b0), k);
    for (int i = 0; i < 3; ++i) { b[i] = +b1[i]; }
    // ---- reverse sweep ----
    for (int i = 2; i >= 0; --i) { adj(b[i]) = +b1[i]; }
    aad::call_io(transfer_a3_adj<U>, aad::io(y1, y0), aad::io(b1, b0), k);
    aad::call_io(scale_a3_adj<U>, x, y0, k);
    for (int i = 2; i >= 0; --i) { adj(b0[i]) = +b[i]; }
}
template <class S> AAD_HD void mix_a3_flat(S& b0, S& b1, S& b2, S x0, S x1, S x2, S k) {
    S b[3] = {b0, b1, b2};
    const S x[3] = {x0, x1, x2};
    mix_a3(b, x, k);
    b0 = b[0]; b1 = b[1]; b2 = b[2];
}
template <class U> void mix_a3_flat_adj(ad<U>& b0, ad<U>& b1, ad<U>& b2, ad<U>& x0, ad<U>& x1, ad<U>& x2, ad<U>& k) {
    ad<U> b[3] = {b0, b1, b2}, x[3] = {x0, x1, x2};
    mix_a3_adj(b, x, k);
    b0 = b[0]; b1 = b[1]; b2 = b[2]; x0 = x[0]; x1 = x[1]; x2 = x[2];
}

// The bounded counterpart of mix_a3, with plain bounded arrays through aad::first and a span input snapshotted into a
// local array first (DESIGN §4: a span parameter is not an io/first argument). scale_n takes its length from the
// first() input and couples its elements through their mean, so a first() span of the wrong length is visible.
template <int NMAX, class S>
AAD_HD void scale_n(std::span<const S> x, std::span<S> y, S k) {
    const int n = aad::bounded_size<NMAX>(x);
    S total = S(0.0);
    for (int j = 0; j < n; ++j) { total = total + x[j]; }
    const S mean = total / S(static_cast<double>(n));
    for (int i = 0; i < n; ++i) { y[i] = x[i] * k + x[i] * mean; }
}
template <int NMAX, class U>
AAD_HD void scale_n_adj(std::span<ad<U>> x, std::span<ad<U>> y, ad<U>& k) {
    // TBR: n recorded from x (control); tot[j] (stmt 2, stored per iteration, R5) live; mean (stmt 3) live
    // ARGS: x private; y private; k private
    // ---- forward sweep ----
    const int n = aad::bounded_size<NMAX>(x);
    ad<U> tot[NMAX + 1];
    tot[0] = U(0);
    for (int j = 0; j < n; ++j) { tot[j + 1] = tot[j] + x[j]; }
    ad<U> mean = tot[n] / U(n);
    for (int i = 0; i < n; ++i) { y[i] = x[i] * k + x[i] * mean; }
    // ---- reverse sweep ----
    for (int i = n - 1; i >= 0; --i) { adj(y[i]) = x[i] * k + x[i] * mean; }
    adj(mean) = tot[n] / U(n);
    for (int j = n - 1; j >= 0; --j) { adj(tot[j + 1]) = tot[j] + x[j]; }
    adj(tot[0]) = U(0);
}
template <int NMAX, class S>
AAD_HD void mix_n(std::span<S> b, std::span<const S> x, S k) {
    const int n = aad::bounded_size<NMAX>(x);
    S y[NMAX];
    scale_n<NMAX>(x, std::span<S>(y, static_cast<std::size_t>(n)), k);
    transfer_n<NMAX>(std::span<S>(y, static_cast<std::size_t>(n)), b, k);
}
template <int NMAX, class U>
AAD_HD void mix_n_adj(std::span<ad<U>> b, std::span<ad<U>> x, ad<U>& k) {
    // TBR: n recorded from x (control); b0[i] (snapshot, R6) live; x0[i] (snapshot) live; y0[i] (stmt 3, array output of a call) live; y1[i] (stmt 4, in-out call) live; b1[i] (stmt 4, in-out call) live
    // ARGS: b private; x private; k private
    // ---- forward sweep ----
    const int n = aad::bounded_size<NMAX>(x);
    ad<U> b0[NMAX];
    ad<U> x0[NMAX];
    for (int i = 0; i < n; ++i) {
        b0[i] = +b[i];
        x0[i] = +x[i];
    }
    ad<U> y0[NMAX];
    aad::call_io_fwd(scale_n<NMAX, U>, aad::first(x0, n), aad::first(y0, n), k);
    ad<U> y1[NMAX];
    ad<U> b1[NMAX];
    aad::call_io_fwd(transfer_n<NMAX, U>, aad::io(y1, y0, n), aad::io(b1, b0, n), k);
    for (int i = 0; i < n; ++i) { b[i] = +b1[i]; }
    // ---- reverse sweep ----
    for (int i = n - 1; i >= 0; --i) { adj(b[i]) = +b1[i]; }
    aad::call_io(transfer_n_adj<NMAX, U>, aad::io(y1, y0, n), aad::io(b1, b0, n), k);
    aad::call_io(scale_n_adj<NMAX, U>, aad::first(x0, n), aad::first(y0, n), k);
    for (int i = n - 1; i >= 0; --i) {
        adj(x0[i]) = +x[i];
        adj(b0[i]) = +b[i];
    }
}
template <class S> AAD_HD void mix_n2(S& b0, S& b1, S x0, S x1, S k) {
    S b[4] = {b0, b1};
    const S x[4] = {x0, x1};
    mix_n<4>(std::span<S>(b, 2), std::span<const S>(x, 2), k);
    b0 = b[0]; b1 = b[1];
}
template <class U> void mix_n2_adj(ad<U>& b0, ad<U>& b1, ad<U>& x0, ad<U>& x1, ad<U>& k) {
    ad<U> b[4] = {b0, b1}, x[4] = {x0, x1};
    mix_n_adj<4, U>(std::span<ad<U>>(b, 2), std::span<ad<U>>(x, 2), k);
    b0 = b[0]; b1 = b[1]; x0 = x[0]; x1 = x[1];
}

// A bounded leaf whose result depends on its length and couples its elements (the mean of x divides by n): a span
// of the wrong length changes its values and adjoints, which element-wise leaves cannot show. In-out a, pure input x.
template <int NMAX, class S>
AAD_HD void meanmix_n(std::span<S> a, std::span<const S> x, S k) {
    const int n = aad::bounded_size<NMAX>(a);
    S total = S(0.0);
    for (int j = 0; j < n; ++j) { total = total + x[j]; }
    const S mean = total / S(static_cast<double>(n));
    for (int i = 0; i < n; ++i) { a[i] = a[i] * k + x[i] * mean; }
}
template <int NMAX, class U>
AAD_HD void meanmix_n_adj(std::span<ad<U>> a, std::span<ad<U>> x, ad<U>& k) {
    // TBR: n recorded from a (control); tot[j] (stmt 2, stored per iteration, R5) live; mean (stmt 3) live; a0[i] (snapshot, R6) live; a1[i] (stmt 4) live
    // ARGS: a private; x private; k private
    // ---- forward sweep ----
    const int n = aad::bounded_size<NMAX>(a);
    ad<U> tot[NMAX + 1];
    tot[0] = U(0);
    for (int j = 0; j < n; ++j) { tot[j + 1] = tot[j] + x[j]; }
    ad<U> mean = tot[n] / U(n);
    ad<U> a0[NMAX];
    ad<U> a1[NMAX];
    for (int i = 0; i < n; ++i) {
        a0[i] = +a[i];
        a1[i] = a0[i] * k + x[i] * mean;
        a[i] = +a1[i];
    }
    // ---- reverse sweep ----
    for (int i = n - 1; i >= 0; --i) {
        adj(a[i]) = +a1[i];
        adj(a1[i]) = a0[i] * k + x[i] * mean;
        adj(a0[i]) = +a[i];
    }
    adj(mean) = tot[n] / U(n);
    for (int j = n - 1; j >= 0; --j) { adj(tot[j + 1]) = tot[j] + x[j]; }
    adj(tot[0]) = U(0);
}
// Twice through the composite: one bounded io argument and one plain bounded input (aad::first) per call.
template <int NMAX, class S>
AAD_HD void meanmix2_n(std::span<S> a, std::span<const S> x, S k) {
    meanmix_n<NMAX>(a, x, k);
    meanmix_n<NMAX>(a, x, k);
}
template <int NMAX, class U>
AAD_HD void meanmix2_n_adj(std::span<ad<U>> a, std::span<ad<U>> x, ad<U>& k) {
    // TBR: n recorded from a (control); a0[i] (snapshot, R6) live; x0[i] (snapshot) live; a1[i] (stmt 3, in-out call) live; a2[i] (stmt 4, in-out call) live
    // ARGS: a private; x private; k private
    // ---- forward sweep ----
    const int n = aad::bounded_size<NMAX>(a);
    ad<U> a0[NMAX];
    ad<U> x0[NMAX];
    for (int i = 0; i < n; ++i) {
        a0[i] = +a[i];
        x0[i] = +x[i];
    }
    ad<U> a1[NMAX];
    aad::call_io_fwd(meanmix_n<NMAX, U>, aad::io(a1, a0, n), aad::first(x0, n), k);
    ad<U> a2[NMAX];
    aad::call_io_fwd(meanmix_n<NMAX, U>, aad::io(a2, a1, n), aad::first(x0, n), k);
    for (int i = 0; i < n; ++i) { a[i] = +a2[i]; }
    // ---- reverse sweep ----
    for (int i = n - 1; i >= 0; --i) { adj(a[i]) = +a2[i]; }
    aad::call_io(meanmix_n_adj<NMAX, U>, aad::io(a2, a1, n), aad::first(x0, n), k);
    aad::call_io(meanmix_n_adj<NMAX, U>, aad::io(a1, a0, n), aad::first(x0, n), k);
    for (int i = n - 1; i >= 0; --i) {
        adj(x0[i]) = +x[i];
        adj(a0[i]) = +a[i];
    }
}
// Flat wrappers at n = 2 under cap 4; the caller's storage past n holds nonzero sentinels.
template <class S> AAD_HD void meanmix_n2(S& a0, S& a1, S x0, S x1, S k) {
    S a[4] = {a0, a1, S(7.0), S(-3.0)};
    const S x[4] = {x0, x1, S(5.0), S(2.0)};
    meanmix_n<4>(std::span<S>(a, 2), std::span<const S>(x, 2), k);
    a0 = a[0]; a1 = a[1];
}
template <class U> void meanmix_n2_adj(ad<U>& a0, ad<U>& a1, ad<U>& x0, ad<U>& x1, ad<U>& k) {
    ad<U> a[4] = {a0, a1, ad<U>(7.0), ad<U>(-3.0)}, x[4] = {x0, x1, ad<U>(5.0), ad<U>(2.0)};
    meanmix_n_adj<4, U>(std::span<ad<U>>(a, 2), std::span<ad<U>>(x, 2), k);
    a0 = a[0]; a1 = a[1]; x0 = x[0]; x1 = x[1];
}
template <class S> AAD_HD void meanmix2_n2(S& a0, S& a1, S x0, S x1, S k) {
    S a[4] = {a0, a1, S(7.0), S(-3.0)};
    const S x[4] = {x0, x1, S(5.0), S(2.0)};
    meanmix2_n<4>(std::span<S>(a, 2), std::span<const S>(x, 2), k);
    a0 = a[0]; a1 = a[1];
}
template <class U> void meanmix2_n2_adj(ad<U>& a0, ad<U>& a1, ad<U>& x0, ad<U>& x1, ad<U>& k) {
    ad<U> a[4] = {a0, a1, ad<U>(7.0), ad<U>(-3.0)}, x[4] = {x0, x1, ad<U>(5.0), ad<U>(2.0)};
    meanmix2_n_adj<4, U>(std::span<ad<U>>(a, 2), std::span<ad<U>>(x, 2), k);
    a0 = a[0]; a1 = a[1]; x0 = x[0]; x1 = x[1];
}
template <class S> AAD_HD void meanmix2_n1(S& a0, S x0, S k) {
    S a[4] = {a0, S(7.0), S(-3.0), S(1.5)};
    const S x[4] = {x0, S(5.0), S(2.0), S(-1.0)};
    meanmix2_n<4>(std::span<S>(a, 1), std::span<const S>(x, 1), k);
    a0 = a[0];
}
template <class U> void meanmix2_n1_adj(ad<U>& a0, ad<U>& x0, ad<U>& k) {
    ad<U> a[4] = {a0, ad<U>(7.0), ad<U>(-3.0), ad<U>(1.5)}, x[4] = {x0, ad<U>(5.0), ad<U>(2.0), ad<U>(-1.0)};
    meanmix2_n_adj<4, U>(std::span<ad<U>>(a, 1), std::span<ad<U>>(x, 1), k);
    a0 = a[0]; x0 = x[0];
}
template <class S> AAD_HD void meanmix2_n4(S& a0, S& a1, S& a2, S& a3, S x0, S x1, S x2, S x3, S k) {
    S a[4] = {a0, a1, a2, a3};
    const S x[4] = {x0, x1, x2, x3};
    meanmix2_n<4>(std::span<S>(a, 4), std::span<const S>(x, 4), k);
    a0 = a[0]; a1 = a[1]; a2 = a[2]; a3 = a[3];
}
template <class U> void meanmix2_n4_adj(ad<U>& a0, ad<U>& a1, ad<U>& a2, ad<U>& a3, ad<U>& x0, ad<U>& x1, ad<U>& x2, ad<U>& x3, ad<U>& k) {
    ad<U> a[4] = {a0, a1, a2, a3}, x[4] = {x0, x1, x2, x3};
    meanmix2_n_adj<4, U>(std::span<ad<U>>(a, 4), std::span<ad<U>>(x, 4), k);
    a0 = a[0]; a1 = a[1]; a2 = a[2]; a3 = a[3]; x0 = x[0]; x1 = x[1]; x2 = x[2]; x3 = x[3];
}
template <class S> AAD_HD void meanmix2_n3(S& a0, S& a1, S& a2, S x0, S x1, S x2, S k) {
    S a[4] = {a0, a1, a2, S(7.0)};
    const S x[4] = {x0, x1, x2, S(5.0)};
    meanmix2_n<4>(std::span<S>(a, 3), std::span<const S>(x, 3), k);
    a0 = a[0]; a1 = a[1]; a2 = a[2];
}
template <class U> void meanmix2_n3_adj(ad<U>& a0, ad<U>& a1, ad<U>& a2, ad<U>& x0, ad<U>& x1, ad<U>& x2, ad<U>& k) {
    ad<U> a[4] = {a0, a1, a2, ad<U>(7.0)}, x[4] = {x0, x1, x2, ad<U>(5.0)};
    meanmix2_n_adj<4, U>(std::span<ad<U>>(a, 3), std::span<ad<U>>(x, 3), k);
    a0 = a[0]; a1 = a[1]; a2 = a[2]; x0 = x[0]; x1 = x[1]; x2 = x[2];
}

namespace {
const aad::verify::io_spec<7> transfer_n3_spec{
    .name = "transfer_n3",
    .io = {true, true, true, true, true, true, false},
    .domain = {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-1.0, 1.0}},
};
const aad::verify::io_spec<3> transfer2_n1_spec{
    .name = "transfer2_n1",
    .io = {true, true, false},
    .domain = {{-2.0, 2.0}, {-2.0, 2.0}, {-1.0, 1.0}},
};
const aad::verify::io_spec<5> transfer2_n2_spec{
    .name = "transfer2_n2",
    .io = {true, true, true, true, false},
    .domain = {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-1.0, 1.0}},
};
const aad::verify::io_spec<7> transfer2_n3_spec{
    .name = "transfer2_n3",
    .io = {true, true, true, true, true, true, false},
    .domain = {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-1.0, 1.0}},
};
const aad::verify::io_spec<7> mix_a3_flat_spec{
    .name = "mix_a3",
    .io = {true, true, true, false, false, false, false},
    .domain = {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-1.0, 1.0}},
};
const aad::verify::io_spec<5> mix_n2_spec{
    .name = "mix_n2",
    .io = {true, true, false, false, false},
    .domain = {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-1.0, 1.0}},
};
}
AAD_VERIFY_ADJOINT_IO(transfer_n3, transfer_n3_spec)
AAD_VERIFY_ADJOINT_IO(transfer2_n1, transfer2_n1_spec)
AAD_VERIFY_ADJOINT_IO(transfer2_n2, transfer2_n2_spec)
AAD_VERIFY_ADJOINT_IO(transfer2_n3, transfer2_n3_spec)
AAD_VERIFY_ADJOINT_IO(mix_a3_flat, mix_a3_flat_spec)
AAD_VERIFY_ADJOINT_IO(mix_n2, mix_n2_spec)
namespace {
const aad::verify::io_spec<5> meanmix_n2_spec{
    .name = "meanmix_n2",
    .io = {true, true, false, false, false},
    .domain = {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-1.0, 1.0}},
};
const aad::verify::io_spec<5> meanmix2_n2_spec{
    .name = "meanmix2_n2",
    .io = {true, true, false, false, false},
    .domain = {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-1.0, 1.0}},
};
const aad::verify::io_spec<7> meanmix2_n3_spec{
    .name = "meanmix2_n3",
    .io = {true, true, true, false, false, false, false},
    .domain = {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-1.0, 1.0}},
};
}
AAD_VERIFY_ADJOINT_IO(meanmix_n2, meanmix_n2_spec)
AAD_VERIFY_ADJOINT_IO(meanmix2_n2, meanmix2_n2_spec)
AAD_VERIFY_ADJOINT_IO(meanmix2_n3, meanmix2_n3_spec)
namespace {
const aad::verify::io_spec<3> meanmix2_n1_spec{
    .name = "meanmix2_n1",
    .io = {true, false, false},
    .domain = {{-2.0, 2.0}, {-2.0, 2.0}, {-1.0, 1.0}},
};
const aad::verify::io_spec<9> meanmix2_n4_spec{
    .name = "meanmix2_n4",
    .io = {true, true, true, true, false, false, false, false, false},
    .domain = {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-1.0, 1.0}},
};
}
AAD_VERIFY_ADJOINT_IO(meanmix2_n1, meanmix2_n1_spec)
AAD_VERIFY_ADJOINT_IO(meanmix2_n4, meanmix2_n4_spec)

TEST_CASE("bounded_size: the span's length as an int, under the cap") {
    double v[5] = {};
    CHECK(aad::bounded_size<5>(std::span<double>(v, 5)) == 5);
    CHECK(aad::bounded_size<8>(std::span<const double>(v, 3)) == 3);
    CHECK(aad::bounded_size<8>(std::span<double>(v, 0)) == 0);
}

TEST_CASE("io_check ranges: overlap is detected only for intersecting non-empty ranges") {
    ad<T> s[6];
    using aad::detail::overlap;
    using aad::detail::range_of;
    CHECK(overlap(range_of(&s[0], 3), range_of(&s[2], 2)));
    CHECK(overlap(range_of(&s[2], 2), range_of(&s[0], 3)));
    CHECK(!overlap(range_of(&s[0], 3), range_of(&s[3], 3)));
    CHECK(!overlap(range_of(&s[0], 0), range_of(&s[0], 3)));   // an empty range overlaps nothing
    CHECK(overlap(range_of(&s[1], 1), range_of(&s[1], 1)));
}

TEST_CASE("bounded arrays: the elements past n, and every .a in the forward call, are left alone") {
    // composite-local storage past n holds nonzero sentinels in .v and .a
    ad<T> x0[4] = {ad<T>(0.5), ad<T>(-0.25), ad<T>(9.0), ad<T>(8.0)};
    ad<T> a0[4] = {ad<T>(1.5), ad<T>(0.75), ad<T>(6.0), ad<T>(4.0)};
    ad<T> a1[4] = {ad<T>(0.0), ad<T>(0.0), ad<T>(13.0), ad<T>(12.0)};
    ad<T> y0[4] = {ad<T>(0.0), ad<T>(0.0), ad<T>(17.0), ad<T>(16.0)};
    ad<T> k(0.3);
    for (int i = 0; i < 4; ++i) { x0[i].a = 20 + i; a0[i].a = 30 + i; a1[i].a = 40 + i; y0[i].a = 50 + i; }
    aad::call_io_fwd(meanmix_n<4, T>, aad::io(a1, a0, 2), aad::first(x0, 2), k);
    aad::call_io_fwd(scale_n<4, T>, aad::first(x0, 2), aad::first(y0, 2), k);
    // forward: no .a touched anywhere; nothing past n written
    for (int i = 0; i < 4; ++i) {
        CHECK(x0[i].a == 20.0 + i);
        CHECK(a0[i].a == 30.0 + i);
        CHECK(a1[i].a == 40.0 + i);
        CHECK(y0[i].a == 50.0 + i);
    }
    CHECK(x0[2].v == 9.0);
    CHECK(x0[3].v == 8.0);
    CHECK(a1[2].v == 13.0);
    CHECK(a1[3].v == 12.0);
    CHECK(y0[2].v == 17.0);
    CHECK(y0[3].v == 16.0);
    // the values within n are those of the forward on the first two elements only (mean over n = 2)
    const double mean = (0.5 - 0.25) / 2.0;
    CHECK(a1[0].v == 1.5 * 0.3 + 0.5 * mean);
    CHECK(a1[1].v == 0.75 * 0.3 + -0.25 * mean);
    CHECK(y0[0].v == 0.5 * 0.3 + 0.5 * mean);       // scale_n's mean is over the first() length 2 too
    CHECK(y0[1].v == -0.25 * 0.3 + -0.25 * mean);
    // reverse: past n, seeds are not consumed and pre adjoints receive nothing
    aad::call_io(meanmix_n_adj<4, T>, aad::io(a1, a0, 2), aad::first(x0, 2), k);
    CHECK(a1[0].a == 0.0);
    CHECK(a1[1].a == 0.0);
    CHECK(a1[2].a == 42.0);
    CHECK(a1[3].a == 43.0);
    CHECK(a0[2].a == 32.0);
    CHECK(a0[3].a == 33.0);
    CHECK(x0[2].a == 22.0);
    CHECK(x0[3].a == 23.0);
    CHECK(a0[2].v == 6.0);
    CHECK(x0[2].v == 9.0);
}

TEST_CASE("call_io_fwd: scalar io equals the copy-then-call form, constant pre-state, no .a touched") {
    ad<T> m0(0.6), x(0.7);
    m0.a = 3;
    x.a = 4;
    ad<T> m1;
    m1.a = 9;                                  // a post-state's .a is not the forward helper's business
    aad::call_io_fwd(bump<T>, aad::io(m1, m0), x);
    ad<T> r = +m0;
    bump(r.v, x.v);
    CHECK(m1.v == r.v);
    CHECK(m1.a == 9.0);
    CHECK(m0.v == 0.6);
    CHECK(m0.a == 3.0);
    CHECK(x.a == 4.0);
    ad<T> c1;
    aad::call_io_fwd(bump<T>, aad::io(c1, T(0.6)), x);
    CHECK(c1.v == r.v);
}

TEST_CASE("call_io_fwd: returns the forward function's value; a plain bounded input array passes values") {
    ad<T> xs[4] = {ad<T>(1.0), ad<T>(2.0), ad<T>(3.0), ad<T>(7.0)};
    ad<T> ys[4];
    ad<T> k(0.5);
    aad::call_io_fwd(scale_n<4, T>, aad::first(xs, 3), aad::first(ys, 3), k);
    const double xmean = (1.0 + 2.0 + 3.0) / 3.0;
    for (int i = 0; i < 3; ++i) { CHECK(ys[i].v == xs[i].v * 0.5 + xs[i].v * xmean); }
    CHECK(ys[3].v == 0.0);                     // past n: never written
    const auto twice = [](T v) { return T(2) * v; };
    ad<T> u = aad::call_io_fwd(twice, k);
    CHECK(u.v == 1.0);
}

TEST_CASE("bounded io: seeds consumed, pre adjoints accumulate, elements past n untouched in .v and .a") {
    ad<T> a0[3] = {ad<T>(0.8), ad<T>(-0.3), ad<T>(5.0)};
    ad<T> b0[3] = {ad<T>(0.2), ad<T>(0.4), ad<T>(6.0)};
    ad<T> k(0.25);
    a0[2].a = 11;                              // sentinels past n = 2
    b0[2].a = 12;
    ad<T> a1[3];
    ad<T> b1[3];
    a1[2] = ad<T>(13.0);
    a1[2].a = 14;
    aad::call_io_fwd(transfer_n<3, T>, aad::io(a1, a0, 2), aad::io(b1, b0, 2), k);
    CHECK(a1[2].v == 13.0);
    for (int i = 0; i < 2; ++i) {
        a1[i].a = 1.0;
        b1[i].a = -2.0;
        a0[i].a = 0.5;                         // pre adjoints accumulate onto what is there
    }
    aad::call_io(transfer_n_adj<3, T>, aad::io(a1, a0, 2), aad::io(b1, b0, 2), k);
    // reference: the leaf adjoint on fresh slots
    ad<T> sa[2] = {ad<T>(0.8), ad<T>(-0.3)}, sb[2] = {ad<T>(0.2), ad<T>(0.4)};
    ad<T> kk(0.25);
    for (int i = 0; i < 2; ++i) { sa[i].a = 1.0; sb[i].a = -2.0; }
    transfer_n_adj<3, T>(std::span<ad<T>>(sa, 2), std::span<ad<T>>(sb, 2), kk);
    for (int i = 0; i < 2; ++i) {
        CHECK(a1[i].a == 0.0);
        CHECK(b1[i].a == 0.0);
        CHECK(a0[i].a == 0.5 + sa[i].a);
        CHECK(b0[i].a == sb[i].a);
        CHECK(a0[i].v == (i == 0 ? 0.8 : -0.3));
    }
    CHECK(k.a == kk.a);
    CHECK(a0[2].v == 5.0);
    CHECK(a0[2].a == 11.0);
    CHECK(b0[2].a == 12.0);
    CHECK(a1[2].v == 13.0);
    CHECK(a1[2].a == 14.0);
}

TEST_CASE("bounded io: a zero seed pushes nothing; n = 0 is a no-op") {
    ad<T> a0[2] = {ad<T>(0.8), ad<T>(0.3)}, b0[2] = {ad<T>(0.2), ad<T>(0.4)}, a1[2], b1[2];
    ad<T> k(0.25);
    aad::call_io_fwd(transfer_n<2, T>, aad::io(a1, a0, 2), aad::io(b1, b0, 2), k);
    aad::call_io(transfer_n_adj<2, T>, aad::io(a1, a0, 2), aad::io(b1, b0, 2), k);
    for (int i = 0; i < 2; ++i) { CHECK(a0[i].a == 0.0); CHECK(b0[i].a == 0.0); }
    CHECK(k.a == 0.0);
    a1[0].a = 1.0;
    aad::call_io(transfer_n_adj<2, T>, aad::io(a1, a0, 0), aad::io(b1, b0, 0), k);
    CHECK(a1[0].a == 1.0);                     // n = 0: nothing consumed
    CHECK(k.a == 0.0);
}

TEST_CASE("bounded io: the composite equals the hand-chained leaf adjoints") {
    ad<T> a[3] = {ad<T>(0.8), ad<T>(-0.3), ad<T>(1.1)}, b[3] = {ad<T>(0.2), ad<T>(0.4), ad<T>(-0.7)};
    ad<T> k(0.3);
    for (int i = 0; i < 3; ++i) { a[i].a = 1.0 + i; b[i].a = -0.5 * i; }
    transfer2_n_adj<3, T>(std::span<ad<T>>(a, 3), std::span<ad<T>>(b, 3), k);
    // by hand: call 1 (a -> b) from the inputs, call 2 (b -> a) from call 1's post-states
    double pa[3] = {0.8, -0.3, 1.1}, pb[3] = {0.2, 0.4, -0.7};
    double qa[3], qb[3];
    for (int i = 0; i < 3; ++i) { qa[i] = pa[i]; qb[i] = pb[i]; }
    transfer_n<3>(std::span<double>(qa, 3), std::span<double>(qb, 3), 0.3);   // after call 1
    ad<T> r2b[3], r2a[3], r1a[3], r1b[3], kk(0.3);
    for (int i = 0; i < 3; ++i) {
        r2b[i] = ad<T>(qb[i]); r2b[i].a = -0.5 * i;   // call 2's src is b, its dst is a
        r2a[i] = ad<T>(qa[i]); r2a[i].a = 1.0 + i;
    }
    transfer_n_adj<3, T>(std::span<ad<T>>(r2b, 3), std::span<ad<T>>(r2a, 3), kk);
    for (int i = 0; i < 3; ++i) {
        r1a[i] = ad<T>(pa[i]); r1a[i].a = r2a[i].a;
        r1b[i] = ad<T>(pb[i]); r1b[i].a = r2b[i].a;
    }
    transfer_n_adj<3, T>(std::span<ad<T>>(r1a, 3), std::span<ad<T>>(r1b, 3), kk);
    double fa[3], fb[3];
    for (int i = 0; i < 3; ++i) { fa[i] = qa[i]; fb[i] = qb[i]; }
    transfer_n<3>(std::span<double>(fb, 3), std::span<double>(fa, 3), 0.3);   // after call 2
    for (int i = 0; i < 3; ++i) {
        CHECK(a[i].v == fa[i]);
        CHECK(b[i].v == fb[i]);
        CHECK(a[i].a == r1a[i].a);
        CHECK(b[i].a == r1b[i].a);
    }
    CHECK(k.a == kk.a);
}

TEST_CASE("fixed io: the same pre array in two io arguments sums both pre adjoints") {
    ad<T> p0[3] = {ad<T>(0.8), ad<T>(0.3), ad<T>(-0.4)}, k(0.2);
    ad<T> p1[3], q1[3];
    aad::call_io_fwd(transfer_a3<T>, aad::io(p1, p0), aad::io(q1, p0), k);
    for (int i = 0; i < 3; ++i) { p1[i].a = 0.7; q1[i].a = -1.1; }
    aad::call_io(transfer_a3_adj<T>, aad::io(p1, p0), aad::io(q1, p0), k);
    ad<T> sa[3] = {ad<T>(0.8), ad<T>(0.3), ad<T>(-0.4)}, sb[3] = {ad<T>(0.8), ad<T>(0.3), ad<T>(-0.4)}, kk(0.2);
    for (int i = 0; i < 3; ++i) { sa[i].a = 0.7; sb[i].a = -1.1; }
    transfer_a3_adj(sa, sb, kk);
    for (int i = 0; i < 3; ++i) {
        CHECK(p0[i].a == doctest::Approx(sa[i].a + sb[i].a).epsilon(1e-15));
        CHECK(p1[i].a == 0.0);
        CHECK(q1[i].a == 0.0);
    }
    CHECK(k.a == kk.a);
}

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
