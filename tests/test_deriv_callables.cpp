// derivative() calls fn exactly as its constraint std::invocable<F &, T const &> promises: through std::invoke, with a
// T const lvalue, for every stencil. Regression tests: the evaluator for more than two nodes used to pass a temporary,
// and every branch called fn(...) directly, which rejects member-function pointers. Then the rule for fn's result
// (nxx::detail::value_of) as nxx::deriv applies it: for a class type T, T, not an expression. The user types and the
// callables are shared with the tests of nxx::roots (tests/user_types.hpp); the same rule in nxx::roots is checked in
// tests/test_roots_callables.cpp, and the checks of value_of that name no module in tests/test_math.cpp.

#include <numerixx/deriv.hpp>

#include "user_types.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>

#include <doctest/doctest.h>

#include <concepts>
#include <expected>
#include <limits>
#include <optional>
#include <type_traits>
#include <utility>

using nxx::deriv::Backward;
using nxx::deriv::Central;
using nxx::deriv::derivative;
using nxx::deriv::Forward;
using user_types::BuiltIn;
using user_types::ExpressionOfLocal;
using user_types::ExpressionOfParameter;
using user_types::Member;
using user_types::Narrow;
using user_types::NoDefault;
using user_types::Other;
using user_types::Plain;
using user_types::Real;
using user_types::ValueOfT;

namespace {

    // Accepts lvalues only: a temporary argument would select the deleted overload and fail to compile.
    struct LvalueOnly
    {
        constexpr double operator()(double const &x) const { return x * x; }
        double operator()(double &&) const = delete;
    };

    constexpr Plain plain_square(Plain const &x) { return x * x; }

    template<typename T>
    constexpr T narrow_square(T const &x) { return x * x; }

    template<typename M, int N, typename T>
    constexpr bool accepted = requires { derivative<M, N>(narrow_square<T>, T(1)); };

    // The options are a parameter of the requires-expression, so that it holds a plain call: MSVC's concepts
    // misreport a braced list inside one (docs/PHASE10.1_API.md, Spike, finding 3).
    template<typename M, int N, typename T>
    constexpr bool accepted_with_step =
        requires(nxx::deriv::Options<T> const &options) { derivative<M, N>(narrow_square<T>, T(1), options); };

} // namespace

// The user types model nxx::real, with the numeric_limits of tests/user_types.hpp.
static_assert(nxx::real<NoDefault> && !std::is_default_constructible_v<NoDefault>);
static_assert(nxx::real<Plain>);

// x^2 at 3 with h = 1/2: exact for every rule of order >= 2 and for Ridders (6; the second derivative is 2, the
// third 0).
static_assert(derivative(plain_square, Plain(3), { .step = Plain(0.5) })->value.v == 6.0);
static_assert(derivative<Forward<2>>(plain_square, Plain(3), { .step = Plain(0.5) })->value.v == 6.0);
static_assert(derivative<nxx::deriv::Ridders>(plain_square, Plain(3), { .step = Plain(0.5) })->value.v == 6.0);
static_assert(derivative<Central<2>, 2>(plain_square, Plain(3), { .step = Plain(0.5) })->value.v == 2.0);
static_assert(derivative<Central<4>, 3>(plain_square, Plain(3), { .step = Plain(0.5) })->value.v == 0.0);

// A rule whose integer weights T cannot hold exactly is rejected by the constraint detail::exact_weights, so that a
// requires-expression sees it (U-10). Largest integers: Central<2> 2 (f' to f''') and 6 (f''''), Central<4> up to 56,
// Central<10> 2520 for f', Forward<6> 450 for f' and 9490 for f''; Ridders uses Central<2>'s table.
static_assert(accepted<Central<2>, 1, Narrow<11>> && accepted<Central<2>, 4, Narrow<11>>);
static_assert(accepted<Central<4>, 4, Narrow<11>> && accepted<nxx::deriv::Ridders, 4, Narrow<11>>);
static_assert(!accepted<Central<10>, 1, Narrow<11>> && !accepted_with_step<Central<10>, 1, Narrow<11>>);
static_assert(accepted<Forward<6>, 1, Narrow<11>> && !accepted<Forward<6>, 2, Narrow<11>>);
static_assert(!accepted<Backward<6>, 2, Narrow<11>>);
static_assert(accepted<nxx::deriv::Ridders, 1, Narrow<2>> && accepted<nxx::deriv::Ridders, 3, Narrow<2>>);
static_assert(!accepted<nxx::deriv::Ridders, 4, Narrow<2>> && !accepted<Central<2>, 4, Narrow<2>>);
static_assert(accepted<Central<2>, 3, Narrow<2>>);
// The one-sided extrapolations use Forward<1>'s table: 1, 2, 3 and 6 for f' to f''''.
static_assert(accepted<nxx::deriv::ForwardRidders, 3, Narrow<2>>);
static_assert(!accepted<nxx::deriv::ForwardRidders, 4, Narrow<2>>);
static_assert(accepted<nxx::deriv::BackwardRidders, 4, Narrow<11>>);
// The built-in types hold every table: Central<10> f'''' needs 6,222,216, below float's 2^24.
static_assert(accepted<Central<10>, 4, double> && accepted<Forward<6>, 4, double>);
static_assert(accepted_with_step<Central<10>, 3, float> && accepted_with_step<Backward<6>, 3, float>);
// derivative_of's callable carries the same constraint: invocable exactly where derivative<M, N>(fn, x) is, for a
// stored step type that converts to the type of x implicitly (docs/PHASE10.1_API.md, Behaviour E). Narrow's
// constructor from a floating-point value is explicit, so its options name the type: Options<Narrow<11>>.
using NarrowOptions = nxx::deriv::Options<Narrow<11>>;
static_assert(std::is_invocable_v<
    decltype(nxx::deriv::derivative_of(narrow_square<Narrow<11>>, NarrowOptions{})) const &, Narrow<11> const &>);
static_assert(!std::is_invocable_v<
    decltype(nxx::deriv::derivative_of<Central<10>>(narrow_square<Narrow<11>>, NarrowOptions{})) const &,
    Narrow<11> const &>);
static_assert(!std::is_invocable_v<
    decltype(nxx::deriv::derivative_of<Forward<6>, 2>(narrow_square<Narrow<11>>, NarrowOptions{})) &,
    Narrow<11> const &>);
// Without options the callable stores a long double, which does not convert to Narrow implicitly: it is not invocable
// at a Narrow, as derivative(fn, x, {.step = s}) with a long double s does not compile for one (Behaviour E: the
// callable compiles exactly when that call does).
static_assert(!std::is_invocable_v<decltype(nxx::deriv::derivative_of(narrow_square<Narrow<11>>)) const &,
    Narrow<11> const &>);
// A narrow type differentiates where its digits suffice: x^2 at 3 with h = 1/2 is exact.
static_assert(derivative(narrow_square<Narrow<11>>, Narrow<11>(3), { .step = Narrow<11>(0.5) })->value.v == 6.0);

// Ridders on the user types: x^2 at 3 with h = 1/2 is exact at level 1 (A[1][1] equals its parent), so 6 exactly.
static_assert(derivative<nxx::deriv::Ridders>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 6.0);
static_assert(
    derivative<nxx::deriv::Ridders>([](NoDefault const &x) { return x * x; }, NoDefault(3), { .step = NoDefault(0.5) })
        ->value.v
    == 6.0);

// Higher orders on the user types: x^2 has f'' = 2, and the second difference is exact for it whatever the step (2 at
// every Ridders level, so the tableau stops on exact agreement); f''' and f'''' of x^2 are 0.
static_assert(derivative<Central<2>, 2>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 2.0);
static_assert(derivative<nxx::deriv::Ridders, 2>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 2.0);
static_assert(derivative<Central<4>, 3>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 0.0);
static_assert(derivative<nxx::deriv::Ridders, 4>([](NoDefault const &x) { return x * x; }, NoDefault(3),
                                                 { .step = NoDefault(0.5) })
                  ->value.v
              == 0.0);

// The one-sided extrapolations on the user types, and BackwardRidders through its mirrored callable, which passes fn
// a T const lvalue too. x^2 at 3 with h = 1/2: the forward rule's error is linear in h for a quadratic, so the first
// column is exact, 6; f'' is exact at every level, 2.
static_assert(derivative<nxx::deriv::ForwardRidders>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 6.0);
static_assert(derivative<nxx::deriv::BackwardRidders>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 6.0);
static_assert(derivative<nxx::deriv::BackwardRidders, 2>(&Real::square, Real(3), { .step = Real(0.5) })->value.v
              == 2.0);
static_assert(derivative<nxx::deriv::ForwardRidders>([](NoDefault const &x) { return x * x; }, NoDefault(3),
                                                     { .step = NoDefault(0.5) })
                  ->value.v
              == 6.0);
static_assert(derivative<nxx::deriv::BackwardRidders>(plain_square, Plain(3), { .step = Plain(0.5) })->value.v == 6.0);
static_assert(derivative<nxx::deriv::BackwardRidders>(LvalueOnly{}, 1.0, { .step = 0.5 }) == 2.0);

static_assert(std::invocable<LvalueOnly &, double const &> && !std::invocable<LvalueOnly &, double>);
static_assert(nxx::real<Real> && std::invocable<decltype(&Real::square) &, Real const &>);

// x^2 at x = 1 with h = 1/2: the rules of order >= 2 are exact (2), Backward<1> has the error -h f''/2 = -1/2.
static_assert(derivative<Central<2>>(LvalueOnly{}, 1.0, { .step = 0.5 }) == 2.0);
static_assert(derivative<Central<4>>(LvalueOnly{}, 1.0, { .step = 0.5 }) == 2.0);
static_assert(derivative<Forward<2>>(LvalueOnly{}, 1.0, { .step = 0.5 }) == 2.0);
static_assert(derivative<Backward<1>>(LvalueOnly{}, 1.0, { .step = 0.5 }) == 1.5);

// x^2 at x = 3 with h = 1/2, through the member-function pointer: exact, 6.
static_assert(derivative(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 6.0);
static_assert(derivative<Central<4>>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 6.0);
static_assert(derivative<Forward<2>>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 6.0);

TEST_CASE("deriv: callables are invoked with a T const lvalue through std::invoke")
{
    // The compile-time cases above, at run time.
    CHECK(derivative<Central<2>>(LvalueOnly{}, 1.0, { .step = 0.5 }) == 2.0);
    CHECK(derivative<Central<4>>(LvalueOnly{}, 1.0, { .step = 0.5 }) == 2.0);
    CHECK(derivative<Forward<2>>(LvalueOnly{}, 1.0, { .step = 0.5 }) == 2.0);
    CHECK(derivative<Backward<1>>(LvalueOnly{}, 1.0, { .step = 0.5 }) == 1.5);
    CHECK(derivative(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 6.0);
    CHECK(derivative<Central<4>>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 6.0);
    CHECK(derivative<Forward<2>>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 6.0);

    // Ridders on the user types, as in the static_asserts above.
    CHECK(derivative<nxx::deriv::Ridders>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 6.0);
    CHECK(derivative<nxx::deriv::Ridders>([](NoDefault const &x) { return x * x; }, NoDefault(3),
                                          { .step = NoDefault(0.5) })
              ->value.v
          == 6.0);

    // The one-sided extrapolations above.
    CHECK(derivative<nxx::deriv::ForwardRidders>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 6.0);
    CHECK(derivative<nxx::deriv::BackwardRidders>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 6.0);
    CHECK(derivative<nxx::deriv::BackwardRidders, 2>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 2.0);
    CHECK(derivative<nxx::deriv::BackwardRidders>(LvalueOnly{}, 1.0, { .step = 0.5 }) == 2.0);
    CHECK(derivative<nxx::deriv::BackwardRidders>(plain_square, Plain(3), { .step = Plain(0.5) })->value.v == 6.0);

    // The higher orders above.
    CHECK(derivative<Central<2>, 2>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 2.0);
    CHECK(derivative<nxx::deriv::Ridders, 2>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 2.0);
    CHECK(derivative<Central<4>, 3>(&Real::square, Real(3), { .step = Real(0.5) })->value.v == 0.0);
    CHECK(derivative<nxx::deriv::Ridders, 4>([](NoDefault const &x) { return x * x; }, NoDefault(3),
                                             { .step = NoDefault(0.5) })
              ->value.v
          == 0.0);

    // The default step on the user type: x^2 is exact for the central difference, so only rounding remains. At x = 3,
    // h = 3 eps^(1/3); fn's values give S eps |f| / h = 3 eps^(2/3) (S = 1, f = 9) and the points
    // S/2 eps |x f'| / h = 3 eps^(2/3) (x f' = 18), so about 6 eps^(2/3) = 2.2e-10, or 4e-11 relative to 6.
    auto const d = derivative(&Real::square, Real(3));
    REQUIRE(d.has_value());
    CHECK(d->value.v == doctest::Approx(6.0).epsilon(2e-10));
}

TEST_CASE("deriv: a user type with numeric_limits written member by member")
{
    // The compile-time cases above, at run time, and the default step, whose bound is the one argued for Real.
    CHECK(derivative(plain_square, Plain(3), { .step = Plain(0.5) })->value.v == 6.0);
    CHECK(derivative<Forward<2>>(plain_square, Plain(3), { .step = Plain(0.5) })->value.v == 6.0);
    CHECK(derivative<nxx::deriv::Ridders>(plain_square, Plain(3), { .step = Plain(0.5) })->value.v == 6.0);
    CHECK(derivative<Central<2>, 2>(plain_square, Plain(3), { .step = Plain(0.5) })->value.v == 2.0);
    CHECK(derivative<Central<4>, 3>(plain_square, Plain(3), { .step = Plain(0.5) })->value.v == 0.0);
    auto const d = derivative(plain_square, Plain(3));
    REQUIRE(d.has_value());
    CHECK(d->value.v == doctest::Approx(6.0).epsilon(2e-10));
}

namespace {

    namespace mp = boost::multiprecision;
    using bin50 = mp::cpp_bin_float_50;                            // expression templates off
    using bin50_et = mp::number<mp::cpp_bin_float<50>, mp::et_on>; // on
    using dec50 = mp::cpp_dec_float_50;                            // on by default

    // nxx::deriv's estimate, as a fn around derivative() returns it.
    template<typename T>
    struct EstimateOf
    {
        nxx::deriv::Estimate<T> operator()(T const &x) const { return { x, std::nullopt }; }
    };

    template<typename F, typename T>
    constexpr bool differentiable = requires(F const &fn, T const &x) {
        nxx::deriv::derivative(fn, x);
        nxx::deriv::derivative(fn, x, { .step = x });
        nxx::deriv::derivative<nxx::deriv::Ridders>(fn, x);
    };

    template<typename F>
    using derivative_of_t = decltype(nxx::deriv::derivative_of(std::declval<F>()));

} // namespace

// The results are expressions: Boost's type, holding its operands by reference (expression_storage in
// boost/multiprecision/detail/number_base.hpp), not T.
static_assert(mp::is_number_expression<std::invoke_result_t<ExpressionOfLocal<dec50> const &, dec50 const &>>::value);
static_assert(
    mp::is_number_expression<std::invoke_result_t<ExpressionOfParameter<bin50_et> const &, bin50_et const &>>::value);

// The rule on result types, for the two cases that name nxx::deriv's estimate (the rest is in tests/test_math.cpp):
// for a class type T, an Estimate<T> is another class type, rejected (write .value); for a built-in T, anything
// convertible to T, an Estimate<double> too.
static_assert(!nxx::detail::value_of<nxx::deriv::Estimate<dec50>, dec50>);
static_assert(nxx::detail::value_of<float, double> && nxx::detail::value_of<nxx::deriv::Estimate<double>, double>);

// derivative() rejects a fn returning an expression, for each type with expression templates, and accepts T, a
// built-in result and a reference to a member; a bare estimate is another class type, rejected.
static_assert(!differentiable<ExpressionOfLocal<dec50>, dec50> && !differentiable<ExpressionOfParameter<dec50>, dec50>);
static_assert(!differentiable<ExpressionOfLocal<bin50_et>, bin50_et>
              && !differentiable<ExpressionOfParameter<bin50_et>, bin50_et>);
static_assert(differentiable<ValueOfT<dec50>, dec50> && differentiable<ValueOfT<bin50_et>, bin50_et>);
static_assert(differentiable<BuiltIn<dec50, double>, dec50> && differentiable<Member<dec50>, dec50>);
static_assert(!differentiable<EstimateOf<bin50_et>, bin50_et> && !differentiable<Other<bin50, bin50_et>, bin50>);
// Without expression templates, x * x - 2 is a bin50, so the same fn is accepted.
static_assert(differentiable<ExpressionOfLocal<bin50>, bin50> && differentiable<ExpressionOfParameter<bin50>, bin50>);
// A built-in T keeps the old rule: a float, or a class that converts to double.
static_assert(differentiable<BuiltIn<double, float>, double> && differentiable<EstimateOf<double>, double>);
static_assert(differentiable<Other<double, nxx::deriv::Estimate<double>>, double>);

// derivative_of's callable: not invocable for an expression fn, so not a derivative for Newton either.
static_assert(!std::is_invocable_v<derivative_of_t<ExpressionOfLocal<dec50>> const &, dec50 const &>);
static_assert(std::is_invocable_v<derivative_of_t<ValueOfT<dec50>> const &, dec50 const &>);
