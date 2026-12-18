#include <numerixx/deriv.hpp>

#include "deriv_check.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <doctest/doctest.h>

#include <cmath>
#include <concepts>
#include <expected>
#include <format>
#include <limits>
#include <numbers>
#include <optional>
#include <type_traits>

namespace mp = boost::multiprecision;
namespace dv = nxx::deriv;

using bin50 = mp::cpp_bin_float_50;
using bin50_et = mp::number<mp::cpp_bin_float<50>, mp::et_on>;
using dec50 = mp::cpp_dec_float_50;

using deriv_check::failed;
using nxx::deriv::derivative;

namespace {

    constexpr auto square = [](double x) { return x * x; };
    constexpr auto cube = [](double x) { return x * x * x; };

    // |a - b| <= tol * |b|
    template<typename T>
    bool close(std::expected<dv::Estimate<T>, dv::Failure<T>> const &a, T const &b, T const &tol)
    {
        using std::abs;
        return a.has_value() && abs(T(a->value - b)) <= tol * abs(b);
    }

} // namespace

// The central difference is exact for quadratics, and has error h^2 for x^3: with steps that are powers of two the
// results are exact in binary floating point.
static_assert(derivative(square, 3.0, { .step = 0.5 }) == 6.0);
static_assert(derivative(cube, 2.0, { .step = 0.25 }) == 12.0 + 0.0625);
static_assert(nxx::math::abs(*derivative(cube, 2.0) - 12.0) < 1e-8);

// Failures are error values in constant expressions too: they are detected before the arithmetic that would produce
// an infinity or a NaN.
namespace {

    constexpr double dmax = std::numeric_limits<double>::max();
    constexpr auto half = [](double x) { return x / 2; };
    constexpr auto infinite = [](double) { return std::numeric_limits<double>::infinity(); };
    constexpr auto not_a_number = [](double) { return std::numeric_limits<double>::quiet_NaN(); };

} // namespace

// What the computation produced is non_finite; what is refused before fn is called is invalid_argument
// (docs/PHASE10.1_API.md, Behaviour A). Neither holds a best: failed() compares the whole Failure.
static_assert(failed(derivative(infinite, 1.0, { .step = 0.5 }), dv::error::non_finite)); // inf - inf is never formed
static_assert(failed(derivative(not_a_number, 1.0, { .step = 0.5 }), dv::error::non_finite));
// x + h == x - h == x: no division by zero.
static_assert(failed(derivative(cube, 1.0, { .step = 1e-300 }), dv::error::invalid_argument));
// The distance between x +- h would overflow.
static_assert(failed(derivative(half, 0.0, { .step = dmax }), dv::error::invalid_argument));
static_assert(failed(derivative(half, dmax, { .step = 1.0 }), dv::error::invalid_argument)); // x + h == x - h == max
// x - h would overflow.
static_assert(failed(derivative(half, -dmax * 0.9, { .step = dmax / 5 }), dv::error::invalid_argument));
static_assert(derivative(half, 0.0, { .step = dmax / 8 }) == 0.5); // large but representable steps still work

// Integer arguments are not real numbers.
template<typename X>
concept differentiable_at = requires(X x) { derivative(square, x); };
static_assert(differentiable_at<double> && !differentiable_at<int>);

// The contracts of deriv's detail helpers (docs/deriv/PHASE10.2_API.md, Step 2).
// - The integer-only functions call no fn and no operation of T, so they cannot throw and are noexcept (D-14, Q4).
//   Nothing else fails if a later edit drops one of them, so each is pinned here.
// - Three arithmetic helpers assert their documented preconditions (B9). An assert whose condition holds must still
//   be a constant expression on every toolchain, so each is called in a static_assert with its condition holding;
//   the expected values are exact in double:
//   saturating_quotient(1, 2) = 1 / 2 = 0.5 (a >= 0, b > 0);
//   product_fits(2, 3) is true, since 2 * 3 = 6 is far below max (b >= 1);
//   divide_by_powers<2, false>(8, 2, 2) = 8 / (dh h) = 8 / (2 * 2) = 2 (dh > 0; dh and h are not on opposite
//   sides of 1, so it divides by dh first: 8 / 2 = 4, then by h: 4 / 2 = 2).
static_assert(noexcept(nxx::deriv::detail::name(dv::error::non_finite)));
static_assert(noexcept(nxx::deriv::detail::valid_central(2)));
static_assert(noexcept(nxx::deriv::detail::valid_one_sided(1)));
static_assert(noexcept(nxx::deriv::detail::holds_integers<double>(1)));
static_assert(noexcept(nxx::deriv::detail::coarse<double>()));
static_assert(noexcept(nxx::deriv::detail::factorial(4)));
static_assert(noexcept(nxx::deriv::detail::largest_node(nxx::deriv::detail::Table<3>{})));
static_assert(noexcept(nxx::deriv::detail::reach(nxx::deriv::detail::Table<3>{})));
static_assert(nxx::deriv::detail::saturating_quotient(1.0, 2.0) == 0.5);
static_assert(nxx::deriv::detail::product_fits(2.0, 3.0));
static_assert(nxx::deriv::detail::divide_by_powers<2, false>(8.0, 2.0, 2.0) == 2.0);

TEST_CASE("deriv: the asserted helpers at run time, with their preconditions holding")
{
    // The run-time twins of the three static_asserts above, with the same values: in a Debug build the asserts run
    // here as calls, not in constant evaluation.
    CHECK(nxx::deriv::detail::saturating_quotient(1.0, 2.0) == 0.5);
    CHECK(nxx::deriv::detail::product_fits(2.0, 3.0));
    CHECK(nxx::deriv::detail::divide_by_powers<2, false>(8.0, 2.0, 2.0) == 2.0);
}

TEST_CASE("deriv: central difference with the default step")
{
    // h = eps^(1/3) * max(|x|, 1): truncation (h^2 / 6 * f''') and rounding (eps * f / h) errors are both about
    // eps^(2/3), 4e-11 for double, when f varies on the scale of max(|x|, 1).
    auto const exp = [](double x) { return std::exp(x); };
    auto const sin = [](double x) { return std::sin(x); };
    CHECK(close(derivative(exp, 1.0), std::exp(1.0), 1e-9));
    CHECK(close(derivative(sin, 0.5), std::cos(0.5), 1e-9));
    CHECK(close(derivative(cube, 1e6), 3e12, 1e-9)); // the step is relative for large |x|

    // exp varies faster than the scale |x| = 20: h = 1.2e-4 and the relative error is h^2 / 6 = 2.4e-9.
    CHECK(close(derivative(exp, -20.0), std::exp(-20.0), 5e-9));

    // For |x| < 1 the step is absolute, and so is the accuracy: the error of x^3 is h^2 = 3.7e-11 at any small x.
    double const h = nxx::math::root_epsilon<3, double>();
    CHECK(close(derivative(cube, 1e-6), 3e-12 + h * h, 1e-9));
    CHECK(close(derivative(cube, 0.0), h * h, 1e-9));
}

TEST_CASE("deriv: float")
{
    auto const sin = [](float x) { return std::sin(x); };
    CHECK(close(derivative(sin, 0.5f), std::cos(0.5f), 1e-3f));
}

TEST_CASE("deriv: multiprecision types")
{
    // eps^(2/3) is about 1e-33 for 50 decimal digits.
    auto const exp_bin = [](bin50 const &x) { return mp::exp(x); };
    CHECK(close(derivative(exp_bin, bin50(1)), bin50(mp::exp(bin50(1))), bin50("1e-30")));

    auto const exp_et = [](bin50_et const &x) { return bin50_et(mp::exp(x)); };
    CHECK(close(derivative(exp_et, bin50_et(1)), bin50_et(mp::exp(bin50_et(1))), bin50_et("1e-30")));

    auto const exp_dec = [](dec50 const &x) { return dec50(mp::exp(x)); };
    CHECK(close(derivative(exp_dec, dec50(1)), dec50(mp::exp(dec50(1))), dec50("1e-30")));

    // The step converts to the argument's type.
    auto const square_bin = [](bin50 const &x) { return bin50(x * x); };
    CHECK(derivative(square_bin, bin50(3), { .step = 0.5 }) == bin50(6));
}

TEST_CASE("deriv: fn is called twice")
{
    int calls = 0;
    auto fn = [&calls](double x) {
        ++calls;
        return x;
    };
    CHECK(derivative(fn, 1.0) == 1.0);
    CHECK(calls == 2);
}

TEST_CASE("deriv: a non-finite estimate is an error")
{
    auto const log = [](double x) { return std::log(x); }; // NaN to the left of 0
    CHECK(failed(derivative(log, 0.0), dv::error::non_finite));

    auto const inf = [](double) { return std::numeric_limits<double>::infinity(); };
    CHECK(failed(derivative(inf, 1.0), dv::error::non_finite));

    auto const huge = [](double x) {
        return x < 0.0 ? -std::numeric_limits<double>::max() : std::numeric_limits<double>::max();
    };
    CHECK(failed(derivative(huge, 0.0, { .step = 0.5 }), dv::error::non_finite)); // the difference overflows

    // Before the fix, the distance between the points overflowed to infinity and the result was a successful 0.
    CHECK(failed(derivative(half, 0.0, { .step = dmax }), dv::error::invalid_argument));

    // fn is not called at a point that would overflow, nor when h is below the resolution of x.
    int calls = 0;
    auto const counted = [&calls](double x) {
        ++calls;
        return x;
    };
    CHECK(failed(derivative(counted, dmax, { .step = 1.0 }), dv::error::invalid_argument));
    CHECK(failed(derivative(counted, 1.0, { .step = 1e-300 }), dv::error::invalid_argument));
    CHECK(calls == 0);
}


// default_step<M, N>(x) is the step derivative<M, N>(fn, x) uses (U-12). Closed forms: eps^(1/(P+N)) max(|x|, 1) for a
// stencil, max(|x|, 1) / 32 (f') or / 4 (f'' to f'''') for Ridders' initial step.
using nxx::deriv::default_step;

static_assert(default_step(0.5) == nxx::math::root_epsilon<3, double>());
static_assert(default_step<nxx::deriv::Central<4>, 2>(-3.0) == nxx::math::root_epsilon<6, double>() * 3.0);
static_assert(default_step<nxx::deriv::Ridders>(1000.0) == 31.25);
static_assert(default_step<nxx::deriv::Ridders, nxx::deriv::order::second>(-8.0) == 2.0);
static_assert(default_step<nxx::deriv::ForwardRidders, 4>(-8.0) == 0.25); // max(|x|, 1) / 32 for every order
static_assert(default_step<nxx::deriv::BackwardRidders>(0.5) == 1.0 / 32);

namespace {

    // A smooth function of + - * / only, so that it works for every real type and in constant expressions.
    template<typename T>
    constexpr T smooth(T const &t)
    { return T(T(t * t * t + T(2)) / T(t * t + T(1))); }

    // The call without options and the call with default_step's step in the options give the same result, value and
    // estimate: an empty step is default_step<M, N>(x) (D-10).
    template<typename M, int N, typename T>
    constexpr bool agrees(T const &x)
    {
        auto const fn = [](T const &t) { return smooth(t); };
        return derivative<M, N>(fn, x) == derivative<M, N>(fn, x, { .step = default_step<M, N>(x) });
    }

    template<typename M, int Last, typename T>
    constexpr bool agrees_up_to(T const &x)
    {
        if constexpr (Last == 1) return agrees<M, 1>(x);
        else return agrees<M, Last>(x) && agrees_up_to<M, Last - 1>(x);
    }

    // Eight methods, orders 1 to Last (4, or 1 for a type whose higher derivatives are deprecated as noisy).
    template<int Last, typename T>
    constexpr bool agrees_for_methods(T const &x)
    {
        using namespace nxx::deriv;
        return agrees_up_to<Central<2>, Last>(x) && agrees_up_to<Central<10>, Last>(x)
               && agrees_up_to<Forward<1>, Last>(x) && agrees_up_to<Forward<6>, Last>(x)
               && agrees_up_to<Backward<3>, Last>(x) && agrees_up_to<Ridders, Last>(x)
               && agrees_up_to<ForwardRidders, Last>(x) && agrees_up_to<BackwardRidders, Last>(x);
    }


    // |x| below 1, a negative x and a large x, where the scale max(|x|, 1) differs. One assertion per method: MSVC
    // limits a constant evaluation to about a million steps (/constexpr:steps), which all eight methods together
    // exceed.
    template<typename M>
    constexpr bool agrees_at_three_points()
    { return agrees_up_to<M, 4>(0.5) && agrees_up_to<M, 4>(-3.0) && agrees_up_to<M, 4>(1000.0); }

} // namespace

static_assert(agrees_at_three_points<nxx::deriv::Central<2>>());
static_assert(agrees_at_three_points<nxx::deriv::Central<10>>());
static_assert(agrees_at_three_points<nxx::deriv::Forward<1>>());
static_assert(agrees_at_three_points<nxx::deriv::Forward<6>>());
static_assert(agrees_at_three_points<nxx::deriv::Backward<3>>());
static_assert(agrees_at_three_points<nxx::deriv::Ridders>());
static_assert(agrees_at_three_points<nxx::deriv::ForwardRidders>());
static_assert(agrees_at_three_points<nxx::deriv::BackwardRidders>());

// The claim of the example in default_step's comment (deriv.hpp): it is what derivative(fn, x) uses.
TEST_CASE("deriv: default_step is the step of the default-step call")
{
    CHECK(default_step(0.5) == nxx::math::root_epsilon<3, double>());
    CHECK(default_step<nxx::deriv::Ridders>(1000.0) == 31.25);
    CHECK(agrees_for_methods<4>(0.5));
    CHECK(agrees_for_methods<4>(-3.0));
    CHECK(agrees_for_methods<4>(1000.0));
    CHECK(agrees_for_methods<1>(0.5f));
    CHECK(agrees_for_methods<1>(-3.0f));
    CHECK(agrees_for_methods<4>(bin50(0.5)));
    CHECK(agrees_for_methods<4>(bin50(-3)));
    CHECK(agrees_for_methods<4>(bin50_et(1000)));
}


// A step that is not positive and finite is an error value, before fn is called, in constant expressions and at run
// time alike (U-6): zero, -0.0, a negative step, NaN and both infinities, for the two-node and multi-node rules, the
// one-sided rules, and the extrapolation methods, including the paths that evaluate fn(x) first.
namespace {

    constexpr double inf_step = std::numeric_limits<double>::infinity();
    constexpr double nan_step = std::numeric_limits<double>::quiet_NaN();

    template<typename M, int N, typename F>
    constexpr bool rejects_bad_steps(F const &fn)
    {
        auto const rejected = [&fn](double h) {
            return failed(derivative<M, N>(fn, 1.0, { .step = h }), dv::error::invalid_argument);
        };
        return rejected(0.0) && rejected(-0.0) && rejected(-0.25) && rejected(nan_step) && rejected(inf_step)
               && rejected(-inf_step);
    }

} // namespace

static_assert(rejects_bad_steps<nxx::deriv::Central<2>, 1>(cube) && rejects_bad_steps<nxx::deriv::Central<2>, 2>(cube));
static_assert(rejects_bad_steps<nxx::deriv::Central<4>, 1>(cube) && rejects_bad_steps<nxx::deriv::Forward<1>, 1>(cube));
static_assert(rejects_bad_steps<nxx::deriv::Backward<1>, 1>(cube) && rejects_bad_steps<nxx::deriv::Ridders, 1>(cube));
static_assert(rejects_bad_steps<nxx::deriv::Ridders, 2>(cube));
static_assert(
    rejects_bad_steps<nxx::deriv::ForwardRidders, 1>(cube) && rejects_bad_steps<nxx::deriv::BackwardRidders, 3>(cube));

// default_step agrees with the default-step call at a non-finite x too: an infinite x gives an infinite step, and both
// calls return invalid_argument. (A NaN x gives a NaN step, which Clang does not compute in a constant expression:
// below.)
static_assert(failed(derivative(cube, inf_step), dv::error::invalid_argument));
static_assert(derivative(cube, inf_step) == derivative(cube, inf_step, { .step = default_step(inf_step) }));
static_assert(
    derivative<nxx::deriv::Ridders>(cube, -inf_step)
    == derivative<nxx::deriv::Ridders>(cube, -inf_step, { .step = default_step<nxx::deriv::Ridders>(-inf_step) }));

TEST_CASE("deriv: a step that is not positive and finite is an error, and fn is not called")
{
    int calls = 0;
    auto const counted = [&calls](double x) {
        ++calls;
        return x * x * x;
    };
    CHECK(rejects_bad_steps<nxx::deriv::Central<2>, 1>(counted));
    CHECK(rejects_bad_steps<nxx::deriv::Central<2>, 2>(counted));
    CHECK(rejects_bad_steps<nxx::deriv::Central<4>, 1>(counted));
    CHECK(rejects_bad_steps<nxx::deriv::Forward<1>, 1>(counted));
    CHECK(rejects_bad_steps<nxx::deriv::Backward<1>, 1>(counted));
    CHECK(rejects_bad_steps<nxx::deriv::Ridders, 1>(counted));
    CHECK(rejects_bad_steps<nxx::deriv::Ridders, 2>(counted));
    CHECK(rejects_bad_steps<nxx::deriv::ForwardRidders, 1>(counted));
    CHECK(rejects_bad_steps<nxx::deriv::BackwardRidders, 2>(counted));
    CHECK(calls == 0);

    // default_step at a NaN x: a NaN step, and invalid_argument from both calls.
    CHECK(failed(derivative(cube, nan_step), dv::error::invalid_argument));
    CHECK(derivative(cube, nan_step) == derivative(cube, nan_step, { .step = default_step(nan_step) }));
    CHECK(derivative<nxx::deriv::Ridders, 2>(cube, nan_step)
          == derivative<nxx::deriv::Ridders, 2>(cube, nan_step,
                                                { .step = default_step<nxx::deriv::Ridders, 2>(nan_step) }));
}


// derivative() returns its module's Failure as the error type, for every method and for the default step (D-01).
static_assert(std::same_as<decltype(derivative(cube, 1.0)), std::expected<dv::Estimate<double>, dv::Failure<double>>>);
static_assert(std::same_as<decltype(derivative(cube, 1.0, { .step = 0.5 })),
                           std::expected<dv::Estimate<double>, dv::Failure<double>>>);
static_assert(std::same_as<decltype(derivative<dv::Ridders, 2>(cube, 1.0)),
                           std::expected<dv::Estimate<double>, dv::Failure<double>>>);
static_assert(std::same_as<decltype(derivative<dv::Forward<2>>([](bin50 const &x) { return x; }, bin50(1))),
                           std::expected<dv::Estimate<bin50>, dv::Failure<bin50>>>);

// A Failure holds the reason and the best estimate, and compares both (D-02). A new one holds the first entry,
// non_finite, and no best.
namespace {
    constexpr dv::Estimate<double> reached{ .value = 2.0, .abs_error = 1.0 };
} // namespace
static_assert(std::is_aggregate_v<dv::Failure<double>>);
static_assert(dv::Failure<double>{} == dv::Failure<double>{ .reason = dv::error::non_finite, .best = std::nullopt });
static_assert(dv::Failure<double>{ .reason = dv::error::not_converged, .best = reached }
              == dv::Failure<double>{ .reason = dv::error::not_converged, .best = reached });
static_assert(dv::Failure<double>{ .reason = dv::error::not_converged, .best = reached }
              != dv::Failure<double>{ .reason = dv::error::non_finite, .best = reached }); // the reason is compared
static_assert(dv::Failure<double>{ .reason = dv::error::not_converged, .best = reached }
              != dv::Failure<double>{ .reason = dv::error::not_converged, .best = std::nullopt }); // and the best
static_assert(dv::Failure<double>{ .reason = dv::error::not_converged, .best = reached }
              != dv::Failure<double>{ .reason = dv::error::not_converged,
                                      .best = dv::Estimate<double>{ .value = 2.0, .abs_error = 0.5 } });

TEST_CASE("deriv: a Failure compares its reason and its best")
{
    using Failure = dv::Failure<bin50>;
    dv::Estimate<bin50> const best{ .value = bin50(2), .abs_error = bin50(1) };
    CHECK(Failure{} == Failure{ .reason = dv::error::non_finite, .best = std::nullopt });
    CHECK(Failure{ .reason = dv::error::not_converged, .best = best }
          == Failure{ .reason = dv::error::not_converged, .best = best });
    CHECK(Failure{ .reason = dv::error::not_converged, .best = best }
          != Failure{ .reason = dv::error::invalid_argument, .best = best });
    CHECK(Failure{ .reason = dv::error::not_converged, .best = best }
          != Failure{ .reason = dv::error::not_converged, .best = std::nullopt });
}

// error and Failure are formattable: the name of the enumerator, or of the Failure's reason, with the format
// specification of a string (U-11, D-05). The Failure's formatter does not need one for T: a multiprecision type has
// none.
static_assert(std::formattable<nxx::deriv::error, char>);
static_assert(std::formattable<dv::Failure<double>, char> && std::formattable<dv::Failure<bin50>, char>);
static_assert(std::formattable<dv::Failure<dec50>, char>);

// The outputs in the examples of the two formatters' comments (deriv.hpp): "no estimate: non_finite".
TEST_CASE("deriv: error and Failure format as the reason's name")
{
    CHECK(std::format("{}", dv::error::non_finite) == "non_finite");
    CHECK(std::format("{}", dv::error::not_converged) == "not_converged");
    CHECK(std::format("{}", dv::error::invalid_argument) == "invalid_argument");
    CHECK(std::format("[{:>12}]", dv::error::non_finite) == "[  non_finite]");

    // fn is infinite at both points: what the computation produced.
    auto const d = derivative(infinite, 1.0, { .step = 0.5 });
    REQUIRE(!d);
    CHECK(std::format("no estimate: {}", d.error()) == "no estimate: non_finite");
    CHECK(std::format("no estimate: {}", d.error().reason) == "no estimate: non_finite");
    // x is not finite: what was passed.
    auto const refused = derivative(cube, std::numeric_limits<double>::infinity());
    REQUIRE(!refused);
    CHECK(std::format("{}", refused.error()) == "invalid_argument");
    CHECK(std::format("[{:>18}]", refused.error()) == "[  invalid_argument]");
    CHECK(std::format("[{:<18}]", refused.error()) == "[invalid_argument  ]");
    // The best is not written, and T needs no formatter.
    dv::Failure<bin50> const stalled{ .reason = dv::error::not_converged,
                                      .best = dv::Estimate<bin50>{ .value = bin50(2), .abs_error = bin50(1) } };
    CHECK(std::format("{}", stalled) == "not_converged");
}

// The step as an option (docs/PHASE10.1_API.md, Step 4; D-10 to D-12). Options<T> is an aggregate with one member; an
// empty step is the method's default step, and two Options are equal when their steps are.
using nxx::deriv::Options;

static_assert(std::is_aggregate_v<Options<double>>);
static_assert(!Options<double>{}.step.has_value());
static_assert(Options<double>{} == Options<double>{});
static_assert(Options<double>{ .step = 0.5 } == Options<double>{ .step = 0.5 });
static_assert(Options<double>{} != Options<double>{ .step = 0.5 });
static_assert(Options<double>{ .step = 0.5 } != Options<double>{ .step = 0.25 });

// The closed forms of the first cases of this file, with the step in the options: the central difference is exact for
// a quadratic and h^2 above 3 x^2 for x^3, exactly in binary floating point for a step that is a power of two.
static_assert(derivative(square, 3.0, { .step = 0.5 }) == 6.0);
static_assert(derivative(cube, 2.0, { .step = 0.25 }) == 12.0 + 0.0625);
static_assert(derivative(cube, 2.0, Options<double>{ .step = 0.25 }) == 12.0 + 0.0625); // the type named
static_assert(derivative(cube, 2.0, Options<double>{}) == derivative(cube, 2.0));       // an empty step
// A refusal is the same with the step in the options: a step that is not positive, before fn is called.
static_assert(failed(derivative(deriv_check::uncallable<double>, 1.0, { .step = 0.0 }), dv::error::invalid_argument));
static_assert(failed(derivative<dv::Ridders>(deriv_check::uncallable<double>, 1.0, { .step = -0.25 }),
                     dv::error::invalid_argument));
// The options are no part of the return type, and T comes from x alone: the step converts to it.
static_assert(std::same_as<decltype(derivative(cube, 1.0, { .step = 0.5 })),
                           std::expected<dv::Estimate<double>, dv::Failure<double>>>);
static_assert(std::same_as<decltype(derivative(cube, 1.0F, { .step = 0.5F })),
                           std::expected<dv::Estimate<float>, dv::Failure<float>>>);
static_assert(
    std::same_as<decltype(derivative<dv::Ridders>([](bin50 const &x) { return x; }, bin50(1), { .step = 0.5 })),
                 std::expected<dv::Estimate<bin50>, dv::Failure<bin50>>>);

namespace {

    // exp in T, returning T and not an expression.
    struct Exp
    {
        template<typename T>
        T operator()(T const &x) const
        {
            using std::exp;
            return T(exp(x));
        }
    };

    // What derivative(exp, 1, {.step = h}) must be for h = 1e-3, by Central<2> and by Ridders, against e, the closed
    // form (std::exp or Boost's exp at 1 in T).
    // - Central<2>: the difference is e sinh(h) / h = e (1 + h^2 / 6 + ...), which is 1.67e-7 e above e. Each value of
    //   exp is within eps of the exact one, relatively (the function's last unit and the rounding of the point), so
    //   the difference of the two is within 2 eps e, and its quotient by 2h within eps e / h. The tolerance, relative
    //   to e, is 2e-7 + 4 eps / h: 4.8e-4 in float, where the rounding decides, and 2e-7 in every other type.
    // - Ridders, with h as the initial step: the actual error within 6 times the estimate, the rule of
    //   test_ridders.cpp.
    template<typename T>
    bool close_to_e(std::expected<dv::Estimate<T>, dv::Failure<T>> const &central,
                    std::expected<dv::Estimate<T>, dv::Failure<T>> const &ridders)
    {
        using std::abs;
        T const e = Exp{}(T(1));
        T const eps = std::numeric_limits<T>::epsilon();
        T const tol = T(T(2e-7) + T(4) * eps / T(1e-3));
        return central.has_value() && abs(T(central->value - e)) <= T(tol * e) && ridders.has_value()
               && ridders->abs_error.has_value() && abs(T(ridders->value - e)) <= T(T(6) * *ridders->abs_error);
    }

    // A double literal as the step, at an x of type T: it converts to T, since the options are a non-deduced context.
    template<typename T>
    bool literal_step_on_exp()
    {
        Exp const fn;
        return close_to_e<T>(derivative(fn, T(1), { .step = 1e-3 }),
                             derivative<dv::Ridders>(fn, T(1), { .step = 1e-3 }));
    }

} // namespace

TEST_CASE("deriv: the step as an option")
{
    CHECK(derivative(square, 3.0, { .step = 0.5 }) == 6.0);
    CHECK(derivative(cube, 2.0, { .step = 0.25 }) == 12.0 + 0.0625);
    CHECK(derivative(cube, 2.0, Options<double>{ .step = 0.25 }) == 12.0 + 0.0625);
    CHECK(derivative(cube, 2.0, Options<double>{}) == derivative(cube, 2.0));

    CHECK(Options<bin50>{} == Options<bin50>{});
    CHECK(Options<bin50>{ .step = bin50(1) / 3 } == Options<bin50>{ .step = bin50(1) / 3 });
    CHECK(Options<bin50>{} != Options<bin50>{ .step = bin50(1) / 3 });
    CHECK(Options<dec50>{ .step = dec50(1) / 3 } != Options<dec50>{ .step = dec50(1) / 4 });

    // A double literal converts to the type of x. In float the step is given as a float: a double literal would
    // narrow inside std::optional, which MSVC reports (docs/PHASE10.1_API.md, Public API, deriv.hpp).
    Exp const exp;
    CHECK(close_to_e<float>(derivative(exp, 1.0F, { .step = 1e-3F }),
                            derivative<dv::Ridders>(exp, 1.0F, { .step = 1e-3F })));
    CHECK(literal_step_on_exp<double>());
    CHECK(literal_step_on_exp<long double>());
    CHECK(literal_step_on_exp<bin50>());
    CHECK(literal_step_on_exp<bin50_et>());
    CHECK(literal_step_on_exp<dec50>());

    // The central difference of a quadratic is exact in a multiprecision type too, with a double step.
    auto const square_bin = [](bin50 const &x) { return bin50(x * x); };
    CHECK(derivative(square_bin, bin50(3), { .step = 0.5 }) == bin50(6));
}

// The step is no longer the third argument (D-13): a call with a real number there does not compile, whatever the
// number's type. The check is a concept, since a requires-expression outside a template is ill-formed rather than
// false, and it holds a plain call: MSVC's concepts misreport a braced list inside a requires-expression. The same
// concept accepts the options, so it does test the third argument.
namespace {

    template<typename X>
    constexpr X same(X const &t) { return t; }

} // namespace

template<typename M, int N, typename X, typename Third>
concept third_argument = requires(X x, Third third) { derivative<M, N>(same<X>, x, third); };

static_assert(!third_argument<dv::Central<2>, 1, double, double>);
static_assert(!third_argument<dv::Central<2>, 1, double, float>);
static_assert(!third_argument<dv::Central<2>, 1, double, int>);
static_assert(!third_argument<dv::Central<2>, 1, float, float>);
static_assert(!third_argument<dv::Forward<2>, 2, double, double>);
static_assert(!third_argument<dv::Ridders, 1, long double, long double>);
static_assert(!third_argument<dv::BackwardRidders, 4, double, double>);
static_assert(!third_argument<dv::Central<2>, 1, bin50, bin50> && !third_argument<dv::Ridders, 1, bin50, double>);
static_assert(!third_argument<dv::Central<2>, 1, dec50, dec50>);
static_assert(third_argument<dv::Central<2>, 1, double, Options<double>>);
static_assert(third_argument<dv::Ridders, 2, double, Options<double>>);
static_assert(third_argument<dv::Ridders, 1, bin50, Options<bin50>>);
// The options of another type are not the options of x: Options<float> does not convert to Options<double>.
static_assert(!third_argument<dv::Central<2>, 1, double, Options<float>>);

// An explicit empty list as the third argument is the empty options, the default step: the same result as the call
// with two arguments, value and estimate. In constant evaluation on x^3, whose central difference at 2 is exact up
// to the h^2 the default step adds, so the two calls are compared with each other.
static_assert(derivative(cube, 2.0, {}) == derivative(cube, 2.0));
static_assert(derivative(cube, 2.0, {}).has_value());
static_assert(derivative<dv::Ridders>(cube, 2.0, {}) == derivative<dv::Ridders>(cube, 2.0));
static_assert(derivative<dv::Ridders>(cube, 2.0, {}).has_value());

TEST_CASE("deriv: an explicit empty list is the default step")
{
    // exp at 1 in double against e, the closed form (std::numbers::e).
    // - Central<2> with its default step h = eps^(1/3) = 6.1e-6: the difference is e (1 + h^2 / 6 + ...), 6.1e-12 e
    //   above e. Each value of exp is within eps of the exact one, relatively (the function's last unit and the
    //   rounding of the point), so the quotient by 2h is within eps e / h = 3.7e-11 e. Together 4.3e-11: 1e-10.
    // - Ridders: within 6 times its estimate, the rule of test_ridders.cpp.
    Exp const exp;
    double const e = std::numbers::e;
    auto const central = derivative(exp, 1.0, {});
    CHECK(central == derivative(exp, 1.0));
    CHECK(close(central, e, 1e-10));
    auto const ridders = derivative<dv::Ridders>(exp, 1.0, {});
    CHECK(ridders == derivative<dv::Ridders>(exp, 1.0));
    REQUIRE(ridders.has_value());
    REQUIRE(ridders->abs_error.has_value());
    CHECK(std::abs(ridders->value - e) <= 6 * *ridders->abs_error);
}
