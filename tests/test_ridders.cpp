// Ridders' extrapolation (derivative<Ridders>) and the Estimate type every method returns.
//
// Accuracy bounds (docs/deriv/PHASE3_API.md, "Tests"): the actual error must be within 6 times the estimate (the Python
// prototype's worst over 5,400 random cases was 3.6) and within 4 times the prototype's actual error for the same case
// (4 eps where that was 0); the estimate within twice the prototype's; the evaluations at most the prototype's plus 4
// (libm implementations round fn's values differently, which can move a stall by a level). The prototype is an
// independent implementation; its values are in the table of docs/deriv/PHASE3_API.md. For the multiprecision types,
// which the prototype does not model, the estimate is bounded by twice its value in the first C++ run.

#include <numerixx/deriv.hpp>

#include "deriv_check.hpp"
#include "silence.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <doctest/doctest.h>

#include <bit>
#include <cmath>
#include <concepts>
#include <cstdint>
#include <expected>
#include <limits>
#include <random>
#include <numbers>
#include <optional>
#include <type_traits>

namespace mp = boost::multiprecision;
namespace dv = nxx::deriv;

using bin50 = mp::cpp_bin_float_50;
using bin50_et = mp::number<mp::cpp_bin_float<50>, mp::et_on>;
using dec50 = mp::cpp_dec_float_50;

using deriv_check::failed;
using nxx::deriv::Central;
using nxx::deriv::derivative;
using nxx::deriv::Estimate;
using nxx::deriv::Ridders;

namespace {

    constexpr auto square = [](auto x) { return x * x; };
    constexpr auto cube = [](auto x) { return x * x * x; };
    constexpr auto identity = [](double x) { return x; };
    constexpr auto huge = [](double) { return 1e300; };
    constexpr auto not_a_number = [](double) { return std::numeric_limits<double>::quiet_NaN(); };
    constexpr double dmax = std::numeric_limits<double>::max();
    constexpr double qnan = std::numeric_limits<double>::quiet_NaN();
    constexpr double dinf = std::numeric_limits<double>::infinity();

    // Ridders' rounding floor at step h, by its definition: (eps |f(x - h)| + eps |f(x + h)|) / ((x + h) - (x - h)).
    template<typename T, typename F>
    constexpr T floor_at(F f, T x, T h)
    {
        T const eps = std::numeric_limits<T>::epsilon();
        T const lo = x - h;
        T const hi = x + h;
        return (eps * nxx::math::abs(T(f(lo))) + eps * nxx::math::abs(T(f(hi)))) / (hi - lo);
    }

    // The prototype's values for a case, relative to |f'|, and its number of evaluations.
    struct Reference
    {
        double error;
        double estimate;
        int evaluations;
    };

    // fn wrapped to count its calls.
    template<typename F>
    struct Counted
    {
        F fn;
        int *calls = nullptr;
        template<typename T>
        constexpr auto operator()(T const &x) const
        {
            ++*calls;
            return fn(x);
        }
    };

    // The accuracy check of the header comment, for double and float.
    template<typename T, typename F>
    bool accurate(F fn, T x, T exact, Reference ref)
    {
        int calls = 0;
        auto const r = derivative<Ridders>(Counted{ fn, &calls }, x);
        if (!r || !r->abs_error) return false;
        T const eps = std::numeric_limits<T>::epsilon();
        T const actual = std::abs(r->value - exact);
        T const error_bound = ref.error > 0 ? T(4) * T(ref.error) * std::abs(exact) : T(4) * eps * std::abs(exact);
        bool const ok = actual <= T(6) * *r->abs_error && actual <= error_bound
                        && *r->abs_error <= T(2) * T(ref.estimate) * std::abs(exact) && calls <= ref.evaluations + 4;
        if (!ok)
            MESSAGE("actual ", actual, ", estimate ", *r->abs_error, ", error bound ", error_bound, ", calls ", calls);
        return ok;
    }

    double some_function(double x) { return x + 1; }

    // f = (max h) (a t + b t^3) with t = (x - 1) / h, so f'(1) = a max, and the central difference at step s is
    // D(s) = max (a + b s^2 / h^2): every tableau entry is finite, but two of opposite sign can differ by more than
    // max. a = 0.9, b = -1.2: D(h) = -0.3 max and D(h/2) = 0.6 max extrapolate to A[1][1] = 0.9 max, which differs
    // from its parent D(h) by 1.2 max.
    constexpr double h_change = 0x1p-51;
    constexpr auto opposite_change = [](double x) {
        double const t = (x - 1.0) / h_change;
        return (dmax * h_change) * (0.9 * t - 1.2 * t * t * t);
    };
    // a = 0.5, b = -1.4: D(h) = -0.9 max and D(h/2) = 0.15 max differ by 1.05 max within the tableau update.
    constexpr double h_levels = 0x1p-20;
    constexpr auto opposite_levels = [](double x) {
        double const t = (x - 1.0) / h_levels;
        return (dmax * h_levels) * (0.5 * t - 1.4 * t * t * t);
    };
    constexpr double deps = std::numeric_limits<double>::epsilon();

    constexpr bool within(double a, double b, double tolerance) { return nxx::math::abs(a - b) <= tolerance; }

    // The Heaviside step with its jump at `at`: 0 below it, 1 from it on.
    template<typename T>
    struct Heaviside
    {
        T at;
        constexpr T operator()(T const &x) const { return x < at ? T(0) : T(1); }
    };

    // The outcome on the Heaviside step by its closed form (the comment at its static_asserts below): not_converged,
    // with a best within 4 eps of 7/3 d, where d is the first level of the last tableau that gave a result (the
    // division by 3 and the sum round once each, and so does 7/3 d here), and an estimate of at least a quarter of
    // the value. That is the header's own expression: in radix 10 the quotient rounds, so four times the estimate
    // against the value can differ by an ulp.
    template<typename T>
    constexpr bool heaviside_best(std::expected<Estimate<T>, dv::Failure<T>> const &r, T const &d)
    {
        if (!deriv_check::unconverged(r)) return false;
        Estimate<T> const &best = *r.error().best;
        T const eps = std::numeric_limits<T>::epsilon();
        T const expected = T(T(7) * d / T(3));
        return nxx::math::abs(T(best.value - expected)) <= T(T(4) * eps * expected)
               && *best.abs_error >= T(nxx::math::abs(best.value) / T(4));
    }

    // derivative<Ridders> of the Heaviside step at its jump x, from the step h: that outcome, after `expected` calls
    // of fn.
    template<typename T>
    constexpr bool heaviside(T const &x, T const &h, T const &d, int expected)
    {
        int calls = 0;
        return heaviside_best(derivative<Ridders>(Counted{ Heaviside<T>{ x }, &calls }, x, { .step = h }), d)
               && calls == expected;
    }

    // The same from the default step.
    template<typename T>
    constexpr bool heaviside(T const &x, T const &d, int expected)
    {
        int calls = 0;
        return heaviside_best(derivative<Ridders>(Counted{ Heaviside<T>{ x }, &calls }, x), d) && calls == expected;
    }

    // The cases of the static_asserts below in the type T, with the steps at 1 in units of eps, the spacing of the
    // values above 1: 2^13 eps, 2^12 eps and 2 eps are 2^-39, 2^-40 and 2^-51 in double, and the levels 1 / (4 eps)
    // and 1 / (32 eps) are 2^50 and 2^47. At 0 every type has the closed form: the steps are 2^-5 ... 2^-36, and a
    // decimal type's rounding of 1 / (2 h) is far below the 4 eps of the bound. At 1 only a binary type has it: the
    // step eps / 2 is at the resolution of 1 because 1 + eps / 2 rounds to 1, which a decimal type's guard digits
    // do not promise.
    template<typename T>
    constexpr bool heaviside_in()
    {
        T const eps = std::numeric_limits<T>::epsilon();
        bool const at_0 = heaviside(T(0), T(0x1p32), 64);
        if (std::numeric_limits<T>::radix != 2) return at_0;
        T const near_resolution = T(T(1) / T(T(4) * eps));
        return at_0 && heaviside(T(1), T(T(8192) * eps), near_resolution, 28)
               && heaviside(T(1), T(T(4096) * eps), T(T(1) / T(T(32) * eps)), 26)
               && heaviside(T(1), T(T(2) * eps), near_resolution, 4);
    }

} // namespace

// Polynomials with dyadic x and h are exact at every level (binary types only: decimal division need not round
// correctly). For x^3 at 2 with h = 1/16, A[2][2] equals its parent A[1][1] = 12 exactly, so the tableau stops there
// with the rounding floor of level 2 (h = 1/64) as the estimate. For x^2, A[1][1] = A[0][0] = 4 at level 1 (h = 1/32).
static_assert(derivative<Ridders>(cube, 2.0, { .step = 1.0 / 16 })->value == 12.0);
static_assert(*derivative<Ridders>(cube, 2.0, { .step = 1.0 / 16 })->abs_error == floor_at(cube, 2.0, 1.0 / 64));
static_assert(derivative<Ridders>(square, 2.0, { .step = 1.0 / 16 })->value == 4.0);
static_assert(*derivative<Ridders>(square, 2.0, { .step = 1.0 / 16 })->abs_error == floor_at(square, 2.0, 1.0 / 32));
// float: x = 1/2 with h = 1/4 keeps every point and value exact in 24 bits.
static_assert(derivative<Ridders>(cube, 0.5f, { .step = 0.25f })->value == 0.75f);
static_assert(*derivative<Ridders>(cube, 0.5f, { .step = 0.25f })->abs_error == floor_at(cube, 0.5f, 1.0f / 16));

// Failures, also in constant expressions: invalid_argument for what is refused before fn is called, non_finite for
// what the computation produced (docs/PHASE10.1_API.md, Behaviour A); failed() checks that the best is empty.
static_assert(failed(derivative<Ridders>(identity, qnan), dv::error::invalid_argument));
static_assert(failed(derivative<Ridders>(identity, dinf), dv::error::invalid_argument));
static_assert(failed(derivative<Ridders>(identity, -dinf, { .step = 1.0 }), dv::error::invalid_argument));
static_assert(failed(derivative<Ridders>(not_a_number, 1.0), dv::error::non_finite)); // never finite: 32 failing levels
// A step that leaves no two consecutive levels is refused before fn is called (docs/PHASE10.1_API.md, Behaviour B).
// Every step fails the overflow check.
static_assert(failed(derivative<Ridders>(identity, dmax), dv::error::invalid_argument));
// h below the resolution of x at once.
static_assert(failed(derivative<Ridders>(identity, 1.0, { .step = 1e-300 }), dv::error::invalid_argument));
// The boundary, in double: with h = 2^-52 the first step passes (1 - 2^-52, 1 and 1 + 2^-52 differ) and the second,
// 2^-53, does not (1 + 2^-53 is a tie and rounds to 1), so one level is all the step allows. With h = 2^-51 the steps
// 2^-51 and 2^-52 both pass: for fn(x) = x both levels are exactly 1, and the tableau ends on their agreement.
static_assert(failed(derivative<Ridders>(identity, 1.0, { .step = 0x1p-52 }), dv::error::invalid_argument));
static_assert(derivative<Ridders>(identity, 1.0, { .step = 0x1p-51 }) == 1.0);
// The levels' budget, in double: a step too large for x (fits() fails) uses one of the 32 levels and gives none. At
// x = max - 2^993 a step h fits exactly when 2h <= 2^993 (max - 2h is exact for these powers of two, and h <= max / 4
// holds from 2^1021 down). From h = 2^1023 the steps 0 to 30 do not fit, and step 31, 2^992, is the
// last of the budget: one level, so the step is refused. From h = 2^1022 the steps 30 and 31 pass: two levels, both
// exactly 1 for fn(x) = x.
static_assert(failed(derivative<Ridders>(identity, dmax - 0x1p993, { .step = 0x1p1023 }), dv::error::invalid_argument));
static_assert(derivative<Ridders>(identity, dmax - 0x1p993, { .step = 0x1p1022 }) == 1.0);

// x that is not finite, and a step that is not positive and finite, are refused for every order, as invalid_argument
// with an empty best and before fn is called: these compile only because fn is not called
// (deriv_check::uncallable); the run-time twins below count the calls, in the six real types.
namespace {

    template<typename T, typename F>
    constexpr bool refuses_first(F const &fn)
    { return deriv_check::refuses_point_and_step<Ridders, 1, T>(fn); }

    template<typename T, typename F>
    constexpr bool refuses_above_first(F const &fn)
    {
        return deriv_check::refuses_point_and_step<Ridders, 2, T>(fn)
               && deriv_check::refuses_point_and_step<Ridders, 3, T>(fn)
               && deriv_check::refuses_point_and_step<Ridders, 4, T>(fn);
    }

    // float above f' selects the overload that warns, which a call inside a template cannot silence (silence.hpp):
    // its refusals are spelled out here, for each order from 2 to 4.
    NUMERIXX_SILENCE_BEGIN
    constexpr bool float_refusals_above_first(deriv_check::CountedIdentity<float> const &fn)
    {
        using deriv_check::refused;
        constexpr float nan = std::numeric_limits<float>::quiet_NaN();
        constexpr float infinite = std::numeric_limits<float>::infinity();
        return refused(derivative<Ridders, 2>(fn, nan))
               && refused(derivative<Ridders, 2>(fn, infinite, { .step = 0.25F }))
               && refused(derivative<Ridders, 2>(fn, 1.0F, { .step = 0.0F }))
               && refused(derivative<Ridders, 2>(fn, 1.0F, { .step = nan }))
               && refused(derivative<Ridders, 3>(fn, infinite))
               && refused(derivative<Ridders, 3>(fn, nan, { .step = 0.25F }))
               && refused(derivative<Ridders, 3>(fn, 1.0F, { .step = -0.25F }))
               && refused(derivative<Ridders, 3>(fn, 1.0F, { .step = infinite }))
               && refused(derivative<Ridders, 4>(fn, -infinite))
               && refused(derivative<Ridders, 4>(fn, nan, { .step = 0.25F }))
               && refused(derivative<Ridders, 4>(fn, 1.0F, { .step = -0.0F }))
               && refused(derivative<Ridders, 4>(fn, 1.0F, { .step = -infinite }));
    }
    NUMERIXX_SILENCE_END

} // namespace
static_assert(refuses_first<float>(deriv_check::uncallable<float>));
static_assert(refuses_first<double>(deriv_check::uncallable<double>));
static_assert(refuses_first<long double>(deriv_check::uncallable<long double>));
static_assert(refuses_above_first<double>(deriv_check::uncallable<double>));
static_assert(refuses_above_first<long double>(deriv_check::uncallable<long double>));
static_assert(float_refusals_above_first(deriv_check::uncallable<float>));

// A step that leaves no two consecutive levels is refused the same way, for every order (deriv_check.hpp says why
// each of these steps leaves none): these compile only because fn is not called.
namespace {

    template<typename T, typename F>
    constexpr bool refuses_step_first(F const &fn)
    {
        return deriv_check::extrapolation_refuses_step<Ridders, 1, T>(fn)
               && (!std::numeric_limits<T>::is_iec559
                   || deriv_check::extrapolation_refuses_at_boundary<Ridders, 1, T>(fn, 1));
    }

    template<typename T, typename F>
    constexpr bool refuses_step_above_first(F const &fn)
    {
        bool const exact = std::numeric_limits<T>::is_iec559;
        return deriv_check::extrapolation_refuses_step<Ridders, 2, T>(fn)
               && deriv_check::extrapolation_refuses_step<Ridders, 3, T>(fn)
               && deriv_check::extrapolation_refuses_step<Ridders, 4, T>(fn)
               && (!exact || (deriv_check::extrapolation_refuses_at_boundary<Ridders, 2, T>(fn, 1)
                              && deriv_check::extrapolation_refuses_at_boundary<Ridders, 3, T>(fn, 1)
                              && deriv_check::extrapolation_refuses_at_boundary<Ridders, 4, T>(fn, 1)));
    }

    // float above f', spelled out as above: the step far below the resolution of 1, the boundary step, and x at the
    // largest value, for each order from 2 to 4.
    NUMERIXX_SILENCE_BEGIN
    constexpr bool float_step_refusals_above_first(deriv_check::CountedIdentity<float> const &fn)
    {
        using deriv_check::refused;
        constexpr float smallest = std::numeric_limits<float>::min();
        constexpr float eps = std::numeric_limits<float>::epsilon();
        constexpr float largest = std::numeric_limits<float>::max();
        return refused(derivative<Ridders, 2>(fn, 1.0F, { .step = smallest }))
               && refused(derivative<Ridders, 2>(fn, 1.0F, { .step = eps }))
               && refused(derivative<Ridders, 2>(fn, largest))
               && refused(derivative<Ridders, 3>(fn, 1.0F, { .step = smallest }))
               && refused(derivative<Ridders, 3>(fn, 1.0F, { .step = eps }))
               && refused(derivative<Ridders, 3>(fn, largest))
               && refused(derivative<Ridders, 4>(fn, 1.0F, { .step = smallest }))
               && refused(derivative<Ridders, 4>(fn, 1.0F, { .step = eps }))
               && refused(derivative<Ridders, 4>(fn, largest));
    }
    NUMERIXX_SILENCE_END

} // namespace
static_assert(refuses_step_first<float>(deriv_check::uncallable<float>));
static_assert(refuses_step_first<double>(deriv_check::uncallable<double>));
static_assert(refuses_step_first<long double>(deriv_check::uncallable<long double>));
static_assert(refuses_step_above_first<double>(deriv_check::uncallable<double>));
static_assert(refuses_step_above_first<long double>(deriv_check::uncallable<long double>));
static_assert(float_step_refusals_above_first(deriv_check::uncallable<float>));

// Regression: the rounding floor of a large fn over a tiny step, eps 2e300 / 2e-300, overflows; it saturates at max,
// and is computed for Ridders only, so the stencil result is a constant expression again.
static_assert(derivative(huge, 0.0, { .step = 1e-300 }) == 0.0);
static_assert(derivative<Ridders>(huge, 0.0, { .step = 1e-300 })
              == Estimate<double>{ .value = 0.0, .abs_error = dmax });

// Regression: finite tableau entries of opposite sign near max differ by more than max. The change from the parent
// and the disagreement overflowed to an infinite estimate (a compile error here), and the tableau update overflowed
// (a compile error here, a restart at run time). Now the change saturates at max, like the floor: the result is
// untrusted, and its tableau ended at the resolution of x (h_change is 2 ulp of 1), so no smaller step can do
// better: not_converged, with that result in best (docs/PHASE10.1_API.md, Behaviour B and Q12). Its value is 0.9 max
// to within the rounding of fn's few operations, a few eps relative, so 4 eps.
static_assert(deriv_check::unconverged(derivative<Ridders>(opposite_change, 1.0, { .step = h_change })));
static_assert(derivative<Ridders>(opposite_change, 1.0, { .step = h_change }).error().best->abs_error == dmax);
static_assert(within(derivative<Ridders>(opposite_change, 1.0, { .step = h_change }).error().best->value, 0.9 * dmax,
                     4 * deps * dmax));
// The tableau update that would exceed max counts as a non-finite level, so the tableau restarts below it at h/4,
// where the cubic is exact up to rounding: the estimate covers the actual error and is near the rounding floor, about
// eps relative to max / 2.
static_assert(within(derivative<Ridders>(opposite_levels, 1.0, { .step = h_levels })->value,
    dmax / 2,
    *derivative<Ridders>(opposite_levels, 1.0, { .step = h_levels })->abs_error));
static_assert(*derivative<Ridders>(opposite_levels, 1.0, { .step = h_levels })->abs_error <= 4 * deps * (dmax / 2));

// A result that fails the trust test is not_converged, with that result in best (docs/PHASE10.1_API.md, Behaviour B
// and Q12), on the Heaviside step, whose tableau has a closed form. With the jump at x and h a power of two, the
// level at the step h is D = 1 / (2 h) exactly, so each level is twice the one before. The first extrapolated entry
// of a tableau whose first level is d is 2 d + (2 d - d) / 3 = 7/3 d, and it changed by 4/3 d from its parent. Every
// later entry changes by more (2.4 d or more), so that entry stays the best one, the tableau stalls at its fourth
// level, and its result is untrusted: the estimate is above a quarter of the value, and far above the rounding
// floor, which is eps times a level. So every tableau of four levels is followed by another, below its steps.
// - At 1 from h = 2^-39: the steps 2^-39 ... 2^-52 are 14 levels of 2 points, 28 calls, and 2^-53 is at the
//   resolution of 1 (1 + 2^-53 rounds to 1). Three tableaux of four levels, then one of two, from 2^-51: its first
//   level is 2^50, and it ends at the resolution of x.
// - At 1 from h = 2^-40: 13 levels, 26 calls. Three tableaux of four levels, then a single level at 2^-52, which
//   gives no result: best is the third tableau's, from 2^-48, whose first level is 2^47. The levels ran out here
//   and the tableau ended at the resolution of x there: the same outcome (Q12).
// - At 1 from h = 2^-51: the one tableau of two levels, 4 calls, first level 2^50.
// - At 0 from the default step, 1/32: no resolution is met, so the 32 levels of the budget are 8 tableaux of four,
//   64 calls; the last starts at level 28, h = 2^-33, whose level is 2^32.
static_assert(heaviside(1.0, 0x1p-39, 0x1p50, 28));
static_assert(heaviside(1.0, 0x1p-40, 0x1p47, 26));
static_assert(heaviside(1.0, 0x1p-51, 0x1p50, 4));
static_assert(heaviside(0.0, 0x1p32, 64));
static_assert(heaviside_in<float>() && heaviside_in<double>() && heaviside_in<long double>());

// A tableau that ends because the levels' budget is spent, with a result (docs/deriv/PHASE10.2_API.md, Tests, "A new
// case"; Fact 2). No other case reaches this path with a result: the other budget cases end with exact agreement, a
// stall or a non-finite level at the budget's last level. fn is finite only within 1.5 * 2^-35 of 1, NaN elsewhere.
// From the default step at 1, 2^-5, the levels 0 to 29 (h = 2^-5 to 2^-34) each reach a NaN, so 30 tableaux of one
// level are discarded, two calls each; the levels 30 and 31 (h = 2^-35 and 2^-36) form one tableau, whose scan
// stores a best entry at its second level, and the budget of 32 levels is then spent, so the tableau ends there and
// its trust test runs: 64 calls in all.
// - On 1 / (1 + t + t^2), whose f'(1) is -1/3: a trusted result. The test distrusts a result whose estimate is at
//   least a quarter of its value, and the rounding error at h = 2^-36 is about eps / h, near 1e-5, far below 1/12. It
//   is within 6 times its estimate of -1/3, the existing tests' factor (this file's comment). The two levels differ
//   (the case's run-time twin checks it from fn alone), so the scan cannot end the tableau on exact agreement. The
//   document's 1 / (1 + t^2) does not serve: at 1 both of its levels are exactly -1/2, so its tableau ends on exact
//   agreement at the same level as the budget.
// - On the Heaviside step at 1: not_converged on the same path, with best 7/3 2^34, the first extrapolated entry of
//   a tableau whose first level is 1 / (2 2^-35) = 2^34 (heaviside_best, above).
namespace {
    // fn restricted to |t - 1| <= 1.5 * 2^-35, NaN elsewhere. t - 1 is exact near 1 (Sterbenz's lemma).
    template<typename F>
    struct NearOne
    {
        F fn;
        constexpr double operator()(double t) const
        {
            return nxx::math::abs(t - 1.0) <= 0x1.8p-35 ? fn(t) : qnan;
        }
    };

    constexpr auto rational = [](double t) { return 1.0 / (1.0 + t + t * t); };

    // The result on the rational and its count of calls: trusted, within 6 times its estimate of -1/3, after 64.
    constexpr bool budget_spent_trusted()
    {
        int calls = 0;
        auto const r = derivative<Ridders>(Counted{ .fn = NearOne{ rational }, .calls = &calls }, 1.0);
        return r.has_value() && nxx::math::abs(r->value + 1.0 / 3) <= 6 * *r->abs_error && calls == 64; // cppcheck-suppress knownConditionTrueFalse ; false positive: Counted, which derivative calls, changes calls
    }

    // The same path on the Heaviside step: not_converged, best 7/3 2^34, after 64 calls.
    constexpr bool budget_spent_untrusted()
    {
        int calls = 0;
        auto const r = derivative<Ridders>(Counted{ .fn = NearOne{ Heaviside<double>{ 1.0 } }, .calls = &calls }, 1.0);
        return heaviside_best(r, 0x1p34) && calls == 64; // cppcheck-suppress knownConditionTrueFalse ; false positive: Counted, which derivative calls, changes calls
    }
} // namespace
static_assert(budget_spent_trusted());
static_assert(budget_spent_untrusted());

// The uniform return type: stencils leave the error estimate empty, Ridders fills it in (the claim of the example in
// Estimate's comment, deriv.hpp).
static_assert(!derivative(cube, 2.0, { .step = 0.25 })->abs_error.has_value());
static_assert(!derivative<Central<4>>(cube, 2.0, { .step = 0.25 })->abs_error.has_value());
static_assert(derivative<Ridders>(cube, 2.0, { .step = 1.0 / 16 })->abs_error.has_value());

// Estimate: an aggregate, convertible to T, compared member by member. The cases of the conversion spike.
static_assert(std::is_aggregate_v<Estimate<double>>);
namespace {
    constexpr Estimate<double> one{ .value = 1.0, .abs_error = std::nullopt };
    constexpr double converted = *derivative(cube, 2.0, { .step = 0.25 });
    constexpr double twice(double x) { return 2 * x; }
} // namespace
static_assert(one == 1.0 && one + 1.0 == 2.0 && converted == 12.0625 && twice(one) == 2.0);
static_assert(derivative(cube, 2.0, { .step = 0.25 }) == 12.0625);
static_assert(*derivative<Ridders>(cube, 2.0, { .step = 1.0 / 16 }) == 12.0);
static_assert(derivative<Ridders>(cube, 2.0, { .step = 1.0 / 16 }).transform([](double d) { return d / 2; }) == 6.0);
static_assert(one != Estimate<double>{ .value = 1.0, .abs_error = 0.5 }); // the error is compared too

TEST_CASE("ridders: polynomials, the uniform type and the conversion at run time")
{
    // The compile-time cases above.
    CHECK(derivative<Ridders>(cube, 2.0, { .step = 1.0 / 16 })->value == 12.0);
    CHECK(*derivative<Ridders>(cube, 2.0, { .step = 1.0 / 16 })->abs_error == floor_at(cube, 2.0, 1.0 / 64));
    CHECK(derivative<Ridders>(square, 2.0, { .step = 1.0 / 16 })->value == 4.0);
    CHECK(*derivative<Ridders>(square, 2.0, { .step = 1.0 / 16 })->abs_error == floor_at(square, 2.0, 1.0 / 32));
    CHECK(derivative<Ridders>(cube, 0.5f, { .step = 0.25f })->value == 0.75f);
    CHECK(*derivative<Ridders>(cube, 0.5f, { .step = 0.25f })->abs_error == floor_at(cube, 0.5f, 1.0f / 16));
    CHECK(derivative(huge, 0.0, { .step = 1e-300 }) == 0.0);
    CHECK(derivative<Ridders>(huge, 0.0, { .step = 1e-300 }) == Estimate<double>{ .value = 0.0, .abs_error = dmax });
    auto const change = derivative<Ridders>(opposite_change, 1.0, { .step = h_change });
    REQUIRE(deriv_check::unconverged(change));
    CHECK(change.error().best->abs_error == dmax);
    CHECK(within(change.error().best->value, 0.9 * dmax, 4 * deps * dmax));
    auto const levels = derivative<Ridders>(opposite_levels, 1.0, { .step = h_levels });
    REQUIRE(levels.has_value());
    CHECK(within(levels->value, dmax / 2, *levels->abs_error));
    CHECK(*levels->abs_error <= 4 * deps * (dmax / 2));
    // Compile time and run time agree.
    constexpr auto levels_at_compile_time = derivative<Ridders>(opposite_levels, 1.0, { .step = h_levels });
    CHECK(levels == levels_at_compile_time);
    CHECK(!derivative(cube, 2.0, { .step = 0.25 })->abs_error.has_value());
    CHECK(!derivative<Central<4>>(cube, 2.0, { .step = 0.25 })->abs_error.has_value());
    CHECK(derivative<Ridders>(cube, 2.0, { .step = 1.0 / 16 })->abs_error.has_value());

    // The exact stop costs 3 levels for x^3 and 2 for x^2.
    int calls = 0;
    CHECK(derivative<Ridders>(Counted{ cube, &calls }, 2.0, { .step = 1.0 / 16 }).has_value());
    CHECK(calls == 6);
    calls = 0;
    CHECK(derivative<Ridders>(Counted{ square, &calls }, 2.0, { .step = 1.0 / 16 }).has_value());
    CHECK(calls == 4);

    // The conversion and structured bindings.
    auto const [value, abs_error] = *derivative<Ridders>(cube, 2.0, { .step = 1.0 / 16 });
    CHECK(value == 12.0);
    CHECK(abs_error.has_value());
    double const d = *derivative(cube, 2.0, { .step = 0.25 });
    CHECK(d == 12.0625);
    CHECK(one + 1.0 == 2.0);
    CHECK(twice(one) == 2.0);
    CHECK(some_function(*derivative<Ridders>(cube, 2.0, { .step = 1.0 / 16 })) == 13.0);
    CHECK(derivative<Ridders>(cube, 2.0, { .step = 1.0 / 16 }).transform([](double v) { return v / 2; }) == 6.0);
    CHECK(one != Estimate<double>{ .value = 1.0, .abs_error = 0.5 });
}

TEST_CASE("ridders: accuracy against closed forms, double and float")
{
    // The prototype's values for the same cases, with the default initial step (docs/deriv/PHASE3_API.md). exp at 1 in
    // double is the example of deriv.hpp's file comment: e to about 3e-15 (4 * 9.8e-16 * e = 1.1e-14 here), with an
    // estimate of about 2e-13 (2 * 6.0e-14 * e = 3.3e-13 here).
    auto const check = []<typename T>(T, Reference const &exp_ref, Reference const &sin_ref, Reference const &runge_ref,
        Reference const &log_ref) {
        using std::cos, std::exp, std::log, std::sin;
        CHECK(accurate([](T x) { return T(exp(x)); }, T(1), T(exp(T(1))), exp_ref));
        CHECK(accurate([](T x) { return T(sin(x)); }, T(0.5), T(cos(T(0.5))), sin_ref));
        T const x = T(0.3);
        T const runge_exact = T(-50) * x / ((T(1) + T(25) * x * x) * (T(1) + T(25) * x * x));
        CHECK(accurate([](T t) { return T(T(1) / (T(1) + T(25) * t * t)); }, x, runge_exact, runge_ref));
        CHECK(accurate([](T t) { return T(log(t)); }, T(0.2), T(T(1) / T(0.2)), log_ref));
    };
    check(double{},
        { .error = 9.8e-16, .estimate = 6.0e-14, .evaluations = 12 },
        { .error = 8.7e-15, .estimate = 3.1e-14, .evaluations = 12 },
        { .error = 5.6e-15, .estimate = 4.9e-14, .evaluations = 16 },
        { .error = 1.6e-14, .estimate = 7.3e-14, .evaluations = 16 });
    check(float{},
        { .error = 7.2e-6, .estimate = 1.9e-5, .evaluations = 10 },
        { .error = 4.4e-6, .estimate = 3.3e-5, .evaluations = 10 },
        { .error = 3.3e-7, .estimate = 5.7e-6, .evaluations = 10 },
        { .error = 1.1e-6, .estimate = 9.8e-6, .evaluations = 12 });
    // The second call of that example, which makes no claim.
    CHECK(derivative<Ridders, 2>([](double x) { return std::exp(x); }, 1.0).has_value());
}

TEST_CASE("ridders: restarts below a failing or untrusted step")
{
    // Domain edges: the default initial step 1/32 reaches below 0, where log is NaN. log at 0.01 is the example of
    // Ridders' comment in deriv.hpp: 100 to about 1e-13 relative (4 * 5.0e-14 here).
    auto const log = [](double x) { return std::log(x); };
    CHECK(accurate(log, 0.01, 100.0, { 5.0e-14, 1.8e-13, 24 }));
    CHECK(accurate(log, 1e-4, 1e4, { 1.6e-14, 2.8e-13, 36 }));

    // A pole on a sample (x + h = 1/128 at level 2) and one between the samples (non-dyadic, no infinite value). The
    // second restarts after untrusted results, below the smallest step tried since Phase 5 (the references of these
    // restarts are from the Phase 5 prototype, .scratch/onesided/ridders5.py; before, 3.8e-15, 3.9e-14 and 30).
    CHECK(accurate([](double x) { return 1 / (x - 1.0 / 128); }, 0.0, -16384.0, { 5.3e-15, 5.7e-14, 26 }));
    CHECK(accurate([](double x) { return 1 / (x - 0.01); }, 0.0, -1e4, { 2.1e-14, 7.3e-14, 26 }));

    // Aliasing: sin(64 pi x) vanishes at every sample of the first tableau (h = 1/32, 1/64), which looks like a
    // derivative of 0; the untrusted-result test restarts below it (24 evaluations before Phase 5).
    double const omega = 64 * std::numbers::pi;
    CHECK(accurate([omega](double x) { return std::sin(omega * x); }, 0.0, omega, { 0.0, 2.2e-16, 20 }));

    // Poles 1e-3 and 1e-4 from x, where fn is finite on both sides: before Phase 5 the restarts after untrusted results
    // started at half the previous initial step and ran out of levels (f' at 1e-4 was 6% off).
    CHECK(accurate([](double x) { return 1 / (x - 1e-3); }, 0.0, -1e6, { 2.0e-15, 5.8e-14, 32 }));
    CHECK(accurate([](double x) { return 1 / (x + 1e-4); }, 0.0, -1e8, { 1.6e-15, 4.7e-14, 38 }));

    // Finite values whose difference overflows: at x = 1e300 the first steps give D_i = inf, and the tableau restarts.
    // fn is linear, so it has no truncation error and the estimate is the rounding floor, eps |f'| (the prototype was
    // not run on this case).
    int calls = 0;
    auto const line = [](double x) { return 5e9 * (x - 1e300); };
    auto const steep = derivative<Ridders>(Counted{ .fn = line, .calls = &calls }, 1e300);
    double const eps = std::numeric_limits<double>::epsilon();
    REQUIRE(steep.has_value());
    CHECK(std::abs(steep->value - 5e9) <= *steep->abs_error);
    CHECK(*steep->abs_error <= 4 * eps * 5e9);
    CHECK(calls <= 64); // cppcheck-suppress knownConditionTrueFalse ; false positive: Counted, which derivative calls, changes calls
}

TEST_CASE("ridders: failures, untrusted results and the level cap")
{
    int calls = 0;
    auto const counted = [&calls](auto f) {
        calls = 0;
        return Counted{ f, &calls };
    };

    // The constant-expression failures above.
    CHECK(failed(derivative<Ridders>(identity, qnan), dv::error::invalid_argument));
    CHECK(failed(derivative<Ridders>(identity, dinf), dv::error::invalid_argument));
    CHECK(failed(derivative<Ridders>(identity, -dinf, { .step = 1.0 }), dv::error::invalid_argument));

    // fn never finite: every level fails, and the cap ends it after 32 levels.
    CHECK(failed(derivative<Ridders>(counted(not_a_number), 1.0), dv::error::non_finite));
    CHECK(calls == 64);
    // x = max: every step fails the overflow check, so the step is refused, and fn is never called.
    CHECK(failed(derivative<Ridders>(counted(identity), dmax), dv::error::invalid_argument));
    CHECK(calls == 0);
    // h below the resolution of x, and a non-finite x: no evaluation, no assert.
    CHECK(failed(derivative<Ridders>(counted(identity), 1.0, { .step = 1e-300 }), dv::error::invalid_argument));
    CHECK(calls == 0);
    CHECK(failed(derivative<Ridders>(counted(identity), qnan), dv::error::invalid_argument));
    CHECK(calls == 0);

    // Untrusted results, not_converged with best (the static_asserts on the Heaviside step above derive each count
    // and each best). A step at the resolution of x: at 1 with h = 2^-51 the levels are 2^50 and 2^51, an untrusted
    // result, and no smaller step exists. The same result from h = 2^-39, after three tableaux above it; from
    // h = 2^-40 the levels run out on a single level instead, and best is the tableau before it.
    CHECK(heaviside(1.0, 0x1p-51, 0x1p50, 4));
    CHECK(heaviside(1.0, 0x1p-39, 0x1p50, 28));
    CHECK(heaviside(1.0, 0x1p-40, 0x1p47, 26));
    // The level cap with untrusted results: the Heaviside step at 0 is untrusted at every restart (each D_i doubles),
    // so the cap ends it after 32 levels, with the last result in best. Each restart starts below the smallest step
    // tried, so the steps never repeat.
    CHECK(heaviside(0.0, 0x1p32, 64));
}

TEST_CASE("ridders: a tableau that ends because the budget is spent")
{
    // The run-time twins of the static_asserts above, with the derivation there.
    CHECK(budget_spent_trusted());
    CHECK(budget_spent_untrusted());
    // The two levels of the last tableau differ, from fn alone: (f(1 + h) - f(1 - h)) / (2 h) at h = 2^-35 and 2^-36,
    // with 2 h the actual distance (both points exact). So the scan cannot end that tableau on exact agreement, and
    // the budget ends it.
    auto const level = [](double h) { return (rational(1.0 + h) - rational(1.0 - h)) / ((1.0 + h) - (1.0 - h)); };
    CHECK(level(0x1p-35) != level(0x1p-36));
    // The result in detail, for a failing run: trusted, and within 6 times its estimate of f'(1) = -1/3.
    auto const r = derivative<Ridders>(NearOne{ rational }, 1.0);
    REQUIRE(r.has_value());
    CHECK(std::abs(r->value + 1.0 / 3) <= 6 * *r->abs_error);
    CHECK(*r->abs_error < std::abs(r->value) / 4);
}

TEST_CASE("ridders: an untrusted result is not_converged with best, in six types")
{
    // The Heaviside step's closed form (the static_asserts above) in each type: at 0 from the default step in all six,
    // at 1 near the resolution of x in the binary ones (heaviside_in() says why).
    CHECK(heaviside_in<float>());
    CHECK(heaviside_in<double>());
    CHECK(heaviside_in<long double>());
    CHECK(heaviside_in<bin50>());
    CHECK(heaviside_in<bin50_et>());
    CHECK(heaviside_in<dec50>());
}

TEST_CASE("ridders: a bad argument is refused before fn is called, in six types")
{
    // The compile-time cases above at run time, with an fn that counts its calls: none.
    auto const check = []<typename T>(T const &) {
        int calls = 0;
        deriv_check::CountedIdentity<T> const counted{ &calls };
        CHECK(refuses_first<T>(counted));
        if constexpr (!std::same_as<T, float>) CHECK(refuses_above_first<T>(counted));
        CHECK(calls == 0);
    };
    check(float{});
    check(double{});
    check(static_cast<long double>(0));
    check(bin50{});
    check(bin50_et{});
    check(dec50{});
    int calls = 0;
    CHECK(float_refusals_above_first(deriv_check::CountedIdentity<float>{ &calls }));
    CHECK(calls == 0);
}

TEST_CASE("ridders: a step that leaves no two levels is refused before fn is called")
{
    // The compile-time cases above at run time, with an fn that counts its calls: none. The boundary step runs in
    // the built-in types only, where the rounding is known exactly (refuses_step_first).
    auto const check = []<typename T>(T const &) {
        int calls = 0;
        deriv_check::CountedIdentity<T> const counted{ &calls };
        CHECK(refuses_step_first<T>(counted));
        if constexpr (!std::same_as<T, float>) CHECK(refuses_step_above_first<T>(counted));
        CHECK(calls == 0);
    };
    check(float{});
    check(double{});
    check(static_cast<long double>(0));
    check(bin50{});
    check(bin50_et{});
    check(dec50{});

    int calls = 0;
    auto const counted = [&calls](auto f) {
        calls = 0;
        return Counted{ f, &calls };
    };
    CHECK(float_step_refusals_above_first(deriv_check::CountedIdentity<float>{ &calls }));
    CHECK(calls == 0);

    // The boundary in double. h = 2^-52 allows one level (the static_assert above says why): refused with no call,
    // where the header at 6210a6d formed that level and returned non_finite after its 2 calls.
    CHECK(failed(derivative<Ridders>(counted(identity), 1.0, { .step = 0x1p-52 }), dv::error::invalid_argument));
    CHECK(calls == 0);
    // h = 2^-51 allows two: both levels are exactly 1 for fn(x) = x, so the tableau ends after them, 2 calls each.
    auto const two_levels = derivative<Ridders>(counted(identity), 1.0, { .step = 0x1p-51 });
    REQUIRE(two_levels.has_value());
    CHECK(two_levels->value == 1.0);
    CHECK(calls == 4);

    // The levels' budget (the static_asserts above say why): from h = 2^1023 only the last of the 32 steps passes,
    // which is refused with no call, where the header at 6210a6d formed that level and returned non_finite after its
    // 2 calls; from h = 2^1022 the last two pass, 2 calls each.
    CHECK(failed(derivative<Ridders>(counted(identity), dmax - 0x1p993, { .step = 0x1p1023 }),
                 dv::error::invalid_argument));
    CHECK(calls == 0);
    auto const last_two = derivative<Ridders>(counted(identity), dmax - 0x1p993, { .step = 0x1p1022 });
    REQUIRE(last_two.has_value());
    CHECK(last_two->value == 1.0);
    CHECK(calls == 4);

    // A step that is too small where fn(x) is not finite: the step is refused first, with no call. For f'' the rule
    // has a node at x, and the header at 6210a6d called fn(x) once and returned non_finite.
    auto const hole_at_1 = [](double t) { return t == 1.0 ? qnan : t; };
    CHECK(failed(derivative<Ridders, 2>(counted(hole_at_1), 1.0, { .step = 1e-300 }), dv::error::invalid_argument));
    CHECK(calls == 0);
    // With a usable step the same fn is called, and what it returns at x is the computation's: non_finite, 1 call.
    CHECK(failed(derivative<Ridders, 2>(counted(hole_at_1), 1.0), dv::error::non_finite));
    CHECK(calls == 1);
}

namespace {

    // 1 / (1 + t^2), counting its calls: a rational function with values in [0, 1], finite everywhere. Written so
    // that no intermediate overflows: for |t| > 1 as u^2 / (1 + u^2) with u = 1 / t. Its values are 1 to rounding
    // wherever t is small, so at a tiny x the differences of a level vanish and no quotient by h^N overflows: its
    // levels are far from overflow too, and it is never non_finite.
    struct CountedLorentzian
    {
        static constexpr bool never_non_finite = true;
        int *calls = nullptr;
        double operator()(double t) const
        {
            ++*calls;
            if (t >= -1.0 && t <= 1.0) return 1.0 / (1.0 + t * t);
            double const u = 1.0 / t;
            return u * u / (1.0 + u * u);
        }
    };

    // t / (1 + t^2), counting its calls: as bounded and as finite, in [-1/2, 1/2], written the same way (u / (1 + u^2)
    // for |t| > 1). But its values are of the size of a tiny t, so the levels' quotients are not far from overflow:
    // at a tiny x the rounding of the points, divided by h^N, can overflow a level of f''' or f'''', and the result
    // is then non_finite after fn was called (in a scratch run of these draws, for 35 to 102 of the 3000 draws for
    // f''', the largest |x| among them 1.5e-140, and for 136 to 167 for f'''', 2.0e-88). The header at 6210a6d
    // returns non_finite on the same draws, and an overflow of the computation is non_finite by the rule. So for
    // this fn only the first half of the claim is asserted (docs/PHASE10.1_API.md, Step 3, the decision of
    // 2026-12-17).
    struct CountedOddRational
    {
        static constexpr bool never_non_finite = false;
        int *calls = nullptr;
        double operator()(double t) const
        {
            ++*calls;
            if (t >= -1.0 && t <= 1.0) return t / (1.0 + t * t);
            double const u = 1.0 / t;
            return u / (1.0 + u * u);
        }
    };

    struct Tally
    {
        int refused = 0;       // invalid_argument
        int ran = 0;           // anything else
        int disagreements = 0; // draws against the claim
    };

    // One draw for one fn, method and order: the claim is that the result is invalid_argument exactly when fn was not
    // called, and, for an fn whose levels are far from overflow, that it is never non_finite.
    template<typename Fn, typename M, int N>
    void walk_agrees(double x, double h, Tally &tally)
    {
        int calls = 0;
        auto const r = derivative<M, N>(Fn{ .calls = &calls }, x, { .step = h });
        bool const refused = deriv_check::refused(r);
        ++(refused ? tally.refused : tally.ran);
        if (refused == (calls == 0) && (!Fn::never_non_finite || !failed(r, dv::error::non_finite))) return;
        if (++tally.disagreements <= 5) MESSAGE("against the claim: N ", N, ", x ", x, ", h ", h, ", calls ", calls);
    }

    template<typename Fn, typename M>
    void walk_agrees_for_every_order(double x, double h, Tally &tally)
    {
        walk_agrees<Fn, M, 1>(x, h, tally);
        walk_agrees<Fn, M, 2>(x, h, tally);
        walk_agrees<Fn, M, 3>(x, h, tally);
        walk_agrees<Fn, M, 4>(x, h, tally);
    }

    // The same for the three extrapolation methods.
    template<typename Fn>
    void walk_agrees_for_every_method(double x, double h, Tally &tally)
    {
        walk_agrees_for_every_order<Fn, Ridders>(x, h, tally);
        walk_agrees_for_every_order<Fn, dv::ForwardRidders>(x, h, tally);
        walk_agrees_for_every_order<Fn, dv::BackwardRidders>(x, h, tally);
    }

} // namespace

TEST_CASE("ridders: the walk before fn agrees with the level loop, on generated points and steps")
{
    // docs/PHASE10.1_API.md, Behaviour B: the steps the level loop would try are walked before fn is called, and a
    // step that allows no two consecutive levels is refused, so the result is invalid_argument exactly when fn was
    // not called. For an fn that is finite everywhere and far from overflow, in its values and in the quotients of
    // its levels, every level the steps allow is formed, and the result is never non_finite either. The reference
    // is that rule, for every base and order: both halves for 1 / (1 + t^2), the first for t / (1 + t^2), whose
    // levels can overflow at a tiny x (CountedOddRational says why).
    //
    // The draws come from the engine's raw 64-bit values, which the standard fixes, and not through a distribution,
    // which differs between standard libraries: the case is the same on every toolchain. A third of the draws take
    // x and h independently over every finite double (any exponent, subnormal included, both signs of x); a third
    // put h within 2^-44 to 2^-63 of |x|, around the resolution of x; a third put x in the highest binades with h
    // within 1 to 2^-63 of |x|, around the largest value.
    constexpr std::uint64_t seed = 20261217;
    MESSAGE("seed ", seed);
    std::mt19937_64 engine(seed); // NOLINT(bugprone-random-generator-seed): fixed, so that the case is repeatable
    constexpr std::uint64_t mantissa = (std::uint64_t{ 1 } << 52U) - 1U;
    constexpr std::uint64_t sign = std::uint64_t{ 1 } << 63U;
    // A finite double from 64 bits: the exponent field 0 to 2046 (2047 holds the infinities and the NaNs).
    auto const finite = [](std::uint64_t bits, std::uint64_t exponent) {
        return std::bit_cast<double>((bits & (mantissa | sign)) | ((exponent % 2047U) << 52U));
    };
    Tally tally;
    Tally first_half;
    for (int draw = 0; draw < 3000; ++draw) {
        std::uint64_t const a = engine();
        std::uint64_t const b = engine();
        std::uint64_t const c = engine();
        // |x| times 8/8 to 15/8, an exact factor, to be scaled by a power of two: the same on every toolchain.
        auto const beside = [b](double point) {
            return std::abs(point) * (static_cast<double>(8U + b % 8U) / 8.0);
        };
        double x = 0.0;
        double h = 0.0;
        if (draw % 3 == 0) {
            x = finite(a, c);
            h = std::abs(finite(b, c >> 32U));
        } else if (draw % 3 == 1) {
            x = finite(a, c);
            h = std::ldexp(beside(x), -44 - static_cast<int>((b >> 8U) % 20U));
        } else {
            x = finite(a, 2046U - c % 4U);
            h = std::ldexp(beside(x), -static_cast<int>((b >> 8U) % 64U));
        }
        walk_agrees_for_every_method<CountedLorentzian>(x, h, tally);
        walk_agrees_for_every_method<CountedOddRational>(x, h, first_half);
    }
    CHECK(tally.disagreements == 0);
    CHECK(first_half.disagreements == 0);
    // Both outcomes occur, so neither half of the claim holds emptily.
    CHECK(tally.refused > 0);
    CHECK(tally.ran > 0);
    CHECK(first_half.refused > 0);
    CHECK(first_half.ran > 0);
}

TEST_CASE("ridders: multiprecision types")
{
    // The estimate's ceiling is a regression baseline (the test rule's exception in CLAUDE.md): the relative estimates
    // of the first C++ run, commit 1023248: bin50 exp 4.4e-47, log 3.7e-46; dec50 exp 4.1e-46, log 2.1e-45. The
    // prototype does not model these types; cpp_dec_float's guard digits keep its rounding below its epsilon, so its
    // floor is conservative. The coverage check (actual within 6 times the estimate) uses the closed forms.
    auto const check = []<typename T>(T const &, char const *exp_reference, char const *log_reference) {
        using std::abs;
        auto const accurate_mp = [](auto const &r, T const &exact, T const &reference) {
            if (!r || !r->abs_error) return false;
            T const actual = abs(T(r->value - exact));
            return actual <= T(6) * *r->abs_error && *r->abs_error <= T(T(2) * reference * abs(exact));
        };
        auto const exp = [](T const &x) { return T(mp::exp(x)); };
        auto const log = [](T const &x) { return T(mp::log(x)); };
        CHECK(accurate_mp(derivative<Ridders>(exp, T(1)), T(mp::exp(T(1))), T(exp_reference)));
        CHECK(accurate_mp(derivative<Ridders>(log, T("0.2")), T(5), T(log_reference)));
    };
    check(bin50{}, "4.4e-47", "3.7e-46");
    check(bin50_et{}, "4.4e-47", "3.7e-46");
    check(dec50{}, "4.1e-46", "2.1e-45");
}
