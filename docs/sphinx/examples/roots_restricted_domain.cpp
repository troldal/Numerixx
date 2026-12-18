// The program of docs/sphinx/roots/restricted-domain.md: a fn defined on part of the line. The page shows the
// parts between the markers and the output in the raw strings; main returns non-zero unless the program prints that
// output and what the page says holds, against closed forms, mpmath, or the independent prototype's search
// (.scratch/roots5/proto5d.py, as in tests/test_roots_search.cpp). The roots print to fewer digits than they hold,
// so that std::log's last digits, which differ between platforms, do not show.

// clang-format off
// <includes>
#include <numerixx/deriv.hpp>
#include <numerixx/roots.hpp>

#include <cmath>
#include <limits>
#include <print>
#include <utility>

namespace rt = nxx::roots;
// </includes>
// clang-format on

#include "printed.hpp"

#include <algorithm>
#include <numbers>
#include <string>

int main(int /*argc*/, char **argv) // NOLINT(readability-function-cognitive-complexity)
{
    if (!docs::capture(argv)) return 100;
    double const eps = std::numeric_limits<double>::epsilon();

    // clang-format off
    // <leave>
    // ln x - 1, defined for x > 0; std::log gives NaN below 0. Its root is e.
    auto const fn = [](double x) { return std::log(x) - 1.0; };
    auto const fn_and_slope = [](double x) { return std::pair{std::log(x) - 1.0, 1.0 / x}; };
    auto const newton = rt::solve<rt::Newton>(fn_and_slope, 20.0);
    if (!newton) std::println("Newton from 20: {}", newton.error());
    auto const brent = rt::search(fn, 20.0).and_then([&](rt::Bracket<double> const &b) {
        return rt::solve<rt::Brent>(fn, b);
    });
    if (brent) std::println("search and Brent from 20: {:.12f}", brent->value);
    // </leave>

    // <nan>
    // Van der Waals' pressure of CO2 at 280 K, less 4 MPa, for the molar volume v in m^3/mol. The formula is finite
    // below the co-volume b = 4.27e-5, where it means nothing, so return NaN there.
    auto const pressure = [](double v) {
        if (!(v > 4.27e-5)) return std::numeric_limits<double>::quiet_NaN();
        return 8.314 * 280.0 / (v - 4.27e-5) - 0.364 / (v * v) - 4e6;
    };
    auto const volume = rt::search(pressure, 1e-4).and_then([&](rt::Bracket<double> const &b) {
        return rt::solve<rt::Brent>(pressure, b);
    });
    if (volume) std::println("v = {:.6e} m^3/mol", volume->value);
    // </nan>

    // <stencil>
    // ln(x / 1e-12), whose root is 1e-12: from the guess 1e-13 the default step of the numerical derivative, about
    // 6e-6, reaches below 0, so the derivative fails there; a bracket still converges.
    auto const g = [](double x) { return std::log(x / 1e-12); };
    auto const from_guess = rt::solve<rt::Newton>(g, nxx::deriv::derivative_of(g), 1e-13);
    auto const in_bracket = rt::solve<rt::Newton>(g, nxx::deriv::derivative_of(g), rt::Bracket{1e-20, 1.0});
    if (!from_guess) std::println("Newton from 1e-13: {}", from_guess.error());
    if (in_bracket) std::println("Newton in [1e-20, 1]: {:.6e}", in_bracket->value);
    // </stencil>

    // <one-sided>
    // A forward difference evaluates fn only at x and above it, so it stays inside a domain that starts at 0.
    auto const forward = rt::solve<rt::Newton>(g, nxx::deriv::derivative_of<nxx::deriv::Forward<2>>(g), 1e-13);
    if (forward) std::println("Newton, forward difference, from 1e-13: {:.6e}", forward->value);
    // </one-sided>
    // clang-format on

    constexpr std::string_view leave_output = R"(
Newton from 20: non_finite
search and Brent from 20: 2.718281828459
)";
    constexpr std::string_view nan_output = R"(
v = 4.366581e-04 m^3/mol
)";
    constexpr std::string_view stencil_output = R"(
Newton from 1e-13: not_converged
Newton in [1e-20, 1]: 1.000000e-12
)";
    constexpr std::string_view one_sided_output = R"(
Newton, forward difference, from 1e-13: 1.000000e-12
)";
    std::string const expected = std::string(docs::quoted(leave_output)) + std::string(docs::quoted(nan_output))
                                 + std::string(docs::quoted(stencil_output))
                                 + std::string(docs::quoted(one_sided_output));
    if (!(docs::printed() == expected)) return 10;

    // Newton's first step from 20 is -(ln 20 - 1) / (1/20) = -39.9, to x = 20 - 20 (ln 20 - 1) = -19.9146, where fn
    // is NaN: the lowest point it evaluates. 1e-13: the solve divides by the rounded 1/20 where this formula
    // multiplies by 20, so the two differ by a few roundings of numbers near 40, each within an ulp of 40 (7.1e-15),
    // and, where the compiler folds this std::log and the library computes the solve's, by 20 times an ulp of ln 20
    // (20 x 4.4e-16 = 8.9e-15): at most about 3e-14 in all.
    if (newton || newton.error().reason != rt::error::non_finite) return 1;
    double lowest = 20.0;
    (void)rt::solve<rt::Newton>(
        [&](double x) {
            lowest = std::min(lowest, x);
            return fn_and_slope(x);
        },
        20.0);
    if (!(std::abs(lowest - (20.0 - 20.0 * (std::log(20.0) - 1.0))) <= 1e-13 && lowest < -19.9)) return 8;
    // e within abs_error + c: ln x near e errs by 2 ulps of 1 (4.4e-16), - 1 is exact, over f'(e) = 1/e = 0.37:
    // 1.2e-15, plus half an ulp of e for the reference in a double, 2.2e-16.
    if (!brent || !(std::abs(brent->value - std::numbers::e) <= brent->abs_error + 1.2e-15 + 2.3e-16)) return 2;

    // The search from 1e-4: the prototype's 29 evaluations and bracket.
    int calls = 0;
    auto const b = rt::search(
        [&](double v) {
            ++calls;
            return pressure(v);
        },
        1e-4);
    if (!(b == rt::Bracket{.lower = 0x1.78f49491f2dc3p-12, .upper = 0x1.00808c8259e20p-11} && calls == 29)) return 3;
    // v = 4.36658136461612262e-4 (mpmath, with the constants as the doubles above). The first term's three roundings
    // (about 2e-9 at 5.9e6), the second's (4e-10 at 1.9e6) and the subtraction's (2.3e-10) make about 2.6e-9; - 4e6 is
    // exact. Over |f'| = 6.3e9 that is 4.1e-19, plus half an ulp of v for the reference in a double, 2.7e-20: 5e-19.
    double const v = 4.36658136461612262e-4;
    if (!volume || !(std::abs(volume->value - v) <= volume->abs_error + 5e-19)) return 4;
    // Without the NaN, the formula's pole at b changes sign like a root: the same search and Brent return it.
    auto const formula = [](double w) { return 8.314 * 280.0 / (w - 4.27e-5) - 0.364 / (w * w) - 4e6; };
    auto const pole = rt::search(formula, 1e-4).and_then([&](rt::Bracket<double> const &b2) {
        return rt::solve<rt::Brent>(formula, b2);
    });
    if (!pole || !(std::abs(pole->value - 4.27e-5) <= pole->abs_error)) return 9;

    // The stencil: not_converged from the guess. In the bracket, the root 1e-12 within abs_error + c: the computed
    // sign change is where fl(x / 1e-12) crosses 1, and that quotient rounds by half an ulp of 1 (1.1e-16), so within
    // 1.1e-16 * 1e-12 = 1.1e-28 of the double 1e-12, which fn and the check share; at most an ulp of x, 2e-28.
    if (from_guess || from_guess.error().reason != rt::error::not_converged) return 5;
    if (!in_bracket || !(std::abs(in_bracket->value - 1e-12) <= in_bracket->abs_error + 2e-28)) return 6;
    if (!(in_bracket->abs_error <= 2 * (std::numeric_limits<double>::denorm_min() + 2 * eps * in_bracket->value)))
        return 7;
    // "The numerical derivative's step, about 6e-6": the step derivative_of uses, Central<2>'s default for f' at
    // 1e-13, eps^(1/3) max(|x|, 1) = 6.06e-6, so the lower node lies below 0.
    double const step = nxx::deriv::default_step<nxx::deriv::Central<2>, 1>(1e-13);
    if (!(step > 6e-6 && step < 6.1e-6 && 1e-13 - step < 0.0)) return 11;
    // The forward difference from the guess: the root 1e-12 within abs_error + 2e-28, as in the bracket.
    if (!forward || !(std::abs(forward->value - 1e-12) <= forward->abs_error + 2e-28)) return 12;

    // "It does not fail. But its value here is millions of times too small": Forward<2> at 1e-13 with its default
    // step h = eps^(1/3) max(|x|, 1) = 6.0555e-6 is (-3 g(x) + 4 g(x + h) - g(x + 2h)) / (2h) = (6.908 + 62.466
    // - 16.310) / 1.2111e-5 = 4.38e6, against the exact slope 1/x = 1e13: about 2.3e6 times too small. The bounds
    // [1e6, 1e7] leave a factor of 2 on each side, far beyond std::log's last digits.
    auto const forward_slope = nxx::deriv::derivative_of<nxx::deriv::Forward<2>>(g)(1e-13);
    if (!forward_slope || !(forward_slope->value > 1e6 && forward_slope->value < 1e7)) return 22;
    // "From below the root the step goes up across it": Newton's first step, 1e-13 - g(1e-13) / slope = 1e-13 +
    // 2.3026 / 4.38e6 = 5.3e-7, lands far above the root 1e-12.
    if (!(1e-13 - g(1e-13) / forward_slope->value > 1e-12)) return 23;
    // "From a guess above the root the step goes down, and can leave the domain: from 2e-12 this solve fails with
    // non_finite": at 2e-12 the slope is (-3 ln 2 + 4 ln 6.06e6 - ln 1.21e7) / 1.211e-5 = 3.6e6, and the step
    // -0.693 / 3.6e6 = -1.9e-7 lands below 0, where std::log gives NaN.
    auto const g_above = rt::solve<rt::Newton>(g, nxx::deriv::derivative_of<nxx::deriv::Forward<2>>(g), 2e-12);
    if (g_above || g_above.error().reason != rt::error::non_finite) return 24;

    // "And so does the one on sqrt(x) - 1e-6. In a bracket both converge": sqrt(x) - 1e-6, NaN below 0, root
    // 1e-12. From 2e-12, above its root, Forward<2>'s slope is 525 against the exact 353553 (its step, 6.06e-6,
    // spans three million times x), Newton's step lands below 0, and the solve fails with non_finite; in
    // [0, 1e-11] it converges to 1e-12 within abs_error + 8e-28: fn changes sign, as computed, where fl(sqrt(x))
    // passes the double d nearest 1e-6, at d^2 within 4.2e-28 (the inputs that round to d), d^2 within 2.1e-28 of
    // 1e-12, and the double 1e-12 within 1e-28 of it (as in deriv_one_sided.cpp). The side of the guess decides, not
    // fn: from 5e-13, below its root, f = -2.93e-7 over the slope of about 525 steps up by 5.6e-10, where f is
    // 2.3e-5 > 0, so the solve converges within the same abs_error + 8e-28.
    auto const steep = [](double x) {
        if (x < 0.0) return std::numeric_limits<double>::quiet_NaN();
        return std::sqrt(x) - 1e-6;
    };
    auto const steep_slope = nxx::deriv::derivative_of<nxx::deriv::Forward<2>>(steep);
    auto const steep_guess = rt::solve<rt::Newton>(steep, steep_slope, 2e-12);
    if (steep_guess || steep_guess.error().reason != rt::error::non_finite) return 20;
    auto const steep_bracket = rt::solve<rt::Newton>(steep, steep_slope, rt::Bracket{.lower = 0.0, .upper = 1e-11});
    if (!steep_bracket || !(std::abs(steep_bracket->value - 1e-12) <= steep_bracket->abs_error + 8e-28)) return 21;
    auto const steep_below = rt::solve<rt::Newton>(steep, steep_slope, 5e-13);
    if (!steep_below || !(std::abs(steep_below->value - 1e-12) <= steep_below->abs_error + 8e-28)) return 25;
    // g with Forward<2> in the bracket [1e-20, 1]: the root 1e-12 within abs_error + 2e-28, as for the central
    // difference in the bracket (check 6).
    auto const g_bracket = rt::solve<rt::Newton>(g, nxx::deriv::derivative_of<nxx::deriv::Forward<2>>(g),
                                                 rt::Bracket{.lower = 1e-20, .upper = 1.0});
    if (!g_bracket || !(std::abs(g_bracket->value - 1e-12) <= g_bracket->abs_error + 2e-28)) return 26;
    // "Only a numerical derivative reaches outside": the page's g, wrapped to record the lowest x at which it is
    // called, solved by Newton's method with derivative_of of the wrapped g in [1e-20, 1]. The central difference's
    // step is eps^(1/3) max(|x|, 1) = 6.06e-6 at every point of [1e-20, 1] (check 11), so wherever the method takes
    // a derivative at a point below 6.06e-6, as it must near the root 1e-12, the lower node lies below 0: outside the
    // bracket and the domain, where g is NaN or -inf. The count of such calls is not asserted
    // (the main session's run: 74 of 276), since it may differ between platforms; that the solve still converges is
    // check 6.
    double g_lowest = 1.0;
    auto const g_watched = [&g_lowest, &g](double x) {
        g_lowest = std::min(g_lowest, x);
        return g(x);
    };
    (void)rt::solve<rt::Newton>(g_watched, nxx::deriv::derivative_of(g_watched),
                                rt::Bracket{.lower = 1e-20, .upper = 1.0});
    if (!(g_lowest <= 0.0)) return 27;

    // Van der Waals' critical temperature T_c = 8a / (27 R b) = 303.8 K: below it the equation can have three roots
    // for v. At 280 K and 4 MPa it has one: the cubic p v^3 - (p b + R T) v^2 + a v - a b has a negative
    // discriminant. Its five terms, about 1e6 each, sum to -857: a cancellation of about 3 digits, far within the
    // precision of long double (at least a double's), and of the constants' rounding to it.
    constexpr double tc = 8.0 * 0.364 / (27.0 * 8.314 * 4.27e-5);
    static_assert(tc > 303.0 && tc < 305.0);
    constexpr long double A = 4e6L;
    constexpr long double B = -(4e6L * 4.27e-5L + 8.314L * 280.0L);
    constexpr long double C = 0.364L;
    constexpr long double D = -0.364L * 4.27e-5L;
    constexpr long double discriminant =
        18 * A * B * C * D - 4 * B * B * B * D + B * B * C * C - 4 * A * C * C * C - 27 * A * A * D * D;
    static_assert(discriminant < 0);
    return 0;
}
