// The program of docs/sphinx/roots/tutorial.md: Kepler's equation E - e sin E = M solved step by step. The page
// shows the parts between the markers and quotes the failure's line, held in a raw string; main returns non-zero
// unless the program prints that line and what the page says about the results holds, checked against an
// independent reference. The other lines are described by the bounds main asserts: their last digits depend on the
// platform's std::sin.

// clang-format off
// <includes>
#include <numerixx/roots.hpp>

#include <cmath>
#include <print>
#include <utility>

namespace rt = nxx::roots;
// </includes>
// clang-format on

#include "printed.hpp"

#include <expected>
#include <limits>
#include <optional>

namespace {

    // The page's pitfall: a bare literal 1 as the pair's second element makes it an int, which solve rejects.
    template<typename F>
    constexpr bool solvable = requires(F const &fn) { nxx::roots::solve<nxx::roots::Newton>(fn, 1.0); };
    constexpr auto int_slope = [](double E) { return std::pair{E - 1.0, 1}; };
    constexpr auto double_slope = [](double E) { return std::pair{E - 1.0, 1.0}; };
    static_assert(!solvable<decltype(int_slope)> && solvable<decltype(double_slope)>);

} // namespace

int main(int /*argc*/, char **argv)
{
    if (!docs::capture(argv)) return 100;

    // E for e = 0.5, M = 1: mpmath's findroot at 100 digits, and the Bessel series E = M + sum 2/n J_n(n e) sin(n M)
    // as a second, independent computation (they agree to 1e-101). Held as two doubles, reference + below, so that
    // the printed error is not rounded to 0: reference is the nearest double, below the rest (-7.99e-17).
    // clang-format off
    // <reference>
    // E for e = 0.5 and M = 1 is 1.49870113351784831405798549725623990159... (to 100 digits), held as the nearest
    // double and the rest, so that a root's difference from it is not rounded away
    constexpr double reference = 1.498701133517848314057985497256239901590695552547389812626730414735991;
    constexpr double below = -7.9892103805705475e-17;
    // </reference>
    // clang-format on

    // clang-format off
    // <function>
    double const e = 0.5; // the orbit's eccentricity
    double const M = 1.0; // the mean anomaly, in radians
    auto const kepler = [e, M](double E) { return E - e * std::sin(E) - M; };
    // </function>

    // <bracket>
    auto const r = rt::solve<rt::Brent>(kepler, rt::Bracket{M - e, M + e});
    if (r) {
        std::println("E         = {:.17g}", r->value);
        std::println("abs_error = {:.1e}", r->abs_error);
    }
    // </bracket>

    // cppcheck-suppress duplicateCondition ; each listing tests r on its own
    // <check>
    if (r) {
        std::println("actual error = {:.1e}", std::abs((r->value - reference) - below));
        std::println("kepler(E)    = {:.1e}", kepler(r->value));
    }
    // </check>

    // <failure>
    auto const wrong = rt::solve<rt::Brent>(kepler, rt::Bracket{2.0, 3.0});
    if (!wrong) std::println("no root: {}", wrong.error());
    // </failure>

    // <newton>
    auto const kepler_and_slope = [e, M](double E) {
        return std::pair{E - e * std::sin(E) - M, 1.0 - e * std::cos(E)};
    };
    auto const n = rt::solve<rt::Newton>(kepler_and_slope, M);
    if (n) std::println("Newton: E = {:.17g} +- {:.1e}", n->value, n->abs_error);
    // </newton>
    // clang-format on

    // The line the page quotes, "no root: no_sign_change", among what the program printed.
    constexpr std::string_view failure_output = R"(
no root: no_sign_change
)";
    if (!docs::printed().contains(docs::quoted(failure_output))) return 7;

    // Each check states what must hold, so that a NaN, which fails every comparison, fails it.
    if (!r || !n || wrong) return 1;
    double const eps = std::numeric_limits<double>::epsilon();
    double const bound = 2 * (std::numeric_limits<double>::denorm_min() + 2 * eps * reference);

    // "The actual error is within abs_error, give or take about 2e-16": within abs_error + c, c the shift of fn's
    // sign change from the exact root. Near the root sin(E) = 0.997 errs by at most 2 ulps (2.2e-16), times e = 0.5
    // (exact) 1.1e-16; E - e sin E rounds by half an ulp of 1 (1.1e-16), and - M is exact; the budget 2.2e-16 over
    // f' = 1 - e cos E = 0.964 is 2.3e-16. The difference (value - reference) is exact (Sterbenz), and subtracting
    // below adds at most half an ulp of it.
    double const c = 2.31e-16 + 1e-31; // 2^-52 / 0.96398 = 2.3034e-16, rounded up
    for (auto const &root : {*r, *n}) {
        if (!(std::abs((root.value - reference) - below) <= root.abs_error + c)) return 2;
        if (!(root.abs_error <= bound)) return 3;
    }
    // The overview: for Kepler's equation the shift from fn's rounding, at most c, is smaller than Brent's bound.
    if (!(r->abs_error > c)) return 6;
    // "kepler(E) is close to 0": |fn(value)| <= max |f'| (1.5) times the distance to the exact root, plus fn's own
    // rounding (2.2e-16).
    if (!(std::abs(kepler(r->value)) <= 1.5 * (r->abs_error + c) + 2.2e-16)) return 4;
    // [2, 3] lies above the root: fn > 0 at both ends. No bracket was checked, so the failure holds no best.
    if (!(wrong == std::unexpected(rt::Failure<double>{.reason = rt::error::no_sign_change, .best = std::nullopt})))
        return 5;
    return 0;
}
