// The program of docs/sphinx/roots/handle-failures.md: reacting to a failed solve, and watching one. The page shows
// the parts between the markers and the output in the raw strings; main returns non-zero unless the program prints that
// output and what the page says holds, against closed forms and mpmath, and the independent prototypes' outcomes
// (docs/roots/design.md, Evidence, Phases 2 and 6).

// clang-format off
// <includes>
#include <numerixx/roots.hpp>

#include <cmath>
#include <limits>
#include <print>
#include <utility>

namespace rt = nxx::roots;
// </includes>
// clang-format on

#include "printed.hpp"

#include <numbers>
#include <string>

// clang-format off
namespace {
// <pole-test>
// Whether a result is more likely a pole than a root: |fn| falls away from a pole and grows away from a root.
// Compares |fn| at the result with |fn| a little to each side, 1024 times abs_error away.
template<typename F>
bool looks_like_a_pole(F const &fn, rt::Root<double> const &r)
{
    double const away = 1024 * r.abs_error;
    double const here = std::abs(fn(r.value));
    return here > std::abs(fn(r.value - away)) && here > std::abs(fn(r.value + away));
}
// </pole-test>
} // namespace
// clang-format on

int main(int /*argc*/, char **argv) // NOLINT(readability-function-cognitive-complexity)
{
    if (!docs::capture(argv)) return 100;

    // clang-format off
    // <recover>
    // x^3 - 2x + 2 and its derivative: Newton from 0 cycles between 0 and 1.
    auto const fdf = [](double x) { return std::pair{(x * x - 2.0) * x + 2.0, 3.0 * x * x - 2.0}; };
    auto const r = rt::solve<rt::Newton>(fdf, 0.0).or_else([&](rt::Failure<double> const &) {
        return rt::search(fdf, 0.0).and_then([&](rt::Bracket<double> const &b) {
            return rt::solve<rt::Brent>(fdf, b);
        });
    });
    // </recover>

    // <react>
    if (!r) {
        switch (r.error().reason) {
        case rt::error::no_sign_change:
            std::println("no sign change: widen the bracket, or search from a guess");
            break;
        default:
            std::println("no root: {}", r.error());
            break;
        }
    }
    double const x = r.transform([](rt::Root<double> const &root) { return root.value; })
                         .value_or(std::numeric_limits<double>::quiet_NaN());
    std::println("x = {:.17g}", x);
    // </react>

    // <observe>
    int points = 0;
    auto const watch = [&points](rt::Step<double> const &s) {
        if (++points <= 6) std::println("point {}: x = {}", points, s.point);
    };
    auto const n = rt::solve<rt::Newton>(rt::observer(watch), fdf, 0.0);
    if (!n) std::println("{} after {} points", n.error(), points);
    // </observe>

    // <pole>
    // 1/(x - 1/3) changes sign at its pole, and Brent returns the pole as a root.
    auto const g = [](double t) { return 1.0 / (t - 1.0 / 3.0); };
    auto const p = rt::solve<rt::Brent>(g, rt::Bracket{0.0, 1.0});
    if (p && looks_like_a_pole(g, *p)) std::println("{:.17g} is a pole, not a root", p->value);
    // </pole>
    // clang-format on

    constexpr std::string_view react_output = R"(
x = -1.7692923542386314
)";
    constexpr std::string_view observe_output = R"(
point 1: x = 0
point 2: x = 1
point 3: x = 0
point 4: x = 1
point 5: x = 0
point 6: x = 1
not_converged after 213 points
)";
    constexpr std::string_view pole_output = R"(
0.33333333333333309 is a pole, not a root
)";
    if (!(docs::printed() == std::string(docs::quoted(react_output)) + std::string(docs::quoted(observe_output))
                                 + std::string(docs::quoted(pole_output))))
        return 8;

    // Newton alone from 0 gives not_converged (Phase 2's prototype: 213 evaluations, its cap).
    auto const alone = rt::solve<rt::Newton>(fdf, 0.0);
    if (alone || alone.error().reason != rt::error::not_converged) return 1;
    // "Its steps go from 0 to 1 and back to 0, for ever": f(0) = 2 and f'(0) = -2, so the step from 0 is to exactly 1;
    // f(1) = 1 and f'(1) = 1, so the step from 1 is to exactly 0, every value exact in a double. So the reported points
    // alternate 0, 1, 0, ..., and fn is positive at both iterates of every step: no sign change. The run ends
    // not_converged at the cap, 4 times the 53 bits of a double, 212 steps without a sign change after the start, one
    // evaluation of fn each: 213 reports and 213 evaluations. The observed run returns what the unobserved one does.
    int calls = 0;
    int reports = 0;
    bool cycle = true;
    auto const counted = [&calls, &fdf](double t) {
        ++calls;
        return fdf(t);
    };
    auto const check = [&](rt::Step<double> const &s) {
        cycle = cycle && s.point == (reports % 2 == 0 ? 0.0 : 1.0) && s.f_lower > 0.0 && s.f_upper > 0.0;
        ++reports;
    };
    auto const observed = rt::solve<rt::Newton>(rt::observer(check), counted, 0.0);
    if (!(!observed && observed.error().reason == rt::error::not_converged && cycle && reports == 213 && calls == 213
          && points == 213 && n == alone))
        return 12;
    // The recovered root -1.769292354238631415 (mpmath) within abs_error + c: fn's rounding near the root (x * x,
    // * x; - 2 and + 2 exact) about 8e-16 over |f'| = 7.4, 1.1e-16, plus half an ulp of the root, 1.1e-16.
    if (!r || !(std::abs(r->value + 1.769292354238631415) <= r->abs_error + 2.5e-16)) return 2;
    if (!(x == r->value)) return 3;
    // Brent returns the pole (Phase 6's prototype: 55 evaluations). g's computed sign change lies exactly at the double
    // 1/3, since t - fl(1/3) is exact near it (Sterbenz), so the result is within abs_error of that double with no
    // further term; the test calls it a pole.
    if (!p || !(std::abs(p->value - 1.0 / 3.0) <= p->abs_error) || !looks_like_a_pole(g, *p)) return 4;

    // The test on docs/roots/PHASE1_API.md E's cases, where a test on |fn(value)| alone fails both ways:
    // a resonance whose |fn| at the well-conditioned root sqrt(2) is about 4e8, far above its size at the ends;
    auto const resonance = [](double t) {
        double const d = t * t - 2.0;
        return d / (d * d + 1e-24);
    };
    // Each result is first checked against its sign change, so that the test is not passed by a NaN or a stray point:
    // here sqrt(2), within abs_error + 8e-17 (t * t - 2 rounds by half an ulp of 2, over |d'| = 2.83) + 1.2e-16 (the
    // reference in a double).
    auto const r1 = rt::solve<rt::Brent>(resonance, rt::Bracket{.lower = 1.0, .upper = 2.0});
    if (!r1 || !(std::abs(r1->value - std::numbers::sqrt2) <= r1->abs_error + 8e-17 + 1.2e-16)) return 9;
    if (looks_like_a_pole(resonance, *r1)) return 5;
    // a pole whose |fn| is far below its size at the ends;
    auto const hidden = [](double t) {
        double const d = t - 1.0 / 3.0;
        return 1.0 / d + 1e20 * d * d * d;
    };
    // Its sign is d's, which is exact near fl(1/3) (Sterbenz): the pole is at that double.
    auto const r2 = rt::solve<rt::Brent>(hidden, rt::Bracket{.lower = 0.0, .upper = 1.0});
    if (!r2 || !(std::abs(r2->value - 1.0 / 3.0) <= r2->abs_error)) return 10;
    if (!looks_like_a_pole(hidden, *r2)) return 6;
    // a root at 1/3 whose |fn| at the ends is 2e-49, far below its size near the root.
    auto const narrow = [](double t) {
        double const d = t - 1.0 / 3.0;
        return d * std::exp(-1000.0 * d * d);
    };
    // Its sign is d's again (the exponential is positive), so the root is at fl(1/3).
    auto const r3 = rt::solve<rt::Brent>(narrow, rt::Bracket{.lower = 0.0, .upper = 1.0});
    if (!r3 || !(std::abs(r3->value - 1.0 / 3.0) <= r3->abs_error)) return 11;
    if (looks_like_a_pole(narrow, *r3)) return 7;

    // A failure inside a checked bracket holds the best point, worked out by hand. fn has a hole, NaN within 0.1 of
    // 0.5, and is t - 0.5 elsewhere. Bisection's first point is the midpoint of [0, 1], 0.5, where fn is not finite,
    // so the solve fails with non_finite while it holds the checked bracket [0, 1]. The best point is 0.5, and its
    // bound is 0.5, its distance to either end. 0, 1 and 0.5 are exact in a double, so the comparison is exact and
    // needs no tolerance. The sign change of fn as evaluated lies in the hole, between 0.4 and 0.6, within the bound.
    auto const hole = [](double t) {
        return std::abs(t - 0.5) < 0.1 ? std::numeric_limits<double>::quiet_NaN() : t - 0.5;
    };
    auto const held = rt::solve<rt::Bisection>(hole, rt::Bracket{.lower = 0.0, .upper = 1.0});
    if (!(held
          == std::unexpected(rt::Failure<double>{.reason = rt::error::non_finite,
                                                 .best = rt::Root<double>{.value = 0.5, .abs_error = 0.5}})))
        return 13;

    // When best is filled. "In a bracket, after any failure but no_sign_change, invalid_argument and fn not finite at
    // an end": Brent on 1/x - 1 over [0, 2], where 1/0 - 1 is infinite at the lower end, fails with non_finite and an
    // empty best (no_sign_change and invalid_argument are checked by roots_kepler.cpp, check 5, and
    // roots_tolerances.cpp, check 16).
    auto const at_end = rt::solve<rt::Brent>([](double t) { return 1.0 / t - 1.0; }, rt::Bracket{0.0, 2.0});
    if (!(at_end == std::unexpected(rt::Failure<double>{.reason = rt::error::non_finite, .best = std::nullopt})))
        return 14;
    // "From a guess, once two points showed one": the Newton cycle above never shows a sign change (fn > 0 at every
    // point), so its failure holds no best.
    if (!(!alone && !alone.error().best)) return 15;
    // A guess whose steps do show one: Newton from 0 on the hole above, with the slope 1/2 (exact is 1). Worked by
    // hand: fn(0) = -0.5, so the step from 0 is 0.5 / 0.5 = 1, where fn is 0.5 > 0: 0 and 1 bracket a sign change, and
    // the solve goes on inside [0, 1] until a point falls in the hole and gives non_finite. Its best is then a point
    // of [0, 1] with a bound of at most the width, 1, that covers the distance to the sign change, which lies in the
    // hole around 0.5; the bound is checked against 0.5, the hole's centre, as no tighter place is known.
    auto const hole_fdf = [&hole](double t) { return std::pair{hole(t), 0.5}; };
    auto const from_guess = rt::solve<rt::Newton>(hole_fdf, 0.0);
    if (from_guess || from_guess.error().reason != rt::error::non_finite || !from_guess.error().best) return 16;
    rt::Root<double> const best = *from_guess.error().best;
    bool const in_bracket = best.value >= 0.0 && best.value <= 1.0;
    if (!(in_bracket && best.abs_error <= 1.0 && best.abs_error >= std::abs(best.value - 0.5))) return 16;
    // The note: "A method's point exactly on a pole, where fn is infinite, gives non_finite instead of a result,
    // unless the bracket already meets the tolerance." Bisection on 1/(x - 0.5) over [0, 1]: fn is -2 at 0 and 2 at
    // 1, the midpoint 0.5 is exact and lands on the pole, where 1/0 is infinite; the best is the midpoint with its
    // distance to either end, 0.5, as in check 13.
    auto const on_pole = rt::solve<rt::Bisection>([](double t) { return 1.0 / (t - 0.5); }, rt::Bracket{0.0, 1.0});
    if (!(on_pole
          == std::unexpected(rt::Failure<double>{.reason = rt::error::non_finite,
                                                 .best = rt::Root<double>{.value = 0.5, .abs_error = 0.5}})))
        return 17;
    // "... unless the bracket already meets the tolerance": Bisection on 1/x over [-1, 1] with abs_tol = 1. The
    // bracket is 2 wide, at most 2 tol(0) = 2 (1 + 2 eps 0) = 2 at the start, so the solve returns the midpoint 0, the
    // pole, with half the width, 1, as its bound, and the method never evaluates it (solve's own evaluation at 0
    // before the split, infinite there, is skipped). Both numbers are exact, so no tolerance; the same case is pinned
    // in tests/test_roots_protocol.cpp ("roots:protocol").
    auto const reciprocal = [](double t) { return 1.0 / t; };
    auto const met = rt::solve<rt::Bisection>(reciprocal, rt::Bracket{-1.0, 1.0}, {.abs_tol = 1.0});
    if (!(met == rt::Root<double>{.value = 0.0, .abs_error = 1.0})) return 18;
    return 0;
}
