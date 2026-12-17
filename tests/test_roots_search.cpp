// search(fn, x0) in nxx::roots (Phase 5, docs/roots/PHASE5_API.md): an outward search for a bracket.
//
// Evaluation counts and bracket ends are asserted where no libm is involved (+ - * / and sqrt in double), against an
// independent Python implementation of the specification (.scratch/roots5/proto5d.py), assuming no FMA contraction
// in fn, as in Phases 2 to 4. The ends are written as hexadecimal literals, exactly as the prototype prints them.

#include "roots_check.hpp"

#include <doctest/doctest.h>

#include <cmath>
#include <array>
#include <compare>
#include <concepts>
#include <expected>
#include <limits>
#include <numbers>
#include <utility>

#if __has_include(<stdfloat>)
#include <stdfloat>
#endif

using namespace roots_check;

namespace {

    constexpr auto sq = [](double x) { return x * x - 2.0; };
    constexpr auto wal = [](double x) { return (x * x - 2.0) * x - 5.0; };
    constexpr auto reciprocal = [](double x) { return 1.0 / x - 1.0; };
    constexpr auto vdw = [](double v) { return 8.314 * 280.0 / (v - 4.27e-5) - 0.364 / (v * v) - 4e6; };
    // van der Waals with NaN outside its domain, v > b: the documented idiom.
    constexpr auto vdw_domain = [](double v) { return v > 4.27e-5 ? vdw(v) : dnan; };

    // search(fn, x0) with its evaluations counted.
    template<typename F>
    std::pair<std::expected<rt::Bracket<double>, rt::Failure<double>>, int> searched(F fn, double x0)
    {
        int n = 0;
        auto const b = rt::search(Counted<F>{ fn, &n }, x0);
        return { b, n };
    }

    // The bracket's ends are finite and in order, fn is finite at both, and its signs differ there (or it is 0 at one).
    template<typename F>
    bool sign_change(F const &fn, rt::Bracket<double> const &b)
    {
        double const lo = fn(b.lower);
        double const hi = fn(b.upper);
        bool const finite = nxx::math::isfinite(b.lower) && nxx::math::isfinite(b.upper) && nxx::math::isfinite(lo)
                            && nxx::math::isfinite(hi);
        return finite && b.lower <= b.upper && (lo == 0.0 || hi == 0.0 || (lo < 0.0) != (hi < 0.0));
    }

    // A real type whose denorm_min() is 0 and whose arithmetic flushes subnormal results to 0 (the standard says
    // denorm_min() is min() for a type without subnormals, but nxx::real does not require it).
    struct Flushed
    {
        double v = 0.0;

        constexpr Flushed() = default;
        constexpr Flushed(int i) : v(i) {} // cppcheck-suppress noExplicitConstructor // NOLINT(misc-explicit-constructor)
        constexpr explicit Flushed(double d) : v(d > -0x1p-1022 && d < 0x1p-1022 ? 0.0 : d) {}

        friend constexpr Flushed operator+(Flushed a, Flushed b) { return Flushed(a.v + b.v); }
        friend constexpr Flushed operator-(Flushed a, Flushed b) { return Flushed(a.v - b.v); }
        friend constexpr Flushed operator*(Flushed a, Flushed b) { return Flushed(a.v * b.v); }
        friend constexpr Flushed operator/(Flushed a, Flushed b) { return Flushed(a.v / b.v); }
        friend constexpr Flushed operator-(Flushed a) { return Flushed(-a.v); }
        friend constexpr auto operator<=>(Flushed, Flushed) = default;
    };

} // namespace

template<>
struct std::numeric_limits<Flushed> : std::numeric_limits<double>
{
    static constexpr Flushed epsilon() { return Flushed(std::numeric_limits<double>::epsilon()); }
    static constexpr Flushed max() { return Flushed((std::numeric_limits<double>::max)()); }
    static constexpr Flushed denorm_min() { return Flushed(0.0); }
};

static_assert(nxx::real<Flushed>);

// The independent reviews of Phase 5 (ff58d32).
// 1. The growth guard h <= max / (3/2) let 1.5 h overflow where the quotient rounds up: in std::float16_t the step
//    reached max / (3/2) = 43680 exactly, 1.5 h = 65520 rounded to infinity, and the search returned a bracket from
//    -infinity. Now the step grows only where 1.5 h fits, and -60000 lies beyond the largest step.
#ifdef __STDCPP_FLOAT16_T__
static_assert(rt::search([](std::float16_t x) { return x < std::float16_t(-60000) ? std::float16_t(-1) : std::float16_t(1); },
                  std::float16_t(11.3828125))
              == failed<std::float16_t>(rt::error::no_sign_change));
static_assert(rt::search([](std::float16_t x) { return x < std::float16_t(-60000) ? std::float16_t(-1) : std::float16_t(1); },
                  std::float16_t(2214))
              == failed<std::float16_t>(rt::error::no_sign_change));
#endif
// 2. With denorm_min() = 0, a first step |x0| / 50 that flushes to 0 stayed 0: now |x0|, which finds the root at 2 x0.
static_assert(rt::search([](Flushed x) { return x - Flushed(0x1p-1021); }, Flushed(0x1p-1022))
              == rt::Bracket<Flushed>{ .lower = Flushed(0x1p-1021), .upper = Flushed(0x1p-1021) });

// Constant evaluation in each type, and a domain edge (fn returns NaN explicitly: sqrt or log of a negative number is
// not a constant expression).
static_assert([] {
    auto const b = rt::search(sq, 1.0);
    return b && b->lower < sqrt2 && sqrt2 < b->upper;
}());
static_assert([] {
    auto const b = rt::search([](float x) { return x * x - 2.0f; }, 1.0f);
    return b && b->lower < std::numbers::sqrt2_v<float> && std::numbers::sqrt2_v<float> < b->upper;
}());
static_assert([] {
    auto const b = rt::search([](long double x) { return x * x - 2.0L; }, 1.0L);
    return b && b->lower < 1.41421356237309504880L && 1.41421356237309504880L < b->upper; // NOLINT(modernize-use-std-numbers): libc++'s is a double
}());
static_assert([] {
    auto const b = rt::search([](double x) { return x > 0.0 ? x * x - 1e-6 : dnan; }, 1.0);
    return b && b->lower < 1e-3 && 1e-3 < b->upper;
}());
// Every failure of search() holds no best (docs/PHASE10.1_API.md, Behaviour C), so each is compared as a whole.
// A start that is not finite is refused before fn is called (Behaviour A): invalid_argument, with the fn that a
// constant expression cannot call, so that these compile only because fn is not called. fn not finite at the start
// has called fn: non_finite.
static_assert(rt::search(uncallable, dnan) == failed(rt::error::invalid_argument));
static_assert(rt::search(uncallable, dinf) == failed(rt::error::invalid_argument));
static_assert(rt::search(uncallable, -dinf) == failed(rt::error::invalid_argument));
static_assert(rt::search([](double) { return dnan; }, 1.0) == failed(rt::error::non_finite));
static_assert(rt::search([](double) { return 1.0; }, 1.0) == failed(rt::error::no_sign_change));

// search() and solve() share their error type, so they compose (D-03): the bracket goes on to solve(), a failure of
// search() passes through. solve() is an overload set, so the composition takes a lambda. The root of x^2 - 2 is
// the closed form sqrt(2); fn's rounding moves its sign change by at most 8e-17 (Phase 1's accuracy term,
// test_roots_bracketing.cpp), and abs_error keeps the bound 2 tol(value) (roots_check.hpp).
static_assert([] {
    auto const r =
        rt::search(sq, 1.0).and_then([](rt::Bracket<double> const &b) { return rt::solve<rt::Brent>(sq, b); });
    return r && nxx::math::abs(r->value - sqrt2) <= r->abs_error + 8e-17 && r->abs_error <= 2.0 * default_tol(r->value);
}());
static_assert(rt::search([](double x) { return x * x + 1.0; }, 1.0)
                  .and_then([](rt::Bracket<double> const &b) { return rt::solve<rt::Brent>(sq, b); })
              == failed(rt::error::no_sign_change));

TEST_CASE("roots:search: evaluation counts and brackets in double")
{
    auto const check = [](auto const &fn, double x0, int count, double lower, double upper) {
        auto const [b, n] = searched(fn, x0);
        REQUIRE(b.has_value());
        CHECK(n == count);
        CHECK(b->lower == lower);
        CHECK(b->upper == upper);
    };
    check(sq, 1.0, 19, 0x1.577ae147ae148p+0, 0x1.833851eb851ecp+0);
    check(sq, 0.0, 24, -0x1.bade147ae147cp+0, -0x1.273eb851eb853p+0); // the step below comes first
    check(wal, 0.0, 27, 0x1.bade147ae147cp+0, 0x1.4c268f5c28f5dp+1);
    check(reciprocal, 3.0, 20, 0x1.63051eb851eb4p-1, 0x1.76570a3d70a3cp+0); // NOLINT(modernize-use-std-numbers): a recorded bracket bound, not ln 2 // growth 2 would step over root and pole
    check([](double x) { return x - 1e6; }, 1.0, 91, 0x1.6c705dd02fdeap+19, 0x1.11543e5c23e70p+20);
    check([](double x) { return x - 1e-300; }, 1.0, 22, -0x1.39f5c28f5c298p-3, 0x1.d95c28f5c28f0p-3);
    // The first step |x0| / 50 underflows to 0 here; it is denorm_min instead.
    check([](double x) { return x + 1e-300; }, dmin, 266, -0x1.724e945583547p-997, -0x1.edbe1b1caf1b4p-998);
    check([](double x) { return x - 1.0; }, dmax / 2, 22, -0x1.39f5c28f5c28cp+1020, 0x1.d95c28f5c28f8p+1020);
    // A domain edge at 0 approached by bisection.
    check([](double x) { return std::sqrt(x) - 1e-3; }, 1.0, 60, 0x1.3f3d70a0181f8p-22, 0x1.14a3d7094db60p-20);
    check(vdw, 1e-3, 20, 0x1.e4b87bdcf02fcp-13, 0x1.ff1950331e3a4p-12);
    // Finite below its co-volume b, van der Waals has a pole at b, which the search brackets.
    check(vdw, 1e-4, 20, 0x1.83c6c97d8cf3cp-16, 0x1.98e10cf5b1c88p-15);
    check(vdw, 5e-5, 12, 0x1.63baba7b9170ep-15, 0x1.78f68be2f7b18p-15);
    // With NaN at v <= b, the search approaches b and finds the root.
    check(vdw_domain, 1e-4, 29, 0x1.78f49491f2dc3p-12, 0x1.00808c8259e20p-11);
    check(vdw_domain, 5e-5, 33, 0x1.6689efd86a8fdp-12, 0x1.ff9804d983948p-12);

    // No sign change: two roots within one step, none, an even root, a root beyond the cap. 2 cap + 1 evaluations.
    for (auto const &[x0, fn] : { std::pair{ 100.0, +[](double x) { return x * x - 2.0; } },
             std::pair{ 1.0, +[](double x) { return x * x + 1.0; } },
             std::pair{ 0.0, +[](double x) { return (x - 1.0) * (x - 1.0); } },
             std::pair{ 1e-300, +[](double x) { return x - 1.0; } } }) {
        auto const [b, n] = searched(fn, x0);
        CHECK(b == failed(rt::error::no_sign_change));
        CHECK(n == 425);
    }
}

TEST_CASE("roots:search: libm, the composition and the edges")
{
    // A domain edge through libm's -inf and NaN: ln(x / 1e-12) from 1.
    auto const ln = [](double x) { return std::log(x / 1e-12); };
    auto const b = rt::search(ln, 1.0);
    REQUIRE(b.has_value());
    CHECK(b->lower < 1e-12);
    CHECK(1e-12 < b->upper);
    CHECK(sign_change(ln, *b));

    // The composition with solve: the root (Phase 1's accuracy term for x^2 - 2), and an error passing through.
    auto const solved = [](auto const &fn, double x0) {
        return rt::search(fn, x0).and_then([&](rt::Bracket<double> br) { return rt::solve<rt::Brent>(fn, br); });
    };
    CHECK(brackets(solved(sq, 1.0), sqrt2, 8e-17));
    CHECK(solved([](double x) { return x * x + 1.0; }, 1.0) == failed(rt::error::no_sign_change));

    // fn exactly 0 at x0: {x0, x0}, which solve returns at once.
    auto const at_root = rt::search([](double x) { return x - 2.0; }, 2.0);
    CHECK(at_root == rt::Bracket<double>{ 2.0, 2.0 });
    CHECK(rt::solve<rt::Brent>([](double x) { return x - 2.0; }, *at_root) == rt::Root<double>{ 2.0, default_tol(2.0) });

    // x0 not finite is refused before fn is called: invalid_argument (the six types and the count of fn's calls are
    // in "roots:search: refusals"). fn(x0) not finite has called fn once: non_finite. Neither holds a best.
    CHECK(rt::search(sq, dinf) == failed(rt::error::invalid_argument));
    auto const [outside, n_outside] = searched([](double x) { return std::log(x); }, -1.0);
    CHECK(outside == failed(rt::error::non_finite));
    CHECK(n_outside == 1);

    // x0 at +-max: no overflow. No step passes max; from max the largest step is 0.77 max (max / 50 1.5^9), so the
    // search reaches down to 0.23 max: roots at max / 2 and max / 4 are found, one at 1 is not.
    auto const half = [](double x) { return x - dmax / 2.0; };
    auto const neg_half = [](double x) { return x + dmax / 2.0; };
    auto const from_max = rt::search(half, dmax);
    auto const from_min = rt::search(neg_half, -dmax);
    REQUIRE(from_max.has_value());
    REQUIRE(from_min.has_value());
    CHECK(sign_change(half, *from_max));
    CHECK(sign_change(neg_half, *from_min));
    auto const quarter = [](double x) { return x - dmax / 4.0; };
    auto const from_max_quarter = rt::search(quarter, dmax);
    REQUIRE(from_max_quarter.has_value());
    CHECK(sign_change(quarter, *from_max_quarter));
    CHECK(rt::search([](double x) { return x - 1.0; }, dmax) == failed(rt::error::no_sign_change));

    // A tuple fn gives the value fn's bracket.
    auto const pair_fn = [](double x) { return std::pair{ (x * x - 2.0) * x - 5.0, 3.0 * x * x - 2.0 }; };
    CHECK(rt::search(pair_fn, 0.0) == rt::search(wal, 0.0));
}

TEST_CASE("roots:search: multiprecision types")
{
    auto const check = []<typename T>(T const & /*zero*/) {
        T const s2 = from_string<T>(sqrt2_70);
        auto const b = rt::search([](T const &x) { return T(x * x - 2); }, T(1));
        REQUIRE(b.has_value());
        CHECK(b->lower < s2);
        CHECK(s2 < b->upper);
    };
    check(bin50_et{});
    check(dec50{});

    // The cap in cpp_bin_float_50: 4 x 168 = 672 steps, 2 x 672 + 1 evaluations.
    int n = 0;
    auto const none = rt::search(
        [&n](bin50 const &x) {
            ++n;
            return bin50(x * x + 1);
        },
        bin50(1));
    CHECK(none == failed<bin50>(rt::error::no_sign_change));
    CHECK(n == 1345);
}

// What search() refuses before fn is called, in the six types (docs/PHASE10.1_API.md, Behaviour A): a start that is
// not finite. It is invalid_argument with no best. The reference is the rule, not a number. fn counts its calls,
// which stay 0: a refusal comes before the first call of fn, which is what invalid_argument means.
TEST_CASE_TEMPLATE("roots:search: refusals", T, float, double, long double, bin50, bin50_et, dec50)
{
    T const nan = std::numeric_limits<T>::quiet_NaN();
    T const inf = std::numeric_limits<T>::infinity();
    int calls = 0;
    CountedSquareMinus2<T> const fn{ &calls };
    auto const refused = failed<T>(rt::error::invalid_argument);
    CHECK(rt::search(fn, nan) == refused);
    CHECK(rt::search(fn, inf) == refused);
    CHECK(rt::search(fn, T(-inf)) == refused);
    CHECK(calls == 0);
}

// The error type of every public solve() and search() overload (docs/PHASE10.1_API.md, D-03): solve() returns
// std::expected<Root<T>, Failure<T>> and search() std::expected<Bracket<T>, Failure<T>>, in every form: a bracket, a
// guess, an observer, a method as a value, fn giving its derivatives, and separate derivative callables, each with
// and without a Criteria. The checks are on the declared return types (decltype, nothing is run), in double, float
// and long double. The run-time case repeats them and runs four calls on x^2 - 2 (root sqrt 2, closed form): a
// solve() and a search() that succeed, and one refusal of each through the error channel.
namespace {

    template<typename T>
    struct Poly
    {
        constexpr T operator()(T x) const { return x * x - T(2); }
    };

    template<typename T>
    struct PolyD
    {
        constexpr std::pair<T, T> operator()(T x) const { return { x * x - T(2), T(2) * x }; }
    };

    template<typename T>
    struct PolyDD
    {
        constexpr std::array<T, 3> operator()(T x) const { return { x * x - T(2), T(2) * x, T(2) }; }
    };

    template<typename T>
    struct Slope
    {
        constexpr T operator()(T x) const { return T(2) * x; }
    };

    template<typename T>
    struct Curve
    {
        constexpr T operator()(T /*x*/) const { return T(2); }
    };

    struct Watch
    {
        template<typename S>
        constexpr void operator()(S const & /*state*/) const
        {}
    };

    template<typename T>
    using Solved = std::expected<rt::Root<T>, rt::Failure<T>>;
    template<typename T>
    using Searched = std::expected<rt::Bracket<T>, rt::Failure<T>>;

    // One variable per overload of solve() in roots.hpp (twelve) and search() (one).
    template<typename T>
    inline constexpr bool bracket_named = std::same_as<decltype(rt::solve<rt::Brent>(Poly<T>{}, rt::Bracket<T>{})),
        Solved<T>>;
    template<typename T>
    inline constexpr bool bracket_named_criteria = std::same_as<
        decltype(rt::solve<rt::Brent>(Poly<T>{}, rt::Bracket<T>{}, rt::Criteria<T>{})),
        Solved<T>>;
    template<typename T>
    inline constexpr bool bracket_value = std::same_as<decltype(rt::solve(rt::Brent{}, Poly<T>{}, rt::Bracket<T>{})),
        Solved<T>>;
    template<typename T>
    inline constexpr bool bracket_observed = std::same_as<
        decltype(rt::solve<rt::Brent>(rt::observer(Watch{}), Poly<T>{}, rt::Bracket<T>{})),
        Solved<T>>;
    template<typename T>
    inline constexpr bool bracket_value_observed = std::same_as<
        decltype(rt::solve(rt::Brent{}, rt::observer(Watch{}), Poly<T>{}, rt::Bracket<T>{})),
        Solved<T>>;
    template<typename T>
    inline constexpr bool guess_named = std::same_as<decltype(rt::solve<rt::Secant>(Poly<T>{}, T(1))), Solved<T>>;
    template<typename T>
    inline constexpr bool guess_named_criteria = std::same_as<
        decltype(rt::solve<rt::Secant>(Poly<T>{}, T(1), rt::Criteria<T>{})),
        Solved<T>>;
    template<typename T>
    inline constexpr bool guess_value = std::same_as<decltype(rt::solve(rt::Secant{}, Poly<T>{}, T(1))), Solved<T>>;
    template<typename T>
    inline constexpr bool guess_observed = std::same_as<
        decltype(rt::solve<rt::Secant>(rt::observer(Watch{}), Poly<T>{}, T(1))),
        Solved<T>>;
    template<typename T>
    inline constexpr bool guess_value_observed = std::same_as<
        decltype(rt::solve(rt::Secant{}, rt::observer(Watch{}), Poly<T>{}, T(1))),
        Solved<T>>;
    template<typename T>
    inline constexpr bool newton_separate_bracket = std::same_as<
        decltype(rt::solve<rt::Newton>(Poly<T>{}, Slope<T>{}, rt::Bracket<T>{})),
        Solved<T>>;
    template<typename T>
    inline constexpr bool newton_separate_guess = std::same_as<
        decltype(rt::solve<rt::Newton>(Poly<T>{}, Slope<T>{}, T(1))),
        Solved<T>>;
    template<typename T>
    inline constexpr bool halley_separate_bracket = std::same_as<
        decltype(rt::solve<rt::Halley>(Poly<T>{}, Slope<T>{}, Curve<T>{}, rt::Bracket<T>{})),
        Solved<T>>;
    template<typename T>
    inline constexpr bool halley_separate_guess = std::same_as<
        decltype(rt::solve<rt::Halley>(Poly<T>{}, Slope<T>{}, Curve<T>{}, T(1), rt::Criteria<T>{})),
        Solved<T>>;
    template<typename T>
    inline constexpr bool newton_joined_guess = std::same_as<decltype(rt::solve<rt::Newton>(PolyD<T>{}, T(1))),
        Solved<T>>;
    template<typename T>
    inline constexpr bool halley_joined_bracket = std::same_as<
        decltype(rt::solve<rt::Halley>(PolyDD<T>{}, rt::Bracket<T>{})),
        Solved<T>>;
    template<typename T>
    inline constexpr bool search_guess = std::same_as<decltype(rt::search(Poly<T>{}, T(1))), Searched<T>>;

    template<typename T>
    inline constexpr bool every_overload = bracket_named<T> && bracket_named_criteria<T> && bracket_value<T>
                                           && bracket_observed<T> && bracket_value_observed<T> && guess_named<T>
                                           && guess_named_criteria<T> && guess_value<T> && guess_observed<T>
                                           && guess_value_observed<T> && newton_separate_bracket<T>
                                           && newton_separate_guess<T> && halley_separate_bracket<T>
                                           && halley_separate_guess<T>;

    static_assert(bracket_named<double> && bracket_named_criteria<double> && bracket_value<double>);
    static_assert(bracket_observed<double> && bracket_value_observed<double>);
    static_assert(guess_named<double> && guess_named_criteria<double> && guess_value<double>);
    static_assert(guess_observed<double> && guess_value_observed<double>);
    static_assert(newton_separate_bracket<double> && newton_separate_guess<double>);
    static_assert(halley_separate_bracket<double> && halley_separate_guess<double>);
    static_assert(newton_joined_guess<double> && halley_joined_bracket<double> && search_guess<double>);
    static_assert(every_overload<float> && newton_joined_guess<float> && halley_joined_bracket<float>);
    static_assert(search_guess<float>);
    static_assert(every_overload<long double> && newton_joined_guess<long double>);
    static_assert(halley_joined_bracket<long double> && search_guess<long double>);

} // namespace

TEST_CASE_TEMPLATE("roots: every solve and search overload has Failure<T> as its error type", T, float, double, long double)
{
    CHECK(every_overload<T>);
    CHECK(newton_joined_guess<T>);
    CHECK(halley_joined_bracket<T>);
    CHECK(search_guess<T>);

    // Run each family once: a Failure<T> or a Root<T>, as the declared type says; sqrt 2 lies in [1, 2].
    rt::Bracket<T> const ends{ T(1), T(2) };
    // The default criteria (rel_tol 2 eps) put the root within about 2 tol(x) = 6 eps of sqrt 2, so |r^2 - 2| is
    // about 2.83 * 6 eps plus the rounding of r * r - 2, under 30 eps: 4e-6 in float. 1e-3 only checks the value.
    T const tol = T(1) / T(1000);
    Solved<T> const r = rt::solve<rt::Brent>(Poly<T>{}, ends);
    REQUIRE(r.has_value());
    CHECK(nxx::math::abs(r->value * r->value - T(2)) < tol);
    Searched<T> const s = rt::search(Poly<T>{}, T(1));
    REQUIRE(s.has_value());
    // The error channel: a bracket without a sign change gives a Failure<T> with that reason.
    Solved<T> const bad = rt::solve<rt::Brent>(Poly<T>{}, rt::Bracket<T>{ T(2), T(3) });
    REQUIRE_FALSE(bad.has_value());
    CHECK(bad.error().reason == rt::error::no_sign_change);
    Searched<T> const none = rt::search(Poly<T>{}, std::numeric_limits<T>::quiet_NaN());
    REQUIRE_FALSE(none.has_value());
    CHECK(none.error().reason == rt::error::invalid_argument);
}
