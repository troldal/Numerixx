// nxx::deriv::derivative_of (docs/roots/PHASE3_API.md): a derivative as a callable. Its call operator forwards to the
// implementation behind derivative<M, N>(fn, x) without branching on M, N or T, so the tests compare the two bit for
// bit on a few methods and orders, and check what is its own: the copy of fn, its constness and the constraint. With
// options (docs/PHASE10.1_API.md, Behaviour E) it stores a copy of them too, and its call is derivative() with the
// stored step converted to the type of x.

#include <numerixx/deriv.hpp>

#include "deriv_check.hpp"
#include "silence.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>

#include <doctest/doctest.h>

#include <cmath>
#include <concepts>
#include <expected>
#include <functional>
#include <limits>
#include <string>
#include <type_traits>
#include <typeinfo>
#include <utility>

namespace mp = boost::multiprecision;

using bin50 = mp::cpp_bin_float_50;
using bin50_et = mp::number<mp::cpp_bin_float<50>, mp::et_on>;
using dec50 = mp::cpp_dec_float_50;

using nxx::deriv::Central;
using nxx::deriv::derivative;
using nxx::deriv::derivative_of;
using nxx::deriv::Estimate;
using nxx::deriv::Failure;
using nxx::deriv::Forward;
using nxx::deriv::Options;
using nxx::deriv::Ridders;

namespace {

    constexpr auto cube = [](double x) { return x * x * x - 2.0 * x; };

    constexpr double cube_free(double x) { return x * x * x - 2.0 * x; }

    // A function object whose parameter can be changed after derivative_of has copied it.
    struct Scaled
    {
        double k;
        constexpr double operator()(double x) const { return k * x * x; }
    };

    // Callable with float only: a double argument selects the deleted template.
    struct OnlyFloat
    {
        float operator()(float x) const { return x; }
        template<typename U>
        float operator()(U) const = delete;
    };

    auto outlived()
    {
        double const k = 3.0;
        return derivative_of([k](double x) { return k * x * x; }); // the lambda, and k with it, is copied
    }

} // namespace

// The same result as derivative<M, N>(fn, x), bit for bit, the whole std::expected: the order passes through (an
// integer or an order), and so does Ridders' error estimate.
// derivative_of(fn) is f' by Central<2>, as the example in its comment (deriv.hpp) says.
static_assert(derivative_of(cube)(1.5) == derivative(cube, 1.5));
static_assert(derivative_of<Central<2>, nxx::deriv::order::second>(cube)(1.5)
              == derivative<Central<2>, nxx::deriv::order::second>(cube, 1.5));
static_assert(derivative_of<Ridders>(cube)(1.5) == derivative<Ridders>(cube, 1.5));
static_assert(derivative_of<Ridders>(cube)(1.5)->abs_error.has_value());
static_assert(derivative_of(cube_free)(1.5) == derivative(cube_free, 1.5)); // a free function, stored as a pointer
// A failure is the same Failure: x not finite is refused before fn is called, as invalid_argument with no best.
static_assert(deriv_check::failed(derivative_of(cube)(std::numeric_limits<double>::infinity()),
                                  nxx::deriv::error::invalid_argument));
static_assert(derivative_of(cube)(std::numeric_limits<double>::infinity())
              == derivative(cube, std::numeric_limits<double>::infinity()));
static_assert(deriv_check::failed(derivative_of<Ridders>(deriv_check::uncallable<double>)(
                                      std::numeric_limits<double>::quiet_NaN()),
                                  nxx::deriv::error::invalid_argument));
// The callable returns derivative()'s type, with the module's Failure as the error (D-01).
static_assert(std::same_as<decltype(derivative_of<Ridders>(cube)(1.5)),
                           std::expected<nxx::deriv::Estimate<double>, nxx::deriv::Failure<double>>>);

// The copy: a struct changed after derivative_of does not change the callable's result; std::ref shares it.
namespace {
    constexpr bool copies()
    {
        Scaled s{ 2.0 };
        auto const copied = derivative_of(s);
        auto const shared = derivative_of(std::ref(s));
        s.k = 3.0;
        return copied(1.0) == derivative(Scaled{ 2.0 }, 1.0) && shared(1.0) == derivative(Scaled{ 3.0 }, 1.0);
    }

    // A lambda capturing a local by reference, in constant evaluation: the reference is copied, the local shared.
    constexpr bool counts()
    {
        int n = 0;
        auto const d = derivative_of([&n](double x) {
            ++n;
            return x * x;
        });
        return d(1.0).has_value() && n == 2; // Central<2>'s two nodes
    }
} // namespace
static_assert(copies());
static_assert(counts());

// Constness as std::bind_front: a mutable fn's copy is callable through a non-const callable, not a const one.
using Mutable = decltype(derivative_of([k = 1.0](double x) mutable {
    k += 1.0;
    return k * x;
}));
static_assert(std::is_invocable_v<Mutable &, double const &>);
static_assert(!std::is_invocable_v<Mutable const &, double const &>);
static_assert(std::is_invocable_v<decltype(derivative_of(cube)) const &, double const &>);

// The independent review of Phase 3: a fn whose copy constructor is explicit, which std::constructible_from admits,
// is copied by direct-initialisation (an aggregate's member was copy-initialised, and failed to compile).
namespace {
    struct ExplicitCopy // NOLINT(cppcoreguidelines-special-member-functions): the explicit copy is the case under test
    {
        constexpr ExplicitCopy() = default;
        constexpr explicit ExplicitCopy(ExplicitCopy const &) = default; // NOLINT(misc-explicit-constructor)
        constexpr double operator()(double x) const { return x * x; }
    };
} // namespace
static_assert([] {
    ExplicitCopy const f;
    return derivative_of(f)(3.0) == derivative(f, 3.0);
}());

// The constraint: a method and an order derivative accepts; a T fn accepts (the table's integers:
// test_deriv_callables).
template<typename M, auto N>
constexpr bool makes = requires { derivative_of<M, N>(cube); };
static_assert(makes<Central<2>, 1> && makes<Ridders, 4> && makes<Central<2>, nxx::deriv::order::third>);
static_assert(!makes<double, 1> && !makes<Central<2>, 0> && !makes<Central<2>, 5>);
static_assert(!std::is_invocable_v<decltype(derivative_of(cube)) const &, std::string const &>);
static_assert(!std::is_invocable_v<decltype(derivative_of(OnlyFloat{})) const &, double const &>);
static_assert(std::is_invocable_v<decltype(derivative_of(OnlyFloat{})) const &, float const &>);

TEST_CASE("deriv:of: the same result as derivative")
{
    CHECK(derivative_of(cube)(1.5) == derivative(cube, 1.5));
    CHECK(derivative_of<Central<2>, nxx::deriv::order::second>(cube)(1.5)
          == derivative<Central<2>, nxx::deriv::order::second>(cube, 1.5));
    CHECK(derivative_of<Ridders>(cube)(1.5) == derivative<Ridders>(cube, 1.5));
    // f'' by Ridders, the second line of the example in derivative_of's comment (deriv.hpp): the same result as
    // derivative, and the second derivative, 6 x = 9 at 1.5, not the first, 6.75, within 6 times its estimate (the
    // rule of test_ridders.cpp).
    auto const second = derivative_of<Ridders, nxx::deriv::order::second>(cube)(1.5);
    CHECK(second == derivative<Ridders, nxx::deriv::order::second>(cube, 1.5));
    REQUIRE((second && second->abs_error));
    CHECK(std::abs(second->value - 9.0) <= 6 * *second->abs_error);

    // libm: the same calls in the same order, so the same values.
    auto const lg = [](double x) { return std::log(x); };
    CHECK(derivative_of<Ridders>(lg)(2.0) == derivative<Ridders>(lg, 2.0));
    // A failure: the stencil at 0 evaluates log(-h), NaN.
    CHECK(deriv_check::failed(derivative_of(lg)(0.0), nxx::deriv::error::non_finite));
    CHECK(deriv_check::failed(derivative(lg, 0.0), nxx::deriv::error::non_finite));

    auto const big = [](bin50 const &x) { return bin50(x * x * x); };
    CHECK(derivative_of(big)(bin50(1.5)) == derivative(big, bin50(1.5)));

    // A float second derivative through derivative_of: no deprecation warning (this file builds with warnings as
    // errors), and the same value as derivative's, which warns.
    auto const fc = [](float x) { return x * x * x; };
    auto const d2 = derivative_of<Central<2>, 2>(fc)(1.5f);
    REQUIRE(d2.has_value());
    CHECK(d2->value == doctest::Approx(9.0).epsilon(1e-2)); // float's f'' by Central<2>: about 1e-3 relative
}

TEST_CASE("deriv:of: the copy of fn")
{
    CHECK(copies());
    CHECK(counts());

    auto const d = outlived(); // the lambda's scope has ended
    auto const r = d(2.0);
    REQUIRE(r.has_value());
    // 6x at 2. Central<2> is exact on a quadratic, and the actual node distance absorbs the nodes' rounding, so only
    // fn's rounding remains: (3 x) x near 12 rounds twice, at most 1.8e-15 per value, 3.6e-15 for the difference,
    // over the distance 2h = 4 eps^(1/3) = 2.4e-5: 1.5e-10.
    CHECK(std::abs(r->value - 12.0) <= 1.5e-10);

    // A mutable fn through a non-const callable: its copy's state changes, the original's does not.
    int n = 0;
    auto counter = [&n, calls = 0](double x) mutable {
        ++calls;
        n = calls;
        return x;
    };
    auto copy = derivative_of(counter);
    CHECK(copy(1.0).has_value());
    CHECK(copy(1.0).has_value());
    CHECK(n == 4); // the copy's own count, two nodes per call
    counter(1.0);
    CHECK(n == 1); // the original's count was never touched
}

// derivative_of with options (D-14; docs/PHASE10.1_API.md, Behaviour E). The callable stores a copy of the options,
// and its call at an x of type T is derivative<M, N>(fn, x, {.step = T(h)}) for the stored step h, bit for bit. The
// stored type S is the argument of an Options<S>, and long double for a braced list or none (Q2).
static_assert(std::same_as<decltype(derivative_of(cube, { .step = 0.5 })), decltype(derivative_of(cube))>);
static_assert(std::same_as<decltype(derivative_of(cube, { .step = 0.5F })),
                           decltype(derivative_of(cube, Options<long double>{}))>);
static_assert(!std::same_as<decltype(derivative_of(cube, Options<double>{})), decltype(derivative_of(cube))>);

// In constant evaluation, on dyadic numbers: x^3 - 2x at 1 by Central<2> with h = 1/4 is 3 x^2 - 2 + h^2 = 1.0625,
// exactly. The callable gives that and what the direct call gives, with a braced step and with the type named.
static_assert(derivative_of(cube, { .step = 0.25 })(1.0) == 1.0625);
static_assert(derivative_of(cube, { .step = 0.25 })(1.0) == derivative(cube, 1.0, { .step = 0.25 }));
static_assert(derivative_of(cube, Options<double>{ .step = 0.25 })(1.0) == derivative(cube, 1.0, { .step = 0.25 }));
static_assert(derivative_of<Ridders>(cube, { .step = 0.25 })(1.5) == derivative<Ridders>(cube, 1.5, { .step = 0.25 }));
static_assert(derivative_of<Ridders, 2>(cube, { .step = 0.25 })(1.5)
              == derivative<Ridders, 2>(cube, 1.5, { .step = 0.25 }));
// A stored float step at a double x, and a float second derivative through the callable: neither warns (this file
// builds with warnings as errors), since the step is converted explicitly and the callable never names derivative().
static_assert(derivative_of(cube, Options<float>{ .step = 0.25F })(1.0) == 1.0625);
static_assert(derivative_of<Central<2>, 2>(cube, { .step = 0.25F })(1.0F).has_value());
// A refusal is the direct call's: a stored step that is not positive, before fn is called.
static_assert(deriv_check::failed(derivative_of(deriv_check::uncallable<double>, { .step = 0.0 })(1.0),
                                  nxx::deriv::error::invalid_argument));

namespace {

    // t^3 in every real type, returning T and not an expression: one callable for an x of any type.
    struct Cubed
    {
        template<typename T>
        constexpr T operator()(T const &t) const
        { return T(t * t * t); }
    };

    // The result of a callable against the direct call's and against the closed form, for t^3 at x = 3/2 with the
    // step h (a third or a quarter): bit for bit the direct call's (operator== on the std::expected compares the
    // value and the error estimate), and within the tolerance of what the rule gives in exact arithmetic:
    // - Central<2>, f': ((x + h)^3 - (x - h)^3) / 2h = 3 x^2 + h^2;
    // - Forward<2>, f': (-3 f(x) + 4 f(x + h) - f(x + 2h)) / 2h = 3 x^2 - 2 h^2;
    // - Central<2> and Forward<2>, f'': 6 x exactly, since their error terms hold the fourth derivative, which is 0;
    // - Ridders: 3 x^2 and 6 x within 6 times the estimate, the rule of test_ridders.cpp.
    // The stencils' tolerance: a point up to x + 3h = 5/2 is rounded by at most eps, which moves t^3 by at most
    // 3 (5/2)^2 eps < 19 eps, and t^3, at most 125/8, is rounded twice, by at most 16 eps: 35 eps a value. The
    // weights' absolute sum is at most 8 for f' and 12 for f'', the divisor at least 2h = 1/2 and h^2 = 1/16:
    // 8 * 35 / (1/2) = 560 eps and 12 * 35 * 16 = 6720 eps, so 1024 eps for f' and 8192 eps for f''.
    template<typename M, int N, typename T>
    bool matches(std::expected<Estimate<T>, Failure<T>> const &from_callable,
                 std::expected<Estimate<T>, Failure<T>> const &direct, T const &h)
    {
        using std::abs;
        if (!from_callable.has_value() || !(from_callable == direct)) return false;
        T const x = T(T(3) / T(2));
        T const eps = std::numeric_limits<T>::epsilon();
        T const exact = N == 1 ? T(T(3) * x * x) : T(T(6) * x);
        if constexpr (std::same_as<M, Ridders>) {
            return from_callable->abs_error.has_value()
                   && abs(T(from_callable->value - exact)) <= T(T(6) * *from_callable->abs_error);
        } else {
            // What the rule adds to f' in exact arithmetic: h^2 for Central<2>, -2 h^2 for Forward<2>.
            T const first = std::same_as<M, Central<2>> ? T(h * h) : T(T(-2) * h * h);
            T const truncation = N == 2 ? T(0) : first;
            T const tolerance = T(T(N == 1 ? 1024 : 8192) * eps);
            return abs(T(from_callable->value - T(exact + truncation))) <= tolerance;
        }
    }

    // The spellings of the options, for the method M and the order N at an x of type T: none, a double literal in
    // braces, a braced step of each built-in type (a third in each), and Options<T> with a third in T. Not for float
    // above f', whose direct call selects the overload that warns: float_above_first() spells those out.
    template<typename M, int N, typename T>
    void same_as_direct()
    {
        CAPTURE(typeid(M).name());
        CAPTURE(N);
        CAPTURE(typeid(T).name());
        Cubed const fn;
        T const x = T(T(3) / T(2));
        float const hf = 1.0F / 3.0F;
        double const hd = 1.0 / 3.0;
        long double const hl = 1.0L / 3.0L;
        T const h = T(T(1) / T(3));
        CHECK(derivative_of<M, N>(fn)(x) == derivative<M, N>(fn, x));
        CHECK(matches<M, N, T>(derivative_of<M, N>(fn, { .step = 0.25 })(x),
                               derivative<M, N>(fn, x, { .step = T(0.25) }), T(0.25)));
        CHECK(matches<M, N, T>(derivative_of<M, N>(fn, { .step = hf })(x), derivative<M, N>(fn, x, { .step = T(hf) }),
                               T(hf)));
        CHECK(matches<M, N, T>(derivative_of<M, N>(fn, { .step = hd })(x), derivative<M, N>(fn, x, { .step = T(hd) }),
                               T(hd)));
        CHECK(matches<M, N, T>(derivative_of<M, N>(fn, { .step = hl })(x), derivative<M, N>(fn, x, { .step = T(hl) }),
                               T(hl)));
        CHECK(matches<M, N, T>(derivative_of<M, N>(fn, Options<T>{ .step = h })(x),
                               derivative<M, N>(fn, x, { .step = h }), h));
    }

    template<int N, typename T>
    void same_as_direct_for_methods()
    {
        same_as_direct<Central<2>, N, T>();
        same_as_direct<Forward<2>, N, T>();
        same_as_direct<Ridders, N, T>();
    }

    // float above f': the direct call selects the overload that warns, which a call inside a template cannot silence
    // (silence.hpp), so the spellings of same_as_direct() are written out for the three methods.
    NUMERIXX_SILENCE_BEGIN
    void float_above_first()
    {
        Cubed const fn;
        float const x = 1.5F;
        float const hf = 1.0F / 3.0F;
        double const hd = 1.0 / 3.0;
        long double const hl = 1.0L / 3.0L;

        CHECK(derivative_of<Central<2>, 2>(fn)(x) == derivative<Central<2>, 2>(fn, x));
        CHECK(matches<Central<2>, 2, float>(derivative_of<Central<2>, 2>(fn, { .step = 0.25 })(x),
                                            derivative<Central<2>, 2>(fn, x, { .step = 0.25F }), 0.25F));
        CHECK(matches<Central<2>, 2, float>(derivative_of<Central<2>, 2>(fn, { .step = hf })(x),
                                            derivative<Central<2>, 2>(fn, x, { .step = hf }), hf));
        CHECK(matches<Central<2>, 2, float>(derivative_of<Central<2>, 2>(fn, { .step = hd })(x),
                                            derivative<Central<2>, 2>(fn, x, { .step = float(hd) }), float(hd)));
        CHECK(matches<Central<2>, 2, float>(derivative_of<Central<2>, 2>(fn, { .step = hl })(x),
                                            derivative<Central<2>, 2>(fn, x, { .step = float(hl) }), float(hl)));
        CHECK(matches<Central<2>, 2, float>(derivative_of<Central<2>, 2>(fn, Options<float>{ .step = hf })(x),
                                            derivative<Central<2>, 2>(fn, x, { .step = hf }), hf));

        CHECK(derivative_of<Forward<2>, 2>(fn)(x) == derivative<Forward<2>, 2>(fn, x));
        CHECK(matches<Forward<2>, 2, float>(derivative_of<Forward<2>, 2>(fn, { .step = 0.25 })(x),
                                            derivative<Forward<2>, 2>(fn, x, { .step = 0.25F }), 0.25F));
        CHECK(matches<Forward<2>, 2, float>(derivative_of<Forward<2>, 2>(fn, { .step = hf })(x),
                                            derivative<Forward<2>, 2>(fn, x, { .step = hf }), hf));
        CHECK(matches<Forward<2>, 2, float>(derivative_of<Forward<2>, 2>(fn, { .step = hd })(x),
                                            derivative<Forward<2>, 2>(fn, x, { .step = float(hd) }), float(hd)));
        CHECK(matches<Forward<2>, 2, float>(derivative_of<Forward<2>, 2>(fn, { .step = hl })(x),
                                            derivative<Forward<2>, 2>(fn, x, { .step = float(hl) }), float(hl)));
        CHECK(matches<Forward<2>, 2, float>(derivative_of<Forward<2>, 2>(fn, Options<float>{ .step = hf })(x),
                                            derivative<Forward<2>, 2>(fn, x, { .step = hf }), hf));

        CHECK(derivative_of<Ridders, 2>(fn)(x) == derivative<Ridders, 2>(fn, x));
        CHECK(matches<Ridders, 2, float>(derivative_of<Ridders, 2>(fn, { .step = 0.25 })(x),
                                         derivative<Ridders, 2>(fn, x, { .step = 0.25F }), 0.25F));
        CHECK(matches<Ridders, 2, float>(derivative_of<Ridders, 2>(fn, { .step = hf })(x),
                                         derivative<Ridders, 2>(fn, x, { .step = hf }), hf));
        CHECK(matches<Ridders, 2, float>(derivative_of<Ridders, 2>(fn, { .step = hd })(x),
                                         derivative<Ridders, 2>(fn, x, { .step = float(hd) }), float(hd)));
        CHECK(matches<Ridders, 2, float>(derivative_of<Ridders, 2>(fn, { .step = hl })(x),
                                         derivative<Ridders, 2>(fn, x, { .step = float(hl) }), float(hl)));
        CHECK(matches<Ridders, 2, float>(derivative_of<Ridders, 2>(fn, Options<float>{ .step = hf })(x),
                                         derivative<Ridders, 2>(fn, x, { .step = hf }), hf));
    }
    NUMERIXX_SILENCE_END

} // namespace

// The constraint of the call (Behaviour E): the stored step must convert to the type of x implicitly, as the step of
// derivative(fn, x, {.step = s}) must. A stored multiprecision step is not callable at a double or a float x, and is
// at an x of its own type; a built-in step is callable at every x. Over plain calls, never over a braced list.
using StoredBin = decltype(derivative_of(Cubed{}, Options<bin50>{}));
using StoredDec = decltype(derivative_of(Cubed{}, Options<dec50>{}));
using StoredDefault = decltype(derivative_of(Cubed{}));
static_assert(!std::invocable<StoredBin const &, double const &> && !std::invocable<StoredBin const &, float const &>);
static_assert(!std::invocable<StoredDec const &, double const &> && !std::invocable<StoredDec const &, float const &>);
static_assert(std::invocable<StoredBin const &, bin50 const &> && std::invocable<StoredDec const &, dec50 const &>);
static_assert(std::invocable<StoredDefault const &, float const &>);
static_assert(std::invocable<StoredDefault const &, double const &>);
static_assert(std::invocable<StoredDefault const &, bin50 const &>);
static_assert(std::invocable<StoredDefault const &, bin50_et const &>);
static_assert(std::invocable<StoredDefault const &, dec50 const &>);
static_assert(std::invocable<decltype(derivative_of(Cubed{}, Options<float>{})) const &, double const &>);
static_assert(std::invocable<decltype(derivative_of(Cubed{}, Options<double>{})) const &, float const &>);

TEST_CASE("deriv:of: with options, the same result as derivative with the stored step")
{
    CHECK(derivative_of(cube, { .step = 0.25 })(1.0) == 1.0625);
    CHECK(derivative_of(cube, Options<float>{ .step = 0.25F })(1.0) == 1.0625);
    CHECK(derivative_of(cube, Options<float>{ .step = 0.25F })(1.0) == derivative(cube, 1.0, { .step = 0.25 }));

    same_as_direct_for_methods<1, float>();
    same_as_direct_for_methods<1, double>();
    same_as_direct_for_methods<2, double>();
    same_as_direct_for_methods<1, long double>();
    same_as_direct_for_methods<2, long double>();
    same_as_direct_for_methods<1, bin50>();
    same_as_direct_for_methods<2, bin50>();
    same_as_direct_for_methods<1, bin50_et>();
    same_as_direct_for_methods<2, bin50_et>();
    same_as_direct_for_methods<1, dec50>();
    same_as_direct_for_methods<2, dec50>();
    float_above_first();
}

TEST_CASE("deriv:of: the options are copied")
{
    // The callable holds its own copy of the options: changing the caller's afterwards changes nothing.
    Options<double> options{ .step = 0.25 };
    auto const d = derivative_of(cube, options);
    options.step = 0.5;
    CHECK(d(1.0) == 1.0625);                          // 3 x^2 - 2 + (1/4)^2, exactly
    CHECK(derivative_of(cube, options)(1.0) == 1.25); // 3 x^2 - 2 + (1/2)^2, exactly
    CHECK(d(1.0) == derivative(cube, 1.0, { .step = 0.25 }));
}
