#include <numerixx/math.hpp>

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <boost/multiprecision/cpp_int.hpp>
#include <doctest/doctest.h>

#include <cmath>
#include <concepts>
#include <limits>
#include <utility>

namespace mp = boost::multiprecision;

using bin50 = mp::cpp_bin_float_50;
using bin50_et = mp::number<mp::cpp_bin_float<50>, mp::et_on>;
using dec50 = mp::cpp_dec_float_50;

static_assert(nxx::real<float> && nxx::real<double> && nxx::real<long double>);
static_assert(nxx::real<bin50> && nxx::real<bin50_et> && nxx::real<dec50>);
static_assert(!nxx::real<int> && !nxx::real<unsigned>);
// Exact and unbounded: epsilon is 0 and max is not a bound, so root_epsilon and isfinite would be meaningless.
static_assert(!nxx::real<mp::cpp_rational>);

// nxx::real requires every numeric_limits member the headers read (U-5). Own wraps a double; its numeric_limits is
// written member by member, not inherited from numeric_limits<double>, so that a missing member is not hidden. Variant
// 0 is complete; 1 to 5 each lack one member (radix, digits, denorm_min, epsilon, max); 6 has radix 1, under which
// root_epsilon's scaling would never end; 7 has one digit, so its epsilon would be 1.
namespace {

    template<int V>
    struct Own
    {
        double v = 0;

        constexpr Own(int i) : v(i) {} // cppcheck-suppress noExplicitConstructor // NOLINT(misc-explicit-constructor)
        constexpr explicit Own(double d) : v(d) {}

        friend constexpr Own operator+(Own a, Own b) { return Own(a.v + b.v); }
        friend constexpr Own operator-(Own a, Own b) { return Own(a.v - b.v); }
        friend constexpr Own operator*(Own a, Own b) { return Own(a.v * b.v); }
        friend constexpr Own operator/(Own a, Own b) { return Own(a.v / b.v); }
        friend constexpr Own operator-(Own a) { return Own(-a.v); }
        friend constexpr auto operator<=>(Own, Own) = default;
    };

    // Movable but not copyable, complete otherwise: its arithmetic results still convert to it (by moving), but
    // math::abs returns a copy of a const reference, so the concept rejects it. A template, like Own, so that its
    // operators, which only the concept inspects, are not reported as unused functions.
    template<int = 0>
    struct NoCopy
    {
        double v = 0;

        constexpr NoCopy(int i) : v(i) {} // cppcheck-suppress noExplicitConstructor // NOLINT(misc-explicit-constructor)
        NoCopy(NoCopy const &) = delete;
        NoCopy(NoCopy &&) = default;
        NoCopy &operator=(NoCopy const &) = delete;
        NoCopy &operator=(NoCopy &&) = default;
        ~NoCopy() = default;

        friend NoCopy operator+(NoCopy const &a, NoCopy const &b) { return NoCopy(static_cast<int>(a.v + b.v)); }
        friend NoCopy operator-(NoCopy const &a, NoCopy const &b) { return NoCopy(static_cast<int>(a.v - b.v)); }
        friend NoCopy operator*(NoCopy const &a, NoCopy const &b) { return NoCopy(static_cast<int>(a.v * b.v)); }
        friend NoCopy operator/(NoCopy const &a, NoCopy const &b) { return NoCopy(static_cast<int>(a.v / b.v)); }
        friend NoCopy operator-(NoCopy const &a) { return NoCopy(static_cast<int>(-a.v)); }
        friend auto operator<=>(NoCopy const &, NoCopy const &) = default;
    };

} // namespace

template<int V>
struct std::numeric_limits<Own<V>> // NOLINT(bugprone-std-namespace-modification)
{
    static constexpr bool is_specialized = true;
    static constexpr bool is_integer = false;
    static constexpr bool is_bounded = true;
    static constexpr bool is_exact = false;
    static constexpr int radix = V == 6 ? 1 : 2;
    static constexpr int digits = V == 7 ? 1 : 53;
    static constexpr Own<V> epsilon() { return Own<V>(std::numeric_limits<double>::epsilon()); }
    static constexpr Own<V> max() { return Own<V>((std::numeric_limits<double>::max)()); }
    static constexpr Own<V> denorm_min() { return Own<V>(std::numeric_limits<double>::denorm_min()); }
};

template<>
struct std::numeric_limits<Own<1>>
{
    static constexpr bool is_specialized = true, is_integer = false, is_bounded = true, is_exact = false;
    [[maybe_unused]] static constexpr int digits = 53; // the concept stops at the missing radix, before digits
    static constexpr Own<1> epsilon() { return Own<1>(std::numeric_limits<double>::epsilon()); }
    static constexpr Own<1> max() { return Own<1>((std::numeric_limits<double>::max)()); }
    static constexpr Own<1> denorm_min() { return Own<1>(std::numeric_limits<double>::denorm_min()); }
};

template<>
struct std::numeric_limits<Own<2>>
{
    static constexpr bool is_specialized = true, is_integer = false, is_bounded = true, is_exact = false;
    static constexpr int radix = 2;
    static constexpr Own<2> epsilon() { return Own<2>(std::numeric_limits<double>::epsilon()); }
    static constexpr Own<2> max() { return Own<2>((std::numeric_limits<double>::max)()); }
    static constexpr Own<2> denorm_min() { return Own<2>(std::numeric_limits<double>::denorm_min()); }
};

template<>
struct std::numeric_limits<Own<3>>
{
    static constexpr bool is_specialized = true, is_integer = false, is_bounded = true, is_exact = false;
    static constexpr int radix = 2;
    static constexpr int digits = 53;
    static constexpr Own<3> epsilon() { return Own<3>(std::numeric_limits<double>::epsilon()); }
    static constexpr Own<3> max() { return Own<3>((std::numeric_limits<double>::max)()); }
};

template<>
struct std::numeric_limits<Own<4>>
{
    static constexpr bool is_specialized = true, is_integer = false, is_bounded = true, is_exact = false;
    static constexpr int radix = 2;
    static constexpr int digits = 53;
    static constexpr Own<4> max() { return Own<4>((std::numeric_limits<double>::max)()); }
    static constexpr Own<4> denorm_min() { return Own<4>(std::numeric_limits<double>::denorm_min()); }
};

template<>
struct std::numeric_limits<Own<5>>
{
    static constexpr bool is_specialized = true, is_integer = false, is_bounded = true, is_exact = false;
    static constexpr int radix = 2;
    static constexpr int digits = 53;
    static constexpr Own<5> epsilon() { return Own<5>(std::numeric_limits<double>::epsilon()); }
    static constexpr Own<5> denorm_min() { return Own<5>(std::numeric_limits<double>::denorm_min()); }
};

template<>
struct std::numeric_limits<NoCopy<>> : std::numeric_limits<double>
{
    static NoCopy<> epsilon() { return { 0 }; }
    static NoCopy<> max() { return { 1 }; }
};

static_assert(nxx::real<Own<0>>);
static_assert(!nxx::real<Own<1>>, "no radix");
static_assert(!nxx::real<Own<2>>, "no digits");
static_assert(!nxx::real<Own<3>>, "no denorm_min");
static_assert(!nxx::real<Own<4>>, "no epsilon");
static_assert(!nxx::real<Own<5>>, "no max");
static_assert(!nxx::real<Own<6>>, "radix 1");
static_assert(!nxx::real<Own<7>>, "one digit");
// 2 bits, the least the concept admits. Boost's 1-bit cpp_bin_float, the type that showed the gap, is not asserted:
// its exponent_nan overflows int, and cl reports that as a hard error even inside the concept's check.
static_assert(nxx::real<mp::number<mp::cpp_bin_float<2, mp::digit_base_2>>>);
static_assert(!nxx::real<NoCopy<>>, "not copyable");

static_assert(nxx::math::abs(-2.5) == 2.5 && nxx::math::abs(2.5) == 2.5 && nxx::math::abs(0.0) == 0.0);
static_assert(nxx::math::isfinite(0.0) && nxx::math::isfinite(std::numeric_limits<double>::max()));
static_assert(nxx::math::isfinite(std::numeric_limits<double>::denorm_min()));
static_assert(!nxx::math::isfinite(std::numeric_limits<double>::infinity()));
static_assert(!nxx::math::isfinite(-std::numeric_limits<double>::infinity()));
static_assert(!nxx::math::isfinite(std::numeric_limits<double>::quiet_NaN()));

namespace {

    // |a - b| <= k * eps * |b|
    template<typename T>
    constexpr bool close(T const &a, T const &b, int k)
    { return nxx::math::abs(T(a - b)) <= T(k) * std::numeric_limits<T>::epsilon() * nxx::math::abs(b); }

    // lo <= a <= hi, for the two floating-point neighbours lo < hi of an exact root: a is within an ulp of the root.
    template<typename T>
    constexpr bool brackets(T const &a, T const &lo, T const &hi)
    { return lo <= a && a <= hi; }

} // namespace

// References: eps^(1/N) = 2^(-52/N) for double (2^(-23/N) for float), computed to 80 digits with Python's decimal,
// independently of Numerixx; lo and hi are the two values of the type on either side of it, so brackets() enforces
// the documented accuracy of an ulp exactly.
static_assert(nxx::math::root_epsilon<2, double>() == 0x1p-26); // exact
static_assert(brackets(nxx::math::root_epsilon<3, double>(), 0x1.965fea53d6e3cp-18, 0x1.965fea53d6e3dp-18));
static_assert(brackets(nxx::math::root_epsilon<5, double>(), 0x1.8406003b2ae5cp-11, 0x1.8406003b2ae5dp-11));
static_assert(brackets(nxx::math::root_epsilon<7, double>(), 0x1.7c6a1f29e2ce6p-8, 0x1.7c6a1f29e2ce7p-8));
static_assert(brackets(nxx::math::root_epsilon<11, double>(), 0x1.3545598e5c232p-5, 0x1.3545598e5c233p-5));
static_assert(brackets(nxx::math::root_epsilon<3, float>(), 0x1.428a2ep-8f, 0x1.428a30p-8f));
static_assert(brackets(nxx::math::root_epsilon<5, float>(), 0x1.51cb44p-5f, 0x1.51cb46p-5f));
static_assert(brackets(nxx::math::root_epsilon<7, float>(), 0x1.a402fep-4f, 0x1.a40300p-4f));
static_assert(brackets(nxx::math::root_epsilon<11, float>(), 0x1.e0bb8cp-3f, 0x1.e0bb8ep-3f));
// Regression: radix^N used to be formed up front and overflowed for large N (2^128 for float), which constant
// evaluation rejects.
static_assert(brackets(nxx::math::root_epsilon<128, float>(), 0x1.c40ab4p-1f, 0x1.c40ab6p-1f));
static_assert(brackets(nxx::math::root_epsilon<2000, double>(), 0x1.f6db004386a06p-1, 0x1.f6db004386a07p-1));
// Regression: the update ((N - 1) y + a / y^(N-1)) / N rounded a sum of size N y, and its stopping test fired up to
// 1.8 ulps above the root: 1.64 ulps for float and N = 87 (0x1.aa45c6p-1), 1.77 for N = 146, 1.47 for double and
// N = 42, 1.59 for N = 297, the worst cases of N = 2 ... 200 (float) and 2 ... 300 (double).
static_assert(brackets(nxx::math::root_epsilon<87, float>(), 0x1.aa45c2p-1f, 0x1.aa45c4p-1f));
static_assert(brackets(nxx::math::root_epsilon<146, float>(), 0x1.cb0966p-1f, 0x1.cb0968p-1f));
static_assert(brackets(nxx::math::root_epsilon<42, double>(), 0x1.b21b3aa923da0p-2, 0x1.b21b3aa923da1p-2));
static_assert(brackets(nxx::math::root_epsilon<297, double>(), 0x1.c57c8beb88756p-1, 0x1.c57c8beb88757p-1));

TEST_CASE("math: root_epsilon matches the exact roots")
{
    // The same cases as the static_asserts above, at run time.
    CHECK(nxx::math::root_epsilon<2, double>() == 0x1p-26);
    CHECK(brackets(nxx::math::root_epsilon<3, double>(), 0x1.965fea53d6e3cp-18, 0x1.965fea53d6e3dp-18));
    CHECK(brackets(nxx::math::root_epsilon<5, double>(), 0x1.8406003b2ae5cp-11, 0x1.8406003b2ae5dp-11));
    CHECK(brackets(nxx::math::root_epsilon<7, double>(), 0x1.7c6a1f29e2ce6p-8, 0x1.7c6a1f29e2ce7p-8));
    CHECK(brackets(nxx::math::root_epsilon<11, double>(), 0x1.3545598e5c232p-5, 0x1.3545598e5c233p-5));
    CHECK(brackets(nxx::math::root_epsilon<3, float>(), 0x1.428a2ep-8f, 0x1.428a30p-8f));
    CHECK(brackets(nxx::math::root_epsilon<5, float>(), 0x1.51cb44p-5f, 0x1.51cb46p-5f));
    CHECK(brackets(nxx::math::root_epsilon<7, float>(), 0x1.a402fep-4f, 0x1.a40300p-4f));
    CHECK(brackets(nxx::math::root_epsilon<11, float>(), 0x1.e0bb8cp-3f, 0x1.e0bb8ep-3f));
    CHECK(brackets(nxx::math::root_epsilon<128, float>(), 0x1.c40ab4p-1f, 0x1.c40ab6p-1f));
    CHECK(brackets(nxx::math::root_epsilon<2000, double>(), 0x1.f6db004386a06p-1, 0x1.f6db004386a07p-1));
    CHECK(brackets(nxx::math::root_epsilon<87, float>(), 0x1.aa45c2p-1f, 0x1.aa45c4p-1f));
    CHECK(brackets(nxx::math::root_epsilon<146, float>(), 0x1.cb0966p-1f, 0x1.cb0968p-1f));
    CHECK(brackets(nxx::math::root_epsilon<42, double>(), 0x1.b21b3aa923da0p-2, 0x1.b21b3aa923da1p-2));
    CHECK(brackets(nxx::math::root_epsilon<297, double>(), 0x1.c57c8beb88756p-1, 0x1.c57c8beb88757p-1));
    // long double differs by platform; std::cbrt is within an ulp for the exact argument eps, and an ulp is at most
    // eps relative, so 2 eps covers both errors.
    CHECK(close(nxx::math::root_epsilon<3, long double>(), std::cbrt(std::numeric_limits<long double>::epsilon()), 2));

    // cpp_bin_float_50 has 168 bits, eps = 2^-167; cpp_dec_float_50 has eps = 10^-49. References to 60 digits, far
    // beyond either type, so the error is root_epsilon's alone: within an ulp, which is at most eps relative.
    CHECK(close(nxx::math::root_epsilon<3, bin50>(),
        bin50("1.74849169850398606480436442988966643043193186599291719119095e-17"),
        1));
    CHECK(close(nxx::math::root_epsilon<3, bin50_et>(),
        bin50_et("1.74849169850398606480436442988966643043193186599291719119095e-17"),
        1));
    CHECK(close(nxx::math::root_epsilon<7, bin50>(),
        bin50("6.58088632627613745718899600281324816540078282821252444693168e-8"),
        1));
    CHECK(close(nxx::math::root_epsilon<3, dec50>(),
        dec50("4.64158883361277889241007635091944657655134912501124363765069e-17"),
        1));
    CHECK(close(nxx::math::root_epsilon<11, dec50>(),
        dec50("3.51119173421513132134864589708621504202017817462297471566355e-5"),
        1));
}

TEST_CASE("math: root_epsilon is the same at compile time and at run time")
{
    constexpr double at_compile_time = nxx::math::root_epsilon<7, double>();
    double const at_run_time = nxx::math::root_epsilon<7, double>();
    CHECK(at_compile_time == at_run_time);
}

namespace {

    // Whether root_epsilon<N, T>() is a valid expression. Asked through a concept, because a requires-expression over
    // an invalid expression is false only where it depends on a template parameter; elsewhere the program is
    // ill-formed.
    template<int N, typename T>
    concept takes_root = requires { nxx::math::root_epsilon<N, T>(); };

    // The index N is accepted, or refused, alike in the six types the algorithms are tested in.
    template<int N>
    constexpr bool accepted_in_every_type =
        takes_root<N, float> && takes_root<N, double> && takes_root<N, long double> && takes_root<N, bin50>
        && takes_root<N, bin50_et> && takes_root<N, dec50>;
    template<int N>
    constexpr bool refused_in_every_type =
        !takes_root<N, float> && !takes_root<N, double> && !takes_root<N, long double> && !takes_root<N, bin50>
        && !takes_root<N, bin50_et> && !takes_root<N, dec50>;

} // namespace

// root_epsilon is constrained on its index: with an N below 2 the call is an invalid expression, which a caller's own
// constraint can test. An assertion inside the function would leave the expression valid for every N. 2 is the
// smallest index accepted; its value is pinned above.
static_assert(refused_in_every_type<-1>);
static_assert(refused_in_every_type<0>);
static_assert(refused_in_every_type<1>);
static_assert(accepted_in_every_type<2>);

TEST_CASE("math: root_epsilon refuses an index below 2")
{
    // The same cases as the static_asserts above, in one check: they say which index fails, this lists the rule in
    // the test report.
    CHECK((refused_in_every_type<-1> && refused_in_every_type<0> && refused_in_every_type<1>
           && accepted_in_every_type<2>));
}

TEST_CASE("math: abs and isfinite on multiprecision types")
{
    CHECK(nxx::math::abs(bin50(-3)) == bin50(3));
    CHECK(nxx::math::isfinite(bin50(1)));
    CHECK(!nxx::math::isfinite(std::numeric_limits<bin50>::infinity()));
    CHECK(!nxx::math::isfinite(std::numeric_limits<bin50>::quiet_NaN()));
    CHECK(nxx::math::abs(dec50(-3)) == dec50(3));
    CHECK(!nxx::math::isfinite(std::numeric_limits<dec50>::infinity()));
}

// The rule on result types. For a class type T: T by value or reference, or a built-in type; never an expression or
// another class type, even one that converts to T (nxx::deriv's Estimate<T> too: tests/test_deriv_callables.cpp).
// For a built-in T: anything convertible to T.
static_assert(nxx::detail::value_of<dec50, dec50> && nxx::detail::value_of<dec50 const &, dec50>);
static_assert(nxx::detail::value_of<double, dec50> && nxx::detail::value_of<int, bin50_et>);
// Lvalue operands: on rvalues, Boost's operators reuse an operand's storage and return a number.
static_assert(!nxx::detail::value_of<decltype(std::declval<dec50 const &>() * std::declval<dec50 const &>()), dec50>);
static_assert(!nxx::detail::value_of<decltype(std::declval<bin50_et const &>() - 2), bin50_et>);
static_assert(std::convertible_to<bin50_et, bin50> && !nxx::detail::value_of<bin50_et, bin50>);
static_assert(nxx::detail::value_of<double const &, double> && !nxx::detail::value_of<dec50, double>);
