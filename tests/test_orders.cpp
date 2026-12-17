// Derivatives of order 1 to 4 (Phase 4): the order argument, the generated tables, exactness on polynomials, overflow
// before the final quotient, and Ridders for f'' to f''''. References are closed forms, published tables (Fornberg
// 1988, Chapra ch. 23) and the moment conditions computed here; Ridders' per-case values come from the independent
// Python prototype (docs/deriv/PHASE4_API.md), which the C++ results for double match exactly.

#include <numerixx/deriv.hpp>

#include "deriv_check.hpp"
#include "silence.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <doctest/doctest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <concepts>
#include <cstddef>
#include <expected>
#include <functional>
#include <limits>
#include <numbers>
#include <numeric>
#include <ranges>
#include <type_traits>

namespace mp = boost::multiprecision;
namespace dv = nxx::deriv;

using bin50 = mp::cpp_bin_float_50;
using bin50_et = mp::number<mp::cpp_bin_float<50>, mp::et_on>;
using dec50 = mp::cpp_dec_float_50;

using deriv_check::failed;
using nxx::deriv::Backward;
using nxx::deriv::Central;
using nxx::deriv::derivative;
using nxx::deriv::Estimate;
using nxx::deriv::Forward;
using nxx::deriv::order;
using nxx::deriv::Ridders;

namespace {

    template<typename S, int N>
    constexpr auto table = nxx::deriv::detail::make_table<N>(S{});

    // M_j = sum_k numerators[k] n_k^j, computed here: a Taylor check, independent of the interpolation formula of the
    // generator. The largest term is about 6.2e6 * 6^14 = 4.8e17 (Central<10>, N = 4, j = 14), inside long long.
    template<std::size_t Size>
    constexpr long long moment(nxx::deriv::detail::Table<Size> const &t, int j)
    {
        long long m = 0;
        for (std::size_t k = 0; k < Size; ++k) {
            long long power = 1;
            for (int i = 0; i < j; ++i) power *= t.nodes[k];
            m += t.numerators[k] * power;
        }
        return m;
    }

    // n!: the product of 2 ... n, empty below 2.
    constexpr long long factorial(int n)
    {
        auto const factors = std::views::iota(2, std::max(2, n + 1));
        return std::accumulate(factors.begin(), factors.end(), 1LL, std::multiplies<>{});
    }

    // A rule of accuracy order p for the N-th derivative has M_j = 0 for j != N up to N + p - 1, M_N = N! den and
    // M_(N+p) != 0 (so the order is exactly p), strictly increasing nodes, a reduced denominator (with the moments
    // that fixes the table uniquely) and values below 2^24, exact in float.
    template<typename S, int N>
    constexpr bool valid_table()
    {
        constexpr auto t = table<S, N>;
        constexpr int p = t.order;
        for (std::size_t k = 1; k < t.nodes.size(); ++k)
            if (!(t.nodes[k - 1] < t.nodes[k])) return false;
        for (int j = 0; j < N + p; ++j)
            if (moment(t, j) != (j == N ? factorial(N) * t.denominator : 0)) return false;
        if (moment(t, N + p) == 0) return false;
        int g = t.denominator;
        for (int const v : t.numerators) g = std::gcd(g, v);
        if (g != 1 || t.denominator <= 0 || t.denominator >= (1 << 24)) return false;
        return std::ranges::all_of(t.numerators, [](int v) { return -(1 << 24) < v && v < (1 << 24); });
    }

    template<int N>
    constexpr bool valid_tables()
    {
        return valid_table<Central<2>, N>() && valid_table<Central<4>, N>() && valid_table<Central<6>, N>()
               && valid_table<Central<8>, N>() && valid_table<Central<10>, N>() && valid_table<Forward<1>, N>()
               && valid_table<Forward<2>, N>() && valid_table<Forward<3>, N>() && valid_table<Forward<4>, N>()
               && valid_table<Forward<5>, N>() && valid_table<Forward<6>, N>() && valid_table<Backward<1>, N>()
               && valid_table<Backward<2>, N>() && valid_table<Backward<3>, N>() && valid_table<Backward<4>, N>()
               && valid_table<Backward<5>, N>() && valid_table<Backward<6>, N>();
    }

    // Backward<P> is Forward<P> with h replaced by -h: the nodes mirrored, the weights times (-1)^N.
    template<int P, int N>
    constexpr bool mirrored()
    {
        constexpr auto f = table<Forward<P>, N>;
        constexpr auto b = table<Backward<P>, N>;
        constexpr std::size_t size = f.nodes.size();
        constexpr int sign = N % 2 == 1 ? -1 : 1;
        for (std::size_t k = 0; k < size; ++k)
            if (b.nodes[k] != -f.nodes[size - 1 - k] || b.numerators[k] != sign * f.numerators[size - 1 - k])
                return false;
        return b.denominator == f.denominator;
    }

    template<typename S, int N, std::size_t Size>
    constexpr bool has_weights(std::array<int, Size> const &nodes, std::array<int, Size> const &numerators, int den)
    {
        constexpr auto t = table<S, N>;
        if constexpr (t.nodes.size() != Size)
            return false;
        else
            return t.nodes == nodes && t.numerators == numerators && t.denominator == den;
    }

    template<int D>
    constexpr auto power = [](double x) {
        double y = 1;
        for (int i = 0; i < D; ++i) y *= x;
        return y;
    };

    // The N-th derivative of x^D at 1: D (D - 1) ... (D - N + 1).
    constexpr double falling(int d, int n)
    {
        double r = 1;
        for (int i = 0; i < n; ++i) r *= d - i;
        return r;
    }

    // Whether x^D under the rule stays exact in double at x = a / 4, h = b / 4: every value (a + n_k b)^D / 4^D,
    // every term and every partial sum must fit 53 bits, which sum_k |numerators[k]| |a + n_k b|^D < 2^53 ensures
    // (computed in double, which only rounds once the sum is far above the bound).
    template<typename S, int N, int D>
    constexpr bool fits_53_bits(int a, int b)
    {
        constexpr auto t = table<S, N>;
        double bound = 0;
        for (std::size_t k = 0; k < t.nodes.size(); ++k) {
            int const base = a + t.nodes[k] * b;
            double value = 1;
            for (int i = 0; i < D; ++i) value *= base < 0 ? -base : base;
            bound += (t.numerators[k] < 0 ? -t.numerators[k] : t.numerators[k]) * value;
        }
        return bound < 9007199254740992.0;
    }

    // A rule of order p for the N-th derivative is exact for x^(N + p - 1) at x = A/4 with h = 1/4, when the bit
    // budget allows: A = 4 (x = 1) for every rule but Central<10> for N = 3 and 4, which need A = 2.
    template<typename S, int N, int A = 4>
    constexpr bool exact_on_polynomial()
    {
        constexpr int d = N + table<S, N>.order - 1;
        static_assert(fits_53_bits<S, N, d>(A, 1));
        double const x = A / 4.0;
        double expected = falling(d, N);
        for (int i = 0; i < d - N; ++i) expected *= x;
        return derivative<S, N>(power<d>, x, { .step = 0.25 })->value == expected;
    }

    template<int N>
    constexpr bool all_exact()
    {
        constexpr int wide = N >= 3 ? 2 : 4;
        return exact_on_polynomial<Central<2>, N>() && exact_on_polynomial<Central<4>, N>()
               && exact_on_polynomial<Central<6>, N>() && exact_on_polynomial<Central<8>, N>()
               && exact_on_polynomial<Central<10>, N, wide>() && exact_on_polynomial<Forward<1>, N>()
               && exact_on_polynomial<Forward<2>, N>() && exact_on_polynomial<Forward<3>, N>()
               && exact_on_polynomial<Forward<4>, N>() && exact_on_polynomial<Forward<5>, N>()
               && exact_on_polynomial<Forward<6>, N>() && exact_on_polynomial<Backward<1>, N>()
               && exact_on_polynomial<Backward<2>, N>() && exact_on_polynomial<Backward<3>, N>()
               && exact_on_polynomial<Backward<4>, N>() && exact_on_polynomial<Backward<5>, N>()
               && exact_on_polynomial<Backward<6>, N>();
    }

    constexpr double dmax = std::numeric_limits<double>::max();
    constexpr double qnan = std::numeric_limits<double>::quiet_NaN();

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

} // namespace

// The order: an integer or an order, 1 to 4, and nothing else.
template<typename M, auto N>
concept accepted = requires { derivative<M, N>(power<2>, 1.0); };
static_assert(accepted<Central<2>, 1> && accepted<Central<2>, 4> && accepted<Ridders, order::third>);
static_assert(accepted<Forward<6>, 4u> && accepted<Backward<1>, std::size_t{ 2 }> && accepted<Central<10>, 3L>);
static_assert(!accepted<Central<2>, 0> && !accepted<Central<2>, 5> && !accepted<Ridders, -1>);
static_assert(!accepted<Central<2>, true> && !accepted<Central<2>, 2.0>);
static_assert(!accepted<Central<2>, 0x1'0000'0001ULL>); // not wrapped into order 1
// The low-precision warning: a derivative above the first in float, for every method (Phase 5; f'''' only before).
static_assert(nxx::deriv::detail::noisy<2, float> && nxx::deriv::detail::noisy<3, float>);
static_assert(nxx::deriv::detail::noisy<4, float> && nxx::deriv::detail::noisy<order::second, float>);
static_assert(!nxx::deriv::detail::noisy<1, float> && !nxx::deriv::detail::noisy<order::first, float>);
static_assert(!nxx::deriv::detail::noisy<2, double> && !nxx::deriv::detail::noisy<4, double>);
static_assert(!nxx::deriv::detail::noisy<4, long double> && !nxx::deriv::detail::noisy<4, bin50>);
static_assert(static_cast<int>(order::first) == 1 && static_cast<int>(order::fourth) == 4);
static_assert(!std::is_convertible_v<order, int>); // scoped: no implicit conversion elsewhere
static_assert(derivative<Central<2>, order::second>(power<3>, 1.0, { .step = 0.25 })
              == derivative<Central<2>, 2>(power<3>, 1.0, { .step = 0.25 }));
static_assert(derivative<Central<4>, order::first>(power<3>, 1.0, { .step = 0.25 })
              == derivative<Central<4>>(power<3>, 1.0, { .step = 0.25 }));

// Every table of every order satisfies its moment conditions and fits 24 bits.
static_assert(valid_tables<1>() && valid_tables<2>() && valid_tables<3>() && valid_tables<4>());
static_assert(mirrored<1, 1>() && mirrored<2, 2>() && mirrored<3, 3>() && mirrored<4, 4>() && mirrored<6, 4>());
static_assert(mirrored<6, 1>() && mirrored<5, 2>() && mirrored<1, 3>() && mirrored<2, 4>());

// Published rows: Fornberg (1988), Tables 1 (centred) and 3 (one-sided), and Chapra ch. 23 (the backward f'''' of
// O(h^2), 3 f(x) - 14 f(x - h) + 26 f(x - 2h) - 24 f(x - 3h) + 11 f(x - 4h) - 2 f(x - 5h)).
static_assert(has_weights<Central<2>, 2, 3>({ -1, 0, 1 }, { 1, -2, 1 }, 1));
static_assert(has_weights<Central<4>, 2, 5>({ -2, -1, 0, 1, 2 }, { -1, 16, -30, 16, -1 }, 12));
static_assert(has_weights<Central<6>, 2, 7>({ -3, -2, -1, 0, 1, 2, 3 }, { 2, -27, 270, -490, 270, -27, 2 }, 180));
// This row and Backward<2>'s f'''' below are the nodes the example in derivative's comment (deriv.hpp) states.
static_assert(has_weights<Central<2>, 3, 4>({ -2, -1, 1, 2 }, { -1, 2, -2, 1 }, 2));
static_assert(has_weights<Central<4>, 3, 6>({ -3, -2, -1, 1, 2, 3 }, { 1, -8, 13, -13, 8, -1 }, 8));
static_assert(has_weights<Central<2>, 4, 5>({ -2, -1, 0, 1, 2 }, { 1, -4, 6, -4, 1 }, 1));
static_assert(has_weights<Central<4>, 4, 7>({ -3, -2, -1, 0, 1, 2, 3 }, { -1, 12, -39, 56, -39, 12, -1 }, 6));
static_assert(has_weights<Forward<2>, 2, 4>({ 0, 1, 2, 3 }, { 2, -5, 4, -1 }, 1));
static_assert(has_weights<Forward<3>, 2, 5>({ 0, 1, 2, 3, 4 }, { 35, -104, 114, -56, 11 }, 12));
static_assert(has_weights<Forward<1>, 3, 4>({ 0, 1, 2, 3 }, { -1, 3, -3, 1 }, 1));
static_assert(has_weights<Forward<2>, 3, 5>({ 0, 1, 2, 3, 4 }, { -5, 18, -24, 14, -3 }, 2));
static_assert(has_weights<Forward<1>, 4, 5>({ 0, 1, 2, 3, 4 }, { 1, -4, 6, -4, 1 }, 1));
static_assert(has_weights<Backward<2>, 4, 6>({ -5, -4, -3, -2, -1, 0 }, { -2, 11, -24, 26, -14, 3 }, 1));

// Exactness on polynomials of the highest degree a rule integrates, x^(N + p - 1), for every rule and order.
static_assert(all_exact<1>() && all_exact<2>() && all_exact<3>() && all_exact<4>());
// float, for the low orders, whose values fit 24 bits: x^3 under Central<2> for f'' and x^2 under Forward<1> for f''
// at 1 with h = 1/4 (at most 5^3 = 125 in units of 4^-3). Deliberate: the low-precision warning is silenced.
NUMERIXX_SILENCE_BEGIN
static_assert(derivative<Central<2>, 2>([](float x) { return x * x * x; }, 1.0f, { .step = 0.25f })->value == 6.0f);
static_assert(derivative<Forward<1>, 2>([](float x) { return x * x; }, 1.0f, { .step = 0.25f })->value == 2.0f);
NUMERIXX_SILENCE_END

// The actual offsets of Central<2> for f'': at x = 1 with h = 0x1.4p-53 the points round to 1 + 2^-52 and 1 - 2^-53,
// unequal offsets. For fn(t) = t, f+ - f0 and f0 - f- are exactly the offsets, so f'' = 0 exactly; a formula with the
// nominal h would give 2^-53 / h^2 = 5.8e15.
static_assert(derivative<Central<2>, 2>(power<1>, 1.0, { .step = 0x1.4p-53 }) == 0.0);

// h^N is never formed: each step below is outside the range of h^N, and the results are exact. N = 2: f(+-h) =
// 2^-600, so (1 - -1) / 2^-600 = 2^601.
namespace {
    constexpr auto wide2 = [](double t) { return (t * 0x1p600) * t; };
    constexpr auto narrow2 = [](double t) { return (t * 0x1p-600) * t; };
    constexpr auto wide3 = [](double t) { return (0x1p300 * t) * (0x1p300 * t) * (0x1p300 * t); };
    constexpr auto narrow3 = [](double t) { return (t * 0x1p-260) * (t * 0x1p-260) * (t * 0x1p-260); };
    constexpr auto wide4 = [](double t) { return power<4>(0x1p100 * t); };
    constexpr auto narrow4 = [](double t) { return power<4>(t * 0x1p-100); };
} // namespace
static_assert(derivative<Central<2>, 2>(wide2, 0.0, { .step = 0x1p-600 }) == 0x1p601);
static_assert(derivative<Central<2>, 2>(narrow2, 0.0, { .step = 0x1p600 }) == 0x1p-599);
static_assert(derivative<Central<2>, 3>(wide3, 0.0, { .step = 0x1p-600 }) == 6 * 0x1p900);
static_assert(derivative<Central<2>, 3>(narrow3, 0.0, { .step = 0x1p600 }) == 6 * 0x1p-780);
static_assert(derivative<Central<2>, 4>(wide4, 0.0, { .step = 0x1p-300 }) == 24 * 0x1p400);
static_assert(derivative<Central<2>, 4>(narrow4, 0.0, { .step = 0x1p300 }) == 24 * 0x1p-400);

// Overflow before the final quotient is an error value, also in constant expressions. Regression: a constant 1e308
// under Central<4> (f') formed -8e308 and then inf - inf, which GCC and Clang rejected at compile time; the true
// derivative is 0, but the weighted sum cannot be formed.
namespace {
    constexpr auto big = [](double) { return 1e308; };
    // f(0) = -max, f(+-h) = max: f+ - f0 = 2 max.
    constexpr auto spike = [](double t) { return t == 0.0 ? -dmax : dmax; };
    // f(+h) = 1e300, f(0) = 0, f(-h) = -1e300: with h = 1e-10 both one-sided quotients overflow, with the same sign.
    constexpr auto jump = [](double t) {
        if (t > 0.0) return 1e300;
        return t < 0.0 ? -1e300 : 0.0;
    };
} // namespace
static_assert(failed(derivative<Central<4>>(big, 0.0, { .step = 1.0 }), dv::error::non_finite));
static_assert(failed(derivative<Central<2>, 4>(big, 0.0, { .step = 1.0 }), dv::error::non_finite));
static_assert(failed(derivative<Forward<3>, 3>(big, 0.0, { .step = 1.0 }), dv::error::non_finite));
static_assert(failed(derivative<Central<2>, 2>(spike, 0.0, { .step = 1.0 }), dv::error::non_finite));
static_assert(failed(derivative<Central<2>, 2>(jump, 0.0, { .step = 1e-10 }), dv::error::non_finite));
// Regression: fl(max / 6) rounds up, and 6 times it ties to infinity, so the term check must be >=, not >.
namespace {
    constexpr auto sixth = [](double) { return dmax / 6; };
} // namespace
static_assert(failed(derivative<Central<2>, 4>(sixth, 0.0, { .step = 1.0 }), dv::error::non_finite));
static_assert(failed(derivative<Ridders, 4>(sixth, 0.0, { .step = 1.0 }), dv::error::non_finite));
static_assert(failed(derivative<Ridders, 2>(jump, 0.0, { .step = 1e-10 }), dv::error::non_finite));

// Regressions from an independent review (Codex), each reproduced first.
namespace {
    constexpr double denorm = std::numeric_limits<double>::denorm_min();
    // The values are {max, 0, 0, 0} at -2h, -h, h, 2h with h = 1: every term and sum fits, and f' = max / 12. The
    // first Phase 4 term check, |f| >= max / |c|, rejected |f| = max under a weight of 1; Phase 3 returned max / 12.
    constexpr auto top = [](double t) { return dmax * (((t + 1) * (t - 1) * (t - 2)) / -12); };
    // Central<10> for f'''' (nodes -6 ... 6, denominator 453600) with h = 19 * 2^-22: values -5809 and -339 denorm_min
    // at -6h and -5h, whose weights 479 and -8208 make the sum exactly denorm_min. Dividing it by 453600 h = 2.05
    // first underflowed to 0; the f'''' it gives, denorm_min / (453600 h^4) = 2.6e-308, is normal. Now the divisions
    // by h come first, but the first quotient, denorm_min / h = 220753 denorm_min, is still subnormal and is rounded
    // to a multiple of denorm_min: up to 0.5 / 220753 = 2.3e-6 relative, which no order can avoid (fn's values carry
    // that absolute error themselves); the second, 4.9e10 denorm_min, adds at most 1e-11, and the others are normal.
    // So 3e-6. The reference is computed with the
    // dividend scaled by 2^1000 (exact), so it does not underflow.
    constexpr double h_sparse = 19 * 0x1p-22;
    constexpr auto sparse = [](double t) {
        if (t == -6 * h_sparse) return -5809 * denorm;
        return t == -5 * h_sparse ? -339 * denorm : 0.0;
    };
    constexpr double sparse_exact =
        denorm * 0x1p1000 / (453600 * h_sparse * h_sparse * h_sparse * h_sparse) * 0x1p-1000;
    // a t^4 with a just above 2^-1020: every value is subnormal, so eps |f| underflowed to 0 and Ridders reported
    // 24 * 2^-1020, 192 denorm_min below the exact 24 a, with an estimate of 0. The rounding of a subnormal value is
    // absolute (denorm_min), and the estimate must cover the error.
    constexpr double a_tiny = 0x1.0000000000002p-1020;
    constexpr auto tiny4 = [](double t) { return (((a_tiny * t) * t) * t) * t; };
} // namespace
static_assert(derivative<Central<4>>(top, 0.0, { .step = 1.0 })->value == dmax / 12);
static_assert(nxx::math::abs(derivative<Central<10>, 4>(sparse, 0.0, { .step = h_sparse })->value - sparse_exact)
              <= 3e-6 * sparse_exact);
static_assert(nxx::math::abs(derivative<Ridders, 4>(tiny4, 0.0)->value - 24 * a_tiny)
              <= *derivative<Ridders, 4>(tiny4, 0.0)->abs_error);
static_assert(*derivative<Ridders, 4>(tiny4, 0.0)->abs_error > 0.0);

// Ridders on polynomials, x = 2 and h = 1/8, every value dyadic: x^(N+1) is exact at level 1, where the base is exact
// (5, 8 and 9 evaluations); x^(N+2) needs column 1 of the extrapolation (7, 12 and 13 evaluations).
static_assert(derivative<Ridders, 2>(power<3>, 2.0, { .step = 0.125 })->value == 12.0);
static_assert(derivative<Ridders, 3>(power<4>, 2.0, { .step = 0.125 })->value == 48.0);
static_assert(derivative<Ridders, 4>(power<5>, 2.0, { .step = 0.125 })->value == 240.0);
static_assert(derivative<Ridders, 2>(power<4>, 2.0, { .step = 0.125 })->value == 48.0);
static_assert(derivative<Ridders, 3>(power<5>, 2.0, { .step = 0.125 })->value == 240.0);
static_assert(derivative<Ridders, 4>(power<6>, 2.0, { .step = 0.125 })->value == 1440.0);

// The floor saturates at max at every step: a constant has every base value exactly 0, so the tableau stops on exact
// agreement with the floor as the estimate. fn = 1e300 with h = 1e-300 overflows the first division of the floor,
// fn = 1 only the last (h = 1e-170, 1e-130 and 1e-100 for N = 2, 3, 4).
namespace {
    constexpr auto huge = [](double) { return 1e300; };
    constexpr auto unit = [](double) { return 1.0; };
    constexpr Estimate<double> saturated{ .value = 0.0, .abs_error = dmax };
} // namespace
static_assert(derivative<Ridders, 2>(huge, 0.0, { .step = 1e-300 }) == saturated);
static_assert(derivative<Ridders, 3>(huge, 0.0, { .step = 1e-300 }) == saturated);
static_assert(derivative<Ridders, 4>(huge, 0.0, { .step = 1e-300 }) == saturated);
static_assert(derivative<Ridders, 2>(unit, 0.0, { .step = 1e-170 }) == saturated);
static_assert(derivative<Ridders, 3>(unit, 0.0, { .step = 1e-130 }) == saturated);
static_assert(derivative<Ridders, 4>(unit, 0.0, { .step = 1e-100 }) == saturated);

// fn(x) not finite: every rule with a node at x fails, odd-order central rules and Ridders never evaluate x.
namespace {
    constexpr auto hole = [](double t) { return t == 0.0 ? qnan : 1.0; };
} // namespace
static_assert(failed(derivative<Central<2>, 2>(hole, 0.0, { .step = 0.5 }), dv::error::non_finite));
static_assert(failed(derivative<Ridders, 2>(hole, 0.0), dv::error::non_finite));
static_assert(failed(derivative<Ridders, 4>(hole, 0.0), dv::error::non_finite));
static_assert(derivative<Central<2>, 3>(hole, 0.0, { .step = 0.5 }) == 0.0);
static_assert(derivative<Ridders, 3>(hole, 0.0, { .step = 0.5 })->value == 0.0);

// The default steps: eps^(1/(p+N)) max(|x|, 1) for a stencil, max(|x|, 1) / 4 for Ridders of order 2 to 4.
static_assert(derivative<Central<2>, 2>(power<5>, 3.0)
              == derivative<Central<2>, 2>(power<5>, 3.0, { .step = nxx::math::root_epsilon<4, double>() * 3.0 }));
static_assert(derivative<Forward<2>, 3>(power<5>, 0.5)
              == derivative<Forward<2>, 3>(power<5>, 0.5, { .step = nxx::math::root_epsilon<5, double>() }));
static_assert(derivative<Central<4>, 4>(power<7>, -2.0)
              == derivative<Central<4>, 4>(power<7>, -2.0, { .step = nxx::math::root_epsilon<8, double>() * 2.0 }));
static_assert(derivative<Ridders, 2>(power<5>, 3.0) == derivative<Ridders, 2>(power<5>, 3.0, { .step = 0.75 }));
static_assert(derivative<Ridders, 3>(power<5>, 3.0) == derivative<Ridders, 3>(power<5>, 3.0, { .step = 0.75 }));
static_assert(derivative<Ridders, 4>(power<6>, 0.5) == derivative<Ridders, 4>(power<6>, 0.5, { .step = 0.25 }));
static_assert(derivative<Ridders>(power<5>, 3.0) == derivative<Ridders>(power<5>, 3.0, { .step = 3.0 / 32 }));

namespace {

    // The prototype's values for a case, relative to |f^(N)|, and its number of evaluations.
    struct Reference
    {
        double error;
        double estimate;
        int evaluations;
    };

    // As in test_ridders.cpp: the actual error within `cover` times the estimate (6, from the prototype's worst case
    // of 3.6 over 5,400 random cases for f'; for f'' to f'''' the worst was 2.0), within 4 times the prototype's
    // error, the estimate within twice the prototype's, and the evaluations within the prototype's plus 4: libm
    // implementations round fn's values differently, which can move a stall by a level.
    // The checks on a result, apart from the call, so that a deliberate float call can be silenced where it is made.
    template<typename T>
    bool judged(std::expected<Estimate<T>, dv::Failure<T>> const &r, int calls, T exact, Reference ref, T cover)
    {
        if (!r || !r->abs_error) return false;
        T const actual = std::abs(r->value - exact);
        bool const ok = actual <= cover * *r->abs_error && actual <= T(4) * T(ref.error) * std::abs(exact)
                        && *r->abs_error <= T(2) * T(ref.estimate) * std::abs(exact) && calls <= ref.evaluations + 4;
        if (!ok) MESSAGE("actual ", actual, ", estimate ", *r->abs_error, ", calls ", calls);
        return ok;
    }

    template<int N, typename T, typename F>
    bool accurate(F fn, T x, T exact, Reference const &ref, T cover = T(6))
    {
        int calls = 0;
        auto const r = derivative<Ridders, N>(Counted{ fn, &calls }, x);
        return judged(r, calls, exact, ref, cover);
    }

    // Only coverage, for float cases whose value depends on the libm's rounding of fn.
    template<typename T>
    bool covered(std::expected<Estimate<T>, dv::Failure<T>> const &r, T exact, T cover)
    { return r && r->abs_error && std::abs(r->value - exact) <= cover * *r->abs_error; }

    // Closed forms of the N-th derivative.
    double sin_n(int n, double x) { return std::sin(x + n * std::numbers::pi / 2); }
    double log_n(int n, double x)
    { return (n % 2 == 1 ? 1 : -1) * static_cast<double>(factorial(n - 1)) / std::pow(x, n); }
    double pole_n(int n, double a) { return -static_cast<double>(factorial(n)) / std::pow(a, n + 1); } // 1/(x - a) at 0
    // 1/(1 + 25 x^2) = Re 1/(1 + 5ix), whose N-th derivative is (-1)^N N! (5i)^N (1 + 5ix)^-(N+1).
    double runge_n(int n, double x)
    {
        std::complex<double> const z(1.0, 5.0 * x);
        std::complex<double> const c = std::pow(std::complex<double>(0.0, 5.0), n) * static_cast<double>(factorial(n));
        return ((n % 2 == 0 ? c : -c) / std::pow(z, n + 1)).real();
    }

} // namespace

TEST_CASE("orders: the compile-time cases at run time")
{
    CHECK(derivative<Central<2>, order::second>(power<3>, 1.0, { .step = 0.25 })
          == derivative<Central<2>, 2>(power<3>, 1.0, { .step = 0.25 }));
    CHECK(derivative<Central<4>, order::first>(power<3>, 1.0, { .step = 0.25 })
          == derivative<Central<4>>(power<3>, 1.0, { .step = 0.25 }));
    CHECK(all_exact<1>());
    CHECK(all_exact<2>());
    CHECK(all_exact<3>());
    CHECK(all_exact<4>());
    NUMERIXX_SILENCE_BEGIN
    CHECK(derivative<Central<2>, 2>([](float x) { return x * x * x; }, 1.0f, { .step = 0.25f })->value == 6.0f);
    CHECK(derivative<Forward<1>, 2>([](float x) { return x * x; }, 1.0f, { .step = 0.25f })->value == 2.0f);
    NUMERIXX_SILENCE_END
    CHECK(derivative<Central<2>, 2>(power<1>, 1.0, { .step = 0x1.4p-53 }) == 0.0);
    CHECK(derivative<Central<2>, 2>(wide2, 0.0, { .step = 0x1p-600 }) == 0x1p601);
    CHECK(derivative<Central<2>, 2>(narrow2, 0.0, { .step = 0x1p600 }) == 0x1p-599);
    CHECK(derivative<Central<2>, 3>(wide3, 0.0, { .step = 0x1p-600 }) == 6 * 0x1p900);
    CHECK(derivative<Central<2>, 3>(narrow3, 0.0, { .step = 0x1p600 }) == 6 * 0x1p-780);
    CHECK(derivative<Central<2>, 4>(wide4, 0.0, { .step = 0x1p-300 }) == 24 * 0x1p400);
    CHECK(derivative<Central<2>, 4>(narrow4, 0.0, { .step = 0x1p300 }) == 24 * 0x1p-400);
    CHECK(failed(derivative<Central<4>>(big, 0.0, { .step = 1.0 }), dv::error::non_finite));
    CHECK(failed(derivative<Central<2>, 4>(big, 0.0, { .step = 1.0 }), dv::error::non_finite));
    CHECK(failed(derivative<Forward<3>, 3>(big, 0.0, { .step = 1.0 }), dv::error::non_finite));
    CHECK(failed(derivative<Central<2>, 2>(spike, 0.0, { .step = 1.0 }), dv::error::non_finite));
    CHECK(failed(derivative<Central<2>, 2>(jump, 0.0, { .step = 1e-10 }), dv::error::non_finite));
    CHECK(failed(derivative<Ridders, 2>(jump, 0.0, { .step = 1e-10 }), dv::error::non_finite));
    CHECK(failed(derivative<Central<2>, 4>(sixth, 0.0, { .step = 1.0 }), dv::error::non_finite));
    CHECK(failed(derivative<Ridders, 4>(sixth, 0.0, { .step = 1.0 }), dv::error::non_finite));
    CHECK(derivative<Central<4>>(top, 0.0, { .step = 1.0 })->value == dmax / 12);
    CHECK(nxx::math::abs(derivative<Central<10>, 4>(sparse, 0.0, { .step = h_sparse })->value - sparse_exact)
          <= 3e-6 * sparse_exact);
    auto const tiny = derivative<Ridders, 4>(tiny4, 0.0);
    REQUIRE(tiny.has_value());
    CHECK(nxx::math::abs(tiny->value - 24 * a_tiny) <= *tiny->abs_error);
    CHECK(*tiny->abs_error > 0.0);
    CHECK(derivative<Ridders, 2>(power<3>, 2.0, { .step = 0.125 })->value == 12.0);
    CHECK(derivative<Ridders, 3>(power<4>, 2.0, { .step = 0.125 })->value == 48.0);
    CHECK(derivative<Ridders, 4>(power<5>, 2.0, { .step = 0.125 })->value == 240.0);
    CHECK(derivative<Ridders, 2>(power<4>, 2.0, { .step = 0.125 })->value == 48.0);
    CHECK(derivative<Ridders, 3>(power<5>, 2.0, { .step = 0.125 })->value == 240.0);
    CHECK(derivative<Ridders, 4>(power<6>, 2.0, { .step = 0.125 })->value == 1440.0);
    CHECK(derivative<Ridders, 2>(huge, 0.0, { .step = 1e-300 }) == saturated);
    CHECK(derivative<Ridders, 3>(huge, 0.0, { .step = 1e-300 }) == saturated);
    CHECK(derivative<Ridders, 4>(huge, 0.0, { .step = 1e-300 }) == saturated);
    CHECK(derivative<Ridders, 2>(unit, 0.0, { .step = 1e-170 }) == saturated);
    CHECK(derivative<Ridders, 3>(unit, 0.0, { .step = 1e-130 }) == saturated);
    CHECK(derivative<Ridders, 4>(unit, 0.0, { .step = 1e-100 }) == saturated);
    CHECK(failed(derivative<Central<2>, 2>(hole, 0.0, { .step = 0.5 }), dv::error::non_finite));
    CHECK(failed(derivative<Ridders, 2>(hole, 0.0), dv::error::non_finite));
    CHECK(failed(derivative<Ridders, 4>(hole, 0.0), dv::error::non_finite));
    CHECK(derivative<Central<2>, 3>(hole, 0.0, { .step = 0.5 }) == 0.0);
    CHECK(derivative<Ridders, 3>(hole, 0.0, { .step = 0.5 })->value == 0.0);
    CHECK(derivative<Central<2>, 2>(power<5>, 3.0)
          == derivative<Central<2>, 2>(power<5>, 3.0, { .step = nxx::math::root_epsilon<4, double>() * 3.0 }));
    CHECK(derivative<Forward<2>, 3>(power<5>, 0.5)
          == derivative<Forward<2>, 3>(power<5>, 0.5, { .step = nxx::math::root_epsilon<5, double>() }));
    CHECK(derivative<Central<4>, 4>(power<7>, -2.0)
          == derivative<Central<4>, 4>(power<7>, -2.0, { .step = nxx::math::root_epsilon<8, double>() * 2.0 }));
    CHECK(derivative<Ridders, 2>(power<5>, 3.0) == derivative<Ridders, 2>(power<5>, 3.0, { .step = 0.75 }));
    CHECK(derivative<Ridders, 3>(power<5>, 3.0) == derivative<Ridders, 3>(power<5>, 3.0, { .step = 0.75 }));
    CHECK(derivative<Ridders, 4>(power<6>, 0.5) == derivative<Ridders, 4>(power<6>, 0.5, { .step = 0.25 }));
    CHECK(derivative<Ridders>(power<5>, 3.0) == derivative<Ridders>(power<5>, 3.0, { .step = 3.0 / 32 }));

    // Coinciding points: at x = 1 with h = 0x1.4p-53 (0.6 ulp above 1), x + h and x + 2h both round to 1 + 2^-52, so
    // the rules that use both are refused, before fn is called, rather than returning a finite wrong value.
    CHECK(failed(derivative<Central<2>, 4>(power<2>, 1.0, { .step = 0x1.4p-53 }), dv::error::invalid_argument));
    CHECK(failed(derivative<Forward<1>, 2>(power<2>, 1.0, { .step = 0x1.4p-53 }), dv::error::invalid_argument));
}

// The refusals of an argument for f'' to f'''', for every stencil of every accuracy order (docs/PHASE10.1_API.md,
// Behaviour A): x that is not finite, a step that is not positive and finite, a step too large for x (h above
// max / 2q, or |x| above max - q h), a step below the resolution of x, and neighbouring points that coincide. Each is
// invalid_argument with an empty best, before fn is called: the static_asserts compile only because fn is not called
// (deriv_check::uncallable), and the run-time twins count the calls.
namespace {

    template<typename... M>
    struct Stencils
    {};
    constexpr Stencils<Central<2>, Central<4>, Central<6>, Central<8>, Central<10>> every_central;
    constexpr Stencils<Forward<1>, Forward<2>, Forward<3>, Forward<4>, Forward<5>, Forward<6>> every_forward;
    constexpr Stencils<Backward<1>, Backward<2>, Backward<3>, Backward<4>, Backward<5>, Backward<6>> every_backward;
    // One low and one high accuracy order of each family, for the types whose instantiations are costly to build.
    constexpr Stencils<Central<2>, Central<6>> some_central;
    constexpr Stencils<Forward<1>, Forward<4>> some_forward;
    constexpr Stencils<Backward<2>, Backward<6>> some_backward;

    // Every refusal of the N-th derivative by the stencils M in the type T. Above f' every forward rule has the nodes
    // 1 and 2 and every backward rule -2 and -1, and a central rule has both pairs from four nodes on: all but
    // Central<2> for f'', whose nodes are -1, 0, 1. Such a pair coincides at x = side (1 or -1) with the step of
    // deriv_check.hpp, in a binary type, where the rounding is known exactly.
    template<int N, typename T, typename F, typename... M>
    constexpr bool refuse(F const &fn, Stencils<M...> /*stencils*/, int side)
    {
        return (... && (deriv_check::refuses_point_and_step<M, N, T>(fn)
                        && deriv_check::stencil_refuses_step<M, N, T>(fn)
                        && (std::numeric_limits<T>::radix != 2 || (N == 2 && std::same_as<M, Central<2>>)
                            || deriv_check::stencil_refuses_coinciding_points<M, N, T>(fn, side))));
    }

    // In two halves, the central rules and the one-sided ones, so that a static_assert can take one half: for f''''
    // the two together are more steps than MSVC cl evaluates in one constant expression (below).
    template<int N, typename T, typename F>
    constexpr bool central_stencils_refuse(F const &fn)
    { return refuse<N, T>(fn, every_central, 1) && refuse<N, T>(fn, every_central, -1); }

    template<int N, typename T, typename F>
    constexpr bool one_sided_stencils_refuse(F const &fn)
    { return refuse<N, T>(fn, every_forward, 1) && refuse<N, T>(fn, every_backward, -1); }

    template<int N, typename T, typename F>
    constexpr bool every_stencil_refuses(F const &fn)
    { return central_stencils_refuse<N, T>(fn) && one_sided_stencils_refuse<N, T>(fn); }

    template<int N, typename T, typename F>
    constexpr bool some_stencils_refuse(F const &fn)
    {
        return refuse<N, T>(fn, some_central, 1) && refuse<N, T>(fn, some_central, -1)
               && refuse<N, T>(fn, some_forward, 1) && refuse<N, T>(fn, some_backward, -1);
    }

    // float above f' selects the overload that warns, which a call inside a template cannot silence (silence.hpp):
    // its refusals are spelled out here, for one rule of each family and each order from 2 to 4. The steps and points
    // are those of deriv_check.hpp.
    NUMERIXX_SILENCE_BEGIN
    constexpr bool float_refusals_above_first(deriv_check::CountedIdentity<float> const &fn)
    {
        using deriv_check::refused;
        constexpr float nan = std::numeric_limits<float>::quiet_NaN();
        constexpr float inf = std::numeric_limits<float>::infinity();
        constexpr float largest = std::numeric_limits<float>::max();
        constexpr float smallest = std::numeric_limits<float>::min();
        constexpr float pair = 5.0F * std::numeric_limits<float>::epsilon() / 8.0F;
        return refused(derivative<Central<2>, 2>(fn, nan))
               && refused(derivative<Central<2>, 2>(fn, inf, { .step = 0.25F }))
               && refused(derivative<Central<2>, 2>(fn, 1.0F, { .step = 0.0F }))
               && refused(derivative<Central<2>, 2>(fn, 1.0F, { .step = nan }))
               && refused(derivative<Central<2>, 2>(fn, 0.0F, { .step = largest }))
               && refused(derivative<Central<2>, 2>(fn, 1.0F, { .step = smallest }))
               && refused(derivative<Forward<1>, 3>(fn, nan))
               && refused(derivative<Forward<1>, 3>(fn, -inf, { .step = 0.25F }))
               && refused(derivative<Forward<1>, 3>(fn, 1.0F, { .step = -0.25F }))
               && refused(derivative<Forward<1>, 3>(fn, 1.0F, { .step = inf }))
               && refused(derivative<Forward<1>, 3>(fn, 0.0F, { .step = largest }))
               && refused(derivative<Forward<1>, 3>(fn, 1.0F, { .step = smallest }))
               && refused(derivative<Forward<1>, 3>(fn, 1.0F, { .step = pair }))
               && refused(derivative<Backward<1>, 4>(fn, inf))
               && refused(derivative<Backward<1>, 4>(fn, nan, { .step = 0.25F }))
               && refused(derivative<Backward<1>, 4>(fn, 1.0F, { .step = -0.0F }))
               && refused(derivative<Backward<1>, 4>(fn, 1.0F, { .step = -inf }))
               && refused(derivative<Backward<1>, 4>(fn, largest, { .step = largest / 64.0F }))
               && refused(derivative<Backward<1>, 4>(fn, 1.0F, { .step = smallest }))
               && refused(derivative<Backward<1>, 4>(fn, -1.0F, { .step = pair }));
    }
    NUMERIXX_SILENCE_END

} // namespace
// One static_assert for each order and each half of the rules. MSVC cl evaluates at most 1048576 steps in one
// constant expression (C2131, "evaluation exceeding step limit"; /constexpr:steps raises it): the three orders
// together are more, and so is f'''' alone, which takes between that and 1.5 million (cl 19.52, measured with the
// limit raised).
static_assert(central_stencils_refuse<2, double>(deriv_check::uncallable<double>));
static_assert(one_sided_stencils_refuse<2, double>(deriv_check::uncallable<double>));
static_assert(central_stencils_refuse<3, double>(deriv_check::uncallable<double>));
static_assert(one_sided_stencils_refuse<3, double>(deriv_check::uncallable<double>));
static_assert(central_stencils_refuse<4, double>(deriv_check::uncallable<double>));
static_assert(one_sided_stencils_refuse<4, double>(deriv_check::uncallable<double>));
static_assert(central_stencils_refuse<2, long double>(deriv_check::uncallable<long double>));
static_assert(one_sided_stencils_refuse<2, long double>(deriv_check::uncallable<long double>));
static_assert(central_stencils_refuse<3, long double>(deriv_check::uncallable<long double>));
static_assert(one_sided_stencils_refuse<3, long double>(deriv_check::uncallable<long double>));
static_assert(central_stencils_refuse<4, long double>(deriv_check::uncallable<long double>));
static_assert(one_sided_stencils_refuse<4, long double>(deriv_check::uncallable<long double>));
static_assert(float_refusals_above_first(deriv_check::uncallable<float>));

TEST_CASE("orders: every stencil refuses a bad argument before fn is called")
{
    // The compile-time cases above at run time, with an fn that counts its calls: none.
    int calls = 0;
    auto const counted = [&calls](double x) {
        ++calls;
        return x;
    };
    CHECK(every_stencil_refuses<2, double>(counted));
    CHECK(every_stencil_refuses<3, double>(counted));
    CHECK(every_stencil_refuses<4, double>(counted));
    CHECK(calls == 0);
    CHECK(float_refusals_above_first(deriv_check::CountedIdentity<float>{ &calls }));
    CHECK(calls == 0); // cppcheck-suppress knownConditionTrueFalse ; false positive: fn, which derivative calls, changes calls

    // The other types, for one low and one high accuracy order of each family. In cpp_dec_float_50 only the cases
    // far from a threshold run (refuse leaves the neighbouring pair to the binary types).
    auto const check = []<typename T>(T const &) {
        int count = 0;
        auto const fn = [&count](T const &x) {
            ++count;
            return x;
        };
        CHECK(some_stencils_refuse<2, T>(fn));
        CHECK(some_stencils_refuse<3, T>(fn));
        CHECK(some_stencils_refuse<4, T>(fn));
        CHECK(count == 0);
    };
    check(static_cast<long double>(0));
    check(bin50{});
    check(bin50_et{});
    check(dec50{});
}

TEST_CASE("orders: Ridders' evaluations")
{
    int calls = 0;
    // The exact stops of the polynomials above.
    CHECK(derivative<Ridders, 2>(Counted{ power<3>, &calls }, 2.0, { .step = 0.125 })->value == 12.0);
    CHECK(calls == 5);
    calls = 0;
    CHECK(derivative<Ridders, 3>(Counted{ power<4>, &calls }, 2.0, { .step = 0.125 })->value == 48.0);
    CHECK(calls == 8);
    calls = 0;
    CHECK(derivative<Ridders, 4>(Counted{ power<5>, &calls }, 2.0, { .step = 0.125 })->value == 240.0);
    CHECK(calls == 9);
    calls = 0;
    CHECK(derivative<Ridders, 2>(Counted{ power<4>, &calls }, 2.0, { .step = 0.125 })->value == 48.0);
    CHECK(calls == 7);
    calls = 0;
    CHECK(derivative<Ridders, 3>(Counted{ power<5>, &calls }, 2.0, { .step = 0.125 })->value == 240.0);
    CHECK(calls == 12);
    calls = 0;
    CHECK(derivative<Ridders, 4>(Counted{ power<6>, &calls }, 2.0, { .step = 0.125 })->value == 1440.0);
    CHECK(calls == 13);

    // fn(x) not finite costs one evaluation for even N; for odd N x is never evaluated.
    calls = 0;
    CHECK(failed(derivative<Ridders, 2>(Counted{ hole, &calls }, 0.0), dv::error::non_finite));
    CHECK(calls == 1);
    calls = 0;
    CHECK(failed(derivative<Ridders, 4>(Counted{ hole, &calls }, 0.0), dv::error::non_finite));
    CHECK(calls == 1);

    // fn never finite: every level fails at its first evaluation, 32 levels in all.
    auto const nan = [](double) { return std::numeric_limits<double>::quiet_NaN(); };
    calls = 0;
    CHECK(failed(derivative<Ridders, 3>(Counted{ nan, &calls }, 1.0), dv::error::non_finite));
    CHECK(calls == 32);

    // x^(N+4) needs column 2. Levels 0 to 2 are exact (the values (16 + k / 2^i)^8 / 8^8 fit 53 bits up to h = 1/32,
    // and the /3 and /15 of the tableau are exact on 26880 + 13440 h^2 + 504 h^4), but from level 3 (h = 1/64) the
    // values round: 129^8 needs 56 bits. So the result carries the rounding of the level-3 base, at most about
    // 1.5 S eps |f| / h^4 = 1.5 * 16 * eps * 2.2^8 * 64^4 = 2.6e-5 (S = 16), and the observed error is 6.9e-7 (2.6e-11
    // relative, as in the prototype). The estimate must cover it.
    auto const r = derivative<Ridders, 4>(power<8>, 2.0, { .step = 0.125 });
    REQUIRE(r.has_value());
    CHECK(std::abs(r->value - 26880.0) <= 3e-5);
    CHECK(std::abs(r->value - 26880.0) <= *r->abs_error);
    // The same for N = 3, x^7: here the rounding happens to cancel, and the result is exact.
    auto const r3 = derivative<Ridders, 3>(power<7>, 2.0, { .step = 0.125 });
    REQUIRE(r3.has_value());
    CHECK(std::abs(r3->value - 3360.0) <= 1e-5);
    CHECK(std::abs(r3->value - 3360.0) <= *r3->abs_error);
    auto const r2 = derivative<Ridders, 2>(power<6>, 2.0, { .step = 0.125 });
    REQUIRE(r2.has_value());
    CHECK(r2->value == 480.0); // exact for N = 2 (the divisions by 3 and 15 happen to be exact here), 9 evaluations
}

TEST_CASE("orders: Ridders' accuracy against closed forms, double and float")
{
    auto const exp = [](double t) { return std::exp(t); };
    auto const sin = [](double t) { return std::sin(t); };
    auto const log = [](double t) { return std::log(t); };
    auto const runge = [](double t) { return 1.0 / (1.0 + 25.0 * t * t); };
    auto const pole = [](double t) { return 1.0 / (t - 0.01); };
    double const e = std::numbers::e;

    // Prototype references {relative error, relative estimate, evaluations}, from the default initial step s/4. The
    // pole between the samples restarts after untrusted results, below the smallest step tried since Phase 5: the
    // same values as before, with fewer evaluations (55, 108 and 109 before), from .scratch/onesided/ridders5.py.
    CHECK(accurate<2>(exp, 1.0, e, { 4.0e-13, 3.6e-12, 15 }));
    CHECK(accurate<2>(sin, 0.5, sin_n(2, 0.5), { 4.1e-13, 3.6e-12, 15 }));
    CHECK(accurate<2>(runge, 0.3, runge_n(2, 0.3), { 2.4e-13, 3.6e-12, 19 }));
    CHECK(accurate<2>(log, 0.2, log_n(2, 0.2), { 5.5e-13, 3.4e-11, 21 }));
    CHECK(accurate<2>(log, 0.01, log_n(2, 0.01), { 9.1e-12, 6.3e-11, 29 })); // domain edge, restarts
    CHECK(accurate<2>(pole, 0.0, pole_n(2, 0.01), { 1.3e-12, 1.2e-11, 31 })); // pole between samples
    CHECK(accurate<3>(exp, 1.0, e, { 3.4e-11, 7.2e-10, 28 }));
    CHECK(accurate<3>(sin, 0.5, sin_n(3, 0.5), { 1.4e-11, 1.4e-9, 28 }));
    CHECK(accurate<3>(runge, 0.3, runge_n(3, 0.3), { 6.9e-12, 6.4e-9, 40 }));
    CHECK(accurate<3>(log, 0.2, log_n(3, 0.2), { 6.0e-11, 4.6e-9, 34 }));
    CHECK(accurate<3>(log, 0.01, log_n(3, 0.01), { 9.9e-10, 6.7e-8, 42 }));
    CHECK(accurate<3>(pole, 0.0, pole_n(3, 0.01), { 2.2e-11, 7.5e-9, 60 }));
    CHECK(accurate<4>(exp, 1.0, e, { 5.4e-10, 2.1e-7, 25 }));
    CHECK(accurate<4>(sin, 0.5, sin_n(4, 0.5), { 3.5e-10, 1.3e-7, 25 }));
    CHECK(accurate<4>(runge, 0.3, runge_n(4, 0.3), { 3.6e-9, 9.9e-7, 37 }));
    CHECK(accurate<4>(log, 0.2, log_n(4, 0.2), { 2.0e-8, 6.0e-6, 35 }));
    CHECK(accurate<4>(log, 0.01, log_n(4, 0.01), { 1.7e-8, 1.8e-6, 39 }));
    CHECK(accurate<4>(pole, 0.0, pole_n(4, 0.01), { 2.3e-8, 3.3e-6, 61 }));

    // Poles 1e-3 and 1e-4 from x: before Phase 5 the restarts after untrusted results started at half the previous
    // initial step and ran out of levels, and f'' to f'''' were off by 1 to 11 times the value, uncovered.
    auto const near = [](double t) { return 1.0 / (t - 1e-3); };
    auto const behind = [](double t) { return 1.0 / (t + 1e-4); };
    CHECK(accurate<2>(near, 0.0, pole_n(2, 1e-3), { 5.2e-13, 1.2e-11, 37 }));
    CHECK(accurate<2>(behind, 0.0, pole_n(2, -1e-4), { 1.1e-12, 7.7e-12, 43 }));
    CHECK(accurate<3>(near, 0.0, pole_n(3, 1e-3), { 1.6e-11, 1.8e-9, 72 }));
    CHECK(accurate<3>(behind, 0.0, pole_n(3, -1e-4), { 7.8e-11, 1.0e-9, 88 }));
    CHECK(accurate<4>(near, 0.0, pole_n(4, 1e-3), { 2.2e-9, 8.1e-7, 73 }));
    CHECK(accurate<4>(behind, 0.0, pole_n(4, -1e-4), { 3.8e-9, 4.9e-7, 85 }));

    // float: sin rounds alike in numpy and the C++ libraries, exp does not, so exp is checked for coverage only.
    // Derivatives above the first in float are the low-precision case: deliberate here, so the warning is silenced
    // at the calls.
    auto const sinf = [](float t) { return std::sin(t); };
    auto const expf = [](float t) { return std::exp(t); };
    int calls2 = 0;
    int calls3 = 0;
    NUMERIXX_SILENCE_BEGIN
    auto const sin2 = derivative<Ridders, 2>(Counted{ .fn = sinf, .calls = &calls2 }, 0.5f);
    auto const sin3 = derivative<Ridders, 3>(Counted{ .fn = sinf, .calls = &calls3 }, 0.5f);
    auto const exp2 = derivative<Ridders, 2>(expf, 1.0f);
    auto const exp3 = derivative<Ridders, 3>(expf, 1.0f);
    auto const noisy = derivative<Ridders, 4>(sinf, 0.5f);
    NUMERIXX_SILENCE_END
    CHECK(judged(sin2, calls2, float(sin_n(2, 0.5)), { 2.5e-5, 1.9e-4, 11 }, 6.0f));
    CHECK(judged(sin3, calls3, float(sin_n(3, 0.5)), { 1.8e-4, 4.7e-3, 20 }, 6.0f));
    CHECK(covered(exp2, float(e), 6.0f));
    CHECK(covered(exp3, float(e), 6.0f));
    // The prototype: 1.6e-3 relative off, with an estimate of 5.2e-2 relative; the estimate shows the noise (at least
    // half the prototype's).
    REQUIRE(noisy.has_value());
    CHECK(std::abs(noisy->value - float(sin_n(4, 0.5))) <= 6.0f * *noisy->abs_error);
    CHECK(*noisy->abs_error >= 2.6e-2f * float(sin_n(4, 0.5)));
}

TEST_CASE("orders: stencils with the default step")
{
    // For exp every derivative equals f, so with h = eps^(1/(p+N)) the relative error is about C eps^(p/(p+N)) from
    // truncation plus S eps^(p/(p+N)) from rounding fn's values and up to S/2 more from rounding the points (the
    // nodes stay within |x| + K h <= 1.25 here): (C + 2S) eps^(p/(p+N)), with C = |M_(N+p)| / ((N+p)! den) and S the
    // sum of the absolute weights over den, both computed from the moments here.
    double const eps = std::numeric_limits<double>::epsilon();
    auto const check = [eps]<typename S, int N>(S, std::integral_constant<int, N>) {
        constexpr auto t = table<S, N>;
        constexpr int p = t.order;
        double const c =
            std::abs(static_cast<double>(moment(t, N + p))) / (static_cast<double>(factorial(N + p)) * t.denominator);
        double const s = std::accumulate(t.numerators.begin(), t.numerators.end(), 0.0,
                             [](double a, int w) { return a + std::abs(w); })
                         / t.denominator;
        double const tol = (c + 2 * s) * std::pow(eps, static_cast<double>(p) / (p + N));
        auto const exp = [](double x) { return std::exp(x); };
        for (double const x : { -1.0, 0.5, 1.0 }) {
            auto const d = derivative<S, N>(exp, x);
            REQUIRE(d.has_value());
            CHECK(std::abs(d->value - std::exp(x)) <= tol * std::exp(x));
        }
    };
    using two = std::integral_constant<int, 2>;
    using three = std::integral_constant<int, 3>;
    using four = std::integral_constant<int, 4>;
    check(Central<2>{}, two{});
    check(Central<4>{}, two{});
    check(Central<10>{}, two{});
    check(Forward<1>{}, two{});
    check(Forward<6>{}, two{});
    check(Backward<3>{}, two{});
    check(Central<2>{}, three{});
    check(Central<6>{}, three{});
    check(Forward<2>{}, three{});
    check(Backward<6>{}, three{});
    check(Central<2>{}, four{});
    check(Central<8>{}, four{});
    check(Forward<4>{}, four{});
    check(Backward<1>{}, four{});
}

TEST_CASE("orders: multiprecision types")
{
    // Ridders f'' to f'''' of exp at 1: coverage as for double (the actual error within 6 times the estimate), and the
    // estimate bounded per type by twice the first C++ run, commit d39e31b, as for f': a regression baseline (the test
    // rule's exception in CLAUDE.md; the decimal prototype does not model these types' guard digits). The first run
    // gave relative estimates of 2.7e-43, 1.6e-39 and 8.1e-36 for cpp_bin_float_50 (with and without expression
    // templates alike), 1.0e-42, 3.9e-39 and 2.6e-36 for cpp_dec_float_50, and relative errors 13 to 2600 times
    // smaller.
    auto const check = []<typename T>(T const &, double bound2, double bound3, double bound4) {
        auto const exp = [](T const &x) { return T(mp::exp(x)); };
        T const e = T(mp::exp(T(1)));
        auto const order_case = [&](auto n, double bound) {
            auto const r = derivative<Ridders, decltype(n)::value>(exp, T(1));
            REQUIRE(r.has_value());
            T const actual = T(mp::abs(T(r->value - e)));
            CHECK(actual <= T(6) * *r->abs_error);
            CHECK(*r->abs_error <= T(bound) * e);
        };
        order_case(std::integral_constant<int, 2>{}, bound2);
        order_case(std::integral_constant<int, 3>{}, bound3);
        order_case(std::integral_constant<int, 4>{}, bound4);
    };
    check(bin50{}, 6e-43, 4e-39, 2e-35);
    check(bin50_et{}, 6e-43, 4e-39, 2e-35);
    check(dec50{}, 3e-42, 8e-39, 6e-36);

    // The floor saturates in these types too, with inputs from the type: a constant max / 4 with h = eps at 0. The
    // first division gives (2 eps max / 4) / eps = max / 2 on each side, their sum max, and the last division by
    // h = eps then saturates, so the result is {0, max}.
    auto const saturates = []<typename T>(T const &) {
        T const largest = (std::numeric_limits<T>::max)();
        T const eps = std::numeric_limits<T>::epsilon();
        auto const flat = [largest](T const &) { return T(largest / T(4)); };
        auto const r = derivative<Ridders, 2>(flat, T(0), { .step = eps });
        REQUIRE(r.has_value());
        CHECK(r->value == T(0));
        CHECK(*r->abs_error == largest);
    };
    saturates(bin50{});
    saturates(dec50{});
}
