// The one-sided extrapolation methods, ForwardRidders and BackwardRidders (Phase 5, docs/deriv/PHASE5_API.md).
//
// References are closed forms, and the independent Python prototype .scratch/onesided/ridders5.py (numpy, written
// from the textbook rules), which reproduces the C++ results for double exactly on 28,000 cases: values, estimates
// and evaluations. Bounds as in test_ridders.cpp and test_orders.cpp: the actual error within 6 times the estimate
// (the prototype's worst over 10,800 random cases in double was 2.6 times), within 4 times the prototype's error, the
// estimate within twice the prototype's, and the evaluations within the prototype's plus 4 (libm implementations
// round fn's values differently, which can move a stall by a level).

#include <numerixx/deriv.hpp>

#include "deriv_check.hpp"
#include "silence.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <concepts>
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
using nxx::deriv::BackwardRidders;
using nxx::deriv::derivative;
using nxx::deriv::Estimate;
using nxx::deriv::ForwardRidders;
using nxx::deriv::order;
using nxx::deriv::Ridders;

namespace {

    template<int K>
    constexpr auto power = [](auto x) {
        decltype(x) p = 1;
        for (int i = 0; i < K; ++i) p = p * x;
        return p;
    };

    // n!: the product of 2 ... n, empty below 2.
    constexpr long long factorial(int n)
    {
        auto const factors = std::views::iota(2, std::max(2, n + 1));
        return std::accumulate(factors.begin(), factors.end(), 1LL, std::multiplies<>{});
    }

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

    // Records the smallest and the largest point fn is evaluated at.
    template<typename F>
    struct Recorded
    {
        F fn;
        double *lowest = nullptr;
        double *highest = nullptr;
        double operator()(double x) const
        {
            *lowest = std::min(*lowest, x);
            *highest = std::max(*highest, x);
            return fn(x);
        }
    };

    // The prototype's values for a case, relative to |f^(N)|, and its number of evaluations.
    struct Reference
    {
        double error;
        double estimate;
        int evaluations;
    };

    template<typename T>
    bool judged(std::expected<Estimate<T>, dv::Failure<T>> const &r, int calls, T exact, Reference ref)
    {
        if (!r || !r->abs_error) return false;
        T const actual = std::abs(r->value - exact);
        bool const ok = actual <= T(6) * *r->abs_error && actual <= T(4) * T(ref.error) * std::abs(exact)
                        && *r->abs_error <= T(2) * T(ref.estimate) * std::abs(exact) && calls <= ref.evaluations + 4;
        if (!ok) MESSAGE("actual ", actual, ", estimate ", *r->abs_error, ", calls ", calls);
        return ok;
    }

    template<int N, typename F>
    bool accurate(F fn, double x, double exact, Reference const &ref)
    {
        int calls = 0;
        auto const r = derivative<ForwardRidders, N>(Counted{ fn, &calls }, x);
        return judged(r, calls, exact, ref);
    }

    template<typename T>
    bool covered(std::expected<Estimate<T>, dv::Failure<T>> const &r, T exact)
    { return r && r->abs_error && std::abs(r->value - exact) <= T(6) * *r->abs_error; }

    // Closed forms of the N-th derivative.
    double sin_n(int n, double x) { return std::sin(x + n * std::numbers::pi / 2); }
    double log_n(int n, double x)
    { return (n % 2 == 1 ? 1 : -1) * static_cast<double>(factorial(n - 1)) / std::pow(x, n); }
    double sqrt_n(int n, double x)
    {
        double c = 1;
        for (int k = 0; k < n; ++k) c *= 0.5 - k;
        return c * std::pow(x, 0.5 - n);
    }
    double pole_n(int n, double a) { return -static_cast<double>(factorial(n)) / std::pow(a, n + 1); } // 1/(x - a) at 0
    // 1/(1 + 25 x^2) = Re 1/(1 + 5ix), whose N-th derivative is (-1)^N N! (5i)^N (1 + 5ix)^-(N+1).
    double runge_n(int n, double x)
    {
        std::complex<double> const z(1.0, 5.0 * x);
        std::complex<double> const c = std::pow(std::complex<double>(0.0, 5.0), n) * static_cast<double>(factorial(n));
        return ((n % 2 == 0 ? c : -c) / std::pow(z, n + 1)).real();
    }

    // The forward rule of order N is exact for x^N at every step, so the first two levels agree exactly: N! at x = 2
    // and h = 1/8, after 1 + 2N evaluations (fn(x), then N per level). x^(N+1) has the error (N+1)! N/2 h, linear in
    // h, which the first column removes exactly: 2 (N+1)! after three levels, 1 + 3N evaluations. Every value is a
    // short dyadic fraction, exact in double, and so are the divisions by powers of h and by 2^j - 1 here.
    template<int N, typename M>
    constexpr bool exact_on_polynomials()
    {
        auto const low = derivative<M, N>(power<N>, 2.0, { .step = 0.125 });
        auto const high = derivative<M, N>(power<N + 1>, 2.0, { .step = 0.125 });
        return low && low->value == static_cast<double>(factorial(N)) && high
               && high->value == 2.0 * static_cast<double>(factorial(N + 1));
    }

    // The estimate of an exact stop is the floor carried through the tableau: for f' of x at 2 the levels' floors are
    // F_i = (eps |f(x)| + eps |f(x + h_i)|) / h_i, and the entry A[1][1] = 2 D_1 - D_0 has the floor 2 F_1 + F_0.
    constexpr bool floor_of_exact_stop()
    {
        double const eps = std::numeric_limits<double>::epsilon();
        auto const f0 = [eps](double h) { return (eps * 2.0 + eps * (2.0 + h)) / h; };
        auto const r = derivative<ForwardRidders>(power<1>, 2.0, { .step = 0.125 });
        return r && r->value == 1.0 && *r->abs_error == 2.0 * f0(0.0625) + f0(0.125);
    }

    // A kink at 1: t^2 below, 3t - 2 above. The one-sided methods return the one-sided derivatives, exactly: above, the
    // rule is exact for a line; below, the error -h of the forward rule on t^2 is removed by the first column.
    constexpr auto kink = [](double t) { return t < 1.0 ? t * t : 3.0 * t - 2.0; };

} // namespace

// The new methods are accepted for the same orders as Ridders.
template<typename M, auto N>
concept accepted = requires { derivative<M, N>(power<2>, 1.0); };
static_assert(accepted<ForwardRidders, 1> && accepted<ForwardRidders, order::fourth> && accepted<BackwardRidders, 3>);
static_assert(!accepted<ForwardRidders, 0> && !accepted<BackwardRidders, 5>);

static_assert(exact_on_polynomials<1, ForwardRidders>() && exact_on_polynomials<2, ForwardRidders>());
static_assert(exact_on_polynomials<3, ForwardRidders>() && exact_on_polynomials<4, ForwardRidders>());
static_assert(exact_on_polynomials<1, BackwardRidders>() && exact_on_polynomials<2, BackwardRidders>());
static_assert(exact_on_polynomials<3, BackwardRidders>() && exact_on_polynomials<4, BackwardRidders>());
static_assert(floor_of_exact_stop());
static_assert(derivative<ForwardRidders>(kink, 1.0, { .step = 1.0 / 32 })->value == 3.0);
static_assert(derivative<BackwardRidders>(kink, 1.0, { .step = 1.0 / 32 })->value == 2.0);
// float, where the values stay exact: x^4 at 1 with h = 1/8 and 1/16 (at most (20/16)^4 = 160000 / 2^16, below 2^24).
// Deliberate: a float f'''' warns, so it is silenced.
NUMERIXX_SILENCE_BEGIN
static_assert(derivative<ForwardRidders, 4>(power<4>, 1.0f, { .step = 0.125f })->value == 24.0f);
NUMERIXX_SILENCE_END

TEST_CASE("onesided: exact on polynomials, with the evaluations")
{
    CHECK(exact_on_polynomials<1, ForwardRidders>());
    CHECK(exact_on_polynomials<4, ForwardRidders>());
    CHECK(exact_on_polynomials<2, BackwardRidders>());
    CHECK(exact_on_polynomials<3, BackwardRidders>());
    CHECK(floor_of_exact_stop());
    auto const evaluations = []<int N>(std::integral_constant<int, N>) {
        int low = 0;
        int high = 0;
        auto const a = derivative<ForwardRidders, N>(Counted{ power<N>, &low }, 2.0, { .step = 0.125 });
        auto const b = derivative<ForwardRidders, N>(Counted{ power<N + 1>, &high }, 2.0, { .step = 0.125 });
        return a && b && low == 1 + 2 * N && high == 1 + 3 * N;
    };
    CHECK(evaluations(std::integral_constant<int, 1>{}));
    CHECK(evaluations(std::integral_constant<int, 2>{}));
    CHECK(evaluations(std::integral_constant<int, 3>{}));
    CHECK(evaluations(std::integral_constant<int, 4>{}));
    CHECK(derivative<ForwardRidders>(kink, 1.0)->value == 3.0);
    CHECK(derivative<BackwardRidders>(kink, 1.0)->value == 2.0);
}

TEST_CASE("onesided: accuracy against closed forms, double and float")
{
    auto const exp = [](double t) { return std::exp(t); };
    auto const sin = [](double t) { return std::sin(t); };
    auto const log = [](double t) { return std::log(t); };
    auto const runge = [](double t) { return 1.0 / (1.0 + 25.0 * t * t); };
    double const e = std::numbers::e;

    // Prototype references {relative error, relative estimate, evaluations}, from the default initial step s/32.
    CHECK(accurate<1>(exp, 1.0, e, { 7.1e-14, 2.4e-12, 9 }));
    CHECK(accurate<1>(sin, 0.5, sin_n(1, 0.5), { 3.3e-14, 1.3e-12, 9 }));
    CHECK(accurate<1>(runge, 0.3, runge_n(1, 0.3), { 5.7e-14, 2.1e-12, 11 }));
    CHECK(accurate<1>(log, 0.2, log_n(1, 0.2), { 2.3e-15, 3.1e-12, 11 }));
    CHECK(accurate<2>(exp, 1.0, e, { 1.1e-11, 1.3e-9, 15 }));
    CHECK(accurate<2>(sin, 0.5, sin_n(2, 0.5), { 2.4e-11, 1.3e-9, 15 }));
    CHECK(accurate<2>(runge, 0.3, runge_n(2, 0.3), { 1.3e-10, 1.2e-9, 19 }));
    CHECK(accurate<2>(log, 0.2, log_n(2, 0.2), { 3.6e-11, 4.1e-9, 21 }));
    CHECK(accurate<3>(exp, 1.0, e, { 1.4e-7, 1.4e-6, 22 }));
    CHECK(accurate<3>(sin, 0.5, sin_n(3, 0.5), { 7.6e-8, 1.8e-6, 22 }));
    CHECK(accurate<3>(runge, 0.3, runge_n(3, 0.3), { 3.6e-8, 1.4e-6, 28 }));
    CHECK(accurate<3>(log, 0.2, log_n(3, 0.2), { 1.7e-8, 1.1e-6, 28 }));
    CHECK(accurate<4>(exp, 1.0, e, { 4.7e-7, 2.2e-3, 25 }));
    CHECK(accurate<4>(sin, 0.5, sin_n(4, 0.5), { 4.9e-6, 4.9e-4, 25 }));
    CHECK(accurate<4>(runge, 0.3, runge_n(4, 0.3), { 5.8e-5, 3.8e-3, 37 }));
    CHECK(accurate<4>(log, 0.2, log_n(4, 0.2), { 3.5e-6, 1.1e-4, 33 }));

    // float: accuracy for f' (sin rounds alike in numpy and the C++ libraries, exp does not, so exp is checked for
    // coverage only), coverage for f'' (worst 4.0 times the estimate in the prototype's random study). The higher
    // orders in float are the noise the low-precision warning is about; f'' warns too, so it is silenced here.
    auto const sinf = [](float t) { return std::sin(t); };
    auto const expf = [](float t) { return std::exp(t); };
    int calls = 0;
    auto const sin1 = derivative<ForwardRidders>(Counted{ .fn = sinf, .calls = &calls }, 0.5f);
    CHECK(judged(sin1, calls, float(sin_n(1, 0.5)), { 5.8e-6, 8.4e-5, 6 }));
    CHECK(covered(derivative<ForwardRidders>(expf, 1.0f), float(e)));
    NUMERIXX_SILENCE_BEGIN
    auto const sin2 = derivative<ForwardRidders, 2>(sinf, 0.5f);
    auto const exp2 = derivative<ForwardRidders, 2>(expf, 1.0f);
    NUMERIXX_SILENCE_END
    CHECK(covered(sin2, float(sin_n(2, 0.5))));
    CHECK(covered(exp2, float(e)));
}

TEST_CASE("onesided: domain edges")
{
    // fn undefined below x = 1: every central sample reaches below it, the one-sided ones never do.
    auto const exp_above = [](double t) { return t < 1.0 ? std::numeric_limits<double>::quiet_NaN() : std::exp(t); };
    auto const exp_below = [](double t) { return t > 1.0 ? std::numeric_limits<double>::quiet_NaN() : std::exp(t); };
    double const e = std::numbers::e;
    CHECK(failed(derivative<Ridders>(exp_above, 1.0), dv::error::non_finite));
    CHECK(accurate<1>(exp_above, 1.0, e, { 7.1e-14, 2.4e-12, 9 }));
    CHECK(accurate<2>(exp_above, 1.0, e, { 1.1e-11, 1.3e-9, 15 }));
    CHECK(accurate<3>(exp_above, 1.0, e, { 1.4e-7, 1.4e-6, 22 }));
    CHECK(accurate<4>(exp_above, 1.0, e, { 4.7e-7, 2.2e-3, 25 }));
    CHECK(covered(derivative<BackwardRidders>(exp_below, 1.0), e));
    CHECK(covered(derivative<BackwardRidders, 4>(exp_below, 1.0), e));
    // The example of ForwardRidders' comment in deriv.hpp: log, NaN below 0.5, at 0.5. Ridders fails, ForwardRidders
    // gives 2 to about 1e-14 relative, with an estimate of about 2e-12 (4 * 9.4e-15 and 2 * 1.7e-12 here; the
    // prototype's run of this case gives the reference).
    auto const log_above = [](double t) { return t < 0.5 ? std::nan("") : std::log(t); };
    CHECK(failed(derivative<Ridders>(log_above, 0.5), dv::error::non_finite));
    CHECK(accurate<1>(log_above, 0.5, 2.0, { 9.4e-15, 1.7e-12, 10 }));

    // sqrt and log near 0, where fn varies on the scale x, far below the default step: after untrusted results the
    // restarts start below the smallest step tried, and reach the scale of x within the levels.
    auto const sqrt = [](double t) { return std::sqrt(t); };
    auto const log = [](double t) { return std::log(t); };
    CHECK(accurate<1>(sqrt, 1e-4, sqrt_n(1, 1e-4), { 1.3e-13, 2.0e-12, 21 }));
    CHECK(accurate<1>(log, 1e-4, log_n(1, 1e-4), { 6.0e-13, 9.4e-12, 21 }));
    CHECK(accurate<1>(sqrt, 1e-8, sqrt_n(1, 1e-8), { 6.4e-14, 1.7e-12, 33 }));
    CHECK(accurate<1>(log, 1e-8, log_n(1, 1e-8), { 1.8e-12, 1.5e-11, 33 }));
    CHECK(accurate<2>(sqrt, 1e-4, sqrt_n(2, 1e-4), { 1.8e-10, 8.7e-9, 41 }));
    CHECK(accurate<2>(log, 1e-4, log_n(2, 1e-4), { 1.7e-11, 1.4e-8, 41 }));
    CHECK(accurate<2>(sqrt, 1e-8, sqrt_n(2, 1e-8), { 6.7e-11, 1.8e-9, 65 }));
    CHECK(accurate<2>(log, 1e-8, log_n(2, 1e-8), { 5.8e-10, 2.3e-8, 65 }));
    CHECK(accurate<3>(sqrt, 1e-4, sqrt_n(3, 1e-4), { 8.6e-8, 1.5e-5, 61 }));
    CHECK(accurate<3>(log, 1e-4, log_n(3, 1e-4), { 6.3e-8, 2.3e-5, 61 }));
    CHECK(accurate<3>(sqrt, 1e-8, sqrt_n(3, 1e-8), { 6.5e-8, 9.1e-7, 97 }));
    CHECK(accurate<3>(log, 1e-8, log_n(3, 1e-8), { 6.3e-7, 2.6e-6, 97 }));
    CHECK(accurate<4>(sqrt, 1e-4, sqrt_n(4, 1e-4), { 1.6e-6, 7.8e-4, 77 }));
    CHECK(accurate<4>(log, 1e-4, log_n(4, 1e-4), { 1.4e-5, 2.5e-4, 77 }));
    CHECK(accurate<4>(sqrt, 1e-8, sqrt_n(4, 1e-8), { 4.9e-6, 1.7e-4, 129 }));
    CHECK(accurate<4>(log, 1e-8, log_n(4, 1e-8), { 2.9e-6, 2.3e-4, 129 }));

    // A pole 1e-4 behind x, never sampled, which makes fn vary on that scale.
    auto const behind = [](double t) { return 1.0 / (t + 1e-4); };
    CHECK(accurate<1>(behind, 0.0, pole_n(1, -1e-4), { 8.4e-14, 2.0e-12, 22 }));
    CHECK(accurate<2>(behind, 0.0, pole_n(2, -1e-4), { 4.6e-11, 1.3e-9, 43 }));
    CHECK(accurate<3>(behind, 0.0, pole_n(3, -1e-4), { 6.6e-9, 2.2e-6, 64 }));
    CHECK(accurate<4>(behind, 0.0, pole_n(4, -1e-4), { 8.4e-7, 6.8e-4, 81 }));

    // Beyond the reach of the default step, log at 1e-12: every tableau is untrusted and the levels run out, so the
    // outcome is not_converged (docs/PHASE10.1_API.md, Behaviour B) after 1 + 32 N calls: fn(x) once, then N new
    // points at each of the 32 levels. best holds the last untrusted result, which is wrong (90 to 100% off) and
    // flagged by an estimate of at least |value| / 4, in the header's own expression. Its value against the prototype
    // ridders5.py, run 2026-12-17 with numpy's log. Bound: 1e-8 of the value. A libm whose log is an ulp of 25
    // (3.6e-15) off at a point moves the N-th difference by at most 2^N of that over h^N, with h >= 2^-36: 5e-15
    // of these values for N = 1 and 3e-12 for N = 4, and the tableau amplifies it about 3.5 times (deriv.hpp); the
    // points x + k h are exact in h, a power of two, so a fused a * b + c moves nothing.
    auto const flagged = []<int N>(std::integral_constant<int, N>, auto fn, double prototype) {
        int calls = 0;
        auto const r = derivative<ForwardRidders, N>(Counted{ fn, &calls }, 1e-12);
        if (!deriv_check::unconverged(r)) return false;
        Estimate<double> const &best = *r.error().best;
        return *best.abs_error >= std::abs(best.value) / 4
               && std::abs(best.value - prototype) <= 1e-8 * std::abs(prototype) && calls == 1 + 32 * N;
    };
    CHECK(flagged(std::integral_constant<int, 1>{}, log, 9.92866417709531e10));
    CHECK(flagged(std::integral_constant<int, 2>{}, log, -1.704053997528932e21));
    CHECK(flagged(std::integral_constant<int, 3>{}, log, 2.917969793115284e31));
    CHECK(flagged(std::integral_constant<int, 4>{}, log, -4.9399693623014664e41));

    // Between the reach and that flag, sqrt at 1e-11 and 2^-39 (exact in double): the result is wrong without the flag,
    // but within about twice its estimate (the header's "either ... or"). References: the closed form 1 / (2 sqrt x),
    // exact to an ulp, and the prototype ridders5.py, run 2026-11-10: at 1e-11 the value 147296.58 (6.84% off) with an
    // estimate of 16054.16 (10.2%); at 2^-39 the value 248370.85 (33.0% off) with an estimate of 55025.26 (14.8%, so
    // the error is 2.22 times it); 33 evaluations each. Bounds: the error within 10% of the prototype's and the
    // estimate within a factor 2 of it, room for a target that fuses a * b + c or a later change of the tableau; sqrt
    // is correctly rounded, so libm does not move these.
    auto const unflagged = [](double x, double proto_error, double proto_estimate) {
        int calls = 0;
        auto const root = [](double t) { return std::sqrt(t); };
        auto const r = derivative<ForwardRidders>(Counted{ .fn = root, .calls = &calls }, x);
        if (!r) return false;
        double const exact = 0.5 / std::sqrt(x);
        double const error = std::abs(r->value - exact) / exact;
        double const estimate = *r->abs_error / exact;
        return std::abs(error - proto_error) <= 0.1 * proto_error && estimate >= proto_estimate / 2
            && estimate <= 2 * proto_estimate && 4 * *r->abs_error < std::abs(r->value) && error <= 3 * estimate
            && calls == 33;
    };
    CHECK(unflagged(1e-11, 0.0684, 0.102));
    CHECK(unflagged(0x1p-39, 0.330, 0.148));
}

TEST_CASE("onesided: fn is evaluated on one side of x only, restarts included")
{
    auto const sides = []<int N>(std::integral_constant<int, N>, auto fn, double x) {
        double lowest = std::numeric_limits<double>::infinity();
        double highest = -lowest;
        auto const forward = derivative<ForwardRidders, N>(Recorded{ fn, &lowest, &highest }, x);
        bool const above = forward.has_value() && lowest == x && highest > x;
        lowest = std::numeric_limits<double>::infinity();
        highest = -lowest;
        auto const mirrored = [&fn](double t) { return fn(-t); };
        auto const backward = derivative<BackwardRidders, N>(Recorded{ mirrored, &lowest, &highest }, -x);
        return above && backward.has_value() && highest == -x && lowest < -x;
    };
    // log at 1e-6 restarts after untrusted results; the pole 1e-4 behind 0 too.
    auto const log = [](double t) { return std::log(t); };
    auto const behind = [](double t) { return 1.0 / (t + 1e-4); };
    CHECK(sides(std::integral_constant<int, 1>{}, log, 1e-6));
    CHECK(sides(std::integral_constant<int, 2>{}, log, 1e-6));
    CHECK(sides(std::integral_constant<int, 3>{}, log, 1e-6));
    CHECK(sides(std::integral_constant<int, 4>{}, log, 1e-6));
    CHECK(sides(std::integral_constant<int, 1>{}, behind, 0.0));
    CHECK(sides(std::integral_constant<int, 4>{}, behind, 0.0));

    // The nodes of the example in derivative's comment (deriv.hpp): f''' by Central<2> on x +- h and x +- 2h, f'''' by
    // Backward<2> on x - 5h ... x. At x = 1 and h = 1/8 every node is exact.
    auto const extent = [](auto d) {
        double lowest = std::numeric_limits<double>::infinity();
        double highest = -lowest;
        REQUIRE(d(Recorded{ [](double t) { return std::exp(t); }, &lowest, &highest }).has_value());
        return std::pair{ lowest, highest };
    };
    CHECK(extent([](auto fn) { return derivative<nxx::deriv::Central<2>, order::third>(fn, 1.0, { .step = 0.125 }); })
          == std::pair{ 0.75, 1.25 });
    CHECK(extent([](auto fn) { return derivative<nxx::deriv::Backward<2>, 4>(fn, 1.0, { .step = 0.125 }); })
          == std::pair{ 0.375, 1.0 });
}

// BackwardRidders' untrusted result is ForwardRidders' on the mirrored function, with the sign of an odd derivative
// changed in best as in a result (docs/PHASE10.1_API.md, Behaviour B), on a jump with a closed form: fn is 0 up to
// 2^-60 and 1 above it, at x = 0, and the mirrored function at the same point. The default step is 1/32 and the
// smallest of the 32 steps is 2^-36, so every step reaches over the jump. With d the first level of a tableau:
// - f': the levels are 1 / h, each twice the one before. The first extrapolated entry (ratio 2) is 2 d + (2 d - d)
//   = 3 d, and it changed by 2 d from its parent; every later entry changes by 4 d or more.
// - f'': the levels are (0 - 2 + 1) / h^2 = -1 / h^2, each four times the one before. The first extrapolated entry
//   is 4 d + (4 d - d) = 7 d, and it changed by 6 |d|; every later entry changes by 24 |d| or more.
// So each tableau stalls at its fourth level with an untrusted result (the estimate above a quarter of the value),
// the 32 levels are 8 tableaux, and the last starts at level 28, h = 2^-33: best is 3 * 2^33 for f' and
// -7 * 2^66 for f'', exactly (every operation on these powers of two is exact), after 1 + 32 N calls. Backwards:
// -3 * 2^33 and -7 * 2^66.
namespace {

    constexpr auto jump_above = [](double t) { return t > 0x1p-60 ? 1.0 : 0.0; };
    constexpr auto jump_below = [](double t) { return jump_above(-t); };

    // jump_above, counting its calls.
    struct CountedJump
    {
        int *calls = nullptr;
        constexpr double operator()(double t) const
        {
            ++*calls;
            return jump_above(t);
        }
    };

    // Whether b and f are not_converged, and b's best is f's with the sign of an odd derivative changed: the same
    // estimate, bit for bit.
    constexpr bool mirrored_best(std::expected<Estimate<double>, dv::Failure<double>> const &b,
        std::expected<Estimate<double>, dv::Failure<double>> const &f,
        int n)
    {
        if (!deriv_check::unconverged(b) || !deriv_check::unconverged(f)) return false;
        Estimate<double> const &back = *b.error().best;
        Estimate<double> const &forward = *f.error().best;
        return back.value == (n % 2 == 1 ? -forward.value : forward.value) && back.abs_error == forward.abs_error;
    }

    // ForwardRidders on the jump and BackwardRidders on its mirror image, at 0: the forward best is `value` after
    // 1 + 32 N calls, with an estimate of at least a quarter of it, and the backward one mirrors it.
    template<int N>
    constexpr bool jump_bests(double value)
    {
        int calls = 0;
        auto const forward = derivative<ForwardRidders, N>(CountedJump{ .calls = &calls }, 0.0);
        auto const backward = derivative<BackwardRidders, N>(jump_below, 0.0);
        return mirrored_best(backward, forward, N) && forward.error().best->value == value
               && *forward.error().best->abs_error >= nxx::math::abs(value) / 4 && calls == 1 + 32 * N;
    }

} // namespace
static_assert(jump_bests<1>(0x1.8p34));
static_assert(jump_bests<2>(-0x1.cp68));

TEST_CASE("onesided: BackwardRidders is ForwardRidders on the mirrored function")
{
    // The same points, so the same values and estimates, bit for bit; the N-th derivative changes sign for odd N.
    auto const runge = [](double t) { return 1.0 / (1.0 + 25.0 * t * t); };
    auto const mirrored = [&runge](double t) { return runge(-t); };
    auto const same = []<int N>(std::integral_constant<int, N>, auto f, auto g, double x) {
        auto const b = derivative<BackwardRidders, N>(f, x);
        auto const fw = derivative<ForwardRidders, N>(g, -x);
        return b && fw && b->value == (N % 2 == 1 ? -fw->value : fw->value) && b->abs_error == fw->abs_error;
    };
    CHECK(same(std::integral_constant<int, 1>{}, runge, mirrored, 0.3));
    CHECK(same(std::integral_constant<int, 2>{}, runge, mirrored, 0.3));
    CHECK(same(std::integral_constant<int, 3>{}, runge, mirrored, 0.3));
    CHECK(same(std::integral_constant<int, 4>{}, runge, mirrored, 0.3));
    CHECK(same(std::integral_constant<int, 3>{}, runge, mirrored, -2.5));

    // An untrusted result too: log at 1e-12, where the levels run out (the case above). Both are not_converged, and
    // BackwardRidders' best is ForwardRidders' with the sign of an odd derivative changed, as a result's is
    // (docs/PHASE10.1_API.md, Behaviour B).
    auto const log = [](double t) { return std::log(t); };
    auto const log_mirrored = [](double t) { return std::log(-t); };
    auto const same_best = []<int N>(std::integral_constant<int, N>, auto f, auto g, double x) {
        return mirrored_best(derivative<BackwardRidders, N>(f, x), derivative<ForwardRidders, N>(g, -x), N);
    };
    CHECK(same_best(std::integral_constant<int, 1>{}, log_mirrored, log, -1e-12));
    CHECK(same_best(std::integral_constant<int, 2>{}, log_mirrored, log, -1e-12));
    CHECK(same_best(std::integral_constant<int, 3>{}, log_mirrored, log, -1e-12));
    CHECK(same_best(std::integral_constant<int, 4>{}, log_mirrored, log, -1e-12));
    // The constant-expression case above at run time.
    CHECK(jump_bests<1>(0x1.8p34));
    CHECK(jump_bests<2>(-0x1.cp68));
}

// x that is not finite, and a step that is not positive and finite, are refused by both one-sided methods for every
// order, as invalid_argument with an empty best and before fn is called (docs/PHASE10.1_API.md, Behaviour A): these
// compile only because fn is not called (deriv_check::uncallable); the run-time twins below count the calls, in the
// six real types.
namespace {

    template<typename T, typename F>
    constexpr bool refuse_first(F const &fn)
    {
        return deriv_check::refuses_point_and_step<ForwardRidders, 1, T>(fn)
               && deriv_check::refuses_point_and_step<BackwardRidders, 1, T>(fn);
    }

    template<typename T, typename F>
    constexpr bool refuse_above_first(F const &fn)
    {
        return deriv_check::refuses_point_and_step<ForwardRidders, 2, T>(fn)
               && deriv_check::refuses_point_and_step<ForwardRidders, 3, T>(fn)
               && deriv_check::refuses_point_and_step<ForwardRidders, 4, T>(fn)
               && deriv_check::refuses_point_and_step<BackwardRidders, 2, T>(fn)
               && deriv_check::refuses_point_and_step<BackwardRidders, 3, T>(fn)
               && deriv_check::refuses_point_and_step<BackwardRidders, 4, T>(fn);
    }

    // float above f' selects the overload that warns, which a call inside a template cannot silence (silence.hpp):
    // its refusals are spelled out here, for both methods and each order from 2 to 4.
    NUMERIXX_SILENCE_BEGIN
    constexpr bool float_refusals_above_first(deriv_check::CountedIdentity<float> const &fn)
    {
        using deriv_check::refused;
        constexpr float nan = std::numeric_limits<float>::quiet_NaN();
        constexpr float infinite = std::numeric_limits<float>::infinity();
        return refused(derivative<ForwardRidders, 2>(fn, nan))
               && refused(derivative<ForwardRidders, 2>(fn, 1.0F, { .step = 0.0F }))
               && refused(derivative<ForwardRidders, 3>(fn, infinite, { .step = 0.25F }))
               && refused(derivative<ForwardRidders, 3>(fn, 1.0F, { .step = nan }))
               && refused(derivative<ForwardRidders, 4>(fn, -infinite))
               && refused(derivative<ForwardRidders, 4>(fn, 1.0F, { .step = -0.25F }))
               && refused(derivative<BackwardRidders, 2>(fn, infinite))
               && refused(derivative<BackwardRidders, 2>(fn, 1.0F, { .step = infinite }))
               && refused(derivative<BackwardRidders, 3>(fn, nan, { .step = 0.25F }))
               && refused(derivative<BackwardRidders, 3>(fn, 1.0F, { .step = -0.0F }))
               && refused(derivative<BackwardRidders, 4>(fn, nan))
               && refused(derivative<BackwardRidders, 4>(fn, 1.0F, { .step = -infinite }));
    }
    NUMERIXX_SILENCE_END

} // namespace
static_assert(refuse_first<float>(deriv_check::uncallable<float>));
static_assert(refuse_first<double>(deriv_check::uncallable<double>));
static_assert(refuse_first<long double>(deriv_check::uncallable<long double>));
static_assert(refuse_above_first<double>(deriv_check::uncallable<double>));
static_assert(refuse_above_first<long double>(deriv_check::uncallable<long double>));
static_assert(float_refusals_above_first(deriv_check::uncallable<float>));

// A step that leaves no two consecutive levels is refused the same way, by both methods and for every order
// (docs/PHASE10.1_API.md, Behaviour B; deriv_check.hpp says why each of these steps leaves none). The boundary step
// runs in the built-in types, where the rounding is known exactly, at x = 1 for ForwardRidders and at x = -1 for
// BackwardRidders, whose points lie on the other side.
namespace {

    template<int N, typename T, typename F>
    constexpr bool refuse_step(F const &fn)
    {
        return deriv_check::extrapolation_refuses_step<ForwardRidders, N, T>(fn)
               && deriv_check::extrapolation_refuses_step<BackwardRidders, N, T>(fn)
               && (!std::numeric_limits<T>::is_iec559
                   || (deriv_check::extrapolation_refuses_at_boundary<ForwardRidders, N, T>(fn, 1)
                       && deriv_check::extrapolation_refuses_at_boundary<BackwardRidders, N, T>(fn, -1)));
    }

    template<typename T, typename F>
    constexpr bool refuse_step_above_first(F const &fn)
    { return refuse_step<2, T>(fn) && refuse_step<3, T>(fn) && refuse_step<4, T>(fn); }

    // float above f', spelled out as above: the step far below the resolution of x, the boundary step, and x at the
    // largest value, which MSVC cl leaves to the run-time case (deriv_check::evaluates_at_largest).
    NUMERIXX_SILENCE_BEGIN
    constexpr bool float_step_refusals_above_first(deriv_check::CountedIdentity<float> const &fn)
    {
        using deriv_check::refused;
        constexpr float smallest = std::numeric_limits<float>::min();
        constexpr float eps = std::numeric_limits<float>::epsilon();
        constexpr float largest = std::numeric_limits<float>::max();
        return refused(derivative<ForwardRidders, 2>(fn, 1.0F, { .step = smallest }))
               && refused(derivative<ForwardRidders, 3>(fn, 1.0F, { .step = eps }))
               && (!deriv_check::evaluates_at_largest<float>() || refused(derivative<ForwardRidders, 4>(fn, largest)))
               && refused(derivative<BackwardRidders, 2>(fn, -1.0F, { .step = eps }))
               && (!deriv_check::evaluates_at_largest<float>() || refused(derivative<BackwardRidders, 3>(fn, -largest)))
               && refused(derivative<BackwardRidders, 4>(fn, 1.0F, { .step = smallest }));
    }
    NUMERIXX_SILENCE_END

} // namespace
static_assert(refuse_step<1, float>(deriv_check::uncallable<float>));
static_assert(refuse_step<1, double>(deriv_check::uncallable<double>));
static_assert(refuse_step<1, long double>(deriv_check::uncallable<long double>));
static_assert(refuse_step_above_first<double>(deriv_check::uncallable<double>));
static_assert(refuse_step_above_first<long double>(deriv_check::uncallable<long double>));
static_assert(float_step_refusals_above_first(deriv_check::uncallable<float>));

TEST_CASE("onesided: a step that leaves no two levels is refused before fn is called, in six types")
{
    // The compile-time cases above at run time, with an fn that counts its calls: none.
    auto const check = []<typename T>(T const &) {
        int calls = 0;
        deriv_check::CountedIdentity<T> const counted{ &calls };
        CHECK(refuse_step<1, T>(counted));
        if constexpr (!std::same_as<T, float>) CHECK(refuse_step_above_first<T>(counted));
        CHECK(calls == 0);
    };
    check(float{});
    check(double{});
    check(static_cast<long double>(0));
    check(bin50{});
    check(bin50_et{});
    check(dec50{});
    int calls = 0;
    CHECK(float_step_refusals_above_first(deriv_check::CountedIdentity<float>{ &calls }));
    CHECK(calls == 0);

    // The other side of the boundary, in double: with h = 2^-51 at x = 1 the steps 2^-51 and 2^-52 both pass (the
    // points 1 + k 2^-52 differ), so the step is not refused, and fn is called.
    deriv_check::CountedIdentity<double> const counted{ &calls };
    CHECK(!deriv_check::refused(derivative<ForwardRidders>(counted, 1.0, { .step = 0x1p-51 })));
    CHECK(calls > 0);
    calls = 0;
    CHECK(!deriv_check::refused(derivative<BackwardRidders>(counted, -1.0, { .step = 0x1p-51 })));
    CHECK(calls > 0);
}

TEST_CASE("onesided: a bad argument is refused before fn is called, in six types")
{
    // The compile-time cases above at run time, with an fn that counts its calls: none.
    auto const check = []<typename T>(T const &) {
        int calls = 0;
        deriv_check::CountedIdentity<T> const counted{ &calls };
        CHECK(refuse_first<T>(counted));
        if constexpr (!std::same_as<T, float>) CHECK(refuse_above_first<T>(counted));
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

TEST_CASE("onesided: failures and cost")
{
    int calls = 0;
    auto const counted = [&calls](auto f) {
        calls = 0;
        return Counted{ f, &calls };
    };
    auto const identity = [](double t) { return t; };
    double const dmax = std::numeric_limits<double>::max();
    double const qnan = std::numeric_limits<double>::quiet_NaN();

    // fn(x) is part of every level: if it is not finite, no step avoids it, after 1 evaluation.
    auto const hole = [qnan](double t) { return t == 0.0 ? qnan : t; };
    CHECK(failed(derivative<ForwardRidders>(counted(hole), 0.0), dv::error::non_finite));
    CHECK(calls == 1);
    CHECK(failed(derivative<BackwardRidders, 4>(counted(hole), 0.0), dv::error::non_finite));
    CHECK(calls == 1);

    // fn finite at x only: every level fails, and the cap ends it after 32 levels, with fn(x) once. A level stops at
    // its first non-finite value, except the f'' level, which evaluates both of its points first. (The cap with every
    // evaluation made, 1 + 32 N, is the beyond-reach case above.)
    auto const only_at_1 = [qnan](double t) { return t == 1.0 ? 1.0 : qnan; };
    CHECK(failed(derivative<ForwardRidders, 1>(counted(only_at_1), 1.0), dv::error::non_finite));
    CHECK(calls == 33);
    CHECK(failed(derivative<ForwardRidders, 2>(counted(only_at_1), 1.0), dv::error::non_finite));
    CHECK(calls == 65);
    CHECK(failed(derivative<BackwardRidders, 3>(counted(only_at_1), 1.0), dv::error::non_finite));
    CHECK(calls == 33);
    CHECK(failed(derivative<ForwardRidders, 4>(counted(only_at_1), 1.0), dv::error::non_finite));
    CHECK(calls == 33);

    // x = max: every step fails the overflow check. h below the resolution of x would end the first tableau before
    // its first level. Either way the step leaves no two levels, and it is refused before fn is called, fn(x)
    // included (docs/PHASE10.1_API.md, Behaviour B; the header at 6210a6d called fn(x) once). A non-finite x: no
    // evaluation.
    CHECK(failed(derivative<ForwardRidders>(counted(identity), dmax), dv::error::invalid_argument));
    CHECK(calls == 0);
    CHECK(failed(derivative<BackwardRidders>(counted(identity), dmax), dv::error::invalid_argument));
    CHECK(calls == 0);
    CHECK(failed(derivative<ForwardRidders>(counted(identity), 1.0, { .step = 1e-300 }), dv::error::invalid_argument));
    CHECK(calls == 0);
    CHECK(failed(derivative<BackwardRidders>(counted(identity), qnan), dv::error::invalid_argument));
    CHECK(calls == 0);
    // A step that is too small where fn(x) is not finite: the step is refused first, with no call (the header at
    // 6210a6d returned non_finite after its call of fn(x)). With a usable step fn(x) decides, after 1 call, as above.
    auto const hole_at_1 = [qnan](double t) { return t == 1.0 ? qnan : t; };
    CHECK(failed(derivative<ForwardRidders>(counted(hole_at_1), 1.0, { .step = 1e-300 }), dv::error::invalid_argument));
    CHECK(calls == 0);
    CHECK(failed(derivative<BackwardRidders, 2>(counted(hole_at_1), 1.0, { .step = 1e-300 }),
                 dv::error::invalid_argument));
    CHECK(calls == 0);
    CHECK(failed(derivative<ForwardRidders>(counted(hole_at_1), 1.0), dv::error::non_finite));
    CHECK(calls == 1);
}

TEST_CASE("onesided: multiprecision types")
{
    // exp at 1, every order: the actual error within 6 times the estimate, and a trusted result (an estimate below
    // |value| / 4, the method's own test). No regression baseline: the prototype does not model these types.
    auto const check = []<typename T>(T const &) {
        auto const exp = [](T const &x) { return T(mp::exp(x)); };
        T const e = T(mp::exp(T(1)));
        auto const good = [](auto const &r, T const &exact) {
            using std::abs;
            return r && r->abs_error && T(abs(T(r->value - exact))) <= T(6) * *r->abs_error
                   && T(*r->abs_error * T(4)) < T(abs(r->value));
        };
        return good(derivative<ForwardRidders, 1>(exp, T(1)), e) && good(derivative<ForwardRidders, 2>(exp, T(1)), e)
               && good(derivative<ForwardRidders, 3>(exp, T(1)), e) && good(derivative<ForwardRidders, 4>(exp, T(1)), e)
               && good(derivative<BackwardRidders, 1>(exp, T(1)), e)
               && good(derivative<BackwardRidders, 4>(exp, T(1)), e);
    };
    CHECK(check(bin50{}));
    CHECK(check(bin50_et{}));
    CHECK(check(dec50{}));
}
