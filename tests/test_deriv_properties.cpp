// The seeded property tests of nxx::deriv (docs/deriv/PHASE10.2_API.md, Tests, "The property tests"; G7): invariants
// that every rule must keep, checked on generated cases, in addition to the example tests of the other files.
//
// Polynomial exactness compares a rule with the closed form of the polynomial's derivative, computed in exact rational
// arithmetic (boost::multiprecision::cpp_rational), never with Numerixx. Each tolerance is a rounding bound derived in
// the comment beside it, from the bounds for Horner's rule and for an inner product in Higham, Accuracy and Stability
// of Numerical Algorithms (higham1996accuracy in docs/references.bib; the places in that work are to be confirmed by
// the phase's source check, Q7). That a rule is exact on polynomials of degree P + N - 1 is the property its weights
// are built for: the Lagrange formula of the generator (docs/deriv/design.md, with Burden et al.).
//
// The draws come from the engine's raw 64-bit values, which the standard fixes, and never through a standard
// distribution, whose algorithm differs between standard libraries (D-10): so the five toolchains see the same cases.
// Every value is built from those bits by exact operations: x = k / 16, h = 2^-s and integer coefficients.

#include <numerixx/deriv.hpp>

#include <boost/multiprecision/cpp_int.hpp>
#include <doctest/doctest.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>

namespace mp = boost::multiprecision;
namespace dv = nxx::deriv;

namespace {

    // The seed of every property case, printed by each, so that a failing draw can be repeated.
    constexpr std::uint64_t seed = 20261218;

    // An integer in [lo, hi] from one raw draw of the engine. The remainder is the standard's arithmetic on the
    // engine's fixed output, so every toolchain gets the same integer; its slight bias toward small values does not
    // matter here.
    int integer(std::uint64_t bits, int lo, int hi)
    { return lo + static_cast<int>(bits % static_cast<std::uint64_t>(hi - lo + 1)); }

    // k / 16: exact in every binary type and in a decimal one (at most four decimal places).
    template<typename T>
    T sixteenths(int k)
    { return T(T(k) / T(16)); }

    // 2^-s by halving, each halving exact in a binary type and, for the small s used here, in a decimal one.
    template<typename T>
    T half_power(int s)
    {
        T h = T(1);
        for (int i = 0; i < s; ++i) h = T(h / T(2));
        return h;
    }

    // A value with every digit the type keeps, for the messages of a failing draw.
    template<typename T>
    std::string text(T const &v)
    {
        std::ostringstream out;
        out << std::setprecision(std::numeric_limits<T>::max_digits10) << v;
        return out.str();
    }

    // The names of the rules, for the messages.
    template<int P>
    std::string name(dv::Central<P> /*rule*/)
    { return "Central<" + std::to_string(P) + ">"; }

    // Calls f(S{}, std::integral_constant<int, N>{}) for N = 1 to 4: the four orders of one stencil, as values, so that
    // the visitor is a plain generic lambda.
    template<typename S, typename F>
    void for_each_order(F &f)
    {
        [&f]<int... I>(std::integer_sequence<int, I...>) {
            (f(S{}, std::integral_constant<int, I + 1>{}), ...);
        }(std::make_integer_sequence<int, 4>{});
    }

    // The same for the five central stencils, Central<2> to Central<10>: 20 rules, in a fixed order.
    template<typename F>
    void for_each_central_rule(F &f)
    {
        [&f]<int... I>(std::integer_sequence<int, I...>) {
            (for_each_order<dv::Central<2 * (I + 1)>>(f), ...);
        }(std::make_integer_sequence<int, 5>{});
    }

    // A polynomial sum_i a[i] t^i with small integer coefficients, of degree at most 14.
    struct Polynomial
    {
        std::array<int, 15> a{};
        int degree = 0;
    };

    // The coefficients in -3 ... 3, each from its own draw.
    Polynomial draw_polynomial(std::mt19937_64 &engine, int degree) // cppcheck-suppress constParameterReference ; engine() is not const
    {
        Polynomial p{ .degree = degree };
        for (int i = 0; i <= degree; ++i) p.a[static_cast<std::size_t>(i)] = integer(engine(), -3, 3);
        return p;
    }

    std::string text(Polynomial const &p)
    {
        std::string s = "[";
        for (int i = 0; i <= p.degree; ++i)
            s += (i == 0 ? "" : ", ") + std::to_string(p.a[static_cast<std::size_t>(i)]);
        return s + "] (coefficients from t^0 up)";
    }

    // p(t) by Horner's rule in T, as fn evaluates it; with magnitudes, P~(t) = sum_i |a_i| |t|^i, the scale of
    // Horner's rounding error.
    template<typename T>
    T horner(Polynomial const &p, T const &t, bool magnitudes)
    {
        T const point = magnitudes ? nxx::math::abs(t) : t;
        T v = T(0);
        for (int i = p.degree; i >= 0; --i) {
            int const c = p.a[static_cast<std::size_t>(i)];
            v = T(v * point + T(magnitudes && c < 0 ? -c : c));
        }
        return v;
    }

    // p^(N)(x) exactly: sum_{i >= N} a_i i! / (i - N)! x^(i - N), by Horner's rule on the derivative's coefficients.
    mp::cpp_rational exact_derivative(Polynomial const &p, int n, mp::cpp_rational const &x)
    {
        mp::cpp_rational v = 0;
        for (int i = p.degree; i >= n; --i) {
            long long falling = 1; // i (i - 1) ... (i - N + 1)
            for (int j = 0; j < n; ++j) falling *= i - j;
            v = v * x + mp::cpp_rational(p.a[static_cast<std::size_t>(i)]) * falling;
        }
        return v;
    }

    // What a property case counts for one rule in one type: the checks made and the draws that failed.
    struct Tally
    {
        int checked = 0;
        int failed = 0;
    };

    // Polynomial exactness of rule S for the N-th derivative at one draw (docs/deriv/PHASE10.2_API.md, Tests, 1).
    //
    // Why the rule is exact: its weights make the moments M_j = sum_k c_k n_k^j zero for every j != N up to
    // N + P - 1, and M_N = N! den (the Lagrange formula of the generator, docs/deriv/design.md, with Burden et al.).
    // So for deg p <= P + N - 1 the weighted sum is exactly den h^N p^(N)(x) (Taylor's theorem, which has no
    // remainder for a polynomial). Central<2> f' and f'' do not use the table, and are exact too: with dyadic x and
    // h the actual distance is 2h and the actual offsets are h. With |x| <= 2, h >= 1/16 and nodes within 13 of 0,
    // every point x + n_k h is exact in every type (at most 12 significant bits).
    //
    // The bound. Let u = eps / 2, gamma_n = n u / (1 - n u), and for the rule's K nodes with numerators c_k and
    // denominator den, P~(t) = sum_i |a_i| |t|^i.
    // (1) fn's value at t_k by Horner's rule: |p^(t_k) - p(t_k)| <= gamma_2d P~(t_k) (higham1996accuracy, the
    //     chapter on polynomials; the place to be confirmed, Q7).
    // (2) The weighted sum, term by term in node order, is an inner product of exact integers and computed values:
    //     its error is at most gamma_K sum_k |c_k| |p^(t_k)| (higham1996accuracy, the lemma that introduces gamma_n
    //     and the bound for an inner product; to be confirmed, Q7). With (1 + theta_a)(1 + theta_b) = 1 + theta_(a+b):
    //     |sum - den h^N p^(N)(x)| <= gamma_(2d+K) sum_k |c_k| P~(t_k).
    // (3) The divisions: by den h (exact: den h is exact, and the quotient rounds once), then by h N - 1 times (exact
    //     in a binary type with h a power of two; one rounding each in a decimal type): at most N roundings, so
    //     |D - p^(N)(x)| <= gamma_(2d+K+N) sum_k |c_k| P~(t_k) / (den h^N) + gamma_N |p^(N)(x)|.
    // The tolerance (2d + K + N + 6) eps (sum_k |c_k| P~(t_k) / (den h^N) + |p^(N)(x)|) is at least twice that bound
    // while n u << 1 (gamma_n <= 1.01 n u there), which also covers the reference's one rounding to T, the second
    // difference's few extra roundings and the rounding of the tolerance itself. The weights come from
    // detail::make_table<N>(S{}), the rule's own integers: they scale the bound and are no reference value.
    template<typename S, int N, typename T>
    void check_exactness(std::mt19937_64 &engine, int draw, T const &x, T const &h, int k, std::string const &type,
        Tally &tally)
    {
        constexpr auto table = dv::detail::make_table<N>(S{});
        constexpr int nodes = static_cast<int>(table.nodes.size());
        Polynomial const p = draw_polynomial(engine, table.order + N - 1);
        auto const fn = [p](T const &t) { return horner(p, t, false); };
        auto const r = dv::derivative_of<S, N>(fn, dv::Options<T>{ .step = h })(x);
        T const exact = static_cast<T>(exact_derivative(p, N, mp::cpp_rational(k, 16)));
        T weighted = T(0);
        for (std::size_t i = 0; i < table.nodes.size(); ++i) {
            int const c = table.numerators[i];
            T const t = T(x + T(table.nodes[i]) * h);
            weighted = T(weighted + T(c < 0 ? -c : c) * horner(p, t, true));
        }
        T scale = T(T(table.denominator) * h);
        for (int i = 1; i < N; ++i) scale = T(scale * h);
        T const tolerance = T(T(2 * p.degree + nodes + N + 6) * std::numeric_limits<T>::epsilon()
                              * T(weighted / scale + nxx::math::abs(exact)));
        ++tally.checked;
        if (r && nxx::math::abs(T(r->value - exact)) <= tolerance) return;
        ++tally.failed;
        FAIL_CHECK("draw ", draw, ": ", name(S{}), " N = ", N, " in ", type, ", x = ", text(x), ", h = ", text(h),
            ", p = ", text(p), ": ", r ? "result " + text(r->value) : std::string("a failure"), ", exact ",
            text(exact), ", tolerance ", text(tolerance));
    }

    // The exactness case in one type: per draw one x and h, and for each rule its own polynomial.
    template<typename T>
    void exactness_in(std::string const &type, int draws)
    {
        std::mt19937_64 engine(seed); // NOLINT(bugprone-random-generator-seed): fixed, so that the case is repeatable
        Tally tally;
        for (int draw = 0; draw < draws; ++draw) {
            int const k = integer(engine(), -32, 32); // x = k / 16, |x| <= 2
            T const x = sixteenths<T>(k);
            T const h = half_power<T>(integer(engine(), 1, 4)); // h = 2^-s, s from 1 to 4
            auto visit = [&](auto rule, auto order) {
                check_exactness<decltype(rule), decltype(order)::value>(engine, draw, x, h, k, type, tally);
            };
            for_each_central_rule(visit);
        }
        INFO("exactness in ", type, ": ", tally.failed, " of ", tally.checked, " checks failed");
        CHECK(tally.checked > 0);
        CHECK(tally.failed == 0);
    }

    // The draws per type (docs/deriv/PHASE10.2_API.md, Tests, "Draws and run time", the table; Q3's answer).
    constexpr int exactness_draws_double = 1000;

    // The fixed instance (docs/deriv/PHASE10.2_API.md, Tests, "Fixed instances"): Central<4> f' of t^4 at 1 with
    // h = 1/2 is 4. The values at 0, 1/2, 3/2, 2 are 0, 1/16, 81/16, 16, exact; the sum in node order with the
    // numerators {1, -8, 8, -1} is 0 - 1/2 + 81/2 - 16 = 24, exact at every step; the divisor 12 times 1/2 is 6;
    // 24 / 6 = 4.
    constexpr auto fourth_power = [](double const &t) { return t * t * t * t; };
    static_assert(dv::derivative<dv::Central<4>>(fourth_power, 1.0, { .step = 0.5 })->value == 4.0);

} // namespace

TEST_CASE("deriv: property: a stencil is exact on polynomials of its degree")
{
    MESSAGE("seed ", seed);
    // The fixed instance at run time, beside its static_assert above.
    CHECK(dv::derivative<dv::Central<4>>(fourth_power, 1.0, { .step = 0.5 })->value == 4.0);
    exactness_in<double>("double", exactness_draws_double);
}
