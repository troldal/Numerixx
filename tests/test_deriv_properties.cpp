// The seeded property tests of nxx::deriv (docs/deriv/PHASE10.2_API.md, Tests, "The property tests"; G7): invariants
// that every rule must keep, checked on generated cases, in addition to the example tests of the other files.
//
// Polynomial exactness compares a rule with the closed form of the polynomial's derivative, computed in exact rational
// arithmetic (boost::multiprecision::cpp_rational), never with Numerixx. Symmetry and linearity are metamorphic
// relations (D-09): they compare results of Numerixx with each other (the result at the mirrored point; a D(f) +
// b D(g), formed from two other calls), hold no reference value, and replace no closed-form check. Each tolerance is a
// rounding bound derived in the comment beside it, from the bounds for Horner's rule and for an inner product in
// Higham, Accuracy and Stability of Numerical Algorithms (higham1996accuracy in docs/references.bib; the places in that
// work are to be confirmed by the phase's source check, Q7). That a rule is exact on polynomials of degree P + N - 1 is
// the property its weights are built for: the Lagrange formula of the generator (docs/deriv/design.md, with Burden et
// al.). That negation is exact and rounding symmetric is the axiom beside nxx::real (docs/design.md, Real types).
//
// The Ridders methods' symmetry (f''' and f'''') and linearity are bounded by a multiple of the calls' estimates, not
// by rounding (docs/deriv/PHASE10.2_API.md, Tests, "The per-draw bound of Q8"): a draw's difference must stay within
// k times its sum of estimates, with k the per-draw cap the user set after Step 1's calibration run (cap(), below).
//
// Coverage compares the Ridders methods' actual error, against a closed form evaluated in a wider type, with their
// estimate, as a rate (Q2): the misses at factor 1 must stay within a binomial margin of the rate the prototype's
// studies recorded (docs/deriv/PHASE3_API.md, PHASE4_API.md, PHASE5_API.md), and no draw, a pole draw included, may
// exceed the same per-draw cap.
//
// The draws come from the engine's raw 64-bit values, which the standard fixes, and never through a standard
// distribution, whose algorithm differs between standard libraries (D-10): so the five toolchains see the same cases.
// Every value is built from those bits by exact operations: x = k / 16, h = 2^-s, integer coefficients and
// parameters k / 16. The functions of the three per-draw invariants use + - * / only, whose results are the same on
// every toolchain, where a libm's exp or sin is not.

#include <numerixx/deriv.hpp>

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <boost/multiprecision/cpp_int.hpp>
#include <doctest/doctest.h>

#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <format>
#include <iomanip>
#include <limits>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>

namespace mp = boost::multiprecision;
namespace dv = nxx::deriv;

using bin50 = mp::cpp_bin_float_50;
using bin50_et = mp::number<mp::cpp_bin_float<50>, mp::et_on>;
using dec50 = mp::cpp_dec_float_50;

namespace {

    // The seed of every property case, printed by each, so that a failing draw can be repeated.
    constexpr std::uint64_t seed = 20261218;

    // The draws per property and type (docs/deriv/PHASE10.2_API.md, Tests, "Draws and run time", the table; Q3's
    // answer): the stencil properties take the first number, the Ridders methods' properties the second.
    struct Draws
    {
        int stencils = 0;
        int ridders = 0;
    };

    constexpr Draws draws_double{ .stencils = 1000, .ridders = 1000 };
    constexpr Draws draws_float{ .stencils = 50, .ridders = 50 };
    constexpr Draws draws_long_double{ .stencils = 50, .ridders = 50 };
    constexpr Draws draws_multiprecision{ .stencils = 50, .ridders = 10 };

    // Calls f(std::type_identity<T>{}, name, draws) for the six types of the property tests.
    template<typename F>
    void for_each_type(F const &f)
    {
        f(std::type_identity<float>{}, std::string("float"), draws_float);
        f(std::type_identity<double>{}, std::string("double"), draws_double);
        f(std::type_identity<long double>{}, std::string("long double"), draws_long_double);
        f(std::type_identity<bin50>{}, std::string("cpp_bin_float_50"), draws_multiprecision);
        f(std::type_identity<bin50_et>{}, std::string("cpp_bin_float_50 with expression templates"),
            draws_multiprecision);
        f(std::type_identity<dec50>{}, std::string("cpp_dec_float_50"), draws_multiprecision);
    }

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

    // The names of the rules and methods, for the messages.
    template<int P>
    std::string name(dv::Central<P> /*rule*/)
    { return "Central<" + std::to_string(P) + ">"; }

    template<int P>
    std::string name(dv::Forward<P> /*rule*/)
    { return "Forward<" + std::to_string(P) + ">"; }

    template<int P>
    std::string name(dv::Backward<P> /*rule*/)
    { return "Backward<" + std::to_string(P) + ">"; }

    std::string name(dv::Ridders /*method*/) { return "Ridders"; }
    std::string name(dv::ForwardRidders /*method*/) { return "ForwardRidders"; }
    std::string name(dv::BackwardRidders /*method*/) { return "BackwardRidders"; }

    // Calls f(S{}, std::integral_constant<int, N>{}) for N = 1 to 4: the four orders of one stencil or method, as
    // values, so that the visitor is a plain generic lambda.
    template<typename S, typename F>
    constexpr void for_each_order(F &f)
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

    // The 68 rules: the 20 central ones, then Forward<1> to Forward<6> and Backward<1> to Backward<6>.
    template<typename F>
    void for_each_rule(F &f)
    {
        for_each_central_rule(f);
        [&f]<int... I>(std::integer_sequence<int, I...>) {
            (for_each_order<dv::Forward<I + 1>>(f), ...);
            (for_each_order<dv::Backward<I + 1>>(f), ...);
        }(std::make_integer_sequence<int, 6>{});
    }

    // The 12 extrapolations: Ridders, ForwardRidders and BackwardRidders at f' to f''''.
    template<typename F>
    constexpr void for_each_extrapolation(F &f)
    {
        for_each_order<dv::Ridders>(f);
        for_each_order<dv::ForwardRidders>(f);
        for_each_order<dv::BackwardRidders>(f);
    }

    // sum_k |c_k| g(t_k) / (den h^N) for rule S at x with step h, t_k = x + n_k h: the scale of a rounding bound,
    // with g the magnitude that rounds at each node. The divisions follow the rule's own (by den h, then by h).
    template<typename S, int N, typename T, typename G>
    T weighted_magnitude(G const &g, T const &x, T const &h)
    {
        constexpr auto table = dv::detail::make_table<N>(S{});
        T sum = T(0);
        for (std::size_t i = 0; i < table.nodes.size(); ++i) {
            int const c = table.numerators[i];
            T const t = T(x + T(table.nodes[i]) * h);
            sum = T(sum + T(c < 0 ? -c : c) * g(t));
        }
        T scale = T(T(table.denominator) * h);
        for (int i = 1; i < N; ++i) scale = T(scale * h);
        return T(sum / scale);
    }

    // The number of nodes K of rule S for the N-th derivative.
    template<typename S, int N>
    constexpr int node_count = static_cast<int>(dv::detail::make_table<N>(S{}).nodes.size());

    // What a property case counts for one type: the checks made and the draws that failed.
    struct Tally
    {
        int checked = 0;
        int failed = 0;
    };

    // What a Ridders check of symmetry or linearity counts for one method and order: per draw the ratio of the
    // difference to the bound's sum of estimates, which must not exceed the per-draw cap (cap(), below). The largest
    // ratio is printed too, as in Step 1's calibration run (docs/deriv/PHASE10.2_API.md, The work, Step 1).
    struct Ratios
    {
        int draws = 0;
        int above_one = 0;
        double worst = 0;
        int worst_draw = -1;
        int rejected = 0; // linearity only: the draws its cancellation filter rejected for this method and order
    };

    // The ratios of the three extrapolations at f' to f'''', indexed [method][N - 1].
    using RatioTable = std::array<std::array<Ratios, 4>, 3>;

    constexpr std::size_t method_index(dv::Ridders /*method*/) { return 0; }
    constexpr std::size_t method_index(dv::ForwardRidders /*method*/) { return 1; }
    constexpr std::size_t method_index(dv::BackwardRidders /*method*/) { return 2; }

    // Records a draw's ratio, prints the draw if it is above 1 (a call whose error is above its estimate), and fails
    // it if it is above the cap.
    void record(Ratios &r, int draw, double ratio, int cap, std::string const &what, Tally &tally)
    {
        ++r.draws;
        if (ratio > 1) {
            ++r.above_one;
            MESSAGE(what, ", draw ", draw, ": ratio ", ratio);
        }
        if (ratio > cap) {
            ++tally.failed;
            FAIL_CHECK(what, ", draw ", draw, ": ratio ", ratio, " above the cap ", cap);
        }
        if (ratio > r.worst) {
            r.worst = ratio;
            r.worst_draw = draw;
        }
    }

    // Prints the calibration figures of one property in one type.
    template<typename M>
    void print_ratios(RatioTable const &table, std::string const &property, std::string const &type)
    {
        for (std::size_t n = 0; n < 4; ++n) {
            Ratios const &r = table[method_index(M{})][n];
            if (r.draws == 0 && r.rejected == 0) continue;
            MESSAGE("calibration: ", property, ", ", name(M{}), " N = ", n + 1, " in ", type, ": ", r.draws,
                " draws, ", r.above_one, " above factor 1, the largest ratio ", r.worst, " at draw ", r.worst_draw,
                "; ", r.rejected, " rejected for cancellation");
        }
    }

    // "ok", or the reason a call failed, for the messages.
    template<typename R>
    std::string outcome(R const &r)
    { return r ? std::string("ok") : std::format("{}", r.error().reason); }

    // |difference| / estimates as a double; 0 for no difference, infinite for a difference with no estimate.
    template<typename T>
    double ratio(T const &difference, T const &estimates)
    {
        T const d = nxx::math::abs(difference);
        if (d == T(0)) return 0;
        if (!(estimates > T(0))) return std::numeric_limits<double>::infinity();
        return static_cast<double>(T(d / estimates));
    }

    // Whether a result of a Ridders method has a finite value and a finite estimate. The checks that judge a draw by
    // the estimates (Ridders symmetry at f''' and f'''', and linearity) fail a draw for which this is false, as a
    // failed call does: with a NaN every comparison of record() is false, and the linearity check's beyond becomes 0,
    // so the draw would count as a pass (WR-01 of the code review, the gap that C1 of the independent review closed in
    // check_coverage; docs/deriv/PHASE10.2_API.md). The library returns non_finite for such a value; this catches a
    // change of that contract. A Ridders method always gives an estimate, so a result without one is not accepted.
    template<typename T>
    constexpr bool finite_result(dv::Estimate<T> const &r)
    { return r.abs_error.has_value() && nxx::math::isfinite(r.value) && nxx::math::isfinite(*r.abs_error); }

    // A result for the message of a draw that finite_result rejects: its value and its estimate, or "none" where it
    // has no estimate, so that the message shows which part is not finite (IN-02 of the re-review).
    template<typename T>
    std::string text(dv::Estimate<T> const &r)
    { return text(r.value) + " +- " + (r.abs_error ? text(*r.abs_error) : std::string("none")); }

    // The test of finite_result, on estimates built by hand, never by Numerixx; the same cases run at run time in the
    // test case "finite_result rejects a value or an estimate that is not finite".
    constexpr double quiet_nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double infinity = std::numeric_limits<double>::infinity();
    static_assert(finite_result(dv::Estimate<double>{ .value = 1.0, .abs_error = 0.5 }));
    static_assert(!finite_result(dv::Estimate<double>{ .value = quiet_nan, .abs_error = 0.5 }));
    static_assert(!finite_result(dv::Estimate<double>{ .value = infinity, .abs_error = 0.5 }));
    static_assert(!finite_result(dv::Estimate<double>{ .value = -infinity, .abs_error = 0.5 }));
    static_assert(!finite_result(dv::Estimate<double>{ .value = 1.0, .abs_error = quiet_nan }));
    static_assert(!finite_result(dv::Estimate<double>{ .value = 1.0, .abs_error = infinity }));
    static_assert(!finite_result(dv::Estimate<double>{ .value = 1.0, .abs_error = std::nullopt }));

    // The Ridders methods' one-sided rules in float above f'' are left out of symmetry, linearity and coverage
    // (docs/deriv/PHASE10.2_API.md, the table of Q8: ForwardRidders f''' worst ratio 27 in float, PHASE5_API.md:174;
    // f'''' unstudied, with the precision warning's noise).
    template<typename M, int N, typename T>
    constexpr bool left_out = std::same_as<T, float> && !std::same_as<M, dv::Ridders> && N >= 3;

    // Linearity also leaves Ridders f'''' in float out: the user's decision of 2026-12-18 at Step 1's Task 3
    // checkpoint (docs/deriv/PHASE10.2_API.md, Q8). On draw 5, a smooth rational, the call on fn ended in
    // not_converged while those on f and g succeeded: behaviour the user judged correct in float above f', but a draw
    // the linearity bound cannot judge.
    template<typename M, int N, typename T>
    constexpr bool left_out_of_linearity =
        left_out<M, N, T> || (std::same_as<T, float> && std::same_as<M, dv::Ridders> && N == 4);

    // The number of the twelve extrapolations of for_each_extrapolation that coverage judges in type T, those that
    // left_out does not leave out, and the same for linearity with left_out_of_linearity. The cases pin their counts
    // of checks with these (coverage_in, linearity_in).
    template<typename T>
    constexpr int judged_in_coverage()
    {
        int count = 0;
        auto visit = [&count](auto method, auto order) {
            if constexpr (!left_out<decltype(method), decltype(order)::value, T>) ++count;
        };
        for_each_extrapolation(visit);
        return count;
    }

    template<typename T>
    constexpr int judged_in_linearity()
    {
        int count = 0;
        auto visit = [&count](auto method, auto order) {
            if constexpr (!left_out_of_linearity<decltype(method), decltype(order)::value, T>) ++count;
        };
        for_each_extrapolation(visit);
        return count;
    }

    // The counts of Q8's table, by hand: coverage leaves out ForwardRidders and BackwardRidders at f''' and f'''' in
    // float, so it judges 12 - 4 = 8 there; linearity also leaves out Ridders f'''' in float, 8 - 1 = 7; in every
    // other type nothing is left out, 12. These are the independent anchor of the pins: a count taken from the same
    // iteration alone would follow a method or an order dropped from it. Each of the six types of for_each_type has
    // its anchor, since a predicate that left out a method in long double or a 50-digit type would otherwise change
    // the expected count and the iteration alike, and the cases would still pass (the second Codex review, C3).
    static_assert(judged_in_coverage<float>() == 8);
    static_assert(judged_in_coverage<double>() == 12);
    static_assert(judged_in_coverage<long double>() == 12);
    static_assert(judged_in_coverage<bin50>() == 12);
    static_assert(judged_in_coverage<bin50_et>() == 12);
    static_assert(judged_in_coverage<dec50>() == 12);
    static_assert(judged_in_linearity<float>() == 7);
    static_assert(judged_in_linearity<double>() == 12);
    static_assert(judged_in_linearity<long double>() == 12);
    static_assert(judged_in_linearity<bin50>() == 12);
    static_assert(judged_in_linearity<bin50_et>() == 12);
    static_assert(judged_in_linearity<dec50>() == 12);

    // The per-draw cap k of Ridders' estimate, for coverage, symmetry and linearity alike (docs/deriv/PHASE10.2_API.md,
    // the table of Q8; the answers to Q2 and Q8, written after the user saw Step 1's calibration run on 2026-12-18):
    // the larger of 4 and the study's worst ratio, which is 4 wherever a study exists, and 6 where none does. The
    // studies' worst ratios: Ridders in double 3.6, 1.5, 2.0 and 0.94 for f' to f'''' (PHASE3_API.md:194-195,
    // PHASE4_API.md:250-254), in float 3.1, 1.4, 2.0 and 1.2 (PHASE3_API.md:194-195, PHASE4_API.md:257-260,
    // 390-391); the one-sided methods in double 2.6 (f', PHASE5_API.md:130-131; f' to f'''' over 10,800 cases,
    // test_onesided.cpp:5-6), in float f'' 4.0 (test_onesided.cpp:237, PHASE5_API.md:232). No study exists for the
    // one-sided f' in float, long double and the 50-digit types: 6, the existing tests' factor (test_ridders.cpp:3).
    // The largest ratios of the calibration run on the five toolchains were 1.57 (coverage), 1.00004 (linearity)
    // and 0.22 (symmetry).
    template<typename M, int N, typename T>
    constexpr int cap()
    {
        if constexpr (std::same_as<T, double>) return 4;
        else if constexpr (std::same_as<T, float>) return std::same_as<M, dv::Ridders> || N == 2 ? 4 : 6;
        else return 6;
    }

    // The reach of an extrapolation's initial step, K h0: its first level samples fn within K h0 of x. Ridders' levels
    // use Central<2> for f' and f'' (K = 1) and the five-point rules for f''' and f'''' (K = 2), from h0 =
    // max(|x|, 1) / 32 for f' and max(|x|, 1) / 4 above it; the one-sided methods use Forward<1>, whose N-th
    // derivative reaches N h0, from h0 = max(|x|, 1) / 32 (default_step's comment in deriv.hpp).
    template<typename M, int N>
    constexpr int initial_nodes()
    {
        // An else branch, not a return after the if: cl's C4702 flags the return after a discarded branch.
        if constexpr (std::same_as<M, dv::Ridders>) return N <= 2 ? 1 : 2;
        else return N;
    }

    template<typename M, int N, typename T>
    T initial_reach(T const &x)
    { return T(T(initial_nodes<M, N>()) * dv::default_step<M, N>(x)); }

    // ---- 1. Polynomial exactness ----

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

    // Polynomial exactness of rule S for the N-th derivative at one draw (docs/deriv/PHASE10.2_API.md, Tests, 1).
    //
    // Why the rule is exact: its weights make the moments M_j = sum_k c_k n_k^j zero for every j != N up to
    // N + P - 1, and M_N = N! den (the Lagrange formula of the generator, docs/deriv/design.md, with Burden et al.).
    // So for deg p <= P + N - 1 the weighted sum is exactly den h^N p^(N)(x) (Taylor's theorem, which has no
    // remainder for a polynomial). Central<2> f' and f'' do not use the table, and are exact too: with dyadic x and
    // h the actual distance is 2h and the actual offsets are h. With |x| <= 2, h >= 1/16 and nodes within 9 of 0,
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
        constexpr int nodes = node_count<S, N>;
        Polynomial const p = draw_polynomial(engine, dv::detail::make_table<N>(S{}).order + N - 1);
        auto const fn = [p](T const &t) { return horner(p, t, false); };
        auto const r = dv::derivative_of<S, N>(fn, dv::Options<T>{ .step = h })(x);
        T const exact = static_cast<T>(exact_derivative(p, N, mp::cpp_rational(k, 16)));
        T const weighted = weighted_magnitude<S, N>([&p](T const &t) { return horner(p, t, true); }, x, h);
        T const tolerance = T(T(2 * p.degree + nodes + N + 6) * std::numeric_limits<T>::epsilon()
                              * T(weighted + nxx::math::abs(exact)));
        ++tally.checked;
        if (r && nxx::math::abs(T(r->value - exact)) <= tolerance) return;
        ++tally.failed;
        FAIL_CHECK("draw ", draw, ": ", name(S{}), " N = ", N, " in ", type, ", x = ", text(x), ", h = ", text(h),
            ", p = ", text(p), ": ", r ? "result " + text(r->value) : std::string("a failure"), ", exact ",
            text(exact), ", tolerance ", text(tolerance));
    }

    // The exactness case in one type: per draw one x and h, and for each of the 68 rules its own polynomial.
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
            for_each_rule(visit);
        }
        INFO("exactness in ", type, ": ", tally.failed, " of ", tally.checked, " checks failed");
        CHECK(tally.checked == 68 * draws);
        CHECK(tally.failed == 0);
    }

    // ---- 2. Symmetry ----

    // g(u) = (c0 + c1 u) / (1 + d u) with d = d16 / 16 > 0, no pole on the real line; fn is g(t * t), exactly even,
    // or t * g(t * t), exactly odd: (-t) * (-t) = t * t exactly, and negation is exact and rounding symmetric, so
    // fn(-t) = +-fn(t) bit for bit.
    struct Parity
    {
        int c0 = 0;
        int c1 = 0;
        int d16 = 1;
        bool odd = false;
    };

    template<typename T>
    T parity_value(Parity const &f, T const &t)
    {
        T const u = T(t * t);
        T const g = T(T(T(f.c0) + T(f.c1) * u) / T(T(1) + T(T(f.d16) / T(16)) * u));
        return f.odd ? T(t * g) : g;
    }

    std::string text(Parity const &f)
    {
        return std::string(f.odd ? "t * " : "") + "g(t * t), g(u) = (" + std::to_string(f.c0) + " + "
             + std::to_string(f.c1) + " u) / (1 + " + std::to_string(f.d16) + "/16 u)";
    }

    // The sign s of D(-x) = s D(x): (-1)^N for an even fn, (-1)^(N + 1) for an odd one.
    template<int N>
    int mirror_sign(Parity const &f)
    { return ((N + (f.odd ? 1 : 0)) % 2 == 0) ? 1 : -1; }

    // Symmetry of a central stencil at one draw (docs/deriv/PHASE10.2_API.md, Tests, 2).
    //
    // Bit for bit for Central<2> f' and f'': every operation at -x is the mirror of one at x. For f' the points x +- h
    // at -x are the negated points at x, the numerator is negated or kept exactly, and the actual distance is the
    // same; for f'' the offsets h_lo and h_hi swap, the two first differences swap and change sign, and their
    // difference and the sum of the offsets are the same. The tolerance is 0.
    //
    // Within a rounding bound for the other stencils: at -x the weighted sum adds the same terms in the reverse node
    // order. Each of the two sums is within gamma_K sum_k |c_k| |f_k| of the exact sum of the same computed values
    // (higham1996accuracy, the bound for an inner product; to be confirmed, Q7), and the divisions add at most N
    // roundings, so |D(-x) -+ D(x)| <= 2 gamma_(K+N) sum_k |c_k| |f_k| / (den h^N). The tolerance
    // (K + N + 2) eps sum_k |c_k| |f_k| / (den h^N), with the f_k the computed values (the same in both runs),
    // covers it while n u << 1.
    template<typename S, int N, typename T>
    void check_stencil_symmetry(Parity const &f, int draw, T const &x, T const &h, std::string const &type,
        Tally &tally)
    {
        auto const fn = [f](T const &t) { return parity_value(f, t); };
        auto const d = dv::derivative_of<S, N>(fn, dv::Options<T>{ .step = h });
        auto const at_x = d(x);
        T const minus_x = T(-x);
        auto const at_minus_x = d(minus_x);
        constexpr bool mirrored = std::same_as<S, dv::Central<2>> && N <= 2;
        T tolerance = T(0);
        if constexpr (!mirrored) {
            T const weighted =
                weighted_magnitude<S, N>([&fn](T const &t) { return nxx::math::abs(T(fn(t))); }, x, h);
            tolerance = T(T(node_count<S, N> + N + 2) * std::numeric_limits<T>::epsilon() * weighted);
        }
        ++tally.checked;
        T const expected = at_x ? T(T(mirror_sign<N>(f)) * at_x->value) : T(0);
        if (at_x && at_minus_x && nxx::math::abs(T(at_minus_x->value - expected)) <= tolerance) return;
        ++tally.failed;
        FAIL_CHECK("draw ", draw, ": ", name(S{}), " N = ", N, " in ", type, ", x = ", text(x), ", h = ", text(h),
            ", fn = ", text(f), ": at x ", at_x ? text(at_x->value) : std::string("a failure"), ", at -x ",
            at_minus_x ? text(at_minus_x->value) : std::string("a failure"), ", tolerance ", text(tolerance));
    }

    // Symmetry of Ridders at one draw, from the default step, which depends on |x| only.
    //
    // Bit for bit for f' and f'': the levels are Central<2>'s two mirrored rules (above), the floors add the same two
    // terms in the other order (addition is commutative bit for bit), and the tableau is odd in its entries
    // ((r - p) / (f - 1) negated is (-r - (-p)) / (f - 1) exactly; distance and sum_fits are symmetric), so the
    // mirrored run takes the same path. The tolerance is 0.
    //
    // f''' and f'''': their levels use the five-point rules, whose sums at -x round differently, and a difference of
    // one rounding can flip a stall or a best-entry comparison, so the mirrored run can take another path and the two
    // results differ by the size of the estimates (the research's Pitfall 6). Their bound is k (e_x + e_-x), with k
    // the per-draw cap of Q8's answer: the two exact derivatives are equal or opposite, so the bound holds whenever
    // each call's error is within k times its estimate. The check: |D(-x) -+ D(x)| / (e_x + e_-x) <= cap().
    template<int N, typename T>
    void check_ridders_symmetry(Parity const &f, int draw, T const &x, std::string const &type, Tally &tally,
        RatioTable &ratios)
    {
        auto const fn = [f](T const &t) { return parity_value(f, t); };
        auto const d = dv::derivative_of<dv::Ridders, N>(fn, dv::Options<T>{});
        auto const at_x = d(x);
        T const minus_x = T(-x);
        auto const at_minus_x = d(minus_x);
        ++tally.checked;
        if (!at_x || !at_minus_x) {
            ++tally.failed;
            FAIL_CHECK("draw ", draw, ": Ridders N = ", N, " in ", type, ", x = ", text(x), ", fn = ", text(f),
                ": a call failed, at x ", outcome(at_x), ", at -x ",
                outcome(at_minus_x));
            return;
        }
        if (!finite_result(*at_x) || !finite_result(*at_minus_x)) {
            ++tally.failed;
            FAIL_CHECK("draw ", draw, ": Ridders N = ", N, " in ", type, ", x = ", text(x), ", fn = ", text(f),
                ": at x ", text(*at_x), ", at -x ", text(*at_minus_x), ": a value or an estimate is not finite");
            return;
        }
        T const expected = T(T(mirror_sign<N>(f)) * at_x->value);
        if constexpr (N <= 2) {
            if (at_minus_x->value == expected) return;
            ++tally.failed;
            FAIL_CHECK("draw ", draw, ": Ridders N = ", N, " in ", type, ", x = ", text(x), ", fn = ", text(f),
                ": at x ", text(at_x->value), ", at -x ", text(at_minus_x->value), ", not mirrored bit for bit");
        } else {
            T const estimates = T(*at_x->abs_error + *at_minus_x->abs_error);
            record(ratios[0][N - 1], draw, ratio(T(at_minus_x->value - expected), estimates),
                cap<dv::Ridders, N, T>(),
                "symmetry, Ridders N = " + std::to_string(N) + " in " + type + ", x = " + text(x) + ", fn = "
                    + text(f),
                tally);
        }
    }

    // The symmetry case in one type: per draw one fn, x and h; the 20 central rules, and Ridders at f' to f'''' in
    // the first draws.ridders draws.
    template<typename T>
    void symmetry_in(std::string const &type, Draws draws)
    {
        std::mt19937_64 engine(seed); // NOLINT(bugprone-random-generator-seed): fixed, so that the case is repeatable
        Tally tally;
        RatioTable ratios{};
        for (int draw = 0; draw < draws.stencils; ++draw) {
            Parity const f{ .c0 = integer(engine(), -3, 3),
                .c1 = integer(engine(), -3, 3),
                .d16 = integer(engine(), 1, 32),
                .odd = integer(engine(), 0, 1) == 1 };
            T const x = sixteenths<T>(integer(engine(), 4, 48)); // x in [1/4, 3]
            T const h = half_power<T>(integer(engine(), 2, 6)); // h = 2^-s, s from 2 to 6
            auto visit = [&](auto rule, auto order) {
                check_stencil_symmetry<decltype(rule), decltype(order)::value>(f, draw, x, h, type, tally);
            };
            for_each_central_rule(visit);
            if (draw < draws.ridders) {
                check_ridders_symmetry<1>(f, draw, x, type, tally, ratios);
                check_ridders_symmetry<2>(f, draw, x, type, tally, ratios);
                check_ridders_symmetry<3>(f, draw, x, type, tally, ratios);
                check_ridders_symmetry<4>(f, draw, x, type, tally, ratios);
            }
        }
        print_ratios<dv::Ridders>(ratios, "symmetry", type);
        INFO("symmetry in ", type, ": ", tally.failed, " of ", tally.checked, " checks failed");
        CHECK(tally.checked == 20 * draws.stencils + 4 * draws.ridders);
        CHECK(tally.failed == 0);
    }

    // ---- 3. Linearity ----

    // r(t) = (c0 + c1 t + c2 t^2) / (1 + d t^2), d = d16 / 16 > 0: smooth on the real line, in + - * / only.
    struct Rational
    {
        int c0 = 0;
        int c1 = 0;
        int c2 = 0;
        int d16 = 1;
    };

    template<typename T>
    T rational_value(Rational const &r, T const &t)
    {
        T const t2 = T(t * t);
        return T(T(T(r.c0) + T(r.c1) * t + T(r.c2) * t2) / T(T(1) + T(T(r.d16) / T(16)) * t2));
    }

    std::string text(Rational const &r)
    {
        return "(" + std::to_string(r.c0) + " + " + std::to_string(r.c1) + " t + " + std::to_string(r.c2)
             + " t^2) / (1 + " + std::to_string(r.d16) + "/16 t^2)";
    }

    // One draw of the linearity case: fn = a f + b g, with a and b integers from 1 to 3 with a drawn sign.
    struct Combination
    {
        Rational f;
        Rational g;
        int a = 1;
        int b = 1;
    };

    // fn's value as the test computes it: fl(fl(a F) + fl(b G)), with F and G the computed values of f and g.
    template<typename T>
    T combination_value(Combination const &c, T const &t)
    { return T(T(T(c.a) * rational_value(c.f, t)) + T(T(c.b) * rational_value(c.g, t))); }

    // |a F| + |b G|, the magnitude fn's rounding is relative to.
    template<typename T>
    T combination_magnitude(Combination const &c, T const &t)
    {
        T const af = T(T(c.a) * rational_value(c.f, t));
        T const bg = T(T(c.b) * rational_value(c.g, t));
        return T(nxx::math::abs(af) + nxx::math::abs(bg));
    }

    std::string text(Combination const &c)
    { return std::to_string(c.a) + " f + " + std::to_string(c.b) + " g, f = " + text(c.f) + ", g = " + text(c.g); }

    // Linearity of a stencil at one draw (docs/deriv/PHASE10.2_API.md, Tests, 3).
    //
    // fn's value at a point, H_k = fl(fl(a F_k) + fl(b G_k)), is within gamma_2 (|a F_k| + |b G_k|) of a F_k + b G_k,
    // with F_k and G_k the values of f and g (the same computed values in the three calls). Each of the three results
    // is within gamma_(K+N) of its weighted sum's terms (as for symmetry), and the combination a D(f) + b D(g) in T
    // adds gamma_2 of its two terms. Together, |D(fn) - (a D(f) + b D(g))| <= (2 gamma_(K+N) (1 + gamma_2) +
    // gamma_2) sum_k |c_k| (|a| |F_k| + |b| |G_k|) / (den h^N) + gamma_2 (|a D(f)| + |b D(g)|). The tolerance
    // (K + N + 3) eps sum_k |c_k| (|a| |F_k| + |b| |G_k|) / (den h^N) + 2 eps (|a D(f)| + |b D(g)|) covers it while
    // n u << 1.
    template<typename S, int N, typename T>
    void check_stencil_linearity(Combination const &c, int draw, T const &x, T const &h, std::string const &type,
        Tally &tally)
    {
        dv::Options<T> const options{ .step = h };
        auto const sum = dv::derivative_of<S, N>([c](T const &t) { return combination_value(c, t); }, options)(x);
        auto const df = dv::derivative_of<S, N>([c](T const &t) { return rational_value(c.f, t); }, options)(x);
        auto const dg = dv::derivative_of<S, N>([c](T const &t) { return rational_value(c.g, t); }, options)(x);
        ++tally.checked;
        if (sum && df && dg) {
            T const af = T(T(c.a) * df->value);
            T const bg = T(T(c.b) * dg->value);
            T const combined = T(af + bg);
            T const eps = std::numeric_limits<T>::epsilon();
            T const weighted =
                weighted_magnitude<S, N>([&c](T const &t) { return combination_magnitude(c, t); }, x, h);
            T const tolerance = T(T(node_count<S, N> + N + 3) * eps * weighted
                                  + T(2) * eps * T(nxx::math::abs(af) + nxx::math::abs(bg)));
            if (nxx::math::abs(T(sum->value - combined)) <= tolerance) return;
            ++tally.failed;
            FAIL_CHECK("draw ", draw, ": ", name(S{}), " N = ", N, " in ", type, ", x = ", text(x), ", h = ",
                text(h), ", fn = ", text(c), ": D(fn) ", text(sum->value), ", a D(f) + b D(g) ", text(combined),
                ", tolerance ", text(tolerance));
            return;
        }
        ++tally.failed;
        FAIL_CHECK("draw ", draw, ": ", name(S{}), " N = ", N, " in ", type, ", x = ", text(x), ", h = ", text(h),
            ", fn = ", text(c), ": a call failed");
    }

    // Linearity of an extrapolation at one draw, from the default step. The three runs take different paths through
    // the tableau (the summed function's levels differ by rounding), so the results differ by the size of the
    // estimates. Their bound (docs/deriv/PHASE10.2_API.md, Tests, the per-draw bound of Q8): the exact derivatives
    // satisfy (a f + b g)^(N) = a f^(N) + b g^(N), so by the triangle inequality |D(fn) - (a D(f) + b D(g))| <=
    // k (e1 + |a| e2 + |b| e3) whenever each call's error is within k times its estimate, and the combination in T
    // adds 2 eps (|a D(f)| + |b D(g)|). The check: the difference less that rounding, over e1 + |a| e2 + |b| e3, is at
    // most cap().
    //
    // The bound assumes that fn's computed value is within a few eps of |fn|, but where a f and b g nearly cancel,
    // fn's rounding is relative to |a F| + |b G|, not to |fn|. So a draw is rejected for this method and order, before
    // its calls, where |a F| + |b G| > 8 |fn| at x or at x +- R, with R this method's own initial reach; the rejection
    // is counted, and linearity_in fails where more than a fifth of the draws are rejected.
    template<typename M, int N, typename T>
    void check_extrapolation_linearity(Combination const &c, int draw, T const &x, std::string const &type,
        Tally &tally, RatioTable &ratios)
    {
        if constexpr (!left_out_of_linearity<M, N, T>) {
            Ratios &r = ratios[method_index(M{})][N - 1];
            T const reach = initial_reach<M, N>(x);
            auto const cancels = [&c](T const &t) {
                return combination_magnitude(c, t) > T(T(8) * nxx::math::abs(combination_value(c, t)));
            };
            if (cancels(x) || cancels(T(x - reach)) || cancels(T(x + reach))) {
                ++r.rejected;
                return;
            }
            dv::Options<T> const options{};
            auto const sum = dv::derivative_of<M, N>([c](T const &t) { return combination_value(c, t); }, options)(x);
            auto const df = dv::derivative_of<M, N>([c](T const &t) { return rational_value(c.f, t); }, options)(x);
            auto const dg = dv::derivative_of<M, N>([c](T const &t) { return rational_value(c.g, t); }, options)(x);
            ++tally.checked;
            if (!sum || !df || !dg) {
                ++tally.failed;
                FAIL_CHECK("draw ", draw, ": ", name(M{}), " N = ", N, " in ", type, ", x = ", text(x), ", fn = ",
                    text(c), ": a call failed, D(fn) ", outcome(sum), ", D(f) ",
                    outcome(df), ", D(g) ", outcome(dg));
                return;
            }
            if (!finite_result(*sum) || !finite_result(*df) || !finite_result(*dg)) {
                ++tally.failed;
                FAIL_CHECK("draw ", draw, ": ", name(M{}), " N = ", N, " in ", type, ", x = ", text(x), ", fn = ",
                    text(c), ": D(fn) ", text(*sum), ", D(f) ", text(*df), ", D(g) ", text(*dg),
                    ": a value or an estimate is not finite");
                return;
            }
            T const af = T(T(c.a) * df->value);
            T const bg = T(T(c.b) * dg->value);
            T const rounding = T(T(2) * std::numeric_limits<T>::epsilon() * T(nxx::math::abs(af) + nxx::math::abs(bg)));
            T const difference = nxx::math::abs(T(sum->value - T(af + bg)));
            T const beyond = difference > rounding ? T(difference - rounding) : T(0);
            T const estimates = T(*sum->abs_error + T(c.a < 0 ? -c.a : c.a) * *df->abs_error
                                  + T(c.b < 0 ? -c.b : c.b) * *dg->abs_error);
            record(r, draw, ratio(beyond, estimates), cap<M, N, T>(),
                "linearity, " + name(M{}) + " N = " + std::to_string(N) + " in " + type + ", x = " + text(x)
                    + ", fn = " + text(c),
                tally);
        }
    }

    Rational draw_rational(std::mt19937_64 &engine) // cppcheck-suppress constParameterReference ; engine() is not const
    {
        return Rational{ .c0 = integer(engine(), -3, 3),
            .c1 = integer(engine(), -3, 3),
            .c2 = integer(engine(), -3, 3),
            .d16 = integer(engine(), 1, 32) };
    }

    // An integer from 1 to 3 with a drawn sign.
    int signed_factor(std::uint64_t bits)
    { return (bits % 2 == 0 ? 1 : -1) * integer(bits / 2, 1, 3); }

    // The linearity case in one type: per draw one fn, x and h; the 68 stencil rules, and the 12 extrapolations in
    // the first draws.ridders draws.
    //
    // The stencils keep every draw: their tolerance is built on |a F_k| + |b G_k|, so cancellation in fn does not
    // break it. The Ridders methods reject draws with cancellation, each for itself (check_extrapolation_linearity),
    // and the case fails for a method, order and type where more than a fifth of its draws are rejected, so that a
    // filter that rejects nearly everything is seen. The user's decision of 2026-12-18 at Step 1's Task 3 checkpoint
    // changed this rule (docs/deriv/PHASE10.2_API.md, Tests, Linearity): as first approved, one filter with the
    // largest reach of the twelve methods rejected whole draws, stencils included, with a guard of a tenth, and it
    // rejected 172 of 1,000 draws in double and 8 of 50 in every other type.
    template<typename T>
    void linearity_in(std::string const &type, Draws draws)
    {
        std::mt19937_64 engine(seed); // NOLINT(bugprone-random-generator-seed): fixed, so that the case is repeatable
        Tally tally;
        RatioTable ratios{};
        for (int draw = 0; draw < draws.stencils; ++draw) {
            Combination c{ .f = draw_rational(engine), .g = draw_rational(engine) };
            c.a = signed_factor(engine());
            c.b = signed_factor(engine());
            T const x = sixteenths<T>(integer(engine(), 4, 48)); // x in [1/4, 3]
            T const h = half_power<T>(integer(engine(), 2, 6)); // h = 2^-s, s from 2 to 6
            auto visit = [&](auto rule, auto order) {
                check_stencil_linearity<decltype(rule), decltype(order)::value>(c, draw, x, h, type, tally);
            };
            for_each_rule(visit);
            if (draw < draws.ridders) {
                auto extrapolate = [&](auto method, auto order) {
                    check_extrapolation_linearity<decltype(method), decltype(order)::value>(c, draw, x, type, tally,
                        ratios);
                };
                for_each_extrapolation(extrapolate);
            }
        }
        print_ratios<dv::Ridders>(ratios, "linearity", type);
        print_ratios<dv::ForwardRidders>(ratios, "linearity", type);
        print_ratios<dv::BackwardRidders>(ratios, "linearity", type);
        int rejected = 0; // the draws the cancellation filters rejected, over all methods and orders
        for (std::size_t m = 0; m < ratios.size(); ++m) {
            for (std::size_t n = 0; n < ratios[m].size(); ++n) {
                Ratios const &r = ratios[m][n];
                rejected += r.rejected;
                // Left out of linearity in this type: no draw was judged or rejected (a failed call fails the case).
                if (r.draws + r.rejected == 0) continue;
                INFO("linearity in ", type, ", method ", m, " (Ridders, Forward, Backward), N = ", n + 1, ": ",
                    r.rejected, " of ", draws.ridders, " draws rejected for cancellation");
                CHECK(5 * r.rejected <= draws.ridders);
            }
        }
        // The exact count (IN-03 of the code review): each of the 68 stencil rules once per draw, and each judged
        // extrapolation once per draw of the first draws.ridders, as a check or as a draw its filter rejected. The
        // expected count follows the same iteration and left_out_of_linearity, so a method or an order dropped there
        // is caught by the anchors of judged_in_linearity at compile time; this check fails where a path returns
        // before the count, or where this case's own iteration skips a method or an order (IN-01 of the re-review).
        constexpr int judged = judged_in_linearity<T>();
        INFO("linearity in ", type, ": ", tally.checked, " checks and ", rejected, " rejected draws, expected 68 x ",
            draws.stencils, " + ", judged, " x ", draws.ridders, " in all");
        CHECK(tally.checked + rejected == 68 * draws.stencils + judged * draws.ridders);
        INFO("linearity in ", type, ": ", tally.failed, " of ", tally.checked, " checks failed");
        CHECK(tally.failed == 0);
    }

    // ---- 4. Coverage, as a rate ----

    // The type of the reference value for T: a wider type, in which the closed forms are an independent
    // high-precision value (docs/deriv/PHASE10.2_API.md, Tests, 4): its error is below 2^-50 of the value, far under
    // any estimate of T.
    template<typename T>
    struct Wider
    {
        using type = mp::cpp_bin_float_100; // for the three 50-digit types
    };

    template<>
    struct Wider<float>
    {
        using type = double;
    };

    template<>
    struct Wider<double>
    {
        using type = bin50;
    };

    template<>
    struct Wider<long double>
    {
        using type = bin50;
    };

    // One generated function of the coverage case, with closed-form derivatives (D-09): exp(a t), a = ka / 8 in
    // [-3, 3]; sin(b t + c), b = kb / 8 in [1/2, 5], c = kc / 8 in [0, 3]; 1 / (t - p), with p = x -+ kd / 16. Every
    // parameter is dyadic, so it is exact in T and in the reference type alike.
    struct Generated
    {
        int family = 0; // 0 exp, 1 sin, 2 the pole
        int ka = 0;
        int kb = 0;
        int kc = 0;
        int kd = 0;      // the pole's distance from x in sixteenths
        int side = 1;    // the pole's side: +1 ahead of x, -1 behind it
    };

    std::string text(Generated const &g, int kx)
    {
        if (g.family == 0) return "exp(" + std::to_string(g.ka) + "/8 t)";
        if (g.family == 1) return "sin(" + std::to_string(g.kb) + "/8 t + " + std::to_string(g.kc) + "/8)";
        return "1 / (t - p), p = " + std::to_string(kx) + "/16 " + (g.side > 0 ? "+ " : "- ")
             + std::to_string(g.kd) + "/16";
    }

    // The pole as kx / 16 + side kd / 16, in type U.
    template<typename U>
    U pole(Generated const &g, int kx)
    { return U(U(kx + g.side * g.kd) / U(16)); }

    // fn in T. exp and sin are computed in the wider type W and rounded once to T, so that fn is accurate to T's
    // precision on every toolchain, which Ridders' rounding floor assumes: under Emscripten std::exp(long double)
    // returns the double result widened (113-bit long double; the probe of Step 1's calibration run), and fn's noise
    // there reached 316 times the estimate (the user's decision of 2026-12-18, Option A; docs/deriv/PHASE10.2_API.md,
    // Tests, 4). The pole uses + - * / in T. t converts to W exactly in the binary types (W has more digits), and
    // within 1e-100 of its value from cpp_dec_float_50.
    template<typename T>
    T generated_value(Generated const &g, int kx, T const &t)
    {
        using W = Wider<T>::type;
        using std::exp;
        using std::sin;
        W const u = static_cast<W>(t);
        if (g.family == 0) return static_cast<T>(W(exp(W(W(W(g.ka) / W(8)) * u))));
        if (g.family == 1) return static_cast<T>(W(sin(W(W(W(W(g.kb) / W(8)) * u) + W(W(g.kc) / W(8))))));
        return T(T(1) / T(t - pole<T>(g, kx)));
    }

    // The N-th derivative of the generated function at x = kx / 16 by its closed form, in the type W:
    // a^N exp(a x); b^N sin(b x + c + N pi / 2), which is b cos, -b^2 sin, -b^3 cos and b^4 sin for N = 1 to 4;
    // (-1)^N N! / (x - p)^(N + 1).
    template<int N, typename W>
    W closed_form(Generated const &g, int kx)
    {
        using std::cos;
        using std::exp;
        using std::sin;
        W const x = W(W(kx) / W(16));
        if (g.family == 0) {
            W const a = W(W(g.ka) / W(8));
            W power = W(1);
            for (int i = 0; i < N; ++i) power = W(power * a);
            return W(power * W(exp(W(a * x))));
        }
        if (g.family == 1) {
            W const b = W(W(g.kb) / W(8));
            W const u = W(W(b * x) + W(W(g.kc) / W(8)));
            W power = W(1);
            for (int i = 0; i < N; ++i) power = W(power * b);
            W const wave = (N % 2 == 1) ? W(cos(u)) : W(sin(u));
            int const sign = (N % 4 == 1 || N % 4 == 0) ? 1 : -1;
            return W(W(sign) * power * wave);
        }
        W const distance = W(x - pole<W>(g, kx));
        W power = distance;
        for (int i = 0; i < N; ++i) power = W(power * distance);
        int factorial = 1;
        for (int i = 2; i <= N; ++i) factorial *= i;
        return W(W(N % 2 == 0 ? factorial : -factorial) / power);
    }

    // The factor-1 coverage rate a study recorded for a method, order and type, the p of Q2's rule; 0 where no study
    // recorded one (long double, the multiprecision types, the one-sided methods above f' and in float), where the
    // per-draw cap alone applies (docs/deriv/PHASE10.2_API.md, Tests, 4). The places:
    // - Ridders in double, 99.3, 99.7, 99.6 and 100% for f' to f'''' (PHASE3_API.md:194-195; PHASE4_API.md:250-254);
    // - Ridders in float, 99.0, 99.4, 99.5 and 99.6% (PHASE3_API.md:194-195; PHASE4_API.md:257-260);
    // - ForwardRidders and BackwardRidders f' in double, 99.4% (PHASE5_API.md:130-131; BackwardRidders is the forward
    //   method on fn(-t) by construction, so the forward figure applies).
    // A draw is covered when the actual error is at most abs_error, as the studies counted it.
    template<typename M, int N, typename T>
    constexpr double study_rate()
    {
        constexpr std::array<double, 4> ridders_double{ 0.993, 0.997, 0.996, 1.000 };
        constexpr std::array<double, 4> ridders_float{ 0.990, 0.994, 0.995, 0.996 };
        if constexpr (std::same_as<M, dv::Ridders> && std::same_as<T, double>) return ridders_double[N - 1];
        else if constexpr (std::same_as<M, dv::Ridders> && std::same_as<T, float>) return ridders_float[N - 1];
        else if constexpr (!std::same_as<M, dv::Ridders> && std::same_as<T, double> && N == 1) return 0.994;
        else return 0;
    }

    // Q2's rule: with n draws and the study's rate p, the case passes when the misses are at most
    // n (1 - p) + 3 sqrt(n p (1 - p)) + 1, rounded down: three standard deviations of the binomial count, plus one,
    // so that a correct method fails by chance about once in a thousand runs and a rate clearly below the study's
    // fails. 15 of 1,000 for Ridders f' in double (7 + 7.91 + 1), 3 of 50 in float (0.5 + 2.11 + 1), 1 where p = 1.
    // std::sqrt is correctly rounded, so every toolchain gets the same count.
    int allowed_misses(int n, double p)
    {
        double const expected = n * (1 - p);
        double const spread = 3 * std::sqrt(n * p * (1 - p));
        return static_cast<int>(std::floor(expected + spread + 1));
    }

    // What the coverage case counts for one method and order in one type.
    struct Coverage
    {
        int draws = 0;
        int misses = 0;          // draws whose actual error is above the estimate
        double worst = 0;        // the largest ratio of actual error to estimate, pole draws apart
        int worst_draw = -1;
        double worst_pole = 0;   // the same over the pole draws, printed apart: no study recorded a figure for them
        int worst_pole_draw = -1;
    };

    using CoverageTable = std::array<std::array<Coverage, 4>, 3>;

    // The coverage of method M for the N-th derivative at one draw: the actual error against the estimate. A miss
    // is printed with its draw, method, order, function and ratio (D-11).
    template<typename M, int N, typename T>
    void check_coverage(Generated const &g, int kx, int draw, std::string const &type, Tally &tally,
        CoverageTable &table)
    {
        if constexpr (!left_out<M, N, T>) {
            using W = Wider<T>::type;
            Coverage &c = table[method_index(M{})][N - 1];
            T const x = sixteenths<T>(kx);
            auto const r =
                dv::derivative_of<M, N>([g, kx](T const &t) { return generated_value(g, kx, t); }, dv::Options<T>{})(
                    x);
            ++tally.checked;
            if (!r) {
                ++tally.failed;
                FAIL_CHECK("draw ", draw, ": ", name(M{}), " N = ", N, " in ", type, ", x = ", kx, "/16, fn = ",
                    text(g, kx), ": the call failed, ", outcome(r));
                return;
            }
            W const error = nxx::math::abs(W(static_cast<W>(r->value) - closed_form<N, W>(g, kx)));
            W const estimate = static_cast<W>(*r->abs_error);
            // A value or an estimate that is not finite would pass every comparison below, since each is false
            // with a NaN: so it fails here, as a failed call does (C1 of the independent review,
            // docs/deriv/PHASE10.2_API.md). The library returns non_finite for such a value; this catches a change
            // of that contract.
            if (!nxx::math::isfinite(error) || !nxx::math::isfinite(estimate)) {
                ++tally.failed;
                FAIL_CHECK("draw ", draw, ": ", name(M{}), " N = ", N, " in ", type, ", x = ", kx, "/16, fn = ",
                    text(g, kx), ": the error ", static_cast<double>(error), " or the estimate ",
                    static_cast<double>(estimate), " is not finite");
                return;
            }
            double ratio_now = 0;
            if (error > W(0))
                ratio_now = estimate > W(0) ? static_cast<double>(W(error / estimate))
                                            : std::numeric_limits<double>::infinity();
            ++c.draws;
            if (error > estimate) {
                ++c.misses;
                MESSAGE("coverage miss: ", name(M{}), " N = ", N, " in ", type, ", draw ", draw, ", x = ", kx,
                    "/16, fn = ", text(g, kx), ": ratio ", ratio_now);
            }
            bool const at_pole = g.family == 2;
            // The per-draw cap (Q2's answer), for every draw, the pole draws included (C2 of the independent review,
            // docs/deriv/PHASE10.2_API.md): the cap bounds the error over the estimate, which is the same claim at a
            // pole. Without it a pole draw where no study rate applies would check nothing but success. Step 1's
            // calibration run measured 0.62 as the largest pole ratio on the five toolchains, a sixth of the cap.
            if (ratio_now > cap<M, N, T>()) {
                ++tally.failed;
                FAIL_CHECK("draw ", draw, ": ", name(M{}), " N = ", N, " in ", type, ", x = ", kx, "/16, fn = ",
                    text(g, kx), ": ratio ", ratio_now, " above the cap ", cap<M, N, T>());
            }
            double &worst = at_pole ? c.worst_pole : c.worst;
            if (ratio_now > worst) {
                worst = ratio_now;
                (at_pole ? c.worst_pole_draw : c.worst_draw) = draw;
            }
        }
    }

    // The pole's distance in sixteenths for method M and order N, from one raw draw: kd / 16 in [1/16, 4] and at
    // least twice the reach of the initial step, K h0 (initial_reach), so that the first level does not straddle the
    // pole. The reach is the library's own: initial_reach reads dv::default_step, so the bound follows a change of the
    // default step (IN-02 of the code review). Twice the reach in sixteenths is 32 K h0, computed in double from
    // x = kx / 16, and exact there: x is dyadic, and h0 is max(|x|, 1) over a power of two.
    template<typename M, int N>
    int pole_distance(std::uint64_t bits, int kx)
    {
        double const twice_reach = 32 * initial_reach<M, N>(sixteenths<double>(kx));
        int const lowest = static_cast<int>(std::ceil(twice_reach)); // rounded up
        // The draw's range [lowest, 64] must not be empty: integer() does not check it, and a larger default step
        // would need a larger upper limit (WR-01 of the re-review).
        REQUIRE_MESSAGE(lowest <= 64, "pole_distance: twice the initial reach, ", lowest, "/16, exceeds 4");
        return integer(bits, lowest < 1 ? 1 : lowest, 64);
    }

    // The coverage case in one type: per draw one x, one generated function and its parameters, and the twelve
    // methods and orders (those of Q8's table that are not left out). For the pole, each method gets its own distance
    // (pole_distance) and, for the one-sided methods, the side the rule does not sample: behind x for ForwardRidders,
    // ahead of it for BackwardRidders; a pole ahead of x inside the span is the case PHASE5_API.md:280 records as
    // uncovered, which this rate would not reproduce. For Ridders the side is drawn.
    //
    // The rule (Q2's answer): the misses at factor 1 within the binomial margin of the study's rate, where a study
    // recorded one; and no draw, a pole draw included, above the per-draw cap (cap(), check_coverage). The largest
    // ratios are printed too, as in Step 1's calibration run.
    template<typename T>
    void coverage_in(std::string const &type, int draws)
    {
        std::mt19937_64 engine(seed); // NOLINT(bugprone-random-generator-seed): fixed, so that the case is repeatable
        Tally tally;
        CoverageTable table{};
        for (int draw = 0; draw < draws; ++draw) {
            int const kx = integer(engine(), 4, 48); // x in [1/4, 3], the studies' regime
            Generated const g{ .family = integer(engine(), 0, 2),
                .ka = integer(engine(), -24, 24),
                .kb = integer(engine(), 4, 40),
                .kc = integer(engine(), 0, 24) };
            std::uint64_t const distance_bits = engine();
            int const ridders_side = integer(engine(), 0, 1) == 1 ? 1 : -1;
            auto visit = [&](auto method, auto order) {
                using M = decltype(method);
                constexpr int n = decltype(order)::value;
                Generated h = g;
                h.kd = pole_distance<M, n>(distance_bits, kx);
                if constexpr (std::same_as<M, dv::ForwardRidders>) h.side = -1;
                else if constexpr (std::same_as<M, dv::BackwardRidders>) h.side = 1;
                else h.side = ridders_side;
                check_coverage<M, n, T>(h, kx, draw, type, tally, table);
            };
            for_each_extrapolation(visit);
        }
        auto const report = [&]<typename M>(M /*method*/) {
            for (std::size_t n = 0; n < 4; ++n) {
                Coverage const &c = table[method_index(M{})][n];
                if (c.draws == 0) continue; // left out in this type
                MESSAGE("calibration: coverage, ", name(M{}), " N = ", n + 1, " in ", type, ": ", c.draws, " draws, ",
                    c.misses, " above factor 1, the largest ratio ", c.worst, " at draw ", c.worst_draw,
                    ", over the pole draws ", c.worst_pole, " at draw ", c.worst_pole_draw);
            }
        };
        report(dv::Ridders{});
        report(dv::ForwardRidders{});
        report(dv::BackwardRidders{});
        // The rate, where a study recorded one.
        auto rate = [&](auto method, auto order) {
            using M = decltype(method);
            constexpr int n = decltype(order)::value;
            constexpr double p = study_rate<M, n, T>();
            if constexpr (p > 0) {
                Coverage const &c = table[method_index(M{})][n - 1];
                int const allowed = allowed_misses(c.draws, p);
                INFO("coverage, ", name(M{}), " N = ", n, " in ", type, ": ", c.misses, " misses of ", c.draws,
                    ", at most ", allowed, " by the study's rate ", p);
                CHECK(c.misses <= allowed);
            }
        };
        for_each_extrapolation(rate);
        // The exact count (IN-03 of the code review): each judged method and order once per draw. The expected count
        // follows the same iteration and left_out, so a method or an order dropped there is caught by the anchors of
        // judged_in_coverage at compile time; this check fails where a path returns before the count, or where this
        // case's own iteration skips a method or an order (IN-01 of the re-review).
        constexpr int judged = judged_in_coverage<T>();
        INFO("coverage in ", type, ": ", tally.checked, " checks, expected ", judged, " x ", draws);
        CHECK(tally.checked == judged * draws);
        INFO("coverage in ", type, ": ", tally.failed, " of ", tally.checked,
            " checks failed (a call that failed, or a draw above the cap)");
        CHECK(tally.failed == 0);
    }

    // The fixed instances (docs/deriv/PHASE10.2_API.md, Tests, "Fixed instances"), each value derived by hand.
    constexpr auto square = [](double const &t) { return t * t; };
    constexpr auto cube = [](double const &t) { return t * t * t; };
    constexpr auto fourth_power = [](double const &t) { return t * t * t * t; };
    constexpr auto two_squares_less_cube = [](double const &t) { return 2 * (t * t) - t * t * t; };

    // Exactness: Central<4> f' of t^4 at 1 with h = 1/2 is 4. The values at 0, 1/2, 3/2, 2 are 0, 1/16, 81/16, 16,
    // exact; the sum in node order with the numerators {1, -8, 8, -1} is 0 - 1/2 + 81/2 - 16 = 24, exact at every
    // step; the divisor 12 times 1/2 is 6; 24 / 6 = 4.
    static_assert(dv::derivative<dv::Central<4>>(fourth_power, 1.0, { .step = 0.5 })->value == 4.0);

    // Symmetry: Central<2> f'' of t^4 at 1 and at -1 with h = 1/2 are both 12.5. The values at 1/2, 1, 3/2 are 1/16,
    // 1 and 81/16; the first differences 65/16 / (1/2) = 65/8 and 15/16 / (1/2) = 15/8; their difference 25/4 over
    // (1/2 + 1/2) / 2 = 1/2 is 25/2, every step exact (f''(1) = 12, and the rule's error h^2 f''''/12 = 1/2).
    static_assert(dv::derivative<dv::Central<2>, 2>(fourth_power, 1.0, { .step = 0.5 })->value == 12.5);
    static_assert(dv::derivative<dv::Central<2>, 2>(fourth_power, -1.0, { .step = 0.5 })->value == 12.5);

    // Linearity: Central<2> f' at 1 with h = 1/2 of t^2 is 2 and of t^3 is 3.25 ((27/8 - 1/8) / 1), and of
    // 2 t^2 - t^3 it is (9/8 - 3/8) / 1 = 0.75 = 2 * 2 - 3.25, every step exact.
    static_assert(dv::derivative(square, 1.0, { .step = 0.5 })->value == 2.0);
    static_assert(dv::derivative(cube, 1.0, { .step = 0.5 })->value == 3.25);
    static_assert(dv::derivative(two_squares_less_cube, 1.0, { .step = 0.5 })->value == 2 * 2.0 - 3.25);

} // namespace

// The cases of finite_result's static_asserts, at run time.
TEST_CASE("deriv: property: finite_result rejects a value or an estimate that is not finite")
{
    CHECK(finite_result(dv::Estimate<double>{ .value = 1.0, .abs_error = 0.5 }));
    CHECK_FALSE(finite_result(dv::Estimate<double>{ .value = quiet_nan, .abs_error = 0.5 }));
    CHECK_FALSE(finite_result(dv::Estimate<double>{ .value = infinity, .abs_error = 0.5 }));
    CHECK_FALSE(finite_result(dv::Estimate<double>{ .value = -infinity, .abs_error = 0.5 }));
    CHECK_FALSE(finite_result(dv::Estimate<double>{ .value = 1.0, .abs_error = quiet_nan }));
    CHECK_FALSE(finite_result(dv::Estimate<double>{ .value = 1.0, .abs_error = infinity }));
    CHECK_FALSE(finite_result(dv::Estimate<double>{ .value = 1.0, .abs_error = std::nullopt }));
}

TEST_CASE("deriv: property: a stencil is exact on polynomials of its degree")
{
    MESSAGE("seed ", seed);
    // The fixed instance at run time, beside its static_assert above.
    CHECK(dv::derivative<dv::Central<4>>(fourth_power, 1.0, { .step = 0.5 })->value == 4.0);
    for_each_type([](auto tag, std::string const &type, Draws draws) {
        exactness_in<typename decltype(tag)::type>(type, draws.stencils);
    });
}

TEST_CASE("deriv: property: central rules are symmetric for even and odd functions")
{
    MESSAGE("seed ", seed);
    CHECK(dv::derivative<dv::Central<2>, 2>(fourth_power, 1.0, { .step = 0.5 })->value == 12.5);
    CHECK(dv::derivative<dv::Central<2>, 2>(fourth_power, -1.0, { .step = 0.5 })->value == 12.5);
    for_each_type([](auto tag, std::string const &type, Draws draws) {
        symmetry_in<typename decltype(tag)::type>(type, draws);
    });
}

TEST_CASE("deriv: property: rules are linear in fn")
{
    MESSAGE("seed ", seed);
    CHECK(dv::derivative(square, 1.0, { .step = 0.5 })->value == 2.0);
    CHECK(dv::derivative(cube, 1.0, { .step = 0.5 })->value == 3.25);
    CHECK(dv::derivative(two_squares_less_cube, 1.0, { .step = 0.5 })->value == 2 * 2.0 - 3.25);
    for_each_type([](auto tag, std::string const &type, Draws draws) {
        linearity_in<typename decltype(tag)::type>(type, draws);
    });
}

TEST_CASE("deriv: property: Ridders' estimate covers its error")
{
    MESSAGE("seed ", seed);
    for_each_type([](auto tag, std::string const &type, Draws draws) {
        coverage_in<typename decltype(tag)::type>(type, draws.ridders);
    });
}
