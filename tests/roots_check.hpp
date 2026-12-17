// What the nxx::roots tests share: the types, the references, the accuracy checks, the forms a failure is compared
// in, and the evaluation counters.
//
// A result must lie within abs_error of the reference plus a conditioning term c: the shift of fn's sign change from
// the exact root, fn's error budget near the root divided by |f'(root)|, derived per case (an fn of + - * /: its own
// rounding; a libm fn: a budget of 2 ulps). References are closed forms and published constants, cross-checked with
// mpmath, never Numerixx.

#pragma once

#include <numerixx/roots.hpp>

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>

#include <cstdlib>
#include <expected>
#include <limits>
#include <optional>
#include <type_traits>
#include <utility>

namespace roots_check {

    namespace mp = boost::multiprecision;
    namespace rt = nxx::roots;

    using bin50 = mp::cpp_bin_float_50;
    using bin50_et = mp::number<mp::cpp_bin_float<50>, mp::et_on>;
    using dec50 = mp::cpp_dec_float_50;

    inline constexpr double dmax = std::numeric_limits<double>::max();
    inline constexpr double dmin = std::numeric_limits<double>::denorm_min();
    inline constexpr double deps = std::numeric_limits<double>::epsilon();
    inline constexpr double dnan = std::numeric_limits<double>::quiet_NaN();
    inline constexpr double dinf = std::numeric_limits<double>::infinity();

    // 70-digit references (mpmath at 80 digits): more digits than any type tested (cpp_bin_float_50 carries about
    // 50.6 decimal digits, so a 50-digit reference would err by up to 10 of its epsilons).
    inline constexpr char const *sqrt2_70 = "1.414213562373095048801688724209698078569671875376948073176679737990732";
    inline constexpr char const *wallis_70 =
        "2.094551481542326591482386540579302963857306105628239180304128529045312"; // x^3 - 2x - 5
    inline constexpr double sqrt2 = 1.4142135623730950488;
    inline constexpr double wallis = 2.0945514815423265915;
    inline constexpr double dottie = 0.73908513321516064166; // cos x = x, OEIS A003957
    inline constexpr double omega = 0.56714329040978387300; // x e^x = 1, W(1), OEIS A030178
    inline constexpr double ln2 = 0.69314718055994530942;

    // A reference in T: a built-in type rounds the decimal string, a multiprecision type parses it.
    template<typename T>
    T from_string(char const *digits)
    {
        if constexpr (std::is_floating_point_v<T>)
            return static_cast<T>(std::strtold(digits, nullptr));
        else
            return T(digits);
    }

    // tol(x) with the default criteria, and the bound every result keeps: abs_error <= 2 tol(value).
    constexpr double default_tol(double x) { return dmin + 2.0 * deps * nxx::math::abs(x); }

    // |value - ref| <= abs_error + c, and abs_error <= 2 tol(value): the two checks of every accuracy case.
    template<typename T>
    bool brackets(std::expected<rt::Root<T>, rt::Failure<T>> const &r, T const &ref, T const &c, T const &tol2)
    {
        using std::abs;
        return r.has_value() && abs(T(r->value - ref)) <= T(r->abs_error + c) && r->abs_error <= tol2;
    }

    inline bool brackets(std::expected<rt::Root<double>, rt::Failure<double>> const &r, double ref, double c)
    { return r.has_value() && brackets(r, ref, c, 2.0 * default_tol(r->value)); }

    // The same check in cpp_bin_float_50, which holds every double and the difference of any two exactly: for
    // references and distances that double cannot represent (2.5 denorm_min; 2^53 + 0.5).
    inline bool brackets_exactly(std::expected<rt::Root<double>, rt::Failure<double>> const &r, bin50 const &ref)
    { return r.has_value() && bin50(abs(bin50(bin50(r->value) - ref))) <= bin50(r->abs_error); }

    // A failure that holds no best, to compare a result of solve() or search() with: what the rule gives for a
    // refusal before fn (invalid_argument), for fn not finite at the caller's own ends, for no_sign_change and for
    // every failure of search() (docs/PHASE10.1_API.md, Behaviour C). The comparison is of the whole Failure, so it
    // fails if a best is there.
    template<typename T = double>
    constexpr std::unexpected<rt::Failure<T>> failed(rt::error reason)
    { return std::unexpected(rt::Failure<T>{ .reason = reason, .best = std::nullopt }); }

    // A failure that holds a best, to compare a result of solve() with: the point and its bound, each derived by
    // hand beside the case that names them (Behaviour C), never read off a run.
    template<typename T = double>
    constexpr std::unexpected<rt::Failure<T>>
        failed_at(rt::error reason, std::type_identity_t<T> const &value, std::type_identity_t<T> const &abs_error)
    { return std::unexpected(rt::Failure<T>{ .reason = reason, .best = rt::Root<T>{ value, abs_error } }); }

    // The reason alone of a failure that may hold a best (fn not finite at a point a method tried, invalid_step,
    // not_converged), and no reason for a success: for the cases whose subject is the reason. The cases on what
    // best holds compare the whole Failure.
    template<typename V, typename T>
    constexpr std::optional<rt::error> reason(std::expected<V, rt::Failure<T>> const &r)
    {
        if (r) return std::nullopt;
        return r.error().reason;
    }

    // fn wrapped to count its evaluations; it returns what fn returns, a value or a tuple of values.
    template<typename F>
    struct Counted
    {
        F fn;
        int *count = nullptr;
        auto operator()(double x) const
        {
            ++*count;
            return fn(x);
        }
    };

    // solve<M> on fn from a start (a Bracket or a guess), with the number of evaluations of fn.
    template<typename M, typename F, typename S>
    std::pair<std::expected<rt::Root<double>, rt::Failure<double>>, int>
        counted(F fn, S start, rt::Criteria<double> c = {})
    {
        int n = 0;
        auto const r = rt::solve<M>(Counted<F>{ fn, &n }, start, c);
        return { r, n };
    }

    // x^2 - 2 in T, counting its calls: the fn of the refusal checks, which stays at 0 calls, since a refusal comes
    // before the first call of fn. One type per T, so that the checks of a method in a type share one instantiation.
    template<typename T>
    struct CountedSquareMinus2
    {
        int *calls = nullptr;
        T operator()(T const &x) const
        {
            ++*calls;
            return T(x * x - 2);
        }
    };

    // An fn that a constant expression cannot call, since std::abort is not constexpr: a static_assert on a call of
    // solve() or search() with it compiles only if fn is not called. It is how the constant-expression twin of a
    // refusal proves "before fn is called", where the run-time case counts the calls.
    constexpr auto uncallable = [](double) -> double { std::abort(); };

} // namespace roots_check
