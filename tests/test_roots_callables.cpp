// The rule for fn's result (nxx::detail::value_of) as nxx::roots applies it: for a class type T, fn and each separate
// derivative return T, not an expression. The callables are shared with the tests of nxx::deriv
// (tests/user_types.hpp); derivative_of's callable, which nxx::roots takes as a derivative, comes from nxx::deriv.

#include <numerixx/deriv.hpp>
#include <numerixx/roots.hpp>

#include "user_types.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>

#include <expected>
#include <utility>

using user_types::BuiltIn;
using user_types::ExpressionOfLocal;
using user_types::ExpressionOfParameter;
using user_types::Member;
using user_types::Other;
using user_types::ValueOfT;

namespace {

    namespace mp = boost::multiprecision;
    namespace rt = nxx::roots;
    using bin50 = mp::cpp_bin_float_50;                            // expression templates off
    using bin50_et = mp::number<mp::cpp_bin_float<50>, mp::et_on>; // on
    using dec50 = mp::cpp_dec_float_50;                            // on by default

    // Separate derivatives returning a std::expected: of T, and of an expression.
    template<typename T>
    struct ExpectedValue
    {
        std::expected<T, int> operator()(T const &x) const { return T(2 * x); }
    };

    template<typename T>
    struct ExpectedExpression
    {
        auto operator()(T const &x) const -> std::expected<decltype(2 * x), int> { return 2 * x; }
    };

    template<typename F, typename T>
    constexpr bool solvable = requires(F const &fn, T const &x) {
        rt::solve<rt::Brent>(fn, rt::Bracket<T>{ .lower = x, .upper = x });
        rt::solve<rt::Secant>(fn, x);
        rt::search(fn, x);
    };

    template<typename F, typename D, typename T>
    constexpr bool solvable_with = requires(F const &fn, D const &dfn, T const &x) {
        rt::solve<rt::Newton>(fn, dfn, x);
        rt::solve<rt::Halley>(fn, dfn, dfn, rt::Bracket<T>{ .lower = x, .upper = x });
    };

    template<typename F>
    using derivative_of_t = decltype(nxx::deriv::derivative_of(std::declval<F>()));

} // namespace

// nxx::roots: the value-only methods and search(), and Newton and Halley with separate derivatives, where fn and each
// derivative obey the rule; a std::expected's value only converts to T, since the expected stores it (derivative_of's
// Estimate<T>). An expected of an expression is not caught: it has to be spelled on purpose (docs/design.md).
static_assert(!solvable<ExpressionOfLocal<dec50>, dec50> && !solvable<ExpressionOfParameter<bin50_et>, bin50_et>);
static_assert(solvable<ValueOfT<dec50>, dec50> && solvable<BuiltIn<bin50_et, double>, bin50_et>);
static_assert(solvable<Member<dec50>, dec50> && !solvable<Other<bin50, bin50_et>, bin50>);
static_assert(solvable<ExpressionOfLocal<bin50>, bin50> && solvable<BuiltIn<double, float>, double>);
static_assert(solvable_with<ValueOfT<dec50>, ValueOfT<dec50>, dec50>);
static_assert(!solvable_with<ExpressionOfLocal<dec50>, ValueOfT<dec50>, dec50>);
static_assert(!solvable_with<ValueOfT<dec50>, ExpressionOfParameter<dec50>, dec50>);
static_assert(solvable_with<ValueOfT<dec50>, ExpectedValue<dec50>, dec50>);
static_assert(solvable_with<ValueOfT<dec50>, ExpectedExpression<dec50>, dec50>);
static_assert(solvable_with<ValueOfT<dec50>, derivative_of_t<ValueOfT<dec50>>, dec50>);
static_assert(!solvable_with<ValueOfT<dec50>, derivative_of_t<ExpressionOfLocal<dec50>>, dec50>);
static_assert(solvable_with<ValueOfT<double>, ExpectedValue<double>, double>);
