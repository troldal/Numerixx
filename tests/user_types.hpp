// User-defined real types and callables that the tests of nxx::deriv (tests/test_deriv_callables.cpp) and of
// nxx::roots (tests/test_roots_callables.cpp) share: minimal types that model nxx::real in the ways a user type can
// (a member function, no default constructor, numeric_limits written member by member, few digits), and callables
// whose result is or is not the T that nxx::detail::value_of asks for. The header includes math.hpp only, so that
// each module's tests include no other module's header for them (G8, D-16).

#pragma once

#include <numerixx/math.hpp>

#include <compare>
#include <limits>
#include <type_traits>

namespace user_types {

    // A minimal user-defined real type with a member function, so that &Real::square is a member-function pointer
    // that std::invocable<F &, Real const &> accepts.
    struct Real
    {
        double v = 0;

        constexpr Real() = default;
        constexpr Real(int i) : v(i) {} // cppcheck-suppress noExplicitConstructor // NOLINT(misc-explicit-constructor)
        constexpr explicit Real(double d) : v(d) {}

        [[nodiscard]] constexpr Real square() const { return Real(v * v); }

        friend constexpr Real operator+(Real a, Real b) { return Real(a.v + b.v); }
        friend constexpr Real operator-(Real a, Real b) { return Real(a.v - b.v); }
        friend constexpr Real operator*(Real a, Real b) { return Real(a.v * b.v); }
        friend constexpr Real operator/(Real a, Real b) { return Real(a.v / b.v); }
        friend constexpr Real operator-(Real a) { return Real(-a.v); }
        friend constexpr auto operator<=>(Real, Real) = default;
    };

    // A real type without a default constructor: nxx::real does not require one, so Ridders' tableau must not either.
    struct NoDefault
    {
        double v;

        constexpr NoDefault(int i) : v(i) {} // cppcheck-suppress noExplicitConstructor // NOLINT(misc-explicit-constructor)
        constexpr explicit NoDefault(double d) : v(d) {}

        friend constexpr NoDefault operator+(NoDefault a, NoDefault b) { return NoDefault(a.v + b.v); }
        friend constexpr NoDefault operator-(NoDefault a, NoDefault b) { return NoDefault(a.v - b.v); }
        friend constexpr NoDefault operator*(NoDefault a, NoDefault b) { return NoDefault(a.v * b.v); }
        friend constexpr NoDefault operator/(NoDefault a, NoDefault b) { return NoDefault(a.v / b.v); }
        friend constexpr NoDefault operator-(NoDefault a) { return NoDefault(-a.v); }
        friend constexpr auto operator<=>(NoDefault, NoDefault) = default;
    };

    // A real type whose numeric_limits is written member by member, with exactly the members nxx::real requires and
    // none inherited from numeric_limits<double> (U-5): every rule and Ridders must compile and run with it.
    struct Plain
    {
        double v;

        constexpr Plain(int i) : v(i) {} // cppcheck-suppress noExplicitConstructor // NOLINT(misc-explicit-constructor)
        constexpr explicit Plain(double d) : v(d) {}

        friend constexpr Plain operator+(Plain a, Plain b) { return Plain(a.v + b.v); }
        friend constexpr Plain operator-(Plain a, Plain b) { return Plain(a.v - b.v); }
        friend constexpr Plain operator*(Plain a, Plain b) { return Plain(a.v * b.v); }
        friend constexpr Plain operator/(Plain a, Plain b) { return Plain(a.v / b.v); }
        friend constexpr Plain operator-(Plain a) { return Plain(-a.v); }
        friend constexpr auto operator<=>(Plain, Plain) = default;
    };

    // Types that declare few significant binary digits, numeric_limits written member by member (U-10): D = 11 is half
    // precision, D = 2 holds the integers 0 to 3. A template, so that its operators, which only the constraints
    // inspect in most cases, are not reported as unused.
    template<int D>
    struct Narrow
    {
        double v = 0;

        constexpr Narrow(int i) : v(i) {} // cppcheck-suppress noExplicitConstructor // NOLINT(misc-explicit-constructor)
        constexpr explicit Narrow(double d) : v(d) {}

        friend constexpr Narrow operator+(Narrow a, Narrow b) { return Narrow(a.v + b.v); }
        friend constexpr Narrow operator-(Narrow a, Narrow b) { return Narrow(a.v - b.v); }
        friend constexpr Narrow operator*(Narrow a, Narrow b) { return Narrow(a.v * b.v); }
        friend constexpr Narrow operator/(Narrow a, Narrow b) { return Narrow(a.v / b.v); }
        friend constexpr Narrow operator-(Narrow a) { return Narrow(-a.v); }
        friend constexpr auto operator<=>(Narrow, Narrow) = default;
    };

    // The callables of the rule for fn's result (nxx::detail::value_of), which both modules apply.

    // The defect: with expression templates, y * y - 2 is an object holding references to y, a local destroyed when
    // fn returns, before the library converts it to T (stack-use-after-return under AddressSanitizer).
    template<typename T>
    struct ExpressionOfLocal
    {
        auto operator()(T const &x) const
        {
            T const y = x * 2;
            return y * y - 2; // NOLINT(clang-analyzer-core.StackAddressEscape): the defect under test
        }
    };

    // The same with a by-value parameter: its lifetime ends when fn returns or at the end of the full-expression that
    // calls fn ([expr.call]), which is inside std::invoke, so before the library converts the result on every ABI.
    template<typename T>
    struct ExpressionOfParameter
    {
        auto operator()(T x) const { return x * x - 2; } // NOLINT(clang-analyzer-core.StackAddressEscape,performance-unnecessary-value-param): the defect under test
    };

    // What the rule asks for: T itself.
    template<typename T>
    struct ValueOfT
    {
        T operator()(T const &x) const { return T(x * x - 2); }
    };

    // A built-in result holds no references, and converts implicitly to a Boost type.
    template<typename T, typename B>
    struct BuiltIn
    {
        B operator()(T const & /*x*/) const { return B(1); }
    };

    // A reference to fn's own member.
    template<typename T>
    struct Member
    {
        T cached;
        T const &operator()(T const & /*x*/) const { return cached; }
    };

    // A class type that converts to T without being T: bin50 from bin50_et, a number, not an expression.
    template<typename T, typename U>
    struct Other
    {
        U operator()(T const &x) const { return U(x); }
    };

} // namespace user_types

template<>
struct std::numeric_limits<user_types::Real> : std::numeric_limits<double>
{
    static constexpr user_types::Real epsilon() { return user_types::Real(std::numeric_limits<double>::epsilon()); }
    static constexpr user_types::Real max() { return user_types::Real(std::numeric_limits<double>::max()); }
};

template<>
struct std::numeric_limits<user_types::NoDefault> : std::numeric_limits<double>
{
    static constexpr user_types::NoDefault epsilon()
    { return user_types::NoDefault(std::numeric_limits<double>::epsilon()); }
    static constexpr user_types::NoDefault max() { return user_types::NoDefault(std::numeric_limits<double>::max()); }
};

template<>
struct std::numeric_limits<user_types::Plain>
{
    static constexpr bool is_specialized = true;
    static constexpr bool is_integer = false;
    static constexpr bool is_bounded = true;
    static constexpr bool is_exact = false;
    static constexpr int radix = 2;
    static constexpr int digits = 53;
    static constexpr user_types::Plain epsilon() { return user_types::Plain(std::numeric_limits<double>::epsilon()); }
    static constexpr user_types::Plain max() { return user_types::Plain((std::numeric_limits<double>::max)()); }
    static constexpr user_types::Plain denorm_min()
    { return user_types::Plain(std::numeric_limits<double>::denorm_min()); }
};

template<int D>
struct std::numeric_limits<user_types::Narrow<D>> // NOLINT(bugprone-std-namespace-modification)
{
    static constexpr bool is_specialized = true; // cppcheck-suppress unusedStructMember ; read by the standard library and nxx::real
    static constexpr bool is_integer = false; // cppcheck-suppress unusedStructMember ; read by the standard library and nxx::real
    static constexpr bool is_bounded = true; // cppcheck-suppress unusedStructMember ; read by the standard library and nxx::real
    static constexpr bool is_exact = false; // cppcheck-suppress unusedStructMember ; read by the standard library and nxx::real
    static constexpr int radix = 2;
    static constexpr int digits = D;
    static constexpr user_types::Narrow<D> epsilon() { return user_types::Narrow<D>(1e-3); }
    static constexpr user_types::Narrow<D> max() { return user_types::Narrow<D>(65504.0); }
    static constexpr user_types::Narrow<D> denorm_min() { return user_types::Narrow<D>(6e-8); }
};
