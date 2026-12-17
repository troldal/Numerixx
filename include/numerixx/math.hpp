/**
 * @file
 * @brief What the Numerixx modules share: the concept of a real type, constexpr helpers for it, and the observer.
 *
 * real is what every algorithm requires of its number type: the built-in floating-point types model it, and so does
 * a type that behaves like one, such as boost::multiprecision::cpp_bin_float_50. The helpers in nxx::math, abs(),
 * isfinite() and root_epsilon(), use only comparisons and + - * /, so they accept every real type, work in constant
 * expressions and give the same result on every compiler. observer() marks a callable that watches the progress of a
 * stepped method; the modules that have such methods, nxx::roots and nxx::quadrature, take it before fn and say what
 * a step holds.
 *
 * @code
 * template<nxx::real T> // a step for a central difference at x, in any real type
 * constexpr T step(T const &x) { return nxx::math::root_epsilon<3, T>() * nxx::math::abs(x); }
 * static_assert(step(-2.0) == 2.0 * nxx::math::root_epsilon<3, double>()); // 1.2e-5
 * @endcode
 *
 * The manual's "Working with Numerixx" explains real types, and what else every module shares: results and errors,
 * exceptions, threads and units, and compile time.
 *
 * @since 2.0
 */

#pragma once

#include <concepts>
#include <functional>
#include <limits>
#include <type_traits>
#include <utility>

/**
 * @brief Numerixx: numerical algorithms for built-in and user-defined real types.
 * @since 2.0
 */
namespace nxx {

    /**
     * @brief A real-number type: a built-in floating-point type, or a type of your own that behaves like one.
     *
     * Every algorithm takes its numbers in a type that models real and computes in that type. `float`, `double` and
     * `long double` model it, and so do the floating-point types of Boost.Multiprecision, with or without expression
     * templates. Integers, and exact types such as rationals, do not.
     *
     * @code
     * static_assert(nxx::real<double> && !nxx::real<int>);
     * @endcode
     *
     * A type T models it when:
     * - T is an object type, copyable and constructible from int, and `T(n)` is the number n. The library writes its
     *   constants that way, `T(1)` and `T(2)`, never as a double literal, which would lose digits in a wider type.
     * - T is totally ordered: `==`, `<` and the other comparisons compare the values as real numbers. A NaN, if T has
     *   one, is outside that order and compares unequal to every value, itself included, which is how isfinite()
     *   finds it.
     * - `a + b`, `a - b`, `a * b`, `a / b` and `-a` are T's arithmetic: the sum, difference, product, quotient and
     *   negative, each rounded as T rounds. A result need only convert to T, so a type with expression templates is
     *   accepted.
     * - std::numeric_limits<T> is specialised and describes T as bounded, inexact and not an integer. Its `radix`,
     *   `digits`, `epsilon()`, `max()` and `denorm_min()` have the meanings the standard gives them: `radix` and
     *   `digits` are each at least 2 and usable in constant expressions, `epsilon()` and `max()` convert to T, and a
     *   T can be constructed from `denorm_min()`.
     *
     * The concept checks that these expressions compile, and the constants of std::numeric_limits. What the
     * operations mean is not checked: a type that models the concept in syntax only gives wrong results, and no error
     * tells you so.
     *
     * Beyond the syntax, the algorithms assume this arithmetic of T, short of overflow and of underflow, meaning an
     * exact result that is nonzero and smaller in magnitude than the smallest normal number:
     * - Multiplying and dividing by `radix` are exact: only the exponent changes. The overflow checks of nxx::deriv
     *   (is a + b within max, is q b within max) and root_epsilon() rely on it.
     * - Negation is exact, and rounding is symmetric: the rounded value of -z is the negative of the rounded value
     *   of z, so a sum or a difference of negated operands is the negated result. Rounding to nearest (ties to even
     *   or away from zero) and rounding toward zero are symmetric; rounding toward plus or minus infinity is not.
     *   `BackwardRidders` differentiates fn(-t) on it.
     * - A difference x - y with y / 2 <= x <= 2 y is exact (Sterbenz's lemma). The differences of nxx::deriv divide
     *   by the distance between the points that were formed, and the distance bounds of nxx::roots rely on it.
     *
     * The built-in types hold these where they follow IEEE 754 (`std::numeric_limits<T>::is_iec559`) and the processor
     * does not flush subnormal numbers to zero (no flush-to-zero or denormals-are-zero mode): the first and the third
     * in every rounding mode, the second in the default rounding mode, round to nearest, and in round toward zero.
     * Under `FE_UPWARD` or `FE_DOWNWARD` their rounding is not symmetric: the rounded value of -z is then the negative
     * of z rounded the other way. A type that breaks the first or the third still compiles, and its results lose the
     * documented bounds; one whose rounding is not symmetric moves `BackwardRidders`' points by an ulp.
     *
     * @tparam T The candidate type.
     *
     * @par Reference
     * Sterbenz (1974), Floating-Point Computation, Theorem 4.3.1 and its corollary, p. 138: the lemma. Muller et al.
     * (2010), Handbook of Floating-Point Arithmetic: sec. 2.2, rounding and the modes that are symmetric; sec. 4.2,
     * the operations that are exact (scaling by a power of the radix, the lemma) and what the IEEE standards require
     * of them. Higham (1996), Accuracy and Stability of Numerical Algorithms, ch. 2: floating-point numbers and their
     * rounding; the lemma is its Theorem 2.5. IEEE Std 754-2019, IEEE Standard for Floating-Point Arithmetic: the
     * standard of the built-in types.
     *
     * @since 2.0
     */
    // The arithmetic the comment above assumes cannot be written as a requirement: no expression tells an exact
    // product from a rounded one. Where the code relies on each part: on exact scaling by the radix, the overflow
    // checks detail::sum_fits and detail::product_fits of nxx::deriv and the scaling of epsilon in root_epsilon; on
    // exact negation and symmetric rounding, the mirrored call of BackwardRidders in deriv's
    // detail::derivative_with_step; on Sterbenz's lemma, deriv's differences over the points as evaluated
    // (detail::difference, detail::second_difference) and the bounds of nxx::roots (detail::distance_bound,
    // detail::sum_fits). They are documented and not tested: a test of them would test T's arithmetic, not this
    // library.
    //
    // Constructible from int, because constants are written T(1), T(2): a double literal would silently lose precision
    // in a wider type. The operators' results need only convert to T, because Boost.Multiprecision with expression
    // templates returns an expression object from a + b, not a T. The numeric_limits members are those deriv, roots and
    // the helpers read (TanhSinh in quadrature also reads min() and min_exponent, which the concept does not require
    // yet; a type without them fails inside that method): radix and digits in constant expressions (the exact-weights
    // and float-warning constraints of derivative), radix at least 2 because root_epsilon and the overflow guards scale
    // by it, digits at least 2 because with one digit epsilon is 1 and no relative accuracy is expressible; epsilon()
    // and max() are copy-initialised into T, while denorm_min() is read as T(denorm_min()), so a type that inherits
    // numeric_limits<double> and constructs from double only explicitly is accepted. An object type first: for a
    // function type, which overload resolution may try as a deduced T (a derivative passed as a free function), the
    // standard library's numeric_limits is ill-formed, a hard error rather than a failed constraint.
    template<typename T>
    concept real =
        std::is_object_v<T> && std::numeric_limits<T>::is_specialized && !std::numeric_limits<T>::is_integer
        && std::numeric_limits<T>::is_bounded && !std::numeric_limits<T>::is_exact && std::constructible_from<T, int>
        && std::copyable<T> && std::totally_ordered<T> && requires(T const a, T const b) {
               requires std::numeric_limits<T>::radix >= 2 && std::numeric_limits<T>::digits >= 2;
               { std::numeric_limits<T>::epsilon() } -> std::convertible_to<T>;
               { (std::numeric_limits<T>::max)() } -> std::convertible_to<T>;
               requires std::constructible_from<T, decltype(std::numeric_limits<T>::denorm_min())>;
               { a + b } -> std::convertible_to<T>;
               { a - b } -> std::convertible_to<T>;
               { a * b } -> std::convertible_to<T>;
               { a / b } -> std::convertible_to<T>;
               { -a } -> std::convertible_to<T>;
           };

    namespace detail {

        /**
         * @brief A result of fn that the algorithms may convert to T: return T, not an expression.
         *
         * For a class type T, the result must be T itself (by value or by reference) or a built-in arithmetic type. For
         * a built-in T, anything convertible to T, as a float for a double.
         *
         * A class-type result that only converts to T may be an expression template, such as Boost.Multiprecision's
         * with et_on (cpp_dec_float_50), which holds references to its operands. Returned from fn, it can refer to
         * fn's locals or to a by-value parameter, which are gone when the library converts it: a parameter's lifetime
         * ends when fn returns or at the end of the full-expression that calls fn ([expr.call]), and that call is in
         * std::invoke, so on every ABI. Nothing could catch that at run time, so the rule rejects it at compile time.
         * A built-in result holds no references. A reference to T is admitted, as for a built-in T: it is in fn's
         * signature, compilers warn when it refers to a local or a parameter, and a reference to fn's own member is
         * valid. The rule applies to a value fn returns directly; a value held inside a std::expected that a module
         * accepts (nxx::roots' separate derivatives) is stored by value and only needs to convert to T.
         *
         * @tparam R The result type, as returned (with its reference and constness).
         * @tparam T The real type.
         */
        template<typename R, typename T>
        concept value_of = std::convertible_to<R, T>
                           && (!std::is_class_v<T> || std::same_as<std::remove_cvref_t<R>, T>
                               || std::is_arithmetic_v<std::remove_cvref_t<R>>); // return T, not an expression

        /**
         * @brief A function the algorithms can evaluate at a T: invocable with a T const lvalue, with a result the
         * algorithms may convert to T (value_of: return T, not an expression).
         *
         * F & in the constraint, because fn is called as a named reference, an lvalue, through std::invoke with a T
         * const lvalue: member pointers work, and so does a callable that rejects rvalues. Spelled
         * nxx::detail::callable in the modules, whose own detail namespaces would otherwise hide it.
         *
         * @tparam F The callable type.
         * @tparam T The real type.
         */
        template<typename F, typename T>
        concept callable = std::invocable<F &, T const &> && value_of<std::invoke_result_t<F &, T const &>, T>;

    } // namespace detail

    /**
     * @brief Constexpr helpers for any real type, built from comparisons and + - * / only.
     * @since 2.0
     */
    namespace math {

        /**
         * @brief Returns the absolute value of @p x.
         *
         * Unlike std::abs, it is constexpr for every real type, and it returns a T, never an expression template.
         *
         * @tparam T The real type.
         * @param x The value, which may be an infinity or a NaN.
         * @return -x if x is below 0, otherwise x itself: so a NaN stays a NaN, and a negative zero keeps its sign,
         *     since neither compares below 0.
         * @since 2.0
         */
        template<real T>
        constexpr T abs(T const &x)
        {
            if (x < T(0)) return T(-x); // T(...) evaluates a possible expression template
            return x;
        }

        /**
         * @brief Tells whether @p x is finite: neither an infinity nor a NaN.
         *
         * Unlike std::isfinite, it is constexpr for every real type. The algorithms test their inputs and the values
         * of fn with it.
         *
         * @tparam T The real type.
         * @param x The value to test.
         * @return true if x equals itself and |x| is at most std::numeric_limits<T>::max(); false for an infinity or
         *     a NaN.
         * @since 2.0
         */
        // A NaN is the only value that compares unequal to itself. max is parenthesised so that a max macro, as defined
        // by <windows.h>, cannot expand there.
        template<real T>
        constexpr bool isfinite(T const &x)
        { return x == x && math::abs(x) <= (std::numeric_limits<T>::max)(); } // cppcheck-suppress duplicateExpression // NOLINT(misc-redundant-expression)

        /**
         * @brief Returns the N-th root of T's machine epsilon, eps^(1/N).
         *
         * It is the scale of a finite-difference step and of a tolerance that asks for a share of T's digits:
         * nxx::deriv builds its default steps from it, and nxx::quadrature its default tolerance. Multiply it by the
         * scale of your own x for a step of your own.
         *
         * @code
         * constexpr double h = nxx::math::root_epsilon<3, double>(); // 6.0554544523933e-06, the cube root of 2^-52
         * @endcode
         *
         * @tparam N The index of the root, at least 2; a smaller N does not satisfy the constraint, so the call does
         *     not compile.
         * @tparam T The real type whose epsilon is taken.
         * @return eps^(1/N) (@f$\epsilon^{1/N}@f$), where eps is std::numeric_limits<T>::epsilon().
         *
         * @par Complexity
         * A number of multiplications in proportion to N. Measured in double: 85 operations for N = 2, 107 for N = 3,
         * and about 42 N for a large N.
         *
         * @par Accuracy
         * Bound: within one ulp of the exact root, in a type where multiplying by the radix is exact, as it is in the
         * built-in types and in those of Boost.Multiprecision. Measured in float and double for N = 2 to 5000: at most
         * 0.58 ulps. The value is the same at compile time and at run time.
         *
         * @since 2.0
         */
        // Epsilon is first scaled into (radix^-N, 1] by powers of radix^N, which is exact. Newton's iteration for the
        // N-th root of the scaled value then starts at 1, above the root, and decreases until rounding stops it. N is
        // constrained, not asserted in the body: a bad index then fails at the call, and a caller's own constraint can
        // test the expression.
        template<int N, real T>
        requires (N >= 2)
        constexpr T root_epsilon()
        {
            T const radix = static_cast<T>(std::numeric_limits<T>::radix);

            // Multiplying by a power of the radix changes only the exponent, so scaled and scale stay exact, and eps =
            // scaled / scale^N gives eps^(1/N) = scaled^(1/N) / scale. For double and N = 3, 2^-52 becomes scaled = 0.5
            // with scale = 2^17. Each step tries scaled * radix^N one factor of radix at a time and stops as soon as
            // the value passes 1, so no intermediate exceeds radix: forming radix^N itself would overflow for large N
            // (2^128 for float), which constant evaluation rejects. For such N no step is taken, and scaled stays eps.
            T scaled = std::numeric_limits<T>::epsilon();
            T scale = T(1);
            while (true) {
                T trial = scaled;
                for (int i = 0; i < N && trial <= T(1); ++i) trial = trial * radix;
                if (!(trial <= T(1))) break;
                scaled = trial;
                scale = scale * radix;
            }

            // Newton's iteration for y^N = scaled: y <- y + (scaled / y^(N-1) - y) / N. From y = 1, at or above the
            // root since scaled <= 1, every iterate stays above the root (by the inequality of arithmetic and geometric
            // means) and decreases; in floating point it stops decreasing once it reaches the root to within rounding.
            // The scaling put the root in (1/radix, 1], so this takes a few steps; started from 1 against eps itself,
            // it would take dozens. y^(N-1) cannot underflow: if eps was scaled, then radix^N <= 1/eps and y > 1/radix,
            // so y^(N-1) > radix^(1-N) >= radix eps; otherwise scaled = eps and y^(N-1) >= eps^((N-1)/N) >= eps.
            //
            // The update is written as a correction to y. Near the root scaled / y^(N-1) - y is exact (the operands are
            // within a factor 2), and the rounding errors of scaled / y^(N-1), up to about N/2 ulps from the N - 1
            // products, are divided by N, so the result is within an ulp: at most 0.58 ulps for float and double, N = 2
            // ... 5000, against 60-digit roots. The textbook form ((N - 1) y + scaled / y^(N-1)) / N rounds a sum of
            // size N y, worth up to an ulp of y, so its stopping test could fire 1.8 ulps above the root.
            T y = T(1);
            while (true) {
                T y_n1 = T(1);
                for (int i = 1; i < N; ++i) y_n1 = y_n1 * y;
                T const next = T(y + T(scaled / y_n1 - y) / T(N));
                if (!(next < y)) break;
                y = next;
            }
            return y / scale;
        }

    } // namespace math

    namespace detail {

        /**
         * @brief How an Observer stores its callable: an lvalue by reference, so that a recorder the caller owns sees
         * every step; an rvalue by value, so that a temporary lambda lives as long as the Observer.
         * @tparam O The callable's type as given to observer().
         */
        template<typename O>
        using kept = std::conditional_t<std::is_lvalue_reference_v<O>,
            std::reference_wrapper<std::remove_reference_t<O>>,
            std::remove_cvref_t<O>>;

    } // namespace detail

    /**
     * @brief A callable marked as the observer of a stepped method.
     *
     * An entry point that takes an observer, solve() in nxx::roots and integrate() in nxx::quadrature, tells it from
     * fn by this type, never by trying to call an argument. Make one with observer() and pass it before fn; you need
     * not name the type.
     *
     * @tparam O The callable's type as given to observer(): an lvalue reference for an lvalue, which is kept by
     *     reference, and otherwise the type of the callable, which is kept by value.
     * @since 2.0
     */
    template<typename O>
    struct Observer
    {
        /**
         * @brief The callable: a std::reference_wrapper for an lvalue, the callable itself for an rvalue.
         * @since 2.0
         */
        detail::kept<O> callable;
    };

    /**
     * @brief Marks the callable @p o as the observer of a stepped method.
     *
     * Pass the result to a module's entry point, before fn, to watch a method converge, record its steps or find out
     * why it failed. The entry point calls `o(step)` with the module's Step<T> after the method's start and after
     * each step, and computes exactly what an unobserved run computes. What a step holds, and which steps are
     * reported, is the module's to say: see nxx::roots::Step and nxx::quadrature::Step. Each module also names this
     * function in its own namespace, as nxx::roots::observer and nxx::quadrature::observer.
     *
     * @code
     * namespace qd = nxx::quadrature;
     * auto const print = [](qd::Step<double> const &s) {
     *     if (s.current) std::println("{:.15f} +- {:.3g}", s.current->value, s.current->abs_error);
     * };
     * auto const r = qd::integrate<qd::Romberg>(qd::observer(print), fn, 0.0, 1.0, {.rel_tol = 1e-12});
     * // for fn(x) = 4 / (1 + x * x) it prints 7 lines, the last "3.141592653589793 +- 7.11e-14"
     * @endcode
     *
     * o must be callable as `o(step)` and return void: where it is not, the call of the entry point does not
     * compile, and a static_assert says why. It is called as a non-const callable, so a mutable lambda can keep a
     * count. An lvalue is kept by reference, so a recorder you own holds what it recorded when the run is over; an
     * rvalue is kept by value. An exception from o passes through the entry point unchanged, which is also your way
     * out of a run that does not end. o sees the steps, not the evaluations of fn: count those in fn.
     *
     * @tparam O The type of @p o, deduced: an lvalue reference when you pass an lvalue.
     * @param o A callable taking the module's Step<T> const & and returning void.
     * @return The observer, to pass to the entry point before fn.
     *
     * @par Preconditions
     * - You must keep an lvalue @p o alive until the entry point returns; otherwise the behaviour is undefined.
     *
     * @see Observer
     * @since 2.0
     */
    template<typename O>
    constexpr Observer<O> observer(O &&o)
    { return Observer<O>{ detail::kept<O>(std::forward<O>(o)) }; }

} // namespace nxx
