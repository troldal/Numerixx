/**
 * @file
 * @brief Numerical derivatives of a scalar function, of order 1 to 4, by finite differences.
 *
 * derivative<M, N>(fn, x) estimates the N-th derivative of fn at x by the method M, with a default step or the one
 * you give in its Options (`{.step = h}`), and derivative_of<M, N>(fn) gives the same derivative as a callable, for
 * algorithms that take one, such as Newton's method in nxx::roots; default_step() returns the step derivative() uses
 * when you give none. The methods are tag types: the stencils `Central<P>`, `Forward<P>` and `Backward<P>`, fixed
 * formulas with no error estimate, and Ridders' extrapolation, `Ridders`, with its one-sided forms `ForwardRidders`
 * and `BackwardRidders`, which adapt the step and estimate their error. You get an Estimate inside a std::expected:
 * test it before you read it.
 *
 * @code
 * auto const d = nxx::deriv::derivative<nxx::deriv::Ridders>([](double x) { return std::exp(x); }, 1.0);
 * if (d) use(d->value, *d->abs_error);             // e to about 3e-15, with an error estimate of about 2e-13
 * else std::println("no estimate: {}", d.error()); // no estimate: non_finite
 * @endcode
 *
 * The manual's overview of nxx::deriv tells the module's story, and its "Working with Numerixx" what every module
 * shares: real types, results and errors, exceptions, threads and units, and compile time.
 *
 * @since 2.0
 */

#pragma once

#include <numerixx/math.hpp>

#include <algorithm>
#include <array>
#include <cassert>
#include <concepts>
#include <cstddef>
#include <expected>
#include <format>
#include <functional>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <string_view>
#include <type_traits>
#include <utility>

/**
 * @brief Numerical derivatives of scalar functions.
 * @since 2.0
 */
namespace nxx::deriv {
    /**
     * @brief Why derivative() returned no estimate: the reason a Failure holds.
     *
     * The values call for different responses. After invalid_argument, correct the call. After non_finite, keep the
     * points the method samples inside fn's domain. After not_converged, read Failure::best and judge its abs_error.
     * derivative() lists the causes of each under Errors.
     *
     * More values may be added, and a cause listed here may move to a new value: a switch on it should have a default,
     * and you should test for success rather than for a particular error. It is formattable: std::format("{}", e)
     * writes the enumerator's name, such as `non_finite`.
     *
     * @since 2.0
     */
    enum class error {
        /**
         * The computation produced a number that is not finite: fn returned an infinite or NaN value at a point the
         * method needs, or a difference or a sum of fn's values overflowed. derivative() lists the causes under Errors.
         */
        non_finite,

        /**
         * An extrapolation method ran out of levels, or reached the resolution of x, before its estimate could be
         * trusted. Failure::best holds the last estimate it reached, whose abs_error is at least |value| / 4 as
         * computed in T (rounded, so in a decimal type it may fall short of the exact quarter by an ulp): use it only
         * if that error is acceptable. The stencils never return it.
         */
        not_converged,

        /**
         * An argument was refused before fn was called: x that is not finite, a step that is not positive and finite,
         * a stencil's step too small for its points to differ from x and from each other, an initial step of an
         * extrapolation method that leaves fewer than two consecutive levels, or a step too large for x: h above
         * max / 2q, or |x| above max - q h, with q the rule's reach (derivative() says more under Errors). That last
         * check is symmetric in x, so the one-sided methods cannot start at the far end of their own direction
         * (`ForwardRidders` at -max, `BackwardRidders` at max), whatever the step. Failure::best is empty.
         */
        invalid_argument
    };

    /**
     * @brief A derivative estimate: the value, and an estimate of its absolute error when the method gives one.
     *
     * It converts implicitly to T, so you can use it where a T is expected. Where a conversion isn't considered (auto,
     * std::format, and the arithmetic operator templates of Boost.Multiprecision, whose comparisons do accept it),
     * write `e.value` or `T(e)`. The conversion also applies where it may surprise you: `if (*r)` tests the value
     * against 0, not whether there is a result (and Clang rejects it under -Wfloat-conversion with -Werror; write
     * `r->value != 0`), and `int n = *r` truncates the value.
     *
     * @code
     * auto const r = nxx::deriv::derivative<nxx::deriv::Ridders>(fn, 1.0);
     * if (r) {
     *     double const slope = *r;                          // the conversion
     *     double const bound = r->abs_error.value_or(0.0); // present for Ridders, empty for the stencils
     * }
     * @endcode
     *
     * @tparam T The real type.
     * @since 2.0
     */
    template<real T>
    struct Estimate
    {
        /**
         * @brief The estimate of the derivative.
         * @since 2.0
         */
        // cppcheck-suppress uninitMemberVarNoCtor ; nxx::real does not require a default constructor
        T value;

        /**
         * @brief An estimate of |value - exact|, not a guaranteed bound; empty for the stencils.
         * @since 2.0
         */
        std::optional<T> abs_error;

        /**
         * @brief Returns the value, so that you can use an Estimate where a T is expected.
         * @return The member value, unchanged.
         * @since 2.0
         */
        constexpr operator T() const // NOLINT(misc-explicit-constructor)
        { return value; }

        /**
         * @brief Compares both members; without it, == would compare only the values, through the conversion.
         * @since 2.0
         */
        friend constexpr bool operator==(Estimate const &, Estimate const &) = default;
    };

    /**
     * @brief Why derivative() returned no Estimate, with the estimate an extrapolation method reached but could not
     * trust.
     *
     * derivative() returns one in place of an Estimate. best is filled exactly when reason is error::not_converged:
     * it holds the untrusted estimate, and its abs_error is present. So `if (f.best)` is the one test a caller needs.
     * It is formattable: std::format("{}", f) writes the reason's name, such as `invalid_argument`.
     *
     * @tparam T The real type.
     * @since 2.0
     */
    template<real T>
    struct Failure
    {
        /**
         * @brief Why there is no estimate.
         * @since 2.0
         */
        error reason{};

        /**
         * @brief The untrusted estimate, with its error estimate; filled exactly when reason is
         * error::not_converged, and never by a stencil.
         *
         * Its abs_error is at least |value| / 4 as computed in T (rounded, so in a decimal type it may fall short of
         * the exact quarter by an ulp): compare it with the accuracy you need before you use value.
         *
         * @since 2.0
         */
        std::optional<Estimate<T>> best{};

        /**
         * @brief Compares both members.
         * @since 2.0
         */
        friend constexpr bool operator==(Failure const &, Failure const &) = default;
    };

    /**
     * @brief What derivative() may be told beyond fn and x: the step.
     *
     * Fill it by name at the call: `derivative(fn, x, {.step = 0.1})`. Members may be added in a later version, so
     * never initialise it by position or bind it structurally. Where you name the type, name its argument too,
     * `Options<T>{.step = h}`: `Options{.step = h}` does not deduce T.
     *
     * derivative() takes the options in the type of x, so a braced step converts to it; for a float x give a float
     * step (`{.step = 1e-3f}`), since a double one would narrow, which MSVC reports. For derivative_of(),
     * `Options<T>{.step = h}` is the general spelling, for every type, and the braced `{.step = h}` the shorthand for
     * a step of a built-in type, stored as long double.
     *
     * @code
     * auto const d = nxx::deriv::derivative<nxx::deriv::Ridders>(fn, 1.0, {.step = 0.1}); // Ridders from h = 0.1
     * @endcode
     *
     * @tparam T The real type.
     * @since 2.0
     */
    template<real T>
    struct Options
    {
        /**
         * @brief The step of a stencil, or the initial step of an extrapolation method; empty for the method's
         * default, default_step<M, N>(x).
         * @since 2.0
         */
        std::optional<T> step{};

        /**
         * @brief Compares the steps.
         * @since 2.0
         */
        friend constexpr bool operator==(Options const &, Options const &) = default;
    };

    /**
     * @brief The order of a derivative, by name: `derivative<Ridders, order::second>` is `derivative<Ridders, 2>`.
     *
     * It is scoped, so its names stay out of nxx::deriv and it doesn't convert to int elsewhere; derivative() takes it
     * or an integer.
     *
     * @since 2.0
     */
    enum class order : int {
        first = 1, /**< The first derivative, f'. */
        second = 2, /**< The second derivative, f''. */
        third = 3, /**< The third derivative, f'''. */
        fourth = 4 /**< The fourth derivative, f''''. */
    };


    namespace detail {
        /**
         * @brief The name of an error's enumerator: the text both formatters write, kept in one place.
         * @param e The error.
         * @return The name, such as `non_finite`.
         */
        constexpr std::string_view name(error e) noexcept
        {
            // No default: a new enumerator makes the compilers warn here (-Wswitch) until its name is added.
            switch (e) {
            case error::non_finite:
                return "non_finite";
            case error::not_converged:
                return "not_converged";
            case error::invalid_argument:
                return "invalid_argument";
            }
            return "unknown";
        }

        /**
         * @brief Whether `Central<p>` exists: p even, 2 <= p <= 10.
         *
         * The cap is a design decision, not a measured limit: by the model's exponent alone, `Central<12>` would cut
         * the error of f' by a factor of about 1.7 in double and about 5 in a 50-digit type.
         *
         * @param p The accuracy order.
         * @return true if the order is accepted.
         */
        constexpr bool valid_central(int p) noexcept { return p >= 2 && p <= 10 && p % 2 == 0; }

        /**
         * @brief Whether `Forward<p>` and `Backward<p>` exist: 1 <= p <= 6.
         *
         * The cap is a design decision: the rounding amplification, the sum of the absolute weights, is already 27.7
         * for p = 6 and the first derivative (4019 for the fourth) and grows about as fast as the order pays; by the
         * model, `Forward<7>` would lower the best error for f' by about 14 % and `Forward<8>` not at all.
         *
         * @param p The accuracy order.
         * @return true if the order is accepted.
         */
        constexpr bool valid_one_sided(int p) noexcept { return p >= 1 && p <= 6; }

        /**
         * @brief The derivative orders derivative() accepts: an integer (not bool) or an `order`, from 1 to 4.
         *
         * Any integer type, so that generic code can pass an int or a std::size_t from an index sequence. An integer
         * is compared in its own type, so a value beyond int's range is not wrapped into 1 to 4.
         *
         * @tparam N The order.
         */
        template<auto N>
        concept valid_order =
            (std::integral<decltype(N)> && !std::same_as<decltype(N), bool> && N >= 1 && N <= 4)
            || (std::same_as<decltype(N), order> && static_cast<int>(N) >= 1 && static_cast<int>(N) <= 4);

        /**
         * @brief Whether T holds every integer up to v exactly: radix^digits > v, decided with integers.
         *
         * The tables are integers, exact in every type with at least 24 significant bits; a narrower type (half
         * precision) would round the larger weights, and the rule would lose its order.
         *
         * noexcept although the contract is narrow (v >= 0, and not so near the largest long long that the power
         * overflows): it computes with integers only and cannot throw, and it runs only in constant evaluation (the
         * concept exact_weights), where an overflow is a compile error (docs/deriv/PHASE10.2_API.md, Q4).
         *
         * @tparam T The real type.
         * @param v The largest integer, >= 0.
         * @return true if T holds 0 ... v exactly.
         */
        template<typename T>
        constexpr bool holds_integers(long long v) noexcept
        {
            long long power = 1;
            for (int i = 0; i < std::numeric_limits<T>::digits; ++i) {
                power *= std::numeric_limits<T>::radix;
                if (power > v) return true;
            }
            return false;
        }

        /**
         * @brief Whether T's epsilon is coarser than 1e-7, decided with integers: radix^(digits - 1) < 10^7.
         *
         * float (2^23), decimal32 (10^6) and bfloat16 are coarse, double is not. Integers, because epsilon() need
         * not be constexpr for a user type, and `digits10` would not count binary and decimal types alike.
         *
         * @tparam T The real type.
         * @return true for a coarse type.
         */
        template<typename T>
        constexpr bool coarse() noexcept
        {
            long long power = 1;
            for (int i = 1; i < std::numeric_limits<T>::digits; ++i) {
                power *= std::numeric_limits<T>::radix;
                if (power >= 10'000'000) return false;
            }
            return true;
        }

#ifdef NUMERIXX_NO_PRECISION_WARNING
        inline constexpr bool precision_warning = false;
#else
        /**
         * @brief Whether the low-precision warning is on; defining NUMERIXX_NO_PRECISION_WARNING turns it off.
         *
         * The macro must be defined the same way in every translation unit, best on the command line: overload
         * resolution of derivative() would otherwise differ between them.
         */
        inline constexpr bool precision_warning = true;
#endif

        /**
         * @brief A derivative above the first in a coarse type: few correct digits, whatever the method.
         *
         * Median relative errors in float, over nine functions at 300 points each: f' 3e-5 with `Central<2>` and 2e-6
         * with `Ridders`; f'' 4e-4 and 1e-5; f''' 5e-3 and 1e-4; f'''' 2e-2 and 1e-3, with a tenth of Ridders' f''''
         * more than 100% off. `ForwardRidders` gives 8e-4 for f'', 2e-2 for f''' and noise for f''''.
         *
         * Selects the deprecated overloads of derivative(), whose warning is reported at the caller's line, so a
         * pragma there silences it, and a system-header include does not hide it.
         *
         * @tparam N The order.
         * @tparam T The real type.
         */
        template<auto N, typename T>
        concept noisy = precision_warning && static_cast<int>(N) >= 2 && detail::coarse<T>();
    } // namespace detail


    /**
     * @brief The central stencil of accuracy order @p P, the default method of derivative().
     *
     * P is the accuracy order, the O(h^P) of the truncation error, not the number of points. For the N-th derivative
     * the nodes are the P + N - 1 integers around 0, without 0 for odd N and with 0 for even N. `Central<2>` is
     * (fn(x + h) - fn(x - h)) / 2h for f' and (fn(x + h) - 2 fn(x) + fn(x - h)) / h^2 for f''; for f''' it uses
     * x +- h and x +- 2h, and `Central<4>` adds x +- 3h.
     *
     * @tparam P The accuracy order: even, 2 <= P <= 10. Any other P doesn't compile.
     *
     * @par Complexity
     * P + N - 1 calls of fn.
     *
     * @par Accuracy
     * Estimate, not a bound: with the default step, about eps^(P/(P+N)) relative (@f$\epsilon^{P/(P+N)}@f$), if fn
     * varies on the scale max(|x|, 1). The rounding in fn's values adds to it.
     *
     * @par Reference
     * Chapra's O(h^2) and O(h^4) finite-difference formulas.
     *
     * @since 2.0
     */
    template<int P>
    struct Central
    {
        static_assert(detail::valid_central(P), "Central<P> needs an even order P from 2 to 10");
    };

    /**
     * @brief The one-sided stencil of accuracy order @p P, which never evaluates fn below x.
     *
     * For fn defined on one side of x only. For the N-th derivative the nodes are 0 ... P + N - 1, so fn(x) is
     * among the values.
     *
     * @tparam P The accuracy order: 1 <= P <= 6. Any other P doesn't compile.
     *
     * @par Complexity
     * P + N calls of fn.
     *
     * @par Accuracy
     * Estimate, not a bound: larger than for a Central stencil of the same order, and growing quickly with N; with the
     * default step, `Forward<1>` reaches about eps^(1/2) relative for f' and eps^(1/5) for f''''.
     *
     * @see Backward
     * @since 2.0
     */
    template<int P>
    struct Forward
    {
        static_assert(detail::valid_one_sided(P), "Forward<P> needs an order P from 1 to 6");
    };

    /**
     * @brief `Forward<P>` mirrored: the nodes are -(P + N - 1) ... 0, so fn is never evaluated above x.
     *
     * Its cost and accuracy are those of `Forward<P>`.
     *
     * @tparam P The accuracy order: 1 <= P <= 6. Any other P doesn't compile.
     * @see Forward
     * @since 2.0
     */
    template<int P>
    struct Backward
    {
        static_assert(detail::valid_one_sided(P), "Backward<P> needs an order P from 1 to 6");
    };

    /**
     * @brief Ridders' extrapolation, which adapts the step and estimates its error.
     *
     * It evaluates the `Central<2>` rule of the requested order at a sequence of halving steps and extrapolates until
     * rounding stops the improvement, so you need not tune the step. The initial step should be larger than the best
     * step of that rule; by default it is max(|x|, 1) / 32 for f' and max(|x|, 1) / 4 for f'' to f''''. Where fn is
     * not finite within reach of a step, the method starts again below that step, and it does the same after a result
     * that has at most two correct bits by its own estimate. If no smaller step gives a result it trusts, it returns
     * error::not_converged with that last result in Failure::best.
     *
     * @code
     * // The default initial step 1/32 reaches below 0, where log is NaN, so the method restarts below it.
     * auto const r = nxx::deriv::derivative<nxx::deriv::Ridders>([](double x) { return std::log(x); }, 0.01);
     * if (r) use(r->value, *r->abs_error); // 100 to about 1e-13 relative
     * @endcode
     *
     * @par Complexity
     * 2 calls of fn per level for f' and f'', 4 for f''' and f'''', plus fn(x) once for f'' and f''''. Typically 10 to
     * 16 calls for f' in double, 13 to 23 for f'', and 25 to 45 for f''' and f''''; at most 64, 65, 128 and 129.
     *
     * @par Accuracy
     * abs_error is an estimate, not a bound: the change of the best entry from its parent, but at least the rounding
     * error of the difference it came from and at least its distance to the latest diagonal entry. It assumes that fn
     * is accurate to about eps, and is optimistic for a noisier fn.
     *
     * @par Reference
     * Ridders (1982); Burden et al., Numerical Analysis, Richardson extrapolation.
     *
     * @since 2.0
     */
    struct Ridders
    {
    };

    /**
     * @brief Ridders' extrapolation of the `Forward<1>` rule, which evaluates fn at x and above only and estimates its
     * error.
     *
     * For fn that is undefined or different below x: x at a domain edge, where `Ridders` fails because its samples
     * reach below x, the lower end of a correlation's range, or the right-hand derivative at a kink. It adapts the step
     * as `Ridders` does, from the initial step max(|x|, 1) / 32 for every order. From the default step, fn must vary on
     * a scale of at least about 2^-30 max(|x|, 1) (sqrt or log at 1e-9 from 0); closer to an edge, pass a step on fn's
     * own scale.
     *
     * @code
     * // log is NaN below 0.5 here, and x is the edge: Ridders returns non_finite, ForwardRidders the derivative.
     * auto const fn = [](double x) { return x < 0.5 ? std::nan("") : std::log(x); };
     * auto const r = nxx::deriv::derivative<nxx::deriv::ForwardRidders>(fn, 0.5);
     * if (r) use(r->value, *r->abs_error); // 2 to about 1e-14 relative, with an estimate of about 2e-12
     * @endcode
     *
     * @par Complexity
     * fn(x) once and N calls of fn per level: typically 10 calls for f', and 17, 22 and 29 for f'' to f'''' in double;
     * at most 33, 65, 97 and 129.
     *
     * @par Accuracy
     * Measured, in double: typically 2e-13 relative for f', 1e-10 for f'', 4e-8 for f''' and 2e-6 for f'''', against
     * 1e-14 to 7e-10 for `Ridders`; each column of the tableau gains one order rather than two. abs_error is an
     * estimate, not a bound, and also covers the rounding the tableau amplifies. Two cases are wrong without a clear
     * flag:
     * - fn varying on a scale below the reach above: the result is either error::not_converged, with an estimate of
     *   at least |value| / 4 in Failure::best, or, as measured for f' of sqrt, log and cbrt near 0, a result within
     *   about twice its estimate (sqrt at 1e-11 from 0: 7% off, estimate 11%; at 2^-39: 33% off, estimate 15%);
     * - a pole just ahead of x, within the span the rule samples, can make f'''' wrong without the flag (measured on
     *   1/(t - a) at 0, a from 1e-9 to 1e-1: 9 of 4000 results about 60 times the derivative, the error 4 to 5 times
     *   the estimate). Near a known singularity, check f'''' at a second initial step.
     *
     * @see BackwardRidders, Ridders
     * @since 2.0
     */
    struct ForwardRidders
    {
    };

    /**
     * @brief `ForwardRidders` mirrored: it evaluates fn at x and below only and estimates its error.
     *
     * For fn that is undefined or different above x, such as the upper end of a correlation's range. It is
     * `ForwardRidders` applied to fn(-t) at -x, which gives the same points x - k h, and the same accuracy, cost and
     * limits.
     *
     * @see ForwardRidders
     * @since 2.0
     */
    struct BackwardRidders
    {
    };


    namespace detail {
        /**
         * @brief Whether S is a stencil: false except for the three families with an accepted order.
         *
         * @tparam S The type.
         */
        template<typename S>
        inline constexpr bool is_stencil = false;

        /** @brief `Central<P>` is a stencil if P is accepted. @tparam P The accuracy order. */
        template<int P>
        inline constexpr bool is_stencil<Central<P>> = detail::valid_central(P);

        /** @brief `Forward<P>` is a stencil if P is accepted. @tparam P The accuracy order. */
        template<int P>
        inline constexpr bool is_stencil<Forward<P>> = detail::valid_one_sided(P);

        /** @brief `Backward<P>` is a stencil if P is accepted. @tparam P The accuracy order. */
        template<int P>
        inline constexpr bool is_stencil<Backward<P>> = detail::valid_one_sided(P);

        /**
         * @brief The stencils: `Central<P>`, `Forward<P>` and `Backward<P>` with an accepted order.
         *
         * @tparam S The type.
         */
        template<typename S>
        concept stencil = is_stencil<S>;

        /**
         * @brief The extrapolation methods: `Ridders`, `ForwardRidders` and `BackwardRidders`.
         *
         * @tparam M The method type.
         */
        template<typename M>
        concept extrapolation =
            std::same_as<M, Ridders> || std::same_as<M, ForwardRidders> || std::same_as<M, BackwardRidders>;

        /**
         * @brief The methods derivative() accepts: the stencils and the extrapolation methods.
         *
         * Closed on purpose: users cannot add a method.
         *
         * @tparam M The method type.
         */
        template<typename M>
        concept method = stencil<M> || extrapolation<M>;

        /**
         * @brief The stencil whose table method M evaluates: M itself for a stencil, `Central<2>` for `Ridders`,
         * `Forward<1>` for the one-sided extrapolations (`BackwardRidders` runs it on the mirrored function).
         *
         * @tparam M The method.
         */
        template<typename M>
        using base = std::
            conditional_t<std::same_as<M, Ridders>, Central<2>, std::conditional_t<extrapolation<M>, Forward<1>, M>>;

        /**
         * @brief The weights of a stencil for the N-th derivative:
         * f^(N)(x) ~= sum_k numerators[k] * fn(x + nodes[k] * h) / (denominator * h^N).
         *
         * The error is O(h^order). The weights are integers over one denominator, so they are exact in every real
         * type and the evaluator divides once by denominator * h, then N - 1 times by h.
         *
         * @tparam Size The number of nodes.
         */
        template<std::size_t Size>
        struct Table
        {
            /** @brief The nodes, in units of h, strictly increasing. */
            std::array<int, Size> nodes;

            /** @brief The weight of each node, times denominator. */
            std::array<int, Size> numerators;

            /** @brief The common denominator of the weights, > 0. */
            int denominator;

            /** @brief The accuracy order. */
            int order;
        };

        /**
         * @brief n!, exact for n <= 20; the tables need at most 4!.
         *
         * noexcept although the contract is narrow (beyond 20 the product overflows long long): it computes with
         * integers only and cannot throw, and it runs only in constant evaluation (the consteval lagrange_table), where
         * an overflow is a compile error (docs/deriv/PHASE10.2_API.md, Q4).
         *
         * @param n The argument.
         * @return n!.
         */
        constexpr long long factorial(std::size_t n) noexcept
        {
            long long f = 1;
            for (std::size_t i = 2; i <= n; ++i) f *= static_cast<long long>(i);
            return f;
        }

        /**
         * @brief Reached only when a table value needs more than 24 bits: as a call to a function that is not
         * constexpr, it makes the generator's constant evaluation fail, so a weight is never narrowed silently.
         */
        inline void table_value_too_large() {}

        /**
         * @brief The table of the rule of accuracy order p for the n-th derivative on the given nodes.
         *
         * The weights of a rule are fixed by its nodes: by the Lagrange formula (Burden et al., Numerical Analysis,
         * numerical differentiation),
         *
         *     w_k = n! [t^n] prod_{j != k} (t - n_j) / (n_k - n_j),
         *
         * the n-th derivative at 0 of the polynomial that interpolates fn at the nodes. Equivalently, they solve the
         * moment conditions M_j = sum_k w_k n_k^j = 0 for j != n up to n + p - 1, and M_n = n!; Chapra derives the same
         * rules from Taylor series. Each weight is computed in exact rational arithmetic (long long, reduced with gcd),
         * then all are put over their lcm, so that the table holds integers only. The largest intermediate is 12!
         * (`Central<10>`, n = 4; 12! times 4! bounds it), far inside long long, and every value must fit 24 bits, which
         * keeps it exact in float (the largest numerator is 6,222,216).
         *
         * Worked example, `Central<4>` for f' on the nodes -2, -1, 1, 2: for the node -1, prod_{j != k} (t - n_j) =
         * (t + 2)(t - 1)(t - 2) = t^3 - t^2 - 4t + 4, whose t^1 coefficient is -4, and prod (n_k - n_j) =
         * (-1 + 2)(-1 - 1)(-1 - 2) = 6, so w = 1! * -4 / 6 = -2/3. The four weights 1/12, -2/3, 2/3, -1/12 over their
         * lcm 12 give numerators {1, -8, 8, -1}, denominator 12. Chapra's backward f'''' of O(h^2) on -5 ... 0 comes
         * out as {-2, 11, -24, 26, -14, 3}, denominator 1.
         *
         * @tparam Size The number of nodes, > n.
         * @param nodes The nodes, distinct and increasing.
         * @param n The derivative order.
         * @param p The accuracy order, stored in the table.
         * @return The table.
         */
        template<std::size_t Size>
        consteval Table<Size> lagrange_table(std::array<int, Size> const &nodes, int n, int p)
        {
            std::array<long long, Size> num{};
            std::array<long long, Size> den{};
            long long common = 1;
            for (std::size_t k = 0; k < Size; ++k) {
                // poly = prod_{j != k} (t - n_j), coefficients from t^0 up, built one factor at a time;
                // q = prod_{j != k} (n_k - n_j), nonzero for distinct nodes.
                std::array<long long, Size> poly{};
                poly[0] = 1;
                std::size_t degree = 0;
                long long q = 1;
                for (std::size_t j = 0; j < Size; ++j) {
                    if (j == k) continue;
                    ++degree;
                    for (std::size_t i = degree; i > 0; --i) poly[i] = poly[i - 1] - nodes[j] * poly[i];
                    poly[0] = -nodes[j] * poly[0];
                    q *= nodes[k] - nodes[j];
                }
                long long w = detail::factorial(static_cast<std::size_t>(n)) * poly[static_cast<std::size_t>(n)];
                long long const g = std::gcd(w, q);
                w /= g;
                q /= g;
                if (q < 0) {
                    w = -w;
                    q = -q;
                }
                num[k] = w;
                den[k] = q;
                // lcm(common, q), both > 0. Not std::lcm: CLion's analyser cannot evaluate it in a constraint, and
                // reads exact_weights, and so every call of derivative_of's result, as unsatisfied.
                common = common / std::gcd(common, q) * q;
            }
            constexpr long long limit = 1LL << 24;
            if (common >= limit) detail::table_value_too_large();
            Table<Size> t{};
            for (std::size_t k = 0; k < Size; ++k) {
                long long const v = num[k] * (common / den[k]); // exact: den[k] divides common
                if (v >= limit || v <= -limit) detail::table_value_too_large();
                t.nodes[k] = nodes[k];
                t.numerators[k] = static_cast<int>(v);
            }
            t.denominator = static_cast<int>(common);
            t.order = p;
            return t;
        }

        /**
         * @brief The table of `Central<P>` for the N-th derivative: the P + N - 1 nodes around 0, without 0 for odd
         * N (an odd derivative gives node 0 no weight) and with 0 for even N.
         *
         * @tparam N The derivative order.
         * @tparam P The accuracy order.
         * @return The table.
         */
        template<int N, int P>
        consteval Table<std::size_t{ P + N - 1 }> make_table(Central<P> /*method*/)
        {
            constexpr int count = P + N - 1;
            constexpr int m = count / 2; // count is even for odd N (P is even), odd for even N
            std::array<int, std::size_t{ count }> nodes{};
            std::size_t i = 0;
            for (int k = -m; k <= m; ++k)
                if (k != 0 || N % 2 == 0) nodes[i++] = k;
            return detail::lagrange_table(nodes, N, P);
        }

        /**
         * @brief The table of `Forward<P>` for the N-th derivative, on the nodes 0 ... P + N - 1.
         *
         * @tparam N The derivative order.
         * @tparam P The accuracy order.
         * @return The table.
         */
        template<int N, int P>
        consteval Table<std::size_t{ P + N }> make_table(Forward<P> /*method*/)
        {
            std::array<int, std::size_t{ P + N }> nodes{};
            for (std::size_t i = 0; i < nodes.size(); ++i) nodes[i] = static_cast<int>(i);
            return detail::lagrange_table(nodes, N, P);
        }

        /**
         * @brief The table of `Backward<P>` for the N-th derivative, on the nodes -(P + N - 1) ... 0.
         *
         * The generator handles the mirroring: the weights are (-1)^N times those of `Forward<P>` read backwards.
         *
         * @tparam N The derivative order.
         * @tparam P The accuracy order.
         * @return The table.
         */
        template<int N, int P>
        consteval Table<std::size_t{ P + N }> make_table(Backward<P> /*method*/)
        {
            std::array<int, std::size_t{ P + N }> nodes{};
            for (std::size_t i = 0; i < nodes.size(); ++i) nodes[i] = static_cast<int>(i) - (P + N - 1);
            return detail::lagrange_table(nodes, N, P);
        }

        /**
         * @brief max(|x|, 1): the scale on which the default steps assume fn varies.
         *
         * So that a step is relative for large |x| and absolute near 0.
         *
         * @tparam T The real type.
         * @param x The point.
         * @return max(|x|, 1).
         */
        template<real T>
        constexpr T scale(T const &x)
        { return math::abs(x) < T(1) ? T(1) : math::abs(x); }

        /**
         * @brief The default step of a stencil of order p for the N-th derivative: eps^(1/(p+N)) * max(|x|, 1).
         *
         * A rule of order p has truncation error O(h^p) and rounding error O(eps / h^N), and this step balances the
         * two, scaled so that the step is relative for large |x|.
         *
         * In detail, the error is about C h^p |f^(p+N)| + S eps |f| / h^N, where C is the stencil's error constant and
         * S the sum of its absolute weights. It is smallest at h = (N S eps |f| / (p C |f^(p+N)|))^(1/(p+N)), with an
         * error of order eps^(p/(p+N)). f and its derivatives are unknown, so the step assumes that f varies on the
         * scale max(|x|, 1) and drops the constant (N S / (p C))^(1/(p+N)). For f' that constant lies between 1.4 and
         * 2.0 and costs at most a factor of about 1.6 in error (1.63 for `Central<10>`); for higher N it costs more by
         * the model (3.5 for `Central<2>` and f'', 11 for f''''), but test functions that vary faster than max(|x|, 1)
         * did better with smaller steps for every order, so the convention is kept. For `Central<2>`: h = eps^(1/3) *
         * max(|x|, 1) for f', eps^(1/4) * max(|x|, 1) for f''.
         *
         * @tparam Exponent p + N.
         * @tparam T The real type.
         * @param x The point, finite.
         * @return The step.
         */
        template<int Exponent, real T>
        constexpr T stencil_step(T const &x)
        { return math::root_epsilon<Exponent, T>() * detail::scale(x); }

        /**
         * @brief The largest integer in the weight table that method M uses for the N-th derivative: the largest
         * numerator in magnitude, or the denominator.
         *
         * An extrapolation method uses the table of its base stencil, as ridders_level does for f''' and f'''' (the
         * f' and f'' levels need no larger integers than that table).
         *
         * @tparam M The method.
         * @tparam N The derivative order, 1 to 4.
         */
        template<typename M, int N>
        inline constexpr long long largest_weight_integer = [] {
            constexpr auto table = detail::make_table<N>(detail::base<M>{});
            // The largest of the denominator and the numerators' magnitudes.
            return std::ranges::fold_left(table.numerators,
                static_cast<long long>(table.denominator),
                [](long long v, int c) { return std::max<long long>(v, c < 0 ? -c : c); });
        }();

        /**
         * @brief Whether T holds every integer of the weight table of method M for the N-th derivative exactly, so
         * that the rule keeps its order.
         *
         * Every type with 24 significant bits or more holds every table (the largest integer is 6,222,216, of
         * `Central<10>` for f''''); a narrower type, such as half precision, needs a rule with smaller weights: a lower
         * order, or Ridders. A constraint of derivative(), so that a requires-expression sees it; it must follow
         * method<M> and valid_order<N> there, because it builds the table.
         *
         * @tparam M The method.
         * @tparam N The derivative order, 1 to 4, an integer or an `order`.
         * @tparam T The real type.
         */
        template<typename M, auto N, typename T>
        concept exact_weights = detail::holds_integers<T>(detail::largest_weight_integer<M, static_cast<int>(N)>);

        /**
         * @brief Whether every point x + k h and the divisor of a rule are finite: h <= max / 2q and |x| <= max - q h.
         *
         * With K = max(|lo|, |hi|) the largest node and q = max(2K, denominator), nothing overflows before fn is
         * called. A point lies within K h of x, so it stays at least about K h below max: max - q h is rounded by at
         * most half an ulp of max, and K h of margin keeps a rounded point from tying up to infinity, as it could with
         * a margin of 0 (q = K). The divisor is at most q h <= max / 2. The check cannot overflow itself: q h <= max /
         * 2, and max - q h only subtracts. q is reach() of the rule's table (of the base stencil for Ridders' levels).
         *
         * @tparam T The real type.
         * @param x The point, finite.
         * @param h The step, > 0 and finite.
         * @param q max(2K, denominator) of the rule.
         * @return true if the rule can be evaluated without overflow.
         */
        template<real T>
        constexpr bool fits(T const &x, T const &h, int q)
        {
            T const largest = (std::numeric_limits<T>::max)();
            return h <= largest / T(2 * q) && math::abs(x) <= largest - T(q) * h;
        }

        /**
         * @brief Whether a + b is finite, decided without forming it.
         *
         * Dividing by the radix is exact, so a + b exceeds max exactly when a / radix + b / radix exceeds max / radix,
         * and the scaled sum cannot overflow. Finite values of opposite sign can differ by more than max, and
         * constant evaluation would reject the overflow (or the NaN of inf - inf that follows).
         *
         * @tparam T The real type.
         * @param a A finite value.
         * @param b A finite value.
         * @return true if a + b is finite.
         */
        template<real T>
        constexpr bool sum_fits(T const &a, T const &b)
        {
            T const radix = static_cast<T>(std::numeric_limits<T>::radix);
            T const largest = (std::numeric_limits<T>::max)();
            return math::abs(T(a / radix + b / radix)) <= T(largest / radix);
        }

        /**
         * @brief |a - b|, saturated at max where it would overflow, like the rounding floors.
         *
         * @tparam T The real type.
         * @param a A finite value.
         * @param b A finite value.
         * @return |a - b|, at most max.
         */
        template<real T>
        constexpr T distance(T const &a, T const &b)
        {
            if (!detail::sum_fits(a, T(T(0) - b))) return (std::numeric_limits<T>::max)();
            return math::abs(T(a - b));
        }

        /**
         * @brief a / b for a >= 0 and b > 0, saturated at max where the division would overflow (a large value over
         * a tiny step), which constant evaluation would reject.
         *
         * @tparam T The real type.
         * @param a The dividend, >= 0 and finite (asserted: a >= 0).
         * @param b The divisor, > 0 and finite (asserted: b > 0).
         * @return a / b, at most max.
         */
        template<real T>
        constexpr T saturating_quotient(T const &a, T const &b)
        {
            // A precondition, not a check: every caller divides a non-negative bound (a rounding error, a distance, a
            // magnitude) by a positive step or spacing, so no caller tests it, and only a mistake in this file can
            // break it (docs/deriv/PHASE10.2_API.md, B9).
            assert(a >= T(0) && b > T(0));
            T largest = (std::numeric_limits<T>::max)();
            if (T(a / largest) >= T(b / T(2))) return largest;
            return a / b;
        }

        /**
         * @brief Whether a / b is finite, for b > 0, decided without forming it: |a| / max < b / 2.
         *
         * Conservative: it also rejects quotients from max / 2 to max. For the intermediate quotients of the second
         * difference, which would otherwise overflow in constant evaluation (GCC rejects it) before their check.
         *
         * @tparam T The real type.
         * @param a The dividend, finite.
         * @param b The divisor, > 0 and finite.
         * @return true if a / b is below max / 2 in magnitude.
         */
        template<real T>
        constexpr bool quotient_fits(T const &a, T const &b)
        {
            T const largest = (std::numeric_limits<T>::max)();
            return T(math::abs(a) / largest) < T(b / T(2));
        }

        /**
         * @brief a + b for a, b >= 0, saturated at max.
         *
         * @tparam T The real type.
         * @param a A value, >= 0 and finite.
         * @param b A value, >= 0 and finite.
         * @return a + b, at most max.
         */
        template<real T>
        constexpr T saturating_sum(T const &a, T const &b)
        {
            if (!detail::sum_fits(a, b)) return (std::numeric_limits<T>::max)();
            return T(a + b);
        }

        /**
         * @brief Whether a * b is finite, for b >= 1, decided without forming it.
         *
         * With q = max / b, rounded: a < q gives a b <= max (if q rounded up, the value below it is at most the exact
         * max / b), and a > q a product beyond max. Only a = q is undecided by the comparison, and there the scaled
         * product (q / radix) * b, exact up to its own rounding and near max / radix, cannot overflow: dividing by the
         * radix is exact, as in sum_fits. So nothing is rejected that fits, unlike a plain a >= q, which rejected
         * max * 1, and nothing that overflows is accepted, unlike a > q, which accepted 6 fl(max / 6) (a tie to
         * infinity in double).
         *
         * @tparam T The real type.
         * @param a A value, >= 0 and finite.
         * @param b A value, >= 1 and finite (asserted: b >= 1).
         * @return true if a * b is finite.
         */
        template<real T>
        constexpr bool product_fits(T const &a, T const &b)
        {
            // A precondition, not a check: the callers pass a weight's magnitude, an integer >= 1, or call only where
            // b > 1, so only a mistake in this file can break it (docs/deriv/PHASE10.2_API.md, B9).
            assert(b >= T(1));
            T const radix = static_cast<T>(std::numeric_limits<T>::radix);
            T const largest = (std::numeric_limits<T>::max)();
            T const q = largest / b;
            if (a < q) return true;
            if (a > q) return false;
            return T(T(q / radix) * b) <= T(largest / radix);
        }

        /**
         * @brief a * b for a, b >= 0, saturated at max.
         *
         * @tparam T The real type.
         * @param a A value, >= 0 and finite.
         * @param b A value, >= 0 and finite.
         * @return a * b, at most max.
         */
        template<real T>
        constexpr T saturating_product(T const &a, T const &b)
        {
            if (b > T(1) && !detail::product_fits(a, b)) return (std::numeric_limits<T>::max)();
            return T(a * b);
        }

        /**
         * @brief The rounding error of a value of fn that is accurate to about eps: eps |f|, but at least the spacing
         * of the numbers below the normal range, where rounding is absolute; 0 for f = 0.
         *
         * Without the absolute part, a fn whose values are subnormal would have a rounding floor of 0, and Ridders
         * would report a result 192 denorm_min off with an estimate of 0. For normal values this is exactly eps |f|.
         *
         * @tparam T The real type.
         * @param f A value of fn, finite.
         * @return The rounding error, >= 0.
         */
        template<real T>
        constexpr T value_rounding(T const &f)
        {
            T e = std::numeric_limits<T>::epsilon() * math::abs(f);
            T tiny = T(std::numeric_limits<T>::denorm_min());
            if (f != T(0) && e < tiny) return tiny;
            return e;
        }

        /**
         * @brief a / (dh h^(N-1)) with dh = denominator * h, without forming h^(N-1) and without a spurious
         * underflow or overflow where the order of the divisions can avoid it.
         *
         * Dividing by dh first, then by h, keeps every intermediate between a and the result when dh <= 1 or h >= 1.
         * When dh > 1 > h, that order shrinks the value before the divisions by h grow it back, and the first quotient
         * can underflow to 0 although the result is normal (`Central<10>` for f'''' with h = 19 * 2^-22 would return 0
         * for a result of 2.6e-308). Then the divisions by h come first and dh last: the intermediates exceed the
         * result by at most the factor dh, so only a result within that factor of max can overflow spuriously, which
         * is reported as non_finite rather than as a silent 0. For N = 1 there is a single division either way.
         *
         * @tparam N The derivative order.
         * @tparam Saturating Whether each division saturates at max (for the rounding floors).
         * @tparam T The real type.
         * @param a The dividend.
         * @param dh denominator * h, > 0 (asserted).
         * @param h The step, > 0.
         * @return The quotient.
         */
        template<int N, bool Saturating, real T>
        constexpr T divide_by_powers(T const &a, T const &dh, T const &h)
        {
            // A precondition, not a check: every caller has already refused a step h <= 0 (derivative_with_step, or
            // check_step before a Ridders level), and dh is an integer >= 1 times h, so only a mistake in this file can
            // break it (docs/deriv/PHASE10.2_API.md, B9).
            assert(dh > T(0));
            auto const divide = [](T const &p, T const &q) -> T {
                if constexpr (Saturating)
                    return detail::saturating_quotient(p, q);
                else
                    return T(p / q);
            };
            T v = a;
            if (dh > T(1) && h < T(1)) {
                for (int i = 1; i < N; ++i) v = divide(v, h);
                return divide(v, dh);
            }
            v = divide(v, dh);
            for (int i = 1; i < N; ++i) v = divide(v, h);
            return v;
        }

        /**
         * @brief A two-point difference, with the values and the spacing it came from.
         *
         * Ridders needs the values and the spacing for its rounding floor; the two-node stencils use the value only.
         *
         * @tparam T The real type.
         */
        template<real T>
        struct Difference
        {
            /** @brief (f_hi - f_lo) / dx. */
            T value;

            /** @brief fn at the lower point. */
            T f_lo;

            /** @brief fn at the upper point. */
            T f_hi;

            /** @brief The distance between the points as evaluated, > 0. */
            T dx;
        };

        /**
         * @brief The rounding floor of a difference: its rounding error when fn is accurate to about eps.
         *
         * (eps |f_lo| + eps |f_hi|) / dx, eps applied term by term so that the sum cannot overflow, and saturated at
         * max.
         *
         * @tparam T The real type.
         * @param d The difference.
         * @return The floor, at most max.
         */
        template<real T>
        constexpr T rounding_floor(Difference<T> const &d)
        {
            return detail::saturating_quotient(
                T(detail::value_rounding(d.f_lo) + detail::value_rounding(d.f_hi)), d.dx);
        }

        /**
         * @brief The difference (f_hi - f_lo) / dx of two values of fn, checked: the arithmetic of difference(), and
         * the f' level of `ForwardRidders`, which has fn(x) already.
         *
         * @tparam T The real type.
         * @param f_lo fn at the lower point.
         * @param f_hi fn at the upper point.
         * @param dx The distance between the points as evaluated, > 0.
         * @return The difference with the values and the spacing, or error::non_finite if a value is not finite, or
         *         the difference or the quotient overflows.
         */
        template<real T>
        constexpr std::expected<Difference<T>, error> difference_of(T const &f_lo, T const &f_hi, T const &dx)
        {
            // Checked before subtracting, so neither inf - inf nor an overflowing difference is formed: constant
            // evaluation rejects arithmetic that produces a NaN (and on GCC an overflow), so the failure would be a
            // compile error instead of an error value.
            if (!math::isfinite(f_lo) || !math::isfinite(f_hi)) return std::unexpected(error::non_finite);
            if (!detail::sum_fits(f_hi, T(T(0) - f_lo))) return std::unexpected(error::non_finite);
            T const d = (f_hi - f_lo) / dx;
            if (!math::isfinite(d)) return std::unexpected(error::non_finite); // the quotient overflowed
            return Difference<T>{ .value = d, .f_lo = f_lo, .f_hi = f_hi, .dx = dx };
        }

        /**
         * @brief The difference (fn(x_hi) - fn(x_lo)) / (x_hi - x_lo), the central difference and both two-node rules.
         *
         * Divides by the distance between the points actually evaluated, not by the nominal one: the points are
         * rounded, and at x = 1 with h = 1e-5 their spacing can differ from 2h by about 1e-11 relative, as much as the
         * error aimed for.
         *
         * @tparam T The real type.
         * @tparam F The callable type.
         * @param fn The function.
         * @param x_lo The lower point, finite.
         * @param x_hi The upper point, finite.
         * @return The difference with fn's values and the spacing; error::invalid_argument if the points coincide,
         *         which is before fn is called; error::non_finite if fn is not finite at one of them, or the
         *         difference or the quotient overflows.
         */
        template<real T, typename F>
        constexpr std::expected<Difference<T>, error> difference(F &fn, T const &x_lo, T const &x_hi)
        {
            T const dx = x_hi - x_lo;
            // h is below the resolution of x: the caller's step is refused, before fn is called.
            if (dx == T(0)) return std::unexpected(error::invalid_argument);
            // fn may return an expression template, and every intermediate is a T const, never auto: an unevaluated
            // expression would hold references to its operands, which can dangle.
            T const f_lo = static_cast<T>(std::invoke(fn, x_lo));
            T const f_hi = static_cast<T>(std::invoke(fn, x_hi));
            return detail::difference_of(f_lo, f_hi, dx);
        }

        /**
         * @brief A second difference, with the values and the offsets it came from.
         *
         * @tparam T The real type.
         */
        template<real T>
        struct SecondDifference
        {
            /** @brief The estimate of f''. */
            T value;

            /** @brief fn at the lower point. */
            T f_lo;

            /** @brief fn at the upper point. */
            T f_hi;

            /** @brief The middle point minus the lower point, as evaluated, > 0. */
            T h_lo;

            /** @brief The upper point minus the middle point, as evaluated, > 0. */
            T h_hi;
        };

        /**
         * @brief The second difference ((f_hi - f_mid) / h_hi - (f_mid - f_lo) / h_lo) / ((h_hi + h_lo) / 2) of three
         * values of fn, checked: the arithmetic of second_difference(), and the f'' level of `ForwardRidders`, whose
         * middle point is x + h.
         *
         * Exact for quadratics whatever the rounding of the points, as long as the offsets are exact, which by
         * Sterbenz's lemma holds for 0 < h <= |x| (0 < 2h <= |x| for the forward points) in any radix; the rounding of
         * the points, about eps |x f'| / h^2, then drops out. In the Ridders prototype the nominal step instead gave a
         * worst case of 8.7 times the estimate for float, against 1.4. h^2 is never formed: it underflows for h below
         * about 1.5e-154 in double.
         *
         * @tparam T The real type.
         * @param f_lo fn at the lower point.
         * @param f_mid fn at the middle point.
         * @param f_hi fn at the upper point.
         * @param h_lo The middle point minus the lower point, as evaluated, > 0.
         * @param h_hi The upper point minus the middle point, as evaluated, > 0.
         * @return The second difference with the outer values and the offsets, or error::non_finite if a value is not
         *         finite, or a difference or quotient overflows.
         */
        template<real T>
        constexpr std::expected<SecondDifference<T>, error>
            second_difference_of(T const &f_lo, T const &f_mid, T const &f_hi, T const &h_lo, T const &h_hi)
        {
            // Every difference is checked before it is formed, as in difference_of(): two first differences that
            // overflow with the same sign would otherwise give inf - inf.
            if (!math::isfinite(f_lo) || !math::isfinite(f_mid) || !math::isfinite(f_hi))
                return std::unexpected(error::non_finite);
            if (!detail::sum_fits(f_hi, T(T(0) - f_mid)) || !detail::sum_fits(f_mid, T(T(0) - f_lo)))
                return std::unexpected(error::non_finite);
            T const up = T(f_hi - f_mid);
            T const down = T(f_mid - f_lo);
            if (!detail::quotient_fits(up, h_hi) || !detail::quotient_fits(down, h_lo))
                return std::unexpected(error::non_finite);
            T const d_hi = up / h_hi;
            T const d_lo = down / h_lo;
            if (!detail::sum_fits(d_hi, T(T(0) - d_lo))) return std::unexpected(error::non_finite);
            T const d = T(d_hi - d_lo) / T(T(h_hi + h_lo) / T(2));
            if (!math::isfinite(d)) return std::unexpected(error::non_finite); // the quotient overflowed
            return SecondDifference<T>{ .value = d, .f_lo = f_lo, .f_hi = f_hi, .h_lo = h_lo, .h_hi = h_hi };
        }

        /**
         * @brief The second difference of fn on x_lo < x < x_hi, from the offsets of the points actually evaluated
         * (second_difference_of()).
         *
         * @tparam T The real type.
         * @tparam F The callable type.
         * @param fn The function.
         * @param x The point, finite.
         * @param f0 fn(x), finite.
         * @param x_lo The lower point, finite and below x.
         * @param x_hi The upper point, finite and above x.
         * @return The second difference with fn's values and the offsets, or error::non_finite if fn is not finite
         *         at a point, or a difference or quotient overflows.
         */
        template<real T, typename F>
        constexpr std::expected<SecondDifference<T>, error>
            second_difference(F &fn, T const &x, T const &f0, T const &x_lo, T const &x_hi)
        {
            T const h_lo = x - x_lo;
            T const h_hi = x_hi - x;
            T const f_lo = static_cast<T>(std::invoke(fn, x_lo));
            T const f_hi = static_cast<T>(std::invoke(fn, x_hi));
            return detail::second_difference_of(f_lo, f0, f_hi, h_lo, h_hi);
        }

        /**
         * @brief The rounding floor of a second difference: ((eps |f_hi| + eps |f_mid|) / h_hi + (eps |f_mid| +
         * eps |f_lo|) / h_lo) / ((h_hi + h_lo) / 2), its first-order sensitivity to fn's rounding (the Lagrange weights
         * of the three points times eps |f|).
         *
         * Saturated at every step: one saturation is not enough, since fn = 1e300 over h = 1e-300 overflows the inner
         * division, and fn = 1 over h = 1e-170 only the last.
         *
         * @tparam T The real type.
         * @param d The second difference.
         * @param f_mid fn at the middle point.
         * @return The floor, at most max.
         */
        template<real T>
        constexpr T second_floor(SecondDifference<T> const &d, T const &f_mid)
        {
            T const e0 = detail::value_rounding(f_mid);
            T const hi = detail::saturating_quotient(T(detail::value_rounding(d.f_hi) + e0), d.h_hi);
            T const lo = detail::saturating_quotient(T(e0 + detail::value_rounding(d.f_lo)), d.h_lo);
            return detail::saturating_quotient(detail::saturating_sum(hi, lo), T(T(d.h_hi + d.h_lo) / T(2)));
        }

        /**
         * @brief A weighted sum of fn's values, and the sum of their rounding errors for Ridders' floor.
         *
         * @tparam T The real type.
         */
        template<real T>
        struct WeightedSum
        {
            /** @brief sum_k numerators[k] * f_k. */
            T value;

            /** @brief sum_k |numerators[k]| eps |f_k|, when requested; 0 otherwise. */
            T magnitude;

            /** @brief fn at node -1, if the rule has one; 0 otherwise. */
            T f_minus;

            /** @brief fn at node +1, if the rule has one; 0 otherwise. */
            T f_plus;
        };

        /**
         * @brief sum_k numerators[k] * fn(x + nodes[k] h), with nothing overflowing before it is checked.
         *
         * Before each term is formed, |f_k| <= max / |numerators[k]| is checked, then the partial sum with sum_fits:
         * finite values can give an infinite term or sum, and the next term of opposite sign then a NaN, which
         * constant evaluation rejects. A constant 1e308 under `Central<4>` would do exactly that (-8e308, then
         * inf - inf). A sum that would not fit is non_finite; every other sum is formed exactly as before, term by
         * term in node order.
         *
         * @tparam Magnitude Whether to accumulate the magnitude, which only Ridders needs; its bases have numerators
         *                   of at most 6, so for any eps below 1/32 the magnitude cannot overflow.
         * @tparam Size The number of nodes.
         * @tparam T The real type.
         * @tparam F The callable type.
         * @param fn The function.
         * @param t The table.
         * @param x The point, finite.
         * @param h The step, > 0, with every point finite.
         * @param f0 fn(x), if the caller already has it; otherwise node 0 evaluates it.
         * @return The sum, or error::non_finite.
         */
        template<bool Magnitude, std::size_t Size, real T, typename F>
        constexpr std::expected<WeightedSum<T>, error>
            weighted_sum(F &fn, Table<Size> const &t, T const &x, T const &h, std::optional<T> const &f0)
        {
            T sum = T(0);
            T magnitude = T(0);
            T f_minus = T(0);
            T f_plus = T(0);
            for (std::size_t k = 0; k < Size; ++k) {
                int const node = t.nodes[k];
                int const c = t.numerators[k];
                T const xk = node == 0 ? x : T(x + T(node) * h); // a T const lvalue, as for two nodes
                T const fk = node == 0 && f0 ? *f0 : static_cast<T>(std::invoke(fn, xk));
                if (!math::isfinite(fk)) return std::unexpected(error::non_finite);
                if (node == -1) f_minus = fk;
                if (node == 1) f_plus = fk;
                T const size = T(c < 0 ? -c : c);
                if (c != 0 && !detail::product_fits(math::abs(fk), size)) return std::unexpected(error::non_finite);
                T const term = T(T(c) * fk);
                if (!detail::sum_fits(sum, term)) return std::unexpected(error::non_finite);
                sum = T(sum + term);
                if constexpr (Magnitude) magnitude = T(magnitude + size * detail::value_rounding(fk));
            }
            return WeightedSum<T>{ .value = sum, .magnitude = magnitude, .f_minus = f_minus, .f_plus = f_plus };
        }

        /**
         * @brief The largest node of a table in magnitude, K: its points lie within K h of x.
         *
         * @tparam Size The number of nodes.
         * @param t The table.
         * @return K.
         */
        template<std::size_t Size>
        constexpr int largest_node(Table<Size> const &t) noexcept
        {
            int const lo = t.nodes[0];
            int const hi = t.nodes[Size - 1];
            return -lo > hi ? -lo : hi;
        }

        /**
         * @brief max(2K, denominator) of a table, the q of fits(): 2, 2, 4, 4 for `Central<2>` and f' to f'''', 2N
         * for `Forward<1>`.
         *
         * @tparam Size The number of nodes.
         * @param t The table.
         * @return q.
         */
        template<std::size_t Size>
        constexpr int reach(Table<Size> const &t) noexcept
        {
            int const k = 2 * detail::largest_node(t);
            return k > t.denominator ? k : t.denominator;
        }

        /**
         * @brief The N-th derivative of fn at x by stencil S with step h.
         *
         * By Taylor's theorem, sum_k w_k f(x + n_k h) = sum_j M_j h^j f^(j)(x) / j!, with the moments M_j =
         * sum_k w_k n_k^j. The weights make M_N = N! denominator and M_j = 0 for every other j up to N + order - 1, so
         * the sum divided by denominator * h^N is f^(N)(x) plus a truncation error of order h^order. For Central<2>
         * and f', the even terms cancel: (f(x + h) - f(x - h)) / 2h = f'(x) + h^2/6 f'''(x) + O(h^4).
         *
         * @tparam S The stencil.
         * @tparam N The derivative order.
         * @tparam T The real type.
         * @tparam F The callable type.
         * @param fn The function.
         * @param x The point; a NaN x fails the overflow check.
         * @param h The step, > 0 and finite.
         * @return The estimate; error::invalid_argument if the step is refused, which is before fn is called: it is
         *         too large for x (fits() fails, which can happen with every point finite), it is below the
         *         resolution of x, or two neighbouring points coincide; error::non_finite if a value of fn is not
         *         finite or the computation overflows.
         */
        template<typename S, int N, real T, typename F>
        // NOLINTNEXTLINE(readability-function-cognitive-complexity): one branch per kind of rule, at compile time
        constexpr std::expected<T, error> stencil_derivative(F &fn, T const &x, T const &h)
        {
            constexpr auto table = detail::make_table<N>(S{});
            constexpr std::size_t size = table.nodes.size();
            constexpr int lo = table.nodes[0];
            constexpr int hi = table.nodes[size - 1];
            // The three refusals of a step below come before fn is called, so they are the caller's argument
            // (invalid_argument); what fn's values produce afterwards is non_finite.
            if (!detail::fits(x, h, detail::reach(table))) return std::unexpected(error::invalid_argument);

            if constexpr (size == 2) {
                // With two nodes (f' only), the weights are -1 and +1 over hi - lo, so the difference is the whole
                // formula.
                auto const point = [&x, &h](int k) -> T {
                    if (k == 0) return x;
                    return T(x + T(k) * h);
                };
                return detail::difference(fn, point(lo), point(hi)).transform([](Difference<T> const &d) -> T {
                    return d.value;
                });
            } else {
                // h is below the resolution of x. Both sides are checked: at a power of the radix the spacing differs
                // on the two sides of x, so h can move x one way and not the other (at x = -1, h = 0x1.8p-54 moves x
                // up but not down), which would leave Backward and Central rules with coinciding points and a wrong
                // result.
                if (T(x + h) == x || T(x - h) == x) return std::unexpected(error::invalid_argument);
                if constexpr (N == 2 && std::same_as<S, Central<2>>) {
                    // The three-point f'' from the actual offsets, as the two-node f' rules use the actual distance.
                    T const f0 = static_cast<T>(std::invoke(fn, x));
                    if (!math::isfinite(f0)) return std::unexpected(error::non_finite);
                    return detail::second_difference(fn, x, f0, T(x - h), T(x + h))
                        .transform([](SecondDifference<T> const &d) -> T { return d.value; });
                } else {
                    // With more nodes, dividing by the outer-node distance would cancel the outer-node rounding only
                    // for two-node rules and enlarge it for the others (4x for Central<4>), so the divisor is
                    // denominator * h, then h N - 1 more times, never h^N (h^4 underflows below 1.2e-77 in double):
                    // with dyadic x and a power-of-two h the result is then exact for polynomials of degree up to
                    // N + order - 1. The divisions are ordered so that they neither underflow nor overflow
                    // spuriously (divide_by_powers). Node rounding adds about S / 2 * eps * |x f'| / h^N, the same
                    // order as fn's rounding. Neighbouring points must differ: at h near 0.6 ulp(x), x + h and x + 2h
                    // round to the same value, and the rule would return a finite but wrong value.
                    // The points as fn would receive them: x itself for node 0, x + k h otherwise. The predicate is
                    // pure, and adjacent_find stops at the first pair of nodes whose points are not increasing.
                    auto const point = [&x, &h](int k) -> T {
                        if (k == 0) return x;
                        return T(x + T(k) * h);
                    };
                    auto const not_increasing = [&point](int a, int b) { return !(point(a) < point(b)); };
                    if (std::ranges::adjacent_find(table.nodes, not_increasing) != table.nodes.end())
                        return std::unexpected(error::invalid_argument);
                    std::optional<T> const none;
                    // fn is called inside weighted_sum, before the chain; the quotient can still overflow, so the
                    // continuation is and_then. It copies the constexpr denominator into an init-capture: a
                    // multiprecision T's constructor binds its argument to a reference, which odr-uses a constexpr
                    // local and so needs a capture, while for double it does not, and a capture of the variable itself
                    // is then unused (a warning). A closure member serves both. fn is never captured.
                    return detail::weighted_sum<false>(fn, table, x, h, none)
                        .and_then([&h, denominator = table.denominator](
                                      WeightedSum<T> const &s) -> std::expected<T, error> {
                            T d = detail::divide_by_powers<N, false>(s.value, T(T(denominator) * h), h);
                            // A quotient that is not finite overflowed: non_finite.
                            if (!math::isfinite(d)) return std::unexpected(error::non_finite);
                            return d;
                        });
                }
            }
        }

        /**
         * @brief An array of N copies of v, so that T need not be default-constructible.
         *
         * @tparam N The size.
         * @tparam T A copy-constructible type: the rows of ridders() hold Level<T>, which is not a real type.
         * @param v The value.
         * @return The array.
         */
        template<std::size_t N, std::copy_constructible T>
        constexpr std::array<T, N> filled(T const &v)
        {
            return [&v]<std::size_t... I>(std::index_sequence<I...>) { return std::array<T, N>{ ((void)I, v)... }; }(
                       std::make_index_sequence<N>{});
        }

        /**
         * @brief The levels an extrapolation method may attempt in all, restarts included: at most 64 evaluations of
         * fn for f', 65 for f'', 128 for f''' and 129 for f'''' by `Ridders`, and 33, 65, 97 and 129 by the one-sided
         * methods (fn(x) once, then N per level).
         *
         * Only a guard: a result takes 5 to 11 levels for f' in double and float, 10 to 19 for 50 and 100 digits, up
         * to 18 near an edge; f''' and f'''' take up to 20 levels for 100 digits, and 28 after restarts at a pole.
         * Near a domain edge the one-sided methods may use all of them.
         */
        inline constexpr int ridders_levels = 32;

        /**
         * @brief The divisor of Ridders' default initial step max(|x|, 1) / divisor, for orders 1 to 4.
         *
         * For f' s/8 and s/32 were equally accurate in the prototype and s/32 needed fewer evaluations; s/2 was
         * fooled by sin(20x) and s/128 lost a digit. The base's rounding error grows as 1/h^N, so a larger start pays
         * for higher orders: for f'' s/4 was 1.6 times as accurate as s/8 for one more evaluation (7 times s/32), for
         * f''' and f'''' 1.6 and 2.6 times. Powers of two, so the steps are exact.
         */
        inline constexpr std::array<int, 4> ridders_divisors{ 32, 4, 4, 4 };

        /**
         * @brief The divisor of the one-sided methods' default initial step max(|x|, 1) / divisor, for every order.
         *
         * Their rules reach N h. In the prototype (docs/deriv/PHASE5_API.md) s/32 was, for f' to f''', the more
         * accurate of the two starts without a gross error (s/64 lost 1.4 to 2 times; s/16 had one for f'' and f''',
         * s/4 five), and for f'''' it had the fewest gross errors (5 of 2,700, against 9 at s/16 and 34 at s/64) and a
         * worst case of 1.8 times the estimate, against 12 at s/16.
         */
        inline constexpr int one_sided_divisor = 32;

        /**
         * @brief One level of an extrapolation tableau: the base rule's estimate and its rounding floor.
         *
         * @tparam T The real type.
         */
        template<real T>
        struct Level
        {
            /** @brief The base rule's estimate of the derivative at this step. */
            T value;

            /** @brief Its rounding error when fn is accurate to about eps, at most max. */
            T floor;
        };

        /**
         * @brief One level of an extrapolation tableau for the N-th derivative at step h: the rule of order N of the
         * base S, `Central<2>` (`Ridders`) or `Forward<1>` (the one-sided methods).
         *
         * f' and f'' use the actual distance and offsets (difference_of(), second_difference_of()): with the nominal
         * step, the prototype's worst case was 22 against 3.6 times the estimate for central f', and 8.7 against 1.4
         * for float f''. The forward f' is (f(x+h) - f(x)) / h, its f'' the second difference on x, x + h, x + 2h.
         *
         * f''' and f'''' use the nominal step with S's table: centrally (f(x+2h) - 2f(x+h) + 2f(x-h) - f(x-2h)) / 2h^3
         * and (f(x+2h) - 4f(x+h) + 6f(x) - 4f(x-h) + f(x-2h)) / h^4, with errors h^2 f^(5)/4 and h^2 f^(6)/6 at the
         * lowest order, whose expansions are even as the central tableau needs; forward the N-th forward difference
         * over h^N, with an error N/2 h f^(N+1) + O(h^2). Their floor has two parts, each saturated at every step:
         * fn's rounding, sum |w_k| eps |f_k| / (denominator h^N), and the rounding of the points, which the nominal
         * step leaves in: each point x + k h is off by up to eps/2 (|x| + K h), K the largest node, which moves its
         * value by about that times f', so eps/2 (|x| + K h) |f'| sum |w_k| / (denominator h^N), with f' from the
         * values at x +- h (central) or at x and x + h (forward). Without the second part, the prototype's central f'''
         * of exp(10x) on [1, 3] was covered in 96.3% of the cases, with it in 99.0%.
         *
         * @tparam S The base stencil.
         * @tparam N The derivative order.
         * @tparam T The real type.
         * @tparam F The callable type.
         * @param fn The function.
         * @param x The point, finite.
         * @param f0 fn(x) where the table has node 0 (even N centrally, always forward); unused otherwise.
         * @param h The step, with every point finite and distinct.
         * @return The level, or error::non_finite.
         */
        template<typename S, int N, real T, typename F>
        constexpr std::expected<Level<T>, error> ridders_level(F &fn, T const &x, T const &f0, T const &h)
        {
            // In every branch fn is called before the chain (inside difference, second_difference or weighted_sum,
            // or directly for f_1 and f_2), so the order of its calls is that of the code; the continuations capture
            // data only, never fn. transform where the level only wraps the difference, and_then where it can still
            // fail (the last branch, whose quotient can overflow).
            if constexpr (constexpr bool central = std::same_as<S, Central<2>>; N == 1 && central) {
                return detail::difference(fn, T(x - h), T(x + h)).transform([](Difference<T> const &d) -> Level<T> {
                    return Level<T>{ .value = d.value, .floor = detail::rounding_floor(d) };
                });
            } else if constexpr (N == 1) {
                T const x_1 = T(x + h);
                T const dx = T(x_1 - x);
                T const f_1 = static_cast<T>(std::invoke(fn, x_1));
                return detail::difference_of(f0, f_1, dx).transform([](Difference<T> const &d) -> Level<T> {
                    return Level<T>{ .value = d.value, .floor = detail::rounding_floor(d) };
                });
            } else if constexpr (N == 2 && central) {
                return detail::second_difference(fn, x, f0, T(x - h), T(x + h))
                    .transform([&f0](SecondDifference<T> const &d) -> Level<T> {
                        return Level<T>{ .value = d.value, .floor = detail::second_floor(d, f0) };
                    });
            } else if constexpr (N == 2) {
                T const x_1 = T(x + h);
                T const x_2 = T(x + T(2) * h);
                T const f_1 = static_cast<T>(std::invoke(fn, x_1));
                T const f_2 = static_cast<T>(std::invoke(fn, x_2));
                return detail::second_difference_of(f0, f_1, f_2, T(x_1 - x), T(x_2 - x_1))
                    .transform([&f_1](SecondDifference<T> const &d) -> Level<T> {
                        return Level<T>{ .value = d.value, .floor = detail::second_floor(d, f_1) };
                    });
            } else {
                constexpr auto table = detail::make_table<N>(S{});
                constexpr int k_max = detail::largest_node(table);
                // The sum of the weights' magnitudes, in units of 1 / denominator.
                constexpr int weights =
                    std::ranges::fold_left(table.numerators, 0, [](int w, int c) { return w + (c < 0 ? -c : c); });
                std::optional<T> const cached = f0;
                // The continuation captures x, h and f0 by reference, and copies the constexpr integers it converts
                // to T into init-captures, as in stencil_derivative: a multiprecision T's constructor binds its
                // argument to a reference, which odr-uses a constexpr local, while for double it does not. The names
                // differ from the locals', since an init-capture of the same name shadows it (a Clang warning).
                // central is only read, which needs no capture. fn is never captured.
                return detail::weighted_sum<true>(fn, table, x, h, cached)
                    .and_then([&x, &h, &f0, denominator = table.denominator, largest_k = k_max, weight_sum = weights](
                                  WeightedSum<T> const &s) -> std::expected<Level<T>, error> {
                        T const eps = std::numeric_limits<T>::epsilon();
                        T const slope = central
                                            ? detail::saturating_quotient(detail::distance(s.f_plus, s.f_minus),
                                                  T(T(2) * h))
                                            : detail::saturating_quotient(detail::distance(s.f_plus, f0), h);
                        T const spread = T(T(eps / T(2)) * T(math::abs(x) + T(largest_k) * h)) * T(weight_sum);
                        T const divisor = T(denominator) * h;
                        T const value = detail::divide_by_powers<N, false>(s.value, divisor, h);
                        T const rounding = detail::divide_by_powers<N, true>(s.magnitude, divisor, h);
                        T const points =
                            detail::divide_by_powers<N, true>(detail::saturating_product(spread, slope), divisor, h);
                        // A quotient that is not finite overflowed: non_finite.
                        if (!math::isfinite(value)) return std::unexpected(error::non_finite);
                        return Level<T>{ .value = value, .floor = detail::saturating_sum(rounding, points) };
                    });
            }
        }

        /**
         * @brief The rounding floor of an extrapolated entry, from those of its parents: (r f_new + f_old) / (r - 1)
         * for the column factor r, saturated at every step, and max (unknown) stays max.
         *
         * A[i][j] = (r A[i][j-1] - A[i-1][j-1]) / (r - 1), and the coefficients of the levels in an entry alternate in
         * sign, so this is exactly sum |c_k| floor_k, the first-order bound on the entry's rounding.
         *
         * @tparam T The real type.
         * @param f_new The floor of A[i][j-1].
         * @param f_old The floor of A[i-1][j-1].
         * @param factor r, 2^j for the one-sided methods.
         * @return The floor of A[i][j], at most max.
         */
        template<real T>
        constexpr T propagated_floor(T const &f_new, T const &f_old, T const &factor)
        {
            T largest = (std::numeric_limits<T>::max)();
            T const sum = detail::saturating_sum(detail::saturating_product(f_new, factor), f_old);
            if (sum == largest) return largest;
            return T(sum / T(factor - T(1)));
        }

        /**
         * @brief What check_step() found for one step of Ridders' extrapolation.
         */
        enum class step_check {
            /** A level can be formed: the step is positive, and its points fit and differ. */
            passes,
            /** It is too large for x (fits() fails): it gives no level, and a smaller step may. */
            overflows,
            /** It is not positive, or neighbouring points coincide: the resolution of x, where the levels end. */
            resolution
        };

        /**
         * @brief Whether a level of Ridders' extrapolation can be formed at x with the step h: the one check of a
         * step, for the level loop of ridders() and for the walk before fn is called (allows_two_levels()), so that
         * the two cannot drift apart.
         *
         * The points are formed only where they are finite, so the overflow check comes before them: below the
         * resolution of x the points coincide, and a tiny h can have underflowed to 0. Neighbouring points must
         * differ too: at h near 0.6 ulp, x + h and x + 2h round to the same value.
         *
         * The rule's constants (its reach and the range of its nodes) are derived here from S and N, the one place
         * that derives them, so that the walk before fn and the level loop cannot use different ones.
         *
         * @tparam S The base stencil, `Central<2>` or `Forward<1>`.
         * @tparam N The derivative order.
         * @tparam T The real type.
         * @param x The point, finite.
         * @param h The step, finite and not negative.
         * @return What the step allows.
         */
        template<typename S, int N, real T>
        constexpr step_check check_step(T const &x, T const &h)
        {
            // static: MSVC cl evaluates a function's constexpr locals again on each call in constant evaluation, so
            // the walk's up to 32 calls rebuilt the table and exceeded /constexpr:steps; static evaluates them once.
            static constexpr auto table = detail::make_table<N>(S{});
            static constexpr std::size_t size = table.nodes.size();
            // The points of a level reach x +- K h (K = 1 or 2 centrally, N forward).
            static constexpr int q = detail::reach(table);
            // The nodes and 0 are the consecutive integers lo ... hi for both bases: these points must differ.
            static constexpr int lo = table.nodes[0] < 0 ? table.nodes[0] : 0;
            static constexpr int hi = table.nodes[size - 1] > 0 ? table.nodes[size - 1] : 0;
            if (!(h > T(0))) return step_check::resolution;
            if (!detail::fits(x, h, q)) return step_check::overflows;
            auto const point = [&x, &h](int k) -> T {
                if (k == 0) return x;
                return T(x + T(k) * h);
            };
            // Every pair of neighbouring points before k differs. k runs once over the rule's nodes from lo to hi - 1,
            // a fixed range of at most a few integers, so the loop ends. It stays a loop by the user's answer to Q5;
            // adjacent_find over std::views::iota is deferred (docs/deriv/PHASE10.2_API.md, finding 9e).
            for (int k = lo; k < hi; ++k)
                if (point(k) == point(k + 1)) return step_check::resolution;
            return step_check::passes;
        }

        /**
         * @brief Whether the initial step h leaves Ridders' extrapolation two consecutive levels at x: a walk over
         * the steps the level loop of ridders() would try, made before fn is called.
         *
         * A tableau needs two consecutive levels, and what fn returns can only take levels away. If the steps
         * themselves allow no two, no value of fn helps: the step is the caller's argument to correct, and ridders()
         * refuses it without calling fn. This is our own construction, specified in docs/PHASE10.1_API.md
         * (Behaviour B), not part of Ridders' method.
         *
         * The walk mirrors the loop, so that it refuses exactly the steps for which the loop could never form a
         * tableau. It forms each step from the one before as the loop does, by halving in T (not as h / 2^k: halving
         * can round in a decimal T). Each step uses one of the ridders_levels the loop may spend, whatever fn
         * returns there. A step that fails fits() uses one and gives no level; since fits() only gets easier
         * as h shrinks, such steps come first. The first step at the resolution of x ends the walk, as it ends the
         * loop. Usually the first two steps pass, and the walk costs two checks.
         *
         * @tparam S The base stencil, `Central<2>` or `Forward<1>`.
         * @tparam N The derivative order.
         * @tparam T The real type.
         * @param x The point, finite.
         * @param h The initial step, > 0 and finite.
         * @return true if two consecutive steps pass within the levels' budget.
         */
        template<typename S, int N, real T>
        constexpr bool allows_two_levels(T const &x, T const &h)
        {
            bool previous = false; // whether the step before this one passed
            T h_i = h;
            for (int budget = ridders_levels; budget > 0; --budget, h_i = T(h_i / T(2))) {
                step_check const check = detail::check_step<S, N>(x, h_i);
                if (check == step_check::resolution) return false;
                bool const passes = check == step_check::passes;
                if (passes && previous) return true;
                previous = passes;
            }
            return false;
        }

        /**
         * @brief The best entry of a Ridders tableau so far: what the scan stores, and what the tableau's end reads.
         *
         * @tparam T The real type.
         */
        template<real T>
        struct Candidate
        {
            /** @brief The entry A[i][j]. */
            T value;

            /** @brief Its error estimate, max(change from its diagonal parent, floor): what the scan compares. */
            T estimate;

            /** @brief Its rounding floor, which the trust test compares. */
            T floor;
        };

        /**
         * @brief The state of a run of ridders(): what changes from one level to the next, and nothing else.
         *
         * x and fn(x) stay the same for the whole run, so they are arguments of advance(), not members. Nor is the
         * first step of a tableau a member: every step the run tries is half the step tried before it, whether the
         * level continues the tableau or starts a new one, so the state needs only h, the next step. Built once in
         * ridders(), whose designated initialiser names the members that have no default member initialiser.
         *
         * @tparam T The real type.
         */
        template<real T>
        struct RiddersState
        {
            /** @brief The previous row A[i-1][0..i-1], each entry with its floor. */
            std::array<Level<T>, ridders_levels> previous;

            /** @brief The current row A[i][0..i], each entry with its floor (extrapolate_row() says which). */
            std::array<Level<T>, ridders_levels> row;

            /** @brief The step of the next level. */
            T h;

            /** @brief The next level's index in the current tableau. */
            std::size_t i = 0;

            /** @brief The levels left to attempt, restarts included. */
            int budget = ridders_levels;

            /** @brief The current tableau's best entry, which it has from its second level on. */
            std::optional<Candidate<T>> best{};

            /** @brief A[i][i] of the last level formed, which the best entry must agree with. */
            T diagonal = T(0);

            /** @brief The levels in a row that improved no estimate. */
            int stall = 0;

            /** @brief The last result that failed the trust test, for the Failure if none passes it. */
            std::optional<Estimate<T>> untrusted{};
        };

        /**
         * @brief The new row A[i][0..i] of a Ridders tableau, from the level D_i and the previous row, each entry with
         * its floor, in Burden's difference form.
         *
         * The one place that sets an entry's floor. Centrally it is the newest level's floor, as chosen with the
         * prototype; one-sided it is carried through the tableau (propagated_floor()), which central Ridders neither
         * computes nor reads.
         *
         * @tparam S The base stencil, `Central<2>` or `Forward<1>`.
         * @tparam T The real type.
         * @param s The state, with i the level's index; its row is written.
         * @param level The level D_i.
         * @return false where a difference of two parents or an entry would exceed max, so that the tableau must go.
         */
        template<typename S, real T>
        constexpr bool extrapolate_row(RiddersState<T> &s, Level<T> const &level)
        {
            // Column j removes the h^(2j) term centrally (r = 4^j) and the h^j term one-sided (r = 2^j); see ridders().
            constexpr bool central = std::same_as<S, Central<2>>;
            constexpr int ratio = central ? 4 : 2;
            s.row[0] = level;
            T factor = T(1);
            // Both the difference and the sum are checked before they are formed: finite entries of opposite sign can
            // differ by more than max. j runs once from 1 to i, so the loop ends.
            for (std::size_t j = 1; j <= s.i; ++j) {
                factor = T(factor * T(ratio));
                if (!detail::sum_fits(s.row[j - 1].value, T(T(0) - s.previous[j - 1].value))) return false;
                T const correction = T((s.row[j - 1].value - s.previous[j - 1].value) / (factor - T(1)));
                if (!detail::sum_fits(s.row[j - 1].value, correction)) return false;
                s.row[j].value = T(s.row[j - 1].value + correction);
                if constexpr (central)
                    s.row[j].floor = level.floor;
                else
                    s.row[j].floor = detail::propagated_floor(s.row[j - 1].floor, s.previous[j - 1].floor, factor);
            }
            return true;
        }

        /**
         * @brief The scan of the new row for the tableau's best entry, and the count of the levels in a row that
         * improved nothing.
         *
         * The estimate of an extrapolated entry is its change from its diagonal parent (the textbook
         * successive-approximation estimate), but never less than its rounding floor: the minimum of noisy differences
         * is biased low. Without the floor, the estimate was below the actual error in 58% of the prototype's random
         * cases. Of two equal estimates the first is kept. An entry equal to its parent ends the tableau: nothing is
         * left to learn (a derivative that is exactly 0 then costs 4 to 6 evaluations instead of 64).
         *
         * Each halving multiplies the rounding error of D_i by 2^N, so once two levels improve nothing, more levels
         * only add rounding. One level is not enough: in the prototype a Runge-function case then stopped early with
         * an error of 3.7e-5. The first level of a tableau has no extrapolated entry, and is not counted.
         *
         * @tparam T The real type.
         * @param s The state, with the new row formed; its best entry and its stall count are updated.
         * @return true where the tableau ends: on an entry equal to its parent, or after two levels in a row that
         *         improved nothing.
         */
        template<real T>
        constexpr bool scan_row(RiddersState<T> &s)
        {
            bool improved = false;
            // j runs once from 1 to i, so the loop ends.
            for (std::size_t j = 1; j <= s.i; ++j) {
                Level<T> const &entry = s.row[j];
                T const change = detail::distance(entry.value, s.previous[j - 1].value);
                if (change == T(0)) {
                    s.best = Candidate<T>{ .value = entry.value, .estimate = entry.floor, .floor = entry.floor };
                    return true;
                }
                T const estimate = change < entry.floor ? entry.floor : change;
                if (!s.best || estimate < s.best->estimate) {
                    s.best = Candidate<T>{ .value = entry.value, .estimate = estimate, .floor = entry.floor };
                    improved = true;
                }
            }
            if (s.i > 0) {
                s.stall = improved ? 0 : s.stall + 1;
                if (s.stall == 2) return true;
            }
            return false;
        }

        /**
         * @brief A new Ridders tableau, below the last step tried: the one place that says where a new tableau
         * starts, for both ways to it (a level that is not finite, and a result that fails the trust test).
         *
         * Restarting at half the previous tableau's first step would evaluate the same large steps again, and the
         * levels would run out before the step reached fn's scale. Measured in the prototype, that slower descent
         * misses poles 1e-3 and 1e-4 from x with central Ridders (f'' to f'''' off by 1 to 11, uncovered), and the
         * one-sided methods fail at sqrt and log at 1e-6 and 1e-8. A case the slower descent handles can lose up to 8
         * times in accuracy here; restarts overlapping one or two levels do worse on every measure. The rows are not
         * reset: a level reads only entries that this tableau has written.
         *
         * @tparam T The real type.
         * @param s The state, with h the last step tried.
         */
        template<real T>
        constexpr void start_tableau(RiddersState<T> &s)
        {
            s.h = T(s.h / T(2));
            s.i = 0;
            s.best.reset();
            s.stall = 0;
        }

        /**
         * @brief The end of a Ridders tableau: the result from its best entry, returned if it passes the trust test,
         * and otherwise kept as the last untrusted one, with a new tableau started below the last step tried.
         *
         * The best entry must also agree with the most recent diagonal entry, which catches one that only looked good
         * (aliasing). This cut the prototype's uncovered cases from 3.9% to under 1%.
         *
         * The trust test: at most two correct bits, and more error than rounding explains, means that fn misbehaves
         * within the tableau's first step without producing a non-finite value (a pole near x, aliasing, or, for a
         * one-sided base, fn varying on a scale far below that step), so the result is not trusted and the run
         * starts again. A derivative that is 0 has an estimate near the floor and is not affected. In the prototype,
         * the factor 1 instead of 4 left 11 of 400 poles 1/(x - a) uncovered for f' (32 for f''), 4 and 16 none; 16
         * to 256 for the floor gave identical results. Written with divisions, which cannot overflow: the floor, and
         * so the estimate, saturates at max.
         *
         * @tparam T The real type.
         * @param s The state, after the tableau's last level.
         * @return The result, if it passes the trust test; otherwise nothing. A tableau without a best entry also
         *         gives nothing: it ends only with the budget at 0, which ends the run.
         */
        template<real T>
        constexpr std::optional<Estimate<T>> end_tableau(RiddersState<T> &s)
        {
            if (!s.best) {
                // A tableau has a best entry from its second level on, and advance() ends one after its first level
                // only at the resolution of x or with the budget spent, both with the budget at 0.
                assert(s.budget == 0);
                return std::nullopt;
            }
            // The reference into s.best lives in this block only: start_tableau(), below, resets s.best, and a use of
            // the reference after that would be undefined behaviour.
            {
                Candidate<T> const &best = *s.best;
                T const disagreement = detail::distance(best.value, s.diagonal);
                T const abs_error = best.estimate < disagreement ? disagreement : best.estimate;
                Estimate<T> result{ .value = best.value, .abs_error = abs_error };
                if (bool const untrusted =
                        abs_error >= T(math::abs(best.value) / T(4)) && T(abs_error / T(64)) > best.floor;
                    !untrusted)
                    return result;
                s.untrusted = result;
            }
            detail::start_tableau(s);
            return std::nullopt;
        }

        /**
         * @brief The action of a Ridders run: one level, tried at the step s.h, and the state updated in place.
         *
         * In the order of the method: the check of the step; the level; the new row; the scan; then the tableau's end
         * where the scan ends it or the budget is spent, or else the next step. A level that is not finite, or an
         * entry, or the difference of its parents, that would exceed max, discards the tableau without the trust test
         * and starts a new one below the failing step. At the resolution of x no smaller step exists: the budget is set
         * to 0, which ends the run, and the tableau ends with its trust test.
         *
         * @tparam S The base stencil, `Central<2>` or `Forward<1>`.
         * @tparam N The derivative order.
         * @tparam T The real type.
         * @tparam F The callable type.
         * @param fn The function.
         * @param x The point, finite.
         * @param f0 fn(x) where the table has node 0; unused otherwise.
         * @param s The state.
         * @return The result where a tableau ends with one that passes the trust test; otherwise nothing.
         */
        template<typename S, int N, real T, typename F>
        constexpr std::optional<Estimate<T>> advance(F &fn, T const &x, T const &f0, RiddersState<T> &s)
        {
            // Checked before evaluating (check_step(), which the walk before fn shares). At the resolution of x the
            // levels end, and the step uses none of the budget; a step whose points do not fit uses one level and
            // gives none.
            step_check const check = detail::check_step<S, N>(x, s.h);
            if (check == step_check::resolution) {
                s.budget = 0; // no smaller step exists, so the run ends after this tableau
                return detail::end_tableau(s);
            }
            --s.budget;
            std::expected<Level<T>, error> const level =
                check == step_check::passes ? detail::ridders_level<S, N>(fn, x, f0, s.h)
                                            : std::expected<Level<T>, error>(std::unexpect, error::non_finite);
            // fn is not finite within reach of x (or an entry, or the difference of its parents, would exceed max):
            // every earlier level's interval contained the bad point, so the whole tableau goes, and a new one starts
            // below the failing step.
            if (!level || !detail::extrapolate_row<S>(s, *level)) {
                detail::start_tableau(s);
                return std::nullopt;
            }
            bool const ends = detail::scan_row(s);
            s.diagonal = s.row[s.i].value;
            std::ranges::swap(s.previous, s.row);
            if (ends || s.budget == 0) return detail::end_tableau(s);
            s.h = T(s.h / T(2));
            ++s.i;
            return std::nullopt;
        }

        /**
         * @brief Ridders' extrapolation of the rule of order N of the base S at x, from the initial step h:
         * `Central<2>` for `Ridders`, `Forward<1>` for the one-sided methods.
         *
         * From Ridders (1982) and Richardson extrapolation (Burden et al., Numerical Analysis, 10th ed., Section 4.2),
         * with an a posteriori error estimate. The constants are our own, chosen with a prototype
         * (docs/deriv/PHASE3_API.md, docs/deriv/PHASE4_API.md, docs/deriv/PHASE5_API.md): ratio 2, two levels of
         * stall, the rounding floor, the untrusted-result test; the same for every order and base.
         *
         * Level i is the base rule D_i at h_i = h_start / 2^i, h_start the tableau's first step. The central rule's
         * error expansion has even powers of h only, so column j of the tableau removes the h^(2j) term, with r = 4^j
         * (Burden, p. 186, the general formula). The forward rule's has every power, so column j removes h^j, with
         * r = 2^j: Burden prints the first such column (p. 184), and the further columns follow by the same step. In
         * Burden's difference form
         *
         *     A[i][j] = A[i][j-1] + (A[i][j-1] - A[i-1][j-1]) / (r - 1),
         *
         * which is exact when the two parents are equal. Only the previous row is kept.
         *
         * What differs between the bases follows from S's table (the reach q, whether fn(x) is needed, the points
         * that must differ), except two choices: the factor r, and the floor of an entry. Centrally it is the floor
         * of the newest level, as chosen with the prototype; one-sided it is carried through the tableau
         * (propagated_floor()), since columns divided by 2^j - 1 amplify the newest level's rounding about 3.5 times
         * rather than 1.4: with the level's floor the prototype's forward f' was covered in 97.5% of the cases (worst
         * 8.9 times the estimate), with the propagated one in 99.4% (worst 2.6).
         *
         * The code is a state and one action (docs/deriv/PHASE10.2_API.md, The internal design): RiddersState holds
         * what changes from level to level, and advance() tries one level and updates the state, with
         * extrapolate_row(), scan_row(), end_tableau() and start_tableau() for its steps. After the refusal before fn
         * and the one evaluation of fn(x), ridders() builds the state and calls advance() until it returns a trusted
         * result or the budget is spent. The idea is that of the Elm architecture as Lager uses it
         * (https://sinusoid.es/lager/architecture.html), a model changed only by an update applied to an action,
         * written here by hand and updated in place; quadrature's Romberg method has the same form.
         *
         * @tparam S The base stencil, `Central<2>` or `Forward<1>`.
         * @tparam N The derivative order.
         * @tparam T The real type.
         * @tparam F The callable type.
         * @param fn The function.
         * @param x The point, finite.
         * @param h The initial step, > 0 and finite.
         * @return The best entry of a tableau with its error estimate, if it passes the trust test: every result
         *         has passed it. Otherwise a Failure, whose best is empty but for the last of these:
         *         - error::invalid_argument if h leaves no two consecutive levels (allows_two_levels()), which is
         *           before fn is called;
         *         - error::non_finite if fn(x) is not finite (where the table needs it), or no tableau reached two
         *           finite levels;
         *         - error::not_converged if a tableau gave a result and none passed the trust test before the levels
         *           ran out or met the resolution of x. best is the last untrusted result, the one from the smallest
         *           steps, with its error estimate. Where the levels end makes no difference: the same function
         *           would otherwise alternate between a result and a failure as the initial step halves.
         */
        template<typename S, int N, real T, typename F>
        constexpr std::expected<Estimate<T>, Failure<T>> ridders(F &fn, T const &x, T const &h)
        {
            // A failure without an estimate: every way out but an untrusted result.
            auto const failure = [](error reason) {
                return std::unexpected(Failure<T>{ .reason = reason, .best = std::nullopt });
            };
            constexpr auto table = detail::make_table<N>(S{});
            constexpr bool needs_f0 = std::ranges::find(table.nodes, 0) != table.nodes.end();
            // Before fn is first called: a step that leaves no two consecutive levels cannot give a tableau, whatever
            // fn returns, so it is refused as the caller's argument.
            if (!detail::allows_two_levels<S, N>(x, h)) return failure(error::invalid_argument);
            // fn(x) is part of every level where the table has node 0 (even N centrally, always forward): evaluated
            // once, and kept across restarts. If it is not finite, no step avoids it.
            T const f0 = needs_f0 ? static_cast<T>(std::invoke(fn, x)) : T(0);
            if (!math::isfinite(f0)) return failure(error::non_finite);

            RiddersState<T> s{ .previous = detail::filled<ridders_levels>(Level<T>{ .value = T(0), .floor = T(0) }),
                               .row = detail::filled<ridders_levels>(Level<T>{ .value = T(0), .floor = T(0) }),
                               .h = h };
            // Each pass spends one level of the budget (ridders_levels, 32) or, at the resolution of x, sets it to 0,
            // and nothing raises it: so the loop ends after at most 32 passes.
            while (s.budget > 0)
                if (std::optional<Estimate<T>> r = detail::advance<S, N>(fn, x, f0, s)) return *std::move(r);
            // No result passed the trust test. If a tableau gave one, the caller gets it with the failure, and decides.
            if (s.untrusted) return std::unexpected(Failure<T>{ .reason = error::not_converged, .best = s.untrusted });
            // Reached only after a level went non-finite: the steps allow two consecutive levels (the walk before fn),
            // so it was a value of fn or an overflow of the computation that took them away.
            return failure(error::non_finite);
        }

        /**
         * @brief fn(-t), for `BackwardRidders`: fn is called with the T const lvalue -t, as everywhere else.
         *
         * A struct with a pointer rather than a lambda that captures fn by reference: MSVC 19.51 rejects such a capture
         * of a function reference in constant evaluation ("a read of an uninitialized symbol"), where GCC and Clang
         * accept it.
         *
         * @tparam F The callable type, possibly a function type.
         * @tparam T The real type.
         */
        template<typename F, real T>
        struct Mirrored
        {
            /** @brief The function. */
            F *fn;

            /**
             * @brief fn at -t.
             * @param t The point.
             * @return fn(-t), converted to T.
             */
            constexpr T operator()(T const &t) const
            {
                T const point = -t;
                return static_cast<T>(std::invoke(*fn, point));
            }
        };

        /**
         * @brief The N-th derivative of fn at x by method M with step h, behind derivative_with_options, which has
         * checked that x is finite.
         *
         * @tparam M The method.
         * @tparam N The derivative order, 1 to 4.
         * @tparam T The real type.
         * @tparam F The callable type.
         * @param fn The function.
         * @param x The point, finite.
         * @param h The step.
         * @return The estimate, or the Failure that says why there is none.
         */
        template<typename M, int N, real T, typename F>
        constexpr std::expected<Estimate<T>, Failure<T>> derivative_with_step(F &fn, T const &x, T const &h)
        {
            // A stencil reports a reason alone: its Failure is built here, with no best. ridders() builds its own,
            // since it owns the best.
            auto const failure = [](error reason) { return Failure<T>{ .reason = reason, .best = std::nullopt }; };
            // The step is the caller's input, often computed: validated here, before fn is called, the same way in
            // debug and release builds and in constant expressions (comparisons only, so a NaN is no arithmetic).
            // The methods' own checks of their points assume that the step and the point are finite.
            if (!(h > T(0)) || !math::isfinite(h)) return std::unexpected(failure(error::invalid_argument));
            if constexpr (std::same_as<M, BackwardRidders>) {
                // ForwardRidders on fn(-t) at -x. Negation is exact and rounding symmetric, so fn receives exactly the
                // points x - k h, and the result is that of a backward base by construction; a Backward<1> table would
                // sum its terms from x - N h and round differently. The N-th derivative changes sign for odd N, in a
                // result and in the best of a failure alike: best is an estimate of the same derivative.
                Mirrored<F, T> mirrored{ .fn = std::addressof(fn) };
                auto const unmirrored = [](Estimate<T> e) {
                    if constexpr (N % 2 == 1) e.value = T(-e.value);
                    return e;
                };
                return detail::ridders<Forward<1>, N>(mirrored, T(-x), h)
                    .transform(unmirrored)
                    .transform_error([unmirrored](Failure<T> f) {
                        f.best = f.best.transform(unmirrored);
                        return f;
                    });
            } else if constexpr (detail::extrapolation<M>) {
                return detail::ridders<detail::base<M>, N>(fn, x, h);
            } else {
                return detail::stencil_derivative<M, N>(fn, x, h)
                    .transform([](T const &d) { return Estimate<T>{ .value = d, .abs_error = std::nullopt }; })
                    .transform_error(failure);
            }
        }
    } // namespace detail


    /**
     * @brief Returns the step that `derivative<M, N>(fn, x)` uses when you pass none.
     *
     * For a stencil of accuracy order P it is eps^(1/(P+N)) * max(|x|, 1); for `Ridders` it is the initial step,
     * max(|x|, 1) / 32 for f' and max(|x|, 1) / 4 for f'' to f'''', and for `ForwardRidders` and `BackwardRidders`
     * max(|x|, 1) / 32 for every order. For every x, `derivative<M, N>(fn, x)` and
     * `derivative<M, N>(fn, x, {.step = default_step<M, N>(x)})` give the same result, so you can repeat a rule at
     * twice or half the default step, or apply it by hand, without rebuilding the formula.
     *
     * @code
     * double const h = default_step<Central<2>>(x);                      // what derivative(fn, x) uses
     * auto const coarse = derivative<Central<2>>(fn, x, {.step = 2 * h}); // the same rule at twice the step
     * @endcode
     *
     * @tparam M The method: `Central<P>` (by default `Central<2>`), `Forward<P>`, `Backward<P>`, `Ridders`,
     *           `ForwardRidders` or `BackwardRidders`.
     * @tparam N The derivative order: 1 (the default) to 4, an integer or an `order`.
     * @tparam T The real type, deduced from @p x.
     * @param x The point at which the derivative is wanted.
     * @return The step: positive and finite for a finite x, and not finite otherwise, in which case derivative()
     *         returns error::invalid_argument with either step.
     * @since 2.0
     */
    template<typename M = Central<2>, auto N = 1, real T>
    requires detail::method<M> && detail::valid_order<N>
    [[nodiscard]] constexpr T default_step(T const &x)
    {
        constexpr int n = static_cast<int>(N);
        if constexpr (std::same_as<M, Ridders>) {
            constexpr int divisor = detail::ridders_divisors[static_cast<std::size_t>(n - 1)];
            return T(detail::scale(x) / T(divisor));
        } else if constexpr (detail::extrapolation<M>) {
            return T(detail::scale(x) / T(detail::one_sided_divisor));
        } else {
            constexpr int exponent = detail::make_table<n>(M{}).order + n;
            return detail::stencil_step<exponent>(x);
        }
    }


    namespace detail {
        /**
         * @brief The N-th derivative of fn at x by method M, with the options' step or the method's default: the one
         * body behind the public overloads and derivative_of's callable.
         *
         * @tparam M The method.
         * @tparam N The derivative order, 1 to 4.
         * @tparam T The real type.
         * @tparam F The callable type.
         * @param fn The function.
         * @param x The point.
         * @param options The options: an empty step is default_step<M, N>(x).
         * @return The estimate, or the Failure that says why there is none.
         */
        template<typename M, int N, real T, typename F>
        constexpr std::expected<Estimate<T>, Failure<T>>
            derivative_with_options(F &fn, T const &x, Options<T> const &options)
        {
            // The point is the caller's input, often computed: validated here, before fn is called, as the step is in
            // derivative_with_step. It is checked first, so that a non-finite x is an error value in constant
            // expressions too: its default step would be NaN or infinite, and Clang rejects arithmetic that produces
            // a NaN at compile time.
            if (!math::isfinite(x))
                return std::unexpected(Failure<T>{ .reason = error::invalid_argument, .best = std::nullopt });
            if (options.step) return detail::derivative_with_step<M, N>(fn, x, *options.step);
            // The public default_step, so that derivative(fn, x) and derivative(fn, x, {.step = default_step(x)})
            // agree.
            return detail::derivative_with_step<M, N>(fn, x, nxx::deriv::default_step<M, N>(x));
        }
    } // namespace detail


    /**
     * @brief Estimates the @p N-th derivative of @p fn at @p x by the method @p M.
     *
     * fn is called only at finite points, and the one-sided methods never call it on the other side of x. The step h
     * is the method's default, default_step<M, N>(x), unless you give one in the options. For a stencil of order P the
     * default is eps^(1/(P+N)) * max(|x|, 1), which balances truncation against rounding when fn varies on the scale
     * max(|x|, 1); give a step when fn varies faster, or when the derivative is much smaller than the error that step
     * gives. The sensitivity grows with N: for f'''', misjudging fn's scale by a factor 2 costs up to 16 in error. The
     * extrapolation methods adapt their initial step. The default steps differ between methods and orders, so generic
     * code that varies N should leave the step empty rather than give one h for every order.
     *
     * @code
     * auto const d1 = derivative(fn, x);                                         // f' by Central<2>, its default step
     * auto const d3 = derivative<Central<2>, order::third>(fn, x, {.step = h}); // f''' on x +- h, x +- 2h: O(h^2)
     * auto const d4 = derivative<Backward<2>, 4>(fn, x, {.step = h});           // f'''' on x - 5h ... x
     * @endcode
     *
     * @tparam M The method: `Central<P>` (by default `Central<2>`), `Forward<P>`, `Backward<P>`, `Ridders`,
     *           `ForwardRidders` or `BackwardRidders`.
     * @tparam N The derivative order: 1 (the default) to 4, an integer or an `order`.
     * @tparam T The real type, deduced from @p x.
     * @tparam F A callable taking T const & and returning T (for a class type T, T itself or a built-in arithmetic
     *           type, not an expression template; for a built-in T, anything convertible to T).
     * @param fn The function to differentiate.
     * @param x The point at which you want the derivative.
     * @param options What you tell derivative() beyond fn and x: `{.step = h}` gives the step of a stencil, or the
     *                initial step of an extrapolation method. The step converts to T, so a double step works for a
     *                multiprecision T; for a float x give a float step (`{.step = 1e-3f}`), since a double one would
     *                narrow, which MSVC reports. A stencil needs a step well above ulp(x); see Errors.
     * @return The estimate of the derivative, with an error estimate for the extrapolation methods, or a Failure
     *         that says why there is none.
     *
     * @par Preconditions
     * - You must pass an fn that is smooth on the points the method samples; otherwise a kink or a jump among them
     *   gives a wrong value, and no error tells you so. A kink at x itself is not detected even by Ridders'
     *   estimate: a central rule returns the mean of the two one-sided slopes there, and `Ridders` converges to it,
     *   while `ForwardRidders` and `BackwardRidders` return the one-sided derivatives.
     *
     * @par Errors
     * The Failure's reason is one of these. Its best is empty, except for error::not_converged.
     * - error::invalid_argument if x is not finite, or h is not positive and finite. fn is not called.
     * - error::invalid_argument if h is below the resolution of x: for the two-node rules of f' (`Central<2>`,
     *   `Forward<1>`, `Backward<1>`) when their two points coincide, for every other stencil when x + h or x - h
     *   rounds to x or two neighbouring points round to the same value. fn is not called: give a larger step.
     * - error::invalid_argument if h is too large for x: h above max / 2q, or |x| above max - q h, with max the
     *   largest value of T and q the rule's reach: twice the largest |k| of its points x + k h, or the denominator
     *   of its weights if that is larger (2 for `Central<2>` and f'). The check is symmetric in x and also bounds the
     *   divisor, so it can refuse a call whose points are all finite. The one-sided methods cannot start at the far
     *   end of their own direction: `Forward<P>` and `ForwardRidders` at -max, `Backward<P>` and `BackwardRidders`
     *   at max, whatever the step. fn is not called.
     * - error::invalid_argument if the initial step of an extrapolation method leaves it fewer than two consecutive
     *   levels: of the steps it would try, h, h / 2, ..., up to its budget of levels, fewer than two in a row are
     *   neither too large for x nor below the resolution of x (as above). fn is not called.
     * - error::non_finite if fn returns an infinite or NaN value at a point the method needs, and, for an
     *   extrapolation method, no smaller step avoids it: if fn is undefined on one side of x, use a one-sided method
     *   (`Forward<P>`, `Backward<P>`, `ForwardRidders` or `BackwardRidders`).
     * - error::non_finite if a difference, term, sum or quotient of the rule would overflow.
     * - error::not_converged if an extrapolation method ran out of levels, or reached the resolution of x, before
     *   it had a result it trusts: fn varies on a scale below the steps it could try, as at a jump or close to a
     *   singularity. Failure::best then holds the last result it reached, whose abs_error is at least |value| / 4
     *   as computed in T (rounded, so in a decimal type it may fall short of the exact quarter by an ulp). A stencil
     *   never returns it.
     *
     * @par Complexity
     * A stencil calls fn once per node (see the method). `Ridders` calls it at most 64 to 129 times, and the one-sided
     * extrapolations at most 33 to 129 times; their Complexity gives the typical counts. The order of the calls,
     * and their number within these bounds, are unspecified.
     *
     * @par Accuracy
     * As stated for the method M.
     *
     * @par Constant evaluation
     * A failure is an error value in constant expressions too, except an overflow of a final quotient, which GCC
     * rejects at compile time.
     *
     * @since 2.0
     */
    // The options are a non-deduced context (type_identity_t), so T comes from x alone and a braced double step
    // converts to a multiprecision T instead of making deduction fail. The trait is around the whole of Options<T>,
    // here and on the twin: the same type as Options<std::type_identity_t<T>>, which MSVC cl 19.52 does not order
    // against the twin when the options are given (C2668, an ambiguous call, for float above f'). N is auto, because
    // the scoped order does not convert to int.
    template<typename M = Central<2>, auto N = 1, real T, typename F>
    requires detail::method<M> && detail::valid_order<N> && nxx::detail::callable<F, T>
             && detail::exact_weights<M, N, T>
    [[nodiscard("holds the derivative or why there is none: check it")]]
    constexpr std::expected<Estimate<T>, Failure<T>>
        derivative(F &&fn, T const &x, std::type_identity_t<Options<T>> const &options = {})
    {
        // Qualified, so that argument-dependent lookup cannot pick a function from the namespace of T or F.
        return detail::derivative_with_options<M, static_cast<int>(N)>(fn, x, options);
    }

    /**
     * @brief Estimates a derivative above the first in a coarse type such as float, and warns that the result has few
     * correct digits.
     *
     * The same result as the general overload, which it replaces by its additional constraint for N >= 2 and a type
     * whose epsilon is above 1e-7. The warning is a deprecation warning reported at your line, so a pragma there
     * silences it (`-Wdeprecated-declarations`, C4996 on MSVC); defining NUMERIXX_NO_PRECISION_WARNING turns it off
     * everywhere. The overload is not deprecated: the attribute is only the means of the warning.
     *
     * @tparam M The method, as for the general overload.
     * @tparam N The derivative order, 2 to 4.
     * @tparam T The real type: one with an epsilon above 1e-7.
     * @tparam F The callable, as for the general overload.
     * @param fn The function to differentiate.
     * @param x The point at which you want the derivative.
     * @param options The options, as for the general overload.
     * @return As for the general overload.
     *
     * @par Accuracy
     * Few correct digits, whatever the method. Measured median relative errors in float, over nine functions at 300
     * points each: f'' 4e-4 with `Central<2>` and 1e-5 with `Ridders`; f''' 5e-3 and 1e-4; f'''' 2e-2 and 1e-3.
     *
     * @since 2.0
     */
    template<typename M = Central<2>, auto N = 1, real T, typename F>
    requires detail::method<M> && detail::valid_order<N> && nxx::detail::callable<F, T>
             && detail::exact_weights<M, N, T> && detail::noisy<N, T>
    [[deprecated(
        "derivatives above the first in a type with 7 or fewer significant digits keep few correct digits: "
        "use double, or silence this warning at the call or with NUMERIXX_NO_PRECISION_WARNING")]]
    [[nodiscard("holds the derivative or why there is none: check it")]]
    constexpr std::expected<Estimate<T>, Failure<T>>
        derivative(F &&fn, T const &x, std::type_identity_t<Options<T>> const &options = {})
    { return detail::derivative_with_options<M, static_cast<int>(N)>(fn, x, options); }


    namespace detail {
        /**
         * @brief The callable that derivative_of() returns: a copy of fn and of the options, with the method, called
         * as derivative<M, N>.
         *
         * The call operator has an explicit object parameter, so fn is called with the callable's own constness, as
         * the result of std::bind_front calls its target: a `mutable` fn can be called through a non-const callable,
         * not through a const one. Its constraint states derivative()'s conditions directly rather than naming
         * derivative(), whose overload resolution would select the deprecated twin for a coarse type above f'; for
         * the same reason its body calls derivative_with_options, never the public overloads.
         *
         * @tparam M The method.
         * @tparam N The derivative order, 1 to 4.
         * @tparam G The stored callable: fn decayed.
         * @tparam S The real type the options' step is stored in.
         */
        template<typename M, int N, typename G, real S>
        struct DerivativeOf
        {
            /** @brief The function, a copy (or a std::reference_wrapper of it). */
            G fn;

            /** @brief The options, a copy: the step, held in S, or none. */
            Options<S> options;

            /**
             * @brief Direct-initialises fn, so that an explicit copy or move constructor of G is used, as
             * derivative_of's constraint (std::constructible_from) promises; an aggregate's member would be
             * copy-initialised.
             * @tparam H The argument's type.
             * @param f The function.
             * @param o The options.
             */
            template<typename H>
            constexpr DerivativeOf(std::in_place_t /*tag*/, H &&f, Options<S> const &o)
                : fn(std::forward<H>(f)),
                  options(o)
            {}

            /**
             * @brief derivative<M, N>(fn, x, {.step = T(h)}) for the stored step h, or with the default step where
             * none is stored.
             *
             * The stored type must convert to T implicitly, as the step of derivative(fn, x, {.step = s}) must: a
             * stored multiprecision step is not callable at a double x.
             *
             * @tparam Self The callable's own type, with its constness and value category.
             * @tparam T The real type, deduced from @p x.
             * @param self The callable.
             * @param x The point.
             * @return The estimate of the derivative, or the Failure that says why there is none.
             */
            template<typename Self, real T>
            requires nxx::detail::callable<decltype((std::declval<std::remove_reference_t<Self> &>().fn)), T>
                     && detail::exact_weights<M, N, T> && std::convertible_to<S const &, T>
            [[nodiscard("holds the derivative or why there is none: check it")]]
            constexpr std::expected<Estimate<T>, Failure<T>> operator()(this Self &&self, T const &x)
            {
                // The step is converted explicitly, an empty one staying empty. The constraint has ensured that the
                // conversion is one the caller could write implicitly; the explicit form keeps a narrowing one (the
                // long double of a braced step at a float x) from warning inside this header, where the caller could
                // not silence it.
                Options<T> const converted{ .step = self.options.step.transform([](S const &h) { return T(h); }) };
                return detail::derivative_with_options<M, N>(self.fn, x, converted);
            }
        };
    } // namespace detail


    /**
     * @brief Returns the derivative of @p fn as a callable d, where d(x) is `derivative<M, N>(fn, x)` with the step
     * of @p options, or with the default step where they hold none.
     *
     * For an algorithm that takes a derivative as a callable, such as Newton's method in nxx::roots:
     * `solve<Newton>(fn, derivative_of(fn), x0)`. d(x) is valid for every real T for which `derivative<M, N>(fn, x)`
     * is and to which the stored step type S converts implicitly, and gives the same result, bit for bit, including
     * Ridders' error estimate.
     *
     * The callable holds a copy of fn, decayed (a free function becomes a pointer, a lambda is copied or moved), so it
     * stays valid when fn's scope ends. A large fn, such as one holding a table, is copied too: pass `std::ref(fn)` to
     * share it. A stateful fn (a `mutable` lambda, a cache) is copied, so its state diverges from the original's;
     * `std::ref(fn)` shares it. A copy of a `mutable` fn can be called through a non-const callable
     * (`auto d = derivative_of(g)`), not through a const one. `derivative_of(std::move(fn))` moves from fn. The
     * callable holds a copy of the options too.
     *
     * For a step other than the default, give it in the options. `Options<T>{.step = h}` is the general spelling: it
     * works for every type, built-in and multiprecision, and stores the step in T. The braced `{.step = h}` is the
     * shorthand for a step of a built-in type, stored as long double; a braced multiprecision step does not compile,
     * so name its type. d(x), for x of type T, is then `derivative<M, N>(fn, x, {.step = T(h)})`, bit for bit, and
     * it compiles where the stored type converts to T implicitly: a multiprecision step cannot serve a double x.
     * Without options the stored type is long double too, so for a T that a long double does not convert to
     * implicitly, name the type even with no step: `derivative_of(fn, Options<T>{})`.
     *
     * Unlike a direct call of derivative(), a call of the callable does not warn for a derivative above the first in
     * a coarse type such as float, where it keeps few correct digits: the type is known only where an algorithm calls
     * it, inside a header, where you could not silence the warning at your line.
     *
     * @code
     * auto const d = nxx::deriv::derivative_of(fn); // f' by Central<2>
     * auto const d2 = nxx::deriv::derivative_of<nxx::deriv::Ridders, nxx::deriv::order::second>(fn); // f'' by Ridders
     * auto const dh = nxx::deriv::derivative_of(fn, {.step = 1e-3}); // f' by Central<2> with the step 1e-3
     * if (auto const r = d(1.0)) use(r->value);
     * @endcode
     *
     * @tparam M The method: `Central<P>` (by default `Central<2>`), `Forward<P>`, `Backward<P>`, `Ridders`,
     *           `ForwardRidders` or `BackwardRidders`.
     * @tparam N The derivative order: 1 (the default) to 4, an integer or an `order`.
     * @tparam F The callable type; its decayed type must be constructible from it.
     * @tparam S The real type the step is stored in: the argument of an `Options<S>` you pass, and long double for
     *           a braced list or none.
     * @param fn The function to differentiate.
     * @param options The options, copied: `{.step = h}` gives the step of a stencil, or the initial step of an
     *                extrapolation method; with none, each call uses default_step<M, N>(x).
     * @return The callable, of an unspecified type.
     *
     * @par Preconditions
     * - If you pass `std::ref(fn)`, you must keep fn alive while you use the callable; otherwise the behaviour is
     *   undefined.
     *
     * @since 2.0
     */
    template<typename M = Central<2>, auto N = 1, typename F, real S = long double>
    requires detail::method<M> && detail::valid_order<N> && std::constructible_from<std::decay_t<F>, F>
    [[nodiscard]] constexpr auto derivative_of(F &&fn, Options<S> const &options = {})
    {
        return detail::DerivativeOf<M, static_cast<int>(N), std::decay_t<F>, S>{ std::in_place, std::forward<F>(fn),
                                                                                 options };
    }
} // namespace nxx::deriv

/**
 * @brief The formatter of nxx::deriv::error, which writes the name of its enumerator, such as `non_finite`, with
 * the format specification of a string.
 *
 * @code
 * if (!d) std::println("no estimate: {}", d.error().reason);   // no estimate: non_finite
 * @endcode
 *
 * @since 2.0
 */
template<>
struct std::formatter<nxx::deriv::error> : formatter<string_view>
{
    /**
     * @brief Writes the name of @p e.
     *
     * @tparam FormatContext The format context.
     * @param e The error to format.
     * @param ctx The format context, which receives the name.
     * @return The end of the output.
     * @since 2.0
     */
    template<typename FormatContext>
    auto format(nxx::deriv::error e, FormatContext &ctx) const
    { return formatter<string_view>::format(nxx::deriv::detail::name(e), ctx); }
};

/**
 * @brief The formatter of nxx::deriv::Failure, which writes the name of its reason, such as `non_finite`, with the
 * format specification of a string.
 *
 * The best estimate is not written: that would need a formatter for T, which Boost.Multiprecision's types do not
 * have. Format `f.best->value` yourself where T has one.
 *
 * @code
 * if (!d) std::println("no estimate: {}", d.error());   // no estimate: non_finite
 * @endcode
 *
 * @tparam T The real type.
 * @since 2.0
 */
template<nxx::real T>
// NOLINTNEXTLINE(bugprone-std-namespace-modification): specialising std::formatter is allowed
struct std::formatter<nxx::deriv::Failure<T>> : formatter<string_view>
{
    /**
     * @brief Writes the name of the reason of @p f.
     *
     * @tparam FormatContext The format context.
     * @param f The failure to format.
     * @param ctx The format context, which receives the name.
     * @return The end of the output.
     * @since 2.0
     */
    template<typename FormatContext>
    auto format(nxx::deriv::Failure<T> const &f, FormatContext &ctx) const
    { return formatter<string_view>::format(nxx::deriv::detail::name(f.reason), ctx); }
};
