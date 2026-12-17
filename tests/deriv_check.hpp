// What the nxx::deriv tests share: the forms a failure is compared in, an fn that a constant expression cannot call,
// and the refusals of an argument, which the tests of every method run in the real types.
//
// The reference of a refusal is the rule of docs/PHASE10.1_API.md (Behaviour A): what is refused before fn is called
// is invalid_argument, with an empty best. That fn was not called is shown at run time by an fn that counts its calls,
// and in a static_assert by uncallable.

#pragma once

#include <numerixx/deriv.hpp>

#include <concepts>
#include <cstdlib>
#include <expected>
#include <limits>
#include <optional>
#include <type_traits>

namespace deriv_check {

    namespace dv = nxx::deriv;

    // True when r failed with this reason and an empty best: what every failure holds but not_converged, whose best
    // is the estimate that was reached.
    template<typename T>
    constexpr bool failed(std::expected<dv::Estimate<T>, dv::Failure<T>> const &r, dv::error why)
    { return !r && r.error() == dv::Failure<T>{ .reason = why, .best = std::nullopt }; }

    // A refusal: invalid_argument, with an empty best.
    template<typename T>
    constexpr bool refused(std::expected<dv::Estimate<T>, dv::Failure<T>> const &r)
    { return deriv_check::failed(r, dv::error::invalid_argument); }

    // An untrusted result of an extrapolation method (docs/PHASE10.1_API.md, Behaviour B): not_converged, with the
    // estimate that was reached in best and its error estimate present. The cases compare what best holds.
    template<typename T>
    constexpr bool unconverged(std::expected<dv::Estimate<T>, dv::Failure<T>> const &r)
    {
        return !r && r.error().reason == dv::error::not_converged && r.error().best.has_value()
               && r.error().best->abs_error.has_value();
    }

    // fn(x) = x, counting its calls. Without a counter a constant expression cannot call it, since std::abort is not
    // constexpr: a static_assert on a call of derivative() with uncallable compiles only if fn is not called. It is
    // how the constant-expression twin of a refusal proves "before fn is called", where the run-time case counts the
    // calls.
    template<typename T>
    struct CountedIdentity
    {
        int *calls = nullptr;
        constexpr T operator()(T const &x) const
        {
            if (calls == nullptr) std::abort();
            ++*calls;
            return x;
        }
    };
    template<typename T>
    constexpr CountedIdentity<T> uncallable{};

    // Whether a call at the largest value of T, or its negative, can be evaluated where it stands: false only for
    // float in a constant expression under MSVC cl. There cl forms a float sum in double and calls a result beyond
    // the largest float an overflow (C4056, then C2131), though the float sum rounds to the largest float, as it does
    // at run time under cl and in a constant expression under the other compilers. Measured with cl 19.52: FLT_MAX +
    // 2^75, which a double holds exactly, is rejected, and FLT_MAX + 2^74, which rounds to FLT_MAX in double, is not
    // (docs/deriv/design.md). Such a point is formed for x at the largest float once the step is small enough to
    // pass the overflow check. So under cl the constant-expression twins leave those calls to their run-time cases.
    template<typename T>
    constexpr bool evaluates_at_largest()
    {
#if defined(_MSC_VER) && !defined(__clang__)
        return !(std::is_constant_evaluated() && std::same_as<T, float>);
#else
        return true;
#endif
    }

    // What every method refuses, for the method M and the derivative order N in the type T: x that is not finite,
    // with the default step and with a step, and a step that is zero (of either sign), negative, NaN or infinite.
    // Not for float above f' (N >= 2): that call selects the overload that warns, and a template cannot silence it
    // (silence.hpp), so those cases are spelled out where they are tested.
    template<typename M, int N, typename T, typename F>
    constexpr bool refuses_point_and_step(F const &fn)
    {
        T const nan = std::numeric_limits<T>::quiet_NaN();
        T const inf = std::numeric_limits<T>::infinity();
        T const quarter = T(T(1) / T(4));
        auto const at = [&fn, &quarter](T const &x) {
            return deriv_check::refused(dv::derivative<M, N>(fn, x))
                   && deriv_check::refused(dv::derivative<M, N>(fn, x, { .step = quarter }));
        };
        auto const with = [&fn](T const &h) {
            return deriv_check::refused(dv::derivative<M, N>(fn, T(1), { .step = h }));
        };
        return at(nan) && at(inf) && at(T(-inf)) && with(T(0)) && with(T(-T(0))) && with(T(-quarter)) && with(nan)
               && with(inf) && with(T(-inf));
    }

    // What a stencil M refuses beyond that, for the order N in the type T: a step too large for x (h above max / 2q,
    // or |x| above max - q h), and a step below the resolution of x.
    // - x = 0 with h = max: h is above max / 2q for every rule (q >= 2), so no point is formed.
    // - x = max with h = max / 64: either h is above max / 2q, or q h is at most max / 2 and x exceeds max - q h.
    // - x = 1 with h = min, the smallest positive normal number: 1 + h and 1 - h round to 1 in every type, far below
    //   the threshold, so the outcome does not depend on a decimal type's guard digits.
    template<typename M, int N, typename T, typename F>
    constexpr bool stencil_refuses_step(F const &fn)
    {
        T const largest = (std::numeric_limits<T>::max)();
        T const smallest = (std::numeric_limits<T>::min)();
        return deriv_check::refused(dv::derivative<M, N>(fn, T(0), { .step = largest }))
               && deriv_check::refused(dv::derivative<M, N>(fn, largest, { .step = T(largest / T(64)) }))
               && deriv_check::refused(dv::derivative<M, N>(fn, T(-largest), { .step = T(largest / T(64)) }))
               && deriv_check::refused(dv::derivative<M, N>(fn, T(1), { .step = smallest }));
    }

    // Two neighbouring points of a stencil coincide, where x + h and x - h still differ from x. For a binary type
    // only, where the rounding is known exactly: with h = 5/8 eps, 1 + h rounds up to 1 + eps and 1 + 2h = 1 + 5/4 eps
    // rounds down to it, while 1 - h = 1 - 5/4 (eps / 2) rounds to 1 - eps / 2; mirrored at -1. Pass x = 1 for a
    // stencil with the nodes 1 and 2, and x = -1 for one with the nodes -2 and -1.
    template<typename M, int N, typename T, typename F>
    constexpr bool stencil_refuses_coinciding_points(F const &fn, int x)
    {
        T const h = T(T(5) * std::numeric_limits<T>::epsilon() / T(8));
        return deriv_check::refused(dv::derivative<M, N>(fn, T(x), { .step = h }));
    }

    // What an extrapolation method M refuses, for the order N in the type T, because the step leaves it no two
    // consecutive levels (docs/PHASE10.1_API.md, Behaviour B). Each is refused before fn is called.
    // - x = 1 and x = -1 with h = min, the smallest positive normal number: the first step is already below the
    //   resolution of x, in every type and far from the threshold (2.2e-308 in double, as far below it as the 1e-300
    //   of the cases that spell the step out).
    // - x = max and x = -max with the default step, and x = max with h = max / 64: a step either fails the check
    //   h <= max / 2q and |x| <= max - q h, or it is so small against max that max - q h rounds to max, and then
    //   x + h and x - h round to x and the points coincide. So no step passes. The check is symmetric in x, so this
    //   holds for the one-sided methods too, although the forward points from -max and the backward points from max
    //   never near the largest value.
    template<typename M, int N, typename T, typename F>
    constexpr bool extrapolation_refuses_step(F const &fn)
    {
        T const largest = (std::numeric_limits<T>::max)();
        T const smallest = (std::numeric_limits<T>::min)();
        return deriv_check::refused(dv::derivative<M, N>(fn, T(1), { .step = smallest }))
               && deriv_check::refused(dv::derivative<M, N>(fn, T(-1), { .step = smallest }))
               && (!deriv_check::evaluates_at_largest<T>()
                   || (deriv_check::refused(dv::derivative<M, N>(fn, largest))
                       && deriv_check::refused(dv::derivative<M, N>(fn, T(-largest)))
                       && deriv_check::refused(dv::derivative<M, N>(fn, largest, { .step = T(largest / T(64)) }))));
    }

    // The boundary of that refusal, in a binary built-in type, where the rounding is known exactly (IEEE, ties to
    // even). At x = 1 with h = eps the first step passes: the points 1 + k eps of a level differ, for every base and
    // order. The second step, eps / 2, does not: 1 + eps / 2 is a tie and rounds to 1. One passing step is not two
    // consecutive levels, so the step is refused. Pass x = -1 for BackwardRidders, whose points are -1 - k h.
    template<typename M, int N, typename T, typename F>
    constexpr bool extrapolation_refuses_at_boundary(F const &fn, int x)
    { return deriv_check::refused(dv::derivative<M, N>(fn, T(x), { .step = std::numeric_limits<T>::epsilon() })); }

} // namespace deriv_check
