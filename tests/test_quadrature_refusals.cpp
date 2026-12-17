// What integrate() refuses before fn is called, and the clamp that is not a refusal (Phase 10.1, Step 1,
// docs/PHASE10.1_API.md, Behaviour A and D-09), for the three methods with an estimate in six real types: float,
// double, long double, cpp_bin_float_50 with and without expression templates, and cpp_dec_float_50. Apart from
// test_quadrature_kronrod.cpp, whose edge template holds the same cases in double, with the forms that take an
// observer: eighteen more instantiations of the methods there pass the size MinGW's assembler allows an object file.
//
// The reference of a refusal is the rule, with a counted fn that proves fn was not called (quadrature_check.hpp).
// The reference of the clamp's case is a closed form.

#include "quadrature_check.hpp"

#include <doctest/doctest.h>

using namespace quadrature_check;

namespace {

    using gk15 = qd::GaussKronrod<15>;
    using tanh_sinh = qd::TanhSinh;

    // A tolerance beyond the useful range is clamped, not refused (D-09): rel_tol = 2 is taken as 1, so it gives
    // exactly the result of rel_tol = 1. The case is x^2 on [0, 3], whose integral is 9 (a closed form); the result
    // is checked against it within its own abs_error, the honesty check. It holds because each method integrates a
    // polynomial of degree 2 to rounding, which its floor covers: Romberg from its first extrapolation (Simpson's
    // rule), the K15 rule exactly, and TanhSinh to far below the difference of its last two levels, which its
    // estimate holds.
    template<typename M, typename T>
    void check_clamp()
    {
        // The fn of check_refusals, so that both share one instantiation of the method; its count is not read.
        int calls = 0;
        CountedSquare<T> const fn{ &calls };
        auto const clamped = qd::integrate<M>(fn, T(0), T(3), { .rel_tol = T(2) });
        auto const one = qd::integrate<M>(fn, T(0), T(3), { .rel_tol = T(1) });
        REQUIRE(one.has_value());
        CHECK(clamped == one);
        CHECK(error_of(one->value, "9") <= one->abs_error);
    }

} // namespace

TEST_CASE_TEMPLATE("quadrature: estimating methods: refusals and the clamp in six types", T, float, double,
    long double, bin50, bin50_et, dec50)
{
    SUBCASE("Romberg")
    {
        check_refusals<qd::Romberg, T>();
        check_clamp<qd::Romberg, T>();
    }
    SUBCASE("GaussKronrod<15>")
    {
        check_refusals<gk15, T>();
        check_clamp<gk15, T>();
    }
    SUBCASE("TanhSinh")
    {
        check_refusals<tanh_sinh, T>();
        check_clamp<tanh_sinh, T>();
    }
}
