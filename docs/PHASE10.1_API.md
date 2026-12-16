# Phase 10.1 API proposal: API conformance with the C++ design guide

Status: draft 1, 2026-12-16. Not yet reviewed (numerics, simplicity, usage) and not approved: nothing under `include/`
changes before the user approves this document. Line numbers are those of the headers at commit 6210a6d; the phase's
plans were written against 658b842, and the Doxygen pass and the static-analysis cleanup have moved every line since.

It builds on:
- **`.planning/reports/DERIV-DESIGN-GUIDE-REVIEW.md`**, findings 1 (the positional step), 2 (Ridders' untrusted result
  returned as a success), 3 (`[[nodiscard]]` without a reason), 4 (`root_epsilon`'s `static_assert`), 13 (the axioms
  behind `nxx::real`) and 15 (1.x and 2 both define `nxx::deriv`).
- **`10.1-CONTEXT.md`** in the phase directory: the user's decisions D-01 to D-20. They are locked. This document
  specifies them and cites each where it is implemented; where writing it showed that two of them meet, the case is a
  question for the user (Q3, Q12), not a change.
- **`.planning/decisions/2026-12-13.md`**: D9 (no throw, no catch; a bad argument returns `std::expected`) and D10
  (dependencies; none is added here).
- **`docs/quadrature/PHASE1_API.md`** (approved, implemented): `nxx::quadrature::Failure<T>` and its formatter, the form
  D-01 to D-05 extend to `deriv` and `roots`.

One document for the three modules, at `docs/PHASE10.1_API.md` (Q1): the phase applies one rule to three modules that
must stay alike (D-05, D-07), one review round then sees all three, and the steps cross modules. Each module's
`design.md` records its own decisions with a pointer here.

## Summary

```cpp
#include <numerixx/deriv.hpp>
#include <numerixx/quadrature.hpp>
#include <numerixx/roots.hpp>
namespace dv = nxx::deriv;
namespace rt = nxx::roots;
namespace qd = nxx::quadrature;
double const inf = std::numeric_limits<double>::infinity();
auto const fn = [](double x) { return std::exp(x) - 2.0; };

// deriv: the step is an option; a failure has a reason and, for not_converged, the estimate that was reached.
auto const d = dv::derivative<dv::Ridders>(fn, 1.0, {.step = 0.1});
auto const d2 = dv::derivative_of<dv::Ridders, 2>(fn, {.step = 0.1}); // d2(x): the second derivative at x
if (!d && d.error().reason == dv::error::not_converged && d.error().best) use(d.error().best->value);
// dv::derivative(fn, 1e-5, 1.0); // does not compile any more: was "at 1e-5 with the step 1"

// roots: the same form, and search() composes with solve().
auto const r = rt::solve<rt::Brent>(fn, rt::Bracket{0.0, inf});
assert(!r && r.error().reason == rt::error::invalid_argument && !r.error().best);
auto const s = rt::search(fn, 1.0).and_then([&](rt::Bracket<double> const &b) { return rt::solve<rt::Brent>(fn, b); });

// quadrature: a bad argument has its own entry.
auto const q = qd::integrate(fn, 0.0, 1.0, {.rel_tol = -1e-8});
assert(!q && q.error().reason == qd::error::invalid_argument && !q.error().best);
```

- **A failure type per module** (D-01 to D-05): `derivative`, every `solve` and `search` return
  `std::expected<R, Failure<T>>` with the module's own `Failure<T>{reason, best}`, as `integrate` does.
- **Ridders' untrusted result is `not_converged`** with the estimate in `best` (D-01, D-02).
- **roots' `best`** is the last checked bracket's point with a true bound (D-04); roots never reads the error of a
  derivative callable (D-06).
- **`invalid_argument`** in the three enumerations (D-07): whatever is refused before fn is first called (D-08).
  `non_finite` then means that the computation went non-finite. The documented clamps of the tolerances stay (D-09).
- **`nxx::deriv::Options<T>`** with one member, `step` (D-10, D-11), taken as the third argument (D-12); the positional
  step is removed (D-13); `derivative_of(fn, options)` (D-14).
- **No inline namespace**; a statement that 1.x and 2 must not meet in one program (D-15, D-16).
- **`[[nodiscard("...")]]`** with a reason on everything that returns `std::expected` (D-17); `requires (N >= 2)` on
  `root_epsilon` (D-18); the axioms beside `nxx::real` (D-19).

## Public API

The rule for the three enumerations' documentation (D-07, D-08): `invalid_argument`, what you passed; `non_finite`,
what the computation produced; `not_converged`, the method ran out before its estimate could be trusted. New entries
are appended, so the first entry, which `error reason{}` holds, stays `non_finite`; no numeric value is promised.

### math.hpp

```cpp
template<int N, real T>
    requires (N >= 2)                    // D-18: replaces static_assert(N >= 2), line 212
constexpr T root_epsilon();
```

The text added to the comment of `nxx::real` (D-19; the concept cannot check it, so it is documented and tested):

> Beyond the syntax, the algorithms assume this arithmetic of T, short of overflow and underflow:
> - Multiplying and dividing by `radix` are exact: only the exponent changes. The overflow checks of `nxx::deriv`
>   (is a + b within max, is q b within max) and `root_epsilon` rely on it.
> - Negation is exact, and rounding is symmetric: the result of an operation on negated operands is the negated
>   result. `BackwardRidders` differentiates fn(-t) on it.
> - A difference x - y with y / 2 <= x <= 2 y is exact (Sterbenz's lemma). The differences of `nxx::deriv` divide by
>   the distance between the points that were formed, and the distance bounds of `nxx::roots` rely on it.
>
> The built-in types hold these (IEEE 754), and the tests check them for the Boost.Multiprecision types the library
> is tested with. A type that breaks one still compiles; its results lose the documented bounds.

Comments:
- `root_epsilon<1, double>()` stops naming the function at the call ("constraints not satisfied") in place of a
  message-less assertion inside it; a call with N >= 2 is unchanged bit for bit.
- The three axioms are D-19's. Where they are used: `sum_fits` (deriv.hpp:732), `product_fits` (820), `root_epsilon`
  (math.hpp:215), the mirrored call (deriv.hpp:1684), the actual-step differences (deriv.hpp:1024), roots' distance
  bounds (roots.hpp:613, 671, 752). The citations are Q10.

### quadrature.hpp

```cpp
enum class error {
    /**
     * The computation produced a number that is not finite, so no estimate could be formed: a value of fn where the
     * method cannot step around one, or a sum that overflowed. A different tolerance does not help: the interval,
     * the method or the way fn is written must change. Each method says where it steps around such a value.
     */
    non_finite,
    /** (unchanged) The method ran out of work before its error estimate met the request. ... */
    not_converged,
    /**
     * An argument was refused before fn was called: an end that is NaN, an infinite end given to a method that
     * takes none, or a tolerance that is negative or not finite. Failure::best is empty. Correct the call.
     */
    invalid_argument
};
```

Comments:
- `Failure<T>`, both formatters and `detail::name(error)` exist (lines 131, 291); `name` gains the entry, and its
  switch has no default, so a forgotten entry is a compiler warning (D-05).
- The fixed rules keep `std::expected<T, error>` (Q8): they have no estimate, so a `best` would always be empty.
- `integrate`'s Errors paragraphs and each method's are reworded by the rule above.

### roots.hpp

```cpp
enum class error {
    /**
     * The computation produced a number that is not finite: fn returned an infinite or NaN value at an end of the
     * bracket, at the guess or at a point the method tried, or a step of the method was not finite. Keep the start
     * inside fn's domain; from a guess, try a bracket.
     */
    non_finite,
    /** (unchanged) No sign change to start from ... */
    no_sign_change,
    /** (unchanged) The method cannot go on, and has no root ... */
    not_converged,
    /** (unchanged) A method of your own broke the contract ... */
    invalid_step,
    /**
     * An argument was refused before fn was called: an end of the bracket, the guess or search()'s start that is
     * not finite, or a tolerance that is negative or not finite. Failure::best is empty. Correct the call.
     */
    invalid_argument
};

/**
 * Why solve() or search() returned no result, with the best point solve() reached. best is filled only where solve()
 * holds a checked bracket in which fn changes sign when it fails: its value is a point of that bracket and its
 * abs_error bounds the distance from that point to the sign change, as in a Root, but the bracket is wider than the
 * request. It is empty from a guess before a sign change was found, for invalid_argument and no_sign_change, and
 * always from search(). Formattable: std::format("{}", f) writes the reason's name.
 */
template<real T>
struct Failure
{
    error reason{};
    std::optional<Root<T>> best{};
    friend constexpr bool operator==(Failure const &, Failure const &) = default;
};

// Every solve overload (twelve: lines 3374 to 3841), D-03:
[[nodiscard("...")]] constexpr std::expected<Root<T>, Failure<T>> solve(/* as today */);
// search (4012), D-03:
[[nodiscard("...")]] constexpr std::expected<Bracket<T>, Failure<T>> search(F &&fn, T const &x0);

template<nxx::real T>
struct std::formatter<nxx::roots::Failure<T>>; // the reason's name, with a string's format specification (D-05)
```

Comments:
- `search` shares `solve`'s error type so that `search(fn, x0).and_then(... solve ...)` composes (D-03). Its `best`
  is always empty (D-04).
- The method protocol is unchanged (Q4): a method's `start` and `advance` keep returning `error`, and the concepts
  `bracketing_method` (2950) and `open_method` (3007) keep their text. The loop that checks every step is what holds
  the checked bracket, so it builds the `Failure`.
- `detail::name(error)` is new here: one switch with no default, used by both formatters (D-05).
- No comparison of a `Failure` with an `error`: it would ignore `best`, and `==` would stop meaning equality.

### deriv.hpp

```cpp
enum class error {
    /**
     * The computation produced a number that is not finite: fn returned an infinite or NaN value at a point the
     * method needs, or a difference or a sum of fn's values overflowed. derivative() lists the causes under Errors.
     */
    non_finite,
    /**
     * An extrapolation method ran out of levels before its estimate could be trusted. Failure::best holds the last
     * estimate it reached, with an abs_error of at least |value| / 4: use it only if that error is acceptable. The
     * stencils never return it.
     */
    not_converged,
    /**
     * An argument was refused before fn was called: x that is not finite, a step that is not positive and finite,
     * a step too small for the points to differ from x and from each other, or a point x + k h beyond the largest
     * value. Failure::best is empty. Correct the call.
     */
    invalid_argument
};

/**
 * Why derivative() returned no Estimate. best holds the untrusted estimate for not_converged and is empty otherwise.
 * Formattable: std::format("{}", f) writes the reason's name.
 */
template<real T>
struct Failure
{
    error reason{};
    std::optional<Estimate<T>> best{};
    friend constexpr bool operator==(Failure const &, Failure const &) = default;
};

/**
 * What derivative() may be told beyond fn and x. Fill it by name at the call: {.step = 0.1}.
 */
template<real T>
struct Options
{
    /** The step of a stencil, or the initial step of an extrapolation method. Empty: default_step<M, N>(x). */
    std::optional<T> step{};
    friend constexpr bool operator==(Options const &, Options const &) = default;
};

// The two overloads that replace today's four (1826, 1863, 1896, 1921). Template heads and constraints as today.
[[nodiscard("...")]] constexpr std::expected<Estimate<T>, Failure<T>>
    derivative(F &&fn, T const &x, Options<std::type_identity_t<T>> const &options = {});
[[deprecated("...as today...")]] [[nodiscard("...")]] constexpr std::expected<Estimate<T>, Failure<T>>
    derivative(F &&fn, T const &x, Options<std::type_identity_t<T>> const &options = {}); // detail::noisy<N, T>

// The factory, in the form the spike proved (Q2). S is double for a braced list.
template<typename M = Central<2>, auto N = 1, typename F, real S = double>
[[nodiscard]] constexpr auto derivative_of(F &&fn, Options<S> const &options = {});
// Its callable: d(x) for x of a real type T.
[[nodiscard("...")]] constexpr std::expected<Estimate<T>, Failure<T>> operator()(this Self &&self, T const &x);

template<nxx::real T>
struct std::formatter<nxx::deriv::Failure<T>>; // the reason's name (D-05)
```

Comments:
- One return type for every method, as `docs/deriv/design.md` requires: `std::expected<Estimate<T>, Failure<T>>`
  (D-01). The stencils never fill `best` (D-02). `Estimate<T>` gains no member.
- `Options<T>` has one member (D-10, D-11). It is taken through `std::type_identity_t`, so T comes from x alone and
  `{.step = 0.1}` converts to a multiprecision T (D-12; proven by the spike). An empty `step` is the default step.
- The positional step is removed, not deprecated (D-13): no release has shipped it. `derivative(fn, 1e-5, 1.0)` then
  fails to compile on the five toolchains (spike, case 5).
- In float, give the step as a float (`{.step = 1e-3f}`): a double literal narrows inside `<optional>`, which MSVC
  reports (C4244, an error under `/WX`); the other four compilers are silent there (Spike, finding 1).
- `derivative_of` stores a copy of the options (D-14). Its doc text that recommends a lambda for another step
  (1986-1990) is replaced by the options form.
- `detail::name(error)` is new here too (D-05); the enumeration's formatter stays.

### The reasons (D-17)

Every public function, and every public member of a public method, that returns `std::expected`. One reason per kind
of result keeps the strings few; the wording is open (Q9). None has a reason today (6, 15 and 20 bare
`[[nodiscard]]` in the three headers), and the members and `DerivativeOf::operator()` have no attribute at all.

| Module | Function or member | Returns | Reason |
|---|---|---|---|
| deriv | `derivative` (2 overloads) | `expected<Estimate<T>, Failure<T>>` | "holds the derivative or why there is none: check it" |
| deriv | `detail::DerivativeOf::operator()`, the callable of `derivative_of` (1966) | the same | the same |
| roots | `solve` (12 overloads: 3374, 3409, 3448, 3479, 3545, 3575, 3609, 3640, 3710, 3747, 3792, 3841) | `expected<Root<T>, Failure<T>>` | "holds the root or why there is none: check it" |
| roots | `search` (4012) | `expected<Bracket<T>, Failure<T>>` | "holds the bracket or why none was found: check it" |
| roots | `start` of `Bisection` (2232), `Brent` (2309), `Toms748` (2368), `Ridders` (2580), `Secant` (2723), `Steffensen` (2793), and the one `AndersonBjorck`, `RegulaFalsi`, `Illinois`, `Newton` and `Halley` inherit | `expected<State, error>` | "holds the method's state or why it could not start: check it" |
| roots | `advance` of the same methods (2258, 2331, 2400, 2610, 2756, 2818; inherited: 2448, 2489) | `expected<void, error>` | "a step that failed is reported only here: check it" |
| quadrature | `integrate` with a method that estimates (5326, 5481, 5522, 5560) | `expected<Integral<T>, Failure<T>>` | "holds the integral or why there is none: check it" |
| quadrature | `integrate` with a fixed rule (5279, 5402) | `expected<T, error>` | the same |
| quadrature | `GaussLegendre<N>::apply` (4917) | `expected<T, error>` | the same |
| quadrature | `start` of `Romberg` (4971), `GaussKronrod<N>` (5072), `TanhSinh` (5210) | `expected<State, Failure<T>>` | "holds the method's state or why it could not start: check it" |
| quadrature | `advance` and `settle` of the same (4988, 4999, 5093, 5109, 5233, 5247) | `expected<void, Failure<T>>` | "a step that failed is reported only here: check it" |

The `detail` types that wrap a method for an observer (`Observed`) are internal and called by the library only: they
are Phase 10.2's. A probe shows that the reason reaches the user's diagnostic on MSVC 19.52 (C4858), clang-cl 22,
GCC 16 and Clang 22, for a function and for a member with an explicit object parameter; Emscripten's Clang was not
run (Spike).

## Behaviour

### A. What is `invalid_argument` (D-08)

Every refusal D-08 names, at 6210a6d. In each, fn has not been called, and `best` is empty.

| Module | Refusal | Location | Today | Proposed |
|---|---|---|---|---|
| deriv | x not finite, default step | deriv.hpp:1759 | `non_finite` | `invalid_argument` |
| deriv | a step not positive and finite, or x not finite with a step | deriv.hpp:1682 | `non_finite` | `invalid_argument` |
| deriv | stencil: a point x + k h would overflow (`fits`) | deriv.hpp:1230 | `non_finite` | `invalid_argument` |
| deriv | stencil: the step is below the resolution of x (x + h or x - h is x) | deriv.hpp:1247 | `non_finite` | `invalid_argument` |
| deriv | stencil: two neighbouring points coincide | deriv.hpp:1269 | `non_finite` | `invalid_argument` |
| deriv | two-node stencil: its two points coincide (`detail::difference`) | deriv.hpp:986 | `non_finite` | `invalid_argument` |
| deriv | Ridders: no step of the caller's leaves two levels (B, Q3) | deriv.hpp:1526-1533, 1604, 1632 | `non_finite` | `invalid_argument` |
| roots | a tolerance negative or not finite | roots.hpp:582-584 | `non_finite` | `invalid_argument` |
| roots | an end of the bracket not finite | roots.hpp:913-914 | `non_finite` | `invalid_argument` |
| roots | the guess not finite | roots.hpp:3292 | `non_finite` | `invalid_argument` |
| roots | `search`'s x0 not finite | roots.hpp:3891 | `non_finite` | `invalid_argument` |
| quadrature | a tolerance negative or not finite | quadrature.hpp:5331-5333 | `non_finite` | `invalid_argument` |
| quadrature | a NaN end | quadrature.hpp:5337 | `non_finite` | `invalid_argument` |
| quadrature | an infinite end for a method that takes none | quadrature.hpp:5339 | `non_finite` | `invalid_argument` |
| quadrature | a fixed rule: an end not finite | quadrature.hpp:5281 | `non_finite` | `invalid_argument` |

- What stays `non_finite`, because fn has been called or the computation produced it: fn not finite at a point
  (deriv.hpp:1251, 1495, and inside the differences and sums; roots.hpp:923, fn at the caller's own ends, and every
  method's check of a new value; `search`'s fn(x0)); an overflow of a difference, a weighted sum or a tableau entry;
  quadrature's checks inside its methods and of a method's result (5287, 5356).
- `detail::difference` (986) is shared with Ridders' first-derivative levels. There the driver's own check of the
  points comes first (1526-1533), so the entry it returns is reached from the two-node stencils only.
- The clamps are unchanged (D-09): a tolerance that is finite and not negative is never refused. roots raises it to
  denorm_min and 2 eps and caps it at max / 4 and 1; quadrature caps `rel_tol` at 1 (5336).
- Not yet checked, and Step 1 and Step 2 do it before they change a line: whether a method of roots or quadrature
  refuses anything else before its first call of fn. By D-08's rule such a refusal is `invalid_argument`; each one
  found is listed for the user first.

### B. Ridders: `not_converged`, and a step that leaves no tableau (D-01, D-02, D-08)

`detail::ridders` (deriv.hpp:1480) ends in one of these ways. The first three rows are specified by the decisions;
successful runs are unchanged bit for bit.

| Way out | Location | Today | Proposed |
|---|---|---|---|
| A tableau's result passes the trust test | 1619-1620 | success | success |
| A tableau's result is untrusted, and the tableau stopped at the resolution of x | 1619-1620 | success | success: D-08 leaves this stop unchanged (but see Q12) |
| The levels run out, or a later tableau cannot form two levels, after an untrusted result | 1631 (`fallback`) | success, the untrusted result | `Failure{not_converged, best}`, best the same result (D-01, D-02) |
| No tableau ever had two levels | 1632 | `non_finite` | see below (Q3) |
| fn(x) is not finite, where the rule has a node at x | 1495 | `non_finite` | `non_finite` |

- Untrusted is today's test, unchanged: `4 abs_error >= |value|` and `abs_error > 64 floor`. `best` is the last
  untrusted result, the one from the smallest steps, as `fallback` is today.
- The last-but-one row is reached in two ways, which today share one entry. (1) The computation went non-finite at
  every level: fn's values, or an overflow. That stays `non_finite`. (2) The caller's step leaves no two levels: the
  first or the second step is below the resolution of x, or no step of the 32 fits below the largest value (x = max).
  That is D-08's "a step below the resolution of x" and "a point that would overflow". But a rule with a node at x
  (an even N, or a one-sided base) evaluates fn(x) at 1494 before the first level is checked, so today fn has been
  called once when the step is refused; for an odd N on a central base it has not.
- **Proposed (Q3):** the levels the step allows are checked before fn(x) is evaluated. The steps tried are always
  h, h / 2, h / 4, ..., one per level of the 32; the check walks them with the tests the levels use (`fits`, the
  points differ) and no call of fn. If no two consecutive steps pass, the result is `invalid_argument` and fn has not
  been called, for every N and base. Otherwise the run is today's. Line 1632 is then reached only after a level went
  non-finite, so `non_finite` means what D-08 says. One combination changes beyond the entry: a step that is too
  small where fn(x) is not finite was `non_finite` after one call and becomes `invalid_argument` after none.

### C. roots: what `best` holds (D-04)

- `best` is filled from **the last step that passed the loop's checks with a sign change** (`detail::run`,
  roots.hpp:3207): its point, and as `abs_error` the expression a success uses, the smaller of the bound on the
  bracket's width and the bound on the distance from the point to the farther end. Both bound the distance from the
  point to the sign change, so `abs_error` keeps meaning a bound; it does not meet the tolerance.
- On a bracket, **the caller's validated bracket is the first checked bracket** (after zero first): where the
  method's `start` fails before any step, `best` is the end with the smaller |fn|, with the bound on the width.
- So `best` is filled when fn returns a value that is not finite at a point the method tries, when a method of one's
  own breaks the contract or returns an error of its own (`invalid_step`, or what it returns), and at the cap from a
  guess if a sign change was found on the way. A sign change found from a guess and left behind by a later step is
  kept: the bracket still holds a sign change of fn.
- `best` is empty for `invalid_argument`, for fn not finite at the caller's own ends, for `no_sign_change`, from a
  guess before any sign change, and always from `search` (D-04).
- The loop must keep `best` itself, before it calls `advance`: a failed `advance` may leave the state changed.
- The method protocol keeps returning `error` (Q4); `on_bracket`, `on_guess` and `run` build the `Failure`.

### D. roots and a failed derivative (D-06)

roots reads a derivative callable's result only through `*r`: a failed `std::expected`, whatever its error type, is
"no usable step", as today. With a bracket the safeguard takes the step. From a guess the solve may now end in
`not_converged` where Newton once stepped on Ridders' untrusted slope, returned as a success. Tests that relied on
the old behaviour are updated, not the rule. No code in roots.hpp changes for this.

### E. `derivative_of` with options (D-14)

- The callable stores `Options<S>`: S is deduced from an `Options<S>` argument and is double for a braced list. A
  call at x of type T converts the stored step to T and returns `derivative<M, N>(fn, x, Options<T>{...})`.
- Bit for bit, d(x) equals `derivative<M, N>(fn, x, options)` whenever S holds the step as T would: S the type of x,
  or a double step for any T. The spike compared them in seven types on the five toolchains.
- Two cases follow from "double for a braced list" (Spike, findings 2 and 3). `derivative_of(fn, {.step = h})` with
  a long double h stores it as a double, silently, and then differs from `derivative` where long double is wider.
  With a multiprecision h it does not compile. In both the caller names the type:
  `derivative_of(fn, Options<T>{.step = h})`, which is bit for bit in every type tested. The documentation says so.

### F. Versioning (D-15, D-16)

No versioned inline namespace. The statement, for `docs/design.md` (Library) and `README.md`:

> Numerixx 1.x (the tag `v1.1.0-legacy`) and Numerixx 2 must not be used in one program. Both define `nxx::deriv`,
> and the linker would merge templates of the same name without a diagnostic.

Nothing else of the compatibility policy is written in this phase (D-16).

## Spike

`.scratch/spikes/phase10.1-options/` (git-ignored), against the headers at 6210a6d: `spike.cpp` mirrors the proposed
`Options`, `derivative` and `derivative_of` in a namespace of its own and calls today's `nxx::deriv`; the full record
is its `RESULTS.md`. Cases 1 to 4 run for `Central<2>` and `Ridders` on exp at 1 in float, double, long double,
`cpp_bin_float_50` and `cpp_dec_float_50`, each multiprecision type with and without expression templates: 84
comparisons per toolchain, each bit for bit against today's call.

| Toolchain | 1 `{.step = 1e-3}` | 2 `{}` | 3 `{.step = h}`, h a T | 4 `derivative_of` | 5 positional rejected | 6 `static_assert` |
|---|---|---|---|---|---|---|
| gcc (GCC 16.1.0) | pass | pass | pass | pass | yes | pass |
| clang (Clang 23.1.7) | pass | pass | pass | pass | yes | pass |
| emscripten (6.0.13) | pass | pass | pass | pass | yes | pass |
| cl (MSVC 19.52.37032) | FAIL in float; pass in the other six types | pass | pass | pass | yes | pass |
| clang-cl (22.1.3) | pass | pass | pass | pass | yes | pass |

1. **cl, float, a double literal.** Feature: `std::optional<float>` initialised from a double through the designated
   initialiser. Compiler: MSVC 19.52.37032, `/W4 /WX`. Error: `optional(105): warning C4244: 'initializing':
   conversion from '_Ty' to 'float', possible loss of data`, made an error by C2220. `/external:W0` does not silence
   it. Minimal fallback, with no change to the design: a float step in float (`{.step = 1e-3f}` or a float variable);
   with it cl passes all 84. Today's positional form warns for the same call on every compiler, at the caller's line.
2. **A braced long double step given to `derivative_of` is stored as a double**, without a warning: different from
   `derivative` on gcc, clang and emscripten, the same on cl and clang-cl (long double is double there).
3. **A braced multiprecision step given to `derivative_of` does not compile.** On cl a concept reports that it does,
   though the call written out is rejected (C2664): a negative compile test of a braced form cannot go through a
   concept on cl.

Also probed (`probe_nodiscard.cpp`): the `[[nodiscard]]` reason is printed by cl, clang-cl, GCC and Clang.
Not built: other forms of `derivative_of`'s stored type (Q2).

## The work, in steps

Each step is one plan: code, tests and comments together, every caller updated in the same step so that the tree
builds, then the user's approval before the next. The order is Q11.

**Step 1. quadrature: `invalid_argument` and the reasons** (D-07, D-08, D-09, D-17)
- [ ] The error rule in `docs/design.md` (Errors): the three entries and what each means
- [ ] `error::invalid_argument`, `detail::name`, the four refusals of A; the reasons of the D-17 table
- [ ] Tests (below); every caller in tests, demo and the manual's examples
- [ ] The Doxygen comments; `docs/quadrature/design.md`; the docs build
- [ ] The GCC test gate (`sh .planning/scripts/test.sh`)
- [ ] The user's approval

**Step 2. roots: `Failure`, `best`, `invalid_argument`, the reasons** (D-03, D-04, D-05, D-07, D-08, D-09, D-17)
- [ ] `Failure<T>`, its formatter, `detail::name`; `solve` and `search` return it; `best` as in C
- [ ] The four refusals of A; the reasons of the D-17 table
- [ ] Tests (below); every caller in tests, demo, the manual's examples and the book's examples
- [ ] The Doxygen comments; `docs/roots/design.md`; the docs build
- [ ] The GCC test gate
- [ ] The user's approval

**Step 3. deriv: `Failure`, `not_converged`, `invalid_argument`** (D-01, D-02, D-05, D-06, D-07, D-08)
- [ ] `Failure<T>`, its formatter, `detail::name`; `derivative` returns it; Ridders as in B; the refusals of A
- [ ] Tests (below), with roots' tests on a failed derivative (D); every caller
- [ ] The Doxygen comments; `docs/deriv/design.md`; the docs build
- [ ] The GCC test gate
- [ ] The user's approval

**Step 4. deriv: `Options` and `derivative_of(fn, options)`, the reasons** (D-10, D-11, D-12, D-13, D-14, D-17)
- [ ] `Options<T>`; the two `derivative` overloads; `derivative_of` and its callable; the reasons
- [ ] Every positional step rewritten to `{.step = h}`; a float step given as a float
- [ ] Tests (below); the Doxygen comments; `docs/deriv/design.md`; the docs build
- [ ] The GCC test gate
- [ ] The user's approval

**Step 5. math.hpp and the versioning statement** (D-15, D-16, D-18, D-19)
- [ ] `requires (N >= 2)`; the axioms beside `nxx::real`; their citations in `docs/references.bib`
- [ ] The statement in `docs/design.md` and `README.md`; README's example in the options form
- [ ] Tests (below); the docs build; the GCC test gate
- [ ] The user's approval

**The close** (D-20)
- [ ] The five toolchains (`sh .planning/scripts/check-toolchains.sh`), `lint_full` and `lint_cppcheck`
- [ ] The push, with the user's approval, and CI
- [ ] The Codex review of the phase's commits; each finding reproduced; the adopted ones recorded here
- [ ] The backlog entries this phase closes removed (Deferred)

## Tests

Reference values come from closed forms or independent high-precision values, never from Numerixx. For an error case
the reference is the rule of this document, with a counted fn that proves how often fn was called. A case that is a
constant expression has a `static_assert` beside its run-time check. The types of a new behaviour: float, double,
long double, `cpp_bin_float_50` with and without expression templates, `cpp_dec_float_50`.

- **Step 1.** Each refusal of A for every method (the edge template of `test_quadrature_kronrod.cpp`, the fixed
  rules, a method of one's own): `invalid_argument`, `best` empty, fn not called, in double and `cpp_bin_float_50`.
  A tolerance beyond the useful range is still clamped, not refused (D-09): `rel_tol = 2` gives the result of
  `rel_tol = 1`. fn not finite stays `non_finite`. The formatter writes `invalid_argument`.
- **Step 2.** Each refusal of A, from a bracket, from a guess and from `search`, with a counted fn. `best` (C): fn
  NaN at Bisection's second midpoint on a bracket whose sign change is known in closed form: `best->value` lies in
  the last bracket and `|best->value - root| <= best->abs_error`, the root from the closed form, no tolerance beyond
  that bound; a scripted method that breaks the contract after two bracketed steps: `best` is the second step's
  point; `start` failing: the end with the smaller |fn|; from a guess before a sign change, `no_sign_change`, and
  `search`: empty. `search(...).and_then(solve)` compiles and gives the root (a `static_assert` too). The formatter
  of `Failure`. In double; the `best` bound also in `cpp_bin_float_50` and `cpp_dec_float_50`.
- **Step 3.** The refusals of A for every stencil and Ridders base, fn not called (for Ridders with every N, Q3).
  `not_converged`: the Heaviside step at 0 (today's capped case, 64 calls) and log at 1e-12 with `ForwardRidders`
  (1 + 32 N calls): `best` holds today's value, with `4 abs_error >= |value|`; these counts are today's, so the run
  is shown unchanged. Every successful Ridders result of the existing suite is unchanged, bit for bit (the suite
  itself). Newton with `derivative_of<Ridders>` of a function whose derivative is `not_converged`: on a bracket the
  root is found within the bound; from a guess `not_converged` (D-06). In the six types where the behaviour is new.
- **Step 4.** `{.step = h}` against the closed-form derivative with the tolerances the positional cases have today
  (the calls are rewritten, the references and tolerances stay). `Options{} == Options{}` and an empty step equals
  `default_step` (the existing agreement test). `derivative_of(fn, options)(x) == derivative(fn, x, options)`, bit
  for bit, in the six types, with a double step and with `Options<T>{...}`. Negative compile tests through concept
  templates: `derivative(fn, x, h)` with a positional step is rejected. The float precision warning follows the
  signature (`tests/precision_warning.cpp`).
- **Step 5.** `root_epsilon<1, T>` is rejected, through a concept template; `root_epsilon<2, T>` is unchanged. The
  axioms, in each tested type: x radix and x / radix against the exact value from the type's exponent functions or a
  wider type; `-(a + b) == (-a) + (-b)` for values that round; x - y for y / 2 <= x <= 2 y against the exact
  difference in a wider type (`cpp_bin_float_100` for the 50-digit types, the 50-digit types for the built-in ones).
- **The reasons (D-17, Q9).** `tests/nodiscard_warning.cpp`, built by tests that must fail, like
  `tests/precision_warning.cpp`: one case per module discards a result, and its build must fail with the module's
  reason in the output; a control case that uses the results builds. The cases arrive with Steps 1, 2 and 4.

Existing expectations that change (file:line at 6210a6d). In roots and deriv every comparison with an error also
changes its form, since `r == std::unexpected(error::x)` no longer compiles against a `Failure`.

- `non_finite` to `invalid_argument`, deriv: `test_deriv.cpp` 54-57, 132, 140-141, 237; `test_stencils.cpp` 135-136,
  138, 149-150, 154-155, 163-167, 281-282, 295-297, 301-306; `test_orders.cpp` 498-499; `test_onesided.cpp` 421,
  423, 425, 427; `test_ridders.cpp` 129-131, 133-134, 297-299, 305, 308, 310; `test_deriv_of.cpp` 63.
- With Q3 as recommended, the counts of `test_onesided.cpp` 421-426 go from 1 call to 0.
- Success to `not_converged` with `best`: `test_ridders.cpp` 145-146 and 321-328; `test_onesided.cpp` 299-309. Any
  other case that today passes on an untrusted result shows when Step 3 runs the suite, and is listed then.
- Staying `non_finite`: `test_deriv.cpp` 52-53, 121, 124, 129; `test_stencils.cpp` 133-134, 242, 287;
  `test_orders.cpp` 287-298, 362-364, 453-482, 526-535; `test_onesided.cpp` 257, 268, 401-416; `test_ridders.cpp`
  132, 302; `test_deriv_of.cpp` 141-142.
- `non_finite` to `invalid_argument`, roots: `test_roots_bracketing.cpp` 83, 87, 186, 214-218;
  `test_roots_open.cpp` 314-315; `test_roots_protocol.cpp` 285-286; `test_roots_search.cpp` 117, 182. Staying
  `non_finite`, some now with a `best`: `test_roots_bracketing.cpp` 85, 188-189, 196-197, 291;
  `test_roots_classic.cpp` 234; `test_roots_open.cpp` 317; `test_roots_protocol.cpp` 117, 123, 279;
  `test_roots_search.cpp` 183; `test_roots_toms_anderson.cpp` 159.
- `non_finite` to `invalid_argument`, quadrature: `test_quadrature_gauss.cpp` 318-319, 525;
  `test_quadrature_infinite.cpp` 129-134, 138-139, 712; `test_quadrature_kronrod.cpp` 857 and the loops after it;
  `test_quadrature_protocol.cpp` 561-564, 582, 961. The rest of the 101 lines there that name `non_finite` are
  values of fn, overflows and broken results, and stay; Step 1 classifies each by the rule.

## Callers

| Where | Lines with `.error()` | Calls of `derivative` | of which with a positional step |
|---|---|---|---|
| `tests/` | 90 | 425 | 263 |
| `demo/` | 11 | 37 | 5 |
| `docs/sphinx/examples/` | 54 | 65 | 11 |
| `docs/deriv-book/code/` | 11 | 107 | 24 |

About 300 calls are rewritten to `{.step = h}` in Step 4; 243 test lines name `non_finite`. The manual's and the
book's examples are tests, so they change with the step that breaks them.

- **The manual (Q7).** Sentences the change makes false, to correct in the step that changes the behaviour:
  `deriv/index.md` 83 (`derivative(fn, x, h)`) and 90; `deriv/handle-failures.md` 11 (the one error and its causes);
  `deriv/step.md` 103; `deriv/one-sided.md` 23 stays true; `roots/tolerances.md` 23; `roots/handle-failures.md` 17;
  `quadrature/costs.md` 24, 86-92 (the table's entries for an infinite end); `quadrature/infinite-intervals.md` 32;
  `quadrature/method-of-your-own.md` 54; `quadrature/handle-failures.md` 25; `quadrature/index.md` 140. The pages
  that show `r.error()` of roots and deriv change with their examples.
- **The book (Q6).** 37 lines in `docs/deriv-book/chapters` name `non_finite` or the positional step, among them the
  API chapter (`08-api.tex` 25, 98-122, 189-195), "Using" (`07-using.tex` 27, 55-64) and the quick reference.
- **Phase 10's roots chapter** (stage 4 of 7) is in progress on the same examples: its later stages use the new
  forms.
- `README.md`'s example uses the positional step and becomes `{.step = 0.5}`.

## Questions for the user

- **Q1. One document for the three modules, here.** The roadmap's criterion 1 writes
  `docs/<module>/PHASE10.1_API.md`. Recommended: this one document, with a pointer from each module's `design.md`.
- **Q2. `derivative_of` stores `Options<S>`, S double for a braced list** (the form the spike proved; E).
  Recommended: yes, with the rule documented: a step of another type is given as `Options<T>{.step = h}`. The
  alternatives were not built and need a spike first: S long double for a braced list, which removes the silent
  narrowing of a long double step where that type is wider; or T named at the factory, `derivative_of<M, N, T>`.
- **Q3. Ridders, a step that leaves no two levels.** D-08 gives `invalid_argument` to what is refused before fn is
  called, and says `non_finite` is only the computation. Today fn(x) is evaluated first for an even N and for the
  one-sided methods, so the two sentences meet (B). Recommended: check the levels before fn(x), which gives
  `invalid_argument` with no call for every N and base, and changes no successful run. The alternative keeps the
  order: `invalid_argument` only where fn was not called (odd N, central), and `non_finite` after the one call
  elsewhere, though nothing was non-finite.
- **Q4. roots' method protocol keeps `error`.** Recommended: yes. The loop holds the checked bracket, so it builds
  the `Failure`; methods of one's own written to Phase 7's protocol keep compiling. (quadrature's protocol returns
  `Failure` because there the method owns its best estimate.)
- **Q5. roots' `best`: the point and the bound** (C). Recommended: the point of the last step that passed the checks
  with a sign change, with the success's bound; the caller's validated bracket as the first checked bracket, its
  end with the smaller |fn| and the width. The alternative leaves `best` empty until a step has passed, which is
  simpler by one case and drops the bracket where a method fails at its first point.
- **Q6. The deriv book.** Recommended: its example sources and their tests only, in the step that breaks them; the
  text and the PDF wait for Phase 12, which rebuilds the book. The alternative corrects the 37 lines and re-releases
  the PDF now.
- **Q7. The manual.** Recommended: correct the false sentences listed under Callers in the step that changes the
  behaviour, so that the manual never states what the code does not do. The alternative leaves them to Phases 10
  and 11.
- **Q8. quadrature's fixed rules keep `std::expected<T, error>`.** Recommended: yes. They have no estimate, so their
  `Failure` would never hold a `best`; they gain `invalid_argument` like the rest.
- **Q9. The reason strings and the build-failure test** (the D-17 table; Tests). Recommended: the strings of the
  table, and one failing build per module, three in all, with a control. The alternative tests no reason: an
  attribute that goes missing would then show nowhere.
- **Q10. The citations for D-19.** Recommended: Sterbenz, *Floating-Point Computation* (1974), for the lemma, and
  one standard text for exact scaling by the radix and exact negation (Higham, *Accuracy and Stability of Numerical
  Algorithms*, 2nd ed., or IEEE 754-2019), added to `docs/references.bib` with `note = {UNVERIFIED}` until the
  source check has read the pages, and `zotero_key` where the work is in the library. The migration of the modules'
  other citations waits for the next phase that changes an algorithm.
- **Q11. The order of the steps.** Recommended: quadrature first, since it has `Failure` already and its step is the
  thinnest slice through code, tests, demo and manual; then roots; then deriv's error type; `Options` last, because
  it rewrites about 300 calls once and should do so when the error type is final; math.hpp and the statement at the
  end, since nothing depends on them.
- **Q12. An untrusted result where the tableau stopped at the resolution of x** (B, second row). D-01 moves the
  untrusted result "returned through `fallback`" to the error track; D-08 says the stops at the resolution of x are
  unchanged. Read literally, this result stays a success (the Heaviside step at 1 with h = 2^-51,
  `test_ridders.cpp` 313-318), and a caller must still repeat the trust test to know. Recommended: also
  `not_converged` with `best`, so that every successful Ridders estimate has passed the trust test; the stop itself
  stays a normal end of a tableau. This goes beyond the letter of D-08, so it is the user's to decide.

## Decisions from the reviews

Filled after the review round.

## The independent review

Filled at the close.

## Deferred

- The full compatibility policy (what is public, what may change in a minor version, the accuracy contracts): Phase
  13, with the versioning decision (D-16).
- A versioned inline namespace: rejected for 2.0 (D-15); one-way after a release.
- `derivative_of`'s second call operator taking fn(x) from the caller: stays in the backlog.
- Thread safety and the version added in the public documentation: stays with the Doxygen pass in the backlog.
- Further members of `Options` (fn's noise level, Ridders' cap): the backlog; the name leaves room (D-10).
- The `detail` wrappers' attributes and the other internal findings of the review: Phase 10.2.
- Backlog entries this phase closes, removed at the close: Errors (a bad argument as its own entry); Derivatives,
  "For derivative_of ... a step or scale" (D-14); the design-guide conformance items promoted to this phase.
