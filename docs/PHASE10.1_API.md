# Phase 10.1 API proposal: API conformance with the C++ design guide

Status: approved by the user on 2026-12-16, Q1 to Q13 as answered (draft 3): twelve as recommended, Q8 not, since the
fixed rules return `Failure<T>` too. Each answer is recorded under its question (Questions for the user). What Q8's
answer implied was decided before the approval and is recorded there: the concept `fixed_rule` requires the new
return type; a fixed rule's `Failure` that holds a `best` becomes `non_finite` with `best` empty; and in quadrature
the reason a method or rule of one's own returns passes through unchanged, with a filter deferred. Draft 1's review
round (numerics, simplicity, usage) is folded in ("Decisions from the reviews"), and the spike was rerun in the form
the reviews led to. Line numbers are those of the headers at commit 6210a6d.

Implemented in Steps 1 to 5 and closed on 2026-12-17 (Plan 10.1-09): the five toolchains, the push and CI (b916a82),
the independent review with its two adopted findings, and the backlog; the last change of code is abfc1e7, and the
toolchains passed again after it (The work, in steps, The close). The close's commits were pushed as 61e5c5b, and
CI run 50097842032 passed on it. The source check at the phase's verification corrected comments and documents
only: the wording and the citations of the axioms beside `nxx::real`, on 2026-12-17, in Plan 10.1-10 (The source
check).

It builds on:
- **`.planning/reports/DERIV-DESIGN-GUIDE-REVIEW.md`**, findings 1 (the positional step), 2 (Ridders' untrusted result
  returned as a success), 3 (`[[nodiscard]]` without a reason), 4 (`root_epsilon`'s `static_assert`), 13 (the axioms
  behind `nxx::real`) and 15 (1.x and 2 both define `nxx::deriv`).
- **`10.1-CONTEXT.md`** in the phase directory: the user's decisions D-01 to D-20. They are locked. This document
  specifies them and cites each where it is implemented; where writing or reviewing it showed that a decision does
  not hold as written, or that two of them meet, the case is a question for the user (Q2, Q3, Q12, Q13), not a change;
  the user has answered each (Questions for the user).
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
if (!d && d.error().best) use(d.error().best->value);                 // best is filled exactly for not_converged
// dv::derivative(fn, 1e-5, 1.0); // does not compile any more: was "at 1e-5 with the step 1"

// roots: the same form, and search() composes with solve().
auto const r = rt::solve<rt::Brent>(fn, rt::Bracket{0.0, inf});
assert(!r && r.error().reason == rt::error::invalid_argument && !r.error().best);
auto const s = rt::search(fn, 1.0).and_then([&](rt::Bracket<double> const &b) { return rt::solve<rt::Brent>(fn, b); });

// quadrature: a bad argument has its own entry.
auto const q = qd::integrate(fn, 0.0, 1.0, {.rel_tol = -1e-8});
assert(!q && q.error().reason == qd::error::invalid_argument && !q.error().best);
// A fixed rule fails in the same form (Q8); its value stays a plain number, and its best is always empty.
auto const g = qd::integrate<qd::GaussLegendre<20>>(fn, 0.0, inf);
assert(!g && g.error().reason == qd::error::invalid_argument && !g.error().best);
```

- **A failure type per module** (D-01 to D-05): `derivative`, every `solve` and `search` return
  `std::expected<R, Failure<T>>` with the module's own `Failure<T>{reason, best}`, as `integrate` does.
- **The fixed rules return `Failure<T>` too** (Q8, the user's answer): `integrate` with a fixed rule and
  `GaussLegendre<N>::apply` return `std::expected<T, Failure<T>>`, so the concept `fixed_rule` asks a rule of one's
  own for the same. Every free function of the three modules that can fail then has its module's `Failure` as the
  error type, and one helper reads `.error().reason` whatever the method.
- **Ridders' untrusted result is `not_converged`** with the estimate in `best` (D-01, D-02; every untrusted result,
  Q12).
- **roots' `best`** is the last checked bracket's point with a true bound (D-04); roots never reads the error of a
  derivative callable (D-06).
- **`invalid_argument`** in the three enumerations (D-07): whatever is refused before fn is first called (D-08).
  `non_finite` then means that the computation went non-finite. The documented clamps of the tolerances stay (D-09).
- **`nxx::deriv::Options<T>`** with one member, `step` (D-10, D-11), taken as the third argument (D-12); the positional
  step is removed (D-13); `derivative_of(fn, options)` (D-14), whose d(x) is `derivative(fn, x, {.step = ...})` with
  the stored step converted to the type of x.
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

The text added to the comment of `nxx::real` (D-19; the concept cannot check it, so it is documented):

> Beyond the syntax, the algorithms assume this arithmetic of T, short of overflow and of underflow, meaning an exact
> result that is nonzero and smaller in magnitude than the smallest normal number:
> - Multiplying and dividing by `radix` are exact: only the exponent changes. The overflow checks of `nxx::deriv`
>   (is a + b within max, is q b within max) and `root_epsilon` rely on it.
> - Negation is exact, and rounding is symmetric: the rounded value of -z is the negative of the rounded value of z,
>   so a sum or a difference of negated operands is the negated result. Rounding to nearest (ties to even or away
>   from zero) and rounding toward zero are symmetric; rounding toward plus or minus infinity is not.
>   `BackwardRidders` differentiates fn(-t) on it.
> - A difference x - y with y / 2 <= x <= 2 y is exact (Sterbenz's lemma). The differences of `nxx::deriv` divide by
>   the distance between the points that were formed, and the distance bounds of `nxx::roots` rely on it.
>
> The built-in types hold these where they follow IEEE 754 (`std::numeric_limits<T>::is_iec559`) and the processor does
> not flush subnormal numbers to zero (no flush-to-zero or denormals-are-zero mode): the first and the third in every
> rounding mode, the second in the default rounding mode, round to nearest, and in round toward zero. Under `FE_UPWARD`
> or `FE_DOWNWARD` their rounding is not symmetric: the rounded value of -z is then the negative of z rounded the other
> way. A type that breaks the first or the third still compiles, and its results lose the documented bounds; one whose
> rounding is not symmetric moves `BackwardRidders`' points by an ulp.

Comments:
- `root_epsilon<1, double>()` stops naming the function at the call ("constraints not satisfied") in place of a
  message-less assertion inside it; a call with N >= 2 is unchanged bit for bit.
- The three axioms are D-19's; "rounding is symmetric" extends its "exact negation", because the mirrored call
  (deriv.hpp:1684) needs both. Where they are used: `sum_fits` (deriv.hpp:732), `product_fits` (820), `root_epsilon`
  (math.hpp:215), the mirrored call (deriv.hpp:1684), the actual-step differences (deriv.hpp:1024), roots' distance
  bounds (roots.hpp:613, 671, 752). The citations are Q10's; the axioms are documented, not tested.
- The second axiom was reworded on 2026-12-17, with the user's adoption of C2 (The independent review). As approved
  on 2026-12-16 it read "the result of an operation on negated operands is the negated result", which is false of a
  product and a quotient.
- The text was reworded again on 2026-12-17, after the source check, with the user's approval at the checkpoint of
  Plan 10.1-10: underflow is defined as a nonzero result below the smallest normal number; the second axiom names the
  rounding modes that are symmetric; the sentence on the built-in types became two, with the rounding modes in which
  they hold the axioms. The paragraph under `@par Reference` of the header's comment changed with it: its approved
  text is recorded in The source check, not here.
- Two sentences were reworded once more on 2026-12-17, after the code review of Plan 10.1-10 (WR-01, IN-01, IN-02;
  the phase's `10.1-REVIEW.md`), with the user's approval the same day: underflow means an exact result that is
  nonzero and below the smallest normal number, since a rounded result can be 0 or the smallest normal number while
  the exact one is subnormal (in double, `denorm_min() / 2` rounds to 0); and the built-in types hold the axioms where
  they follow IEEE 754 (`is_iec559`) and subnormal numbers are not flushed to zero, the first and the third in every
  rounding mode, the second to nearest and toward zero.

### quadrature.hpp

```cpp
enum class error {
    /**
     * The computation produced a number that is not finite, so no estimate could be formed: a value of fn where the
     * method cannot step around one, or a sum that overflowed. A different tolerance does not help: the interval,
     * the method or the way fn is written must change. Each method says where it steps around such a value. Also
     * returned where a method of your own returns a result that is not finite or has a negative estimate, or a fixed
     * rule of your own returns a Failure that holds a best (Q8).
     */
    non_finite,
    /** (unchanged) The method ran out of work before its error estimate met the request. ... */
    not_converged,
    /**
     * An argument was refused before fn was called: an end that is NaN, an infinite end given to a method that
     * takes none, an interval a method cannot sample (Q13), or a tolerance that is negative or not finite.
     * Failure::best is empty. Correct the call. A method or rule of your own may return it for what it refuses
     * itself; integrate() passes its reason through and does not check that fn was not called (Q8).
     */
    invalid_argument
};

/**
 * Why integrate() returned no result, with the best estimate a method with an error estimate reached. (Its members
 * and its formatter are unchanged, lines 131-154 and 5616; the text is reworded: today it says "a method with an
 * error estimate".) From a fixed rule best is always empty: a fixed rule has no estimate.
 */
template<real T>
struct Failure; // { error reason{}; std::optional<Integral<T>> best{}; operator== }, as today

// The fixed rules (Q8). The value stays T; the error type becomes Failure<T>.
template<typename M, typename T, typename F = T (*)(T const &)>
concept fixed_rule = requires(M const &m, F &fn, T const &a, T const &b) {
    { m.apply(fn, a, b) } -> std::same_as<std::expected<T, Failure<T>>>; // 4493: was std::expected<T, error>
};

template<int N>
struct GaussLegendre
{
    template<real T, typename F>
    requires(N >= 1 && N <= 64)
    [[nodiscard("...")]] constexpr std::expected<T, Failure<T>> apply(F &fn, T const &a, T const &b) const; // 4917
};

template<typename M, real T, typename F> // 5279
requires nxx::detail::callable<F, T> && fixed_rule<M, T, detail::passed<F>>
[[nodiscard("...")]] constexpr std::expected<T, Failure<T>> integrate(M const &m, F &&fn, T const &a, T const &b);

template<typename M, real T, typename F> // 5402
requires std::default_initializable<M> && nxx::detail::callable<F, T> && fixed_rule<M, T, detail::passed<F>>
[[nodiscard("...")]] constexpr std::expected<T, Failure<T>> integrate(F &&fn, T const &a, T const &b);
```

Comments:
- `Failure<T>`, both formatters and `detail::name(error)` exist (lines 131, 291); `name` gains the entry, and its
  switch has no default, so a forgotten entry is a compiler warning (D-05).
- **The fixed rules return `Failure<T>`** (Q8; the recommendation was to keep `std::expected<T, error>`). The three
  declarations the user named are the two `integrate` overloads and `GaussLegendre<N>::apply`. Template heads and
  constraints are today's; only the error type and the attribute change, and a success is unchanged bit for bit.
  - **The concept follows.** `GaussLegendre<N>` must still model `fixed_rule`, and `integrate` returns what `apply`
    returns, so the concept requires exactly `std::expected<T, Failure<T>>`. A rule of one's own written to today's
    concept stops modelling it until its return type is changed: a break of the method protocol of quadrature's
    Phase 3a (`docs/quadrature/PHASE3A_API.md`, `docs/quadrature/design.md` 40-45), which the user's answer implied
    but did not name; the user approved the break (Q8). Run on GCC 16 against the header's `Failure`: such a rule
    returns `std::unexpected(Failure<T>{error::non_finite})`; a bare `return std::unexpected(error::non_finite);`
    does not convert.
  - **`best` is always empty.** The library's rule never fills it. For a rule of one's own, `integrate` passes the
    reason through unchanged, as it passes the rule's error today (5387-5388), and treats a `Failure` that holds a
    `best` as a broken result: `non_finite` with `best` empty, as for a value that is not finite (5287) and for the
    broken result of a method with an estimate (5353-5356). So no `best` of a fixed rule is ever negated for b < a.
    The user chose this over passing the `best` through (Q8).
  - What a caller writes: `g.error().reason == error::x`, as for every other `integrate`. `g == std::unexpected(
    error::x)` no longer compiles (run on GCC 16); `std::println("{}", g.error())` prints the reason's name as before.
  - `detail::apply` (1166) is used by this member alone and changes with it.
  - The header's text that changes with it, in Step 1: the file comment (7-9), `Failure`'s brief and `best` (121-146),
    `fixed_rule`'s text (4467-4471, 4479), `GaussLegendre`'s Errors (4879-4881), `apply`'s return and Errors
    (4908-4911), and the two overloads' return and Errors (5270-5273, 5381-5388).
  - Not changed by Q8: the members of roots' methods keep `error` (Q4). So "a `Failure` wherever a function can
    fail" holds for every free function of the three modules and for every member of quadrature's methods, not for
    `start` and `advance` of roots' methods.
- **The reason a method or rule of one's own returns passes through unchanged** (Q8, the user's decision; it is
  today's behaviour, 5387-5388 and 5452-5454). `integrate` checks the result of such a method (a value or an estimate
  that is not finite, a negative estimate, a `best` beside a reason other than `not_converged`, any `best` of a
  fixed rule), never its reason: quadrature has no filter like roots' `invalid_step` (Q4). So a method of one's own
  can return `invalid_argument` from `advance`, `settle` or `apply` after fn was called, and the caller gets it.
  D-08's rule, that `invalid_argument` means fn was not called, therefore holds for the library's own methods; for a
  method of one's own it holds only if the method keeps to it. The concepts' comments, where a method's contract is
  written once, say which reason means what (Step 1). A filter is deferred (Deferred).
- `integrate`'s local `invalid` (5329) serves two meanings today: the refusals (5333, 5337, 5339), which become
  `invalid_argument`, and the broken result of a method (5356), which stays `non_finite`. It is split into two named
  locals, so that changing one reason cannot change the other.
- `integrate`'s Errors paragraphs and each method's are reworded by the rule above, and so is every other sentence of
  the header that names `non_finite` for a refusal (the concepts' text at 4440 and 4517, the `@code` comment at 5371):
  each step sweeps its header (The work, in steps).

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
    /** A method of your own broke the contract ..., or returned a reason the protocol does not allow (Q4). */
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
  is always empty (D-04). `solve` is an overload set, so the composition takes a lambda.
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
     * An extrapolation method ran out of levels, or reached the resolution of x (Q12), before its estimate could be
     * trusted. Failure::best holds the last estimate it reached, whose abs_error is at least |value| / 4: use it only
     * if that error is acceptable. The stencils never return it.
     */
    not_converged,
    /**
     * An argument was refused before fn was called: x that is not finite, a step that is not positive and finite,
     * a stencil's step too small for its points to differ from x and from each other, an initial step of an
     * extrapolation method that leaves fewer than two consecutive levels, or a point x + k h beyond the largest
     * value. Failure::best is empty. Correct the call.
     */
    invalid_argument
};

/**
 * Why derivative() returned no Estimate. best is filled exactly when reason is not_converged: it holds the untrusted
 * estimate, and its abs_error is present. So `if (f.best)` is the one test a caller needs.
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
 * What derivative() may be told beyond fn and x. Fill it by name at the call: {.step = 0.1}. Members may be added in
 * a later version, so never initialise it by position or bind it structurally. Where you name the type, name its
 * argument too, Options<T>{.step = h}: Options{.step = h} does not deduce T.
 */
template<real T>
struct Options
{
    /** The step of a stencil, or the initial step of an extrapolation method. Empty: default_step<M, N>(x). */
    std::optional<T> step{};
    friend constexpr bool operator==(Options const &, Options const &) = default;
};

// The two overloads that replace today's four (1826, 1863, 1896, 1921). Template heads and constraints as today.
// The parameter was approved as Options<std::type_identity_t<T>> const &: the same type, respelled for cl in Step 4.
[[nodiscard("...")]] constexpr std::expected<Estimate<T>, Failure<T>>
    derivative(F &&fn, T const &x, std::type_identity_t<Options<T>> const &options = {});
[[deprecated("...as today...")]] [[nodiscard("...")]] constexpr std::expected<Estimate<T>, Failure<T>>
    derivative(F &&fn, T const &x, std::type_identity_t<Options<T>> const &options = {}); // detail::noisy<N, T>

// The factory (E; Q2). S is deduced from an Options<S> argument and is long double for a braced list or none.
template<typename M = Central<2>, auto N = 1, typename F, real S = long double>
requires detail::method<M> && detail::valid_order<N> && std::constructible_from<std::decay_t<F>, F>
[[nodiscard]] constexpr auto derivative_of(F &&fn, Options<S> const &options = {});
// Its callable: d(x) for x of a real type T. The first two conditions are today's (1964-1965).
template<typename Self, real T>
requires nxx::detail::callable</* fn as stored, with the callable's constness */, T>
         && detail::exact_weights<M, N, T> && std::convertible_to<S const &, T>
[[nodiscard("...")]] constexpr std::expected<Estimate<T>, Failure<T>> operator()(this Self &&self, T const &x);

template<nxx::real T>
struct std::formatter<nxx::deriv::Failure<T>>; // the reason's name (D-05)
```

Comments:
- One return type for every method, as `docs/deriv/design.md` requires: `std::expected<Estimate<T>, Failure<T>>`
  (D-01). The stencils never fill `best` (D-02). `Estimate<T>` gains no member.
- `Options<T>` has one member (D-10, D-11). It is taken through `std::type_identity_t`, so T comes from x alone and
  `{.step = 0.1}` converts to a multiprecision T (D-12; proven by the spike). An empty `step` is the default step.
- **One body behind both overloads and the callable**: x is checked, then the step is the given one or
  `default_step<M, N>(x)`, then today's `detail::derivative_with_step` runs. `detail::derivative_default` (1755) goes:
  it already does exactly this (1761), so every result is unchanged bit for bit (the spike's second run mirrors this
  body). The x check of 1759 and of 1682 becomes one.
- The positional step is removed, not deprecated (D-13): no release has shipped it. `derivative(fn, 1e-5, 1.0)` then
  fails to compile on the five toolchains (spike, case 5).
- In float, give the step as a float (`{.step = 1e-3f}`): a double literal narrows inside `<optional>`, which MSVC
  reports (C4244, an error under `/WX`); the other four compilers are silent there, where today's positional step
  warns on all five. A form that refuses a double step for a float x needs a member type other than
  `std::optional<T>`, which D-10 locks. `derivative_of(f, {.step = 1e-3})` warns nowhere: the step is stored in S and
  converted explicitly. `docs/deriv/design.md` records this.
- **The trait is around the whole of `Options<T>`: a fallback for MSVC cl** (Step 4, the user's decision of
  2026-12-17). The parameter was approved as `Options<std::type_identity_t<T>> const &options = {}`, the form of
  quadrature's `Criteria` parameter. Both overloads now spell it `std::type_identity_t<Options<T>> const &options
  = {}`: the same type, as much a non-deduced context, with the constraints and the subsumption unchanged. Feature:
  the ordering of the general overload and its more constrained twin when an argument is given for that parameter.
  Compiler: MSVC cl 19.52 (14.52.37025), `/std:c++latest /permissive-`. Error: C2668, "ambiguous call to overloaded
  function", for every call above f' in float with a third argument; 64 in `test_deriv_of.cpp`, `test_orders.cpp`,
  `test_ridders.cpp`, `test_onesided.cpp` and `test_callables.cpp`. The evidence is with Step 4, below.
- `derivative_of` stores a copy of the options (D-14; E). Its doc text that recommends a lambda for another step
  (1986-1990) is replaced by the options form. The lambdas that pass a step today are D-14's current uses and take
  the new form: `docs/sphinx/examples/deriv_derivative_of.cpp:42`, `tests/test_roots_examples.cpp:74`,
  `tests/test_roots_numerical.cpp:224`.
- `detail::name(error)` is new here too (D-05), and the formatter of `error` delegates to it, as quadrature's does
  (quadrature.hpp:5597): the inline switch at deriv.hpp:2043-2048 goes, so there is one switch.

### The reasons (D-17)

Every public function, and every public member of a public method, that returns `std::expected`. One reason per kind
of result keeps the strings few; the strings are the table's (Q9). None has a reason today (6, 15 and 20 bare
`[[nodiscard]]` in the three headers), and the members and `DerivativeOf::operator()` have no attribute at all.

| Module | Function or member | Returns | Reason |
|---|---|---|---|
| deriv | `derivative` (2 overloads) | `expected<Estimate<T>, Failure<T>>` | "holds the derivative or why there is none: check it" |
| deriv | `detail::DerivativeOf::operator()`, the callable of `derivative_of` (1966) | the same | the same |
| roots | `solve` (12 overloads: 3374, 3409, 3448, 3479, 3545, 3575, 3609, 3640, 3710, 3747, 3792, 3841) | `expected<Root<T>, Failure<T>>` | "holds the root or why there is none: check it" |
| roots | `search` (4012) | `expected<Bracket<T>, Failure<T>>` | "holds the bracket or why none was found: check it" |
| roots | `start` of `Bisection` (2232), `Brent` (2309), `Toms748` (2368), `Ridders` (2580), `Secant` (2723), `Steffensen` (2793); of `detail::FalsePositionMethod` (2421), which `AndersonBjorck`, `RegulaFalsi` and `Illinois` inherit; of `detail::DerivativeMethod` on a bracket (2473) and from a guess (2501), which `Newton` and `Halley` inherit | `expected<State, error>` | "holds the method's state or why it could not start: check it" |
| roots | `advance` of the same methods (2258, 2331, 2400, 2610, 2756, 2818); of `detail::FalsePositionMethod` (2448); of `detail::DerivativeMethod` on a bracket (2489) and from a guess (2521) | `expected<void, error>` | "a step that failed is reported only here: check it" |
| quadrature | `integrate` with a method that estimates (5326, 5481, 5522, 5560) | `expected<Integral<T>, Failure<T>>` | "holds the integral or why there is none: check it" |
| quadrature | `integrate` with a fixed rule (5279, 5402) | `expected<T, Failure<T>>` (Q8; today `expected<T, error>`) | the same |
| quadrature | `GaussLegendre<N>::apply` (4917) | `expected<T, Failure<T>>` (Q8; today `expected<T, error>`) | the same |
| quadrature | `start` of `Romberg` (4971), `GaussKronrod<N>` (5072), `TanhSinh` (5210) | `expected<State, Failure<T>>` | "holds the method's state or why it could not start: check it" |
| quadrature | `advance` and `settle` of the same (4988, 4999, 5093, 5109, 5233, 5247) | `expected<void, Failure<T>>` | "a step that failed is reported only here: check it" |

D-17 covers every function that returns `std::expected` in the three modules. The members of
`detail::FalsePositionMethod` and `detail::DerivativeMethod` are in the table because they are the public members of
public methods. The free functions of `detail` and the `detail` types that wrap a method for an observer (`Observed`)
are left out by the phase's boundary (internals are Phase 10.2's), not by D-17. A probe shows that the reason reaches
the user's diagnostic on the five compilers, for a function and for a member with an explicit object parameter
(Spike).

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
| deriv | Ridders: the initial step leaves fewer than two consecutive levels (B, Q3) | deriv.hpp:1526-1533, 1604, 1632 | `non_finite`, after 0, 1 or 2 calls of fn | `invalid_argument`, no call |
| roots | a tolerance negative or not finite | roots.hpp:582-584 | `non_finite` | `invalid_argument` |
| roots | an end of the bracket not finite | roots.hpp:913-914 | `non_finite` | `invalid_argument` |
| roots | the guess not finite | roots.hpp:3292 | `non_finite` | `invalid_argument` |
| roots | `search`'s x0 not finite | roots.hpp:3891 | `non_finite` | `invalid_argument` |
| quadrature | a tolerance negative or not finite | quadrature.hpp:5331-5333 | `non_finite` | `invalid_argument` |
| quadrature | a NaN end | quadrature.hpp:5337 | `non_finite` | `invalid_argument` |
| quadrature | an infinite end for a method that takes none | quadrature.hpp:5339 | `non_finite` | `invalid_argument` |
| quadrature | a fixed rule: an end not finite | quadrature.hpp:5281 | `non_finite` | `invalid_argument` |
| quadrature | `TanhSinh`: no point of T strictly inside the interval | quadrature.hpp:3685-3687 | `not_converged`, no `best` | `invalid_argument` (Q13) |
| quadrature | `TanhSinh`: a half line whose centre, a + 1 or b - 1, rounds onto its end | quadrature.hpp:4056-4064 | `not_converged`, no `best` | `invalid_argument` (Q13) |
| quadrature | `TanhSinh`, constant evaluation only: a half line with a large origin | quadrature.hpp:4070 | `non_finite` | `invalid_argument` (Q13) |

- What stays `non_finite`, because fn has been called or the computation produced it: fn not finite at a point
  (deriv.hpp:1251, 1495, and inside the differences and sums; roots.hpp:923, fn at the caller's own ends, and every
  method's check of a new value; `search`'s fn(x0)); an overflow of a difference, a weighted sum or a tableau entry;
  quadrature's checks inside its methods and of a method's result (5287, 5356). The last includes a result of a
  method of one's own whose estimate is finite and negative (`detail::sound`, 4747-4748): not a number that is not
  finite, so the comment of `non_finite` names it as its own cause. It also includes, by Q8, a fixed rule of one's
  own that returns a `Failure` holding a `best` (5287 gains that condition).
- A fixed rule's refusal (the row of 5281) is a `Failure{invalid_argument}` with `best` empty, like every other row
  (Q8).
- The rows are `integrate`'s own checks and the library's methods. In roots the rule holds for a method of one's own
  too: the driver turns `invalid_argument` from a method into `invalid_step` (C, Q4). In quadrature the reason a
  method or rule of one's own returns passes through unchanged, so there "`invalid_argument`: fn was not called"
  holds only if that method keeps to it (Q8; Public API, quadrature.hpp). The filter that would make it hold for
  every method is deferred (Deferred).
- `detail::difference` (986) is shared with Ridders' first-derivative levels. There the driver's own check of the
  points comes first (1526-1533), so the entry it returns is reached from the two-node stencils only.
- The clamps are unchanged (D-09): a tolerance that is finite and not negative is never refused. roots raises it to
  denorm_min and 2 eps and caps it at max / 4 and 1; quadrature caps `rel_tol` at 1 (5336).
- The numerics review checked the three headers for further refusals before fn: no method's `start` in roots refuses
  anything before fn (Secant 2723, Steffensen 2793 and the bracketing ones), `prepare` refuses nothing else (a
  degenerate bracket calls fn and is `no_sign_change`), and Romberg (1380) and GaussKronrod (1894-1899) call fn
  before any refusal. The three rows of `TanhSinh` are what draft 1's table missed; D-08's list does not name them,
  so they are Q13. A refusal found later, while a step is implemented, is listed for the user before it is changed.

### B. Ridders: `not_converged`, and a step that leaves no tableau (D-01, D-02, D-08)

`detail::ridders` (deriv.hpp:1480) ends in one of these ways. Successful runs that pass the trust test are unchanged
bit for bit.

| Way out | Location | Today | Proposed |
|---|---|---|---|
| A tableau's result passes the trust test | 1619-1620 | success | success |
| A tableau's result is untrusted, and the tableau stopped at the resolution of x | 1619-1620 | success | `Failure{not_converged, best}`, best this result (Q12, the user's answer); by the letter of D-08 it was a success |
| The levels run out, or a later tableau cannot form two levels, after an untrusted result | 1631 (`fallback`) | success, the untrusted result | `Failure{not_converged, best}`, best the same result (D-01, D-02) |
| No tableau ever had two levels | 1632 | `non_finite` | `invalid_argument` with no call of fn where the step allows no two consecutive levels (Q3); otherwise `non_finite` |
| fn(x) is not finite, where the rule has a node at x | 1495 | `non_finite` | `non_finite` |

- Untrusted is today's test, unchanged, in the code's own expression (1618): `abs_error >= |value| / 4` and
  `abs_error / 64 > floor`. The tests use that expression: in radix 10 the quotient rounds, and `4 abs_error >=
  |value|` can differ from it by an ulp. `best` is the last untrusted result, the one from the smallest steps.
- **Q12's counterexample.** The Heaviside step at x = 1 (`test_ridders.cpp:313`) has the levels D_i = 1 / (2 h_i);
  each tableau stalls after four levels with an untrusted result, and 1 + 2^-53 rounds to 1, so the resolution stop
  comes at h = 2^-53. By the loop, an initial step of 2^-39 or 2^-42 ends in a tableau of two or three levels that
  meets the resolution (the second row: a success by the letter), and 2^-40 or 2^-41 ends with one level, then
  `fallback` (the third row: `not_converged`). Today all four are successes, untrusted, after 28, 26, 24 and 22 calls
  (run on GCC; Spike). So with D-01 and D-08 read literally, the same function and the same kind of result alternate
  between a success and `not_converged` as the step halves, and a success could still be untrusted. Q12's answer
  makes every untrusted result `not_converged`: the `resolution` flag then leaves the return condition at 1619, and
  one rule is left, that every Ridders success has passed the trust test.
- **`BackwardRidders`** negates the result of the mirrored run for odd N through `.transform` only (1688-1691). The
  `best` of a `not_converged` gets the same sign change, through `.transform_error`, as quadrature negates its
  `best` for b < a (quadrature.hpp:5346-5350).
- The last-but-one row is reached in two ways, which today share one entry. (1) The computation went non-finite at
  every level: fn's values, or an overflow. That stays `non_finite`. (2) The caller's step leaves no two consecutive
  levels: a step, or the one after it, is below the resolution of x, or no step of the 32 fits below the largest
  value (x = max). That is D-08's "a step below the resolution of x" and "a point that would overflow". But today fn
  has often been called when the step is refused: once, at 1494, for a rule with a node at x (an even N, or a
  one-sided base); twice for an odd N on the central base where the first level forms and the second does not
  (Ridders, N = 1, x = 1, h = 2^-52: `non_finite` after 2 calls; N = 2 with h = 1e-300: after 1 call; both run).
  Draft 1's sentence that fn was not called for an odd N on the central base was wrong.
- **The levels the step allows are checked before fn is called (Q3).** The check of one step is one
  `detail` function, used by the level loop (where it is inline today, 1526-1533) and by this walk, so the two cannot
  drift: the step is positive, its points fit (`fits`), and the points x + k h, k from lo to hi, differ from their
  neighbours. The walk mirrors the loop exactly:
  - It forms the steps as the loop does, each as `T(h_k / T(2))` from the one before (not as h / 2^k: halving can
    round in a decimal T), and counts at most 32, the levels' budget.
  - It stops at the first step that is not positive or whose points coincide, as the loop stops there (`resolution`).
  - A step whose points do not fit uses one of the 32 and passes no level, as in the loop.
  - It returns at the first two consecutive steps that pass. Usually that is the first two, so the walk costs two
    checks and no call of fn.
  If no two consecutive steps pass, the result is `invalid_argument`, and fn has not been called, for every N and
  base. Otherwise the run is today's. The walk is exact (numerics review): every step uses one unit of the budget
  whatever fn returns, both kinds of restart continue at h_i / 2, and `fits` is monotone in h, so "no two consecutive
  passing steps" holds exactly when line 1632 is reached whatever fn returns. Line 1632 is then reached only after a
  level went non-finite, so `non_finite` means what D-08 says, and no successful run changes. What changes beyond
  the entry: the calls of fn before the refusal go to 0, and a step that is too small where fn(x) is not finite was
  `non_finite` after one call and becomes `invalid_argument` after none.

### C. roots: what `best` holds (D-04)

- `best` is **one value**, kept by the driver. On a bracket, `on_bracket` seeds it from the caller's validated
  bracket, which is the first checked bracket (the `Start` after zero first, where a bracket around 0 has been
  halved): the end with the smaller |fn|, the lower end where they are equal, with the bound on the width. From a
  guess it starts empty. `detail::run` (roots.hpp:3207) then replaces it at **each step that passes the loop's
  checks with a sign change**: the step's point, and as `abs_error` the expression a success uses, the smaller of
  the bound on the bracket's width and the bound on the distance from the point to the farther end. Both bound the
  distance from the point to the sign change, so `abs_error` keeps meaning a bound; it does not meet the tolerance.
  The bound saturates at max, as a `Root`'s does (`solve`'s Accuracy): for a checked bracket whose ends lie more
  than max apart, `abs_error` is max, the largest value of T, and no bound (added 2026-12-17 from the independent
  review, C1, form (a): the behaviour is unchanged, the sentence states it).
- When the solve fails, the `Failure` holds that value. So `best` is filled when fn returns a value that is not
  finite at a point the method tries, when a method of one's own breaks the contract (`invalid_step`), where its
  `start` fails on a bracket, and at the cap from a guess if a sign change was found on the way.
- A sign change found from a guess and left behind by a later step is kept: the bracket still holds a sign change of
  fn. This is why `best` is its own value: `run` resets `previous` at a step without a sign change (3243), and the
  cap fires only there.
- `best` is empty for `invalid_argument`, for fn not finite at the caller's own ends, for `no_sign_change`, from a
  guess before any sign change, and always from `search` (D-04). The first three arise before the seed exists.
- **The reasons a method returns** (Q4). The protocol lets a method return `non_finite` and `not_converged` (2933).
  `run` passes any reason through today (3247-3248), so a method of one's own that returned `invalid_argument` or
  `no_sign_change` from `advance` after two bracketed steps would give that reason with a `best`, after fn was
  called: against D-08 and the comment of `Failure`. The driver therefore turns any other reason a method returns,
  from `start` or `advance`, into `invalid_step` (it broke the contract), which keeps its `best`.
- **Reached only by a method of one's own** (simplicity review): a `start` that fails on a bracket (the library's
  never do: 2228, 2305, 2364, 2576, and the inherited 2421 and 2473) and the cap with a sign change kept (the
  library's open methods hand over to Brent at the first sign change, and the bracket loop has no cap). The library's
  own model of `best` is fn turning non-finite mid-solve. The other two are D-04's written requirement ("a method of
  one's own breaks the contract, a cap") and are tested with a scripted method.
- The loop must keep `best` itself, before it calls `advance`: a failed `advance` may leave the state changed.
- The method protocol keeps returning `error` (Q4); `on_bracket`, `on_guess` and `run` build the `Failure`.

### D. roots and a failed derivative (D-06)

roots reads a derivative callable's result only through `*r`: a failed `std::expected`, whatever its error type, is
stored as 0 (`derivative_value`, roots.hpp:831), as today. So a failed f' leaves no Newton step: with a bracket the
safeguard takes the step, and from a guess the solve ends in `not_converged`. A failed f'' leaves Halley with
Newton's step, which is usable, so that solve goes on (`docs/roots/design.md` 133-136). What changes is deriv's side:
from a guess, a solve may now end in `not_converged` where Newton once stepped on Ridders' untrusted slope, returned
as a success (run: from the guess 1 on H(x - 1) + x - 3, today's derivative at the guess is an untrusted 1.0e10 and
Newton returns the root 2; with a derivative that fails there, `not_converged`). Tests that relied on the old
behaviour are updated, not the rule. No code in roots.hpp changes for this; `docs/roots/design.md` 136 ("Final for
behaviour: an error later would turn roots found today into errors") records that D-06 accepts exactly that for
Ridders' untrusted results.

### E. `derivative_of` with options (D-14)

- The callable stores a copy of fn and `Options<S>`. S is deduced from an `Options<S>` argument; for a braced list,
  and where no options are given, it is long double (Q2).
- **Two spellings of the options** (Q2). `derivative_of(fn, Options<T>{.step = h})` is the general one: it works for
  every type, built-in and multiprecision (the spike's case 4 in the three built-in and the four multiprecision
  types, and case 8 with `Options<float>`), and it stores the step in T. `derivative_of(fn, {.step = h})` is the
  shorthand for a step of a built-in type, stored as long double. The documentation of `derivative_of` and of
  `Options` says so in these words.
- **Considered and rejected: S deduced from fn's parameter type** (the user's question at Q2). It would let a braced
  multiprecision step compile where fn takes one type. It works only for an fn with one signature that is not a
  template: not for a generic lambda (`[](auto x)`) and not for an overload set, which need the fallback anyway. It
  would be a trait with one use, and it was not built.
- d(x), for x of type T, is `derivative<M, N>(fn, x, {.step = T(*options.step)})`, an empty step staying empty, bit
  for bit. It runs the body `derivative` runs, never the public overloads: their overload resolution would select the
  deprecated twin for a coarse type above f', and that warning would fire inside a header of roots, where the user
  cannot silence it (`docs/deriv/design.md` 129-134).
- d(x) requires that S converts to T implicitly (`std::convertible_to<S const &, T>`), beside today's two
  conditions, and converts explicitly. So it compiles exactly when `derivative(fn, x, {.step = s})` with an s of
  type S does, the failure appears at the call, and no step is narrowed without the caller having named a narrower
  type: a stored `cpp_bin_float_50` step called at a double x is rejected, as `derivative(fn, 1.0, {.step = hm})` is.
- **What D-14's identity is.** D-14 writes d(x) as `derivative<M, N>(fn, x, options)`. That call type-checks only
  when S is T: `Options<S>` is an aggregate and does not convert to `Options<T>`. The specification above states the
  identity through the step. It holds, bit for bit, for every step the stored type holds exactly: with S long double,
  a braced step of any built-in type, on every toolchain; and `Options<T>{.step = h}` in every type (spike, second
  run).
- **A braced multiprecision step does not compile**: `derivative_of(fn, {.step = hm})` has S long double, to which
  a multiprecision type converts only explicitly. The caller names the type: `derivative_of(fn, Options<T>{.step =
  hm})`. This is D-14's own call form, for the types the library is made for, so it was put to the user in Q2, who
  chose the named type.

### F. Versioning (D-15, D-16)

No versioned inline namespace. The statement, for `docs/design.md` (Library) and `README.md`:

> Numerixx 1.x (the tag `v1.1.0-legacy`) and Numerixx 2 must not be used in one program. Both define `nxx::deriv`,
> and the linker would merge templates of the same name without a diagnostic.

Nothing else of the compatibility policy is written in this phase (D-16).

## Spike

`.scratch/spikes/phase10.1-options/` (git-ignored), against the headers at 6210a6d: `spike.cpp` mirrors the proposed
`Options`, `derivative` and `derivative_of` in a namespace of its own and calls today's `nxx::deriv`; the full record
of both runs is its `RESULTS.md`. Cases 1 to 4 run for `Central<2>` and `Ridders` on exp at 1 in float, double, long
double, `cpp_bin_float_50` and `cpp_dec_float_50`, each multiprecision type with and without expression templates: 84
comparisons per toolchain, each bit for bit against today's call.

**The first run (draft 1)**: `derivative` calling today's two public overloads, `derivative_of` storing `Options<S>`
with S double for a braced list and no constraint on the call.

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

**The second run (draft 2)**, required because the reviews changed the form of `derivative_of` (S1, U1, U5) and of
`derivative`'s body (S6): the one body, the call operator constrained on `std::convertible_to<S const &, T>` with
an explicit conversion, a float literal for a float step, and two programs from the one source, form a (S double for
a braced list) and form b (S long double). Judged per toolchain: the 84 comparisons; case 4b, d(x) against
`derivative(fn, x, {.step = h})` for a braced h = 1/3 of each built-in type the stored type holds; case 8, two.

| Toolchain | Form a, S double | Form a, a braced long double step | Form b, S long double |
|---|---|---|---|
| gcc (GCC 16.1.0, long double 64 digits) | 90 of 90 | differs (stored as a double) | 92 of 92 |
| clang (Clang 23.1.7, 64 digits) | 90 of 90 | differs | 92 of 92 |
| emscripten (6.0.13, 113 digits) | 90 of 90 | differs | 92 of 92 |
| cl (MSVC 19.52.37032, 53 digits) | 92 of 92 | the same (long double is double) | 92 of 92 |
| clang-cl (22.1.3, 53 digits) | 92 of 92 | the same | 92 of 92 |

- **All five toolchains pass, both forms.** The one body gives today's results bit for bit (S6).
- **Form b removes finding 2**: a braced step of any built-in type is stored exactly, and d(x) equals `derivative`
  bit for bit on every toolchain. A double literal still reproduces today's `T(1e-3)` in the four multiprecision
  types. Finding 3 stands in both forms: a braced multiprecision step needs `Options<T>{...}`.
- **The constraint** (case 7, `static_assert`s on the five): d(x) is callable for the built-in S and T in every
  combination tried, for the default S at each multiprecision T, and for S = T; a stored `cpp_bin_float_50` or
  `cpp_dec_float_50` step at a double or float x is rejected. The concept is over a plain call, and cl agrees there;
  the call written out is rejected by cl (C3889) and GCC.
- **Case 8**: `derivative_of(fn, Options<float>{.step = 0.25f})(1.0)` and f'' in float through the factory compile
  without a warning under warnings as errors on the five.
- **Case 9**: `Options{.step = h}` does not deduce its argument on any of the five (cl C2641): spell `Options<T>`.
- cl's concept over a braced list is still unreliable: the negative compile tests go through plain calls.

Also run:
- `probe_nodiscard.cpp`: the `[[nodiscard]]` reason is printed by cl 19.52 (C4858), clang-cl 22, GCC 16, Clang 22
  and Emscripten's Clang 24, for a function and for a member with an explicit object parameter.
- `probe_ridders.cpp` (GCC): today's behaviour for the reviews' counterexamples, quoted in B and D.

## The work, in steps

Each step is one plan: code, tests and comments together, every caller updated in the same step so that the tree
builds, then the user's approval before the next. The order is Q11. Each step that changes an enumeration ends with
two sweeps of its header: `grep -n non_finite include/numerixx/<module>.hpp`, every hit classified by the rule and
reworded where it names a refusal; and a grep that no public declaration returning `std::expected` is left without
a reason.

**Step 1. quadrature: `invalid_argument`, the fixed rules' `Failure` and the reasons** (D-07, D-08, D-09, D-17, Q8)

Done on 2026-12-17 in Plan 10.1-03, commits 39889a5 (the tracer), e14ed6c and 59ef21d (the ends, `TanhSinh`, the
reasons: tests, then the header), 45f4543 and cfe1334 (the fixed rules: tests, then the header) and d351eba (the
text). The line numbers in the boxes are those of 6210a6d.
- [x] The error rule in `docs/design.md` (Errors): the three entries and what each means (39889a5)
- [x] `error::invalid_argument`, `detail::name`, the four refusals of A; `integrate`'s local split in two; the
      reasons of the D-17 table (39889a5: the entry, its name, the tolerances and the two locals; 59ef21d: the ends
      and the reasons on the four forms with criteria and the nine members; cfe1334: a fixed rule's ends and the
      reasons on its two forms and on `GaussLegendre<N>::apply`. `grep -c 'nodiscard("'` gives 16)
- [x] The fixed rules (Q8): `fixed_rule` requires `std::expected<T, Failure<T>>`; `GaussLegendre<N>::apply` (with
      `detail::apply`) and the two `integrate` overloads return it; a `Failure` with a `best` from a rule of one's
      own becomes `non_finite`; every rule of one's own in the tests and the manual's example changes its return type
      (cfe1334; `std::expected<T, error>` is written nowhere in the header)
- [x] `TanhSinh`'s three refusals become `invalid_argument` (Q13), with the protocol's text on `exhausted` (254)
      (59ef21d. The third, a large origin in constant evaluation, is reached and pinned with the capped type of
      `tests/test_quadrature_infinite_capped.cpp`, origin 3 2^38 of a max of 2^40; no other tested type reaches it)
- [x] The method protocol's text says which reason means what (Q8): in the contracts of `fixed_rule` (4473-4482),
      `estimating_method` (4505-4512) and `iterative_method` (4577-4586), and in `integrate`'s Errors (5387-5388,
      5452-5454). `invalid_argument`: what the method refuses before it calls fn, its own parameters included;
      `non_finite`: what the computation produced; `not_converged`: it ran out before its estimate met the request.
      The reason passes through unchanged, so the rule holds for a method of one's own only if the method keeps to
      it. 4510-4512 ("integrate() turns anything else into error::non_finite") is reworded to what the check does:
      with the new entry it would otherwise promise that a `Failure{invalid_argument}` without a `best` is changed
      (d351eba, comments only under `include/`)
- [x] Tests (below); every caller in tests, demo and the manual's examples (e14ed6c, 45f4543 and the commits after
      each: the refusals of the three methods, of a method of one's own and of the fixed rule in six types, each
      with a counted fn at 0 calls and a constant twin whose fn cannot be called in a constant expression; the clamp;
      the rules of one's own and the concept; the formatter. The quadrature cases: 77 test cases, 15,030 assertions,
      all passing)
- [x] The Doxygen comments, with the two sweeps (4440, 4517 and 5371 among the hits); `docs/quadrature/design.md`;
      the docs build (sweep 1: 83 lines name `non_finite`, none for a refusal before fn; sweep 2: 32 declarations
      return `std::expected`, 16 in `detail`, out by the phase's boundary, and 16 public, each with its reason.
      `numerixx_docs` on the gcc preset: exit 0, "build succeeded" for the site and the PDF's LaTeX, no warning.
      `lint_full` on clang-cl: no finding)
- [x] The GCC test gate (`sh .planning/scripts/test.sh`): "100% tests passed out of 74" at d351eba
- [x] The user's approval ("approved", 2026-12-17, at the checkpoint of Plan 10.1-03; with it what the step added
      beyond its lists, and `non_finite` kept where a rule of one's own computes a width b - a that overflows before
      it calls fn)

**Step 2. roots: `Failure`, `best`, `invalid_argument`, the reasons** (D-03, D-04, D-05, D-07, D-08, D-09, D-17)

Done on 2026-12-17 in Plan 10.1-04, commits ab0b37e and 7ea6336 (`Failure`, the refusals, the reasons: tests, then
the header), 4e86fe6 (the demo and the manual's examples), 00a860e and ccdda08 (`best` and the filter: tests, then
the header), 97cb3e3 (three findings of the static analysis in the new tests) and 133029e (the text). The line
numbers in the boxes are those of 6210a6d.
- [x] `Failure<T>`, its formatter, `detail::name`; `solve` and `search` return it; `best` as in C, one value; a
      reason the protocol does not allow becomes `invalid_step` (Q4) (7ea6336: the type, the two formatters through
      one `detail::name`, the twelve `solve` and `search`, every `Failure` with an empty `best`; ccdda08: the seed in
      `on_bracket`, the value `run` keeps and replaces before `advance`, and `detail::reported`, the filter on what
      `start` and `advance` return, with `invalid_step`'s sentence. The concepts and their text are unchanged: no
      hunk of the diff against 6210a6d lies between the methods and `detail::run`)
- [x] The four refusals of A; the reasons of the D-17 table, the inherited members included (7ea6336: the
      tolerance, an end of the bracket, the guess and `search`'s start are `invalid_argument` before fn; the clamps
      are untouched. `grep -c 'nodiscard("'` gives 31, and no bare `[[nodiscard]]` is left on a function returning
      `std::expected`)
- [x] Tests (below); every caller in tests, demo, the manual's examples and the book's examples (ab0b37e: the
      refusals from a bracket, from a guess and from `search` in the six types, each with a counted fn at 0 calls
      and a constant twin whose fn cannot be called in a constant expression; the four clamp cases with a
      `static_assert` each; the composition; `Failure`'s `operator==` and formatter. 00a860e: `best` on dyadic
      numbers, each `Root` derived by hand beside its case, with `static_assert` twins: Bisection with fn NaN at its
      second midpoint, `Root{2.5, 0.5}`, in the six types; the bracket after zero first; thirty scripted cases for a
      broken contract, a failed `advance` and `start`, the filter, and a sign change kept to the cap. 4e86fe6: the
      demo and ten example programs; no caller beyond the plan's list changed, and no book example includes
      roots.hpp. The roots cases: 72 test cases, 1,375 assertions, all passing)
- [x] The Doxygen comments, with the two sweeps; `docs/roots/design.md`; the docs build (133029e. Sweep 1: 54 lines
      name `non_finite`, none for a refusal before fn; sweep 2: 45 declarations return `std::expected`, 14 free
      functions of `detail`, out by the phase's boundary, and 31 public, each with its reason. `numerixx_docs` on the
      gcc preset: exit 0, "build succeeded" for the site and the PDF's LaTeX, no warning. `lint_full` on clang-cl:
      no finding, after 97cb3e3)
- [x] The GCC test gate (`sh .planning/scripts/test.sh`): "100% tests passed out of 74" at 133029e
- [x] The user's approval ("approved", 2026-12-17, at the checkpoint of Plan 10.1-04; with it what the step added
      beyond its lists: the helpers in `tests/roots_check.hpp` and the tests' `Script<N>`, the case past the
      script's end that expects `invalid_step`, the dec50 check of the bound on the halved bracket, the one NOLINT
      on the `Failure` formatter as on quadrature's, the edits of the demo and the examples, the manual's sentences)

**Step 3. deriv: `Failure`, `not_converged`, `invalid_argument`** (D-01, D-02, D-05, D-06, D-07, D-08)

Done on 2026-12-17 in Plan 10.1-05, commits 2ef1a47 and 9e09b3f (`Failure` and the refusals: tests, then the
header), 9d9b4cd and e8c5f2a (the one check of a step and the walk before fn: tests, then the header), 770d9bd and
188ff7a (`not_converged` with `best`: tests, then the header), 5724342 (the demo, the manual's examples and the
book's examples), 07c1994 (two findings of the static analysis in the new tests), fa5ba9e (the generated case on
t / (1 + t^2)) and 7b15b6d (the text). The line numbers in the boxes are those of 6210a6d.
- [x] `Failure<T>`, its formatter, `detail::name` with the `error` formatter delegating to it; `derivative` returns
      it; the refusals of A (9e09b3f: the type, the two formatters through one `detail::name`, `derivative` and
      `derivative_of`'s callable returning it; a non-finite x, a step that is not positive and finite, a stencil's
      step below the resolution of x and a point beyond the largest value are `invalid_argument` before fn is
      called)
- [x] Ridders as in B: the one check of a step shared by the loop and the walk (Q3); `not_converged` (Q12);
      `BackwardRidders`' `best` negated for odd N (e8c5f2a: `detail::check_step`, used by the level loop and by
      `detail::allows_two_levels`, the walk made before fn; a step that leaves no two consecutive levels is
      `invalid_argument` after no call. 188ff7a: `detail::ridders` returns the Failure itself; the trust test is
      unchanged; a result that fails it is kept as the last untrusted one and returned as `not_converged` with it in
      `best`, also where the tableau met the resolution of x; `.transform_error` negates `best` for odd N. No
      `return *fallback` and no `!untrusted || resolution` are left)
- [x] A scratch harness, not committed: the outputs of the header at 6210a6d and of the new one, in hexadecimal,
      over the inputs of the Ridders tests; every success that passes the trust test is identical, and every `best`
      equals the result the old header returned as a success (`.scratch/phase10.1-ridders-harness/`, GCC 16, run
      again at 7b15b6d: 161 inputs of `test_ridders.cpp` and `test_onesided.cpp` as at 6210a6d, in the six types.
      The old header's trust test is read from a copy that differs from it in one statement, which records the
      test's outcome, and whose output equals the old header's. 136 old successes passed it: successes, the same
      value and estimate bit for bit. 7 did not: `not_converged`, with a `best` equal to the old result bit for bit
      (opposite_change; the Heaviside step at 1 with h = 2^-51 and at 0; log at 1e-12 by `ForwardRidders`, N = 1 to
      4). Of the 18 old failures, 9 are `invalid_argument` and 9 `non_finite`. No line differs)
- [x] Tests (below), with roots' tests on a failed derivative (D); every caller (2ef1a47, 9d9b4cd, 770d9bd, fa5ba9e:
      the refusals with a counted fn at 0 calls and a constant twin whose fn a constant expression cannot call
      (`tests/deriv_check.hpp`), for every stencil and Ridders base, in the six types; the boundary h = 2^-52 at 1;
      the generated case, 3000 draws, seed printed; the Heaviside step at 0 (64 calls) and at 1 with h = 2^-39 and
      2^-40 (28 and 26 calls), `best` 7/3 of the first level within 4 eps, with `static_assert` twins, and in the six
      types through steps scaled by eps; log at 1e-12 against the prototype `ridders5.py` (run 2026-12-17),
      1 + 32 N calls; `BackwardRidders`' `best` against `ForwardRidders`' on the mirrored function, and on a
      one-sided jump whose `best` is 3 and -7 times the first level, exactly; D-06 on H(x - 1) + x - 3: Newton from
      the guess 1 is `not_converged` after 65 calls of fn, on the bracket [1, 3] the root 2, Halley with Ridders'
      f'' equal to Newton bit for bit. 5724342: the demo, three example programs of the manual and seven of the
      book, and `docs/deriv-book/tools/generate_data.cpp`, which is built but was not run; one program met a
      result that became `not_converged`, `deriv_handle_failures.cpp`, sqrt at 1e-12, in a check and not in quoted
      output. The deriv and roots cases: 117 test cases, 2,155 assertions, all passing)
- [x] The Doxygen comments, with the sweep (1721-1722, 1796-1804 and 1961 among the hits); `docs/deriv/design.md`
      (48-50, 110-112); `docs/roots/design.md` 133-136 (D); the docs build (9e09b3f, e8c5f2a, 188ff7a, 7b15b6d. The
      sweep: 42 lines of the header name `non_finite`, none for a refusal before fn or for an untrusted result:
      `default_step`'s return names `invalid_argument`, `derivative`'s Errors sort the causes under the three
      entries, and the callable's return names the Failure. The manual: `handle-failures.md`, `step.md`, the
      overview and `basics.md`, and the formatter of `Failure` on the reference page. `numerixx_docs` on the gcc
      preset: exit 0, "build succeeded" for the site and the PDF's LaTeX, no warning. `lint_full` on clang-cl: no
      finding, after 07c1994. No file under `docs/deriv-book/chapters` and no PDF changed: the book's text waits
      for Phase 12, and the snippet of `03-rounding-step.cpp` it quotes now prints `invalid_argument`)
- [x] The GCC test gate (`sh .planning/scripts/test.sh`): "100% tests passed out of 74" at 7b15b6d
- [x] The user's approval ("approved", 2026-12-17, at the checkpoint of Plan 10.1-05; with it what the step added
      beyond its lists: `unconverged()` in `tests/deriv_check.hpp`, the closed-form cases beyond the plan's (the
      levels' budget pinned in double, the one-sided jump), `CountedJump` in `tests/test_onesided.cpp`, the change
      of `docs/deriv-book/tools/generate_data.cpp` that lets it compile, the two suppressions, and the manual's
      added sentences. Four defaults were accepted with it, listed after the decisions below)

Decided by the user on 2026-12-17, at the checkpoint after the walk (e8c5f2a):
- **The generated case's claim, and the code kept.** The claim "for fn finite and far from overflow, never
  `non_finite`" did not hold for t / (1 + t^2) at a tiny x: f''' and f'''' divide the rounding of the points by h^3
  and h^4, and that quotient can overflow after fn was called. The header at 6210a6d gives `non_finite` on the same
  draws, and an overflow of the computation is `non_finite` by D-08. The code stays; the claim is worded for the
  levels' quotients (Tests, Step 3), and the case asserts for t / (1 + t^2) only that the result is
  `invalid_argument` exactly when fn was not called (fa5ba9e).
- `tests/deriv_check.hpp`, the forms a refusal and a failure are compared in, stays as a shared header of the tests.
- Above f', the refusals run for two rules of each family in long double and the multiprecision types, and one in
  float; all 17 rules in double.
- The header's comment on `not_converged` does not name Q12.

Accepted by the user on 2026-12-17, with the approval of the step:
- **The book's chapter 3 disagrees with its listing until Phase 12.** `docs/deriv-book/chapters/03-rounding.tex`
  says `error::non_finite` (lines 238 and 254) where the snippet `too-small` of `03-rounding-step.cpp`, which it
  quotes, now prints `invalid_argument`. The text follows in Phase 12 (Q6); the book's PDF is neither rebuilt nor
  released before then.
- **The book's data generator** (`docs/deriv-book/tools/generate_data.cpp`) compiles and was not run. How it counts
  a `not_converged` is left to Phase 12, with the regeneration of the data.
- **The manual's new sentences** are accepted as written (`deriv/handle-failures.md` at 496 of 500 words, the
  overview at 647 of 700, `basics.md` at 1916) and are reviewed with the sentences of Steps 1 and 2.
- **The toolchains beyond GCC** are left to the close's five-toolchain check.

**Step 4. deriv: `Options` and `derivative_of(fn, options)`, the reasons** (D-10, D-11, D-12, D-13, D-14, D-17)

Done on 2026-12-17 in Plan 10.1-06, commits 7ffbc84 and df0b5ce (`Options`, the options pair over the one body,
`derivative_of` with options: tests, then the header), 67e96f9 (every step in `tests/`), e911115 (the demo and the
manual), 89ade5d (the book's example sources), f15b50b and 0f29472 (the positional step refused and removed: tests,
then the header, with the design records), f072234 (three findings of the static analysis in the new tests), and,
after the first build under MSVC cl, cd0e384 (the options parameter respelled for cl) and 8e47254 (the tests build
under cl). The line numbers in the boxes are those of the header at cd0e384.
- [x] `Options<T>`; the two `derivative` overloads over the one body, `detail::derivative_default` removed;
      `derivative_of` and its callable with the constraint; the reasons (df0b5ce: `Options<T>` with the one member
      and the defaulted `operator==`; the one body, `detail::derivative_with_options`, which checks x once, takes
      the given step or `default_step<M, N>(x)` and calls `detail::derivative_with_step`; `derivative_of<M, N>(fn,
      options)` with `real S = long double`, its callable storing a copy of `Options<S>`, constrained on
      `std::convertible_to<S const &, T>` and converting the step explicitly. 0f29472: the two positional overloads
      removed, none deprecated. cd0e384: the options parameter spelled `std::type_identity_t<Options<T>> const &`
      on both overloads, a fallback for cl, below. The sweep for reasons: 13 declarations of the header return
      `std::expected`; ten are functions of `detail`; the two `derivative` overloads (2077, 2115) and the
      callable's call operator (2176) carry the approved string; no bare `[[nodiscard]]` stands on a
      `std::expected`. No `derivative_default` and no `std::type_identity_t<T> const &h` are left)
- [x] Every positional step rewritten to `{.step = h}`; a float step given as a float; the three lambdas that pass a
      step to a derivative callable rewritten to `derivative_of(fn, {.step = h})` (67e96f9, e911115, 89ade5d,
      0f29472: `.step = ` occurs 452 times in `tests/` (19 before), 12 times in `demo/` (7), 21 times in
      `docs/sphinx/examples/` (6), 24 times in `docs/deriv-book/code/` (0) and 42 times in
      `docs/deriv-book/tools/generate_data.cpp` (0), which builds and was not run. The removal of the positional
      pair is the check that no call is left: every target builds under GCC, cl and clang-cl. The lambdas:
      `tests/test_roots_examples.cpp` 74, `tests/test_roots_numerical.cpp` 225, the block `own-step` of
      `docs/sphinx/examples/deriv_derivative_of.cpp`. The build under cl reported no float step given as a double
      (no C4244). No file under `docs/deriv-book/chapters`, no PDF and not `README.md` changed)
- [x] Tests (below); the Doxygen comments, with the sweep for reasons; `docs/deriv/design.md`, with the note on a
      float step and the compilers; the docs build (7ffbc84, f15b50b: the cases `deriv: the step as an option`,
      `deriv: an explicit empty list is the default step`, `deriv:of: with options, the same result as derivative
      with the stored step` and `deriv:of: the options are copied`, with the `static_assert`s of the constraint and
      the concept `third_argument` over a plain call, which refuses a real number as the third argument and accepts
      the options: failing before the removal, by intent. The deriv and roots cases: 121 test cases, 2,398
      assertions under GCC, all passing; 2,394 under cl and clang-cl, where one case of roots asserts less because
      long double is double (`roots:protocol:bisection`). The comments: no `@code` example and no sentence of
      `deriv.hpp` or `roots.hpp` shows a step by position. `docs/deriv/design.md`: the options and the one body,
      the two spellings of `derivative_of`'s options, the note on a float step (C4244), the parameter's spelling
      for cl, and cl's constant evaluation at the largest float; `docs/roots/design.md` names `derivative_of` with
      options. The manual: `deriv/derivative-of.md`, `deriv/index.md` and `deriv/step.md`. `numerixx_docs` on the
      gcc preset with the header of cd0e384: exit 0, "build succeeded" for the site and the PDF's LaTeX, no
      warning. `lint` on clang-cl over the files cd0e384 and 8e47254 change: no finding)
- [x] The GCC test gate (`sh .planning/scripts/test.sh`): "100% tests passed out of 74" at 8e47254. Once under
      MSVC cl 19.52, as the plan asks (`.planning/scripts/msvc.bat cl`): "100% tests passed out of 74" at 8e47254,
      the demo and the manual's and the book's examples among its targets; and under clang-cl 22
      (`msvc.bat clang-cl`): "100% tests passed out of 74". Clang and Emscripten are left to the close
- [x] The user's approval ("approved", 2026-12-17, at the checkpoint of Plan 10.1-06; with it what the step added
      beyond its lists: the assertions of `tests/test_callables.cpp` that name `Options<Narrow<11>>`, and the fourth
      that states the consequence; the calls converted in `tests/deriv_check.hpp` and in
      `docs/deriv-book/tools/generate_data.cpp`; the sentence of `docs/sphinx/deriv/step.md`; the comments of
      `tests/CMakeLists.txt` and `tests/precision_warning.cpp`; the extra checks of
      `docs/sphinx/examples/deriv_derivative_of.cpp`; the wrapped lines; 67e96f9, amended once before the next
      commit; the renames in `tests/test_quadrature_protocol.cpp`, `tests/test_roots_open.cpp` and
      `tests/test_roots_protocol.cpp`; the helpers and the 12 `static_assert`s of `tests/test_orders.cpp`;
      `deriv_check::evaluates_at_largest`; the bullet of `docs/deriv/design.md` on cl's constant evaluation; the
      deferred items 8 and 9. It also covers the plan's acceptance check for the parameter's approved spelling,
      which the spelling for cl replaces. Seven defaults were accepted with it, listed after the findings below)

Decided by the user on 2026-12-17, at the checkpoint after the removal (f072234), where the first build under cl
since 2026-12-15 had failed:
- **The options parameter is respelled for cl** (the first finding below): `std::type_identity_t<Options<T>> const
  &options = {}` on both overloads.
- **`derivative_of(fn)` with no options keeps the approved behaviour.** It stores `Options<long double>`, so its
  callable is not invocable at a type a long double does not convert to implicitly; this is documented and tested,
  with the advice to write `derivative_of(fn, Options<T>{})`. A named default (`Options<T>::Default`, or a static
  `defaults()`) was asked about and declined: a static constexpr data member of the class's own type does not
  compile inside the class (the type is incomplete there); a static function would, but it is a second spelling of
  `Options<T>{}` and does not change the type `derivative_of(fn)` stores.
- **The names the headers' locals hid are renamed in the tests, not in the headers**, and the constant-evaluation
  failures are investigated within Step 4 (the findings below).
- **The manual's changed sentences are accepted as written** (`deriv/derivative-of.md` at 293 of 300 words, the
  overview at 647 of 700, `deriv/step.md` at 377 of 450), and are reviewed with the sentences of Steps 1 to 3.
- **`docs/deriv/WALKTHROUGH.md` and `docs/deriv/DERIV_TUTORIAL.md`**, which describe the header as it was before
  the phase, are left for a pass after the phase.

What the build under MSVC cl found (cl 19.52, toolset 14.52.37025, `/W4 /WX /permissive-`; the first since
2026-12-15, before Step 1, so it covers Steps 1 to 4). Each cause was reproduced before its fix:
- **An ambiguous call (Step 4; fixed in the header, cd0e384).** Feature: the ordering of the general `derivative`
  and its more constrained twin when an argument is given for the parameter `Options<std::type_identity_t<T>> const
  &`. Error: C2668, 64 times, for every call above f' in float with a third argument. The reduced case
  (`.scratch/phase10.1-step4/cl/twin.cpp`, not committed) has two function templates with the same parameters, the
  second also constrained on a concept, and five spellings of the third parameter: (0) `Opt<std::type_identity_t<T>>
  const &`, as in the header; (1) `std::type_identity_t<T> const &`, the positional step of before; (2) as (0), with
  the general overload excluding the twin's types; (3) `Opt<typename std::type_identity<T>::type> const &`; (4)
  `std::type_identity_t<Opt<T>> const &`. cl rejects (0) and (3) with C2668 and accepts (1), (2) and (4); GCC 16.1,
  Clang 23.1.7 and clang-cl 22.1.3 accept all five. (4) is adopted, the minimal fallback: the parameter's type, the
  constraints and the call forms are unchanged. (2) would have changed a constraint.
- **Names hidden (Steps 1 to 3; fixed in the tests, 8e47254).** C4459, "declaration hides global declaration": a
  local of a header, of a shared helper of the tests or of a doctest macro, with the name of a constant a test file
  declares at namespace scope. The tests' names are renamed: `inf` (`dinf`, as the roots and quadrature tests have
  it), `refused` (`refusal`), `b0` and `b1` (`br0`, `br1`), `line` (`straight`), `untrusted` (`reached`), `central`,
  `forward` and `backward` (`every_central` and so on). The same warning meets a user's own names: the second
  question below.
- **The steps of one constant expression (Step 3; fixed in the tests, 8e47254).** C2131, "evaluation exceeding step
  limit of 1048576", in `test_orders.cpp`: the refusals of every stencil for f'' to f'''' in one constant expression.
  With `/constexpr:steps` raised the file compiles; f'''' alone takes between the limit and 1.5 million steps. The
  `static_assert`s are split, one for each order and each half of the rules (the central ones, the one-sided ones).
- **A float sum beyond the largest float (Step 3; the tests changed, 8e47254; the header unchanged).** C4056,
  "overflow in floating-point constant arithmetic", then C2131, at the point `x + k h` of `detail::check_step`, in
  the `static_assert`s that call an extrapolation method at the largest float. The reduced case
  (`.scratch/phase10.1-step4/cl/b/overflow.cpp`): in a constant expression cl rejects `FLT_MAX + 2^90` and accepts
  `FLT_MAX + 1` and `DBL_MAX + 1`; it rejects `FLT_MAX + 2^75`, which a double holds exactly, and accepts `FLT_MAX +
  2^74`, which rounds to `FLT_MAX` in double. So cl forms a float sum in double and calls a result beyond the
  largest float an overflow, where the float sum rounds to the largest float; at run time its sum is `FLT_MAX`, and
  GCC accepts each case. The same holds for a stencil (`Central<2>` at `FLT_MAX` with h = 2^90, at the stencil's
  own point); double is not affected. Under cl the constant-expression twins leave a float x at the largest value
  to their run-time cases, which pass (`deriv_check::evaluates_at_largest`); the other compilers still check them
  at compile time. The header is not changed: see the question below, and `docs/deriv/design.md`.

Accepted by the user on 2026-12-17, with the approval of the step (the two questions the step left open, then five
defaults):
- **The header does not avoid that sum.** Making a float x at the largest value an error value in a constant
  expression under cl too would need a branch at each place a point is formed (the stencils' points, the two-node
  rules, the levels of Ridders and the check of a step), or a rule that refuses x at the largest value, which is a
  change of behaviour for every type. The code stays as it is.
- **`derivative`'s "Constant evaluation" paragraph**, which names only GCC's exception, gets its sentence on cl with
  the next change of the header's text (`deferred-items.md`, item 9).
- **A user's name at namespace scope draws C4459 from a local of the headers**, under cl with `/W4` when the headers
  are not included as external ones: a scratch file with a constant named `largest` drew it at five places of
  `deriv.hpp` (`fits` among them). No change in this phase: the backlog (ROADMAP.md, Build and tests), with the
  choice between renaming nothing and stating in the manual that the headers are included as system headers
  (`deferred-items.md`, item 8).
- **The `static_assert`s of `test_orders.cpp` stay split**; the tests' build gets no `/constexpr:steps` flag.
- **The guard `deriv_check::evaluates_at_largest<T>()` is accepted**: cl does not check those calls at compile time,
  and their run-time cases do.
- **The tests' new names are accepted** (`dinf`, `refusal`, `br0` and `br1`, `straight`, `reached`, `every_central`
  and so on).
- **Clang and Emscripten** have not built the respelled parameter: the close's five-toolchain check.

**Step 5. math.hpp and the versioning statement** (D-15, D-16, D-18, D-19)

Done on 2026-12-17 in Plan 10.1-07, commits 2a2b477 and d5fbe28 (the index of `root_epsilon` as a constraint: the
tests, then the header, with the axioms, the bibliography and the design record) and da2b812 (the versioning
statement, the decision D11, the roadmap and README's example).
- [x] `requires (N >= 2)`; the axioms beside `nxx::real`; their citations in `docs/references.bib` (d5fbe28: the
      clause stands on `root_epsilon`'s template head and `static_assert(N >= 2)` is gone from its body; a call with
      N >= 2 is unchanged, as the existing cases of `root_epsilon` show, which pass unchanged. The comment of
      `nxx::real` holds the approved text word for word; only the markup follows the header's: the namespaces
      without code marks, and `root_epsilon()` with its parentheses, so that Doxygen links it. The works are named
      under `@par Reference`, and the comment under the doc comment names the code that relies on each axiom:
      `detail::sum_fits` and `detail::product_fits` of deriv, `root_epsilon`, the mirrored call in
      `detail::derivative_with_step`, `detail::difference` and `detail::second_difference`, and roots'
      `detail::distance_bound` and `detail::sum_fits`. `docs/references.bib`: `sterbenz1974floating`,
      `higham2002accuracy` and `ieee2019standard`, each `note = {UNVERIFIED}`, with no `zotero_key`; the fields are
      those of the deriv book's checked records, and both DOIs resolve at Crossref to the works named.
      `docs/design.md`, Real types, records the axioms by key. Open for the source check: where Higham or the
      standard states the first two axioms, which has not been read)
- [x] The statement in `docs/design.md` and `README.md`; README's example in the options form (da2b812:
      `docs/design.md`, Library, and `README.md`, after the sentence that names `v1.1.0-legacy`; the decision is D11
      in `.planning/decisions/2026-12-17.md`; ROADMAP.md, Phase 13, criterion 1 names the full compatibility
      policy. No inline namespace under `include/`. README's line, `static_assert(*nxx::deriv::derivative([](double
      x) { return x * x; }, 3.0, {.step = 0.5}) == 6.0);`, compiles as written under GCC 16 with `-Wall -Wextra
      -Werror`; `tests/test_deriv.cpp` 45 pins the same call)
- [x] Tests (below); the docs build; the GCC test gate (2a2b477: the concept `takes_root<N, T>` over the call, with
      `static_assert`s that N = -1, 0 and 1 are refused and N = 2 is accepted in the six types, and the case `math:
      root_epsilon refuses an index below 2` beside them. Before the header change: the three refusals failed, as
      `static_assert`s at build time and, in a build with the run-time case alone, as that case; N = 2 passed.
      After it: the `math:` cases pass under GCC 16, MSVC cl and clang-cl, 4 test cases and 29 assertions each. No
      test of the axioms (Q10). `numerixx_docs` on the gcc preset at da2b812: exit 0, "build succeeded" for the
      site and the PDF's LaTeX, no warning; the new text of `nxx::real` is on the page `core`. The gate, `sh
      .planning/scripts/test.sh`: "100% tests passed out of 74" at da2b812. Since `include/` and `tests/` changed,
      also under MSVC cl 19.52 (`.planning/scripts/msvc.bat cl`) and clang-cl 22: "100% tests passed out of 74"
      each, at d5fbe28. `lint` on clang-cl over the files d5fbe28 changes: no finding. Clang and Emscripten are
      left to the close)
- [x] The user's approval ("approved", 2026-12-17, at the checkpoint of Plan 10.1-07; with it what the step added
      beyond its lists: the run-time case `math: root_epsilon refuses an index below 2` beside the `static_assert`s;
      the third entry of `docs/references.bib`, `ieee2019standard`; the `@par Reference` in the comment of
      `nxx::real`, and the sentence on the constraint in the comment over `root_epsilon`; the markup of the approved
      text; the two predicates of `tests/test_math.cpp` re-wrapped in d5fbe28; README's sentence on the tag in a
      paragraph of its own; Task 2 as two commits, da2b812 and 2a70c76. Seven defaults were accepted with it, listed
      below)

Accepted by the user on 2026-12-17, with the approval of the step:
- **The constraint is spelled `requires (N >= 2)`**, with the space, as this document approved it.
- **The three entries of `docs/references.bib` stay `note = {UNVERIFIED}`.** The theorem numbers (Sterbenz, Theorem
  4.3.1, p. 138; Higham, Theorem 2.5) are those of `docs/deriv-book/reviews/R1-evidence.md`, and the place where
  Higham or IEEE 754-2019 states exact scaling by the radix and exact negation has not been read. The source check
  at the phase's verification reads them; nothing was invented.
- **No `zotero_key` now**: `zotero-researcher` adds one for each work that is in the Zotero library.
- **`ieee2019standard` stays**, as the third entry beside the two that Q10 asks for.
- **Its key keeps that name**: a corporate author, so the first word of the title after the institute's name.
- **The run-time case `math: root_epsilon refuses an index below 2` stays**, beside the `static_assert`s.
- **Deferred item 9** (the sentence on cl in `derivative`'s "Constant evaluation" paragraph) **and
  `docs/deriv/WALKTHROUGH.md`, line 525**, which shows the positional step (deferred item 6), stay deferred: this
  step changed neither `deriv.hpp` nor the walkthrough.

**The close** (D-20)
- [x] The five toolchains (`sh .planning/scripts/check-toolchains.sh`), `lint_full` and `lint_cppcheck` (Plan
      10.1-08, 2026-12-17, at 004c9aa, the commit that completes Step 5: the script's exit status is 0, and its ten
      lines are
      `gcc: pass (100% tests passed out of 74)`, `gcc-lint: pass`,
      `clang: pass (100% tests passed out of 74)`, `clang-lint: pass`,
      `emscripten: pass (100% tests passed out of 74)`, `emscripten-lint: pass`,
      `cl: pass (100% tests passed out of 74)`, `cl-lint: pass`,
      `clang-cl: pass (100% tests passed out of 74)`, `clang-cl-lint: pass`.
      `clang-cl-lint` is `lint_full`, clang-tidy and cppcheck on every unit; the other four are `lint_cppcheck`. No
      warning, no finding and no fix: nothing but this box changed. The compilers: GCC 16.1.0, Clang 23.1.7 (MinGW),
      Emscripten's Clang 24.0.0 with the tests under node, MSVC cl 19.52 (toolset 14.52.37025) and clang-cl 22.1.3.
      Clang and Emscripten had not built Steps 1 to 5: each compiled 97 sources and linked 72 programs here, every
      source that includes a Numerixx header, with the options parameter spelled `std::type_identity_t<Options<T>>`,
      `tests/test_quadrature_refusals.cpp` and `deriv_check::evaluates_at_largest` among them. GCC, cl and clang-cl
      had nothing to build: their programs were built from the sources of d5fbe28, and no file under `include/`,
      `tests/`, `demo/` or the examples changed after it. Not run: GCC and Clang under WSL, so no build on Linux and
      none with libc++; CI's jobs for GCC 16 and for Clang 22 with libc++ make those after the push)
- [x] The push, with the user's approval, and CI (Plan 10.1-08, 2026-12-17. The user typed "push" at the plan's
      checkpoint, and with it accepted four defaults: 2cdfdfd, a configuration commit of another session
      (`.planning/config.json`), goes with the rest; no build on Linux or with libc++ before the push, CI's jobs
      decide; GCC, cl and clang-cl tested from programs that were up to date, as the box above says; the plan's
      commits after the push, this box among them, stay local until the next push, Plan 10.1-09's.
      `git push origin b916a8211309bc0291e13bf15cddd0eaca6a1ba1:refs/heads/dev`, from dev at b916a82, printed
      `b7f398a..b916a82`: a fast-forward, not forced, of 61 commits. After a fetch origin/dev is b916a82, which
      differs from 004c9aa, the commit the toolchains passed on, in this document only.
      CI: run 50085309516 of `ci.yml`, event push, head b916a82, concluded success; its five jobs `gcc`, `clang`,
      `emscripten`, `docs` and `windows (cl)` each concluded success. It is the first build on Linux of Steps 1 to
      5: GCC 16 in `gcc`, Clang 22 with libc++ in `clang`. CI builds clang-cl on pull requests, `master` and manual
      runs only, so that one is the local build of the box above; no manual run was started. The run before it on
      dev, 49896877821 at b7f398a, failed in its `gcc` job alone, on Docker Hub's "429 Too Many Requests" for the
      image `gcc:16`, before anything was built: not this phase's, and not run again)
- [x] The Codex review of the phase's commits; each finding reproduced; the adopted ones recorded here (Plan
      10.1-09, 2026-12-17; The independent review. Codex, read-only, on 6210a6d..b916a82: two findings, C1 and C2,
      each reproduced with GCC 16 before anything was decided (b201750), and the ten points of the plan found
      correct otherwise. The user's decision, "adopt-and-push: C1(a), C2": C1 in form (a), the saturated bound of
      roots' `best` documented and pinned by a test (0530d1e, 8280976); C2, the second axiom of `nxx::real` reworded
      (abfc1e7); C1's form (b) not adopted. Under `include/` only comments changed, in `roots.hpp` and `math.hpp`.
      After these changes, on a clean tree at 0420df1, whose `include/`, `tests/`, `demo/` and examples are those of
      abfc1e7: the GCC gate, `sh .planning/scripts/test.sh`, "100% tests passed out of 74", 97 sources compiled;
      then `sh .planning/scripts/check-toolchains.sh`, exit status 0, its ten lines
      `gcc: pass (100% tests passed out of 74)`, `gcc-lint: pass`,
      `clang: pass (100% tests passed out of 74)`, `clang-lint: pass`,
      `emscripten: pass (100% tests passed out of 74)`, `emscripten-lint: pass`,
      `cl: pass (100% tests passed out of 74)`, `cl-lint: pass`,
      `clang-cl: pass (100% tests passed out of 74)`, `clang-cl-lint: pass`.
      `clang-cl-lint` is `lint_full`; the other four are `lint_cppcheck`. Clang, Emscripten, cl and clang-cl each
      compiled 97 sources and linked 72 programs; GCC had built them in the gate. No warning, no finding and no fix.
      The compilers: GCC 16.1.0, Clang 23.1.7 (MinGW), Emscripten's Clang 24.0.0 with the tests under node, MSVC cl
      19.52 and clang-cl 22.1.3. `numerixx_docs` on the gcc preset: exit 0, "build succeeded" for the site and for
      the PDF's LaTeX, no warning; the reworded axiom is on the page `core` and the sentence on the saturated bound
      on roots' reference page. Not run: GCC and Clang under WSL, `lint_release`, `numerixx_docs_pdf`)
- [x] The backlog entries this phase closes removed, and the ones it defers added (Deferred) (Plan 10.1-09,
      2026-12-17, 0420df1, in `.planning/ROADMAP.md`. Removed: under Derivatives the step of `derivative_of`, whose
      second call operator stays (D-14); under Errors the bad argument as its own entry; under Design-guide
      conformance the public API item (findings 1 to 4), the axioms of `nxx::real` (finding 13) and the versioning
      decision (finding 15). Added: under Derivatives the factory `derivative_of<M, N, T>` (Q2) and further members
      of `Options` (D-10); under Design-guide conformance the check of the nodiscard reasons in `cmake/lint.py` (Q9)
      and the tests of the axioms for the multiprecision types (Q10, N6). Kept as they were: quadrature's filter on
      the reason, already under Errors, and every entry the Deferred section does not name)
- [x] The push of the close, with the user's approval, and its CI run (the user chose "adopt-and-push" at the
      checkpoint of Plan 10.1-09, 2026-12-17, and approved the push of 61e5c5b with the two pronouns of `Failure`'s
      comment kept: `git push origin 61e5c5b:refs/heads/dev`, b916a82..61e5c5b, 13 commits, a fast-forward; CI run
      50097842032 on 61e5c5b: success, its five jobs gcc, clang, emscripten, windows (cl) and docs each success)

## Tests

Reference values come from closed forms or independent high-precision values, never from Numerixx. For an error case
the reference is the rule of this document, with a counted fn that proves how often fn was called; each count is
derived in a comment beside it. A case that is a constant expression has a `static_assert` beside its run-time
check. The types of a new behaviour: float, double, long double, `cpp_bin_float_50` with and without expression
templates, `cpp_dec_float_50`.

- **Step 1.** Each refusal of A for every method (the edge template of `test_quadrature_kronrod.cpp`, the fixed
  rules, a method of one's own): `invalid_argument`, `best` empty, fn not called, in the six types. A tolerance
  beyond the useful range is still clamped, not refused (D-09): `rel_tol = 2` gives the result of `rel_tol = 1`. fn
  not finite stays `non_finite`. A method of one's own that returns a broken result, one not finite and one with a
  finite negative estimate, gives `non_finite` with `best` empty: this pins the split local. `TanhSinh`'s three
  refusals are `invalid_argument` (Q13), and the observer gets no report. The formatter writes `invalid_argument`.
  - The fixed rules (Q8), in the six types, each constant case with a `static_assert` twin. Every failure of
    `integrate<GaussLegendre<N>>` is a `Failure` with `best` empty: an end that is not finite (`invalid_argument`,
    fn not called), fn not finite at a node and a sum that overflows (`non_finite`); the same two `non_finite` cases
    from `GaussLegendre<N>::apply` called directly. A success is the value it is today (the existing cases, whose
    references and tolerances stay). A rule of one's own: the reason it returns passes through with `best` empty; a
    `Failure` that holds a `best` gives `non_finite` with `best` empty, for a < b and for b < a; a value that is not
    finite gives `non_finite`. The concept: a rule whose `apply` returns `std::expected<T, error>` does not model
    `fixed_rule` any more, beside `WrongReturn` (`test_quadrature_protocol.cpp` 449). The formatter writes the
    reason of a fixed rule's failure. One function template reads `.error().reason` of
    `integrate<GaussKronrod<15>>` and of `integrate<GaussLegendre<20>>`.
- **Step 2.** Each refusal of A, from a bracket, from a guess and from `search`, with a counted fn, in the six types.
  The clamps (D-09), each with a `static_assert`: `abs_tol = -0.0` and `abs_tol = 0` are clamped, not refused;
  `abs_tol = -denorm_min` is `invalid_argument`; `rel_tol = 2` behaves as `rel_tol = 1`. `best` (C), on dyadic
  brackets, where every point and every distance bound is exact (roots.hpp:646), so each case asserts the exact
  `Root{point, abs_error}` derived by hand, with a `static_assert` twin (fn returning `quiet_NaN()` is a constant):
  fn NaN at Bisection's second midpoint; a scripted method that breaks the contract after two bracketed steps
  (`best` is the second step's point); a scripted method whose `start` fails (the end with the smaller |fn|, and the
  lower end where they tie); a scripted method that returns `invalid_argument` or `no_sign_change` from `advance`
  after two bracketed steps (`invalid_step`, with that `best`); a scripted open method at the cap after a sign
  change. Empty `best`: from a guess before a sign change, where the solve ends in `not_converged` (Newton on
  x^2 + 1 from 0.5); `no_sign_change` on a bracket; always from `search`. `search(...).and_then(solve)` compiles and
  gives the root (a `static_assert` too). The formatter of `Failure`. The `best` bound also in `cpp_bin_float_50`
  and `cpp_dec_float_50`.
- **Step 3.**
  - The refusals of A for every stencil and Ridders base, fn not called. For Ridders, with every N: a step far below
    the resolution in the six types (h = 1e-300 at x = 1; in `cpp_dec_float_50` the guard digits move the threshold
    where x + h is x away from eps, so only this case runs there), and the boundary in the binary types, where the
    threshold is known exactly: N = 1 at x = 1 with h = 2^-52, where the first step passes and the second does not,
    0 calls where today there are 2.
  - A generated test of the walk against the loop, with its seed printed: for x and h drawn over the range of
    double, and fn finite, the result is `invalid_argument` exactly when fn was not called; and for fn far from
    overflow, in its values and in the quotients of its levels (the rounding of the points, divided by h^N), it is
    never `non_finite`. Both halves are asserted for 1 / (1 + t^2), whose values are 1 to rounding at a tiny x, so
    that a level's differences vanish there; the first half alone for t / (1 + t^2), whose values are of the size
    of a tiny x (the user's decision of 2026-12-17, recorded under Step 3).
  - `not_converged`, each count derived in a comment. The Heaviside step at 0 with the default step: 32 levels of 2
    points, 64 calls; the levels are D_i = 1 / (2 h_i) in closed form, each tableau stalls after four, and `best` is
    the last tableau's first extrapolated entry, 7/3 of its first level, to a few eps. The Heaviside step at 1 with
    h = 2^-39 and 2^-40: 14 and 13 levels, 28 and 26 calls; both are `not_converged` (Q12), with `best` 7/3 of 2^50
    and of 2^47. log at 1e-12 with
    `ForwardRidders`: 1 + 32 N calls, the steps staying far above the resolution of 1e-12; `best` is present with
    `abs_error >= |value| / 4`, and its value is compared with the prototype `ridders5.py` where the prototype gives
    one (as `test_onesided.cpp` 299-317), never with a value taken from Numerixx.
  - `BackwardRidders`: the `best` of fn(-t) at -x equals `ForwardRidders`' `best` at x, negated for odd N, bit for
    bit (log at 1e-12; the pattern of `test_onesided.cpp` 371-386).
  - Unchanged results: the suite checks tolerances, so the bit-for-bit claim is shown by the scratch harness of
    the step, over the suite's inputs.
  - D-06, on H(x - 1) + x - 3, whose root is 2 exactly, with `derivative_of<Ridders>`: a wrapper around the
    callable asserts that the derivative at the guess 1, at the jump, returned `not_converged`; from the guess the
    solve is `not_converged` (today: the root 2, on the untrusted slope); on the bracket [1, 3] the root is 2 within
    the bound. Halley with an f'' that fails still converges, by Newton's steps.
  - In the six types where the behaviour is new.
- **Step 4.** `{.step = h}` against the closed-form derivative with the tolerances the positional cases have today
  (the calls are rewritten, the references and tolerances stay). `Options{} == Options{}` and an empty step equals
  `default_step` (the existing agreement test). `derivative_of(fn, options)(x) == derivative(fn, x, {.step = h})`,
  bit for bit, in the six types: with a double step, with a braced step of each built-in type, and with
  `Options<T>{...}`. `derivative_of(fn, Options<float>{...})(1.0)` and f'' in float through the callable compile
  without a warning. Negative compile tests through concepts over plain calls (never over a braced list, which cl's
  concepts misreport): `derivative(fn, x, h)` with a positional step is rejected; a callable with a stored
  multiprecision step is not callable at a double x. The float precision warning follows the signature
  (`tests/precision_warning.cpp`).
- **Step 5.** `root_epsilon<1, T>` is rejected, through a concept template; `root_epsilon<2, T>` is unchanged. The
  axioms are documented, not tested (Q10).
- **The reasons (D-17, Q9).** No test: the probe shows that each of the five compilers prints the reason, and each
  step's grep shows that no declaration is without one.

Existing expectations that change (file:line at 6210a6d). In roots and deriv, and for quadrature's fixed rules (Q8),
every comparison with an error also changes its form, since `r == std::unexpected(error::x)` no longer compiles
against a `Failure`.

- `non_finite` to `invalid_argument`, deriv: `test_deriv.cpp` 54-57, 132, 140-141, 237; `test_stencils.cpp` 135-136,
  138, 149-150, 154-155, 163-167, 281-282, 295-297, 301-306; `test_orders.cpp` 498-499; `test_onesided.cpp` 421,
  423, 425, 427; `test_ridders.cpp` 129-131, 133-134, 297-299, 305, 308, 310; `test_deriv_of.cpp` 63.
- By Q3, the counts of `test_onesided.cpp` 421-426 go from 1 call to 0.
- Success to `not_converged` with `best`: `test_ridders.cpp` 145-147 and 186-189 (the `opposite_change` result, which
  leaves through `fallback`), 321-328; `test_onesided.cpp` 299-309; by Q12 also `test_ridders.cpp` 313-319. Any
  other case that today passes on an untrusted result shows when Step 3 runs the suite, and is listed
  then.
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
- The fixed rules' error type (Q8). Comparisons that change their form, whatever the reason:
  `test_quadrature_gauss.cpp` 318-319, 360-362, 364, 451-453, 525, 538-542; `test_quadrature_infinite.cpp` 134;
  `test_quadrature_protocol.cpp` 615, 622, 961, 978; `docs/sphinx/examples/quadrature_method_of_your_own.cpp` 115,
  118. Rules of one's own that change their return type: `test_quadrature_protocol.cpp` 38-49 (`Midpoint`), 275
  (`NaNRule`) and 290 (`NotConst`, so that it still fails the concept by its constness alone);
  `docs/sphinx/examples/quadrature_method_of_your_own.cpp` 38-42. Any other is found when Step 1 builds.
- By Q13, `not_converged` to `invalid_argument`, and one exhausted report to none:
  `test_quadrature_tanh_sinh.cpp` 420-427, 571; `test_quadrature_infinite.cpp` 469;
  `test_quadrature_infinite_capped.cpp` 64-73; `test_quadrature_kronrod.cpp` 976-994.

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
  `quadrature/method-of-your-own.md` 54; `quadrature/handle-failures.md` 25; `quadrature/index.md` 140. By Q8 also
  `quadrature/method-of-your-own.md` 37 (the return type `apply` must have), and whatever other sentence states the
  fixed rules' error type, found by a grep of `docs/sphinx/quadrature/` in Step 1. The pages that show `r.error()`
  of roots and deriv change with their examples.
- **The headers' own text.** Beyond the Errors paragraphs: quadrature.hpp 4440, 4517, 5371, and the lines Q8 changes
  (Public API, quadrature.hpp); deriv.hpp 1721-1722
  (`default_step`'s return), 1796-1804, 1961; `docs/deriv/design.md` 48-50 and 110-112. Each step's sweep finds the
  rest.
- **The book (Q6).** 37 lines in `docs/deriv-book/chapters` name `non_finite` or the positional step, among them the
  API chapter (`08-api.tex` 25, 98-122, 189-195), "Using" (`07-using.tex` 27, 55-64) and the quick reference.
- **Phase 10's roots chapter** (stage 4 of 7) is in progress on the same examples: its later stages use the new
  forms.
- `README.md`'s example uses the positional step and becomes `{.step = 0.5}`.

## Questions for the user

The user answered every question on 2026-12-16. Each answer follows its question; "as recommended" means that the
recommendation stands as written, and the sections it cites are the specification. Q8 was answered against the
recommendation.

- **Q1. One document for the three modules, here.** The roadmap's criterion 1 writes
  `docs/<module>/PHASE10.1_API.md`. Recommended: this one document, with a pointer from each module's `design.md`.
  **Answer (2026-12-16):** as recommended: one document, `docs/PHASE10.1_API.md`.
- **Q2. `derivative_of`: the stored step, and D-14's call form** (E; S1, U1, U5). Two things to decide.
  (1) The type of a braced step. Recommended, changed from draft 1 by the review: **long double** (form b). The
  spike's second run built both: with double (draft 1), `derivative_of(fn, {.step = h})` with a long double h is
  stored as a double without a warning and differs from `derivative` on gcc, clang and emscripten; with long double
  every braced built-in step is exact and d(x) equals `derivative` bit for bit on the five toolchains, at no cost in
  the API. The simplicity review would keep double and defer long double, as a change that breaks no caller later.
  (2) D-14 writes `derivative_of<M, N>(fn, {.step = h})` and "d(x) is `derivative<M, N>(fn, x, options)` bit for
  bit". Neither holds as written for a multiprecision step: the braced form does not compile (S is a built-in type
  for a braced list), and `Options<S>` is not `Options<T>`. Recommended: the caller writes `derivative_of(fn,
  Options<T>{.step = h})` for a step of a multiprecision type, the identity is stated through the step (E), and the
  call is constrained so that a stored step is never narrowed silently. The alternative that keeps the braced form
  for every type names T at the factory, `derivative_of<M, N, T>(fn, {.step = h})`: one more template parameter, and
  a callable for one T only; it was not built.
  **Answer (2026-12-16):** (1) as recommended: a braced step is stored as long double. The user asked whether S
  could be deduced from fn's parameter type instead; that was considered and rejected (E): it works only for an fn
  with one signature that is not a template, so it would be a trait with a fallback and one use, and it was not
  built. (2) as recommended: a multiprecision step is passed as `derivative_of(fn, Options<T>{.step = h})`. The user
  asked whether that form also works for the built-in types: it does (the spike's cases 4 and 8), so the
  documentation presents `Options<T>{...}` as the general spelling, for every type, and the braced `{.step = h}` as
  the shorthand for a step of a built-in type (E).
- **Q3. Ridders, a step that leaves no two levels.** D-08 gives `invalid_argument` to what is refused before fn is
  called, and says `non_finite` is only the computation. Today fn is called once or twice before such a step is
  refused (B). Recommended: check the levels before fn is called, with the one check the loop uses, which gives
  `invalid_argument` with no call for every N and base, and changes no successful run. Draft 1's alternative (keep
  the order: `invalid_argument` only where fn was not called, `non_finite` elsewhere) is not open under D-08: it
  returns `non_finite` where nothing was non-finite (Ridders, N = 2, x = 1, h = 1e-300; S5), so choosing it means
  amending D-08.
  **Answer (2026-12-16):** as recommended: the levels are checked before fn is called; `invalid_argument`, no call.
- **Q4. roots' method protocol keeps `error`, and a reason it does not allow becomes `invalid_step`.** Recommended:
  yes to both. The loop holds the checked bracket, so it builds the `Failure`; methods of one's own written to Phase
  7's protocol keep compiling. (quadrature's protocol returns `Failure` because there the method owns its best
  estimate.) The protocol allows a method `non_finite` and `not_converged`; any other reason it returns becomes
  `invalid_step`, with `best` kept (C; N4). The alternative passes the reason through, as today, and empties `best`
  for it; `invalid_argument` could then be returned after fn was called.
  **Answer (2026-12-16):** as recommended: the methods keep returning `error`, and a reason the protocol does not
  allow becomes `invalid_step` with `best` kept.
- **Q5. roots' `best`: the point and the bound** (C). Recommended: the point of the last step that passed the checks
  with a sign change, with the success's bound; the caller's validated bracket as the first checked bracket, its
  end with the smaller |fn| and the width. Draft 1's alternative (`best` empty until a step has passed) is not open
  under D-04, which fills `best` wherever a checked bracket with a sign change exists at the failure (S4): choosing
  it means amending D-04.
  **Answer (2026-12-16):** as recommended: the last checked step's point with the success's bound, seeded from the
  validated bracket.
- **Q6. The deriv book.** Recommended: its example sources and their tests only, in the step that breaks them; the
  text and the PDF wait for Phase 12, which rebuilds the book. The alternative corrects the 37 lines and re-releases
  the PDF now.
  **Answer (2026-12-16):** as recommended: the example sources and their tests only; the text and the PDF wait for
  Phase 12.
- **Q7. The manual.** Recommended: correct the false sentences listed under Callers in the step that changes the
  behaviour, so that the manual never states what the code does not do. The alternative leaves them to Phases 10
  and 11.
  **Answer (2026-12-16):** as recommended: the false sentences are corrected in the step that changes the behaviour.
- **Q8. quadrature's fixed rules keep `std::expected<T, error>`.** Recommended: yes. They have no estimate, so their
  `Failure` would never hold a `best`; they gain `invalid_argument` like the rest. The cost (U10): code that changes
  `integrate<GaussKronrod<15>>` to `integrate<GaussLegendre<20>>` must change `.error().reason` to `.error()`, and
  one generic helper cannot read the reason of both.
  **Answer (2026-12-16): not as recommended.** The fixed rules return `Failure<T>` too: `integrate` with a fixed
  rule (5279, 5402) and the public member `GaussLegendre<N>::apply` (4917) return `std::expected<T, Failure<T>>`;
  the value stays T, and `best` is always empty for them. Every public function of the three modules that can fail
  then has a `Failure` error type, and U10's cost is gone. Specified in the Public API (quadrature.hpp), the D-17
  table, A, Step 1 and its tests. What the answer implied beyond the three declarations it names was put to the
  user point by point, and decided on 2026-12-16, before the approval:
  - **The concept.** `fixed_rule` requires the new return type, so a rule of one's own written to Phase 3a's
    protocol changes its return type. **Decided:** yes, the concept changes, as specified here.
  - **A fixed rule's `Failure` that holds a `best`.** `integrate` turns it into `non_finite` with `best` empty, which
    is what makes "always empty" hold for every fixed rule (the alternative passes it through, negated for b < a,
    and "always empty" then holds for the library's rule only). **Decided:** `non_finite` with `best` empty, as
    specified here.
  - **roots' methods.** Their members keep `error` (Q4), so "every public function" holds for the free functions of
    the three modules and for the members of quadrature's methods, not for `start` and `advance` of roots' methods.
    **Noted** by the user, as stated.
  - **The reasons of a method or rule of one's own in quadrature.** Such a method can return any reason, for example
    `invalid_argument` after fn was called, and quadrature has no filter like roots' `invalid_step`. **Decided:**
    document and defer. The reason passes through unchanged, as today; the document says so, and that D-08's rule
    then holds for the library's own methods and, for a method of one's own, only if the method keeps to it (Public
    API, quadrature.hpp; A); the method protocol's text says which reason means what (Step 1); and the filter
    (`invalid_argument` allowed from `start` only; from `advance`, `settle` or `apply` turned into `non_finite` with
    `best` empty) goes to Deferred and to the backlog.
  **Approval (2026-12-16):** with these decided, the user approved the API: "Approved".
- **Q9. The reason strings, and no build-failure test.** Recommended, changed from draft 1 by the review (S2): the
  strings of the table, and no `tests/nodiscard_warning.cpp`. Its three failing builds would cover three of about 50
  declarations and test that a compiler prints a standard attribute, which the probe shows for the five; a missing
  attribute is caught by each step's grep instead. A check of every declaration in `cmake/lint.py` is deferred. The
  alternative is draft 1's test: one failing build per module, with a control.
  **Answer (2026-12-16):** as recommended: the table's strings, no build-failure test, each step greps its header,
  and the lint check of every declaration is deferred.
- **Q10. D-19: the citations, and no test of the axioms.** Recommended for the citations: Sterbenz, *Floating-Point
  Computation* (1974), for the lemma, and one standard text for exact scaling by the radix and exact negation
  (Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., or IEEE 754-2019), added to
  `docs/references.bib` with `note = {UNVERIFIED}` until the source check has read the pages, and `zotero_key` where
  the work is in the library. The migration of the modules' other citations waits for the next phase that changes an
  algorithm. Recommended for the tests, changed from draft 1 by the review (S3): none. D-19 asks for the
  documentation; a test of the axioms tests the built-in arithmetic or Boost's, not the library. The alternative
  keeps tests for the multiprecision types only, with references in the same radix (N6; Deferred).
  **Answer (2026-12-16):** as recommended: the axioms are documented with the citations (Sterbenz 1974; Higham or
  IEEE 754-2019), marked UNVERIFIED until the source check, and not tested.
- **Q11. The order of the steps.** Recommended: quadrature first, since it has `Failure` already and its step is the
  thinnest slice through code, tests, demo and manual; then roots; then deriv's error type; `Options` last, because
  it rewrites about 300 calls once and should do so when the error type is final; math.hpp and the statement at the
  end, since nothing depends on them.
  **Answer (2026-12-16):** as recommended: quadrature, roots, deriv's error type, `Options`, then math.hpp and the
  statement.
- **Q12. An untrusted result where the tableau stopped at the resolution of x** (B). D-01 moves the untrusted result
  "returned through `fallback`" to the error track; D-08 says the stops at the resolution of x are unchanged. Read
  literally, this result stays a success, and the review's counterexample shows what follows: for the Heaviside step
  at 1 the outcome alternates with the initial step (2^-39 and 2^-42 a success, 2^-40 and 2^-41 `not_converged`),
  the same untrusted kind of result each time, and a caller must still repeat the trust test on a success.
  Recommended: also `not_converged` with `best`, so that every successful Ridders estimate has passed the trust
  test; the stop itself stays a normal end of a tableau. This goes beyond the letter of D-08, so it is the user's to
  decide. The numerics and the simplicity review both support it.
  **Answer (2026-12-16):** as recommended: an untrusted result at the resolution of x is `not_converged` with
  `best`. D-08's "unchanged" then applies to the stop, not to the trust of the result it ends on.
- **Q13. `TanhSinh`'s refusals before fn** (A; N3). `TanhSinh` returns without a call of fn where it can sample
  nothing: (1) an interval with no point of T strictly inside, such as [1, nextafter(1)]; (2) a half line whose
  centre rounds onto its end, such as `integrate<TanhSinh>(fn, 1e17, inf)` in double; both are `not_converged`
  without a `best` today, as documented (quadrature.hpp:5157-5158); (3) in constant evaluation only, a half line
  with a large origin, `non_finite` today. D-08's rule is "anything refused before fn is first called"; its list for
  quadrature does not name these. Recommended: `invalid_argument` for the three, returned from the method's
  `start`. The rule then has no exception (no call of fn and no result is always `invalid_argument`), and the case
  is the twin of a stencil's step below the resolution of x and of an infinite end given to a method that takes
  none: an interval this method cannot use. It changes behaviour that Phases 3b and 4 documented: an observer gets
  no report where it gets one exhausted report today, and five test locations change (Tests). The alternative keeps
  (1) and (2) as `not_converged`, a stated exception to the rule, and makes (3) `not_converged` like its run-time
  twin, since D-08 leaves it no `non_finite`.
  **Answer (2026-12-16):** as recommended: `invalid_argument` for the three refusals.

## Decisions from the reviews

The three reports on draft 1 are in the phase directory (`10.1-API-REVIEW-numerics.md`, `-simplicity.md`,
`-usage.md`). The findings are numbered in the order of each report: N for numerics, S for simplicity (S k is its
F k), U for usage. "Run" means `probe_ridders.cpp` or the spike's second run (Spike).

From the numerics review:
- **N1** Adopted, as the reason for Q12's recommendation; D-08 is locked, so the change itself is the user's (Q12).
  The derivation was confirmed by a run: the four initial steps are successes today after 28, 26, 24 and 22 calls,
  and by the loop two leave through the resolution stop and two through `fallback`. B has the counterexample and
  says which result `best` is; the comment of `not_converged` names the resolution of x; Step 3's tests have 2^-39
  and 2^-40 with their derived counts.
- **N2** Adopted. Draft 1's sentence was wrong (run: N = 1 at x = 1 with h = 2^-52 is `non_finite` after 2 calls). B
  and Q3 are corrected, the cause is worded "an initial step that leaves fewer than two consecutive levels" (A, the
  comment of `invalid_argument`), the walk is specified to mirror the loop in the four points the review lists, its
  exactness is recorded, and the input is in Step 3's tests.
- **N3** Adopted as rows of A, and as Q13: D-08's list does not name these refusals, and two of them are behaviour
  that approved phases documented, so the user decides. The side effects are in Q13 and Tests.
- **N4** Adopted, by the first of the review's two forms: a reason the protocol does not allow becomes
  `invalid_step`, with `best` kept (C, the comment of `invalid_step`, a Step 2 test). Put to the user in Q4, with
  the other form as its alternative.
- **N5** Adopted: `.transform_error` negates `best` for odd N (B), with the review's test (Step 3).
- **N6** Answered: the axiom tests are cut (S3, Q10), so no reference is needed now. The correction is right and is
  kept with the deferred entry: `cpp_dec_float_100` for the decimal type, `cpp_bin_float_50` for the built-in
  types, operands away from min().
- **N7** Adopted. The counts are derived in comments, not taken from a run. The values come from closed forms (the
  Heaviside cases: 7/3 of the last tableau's first level) or the prototype, never from Numerixx. The bit-for-bit
  claim is shown by a scratch harness that compares the old header's output with the new one's (Step 3).
- **N8** Adopted: the guess is at the jump, and a wrapper asserts that the derivative there returned
  `not_converged`. A run fixed the function: on H(x - 1) + x - 3 from the guess 1, today's Newton returns the root 2
  on an untrusted slope of 1.0e10, and with a derivative that fails it is `not_converged` (D, Step 3).
- **N9** Adopted: Steps 1 and 2 run their refusals in the six types; Q3's case in `cpp_dec_float_50` uses a step
  far below the threshold and the boundary case stays with the binary types; Step 2 has the four clamp cases with
  `static_assert`s (checked against roots.hpp:582-594: `-0.0 < 0` is false, so it is clamped).
- **N10** Adopted: the `best` cases assert the exact `Root` on dyadic brackets, with `static_assert` twins, and C
  says which end is taken when |fn| ties (the lower).
- **N11** Adopted: the comment of quadrature's `non_finite` names the broken result of a method of one's own, and A
  lists it as its own cause.
- **N12** Adopted: `test_ridders.cpp` 147 and 186-189, 313-319 under Q12, deriv.hpp 1721-1722 and 1796-1804, and
  `docs/deriv/design.md` 48-50 and 110-112 are in the lists (Tests, Callers, Step 3).

From the simplicity review:
- **S1** Adopted: the constraint `std::convertible_to<S const &, T>`, the explicit conversion, the identity stated
  through the step, and `derivative_of`'s constraints written out (Public API, E). The spike was rerun in this form
  on the five toolchains; the negative test is a concept over a plain call, where cl agrees, and the call written
  out is rejected by cl and GCC. Not adopted: "do not spike the alternatives". The rerun was required by the change
  of form, usage 1 asked for the long double default to be built, and it passed on the five toolchains, so Q2 now
  recommends it; `derivative_of<M, N, T>` was not built, for the reason the review gives.
- **S2** Adopted: Q9 now recommends no `tests/nodiscard_warning.cpp`; the probe is the evidence (run on Emscripten's
  Clang too since), each step greps its header, and a check of every declaration is deferred.
- **S3** Adopted: the axioms are documented and not tested, the sentence that the tests check them is gone, the
  comment says that symmetric rounding extends D-19's exact negation, and the consequence is worded per axiom
  (math.hpp). Since draft 1 proposed the tests, the cut is put to the user in Q10.
- **S4** Adopted: `best` is one value seeded from the validated bracket, so a failing `start` is no branch of its
  own; C says which cases only a method of one's own reaches; Q5 says that its alternative needs D-04 amended.
- **S5** Adopted: Q3 says that the alternative is not open under D-08 (run: one call, then `non_finite`), and the
  check of a step is one `detail` function for the loop and the walk, which mirrors the budget (B, Step 3).
- **S6** Adopted: one body, `detail::derivative_default` removed, the callable calling the same body (Public API).
  The spike's second run mirrors that body: bit for bit in seven types on the five toolchains.
- **S7** Adopted: the table lists 2421, 2473 and 2501 for `start` and 2448, 2489 and 2521 for `advance`, and a
  sentence says that `detail`'s free functions are out by the phase's boundary, not by D-17.
- **S8** Adopted: the comment of `Options` says to fill it by name because members may be added.
- **S9** Adopted: the formatter of `error` delegates to `detail::name`, so deriv has one switch.
- **S10** Noted in Q12 and B: the recommendation leaves one rule and takes `resolution` out of the return condition.

From the usage review:
- **U1** Adopted. The Summary and the Public API no longer claim `d(x) == derivative(fn, x, options)`; E states what
  holds. The alternative was built before the approval, as the review asked: with S long double the identity holds
  for every braced built-in step on the five toolchains, and Q2 recommends it. Its second counterexample, a braced
  multiprecision step, stands in every form built: D-14 does not hold there as written, which Q2 puts to the user.
- **U2** Adopted, with S7: the five lines are in the table, and each step greps for a declaration without a reason.
- **U3** Adopted: D says that a failed f' leaves no step and a failed f'' leaves Newton's step; `docs/roots/design.md`
  133-136 is in Step 3's list; a Halley test with a failed f'' is in Step 3's tests.
- **U4** Adopted. The review is right: from a guess the library returns `no_sign_change` nowhere (roots.hpp:927 is
  the bracket's validation, 3944-3955 `search`). The test reads "`not_converged`, `best` empty".
- **U5** Adopted, both parts: the callable runs the body, never the public overloads (E); the call operator is
  constrained, so a stored multiprecision step at a double x is rejected at the call. Both tests are in Step 4, and
  the spike's second run has them on the five toolchains.
- **U6** Adopted: B and the tests use the code's expression, `abs_error >= |value| / 4`.
- **U7** Adopted: the local is split in two, and a Step 1 test pins `non_finite` for a broken result of a method of
  one's own.
- **U8** Adopted: every step sweeps its header with `grep -n non_finite`, and the lines the review names are listed
  under Callers.
- **U9** Adopted: the comment of deriv's `Failure` states that `best` is filled exactly for `not_converged` and that
  its `abs_error` is then present, and the Summary's example tests `best` alone.
- **U10** Adopted: Q8 states the cost of the two error types of `integrate`. (Draft 3: the user's answer to Q8
  removes the cost; `integrate` has one error type.)
- **U11** Adopted: one `detail` function for the loop and the walk (with S5), and a generated test of the walk
  against the loop, with its seed printed (Step 3).
- **U12** Adopted in part: the note goes into `docs/deriv/design.md` (Step 4), and the Public API says where each
  form warns. Not adopted: a form that refuses a double step for a float x. It needs a member type other than
  `std::optional<T>`: locked by D-10 and D-12.
- **U13** Adopted. A run confirms what the review expected: `Options{.step = h}` does not deduce on any of the five
  toolchains. The comment of `Options` says to write `Options<T>{...}`.
- **U14** No change, as the review proposes: `r.error().reason == ...` is the price of a `Failure` that has no
  comparison with an `error`.

## The independent review

By Codex (gpt-6.1-sol, reasoning effort high, CLI 0.174.0, read-only) on 2026-12-17, in Plan 10.1-09, on the range
6210a6d..b916a82: the phase as pushed, whose changes of code lie in b7f398a..b916a82. Against this document,
`docs/design.md`, the three modules' `design.md` and the rules of `CLAUDE.md`, with the ten points the plan names
(the D-08 boundary, Ridders' `not_converged` and its `best`, roots' `best` and its bound, roots' filter, the fixed
rules' `Failure`, `TanhSinh`'s refusals, `derivative_of`'s options, the reasons, `root_epsilon`, and the rest of the
diff). The command, from the project root: `codex exec -s read-only --ephemeral --color never -o <file> "<prompt>"
< /dev/null`. Its output and the prompt are in `.scratch/phase10.1-codex/` (`codex_review.md`, `prompt.txt`;
git-ignored). Codex was told not to read `.scratch/`, `build/` or the phase's review reports and summaries. It ran
no build: both findings are derived from the source.

It reported two findings and found the ten points correct otherwise. Each finding was reproduced before anything
was decided, with GCC 16.1.0 under the tests' flags; the programs are beside the output (`c1.cpp`, `c1b.cpp`,
`c2.cpp`). The fixes were proposals for the user (Plan 10.1-09, Task 2): the record of the findings (b201750)
changed nothing under `include/` and no test.

**The user's decision** (2026-12-17, at the checkpoint of Plan 10.1-09): "adopt-and-push: C1(a), C2". C1 is adopted
in its form (a) and C2 as proposed; C1's form (b) is not adopted. Each finding below ends with what was done. These
are the only changes under `include/` of the close, and both are of comments: `git diff b916a82 abfc1e7 -- include`
changes no line outside a comment (17 lines of `roots.hpp` and `math.hpp`).

- **C1** (Codex's rank 1, medium; a defect of the code). **The claim:** the `abs_error` of roots' `Failure::best`
  can be less than the distance from `best->value` to the sign change. `detail::distance_bound` saturates at max
  (roots.hpp:740, 747), and both the seed (3415-3416) and each replacement in `detail::run` (3357-3367) take their
  bound from it, so a point more than max from the sign change gets max.
  **Reproduced**, in double with the default criteria, M the largest value:
  - Codex's case: fn(x) = (z - 1/2) / (3 - 2 z) with z = x / M, and NaN at 0. Its one sign change is at M / 2 (a
    `static_assert` on fn at the two neighbours of M / 2). `solve<Toms748>(fn, Bracket{-M, M})` returns `non_finite`
    with `best == Root{-M, M}` after 4 calls of fn (the two ends, 0, the method's first point), as Codex derived;
    the sign change is 3 M / 2 from -M. Brent, Ridders, RegulaFalsi, Illinois and AndersonBjorck give the same, after
    4 calls each; a method of one's own whose `start` fails gives it from the seed alone, after 3. Bisection gives
    `Root{0, M}`, which holds: its point is the midpoint.
  - The loop's replacement, apart from the seed: fn is -1 below -0.9 M and 1 above, NaN at 0; a method of one's own
    whose second step is the bracket [-M, 0.9 M] with the point at 0.9 M, and whose next `advance` fails. The
    result is `not_converged` with `best == Root{0.9 M, M}`, in a constant expression too (`static_assert`); the sign
    change is 1.8 M from the point.
  **Its extent.** It takes a checked bracket whose ends have opposite signs and lie more than max apart, with the
  point at an end. From the library's methods that is a bracket around 0 wider than max where fn(0) is not finite
  (zero first halves any other, roots.hpp:1007-1019, and T holds the width of a bracket of one sign), failing before
  the bracket has narrowed. No number of T bounds such a distance. The saturation is not this phase's, and is
  documented for a `Root`: "The bound saturates at max where the distance exceeds what T holds, which takes
  tolerances near max" (`solve`'s Accuracy, roots.hpp:3517; `distance_bound`'s comment, 695-701). What this phase
  added is a value that reaches it with any tolerance, and three sentences that say "bounds the distance" without
  the exception: `Failure`'s comment (177-178), `solve`'s Errors (3503-3506) and C of this document.
  **Proposed**, in two forms, both with a change under `include/`:
  - (a) Document the saturation, with no change of behaviour: one sentence in `Failure`'s comment and in `solve`'s
    Errors (comments), in `docs/roots/design.md` and in C: where the bracket's ends have opposite signs and lie more
    than max apart, `best`'s `abs_error` is max, the largest value of T, and no bound. Test, in
    `tests/test_roots_protocol.cpp` (`roots:protocol:best`): Codex's case pins `Root{-M, M}` for Brent, with a
    `static_assert` twin; a pin of the documented value, which passes before the change too.
  - (b) Make the bound true: where the ends have opposite signs and the bound saturates, `best` is `Root{0, the
    larger of |lower| and |upper|}`. 0 lies in the bracket, and its distance to either end is exact and at most max.
    This changes which point `best` holds there (Q5: the last checked step's point, or an end of the bracket), in
    `on_bracket` and in `run`. Tests: the two cases above expect `Root{0, M}`, and fail before the fix.
  Recommended: (a). It keeps the approved behaviour, is the rule a `Root` already documents, and the case needs fn
  not finite at 0 on a bracket wider than the largest value; (b) adds a branch in two places for it.
  **Decided:** form (a) adopted, fixed in 0530d1e and 8280976. 0530d1e is the test, in
  `tests/test_roots_protocol.cpp`: Codex's case with `solve<Brent>` gives `non_finite` with `best == Root{-M, M}`,
  as a `static_assert` and in the case `roots:protocol:best`, with `static_assert`s that fn is 0 at M / 2 and
  changes sign between the two doubles next to it, and that -M is the end with the smaller |fn|. It is a pin of the
  documented value and is labelled so: the behaviour is Step 2's, so it passed before the sentence was written; the
  expected `Failure` is derived by hand from the rule of C, and the sign change from the closed form. 8280976 is the
  sentence, in `Failure`'s comment and in `solve`'s Errors (comments only), in `docs/roots/design.md` and in C: the
  bound saturates at max as a `Root`'s does, and for a checked bracket whose ends lie more than max apart
  `abs_error` is max and no bound. In `Failure`'s comment the sentence stands beside the bound it qualifies, so the
  two sentences after it name their subjects where they said "It": "best is empty ..." and "A Failure is
  formattable ...". Nothing else of the comment changed. Form (b) not adopted: it would change Q5's approved
  behaviour, which point `best` holds, for a corner case.
- **C2** (Codex's rank 2, low; a defect of the documentation). **The claim:** the second axiom beside `nxx::real`
  (math.hpp:70-71; this document's approved text, Public API, math.hpp; `docs/design.md`, Real types) says "the
  result of an operation on negated operands is the negated result". For a product or a quotient that is false:
  negating both operands leaves the sign. What is meant, and what `BackwardRidders` uses, is that rounding is
  symmetric: the rounded value of -z is the negative of the rounded value of z.
  **Reproduced** by `static_assert`s: `(-1.0) * (-2.0) == 2.0` and `(-1.0) / (-2.0) == 0.5`, neither the negated
  result; and the property the mirrored call relies on (its points -x + k h against x - k h, deriv.hpp:1900-1909)
  holds for a sum and a difference whose result rounds: `(-0.1) + (-0.2) == -(0.1 + 0.2)`, `(-1.0) + 3 * 0.1 ==
  -(1.0 - 3 * 0.1)`. The code is right; the sentence is wrong.
  **Proposed:** the sentence becomes "Negation is exact, and rounding is symmetric: the rounded value of -z is the
  negative of the rounded value of z, so a sum or a difference of negated operands is the negated result.
  `BackwardRidders` differentiates fn(-t) on it.", in the comment of `nxx::real` (a comment under `include/`), in
  `docs/design.md` (Real types) and in this document's text of the axioms. No test: the axioms are documented and
  not tested (Q10); the docs build checks the comment. Recommended: adopt.
  **Decided:** adopted, fixed in abfc1e7: the sentence as proposed, in the comment of `nxx::real` (a comment only),
  in `docs/design.md` (Real types) and in this document's text of the axioms (Public API, math.hpp). No test (Q10).

**What Codex found correct** (read at b916a82; its own account, not checked again here beyond the steps' tests):
- The D-08 boundary in the three modules: the refusals of A come before fn with `best` empty, what the computation
  produces stays `non_finite`, and the documented clamps remain.
- Ridders: the walk and the loop share `check_step`, halve the step before in T, spend the same 32 levels, skip a
  step that overflows and stop at the resolution of x. A success has passed the trust test; `not_converged` holds
  the last untrusted result with its `abs_error`; the other reasons have `best` empty; `BackwardRidders` negates the
  value for odd N on both tracks.
- roots, apart from C1: `best` is kept before `advance`, survives a failed `advance` and a sign change left behind,
  and is replaced at each later checked step with a sign change; every reason from a method's `start` and `advance`
  passes through `reported`, the observers' wrappers included, and a filtered `invalid_step` keeps `best`; `search`
  never fills it.
- quadrature's fixed rules: `fixed_rule` requires exactly `std::expected<T, Failure<T>>`; `GaussLegendre`'s own
  failures have `best` empty; both `integrate` forms turn a rule's `best` or a value that is not finite into
  `non_finite` with `best` empty, for a < b and b < a.
- `TanhSinh`: the three refusals return `invalid_argument` before any sample, the observers report only a start
  that succeeded, and no later branch of the library returns `invalid_argument`.
- `derivative_of`: it copies the options and the decayed fn, keeps the stored fn's constness, is constrained on
  `std::convertible_to<S const &, T>`, keeps an empty step empty, and calls the one body, never the deprecated twin.
- The reasons: the 3 declarations of deriv, 31 of roots and 16 of quadrature that D-17 covers carry the table's
  strings.
- `root_epsilon`: the clause is on the template head, and the body is unchanged.
- The rest of the diff: no `throw`, `catch` or `noexcept` of the library's, no `auto` on an arithmetic expression,
  no unqualified internal call; the new tests' references are closed forms or the named prototypes.

**Not checked by Codex:** no build, test or compiler was run; the prototypes' references were not regenerated, the
cited works not read, and the algorithms the phase did not change not proved again.

## The source check

By `zotero-researcher` on 2026-12-17, at the phase's verification (`/gsd-verify-work 10.1`), depth "cited": the three
properties of T's arithmetic as `docs/design.md` (Real types) and the comment of `nxx::real` in `math.hpp` stated
them, and the three entries of `docs/references.bib` they cited. Six citations, each property cited to two works: one
confirmed (Higham's Theorem 2.5, the lemma), three right in substance with a condition or a place missing, two
unverifiable (the standard, for the first two properties).

What was read: Higham's first edition (SIAM 1996, Zotero VZ7YZTSU) and the Handbook of Floating-Point Arithmetic by
Muller et al. (2010, Zotero WCGMUXP5), both in the Zotero library; Sterbenz's pp. 13, 23 and 138 and his copyright
page, from a scan. What was not read: Higham's second edition (2002), which the texts cited and the library does not
hold; the clauses of IEEE 754-2019, which is not in the library and is sold by the IEEE (only the table of contents of
its ISO twin was seen). The report, `.planning/research/10.1-source-check.md`, stays in the git-ignored research
folder, because it quotes its sources.

**The user's decision on the citations** (2026-12-17, in the phase's `10.1-UAT.md`, under G-10.1-7): cite what the
library holds. Higham's first edition and Muller et al., both read by the check, replace Higham's second edition;
IEEE 754-2019 stays as the standard of the built-in types, with Muller et al., sec. 2.2 and 4.2, cited for what the
IEEE standards require; the entries whose cited places were read lose their UNVERIFIED note.

- **G-10.1-4** (major). **The claim:** rounding is symmetric, with no condition, and "The built-in types hold these
  (IEEE 754)" (the second property, in `docs/design.md` and in the comment of `nxx::real`). **The check:** symmetric
  rounding holds for rounding to nearest and toward zero, and not for rounding toward plus or minus infinity, where -z
  rounded upward is the negative of z rounded downward: Higham, 1st ed., Problem 2.7(2), p. 62, with its solution,
  p. 533; Muller et al., sec. 2.2, pp. 21-23, and eq. (8.2), p. 242. **The correction:** the second property names
  the modes that are symmetric and those that are not, and the built-in types are said to hold the three properties
  in the default rounding mode, round to nearest, and in round toward zero, not under `FE_UPWARD` or `FE_DOWNWARD`.
  **Done:** in `docs/design.md` in de28fb3, and in the comment of `nxx::real` (the second axiom and the two sentences
  on the built-in types) in 09764db.
- **G-10.1-5** (minor). **The claim:** Sterbenz's lemma, x - y exact for y / 2 <= x <= 2 y, is Sterbenz's Theorem
  4.3.1. **The check:** the page, 138, is right, but the theorem takes one order only, x >= y >= x / 2 >= 0; the
  two-sided form is its corollary, on the same page. Sterbenz assumes chopped arithmetic with at least one guard digit
  and an unbounded exponent range. Higham's Theorem 2.5 (1st ed., p. 50) is confirmed, with a guard digit and no
  underflow of x - y as its hypotheses. **The correction:** "Theorem 4.3.1 and its corollary, p. 138"; Higham's
  Theorem 2.5 gets its page, and Muller et al., sec. 4.2.1, Lemma 2, p. 122, is added. **Done:** in `docs/design.md`
  in de28fb3, and in the paragraph under `@par Reference` of `nxx::real` in 09764db.
- **G-10.1-6** (minor). **The claim:** multiplying and dividing by the radix are exact, short of overflow and
  underflow, cited to Higham's ch. 2. **The check:** ch. 2 implies it, by the form of the numbers (eq. (2.1), p. 40)
  and the definition of rounding (p. 42), and states it only for radix 2, in the solution of Problem 2.7(6), p. 534.
  Muller et al. state it, sec. 4.2.2, p. 124, and their footnote there shows what "no underflow" has to mean: a
  result no smaller in magnitude than the smallest normal number, since a subnormal result can be inexact even with
  gradual underflow. **The correction:** the property is cited to Muller et al., sec. 4.2.2, p. 124, with Higham's
  ch. 2 as the work that implies it; underflow is defined once, for the three properties, as a nonzero result
  smaller in magnitude than the smallest normal number. **Done:** in `docs/design.md` in de28fb3, and in the
  comment of `nxx::real` (its opening sentence and its `@par Reference`) in 09764db.
- **G-10.1-7** (minor). **The claim:** the places cited in Higham's second edition and in IEEE 754-2019 could be
  read; the three entries were UNVERIFIED. **The check:** neither work is in the Zotero library, so the check read
  Higham's first edition in place of the second, and the standard's clauses not at all; Sterbenz's fields agree with
  his copyright page. **The correction**, by the user's decision above: `docs/references.bib` gains
  `higham1996accuracy` and `muller2010handbook`, each with its `zotero_key`, their fields those of the Zotero records
  in the file's style, confirmed by Open Library's record of Higham's ISBN and Crossref's record of Muller's DOI (read
  again in Task 1: no difference); `higham2002accuracy` is removed; Sterbenz's entry loses its note and the
  standard's keeps it; `docs/design.md` cites Muller et al. for what the IEEE standards require. **Done:** in
  `docs/references.bib` and `docs/design.md` in de28fb3, and in the paragraph under `@par Reference` of `nxx::real`
  in 09764db. The standard's entry stays open: its clauses are unread.

**The comment of nxx::real**, proposed at the checkpoint of Plan 10.1-10 (a change under `include/`: proposed
first, written only after approval). **The user's reply** (2026-12-17): "approve", with no change of wording and the
checkpoint's seven defaults as proposed. The text below went into the header in 09764db, in its markup (namespaces
without code marks, root_epsilon() with its parentheses). It is kept here as approved; the code review of Plan
10.1-10 reworded two of its sentences since (the definition of underflow, the sentence on the built-in types), and
the text in force is the one under Public API, math.hpp, with its Comments. What differs from the text before: the
opening sentence says what underflow means, the second property gains a sentence on the rounding modes, the sentence
on the built-in types becomes two, and the reference paragraph cites the corollary, Muller et al. and Higham's first
edition. The assumed arithmetic as approved, in the markup of Public API, math.hpp:

> Beyond the syntax, the algorithms assume this arithmetic of T, short of overflow and of underflow, meaning a nonzero
> result smaller in magnitude than the smallest normal number:
> - Multiplying and dividing by `radix` are exact: only the exponent changes. The overflow checks of `nxx::deriv`
>   (is a + b within max, is q b within max) and `root_epsilon` rely on it.
> - Negation is exact, and rounding is symmetric: the rounded value of -z is the negative of the rounded value of z,
>   so a sum or a difference of negated operands is the negated result. Rounding to nearest (ties to even or away
>   from zero) and rounding toward zero are symmetric; rounding toward plus or minus infinity is not.
>   `BackwardRidders` differentiates fn(-t) on it.
> - A difference x - y with y / 2 <= x <= 2 y is exact (Sterbenz's lemma). The differences of `nxx::deriv` divide by
>   the distance between the points that were formed, and the distance bounds of `nxx::roots` rely on it.
>
> The built-in types hold these in the default rounding mode, round to nearest, and in round toward zero (IEEE 754).
> Under `FE_UPWARD` or `FE_DOWNWARD` their rounding is not symmetric: the rounded value of -z is then the negative of
> z rounded the other way. A type that breaks the first or the third still compiles, and its results lose the
> documented bounds; one whose rounding is not symmetric moves `BackwardRidders`' points by an ulp.

The paragraph under `@par Reference`:

> Sterbenz (1974), Floating-Point Computation, Theorem 4.3.1 and its corollary, p. 138: the lemma. Muller et al.
> (2010), Handbook of Floating-Point Arithmetic: sec. 2.2, rounding and the modes that are symmetric; sec. 4.2, the
> operations that are exact (scaling by a power of the radix, the lemma) and what the IEEE standards require of
> them. Higham (1996), Accuracy and Stability of Numerical Algorithms, ch. 2: floating-point numbers and their
> rounding; the lemma is its Theorem 2.5. IEEE Std 754-2019, IEEE Standard for Floating-Point Arithmetic: the
> standard of the built-in types.

**Not changed:**
- The implementation comment under the doc comment of `nxx::real`: it names where the code relies on each property
  and states none of the corrected conditions.
- The comment at the mirrored call in `deriv.hpp` ("Negation is exact and rounding symmetric"): it relies on the
  property as `nxx::real` states it.
- `docs/quadrature/design.md` and `tests/quadrature_check.hpp`, which cite Higham's second edition in prose for the
  running error analysis, a claim this check did not cover.

## Deferred

- The full compatibility policy (what is public, what may change in a minor version, the accuracy contracts): Phase
  13, with the versioning decision (D-16).
- A versioned inline namespace: rejected for 2.0 (D-15); one-way after a release.
- `derivative_of`'s second call operator taking fn(x) from the caller: stays in the backlog. It breaks no caller
  later: the callable's type is unspecified.
- `derivative_of<M, N, T>`, the factory with T named, which would take a braced multiprecision step (Q2).
- Thread safety and the version added in the public documentation: stays with the Doxygen pass in the backlog.
- Further members of `Options` (fn's noise level, Ridders' cap): the backlog; the name leaves room (D-10), and the
  comment's "fill it by name" keeps the addition from breaking a caller.
- A check that every public declaration returning `std::expected` carries a nodiscard reason, for example in
  `cmake/lint.py` (Q9).
- quadrature: a filter on the reason a method or rule of one's own returns, as roots has in `invalid_step` (Q8).
  `invalid_argument` would be allowed from `start` only; from `advance`, `settle` or `apply` it would become
  `non_finite` with `best` empty, so that "`invalid_argument`: fn was not called" held for every method. Until then
  the reason passes through unchanged and the protocol's text states the rule. In the backlog (Errors).
- Tests of the axioms for the multiprecision types, with references in the same radix: `cpp_dec_float_100` for the
  decimal type, `cpp_bin_float_50` for the built-in types, operands away from min() (Q10, N6).
- The `detail` wrappers' attributes and the other internal findings of the review: Phase 10.2.
- Backlog entries this phase closes, removed at the close: Errors (a bad argument as its own entry); Derivatives,
  "For derivative_of ... a step or scale" (D-14); the design-guide conformance items promoted to this phase.
