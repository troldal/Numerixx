# Design: derivatives (`nxx::deriv`)

Decisions in force for `nxx::deriv`. Each one says why; change it here before changing the code. What holds for every
module (the library, real types, the general test rules) is in `docs/design.md`; the phases are in `.planning/`
(before GSD: `.planning/milestones/pre-gsd-plan.md`).

## Derivatives (`deriv.hpp`)

- One entry point, `derivative<M, N>(fn, x, options)`, for every method M (the stencils, `Ridders`, `PHASE3_API.md`,
  and its one-sided forms `ForwardRidders` and `BackwardRidders`, `PHASE5_API.md`) and every derivative order N from
  1 to 4 (`PHASE4_API.md`); N defaults to 1, so `derivative<M>` is unchanged. The method concept `detail::method` is
  closed (`stencil<M> || extrapolation<M>`), not a trait users could specialise.
- The options are `Options<T>`, an aggregate with one member, `std::optional<T> step`, filled by name at the call:
  `derivative(fn, x, {.step = h})`; an empty step, and no third argument, is `default_step<M, N>(x)`
  (`docs/PHASE10.1_API.md`, D-10 to D-12). The name leaves room for further members, so it is never initialised by
  position. The step is no positional argument (D-13): removed, not deprecated, since no release shipped it, and
  `derivative(fn, 1e-5, 1.0)` had the step and the point in an order nothing checked. One body,
  `detail::derivative_with_options`, is behind the public overload, its twin for a coarse type (below) and
  `derivative_of`'s callable: it checks x, takes the given step or `default_step<M, N>(x)`, and calls
  `detail::derivative_with_step`, which checks the step and dispatches once with `if constexpr`.
- The order is an integer or the scoped enum `order` (`order::second`, user decision), so the parameter is `auto N`:
  a scoped enum does not convert to `int`. `detail::valid_order<N>` accepts any integer type except `bool`, and
  `order`, from 1 to 4; it is converted to `int` once, below the public overloads. The cap is 4 (user decision): the
  textbook tables stop there, and the accuracy is already about 1e-4 for f'''' with `Central<2>` in double.
- A derivative above the first in a type whose epsilon is above 1e-7 (float; tested with integers,
  `radix^(digits-1) < 10^7`) warns at compile time, for every method (user decisions: f'''' in Phase 4, f'' and f'''
  added in Phase 5, since float is not a good type for derivatives above the first). The median relative errors in
  float are 4e-4 to 2e-2 for f'' to f'''' with `Central<2>`, and 1e-5 to 1e-3 with `Ridders`. The mechanism is a twin
  of the public overload, additionally constrained by `detail::noisy` and marked `[[deprecated]]`, which subsumption
  selects; a
  deprecated helper inside the body was rejected, because its warning is reported inside the header, so a pragma at
  the call cannot silence it, and GCC and MSVC suppress it for a system-header include. `NUMERIXX_NO_PRECISION_WARNING`
  turns it off; it must be defined alike in every translation unit.
- Every method returns `std::expected<Estimate<T>, Failure<T>>`, `Estimate<T> = {value, std::optional<T> abs_error}`
  and, since Phase 10.1, `Failure<T> = {error reason, std::optional<Estimate<T>> best}`: one return type for every
  method (user decision). The stencils leave `abs_error` empty, because a stencil can only bound
  its truncation error with extra evaluations, and the rounding part alone would mislead. `Estimate` converts
  implicitly to T (user decision); it stays an aggregate. Restricting the conversion to T exactly (a deleted
  conversion template) would stop `if (*r)` and `int n = *r`, but makes `r == 6.0` ambiguous on Clang, so it was not
  done. The defaulted `==` compares both members; without it, `==` would compare only the values, through the
  conversion.
- Stencils are the class templates `Central<P>` (even P, 2 to 10), `Forward<P>` and `Backward<P>` (1 to 6), the first
  template argument of `derivative`, defaulting to `Central<2>` (`PHASE2_API.md`). P is the accuracy order, the O(h^P)
  of the error, not the number of points: for the N-th derivative `Central<P>` has P + N - 1 nodes (without 0 for odd
  N), the one-sided rules P + N. They are empty tags; their tables are internal (`detail::make_table<N>`), because no
  current use needs user-written stencils. The caps are the same for every N and are design decisions, not measured
  limits: by the model's exponent alone, `Central<12>` would cut the error of f' by a factor of about 1.7 in double and
  about 5 in a 50-digit type, and the one-sided rounding factor `S = sum |w| / den`, 27.7 at P = 6 for f' (4019 for f''''), grows about as
  fast as the order pays (`Forward<7>` would lower the best error for f' by about 14 %, `Forward<8>` not at all).
- The weights of every rule come from one consteval generator, the Lagrange formula
  `w_k = N! [t^N] prod_{j != k} (t - n_j) / (n_k - n_j)` (Burden et al.), in exact long long arithmetic over one common
  denominator; each family only supplies its nodes. It replaced the Phase 2 closed forms, which it reproduces bit for
  bit (checked once when it was introduced): the one-sided rules of higher orders have no short closed form, so one
  generator builds every family and order. Every value must fit 24 bits, exact in float (the largest numerator is
  6,222,216), or constant evaluation fails.
- `error` has three entries (Phase 10.1; the rule for every module is in `docs/design.md`, Errors).
  `invalid_argument`: an argument was refused before fn was called: x is not finite, the step is not positive and
  finite, a stencil's step is below the resolution of x, an initial step of an extrapolation method leaves fewer
  than two consecutive levels, or a point `x + k h` would lie beyond the largest value. `non_finite`: the
  computation produced a number that is not finite: fn returned an infinite or NaN value, or a difference, term, sum
  or quotient would overflow. `not_converged`: an extrapolation method ran out of levels, or met the resolution of
  x, before a result passed its trust test; `Failure::best` holds the last one, and the stencils never return it.
  Until Phase 10.1 the one entry was `non_finite`, whose documentation reserved more values and said that a listed
  cause may move to a new one; the refusals moved. `std::formatter<error>` writes the enumerator's name, and the
  formatter of `Failure` the name of its reason; they are in `deriv.hpp`, which therefore includes
  `<format>` (measured on a minimal file: 0.22 to 0.56 s on GCC 16, 0.32 to 0.61 s on MSVC; free where the caller
  prints anyway). Splitting `non_finite` further, a value of fn from an overflow, is deferred until a use needs to
  tell them apart. A step that is not
  positive and finite was first a precondition (`assert`); it is now validated, because
  `derivative` is the public boundary and a step is often computed from data: under `NDEBUG` the assert vanished,
  and then `Forward<1>` with a negative step returned a backward difference (`Backward<1>` a forward one), a step
  of -inf made the two-node rules call fn at infinite points, and in a constant expression a bad step was a
  compile error, not a value. One comparison per call.
- Failures are detected before the arithmetic that would produce them: with `K = max |node|` and `Q = max(2K, den)`,
  the input check `h <= max / 2Q` and `|x| <= max - Q h` keeps every point at least about `K h` below max and the
  divisor finite (for `Central<2>`, Q = 2: `h <= max/4`, `|x| <= max - 2h`). The margin matters: with Q = K, rounding
  could tie a point up to infinity one ulp below max. A zero distance is rejected (with more nodes, `x + h == x` or
  `x - h == x`: at a power of the radix the spacing differs on the two sides), and each of fn's values is checked
  before it is combined. So fn is only called at finite points, and failures are error values in constant
  expressions too (GCC rejects floating-point overflow and NaN in constant evaluation, Clang NaN and division by zero).
  Differences, terms and partial sums are checked before they are formed (`sum_fits`, which decides a + b by
  a / radix + b / radix, exact; and |f_k| <= max / |numerator| before each term), so neither the NaN of inf - inf nor
  an overflow before the final quotient is ever formed; the second difference also checks its one-sided quotients,
  conservatively (|a| / max < b / 2). A term c f_k is decided exactly (`product_fits`: below fl(max / |c|) it fits,
  above it does not, and the tie by the scaled product, exact like `sum_fits`). The divisions by `den * h` and h are
  ordered so that none underflows spuriously (h first when `den * h > 1 > h`). The rounding of a value of fn is
  `eps |f|`, but at least `denorm_min` for a nonzero subnormal value, where rounding is absolute. The exception is an overflow of the final quotient (or of the repeated divisions
  by h for N >= 2), which is checked afterwards: guarding it exactly needs overflow tests accurate to the last unit, so
  in constant evaluation on GCC it is a compile error rather than an error value. Overflow is detected, not avoided:
  halving the operands would make it impossible, but halving is not exact in decimal types and a step near max has no
  numerical meaning.
- `fn` must be invocable with `T const &` and return T, not an expression (`nxx::detail::value_of`, `docs/design.md`:
  for a class type T, T or a built-in type; for a built-in T, anything convertible to T); the result
  is converted with `static_cast<T>` before any arithmetic, so the library's own expressions do not escape. An
  expression returned by fn would already refer to fn's destroyed locals, which the conversion cannot repair, hence
  the rule. Every call is
  `std::invoke(fn, point)` with `point` a `T const` lvalue, exactly what the constraint promises: member-function
  pointers work, and so do callables that reject rvalues.
- The one body rejects a non-finite x before it takes or computes the step, so that it is an error value in
  constant expressions too: the default step would be NaN or infinite, and Clang rejects arithmetic that produces a
  NaN at compile time.
- **Under MSVC cl, a float x at the largest value is a compile error in a constant expression**, where it is
  `invalid_argument` at run time and on the other compilers (found 2026-12-17, cl 19.52; not worked around). cl's
  constant evaluator forms a float sum in double and calls a result beyond the largest float an overflow (C4056,
  then C2131), though the float sum rounds to the largest float: `FLT_MAX + 2^75`, which a double holds exactly, is
  rejected, and `FLT_MAX + 2^74`, which rounds to `FLT_MAX` in double, is not; at run time cl's float sum is
  `FLT_MAX` (run with 2^90). A point `x + k h` is such a sum when x is the largest float or its negative, k h points
  outward and is 2^75 or more, and the step still passes the overflow check (`q h` below 2^103, half an ulp of the
  largest float, so that `max - q h` rounds to max). It was reproduced for a stencil (`Central<2>` with h = 2^90)
  and for the walk of Ridders' levels (`ForwardRidders` with the default step); double has no wider type to be
  evaluated in and is not affected. The header is unchanged: a point is formed in several places, and a rule that
  refused x at the largest value would be a change of behaviour for every type. The tests leave these calls to
  their run-time cases under cl (`deriv_check::evaluates_at_largest`).
- The options parameter is `std::type_identity_t<Options<T>> const &`, a non-deduced context, so `T` is deduced from
  `x` alone and a braced `double` step converts to a multiprecision `T`.
- **The trait is around the whole of `Options<T>`**, on the public overload and on its twin. It is the same type as
  `Options<std::type_identity_t<T>>`, the form of quadrature's `Criteria` parameter and of the approved document,
  and as much a non-deduced context; the constraints and the subsumption are unchanged. With the trait inside, MSVC
  cl 19.52 does not order the overload and its twin once the options are given: every call above f' in float with a
  third argument was an ambiguous call there (C2668). GCC 16, Clang 23 and clang-cl 22 accept both spellings (the
  reduced case). A fallback for cl, by the user's decision of 2026-12-17; the reduced case and its five variants
  are in `docs/PHASE10.1_API.md`, Step 4.
- **A float step is given as a float** (`{.step = 1e-3f}`). A `double` literal for a float step narrows inside
  `<optional>`, which MSVC cl reports (C4244, an error under its warnings-as-errors) and the other four compilers
  do not, where the positional step warned on all five. A form that refused a `double` step for a float x would need
  a member type other than `std::optional<T>`, which D-10 locks. `derivative_of(f, {.step = 1e-3})` warns nowhere:
  the step is stored in S and converted explicitly (below).
- Two-node rules (`Central<2>`, `Forward<1>`, `Backward<1>`, f' only) divide by the distance between the points
  actually evaluated, `x_hi - x_lo`, rather than by `(hi - lo) h`, so `Central<2>` is the Phase 1 central difference
  bit for bit. `Central<2>` for f'' likewise uses the actual offsets, `((f+ - f0) / h+ - (f0 - f-) / h-) /
  ((h+ + h-) / 2)`, exact for quadratics whatever the rounding of the points (the offsets are exact for h <= |x|, by
  Sterbenz's lemma); with the nominal step the Ridders prototype's worst case for float was 8.7 against 1.4 times the
  estimate. Rules with more nodes divide the weighted sum once by `den * h`, then N - 1 more times by h, never by h^N
  (h^4 underflows below 1.2e-77): dividing by the outer-node distance corrects only the outer-node rounding, which for
  more than two weights enlarges the error (4x for `Central<4>`); the divisions keep polynomial results exact for
  dyadic x and h, and cannot overflow spuriously. Neighbouring points must differ (at h near 0.6 ulp(x), x + h and
  x + 2h coincide), and a rule whose integer weights T cannot hold exactly (radix^digits not above the largest value)
  is rejected by the constraint `detail::exact_weights` of `derivative`, so that a requires-expression sees it; an
  extrapolation method is checked against the table of its base stencil (`detail::base<M>`).
- The default step is `eps^(1/(p+N)) * max(|x|, 1)` for a rule of order p and the N-th derivative. It balances
  truncation error (O(h^p)) against rounding error (O(eps / h^N)) when fn varies on a scale of `max(|x|, 1)`, giving an
  error of about `eps^(p/(p+N))`. The constant `(N S / (p C))^(1/(p+N))` is left out. For f' it lies between 1.4 and 2.0
  and costs at most a factor of about 1.6 (1.63 for `Central<10>`); for higher orders it costs more by the model (3.5
  for `Central<2>` and f'', 11 for f''''), but on test functions that vary faster than `max(|x|, 1)` half the default
  step was better for every order, f' included, so one convention is kept for all N. Callers pass a step when fn varies
  faster; the sensitivity grows with N.
- `default_step<M, N>(x)` returns the step that `derivative<M, N>(fn, x)` uses (for an extrapolation method, the
  initial step), so a
  caller can repeat a rule at 2h and h/2 or apply it by hand without rebuilding the formula. A call without a step
  takes it from this function, so the call and the one with `{.step = default_step<M, N>(x)}` give the same result
  for every x: a non-finite x gives `invalid_argument` from both.
- The two-point difference is one helper, `detail::difference`, returning the value and the values and spacing for the
  rounding floor `(eps |f_lo| + eps |f_hi|) / (x_hi - x_lo)`; the two-node stencils and every f' Ridders level use it,
  as `detail::second_difference` serves `Central<2>` for f'' and the f'' Ridders levels. Their arithmetic is split from
  the evaluation (`difference_of`, `second_difference_of`), so that the forward levels, which have fn(x) already, use
  the same checks.
- **The internal contracts of `detail`** (Phase 10.2, Step 2; the call sites and the user's answers are in
  `docs/deriv/PHASE10.2_API.md`, The findings, Q4 and Q5). Three documented preconditions are asserted, since only a
  mistake in this header can break them: `saturating_quotient(a, b)` asserts a >= 0 and b > 0, `product_fits(a, b)`
  b >= 1, and `divide_by_powers(a, dh, h)` dh > 0. No input of a public call reaches them with the condition false,
  because every caller divides a non-negative rounding error, distance or magnitude by a step that is positive:
  `derivative_with_step` refuses a step that is not positive and finite before a stencil runs, `check_step` refuses
  h <= 0 and coinciding points before a Ridders level, a difference reaches the floor only after its values were
  checked finite, and `product_fits` is called only with b > 1 or with a weight's magnitude, an integer >= 1. No
  caller also checks what a function asserts (B9). The integer-only functions (`name(error)`, `valid_central`,
  `valid_one_sided`, `holds_integers`, `coarse`, `factorial`, `largest_node`, `reach`) are `noexcept`: they call no fn
  and no operation of T, so they cannot throw; `holds_integers` and `factorial` have narrow contracts but run only in
  constant evaluation (Q4), and `tests/test_deriv.cpp` pins each `noexcept` with a static_assert. Aggregates are
  built by designated initialisers that name every member, an empty `abs_error` as `std::nullopt`. An error
  propagates by `transform` (where the success path only wraps the value) or `and_then` (where a quotient can still
  overflow), with fn called before each chain and never captured. The folds are `std::ranges::fold_left`, the stencil's
  check of neighbouring points is `std::ranges::adjacent_find`, and `check_step` keeps its loop, with a comment on why
  it ends (Q5).

## A derivative as a callable (`derivative_of`)

Added for `nxx::roots`' Newton and Halley (roots Milestone 2, Phase 3; `docs/roots/PHASE3_API.md`, user decisions
P1, P4, P5).
- `derivative_of<M, N>(fn)` returns a callable whose call at x is `derivative<M, N>(fn, x)` with the default step,
  bit for bit. Its type is unspecified (`detail::DerivativeOf<M, N, G, S>`), as `std::bind_front`'s, so a second call
  operator (one that shares fn(x) with the caller) could be added later without a break.
- It holds a decayed copy of fn, so it cannot dangle; `std::ref(fn)` shares a large or stateful fn. The call operator
  has an explicit object parameter, so fn is called with the callable's constness, as `std::bind_front`'s result
  calls its target: a `mutable` fn's copy is callable through a non-const callable only.
- The call operator's constraint states `derivative`'s conditions (`callable` of fn as stored, `exact_weights`)
  instead of naming `derivative`, whose overload resolution would select the deprecated twin for float above f'.
- No precision warning: the type is known only where an algorithm calls the callable, inside a header, where a pragma
  at the user's line cannot silence it and a system-header include hides it (the reasons for the twin overloads). The
  documentation states float's accuracy above f'. A spike showed the call operator warning-free on all five
  toolchains with warnings as errors.
- **A step of one's own goes in the options**, `derivative_of<M, N>(fn, options)` (`docs/PHASE10.1_API.md`, D-14,
  Q2 and Behaviour E; before, a lambda around the positional call). The callable stores a copy of fn and of an
  `Options<S>`. S is the argument of an `Options<S>` the caller passes, and `long double` for a braced list or none:
  the factory cannot know the type of x, and `long double` holds a braced step of every built-in type exactly. So
  there are two spellings: `Options<T>{.step = h}` is the general one, for every type, a multiprecision step
  included, and stores the step in T; the braced `{.step = h}` is the shorthand for a step of a built-in type. A
  braced multiprecision step does not compile.
- The call at x of type T is `derivative<M, N>(fn, x, {.step = T(h)})` for the stored step h, an empty step staying
  empty, bit for bit: it runs the one body, never the public overloads (the bullet on the constraint, above). Beside
  `derivative`'s two conditions the call operator requires `std::convertible_to<S const &, T>`, and it converts the
  step explicitly. So it compiles exactly when `derivative(fn, x, {.step = s})` with an s of type S does, the failure
  appears at the call, and no step is narrowed unless the caller named a narrower type; the explicit conversion
  keeps a narrowing one (a `long double` step at a float x) from warning inside the header.
- The same constraint holds where no options were given, since S is `long double` then too: for a T that a
  `long double` does not convert to implicitly, the caller names the type, `derivative_of(fn, Options<T>{})`
  (tests/test_deriv_callables.cpp).

## Ridders (`derivative<Ridders>`, `ForwardRidders`, `BackwardRidders`)

The specification, with the evidence for each rule and constant, is `PHASE3_API.md` ("Algorithm" and "The
constants"); the code is implemented from Ridders (1982) and Richardson extrapolation, not from Numerical Recipes.
In short (for every order N, `PHASE4_API.md`; the one-sided forms and the restart rule, `PHASE5_API.md`):
- The base is the `Central<2>` rule of order N (an even error expansion for every N): the difference and the second
  difference above for N = 1 and 2, the nominal-step rules for N = 3 and 4, whose floor is
  `eps sum |w_k| |f_k| / (den h^N)` plus the rounding of the points, `eps/2 (|x| + 2h) |f'| sum |w_k| / (den h^N)`
  with f' from the values at x +- h, each saturated at every division (without the second part, f''' of exp(10x) on
  [1, 3] was covered in 96.3% of the prototype's cases, with it 99.0%). fn(x), part of the base for even N, is evaluated
  once and kept across restarts; if it is not finite, the result is `non_finite` after one evaluation.
- Rules at `h_start / 2^i`, in a tableau in Burden's difference form (Burden et al., *Numerical Analysis*, 10th ed.,
  Section 4.2, p. 186), keeping only the previous row. Two properties of the form are the project's own findings
  (`docs/deriv/PHASE3_API.md`, Algorithm, Tableau): it is exact for equal parents, and for parents of the same sign it
  does not overflow where the product form's `r a` did (float, j = 7, f' near 2^115). A difference of parents of
  opposite sign can exceed max, so `extrapolate_row` checks the difference and the entry before it forms them, and
  where one would exceed max the tableau is discarded. The two rows hold `Level<T>`, each entry's value with its
  floor; they are filled from `T(0)`, so T need not be default-constructible.
- Each extrapolated entry's estimate is its change from its diagonal parent, floored at the rounding floor; the result
  is the best entry, with `abs_error = max(its estimate, |best - latest diagonal|)`.
- Stops on exact agreement with the diagonal parent, after two levels without improvement, at the resolution of x
  (checked after the overflow check, with q = 2 for N <= 2 and 4 for N >= 3, so x +- h and x +- 2h are only formed when
  finite; for N >= 3 the inner and outer points must also differ), or after 32 attempted levels (at most 64, 65, 128
  and 129 evaluations for N = 1 to 4).
- Restarts below the failing step when a level fails (fn not finite, a non-finite entry, the overflow check), and,
  when the result is untrusted (`4 abs_error >= |value|` and `abs_error > 64 floor`), below the smallest step the
  tableau tried; the restart discards the tableau, the best entry and the stall counter. Until Phase 5 the untrusted
  restart started at half the previous initial step: it re-evaluated the same large steps, and the levels ran out
  before the step reached fn's scale, so poles 1e-3 and 1e-4 from x (finite on both sides) left f'' to f'''' off by
  1 to 11 times with an estimate that did not cover it. No step is skipped (the steps are still `h0 / 2^k`); a case
  the slower descent handled can lose up to 8 times in accuracy, and restarts overlapping one or two levels did worse
  on every measure.
- The default initial step is `max(|x|, 1) / 32` for f' and `max(|x|, 1) / 4` for N >= 2: the base's rounding grows
  as 1/h^N, so a larger start pays (for f'' 1.6 times as accurate as s/8 and 7 times as s/32).
- The nearest point where fn is not finite must be at least about `2^-34 max(|x|, 1)` from x for f' and `2^-31` for
  f'' to f'''' (the 32 levels, less those a result needs); with the restart rule above this holds for poles too.

Failures, since Phase 10.1 (`docs/PHASE10.1_API.md`, Step 3, Behaviours A and B):
- **`Failure<T>` and `best` (D-01, D-02).** `detail::ridders` returns the Failure itself, since it owns the `best`;
  a stencil reports a reason alone, and its `best` is always empty. `best` is filled exactly when the reason is
  `not_converged`, and its `abs_error` is present.
- **One check of a step, and the walk before fn (Q3).** `detail::check_step` says whether a level can be formed at a
  step: the step is positive, its points fit below the largest value, and neighbouring points differ. The level loop
  uses it, and so does `detail::allows_two_levels`, which walks the steps the loop would try before fn is called. A
  step that leaves no two consecutive levels is `invalid_argument` after no call of fn, for every order and base;
  before, it was `non_finite` after up to two calls. `non_finite` is then reached only through a value of fn or an
  overflow of the computation.
- **Every untrusted result is `not_converged` (Q12).** The trust test is unchanged. A result that fails it is kept as
  the last untrusted one, and when the levels run out, a later tableau cannot form two levels, or the tableau met
  the resolution of x, it is returned as `not_converged` with that result in `best`. Before, it was a success, and
  the resolution of x made an untrusted result final: on the Heaviside step at 1 the outcome would then alternate
  between a success and a failure as the initial step halves (2^-39 and 2^-40), so the one rule is that every
  success has passed the trust test.
- **`BackwardRidders` negates `best` for an odd order**, as it negates a result, through `.transform_error`.
- **No successful run that passed the trust test changed.** A scratch harness (2026-12-17, GCC 16, not committed) ran
  the 161 inputs of the Ridders tests at 6210a6d against that header and the new one, reading each old success's
  trust test from the old header itself: the 136 that passed it are successes, bit for bit; the 7 that did not are
  `not_converged` with a `best` equal to the old result, bit for bit; of the 18 old failures, 9 are
  `invalid_argument` and 9 `non_finite`.

One driver, `detail::ridders<S, N>`, serves all three methods, on the base stencil S = `detail::base<M>`: `Central<2>`
for `Ridders`, `Forward<1>` for the one-sided methods (user decision, from the study in `PHASE5_API.md`). The reach
for the overflow check (`detail::reach`, shared with the stencils), whether fn(x) is needed, and the points that must
differ follow from S's table. Two things are chosen by S:
- The column factor: 4^j for the even central expansion (Burden et al., *Numerical Analysis*, 10th ed., Section 4.2,
  p. 186, the general formula), 2^j for the forward rule, whose error has every power of h: p. 184 prints the first
  such column, and the further columns follow by the same step.
- The floor of an entry: centrally the newest level's, as tuned in Phase 3; one-sided it is carried through the
  tableau, `(r floor(i, j-1) + floor(i-1, j-1)) / (r - 1)`, saturating (`detail::propagated_floor`), exactly
  `sum |c_k| floor_k` since the coefficients alternate. Columns divided by 2^j - 1 amplify the newest level's rounding
  about 3.5 times rather than 1.4: with the level's floor the prototype's forward f' was covered in 97.5% of the cases
  (worst 8.9 times the estimate), with the propagated one in 99.4% (worst 2.6). For `Ridders` it would change nearly
  every estimate for a small gain, so it was not adopted there.

The shape of the code (Phase 10.2, Step 3; `docs/deriv/PHASE10.2_API.md`, The internal design, with the user's
answers Q1 and Q10):
- **A state and one action.** After the refusal before fn and the one evaluation of fn(x), `detail::ridders` builds a
  `RiddersState<T>` and runs one `while` loop that calls `detail::advance<S, N>(fn, x, f0, s)` until a tableau gives a
  result that passes the trust test or the budget is spent. Each pass spends one of the 32 levels or, at the
  resolution of x, sets the budget to 0, so the loop ends after at most 32 passes. The state holds what changes from
  level to level: the two rows (`std::array<Level<T>, 32>`); the next step (every step is half the one tried before
  it, so no first step of a tableau is kept); the budget; the tableau's best entry, a `Candidate<T>` with its value,
  estimate and floor; the last diagonal entry; the stall count; and the last untrusted result. x and fn(x) are
  arguments of the action, since they do not change. The action tries one level with four helpers, one for each step
  of the method: `extrapolate_row` (the row), `scan_row` (the best entry and the stall), `end_tableau` (the
  disagreement with the diagonal and the trust test) and `start_tableau` (a new tableau below the last step tried,
  for both ways to one). `check_step` and `allows_two_levels` derive the rule's constants from S and N, in
  `static constexpr` locals of `check_step`: MSVC cl evaluates a function's `constexpr` locals again on each call in
  constant evaluation, and the walk's up to 32 calls then exceeded its step limit (the user's choice, 2026-12-18;
  `docs/deriv/PHASE10.2_API.md`, The action and its helpers). The idea is
  that of the Elm architecture as Lager uses it, a model changed only by an update applied to an action, here written
  by hand, with no dependency, and updated in place through a reference; Lager's Architecture page
  (https://sinusoid.es/lager/architecture.html) describes its model, action and update. quadrature's Romberg method
  has the same form. The five flags that steered the old nested loops, the nested loops
  themselves and the suppression of the cognitive-complexity check went.
- **One place sets an entry's floor**: `extrapolate_row`, by `if constexpr` on the base, the newest level's floor
  centrally and `propagated_floor` one-sided; the scan reads the row's own floor for both bases. Central Ridders no
  longer computes the propagated floors it never read.
- **Bit for bit.** Every floating-point expression moved as it stood. A differential run (2026-12-18, GCC 16, a Debug
  build with the asserts on) compared the header of 4a12dc0, the header after Step 2 and the new one on 560,976
  generated cases: the three methods at f' to f'''', the six real types, five regimes of x and h (any finite x and h,
  h near the resolution of x, x in the highest binades, an ordinary x with the default step and with a given step)
  and nine functions that reach every path, with fixed cases (the Heaviside step at 0, the tableau that the budget
  ends, the two functions whose entries exceed max, and fn throwing at its k-th call). The outcome, the value and
  `abs_error` (`best`'s for `not_converged`), the count of fn's calls and a hash of fn's arguments in order were
  identical in every case: 371,824 successes, 4,453 `not_converged`, 34,561 `non_finite`, 148,104
  `invalid_argument`, and 2,034 where fn threw and the exception passed through. Copies with one deliberate change
  were each flagged: of the old header, a budget of 31 levels (14,242 cases), the trust test's divisor 32 for 64
  (2,367) or 8 for 4 (391), and the restart after a non-finite level at a quarter of the step (103,143) or at the same
  step (104,021); of the new one, no end of the tableau where the budget is spent (88), the propagated floor used
  centrally (63,289), one level of stall for two (153,304), and `<=` for `<` in the best entry's comparison (14,484).
  A copy that counts the stall at a tableau's first level is not flagged, and cannot be: the second level always
  stores an entry and resets the count. The harness lived in the git-ignored `.scratch/phase10.2-ridders-diff/` and
  is not in the repository; no expected value of a test comes from it.

The one-sided methods:
- The forward levels follow the central conventions: the actual distance for f', the second difference on the actual
  offsets of x, x + h, x + 2h for f'', and the nominal step with the node-rounding term, `eps/2 (|x| + N h) |f'|`, for
  f''' and f''''. fn(x) is evaluated once per call. Cost: at most 33, 65, 97 and 129 evaluations.
- `BackwardRidders` runs the forward driver on `fn(-t)` at `-x` and negates odd orders: negation is exact, so fn
  receives exactly `x - k h`, and the mirror holds by construction. A `Backward<1>` table would sum from `x - N h` and
  round differently.
- The initial step is `max(|x|, 1) / 32` for every N (`detail::one_sided_divisor`): the rules reach N h, and s/32 was
  the more accurate of the two starts without gross errors for f' to f''', and the best for f''''.
- Their reach from the default step: fn must vary on a scale of at least about `2^-30 max(|x|, 1)` (sqrt or log at
  1e-9 from 0). Closer, the levels run out and the result is wrong: either `not_converged`, with an estimate of at
  least |value| / 4 in `best` (until Phase 10.1 a success, flagged by that estimate), or, as measured for f' of sqrt,
  log and cbrt near 0, a success within about twice its estimate (sqrt at 1e-11
  from 0: 7% off, estimate 11%; at 2^-39: 33% off, estimate 15%; log at 2^-37: error 0.224, estimate 0.193; 215
  unflagged results of 828, at worst 2.2 times). Corrected 2026-11-10 (the manual's Phase 9 review, the book's U-17):
  the old text said every such result was flagged.
- Inside the reach, a pole just ahead of x, within the span the rule samples, can make f'''' wrong without the flag:
  on 1/(t - a) at 0, a from 1e-9 to 1e-1, 9 of 4000 results about 60 times the derivative, the error 4.3 to 4.9 times
  the estimate (a resonance of the nodes with the pole; the book's R3-numerics-01, reproduced 2026-11-10). f' to f'''
  and poles behind x had none. Documented in the header, not fixed.
- They are less accurate than `Ridders` (medians 2e-13, 1e-10, 4e-8 and 2e-6 for f' to f'''' in double, against 1e-14
  to 7e-10), and for fn defined on one side only: where both sides exist, `Ridders` is usually better; close to a NaN
  edge either can be (the manual's near-edge table: `ForwardRidders` 1e-13 against `Ridders`' 2e-10 at 1e-10).

## Tests

- `derivative_of` (`tests/test_deriv_of.cpp`, `deriv:of:*`): the same result as `derivative`, bit for bit, for
  `Central<2>` (f' and `order::second`) and `Ridders` (its error estimate passed through), in constant evaluation and
  at run time, one multiprecision case; the copy, `std::ref`, the constness and the constraint (also for the narrow
  types of `test_deriv_callables.cpp`).

- Failures (Phase 10.1): a refusal is checked as `invalid_argument` with an empty `best` and no call of fn, at run
  time with an fn that counts its calls and in a `static_assert` with one a constant expression cannot call
  (`tests/deriv_check.hpp`), in the six real types. `not_converged` is checked on functions whose tableau has a
  closed form (the Heaviside step: each level twice the one before, `best` 7/3 of a level), with the count of calls
  derived from the levels, and against the prototype for log at 1e-12. A generated case compares the walk before fn
  with the level loop.
- Ridders: the actual error must be within 6 times the estimate, and the estimate within twice the independent
  Python prototype's value for the case (for the multiprecision types, which the prototype does not model, twice the
  first C++ run's: a regression baseline, as the test rule in CLAUDE.md allows, labelled with its commit). The Phase 5
  prototype (`.scratch/onesided/ridders5.py`) reproduces the C++ results of both bases for double bit for bit
  (28,000 cases). The one-sided methods' multiprecision tests check coverage and a trusted result, without a
  baseline. Polynomials with dyadic x and h are exact, with the rounding floor of the predicted level as the
  estimate (binary types only).
- Stencil tables are checked by `static_assert` against the moment conditions of their order and a reduced
  denominator, with a moment function in the test file, independent of the generator (a Taylor check against the
  interpolation formula), and against published rows (Fornberg 1988, Chapra ch. 23). Run-time tolerances are `(C + 2S) eps^(p/(p+1))`:
  truncation plus rounding of fn's values and of the points, a bound that the measured errors stay 4 to 16 times
  below for double; `(C + 2S) eps^(p/(p+N))` for the N-th derivative.
- The low-precision warning is tested by CTest cases that build a float f'' with warnings as errors, one with a step
  in the options and one with the default step: without silencing each must fail with the warning's text, and
  silenced at the call or by the macro it must build.
  Tests that make deliberate float calls above f' silence them at the call (`tests/silence.hpp`), never inside a
  template, where GCC and MSVC report the warning.
- Property tests (Phase 10.2, `tests/test_deriv_properties.cpp`, `deriv: property:*`): four invariants on generated
  cases, in the six real types. Polynomial exactness of the 68 stencil rules against the exact derivative
  (`cpp_rational`); symmetry of the central rules and `Ridders` for even and odd functions; linearity in fn of the
  stencils and the three Ridders methods; and the coverage of Ridders' estimate, as a rate at factor 1 within a
  binomial margin of the prototype's recorded rates, with a per-draw cap. The generator is `std::mt19937_64` with the
  fixed seed 20261218, printed by each case, and builds every value from the raw 64-bit draws by exact operations
  (no standard distribution), so the five toolchains see the same cases. The stencils are held to rounding bounds,
  and the Ridders methods to the per-draw cap of their estimates; the bounds, the draws, the caps and the user's
  decisions on them are in `docs/deriv/PHASE10.2_API.md` (Tests; Q2, Q3, Q8).
- The test files are split by module (Phase 10.2, D-16): the user-defined real types that the deriv and roots tests
  share are in `tests/user_types.hpp`, which includes `math.hpp` only; deriv's checks of them are in
  `tests/test_deriv_callables.cpp`, roots' in `tests/test_roots_callables.cpp`, and the `value_of` checks that name no
  module in `tests/test_math.cpp`.
- A tableau that ends because the levels' budget is spent, with a result (`tests/test_ridders.cpp`, Phase 10.2):
  `Ridders` f' at 1 of a function finite only within 1.5 * 2^-35 of 1, whose last two levels form the one tableau
  that the budget ends; trusted on 1 / (1 + t + t^2), `not_converged` on the Heaviside step, 64 calls each.
