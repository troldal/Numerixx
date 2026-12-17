# Design

Decisions in force for every module. Each one says why; change it here before changing the code. Each module's own
decisions are in `docs/<module>/design.md` (`docs/deriv/design.md`).

## Library

- Header-only: the CMake target `numerixx::numerixx` is an INTERFACE library, so far with no dependencies; a small
  header-only utility library with a permissive licence, such as `strong_type`, may become one (D10, `CLAUDE.md`).
  The tests fetch doctest and Boost.Multiprecision with CPM.
- One header per module (`deriv.hpp`, `roots.hpp`), plus `math.hpp` for what the modules share. A shared core grows
  only when a second module needs something.
- Numerixx 1.x (the tag `v1.1.0-legacy`) and Numerixx 2 must not be used in one program. Both define `nxx::deriv`,
  and the linker would merge templates of the same name without a diagnostic. There is no versioned inline
  namespace, which would give the two versions distinct symbols: the rule is stated in its place (the user's
  decision of Phase 10.1, D-15; recorded as D11 in `.planning/decisions/2026-12-17.md`). The choice is one-way after
  the 2.0 release, since an inline namespace added then would change every mangled name. The full compatibility
  policy (what is public, what may change in a minor version, the accuracy contracts) is decided in Phase 13 (D-16).
- Numerixx never throws and never catches: an exception thrown by fn or by T's operations passes through unchanged.
  Catching would break builds without exceptions, such as Emscripten's default. The one exception is std::bad_alloc
  from an allocation: `nxx::quadrature`'s GaussKronrod (its panels and heap) and TanhSinh in a type without a
  compile-time table (its nodes); the user's decision (2026-11-03) is to document it rather than to change the code.
- fn is constrained by `nxx::detail::callable<F, T>` in `math.hpp` (invocable with a `T const` lvalue, its result
  admitted by `nxx::detail::value_of<R, T>`), shared by the modules since `nxx::roots` was the second to need it;
  spelled with `nxx::` in the modules, whose own `detail` namespaces would otherwise hide it.
- fn returns T, not an expression. For a class type T, `value_of` admits T itself (by value or by reference), a
  built-in arithmetic type; for a built-in T, anything convertible to T, as a `float` for a `double`. The same rule
  holds for every user callable whose value the library converts to T, such as `nxx::roots`' separate derivatives;
  the value inside a `std::expected` they return only needs to convert to T, because the expected stores it by value
  (`nxx::deriv::derivative_of`'s `Estimate<T>`), and an expected of an expression type has to be spelled on purpose.
  `math.hpp` names no module's type (user decision, 2026-10-30). Why: a result that only converts to T may be
  an expression template (Boost.Multiprecision with `et_on`, such as `cpp_dec_float_50`), which holds references to
  its operands. Returned from fn, it refers to fn's locals, or to a by-value parameter, whose lifetime ends when fn
  returns or at the end of the full-expression that calls fn ([expr.call]: which one is implementation-defined; the
  MSVC ABI destroys it in the callee, the Itanium ABI in the caller). That call is inside `std::invoke`, so on either
  ABI the parameter is gone before the library converts the result. The conversion then reads destroyed objects:
  wrong values or a crash, and AddressSanitizer's stack-use-after-return, with clang-cl, GCC and Clang. Nothing can
  catch it at run time, so the rule is checked at compile time. A built-in result holds no references. A fn that
  returns an `nxx::deriv::Estimate<T>` directly for a class type T is rejected too; it writes `.value`. A reference
  result is
  admitted: it is in fn's signature, compilers warn when it refers to a local or a parameter, and a reference to fn's
  own member is valid. Another class type that converts to T, even one that holds no references, is rejected, since
  no trait tells it from an expression. The tuple form of `nxx::roots` was already stricter: every element exactly T,
  no reference (`docs/roots/BRIEF.md` 3.4).

## Errors

The rule for the `error` entries of every module: the user's decisions of Phase 10.1 (D-05, D-07, D-08, D-09), which
`docs/PHASE10.1_API.md` specifies, with every refusal listed (Behaviour A). It is written here before the code:
`nxx::quadrature` follows it from that phase's Step 1, `nxx::roots` and `nxx::deriv` from its later steps.

- A function that can fail returns `std::expected<R, Failure<T>>`. Each module has a `Failure<T>` of its own, alike
  in form (`error reason`, then `std::optional` of the module's result as `best`), and an enumeration `error` of its
  own. No type is shared in `math.hpp`: `best` holds a different result in each module and means something different
  there, which each module documents (D-05).
- Three entries mean the same in every module (D-07, D-08):
  - `invalid_argument`: what you passed. Anything refused before fn is first called: an argument that is NaN or
    infinite where the function takes none, a tolerance that is negative or not finite, a step, an interval or a
    bracket the method cannot use. `best` is empty. Correct the call.
  - `non_finite`: what the computation produced. A value of fn that is not finite where the method cannot step
    around it, or an overflow during the computation. A different tolerance does not help.
  - `not_converged`: the method ran out before its estimate could be trusted. `best` holds what it reached, where
    the module's `Failure` says so.
  A module may have further entries of its own, as `nxx::roots` has.
- Why "before fn is first called" decides: a bad argument is corrected at the call, and a failure of the computation
  in the problem or the method, so one entry for both left the caller to guess. Whether fn was called is a fact a
  test can count, where "the argument's fault" is a judgement.
- A tolerance that is finite and not negative is never refused. Beyond its useful range it is clamped, as each
  `Criteria` documents (D-09): such a request has a nearest meaning, and refusing it would fail calls that work.
- New entries are appended, so the first entry, which `error reason{}` holds, stays `non_finite`. No numeric value
  is promised.
- The rule binds the library's own methods. What a module does with the reason a method of one's own returns is in
  the module's `design.md`.

## Real types (`math.hpp`)

- `nxx::real<T>` accepts a type that specialises `std::numeric_limits` as non-integer, is constructible from `int`, is
  copyable and totally ordered, and has `+ - * /` and unary minus whose results convert to `T`. This admits the
  built-in floating types and Boost.Multiprecision types, with or without expression templates. It also requires the
  `numeric_limits` members the code reads: `radix` and `digits` (each at least 2; one digit makes `epsilon()` 1) as constant expressions,
  `epsilon()` and `max()` convertible to `T`, and `denorm_min()` from which `T` can be constructed, so that a type
  lacking one fails at the concept instead of inside the header. `denorm_min()` need only construct `T` because the
  code reads it as `T(denorm_min())`; a type that inherits `numeric_limits<double>` and constructs from `double`
  only explicitly is accepted.
- `nxx::real` first requires an object type (`std::is_object_v<T>`): overload resolution may try a function type
  as a deduced T (a derivative passed as a free function to `nxx::roots::solve`), and the standard library's
  `numeric_limits` of a function type is ill-formed, a hard error rather than a failed constraint.
- The type must also be bounded and inexact (`numeric_limits` `is_bounded`, `!is_exact`): `isfinite` needs a finite
  `max()` and `root_epsilon` a positive `epsilon()`. This rejects rationals such as `cpp_rational`, whose epsilon is 0
  (the scaling loop never ended). The concept is not split into arithmetic and default-step parts: exact types have no
  current use, and even the explicit-step derivative needs `isfinite`.
- Beyond the syntax, the algorithms assume three properties of T's arithmetic, short of overflow and of underflow,
  meaning an exact result that is nonzero and smaller in magnitude than the smallest normal number. No requirement
  can express them (no expression tells an exact product from a rounded one), so they are documented beside
  `nxx::real`, in the words of `docs/PHASE10.1_API.md` (Public API, math.hpp; D-19), and the comment under it names
  the code that relies on each:
  - Multiplying and dividing by the radix are exact: only the exponent changes. `muller2010handbook` (sec. 4.2.2,
    p. 124) states it for a power of the radix, and its footnote there gives underflow the meaning above: a
    subnormal result can be inexact, even with gradual underflow. `higham1996accuracy` (ch. 2) implies it, by the
    form of the numbers (eq. (2.1), p. 40) and the definition of rounding (p. 42), and states it for radix 2 only
    (the solution of Problem 2.7(6), p. 534).
  - Negation is exact, and rounding is symmetric: the rounded value of -z is the negative of the rounded value of
    z, so a sum or a difference of negated operands is the negated result. Rounding to nearest (ties to even or
    away from zero) and rounding toward zero are symmetric; rounding toward plus or minus infinity is not: -z
    rounded upward is the negative of z rounded downward. `muller2010handbook` (sec. 2.2, pp. 21-23; eq. (8.2),
    p. 242); `higham1996accuracy` (Problem 2.7(2), p. 62, with its solution, p. 533). (Reworded on 2026-12-17,
    from the independent review of Phase 10.1, C2: "an operation on negated operands gives the negated result" is
    false of a product and a quotient, where negating both operands leaves the sign. The rounding modes were
    added on 2026-12-17, from the source check of Phase 10.1.)
  - A difference x - y with y / 2 <= x <= 2 y is exact, Sterbenz's lemma: `sterbenz1974floating` (Theorem 4.3.1
    and its corollary, p. 138; the theorem takes x >= y >= x / 2 >= 0, the corollary either order); also
    `higham1996accuracy` (Theorem 2.5, p. 50) and `muller2010handbook` (sec. 4.2.1, Lemma 2, p. 122).

  The built-in types hold the three where they follow IEEE 754 (`std::numeric_limits<T>::is_iec559`) and the
  processor does not flush subnormal numbers to zero (no flush-to-zero or denormals-are-zero mode): the first and
  the third in every rounding mode, the second in the default rounding mode, round to nearest, and in round toward
  zero; under `FE_UPWARD` or `FE_DOWNWARD` their rounding is not symmetric. (The exact result in the meaning of
  underflow, and the two conditions, were added on 2026-12-17, from the code review of Plan 10.1-10: a rounded
  result can be 0 or the smallest normal number while the exact one is subnormal, and denormals-are-zero breaks
  the first property.) Their standard is `ieee2019standard`, whose clauses have not been read. What the IEEE
  standards require is therefore cited from `muller2010handbook`, which describes the standards up to
  IEEE 754-2008, the revision before it: the rounding modes (sec. 2.2), and that an operation whose exact result is
  a floating-point number returns it, whatever the rounding mode (sec. 4.2, p. 122).

  The keys are those of `docs/references.bib`. The source check of Phase 10.1 (2026-12-17) read every place cited
  here: in Higham's first edition (1996) and in Muller et al., which the Zotero library holds, and in Sterbenz,
  from a scan. Those three entries are checked; `ieee2019standard` stays UNVERIFIED. Higham's second edition
  (2002), cited here before, is not in the library and was not read (the user's decision, 2026-12-17: cite what
  the library holds). The axioms are documented and not tested (the user's answer to Q10): a test of them would
  test the built-in arithmetic or Boost's, not the library. A test for the multiprecision types, with references
  in the same radix, is deferred (`docs/PHASE10.1_API.md`, Deferred).
- The helpers in `nxx::math` (`abs`, `isfinite`, `root_epsilon`) use only comparisons and `+ - * /`. Why:
  - `<cmath>` is not constexpr for most functions in C++23 and does not accept user types.
  - ccmath (v0.3.0) failed on em++ and on llvm-mingw's libc++, and supports only the built-in floating types.
  - The same operations give the same results at compile time and run time, on every compiler.
- `isfinite(x)` is `x == x && |x| <= max`: NaN is the only value unequal to itself.
- `root_epsilon<N, T>()` scales epsilon into (radix^-N, 1] by powers of radix^N, which is exact, then runs Newton's
  iteration for `y^N = a` from 1 down to the root and stops when the iterate stops decreasing. One function serves
  every default step (N = p + n for a stencil of order p and the n-th derivative); it replaced `cbrt_epsilon`. Any N >= 2 works: each
  scaling step multiplies by the radix one factor at a time and stops once the value passes 1, so radix^N, which
  overflows for large N (2^128 for float), is never formed.

## Documentation

The user's decisions, 2026-11-09.

- Two documents, each for its own reader: the manual (`docs/sphinx/`, a site and a PDF) for a developer who wants a
  result, and the book, *Numerical Methods with Numerixx* (LaTeX, in `docs/deriv-book/` until Milestone 5 renames
  it), for a student or engineer who wants to understand the methods. Why not one: merging would load the manual with
  derivations or cost the book its tutorial voice, and the book's form (sidebars, margin notes, numbered equations,
  its layout) does not survive Sphinx's PDF; porting it to MyST would cost much for a worse result.
- The manual stands alone: every module is documented in full there, whether or not the book has its part yet, and no
  page requires the book. Its theory stops at what a user needs to choose a method, a step or a tolerance, and to read
  the result and its error estimate; the overviews of `deriv` and `quadrature` are the model. Proofs, derivations,
  convergence and error analysis, and history go in the book, and a page may link to the book's section for the why.
- The book is one book with a part per module, grown one module at a time in the order the user chooses; `nxx::deriv`'s
  is the first. Fundamentals every part uses (floating point, Taylor's theorem, rounding) are written once and shared,
  not repeated per module. Why one book rather than one per module: the modules share these fundamentals, and later
  parts build on earlier ones (roots and quadrature use derivatives, error estimates and rounding floors).
- The API is documented in one place: the headers' Doxygen comments, rendered as the manual's reference. The book has
  no API reference and does not teach the library's mechanics (`std::expected`, constant evaluation, user types); it
  uses the library in worked examples of the methods and refers to the manual, at a named release, for the API. Its
  tables of rules, accuracy, cost and guarantees stay: they are facts about the methods. Why: two references drift,
  and every library change already means revising the book (`docs/deriv-book/PLAN.md` 12.8, deriv's Phase 5).
- The book keeps its evidence rules (generated values, compiled examples, figures from generated data, verified
  references) and its process: `docs/deriv-book/CLAUDE.md`.
- The headers' Doxygen comments follow the `cpp-docs` skill, with these project choices (2026-12-14). Layer 1 is
  the module's overview page in the manual plus the header's `@file` comment: no `@defgroup` page and no member
  grouping, because the reference pages use Breathe's `doxygennamespace` and grouped members leave unresolved
  references. `detail` is excluded by `EXCLUDE_SYMBOLS`, never `@cond`. What every module shares (real types,
  results and errors, exceptions, compile time, thread safety, units) is stated once in "Working with Numerixx"
  (`docs/sphinx/basics.md`), and a `@file` comment states only where its header differs. `@since` is 2.0 for
  everything in this release.

## Tests

- doctest, one executable (`numerixx_tests`); a module's test cases carry its prefixes (the table in `CLAUDE.md`).
  Every constexpr function has `static_assert` tests next to run-time tests of the same cases.
- Multiprecision cases use standalone Boost.Multiprecision 1.92 with Boost.Config (header-only): the full Boost CMake
  tarball builds Boost.Container, which fails on em++. Standalone mode has no `cbrt`, so references use `pow`.
