# Phase 10, stage 7: the independent review by Codex (db573d3)

OpenAI Codex CLI 0.174.0, model gpt-6.1-sol, reasoning effort high, read-only sandbox (`codex exec -s read-only
--ephemeral`), 2026-12-18, on the phase from 2464d4e (STAGE4_BASE) to db573d3, pushed to origin/dev with CI run
50281044177 passed; told not to read the earlier reviews first (it says it did not). It could not build or run C++,
so its counterexamples rest on reasoning from the source. Saved by the main session as Codex wrote it, with the
reproductions below.

Reviewed `dev` at `db573d3`, read-only. I did not read earlier reviews. I could not build or run C++. All counterexamples below were verified by reasoning from the source. Existing tests were inspected, not executed.

1. **Major — `best.abs_error` is not always a bound.**  
   [handle-failures.md:11](C:/Dev/XLThermo/Numerixx/docs/sphinx/roots/handle-failures.md:11) gives an unconditional guarantee, then recommends comparing the bound with the required accuracy.

   Let `M` be the largest `double`. Define `fn(0)` as NaN. Elsewhere, set `z = x/M` and return `(z-0.5)/(3-2*z)`. Solve with Brent on `[-M,M]`.

   The result is `non_finite`, with `best = Root{-M,M}`. The sign change is at `M/2`, which is `1.5*M` from the reported point. Thus `M` is not a bound.

   This case is pinned at `tests/test_roots_protocol.cpp:522`. The revised header documents the exception. The chapter should carry it too.

2. **Minor — A failure’s `best` need not be less accurate than requested.**  
   [handle-failures.md:13](C:/Dev/XLThermo/Numerixx/docs/sphinx/roots/handle-failures.md:13) says its bound is wider than requested.

   Take a custom method whose `start` returns `non_finite`. Solve `x-0.5` on `[0,1]`, with `abs_tol=1`.

   The driver seeds `best` before calling `start`. It returns `Failure{non_finite, Root{0,1}}`. Here `tol(0)=1`, so the bound already meets the requested distance.

   The statement holds for unchecked accuracy at ordinary loop failures, but not for every failure of a custom method.

3. **Minor — A bracket does not contain numerical derivative probes.**  
   [restricted-domain.md:40](C:/Dev/XLThermo/Numerixx/docs/sphinx/roots/restricted-domain.md:40) promises that every evaluated point stays inside the domain.

   Use the section’s own `g(x)=log(x/1e-12)`. Pass `derivative_of(g)` to Newton on `[1e-20,1]`.

   At the lower end, the derivative probes approximately `1e-20-6.055e-6`, outside both the bracket and the domain. Newton discards the failed derivative and continues.

   Qualify the guarantee as applying to solver points. Numerical derivative probes need their own domain allowance.

4. **Minor — Landing on a pole does not always return `non_finite`.**  
   [handle-failures.md:111](C:/Dev/XLThermo/Numerixx/docs/sphinx/roots/handle-failures.md:111) omits the preliminary probe at zero.

   Bisection on `fn(x)=1/x`, bracket `[-1,1]`, with `abs_tol=1`, returns `Root{0,1}`. The driver evaluates infinity at zero, ignores that preliminary value, then accepts the midpoint without reevaluating it.

   This exact counterexample is asserted at `tests/test_roots_protocol.cpp:1369`. The opening of `restricted-domain.md:6` needs the same exception.

5. **Minor — The default relative bound excludes the smallest magnitudes.**  
   [index.md:65](C:/Dev/XLThermo/Numerixx/docs/sphinx/roots/index.md:65) promises a relative bound of about `1e-15` for `double`.

   Let `d = denorm_min()`. Bisection on `x-d` over `[0,2*d]` returns `Root{d,d}`. Its reported relative bound is `1`, not about `1e-15`.

   The absolute tolerance dominates among sufficiently small subnormal numbers. State the relative guarantee where that term is negligible.

6. **Editorial — One comparison tolerance lacks an error estimate.**  
   [roots_restricted_domain.cpp:104](C:/Dev/XLThermo/Numerixx/docs/sphinx/examples/roots_restricted_domain.cpp:104) uses `1e-13` without explaining its size.

   The preceding comment derives Newton’s exact first point. It does not bound the difference between dividing by rounded `1/20` and multiplying by `20`.

   A few rounding errors at magnitude `40` are of order `1e-14`. That can justify `1e-13`, but the required estimate should appear in the comment.

7. **Editorial — The design record retains two obsolete statements.**  
   [docs/roots/design.md:58](C:/Dev/XLThermo/Numerixx/docs/roots/design.md:58) says every bracket wider than `max` gives `abs_error=max`.

   The new test disproves this. Bisection on `x-1e307`, with NaN at zero, over `[-1e308,1e308]`, fails with `best=Root{0,1e308}`.

   Also, [design.md:84](C:/Dev/XLThermo/Numerixx/docs/roots/design.md:84) still classifies bad tolerances and non-finite ends as `non_finite`. For example, `rel_tol=-1` returns `invalid_argument` before any call of `fn`.

What I checked and found correct:

- The refusal checks run before `fn`. Negative or non-finite tolerances are rejected. Finite, non-negative tolerances are clamped.
- The ordinary rules for filling and retaining `best` match the driver. Every failed `search` has an empty `best`.
- Custom methods’ `non_finite` and `not_converged` pass through. Other reported reasons become `invalid_step`.
- The stop tests preserve the reported limit `abs_error <= 2*tol(value)`. An exact computed zero receives `tol(value)`.
- The quoted evaluation counts agree with the example assertions and corresponding library tests.
- Both plot scripts read the checked tables. I independently recounted 201 cancellation samples, 35 zeros and 31 sign changes.
- I found no Numerixx-derived accuracy reference in the examples. Apart from finding 6, their accuracy tolerances have supporting comments.
- The changed basics and deriv paragraphs agree with the relevant headers, including formatting, derivative units and step refusal rules.
- The revised saturation comments and the new Bisection test are consistent with the implementation.
## Reproductions (main session)

The programs are `.scratch/phase10-codex/repro.cpp` (findings 1 to 5) and `repro6.cpp` (finding 6), built with GCC 16
(`g++ -std=c++23 -Wall -Wextra -O1`) against the header at db573d3. Output of `repro.cpp`:

```
1 Brent hole on [-M, M] (sign change at M/2): non_finite best Root{-1.7976931348623157e+308, 1.7976931348623157e+308}
2 Refuses on x - 0.5, [0, 1], abs_tol 1: non_finite best Root{0, 1}
  calls of fn: 2
2b Refuses on x - 0.5, [0, 1], defaults: non_finite best Root{0, 1}
3 Newton, derivative_of(g), [1e-20, 1]: ok Root{9.999999999999998e-13, 8.077935669463161e-28}
  evaluations of g: 276, at x <= 0: 74
4 Bisection 1/x on [-1, 1], abs_tol 1: ok Root{0, 1}
4b Bisection 1/x on [-1, 1], defaults: non_finite best Root{0, 1}
5 Bisection x - d on [0, 2d]: ok Root{5e-324, 5e-324}
  relative bound: 1
```

1. **Reproduced.** Brent's `best` is {-M, M}; the sign change at M/2 lies 1.5 M from -M, so `abs_error` is no bound.
   `handle-failures.md:10-11` calls `best` "a point and a bound on its distance to a sign change" without the
   exception the header states since 95bf117 ("can saturate at max ... may then be no bound"). The case needs a
   bracket wider than the largest `double`. Already pinned: `test_roots_protocol.cpp:522`.
2. **Reproduced, for a method of one's own only.** A `start` that refuses at once leaves the seed, Root{0, 1}; with
   `abs_tol = 1` that bound equals tol(0), so "The bound is wider than you asked for" (`handle-failures.md:13`) is
   false there. With the defaults (2b) it is wider. For the library's methods the sentence holds: a `best` that a step
   replaced failed the stop test (the numerics reviewer's second round, N5).
3. **Reproduced.** With `derivative_of(g)` (`Central<2>`) in [1e-20, 1], 74 of the 276 evaluations of g lie at x <= 0,
   outside the bracket and the domain; the solve still converges. `restricted-domain.md:40-41`, "every point the method
   evaluates does too", holds for the method's points, at which it calls `fn` and the derivative, but not for the
   points at which a numerical derivative evaluates `fn`. The page's later section on a derivative near the edge says
   that the stencil's nodes reach below 0 (check 11 of `roots_restricted_domain.cpp`), so the page does not hide it,
   but the sentence is wider than true.
4. **Reproduced.** Bisection on 1/x over [-1, 1] with `abs_tol = 1` returns Root{0, 1}, a success at the pole: the
   evaluation at 0 before the split is infinite and skipped (removable singularities), and the width 2 already meets
   2 tol, so the point 0 is never evaluated again. With the defaults (4b) the solve gives `non_finite`, as the note at
   `handle-failures.md:111` says. Pinned in `test_roots_protocol.cpp:1369`. The same edge case qualifies
   `restricted-domain.md:6`, "`solve` stops with an error".
5. **Reproduced.** Bisection on x - d over [0, 2d], d the smallest subnormal, returns Root{d, d}: a relative bound of
   1. `index.md:64-65`, "the bound for a `double` is a relative error of at most about 1e-15", holds only where the
   absolute tolerance (denorm_min by default) is negligible against rel_tol |x|, that is for |x| above about 1e-308.
   `tolerances.md` treats a root near zero in its own section.
6. **Reproduced, editorial.** `repro6.cpp` gives `lowest -19.914645471079815, formula -19.914645471079815, difference
   0` on GCC. The tolerance 1e-13 of check 8 (`roots_restricted_domain.cpp:104`) is safe: the step's rounding at
   magnitude 40 (a few ulps, about 7e-15 each) and a platform `std::log` off by one ulp of 3, times 20 (about
   9e-15), give at most about 3e-14. The comment above the check derives the point but gives no such estimate.
7. **Reproduced, by reading.** `docs/roots/design.md:58-59` says a checked bracket wider than max gives `abs_error`
   max and no bound; the second pin of `test_roots_protocol.cpp` (95bf117, a `static_assert` that compiles) gives
   Root{0, 1e308}. `docs/roots/design.md:84-85` says bad tolerances and ends that are not finite give `non_finite`;
   since Phase 10.1 they give `invalid_argument` (`roots.hpp:659-661`, `:993-994`; the docs-reviewer's `probe_a`,
   `P10-docs-reviewer.md`, claim (a)). The design record lags the header.

None of the seven is a fault of the library: in each the code behaves as its header documents, and the pages or the
design record say less than the header.

## Proposed fixes

| # | Fix | Whose | Budget |
|---|---|---|---|
| 1 | `handle-failures.md:10-11`: qualify the bound, for instance "a point and, unless the bracket was wider than the largest value of the type, a bound on its distance to a sign change", or a link to the reference's `Failure` | author, worded by the editor | the page is at 608 of 610: a cut is needed |
| 2 | `handle-failures.md:13`: "The bound can be far wider than you asked for" | author, worded by the editor | with fix 1 |
| 3 | `restricted-domain.md:40-41`: "every point at which the method evaluates `fn` does too; a numerical derivative still evaluates beyond it near the edge", with an unshown check in `roots_restricted_domain.cpp` that `derivative_of(g)` in [1e-20, 1] evaluates g at some x <= 0 | author, worded by the editor | the page is at 558 of 560: a cut is needed |
| 4 | `handle-failures.md:111`: "... gives `non_finite` instead of a result, unless the tolerance already accepts the bracket around it", with an unshown check of the case in `roots_handle_failures.cpp`; `restricted-domain.md:6`: leave, or "`solve` stops with an error" qualified by "as a rule" | author, worded by the editor | a note counts: 608 of 610 |
| 5 | `index.md:64-65`: "... a relative error of at most about 1e-15, except for a root near zero ([Set tolerances](tolerances.md#a-root-near-zero-set-abs_tol))" | author, worded by the editor | the page is at 674 of 675: a cut is needed |
| 6 | `roots_restricted_domain.cpp`, check 8: add the estimate to the comment (rounding at magnitude 40 and a platform `log`, at most about 3e-14, below 1e-13) | author | none (a comment) |
| 7 | `docs/roots/design.md:58-59` and `:84-85`: bring the design record in line with the header (the bound can saturate; `invalid_argument` for bad tolerances and ends that are not finite) | main session, with the user's approval | none |
