# Phase 10, stage 7: the independent review by Codex (db573d3)

OpenAI Codex CLI 0.174.0, model gpt-6.1-sol, reasoning effort high, read-only sandbox (`codex exec -s read-only
--ephemeral`), 2026-12-18, on the phase from 2464d4e (STAGE4_BASE) to db573d3, pushed to origin/dev with CI run
50281044177 passed; told not to read the earlier reviews first (it says it did not). It could not build or run C++,
so its counterexamples rest on reasoning from the source. Saved by the main session as Codex wrote it, with the
reproductions below.

**The user's decisions (2026-12-18): adopt-and-push, findings 1 to 7 all adopted.** Fixes 1 to 6 on the pages and in the example programs (the editor words the page fixes within the budgets, the author makes them); fix 7 in `docs/roots/design.md` by the main session; then the gates, the five toolchains, and the push. Also: the roots row of the project's `CLAUDE.md` becomes "done".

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
   bracket wider than the largest `double`. Already pinned: `test_roots_protocol.cpp:522`. Adopted (8ec4801).
2. **Reproduced, for a method of one's own only.** A `start` that refuses at once leaves the seed, Root{0, 1}; with
   `abs_tol = 1` that bound equals tol(0), so "The bound is wider than you asked for" (`handle-failures.md:13`) is
   false there. With the defaults (2b) it is wider. For the library's methods the sentence holds: a `best` that a step
   replaced failed the stop test (the numerics reviewer's second round, N5). Adopted (8ec4801).
3. **Reproduced.** With `derivative_of(g)` (`Central<2>`) in [1e-20, 1], 74 of the 276 evaluations of g lie at x <= 0,
   outside the bracket and the domain; the solve still converges. `restricted-domain.md:40-41`, "every point the method
   evaluates does too", holds for the method's points, at which it calls `fn` and the derivative, but not for the
   points at which a numerical derivative evaluates `fn`. The page's later section on a derivative near the edge says
   that the stencil's nodes reach below 0 (check 11 of `roots_restricted_domain.cpp`), so the page does not hide it,
   but the sentence is wider than true. Adopted (8ec4801).
4. **Reproduced.** Bisection on 1/x over [-1, 1] with `abs_tol = 1` returns Root{0, 1}, a success at the pole: the
   evaluation at 0 before the split is infinite and skipped (removable singularities), and the width 2 already meets
   2 tol, so the point 0 is never evaluated again. With the defaults (4b) the solve gives `non_finite`, as the note at
   `handle-failures.md:111` says. Pinned in `test_roots_protocol.cpp:1369`. The same edge case qualifies
   `restricted-domain.md:6`, "`solve` stops with an error". Adopted (8ec4801).
5. **Reproduced.** Bisection on x - d over [0, 2d], d the smallest subnormal, returns Root{d, d}: a relative bound of
   1. `index.md:64-65`, "the bound for a `double` is a relative error of at most about 1e-15", holds only where the
   absolute tolerance (denorm_min by default) is negligible against rel_tol |x|, that is for |x| above about 1e-308.
   `tolerances.md` treats a root near zero in its own section. Adopted (8ec4801).
6. **Reproduced, editorial.** `repro6.cpp` gives `lowest -19.914645471079815, formula -19.914645471079815, difference
   0` on GCC. The tolerance 1e-13 of check 8 (`roots_restricted_domain.cpp:104`) is safe: the step's rounding at
   magnitude 40 (a few ulps, about 7e-15 each) and a platform `std::log` off by one ulp of 3, times 20 (about
   9e-15), give at most about 3e-14. The comment above the check derives the point but gives no such estimate. Adopted (8ec4801).
7. **Reproduced, by reading.** `docs/roots/design.md:58-59` says a checked bracket wider than max gives `abs_error`
   max and no bound; the second pin of `test_roots_protocol.cpp` (95bf117, a `static_assert` that compiles) gives
   Root{0, 1e308}. `docs/roots/design.md:84-85` says bad tolerances and ends that are not finite give `non_finite`;
   since Phase 10.1 they give `invalid_argument` (`roots.hpp:659-661`, `:993-994`; the docs-reviewer's `probe_a`,
   `P10-docs-reviewer.md`, claim (a)). The design record lags the header. Adopted (8ec4801).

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

## The editor's wording

Fixes 1 to 6, worded for the author. The pages are those of 23d5f0e (`handle-failures.md` 608 of 610,
`restricted-domain.md` 558 of 560, `index.md` 674 of 675). Every count is by `python docs/sphinx/count_words.py` on
scratch copies with the texts here applied. Line numbers are those of 23d5f0e.

### `handle-failures.md`: fixes 1, 2 and 4, and three cuts (610 of 610)

Fix 1, lines 10-11. Old:

> Its `best` is a `std::optional` of a {cpp:struct}`nxx::roots::Root`: a point and a bound on its distance to a sign
> change.

New:

> Its `best` is a `std::optional` of a {cpp:struct}`nxx::roots::Root`: a point and, unless the bracket's width
> overflows, a bound on its distance to a sign change.

It is the header's case in fewer words ("where the ends of a checked bracket lie more than max apart", `Failure`,
which the same sentence links). It narrows the claim: no check.

Fix 2, line 13. Old: "The bound is wider than you asked for: test `best`, ..." New:

> The bound can be far wider than you asked for: test `best`, and compare its `abs_error` with the accuracy you need.

It narrows the claim: no check.

Fix 4, the note at line 111. Old:

> A point that lands exactly on a pole, where `fn` is infinite, gives `non_finite` instead of a result.

New:

> A method's point exactly on a pole, where `fn` is infinite, gives `non_finite` instead of a result, unless the
> bracket already meets the tolerance.

"A method's point", not "a point": `solve`'s own first evaluation at 0, before the method starts, is skipped where
`fn` is not finite there (`roots.hpp`, `solve`), and no page describes that evaluation. With the two words the note is
true whether or not a solve goes on after it. For the main session: I did not run a solve that goes on after an
infinite `fn(0)` with the default tolerances; the wording does not depend on it.

The new check, unshown, in `roots_handle_failures.cpp`, return code 18 (17 is the last in use): Bisection on `1/x` over
`Bracket{-1.0, 1.0}` with `{.abs_tol = 1.0}` returns exactly `Root<double>{0.0, 1.0}`. The bracket, 2 wide, is at most
2 tol(0) = 2 wide at the start, so the solve returns its midpoint, the pole, with half the width as the bound, and
the method never evaluates it. Both numbers are exact: no tolerance. The same case is pinned at
`tests/test_roots_protocol.cpp:1369`. The comment of check 17 quotes the old note: it takes the new text.

The cuts, 11 words:

| Line | Old | New | What goes |
|---|---|---|---|
| 5-6 | "says how to test a `std::expected` and chain steps on it." | "says how to test a `std::expected`." | The opening's mention of chaining (5 words). The page still links it where it uses it: "`or_else` ([Working with Numerixx](../basics.md#composing-steps))", line 32. |
| 82-83 | "`abs_error` is still true: the result is close to a sign change of `fn`, of the wrong kind." | "`abs_error` still holds: the sign change is real, but of the wrong kind." | The words that say again what `abs_error` bounds (5 words); line 11 says it. No claim goes: check 4 still asserts that the pole lies within `abs_error`. |
| 57 | "The recovery worked, so the program prints only the root." | "The recovery worked: the program prints only the root." | One word; no claim. |

Kept, because the letter (`P10-decision.md`) kept them: "An observed solve computes exactly what an unobserved one
does", the `<react>` block with its lead-in, and the pole note itself. Kept too: "Correct the call.", the advice of
its entry (the plan: "what each error means and what to try").

Count: 608 + 5 (fix 1) + 2 (fix 2) + 6 (fix 4) - 11 (the cuts) = 610 of 610.

### `restricted-domain.md`: fix 3, the line-6 part of fix 4, and one cut (560 of 560)

Fix 4, line 6. Old: "... and `solve` stops with an error." New:

> `search` steps back towards the last point where `fn` was finite, and `solve` normally stops with an error.

One word. It narrows the claim: no check of its own (check 18 of `roots_handle_failures.cpp` is one exception; the
bisection step after a failed numerical derivative, lines 65-66 of this page, is another).

Fix 3, lines 40-42. The first sentence stays as it is ("every point the method evaluates does too" is true of the
method's points); a sentence after the next one names the exception. Old:

> Newton's method in a bracket is guarded the same way: a step that would leave the bracket becomes a bisection step.

New:

> Newton's method in a bracket is guarded the same way: a step that would leave the bracket becomes a bisection step.
> Only a numerical derivative [reaches outside](#a-numerical-derivative-near-the-edge).

"Reaches" is the page's own word for it (line 68, "reaches past 0"). The link is to the section of the same page.

The new check, unshown, in `roots_restricted_domain.cpp`, return code 27 (26 is the last in use): the page's `g`,
wrapped to record the lowest `x` at which it is called, solved by Newton's method with `derivative_of` of the wrapped
`g` in `Bracket{1e-20, 1.0}`; the check asserts that the lowest `x` is at most 0, which is below the bracket's lower
end and outside the domain. Why it holds: the central difference steps about 6e-6 to each side of a point, and the
root, 1e-12, is nearer to 0 than that. The main session's run had 74 of 276 evaluations at `x <= 0`; the check does
not assert that count, which may differ between platforms. That the solve still converges is check 6.

The cut, 5 words, lines 65-66. Old:

> Near the edge of the domain those points can fall outside it, even when $x$ is inside, and the derivative fails.

New:

> Near the edge of the domain those points can fall outside it, and the derivative fails.

What goes: the remark that $x$ itself is inside. The new sentence of fix 3 says the same thing earlier on the page
(the method's points stay inside, the derivative's reach outside), and "those points" are still "a small step to each
side of $x$". No other page and no decision of the letter rests on the clause.

Count: 558 + 1 (line 6) + 6 (fix 3) - 5 (the cut) = 560 of 560.

### `index.md`: fix 5 and three trims (675 of 675)

Fix 5, lines 64-65. Old:

> With the default tolerances, the bound for a `double` is a relative error of at most about $10^{-15}$.

New:

> With the default tolerances, the bound for a `double` is a relative error of at most about $10^{-15}$, except among
> the type's smallest numbers.

Not Codex's "except for a root near zero": the claim holds for a root at $10^{-300}$, which a reader would call near
zero, and the section it would link is about speed, not about the bound. "The type's smallest numbers" is the term of
`tolerances.md` ("the type's smallest positive number"), which the next sentence links. It narrows the claim: no
check, and no new number on the page.

The trims, 5 words, none of them a claim:

| Line | Old | New | What goes |
|---|---|---|---|
| 57 | "Every method is called the same way, `solve<Method>(fn, start)`, with a `Bracket` or a guess as the start," | "Every method is called as `solve<Method>(fn, start)`, where `start` is a `Bracket` or a guess," | The words "the same way" (3 words less). The claim the plan names stays on the overview: every method, one form of call. |
| 54 | "With neither a bracket nor a good guess," | "Without a bracket or a good guess," | One word. |
| 98-99 | "write $f$ so that it does not cancel near it." | "write $f$ so that it does not cancel there." | One word. |

Count: 674 + 6 (fix 5) - 5 (the trims) = 675 of 675.

### `roots_restricted_domain.cpp`: fix 6, the comment of check 8

Old (lines 94-95):

```
    // Newton's first step from 20 is -(ln 20 - 1) / (1/20) = -39.9, to x = 20 - 20 (ln 20 - 1) = -19.9146, where fn
    // is NaN: the lowest point it evaluates.
```

New:

```
    // Newton's first step from 20 is -(ln 20 - 1) / (1/20) = -39.9, to x = 20 - 20 (ln 20 - 1) = -19.9146, where fn
    // is NaN: the lowest point it evaluates. 1e-13: the solve divides by the rounded 1/20 where this formula
    // multiplies by 20, so the two differ by a few roundings of numbers near 40, each within an ulp of 40 (7.1e-15),
    // and, where the compiler folds this std::log and the library computes the solve's, by 20 times an ulp of ln 20
    // (20 x 4.4e-16 = 8.9e-15): at most about 3e-14 in all.
```

The numbers: an ulp of 40 is 2^-47 = 7.1e-15, an ulp of ln 20 = 2.9957 is 2^-51 = 4.4e-16, and three roundings and
the logarithm's term give 3 x 7.1e-15 + 8.9e-15 = 3.0e-14, below 1e-13. The lines are at most 117 columns. The check
itself does not change.

### In one view

| Fix | Page | The new text | Words |
|---|---|---|---|
| 1 | `handle-failures.md` | "a point and, unless the bracket's width overflows, a bound on its distance to a sign change" | +5 |
| 2 | `handle-failures.md` | "The bound can be far wider than you asked for" | +2 |
| 4 | `handle-failures.md` | "A method's point exactly on a pole, where `fn` is infinite, gives `non_finite` instead of a result, unless the bracket already meets the tolerance." (check 18 of `roots_handle_failures.cpp`) | +6 |
| 4 | `restricted-domain.md` | "`solve` normally stops with an error" | +1 |
| 3 | `restricted-domain.md` | "Only a numerical derivative [reaches outside](#a-numerical-derivative-near-the-edge)." (check 27 of `roots_restricted_domain.cpp`) | +6 |
| 5 | `index.md` | "..., except among the type's smallest numbers." | +6 |
| 6 | `roots_restricted_domain.cpp` | the estimate in the comment of check 8 | none |

After the fixes and the cuts: `handle-failures.md` 610 of 610, `restricted-domain.md` 560 of 560, `index.md` 675 of
675. No page has a word to spare, so a change of wording by the author must be counted again.
