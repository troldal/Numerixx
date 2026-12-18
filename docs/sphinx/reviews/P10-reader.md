# Phase 10, stage 5: docs-reader on the roots chapter (commit 2836820)

`docs-reader` (Opus), 2026-12-18. Saved by the main session as the agent returned it.

## Summary

I learned `nxx::roots` from these sources only: `index.md`, `getting-started.md`, `basics.md`, `core.md`, all twelve pages in `docs/sphinx/roots/`, `deriv/derivative-of.md` (a roots page links to it), the parts of the examples that the pages include through `literalinclude`, and the rendered `roots/reference.html`. I wrote five programs and built them with GCC 16 using the role's command.

- **Compiling:** all five compiled the first time, with no errors and no warnings under `-Werror`.
- **Results:** every result lies within its bound of a reference I computed myself. The references are my own Newton iterations in `cpp_bin_float_50`, the exact values 250 and 1e-200, and Boost's `sqrt` of 2. My error budgets allow for the rounding inside `fn`.
- **Counts:** the counts I predicted from the formula on `tolerances.md` matched exactly (717 and 41). The search example on the reference page matched Task 2 exactly.
- **Wrong results:** none. The pages were enough for every task.

The findings are about places where I had to guess or infer, and sentences I had to read twice. The most useful ones are:
- **R1:** the guide's rule for when `Failure::best` is filled is ambiguous for a solve from a guess.
- **R2:** no roots example reads `best`.
- **R3:** the tutorial quotes none of its program's output.
- **R12:** Brent with `abs_tol` returns an end of the bracket where `fn` is not zero, which no guide page prepares you for.

## Task 1: cos x = x three ways

- **Pages alone:** yes. The code was correct and compiled the first time.
- **Which page showed each call:**
  - Brent in [0, 1]: `roots/index.md:31-37` (the `<brent>` block). Also `getting-started.md:20` and `tutorial.md:41-47`.
  - Newton from 0.5 with f' in a pair: `roots/tutorial.md:99-106` (`kepler_and_slope`) and `roots/derivatives.md:9-17` (`newton_guess`).
  - Newton from 0.5 with `derivative_of`: `roots/derivatives.md:50-57` (`numerical_guess`). Also `roots/restricted-domain.md:76-80`.
- **Results:** all three are within their bound of 0.73908513321516064165... (actual errors 8.0e-17, 3.1e-17 and 3.1e-17; bound 3.3e-16).
- **Counts:** 9, 5 and 15. The 15 matches `derivatives.md:59-60`: 3 calls of `fn` per point.
- **Guesses:**
  - I derived f' = -sin x - 1 myself, which is expected.
  - My counting lambda captures its counter by reference, and `derivative_of` copies `fn`. I worried that the calls made through the copy would not be counted. `deriv/derivative-of.md:60-61` settled it: a copy of a lambda that captures by reference shares the counter.
- **Errors:** none.

## Task 2: e^(20 - 5000/T) = 1 by search, then Brent

- **Pages alone:** yes. `find-a-bracket.md:28-37` gives the `and_then` chain, and `find-a-bracket.md:45-50` gives the guess at the scale of the root. The reference entry for `search()` uses exactly this function. Its comment `[231.7, 254.4], 14 evaluations` matched my output `[231.65625, 254.4375], 14 evaluations`.
- **Result:** T = 250 exactly (actual error 0, bound 1.1e-13).
- **Error budget:** `5000/T` rounds by at most half an ulp of 20, and f'(250) = 0.08. So the computed sign change lies within 2.4e-14 of 250.
- **Guesses:** none.
- **Small note:** Brent costs 8 evaluations after the search's 14, because `solve` evaluates `fn` again at both ends. The guide does not say this. The reference does ("2 evaluations of fn at the ends").

## Task 3: x - 10^-200 in [0, 1], tolerances and counts

- **Pages alone:** yes, from `tolerances.md:9-14` and `25-52`.
- **Bisection with the defaults:** 1.000e-200 +- 4.4e-216, 717 evaluations.
- **Bisection with `abs_tol = 1e-12`:** 9.095e-13 +- 9.1e-13, 41 evaluations.
- **Prediction:** I predicted both counts from the page's stop rule. The rule is: stop when the width is at most 2 tol(x), with tol(x) = abs_tol + rel_tol |x|, after 2 evaluations at the ends. That gives 2 + ceil(-log2(2 tol)): 717 and 41. Both match. The same formula also gives the page's 1049 for 10^-300.
- **Why the counts differ:**
  - With the defaults, tol at the root is about 2 eps times 10^-200, which is 4.4e-216. Bisection must halve the width 1 down to about 9e-216, which is 715 halvings, nearly all of them spent walking down through the powers of two towards zero.
  - With abs_tol = 1e-12, it stops once the bracket is 2e-12 wide, after 39 halvings.
- **What the second result is good for:** only to say that the root lies within about 2e-12 of 0. It tells you the root is negligible at a scale of 1e-12. As a value of the root it is worthless: it is about 10^188 times too large. `tolerances.md:43-44` says this.
- **Brent:**
  - With the defaults: 3 evaluations, 1e-200 exactly (abs_error 4.4e-216, which is tol there, so `fn` was exactly 0).
  - With abs_tol = 1e-12: 3 evaluations, but the value is **0 +- 1e-12**. That is an end of the bracket, where `fn` is -1e-200 and not 0 (R12).
- **Errors:** none. Every bound held with no allowance needed, because x - c changes sign exactly at c.

## Task 4: recovering from a failed Newton solve

- **Pages alone:** yes. `restricted-domain.md:44-66` shows Newton leaving the domain with `non_finite`, and search plus Brent recovering. `handle-failures.md:27-38` and `basics.md:141-148` show the `or_else` form. `handle-failures.md:39` says `search` and Brent use only the first element of the pair.
- **Result:** 0.56714329040978384 +- 2.2e-16. The actual error is 3.3e-17 against my 50-digit omega, which is within the bound.
- **Extended part:**
  - **What the failure holds:** after the failed solve, `reason` is `non_finite` and `best` is empty, after 2 evaluations.
  - **Why the reason is `non_finite`:** my own Newton step from 5 lands at -0.507865, where `std::log` gives NaN. `restricted-domain.md:48-50` says the first value that is not finite ends the solve with `non_finite`.
  - **Why `best` is empty:** `handle-failures.md:10-11` and `basics.md:106-107` say `best` is filled "where the solve had a bracket". This solve had none. No bracket was given, and its only two iterates (f(5) = 6.6, then NaN) never showed a sign change.
- **Guesses:**
  - The guide never says that `best` is a `std::optional<Root<T>>`, and no roots example reads it (R2). I wrote `e.best ? e.best->value : ...` by analogy with the quadrature example in `basics.md:190-194`. The reference (`Failure::best`) confirmed it.
  - Whether a solve from a guess can ever fill `best` was a guess from the guide (R1). The reference answers it.
- **Errors:** none.

## Task 5: bisection as a method of your own

- **Pages alone:** yes. I followed `method-of-your-own.md:9-61`, reduced Pegasus to a state that holds only the `Step`, and checked the method with `static_assert(rt::bracketing_method<MyBisection, double>)`. It compiled the first time.
- **Result:** 1.4142135623730954 +- 4.4e-16. The actual error is 3.2e-16, within the bound. The run took **52 evaluations, the same as the library's 52**, as 2 + 50 halvings predicts.
- **Breaking the contract:** I made it report, from its third step on, a point outside its bracket (but inside the caller's bracket). `solve` returned **`invalid_step`**, as `method-of-your-own.md:55-59` says. The failure's `best` was 1.375 +- 0.125, the last step that was checked. The guide does not say what `best` holds after `invalid_step`; `handle-failures.md:10` covers it in general terms.
- **Guesses:**
  - (a) The order of the five members in a braced `Step` (lower, f_lower, upper, f_upper, point). The prose (`method-of-your-own.md:4-5`) names them out of that order. I took the order from the Pegasus code (R5).
  - (b) Whether `point` may be a point where `fn` was never evaluated. I used the midpoint of the new bracket. Only the reference (`Step::point`, "Bisection's midpoint") says this is allowed.
  - (c) What to report when `fn` is exactly 0 at the midpoint. I copied Pegasus's `Step{lo, f_lo, x, 0, x}`.
- **Errors:** none.

## Sentences I had to read twice, and other confusions

- **R1** `roots/handle-failures.md:10` "Where the solve had a bracket, its `best` holds the best point reached". The same wording is in `basics.md:106-107`. For a solve from a guess, "had a bracket" can mean "was given one". The reference says `best` is filled once two iterates have shown a sign change ("Failure::best is empty unless two iterates had shown a sign change"). A reader of the guide may conclude that a solve from a guess never has a `best`. Suggestion: "where the solve had a bracket, given or found by an open method's steps".
- **R2** No page of the roots chapter shows `Failure::best` being read or printed, and no page says it is a `std::optional<Root<T>>`. The only example of reading a `best` is quadrature's (`basics.md:190-194`).
- **R3** `roots/tutorial.md` quotes none of its program's output; every other roots page does. Line 52, "here at most about 1.3e-15", is the largest the bound can be (2 tol(E)), not the `abs_error` the program prints. Lines 74-76 ("The actual error is within `abs_error`...", "a few times 10^-15 at most") also leave the reader with nothing to compare against.
- **R4** `roots/method-of-your-own.md:98-101` lists the includes without `<limits>`, but Pegasus uses `std::numeric_limits<T>::max()`. It builds, presumably because another header provides it.
- **R5** `roots/method-of-your-own.md:4-5, 21-24`: the order of `Step`'s members for aggregate initialisation appears only in the code. The prose also does not say whether `point` must be a point that was evaluated (see Task 5, guess b).
- **R6** `roots/method-of-your-own.md:56` "the ends inside the bracket `start` received". I read `start` first as a noun. Suggestion: "the bracket that `start` received".
- **R7** `roots/method-of-your-own.md:49-51` "That is the first rule for convergence", and `93-94` "That is the second rule". The rule comes before the label, inside a sentence about one case, so I went back to find what "that" was. Suggestion: state the rule first, then call it the first rule.
- **R8** `roots/method-of-your-own.md:75-77` "or one `fn` returning the three values, which a method given as a value or an observer needs". I had to work out that this means: when the method is passed as a value, or with an observer, `fn` must be one callable. The reference (the `solve(fn, dfn, bracket)` entry) says it plainly.
- **R9** `roots/tolerances.md:46-48` "on a function that jumps at 0 it walks as bisection does: 1076 evaluations in [-1, 2]". The function is not named. The note at lines 55-56 ("a bracket that contains 0 inside it is split there first") made me ask why a jump at 0 still needs a walk. Presumably `fn(0)` is not 0, so the walk then goes towards 0 from one side.
- **R10** `roots/index.md:50-51` "Numerixx's open methods finish inside the first sign change their steps cross". "Inside a sign change" made me stop. It means inside the bracket that the first two iterates with opposite signs form.
- **R11** `roots/tutorial.md:99-100` says "Give derivatives says why both must be `double`". `derivatives.md:30-31` states the rule and what happens otherwise (the call does not compile), not why.
- **R12** `roots/tolerances.md:46` and `76`. With `abs_tol = 1e-12`, Brent on x - 1e-200 returns 0 +- 1e-12: an end of the bracket where `fn` is -1e-200 and not 0. With the defaults it returns 1e-200 exactly. This is correct, but only the reference explains it ("Brent steps at least tol(b)"; Brent's point is "the end of the bracket with the smaller |fn|"). Suggestion: one sentence on `tolerances.md`, for example "with `abs_tol` set, any point within it of the sign change may come back, an end of the bracket included".
- **R13** `basics.md:166-168` (outside the chapter): a prose line of 170 columns, and a blank line inside a list item. The HTML renders correctly; I did not check the PDF.
- **R14** `roots/index.md:27-29` "its sixth lands next to the end it replaces and narrows the bracket little, but the next makes up for it". "Its sixth" (the sixth evaluation) and "the end it replaces" each took a second reading.

## Programs' outputs

The programs and the build script are in `C:/Users/kenne/AppData/Local/Temp/claude/s/806395451513/scratchpad/p10-review/reader/`: `task1.cpp` to `task5.cpp` and `build.sh`. (`expand.py` there prints a page with its literalinclude parts filled in.)

Task 1
```
reference (own Newton, 50 digits): 0.7390851332151606416553121
given Dottie number:               0.7390851332151607
Brent [0, 1]                 0.73908513321516056 +- 3.3e-16, actual error 8.0e-17, 9 evaluations: within bound
Newton, pair, from 0.5       0.73908513321516067 +- 3.3e-16, actual error 3.1e-17, 5 evaluations: within bound
Newton, derivative_of, 0.5   0.73908513321516067 +- 3.3e-16, actual error 3.1e-17, 15 evaluations: within bound
```
Task 2
```
search: [231.65625, 254.4375], 14 evaluations
search + Brent: T = 250 +- 1.1e-13, actual error 0.0e+00, 22 evaluations in all (8 in Brent): within bound
```
Task 3
```
Bisection, defaults    1.000000e-200 +- 4.4e-216, actual error 0.0e+00, 717 evaluations (predicted 717): within bound
Bisection, abs 1e-12   9.094947e-13 +- 9.1e-13, actual error 9.1e-13, 41 evaluations (predicted 41): within bound
Brent, defaults        1.000000e-200 +- 4.4e-216, actual error 0.0e+00, 3 evaluations (predicted -1): within bound
Brent, abs 1e-12       0.000000e+00 +- 1.0e-12, actual error 1.0e-200, 3 evaluations (predicted -1): within bound
```
("predicted -1" means I made no prediction for Brent.)

Task 4
```
reference (own Newton on x e^x = 1): 0.5671432904097838729999687
given omega constant:                0.5671432904097839
Newton from 5: reason non_finite, best empty, 2 evaluations
first Newton step from 5 lands at -0.507865
recovered: 0.56714329040978384 +- 2.2e-16, actual error 3.3e-17, 34 evaluations in all: within bound
```
Task 5
```
MyBisection            1.4142135623730954 +- 4.4e-16, actual error 3.2e-16, 52 evaluations: within bound
library Bisection      1.4142135623730954 +- 4.4e-16, actual error 3.2e-16, 52 evaluations: within bound
MyBisection, misreport FAILED: reason invalid_step, best 1.375 +- 1.2e-01, 5 evaluations
```
