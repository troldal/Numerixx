# Phase 10, stage 5: docs-reviewer on the roots chapter (commit 2836820)

`docs-reviewer` (Opus), 2026-12-18. The probes are in `C:/Users/kenne/AppData/Local/Temp/claude/s/806395451513/scratchpad/p10-review/docs-reviewer/`: `probe_a.cpp`, `probe_b.cpp`, `probe_c.cpp`, `probe_misc.cpp` and `probe_float.cpp`, with the 13 examples recompiled under `ex/`. Saved by the main session as the agent returned it.

There is one major finding. `handle-failures.md` says when a `Failure` holds a `best`, and the sentence is false. `basics.md` has the same sentence. The other findings are minor or editorial.

**Builds and tests.** I compiled all 13 `docs/sphinx/examples/roots_*.cpp` programs one at a time with GCC 16, using `-Wall -Wextra -Wpedantic -Wshadow -Wconversion -Werror`, which is stricter than the examples' own flags. None gave a warning. `ctest --preset gcc -R numerixx_docs_example_roots_` passes 13 of 13. I did not rebuild `numerixx_docs`. The site under `build/gcc/docs/public/html` was written at 10:48:48, which matches the commit time of 2836820. `count_words.py` gives the same counts as "Stage 4: the edit" (5,478 in total).

## Major

**D1. handle-failures.md:10-11 (and basics.md:106-107): the rule for when `best` is filled is false, and the page leaves out how to use `best`.**
- **What the page says:** "Where the solve had a bracket, its `best` holds the best point reached, with a bound on its distance to the sign change."
- **Why it is false.** Under the page's own use of the word (line 3: "The bracket ... may show no sign change"), `best` is empty after these failures of a solve on a bracket:
  - `no_sign_change`;
  - `invalid_argument`;
  - `non_finite` where `fn` is not finite at an end of the bracket.
- **Evidence for the empty cases:**
  - `roots.hpp:3504-3508` (solve's Errors) and `roots.hpp:176-181` (the comment of `Failure`).
  - Test "roots: the bracket" (`test_roots_bracketing.cpp:224-235`): "No best: no bracket was checked".
  - `probe_a`: every refusal on a bracket prints `best=empty`, and so does `fn` infinite at an end (`contrast: fn inf at end [0, 2]  non_finite  best=empty calls=2`).
- **The opposite case is missing.** From a guess, `best` is filled once two points have shown a sign change (`roots.hpp:3691-3692`; test "roots: open methods, the best point of a failure", `test_roots_open.cpp:369-382`).
- **What can go wrong.** A reader who trusts the sentence writes `*r.error().best` after a bracket solve that failed with `no_sign_change`. That dereferences an empty `std::optional`.
- **The missing advice.** The page never gives the header's rule for using `best` (`roots.hpp:200-201`): "The bound is wider than the tolerance you asked for: compare abs_error with the accuracy you need before you use value."
- **No new program is needed.** D-02's check in `roots_handle_failures.cpp:170-182` already shows a `best` of `Root{0.5, 0.5}`, whose bound is about 10^15 times the request.
- **Fix** (about 45 words; the page is at 593 of 610, so it needs a few cut elsewhere): "If the solve failed after it had checked a bracket with a sign change (on a bracket, after any failure but `invalid_argument`, `no_sign_change` or `fn` not finite at an end; from a guess, once two points showed a sign change), `best` holds the last point checked and a bound on its distance to the sign change. That bound is wider than you asked for: test `best`, and compare its `abs_error` with the accuracy you need." On `basics.md:106-107`, "where the solve had checked a bracket" with a link to this section.

## Minor

**D2. handle-failures.md:67-73 (the quoted output) against other-types.md:50-51 and method-of-your-own.md:93: "213 steps" against "212 steps".**
- The output says `not_converged after 213 steps` and `step 1: x = 0`. The program's `steps` counts the observer's calls: the guess's report plus 212 steps (`roots_handle_failures.cpp:72-77, 113-114`).
- The other two pages, and the header (`roots.hpp:2759`, `:3086`), count 212 steps after the guess.
- A reader comparing the pages would conclude that the cap is 213.
- **Fix in the program:** label the reports as points, `"point {}: x = {}"` and `"{} after {} points"`. Then the output reads `not_converged after 213 points`. That matches the page's own words, "its first six points printed" (line 59) and "The points go from 0 to 1" (line 73), and method-of-your-own.md's "the guess and 212 steps, 213 evaluations".

**D3. find-a-bracket.md:47-50: the scale rule has nothing to say about the guess 0, which the page's own example uses, and "far smaller" is not quantified.**
- **The guess 0.** "Its first points lie a small fraction of the guess's magnitude away from it" gives no step from 0. The header's step there is 1/50 (`roots.hpp:4075`, `:4140`).
- **"Far smaller".** `probe_misc` searches for the root of x - 300:

  | Guess | Result | Evaluations |
  |---|---|---|
  | 1e-3 | bracket | 85 |
  | 1e-30 | bracket | 393 |
  | 1e-35 | `no_sign_change` | 425 (the cap) |

  So "far" means about 33 decades. The cost a reader meets first is evaluations, not a failure.
- **Fix:** "(from 0, at 0.02)" after the first sentence. Optionally, "a guess many decades smaller costs evaluations, and from some 30 decades below the root, runs out of steps". The page is at 379 of 380.

**D4. tutorial.md:88-89: the quoted output `no root: no_sign_change` is not compared by its program.**
- `roots_kepler.cpp` prints it but never calls `docs::capture`, so nothing compares it with the page (evidence rule, Output).
- The exact string is asserted in a test, for the same kind of call (`test_roots_protocol.cpp:1220-1224`).
- **Fix:** capture and compare that one line in `roots_kepler.cpp`, as the other twelve programs do.

**D5. handle-failures.md:19-23: the entry for `not_converged`.**
- "It ran out of steps: they cycled or diverged" does not describe the divergence the tests check. Newton's method on 1/x - 1 from 3 ends with `not_converged` after 10 evaluations because a step can no longer be formed, not at the cap (`test_roots_open.cpp:323-327`; `roots.hpp:3686-3688`).
- The entry also says the error is an open method's only. A bracketing method of your own can return it, and it passes through (`probe_b`: `bracket advance: not_converged`).
- **Fix:** "It ran out of steps, or could not take one: ...", and "(or a method of your own gave up)".

## Editorial

**D6. tutorial.md:108-110: the result of the Newton block is never stated.**
- The text after the `<newton>` block explains the guarantee but not what the run gave: the same E, within its bound, which `roots_kepler.cpp` asserts for `{*r, *n}`.
- The language rule "Explain the code" asks for what it prints. **Fix:** "It finds the same E, within its bound." The page is at 620 of 620, so this needs a cut elsewhere.

**D7. reference.md:3-4: "the concepts below" is a position.**
- The plan says no page says "below", and the language rules ban it. **Fix:** "against the concepts `bracketing_method` and `open_method`".

**D8. The alias sentence on eight guide pages.**
- "(the examples write `rt` for `nxx::roots`)" appears on choose-a-method, tolerances, find-a-bracket, restricted-domain, derivatives, other-types, handle-failures and method-of-your-own.
- The plan (line 53) says only the overview and the tutorial name the alias. The deriv chapter names `dv` on those two pages only.
- The editor's call: either reason a departure in the plan, or cut it (about 8 words a page). Readers who land anywhere argue for keeping it.

**D9. Terms at first use, and one name for the bracket.**
- tutorial.md uses "bracket" at line 4 but defines it at line 36.
- restricted-domain.md uses "the root's bracket" at line 35 but defines it at line 46.
- The definition of a bracket says $f$ (index.md:11, derivatives.md:27, method-of-your-own.md:7) or "the function" (tutorial.md:36). The plan's term list says `fn`; index.md's $f$ is defensible, since it is about continuity.
- "guess" is used without the plan's clause on find-a-bracket, restricted-domain, derivatives and method-of-your-own. Low priority: it is a plain word.

**D10. index.md:27: "52 evaluations for the full precision of a double" reads as general.**
- 52 is the count for this bracket. `probe_misc` gives 53 on [0, 2] and 51 on [1, 1.5]; costs.md has 51 to 55. **Fix:** "here 52".

**D11. choose-a-method.md:33-34: "Each is beaten on the costs table, except Ridders' method on x^20 - 1".**
- On that row Ridders' method is beaten too, by Newton's and Halley's methods (11 each).
- **Fix:** "Each is beaten by a method that uses `fn`'s values only, except ...".

**D12. index.md:46 and find-a-bracket.md:61 say that a pole changes sign like a root.**
- Only a pole of odd order does; $1/x^2$ does not. handle-failures.md:78 says "can". The header has the same wording (`roots.hpp:3460`). This is numerics-reviewer's to judge; "a pole ... can change sign like a root" is enough.

**D13. method-of-your-own.md:23-24: "Both receive the caller's Tolerance".**
- They receive the validated one, raised to the defaults and capped (`roots.hpp:3026`, "the validated Tolerance"; `:656-673`). **Fix:** "the validated tolerances".

## The claims of Phase 10.1

**(a) D-03: a call refused before `fn` is called gives `invalid_argument`. Verdict: true for all three kinds of call. The count of `fn`'s calls is 0 in every case.**
- **Header:**
  - bracket ends: `roots.hpp:993-994`;
  - tolerances: `:659-661`, checked before the bracket or the guess (`:3409-3410`, `:3440-3441`);
  - the guess: `:3443`;
  - search's start: `:4069`.
  - Each `Failure` is built with no `best` (`:3410`, `:3412`, `:3441`, `:3443`, `:4196-4198`).
- **Tests:**
  - "roots: refusals on a bracket", in six types, and "roots: refusals on a bracket, a second method" (`test_roots_bracketing.cpp:243-290`): NaN and infinite ends, negative, NaN and infinite tolerances, `calls == 0`.
  - "roots: refusals from a guess" (`test_roots_open.cpp:389-425`) and "... with derivatives" (`:428-470`): the same.
  - "roots:search: refusals" (`test_roots_search.cpp:258-270`).
- **Probe `probe_a`** (each line shows the reason, then `best`, then the calls of `fn`):
  ```
  bracket: Brent [nan, 2]                      invalid_argument  best=empty calls=0
  bracket: Bisection [1, inf]                  invalid_argument  best=empty calls=0
  bracket: Newton [1, -inf] (pair)             invalid_argument  best=empty calls=0
  bracket: Brent abs_tol = -1                  invalid_argument  best=empty calls=0
  bracket: Brent rel_tol = nan                 invalid_argument  best=empty calls=0
  bracket: Brent abs_tol = inf                 invalid_argument  best=empty calls=0
  bracket: Brent abs_tol = -0.0 (not refused)  ok                best=empty calls=9
  guess: Newton nan                            invalid_argument  best=empty calls=0
  guess: Secant inf                            invalid_argument  best=empty calls=0
  guess: Steffensen -inf                       invalid_argument  best=empty calls=0
  guess: Secant rel_tol = -1                   invalid_argument  best=empty calls=0
  guess: Newton abs_tol = nan                  invalid_argument  best=empty calls=0
  search: nan                                  invalid_argument  calls=0
  search: inf                                  invalid_argument  calls=0
  search: -inf                                 invalid_argument  calls=0
  contrast: fn inf at end [0, 2]               non_finite        best=empty calls=2
  ```
- **Notes.**
  - -0.0 is not negative, so it is raised to the default, not refused. The pages ("a negative tolerance") are right.
  - handle-failures.md:24-25 says "the bracket or the guess", which covers search's start, since find-a-bracket.md calls it a guess.

**(b) D-03: a method of your own passes its own `non_finite` and `not_converged` through, and gets `invalid_step` for any other reason it returns. Verdict: true, from `start` and from `advance`, on a bracket and from a guess.**
- **Header:** `detail::reported`, `roots.hpp:3294-3298`, applied at `:3382` (advance), `:3419` (start on a bracket) and `:3445` (start from a guess). Solve's Errors say the same (`:3500-3501`, `:3689-3690`).
- **The test cases you named do not carry the rule.** "roots:protocol:failure" tests `Failure`'s comparison and formatter. "roots:protocol:methods-of-ones-own" tests Pegasus, Section and SafeNewton succeeding.
- **Where it is tested:**
  - "roots:protocol:loop": `loop_cases`, a `static_assert` at `test_roots_protocol.cpp:213-216`. `not_converged` from `advance` passes through, and a script that runs past its end returns `no_sign_change`, which becomes `invalid_step`.
  - "roots:protocol:best": `best_cases`, `:415-438` on a bracket (from `advance`: `not_converged` and `non_finite` pass; `invalid_argument`, `no_sign_change` and `invalid_step` become `invalid_step`; the same for start's reason) and `:460-480` from a guess.
- **Probe `probe_b`:** a bisection of your own and an open method of your own, each returning the given reason from `advance` after two steps, or from `start`:
  ```
  returns non_finite        bracket advance: non_finite     (best filled)  bracket start: non_finite     (best filled)  guess advance: non_finite      guess start: non_finite
  returns not_converged     bracket advance: not_converged  (best filled)  bracket start: not_converged  (best filled)  guess advance: not_converged   guess start: not_converged
  returns no_sign_change    bracket advance: invalid_step   (best filled)  bracket start: invalid_step   (best filled)  guess advance: invalid_step    guess start: invalid_step
  returns invalid_argument  bracket advance: invalid_step   (best filled)  bracket start: invalid_step   (best filled)  guess advance: invalid_step    guess start: invalid_step
  returns invalid_step      bracket advance: invalid_step   (best filled)  bracket start: invalid_step   (best filled)  guess advance: invalid_step    guess start: invalid_step
  ```
- **Reader task 5** (report a point outside the bracket) also gets `invalid_step` (`best_cases`, `:407-412`: point 2.0 in [0, 1], `seed(error::invalid_step)`).

**(c) D-04: reader task 4, Newton's method on ln x + x from 5 with f' given. Verdict: "its `best` is empty" is true. "No bracket from a guess" is too general as the reason.**
- **Probe `probe_c`:**
  ```
    step [5, 5] f=(6.60944, 6.60944) point 5
  Newton from 5: non_finite
  best has a value: false
  Newton (separate f') from 5: non_finite best=false
  recovered 0.56714329040978384 abs_error 2.22e-16, |r - omega| = 1.11e-16
  search bracket [0.19458007812499956, 1.1556640624999996]
  ```
- **What happens.** The first step, -6.609 / 1.2 = -5.51, lands at -0.508, where the logarithm is NaN. So the solve fails with `non_finite` before any two points have shown a sign change, and `best` is empty (`roots.hpp:3427-3428`, `:3691`).
- **Why the stated reason is too general.** A solve from a guess does fill `best` once a sign change has been found (`test_roots_open.cpp:369-382`). The accurate reason is "no two points had shown a sign change".
- **Can a reader work it out from a page?** Only by inference. handle-failures.md:10 ("Where the solve had a bracket") together with index.md:50-51 (open methods finish inside the first sign change they cross) lets a careful reader conclude it. No page states the rule for a guess, and D1 makes the bracket rule wrong. With D1's fix, the reader can say it exactly.
- **The recovery works.** It lands within 1.1e-16 of the omega constant, with `abs_error` 2.2e-16.

**(d) D-02: the unshown check that returns 13 in `roots_handle_failures.cpp`. Verdict: the derivation holds. The page's sentence agrees with `Failure`'s comment only in part.**
- **Derivation by hand:**
  1. `fn(0) = -0.5` and `fn(1) = 0.5` are finite, of opposite signs and nonzero.
  2. [0, 1] does not hold 0 in its interior, so there is no evaluation at 0 first (`roots.hpp:1008`).
  3. The seed is the lower end, since the two |fn| tie: `Root{0, 1}` (`:3415-3417`).
  4. Bisection's `start` evaluates nothing. It reports `{0, -0.5, 1, 0.5, point = midpoint(0, 1) = 0.5}` (`:2314-2320`, `:777-780`).
  5. The loop checks that report. The numbers are finite, the point lies inside, the step is bracketed and within [0, 1]. The width bound is `distance_bound(0, 1) = 1`. The distance below is `distance_bound(0.5, 0) = 0.5` (exact from 0). The distance above is `distance_bound(1, 0.5) = 0.5` (the boundary of Sterbenz's lemma in radix 2, exact). The larger distance is 0.5 and the bound is min(1, 0.5) = 0.5. The step does not stop, since 1 > 2 tol and 0.5 > tol, so `best = Root{0.5, 0.5}` (`:3357-3368`).
  6. `advance` evaluates `fn(0.5)`, which is NaN, and returns `non_finite` (`:2346-2347`). `reported` passes it through. The result is `Failure{non_finite, Root{0.5, 0.5}}`. 0, 0.5 and 1 are exact doubles, so the exact comparison is right.
- **Against `Failure`'s comment** (`roots.hpp:176-178`):
  - Agrees: `best` is a point of the checked bracket [0, 1], and its `abs_error` bounds the distance to the sign change, which lies in the hole (0.4, 0.6).
  - Disagrees: the page's "where the solve had a bracket" is looser than the header's "holds a checked bracket in which fn changes sign".
  - Missing from the page: the header's "the bracket is wider than the request: compare abs_error ...". This check is exactly such a case: 0.5 against a request of about 2.2e-16. See D1.

## Outside the chapter

I checked each changed paragraph of `outside-chapter.diff` against the headers.

- **basics.md:3-16 ("or from several threads at once").** True. roots.hpp, deriv.hpp and math.hpp have no static or thread-local data. Quadrature's node tables are function-local statics, which the language initialises once and safely, and which are never changed (`quadrature.hpp:947-959`). The voice is right.
- **basics.md:104-109 (every module's error side is a `Failure`).**
  - True: solve, derivative and integrate all return `Failure<T>`, and each module has a `Failure` formatter that writes the reason's name (`roots.hpp:4245`, `deriv.hpp:2305`, `quadrature.hpp:5677`).
  - True for quadrature: its `best` is filled after `not_converged` from a method with an error estimate (`quadrature.hpp:132-160`).
  - True for deriv: "the estimate that a Ridders method reached but does not trust" (`deriv.hpp:160-168`).
  - False for roots: "also holds the best point reached, where the solve had a bracket" has D1's error and needs D1's fix.
- **basics.md, Threads and units (new).**
  - True: the units of a point, step, bracket, root and its bound; of a derivative of order N; of an integral and quadrature's `abs_tol` (`quadrature.hpp:169-170`: `max(abs_tol, rel_tol |value|)`, so the integral's units); a relative tolerance has none.
  - Editorial: "No function of Numerixx keeps state between calls" is, read literally, contradicted by the next sentence's node tables. "keeps no state that changes between calls" would be exact.
  - Editorial: "a type that has none at compile time" is awkward; "a type for which none is built at compile time" is clearer.
- **deriv/derivative-of.md:25-36.** True: "pass `{.step = h}` after `fn`" (`deriv.hpp:2232`, `:2255`). The braced form is for built-in types and `Options<T>{.step = h}` works for every type (`deriv.hpp:184-187`). `deriv_derivative_of.cpp:94-100` asserts it with `Options<double>` and `Options<big>`. The voice is right.
- **deriv/handle-failures.md:89-117.**
  - True: the three values (`deriv.hpp`, `enum class error`).
  - True: `non_finite` covers an overflow ("a difference or a sum ... overflowed").
  - True: `not_converged` with `best` (`deriv.hpp:68-74`).
  - True: the 1e-12 paragraph, asserted by `deriv_handle_failures.cpp:73-81` (not_converged, `best` 65 to 75% off, `abs_error` at least a quarter of the value) and the refusal of h = 1e-300 (`:82-84`).
  - Minor: the `invalid_argument` bullet reads as a complete list but leaves out a step too large for x, and an initial Ridders step that leaves fewer than two levels (`deriv.hpp:85-91`). "x was not finite, a step was not usable (not positive and finite, below the resolution of x, as for h = 10^-300 at 1, or too large)" would cover them.
  - The past tense matches the roots page.
- **deriv/index.md.** True: the sentence on assumed knowledge matches roots/index.md:6 and quadrature/index.md:12; `derivative(fn, x, {.step = h})` matches `deriv.hpp:2090`; and so do the three reasons of the `Failure`.
- **deriv/step.md:51 and 103.** True: "the third argument of `derivative`, `{.step = h}`, sets the step" (`deriv_step.cpp`, `<scaled>`), and a step too small, or not positive and finite, gives `invalid_argument` (`deriv.hpp:85-91`).
- **The Breathe entries.** Both render. `build/gcc/docs/public/html/roots/reference.html` and `deriv/reference.html` each hold `formatter<nxx::<module>::Failure<T>>`, with its brief, its paragraph on the best point not being written, its code example and its `format` member (anchors `_CPPv4I_N3nxx4realEENSt9formatterIN3nxx5roots7FailureI1TEEEE` and `...5deriv7FailureI1TEEEE`), beside the `error` formatters.

## The open points of "Stage 4: the edit"

- **"213 steps" against 212:** a real inconsistency; D2, fixed in the program by labelling points.
- **No example asserts `invalid_step`:** the claims on method-of-your-own.md:57-60 and handle-failures.md:11-12 are true, by (b): the header, "roots:protocol:loop" and "roots:protocol:best", and `probe_b`. No program is needed.
- **Claims only the header and the tests carry:**
  - `invalid_argument` for a start that is not finite: true; (a).
  - `non_finite` for a point exactly on a pole: true. `probe_misc`: Bisection on 1/(x - 0.5) over [0, 1] gives `non_finite`, with `best` filled.
  - "diverged": true that it gives `not_converged` (`roots.hpp:3684`), but the tested case does not run out of steps; D5.
  - A guess far smaller than the root's scale running out of steps: true (`roots.hpp:4145`), and quantified in D3.
- **How to use `best` needs a program:** no. D-02's check already shows a `best` far wider than the request, and the advice is one clause of the header's comment; D1.
- **reference.md says "below":** D7; the fix names the two concepts.
- **derivatives.md:63 types the Halley call in the text:** acceptable. It is the program's call exactly (`roots_derivatives.cpp`, `derivative_of<nxx::deriv::Central<2>, 2>(counted_f)`), it compiles, and its 30 calls are asserted. Moving it into the `<numerical>` marker would satisfy the letter of the rule.
- **costs.md says "fused arithmetic":** no change needed. The link target, basics.md#compile-time, defines it ("fuse a multiplication and an addition into one instruction (a fused multiply-add)").
- **A larger `rel_tol` and the interpolating methods:** agreed, it stays out until a program asserts a count.
- **Budgets:** the counts match. D1 and D6 add words to pages at or near their budgets: handle-failures 593 of 610, tutorial 620 of 620.

## Unrelated

- **U1. roots.hpp:176-181, `Failure`'s comment.** Its list of the cases with an empty `best` leaves out `non_finite` at an end of the bracket. Solve's Errors has it (`:3504`), and the general rule implies it. Also, "holds a checked bracket ... when it fails" does not cover a solve from a guess that found a sign change and lost it, where `best` is kept (`:3370-3372`). A comment pass later; no page depends on it once D1 is fixed.
- **U2. other-types.md:19-20, "A `float` `fn` on a `double` bracket compiles".** True with GCC, with `-Wconversion` too (`probe_float`: 1.4142135977745052, off by 3.5e-08, `abs_error` 8.9e-16). The program's comment says MSVC warns on a float parameter, which `/WX` makes an error. Q4 settled this; noted only.

## Checked and found correct

- **index.md:**
  - Every term is defined at first use, and every link resolves.
  - The figures: their alt texts and captions against `roots_closing_in.cpp` (52 and 9; the halving; the flat sixth step and the drop of more than 10,000 times at the seventh; the last width equal to `abs_error`) and `roots_cancellation.cpp` (31 sign changes, 35 zeros, whole multiples of 2^-53, farthest beyond 4e-6).
  - √2 to within one ulp; a relative bound of about 1e-15; the cubic's 4e-6 and the tolerance at an exact 0; about 7e-6; the claim that rounding shifts the root by about its error over |f'| (`roots.hpp:3517-3521`).
- **tutorial.md:** the bracket [M - e, M + e] and its single root; E to 100 digits; the bound at most about 1.3e-15; the actual error within `abs_error` plus 2.3e-16; the residual; `no_sign_change`; the pair of two `double`s; Newton's guarantee.
- **choose-a-method.md:** every table row against `roots.hpp:2371`, `:2430` and costs.md; multiplicity; 156 against 54; the measured line `Bisection 51, Brent 8, Toms748 9, AndersonBjorck 9`; about a sixth.
- **tolerances.md:**
  - tol(x), the stop test and the 2 tol bound; the defaults and the minimum; the conversion of the braced list.
  - 1049, 41, 3, 1076 and 51; the three outputs; 21 against 52; Newton on x^3; the note on 0.
- **find-a-bracket.md:** the search's order and its result; 27 evaluations; the bracket; the chain's output; 294 and 306, 291 and 309, 286.5 and 313.5; the three misses (`roots.hpp:4150-4153`); `0.0`.
- **restricted-domain.md:**
  - NaN as the signal; the search's path from 1e-4. `probe_misc` shows NaN on the lower side at evaluations 20, 22 and 24, probes back above b, and the bracket at the 29th evaluation.
  - The pole returned without the NaN; -19.9; e; `not_converged` from the guess with a bisection step in the bracket; the 6e-6 step; `Forward<2>` and the √x counter-case.
- **derivatives.md:** the pair, tuple and array forms; 7, 6, 5, 21, 18, 8 and 30; the `int` pair rejected at compile time; the separate form giving the same result; the bound independent of the derivatives (`roots.hpp:3870`).
- **other-types.md:** all four types within their bounds; 50 digits; 3e-8 for the mixed `float`; the cap of 4 times the bits, 212 in `double` (`roots.hpp:612-629`).
- **handle-failures.md:** apart from D1 and D5, the reasons and their causes; the recovery and its output; the cycle 0, 1, 0, 1; observed equals unobserved; the pole test and its three counter-cases; the pole output.
- **method-of-your-own.md:**
  - The protocol's names (`Start`, `Step`, `Tolerance::at`, `bracketing_state_t`, `values`) against the concepts (`roots.hpp:2998-3110`).
  - What `solve` checks, including that a report must lie inside the bracket `start` received, which is the bracket after the evaluation at 0 (`best_cases`, `:217-226`).
  - 10 against 33 evaluations; the stall after nine; the two convergence rules; the call forms (`roots.hpp:3816-3817`); 213 evaluations at `min_step = 0`.
- **costs.md:** every cell is asserted by `roots_costs.cpp`, including the Steffensen footnote's -√2 (27 evaluations).
- **Language and structure.** Each page states its job in its first paragraph and starts from the problem. Code is shown only through `literalinclude`, and each block is explained before and after (except D6). The overview and the tutorial end with what to read next. No page says "site", "page", "click" or "scroll", and only reference.md says "below" (D7). Breathe directives appear on the reference page only.
