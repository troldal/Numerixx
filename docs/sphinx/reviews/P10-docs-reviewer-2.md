# Phase 10, second round: docs-reviewer on the revised roots chapter (commit f60aa01)

`docs-reviewer` (Opus), 2026-12-18. My probes are in `C:/Users/kenne/AppData/Local/Temp/claude/s/806395451513/scratchpad/p10-review/docs-reviewer/round2/`: `probe_r2.cpp`, `pin.cpp`, and the nine changed programs compiled there. Saved by the main session as the agent returned it.

D1, my major finding, is fixed, and so are D2 to D13 as the letter decided them. I found no new error of fact. Two new sentences are ambiguous, both editorial: D2-1 and D2-2.

**Builds.** I compiled the nine changed `roots_*.cpp` programs with GCC 16, with `-Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wsign-conversion -Werror`. There were no warnings, and every program returns 0. I rebuilt nothing under `build/`. The working tree is f60aa01 and clean.

## Findings

**D2-1 (editorial). tolerances.md:43-44: "Brent's method returns 0 there" can be misread.**
- **Why it misleads.** "There" has to mean "with `abs_tol = 1e-12`", but nothing in the sentence says so. The next sentence says, with the defaults, "Brent's method reaches the root of $x - 10^{-300}$ in 3 evaluations." Read together, the two seem to contradict each other.
- **The claim itself is true.** Check 21 of `roots_tolerances.cpp` asserts the value 0, with `abs_error` at most 2e-12 and covering 1e-300.
- **Fix:** "...says only that it is near zero: with the same `abs_tol`, Brent's method returns 0."

**D2-2 (editorial). basics.md:107-108: "a point of a bracket that the solve had checked before it failed".**
- **Why it is loose.** A solve that fails with `no_sign_change` has also checked its bracket: it evaluated both ends. Yet its `best` is empty (`probe_r2`: `Brent [2, 3] (no_sign_change)  no_sign_change  best empty`).
- **The precise wording exists.** The header, after U1, says "a bracket in which fn changes sign" (`roots.hpp:176-177`). The link to `handle-failures.md` and the word "may" soften the paragraph, but do not make it exact.
- **Fix:** "a point of a bracket with a sign change that the solve had checked before it failed".

## My adopted findings, checked as decided

- **D1, G3 and C15 (major): done.**
  - `handle-failures.md:10-15` names the type of `best`. It gives the exact rule: on a bracket, any failure but `no_sign_change`, `invalid_argument` and `fn` not finite at an end; from a guess, once two points have shown a sign change. It also says to test `best` and to compare its `abs_error` with the accuracy you need.
  - `probe_r2` agrees in every case:
    ```
    Brent [2, 3] (no_sign_change)                    no_sign_change   best empty
    Brent [1, nan] (invalid_argument)                invalid_argument best empty
    Brent 1/x - 1 on [0, 2] (fn inf at an end)       non_finite       best empty
    Brent hole on [0, 1] (non_finite inside)         non_finite       best filled
    Newton cycle from 0 (no sign change)             not_converged    best empty
    ```
  - The new checks in `roots_handle_failures.cpp`:
    - Check 14: `Failure{non_finite, nullopt}` for `fn` infinite at an end. True.
    - Check 15: the Newton cycle has an empty `best`. True.
    - Check 16: Newton from 0 on the hole. The observed steps are `[0, 0] point 0`, then `[0, 1] point 1`; the next point falls in the hole, and `best` is `1 +- 1`. That is in [0, 1], with a bound of at most 1 and at least |1 - 0.5|, as the comment's derivation says.
    - Check 17: Bisection on 1/(x - 0.5) over [0, 1] gives `Root{0.5, 0.5}`, derived as for check 13. True.
  - The `basics.md` paragraph is right apart from D2-2.
- **D2 (G2): done.** The output now reads `point 1: x = 0` ... `not_converged after 213 points`, and check 12 counts `points == 213`. No page text changed.
- **D3 (G7): done.** `find-a-bracket.md:47` adds "(0.02 away from a guess of 0)". Check 8 of `roots_find_a_bracket.cpp` asserts the search's first points 0, -0.02, 0.02. My "some 30 decades" was not taken, as decided.
- **D4 (G12): done.** `roots_kepler.cpp` now captures its output, holds `no root: no_sign_change` in a raw string, and checks that what it printed contains it (check 7). The program returns 0.
- **D5 (G6): done.** The `not_converged` entry no longer says that a divergence runs out of steps.
- **D6 (G13): done.** "It finds the same $E$, within its bound." Check 2 runs over both roots.
- **D7 (G5): done.** `reference.md` names the two concepts.
- **D8 (G1): done.** The alias sentence remains only on `index.md:31` and in the tutorial's text around its includes block.
- **D9 (G14): done as adapted.** `tutorial.md:4-5` no longer uses "bracket" before line 36. `restricted-domain.md:34-35` defines it at first use, and line 40 drops the second definition.
- **D10: done.** "here 52 evaluations".
- **D11 (G4): done.**
  - The note reads "by a method that needs only `fn`'s values".
  - Check 2 of `roots_costs.cpp` derives it from the cells it pins. For x^20 - 1, Ridders' 18 is below 19, the fewest of Bisection, Brent, Toms748 and AndersonBjorck. On every other row, the fewest of those four is below Ridders', Illinois' and RegulaFalsi's counts; on (x - 1)^3 that is Bisection's 54. From the guess, Secant's 9 is below Steffensen's 10.
- **D12: done.** `index.md:46` and `find-a-bracket.md:61` now say "can change sign like a root". The header's sentence at `roots.hpp:3461-3462` says the same.
- **D13: done.** "Both receive the tolerances `solve` has checked, a `Tolerance`".
- **D-U1 (main session, 95bf117): done.**
  - `roots.hpp:176-183` now lists `non_finite` at an end among the cases with an empty `best`.
  - "had checked ... before it failed" now covers a sign change found from a guess and then lost.
  - The saturation sentence now says that an `abs_error` of max "may then be no bound", here and in solve's Errors (`:3508-3510`).
- **The second test pin** (`test_roots_protocol.cpp:525-537`). I worked it through by hand, and `pin.cpp` compiles it as a `static_assert` against the header, so it holds:
  - The midpoint of [-1e308, 1e308] is 0.
  - Each distance from 0 to an end is exactly 1e308.
  - The width saturates at max, so the bound is min(max, 1e308) = 1e308.
  - The seed is 1e308 with the bound max, because |fn(1e308)| = 9e307 is smaller than |fn(-1e308)| = 1.1e308.
  - `fn(0)` is NaN, so the solve fails with `non_finite` and `best` is `Root{0, 1e308}`.

## Checked and found correct

- **Elsewhere in the changed text, nothing false:**
  - `index.md`: the sixth and seventh evaluations; "the first bracket their points form"; "within one unit in its last digit"; the link for the tolerance at an exact 0.
  - `method-of-your-own.md`:
    - The point is "an end or anything between them, evaluated or not". Bisection's start reports the unevaluated midpoint (`roots.hpp:2314-2320`).
    - The two rules, stated before their cases.
    - "its own midpoint fallback": the program's `advance` takes it.
    - The list of the five checks.
    - "A method passed as a value, or watched by an observer, needs the second form" (`roots.hpp:3816-3817`).
  - `other-types.md`: "about 3.5e-8"; the multiprecision bullet narrowed to a sign change at 0.
  - `restricted-domain.md`: the one root at 280 K and 4 MPa; the claims of the revised Forward<2> paragraph against the new checks 22 to 26, which pass.
  - `tolerances.md`: the jump from -1 to 1; the multiprecision walk narrowed to 0; Newton's method on x^3 "unless you set `abs_tol`".
  - `tutorial.md`: "the rounding in `kepler`"; the link to `derivatives.md#from-fn-itself`.
  - The deriv pages:
    - `deriv/handle-failures.md`: the `invalid_argument` bullet now includes "too large for `x`" (`deriv.hpp:85-91`).
    - `deriv/derivative-of.md`: the two spellings of the step.
    - `deriv/index.md`: the three reasons of the `Failure`.
  - `basics.md` "Threads and units": "keeps state that changes between calls" and the sentence on the node tables, against `quadrature.hpp:947-959`.
- **Cuts the letter decided**, which I did not re-argue:
  - the roadmap sentence of `handle-failures.md` (C2);
  - "so it takes the state by non-const reference" on `method-of-your-own.md` (C6): the block shows the `&`, and the `static_assert` catches a wrong signature.
