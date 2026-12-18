# Phase 10, stage 6: the author's response to the decision letter

`docs-author`, 2026-12-18, on `P10-decision.md` (19bdd50), with the user's decisions U1 to U7 as recommended (a3e911b).
Each item of the letter, with what was done. U1 and U2 (`include/numerixx/roots.hpp`, `tests/test_roots_protocol.cpp`,
95bf117) are the main session's. The pages agree with the reworded comment of `Failure`: `handle-failures.md` and
`basics.md` say that `best` is filled where the solve had found a sign change before it failed, and list the same
empty cases (`no_sign_change`, `invalid_argument`, `fn` not finite at an end, a guess before a sign change). No page
mentions the saturated bound. Every new number or claim has its check first; each was built and run with GCC.

The two values the letter names as unrun were run first, in a probe at the working tree, and match the letter:
`g` with `Forward<2>` in $[10^{-20}, 1]$ converges to `9.99999999999999778e-13` with `abs_error` `6.06e-28`, so
$|b - 10^{-12}| = 2.0 \times 10^{-28}$, within `abs_error` plus $2 \times 10^{-28}$. Brent's method on
$x - 10^{-300}$ over $[0, 1]$ with `abs_tol = 1e-12` returns the value 0 with `abs_error` $10^{-12}$.

## For the user

| Id | Done |
|---|---|
| U1, U2 | The main session's (95bf117). The pages say "can change sign like a root" (D12), as the header now does |
| U3 | (A). `restricted-domain.md` keeps the `<one-sided>` block, and its two sentences say why it works, in N1's words below. `roots_restricted_domain.cpp` gains the five checks, 22 to 26 (N1) |
| U4 | The editor's |
| U5 (a) | The alias sentence cut on the eight guide pages (G1) |
| U5 (b) | "points" (G2) |
| U5 (c) | `costs.md` unchanged |
| U5 (d) | The bracket's definition on `derivatives.md` kept |
| U5 (e) | No block that reads `best`; the sentence names the type and says to test it (G3) |
| U6 | The main session's (2860504) |
| U7 | The main session's (the backlog) |

## Merged findings

| Id | Done |
|---|---|
| G1 | The parenthesis or clause cut on `choose-a-method.md`, `tolerances.md`, `find-a-bracket.md`, `restricted-domain.md`, `derivatives.md` (the clause of the examples' sentence), `other-types.md`, `handle-failures.md` and `method-of-your-own.md`; kept on `index.md` and `tutorial.md` |
| G2 | `roots_handle_failures.cpp`, `<observe>`: the counter is `points`, the lines read `point {}: x = {}` and `{} after {} points`, and the raw string reads "not_converged after 213 points"; check 12 asserts `points == 213`. No page text changed |
| G3 | `handle-failures.md` as the letter words it. `roots_handle_failures.cpp` gains: Brent's method on $1/x - 1$ over $[0, 2]$ gives `Failure{non_finite, nullopt}` (14); the Newton cycle's failure, `alone`, has an empty `best` (15); Newton's method from 0 on the function with a hole, NaN within 0.1 of 0.5 and $x - 0.5$ elsewhere, with the slope $1/2$, gives `non_finite` with a `best` whose value lies in $[0, 1]$ and whose `abs_error` is at most 1 and at least its distance to 0.5 (16; worked by hand in the comment; the run gives `Root{1, 1}`). `basics.md`: C15 |
| G4 | `choose-a-method.md` as the letter words it. `roots_costs.cpp` holds each row of the bracket table as a named array, and the two guess counts as named constants, all pinned by the existing count checks, and asserts the note from them (2): on every row the fewest of Bisection, Brent, Toms748 and AndersonBjorck is below Ridders, Illinois and RegulaFalsi, except Ridders on $x^{20} - 1$, which is below all four, at 18 against Brent's 19; Secant below Steffensen |
| G5 | `reference.md` as the letter words it |
| G6 | `handle-failures.md`'s `not_converged` entry as the letter words it |
| G7 | `find-a-bracket.md`: "(0.02 away from a guess of 0)". `roots_find_a_bracket.cpp` asserts that the search from 0 evaluates 0, then $-0.02$, then $0.02$ (8) |
| G8 | `method-of-your-own.md`: both paragraphs as the letter words them, with "its own midpoint fallback". The program's comment quotes the new wording and names Pegasus's `advance` as the place of the midpoint |
| G9 | `method-of-your-own.md` as the letter words it |
| G10 | `tolerances.md`: "a function that jumps from $-1$ to 1 at 0"; the counts stay |
| G11 | `tolerances.md` and `other-types.md` as the letter words them |
| G12 | `roots_kepler.cpp` captures its output (`docs::capture`), holds "no root: no_sign_change" in the raw string `failure_output`, and checks that what it printed contains it (7). The other lines stay described by bounds; the program's first comment says why |
| G13 | `tutorial.md`'s last paragraph as the letter words it |
| G14 | `tutorial.md`'s second sentence and `restricted-domain.md`'s search sentence as the letter words them; the bracket section then reads "never leaves its bracket" |
| G15 | `index.md` (both places), `tutorial.md` and `method-of-your-own.md` as the letter words them |
| G16 | `method-of-your-own.md`: the five checks as a list, in the letter's words; the `non_finite` clause stays |

## The critic

| Id | Done |
|---|---|
| C1 | G1 |
| C2 | The roadmap sentence cut; the `or_else` sentence as the letter words it; G6; G3. The note on a pole stays; `roots_handle_failures.cpp` asserts it: Bisection on $1/(x - 0.5)$ over $[0, 1]$ gives `Failure{non_finite, Root{0.5, 0.5}}` (17) |
| C3 | `other-types.md`: "A `float` result has about 7 digits; the precision of a `long double` depends on the platform ([Real types](../basics.md#real-types))."; G11 |
| C4 | G15, G13, G14; "(from an independent program)" |
| C5 | G15; `index.md`: "`abs_error` is the tolerance there ([Set tolerances](tolerances.md)), not 0"; G8 |
| C6 | "so it takes the state by non-const reference" cut; G8; G16; G9 |
| C7 | The $x^3$ sentence as the letter words it |
| C8 | The note on three roots becomes "which has one root here" (the discriminant's `static_assert`); G14; the sentence on $b$ split at "The formula still gives" |
| C9 | `index.md`: the two sentences as the letter words them |
| C10 | G2 |
| C11 | `find-a-bracket.md`: "try another guess ([Handle failures](handle-failures.md#what-each-error-means))"; G7; "The solve that follows narrows it." |
| C13 | `choose-a-method.md`: "*interpolate* (fit a curve through the points so far and step to its zero)"; G4 |
| C14 | G5 |
| C15 | `basics.md`: the `Failure` paragraph and the threads sentences as the letter words them. `deriv/derivative-of.md` and `deriv/index.md` as the letter words them |
| C16 | Nothing to change |

## The docs-reviewer

| Id | Done |
|---|---|
| D1 | G3, C15 |
| D2 | G2 |
| D3 | G7 |
| D4 | G12 |
| D5 | G6 |
| D6 | G13 |
| D7 | G5 |
| D8 | G1 |
| D9 | G14 |
| D10 | `index.md`: "whatever $f$ is: here 52 evaluations for the full precision of a `double`" |
| D11 | G4 |
| D12 | `index.md`: "can change sign like a root"; `find-a-bracket.md`: "A pole can change sign like a root, and `search` then brackets it as one" |
| D13 | `method-of-your-own.md`: "Both receive the tolerances `solve` has checked, a {cpp:struct}`nxx::roots::Tolerance`" |
| D-U1 | U1, the main session's |
| (no id) | The first two with C15. `deriv/handle-failures.md`'s `invalid_argument` bullet as the letter words it |

## The numerics-reviewer

| Id | Done |
|---|---|
| N1 | `restricted-domain.md`: the two passages as the letter words them. `roots_restricted_domain.cpp`, each check with its hand derivation in the comment: `Forward<2>`'s derivative of `g` at $10^{-13}$ lies between $10^6$ and $10^7$ (derived $4.38 \times 10^6$, exact $10^{13}$) (22); the first Newton step with it, $10^{-13} - g / g'$, lands above $10^{-12}$ (derived $5.3 \times 10^{-7}$) (23); `g` from $2 \times 10^{-12}$ gives `non_finite` (derived step $-1.9 \times 10^{-7}$) (24); `steep` from $5 \times 10^{-13}$ converges within `abs_error` plus $8 \times 10^{-28}$ of $10^{-12}$ (25); `g` with `Forward<2>` in $[10^{-20}, 1]$ converges within `abs_error` plus $2 \times 10^{-28}$ (26). Checks 20 and 21 stay; their comment, formerly "It is not a cure", now quotes the new sentences and says that the side of the guess decides |
| N2 | G11 |
| N3 | U1, the main session's |
| N4 | G4 |
| N5 | G3 |
| N6 | G2 |
| N7 | `other-types.md`: "about $3.5 \times 10^{-8}$". `roots_other_types.cpp`, check 5: the distance from $\sqrt 2$ between $3.5 \times 10^{-8}$ and $3.6 \times 10^{-8}$, with N7's derivation of the sign change at 1.4142135977745056 in the comment |
| N8 | `tutorial.md`: "from the rounding in `kepler`" |
| N9 | `roots_method_of_your_own.cpp`: check 2's tolerance is `2e-16 + 2.3e-16`, with the rounding of $(x^2 - 2)x - 5$ worked in the comment. `roots_other_types.cpp`: check 5 asserts `abs_error` at most $2\,\text{tol}$ of the value, and the comment gives $1.26 \times 10^{-15}$. `roots_overview.cpp`: the comment says that $t\,x$ rounds by $1.1 \times 10^{-16}$ and the last product by $5.5 \times 10^{-17}$, so at most $3.85 \times 10^{-16}$ and $7.3 \times 10^{-6}$ below 1, and quotes the page as it now reads. Check 5's bound stays at $8.2 \times 10^{-6}$, now named in the comment as the looser bound: the letter changes the comment only, so the check was not tightened |

## The reader

| Id | Done |
|---|---|
| R1 | G3 |
| R2 | G3; no block (U5e) |
| R3 | G12, G13 |
| R4 | `roots_method_of_your_own.cpp`: `#include <limits>` moved into the `<includes>` block |
| R5 | `method-of-your-own.md`: "its *point* (an end or anything between them, evaluated or not)" |
| R6 | G16 |
| R7 | G8 |
| R8 | G9 |
| R9 | G10 |
| R10 | `index.md`: "finish inside the first bracket their points form" |
| R11 | `tutorial.md`: "([Give derivatives](derivatives.md#from-fn-itself))" |
| R12 | `tolerances.md`: "...says only that it is near zero: Brent's method returns 0 there." `roots_tolerances.cpp` asserts that Brent's method on $x - 10^{-300}$ over $[0, 1]$ with `abs_tol = 1e-12` returns the value 0, with `abs_error` at most $2 \times 10^{-12}$ and covering $10^{-300}$ (21). The run gave 0, so the sentence stands as the letter words it |
| R14 | `index.md` as the letter words it |

## Budgets

By `python docs/sphinx/count_words.py`, for each page that changed:

| Page | Budget | Count |
|---|---|---|
| `roots/index.md` | 675 | 674 |
| `roots/tutorial.md` | 620 | 580 |
| `roots/choose-a-method.md` | 520 | 516 |
| `roots/tolerances.md` | 520 | 518 |
| `roots/find-a-bracket.md` | 380 | 371 |
| `roots/restricted-domain.md` | 560 | 557 |
| `roots/derivatives.md` | 420 | 414 |
| `roots/other-types.md` | 350 | 292 |
| `roots/handle-failures.md` | 610 | 608 |
| `roots/method-of-your-own.md` | 650 | 641 |
| `deriv/index.md` | 700 | 648 |
| `deriv/derivative-of.md` | 300 | 291 |
| `deriv/handle-failures.md` | 500 | 499 |

`roots/reference.md` and `basics.md` changed too; neither has a budget. `roots/costs.md` did not change (209 of 210).

The gates: `ctest --preset gcc -R numerixx_docs_example_roots_` passes all 13, and `cmake --build --preset gcc --target
numerixx_docs` (with `UV_SYSTEM_CERTS=1`) exits 0 with no warning.

## Second round

On the "Second round" section of `P10-decision.md` (`P10-numerics-2.md`, `P10-docs-reviewer-2.md`), on the revision
f60aa01. Wording only; no check of a program changed.

| Id | Done |
|---|---|
| N2-1 | `restricted-domain.md:98`: "From a guess above the root the step goes down, and can leave the domain: from $2 \times 10^{-12}$ this solve fails with `non_finite`, and so does the one on $\sqrt x - 10^{-6}$. In a bracket both converge." The comment of check 24 in `roots_restricted_domain.cpp` quotes the sentence as it now reads |
| N2-2 | Done by the main session after the user's approval (2026-12-18): the heading at `tests/test_roots_protocol.cpp:493` reads "its bound can saturate" |
| D2-1 | `tolerances.md:44`: "... says only that it is near zero: with this `abs_tol`, Brent's method returns 0." (check 21 of `roots_tolerances.cpp`) |
| D2-2 | `basics.md`: "in {cpp:struct}`nxx::roots::Failure`, a point of a bracket in which the solve had found a sign change before it failed ([Handle failures](roots/handle-failures.md#what-each-error-means))"; the paragraph reflowed to 120 columns |

By `python docs/sphinx/count_words.py`: `roots/restricted-domain.md` 558 of 560, `roots/tolerances.md` 520 of 520,
`basics.md` 1921 (no budget).

The gates: `ctest --preset gcc -R numerixx_docs_example_roots_restricted_domain` passes, and `cmake --build --preset gcc
--target numerixx_docs` (with `UV_SYSTEM_CERTS=1`) exits 0 with no warning.

## Codex

On `P10-codex.md`, the user's decisions of 2026-12-18 (findings 1 to 7 adopted) and the editor's wording there. The
checks first, built and run with GCC; then the sentences and the cuts as the editor worded them.

| Item | Done |
|---|---|
| 1 | `handle-failures.md`: "a point and, unless the bracket's width overflows, a bound on its distance to a sign change". No check (it narrows the claim) |
| 2 | `handle-failures.md`: "The bound can be far wider than you asked for". No check |
| 3 | `restricted-domain.md`: "Only a numerical derivative [reaches outside](#a-numerical-derivative-near-the-edge)." after the sentence on Newton's method in a bracket; the cut "even when $x$ is inside". `roots_restricted_domain.cpp` asserts that Newton's method with `derivative_of` of the page's `g`, wrapped to record where it is called, in $[10^{-20}, 1]$ calls `g` at some $x \le 0$ (27); the comment gives the central difference's step, $6.06 \times 10^{-6}$ at every point of the bracket, against the root $10^{-12}$, and does not assert the count |
| 4 | `handle-failures.md`'s note: "A method's point exactly on a pole, where `fn` is infinite, gives `non_finite` instead of a result, unless the bracket already meets the tolerance." `roots_handle_failures.cpp` asserts that Bisection on $1/x$ over $[-1, 1]$ with `abs_tol = 1` returns exactly `Root{0, 1}` (18; the width 2 meets $2\,\text{tol}(0) = 2$ at the start); check 17's comment quotes the new note. `restricted-domain.md`: "`solve` normally stops with an error". The cuts on `handle-failures.md`: "and chain steps on it", "`abs_error` still holds: the sign change is real, but of the wrong kind", "The recovery worked: the program prints only the root" |
| 5 | `index.md`: "..., except among the type's smallest numbers." No check. The trims: "Every method is called as `solve<Method>(fn, start)`, where `start` is a `Bracket` or a guess", "Without a bracket or a good guess", "does not cancel there" |
| 6 | `roots_restricted_domain.cpp`, check 8: the editor's estimate in the comment (a few roundings near 40, each within 7.1e-15, and 20 times an ulp of ln 20, 8.9e-15: at most about 3e-14, below 1e-13). The check is unchanged |
| 7 | The main session's (`docs/roots/design.md`) |

By `python docs/sphinx/count_words.py`: `roots/handle-failures.md` 610 of 610, `roots/restricted-domain.md` 560 of
560, `roots/index.md` 675 of 675. The changed paragraphs are reflowed to 120 columns, with no formula split across a
line (a split one counts as more than one word).

The gates: `ctest --preset gcc -R numerixx_docs_example_roots_` passes all 13, and `cmake --build --preset gcc --target
numerixx_docs` (with `UV_SYSTEM_CERTS=1`) exits 0 with no warning.
