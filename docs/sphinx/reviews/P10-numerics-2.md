# Phase 10, second round: numerics-reviewer on the revised roots chapter (commit f60aa01)

`numerics-reviewer` (Opus), 2026-12-18. Saved by the main session as the agent returned it; the run it asked for is
under "Runs (main session)" at the end.

## Method and verdict

I read again only what you named:
- `restricted-domain.md` and `roots_restricted_domain.cpp` (N1; checks 20 to 26);
- the two G11 sentences in `tolerances.md`:48-49 and `other-types.md`:46-47;
- the comments of `Failure` (`roots.hpp`:176-183), of a pole (:3461-3462) and of `solve`'s Errors on `Failure::best` (:3505-3510);
- the two pins in `test_roots_protocol.cpp`:493-537;
- for N4 to N9, the lines that `P10-response.md` names in `choose-a-method.md`, `roots_costs.cpp`, `other-types.md`, `roots_other_types.cpp`, `tutorial.md`, `roots_method_of_your_own.cpp`, `roots_overview.cpp` and `index.md`;
- for N5 and N6, `handle-failures.md`:10-15, `basics.md`:106-110 and `roots_handle_failures.cpp` (G2, checks 14 to 17).

I re-derived every new number and every hand derivation.

**Verdict:** N1 is fixed, and the five new checks hold. N2 to N9 are done as the letter decided. I found no new error in a number or a check. One sentence of the rewritten N1 passage is wider than what is true (N2-1, low), and one test heading is now too broad (N2-2, low).

## Findings

**N2-1. Low, verified. `restricted-domain.md`:98: "From a guess above the root the step goes down, out of the domain" does not hold for a guess just above the root.**
- **Derivation.** Near the root the forward difference's value is set by its step, h = 6.06e-6, not by x:
  - for g = ln(x/1e-12) it is s ≈ (4 ln 6.06e6 - ln 1.21e7) / 1.211e-5 = 3.8e6;
  - for √x - 1e-6 it is s ≈ 525.
- **When the step stays inside.** From x = r(1 + δ) the step is about -f/s. It stays inside the domain when f/s < x:
  - for g: δ/3.8e6 < 1e-12, so δ < 3.8e-6;
  - for √x: 0.5e-6 δ/525 < 1e-12, so δ < 1.05e-3.
- **Two examples.** In each, the first point lands below the root, a sign change shows, and the solve converges:
  - g from 1.000001e-12: step -2.6e-13, to 7.4e-13, where g = -0.30;
  - √x - 1e-6 from 1.0005e-12: step -4.8e-13, to 5.2e-13, where f = -2.8e-7.
- **The other direction holds.** "From below the root the step goes up across it" is true for every guess below the root: the overshoot (r - x)·(1/(s r)) is far larger than r - x for both functions.
- **Fix, two words.** "From a guess well above the root the step goes down, out of the domain" (or "can go down"). The same applies to the plan's sentence of U3 ("depends on the side of the root the guess lies on"), if the editor wants it exact. Probe P1.

**N2-2. Low, verified. `test_roots_protocol.cpp`:493: the heading "best on a bracket wider than the largest value: its bound saturates" now also covers the second pin, whose bound does not saturate (1e308 < max).**
- **Fix.** "... : its bound can saturate". The two comments under it are right.

## Probes for the main session

P1 (N2-1), in the context of `roots_restricted_domain.cpp`, with `g`, `steep` and `steep_slope` as there:
```cpp
auto const g_just_above = rt::solve<rt::Newton>(g, nxx::deriv::derivative_of<nxx::deriv::Forward<2>>(g), 1.000001e-12);
// expect success, |value - 1e-12| <= abs_error + 2e-28 (first point about 7.4e-13, below the root)
auto const steep_just_above = rt::solve<rt::Newton>(steep, steep_slope, 1.0005e-12);
// expect success, |value - 1e-12| <= abs_error + 8e-28 (first point about 5.2e-13)
```

## Checked and correct

**N1 (`restricted-domain.md`:82-99 and checks 22 to 26).**
- "So it does not fail": every node of `Forward<2>` (x, x + h, x + 2h) is positive for x > 0.
- "Millions of times too small" at the shown guess: 4.38e6 against 1e13, 2.3e6 times too small. I derived the same 4.38e6 in round 1, and the run gave 4.3815e6.
- Check 22: the bounds [1e6, 1e7] hold (factors 4.4 and 2.3).
- Check 23: 1e-13 + 2.3026/4.38e6 = 5.26e-7 > 1e-12. This is a hand model of the first step; check 12 checks the solve itself.
- Check 24: the slope at 2e-12 is 3.64e6, the step -1.9e-7, so the point lands below 0 and the solve gives `non_finite`, as run P1a found.
- Check 25: √x - 1e-6 from 5e-13: f = -2.93e-7, slope 525, step +5.6e-10, and f = 2.3e-5 > 0 there. It converges within 8e-28, as run P1b found.
- Check 26: g in [1e-20, 1] converges within abs_error + 2e-28, with the same c as check 6. The author's run gives an error of 2.0e-28 against an abs_error of 6.06e-28.
- Checks 20 and 21 are unchanged, and their comment now says that the side of the guess decides.
- The shown block's comment and the page's lines 64-67 are right.

**N2 (G11).** Both sentences now speak only of a sign change at 0 ("as here", the jump; "as at a jump"). The 2e9 stays tied to `cpp_bin_float_50`'s exponent range. The anchor `a-root-near-zero-set-abs_tol` still exists.

**Tolerances line 44 (R12, a changed line).** Brent's method with `abs_tol = 1e-12` returns 0. Its minimum step tol(0) = 1e-12 puts the next point at 1e-12, above the root. |f(0)| = 1e-300 is the smaller, so b = 0, with width 1e-12 ≤ 2 tol and abs_error 1e-12, which covers 1e-300.

**N3 (U1, U2).**
- `Failure` now says "can saturate ... an abs_error of max may then be no bound", and lists `non_finite` at an end among the empty cases.
- The Errors bullet says the same, and so does the pole comment ("can change sign ..., and is then returned as one").
- All three are true of the code:
  - the seed and a point at an end give max;
  - Bisection's midpoint gives the exact distance to an end;
  - `run` keeps `best` across a lost sign change.
- The second pin (`test_roots_protocol.cpp`:525-537): fn(±1e308) = -1.1e308 and 9e307. Zero first is skipped (NaN). The seed is the upper end, whose bound is max because half_sum = 1e308 > max/2. Bisection's start point is (-1e308 + 1e308)/2 = 0. Its bound is min(max, `distance_bound`(0, ±1e308) = 1e308 exactly), and fn(0) = NaN. So the result is Failure{non_finite, Root{0, 1e308}}, and the sign change at 1e307 lies within the bound.
- The first pin's reworded comment ("can be max, and then need not bound the distance, as here") is right.

**N4 (G4).** "Beaten ... by a method that needs only `fn`'s values, except Ridders on x^20 - 1" now holds on every row:
- min(Bisection, Brent, Toms748, AndersonBjorck) per row is 9, 8, 19, 54 and 5, against Ridders, Illinois and RegulaFalsi;
- the one exception is Ridders' 18 < 19;
- Secant's 9 < Steffensen's 10.

`roots_costs.cpp` check 2 asserts exactly this from the cells that its count checks pin.

**N5 (G3).** `handle-failures.md`:10-15 and `basics.md`:106-108 match the header:
- "The bound is wider than you asked for" holds: a `best` from a step that failed the stop test has a bound > tol(point).
- Check 14: 1/0 - 1 = inf at an end, so no `best`.
- Check 15: the cycle never shows a sign change.
- Check 16, by hand: from 0 the step is 0.5/0.5 = 1, f(1) = 0.5, and the hand-over gives [0, 1] with b = 1. Brent then bisects, since |fa| ≤ |fb|. The next point is 0.5, which is NaN, so best = Root{1, 1}, as the run gave. The check's bounds hold.
- Check 17: 1/(x - 0.5) on [0, 1]: the midpoint lands on the pole, and best = Root{0.5, 0.5}, as in check 13.

**N6 (G2).** The output reads "not_converged after 213 points", and check 12 asserts `points == 213`: the guess plus 212 steps.

**N7.** "About 3.5e-8". Check 5 now asserts that the gap lies in (3.5e-8, 3.6e-8):
- the computed sign change is at the tie 1.4142135977745056, which rounds to the even mantissa 0x3FB504F4;
- that point is 3.5401e-8 from the double √2, and the value lies within 1.26e-15 of it.

**N8.** `tutorial.md`:74 now says "from the rounding in `kepler`".

**N9.**
- `roots_method_of_your_own.cpp`:250-258: c = 2e-16 + 2.3e-16. The rounding of (x·x - 2)·x - 5 is 4.4e-16, 2.2e-16 and 4.4e-16; with the first two carried through ·x it gives 1.8e-15, which over |f'| = 11.2 is 1.6e-16. Half an ulp of 2.09 is 2.2e-16.
- `roots_other_types.cpp`: 2 tol = 1.26e-15, and check 5 now asserts the contract.
- `roots_overview.cpp`:81-89:
  - Below 1: x - 3 rounds by 2.2e-16; t·x = -(2 - ε - ε²) has magnitude in [1, 2), so it rounds by 1.1e-16; +3 is exact and gives 1 + ε + ε²; the last product, 1 - ε², rounds by 5.5e-17. The total is 3.85e-16, so 7.3e-6, against the measured 7.24e-6.
  - Above 1: the comment's 3.3e-16 is valid but loose (tight: 2.2e-16 + 5.5e-17 = 2.75e-16, so 6.5e-6). It is an upper bound, so the check is unaffected.
  - The quotes now match `index.md`:82-83.

## Runs (main session)

P1 was built with GCC 16 (`g++ -std=c++23 -Wall -Wextra -O1`) at f60aa01, as
`p10-review/numerics/probe2.cpp` in the session scratchpad; `g` and `steep` are the program's own.
Calls: `rt::solve<rt::Newton>(g, derivative_of<Forward<2>>(g), 1.000001e-12)` and
`rt::solve<rt::Newton>(steep, derivative_of<Forward<2>>(steep), 1.0005e-12)`.
```
g from 1.000001e-12: 1.00000000000000018e-12 +- 6.06e-28, within abs_error + 2e-28: true
steep from 1.0005e-12: 9.99999999999999778e-13 +- 4.44e-28, within abs_error + 8e-28: true
```
The expectation held: from a guess just above its root, each solve converges within its bound, so the page's
"from a guess above the root the step goes down, out of the domain" holds only for a guess well above the root.
