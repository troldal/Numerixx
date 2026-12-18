# Phase 10, stage 5: numerics-reviewer on the roots chapter (commit 2836820)

`numerics-reviewer` (Opus), 2026-12-18. Saved by the main session as the agent returned it; the runs it asked for are
under "Runs (main session)" at the end.

## Method and verdict

I had no shell, so every result below comes from re-deriving the claim or reading the code. I read:
- the eleven pages in `docs/sphinx/roots/`;
- the 13 `roots_*.cpp` programs and their comments;
- `roots.hpp` (all of it) and the relevant parts of `deriv.hpp`;
- `tests/test_roots_bracketing.cpp`, `tests/test_roots_protocol.cpp` and `tests/test_roots_open.cpp`, in the places that bear on the claims;
- `PHASE10_PLAN.md` (the figures, the programs, "After Phase 10.1", "Stage 4");
- the diff of the pages outside the chapter (`outside-chapter.diff`).

I recomputed every count I could derive by hand: bisection counts, the search's points and counts, the open-method cap, the cycle, the stall. I also re-derived every rounding budget (each program's `c`) and the new check 13.

**Verdict:** the mathematics is sound. Every count and tolerance I re-derived holds, and so does the new check 13. The problems:
- one explanation on `restricted-domain.md` that is false and would mislead a reader;
- one statement in the header that a counterexample breaks;
- a few smaller numerical misstatements and stale comments.

## Findings, most severe first

**N1. Major, verified. `restricted-domain.md`:90. "It works where `fn` is tame near the edge, as $\ln(x/10^{-12})$ is" gives the wrong reason.**
- **The derivative is far off for the log too.** `Forward<2>`'s default step for f' is eps^(1/3) max(|x|, 1) = 6.06e-6 (`deriv.hpp` `default_step`). At the guess 1e-13 the stencil (-3 g(x) + 4 g(x+h) - g(x+2h)) / (2h) gives (6.908 + 62.47 - 16.31) / 1.211e-5 = 4.4e6. The exact slope is 1/x = 1e13. So the difference is off by a factor of about 2e6, worse than for the page's counter-case √x - 1e-6, which is off by 670 (525 against 353553).
- **Why the solve works.** The guess 1e-13 lies below the root. The far-too-small slope makes Newton's first step overshoot upwards, to 1e-13 + 2.3026 / 4.4e6 ≈ 5.3e-7, away from the edge. g there is ln(5.3e5) = 13.2 > 0, so the two points bracket the root and the safeguarded bracket finishes.
- **Why the counter-case fails.** Its guess 2e-12 lies above its root 1e-12, so the same overshoot goes down, past the edge.
- **Swapping the sides flips both outcomes:**
  - ln(x/1e-12) from 2e-12: the slope is (-3 ln 2 + 4 ln 6.06e6 - ln 1.21e7) / 1.211e-5 = 3.64e6. The step is -0.693 / 3.64e6 = -1.9e-7, which lands below 0, so the solve gives `non_finite`.
  - √x - 1e-6 from 5e-13: f = -2.93e-7 and the slope is about 525. The step is +5.6e-10, and f(5.6e-10) = 2.26e-5 > 0, so the root is bracketed and the solve converges.
- **What the sentence teaches.** "Tame" is not the criterion. A reader who trusts it for a log-like `fn` started on the far side of the root gets `non_finite`.
- **Fix.** Replace the sentence with one like: "Here it works because the guess lies below the root. The difference underestimates the slope by far, so Newton's first step overshoots upwards, away from the edge, across the root, and the bracket then finishes." Keep the counter-case and say that its guess lies above the root. Point 5 of "Stage 4" ("qualified") needs this correction. Probe P1.

**N2. Minor, verified. `other-types.md`:47-49, and the last advice of `tolerances.md`:48-50. In a multiprecision type, only a sign change *at* 0 costs about 2e9 halvings, not a root near zero.**
- **Where the cost comes from.** For a root r ≠ 0 the walk is about log2(width / (4 eps |r|)) halvings. In `cpp_bin_float_50` (eps = 2^-167; the header's cap 672 = 4 · 168 confirms the bit count) a root at 1e-300 on [0, 1] needs 2^-k ≤ 4 · 2^-167 · 1e-300 = 2^-1161.6. So k = 1162: 1164 evaluations, barely more than double's 1049.
- **Where the 2e9 walk happens.** It applies where the computed sign change lies at 0 itself and `fn` is not exactly 0 there, as at the jump of `tolerances.md`, or at a pole at 0.
- **What is wrong on the pages.**
  - `other-types.md` says "the walk to a sign change near zero can seem never to end". That is false for a root at 1e-300, or at 1e-30 (about 270 halvings).
  - `tolerances.md`'s sentence follows the jump example, so its number is right there. Its advice "whenever a root may lie near zero" carries the same over-generalisation.
- **Fix.** Say "a sign change at 0, such as a jump or a pole there, that `fn` does not evaluate to exactly 0". The advice to set `abs_tol` stays sound. Probe P2.

**N3. Minor, verified, in the ground truth: `roots.hpp`:179-180 (`Failure`) and :3506-3508 (`solve()` Errors). "For a checked bracket whose ends lie more than max apart, abs_error is max ... and no bound" does not always hold.**
- **Why.** The loop replaces the seed with the start's step: its point, with the bound min(width, larger distance to an end). Bisection's point is the midpoint, so its larger distance is about half the width, below max.
- **Counterexample.** fn(x) = (x == 0 ? NaN : x - 1e307) on [-1e308, 1e308], whose ends lie 2e308 > max apart, solved with Bisection.
  - fn(±1e308) have opposite signs. fn(0) is NaN, so zero first is skipped.
  - The start's point is `midpoint` = (-1e308 + 1e308)/2 = 0.
  - Width: `distance_bound` gives max (half_sum 1e308 > max/2). Larger distance: `distance_bound(0, ±1e308)` = 1e308, exactly.
  - So best = Root{0, 1e308}. The advance then hits fn(0) = NaN.
  - Expected: Failure{non_finite, Root{0.0, 1e308}}, not abs_error = max. Here 1e308 is a true bound: the sign change at 1e307 is 1e307 from 0.
- **"No bound" is also too strong.** Brent on the same fn returns Root{1e308, max}, and max does bound its distance: the sign change is 9e307 away.
- **The library's test.** `test_roots_protocol.cpp`:493-522 pins only the Brent case, where the point is an end.
- **Fix (header, to propose to the user).** "The bound can saturate at max, where the distance it bounds may exceed what T holds (a checked bracket whose ends lie more than max apart): an abs_error of max may then be no bound." Probe P3.

**N4. Minor, verified. `choose-a-method.md`:33-34. "Each is beaten on the costs table, except Ridders' method on $x^{20} - 1$: 18 evaluations, where Brent's method takes 19" is false as written.**
- **Evidence.** On that row of `costs.md`:28, Newton and Halley take 11 each, so Ridders is beaten there too. The exception holds only against the methods that need only `fn`'s values (Brent 19, Toms748 21, AndersonBjorck 30).
- **Fix.** "except Ridders' method on $x^{20} - 1$, which takes 18 evaluations where the best method without derivatives, Brent's, takes 19."

**N5. Minor, verified. `handle-failures.md`:10-11, and the same sentence in the `basics.md` diff. "Where the solve had a bracket, its `best` holds the best point reached, with a bound ..." misstates when `best` is filled.**
- **Evidence.** `on_bracket` returns `Failure{non_finite, nullopt}` when `fn` is not finite at an end of the caller's bracket (`roots.hpp`:3411-3412). So a solve that "had a bracket" can fail with an empty `best`, for example Brent on log over [-1, 2].
- **The other direction.** From a guess, `best` is filled once two points showed a sign change, although the caller gave no bracket.
- **What the point is.** It is the last checked point, not the point with the smallest |f|.
- **The bound can be wide.** It is often far wider than the request: check 13 holds Root{0.5, 0.5}.
- **Fix.** "Where the solve had checked a bracket (`fn` finite and of opposite signs at its ends, or at two points of an open method), its `best` holds the last point it checked, with a bound on its distance to the sign change; compare that bound with the accuracy you need." This also settles the plan's open point on how to use `best`.

**N6. Minor, verified. The output quoted on `handle-failures.md` (`roots_handle_failures.cpp`:98) says "not_converged after 213 steps", while `other-types.md`:51 and `method-of-your-own.md`:93 say 212 steps.**
- **Derivation.** `run` returns at `unbracketed == 212` (`iteration_cap<double>` = 4 · 53). The observer is called after the start, then after each of 212 advances: 213 reports for 212 steps and 213 evaluations, as `method-of-your-own.md` says correctly.
- **Fix.** The program counts reports, so print "after {} reports", or count from the first advance (`steps - 1`). The plan lists this as an open point; this settles the numbers.

**N7. Minor, verified. `other-types.md`:20: "its root lies about $3 \times 10^{-8}$ from $\sqrt 2$".**
- **Derivation.** The computed `fn` changes sign at the boundary where x rounds to the next float: the midpoint of 1.41421353816986084 (f < 0 in float) and 1.41421365737915039. A tie rounds to the even mantissa 0x3FB504F4, where f > 0. So the sign change is at 1.4142135977745056, which is 3.54e-8 from √2.
- **The comment agrees.** The program's own comment (`roots_other_types.cpp`:113) says 3.5e-8, and the assertion allows (2e-8, 5e-8).
- **Fix.** "about $3.5 \times 10^{-8}$".

**N8. Low, verified. `tutorial.md`:74: "give or take about $2 \times 10^{-16}$ from the rounding of `std::sin`".**
- **Evidence.** The program's budget (`roots_kepler.cpp`:88-93) is 1.1e-16 from sin (2 ulps of 0.997, times e = 0.5) plus 1.1e-16 from rounding E - e sin E. Their sum, over f' = 0.964, is 2.3e-16. Half of it is not from `std::sin`.
- **Fix.** "from the rounding of `kepler` (`std::sin` and the subtraction)".

**N9. Low, verified. Comments in the programs whose justification does not match the code. The checks themselves hold.**
- **`roots_method_of_your_own.cpp`:250-256.** The comment says "about 10 eps of its terms of up to 9", but `fn` is (x·x - 2)·x - 5, which never forms x^3 ≈ 9.2. Its roundings are 4.4e-16, 2.2e-16 and 4.4e-16 on values 4.39, 2.39 and 5.0, which gives 1.8e-15 · ... /11.16 = 1.6e-16, as `roots_derivatives.cpp` and `roots_costs.cpp` use. The comment also omits the reference's half ulp, 2.3e-16. The tolerance used, 1.8e-15, is about 4.6 times the correct 3.8e-16: loose, not hiding a regression. Use the other programs' "2e-16 + 2.3e-16".
- **`roots_other_types.cpp`:113.** "abs_error <= 2 tol, about 9e-16" is wrong: 2 tol(√2) = 4 eps · 1.414 = 1.26e-15. The assertion `mixed->abs_error < 1e-15` (line 122) is therefore a measured value, deterministic since only `+ - * /` and a float conversion are used, not a consequence of the contract. Label it measured, or assert ≤ 1.26e-15.
- **`roots_overview.cpp`:83-86.**
  - The comment says "x - 3 and t * x round by up to 2.2e-16 each" below 1. In fact t·x ≈ 2 - ε lies in [1, 2), so it rounds by 1.1e-16. The tight bound is 3.85e-16, giving 7.3e-6, against the measured 7.24e-6. The comment's 5.5e-16, giving 8.2e-6, is a valid but loose upper bound, so check 5 holds.
  - The comment quotes page wording that no longer exists ("0 or with the wrong sign ...", "over and over"). Update the quotes.

## Probes for the main session

**P1 (N1), `roots_restricted_domain.cpp` context, with `g` and `steep` as there:**
```cpp
auto const fwd_g = nxx::deriv::derivative_of<nxx::deriv::Forward<2>>(g);
auto const a = rt::solve<rt::Newton>(g, fwd_g, 2e-12);          // expect !a, reason non_finite (step -1.9e-7)
auto const slope = fwd_g(1e-13);                                  // expect about 4.4e6 (exact 1e13)
auto const b = rt::solve<rt::Newton>(steep, nxx::deriv::derivative_of<nxx::deriv::Forward<2>>(steep), 5e-13);
// expect b, with |b->value - 1e-12| <= b->abs_error + 8e-28 (first step to about 5.6e-10, a sign change)
```

**P2 (N2):**
```cpp
using bin50 = boost::multiprecision::cpp_bin_float_50;
int n = 0;
auto const r = rt::solve<rt::Bisection>([&](bin50 const &x) { ++n; return bin50(x - bin50("1e-300")); },
                                        rt::Bracket{bin50(0), bin50(1)});
// expect r, and n = 1164 (2 + 1162: 2^-k <= 4 * 2^-167 * 1e-300 = 2^-1161.6), give or take 1; not about 2e9
```
Do not run the jump at 0 in `bin50`: it takes about 2e9 evaluations.

**P3 (N3):**
```cpp
auto const f = [](double x) { return x == 0.0 ? std::numeric_limits<double>::quiet_NaN() : x - 1e307; };
auto const r = rt::solve<rt::Bisection>(f, rt::Bracket{-1e308, 1e308});
// expect !r, reason non_finite, best == Root{0.0, 1e308} (abs_error 1e308, not max = 1.797e308)
auto const s = rt::solve<rt::Brent>(f, rt::Bracket{-1e308, 1e308});
// expect !s, reason non_finite, best == Root{1e308, max}
```

## Checked and correct

**Counts in `tolerances.md` and `roots_tolerances.cpp`:**
- 1049 for x - 1e-300 on [0, 1]: 997 halvings to [2^-997, 2^-996], then 2^-1047 ≤ 2 tol = 2^-1046.6, so k = 1047. Output abs_error 3.3e-316 = 2^-1048.
- 41 with abs_tol 1e-12: 2^-39 = 1.82e-12 ≤ 2e-12; point 2^-40 = 9.095e-13, abs_error equal to it.
- Brent's 3 on x - 1e-300: the secant point is exactly 1e-300, where fn is exactly 0.
- 1076 on the jump: zero first gives [-1, 0], plus 3 evaluations; every step bisects, since |fa| ≤ |fb|; stop at |b| ≤ 2 denorm_min after 1073 halvings.
- 21 and abs_error 9.5e-7 with rel_tol 1e-6 (k = 19), and 52 with the defaults.
- Newton on x^3 from 1: (2/3)^212 ≈ 5e-38, so no sign change within the cap, `not_converged`. With abs_tol 1e-12 the minimum step crosses 0 after about 66 steps.
- The bound 2e9 for `cpp_bin_float_50` (min_exponent ≈ -2.1e9, static_asserted) and the header's 2e8 for `cpp_dec_float_50` (10^±6.7e7).
- "Within $2 \times 10^{-6}$ relative" for rel_tol 1e-6; "about three significant digits" for 2e-12 at 1e-9.
- Stop test, abs_error ≤ 2 tol(value), tol(value) at an exact zero, defaults and clamps: as in the header.

**The overview (`index.md`):**
- Bisection 52 (2^-50 = 8.9e-16 ≤ 2 tol = 1.26e-15 < 2^-49) and the exact halving on dyadic ends; Brent's widths and its 9.
- The flat step at the 6th evaluation, then the more-than-10,000-fold fall.
- √2 within one ulp: the error is -1.25e-16; `sqrt2_lo` = -9.667e-17 is right.
- "At most about 1e-15 relative" (4 eps = 8.9e-16).
- The shift of a sign change ≈ rounding / |f'|.

**The cancelling cubic:**
- The written-out values are whole multiples of 2^-53 (t·x - 1 exact by Sterbenz).
- The running error bounds: 3.3e-16 above 1 gives 6.9e-6, and below 1 the comment's loose 5.5e-16 gives 8.2e-6.
- The figure's grid: 31 sign changes, 35 zeros, farthest 5.5e-6 > 4e-6. On the fine grid, 7.24e-6.
- Brent at 4.18e-6 with abs_error = tol = 4.4e-16.
- The factored form's exact sign, so its result is 1 - 2^-53 within 3.3e-16.

**The tutorial:**
- One root in [M - e, M + e], since f' ≥ 1 - e and f changes sign at the ends.
- E ≈ 1.49870113351785, sanity-checked by a Newton step.
- 2 tol = 1.33e-15.
- The budget c = 2.31e-16; the residual bound 1.5 (abs_error + c) + 2.2e-16 ≈ 2.6e-15 ("a few times 1e-15").
- `no_sign_change` on [2, 3].

**`find-a-bracket.md`:**
- 27 evaluations: f(0), then 13 rounds of two, with h = 0.02 · 1.5^12 = 2.595 ≥ 2.0946.
- The bracket [1.72995, 2.59493]. The lower side never changes sign, since -x^3 + 2x - 5 ≤ -3.9.
- The points 294/306, 291/309, 286.5/313.5.
- The chain's abs_error 8.9e-16 ≤ 2 tol = 1.86e-15.

**`restricted-domain.md`:**
- Newton from 20 to -19.915, then `non_finite`.
- The search from 1e-4: 29 evaluations, lower side past b at round 9, then probes; the bracket [3.595e-4, 4.893e-4] at round 13. p(1e-4) - 4e6 = +2.3e5, and the lower side stays positive up to the pole.
- Without NaN, the pole is found first on the lower side.
- One real root: the discriminant ≈ -860 from terms ≈ 1e6 (the comment says -857); T_c = 303.8 K.
- Central<2>'s step 6.06e-6, so `not_converged` from the guess 1e-13.
- The √x counter-case slope 525 against 353553.
- Budgets: v (5e-19 against a derived 4.4e-19), e (1.2e-15 + 2.3e-16), 2e-28, 8e-28.

**`derivatives.md`:**
- 7, 6 and 5 evaluations; 3 calls per point with Central<2> (21, 18), and 6 for Halley (30 = 5 · 6); the secant's 8.
- The bound is independent of the derivative (the header's Accuracy).

**`other-types.md`:**
- Fifty correct digits of √2 in `bin50` (2 tol ≈ 3e-50).
- The cap 212 = 4 · 53 and 672 = 4 · 168.
- c = eps √2 against a derived 0.85 eps in float, double and `bin50`, and 0.68 eps in `dec50`.

**`handle-failures.md`:**
- The cycle 0, 1, 0 (f(0) = 2, f'(0) = -2; f(1) = 1, f'(1) = 1), with 213 reports and 213 evaluations.
- The recovered root -1.7692923542386314 with c = 2.5e-16.
- The pole at 4 ulps below fl(1/3), within 2 tol = 3e-16, and the 1024 abs_error heuristic.
- The resonance's |fn| ≈ 4.4e8 at the root.
- **Check 13, derived:** no zero first (0 is an end). The seed is Root{0, 1}, since |f(1)| = |f(0)|. Bisection's start point is 0.5, with width 1 and below = above = 0.5 exactly (`distance_bound`'s Sterbenz boundary case in radix 2). So best = Root{0.5, 0.5}, and fn(0.5) = NaN gives `non_finite`. All the numbers are exact, so the comparison needs no tolerance. This agrees with `test_roots_bracketing.cpp`:297.

**`method-of-your-own.md` and `costs.md`:**
- The Pegasus formulas: the secant through (x1, f1), (x0, g0), with q ∈ (0, 1) and the scaling f1/(f1 + fx).
- The Chebyshev step -t(1 + t f''/(2f')); from 2 it stays below the root (error constant 2A2² - A3 = 0.54 > 0, e³ < 0), giving 213 evaluations at the cap.
- 33 = 2 + 31 against 10.
- Bisection's column (52, 51, 55, 54, 54) derived from log2(width / 2 tol). The other counts are the prototypes', which I did not re-run.
- Each row's c: x^20 - 1 (19 u / 20 = 1.05e-16), (x - 1)^3 (c = 0, exact sign), 1/x - 1, x^2 - 2, Wallis (derived 1.6e-16 ≤ 2e-16).
- Steffensen on 1000 (x^2 - 2) from 1: z = -999 brackets -√2 only.

**`choose-a-method.md`:**
- Brent's worst case (k + 1)^2 - 2.
- Toms748's and AndersonBjorck's at most about 4 evaluations per halving (one bisection per iteration, or guard).
- 156 against 54 on the triple root; "about a sixth as many" (51 against 8 to 9).
- The definition of multiplicity.

**Outside the chapter (the diff):**
- The units (a derivative of order N: value / argument^N; an integral and quadrature's abs_tol: value × argument; roots' abs_tol: argument's units; relative tolerances: none).
- deriv's three reasons and their causes; `not_converged` at 1e-12 with best abs_error ≥ |value|/4 and 70% off (`deriv_handle_failures.cpp`:73-81).
- 1 + 1e-300 = 1 gives `invalid_argument`. The page omits the header's "step too large for x" case, which is not a false claim.

Files: `C:/Dev/XLThermo/Numerixx/docs/sphinx/roots/restricted-domain.md`, `C:/Dev/XLThermo/Numerixx/docs/sphinx/roots/other-types.md`, `C:/Dev/XLThermo/Numerixx/docs/sphinx/roots/tolerances.md`, `C:/Dev/XLThermo/Numerixx/docs/sphinx/roots/choose-a-method.md`, `C:/Dev/XLThermo/Numerixx/docs/sphinx/roots/handle-failures.md`, `C:/Dev/XLThermo/Numerixx/docs/sphinx/roots/tutorial.md`, `C:/Dev/XLThermo/Numerixx/include/numerixx/roots.hpp`, `C:/Dev/XLThermo/Numerixx/docs/sphinx/examples/roots_handle_failures.cpp`, `C:/Dev/XLThermo/Numerixx/docs/sphinx/examples/roots_method_of_your_own.cpp`, `C:/Dev/XLThermo/Numerixx/docs/sphinx/examples/roots_other_types.cpp`, `C:/Dev/XLThermo/Numerixx/docs/sphinx/examples/roots_overview.cpp`.

## Runs (main session)

The three probes were written as one program, `p10-review/numerics/probes.cpp` in the session scratchpad, built with
GCC 16 (`g++ -std=c++23 -Wall -Wextra -O1`, Boost.Multiprecision standalone) at commit 2836820. `g` and `steep` are
the program's own (`roots_restricted_domain.cpp`:61 and :148-151; `steep` returns NaN below 0).

**P1 (N1).** Calls: `rt::solve<rt::Newton>(g, derivative_of<Forward<2>>(g), 2e-12)`; `derivative_of<Forward<2>>(g)(1e-13)`;
`rt::solve<rt::Newton>(steep, derivative_of<Forward<2>>(steep), 5e-13)`.
```
P1a: g from 2e-12: non_finite
P1 slope of g at 1e-13 (Forward<2>): 4.3815e+06 (exact 1e13)
P1b: steep from 5e-13: 1.000000e-12 +- 4.4e-28, |b - 1e-12| <= abs_error + 8e-28: true
```
The expectation held: from above its root the log fails with `non_finite`, the slope at 1e-13 is about 4.4e6, and
√x - 1e-6 from below its root converges within its bound.

**P2 (N2).** Call: `rt::solve<rt::Bisection>` on x - 1e-300 in `cpp_bin_float_50` over [0, 1], counting the calls.
```
P2: bin50 root of x - 1e-300 on [0, 1]: ok, rel err 0.00e+00, n = 1164
```
The expectation held: 1164 evaluations, as derived.

**P3 (N3).** Calls: `rt::solve<rt::Bisection>(f, rt::Bracket{-1e308, 1e308})` and the same with `rt::Brent`.
```
P3 Bisection: non_finite best Root{0, 1e+308} (max = 1.7976931348623157e+308)
P3 Brent: non_finite best Root{1e+308, 1.7976931348623157e+308}
```
The expectation held: Bisection's `best` is Root{0, 1e308}, not abs_error max, against the comment of `Failure`;
Brent's is Root{1e308, max}.
