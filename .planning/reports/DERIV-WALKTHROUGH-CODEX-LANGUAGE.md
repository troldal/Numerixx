# Codex language review, deriv walkthrough

Date: 12 December 2026.

Read: `docs/CLAUDE.md`, especially "The voice of the walkthroughs"; `C:/Dev/PEDM/.planning/book-plan.md`, section 5.1; `C:/Dev/PEDM/.planning/book-plan/voice.md`; and all 3,202 lines of `docs/deriv/WALKTHROUGH.md`.

This review concerns language only. Code blocks, identifiers and quoted compiler messages are excluded. No earlier review was read, no file was modified, and nothing was built. Locations below are walkthrough line numbers. Editorial estimates overlap where a passage has more than one problem.

## Overall judgement

The machine-written effect is substantial and recurrent. Part I compresses explanations into summaries, particularly I.2, I.3 and I.6. Part II has the highest concentration of missing verbs, packed qualifications and lists standing in for explanations, especially II.4-II.8. Part III repeatedly interrupts its explanations with bold announcements, commentary about comments, and small rhetorical performances; sections A, B, 1-3, 6-9 and 11 are the main concentrations. A full voice pass is needed. Targeted corrections alone would leave the repeated sentence shapes and editorial voice.

## Recurring patterns

### codex-l-1 -- Major: explanations written as notes

Estimated frequency: 8-12 passages in Part I, 20-25 in Part II, and 20-30 in Part III. Tables and genuinely useful labels are excluded from these estimates.

Locations include 48-50, 117-121, 133-134, 154-155; 196-197, 228-230, 260-261, 267-269, 288-292, 307-318, 348-364, 386-387, 450; 1047-1049, 1330-1331, 1669, 1832-1835, 2342-2343, 2560-2586, 2827-2829 and 3127-3129.

Verbs disappear, several operations become noun phrases, and punctuation leaves you to reconstruct the relationship. Part II's contract format does not require the explanation within each field to become shorthand.

**Lines 117-118**

> The engines compute: `stencil_derivative` in one pass; `ridders` in an adaptive loop, which asks `ridders_level` for the base rule's value at each step.

Rewrite:

> The engines compute the derivative. `stencil_derivative` does this in one pass, while `ridders` runs an adaptive loop and calls `ridders_level` for the base rule's value at each step.

**Lines 228-230**

> `default_step<M, N>(x)` (1669). The step `derivative<M, N>(fn, x)` uses, public so that a caller can see it or repeat a rule at twice or half the step. For a stencil eps^(1/(P+N)) max(|x|, 1); for `Ridders` max(|x|, 1) / 32 for f' and / 4 for f'' to f''''; for the one-sided Ridders methods max(|x|, 1) / 32. Non-finite for a non-finite x.

Rewrite:

> `default_step<M, N>(x)` (1669) returns the step used by `derivative<M, N>(fn, x)`. It is public so that you can inspect the step or repeat a rule at twice or half that step. For a stencil, it returns eps^(1/(P+N)) max(|x|, 1). For `Ridders`, it returns max(|x|, 1) / 32 for f', and max(|x|, 1) / 4 for f'' to f''''. For the one-sided Ridders methods, it returns max(|x|, 1) / 32. If x is non-finite, the returned step is non-finite too.

**Lines 288-292**

> Does: checks that every point and the divisor fit (`fits`); then one of three paths. Two nodes (the f' rules `Central<2>`, `Forward<1>`, `Backward<1>`): `difference`, dividing by the distance of the points as rounded. `Central<2>` for f'': `second_difference`, from the actual offsets. Every other rule: checks that h moves x and that neighbouring points differ, then `weighted_sum` with the table, divided by D h, then N - 1 times by h (`divide_by_powers`).

Rewrite:

> Does: first uses `fits` to check that every point and the divisor fit, then follows one of three paths. For the two-node f' rules, `Central<2>`, `Forward<1>` and `Backward<1>`, it calls `difference`, which divides by the distance between the rounded points. For `Central<2>` and f'', it calls `second_difference`, which uses the actual offsets. For every other rule, it checks that h moves x and that neighbouring points differ, then calls `weighted_sum` with the table. It uses `divide_by_powers` to divide that sum by D h and then by h another N - 1 times.

**Lines 1832-1835**

> 1. both values must be finite: `fn` may have returned inf or NaN;
> 2. `f_hi - f_lo` must fit (`sum_fits`): two huge values of opposite sign;
> 3. only now form `(f_hi - f_lo) / dx`;
> 4. the quotient must be finite: a tiny `dx`.

Rewrite:

> First, both values must be finite, because `fn` may have returned inf or NaN. Next, `sum_fits` checks that `f_hi - f_lo` fits, because two huge values of opposite sign can produce an overflowing difference. Only after these checks does the function form `(f_hi - f_lo) / dx`. It then checks that the quotient is finite, because a tiny `dx` can make the quotient overflow.

### codex-l-2 -- Major: a reason or consequence detached from its statement

Estimated frequency: about three passages in Part I, four in Part II and 15 in Part III.

Locations include 184-188; 267-269, 397-400, 411-414; 533-536, 939-941, 1723-1727, 2381-2382, 2576-2577, 2681-2684, 2699-2701, 2709-2711 and 2766-2769.

The recurring movement is statement, explanation, then a short sentence announcing the consequence. Elsewhere, a semicolon leaves the causal relationship unstated. These are often single thoughts that need their connecting words restored.

**Lines 939-941**

> It calls the public `default_step`. It doesn't compute the step privately. So `derivative(fn, x)` and `derivative(fn, x, default_step(x))` are the same computation by construction, a promise the documentation makes. A user can call `default_step` to see the step, or to try twice and half that step.

Rewrite:

> It calls the public `default_step` rather than computing the step privately, so `derivative(fn, x)` and `derivative(fn, x, default_step(x))` are the same computation by construction, as the documentation promises. You can also call `default_step` to inspect the step or try twice and half that step.

**Lines 2381-2382**

> The middle line matters. If the sum saturated to `max`, dividing it by `r - 1` would give a large but finite number that looks like a real floor. Keeping `max` keeps the meaning "unknown".

Rewrite:

> If the sum saturated to `max`, dividing it by `r - 1` would produce a large but finite number that looked like a real floor, so the middle line returns `max` unchanged to preserve its meaning of "unknown".

**Lines 2709-2711**

> If two levels in a row bring no better estimate, rounding has started to win, and more levels will only make it worse: each halving multiplies the rounding of `D` by `2^N`. So the tableau ends. Why two and not one? The comment records a Runge-function case that stopped too early, with an error of 3.7e-5, when one level was allowed.

Rewrite:

> The tableau ends after two consecutive levels bring no better estimate, because rounding has begun to dominate and each further halving multiplies the rounding of `D` by `2^N`. Stopping after one such level was too early in a Runge-function case recorded in the comment, where it left an error of 3.7e-5.

### codex-l-3 -- Major: parentheses carry part of the argument

Estimated frequency: four passages in Part I, six in Part II and 12-15 in Part III. These estimates exclude references, ordinary symbol definitions and incidental examples.

Locations include 60-64, 81-84 and 133-134; 267-269, 299-305, 348-353 and 411-414; 459-460, 1098-1099, 1417-1418, 1429-1431, 1472-1475, 2355-2357 and 2771-2774.

Reasons, consequences and the meaning of measurements repeatedly appear as asides. The main sentence then sounds complete before you have received its explanation.

**Lines 1417-1418**

> For odd N, node 0 is left out (an odd derivative gives it weight 0 anyway); for even N it is included.

Rewrite:

> For odd N, node 0 is left out because an odd derivative gives it weight 0 anyway, whereas for even N it is included.

**Lines 1472-1474**

> `scale(x)` (574-576) returns max (|x|, 1). The default step is proportional to it, which makes the step relative to `x` for large `|x|` (at `x = 1e6` a step of 6e-6 would be below the spacing of the doubles near `x`) and absolute near 0 (at `x = 1e-20` a relative step would be absurdly small).

Rewrite:

> `scale(x)` (574-576) returns max (|x|, 1), and the default step is proportional to this value. This makes the step relative to `x` when `|x|` is large, because at `x = 1e6` a step of 6e-6 would be below the spacing of the doubles near `x`. Near 0, the step is absolute, because at `x = 1e-20` a relative step would be absurdly small.

**Lines 2355-2357**

> Every step saturates, and the two parts are added with `saturating_sum`. The comment gives the measured effect of the second part: the prototype's central f''' of `exp(10x)` on [1, 3] was covered by the estimate (estimate at least the actual error) in 96.3% of the cases without it, and 99.0% with it.

Rewrite:

> Every step saturates, and the two parts are added with `saturating_sum`. In the measurements recorded in the comment, the estimate for the prototype's central f''' of `exp(10x)` on [1, 3] was at least as large as the actual error in 96.3% of cases without the second part. Including that part increased the proportion to 99.0%.

### codex-l-4 -- Major: an explanation repeatedly preceded by a performance

Part III has 197 paragraph or list-item openings in bold. Many are labels; roughly 30-40 instead announce or stress an assertion. There are also about 10-15 staged openings or decorative asides. Parts I and II use this device less, principally around their numbered rules.

Locations include 480, 682, 752, 903, 912, 934, 979, 1010, 1033, 1241, 1564-1566, 1592, 1607, 2191-2192, 2202-2203, 2381, 2603-2604, 2795, 2808 and 2892. "Trick" appears three times, at 1266, 1607 and 2892.

The recurrence makes the explanation sound rehearsed: announce importance, pause, then explain. "As a bonus" and "Then rounding wins" add to that routine. The wit supplies little beyond the ensuing factual statement.

**Lines 480-481**

> The cost is a strict rule. In a constant expression, an operation that produces a NaN is not allowed, and on GCC an overflow to infinity is not allowed either.

Rewrite:

> Computing a derivative in a constant expression restricts the arithmetic you can use, because an operation that produces a NaN is not allowed, and GCC also disallows an overflow to infinity.

**Line 934**

> This function computes the default step and passes it on. Two details matter.

Rewrite:

> This function computes the default step and passes it on.

The following bullets already supply the details. The second sentence contributes only a pause and an instruction to pay attention.

**Lines 2191-2192**

> Why the nominal step `h` here, when the two-point rules use the true spacing? The comment at 1195-1203 explains it.

Rewrite:

> Use of the nominal step `h` instead of the true spacing (comment at 1195-1203)

This is a label for the explanation that follows. The question and promised answer delay that explanation.

**Lines 2892-2893**

> `BackwardRidders` must evaluate `fn` only at `x` and below. The trick: reflect the function. Let `g(t) = fn(-t)`.

Rewrite:

> To evaluate `fn` only at `x` and below, as `BackwardRidders` requires, the code reflects the function by defining `g(t) = fn(-t)`.

### codex-l-5 -- Minor: the text and its comments narrate the explanation

Estimated frequency: about 35 instances in Part III, plus several in the opening material and Part I. The opening statement of scope is excluded.

Locations include 22 and 149; 456-461, 659-661, 759-761, 845, 907, 1195-1206, 1212-1214, 1549, 1590, 1726, 1837, 2044, 2146, 2174, 2336-2338, 2683-2689 and 2910.

"The comment records", "the comment explains" and "the comment gives" become a recurring intermediary between you and the fact. Naming the source is sometimes useful, but the source need not repeatedly perform the explanation.

**Line 149**

> Part II.9 states them in full; Part III shows them in the code.

Rewrite:

> You can read the rules in full in Part II.9 and follow their implementation in Part III.

**Lines 1212-1214**

> Section B derived two formulas by hand. The library needs dozens: five central orders, six forward and six backward orders, each for four derivative orders. Rather than type them in, which invites typos, it generates each table at compile time from its list of points.

Rewrite:

> Beyond the two formulae derived by hand (section B), the library needs tables for five central orders, six forward orders and six backward orders, each for four derivative orders. It generates each table at compile time from its list of points, because typing them all in would invite typos.

**Lines 1726-1727**

> The comment records the case that prompted this. Without it, a `fn` with subnormal values got a floor of exactly 0, and Ridders reported a result that was 192 `denorm_min` off with an error estimate of 0.

Rewrite:

> This check was prompted by a case recorded in the comment, where a `fn` with subnormal values received a floor of exactly 0 and Ridders reported a result that was 192 `denorm_min` off with an error estimate of 0.

### codex-l-6 -- Minor: the owner becomes "the user"

About eight passages keep the reader unnecessarily at a distance, mostly in Part III. Locations include 228-229, 234-236, 280-281, 542, 832-833, 941, 1083-1085, 1475, 2939-2944 and 3030-3032. Not every occurrence of "caller" needs changing; it can identify a particular function.

The most conspicuous instances describe your own decision, tell you what to write, or advise you what to pass.

**Line 542**

> The user writes `return T(t * t);`.

Rewrite:

> Write `return T(t * t);`.

**Lines 832-833**

> The user decided that a derivative above the first in `float` (or any type as coarse) should produce a compiler warning, because the result has few correct digits.

Rewrite:

> You chose a compiler warning for a derivative above the first in `float`, or any equally coarse type, because the result has few correct digits.

**Line 1475**

> When that is false, the user should pass a step.

Rewrite:

> If `fn` does not vary on that scale, you should pass a step explicitly.

### codex-l-7 -- Editorial: contractions throughout the older part

There are 69 contraction tokens outside fenced code blocks: none in Parts I and II, all in Part III. They extend from its introduction to the final questions and glossary. This is a document-wide requirement to apply, rather than a judgement that each contraction sounds machine-written.

**Lines 531-532**

> Boost.Multiprecision, by default, doesn't compute `a + b` when you write it.

Rewrite:

> Boost.Multiprecision, by default, does not compute `a + b` when you write it.

**Lines 2617-2618**

> When either fails, we've reached the resolution of `x`: the step can't get any smaller and remain meaningful.

Rewrite:

> When either condition fails, the step has reached the resolution of `x`, which means it cannot become any smaller and remain meaningful.

**Lines 2990-2991**

> At this point the real type `T` isn't known (it is decided at each call `d(x)`), so the callable and exactness checks can't be made yet.

Rewrite:

> At this point the real type `T` is not known, because it is decided at each call `d(x)`, so the callable and exactness checks cannot be made yet.

## Isolated sentence

### codex-l-8 -- Minor: the subject is described as its body

**Line 818**

> Each one is a one-line body that forwards to `detail`.

"Each one" refers to an overload. The sentence identifies the overload with its body, which makes the construction unnecessarily loose.

Rewrite:

> Each overload has a one-line body that forwards the call to `detail`.

## Passages to keep as models

- **Part I, lines 66-69:** the known powers in the base's error lead directly to the reason for combining neighbouring levels.
- **Part II, lines 401-402:** "Calls into the library are qualified ... so argument-dependent lookup cannot pick a function from the namespace of a user's type." A decision and its reason occupy one complete sentence.
- **Part III, lines 1938-1940:** the explanation of the two slopes and the distance between interval midpoints patiently translates the formula into an argument.
- **Part III, lines 909-910:** "A computed derivative that nobody reads is almost certainly a bug." The understatement carries a concrete judgement and needs no staged introduction.