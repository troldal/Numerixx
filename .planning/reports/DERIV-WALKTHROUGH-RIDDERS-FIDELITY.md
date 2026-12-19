# Fact check of the voice pass on the deriv walkthrough's Ridders part (Phase 10.2)

Date: 19 December 2026. The diff checked: d7208ff (the voice pass), `git show d7208ff -- docs/deriv/WALKTHROUGH.md`,
against the header `include/numerixx/deriv.hpp`, unchanged since 097adc6. Also checked: the statements in the
rewritten ranges at d7208ff (3-6, 127-129, 326-394, 440-443, 538, 543-545, 661, 2296-3043, 3135 and the answers 4,
7, 10 and 11 of section 14). Document line numbers below are those of d7208ff; header lines are those of 097adc6.

## The run

- Codex CLI 0.174.0, model gpt-6.1-sol, read-only, ephemeral; session 01a28d51-0b72-7623-8172-efd727782cca. The
  prompt named the commit, the document, the header and its ranges, and told the reviewer not to open
  `.planning/reports/` or `.scratch/`; Codex reports that it opened neither.
- Its two lists: (A) a sentence of the pass's diff whose new wording states something else; (B) a statement in the
  rewritten ranges that the header does not support. Each finding was checked against the header, by hand
  derivation, by a run of the library (GCC 16, a scratch program outside the repository's files), or against the
  repository's history, before anything was changed.
- The pass's diff was also read sentence by sentence by the executor, independently of Codex.

## Task A: the voice pass

No sentence of the pass states something other than before. Codex accounts for all twelve changed sentences in ten
places (the status lines 4-6; the italics at 336 and 2354; 2355-2356, "(the comment)"; 2482, "this displacement";
2544-2547, the Elm sentence and "implements"; 2737-2738, the agent of "discards"; 2971-2973, 2985-2987 and 3020-3022,
"uncovered" written out; 3385-3387, "is not smooth") and finds each the same claim; the executor's own reading
agrees. "Uncovered" is section 9's word for an estimate below the actual error (2491-2493), and the header uses it in
the same sense (1807-1808, 1872-1873, 1849-1853). Nothing was put back.

Counts: 12 sentences checked, 0 changed in fact, 0 put back.

## Task B: the rewritten ranges

21 findings: 16 adopted and corrected in the walkthrough, 1 adopted with a different wording, 4 declined with the
evidence that the statement stands. The code blocks were not touched: their lines are identical to those at d7208ff,
and Codex confirms that all 13 quoted blocks match the header.

| Id  | Doc. lines | Statement (at d7208ff) | Header | Verdict | Text that stands |
|-----|-----------|------------------------|--------|---------|------------------|
| B1  | 333-334, 2914-2915 | the scan "keeps the entry with the smallest error estimate" | 1825-1830: `change == T(0)` stores the entry and returns, whatever `s.best` holds | adopted | "keeps the entry with the smallest error estimate, or an entry that equals its parent"; in 9: "unless an entry equals its parent: the scan then stores that entry, whatever the best entry before it was" |
| B2  | 2322 | "estimates the error of every entry" | 1825: the loop starts at j = 1 | adopted | "every extrapolated entry" |
| B3  | 352-354, 2824-2825 | `overflows` "if a point or the divisor would not be finite"; "`fits` tests that every point and the divisor are finite" | 822-841: `fits` checks `h <= max / 2q` and `|x| <= max - q h`, a margin | adopted | "`overflows` if `fits` refuses the step, which it does with a margin, so that the points and the divisor stay finite"; "`fits` tests, with a margin (section 6), ..." |
| B4  | 343-345 | `non_finite` "if no tableau reached two finite levels" | 1787-1792 (an entry that would exceed max ends the tableau), 1941-1948, 2033-2037 ("a value of fn or an overflow of the computation") | adopted, own wording | "if no tableau reached two consecutive levels whose entries are finite" |
| B5  | 336-337, 544, 2977 | "at least a quarter of the value" | 1902 `abs_error >= T(math::abs(best.value) / T(4))`; 71-74: "as computed in T (rounded ...)" | adopted | "of the value's magnitude" (II.5); "of the value's magnitude as computed in `T`" (II.10, 9) |
| B6  | 340-342, 2969-2970 | the `abs_error` is the largest of the change, the floor and the distance | 865-876: `distance` saturates at max; 1827, 1898 | adopted | "each distance saturated at the largest value of T"; "which `distance` saturates at `max`" |
| B7  | 2355 | "a typical f' result takes 5 to 11 levels" | 1453: "5 to 11 levels for f' in double and float, 10 to 19 for 50 and 100 digits" | adopted | "a typical f' result in double and float takes 5 to 11 levels" |
| B8  | 2357 | the divisors "are the initial steps" | 1460, 1470: "The divisor of ... default initial step max(\|x\|, 1) / divisor" | adopted | "are the divisors of the default initial steps from section 5" |
| B9  | 2478-2479 | `rounding` is `sum_k \|w_k\| eps \|f_k\|` | 977-995: `value_rounding` is `eps \|f\|`, but at least `denorm_min` for a nonzero f | adopted | `sum_k \|w_k\| value_rounding(f_k)`, with what `value_rounding` is, and the plain form where the values are normal |
| B10 | 2323, 2931-2932 | "Each halving ... multiplies the base rule's rounding by `2^N`", so two stalls end the tableau | 1810-1812: the header's comment says the same ("Each halving multiplies the rounding error of D_i by 2^N, so once two levels improve nothing, more levels only add rounding") | declined | unchanged: the walkthrough explains the code's reason in the code's terms; the factor holds for values of fn of about the same size, which is the case the rule is for |
| B11 | 2488-2489 | the slope "`(f(x+h) - f(x-h)) / 2h`" | 1570-1573: `saturating_quotient(distance(f_plus, f_minus), 2h)`, a magnitude | adopted | "The magnitude of the slope ... `\|f(x+h) - f(x-h)\| / 2h` ... with `distance` and `saturating_quotient`, which saturate at `max`" |
| B12 | 2541-2542 | `ridders` "evaluates fn(x) ... calls the action until the action returns a result" | 2016-2024 (`needs_f0`), 2031-2037 | adopted | "evaluates fn(x) where the table needs it, builds the state, and calls the action until the action returns a result or the budget is spent, when it returns a failure" |
| B13 | 2496 | "Until 5f84e14 the local was called `reach`" | not in the header; the history: `git show 5f84e14` renames `reach` to `k_max` (its message: "the local "reach" holds the largest node K, not detail::reach(); renamed k_max") | declined | unchanged |
| B14 | 2876-2877, 3395 | the central floor "as chosen with the prototype in Phase 3" | 1767-1769 (no phase); `docs/deriv/design.md` 269: "centrally the newest level's, as tuned in Phase 3" | declined | unchanged |
| B15 | 2739-2741, 3385-3387 | a non-finite level means that the function is not smooth near a bad point | 1941-1948, 2035-2036: a level also fails on an overflow of the computation, with every value of fn finite | adopted | item 6 of `advance`: "Then the levels go ..." and "A level whose arithmetic overflowed, with every value of `fn` finite, is discarded in the same way"; Q4: "Where a value of `fn` was not finite, ..." |
| B16 | 2918-2919 | the estimate "is pessimistic, because the parent is the less accurate of the two" | 1805-1806: "the textbook successive-approximation estimate", no claim of pessimism | adopted; the counterexample checked by hand: central f' of `t^3 - 7/8 t^5` at 0 from h = 1 gives D(h) = h^2 - 7/8 h^4, A[0][0] = 1/8, A[1][1] = (4 * 25/128 - 1/8) / 3 = 7/32, change 3/32 below the actual error 7/32 | "the textbook successive-approximation estimate, an estimate of the error and not a bound on it" |
| B17 | 2927-2929 | an exact 0 "then costs 4 to 6 evaluations instead of 64" | 1808-1809: the same count, in the comment | adopted; reproduced: central f' of `t^5` at 0 from h = 1 took 8 evaluations (a constant 4, f'' of a line 5) | "which by the function's comment then costs 4 to 6 evaluations instead of 64. A case that agrees exactly only in a later column costs more." |
| B18 | 2983-2984, 3437-3441 | for a zero derivative "Its estimate is about its floor, so the condition fails" | 1825-1832, 1898-1906 | adopted; reproduced: central f' of `(t - 1)^3` at 1 from h = 2^-51 returned `not_converged`, `best` 0 with abs_error about 2^-1034, after 4 evaluations | "Where its estimate is about its floor, the condition fails"; Q11: "For a zero derivative whose estimate is about the rounding floor, ..." |
| B19 | 3018 | "This "fast descent" came in Phase 5" | 1845-1854 (no phase); `docs/deriv/design.md` 230: "Until Phase 5 the untrusted restart started at half the previous initial step"; `docs/deriv/PHASE5_API.md` 9, 13, 91-92 (item C) | declined | unchanged |
| B20 | 3407-3409 | "A backward table has neither point" | 734-747: `Backward<P>`'s nodes are -(P + N - 1) to 0, so it holds x and no node above 0 | adopted | "A backward table has no node above 0, so it has none of the points `x + h` and `x + 2h`." |
| B21 | 3433-3434 | restarting at 1/64 would "spend the budget before reaching the pole's scale" | 1849-1853, 1862: the slower descent's failures are measured for f'' to f'''' with poles; example 3 is central f' | adopted | "would evaluate again steps that are known to straddle the pole, and spend levels of the budget on them" |

Counts: 21 findings; 17 corrected (16 as proposed or close to it, B4 in its own wording), 4 declined (B10 by the
header's own comment; B13, B14 and B19 by the repository's history and `docs/deriv/design.md`).

## After the corrections

- Every corrected sentence was checked against the header lines in the table; the paragraphs touched were rewrapped
  within 120 columns (the lines over 120 are the 43 of d7208ff, tables and `<summary>` lines).
- The code blocks: identical to d7208ff, line for line.
- The line-reference check of section 9 (each `###`/`####` heading's name declared within its range): 10 headings,
  0 missing. `**The code**` ranges outside section 9 (1047, 1345, 1370, 1755, 2179) date from before this plan and
  are under deferred item 6.
- ASCII: no non-ASCII character. `include/` and `tests/` unchanged against b406228.
