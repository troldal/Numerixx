# Phase 10, stage 5: docs-critic on the roots chapter (commit 2836820)

`docs-critic` (Sonnet), 2026-12-18. Saved by the main session as the agent returned it.

Method. I read `docs/sphinx/CLAUDE.md`, `PHASE10_PLAN.md` (including "After Phase 10.1" and "Stage 4"), the eleven roots pages and `reference.md`, `basics.md`, `deriv/index.md`, the first 70 lines of `quadrature/index.md`, the form of `P9-critic.md`, and the diff of the paragraphs outside the chapter. I also grepped the programs and the header for three facts (the observer's output, the `search` step for a guess of 0, and the places where the alias sentence appears). I cannot run `count_words.py`. The savings below are my own counts of prose words. Treat them as +/- 3 per item.

Verdict. The chapter is in good shape. Every page is within budget except `index.md`, and the plan's cuts were made. What is left is about 360 words (about 7%) of repetition and a few hard words:
- One plan rule is broken. The alias sentence "the examples write `rt` for `nxx::roots`" is on ten pages, but the plan says only the overview and tutorial name it, and deriv does it that way.
- The tutorial repeats the overview; `other-types.md` repeats `basics.md`; `handle-failures.md` has a roadmap sentence and a repeat of `basics.md`.
- "Units in the last place" is used on three pages and defined nowhere.
- Two numbers disagree between pages (212 against 213).

I argue against no figure. I would not re-open the plan's decisions (the three sections of `restricted-domain.md`, the `<one-sided>` block, the headings of the overviews). The paragraphs outside the chapter need only small rewordings.

## Word counts against budget

My column is the count after every finding below, with the optional cuts left out. The editor's counts are from `counts.txt`.

| Page | Budget | Editor's count | After my cuts | Verdict |
|---|---|---|---|---|
| index | 675 | 685 | about 674 | over by 10; the reason line half holds (C9); cut and drop the overrun |
| tutorial | 620 | 620 | about 581 | at budget; C4 gives it room |
| choose-a-method | 520 | 515 | about 506 | within |
| tolerances | 520 | 519 | about 485 | within |
| find-a-bracket | 380 | 379 | about 371 | within |
| restricted-domain | 560 | 560 | about 525 | at budget; C8 gives it room |
| derivatives | 420 | 419 | about 401 | within |
| other-types | 350 | 302 | about 235 | within; under budget, but C3 is repetition |
| handle-failures | 610 | 593 | about 520 | within |
| method-of-your-own | 650 | 650 | about 609 | at budget; C6 gives it room |
| costs | 210 | 209 | 210 | within |
| Total without reference.md | about 5,515 | 5,451 | about 5,090 | |

## Findings, most valuable first

**C1. The alias sentence is on eight guide pages too (about 53 words).** This is a plan violation. `PHASE10_PLAN.md` says "The overview and the tutorial are the pages that name the alias `rt`". `PHASE9_PLAN.md` L83 and `P9-plan-critic.md` item 11 settled the same rule for deriv, where `deriv/index.md` and `deriv/tutorial.md` say it once each and the guide pages do not. `basics.md` L7-9 also says it. Each program ends with an includes block that holds `namespace rt = nxx::roots;`.
Cut the parenthesis or clause on these pages:
- `choose-a-method.md` L50 (7 words)
- `tolerances.md` L17 (8)
- `find-a-bracket.md` L11 (8)
- `restricted-domain.md` L20-21 (8)
- `derivatives.md` L5, "and write `rt` for `nxx::roots`" (6)
- `handle-failures.md` L31 (8)
- `method-of-your-own.md` L13 (8)

Do the same on `other-types.md` L10, which C3 already cuts. Keep it on `index.md` L31 and `tutorial.md` L27.

**C2. `handle-failures.md` (about 58 words; 73 with the optional cut).**
- L5-6: cut "This section says what each error means, what to try next, and how to tell a pole from a root." (20 words). It is a roadmap, and the plan says the preamble goes. The three headings say it.
- L29: cut "`or_else` runs a fallback only when the step before it failed." (11). `basics.md` L131 says it. Then: "Here Newton's method from the guess 0 cycles on $x^3 - 2x + 2$, so it gives `not_converged`; the fallback searches ..."
- L19-23: the `not_converged` entry is a fragment chain ("It ran out of steps: they cycled or diverged, or it met ... Or its derivative was 0, or ..."). Rewrite: "Its steps cycled or diverged, it met a [multiple root at 0](...), its derivative [was 0](...), or a numerical derivative failed near [the edge of the domain](...). Give it a bracket instead." This saves 8 words and has one idea per clause. Keep the definition of open method and guess in the opening clause.
- L107-109: cut the note "A point that lands exactly on a pole ... gives `non_finite`" (19). The `non_finite` entry (L17) already says "a value was not finite". If the exact-pole case is worth keeping, it is one clause on that entry.
- L39-40, `<react>` block (about 15 words, 5 code lines and the output block). The block shows `reason` in a `switch`, which is useful, and then repeats `transform` and `value_or` with NaN, which is `basics.md` L133-139. As it stands, the branch never runs: the page ends with "The recovery worked, so the program prints only the root." Keep the `switch` (6 lines, with its default), drop the NaN lines and the output block, and write "To branch on the reason, use a `switch` with a `default`:". The program changes, so the author decides.
- Optional, L73-74: "An observed solve computes exactly what an unobserved one does." (11 words). A reader would not miss it.
- The open point on `best`. Add one clause to L10-11: "compare its `abs_error` with the accuracy you need" (+9 words, fitting the 17 spare). It needs no program. It quotes no number and follows from `abs_error` being a bound. As it stands, the page says what `best` holds and not what to do with it.

**C3. `other-types.md` repeats `basics.md` (about 70 words).**
- L3-5: cut "A `double` holds about 16 significant digits, which suits most problems." (12). Replace the definition of real type with the link: "Every method works in any [real type](../basics.md#real-types)." This saves about 19 words in all.
- L9-10: "A solve runs in the type of its start: the ends of the *bracket* (an interval ...), or the guess. Write them in the type you want, and write `fn` to take that type" is `basics.md` L13-17 nearly word for word. Rewrite: "Write the start in the type you want, and write `fn` to take that type:". This saves about 18 words and drops the bracket clause the page does not need.
- L21-22: cut "Each result is accurate to the precision of its type:". It says nothing, and the next clause ("about 7 digits for `float`; for `long double`, whatever the platform gives it") is `basics.md` L20-22. Keep only the 7 digits for `float`. This saves about 12 words.
- L47-49, the first bullet. It repeats `tolerances.md` L46-52, which the plan says this page should link to. Reduce it to: "**Set `abs_tol` when a root may lie near zero**: the walk to it is far longer ([Set tolerances](tolerances.md#a-root-near-zero-set-abs_tol))." This saves about 25 words.

**C4. `tutorial.md` repeats the overview (about 39 words).**
- L50-52: "`abs_error`, a bound on its distance to the point where `kepler`, as computed, changes sign. With the default tolerances that bound is a few units in the last place: here at most about $1.3 \times 10^{-15}$." is `index.md` L63-65 again. Rewrite: "and `abs_error`, a bound on its distance to a sign change of `kepler` as computed, here at most about $1.3 \times 10^{-15}$." This saves about 13 words and removes the jargon (C5).
- L108-110: "As soon as $f$ has opposite signs at two consecutive points, the root is bracketed, and the method finishes inside that bracket. So its result carries the same kind of bound as Brent's." is `index.md` L49-52. Rewrite: "... to where the tangent crosses zero. Once two points show a sign change, it finishes inside that bracket, so `abs_error` is a bound as before." This saves about 13 words. The tangent stays, as the plan wants.
- L3-5: the roadmap sentence has 29 words and lists the section headings. Rewrite: "This tutorial solves it with Brent's method and with Newton's method." This saves about 12 words.
- L56: "(to 100 digits, from an independent program)" shows 20 digits, so "to 100 digits" is idle. Write "(from an independent program)" (-3).

**C5. Hard words (no words saved).**
- "A few units in the last place" and "one unit in the last place" are on `index.md` L45 and L64-65, `tutorial.md` L52 and `method-of-your-own.md` L47. No page of the manual defines the term (`basics.md` does not). Quadrature uses it often. In the roots chapter, say what is meant: L45 "The root is $\sqrt 2$ to full `double` precision"; L64-65 drop the clause, since "a relative error of at most about $10^{-15}$" already follows; `method-of-your-own.md` L47 "to full `double` precision".
- `index.md` L66: "`abs_error` is the tolerance there, not 0". The tolerance is not defined on the page (it is $\text{tol}(x)$ in `tolerances.md`). Write "`abs_error` is then the tolerance at that point, not 0 ([Set tolerances](tolerances.md))" (+2 or 3 words). Do not do this one unless C9's cuts make room.
- `method-of-your-own.md` L49: "only the midpoint fallback narrows the bracket". No sentence says that `solve` falls back on bisection when a method's point does not shrink the bracket. Say it in a clause: "only `solve`'s bisection fallback narrows the bracket".

**C6. `method-of-your-own.md` (about 41 words).**
- L22-23: cut "so it takes the state by non-const reference" (8). A C++ reader sees `&` in the block.
- L47-51 is 90 words and has two ideas. Compress to: "With `inside = 0`, the textbook method, Pegasus takes 33 evaluations instead of 10: its lower end reaches the `double` just under the root, and only `solve`'s bisection fallback narrows the bracket after that. That is the first rule for convergence: keep every point $\text{tol}(x)$ inside the ends, so that it lands across the root. `solve` cannot check it, but every library method keeps it." This saves about 12 words.
- L91: cut "Chebyshev's method costs what Halley's does." (6). The block does not use it.
- L58-59: "`non_finite` for a number that is not finite" is the first check again ("its numbers finite"). Write "or with `non_finite`" (-5). L55-57 is one sentence of 45 words. It would read better as a bullet list of the five checks (0 words).
- L75-77: "... or one `fn` returning the three values, which a method given as a value or an observer needs:" is 45 words with a hanging clause. Split: "... or one `fn` returning the three values. A method passed as a value, or watched by an observer, needs the second form:" (about +1 word).
- L11-13: the Pegasus sentence is 50 words. Cut "false position, the zero of the line through the bracket's ends, with a twist:" to "false position, with a twist:" if the author thinks a reader can follow the code. This saves about 11 words and is optional.

**C7. `tolerances.md` (about 26 words).**
- L46-52 is one paragraph with four ideas. The 1076 and 51 evaluations (L47-48) are for a function that is not shown. "AndersonBjorck for a sign change at 0" is already in `choose-a-method.md` row 3. Write "... but on a function that jumps at 0 it walks as bisection does; [`AndersonBjorck`](choose-a-method.md) does not." This saves about 10 words.
- L50-52: "From a *guess*, a starting point, Newton's method on $x^3$, whose root 0 is a multiple root, gives `not_converged` with the default `abs_tol`; setting `abs_tol` fixes that too." Rewrite: "From a *guess* (a starting point), Newton's method on $x^3$, whose root 0 is a [multiple root](...), gives `not_converged` unless you set `abs_tol`." This saves about 12 words.
- L55-56 (note): "a bracket that contains 0 inside it is split there first" -> "a bracket with 0 strictly inside it is split at 0 first" (-4).
- Do not add the `rel_tol` saving the editor mentions at L337-338 of the plan. No program asserts it, and the page is complete without it.

**C8. `restricted-domain.md` (about 27 words).**
- L39-42, the note on three roots of van der Waals' equation. A reader of a C++ manual would not miss it. Keep only the fact the page uses, as a clause in L20: "... solve $p(v) - 4\,\text{MPa} = 0$, which has one root at 280 K". This saves about 22 words. If the numerics reviewer wants the caveat, keep the sentence and cut the clause.
- L35-37, 33 words and three ideas. Split it: "From $10^{-4}$ the search meets NaN on the lower side and finds no sign change there; above it finds the root's bracket after 29 evaluations." (saves about 5).
- L18-19 has 38 words. Split it at "but": "...so no gas has $v \le b$. The formula still gives finite pressures for $v < b$, and has a *pole* at $b$, where it grows without bound."

**C9. The reason line for `index.md` (over by 10).** The line says the overview "defines pole and evaluation at first use and links to the failures, beside the what-to-see sentences of its two figures". It holds in part. The definitions (about 17 words) and the link (about 8) are required by the plan's terms and by Phase 10.1. But the what-to-see sentences were already in the 650, so the reason double-counts them, and 10 words can go without loss:
- L81-83: merge the first two sentences into "In the figure the product's values form one smooth curve; the written-out form's are 0 or a few multiples of $1.1 \times 10^{-16}$ of either sign, and change sign 31 times: ..." (-6).
- L51-52: "Unlike a bracketing method they can fail, and the sign change they find need not be the one nearest your guess." -> "They can fail to converge, and may find a sign change far from your guess." (-5, and the old "they can fail" was wrong for a bracketing method, which can also fail with `no_sign_change`).
This gives about 674, so the overrun and its reason line can go. If the author prefers to keep the line, I would still ask for the L51-52 rewording.
- L45-47: the pole clause ("a pole ... changes sign like a root") is repeated at `find-a-bracket.md` L61-62, `handle-failures.md` L78-79 and `restricted-domain.md` L36-37. Each one links. Keep this one as the first mention.

**C10. 212 or 213 (0 words).** `handle-failures.md` quotes `not_converged after 213 steps`. The program counts the observer's reports, which are the guess and 212 steps (`roots_handle_failures.cpp` L72-77 and L113-114: "213 reports and 213 evaluations"). `other-types.md` L51 and `method-of-your-own.md` L93 say 212 steps. A reader sees two numbers for the same cap. Change the program's last `println` to "after {} evaluations" (it asserts `calls == 213`). The text of `handle-failures.md` L73-74 then needs no change, and the page agrees with `method-of-your-own.md`'s "213 evaluations".

**C11. `find-a-bracket.md` (about -6 net).**
- L60-61: cut "try another guess, or check that `fn` changes sign at all" (12). It repeats `handle-failures.md` L14-16.
- L47-50 (add 6 words): the guess 0 is the first example, but the text says the first points lie "a small fraction of the guess's magnitude" away. At 0 that fraction is 0. The header says h = |x0|/50, with 1/50 at x0 = 0 (`roots.hpp` L4140). Add "(for a guess of 0, 1/50)". The reader's first example then matches the rule, and the kelvin example (2%, then 3%, then 4.5%) matches it too.
- L25-26: "It need not be tight: the solve that follows narrows it." follows "the narrowest bracket" in L10. Rewrite: "The solve that follows narrows it." (-4).

**C12. `derivatives.md` (about 12 words).** L27: the bracket definition "(an interval at whose ends $f$ has opposite signs)" is not needed. Write "in $[2, 3]$ and 6 from the guess 2". The plan's "defined on each page that uses it" is for pages that depend on the idea. Here the page is about derivatives. `other-types.md` L9 loses its clause by C3. The typed call in L63 costs 1 word as an inline span, so the editor's note is not worth a program change. Check that the PDF does not overfill the line.

**C13. `choose-a-method.md` (about 9 words).**
- L23-24: "*interpolate*, fitting a line or curve through the points so far and stepping to its zero, which gains digits much faster on a smooth `fn`" is the definition at `index.md` L13-15. Write "*interpolate* (fit a curve through the points so far and step to its zero), which gains digits much faster on a smooth `fn`".
- L33-34 (note): "Each is beaten on the [costs table](costs.md), except Ridders' method on $x^{20} - 1$". It does not say beaten by what. Ridders' method, regula falsi and Illinois beat Brent's method on $(x-1)^3$, and only bisection beats them. Write "Each costs more than Brent's method or bisection on the [costs table](costs.md), except ...". Check this against the table, since "Illinois" and "regula falsi" on $(x-1)^3$ cost 148 and 145 against Brent's 156.

**C14. `costs.md` and `reference.md`.**
- `costs.md` L10: "fused arithmetic" is unexplained. Write "fused multiply-add" (+1 word, 210 of 210). Its link goes to `basics.md#compile-time`, which explains it.
- `reference.md` L4: "the concepts below" is a position word. The plan says no page says "below". Write "A method of your own is checked against these concepts".

**C15. The paragraphs outside the chapter (wording only).**
- `basics.md` L28-33 (the `Failure` paragraph). The third sentence is 47 words. Rewrite:
  "In every module the error is a `Failure`. It holds the error as its `reason`, a value of the module's own error enumeration, listed in its reference. It formats as the reason's name, so you can print or log it directly, as the second line shows. It may also hold a `best`: a {cpp:struct}`nxx::roots::Failure` the best point reached, where the solve had a bracket; a {cpp:struct}`nxx::quadrature::Failure` the best estimate, where a method with an error estimate ran out of work; a {cpp:struct}`nxx::deriv::Failure` the estimate that a Ridders method reached but does not trust."
  This names the common member (`best`) once, ends the 47-word sentence, and drops "error side", which is jargon. The words stay about the same.
- `basics.md` L43-46 ("Threads and units"). Shorten "The tables of nodes that `nxx::quadrature` builds for a type that has none at compile time, such as a multiprecision type, are built once, safely, at their first use, and never changed." (35 words) to "`nxx::quadrature` builds its tables of nodes for a multiprecision type once, safely, at first use." (-12). The rest reads well; the lambda example is concrete.
- `deriv/derivative-of.md` L35-36. "The braced `{.step = h}` is for a step of a built-in type; `Options<T>{.step = h}` works for every type" introduces `Options<T>` without a word of explanation. Write "Write `{.step = h}` for a step of a built-in type, and `Options<T>{.step = h}` for any other type, a multiprecision one included." (+2 words).
- `deriv/index.md` L90-92 puts `invalid_argument` and `not_converged` after a long parenthesis on `non_finite`, which is hard to read. Write "whose `reason` is `non_finite`, `invalid_argument` or `not_converged` ([Handle failures](handle-failures.md)); `non_finite` is, for instance, `fn` returning NaN where a method needed a value."
- `deriv/handle-failures.md` and `deriv/step.md`: the changed paragraphs read well and I have no wording finding. "gives such a value" and the past tense on the `invalid_argument` reasons now match the roots page.

**C16. Figures.** Both earn their place and I propose no cut. Figure 1 replaces three sentences with a picture of a straight line against a cliff; the caption and the two text sentences say what to see, and the flat step has its one clause. Figure 2 shows noise, which words cannot do, and the cubic block after it shows what the noise costs. The alt texts quote the asserted counts (31 and 35).

## Voice against deriv and quadrature

- **Matches.** The three overviews open on a use and then the module; all three have the same assumed-knowledge sentence; all three have the same "Start with [Choose a method]" line under Guide; every guide page ends with "The program needs:"; verb headings are used throughout ("Set tolerances", "Choose a step", "Handle failures"); and `abs_error` is a "bound" in roots and an "estimate" in deriv and quadrature, as the plan says.
- **Differs.**
  - The alias sentence (C1). Deriv has it twice; roots has it ten times. Quadrature repeats it on its guide pages, which is Phase 11's.
  - Sentence length. The roots pages have more 35- to 50-word sentences than deriv, mostly in `handle-failures.md`, `method-of-your-own.md` and `restricted-domain.md` (C2, C6, C8).
  - Jargon. "Units in the last place" is used throughout roots and quadrature and defined nowhere, while deriv defines "machine epsilon" at first use (C5).
  - Roadmaps. Deriv's pages have no "this section says ..." sentence; roots has two (`tutorial.md` L3-5 and `handle-failures.md` L5-6).

## Keep as it is

- `choose-a-method.md`: the table, the multiple-roots section, the counting lambda and the sentence after its output.
- `tolerances.md`: the stop test and the defaults, the walk to 0 with the 1049 and 41 evaluations, the `abs_tol` at every magnitude block and its one sentence ("Choose `abs_tol` from the scale ..."), and the `rel_tol` section.
- `derivatives.md` except C12: the pair, tuple, separate and numerical forms and their counts, and the closing paragraph that the bound never depends on the derivative.
- `find-a-bracket.md`: the three-bullet list of what a search cannot find, and the kelvin example (the plan's decision).
- `restricted-domain.md`: the three sections with their `<nan>`, `<leave>`, `<stencil>`, `<one-sided>` blocks and the $\sqrt x$ counter-case. The plan's decision stands.
- `handle-failures.md`: the error list's links, the "Recover" example, "Watch the steps" with its six quoted points, and the pole test with its heuristic caveat.
- `method-of-your-own.md`: the two rules for convergence and what `solve` checks.
- `index.md`: the figures with their text, the `<brent>` and `<cubic>` blocks, "What you get back" and its advice to write $f$ so that it does not cancel.
- `costs.md`: the tables and the Steffensen footnote.
- The tutorial's plan: Kepler's equation, the two-double reference with its reason, the wrong bracket, and Newton's method from a guess.
- The edit itself: the stage 4 reorderings, the plan's reason lines for the other overruns (none are needed), and the terms across the chapter (`bound`, `bracketing method`, `open method`, `evaluation`, `pole`).

Files read: `C:/Dev/XLThermo/Numerixx/docs/sphinx/roots/*.md`, `C:/Dev/XLThermo/Numerixx/docs/sphinx/basics.md`, `C:/Dev/XLThermo/Numerixx/docs/sphinx/deriv/index.md`, `C:/Dev/XLThermo/Numerixx/docs/sphinx/PHASE10_PLAN.md`, `C:/Dev/XLThermo/Numerixx/docs/sphinx/examples/roots_handle_failures.cpp`, `C:/Dev/XLThermo/Numerixx/docs/sphinx/examples/roots_kepler.cpp`, `C:/Dev/XLThermo/Numerixx/include/numerixx/roots.hpp` (L4137-4164), and the diff and counts in the scratchpad `p10-review/`.
