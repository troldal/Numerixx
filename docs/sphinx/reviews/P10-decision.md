# Phase 10, stage 5: the editor's decisions on the reviews of the roots chapter (2836820)

`docs-editor`, 2026-12-18, on `P10-critic.md` (C), `P10-docs-reviewer.md` (D), `P10-numerics.md` (N) and
`P10-reader.md` (R); this editor did not make the edit of stage 4. The reviewers agree on the chapter's shape, its
figures and its numbers: every count and bound they derived again holds, the 13 programs pass, and the reader did all
five tasks from the pages alone, with no wrong result. What they found is two false sentences (why the one-sided
difference works on `restricted-domain.md`, and when a `Failure` holds a `best` on `handle-failures.md` and
`basics.md`), one header comment that a probe contradicts, two page numbers that disagree (212 and 213 steps), and
repetition and wording. Findings that say the same thing are merged under one decision; each adopted finding says what
the author changes and which program asserts it.

**The user's decisions (2026-12-18): U1 to U7 all as recommended.** U1: the comment of `Failure` and the last
sentence of solve's Errors on `Failure::best` reworded as proposed, the comment of `test_roots_protocol.cpp:493-522`
reworded and N3's Bisection case added as a second pin. U2: "can change sign like a root, and is then returned as
one", with U1. U3: (A), the `<one-sided>` block kept with the true explanation and five new checks. U4: (a) to (e).
U5: (a) to (e) as decided. U6: the `\relax` in `conf.py`, made by the main session in stage 6. U7: to the backlog,
after Phase 11.

## For the user

**U1. The comments on `Failure::best`, `roots.hpp:176-181` and `roots.hpp:3504-3508` (N3, D-U1). A proposal only.**
Two things in them are not true of the code. (a) "For a checked bracket whose ends lie more than max apart, abs_error
is max, the largest value of T, and no bound." The main session ran N3's probe at 2836820 (`P10-numerics.md`, Runs,
P3), on `x == 0 ? NaN : x - 1e307` over $[-10^{308}, 10^{308}]$:

```
P3 Bisection: non_finite best Root{0, 1e+308} (max = 1.7976931348623157e+308)
P3 Brent: non_finite best Root{1e+308, 1.7976931348623157e+308}
```

Bisection's bound is $10^{308}$, not max, and it is a true bound (the sign change is $10^{307}$ from 0). Brent's is
max, and it is a bound too (the sign change is $9 \times 10^{307}$ from $10^{308}$). So "is max" and "no bound" both
fail. The library is right in both runs; only the sentence is wrong. (b) The comment of `Failure` lists the cases
with an empty `best` without "`non_finite` at an end of the bracket", which solve's Errors has, and its words "holds a
checked bracket ... when it fails" leave out a solve from a guess that found a sign change and lost it, where `best` is
kept (`roots.hpp:3370-3372`). The reference of the manual is generated from these comments, so it prints them.

`Failure`, old:

```
solve() and search() return one in place of a result. best is filled only where solve() holds a checked
bracket in which fn changes sign when it fails: its value is a point of that bracket and its abs_error bounds
the distance from that point to the sign change, as in a Root, but the bracket is wider than the request. The
bound saturates at max, as a Root's does (solve(), Accuracy): for a checked bracket whose ends lie more than
max apart, abs_error is max, the largest value of T, and no bound. best is empty from a guess before a sign
change was found, for error::invalid_argument and error::no_sign_change, and always from search().
```

`Failure`, proposed:

```
solve() and search() return one in place of a result. best is filled only where solve() had checked a bracket
in which fn changes sign before it failed: its value is a point of that bracket and its abs_error bounds the
distance from that point to the sign change, as in a Root, but the bracket is wider than the request. The
bound can saturate at max, the largest value of T, as a Root's does (solve(), Accuracy): where the ends of a
checked bracket lie more than max apart, the distance may exceed what T holds, and an abs_error of max may
then be no bound. best is empty from a guess before a sign change was found, for error::invalid_argument,
error::no_sign_change and error::non_finite at an end of the bracket, and always from search().
```

solve's Errors, the last sentence of the bullet on `Failure::best`, old:

```
That bound saturates at max as a Root's does (Accuracy): for a checked bracket whose ends lie more than max
apart it is max, the largest value of T, and no bound.
```

proposed:

```
That bound can saturate at max, the largest value of T, as a Root's does (Accuracy): where the ends of a
checked bracket lie more than max apart, the distance may exceed what T holds, and a bound of max may then
be no bound.
```

With it, a proposal for `tests/test_roots_protocol.cpp:493-522`, which pins only Brent's case and whose comment
repeats the general sentence ("best's abs_error is max ... and no number of T bounds the distance"): reword the
comment to "can be max, and then need not bound the distance, as here", and add N3's case as a second pin:
Bisection on that function over $[-10^{308}, 10^{308}]$ gives `Failure{non_finite, Root{0.0, 1e308}}`, by the
derivation in N3 (the start's point is the midpoint 0, and its bound is the distance to an end, which is exact). I
recommend all three changes. No page of the chapter depends on them: no page mentions the saturated bound, and G3
below makes the pages right on their own.

**U2. "A pole ... changes sign like a root" in the header, `roots.hpp:3460-3461` (D12). A proposal only.** Only a
pole of odd order changes sign; $1/x^2$ does not. The pages say it the same way and change to "can" (D12, below), so
the pages will then be more exact than the header, which stays true only for the poles it means. Old: "A pole inside
the bracket changes sign like a root, and is returned as one (see Preconditions)". Proposed: "A pole inside the
bracket can change sign like a root, and is then returned as one (see Preconditions)". The sentence of `search()` at
`roots.hpp:4151-4152` ("A pole brackets like a root (tan x from 1.4)") gives an example and can stay. I recommend it
with U1's change, as one pass over the comments; it is not urgent.

**U3. The one-sided difference on `restricted-domain.md`, and the plan's sentence on it (N1, major).** The page says
`Forward<2>` "works where `fn` is tame near the edge, as $\ln(x / 10^{-12})$ is". That is the plan's own sentence
(the Holds cell of `restricted-domain.md`, the page's bullet, and point (5) of "Stage 4: the edit"), and it gives the
wrong reason. The main session's run of N1's probe (`P10-numerics.md`, Runs, P1):

```
P1a: g from 2e-12: non_finite
P1 slope of g at 1e-13 (Forward<2>): 4.3815e+06 (exact 1e13)
P1b: steep from 5e-13: 1.000000e-12 +- 4.4e-28, |b - 1e-12| <= abs_error + 8e-28: true
```

The difference is two million times too small on the logarithm, worse than on the page's counter-case $\sqrt x$. The
shown solve works because its guess lies below the root: Newton's step, far too long, goes up, away from the edge and
across the root. From a guess above the root the same logarithm fails with `non_finite`, and $\sqrt x - 10^{-6}$ from
below its root converges. So the side of the guess decides in both cases, not the function. A reader who trusts
"tame" gets `non_finite`. The deriv chapter already says the right thing (`deriv/one-sided.md:49-53`: avoid the
one-sided stencils where `fn` changes fast near its edge, and start Newton's method in a bracket), so the two chapters
now disagree.

The page changes in any case (N1, below). What you decide: you kept the `<one-sided>` block and its counter-case at
the plan review (decision 6), on the premise that is now false. (A) Keep the block and tell the truth about it: the
difference does not fail, its value is far off, the solve works from below the root and fails from above, and a
bracket is the safeguard. Five new checks in `roots_restricted_domain.cpp`; the page stays within 560 (557 with the
text below). (B) Drop the block: the section then says in two sentences that a one-sided difference does not fail at
the edge but is far off there, with the counter-case, and sends the reader to a bracket. I recommend (A): the block
now shows something worth seeing, and the reader of the deriv chapter is sent here for it. With either, the plan's
three places change to: "a one-sided difference does not fail at the edge, but is far off there; whether a solve from
a guess then works depends on the side of the root the guess lies on; a bracket is the safeguard".

**U4. Changes to the plan that follow from adopted findings.** No budget is raised. (a) The reason line of `index.md`
("over by 10: ...", After Phase 10.1) goes: with C9's and C5's cuts the page counts 674 of 675. C9 is right that the
line counted the figures' sentences twice. (b) Reader task 4 in "After Phase 10.1" says the `best` is empty for "no
bracket from a guess"; D shows that this reason is too general (a solve from a guess does fill `best` once two points
showed a sign change). It becomes "no two points had shown a sign change". (c) The tutorial's bullet says "from
`std::sin`'s rounding"; half of the $2 \times 10^{-16}$ is the subtraction's (N8): "from the rounding in `kepler`".
(d) U3's three places. (e) The open points of "Stage 4: the edit" get their decisions (the section near the end of
this letter). D1's sentence needs no raise: `handle-failures.md` counts 608 of 610 with it. I recommend approving (a)
to (e); I make the plan's changes after your decision.

**U5. Where the reviewers disagree.** Each with my decision; overrule any of them.
(a) *The alias sentence on eight guide pages (C1, D8).* C1: cut it, as the plan says and as deriv does. D8: cut it,
or reason a departure in the plan, since readers land anywhere. Decision: cut. Every page ends with "The program
needs:" and a block that holds `namespace rt = nxx::roots;`, so a reader who lands on a guide page finds the alias
there; keeping the sentence would need a plan change and would make roots differ from deriv.
(b) *"213 steps" (C10, D2, N6).* All three want the program's output changed, to three different words: "after 213
evaluations" (C10), "after 213 points" (D2), "after 213 reports" or 212 steps (N6). Decision: D2's "points". The
counter in the shown block counts the observer's calls, not evaluations; "point" is the page's own word for what it
prints ("its first six points printed"); "report" is a word of `method-of-your-own.md` only.
(c) *"Fused arithmetic" on `costs.md` (C14, D).* C14: say "fused multiply-add". D: no change, the linked section
defines it. Decision: no change. The linked section of `basics.md` (line 248) uses the words "fused arithmetic"
itself, right after it defines a fused multiply-add, and the other name explains no more.
(d) *The bracket's definition on `derivatives.md` (C12, D9).* C12: cut the clause, the page is about derivatives. D9
applies the rule the other way (terms defined at first use on every page). Decision: keep it. The plan says "Bracket
is defined on each page that uses it", and the page gives counts from a bracket and from a guess.
(e) *An example that reads `best` (R2, against C2, D1 and N5).* The reader had to guess that `best` is a
`std::optional<Root<T>>`, and asks for an example. C, D and N say a clause is enough and no program is needed.
Your decision D-02 was "asserted, not shown". Decision: keep D-02; the sentence now names the type and says to test
it (G3). If you want a shown block after all, it costs about 20 words and a block on a page at 608 of 610.

**U6. `conf.py`: the PDF drops the space after a colon in inline code (the main session's note 1).** Page 18 of the
PDF prints `no root:no_sign_change`. The page's source is right. The cause is in the colon macro of `conf.py`
(`\nxx@colon@`): after `` \char`\: `` TeX is still reading a number, expands the `\ifx` that follows, and takes the
space after the colon as the number's end. A `\relax` after `` \char`\: `` cures it; the stage-4 editor tested that in
a copy of the PDF's LaTeX. It is wrong print in every chapter that has inline code with a colon and a space. You did
not take it up at stage 4's checkpoint. I recommend the main session makes the one-token change in stage 6, then
reads page 18 and two or three lines with `nxx::` names in the PDF, since the same macro places their line breaks.

**U7. `_ext/numerixx_latex.py`: a sentence that introduces a block at the foot of a page (note 2).** On pages 13, 14,
15, 19 and 24 the sentence stands at the foot and its block on the next page. No wording cures that for long; the
PDF's writer could keep the two together. It changes the page breaks of every chapter, so it needs a read of the whole
PDF. I recommend not doing it in Phase 10: record it in the backlog and do it once, for all chapters, after Phase 11.

**Nothing of these kinds.** No finding says the library itself behaves wrongly: in N3 the code's bound is right and
the comment is wrong (U1), and R12 is correct behaviour that a page should prepare the reader for. No budget is
raised. No change is proposed to a shared page beyond the paragraphs of D-05: R13 (`basics.md:166-168`) lies outside
them and is set aside (below). Note 3 (the editor's "or `invalid_step`" cross-reference) stands: D checked the
claim against the header, the tests and a probe. Note 4: N1, N2 and N3 are reproduced, and are treated so here.

## Merged findings

| Id | Finding | Decision | Author |
|---|---|---|---|
| G1 | The alias sentence "(the examples write `rt` for `nxx::roots`)" is on eight guide pages; the plan and deriv have it on the overview and the tutorial only (C1, D8) | adopt (U5a) | Cut the parenthesis or clause on `choose-a-method.md`, `tolerances.md`, `find-a-bracket.md`, `restricted-domain.md`, `derivatives.md`, `other-types.md`, `handle-failures.md` and `method-of-your-own.md`; keep it on `index.md` and `tutorial.md` |
| G2 | `handle-failures.md` quotes "not_converged after 213 steps" and "step 1: x = 0"; `other-types.md` and `method-of-your-own.md` say 212 steps. The program counts the observer's calls: the guess and 212 steps (C10, D2, N6) | adopt D2's form (U5b) | `roots_handle_failures.cpp`, the `<observe>` block: the counter is named `points`, the lines read `point {}: x = {}` and `{} after {} points`, and the raw string changes with them ("not_converged after 213 points"). Check 12 already asserts 213 reports and 213 evaluations. No page text changes |
| G3 | "Where the solve had a bracket, its `best` holds the best point reached" is false both ways: `best` is empty after `no_sign_change`, `invalid_argument` and `fn` not finite at an end of a bracket, and filled from a guess once two points showed a sign change. The page does not say how to use `best`, nor what type it is (D1 major, N5, R1, R2, C2's last bullet; the same sentence on `basics.md:106-107`) | adopt; R2's example block is not taken (U5e) | `handle-failures.md`: "Its `best` is a `std::optional` of a {cpp:struct}`nxx::roots::Root`: a point and a bound on its distance to a sign change. It is filled where the solve had found one before it failed: in a bracket, after any failure but `no_sign_change`, `invalid_argument` and `fn` not finite at an end; from a guess, once two points showed one. The bound is wider than you asked for: test `best`, and compare its `abs_error` with the accuracy you need. The failure's `reason` is one of these values, ..." `basics.md`: see C15. Asserted already: empty after `no_sign_change` (`roots_kepler.cpp`, check 5) and after `invalid_argument` (`roots_tolerances.cpp`, check 16); filled in a bracket with a bound of 0.5 against a request near $10^{-16}$ (`roots_handle_failures.cpp`, check 13). New unshown checks in `roots_handle_failures.cpp`: Brent on $1/x - 1$ over $[0, 2]$ gives `Failure{non_finite, nullopt}` (`fn` infinite at an end); the Newton cycle's failure, `alone`, has an empty `best` (a guess, no sign change); Newton from 0 on $x - 0.5$ with NaN within 0.1 of 0.5 and a slope of $1/2$ gives `non_finite` with a `best` whose value lies in $[0, 1]$ and whose `abs_error` is at most 1 and at least its distance to 0.5 (worked by hand: the step from 0 lands at 1, where `fn` is 0.5) |
| G4 | The note on `choose-a-method.md`: "Each is beaten on the costs table, except Ridders' method on $x^{20} - 1$". Newton's and Halley's methods beat it there (11), and on $(x - 1)^3$ the teaching methods beat Brent's method and only bisection beats them (C13's second point, D11, N4) | adopt, in D11's words | "Each is beaten on the [costs table](costs.md) by a method that needs only `fn`'s values, except Ridders' method on $x^{20} - 1$: 18 evaluations, where Brent's method takes 19." `roots_costs.cpp` asserts it from its cells: on every row the smallest of Bisection, Brent, Toms748 and AndersonBjorck is below Ridders, Illinois and RegulaFalsi, except Ridders on $x^{20} - 1$, which is below all four; and Secant is below Steffensen |
| G5 | `reference.md` says "the concepts below", a position (C14's second point, D7) | adopt | "A method of your own is checked against the concepts `bracketing_method` and `open_method` ([A method of your own](method-of-your-own.md))." |
| G6 | The entry of `not_converged` is a chain of fragments, and "It ran out of steps: they ... diverged" is not what the tested divergence does: Newton's method on $1/x - 1$ from 3 ends after 10 evaluations, because it cannot form a step (C2's third point, D5) | adapt | "... found no root. Its steps [cycled](#watch-the-steps) or diverged, it met [a multiple root at 0](...), its derivative [was 0](...), or a numerical derivative failed near [the edge of the domain](...). Give it a bracket instead." No claim about the cap is left for a divergence (`test_roots_open.cpp:323-327`). D5's "(or a method of your own gave up)" is not taken: the list's lead already sends that reader to `method-of-your-own.md`, which says that a method's own `not_converged` passes through |
| G7 | `find-a-bracket.md`'s rule, "a small fraction of the guess's magnitude", gives no step from the guess 0, which the page's own example uses (C11's second point, D3) | adopt | "... away from it (0.02 away from a guess of 0)." `roots_find_a_bracket.cpp` asserts that the second and third points the search evaluates from 0 are $\pm 0.02$ (the header's $1/50$); its bracket check already pins them through $0.02 \times 1.5^{12}$. D3's "some 30 decades" is not taken: no program asserts it, and "may run out of steps" is the header's sentence |
| G8 | `method-of-your-own.md`: "That is the first rule" and "That is the second rule" come after the case, so the reader goes back to find the rule; the first paragraph is 90 words (C6's second point, R7) | adopt, with a correction | "All three find the root to the full precision of a `double`. The first rule for convergence: keep every point $\text{tol}(x)$ inside the ends, so that it lands across the root. `solve` cannot check it, but every library method keeps it. With `inside = 0`, the textbook method, Pegasus breaks it and takes 33 evaluations instead of 10: its lower end reaches the `double` just under the root, and only its own midpoint fallback narrows the bracket after that." And: "Chebyshev's method costs what Halley's does. The second rule: from a guess, step at least $\text{tol}(x)$, so that a point next to the root steps across it. With `min_step = 0`, Chebyshev's points approach the root from one side and never cross it, so no two show a sign change; `solve` counts such steps, and at its cap ([Solve in other types](other-types.md)) returns `not_converged`: the guess and 212 steps, 213 evaluations." The correction: C5 and C6 write "`solve`'s bisection fallback", but the midpoint is taken by Pegasus's own `advance` ("The midpoint where the bracket is too narrow for the margin or x is not inside"), so the page says "its own". All asserted already |
| G9 | "... or one `fn` returning the three values, which a method given as a value or an observer needs" is 45 words with a hanging clause (C6's fifth point, R8) | adopt | "... as it does for `Halley`, or one `fn` returning the three values. A method passed as a value, or watched by [an observer](handle-failures.md#watch-the-steps), needs the second form:" |
| G10 | `tolerances.md:46-48`: the function that "jumps at 0" is not named, and the note on a bracket split at 0 makes the reader ask why it still walks (R9); C7 would cut its two counts | adapt | "... but on a function that jumps from $-1$ to 1 at 0 it walks as bisection does: 1076 evaluations in $[-1, 2]$, where {cpp:struct}`nxx::roots::AndersonBjorck` takes 51." The function is the program's (`x < 0 ? -1 : 1`, so `fn(0)` is not 0). The counts stay: they are the asserted evidence for row 3 of `choose-a-method.md`'s table ("or a sign change at 0"), and the next sentence builds on the walk |
| G11 | In a multiprecision type only a sign change at 0 itself costs about $2 \times 10^9$ halvings; a root at $10^{-300}$ costs 1164 evaluations in `cpp_bin_float_50` (run P2), about what a `double` needs. `other-types.md` and `tolerances.md` say "near zero" (N2; C3's fourth point wants the bullet shorter) | adopt | `tolerances.md`: "In a multiprecision type that walk is far longer, about $2 \times 10^9$ halvings in `cpp_bin_float_50`: set `abs_tol` there wherever `fn` may change sign at 0, as here." `other-types.md`: "**Set `abs_tol` where `fn` may change sign at 0**, as at a jump: the type's exponent range is enormous, and with the default tolerances the walk to 0 can seem never to end ([Set tolerances](tolerances.md#a-root-near-zero-set-abs_tol))." The sentences only narrow a claim; the $2 \times 10^9$ is asserted already (the type's exponent range, a `static_assert`) |
| G12 | The tutorial quotes none of its program's output, and its one quoted line, `no root: no_sign_change`, is not compared with what the program printed (D4, R3) | adopt D4; adapt R3 | `roots_kepler.cpp` captures its output (`docs::capture`) and holds the line in a raw string; `main` checks that what it printed contains it. The other lines stay described by bounds: their last digits depend on the platform's `std::sin`, which the evidence rule (Output) and the plan settle. "Here at most about $1.3 \times 10^{-15}$" stays: it is what check 3 asserts |
| G13 | The tutorial's last paragraph repeats the overview and never says what the Newton run gave (C4's second point, D6) | adopt | "Newton's method steps from the guess along the tangent of $f$, to where the tangent crosses zero. Once two points show a sign change, it finishes inside that bracket, so `abs_error` is a bound as before. It finds the same $E$, within its bound." Asserted: check 2 runs over both roots |
| G14 | "Bracket" is used before it is defined on `tutorial.md` (line 4, defined at 36) and `restricted-domain.md` (line 35, defined at 46) (D9; C4's third point; C8's second point) | adopt | `tutorial.md:3-5`: "This tutorial solves it with Brent's method, checks the result, and solves it again with Newton's method." `restricted-domain.md:35-37`: "From $10^{-4}$ the search meets NaN on the lower side and finds no sign change there; on the upper side it finds a *bracket*, an interval at whose ends `fn` has opposite signs, around the root, after 29 evaluations."; line 46 then reads "A bracketing method never leaves its bracket: once ..." |
| G15 | "Units in the last place" is on three pages and defined on none (C5's first point, C4's first point) | adapt | Deriv's plain form, "in its last digit" (`deriv/tutorial.md:63`), where the phrase stays, and nothing where a number says the same. `index.md:45`: "The root is $\sqrt 2$ to within one unit in its last digit." `index.md:64-65`: "With the default tolerances, the bound for a `double` is a relative error of at most about $10^{-15}$." `tutorial.md:50-52`: "... and `abs_error`, a bound on its distance to a sign change of `kepler` as computed, here at most about $1.3 \times 10^{-15}$." `method-of-your-own.md:47`: "to the full precision of a `double`" (G8). All asserted already. C5's "to full `double` precision" is not used on `index.md:45`, where the program asserts the stronger "within one unit" |
| G16 | "What `solve` checks" is one sentence of 45 words, and "the bracket `start` received" reads `start` as a noun (C6's fourth point, R6) | adopt the list and R6 | A list of the five checks, in the same words: "its numbers finite; the point between the two ends; the ends inside the bracket that `start` received; a sign change between them, or $f$ exactly 0 at the point; each bracket nested in the last." C6's cut of "for a number that is not finite" is not taken: it says which check gives `non_finite` and not `invalid_step` |

## The critic (C)

| Id | Finding | Decision | Author |
|---|---|---|---|
| C1 | The alias sentence on eight guide pages | adopt | G1 |
| C2 | `handle-failures.md`: the roadmap sentence; "`or_else` runs a fallback ..." repeats `basics.md`; the `not_converged` entry; the note on a point exactly on a pole; the `<react>` block's NaN lines and output; "An observed solve computes exactly ..."; a clause on how to use `best` | adapt: four taken, three not | Taken: cut "This section says what each error means, what to try next, and how to tell a pole from a root." (the sentences before it state the problem, as deriv's page does). `or_else` becomes a clause with the link: "Here Newton's method from the guess 0 cycles on $x^3 - 2x + 2$, so it gives `not_converged`, and `or_else` ([Working with Numerixx](../basics.md#composing-steps)) runs the fallback: a search for a bracket from the same guess, then Brent's method in it:" (the block uses `or_else`, so the text names it). G6. G3. Not taken: the note stays, since an edge case belongs in a note and the pole section raises the question; `roots_handle_failures.cpp` gains an unshown check for it: Bisection on $1/(x - 0.5)$ over $[0, 1]$ gives `Failure{non_finite, Root{0.5, 0.5}}` (`fn` is infinite at the midpoint; the `best` as in check 13). The `<react>` block stays: its output is the only place where the page shows that the recovery found the root, and what it repeats is code, which costs 12 words of prose. "An observed solve ..." stays: it tells the reader that the observer is safe to leave in, and check 12 asserts it |
| C3 | `other-types.md` repeats `basics.md`: the opening and the definition of real type; "A solve runs in the type of its start ..."; "Each result is accurate to the precision of its type"; the first multiprecision bullet | adapt: two taken, two not | Taken: lines 21-22 become "A `float` result has about 7 digits; the precision of a `long double` depends on the platform ([Real types](../basics.md#real-types))."; G11. Not taken: the opening states the problem (the rule "problem first") and is not on `basics.md` in those words; "real type" and "bracket" keep their clauses (terms at first use on each page; the plan's rule for "bracket", and the page says "a `double` bracket"); "A solve runs in the type of its start" is the page's job in one sentence. The page is 48 words under its budget at 2836820, so nothing forces these cuts |
| C4 | `tutorial.md` repeats the overview (lines 50-52 and 108-110); the roadmap lists the headings; "to 100 digits" is idle | adopt | G15, G13, G14; "(from an independent program)" |
| C5 | Hard words: "units in the last place"; "the tolerance there" on `index.md:66`; "the midpoint fallback" on `method-of-your-own.md:49` | adapt | G15. `index.md:66`: "`abs_error` is the tolerance there ([Set tolerances](tolerances.md)), not 0" (it fits: 674 of 675). The third is corrected, not taken as written: the fallback is Pegasus's own, not `solve`'s (G8) |
| C6 | `method-of-your-own.md`: "so it takes the state by non-const reference"; the `inside = 0` paragraph; "Chebyshev's method costs what Halley's does."; "`non_finite` for a number that is not finite" and a list of the checks; the 45-word sentence on `values`; "the zero of the line through the bracket's ends" | adapt: four taken, three not | Taken: cut "so it takes the state by non-const reference" (the block shows the `&`); G8; the list (G16); G9. Not taken: "Chebyshev's method costs what Halley's does." explains the Halley line of the quoted output; the `non_finite` clause (G16); "the zero of the line through the bracket's ends" is the page's only definition of false position |
| C7 | `tolerances.md`: cut 1076 and 51; the $x^3$ sentence; the note's wording; do not add the `rel_tol` saving | adapt: two taken, two not | Taken: "From a *guess* (a starting point), Newton's method on $x^3$, whose root 0 is a [multiple root](choose-a-method.md#multiple-roots), gives {cpp:enumerator}`nxx::roots::error::not_converged` unless you set `abs_tol`." (asserted: checks 18 and 19); the `rel_tol` saving stays out. Not taken: the counts (G10); the note's "with 0 strictly inside it is split at 0 first" says what "contains 0 inside it is split there first" says, in one word more |
| C8 | `restricted-domain.md`: the note on three roots; lines 35-37; lines 18-19 | adopt | The note becomes a clause: "solve $p(v) - 4\,\text{MPa} = 0$, which has one root here, with NaN for $v \le b$:" (asserted: the discriminant's `static_assert`; N checked the fact and asks for no more). G14. "..., so no gas has $v \le b$. The formula still gives finite pressures for $v < b$, and has a *pole* at $b$, where it grows without bound." |
| C9 | The reason line of `index.md` half holds; two rewordings bring the page under 675; keep the pole clause | adopt (U4a) | Lines 81-83: "In the figure the product's values form one smooth curve through 0 at 1; the written-out form's are 0 or a few multiples of $1.1 \times 10^{-16}$ of either sign, and change sign 31 times: the terms near 1 cancel, ...". Lines 51-52: "They can fail to converge, and may find a sign change far from your guess." (a bracketing method can fail too, with `no_sign_change`, so "unlike a bracketing method" was wrong). The pole clause stays, with D12's "can" |
| C10 | 212 against 213: print "after {} evaluations" | adapt | G2: "points", since the shown counter counts the observer's calls |
| C11 | `find-a-bracket.md`: "try another guess, or check that `fn` changes sign at all" repeats `handle-failures.md`; the guess 0; "It need not be tight" | adapt | "... returns {cpp:enumerator}`nxx::roots::error::no_sign_change`: try another guess ([Handle failures](handle-failures.md#what-each-error-means))." ("try another guess" is advice for a search and is on no other page; the rest is cut). G7. "The solve that follows narrows it." |
| C12 | `derivatives.md:27`: cut the bracket's definition; the typed Halley call is not worth a program change | reject (U5d) | The plan's rule and the language rule keep the clause. The typed call stays, as C and D both say: it is an expression that names a call, like `solve<Method>(fn, start)` on the overview, it compiles, and its count is asserted |
| C13 | `choose-a-method.md`: the definition of "interpolate" repeats the overview; the note does not say beaten by what | adopt | "... the other bracketing methods *interpolate* (fit a curve through the points so far and step to its zero), which gains digits much faster on a smooth `fn`." G4 |
| C14 | `costs.md`: "fused arithmetic"; `reference.md`: "below" | adapt: the second taken (U5c) | G5. `costs.md` stays: the linked section of `basics.md` uses "fused arithmetic" itself |
| C15 | The paragraphs outside the chapter: `basics.md`'s `Failure` paragraph and "Threads and units"; `deriv/derivative-of.md:35-36`; `deriv/index.md:90-92` | adapt | `basics.md:104-109`, with full clauses (C's chain of clauses without verbs is hard to read) and G3's correction: "In every module a failed call holds a `Failure`. Its `reason` is a value of the module's own error enumeration, listed in its reference. A `Failure` formats as its reason's name, so you can print or log it directly, as the second line shows. It may also hold a `best`: in {cpp:struct}`nxx::roots::Failure`, a point of a bracket that the solve had checked before it failed ([Handle failures](roots/handle-failures.md#what-each-error-means)); in {cpp:struct}`nxx::quadrature::Failure`, the best estimate, where a method with an error estimate ran out of work; in {cpp:struct}`nxx::deriv::Failure`, the estimate that a Ridders method reached but does not trust." Threads, with the page's own phrase (line 113) and D's remark: "No function of Numerixx keeps state that changes between calls, so you can call any of them from several threads at once. For a type without compile-time tables, such as a multiprecision type, `nxx::quadrature` builds its tables of nodes once, safely, at their first use, and never changes them." `deriv/derivative-of.md`: "Write `{.step = h}` for a step of a built-in type, and `Options<T>{.step = h}` for any other type, a multiprecision one included." `deriv/index.md`: "... whose `reason` is `non_finite`, `invalid_argument` or `not_converged` ([Handle failures](handle-failures.md)); `non_finite` is, for instance, `fn` returning NaN where a method needed a value." No claim changes, so no program does |
| C16 | The figures: both earn their place, no cut proposed | adopt | Nothing to change |

## The docs-reviewer (D)

| Id | Finding | Decision | Author |
|---|---|---|---|
| D1 | Major: the rule for when `best` is filled is false, on `handle-failures.md` and `basics.md`; how to use `best` is missing | adopt | G3, C15 |
| D2 | "213 steps" against "212 steps" | adopt | G2 |
| D3 | The scale rule says nothing for the guess 0; "far smaller" is not quantified | adapt | G7 |
| D4 | `tutorial.md`'s quoted `no root: no_sign_change` is not compared by its program | adopt | G12 |
| D5 | The entry of `not_converged`: "ran out of steps" for a divergence; a method of your own can return it too | adapt | G6 |
| D6 | The result of the tutorial's Newton block is never stated | adopt | G13 |
| D7 | `reference.md`: "the concepts below" | adopt | G5 |
| D8 | The alias sentence on eight guide pages: cut, or reason a departure | adopt the cut | G1 |
| D9 | "Bracket" used before its definition on two pages; the definition says $f$ on some pages and "the function" or `fn` on others; "guess" without the plan's clause on four pages | adapt: the first taken | G14. The rest is not taken. Each definition names the function as its page does at that place: $f$ where the page is in mathematics (the rule allows it, and D calls the overview's defensible), `fn` where it speaks of the parameter. "Starting from a guess" and "steps from a guess" say what a guess is by their use; a clause "(a starting point)" on four more pages buys nothing for 12 words |
| D10 | `index.md:27`: "52 evaluations for the full precision of a `double`" reads as general | adopt | "... whatever $f$ is: here 52 evaluations for the full precision of a `double`." |
| D11 | The note's "except Ridders' method on $x^{20} - 1$" | adopt | G4 |
| D12 | "A pole changes sign like a root" on `index.md:46` and `find-a-bracket.md:61`: only a pole of odd order does | adopt; the header's sentence is U2 | `index.md`: "a *pole*, where $f$ grows without bound, can change sign like a root". `find-a-bracket.md`: "A pole can change sign like a root, and `search` then brackets it as one". `handle-failures.md:78` says "can" already |
| D13 | `method-of-your-own.md:23-24`: "Both receive the caller's `Tolerance`"; they receive the validated one | adopt | "Both receive the tolerances `solve` has checked, a {cpp:struct}`nxx::roots::Tolerance`: `tol.at(x)` is ..." ("checked" is the page's word for the bracket two sentences earlier) |
| D-U1 | The comment of `Failure` leaves out `non_finite` at an end of the bracket, and a guess that found a sign change and lost it | adopt, as a proposal | U1 |
| D-U2 | `other-types.md:19-20`, "A `float` `fn` on a `double` bracket compiles": MSVC warns on a `float` parameter | reject | Noted only by D. "Compiles" is true: a warning is an error only under the reader's own `/WX`, and Q4 settled that the page drops the MSVC clause |
| (no id) | Outside the chapter: "keeps state between calls" against the node tables; "a type that has none at compile time"; the `invalid_argument` bullet of `deriv/handle-failures.md` reads as a complete list but leaves out a step too large for `x` | adapt | The first two with C15. The bullet: "`x` was not finite, or the step was not usable: not positive and finite, too large for `x`, or below its resolution, where the method's points round to the same number, as they do for $h = 10^{-300}$ at 1." (500 of 500). "Too large for `x`" is the header's (`deriv.hpp:85-91`) and is tested (`tests/test_orders.cpp:509`); the Ridders case of too few levels stays in the reference |

## The numerics-reviewer (N)

| Id | Finding | Decision | Author |
|---|---|---|---|
| N1 | Major: "It works where `fn` is tame near the edge, as $\ln(x / 10^{-12})$ is" gives the wrong reason; the side of the guess decides (run P1) | adopt; the block and the plan's text are U3 | With U3 (A), lines 88-90: "A one-sided difference, `nxx::deriv::Forward<2>`, evaluates `fn` only at $x$ and above it (`Backward<2>` is its mirror), so it does not fail. But its value here is millions of times too small, so Newton's first step is far too long. From below the root the step goes up across it, and the solve finishes between the two points:" and lines 104-106: "From a guess above the root the step goes down, out of the domain: from $2 \times 10^{-12}$ this solve fails with `non_finite`, and so does the one on $\sqrt x - 10^{-6}$. In a bracket both converge." New checks in `roots_restricted_domain.cpp`, each with its own return code: `Forward<2>`'s derivative of `g` at $10^{-13}$ lies between $10^{6}$ and $10^{7}$ (derived $4.4 \times 10^{6}$, exact $10^{13}$); the first Newton step with it, $10^{-13} - g / g'$, lands above $10^{-12}$; `g` from $2 \times 10^{-12}$ gives `non_finite`; `steep` from $5 \times 10^{-13}$ converges within `abs_error` $+\,8 \times 10^{-28}$ of $10^{-12}$; `g` with `Forward<2>` in the bracket $[10^{-20}, 1]$ converges within `abs_error` $+\,2 \times 10^{-28}$. Checks 20 and 21 stay; the comment "It is not a cure" says the new reason |
| N2 | A multiprecision type: only a sign change at 0 costs about $2 \times 10^9$ halvings (run P2) | adopt | G11 |
| N3 | The header: "for a checked bracket whose ends lie more than max apart, abs_error is max ... and no bound" (run P3) | adopt, as a proposal | U1 |
| N4 | The note: Ridders' method on $x^{20} - 1$ is beaten by Newton's and Halley's methods | adopt | G4 |
| N5 | When `best` is filled; it is the last checked point; the bound can be wide | adopt | G3 |
| N6 | "213 steps": print "reports", or count from the first step | adapt | G2: "points" |
| N7 | `other-types.md:20`: "about $3 \times 10^{-8}$" is $3.54 \times 10^{-8}$ | adopt | "about $3.5 \times 10^{-8}$"; `roots_other_types.cpp` narrows check 5 to between $3.5 \times 10^{-8}$ and $3.6 \times 10^{-8}$ (the value is the same on every toolchain: only `+ - * /` and a conversion to `float`) |
| N8 | `tutorial.md:74`: half of the $2 \times 10^{-16}$ is the subtraction's rounding, not `std::sin`'s | adopt (the plan's bullet: U4c) | "... give or take about $2 \times 10^{-16}$ from the rounding in `kepler`, which moves the computed $f$'s sign change" |
| N9 | Comments that do not match the code, in three programs | adopt | `roots_method_of_your_own.cpp`: the comment and the budget become the other programs' "2e-16 + 2.3e-16". `roots_other_types.cpp`: the comment says 2 tol is $1.26 \times 10^{-15}$, and check 5 asserts the contract, `abs_error` at most $2\,\text{tol}$ of the value, in place of the measured $10^{-15}$ (it is what "still reports a `double`'s bound" claims). `roots_overview.cpp`: $t\,x$ rounds by $1.1 \times 10^{-16}$, and the comment quotes the page as it now reads |

## The reader (R)

| Id | Finding | Decision | Author |
|---|---|---|---|
| R1 | "Where the solve had a bracket" is ambiguous for a solve from a guess | adopt | G3 |
| R2 | No page shows `best` being read, or says it is a `std::optional<Root<T>>` | adapt (U5e) | G3 names the type and says to test it; no block, by D-02 |
| R3 | The tutorial quotes none of its program's output | adapt | G12, G13 |
| R4 | The includes block of `method-of-your-own.md` lacks `<limits>`, which Pegasus uses | adopt | `roots_method_of_your_own.cpp`: `#include <limits>` moves from line 28 into the `<includes>` block |
| R5 | The order of `Step`'s members is only in the code; may `point` be a point that was not evaluated | adapt: the second taken | Line 4-5: "... and its estimate of the root, its *point* (an end or anything between them, evaluated or not)." It is the header's (`Step::point`, `roots.hpp:403`: "lower, upper, or a point between them (Bisection's midpoint)"). The order is not added: the Pegasus block shows it and the linked reference lists the members in it |
| R6 | "the bracket `start` received" | adopt | G16 |
| R7 | "That is the first rule", "That is the second rule": the rule comes before its label | adopt | G8 |
| R8 | "which a method given as a value or an observer needs" | adopt | G9 |
| R9 | The function that jumps at 0 is not named; why it still walks | adopt | G10 |
| R10 | `index.md:50-51`: "finish inside the first sign change their steps cross" | adopt | "Numerixx's open methods finish inside the first bracket their points form, so a root they return carries the same guarantee." |
| R11 | `tutorial.md:99-100` promises that Give derivatives "says why both must be `double`"; that page gives the rule, not the reason | adopt | "... as a `std::pair` of two `double`s ([Give derivatives](derivatives.md#from-fn-itself)):" |
| R12 | With `abs_tol`, Brent's method returns 0, an end of the bracket where `fn` is not 0; no guide page prepares the reader | adapt | Five words, not a sentence, on `tolerances.md:43-44`: "... which for a root at $10^{-300}$ says only that it is near zero: Brent's method returns 0 there." New unshown check in `roots_tolerances.cpp`: Brent's method on $x - 10^{-300}$ over $[0, 1]$ with `abs_tol = 1e-12` returns the value 0 with an `abs_error` of at most $2 \times 10^{-12}$. If the run gives another point, the author keeps the page's sentence as it is and reports it |
| R13 | `basics.md:166-168`: a line of 170 columns and a blank line inside a list item | reject: not this phase | The lines are not in the diff from 41db947, so they are outside D-05 and D-06; they go to the later pass over the shared pages. The HTML renders correctly |
| R14 | `index.md:27-29`: "its sixth lands next to the end it replaces" | adopt | "Brent's method gains many digits per step once the bracket is small, and needs 9. Its sixth evaluation falls close to an end of the bracket and narrows it little; the seventh makes up for it." |
| (no id) | Tasks 2 and 5: the solve after a search evaluates the ends again; what to report when `fn` is exactly 0 | reject | Both are in the reference (solve's Complexity) and in the Pegasus block, where the reader found them; the guide keeps edge cases out of the main line |

## The open points of "Stage 4: the edit"

| Open point | Decision |
|---|---|
| "213 steps" against 212 steps | G2: the output says "points" |
| No example asserts `invalid_step` | No program (D-03 stands). D checked it against `detail::reported` (`roots.hpp:3294-3298`), the tests "roots:protocol:loop" and "roots:protocol:best", and a probe; the reader's task 5 got `invalid_step` |
| Only the header and the tests carry "diverged" | G6: the entry no longer says a divergence runs out of steps; `test_roots_open.cpp:323-327` carries "diverged" |
| ... `non_finite` for a point exactly on a pole | The note stays, and `roots_handle_failures.cpp` gains the check (C2) |
| ... `invalid_argument` for a bracket end or a guess that is not finite | No program (D-03). D: true for all three kinds of call, `fn` called 0 times |
| ... a guess far smaller than the root's scale may run out of steps | No change: the header's sentence, and D's probe shows it (from $10^{-35}$ for a root at 300) |
| `handle-failures.md` does not say how to use `best`, "which needs a program" | G3. The program exists: check 13 holds a `best` whose bound is 0.5 against a request near $10^{-16}$ |
| `reference.md` says "the concepts below" | G5 |
| `derivatives.md` types the call of the numerical $f''$ in the text | Stays (C12) |
| `costs.md` says "fused arithmetic" | Stays (U5c) |
| `tolerances.md` on a larger `rel_tol` and the interpolating methods | Stays out; C7 and D agree, and no program asserts a count |
| `tutorial.md`, `restricted-domain.md` and `method-of-your-own.md` stand at their budgets | 580, 557 and 641 after this letter's changes |

## What is not this phase

Not adopted here, with where each goes: "units in the last place" and the alias sentence on the quadrature pages (C5,
C1's remark on voice): Phase 11, which rewrites that chapter. A budget or cuts for `basics.md`, and R13: the later
pass over the shared pages (D-06, the backlog). The deferred items 6, 8, 9 and 11 of Phase 10.1: no review raised
them, and they stay deferred. U7's change to the PDF's writer: the backlog, if you agree.

## Counts

| Report | Findings | Adopted | Adapted | Rejected |
|---|---|---|---|---|
| Critic (C1 to C16) | 16 | 6 (C1, C4, C8, C9, C13, C16) | 9 (C2, C3, C5, C6, C7, C10, C11, C14, C15) | 1 (C12) |
| Docs-reviewer (D1 to D13, D-U1, D-U2) | 15 | 11 (D1, D2, D4, D6, D7, D8, D10 to D13, D-U1) | 3 (D3, D5, D9) | 1 (D-U2) |
| Numerics-reviewer (N1 to N9) | 9 | 8 (N1 to N5, N7 to N9) | 1 (N6) | 0 |
| Reader (R1 to R14) | 14 | 9 (R1, R4, R6 to R11, R14) | 4 (R2, R3, R5, R12) | 1 (R13) |
| All | 54 | 34 | 17 | 3 |

An adapted finding with several points says in its row which points are taken. The two rows without an id (D's
remarks outside the chapter, the reader's notes on tasks 2 and 5) are not counted. Adopted as proposals that wait for
you: N3 and D-U1 (U1), and the header's half of D12 (U2). Also waiting for you: the block and the plan's text of N1
(U3), the reason line of C9 (U4), and U6 and U7, which no reviewer raised.

## The author's changes in brief

Pages, with the count by `count_words.py` of a copy that holds this letter's sentences, against the budget:
`index.md` (G15, C5, C9, D10, D12, R10, R14): 674 of 675, so its reason line goes. `tutorial.md` (G12 to G15, C4, N8,
R11): 580 of 620. `choose-a-method.md` (G1, G4, C13): 516 of 520. `tolerances.md` (G1, G10, G11, C7, R12): 518 of
520. `find-a-bracket.md` (G1, G7, C11, D12): 371 of 380. `restricted-domain.md` (G1, G14, C8, N1): 557 of 560.
`derivatives.md` (G1): 414 of 420. `other-types.md` (G1, G11, C3, N7): 292 of 350. `handle-failures.md` (G1, G3, G6,
C2): 608 of 610. `method-of-your-own.md` (G1, G8, G9, G15, G16, C6, D13, R5): 641 of 650. `costs.md`: no change, 209
of 210. `reference.md` (G5). Every page stays within its budget. Outside the chapter, in the paragraphs of D-05
only: `basics.md` (C15 with G3 and D's remarks; no budget), `deriv/derivative-of.md` (291 of 300), `deriv/index.md`
(648 of 700) and `deriv/handle-failures.md` (500 of 500).

Programs: `roots_handle_failures.cpp` (G2; G3's three checks; C2's check of the pole), `roots_restricted_domain.cpp`
(N1's five checks and its comment), `roots_kepler.cpp` (G12), `roots_costs.cpp` (G4), `roots_find_a_bracket.cpp`
(G7), `roots_tolerances.cpp` (R12), `roots_other_types.cpp` (N7, N9), `roots_method_of_your_own.cpp` (R4, N9),
`roots_overview.cpp` (N9's comments). The author edits no header, test, `conf.py` or `_ext/` file: U1, U2, U6 and U7
are the main session's, after your decision. The editor changes the plan (U4) after it.

The second, targeted round: `numerics-reviewer`, whose N1 was major, reads `restricted-domain.md` and
`roots_restricted_domain.cpp` again, with the two sentences of G11 on `tolerances.md` and `other-types.md`;
`docs-reviewer`, whose D1 was major, reads `handle-failures.md`, the `Failure` paragraph of `basics.md` and
`roots_handle_failures.cpp` again, with the compared line of `roots_kepler.cpp` (G12). Both read the header's comments
and the test again if you approve U1 and U2. The critic and the reader found nothing major and do not read again.

## Second round

`docs-editor`, 2026-12-18, on `P10-numerics-2.md` (N2) and `P10-docs-reviewer-2.md` (D2), both on the revision
f60aa01 (`P10-response.md`). Both confirm that their major findings, N1 and D1, are fixed, and that every other
decision of the first round is done as decided; neither found a new error of fact, and the main session's run of N2's
probe held. Four findings are left, all low or editorial: three sentences that say a little more or a little less than
is true, and one comment heading in a test. The plan's sentence of U3 ("whether a solve from a guess then works
depends on the side of the root the guess lies on") does not change: it says that the outcome depends on the side, not
that the side alone decides it, and N2-1 leaves that true (from below the root every guess works; from above it, only
a guess very close to the root does). So this round changes nothing in `PHASE10_PLAN.md`.

**For the user:** N2-2, a change under `tests/`, to a comment only. The heading at `tests/test_roots_protocol.cpp:493`,
"best on a bracket wider than the largest value: its bound saturates", now stands over both pins, and the bound of the
second pin, $10^{308}$, does not saturate. Proposed: "best on a bracket wider than the largest value: its bound can
saturate". The two comments under the heading are right, and no test changes. I recommend it; the main session makes
the change. Nothing else needs you: no finding is about the library's behaviour, none is contested, and none is major.

| Id | Finding | Decision | Author |
|---|---|---|---|
| N2-1 | `restricted-domain.md:98`: "From a guess above the root the step goes down, out of the domain" does not hold for a guess just above the root: both functions converge from there (the main session's run of P1) | adopt, in N's second form ("can") | "From a guess above the root the step goes down, and can leave the domain: from $2 \times 10^{-12}$ this solve fails with `non_finite`, and so does the one on $\sqrt x - 10^{-6}$. In a bracket both converge." N's first form, "well above the root", is not taken: by N2-1's own derivation the logarithm fails from a guess a few parts in a million above its root, which no reader would call well above, and "well" hints that a guess just above converges, which no program asserts. "Can" claims only what checks 20 and 24 of `roots_restricted_domain.cpp` assert, so no check is added and none changes; a comment there that quotes the sentence quotes it as it now reads. 558 of 560. The plan's sentence stays (above) |
| N2-2 | `tests/test_roots_protocol.cpp:493`: the heading "its bound saturates" now also covers the second pin, whose bound does not saturate | adopt, as a proposal | For the user, above |
| D2-1 | `tolerances.md:43-44`: "Brent's method returns 0 there" does not say that it is with `abs_tol = 1e-12`, and the next sentence, on the defaults, then seems to contradict it | adapt: one word shorter | "... which for a root at $10^{-300}$ says only that it is near zero: with this `abs_tol`, Brent's method returns 0." D's "with the same `abs_tol`" counts 521 of 520; this form says the same and counts 520 of 520. Asserted already: check 21 of `roots_tolerances.cpp` |
| D2-2 | `basics.md:107-108`: "a point of a bracket that the solve had checked before it failed" also fits a solve that failed with `no_sign_change`, whose `best` is empty | adapt | "in {cpp:struct}`nxx::roots::Failure`, a point of a bracket in which the solve had found a sign change before it failed ([Handle failures](roots/handle-failures.md#what-each-error-means))". These are the words of `handle-failures.md` ("where the solve had found one before it failed"), so the two pages say it one way; in D's "a bracket with a sign change that the solve had checked", "that" can be read with the sign change. The sentence only narrows, so no program changes. `basics.md` has no budget; it counts 1921 |

Four items: N2-1 adopted, N2-2 adopted as a proposal for the user, D2-1 and D2-2 adapted, none rejected. The author's
changes: `restricted-domain.md` (N2-1), `tolerances.md` (D2-1) and the `Failure` paragraph of `basics.md` (D2-2), with
the comment of `roots_restricted_domain.cpp` that quotes the changed sentence. Wording only, within every budget, and
no check of a program changes; no third round is needed beyond `docs-reviewer`'s read of the diff at release.
