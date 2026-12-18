# Phase 10: The roots chapter of the manual - Pattern Map

**Mapped:** 2026-12-18
**Files analyzed:** 9 groups (pages, plan, reviews, one program, GSD plans)
**Analogs found:** 9 / 9

A documentation phase. The analog for every stage is the deriv chapter's run (Phase 9) of the same workflow
(`docs/sphinx/CLAUDE.md`, stages 4 to 7). All analog paths below are git-tracked.

## File Classification

| New/Modified File | Role | Data Flow | Closest Analog | Match |
|---|---|---|---|---|
| `docs/sphinx/PHASE10_PLAN.md` (section "After Phase 10.1", D-01, D-07; stage 4 notes) | plan doc | edit | `docs/sphinx/PHASE9_PLAN.md` "## Stage 4: the edit" (l. 215-230) | exact |
| `docs/sphinx/roots/*.md` (11 pages), `basics.md`, 5 deriv pages (diff only), Q1 headings on `deriv/index.md`, `quadrature/index.md` | manual pages | edit | Phase 9's edit of `docs/sphinx/deriv/*.md` | exact |
| `docs/sphinx/examples/roots_handle_failures.cpp` (D-02 unshown check) | example program / test | assert | `roots_kepler.cpp:103-105`, `roots_tolerances.cpp:149-155`, `tests/test_roots_bracketing.cpp:289-303` | exact |
| `docs/sphinx/reviews/P10-critic.md`, `P10-docs-reviewer.md`, `P10-numerics.md`, `P10-reader.md` | review record | stage 5 | `reviews/P9-critic.md`, `P9-docs-reviewer.md`, `P9-numerics.md`, `P9-reader.md` | exact |
| `docs/sphinx/reviews/P10-decision.md` | decision letter | stage 5 | `reviews/P9-decision.md` | exact |
| `docs/sphinx/reviews/P10-response.md`, `P10-docs-reviewer-2.md`, `P10-numerics-2.md` | response, 2nd round | stage 6 | `reviews/P9-response.md`, `P9-*-2.md` | exact |
| `docs/sphinx/reviews/P10-codex.md` | release review | stage 7 | `reviews/P9-codex.md` | exact |
| `.planning/phases/10-roots-manual-chapter/10-0{1..4}-PLAN.md` (D-08) | GSD plan | checkpointed | `.planning/phases/10.1-api-conformance-with-the-c-design-guide/10.1-09-PLAN.md` | role-match |
| `10-0{1..4}-SUMMARY.md` | GSD summary | record | `10.1-0*-SUMMARY.md` | exact |

## Pattern Assignments

### `docs/sphinx/PHASE10_PLAN.md` (amendment)

**Analog:** `docs/sphinx/PHASE9_PLAN.md` sections: `## The pages`, `## One voice: the terms`, `## Stage 4: the edit`
(l. 215), `## Steps` (l. 232), `## Success criteria` (l. 239). The stage-4 section is one prose paragraph: the
author's departures checked, edits for wording, then the per-page prose word counts "by the editor's count", ending
"all within budget" (or the editor's one-line reason per overrun). Success criteria are checkboxes:
```
- [ ] Draft and edit: every page within its budget or with the editor's reason here; `numerixx_docs` builds clean
- [ ] Review round, decision letter and revision (`reviews/P9-*.md`)
- [ ] Release: all five toolchains, site and PDF, CI; the Codex review and its adopted findings
```
For D-01 add "## After Phase 10.1" before the stage-4 section: one line per changed page (`handle-failures.md`,
`tolerances.md`, `method-of-your-own.md`, `index.md`, `reference.md`), then the budget change (handle-failures +50,
index +25, reason: Phase 10.1 and b30f213; total about 5,515). Counts only from `docs/sphinx/count_words.py`.

### `docs/sphinx/examples/roots_handle_failures.cpp` (D-02)

**Analog for the assertion form** (`roots_kepler.cpp:103-105`, the empty case):
```cpp
    // [2, 3] lies above the root: fn > 0 at both ends. No bracket was checked, so the failure holds no best.
    if (!(wrong == std::unexpected(rt::Failure<double>{.reason = rt::error::no_sign_change, .best = std::nullopt})))
        return 5;
```
**Analog for a filled `best`** (`tests/test_roots_bracketing.cpp:289-303`, "fn not finite inside the bracket"):
```cpp
    auto const hole = [](double x) { return nxx::math::abs(x - 0.5) < 0.1 ? dnan : x - 0.5; };
    // Bisection's first step is the bracket [0, 1] with its midpoint 0.5: the width is 1 ..., so the bound is 0.5,
    // and fn(0.5) is NaN: Root{0.5, 0.5}.
    CHECK(rt::solve<rt::Bisection>(hole, rt::Bracket{ 0.0, 1.0 }) == failed_at(rt::error::non_finite, 0.5, 0.5));
```
A bracketed `non_finite` failure with Bisection gives a best whose point and bound follow by hand (independent
value), which the evidence rules require. In the program: a comment deriving the expected `Root{value, abs_error}`,
then `if (!(...)) return <next unused code>;`. Current codes in `main` (l. 40-170) run 1 to 12; use 13. Place it
outside the `literalinclude` markers (unshown) and before `return 0;` (l. 169). Keep `T` literals and qualified
`rt::` calls; justify any tolerance in a comment. Must pass with GCC as `numerixx_docs_example_roots_handle_failures`
before stage 4's checkpoint.

### Review files `reviews/P10-*.md` (stage 5)

**Analog header** (`P9-docs-reviewer.md` l. 1-9, `P9-reader.md` l. 1-6): title "Phase 10, stage 5: <role> on the
roots chapter (commit <sha>)"; a line naming the agent, model, date, "Saved by the main session as the agent returned
it", and where probes live in the scratchpad; then a summary; findings grouped `## Major` / `## Minor` (editorial),
each numbered, with `page.md:line`, the evidence (probe, compiler message, figure) and a `- Fix:` line. Reader file:
one `## Task n` section each, with "Docs enough", "Guesses", error against an independent value (D-04: task 4 also
states what the failure holds and why `best` is empty). Builds-and-tests paragraph first in the docs-reviewer's file
(all `numerixx_docs_example_roots_*` rebuilt with GCC 16, `numerixx_docs` clean). D-03/D-05 checks go in
`P10-docs-reviewer.md` as their own section citing `roots.hpp` and `tests/test_roots_*.cpp` lines.

### `reviews/P10-decision.md`

**Analog:** `P9-decision.md` l. 1-20: title "Phase 10, stage 5: the editor's decisions on the reviews of the roots
chapter (<sha>)"; a paragraph naming inputs with letters (C, D, N, R), duplicates merged; a bold line recording the
user's decisions on U-items once made; `## For the user` (U1...: the claim, the evidence with file:line, a
Recommendation); then merged findings G1... each saying what the author changes and what a program asserts.

### `reviews/P10-response.md`

**Analog:** `P9-response.md` l. 1-20: title, a paragraph (`docs-author`, date, on the letter's sha); `## For the user`
and `## Merged findings` as tables `| Id | Done |`, each row saying what changed and which program return code asserts
it ("(return 26)").

### GSD plans `10-0{1..4}-PLAN.md`

**Analog:** `10.1-09-PLAN.md`: YAML front matter (`phase`, `plan`, `type: execute`, `wave`, `depends_on`,
`files_modified`, `autonomous: false`), then `<objective>`, `<execution_context>`, `<context>`, `<precondition>`,
`<tasks>` with `<task type="auto">` and one `<task type="checkpoint:decision" gate="blocking-human">` at the end,
`<verification>`, `<success_criteria>`, `## Artifacts this phase produces`, `<output>`. Per D-09 the tasks name the
role agents the main session spawns (not `gsd-executor`); one stage per plan (D-08).

## Shared Patterns

- **Counting:** `docs/sphinx/count_words.py` only; overruns carry the editor's one-line reason in the plan.
- **Evidence:** every claim either shown by an example's quoted output (`examples/printed.hpp` raw strings) or asserted
  unshown in the program; references independent of Numerixx, tolerances justified in comments.
- **Build gate per stage:** `numerixx_docs` warning-free; affected `numerixx_docs_example_roots_*` with GCC
  (`.planning/scripts/test.sh`); release: `check-toolchains.sh`, `lint_full` (clang-cl), `lint_cppcheck`, PDF read
  once via `numerixx_docs_pdf`.
- **Commit at each approved checkpoint** on `dev`; push only with approval.

## No Analog Found

None. D-05 (reviewing an out-of-chapter diff on `basics.md` and deriv pages) has a partial precedent: U4 in
`P9-decision.md` / `P9-response.md` (one-line edits to `basics.md` within the deriv phase).

## Metadata

**Search scope:** `docs/sphinx/` (plans, reviews, examples), `tests/test_roots_*.cpp`, `.planning/phases/10.1-*`.
