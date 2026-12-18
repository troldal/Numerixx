---
phase: 10-roots-manual-chapter
plan: 02
subsystem: docs
tags: [sphinx, manual, roots, stage-5, review]

requires:
  - phase: 10-roots-manual-chapter
    provides: "The edited chapter at 2836820 (Plan 01, stage 4)"
provides:
  - "The four review reports at REVIEW_SHA 2836820 (docs/sphinx/reviews/P10-critic.md, -docs-reviewer.md, -numerics.md, -reader.md)"
  - "The editor's decision letter docs/sphinx/reviews/P10-decision.md, every finding decided, items U1-U7 for the user"
  - "The user's decision on the letter: as recommended"
affects: [10-03 revision and second round, 10-04 release]

actuals:
  tasks: 3
  commits: 2

key-files:
  created:
    - docs/sphinx/reviews/P10-critic.md
    - docs/sphinx/reviews/P10-docs-reviewer.md
    - docs/sphinx/reviews/P10-numerics.md
    - docs/sphinx/reviews/P10-reader.md
    - docs/sphinx/reviews/P10-decision.md
  modified: []

key-decisions:
  - "The user approved the decision letter as recommended ('I approve', 2026-12-18): U1 to U7 as the editor recommends"
  - "Two findings are major: D1 (when a Failure holds best) and N1 (why the one-sided difference works on restricted-domain.md); the second round is by docs-reviewer and numerics-reviewer"

requirements-completed: []

coverage:
  - id: D1
    description: "Four reports saved whole at REVIEW_SHA, the numerics reviewer's probes P1-P3 run and recorded"
    requirement: DOC-01
    verification:
      - kind: other
        ref: "Task 1's header, section and scope checks (bad=0, scope ok); probes.cpp in the scratchpad, all three expectations held"
        status: pass
    human_judgment: false
  - id: D2
    description: "Every finding id of the four reports has one decision in the letter"
    requirement: DOC-01
    verification:
      - kind: other
        ref: "Task 2's id check over C1-C16, D1-D13, D-U1, D-U2, N1-N9, R1-R14: none missing; 54 table rows"
        status: pass
    human_judgment: true
    rationale: "The decisions are editorial; the user approved the letter at the checkpoint"

duration: about 1h 15m
completed: 2026-12-18
status: complete
---

# Phase 10 Plan 02: Stage 5 of the roots chapter, the review round - Summary

**Four reviewers read the chapter at 2836820. They agree that its numbers, figures and programs hold, and found two
major errors (when a `Failure` holds `best`; why the one-sided difference works). A fresh editor decided all 54
findings, and the user approved the letter as recommended.**

## Performance

- **Started:** 2026-12-18, at REVIEW_SHA `2836820`
- **Completed:** 2026-12-18
- **Tasks:** 3 (two of work, one checkpoint)

## How it ran

Inline in the main session (D-09). `docs-critic`, `docs-reviewer`, `numerics-reviewer` and `docs-reader` ran in
parallel on 2836820; the main session saved each report whole, ran the numerics reviewer's probes (it has no shell),
and committed. A fresh `docs-editor`, not the one of stage 4, wrote the letter.

## Task Commits

1. **Task 1: the four reports, with the probe runs** - `2fb1d2f`
2. **Task 2: the decision letter** - `19bdd50`
3. **Task 3: checkpoint** - the user answered "I approve" (2026-12-18), taken as "as-recommended"

## The round in numbers

| Report | Findings | Major | Adopted | Adapted | Rejected |
|---|---|---|---|---|---|
| Critic (C1-C16) | 16 | 0 | 6 | 9 | 1 (C12) |
| Docs-reviewer (D1-D13, D-U1, D-U2) | 15 | 1 (D1) | 11 | 3 | 1 (D-U2) |
| Numerics-reviewer (N1-N9) | 9 | 1 (N1) | 8 | 1 | 0 |
| Reader (R1-R14) | 14 | 0 | 9 | 4 | 1 (R13, not this phase) |
| All | 54 | 2 | 34 | 17 | 3 |

- **Probes (main session, GCC 16, at 2836820):** P1, the log from 2e-12 with `Forward<2>`, gives `non_finite`; its
  slope at 1e-13 is 4.38e6 against 1e13; √x - 1e-6 from 5e-13 converges within its bound. P2: x - 1e-300 in
  `cpp_bin_float_50` costs 1164 evaluations. P3: Bisection's `best` is Root{0, 1e308}, Brent's Root{1e308, max}.
  All three held as the reviewer derived.
- **Phase 10.1's claims (D-03, D-04):** the docs-reviewer confirmed that a refused call never calls `fn` and that a
  method of one's own gets `invalid_step` for any other reason than its own `non_finite` or `not_converged`, and the
  hand derivation of check 13. Reader task 4's reason "no bracket from a guess" is too general (U4 b).
- **Outside the chapter (D-05):** true, apart from the `best` sentence on basics.md (D1) and editorial points.
- **The reader** did all five tasks from the pages alone, each result within its bound; it guessed the type of
  `best` (R2) and how `best` is filled (R1, merged with D1).

## The user's decisions (Task 3), item by item

As recommended, on 2026-12-18:
- **U1 yes:** reword the comment of `Failure` (`roots.hpp:176-181`) and the last sentence of solve's Errors on
  `Failure::best` (`roots.hpp:3504-3508`), as the letter's old and proposed text; reword the comment of
  `tests/test_roots_protocol.cpp:493-522` and add N3's Bisection case as a second pin.
- **U2 yes:** `roots.hpp:3460-3461`, "can change sign like a root, and is then returned as one", with U1.
- **U3 (A):** keep the `<one-sided>` block of restricted-domain.md with the true explanation and five new checks in
  `roots_restricted_domain.cpp`; the plan's three places change to the letter's wording.
- **U4 (a)-(e) yes:** the plan changes, no budget raised.
- **U5 as decided:** the alias sentence cut from eight guide pages; "213 points"; "fused arithmetic" stays; the
  bracket's definition stays on derivatives.md; no shown block reads `best` (D-02 stands).
- **U6 yes:** the main session adds `\relax` after `` \char`\: `` in conf.py's `\nxx@colon@` in stage 6 and reads
  page 18 and a few `nxx::` lines of the PDF.
- **U7 backlog:** keeping an introducing sentence with its block in the PDF, once for all chapters, after Phase 11.

## Gates

- `sh .planning/scripts/test.sh`: 100% tests passed out of 74 (GCC 16), at 2836820
- `numerixx_docs` at 2836820: exit 0, no warning
- Task 1: headers and sections present (bad=0); scope check: nothing under include, tests, the pages, examples,
  plots, basics.md or PHASE10_PLAN.md changed
- Task 2: every id decided; the letter's first line, `## For the user`, `## Merged findings`, `## Counts` and "The
  second, targeted round:" present
- `git diff --name-only 2836820 -- include tests docs/sphinx/roots docs/sphinx/examples docs/sphinx/basics.md
  docs/sphinx/deriv docs/sphinx/quadrature`: empty

## Deviations from Plan

- None. The two docs-reviewer items labelled U1 and U2 in its report are called D-U1 and D-U2 in the letter, so
  they do not clash with the user's items.

## Next

Plan 10-03: stage 6. The author revises the chapter from the letter; the main session makes U1, U2 (with the test)
and U6; the docs-reviewer and the numerics-reviewer read again; the response `P10-response.md`.
