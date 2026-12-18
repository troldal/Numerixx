---
phase: 10-roots-manual-chapter
plan: 03
subsystem: docs
tags: [sphinx, manual, roots, stage-6, revision]

requires:
  - phase: 10-roots-manual-chapter
    provides: "The decision letter P10-decision.md, approved as recommended (Plan 02)"
provides:
  - "The revised roots chapter (f60aa01) and its response docs/sphinx/reviews/P10-response.md"
  - "The header comments on Failure::best and a pole corrected, with a second test pin (95bf117); the PDF's colon fixed (2860504)"
  - "The second round: P10-docs-reviewer-2.md and P10-numerics-2.md, decided in the letter's 'Second round' (acd7331)"
  - "The box 'Review round, decision letter and revision' ticked (5a81e1b)"
affects: [10-04 release]

actuals:
  tasks: 3
  commits: 7

key-files:
  created:
    - docs/sphinx/reviews/P10-response.md
    - docs/sphinx/reviews/P10-docs-reviewer-2.md
    - docs/sphinx/reviews/P10-numerics-2.md
  modified:
    - include/numerixx/roots.hpp (comments only)
    - tests/test_roots_protocol.cpp (a comment and a second static_assert pin)
    - docs/sphinx/conf.py
    - docs/sphinx/PHASE10_PLAN.md
    - docs/sphinx/reviews/P10-decision.md
    - docs/sphinx/roots/*.md (all but costs.md)
    - docs/sphinx/examples/roots_*.cpp (nine programs)
    - docs/sphinx/basics.md, docs/sphinx/deriv/index.md, derivative-of.md, handle-failures.md

key-decisions:
  - "The user approved the revision and N2-2 ('I approve', 2026-12-18)"
  - "N2-1 worded with 'can leave the domain', not 'well above the root': only what checks 20 and 24 assert"

requirements-completed: []

coverage:
  - id: D1
    description: "Every adopted or adapted decision of the letter (67 ids) has a row in the response"
    requirement: DOC-01
    verification:
      - kind: other
        ref: "the main session's id check of the letter's tables against P10-response.md: none missing"
        status: pass
    human_judgment: true
    rationale: "Wording is editorial; the second round and the user's approval judged it"
  - id: D2
    description: "The chapter within its budgets, the suite and the site clean after the revision"
    requirement: DOC-01
    verification:
      - kind: integration
        ref: "sh .planning/scripts/test.sh (74/74); cmake --build --preset gcc --target numerixx_docs; the budget check"
        status: pass
    human_judgment: false
  - id: D3
    description: "The new Bisection pin fails with the old claim (abs_error max)"
    requirement: DOC-01
    verification:
      - kind: unit
        ref: "mutation of test_roots_protocol.cpp:537 to dmax: static assertion failed; restored: 74/74"
        status: pass
    human_judgment: false

duration: about 1h 45m
completed: 2026-12-18
status: complete
---

# Phase 10 Plan 03: Stage 6 of the roots chapter, the revision - Summary

**The author carried out all 67 adopted or adapted decisions; the main session made the approved header comments, a
second test pin and the PDF's colon fix; the second round found D1 and N1 fixed and no new error of fact, and its four
wording findings are done. The user approved the revision.**

## How it ran

Inline in the main session (D-09). `docs-author` (one agent, resumed for the second round), the letter's
`docs-editor` (resumed for U4 and the second round's decisions), and the first round's `docs-reviewer` and
`numerics-reviewer` (resumed for the second round). The main session made U1, U2, U6 and N2-2, ran the numerics
reviewer's probes, the gates and every commit.

## Task Commits

1. **Task 1, Step 1: the user's decisions in the letter** - `a3e911b`
2. **Task 1, Step 2: U1 and U2, roots.hpp comments and the second test pin** - `95bf117`
3. **U6: conf.py, the space after a colon in the PDF** - `2860504`
4. **Task 1, Steps 3-4: the revision, the response, the plan's U4 changes** - `f60aa01`
5. **Task 2: the second round, its decisions and the author's changes** - `acd7331`
6. **Task 3: checkpoint** - the user answered "I approve" (2026-12-18); N2-2 and the box - `5a81e1b`

## Accomplishments

- **Header and test (U1, U2):** the comments of `Failure` and of solve's Errors on `Failure::best` say the bound
  "can saturate" at max and may then be no bound, and list `non_finite` at an end among the empty cases; a pole "can
  change sign like a root". A second `static_assert` pin: Bisection on `x == 0 ? NaN : x - 1e307` over
  [-1e308, 1e308] gives `Failure{non_finite, Root{0, 1e308}}`, derived by hand; with the old claim (max) the build
  fails. Lint on clang-cl: no finding.
- **PDF (U6):** `\relax` after `` \char`\: `` in `\nxx@colon@`; page 18 now prints `no root: no_sign_change`;
  `numerixx_docs_pdf` with no warning, 143 pages.
- **Revision:** D1 (when a `Failure` holds `best`, on handle-failures.md and basics.md), N1 (restricted-domain.md's
  one-sided difference, option A), and the rest of the letter. New checks: roots_restricted_domain 22-26,
  roots_handle_failures 14-17, roots_kepler 7, roots_find_a_bracket 8, roots_tolerances 21, roots_costs 2. The two
  values nobody had run held (g with `Forward<2>` in [1e-20, 1] converges; Brent with abs_tol 1e-12 on x - 1e-300
  returns 0).
- **Second round:** D2-1, D2-2, N2-1 (wording, by the author), N2-2 (the test heading, by the main session after the
  user). The numerics reviewer's probe P1 held: from a guess just above the root both functions converge.
- **Counts** (`count_words.py`): index 674/675, tutorial 580/620, choose-a-method 516/520, tolerances 520/520,
  find-a-bracket 371/380, restricted-domain 558/560, derivatives 414/420, other-types 292/350, handle-failures
  608/610, method-of-your-own 641/650, costs 209/210. Deriv: index 648/700, step 377/450, derivative-of 291/300,
  handle-failures 499/500. No reason line remains in the plan.

## Gates

- `sh .planning/scripts/test.sh`: 100% tests passed out of 74 (GCC 16), after Task 1, Task 2 and N2-2
- `numerixx_docs`: exit 0, no warning (each time); `numerixx_docs_pdf` after U6: exit 0
- The budget check: bad=0; the section checks: bad=0; quadrature unchanged since f255505
- `git diff --name-only 2836820 -- include tests`: roots.hpp and test_roots_protocol.cpp only, both approved (U1, U2,
  N2-2)
- Outside the chapter: every hunk of basics.md and the deriv pages lies in a paragraph Phase 10.1 changed (D-05)

## Deviations from Plan

- U6 (conf.py) is not in the plan's files_modified; the user approved it for stage 6 at Plan 02's checkpoint, and the
  main session made it in its own commit.
- The plan names `/gsd-execute-phase 10 --interactive`; the phase runs without the flag, inline as D-09 requires.
- The letter's editor and the reviewers were resumed rather than spawned fresh, as the plan prefers.

## Next

Plan 10-04: stage 7, the release: five toolchains, the site and the PDF, the push (with the user's approval), CI, and
the Codex review.
