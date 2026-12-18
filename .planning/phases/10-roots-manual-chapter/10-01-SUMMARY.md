---
phase: 10-roots-manual-chapter
plan: 01
subsystem: docs
tags: [sphinx, manual, roots, stage-4, edit]

requires:
  - phase: 10.1-api-conformance-with-the-c-design-guide
    provides: "Failure<T> {reason, best} in roots, the invalid_argument entry, the method protocol's pass-through rule"
provides:
  - "The plan's amendment 'After Phase 10.1' with the budgets 610 (handle-failures.md) and 675 (index.md)"
  - "An unshown check of a filled best in roots_handle_failures.cpp (return 13)"
  - "The eleven roots pages edited to one voice and their budgets; the record 'Stage 4: the edit'"
  - "Phase 10.1's sentences on basics.md and four deriv pages edited"
affects: [10-02 review round, 11 quadrature chapter]

actuals:
  tasks: 4
  commits: 3

key-files:
  created: []
  modified:
    - docs/sphinx/PHASE10_PLAN.md
    - docs/sphinx/examples/roots_handle_failures.cpp
    - docs/sphinx/roots/*.md (all but reference.md)
    - docs/sphinx/basics.md
    - docs/sphinx/deriv/handle-failures.md, index.md, step.md, derivative-of.md

key-decisions:
  - "The user approved stage 4 and the amendment 'After Phase 10.1' ('approve', 2026-12-18)"
  - "The PDF's lost space after a colon (conf.py, \\nxx@colon@) stays an open point for the review round: the user did not take up the fix at the checkpoint"

requirements-completed: []

coverage:
  - id: D1
    description: "roots_handle_failures.cpp asserts a bracketed failure whose best is Root{0.5, 0.5}, values by hand"
    requirement: DOC-01
    verification:
      - kind: integration
        ref: "ctest --preset gcc -R numerixx_docs_example_roots_handle_failures"
        status: pass
    human_judgment: false
  - id: D2
    description: "Every roots page within its budget or with the editor's reason line; numerixx_docs and numerixx_docs_pdf with no warning"
    requirement: DOC-01
    verification:
      - kind: other
        ref: "Task 2's budget check over count_words.py; cmake --build --preset gcc --target numerixx_docs_pdf"
        status: pass
    human_judgment: true
    rationale: "Voice, terms and the cuts are editorial; the user approved them at the checkpoint, and stage 5 reviews them"

duration: about 1h 30m
completed: 2026-12-18
status: complete
---

# Phase 10 Plan 01: Stage 4 of the roots chapter, the edit - Summary

**The roots chapter is cut from 5,713 to 5,451 prose words, in one voice, with the plan amended for Phase 10.1 and a
filled `best` asserted by a check worked out by hand; the user approved the stage.**

## Performance

- **Started:** 2026-12-18, at STAGE4_BASE `2464d4e` (the phase-start STATE commit on top of 89148b8)
- **Completed:** 2026-12-18
- **Tasks:** 4 (three of work, one checkpoint)
- **Files modified:** 19 (the 18 of the plan's list but none of the six roots pages untouched; reference.md unchanged)

## How it ran

Inline in the main session (D-09), on Opus, with `docs-editor` (one agent, resumed with SendMessage for Tasks 2 and 3)
and `docs-author` (Task 1 only). The role agents committed nothing; the main session ran every gate and commit.

## Task Commits

1. **Task 1: the amendment, the check of a filled best, handle-failures.md** - `2baffa6`
2. **Task 2: the other ten pages to one voice and their budgets** - `a46e119`
3. **Task 3: the sentences outside the chapter, the PDF read, the record, the two boxes** - `23e5c72`
4. **Task 4: checkpoint** - the user answered "approve" (2026-12-18)

## Accomplishments

- **Amendment (D-01, D-07):** `## After Phase 10.1` in PHASE10_PLAN.md, items (a) to (f); Budget cells
  `610 (was 560; After Phase 10.1)` and `675 (was 650; After Phase 10.1)`; target 5,515; reader task 4 extended.
- **Check (D-02):** lines 169-182 of roots_handle_failures.cpp, after `// </pole>` (line 85) and before `return 0;`
  (line 183). The author's mutation run: with the expected `.abs_error = 0.25` the program exited with 13; restored
  to 0.5, ctest printed "100% tests passed out of 1". The library agreed with the hand derivation.
- **Counts** (`python docs/sphinx/count_words.py docs/sphinx/roots`, after Task 3):

  | Page | f255505 | Now | Budget |
  |---|---|---|---|
  | index.md | 736 | 685 | 675, over by 10 with its reason line |
  | tutorial.md | 650 | 620 | 620 |
  | choose-a-method.md | 502 | 515 | 520 |
  | tolerances.md | 560 | 519 | 520 |
  | find-a-bracket.md | 370 | 379 | 380 |
  | restricted-domain.md | 600 | 560 | 560 |
  | derivatives.md | 466 | 419 | 420 |
  | other-types.md | 300 | 302 | 350 |
  | handle-failures.md | 574 | 593 | 610 |
  | method-of-your-own.md | 688 | 650 | 650 |
  | costs.md | 240 | 209 | 210 |
  | reference.md | 27 | 27 | - |

  Folder total 5,478; without reference.md 5,451, against about 5,515.
- **Outside the chapter (D-05, D-06):** the main session read `git diff` of basics.md and docs/sphinx/deriv. Every
  hunk lies in a place the action names: on basics.md the error-side paragraph of "Results" and the section "Threads
  and units" (the opening paragraph unchanged); on deriv/handle-failures.md the list of "When there is no
  derivative"; on deriv/index.md the assumed-knowledge sentence; on deriv/step.md the sentence before the scaled
  example; on deriv/derivative-of.md the sentence before the block. Deriv counts: index.md 646/700, step.md 377/450,
  derivative-of.md 292/300, handle-failures.md 498/500. Nothing under docs/sphinx/quadrature changed.
- **Q1 (D-12):** holds on roots, deriv and quadrature's index.md; no overview changed for it.
- **The PDF read** (roots chapter, PDF pages 13 to 31 of 143): the note of choose-a-method.md reworded for its wide
  word gaps in print; a sentence introducing a block stands at a page foot on pages 13, 14, 15, 19 and 24 (a possible
  `_ext/numerixx_latex.py` change for every chapter, not made); page 18 prints `no root:no_sign_change` without the
  space (confirmed by the main session in the built PDF; the cause is `\char`\:` before `\ifx` in conf.py's
  `\nxx@colon@`, the editor's one-`\relax` fix was tested only in a scratch copy).

## Gates

- `sh .planning/scripts/test.sh`: 100% tests passed out of 74 (GCC 16)
- `numerixx_docs` (after Tasks 1 and 2) and `numerixx_docs_pdf` (after Task 3): exit 0, no Sphinx or Doxygen
  warning, no unresolved reference in the final LaTeX pass, 143 pages
- Task 2's budget check: bad=0; the scope check of Task 3: no file outside the stage changed; the Q1 check: 0
- Lint (`lint` on build/clang-cl, files changed against HEAD, before Task 1's commit): no finding
- `git diff --name-only f255505 -- docs/sphinx/examples docs/sphinx/plots` lists only roots_handle_failures.cpp

## Decisions Made

- The user approved stage 4 and the amendment ("approve", 2026-12-18).
- The colon fix in conf.py was offered at the checkpoint and not taken up; it stays an open point for stage 5.
- The editor's added cross-reference "or `invalid_step`" in handle-failures.md's error list stands, under the approval.

## Deviations from Plan

- The plan's comment asks for `/gsd-execute-phase 10 --interactive`; the user ran it without the flag. The main
  session carried the plan out inline as D-09 requires, without the per-plan menu.
- The PDF was built before Task 3's Step 1 rather than after it, so that one resume of the editor covered Steps 1 to
  3; Step 1 touched no roots page, and the PDF was rebuilt on the final tree before the commit.
- A STATE commit (`2464d4e`, the phase start) precedes Task 1, so STAGE4_BASE is that commit, not 89148b8.

## Open points for the review round (Plan 02)

In "Stage 4: the edit" of PHASE10_PLAN.md: the printed "213 steps" against 212 on other pages; `invalid_step` with
no example; header-only claims on handle-failures.md ("diverged", the exact hit on a pole, a non-finite bracket end)
and find-a-bracket.md (a guess far smaller than the root's scale); the unsaid advice on using `best`'s bound; the
positional "below" on reference.md; the inline Halley call on derivatives.md; "fused arithmetic" on costs.md; no room
left on tutorial.md, restricted-domain.md and method-of-your-own.md; the `rel_tol` sentence cut from tolerances.md;
the PDF's lost space after a colon (conf.py) and the page-foot sentences.

## Next

Plan 10-02: stage 5, the review round (critic, docs-reviewer, numerics-reviewer, docs-reader) and the decision letter,
on commit `23e5c72` (or the SUMMARY's commit after it).
