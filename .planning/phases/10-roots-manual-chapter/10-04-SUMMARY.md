---
phase: 10-roots-manual-chapter
plan: 04
subsystem: docs
tags: [sphinx, manual, roots, stage-7, release, codex]

requires:
  - phase: 10-roots-manual-chapter
    provides: "The revised chapter, approved by the user (Plan 03)"
provides:
  - "The roots chapter on origin/dev (df24f79), CI run 50286435197 passed"
  - "The independent Codex review docs/sphinx/reviews/P10-codex.md: 7 findings, all reproduced, all adopted (8ec4801)"
  - "docs/roots/design.md in line with the header; the roots row of CLAUDE.md 'done'"
  - "The box 'Release' ticked (015c181)"
affects: [11 quadrature chapter]

actuals:
  tasks: 4
  commits: 6

key-files:
  created:
    - docs/sphinx/reviews/P10-codex.md
  modified:
    - docs/sphinx/roots/handle-failures.md, restricted-domain.md, index.md
    - docs/sphinx/examples/roots_handle_failures.cpp (check 18), roots_restricted_domain.cpp (check 27, check 8's comment)
    - docs/sphinx/reviews/P10-response.md (section Codex)
    - docs/roots/design.md
    - docs/sphinx/PHASE10_PLAN.md
    - CLAUDE.md

key-decisions:
  - "The user approved the push of db573d3 ('Yes, push it', 2026-12-18)"
  - "The user adopted all seven Codex findings and approved the push of the result ('adopt-and-push: 1-7', 2026-12-18)"
  - "The roots row of CLAUDE.md becomes 'done' (the user's request at Task 4)"

requirements-completed: [DOC-01]

coverage:
  - id: D1
    description: "Five toolchains and their static analysis pass on RELEASE_SHA db573d3 and again on df24f79"
    requirement: DOC-01
    verification:
      - kind: integration
        ref: "sh .planning/scripts/check-toolchains.sh: ten lines pass, twice"
        status: pass
    human_judgment: false
  - id: D2
    description: "CI passed on both pushed commits"
    requirement: DOC-01
    verification:
      - kind: integration
        ref: "gh run view 50281044177 (db573d3) and 50286435197 (df24f79): success, jobs gcc, clang, emscripten, windows (cl), docs"
        status: pass
    human_judgment: false
  - id: D3
    description: "Every Codex finding reproduced before it was acted on, and each adopted fix checked"
    requirement: DOC-01
    verification:
      - kind: other
        ref: ".scratch/phase10-codex/repro.cpp and repro6.cpp; checks 18 and 27 of the example programs"
        status: pass
    human_judgment: true
    rationale: "The user decided the findings at the checkpoint"

duration: about 2h
completed: 2026-12-18
status: complete
---

# Phase 10 Plan 04: Stage 7 of the roots chapter, the release - Summary

**The chapter passed all five toolchains and their static analysis, the site and the PDF, and CI; Codex found seven
places where a page or the design record says more than the header, all reproduced and all fixed; the result is on
origin/dev with CI passed.**

## How it ran

Inline in the main session (D-09). The main session ran the toolchains, the pushes, CI and the Codex CLI, reproduced
every finding, and made fix 7 and the CLAUDE.md row; the letter's `docs-editor` worded fixes 1 to 6 within the
budgets and the stage 6 `docs-author` made them.

## Task Commits

1. **Task 1: five toolchains, site and PDF on RELEASE_SHA `db573d3`** - no commit (nothing changed)
2. **Task 2: checkpoint** - the user answered "Yes, push it" (2026-12-18)
3. **Task 3: push of `db573d3`, CI run 50281044177 success; the Codex review** - `0a2844e`
4. **Task 4: checkpoint** - the user answered "adopt-and-push: 1-7, and change the roots row to done"
5. **After the decision:** the roots row of CLAUDE.md `23d5f0e`; the fixes `8ec4801`; the record `df24f79`; push of
   `df24f79`, CI run 50286435197 success; the box `015c181`

## The ten lines

On `db573d3` (RELEASE_SHA) and again on `df24f79` (after the Codex fixes), identical:

```
gcc: pass (100% tests passed out of 74)
gcc-lint: pass
clang: pass (100% tests passed out of 74)
clang-lint: pass
emscripten: pass (100% tests passed out of 74)
emscripten-lint: pass
cl: pass (100% tests passed out of 74)
cl-lint: pass
clang-cl: pass (100% tests passed out of 74)
clang-cl-lint: pass
```

## The Codex review

Codex CLI 0.174.0, gpt-6.1-sol, high, read-only, on 2464d4e..db573d3; it did not read the earlier reviews. Seven
findings, all reproduced, none a fault of the library:

1. (major) `best`'s bound with a bracket wider than max: "unless the bracket's width overflows".
2. "The bound can be far wider than you asked for" (a method of one's own may fail with the seed).
3. A numerical derivative evaluates beyond the bracket: "Only a numerical derivative reaches outside"; check 27.
4. A tolerance that already accepts the bracket returns a pole: the note qualified, "`solve` normally stops"; check 18.
5. The relative bound "except among the type's smallest numbers".
6. Check 8's tolerance 1e-13 given its estimate (at most about 3e-14).
7. `docs/roots/design.md`: the bound can saturate; `invalid_argument` for bad tolerances and ends.

All seven adopted (8ec4801). Pages at their budgets: handle-failures 610/610, restricted-domain 560/560, index
675/675.

## Gates

- `sh .planning/scripts/test.sh`: 100% tests passed out of 74, after the fixes
- `numerixx_docs_pdf`: exit 0, no Sphinx or Doxygen warning, no undefined reference, 143 pages (before and after the
  fixes)
- The budget check: bad=0
- `git diff --name-only db573d3 HEAD -- include`: empty
- `git rev-parse origin/dev` = df24f79c4718cc2f15ff03e1deed1f2dff6bbc6d; its CI run 50286435197 concluded success

## Deviations from Plan

- The editor, not only the author, worked on fixes 1 to 6: three pages were at 2 words or fewer below their budgets,
  so the wording and the cuts were the editor's (docs/sphinx/CLAUDE.md: an overrun goes to the editor).
- The phase runs without `--interactive`, inline as D-09 requires.

## Not pushed

The box commit `015c181` and this SUMMARY with STATE and ROADMAP: records only, for the next push the user approves.

## Next

Phase verification (gsd-verifier against ROADMAP's three criteria for Phase 10), then the roadmap update.
