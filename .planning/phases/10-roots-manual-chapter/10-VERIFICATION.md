---
phase: 10-roots-manual-chapter
verified: 2026-12-18T11:45:00Z
status: human_needed
score: 28/31 must-haves verified (3 roadmap criteria and 28 plan truths; 3 process-only truths need the user's confirmation)
covered_files: [".planning/phases/10-roots-manual-chapter/10-01-PLAN.md", ".planning/phases/10-roots-manual-chapter/10-01-SUMMARY.md", ".planning/phases/10-roots-manual-chapter/10-02-PLAN.md", ".planning/phases/10-roots-manual-chapter/10-02-SUMMARY.md", ".planning/phases/10-roots-manual-chapter/10-03-PLAN.md", ".planning/phases/10-roots-manual-chapter/10-03-SUMMARY.md", ".planning/phases/10-roots-manual-chapter/10-04-PLAN.md", ".planning/phases/10-roots-manual-chapter/10-04-SUMMARY.md", "CLAUDE.md", "docs/roots/design.md", "docs/sphinx/PHASE10_PLAN.md", "docs/sphinx/basics.md", "docs/sphinx/conf.py", "docs/sphinx/deriv/derivative-of.md", "docs/sphinx/deriv/handle-failures.md", "docs/sphinx/deriv/index.md", "docs/sphinx/deriv/step.md", "docs/sphinx/examples/roots_costs.cpp", "docs/sphinx/examples/roots_find_a_bracket.cpp", "docs/sphinx/examples/roots_handle_failures.cpp", "docs/sphinx/examples/roots_kepler.cpp", "docs/sphinx/examples/roots_method_of_your_own.cpp", "docs/sphinx/examples/roots_other_types.cpp", "docs/sphinx/examples/roots_overview.cpp", "docs/sphinx/examples/roots_restricted_domain.cpp", "docs/sphinx/examples/roots_tolerances.cpp", "docs/sphinx/reviews/P10-codex.md", "docs/sphinx/reviews/P10-critic.md", "docs/sphinx/reviews/P10-decision.md", "docs/sphinx/reviews/P10-docs-reviewer-2.md", "docs/sphinx/reviews/P10-docs-reviewer.md", "docs/sphinx/reviews/P10-numerics-2.md", "docs/sphinx/reviews/P10-numerics.md", "docs/sphinx/reviews/P10-reader.md", "docs/sphinx/reviews/P10-response.md", "docs/sphinx/roots/choose-a-method.md", "docs/sphinx/roots/costs.md", "docs/sphinx/roots/derivatives.md", "docs/sphinx/roots/find-a-bracket.md", "docs/sphinx/roots/handle-failures.md", "docs/sphinx/roots/index.md", "docs/sphinx/roots/method-of-your-own.md", "docs/sphinx/roots/other-types.md", "docs/sphinx/roots/reference.md", "docs/sphinx/roots/restricted-domain.md", "docs/sphinx/roots/tolerances.md", "docs/sphinx/roots/tutorial.md", "include/numerixx/roots.hpp", "tests/test_roots_protocol.cpp"]
covered_digest: "v4:sha256:dffc3cdb535299958ad90f0a03420d7330fb1387c1b3852b12e6ce71c5689837"
behavior_unverified: 0
overrides_applied: 0
human_verification:
  - test: "Confirm that you asked for the roots row of CLAUDE.md to become 'done' (commit 23d5f0e) at Plan 04's checkpoint"
    expected: "Yes. Plan 04 has the judgment-tier prohibition 'The main session does not change CLAUDE.md ... in this plan', and 23d5f0e changes CLAUDE.md. 10-04-SUMMARY.md records it as your request ('adopt-and-push: 1-7, and change the roots row to done'). If you asked for it, the prohibition was not broken in spirit"
    why_human: "Only you know what you said at the checkpoint. The repository shows only the commit, and the record that the agent wrote"
  - test: "Confirm the process facts of the four stages that only the session saw: each stage ran inline in the main session with its role agents kept apart (editor: no program; author: no page or plan text); you approved at each blocking checkpoint (stage 4 'approve', stage 5 'I approve', stage 6 'I approve', push 'Yes, push it', Codex 'adopt-and-push: 1-7'); Codex ran with -s read-only; no role agent committed"
    expected: "Each matches what you remember. What the repository can show does hold: all 20 commits of the phase have the author troldal; no push was forced (the CI head 3a25161 of 10.1 is an ancestor of df24f79); git shows no change to include/, tests/ or quadrature in Plans 01, 02 and 04, and only comment lines in include/ in Plan 03"
    why_human: "These are judgment-tier process prohibitions and process-only truths (D-08, D-09, D-11, D-12). Under D-10 your checkpoints are the acceptance, so a verifier can only point to the records, not confirm them"
---

# Phase 10: The roots chapter of the manual - Verification Report

**Phase Goal:** The `nxx::roots` chapter rewritten to the theory cap and the budgets, through the manual's workflow
(`docs/sphinx/CLAUDE.md`), to the approved plan `docs/sphinx/PHASE10_PLAN.md`
**Verified:** 2026-12-18T11:45:00Z
**Status:** human_needed (all checks of the code, the build and the records pass; two confirmations of process facts
are for the user)
**Re-verification:** No - initial verification

## Goal Achievement

### Roadmap success criteria (the contract)

| # | Criterion | Status | Evidence (run by the verifier, at HEAD cabf252 unless said otherwise) |
|---|---|---|---|
| 1 | Every page within its budget or with the editor's reason in the plan; `numerixx_docs` builds with no warning | VERIFIED | `python docs/sphinx/count_words.py docs/sphinx/roots`: index 675/675, tutorial 580/620, choose-a-method 516/520, tolerances 520/520, find-a-bracket 371/380, restricted-domain 560/560, derivatives 414/420, other-types 292/350, handle-failures 610/610, method-of-your-own 641/650, costs 209/210 (budgets from the table in PHASE10_PLAN.md and "After Phase 10.1"); reference.md 29, "as is". No page over, so no reason line is needed, and the plan says the one for index.md went with stage 5's cuts. `cmake --build --preset gcc --target numerixx_docs`: exit 0; Sphinx runs with `-E -W` (docs/CMakeLists.txt:52), so it re-read all 38 pages and a warning would have failed it; "build succeeded" twice (html, latex) |
| 2 | Review round, decision letter and revision done (`docs/sphinx/reviews/P10-*.md`) | VERIFIED | P10-critic.md, P10-docs-reviewer.md, P10-numerics.md, P10-reader.md (all at 2836820); P10-decision.md has a row for every id C1-C16, D1-D13, D-U1, D-U2, N1-N9, R1-R14 (verifier's grep: none missing), "## For the user", "## Counts" (54 findings: 34 adopted, 17 adapted, 3 rejected), the user's decisions U1-U7, and "## Second round" (N2-1, N2-2, D2-1, D2-2 decided); P10-response.md has a row per decision, "## Second round" and "## Codex"; second-round files P10-docs-reviewer-2.md and P10-numerics-2.md exist |
| 3 | All five toolchains, the site and the PDF, CI; the Codex review and its adopted findings | VERIFIED | `gh run view 50286435197`: headSha df24f79 = `git rev-parse origin/dev`, conclusion success, jobs clang, gcc, windows (cl), emscripten, docs all success; run 50281044177 on db573d3 success. build/check-{gcc,clang,emscripten,cl,clang-cl}.log, written 12:28-12:30 after df24f79 (committed 12:27:59), each ends "100% tests passed out of 74"; their lint logs show no finding. Verifier re-ran: `sh .planning/scripts/test.sh` 74/74 (13 roots examples); clang-cl `lint_full` exit 0, no finding; `numerixx_docs_pdf` exit 0, "Output written on numerixx.pdf (143 pages)", no "undefined" in the final numerixx.log. P10-codex.md: Codex's text, "## Reproductions (main session)", proposed fixes, all 7 marked "Adopted (8ec4801)"; spot-checked on the pages: "unless the bracket's width overflows", "can be far wider", "unless the bracket already meets the tolerance" (handle-failures.md), "except among the type's smallest numbers" (index.md), "Only a numerical derivative" (restricted-domain.md), `return 27` (roots_restricted_domain.cpp), "can saturate" and `invalid_argument` (docs/roots/design.md:58, 87-88). HEAD differs from df24f79 only in records (ROADMAP, STATE, 10-04-SUMMARY, one line of PHASE10_PLAN.md) |

The goal's "to the theory cap" rests on judgment, not a count: the plan's "Holds" column sets the cap per page, the
critic (whose role includes "theory over the cap", docs/sphinx/CLAUDE.md:101) and the numerics reviewer reviewed it,
and the user approved each stage. The verifier found no contrary evidence.

### Plan truths

| Plan | Truth (short) | Status | Evidence |
|---|---|---|---|
| 01 | "After Phase 10.1" section in PHASE10_PLAN.md | VERIFIED | PHASE10_PLAN.md:253-285: what the five pages hold, the budgets, D-02 to D-06 |
| 01 | Unshown check of a filled `best` (Bisection, [0, 1], NaN at the midpoint, Root{0.5, 0.5}, exact) | VERIFIED | roots_handle_failures.cpp:170-182, hand derivation in the comment, exact `==`, `return 13;`; the example test passes; the page shows no new block (9 literalinclude, as planned) |
| 01 | Reader task 4 extended; two claims left to docs-reviewer | VERIFIED | PHASE10_PLAN.md:280-283; P10-reader.md "## Task 4"; P10-docs-reviewer.md "## The claims of Phase 10.1" |
| 01 | Budgets 610 and 675, others as of 2026-11-11, each page within or with a reason | VERIFIED | Budget column of the plan; counts above |
| 01 | `numerixx_docs` clean; full suite with GCC, 13 roots examples | VERIFIED | Verifier's runs above |
| 01 | Outside the chapter only Phase 10.1's paragraphs; nothing under quadrature | VERIFIED | `git diff --name-only 2464d4e HEAD -- docs/sphinx/quadrature docs/sphinx/plots`: empty; the deriv pages within their budgets (index 648, step 377, derivative-of 291, handle-failures 499) |
| 01 | Inline, docs-editor on Fable and docs-author on Opus, roles apart, blocking checkpoint | UNCERTAIN | Process only: recorded in 10-01-SUMMARY.md; P01 changed one example program only (`git diff --name-only 2464d4e 2836820 -- docs/sphinx/examples docs/sphinx/plots`), as planned. Human item 2 |
| 01 | Q1 on the three overviews; the PDF read | VERIFIED (Q1); the PDF read is a record | roots, deriv and quadrature index.md: Tutorial and Reference hold only toctrees, Guide holds its toctree and "Start with [Choose a method](choose-a-method.md)." |
| 02 | Four reports at one commit | VERIFIED | Each header names commit 2836820 and the role |
| 02 | docs-reviewer checked the two claims by probes | VERIFIED | P10-docs-reviewer.md "## The claims of Phase 10.1", names the probe files |
| 02 | Reader did five tasks; `best` empty confirmed | VERIFIED | P10-reader.md "## Task 1" to "## Task 5" |
| 02 | Phase 10.1's paragraphs outside the chapter reviewed; no quadrature page | VERIFIED | P10-docs-reviewer.md "## Outside the chapter" |
| 02 | Fresh editor wrote the letter, every finding decided, user items first, second round named | VERIFIED | P10-decision.md header ("this editor did not make the edit of stage 4"), "## For the user" at line 19, ids complete; the model (Fable) is not in the file |
| 02 | Inline, checkpoint, no page/program/header/test changed | VERIFIED (scope); checkpoint is a record | `git diff --name-only 2836820 3f105ec -- include tests docs/sphinx/roots docs/sphinx/examples docs/sphinx/plots docs/sphinx/basics.md docs/sphinx/deriv docs/sphinx/quadrature docs/sphinx/PHASE10_PLAN.md`: empty |
| 03 | User's decisions recorded; author carried out every decision | VERIFIED | P10-decision.md:12-17; P10-response.md rows per section |
| 03 | Second round by the major findings' reviewers, decided and done | VERIFIED | P10-docs-reviewer-2.md, P10-numerics-2.md; P10-decision.md "## Second round"; the N2-1 and D2-1 sentences on the pages |
| 03 | Budgets, docs and suite still hold | VERIFIED | Counts and runs above (later state, at HEAD) |
| 03 | Outside the chapter only what the letter decided; no quadrature | VERIFIED | As above; reference.md's change is letter item G5 (P10-response.md:38) |
| 03 | include/ and tests/ only approved comments or tests | VERIFIED | include/numerixx/roots.hpp: every changed line is a comment; tests/test_roots_protocol.cpp: a comment and one new `static_assert` pin (U1, N2-2 recorded in P10-decision.md) |
| 03 | Inline, models of the definitions, checkpoint | UNCERTAIN | Process only; human item 2 |
| 03 | Box "Review round ..." ticked with evidence | VERIFIED | PHASE10_PLAN.md:392 |
| 04 | Five toolchains and their lint on the chapter's last commit | VERIFIED | build/check-*.log (above); verifier's clang-cl `lint_full` at HEAD; CI on df24f79 |
| 04 | Site and PDF without warning; budgets | VERIFIED | Verifier's runs above |
| 04 | Push only after approval, by refspec, not forced; CI success per push | VERIFIED (not forced, CI); approval is a record | 3a25161 (CI head of Phase 10.1) is an ancestor of df24f79; both runs success |
| 04 | Codex read-only on the pushed commit; findings reproduced; dispositions | VERIFIED | P10-codex.md header (`codex exec -s read-only --ephemeral`, db573d3), "## Reproductions (main session)", "Adopted (8ec4801)" for all 7 |
| 04 | Blocking checkpoint where the user decided | UNCERTAIN | Process only: P10-codex.md:9 records the decision; human item 2 |
| 04 | No gsd-code-review, no separate UAT | VERIFIED | The phase folder has no REVIEW.md or UAT.md |
| 04 | Box "Release" ticked with evidence | VERIFIED | PHASE10_PLAN.md:393: the ten results, db573d3 and df24f79, the PDF, df24f79 and CI 50286435197, P10-codex.md, "not pushed: this record only" |

**Score:** 28/31 truths verified (3 roadmap criteria, 28 plan truths); 3 process-only truths need the user's
confirmation; 0 present but behavior-unverified (a documentation phase has no state transition to test).

### Required Artifacts

`gsd-tools query verify.artifacts` on each plan: 3/3, 5/5, 3/3, 3/3 passed (existence and `contains` pattern).

| Artifact | Status | Details |
|---|---|---|
| `docs/sphinx/PHASE10_PLAN.md` | VERIFIED | "## After Phase 10.1", "Stage 4: the edit", boxes ticked with evidence |
| `docs/sphinx/examples/roots_handle_failures.cpp` | VERIFIED | Checks 13-18; built and run as `numerixx_docs_example_roots_handle_failures` (passes) |
| `docs/sphinx/roots/*.md` (11 pages + reference) | VERIFIED | Within budget; built by Sphinx with -W |
| `docs/sphinx/reviews/P10-*.md` (critic, docs-reviewer, numerics, reader, decision, response, codex, -2 files) | VERIFIED | Required sections present |
| `include/numerixx/roots.hpp`, `tests/test_roots_protocol.cpp` | VERIFIED | Comments only in the header; the new pin compiles and holds (74/74) |

### Key Link Verification

| From | To | Status | Details |
|---|---|---|---|
| handle-failures.md | roots_handle_failures.cpp (`return 13;`) | WIRED | The page's `best` sentence (line 9-13) and the check |
| PHASE10_PLAN.md | count_words.py | WIRED | "Stage 4: the edit" holds the counter's numbers |
| P10-decision.md | P10-docs-reviewer.md | WIRED | Every id decided |
| P10-docs-reviewer.md | tests/test_roots_protocol.cpp | WIRED | "## The claims of Phase 10.1" |
| P10-response.md | P10-decision.md | WIRED | "## For the user", rows |
| P10-decision.md | P10-response.md | WIRED | "## Second round" in both |
| P10-codex.md | P10-response.md | WIRED | "## Codex", "Adopted (8ec4801)" |
| PHASE10_PLAN.md | check-toolchains.sh | WIRED (in substance) | The tool's literal pattern "clang-cl-lint: pass" is not in the box: the box gives the ten results in one sentence ("gcc, clang, emscripten, cl, clang-cl pass (74/74 each) and gcc-lint, ..., clang-cl-lint pass") with both commits; the ten lines are quoted verbatim in 10-04-SUMMARY.md, and the logs confirm them. Info only |

### Data-Flow Trace (Level 4)

Not applicable in the usual sense. The chapter's numbers flow from the example programs: each roots page includes
code only from `docs/sphinx/examples/roots_*.cpp` (10 programs by `literalinclude`, plus the figures' programs), and
all 13 roots example programs run as tests and pass.

### Behavioral Spot-Checks

| Behavior | Command | Result | Status |
|---|---|---|---|
| Suite with GCC, the 13 roots examples | `sh .planning/scripts/test.sh` | 100% tests passed out of 74 | PASS |
| Site builds with no warning | `cmake --build --preset gcc --target numerixx_docs` (Sphinx -E -W) | exit 0, build succeeded | PASS |
| PDF builds | `cmake --build --preset gcc --target numerixx_docs_pdf` | exit 0, 143 pages, no undefined reference in the final pass | PASS |
| Static analysis on the primary toolchain | `msvc.bat clang-cl lint lint_full` | exit 0, no finding | PASS |
| Budgets | `python docs/sphinx/count_words.py docs/sphinx/roots` | all within | PASS |
| CI of the last push | `gh run view 50286435197` | success, head df24f79 = origin/dev | PASS |

### Probe Execution

No probe declared; the project has no `scripts/*/tests/probe-*.sh`. The reviewers' probe programs live in the
scratchpad by design. SKIPPED.

### Requirements Coverage

| Requirement | Source Plan | Description | Status | Evidence |
|---|---|---|---|---|
| DOC-01 | 10-01 to 10-04 | A reader learns `nxx::roots` from its manual chapter alone: every page does its job within its budget, every number on a page comes from a program run as a test, and the chapter passed its review round | SATISFIED | Budgets (criterion 1); the pages' code from the example programs, all run as tests; docs-reader did the five tasks from the pages alone (P10-reader.md); review round and revision (criterion 2) |

No orphaned requirement: REQUIREMENTS.md maps only DOC-01 to Phase 10. REQUIREMENTS.md still shows DOC-01 as "[ ]" and
"In progress"; updating it is the phase completion's step, not a gap.

### Anti-Patterns Found

None. No TBD, FIXME, XXX, TODO, HACK or PLACEHOLDER in any file the phase changed (outside `.planning/`).

### Prohibitions (all judgment-tier, non-authoritative verdict)

| Plan | Prohibition | Verifier's finding |
|---|---|---|
| 01 | Editor no program, author no page | Not visible in git (one author); human item 2 |
| 01 | No include/, tests/, quadrature change | Holds: `git diff 2464d4e 2836820` on those paths empty |
| 01 | Counts only from count_words.py | Holds as far as visible: the plan's counts match the tool's output |
| 01-04 | Nothing pushed without approval; no role agent commits | No forced push; approvals and committers are records; human item 2 |
| 02 | Nothing outside reviews/ changed | Holds (git, above) |
| 02 | Reports saved whole | Not checkable; headers say "Saved by the main session as the agent returned it" |
| 03 | Author did only what the letter decided | Holds as far as visible: reference.md and basics.md changes trace to letter items |
| 03 | include/ only approved comments | Holds: comments only |
| 03 | No number without an assertion | Spot-checked: the Codex fixes 3 and 4 each have a check (27, 18) |
| 04 | include/ unchanged | Holds: `git diff db573d3 HEAD -- include` empty |
| 04 | Codex read-only | Recorded in P10-codex.md:3-4 |
| 04 | Each Codex finding reproduced first | P10-codex.md "## Reproductions (main session)" |
| 04 | Main session does not change CLAUDE.md | **Flagged:** 23d5f0e changes CLAUDE.md (roots row to "done"); the SUMMARY says the user asked. Human item 1 |

### Human Verification Required

#### 1. The CLAUDE.md change in Plan 04

**Test:** Confirm that you asked for the roots row of `CLAUDE.md` to become "done" (commit 23d5f0e).
**Expected:** Yes; then the plan's prohibition on changing CLAUDE.md was not broken in spirit.
**Why human:** Only the record says it was your request.

#### 2. The process facts of the four stages

**Test:** Confirm the inline runs with the role agents kept apart, your approvals at each checkpoint, Codex in its
read-only sandbox, and that no role agent committed.
**Expected:** Each matches what you remember; what git can show holds (above).
**Why human:** Process-only truths and judgment-tier prohibitions; under D-10 your checkpoints are the acceptance.

### Gaps Summary

No gap. Every roadmap criterion and every checkable plan truth holds in the repository, and the verifier re-ran the
gates itself: the GCC suite (74/74), the site and the PDF (no warning, 143 pages), clang-cl's full static analysis (no
finding), the word counts (every page within its budget) and CI's record of the last push (success, df24f79 =
origin/dev). Two items need the user only because they are about what happened in the session, not about the code.
One small note: the Release box gives the ten toolchain lines in one sentence rather than quoting them; the verbatim
lines are in 10-04-SUMMARY.md and the build logs.

---

_Verified: 2026-12-18T11:45:00Z_
_Verifier: Claude (gsd-verifier)_
