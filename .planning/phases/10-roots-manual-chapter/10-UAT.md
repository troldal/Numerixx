---
status: complete
phase: 10-roots-manual-chapter
source: [10-01-SUMMARY.md, 10-02-SUMMARY.md, 10-03-SUMMARY.md, 10-04-SUMMARY.md, 10-VERIFICATION.md]
started: 2026-12-18T11:46:22Z
updated: 2026-12-18T11:46:22.374Z
---

## Current Test

[testing complete]

## Tests

### 1. Every roots page within its budget or with the editor's reason line; numerixx_docs and numerixx_docs_pdf with no warning (10-01 D2)
expected: Voice, terms and the cuts are editorial; the user approves the edited chapter at the Plan 01 checkpoint (D-10: the checkpoints are the acceptance)
result: pass
reported: "approve" (Plan 01 checkpoint, 2026-12-18)

### 2. Every finding id of the four reports has one decision in the letter (10-02 D2)
expected: The user approves the decision letter P10-decision.md, U1-U7 as recommended
result: pass
reported: "I approve." (Plan 02 checkpoint, 2026-12-18)

### 3. Every adopted or adapted decision of the letter (67 ids) has a row in the response (10-03 D1)
expected: The user approves the revision and the second round, N2-2 included
result: pass
reported: "I approve." (Plan 03 checkpoint, 2026-12-18)

### 4. Every Codex finding reproduced before it was acted on, and each adopted fix checked (10-04 D3)
expected: The user decides each of the seven reproduced findings
result: pass
reported: "adopt-and-push: 1-7, and change the roots row to done" (Plan 04 Task 4 checkpoint, 2026-12-18)

### 5. The CLAUDE.md change (23d5f0e) was the user's request (10-VERIFICATION human item 1)
expected: The user confirms that the roots row of CLAUDE.md became "done" at their request
result: pass
reported: "I confirm." (2026-12-18)

### 6. The process ran as recorded (10-VERIFICATION human item 2)
expected: Each stage inline in the main session, which spawned the role agents; the user's approval at each checkpoint ("approve", "I approve", "I approve", "Yes, push it", "adopt-and-push: 1-7"); Codex with -s read-only; no role agent committed
result: pass
reported: "I confirm." (2026-12-18)

### 7. roots_handle_failures.cpp asserts a bracketed failure whose best is Root{0.5, 0.5}, values by hand
expected: roots_handle_failures.cpp asserts a bracketed failure whose best is Root{0.5, 0.5}, values by hand
result: pass
source: automated
coverage_id: 10-01 D1

### 8. Four reports saved whole at REVIEW_SHA, the numerics reviewer's probes P1-P3 run and recorded
expected: Four reports saved whole at REVIEW_SHA, the numerics reviewer's probes P1-P3 run and recorded
result: pass
source: automated
coverage_id: 10-02 D1

### 9. The chapter within its budgets, the suite and the site clean after the revision
expected: The chapter within its budgets, the suite and the site clean after the revision
result: pass
source: automated
coverage_id: 10-03 D2

### 10. The new Bisection pin fails with the old claim (abs_error max)
expected: The new Bisection pin fails with the old claim (abs_error max)
result: pass
source: automated
coverage_id: 10-03 D3

### 11. Five toolchains and their static analysis pass on RELEASE_SHA db573d3 and again on df24f79
expected: Five toolchains and their static analysis pass on RELEASE_SHA db573d3 and again on df24f79
result: pass
source: automated
coverage_id: 10-04 D1

### 12. CI passed on both pushed commits
expected: CI passed on both pushed commits
result: pass
source: automated
coverage_id: 10-04 D2

## Source check (verify:pre, numerixx-research)

Nothing in scope. The phase changed `docs/roots/design.md` (the saturation passage and the validation line) and header
comments in `roots.hpp`, but the changed claims cite no source: they state the library's behaviour, pinned by
`tests/test_roots_protocol.cpp` and reproduced in the reviews (P10-numerics.md N3, P10-codex.md). No page of the chapter
cites a work (no {cite} role), so no cited claim was added or changed.

## Summary

total: 12
passed: 12
issues: 0
pending: 0
skipped: 0
blocked: 0

## Gaps

[none]
