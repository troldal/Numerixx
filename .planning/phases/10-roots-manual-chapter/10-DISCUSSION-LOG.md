# Phase 10: The roots chapter of the manual - Discussion Log

> **Audit trail only.** Do not use as input to planning, research, or execution agents.
> Decisions are captured in CONTEXT.md - this log preserves the alternatives considered.

**Date:** 2026-12-18
**Phase:** 10-roots-manual-chapter
**Areas discussed:** 10.1's changes in the plan, 10.1's sentences elsewhere, GSD gates and models, Budget total

The existing CONTEXT.md (2026-12-12) was updated, not replaced (the user's choice: "Update it"). The research
capability's step was skipped: the phase edits documentation to an approved plan and adds no algorithm or bound.

---

## 10.1's changes in the plan

| Option | Description | Selected |
|--------|-------------|----------|
| Short amendment | The editor adds "After Phase 10.1" to the plan at stage 4; approved with the edit | x |
| Mini stage 1 | Amendment, critic review, approval before the edit | |
| No amendment | Treated as ordinary text in the edit | |

| Option | Description | Selected |
|--------|-------------|----------|
| Assert, not shown | roots_handle_failures.cpp checks a bracketed failure's best; no new block | x |
| Show it on the page | A new block and output using best as a fallback (about 40-60 words) | |
| Link only | Link to the reference; no program asserts it | |

| Option | Description | Selected |
|--------|-------------|----------|
| Reviewer vs tests | docs-reviewer checks invalid_argument for a start and the invalid_step rule against roots.hpp and the tests | x |
| Assert in programs | Unshown checks in roots_handle_failures.cpp and roots_method_of_your_own.cpp | |

| Option | Description | Selected |
|--------|-------------|----------|
| Extend task 4 | The reader also says what the failure holds and why best is empty | x |
| New task | A sixth task on a bracketed failure's best | |
| No change | The five tasks as approved | |

**User's choice:** the recommended option each time.

---

## 10.1's sentences elsewhere

| Option | Description | Selected |
|--------|-------------|----------|
| roots + basics + deriv | Stages 4 and 5 also read 10.1's diff on basics.md and the deriv pages; quadrature to Phase 11 | x |
| roots + basics only | deriv's sentences wait for a separate pass | |
| roots only | basics.md and deriv to a later pass | |

| Option | Description | Selected |
|--------|-------------|----------|
| Changed lines only | Edit and review only 10.1's sentences on basics.md; no budget now | x |
| Set a budget now | The editor proposes a budget for basics.md and cuts to it | |

**User's choice:** the recommended option each time.
**Notes:** the question said six deriv pages; the diff 41db947..HEAD touches five.

---

## GSD gates and models

| Option | Description | Selected |
|--------|-------------|----------|
| Main session inline | The main session spawns the docs agents and stops at each checkpoint | x |
| gsd-executor | The executor does each role's work itself | |
| No GSD plans | Stages run as before GSD | |

| Option | Description | Selected |
|--------|-------------|----------|
| Checker + verifier | gsd-plan-checker on the plans, gsd-verifier at the end; no code review, no UAT | x |
| All GSD gates | Also gsd-code-review and /gsd-verify-work | |
| None | Only the manual's review round, Codex and the checkpoints | |

| Option | Description | Selected |
|--------|-------------|----------|
| Fable, resumed | docs-editor on Fable, resumed with SendMessage; about 2-4 runs | x |
| Opus | docs-editor on Opus this phase | |
| Fable for letter only | Opus for the edit, Fable for the decision letter | |

**User's choice:** the recommended option each time.

---

## Budget total

| Option | Description | Selected |
|--------|-------------|----------|
| Allowance for 10.1 | Raise handle-failures.md and index.md by the words 10.1 and b30f213 added; total about 5,515 | x |
| Hold 5,440 | Cut the added words elsewhere on the same pages | |
| Editor decides | No total set in advance | |

**User's choice:** Allowance for 10.1.

---

## Claude's Discretion

- Which reviewers read the extra deriv and basics.md sentences.
- Which bracketed failure the new check of best uses, and when in stage 4 the author adds it.

## Deferred Ideas

- A budget for basics.md, in a later pass over the shared pages.
- The quadrature pages' sentences changed by Phase 10.1: Phase 11.
