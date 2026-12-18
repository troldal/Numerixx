# Phase 10: The roots chapter of the manual - Context

**Gathered:** 2026-12-18 (updated; first written 2026-12-12)
**Status:** Ready for planning

<domain>
## Phase Boundary

The `nxx::roots` chapter of the manual (`docs/sphinx/roots/`) brought to the theory cap and the budgets through the
manual's workflow (`docs/sphinx/CLAUDE.md`), to the approved plan `docs/sphinx/PHASE10_PLAN.md`: stages 4 to 7
(edit, review, revision, release). Stages 1 to 3 are done. Added by this discussion: the manual sentences that
Phase 10.1 changed on `basics.md` and in `docs/sphinx/deriv/` are edited and reviewed with the chapter (Phase 10.1,
deferred item 4); those in `docs/sphinx/quadrature/` are not (Phase 11).

| Stage | State | Evidence |
|---|---|---|
| 1 Plan | done | cdb0b02; the critic's review `docs/sphinx/reviews/P10-plan-critic.md` |
| 2 Evidence | done | be493fc; the user saw the figures 2026-11-11 |
| 3 Draft | done | 41db947; docs clean, roots examples on five toolchains, CI run 49002394020 |
| 4 Edit | next | `docs-editor`: the plan's amendment, budgets, voice, terms, the PDF read once |
| 5 Review | - | critic, `docs-reviewer`, `numerics-reviewer`, `docs-reader`; the editor's decision letter |
| 6 Revision | - | `reviews/P10-response.md`, the second targeted round |
| 7 Release | - | five toolchains, site and PDF, CI, the Codex review |

Since stage 3, Phase 10.1 changed the roots API and pages: `Failure<T>` with `reason` and `best`, the new
`invalid_argument` entry, the rule that a method of one's own passes only `non_finite` and `not_converged` through,
and the formatter of `Failure` in the reference. b30f213 added the "assumed knowledge" sentence to each overview.
The chapter now counts 5,713 prose words against about 5,440.

</domain>

<decisions>
## Implementation Decisions

### Phase 10.1's changes in the plan
- **D-01:** The editor adds a short section "After Phase 10.1" to `docs/sphinx/PHASE10_PLAN.md` at the start of
  stage 4: what each changed page now holds (`handle-failures.md`, `tolerances.md`, `method-of-your-own.md`,
  `index.md`, `reference.md`) and the effect on the budgets (D-07). No separate critic review; the user approves it
  at stage 4's checkpoint, with the edit.
- **D-02:** A filled `best` is asserted, not shown. `roots_handle_failures.cpp` gains an unshown check of a
  bracketed failure whose `best` is filled: its point and its bound checked against an independent value, as the
  evidence rules require. `handle-failures.md` keeps its sentence and gets no new block. The program belongs to
  `docs-author`.
- **D-03:** The other claims of Phase 10.1 that no shown example makes (`invalid_argument` for a start that is not
  finite; any other reason a method of one's own returns gives `invalid_step`) are checked by `docs-reviewer`
  against `include/numerixx/roots.hpp` and `tests/test_roots_*.cpp` (ground truth 1 and 2). No program change for
  them.
- **D-04:** Reader task 4 of the plan ($\ln x = -x$ from the guess 5, recovered with `or_else`) is extended: the
  reader also says what the failure holds and why its `best` is empty (no bracket from a guess). The program or the
  reviewer confirms that it is empty.

### Phase 10.1's sentences outside the chapter
- **D-05:** Stages 4 and 5 also cover the sentences Phase 10.1 changed on `docs/sphinx/basics.md` and on the five
  deriv pages it touched (`deriv/handle-failures.md`, `step.md`, `index.md`, `derivative-of.md`, `reference.md`;
  the discussion said six, the diff has five): the diff 41db947..HEAD only, not the whole pages. This closes
  Phase 10.1's deferred item 4 except for quadrature, whose changed sentences go to Phase 11, which rewrites that
  chapter.
- **D-06:** On `basics.md` only the changed sentences are edited and reviewed (voice, terms, truth). It gets no
  budget and no cuts elsewhere in this phase.

### Budgets
- **D-07:** The amendment raises the budgets of `handle-failures.md` and `index.md` by the words Phase 10.1 and
  b30f213 added (about 50 and 25), with that as the reason. Every other page keeps its 2026-11-11 target, and any
  other overrun needs the editor's one-line reason in the plan. Target total about 5,515.

### How the stages run under GSD
- **D-08:** One GSD plan per stage, four plans: stage 4 (edit, with the amendment and D-02's check), stage 5 (the
  review round and the decision letter), stage 6 (revision and the second targeted round), stage 7 (release). Each
  ends at a checkpoint with the user; never two stages in one plan (`numerixx-phase` skill).
- **D-09:** The main session carries out each plan inline: it spawns `docs-editor`, `docs-author`, `docs-critic`,
  `docs-reviewer`, `numerics-reviewer` and `docs-reader` itself, runs the builds and checks, writes the plan's
  SUMMARY and stops at the checkpoint. Not `gsd-executor`, which cannot spawn agents; the roles stay separate as
  `docs/sphinx/CLAUDE.md` requires.
- **D-10:** GSD gates: `gsd-plan-checker` on the four plans and `gsd-verifier` against the roadmap's three success
  criteria at the end. No `gsd-code-review` (the docs reviewers and the lint targets cover the example programs) and
  no separate UAT (the user's checkpoints are the acceptance).
- **D-11:** `docs-editor` runs on Fable, as its agent definition says: one agent for stage 4, resumed with
  SendMessage for its revisions, and a fresh one for the decision letter. About two to four runs. The other roles
  keep their defined models (author, reviewer, numerics, reader on Opus; critic on Sonnet).

### Process steps carried forward
- **D-12 [informational]:** Unchanged from the approved plan and the manual's process: the pages, programs, figures
  and reader tasks of `PHASE10_PLAN.md`; Q1's heading edit on `deriv/index.md` and `quadrature/index.md` by the
  editor in stage 4; the PDF read once (`numerixx_docs_pdf`); the release on five toolchains with `lint_full` and
  `lint_cppcheck`, a push only with the user's approval, one CI run per push, and the Codex review
  (`reviews/P10-codex.md`) with each finding reproduced before it is acted on and any change to `include/` proposed
  first.

### Claude's Discretion
- Which reviewers read the extra deriv and `basics.md` sentences (D-05): `docs-reviewer` and `docs-critic` read the
  diff; `numerics-reviewer` only where a sentence makes a numerical claim; `docs-reader` keeps to the roots tasks.
- Which bracketed failure D-02's check uses (for example `fn` not finite inside the bracket), and when in stage 4
  `docs-author` adds it, provided it passes with GCC before the stage's checkpoint.

</decisions>

<canonical_refs>
## Canonical References

**Downstream agents MUST read these before planning or implementing.**

### The manual's process and plan
- `docs/sphinx/CLAUDE.md` - reader, ground truth, evidence rules, budgets and counting, language, roles, stages 1 to
  7, checks
- `docs/sphinx/PHASE10_PLAN.md` - the approved plan: pages, budgets, holds, programs, figures, reader tasks,
  decisions Q1 to Q6
- `docs/sphinx/reviews/P10-plan-critic.md` - the critic's review of the plan
- `docs/sphinx/PHASE9_PLAN.md` and `docs/sphinx/reviews/P9-*.md` - the deriv chapter's run of the same workflow, the
  model for the review round, decision letter and response; deriv's term list
- `docs/CLAUDE.md` - how a figure is made
- `docs/design.md`, Documentation - what goes in the manual and what in the book; Errors - the error rule
  (`invalid_argument` before `fn` is first called)

### Ground truth for the roots chapter
- `include/numerixx/roots.hpp` - the code and its comments (`Failure<T>`, `error`, the method protocol)
- `tests/test_roots_*.cpp` - the tests, among them `tests/test_roots_protocol.cpp`
- `docs/roots/design.md` - the module's decisions and sources, Behaviour C

### Phase 10.1's hand-over
- `.planning/phases/10.1-api-conformance-with-the-c-design-guide/deferred-items.md` - item 4 (the unreviewed
  sentences and the budgets), the files each step changed
- `docs/PHASE10.1_API.md` - the approved API of Phase 10.1, Q1 to Q13

### Tools
- `docs/sphinx/count_words.py` - the only word counter
- `.claude/skills/numerixx-phase/SKILL.md` - manual phases under GSD; `.claude/skills/numerixx-toolchains/SKILL.md` -
  the five-toolchain check

</canonical_refs>

<code_context>
## Existing Code Insights

### Reusable Assets
- `docs/sphinx/examples/roots_*.cpp` (13 programs) and `docs/sphinx/examples/printed.hpp` - the evidence; Phase 10.1
  already moved them to `Failure<T>`
- `roots_kepler.cpp:103` and `roots_tolerances.cpp:149` assert an empty `best`; the pattern for D-02's filled one
- `roots_handle_failures.cpp` - the program D-02 extends (the Newton cycle, 213 evaluations, the observer)

### Established Patterns
- An unshown check: the program asserts a claim but the page shows no block for it (as `roots_other_types.cpp`'s
  `cpp_dec_float_50` checks after the plan)
- Each example builds and runs as `numerixx_docs_example_<name>`; `numerixx_docs` fails on any Doxygen or Sphinx
  warning and on the checks of `_ext/`

### Integration Points
- `docs/sphinx/basics.md` and the deriv pages: only Phase 10.1's diff from 41db947 is in scope (D-05, D-06)

</code_context>

<specifics>
## Specific Ideas

- Current counts (2026-12-18, `count_words.py`): index 736/650, tutorial 650/620, choose-a-method 502/520,
  tolerances 560/520, find-a-bracket 370/380, restricted-domain 600/560, derivatives 466/420, other-types 300/350,
  handle-failures 574/560, method-of-your-own 688/650, costs 240/210; total 5,713. `basics.md` 1,916;
  `deriv/handle-failures.md` 496/500, `deriv/index.md` 647/700.

</specifics>

<deferred>
## Deferred Ideas

- A budget for `basics.md`, in a later pass over the shared pages (backlog).
- The quadrature pages' sentences changed by Phase 10.1: Phase 11.
- Not this phase, as decided at Phase 10.1: deferred items 6 (`docs/deriv/WALKTHROUGH.md`, `DERIV_TUTORIAL.md`), 8
  (cl's C4459 and whether the manual says to include the headers as system headers), 9 (the sentence on cl in
  derivative's Constant evaluation paragraph) and 11 (subnormal differences in the comment of `nxx::real`).

</deferred>

---

*Phase: 10-roots-manual-chapter*
*Context gathered: 2026-12-18*
