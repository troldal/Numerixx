---
name: numerixx-phase
description: How a Numerixx phase runs under GSD - the API first (docs/<module>/PHASE<n>_API.md and its three reviewers before any implementation plan), one small plan per step with the user's approval between them, tests against independent references, and a closing plan with the five-toolchain check, the push, CI and the Codex review; manual and book phases keep their own workflows. Use when discussing, planning, checking, executing or verifying a Numerixx phase.
---

# A Numerixx phase under GSD

The rules themselves are in `CLAUDE.md` (hard constraints), `docs/design.md` and the module's `docs/<module>/design.md`;
the general C++ conventions are in the user's global `CLAUDE.md`. This skill says how they map onto GSD's steps. The
research rules come from the GSD capability `numerixx-research`, inserted at each step.

## Kinds of phase

- **Code phase** (a module's API or algorithms): the plans below.
- **Manual phase** (`docs/sphinx/`) and **book phase** (`docs/deriv-book/`): the stages of `docs/sphinx/CLAUDE.md` or
  `docs/deriv-book/CLAUDE.md`, with their agents. One GSD plan per stage, each ending at a checkpoint with the user;
  never two stages in one plan.

## The plans of a code phase

1. **The API, first.** Plan 01 writes `docs/<module>/PHASE<n>_API.md`: the declarations, their behaviour and errors,
   the steps of the phase with their checkboxes, the tests with the source of each reference value, and the deferred
   features. The agents `numerics-reviewer`, `simplicity-critic` and `usage-sketcher` review it; each finding is
   adopted or answered in the document. The plan ends at a `checkpoint:human-verify`: the user approves the API. No
   other plan runs before that approval, and nothing under `include/` changes without it.
2. **One plan per step** of the API document, each small enough for the user to review: the code, its tests and its
   Doxygen comments. Each ends at a checkpoint; the user approves the step before the next plan runs.
   - Tests: `static_assert` and run-time tests for the same cases of a constexpr function; reference values from
     closed forms or independent high-precision sources, never from Numerixx; each tolerance justified in a comment
     by an error estimate. Every new algorithm is tested in `float`, `double`, `long double` and Boost.Multiprecision
     (`cpp_bin_float_50` with and without expression templates, `cpp_dec_float_50`).
   - Code comments explain purpose and why, in `detail` too: the user must be able to follow code Claude wrote.
3. **The close.** The five-toolchain check (skill `numerixx-toolchains`); the push, with the user's approval; CI;
   then the independent Codex review (`CLAUDE.md`, "Independent review"): every finding reproduced before it is acted
   on, a fix to `include/` proposed to the user first, the adopted ones recorded in `PHASE<n>_API.md`.

## Planning rules

- Each task's verification names its commands: `sh .planning/scripts/test.sh` (the GSD test gate: GCC, full suite)
  or, while iterating, `build/gcc/tests/numerixx_tests --test-case="<prefix>:*"` (the module's prefixes in
  `CLAUDE.md`).
- No dependency, abstraction, template parameter or extension point without two concrete current uses. A feature
  left out is listed in `PHASE<n>_API.md` and in the backlog of `.planning/ROADMAP.md`.
- Algorithm code takes any `nxx::real` and uses only `+ - * /`, comparisons and the `nxx::math` helpers: `T(1)`,
  never a `double` literal, never `auto` on an arithmetic expression. Numerixx throws nothing of its own and catches
  nothing: failures return `std::expected`, and exceptions from fn or T pass through. Internal calls are qualified
  (`nxx::math::...`). Everything builds with Emscripten.
- When `PHASE<n>_API.md` and the plan disagree, or a design document looks wrong, stop and ask; do not redesign.

## Verifying

- The goal is the phase's success criteria in `.planning/ROADMAP.md` and the checkboxes of `PHASE<n>_API.md`.
- A box is ticked only with evidence: the test output, the commit, the CI run id.

## Commits and pushes (D5)

GSD commits locally on `dev`; check that the branch is `dev` before committing, because other sessions share the
checkout. A push needs the user's approval and a pass of the five-toolchain check; push by refspec
(`git push origin <commit>:refs/heads/dev`) and check only that push's CI run. A pull request to `master` only when
the user asks.
