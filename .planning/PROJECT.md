# Numerixx

## What This Is

Numerixx 2 is a header-only C++23 numerical library (MIT) for programs that need numerical algorithms on built-in or
user-defined real types (`float` to Boost.Multiprecision). It is inspired by the composability of GSL: small
algorithms and building blocks that combine, as in the STL. Each module is one namespace and one header
(`nxx::deriv`, `nxx::roots`, `nxx::quadrature`), with a user manual (Sphinx, site and PDF) and a book.

## Core Value

Correct numerical results with honest error estimates, on any real type, from algorithms traced to published
mathematics.

## Requirements

### Validated

- `nxx::deriv`: derivatives of a scalar function, orders 1 to 4, stencils, Ridders' extrapolation, one-sided forms
  (pre-GSD Milestone 1)
- `nxx::roots`: bracketing and open methods, derivatives, search for a bracket, the open method protocol
  (pre-GSD Milestone 2, Phases 1 to 7)
- `nxx::quadrature`: Gauss-Kronrod, tanh-sinh, infinite intervals, the open method protocol (pre-GSD Milestone 4)
- The manual's infrastructure and the deriv chapter (pre-GSD Milestone 3, Phases 1 to 9); the deriv book
- The API of deriv, roots and quadrature conforms to the C++ design guide: `deriv`'s step in an options aggregate,
  `not_converged` for Ridders' untrusted estimate, `[[nodiscard]]` with reasons, `invalid_argument` in all three
  modules, the axioms of `nxx::real` documented with checked citations (Phase 10.1, `docs/PHASE10.1_API.md`)
- The manual's roots chapter, rewritten to the theory cap and the budgets through the manual's workflow, released
  with the Codex review's seven findings adopted (DOC-01, Phase 10, `docs/sphinx/PHASE10_PLAN.md`)

### Active

See `.planning/REQUIREMENTS.md` (milestone v2.0).

### Out of Scope

- Linear algebra as a library: dense kernels stay internal (see `.planning/milestones/pre-gsd-plan.md`)
- Code from GSL or other GPL, LGPL or AGPL sources, Numerical Recipes listings, or unlicensed code: licensing
- Exceptions: nothing throws; run-time failures return `std::expected`
- Threads, stack traces and other platform facilities: everything must build with Emscripten

## Context

- The binding rules (build, toolchains, naming, user types, errors, tests, licensing, workflow) are in `CLAUDE.md`.
- The decisions in force for every module are in `docs/design.md`; each module's in `docs/<module>/design.md`, with
  its primary sources. Each code phase's API is specified in `docs/<module>/PHASE<n>_API.md` before it is written.
- The manual's rules, roles and process: `docs/sphinx/CLAUDE.md`; its phase plans `docs/sphinx/PHASE<n>_PLAN.md`
  and reviews `docs/sphinx/reviews/`. The book: `docs/deriv-book/CLAUDE.md`.
- The plan before GSD (Milestones 1 to 5, the evidence of each phase): `.planning/milestones/pre-gsd-plan.md`.
- Research: the mathematics is researched in the Zotero library first (Zotero and ZotSeek, by `zotero-researcher`),
  then in the published literature and on the web; briefs in `.planning/research/` (git-ignored, they quote
  sources). A published work backs every algorithm, bound, tolerance and default; what is kept goes into the module's
  `design.md` with its citation and into `docs/references.bib`.

## Constraints

- **Toolchains**: clang-cl + MSVC STL (primary), MSVC `cl`, GCC, Clang, Emscripten; all five pass before a push
- **Language**: C++23, header-only; the library itself depends at most on small header-only utility libraries (D10)
- **Licensing**: code only from Numerixx 1.x and Boost.Math (BSL-1.0, notice kept); algorithms from papers and books
- **Types**: algorithms take any `nxx::real`; only `+ - * /`, comparisons and `nxx::math` helpers
- **Process**: one small step at a time, the user decides the next; the API of a code phase is approved before it is
  written; GSD commits locally on `dev`, a push needs the user's approval and all five toolchains

## Key Decisions

Decisions from 2026-12-12 on are in `.planning/decisions/`, by date. Earlier ones are in `docs/design.md`, the
modules' `design.md` files and the pre-GSD plan, each with its date.

| Decision | Rationale | Outcome |
|----------|-----------|---------|
| Run the project on GSD (D1) | A code project; context and state kept between sessions | Pending: pilot on the next code phase |
| Mathematics researched Zotero-first (D6, D7) | Implementation traced to published works | First use in Phase 10.1: the source check found four gaps in the axioms' citations, fixed by Plan 10.1-10 |
| No versioned inline namespace for Numerixx 2 (D11) | 1.x and 2 are never used in one program; the full compatibility policy is Phase 13's | Stated in `docs/design.md` and README (Phase 10.1) |

---
*Last updated: 2026-12-18 after Phase 10*
