# Roadmap: Numerixx

## Overview

Numerixx 2 grows one module at a time, each with its chapter in the user manual and, over time, its part in the
book *Numerical Methods with Numerixx*. Milestones are releases. Phase numbers run on across milestones; they start
at 10, so that the manual's Phase 10 keeps the number its commits and review files carry.

## Milestones

- **Before GSD**: Milestones 1 to 5 of the old plan (deriv, roots, the manual's Phases 1 to 9, quadrature, the book's
  plan), archived with their evidence in `.planning/milestones/pre-gsd-plan.md`
- **v2.0 First release of Numerixx 2** - Phases 10-13 (in progress)
- **Later releases**: the modules of the proposal of 2026-10-29 (`nxx::optimize`, `nxx::interpolate`, `nxx::lsq`,
  `nxx::multiroots`, `nxx::poly`, the book's parts), each a milestone when the user starts it:
  `.planning/milestones/module-proposal-2026-10-29.md`

## Phases

<details>
<summary>Before GSD (shipped to dev, 2026-10-20 to 2026-12-12)</summary>

- `nxx::deriv` (Milestone 1, Phases 1-5), `nxx::roots` (Milestone 2, Phases 1-7), the manual (Milestone 3,
  Phases 1-9), `nxx::quadrature` (Milestone 4, Phases 1-5), the book's first plan (Milestone 5): see
  `.planning/milestones/pre-gsd-plan.md`.

</details>

### v2.0 First release of Numerixx 2 (In Progress)

**Milestone Goal:** deriv, roots and quadrature released with their manual chapters, the API reference and the book's
first part; the scope of the release itself is decided in Phase 13.

- [x] **Phase 10: The roots chapter of the manual** - rewritten through the manual's workflow (stage 4 of 7 next) (completed 2026-12-18)
- [x] **Phase 10.1: API conformance with the C++ design guide** - the breaking API changes, every module at once (completed 2026-12-17)
- [ ] **Phase 10.2: deriv internals in the design guide's form** - `detail` only, checked bit for bit
- [ ] **Phase 11: The quadrature chapter of the manual** - the same workflow
- [ ] **Phase 12: From the deriv book to the general book** - *Numerical Methods with Numerixx*, deriv as its part
- [ ] **Phase 13: Release 2.0** - hosting, versioning, the release itself (scope to be decided by the user)

## Phase Details

### Phase 10: The roots chapter of the manual
**Goal**: The `nxx::roots` chapter rewritten to the theory cap and the budgets, through the manual's workflow
(`docs/sphinx/CLAUDE.md`), to the approved plan `docs/sphinx/PHASE10_PLAN.md`
**Depends on**: Nothing (in progress before GSD; stages 1 to 3 done: 41db947)
**Requirements**: DOC-01
**Success Criteria** (what must be TRUE):
  1. Every page within its budget or with the editor's reason in the plan; `numerixx_docs` builds with no warning
  2. Review round, decision letter and revision done (`docs/sphinx/reviews/P10-*.md`)
  3. All five toolchains, the site and the PDF, CI; the Codex review and its adopted findings
**Plans:** 4/4 plans complete, the manual's stages 4 to 7, each ending at a checkpoint with the user

Plans:
**Wave 1**
- [x] 10-01-PLAN.md: stage 4, the edit: the plan's amendment for Phase 10.1, the check of a filled `best`, the pages to their budgets

**Wave 2** *(blocked on Wave 1 completion)*
- [x] 10-02-PLAN.md: stage 5, the review round by four reviewers and the editor's decision letter

**Wave 3** *(blocked on Wave 2 completion)*
- [x] 10-03-PLAN.md: stage 6, the author's revision and the second, targeted round

**Wave 4** *(blocked on Wave 3 completion)*
- [x] 10-04-PLAN.md: stage 7, the release: five toolchains, site and PDF, push, CI, the Codex review

### Phase 10.1: API conformance with the C++ design guide (INSERTED)
**Goal**: The public API of deriv, roots and quadrature meets the C++ design guide where the review of `deriv.hpp`
found it does not (`.planning/reports/DERIV-DESIGN-GUIDE-REVIEW.md`, findings 1-4, 13 and 15), before the manual
and the book document it: `deriv`'s step in an options aggregate (F7, F8, F9), a stop reason for Ridders' untrusted
estimate (A8, E4), `[[nodiscard]]` with reason strings on every function returning `expected` (B11), `requires` in
`math::root_epsilon` (D11), the axioms `nxx::real` relies on documented beside it (C3), and a bad argument reported
as its own `error` entry in all three modules (backlog, Errors)
**Depends on**: Phase 10
**Requirements**: TBD (at discuss)
**Success Criteria** (what must be TRUE):
  1. `docs/PHASE10.1_API.md` (one document across the modules, Q1) reviewed by `numerics-reviewer`,
     `simplicity-critic` and `usage-sketcher` and approved by the user before any code
  2. The versioning decision taken and recorded: a versioned inline namespace, or a stated rule that 1.x and 2 never
     meet in one program (F13, F16; `v1.1.0-legacy` also defines `nxx::deriv`)
  3. Every changed behaviour tested against independent references; the manual's and the book's examples updated
  4. All five toolchains, CI; the Codex review and its adopted findings
**Plans:** 10/10 plans complete

Plans:
**Wave 1**
- [x] 10.1-01-PLAN.md: the spike of `Options` on five toolchains, the API document (draft 1), the three reviews

**Wave 2** *(blocked on Wave 1 completion)*
- [x] 10.1-02-PLAN.md: the reviews folded in, the user's approval of the API

**Wave 3** *(blocked on Wave 2 completion)*
- [x] 10.1-03-PLAN.md: Step 1: the error rule; `invalid_argument` and nodiscard reasons in quadrature (the tracer)

**Wave 4** *(blocked on Wave 3 completion)*
- [x] 10.1-04-PLAN.md: Step 2: roots' `Failure<T>` with best, `invalid_argument`, nodiscard reasons

**Wave 5** *(blocked on Wave 4 completion)*
- [x] 10.1-05-PLAN.md: Step 3: deriv's `Failure<T>`, `not_converged` for Ridders, `invalid_argument`

**Wave 6** *(blocked on Wave 5 completion)*
- [x] 10.1-06-PLAN.md: Step 4: deriv's `Options<T>`, the positional step removed, `derivative_of(fn, options)`

**Wave 7** *(blocked on Wave 6 completion)*
- [x] 10.1-07-PLAN.md: Step 5: `root_epsilon`'s requires clause, the axioms beside `nxx::real`, the versioning rule

**Wave 8** *(blocked on Wave 7 completion)*
- [x] 10.1-08-PLAN.md: the close: five toolchains, the push, CI

**Wave 9** *(blocked on Wave 8 completion)*
- [x] 10.1-09-PLAN.md: the close: the Codex review, adopted fixes, the backlog

**Wave 10** *(gap closure, from the UAT's source check)*
- [x] 10.1-10-PLAN.md: the axioms of `nxx::real` as their sources support them: wording and citations in
      `docs/design.md`, `math.hpp`'s comment and `docs/references.bib` (G-10.1-4 to G-10.1-7)

### Phase 10.2: deriv internals in the design guide's form (INSERTED)
**Goal**: `deriv.hpp`'s `detail` code meets the guide (review findings 5-12): `detail::ridders` as an E4 loop over an
explicit tableau state with a named step and its termination comment, no parallel arrays and no unused one-sided
floors for central Ridders; returned locals not `const` (A12); designated initialisers (A5); run-time `assert`s on
`detail` preconditions (B9); the raw loops and hand-written error propagation (E1, B12); `test_callables.cpp`'s
`deriv:` cases in a file that includes only `deriv.hpp` (G8); seeded property-based tests (G7)
**Depends on**: Phase 10.1
**Requirements**: TBD (at discuss)
**Success Criteria** (what must be TRUE):
  1. No public declaration changes; every change under `include/` proposed to and approved by the user
  2. Every existing test passes unchanged, the bit-for-bit Ridders results included
  3. All five toolchains, CI; the Codex review and its adopted findings
**Plans:** 7/9 plans executed, in sequence; 01 to 06 each ended at the user's checkpoint, 07 to 09 close the UAT's gaps

Plans:
**Wave 1**
- [x] 10.2-01-PLAN.md: the proposal `docs/deriv/PHASE10.2_API.md`, its two reviews, the user's approval and answers

**Wave 2** *(blocked on Wave 1 completion)*
- [x] 10.2-02-PLAN.md: Step 1: the seeded property tests (the tracer) and the split of `test_callables.cpp`

**Wave 3** *(blocked on Wave 2 completion)*
- [x] 10.2-03-PLAN.md: Step 2: the small items in `detail`: asserts, `noexcept`, named algorithms, designated
      initialisers, monadic propagation

**Wave 4** *(blocked on Wave 3 completion)*
- [x] 10.2-04-PLAN.md: Step 3: `detail::ridders` as one loop over an explicit state, with the differential run

**Wave 5** *(blocked on Wave 4 completion)*
- [x] 10.2-05-PLAN.md: Step 4: the Ridders part of `docs/deriv/WALKTHROUGH.md`, with its review

**Wave 6** *(blocked on Wave 5 completion)*
- [x] 10.2-06-PLAN.md: the close: five toolchains, the push, CI, the Codex review, adopted fixes, the backlog

**Wave 7** *(gap closure, from the UAT's code review)*
- [x] 10.2-07-PLAN.md: the property tests' four fixes: a result that is not finite fails the symmetry and linearity
      checks, the pole distance from `default_step`, exact counts of checks, an unused include (G-10.2-7, G-10.2-9
      to G-10.2-11)

**Wave 8** *(gap closure, from the UAT's code review and source check; blocked on Wave 7 completion)*
- [ ] 10.2-08-PLAN.md: `end_tableau`'s reference scope, and the citations and claims of `deriv.hpp`'s Ridders
      comments, `docs/deriv/design.md` and the walkthrough (G-10.2-3 to G-10.2-6, G-10.2-8)

**Wave 9** *(gap closure; blocked on Wave 8 completion)*
- [ ] 10.2-09-PLAN.md: the close of the fixes: five toolchains, the push, CI, and the Codex review of the fixes
      (or the user's recorded decision to leave it out)

### Phase 11: The quadrature chapter of the manual
**Goal**: The `nxx::quadrature` chapter through the same workflow
**Depends on**: Phase 10, and 10.1 (the chapter documents the final API)
**Requirements**: DOC-02
**Success Criteria** (what must be TRUE):
  1. Plan approved after the critic's review; evidence, draft, edit, review and revision done
  2. All five toolchains, the site and the PDF, CI; the Codex review and its adopted findings
**Plans**: TBD

### Phase 12: From the deriv book to the general book
**Goal**: The deriv book becomes *Numerical Methods with Numerixx*, with deriv as its first part and no API reference
left in it (the scope of the old Milestone 5, Phase 1, in the archived plan)
**Depends on**: Phase 10, and 10.1 (the book's examples use the final API)
**Requirements**: BOOK-01
**Success Criteria** (what must be TRUE):
  1. Plan approved (title, names, structure, the book's rules for several modules, the API material taken out)
  2. `numerixx_book` builds with no warning and the book's examples pass on all five toolchains
**Plans**: TBD

### Phase 13: Release 2.0
**Goal**: Numerixx 2.0 released; the open decisions of the manual settled
**Depends on**: Phases 10, 10.1, 10.2, 11, 12
**Requirements**: REL-01
**Success Criteria** (what must be TRUE):
  1. The user has decided hosting (GitHub Pages from CI, or Read the Docs) and versioning, with `linkcheck` and the
     install section of getting-started. The versioning decision includes the full compatibility policy: what is
     public, what may change in a minor version, and the accuracy contracts (deferred from Phase 10.1, D-16)
  2. The release scope is decided and met; the pull request to `master` is opened when the user asks
**Plans**: TBD

## Progress

| Phase | Milestone | Plans Complete | Status | Completed |
|-------|-----------|----------------|--------|-----------|
| 10. The roots chapter of the manual | v2.0 | 4/4 | Complete    | 2026-12-18 |
| 10.1. API conformance with the C++ design guide | v2.0 | 10/10 | Complete    | 2026-12-17 |
| 10.2. deriv internals in the design guide's form | v2.0 | 7/9 | In Progress | - |
| 11. The quadrature chapter of the manual | v2.0 | 0/0 | Not started | - |
| 12. From the deriv book to the general book | v2.0 | 0/0 | Not started | - |
| 13. Release 2.0 | v2.0 | 0/0 | Not started | - |

## Backlog

The deferred features of the old plan, each with the trigger that brings it back. A feature leaves the backlog as a
phase when the user chooses it.


### Documentation

- The same purpose-first Doxygen pass for `roots.hpp`, `deriv.hpp` and `math.hpp`, if the user wants it after
  `quadrature.hpp`'s.
- In the quadrature chapter: combinators over methods (a substitution as a method), until a reader asks.
- The reference in print (Milestone 3 Phase 6's read of the PDF, items 6 and 7): `@code` examples in the headers that
  lose their indentation (on the site too); header comments that cite internal files (`PHASE4_API.md`,
  `docs/<module>/design.md`, `costs.py`); ASCII math and curly-quoted code in reference prose; `@tparam` on a concept
  rendered as "tparam T"; declarations split from their template line at page breaks, near-empty pages, and the
  hyphenated headers of the roots costs table. Changes to `include/` need the user's approval.
- The deriv book after Phase 10.1's Step 3 (2026-12-17): chapter 3 says `error::non_finite` where its listing now
  prints `invalid_argument`, and how the data generator counts `not_converged` is undecided. With Phase 12; the
  book's PDF is not rebuilt before (`.planning/phases/10.1-api-conformance-with-the-c-design-guide/deferred-items.md`,
  item 5).

### Derivatives (`nxx::deriv`)

- Gradients and Jacobians, until a module needs them.
- For `derivative_of` (`docs/roots/PHASE3_API.md`): a second call operator that takes fn(x) from the caller, so that
  Halley's numerical f'' need not evaluate it again. It breaks no caller later, since the callable's type is
  unspecified.
- `derivative_of<M, N, T>`, the factory with T named (2026-12-16, from Phase 10.1's API, Q2 in
  `docs/PHASE10.1_API.md`): it would take a braced multiprecision step, which `derivative_of(fn, {.step = h})`
  stores as long double. Until a caller needs a stored step that long double does not hold.
- A directional check of the step (2026-12-17, from the code review of Phase 10.1, WR-01): `x + hi h <= max` and
  `x + lo h >= -max` with the rule's nodes lo and hi, and `q h <= max / 2` for the divisor, in place of `fits`'s
  symmetric `|x| <= max - q h`. The one-sided methods would then work at the far end of their own direction
  (`ForwardRidders` at -max, `BackwardRidders` at max), which no step allows now. Until a caller needs them there.

Customization (reviewed 2026-10-25 with a usage sketch and a simplicity review; every item can be added without
breaking the API, so none needs a hook now). For `nxx::quadrature` the open method protocol is Phase 3a
(`docs/quadrature/PHASE3A_API.md`, approved 2026-11-02); the same for deriv and roots follows it
(`docs/open-closed/ANALYSIS.md`, section 10):
- An open method protocol, so that a user's method works in `derivative<M>`: method objects with a const member
  template, which also carry parameters. Until a library algorithm is generic in the method (gradients, Jacobians,
  `derivatives<M, N>`) and a user needs a method of their own in it. A spike compiled it in constant expressions on
  GCC, Clang and MSVC. Reconsidered after roots' Phase 7 (2026-11-09) and kept deferred: unlike `solve` and
  `integrate`, `derivative<M>` owns no loop, stop test or bound to give a user's method, and roots already takes any
  derivative callable. The trigger is the first gradient or Jacobian routine, whichever module it lands in (the
  nonlinear least squares in scope): design `derivative_method` (`docs/open-closed/ANALYSIS.md` 6.5) against it then,
  so that it takes the library's stencils and Ridders, a complex step, or an adaptor around a user's automatic
  differentiation. The internal half of 6.5 (stencils by nodes, one table builder, the `Central<2>` fast paths
  tested on the table's nodes) changes no API, but on its own it adds structure without simplifying: three node
  functions and one builder for three table functions, and a node comparison for an obvious identity test. Inserted
  as Phase 10.1 and removed the same day (2026-12-12); it comes back with the first stencil whose nodes no family
  gives (`Stencil<-1, 0, 1, 2>` below) or with `derivative_method`, whichever comes first.
- fn's noise level (fn accurate to eta rather than eps), attached to fn, e.g. `with_noise(fn, 1e-10)`, for every
  method: Ridders' floor and the stencils' default step. The only item with a numerical case: at relative noise 1e-8
  Ridders' estimate covered the error in 90.7% of the book's cases, against 100% on clean fn, and a caller cannot fix
  that from outside. Until a caller needs a reliable estimate on noisy fn; a prototype study first (coverage, and the
  untrusted test that a larger floor weakens, on the pole set).
- Ridders' cost and tolerance (an evaluation cap, an early stop at a tolerance), returning the best estimate so far
  rather than an error. Until a measured need that a passed step cannot meet.
- Further members of `nxx::deriv::Options` (2026-12-16, from Phase 10.1's API, D-10): the two items above, fn's
  noise level and Ridders' cap, may come as members of the options beside `step`. The name leaves room, and filling
  the options by name keeps an addition from breaking a caller. With whichever of the two comes first.
- Stencils from arbitrary nodes (`Stencil<-1, 0, 1, 2>`), from the existing generator. Until a node set no built-in
  family gives; the accuracy order of symmetric sets is not nodes - N, which the default step must account for.
- Not planned: a scale parameter (pass `default_step<M, N>(x) / max(|x|, 1) * w` for fn's scale w), exposing
  Ridders' tuned constants, observers (wrap fn), non-uniform points (run-time weights).

Complex numbers (2026-10-25; `docs/deriv/DERIV_TECHNIQUES.md` 2.5 and 2.7):
- A complex value for a real argument (f: R -> C): the same algorithms, with a value type separate from the argument
  type, the modulus in the floors and estimates, and overflow guards per component. Until a caller differentiates a
  complex-valued fn.
- A complex argument for an analytic fn: the same stencils and Ridders along a real step, and the Cauchy contour
  method, which gives every order to near machine precision from one set of samples. Needs a generic fn and a complex
  type; until a module needs derivatives of analytic functions (a root finder for analytic, non-polynomial fn, or
  Taylor coefficients).
- Non-analytic fn of a complex argument (Wirtinger derivatives, the 2x2 real Jacobian): with gradients and Jacobians.
- The complex step (one evaluation, about eps for f'): needs fn written for complex arguments; Boost.Math has
  `complex_step_derivative`. With the contour method, if ever.
- Polynomials (planned) get exact derivatives from Horner's scheme and synthetic division, not from `nxx::deriv`. Their
  complex type (a concept for real and multiprecision types, with `abs` and `isfinite`) is the foundation the items
  above would reuse.

### Errors (every module)

- quadrature: a filter on the reason a method or rule of one's own returns (2026-12-16, from Phase 10.1's API, Q8
  in `docs/PHASE10.1_API.md`). `integrate` passes such a reason through unchanged, so a method of one's own can
  return `invalid_argument` after fn was called, and "`invalid_argument`: fn was not called" holds for the library's
  own methods only; roots has the filter (`invalid_step`). The filter: `invalid_argument` allowed from `start` only;
  from `advance`, `settle` or `apply` turned into `non_finite` with `best` empty. A change of behaviour for methods
  of one's own. Until a caller is misled by such a reason, or with the next phase that changes quadrature's method
  protocol.

### Design-guide conformance (2026-12-13)

Promoted on 2026-12-13: the public API, the axioms of `nxx::real` (C3) and the versioning decision to Phase 10.1,
which delivered them (2026-12-17, `docs/PHASE10.1_API.md`), so their entries left this list; the internals and the
tests to Phase 10.2, which delivered them (2026-12-18, `docs/deriv/PHASE10.2_API.md`: `deriv`'s internals, findings
5 to 10, in Steps 2 and 3; the property tests and the split of the test files, findings 11 and 12, in Step 1), so
their entries left this list too. The public documentation's thread safety and version added (G9) stay here with the
Doxygen pass. From the review of `deriv.hpp` against the user's C++ design guide
(`.planning/reports/DERIV-DESIGN-GUIDE-REVIEW.md`, numbered findings; rules cited by number):
- Documentation (finding 14): thread safety and the version added in the public documentation (G9, with the Doxygen
  pass under Documentation).
- A check that every public declaration returning `std::expected` carries a nodiscard reason, for example in
  `cmake/lint.py` (2026-12-16, from Phase 10.1's API, Q9): each step of that phase counted the reasons in its header
  by grep, and nothing keeps a later declaration from a bare `[[nodiscard]]`. Until a declaration is found without
  its reason, or with the next change of `cmake/lint.py`.
- Tests of the axioms of `nxx::real` for the multiprecision types (2026-12-16, from Phase 10.1's API, Q10 and N6):
  the axioms are documented beside the concept and not tested. With references in the same radix,
  `cpp_dec_float_100` for the decimal type and `cpp_bin_float_50` for the built-in types, and operands away from
  min(). Until a user's type is suspected of breaking one, or with the next phase that adds a multiprecision type
  to the tests.
- `roots` reference pages (2026-12-14, from the Doxygen pass): `AndersonBjorck`, `RegulaFalsi`, `Illinois`, `Newton`
  and `Halley` show no `start` or `advance`, since those members come from `detail` base classes that the public
  documentation excludes. Fixing it changes code: members declared in the public types, or the protocol documented
  once where the method concepts are. Until the user chooses it, or with Phase 10.1.
- From the same pass (2026-12-14): `quadrature`'s TanhSinh reads `numeric_limits<T>::min()` and `min_exponent`,
  which `nxx::real` does not require, so a type with exactly the concept's members fails inside the method (a hard
  error, not a failed constraint): require them in `real`, or stop reading them (with Phase 10.1's axioms of `real`,
  C3). The iterative quadrature methods' public members name `detail::*State<T>` types, and `Observer::callable` is
  a public member of type `detail::kept<O>`, so the reference shows types it does not document. TanhSinh's comment
  runs to about 70 lines because one type holds three maps. Until the user chooses them, or with Phase 10.1.
- From the static-analysis cleanup (2026-12-14): 16 functions and lambdas exceeded clang-tidy's cognitive
  complexity of 25 and carried a `NOLINT(readability-function-cognitive-complexity)`. One is gone:
  `ridders`, whose suppression went in Phase 10.2 (Step 3, a state and one action). 15 remain: `deriv`'s
  `stencil_derivative`, which keeps its suppression with its reason (one `if constexpr` branch per kind of rule;
  splitting it gives functions with one caller each); `roots`' `distance_bound`, `newton_quadratic`, `run` and
  `outward`; `quadrature`'s tanh-sinh and exp-sinh start, advance and report functions with their level lambdas
  (`exp_sinh_start` scores 104). Split each into named steps (E4), checked against the bit-for-bit tests, and drop
  its suppression. Until the user chooses it, or with the next phase that touches the function.
- From Phase 10.2's Deferred (2026-12-19, `docs/deriv/PHASE10.2_API.md`; line numbers of `deriv.hpp` at 4a12dc0):
  `make_table`'s loops for `Forward<P>` and `Backward<P>` as `std::iota` (697-739), not in the review;
  `check_step`'s loop as `std::ranges::adjacent_find` over `std::views::iota` (9e), by Q5's answer; and one named
  function for a rule's points in place of the three lambdas that form them (1359, 1601, and 9d's in
  `stencil_derivative`'s `else` branch; S5). Until the user wants them, or with the next phase that touches the
  function.

### Walkthroughs

- `docs/roots/WALKTHROUGH.md` describes `roots.hpp` before Phase 7's method protocol: refresh it, when the user wants
  to read the current header (2026-12-12).

### Build and tests

- Clang 23 (23.1.4, WSL, 2026-11-03) fails `test_quadrature_tanh_sinh.cpp`: `ts_reciprocal_result`, 1/x on [0, 1] run
  to the cap in constant evaluation, exceeds the default constexpr step limit ("hit maximum step limit" in
  `nodes.each`, `quadrature.hpp`), where CI's Clang 22 passes. Before CI moves to Clang 23: the test's budget or the
  library's step count.
- With Clang, a class-type real (the tests' `Wrapped` and `Capped`) makes TanhSinh build its levels in constant
  evaluation during code generation: 31 s and 68 s of a test file's compile, where `double` costs under a second
  (`-ftime-trace`, 2026-11-03). A user with a type of their own pays it in every file that integrates with it. A
  question for `include/`, with the user's approval. Suspected cause (2026-12-13, from reading the code, not yet
  measured): `detail::cached()` initialises `static auto const rule = generate();` with a constexpr generator, and
  for a literal class type Clang first tries constant initialisation, evaluating the whole generator before it finds
  that the `std::vector` columns cannot outlive constant evaluation, then falls back to run time. A minimal
  reproduction first; the fix would keep the cache and make its initialiser impossible to try at compile time (a
  call through a function that is not constexpr). The C++ design guide's decision 6 rules this kind of accidental
  evaluation out.
- A "margin build" (2026-12-13, the C++ design guide's decision 6, recommended): run the `static_assert` tests in CI
  at a tenth of Clang's default step limit (`-fconstexpr-steps=104857`), so that a test near the limit fails before a
  new compiler breaks it, as Clang 23 did. Until the next phase that touches the tests' build or CI.
- Under MSVC cl with `/W4`, a user's name at namespace scope draws C4459 from a local of the headers, where they
  are not included as external ones (2026-12-17, from Phase 10.1's Step 4): rename nothing, or say in the manual
  that the headers are included as system headers. Until the user chooses it
  (`.planning/phases/10.1-api-conformance-with-the-c-design-guide/deferred-items.md`, item 8).
- CI runs clang-cl only on pull requests, pushes to master and manual runs (2026-11-03): ccache cannot keep its
  dependency files (`CMakeLists.txt`), so it is the one slow job. Run it on `dev` by hand
  (`gh workflow run ci.yml --ref dev`) when a change could differ there.
