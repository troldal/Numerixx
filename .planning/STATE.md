---
gsd_state_version: "1.0"
milestone: v2.0
milestone_name: First release of Numerixx 2 (In Progress)
current_phase: "10.2"
current_phase_name: deriv internals in the design guide's form
status: verifying
stopped_at: Completed 10.2-09-PLAN.md; C3 and C4 of the second Codex review await the user's decision
last_updated: "2026-12-21T20:39:04.941Z"
last_activity: 2026-12-21
last_activity_desc: Phase 10.2 execution started
state_head: 437c300fad98c5dd6d783c6dc035f11f933b36ef
progress:
  total_phases: 6
  completed_phases: 2
  total_plans: 25
  completed_plans: 24
  percent: 33
---

# Project State

## Project Reference

See: .planning/PROJECT.md (updated 2026-12-17)

**Core value:** Correct numerical results with honest error estimates, on any real type, from algorithms traced to
published mathematics.
**Current focus:** Phase 10.2 — deriv internals in the design guide's form

## Current Position

Phase: 10.2 (deriv internals in the design guide's form) — EXECUTING
Plan: 9 of 9
Status: Phase complete — ready for verification
Last activity: 2026-12-21 — Phase 10.2 execution started

Progress: [███░░░░░░░] 33%

## Accumulated Context

### Decisions

Logged in `.planning/decisions/` by date (D-numbers); the key ones in PROJECT.md.

- 2026-12-12: D1 to D8, the move to GSD (milestones are releases, phases numbered on from 10, the old plan archived,
  the commit policy, research Zotero-first, the research capability, two project skills)
- [Phase 10.1]: One API document for the three modules, docs/PHASE10.1_API.md, pending the user's approval (Q1); the roadmap's criterion names docs/<module>/PHASE10.1_API.md
- [Phase 10.1]: The API document gives header locations at 6210a6d, the commit Plan 01 started from; the plans' pin 658b842 is stale and Plans 02 to 09 need it refreshed
- [Phase 10.1]: In float the step is written {.step = 1e-3f}: the minimal fallback for cl's C4244 inside <optional> under /W4 /WX (the spike)
- [Phase 10.1]: The API of Phase 10.1 is approved by the user (2026-12-16): docs/PHASE10.1_API.md, one document for the three modules (Q1), is the contract for Plans 03 to 09; Q1 to Q13 answered, twelve as recommended
- [Phase 10.1]: Q8, against the recommendation: quadrature's fixed rules return std::expected<T, Failure<T>>, and the concept fixed_rule requires it (a break for rules of one's own written to Phase 3a's protocol); a fixed rule's Failure that holds a best becomes non_finite with best empty
- [Phase 10.1]: In quadrature the reason a method or rule of one's own returns passes through unchanged, so "invalid_argument: fn was not called" holds for the library's methods only; Step 1 documents which reason means what, and a filter is deferred (backlog, Errors)
- [Phase 10.1]: Plans 03 to 07 were written against draft 1 and contradict the approved API (Q8, Q9, Q10, Q12, Q13, Q2's long double); replanned 2026-12-17 against the approved document, checked by gsd-plan-checker in two rounds (deferred-items.md, item 3, resolved)
- [Phase 10.1]: Step 1 (Plan 03) is approved by the user (2026-12-17): in quadrature every refusal before fn is invalid_argument with best empty (TanhSinh's three included, Q13), the fixed rules return std::expected<T, Failure<T>> with the concept fixed_rule changed (Q8), and 16 public declarations carry a nodiscard reason; built and tested on GCC only, the other four toolchains at Plan 08
- [Phase 10.1]: The error rule Steps 2 and 3 follow is docs/design.md, Errors: invalid_argument is anything refused before fn is first called, with best empty; a finite non-negative tolerance is clamped, never refused; new entries are appended
- [Phase 10.1]: A rule of one's own that returns non_finite for a width b - a that overflows before it calls fn keeps non_finite (the manual's Simpson; the tests' Midpoint, Trapezoid, SquareAtLowerEnd): the user's decision at Step 1's approval, 2026-12-17
- [Phase 10.1]: The refusals in six types are in tests/test_quadrature_refusals.cpp, compiled with -Wa,-mbig-obj under MinGW with GCC only (the assembler's "file too big"); the file and the flag are untested on cl, clang-cl, clang and emscripten until Plan 08's five-toolchain check
- [Phase 10.1]: Step 2 (Plan 04) is approved by the user (2026-12-17): roots' solve and search fail with Failure<T> {reason, best}, the four refusals before fn are invalid_argument with the clamps kept, the driver keeps one best (Behaviour C), a reason the method protocol does not allow becomes invalid_step (Q4), and 31 public declarations carry a nodiscard reason; built and tested on GCC only, the other four toolchains at Plan 08
- [Phase 10.1]: Inside roots' detail the enumeration stays: checked_tolerance, prepare and outward return error, on_bracket, on_guess and run build the Failure, search converts with transform_error, and detail::reported is the one filter on what start and advance return; the method protocol and its concepts are unchanged
- [Phase 10.1]: At Step 2's approval (2026-12-17) the user accepted four defaults: no review by the docs roles of the manual sentences that Steps 1 and 2 changed, and their page budgets (roots/handle-failures.md 574 words, basics.md 1903) left to the manual's own phase (deferred-items.md, item 4); no demo line for best; the commit trailer stays Co-Authored-By: Claude Fable 5.2
- [Phase 10.1]: Step 3 (Plan 05) is approved by the user (2026-12-17): deriv's derivative fails with Failure<T> {reason, best}; every refusal before fn is invalid_argument, for Ridders by a walk that shares the level loop's one check of a step (Q3); every untrusted Ridders result is not_converged with best, also at the resolution of x (Q12), negated for BackwardRidders at odd N; 136 trusted successes of the Ridders tests are bit for bit those of 6210a6d; built and tested on GCC only, the other four toolchains at Plan 08
- [Phase 10.1]: At Step 3's checkpoint after the walk (2026-12-17) the user decided: the code stays and the generated case's claim is reworded (for t / (1 + t^2) at a tiny x, f''' and f'''' can be non_finite after fn was called: an overflow of the computation, D-08); tests/deriv_check.hpp stays as a shared header of the tests; above f' the refusals run for two rules of each family in long double and the multiprecision types and one in float, all 17 in double; the header's comment on not_converged does not name Q12
- [Phase 10.1]: At Step 3's approval (2026-12-17) the user accepted four defaults: the book's chapter 3 (03-rounding.tex) says non_finite where its listing prints invalid_argument, left to Phase 12, and the book's PDF is not rebuilt or released before then; how the book's data generator counts not_converged is left to Phase 12 (deferred-items.md, item 5); the manual's new sentences are accepted and reviewed with deferred item 4; the toolchains beyond GCC are left to the close's five-toolchain check
- [Phase 10.1]: Step 4 is approved by the user (2026-12-17): deriv's step travels in Options<T> {std::optional<T> step}; derivative has two overloads over one body in place of four, the positional step removed with no deprecated overload; derivative_of(fn, options) stores Options<S>, S long double for a braced list or none, its call constrained on std::convertible_to<S const &, T>; three declarations carry the D-17 reason; built and tested on GCC 16, MSVC cl 19.52 and clang-cl 22, Clang and Emscripten at Plan 08
- [Phase 10.1]: At Step 4's checkpoint after the removal (2026-12-17), where the first build under MSVC cl had failed, the user decided five things: the options parameter is spelled std::type_identity_t<Options<T>> const & on both overloads, a fallback for cl's C2668 (the same type; constraints and call forms unchanged); derivative_of(fn) keeps the approved Options<long double>, and a named default is declined (an in-class static constexpr member of Options' own type does not compile, the type being incomplete there; a static defaults() would, but is a second spelling of Options<T>{} and does not change what derivative_of(fn) stores); the names the headers' locals hid are renamed in the tests, not the headers, and the constant-evaluation failures are investigated within the step; the manual's changed sentences are accepted and reviewed with deferred item 4; docs/deriv/WALKTHROUGH.md and DERIV_TUTORIAL.md wait for a pass after the phase (deferred item 6)
- [Phase 10.1]: At Step 4's approval (2026-12-17) the user accepted seven defaults: the header does not avoid the float sum that cl's constant evaluation rejects at x = +-FLT_MAX; derivative's Constant evaluation paragraph gets its sentence on cl with the next change of the header's text (deferred item 9); C4459 reaching a user's names under cl /W4 goes to the backlog, not this phase (deferred item 8); the static_asserts of test_orders.cpp stay split, with no /constexpr:steps flag; the guard deriv_check::evaluates_at_largest<T>() is accepted; the tests' new names are accepted (dinf, refusal, br0, br1, straight, reached, every_central and so on); Clang and Emscripten build the respelled parameter at the close's five-toolchain check
- [Phase 10.1]: Step 5 (Plan 07) is approved by the user (2026-12-17): math::root_epsilon<N, T>() is constrained by requires (N >= 2) in place of the assertion in its body; the comment of nxx::real states the three properties of T's arithmetic the algorithms assume (exact scaling by the radix, exact negation with symmetric rounding, Sterbenz's lemma), cited and not tested (Q10); docs/design.md and README.md state that Numerixx 1.x and 2 must not be used in one program, with no versioned inline namespace (D11, .planning/decisions/2026-12-17.md), the full compatibility policy being Phase 13's; README's example takes the options form; built and tested on GCC 16, MSVC cl 19.52 and clang-cl 22, Clang and Emscripten at Plan 08
- [Phase 10.1]: At Step 5's approval (2026-12-17) the user accepted seven defaults: the constraint is spelled requires (N >= 2), with the space; the three entries of docs/references.bib (sterbenz1974floating, higham2002accuracy, ieee2019standard) stay UNVERIFIED, the theorem numbers (Sterbenz, Theorem 4.3.1, p. 138; Higham, Theorem 2.5) being those of docs/deriv-book/reviews/R1-evidence.md and the place where Higham or IEEE 754-2019 states exact scaling by the radix and exact negation unread, for the source check at the phase's verification (deferred item 10); no zotero_key now, zotero-researcher adds them for works in the Zotero library; ieee2019standard stays, under that key; the run-time case math: root_epsilon refuses an index below 2 stays; deferred item 9 and docs/deriv/WALKTHROUGH.md line 525 stay deferred
- [Phase 10.1]: The user approved the push of Phase 10.1 ("push", 2026-12-17, at Plan 08's checkpoint), after the five toolchains and the static analysis passed at 004c9aa (gcc, clang, emscripten, cl and clang-cl each 100% tests passed out of 74; lint_cppcheck on the first four, lint_full on clang-cl): b916a82 went to origin/dev by refspec, a fast-forward of 61 commits (b7f398a..b916a82); its CI run 50085309516 concluded success in gcc, clang, emscripten, docs and windows (cl), the first build on Linux of Steps 1 to 5 (GCC 16, Clang 22 with libc++); the Codex review is Plan 09
- [Phase 10.1]: At the push's approval (2026-12-17) the user accepted four defaults: 2cdfdfd, a configuration commit of another session (.planning/config.json), was pushed with the rest; no local build on Linux or with libc++ before the push, CI's jobs decide; GCC, cl and clang-cl were tested from programs that were up to date (built from d5fbe28's sources, nothing under include/, tests/, demo/ or the examples changed after it); Plan 08's commits after the push (the close's second box in docs/PHASE10.1_API.md, the SUMMARY, STATE and ROADMAP) stay local until the next push, Plan 09's
- [Phase 10.1]: The user decided the Codex review of Phase 10.1 ("adopt-and-push: C1(a), C2", 2026-12-17, at Plan 09's checkpoint). Codex (gpt-6.1-sol, read-only, on 6210a6d..b916a82) reported two findings, both reproduced, and found the plan's ten points correct otherwise. C1 is adopted in form (a), with no change of behaviour: where a checked bracket's ends lie more than max apart, the abs_error of roots' Failure::best is max and no bound, stated in Failure's comment, solve's Errors, docs/roots/design.md and Behaviour C, and pinned in tests/test_roots_protocol.cpp (Root{-M, M} for Brent on Codex's case). C2 is adopted: the second axiom beside nxx::real says that the rounded value of -z is the negative of the rounded value of z, so a sum or a difference of negated operands is the negated result. C1's form (b), the point 0 with a true bound, is not adopted: it would change which point best holds (Q5) for a corner case
- [Phase 10.1]: The close of Phase 10.1 after the review (Plan 09): under include/ only comments changed (roots.hpp, math.hpp); the GCC gate, the five toolchains (gcc, clang, emscripten, cl, clang-cl, each 100% tests passed out of 74) with lint_cppcheck and lint_full, and numerixx_docs passed again on a clean tree at 0420df1; the backlog lost derivative_of's step (D-14), the bad-argument entry, the public API item, the axioms and the versioning decision, and gained derivative_of<M, N, T> (Q2), further members of Options (D-10), the lint check of the nodiscard reasons (Q9) and the tests of the axioms for the multiprecision types (Q10); the push of the close and its CI run are the orchestrator's, approved by the user with "adopt-and-push"
- [Phase 10.1]: The user approved the comment of nxx::real after the source check ("approve", 2026-12-17, at Plan 10.1-10's checkpoint), with the seven defaults: underflow means a nonzero result below the smallest normal number; symmetric rounding holds to nearest and toward zero, not under FE_UPWARD or FE_DOWNWARD; Sterbenz's Theorem 4.3.1 and its corollary, p. 138; exact radix scaling cited to Muller et al. 2010, sec. 4.2.2; Higham's first edition (higham1996accuracy, VZ7YZTSU) and Muller et al. (muller2010handbook, WCGMUXP5) replace Higham's second edition; ieee2019standard alone stays UNVERIFIED (de28fb3, 09764db, 675ce78)

- [Phase 10.1]: The push of 3a25161 (2026-12-17; Phase 10.1's close, Plan 10.1-10, the UAT, the transition and a lint
  fix) passed CI run 50178609597 in gcc, clang, emscripten, windows (cl) and docs; Phase 10.1 is closed
- [Phase 10]: Stage 4 (Plan 10-01) is approved by the user (2026-12-18): the amendment After Phase 10.1 with the budgets 610 and 675; the unshown check of a filled best (return 13, Root{0.5, 0.5} by hand); the chapter at 5,451 prose words, every page within budget but index.md, over by 10 with its reason line; Phase 10.1's sentences on basics.md and four deriv pages edited; the PDF's lost space after a colon (conf.py) left an open point for stage 5 — D-01: the amendment is approved with the edit at stage 4's checkpoint, with no separate critic review
- [Phase 10]: Stage 5 of the roots chapter: the user approved the decision letter as recommended (U1, U2 header comments and a test pin; U3 option A; U4 plan changes; U5 as decided; U6 conf.py colon fix in stage 6; U7 to the backlog). — Two major findings (D1, N1); the letter decides all 54 findings; the user answered "I approve" on 2026-12-18.
- [Phase 10]: Stage 6 of the roots chapter: the user approved the revision and N2-2 (the test heading "can saturate"). — All 67 decisions of the letter done; the second round found D1 and N1 fixed and no new error of fact; "I approve", 2026-12-18.
- [Phase 10]: Stage 7 of the roots chapter: released on origin/dev (df24f79, CI 50286435197); all seven Codex findings adopted. — Five toolchains and lint pass twice; the user approved both pushes and adopted fixes 1-7; the roots row of CLAUDE.md is done.
- [Phase 10.2]: Phase 10.2 proposal (docs/deriv/PHASE10.2_API.md, draft 2) approved by the user 2026-12-18, Q1 to Q10 as recommended
- [Phase 10.2]: Coverage property: factor-1 rate with binomial margin; per-draw cap max(4, study worst), 6 without a study; Ridders symmetry/linearity k = that cap, written after Step 1's calibration run (Q2, Q8)
- [Phase 10.2]: check_step<S, N> and allows_two_levels<S, N> derive q, lo, hi; action advance<S, N>(fn, x, f0, s); RiddersState without h_start; check_step's loop stays (S1, Q10, Q1, Q5)
- [Phase 10.2]: At Step 1's Task 3 checkpoint (2026-12-18) the user decided: linearity's cancellation filter applies to the Ridders methods only, each with its own initial reach, guarded at a fifth per method, order and type (factor 8 kept; the stencils keep every draw); Ridders f'''' in float is left out of linearity (not_converged on draw 5). Recorded in docs/deriv/PHASE10.2_API.md (Tests, Linearity; Q8)
- [Phase 10.2]: Step 1's budget case uses 1 / (1 + t + t^2): the document's 1 / (1 + t^2) has both last levels exactly -1/2 at x = 1, so its tableau ends on exact agreement, not on the budget (corrected in the document, put to the user at the calibration checkpoint)
- [Phase 10.2]: At Step 1's calibration checkpoint (2026-12-18) the user approved the caps of Q8's table (4 in double, and in float for Ridders and the one-sided f''; 6 for the one-sided f' in float, long double and the 50-digit types; poles uncapped), chose Option A (coverage's fn computes exp and sin in the wider type: under Emscripten std::exp(long double) is the double result widened) and accepted the budget case on 1 / (1 + t + t^2); the coverage fault that float Ridders f'''' does not catch is a known limit
- [Phase 10.2]: Step 1 (Plan 10.2-02) is approved by the user (2026-12-18): four seeded property cases (deriv: property:*) with the approved caps, the test split by module, the budget case; five toolchains, lint_full and the GCC gate pass at 164d463; include/ unchanged
- [Phase 10.2]: At Step 2's Task 5 checkpoint (2026-12-18) the user chose explicit init-captures (option B) for the two and_then continuations in place of [&]: runtime locals by reference, the constexpr integers copied as denominator, largest_k, weight_sum (distinct names: Clang -Wshadow-uncaptured-local); Step 2 approved
- [Phase 10.2]: Step 3 (Plan 04) is approved by the user (2026-12-18): detail::ridders is one while loop over RiddersState<T> with the action advance<S, N> and the helpers extrapolate_row, scan_row, end_tableau and start_tableau; the rows hold Level<T>; the suppression on ridders is gone; a differential run on 560,976 generated cases found every result bit for bit that of 4a12dc0
- [Phase 10.2]: At Step 3's checkpoint (2026-12-18) the user chose option A for MSVC cl's /constexpr:steps failure in tests/test_onesided.cpp 568-569: the five constant locals of check_step<S, N> are static constexpr (097adc6), since cl re-evaluates a function's constexpr locals on each call in constant evaluation; a departure from the document's plain constexpr lines, recorded in docs/deriv/PHASE10.2_API.md
- [Phase 10.2]: 10.2-05: all 7 findings of the Codex language review adopted, none declined
- [Phase 10.2]: 10.2-05: of the walkthrough fact check's 21 findings, 17 corrected against the header, 4 declined with evidence (B10, B13, B14, B19)
- [Phase 10.2]: 10.2-05: deferred item 9's trigger reworded by Q6: the sentence on cl waits for the next change of the header's public text
- [Phase 10.2]: 10.2-05: Step 4 (the walkthrough's Ridders part) approved by the user, 2026-12-19
- [Phase 10.2]: Plan 10.2-06 (the close): five toolchains and lint passed at 967e716 and 72cd8e7; pushed f45d4e1..e925841 and e925841..2f9d68e by refspec, CI runs 50528780541 and 50536155327 success; Codex (gpt-6.1-sol, read-only) found no header fault and two test findings; the user adopted C1 and C2(a) (reply adopt-and-push, taken as the recommendation), both in tests/test_deriv_properties.cpp only (e136240, 72cd8e7); pole draws now held to the per-draw cap, a change of the Q2 answer — User reply at Task 4, 2026-12-19
- [Phase 10.2]: WR-01's symmetry mutation leaves draws with fn identically 0 alone (old ratio() already returns infinity there); the gap is shown on 1,968 of 2,000 draws
- [Phase 10.2]: 10.2-07: the user accepted (2026-12-21, reply accept) that the executor went on past the plan's stop condition: the 32 draws that failed the old file's NaN mutation have fn = 0 everywhere, so the old ratio() already returns infinity there; the scratch mutation skips them
- [Phase 10.2]: G-10.2-4 (Plan 10.2-08, Task 1, 2026-12-21): the user's reply "drop": detail::ridders' comment no longer cites Sidi (2003); P1, P2, P4, P5 and P6 went into deriv.hpp as written
- [Phase 10.2]: Plan 10.2-09, Task 2: the user's reply (2026-12-21) is "push-and-review": 3d2dd8b pushed by refspec (CI run 50844825500 success), then the read-only Codex review of 5d891cb..3d2dd8b; its findings C3 and C4 wait for the user's decision
- [Phase 10.2]: The second Codex review (2026-12-21): the user's reply "C3: adopt. C4: b". C3: anchors of 12 for judged_in_coverage and judged_in_linearity in long double, bin50, bin50_et and dec50 (Plan 10.2-10, tests only). C4: I.5 of the walkthrough goes to deferred item 6 of Phase 10.1, named there — C3 lets a predicate drop methods in the four other types without failing a case; C4 predates the range and item 6 already covers a pass over the walkthrough
- [Phase 10.2]: The re-review of the gap plans (10.2-REVIEW.md, 2026-12-21): the user's reply "adopt all". WR-01 (a REQUIRE on pole_distance's range), IN-01 (the comments of the exact counts), IN-02 (the messages print the estimates) and IN-03 (two comments of deriv.hpp name the parents' difference) are fixed in Plan 10.2-11 — Three are test changes that need the five toolchains anyway; IN-03 is a comment under include/, approved with them

### Pending Todos

- Step 3 of the move to GSD: the pilot, on the next code phase (the user chooses it)
- `docs/references.bib`: of its four entries only `ieee2019standard` is UNVERIFIED, its clauses unread (the source
  check of Phase 10.1, Plan 10.1-10); Sterbenz, Higham 1996 and Muller et al. 2010 are checked. The citations in the
  modules' `design.md` move there when a phase touches the module (docs/quadrature/design.md still cites Higham's
  second edition in prose, unchecked)

### Blockers/Concerns

- Phase 10, stage 3 left every page 10 to 30% over its budget (5,637 prose words against about 5,440); stage 4
  settles it.

## Deferred Items

The backlog in ROADMAP.md.

## Session

**Last session:** 2026-12-21T16:45:45.534Z
**Stopped at:** Completed 10.2-09-PLAN.md; C3 and C4 of the second Codex review await the user's decision
**Resume file:** None

## Performance Metrics

| Plan | Duration | Tasks | Files |
|------|----------|-------|-------|
| Phase 10.1 P01 | 38 min | 3 tasks | 5 files |
| Phase 10.1 P02 | 2h 10m | 3 tasks | 3 files |
| Phase 10.1 P03 | 51 min | 5 tasks | 25 files |
| Phase 10.1 P04 | 43 min | 5 tasks | 27 files |
| Phase 10.1 P05 | 1h 23m | 6 tasks | 29 files |
| Phase 10.1 P06 | 1h 15m | 6 tasks | 42 files |
| Phase 10.1 P07 | 31 min | 3 tasks | 8 files |
| Phase 10.1 P08 | 28 min | 3 tasks | 1 files |
| Phase 10.1 P09 | 44 min | 3 tasks | 7 files |
| Phase 10.1 P10 | 12min | 3 tasks | 5 files |
| Phase 10 P01 | 90min | 4 tasks | 19 files |
| Phase 10 P02 | 75min | 3 tasks | 6 files |
| Phase 10 P03 | 105min | 3 tasks | 30 files |
| Phase 10 P04 | 120min | 4 tasks | 9 files |
| Phase 10.2 P01 | 37 min | 5 tasks | 3 files |
| Phase 10.2 P02 | 2h 20m | 5 tasks | 11 files |
| Phase 10.2 P03 | 95min | 5 tasks | 4 files |
| Phase 10.2 P04 | 2h 40min | 4 tasks | 4 files |
| Phase 10.2 P05 | 36 min | 4 tasks | 7 files |
| Phase 10.2 P06 | about 3 h | 5 tasks | 4 files |
| Phase 10.2 P07 | 39 min | 3 tasks | 3 files |
| Phase 10.2 P08 | 50 min | 3 tasks | 4 files |
| Phase 10.2 P09 | 45min | 4 tasks | 1 files |
