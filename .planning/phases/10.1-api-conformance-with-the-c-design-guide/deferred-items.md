# Phase 10.1: deferred items

Found while executing a plan, outside its scope, and not fixed there.

## From Plan 01 (2026-12-16)

1. **The plans pin a stale commit.** Plans 01 to 09 verify with `git diff --quiet 658b842 -- include tests` (and
   variants) and quote header line numbers at 658b842. HEAD was 6210a6d when Plan 01 started: 43 commits later, with
   `include/` changed (4 files, 2628 insertions, 1734 deletions) and `tests/` changed (31 files) by the Doxygen pass
   and the static-analysis cleanup. Those checks fail before any work is done, and the `[HEAD=... @658b842]`
   baselines and line numbers in the plans are off. Plan 01 verified against 6210a6d instead, and
   `docs/PHASE10.1_API.md` gives its locations at 6210a6d. Plans 02 to 09 need the pin and the line numbers
   refreshed before they run (each plan's "nothing under include/ changed" check against the commit it starts from).
   **Resolved 2026-12-16**, at the user's request: Plans 02 to 09 now pin 6210a6d. Every `[HEAD=...]` baseline was
   re-run at both commits and none changed, so only the tags moved. Each header and test line number was mapped
   from 658b842 to 6210a6d by diffing the file, and checked against the text at that line.
2. **A fresh configure of the `emscripten` preset fails in the agent's shell.** `source
   C:/Toolchains/emsdk/emsdk_env.sh` leaves `EMSDK` empty there ("Python was not found": `python3` on PATH is the
   Microsoft Store alias), so the preset's toolchain file resolves to `/upstream/...`. The project's
   `build/emscripten` is already configured, so `check-toolchains.sh` does not show it; a new build directory does.
   Workaround used by the spike: `export EMSDK=C:/Toolchains/emsdk`. A candidate for the `numerixx-toolchains`
   skill's pitfalls, or for `check-toolchains.sh`.

## From Plan 02 (2026-12-16)

3. **Plans 03 to 07 were written against draft 1 and contradict the approved API.** They need replanning against
   `docs/PHASE10.1_API.md` as approved (d8ee652) before any of them runs. Found by grep, not a full audit:
   - Plan 03 keeps the fixed rules' `std::expected<T, error>` "per Q8's approved answer" (line 221); the answer is
     `Failure<T>`, with the concept `fixed_rule`, `GaussLegendre<N>::apply`, the rules of one's own in the tests and
     the manual's example, and the protocol's text on the reasons (Step 1's boxes). It has no `TanhSinh` refusals
     (Q13).
   - Plans 03, 04 and 06 create and extend `tests/nodiscard_warning.cpp`, which Q9 cut (each step greps its header
     instead).
   - Plan 05 keeps the untrusted result at the resolution of x a success (line 191); Q12 makes it `not_converged`.
     It leaves Ridders' refused step to "Q3's approved answer" without planning the walk over the levels, the one
     shared check of a step, `BackwardRidders`' negated `best` or the scratch harness (Step 3's boxes).
   - Plan 06 stores a braced step in the spike's form (a), S double, "or the fallback the answer names" (line 218);
     Q2 chose long double, with the call operator constrained on `std::convertible_to<S const &, T>`, the explicit
     conversion and the one body.
   - Plan 07 tests each axiom (line 30); Q10 documents them and tests none.
   - Plan 04 follows Q4's and Q5's answers by reference and fills `best` from the caller's bracket, but does not
     plan Q4's second half: a reason the protocol does not allow becomes `invalid_step` (N4), with its test (Step 2).
   **Resolved 2026-12-17**: Plans 03 to 07 were rewritten in place against the approved document, one plan per step,
   each audited against every box of its step and the answers Q1 to Q13 (the fixed rules' `Failure<T>` and
   `TanhSinh`'s refusals in Plan 03, the `invalid_step` filter and the driver's one `best` in Plan 04, the walk, the
   shared check of a step, `not_converged` at the resolution of x, the negated `best` and the scratch harness in
   Plan 05, the long double step behind the constrained call operator and the one body in Plan 06, the axioms
   documented and not tested in Plan 07, and no plan creating `tests/nodiscard_warning.cpp`), with every cited line
   number and `[HEAD=...]` baseline re-read from the tree at b7f398a, where `include/` and `tests/` equal 6210a6d;
   Plan 09 gained the close's box on the deferred backlog entries and three points for the Codex review, and Plan 08
   needed no change.

## From Plan 04 (2026-12-17)

4. **The manual's sentences that Steps 1 and 2 changed were not reviewed by the docs roles, and their pages' budgets
   were not checked.** Step 1 (Plan 03) changed sentences in `docs/sphinx/quadrature/` (`costs.md`,
   `handle-failures.md`, `infinite-intervals.md`, `method-of-your-own.md`, `index.md`) and in
   `docs/sphinx/basics.md`; Step 2 (Plan 04, 133029e) in `docs/sphinx/roots/` (`tolerances.md`, `handle-failures.md`,
   `method-of-your-own.md`, and the new entry of `reference.md`) and in `docs/sphinx/basics.md`. Each change corrects
   a sentence its step made false (Q7) and was written by the executor: none went to the `docs-*` agents
   (`docs/sphinx/CLAUDE.md`), and no page was measured against its budget. Step 2 added words:
   `roots/handle-failures.md` from 525 to 574 and `basics.md` from 1885 to 1903 (the executor's count of prose
   words). The user's decision at Step 2's approval (2026-12-17): no review by the docs roles now, and the budgets
   are left to the manual's own phase. Sentences of the manual that Steps 3 to 5 change come under this item too.
   **Step 3 (Plan 05, 7b15b6d) added to it, 2026-12-17:** sentences in `docs/sphinx/deriv/` (`handle-failures.md`,
   `step.md`, `index.md`, and the new entry of `reference.md`) and in `docs/sphinx/basics.md`, written by the
   executor and not reviewed by the docs roles. The executor's count of prose words: `deriv/handle-failures.md` 496
   of its 500, `deriv/index.md` 647 of its 700, `basics.md` 1916 (1903 after Step 2). The user's decision at Step 3's
   approval: the sentences are accepted as written now, and reviewed with the rest of this item.

## From Plan 05 (2026-12-17)

5. **The deriv book is out of step with the library until Phase 12** (Q6: Step 3 changed the book's example sources
   and their tests only). Two things for Phase 12, by the user's decision at Step 3's approval (2026-12-17):
   - **Chapter 3's text disagrees with its listing.** `docs/deriv-book/chapters/03-rounding.tex` says that the
     library returns `error::non_finite` for a step that does not move x (line 238, before the snippet, and line 254,
     in the sidebar on ulps). The snippet `too-small` of `docs/deriv-book/code/03-rounding-step.cpp`, which the
     chapter quotes, prints `invalid_argument` since 5724342. A PDF built from this tree would show the two side by
     side, so the book's PDF is neither rebuilt nor released before Phase 12 corrects the text. The other lines of
     the chapters that name `non_finite` or the positional step are counted in `docs/PHASE10.1_API.md`, Callers
     (37 lines at 6210a6d).
   - **The data generator compiles and was not run.** `docs/deriv-book/tools/generate_data.cpp` names the `Failure`
     in its three result types (5724342) and `docs/deriv-book/data/` is unchanged. Its sweeps count a result as
     covered, uncovered or `non_finite`; an untrusted Ridders result was a success there and is `not_converged`
     with `best` now. Whether such a result is counted by its `best`, as a failure, or as a class of its own is
     undecided, and changes the numbers the book quotes: decide it in Phase 12, with the regeneration of the data.

## From Plan 06 (2026-12-17)

6. **Two documents of `docs/deriv/` describe the header as it was before Phase 10.1.** Neither is in a plan's file
   list, and neither was changed.
   - `docs/deriv/WALKTHROUGH.md` walks through `detail::derivative_default`, which Step 4 replaced by
     `detail::derivative_with_options` (0f29472, df0b5ce), the four overloads of `derivative`, the positional step
     (`derivative<M, N>(fn, x, h)`, its map of the header at line 99, its questions 2 and 8) and
     `std::expected<Estimate<T>, error>`, which Step 3 replaced by `Failure<T>`; its line numbers are those of the
     header before the Doxygen pass. It has its own voice and review (`docs/CLAUDE.md`), so it wants a pass of its
     own after the phase.
   - `docs/deriv/DERIV_TUTORIAL.md` shows the positional step (lines 18 and 355) and the return type of Phase 1
     (line 229).
   - **Step 5 (Plan 07) added to it, 2026-12-17:** the walkthrough's `static_assert` at line 525 (section A), on the
     central difference of x * x at 3, gives its step of 0.5 by position; README's example makes the same call in the
     options form since da2b812. The user's decision at Step 5's approval: it stays for the same pass.
   - **Narrowed by Phase 10.2 (Plan 10.2-05), 2026-12-19:** the walkthrough's Ridders part, section 9 and the
     passages of Parts I and II on Ridders' engine (the status lines, I.3's engines, II.5's Ridders entries, II.7,
     II.10's answers 7 and 10, the map's row, worked example 3's restart and section 14's answers 4, 7, 10 and 11),
     was rewritten against the header after Step 3 (097adc6), with its line numbers (174f7b2), reviewed for language
     by Codex (c059fa1), given a voice pass (d7208ff) and checked for facts against the header (the fidelity commit
     of Plan 10.2-05; `.planning/reports/DERIV-WALKTHROUGH-RIDDERS-*.md`). The rest still waits for the pass after
     the phase: the walkthrough's other sections, with their line references into the header before the Doxygen
     pass (the code ranges at its lines 1047, 1345, 1370, 1755 and 2179 among them), `derivative_default`, the
     positional step and `std::expected<Estimate<T>, error>` there (I.5, I.7's answer 6, section 10), and
     `docs/deriv/DERIV_TUTORIAL.md`.
   - **Phase 10.2's second Codex review (C4), 2026-12-21:** I.5 (lines 150-158) says every failure is
     `error::non_finite`, and that Ridders' method fails only where fn(x) is not finite or no tableau reaches two
     finite levels. Since Phase 10.1 a refused argument is `invalid_argument`, before fn is called, and a run whose
     tableaux give only untrusted results is `not_converged` with its `best` (reproduced:
     `docs/deriv/PHASE10.2_API.md`, C4). The user's decision (2026-12-21): I.5 is rewritten in this pass.
7. **The book's chapters show the positional step until Phase 12** (Q6, as item 5): Step 4 changed the example
   sources only (89ade5d). Five lines of two quoted snippets are wrapped to stay within the listings' 60 characters
   (`02-taylor-steps.cpp`, the snippet `forward-vs-central`, now 8 lines for 4; `03-rounding-noise.cpp`, the snippet
   `noisy-function`), so the listings change shape when the book is rebuilt. `docs/deriv-book/tools/generate_data.cpp`
   passes its 42 steps in the options (0f29472); it builds and was not run.
8. **Under MSVC cl with `/W4`, a user's name at namespace scope draws C4459 from a local of the headers**
   ("declaration hides global declaration"), where the headers are not included as external ones. Found with the
   first cl build of the phase (2026-12-17): the tests' own constants `refused`, `b1`, `central` and `untrusted`
   drew it from locals of `quadrature.hpp`, `roots.hpp` and `deriv.hpp`, and were renamed (8e47254); a scratch
   file with a constant named `largest` drew it at five places of `deriv.hpp`. The headers' locals were not
   renamed (the user's decision at Step 4's checkpoint). The user's decision at Step 4's approval (2026-12-17): not
   this phase; the backlog (ROADMAP.md, Build and tests). Open there: whether the manual says to include the headers
   as system headers under cl, or nothing is done.
9. **`derivative`'s "Constant evaluation" paragraph names only GCC's exception.** Under MSVC cl a float x at the
   largest value is a compile error in a constant expression, where it is `invalid_argument` at run time and on
   the other compilers: cl forms a float sum in double and calls a result beyond the largest float an overflow
   (C4056). `docs/deriv/design.md` and `docs/PHASE10.1_API.md` (Step 4) record the cause and the reduced case; the
   header's text and the manual do not state it. The user's decision at Step 4's approval (2026-12-17): the header
   does not avoid the sum, and the paragraph gets its sentence on cl with the next change of the header's text.
   Step 5 (Plan 07) changed `math.hpp` and not `deriv.hpp`; the user's decision at Step 5's approval (2026-12-17):
   the sentence stays deferred.
   Phase 10.2 changed only `detail` code and its comments, not the header's public text, and by Q6's answer
   (`docs/deriv/PHASE10.2_API.md`, 2026-12-18) the trigger is reworded: the sentence on cl comes with the next change
   of the header's public text.

## From Plan 07 (2026-12-17)

10. **The three entries of `docs/references.bib` are UNVERIFIED, and two of the places they are cited for have not
    been read.** Open for the source check at the phase's verification (`verify:pre` of the research capability).
    `sterbenz1974floating`, `higham2002accuracy` and `ieee2019standard` (d5fbe28) each carry `note = {UNVERIFIED}`
    and no `zotero_key`.
    - **Known, and from where.** The entries' fields are those of the deriv book's records
      (`docs/deriv-book/refs.bib`), which that book's review checked against catalogue records. The two DOIs resolve
      at Crossref to the works named, checked on 2026-12-17: 10.1137/1.9780898718027 is Higham 2002 (SIAM, 2nd
      ed.), 10.1109/IEEESTD.2019.8766229 is IEEE Std 754-2019. Sterbenz has no DOI in that record. The theorem
      numbers of the lemma (Sterbenz, Theorem 4.3.1, p. 138; Higham, Theorem 2.5) are those of
      `docs/deriv-book/reviews/R1-evidence.md`; the pages were not read for this phase.
    - **Not known.** Where Higham or IEEE 754-2019 states that multiplying and dividing by the radix are exact, and
      that negation is exact and rounding symmetric. The `@par Reference` of `nxx::real` (`math.hpp`) and
      `docs/design.md` (Real types) cite Higham's chapter 2 and the standard for these, with no theorem, clause or
      page.
    - **For the source check.** Read the cited places; correct or complete the citations in `docs/design.md`,
      `docs/references.bib` and the comment of `nxx::real` (a change under `include/`: proposed to the user first);
      remove each note once its entry is checked. `zotero-researcher` adds a `zotero_key` for each work that is in
      the Zotero library, which was not searched.
    - The user's decision at Step 5's approval (2026-12-17): the entries stay UNVERIFIED until then, with no
      `zotero_key` now, and `ieee2019standard` stays, under that key. Nothing was invented.
    **Resolved 2026-12-17**, by the source check at the phase's verification and Plan 10.1-10: the check read the
    cited places (Higham's first edition and Muller et al. 2010 in the Zotero library, Sterbenz from a scan). The
    wording and the citations were corrected in `docs/design.md`, `docs/references.bib` (de28fb3) and the comment of
    `nxx::real` (09764db, approved by the user): symmetric rounding with its rounding modes, Sterbenz's Theorem 4.3.1
    and its corollary, exact scaling cited to Muller et al., sec. 4.2.2, and underflow defined. The entries of
    Sterbenz, Higham's first edition (`higham1996accuracy`, VZ7YZTSU) and Muller et al. (`muller2010handbook`,
    WCGMUXP5) are checked and carry no note; `higham2002accuracy` is removed. The standard's entry stays open,
    UNVERIFIED: its clauses are unread (`docs/PHASE10.1_API.md`, The source check).

## From the code review of Plan 10 (2026-12-17)

11. **The documented third property leaves out subnormal differences** (IN-03 of the phase's `10.1-REVIEW.md`).
    Waits for the user's decision.
    - **Known.** The comment of `nxx::real` defines underflow once, for the three properties, as an exact result
      that is nonzero and smaller in magnitude than the smallest normal number. That definition fits the first
      property (Muller et al. 2010, sec. 4.2.2, p. 124, and its footnote). For the third, Sterbenz's lemma, the
      sources ask less: Higham's Theorem 2.5 (1st ed., p. 50) asks only that x - y does not underflow, and Muller et
      al., p. 123, say that with subnormal numbers the lemma holds even when |x - y| is below the smallest normal
      number. Types with gradual underflow, the built-in IEEE types among them, compute such a difference exactly.
    - **What it leaves open.** The documented axiom is conservative, so it is still sound, but it no longer covers a
      subnormal difference. The implementation comment under the doc comment says that the distance bounds of
      `nxx::roots` and deriv's differences rely on the lemma, and nothing now says whether they hold for a bracket
      with subnormal ends or for points near 0.
    - **For the decision.** Either add a clause to the third property, that with subnormal numbers, as in
      IEEE 754, it holds also when the difference is below the smallest normal number (Muller et al., p. 123), a
      change of the comment under `include/` that the user approves first; or record in `docs/design.md`, Real
      types, that the bounds near the underflow threshold rest on that stronger property.
