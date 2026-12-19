# Voice pass on the Ridders part of the deriv walkthrough (Phase 10.2)

Date: 19 December 2026. The document: `docs/deriv/WALKTHROUGH.md` at 174f7b2 (Plan 10.2-05, Task 1), the rewritten
ranges only (3-6, 127-129, 326-394, 440-443, 538, 543-545, 661, 2296-3042, 3134, 3382-3440). The rules:
`docs/CLAUDE.md`, "The voice of the walkthroughs". The findings: the independent Codex language review,
`DERIV-WALKTHROUGH-RIDDERS-LANGUAGE.md` (c059fa1), every quotation of which was checked against the document.

## Judgement

The rewritten part needs a light pass, not a full one. Codex finds no major issue and judges that the text
"largely follows the voice rules"; its seven findings are minor or editorial and local: three places where the text
or the header acts as a writer, one compressed sentence on the Elm architecture, one compressed quantity ("as much
times the slope"), the shorthand "uncovered" for an estimate below the actual error, one sentence whose grammatical
agent is a level rather than the action, two italics used for stress, and one contraction. None asks for a change of
fact, so every finding can be met by wording alone, and all are adopted.

## Findings

| Id     | Sev.      | Pattern                                           | Lines                  | Decision |
|--------|-----------|---------------------------------------------------|------------------------|----------|
| lang-1 | minor     | the text acts ("describe", "the comment notes", "The header writes") | 4-6, 2355, 2545-2546 | adopted |
| lang-2 | minor     | the Elm architecture sentence, its verb delayed   | 2544-2545              | adopted  |
| lang-3 | minor     | "by about as much times the slope", compressed    | 2481-2482              | adopted  |
| lang-4 | minor     | "uncovered" as shorthand for an estimate below the actual error | 2972, 2984-2985, 3019-3020 | adopted |
| lang-5 | minor     | a level as the agent of "discards"                | 2737-2738              | adopted  |
| lang-6 | editorial | italic stress (`*untrusted*`, `*including restarts*`) | 336, 2354          | adopted  |
| lang-7 | editorial | contraction "isn't"                               | 3385                   | adopted  |

Declined: none. Listed for the user: none, since no finding needs a changed fact.

How each was met. The proposals of the review were taken as models, not copied, where a closer wording kept the
sentence's shape:

- lang-1: "describe `deriv.hpp` as of 097adc6" became "are written against `deriv.hpp` as of 097adc6", and "their line
  numbers are of that header" became "their line numbers are those of that header"; "the comment notes that a
  typical f' result takes 5 to 11 levels" became "a typical f' result takes 5 to 11 levels (the comment)"; "The
  header writes it by hand" became "The header implements it by hand". Code may act (`docs/CLAUDE.md`), so the
  header implementing the idea stays.
- lang-2: "The idea is that of the Elm architecture as the library Lager uses it, a model that only an update applied
  to an action changes" became "The idea follows the Elm architecture as the library Lager uses it, in which only an
  update applied to an action changes the model". The review's colon was not taken, to keep the joining word.
- lang-3: "by about as much times the slope" became "by about this displacement times the slope".
- lang-4: at 2972, "the prototype's uncovered cases" became "the share of the prototype's cases whose estimate fell
  below the actual error"; at 2985, "left 11 of 400 poles `1/(x - a)` uncovered for f', and 32 for f''" became "left
  the estimate below the actual error for 11 of 400 poles `1/(x - a)` with f', and for 32 with f''"; at 3020, "were
  off by 1 to 11 and uncovered" became "the results of f'' to f'''' were off by 1 to 11 and their estimates did not
  cover the error". The meaning of "uncovered" is the one section 9 defines at 2491-2493 (covered: the estimate at
  least the actual error), so the wording states it and the numbers stay.
- lang-5: item 6 of the action's steps now has a label like the other items, "**A level that is not finite.**", and
  the action is the agent: "For such a level, or for an entry that would exceed `max`, the action discards the whole
  tableau without a trust test".
- lang-6: both italics removed.
- lang-7: "isn't smooth" became "is not smooth".

## What the pass changed

Twelve sentences in ten places, all in prose (lang-1 three sentences, lang-4 three, lang-6 two, and lang-2, lang-3,
lang-5 and lang-7 one each; lang-1b and lang-6b stand in one place, as do lang-2 and lang-1c): no code block, no identifier, no number and no line reference changed. The lines
around the changed sentences were rewrapped within 120 columns. The pass is one commit of its own, so that the check
of its diff for changed facts (`DERIV-WALKTHROUGH-RIDDERS-FIDELITY.md`) reads it alone.

The passages the review names as models are kept as they are: the neighbours, parents and diagonal entries
(2317-2320), the C++ note on `and_then` (2462-2464), the captures of the last branch of `ridders_level` (2500-2505),
the `static constexpr` constants (2827-2830) and answer 10 of section 14 (3430-3433).
