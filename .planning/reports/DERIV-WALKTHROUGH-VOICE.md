# Voice review of the deriv walkthrough (2026-12-12)

The document: `docs/deriv/WALKTHROUGH.md` at cd3fa39, with the draft of Parts I and II (uncommitted). The rules:
`docs/CLAUDE.md`, "The voice of the walkthroughs", adapted from the PEDM manual's house style (`book-plan.md` 5.1,
`book-plan/voice.md`). Two readings: an independent Codex language review (read-only, no earlier review;
`DERIV-WALKTHROUGH-CODEX-LANGUAGE.md`, every quotation checked against the document) and Claude's own scan, whose
counts are below.

## Judgement

A full voice pass is needed, as Codex concludes. The two halves fail differently:

- **Parts I and II (new)** are compressed: contract entries written as notes ("*Does:* checks ...; then one of three
  paths. Two nodes (...): `difference`, ..."), fragments ("Almost no code.", "Signatures, no bodies.", "Non-finite
  for a non-finite x."), reasons in parentheses, colons and semicolons as joints. They contain no contractions.
- **Part III (older)** explains patiently, but around the explanations it performs: bold announcements, staged
  openers, questions answered at once, "the comment records", contractions, and "the user" for the reader.

## Findings

| Id        | Sev.      | Pattern                                                   | Where      | Count    |
|-----------|-----------|-----------------------------------------------------------|------------|----------|
| codex-l-1 | major     | explanations as notes: verbs dropped, noun phrases        | I, II; III | 50 to 65 |
| codex-l-2 | major     | a reason or consequence detached, or behind a semicolon   | III most   | about 22 |
| codex-l-3 | major     | parentheses carrying a reason or a measurement's meaning  | all        | about 25 |
| codex-l-4 | major     | staged openers, bold stress, "the trick"                  | III        | 40 to 55 |
| codex-l-5 | minor     | the text and the comments narrate ("The comment records") | III, I     | about 35 |
| codex-l-6 | minor     | "the user" for the reader and the owner (832)             | III, II    | about 10 |
| codex-l-7 | editorial | contractions ("doesn't" 19, "isn't" 18, "can't" 18)       | III only   | 70       |
| codex-l-8 | minor     | "Each one is a one-line body" (818)                       | III        | 1        |

Examples of codex-l-4: "Two details matter." (934), "The middle line matters." (2381), "The trick: reflect the
function." (2892), "Read it like this." (2795), "Why two and not one?" (2710).

Claude's scan adds the counts behind them: 130 semicolons and 94 mid-sentence colons in the prose; 100 paragraphs
that open with a bold phrase ending in a full stop or colon (Codex counts 197 bold openings in Part III, 30 to 40 of
them stress rather than labels); "you" only 12 times in 3,200 lines, where the rules want the reader addressed.

Passages to keep as models: I.2 on why the base's known powers let neighbouring levels be combined (66-69); the
sentence on qualified calls in II.9 (401-402); the two slopes and their midpoints in section 7 (1938-1940); "A
computed derivative that nobody reads is almost certainly a bug." (909-910).

## Proposed order of work

1. **Parts I and II**: a voice pass now, on Codex's findings and the rules. The contract entries keep their labelled
   fields, but each field becomes full sentences.
2. **Part III**: the voice pass together with the reordering (step 2 of the restructure), section by section, since
   every section gets a new opening and a link to its Part II entry anyway. Contractions, "the user" and the staged
   openers are fixed in the same pass.
3. **After each pass**: a Codex fidelity check of the diff for changed facts (a number, a condition, a qualifier
   moved), every finding checked before it is fixed; then a short re-read for patterns the pass introduced.

## Step 1 done: Parts I and II (2026-12-12)

The voice pass on Parts I and II and the opening of Part III is 71324cb (base f8f3523). The Codex fidelity check of
that diff (`DERIV-WALKTHROUGH-CODEX-FIDELITY.md`) reported 24 findings, each checked against the header and the old
text:

- Fixed, wrong or misleading: fid-5 (the pass made a nearby pole the cause of an untrusted result; the test reads
  only the estimate, and the header documents poles that escape it), fid-6 ("four functions" on the call path, which
  also calls `default_step` and the helpers), fid-7 ("four constraints", where `real T` is a fifth), fid-18 ("every
  comparison with a NaN is false"; `!=` is true). The same NaN claim in Part III, section 2, is corrected too.
- Fixed, narrower, wider or ambiguous: fid-4 (a hedge, "can serve as"), fid-13 ("its value" with no clear owner),
  fid-17 (`divide_by_powers` tied to underflow only), fid-19 ("can be built"), fid-23 ("wherever").
- Kept, true by the header: the fifteen notes (an explicit count or qualifier added, each checked).

A re-read of the new text for patterns the pass introduced found no repeated connective or sentence shape;
a run of "which is" clauses around Ridders' divisors (II.7) was rewritten.
