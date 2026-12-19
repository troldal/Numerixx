# Codex language review, the Ridders part of the deriv walkthrough (Phase 10.2)

Date: 19 December 2026.

Run: `codex exec -s read-only --ephemeral --color never -o .scratch/phase10.2-walkthrough/codex_language.md
"<prompt>" < /dev/null` from the project root; OpenAI Codex CLI 0.174.0 (`codex --version`: codex-cli 0.174.0),
model gpt-6.1-sol, reasoning effort high, sandbox read-only, session 01a28d4b-5500-7083-bbea-9e787b0e1df7, 59,793
tokens. The prompt is kept in `.scratch/phase10.2-walkthrough/prompt_language.txt` (git-ignored); it names files,
sections and line ranges of this repository only.

What was read: `docs/CLAUDE.md`, "The voice of the walkthroughs" (lines 8-40), as the rules; `docs/deriv/WALKTHROUGH.md`
at 174f7b2 (Plan 10.2-05, Task 1), with findings only in the rewritten ranges: 3-6, 127-129, 326-394, 440-443, 538,
543-545, 661, 2296-3042 (section 9 up to "Worked example 1"), 3134, and 3382-3440. Language only: code blocks,
identifiers and quoted compiler messages were left out, and the truth of statements about the code was not judged.

Independence: the prompt told the reviewer not to open anything under `.planning/reports/` or `.scratch/`, nor
earlier versions of review files, so no earlier review of this document was read. Nothing was modified or built.

Quotations: every quoted passage of the findings below was checked against the document at 174f7b2, joining its
lines (a Python check over the twelve quotations, lang-1 to lang-7 with their parts): all twelve are found at the
lines given. No finding is dropped.

The text below is the review as Codex wrote it. Its typographic characters are replaced by ASCII ones (dashes,
quotation marks, an arrow), since this repository's files are ASCII, and its headings are moved one level down;
nothing else is changed.

## The review

The reviewed text largely follows the voice rules: it explains the code patiently, connects decisions to their consequences, and usually gives concrete reasons. A focused voice pass is needed for the passages below, chiefly to unpack compressed wording. I found no major language issues.

Findings are confined to the requested passages and exclude code-block contents, identifiers as such, compiler messages, and technical correctness.

### Findings

#### lang-1 -- Minor: the text acts

**Rule:** "the text does not act" (`docs/CLAUDE.md`, lines 29-30).

- **Lines 4-6**

  > Section 9, and the passages of  
  > Parts I and II on Ridders' engine, describe `deriv.hpp` as of 097adc6 (Phase 10.2), and their line numbers are of  
  > that header.

  **Proposed:** "In section 9 and the passages of Parts I and II on Ridders' engine, the header version is `deriv.hpp` as of 097adc6 (Phase 10.2), and the line numbers are from that header."

- **Line 2355**

  > the comment notes that a typical f' result takes 5 to 11 levels.

  **Proposed:** "a typical f' result takes 5 to 11 levels (the comment)."

- **Lines 2545-2546**

  > The header writes it by hand, with no dependency, and the action  
  > updates the state in place through a reference instead of returning a new state

  **Proposed:** "In the header, it is implemented by hand, with no dependency, and the action updates the state in place through a reference instead of returning a new state"

#### lang-2 -- Minor: the architecture explanation is difficult to parse

**Rules:** Each sentence carries a whole step of the argument; avoid compressed sentences and mannered phrasing (lines 18-21, 31-36).

**Lines 2544-2545**

> The idea is that of the Elm architecture as the library Lager uses it, a model  
> that only an update applied to an action changes.

The delayed verb makes the relationship between the model, update and action unnecessarily difficult to follow.

**Proposed:** "The idea follows the Elm architecture as the library Lager uses it: only an update applied to an action changes the model."

#### lang-3 -- Minor: a quantitative relationship is compressed

**Rules:** Avoid compressed sentences; be concrete (lines 18-21, 27-28, 32).

**Lines 2481-2482**

> that moves the value of `fn` there by about  
> as much times the slope `f'`.

"As much" leaves you to recover the quantity being multiplied.

**Proposed:** "that changes the value of `fn` there by about the displacement of the point multiplied by the slope `f'`."

#### lang-4 -- Minor: measurement reports use compressed shorthand

**Rules:** Be concrete; avoid compressed sentences (lines 18-21, 27-28, 32).

The repeated shorthand "uncovered" leaves its relationship to the error estimate implicit, and in one passage attaches it to poles rather than errors.

- **Line 2972**

  > it cut the prototype's uncovered cases from 3.9% to under 1%.

  **Proposed:** "it reduced the proportion of prototype cases whose estimates were below the actual errors from 3.9% to under 1%."

- **Lines 2984-2985**

  > In the prototype, the factor 1  
  > instead of 4 left 11 of 400 poles `1/(x - a)` uncovered for f', and 32 for f'', where the factors 4 and 16 left none.

  **Proposed:** "In the prototype, using the factor 1 instead of 4 left errors uncovered by the estimates in 11 of 400 pole cases `1/(x - a)` for f', and 32 for f'', while the factors 4 and 16 left none."

- **Lines 3019-3020**

  > Measured in the prototype, that slower descent missed poles 1e-3 and 1e-4 from `x` with central Ridders, where f'' to  
  > f'''' were off by 1 to 11 and uncovered

  **Proposed:** "In the prototype, that slower descent missed poles 1e-3 and 1e-4 from `x` with central Ridders: f'' to f'''' had errors of 1 to 11 that their estimates did not cover"

#### lang-5 -- Minor: the sentence obscures which code performs the action

**Rules:** Explain the code concretely; code may act (lines 15-21, 27-30).

**Lines 2737-2738**

> **A level that is not finite**, or an entry that would exceed `max`, discards the whole tableau without a trust  
> test, and `start_tableau` starts a new one below the failing step.

The level or entry becomes the grammatical agent of "discards", obscuring the action being explained.

**Proposed:** "For a level that is not finite, or an entry that would exceed `max`, the action discards the whole tableau without a trust test, and `start_tableau` starts a new one below the failing step."

#### lang-6 -- Editorial: italic stress

**Rule:** Avoid "stage directions and stress", including italics (lines 33-34).

- **Line 336:** `*untrusted*` -> `untrusted`
- **Line 2354:** `*including restarts*` -> `including restarts`

The wording carries the meaning without italic emphasis.

#### lang-7 -- Editorial: contraction

**Rule:** "No contractions" (line 22).

**Line 3385**

> isn't smooth there

**Proposed:** "is not smooth there"

### What should be kept

- **Lines 2317-2320:** The explanation of neighbours, parents and diagonal entries introduces the terminology alongside the relationships it names. "That is why the code keeps just two rows" connects the explanation directly to the implementation.
- **Lines 2462-2464:** The C++ note on `and_then` explains its operation and failure behaviour plainly, then makes the comparison with `transform`.
- **Lines 2500-2505:** The capture explanation patiently connects the multiprecision constructor, reference binding and required capture, without compressing the reasoning.
- **Lines 2827-2830:** The explanation of `static constexpr` names the compiler behaviour and its concrete consequence. The longer sentences carry useful causal connections.
- **Lines 3430-3433:** Answer 10 connects the retained step, the restart at 1/512 and the cost of repeating earlier steps in a clear argument.
