### Source check (Numerixx)

Before user acceptance testing, check the phase's claims against their sources. Skip this section if the phase changed
none of: `docs/<module>/design.md`, `docs/references.bib`, header comments that state a mathematical fact (a bound,
an order of convergence, a condition), or manual or book pages that do.

Otherwise spawn the agent `zotero-researcher` in the foreground for a source check: the drafts are the files the phase
changed among those above; the bibliography is `docs/references.bib`; the scope is the claims the phase added or
changed; the depth is "cited"; the output path is `.planning/research/<NN>-source-check.md`. Add its line to
`.planning/research/index.md`.

Report each claim the check found different from its source, or unverifiable, as an issue in the phase's UAT, with
the source and page. Where the check confirmed a work, remove its `note = {UNVERIFIED}` from `docs/references.bib`.
