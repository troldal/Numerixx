### Sources and references (Numerixx)

- Every algorithm, error bound, stop test, tolerance and default the plan introduces cites a published work, from the
  phase's research brief or the module's `docs/<module>/design.md`, by its key in `docs/references.bib`. A claim
  without one is a gap: list it among the plan's open questions, and plan no code on it.
- A task records each decision with its citation in `docs/<module>/design.md`, and adds each new work to
  `docs/references.bib`: BibTeX with the DOI where one exists, `zotero_key` for a work in the Zotero library, and
  `note = {UNVERIFIED}` until it has been checked against the work itself or a catalogue.
- Test reference values come from closed forms or independent high-precision sources, never from Numerixx itself,
  and each tolerance is justified in a comment by an error estimate (CLAUDE.md, Tests). The plan names the source of
  each reference value.
