### Mathematics research (Numerixx)

Numerixx traces every algorithm, error bound, stop test, tolerance and default to a published work. Do this before
you analyse the phase's gray areas.

1. **Does the phase involve mathematics?** It does if it adds or changes an algorithm, a method, an error bound or
   estimate, a stop test, a tolerance or default, a test's reference values, or documentation that explains any of
   these. If it does not (build, tooling, wording only), say so in one line and skip the rest of this section.
2. **Use what exists.** Read `.planning/research/index.md` and any brief named after the phase or its topic, the
   module's `docs/<module>/design.md` (its decisions and primary sources) and `docs/references.bib`. If they answer
   the phase's questions, use them and do not research again.
3. **Otherwise, research.** Write the questions the phase must settle, three to eight: what the methods are; their
   convergence and error behaviour; their failure modes and edge cases; which reference values tests can use; what
   established libraries do, under which licence. Show them to the user. On the user's go, spawn the agent
   `zotero-researcher` in the foreground with a self-contained request:
   - topic and questions as above;
   - purpose: the design and implementation of Phase <N> of Numerixx, a header-only C++23 numerical library for any
     real type (built-in or Boost.Multiprecision);
   - users: the main session, the GSD planner and the API reviewers (`numerics-reviewer`);
   - profile: mathematics (software for questions about libraries); depth: standard, deep for a new module;
   - scouting: the literature and the web;
   - output path: `.planning/research/<NN>-<slug>.md` (git-ignored, because briefs quote their sources);
   - rules: the Zotero library first (Zotero and ZotSeek), then the published literature, then the web; every claim
     with its source and page; code it finds is reported with its licence and is a lead only, because Numerixx takes
     code only from Numerixx 1.x and Boost.Math (BSL-1.0), never from GSL or other GPL, LGPL or AGPL code, Numerical
     Recipes listings or unlicensed code.
4. **Index it.** Add one line to `.planning/research/index.md`: file | topic | purpose | depth | date | requester.
5. **Discuss from the sources.** Present the options as the sources give them, with citations. Mark what rests only
   on your own knowledge: it is a lead to verify, never the only basis of a decision. In CONTEXT.md, list the brief
   among the canonical refs and cite the published works behind each decision.

If `zotero-researcher` fails or the Zotero servers do not answer, say so and ask the user whether to go on with the
literature and the web only. Never report a work as absent from the library when the library was not searched.
