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
