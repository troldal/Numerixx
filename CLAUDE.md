# Numerixx

Numerixx 2 is a header-only C++23 numerical library (MIT) for programs that need numerical algorithms on built-in or
user-defined real types. It is inspired by the composability of GSL: small algorithms and building blocks that combine,
as in the STL. Numerixx 1.x is at the tag `v1.1.0-legacy`.

## Modules and milestones

One module per namespace and header. The work is planned and tracked with GSD (OpenGSD) in `.planning/`: `STATE.md`
(where the work stands; read it first), `ROADMAP.md` (milestones, which are releases, their phases numbered on from 10,
and the backlog of deferred features), `REQUIREMENTS.md`, `PROJECT.md`, `decisions/` (D-numbers by date), `phases/`
and `config.json`. The plan before GSD, with the evidence of every earlier phase, is
`.planning/milestones/pre-gsd-plan.md`. A phase is done when its `static_assert` and run-time tests pass on every
toolchain below, locally and in CI.

| Module | Header | Documents | Test cases | Status |
|---|---|---|---|---|
| `nxx::deriv`: derivatives of a scalar function | `deriv.hpp` | `docs/deriv/` | `deriv:*`, `orders:*`, `ridders:*`, `onesided:*` | done |
| `nxx::roots`: roots of a real function of one variable | `roots.hpp` | `docs/roots/` | `roots:*` | done; manual chapter in Phase 10 |
| `nxx::quadrature`: integrals of a function of one variable | `quadrature.hpp` | `docs/quadrature/` | `quadrature:*` | done |

A module's folder holds its design record (`design.md`: the decisions in force for the module, its primary sources
and its test rules), its phase specifications (`PHASE<n>_API.md`) and its briefs and surveys. Read the module's
`design.md` and the current phase document before working on it; `docs/design.md` holds what applies to every module.
A module may use another module's public API, never its `detail`.

## Layout

- `include/numerixx/` public headers: one per module, plus `math.hpp` for what the modules share. Header-only, no
  `src/`
- `tests/` one doctest executable (`numerixx_tests`), with standalone Boost.Multiprecision for the multiprecision
  cases; a new module's test files and test cases carry its prefix (`test_roots_*.cpp`, `roots:*`)
- `demo/` one demo program per module (`NUMERIXX_BUILD_DEMOS`, on when top level), e.g.
  `build/<preset>/demo/numerixx_deriv_demo`
- `cmake/CPM.cmake` fetches the test dependencies; the library itself has none so far (small header-only utility
  libraries are allowed: Dependencies, below)
- `CMakePresets.json` one preset per toolchain, used locally and in CI (`.github/workflows/ci.yml`)
- `.planning/` the plan and the work's state (GSD, above), and reports in `.planning/reports/`; the project root
  holds only `README.md`, `CLAUDE.md` and the build files. `docs/design.md` the decisions for every module;
  `docs/<module>/` per module (above), with its walkthrough of the header (`WALKTHROUGH.md`) and its studies
- `.planning/research/` research briefs and source checks (`zotero-researcher`), git-ignored because they quote the
  sources; what is worth keeping goes into a module's `design.md` with its citation, and the work into
  `docs/references.bib`. Research folder: `.planning/research/`.
- `.planning/capabilities/numerixx-research/` the GSD capability that brings the research into GSD's phases: a
  Zotero-first brief by `zotero-researcher` at `discuss:pre`, citation rules for the researcher, planner and checker
  at `plan:pre`, a source check at `verify:pre`, the sources for cross-AI reviewers at `review:pre` (its fragments
  say what each does). GSD loads it from `.gsd/` (git-ignored) only with the user's consent: after editing it, and
  once on each machine, run `node ~/.claude/gsd-core/bin/gsd-tools.cjs capability install
  ./.planning/capabilities/numerixx-research --scope project --yes`; check with `gsd-tools capability list`.
- `.claude/skills/` the project skills GSD's agents read: `numerixx-phase` (how a phase runs under GSD: the API
  first, a plan per step, the close) and `numerixx-toolchains` (the five-toolchain check and its pitfalls);
  `.planning/scripts/` their scripts: `test.sh` (GSD's test gate, GCC), `check-toolchains.sh` (every toolchain the
  machine has), `msvc.bat` (one MSVC preset inside the MSVC environment)
- `docs/Doxyfile` the API documentation settings, used by the docs targets in `docs/CMakeLists.txt`
- `docs/sphinx/` the user manual, built as a site (root `index.md`) and a PDF (root `manual.md`), so worded for both,
  organised by module (`roots/`, `deriv/`, each with its overview, tutorial, guide pages and reference;
  `getting-started.md`, `basics.md` and `core.md` beside them; MyST pages; Breathe directives only on the reference
  pages), with `conf.py`, the local extensions `_ext/numerixx_breathe.py` (the Breathe patch and the checks) and
  `_ext/numerixx_latex.py` (the PDF's writer, and its check that code fits the PDF: 115 columns, 122 in the
  reference), the pinned `requirements.txt`, and the logo's files in `_static/`, written by `make_logo.py`
  (`uv run docs/sphinx/make_logo.py`); a page shows code only from `docs/sphinx/examples/`, programs built and
  run as tests (`numerixx_docs_example_<name>`, a glob in `tests/CMakeLists.txt`), each checking its page's claims and
  comparing the output the page quotes, held in a raw string, with what it printed (`examples/printed.hpp`);
  figures drawn by matplotlib from `plots/*.py`, with data an example program checks (`docs/CLAUDE.md` says how);
  its rules (brevity, budgets, figures), roles (the `docs-*` agents) and process are in `docs/sphinx/CLAUDE.md`
- `docs/deriv-book/` the book on `nxx::deriv` (LaTeX): its own `CLAUDE.md` holds its rules, roles and process; its
  examples build as tests (`NUMERIXX_BUILD_BOOK`), its PDF is the target `numerixx_book`. It is to become the general
  book *Numerical Methods with Numerixx*, a part per module (Milestone 5); what goes in the book and what in the
  manual is in `docs/design.md`, Documentation

## Build and test

Run from the project root, with `CPM_SOURCE_CACHE=C:/cpm` in the environment (a long path loses files to MAX_PATH).
Presets: `clang-cl`, `cl`, `gcc`, `clang`, `emscripten`; each builds Debug into `build/<preset>`.
- Configure: `cmake --preset <preset>`
- Build: `cmake --build --preset <preset>`. Every preset but `clang-cl` compiles through ccache where CMake finds it
  (`NUMERIXX_CCACHE`, on at top level; MSVC's debug information then goes into the objects, `/Z7`), locally and in
  CI, where each job keeps its cache between runs; a clean rebuild of unchanged files takes seconds. Not `clang-cl`:
  ccache does not keep its dependency files, so Ninja would miss header changes (`CMakeLists.txt`).
- Run affected tests: `build/<preset>/tests/numerixx_tests --test-case="roots:*"` (the module's prefixes, above)
- Full suite: `ctest --preset <preset>`
- Lint: `cmake --build --preset <preset> --target lint` runs clang-tidy and cppcheck on the files changed against HEAD
  (`.clang-tidy`, `cmake/lint.py`; the `cpp-analysis` skill says how to triage and suppress). A Claude Code Stop hook
  (`.claude/settings.json`) runs it on `build/clang-cl` when an agent finishes, and keeps it working while a changed
  file has findings. `lint_full` (every unit; about 90 s) and `lint_cppcheck` (cppcheck alone) check everything; both
  pass with no finding, and the check before a push runs them (`lint_full` on clang-cl, `lint_cppcheck` on every other
  preset, for the code's compiler- and platform-specific branches). `lint_release` adds the Clang Static Analyzer
  (about 10 minutes, on clang-cl) and runs before a release only.
- Docs: `cmake --build --preset <preset> --target numerixx_docs` writes the Sphinx site to
  `build/<preset>/docs/public/html` and the PDF manual's LaTeX to `build/<preset>/docs/public/latex` (Doxygen XML,
  then Sphinx with Breathe and MyST through `uv run` with `docs/sphinx/requirements.txt`; the PDF's root is
  `manual.md`, under `-t pdf`); a Doxygen or Sphinx warning, or a failed check in `docs/sphinx/conf.py` or
  `_ext/numerixx_breathe.py`, fails it. `numerixx_docs_pdf`, where latexmk is found, compiles the PDF to
  `build/<preset>/docs/public/pdf/numerixx.pdf`, with the deriv book's released PDF beside it.
  It needs uv and Doxygen 1.18 or later (in `C:/Program Files/doxygen/bin`; a build directory configured earlier may
  have cached Strawberry Perl's 1.10: pass `-DDOXYGEN_EXECUTABLE`). `numerixx_docs_internal` writes Doxygen's HTML
  with the `detail` namespaces to `build/<preset>/docs/internal/html`, with Doxygen 1.10 or later.
  `numerixx_docs_all` builds the whole documentation: these, and the deriv book (`numerixx_book`) where latexmk is
  found.
- `clang-cl` and `cl` need the MSVC environment, which the agent's shell lacks: run them from a batch file that first
  calls `"C:\Program Files\Microsoft Visual Studio\18\Community\VC\Auxiliary\Build\vcvars64.bat"`.
- `g++` on PATH is Strawberry Perl's; configure `gcc` with `-DCMAKE_CXX_COMPILER=C:/Toolchains/GCC16/bin/g++.exe` and
  put `C:/Toolchains/GCC16/bin` first on PATH.
- `emscripten` needs `EMSDK` set: source `C:/Toolchains/emsdk/emsdk_env.sh` first. The tests run under node.
- WSL (openSUSE Tumbleweed) has GCC 16 and Clang 23. Build there from a copy of the tracked and new files (a tar of
  `git ls-files` and `git ls-files --others --exclude-standard`), not from `/mnt/c`: `build/<preset>` would clash
  with the Windows builds, and the untracked CLion build folders are gigabytes.
- In a GitHub Codespace (`.devcontainer/`, the image of CI's gcc job): Linux with GCC 16, Clang 22 with libc++ (its
  default there, so `cmake --preset clang` needs no flags), CMake, Ninja, ccache, `gh`, Claude Code, the Codex CLI
  (its sandbox works there: the container runs without Docker's seccomp filter), Doxygen 1.18, uv and a minimal TeX
  Live 2025 for `numerixx_docs_pdf` (not the book), with `CPM_SOURCE_CACHE` set. The `gcc` and
  `clang` presets and the docs targets build there; `cl`, `clang-cl` and `emscripten` do not, so the five-toolchain
  check before a push still runs locally.
- Primary toolchain: clang-cl + MSVC STL, x64. Also must build with MSVC `cl`, GCC and Clang (MinGW and WSL), and
  Emscripten.

## Project-specific constraints

- **Workflow.** Work happens on `dev`, through GSD's phase workflow (`/gsd-discuss-phase`, `/gsd-plan-phase`,
  `/gsd-execute-phase`, `/gsd-verify-work`; `/gsd-progress` says where the work stands). GSD commits locally on `dev`
  as it works; a push needs the user's approval and all five toolchains (D5). A PR to `master` is opened only when the
  user asks. One small step at a time, and the user decides the next one. Since the
  library is header-only, every step changes the public API: propose its API before writing it, as
  `docs/<module>/PHASE<n>_API.md`, reviewed by `numerics-reviewer`, `simplicity-critic` and `usage-sketcher` before it
  goes to the user. Before pushing, build and test on all five toolchains
  (`sh .planning/scripts/check-toolchains.sh`); after pushing, check CI
  (`gh run list --workflow ci.yml --branch dev`). CI runs clang-cl only on pull requests, `master` and manual runs
  (`gh workflow run ci.yml --ref dev`), so build it locally before a push.
- **Independent review at the end of each phase.** After the phase's implementation is committed and CI passes, run a
  second-opinion review by another model with the OpenAI Codex CLI, read-only, on the phase's commit:
  `codex exec -s read-only --ephemeral --color never -o <scratchpad>/codex_review.md "<prompt>"` from the project
  root, with a prompt that names the commit, the spec (`docs/<module>/PHASE<n>_API.md`), `docs/design.md`, the
  module's `design.md` and the rules here, and asks for ranked findings, each with a file, line, counterexample or
  derivation, plus what was found correct. Reproduce every finding before acting on it, propose the fixes to
  `include/` to the user before making them, and record the adopted ones in the phase's API document. (deriv Phase 4:
  three edge cases our own reviews had missed.)
- **Licensing.** Code may come only from Numerixx 1.x and Boost.Math (BSL-1.0; keep its notice). Never use GSL or
  other GPL, LGPL or AGPL code, Numerical Recipes listings, or code without a licence. Implement algorithms from the
  papers and textbooks, and do not read GSL source.
- **Dependencies.** The library may depend on a small header-only utility library, such as Fahller's `strong_type`
  (https://github.com/rollbear/strong_type): a permissive licence (BSL-1.0, MIT, BSD), no dependencies of its own,
  pinned to an exact tag and fetched by CPM, and building on all five toolchains, Emscripten included. Users of
  Numerixx then get it too, so adding one is proposed with the phase's API and recorded as a decision (D10).
  Depending on a library is not copying its code: the licensing rule above still governs copied code.
- **Errors.** Numerixx throws nothing of its own and catches nothing: run-time failures, a bad argument included,
  return `std::expected`, and an exception from fn or T passes through unchanged (`docs/design.md`). No `noexcept`
  on code that calls fn or T's operations. Stricter than the general rule for libraries (D9).
- **User types.** Algorithms take any `nxx::real`, such as Boost.Multiprecision types. Algorithm code uses only
  `+ - * /`, comparisons and the `nxx::math` helpers; write `T(1)`, never a `double` literal; never `auto` on an
  arithmetic expression (Boost's expression templates).
- **Emscripten.** Everything must build there: no threads, stack traces or other platform facilities.
- **Naming.** Functions, concepts and enumerations follow the standard library (`derivative`, `isfinite`, `real`,
  `error::non_finite`). Classes and class templates, meaning types that can have member functions, are PascalCase
  (`Central<P>`, `Estimate<T>`). No digits in a class name where a template parameter belongs (`Central<4>`, not
  `Central4`).
- **Callbacks** are named `fn`. Qualify internal calls (`nxx::math::...`, `nxx::deriv::...`, `nxx::roots::...`) so
  user types cannot hijack them by ADL.
- **Tests.** Reference values come from closed forms or independent high-precision sources, never from Numerixx
  itself; each tolerance is justified by an error estimate in a comment. One exception: a bound on the quality of a
  result for which no independent value exists, such as Ridders' error estimate in a multiprecision type whose guard
  digits no prototype models, may be a regression baseline from a recorded run of Numerixx. It is labelled as such in
  the test, with the commit it came from, and never replaces the correctness check against a closed form.
- **Generality.** Justify features on general numerical grounds; do not name downstream projects in code, docs or
  commits.

## Lessons learned

- None yet.
