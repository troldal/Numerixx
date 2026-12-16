---
name: numerixx-toolchains
description: Build and test Numerixx on its five toolchains (clang-cl, cl, gcc, clang, emscripten) with the project's scripts, and the local pitfalls that break them. Use before any push, at the close of a phase, when a toolchain fails, or when a task needs a build outside GCC.
---

# The five toolchains

## Commands

- **All toolchains this machine has:** `sh .planning/scripts/check-toolchains.sh [regex]`. Without a regex it runs the
  full suite and the static analysis (`lint_full` on clang-cl, `lint_cppcheck` on the others, a line each); with one,
  `ctest -R` on the CTest names (for example `numerixx_docs_example_roots`) and no analysis. One line per toolchain,
  its log in `build/check-<preset>.log`; the exit status is non-zero if any toolchain or analysis that ran failed.
- **Before a release** (a milestone's close), also the Clang Static Analyzer, about 10 minutes, which the check
  before a push leaves out: from Git Bash, `cmd //c "$(cygpath -w .planning/scripts/msvc.bat)" clang-cl lint
  lint_release`. It
  configures a preset that has no build folder yet. On Linux (WSL, a Codespace) only gcc and clang run, and
  emscripten where `EMSDK` is set: the full check before a push runs on the Windows machine.
- **One MSVC preset** (it calls `vcvars64.bat` first, which the shell lacks): from Git Bash,
  `cmd //c "$(cygpath -w .planning/scripts/msvc.bat)" <cl|clang-cl> [regex|""] [fresh]`.
- **GCC alone**, the GSD test gate: `sh .planning/scripts/test.sh`.
- **The docs:** `cmake --build --preset gcc --target numerixx_docs` (see `CLAUDE.md`, Build and test).
- **After a push:** `gh run list --workflow ci.yml --branch dev`, and only that push's run. CI does not run clang-cl
  on pushes to `dev`; the local check covers it.

## Pitfalls on the Windows machine

- **A Visual Studio update** can remove the MSVC version a build folder cached; ccache then fails with
  `execute_noreturn of ...\cl.exe failed`. Run `msvc.bat <preset> "" fresh` to reconfigure. (2026-12-12: 14.51 gave
  way to 14.52.)
- **The docs build** cannot reach PyPI through Avast's TLS inspection: set `UV_SYSTEM_CERTS=1`.
- **`g++` and `cmake` on PATH are Strawberry Perl's**: the scripts put `C:/Toolchains/GCC16/bin` and
  `C:/Program Files/CMake/bin` first.
- **So is a cppcheck 2.14**, after `C:/Program Files/Cppcheck` on PATH. The lint targets take the first cppcheck on
  PATH and stop if it is older than 2.22; set `CPPCHECK` to the right one if the order changes.
- **A long path loses files** (MAX_PATH): keep `CPM_SOURCE_CACHE=C:/cpm`.
- **WSL** builds from a copy of the tracked and new files, never from `/mnt/c` (`CLAUDE.md`, Build and test).
