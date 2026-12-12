#!/usr/bin/env sh
# The test gate GSD runs after each plan (workflow.test_command): the gcc preset, built and tested in full.
# The five-toolchain check before a push stays a separate step (CLAUDE.md, Workflow).
set -e
# On the Windows machine g++ on PATH is Strawberry Perl's and the CPM cache needs a short path (CLAUDE.md, Build).
if [ -d /c/Toolchains/GCC16/bin ]; then
  PATH="/c/Toolchains/GCC16/bin:$PATH"
  CPM_SOURCE_CACHE="${CPM_SOURCE_CACHE:-C:/cpm}"
  export PATH CPM_SOURCE_CACHE
fi
cmake --build --preset gcc
ctest --preset gcc
