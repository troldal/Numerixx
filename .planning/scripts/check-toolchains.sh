#!/usr/bin/env sh
# The five-toolchain check before a push (CLAUDE.md, Workflow; D5): builds and tests every preset this machine has.
# Usage: sh .planning/scripts/check-toolchains.sh [ctest -R regex]    (no regex: the full suite)
# One line per toolchain, its log in build/check-<preset>.log; exits non-zero if any toolchain that ran failed.
cd "$(dirname "$0")/../.." || exit 2
regex="$1"
status=0
mkdir -p build
[ -d "/c/Program Files/CMake/bin" ] && PATH="/c/Program Files/CMake/bin:$PATH"   # Strawberry Perl's cmake is older
[ -d /c/Toolchains ] && CPM_SOURCE_CACHE="${CPM_SOURCE_CACHE:-C:/cpm}"            # MAX_PATH: a short cache path
export PATH CPM_SOURCE_CACHE

# --no-tests=error: a regex that matches nothing is a failure, not a silent pass
tests() { if [ -n "$regex" ]; then ctest --preset "$1" --no-tests=error -R "$regex"; else ctest --preset "$1"; fi; }
configured() { p=$1; shift; [ -f "build/$p/CMakeCache.txt" ] || cmake --preset "$p" "$@"; }

gcc_check() (
  [ -d /c/Toolchains/GCC16/bin ] && PATH="/c/Toolchains/GCC16/bin:$PATH"   # g++ on PATH is Strawberry Perl's
  if [ -d /c/Toolchains/GCC16/bin ]; then configured gcc -DCMAKE_CXX_COMPILER=C:/Toolchains/GCC16/bin/g++.exe
  else configured gcc; fi && cmake --build --preset gcc && tests gcc
)
clang_check() (
  [ -d /c/Toolchains/LLVM22/bin ] && PATH="/c/Toolchains/LLVM22/bin:$PATH"
  configured clang && cmake --build --preset clang && tests clang
)
emscripten_check() (
  . "${EMSDK:-/c/Toolchains/emsdk}/emsdk_env.sh" >/dev/null 2>&1 || exit 1
  configured emscripten && cmake --build --preset emscripten && tests emscripten
)
msvc_check() { cmd //c "$(cygpath -w .planning/scripts/msvc.bat)" "$1" "$regex"; }

run() {
  name=$1; shift
  if "$@" >"build/check-$name.log" 2>&1; then
    echo "$name: pass ($(grep -E 'tests passed' "build/check-$name.log" | tail -1))"
  else
    echo "$name: FAIL (build/check-$name.log)"; status=1
  fi
}

run gcc gcc_check
run clang clang_check
if [ -n "$EMSDK" ] || [ -f /c/Toolchains/emsdk/emsdk_env.sh ]; then run emscripten emscripten_check
else echo "emscripten: skipped (no emsdk on this machine)"; fi
vcvars="/c/Program Files/Microsoft Visual Studio/18/Community/VC/Auxiliary/Build/vcvars64.bat"
if command -v cmd >/dev/null 2>&1 && [ -f "$vcvars" ]; then
  run cl msvc_check cl
  run clang-cl msvc_check clang-cl
else
  echo "cl, clang-cl: skipped (no MSVC on this machine; the check before a push runs on the Windows machine)"
fi
exit $status
