# C++23 and C++26 feature support on the five toolchains (2026-12-13)

A throwaway spike (`spike` agent, in the session scratchpad, not in the repository) compiled and ran one small
program per feature on each toolchain, with the presets' standard (C++23; `/std:c++latest` on cl) and the warning
flags of `tests/CMakeLists.txt` (`/W4 /WX /permissive-`; `-Wall -Wextra -Wpedantic -Wshadow -Wconversion
-Wsign-conversion -Werror`). It settles from real builds what the C++ design guide's briefs had taken from
cppreference and libc++'s status page. Each program printed its feature-test macro.

## Toolchains

| Toolchain | Compiler | Standard library |
|---|---|---|
| clang-cl | clang 22.1.3 (bundled with VS 18) | MSVC STL 145 |
| cl | MSVC 19.52.37032 | MSVC STL 145 |
| gcc | g++ 16.1.0 (C:/Toolchains/GCC16) | libstdc++ 16 |
| clang | clang 22.1.8 (llvm-mingw, C:/Toolchains/LLVM22) | libc++ 22.1.8 (its config forces it) |
| emscripten | emcc 6.0.13 (clang 24 front end) | libc++ 22.1.8 |
| WSL clang (extra) | clang 23.1.7 (openSUSE) | libstdc++ 16 |

The `clang` preset uses libc++, not libstdc++. In WSL the libc++ runtime is installed but not its headers.

## Results at C++23

B: builds, its checks pass, it runs. X: does not build. The macro value follows; "undef": not defined.

| Feature | clang-cl | cl | gcc | clang | emscripten |
|---|---|---|---|---|---|
| `std::move_only_function` | B 202110 | B 202110 | B 202110 | X undef | X undef |
| `std::generator` | B 202207 | B 202207 | B 202207 | X undef | X undef |
| deducing `this` | B 202110 | B 202110 | B 202110 | B 202110 | B 202110 |
| P2647 (`static constexpr` local) | B 202211 | B 202002 | B 202211 | B 202211 | B 202211 |
| P2448 (relaxed constexpr) | B 202211 | B 202002 | B 202211 | B 202211 | B 202211 |
| `ranges::fold_left` | B 202207 | B 202207 | B 202207 | B undef | B undef |
| `ranges::to` | B 202202 | B 202202 | B 202202 | B 202202 | B 202202 |
| `expected` monadic operations | B 202211 | B 202211 | B 202211 | B 202211 | B 202211 |
| `if consteval` | B 202106 | B 202106 | B 202106 | B 202106 | B 202106 |
| `std::function_ref` (C++26) | X | X | X | X | X |
| `std::copyable_function` (C++26) | X | X | X | X | X |

WSL clang 23 with libstdc++ 16 builds everything libstdc++ does. At C++26 (`-std=gnu++26`), `function_ref` and
`copyable_function` build on libstdc++ 16 only (GCC and WSL clang); libc++ 22 and the MSVC STL lack them.

## Conclusions

- libc++ 22 lacks `std::move_only_function` and `std::generator`: a rule relying on either breaks the `clang` and
  `emscripten` presets.
- Deducing `this`, `ranges::to`, the monadic operations of `expected` and `if consteval` work everywhere.
- Detect features by compiling, not by macro: libc++ defines no `__cpp_lib_ranges_fold` although `fold_left`
  works, and MSVC 19.52 reports `__cpp_constexpr` as 202002L although P2647 and P2448 work.
- `function_ref` and `copyable_function` are C++26 and libstdc++ only for now.

## Notes for the next spike

- `emsdk_env.sh` must be sourced in the same shell (not through a pipe), with `EMSDK_PYTHON` pointing at a real
  Python, since the Microsoft Store alias comes first on PATH; emsdk's own node (24.19) rather than the node on
  PATH (26).
- `vcvars64.bat` prints "vswhere.exe is not recognized", which is harmless.
