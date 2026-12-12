### Division of research (Numerixx)

The mathematics was researched before the discussion. Read the briefs that CONTEXT.md lists among its canonical refs
(`.planning/research/<NN>-*.md`) and do not repeat their literature search. Research the implementation instead:
C++23 features and their support on clang-cl with the MSVC STL, MSVC `cl`, GCC, Clang and Emscripten; how
Boost.Multiprecision behaves (expression templates, `cpp_bin_float`, `cpp_dec_float`); the patterns the existing
headers and `tests/` already use. If you find something about the mathematics that the brief lacks, report it as a
gap with its source, not as a decision.

Licensing: never read or reproduce code from GSL or other GPL, LGPL or AGPL sources, Numerical Recipes listings or
unlicensed code. Boost.Math (BSL-1.0) may be read and adapted, keeping its notice.
