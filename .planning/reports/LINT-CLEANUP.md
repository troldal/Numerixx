# Static-analysis cleanup (2026-12-14)

A one-off cleanup of the findings that `lint_full` (clang-tidy with `clang-analyzer-*`, and cppcheck) reports, so that
the full check can join the check before a push. Baseline at bb52153, `build/clang-cl`: 2133 findings (include 247,
tests 1083, demo 92, docs/sphinx/examples 508, docs/deriv-book 203). cppcheck on the gcc, clang, emscripten and cl
compile databases found nothing that clang-cl's run did not.

## Step 1: `include/` (247 findings; proposal)

Fixed where the finding is right; suppressed inline with the check and a reason where it is a false positive or
conflicts with the project's rules. After the step, `lint` on `build/clang-cl` reports nothing, and cppcheck on the
other four presets reports nothing in `include/`.

### `math.hpp` (1 finding)

- cppcheck `duplicateExpression` on `x == x` in `isfinite`: the NaN test, which must stay constexpr. Suppressed; the
  bare `// NOLINT` on that line (which silenced every check) became `NOLINTNEXTLINE(misc-redundant-expression,
  readability-redundant-parentheses)`.

### `deriv.hpp` (29 findings)

Fixed:
- `performance-no-automatic-move` (6): returned locals are no longer `const` (A12).
- `readability-named-parameter` (4): the tag parameters of `make_table` and `DerivativeOf`'s `in_place_t` are named
  in comments.
- `useStlAlgorithm`, `readability-use-anyofallof`, `readability-avoid-nested-conditional-operator` (4): the raw
  loops are `std::accumulate` (`largest_weight_integer`, the weight sum in `ridders_level`) and `std::ranges::find`
  (`needs_f0`); `<algorithm>` is included.
- `redundantInitialization` (1): `weighted_sum`'s `fk` is initialised once. `xk` is now formed for the cached node
  too (a copy of `x`, once per call).
- `readability-function-cognitive-complexity` on `ridders_level`: gone with the loop above.

Suppressed:
- `readability-redundant-parentheses` (9): `(std::numeric_limits<T>::max)()`, which stops a `max` macro
  (`<windows.h>`).
- `readability-function-cognitive-complexity` (2): `stencil_derivative` (one branch per kind of rule, chosen at
  compile time) and `ridders` (its refactor is Phase 10.2).
- cppcheck `uninitMemberVarNoCtor` on `Estimate::value`: `nxx::real` does not require a default constructor, so
  `T value{}` does not compile for the test types without one (tried).
- cppcheck `shadowVariable` in `ridders`: a false positive; the "outer variable" is a global `exact` in
  `docs/deriv-book/code/07-using-constexpr.cpp`, a unit that includes the header.

### `roots.hpp` (101 findings)

Fixed:
- `performance-no-automatic-move` (29): returned locals are no longer `const`.
- `readability-named-parameter` (12): unused parameters named in comments (`F & /*fn*/`, `/*tolerance*/`,
  `/*indices*/`).
- `modernize-use-nodiscard` (3): `Tolerance::at` (public) and `values`.
- `readability-avoid-nested-conditional-operator` (3): a new `detail::at_least(step, tol, upward)` (the step, or tol
  in the given direction) replaces the three nested conditionals, and also forms Brent's next point.
- `redundantInitialization` (3): Brent's `p` and `q` come from a new `detail::interpolation` (the secant or inverse
  quadratic step, the same operations); `next` from `at_least`.
- `shadowFunction` (2): locals renamed (`wide` to `huge`, `difference` to `df`).
- `readability-redundant-casting`, `modernize-avoid-c-style-cast` (5 of 7): the casts around `numeric_limits`
  calls, which already return T, are gone from `Criteria`'s defaults.
- `readability-redundant-typename` (2), `cppcoreguidelines-rvalue-reference-param-not-moved` (1: `std::move(o)
  .callable`).
- A line of 122 columns in `inverse_cubic`, from before, now wraps.

Suppressed:
- cppcheck `functionStatic` (10): `start` and `advance` of the methods; the method concepts call them on an object.
- `readability-function-cognitive-complexity` (5): `distance_bound`, `newton_quadratic`, `safeguarded_advance`,
  `run`, `outward`; a backlog entry lists them (ROADMAP, Design-guide conformance).
- `readability-redundant-parentheses` (3): the `max` macro.
- `cppcoreguidelines-avoid-const-or-ref-data-members` (1): `Observed::method`, a reference so that a method that
  cannot be copied can be observed; its cppcheck suppression now has the `; reason` form.
- `modernize-avoid-c-style-cast` (1): `T(T(2) * epsilon)` in `Criteria`, the project's `T(...)` form.
- cppcheck `knownConditionTrueFalse` (1): `radix == 2` is not always true for a user type.
- cppcheck `redundantInitialization` (1): `distance_bound`'s `distance`, since T need not be default constructible.

### `quadrature.hpp` (116 findings)

Fixed:
- `modernize-use-nodiscard` (14): `Sum::value`, `Interval::point`, `term`, `checked_term`, and the table accessors.
- `performance-no-automatic-move` (10), `performance-unnecessary-copy-initialization` (6): non-const returned
  locals; references to values held in an optional.
- `modernize-use-auto` (9): `auto const u = static_cast<std::size_t>(i)`; one became `static_cast<std::size_t>(k) + 1`
  after `bugprone-misplaced-widening-cast`.
- `readability-avoid-nested-conditional-operator` (7): `Interval::point` with an `if`; in `exp_sinh_start`, the
  mapping, the origin and the centre come from small lambdas (the centre as an optional, empty where no point lies
  strictly inside), with the same results.
- `cppcoreguidelines-use-default-member-init` (6), `readability-redundant-member-init` (3): `KronrodState`'s members
  have default initialisers, and its constructor sets only the rule, the cap, `running` and `least`.
- `readability-redundant-typename` (4), `shadowFunction` (2: `fits` to `in_range`, and the `fits` of
  `exp_sinh_start` is gone), `cppcoreguidelines-rvalue-reference-param-not-moved` (1).
- `readability-redundant-parentheses` on `return (fn);` in `as_object`: `decltype(fn)` is already `F &`.

Suppressed:
- `readability-redundant-parentheses` (19): the `max` and `min` macros.
- `readability-function-cognitive-complexity` (11): `bracketed_zero`, and the tanh-sinh and exp-sinh functions and
  lambdas (backlog entry).
- cppcheck `functionStatic` (8): `start`, `advance`, `settle` of Romberg, GaussKronrod and TanhSinh.
- `modernize-avoid-c-style-cast` (2): `T abs_tol = T(0)`, `T attainable = T(0)` in public options, the `T(...)`
  form.
- `readability-redundant-casting` (1): `static_cast<int>(std::bit_width(n))`; before LWG 3656 `bit_width` returns
  the argument's type.
- `bugprone-std-namespace-modification` and its alias `cert-dcl58-cpp` (1): the `std::formatter` specialisation for
  `Failure<T>`.
- cppcheck `duplicateExpression` (1): `is_nan`'s `x == x`; the existing `NOLINT` got a reason.
- `cppcoreguidelines-avoid-const-or-ref-data-members` (1): `Observed::method`, as in roots.

### Verified

`lint` on `build/clang-cl`: no findings in the four headers. cppcheck on gcc, clang, emscripten and cl: none in
`include/`. The five toolchains: 74 of 74 tests on each (the first run caught a C compound literal,
`(long long){ ... }`, which only clang-cl accepted; now a `static_cast`).

### Public API changes

`[[nodiscard]]` on `roots::Tolerance::at`, `quadrature`'s `Interval` and table accessors (all `detail` but `at`);
`Estimate` unchanged; `KronrodState` (detail) has default member initialisers. No signature or behaviour change.

## Candidate project-wide changes

Adopted by the user on 2026-12-14: 1 and 4 (`.clang-tidy`, CheckOptions). With them, the 31 parentheses
suppressions in `include/` went, and so did the complexity suppressions of `bracketed_zero` and
`safeguarded_advance`, which ignoring `assert` brings under 25. Not made: 2 and 3.

1. `readability-redundant-parentheses`: set `CheckOptions: readability-redundant-parentheses.AllowedDecls` to
   `std::max;std::min;std::numeric_limits<.*>::max;std::numeric_limits<.*>::min` (a regex; tested). The parentheses
   stop a `max` or `min` macro from `<windows.h>`; the option would replace 32 inline suppressions in `include/`.
2. `modernize-avoid-c-style-cast` reports `T(0)` and `T(2)`, the project's form for user types (CLAUDE.md), where a
   class template's member initialiser is instantiated (3 in `include/`).
3. cppcheck `functionStatic` on a method's `start`, `advance` and `settle`, which the method concepts call on an
   object (18 in `include/`).
4. `readability-function-cognitive-complexity`: `IgnoreMacros: true`. doctest's `CHECK` and `REQUIRE` expand to
   branches; with the option, two test files sampled drop from 12 findings to none, and `include/` (no macros) keeps
   its 18. Without it, step 2 adds about 98 inline suppressions to test cases.

## LLVM 23 (2026-12-14)

CLion bundles clang-tidy 23.1, which runs checks clang-tidy 22 lacks, so the editor showed findings the gate did not.
The user installed llvm-mingw 20261202 (LLVM 23.1.7, ucrt-x86_64) at `C:/Toolchains/LLVM23`; `check-toolchains.sh`
and every build folder use it (the `clang` preset's compiler and `CLANG_TIDY_EXE`). The five toolchains pass with
Clang 23. New baseline, `lint_full` on `build/clang-cl` with clang-tidy 23 and options 1 and 4: 2013 findings
(include 38, tests 1119, demo 92, docs/sphinx/examples 557, docs/deriv-book 207).

Options adopted by the user (`.clang-tidy`):
- `readability-trailing-comma` excluded: style with no defect behind it (154 findings).
- `bugprone-signed-bitwise.IgnorePositiveIntegerLiterals: true`: `1 << k` is well defined; shifts of variables are
  still reported.
- `readability-simplify-boolean-expr.SimplifyDeMorgan: false`: `!(a < x && x < b)` reads as "not strictly inside"
  (189 findings, none in `include/`).

`include/` after LLVM 23 (with CLion's own findings in `quadrature.hpp`):
- Fixed: designated initialisers for `Piece` and the two `Sample`s; `in_range` initialised once; two empty lambda
  parameter lists (`[&] -> T {`); `std::move(tiny)` in `distance_bound`.
- Suppressed: `readability-redundant-typename` on three lambda parameters, where `typename` is back because CLion's
  engine requires it; `readability-trivial-switch` on `deriv`'s one-case switch (one case per enumerator, so that
  `-Wswitch` warns about a new one); `cppcoreguidelines-explicit-constructor` and its alias on `Estimate`'s implicit
  conversion (user decision, `docs/deriv/design.md`); `bugprone-signed-bitwise` on four shifts of non-negative `int`s;
  cppcheck `unusedStructMember` on the two `infinite_ends`, read by `takes_infinite_ends` (CLion's cppcheck needs
  `--inline-suppr` to honour it).

## Step 2: tests

- `precision_warning.cpp` (66a4efe), deriv and math tests (daee433), roots tests (a15f391).
- `modernize-use-std-numbers` is wrong for `long double` on libc++: its `<numbers>` (line 132 in LLVM 23) defines
  every `*_v<T>` from a `double` literal, so `sqrt2_v<long double>` has double precision. The swap failed the
  `long double` static_asserts on the `clang` and `emscripten` presets (MSVC's `long double` is `double`, so
  clang-tidy on clang-cl sees no difference). The `long double` literals stay, suppressed with that reason.
- Hook mode reports the deprecation errors of `precision_warning.cpp`'s `warns_step` and `warns_default`
  configurations, which are built to fail; a compiler error cannot be suppressed inline, and full mode does not report
  them. Candidate change to `lint.py` (not made): skip the compile commands of targets built to fail.

- Quadrature tests and their helpers (00dcc42). `std::array` in place of C arrays brought `-Wsign-conversion` on an
  `int` index (gcc, clang, emscripten); `Counted<std::decay_t<F>>`, since a default member initialiser makes
  `Counted<double(double)>` ill-formed.

## Suppressions on the flagged line (2026-12-14)

The cpp-analysis skill now puts a suppression on the flagged line as a trailing comment (no `NOLINTNEXTLINE`),
cppcheck's first when both tools flag the line, with a reason only where the code and the check name do not show why.
`tests/` was converted (d560e5a for deriv, math and roots; 00dcc42 for quadrature); `include/` is the user's.

- `.clang-format` has `ColumnLimit: 0` (e2cf997): clang-format counts a trailing comment in the line length, and no
  option excludes it; `CommentPragmas` only keeps the comment whole, while the code is still rewrapped around it and
  the comment can end up on another line. Code stays within 120 columns, wrapped by hand; only a trailing suppression
  may run past it (user decision). Side effect: a list split over two lines without one item per line is joined into
  one line, to be wrapped by hand.
- `cmake/lint.py`'s message follows the baseline (e2cf997).
- Reasons kept: false positives that only code elsewhere disproves (`knownConditionTrueFalse`, `legacyUninitvar`),
  members read elsewhere (`unusedStructMember`), libc++'s `long double` constants, constants that only look like
  pi, ln 2 or e, the `{}` that quiets `-Wmissing-field-initializers`, clang's missing deduction from a designator,
  `bugprone-unused-return-value` on calls made for their effect on fn, internal linkage of never-linked functions,
  and the defects under test.

## Step 3: demo/ (2026-12-14)

- About 90 findings (78 in `roots_demo.cpp`, 53 of them designated initialisers; 4c3572c).
  Fixed: designated and default member initialisers; `std::numbers::e` for `std::exp(1.0)` and
  `std::numbers::sqrt2` for its literal; named parameters; the local `kepler` lambdas renamed `kepler_equation`
  (cppcheck `shadowFunction`); `Counted<std::remove_const_t<decltype(f)>>`, since a `const` lambda type made `fn` a
  const member. Two lines over 120 columns from before were wrapped.
- Suppressed: `functionStatic` on the own methods' `start` and `advance` (the protocol calls them on an object);
  `bugprone-unused-return-value` on the `(void)` observer run; `unpreciseMathCall` on roots.hpp's `exp(.) - 1`
  example, with the reason (the subtraction is exact near the root).
- The three demos print the same output as before (compared with the `cl` build of the old sources).

## Step 4: docs/sphinx/examples/ (2026-12-14)

360 findings in full mode (12bf110; configuration 08dd6cd). Code a page shows is the region between a page's
`// <name>` and `// </name>` markers, and the output in the raw strings; a script compared both with HEAD before each
commit, so only approved changes reach the pages.

- Outside the shown code: designated and default member initialisers; `std::numbers` where the value is the same as
  the literal or `std::sqrt` it replaces; `std::ranges::all_of` and `std::adjacent_find` in place of eight loops, each
  lambda keeping the original condition so that a NaN still fails; an integer loop counter in place of a `double`;
  `static_assert` for the constant claims in `roots_restricted_domain` and `roots_other_types`; the cost tables'
  globals replaced by state passed in (`int &failures`, a `Table`); `#ifdef`/`#elifdef`; a duplicate include.
- `docs::capture(argv)` in place of `capture(argv[0])` (also in `docs/CLAUDE.md`): it clears four findings in each of
  the 37 programs (an unnamed parameter, `argv`'s pointee, pointer arithmetic, and cppcheck's `leakReturnValNotUsed`,
  which reads a function that returns `freopen`'s result as an allocator; `capture` now tests it instead).
- Shown code, as approved: `std::numbers` in three places (with `<numbers>` in two include blocks), the pendulum's
  three cases as an if-else, named parameters on the own methods' `start`, and the internal-linkage findings fixed by
  an anonymous namespace outside the markers (no change on the page). `rough-integrands.md` now names
  `std::numbers::sqrt2` as the split point.
- Configuration, as approved: `bugprone-unused-return-value.AllowCastToVoid: true` (the suppressions beside a
  `(void)` removed from tests, demo and examples), `-readability-trivial-switch`, and `docs/sphinx/examples/.clang-tidy`
  leaving out `modernize-use-designated-initializers`, since the pages show `Bracket{1.0, 2.0}` as the headers do.
  `deriv.hpp`'s `NOLINT(readability-trivial-switch)` is now redundant (the user's `include/` work).
- Suppressed: `functionStatic` on the two own methods' `start` (shown; the parameters wrapped so that the line fits
  the PDF's 115 columns); `modernize-use-std-numbers` on the bounds 1.414 < x < 1.415 (shown); the long `main`s
  (`readability-function-cognitive-complexity`, 18); `knownConditionTrueFalse` where fn changes a counter (5) and on
  a check of the libm's `exp`; libc++'s `long double` constant.
- Checks: all five toolchains, 74 of 74; `numerixx_docs` without a warning (the 115-column check included).

## Step 5: docs/deriv-book/ (2026-12-14)

- `tools/generate_data.cpp` (9e606da): `std::format` and `std::println` in place of `snprintf` and `fprintf` (same
  conversions, so the same text), `std::array`/`std::to_array` and `std::span` over `argv` in place of C arrays and
  pointer arithmetic, `std::ranges` algorithms (`sort`, `find`, `all_of`, `copy_if`, `max_element`, `accumulate`),
  designated and default member initialisers, `std::numbers::e`, an iterative `factorial`, `Output const &` where
  nothing is written to it, and the code within 120 columns. Its output is byte-identical to `data/` on GCC and to
  the earlier output on clang-cl. Two `Counted{ fn, &calls }` stay positional: in a function template clang cannot
  deduce `F` from designators, and elsewhere cppcheck then loses that `fn` changes `calls`.
- The examples: `std::numbers` (`e`, `sqrt3`), anonymous namespaces outside the markers, a `bool` initialised by
  its first condition, a cast made explicit, header comments rewrapped.
- Shown code, as approved: one declaration per line in five listings (and the unquoted `noisy-coverage`), and
  `Newton{ .T = T, .steps = steps }`. The book still has 104 pages; chapters 3 and 7 reflow, with the listings whole.
- Suppressed: the fixed seeds of two studies (`bugprone-random-generator-seed` and its two cert aliases: the data
  must be reproducible), the cognitive complexity of six long studies, `Real`'s implicit constructor from `int` (on
  the line: `usertype-type` has markers but no `\snippet`), and the expression-template listing's by-value `dec50`
  and the dangling reference the analyser finds in it, by a `NOLINTBEGIN`/`NOLINTEND` pair outside its markers so
  that the book does not print it (user decision: an exception to the skill's A5).
- Checks: lint on clang-cl and cppcheck on the other four presets clean; the 26 book examples on all five
  toolchains; `numerixx_book` on GCC (`data/` unchanged, `tools/check.py` passes).

## End (2026-12-14)

- `lint_full` on clang-cl: one finding after step 5, the analyser's `StackAddressEscape` in the `et-rule` listing,
  added to that listing's pair (that unit then checked alone). `lint_cppcheck` on gcc, clang, emscripten and cl: one
  finding, `duplicateCondition` in `roots_kepler.cpp`, whose `bracket` and `check` listings each test `r`;
  suppressed on the line above the `check` marker (cppcheck skips the marker comment), so that the manual does not
  print it. Then clean on all four.
- `.planning/scripts/check-toolchains.sh` runs `lint_full` on clang-cl and `lint_cppcheck` on the other presets as
  blocking lines of their own (`build/check-<preset>-lint.log`) when called without a regex, the check before a push;
  a `ctest -R` run skips them. `msvc.bat <preset> lint <target>` builds one lint target in the MSVC environment.
  The root `CLAUDE.md` and the `numerixx-toolchains` skill say so.

### Suppressions added (tests, demo, examples, book; `include/` is the user's)

Net count of check names in suppression comments since bb52153: about 218 names, about 180 lines, since a line both
tools flag or an alias carries two or three names. By check: cppcheck `functionStatic` 38 (members a protocol or
concept calls on an object), `knownConditionTrueFalse` 29 (fn changes a counter the condition reads, or the test
checks a libm), `readability-function-cognitive-complexity` 24 (long `main`s and studies), the explicit-constructor
trio (cppcheck `noExplicitConstructor`, `cppcoreguidelines-` and `misc-explicit-constructor`) 19/17/17 (implicit
conversions under test or on purpose), `modernize-use-std-numbers` 14 (libc++'s `long double` constants, and
constants that only look like pi, ln 2 or e), `bugprone-signed-bitwise` 7, `modernize-use-designated-initializers`
6 (deduction from designators), `readability-convert-member-functions-to-static` 6 and `concurrency-mt-unsafe` 6,
cppcheck `unusedStructMember` 5, and 30 others with four or fewer each.

### Candidate project-wide changes (adopted 2026-12-15, below)

1. Turn off the alias names (`cert-msc32-c`, `cert-msc51-cpp`, `misc-explicit-constructor` and the like) so that
   one canonical name suppresses a finding: clang-tidy 23 reports an aliased check under any of its names, so a
   suppression must list them all.
2. cppcheck `functionStatic` on members the method protocol calls on an object (38 in tests, demo and examples).
3. `modernize-avoid-c-style-cast` on `T(...)`, the project's form for user types (CLAUDE.md).
4. `readability-redundant-member-init`, which asks to drop the `{}` that `-Wmissing-field-initializers` needs.
5. `concurrency-mt-unsafe` in a single-threaded test executable.
6. `bugprone-random-generator-seed` in the book's generator, whose seeds are fixed on purpose.
7. `lint.py`: skip the compile commands of targets built to fail (`precision_warning.cpp`'s configurations).
8. `deriv.hpp`'s `NOLINT(readability-trivial-switch)` is redundant since the check is off (the user's `include/`).
- The five toolchains, full suite: 74 of 74 on each (with the user's uncommitted `include/` work in the tree).

## Project-wide changes (2026-12-15)

The user adopted all eight candidates.

1. Aliases: `cert-*` became `cert-err33-c` alone (every other `cert-*` check is an alias in clang-tidy 23), and the
   twelve `cppcoreguidelines-*` aliases and `performance-faster-string-find` are excluded. `cert-err33-c` stays: its
   list of checked functions, the C library's, is its own. `cert-oop54-cpp`'s stricter default moved to its canonical
   check (`bugprone-unhandled-self-assignment.WarnOnlyIfThisHasSuspiciousField: false`). Two aliases had been running
   checks the configuration excludes: `cert-dcl16-c` (uppercase literal suffixes) and
   `cppcoreguidelines-non-private-member-variables-in-classes`.
2. cppcheck `functionStatic`: `--suppress=functionStatic` in `lint.py` (a concept's member cannot be static, and
   cppcheck cannot tell one from a member that could be). CLion's cppcheck plugin has its own options.
3. `modernize-avoid-c-style-cast` excluded; `cppcoreguidelines-pro-type-cstyle-cast` still reports the C-style casts
   that do harm (`const_cast`, `reinterpret_cast`, a downcast).
4. `readability-redundant-member-init` excluded.
5. `tests/.clang-tidy` leaves out `concurrency-mt-unsafe` (the test executable is single-threaded). clang-tidy takes
   a translation unit's configuration for the headers it includes, so the headers are checked for it only through the
   demo and example units (`lint_full`), not by the hook, which checks a changed header through the tests.
6. `docs/deriv-book/tools/.clang-tidy` leaves out `bugprone-random-generator-seed`.
7. `lint.py` leaves out a compile command that defines `LINT_SKIP`, through a copy of the compile database
   (`<build>/lint-db`); the two precision-warning targets that must fail define it. Full mode had not reported their
   errors only because `--checks=clang-analyzer-*` filters them out, while the hook did. The hook's cache key now
   covers every `.clang-tidy`, not only the root one.
8. `deriv.hpp`'s trivial-switch suppression went; its reason stays as a comment.

The suppressions these make redundant were removed: 96 lines in `include/` (24), tests, demo, the manual's
`roots_method_of_your_own` (its two `start` lines are one line each again, as before step 4) and the book. Alias
names left lists that also name the canonical check.

The first run of the full check with these changes found five cppcheck `passedByValue` findings that the earlier runs
had not reported: `Reference` (24 bytes) by value in `test_ridders.cpp` (four parameters, a line unchanged since
Phase 3) and `test_orders.cpp`. Both now take `Reference const &`. cppcheck reports the line from a fresh cache on the
code of 0dfda85 too, with or without the new options, so it is not a new defect; why the whole-project run of
2026-12-14 left it out was not established. The same run showed that `msvc.bat`'s lint mode lost cmake's exit
status, so `cl-lint` and `clang-cl-lint` printed "pass" over a failure; fixed (`goto lint`, `exit /b %ERRORLEVEL%`)
and checked with a target that fails.

## The analyser before a release only (2026-12-15)

The skill's decision A14: `lint_full` no longer runs `clang-analyzer-*`; `lint_release` (`lint.py --full --analyzer`)
does, before a release. `lint_full` on clang-cl now takes 67 s and passes; the analyser's last run (2026-12-15, every
unit) found nothing, with `test_quadrature_gauss.cpp` checked on its own after a timeout. The check before a push is
unchanged otherwise; `lint_cppcheck` stays on the other presets, since the tests, examples and book have
`_MSC_VER` and `__EMSCRIPTEN__` branches.

