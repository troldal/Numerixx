# Phase 10.2 API proposal: deriv internals in the design guide's form

Status: closed 2026-12-19, the last commit of code 72cd8e7 (Plan 10.2-06; The close). The fixes of the code
review and the source check were added on 2026-12-21 by Plans 10.2-07 to 10.2-09, the last commit of code ba43fd4
(After the close: the code review and the source check; The code review and the source check). Approved by the user on
2026-12-18, Q1 to Q10 as recommended (draft 2), each answer recorded under its question (Questions for the user).
Draft 1's review round (numerics, simplicity) is folded in: findings N1 to N11 and S1 to S10, each adopted or
answered (Decisions from the reviews). Every line number below is of `include/numerixx/deriv.hpp` at commit 4a12dc0
(the header has not changed since c776eeb), unless another file or commit is named.

It builds on:
- **`.planning/reports/DERIV-DESIGN-GUIDE-REVIEW.md`**, findings 5 to 12: `detail::ridders` in E4's form (5),
  returned `const` locals (6), designated initialisers (7), asserts (8), named algorithms and monadic propagation
  (9), `noexcept` and qualified calls (10), property-based tests (11) and the tests' module boundaries (12). The
  review's line numbers are those of 5a31b6d.
- **`10.2-CONTEXT.md`** in the phase directory: the user's decisions D-01 to D-18. They are locked. This document
  specifies them and cites each where it is implemented; where writing it showed that a decision does not hold as
  written, the case is a question for the user (Q2, Q8, Q9, Q10), not a change.
- **`docs/PHASE10.1_API.md`**: the public API of `nxx::deriv` and Behaviour B (the walk before fn, the reasons of a
  Ridders failure), which this phase does not change.
- **`.planning/decisions/2026-12-13.md`**: D9 (no throw, no catch; no `noexcept` on code that calls fn or T) and D10
  (dependencies: none is added here).

## Public API

No public declaration changes. Public here means everything of `nxx::deriv` outside the four `detail` blocks of
`deriv.hpp` (229-353, 512-1928, 1971-2000, 2132-2198), and the two `std::formatter` specialisations (2273 and 2305).
`math.hpp`, `roots.hpp` and `quadrature.hpp` are not edited. The only lines outside `detail` that change are the
include list (27-42): `<cassert>` is added for the asserts of B9 (by Q5's answer `<ranges>` is not added: The
findings).

Each step shows it the same way: its diff against 4a12dc0 (`git diff 4a12dc0 -- include/numerixx/deriv.hpp`)
touches only lines inside the four `detail` blocks and the include list, and the step's SUMMARY says so with the
hunks' line ranges. Every result of every method stays the same bit for bit, and every existing test passes
unchanged (D-18).

What the user's approval of this document covers (D-06, D-07; ROADMAP criterion 1): every change under `include/`
that the document describes, and nothing beyond it. A change that a later step needs beyond the document goes to
the user first, with the reason, before it is made.

## The internal design

This section specifies D-01 to D-05: `detail::ridders` (1691-1851) as one loop over an explicit state, the state's
members, its one action and the action's helpers, the floors, and why the results stay bit for bit.

### The idea and its source (D-02)

A state and one named action that updates it: the idea of the Elm architecture as Lager uses it
(https://sinusoid.es/lager/architecture.html), where a model is changed only by an update function applied to an
action. The idea is taken and the library is not: Lager needs Zug and is built for application state (stores, event
loops, effects), and D10 allows only a small header-only library without dependencies. Unlike Lager's pure
`update(model, action) -> model`, the state here is updated in place through a reference (E5): it holds two rows of
32 `Level<T>`, and a copy per level would cost 64 copies of T, each an allocation-free but long multiprecision copy.
It is the form of quadrature's `RombergState` (quadrature.hpp:1222-1265) with `romberg_advance` (1413-1419), internal
to `ridders()` and not a public protocol: no type or function of it is named outside `detail`.
### The state (D-01, D-03)

Two new `detail` types, placed after `allows_two_levels` (1634-1647) and before `ridders`. The names are working
names, proposed here for the user's approval.

```cpp
// Proposal, not code of the repository.
template<real T>
struct Candidate
{
    T value;    // the entry A[i][j]
    T estimate; // max(change, floor): the estimate the scan compares
    T floor;    // the entry's floor, which the trust test compares
};

template<real T>
struct RiddersState
{
    std::array<Level<T>, ridders_levels> previous; // A[i-1][0..i-1], each with its floor
    std::array<Level<T>, ridders_levels> row;      // A[i][0..i], each with its floor
    T h;                                           // the step of the next level
    std::size_t i = 0;                             // the next level's index in the current tableau
    int budget = ridders_levels;                   // the levels left to attempt
    std::optional<Candidate<T>> best{};            // the current tableau's best entry, if any
    T diagonal = T(0);                             // A[i][i] of the last level formed
    int stall = 0;                                 // levels in a row that improved nothing
    std::optional<Estimate<T>> untrusted{};        // the last result that failed the trust test
};
```

| Member | Type | Replaces (lines of 4a12dc0) | Default member initialiser |
|---|---|---|---|
| `previous` | `std::array<Level<T>, ridders_levels>` | `prev` and `floor_prev` (1717, 1720) | none: named at construction |
| `row` | `std::array<Level<T>, ridders_levels>` | `row` and `floor_row` (1718, 1721) | none: named at construction |
| `h` | `T` | `h_i` (1736, halved at 1737) and `h_start` (1723, set at 1773 and 1843); Q1 | none: named at construction |
| `i` | `std::size_t` | the inner loop's `i` (1737) | `0` |
| `budget` | `int` | `budget` (1724) | `ridders_levels` |
| `best` | `std::optional<Candidate<T>>` | `have_best`, `best`, `best_error`, `best_floor` (1728, 1731-1733) | `{}` (empty) |
| `diagonal` | `T` | `diagonal` (1734) | `T(0)` |
| `stall` | `int` | `stall` (1735) | `0` |
| `untrusted` | `std::optional<Estimate<T>>` | `untrusted_result` (1722) | `{}` (empty) |

- **Where it is built.** Once, in `ridders()`, by a designated initialiser that names `previous`, `row` and `h` and
  omits the rest. Every omitted member carries a default member initialiser: GCC 16 and Clang 22 warn about an
  omitted member without one (`-Wmissing-field-initializers`, `-Wmissing-designated-field-initializers`), which
  `-Werror` makes an error, also for a `std::optional` member (the research's Pitfall 7, measured on both).
- **x and fn(x) are not members.** A reference or `const` member is a clang-tidy finding
  (`cppcoreguidelines-avoid-const-or-ref-data-members`, enabled by `cppcoreguidelines-*`), and a copy of x and f0 in
  the state would be two more copies of T per run for no use. They are arguments of the action, as fn is.
- **`h_start` is not a member (Q1).** D-01's list names it, but every step the loop tries is the halving of the step
  tried before it (the research's Fact 1): a continuing level halves in the inner loop's increment
  (`h_i = T(h_i / T(2))`, 1737); a non-finite level restarts at `h_start = T(h_i / T(2))` with h_i the failing step
  (1773); an untrusted tableau restarts at `h_start = T(h_i / T(2))` with h_i the last step tried (1843; the inner
  loop was left by `break`, before the increment). The one exception, an untrusted tableau that ends because the
  budget ran out, sets h_start to a quarter of the last step, and is never read: the outer loop then ends (1726).
  So the state needs only the next step, and `allows_two_levels` (1638-1639) already walks the steps this way. The
  member `h` is that step.
- **Five flags go.** `restart` (1729) becomes a `return` from the action, `resolution` (1730) becomes "the budget is
  set to 0", `have_best` (1728) becomes `best.has_value()`, and `exact` and `improved` (1782, 1784) become the result
  of the scan (below). The nested loops (1726, 1737) become one loop.
- **The rows** are `std::array<Level<T>, ridders_levels>` (D-03), value and floor together, so that an entry's floor
  sits beside its value as `Level<T>` (1456-1464) already holds them for column 0.

### The action and its helpers (D-01, D-04)

One action tries one level. Its name is `advance<S, N>`, as D-01 writes it; the name is free in
`nxx::deriv::detail`.

```cpp
// Proposal. Returns the trusted result where a tableau ends with one; otherwise nothing, and the state is updated.
template<typename S, int N, real T, typename F>
constexpr std::optional<Estimate<T>> advance(F &fn, T const &x, T const &f0, RiddersState<T> &s);
```

The signature departs from D-01's `advance(fn, state)`: x and fn(x) are arguments beside fn, because the state holds
only what changes from level to level, and x and f0 do not (a reference or `const` member is a lint finding, and a
copy in the state costs two copies of T per run: The state). Q10 asks the user to approve the departure.

What one call does, in the order of today's code:
1. `check_step<S, N>(x, s.h)` (1741). At the resolution of x (1742-1745) no smaller step exists: the action
   sets `s.budget = 0` and ends the tableau (step 7), whose trust test can still return a success; the step uses
   none of the budget, as today.
2. `--s.budget` (1746).
3. `ridders_level<S, N>(fn, x, f0, s.h)` where the step passes, a `non_finite` level where its points do not fit
   (1747-1749).
4. The new row (`extrapolate_row`, below). A non-finite level, or an entry that would exceed max, discards the
   tableau without a trust test and starts a new one below the failing step (`start_tableau`, below; today
   1771-1775 and `continue` at 1815). The action returns nothing.
5. The scan for the best entry, with the stops on exact agreement and on two stalls (`scan_row`, below; today
   1782-1802 and 1806-1813).
6. `s.diagonal = s.row[s.i].value` and `std::ranges::swap(s.previous, s.row)` (1803-1805). `std::ranges::swap` of
   two `std::array`s swaps element by element, as `std::swap` does today. `Level<T>` has no swap of its own, so each
   of the 32 element swaps is the generic `std::swap`: three moves of `Level<T>`, six moves of T. Today's two swaps
   of `std::array<T, 32>` swap T directly (for Boost's types, by its own `swap`). The cost is moves, never copies of
   T; for the built-in types a move is a copy, for Boost's types a move takes the storage.
7. If the scan stopped the tableau, or the budget is spent, the tableau ends (`end_tableau`, below). Otherwise
   `s.h = T(s.h / T(2))` and `++s.i`: the next level.

```cpp
// Proposal: the action's body.
step_check const check = detail::check_step<S, N>(x, s.h);
if (check == step_check::resolution) {
    s.budget = 0; // no smaller step exists, so the run ends after this tableau
    return detail::end_tableau(s);
}
--s.budget;
std::expected<Level<T>, error> const level =
    check == step_check::passes ? detail::ridders_level<S, N>(fn, x, f0, s.h)
                                : std::expected<Level<T>, error>(std::unexpect, error::non_finite);
if (!level || !detail::extrapolate_row<S>(s, *level)) {
    detail::start_tableau(s); // the tableau goes without a trust test; the next starts below this step
    return std::nullopt;
}
bool const ends = detail::scan_row(s);
s.diagonal = s.row[s.i].value;
std::ranges::swap(s.previous, s.row);
if (ends || s.budget == 0) return detail::end_tableau(s);
s.h = T(s.h / T(2));
++s.i;
return std::nullopt;
```

How the action reports a finished run: it returns the trusted result, which `ridders()` returns at once; or nothing,
and at the resolution of x, where no smaller step exists, it sets `s.budget = 0`, which ends the loop. (A tableau
that ends without a best entry needs nothing more: that happens only with the budget already at 0; Fact 5.) This is
CONTEXT's discretion ("a result in the state, or a returned outcome"),
taken as a returned outcome: the trusted result is returned once, and the state holds only what the next level
needs.

The four helpers, each with its signature and its one purpose:

```cpp
// Proposal. The new row A[i][0..i] from the level and the previous row, with each entry's floor; false where an
// entry would exceed max (Burden's difference form, today 1752-1766).
template<typename S, real T>
constexpr bool extrapolate_row(RiddersState<T> &s, Level<T> const &level);

// Proposal. The scan of the new row for the tableau's best entry (today 1782-1802), and the stall count
// (1810-1813): true where the tableau ends, on exact agreement of an entry with its parent or after two levels in a
// row that improved nothing.
template<real T>
constexpr bool scan_row(RiddersState<T> &s);

// Proposal. The tableau's end (today 1816-1843): the result from the best entry, returned if it passes the trust
// test; otherwise kept as the last untrusted one, and a new tableau starts below the last step tried. Without a best
// entry it returns nothing: that happens only when the budget is already 0, so the run ends.
template<real T>
constexpr std::optional<Estimate<T>> end_tableau(RiddersState<T> &s);

// Proposal. A new tableau below the last step tried (today 1773 and 1843, with the per-tableau resets of 1728-1735):
// s.h = T(s.h / T(2)), s.i = 0, s.best emptied, s.stall = 0.
template<real T>
constexpr void start_tableau(RiddersState<T> &s);
```

- `extrapolate_row` holds today's inner loop (1757-1766) with each expression moved verbatim, the arrays' entries
  read as `.value` and `.floor`, and a `return false` in place of each `finite = ...; if (!finite) break;`. Its loop
  is the function's own algorithm (E1), with an obvious loop variable (E3). quadrature's `extrapolate`
  (quadrature.hpp:1310-1323) writes the same kind of loop as `std::ranges::all_of` over `std::views::iota` with a
  lambda that writes the row; that lambda mutates state, which E6 forbids in an algorithm's predicate, so it is not
  copied.
- `scan_row` holds today's scan with `entry_floor` read as `s.row[j].floor` for both bases (D-03), the comparison
  `!s.best || estimate < s.best->estimate` in place of `!have_best || estimate < best_error` (1796), and then the stall
  count for `s.i > 0` (1810-1813). It returns at exact agreement before the stall count, as today's `if (exact)
  break;` (1806) comes before it.
- `end_tableau` holds the result and the trust test (1820-1832) and keeps an untrusted result (1833); it calls
  `start_tableau` for the next tableau. Where the tableau has no best entry it returns `std::nullopt` (today's
  `if (!have_best) break;`, 1816, which leaves the outer loop). It needs to set nothing there: a tableau has a best
  entry from its second level on (the scan starts at j = 1, 1785, and the first entry it reads is stored, since
  `!have_best` holds), and the action calls `end_tableau` after a first level only at the resolution of x or with
  the budget spent, both with the budget at 0. An `assert(s.budget == 0)` there states it (B9: only a mistake in
  this code can break it).
- `start_tableau` is the one place that says where a new tableau starts, so that both ways to it (a non-finite level
  and an untrusted result) halve the last step tried: Fact 1 and the research's Pitfall 3.

Why these four helpers. E1 and E4 call for each of them, and two have two callers:
- `extrapolate_row` and `scan_row` each hold a loop, and E1 asks that a loop be the algorithm of a named function;
  the action then reads as the sequence of E4's steps.
- `end_tableau` has two call sites in the action (step 1, at the resolution of x, and step 7), and `start_tableau`
  two (step 4 in the action, and `end_tableau` for an untrusted result).

The form has a precedent in the library: quadrature's Romberg integration is a state with the helpers
`add_midpoints`, `extrapolate`, `romberg_level` and `romberg_start` and the action `romberg_advance`
(quadrature.hpp:1281-1419), one function for each step of the method. CONTEXT's discretion names only the scan for
the best entry and the trust test as candidates for a helper; `extrapolate_row` and `start_tableau` go beyond it,
for the reasons above, and the user's approval of this document covers them. D-04 also removes the
`NOLINTNEXTLINE(readability-function-cognitive-complexity)` on `ridders` (1692), so every function of the new form
must score below clang-tidy's threshold of 25 (`.clang-tidy` sets only `IgnoreMacros` for the check); Step 3 runs
the lint.

The rule's constants q, lo and hi are derived in one place, `check_step`, which takes the rule as template arguments
instead of the three integers:

```cpp
// Proposal: today check_step(x, h, q, lo, hi) (1597) and allows_two_levels(x, h, q, lo, hi) (1635).
template<typename S, int N, real T>
constexpr step_check check_step(T const &x, T const &h);

template<typename S, int N, real T>
constexpr bool allows_two_levels(T const &x, T const &h);
```

`check_step<S, N>` opens with the four `constexpr` lines that `ridders()` has today (1699-1707: the table, its size,
`q = reach(table)`, lo and hi), with the same expressions, and its body is unchanged. **Adopted in Step 3, a
departure from this text (the user's choice A, 2026-12-18):** the five locals are `static constexpr`, with a comment
saying why. MSVC cl evaluates a function's `constexpr` locals again on each call in constant evaluation, so the walk
before fn, up to 32 calls of `check_step`, rebuilt the table on each and two static_asserts of
`tests/test_onesided.cpp` (568, 569) exceeded cl's `/constexpr:steps` limit (C2131); `static constexpr` (C++23)
evaluates them once. The values, and so every result, are unchanged (097adc6). The alternatives were a `detail`
variable template for the table, a return to `check_step(x, h, q, lo, hi)`, which undoes S1 and Q10, and a
`/constexpr:steps` flag, against the user's decision in Phase 10.1, Step 4. `allows_two_levels<S, N>` calls
`check_step<S, N>` in its walk and is otherwise unchanged. `ridders()` keeps only the table, for `needs_f0` (1708),
and the action has no `constexpr` block. So the constants cannot drift apart between the walk before fn and the
loop, which share the one check (Phase 10.1, Q3). Both functions are in `detail`, and `check_step` and
`allows_two_levels` have no caller outside `ridders()` (the header, the tests and the book's tool were searched), so
this changes no public declaration; the walkthrough's paragraphs on them are updated in Step 4.

### The loop and its termination (D-01, E3)

```cpp
// Proposal: ridders() after the evaluation of f0 (1714-1715), which with everything above it is unchanged.
RiddersState<T> s{ .previous = detail::filled<ridders_levels>(Level<T>{ .value = T(0), .floor = T(0) }),
                   .row = detail::filled<ridders_levels>(Level<T>{ .value = T(0), .floor = T(0) }),
                   .h = h };
// Each pass spends one level of the budget (ridders_levels, 32) or, at the resolution of x, sets it to 0: so the
// loop ends after at most 32 passes.
while (s.budget > 0)
    if (std::optional<Estimate<T>> r = detail::advance<S, N>(fn, x, f0, s)) return *std::move(r);
// No result passed the trust test (as today, 1845-1850).
if (s.untrusted) return std::unexpected(Failure<T>{ .reason = error::not_converged, .best = s.untrusted });
return failure(error::non_finite);
```

The whole of the new `ridders()`: its comment (1649-1690) updated to the new shape; the signature (1693) unchanged;
the `failure` lambda (1696-1698); of the table's constants (1699-1708) only the table and `needs_f0` (S1: q, lo and hi
move into `check_step`; `one_sided` and `ratio` into `extrapolate_row`); the refusal before fn
(`allows_two_levels<S, N>(x, h)`, 1711); the one evaluation of fn(x) and its check (1714-1715); the state's
construction; the loop; the two last returns. The termination argument: every pass either decrements `s.budget`
(step 2) or sets it to 0 (step 1), and nothing increases it, so the loop runs at most `ridders_levels` = 32 passes.

### The floors (D-03)

One place sets an entry's floor: `extrapolate_row`, by `if constexpr` on the base.
- `row[0]` is the level, value and floor (today 1752-1753).
- Centrally (`Ridders`), `s.row[j].floor = level.floor` for j = 1 ... i: the newest level's floor, which the scan
  reads today as `level->floor` for every j (1786). `propagated_floor` (1765) is no longer called centrally; it is a
  pure function whose result the central scan never read, so not calling it changes no result.
- One-sided, `s.row[j].floor = detail::propagated_floor(s.row[j - 1].floor, s.previous[j - 1].floor, factor)` with
  the same `factor`, as today at 1765 with `floor_row` and `floor_prev`. After the swap, `s.previous[j - 1].floor` is
  the floor that the last level wrote at `row[j - 1].floor`, as today's `floor_prev[j - 1]` after its swap (1805).
- The scan reads `s.row[j].floor` for both bases, so the branch `one_sided ? floor_row[j] : level->floor` (1786)
  goes.

The scan therefore reads, for each j, the same value as today: centrally the level's floor, one-sided the propagated
one, both computed by the same expressions from the same operands. The central rows' `previous[j].floor` now holds
the level's floor instead of a propagated one; no central code reads it.

`extrapolate_row` decides the base as `ridders_level` does (1497), `constexpr bool central =
std::same_as<S, Central<2>>`, with `ratio = central ? 4 : 2`. For the two bases that `ridders` serves (`Central<2>`
and `Forward<1>`, `derivative_with_step` 1914 and 1921) this is today's `one_sided = table.nodes[0] == 0` (1703) negated
and today's `ratio` (1704).

### `detail::filled` (1413-1418)

`filled<N>(v)` returns `std::array<T, N>` with every element equal to v, so that T need not be default-constructible
(`nxx::real` does not require it, and `NoDefault` in the tests checks it). It is constrained on `real T`, and the rows
now hold `Level<T>`, which is not a `real`. The smallest change: the constraint becomes `std::copy_constructible T`,
which is what the function needs (it copies v N times); the body is unchanged, and its doc comment's `@tparam T` says
"a copy-constructible type" in place of the real type. After the change its uses are the two
rows of the state, in `ridders()`; it has no other use in the header, the tests or the book's tool
(`docs/deriv-book/tools/generate_data.cpp` reads `ridders_levels`, `ridders_divisors`, `make_table` and `Table`
only). A change in `detail` only.

### What the new form keeps (the research's seven facts)

| Fact | Today (lines) | Where it holds in the new form |
|---|---|---|
| 1. Every step is the halving of the step before it | 1737, 1773, 1843 | `s.h = T(s.h / T(2))` in the action (step 7) and in `start_tableau`, which both ways to a new tableau call |
| 2. A tableau that ends because the budget is spent runs the trust test, and may return a success | the inner loop's condition (1737) falls through to 1816-1832 | step 7: `ends \|\| s.budget == 0` calls `end_tableau` |
| 3. A non-finite level (or an entry beyond max) discards the tableau without a trust test | 1771-1775, 1815 | step 4: `start_tableau` and `return std::nullopt`, no `end_tableau` |
| 4. The resolution of x uses no budget and ends the run, after the trust test where the tableau has a best entry | 1742-1745, 1816, 1835 | step 1: `s.budget = 0`, then `end_tableau`; the decrement comes after the check |
| 5. A tableau that ends without a best entry ends the run | 1816 | that happens only with the budget at 0 (a tableau has a best entry from its second level on), so `end_tableau` returns nothing and the loop ends; `assert(s.budget == 0)` |
| 6. The stall is counted only after the first level, and after the check of exact agreement | 1806, 1810-1813 | `scan_row` returns at exact agreement first, then counts for `s.i > 0` |
| 7. Stale row entries are never read, so no row is reset between tableaux | level i reads `prev[0..i-1]` and writes `row[0..i]`; a restart starts at i = 0 | the same indices in `extrapolate_row` and `scan_row`; `start_tableau` resets no row |
| 8. The order of fn's calls: fn(x) once where node 0 is in the table, then each level's points in `ridders_level`'s order | 1714, 1748 | unchanged: `ridders()` evaluates f0 before the loop, and the action calls `ridders_level`, which does not change |

Fact 8 is the research's seventh; the table numbers it after the others because it concerns fn, not the tableau.
Facts 4 and 5 hold together: at the resolution of x without a best entry, today's 1816 and the new `end_tableau`
both end the run.

### The expressions that move verbatim

Each floating-point expression moves as it stands, every `T(...)` included (with expression templates on, Boost
evaluates the expression it is given, so an extra or missing `T()` can change the rounding):

| Expression | Line | In the new form |
|---|---|---|
| `h_i = T(h_i / T(2))`, `h_start = T(h_i / T(2))` | 1737, 1773, 1843 | `s.h = T(s.h / T(2))` (action, `start_tableau`) |
| `T factor = T(1);` and `factor = T(factor * T(ratio));` | 1754, 1758 | `extrapolate_row` |
| `detail::sum_fits(row[j - 1], T(T(0) - prev[j - 1]))` | 1759 | `extrapolate_row`, with `.value` |
| `T const correction = T((row[j - 1] - prev[j - 1]) / (factor - T(1)));` | 1761 | `extrapolate_row`, with `.value` |
| `detail::sum_fits(row[j - 1], correction)` | 1762 | `extrapolate_row` |
| `row[j] = T(row[j - 1] + correction);` | 1764 | `extrapolate_row`, `s.row[j].value = ...` |
| `detail::propagated_floor(floor_row[j - 1], floor_prev[j - 1], factor)` | 1765 | `extrapolate_row`, one-sided only |
| `T const change = detail::distance(row[j], prev[j - 1]);` | 1787 | `scan_row` |
| `T const estimate = change < entry_floor ? entry_floor : change;` | 1795 | `scan_row`, with `s.row[j].floor` |
| `!have_best \|\| estimate < best_error` | 1796 | `scan_row`: `!s.best \|\| estimate < s.best->estimate` |
| `T const disagreement = detail::distance(best, diagonal);` | 1820 | `end_tableau`, with `s.best->value`, `s.diagonal` |
| `T const abs_error = best_error < disagreement ? disagreement : best_error;` | 1821 | `end_tableau`, with `s.best->estimate` |
| `abs_error >= T(math::abs(best) / T(4)) && T(abs_error / T(64)) > best_floor` | 1830-1832 | `end_tableau`, with `s.best->value`, `s.best->floor` |

Why `!s.best || estimate < s.best->estimate` is today's test: `have_best` is true exactly when a best entry was
stored in this tableau (it is set at 1792 and 1800, together with `best_error`, and reset with the tableau at 1728),
and `s.best` is engaged exactly then (set by `scan_row`, emptied by `start_tableau`), with `s.best->estimate` the value
`best_error` holds. `||` evaluates its right side only where a best exists, so the dereference is safe. The strict
`<` keeps the first of two equal estimates, as today. At exact agreement both store the entry with its floor as the
estimate and as the floor (1789-1791).

### Bit for bit (D-05)

No floating-point operation changes: every expression above moves verbatim, with the same operands, and the floors
the scan and the trust test read are the same values (The floors). The order of the operations is the same within
a level (the row, then the scan, then the diagonal and the swap, then the stops), and so is the order of the levels,
the steps (Fact 1) and fn's calls (Fact 8). What changes is control flow only: a flag and a `break` become a
`return` from the action, and the three copies of T into `best`, `best_error` and `best_floor` become the assignment
of a `Candidate<T>` built from them: three copies of T into the candidate and three moves into `s.best`. Central
Ridders computes less (no `propagated_floor`), and computes nothing that it did not compute before.

The evidence that the results stay bit for bit: the existing tests, which pin many results exactly
(`tests/test_ridders.cpp` compares `abs_error` with `==`, and the Heaviside cases count fn's calls exactly), with the
new test of the tableau that ends with the budget (Step 1); and the differential run of Step 3 (Tests, The
differential run), which compares the old and the new `ridders()` on 10,000 or more generated cases, bitwise. The
property tests of Step 1 run unchanged after Steps 2 and 3, but they check bounds, not bits: only the mirrored
`Ridders` f' and f'' have tolerance 0, so they are evidence of correctness, not of identical results.

## The findings

Each finding of the review, located again in the header at 4a12dc0, with the rule it meets, the change, and the step
that makes it (D-13 to D-16). "Gone" means fixed since the review; the commit is named.

| # | Rule | Review (5a31b6d) | Today (4a12dc0) | Applies | Change | Step |
|---|---|---|---|---|---|---|
| 5 | E4, E3, A13 | `ridders` 1423-1578; arrays 1449-1453; `floor_row` 1501, 1521 | `ridders` 1691-1851; arrays 1717-1721; `floor_row[j]` computed for both bases at 1765, read one-sided only at 1786; the NOLINT at 1692 | yes | The state, the action and its helpers (The internal design; D-01 to D-04) | 3 |
| 6 | A12 | `Estimate<T> const result` 1557 (returned 1566); `T const d` 1217 (returned 1219) | `Estimate<T> result{ best, abs_error };` 1822 (returned 1832); `T d = ...` 1398 (returned 1400) | gone, 986f4b7 | Recorded as gone | 2 |
| 7 | A5 | 903, 996, 1116, 1320, 1327, 1331, 1339, 1362, 1557, 1632, 1641 | 1081, 1176, 1291, 1500, 1507, 1511, 1519, 1541, 1822, 1909, 1924 | yes, all 11 | Designated initialisers (below) | 2 |
| 8 | B9 | no assert | no assert, no `<cassert>` | yes | Asserts in `saturating_quotient` 881, `product_fits` 937, `divide_by_powers` 1002 (below) | 2 |
| 9a | E1 (`ranges::max`) | 613-618, a loop | 789-796, `std::accumulate` (largest_weight_integer) | changed form; E9 | `std::ranges::fold_left` (below) | 2 |
| 9b | E1 (`fold_left`) | 1346-1350, a loop | 1526-1529, `std::accumulate` (the sum of the weights' magnitudes) | changed form; E9 | `std::ranges::fold_left` | 2 |
| 9c | E1 (`find`) | 1435-1439, a loop | 1708, `std::ranges::find` | gone, 986f4b7 | Recorded as gone | 2 |
| 9d | E1 (`adjacent_find`) | 1207-1213, a loop | 1388-1394, the stencil's check of neighbouring points | yes | `std::ranges::adjacent_find` | 2 |
| 9e | E1 | not in the review | 1605-1606, `check_step`'s loop over neighbouring points | Q5 | by Q5's answer the loop stays, with a comment (E3); `adjacent_find` over `std::views::iota` deferred | 2 |
| 9f | B12 | 1183, 1196, 1216, 1319, 1326, 1330, 1338, 1345 | 1364, 1377, 1397 (`stencil_derivative`); 1499, 1506, 1510, 1518, 1525 (`ridders_level`) | yes, all 8 | `.transform` or `.and_then` (below) | 2 |
| 10a | B4 | 123, 135, 161, 181, 427, 1127, 1143 | `valid_central` 258, `valid_one_sided` 270, `holds_integers` 296, `coarse` 316, `factorial` 601, `largest_node` 1302, `reach` 1318; also `name(error)` 235, not in the review | yes | `noexcept` (below; Q4) | 2 |
| 10b | C13 | 349, 353, 357 | 523 `valid_central(P)`, 527 and 531 `valid_one_sided(P)` | yes | `detail::valid_central(P)`, `detail::valid_one_sided(P)` | 2 |
| 11 | G7 | no property tests | none | yes | The property tests (Tests; D-09 to D-12) | 1 |
| 12 | G8 | `tests/test_callables.cpp` | it includes `roots.hpp` (line 7) and holds `deriv:` cases; its name has no module prefix | yes | The split (Tests; D-16) | 1 |

How finding 6 was found gone: `git log -S"Estimate<T> const result" -- include/numerixx/deriv.hpp` names 986f4b7
("deriv.hpp: static-analysis cleanup"), and so does `git log -S"std::ranges::find(table.nodes, 0)"` for 9c. The whole
header was then scanned for every statement of the form `return name;` (a script in the session's scratch folder):
there are 14, and none returns a local declared `const`. Two return a captured parameter (`return x;` in the lambdas
`point`, 1360 and 1602), two a lambda's by-value parameter (`e` 1912, `f` 1918), one a member (`value` 130), and the
other nine non-`const` locals (605, 686, 884, 978, 979, 1017, 1400, 1563, 1832).

### A5: the eleven sites

Each names every member, in declaration order; the type's members are listed where they are declared.

| Line | Today | Proposed |
|---|---|---|
| 1081 | `Difference<T>{ d, f_lo, f_hi, dx }` | `Difference<T>{ .value = d, .f_lo = f_lo, .f_hi = f_hi, .dx = dx }` |
| 1176 | `SecondDifference<T>{ d, f_lo, f_hi, h_lo, h_hi }` | `SecondDifference<T>{ .value = d, .f_lo = f_lo, .f_hi = f_hi, .h_lo = h_lo, .h_hi = h_hi }` |
| 1291 | `WeightedSum<T>{ sum, magnitude, f_minus, f_plus }` | `WeightedSum<T>{ .value = sum, .magnitude = magnitude, .f_minus = f_minus, .f_plus = f_plus }` |
| 1500, 1507 | `Level<T>{ d->value, detail::rounding_floor(*d) }` | `Level<T>{ .value = d.value, .floor = detail::rounding_floor(d) }`, inside B12's lambda |
| 1511 | `Level<T>{ d->value, detail::second_floor(*d, f0) }` | `Level<T>{ .value = d.value, .floor = detail::second_floor(d, f0) }`, inside the lambda |
| 1519 | `Level<T>{ d->value, detail::second_floor(*d, f_1) }` | `Level<T>{ .value = d.value, .floor = detail::second_floor(d, f_1) }`, inside the lambda |
| 1541 | `Level<T>{ value, detail::saturating_sum(rounding, points) }` | `Level<T>{ .value = value, .floor = detail::saturating_sum(rounding, points) }` |
| 1822 | `Estimate<T> result{ best, abs_error };` | `Estimate<T> result{ .value = best, .abs_error = abs_error };` (in Step 3 it moves into `end_tableau`) |
| 1909 | `Mirrored<F, T> mirrored{ std::addressof(fn) };` | `Mirrored<F, T> mirrored{ .fn = std::addressof(fn) };` |
| 1924 | `Estimate<T>{ d, std::nullopt }` | `Estimate<T>{ .value = d, .abs_error = std::nullopt }` |

`Estimate<T>::abs_error` (122) has no default member initialiser, so the empty optional is named. The riskiest site,
`SecondDifference<T>` with five members of one type (the review's example), is the second row.

### B9: the three asserts, and why each condition holds at every call site

An assert states what only a programming mistake can break. A condition that data can break, fn's values included,
is not asserted: in a Debug build it would end the user's program over their input (B10), and it is reported as a
question against D-13 instead. For each of the three, every call site was read, and the condition holds for every
input, a non-finite value of fn included, because every non-finite value of fn is rejected before the call. No
caller checks what the function asserts (B9: never both); where a caller tests a value before the call, the test is
the reason for the call (it chooses a path), not a check of the precondition with an error path.

**`saturating_quotient(a, b)` (881): `assert(a >= T(0) && b > T(0))`.** Documented at 876-877 (a >= 0, b > 0, both
finite).

| Call site | a | b | Why the condition holds |
|---|---|---|---|
| 1006, in `divide_by_powers<N, true>` | the running quotient v, from the dividend at 1537 or 1539 | dh or h | v starts at `s->magnitude`, a sum of `size * value_rounding(f_k) >= 0` over finite f_k (1289), or at `saturating_product(spread, slope) >= 0`; each quotient of non-negative by positive is non-negative. dh and h > 0: see `divide_by_powers` below |
| 1056, `rounding_floor` | `value_rounding(f_lo) + value_rounding(f_hi)` | `d.dx` | Reached only after `difference_of` succeeded (1500, 1507), so f_lo and f_hi are finite (1077) and each `value_rounding` is `eps |f|` or `denorm_min`, >= 0. The points are ordered (x - h <= x + h, and x <= x + h for the forward f'), so dx >= 0. dx = 0 cannot reach the call: centrally, `difference` refuses a zero distance before fn is called (1105); for the forward f', `ridders_level` runs only where `check_step` passed, whose check of neighbouring points (1605-1606) makes x + h differ from x. So dx > 0 |
| 1221, `second_floor` | `value_rounding(d.f_hi) + e0` | `d.h_hi` | Reached only after `second_difference_of` succeeded (1511, 1519), so the values are finite (1163-1164) and a >= 0. Success also passed `quotient_fits(up, h_hi)` (1169), `|up| / max < h_hi / 2`, which fails for h_hi <= 0; so h_hi > 0. (In a type without subnormal numbers a positive offset can round to 0: this is where such a case is rejected, before the floor) |
| 1222, `second_floor` | `e0 + value_rounding(d.f_lo)` | `d.h_lo` | As above, with `quotient_fits(down, h_lo)` (1169) |
| 1223, `second_floor` | `saturating_sum(hi, lo)` | `T(T(d.h_hi + d.h_lo) / T(2))` | The sum of two non-negative values saturates at max, >= 0. h_hi and h_lo are positive, so each is at least the smallest positive value of T, and half their sum rounds to at least that value |
| 1532, `ridders_level` (central) | `distance(s->f_plus, s->f_minus)` | `T(T(2) * h)` | `distance` is `|a - b|` or max, >= 0, of values that `weighted_sum` checked finite (1281). h > 0 because `ridders_level` is called only where `check_step` passed (1748), which requires `h > T(0)` (1599); 2h <= max / q by `fits`, so it is finite and positive |
| 1533, `ridders_level` (forward) | `distance(s->f_plus, f0)` | `h` | As above; f0 is finite (1715) |

**`product_fits(a, b)` (937): `assert(b >= T(1))`.** Documented at 932-933 (a >= 0, b >= 1, both finite).

| Call site | b | Why the condition holds |
|---|---|---|
| 958, `saturating_product` | its b | Called only where `b > T(1)` (958): the test chooses whether the product can grow, and is not a check of the precondition with an error path |
| 1285, `weighted_sum` | `size = T(|c|)` | Called only where `c != 0` (1285); c is an integer of the table, so |c| >= 1, and T holds it exactly (the constraint `exact_weights`, 811-812). a is `|f_k|` of a finite f_k (1281) |

**`divide_by_powers(a, dh, h)` (1002): `assert(dh > T(0))`.** Documented at 997-998 (dh > 0, h > 0).

| Call site | dh | Why the condition holds |
|---|---|---|
| 1398, `stencil_derivative` | `T(T(table.denominator) * h)` | h > 0 and finite: `derivative_with_step` returns `invalid_argument` otherwise (1903), before the stencil. The denominator is an integer >= 1, so the exact product is at least h and its rounding at least h, never 0; `fits` (1354) bounds it by max / 2 |
| 1536, 1537, 1539, `ridders_level` | `divisor = T(table.denominator) * h` (1535) | h > 0 because `check_step` passed (1599, 1748); the same argument for the product |

At every site h > 0 as well, so the second documented condition holds too; D-13 asserts dh > 0 only, and so does
this proposal. In constant evaluation an assert whose condition fails is a compile error, which is what a bug in
`detail` should be; the research's spike compiled a holding assert inside a `static_assert` on the five toolchains.

### E1 and E9: the loops

- **9a.** `largest_weight_integer` (789-796): `std::ranges::fold_left(table.numerators,
  static_cast<long long>(table.denominator), <the same lambda>)`. The review named `std::ranges::max`; with a
  projection it returns the element with its sign, so the magnitude would be taken twice and the denominator added
  with a third call. `fold_left` replaces `std::accumulate` directly, as E9 asks, and keeps the lambda. Either meets
  E1; this one changes less.
- **9b.** The sum of the weights' magnitudes in `ridders_level` (1526-1529): `std::ranges::fold_left(table.numerators,
  0, <the same lambda>)`.
- **9d.** `stencil_derivative`'s check of neighbouring points (1388-1394): `std::ranges::adjacent_find(table.nodes,
  [&point](int a, int b) { return !(point(a) < point(b)); }) != table.nodes.end()` returns `invalid_argument`. The
  loop is in the `else` branch of `if constexpr (size == 2)`, where the lambda `point` of 1359-1362 is not in scope,
  so the branch defines a lambda of the same form before the call: x for node 0, `T(x + T(k) * h)` otherwise, the
  points of 1391-1392. The predicate is pure (E6); `adjacent_find` tests the pairs in order and stops at the first
  that fails, as the loop does. No fn is called there. One named function for the points, in place of the lambdas
  of 1359, 1601 and this one, is deferred (Deferred).
- **9e (Q5).** `check_step`'s loop (1605-1606) is not in the review. By Q5's answer it stays a loop, with a
  comment on why it ends (E3); the alternative, `std::ranges::adjacent_find(ks, std::ranges::equal_to{}, point) !=
  ks.end()` with `ks = std::views::iota(lo, hi + 1)`, which the research compiled in constant evaluation on the five
  toolchains and which needs `<ranges>`, is deferred.
- **The loops that stay**, each the algorithm of the function it is in (E1) with an obvious loop variable (E3):
  `holds_integers` (296-305) and `coarse` (316-324), a power of the radix against a bound; `factorial` (601-606);
  `lagrange_table` (641-687), the Lagrange formula; the three `make_table` (697-739), the nodes (Forward's and
  Backward's could be `std::iota`, which the review did not list: Deferred); `divide_by_powers` (1011-1017), N - 1
  divisions in an order; `weighted_sum` (1276-1290), a checked sum; `allows_two_levels` (1639-1645), the walk;
  `check_step` (1605-1606), by Q5's answer, with a comment on why it ends. And in
  Step 3 the loops of `extrapolate_row` and `scan_row`.

`fold_left` and `adjacent_find` over a `std::array` are in `<algorithm>`, already included. libc++ defines no
`__cpp_lib_ranges_fold`, so `fold_left` is detected by compiling, not by the macro (CPP-FEATURE-SUPPORT.md); the
research's spike built and ran it on all five toolchains.

### B12: the eight sites

| Line | Today | Proposed |
|---|---|---|
| 1363-1365 | `auto const d = detail::difference(...); if (!d) return ...; return d->value;` | `return detail::difference(fn, point(lo), point(hi)).transform([](Difference<T> const &d) { return d.value; });` |
| 1376-1378 | the same with `second_difference` | `.transform([](SecondDifference<T> const &d) { return d.value; })` |
| 1396-1400 | `weighted_sum`, then the quotient and its `isfinite` check | `.and_then` with a lambda that divides (1398), returns `non_finite` where the quotient is not finite (1399), and the value otherwise |
| 1498-1500 | `difference`, then the `Level` | `.transform` to `Level<T>{ .value = d.value, .floor = detail::rounding_floor(d) }` |
| 1505-1507 | `difference_of(f0, f_1, dx)`, then the `Level` | `.transform`, as above; f_1 is evaluated before the chain, as today (1504) |
| 1509-1511 | `second_difference`, then the `Level` | `.transform`, the lambda capturing f0 by reference |
| 1517-1519 | `second_difference_of`, then the `Level` | `.transform`, capturing f_1 |
| 1524-1541 | `weighted_sum`, then the floor's parts, the value and its `isfinite` check (1540) | `.and_then`, capturing x, h and f0, with the `constexpr` locals `table`, `k_max` and `weights` read inside |

`.transform` where the success path only wraps the value; `.and_then` where it can still fail (1399 and 1540, the
quotient checked with `isfinite`). The lambdas capture data (`T const &`) and read `constexpr` locals, and never
capture fn: fn is called before each chain, inside `difference`, `second_difference` or `weighted_sum`, so the order
of fn's calls is unchanged. MSVC rejects a lambda that captures a function reference in constant evaluation, the
reason `Mirrored` is a struct (1856-1858); the research's spike built the capture of `T const &` data in constant
evaluation on the five toolchains. The model is in the same header: `derivative_with_step` (1914-1925).

### D-14: `noexcept`, and the qualified calls

`noexcept` on the integer-only `detail` functions. Each calls no fn and no operation of T: `coarse<T>()` and
`holds_integers<T>(v)` read `std::numeric_limits<T>::digits` and `radix`, which are constants, and compute in
`long long`. B4 (the Lakos rule) allows `noexcept` where a function cannot throw and its contract is wide; D9 forbids
it only on code that calls fn or T.

| Function | Line | Contract | Can it throw? |
|---|---|---|---|
| `name(error)` | 235 | wide: every value, "unknown" for one outside the enumeration (Q4: not in the review) | no: a switch and string literals |
| `valid_central(int)` | 258 | wide | no |
| `valid_one_sided(int)` | 270 | wide | no |
| `holds_integers<T>(long long v)` | 296 | narrow: v >= 0 (292), and `power` overflows `long long` for a v near its maximum with a type of 63 or more digits; Q4 | no: integer arithmetic |
| `coarse<T>()` | 316 | wide: the loop stops at 10^7 | no |
| `factorial(std::size_t n)` | 601 | narrow: "exact for n <= 20" (596), beyond which `long long` overflows; Q4 | no |
| `largest_node(Table<Size>)` | 1302 | wide for every table (Size >= 2 for each rule; Size is a template argument, not a run-time input) | no |
| `reach(Table<Size>)` | 1318 | as `largest_node` | no |

Both narrow ones run only in constant evaluation today (`factorial` from the `consteval` `lagrange_table`,
`holds_integers` from the concept `exact_weights`), where undefined behaviour is a compile error. Q4 asks whether
they get `noexcept` despite B4's letter.

The three calls with `int` arguments become `detail::valid_central(P)` (523), `detail::valid_one_sided(P)` (527,
531): there is no ADL risk with `int`, but the project qualifies every internal call (CLAUDE.md). A scan of every
`detail` function's name found no other unqualified call (the research).

### D-15: `stencil_derivative` keeps its suppression

`stencil_derivative` (1346) keeps `NOLINTNEXTLINE(readability-function-cognitive-complexity)` (1345) with its
reason, "one branch per kind of rule, at compile time": splitting it gives functions with one caller each (F2), one
per branch of an `if constexpr`. Its loop over neighbouring points becomes `adjacent_find` (9d), which lowers its
score but does not remove the reason. The backlog's entry on the header suppressions (ROADMAP.md, Design-guide
conformance, "stencil_derivative and ridders") is updated in Step 3, when `ridders`' has gone.

### The includes

`<cassert>` is added (B9), in alphabetical order after `<array>`, as quadrature.hpp includes it (37). `<ranges>` is
not added (Q5's answer keeps `check_step`'s loop); `fold_left`, `adjacent_find` over an array and
`std::ranges::swap` need `<algorithm>` and `<concepts>`, already included. `<numeric>` stays, for `std::gcd` (662,
673).

## The work, in steps

Each step is one plan that ends at the user's approval (D-08): code, tests and comments together, so that the tree
builds and passes at the end of every step. Each step's diff under `include/` is inside `detail` and the include
list (Public API).

**Step 1. Tests against today's header** (D-16, D-09 to D-12)
- [x] The split of `tests/test_callables.cpp` into `tests/user_types.hpp`, `tests/test_deriv_callables.cpp` and
      `tests/test_roots_callables.cpp`, with the `value_of` checks in `tests/test_math.cpp` (Tests, The split; Q9);
      `tests/CMakeLists.txt` lists the new files; the list of test cases before and after
      Evidence: 6f375cd. At 164d463 the sorted list of 210 test cases equals the list before the split (Task 1's
      build) apart from the four `deriv: property:` cases and `ridders: a tableau that ends because the budget is
      spent`; the lines starting with `static_assert` are 60 (deriv), 12 (roots), 0 (`user_types.hpp`) and 45
      (`test_math.cpp`), 117 in all, the old file's 78 and `test_math.cpp`'s 39.
- [x] The calibration run, before any per-draw factor is committed: the coverage, symmetry and linearity checks of
      the Ridders methods run with their caps disabled on the five toolchains, printing for each method, order and
      type the largest ratio of actual error to estimate and the misses at factor 1; the figures go to the user
      with Q2's and Q8's factors before the caps are written (Q2, Q8)
      Evidence: run at 2e5a1fa on gcc, clang, emscripten, cl and clang-cl, shown to the user on 2026-12-18 (Q8, the
      decisions at the calibration checkpoint); the caps were written after it, in 164d463.
- [x] `tests/test_deriv_properties.cpp`: the four invariants, their generator, their types and draws, each
      property shown able to fail (Tests, The property tests), with the run-time twins of the three fixed instances
      Evidence: 46c8d7f, c50318c, 5ee70f0, 89bdf53, 164d463. Each property shown able to fail, not committed:
      exactness (degree P + N), symmetry (the sign reversed) and linearity (a + 1) in Task 3's run, every case
      failing; coverage (abs_error / 16) fails 9 of the 10 cases with a rate (the known limit: Tests, How each
      property is shown able to fail). With the caps, on the five toolchains at 164d463, the largest ratio against
      its cap is 1.57 of 4 (coverage, `BackwardRidders` f'''' in double, draw 188); linearity 1.00004 of 4,
      symmetry 0.22 of 4; the two coverage misses at factor 1 are the same draws on all five.
- [x] The new case of a tableau that ends because the budget is spent, with a trusted result (Tests, The existing
      tests), in `tests/test_ridders.cpp`
      Evidence: 5ee70f0 (`ridders: a tableau that ends because the budget is spent`, two static_asserts and their
      run-time twins), on 1 / (1 + t + t^2) as corrected above; passes on the five toolchains.
- [x] Nothing under `include/` changes (`git diff --quiet 4a12dc0 -- include`)
      Evidence: exit 0 at 164d463.
- [x] The lint on clang-cl for the new test code, with no finding
      Evidence: `lint` before each task's commit, and `lint_full` at 164d463's tree before its commit: exit 0, no
      finding; the five-toolchain check's `clang-cl-lint` (`lint_full`) and `lint_cppcheck` on the other four: pass.
- [x] The GCC test gate (`sh .planning/scripts/test.sh`), and the property cases' time against the budget lines
      (GCC's Debug build, and node)
      Evidence at 164d463: "100% tests passed out of 74"; the property cases took 1.27, 1.18, 6.21 and 7.32 s in
      GCC's Debug build (16 s by the wall clock, budget 20 s), and 2.33, 2.08, 10.92 and 11.07 s under node (26.4 s,
      budget 60 s).
- [x] The five toolchains build and run `numerixx_tests`
      Evidence: `sh .planning/scripts/check-toolchains.sh` at 164d463: gcc, clang, emscripten, cl and clang-cl each
      "pass (100% tests passed out of 74)", and gcc-lint, clang-lint, emscripten-lint, cl-lint and clang-cl-lint
      pass.
- [x] The user's approval: "approve", 2026-12-18 (Plan 10.2-02, Task 5)

**Step 2. The small items** (D-13, D-14, D-15)
- [x] A12 recorded as gone (986f4b7), with the scan above
      Evidence: gone (986f4b7). The scan of the header at f5b4e1b found 24 statements of the form `return <word>;`:
      9 return `true` or `false`, and of the 15 that return a name none returns a local declared `const` (one member,
      `value`; three captured parameters, `return x;` in the lambdas `point`, one more than at 4a12dc0 because 9d's
      branch defines its own; two by-value lambda parameters, `e` and `f`; nine non-`const` locals).
- [x] A5: the eleven designated initialisers
      Evidence: f5b4e1b; `.floor = ` 5, `.abs_error = ` 2, `.f_lo = ` 2, `.magnitude = ` 1, `.fn = ` 1 in the header.
- [x] B9: `<cassert>` and the three asserts. No new static_assert: the existing ones in constant evaluation already
      run through the asserted functions with their conditions holding (`test_callables.cpp` 137, 139 and 240-243,
      after the split in `test_deriv_callables.cpp`: Central<4> f''' and Ridders f'' and f'''' call
      `weighted_sum`, `divide_by_powers` and `saturating_quotient`), and the step's SUMMARY names them
      Evidence: bd4f3ac. The existing static_asserts are `tests/test_deriv_callables.cpp` 74 and 125 (`Central<4>`
      f''': `weighted_sum`, so `product_fits`, and `divide_by_powers`), 124 and 126 (`Ridders` f'' and f'''': the
      floors through `saturating_quotient`), 72 and 115 (`Ridders` f': `rounding_floor`). Task 1 also added one
      static_assert and one run-time `CHECK` per asserted function, with its condition holding (`tests/test_deriv.cpp`),
      which the behaviour of Plan 10.2-03 asked for. No assert fired on any test, the non-finite cases and Step 1's
      property draws included (Debug builds on the five toolchains, below).
- [x] E1 and E9: `fold_left` (9a, 9b), `adjacent_find` (9d; 9e by Q5's answer)
      Evidence: a90d39f; no `std::accumulate` in code, `check_step`'s loop kept with a comment on why it ends.
- [x] B12: the eight sites
      Evidence: f5b4e1b and 89c0991; no `return std::unexpected(<name>.error())` left. The two `.and_then` lambdas
      capture explicitly, with no capture default (the user's choice at Task 5 of Plan 10.2-03, option B, in place of
      f5b4e1b's `[&]`): the runtime locals by reference (`&h`; `&x, &h, &f0`), and the constexpr integers they convert
      to T copied into init-captures (`denominator = table.denominator`; also `largest_k = k_max`, `weight_sum =
      weights`). The reason: for a multiprecision T, Boost's constructor binds `table.denominator`, `k_max` and
      `weights` to a reference, which odr-uses them (GCC 16: "'table' is not captured"), while for double the
      conversion reads them without odr-use, so a capture of the variable itself is unused there (Clang:
      `-Wunused-lambda-capture`, "not required to be captured"); a closure member serves both. The names differ from
      the locals', since a same-name init-capture draws Clang's `-Wshadow-uncaptured-local` (both checked on GCC 16
      and Clang 22 with a reduced case first). `central` is only read and needs no capture; fn is never captured.
- [x] `noexcept` on the approved list (Q4) and the three qualified calls, with a static_assert on `noexcept` for
      each function of the list in `tests/test_deriv.cpp`
      Evidence: bd4f3ac; the eight static_asserts failed to compile before the header's change (GCC 16, "static
      assertion failed" at each) and pass after it.
- [x] The lint on clang-cl, with no finding
      Evidence: `lint` before each of the four header commits, and `lint_full` at f5b4e1b and at 89c0991: exit 0, no
      finding.
- [x] The GCC test gate
      Evidence at f5b4e1b and at 89c0991: "100% tests passed out of 74".
- [x] The docs build (`numerixx_docs`), with no warning
      Evidence at f5b4e1b: "build succeeded.", no Doxygen or Sphinx warning. 89c0991 changed no Doxygen comment.
- [x] The five toolchains
      Evidence: `sh .planning/scripts/check-toolchains.sh numerixx_tests` at f5b4e1b and again at 89c0991: gcc,
      clang, emscripten, cl and clang-cl each "pass (100% tests passed out of 1)", Debug builds with the asserts on.
      The boundary check of the header's diff against 4a12dc0 passed at both: its 40 hunks lie in the include list
      and the `detail` blocks.
- [x] The user's approval: "approve", 2026-12-18 (Plan 10.2-03, Task 5)
      The capture form of the two `and_then` continuations (explicit init-captures, option B) was the user's choice
      at this checkpoint.

**Step 3. `ridders()` in its new form** (D-01 to D-05)
- [x] The differential run built, and run against two copies of the old header, before the header changes (Tests,
      The differential run)
      Evidence: `.scratch/phase10.2-ridders-diff/` (git-ignored, not committed), GCC 16 with `-std=gnu++23 -g
      -DBOOST_MP_STANDALONE`, asserts on; `sh .scratch/phase10.2-ridders-diff/build.sh` at a99aa0a, the header of
      4a12dc0 against the header after Step 2: COMPARED 560976 (OUTCOME ok 371824, not_converged 4453, non_finite
      34561, invalid_argument 148104, threw 2034; TYPE float 108792, double 324816, long_double 108792, bin50,
      bin50_et and dec50 6192 each; 46748 cases for each method and order), no line differs. The outcome, value,
      abs_error (best's for not_converged), the count of fn's calls and a hash of fn's arguments are compared.
      `mutants.sh` on copies of the old header: MUTANT budget31 FLAGGED 14242, trust32 (the divisor 64) 2367,
      restart_quarter 103143, trust_quarter8 (the divisor 4) 391, restart_same 104021.
- [x] `Candidate<T>`, `RiddersState<T>`, the action and its helpers; `check_step<S, N>` and
      `allows_two_levels<S, N>` deriving the rule's constants (S1); `filled`'s constraint; `ridders()` as one loop
      Evidence: 588e368, with the names, members and signatures of The internal design; 097adc6 makes the five
      locals of `check_step<S, N>` `static constexpr` (the five toolchains, below; the user's choice A, 2026-12-18).
- [x] The suppression on `ridders` gone (D-04); `grep -nE "floor_row|floor_prev|have_best|bool restart|bool
      resolution" include/numerixx/deriv.hpp` finds nothing
      Evidence: at 588e368 the grep finds nothing, and one `NOLINTNEXTLINE(readability-function-cognitive-complexity)`
      is left, `stencil_derivative`'s.
- [x] The differential run after the change: every case identical
      Evidence: `build.sh` at 588e368's tree: COMPARED 560976 with the same counts, no line differs between the three
      headers. `mutants_new.sh` on copies of the new header: MUTANT no_end_at_budget FLAGGED 88, central_propagated
      63289, stall_one (one level of stall for two) 153304, best_le 14484; stall_at_first 0, an equivalent mutant
      (the second level of a tableau always stores an entry and resets the count, so counting the first level cannot
      be seen, and no case can flag it). Again at 097adc6's tree: COMPARED 560976 with the same counts, no line
      differs; the new header's mutants flagged as above (88, 63289, 0, 153304, 14484).
- [x] The lint on clang-cl, with no finding (no new suppression)
      Evidence: `lint` before 588e368 and before 097adc6 (the header uncommitted) and `lint_full` after 588e368 and
      in the five-toolchain check at 097adc6: exit 0, no "lint:" line.
- [x] The GCC test gate
      Evidence at 588e368 and at 097adc6: "100% tests passed out of 74".
- [x] The docs build, with no warning
      Evidence at 588e368 and at 097adc6: "build succeeded.", no Doxygen or Sphinx warning.
- [x] The five toolchains
      Evidence at 097adc6: `sh .planning/scripts/check-toolchains.sh` (the full suite with the static analysis): gcc,
      clang, emscripten, cl and clang-cl each "pass (100% tests passed out of 74)", and gcc-lint, clang-lint,
      emscripten-lint, cl-lint and clang-cl-lint (`lint_full`) pass. Before the fix, at 588e368: gcc, clang, emscripten and clang-cl "pass (100% tests passed out of 1)"; cl FAIL. Two static_asserts
      of `tests/test_onesided.cpp` (568, 569: `refuse_step_above_first<double>` and `<long double>`, the walk before
      fn for the one-sided f'' to f'''') give C2131, "evaluation exceeding step limit of 1048576", noted at
      deriv.hpp:666 (inside the consteval `lagrange_table`). Reproduced with cl on that file alone: it compiles
      against the header of a99aa0a and fails against 588e368's. The cause: `check_step<S, N>` now derives the rule's
      constants itself (S1), and cl evaluates the function's `constexpr` locals, the table among them, again on each
      call in constant evaluation, so the walk's up to 32 calls rebuild the table each time. With the five locals
      `static constexpr` (C++23) the file compiles on cl, and with GCC 16 and Clang 23 (warnings as errors). A change
      beyond this document, put to the user: option A, the `static constexpr` locals, the user's choice of
      2026-12-18 (The action and its helpers), made in 097adc6.
- [x] `docs/deriv/design.md`: the shape of `ridders` and the tests' files
      Evidence: the Ridders section's record of Step 3 (the state and the action, the one place that sets a floor,
      the differential run); the tests' files were recorded in Step 1.
- [x] The backlog's entry on the suppressions (D-15) and the entries this phase closes (Deferred)
      Evidence: ROADMAP.md, Design-guide conformance: the entry on the suppressions says that `ridders`' went in Phase
      10.2 and that 15 remain, `stencil_derivative`'s with its reason; the entries on `deriv`'s internals (findings 5
      to 10) and on the tests (11 and 12) are closed, finding 14 stays.
- [x] The user's approval: "approve", 2026-12-18 (Plan 10.2-04, Task 4), with the cl fix of option A (097adc6)

**Step 4. The Ridders part of `docs/deriv/WALKTHROUGH.md`** (D-17)
- [x] The rewrite of section 9's subsections on `Level<T>`, `propagated_floor` and `ridders<S, N>`, the paragraphs
      on `check_step` and `allows_two_levels` (their new signatures, S1), and the sentences of Parts I and II on the
      changed shape, with line references into the new header
      Evidence: 174f7b2. Section 9 (lines 1433-2038 of the header at 097adc6) has a part for each of the state, the
      loop, `advance` and its four helpers, `check_step` with `allows_two_levels`, and the two last returns; its code
      blocks are the header's lines without their doc comments. Parts I and II: the status lines, I.3's engines, II.5's
      Ridders entries, II.7, II.10's answers 7 and 10, the map's row; worked example 3's restart; section 14's answers
      4, 7, 10 and 11. The line-reference check (each heading's name declared within its range): 10 headings, 0
      missing. `include/` and `tests/` unchanged.
- [x] The independent Codex language review of the rewritten part
      Evidence: c059fa1, `.planning/reports/DERIV-WALKTHROUGH-RIDDERS-LANGUAGE.md` (read-only, with
      `.planning/reports/` and `.scratch/` closed to it): 7 findings, all minor or editorial, every quotation found in
      the document.
- [x] The voice pass on its findings, wording only
      Evidence: d7208ff, `.planning/reports/DERIV-WALKTHROUGH-RIDDERS-VOICE.md`: 7 findings adopted, 0 declined;
      twelve sentences in ten places, no code block changed.
- [x] The fact check of the pass's diff
      Evidence: `.planning/reports/DERIV-WALKTHROUGH-RIDDERS-FIDELITY.md` (Codex, read-only, and the executor's own
      reading). The pass's diff: 12 sentences, 0 changed in fact, nothing put back. The rewritten ranges: 21
      findings, 17 corrected against the header (B16 checked by hand, B17 and B18 reproduced with the library), 4
      declined (B10 by the header's own comment, B13, B14 and B19 by the history and `docs/deriv/design.md`). After
      the corrections: code blocks identical, the line-reference check 10 headings and 0 missing, ASCII.
- [x] Deferred item 6 of Phase 10.1 narrowed (and item 9 by Q6's answer)
      Evidence: `.planning/phases/10.1-api-conformance-with-the-c-design-guide/deferred-items.md`: item 6 records the
      Ridders part's rewrite with its commits and lists what still waits (the walkthrough's other sections and their
      older line references, `docs/deriv/DERIV_TUTORIAL.md`); item 9's trigger is reworded to the next change of the
      header's public text.
- [x] The user's approval: "approve", 2026-12-19 (Plan 10.2-05, Task 4)

**The close.** (D-18)
- [x] The five toolchains with the static analysis (`sh .planning/scripts/check-toolchains.sh`)
      Evidence at 967e716, the phase's last commit before this box (Plan 10.2-06, Task 1), 2026-12-19: gcc, clang,
      emscripten, cl and clang-cl each "pass (100% tests passed out of 74)"; gcc-lint, clang-lint, emscripten-lint
      and cl-lint (`lint_cppcheck`) and clang-cl-lint (`lint_full`) "pass"; exit status 0. The docs build
      (`numerixx_docs`, gcc) on the same commit: "build succeeded.", no Doxygen or Sphinx warning. The phase's
      boundary against 4a12dc0 on the same commit: every one of the 57 hunks of `deriv.hpp`'s diff lies inside a
      `detail` block or the include list, none outside (Q6's sentence stays deferred, so no hunk is expected in the
      public text); `math.hpp`, `roots.hpp` and `quadrature.hpp` unchanged. The tests: in the diff of `tests/`
      (`--no-renames --numstat`) no test source or test header lost a line, apart from the removed
      `tests/test_callables.cpp`; the one removed line of `tests/test_deriv_of.cpp` is a comment line; and
      `tests/CMakeLists.txt` still lists the 25 other test sources it listed at 4a12dc0 and still registers
      `numerixx_tests`.
- [x] The push, with the user's approval
      Evidence: the user's "push" at Plan 10.2-06, Task 2 (2026-12-19). e925841 pushed by refspec
      (`git push origin e925841:refs/heads/dev`, not forced) after `git fetch origin` showed origin/dev, f45d4e1, an
      ancestor of it: "f45d4e1..e925841"; a second fetch gave origin/dev = e925841. e925841 differs from the tested
      967e716 in this document only.
- [x] CI on the push
      Evidence: run 50528780541 (event push, head e925841), the push's only run, no manual run: jobs gcc, clang,
      emscripten, windows (cl) and docs, each "success"; conclusion "success".
- [x] The independent Codex review of the phase's commits, each finding reproduced before it is acted on
      Evidence: The independent review, below: two findings, C1 and C2, both of a test and both reproduced; nothing
      under `include/` or `tests/` changed by the record.
- [x] The adopted findings, proposed to the user where they change `include/`, and recorded here
      Evidence: C1 (e136240) and C2 in form (a) (72cd8e7), both in `tests/test_deriv_properties.cpp`, none under
      `include/` (The independent review). At 72cd8e7: the GCC test gate, "100% tests passed out of 74"; and
      `sh .planning/scripts/check-toolchains.sh`: gcc, clang, emscripten, cl and clang-cl each "pass (100% tests
      passed out of 74)"; gcc-lint, clang-lint, emscripten-lint and cl-lint (`lint_cppcheck`) and clang-cl-lint
      (`lint_full`) "pass"; exit status 0. The push of the close and its CI run are recorded in
      `10.2-06-SUMMARY.md`, since a commit cannot hold the run of its own push.
- [x] The backlog
      Evidence: `.planning/ROADMAP.md`, Design-guide conformance: its paragraph says the internals and the tests
      went "to Phase 10.2, which delivered them", the entries on `deriv`'s internals and on the tests are gone, and
      finding 14 (G9) stays (Step 3); the three items of Deferred that go to the backlog are added as one entry.
- [x] The user's approval
      Evidence: the user's reply "adopt-and-push" at Plan 10.2-06, Task 4 (2026-12-19), taken as the recommended
      "C1, C2(a)" (The independent review).

**After the close: the code review and the source check.** (The code review and the source check, below)
- [x] The fixes of the test code: WR-01, IN-02, IN-03 and IN-04 (Plan 10.2-07)
      Evidence: 5581008 (WR-01) and a53b312 (IN-02, IN-03, IN-04), both in `tests/`, nothing under `include/`
      (`git diff --quiet 5d891cb -- include` exits 0). The scratch runs, GCC 16 under the tests' flags, in
      `.scratch/phase10.2-gaps/` (git-ignored): with a NaN value in double, the old file's symmetry case passes (14
      of 14 assertions) and its linearity case passes (82 of 82); the fixed file's symmetry case fails 1,969
      assertions (1,968 draws "is not finite", and the count of failed draws) and its linearity case 10,593 (10,592
      draws, and the count). With BackwardRidders dropped from `for_each_extrapolation` the file does not compile
      (four "static assertion failed"); with a return before the count at draw 0, the coverage case fails its pin in
      all six types (6 of 22 assertions; in double 11,988 checks of 12,000) and the linearity case too (6 of 82; in
      double 79,988 of 80,000). The 147 calibration lines of the property cases are the same before and after the
      plan (`cmp` of the two extractions), so no draw changed. The gates at a53b312: the GCC test gate
      (`sh .planning/scripts/test.sh`), "100% tests passed out of 74"; MSVC cl, build and full suite, "100% tests passed out of 74", no warning; and
      `lint_full` on clang-cl, no finding, exit status 0.
- [x] The header and the documents: IN-01 and the source check's four findings (Plan 10.2-08)
      Evidence: 1db5832 (IN-01, the block in `end_tableau`) and ba43fd4 (the comments of `extrapolate_row` and
      `ridders`), both `include/numerixx/deriv.hpp` only, then this document, `docs/deriv/design.md` and the
      walkthrough. Whitespace apart, the header's diff against 5d891cb holds only comment lines and the block's two
      braces, its six hunks start between lines 1763 and 2008, and `math.hpp`, `roots.hpp` and `quadrature.hpp` are
      unchanged. GCC 16 after each commit: `ridders:*` 10 test cases and 141 assertions, `onesided:*` 9 and 158, the
      same as before the plan; `deriv:*,orders:*,ridders:*,onesided:*,roots:*` 131 and 2,582, "Status: SUCCESS!".
      MSVC cl at 1db5832: build and full suite, "100% tests passed out of 74", no warning. The differential run of
      Step 3 at 1db5832: "COMPARED 560976", no case differs. `lint_full` on clang-cl at ba43fd4: no finding, exit
      status 0. The walkthrough's three checks against ba43fd4: ten ranges, six line numbers and six listings agree
      with the header. The user's reply on Sidi: "drop" (2026-12-21, G-10.2-4).
- [x] The five toolchains with the static analysis on the last commit (Plan 10.2-09)
      Evidence: Plan 10.2-09, Task 1, 2026-12-21, at 4c8add9 (the last commit of code is ba43fd4; the commits after
      it change documents only). `sh .planning/scripts/check-toolchains.sh` printed, with exit status 0:
      `gcc: pass (100% tests passed out of 74)`, `gcc-lint: pass`, `clang: pass (100% tests passed out of 74)`,
      `clang-lint: pass`, `emscripten: pass (100% tests passed out of 74)`, `emscripten-lint: pass`,
      `cl: pass (100% tests passed out of 74)`, `cl-lint: pass`, `clang-cl: pass (100% tests passed out of 74)`,
      `clang-cl-lint: pass` (`lint_full` on clang-cl, `lint_cppcheck` on the other four). The docs build
      (`numerixx_docs`, gcc) on the same commit, with the Doxygen XML regenerated from the changed header: "build
      succeeded.", no Doxygen or Sphinx warning.

The push and its CI run are recorded in `10.2-09-SUMMARY.md`, since a commit cannot hold the run of its own push.

## Tests

Every new test below names its file, its types, the source of its reference value (a closed form or an independent
high-precision value, never Numerixx) and the justification of its tolerance. Two of the four invariants, symmetry
and linearity, are metamorphic relations (D-09): they compare results of Numerixx with each other and have no
reference value. They add to the closed-form checks (polynomial exactness here, and the existing tests) and replace
none (G7).

### The split (D-16)

`tests/test_callables.cpp` (481 lines, 78 static_asserts, two test cases) is split by module (G8). The blocks move
as they are; the cases keep their names and bodies.

| From `test_callables.cpp` | To |
|---|---|
| D-16's list: `Real` (38-56) and its `std::numeric_limits` (58-63); `NoDefault` (67-83) and its limits (85-92); `Plain` (96-111) and its limits (117-131); `Narrow<D>` (146-160) and its limits (176-188); `ExpressionOfLocal`, `ExpressionOfParameter`, `ValueOfT` (338-362). And the three callables that both modules' checks use: `BuiltIn`, `Member`, `Other` (364-376, 386-391) | `tests/user_types.hpp` |
| The file comment (1-4), reworded for deriv; the using declarations (22-25); `LvalueOnly` (29-34); `plain_square` (113); `narrow_square` (162-163); the deriv static_asserts (131-139, 190-271); `accepted`, `accepted_with_step` (165-172); the two `deriv:` test cases (273-326); `EstimateOf` (379-383); `differentiable` (405-410); the two Boost facts on the expression callables' results (432-434); the two `value_of` checks that name `nxx::deriv::Estimate` (441, 446; Q9); the `differentiable` checks (451-461); the `derivative_of` invocability checks (464-465); its own copies of the aliases `mp`, `bin50`, `bin50_et`, `dec50` (330-334) and `derivative_of_t` (425-426) | `tests/test_deriv_callables.cpp` |
| A file comment of its own; `ExpectedValue`, `ExpectedExpression` (393-403); `solvable`, `solvable_with` (412-423); the roots static_asserts (470-481); its own copies of the aliases `mp`, `rt`, `bin50`, `bin50_et`, `dec50` (330-334) and `derivative_of_t` (425-426, used at 479-480) | `tests/test_roots_callables.cpp` |
| The `value_of` checks 439, 440, 443-445 and 447 | `tests/test_math.cpp` |

A type or function used by one module's checks only stays in that module's file (G8); the shared header holds D-16's
list and the three callables both use. `derivative_of_t` is used by both files (464-465 and 479-480) and names
`nxx::deriv::derivative_of`, so each file repeats the one-line alias rather than the shared header including
`deriv.hpp`; so do the Boost aliases.

- `tests/user_types.hpp` includes `<numerixx/math.hpp>` only, with the standard headers the types need. Its
  namespace is a named one, `user_types`, as `tests/deriv_check.hpp` uses `deriv_check`; the `std::numeric_limits`
  specialisations follow the namespace and keep their suppression comments (`NOLINT(misc-explicit-constructor)`,
  `cppcheck-suppress noExplicitConstructor`, `NOLINT(bugprone-std-namespace-modification)`, `cppcheck-suppress
  unusedStructMember`). Its functions are templates, in-class friends or `constexpr`, so they are inline.
- `tests/test_deriv_callables.cpp` includes `deriv.hpp` and not `roots.hpp`; `tests/test_roots_callables.cpp`
  includes `roots.hpp`, which may use `deriv.hpp` below it (`derivative_of_t`); `tests/test_math.cpp` keeps
  including no module above math (it has the Boost aliases already, test_math.cpp:1-12).
- Every one of the old file's 78 static_asserts is in exactly one of the new places (a count per file in the
  step's SUMMARY), and the list of test cases (`numerixx_tests --list-test-cases`) before and after differs only by
  the new property cases. `git diff -M --color-moved=zebra` shows the moved blocks.
- The book (`docs/deriv-book/chapters/10-guarantees.tex:314`) names the old file; it waits for Phase 12 (Deferred).
  `docs/deriv/design.md` (189 and 288) names it too, and is updated in Step 1.

### The property tests (D-09 to D-12)

All in `tests/test_deriv_properties.cpp`, every case named with the prefix `deriv: property:` (the later plans'
commands filter on it, for example `--test-case="deriv: property:*"`). The cases test through the public API
(`derivative`, and `derivative_of` for float above f', which the precision warning would otherwise flag inside a
template: the research's Pitfall 9), and read the stencils' weights from `nxx::deriv::detail::make_table` (G5) for
the bounds only.

**The generator (D-10).** `std::mt19937_64` with the fixed seed 20261218, printed with `MESSAGE("seed ", seed)`, and
`// NOLINT(bugprone-random-generator-seed): fixed, so that the case is repeatable`, as the existing generated case
(`tests/test_ridders.cpp:722-724`). Every value is built from the engine's raw 64-bit draws by exact operations,
never through a standard distribution, which differs between standard libraries; so the five toolchains see the
same cases:
- x dyadic: `k / 16` with k from the bits (the ranges below), exact in every type, the decimal one included;
- h a power of two, `2^-s` with s from the bits;
- coefficients small integers, from the bits;
- parameters (the rate of an exponential, a frequency, a phase, a pole's distance) dyadic, `k / 8` or `k / 16`.

The functions of the three per-draw invariants use only `+ - * /`, so that their values are the same on every
toolchain (the libm of MSVC, MinGW and Emscripten round exp and sin differently: the research's Pitfall 11). The
coverage rate may use exp and sin.

**A call that fails.** The draws are chosen so that every call should succeed (smooth functions, x away from any
pole, steps that fit). A call of a Ridders method can still end in `not_converged`, and a stencil in an error; such
a draw is not skipped: the case counts the failures, prints each with its draw's index, its parameters and its
reason, and fails, so that a draw no invariant can judge is seen.

**1. Polynomial exactness** (`deriv: property: a stencil is exact on polynomials of its degree`). The 17 stencils
(`Central<P>`, P = 2, 4, 6, 8, 10; `Forward<P>` and `Backward<P>`, P = 1 to 6) times the four orders: 68 rules. Per
draw and rule: a polynomial p of degree d = P + N - 1 (the largest the rule is exact for), with integer coefficients
in -3 ... 3 drawn for every power; x = k / 16 with |x| <= 2; h = 2^-s with s from 1 to 4. Every point x + n_k h is
then exact in every type (at most 12 significant bits).
- Why the rule is exact there: its weights solve the moment conditions M_j = 0 for every j != N up to N + P - 1 and
  M_N = N! times the denominator (deriv.hpp:1327-1329, from the Lagrange formula of the generator, docs/deriv/design.md
  with Burden et al.), so for deg p <= P + N - 1 the weighted sum is exactly den h^N p^(N)(x) (Taylor's theorem, which
  has no remainder for a polynomial). The two branches that do not use the table are exact too with dyadic x and h:
  `Central<2>` f' divides by the actual distance, which is 2h exactly, and f'' uses the actual offsets, both h
  exactly.
- The reference: p^(N)(x), the closed form, in exact rational arithmetic (`boost::multiprecision::cpp_rational`),
  converted to T once (one rounding, covered by the bound's last term). Never Numerixx.
- The bound. Let u = eps / 2, gamma_n = n u / (1 - n u), and for the rule's K nodes with numerators c_k and
  denominator den, P~(t) = sum_i |a_i| |t|^i. (1) fn's value at t_k by Horner's rule: |p^(t_k) - p(t_k)| <= gamma_2d
  P~(t_k) (`higham1996accuracy`, the chapter on polynomials; the place unread, Q7). (2) The weighted sum, term by
  term in node order (1276-1290), is an inner product of exact integers and computed values: its error is at most
  gamma_K sum_k |c_k| |p^(t_k)| (`higham1996accuracy`, the lemma that introduces gamma_n and the bound for an inner
  product; unread, Q7). Together, with (1 + theta_a)(1 + theta_b) = 1 + theta_(a+b): |sum - den h^N p^(N)(x)| <=
  gamma_(2d+K) sum_k |c_k| P~(t_k). (3) The divisions: by den h (exact: den h is exact, and the quotient rounds once),
  then by h N - 1 times (exact in a binary type with h a power of two; one rounding each in a decimal type): at most
  N roundings, so |D - p^(N)(x)| <= gamma_(2d+K+N) sum_k |c_k| P~(t_k) / (den h^N) + gamma_N |p^(N)(x)|. The test's
  tolerance is `(2d + K + N + 6) eps (sum_k |c_k| P~(t_k) / (den h^N) + |p^(N)(x)|)`, at least twice the bound for
  every n u << 1 (gamma_n <= 1.01 n u there), which also covers the second difference's few extra roundings and the
  rounding of the tolerance itself. The weights for the bound come from `detail::make_table<N>(S{})`.

**2. Symmetry** (`deriv: property: central rules are symmetric for even and odd functions`). The 20 central rules
(`Central<P>` times the four orders) and `Ridders` f' to f''''. fn is built from t * t so that it is exactly even or
odd in floating point: even g(t * t), odd t * g(t * t), with g(u) = (c0 + c1 u) / (1 + d u), c0, c1 integers in
-3 ... 3 and d = k / 16 > 0 (no pole on the real line). (-t) * (-t) = t * t exactly, and negation is exact and
rounding symmetric (the axioms beside `nxx::real`, docs/design.md, Real types, `muller2010handbook`), so
fn(-t) = +-fn(t) bit for bit. x = k / 16 in [1/4, 3], and the check compares the result at -x with (-1)^N (even f)
or (-1)^(N+1) (odd f) times the result at x. The steps: h = 2^-s with s from 2 to 6 for the stencils; the default
step for `Ridders`, which depends on |x| only.
- **Bit for bit** where every operation is mirrored, derived (the research; A3): `Central<2>` f' (the points
  x +- h at -x are the negated points at x, the numerator is negated or kept exactly, and the actual distance is the
  same) and f'' (the offsets h_lo and h_hi swap, the two first differences swap and change sign, and their difference
  and the sum of the offsets are the same); and `Ridders` f' and f'', whose levels are those two rules, whose floors
  add the same two terms in the other order (addition is commutative bit for bit), and whose tableau is odd in its
  entries (`(r - p) / (f - 1)` negated is `(-r - (-p)) / (f - 1)` exactly, `distance` and `sum_fits` are symmetric),
  so the same path is taken. The tolerance is 0.
- **Within a rounding bound** for the other stencils: at -x the weighted sum adds the same terms in the reverse node
  order. Each of the two sums is within gamma_K sum_k |c_k| |f_k| of the exact sum of the same computed values, and
  the divisions add at most N roundings, so |D(-x) -+ D(x)| <= 2 gamma_(K+N) sum_k |c_k| |f_k| / (den h^N). The
  tolerance is `(K + N + 2) eps sum_k |c_k| |f_k| / (den h^N)`, with the f_k the computed values (the same in both
  runs) and the weights from `make_table`.
- **`Ridders` f''' and f''''**: their levels use the five-point rules, whose sums at -x round differently, and a
  difference of one rounding can flip a stall or a best-entry comparison, so the mirrored run can take another path
  through the tableau, and the two results differ by the size of the estimates, not by rounding (the research's
  Pitfall 6). D-09's rounding bound does not hold as written for them; their bound is the per-draw bound of Q8
  (below), and they are checked by it only after Q8's answer.

**3. Linearity** (`deriv: property: rules are linear in fn`). D(a f + b g) against a D(f) + b D(g), for the 68
stencil rules and for `Ridders`, `ForwardRidders` and `BackwardRidders` at f' to f''''. f and g are rationals in
`+ - * /`, (c0 + c1 t + c2 t^2) / (1 + d t^2) with integer c in -3 ... 3 and d = k / 16 > 0; a and b integers from
1 to 3 with a drawn sign; fn = a f + b g computed in T. x = k / 16 in [1/4, 3]; the stencils' steps as for symmetry,
the Ridders methods' default steps.
- **Draws with cancellation are rejected, for the Ridders methods only** (the user's decision of 2026-12-18 at Step
  1's Task 3 checkpoint, which changed this rule; below). The Ridders bound assumes that fn's computed value is within
  a few eps of |fn|, but where a f and b g nearly cancel, fn's rounding is relative to |a F| + |b G|, not to |fn|. For
  each Ridders method and order, a draw is rejected, before that method's calls, where |a F| + |b G| > 8 |fn| at x or
  at x +- R, with R that method's own initial reach K h0 (`Ridders` f' max(|x|, 1) / 32, f'' max(|x|, 1) / 4, f'''
  and f'''' max(|x|, 1) / 2; `ForwardRidders` and `BackwardRidders` N max(|x|, 1) / 32). The case prints the count
  per method, order and type, and fails for a method, order and type where more than a fifth of its draws are
  rejected. The stencils keep every draw: their tolerance below is already built on |a F_k| + |b G_k|.
  - Why the rule changed. As first approved, one filter applied to every draw, stencils included, with R the largest
    reach of all twelve methods (max(|x|, 1) / 2) and a guard of a tenth. On today's header with the document's draws
    (GCC 16, Debug) it rejected 172 of 1,000 draws in double (17%) and 8 of 50 (16%) in each of the other five
    types, so the case failed on its guard before any draw was judged. The user chose a filter per method, with each
    method's own reach, and a guard of a fifth per method, order and type; the factor 8 stays.
- **Stencils, within a rounding bound.** fn's value at a point, H_k = fl(fl(a F_k) + fl(b G_k)), is within gamma_2
  (|a F_k| + |b G_k|) of a F_k + b G_k, with F_k and G_k the values of f and g (the same computed values in the three
  calls). Each of the three results is within gamma_(K+N) of its weighted sum's terms (as above), and the
  combination a D(f) + b D(g) in T adds gamma_2 of its two terms. Together, |D(fn) - (a D(f) + b D(g))| <=
  (2 gamma_(K+N) (1 + gamma_2) + gamma_2) sum_k |c_k| (|a| |F_k| + |b| |G_k|) / (den h^N) + gamma_2 (|a D(f)| +
  |b D(g)|). The tolerance is `(K + N + 3) eps sum_k |c_k| (|a| |F_k| + |b| |G_k|) / (den h^N) + 2 eps (|a D(f)| +
  |b D(g)|)`, which covers it for n u << 1.
- **The Ridders methods, within the per-draw bound of Q8.** The three runs take different paths through the tableau
  (the summed function's levels differ by rounding), so the results differ by the size of the estimates.

**The per-draw bound of Q8, for Ridders' symmetry (f''', f'''') and linearity (every method and order).** Its form
is derived; its factor is the user's (Q8). Let e1, e2, e3 be the three calls' estimates (`abs_error`), and suppose
each call's actual error is within k times its estimate. The exact derivatives satisfy (a f + b g)^(N) = a f^(N) +
b g^(N), so by the triangle inequality |D(fn) - (a D(f) + b D(g))| <= |D(fn) - (a f + b g)^(N)| + |a| |D(f) -
f^(N)| + |b| |D(g) - g^(N)| <= k (e1 + |a| e2 + |b| e3), and the combination in T adds 2 eps (|a D(f)| + |b D(g)|).
For symmetry, the two exact derivatives are equal or opposite, so |D(-x) -+ D(x)| <= k (e_x + e_-x). Conversely, a
draw that fails the bound shows a call whose actual error is above k times its estimate: the event the coverage case
counts. No published work gives k; the proposal (Q8) takes, for each method, order and type, the per-draw cap of
the coverage case (Q2's answer), which is the larger of 4 and the study's worst ratio, and 6
where no study exists:

| Method | N | double | float | long double, the three multiprecision types |
|---|---|---|---|---|
| `Ridders` | 1 | 4 (study: worst 3.6, PHASE3_API.md:194-195) | 4 (3.1, same place) | 6 (no study; the existing tests' factor, test_ridders.cpp:3, :770) |
| `Ridders` | 2 | 4 (1.5, PHASE4_API.md:252) | 4 (1.4, :258) | 6 |
| `Ridders` | 3 | 4 (2.0, PHASE4_API.md:253) | 4 (2.0 with the points' rounding in the floor, PHASE4_API.md:390-391) | 6 |
| `Ridders` | 4 | 4 (0.94, PHASE4_API.md:254) | 4 (1.2, :260) for symmetry and coverage; left out of linearity (the user's decision of 2026-12-18, below) | 6 |
| `ForwardRidders`, `BackwardRidders` | 1 | 4 (2.6, PHASE5_API.md:130-131) | 6 (no study for float f') | 6 |
| `ForwardRidders`, `BackwardRidders` | 2 | 4 (2.6 over 10,800 cases for f' to f'''', test_onesided.cpp:5-6) | 4 (4.0, test_onesided.cpp:237, PHASE5_API.md:232) | 6 |
| `ForwardRidders`, `BackwardRidders` | 3 | 4 (as N = 2) | left out (27, PHASE5_API.md:174) | 6 |
| `ForwardRidders`, `BackwardRidders` | 4 | 4 (as N = 2; 1.8 at the default start s/32, PHASE5_API.md:64) | left out (no study; the precision warning's noise, median error 1.8) | 6 |

`Ridders` f'''' in float is left out of the linearity case, as the table leaves the one-sided methods in float
above f'' out: the user's decision of 2026-12-18 at Step 1's Task 3 checkpoint. On linearity's draw 5 (x = 2.4375,
fn = 2 f + 2 g, f = (-2 - t + t^2) / (1 + 5/16 t^2), g = (-2 - 2 t^2) / (1 + 7/16 t^2), a smooth rational) the call
on fn ended in `not_converged`, while the calls on f and g succeeded. The user judged it correct behaviour in float
above f', the regime of the precision warning, but it is a draw the linearity bound cannot judge. Symmetry and
coverage keep `Ridders` f'''' in float.

`BackwardRidders` is the forward method on fn(-t) by construction (`Mirrored`), so the forward figures apply. Every
study's worst ratio is at most 4, so the cap is 4 for every double and float case; the headroom over the recorded
worst is 11% for `Ridders` f' in double (3.6) and none for `ForwardRidders` f'' in float (4.0). A cap is per draw,
and the coverage functions use exp and sin, whose last bits differ between libm implementations, so a draw near the
cap can pass on one toolchain and fail on another. The factors are decided by the answers to Q2 and Q8; no test is written on them
before the user has seen the calibration run of Step 1 (the largest ratios with the caps disabled, on the five
toolchains). The user saw it and approved the caps of this table on 2026-12-18 (Q8, the decisions at the calibration
checkpoint).

**4. Coverage, as a rate** (`deriv: property: Ridders' estimate covers its error`; D-11). Generated functions with
closed-form derivatives (D-09): exp(a t) with a = k / 8 in [-3, 3]; sin(b t + c) with b = k / 8 in [1/2, 5] and
c = k / 8 in [0, 3]; 1 / (t - p) with the pole at a distance d from x, d = k / 16 in [1/16, 4] and at least twice
the reach of the initial step (K h0: K = 1 for f' and f'' and 2 for f''' and f'''' centrally, N for the one-sided
methods), and for the one-sided methods on the side the rule does not sample (a pole ahead of x inside the span is
the case PHASE5_API.md:280 records as uncovered, 2 of 400, which this rate would not reproduce). x = k / 16 in
[1/4, 3], the studies' regime (x in [0.2, 3], PHASE3_API.md:194), and the default steps, as in the studies. Methods
and orders: those of Q8's table that are not left out.
- The poles are outside the studies' regime: the studies' pole cases (400 poles 1/(x - a) with a in (1/128, 1/32),
  PHASE3_API.md:196-197) are not of this form and recorded only that every one was covered, not a worst ratio. No
  recorded figure bounds the pole draws' worst ratio, so their largest ratio is printed apart. Since the close
  (C2 of the independent review, adopted 2026-12-19) they are held to the per-draw cap like every other draw: the
  cap bounds the error over the estimate, which is the same claim at a pole, and without it a pole draw where no
  study rate applies checked nothing but success. Step 1's calibration run measured 0.62 as their largest ratio on
  the five toolchains, a sixth of the cap. Before the close they counted in the rate only (Q2's answer).
- The reference: the closed-form derivative evaluated in a wider type, an independent high-precision value: in double
  for float, in `cpp_bin_float_50` for double and long double, in `cpp_bin_float_100` for the three 50-digit types;
  the parameters and x are exact in both types. The error of the reference is then below 2^-50 of the value, far
  under any estimate.
- fn's exp and sin are computed in that wider type and rounded once to T, so that fn is accurate to T's precision
  on every toolchain, as Ridders' rounding floor assumes (the user's decision of 2026-12-18 at Step 1's calibration
  checkpoint, Option A). The reason, found by the calibration run: under Emscripten long double has 113 bits, but
  `std::exp(long double)` returns the double result widened (a probe: the same bits as `std::exp(double)`, 3e-16
  relative error against the exact value), so fn's exp draws were accurate to double only, and coverage in long
  double missed 9 draws there, all exp draws, with ratios up to 316 (`Ridders` f', draw 38, exp(17/8 t) at x =
  12/16). The reference stays independent of the method under test: it is the closed form of the derivative at x,
  not a value of fn, and no result of Numerixx enters it.
- The rule (Q2's answer). A draw is covered when the actual error is at most `abs_error` (factor 1, the
  measure the studies recorded). With n draws and the study's factor-1 rate p for that method, order and type, the
  case passes when the misses are at most n (1 - p) + 3 sqrt(n p (1 - p)) + 1, rounded down: a margin of three
  standard deviations of the binomial count, plus one, so that a correct method fails by chance about once in a
  thousand runs and a rate clearly below the study's fails. For `Ridders` f' that is 15 misses of 1,000 in double
  (p = 0.993: 7 + 7.91 + 1 = 15.9) and 3 of 50 in float (p = 0.990: 0.5 + 2.11 + 1 = 3.6); for f'''' in double
  (p = 1.000) it is 1. Every draw above factor 1 is printed with its index and ratio.
  Separately, no draw, a pole draw included (C2), may exceed the per-draw cap of Q2's answer: the larger of 4 and the
  study's worst ratio, which is 4 for every studied case, and 6 where no study exists. Where no
  study recorded a factor-1 rate (long double, the multiprecision types, the one-sided methods above f', and float
  f' one-sided), the cap alone applies.
- The figures and their places, which the test cites in its comment: the studies' rates within factor 1 (a draw
  covered when the actual error is at most the estimate; `.scratch/onesided/study.cpp:148-151` counts `covered +=
  a <= r.est;`) and worst ratios: `Ridders` double 99.3, 99.7, 99.6 and 100% for f' to f'''' (PHASE3_API.md:194-195;
  PHASE4_API.md:250-254), float 99.0, 99.4, 99.5 and 99.6% (PHASE3_API.md:194-195; PHASE4_API.md:257-260); the
  one-sided f' in double 99.4% (PHASE5_API.md:130-131); the Phase 3 study drew 2,700 cases per type (nine
  functions, 300 each, PHASE3_API.md:194). No study recorded a rate within factor 4, so D-11's "rate of the prototype's studies
  within factor 4" has no figure to cite (Q2).

**Fixed instances** (static_asserts in double, each value derived by hand):
- Exactness: `Central<4>` f' of t^4 at 1 with h = 1/2 is 4. The values at 0, 1/2, 3/2, 2 are 0, 1/16, 81/16, 16,
  exact; the sum in node order with the numerators {1, -8, 8, -1} is 0 - 1/2 + 81/2 - 16 = 24, exact at every step;
  the divisor 12 times 1/2 is 6; 24 / 6 = 4.
- Symmetry: `Central<2>` f'' of t^4 at 1 and at -1 with h = 1/2 are both 12.5. The values at 1/2, 1, 3/2 are 1/16, 1
  and 81/16; the first differences 65/16 / (1/2) = 65/8 and 15/16 / (1/2) = 15/8; their difference 25/4 over
  (1/2 + 1/2) / 2 = 1/2 is 25/2, every step exact (f''(1) = 12, and the rule's error h^2 f''''/12 = 1/2).
- Linearity: `Central<2>` f' at 1 with h = 1/2 of t^2 is 2 and of t^3 is 3.25 ((27/8 - 1/8) / 1), and of
  2 t^2 - t^3 it is (9/8 - 3/8) / 1 = 0.75 = 2 * 2 - 3.25, every step exact.

Each of the three also runs as a `CHECK` with the same values in the property cases, so that the run-time path is
tested too (the static_asserts test the constant evaluation).

**How each property is shown able to fail** (run once in Step 1, recorded in its SUMMARY, not committed):
- Exactness with the degree one above P + N - 1, with that degree's coefficient forced nonzero (a drawn 0 would make
  the polynomial of the lower degree, on which the rule is exact). The criterion: every one of the 68 rules fails on
  at least one draw in every type. In float, where the tolerance is widest, the run also prints the share of checks
  whose tolerance is below |p^(N)| / 2, which shows how many checks could see an error of that size; where the
  share is low for P >= 8, the step h = 1/2 is used for those rules.
- Symmetry with the sign of the comparison reversed for the odd orders.
- Linearity with a + 1 in place of a in the combination.
- Coverage with `abs_error` divided by 16. Run in Step 1: 9 of the 10 cases with a rate fail (`Ridders` f' in
  double 736 misses of 1,000 against 15 allowed). A known limit, recorded with the user's decisions of 2026-12-18:
  `Ridders` f'''' in float is not caught, since its estimates are so wide that its largest ratio is still 0.58 with
  the estimate divided by 16.

**Draws and run time (D-12; Q3).** The draws per property and type, as Q3 recommends:

| Property | double | float | long double | `cpp_bin_float_50` | the same, expression templates on | `cpp_dec_float_50` |
|---|---|---|---|---|---|---|
| Polynomial exactness (68 rules a draw) | 1,000 | 50 | 50 | 50 | 50 | 50 |
| Symmetry, stencils (20 rules a draw) | 1,000 | 50 | 50 | 50 | 50 | 50 |
| Symmetry, `Ridders` (4 orders a draw) | 1,000 | 50 | 50 | 10 | 10 | 10 |
| Linearity, stencils (68 rules a draw) | 1,000 | 50 | 50 | 50 | 50 | 50 |
| Linearity, the Ridders methods (12 a draw) | 1,000 | 50 | 50 | 10 | 10 | 10 |
| Coverage (12 a draw, fewer in float) | 1,000 | 50 | 50 | 10 | 10 | 10 |

The estimate of the time, from the research's measured cost per call in GCC's Debug build (`-O0 -g`): a stencil
call costs about its number of nodes times the cost per node of `Central<10>` f'''' (0.003, 0.16, 0.27 and 0.45 ms
for 13 nodes in double, `cpp_bin_float_50`, with expression templates and `cpp_dec_float_50`); a Ridders call the
mean of the measured f' and f'''' of both bases (0.009, 1.6, 1.8 and 4.9 ms). A draw evaluates about 2,050 stencil
nodes (68 + 40 + 204 calls) and 56 Ridders calls (8 for symmetry, 36 for linearity, 12 for coverage). That gives
about 1 s for double, under 0.2 s for float and long double together, 2.1 s for `cpp_bin_float_50`, 3.2 s with
expression templates and 6.3 s for `cpp_dec_float_50`, of which the stencil properties at 50 draws take 1.3, 2.2 and
3.6 s; with the exact references, about 15 s in all. The research's statement that "all 68 stencils are cheap in
every type" holds per call, not for 50 draws of 312 calls each in the multiprecision types. Step 1 measures it in
GCC's Debug build and under Emscripten (node), and the step's gate fails if the property cases take longer than the
budget of their build:

**Property budget:** 20 s

**Property budget under node:** 60 s. No cost per call was measured under node; the figure allows three times GCC's
Debug build, and Step 1 reports the measured time to the user with the calibration run. With Q3's cheaper
alternative the two budgets are 12 s and 36 s.

### The existing tests

None of their assertions changes. Step 1 moves the cases of `test_callables.cpp` with their bodies unchanged (the
list of test cases and the count of static_asserts above). Step 2 adds to `tests/test_deriv.cpp` the static_asserts
on `noexcept`; Steps 2 and 3 change no other test file: `git diff <step's base> -- tests/` shows additions only, and
the step's SUMMARY says so. The property tests, written in Step 1 against today's header, run unchanged after Steps
2 and 3.

**A new case: a tableau that ends because the budget is spent** (Step 1, `tests/test_ridders.cpp`; Fact 2). No
existing test reaches this path with a result: the budget cases (test_ridders.cpp:213-219, 355-366, 514-515) end
with exact agreement, a stall or a non-finite level at the same level as the budget, so a change that skipped the
trust test there would pass them. The case, derived by hand: `Ridders` f' at x = 1 from the default step 2^-5, with
fn(t) = 1 / (1 + t * t) for |t - 1| <= 1.5 * 2^-35 and NaN elsewhere. The levels 0 to 29 (h = 2^-5 to 2^-34) each
reach a NaN, so 30 tableaux are discarded, two calls each; the levels 30 and 31 (h = 2^-35, 2^-36) form one tableau,
whose scan stores a best entry at its second level, and the budget is then 0, so the tableau ends there and its
trust test runs. Expected: a trusted result (the test's distrust needs `abs_error >= |best| / 4`, and the rounding
error at h = 2^-36 is about eps / h, near 1e-5, far below 1/8), within 6 times its estimate of the closed form
f'(1) = -1/2 (the existing tests' factor, test_ridders.cpp:3), and 64 calls of fn.
That the scan does not also end the tableau at its second level (no exact agreement) is confirmed by a run of
today's header before the case is committed; the expected values come from the derivation, not from that run. A
Heaviside variant (the step function in place of the rational) gives `not_converged` on the same path.
- **Corrected in Step 1 (2026-12-18), by that run.** For 1 / (1 + t * t) both levels are exactly -1/2 in double
  ((f(1 + h) - f(1 - h)) / ((1 + h) - (1 - h)) at h = 2^-35 and 2^-36; the same in Python's IEEE doubles), so its
  tableau ends on exact agreement at the level where the budget runs out, and the case would not reach the path it
  is meant for. The case uses 1 / (1 + t + t * t) instead, with f'(1) = -1/3: its two levels are -0.33333301544...
  and -0.33333396911..., which differ, and the rest of the derivation holds unchanged (30 discarded tableaux, one of
  two levels, a trusted result within 6 times its estimate of -1/3, 64 calls). The test checks that the two levels
  differ, from fn alone. Accepted by the user on 2026-12-18 at Step 1's calibration checkpoint.

### The differential run (D-05)

A scratch program in `.scratch/phase10.2-ridders-diff/` (git-ignored, `.gitignore:50`), never committed; no old code
lives on in `tests/`. Its model is `.scratch/phase10.1-ridders-harness/` (Phase 10.1, Step 3): one harness built
twice with GCC 16 (`-std=gnu++23 -g -DBOOST_MP_STANDALONE`, Boost from `C:/cpm`), once against a copy of the old
header and once against the new one, each printing one line per case, and a script that compares the outputs.
- **The old header** is taken from 4a12dc0 (`git show 4a12dc0:include/numerixx/deriv.hpp`), whole, since
  `ridders()` needs most of it (`make_table`, `reach`, `check_step`, `allows_two_levels`, `ridders_level` and its
  building blocks, `propagated_floor`, `filled`, `Level`, `Estimate`, `Failure`, `Mirrored`).
- **The cases**, generated from a seeded `std::mt19937_64` as above: every extrapolation method and order (`Ridders`,
  `ForwardRidders` and `BackwardRidders` at f' to f''''); the six types (float, double, long double,
  `cpp_bin_float_50` with expression templates off and on, `cpp_dec_float_50`); the three regimes of x and h of the
  walk test (test_ridders.cpp:741-752: any finite x and h; h within 2^-44 to 2^-63 of |x|, around the resolution of
  x; x in the highest binades, around the largest value), with the steps near the resolution scaled by each type's
  epsilon; and functions that reach every path: a smooth rational (no restart), log and sqrt with a NaN below 0 (a
  restart after a non-finite level), 1 / (t - p) with p near x (a restart after an untrusted result), the Heaviside
  step (`not_converged`, test_ridders.cpp:124-130), a constant and a line (exact agreement), `opposite_change` and
  `opposite_levels` (entries that would exceed max, test_ridders.cpp:109-119), each counting its calls.
- **What is compared:** the reason, `value`, `abs_error` and `best` with its `abs_error`, bitwise for the built-in
  types (printed with `%La`, which also tells -0 from +0), every stored digit for the multiprecision types (scientific
  with `max_digits10` digits, which for `cpp_dec_float` is every stored digit: cpp_dec_float.hpp:121, :3678), and
  the count of fn's calls.
  Among them the case of a tableau that ends because the budget is spent (The existing tests), and its forward and
  backward analogues.
- **What else is compared:** a hash of the sequence of fn's arguments, bit for bit, so that a change in the order of
  the calls (Fact 8) is seen even where the results agree; and a function that throws at its k-th call, for k from
  1 to 64, whose exception must pass through both headers after the same number of calls. Both harnesses are built
  without `NDEBUG`, so the new asserts run.
- **The comparison is shown sensitive:** deliberately changed copies of the header must each be flagged. Of the old
  header: the budget of levels (`ridders_levels` 31 for 32), the trust test's divisor (`T(8)` for `T(4)`), and the
  step after a non-finite level (`h_start = h_i` for `T(h_i / T(2))`). Of the new header, each a mistake the new
  form could make: no `end_tableau` where the budget reaches 0 without the scan ending the tableau (Fact 2); the
  central scan reading the propagated floor instead of the level's; the stall counted at i = 0, or before the check
  of exact agreement (Fact 6); and `<=` in place of `<` in the best entry's comparison.
- **The least number of cases:** 10,000 in all, among them each of the four outcomes (a success, `not_converged`,
  `non_finite`, `invalid_argument`) and each of the six types.
- **Two comparisons:** the header of 4a12dc0 against the header after Step 2, before `ridders` changes (the small
  items change no result); and both against the new one, after Step 3. The case count and the result go in Step 3's
  SUMMARY.

### The walkthrough (D-17)

In `docs/deriv/WALKTHROUGH.md`, section 9 (2251): the subsections `Level<T>` and `ridders_level<S, N>` (2309) where
they describe the rows, `propagated_floor` (2415), and `ridders<S, N>(fn, x, h)` (2442) with its parts Setup (2609),
the outer loop (2639), the inner loop (2648) and After a tableau (2764), which become the state, the action, its
helpers and the tableau's end; the `filled` paragraphs of Part II (398, 443) and of section 9 (2285-2301); and any
sentence of Parts I and II that describes the shape that changed. The worked examples (2830-2940) keep their traces,
which stay true. Line references point into the new header. The review follows `docs/CLAUDE.md` (The voice of the
walkthroughs): an independent Codex language review of the rewritten part, a voice pass on its findings that
changes wording only, and a check of the pass's diff for changed facts. The rest of the walkthrough waits for
deferred item 6 of Phase 10.1, which Step 4 narrows to say so.

## Questions for the user

Q1 to Q8 keep their numbers in every later draft; a new question is appended.

- **Q1. The state without `h_start`.** D-01 lists `h_start` among the state's members. Every step the loop tries is
  the halving of the step before it, on all three ways to the next level (1737, 1773, 1843; The state), so
  `h_start` is never read once the state holds the next step. Recommended: drop it; the member `h` is the next step,
  and `start_tableau` halves it for a new tableau. The alternative keeps `h_start` as D-01 writes it, a member that
  is set and never read (a lint finding in waiting).
  **Answer (2026-12-18):** as recommended: no `h_start`; the member `h` is the next step, and `start_tableau` halves
  it.
- **Q2. The coverage measure** (D-09, D-11). D-09 calls factor 4 the factor of the current tests, and D-11 asks for
  "at least the rate of the prototype's studies within factor 4". The tests use 6 for coverage (test_ridders.cpp:3,
  test_orders.cpp:394-395, test_onesided.cpp:5-6) and 4 for another comparison, the actual error against the
  prototype's actual error (test_ridders.cpp:4); the studies recorded rates within factor 1 and worst ratios, and no
  rate within factor 4. Draft 1 recommended a rate within factor 4 with a cap at the larger of 4 and the study's
  worst ratio; since every study's worst ratio is at most 4, that cap allowed no draw above 4, so every draw was
  covered and the rate could never fail (N1). Recommended now: a rate within factor 1, the measure the studies
  recorded, with a binomial margin (at most n (1 - p) + 3 sqrt(n p (1 - p)) + 1 misses, rounded down: 15 of 1,000
  for `Ridders` f' in double, 3 of 50 in float), every draw above factor 1 printed; and, separately, a per-draw cap,
  whose value is the user's choice: the larger of 4 and the study's worst ratio (4 for every studied case; 6 where
  no study exists), or 6 throughout as the existing tests. A cap is per draw and sensitive to the libm's last bits
  (exp and sin), so a draw near it may pass on one toolchain and fail on another; the calibration run of Step 1
  shows the largest ratios on the five toolchains before the cap is written. The pole draws, outside the studies'
  regime, count in the rate and are not capped (Tests, Coverage). The alternatives: factor 6 throughout with no
  rate, as the existing tests; or the reference rate taken from the Python prototype run on the same draws instead
  of the studies' recorded rates, which changes what D-11 cites.
  **Answer (2026-12-18):** as recommended: a factor-1 rate with the binomial margin, every draw above factor 1
  printed; the per-draw cap is the larger of 4 and the study's worst ratio (4 for every studied case, 6 where no
  study exists); the pole draws count in the rate and are not capped.
  **Changed at the close (2026-12-19):** the pole draws are held to the per-draw cap too, by the user's adoption of
  C2(a) (The independent review).
- **Q3. The draws and the budget** (D-12). The research measured about 20 s for the Ridders invariants at 50 draws
  in the three multiprecision types in GCC's Debug build, against D-12's "a few seconds". Recommended: 1,000 draws
  in double and 50 in float and long double for every property; in the three multiprecision types 50 draws for the
  stencil properties and 10 for the three Ridders properties (the table in Tests). By the estimate derived from the
  research's costs this takes about 15 s, with the budget at 20 s in GCC's Debug build and 60 s under node, where no
  cost was measured; Step 1 measures both. The estimate shows that the stencil properties at 50 multiprecision draws
  take about 7 s of it, so 10 draws there as well would bring the whole to about 8 s (budgets of 12 s and 36 s).
  The other alternatives: 50 draws on a subset of the orders (N = 1 and 4), or the full 50 draws with a longer
  suite.
  **Answer (2026-12-18):** as recommended: the draws of the table in Tests; budgets of 20 s in GCC's Debug build and
  60 s under node.
- **Q4. The `noexcept` list** (D-14). Recommended: `valid_central`, `valid_one_sided`, `holds_integers`, `coarse`,
  `factorial`, `largest_node`, `reach`, and also `name(error)`, which is integer-only and which the review did not
  list. `factorial` and `holds_integers` have narrow contracts (n <= 20; v >= 0 and not near the largest `long
  long`), on which B4 allows no `noexcept`; they cannot throw, both run only in constant evaluation today, and a
  library that throws nothing has no defensive throw to lose. The alternative: leave these two without it.
  **Answer (2026-12-18):** as recommended: all eight, `name(error)`, `factorial` and `holds_integers` included.
- **Q5. `check_step`'s loop over neighbouring points** (1605-1606), an E1 candidate that the review did not list.
  Recommended (changed from draft 1, S7): the loop stays, with a comment on why it ends (E3), and the change is
  deferred: it is a two-line loop that no finding names, and the alternative adds `<ranges>` to the include list for
  one use. The alternative: `std::ranges::adjacent_find` over `std::views::iota(lo, hi + 1)` with `point` as the
  projection, the same algorithm the stencil's check gets (9d), which the research compiled in constant evaluation
  on the five toolchains.
  **Answer (2026-12-18):** as recommended: the loop stays, with a comment on why it ends; `adjacent_find` over
  `std::views::iota` is deferred, and `<ranges>` is not added.
- **Q6. Deferred item 9 of Phase 10.1**: `derivative`'s "Constant evaluation" paragraph gets a sentence on MSVC cl
  (a float x at the largest value is a compile error there in a constant expression) "with the next change of the
  header's text". This phase changes `deriv.hpp`, but only `detail`. Recommended: the sentence stays deferred, since
  it is public text and the phase's boundary is `detail`; the item's trigger is reworded to "the next change of the
  header's public text" in Step 4. The alternative: Step 2 adds the one sentence, a change of public documentation
  but of no declaration.
  **Answer (2026-12-18):** as recommended: the sentence stays deferred, and Step 4 rewords the item's trigger to the
  next change of the header's public text.
- **Q7. The sources the property tests cite.** That a rule is exact up to degree P + N - 1 rests on the generator's
  source in docs/deriv/design.md and the header (the Lagrange formula, Burden et al.), which has no key in
  docs/references.bib yet; and the places of the two bounds in `higham1996accuracy` (Horner's rule, and the inner
  product with gamma_n) were not read by the phase's research. Recommended: the tests cite docs/deriv/design.md and
  `higham1996accuracy` with the places marked as to be confirmed; the source check at the phase's verification reads
  them; the move of deriv's citations to docs/references.bib stays with the next phase that changes an algorithm
  (Phase 10.1, Q10).
  **Answer (2026-12-18):** as recommended: the tests cite docs/deriv/design.md and `higham1996accuracy`, the places
  marked as to be confirmed by the source check; the move to docs/references.bib stays deferred.
- **Q8. The per-draw bound of Ridders' symmetry and linearity** (D-09, D-11). D-09 has symmetry "within a rounding
  bound" and linearity "within the rounding or error-estimate bound", for stencils and Ridders, and D-11 checks both
  per draw. For `Ridders` f''' and f'''' the mirrored run can take another path through the tableau, and under a sum
  the three runs always can, so there the results differ by the size of the estimates and not by rounding (the
  research's Pitfall 6): D-09's symmetry bound does not hold as written for those two orders, and its estimate bound
  for linearity names no factor. A bound of k times the sum of the calls' estimates holds on a draw whenever each
  call's error is within k times its estimate (Tests, the derivation), and no published work gives k. The research
  takes 6, the factor of the existing coverage tests (tests/test_ridders.cpp:3-4), and holds it as an assumption that
  may fail (its A4): the estimates do not cover the error in 0.3 to 1% of the studies' cases, and the recorded worst
  ratios of error to estimate run from 0.94 to 27 by method, order and type. The research's own fallbacks each
  change a locked decision. Recommended: keep both decisions, with k for each method, order and type the per-draw
  cap of the coverage case by Q2's answer (the table in Tests names it for every case the two checks run, a case
  without a study included), so that one recorded figure decides both, and a draw that fails here shows a call
  whose error is above that cap, the event the coverage case fails on; such a draw is reported to the user and
  never tuned away. With Q2's recommendation k is 4 for every double and float case the checks run, and 6 for long
  double and the multiprecision types. The check holds on a draw if no call exceeds 4 times its estimate; a failing
  draw shows at least one call that does. Over 1,000 double draws of 12 methods and orders, three calls each, that
  is 36,000 calls, where the study saw a worst of 3.6 in 2,700 cases per type: the headroom is 11% for `Ridders` f'
  in double and none for `ForwardRidders` f'' in float (worst 4.0). So the caps are not written until the
  calibration run of Step 1 has run the checks with the caps disabled on the five toolchains and the user has seen
  the largest ratios. The alternatives: a flat 6 as in the existing tests, which the record contradicts where a
  worst ratio is above 6; `Ridders` in the two checks only where the document derives a rounding bound (f' and f''
  under the mirror), which narrows D-09; or a rate with every miss printed, as for coverage, which changes D-11.
  The last two are the user's to choose, not the writer's.
  **Answer (2026-12-18):** as recommended: k is the per-draw cap of Q2's answer (4 for every double and float case
  the checks run, 6 for long double and the multiprecision types); D-09 and D-11 stand as written; the caps are
  written only after the user has seen Step 1's calibration run.
  **Decisions at Step 1's Task 3 checkpoint (2026-12-18):** two findings of the first run on today's header changed
  the linearity case. (A) The cancellation filter, as approved, rejected 172 of 1,000 draws in double and 8 of 50 in
  each other type, against a guard of a tenth: the filter now applies to the Ridders methods only, each with its own
  initial reach, and the guard is a fifth per method, order and type; the stencils keep every draw (Tests,
  Linearity). (B) `Ridders` f'''' in float ended in `not_converged` on linearity's draw 5, a smooth rational: it is
  left out of the linearity case (the table above).
  **Decisions at Step 1's calibration checkpoint (2026-12-18)**, after the calibration run with the caps disabled
  on the five toolchains (gcc, clang, emscripten, cl, clang-cl). The largest ratios: coverage 1.57 (`BackwardRidders`
  f'''' in double, draw 188), pole draws 0.62, linearity 1.00004 (`BackwardRidders` f'' in double, draw 634),
  symmetry 0.22 (`Ridders` f'''' in double, draw 52); and 316 for coverage in long double under Emscripten only (Tests,
  Coverage). (1) The caps of Q8's table are approved as written, for coverage, symmetry and linearity alike: 4 for
  every case in double, and in float for `Ridders` f' to f'''' and the one-sided f''; 6 for the one-sided f' in
  float, long double and the three 50-digit types; no cap for the pole draws; the rate thresholds as the binomial
  margin gives them. (2) Option A for the Emscripten finding: fn computes exp and sin in the wider type and rounds
  once to T (Tests, Coverage). The alternatives were exp draws left out of long double under Emscripten, or no cap
  for long double. (3) The budget case uses 1 / (1 + t + t^2) (Tests, The existing tests). The coverage fault that
  `Ridders` f'''' in float does not catch is recorded as a known limit (Tests, How each property is shown able to
  fail).
- **Q9. Where the two `value_of` checks that name `nxx::deriv::Estimate` go** (D-16). D-16 moves "the checks of
  `nxx::detail::value_of` into `tests/test_math.cpp`". Two of the nine (test_callables.cpp:441 and 446) check
  `value_of` against `nxx::deriv::Estimate<T>`; in test_math.cpp they would make math's tests include `deriv.hpp`, a
  module above math, which is what G8 (the rule D-16 implements) forbids. Recommended: those two go to
  `tests/test_deriv_callables.cpp`, the other seven to test_math.cpp (Tests, The split). The alternative: all nine
  to test_math.cpp, with `deriv.hpp` included there.
  **Answer (2026-12-18):** as recommended: the two checks that name `Estimate` go to
  `tests/test_deriv_callables.cpp`, the other seven to `tests/test_math.cpp`.
- **Q10. The action's parameters** (D-01). D-01 writes the action as `advance(fn, state)`; the proposal is
  `advance<S, N>(fn, x, f0, s)`, with the name D-01 gives it. x and fn(x) are arguments, not members of the state,
  because the state holds only what changes from level to level: a reference or `const` member is a clang-tidy
  finding (`cppcoreguidelines-avoid-const-or-ref-data-members`), and copies of x and f0 in the state cost two copies
  of T per run for no use (The state). Recommended: approve the departure. The alternatives: x and f0 as members
  copied into the state, which keeps D-01's two parameters at the cost of the two copies; or the working name of
  draft 1, `ridders_advance`, after quadrature's `romberg_advance`, if the user prefers the module's precedent to
  D-01's name.
  **Answer (2026-12-18):** as recommended: `advance<S, N>(fn, x, f0, s)`, the departure from D-01's `advance(fn,
  state)` approved.

## Decisions from the reviews

The review round of draft 1 (28dd6d6): numerics-reviewer (`10.2-API-REVIEW-numerics.md`, N1 to N11) and
simplicity-critic (`10.2-API-REVIEW-simplicity.md`, S1 to S10), both in the phase directory. Each finding was checked
against the header at 4a12dc0, the tests and the cited records before it was adopted. No finding changes a locked
decision; the one that departs from D-01's letter is put to the user as Q10.

- **N1** (Q2's rule could never fail): adopted, after checking every worst ratio in Q8's table (all at most 4.0).
  Q2's recommendation is now a factor-1 rate with a binomial margin, every draw above factor 1 printed, and a
  per-draw cap that is the user's choice, with its sensitivity to libm stated (Q2; Tests, Coverage). The reviewer's
  "16 of 1,000" is 15 by the formula rounded down (15.9).
- **N2** (Q8's risk sentence and sample size): adopted. The sentence now says that the check holds if no call
  exceeds 4 times its estimate and that a failing draw shows one that does; the study's sample is 2,700 cases per
  type (PHASE3_API.md:194, nine functions of 300), not 5,400; the headroom (11% and none) is stated; Step 1 has a
  calibration run with the caps disabled on the five toolchains, shown to the user before the caps are written (Q8;
  The work, Step 1; Tests, the per-draw bound).
- **N3** (Fact 2 untested; the differential run's mutants): adopted. The budget cases of test_ridders.cpp (213-219,
  355-366, 514-515) were read: each ends with the scan or a non-finite level at the budget's last level. The
  derived case (a tableau of levels 30 and 31 that ends with the budget, 64 calls, trusted) becomes a committed
  test in Step 1, with a Heaviside variant; it and its one-sided analogues join the differential run, with the four
  new mutants, a hash of fn's arguments, a throwing fn and a build without `NDEBUG` (Tests, The existing tests and
  The differential run).
- **N4** (cancellation in a f + b g): adopted. Draws with |a F| + |b G| > 8 |fn| at x or x +- K h0 are rejected and
  counted (Tests, Linearity). The case also fails if more than a tenth of its draws are rejected, so that a filter
  that rejects everything is seen: an addition of this draft. Changed by the user on 2026-12-18 (Q8, the decisions
  at Step 1's Task 3 checkpoint): the filter applies to the Ridders methods only, each with its own reach, and the
  guard is a fifth per method, order and type.
- **N5** (coverage poles outside the studies' regime): adopted. The pole's distance is d = k / 16 in [1/16, 4]
  besides twice the reach, and the pole draws count in the rate only (Tests, Coverage). The prototype as the source
  of the reference rate changes what D-11 cites, so it is one of Q2's alternatives, not an edit.
- **N6** (a failing call in a draw): adopted. Every failure is counted, printed with its draw and reason, and fails
  the case (Tests, the property tests, A call that fails).
- **N7** (`end_tableau`'s `s.budget = 0` is dead): adopted, after checking that the scan starts at j = 1 (1785) and
  stores the first entry it reads, so a tableau has a best entry from its second level on. `end_tableau` returns
  nothing without a best entry, with `assert(s.budget == 0)`; the loop's E3 comment, the action's report and Fact 5
  are reworded (The internal design).
- **N8** (exactness's able-to-fail run): adopted. The leading coefficient is forced nonzero, the criterion is every
  rule failing on at least one draw in every type, and float prints the share of checks with a tolerance below
  |p^(N)| / 2, with h = 1/2 for P >= 8 if the share is low (Tests).
- **N9** (one budget for two builds): adopted. A second line gives the budget under node, 60 s, with no measured
  cost behind it; Step 1 reports both measured times (Tests; Q3).
- **N10** (the fixed instances at run time): adopted. Each of the three static_assert instances has a `CHECK` twin
  (Tests, Fixed instances).
- **N11** (wording): adopted. The property tests are no longer called evidence of bit-for-bit results (Bit for
  bit), and the B9 row for `rounding_floor` (1056) now cites the central refusal of a zero distance in `difference`
  (1105) and the forward case's `check_step` (1605-1606).
- **S1** (q, lo and hi derived twice): adopted. `check_step<S, N>(x, h)` and `allows_two_levels<S, N>(x, h)` derive
  the constants; `ridders()` keeps only the table and `needs_f0`; the action has no `constexpr` block. Both are
  `detail` functions with no caller outside `ridders()` (searched in the header, the tests and the book's tool).
  The new signatures are in the document (The action and its helpers), and the walkthrough's paragraphs on them join
  Step 4.
- **S2** (the helpers defended with the wrong rule): adopted. The four helpers are argued from E1 and E4 and their
  call sites, the alternative with one helper is deleted, quadrature's Romberg functions are cited as the precedent
  (quadrature.hpp:1282, 1311, 1337, 1385, 1414, checked), and the document says that `extrapolate_row` and
  `start_tableau` go beyond CONTEXT's discretion.
- **S3** (the split table did not compile): adopted, after checking the uses: `derivative_of_t` is used at 464-465
  and 479-480, and the file comment, the using declarations and the aliases 330-334 had no row. Each `.cpp` now
  repeats the aliases it uses (Tests, The split).
- **S4** (one-user items in the shared header): adopted, after counting the uses: `LvalueOnly`, `plain_square` and
  `narrow_square` go to the deriv file, `ExpectedValue` and `ExpectedExpression` to the roots file. The shared
  header holds D-16's list and `BuiltIn`, `Member` and `Other`, which both modules' checks use, so D-16 holds.
- **S5** (`point` not in scope at 9d): adopted, after reading 1356-1395: the `else` branch defines a lambda of the
  same form. One named function for the points is deferred (Deferred).
- **S6** (Step 2's static_asserts): adopted for the asserted functions: the existing static_asserts in constant
  evaluation (test_callables.cpp 137, 139, 240-243) already run through `weighted_sum` (`product_fits`),
  `divide_by_powers` and `saturating_quotient`, as the step's SUMMARY will show. Answered for `noexcept`: the
  static_asserts on it stay, one per function of Q4's list, because nothing else fails if a later edit drops a
  `noexcept`, and every new property gets a test (CLAUDE.md, Testing).
- **S7** (9e): adopted as Q5's new recommendation: the loop stays with an E3 comment, and 9e is deferred.
- **S8** (`Candidate<T>::error`): adopted, renamed `estimate`, which says what the scan compares.
- **S9** (the departure from D-01's `advance(fn, state)`): adopted as Q10. The action is named `advance`, as D-01
  writes it, and the departure in its parameters, with its reason, is stated (The action and its helpers) and put
  to the user.
- **S10** (cost sentences): adopted. The swap is the generic `std::swap` per element, three moves of `Level<T>`
  (six moves of T), and the best entry's assignment is three copies and three moves; neither copies T beyond that
  (The action, step 6; Bit for bit). `filled`'s `@tparam T` text is updated too.

## The independent review

By Codex (gpt-6.1-sol, reasoning effort high, CLI 0.174.0, read-only) on 2026-12-19, in Plan 10.2-06, on the range
4a12dc0..e925841: the phase as pushed. Against this document, `docs/design.md`, `docs/deriv/design.md` and the rules
of `CLAUDE.md`, with the ten points the plan names (the results of `detail::ridders` against the form at 4a12dc0,
the floors, the asserts, `noexcept`, the monadic propagation, the designated initialisers and the two named
algorithms, the property tests, the split of the callables file, section 9 of `docs/deriv/WALKTHROUGH.md`, and the
rest of the diff). The command, from the project root: `codex exec -s read-only --ephemeral --color never -o <file>
"<prompt>" < /dev/null`. Its output and the prompt are in `.scratch/phase10.2-codex/` (`codex_review.md`,
`prompt.txt`; git-ignored). Codex was told not to read `.scratch/`, `build/`, `.planning/reports/` or the phase's
review reports, summaries and validation file. It ran no build: both findings are derived from the source.

It reported two findings, both of the coverage property in `tests/test_deriv_properties.cpp`, and established no
fault of the header. Each finding was reproduced before anything was decided, with GCC 16 under the tests' flags,
on a scratch copy of the test file. The copy changes the value that `check_coverage` (952) reads, which simulates a
regression of the library, and runs only the coverage case. The programs are beside the output: `c0.cpp`, the copy
unchanged; `c1.cpp`, `c2.cpp` and `c2_control.cpp`, the mutations; `c0f.cpp`, `c1f.cpp` and `c2f.cpp`, the same on a
copy with both proposed fixes. The fixes were proposals for the user (Plan 10.2-06, Task 4): the record of the
findings (36867cf) changed nothing under `include/` or `tests/`. The line numbers in the two findings are of
e925841.

**The user's decision**: the reply "adopt-and-push" at the checkpoint of Plan 10.2-06, Task 4, on 2026-12-19,
taken as the recommended "C1, C2(a)", since the reply named no finding and adopting none is a different option.
C1 is adopted as proposed, and C2 in its form (a); C2's form (b) is not adopted. C2(a) changes Q2's answer for the
pole draws: they are now held to the per-draw cap, because the cap bounds the error over the estimate, which is the
same claim of an honest estimate at a pole as elsewhere. Each finding below ends with what was done. Both fixes are
in `tests/test_deriv_properties.cpp`, a file new in this phase; nothing under `include/` changed at the close
(`git diff e925841 72cd8e7 -- include` is empty), and the boundary of the close's first box still holds.

- **C1** (Codex's rank 1, medium; a defect of a test). **The claim:** a successful result whose value is NaN
  passes the coverage property. In `check_coverage` (`tests/test_deriv_properties.cpp`:952-969) the error is
  |value - reference|, which is NaN; `ratio_now` stays 0, because it is set only when `error > W(0)`; `error >
  estimate` is false, so the draw is no miss; and 0 is below every cap. A NaN estimate passes in the same way.
  **Reproduced:** `c1.cpp` replaces the value of every `Ridders` result in double (f' to f'''', 4,000 calls) by
  NaN. The case passes, 22 of 22 assertions, and its report prints "1000 draws, 0 above factor 1, the largest ratio
  0" for each order. The library itself does not return such a result: a value of fn or a quotient that is not
  finite is `error::non_finite` (`deriv.hpp` 1096-1099, 1183-1194, 1300-1306, 1394, 1425). So the gap is in the
  test's power to notice a regression of that contract, and no result of the library changes.
  **Proposed fix** (`tests/test_deriv_properties.cpp` only, lines added): after the estimate is formed, a draw whose
  error or estimate is not finite (`nxx::math::isfinite` in W) fails the case with its draw, method, order and
  function, as a failed call does. `c1f.cpp`: the same mutation then fails 4,000 checks; `c0f.cpp`, the unchanged
  library, passes.
  **Adopted, fixed in e136240.** The mutation of `c1.cpp`, built against the committed file, fails 4,000 checks
  ("is not finite"), and the unchanged copy passes; the GCC test gate and the five toolchains pass (The close).
- **C2** (Codex's rank 2, medium; a gap of a test, by the approved design). **The claim:** for a method, order
  and type with no study rate, a pole draw is checked only for a successful call: the pole draws are exempt from
  the per-draw cap (966), and the rate (1040-1052) is checked only where `study_rate` is above 0. So a wrong value
  at a pole draw cannot fail the case. Codex names this a consequence of Q2's answer ("the pole draws count in the
  rate and are not capped"), not a departure from it. **Reproduced:** `c2.cpp` replaces the value of every
  `ForwardRidders` f'' result in double at a pole draw by 0. The case passes, 22 of 22 assertions, while its report
  counts 343 draws above factor 1 and a largest pole ratio of 1.1e9. `c2_control.cpp`, the same at the other draws,
  fails 651 checks (the cap). **Its extent:** no rate is checked in long double and the three 50-digit types, for
  the one-sided methods above f' in double, and for the one-sided methods in float. So in those cases, which are 58
  of the 68 methods, orders and types, the pole draws, a third of the draws (`family` 2 of 0 to 2), check nothing
  but success. **What bounds them:** no study recorded a worst ratio at a pole (Tests, Coverage). But Step 1's
  calibration run measured 0.62 as the largest pole ratio on the five toolchains (Questions for the user, Q3's
  decisions), and this run on GCC gives 0.623 (`Ridders` f' in double) and at most 0.381 in float, 0.337 in long
  double, 0.105 in the binary 50-digit types and 2e-5 in `cpp_dec_float_50`. That measurement is the case's own,
  not a source, so a cap on the pole draws is the user's decision and not a bound this record sets.
  **Proposed fix**, for the user to choose: (a) the pole draws held to the same per-draw cap as the other draws
  (4, or 6 where no study exists), by removing the exemption at 966. The measured 0.62 is a sixth of the cap. The
  cap then rests on the user's choice of Q2 and on the calibration run, as the other draws' cap does. This changes
  Q2's answer for the pole draws, and the test's comments (20-21, 965, 998-999) and Tests, Coverage, change with it.
  `c2f.cpp`: the mutation then fails 344 checks; `c0f.cpp` passes on GCC. (b) No change: Q2's answer stands, and this
  record says that the uncapped pole draws check success only where no rate applies.
  **Adopted in form (a), fixed in 72cd8e7**; form (b) not adopted. The exemption is gone from the cap's test, and
  the comments, Tests, Coverage and Q2's answer say so. The mutation of `c2.cpp`, built against the committed file,
  fails 344 checks ("above the cap"); the unchanged copy passes; the GCC test gate and the five toolchains pass
  (The close).

**Found correct**, by Codex, with the lines it read (as of e925841):
- The control flow and results of `detail::ridders` against 4a12dc0's (1693-1851 then; 1733-2037 now). The trust
  test still runs where the budget is spent; a failed level or a row that overflows discards the tableau without
  it; the resolution of x ends the run after the current best is considered; exact agreement is tested before a
  stall is counted; stalls are counted from level 1; equal estimates keep the earlier candidate; continuing and
  restarting halve the step by the same `T(h / T(2))`, also for decimal T.
- The floors (1601-1607, 1778-1842, 1860-1865): central entries take the newest level's floor, forward entries
  keep the old propagation; every value and floor read was written first; after a restart, level 0 overwrites its
  entry before a later level reads it.
- The asserts (889-1036, 1091-1242, 1289-1308, 1641-1663, 1891-1895, 2090, 2180): no input of a public call breaks
  one, since values that are not finite are refused before floors are formed.
- `noexcept` (236-321, 610, 1321-1340): the eight functions that carry it work on integers, enumerations, integer
  tables and `numeric_limits` constants, and call neither fn nor an operation of T.
- The monadic propagation (1382-1428, 1522-1583, 2096-2112): no continuation captures fn; fn is called in the old
  order; no expression template is held past its operands.
- The designated initialisers and the two algorithms (801-803, 1100, 1195, 1310, 1412-1414, 1559, 1829-1834,
  2026-2028): every required member is given; `adjacent_find` reports the first offending pair, as the old loop
  did; the folds work on integer tables, with `long long` and `int` initial values, as the old sums did.
- The property tests apart from C1 and C2: positive draw counts, the raw `mt19937_64` output with no standard
  distribution, exact rational references for exactness, closed forms in a wider type for coverage, and weights of
  Numerixx used only to scale tolerances.
- The split of the callables file: all 78 `static_assert`s of `tests/test_callables.cpp` are kept (compared with
  whitespace normalised), both run-time cases keep their checks, and deriv's test no longer includes roots.
- Section 9 of `docs/deriv/WALKTHROUGH.md` (2297-3050): the quoted code and line references match the header.
- The boundary: the header's diff lies in the include list and `detail`; the other headers are unchanged; no new
  floating literal, `auto` on an arithmetic expression, unqualified internal call, throw, catch or platform facility.

**The review of the fixes after the close.** The user's reply at Plan 10.2-09, Task 2, on 2026-12-21:
"push-and-review". 3d2dd8b was pushed by refspec ("2f9d68e..3d2dd8b", not forced), and its CI run, 50844825500,
concluded success before the review ran.

By Codex (gpt-6.1-sol, reasoning effort high, CLI 0.174.0, read-only) on 2026-12-21, in Plan 10.2-09, on the range
5d891cb..3d2dd8b: the fixes of the code review and the source check (The code review and the source check, below),
as pushed. Against this document, `docs/design.md`, `docs/deriv/design.md` and the rules of `CLAUDE.md`, with the
six files the range changes outside `.planning/` (`include/numerixx/deriv.hpp`, `tests/test_deriv_properties.cpp`,
`tests/user_types.hpp`, `docs/deriv/design.md`, `docs/deriv/WALKTHROUGH.md` and this document) and the six points
the plan names (the nested block of `end_tableau`, the finiteness checks, `pole_distance`, the exact pins of the
linearity and coverage cases, the changed comments of `extrapolate_row` and `ridders`, and the walkthrough's Ridders
part). The command, from the project root: `codex exec -s read-only --ephemeral --color never -o <file> "<prompt>"
< /dev/null`. Its output and the prompt are in `.scratch/phase10.2-gaps/` (`codex_review.md`, `codex_prompt.txt`;
git-ignored), and the reproductions in its folder `r2/`. Codex was told not to read `.scratch/`, `build/`,
`.planning/reports/`, `.planning/research/` or the phase's review reports, summaries, UAT, validation and
verification files. It ran no build: both findings are derived from the source.

It reported two findings, one of a test and one of the walkthrough, and no numerical defect of the header. Each
finding was reproduced with GCC 16 under the tests' flags before anything was decided. The fixes are proposals for
the user: the record changes nothing under `include/` or `tests/`. The line numbers are of 3d2dd8b.

- **C3** (Codex's rank 1, medium; a gap of a test). **The claim:** IN-03's pins fix the counts of the coverage and
  linearity cases by hand only in float and double (`tests/test_deriv_properties.cpp`:333-336). In long double and
  the three 50-digit types the expected count and the iteration both follow `left_out` and
  `left_out_of_linearity`, so a predicate that also leaves out methods in one of those types changes both sides of
  each pin, and the cases still pass. **Reproduced:** `r2/c3_mut.cpp`, a copy of the file of 3d2dd8b whose
  `left_out` (295) also leaves out N = 4 in long double, compiles (the four `static_assert`s hold) and passes the
  linearity and coverage cases, 101 of 101 assertions, while its report has no line for Ridders, ForwardRidders or
  BackwardRidders N = 4 in long double; the unchanged copy `r2/c3_base.cpp` passes 104 of 104, with those six lines.
  **Proposed fix** (`tests/test_deriv_properties.cpp` only): beside the four `static_assert`s at 333-336, anchors
  of 12 for `judged_in_coverage` and `judged_in_linearity` in long double, `bin50`, `bin50_et` and `dec50`, which is
  Q8's table ("in every other type nothing is left out, 12", the comment at 329-332). `r2/c3f_mut.cpp`, the
  mutation with those anchors, fails to compile, "the comparison reduces to '(9 == 12)'" for both counts;
  `r2/c3f_base.cpp`, the unchanged file with them, compiles.
- **C4** (Codex's rank 2, low; an error of the walkthrough that predates the range). **The claim:**
  `docs/deriv/WALKTHROUGH.md`, I.5 (150-158), says that every failure is `error::non_finite`, and that Ridders'
  method fails only where fn(x) is not finite or no tableau reaches two finite levels. Since Phase 10.1
  (9e09b3f, e8c5f2a) a refused argument is `invalid_argument`, before fn is called (`deriv.hpp` 1124, 1373, 1390,
  1414, 2026, 2096), and a run whose tableaux give only untrusted results is `not_converged` with its `best` (2040).
  The walkthrough says so itself at 343-345 and 544, and the sentences of I.5 are the same at 5d891cb, so the range
  did not bring them; but the record above says that the passages of Parts I and II on Ridders' engine quote the
  header of ba43fd4, and I.5's last sentence is such a passage. **Reproduced:** `r2/c4.cpp`, built against the
  header of 3d2dd8b, prints "invalid_argument=true non_finite=false" for `derivative<Ridders>` of the identity at
  x = 1 with the step 2^-60 (Codex's case: both neighbours round to 1), and "not_converged=true non_finite=false
  best=true" for the Heaviside step at its jump (the case of `tests/test_ridders.cpp`:132); the `static_assert`s of
  `invalid_argument` at `tests/test_ridders.cpp`:199-218 and of `not_converged` at 334 hold on all five toolchains
  (Plan 10.2-09, Task 1). **Proposed fix**, for the user to choose:
  (a) I.5 rewritten now, documents only: the three reasons, `invalid_argument` for what is refused before fn is
  called, `non_finite` for what the computation produced, and `not_converged` with its `best` for Ridders' method;
  or (b) I.5 left to deferred item 6 (the rest of the walkthrough, Deferred), with this finding named there.

**The user's decision (2026-12-21):** "C3: adopt. C4: b". C3's fix went in as proposed (Plan 10.2-10): anchors of
12 for both counts in long double, `bin50`, `bin50_et` and `dec50`, one `static_assert` each, beside the four of
float and double. A fresh mutation of the fixed file, `left_out` also leaving out N = 4 in `dec50`
(`.scratch/phase10.2-gaps/r3/mut.cpp`), fails to compile at both `dec50` anchors, and the fixed file compiles. C4
goes to deferred item 6 (Deferred), and I.5 is unchanged. `sh .planning/scripts/check-toolchains.sh` on the tree
of the fix's commit: all ten lines pass, 74 of 74 tests and no lint finding on each of the five toolchains.

**Found correct**, by Codex, at 3d2dd8b:
- `end_tableau`: the block keeps every numerical statement, branch condition, restart operation and call of fn;
  every read through `best` comes before the block's end, and `start_tableau` resets `s.best` after it, so no use of
  the reference is left.
- The finiteness checks: both results of the symmetry check and the three of the linearity check are tested before
  any ratio is formed; a missing estimate, a NaN and either infinity fail; a zero estimate and a finite estimate at
  the largest value stay accepted, as a correct Ridders result can give them.
- `pole_distance`: with d the default step's divisor, 32 K h0 = 2 K max(kx, 16) / d, the old bound exactly; for
  every kx from 4 to 48 the arithmetic is exact, the lower bound is at most 48 and the interval stays valid; the
  mapping from the random bits, and so every draw, is unchanged.
- The pins: a correct run counts each eligible draw once, as checked or as rejected; a method or an order dropped
  from the iteration is caught by the hand-written anchors, and a missed increment by the run-time identities. C3 is
  the one limit.
- The header's comments: the column factors match the recurrence, and the `@return` of `extrapolate_row` names both
  overflows, of a parents' difference and of the final entry.
- Section 9 of the walkthrough: the listings and the header ranges it cites match 3d2dd8b, and its account of the
  scan, the floors, the trust test, the restarts and the end of a run agrees with the code.
- `tests/user_types.hpp` uses no type-traits facility; the header's changes bring no arithmetic expression, throw,
  catch, `noexcept`, unqualified call or platform facility.

## The code review and the source check

Two checks followed the close. The code review (`10.2-REVIEW.md`, in the phase's folder under
`.planning/phases/`), by Claude (`gsd-code-reviewer`) on 2026-12-19 at depth standard, read `git diff 4a12dc0 HEAD --
include tests`, ten files, after C1 and C2 were fixed; it found no change in the behaviour of `deriv.hpp`, and
reported one warning (WR-01) and four notes (IN-01 to IN-04). The source check of the phase's cited claims found
four findings; its report, `.planning/research/10.2-source-check.md`, is git-ignored because it quotes the sources,
so nothing of it is quoted here. The UAT (`10.2-UAT.md`) lists the nine findings as the gaps G-10.2-3 to
G-10.2-11. The user adopted all of them on 2026-12-19, IN-01's change under `include/` included
(`10.2-REVIEW-DISPOSITION.md`). The four findings of the test code are fixed in Plan 10.2-07; the line numbers in
them are of 5d891cb, whose `tests/` and `include/` are those of 72cd8e7.

- **WR-01** (G-10.2-7; a warning, a gap of a test). **The claim:** the gap that C1 closed in the coverage check
  was still open in the two other checks that judge a draw by the estimates. In `check_ridders_symmetry` at f'''
  and f'''' a NaN value makes `ratio()` return NaN, and `record()` fails nothing, since `ratio > cap` is false. In
  `check_extrapolation_linearity` a NaN value makes `difference > rounding` false, so `beyond` is 0 and the draw
  counts as a pass. The library itself returns `error::non_finite` for such a value, so the gap is in the test's
  power to notice a regression of that contract. **Shown** on the checks' own code, with no double of the library
  built: a scratch copy of the test file replaces, in double, the value of Ridders' result at -x (f''' and f'''')
  and the value of the linearity check's result of fn by a quiet NaN after the calls. On the file of 5d891cb the
  symmetry case and the linearity case both pass. In the first form of the copy, which replaced every such value,
  the symmetry case failed 32 draws, those whose fn is 0 everywhere: there both estimates are 0, and `ratio()`
  returns infinity before it forms a quotient. The copy that the record uses leaves those draws alone, so the gap is
  shown on the other 1,968 of the 2,000 draws. **The fix:** the predicate `finite_result`, true where a result has
  an estimate and its value and estimate are finite, tested by `static_assert` and at run time on seven estimates
  built by hand from `std::numeric_limits<double>`; and in both checks, after the failed-call check, a draw where
  it is false for one of the results fails with the draw, the method and order, the type, x, fn, the values and
  the words "a value or an estimate is not finite". The same copy of the fixed file fails 1,968 symmetry draws and
  10,592 linearity draws, each with that message. **Adopted, fixed in 5581008.**
- **IN-02** (G-10.2-9; a note). **The claim:** `pole_distance` wrote the default step's divisors as literals (4 for
  Ridders above f', else 32), while `initial_reach`, which the linearity filter uses, reads `dv::default_step`. A
  change of the default step would silently break the claim that a pole lies at least twice the initial reach from
  x. **The fix:** the lower bound is 32 times `initial_reach<M, N>(sixteenths<double>(kx))`, rounded up, which is
  exact in double, since x is dyadic and the default step is max(|x|, 1) over a power of two. Both forms give
  2 K s16 / divisor rounded up for every kx from 4 to 48, and the 147 calibration lines of the property cases are
  the same before and after the change, so no pole draw moved. **Adopted, fixed in a53b312.**
- **IN-03** (G-10.2-10; a note). **The claim:** the linearity and coverage cases checked only `tally.checked > 0`.
  The stencil calls alone satisfy it, so a change of `left_out` or `left_out_of_linearity` that drops methods, or a
  path that returns before the count, would pass. **The fix:** `judged_in_coverage<T>()` and
  `judged_in_linearity<T>()` count the twelve extrapolations that the predicates do not leave out, through
  `for_each_extrapolation` (now constexpr, with `for_each_order`), and `static_assert`s fix the counts to Q8's
  table: 8 and 7 in float, 12 in double. Coverage pins its count at `judged_in_coverage<T>()` times the draws;
  linearity pins its checks plus the rejected draws at 68 times the stencil draws plus `judged_in_linearity<T>()`
  times the Ridders draws. **Shown:** with BackwardRidders dropped from the iteration the file does not compile
  (four "static assertion failed"), and with a return before the count at draw 0 both cases fail their pin in all
  six types. **Adopted, fixed in a53b312.**
- **IN-04** (G-10.2-11; a note). **The claim:** `tests/user_types.hpp` included the type-traits header, which no
  line of it uses; the include came with the blocks moved from `tests/test_callables.cpp`, and the traits are now
  used in `tests/test_deriv_callables.cpp`, which includes the header itself. **The fix:** the include is removed;
  the file now includes `math.hpp`, `<compare>` and `<limits>`, and both of its includers still build.
  **Adopted, fixed in a53b312.**
- **IN-01** (G-10.2-8; a note, the one change of code under `include/`, approved by the user). **The claim:**
  `detail::end_tableau` bound the reference `best` into `s.best` and then called `start_tableau`, which resets
  `s.best`; no line read the reference after the call, but nothing kept a later line from doing so, and such a use
  would be undefined behaviour. **The fix:** the statements from the declaration of `best` to `s.untrusted =
  result;` stand in a nested block, with a comment above it that says why, and `start_tableau(s)` and the last
  return follow the block's closing brace. No statement was added, removed, reordered or reworded. **The evidence
  that no result changed:** whitespace apart, the header's diff against 5d891cb holds only comment lines and the two
  braces; `ridders:*` (10 test cases, 141 assertions) and `onesided:*` (9, 158) pass on GCC with the same counts as
  before, as does the suite on MSVC cl; the differential run of Step 3 compared 560,976 cases with the header before
  the phase and found none that differs. **Adopted, fixed in 1db5832.**
- **G-10.2-3** (the source check; the column factors). **The finding:** the comment of `detail::ridders` cited
  Burden et al. for the factor r = 2^j at every column of the one-sided tableau. The book (*Numerical Analysis*,
  10th ed., Section 4.2) gives the general formula for an expansion in even powers on p. 186, and for an expansion
  in every power of h it prints only the first extrapolation, on p. 184; the further columns follow by the same
  step, which is the project's own reasoning. **The fix:** the comment at the top of `extrapolate_row`'s loop now
  points to `ridders()`, and the comment of `ridders` cites p. 186 for the central factor and p. 184 for the first
  one-sided column, with the further columns as following by the same step; `docs/deriv/design.md` (the bullet on
  the column factor) says the same. **Adopted, fixed in ba43fd4 (the header) and in the documents of Plan 10.2-08.**
- **G-10.2-4** (the source check; the citation of Sidi). **The finding:** the comment of `detail::ridders` cited
  Sidi, *Practical Extrapolation Methods* (2003), with no chapter, section or page, and the book is not in the
  library, so the citation could not be checked. **The user's reply** at Plan 10.2-08, Task 1 (2026-12-21):
  "drop". **The fix:** the first sentence of the comment of `ridders` cites Ridders (1982) and Richardson
  extrapolation (Burden et al., *Numerical Analysis*, 10th ed., Section 4.2), with an a posteriori error estimate,
  and no longer names Sidi; the estimate is named without a textbook, since the source check did not look for it
  in Burden. Sidi's citations in the records of earlier phases (`docs/deriv/PHASE3_API.md`,
  `docs/deriv/DERIV_TECHNIQUES.md`), the book's own citation and the public comment of `Ridders` (deferred item 9)
  are left as they are. **Adopted, fixed in ba43fd4.**
- **G-10.2-5** (the source check; the Lager link). **The finding:** the header, `docs/deriv/design.md` and this
  document linked Lager's landing page, while the description of the model, the action and the update is on
  Lager's Architecture page; and in `design.md` a colon after the link made the words that followed read as quoted
  from the page. **The fix:** each of the three links is https://sinusoid.es/lager/architecture.html; `design.md`
  states the idea in the project's own words first and then says that Lager's Architecture page describes the
  model, the action and the update. The link of "The idea and its source (D-02)", above, was corrected with this
  finding. **Adopted, fixed in ba43fd4 (the header) and in the documents of Plan 10.2-08.**
- **G-10.2-6** (the source check; when a tableau is discarded). **The finding:** `extrapolate_row`'s `@return`
  said that it returns false where an entry would exceed max, and `design.md` called the difference form safe from
  overflow below max; the code also returns false where the difference of two parents would exceed max, which
  finite parents of opposite sign can. **The fix:** the `@return` names both cases; the bullet on the tableau in
  `design.md` cites Burden et al. (10th ed., Section 4.2, p. 186) for the form only, and the project's own evidence
  (`docs/deriv/PHASE3_API.md`, Algorithm, Tableau) for its two properties: exact for equal parents, and no overflow
  where the product form's `r a` overflowed, for parents of the same sign; for parents of opposite sign the
  difference can exceed max, and the tableau is then discarded. The walkthrough's sentence on the function's
  `false` says the same. **Adopted, fixed in ba43fd4 (the header) and in the documents of Plan 10.2-08.**

The walkthrough's Ridders part (section 9, and the passages of Parts I and II on Ridders' engine) now quotes the
header of ba43fd4, with its line numbers.

`docs/references.bib` gets no entry for Burden et al. here: by the answer to Q7 (2026-12-18), deriv's citations
stay in prose, with edition, section and page, until a phase changes an algorithm.

## The re-review of the gap plans

The code review ran again after Plan 10.2-10 (`10.2-REVIEW.md`, which replaces the review of 2026-12-19; git keeps
that one), by Claude (`gsd-code-reviewer`) on 2026-12-21 at depth standard, on `git diff 30b9c18 HEAD -- include
tests`: `deriv.hpp`, `tests/test_deriv_properties.cpp` and `tests/user_types.hpp`. It found every change of Plans 07,
08 and 10 correct, and reported one warning and three notes. Each was checked against the code before it was
recorded. The user's reply (2026-12-21): "adopt all", IN-03's comments under `include/` included. Fixed in 8f995f0;
the line numbers below are of e4ebc4f.

- **WR-01** (warning). `pole_distance` (1089-1094) takes its lower bound from `default_step`, but the draw's upper
  limit is the literal 64, and `integer()` (92-93) does not check that the range is not empty: a bound above 65
  takes the remainder by a negative count cast to `std::uint64_t`, and a bound of 65 divides by 0. Today the bound
  is at most 48. **The fix:** a `REQUIRE_MESSAGE` that the bound is at most 64. A scratch copy with twice the reach
  doubled (`.scratch/phase10.2-gaps/r3/wr01_mut.cpp`) fails the coverage case with "pole_distance: twice the initial
  reach, 96/16, exceeds 4".
- **IN-01**. The comments of the exact counts (860-863, 1157-1158) said that the run-time check fails where a method
  is dropped from the iteration or by the predicates; the expected count follows the same iteration and predicates,
  so only the anchors (335-346) catch that. **The fix:** the comments say so, and what the run-time checks catch: a
  path that returns before the count, or a change of the case's own iteration.
- **IN-02**. The messages of the two checks that `finite_result` decides (598-600, 780-782) printed the values only.
  **The fix:** an overload `text(dv::Estimate<T>)` that prints the value and the estimate, or "none", used by both
  messages. A scratch copy whose symmetry check always fails (`in02_mut.cpp`) prints "at x -2.11680174 +-
  4.38690186e-05".
- **IN-03**. `advance()`'s description (1918-1920) and the comment above its tableau check (1948) named only an
  entry that would exceed max, the wording G-10.2-6 corrected in `extrapolate_row`. **The fix:** both name the
  difference of the parents too. Comments only; the comment gains a line, so the walkthrough's ranges from 1948 on
  move by one (`advance` 1933-1962, `ridders` 2016-2045), and its listing of `advance` quotes the new comment.

`sh .planning/scripts/check-toolchains.sh` on the tree of 8f995f0: all ten lines pass, 74 of 74 tests and no lint
finding on each of the five toolchains.

## Deferred

What the phase leaves out, each with where it goes:
- **Lager as a dependency** (D-02): its idea is used, written by hand; D10 allows no library with dependencies.
- **RapidCheck** for the property tests (D-10): the generator is hand-written; no new test dependency.
- **Refactoring `stencil_derivative`** (D-15): its suppression stays, with its reason.
- **A committed differential test** that keeps the old `ridders()` in `tests/` (D-05): the differential run is
  thrown away after Step 3.
- **`make_table`'s loops for `Forward<P>` and `Backward<P>` as `std::iota`** (697-739): not in the review; the
  backlog, if the user wants it.
- **The deriv book's chapter 10**, which names `tests/test_callables.cpp` (`docs/deriv-book/chapters/
  10-guarantees.tex:314`): Phase 12, with the book's other updates.
- **The rest of `docs/deriv/WALKTHROUGH.md` and `docs/deriv/DERIV_TUTORIAL.md`**: deferred item 6 of Phase 10.1,
  narrowed in Step 4 to what this phase leaves.
  It includes C4 of the second Codex review: I.5 (150-158) says every failure is `non_finite`, where a refused
  argument is `invalid_argument` and Ridders' untrusted results are `not_converged` with their `best`.
- **The move of deriv's citations to `docs/references.bib`** (Q7): the next phase that changes an algorithm (Phase
  10.1, Q10).
- **The sentence on MSVC cl** in `derivative`'s "Constant evaluation" paragraph, by Q6's answer: the next
  change of the header's public text.
- **`check_step`'s loop as `std::ranges::adjacent_find` over `std::views::iota`** (9e), by Q5's answer: the
  backlog, if the user wants it.
- **One named function for a rule's points** in place of the three lambdas that form them (1359, 1601, and 9d's in
  `stencil_derivative`'s `else` branch; S5): the backlog.

The backlog entries the phase closes (ROADMAP.md, Design-guide conformance): the `deriv` internals (findings 5 to
10), and the tests (findings 11 and 12) of the entry "Tests and documentation", whose finding 14 (G9, the public
documentation's thread safety and versions) stays open.
