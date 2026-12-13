# `deriv.hpp` against the C++ design guide (2026-12-13)

A read-only review of `include/numerixx/deriv.hpp` (and `math.hpp` where `deriv` relies on it) against the user's C++
design guide (`~/.claude/skills/cpp-design/`, rules cited by number), after the project's own rules (`CLAUDE.md`,
`docs/design.md`, `docs/deriv/design.md`). The main findings were checked against the code. Line numbers are those of
commit 5a31b6d. The backlog entries made from it are in `ROADMAP.md` (Backlog, Design-guide conformance).

## Public API (each needs the user's approval, F17)

1. F7, F8, F9: `derivative(F &&fn, T const &x, std::type_identity_t<T> const &h)` (1750, and its precision twin at
   1807) puts two parameters of one type side by side: `derivative(fn, 1e-5, 1.0)` compiles and differentiates at the
   wrong point. The optional step is a second overload (1781) where F8 asks for an options aggregate, and
   `quadrature` already takes one (`{.rel_tol = ...}`). Possible form: `derivative<M, N>(fn, x, {.step = h})`, the
   options taken through `type_identity_t` so that a `double` step still converts to a multiprecision `T`. Breaking.
2. A8, E4: Ridders' `Estimate<T>` (79-95) carries no reason for stopping. When the levels run out, `ridders` returns
   its last untrusted estimate as a success (`fallback`, 1454, 1567, 1576); a caller can tell only by repeating the
   test `4 abs_error >= |value|`. Either a stop reason in the result (appending a member breaks structured bindings,
   F14) or the untrusted estimate on the error track, as `quadrature`'s `Failure<T>` does. It meets the user's
   decision that every method returns one type (`docs/deriv/design.md`); roots' `Root<T>` has no stop reason either.
3. B11: `DerivativeOf::operator()` (1873) returns `expected` without `[[nodiscard]]`; the `derivative` overloads have
   `[[nodiscard]]` without a reason string; so do `roots.hpp` and `quadrature.hpp`.
4. D11: `math.hpp:141`, `static_assert(N >= 2)` without a message in the public `root_epsilon`; a `requires` clause
   would report the error at the call.

## Internal (no API change; still a change under `include/`)

5. E4, E3, A13: `detail::ridders` (1423-1578) is one 155-line function of nested loops steered by five flags
   (`restart`, `resolution`, `have_best`, `exact`, `improved`), with parallel arrays (`prev`, `row`, `floor_prev`,
   `floor_row`, 1449-1453) where `Level<T>{value, floor}` exists (1276), and no comment on its invariant or why it
   terminates (it does: `budget` falls with every level tried). `floor_row` is computed for central Ridders (1501) and
   read only for one-sided (1521). E4's form: an explicit tableau state updated in place by a named action (E5), a
   named scan for the best entry, the termination comment. The results are pinned bit for bit by the tests and the
   prototype, so the refactor can be checked.
6. A12: returned locals declared `const`, which prevents the move into the `expected` (an allocation for an
   allocating multiprecision `T`): `Estimate<T> const result` (1557, returned 1566), `T const d` (1217, returned 1219).
7. A5: aggregates built positionally (903, 996, 1116, 1320, 1327, 1331, 1339, 1362, 1557, 1632, 1641); the riskiest is
   `SecondDifference<T>{ d, f_lo, f_hi, h_lo, h_hi }` (996), five members of one type.
8. B9: no run-time `assert`; documented `detail` preconditions (`divide_by_powers`: dh > 0; `saturating_quotient`:
   a >= 0, b > 0; `product_fits`: b >= 1) are not asserted, where `quadrature.hpp` asserts its own.
9. E1, B12: raw loops with an obvious algorithm (613-618 `ranges::max`; 1346-1350 `fold_left`; 1435-1439 `find`;
   1207-1213 `adjacent_find`), and `if (!d) return std::unexpected(d.error()); return ...` where `.transform` would do
   (1183, 1196, 1216, 1319, 1326, 1330, 1338, 1345).
10. B4, C13 (letter only): integer-only `detail` functions without `noexcept` (123, 135, 161, 181, 427, 1127, 1143);
    three unqualified calls with `int` arguments (349, 353, 357), so no ADL risk.

## Tests and documentation

11. G7: no seeded property-based tests; the random studies live in the Python prototypes.
12. G8: `tests/test_callables.cpp` holds `deriv:` test cases but includes `roots.hpp`, a module above `deriv`, and
    its name lacks the module prefix.
13. C3: `nxx::real` (`math.hpp:21-41`) states syntax only; `deriv` relies on exact division by the radix
    (`sum_fits` 661, `product_fits` 747), exact negation (1629-1631) and Sterbenz's lemma (962-964).
14. G9: the public documentation lacks thread safety and the version that added each element (partly the planned
    Doxygen pass).

## Open decision

15. F13, F16: the legacy tag `v1.1.0-legacy` also defines `nxx::deriv`. Before Release 2.0: a versioned inline
    namespace, or a statement that 1.x and 2 must not meet in one program. Library-wide.

## Deliberate project choices (not departures)

D9's error rule (no throw, no catch, no `noexcept` on code calling fn or T); a bad argument as `non_finite` (in the
backlog); the user-type rules (`T(1)`, no `auto` on arithmetic); `Estimate`'s implicit conversion to `T` (user
decision, pitfalls documented); `[[deprecated]]` as the float precision warning; the closed method set; no observers.

## Questions settled in the review

`F &&fn` used as an lvalue and not forwarded is right (fn is called many times). D2 applies to `detail` templates too,
but constraints are worth adding only where a `detail` function has several callers. D7 applies to new compile-time
work, not to existing tables. `default_step` returning NaN for a NaN `x` is NaN propagation in a pure numeric
function, acceptable as documented. C7 concerns type-erased storage, not `DerivativeOf` storing its callable's type.
